"""WO2 production run: multi-functional VV10 comparison (wB97M-V and B97M-V) on all 8 S22 systems
after passing strict preflight control gates against archived wB97X-V and ORCA wB97M-V references.

Evaluates all 6 attribution schemes simultaneously per system in a single O(N^2) pass (using
the same fused C99+OpenMP kernel as WO1 with pure-NumPy fallback) and verifies exact closure
of every scheme against the independent PySCF nr_nlc_vxc and monolithic E_nl_ref checks.

Archives evidence/multifunc/<UTC>_multifunc_s22.out, .out.rc, multifunc_s22.json, and MANIFEST.sha256.
"""
from __future__ import annotations

import atexit
import ctypes
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime, timezone

os.environ.setdefault("OMP_NUM_THREADS", os.environ.get("SLURM_CPUS_PER_TASK", "16"))
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")

import numpy as np
import pyscf
from pyscf import dft
from pyscf.dft import numint

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)

from nlcsplit import geomlib, nlc, partition  # noqa: E402
from nlcsplit.step_f_dispersion import KCAL  # noqa: E402
from nlcsplit.step_h_s22 import DATA, NUMKEYS, build, geomlib_sub  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
BASIS = "6-31g*"
LEVEL = 1
SCHEMES_FAMILY = ("becke", "becke-becke-rad", "becke-treutler", "stratmann")
SCHEMES_ALL6 = SCHEMES_FAMILY + ("voronoi", "hirshfeld-spherical")
XCS = ("wb97m_v", "b97m_v")

_C_SRC = r"""
#include <stdlib.h>
#ifdef _OPENMP
#include <omp.h>
#endif

int vv10_monolithic_and_tile(
    int n, int i0, int i1,
    const double *x, const double *y, const double *z,
    const double *w0, const double *kap, const double *wr,
    double *phi_tile,
    double *e_nl_ref_out
) {
    double ref_sum = 0.0;
    int bi_cnt = i1 - i0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+:ref_sum)
#endif
    for (int ii = 0; ii < bi_cnt; ++ii) {
        int i = i0 + ii;
        double xi = x[i], yi = y[i], zi = z[i];
        double w0i = w0[i], ki = kap[i], wri = wr[i];
        double *row_phi = phi_tile + (size_t)ii * (size_t)n;
        for (int j = 0; j < n; ++j) {
            double dx = xi - x[j];
            double dy = yi - y[j];
            double dz = zi - z[j];
            double r2 = dx * dx + dy * dy + dz * dz;
            double g = w0i * r2 + ki;
            double gp = w0[j] * r2 + kap[j];
            double phi = -1.5 / (g * gp * (g + gp));
            row_phi[j] = phi;
            ref_sum += 0.5 * phi * wri * wr[j];
        }
    }
    *e_nl_ref_out += ref_sum;
    return 0;
}
"""


def _load_fast_kernel():
    cc = shutil.which("gcc") or shutil.which("cc")
    if not cc:
        return None
    tmpdir = tempfile.mkdtemp(prefix="wo2_kern_")
    atexit.register(lambda: shutil.rmtree(tmpdir, ignore_errors=True))
    cpath = os.path.join(tmpdir, "kern.c")
    sopath = os.path.join(tmpdir, "kern.so")
    with open(cpath, "w", encoding="utf-8") as fh:
        fh.write(_C_SRC)
    cmd = [cc, "-O3", "-fopenmp", "-shared", "-fPIC", cpath, "-o", sopath, "-lm"]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        cmd_no_omp = [cc, "-O3", "-shared", "-fPIC", cpath, "-o", sopath, "-lm"]
        res = subprocess.run(cmd_no_omp, capture_output=True, text=True)
        if res.returncode != 0:
            return None
    lib = ctypes.CDLL(sopath)
    dp = ctypes.POINTER(ctypes.c_double)
    lib.vv10_monolithic_and_tile.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        dp, dp, dp, dp, dp, dp, dp, dp,
    ]
    lib.vv10_monolithic_and_tile.restype = ctypes.c_int
    return lib


_FAST_LIB = _load_fast_kernel()


def _monolithic_e_nl(coords, wr, w0, kap, idx, block=256) -> float:
    n_kept = len(idx)
    if n_kept == 0:
        return 0.0
    if _FAST_LIB is None:
        return float(nlc.pair_energy(coords, wr, w0, kap, idx, idx, block=block))
    cK = np.ascontiguousarray(coords[idx], dtype=np.float64)
    xK = np.ascontiguousarray(cK[:, 0])
    yK = np.ascontiguousarray(cK[:, 1])
    zK = np.ascontiguousarray(cK[:, 2])
    w0K = np.ascontiguousarray(w0[idx], dtype=np.float64)
    kK = np.ascontiguousarray(kap[idx], dtype=np.float64)
    wrK = np.ascontiguousarray(wr[idx], dtype=np.float64)
    phi_tile = np.empty((block, n_kept), dtype=np.float64)
    ref = np.zeros(1, dtype=np.float64)
    dp = ctypes.POINTER(ctypes.c_double)
    for i0 in range(0, n_kept, block):
        i1 = min(i0 + block, n_kept)
        _FAST_LIB.vv10_monolithic_and_tile(
            n_kept, i0, i1,
            xK.ctypes.data_as(dp), yK.ctypes.data_as(dp), zK.ctypes.data_as(dp),
            w0K.ctypes.data_as(dp), kK.ctypes.data_as(dp), wrK.ctypes.data_as(dp),
            phi_tile.ctypes.data_as(dp), ref.ctypes.data_as(dp),
        )
    return float(ref[0])


def batched_fragment_inter_all6(coords, weights, rho, sigma, frags, soft_all, b, C, block=256):
    """Evaluate (intra0, intra1, inter01, e_nl, e_nl_ref) for all 6 schemes in one Phi pass."""
    n_schemes = len(soft_all)
    w0, kap, keep = nlc.vv10_fields(rho, sigma, b, C, nlc.RHO_FLOOR)
    idx = np.where(keep)[0]
    n_kept = len(idx)
    cK = np.ascontiguousarray(coords[idx], dtype=np.float64)
    xK = np.ascontiguousarray(cK[:, 0])
    yK = np.ascontiguousarray(cK[:, 1])
    zK = np.ascontiguousarray(cK[:, 2])
    w0K = np.ascontiguousarray(w0[idx], dtype=np.float64)
    kK = np.ascontiguousarray(kap[idx], dtype=np.float64)
    wrK = np.ascontiguousarray((weights * rho)[idx], dtype=np.float64)

    f0, f1 = frags[0], frags[1]
    FW = np.zeros((2 * n_schemes, n_kept), dtype=np.float64)
    for k in range(n_schemes):
        SK = soft_all[k, :, idx]  # note: numpy fancy indexing (n_kept, natm) -> transpose!
        if SK.shape[0] == n_kept:
            SK = SK.T
        FW[2 * k] = SK[f0].sum(axis=0) * wrK
        FW[2 * k + 1] = SK[f1].sum(axis=0) * wrK

    M = np.zeros((2 * n_schemes, 2 * n_schemes), dtype=np.float64)
    ref = np.zeros(1, dtype=np.float64)
    if _FAST_LIB is not None:
        phi_tile = np.empty((block, n_kept), dtype=np.float64)
        dp = ctypes.POINTER(ctypes.c_double)
        for i0 in range(0, n_kept, block):
            i1 = min(i0 + block, n_kept)
            bi = i1 - i0
            _FAST_LIB.vv10_monolithic_and_tile(
                n_kept, i0, i1,
                xK.ctypes.data_as(dp), yK.ctypes.data_as(dp), zK.ctypes.data_as(dp),
                w0K.ctypes.data_as(dp), kK.ctypes.data_as(dp), wrK.ctypes.data_as(dp),
                phi_tile.ctypes.data_as(dp), ref.ctypes.data_as(dp),
            )
            T = phi_tile[:bi, :] @ FW.T
            M += 0.5 * (FW[:, i0:i1] @ T)
        e_nl_ref = float(ref[0])
    else:
        r2K = np.einsum("ij,ij->i", cK, cK)
        e_nl_ref = 0.0
        for i0 in range(0, n_kept, block):
            i1 = min(i0 + block, n_kept)
            A = cK[i0:i1]
            R2 = r2K[i0:i1][:, None] + r2K[None, :] - 2.0 * (A @ cK.T)
            np.maximum(R2, 0.0, out=R2)
            g = R2 * w0K[i0:i1][:, None] + kK[i0:i1][:, None]
            gp = R2 * w0K[None, :] + kK[None, :]
            phi = -1.5 / (g * gp * (g + gp))
            e_nl_ref += float(0.5 * np.dot(phi @ wrK, wrK[i0:i1]))
            T = phi @ FW.T
            M += 0.5 * (FW[:, i0:i1] @ T)
    M = 0.5 * (M + M.T)
    results = []
    for k in range(n_schemes):
        i00 = float(M[2 * k, 2 * k])
        i11 = float(M[2 * k + 1, 2 * k + 1])
        i01 = float(2.0 * M[2 * k, 2 * k + 1])
        enl = i00 + i11 + i01
        results.append({
            "intra": (i00, i11),
            "inter01": i01,
            "E_nl": enl,
            "E_nl_ref": e_nl_ref,
            "closure_err_ha": abs(enl - e_nl_ref),
        })
    return results


def _sha256_file(path: str) -> str:
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def _finite(obj):
    if isinstance(obj, np.ndarray):
        return _finite(obj.tolist())
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        if not np.isfinite(v):
            raise ValueError(f"Non-finite float encountered: {v!r}")
        return v
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, dict):
        return {k: _finite(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_finite(v) for v in obj]
    return obj


def eval_terms(mol, xc: str, level: int = LEVEL) -> dict:
    """Evaluate SCF total energy and independent VV10 NLC cross-check for any VV10 functional."""
    mf = dft.RKS(mol)
    mf.xc = xc
    mf.grids.level = level
    mf.kernel()
    if not mf.converged:
        raise RuntimeError(f"SCF did not converge for {xc}")
    dm = mf.make_rdm1()
    ni = mf._numint
    X, W = mf.grids.coords, mf.grids.weights
    ao = ni.eval_ao(mol, X, deriv=1)
    rho4 = ni.eval_rho(mol, ao, dm, xctype="GGA")
    rho0 = np.asarray(rho4[0], dtype=float)
    sig = np.asarray(rho4[1] ** 2 + rho4[2] ** 2 + rho4[3] ** 2, dtype=float)

    e_nlc_pyscf = float(numint.nr_nlc_vxc(ni, mol, mf.grids, mf.xc, dm)[1])
    b, C = ni.nlc_coeff(mf.xc)[0][0]
    w0, kap, keep = nlc.vv10_fields(rho0, sig, b=b, C=C)
    wr = W * rho0
    idx = np.where(keep)[0]
    beta = (1.0 / 32.0) * (3.0 / (b * b)) ** nlc.BETA_EXP
    e_loc = float(nlc.local_term(beta, wr))
    e_nlc_mine = _monolithic_e_nl(X, wr, w0, kap, idx) + e_loc

    vhf = mf.get_veff(mol, dm)
    e_xc = float(vhf.exc)
    e1 = float(np.einsum("ij,ji->", mf.get_hcore(), dm))
    e_nuc = float(mf.energy_nuc())
    ecoul = float(vhf.ecoul)
    e_tot = float(mf.e_tot)

    kernel_diff_kcal = abs(e_nlc_pyscf - e_nlc_mine) * KCAL
    closure_ha = abs(e_tot - (e_nuc + e1 + ecoul + e_xc))
    if kernel_diff_kcal > 1e-4 or closure_ha > 1e-8:
        raise AssertionError(
            f"{xc} internal mismatch: kernel_diff={kernel_diff_kcal:.3e} kcal/mol, "
            f"e_tot_closure={closure_ha:.3e} Ha"
        )

    return {
        "e_xc": e_xc,
        "e_nlc": e_nlc_pyscf,
        "e_loc": e_loc,
        "e1": e1,
        "ecoul": ecoul,
        "e_nuc": e_nuc,
        "e_tot": e_tot,
        "b": float(b),
        "C": float(C),
        "kernel_diff_kcal": kernel_diff_kcal,
        "closure_err_ha": closure_ha,
        "mf": mf,
        "coords": X,
        "weights": W,
        "rho": rho0,
        "sigma": sig,
    }


def _superposition(mol, frags, xc: str) -> tuple[dict, dict]:
    d = eval_terms(mol, xc)
    m = {k: 0.0 for k in NUMKEYS}
    max_sub_kdiff = d["kernel_diff_kcal"]
    max_sub_clos = d["closure_err_ha"]
    for f in frags:
        sub = geomlib_sub(mol, f)
        s = eval_terms(sub, xc)
        for k in NUMKEYS:
            m[k] += s[k]
        max_sub_kdiff = max(max_sub_kdiff, s["kernel_diff_kcal"])
        max_sub_clos = max(max_sub_clos, s["closure_err_ha"])
    summary = {
        "dtot": (d["e_tot"] - m["e_tot"]) * KCAL,
        "dxc": (d["e_xc"] - m["e_xc"]) * KCAL,
        "dnlc": (d["e_nlc"] - m["e_nlc"]) * KCAL,
        "dloc_residual": (d["e_loc"] - m["e_loc"]) * KCAL,
        "max_kernel_diff_kcal": max_sub_kdiff,
        "max_scf_closure_ha": max_sub_clos,
    }
    return d, summary


def run_preflight(log) -> dict:
    log("=== PREFLIGHT CONTROL GATE ===")
    # 1. wB97X-V water dimer vs step_h baseline (-0.5935, P_frz(becke) = -0.6012)
    mol_w, frags_w, _ = build("水二聚体")
    dw_x, sum_x = _superposition(mol_w, frags_w, "wb97x_v")
    S_becke = partition.scheme_factors(mol_w, dw_x["coords"], scheme="becke", basis=BASIS)
    res_w = nlc.fragment_decomposition(
        dw_x["coords"], dw_x["weights"], dw_x["rho"], dw_x["sigma"],
        frags_w, b=dw_x["b"], C=dw_x["C"], soft=S_becke, closure_check=True,
    )
    p_becke_x = float(res_w["inter"][(0, 1)] * KCAL)
    err_dnlc_x = abs(sum_x["dnlc"] - (-0.5934947874882619))
    err_p_x = abs(p_becke_x - (-0.6012148492993636))
    log(
        f"  [CTRL-1] wb97x_v (H2O)2: dE_NLC={sum_x['dnlc']:+.6f} (err {err_dnlc_x:.2e}), "
        f"P_frz(becke)={p_becke_x:+.6f} (err {err_p_x:.2e})"
    )
    assert err_dnlc_x <= 1e-3 and err_p_x <= 1e-3, "CTRL-1 failed!"

    # 2. wB97M-V water dimer & methane dimer vs ORCA references (-0.5965, -0.5188)
    dw_m, sum_wm = _superposition(mol_w, frags_w, "wb97m_v")
    mol_c, frags_c, _ = build("甲烷二聚体")
    dc_m, sum_cm = _superposition(mol_c, frags_c, "wb97m_v")
    err_wm_orca = abs(sum_wm["dnlc"] - (-0.5965))
    err_cm_orca = abs(sum_cm["dnlc"] - (-0.5188))
    log(
        f"  [CTRL-2] wb97m_v (H2O)2: dE_NLC={sum_wm['dnlc']:+.6f} vs ORCA -0.5965 (diff {err_wm_orca:.4f}); "
        f"(CH4)2: dE_NLC={sum_cm['dnlc']:+.6f} vs ORCA -0.5188 (diff {err_cm_orca:.4f})"
    )
    assert err_wm_orca <= 1e-3 and err_cm_orca <= 1e-3, "CTRL-2 ORCA check failed!"
    log("=== PREFLIGHT PASSED ===")
    log("")
    return {
        "wb97x_v_h2o_dnlc": sum_x["dnlc"],
        "wb97x_v_h2o_p_frz_becke": p_becke_x,
        "wb97m_v_h2o_dnlc": sum_wm["dnlc"],
        "wb97m_v_ch4_dnlc": sum_cm["dnlc"],
        "_cache_wb97m_v": {
            "水二聚体": (mol_w, frags_w, dw_m, sum_wm),
            "甲烷二聚体": (mol_c, frags_c, dc_m, sum_cm),
        },
    }


def main() -> int:
    utc_start = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    lines = []

    def log(msg: str) -> None:
        print(msg, flush=True)
        lines.append(msg)

    log("# artifact_kind=wo2_multifunc_s22")
    log(f"# start_utc={utc_start}")
    log(f"# python={sys.version.split()[0]} numpy={np.__version__} pyscf={pyscf.__version__}")
    log(f"# fast_c_kernel={'enabled' if _FAST_LIB is not None else 'numpy-fallback'}")
    mod_hashes = {
        rel: _sha256_file(os.path.join(ROOT, rel))
        for rel in ("nlcsplit/nlc.py", "nlcsplit/partition.py", "nlcsplit/geomlib.py")
    }
    log(f"# basis={BASIS} level={LEVEL} geometry_source={DATA}")
    log("")

    pre = run_preflight(log)
    cache_m = pre.pop("_cache_wb97m_v")

    rows = []
    for xc in XCS:
        log(f"=== FUNCTIONAL: {xc} ===")
        for sys_idx, name in enumerate(geomlib.S22):
            name_en = geomlib.S22_EN[name]
            if xc == "wb97m_v" and name in cache_m:
                mol, frags, d, sup = cache_m[name]
                _, _, dmin = build(name)
            else:
                mol, frags, dmin = build(name)
                d, sup = _superposition(mol, frags, xc)

            assert (d["b"], d["C"]) == (6.0, 0.01), f"{xc}: unexpected (b,C)={(d['b'], d['C'])}"
            coords, weights, rho, sigma = d["coords"], d["weights"], d["rho"], d["sigma"]

            soft_all = np.stack([
                partition.scheme_factors(mol, coords, scheme=s, basis=BASIS)
                for s in SCHEMES_ALL6
            ], axis=0)
            batched = batched_fragment_inter_all6(
                coords, weights, rho, sigma, frags, soft_all, d["b"], d["C"]
            )
            if xc == XCS[0] and sys_idx == 0:
                ref_py = nlc.fragment_decomposition(
                    coords, weights, rho, sigma, frags,
                    b=d["b"], C=d["C"], soft=soft_all[0], closure_check=True,
                )
                diff_py = abs(batched[0]["inter01"] - ref_py["inter"][(0, 1)]) * KCAL
                assert diff_py < 1e-12, f"Python cross-check failed: {diff_py}"

            pint = {}
            max_pair_clos = 0.0
            for k, scheme in enumerate(SCHEMES_ALL6):
                max_pair_clos = max(max_pair_clos, batched[k]["closure_err_ha"])
                pint[scheme] = float(batched[k]["inter01"] * KCAL)
            assert max_pair_clos < 1e-10, f"{xc}/{name}: fragment closure err {max_pair_clos}"

            dxc = sup["dxc"]
            dnlc = sup["dnlc"]
            dxc_rest = dxc - dnlc
            cancel = (dxc == 0.0) or (abs(dnlc / dxc) > 2.0)
            share_pct = None if cancel else float(100.0 * dnlc / dxc)

            fam_vals = [pint[s] for s in SCHEMES_FAMILY]
            all6_vals = [pint[s] for s in SCHEMES_ALL6]
            span_fam = max(fam_vals) - min(fam_vals)
            span_all6 = max(all6_vals) - min(all6_vals)
            p_over_dsup = pint["becke"] / dnlc if abs(dnlc) > 1e-12 else 0.0

            share_s = "n/a (denominator-cancel)" if share_pct is None else f"{share_pct:5.1f}%"
            log(
                f"  {xc:8s} {name:10s} ({name_en:18s}) "
                f"dE_int={sup['dtot']:+7.3f} dE_xc={dxc:+7.3f} dE_NLC={dnlc:+7.3f} "
                f"dE_xc_rest={dxc_rest:+7.3f} share={share_s:24s} "
                f"P_frz(becke)={pint['becke']:+7.3f} P/dsup={p_over_dsup:5.2f} "
                f"span_fam={span_fam:6.4f} span_all6={span_all6:6.4f} "
                f"kdiff={sup['max_kernel_diff_kcal']:.1e} clos={max_pair_clos:.1e}"
            )
            rows.append({
                "xc": xc,
                "name": name,
                "name_en": name_en,
                "natm": mol.natm,
                "dmin": float(dmin),
                "b": d["b"],
                "C": d["C"],
                "dtot": sup["dtot"],
                "dxc": dxc,
                "dnlc": dnlc,
                "dxc_rest": dxc_rest,
                "dloc_residual": sup["dloc_residual"],
                "denominator_cancel": bool(cancel),
                "share_pct": share_pct,
                "pint": pint,
                "span_family": span_fam,
                "span_all6": span_all6,
                "p_frz_over_dsup": p_over_dsup,
                "kernel_diff_kcal": sup["max_kernel_diff_kcal"],
                "scf_closure_err_ha": sup["max_scf_closure_ha"],
                "closure_err_ha": max_pair_clos,
                "level": LEVEL,
                "basis": BASIS,
            })
        log("")

    utc_end = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    lines.append(f"# exit=0 at {utc_end}")
    out_text = "\n".join(lines) + "\n"

    payload = _finite({
        "artifact_kind": "wo2_multifunc_s22",
        "start_utc": utc_start,
        "end_utc": utc_end,
        "basis": BASIS,
        "level": LEVEL,
        "geometry_source": DATA,
        "pyscf_version": pyscf.__version__,
        "numpy_version": np.__version__,
        "module_sha256": mod_hashes,
        "preflight": pre,
        "functionals": list(XCS),
        "schemes_family": list(SCHEMES_FAMILY),
        "schemes_all6": list(SCHEMES_ALL6),
        "rows": rows,
    })

    out_name = f"{stamp}_multifunc_s22.out"
    rc_name = f"{out_name}.rc"
    json_name = "multifunc_s22.json"
    with open(os.path.join(HERE, out_name), "w", encoding="utf-8") as fh:
        fh.write(out_text)
    with open(os.path.join(HERE, rc_name), "w", encoding="utf-8") as fh:
        fh.write("0\n")
    with open(os.path.join(HERE, json_name), "w", encoding="utf-8") as fh:
        json.dump(payload, fh, ensure_ascii=False, indent=1, allow_nan=False)

    manifest_files = sorted(
        f for f in os.listdir(HERE)
        if os.path.isfile(os.path.join(HERE, f)) and f != "MANIFEST.sha256"
    )
    with open(os.path.join(HERE, "MANIFEST.sha256"), "w", encoding="utf-8", newline="\n") as fh:
        for fname in manifest_files:
            digest = _sha256_file(os.path.join(HERE, fname))
            fh.write(f"{digest}  {fname}\n")
    print(f"Wrote {out_name}, {rc_name}, {json_name}, MANIFEST.sha256 ({len(manifest_files)} entries)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
