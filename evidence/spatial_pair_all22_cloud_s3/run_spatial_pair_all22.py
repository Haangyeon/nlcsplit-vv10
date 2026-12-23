"""WO1 production run: real-space distance spectra E_AB(R), atom-pair matrices E_ab,
and 6-scheme attribution (Becke-4 + Voronoi + spherical Hirshfeld) across all 8 S22 systems.

Uses a fused C99+OpenMP tile evaluator (with pure-NumPy fallback) to evaluate all 6 schemes'
atom-pair matrices and 41-bin distance spectra in a single O(N^2) kernel pass per system,
cross-verified on (H2O)2 against nlcsplit.nlc to < 1e-12 kcal/mol and closed on every system
against the independent monolithic full-grid E_nl_ref (< 1e-10 Ha).

Archives evidence/spatial_pair/<UTC>_spatial_pair_s22.out, .out.rc, spatial_pair_s22.json,
and MANIFEST.sha256.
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

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)

from nlcsplit import geomlib, nlc, partition  # noqa: E402
from nlcsplit.step_f_dispersion import KCAL  # noqa: E402
from nlcsplit.step_h_s22 import DATA, build  # noqa: E402

# --- CLOUD PATCH (R8 #5): evaluate ALL 22 S22 systems (or a subset via env S22_SUBSET="01,02,...") instead of the fixed 8.
# Geometry files are S22DIR/S22_XX.xyz (official GMTKN55 v1 structures; byte-identical to mb_vv10_handoff/geoms/s22_geoms).
# Everything else (grid level, XC, schemes, bins, C kernel) is unchanged from evidence/spatial_pair/run_spatial_pair_s22.py.
_IDS = os.environ.get("S22_SUBSET", ",".join(f"{i:02d}" for i in range(1, 23))).split(",")
geomlib.S22 = {f"S22_{i}": f"S22_{i}.xyz" for i in _IDS}
geomlib.S22_EN = {k: k for k in geomlib.S22}
# --- END CLOUD PATCH

HERE = os.path.dirname(os.path.abspath(__file__))
SCHEMES_FAMILY = ("becke", "becke-becke-rad", "becke-treutler", "stratmann")
SCHEMES_ALL6 = SCHEMES_FAMILY + ("voronoi", "hirshfeld-spherical")
XC = "wb97x_v"
BASIS = "6-31g*"
LEVEL = 1
B_PARAM = 6.0
C_PARAM = 0.01
BIN_EDGES_FINITE = [round(0.25 * i, 2) for i in range(41)]  # 0.00 .. 10.00 Angstrom
BIN_EDGES = np.array(BIN_EDGES_FINITE + [np.inf], dtype=float)
NBINS = len(BIN_EDGES) - 1  # 41 bins (last is [10.0, inf))

_C_SRC = r"""
#include <math.h>
#include <stdlib.h>
#ifdef _OPENMP
#include <omp.h>
#endif

int vv10_tile_bin_and_fill(
    int n, int i0, int i1,
    const double *x, const double *y, const double *z,
    const double *w0, const double *kap, const double *wr,
    int n_schemes, int nbins,
    const double *edges2,
    const double *FA, const double *FB,
    double *phi_tile,
    double *e_nl_ref_out,
    double *bin_out
) {
    int nthr = 1;
#ifdef _OPENMP
    nthr = omp_get_max_threads();
    if (nthr < 1) nthr = 1;
#endif
    int stride = n_schemes * nbins;
    double *thr_bins = (double *)calloc((size_t)nthr * (size_t)stride, sizeof(double));
    if (!thr_bins) return -1;
    double ref_sum = 0.0;
    double e_lo = edges2[0];
    double e_hi = edges2[nbins];

#ifdef _OPENMP
#pragma omp parallel reduction(+:ref_sum)
#endif
    {
        int tid = 0;
#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        double *local_bins = thr_bins + (size_t)tid * (size_t)stride;
        int bi_cnt = i1 - i0;
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int ii = 0; ii < bi_cnt; ++ii) {
            int i = i0 + ii;
            double xi = x[i], yi = y[i], zi = z[i];
            double w0i = w0[i], ki = kap[i], wri = wr[i];
            double *row_phi = phi_tile + (size_t)ii * (size_t)n;
            double fai[16];
            for (int k = 0; k < n_schemes; ++k) {
                fai[k] = FA[(size_t)k * (size_t)n + (size_t)i];
            }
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
                if (r2 >= e_lo && r2 < e_hi) {
                    int lo = 0, hi = nbins;
                    while (lo + 1 < hi) {
                        int mid = (lo + hi) >> 1;
                        if (r2 >= edges2[mid]) lo = mid;
                        else hi = mid;
                    }
                    for (int k = 0; k < n_schemes; ++k) {
                        double c = phi * fai[k] * FB[(size_t)k * (size_t)n + (size_t)j];
                        local_bins[(size_t)k * (size_t)nbins + (size_t)lo] += c;
                    }
                }
            }
        }
    }

    for (int t = 0; t < nthr; ++t) {
        const double *lb = thr_bins + (size_t)t * (size_t)stride;
        for (int m = 0; m < stride; ++m) bin_out[m] += lb[m];
    }
    *e_nl_ref_out += ref_sum;
    free(thr_bins);
    return 0;
}
"""


def _load_fast_kernel():
    cc = shutil.which("gcc") or shutil.which("cc")
    if not cc:
        return None
    tmpdir = tempfile.mkdtemp(prefix="wo1_kern_")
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
    lib.vv10_tile_bin_and_fill.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        dp, dp, dp, dp, dp, dp,
        ctypes.c_int, ctypes.c_int,
        dp, dp, dp, dp, dp, dp,
    ]
    lib.vv10_tile_bin_and_fill.restype = ctypes.c_int
    return lib


_FAST_LIB = _load_fast_kernel()


def evaluate_all_schemes_batched(
    coords: np.ndarray,
    weights: np.ndarray,
    rho: np.ndarray,
    sigma: np.ndarray,
    natm: int,
    frags: list[list[int]],
    soft_all: np.ndarray,
    b: float,
    C: float,
    edges: np.ndarray,
    block: int = 256,
) -> tuple[float, np.ndarray, np.ndarray]:
    """Simultaneously compute E_nl_ref, (K, natm, natm) E_atoms, and (K, nbins) bin_e."""
    n_schemes = len(soft_all)
    nbins = len(edges) - 1
    w0, kap, keep = nlc.vv10_fields(rho, sigma, b, C, nlc.RHO_FLOOR)
    idx = np.where(keep)[0]
    n_kept = len(idx)
    cK = np.ascontiguousarray(coords[idx], dtype=np.float64)
    xK = np.ascontiguousarray(cK[:, 0], dtype=np.float64)
    yK = np.ascontiguousarray(cK[:, 1], dtype=np.float64)
    zK = np.ascontiguousarray(cK[:, 2], dtype=np.float64)
    w0K = np.ascontiguousarray(w0[idx], dtype=np.float64)
    kK = np.ascontiguousarray(kap[idx], dtype=np.float64)
    wrK = np.ascontiguousarray((weights * rho)[idx], dtype=np.float64)

    edges_bohr2 = np.ascontiguousarray(
        np.where(np.isfinite(edges), (edges / nlc.BOHR_TO_ANG) ** 2, np.inf),
        dtype=np.float64,
    )

    f0, f1 = frags[0], frags[1]
    SK = np.ascontiguousarray(soft_all[:, :, idx], dtype=np.float64)  # (K, natm, n_kept)
    FA = np.ascontiguousarray(SK[:, f0, :].sum(axis=1) * wrK[None, :], dtype=np.float64)
    FB = np.ascontiguousarray(SK[:, f1, :].sum(axis=1) * wrK[None, :], dtype=np.float64)
    FW = np.ascontiguousarray((SK * wrK[None, None, :]).reshape(n_schemes * natm, n_kept), dtype=np.float64)

    E_mats = np.zeros((n_schemes, natm, natm), dtype=np.float64)
    bin_e = np.zeros((n_schemes, nbins), dtype=np.float64)
    e_nl_ref = 0.0

    if _FAST_LIB is not None:
        phi_tile = np.empty((block, n_kept), dtype=np.float64)
        ref_scalar = np.zeros(1, dtype=np.float64)
        dp = ctypes.POINTER(ctypes.c_double)
        for i0 in range(0, n_kept, block):
            i1 = min(i0 + block, n_kept)
            bi = i1 - i0
            rc = _FAST_LIB.vv10_tile_bin_and_fill(
                n_kept, i0, i1,
                xK.ctypes.data_as(dp), yK.ctypes.data_as(dp), zK.ctypes.data_as(dp),
                w0K.ctypes.data_as(dp), kK.ctypes.data_as(dp), wrK.ctypes.data_as(dp),
                n_schemes, nbins,
                edges_bohr2.ctypes.data_as(dp),
                FA.ctypes.data_as(dp), FB.ctypes.data_as(dp),
                phi_tile.ctypes.data_as(dp),
                ref_scalar.ctypes.data_as(dp),
                bin_e.ctypes.data_as(dp),
            )
            if rc != 0:
                raise MemoryError("C kernel allocation failed")
            pview = phi_tile[:bi, :]
            T = pview @ FW.T  # (bi, K*natm)
            for k in range(n_schemes):
                s0, s1 = k * natm, (k + 1) * natm
                E_mats[k] += 0.5 * (FW[s0:s1, i0:i1] @ T[:, s0:s1])
        e_nl_ref = float(ref_scalar[0])
    else:
        r2K = np.einsum("ij,ij->i", cK, cK)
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
            for k in range(n_schemes):
                s0, s1 = k * natm, (k + 1) * natm
                E_mats[k] += 0.5 * (FW[s0:s1, i0:i1] @ T[:, s0:s1])
            bidx = np.searchsorted(edges_bohr2, R2.ravel(), side="right") - 1
            valid = (bidx >= 0) & (bidx < nbins)
            if np.any(valid):
                b_val = bidx[valid]
                p_flat = phi.ravel()[valid]
                for k in range(n_schemes):
                    contrib = ((FA[k, i0:i1][:, None] * phi) * FB[k, :][None, :]).ravel()[valid]
                    bin_e[k] += np.bincount(b_val, weights=contrib, minlength=nbins)

    E_atoms = 0.5 * (E_mats + np.swapaxes(E_mats, 1, 2))
    return e_nl_ref, E_atoms, bin_e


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


def _band_sums(bin_vals_kcal: np.ndarray) -> dict:
    total = float(bin_vals_kcal.sum())
    short = float(bin_vals_kcal[:14].sum())
    mid = float(bin_vals_kcal[14:20].sum())
    far = float(bin_vals_kcal[20:].sum())
    denom = total if abs(total) > 1e-12 else 1.0
    return {
        "short_lt_3_5_kcal": short,
        "mid_3_5_to_5_0_kcal": mid,
        "long_ge_5_0_kcal": far,
        "short_pct": 100.0 * short / denom,
        "mid_pct": 100.0 * mid / denom,
        "long_pct": 100.0 * far / denom,
    }


def run_all() -> tuple[str, dict]:
    utc_start = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    lines = []

    def log(msg: str) -> None:
        print(msg, flush=True)
        lines.append(msg)

    log("# artifact_kind=wo1_spatial_pair_s22")
    log(f"# start_utc={utc_start}")
    log(f"# python={sys.version.split()[0]} numpy={np.__version__} pyscf={pyscf.__version__}")
    log(
        "# threads "
        f"OMP={os.environ.get('OMP_NUM_THREADS')} "
        f"OPENBLAS={os.environ.get('OPENBLAS_NUM_THREADS')} "
        f"MKL={os.environ.get('MKL_NUM_THREADS')}"
    )
    log(f"# fast_c_kernel={'enabled' if _FAST_LIB is not None else 'numpy-fallback'}")
    mod_hashes = {
        rel: _sha256_file(os.path.join(ROOT, rel))
        for rel in ("nlcsplit/nlc.py", "nlcsplit/partition.py", "nlcsplit/geomlib.py")
    }
    for rel, h in mod_hashes.items():
        log(f"# sha256 {rel} = {h}")
    log(f"# xc={XC} basis={BASIS} level={LEVEL} geometry_source={DATA}")
    log("")

    systems_out = []
    for sys_idx, name in enumerate(geomlib.S22):
        name_en = geomlib.S22_EN[name]
        mol, frags, dmin = build(name)
        print(f"  -> starting SCF for {name} ({name_en}, natm={mol.natm}) ...", flush=True)
        mf, coords, weights, rho, sigma = partition.scf_grid(
            mol, xc=XC, level=LEVEL, basis=BASIS
        )
        assert mf.converged, f"{name}: SCF failed to converge"
        ni = mf._numint
        b, C = ni.nlc_coeff(mf.xc)[0][0]
        assert (float(b), float(C)) == (B_PARAM, C_PARAM), f"Unexpected VV10 params: {(b, C)}"

        log(
            f"=== {name} ({name_en}) natm={mol.natm} npts={len(coords)} "
            f"dmin={dmin:.4f} A e_tot={mf.e_tot:.8f} Ha ==="
        )
        f0, f1 = frags[0], frags[1]
        soft_all = np.stack([
            partition.scheme_factors(mol, coords, scheme=s, basis=BASIS)
            for s in SCHEMES_ALL6
        ], axis=0)
        for k, s in enumerate(SCHEMES_ALL6):
            assert np.abs(soft_all[k].sum(axis=0) - 1.0).max() < 1e-8, f"{name}/{s}: unnormalized"

        e_nl_ref_ha, E_atoms_ha, bin_e_ha = evaluate_all_schemes_batched(
            coords, weights, rho, sigma, mol.natm, frags, soft_all, b, C, BIN_EDGES
        )

        # On water dimer (first system), cross-verify C+batched path against pure-Python nlc.py (<1e-12 kcal/mol)
        if sys_idx == 0:
            ap_py = nlc.atom_pair_decomposition(
                coords, weights, rho, sigma, mol.natm, frags,
                b=b, C=C, soft=soft_all[0], closure_check=True,
            )
            db_py = nlc.distance_binned_inter_energy(
                coords, weights, rho, sigma, frags, BIN_EDGES,
                b=b, C=C, soft=soft_all[0], unit="Angstrom", ref_inter=ap_py["inter"],
            )
            diff_ap = float(np.abs(E_atoms_ha[0] - ap_py["E_atom"]).max() * KCAL)
            diff_bin = float(np.abs(bin_e_ha[0] - db_py["bin_energies"]).max() * KCAL)
            assert diff_ap < 1e-12 and diff_bin < 1e-12, f"Python cross-check failed: {diff_ap}, {diff_bin}"
            log(f"  [PYTHON-XCHECK] vs nlcsplit.nlc max_diff_atom={diff_ap:.2e}, max_diff_bin={diff_bin:.2e} kcal/mol")

        scheme_rows = {}
        for k, scheme in enumerate(SCHEMES_ALL6):
            Ea = E_atoms_ha[k]
            intra0 = float(Ea[np.ix_(f0, f0)].sum())
            intra1 = float(Ea[np.ix_(f1, f1)].sum())
            inter01 = float(2.0 * Ea[np.ix_(f0, f1)].sum())
            e_nl_ha = float(Ea.sum())
            closure_err_ha = abs(e_nl_ha - e_nl_ref_ha)
            agg_err_ha = abs((intra0 + intra1 + inter01) - e_nl_ref_ha)
            bin_total_ha = float(bin_e_ha[k].sum())
            bin_err_ha = abs(bin_total_ha - inter01)
            assert closure_err_ha < 1e-10, f"{name}/{scheme}: atom closure err {closure_err_ha}"
            assert agg_err_ha < 1e-10, f"{name}/{scheme}: agg closure err {agg_err_ha}"
            assert bin_err_ha < 1e-11, f"{name}/{scheme}: bin closure err {bin_err_ha}"

            e_atom_inter_kcal = (2.0 * Ea[np.ix_(f0, f1)]) * KCAL
            bin_kcal = bin_e_ha[k] * KCAL
            cum_kcal = np.cumsum(bin_kcal)
            bands = _band_sums(bin_kcal)
            eab_kcal = inter01 * KCAL

            scheme_rows[scheme] = {
                "e_ab_kcal": eab_kcal,
                "e_nl_kcal": e_nl_ha * KCAL,
                "e_nl_ref_kcal": e_nl_ref_ha * KCAL,
                "closure_err_ha": closure_err_ha,
                "bin_closure_err_ha": bin_err_ha,
                "e_atom_inter_kcal": e_atom_inter_kcal.tolist(),
                "bin_energies_kcal": bin_kcal.tolist(),
                "cum_energies_kcal": cum_kcal.tolist(),
                **bands,
            }
            log(
                f"  {scheme:20s} E_AB={eab_kcal:+8.4f}  "
                f"short(<3.5)={bands['short_lt_3_5_kcal']:+7.4f} ({bands['short_pct']:5.1f}%)  "
                f"mid(3.5-5)={bands['mid_3_5_to_5_0_kcal']:+7.4f} ({bands['mid_pct']:5.1f}%)  "
                f"long(>=5)={bands['long_ge_5_0_kcal']:+7.4f} ({bands['long_pct']:5.1f}%)  "
                f"clos={closure_err_ha:.1e}"
            )

        fam_vals = [scheme_rows[s]["e_ab_kcal"] for s in SCHEMES_FAMILY]
        all6_vals = [scheme_rows[s]["e_ab_kcal"] for s in SCHEMES_ALL6]
        span_fam = max(fam_vals) - min(fam_vals)
        span_all6 = max(all6_vals) - min(all6_vals)

        ap_fam = np.array([scheme_rows[s]["e_atom_inter_kcal"] for s in SCHEMES_FAMILY])
        ap_all6 = np.array([scheme_rows[s]["e_atom_inter_kcal"] for s in SCHEMES_ALL6])
        ap_span_fam = (ap_fam.max(axis=0) - ap_fam.min(axis=0)).tolist()
        ap_span_all6 = (ap_all6.max(axis=0) - ap_all6.min(axis=0)).tolist()

        bins_fam = np.array([scheme_rows[s]["bin_energies_kcal"] for s in SCHEMES_FAMILY])
        bins_all6 = np.array([scheme_rows[s]["bin_energies_kcal"] for s in SCHEMES_ALL6])
        bin_span_fam = (bins_fam.max(axis=0) - bins_fam.min(axis=0)).tolist()
        bin_span_all6 = (bins_all6.max(axis=0) - bins_all6.min(axis=0)).tolist()

        band_spans_fam = {
            bkey: (
                max(scheme_rows[s][bkey] for s in SCHEMES_FAMILY)
                - min(scheme_rows[s][bkey] for s in SCHEMES_FAMILY)
            )
            for bkey in ("short_lt_3_5_kcal", "mid_3_5_to_5_0_kcal", "long_ge_5_0_kcal")
        }
        band_spans_all6 = {
            bkey: (
                max(scheme_rows[s][bkey] for s in SCHEMES_ALL6)
                - min(scheme_rows[s][bkey] for s in SCHEMES_ALL6)
            )
            for bkey in ("short_lt_3_5_kcal", "mid_3_5_to_5_0_kcal", "long_ge_5_0_kcal")
        }

        l1_tot_fam = float(np.sum(bin_span_fam))
        l1_lt45_fam = float(np.sum(bin_span_fam[:18]))
        l1_lt45_all6 = float(np.sum(bin_span_all6[:18]))
        l1_tot_all6 = float(np.sum(bin_span_all6))

        log(
            f"  SUMMARY span_family={span_fam:.4f} span_all6={span_all6:.4f} kcal/mol  "
            f"band_spans_fam(short/mid/long)="
            f"{band_spans_fam['short_lt_3_5_kcal']:.4f}/"
            f"{band_spans_fam['mid_3_5_to_5_0_kcal']:.4f}/"
            f"{band_spans_fam['long_ge_5_0_kcal']:.4f}"
        )
        log("")

        systems_out.append({
            "name": name,
            "name_en": name_en,
            "natm": mol.natm,
            "symbols": [mol.atom_symbol(i) for i in range(mol.natm)],
            "fragments": frags,
            "dmin_angstrom": float(dmin),
            "npts": int(len(coords)),
            "e_tot_ha": float(mf.e_tot),
            "e_nl_ref_kcal": float(e_nl_ref_ha * KCAL),
            "span_family_kcal": span_fam,
            "span_all6_kcal": span_all6,
            "band_spans_family": band_spans_fam,
            "band_spans_all6": band_spans_all6,
            "l1_lt_4_5_pct_family": 100.0 * l1_lt45_fam / max(l1_tot_fam, 1e-15),
            "l1_lt_4_5_pct_all6": 100.0 * l1_lt45_all6 / max(l1_tot_all6, 1e-15),
            "atom_pair_span_family_kcal": ap_span_fam,
            "atom_pair_span_all6_kcal": ap_span_all6,
            "bin_span_family_kcal": bin_span_fam,
            "bin_span_all6_kcal": bin_span_all6,
            "schemes": scheme_rows,
        })

    utc_end = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    log(f"# exit=0 at {utc_end}")

    payload = {
        "artifact_kind": "wo1_spatial_pair_s22",
        "start_utc": utc_start,
        "end_utc": utc_end,
        "xc": XC,
        "basis": BASIS,
        "level": LEVEL,
        "b": B_PARAM,
        "C": C_PARAM,
        "geometry_source": DATA,
        "omp_num_threads": int(os.environ.get("OMP_NUM_THREADS", "1")),
        "pyscf_version": pyscf.__version__,
        "numpy_version": np.__version__,
        "module_sha256": mod_hashes,
        "schemes_family": list(SCHEMES_FAMILY),
        "schemes_all6": list(SCHEMES_ALL6),
        "bin_edges_finite_angstrom": BIN_EDGES_FINITE,
        "bin_tail": "[10.0, inf)",
        "systems": systems_out,
    }
    return "\n".join(lines) + "\n", _finite(payload)


def main() -> int:
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    out_text, payload = run_all()
    out_name = f"{stamp}_spatial_pair_s22.out"
    rc_name = f"{out_name}.rc"
    json_name = "spatial_pair_s22.json"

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
