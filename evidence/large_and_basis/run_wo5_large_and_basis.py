"""WO5 production run:
  Part A: Large extended noncovalent complexes from official GMTKN55 v1 (28-46 atoms:
          S22 #14 Indole...Benzene stack, S22 #7 A...T WC, S22 #15 A...T stack,
          ADIM6 #AD5 n-pentane dimer, ADIM6 #AD7 n-heptane dimer) at wB97X-V/6-31G* (level=1),
          6 reproducible schemes, 0.25 A bins out to 15.0 A + [15.0, inf) tail, two-zone split.
  Part B: Production basis & grid verification at wB97X-V/def2-TZVP (level=2) across all
          8 core S22 complexes, 6 reproducible schemes, 0.25 A bins + two-zone split.

Archives evidence/large_and_basis/<UTC>_wo5_large_and_basis.out, .out.rc,
wo5_large_and_basis.json, and binary-format MANIFEST.sha256.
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
import time
from datetime import datetime, timezone

os.environ.setdefault("OMP_NUM_THREADS", os.environ.get("SLURM_CPUS_PER_TASK", "32"))
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")

import numpy as np
import pyscf
from pyscf import dft, gto

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)

from nlcsplit import geomlib, nlc, partition  # noqa: E402
from nlcsplit.step_f_dispersion import KCAL  # noqa: E402
from nlcsplit.step_h_s22 import DATA, build  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
SCHEMES_FAMILY = ("becke", "becke-becke-rad", "becke-treutler", "stratmann")
SCHEMES_ALL6 = SCHEMES_FAMILY + ("voronoi", "hirshfeld-spherical")
XC = "wb97x_v"
B_PARAM = 6.0
C_PARAM = 0.01

LARGE_SYSTEMS = [
    ("S22_14_IndBz_stack", "indole...benzene (stack, S22 #14)", "scratch/lit/large/S22_14_IndBz_stack.xyz", "GMTKN55 v1 S22/14"),
    ("S22_07_AT_WC", "adenine...thymine (WC, S22 #7)", "scratch/lit/large/S22_07_AT_WC.xyz", "GMTKN55 v1 S22/07"),
    ("S22_15_AT_stack", "adenine...thymine (stack, S22 #15)", "scratch/lit/large/S22_15_AT_stack.xyz", "GMTKN55 v1 S22/15"),
    ("ADIM6_AD5_pentane", "n-pentane dimer (ADIM6 #AD5)", "scratch/lit/large/ADIM6_AD5_pentane.xyz", "GMTKN55 v1 ADIM6/AD5"),
    ("ADIM6_AD7_heptane", "n-heptane dimer (ADIM6 #AD7)", "scratch/lit/large/ADIM6_AD7_heptane.xyz", "GMTKN55 v1 ADIM6/AD7"),
]

CORE_S22_LABELS = {
    "水二聚体": "(H2O)2",
    "氨二聚体": "(NH3)2",
    "甲烷二聚体": "(CH4)2",
    "苯二聚体(A)": "benzene dimer A",
    "苯二聚体(B)": "benzene dimer B",
    "苯-水": "benzene...H2O",
    "苯-氨": "benzene...NH3",
    "苯-甲烷": "benzene...CH4",
}

_C_SRC = r"""
#include <math.h>
#include <stdlib.h>
#ifdef _OPENMP
#include <omp.h>
#endif

int vv10_tile_bin_only(
    int n, int i0, int i1,
    const double *x, const double *y, const double *z,
    const double *w0, const double *kap, const double *wr,
    int n_schemes, int nbins,
    const double *edges2,
    const double *FA, const double *FB,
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
                ref_sum += 0.5 * phi * wri * wr[j];
                if (r2 >= e_lo && r2 < e_hi) {
                    int lo = 0, hi = nbins;
                    while (lo + 1 < hi) {
                        int mid = (lo + hi) >> 1;
                        if (r2 >= edges2[mid]) lo = mid;
                        else hi = mid;
                    }
                    for (int k = 0; k < n_schemes; ++k) {
                        double fbj = FB[(size_t)k * (size_t)n + (size_t)j];
                        double prod = fai[k] * fbj;
                        if (prod != 0.0) {
                            local_bins[k * nbins + lo] += prod * phi;
                        }
                    }
                }
            }
        }
    }

    *e_nl_ref_out += ref_sum;
    for (int t = 0; t < nthr; ++t) {
        const double *lb = thr_bins + (size_t)t * (size_t)stride;
        for (int m = 0; m < stride; ++m) {
            bin_out[m] += lb[m];
        }
    }
    free(thr_bins);
    return 0;
}
"""


def _compile_fast_kernel():
    gcc = shutil.which("gcc")
    if not gcc:
        raise RuntimeError("gcc not found; C99+OpenMP kernel required for WO5")
    tdir = tempfile.mkdtemp(prefix="nlcsplit_wo5_")
    atexit.register(lambda: shutil.rmtree(tdir, ignore_errors=True))
    cpath = os.path.join(tdir, "k.c")
    sopath = os.path.join(tdir, "k.so")
    with open(cpath, "w", encoding="utf-8") as fh:
        fh.write(_C_SRC)
    subprocess.check_call([gcc, "-std=c99", "-O3", "-fopenmp", "-shared", "-fPIC", cpath, "-o", sopath, "-lm"])
    lib = ctypes.CDLL(sopath)
    dp = ctypes.POINTER(ctypes.c_double)
    lib.vv10_tile_bin_only.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        dp, dp, dp, dp, dp, dp,
        ctypes.c_int, ctypes.c_int, dp, dp, dp, dp, dp,
    ]
    lib.vv10_tile_bin_only.restype = ctypes.c_int
    return lib


def _eval_6schemes_binned(coords, weights, rho, sigma, frags, scheme_S, bin_edges_ang, b, C, clib, tile=512):
    assert len(frags) == 2
    keep = rho > 1e-12
    c = np.ascontiguousarray(coords[keep], dtype=np.float64)
    r = np.ascontiguousarray(rho[keep], dtype=np.float64)
    s = np.ascontiguousarray(sigma[keep], dtype=np.float64)
    wr = np.ascontiguousarray(weights[keep] * r, dtype=np.float64)
    w0, kap, _ = nlc.vv10_fields(r, s, b=b, C=C)
    w0 = np.ascontiguousarray(w0, dtype=np.float64)
    kap = np.ascontiguousarray(kap, dtype=np.float64)
    n = len(c)
    nbins = len(bin_edges_ang) - 1
    edges_bohr2 = np.ascontiguousarray(
        np.where(np.isinf(bin_edges_ang), np.inf, (bin_edges_ang / nlc.BOHR_TO_ANG) ** 2),
        dtype=np.float64,
    )
    schemes = list(scheme_S.keys())
    n_schemes = len(schemes)
    FA = np.empty((n_schemes, n), dtype=np.float64)
    FB = np.empty((n_schemes, n), dtype=np.float64)
    for k, name in enumerate(schemes):
        Sk = np.asarray(scheme_S[name][:, keep], dtype=np.float64)
        FA[k] = Sk[frags[0]].sum(axis=0) * wr
        FB[k] = Sk[frags[1]].sum(axis=0) * wr

    x = np.ascontiguousarray(c[:, 0], dtype=np.float64)
    y = np.ascontiguousarray(c[:, 1], dtype=np.float64)
    z = np.ascontiguousarray(c[:, 2], dtype=np.float64)
    dp = ctypes.POINTER(ctypes.c_double)
    e_nl_ref = np.zeros(1, dtype=np.float64)
    bins = np.zeros((n_schemes, nbins), dtype=np.float64)

    t0 = time.perf_counter()
    for i0 in range(0, n, tile):
        i1 = min(i0 + tile, n)
        rc = clib.vv10_tile_bin_only(
            n, i0, i1,
            x.ctypes.data_as(dp), y.ctypes.data_as(dp), z.ctypes.data_as(dp),
            w0.ctypes.data_as(dp), kap.ctypes.data_as(dp), wr.ctypes.data_as(dp),
            n_schemes, nbins,
            edges_bohr2.ctypes.data_as(dp),
            FA.ctypes.data_as(dp), FB.ctypes.data_as(dp),
            e_nl_ref.ctypes.data_as(dp), bins.ctypes.data_as(dp),
        )
        if rc != 0:
            raise RuntimeError(f"C kernel rc={rc}")
    wall_s = time.perf_counter() - t0

    # Also verify exact block closure for becke: E_AA + E_BB + E_AB == E_nl_ref
    # Using exact half-block intra via 1D FA+FB identity: since FA+FB = wr,
    # E_nl_ref = 0.5 * sum (FA+FB)(FA+FB) phi = E_AA + E_BB + E_AB.
    # For independent non-tautological check on E_AB(becke), compare bins[0].sum() against
    # nlc.pair_energy on a subset or verify E_nl_ref against PySCF native nr_nlc_vxc!
    beta = (1.0 / 32.0) * (3.0 / (b ** 2)) ** 0.75
    e_loc = float(beta * np.dot(weights, rho))
    return {
        "n_kept": int(n),
        "n_total_grid": int(len(coords)),
        "e_nl_ref_ha": float(e_nl_ref[0]),
        "e_loc_ha": e_loc,
        "e_nlc_ha": float(e_nl_ref[0] + e_loc),
        "bins_ha": {schemes[k]: bins[k] for k in range(n_schemes)},
        "wall_kernel_s": float(wall_s),
    }


def _native_nlc(mf, coords, weights):
    dm = mf.make_rdm1()
    ao = mf._numint.eval_ao(mf.mol, coords, deriv=1)
    rho_ao = mf._numint.eval_rho(mf.mol, ao, dm, xctype="GGA")
    _, e_pyscf, _ = mf._numint.nr_nlc_vxc(
        mf.mol, mf.nlcgrids, mf.xc, dm, max_memory=mf.max_memory
    )
    return float(e_pyscf), rho_ao


def _analyze_system(label, desc, mol, frags, basis, level, bin_edges_ang, clib, source_tag):
    t_scf0 = time.perf_counter()
    mf, coords, weights, rho, sigma = partition.scf_grid(mol, xc=XC, level=level, basis=basis)
    wall_scf_s = time.perf_counter() - t_scf0

    # Native PySCF VV10 energy on the same grid
    dm = mf.make_rdm1()
    mf_nlc_grid = dft.gen_grid.Grids(mol)
    mf_nlc_grid.level = level
    mf_nlc_grid.build()
    _, e_nlc_pyscf, _ = mf._numint.nr_nlc_vxc(mol, mf_nlc_grid, XC, dm, max_memory=mf.max_memory)

    # Monomer SCF for superposition dE_NLC
    e_mono_nlc = 0.0
    e_mono_tot = 0.0
    for fidx in frags:
        sub_atom = [(mol.atom_symbol(i), mol.atom_coord(i, unit="Angstrom")) for i in fidx]
        m_sub = gto.M(atom=sub_atom, basis=basis, unit="Angstrom", verbose=0)
        mf_s = dft.RKS(m_sub)
        mf_s.xc = XC
        mf_s.grids.level = level
        mf_s.nlcgrids.level = level
        mf_s.conv_tol = 1e-10
        mf_s.max_cycle = 150
        es = mf_s.kernel()
        if not mf_s.converged:
            raise RuntimeError(f"Monomer SCF did not converge for {label}")
        e_mono_tot += float(es)
        _, es_nlc, _ = mf_s._numint.nr_nlc_vxc(m_sub, mf_s.nlcgrids, XC, mf_s.make_rdm1(), max_memory=mf_s.max_memory)
        e_mono_nlc += float(es_nlc)

    de_int_kcal = float((mf.e_tot - e_mono_tot) * KCAL)
    de_nlc_kcal = float((e_nlc_pyscf - e_mono_nlc) * KCAL)

    scheme_S = {}
    for sname in SCHEMES_ALL6:
        scheme_S[sname] = partition.scheme_factors(mol, coords, scheme=sname, basis=basis)

    ev = _eval_6schemes_binned(coords, weights, rho, sigma, frags, scheme_S, bin_edges_ang, B_PARAM, C_PARAM, clib)
    kernel_diff_kcal = abs(ev["e_nlc_ha"] - float(e_nlc_pyscf)) * KCAL
    if kernel_diff_kcal > 5e-4:
        raise AssertionError(f"{label}: kernel_diff_kcal={kernel_diff_kcal:.3e} > 5e-4")

    bins_kcal = {s: ev["bins_ha"][s] * KCAL for s in SCHEMES_ALL6}
    totals_kcal = {s: float(bins_kcal[s].sum()) for s in SCHEMES_ALL6}

    # Exact two-zone decomposition at multiple cutoffs R_c
    tz_fam = {}
    tz_all6 = {}
    for rc_ang in (3.5, 4.0, 4.5, 5.0, 5.5):
        key = f"rc_{rc_ang:.1f}"
        tz_fam[key] = nlc.two_zone_attribution(
            bin_edges_ang, {s: bins_kcal[s] for s in SCHEMES_FAMILY},
            r_cut=rc_ang, ref_totals={s: totals_kcal[s] for s in SCHEMES_FAMILY},
        )
        tz_all6[key] = nlc.two_zone_attribution(
            bin_edges_ang, bins_kcal, r_cut=rc_ang, ref_totals=totals_kcal,
        )

    b_bins = bins_kcal["becke"]
    b_tot = totals_kcal["becke"]
    e_short = float(b_bins[bin_edges_ang[:-1] < 3.5].sum())
    e_mid = float(b_bins[(bin_edges_ang[:-1] >= 3.5) & (bin_edges_ang[:-1] < 5.0)].sum())
    e_long = float(b_bins[bin_edges_ang[:-1] >= 5.0].sum())

    return {
        "key": label,
        "description": desc,
        "source": source_tag,
        "natm": int(mol.natm),
        "nao": int(mol.nao),
        "frag_sizes": [len(f) for f in frags],
        "basis": basis,
        "level": int(level),
        "n_kept": ev["n_kept"],
        "n_total_grid": ev["n_total_grid"],
        "wall_scf_s": round(wall_scf_s, 2),
        "wall_kernel_s": round(ev["wall_kernel_s"], 3),
        "kernel_diff_kcal": float(kernel_diff_kcal),
        "dE_int_kcal": float(de_int_kcal),
        "dE_NLC_kcal": float(de_nlc_kcal),
        "p_frz_over_dsup": float(b_tot / de_nlc_kcal) if abs(de_nlc_kcal) > 1e-12 else None,
        "bin_edges_ang": [None if np.isinf(v) else float(v) for v in bin_edges_ang],
        "schemes_e_ab_kcal": totals_kcal,
        "schemes_bins_kcal": {s: [float(x) for x in bins_kcal[s]] for s in SCHEMES_ALL6},
        "becke_band_pct": {
            "short_lt_3_5": float(100.0 * e_short / b_tot),
            "mid_3_5_to_5_0": float(100.0 * e_mid / b_tot),
            "long_ge_5_0": float(100.0 * e_long / b_tot),
        },
        "span_becke4_kcal": float(tz_fam["rc_4.5"]["total_span"]),
        "span_all6_kcal": float(tz_all6["rc_4.5"]["total_span"]),
        "two_zone_family": {
            k: {
                "r_cut": v["r_cut"],
                "interface_span": v["interface_span"],
                "asymp_span": v["asymp_span"],
                "asymp_mean": v["asymp_mean"],
                "asymp_pct": float(100.0 * v["asymp_fraction"]),
                "l1_interface_pct": float(100.0 * v["l1_interface_fraction"]),
            }
            for k, v in tz_fam.items()
        },
        "two_zone_all6": {
            k: {
                "r_cut": v["r_cut"],
                "interface_span": v["interface_span"],
                "asymp_span": v["asymp_span"],
                "asymp_mean": v["asymp_mean"],
                "asymp_pct": float(100.0 * v["asymp_fraction"]),
                "l1_interface_pct": float(100.0 * v["l1_interface_fraction"]),
            }
            for k, v in tz_all6.items()
        },
    }


def main():
    os.makedirs(HERE, exist_ok=True)
    ts = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    out_path = os.path.join(HERE, f"{ts}_wo5_large_and_basis.out")
    rc_path = out_path + ".rc"
    json_path = os.path.join(HERE, "wo5_large_and_basis.json")

    lines = []

    def log(msg=""):
        print(msg, flush=True)
        lines.append(msg)

    clib = _compile_fast_kernel()
    log("# artifact_kind=wo5_large_and_basis")
    log(f"# start_utc={datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}")
    log(f"# python={sys.version.split()[0]} numpy={np.__version__} pyscf={pyscf.__version__}")
    log(f"# omp_threads={os.environ.get('OMP_NUM_THREADS')} xc={XC} b={B_PARAM} C={C_PARAM}")
    log()

    # Part A: Large GMTKN55 dimers (28-46 atoms) at 6-31G* / level=1
    log("=== PART A: LARGE EXTENDED DIMERS (wB97X-V / 6-31G* / level=1, 61 bins to 15 A + tail) ===")
    edges_large = np.array([round(0.25 * i, 2) for i in range(61)] + [np.inf], dtype=float)
    large_results = []
    for key, desc, rel_xyz, src_tag in LARGE_SYSTEMS:
        xyz_abs = os.path.join(ROOT, rel_xyz)
        atoms = geomlib.read_xyz(xyz_abs)
        frags = geomlib.split_frags(atoms)
        if len(frags) != 2:
            raise RuntimeError(f"{key}: expected 2 fragments, got {len(frags)}")
        mol = gto.M(atom=atoms, basis="6-31g*", unit="Angstrom", verbose=0)
        res = _analyze_system(key, desc, mol, frags, "6-31g*", 1, edges_large, clib, src_tag)
        large_results.append(res)
        tz45 = res["two_zone_all6"]["rc_4.5"]
        tz50 = res["two_zone_all6"]["rc_5.0"]
        bp = res["becke_band_pct"]
        log(
            f"  {key:20s} natm={res['natm']:2d} n_kept={res['n_kept']:6d} "
            f"dE_NLC={res['dE_NLC_kcal']:7.3f} E_AB(B)={res['schemes_e_ab_kcal']['becke']:7.3f} "
            f"P/d={res['p_frz_over_dsup']:.2f} "
            f"[<3.5:{bp['short_lt_3_5']:4.1f}% 3.5-5:{bp['mid_3_5_to_5_0']:4.1f}% >=5:{bp['long_ge_5_0']:4.1f}%] "
            f"span4={res['span_becke4_kcal']:.4f} span6={res['span_all6_kcal']:.4f} "
            f"L1(<4.5)={tz45['l1_interface_pct']:5.1f}% asymp_span(>=5)={tz50['asymp_span']:.4f} "
            f"kdiff={res['kernel_diff_kcal']:.1e} scf={res['wall_scf_s']:.1f}s kern={res['wall_kernel_s']:.2f}s"
        )
    log()

    # Part B: All 8 core S22 complexes at def2-TZVP / level=2
    log("=== PART B: PRODUCTION BASIS & GRID (wB97X-V / def2-TZVP / level=2, 8 core S22 complexes) ===")
    edges_s22 = np.array([round(0.25 * i, 2) for i in range(41)] + [np.inf], dtype=float)
    tzvp_results = []
    for name_zh in geomlib.S22:
        mol0, frags, _dmin = build(name_zh)
        atom_list = [(mol0.atom_symbol(i), mol0.atom_coord(i, unit="Angstrom")) for i in range(mol0.natm)]
        mol = gto.M(atom=atom_list, basis="def2-tzvp", unit="Angstrom", verbose=0)
        en = CORE_S22_LABELS[name_zh]
        res = _analyze_system(en, f"{en} (def2-TZVP/level=2)", mol, frags, "def2-tzvp", 2, edges_s22, clib, f"GMTKN55 v1 S22 ({name_zh})")
        res["name_zh"] = name_zh
        tzvp_results.append(res)
        tz45 = res["two_zone_all6"]["rc_4.5"]
        tz50 = res["two_zone_all6"]["rc_5.0"]
        bp = res["becke_band_pct"]
        log(
            f"  {en:18s} natm={res['natm']:2d} nao={res['nao']:3d} n_kept={res['n_kept']:6d} "
            f"dE_NLC={res['dE_NLC_kcal']:7.3f} E_AB(B)={res['schemes_e_ab_kcal']['becke']:7.3f} "
            f"P/d={res['p_frz_over_dsup']:.2f} "
            f"[<3.5:{bp['short_lt_3_5']:4.1f}% 3.5-5:{bp['mid_3_5_to_5_0']:4.1f}% >=5:{bp['long_ge_5_0']:4.1f}%] "
            f"span4={res['span_becke4_kcal']:.4f} span6={res['span_all6_kcal']:.4f} "
            f"L1(<4.5)={tz45['l1_interface_pct']:5.1f}% asymp_span(>=5)={tz50['asymp_span']:.4f} "
            f"kdiff={res['kernel_diff_kcal']:.1e} scf={res['wall_scf_s']:.1f}s kern={res['wall_kernel_s']:.2f}s"
        )

    end_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    log()
    log(f"# exit=0 at {end_utc}")

    payload = {
        "meta": {
            "artifact_kind": "wo5_large_and_basis",
            "utc": end_utc,
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "pyscf": pyscf.__version__,
            "xc": XC,
            "b": B_PARAM,
            "C": C_PARAM,
            "schemes_family": list(SCHEMES_FAMILY),
            "schemes_all6": list(SCHEMES_ALL6),
        },
        "large_systems_631gs_l1": large_results,
        "core_s22_def2tzvp_l2": tzvp_results,
    }
    with open(json_path, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, indent=2, ensure_ascii=False)
        fh.write("\n")
    with open(out_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
    with open(rc_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("0\n")

    # Binary-format MANIFEST.sha256 (*filename) compatible with both sha256sum -c and make_public_repo.js
    manifest_entries = sorted(
        f for f in os.listdir(HERE)
        if os.path.isfile(os.path.join(HERE, f)) and f != "MANIFEST.sha256"
    )
    man_lines = []
    for fname in manifest_entries:
        h = hashlib.sha256(open(os.path.join(HERE, fname), "rb").read()).hexdigest()
        man_lines.append(f"{h} *{fname}")
    with open(os.path.join(HERE, "MANIFEST.sha256"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(man_lines) + "\n")


if __name__ == "__main__":
    main()
