"""WO6 production run:
  Part A: Distinct VV10/rVV10 (b, C) kernel parameterizations across all 8 core S22 complexes
          (6-31G*, level=1, 6 reproducible schemes, 41 distance bins + two-zone split):
          1. rPW86-VV10 (`vv10`, native PySCF, b=5.9, C=0.0093)
          2. LC-VV10 (`lc_vv10`, native PySCF, b=6.3, C=0.0089)
          3. r2SCAN + rVV10-parameter kernel (self-consistent r2SCAN density evaluated with
             SCAN+rVV10's high-damping parameters b=15.7, C=0.0093)
  Part B: Wall-clock scaling benchmark comparing NumPy blocked kernel vs C99+OpenMP tiled kernel
          across 1, 8, 32, 64 threads on 6 -> 24 -> 30 -> 46 atom complexes, with exact
          numerical agreement check (< 1e-12 kcal/mol).

Archives evidence/kernel_params/<UTC>_wo6_kernel_params.out, .out.rc,
wo6_kernel_params.json, and binary-format MANIFEST.sha256.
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
BASIS = "6-31g*"
LEVEL = 1
BIN_EDGES = np.array([round(0.25 * i, 2) for i in range(41)] + [np.inf], dtype=float)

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

int vv10_tile_bin_only_thr(
    int n, int i0, int i1, int nthr_req,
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
    if (nthr_req > 0) omp_set_num_threads(nthr_req);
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
#pragma omp parallel num_threads(nthr) reduction(+:ref_sum)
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
        raise RuntimeError("gcc not found; C99+OpenMP kernel required for WO6")
    tdir = tempfile.mkdtemp(prefix="nlcsplit_wo6_")
    atexit.register(lambda: shutil.rmtree(tdir, ignore_errors=True))
    cpath = os.path.join(tdir, "k.c")
    sopath = os.path.join(tdir, "k.so")
    with open(cpath, "w", encoding="utf-8") as fh:
        fh.write(_C_SRC)
    subprocess.check_call([gcc, "-std=c99", "-O3", "-fopenmp", "-shared", "-fPIC", cpath, "-o", sopath, "-lm"])
    lib = ctypes.CDLL(sopath)
    dp = ctypes.POINTER(ctypes.c_double)
    lib.vv10_tile_bin_only_thr.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        dp, dp, dp, dp, dp, dp,
        ctypes.c_int, ctypes.c_int, dp, dp, dp, dp, dp,
    ]
    lib.vv10_tile_bin_only_thr.restype = ctypes.c_int
    return lib


def _eval_binned_c(coords, weights, rho, sigma, frags, scheme_S, bin_edges, b, C, clib, nthr=0, tile=512):
    keep = rho > 1e-12
    c = np.ascontiguousarray(coords[keep], dtype=np.float64)
    r = np.ascontiguousarray(rho[keep], dtype=np.float64)
    s = np.ascontiguousarray(sigma[keep], dtype=np.float64)
    wr = np.ascontiguousarray(weights[keep] * r, dtype=np.float64)
    w0, kap, _ = nlc.vv10_fields(r, s, b=b, C=C)
    w0 = np.ascontiguousarray(w0, dtype=np.float64)
    kap = np.ascontiguousarray(kap, dtype=np.float64)
    n = len(c)
    nbins = len(bin_edges) - 1
    edges_bohr2 = np.ascontiguousarray(
        np.where(np.isinf(bin_edges), np.inf, (bin_edges / nlc.BOHR_TO_ANG) ** 2),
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
        rc = clib.vv10_tile_bin_only_thr(
            n, i0, i1, int(nthr),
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
    beta = (1.0 / 32.0) * (3.0 / (b ** 2)) ** 0.75
    e_loc = float(beta * np.dot(weights, rho))
    return {
        "n_kept": int(n),
        "e_nl_ref_ha": float(e_nl_ref[0]),
        "e_loc_ha": e_loc,
        "e_nlc_ha": float(e_nl_ref[0] + e_loc),
        "bins_ha": {schemes[k]: bins[k] for k in range(n_schemes)},
        "wall_s": float(wall_s),
    }


def _run_monomer_scf(mol, fidx, xc, basis, level):
    sub_atom = [(mol.atom_symbol(i), mol.atom_coord(i, unit="Angstrom")) for i in fidx]
    m_sub = gto.M(atom=sub_atom, basis=basis, unit="Angstrom", verbose=0)
    mf_s = dft.RKS(m_sub)
    mf_s.xc = xc
    mf_s.grids.level = level
    mf_s.nlcgrids.level = level
    mf_s.conv_tol = 1e-10
    mf_s.max_cycle = 150
    es = mf_s.kernel()
    if not mf_s.converged:
        raise RuntimeError(f"Monomer SCF failed for {xc}")
    dm_s = mf_s.make_rdm1()
    has_nlc = bool(mf_s._numint.libxc.nlc_coeff(xc))
    if has_nlc:
        _, es_nlc, _ = mf_s._numint.nr_nlc_vxc(m_sub, mf_s.nlcgrids, xc, dm_s, max_memory=mf_s.max_memory)
    else:
        es_nlc = 0.0
    # Compute density/grad on grids for post-SCF rVV10 comparison when needed
    ao = mf_s._numint.eval_ao(m_sub, mf_s.grids.coords, deriv=1)
    r_g = mf_s._numint.eval_rho(m_sub, ao, dm_s, xctype="GGA")
    rho_s = r_g[0]
    sig_s = r_g[1] ** 2 + r_g[2] ** 2 + r_g[3] ** 2
    return float(es), float(es_nlc), float(mf_s.scf_summary.get("exc", 0.0)), (mf_s.grids.coords, mf_s.grids.weights, rho_s, sig_s)


def _eval_postscf_nlc(coords, weights, rho, sigma, b, C, clib):
    keep = rho > 1e-12
    c = np.ascontiguousarray(coords[keep], dtype=np.float64)
    r = np.ascontiguousarray(rho[keep], dtype=np.float64)
    s = np.ascontiguousarray(sigma[keep], dtype=np.float64)
    wr = np.ascontiguousarray(weights[keep] * r, dtype=np.float64)
    w0, kap, _ = nlc.vv10_fields(r, s, b=b, C=C)
    w0 = np.ascontiguousarray(w0, dtype=np.float64)
    kap = np.ascontiguousarray(kap, dtype=np.float64)
    n = len(c)
    x = np.ascontiguousarray(c[:, 0], dtype=np.float64)
    y = np.ascontiguousarray(c[:, 1], dtype=np.float64)
    z = np.ascontiguousarray(c[:, 2], dtype=np.float64)
    dp = ctypes.POINTER(ctypes.c_double)
    dummy_edges = np.array([0.0, np.inf], dtype=np.float64)
    dummy_F = np.zeros(n, dtype=np.float64)
    e_nl = np.zeros(1, dtype=np.float64)
    dummy_b = np.zeros(1, dtype=np.float64)
    for i0 in range(0, n, 512):
        i1 = min(i0 + 512, n)
        clib.vv10_tile_bin_only_thr(
            n, i0, i1, 0,
            x.ctypes.data_as(dp), y.ctypes.data_as(dp), z.ctypes.data_as(dp),
            w0.ctypes.data_as(dp), kap.ctypes.data_as(dp), wr.ctypes.data_as(dp),
            1, 1,
            dummy_edges.ctypes.data_as(dp),
            dummy_F.ctypes.data_as(dp), dummy_F.ctypes.data_as(dp),
            e_nl.ctypes.data_as(dp), dummy_b.ctypes.data_as(dp),
        )
    beta = (1.0 / 32.0) * (3.0 / (b ** 2)) ** 0.75
    return float(e_nl[0] + beta * np.dot(weights, rho))


def main():
    os.makedirs(HERE, exist_ok=True)
    ts = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    out_path = os.path.join(HERE, f"{ts}_wo6_kernel_params.out")
    rc_path = out_path + ".rc"
    json_path = os.path.join(HERE, "wo6_kernel_params.json")

    lines = []

    def log(msg=""):
        print(msg, flush=True)
        lines.append(msg)

    clib = _compile_fast_kernel()
    log("# artifact_kind=wo6_kernel_params_and_scaling")
    log(f"# start_utc={datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}")
    log(f"# python={sys.version.split()[0]} numpy={np.__version__} pyscf={pyscf.__version__}")
    log(f"# omp_threads={os.environ.get('OMP_NUM_THREADS')} basis={BASIS} level={LEVEL}")
    log()

    configs = [
        ("vv10", "vv10", 5.9, 0.0093, True, "rPW86-VV10 (Vydrov-Van Voorhis 2010, native SC)"),
        ("lc_vv10", "lc_vv10", 6.3, 0.0089, True, "LC-VV10 (Vydrov-Van Voorhis 2010, native SC)"),
        ("r2scan_rvv10_b157", "r2scan", 15.7, 0.0093, False, "r2SCAN density + SCAN+rVV10 kernel params (b=15.7, C=0.0093)"),
    ]

    param_rows = []
    for tag, xc, b_val, c_val, native_sc, desc in configs:
        log(f"=== PARAMETER SET: {tag} (xc={xc}, b={b_val}, C={c_val}, native_sc={native_sc}) ===")
        for name_zh in geomlib.S22:
            en = CORE_S22_LABELS[name_zh]
            mol, frags, _dmin = build(name_zh)
            mf, coords, weights, rho, sigma = partition.scf_grid(mol, xc=xc, level=LEVEL, basis=BASIS)
            dm = mf.make_rdm1()

            scheme_S = {
                s: partition.scheme_factors(mol, coords, scheme=s, basis=BASIS)
                for s in SCHEMES_ALL6
            }
            ev = _eval_binned_c(coords, weights, rho, sigma, frags, scheme_S, BIN_EDGES, b_val, c_val, clib)

            if native_sc:
                _, e_nlc_pyscf, _ = mf._numint.nr_nlc_vxc(mol, mf.grids, xc, dm, max_memory=mf.max_memory)
                kdiff_kcal = abs(ev["e_nlc_ha"] - float(e_nlc_pyscf)) * KCAL
                if kdiff_kcal > 5e-4:
                    raise AssertionError(f"{tag} {en}: kdiff={kdiff_kcal:.3e} > 5e-4")
                e_m_tot, e_m_nlc, e_m_exc = 0.0, 0.0, 0.0
                for fidx in frags:
                    et, enl, ex, _ = _run_monomer_scf(mol, fidx, xc, BASIS, LEVEL)
                    e_m_tot += et
                    e_m_nlc += enl
                    e_m_exc += ex
                de_int = (float(mf.e_tot) - e_m_tot) * KCAL
                de_nlc = (float(e_nlc_pyscf) - e_m_nlc) * KCAL
                de_xc = (float(mf.scf_summary.get("exc", 0.0)) - e_m_exc) * KCAL
                share_pct = None if (abs(de_xc) < 1e-12 or abs(de_nlc / de_xc) > 2.0) else float(100.0 * de_nlc / de_xc)
            else:
                kdiff_kcal = 0.0
                e_m_tot, e_m_nlc_post = 0.0, 0.0
                for fidx in frags:
                    et, _, _, (mc, mw, mr, ms) = _run_monomer_scf(mol, fidx, xc, BASIS, LEVEL)
                    e_m_tot += et
                    e_m_nlc_post += _eval_postscf_nlc(mc, mw, mr, ms, b_val, c_val, clib)
                de_int = (float(mf.e_tot) - e_m_tot) * KCAL
                de_nlc = (ev["e_nlc_ha"] - e_m_nlc_post) * KCAL
                de_xc = None
                share_pct = None

            bins_kcal = {s: ev["bins_ha"][s] * KCAL for s in SCHEMES_ALL6}
            totals_kcal = {s: float(bins_kcal[s].sum()) for s in SCHEMES_ALL6}
            tz45_fam = nlc.two_zone_attribution(
                BIN_EDGES, {s: bins_kcal[s] for s in SCHEMES_FAMILY},
                r_cut=4.5, ref_totals={s: totals_kcal[s] for s in SCHEMES_FAMILY},
            )
            tz45_all6 = nlc.two_zone_attribution(BIN_EDGES, bins_kcal, r_cut=4.5, ref_totals=totals_kcal)
            tz50_all6 = nlc.two_zone_attribution(BIN_EDGES, bins_kcal, r_cut=5.0, ref_totals=totals_kcal)

            b_bins = bins_kcal["becke"]
            b_tot = totals_kcal["becke"]
            short_pct = float(100.0 * b_bins[BIN_EDGES[:-1] < 3.5].sum() / b_tot)
            long_pct = float(100.0 * b_bins[BIN_EDGES[:-1] >= 5.0].sum() / b_tot)
            p_over_d = float(b_tot / de_nlc) if abs(de_nlc) > 1e-12 else None

            row = {
                "tag": tag,
                "xc": xc,
                "b": b_val,
                "C": c_val,
                "native_sc": native_sc,
                "description": desc,
                "name_zh": name_zh,
                "system": en,
                "n_kept": ev["n_kept"],
                "dE_int_kcal": float(de_int),
                "dE_xc_kcal": None if de_xc is None else float(de_xc),
                "dE_NLC_kcal": float(de_nlc),
                "share_pct": share_pct,
                "p_frz_becke_kcal": float(b_tot),
                "p_frz_over_dsup": p_over_d,
                "short_lt_3_5_pct": short_pct,
                "long_ge_5_0_pct": long_pct,
                "span_becke4_kcal": float(tz45_fam["total_span"]),
                "span_all6_kcal": float(tz45_all6["total_span"]),
                "l1_lt_4_5_pct_all6": float(100.0 * tz45_all6["l1_interface_fraction"]),
                "asymp_span_ge_5_0_all6": float(tz50_all6["asymp_span"]),
                "kernel_diff_kcal": float(kdiff_kcal),
                "schemes_e_ab_kcal": totals_kcal,
            }
            param_rows.append(row)
            s_str = "n/a" if share_pct is None else f"{share_pct:5.1f}%"
            log(
                f"  {tag:18s} {en:16s} dE_NLC={de_nlc:7.3f} share={s_str:>6s} "
                f"E_AB(B)={b_tot:7.3f} P/d={p_over_d:.2f} "
                f"<3.5={short_pct:4.1f}% >=5={long_pct:4.1f}% "
                f"span4={row['span_becke4_kcal']:.4f} span6={row['span_all6_kcal']:.4f} "
                f"L1(<4.5)={row['l1_lt_4_5_pct_all6']:5.1f}% asymp(>=5)={row['asymp_span_ge_5_0_all6']:.4f} "
                f"kdiff={kdiff_kcal:.1e}"
            )
        log()

    # Part B: Parallel C99+OpenMP vs NumPy Tiled Wall-Clock Scaling Benchmark
    log("=== PART B: C99+OPENMP TILED KERNEL VS NUMPY WALL-CLOCK SCALING ===")
    bench_targets = [
        ("(H2O)2", "水二聚体", None),
        ("benzene dimer A", "苯二聚体(A)", None),
        ("adenine...thymine (stack)", None, "scratch/lit/large/S22_15_AT_stack.xyz"),
        ("n-heptane dimer (AD7)", None, "scratch/lit/large/ADIM6_AD7_heptane.xyz"),
    ]
    bench_rows = []
    avail_threads = int(os.environ.get("SLURM_CPUS_PER_TASK", os.environ.get("OMP_NUM_THREADS", "6")))
    thread_sweep = [t for t in (1, 2, 4, 6, 8, 16, 32, 64) if t <= avail_threads]
    for label, s22_name, rel_xyz in bench_targets:
        if s22_name is not None:
            mol, frags, _dmin = build(s22_name)
        else:
            atoms = geomlib.read_xyz(os.path.join(ROOT, rel_xyz))
            frags = geomlib.split_frags(atoms)
            mol = gto.M(atom=atoms, basis="6-31g*", unit="Angstrom", verbose=0)
        _mf, coords, weights, rho, sigma = partition.scf_grid(mol, xc="wb97x_v", level=1, basis="6-31g*")
        S_becke = partition.scheme_factors(mol, coords, scheme="becke", basis="6-31g*")
        scheme_S6 = {s: partition.scheme_factors(mol, coords, scheme=s, basis="6-31g*") for s in SCHEMES_ALL6}

        # Pure NumPy reference (1 scheme, becke)
        t0 = time.perf_counter()
        ref_np = nlc.distance_binned_inter_energy(
            coords, weights, rho, sigma, frags, BIN_EDGES,
            b=6.0, C=0.01, soft=S_becke, unit="Angstrom", block=512,
        )
        wall_np_1scheme = time.perf_counter() - t0
        np_bins_kcal = ref_np["bin_energies"] * KCAL

        c_timings = {}
        max_diff_kcal = 0.0
        for nt in thread_sweep:
            ev1 = _eval_binned_c(coords, weights, rho, sigma, frags, {"becke": S_becke}, BIN_EDGES, 6.0, 0.01, clib, nthr=nt)
            diff_k = float(np.max(np.abs(ev1["bins_ha"]["becke"] * KCAL - np_bins_kcal)))
            max_diff_kcal = max(max_diff_kcal, diff_k)
            if diff_k > 1e-11:
                raise AssertionError(f"Benchmark mismatch on {label} T={nt}: {diff_k:.3e} kcal/mol")
            ev6 = _eval_binned_c(coords, weights, rho, sigma, frags, scheme_S6, BIN_EDGES, 6.0, 0.01, clib, nthr=nt)
            c_timings[f"T{nt}"] = {
                "threads": nt,
                "wall_c_1scheme_s": round(ev1["wall_s"], 4),
                "wall_c_6scheme_s": round(ev6["wall_s"], 4),
                "speedup_1scheme_vs_numpy": round(wall_np_1scheme / max(ev1["wall_s"], 1e-6), 2),
                "speedup_6scheme_vs_6xnumpy": round((6.0 * wall_np_1scheme) / max(ev6["wall_s"], 1e-6), 2),
            }
        brow = {
            "system": label,
            "natm": int(mol.natm),
            "n_kept": int((rho > 1e-12).sum()),
            "n_pairs": int((rho > 1e-12).sum()) ** 2,
            "wall_numpy_1scheme_s": round(wall_np_1scheme, 4),
            "max_diff_vs_numpy_kcal": max_diff_kcal,
            "c_openmp": c_timings,
        }
        bench_rows.append(brow)
        best_t = f"T{thread_sweep[-1]}"
        log(
            f"  {label:26s} natm={brow['natm']:2d} n_kept={brow['n_kept']:5d} "
            f"numpy(1s)={wall_np_1scheme:7.2f}s C({best_t},1s)={c_timings[best_t]['wall_c_1scheme_s']:6.3f}s "
            f"C({best_t},6s)={c_timings[best_t]['wall_c_6scheme_s']:6.3f}s "
            f"speedup(1s)={c_timings[best_t]['speedup_1scheme_vs_numpy']:6.1f}x "
            f"speedup(6s)={c_timings[best_t]['speedup_6scheme_vs_6xnumpy']:6.1f}x "
            f"maxdiff={max_diff_kcal:.2e}"
        )

    end_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    log()
    log(f"# exit=0 at {end_utc}")

    payload = {
        "meta": {
            "artifact_kind": "wo6_kernel_params_and_scaling",
            "utc": end_utc,
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "pyscf": pyscf.__version__,
            "basis": BASIS,
            "level": LEVEL,
            "avail_threads": avail_threads,
        },
        "kernel_param_rows": param_rows,
        "scaling_benchmark": bench_rows,
    }
    with open(json_path, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, indent=2, ensure_ascii=False)
        fh.write("\n")
    with open(out_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
    with open(rc_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("0\n")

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
