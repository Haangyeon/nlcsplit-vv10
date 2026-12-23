"""Fixed-density VV10 kernel damping (b) control across all 8 core S22 complexes.

Holds the converged wB97X-V / 6-31G* (grids.level=1) electron density and 6-scheme
real-space partition factors strictly fixed on every complex, and sweeps the VV10
short-range damping parameter b in {5.9, 6.0, 6.3, 10.0, 15.7} at fixed C=0.01
(plus b=15.7, C=0.0093 to isolate density vs parameter effects against WO6 r2SCAN+rVV10).

Archives evidence/b_sweep_control/<UTC>_b_sweep_control.out, .out.rc,
b_sweep_control.json, and binary-format MANIFEST.sha256.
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

os.environ.setdefault("OMP_NUM_THREADS", "6")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

import numpy as np
import pyscf

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)

from nlcsplit import geomlib, nlc, partition  # noqa: E402
from nlcsplit.step_f_dispersion import KCAL  # noqa: E402
from nlcsplit.step_h_s22 import build  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
SCHEMES_FAMILY = ("becke", "becke-becke-rad", "becke-treutler", "stratmann")
SCHEMES_ALL6 = SCHEMES_FAMILY + ("voronoi", "hirshfeld-spherical")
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

SWEEP_PARAMS = [
    ("b5.9_C0.0100", 5.9, 0.0100),
    ("b6.0_C0.0100", 6.0, 0.0100),
    ("b6.3_C0.0100", 6.3, 0.0100),
    ("b10.0_C0.0100", 10.0, 0.0100),
    ("b15.7_C0.0100", 15.7, 0.0100),
    ("b15.7_C0.0093", 15.7, 0.0093),
]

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
        raise RuntimeError("gcc not found; C99+OpenMP kernel required")
    tdir = tempfile.mkdtemp(prefix="nlcsplit_bsweep_")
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


def _eval_fixed_density(c, r, s, wr, x, y, z, FA, FB, edges_bohr2, schemes, weights, rho, b, C, clib, tile=512):
    w0, kap, _ = nlc.vv10_fields(r, s, b=b, C=C)
    w0 = np.ascontiguousarray(w0, dtype=np.float64)
    kap = np.ascontiguousarray(kap, dtype=np.float64)
    n = len(c)
    nbins = len(edges_bohr2) - 1
    n_schemes = len(schemes)
    dp = ctypes.POINTER(ctypes.c_double)
    e_nl_ref = np.zeros(1, dtype=np.float64)
    bins = np.zeros((n_schemes, nbins), dtype=np.float64)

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

    beta = (1.0 / 32.0) * (3.0 / (b ** 2)) ** 0.75
    e_loc = float(beta * np.dot(weights, rho))
    return {
        "e_nl_ref_ha": float(e_nl_ref[0]),
        "e_nlc_ha": float(e_nl_ref[0] + e_loc),
        "bins_ha": {schemes[k]: bins[k] for k in range(n_schemes)},
    }


def main():
    os.makedirs(HERE, exist_ok=True)
    ts = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    out_path = os.path.join(HERE, f"{ts}_b_sweep_control.out")
    rc_path = out_path + ".rc"
    json_path = os.path.join(HERE, "b_sweep_control.json")

    lines = []

    def log(msg=""):
        print(msg, flush=True)
        lines.append(msg)

    clib = _compile_fast_kernel()
    log("# artifact_kind=fixed_density_b_sweep_control")
    log(f"# start_utc={datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}")
    log(f"# python={sys.version.split()[0]} numpy={np.__version__} pyscf={pyscf.__version__}")
    log(f"# omp_threads={os.environ.get('OMP_NUM_THREADS')} fixed_density=wb97x_v/6-31g*/level=1")
    log()

    edges_bohr2 = np.ascontiguousarray(
        np.where(np.isinf(BIN_EDGES), np.inf, (BIN_EDGES / nlc.BOHR_TO_ANG) ** 2),
        dtype=np.float64,
    )
    schemes = list(SCHEMES_ALL6)
    rows = []

    for name_zh in geomlib.S22:
        en = CORE_S22_LABELS[name_zh]
        mol, frags, _dmin = build(name_zh)
        t0 = time.perf_counter()
        mf, coords, weights, rho, sigma = partition.scf_grid(mol, xc="wb97x_v", level=1, basis="6-31g*")
        scf_s = time.perf_counter() - t0

        dm = mf.make_rdm1()
        _, e_nlc_pyscf, _ = mf._numint.nr_nlc_vxc(mol, mf.grids, "wb97x_v", dm, max_memory=mf.max_memory)

        keep = rho > 1e-12
        c = np.ascontiguousarray(coords[keep], dtype=np.float64)
        r = np.ascontiguousarray(rho[keep], dtype=np.float64)
        s = np.ascontiguousarray(sigma[keep], dtype=np.float64)
        wr = np.ascontiguousarray(weights[keep] * r, dtype=np.float64)
        x = np.ascontiguousarray(c[:, 0], dtype=np.float64)
        y = np.ascontiguousarray(c[:, 1], dtype=np.float64)
        z = np.ascontiguousarray(c[:, 2], dtype=np.float64)

        FA = np.empty((len(schemes), len(c)), dtype=np.float64)
        FB = np.empty((len(schemes), len(c)), dtype=np.float64)
        for k, sname in enumerate(schemes):
            Sk = np.asarray(partition.scheme_factors(mol, coords, scheme=sname, basis="6-31g*")[:, keep], dtype=np.float64)
            FA[k] = Sk[frags[0]].sum(axis=0) * wr
            FB[k] = Sk[frags[1]].sum(axis=0) * wr

        log(f"=== {en} (natm={mol.natm}, n_kept={len(c)}, scf={scf_s:.1f}s) ===")
        sys_entry = {"system": en, "name_zh": name_zh, "natm": int(mol.natm), "n_kept": int(len(c)), "sweep": {}}

        for tag, b_val, c_val in SWEEP_PARAMS:
            ev = _eval_fixed_density(c, r, s, wr, x, y, z, FA, FB, edges_bohr2, schemes, weights, rho, b_val, c_val, clib)
            kdiff_kcal = abs(ev["e_nlc_ha"] - float(e_nlc_pyscf)) * KCAL if (b_val == 6.0 and c_val == 0.01) else None
            if kdiff_kcal is not None and kdiff_kcal > 5e-4:
                raise AssertionError(f"{en} baseline kdiff={kdiff_kcal:.3e} > 5e-4")

            bins_kcal = {sn: ev["bins_ha"][sn] * KCAL for sn in schemes}
            totals_kcal = {sn: float(bins_kcal[sn].sum()) for sn in schemes}
            b_bins = bins_kcal["becke"]
            b_tot = totals_kcal["becke"]
            short_pct = float(100.0 * b_bins[BIN_EDGES[:-1] < 3.5].sum() / b_tot)
            long_pct = float(100.0 * b_bins[BIN_EDGES[:-1] >= 5.0].sum() / b_tot)

            tz45_fam = nlc.two_zone_attribution(
                BIN_EDGES, {sn: bins_kcal[sn] for sn in SCHEMES_FAMILY},
                r_cut=4.5, ref_totals={sn: totals_kcal[sn] for sn in SCHEMES_FAMILY},
            )
            tz45_all6 = nlc.two_zone_attribution(BIN_EDGES, bins_kcal, r_cut=4.5, ref_totals=totals_kcal)
            tz50_all6 = nlc.two_zone_attribution(BIN_EDGES, bins_kcal, r_cut=5.0, ref_totals=totals_kcal)

            rec = {
                "b": b_val,
                "C": c_val,
                "e_ab_becke_kcal": b_tot,
                "short_lt_3_5_pct": short_pct,
                "long_ge_5_0_pct": long_pct,
                "span_becke4_kcal": float(tz45_fam["total_span"]),
                "span_all6_kcal": float(tz45_all6["total_span"]),
                "l1_lt_4_5_pct_all6": float(100.0 * tz45_all6["l1_interface_fraction"]),
                "asymp_span_ge_5_0_all6": float(tz50_all6["asymp_span"]),
                "kdiff_vs_pyscf_kcal": kdiff_kcal,
                "schemes_e_ab_kcal": totals_kcal,
            }
            sys_entry["sweep"][tag] = rec
            kstr = f" kdiff={kdiff_kcal:.1e}" if kdiff_kcal is not None else ""
            log(
                f"  {tag:14s} E_AB(B)={b_tot:7.4f} <3.5={short_pct:4.1f}% >=5={long_pct:4.1f}% "
                f"span4={rec['span_becke4_kcal']:.4f} span6={rec['span_all6_kcal']:.4f} "
                f"L1(<4.5)={rec['l1_lt_4_5_pct_all6']:5.1f}% asymp(>=5)={rec['asymp_span_ge_5_0_all6']:.4f}{kstr}"
            )

        s59 = sys_entry["sweep"]["b5.9_C0.0100"]["span_becke4_kcal"]
        s60 = sys_entry["sweep"]["b6.0_C0.0100"]["span_becke4_kcal"]
        s157_c01 = sys_entry["sweep"]["b15.7_C0.0100"]["span_becke4_kcal"]
        s157_c93 = sys_entry["sweep"]["b15.7_C0.0093"]["span_becke4_kcal"]
        sys_entry["ratio_b59_to_b157_fixedC"] = float(s59 / s157_c01)
        sys_entry["ratio_b60_to_b157_fixedC"] = float(s60 / s157_c01)
        sys_entry["ratio_b59_to_b157_c93"] = float(s59 / s157_c93)
        log(
            f"  -> pure-b span ratio (fixed density, C=0.01): "
            f"b5.9/b15.7={sys_entry['ratio_b59_to_b157_fixedC']:.2f}x, "
            f"b6.0/b15.7={sys_entry['ratio_b60_to_b157_fixedC']:.2f}x"
        )
        rows.append(sys_entry)
        log()

    end_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    r59 = [r["ratio_b59_to_b157_fixedC"] for r in rows]
    r60 = [r["ratio_b60_to_b157_fixedC"] for r in rows]
    log(f"SUMMARY fixed-density pure-b span suppression (C=0.01): b=5.9->15.7: {min(r59):.2f}x to {max(r59):.2f}x; b=6.0->15.7: {min(r60):.2f}x to {max(r60):.2f}x")
    log(f"# exit=0 at {end_utc}")

    payload = {
        "meta": {
            "artifact_kind": "fixed_density_b_sweep_control",
            "utc": end_utc,
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "pyscf": pyscf.__version__,
            "fixed_density_xc": "wb97x_v",
            "basis": "6-31g*",
            "level": 1,
        },
        "summary": {
            "pure_b_5_9_to_15_7_min_ratio": min(r59),
            "pure_b_5_9_to_15_7_max_ratio": max(r59),
            "pure_b_6_0_to_15_7_min_ratio": min(r60),
            "pure_b_6_0_to_15_7_max_ratio": max(r60),
        },
        "systems": rows,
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
