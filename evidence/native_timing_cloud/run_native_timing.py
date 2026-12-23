"""Wall-time of PySCF's native VV10 C kernel (numint.nr_nlc_vxc, returns E_NLC and the Vxc matrix) versus the fused
C99+OpenMP kernel of evidence/kernel_params (1 scheme and 6 schemes, energy + distance bins, NO Vxc), on the SAME grid
(mf.grids, wB97X-V / 6-31G*, grid level 1) and the SAME density, in one cloud container.
Not like-for-like: the native call also builds the exchange-correlation potential matrix; the fused kernel does not.
Thread counts available here are NOT comparable with the 16/24-thread numbers in the manuscript.
usage (repo root): OMP_NUM_THREADS=4 python evidence/native_timing_cloud/run_native_timing.py <target>[,<target>...]
targets: h2o2 (S22_02), bz_A (S22_11), at_stack, heptane   (geometries: S22 from mb_vv10_handoff, the last two need scratch/lit/large/ staged by tools/cloud/stage_large_geoms.sh)"""
import importlib.util, os, sys, time, json
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
spec = importlib.util.spec_from_file_location("wo6", os.path.join(ROOT, "evidence/kernel_params/run_wo6_kernel_params.py"))
wo6 = importlib.util.module_from_spec(spec); spec.loader.exec_module(wo6)
import numpy as np, pyscf
from pyscf import gto, lib
from nlcsplit import geomlib, partition
from nlcsplit.step_f_dispersion import KCAL
XC = "wb97x_v"
T = {"h2o2": ("(H2O)2 [S22_02]", None, "mb_vv10_handoff/geoms/s22_geoms/S22_02.xyz"),
     "bz_A": ("benzene dimer A [S22_11]", None, "mb_vv10_handoff/geoms/s22_geoms/S22_11.xyz"),
     "at_stack": ("adenine...thymine (stack)", None, "scratch/lit/large/S22_15_AT_stack.xyz"),
     "heptane": ("n-heptane dimer (AD7)", None, "scratch/lit/large/ADIM6_AD7_heptane.xyz")}
avail = int(os.environ.get("OMP_NUM_THREADS", "4"))
threads = [t for t in (1, 2, 4, 8, 16) if t <= avail]
clib = wo6._compile_fast_kernel()
print(f"# pyscf={pyscf.__version__} numpy={np.__version__} avail_threads={avail} xc={XC} basis=6-31g* grid_level=1 targets={sys.argv[1]}", flush=True)
for key in sys.argv[1].split(","):
    label, s22, rel = T[key]
    atoms = geomlib.read_xyz(os.path.join(ROOT, rel)); frags = geomlib.split_frags(atoms)
    mol = gto.M(atom=atoms, basis="6-31g*", unit="Angstrom", verbose=0)
    t0 = time.perf_counter()
    mf, coords, weights, rho, sigma = partition.scf_grid(mol, xc=XC, level=1, basis="6-31g*")
    t_scf = time.perf_counter() - t0
    ni = mf._numint; b, C = ni.nlc_coeff(XC)[0][0]; dm = mf.make_rdm1()
    S6 = {s: partition.scheme_factors(mol, coords, scheme=s, basis="6-31g*") for s in wo6.SCHEMES_ALL6}
    nk = int((rho > 1e-12).sum())
    print(f"\n## {label}: natm={mol.natm} grid points={len(weights)} kept(rho>1e-12)={nk} pairs={nk*nk:.3e} scf_wall={t_scf:.1f}s E_tot={mf.e_tot:.10f}", flush=True)
    reps = 3 if nk < 40000 else 1
    res = {"label": label, "natm": int(mol.natm), "n_grid": int(len(weights)), "n_kept": nk, "native": {}, "fused1": {}, "fused6": {}}
    e_nat = None
    for nt in threads:
        lib.num_threads(nt)
        ws = []
        for _ in range(reps):
            t0 = time.perf_counter(); _, e_nat, _v = ni.nr_nlc_vxc(mol, mf.grids, XC, dm); ws.append(time.perf_counter() - t0)
        res["native"][nt] = ws
        f1, f6 = [], []
        for _ in range(reps):
            e1 = wo6._eval_binned_c(coords, weights, rho, sigma, frags, {"becke": S6["becke"]}, wo6.BIN_EDGES, b, C, clib, nthr=nt); f1.append(e1["wall_s"])
        for _ in range(reps):
            e6 = wo6._eval_binned_c(coords, weights, rho, sigma, frags, S6, wo6.BIN_EDGES, b, C, clib, nthr=nt); f6.append(e6["wall_s"])
        res["fused1"][nt] = f1; res["fused6"][nt] = f6
        print(f"  T={nt:2d} native nr_nlc_vxc min={min(ws):8.3f}s | fused 1-scheme min={min(f1):8.3f}s | fused 6-scheme min={min(f6):8.3f}s | native/fused6={min(ws)/min(f6):6.2f}x native/fused1={min(ws)/min(f1):6.2f}x", flush=True)
    d = (e_nat - e1["e_nlc_ha"]) * KCAL
    res["e_nlc_native_ha"] = float(e_nat); res["e_nlc_fused_ha"] = float(e1["e_nlc_ha"]); res["e_diff_kcal"] = float(d)
    print(f"  E_NLC native={e_nat:.10f} fused={e1['e_nlc_ha']:.10f} Ha  diff={d:+.3e} kcal/mol", flush=True)
    print("JSON " + json.dumps(res), flush=True)
