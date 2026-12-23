# native_timing_cloud

`run_native_timing.py` times PySCF's native VV10 kernel (`numint.nr_nlc_vxc`, returns E_NLC **and** the Vxc matrix) against the fused C99+OpenMP kernel of `evidence/kernel_params` (1 scheme and 6 schemes: energy + 41 distance bins, **no** Vxc) on the same `mf.grids` and the same wB97X-V/6-31G* level-1 density.

`run1/` is the archived run (cloud container, 4 cores, `OMP_NUM_THREADS=4`, PySCF 2.12.1): `run.out`, `run.out.rc` (0, observed), `host.txt`, `MANIFEST.sha256`. Times are the minimum over 3 repeats (1 repeat for systems with >= 40,000 kept points: benzene dimer A and larger). The script was not edited after the first commit; SCF wall times are in the output but are not part of the comparison.

Not like-for-like (the native call also builds Vxc), and 4 cores are not comparable with the 16/24 threads in the manuscript. NumPy was not timed in this run.
