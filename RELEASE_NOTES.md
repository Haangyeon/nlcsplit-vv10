# nlcsplit 0.2.0

Changes relative to the archived 0.1.0 record (Zenodo 10.5281/zenodo.24187761, export-20261113):

- Adds distance-resolved inter-fragment spectra E_AB(R), two-zone attribution (`nlc.two_zone_attribution`) and the thread-deterministic spherical Hirshfeld partition (`hirshfeld-spherical`), with their tests and archived evidence.
- Adds the example `nlcsplit/examples/spectrum_two_zone.py`.
- Adds evidence for the 22-complex S22 survey, the timing comparison with PySCF, and an F-SAPT0 comparison of atom-pair maps (`evidence/fsapt_pilot/`).
- **Behaviour change:** the default partition is now `becke-becke-rad` (Becke cells with atomic-size adjustment) instead of the unadjusted `becke`, which moves density near heavy atoms onto hydrogen. Pass `scheme="becke"` to reproduce 0.1.0 numbers and archived evidence that relied on the default. Atom-resolved values still depend strongly on the partition and are not atomic dispersion energies (`evidence/fsapt_pilot/`).
- **Fix:** `hirshfeld-spherical` averaged free-atom densities with an inexact quadrature, so the arbitrary orientation of degenerate C and O orbitals could change the weights between runs. It now uses Lebedev quadrature; values differ slightly from those in earlier archived evidence.
- Two archives hold output of `spectrum_two_zone.py`. The values printed in the software article come from `evidence/default_scheme_change/spectrum_two_zone.out` (current default). `evidence/software_article/` was recorded before the change with the old default `becke` and is kept unchanged as a historical record; its atom-pair values therefore differ.
- S22 geometries are not shipped. Fetch them with `nlcsplit/tools/get_s22.sh`; evidence scripts expect them in `S22DIR`, and `run_native_timing.py` at the path written in the script.
- One comment line in `evidence/common_grid/run_s22_full_batch.sh` had a network endpoint redacted; the corresponding MANIFEST.sha256 entry was updated. No code or numerical output in that file changed.
