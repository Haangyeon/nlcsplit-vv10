# nlcsplit 0.2.0

Changes relative to the archived 0.1.0 record (Zenodo 10.5281/zenodo.24187761, export-20261113):

- Adds distance-resolved inter-fragment spectra E_AB(R), two-zone attribution (`nlc.two_zone_attribution`) and the thread-deterministic spherical Hirshfeld partition (`hirshfeld-spherical`), with their tests and archived evidence.
- Adds the example `nlcsplit/examples/spectrum_two_zone.py`.
- Adds evidence for the 22-complex S22 survey, the timing comparison with PySCF, and an F-SAPT0 comparison of atom-pair maps (`evidence/fsapt_pilot/`).
- **Caution:** atom-resolved VV10 values depend strongly on the partition. The default `becke` scheme has no atomic-size adjustment and over-weights hydrogen; prefer `becke-becke-rad` for atom-level output, and do not read atom-pair values as atomic dispersion energies.
- S22 geometries are not shipped. Fetch them with `nlcsplit/tools/get_s22.sh`; evidence scripts expect them in `S22DIR`, and `run_native_timing.py` at the path written in the script.
- One comment line in `evidence/common_grid/run_s22_full_batch.sh` had a network endpoint redacted; the corresponding MANIFEST.sha256 entry was updated. No code or numerical output in that file changed.
