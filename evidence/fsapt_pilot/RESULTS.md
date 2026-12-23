# F-SAPT pilot: results

Run 2026-12-23, cloud container, 4 cores. Psi4 1.11 `fisapt0`/jun-cc-pVDZ (frozen core), dftd4 4.3.1;
VV10 matrices reused from `spatial_pair_all22_cloud_s*`. Protocol: `PROTOCOL.md` (committed first, 600d440).

## Correction made during the run
The first comparison (`compare_v1_atom_order_bug.out`) is **wrong**: Psi4 was given fragment A's atoms
first and the script read its matrices back in the original atom order. The script's own diagnostic showed
up to 94% of the dispersion outside the A x B block. Only S22_17, whose order is unchanged, was
unaffected. The fix is the index mapping plus an assertion; metrics and decision rule were not changed.

## Pre-registered result (`compare.out`)
| dimer | TVD VV10 (becke) | TVD D4 | TVD R^-6 |
|---|---|---|---|
| S22_02 water | 0.525 | 0.137 | 0.663 |
| S22_08 methane | 0.453 | 0.152 | 0.497 |
| S22_17 benzene-water | 0.545 | 0.175 | 0.640 |
| S22_11 benzene PD | 0.289 | 0.111 | 0.484 |
| S22_20 benzene T | 0.398 | 0.116 | 0.549 |

D4 is closer to F-SAPT in 5/5, mean difference 0.30. **Verdict: D4 is the better proxy.** The sign changes
with the VV10 partition for one dimer (S22_11, by 0.003), below the two needed to call it partition-dependent.

## Post-hoc, exploratory (`explore_posthoc.out`)
`becke` has no atomic-size adjustment and moves weight from C/O onto H (methane dimer H-H share 64% vs
19% in F-SAPT). With `becke-becke-rad` the VV10 map is much closer (0.321, 0.152, 0.297, 0.107, 0.137),
matching or nearly matching D4 on three dimers and not clearly beating it on any. This choice was made
after seeing the data and is not a confirmed result.

## What follows
- VV10 atom-pair maps should not be read as atomic dispersion maps, least of all with `becke`.
- Atom-level statements made from plain-Becke heat maps (e.g. the H1-dominated T-shaped benzene dimer)
  are partition artefacts to a large degree.
- Five dimers, one basis, one functional. F-SAPT's orbital-population assignment is itself a convention.
