# Pilot: does the VV10 atom-pair map resemble a wavefunction dispersion map?

Written and committed before any F-SAPT or D4 number was computed. Only the archived VV10
matrices (and their known partition spreads) existed at this point.

## Systems
S22_02 water dimer, S22_08 methane dimer, S22_11 benzene dimer (parallel-displaced),
S22_17 benzene-water, S22_20 benzene dimer (T-shaped). Official S22 geometries,
`mb_vv10_handoff/geoms/s22_geoms/`.

## The three maps (inter-fragment atom pairs a in A, b in B)
1. **VV10**: `e_atom_inter_kcal` from `evidence/spatial_pair_all22_cloud_s*/spatial_pair_s22.json`
   (wB97X-V/6-31G*, grid level 1, frozen complex density). Primary partition: `becke`.
   The other five partitions are reported as sensitivity.
2. **F-SAPT (reference)**: Psi4 `fisapt0`, jun-cc-pVDZ, frozen core, dispersion = Disp20 + Exch-Disp20.
   Orbital-pair values are distributed to atom pairs with the localized-orbital populations Psi4
   writes (QA, QB), each orbital's populations normalised to 1.
3. **Baselines**: (a) D4 two-body pairwise energies (wB97X damping parameters, dftd4);
   (b) geometry only, weight proportional to R_ab^-6, no coefficients.

## Metrics
Each map is turned into shares p_ab = E_ab / sum E. Primary metric: total variation distance
TVD = 0.5 * sum |p_ab - q_ab| against the F-SAPT shares (0 = same map). Secondary: Pearson r of the
shares. Totals (kcal/mol) are reported but not used in the decision.

## Decision rule
- "VV10 map carries information beyond tabulated pairwise C6": TVD(VV10) < TVD(D4) in at least
  4 of 5 dimers AND mean TVD(D4) - TVD(VV10) >= 0.03.
- "D4 is the better proxy": the reverse in at least 4 of 5 with mean difference >= 0.03.
- Anything else: no demonstrated difference.
- If the sign of TVD(D4) - TVD(VV10) changes between VV10 partitions for 2 or more dimers, the
  result is reported as partition-dependent regardless of the above.

## Limits fixed in advance
Five dimers, one basis per method, one functional: a pilot to decide whether to go further, not a
statistical claim. F-SAPT atom assignment is itself one partition choice (orbital populations),
so it is a reference, not ground truth.
