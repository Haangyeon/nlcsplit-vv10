# Default partition changed to `becke-becke-rad`; spherical Hirshfeld quadrature fixed

Cloud container, 4 cores, 2026-12-23.

- `table1_from_archive.py` / `.out`: Table 1 of the software article re-tabulated from archived per-scheme values.
- `quickstart.out`, `spectrum_two_zone.out`: the two user examples with the new default (release tree
  installed, PySCF 2.12.1).
- `uhf_orientation.py` (`python uhf_orientation.py SYM MULT OUT.npz`, run for C 3, N 4, O 3 with
  1, 2 and 4 threads, three times each) and `uhf_orientation_summary.py` / `.out`: cause of the flaky
  thread-determinism test. UHF for C and O lands on differently oriented p orbitals (same energy); the
  252-point Fibonacci average was not exact, Lebedev quadrature is.
- `hirshfeld_shift.py` (`S22DIR=... python hirshfeld_shift.py SOURCE_TREE`), `_old.out` (tree at bda5f5a),
  `_new.out`: change in `hirshfeld-spherical` values from the new quadrature. The two "fragments" are plain
  atom-index blocks, not the chemical monomers, so the E_AB values are only meaningful as old/new differences
  (2e-6 and 1.2e-5 kcal/mol). The path to the geometries was replaced by `S22DIR` after the run.
- `tests_notslow_*`, `tests_full_*`, `tests_pyargs_*` (`.out`, `.rc`): test suite of the release tree with the new
  default, on PySCF 2.14.0 and 2.12.1: `-m "not slow"`, everything from the source tree (2.14.0 only), and the
  installed package (`--pyargs nlcsplit`).
- `determinism_10x.out`: last line of ten consecutive runs of
  `test_spherical_hirshfeld_thread_determinism_t1_vs_t4` on PySCF 2.14.0. The batch hit a time limit after six
  completed runs; the remaining four were run afterwards with the same command.
