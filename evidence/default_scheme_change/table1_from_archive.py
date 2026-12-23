#!/usr/bin/env python3
"""Re-tabulate Table 1 of paper/jcc_software.md with `becke-becke-rad` as primary partition.

No new quantum chemistry: reads the archived per-scheme values in
evidence/spatial_pair/spatial_pair_s22.json and evidence/large_and_basis/wo5_large_and_basis.json.
"""
import json
import os

import numpy as np

EV = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
a = json.load(open(os.path.join(EV, "spatial_pair", "spatial_pair_s22.json")))
b = json.load(open(os.path.join(EV, "large_and_basis", "wo5_large_and_basis.json")))
NEW = "becke-becke-rad"


def share_below(bins, edges, total, cut=3.5):
    """Percent of E_AB in the bins whose upper edge is <= cut (angstrom)."""
    n = int(np.searchsorted(edges, cut, side="right")) - 1
    assert abs(edges[n] - cut) < 1e-9, "cutoff is not a bin edge"
    return 100.0 * float(np.sum(bins[:n])) / total


print("system | E_AB becke | E_AB becke-becke-rad | span4 | span6 | share<3.5 becke | share<3.5 becke-becke-rad")
for s in a["systems"]:
    edges = a["bin_edges_finite_angstrom"]
    r = {}
    for sch in ("becke", NEW):
        d = s["schemes"][sch]
        bins = next(v for k, v in d.items() if "bin" in k and isinstance(v, list))
        tot = float(np.sum(bins))
        r[sch] = (tot, share_below(bins, edges, tot))
    print("%s | %.4f | %.4f | %.4f | %.4f | %.1f | %.1f" % (
        s["name_en"], r["becke"][0], r[NEW][0], s["span_family_kcal"], s["span_all6_kcal"], r["becke"][1], r[NEW][1]))
for s in b["large_systems_631gs_l1"]:
    edges = [e for e in s["bin_edges_ang"] if isinstance(e, (int, float))]
    r = {}
    for sch in ("becke", NEW):
        tot = s["schemes_e_ab_kcal"][sch]
        r[sch] = (tot, share_below(s["schemes_bins_kcal"][sch], edges, tot))
    assert abs(r["becke"][1] - s["becke_band_pct"]["short_lt_3_5"]) < 1e-6
    print("%s | %.4f | %.4f | %.4f | %.4f | %.1f | %.1f" % (
        s["key"], r["becke"][0], r[NEW][0], s["span_becke4_kcal"], s["span_all6_kcal"], r["becke"][1], r[NEW][1]))
