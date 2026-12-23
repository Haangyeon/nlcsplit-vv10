#!/usr/bin/env python3
"""Figure 1 of paper/jcc_software.md: the distance spectrum with `becke-becke-rad` as primary partition.

Same plotting code and archived data as figs/fig_spatial_distance_spectrum.png (which uses `becke`);
only the scheme shown in panel (a) differs. Panel (b), the spread over four schemes, is unchanged.
"""
import json
import os
import shutil
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from nlcsplit import figures  # noqa: E402

data = json.load(open(os.path.join(ROOT, "evidence", "spatial_pair", "spatial_pair_s22.json")))
for s in data["systems"]:
    s["schemes"]["becke"] = s["schemes"]["becke-becke-rad"]
with tempfile.TemporaryDirectory() as tmp:
    figures.OUT = tmp
    out = os.path.join(ROOT, "figs", "fig_spatial_distance_spectrum_sizeadj.png")
    shutil.copy(figures.fig_spatial_distance_spectrum(data), out)
print(out)
