"""F-SAPT0/jun-cc-pVDZ for one S22 dimer. Usage: python run_fsapt.py S22_02 OUTDIR

Writes Psi4's fsapt/*.dat matrices to OUTDIR and prints the SAPT0 components.
Fragment order (A, B) is the order used in the archived VV10 atom-pair matrices.
"""
import json
import os
import sys

import psi4

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))

name, outdir = sys.argv[1], os.path.abspath(sys.argv[2])
os.makedirs(outdir, exist_ok=True)

frags = None
for i in range(5):
    p = os.path.join(ROOT, "evidence", "spatial_pair_all22_cloud_s%d" % i, "spatial_pair_s22.json")
    for s in json.load(open(p))["systems"]:
        if s["name"] == name:
            frags = s["fragments"]
# S22DIR holds S22_XX.xyz (official GMTKN55 geometries); geom.xyz in each output directory records what was used.
s22dir = os.environ.get("S22DIR", os.path.join(ROOT, "mb_vv10_handoff", "geoms", "s22_geoms"))
lines = open(os.path.join(s22dir, name + ".xyz")).read().split("\n")
natm = int(lines[0])
atoms = [l.split() for l in lines[2:2 + natm]]
assert sorted(frags[0] + frags[1]) == list(range(natm))


def block(idx):
    return "\n".join("%s %s %s %s" % tuple(atoms[i][:4]) for i in idx)


psi4.set_memory("10 GB")
psi4.set_num_threads(4)
psi4.core.set_output_file(os.path.join(outdir, "psi4.log"), False)
psi4.geometry("0 1\n%s\n--\n0 1\n%s\nunits angstrom\nsymmetry c1\nno_com\nno_reorient\n"
              % (block(frags[0]), block(frags[1])))
psi4.set_options({"basis": "jun-cc-pvdz", "scf_type": "df", "freeze_core": True,
                  "fisapt_do_fsapt": True, "fisapt_fsapt_filepath": outdir})
psi4.energy("fisapt0")
K = 627.509474
comp = {k: psi4.variable(k) * K for k in (
    "SAPT ELST ENERGY", "SAPT EXCH ENERGY", "SAPT IND ENERGY", "SAPT DISP ENERGY",
    "SAPT DISP20 ENERGY", "SAPT EXCH-DISP20 ENERGY", "SAPT0 TOTAL ENERGY")}
json.dump({"name": name, "fragments": frags, "symbols": [a[0] for a in atoms],
           "psi4": psi4.__version__, "components_kcal": comp},
          open(os.path.join(outdir, "summary.json"), "w"), indent=1)
print(name, "psi4", psi4.__version__)
for k, v in comp.items():
    print("  %-26s %10.4f kcal/mol" % (k, v))
print("files", sorted(os.listdir(outdir)))
