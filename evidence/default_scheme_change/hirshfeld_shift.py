import sys, numpy as np
sys.path.insert(0, sys.argv[1])
from nlcsplit import nlc, partition
from pyscf import gto
K = 627.509474
import os; geo = os.environ["S22DIR"] + "/"
for name, na in [("S22_02", 3), ("S22_03", 5)]:
    lines = open(geo + name + ".xyz").read().split("\n"); n = int(lines[0])
    mol = gto.M(atom="; ".join(lines[2:2+n]), basis="6-31g*", verbose=0)
    frags = [list(range(na)), list(range(na, n))]
    mf, coords, w, rho, sig = partition.scf_grid(mol, level=1)
    b, C = mf._numint.nlc_coeff("wb97x_v")[0][0]
    S = partition.scheme_factors(mol, coords, scheme="hirshfeld-spherical")
    r = nlc.fragment_decomposition(coords, w, rho, sig, frags, b=b, C=C, soft=S, closure_check=False)
    print(name, mol.atom_symbol(0), n, "hirshfeld-spherical E_AB = %.6f" % (r["inter"][(0, 1)] * K), flush=True)
