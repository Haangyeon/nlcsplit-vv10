"""Fragment, atom-pair, distance-resolved and two-zone VV10 attribution for the water dimer.

Runs in about a minute on a few cores (wB97X-V/6-31G*, grid level 1).
"""
import os
import sys

# Runs from a source tree without installation; harmless if nlcsplit is installed.
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

import numpy as np
from pyscf import gto
from nlcsplit import geomlib, nlc, partition

K = 627.509474  # kcal/mol per hartree

mol = gto.M(atom=geomlib.h2o_dimer(), basis="6-31g*", unit="Angstrom", verbose=0)
mf, *_ = partition.scf_grid(mol, xc="wb97x_v", level=1, basis="6-31g*")
b, C = mf._numint.nlc_coeff("wb97x_v")[0][0]

coords, weights, owner = partition.atom_partition(mol, level=1, scheme="becke")
ao = mf._numint.eval_ao(mol, coords, deriv=1)
rho = mf._numint.eval_rho(mol, ao, mf.make_rdm1(), xctype="GGA")
sigma = rho[1] ** 2 + rho[2] ** 2 + rho[3] ** 2
fragments = geomlib.FRAGS["(H2O)2"]
args = (coords, weights, rho[0], sigma)

# 1. fragment blocks
res = nlc.fragment_decomposition(*args, fragments, b=b, C=C, owner=owner)
print("E_AB = %.4f kcal/mol" % (res["inter"][(0, 1)] * K))

# 2. atom-pair matrix (E_atom_full[a, b] is the whole a-b contribution)
atom = nlc.atom_pair_decomposition(*args, mol.natm, fragments, b=b, C=C, owner=owner)
pairs = sorted((atom["E_atom_full"][a, c] * K, a, c)
               for a in fragments[0] for c in fragments[1])
for e, a, c in pairs[:3]:
    print("  %s%d-%s%d %.4f" % (mol.atom_symbol(a), a, mol.atom_symbol(c), c, e))

# 3. distance spectrum for six partition schemes, then the two-zone report
edges = np.append(np.arange(0.0, 15.0 + 0.125, 0.25), np.inf)  # angstrom
bins = {}
for scheme in ("becke", "becke-becke-rad", "becke-treutler", "stratmann",
               "voronoi", "hirshfeld-spherical"):
    soft = partition.scheme_factors(mol, coords, scheme=scheme, basis="6-31g*")
    spec = nlc.distance_binned_inter_energy(*args, fragments, edges, b=b, C=C, soft=soft)
    bins[scheme] = spec["bin_energies"]
    print("%-20s E_AB = %.4f" % (scheme, spec["total_inter"] * K))

z = nlc.two_zone_attribution(edges, bins, r_cut=4.5)
print("R < 4.5 A  span = %.4f kcal/mol" % (z["interface_span"] * K))
print("R >= 4.5 A span = %.4f kcal/mol" % (z["asymp_span"] * K))
