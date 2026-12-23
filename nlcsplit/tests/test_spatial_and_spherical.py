"""Unit and negative-control tests for WO1:
- atom_pair_decomposition closure & aggregation to inter/intra
- distance_binned_inter_energy closure & tail-truncation negative control
- hirshfeld-spherical thread-determinism across OMP/OpenBLAS threads (T=1 vs T=4)
"""
import json
import os
import subprocess
import sys

import numpy as np
import pytest
from pyscf import gto

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from nlcsplit import nlc, partition  # noqa: E402


A = np.array([-1.5, 0.0, 0.0])
B = np.array([1.5, 0.0, 0.0])
EXPO = 1.35


def _synthetic_grid_and_density(n=11, step=0.6):
    k = np.arange(n) - (n - 1) / 2.0
    coords = step * np.stack(np.meshgrid(k, k, k, indexing="ij"), -1).reshape(-1, 3)
    coords = coords + np.array([0.09, -0.05, 0.04])
    ra, rb = coords - A, coords - B
    d2a = np.einsum("ij,ij->i", ra, ra)
    d2b = np.einsum("ij,ij->i", rb, rb)
    rhoa = np.exp(-EXPO * d2a)
    rhob = np.exp(-EXPO * d2b)
    gv = -2.0 * EXPO * (ra * rhoa[:, None] + rb * rhob[:, None])
    rho = rhoa + rhob
    sigma = np.einsum("ij,ij->i", gv, gv)
    weights = np.full(len(coords), step ** 3)
    owner = (np.linalg.norm(coords - B, axis=1) < np.linalg.norm(coords - A, axis=1)).astype(int)
    s0 = 1.0 / (1.0 + np.exp(-2.2 * coords[:, 0]))
    soft = np.vstack([s0, 1.0 - s0])
    return coords, weights, rho, sigma, owner, soft


def test_atom_pair_decomposition_closure_synthetic_and_h2o_dimer():
    coords, weights, rho, sigma, owner, soft = _synthetic_grid_and_density()
    frags = [[0], [1]]
    for kw in ({"owner": owner}, {"soft": soft}):
        ap = nlc.atom_pair_decomposition(
            coords, weights, rho, sigma, 2, frags, closure_check=True, **kw
        )
        fd = nlc.fragment_decomposition(
            coords, weights, rho, sigma, frags, closure_check=True, **kw
        )
        E_atom = ap["E_atom"]
        assert E_atom.shape == (2, 2)
        assert np.allclose(E_atom, E_atom.T, atol=1e-15, rtol=0.0)
        assert abs(E_atom.sum() - fd["E_nl_ref"]) <= 1e-12 * abs(fd["E_nl_ref"])
        assert abs(2.0 * E_atom[0, 1] - fd["inter"][(0, 1)]) <= 1e-12 * abs(fd["inter"][(0, 1)])

    # Real water dimer geometry on Becke soft partition
    mol = gto.M(
        atom=[
            ("O", (0.0, 0.0, 0.0)), ("H", (0.0, 0.757, 0.587)), ("H", (0.0, -0.757, 0.587)),
            ("O", (0.0, 0.0, 2.95)), ("H", (0.0, 0.0, 1.99)), ("H", (0.0, 0.757, 3.53)),
        ],
        basis="6-31g*",
        unit="Angstrom",
        verbose=0,
    )
    _mf, c_r, w_r, rho_r, sig_r = partition.scf_grid(mol, xc="wb97x_v", level=0, basis="6-31g*")
    S_becke = partition.scheme_factors(mol, c_r, scheme="becke", basis="6-31g*")
    frags_w = [[0, 1, 2], [3, 4, 5]]
    ap_w = nlc.atom_pair_decomposition(
        c_r, w_r, rho_r, sig_r, mol.natm, frags_w, soft=S_becke, closure_check=True
    )
    fd_w = nlc.fragment_decomposition(
        c_r, w_r, rho_r, sig_r, frags_w, soft=S_becke, closure_check=True
    )
    assert abs(ap_w["E_nl"] - fd_w["E_nl_ref"]) <= 1e-12 * abs(fd_w["E_nl_ref"])
    inter_sum = 2.0 * ap_w["E_atom"][np.ix_(frags_w[0], frags_w[1])].sum()
    assert abs(inter_sum - fd_w["inter"][(0, 1)]) <= 1e-12 * abs(fd_w["inter"][(0, 1)])


def test_atom_pair_negative_control_dropped_atom_or_half_block_fails():
    coords, weights, rho, sigma, owner, soft = _synthetic_grid_and_density()
    # Dropping fragment 1 leaves atom 1 unaccounted for -> closure_check must raise AssertionError
    with pytest.raises(AssertionError):
        nlc.atom_pair_decomposition(
            coords, weights, rho, sigma, 2, [[0]], owner=owner, closure_check=True
        )
    # Missing the factor of 2 on off-diagonal half-blocks fails independent E_nl_ref closure
    ap = nlc.atom_pair_decomposition(
        coords, weights, rho, sigma, 2, [[0], [1]], soft=soft, closure_check=True
    )
    E_atom = ap["E_atom"]
    half_sum = ap["intra"][0] + ap["intra"][1] + E_atom[0, 1]  # omitted symmetric transpose half
    assert abs(half_sum - ap["E_nl_ref"]) > 1e-6 * abs(ap["E_nl_ref"])
    with pytest.raises(ValueError):
        bad_soft = soft.copy()
        bad_soft[0, :5] += 0.25
        nlc.atom_pair_decomposition(
            coords, weights, rho, sigma, 2, [[0], [1]], soft=bad_soft, closure_check=True
        )


def test_distance_binned_inter_energy_and_truncated_negative_control():
    coords, weights, rho, sigma, owner, soft = _synthetic_grid_and_density()
    frags = [[0], [1]]
    full_edges = np.concatenate([np.arange(0.0, 10.01, 0.25), [np.inf]])
    for kw in ({"owner": owner}, {"soft": soft}):
        db = nlc.distance_binned_inter_energy(
            coords, weights, rho, sigma, frags, full_edges, unit="Angstrom", **kw
        )
        fd = nlc.fragment_decomposition(coords, weights, rho, sigma, frags, **kw)
        total_inter = fd["inter"][(0, 1)]
        assert abs(db["bin_energies"].sum() - total_inter) < 1e-11 * max(1.0, abs(total_inter))
        assert abs(db["cum_energies"][-1] - total_inter) < 1e-11 * max(1.0, abs(total_inter))

    # Negative control: omitting long-R tail misses non-zero pairs -> AssertionError must trigger
    truncated_edges = np.arange(0.0, 2.01, 0.25)
    with pytest.raises(AssertionError):
        nlc.distance_binned_inter_energy(
            coords, weights, rho, sigma, frags, truncated_edges, soft=soft, unit="Angstrom"
        )


def test_spherical_hirshfeld_thread_determinism_t1_vs_t4():
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    worker = r"""
import json, sys
import numpy as np
sys.path.insert(0, %r)
from pyscf import gto
from nlcsplit import nlc, partition

# Closed-shell HCN...NH3 complex (24 electrons) exercising open-shell C (3P) and N (4S) free atoms
mol = gto.M(
    atom="H 0 0 -1.06; C 0 0 0; N 0 0 1.15; N 0 0 3.30; H 0 0.94 3.68; H 0.81 -0.47 3.68; H -0.81 -0.47 3.68",
    basis="6-31g*",
    unit="Angstrom",
    verbose=0,
)
frags = [[0, 1, 2], [3, 4, 5, 6]]
_mf, coords, w, rho, sig = partition.scf_grid(mol, xc="wb97x_v", level=0, basis="6-31g*")
S = partition.scheme_factors(mol, coords, scheme="hirshfeld-spherical", basis="6-31g*")
assert np.abs(S.sum(axis=0) - 1.0).max() < 1e-12
res = nlc.fragment_decomposition(coords, w, rho, sig, frags, soft=S, closure_check=True)
print(json.dumps({
    "eab_kcal": float(res["inter"][(0, 1)] * 627.509474),
    "S": S.tolist(),
}))
""" % root

    outs = {}
    for nt in (1, 4):
        env = dict(os.environ)
        for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
            env[var] = str(nt)
        proc = subprocess.run(
            [sys.executable, "-c", worker],
            cwd=root,
            env=env,
            capture_output=True,
            text=True,
        )
        assert proc.returncode == 0, f"T={nt} worker failed (rc={proc.returncode}):\n{proc.stderr}"
        outs[nt] = json.loads(proc.stdout.strip().splitlines()[-1])

    S1 = np.asarray(outs[1]["S"])
    S4 = np.asarray(outs[4]["S"])
    max_ds = float(np.abs(S1 - S4).max())
    diff_eab = abs(outs[1]["eab_kcal"] - outs[4]["eab_kcal"])
    assert max_ds <= 1e-4, f"max|dS| = {max_ds:.3e} > 1e-4 across threads"
    assert diff_eab <= 1e-4, f"|dE_AB| = {diff_eab:.3e} kcal/mol > 1e-4 across threads"


def test_spherical_hirshfeld_angular_quadrature_is_converged():
    """球平均必须与求积阶数无关，否则简并开壳层原子 (C/O) 的 p 轨道取向会漏进权重。"""
    mol = gto.M(atom="C 0 0 0; O 0 0 1.13", basis="6-31g*", unit="Angstrom", verbose=0)
    x = np.linspace(-2.0, 3.0, 9)
    coords = np.array([(i, j, k) for i in x for j in x for k in x])
    S302 = partition.spherical_hirshfeld_factors(mol, coords, ndir=302)[0]
    S590 = partition.spherical_hirshfeld_factors(mol, coords, ndir=590)[0]
    assert np.abs(S302 - S590).max() < 1e-8


def test_default_scheme_has_atomic_size_adjustment():
    mol = gto.M(atom="C 0 0 0; H 0 0 1.09", basis="sto-3g", unit="Angstrom", spin=1, verbose=0)
    coords = np.random.default_rng(0).uniform(-3, 4, size=(200, 3))
    assert partition.DEFAULT_SCHEME == "becke-becke-rad"
    default = partition.scheme_factors(mol, coords)
    assert np.array_equal(default, partition.scheme_factors(mol, coords, scheme="becke-becke-rad"))
    assert np.abs(default - partition.scheme_factors(mol, coords, scheme="becke")).max() > 0.1


def test_two_zone_attribution_and_negative_controls():
    edges = np.array([0.0, 1.5, 3.0, 4.5, 6.0, np.inf], dtype=float)
    scheme_bins = {
        "becke": np.array([-0.10, -0.50, -0.25, -0.08, -0.02]),
        "stratmann": np.array([-0.12, -0.44, -0.22, -0.08, -0.02]),
        "voronoi": np.array([-0.09, -0.53, -0.26, -0.08, -0.02]),
    }
    refs = {k: float(v.sum()) for k, v in scheme_bins.items()}
    res = nlc.two_zone_attribution(edges, scheme_bins, r_cut=4.5, ref_totals=refs)
    assert res["cut_index"] == 3
    assert abs(res["asymp_span"]) < 1e-15
    assert abs(res["l1_interface_fraction"] - 1.0) < 1e-15
    assert abs(res["E_interface"]["becke"] + res["E_asymp"]["becke"] - refs["becke"]) < 1e-15

    # Negative control 1: non-grid-aligned r_cut must raise ValueError
    with pytest.raises(ValueError):
        nlc.two_zone_attribution(edges, scheme_bins, r_cut=4.25)

    # Negative control 2: corrupted reference total must fail closure assertion
    bad_refs = dict(refs)
    bad_refs["becke"] = refs["becke"] + 1e-4
    with pytest.raises(AssertionError):
        nlc.two_zone_attribution(edges, scheme_bins, r_cut=4.5, ref_totals=bad_refs)

    # Negative control 3: injecting tail discrepancy must show up in asymp_span and l1_interface_fraction
    perturbed = {k: v.copy() for k, v in scheme_bins.items()}
    perturbed["voronoi"][3] -= 0.05
    res_p = nlc.two_zone_attribution(edges, perturbed, r_cut=4.5)
    assert abs(res_p["asymp_span"] - 0.05) < 1e-12
    assert res_p["l1_interface_fraction"] < 0.90
