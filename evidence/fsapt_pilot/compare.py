"""Compare inter-fragment atom-pair maps: VV10 (archived) vs F-SAPT0 dispersion vs baselines.

Metrics and decision rule are those of PROTOCOL.md. Run with a Python that has numpy and dftd4.
"""
import json
import os

import numpy as np
from dftd4.interface import DampingParam, DispersionModel

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
K = 627.509474
BOHR = 1.0 / 0.529177210903  # bohr per angstrom
NAMES = ["S22_02", "S22_08", "S22_17", "S22_11", "S22_20"]
Z = {"H": 1, "C": 6, "N": 7, "O": 8}
SCHEMES = ["becke", "becke-becke-rad", "becke-treutler", "stratmann", "voronoi", "hirshfeld-spherical"]


def vv10_record(name):
    for i in range(5):
        p = os.path.join(ROOT, "evidence", "spatial_pair_all22_cloud_s%d" % i, "spatial_pair_s22.json")
        for s in json.load(open(p))["systems"]:
            if s["name"] == name:
                return s
    raise KeyError(name)


def fsapt_map(d, frags):
    """Orbital-pair dispersion -> atom pairs (kcal/mol), rows frags[0], cols frags[1]."""
    disp = np.loadtxt(os.path.join(d, "Disp.dat"), ndmin=2)
    qa = np.loadtxt(os.path.join(d, "QA.dat"), ndmin=2)
    qb = np.loadtxt(os.path.join(d, "QB.dat"), ndmin=2)
    natm, na, nb = qa.shape[0], qa.shape[1], qb.shape[1]
    assert disp.shape == (natm + na + 1, natm + nb + 1), disp.shape
    block = disp[natm:natm + na, natm:natm + nb] * K
    assert abs(block.sum() - disp.sum() * K) < 1e-8, "dispersion outside the orbital block"
    wa = qa / qa.sum(axis=0)
    wb = qb / qb.sum(axis=0)
    full = wa @ block @ wb.T
    # Psi4 was given fragment A's atoms first, then B's, so its atom index k is (frags[0]+frags[1])[k].
    n0 = len(frags[0])
    out = full[:n0, n0:]
    lost = full.sum() - out.sum()  # weight an orbital places on the partner's atoms
    assert abs(lost) < 0.02 * abs(full.sum()), "atom mapping wrong: %.3f outside the A x B block" % (lost / full.sum())
    return out, float(block.sum()), float(lost), float(qa.sum(axis=0).min()), float(qb.sum(axis=0).min())


def d4_map(symbols, xyz, frags):
    model = DispersionModel(np.array([Z[s] for s in symbols]), xyz * BOHR)
    res = model.get_pairwise_dispersion(DampingParam(method="wb97x"))
    e2 = np.asarray(res["additive pairwise energy"]) * K
    return 2.0 * e2[np.ix_(frags[0], frags[1])]  # symmetric matrix holds half per element


def geometry(name, frags):
    """Coordinates (angstrom) in original atom order, from the geom.xyz Psi4 wrote in fragment order."""
    order = frags[0] + frags[1]
    lines = open(os.path.join(HERE, name, "geom.xyz")).read().split("\n")
    xyz = np.empty((len(order), 3))
    xyz[order] = [[float(v) for v in l.split()[1:4]] for l in lines[2:2 + len(order)]]
    return xyz


def shares(m):
    return m / m.sum()


def tvd(p, q):
    return 0.5 * float(np.abs(p - q).sum())


def pearson(p, q):
    return float(np.corrcoef(p.ravel(), q.ravel())[0, 1])


rows, out = [], {}
for name in NAMES:
    d = os.path.join(HERE, name)
    summ = json.load(open(os.path.join(d, "summary.json")))
    frags, symbols = summ["fragments"], summ["symbols"]
    xyz = geometry(name, frags)
    rec = vv10_record(name)
    assert rec["fragments"] == frags
    fs, fs_total, lost, qmin_a, qmin_b = fsapt_map(d, frags)
    assert abs(fs_total - summ["components_kcal"]["SAPT DISP ENERGY"]) < 1e-4, (fs_total, summ["components_kcal"])
    d4 = d4_map(symbols, xyz, frags)
    r = np.linalg.norm(xyz[frags[0]][:, None, :] - xyz[frags[1]][None, :, :], axis=2)
    geom = -(r ** -6)
    ref = shares(fs)
    res = {"fsapt_disp_kcal": fs_total, "fsapt_share_outside_pair_block": lost / fs_total,
           "fsapt_min_population_sum": min(qmin_a, qmin_b), "d4_inter_kcal": float(d4.sum()),
           "d4": {"tvd": tvd(shares(d4), ref), "r": pearson(shares(d4), ref)},
           "r6": {"tvd": tvd(shares(geom), ref), "r": pearson(shares(geom), ref)}, "vv10": {}}
    for s in SCHEMES:
        v = np.array(rec["schemes"][s]["e_atom_inter_kcal"])
        assert v.shape == fs.shape
        res["vv10"][s] = {"tvd": tvd(shares(v), ref), "r": pearson(shares(v), ref), "inter_kcal": float(v.sum()),
                          "max_positive_kcal": float(max(v.max(), 0.0))}
    res["fsapt_max_positive_kcal"] = float(max(fs.max(), 0.0))
    out[name] = res

print("TVD against F-SAPT dispersion shares (0 = identical); Pearson r in brackets")
print("%-8s %-14s %-14s %-14s | totals kcal/mol: F-SAPT, VV10(becke), D4" % ("system", "VV10(becke)", "D4", "R^-6"))
for n in NAMES:
    o = out[n]
    v = o["vv10"]["becke"]
    print("%-8s %.3f (%.3f)  %.3f (%.3f)  %.3f (%.3f)  | %7.3f %7.3f %7.3f" % (
        n, v["tvd"], v["r"], o["d4"]["tvd"], o["d4"]["r"], o["r6"]["tvd"], o["r6"]["r"],
        o["fsapt_disp_kcal"], v["inter_kcal"], o["d4_inter_kcal"]))

print("\nTVD(D4) - TVD(VV10) by partition (positive = VV10 closer to F-SAPT)")
print("%-8s " % "system" + " ".join("%14s" % s[:14] for s in SCHEMES))
for n in NAMES:
    print("%-8s " % n + " ".join("%14.3f" % (out[n]["d4"]["tvd"] - out[n]["vv10"][s]["tvd"]) for s in SCHEMES))

diff = np.array([out[n]["d4"]["tvd"] - out[n]["vv10"]["becke"]["tvd"] for n in NAMES])
flips = sum(len({np.sign(out[n]["d4"]["tvd"] - out[n]["vv10"][s]["tvd"]) for s in SCHEMES}) > 1 for n in NAMES)
if (diff > 0).sum() >= 4 and diff.mean() >= 0.03:
    verdict = "VV10 map carries information beyond tabulated pairwise C6"
elif (diff < 0).sum() >= 4 and -diff.mean() >= 0.03:
    verdict = "D4 is the better proxy"
else:
    verdict = "no demonstrated difference"
if flips >= 2:
    verdict += " -- PARTITION-DEPENDENT (sign changes for %d dimers)" % flips
print("\nmean TVD(D4)-TVD(VV10) = %.4f; VV10 closer in %d/5; partition sign changes in %d/5" %
      (diff.mean(), int((diff > 0).sum()), flips))
print("VERDICT:", verdict)
json.dump(out, open(os.path.join(HERE, "compare.json"), "w"), indent=1)
