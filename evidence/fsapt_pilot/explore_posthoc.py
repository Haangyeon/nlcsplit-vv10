"""POST-HOC, exploratory (not part of PROTOCOL.md): where do the maps differ?
Element-pair shares (%) of the inter-fragment total, and TVD of each VV10 partition against F-SAPT.
"""
import contextlib
import io
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "compare.py")).read().split("rows, out = [], {}")[0]
ns = {"__file__": os.path.join(HERE, "compare.py")}
exec(src, ns)

for name in ns["NAMES"]:
    summ = json.load(open(os.path.join(HERE, name, "summary.json")))
    frags, sym = summ["fragments"], summ["symbols"]
    xyz = ns["geometry"](name, frags)
    rec = ns["vv10_record"](name)
    maps = {"F-SAPT": ns["fsapt_map"](os.path.join(HERE, name), frags)[0], "D4": ns["d4_map"](sym, xyz, frags)}
    for s in ns["SCHEMES"]:
        maps["VV10:" + s] = np.array(rec["schemes"][s]["e_atom_inter_kcal"])
    a, b = [sym[i] for i in frags[0]], [sym[i] for i in frags[1]]
    kinds = sorted({"".join(sorted((x, y))) for x in a for y in b})
    print("\n%s  %-26s %s   TVD vs F-SAPT" % (name, "map", " ".join("%7s" % k for k in kinds)))
    ref = ns["shares"](maps["F-SAPT"])
    for label, m in maps.items():
        p = ns["shares"](m)
        sh = [100 * sum(p[i, j] for i, x in enumerate(a) for j, y in enumerate(b) if "".join(sorted((x, y))) == k)
              for k in kinds]
        print("        %-26s %s   %.3f" % (label, " ".join("%7.1f" % v for v in sh), ns["tvd"](p, ref)))
