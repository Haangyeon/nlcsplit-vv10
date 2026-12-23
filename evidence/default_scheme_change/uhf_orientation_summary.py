# usage: python uhf_orientation_summary.py DIR   (DIR holds SYM_THREADS_REPEAT.npz written by uhf_orientation.py)
import sys, glob
import numpy as np
for s in "CNO":
    d = [np.load(f) for f in sorted(glob.glob(sys.argv[1] + "/" + s + "_*.npz"))]
    rel = lambda k: max(np.max(np.abs(x[k] / d[0][k] - 1)) for x in d)
    print(s, "runs=%d dE=%.1e dDM=%.1e" % (len(d), max(abs(x["e"] - d[0]["e"]) for x in d),
          max(np.abs(x["dm"] - d[0]["dm"]).max() for x in d)),
          "rel.spread of spherical average: fibonacci252=%.1e lebedev302=%.1e" % (rel("fib"), rel("leb")))
