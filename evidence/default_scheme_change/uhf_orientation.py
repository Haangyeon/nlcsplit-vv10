import sys, numpy as np
from pyscf import gto, scf, dft
sym, mult, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
atm = gto.M(atom=f"{sym} 0 0 0", basis="6-31g*", spin=mult-1, verbose=0)
mf = scf.UHF(atm); mf.conv_tol = 1e-10; e = mf.kernel(); dm = mf.make_rdm1()
rad = np.exp(np.linspace(np.log(0.05), np.log(8), 200))
def avg(dirs, w):
    pts = (rad[:, None, None] * dirs[None]).reshape(-1, 3)
    ao = dft.numint.eval_ao(atm, pts)
    return dft.numint.eval_rho(atm, ao, dm[0] + dm[1]).reshape(len(rad), len(dirs)) @ w
i = np.arange(252); phi = np.arccos(1 - 2*(i+.5)/252); th = np.pi*(1+5**.5)*i
fib = np.stack([np.sin(phi)*np.cos(th), np.sin(phi)*np.sin(th), np.cos(phi)], 1)
leb = dft.gen_grid.MakeAngularGrid(302)
np.savez(out, e=e, dm=dm[0]+dm[1], fib=avg(fib, np.full(252, 1/252)), leb=avg(leb[:, :3], leb[:, 3]/leb[:, 3].sum()))
