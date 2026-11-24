
import sys, json, numpy as np
sys.path.insert(0, '.')
import lbb3d_vertex as L
res = {}
for n in (64, 128, 256):
    d = np.load('oct_main_n%d.npz' % n)
    P = d['rays']; T = d['cones']
    pr = L.ConeProblem.__new__(L.ConeProblem); pr.P = P; pr.T = T; pr.trep = d['rep_cones']
    radii = L.polar_radii(n, 0.003, 2)
    fine, b2, macro = L.cell_labels(pr, n, radii)
    Z = d['Z_dual']; Z = Z / np.trace(Z, axis1=1, axis2=2).sum(); ZF = d['ZF']
    u = np.unique(macro)
    res[n] = (u, L._agg(Z, macro), L._agg(ZF, macro))
for a, b in ((64, 128), (128, 256), (64, 256)):
    ua, Za, Fa = res[a]; ub, Zb, Fb = res[b]
    assert (ua == ub).all()
    Da = Za - Fa; Db = Zb - Fb
    print(a, b, 'sum|D_a|=%.3e sum|D_b|=%.3e corr=%.4f  sum|ZF_a-ZF_b|=%.3e  sum|Z_a-Z_b|=%.3e' % (np.linalg.norm(Da, axis=(1,2)).sum(), np.linalg.norm(Db, axis=(1,2)).sum(),
          (Da*Db).sum()/np.sqrt((Da*Da).sum()*(Db*Db).sum()), np.linalg.norm(Fa-Fb, axis=(1,2)).sum(), np.linalg.norm(Za-Zb, axis=(1,2)).sum()))
u, Z, F = res[256]
D = Z - F
i = np.argmax(np.linalg.norm(D, axis=(1,2)))
np.set_printoptions(precision=5, suppress=True, linewidth=200)
print('largest macro cell diff, label', u[i]); print(Z[i]); print(F[i])
print('objective of macro-diff: <D,W0> =', np.einsum('nij,ij->', D, L.W0), ' trace', np.trace(D, axis1=1, axis2=2).sum())
