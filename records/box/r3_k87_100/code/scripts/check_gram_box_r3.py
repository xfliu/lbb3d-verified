"""[box version of r5 check_gram.py: tet selection for the box octant, true W_T in the Monte Carlo part]
SELF-CHECK (floating point, NOT part of the proof).  For sample tetrahedra T (interior and near-edge) and the actual correctors of one class:
 (1) the certified kernel (degree-split, exact GM rules, intervals) against the SAME integrand K^T (M - lam psi u u^T) K evaluated with an
     independent higher-order GM rule on the same pieces and branches (should agree to rounding);
 (2) the bound used by the proof, Bnd = Gm + (1+t) Gr + (1+1/t) Gd (t as in the final test), against the TRUE integrand
     int_T k^T C(x)^-1 k with C(x) = kappa0 I - W_T + (Phi(x) - rho(x)) e0 e0^T (true Phi = sum beta (1-|x-c|^2/r^2)_+, true rho = sum beta c 1_{B(c,R)}),
     true representers psi_+^mu, by Monte Carlo (n points per tet): expect lambda_min(S (Bnd - Gtrue) S) >= -(Monte-Carlo noise)."""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.environ.get('CODE_DIR', '/home/xfliu/App/lbbaudit/code'))   # [box] unmodified certifier modules
import numpy as np
from fractions import Fraction as Fr
a = dict(zip(['data', 'kappa0', 'cls', 'corr', 'ntets', 'mu', 'lr', 'epsc', 'nmc', 't'], sys.argv[1:]))
mu = int(a['mu'])
import lc_cert as L1; L1.PSI_MU[0] = mu
import lc_cert2 as B, lc_geom as G, lc_core as C
PD_ = int(os.environ.get('PDEG', '3')); dD = 2 * mu + PD_   # [box/r3] PDEG=4 for the r3 certifier; PDEG=3 reproduces the original (buggy) rule choice
B.PRM.update(MU=mu, LR=int(a['lr']), EPSC=float(a['epsc']), RULES=tuple(sorted(set([1, 2, 3, PD_, (2 * dD + 2) // 2, (2 * dD) // 2, (dD + 3) // 2, (dD + 1) // 2, (2 * dD + 2) // 2 + 1]))))
if 'PDEG' in B.PRM: B.PRM.update(PDEG=PD_, SDELTA=PD_)
t0 = time.time(); k0 = Fr(a['kappa0']); D = L1.Data(a['data']); s = tuple(int(x) for x in a['cls']); ntets = int(a['ntets']); nmc = int(a['nmc']); tY = float(a['t'])
X = D.Xi / 2.0 ** D.QV; cen = X[D.tets].mean(1); rng = np.random.default_rng(5)
# [box] tet selection: distances of the centroid to the outer faces x_i = hi_i of the box octant
hi = np.array([float(h) for h in D.hi]); dfac = hi[None, :] - cen; dmin = dfac.min(1); d2nd = np.sort(dfac, 1)[:, 1]
inter = np.where(dmin > 0.1)[0]; edge = np.where(d2nd < 0.03)[0]          # interior / near an outer edge or the outer vertex
extra = [int(x) for x in os.environ.get('EXTRA_TETS', '43712').split(',') if x]   # tet of the smallest B_P eigenvalue in the certificate run
tsel = np.unique(np.concatenate([rng.choice(inter, ntets, replace=False), rng.choice(edge, max(1, ntets // 2), replace=False), np.array(extra, dtype=np.int64)]))
Wup = np.zeros((len(D.tets), 4, 4), dtype=object); Wu, Wf = G.W_exact(D.Xi, D.mi, D.tets[tsel], D.QV, D.QM); Wup[tsel] = Wu
B._G2.update(D=D, Wup=Wup, k0=k0)
R = [B._refine_tet(int(t)) for t in tsel]
P = dict(t=np.concatenate([q[0] for q in R]), lev=np.concatenate([q[1] for q in R]), lam=np.concatenate([q[2] for q in R]))
P['tptr'] = np.searchsorted(P['t'], np.arange(len(D.tets) + 1)); B._G2['P'] = P
for k, v in B._piece_weights(tsel).items(): P[k] = v
k0i = (k0.numerator << B.QW) // k0.denominator
uk, inv = np.unique(np.stack([P['t'], P['sig']], 1), axis=0, return_inverse=True); P['widx'] = inv.ravel()
Bi = np.empty((len(uk), 4, 4), dtype=object)
for i_ in range(4):
    for j_ in range(4): Bi[:, i_, j_] = [(-int(w) + (k0i if i_ == j_ else 0)) for w in Wup[uk[:, 0], i_, j_]]
Bi[:, 0, 0] = Bi[:, 0, 0] + np.array([int(x) for x in uk[:, 1]], dtype=object)
assert C.pd_bareiss(Bi).all()
mm, mr = B._inv_enclose(Bi); P['Minv_m'] = mm; P['Minv_r'] = mr
b00 = (mm[:, 0, 0] + mr[:, 0, 0])[P['widx']] * (1 + 4 * C.U); P['lamc'] = 1 / (1 + np.maximum(P['phmax'] - P['phmin'], 0) * (1 + 4 * C.U) * b00) * (1 - 1e-12)
B._GV['RU'] = B.Rules2(); CD = L1.ClassData(D, s); SP = B.SpaceP2(D, s); CHI0 = B.load_corr2(a['corr'], D, SP, CD, s); CD, SP = B.setup_class2(D, P, s, CHI0); CHI = B._GV['CHI']
aM, aR, dl, npts, nr, aD = B.verify_tets(tsel)
Gm, Gr, Gd = aM.G, aR.G, aD.G
print('[check_gram] %d tets, %d pieces (%d rim), %d points, eps %.1e %.1e %.1e  (%.0f s)' % (len(tsel), len(P['t']), nr, npts, aM.bound(), aR.bound(), aD.bound(), time.time() - t0), flush=True)
RU = B._GV['RU']; shi = max(B.PRM['RULES']); Gref = np.zeros_like(Gm)
for t in tsel:
    a0, b0 = P['tptr'][t], P['tptr'][t + 1]; g, volT, Xt = B.tet_setup(t); chiT = CHI[SP.tet_dofs(D, t)]
    idx = np.arange(a0, b0); rst = P['rst'][idx]; act0 = rst == 1; rim = (rst[:, CD.cop_active] == 2).any(1)
    if rim.any():
        Vs = B._phys(D, t, P['lam'][idx[rim]]); br, _, _ = B.rim_branch(D, CD, Vs, rst[rim], np.ones(rim.sum()), np.ones(rim.sum())); act0[rim] = br
    lamT, x, w = B.pieces_points(RU, shi, P['lam'][idx], P['lev'][idx], volT, Xt); nq = RU.gm[shi][2].shape[0]; n = len(w.m)
    Bq = L1.Dstar_pattern([L1.IA(q) for q in B.p2_grads_float(lamT.m, [gi.m[0] for gi in g])]).m
    cc = np.einsum('nil,lk->nik', Bq, chiT)
    if CD.usegam: cc[:, 0, :] += CHI[SP.gdof][None]
    K = -cc; K[:, 0, :] += np.ldexp(L1.eval_D(D, CD, L1.IA(x.m), np.repeat(act0, nq, 0)).m, CD.k2[None, :])
    M = np.repeat(P['Minv_m'][P['widx'][idx]], nq, 0); u = M[:, :, 0]
    psi = B._psi_points(D, P, idx, x, nq).m; lamc = np.repeat(P['lamc'][idx], nq)
    Mw = M - (lamc * psi)[:, None, None] * np.einsum('ni,nj->nij', u, u)
    Gref += np.einsum('nik,nij,njl,n->kl', K, Mw, K, w.m)
sc = np.sqrt(CD.s2_up) * 2.0 ** (-CD.k2); Sc = lambda A: sc[:, None] * ((A + A.T) / 2) * sc[None]
r1 = float(np.abs(Sc(Gm + Gr - Gref)).max() / np.abs(Sc(Gref)).max())
print('[check_gram] (1) certified kernel vs same integrand with GM s=%d: max rel entry diff %.2e  (%.0f s)' % (shi, r1, time.time() - t0), flush=True)
# (2) true integrand by Monte Carlo
beta = np.array([float(D.balls[cp['k']]['beta']) for cp in D.copies]); cen_c = np.array([[float(v) for v in cp['c']] for cp in D.copies])
r2c = np.array([float(D.balls[cp['k']]['r'] ** 2) for cp in D.copies]); R2c = np.array([float(D.balls[cp['k']]['R'] ** 2) for cp in D.copies])
Rp2c = np.array([float(D.balls[cp['k']]['Rp'] ** 2) for cp in D.copies]); remc = np.array([float(L1.rem_const(D.balls[cp['k']]) * D.balls[cp['k']]['beta']) for cp in D.copies])
Gt = np.zeros_like(Gm); Gt2 = np.zeros_like(Gm); nb = 8
for t in tsel:
    g, volT, Xt = B.tet_setup(t); gf = [gi.m[0] for gi in g]; chiT = CHI[SP.tet_dofs(D, t)]; Wt = Wf[int(np.where(tsel == t)[0][0])]          # [box] true W_T (float of the exact value), not W_up
    for rep in range(nb):
        lam = rng.dirichlet(np.ones(4), nmc // nb); x = lam @ Xt; w = float(volT.m) / nmc
        Bq = L1.Dstar_pattern([L1.IA(q) for q in B.p2_grads_float(lam, gf)]).m; cc = np.einsum('nil,lk->nik', Bq, chiT)
        if CD.usegam: cc[:, 0, :] += CHI[SP.gdof][None]
        d2 = ((x[:, None, :] - cen_c[None]) ** 2).sum(2)
        K = -cc; K[:, 0, :] += np.ldexp(L1.eval_D(D, CD, L1.IA(x), d2 < Rp2c[None]).m, CD.k2[None, :])
        Phi = (beta[None] * np.maximum(1 - d2 / r2c[None], 0)).sum(1); rho = (remc[None] * (d2 < R2c[None])).sum(1)
        Cx = np.repeat((float(k0) * np.eye(4) - Wt)[None], len(x), 0); Cx[:, 0, 0] += Phi - rho
        contrib = np.einsum('nik,nij,njl->kl', K, np.linalg.inv(Cx), K) * w
        Gt += contrib; Gt2 += (contrib * nb) ** 2 / nb
Bnd = Gm + (1 + tY) * Gr + (1 + 1 / tY) * Gd
ev = np.linalg.eigvalsh(Sc(Bnd) - Sc(Gt)); nrm = np.abs(np.linalg.eigvalsh(Sc(Gt))).max()
sd = np.sqrt(np.maximum(Gt2 - Gt ** 2 * 1.0, 0) / nb) if False else None
out = dict(tets=int(len(tsel)), pieces=int(len(P['t'])), rim_pieces=int(nr), cls=a['cls'], kappa0=a['kappa0'], mu=mu, t=tY,
           rel_diff_same_integrand=r1, lam_max_true=float(nrm), lam_max_bound=float(np.linalg.eigvalsh(Sc(Bnd))[-1]),
           lam_min_bound_minus_true=float(ev[0]), lam_min_rel=float(ev[0] / nrm), lam_max_main_plus_rim_minus_true=float(np.linalg.eigvalsh(Sc(Gm + Gr) - Sc(Gt))[-1]),
           lam_min_main_plus_rim_minus_true=float(np.linalg.eigvalsh(Sc(Gm + Gr) - Sc(Gt))[0]), n_mc_per_tet=nmc, time_s=time.time() - t0)
print('[check_gram] RESULT ' + json.dumps(out), flush=True)
json.dump(out, open('check_gram_%s.json' % a['cls'], 'w'), indent=1)
