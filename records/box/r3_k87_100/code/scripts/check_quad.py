"""[check_quad: diagnostic built on check_gram_box_r3 setup]
[box version of r5 check_gram.py: tet selection for the box octant, true W_T in the Monte Carlo part]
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
B.PRM.update(MU=mu, LR=int(a['lr']), EPSC=float(a['epsc']), RULES=tuple(sorted(set([1, 2, 3, PD_, (2 * dD + 2) // 2, (2 * dD) // 2, (dD + 3) // 2, (dD + 1) // 2]))))   # [check_quad] no extra GM reference rule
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
print('[check_quad] certified kernel on %d tets, %d pieces (%d rim), eps %.1e %.1e  PRM %s' % (len(tsel), len(P['t']), nr, aM.bound(), aR.bound(), {k: B.PRM[k] for k in ('MU', 'RULES') if k in B.PRM}), flush=True)
from scipy.special import roots_jacobi
def gj_rule(n):
    """collapsed Gauss-Jacobi rule on the reference tet, positive weights, exact for total degree <= 2n-1; barycentric points, weights summing to 1"""
    tu, wu = roots_jacobi(n, 2, 0); tv, wv = roots_jacobi(n, 1, 0); tw, ww = roots_jacobi(n, 0, 0)
    u = (tu + 1) / 2; v = (tv + 1) / 2; w_ = (tw + 1) / 2
    U_, V_, W_ = np.meshgrid(u, v, w_, indexing='ij'); WW = np.einsum('i,j,k->ijk', wu, wv, ww)
    x = U_; y = V_ * (1 - U_); z = W_ * (1 - U_) * (1 - V_)
    L = np.stack([1 - x - y - z, x, y, z], -1).reshape(-1, 4); Wt = WW.ravel(); Wt = Wt / Wt.sum()
    return L, Wt
RU = B._GV['RU']
for n in (10, 12, 14):
    L, Wt = gj_rule(n); RU.gm[100 + n] = (L1.IA(L, np.abs(L) * C.U + C.ETA), L1.IA(Wt, np.abs(Wt) * C.U + C.ETA), L, Wt)
sc = np.sqrt(CD.s2_up) * 2.0 ** (-CD.k2); Sc = lambda A: sc[:, None] * ((A + A.T) / 2) * sc[None]
Gref = {}; perpiece = {}
for n in (10, 12, 14):
    key = 100 + n; Gref[n] = np.zeros_like(Gm); perpiece[n] = []
    for t in tsel:
        a0, b0 = P['tptr'][t], P['tptr'][t + 1]; g, volT, Xt = B.tet_setup(t); chiT = CHI[SP.tet_dofs(D, t)]
        idx = np.arange(a0, b0); rst = P['rst'][idx]; act0 = rst == 1; rim = (rst[:, CD.cop_active] == 2).any(1)
        if rim.any():
            Vs = B._phys(D, t, P['lam'][idx[rim]]); br, _, _ = B.rim_branch(D, CD, Vs, rst[rim], np.ones(rim.sum()), np.ones(rim.sum())); act0[rim] = br
        lamT, x, w = B.pieces_points(RU, key, P['lam'][idx], P['lev'][idx], volT, Xt); nq = RU.gm[key][2].shape[0]
        Bq = L1.Dstar_pattern([L1.IA(q) for q in B.p2_grads_float(lamT.m, [gi.m[0] for gi in g])]).m
        cc = np.einsum('nil,lk->nik', Bq, chiT)
        if CD.usegam: cc[:, 0, :] += CHI[SP.gdof][None]
        K = -cc; K[:, 0, :] += np.ldexp(L1.eval_D(D, CD, L1.IA(x.m), np.repeat(act0, nq, 0)).m, CD.k2[None, :])
        M = np.repeat(P['Minv_m'][P['widx'][idx]], nq, 0); u = M[:, :, 0]
        psi = B._psi_points(D, P, idx, x, nq).m; lamc = np.repeat(P['lamc'][idx], nq)
        Mw = M - (lamc * psi)[:, None, None] * np.einsum('ni,nj->nij', u, u)
        Y = np.einsum('nij,njl->nil', Mw, K) * w.m[:, None, None]
        for ip in range(len(idx)):
            sl = slice(ip * nq, (ip + 1) * nq)
            Gp = K[sl].reshape(-1, CD.N).T @ Y[sl].reshape(-1, CD.N); Gref[n] += Gp
            perpiece[n].append(dict(t=int(t), piece=int(idx[ip]), lev=int(P['lev'][idx[ip]]), rim=bool(rim[ip]), haspsi=bool(P['cont'][idx[ip]].any()),
                                    hasD=bool((rst[ip, CD.cop_active] != 0).any()), G=Sc(Gp)))
    print('[check_quad] GJ n=%d (exact to degree %d) done' % (n, 2 * n - 1), flush=True)
mx = np.abs(Sc(Gref[14])).max(); rel = lambda A, Bm: float(np.abs(Sc(A) - Sc(Bm)).max() / mx)
out = dict(cls=a['cls'], pdeg=int(os.environ.get('PDEG', '3')), code=os.environ.get('CODE_DIR'), tets=[int(t) for t in tsel], pieces=int(len(P['t'])), rim_pieces=int(nr),
           eps_main=aM.bound(), eps_rim=aR.bound(), scaled_eps_main=float(aM.bound() * (sc ** 2).max() / mx),
           cert_vs_GJ14=rel(Gm + Gr, Gref[14]), cert_vs_GJ12=rel(Gm + Gr, Gref[12]), cert_vs_GJ10=rel(Gm + Gr, Gref[10]),
           GJ10_vs_GJ14=rel(Gref[10], Gref[14]), GJ12_vs_GJ14=rel(Gref[12], Gref[14]),
           enclosure_ratio_unscaled=float(np.abs((Gm + Gr) - (Gref[14] + Gref[14].T) / 2).max() / (aM.bound() + aR.bound())),
           max_abs_diff_unscaled=float(np.abs((Gm + Gr) - (Gref[14] + Gref[14].T) / 2).max()), max_abs_G_unscaled=float(np.abs(Gref[14]).max()))
# pieces whose integrand is not reproduced by the degree-19 rule
bad = []
for p10, p14 in zip(perpiece[10], perpiece[14]):
    dlt = float(np.abs(p10['G'] - p14['G']).max() / mx)
    if dlt > 1e-13: bad.append(dict({k: v for k, v in p14.items() if k != 'G'}, rel_diff_GJ10_vs_GJ14=dlt))
bad.sort(key=lambda r: -r['rel_diff_GJ10_vs_GJ14'])
out['n_pieces_deg19_not_exact'] = len(bad); out['worst_pieces'] = bad[:12]
out['bad_by_type'] = {k: sum(1 for b_ in bad if (b_['rim'], b_['haspsi'], b_['hasD']) == k_) for k, k_ in (('rim,psi,D', (True, True, True)), ('rim,nopsi,D', (True, False, True)), ('norim,psi,D', (False, True, True)), ('norim,nopsi,D', (False, False, True)), ('noD', (False, False, False)), ('noD,psi', (False, True, False)))}
print('[check_quad] RESULT ' + json.dumps(out), flush=True); json.dump(out, open('check_quad_%s_p%s.json' % (a['cls'], out['pdeg']), 'w'), indent=1)
