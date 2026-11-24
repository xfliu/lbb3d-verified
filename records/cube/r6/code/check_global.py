"""END-TO-END SELF-CHECK (floating point, NOT part of the proof): stratified Monte Carlo estimate of the TRUE Gram matrix of one class over the
   whole octant (every tetrahedron, points uniform in each tet, count proportional to its volume, at least NMIN),
   G_true = 8 int_octant k^T C(x)^-1 k with C(x) = kappa0 I - W_T + (Phi(x) - rho(x)) e0 e0^T (true bumps, true remainder density),
   true representers psi_+^mu, the actual corrector file.  Compares lambda_max(S G_true S) with the certified bound lambda_up and with the
   certified matrices (cert_*_G<cls>.npz).  Independent of the piece structure, the chord bound, the rules and the rim treatment."""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, multiprocessing as mp
from fractions import Fraction as Fr
data, k0s, cls, corr, ntot, nmin, mu, procs, gfile = sys.argv[1:10]
mu = int(mu); import lc_cert as L1; L1.PSI_MU[0] = mu
import lc_cert2 as B, lc_geom as G
k0 = float(Fr(k0s)); D = L1.Data(data); s = tuple(int(x) for x in cls)
CD = L1.ClassData(D, s); SP = B.SpaceP2(D, s); CHI = B.load_corr2(corr, D, SP, CD, s)
Wup, Wf = G.W_exact(D.Xi, D.mi, D.tets, D.QV, D.QM)
X = D.Xi / 2.0 ** D.QV; vol = np.abs(np.linalg.det(X[D.tets[:, 1:]] - X[D.tets[:, :1]])) / 6
cnt = np.maximum(int(nmin), np.rint(vol * float(ntot)).astype(int))
beta = np.array([float(D.balls[cp['k']]['beta']) for cp in D.copies]); cen_c = np.array([[float(v) for v in cp['c']] for cp in D.copies])
r2c = np.array([float(D.balls[cp['k']]['r'] ** 2) for cp in D.copies]); R2c = np.array([float(D.balls[cp['k']]['R'] ** 2) for cp in D.copies])
Rp2c = np.array([float(D.balls[cp['k']]['Rp'] ** 2) for cp in D.copies]); remc = np.array([float(L1.rem_const(D.balls[cp['k']]) * D.balls[cp['k']]['beta']) for cp in D.copies])
sc = np.sqrt(CD.s2_up)
def job(tl):
    rng = np.random.default_rng(int(tl[0]) + 17); Gt = np.zeros((CD.N, CD.N))
    for t in tl:
        Xt = X[D.tets[t]]; g = L1.p1_grads(D, t); gf = [gi.m[0] for gi in g]; chiT = CHI[SP.tet_dofs(D, t)]
        n = int(cnt[t]); lam = rng.dirichlet(np.ones(4), n); x = lam @ Xt; w = vol[t] / n
        Bq = L1.Dstar_pattern([L1.IA(q) for q in B.p2_grads_float(lam, gf)]).m; cc = np.einsum('nil,lk->nik', Bq, chiT)
        if CD.usegam: cc[:, 0, :] += CHI[SP.gdof][None]
        d2 = ((x[:, None, :] - cen_c[None]) ** 2).sum(2)
        K = -cc; act = d2 < Rp2c[None]
        if act.any(): K[:, 0, :] += L1.eval_D(D, CD, L1.IA(x), act).m
        Phi = (beta[None] * np.maximum(1 - d2 / r2c[None], 0)).sum(1); rho = (remc[None] * (d2 < R2c[None])).sum(1)
        Wt = np.ldexp(Wup[t].astype(np.float64), -B.QW); Cx = np.repeat((k0 * np.eye(4) - Wt)[None], n, 0); Cx[:, 0, 0] += Phi - rho
        Y = np.linalg.solve(Cx, K)
        Ks = K * sc[None, None, :]; Ys = Y * sc[None, None, :]
        Gt += np.einsum('nik,nil->kl', Ks, Ys) * w
    return Gt
if __name__ == '__main__':
    t0 = time.time(); order = np.argsort(-cnt); chunks = [order[i::int(procs) * 6] for i in range(int(procs) * 6)]
    with mp.get_context('fork').Pool(int(procs)) as pool: R = pool.map(job, chunks)
    Gt = 8 * sum(R); Gt = (Gt + Gt.T) / 2; lt = float(np.linalg.eigvalsh(Gt)[-1])
    z = np.load(gfile); k2 = np.rint(0.5 * np.log2(CD.s2_up)).astype(np.int64); r = sc * 2.0 ** (-k2)
    Sc = lambda A: r[:, None] * ((A + A.T) / 2) * r[None]
    Gmr = Sc(z['Gm'] + z['Gr'])
    out = dict(cls=cls, kappa0=k0s, mu=mu, points=int(cnt.sum()), lam_true_MC=lt, lam_cert_main_plus_rim=float(np.linalg.eigvalsh(Gmr)[-1]),
               lam_min_certMR_minus_true=float(np.linalg.eigvalsh(Gmr - Gt)[0]), lam_max_certMR_minus_true=float(np.linalg.eigvalsh(Gmr - Gt)[-1]),
               rel_frob_diff=float(np.linalg.norm(Gmr - Gt) / np.linalg.norm(Gt)), time_s=time.time() - t0)
    print('[check_global] RESULT ' + json.dumps(out), flush=True); json.dump(out, open('check_global_%s.json' % cls, 'w'), indent=1)
