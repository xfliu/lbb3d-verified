"""lc_mc.py -- [L-prism generalisation] FLOAT plausibility check (not part of the proof): Monte Carlo estimate of the true Gram matrix
   G_ab = sqrt(w_a w_b) |G| int_F k_a^T C'(x)^-1 k_b,   C'(x) = kappa0 I - W_T + (Phi(x) - rho_up(x)) e0 e0^T  (true pointwise weight),
   k = Pi D - D* chi - gamma e0 with the corrector of a certifier run.  Stratified: n points per tetrahedron, uniform (Dirichlet(1,1,1,1)).
   Independent of the certifier's pieces, chord bounds, rims and interval arithmetic; it shares only Data, ClassData (class projection) and the
   P2 corrector space.  lambda_MC should lie below the certified lambda_up (G_true <= G_up)."""
import sys, os, time, json, math, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from fractions import Fraction as Fr
import lc_cert as L1, lc_cert2 as L2, lc_geom as G

def phi_rho_float(D, x):
    Phi = np.zeros(len(x)); rho = np.zeros(len(x))
    for cp in D.copies:
        b = D.balls[cp['k']]; c = np.array([float(v) for v in cp['c']]); d2 = ((x - c) ** 2).sum(1)
        Phi += float(b['beta']) * np.maximum(1 - d2 / float(b['r']) ** 2, 0.0)
        rho += np.where(d2 < float(b['R']) ** 2, float(b['beta'] * L1.rem_const(b)), 0.0)
    return Phi, rho

def dh_float(D, CD, x, mu):
    out = np.zeros((len(x), CD.N))
    for ci in CD.cop_active:
        cols, Cm, Rp2, cen = CD.cop_cols[ci]; z = x - np.array([float(v) for v in cen]); r2 = (z ** 2).sum(1); ins = r2 < Rp2
        if not ins.any(): continue
        zi = z[ins]; mon = np.stack([zi[:, 0] ** a[0] * zi[:, 1] ** a[1] * zi[:, 2] ** a[2] for a in D.hmono], 1)
        out[np.ix_(np.where(ins)[0], cols)] += (mon @ Cm) * ((1 - r2[ins] / Rp2) ** mu)[:, None]
    return out

_W = {}
def work(tidx):
    D, CD, SP, CHI, Wf, k0, npt, seed, mu, DC, cref = (_W[k] for k in ('D', 'CD', 'SP', 'CHI', 'Wf', 'k0', 'npt', 'seed', 'mu', 'DC', 'cref'))
    N = CD.N; Gacc = np.zeros((N, N)); rng = np.random.default_rng(seed + int(tidx[0])); nneg = 0
    gam = CHI[SP.gdof] if CD.usegam else None
    for t in tidx:
        g, volT, Xt = L2.tet_setup(t, DC); gf = [gi.m[0] for gi in g]; vol = float(volT.m); tw = t // 8 if cref else t
        lam = rng.dirichlet(np.ones(4), npt); x = lam @ Xt
        Bq = L1.Dstar_pattern([L1.IA(q) for q in L2.p2_grads_float(lam, gf)]).m           # (n,4,40)
        c = np.einsum('nij,jk->nik', Bq, CHI[SP.tet_dofs(DC, t)])
        if gam is not None: c[:, 0, :] += gam[None]
        K = -c; K[:, 0, :] += dh_float(D, CD, x, mu)
        Phi, rho = phi_rho_float(D, x)
        Cm = np.repeat((k0 * np.eye(4) - Wf[tw])[None], npt, 0); Cm[:, 0, 0] += Phi - rho
        ev = np.linalg.eigvalsh(Cm)[:, 0]; nneg += int((ev <= 0).sum())
        Y = np.linalg.solve(Cm, K)                                                          # C'^-1 k
        w = vol / npt
        Gacc += w * np.einsum('nik,nil->kl', K, Y)
    return Gacc, nneg

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--data', required=True); ap.add_argument('--corr', required=True); ap.add_argument('--cls', required=True)
    ap.add_argument('--kappa0', required=True); ap.add_argument('--diag', type=int, default=1); ap.add_argument('--npt', type=int, default=64)
    ap.add_argument('--procs', type=int, default=8); ap.add_argument('--mu', type=int, default=2); ap.add_argument('--seed', type=int, default=11)
    ap.add_argument('--out', default='mc.json'); ap.add_argument('--cref', type=int, default=0)
    a = ap.parse_args(); t0 = time.time(); L1.DIAG[0] = a.diag; L1.PSI_MU[0] = a.mu
    if a.cls[:1] in ('Q', 'S'): L1.FGROUP[0] = 'Q' if a.cls[0] == 'Q' else 'S3'          # [Fichera generalisation] mode of the class
    D = L1.Data(a.data); s = D.parse_class(a.cls); CD = L1.ClassData(D, s); DC = L2.RefinedMesh(D) if a.cref else D; SP = L2.SpaceP2(DC, s)
    z = np.load(a.corr); CHI = np.ldexp(z['chi_int'].astype(np.float64), -int(z['q']))
    assert tuple(int(v) for v in z['cls']) == tuple(s) and CHI.shape == (SP.ndof, CD.N)
    _, Wf = G.W_exact(D.Xi, D.mi, D.tets, D.QV, D.QM)
    L2._GV.update(D=D)
    _W.update(D=D, CD=CD, SP=SP, CHI=CHI, Wf=Wf, k0=float(Fr(a.kappa0)), npt=a.npt, seed=a.seed, mu=a.mu, DC=DC, cref=a.cref)
    import multiprocessing as mp
    chunks = np.array_split(np.arange(len(DC.tets)), a.procs * 8)
    with mp.get_context('fork').Pool(a.procs) as pool: R = pool.map(work, chunks)
    Gm = sum(r[0] for r in R); nneg = sum(r[1] for r in R)
    sq = np.sqrt(CD.s2_up); Gs = D.nG * sq[:, None] * ((Gm + Gm.T) / 2) * sq[None, :]
    ev, V = np.linalg.eigh(Gs); lam = float(ev[-1])
    # standard error of the Rayleigh quotient of the top eigenvector across independent halves (split by chunk parity)
    G1 = sum(r[0] for i, r in enumerate(R) if i % 2 == 0); G2 = Gm - G1; v = V[:, -1]
    q1 = float(2 * D.nG * (sq * v) @ G1 @ (sq * v)); q2 = float(2 * D.nG * (sq * v) @ G2 @ (sq * v))
    res = dict(kind='FLOAT Monte Carlo estimate (not a bound)', cls=a.cls, kappa0=a.kappa0, diag=a.diag, N=CD.N, points=int(a.npt * len(DC.tets)), cref=a.cref,
               lambda_mc=lam, half_sample_quotients=[q1, q2], nonpositive_weight_points=nneg, corrector=a.corr,
               corrector_sha256=__import__('hashlib').sha256(open(a.corr, 'rb').read()).hexdigest(), wall_s=time.time() - t0)
    print(json.dumps(res)); json.dump(res, open(a.out, 'w'), indent=1)

if __name__ == '__main__':
    main()
