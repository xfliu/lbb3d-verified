"""INDEPENDENT END-TO-END CHECK (floating point, NOT part of the proof) of the box certificate, one class.
Re-implements from the data file alone (np.load; no certifier code on the estimation path):
  W(m) per tetrahedron (manuscript eq. (W), float), the true bump sum Phi(x), the true remainder density rho(x) = sum beta c_k 1_{|x-c|<R},
  the class-projected computational representers  Dhat_a(x) = (1/8) sum_S chi_s(S) det(S) psi(|Sx-a|)^mu P_j(Sx-a)   (sum over the 8 reflections),
  the scale s_a^2 = mult beta R^3 J_d R^{2d} / (4 pi nu_j R'^{4d+6} I_d^2), the P2 Lagrange basis, D*chi = (div phi, curl phi + grad q), gamma e0,
and estimates  G_true = 8 S [ int_octant k^T C(x)^-1 k ] S,  C(x) = kappa0 I - W_T + (Phi(x) - rho(x)) e0 e0^T,  k = Dhat e0 - D*chi - gamma e0,
by stratified Monte Carlo (points uniform in every tetrahedron, number proportional to the volume, >= NMIN), in NB independent batches.
The certifier modules are imported ONLY for (i) a pointwise cross-check of Dhat and D*chi on sample points and (ii) the functional list / scales,
and the certified matrices (cert *_G<cls>.npz) are read for the comparison.
argv: data kappa0 cls corr ntot nmin mu procs gfile t_young nb certcode"""
import sys, os, json, time, math, itertools
import numpy as np, multiprocessing as mp
from fractions import Fraction as Fr
data, k0s, cls, corr, ntot, nmin, mu, procs, gfile, tY, nb, certcode = sys.argv[1:13]
ntot = float(ntot); nmin = int(nmin); mu = int(mu); procs = int(procs); tY = float(tY); nb = int(nb)
k0 = float(Fr(k0s)); s = tuple(int(c) for c in cls)
d = np.load(data, allow_pickle=True)
QV = int(d['vert_q']); X = d['vert_int'].astype(np.float64) / 2.0 ** QV; TT = d['tets'].astype(np.int64); M = d['m_int'].astype(np.float64) / 2.0 ** int(d['m_q'])
hi = d['octant_hi_num'].astype(np.float64) / float(d['octant_hi_den'])
cd_, Rd, rd, bd = (int(d[k]) for k in ('ball_centre_den', 'ball_R_den', 'ball_r_den', 'ball_beta_den'))
balls = []
for k in range(len(d['ball_R_num'])):
    a = [Fr(int(x), cd_) for x in d['ball_centre_num'][k]]; R = Fr(int(d['ball_R_num'][k]), Rd); r = Fr(int(d['ball_r_num'][k]), rd)
    balls.append(dict(a=a, R=R, r=r, Rp=Fr(63, 64) * R, beta=Fr(int(d['ball_beta_num'][k]), bd), p=int(d['ball_p'][k])))
mono = d['harm_monomials'].astype(np.int64); hcoef = np.rint(d['harm_coef_int']).astype(np.float64); hdeg = d['harm_degree'].astype(np.int64); hpar = d['harm_parity'].astype(np.int64)
hnu = [Fr(int(a_), int(b_)) for a_, b_ in zip(d['harm_nu_num'], d['harm_nu_den'])]
# ---- functionals of class s (ball k, harmonic j): degree <= p_k; on a symmetry plane a_i = 0 only x_i-parity 1 - s_i
funcs = [(k, j) for k, b in enumerate(balls) for j in range(len(hdeg)) if hdeg[j] <= b['p'] and all(hpar[j, i] == 1 - s[i] for i in range(3) if b['a'][i] == 0)]
N = len(funcs)
# ---- scale s_a (derivation: Y = P_j((x-a)/R)/sqrt(4 pi nu_j R^3 J_d) orthonormal for int phi_k; D = psi^mu Y / int psi^mu Y^2; mult = number of reflected copies)
s2 = np.zeros(N)
for ia, (k, j) in enumerate(funcs):
    b = balls[k]; dd = int(hdeg[j]); th = b['r'] / b['R']
    Jd = 2 * th ** (2 * dd + 3) / ((2 * dd + 3) * (2 * dd + 5))
    Id = sum((Fr(math.comb(mu, q) * (-1) ** q, 2 * dd + 3 + 2 * q) for q in range(mu + 1)), Fr(0))
    mult = 2 ** sum(1 for x in b['a'] if x != 0)
    s2[ia] = float(mult * b['beta'] * b['R'] ** 3 * Jd * b['R'] ** (2 * dd) / (hnu[j] * b['Rp'] ** (4 * dd + 6) * Id * Id)) / (4 * math.pi)
sc = np.sqrt(s2)
# numerical sanity of J_d, I_d by 1D quadrature (Gauss-Legendre 200 points)
gx, gw = np.polynomial.legendre.leggauss(200); tq = 0.5 * (gx + 1); wq = 0.5 * gw
jd_chk = max(abs(float(sum(wq * (1 - tq ** 2) * tq ** (2 * dd + 2))) * float(th) ** (2 * dd + 3) - float(2 * th ** (2 * dd + 3) / ((2 * dd + 3) * (2 * dd + 5)))) for dd in range(5))
id_chk = max(abs(float(sum(wq * (1 - tq ** 2) ** mu * tq ** (2 * dd + 2))) - float(sum((Fr(math.comb(mu, q) * (-1) ** q, 2 * dd + 3 + 2 * q) for q in range(mu + 1)), Fr(0)))) for dd in range(5))
# ---- per-ball harmonic columns
cols_k = {k: [ia for ia, (kk, j) in enumerate(funcs) if kk == k] for k in range(len(balls))}
af = np.array([[float(x) for x in b['a']] for b in balls]); Rpf2 = np.array([float(b['Rp'] ** 2) for b in balls])
Sall = list(itertools.product((1, -1), repeat=3))
def chi_s(S): return math.prod(S[i] for i in range(3) if s[i] == 1)
def Dhat(x):
    """(n,3) -> (n,N): (1/8) sum_S chi_s(S) det S psi(|Sx - a|)^mu P_j(Sx - a)"""
    out = np.zeros((len(x), N))
    for S in Sall:
        fac = chi_s(S) * S[0] * S[1] * S[2] / 8.0; xs = x * np.array(S, dtype=np.float64)[None]
        for k in range(len(balls)):
            if not cols_k[k]: continue
            z = xs - af[k][None]; r2 = (z * z).sum(1); sel = r2 < Rpf2[k]
            if not sel.any(): continue
            zz = z[sel]; ps = (1 - r2[sel] / Rpf2[k]) ** mu
            mon = np.prod(zz[:, None, :] ** mono[None, :, :], axis=2)            # (n, nm)
            js = [funcs[ia][1] for ia in cols_k[k]]
            out[np.ix_(np.where(sel)[0], cols_k[k])] += fac * ps[:, None] * (mon @ hcoef[js].T)
    return out
# ---- true Phi, rho (all distinct reflected copies)
cop = []
for b in balls:
    seen = set()
    for S in Sall:
        c = tuple(S[i] * b['a'][i] for i in range(3))
        if c not in seen: seen.add(c); cop.append((np.array([float(v) for v in c]), float(b['beta']), float(b['r'] ** 2), float(b['R'] ** 2), float(b['beta'] * 2 * (b['r'] / b['R']) ** (2 * b['p'] + 5) / (2 * b['p'] + 7))))
def phi_rho(x):
    Phi = np.zeros(len(x)); rho = np.zeros(len(x))
    for c, bt, r2, R2, rc in cop:
        d2 = ((x - c[None]) ** 2).sum(1); Phi += bt * np.maximum(1 - d2 / r2, 0); rho += rc * (d2 < R2)
    return Phi, rho
# ---- W per tet
def W_tet(t):
    V = X[TT[t]]; Mv = M[TT[t]]; E = V[1:] - V[0]; dM = Mv[1:] - Mv[0]
    Dm = np.linalg.solve(E, dM).T                     # dM = E Dm^T
    dv = np.trace(Dm); cu = np.array([Dm[2, 1] - Dm[1, 2], Dm[0, 2] - Dm[2, 0], Dm[1, 0] - Dm[0, 1]])
    W = np.zeros((4, 4)); W[0, 0] = 1 - dv / 2; W[0, 1:] = W[1:, 0] = -cu / 2; W[1:, 1:] = (-1 + dv / 2) * np.eye(3) - (Dm + Dm.T) / 2
    return W
# ---- P2 space numbering (vertices, then sorted unique edges); dof = 4 node + comp (phi1, phi2, phi3, q); gamma = last dof
nv = len(X); E_ = set()
for t in TT:
    for i, j in itertools.combinations(sorted(int(v) for v in t), 2): E_.add((i, j))
edges = sorted(E_); eid = {e: nv + k for k, e in enumerate(edges)}; ndof = 4 * (nv + len(edges)) + 1
EDG = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
z = np.load(corr); assert tuple(int(c) for c in z['cls']) == s and int(z['ndof']) == ndof and int(z['N']) == N, 'corrector file / space mismatch'
CHI = np.ldexp(z['chi_int'].astype(np.float64), -int(z['q']))
usegam = s == (1, 1, 1)
def tet_dofs(t):
    v = [int(x) for x in TT[t]]; nodes = v + [eid[tuple(sorted((v[i], v[j])))] for i, j in EDG]
    return np.array([4 * nd + c for nd in nodes for c in range(4)])
def p2_grad(lam, gl):
    """lam (n,4), gl (4,3) -> (n,10,3)"""
    g = [(4 * lam[:, i:i + 1] - 1) * gl[i][None] for i in range(4)] + [4 * (lam[:, i:i + 1] * gl[j][None] + lam[:, j:j + 1] * gl[i][None]) for i, j in EDG]
    return np.stack(g, 1)
def dstar(gb, cT):
    """gb (n,10,3), cT (10,4,N) -> (n,4,N) = (div phi, curl phi + grad q)"""
    ph = cT[:, :3, :]; q = cT[:, 3, :]
    div = np.einsum('nbi,bik->nk', gb, ph)
    curl = np.stack([np.einsum('nb,bk->nk', gb[:, :, 1], ph[:, 2]) - np.einsum('nb,bk->nk', gb[:, :, 2], ph[:, 1]),
                     np.einsum('nb,bk->nk', gb[:, :, 2], ph[:, 0]) - np.einsum('nb,bk->nk', gb[:, :, 0], ph[:, 2]),
                     np.einsum('nb,bk->nk', gb[:, :, 0], ph[:, 1]) - np.einsum('nb,bk->nk', gb[:, :, 1], ph[:, 0])], 1)
    grq = np.einsum('nbi,bk->nik', gb, q)
    out = np.empty((gb.shape[0], 4, cT.shape[2])); out[:, 0] = div; out[:, 1:] = curl + grq
    return out
def grads_bary(t):
    E = X[TT[t]][1:] - X[TT[t]][0]; Ei = np.linalg.inv(E); g = Ei.T            # rows: grad lambda_1..3 (columns of E^-1)
    return np.vstack([-g.sum(0), g])
vol = np.abs(np.linalg.det(X[TT[:, 1:]] - X[TT[:, :1]])) / 6; volo = float(np.prod(hi))
cnt = np.maximum(nmin, np.rint(vol / volo * ntot).astype(np.int64)); cnt = (cnt + nb - 1) // nb * nb
def K_at(t, lam):
    x = lam @ X[TT[t]]; gb = p2_grad(lam, grads_bary(t)); cT = CHI[tet_dofs(t)].reshape(10, 4, N)
    c = dstar(gb, cT)
    if usegam: c[:, 0, :] += CHI[ndof - 1][None]
    K = -c; K[:, 0, :] += Dhat(x)
    return x, K
def job(tl):
    rng = np.random.default_rng(int(tl[0]) * 7919 + 11); G = np.zeros((nb, N, N)); npts = 0
    for t in tl:
        Wt = W_tet(t); n = int(cnt[t]); lam = rng.dirichlet(np.ones(4), n); x, K = K_at(t, lam)
        Phi, rho = phi_rho(x); Cx = np.repeat((k0 * np.eye(4) - Wt)[None], n, 0); Cx[:, 0, 0] += Phi - rho
        Y = np.linalg.solve(Cx, K); w = vol[t] / n; npts += n
        for bi in range(nb):
            sl = slice(bi * n // nb, (bi + 1) * n // nb)
            G[bi] += w * (K[sl].reshape(-1, N).T @ Y[sl].reshape(-1, N))
    return G, npts
if __name__ == '__main__':
    t0 = time.time(); out = dict(cls=cls, kappa0=k0s, mu=mu, N=N, ndof=ndof, Jd_quad_err=jd_chk, Id_quad_err=id_chk)
    # ---- cross-checks against the certifier's own functions (pointwise) -- not used for the estimate
    sys.path.insert(0, certcode); import lc_cert as L1; L1.PSI_MU[0] = mu; import lc_cert2 as Bc
    Dd = L1.Data(data); CD = L1.ClassData(Dd, s); SP = Bc.SpaceP2(Dd, s)
    out['funcs_equal_certifier'] = (CD.funcs == funcs); out['ndof_equal'] = (SP.ndof == ndof); out['fixed_dofs_of_corrector_zero'] = bool(not np.any(CHI[SP.fixed]))
    out['scale_rel_diff_vs_certifier'] = float(np.abs(CD.s2_up / (1 + 1e-12) / s2 - 1).max())
    rng = np.random.default_rng(1); tt = rng.choice(len(TT), 60, replace=False); eD = eK = 0.0; nD = 0
    for t in tt:
        lam = rng.dirichlet(np.ones(4), 50); x, K = K_at(t, lam)
        cps = np.array([[float(v) for v in cp['c']] for cp in Dd.copies]); Rp2c = np.array([float(Dd.balls[cp['k']]['Rp'] ** 2) for cp in Dd.copies])
        act = ((x[:, None, :] - cps[None]) ** 2).sum(2) < Rp2c[None]
        Dc = L1.eval_D(Dd, CD, L1.IA(x), act).m; Di = Dhat(x); nD += int((np.abs(Di) > 0).sum())
        eD = max(eD, float(np.abs(Dc - Di).max() / max(np.abs(Di).max(), 1e-300)))
        g = L1.p1_grads(Dd, int(t)); Bq = L1.Dstar_pattern([L1.IA(q) for q in Bc.p2_grads_float(lam, [gi.m[0] for gi in g])]).m
        cc = np.einsum('nil,lk->nik', Bq, CHI[SP.tet_dofs(Dd, int(t))])
        if usegam: cc[:, 0, :] += CHI[SP.gdof][None]
        Kc = -cc; Kc[:, 0, :] += Dc; eK = max(eK, float(np.abs(Kc - K).max() / max(np.abs(K).max(), 1e-300)))
    Wu, Wf = Bc.G.W_exact(Dd.Xi, Dd.mi, Dd.tets[tt], Dd.QV, Dd.QM); eW = max(float(np.abs(Wf[i] - W_tet(int(t))).max()) for i, t in enumerate(tt))
    out.update(xcheck_Dhat_rel=eD, xcheck_Dhat_nonzero_entries=nD, xcheck_K_rel=eK, xcheck_W_abs=eW)
    print('[indep_mc] cross-checks ' + json.dumps(out), flush=True)
    del Dd, CD, SP
    order = np.argsort(-cnt); chunks = [order[i::procs * 8] for i in range(procs * 8)]
    with mp.get_context('fork').Pool(procs) as pool: R = pool.map(job, chunks)
    Gb = 8 * sum(r[0] for r in R); npts = int(sum(r[1] for r in R))
    S_ = lambda A: sc[:, None] * ((A + A.T) / 2) * sc[None]
    Gt = S_(Gb.sum(0)); ev, V = np.linalg.eigh(Gt); lt = float(ev[-1]); v = V[:, -1]
    vb = np.array([float(v @ S_(nb * Gb[i]) @ v) for i in range(nb)]); lb = np.array([float(np.linalg.eigvalsh(S_(nb * Gb[i]))[-1]) for i in range(nb)])
    zc = np.load(gfile); k2 = np.rint(0.5 * np.log2(s2 * (1 + 1e-12))).astype(np.int64); rr = sc * 2.0 ** (-k2)
    Sc = lambda A: rr[:, None] * ((A + A.T) / 2) * rr[None]
    GMR = Sc(zc['Gm'] + zc['Gr']); Bnd = Sc(zc['Gm'] + (1 + tY) * zc['Gr'] + (1 + 1 / tY) * zc['Gd'])
    dg = np.diag(Gt); dgc = np.diag(GMR); top = np.argsort(-dg)[:10]
    iu = np.triu_indices(N); big = np.abs(GMR[iu]) > 1e-3 * np.abs(GMR).max(); rel = np.abs(Gt[iu] - GMR[iu])[big] / np.abs(GMR[iu])[big]
    out.update(points=npts, batches=nb, lam_true_MC=lt, lam_true_MC_se=float(vb.std(ddof=1) / math.sqrt(nb)), lam_true_batches=lb.tolist(),
               lam_cert_main_plus_rim=float(np.linalg.eigvalsh(GMR)[-1]), lam_cert_bound_matrix=float(np.linalg.eigvalsh(Bnd)[-1]),
               lam_min_bound_minus_true=float(np.linalg.eigvalsh(Bnd - Gt)[0]), lam_min_certMR_minus_true=float(np.linalg.eigvalsh(GMR - Gt)[0]),
               lam_max_certMR_minus_true=float(np.linalg.eigvalsh(GMR - Gt)[-1]), rel_frob_diff_MR=float(np.linalg.norm(GMR - Gt) / np.linalg.norm(Gt)),
               top10_diag=[[int(i), float(dg[i]), float(dgc[i])] for i in top], entries_compared=int(big.sum()), entry_rel_diff_median=float(np.median(rel)), entry_rel_diff_max=float(rel.max()),
               rayleigh_cert_MR_at_true_top=float(v @ GMR @ v), time_s=time.time() - t0)
    print('[indep_mc] RESULT ' + json.dumps(out), flush=True); json.dump(out, open('indep_mc_%s.json' % cls, 'w'), indent=1)
    np.savez_compressed('indep_mc_G%s.npz' % cls, Gb=Gb, sc=sc)
