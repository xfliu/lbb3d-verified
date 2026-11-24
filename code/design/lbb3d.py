#!/usr/bin/env python
"""lbb3d.py -- FLOATING-POINT PROTOTYPE of the 3D multiplier certificate for the inf-sup constant of the cube.
Implements sections 1-7 of lbb3d_spec.md.  NOTHING computed here is certified: all numbers are floating point
(only mesh vertices, multiplier nodal values, centres and radii are exact dyadic rationals).

Usage:   python lbb3d.py selftest            basis / representer / identity tests
         python lbb3d.py sdp   cfg.json      multiplier only (prints layer constants)
         python lbb3d.py run   cfg.json      full pipeline, appends rows to the CSV named in cfg

SPECIFICATION v2 (matrix weight C, ball forms; second half of this file, sections V2-1 ... V2-8), also floating point only:
         python lbb3d.py v2selftest [out.json] [json overrides]   identities, symmetry reduction, refusal test
         python lbb3d.py v2design cfgs.json out.csv nproc         mesh + joint SDP (m, beta) only
         python lbb3d.py v2run cfgs.json                          full pipeline (symmetry classes), appends rows to the CSV named in each cfg
"""
import os, sys, json, time, math, itertools, hashlib, csv
from fractions import Fraction
import numpy as np
import scipy.sparse as sp
import scipy.linalg as sla
from scipy.special import beta as betafn, roots_jacobi

T0 = time.time()
def log(*a):
    print('[%8.1fs]' % (time.time() - T0), *a, flush=True)
def peak_gb():
    try:
        for l in open('/proc/self/status'):
            if l.startswith('VmHWM'): return int(l.split()[1]) / 1e6
    except Exception: pass
    return float('nan')

# =====================================================================================================
# 1. admissible polynomial pairs  F=(h,g):  grad h = curl g, div g = 0   (exact rational construction)
# =====================================================================================================
def dfact(n):
    r = 1
    while n > 1: r *= n; n -= 2
    return r
def monos(k): return [(a, b, k - a - b) for a in range(k, -1, -1) for b in range(k - a, -1, -1)]
def sph_mom(e):          # int over the unit sphere of x^a y^b z^c  divided by 4 pi (exact)
    if any(x % 2 for x in e): return Fraction(0)
    a, b, c = e
    return Fraction(dfact(a - 1) * dfact(b - 1) * dfact(c - 1), dfact(a + b + c + 1))
def eps3(i, j, k): return ((i - j) * (j - k) * (k - i)) // 2

def nullspace_frac(rows, n):
    """rows: list of dict col->Fraction.  Returns list of null vectors (lists of Fraction, primitive integer)."""
    M = [[r.get(c, Fraction(0)) for c in range(n)] for r in rows]
    piv = []; r = 0
    for c in range(n):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]
        pv = M[r][c]; M[r] = [x / pv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]; M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        piv.append(c); r += 1
        if r == len(M): break
    free = [c for c in range(n) if c not in piv]
    out = []
    for f in free:
        v = [Fraction(0)] * n; v[f] = Fraction(1)
        for i, c in enumerate(piv): v[c] = -M[i][f]
        out.append(v)
    return out
def primitive(v):
    den = 1
    for x in v: den = den * x.denominator // math.gcd(den, x.denominator)
    w = [int(x * den) for x in v]
    g = 0
    for x in w: g = math.gcd(g, abs(x))
    return [Fraction(x // g) for x in w] if g else v

def admissible_degree(k):
    """Basis of homogeneous admissible pairs of degree k, split by parity class sigma in {0,1}^3
    (U_S P = chi_sigma(S) P for the three coordinate reflections), orthogonal on spheres.  Exact rationals.
    Returns list of (sigma, {(comp, mono): Fraction}, nu) with nu = <P,P>_{S^2}/(4 pi)."""
    res = []
    for sig in itertools.product((0, 1), repeat=3):
        unk = []
        for comp in range(4):
            for e in monos(k):
                if all((e[i] % 2) == ((1 - sig[i]) if comp == 0 else (sig[i] + (1 if comp - 1 == i else 0)) % 2) for i in range(3)):
                    unk.append((comp, e))
        if not unk: continue
        eqs = {}
        def add(eq, e, col, val):
            eqs.setdefault((eq, e), {}); eqs[(eq, e)][col] = eqs[(eq, e)].get(col, Fraction(0)) + val
        for col, (comp, e) in enumerate(unk):
            for d in range(3):
                if e[d] == 0: continue
                e2 = tuple(e[i] - (1 if i == d else 0) for i in range(3))
                if comp == 0: add(d, e2, col, Fraction(e[d]))                     # (grad h)_d
                else:
                    J = comp - 1
                    if d == J: add(3, e2, col, Fraction(e[d]))                    # div g
                    else:
                        i = 3 - d - J                                             # -(curl g)_i = -eps_{i d J} d_d g_J
                        add(i, e2, col, Fraction(-eps3(i, d, J) * e[d]))
        ns = nullspace_frac(list(eqs.values()), len(unk))
        def ip(u, v):
            s = Fraction(0)
            for a, (ca, ea) in enumerate(unk):
                if u[a] == 0: continue
                for b, (cb, eb) in enumerate(unk):
                    if cb == ca and v[b] != 0:
                        s += u[a] * v[b] * sph_mom(tuple(x + y for x, y in zip(ea, eb)))
            return s
        orth = []
        for v in ns:
            for (u, nu) in orth:
                f = ip(v, u) / nu
                v = [x - f * y for x, y in zip(v, u)]
            v = primitive(v); orth.append((v, ip(v, v)))
        for v, nu in orth:
            res.append((sig, {unk[a]: v[a] for a in range(len(unk)) if v[a] != 0}, nu))
    assert len(res) == 4 * (k + 1), (k, len(res))
    return res

class Basis:
    """All admissible pairs up to degree p.  C[j, comp, mono] float coefficients of the sphere-normalised element
    Phat_j (int_{S^2} |Phat_j|^2 = 1); Cint/nu are the exact integer coefficients and norms (Phat = P/sqrt(4 pi nu))."""
    def __init__(self, p):
        self.p = p
        self.ML = [e for k in range(p + 1) for e in monos(k)]
        idx = {e: i for i, e in enumerate(self.ML)}
        self.MLa = np.array(self.ML)
        C = []; Ci = []; deg = []; sig = []; nu = []
        for k in range(p + 1):
            for (s, co, n) in admissible_degree(k):
                row = np.zeros((4, len(self.ML)))
                for (comp, e), v in co.items(): row[comp, idx[e]] = float(v)
                Ci.append(row.copy()); C.append(row / math.sqrt(4 * math.pi * float(n)))
                deg.append(k); sig.append(s); nu.append(n)
        self.C = np.array(C); self.Cint = np.array(Ci); self.deg = np.array(deg); self.sig = np.array(sig); self.nu = nu
        self.nb = len(deg); assert self.nb == 2 * (p + 1) * (p + 2)
        self.Cflat = self.C.reshape(self.nb * 4, -1)
        Mh = np.array([[4 * math.pi * float(sph_mom(tuple(x + y for x, y in zip(e1, e2)))) if sum(e1) == sum(e2) else 0.0 for e2 in self.ML] for e1 in self.ML])
        self.H = self.C[:, 0, :] @ Mh @ self.C[:, 0, :].T            # H[j,j'] = int_{S^2} h_j h_j'  (zero between different degrees)
    def mono(self, y):
        pw = [np.ones((y.shape[0], self.p + 1)) for _ in range(3)]
        for d in range(3):
            for k in range(1, self.p + 1): pw[d][:, k] = pw[d][:, k - 1] * y[:, d]
        return pw[0][:, self.MLa[:, 0]] * pw[1][:, self.MLa[:, 1]] * pw[2][:, self.MLa[:, 2]]
    def ev(self, y, keep=None):
        """values (npts, nb(or len(keep)), 4)"""
        m = self.mono(y)
        if keep is None: return (m @ self.Cflat.T).reshape(y.shape[0], self.nb, 4)
        Ck = self.C[keep].reshape(len(keep) * 4, -1)
        return (m @ Ck.T).reshape(y.shape[0], len(keep), 4)

# =====================================================================================================
# 2. quadrature
# =====================================================================================================
def gauss01(q):
    x, w = np.polynomial.legendre.leggauss(q); return (x + 1) / 2, w / 2
def tet_quad(n):
    """Stroud conical product rule on the unit tetrahedron, exact for total degree 2n-1.  Returns bary (nq,4), w (sum 1/6)."""
    xu, wu = roots_jacobi(n, 2, 0); xv, wv = roots_jacobi(n, 1, 0); xw, ww = roots_jacobi(n, 0, 0)
    u = (1 + xu) / 2; v = (1 + xv) / 2; w = (1 + xw) / 2; wu = wu / 8; wv = wv / 4; ww = ww / 2
    U, V, Wg = np.meshgrid(u, v, w, indexing='ij'); WW = wu[:, None, None] * wv[None, :, None] * ww[None, None, :]
    x = U; y = V * (1 - U); z = Wg * (1 - U) * (1 - V)
    b = np.stack([1 - x - y - z, x, y, z], -1).reshape(-1, 4)
    return b, WW.ravel()

# =====================================================================================================
# 3. conical mesh of the octant [0,1]^3 (cube vertex v=(1,1,1), cube centre = origin), dyadic vertices
# =====================================================================================================
def conical_mesh(nsec, rings, layers):
    """Three far faces x_f=0, each a fan with nsec sectors around the trace (1,1) of the cube edge and len(rings) rings,
    coned to v with radial layers (first layer: tets with apex v, others: prisms split in 3 tets by an S3-invariant key).
    rings, layers: increasing Fractions ending with 1.  Returns Xi (int coords), qv (X = Xi / 2^qv), tets."""
    F = Fraction; half = nsec // 2; assert nsec % 2 == 0 and rings[-1] == 1 and layers[-1] == 1
    ends = [(F(half - j, half), F(0)) if j <= half else (F(0), F(j - half, half)) for j in range(nsec + 1)]
    bid = {}; bkey = []; bco = []
    def bpoint(f, i, j):
        if i == 0: uw = (F(1), F(1)); key = (0, 0)
        else:
            e = ends[j]; r = rings[i - 1]; uw = (1 + r * (e[0] - 1), 1 + r * (e[1] - 1)); key = (i, min(j, nsec - j))
        y = [None] * 3; y[f] = F(0); y[(f + 1) % 3] = uw[0]; y[(f + 2) % 3] = uw[1]; y = tuple(y)
        if y not in bid: bid[y] = len(bco); bco.append(y); bkey.append(key)
        else: assert bkey[bid[y]] == key
        return bid[y]
    tris = []
    for f in range(3):
        c0 = bpoint(f, 0, 0)
        for j in range(nsec): tris.append((c0, bpoint(f, 1, j), bpoint(f, 1, j + 1)))
        for i in range(2, len(rings) + 1):
            for j in range(nsec):
                a = bpoint(f, i - 1, j); b = bpoint(f, i - 1, j + 1); c = bpoint(f, i, j + 1); d = bpoint(f, i, j)
                tris += [(a, b, c), (a, c, d)] if j < half else [(a, b, d), (b, c, d)]
    den = 1
    for y in bco:
        for t in layers:
            for x in y: den = max(den, (1 - t * (1 - x)).denominator)
    qv = den.bit_length() - 1; assert den == 1 << qv, 'non-dyadic vertex'
    vid = {}; Xi = []
    def V(b, l):
        if l == 0: co = (den, den, den)
        else: co = tuple(int((1 - layers[l - 1] * (1 - x)) * den) for x in bco[b])
        if co not in vid: vid[co] = len(Xi); Xi.append(co)
        return vid[co]
    tets = []
    for (a, b, c) in tris:
        tets.append((V(a, 0), V(a, 1), V(b, 1), V(c, 1)))
        a, b, c = sorted((a, b, c), key=lambda t: bkey[t])
        for l in range(2, len(layers) + 1):
            a0, b0, c0, a1, b1, c1 = V(a, l - 1), V(b, l - 1), V(c, l - 1), V(a, l), V(b, l), V(c, l)
            tets += [(a0, b0, c0, c1), (a0, b0, b1, c1), (a0, a1, b1, c1)]
    return np.array(Xi, dtype=np.int64), qv, np.array(tets, dtype=np.int64)

def tet_geom(X, tets):
    P = X[tets]; nt = len(tets)
    M = np.concatenate([np.ones((nt, 4, 1)), P], axis=2)
    Mi = np.linalg.inv(M)
    return Mi[:, 1:, :].transpose(0, 2, 1).copy(), np.abs(np.linalg.det(M)) / 6      # grads (nt,4,3), vol

def W_from_Dm(Dm):
    nt = Dm.shape[0]; W = np.zeros((nt, 4, 4))
    div = Dm[:, 0, 0] + Dm[:, 1, 1] + Dm[:, 2, 2]
    curl = np.stack([Dm[:, 2, 1] - Dm[:, 1, 2], Dm[:, 0, 2] - Dm[:, 2, 0], Dm[:, 1, 0] - Dm[:, 0, 1]], 1)
    W[:, 0, 0] = 1 - div / 2; W[:, 0, 1:] = -curl / 2; W[:, 1:, 0] = -curl / 2
    W[:, 1:, 1:] = -(Dm + Dm.transpose(0, 2, 1)) / 2
    for i in range(3): W[:, 1 + i, 1 + i] += -1 + div / 2
    return W
def W_of_m(grads, tets, m):
    return W_from_Dm(np.einsum('tai,taj->tij', m[tets], grads))

SV = [(0, 0), (0, 1), (1, 1), (0, 2), (1, 2), (2, 2), (0, 3), (1, 3), (2, 3), (3, 3)]
def svec(W):
    return np.stack([W[..., i, j] * (1.0 if i == j else math.sqrt(2)) for (i, j) in SV], -1)

def mesh_perm_check(Xi, tets):
    """True if the tetrahedral mesh is invariant under all coordinate permutations."""
    vid = {tuple(x): i for i, x in enumerate(Xi.tolist())}
    S = set(tuple(sorted(t)) for t in tets.tolist())
    for perm in itertools.permutations(range(3)):
        pm = np.array([vid[tuple(x)] for x in Xi[:, perm].tolist()])
        if set(tuple(sorted(t)) for t in pm[tets].tolist()) != S: return False
    return True

def multiplier_dofs(Xi, qv, permsym=True):
    """dofmap[node, comp] -> free variable index or -1 (m=0 on the cube boundary x_i=1, m_i=0 on x_i=0,
    m(Px)=P m(x) for coordinate permutations if permsym)."""
    one = 1 << qv; keys = {}; dm = -np.ones((len(Xi), 3), dtype=np.int64)
    for n, x in enumerate(Xi.tolist()):
        if max(x) == one: continue
        for i in range(3):
            if x[i] == 0: continue
            key = (tuple(sorted(x)), x[i]) if permsym else (tuple(x), i)
            if key not in keys: keys[key] = len(keys)
            dm[n, i] = keys[key]
    return dm, len(keys)

def solve_multiplier(Xi, qv, tets, passive, cfg, gridpairs=None):
    """SDP (Clarabel).  Stage 1: min t, lambda_max(W_T) <= t on passive T, |W_T| <= wcore on the other cells.
    Stage 2 (optional): with cap = t1 + cap_slack minimise  sum_passive vol_T tau_T (+ mu_act * max active spectral norm),
    lambda_max(W_T) <= tau_T <= cap.  Returns nodal values m (float) and info."""
    import clarabel
    X = Xi / float(1 << qv); grads, vol = tet_geom(X, tets); nt = len(tets)
    dm, nz = multiplier_dofs(Xi, qv, cfg.get('permsym', True))
    Wd = np.zeros((nt, 4, 3, 10))
    for a in range(4):
        for i in range(3):
            Dm = np.zeros((nt, 3, 3)); Dm[:, i, :] = grads[:, a, :]
            Wd[:, a, i] = svec(W_from_Dm(Dm) - W_from_Dm(np.zeros((1, 3, 3))))
    var = dm[tets]                                                   # (nt,4,3)
    W0 = svec(np.diag([1.0, -1, -1, -1])); I4 = svec(np.eye(4))
    pas = np.where(passive)[0]; act = np.where(~passive)[0]; wcore = cfg.get('wcore', 5.0)
    def blocks(tidx, sign, row0):
        """rows/cols/vals of  sign * sum_k z_k svec(W^k_T) for the tets tidx, one 10-row block each"""
        v = var[tidx]; msk = v >= 0
        tt, aa, ii = np.nonzero(msk)
        rows = (row0 + 10 * tt)[:, None] + np.arange(10)[None, :]
        cols = np.repeat(v[tt, aa, ii][:, None], 10, 1)
        vals = sign * Wd[tidx][tt, aa, ii]
        return rows.ravel(), cols.ravel(), vals.ravel()
    def solve(stage, cap=None):
        R = []; Cc = []; Vv = []; b = []; cones = []; row = 0
        nvar = nz + 1 if stage == 1 else nz + len(pas) + 1            # stage2: z, tau_T, sigma
        ngc = 0
        if stage == 2 and gridpairs is not None:                      # + one variable per grid cell: sig_c >= tau_T for all passive T meeting c
            pt_, pc_, cvol_, cact_ = gridpairs; pidx = -np.ones(nt, dtype=np.int64); pidx[pas] = np.arange(len(pas))
            kp = pidx[pt_] >= 0; gp_t = pidx[pt_[kp]]; gp_c = pc_[kp]; ngc = len(cvol_); nvar += ngc
        # passive:  tau I - W0 - sum z W^k >= 0
        r, c_, v = blocks(pas, 1.0, row); R.append(r); Cc.append(c_); Vv.append(v)
        d_rows = (row + 10 * np.arange(len(pas)))[:, None] + np.array([0, 2, 5, 9])[None, :]
        tcol = np.full(len(pas), nz) if stage == 1 else nz + np.arange(len(pas))
        R.append(d_rows.ravel()); Cc.append(np.repeat(tcol, 4)); Vv.append(-np.ones(4 * len(pas)))
        b.append(np.tile(-W0, len(pas))); cones += [clarabel.PSDTriangleConeT(4)] * len(pas); row += 10 * len(pas)
        # active:  bound*I -/+ W >= 0   (bound = wcore, or the variable sigma in stage 2 with mu_act > 0)
        use_sig = stage == 2 and cfg.get('mu_act', 0.0) > 0
        for sgn in (1.0, -1.0):
            if len(act) == 0: break
            r, c_, v = blocks(act, sgn, row); R.append(r); Cc.append(c_); Vv.append(v)
            if use_sig:
                d_rows = (row + 10 * np.arange(len(act)))[:, None] + np.array([0, 2, 5, 9])[None, :]
                R.append(d_rows.ravel()); Cc.append(np.full(4 * len(act), nz + len(pas))); Vv.append(-np.ones(4 * len(act)))
                b.append(np.tile(-sgn * W0, len(act)))
            else:
                b.append(np.tile(wcore * I4 - sgn * W0, len(act)))
            cones += [clarabel.PSDTriangleConeT(4)] * len(act); row += 10 * len(act)
        q = np.zeros(nvar)
        if stage == 1: q[nz] = 1.0
        else:
            scol = nz + len(pas)                                      # column of sigma (max active norm)
            if ngc:
                q[scol + 1:] = cvol_ / cvol_.sum(); q[nz:nz + len(pas)] = 1e-3 * vol[pas] / vol[pas].sum()
                npair = len(gp_t); na = int(cact_.sum())              # tau_T - sig_c <= 0 ;  -sig_c <= 0 on cells meeting active tets
                R.append(row + np.r_[np.arange(npair), np.arange(npair)]); Cc.append(np.r_[nz + gp_t, scol + 1 + gp_c]); Vv.append(np.r_[np.ones(npair), -np.ones(npair)])
                R.append(row + npair + np.arange(na)); Cc.append(scol + 1 + np.where(cact_)[0]); Vv.append(-np.ones(na))
                b.append(np.zeros(npair + na)); cones.append(clarabel.NonnegativeConeT(npair + na)); row += npair + na
            else: q[nz:nz + len(pas)] = vol[pas] / vol[pas].sum()
            q[scol] = cfg.get('mu_act', 0.0)
            nl = len(pas) + 2                                         # tau_T <= cap ; sigma <= wcore ; sigma >= 0
            R.append(row + np.arange(nl)); Cc.append(np.r_[nz + np.arange(len(pas)), scol, scol])
            Vv.append(np.r_[np.ones(nl - 1), -1.0])
            b.append(np.r_[np.full(len(pas), cap), wcore, 0.0]); cones.append(clarabel.NonnegativeConeT(nl)); row += nl
        A = sp.csc_matrix((np.concatenate(Vv), (np.concatenate(R), np.concatenate(Cc))), shape=(row, nvar))
        st = clarabel.DefaultSettings(); st.verbose = False; st.max_iter = 200
        sol = clarabel.DefaultSolver(sp.csc_matrix((nvar, nvar)), q, A, np.concatenate(b), cones, st).solve()
        return np.array(sol.x), str(sol.status), sol.obj_val
    t0 = time.time()
    x, st1, t1 = solve(1); info = dict(sdp_status1=st1, t1=float(t1), nz=nz, sdp_time1=time.time() - t0)
    if cfg.get('stage2', True):
        t0 = time.time()
        x, st2, o2 = solve(2, cap=t1 + cfg.get('cap_slack', 0.003)); info.update(sdp_status2=st2, sdp_time2=time.time() - t0)
    z = x[:nz]
    qm = cfg.get('qm', 20); zi = np.round(z * (1 << qm)).astype(np.int64)        # dyadic rounding of the free parameters
    mi = np.zeros((len(Xi), 3), dtype=np.int64); msk = dm >= 0; mi[msk] = zi[dm[msk]]
    return mi, qm, info

def mesh_stats(X, tets, mi, qm, passive):
    grads, vol = tet_geom(X, tets); W = W_of_m(grads, tets, mi / float(1 << qm))
    ev = np.linalg.eigvalsh(W); lam = ev[:, -1]; sn = np.abs(ev).max(1)
    return W, lam, sn, vol

# =====================================================================================================
# 4. cover of the active cells by Taylor balls
# =====================================================================================================
def bisect_pieces(Pi, q, par, gamma, maxlev=8):
    """longest-edge bisection of tetrahedra (integer coords at scale 2^q) until diam <= gamma * (min vertex depth)."""
    E = np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]])
    for lev in range(maxlev):
        X = Pi / float(1 << q); L2 = ((X[:, E[:, 0]] - X[:, E[:, 1]]) ** 2).sum(2)
        ref = np.sqrt(L2.max(1)) > gamma * (1 - X.max(axis=(1, 2)))
        if not ref.any(): break
        Pi = Pi * 2; q += 1; R = Pi[ref]; e = E[L2[ref].argmax(1)]; n = np.arange(len(R))
        mid = (R[n, e[:, 0]] + R[n, e[:, 1]]) // 2
        c1 = R.copy(); c1[n, e[:, 0]] = mid; c2 = R.copy(); c2[n, e[:, 1]] = mid
        Pi = np.concatenate([Pi[~ref], c1, c2]); par = np.concatenate([par[~ref], par[ref], par[ref]])
    return Pi, q, par

def build_cover(X, Xi, qv, tets, active, sn, cfg, nb):
    """Active cells are cut into pieces (longest-edge bisection, piece_gamma) -- W is constant on each piece -- and the pieces
    are covered by Taylor balls: greedy weighted set cover with candidate centres on dyadic lattices of the closed octant
    (spacings 2^-k, k in cover_levels), R(a) = Rfac * dist(a, boundary); a piece T is covered by a if
    max_vertex |x - a| <= theta_max R(a).  With permsym whole S3-orbits of centres are chosen and pieces/assignment are S3-equivariant.
    Each centre gets shells theta_k = theta_a * shell_ratio^k (dyadic radii).  Returns a dict."""
    permsym = cfg.get('permsym', True); thmax = cfg['theta_max']; Rfac = cfg.get('Rfac', 1.0)
    cen = X[tets].mean(1)
    fd = active & (cen[:, 0] >= cen[:, 1] - 1e-12) & (cen[:, 1] >= cen[:, 2] - 1e-12) if permsym else active.copy()
    fdi = np.where(fd)[0]
    Pi, q, par = bisect_pieces(Xi[tets[fdi]], qv, fdi, cfg.get('piece_gamma', 0.7)); P = Pi / float(1 << q)
    cands = set()
    for k in cfg.get('cover_levels', [1, 2, 3, 4]):
        n = 1 << k
        for ijl in itertools.product(range(n), repeat=3):
            if permsym and not (ijl[0] >= ijl[1] >= ijl[2]): continue
            cands.add(tuple(Fraction(x, n) for x in ijl))
    reps = sorted(cands)
    orbits = [sorted(set(itertools.permutations(r))) if permsym else [r] for r in reps]
    def theta_of(a):
        af = np.array([float(x) for x in a]); R = Rfac * (1 - af.max())
        return (np.sqrt(((P - af) ** 2).sum(2)).max(1) / R).astype(np.float32)
    thO = np.array([np.min([theta_of(a) for a in o], axis=0) for o in orbits])       # (norb, npieces)
    zc = cfg.get('plane_discount', True)
    cost = np.array([sum(nb / (2 ** sum(1 for x in a if x == 0) if zc else 1) for a in o) for o in orbits])
    cov = thO <= thmax; covered = np.zeros(len(P), bool); chosen = []
    while not covered.all():
        gain = (cov & ~covered[None, :]).sum(1) / cost
        o = int(np.argmax(gain))
        if gain[o] == 0:                                    # pieces not coverable at theta_max: take their best orbit
            t = np.where(~covered)[0][0]; o = int(np.argmin(thO[:, t])); cov[o] |= thO[o] <= thO[o, t] + 1e-6
        chosen.append(o); covered |= cov[o]
    cl = sorted(set(a for o in chosen for a in orbits[o]))
    best = np.array([theta_of(a) for a in cl]).argmin(0)
    PX = [P]; PI = [Pi]; PP = [par]; PA = [best]
    if permsym:
        vid = {tuple(x): i for i, x in enumerate(Xi.tolist())}; tid = {tuple(sorted(t)): i for i, t in enumerate(tets.tolist())}
        cid = {a: i for i, a in enumerate(cl)}
        for perm in list(itertools.permutations(range(3)))[1:]:
            pm = np.array([vid[tuple(x)] for x in Xi[:, perm].tolist()])
            cp = np.array([cid[tuple(a[i] for i in perm)] for a in cl])
            tmap = {t: tid[tuple(sorted(pm[tets[t]].tolist()))] for t in fdi}
            PX.append(P[:, :, perm]); PI.append(Pi[:, :, perm]); PP.append(np.array([tmap[t] for t in par])); PA.append(cp[best])
    PX = np.concatenate(PX); PI = np.concatenate(PI); PP = np.concatenate(PP); PA = np.concatenate(PA)
    M = np.concatenate([np.ones((len(PX), 4, 1)), PX], axis=2); pv = np.abs(np.linalg.det(M)) / 6
    assert set(PP.tolist()) == set(np.where(active)[0].tolist())
    vt = np.zeros(len(tets)); np.add.at(vt, PP, pv); _, vol = tet_geom(X, tets); assert np.abs(vt[active] - vol[active]).max() < 1e-12, 'pieces do not tile'
    used = np.unique(PA); remap = -np.ones(len(cl), dtype=np.int64); remap[used] = np.arange(len(used)); PA = remap[PA]
    C = np.array([[float(x) for x in cl[i]] for i in used]); Rc = Rfac * (1 - C.max(1)); nc = len(C)
    rT = np.sqrt(((PX - C[PA][:, None, :]) ** 2).sum(2)).max(1); sT = sn[PP]
    qr = cfg.get('qr', 12); g = cfg.get('shell_ratio', 0.85); K = cfg.get('nshell', 6)
    sh_r = np.zeros((nc, K)); sh_s = np.zeros((nc, K)); psh = np.zeros(len(PX), dtype=np.int64)
    for i in range(nc):
        ii = np.where(PA == i)[0]; rk = np.array([math.ceil(rT[ii].max() * g ** k * (1 << qr)) / (1 << qr) for k in range(K)])
        k = (rT[ii][:, None] <= rk[None, :]).sum(1) - 1; psh[ii] = k; sh_r[i] = rk
        for kk in range(K): sh_s[i, kk] = sT[ii][k == kk].max() if (k == kk).any() else 0.0
    return dict(C=C, Rc=Rc, PX=PX, PI=PI, pq=q, PP=PP, PA=PA, pv=pv, psh=psh, sh_r=sh_r, sh_s=sh_s, rT=rT)

# =====================================================================================================
# 5. Cartesian corrector grid, weight c, Q1 element
# =====================================================================================================
def lam_on_grid(Xs, tets, val, g, pairs=None):
    """max over tets whose interior meets the open grid cell of val[tet]; exact integer separating-axis test.
    Xs, g: integers on the same scale.  Returns array (n,n,n)."""
    n = len(g) - 1; out = np.full((n, n, n), -np.inf); P = Xs[tets]
    E = np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]); Fc = np.array([[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]])
    for t in range(len(tets)):
        p = P[t]; lo = p.min(0); hi = p.max(0)
        i0 = np.searchsorted(g, lo, 'right') - 1; i1 = np.searchsorted(g, hi, 'left')
        I, J, K = np.meshgrid(np.arange(i0[0], i1[0]), np.arange(i0[1], i1[1]), np.arange(i0[2], i1[2]), indexing='ij')
        I = I.ravel(); J = J.ravel(); K = K.ravel()
        blo = np.stack([g[I], g[J], g[K]], 1); bhi = np.stack([g[I + 1], g[J + 1], g[K + 1]], 1)
        ed = p[E[:, 1]] - p[E[:, 0]]
        axes = [np.cross(p[f[1]] - p[f[0]], p[f[2]] - p[f[0]]) for f in Fc]
        for e in ed:
            for d in range(3):
                u = np.zeros(3, dtype=np.int64); u[d] = 1; axes.append(np.cross(e, u))
        sep = np.zeros(len(I), bool)
        for L in axes:
            if not L.any(): continue
            tp = p @ L; a = blo * L; b = bhi * L
            bmin = np.minimum(a, b).sum(1); bmax = np.maximum(a, b).sum(1)
            sep |= (tp.max() <= bmin) | (bmax <= tp.min())
        k = ~sep
        np.maximum.at(out, (I[k], J[k], K[k]), val[t])
        if pairs is not None: pairs.append((np.full(k.sum(), t), (I[k] * n + J[k]) * n + K[k]))
    return out

def q1_ref(q, m=1):
    """composite Gauss rule on the unit cell: m^3 sub-cells with q^3 points each; returns points, weights, sub-cell index, B^d"""
    xg, wg = gauss01(q); x1 = np.concatenate([(j + xg) / m for j in range(m)]); w1 = np.tile(wg / m, m); s1 = np.repeat(np.arange(m), q)
    pts = np.array(list(itertools.product(range(m * q), repeat=3)))
    xi = x1[pts]; w = w1[pts].prod(1); sub = (s1[pts[:, 0]] * m + s1[pts[:, 1]]) * m + s1[pts[:, 2]]; nq = len(w); Bd = np.zeros((3, nq, 4, 32))
    for a in range(8):
        ab = [(a >> 2) & 1, (a >> 1) & 1, a & 1]
        N1 = [xi[:, d] if ab[d] else 1 - xi[:, d] for d in range(3)]
        s1 = [1.0 if ab[d] else -1.0 for d in range(3)]
        dN = [s1[0] * N1[1] * N1[2], N1[0] * s1[1] * N1[2], N1[0] * N1[1] * s1[2]]
        for j in range(3):
            Bd[j, :, 0, 4 * a + j] = dN[j]
            for k in range(3):
                if k != j:
                    i = 3 - k - j; Bd[k, :, 1 + i, 4 * a + j] += eps3(i, k, j) * dN[k]
        for i in range(3): Bd[i, :, 1 + i, 4 * a + 3] = dN[i]
    return xi, w, sub, Bd

# =====================================================================================================
# 6. problem setup
# =====================================================================================================
class Pb: pass

def frac_list(v): return [Fraction(x).limit_denominator(1 << 20) for x in v]

def setup(cfg, need_grid=True):
    if cfg.get('mode') == 'B': return setupB(cfg, need_grid)
    P = Pb(); P.cfg = cfg
    Xi, qv, tets = conical_mesh(cfg['nsec'], frac_list(cfg['rings']), frac_list(cfg['layers']))
    X = Xi / float(1 << qv); one = 1 << qv
    grads, vol = tet_geom(X, tets); assert abs(vol.sum() - 1) < 1e-12
    touch = (Xi[tets] == one).any(axis=(1, 2)); cen = X[tets].mean(1)
    if cfg.get('passive_rule', 'centroid') == 'centroid': passive = touch | ((1 - cen.max(1)) < cfg['delta0'])
    else: passive = touch | ((1 - X[tets].max(axis=(1, 2))) < cfg['delta0'])          # 'minvert': cell meets the open layer
    P.Xi, P.qv, P.X, P.tets, P.passive, P.vol = Xi, qv, X, tets, passive, vol
    P.permsym = cfg.get('permsym', True)
    if P.permsym: assert mesh_perm_check(Xi, tets), 'mesh not permutation invariant'
    keys = ['nsec', 'rings', 'layers', 'delta0', 'passive_rule', 'wcore', 'stage2', 'cap_slack', 'mu_act', 'qm', 'permsym']
    gridpairs = None
    if cfg.get('stage2_obj') == 'gridmax':                             # stage 2 minimises the volume mean of the grid-cell maxima of lambda
        keys += ['stage2_obj', 'grid', 'csub']
    key = hashlib.md5(json.dumps({k: cfg.get(k) for k in keys}, sort_keys=True).encode()).hexdigest()[:12]
    P.mkey = key; fn = os.path.join(cfg.get('cache', '.'), 'mult_%s.npz' % key)
    if os.path.exists(fn):
        d = np.load(fn, allow_pickle=True); mi = d['mi']; qm = int(d['qm']); info = json.loads(str(d['info']))
    else:
        if cfg.get('stage2_obj') == 'gridmax':
            gf = frac_list(cfg['grid']) if isinstance(cfg['grid'], list) else [Fraction(i, cfg['grid']) for i in range(cfg['grid'] + 1)]
            m0 = cfg.get('csub', 1); qs_ = max(qv, max(x.denominator for x in gf).bit_length() - 1) + m0.bit_length() - 1
            gi_ = np.array([int(x * (1 << qs_)) for x in gf], dtype=np.int64)
            gi_ = np.unique(np.concatenate([gi_[:-1, None] + (np.diff(gi_)[:, None] // m0) * np.arange(m0)[None, :], gi_[-1:, None]], axis=None))
            pairs = []; lam_on_grid(Xi << (qs_ - qv), tets, np.zeros(len(tets)), gi_, pairs)
            pt_ = np.concatenate([a for a, b in pairs]); pc_ = np.concatenate([b for a, b in pairs]); h_ = np.diff(gi_) / float(1 << qs_)
            cact = np.zeros(len(h_) ** 3, bool); cact[pc_[~passive[pt_]]] = True
            gridpairs = (pt_, pc_, (h_[:, None, None] * h_[None, :, None] * h_[None, None, :]).ravel(), cact)
        mi, qm, info = solve_multiplier(Xi, qv, tets, passive, cfg, gridpairs)
        np.savez(fn, mi=mi, qm=qm, info=json.dumps(info))
    P.mi, P.qm, P.sdp = mi, qm, info
    P.W, P.lam, P.sn, _ = mesh_stats(X, tets, mi, qm, passive)
    P.layer_max = float(P.lam[passive].max()); P.core_norm = float(P.sn[~passive].max()) if (~passive).any() else 0.0
    log('mesh: %d verts, %d tets (%d passive), SDP t1=%.5f, rounded layer max=%.5f, core |W|max=%.3f, key=%s' %
        (len(Xi), len(tets), passive.sum(), info['t1'], P.layer_max, P.core_norm, key))
    if not need_grid: return P
    p = cfg['p']; P.B = Basis(p); P.mu = cfg.get('psi_mu', 1)
    P.Ik = np.array([0.5 * betafn(k + 1.5, P.mu + 1) for k in range(p + 1)])
    # ---- cover
    cv = build_cover(X, Xi, qv, tets, ~passive, P.sn, cfg, P.B.nb); P.cv = cv; P.C, P.Rc = cv['C'], cv['Rc']
    nc = len(P.C); P.sh_th = cv['sh_r'] / P.Rc[:, None]; P.thG = P.sh_th[:, 0]
    P.nu = cfg.get('eta_pow', p + 2.5)                       # eta_T = eta_hat * theta_shell^nu
    P.pth = P.sh_th[cv['PA'], cv['psh']]                      # theta of the shell of each piece
    log('cover: %d centres in the octant, theta_max=%.4f, %d active cells cut into %d pieces' % (nc, P.thG.max(), (~passive).sum(), len(cv['PA'])))
    # ---- grid (octant), integer scale
    gf = frac_list(cfg['grid']) if isinstance(cfg['grid'], list) else [Fraction(i, cfg['grid']) for i in range(cfg['grid'] + 1)]
    qg = max(x.denominator for x in gf).bit_length() - 1; qs = max(qv, qg)
    m_ = cfg.get('csub', 1); lg = m_.bit_length() - 1; assert m_ == 1 << lg; qs += lg          # weight grid = corrector grid with every cell cut in csub^3
    gi = np.array([int(x * (1 << qs)) for x in gf], dtype=np.int64); P.g = gi / float(1 << qs); P.qs = qs; P.gi = gi; P.csub = m_
    gw = np.unique(np.concatenate([gi[:-1, None] + (np.diff(gi)[:, None] // m_) * np.arange(m_)[None, :], gi[-1:, None]], axis=None)); P.gw = gw / float(1 << qs)
    lam_cell = lam_on_grid(Xi << (qs - qv), tets, np.where(passive, P.lam, 0.0), gw)
    assert np.isfinite(lam_cell).all()
    # ---- overlap function rho on the cells of the weight grid of the octant (all 8 images of every group)
    n = len(gw) - 1; lo = np.stack(np.meshgrid(P.gw[:-1], P.gw[:-1], P.gw[:-1], indexing='ij'), -1).reshape(-1, 3)
    hi = np.stack(np.meshgrid(P.gw[1:], P.gw[1:], P.gw[1:], indexing='ij'), -1).reshape(-1, 3)
    e2 = 2 * p + 5
    # weighted Taylor lemma (EXTENSION of section 3, wq = 0 is the spec):  |F - t|^2_{B(a,r)} <= theta^(2p+5) (1 + 2 wq/(2p+5))
    #   int_{B(a,R)} (|x-a|/R)^(2 wq) |F|^2,  so that rho(x) = sum coef * (|x-a|/R)^(2 wq)
    wq = cfg.get('wq', 0); fq = 1 + 2 * wq / e2
    coefA = fq * (cv['sh_s'] * P.sh_th ** e2).sum(1); coefB = fq * (cv['sh_s'] * P.sh_th ** (e2 - P.nu)).sum(1)   # one term per shell of each centre
    rhoA = np.zeros(len(lo)); rhoB = np.zeros(len(lo)); novl = np.zeros(len(lo)); rhoL = np.zeros(len(lo))
    # literal reading of section 6: one term s_T theta_T^(2p+5) per active piece T (theta_T = r_T/R of the piece itself)
    coefL = np.array([(P.sn[cv['PP']][cv['PA'] == i] * (cv['rT'][cv['PA'] == i] / P.Rc[i]) ** e2).sum() for i in range(nc)])
    for i in range(nc):
        imgs = sorted(set(tuple(P.C[i] * np.array(S)) for S in itertools.product((1, -1), repeat=3)))
        for a in imgs:
            a = np.array(a); d2 = (np.maximum(np.maximum(lo - a, a - hi), 0) ** 2).sum(1); hit = d2 < P.Rc[i] ** 2
            rhoL[hit] += coefL[i] * (8 // len(imgs))
            wt = np.minimum(1.0, (np.maximum(np.abs(lo - a), np.abs(hi - a)) ** 2).sum(1) / P.Rc[i] ** 2) ** wq    # sup of the weight on the cell
            rhoA[hit] += coefA[i] * wt[hit]; rhoB[hit] += coefB[i] * wt[hit]; novl[hit] += 1
    if cfg.get('literal'):                                     # literal section 6: single eta, one remainder term per active piece
        assert P.nu == 0, 'literal mode needs eta_pow = 0'; rhoA = rhoL.copy(); rhoB = rhoL.copy()
    P.rhoA, P.rhoB, P.rhoL = rhoA, rhoB, rhoL; P.max_overlap = int(novl.max()); P.absorb = cfg.get('absorb_eta')
    if P.absorb:
        # OPTION (not in spec v1): eta_T = absorb_eta * theta_shell^nu fixed; the remainder term int rho |F|^2 is not bounded by
        #   sup(rho/c) |F|_c^2 but absorbed pointwise in the weight:  c := kappa0 - (lam_cell + rho),  rho = rhoA + rhoB/eta,
        # and the criterion is used with eps = 0  (Q(l) <= l^T R^-1 l <= int (c - rho)|F|^2).  Q keeps its eta term.
        P.rho_tot = rhoA + rhoB / P.absorb
        lam_cell = lam_cell + P.rho_tot.reshape(lam_cell.shape); P.rhoA = np.zeros(len(lo)); P.rhoB = np.zeros(len(lo))
    top = lam_cell.max(); edges = [top]; gk = cfg.get('bin_first', 0.004)
    while top - gk > lam_cell.min(): edges.append(top - gk); gk *= cfg.get('bin_ratio', 1.1)
    edges.append(lam_cell.min()); P.edges = np.array(sorted(set(edges)))
    P.bin_cell = np.searchsorted(P.edges, lam_cell - 1e-15, 'left'); P.lam_cell = lam_cell
    assert (P.edges[P.bin_cell] >= lam_cell - 1e-14).all()
    # literal reading of section 6 (one term per active piece instead of one per shell), for the record only
    P.rho_literal_max = float(max((P.sn[cv['PP']][cv['PA'] == i] * (cv['rT'][cv['PA'] == i] / P.Rc[i]) ** e2).sum() for i in range(nc)))
    log('grid %d^3, %d weight bins, lam_cell in [%.4f, %.4f], max ball overlap %d' % (n, len(P.edges), lam_cell.min(), top, P.max_overlap))
    return P

# =====================================================================================================
# 6b. VARIANT B (radial windows; NOT in the spec v1, see report):   int(h^2-|g|^2) = int F^T W_res F + sum_i w_i int phi_i (h^2-|g|^2),
#     W_res(x) = W_T - s(x) W0,  s = sum_i w_i phi_i,  phi_i(x) = (1 - |x-a_i|^2/(theta R_i)^2)_+^mu,  W0 = diag(1,-1,-1,-1).
#     Every mesh cell is passive w.r.t. W_res:  c(x) <= kappa0 - lambda_max(W_res(x)).  The window terms are diagonal in the Taylor degree
#     (homogeneous harmonic components are orthogonal for every radial weight):  Q(l) = sum_i w_i l_i^T S_i l_i  (closed form), no cross
#     term, remainder  <= w_i tau_i |F|^2_{B(a_i,R_i)},  tau_i = max_{k>p} (2k+3) int_0^theta phihat(t) t^(2k+2) dt.
# =====================================================================================================
def window_balls(cfg):
    """centres (closed octant, dyadic), orbit index, R = dist to the boundary, r = theta R"""
    cl = set()
    for spec in cfg['balls']:
        n = round(1 / spec['h'])
        for ijl in itertools.product(range(n), repeat=3):
            a = tuple(Fraction(x, n) for x in ijl); mx = max(a)
            if spec.get('min', 0) <= mx <= spec['max']: cl.add(a)
    cl = sorted(cl); reps = sorted(set(tuple(sorted(a, reverse=True)) for a in cl)) if cfg.get('permsym', True) else cl
    orb = np.array([reps.index(tuple(sorted(a, reverse=True)) if cfg.get('permsym', True) else a) for a in cl])
    C = np.array([[float(x) for x in a] for a in cl]); R = 1 - C.max(1)
    return C, orb, R, len(reps)

def window_Phi(P, x):
    """(npts, norb): sum over the balls of the orbit and their 8 reflections of phihat"""
    out = np.zeros((len(x), P.norb))
    for i in range(len(P.C)):
        for a in sorted(set(tuple(P.C[i] * np.array(S)) for S in itertools.product((1, -1), repeat=3))):
            t2 = ((x - np.array(a)) ** 2).sum(1) / (P.wth * P.Rc[i]) ** 2
            out[:, P.orb[i]] += np.maximum(1 - t2, 0) ** P.wmu
    return out

def solve_multiplier_B(P, cfg):
    import clarabel
    Xi, qv, tets = P.Xi, P.qv, P.tets; X = P.X; grads, vol = tet_geom(X, tets); nt = len(tets)
    dm, nz = multiplier_dofs(Xi, qv, cfg.get('permsym', True)); no = P.norb
    Wd = np.zeros((nt, 4, 3, 10))
    for a in range(4):
        for i in range(3):
            Dm = np.zeros((nt, 3, 3)); Dm[:, i, :] = grads[:, a, :]
            Wd[:, a, i] = svec(W_from_Dm(Dm) - W_from_Dm(np.zeros((1, 3, 3))))
    var = dm[tets]; W0 = svec(np.diag([1.0, -1, -1, -1]))
    PX = X[tets]; smp = np.concatenate([PX, PX.mean(1, keepdims=True)], axis=1)          # (nt,5,3): vertices + centroid
    ns = smp.shape[1]; Phi = window_Phi(P, smp.reshape(-1, 3)).reshape(nt, ns, no)
    tt, aa, ii = np.nonzero(var >= 0); wmax = cfg.get('wmax', 3.0)
    def solve(stage, cap=None):
        nvar = nz + no + (1 if stage == 1 else nt); R = []; Cc = []; Vv = []; row = 0
        for k in range(ns):                                    # tau_T I - W0 - sum z W^k + s(x_k) W0 >= 0
            rows = (row + 10 * tt)[:, None] + np.arange(10)[None, :]
            R.append(rows.ravel()); Cc.append(np.repeat(var[tt, aa, ii][:, None], 10, 1).ravel()); Vv.append(Wd[tt, aa, ii].ravel())
            d_rows = (row + 10 * np.arange(nt))[:, None] + np.array([0, 2, 5, 9])[None, :]
            tcol = np.full(nt, nz + no) if stage == 1 else nz + no + np.arange(nt)
            R.append(d_rows.ravel()); Cc.append(np.repeat(tcol, 4)); Vv.append(-np.ones(4 * nt))
            rows = (row + 10 * np.arange(nt))[:, None, None] + np.arange(10)[None, None, :]
            vals = -Phi[:, k, :, None] * W0[None, None, :]; cols = np.broadcast_to((nz + np.arange(no))[None, :, None], vals.shape)
            nzm = np.broadcast_to(Phi[:, k, :, None] != 0, vals.shape)
            R.append(np.broadcast_to(rows, vals.shape)[nzm]); Cc.append(cols[nzm]); Vv.append(vals[nzm]); row += 10 * nt
        b = [np.tile(-W0, nt * ns)]; cones = [clarabel.PSDTriangleConeT(4)] * (nt * ns)
        # 0 <= w <= wmax
        R.append(row + np.arange(2 * no)); Cc.append(np.r_[nz + np.arange(no), nz + np.arange(no)]); Vv.append(np.r_[np.ones(no), -np.ones(no)])
        b.append(np.r_[np.full(no, wmax), np.zeros(no)]); cones.append(clarabel.NonnegativeConeT(2 * no)); row += 2 * no
        q = np.zeros(nvar)
        if stage == 1: q[-1] = 1.0
        else:                                                  # tau_floor <= tau_T <= cap
            q[nz + no:] = vol / vol.sum(); q[nz:nz + no] = cfg.get('mu_w', 1e-3) / no
            R.append(row + np.arange(2 * nt)); Cc.append(np.r_[nz + no + np.arange(nt), nz + no + np.arange(nt)]); Vv.append(np.r_[np.ones(nt), -np.ones(nt)])
            b.append(np.r_[np.full(nt, cap), np.full(nt, -cfg.get('tau_floor', 0.0))]); cones.append(clarabel.NonnegativeConeT(2 * nt)); row += 2 * nt
        A = sp.csc_matrix((np.concatenate(Vv), (np.concatenate(R), np.concatenate(Cc))), shape=(row, nvar))
        st = clarabel.DefaultSettings(); st.verbose = False; st.max_iter = 200
        sol = clarabel.DefaultSolver(sp.csc_matrix((nvar, nvar)), q, A, np.concatenate(b), cones, st).solve()
        return np.array(sol.x), str(sol.status), sol.obj_val
    t0 = time.time(); x, st1, t1 = solve(1); info = dict(sdp_status1=st1, t1=float(t1), nz=nz, sdp_time1=time.time() - t0)
    if cfg.get('stage2', True):
        t0 = time.time(); x, st2, o2 = solve(2, cap=t1 + cfg.get('cap_slack', 0.003)); info.update(sdp_status2=st2, sdp_time2=time.time() - t0)
    qm = cfg.get('qm', 20); zi = np.round(x[:nz] * (1 << qm)).astype(np.int64)
    mi = np.zeros((len(Xi), 3), dtype=np.int64); msk = dm >= 0; mi[msk] = zi[dm[msk]]
    qw = cfg.get('qw', 12); wi = np.maximum(np.round(x[nz:nz + no] * (1 << qw)), 0).astype(np.int64)
    return mi, qm, wi, qw, info

def setupB(cfg, need_grid=True):
    P = Pb(); P.cfg = cfg; P.modeB = True
    Xi, qv, tets = conical_mesh(cfg['nsec'], frac_list(cfg['rings']), frac_list(cfg['layers']))
    X = Xi / float(1 << qv); grads, vol = tet_geom(X, tets)
    P.Xi, P.qv, P.X, P.tets, P.vol = Xi, qv, X, tets, vol; P.permsym = cfg.get('permsym', True)
    P.passive = np.ones(len(tets), bool)
    P.C, P.orb, P.Rc, P.norb = window_balls(cfg); P.wth = cfg['win_theta']; P.wmu = cfg.get('win_mu', 2)
    key = hashlib.md5(json.dumps({k: cfg.get(k) for k in ['nsec', 'rings', 'layers', 'balls', 'win_theta', 'win_mu', 'stage2', 'cap_slack', 'mu_w',
            'tau_floor', 'wmax', 'qm', 'qw', 'permsym']}, sort_keys=True).encode()).hexdigest()[:12]
    P.mkey = 'B' + key; fn = os.path.join(cfg.get('cache', '.'), 'mult_%s.npz' % P.mkey)
    if os.path.exists(fn):
        d = np.load(fn, allow_pickle=True); mi = d['mi']; qm = int(d['qm']); wi = d['wi']; qw = int(d['qw']); info = json.loads(str(d['info']))
    else:
        mi, qm, wi, qw, info = solve_multiplier_B(P, cfg); np.savez(fn, mi=mi, qm=qm, wi=wi, qw=qw, info=json.dumps(info))
    P.mi, P.qm, P.wi, P.qw, P.sdp = mi, qm, wi, qw, info; P.w = wi[P.orb] / float(1 << qw)
    P.W = W_of_m(grads, tets, mi / float(1 << qm)); W0 = np.diag([1.0, -1, -1, -1])
    smp = np.concatenate([X[tets], X[tets].mean(1, keepdims=True)], axis=1); ssm = (window_Phi(P, smp.reshape(-1, 3)) @ (wi / float(1 << qw))).reshape(len(tets), -1)
    lam_s = np.linalg.eigvalsh(P.W[:, None] - ssm[:, :, None, None] * W0[None, None]).max(2)
    P.lam = lam_s.max(1); P.sn = np.zeros(len(tets)); P.layer_max = float(P.lam.max()); P.core_norm = float(np.abs(np.linalg.eigvalsh(P.W)).max())
    log('B mesh: %d verts, %d tets, %d balls (%d orbits), SDP t1=%.5f, max lam_res (tet samples)=%.5f, mean lam_res=%.4f, w in [%.3f, %.3f], |W|max=%.2f, key=%s' %
        (len(Xi), len(tets), len(P.C), P.norb, info['t1'], P.layer_max, (P.lam * vol).sum(), P.w.min(), P.w.max(), P.core_norm, P.mkey))
    if not need_grid: return P
    p = cfg['p']; P.B = Basis(p); P.mu = cfg.get('psi_mu', 1); P.nu = 0.0
    P.Ik = np.array([0.5 * betafn(k + 1.5, P.mu + 1) for k in range(p + 1)])
    P.Jk = np.array([P.wth ** (2 * k + 3) * 0.5 * betafn(k + 1.5, P.wmu + 1) for k in range(p + 60)])
    tk = (2 * np.arange(p + 60) + 3) * P.Jk; P.tau = float(tk[p + 1:].max()); assert np.argmax(tk[p + 1:]) == 0
    gf = frac_list(cfg['grid']) if isinstance(cfg['grid'], list) else [Fraction(i, cfg['grid']) for i in range(cfg['grid'] + 1)]
    qg = max(x.denominator for x in gf).bit_length() - 1; qs = max(qv, qg)
    gi = np.array([int(x * (1 << qs)) for x in gf], dtype=np.int64); P.g = gi / float(1 << qs); P.qs = qs; P.gi = gi; n = len(gi) - 1; P.csub = 1; P.gw = P.g
    pairs = []; lam_on_grid(Xi << (qs - qv), tets, np.zeros(len(tets)), gi, pairs)
    pt = np.concatenate([a for a, b in pairs]); pc = np.concatenate([b for a, b in pairs])
    lo = np.stack(np.meshgrid(P.g[:-1], P.g[:-1], P.g[:-1], indexing='ij'), -1).reshape(-1, 3)
    hi = np.stack(np.meshgrid(P.g[1:], P.g[1:], P.g[1:], indexing='ij'), -1).reshape(-1, 3)
    ns_ = cfg.get('cell_samples', 5); u = np.linspace(0, 1, ns_); U = np.array(list(itertools.product(u, repeat=3)))
    smin = np.full(len(lo), np.inf); smax = np.full(len(lo), -np.inf); wv = wi / float(1 << qw)
    for uu in U:                                               # s sampled on a (cell_samples)^3 lattice of each grid cell (floating, not an enclosure)
        sv = window_Phi(P, lo + uu * (hi - lo)) @ wv; smin = np.minimum(smin, sv); smax = np.maximum(smax, sv)
    P.smin, P.smax = smin, smax
    l1 = np.linalg.eigvalsh(P.W[pt] - smin[pc][:, None, None] * W0[None])[:, -1]; l2 = np.linalg.eigvalsh(P.W[pt] - smax[pc][:, None, None] * W0[None])[:, -1]
    lam_cell = np.full(len(lo), -np.inf); np.maximum.at(lam_cell, pc, np.maximum(l1, l2)); lam_cell = lam_cell.reshape(n, n, n)
    top = lam_cell.max(); edges = [top]; gk = cfg.get('bin_first', 0.004)
    while top - gk > lam_cell.min(): edges.append(top - gk); gk *= cfg.get('bin_ratio', 1.1)
    edges.append(lam_cell.min()); P.edges = np.array(sorted(set(edges)))
    P.bin_cell = np.searchsorted(P.edges, lam_cell - 1e-15, 'left'); P.lam_cell = lam_cell
    rho = np.zeros(len(lo)); novl = np.zeros(len(lo))
    for i in range(len(P.C)):
        if P.w[i] == 0: continue
        for a in sorted(set(tuple(P.C[i] * np.array(S)) for S in itertools.product((1, -1), repeat=3))):
            a = np.array(a); hit = (np.maximum(np.maximum(lo - a, a - hi), 0) ** 2).sum(1) < P.Rc[i] ** 2
            rho[hit] += P.w[i] * P.tau; novl[hit] += 1
    P.rhoA = rho; P.rhoB = np.zeros(len(lo)); P.max_overlap = int(novl.max()); P.rho_literal_max = float('nan'); P.thG = np.full(len(P.C), P.wth)
    P.cv = dict(PA=np.zeros(0))
    log('B grid %d^3, %d weight bins, lam_cell in [%.4f, %.4f], vol-mean %.4f, max ball overlap %d, tau=%.3e, rho max %.3e' % (n, len(P.edges),
        lam_cell.min(), top, lam_cell.mean() if not isinstance(cfg['grid'], list) else float('nan'), P.max_overlap, P.tau, rho.max()))
    return P

def domainB(P, red):
    D = Pb(); D.red = red
    D.group = [np.array(S) for S in itertools.product(*[((1, -1) if red[i] else (1,)) for i in range(3)])]
    copies = [np.array(S) for S in itertools.product(*[((1,) if red[i] else (1, -1)) for i in range(3)])]
    cl = {}; 
    for S in copies:
        for i, a in enumerate(P.C):
            if P.w[i] > 0: cl.setdefault(tuple(a * S), P.w[i])
    D.C = np.array(list(cl.keys())); D.w = np.array(list(cl.values())); D.Rc = 1 - np.abs(D.C).max(1)
    ax = []; lam = P.bin_cell
    for i in range(3):
        if red[i]: ax.append(P.g)
        else:
            ax.append(np.r_[-P.g[::-1][:-1], P.g]); lam = np.concatenate([np.flip(lam, i), lam], axis=i)
    D.ax = ax; D.bin_cell = lam
    return D

def build_Q_B(P, D, s, keep, off):
    N = off[-1]; QS = np.zeros((N, N)); B = P.B
    for ci, a in enumerate(D.C):
        k = keep[ci]
        if len(k) == 0: continue
        mult = 2 ** sum(1 for i in range(3) if D.red[i] and a[i] != 0)                   # images under the reduced group
        blk = (2 * B.H[np.ix_(k, k)] - np.eye(len(k))) * P.Jk[B.deg[k]][:, None]
        QS[off[ci]:off[ci + 1], off[ci]:off[ci + 1]] = mult * D.w[ci] * D.Rc[ci] ** 3 * blk
    return (QS + QS.T) / 2, np.zeros((N, N))

def domain(P, red):
    """Domain = product of [0,1] (reduced axes) and [-1,1] (other axes): tets, centres, grid, group."""
    if getattr(P, 'modeB', False): return domainB(P, red)
    D = Pb(); D.red = red; cfg = P.cfg
    D.group = [np.array(S) for S in itertools.product(*[((1, -1) if red[i] else (1,)) for i in range(3)])]
    copies = [np.array(S) for S in itertools.product(*[((1,) if red[i] else (1, -1)) for i in range(3)])]
    cv = P.cv; grads, _ = tet_geom(P.X, P.tets)
    Dm = np.einsum('tai,taj->tij', (P.mi / float(1 << P.qm))[P.tets], grads)[cv['PP']]
    cl = []; cid = {}; DX = []; DW = []; Ds = []; Da = []; Dv = []
    for S in copies:
        cmap = []
        for a in P.C:
            k = tuple(a * S)
            if k not in cid: cid[k] = len(cl); cl.append(k)
            cmap.append(cid[k])
        cmap = np.array(cmap)
        W = W_from_Dm(Dm * S[None, :, None] * S[None, None, :])
        DX.append(cv['PX'] * S); DW.append(W); Ds.append(P.sn[cv['PP']] * P.pth ** P.nu); Da.append(cmap[cv['PA']]); Dv.append(cv['pv'])
    D.C = np.array(cl); D.Rc = np.array([cfg.get('Rfac', 1.0) * (1 - np.abs(a).max()) for a in D.C])
    D.TX = np.concatenate(DX); D.TW = np.concatenate(DW); D.Ts = np.concatenate(Ds); D.Ta = np.concatenate(Da); D.Tv = np.concatenate(Dv)
    ax = []; lam = P.bin_cell
    for i in range(3):
        if red[i]: ax.append(P.g)
        else:
            ax.append(np.r_[-P.g[::-1][:-1], P.g]); lam = np.concatenate([np.flip(lam, i), lam], axis=i)
    D.ax = ax; D.bin_cell = lam
    return D

def class_funcs(P, D, s):
    keep = []; off = [0]
    for a in D.C:
        k = np.ones(P.B.nb, bool)
        for i in range(3):
            if D.red[i] and a[i] == 0: k &= P.B.sig[:, i] == s[i]
        keep.append(np.where(k)[0]); off.append(off[-1] + k.sum())
    return keep, np.array(off)

def eval_PsD(P, D, s, keep, off, pts, out):
    """adds the class-projected representers P_s D_j at the points pts (n,3) to out (n,4,>=N)"""
    nG = len(D.group)
    for ci, a in enumerate(D.C):
        if len(keep[ci]) == 0: continue
        Rp = D.Rc[ci]; nrm = (Rp ** 3 * P.Ik[P.B.deg[keep[ci]]])
        for S in D.group:
            y = (pts * S - a) / Rp; r2 = (y * y).sum(1); msk = r2 < 1
            if not msk.any(): continue
            v = P.B.ev(y[msk], keep[ci])
            chi = np.prod([(-1) ** s[i] for i in range(3) if S[i] < 0]) if (S < 0).any() else 1.0
            f = (chi / nG) * ((1 - r2[msk]) ** P.mu)[:, None] / nrm[None, :]
            out[msk, 0, off[ci]:off[ci + 1]] += f * np.prod(S) * v[:, :, 0]
            for d in range(3): out[msk, 1 + d, off[ci]:off[ci + 1]] += f * S[d] * v[:, :, 1 + d]

def build_Q(P, D, s, keep, off):
    """Q_S = |G| sum_T int_T P^T W_T P,  Q_G = |G| sum_T s_T theta_T^nu int_T P.P   (block diagonal over centres; T = pieces)"""
    if getattr(P, 'modeB', False): return build_Q_B(P, D, s, keep, off)
    N = off[-1]; QS = np.zeros((N, N)); QG = np.zeros((N, N)); nG = len(D.group)
    bq, wq = tet_quad(P.cfg['p'] + 1); nq = len(wq)
    for ci, a in enumerate(D.C):
        ti = np.where(D.Ta == ci)[0]; nk = len(keep[ci])
        if nk == 0 or len(ti) == 0: continue
        for c0 in range(0, len(ti), 400):
            tt = ti[c0:c0 + 400]
            x = np.einsum('qa,tad->tqd', bq, D.TX[tt]).reshape(-1, 3)
            V = P.B.ev((x - a) / D.Rc[ci], keep[ci])                                # (n, nk, 4)
            w = (D.Tv[tt][:, None] * 6 * wq[None, :]).ravel(); Wn = np.repeat(D.TW[tt], nq, axis=0)
            VW = np.einsum('nkc,ncd->nkd', V, Wn) * w[:, None, None]
            Vt = V.transpose(0, 2, 1).reshape(-1, nk)
            QS[off[ci]:off[ci + 1], off[ci]:off[ci + 1]] += nG * VW.transpose(0, 2, 1).reshape(-1, nk).T @ Vt
            ws = w * np.repeat(D.Ts[tt], nq)
            QG[off[ci]:off[ci + 1], off[ci]:off[ci + 1]] += nG * (Vt * np.repeat(ws, 4)[:, None]).T @ Vt
    return (QS + QS.T) / 2, (QG + QG.T) / 2

def class_run(P, D, s, kref, testF=None):
    """Correctors (weighted Galerkin at kappa_ref) and binned Gram matrices for the symmetry class s."""
    from sksparse.cholmod import cho_factor
    cfg = P.cfg; t00 = time.time(); nG = len(D.group); red = D.red
    keep, off = class_funcs(P, D, s); N = off[-1]
    usegam = all(s[i] == 1 for i in range(3) if red[i]); Nc = N + (1 if usegam else 0)
    ax = D.ax; nn = [len(a) - 1 for a in ax]; q = cfg.get('quad', 3)
    m = P.csub; xi, wq, qsub, Bd = q1_ref(q, m); nq = len(wq); nsub = m ** 3
    Tde = np.array([np.einsum('dqfa,eqfb,q->deab', Bd[:, qsub == j], Bd[:, qsub == j], wq[qsub == j]) for j in range(nsub)])    # (nsub,3,3,32,32)
    Bflat = Bd.reshape(3, nq * 4, 32); Mflat = (Bd * wq[None, :, None, None]).reshape(3, nq * 4, 32)
    # --- dofs
    nnode = (nn[0] + 1) * (nn[1] + 1) * (nn[2] + 1)
    I, J, K = np.meshgrid(np.arange(nn[0] + 1), np.arange(nn[1] + 1), np.arange(nn[2] + 1), indexing='ij')
    idx = [I.ravel(), J.ravel(), K.ravel()]
    fixed = np.zeros((nnode, 4), bool)
    for i in range(3):
        fixed[idx[i] == nn[i]] = True
        if red[i]:
            on = idx[i] == 0
            for j in range(3):
                if (s[i] + (1 if i == j else 0)) % 2 == 0: fixed[on, j] = True          # phi_j odd in x_i
            if s[i] == 1: fixed[on, 3] = True                                           # scalar potential odd in x_i
        else: fixed[idx[i] == 0] = True
    fmap = -np.ones(nnode * 4, dtype=np.int64); fr = ~fixed.ravel(); nfree = int(fr.sum()); fmap[fr] = np.arange(nfree)
    # --- cells
    ci, cj, ck = [a.ravel() for a in np.meshgrid(np.arange(nn[0]), np.arange(nn[1]), np.arange(nn[2]), indexing='ij')]
    ncell = len(ci); h = np.stack([np.diff(ax[0])[ci], np.diff(ax[1])[cj], np.diff(ax[2])[ck]], 1); cvol = h.prod(1)
    org = np.stack([ax[0][ci], ax[1][cj], ax[2][ck]], 1)
    sj = np.array(list(itertools.product(range(m), repeat=3)))                                 # sub-cell offsets, index (j0*m+j1)*m+j2
    cbs = D.bin_cell[(m * ci)[:, None] + sj[None, :, 0], (m * cj)[:, None] + sj[None, :, 1], (m * ck)[:, None] + sj[None, :, 2]]   # (ncell, nsub) bins
    cws = 1.0 / (kref - P.edges[cbs]); assert (cws > 0).all(), 'kappa_ref below the layer maximum'
    cbq = cbs[:, qsub]; cwq = cws[:, qsub]; cbin = cbs.min(1)                                   # per quadrature point
    ldof = np.zeros((ncell, 32), dtype=np.int64)
    for a in range(8):
        nid = ((ci + ((a >> 2) & 1)) * (nn[1] + 1) + (cj + ((a >> 1) & 1))) * (nn[2] + 1) + (ck + (a & 1))
        for c in range(4): ldof[:, 4 * a + c] = 4 * nid + c
    lmap = fmap[ldof]
    # --- stiffness
    rows = []; cols = []; vals = []
    for c0 in range(0, ncell, 4000):
        sl = slice(c0, c0 + 4000)
        coef = (nG * cvol[sl])[:, None, None] / (h[sl][:, :, None] * h[sl][:, None, :])
        Ae = np.einsum('cs,cde,sdeab->cab', cws[sl], coef, Tde, optimize=True); lm = lmap[sl]
        m2 = (lm[:, :, None] >= 0) & (lm[:, None, :] >= 0)
        rows.append(np.broadcast_to(lm[:, :, None], Ae.shape)[m2]); cols.append(np.broadcast_to(lm[:, None, :], Ae.shape)[m2]); vals.append(Ae[m2])
    A = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(nfree, nfree))
    del rows, cols, vals
    t_asm = time.time() - t00; t0 = time.time()
    fac = cho_factor(A, order=cfg.get('chol_order', 'default')); t_fac = time.time() - t0; del A
    # --- loads
    chunk = max(1, int(cfg.get('chunk_gb', 1.0) * 1e9 / (nq * 4 * Nc * 8)))
    order = np.argsort(cbin, kind='stable')
    Xz = np.zeros((nfree + 1, Nc)); t0 = time.time()
    def cell_pts(cc): return (org[cc][:, None, :] + xi[None, :, :] * h[cc][:, None, :]).reshape(-1, 3)
    def Dvals(cc):
        Dv = np.zeros((len(cc) * nq, 4, Nc))
        eval_PsD(P, D, s, keep, off, cell_pts(cc), Dv)
        if usegam: Dv[:, 0, N] = 1.0
        return Dv
    for c0 in range(0, ncell, chunk):
        cc = order[c0:c0 + chunk]; Dv = Dvals(cc).reshape(len(cc), nq * 4, Nc)
        Bl = np.zeros((len(cc), 32, Nc))
        Dv *= np.repeat(cwq[cc], 4, axis=1)[:, :, None]
        for d in range(3): Bl += (nG * cvol[cc] / h[cc, d])[:, None, None] * (Mflat[d].T[None] @ Dv)
        r = lmap[cc].ravel(); ok = r >= 0; r = r[ok]; Bv = Bl.reshape(-1, Nc)[ok]
        u, inv = np.unique(r, return_inverse=True)
        Sm = sp.csr_matrix((np.ones(len(r)), (inv, np.arange(len(r)))), shape=(len(u), len(r)))
        Xz[u] += Sm @ Bv
    t_load = time.time() - t0; t0 = time.time()
    for j0 in range(0, Nc, 256): Xz[:nfree, j0:j0 + 256] = fac.solve(np.ascontiguousarray(Xz[:nfree, j0:j0 + 256]))
    t_solve = time.time() - t0; del fac; t0 = time.time()
    # --- binned Gram of k_j = P_s D_j - Dstar chi_j  (and of e_1 - Dstar chi_e)
    nbin = len(P.edges); Rb = np.zeros((nbin, Nc, Nc)); lz = np.where(lmap >= 0, lmap, nfree)
    nF = 0 if testF is None else testF(np.zeros((1, 3))).shape[2]
    FK = np.zeros((nF, Nc)); FFb = np.zeros((nbin, nF, nF))
    for c0 in range(0, ncell, chunk):
        cc = order[c0:c0 + chunk]; Kv = Dvals(cc).reshape(len(cc), nq * 4, Nc); Xl = Xz[lz[cc]]
        for d in range(3): Kv -= (1.0 / h[cc, d])[:, None, None] * (Bflat[d][None] @ Xl)
        w = np.repeat((nG * cvol[cc])[:, None] * wq[None, :], 4, axis=1).reshape(len(cc), nq * 4)
        rb = np.repeat(cbq[cc], 4, axis=1).ravel()                                             # bin of every row
        if nF: F0 = testF(cell_pts(cc)).reshape(-1, nF); Fv = F0 * w.reshape(-1, 1); FK += Fv.T @ Kv.reshape(-1, Nc)
        Kw = (Kv * np.sqrt(w)[:, :, None]).reshape(-1, Nc); del Kv
        ub = np.unique(rb)
        for b in ub:
            sel = slice(None) if len(ub) == 1 else np.where(rb == b)[0]
            Rb[b] += sla.blas.dsyrk(1.0, Kw[sel], trans=1)
            if nF: FFb[b] += Fv[sel].T @ F0[sel]
    for b in range(nbin): Rb[b] = np.triu(Rb[b]) + np.triu(Rb[b], 1).T
    t_gram = time.time() - t0; t0 = time.time()
    QS, QG = build_Q(P, D, s, keep, off); t_Q = time.time() - t0
    return dict(Rb=Rb, QS=QS, QG=QG, N=N, usegam=usegam, nfree=nfree, keep=keep, off=off, FK=FK, FFb=FFb,
                times=dict(asm=t_asm, fac=t_fac, load=t_load, solve=t_solve, gram=t_gram, Q=t_Q))

def gram_at(P, cr, k0):
    w = 1.0 / (k0 - P.edges); assert (w > 0).all()
    R = np.tensordot(w, cr['Rb'], 1); N = cr['N']
    if cr['usegam']: R = R[:N, :N] - np.outer(R[:N, N], R[:N, N]) / R[N, N]
    return R

def criterion(P, cr, k0, etas, delta=1e-10):
    """returns list over eta of (lambda_max of b -> Q(F b) with Rup = F F^T = R~ + delta I, eps)"""
    R = gram_at(P, cr, k0); d = np.sqrt(np.diag(R)); Rt = R / np.outer(d, d)
    L = np.linalg.cholesky(Rt + delta * np.eye(len(d)))
    cc = 1.0 / (k0 - P.edges[P.bin_cell.ravel()]); out = []; n = len(d)
    QSs = cr['QS'] * np.outer(d, d); QGs = cr['QG'] * np.outer(d, d); hasG = bool(QGs.any())
    if n > 1500:                                               # largest eigenvalue of L^T (QS + eta QG) L by Lanczos (operator form)
        from scipy.sparse.linalg import LinearOperator, eigsh
        for eta in etas:
            Qe = QSs + eta * QGs
            op = LinearOperator((n, n), matvec=lambda v: L.T @ (Qe @ (L @ v)), dtype=float)
            lam = eigsh(op, k=1, which='LA', tol=1e-9, ncv=40)[0][0]
            out.append((float(lam), float(((P.rhoA + P.rhoB / eta) * cc).max())))
            if not hasG: out = out * len(etas); break
        return out
    MS = L.T @ QSs @ L; MG = L.T @ QGs @ L
    for eta in etas:
        M = MS + eta * MG; lam = sla.eigh((M + M.T) / 2, eigvals_only=True, subset_by_index=[n - 1, n - 1])[0]
        out.append((float(lam), float(((P.rhoA + P.rhoB / eta) * cc).max())))
        if not hasG: out = out * len(etas); break
    return out

def class_kappa(P, cr, etas, tol=2e-4, kmax=0.9999):
    """smallest kappa0 (bisection) with min_eta (lambda + eps) <= 1, for the correctors stored in cr"""
    lo = P.edges[-1] + 1e-4; hi = kmax
    def best(k0):
        r = criterion(P, cr, k0, etas, delta=P.cfg.get('delta', 1e-10)); i = int(np.argmin([a + b for a, b in r])); return r[i] + (etas[i],)
    bh = best(hi)
    if bh[0] + bh[1] > 1: return float('nan'), bh
    bl = best(lo)
    if bl[0] + bl[1] <= 1: return lo, bl
    while hi - lo > tol:
        mid = (lo + hi) / 2; bm = best(mid)
        if bm[0] + bm[1] <= 1: hi = mid; bh = bm
        else: lo = mid
    return hi, bh

# =====================================================================================================
# 7. diagnostic: lower bound for any kappa0 that this multiplier / passive set can ever certify
# =====================================================================================================
def kappa_def(P, d, classes=((0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1))):
    """If the criterion passes with kappa0 then  int(h^2-|g|^2) + int_passive F^T (lam_max(W_T) I - W_T) F <= kappa0 |F|^2
    for all F in M_0.  Rayleigh quotients over global admissible polynomials of degree <= d (per symmetry class) give
    lower bounds: kpoly <= kappa(cube)  (no defect term)  and  kdef <= every certifiable kappa0.  Floating point."""
    B = Basis(d); nb = B.nb
    xg, wg = gauss01(d + 1); gp = np.array(list(itertools.product(range(d + 1), repeat=3)))
    V = B.ev(xg[gp]); w = wg[gp].prod(1) * 8
    Vt = V.transpose(0, 2, 1).reshape(-1, nb); w4 = np.repeat(w, 4)
    sgn = np.tile([1.0, -1, -1, -1], len(w))
    Nm = (Vt * w4[:, None]).T @ Vt; A0 = (Vt * (w4 * sgn)[:, None]).T @ Vt; mv = (V[:, :, 0] * w[:, None]).sum(0)
    bq, wq = tet_quad(d + 1); nq = len(wq); pas = np.where(P.passive)[0]; Df = np.zeros((nb, nb))
    Dm = P.lam[pas][:, None, None] * np.eye(4)[None] - P.W[pas]; modeB = getattr(P, 'modeB', False); W0 = np.diag([1.0, -1, -1, -1])
    for c0 in range(0, len(pas), 100):
        tt = pas[c0:c0 + 100]; x = np.einsum('qa,tad->tqd', bq, P.X[P.tets[tt]]).reshape(-1, 3)
        Vq = B.ev(x); ww = (P.vol[tt][:, None] * 6 * wq[None, :]).ravel() * 8
        if modeB:                                              # pointwise defect of W_res = W_T - s(x) W0
            Wr = np.repeat(P.W[tt], nq, axis=0) - (window_Phi(P, x) @ (P.wi / float(1 << P.qw)))[:, None, None] * W0[None]
            Dq = np.linalg.eigvalsh(Wr)[:, -1][:, None, None] * np.eye(4)[None] - Wr
        else: Dq = np.repeat(Dm[c0:c0 + 100], nq, axis=0)
        VW = np.einsum('nkc,ncd->nkd', Vq, Dq) * ww[:, None, None]
        Df += VW.transpose(0, 2, 1).reshape(-1, nb).T @ Vq.transpose(0, 2, 1).reshape(-1, nb)
    out = {}
    for s in classes:
        k = np.where((B.sig == np.array(s)).all(1))[0]; Tm = np.eye(nb)[k]
        if s == (1, 1, 1):
            j0 = [j for j in k if B.deg[j] == 0][0]
            Tm = np.array([np.eye(nb)[j] - (mv[j] / mv[j0]) * np.eye(nb)[j0] for j in k if j != j0])
        N_ = Tm @ Nm @ Tm.T; a0 = Tm @ A0 @ Tm.T; df = Tm @ Df @ Tm.T
        ev, U = np.linalg.eigh(N_); ok = ev > 1e-11 * ev.max(); Z = U[:, ok] / np.sqrt(ev[ok])
        out[s] = (float(np.linalg.eigvalsh(Z.T @ a0 @ Z)[-1]), float(np.linalg.eigvalsh(Z.T @ (a0 + df) @ Z)[-1]))
    return out

def scan_one(cfg):
    global T0
    try:
        P = setup(cfg, need_grid=False); pas = P.passive
        r = dict(name=cfg.get('name', ''), nsec=cfg['nsec'], nrings=len(cfg['rings']), nlayers=len(cfg['layers']), delta0=cfg.get('delta0', ''), mode=cfg.get('mode', 'A'),
                 nballs=len(getattr(P, 'C', [])), win_theta=cfg.get('win_theta', ''), win_mu=cfg.get('win_mu', ''),
                 rule=cfg.get('passive_rule', 'centroid'), wcore=cfg.get('wcore', 5.0), stage2=cfg.get('stage2', True),
                 cap_slack=cfg.get('cap_slack', 0.003), mu_act=cfg.get('mu_act', 0.0), ntets=len(P.tets), npassive=int(pas.sum()),
                 t1=P.sdp['t1'], status1=P.sdp['sdp_status1'], status2=P.sdp.get('sdp_status2', ''), layer_max=P.layer_max,
                 core_norm=P.core_norm, vol_passive=float(P.vol[pas].sum()),
                 lam_mean_passive=float((P.lam[pas] * P.vol[pas]).sum() / P.vol[pas].sum()),
                 vol_lam_gt_07=float(P.vol[pas][P.lam[pas] > 0.7].sum()), vol_lam_gt_05=float(P.vol[pas][P.lam[pas] > 0.5].sum()), vol_lam_gt_03=float(P.vol[pas][P.lam[pas] > 0.3].sum()),
                 sdp_time=P.sdp.get('sdp_time1', 0) + P.sdp.get('sdp_time2', 0), mkey=P.mkey)
        for d in cfg.get('kdef_deg', [6]):
            kd = kappa_def(P, d)
            for s, (kp, kdf) in kd.items(): r['kpoly%d_%d%d%d' % ((d,) + s)] = kp; r['kdef%d_%d%d%d' % ((d,) + s)] = kdf
            r['kdef%d_max' % d] = max(v[1] for v in kd.values())
        return r
    except Exception as e:
        import traceback; traceback.print_exc(); return dict(name=cfg.get('name', ''), error=repr(e))

def write_csv(fn, rows):
    keys = []
    for r in rows:
        for k in r:
            if k not in keys: keys.append(k)
    old = []
    if os.path.exists(fn):
        with open(fn) as f: old = list(csv.DictReader(f))
        for r in old:
            for k in r:
                if k not in keys: keys.append(k)
    with open(fn, 'w', newline='') as f:
        wr = csv.DictWriter(f, fieldnames=keys, quoting=csv.QUOTE_NONNUMERIC); wr.writeheader()
        for r in old + rows: wr.writerow(r)

# =====================================================================================================
# 8. driver
# =====================================================================================================
CLASSES4 = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)]
ETAS = [0.1, 0.3, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0, 256.0]
_G = {}
def _class_job(args):
    s, kref = args; P = _G['P']; D = _G['D']; t0 = time.time()
    cr = class_run(P, D, s, kref)
    etas = [P.absorb] if getattr(P, 'absorb', None) else P.cfg.get('etas', ETAS); dl = P.cfg.get('delta', 1e-10)
    k, b = class_kappa(P, cr, etas)
    out = dict(cls='%d%d%d' % tuple(s), N=int(cr['N']), dofs=int(cr['nfree']), kref=kref, kappa_s=k, lam=b[0], eps=b[1], eta=b[2],
               t_class=time.time() - t0, peak_gb=peak_gb())
    out.update({'t_' + a: v for a, v in cr['times'].items()})
    for kk in P.cfg.get('probe', []):                      # lambda, eps at prescribed kappa0 (for sensitivity tables)
        if kk > P.edges[-1]:
            r = criterion(P, cr, kk, etas, delta=dl); i = int(np.argmin([a + c for a, c in r]))
            out['lam@%g' % kk] = r[i][0]; out['eps@%g' % kk] = r[i][1]
    return out

def run_one(cfg):
    import multiprocessing as mp
    t0 = time.time(); P = setup(cfg); D = domain(P, (True, True, True)); _G['P'] = P; _G['D'] = D
    classes = [tuple(c) for c in cfg.get('classes', CLASSES4)]
    base = dict(name=cfg.get('name', ''), host=os.environ.get('LBB_HOST', '?'), arith='floating point', nsec=cfg['nsec'], nrings=len(cfg['rings']), mode=cfg.get('mode', 'A'),
                nlayers=len(cfg['layers']), delta0=cfg.get('delta0', float('nan')), rule=cfg.get('passive_rule', 'centroid'), wcore=cfg.get('wcore', 5.0),
                cap_slack=cfg.get('cap_slack', 0.003), mu_act=cfg.get('mu_act', 0.0), ntets=len(P.tets), npassive=int(P.passive.sum()),
                t1=P.sdp['t1'], layer_max=P.layer_max, core_norm=P.core_norm, p=cfg['p'], theta_max_cfg=cfg.get('theta_max', cfg.get('win_theta')), win_mu=cfg.get('win_mu', ''), Rfac=cfg.get('Rfac', 1.0),
                ncentres=len(P.C), theta_max=float(P.thG.max()), max_overlap=P.max_overlap, rhoA_max=float(P.rhoA.max()), rho_literal_max=P.rho_literal_max,
                npieces=len(P.cv['PA']), literal=bool(cfg.get('literal', False)), eta_pow=P.nu, wq=cfg.get('wq', 0), absorb_eta=cfg.get('absorb_eta', ''), nshell=cfg.get('nshell', 6), piece_gamma=cfg.get('piece_gamma', 0.7),
                grid=len(P.g) - 1, csub=P.csub, quad=cfg.get('quad', 3), psi_mu=cfg.get('psi_mu', 1), nbins=len(P.edges), bin_ratio=cfg.get('bin_ratio', 1.1),
                delta=cfg.get('delta', 1e-10), mkey=P.mkey, t_setup=time.time() - t0)
    kref = cfg.get('kref', 0.85); rows = []
    for it in range(1 + cfg.get('refine', 1)):
        kref = max(kref, P.edges[-1] + 2e-3)
        if cfg.get('class_procs', 4) > 1:
            with mp.get_context('fork').Pool(min(len(classes), cfg.get('class_procs', 4))) as pool:
                res = pool.map(_class_job, [(s, kref) for s in classes])
        else: res = [_class_job((s, kref)) for s in classes]
        ks = [r['kappa_s'] for r in res]; k0 = max(ks) if not any(np.isnan(ks)) else float('nan')
        for r in res: rows.append(dict(base, iter=it, **r))
        rows.append(dict(base, iter=it, cls='ALL', kref=kref, kappa_s=k0, N=max(r['N'] for r in res),
                         dofs=max(r['dofs'] for r in res), beta_lower=math.sqrt((1 - k0) / 2) if k0 < 1 else float('nan'),
                         t_class=time.time() - t0, peak_gb=max(r['peak_gb'] for r in res)))
        log('RESULT %s iter %d kref %.4f: kappa0 = %s  per class %s  N %s' % (cfg.get('name'), it, kref, k0,
            ['%.4f' % k for k in ks], [r['N'] for r in res]))
        if np.isnan(k0) or abs(k0 - kref) < cfg.get('refine_tol', 0.004): break
        kref = k0
    write_csv(cfg.get('csv', 'runs.csv'), rows)
    if cfg.get('save_npz'): save_cert_data(P, cfg, rows, cfg['save_npz'])
    return rows

def run_cfgs(cfgs):
    for cfg in cfgs:
        try: run_one(cfg)
        except Exception as e:
            import traceback; traceback.print_exc()
            write_csv(cfg.get('csv', 'runs.csv'), [dict(name=cfg.get('name', ''), host=os.environ.get('LBB_HOST', '?'), cls='ERROR', error=repr(e)[:300])])
    log('RUN_DONE')

def save_cert_data(P, cfg, rows, fn):
    summ = [r for r in rows if r['cls'] == 'ALL'][-1]; cl = [r for r in rows if r['cls'] != 'ALL' and r['iter'] == summ['iter']]
    desc = {
     'README': 'FLOATING-POINT PROTOTYPE DATA, NOT A CERTIFICATE. Octant [0,1]^3 of the cube (-1,1)^3; the cube vertex is (1,1,1), the centre is the origin. '
               'The full configuration is the image under the 8 coordinate reflections (m(Sx) = S m(x)); it is also invariant under coordinate permutations.',
     'vert_int': 'int64 (nv,3): mesh vertices, exact; coordinates = vert_int / 2**vert_q',
     'vert_q': 'int: dyadic exponent of the vertices', 'tets': 'int64 (nt,4): vertex indices of the tetrahedra of the octant',
     'm_int': 'int64 (nv,3): nodal values of the multiplier, exact; m = m_int / 2**m_q', 'm_q': 'int',
     'passive': 'bool (nt): True = passive cell (touches the boundary or is in the layer delta0), False = active',
     'piece_vert_int': 'int64 (np,4,3): the ACTIVE cells cut into pieces (sub-tetrahedra, longest-edge bisection); vertices = piece_vert_int / 2**piece_q; W on a piece = W of its parent tet',
     'piece_q': 'int', 'piece_parent': 'int64 (np): index (into tets) of the active tetrahedron containing the piece',
     'piece_centre': 'int64 (np): index of the Taylor centre of the piece', 'piece_shell': 'int64 (np): shell index k of the piece (piece lies in the closed ball B(a, shell_r[centre,k]))',
     'centres_int': 'int64 (nc,3): Taylor centres (closed octant), exact; centre = centres_int / 2**centres_q', 'centres_q': 'int',
     'R_int': "int64 (nc): outer radius R = R_int / 2**centres_q (open ball B(a,R) inside the cube); also the representer radius R' and the scaling of the basis",
     'shell_r_int': 'int64 (nc,K): shell radii r_k = shell_r_int / 2**r_q (decreasing in k); theta_k = r_k/R; containment checked in floating point only', 'r_q': 'int',
     'shell_s': 'float (nc,K): max spectral norm of W_T over the pieces of the shell (0 = empty shell); floating point',
     'eta_pow': 'float nu: eta_T = eta_class * theta_k^nu on the pieces of shell k',
     'p': 'int: Taylor degree', 'eta_class': 'float (4): eta used for the classes |s| = 0,1,2,3', 'kappa0': 'float: smallest passing kappa0 found (floating point)',
     'class_kappa': 'float (4): smallest passing kappa0 per class (0,0,0),(1,0,0),(1,1,0),(1,1,1)', 'psi_mu': 'int: psi(t) = (1-t^2)^psi_mu on the representer ball',
     'grid_int': 'int64 (n+1): breakpoints of the Cartesian corrector grid on [0,1]; x = grid_int / 2**grid_q', 'grid_q': 'int',
     'csub': 'int: every corrector cell is cut into csub^3 equal sub-cells; the weight c is constant on each sub-cell (weight grid, nw = csub*n)',
     'lam_cell': 'float (nw,nw,nw): max over multiplier cells meeting the weight-grid cell of lambda_max(W_T) (passive) or 0 (active); floating point',
     'lam_bin_edges': 'float: values to which lam_cell is rounded up; weight c = kappa0 - lam_bin_edges[bin_cell]', 'bin_cell': 'int (n,n,n)',
     'lam_tet': 'float (nt): lambda_max(W_T), floating point', 'snorm_tet': 'float (nt): spectral norm of W_T, floating point',
     'basis_monomials': 'int (nm,3): exponents of the monomials', 'basis_coef_int': 'float array of integers (nb,4,nm): exact integer coefficients of the admissible pairs P_j=(h,g1,g2,g3) in y=(x-a)/R',
     'basis_nu_num/den': 'int (nb): <P_j,P_j>_{S^2} = 4 pi nu_num/nu_den (exact); the functional l_j is the coefficient of P_j/sqrt(4 pi nu_j)',
     'basis_degree': 'int (nb)', 'basis_sigma': 'int (nb,3): parity class of P_j under the centred reflections',
     'config_json': 'the full configuration of the run'}
    qc = 16
    np.savez_compressed(fn, vert_int=P.Xi, vert_q=P.qv, tets=P.tets, m_int=P.mi, m_q=P.qm, passive=P.passive,
        piece_vert_int=P.cv['PI'], piece_q=P.cv['pq'], piece_parent=P.cv['PP'], piece_centre=P.cv['PA'], piece_shell=P.cv['psh'],
        centres_int=np.round(P.C * (1 << qc)).astype(np.int64), centres_q=qc, R_int=np.round(P.Rc * (1 << qc)).astype(np.int64),
        shell_r_int=np.round(P.cv['sh_r'] * (1 << cfg.get('qr', 12))).astype(np.int64), r_q=cfg.get('qr', 12), shell_s=P.cv['sh_s'], eta_pow=P.nu, p=cfg['p'],
        eta_class=np.array([r['eta'] for r in cl]), kappa0=summ['kappa_s'], class_kappa=np.array([r['kappa_s'] for r in cl]), psi_mu=P.mu,
        grid_int=P.gi, grid_q=P.qs, csub=P.csub, lam_cell=P.lam_cell, lam_bin_edges=P.edges, bin_cell=P.bin_cell, lam_tet=P.lam, snorm_tet=P.sn,
        basis_monomials=P.B.MLa, basis_coef_int=P.B.Cint, basis_nu_num=np.array([int(x.numerator) for x in P.B.nu], dtype=object).astype(np.int64),
        basis_nu_den=np.array([int(x.denominator) for x in P.B.nu], dtype=object).astype(np.int64), basis_degree=P.B.deg, basis_sigma=P.B.sig,
        config_json=json.dumps(cfg), description=json.dumps(desc))
    log('saved', fn)

# =====================================================================================================
# 9. self tests (floating point)
# =====================================================================================================
def selftest(cfg=None, out='selftest.json', over=None):
    res = {}
    cfg = cfg or dict(nsec=4, rings=[51 / 256, 102 / 256, 154 / 256, 205 / 256, 1], layers=[51 / 256, 102 / 256, 154 / 256, 205 / 256, 1],
                      delta0=0.25, p=1, grid=8, theta_max=0.95, cover_levels=[1, 2], quad=4, cache='.', piece_gamma=4.0, bin_ratio=1.6, bin_first=0.02)
    cfg.update(over or {}); P = setup(cfg); p = cfg['p']; B = P.B; log('selftest: centres', len(P.C), 'bins', len(P.edges)); assert len(P.C) * 8 * B.nb <= 4000
    # (1) basis: sphere orthonormality (numerical), dimension
    xg, wg = np.polynomial.legendre.leggauss(p + 2); ph = np.arange(4 * p + 8) * 2 * np.pi / (4 * p + 8)
    sp_ = np.array([[np.sqrt(1 - z * z) * np.cos(a), np.sqrt(1 - z * z) * np.sin(a), z] for z in xg for a in ph]); w = np.repeat(wg, len(ph)) * 2 * np.pi / len(ph)
    V = B.ev(sp_); res['basis_sphere_gram_err'] = float(np.abs(np.einsum('pjc,pkc,p->jk', V, V, w) - np.eye(B.nb)).max())
    # random admissible polynomial pairs of higher degree, expanded about an arbitrary point
    dF = p + 3; BF = Basis(dF); rng = np.random.default_rng(1); nF = 3
    assert np.allclose(BF.C[:B.nb, :, :len(B.ML)], B.C)
    x0 = np.array([0.3, -0.2, 0.45]); cf = rng.standard_normal((nF, BF.nb)) / (1 + BF.deg) ** 2
    def Fraw(x): return np.tensordot(BF.ev((x - x0) / 2), cf, axes=([1], [1]))            # (n,4,nF)
    def proj(x, s, red):
        G = [np.array(S) for S in itertools.product(*[((1, -1) if red[i] else (1,)) for i in range(3)])]; o = 0
        for S in G:
            v = Fraw(x * S); chi = np.prod([(-1.0) ** s[i] for i in range(3) if S[i] < 0])
            o = o + chi / len(G) * np.concatenate([np.prod(S) * v[:, :1], v[:, 1:] * S[None, :, None]], 1)
        return o
    g1, w1 = gauss01(dF + 2); gp = np.array(list(itertools.product(range(dF + 2), repeat=3))); gx = g1[gp] * 2 - 1; gw = w1[gp].prod(1) * 8
    for s, red in [((0, 0, 0), (True, True, True)), ((1, 0, 1), (True, True, True)), ((1, 1, 1), (True, True, True)), ((1, 1, 1), (False, False, False))]:
        tag = 's%d%d%d_%s' % (s + ('oct' if red[0] else 'full',)); D = domain(P, red)
        mean = (proj(gx, s, red)[:, 0, :] * gw[:, None]).sum(0) / 8
        def Fs(x, s=s, red=red, mean=mean):
            v = proj(x, s, red); v[:, 0, :] -= mean[None, :]; return v
        cr = class_run(P, D, s, 0.9, testF=Fs); keep, off = cr['keep'], cr['off']; N = cr['N']
        # exact Taylor coefficients by re-expansion (least squares on random points of the ball)
        lex = np.zeros((nF, N)); yb = rng.standard_normal((4000, 3)); yb *= (rng.random((4000, 1)) ** (1 / 3)) / np.linalg.norm(yb, axis=1)[:, None]
        Ab = BF.ev(yb).transpose(0, 2, 1).reshape(-1, BF.nb); fit = 0
        for ci, a in enumerate(D.C):
            Fv = Fs(a + D.Rc[ci] * yb).reshape(-1, nF); co, *_ = np.linalg.lstsq(Ab, Fv, rcond=None)
            fit = max(fit, np.abs(Ab @ co - Fv).max()); lex[:, off[ci]:off[ci + 1]] = co[keep[ci]].T
        err = np.abs(cr['FK'][:, :N] - lex).max(); res[tag + '_representer_identity_abs_err'] = float(err); res[tag + '_coeff_scale'] = float(np.abs(lex).max())
        res[tag + '_reexpansion_fit_err'] = float(fit); log(tag, 'representer identity err', err, 'N', N)
        if cr['usegam']: res[tag + '_int_F_dot_etilde'] = float(np.abs(cr['FK'][:, N]).max())
        # Bessel:  l^T Rup^-1 l <= |F|_c^2   and chain inequality of section 4/6 at kappa0 = 0.9
        k0 = 0.9; R = gram_at(P, cr, k0); nc2 = np.einsum('b,bff->f', k0 - P.edges, cr['FFb'])
        bes = np.array([lex[f] @ np.linalg.solve(R + 1e-12 * np.trace(R) / N * np.eye(N), lex[f]) for f in range(nF)])
        res[tag + '_bessel_ratio_max'] = float((bes / nc2).max())
        bq, wq = tet_quad(dF + 1); x = np.einsum('qa,tad->tqd', bq, D.TX).reshape(-1, 3); Fv = Fs(x)
        ww = (D.Tv[:, None] * 6 * wq[None, :]).ravel() * len(D.group)
        act = np.einsum('ncf,ncf->f', np.einsum('ncd,ndf->ncf', np.repeat(D.TW, len(wq), axis=0), Fv), Fv * ww[:, None, None])
        eta = 0.1; Ql = np.einsum('fi,ij,fj->f', lex, cr['QS'] + eta * cr['QG'], lex)
        eps = ((P.rhoA + P.rhoB / eta) / (k0 - P.edges[P.bin_cell.ravel()])).max()
        res[tag + '_chain_slack_min'] = float((Ql + eps * nc2 - act).min()); res[tag + '_chain_active_form'] = [float(v) for v in act]
        res[tag + '_taylor_remainder_ratio_max'] = float(((act - Ql) / (eps * nc2)).max())
        if not red[0]:
            # multiplier identity on the full cube: int (h^2-|g|^2) = sum_T int_T F^T W_T F  (all tets, incl. passive)
            Fg = Fs(gx); lhs = np.einsum('ncf,ncf->f', Fg * np.array([1.0, -1, -1, -1])[None, :, None], Fg * gw[:, None, None])
            grads, vol = tet_geom(P.X, P.tets); Dm = np.einsum('tai,taj->tij', (P.mi / float(1 << P.qm))[P.tets], grads); rhs = 0
            for S in itertools.product((1, -1), repeat=3):
                S = np.array(S); Wt = W_from_Dm(Dm * S[None, :, None] * S[None, None, :])
                x = np.einsum('qa,tad->tqd', bq, P.X[P.tets] * S).reshape(-1, 3); Fv = Fs(x)
                rhs = rhs + np.einsum('ncf,ncf->f', np.einsum('ncd,ndf->ncf', np.repeat(Wt, len(wq), axis=0), Fv), Fv * (vol[:, None] * 6 * wq[None, :]).ravel()[:, None, None])
            res['multiplier_identity_rel_err'] = float(np.abs(lhs - rhs).max() / np.abs(lhs).max())
    # (5) symmetry reduction: full cube without symmetry versus the 8 classes (same kappa0, eta)
    k0 = 0.9; eta = [0.1]; lam = {}
    for s in itertools.product((0, 1), repeat=3):
        cr = class_run(P, domain(P, (True, True, True)), s, 0.9); lam[s] = criterion(P, cr, k0, eta)[0][0]; log('class', s, lam[s])
    crf = class_run(P, domain(P, (False, False, False)), (1, 1, 1), 0.9); lf = criterion(P, crf, k0, eta)[0][0]
    res['sym_lambda_classes'] = {'%d%d%d' % s: v for s, v in lam.items()}; res['sym_lambda_full_cube'] = lf
    res['sym_full_minus_maxclass'] = lf - max(lam.values()); res['sym_N_full'] = int(crf['N'])
    res['sym_perm_spread'] = max(abs(lam[(1, 0, 0)] - lam[(0, 1, 0)]), abs(lam[(1, 0, 0)] - lam[(0, 0, 1)]), abs(lam[(1, 1, 0)] - lam[(0, 1, 1)]), abs(lam[(1, 1, 0)] - lam[(1, 0, 1)]))
    json.dump(res, open(out, 'w'), indent=1)
    for k, v in res.items(): log(k, v)
    return res

def selftestB(out='selftestB.json'):
    """variant B: window identity  sum_balls w_i int phi_i F^T W0 F = Q(l)  (exact for polynomial F of degree <= p), remainder bound for degree > p,
    and symmetry factors of Q (class form on the octant vs explicit sum over all balls of the cube)."""
    u = [51 / 256, 102 / 256, 154 / 256, 205 / 256, 1]; res = {}
    cfg = dict(mode='B', nsec=4, rings=u, layers=u, cache='.', balls=[dict(h=0.25, max=0.5)], win_theta=0.6, win_mu=2, stage2=True, p=2, grid=4)
    P = setupB(cfg); p = cfg['p']; rng = np.random.default_rng(3); W0 = np.array([1.0, -1, -1, -1])
    nr = 12; xr, wr = gauss01(nr); xz, wz = np.polynomial.legendre.leggauss(12); ph = np.arange(24) * 2 * np.pi / 24
    sp_ = np.array([[np.sqrt(1 - z * z) * np.cos(a), np.sqrt(1 - z * z) * np.sin(a), z] for z in xz for a in ph]); ws = np.repeat(wz, 24) * 2 * np.pi / 24
    yb = (xr[:, None, None] * sp_[None]).reshape(-1, 3); wb = (wr[:, None] * xr[:, None] ** 2 * ws[None]).ravel()          # unit ball rule
    for dF in (p, p + 3):
        BF = Basis(dF); x0 = np.array([0.3, -0.2, 0.45]); cf = rng.standard_normal((2, BF.nb)) / (1 + BF.deg) ** 2
        def Fraw(x): return np.tensordot(BF.ev((x - x0) / 2), cf, axes=([1], [1]))
        for s in [(0, 0, 0), (1, 1, 0), (1, 1, 1)]:
            G = [np.array(S) for S in itertools.product((1, -1), repeat=3)]
            def Fs(x):
                o = 0
                for S in G:
                    v = Fraw(x * S); chi = np.prod([(-1.0) ** s[i] for i in range(3) if S[i] < 0])
                    o = o + chi / 8 * np.concatenate([np.prod(S) * v[:, :1], v[:, 1:] * S[None, :, None]], 1)
                return o
            D = domainB(P, (True, True, True)); keep, off = class_funcs(P, D, s); QS, _ = build_Q_B(P, D, s, keep, off)
            lhs = np.zeros(2); rem = np.zeros(2); lex = np.zeros((2, off[-1])); Ab = BF.ev(yb).transpose(0, 2, 1).reshape(-1, BF.nb)
            for ci, a in enumerate(D.C):
                Fv = Fs(a + D.Rc[ci] * yb).reshape(-1, 2); co, *_ = np.linalg.lstsq(Ab, Fv, rcond=None); lex[:, off[ci]:off[ci + 1]] = co[keep[ci]].T
                for img in sorted(set(tuple(a * S) for S in G)):                       # explicit sum over all balls of the cube
                    Fb = Fs(np.array(img) + D.Rc[ci] * yb); Fi = Fs(np.array(img) + D.Rc[ci] * P.wth * yb)      # ball B(a,R) and window ball B(a, theta R)
                    phi = (1 - (yb ** 2).sum(1)) ** P.wmu
                    lhs += D.w[ci] * (P.wth * D.Rc[ci]) ** 3 * np.einsum('ncf,c,n->f', Fi ** 2, W0, wb * phi)
                    rem += D.w[ci] * P.tau * D.Rc[ci] ** 3 * np.einsum('ncf,n->f', Fb ** 2, wb)
            Ql = np.einsum('fi,ij,fj->f', lex, QS, lex); tag = 'B_deg%d_s%d%d%d' % ((dF,) + s)
            if dF == p: res[tag + '_window_identity_rel_err'] = float(np.abs(lhs - Ql).max() / np.abs(lhs).max())
            else: res[tag + '_remainder_ratio_max'] = float(((lhs - Ql) / rem).max())
    json.dump(res, open(out, 'w'), indent=1)
    for k, v in res.items(): log(k, v)
    return res

# =====================================================================================================
# main
# =====================================================================================================
def main():
    cmd = sys.argv[1]
    if cmd == 'scan':                       # multiplier study: python lbb3d.py scan cfgs.json out.csv nproc
        import multiprocessing as mp
        cfgs = json.load(open(sys.argv[2])); nproc = int(sys.argv[4])
        with mp.Pool(nproc) as pool:
            for r in pool.imap_unordered(scan_one, cfgs):
                r['host'] = os.environ.get('LBB_HOST', '?'); write_csv(sys.argv[3], [r]); log('done', r.get('name'), r.get('layer_max'), r.get('kdef8_max', r.get('kdef6_max')))
        log('SCAN_DONE')
    elif cmd == 'run':
        run_cfgs(json.load(open(sys.argv[2])))
    elif cmd == 'selftest':
        selftest(); selftest(out='selftest_csub2.json', over=dict(csub=2, quad=2)); selftestB(); log('SELFTEST_DONE')
    elif cmd == 'probe':                    # diagnostics: lambda/eps tables for given classes and kappa0 values
        for cfg in json.load(open(sys.argv[2])):
            P = setup(cfg); D = domain(P, (True, True, True)); out = {}
            for s in [tuple(c) for c in cfg.get('classes', CLASSES4)]:
                cr = class_run(P, D, s, cfg.get('kref', 0.85)); etas = [1e-9] + ([P.absorb] if getattr(P, 'absorb', None) else cfg.get('etas', ETAS))
                for k0 in cfg.get('probe', [0.85, 0.9, 0.95]):
                    r = criterion(P, cr, k0, etas, delta=cfg.get('delta', 1e-10))
                    log(cfg.get('name'), 'class', s, 'N', cr['N'], 'kappa0', k0, 'lam(eta->0)=%.4f' % r[0][0], ' '.join('eta=%g:lam=%.4f,eps=%.4f' % (e, a_, b_) for e, (a_, b_) in zip(etas[1:], r[1:])))
                    out['%s|%d%d%d|%g' % ((cfg.get('name'),) + s + (k0,))] = dict(etas=etas, lam=[x[0] for x in r], eps=[x[1] for x in r], N=int(cr['N']))
                    ib = 1 + int(np.argmin([a_ + b_ for a_, b_ in r[1:]]))
                    write_csv(cfg.get('csv', 'probes.csv'), [dict(kind='probe', name=cfg.get('name'), host=os.environ.get('LBB_HOST', '?'), arith='floating point', cls='%d%d%d' % s,
                        N=int(cr['N']), dofs=int(cr['nfree']), kappa0=k0, lam_eta0=r[0][0], eta=etas[ib], lam=r[ib][0], eps=r[ib][1], lam_plus_eps=r[ib][0] + r[ib][1],
                        p=cfg['p'], grid=len(P.g) - 1, csub=P.csub, quad=cfg.get('quad', 3), nsec=cfg['nsec'], delta0=cfg.get('delta0', ''), rule=cfg.get('passive_rule', 'centroid'),
                        stage2_obj=cfg.get('stage2_obj', 'vol'), cap_slack=cfg.get('cap_slack', 0.003), layer_max=P.layer_max, ncentres=len(P.C), theta_max=float(P.thG.max()),
                        absorb_eta=cfg.get('absorb_eta', ''), mode=cfg.get('mode', 'A'), t_class=sum(cr['times'].values()), peak_gb=peak_gb(), mkey=P.mkey)])
                log('times', cr['times'], 'peak GB', peak_gb())
            json.dump(out, open('probe_%s.json' % cfg.get('name'), 'w'))
        log('PROBE_DONE')


# #####################################################################################################
# SPECIFICATION v2  (matrix weight C = kappa0 I - W + Phi e0 e0^T, ball forms)   -- floating point prototype
# #####################################################################################################
# =====================================================================================================
# V2-1. scalar harmonic polynomials (h-coefficients only), exact rational construction, parity adapted
# =====================================================================================================
class HarmBasis:
    """Homogeneous harmonic polynomials up to degree p: 2d+1 per degree, definite parity in each coordinate,
    sphere-orthonormal (int_{S^2} Y_i Y_j = delta_ij).  C[j, mono] float; Cint, nu exact (Y = P / sqrt(4 pi nu))."""
    def __init__(self, p):
        self.p = p; self.ML = [e for k in range(p + 1) for e in monos(k)]; idx = {e: i for i, e in enumerate(self.ML)}; self.MLa = np.array(self.ML)
        C = []; Ci = []; deg = []; par = []; nu = []
        for d in range(p + 1):
            cnt = 0
            for pb in itertools.product((0, 1), repeat=3):
                unk = [e for e in monos(d) if all(e[i] % 2 == pb[i] for i in range(3))]
                if not unk: continue
                eqs = {}
                for col, e in enumerate(unk):
                    for i in range(3):
                        if e[i] >= 2:
                            e2 = tuple(e[j] - (2 if j == i else 0) for j in range(3)); eqs.setdefault(e2, {})
                            eqs[e2][col] = eqs[e2].get(col, Fraction(0)) + Fraction(e[i] * (e[i] - 1))
                ns = nullspace_frac(list(eqs.values()), len(unk))
                def ip(u, v): return sum((u[a] * v[b] * sph_mom(tuple(x + y for x, y in zip(unk[a], unk[b]))) for a in range(len(unk)) if u[a] != 0 for b in range(len(unk)) if v[b] != 0), Fraction(0))
                orth = []
                for v in ns:
                    for (u, n_) in orth:
                        f = ip(v, u) / n_; v = [x - f * y for x, y in zip(v, u)]
                    v = primitive(v); orth.append((v, ip(v, v)))
                for v, n_ in orth:
                    row = np.zeros(len(self.ML))
                    for a, e in enumerate(unk): row[idx[e]] = float(v[a])
                    Ci.append(row.copy()); C.append(row / math.sqrt(4 * math.pi * float(n_))); deg.append(d); par.append(pb); nu.append(n_); cnt += 1
            assert cnt == 2 * d + 1
        self.C = np.array(C); self.Cint = np.array(Ci); self.deg = np.array(deg); self.par = np.array(par); self.nu = nu; self.nb = len(deg)
    def mono(self, y):
        pw = [np.ones((y.shape[0], self.p + 1)) for _ in range(3)]
        for d in range(3):
            for k in range(1, self.p + 1): pw[d][:, k] = pw[d][:, k - 1] * y[:, d]
        return pw[0][:, self.MLa[:, 0]] * pw[1][:, self.MLa[:, 1]] * pw[2][:, self.MLa[:, 2]]
    def ev(self, y, keep=None):
        return self.mono(y) @ (self.C if keep is None else self.C[keep]).T

# =====================================================================================================
# V2-2. conical octant mesh with the alternating-diagonal polar section mesh of the vertex study (dyadic)
# =====================================================================================================
def polar_conical_mesh(nsec, nrad, rho0, layers, qa=10, qt=6):
    """Section = the three far faces x_f = 0 of the octant [0,1]^3 (cube vertex v = (1,1,1)); on each face the template of
    lbb3d_vertex.template_polar(diag='alt'): in-face coordinates (a,b) = (1 - x_{f+1}, 1 - x_{f+2}) with the trace of the cube
    edge at (0,0); rays b = a t_k (t_k = tan(k pi/(2 nsec)) rounded to 2^-qt), cut by the lines a = a_j (geometric radii from
    rho0 to 1, rounded to 2^-qa); fan triangles for a <= a_0, trapezoids split by alternating diagonals; mirrored in a <-> b.
    Radial layers as in conical_mesh (prisms split by an S3-invariant key).  Returns Xi, qv, tets."""
    F = Fraction; nh = nsec // 2; assert nsec % 2 == 0 and layers[-1] == 1
    tk = [F(round(math.tan(k * math.pi / (2 * nsec)) * 2 ** qt), 2 ** qt) for k in range(nh + 1)]; tk[nh] = F(1)
    aj = [F(max(1, round(rho0 ** (1 - j / nrad) * 2 ** qa)), 2 ** qa) for j in range(nrad + 1)]; aj[-1] = F(1)
    assert all(tk[i] < tk[i + 1] for i in range(nh)) and all(aj[i] < aj[i + 1] for i in range(nrad)), 'polar grid not strictly increasing: raise qa/qt'
    bid = {}; bkey = []; bco = []
    def bp(f, j, k, mir):
        if j < 0: ab = (F(0), F(0)); key = (0, 0)
        else:
            ab = (aj[j], aj[j] * tk[k]); key = (j + 1, k)
            if mir: ab = (ab[1], ab[0])
        y = [None] * 3; y[f] = F(0); y[(f + 1) % 3] = 1 - ab[0]; y[(f + 2) % 3] = 1 - ab[1]; y = tuple(y)
        if y not in bid: bid[y] = len(bco); bco.append(y); bkey.append(key)
        else: assert bkey[bid[y]] == key
        return bid[y]
    tris = []
    for f in range(3):
        for mir in (False, True):
            c0 = bp(f, -1, 0, mir)
            for k in range(nh): tris.append((c0, bp(f, 0, k, mir), bp(f, 0, k + 1, mir)))
            for j in range(nrad):
                for k in range(nh):
                    p00, p10, p11, p01 = bp(f, j, k, mir), bp(f, j + 1, k, mir), bp(f, j + 1, k + 1, mir), bp(f, j, k + 1, mir)
                    tris += [(p00, p10, p11), (p00, p11, p01)] if (j + k) % 2 == 0 else [(p00, p10, p01), (p10, p11, p01)]
    den = 1
    for y in bco:
        for t in layers:
            for x in y: den = max(den, (1 - t * (1 - x)).denominator)
    qv = den.bit_length() - 1; assert den == 1 << qv
    vid = {}; Xi = []
    def V(b, l):
        co = (den, den, den) if l == 0 else tuple(int((1 - layers[l - 1] * (1 - x)) * den) for x in bco[b])
        if co not in vid: vid[co] = len(Xi); Xi.append(co)
        return vid[co]
    tets = []
    for (a, b, c) in tris:
        tets.append((V(a, 0), V(a, 1), V(b, 1), V(c, 1)))
        a, b, c = sorted((a, b, c), key=lambda t: bkey[t])
        for l in range(2, len(layers) + 1):
            a0, b0, c0, a1, b1, c1 = V(a, l - 1), V(b, l - 1), V(c, l - 1), V(a, l), V(b, l), V(c, l)
            tets += [(a0, b0, c0, c1), (a0, b0, b1, c1), (a0, a1, b1, c1)]
    return np.array(Xi, dtype=np.int64), qv, np.array(tets, dtype=np.int64)

def tet_cell_pairs(X, tets, g, eps=1e-12):
    """(tet, cell) pairs whose closures meet (floating separating-axis test, conservative superset); cell index (i*n+j)*n+k"""
    n = len(g) - 1; P = X[tets]; PT = []; PC = []
    E = np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]); Fc = np.array([[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]]); U = np.eye(3)
    for t in range(len(tets)):
        p = P[t]; lo = p.min(0); hi = p.max(0)
        i0 = np.maximum(np.searchsorted(g, lo, 'right') - 1, 0); i1 = np.minimum(np.searchsorted(g, hi, 'left'), n); i1 = np.maximum(i1, i0 + 1)
        I, J, K = np.meshgrid(np.arange(i0[0], i1[0]), np.arange(i0[1], i1[1]), np.arange(i0[2], i1[2]), indexing='ij')
        I = I.ravel(); J = J.ravel(); K = K.ravel()
        if len(I) > 1:
            blo = np.stack([g[I], g[J], g[K]], 1); bhi = np.stack([g[I + 1], g[J + 1], g[K + 1]], 1)
            axes = [np.cross(p[f[1]] - p[f[0]], p[f[2]] - p[f[0]]) for f in Fc] + [np.cross(p[e[1]] - p[e[0]], u) for e in E for u in U]
            sep = np.zeros(len(I), bool)
            for L in axes:
                nL = np.abs(L).sum()
                if nL < 1e-14: continue
                tp = p @ L; a = blo * L; b = bhi * L
                sep |= (tp.max() < np.minimum(a, b).sum(1) - eps * nL) | (np.maximum(a, b).sum(1) < tp.min() - eps * nL)
            I, J, K = I[~sep], J[~sep], K[~sep]
        PT.append(np.full(len(I), t)); PC.append((I * n + J) * n + K)
    return np.concatenate(PT), np.concatenate(PC)

# =====================================================================================================
# V2-3. balls and the lower bound Phi_low of Phi = sum beta_k phi_k on Cartesian cells
# =====================================================================================================
def make_balls(cfg):
    """cfg['balls'] = list of families dict(h, max, [min], theta, [p], [q]): centres on the lattice h Z^3 of the closed octant with
    min <= max-coordinate <= max; R = 1 - max-coordinate, r = theta R rounded down to 2^-12; bump q = 0 (indicator) or 1 (1 - |x-a|^2/r^2);
    degree p.  Balls with the same sorted centre and parameters form one orbit (common beta) if permsym."""
    out = {}
    for fam, spec in enumerate(cfg['balls']):
        n = round(1 / spec['h'])
        for ijl in itertools.product(range(n), repeat=3):
            a = tuple(Fraction(x, n) for x in ijl); mx = max(a)
            if spec.get('min', 0) <= mx <= spec['max'] and a not in out:
                R = 1 - mx; r = Fraction(math.floor(float(spec['theta'] * R) * 4096), 4096)
                out[a] = (R, r, spec.get('p', cfg.get('p', 4)), spec.get('q', cfg.get('bump_q', 0)), fam)
    cl = sorted(out); ps = cfg.get('permsym', True)
    keys = [((tuple(sorted(a, reverse=True)) if ps else a), out[a][4]) for a in cl]; reps = sorted(set(keys))
    B = Pb(); B.C = np.array([[float(x) for x in a] for a in cl]); B.cfrac = cl
    B.R = np.array([float(out[a][0]) for a in cl]); B.r = np.array([float(out[a][1]) for a in cl]); B.rfrac = [out[a][1] for a in cl]
    B.p = np.array([out[a][2] for a in cl]); B.q = np.array([out[a][3] for a in cl]); B.orb = np.array([reps.index(k) for k in keys]); B.norb = len(reps)
    B.fam = np.array([out[a][4] for a in cl])
    return B

def ball_J(theta, q, d):
    """int_0^theta phihat(t) t^(2d+2) dt for phihat = 1 (q=0) or 1 - t^2/theta^2 (q=1)"""
    return theta ** (2 * d + 3) * (1.0 / (2 * d + 3) if q == 0 else 2.0 / ((2 * d + 3) * (2 * d + 5)))

def phi_low_rows(B, g):
    """For the cells of the Cartesian grid g (octant) and each of their 8 corners v:  row[c, v, orbit] =
    sum over the balls k of the orbit (all 8 reflections) that CONTAIN THE WHOLE CELL of phi_k(v).
    On such a cell every counted phi_k is concave (q=1) or constant (q=0) and the others are >= 0, hence
    inf_cell Phi >= min_v sum_orbits beta_orbit row[c, v, orbit]   (exact for dyadic data)."""
    n = len(g) - 1
    lo = np.stack(np.meshgrid(g[:-1], g[:-1], g[:-1], indexing='ij'), -1).reshape(-1, 3); hi = np.stack(np.meshgrid(g[1:], g[1:], g[1:], indexing='ij'), -1).reshape(-1, 3)
    corners = [np.where(np.array(bits)[None, :] == 1, hi, lo) for bits in itertools.product((0, 1), repeat=3)]
    rows = np.zeros((len(lo), 8, B.norb), dtype=np.float32 if len(lo) * 8 * B.norb > 2e8 else np.float64)
    for k in range(len(B.C)):
        for a in sorted(set(tuple(B.C[k] * np.array(S)) for S in itertools.product((1, -1), repeat=3))):
            a = np.array(a); dfar2 = (np.maximum(np.abs(lo - a), np.abs(hi - a)) ** 2).sum(1); ins = np.where(dfar2 <= B.r[k] ** 2)[0]
            if len(ins) == 0: continue
            for v in range(8):
                rows[ins, v, B.orb[k]] += 1.0 if B.q[k] == 0 else 1 - ((corners[v][ins] - a) ** 2).sum(1) / B.r[k] ** 2
    return rows

def rem_const(B, cfg):
    """remainder constant of ball k:  sum_{d>p} int phi_k h_d^2 <= rem_k ||h||^2_{B(a_k,R_k)};  'spec': theta^(2p+5);
    'bump': the sharper (2p+5) J_{p+1}(theta) of the actual window (flagged option)."""
    th = B.r / B.R
    return th ** (2 * B.p + 5) if cfg.get('remainder', 'spec') == 'spec' else np.array([(2 * B.p[k] + 5) * ball_J(th[k], B.q[k], B.p[k] + 1) for k in range(len(B.C))])

def rho_rows(B, g, rem, count=False):
    """rrow[c, orbit] = sum over the balls of the orbit (all reflections) whose big ball B(a_k,R_k) MEETS the closed cell c of rem_k:
    upper bound of the remainder density rho = sum_k beta_k rem_k 1_{B(a_k,R_k)} on the cell."""
    lo = np.stack(np.meshgrid(g[:-1], g[:-1], g[:-1], indexing='ij'), -1).reshape(-1, 3); hi = np.stack(np.meshgrid(g[1:], g[1:], g[1:], indexing='ij'), -1).reshape(-1, 3)
    out = np.zeros((len(lo), B.norb))
    for k in range(len(B.C)):
        for a in sorted(set(tuple(B.C[k] * np.array(S)) for S in itertools.product((1, -1), repeat=3))):
            a = np.array(a); hit = (np.maximum(np.maximum(lo - a, a - hi), 0) ** 2).sum(1) < B.R[k] ** 2
            out[hit, B.orb[k]] += 1.0 if count else rem[k]
    return out

def phi_avg_rows(B, g, ng=2):
    """avg[c, orbit] = cell average (ng^3 Gauss points) of the bumps of the orbit (all reflections); floating point, used for the loss objective/diagnostics only"""
    n = len(g) - 1; xg, wg = gauss01(ng); out = np.zeros((n ** 3, B.norb)); hc = np.diff(g)
    ax = [(g[:-1, None] + hc[:, None] * xg[None, :]).ravel() for _ in range(3)]; w1 = np.tile(wg, n)
    for k in range(len(B.C)):
        for a in sorted(set(tuple(B.C[k] * np.array(S)) for S in itertools.product((1, -1), repeat=3))):
            d = [(ax[i] - a[i]) ** 2 / B.r[k] ** 2 for i in range(3)]; idx = [np.where(d[i] < 1)[0] for i in range(3)]
            if min(len(i_) for i_ in idx) == 0: continue
            t2 = d[0][idx[0]][:, None, None] + d[1][idx[1]][None, :, None] + d[2][idx[2]][None, None, :]
            v = (t2 <= 1) * (1.0 if B.q[k] == 0 else 1 - t2) * w1[idx[0]][:, None, None] * w1[idx[1]][None, :, None] * w1[idx[2]][None, None, :]
            cell = ((idx[0] // ng)[:, None, None] * n + (idx[1] // ng)[None, :, None]) * n + (idx[2] // ng)[None, None, :]
            out[:, B.orb[k]] += np.bincount(cell.ravel(), weights=v.ravel(), minlength=n ** 3)
    return out

def phi_true(B, beta_orb, x):
    out = np.zeros(len(x))
    for k in range(len(B.C)):
        if beta_orb[B.orb[k]] == 0: continue
        for a in sorted(set(tuple(B.C[k] * np.array(S)) for S in itertools.product((1, -1), repeat=3))):
            t2 = ((x - np.array(a)) ** 2).sum(1) / B.r[k] ** 2
            out += beta_orb[B.orb[k]] * (t2 <= 1) * (1.0 if B.q[k] == 0 else 1 - t2)
    return out

# =====================================================================================================
# V2-4. joint SDP for the multiplier m and the ball weights beta  (C >= C_low >= c_floor I at the design kappa0)
# =====================================================================================================
def solve_design(P, cfg, pt, pc, rows, beta_fixed=None):
    """variables: m (free nodal parameters), beta_orbit >= 0, sigma_T (lower bound of Phi needed on tet T), tau_T.
       LMI per tet:   kappa0 I - W_T(m) + sigma_T e0 e0^T >= tau_T I,   c_floor <= tau_T <= tau_cap;
       rows:          sum_o beta_o row[c, v, o] >= sigma_T for every cell c meeting T and every corner v of c;
       objective:     maximise  sum_T vol_T tau_T - mu_beta * sum_o cost_o beta_o        (well conditioned C, few/light balls)."""
    import clarabel
    X = P.X; tets = P.tets; grads, vol = tet_geom(X, tets); nt = len(tets); B = P.balls; no = B.norb; k0 = cfg['kappa0_design']
    dm, nz = multiplier_dofs(P.Xi, P.qv, cfg.get('permsym', True))
    Wd = np.zeros((nt, 4, 3, 10))
    for a in range(4):
        for i in range(3):
            Dm = np.zeros((nt, 3, 3)); Dm[:, i, :] = grads[:, a, :]
            Wd[:, a, i] = svec(W_from_Dm(Dm) - W_from_Dm(np.zeros((1, 3, 3))))
    var = dm[tets]; tt, aa, ii = np.nonzero(var >= 0)
    # rows per tet: unique (cell, corner) rows of the cells meeting the tet
    absorb = cfg.get('rem_mode', 'eps') == 'absorb'; rrow = rho_rows(B, P.gs, rem_const(B, cfg)) if (absorb or cfg.get('eps_target')) else None
    rr = rows[pc].reshape(len(pc), 8, no).astype(np.float64)
    if absorb: rr = rr - rrow[pc][:, None, :]                                          # Phi_low - rho_up  (remainder absorbed in the weight)
    st = np.arange(nt); sig_idx = np.arange(nt); ns_ = nt                               # sigma_T <= Phi_low (- rho_up) on every cell meeting T
    smax = cfg.get('sigma_max', 4.0); cap = np.full(nt, smax)
    if beta_fixed is None:
        R_t = np.repeat(pt, 8); R_rows = rr.reshape(-1, no)
        key = np.concatenate([R_t[:, None].astype(np.float64), np.round(R_rows, 9)], axis=1)
        _, ui = np.unique(key, axis=0, return_index=True); R_t = R_t[ui]; R_rows = R_rows[ui]; nrow = len(R_t)
    else:                                                                               # polish: beta fixed (rounded), only m, sigma, tau, t are optimised
        np.minimum.at(cap, pt, (rr @ beta_fixed).min(1)); R_t = np.zeros(0, dtype=np.int64); R_rows = np.zeros((0, no)); nrow = 0
    nvar = nz + no + ns_ + nt + 1; oz, ob, os_, ot = 0, nz, nz + no, nz + no + ns_; otm = nvar - 1     # last variable: t <= tau_T for all T
    W0 = svec(np.diag([1.0, -1, -1, -1])); I4 = svec(np.eye(4))
    Rr = []; Cc = []; Vv = []; bb = []; cones = []; row = 0
    rws = (row + 10 * tt)[:, None] + np.arange(10)[None, :]                             # LMI: s = k0 I - W0 - sum z W^k + sigma E00 - tau I
    Rr.append(rws.ravel()); Cc.append(np.repeat(var[tt, aa, ii][:, None], 10, 1).ravel()); Vv.append(Wd[tt, aa, ii].ravel())
    Rr.append(row + 10 * st); Cc.append(os_ + np.arange(ns_)); Vv.append(-np.ones(ns_))
    d_rows = (row + 10 * np.arange(nt))[:, None] + np.array([0, 2, 5, 9])[None, :]
    Rr.append(d_rows.ravel()); Cc.append(np.repeat(ot + np.arange(nt), 4)); Vv.append(np.ones(4 * nt))
    bb.append(np.tile(k0 * I4 - W0, nt)); cones += [clarabel.PSDTriangleConeT(4)] * nt; row += 10 * nt
    nzr, nzo = np.nonzero(R_rows)                                                        # rows: s = sum beta row - sigma_T >= 0
    Rr.append(row + nzr); Cc.append(ob + nzo); Vv.append(-R_rows[nzr, nzo].astype(np.float64))
    Rr.append(row + np.arange(nrow)); Cc.append(os_ + sig_idx[R_t]); Vv.append(np.ones(nrow)); bb.append(np.zeros(nrow)); row += nrow
    cf = cfg.get('c_floor', 0.01); tc = cfg.get('tau_cap', 0.5); bmax = cfg.get('beta_max', 2.0)
    Rr.append(row + np.arange(nt)); Cc.append(ot + np.arange(nt)); Vv.append(-np.ones(nt)); bb.append(np.full(nt, -cf)); row += nt          # tau >= c_floor
    Rr.append(row + np.arange(nt)); Cc.append(ot + np.arange(nt)); Vv.append(np.ones(nt)); bb.append(np.full(nt, tc)); row += nt           # tau <= tau_cap
    Rr.append(row + np.arange(no)); Cc.append(ob + np.arange(no)); Vv.append(-np.ones(no)); bb.append(np.zeros(no)); row += no              # beta >= 0
    Rr.append(row + np.arange(no)); Cc.append(ob + np.arange(no)); Vv.append(np.ones(no)); bb.append(np.full(no, bmax)); row += no          # beta <= beta_max
    Rr.append(row + np.arange(ns_)); Cc.append(os_ + np.arange(ns_)); Vv.append(np.ones(ns_)); bb.append(cap); row += ns_                   # sigma <= sigma_max (polish: <= Phi_low of the fixed beta)
    Rr.append(row + np.arange(nt)); Cc.append(ot + np.arange(nt)); Vv.append(-np.ones(nt)); Rr.append(row + np.arange(nt)); Cc.append(np.full(nt, otm)); Vv.append(np.ones(nt)); bb.append(np.zeros(nt)); row += nt   # tau_T >= t
    nex = nt
    if cfg.get('eps_target') and not absorb:                                            # eps_target * tau_T >= rho_up(cell)  =>  rho (C_low^-1)_00 <= eps_target
        key = np.concatenate([pt[:, None].astype(np.float64), np.round(rrow[pc], 12)], axis=1); _, ui = np.unique(key, axis=0, return_index=True)
        E_t = pt[ui]; E_rows = rrow[pc[ui]]; nex += len(ui); nzr, nzo = np.nonzero(E_rows)
        Rr.append(row + nzr); Cc.append(ob + nzo); Vv.append(E_rows[nzr, nzo])
        Rr.append(row + np.arange(len(ui))); Cc.append(ot + E_t); Vv.append(-np.full(len(ui), cfg['eps_target'])); bb.append(np.zeros(len(ui))); row += len(ui)
    cones.append(clarabel.NonnegativeConeT(nrow + 2 * nt + 2 * no + ns_ + nex))
    wn = cfg.get('wnorm_max')
    if wn:                                                                              # optional: -W_T <= wnorm_max I (keeps C bounded)
        rws = (row + 10 * tt)[:, None] + np.arange(10)[None, :]
        Rr.append(rws.ravel()); Cc.append(np.repeat(var[tt, aa, ii][:, None], 10, 1).ravel()); Vv.append(-Wd[tt, aa, ii].ravel())
        bb.append(np.tile(wn * I4 + W0, nt)); cones += [clarabel.PSDTriangleConeT(4)] * nt; row += 10 * nt
    q = np.zeros(nvar); q[ot:ot + nt] = -vol / vol.sum(); q[otm] = -(cfg.get('mu_t', 5.0) if beta_fixed is None else cfg.get('mu_t_polish', 50.0))
    cost = np.zeros(no)
    for k in range(len(B.C)): cost[B.orb[k]] += (B.p[k] + 1) ** 2 / 2.0 ** int((B.C[k] == 0).sum())
    q[ob:ob + no] = cfg.get('mu_beta', 1e-4) * cost / cost.max()
    if beta_fixed is not None: q[ob:ob + no] = 0.0
    elif cfg.get('mu_loss'):                                                              # loss density Phi - Phi_low (+ rho) <= sum_o beta_o L_o  (linear upper bound, octant mean)
        Lo = (phi_avg_rows(B, P.gs) - rows.min(1)).mean(0) + (rrow.mean(0) if absorb else 0.0); q[ob:ob + no] += cfg['mu_loss'] * Lo
    A = sp.csc_matrix((np.concatenate(Vv), (np.concatenate(Rr), np.concatenate(Cc))), shape=(row, nvar))
    stg = clarabel.DefaultSettings(); stg.verbose = False; stg.max_iter = cfg.get('sdp_iter', 200)
    t0 = time.time(); sol = clarabel.DefaultSolver(sp.csc_matrix((nvar, nvar)), q, A, np.concatenate(bb), cones, stg).solve(); x = np.array(sol.x)
    info = dict(sdp_status=str(sol.status), sdp_obj=float(sol.obj_val), sdp_time=time.time() - t0, sdp_rows=int(nrow), sdp_lmis=int(nt), nz=int(nz), n_sigma=int(ns_),
                tau_mean=float((x[ot:ot + nt] * vol).sum() / vol.sum()), tau_min=float(x[ot:ot + nt].min()), t_min=float(x[otm]))
    qm = cfg.get('qm', 20); zi = np.round(x[:nz] * (1 << qm)).astype(np.int64)
    mi = np.zeros((len(P.Xi), 3), dtype=np.int64); msk = dm >= 0; mi[msk] = zi[dm[msk]]
    qb = cfg.get('qb', 10); bi = np.round(x[ob:ob + no] * (1 << qb)).astype(np.int64); bi[bi < cfg.get('beta_drop', 0.02) * (1 << qb)] = 0
    return mi, qm, bi, qb, info

# =====================================================================================================
# V2-5. setup: mesh, balls, design SDP, matrix weight C_low on (tetrahedron x weight cell) pieces
# =====================================================================================================
DESIGN_KEYS = ['nsec', 'nrad', 'rho0', 'layers', 'qa', 'qt', 'balls', 'p', 'bump_q', 'permsym', 'kappa0_design', 'c_floor', 'tau_cap', 'beta_max', 'sigma_max',
               'wnorm_max', 'mu_beta', 'qm', 'qb', 'beta_drop', 'sdp_grid', 'grid', 'sdp_iter', 'rem_mode', 'eps_target', 'remainder', 'mu_t']
DESIGN_KEYS_NEW = ['mu_loss', 'polish', 'mu_t_polish']            # later additions: enter the cache key only when set (keeps earlier cache files valid)

def dyadic_grid(n):
    assert n & (n - 1) == 0, 'grid sizes must be powers of two (dyadic grid lines)'
    return np.arange(n + 1) / float(n)

def setup_v2(cfg, need_eval=True):
    P = Pb(); P.cfg = cfg; P.k0d = cfg['kappa0_design']; t0 = time.time()
    Xi, qv, tets = polar_conical_mesh(cfg['nsec'], cfg['nrad'], cfg['rho0'], frac_list(cfg['layers']), cfg.get('qa', 10), cfg.get('qt', 6))
    X = Xi / float(1 << qv); grads, vol = tet_geom(X, tets); assert abs(vol.sum() - 1) < 1e-10
    P.Xi, P.qv, P.X, P.tets, P.vol = Xi, qv, X, tets, vol
    if cfg.get('permsym', True): assert mesh_perm_check(Xi, tets), 'mesh not permutation invariant'
    P.balls = B = make_balls(cfg); n = cfg['grid']; P.g = dyadic_grid(n); P.csub = m = cfg.get('csub', 1); P.gw = dyadic_grid(n * m); gs = dyadic_grid(cfg.get('sdp_grid', n)); P.gs = gs
    kd = {k: cfg.get(k) for k in DESIGN_KEYS}; kd.update({k: cfg[k] for k in DESIGN_KEYS_NEW if cfg.get(k) is not None})
    key = hashlib.md5(json.dumps(kd, sort_keys=True).encode()).hexdigest()[:12]; P.mkey = 'v2' + key
    fn = os.path.join(cfg.get('cache', '.'), 'design_%s.npz' % key)
    if os.path.exists(fn):
        d = np.load(fn, allow_pickle=True); mi = d['mi']; qm = int(d['qm']); bi = d['bi']; qb = int(d['qb']); info = json.loads(str(d['info']))
    else:
        pt, pc = tet_cell_pairs(X, tets, gs); rows = phi_low_rows(B, gs)
        log('design SDP: %d tets, %d ball orbits (%d balls), %d (tet,cell) pairs on the %d^3 grid' % (len(tets), B.norb, len(B.C), len(pt), len(gs) - 1))
        mi, qm, bi, qb, info = solve_design(P, cfg, pt, pc, rows); info['sdp_pairs'] = int(len(pt))
        if cfg.get('polish') and bi.max() > 0:
            mi, qm, _, _, i2 = solve_design(P, cfg, pt, pc, rows, beta_fixed=bi / float(1 << qb))
            info.update(polish_status=i2['sdp_status'], polish_time=i2['sdp_time'], tau_min_stage1=info['tau_min'], tau_min=i2['tau_min'], tau_mean=i2['tau_mean'], t_min=i2['t_min'])
        del rows
        np.savez(fn, mi=mi, qm=qm, bi=bi, qb=qb, info=json.dumps(info))
    P.mi, P.qm, P.bi, P.qb, P.sdp = mi, qm, bi, qb, info; bo = bi / float(1 << qb); P.beta_orb = bo; P.beta = bo[B.orb]
    P.W = W_of_m(grads, tets, mi / float(1 << qm)); P.Wnorm = float(np.abs(np.linalg.eigvalsh(P.W)).max()); P.lamW_max = float(np.linalg.eigvalsh(P.W)[:, -1].max())
    act = P.beta > 0; P.nballs = int(act.sum())
    P.pmax = int(B.p[act].max()) if act.any() else 0; P.HB = HarmBasis(P.pmax); P.mu = cfg.get('psi_mu', 1)
    P.Ik = np.array([0.5 * betafn(k + 1.5, P.mu + 1) for k in range(P.pmax + 1)])
    # ---- C_low at the design kappa0 on every (tet, weight cell) pair:  kappa0 I - W_T + Phi_low(cell) e0 e0^T
    gw = P.gw; nw = len(gw) - 1
    Phl = np.zeros(nw ** 3)
    for c0 in range(0, 1):
        rows_w = phi_low_rows(B, gw); Phl = (rows_w @ bo.astype(rows_w.dtype)).min(1).astype(np.float64); del rows_w
    rem = rem_const(B, cfg); P.rem = rem; act_orb = (bo > 0).astype(np.float64)
    rho = rho_rows(B, gw, rem) @ bo; P.rho_cell = rho; P.max_overlap = int((rho_rows(B, gw, rem, count=True) @ act_orb).max())
    P.absorb = cfg.get('rem_mode', 'eps') == 'absorb'
    if nw <= 64: Pav = phi_avg_rows(B, gw) @ bo; P.Phi_mean = float(Pav.mean()); P.loss_box = float((Pav - Phl).mean()); P.loss_rho = float(rho.mean()); del Pav
    else: P.Phi_mean = P.loss_box = P.loss_rho = float('nan')
    if P.absorb: Phl = Phl - rho                                                        # C_low := C_low - rho e0 e0^T, criterion lam_max(G) <= 1 (eps = 0)
    P.Phi_low = Phl
    ptw, pcw = tet_cell_pairs(X, tets, gw)
    Cd = P.k0d * np.eye(4)[None] - P.W[ptw]; Cd[:, 0, 0] += Phl[pcw]
    lam, V = np.linalg.eigh(Cd); del Cd
    P.lam_min_design = float(lam.min()); P.kappa_pd_limit = P.k0d - P.lam_min_design
    im = int(np.argmin(lam[:, 0])); xc = X[tets[ptw[im]]].mean(0); P.mineig_at = 'tet centroid (%.3f %.3f %.3f) dist to vertex %.3f, Phi_low %.3f' % (xc[0], xc[1], xc[2], float(np.linalg.norm(1 - xc)), Phl[pcw[im]])
    zs = [('tip r<1/8', 0, 0.125), ('1/8<r<1/2', 0.125, 0.5), ('r>1/2', 0.5, 9)]; rc = (1 - X[tets].mean(1)).max(1)[ptw]            # r = max-norm distance of the tet centroid to the cube vertex
    P.mineig_zones = '; '.join('%s: %.4f' % (nm, lam[(rc >= a_) & (rc < b_), 0].min()) for nm, a_, b_ in zs if ((rc >= a_) & (rc < b_)).any())
    e0 = lam.min() - 1e-9; s0 = cfg.get('bin_first', 0.02); r_ = cfg.get('bin_ratio', 1.15); edges = [e0]; k = 1
    while edges[-1] <= lam.max(): edges.append(e0 + s0 * (r_ ** k - 1)); k += 1
    P.edges = np.array(edges); P.plam = lam                                             # interpolation nodes for 1/(lambda + kappa0 - kappa0_design), exact eigenvalues
    P.pV = V; P.v0sq = V[:, 0, :] ** 2; P.pt = ptw; P.pc = pcw
    order = np.lexsort((-vol[ptw], pcw)); P.corder = order; P.cptr = np.searchsorted(pcw[order], np.arange(nw ** 3 + 1), 'left')
    M = np.concatenate([np.ones((len(tets), 4, 1)), X[tets]], axis=2); P.Mi = np.linalg.inv(M)
    P.pair_rho = np.zeros(len(pcw)) if P.absorb else rho[pcw]
    log('v2 setup: %d tets, %d balls with beta > 0 (of %d), SDP %s, min eig C_low(design %.4f) = %.4f (PD for kappa0 > %.5f), max lam(W) = %.4f, |W|max = %.2f, %d pairs on %d^3 weight cells, %d bins, Phi_low max %.3f, %.0f s' %
        (len(tets), P.nballs, len(B.C), info['sdp_status'], P.k0d, P.lam_min_design, P.kappa_pd_limit, P.lamW_max, P.Wnorm, len(ptw), nw, len(P.edges), Phl.max(), time.time() - t0))
    return P

def locate(P, xa):
    """pair index (tet x weight cell) of points of the closed octant"""
    nw = len(P.gw) - 1; ijk = np.clip(np.searchsorted(P.gw, xa, 'right') - 1, 0, nw - 1); cell = (ijk[:, 0] * nw + ijk[:, 1]) * nw + ijk[:, 2]
    out = -np.ones(len(xa), dtype=np.int64); best = np.full(len(xa), -np.inf); bestp = np.zeros(len(xa), dtype=np.int64)
    cnt = P.cptr[cell + 1] - P.cptr[cell]; rem = np.arange(len(xa)); r = 0; x1 = np.concatenate([np.ones((len(xa), 1)), xa], 1)
    while len(rem):
        act = rem[cnt[rem] > r]
        if len(act) == 0: break
        pr = P.corder[P.cptr[cell[act]] + r]; lam = np.einsum('nj,nja->na', x1[act], P.Mi[P.pt[pr]]); mn = lam.min(1); ok = mn >= -1e-10
        upd = mn > best[act]; best[act[upd]] = mn[upd]; bestp[act[upd]] = pr[upd]
        out[act[ok]] = pr[ok]; rem = act[~ok]; r += 1
    miss = out < 0; out[miss] = bestp[miss]
    return out

def domain_v2(P, red):
    D = Pb(); D.red = red; B = P.balls
    D.group = [np.array(S) for S in itertools.product(*[((1, -1) if red[i] else (1,)) for i in range(3)])]
    copies = [np.array(S) for S in itertools.product(*[((1,) if red[i] else (1, -1)) for i in range(3)])]
    seen = {}; 
    for S in copies:
        for k in np.where(P.beta > 0)[0]: seen.setdefault(tuple(B.C[k] * S), k)
    D.C = np.array(list(seen.keys())).reshape(-1, 3); D.k = np.array(list(seen.values()), dtype=np.int64)
    f = P.cfg.get('fe_coarsen', 1); gf = P.g[::f]; D.msub = P.csub * f                # FE grid may be coarser than the design grid (sub-cell quadrature)
    D.ax = [gf if red[i] else np.r_[-gf[::-1][:-1], gf] for i in range(3)]
    return D

def funcs_v2(P, D, s):
    """kept harmonic polynomials per ball (degree <= p_k; on a symmetry plane only the parity of h in class s), offsets, scaling sqrt(mult beta R^3 J_d)"""
    HB = P.HB; B = P.balls; keep = []; off = [0]; scale = []
    for a, k in zip(D.C, D.k):
        kk = HB.deg <= min(B.p[k], P.cfg.get('p_eval', 99))          # p_eval < p_k: SCREENING ONLY (subset of the functionals; the remainder still assumes p_k)
        for i in range(3):
            if D.red[i] and a[i] == 0: kk &= HB.par[:, i] == 1 - s[i]
        kk = np.where(kk)[0]; keep.append(kk); off.append(off[-1] + len(kk))
        mult = 2 ** sum(1 for i in range(3) if D.red[i] and a[i] != 0)
        scale += [math.sqrt(mult * P.beta[k] * B.R[k] ** 3 * ball_J(B.r[k] / B.R[k], B.q[k], d)) for d in HB.deg[kk]]
    return keep, np.array(off), np.array(scale)

def eval_PsD_h(P, D, s, keep, off, pts, out):
    """adds the h-component of the class-projected representers psi Y_j / (R^3 I_d) to out (n, >= N)"""
    nG = len(D.group); B = P.balls
    for ci, (a, k) in enumerate(zip(D.C, D.k)):
        if len(keep[ci]) == 0: continue
        Rp = B.R[k]; nrm = Rp ** 3 * P.Ik[P.HB.deg[keep[ci]]]
        for S in D.group:
            y = (pts * S - a) / Rp; r2 = (y * y).sum(1); msk = r2 < 1
            if not msk.any(): continue
            chi = np.prod([(-1) ** s[i] for i in range(3) if S[i] < 0]) if (S < 0).any() else 1.0
            f = (chi * np.prod(S) / nG) * ((1 - r2[msk]) ** P.mu)[:, None] / nrm[None, :]
            out[msk, off[ci]:off[ci + 1]] += f * P.HB.ev(y[msk], keep[ci])

# =====================================================================================================
# V2-6. correctors (Q1, Cartesian) with the matrix weight C_low^-1, Gram matrices binned by the eigenvalues of C_low
# =====================================================================================================
def class_run_v2(P, D, s, kref, testF=None, klist=None):
    from sksparse.cholmod import cho_factor
    cfg = P.cfg; t00 = time.time(); nG = len(D.group); red = D.red
    keep, off, scale = funcs_v2(P, D, s); N = int(off[-1]); usegam = all(s[i] == 1 for i in range(3) if red[i]); Nc = N + (1 if usegam else 0)
    ax = D.ax; nn = [len(a) - 1 for a in ax]; q = cfg.get('quad', 2); m = D.msub
    xi, wq, qsub, Bd = q1_ref(q, m); nq = len(wq)
    nnode = (nn[0] + 1) * (nn[1] + 1) * (nn[2] + 1)
    I, J, K = np.meshgrid(np.arange(nn[0] + 1), np.arange(nn[1] + 1), np.arange(nn[2] + 1), indexing='ij'); idx = [I.ravel(), J.ravel(), K.ravel()]
    fixed = np.zeros((nnode, 4), bool)
    for i in range(3):
        fixed[idx[i] == nn[i]] = True
        if red[i]:
            on = idx[i] == 0
            for j in range(3):
                if (s[i] + (1 if i == j else 0)) % 2 == 0: fixed[on, j] = True
            if s[i] == 1: fixed[on, 3] = True
        else: fixed[idx[i] == 0] = True
    fmap = -np.ones(nnode * 4, dtype=np.int64); fr = ~fixed.ravel(); nfree = int(fr.sum()); fmap[fr] = np.arange(nfree)
    ci, cj, ck = [a.ravel() for a in np.meshgrid(np.arange(nn[0]), np.arange(nn[1]), np.arange(nn[2]), indexing='ij')]
    ncell = len(ci); h = np.stack([np.diff(ax[0])[ci], np.diff(ax[1])[cj], np.diff(ax[2])[ck]], 1); cvol = h.prod(1); org = np.stack([ax[0][ci], ax[1][cj], ax[2][ck]], 1)
    ldof = np.zeros((ncell, 32), dtype=np.int64)
    for a in range(8):
        nid = ((ci + ((a >> 2) & 1)) * (nn[1] + 1) + (cj + ((a >> 1) & 1))) * (nn[2] + 1) + (ck + (a & 1))
        for c in range(4): ldof[:, 4 * a + c] = 4 * nid + c
    lmap = fmap[ldof]; lz = np.where(lmap >= 0, lmap, nfree)
    def cell_pts(cc): return (org[cc][:, None, :] + xi[None, :, :] * h[cc][:, None, :]).reshape(-1, 3)
    # ---- C_low at every quadrature point (reflected for points outside the octant).  Composite Gauss points with two equal coordinates lie ON the
    #      diagonal mesh planes where W jumps: every point is located at 6 symmetric perturbations (weights 1/6); points off the planes get one pair.
    plam = np.zeros((ncell, nq, 4)); pV = np.zeros((ncell, nq, 4, 4)); frac0 = np.ones((ncell, nq)); ex = []
    pert = 1e-7 * np.array(list(itertools.permutations((1.0, 0.0, -1.0))))
    def refl(pr, S):
        V = P.pV[pr].copy(); V[:, 0, :] *= S.prod(1)[:, None]; V[:, 1:, :] *= S[:, :, None]; return V
    for c0 in range(0, ncell, 4096):
        cc = np.arange(c0, min(ncell, c0 + 4096)); pts = cell_pts(cc); S = np.where(pts < 0, -1.0, 1.0); ap = np.abs(pts)
        tie = (np.abs(ap[:, 0] - ap[:, 1]) < 1e-9) | (np.abs(ap[:, 0] - ap[:, 2]) < 1e-9) | (np.abs(ap[:, 1] - ap[:, 2]) < 1e-9)
        pr = locate(P, ap); ti = np.where(tie)[0]; f0 = np.ones(len(pts))
        if len(ti):
            pr6 = np.stack([locate(P, np.clip(ap[ti] + d[None, :], 0, 1)) for d in pert], 1); pr[ti] = pr6[:, 0]; f0[ti] = (pr6 == pr6[:, :1]).sum(1) / 6.0
            for j in range(1, 6):
                new = (pr6[:, j:j + 1] != pr6[:, :j]).all(1); sel = np.where(new)[0]
                if len(sel): ex.append((c0 * nq + ti[sel], pr6[sel, j], (pr6[sel] == pr6[sel, j:j + 1]).sum(1) / 6.0, S[ti[sel]]))
        plam[cc] = P.plam[pr].reshape(len(cc), nq, 4); pV[cc] = refl(pr, S).reshape(len(cc), nq, 4, 4); frac0[cc] = f0.reshape(len(cc), nq)
    ex_pt = np.concatenate([e[0] for e in ex]) if ex else np.zeros(0, dtype=np.int64); ex_pr = np.concatenate([e[1] for e in ex]) if ex else np.zeros(0, dtype=np.int64)
    ex_fr = np.concatenate([e[2] for e in ex]) if ex else np.zeros(0); ex_S = np.concatenate([e[3] for e in ex]) if ex else np.zeros((0, 3))
    o_ = np.argsort(ex_pt, kind='stable'); ex_pt, ex_pr, ex_fr, ex_S = ex_pt[o_], ex_pr[o_], ex_fr[o_], ex_S[o_]; ex_V = refl(ex_pr, ex_S) if len(ex_pr) else np.zeros((0, 4, 4)); ex_lam = P.plam[ex_pr]
    def Mi_at(dk):                                                                      # C_low(kappa0)^-1 at the points, two-sided mean on the mesh planes
        Mi = np.einsum('cqfi,cqi,cqgi->cqfg', pV, frac0[:, :, None] / (plam + dk), pV)
        if len(ex_pt): np.add.at(Mi.reshape(-1, 4, 4), ex_pt, np.einsum('nfi,ni,ngi->nfg', ex_V, ex_fr[:, None] / (ex_lam + dk), ex_V))
        return Mi
    def Bcell(cc): return np.einsum('dqfa,cd->cqfa', Bd, 1.0 / h[cc])
    def assemble(Mi):
        rows = []; cols = []; vals = []
        for c0 in range(0, ncell, 2048):
            cc = np.arange(c0, min(ncell, c0 + 2048)); Bc = Bcell(cc); w = (nG * cvol[cc])[:, None] * wq[None, :]
            MB = np.einsum('cqfg,cqgb->cqfb', Mi[cc] * w[:, :, None, None], Bc)
            Ae = np.matmul(Bc.reshape(len(cc), nq * 4, 32).transpose(0, 2, 1), MB.reshape(len(cc), nq * 4, 32)); lm = lmap[cc]
            m2 = (lm[:, :, None] >= 0) & (lm[:, None, :] >= 0)
            rows.append(np.broadcast_to(lm[:, :, None], Ae.shape)[m2]); cols.append(np.broadcast_to(lm[:, None, :], Ae.shape)[m2]); vals.append(Ae[m2])
        return sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(nfree, nfree))
    chunk = max(1, int(cfg.get('chunk_gb', 0.5) * 1e9 / (nq * 4 * Nc * 8)))
    def Dvals(cc):
        Dv = np.zeros((len(cc) * nq, Nc)); eval_PsD_h(P, D, s, keep, off, cell_pts(cc), Dv)
        if usegam: Dv[:, N] = 1.0
        return Dv.reshape(len(cc), nq, Nc)
    def scatter(Xz_, cc, Bl):
        r = lmap[cc].ravel(); ok = r >= 0; r = r[ok]; Bv = Bl.reshape(-1, Nc)[ok]; u, inv = np.unique(r, return_inverse=True)
        Xz_[u] += sp.csr_matrix((np.ones(len(r)), (inv, np.arange(len(r)))), shape=(len(u), len(r))) @ Bv
    if klist is not None:
        # ---- single-kappa0 evaluation (no interpolation):  G(kappa0) = int D^T (C^-1)_00 D - X^T A X  with the Galerkin corrector at kappa0 itself
        nk = len(klist); t_loc = time.time() - t00; tm = dict(locate=t_loc, asm=0.0, fac=0.0, load=0.0, solve=0.0, gram=0.0); lams = []; tops = []
        for k0 in klist:
            if P.edges[0] + (k0 - P.k0d) <= 0: raise NotPositiveDefinite('refused: C_low is not positive definite at kappa0 = %.6f (needs kappa0 > %.6f)' % (k0, P.k0d - P.edges[0]))
        Mis = [Mi_at(k0 - P.k0d) for k0 in klist]; Ls = [np.zeros((nfree, Nc)) for _ in klist]; DG = [np.zeros((Nc, Nc)) for _ in klist]; t0 = time.time()
        for c0 in range(0, ncell, chunk):
            cc = np.arange(c0, min(ncell, c0 + chunk)); Dv = Dvals(cc); w = (nG * cvol[cc])[:, None] * wq[None, :]; BcT = Bcell(cc).reshape(len(cc), nq * 4, 32).transpose(0, 2, 1)
            for j in range(nk):
                M0 = Mis[j][cc][:, :, :, 0] * w[:, :, None]
                scatter(Ls[j], cc, np.matmul(BcT, (M0[:, :, :, None] * Dv[:, :, None, :]).reshape(len(cc), nq * 4, Nc)))
                DG[j] += sla.blas.dsyrk(1.0, Dv.reshape(-1, Nc) * np.sqrt(M0[:, :, 0].ravel())[:, None], trans=1)
        tm['load'] = time.time() - t0
        for j in range(nk):
            t0 = time.time(); A = assemble(Mis[j]); Mis[j] = None; tm['asm'] += time.time() - t0; t0 = time.time()
            fac = cho_factor(A, order=cfg.get('chol_order', 'default')); tm['fac'] += time.time() - t0; t0 = time.time(); X = Ls[j]
            for j0 in range(0, Nc, 256): X[:, j0:j0 + 256] = fac.solve(np.ascontiguousarray(X[:, j0:j0 + 256]))
            del fac; tm['solve'] += time.time() - t0; t0 = time.time()
            R = np.triu(DG[j]) + np.triu(DG[j], 1).T
            for j0 in range(0, Nc, 256): R[:, j0:j0 + 256] -= X.T @ (A @ X[:, j0:j0 + 256])
            del A; Ls[j] = None; DG[j] = None
            if usegam: R = R[:N, :N] - np.outer(R[:N, N], R[:N, N]) / R[N, N]
            G = R * np.outer(scale, scale); wv, v = sla.eigh((G + G.T) / 2, subset_by_index=[N - 1, N - 1]); lams.append(float(wv[0])); tops.append(top_stats_v2(P, D, keep, v[:, 0])); tm['gram'] += time.time() - t0
        log('class %s eval at %s: lambda %s, N %d, dofs %d, times loc %.0f load+gram %.0f asm %.0f fac %.0f solve %.0f s, peak %.1f GB' %
            (''.join(map(str, s)), ['%.5f' % k for k in klist], ['%.5f' % l for l in lams], N, nfree, t_loc, tm['load'], tm['asm'], tm['fac'], tm['solve'], peak_gb()))
        return dict(lams=lams, tops=tops, N=N, nfree=nfree, keep=keep, off=off, scale=scale, usegam=usegam, times=tm)
    dk = kref - P.k0d; assert P.edges[0] + dk > 0, 'kappa_ref: C_low not positive definite'
    Mi_all = Mi_at(dk)
    def Minv(cc): return Mi_all[cc]
    t_loc = time.time() - t00; t0 = time.time(); A = assemble(Mi_all)
    t_asm = time.time() - t0; t0 = time.time(); fac = cho_factor(A, order=cfg.get('chol_order', 'default')); t_fac = time.time() - t0; del A
    Xz = np.zeros((nfree + 1, Nc)); t0 = time.time()
    for c0 in range(0, ncell, chunk):
        cc = np.arange(c0, min(ncell, c0 + chunk)); Dv = Dvals(cc); w = (nG * cvol[cc])[:, None] * wq[None, :]
        MD = (Minv(cc)[:, :, :, 0] * w[:, :, None])[:, :, :, None] * Dv[:, :, None, :]                     # C^-1 (d e0) at every point
        Bl = np.matmul(Bcell(cc).reshape(len(cc), nq * 4, 32).transpose(0, 2, 1), MD.reshape(len(cc), nq * 4, Nc))
        scatter(Xz, cc, Bl)
    t_load = time.time() - t0; t0 = time.time()
    for j0 in range(0, Nc, 256): Xz[:nfree, j0:j0 + 256] = fac.solve(np.ascontiguousarray(Xz[:nfree, j0:j0 + 256]))
    t_solve = time.time() - t0; del fac; t0 = time.time()
    nbin = len(P.edges); Rb = np.zeros((nbin, Nc, Nc)); nF = 0 if testF is None else testF(np.zeros((1, 3))).shape[2]
    FK = np.zeros((nF, Nc)); FFb = np.zeros((nbin, nF, nF))
    for c0 in range(0, ncell, chunk):
        cc = np.arange(c0, min(ncell, c0 + chunk)); Dv = Dvals(cc)
        Kv = -np.matmul(Bcell(cc).reshape(len(cc), nq * 4, 32), Xz[lz[cc]]).reshape(len(cc), nq, 4, Nc); Kv[:, :, 0, :] += Dv; del Dv
        w = (nG * cvol[cc])[:, None] * wq[None, :]
        e0_, e1_ = np.searchsorted(ex_pt, [c0 * nq, (c0 + len(cc)) * nq]); el = ex_pt[e0_:e1_] - c0 * nq                    # extra (other-side) pairs of the points of this chunk
        Kx = Kv.reshape(len(cc) * nq, 4, Nc)[el]; wx = w.ravel()[el] * ex_fr[e0_:e1_]; w = w * frac0[cc]
        Kr = np.concatenate([(np.matmul(pV[cc].transpose(0, 1, 3, 2), Kv) * np.sqrt(w)[:, :, None, None]).reshape(-1, Nc),
                             (np.matmul(ex_V[e0_:e1_].transpose(0, 2, 1), Kx) * np.sqrt(wx)[:, None, None]).reshape(-1, Nc)])     # rows = (point, eigen-direction)
        lamr = np.concatenate([plam[cc].ravel(), ex_lam[e0_:e1_].ravel()])
        if nF:
            F0 = testF(cell_pts(cc)).reshape(len(cc), nq, 4, nF); FK += np.einsum('cqfg,cqfn,cq->gn', F0, Kv, (nG * cvol[cc])[:, None] * wq[None, :])
            Fr = np.concatenate([(np.matmul(pV[cc].transpose(0, 1, 3, 2), F0) * np.sqrt(w)[:, :, None, None]).reshape(-1, nF),
                                 (np.matmul(ex_V[e0_:e1_].transpose(0, 2, 1), F0.reshape(len(cc) * nq, 4, nF)[el]) * np.sqrt(wx)[:, None, None]).reshape(-1, nF)])
        del Kv, Kx
        # 1/(lambda + dk) <= (1-t)/(e_b + dk) + t/(e_{b+1} + dk) for lambda = (1-t) e_b + t e_{b+1} (convexity): upper bound of the Gram matrix for every kappa0
        rb = np.minimum(np.searchsorted(P.edges, lamr, 'right') - 1, nbin - 2); tt = (lamr - P.edges[rb]) / (P.edges[rb + 1] - P.edges[rb])
        for b in np.unique(rb):
            sel = np.where(rb == b)[0]; t_ = np.clip(tt[sel], 0, 1); K0 = Kr[sel]
            Rb[b] += sla.blas.dsyrk(1.0, K0 * np.sqrt(1 - t_)[:, None], trans=1); Rb[b + 1] += sla.blas.dsyrk(1.0, K0 * np.sqrt(t_)[:, None], trans=1)
            if nF: F0_ = Fr[sel]; FFb[b] += (F0_ * (1 - t_)[:, None]).T @ F0_; FFb[b + 1] += (F0_ * t_[:, None]).T @ F0_
    for b in range(nbin): Rb[b] = np.triu(Rb[b]) + np.triu(Rb[b], 1).T
    t_gram = time.time() - t0
    log('class %s: N %d, dofs %d, times loc %.0f asm %.0f fac %.0f load %.0f solve %.0f gram %.0f s, peak %.1f GB' % (''.join(map(str, s)), N, nfree, t_loc, t_asm, t_fac, t_load, t_solve, t_gram, peak_gb()))
    return dict(Rb=Rb, N=N, usegam=usegam, nfree=nfree, keep=keep, off=off, scale=scale, FK=FK, FFb=FFb,
                times=dict(locate=t_loc, asm=t_asm, fac=t_fac, load=t_load, solve=t_solve, gram=t_gram))

class NotPositiveDefinite(ValueError): pass

def criterion_v2(P, cr, k0):
    """lambda_max(G) and eps at kappa0 (spec v2 section C); refuses if C_low(kappa0) is not positive definite"""
    sh = P.edges + (k0 - P.k0d)
    if sh[0] <= 0: raise NotPositiveDefinite('refused: C_low is not positive definite at kappa0 = %.6f (needs kappa0 > %.6f)' % (k0, P.k0d - P.edges[0]))
    R = np.tensordot(1.0 / sh, cr['Rb'], 1); N = cr['N']
    if cr['usegam']: R = R[:N, :N] - np.outer(R[:N, N], R[:N, N]) / R[N, N]
    G = R * np.outer(cr['scale'], cr['scale'])
    lam = sla.eigh((G + G.T) / 2, eigvals_only=True, subset_by_index=[N - 1, N - 1])[0]
    eps = float((P.pair_rho * (P.v0sq / (P.plam + (k0 - P.k0d))).sum(1)).max())
    return float(lam), eps

def top_stats_v2(P, D, keep, v):
    v2 = v ** 2; Rk = np.concatenate([np.full(len(kk), P.balls.R[k]) for kk, k in zip(keep, D.k)]); dg = np.concatenate([P.HB.deg[kk] for kk in keep])
    return (' '.join('R=%g:%.3f' % (r_, v2[Rk == r_].sum()) for r_ in sorted(set(Rk.tolist()), reverse=True)),
            ' '.join('d=%d:%.3f' % (d_, v2[dg == d_].sum()) for d_ in sorted(set(dg.tolist()))))

def eps_at_v2(P, k0): return float((P.pair_rho * (P.v0sq / (P.plam + (k0 - P.k0d))).sum(1)).max())

def class_search_v2(P, D, s):
    """smallest passing kappa0 among the evaluated values (every evaluation is a full criterion evaluation at that kappa0; passing is monotone in kappa0)"""
    cfg = P.cfg; pd = P.kappa_pd_limit; ev = {}; info = {}
    def run(ks):
        ks = [k for k in ks if k < 0.9999 and k not in ev]
        if not ks: return
        r = class_run_v2(P, D, s, None, klist=ks); info.update(N=r['N'], nfree=r['nfree'], times=r['times'])
        for k, l, t in zip(ks, r['lams'], r['tops']): ev[k] = (l, eps_at_v2(P, k), t)
    def best():
        ok = sorted(k for k, v in ev.items() if v[0] + v[1] <= 1); bad = sorted(k for k, v in ev.items() if v[0] + v[1] > 1)
        return (ok[0] if ok else None), (max([b for b in bad if (not ok or b < ok[0])], default=None))
    for offs in cfg.get('search_offsets', [[0.002, 0.006, 0.015], [0.03, 0.06, 0.1], [0.15, 0.2]]):
        run([pd + o for o in offs])
        if best()[0] is not None: break
    kp, kf = best()
    if kp is not None and kf is not None and kp - kf > cfg.get('search_tol', 0.002) and cfg.get('search_refine', True):
        run([kf + (kp - kf) * t for t in (0.25, 0.5, 0.75)]); kp, kf = best()
    return kp, ev, info

def top_vector_v2(P, D, cr, k0):
    """where the top eigenvector of G lives: share of its squared entries per outer radius R_k and per harmonic degree (diagnostic only)"""
    sh = P.edges + (k0 - P.k0d); R = np.tensordot(1.0 / sh, cr['Rb'], 1); N = cr['N']
    if cr['usegam']: R = R[:N, :N] - np.outer(R[:N, N], R[:N, N]) / R[N, N]
    G = R * np.outer(cr['scale'], cr['scale']); w, v = sla.eigh((G + G.T) / 2, subset_by_index=[N - 1, N - 1]); v2 = v[:, 0] ** 2
    Rk = np.concatenate([np.full(len(kk), P.balls.R[k]) for kk, k in zip(cr['keep'], D.k)]); dg = np.concatenate([P.HB.deg[kk] for kk in cr['keep']])
    return (' '.join('R=%g:%.3f' % (r_, v2[Rk == r_].sum()) for r_ in sorted(set(Rk.tolist()), reverse=True)),
            ' '.join('d=%d:%.3f' % (d_, v2[dg == d_].sum()) for d_ in sorted(set(dg.tolist()))))

def class_kappa_v2(P, cr, tol=1e-4, kmax=0.9999):
    lo = P.k0d - P.edges[0] + 1e-6; hi = kmax
    lh = criterion_v2(P, cr, hi)
    if sum(lh) > 1: return float('nan'), lh
    ll = criterion_v2(P, cr, lo)
    if sum(ll) <= 1: return lo, ll
    while hi - lo > tol:
        mid = (lo + hi) / 2; lm = criterion_v2(P, cr, mid)
        if sum(lm) <= 1: hi = mid; lh = lm
        else: lo = mid
    return hi, lh

# =====================================================================================================
# V2-7. driver
# =====================================================================================================
KAPPA_EXACT_LOWER = 0.743070318916          # exact lower bound for kappa(cube) from the trial-function track: nothing may pass below it
KAPPA_VERTEX = 0.7672
_G2 = {}

def base_row_v2(P, cfg):
    B = P.balls; act = P.beta > 0
    return dict(spec='v2', name=cfg.get('name', ''), host=os.environ.get('LBB_HOST', '?'), arith='floating point', nsec=cfg['nsec'], nrad=cfg['nrad'], rho0=cfg['rho0'],
                nlayers=len(cfg['layers']), ntets=len(P.tets), kappa0_design=P.k0d, c_floor=cfg.get('c_floor', 0.01), tau_cap=cfg.get('tau_cap', 0.5), mu_beta=cfg.get('mu_beta', 1e-4),
                nballs_candidates=len(B.C), nballs=P.nballs, norbits=B.norb, pmax=P.pmax, bump_q=int(B.q.max()), theta_max=float((B.r / B.R)[act].max()) if act.any() else float('nan'),
                beta_max_used=float(P.beta.max()), Phi_low_max=float(P.Phi_low.max()), lam_min_design=P.lam_min_design, kappa_pd_limit=P.kappa_pd_limit, lamW_max=P.lamW_max, Wnorm=P.Wnorm,
                max_overlap=P.max_overlap, p_eval_screening=cfg.get('p_eval'), remainder=cfg.get('remainder', 'spec'), rem_mode=cfg.get('rem_mode', 'eps'), eps_target=cfg.get('eps_target'), grid=len(P.g) - 1, fe_grid=(len(P.g) - 1) // cfg.get('fe_coarsen', 1), csub=P.csub, quad=cfg.get('quad', 2), nbins=len(P.edges), psi_mu=P.mu,
                sdp_status=P.sdp['sdp_status'], polish_status=P.sdp.get('polish_status'), tau_min_stage1=P.sdp.get('tau_min_stage1'), sdp_time=P.sdp['sdp_time'], sdp_rows=P.sdp['sdp_rows'], tau_mean=P.sdp['tau_mean'], tau_min=P.sdp.get('tau_min'), mineig_at=P.mineig_at, mineig_zones=P.mineig_zones, mu_loss=cfg.get('mu_loss'), Phi_mean=P.Phi_mean, loss_box_mean=P.loss_box, loss_rho_mean=P.loss_rho, mu_t=cfg.get('mu_t', 5.0), beta_max=cfg.get('beta_max', 2.0), mkey=P.mkey)

def _class_job_v2(args):
    s, kref = args; P = _G2['P']; D = _G2['D']; t0 = time.time()
    if P.cfg.get('method', 'search') == 'search':
        kp, ev, info = class_search_v2(P, D, s)
        out = dict(cls='%d%d%d' % tuple(s), N=int(info['N']), dofs=int(info['nfree']), kref='', kappa_s=float('nan') if kp is None else kp, t_class=time.time() - t0, peak_gb=peak_gb(), method='search',
                   lam_table=' '.join('%.5f:%.5f' % (k, ev[k][0] + ev[k][1]) for k in sorted(ev)))
        if kp is not None: out.update(lam=ev[kp][0], eps=ev[kp][1], top_by_R=ev[kp][2][0], top_by_degree=ev[kp][2][1])
        return out
    cr = class_run_v2(P, D, s, kref); k, (lam, eps) = class_kappa_v2(P, cr)
    out = dict(cls='%d%d%d' % tuple(s), N=int(cr['N']), dofs=int(cr['nfree']), kref=kref, kappa_s=k, lam=lam, eps=eps, t_class=time.time() - t0, peak_gb=peak_gb())
    out.update({'t_' + a: v for a, v in cr['times'].items()})
    if not np.isnan(k): out['top_by_R'], out['top_by_degree'] = top_vector_v2(P, D, cr, k)
    for kk in P.cfg.get('probe', []):
        try: l_, e_ = criterion_v2(P, cr, kk); out['lam@%g' % kk] = l_; out['eps@%g' % kk] = e_
        except NotPositiveDefinite: out['lam@%g' % kk] = 'refused (C_low not positive definite)'
    return out

def run_one_v2(cfg):
    import multiprocessing as mp
    t0 = time.time(); P = setup_v2(cfg); D = domain_v2(P, (True, True, True)); _G2['P'] = P; _G2['D'] = D
    classes = [tuple(c) for c in cfg.get('classes', CLASSES4)]; base = base_row_v2(P, cfg); base['t_setup'] = time.time() - t0
    kref = cfg.get('kref', P.k0d + 0.02); rows = []; srch = cfg.get('method', 'search') == 'search'
    if P.kappa_pd_limit >= 0.9999:
        write_csv(cfg.get('csv', 'runs_v2.csv'), [dict(base, cls='ALL', kappa_s=float('nan'), note='C_low not positive definite below 1: design failed')]); log('RESULT %s: design failed' % cfg.get('name')); return []
    for it in range(1 + cfg.get('refine', 1)):
        kref = max(kref, P.kappa_pd_limit + 2e-3)
        npr = min(len(classes), cfg.get('class_procs', 4))
        if npr > 1:
            with mp.get_context('fork').Pool(npr) as pool: res = pool.map(_class_job_v2, [(s, kref) for s in classes])
        else: res = [_class_job_v2((s, kref)) for s in classes]
        ks = [r['kappa_s'] for r in res]; k0 = max(ks) if not any(np.isnan(ks)) else float('nan')
        for r in res: rows.append(dict(base, iter=it, **r))
        rows.append(dict(base, iter=it, cls='ALL', kref=kref, kappa_s=k0, N=max(r['N'] for r in res), dofs=max(r['dofs'] for r in res),
                         beta_lower=math.sqrt((1 - k0) / 2) if k0 < 1 else float('nan'), gap_to_vertex_value=k0 - KAPPA_VERTEX,
                         passes_below_exact_lower_bound=bool(k0 < KAPPA_EXACT_LOWER), t_class=time.time() - t0, peak_gb=max(r['peak_gb'] for r in res)))
        log('RESULT %s iter %d kref %.4f: kappa0 = %s  per class %s  N %s  (PD limit %.5f)' % (cfg.get('name'), it, kref, k0, ['%.4f' % k for k in ks], [r['N'] for r in res], P.kappa_pd_limit))
        assert not (k0 < KAPPA_EXACT_LOWER), 'BUG: the criterion passes below the exact lower bound of kappa(cube)'
        if srch or np.isnan(k0) or abs(k0 - kref) < cfg.get('refine_tol', 0.004): break
        kref = k0
    write_csv(cfg.get('csv', 'runs_v2.csv'), rows)
    if cfg.get('save_npz'): save_cert_v2(P, cfg, rows, cfg['save_npz'])
    return rows

def design_row(cfg):
    try:
        t0 = time.time(); P = setup_v2(cfg); D = domain_v2(P, (True, True, True)); r = base_row_v2(P, cfg); r['kind'] = 'design'
        for s in CLASSES4: r['N_%d%d%d' % s] = int(funcs_v2(P, D, s)[1][-1])
        for dk in (0.01, 0.02, 0.04):
            r['eps@pd+%g' % dk] = float((P.pair_rho * (P.v0sq / (P.plam + (P.kappa_pd_limit + dk - P.k0d))).sum(1)).max())
        lam = np.linalg.eigvalsh(P.k0d * np.eye(4)[None] - P.W + 0)                # multiplier alone
        r['vol_mult_alone_pd'] = float(P.vol[lam[:, 0] > 0].sum()); r['t_total'] = time.time() - t0
        r['beta_orbits'] = ' '.join('%.3f' % b for b in P.beta_orb)
        return r
    except Exception as e:
        import traceback; traceback.print_exc(); return dict(name=cfg.get('name', ''), kind='design', error=repr(e)[:300])

def save_cert_v2(P, cfg, rows, fn):
    B = P.balls; summ = [r for r in rows if r['cls'] == 'ALL'][-1]; cl = [r for r in rows if r['cls'] != 'ALL' and r['iter'] == summ['iter']]
    desc = {
     'README': 'FLOATING-POINT PROTOTYPE DATA FOR SPEC v2, NOT A CERTIFICATE. Octant [0,1]^3 of the cube (-1,1)^3, cube vertex (1,1,1), centre at the origin; the configuration is the image under the 8 reflections '
               '(m(Sx) = S m(x), balls reflected) and is invariant under coordinate permutations.',
     'vert_int / vert_q': 'int64 (nv,3): mesh vertices = vert_int / 2**vert_q (exact)', 'tets': 'int64 (nt,4)',
     'm_int / m_q': 'int64 (nv,3): multiplier nodal values = m_int / 2**m_q (exact); W_T = W(grad m) on each tetrahedron',
     'ball_centre_num / ball_centre_den': 'int64 (nb,3) / int: centres a_k = num/den of the balls with beta > 0 (closed octant; all 8 reflections belong to the configuration)',
     'ball_R_num / ball_R_den': 'outer radius R_k = dist(a_k, boundary) (also representer radius R\' and scaling radius of the harmonic polynomials)',
     'ball_r_num / ball_r_den': 'radius r_k of the support of phi_k (theta_k = r_k/R_k)', 'ball_q': 'bump type: 0 = indicator of B(a_k,r_k), 1 = 1 - |x-a_k|^2/r_k^2',
     'ball_beta_num / ball_beta_den': 'beta_k = num/den (exact dyadic)', 'ball_p': 'Taylor degree p_k ((p_k+1)^2 functionals for a ball off the symmetry planes)',
     'kappa0_design': 'kappa0 at which the SDP was posed; C(kappa0) = C(design) + (kappa0 - design) I',
     'wgrid_n': 'the weight grid is the uniform grid with wgrid_n cells per direction on [0,1]^3',
     'Phi_low': 'float (n,n,n): lower bound of Phi on each weight cell = min over the 8 corners of sum_k beta_k phi_k(corner), the sum restricted to the balls (incl. reflections) that contain the whole cell',
     'C_low': 'on (tetrahedron T) x (weight cell c):  C_low = kappa0 I - W_T + Phi_low[c] e0 e0^T  (Phi_low already reduced by the remainder density if rem_mode = absorb); piecewise constant, exact for dyadic data',
     'gram_interp_nodes': 'float: nodes e_b used to bound 1/(lambda + kappa0 - kappa0_design) from above by linear interpolation in lambda (eigenvalues of C_low at kappa0_design); only a device to evaluate the Gram matrix for all kappa0',
     'kappa_pd_limit': 'C_low is positive definite iff kappa0 > kappa_pd_limit (floating point); the code refuses to evaluate the criterion below',
     'remainder': 'bound used for sum_{d>p} int phi_k h_d^2 / |h|^2_{B(a_k,R_k)}: "spec" = theta^(2p+5); values in ball_rem',
     'corrector_grid_n': 'Q1 correctors on the uniform grid with corrector_grid_n cells per direction on the octant', 'psi_mu': 'representer weight psi(t) = (1-t^2)^psi_mu on B(a_k, R_k)',
     'class_kappa / kappa0': 'smallest passing kappa0 per class (0,0,0),(1,0,0),(1,1,0),(1,1,1) and their maximum (floating point)',
     'harm_monomials, harm_coef_int, harm_nu_num, harm_nu_den, harm_degree, harm_parity': 'the harmonic polynomials Y_j = P_j / sqrt(4 pi nu_j) in y = (x-a)/R: integer coefficients of P_j on the monomials, exact nu_j, degree and parity (exponent parities) of each',
     'config_json': 'full configuration of the run'}
    act = np.where(P.beta > 0)[0]; LC = lambda fr: (np.array([[int(x.numerator * (4096 // x.denominator)) for x in a] for a in fr]), 4096)
    cnum, cden = LC([B.cfrac[k] for k in act])
    np.savez_compressed(fn, vert_int=P.Xi, vert_q=P.qv, tets=P.tets, m_int=P.mi, m_q=P.qm, ball_centre_num=cnum, ball_centre_den=cden,
        ball_R_num=np.round(B.R[act] * 4096).astype(np.int64), ball_R_den=4096, ball_r_num=np.array([int(B.rfrac[k] * 4096) for k in act]), ball_r_den=4096, ball_q=B.q[act], ball_p=B.p[act],
        ball_beta_num=P.bi[B.orb[act]], ball_beta_den=1 << P.qb, ball_rem=P.rem[act], kappa0_design=P.k0d, wgrid_n=len(P.gw) - 1, Phi_low=P.Phi_low.reshape((len(P.gw) - 1,) * 3),
        gram_interp_nodes=P.edges, kappa_pd_limit=P.kappa_pd_limit, remainder=cfg.get('remainder', 'spec'), rem_mode=cfg.get('rem_mode', 'eps'), eps_target=cfg.get('eps_target'), corrector_grid_n=len(P.g) - 1, psi_mu=P.mu,
        class_kappa=np.array([r['kappa_s'] for r in cl]), kappa0=summ['kappa_s'], harm_monomials=P.HB.MLa, harm_coef_int=P.HB.Cint,
        harm_nu_num=np.array([int(x.numerator) for x in P.HB.nu], dtype=object).astype(np.int64), harm_nu_den=np.array([int(x.denominator) for x in P.HB.nu], dtype=object).astype(np.int64),
        harm_degree=P.HB.deg, harm_parity=P.HB.par, config_json=json.dumps(cfg), description=json.dumps(desc))
    log('saved', fn)

# =====================================================================================================
# V2-8. self tests (floating point, tiny configuration)
# =====================================================================================================
def selftest_v2(out='selftest_v2.json', over=None):
    res = {}
    cfg = dict(nsec=4, nrad=8, rho0=1 / 32, layers=[k / 8 for k in range(1, 9)], balls=[dict(h=0.25, max=0.5, theta=0.75, p=2, q=1), dict(h=0.125, min=0.625, max=0.625, theta=0.75, p=1, q=0)], grid=32, csub=1, quad=2,
               kappa0_design=0.9, c_floor=0.02, cache='.', bin_ratio=1.3, fe_coarsen=2)
    cfg.update(over or {}); P = setup_v2(cfg); B = P.balls; HB = P.HB; rng = np.random.default_rng(5)
    res['sdp_status'] = P.sdp['sdp_status']; res['lam_min_design'] = P.lam_min_design; res['kappa_pd_limit'] = P.kappa_pd_limit; res['nballs'] = P.nballs
    # (1) harmonic basis
    xg, wg = np.polynomial.legendre.leggauss(12); ph = np.arange(24) * 2 * np.pi / 24
    sp_ = np.array([[np.sqrt(1 - z * z) * np.cos(a), np.sqrt(1 - z * z) * np.sin(a), z] for z in xg for a in ph]); ws = np.repeat(wg, 24) * 2 * np.pi / 24
    Y = HB.ev(sp_); res['harm_sphere_gram_err'] = float(np.abs((Y * ws[:, None]).T @ Y - np.eye(HB.nb)).max()); res['harm_count'] = int(HB.nb)
    # (2) C(x) - C_low(x) >= 0 at random points (true Phi, true W_T) at the design kappa0
    x = rng.random((20000, 3)); pr = locate(P, x); Ctrue = P.k0d * np.eye(4)[None] - P.W[P.pt[pr]]; Ctrue[:, 0, 0] += phi_true(B, P.beta_orb, x)
    Clow = np.einsum('nfi,ni,ngi->nfg', P.pV[pr], P.plam[pr], P.pV[pr]); res['min_eig_C_minus_Clow'] = float(np.linalg.eigvalsh(Ctrue - Clow).min())
    res['min_eig_Clow_design'] = float(np.linalg.eigvalsh(Clow).min())
    # random admissible polynomial pairs (v1 basis), class projected
    p = P.pmax; dF = p + 2; BF = Basis(dF); HF = HarmBasis(dF); nF = 2; x0 = np.array([0.3, -0.2, 0.45]); cf = rng.standard_normal((nF, BF.nb)) / (1 + BF.deg) ** 2
    def Fraw(x): return np.tensordot(BF.ev((x - x0) / 2), cf, axes=([1], [1]))
    def proj(x, s, red):
        G = [np.array(S) for S in itertools.product(*[((1, -1) if red[i] else (1,)) for i in range(3)])]; o = 0
        for S in G:
            v = Fraw(x * S); chi = np.prod([(-1.0) ** s[i] for i in range(3) if S[i] < 0])
            o = o + chi / len(G) * np.concatenate([np.prod(S) * v[:, :1], v[:, 1:] * S[None, :, None]], 1)
        return o
    g1, w1 = gauss01(dF + 2); gp = np.array(list(itertools.product(range(dF + 2), repeat=3))); gx = g1[gp] * 2 - 1; gw_ = w1[gp].prod(1) * 8
    yb = rng.standard_normal((3000, 3)); yb *= (rng.random((3000, 1)) ** (1 / 3)) / np.linalg.norm(yb, axis=1)[:, None]; Ab = HF.ev(yb)
    nr = dF + 3; xr, wr = gauss01(nr); ub = (xr[:, None, None] * sp_[None]).reshape(-1, 3); wb = (wr[:, None] * xr[:, None] ** 2 * ws[None]).ravel()     # unit ball rule
    k0 = P.kappa_pd_limit + 0.05
    for s, red in [((0, 0, 0), (True, True, True)), ((1, 1, 0), (True, True, True)), ((1, 1, 1), (True, True, True)), ((1, 1, 1), (False, False, False))][:(3 if cfg.get('skip_sym') else 4)]:
        tag = 's%d%d%d_%s' % (s + ('oct' if red[0] else 'full',)); D = domain_v2(P, red); nG = len(D.group)
        mean = (proj(gx, s, red)[:, 0, :] * gw_[:, None]).sum(0) / 8
        def Fs(x, s=s, red=red, mean=mean):
            v = proj(x, s, red); v[:, 0, :] -= mean[None, :]; return v
        cr = class_run_v2(P, D, s, k0, testF=Fs); keep, off, scale = cr['keep'], cr['off'], cr['scale']; N = cr['N']
        lex = np.zeros((nF, N)); full = np.zeros(nF); direct = np.zeros(nF); remr = -np.inf
        for ci, (a, k) in enumerate(zip(D.C, D.k)):
            R_ = B.R[k]; th = B.r[k] / R_; mult = 2 ** sum(1 for i in range(3) if red[i] and a[i] != 0)
            co, *_ = np.linalg.lstsq(Ab, Fs(a + R_ * yb)[:, 0, :], rcond=None)                 # h = sum_j co_j Yhat_j((x-a)/R), degrees <= dF
            lex[:, off[ci]:off[ci + 1]] = co[keep[ci]].T
            Jd = np.array([ball_J(th, B.q[k], d) for d in HF.deg]); fk = P.beta[k] * R_ ** 3 * (co ** 2 * Jd[:, None]).sum(0); full += mult * fk
            hin = Fs(a + B.r[k] * ub)[:, 0, :]; phi = 1.0 if B.q[k] == 0 else 1 - (ub ** 2).sum(1)
            dk_ = P.beta[k] * B.r[k] ** 3 * ((hin ** 2) * (wb * phi)[:, None]).sum(0); direct += mult * dk_           # beta int phi_k h^2 by ball quadrature
            low = P.beta[k] * R_ ** 3 * (co[HF.deg <= B.p[k]] ** 2 * Jd[HF.deg <= B.p[k], None]).sum(0)
            hR = R_ ** 3 * ((Fs(a + R_ * ub)[:, 0, :] ** 2) * wb[:, None]).sum(0)
            remr = max(remr, float(((fk - low) / (P.beta[k] * P.rem[k] * hR)).max()))
        res[tag + '_ball_form_identity_rel_err'] = float(np.abs(full - direct).max() / np.abs(direct).max())
        res[tag + '_remainder_ratio_max'] = remr
        res[tag + '_representer_identity_abs_err'] = float(np.abs(cr['FK'][:, :N] - lex).max()); res[tag + '_coeff_scale'] = float(np.abs(lex).max())
        if cr['usegam']: res[tag + '_int_F_dot_etilde'] = float(np.abs(cr['FK'][:, N]).max())
        lam, eps = criterion_v2(P, cr, k0); nrm = np.einsum('b,bff->f', P.edges + (k0 - P.k0d), cr['FFb'])                # |F|^2_{C_low}
        taylor = ((lex * scale[None, :]) ** 2).sum(1)
        res[tag + '_lambda_G'] = lam; res[tag + '_eps'] = eps; res[tag + '_N'] = int(N)
        res[tag + '_bessel_ratio_max'] = float((taylor / (lam * nrm)).max())                                               # sum beta l^2 <= lambda_max(G) |F|^2_Clow
        res[tag + '_star_ratio_max'] = float((full / ((lam + eps) * nrm)).max())                                           # int Phi h^2 <= (lambda + eps) |F|^2_Clow
        Fg = Fs(gx); hmg = np.einsum('ncf,ncf->f', Fg * np.array([1.0, -1, -1, -1])[None, :, None], Fg * gw_[:, None, None]); n2 = np.einsum('ncf,ncf->f', Fg, Fg * gw_[:, None, None])
        res[tag + '_Clow_norm_over_C_norm_max'] = float((nrm / (k0 * n2 - hmg + full)).max())                              # |F|^2_Clow <= int F^T C F = kappa0|F|^2 - int(h^2-g^2) + int Phi h^2
        log(tag, 'N', N, 'representer err', res[tag + '_representer_identity_abs_err'], 'lambda', lam, 'eps', eps)
        if red[0]: res[tag + '_lambda_single_kappa_minus_interpolated'] = class_run_v2(P, D, s, None, klist=[k0])['lams'][0] - lam      # <= 0, small (interpolation bound)
    if not cfg.get('skip_sym'):
        # (6) symmetry reduction: full cube versus the 8 classes on the octant
        lam = {}
        for s in itertools.product((0, 1), repeat=3):
            lam[s] = criterion_v2(P, class_run_v2(P, domain_v2(P, (True, True, True)), s, k0), k0)[0]
        crf = class_run_v2(P, domain_v2(P, (False, False, False)), (1, 1, 1), k0); lf = criterion_v2(P, crf, k0)[0]
        res['sym_lambda_classes'] = {'%d%d%d' % s: v for s, v in lam.items()}; res['sym_lambda_full_cube'] = lf; res['sym_N_full'] = int(crf['N'])
        res['sym_full_minus_maxclass'] = lf - max(lam.values())
        res['sym_perm_spread'] = max(abs(lam[(1, 0, 0)] - lam[(0, 1, 0)]), abs(lam[(1, 0, 0)] - lam[(0, 0, 1)]), abs(lam[(1, 1, 0)] - lam[(0, 1, 1)]), abs(lam[(1, 1, 0)] - lam[(1, 0, 1)]))
    # (7) deliberate test: the criterion must refuse when C_low is not positive definite
    for dk_ in (0.01, 1e-6):
        try: criterion_v2(P, cr, P.kappa_pd_limit - dk_); res['refuses_when_Clow_not_pd'] = False; break
        except NotPositiveDefinite as e: res['refuses_when_Clow_not_pd'] = True; res['refusal_message'] = str(e)
    json.dump(res, open(out, 'w'), indent=1)
    for k, v in res.items(): log(k, v)
    log('SELFTEST_V2_DONE')
    return res

def main_v2():
    cmd = sys.argv[1][2:]; assert sys.argv[1].startswith('v2')
    if cmd == 'selftest': selftest_v2(sys.argv[2] if len(sys.argv) > 2 else 'selftest_v2.json', json.loads(sys.argv[3]) if len(sys.argv) > 3 else None)
    elif cmd == 'design':
        import multiprocessing as mp
        cfgs = json.load(open(sys.argv[2])); nproc = int(sys.argv[4])
        with mp.Pool(nproc) as pool:
            for r in pool.imap_unordered(design_row, cfgs):
                r['host'] = os.environ.get('LBB_HOST', '?'); write_csv(sys.argv[3], [r]); log('done', r.get('name'), r.get('sdp_status'), r.get('kappa_pd_limit'), r.get('nballs'), r.get('error'))
        log('DESIGN_DONE')
    elif cmd == 'run':
        for cfg in json.load(open(sys.argv[2])):
            try: run_one_v2(cfg)
            except Exception as e:
                import traceback; traceback.print_exc()
                write_csv(cfg.get('csv', 'runs_v2.csv'), [dict(spec='v2', name=cfg.get('name', ''), host=os.environ.get('LBB_HOST', '?'), cls='ERROR', error=repr(e)[:300])])
        log('RUN_DONE')

if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1].startswith('v2'): main_v2()
    else: main()
