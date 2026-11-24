#!/usr/bin/env python3
"""
lbb3d_ess_enclosure.py -- rigorous enclosure of the eps->0 limit of the Rayleigh quotient of the vertex-singular
pairs on Q=(0,1)^3; by Theorem (ess) of lbb3d_ess_section.tex it bounds the bottom of the essential spectrum of the
Cosserat operator:  inf sigma_ess(S) <= (1 - Q_0)/2.

Part 1 of this file (rational frames; Arb face quadrature with a priori Bernstein-ellipse error bounds) is copied
UNCHANGED from lbb3d_vertex_enclosed.py (docstring below).  Part 2 (after the NEW banner) is the eps->0 limit.
"""
#!/usr/bin/env python3
"""
Rigorously enclosed Rayleigh quotients of explicit admissible pairs on the cube Q = (0,1)^3 that carry the
vertex singularity (round 2 of the 3D trial-pair task).

Trial pairs.  nu = -3/2 + eps (eps > 0 rational).  For a rational orthonormal frame (p, q, n = p x q) with all
components of p positive, let a = p + i q (so a.a = 0, a.n = 0, a x n = i a) and s(x) = (a.x)^nu (principal branch;
Re(a.x) = p.x > 0 on the closed cube minus the origin).  The complex 4-vector fields
        G = s * (0, a),        K = s * (i, n)            (first entry: h, last three: g)
satisfy grad h = curl g, div g = 0 identically (grad h - curl g = nu (a.x)^(nu-1) (c0 a - a x c), div g = nu (a.x)^(nu-1) a.c).
The system is real linear, so  F = Re sum_j ( gamma_j G_j + delta_j K_j )  with Gaussian-rational gamma_j, delta_j is an
admissible pair; it is homogeneous of degree nu > -3/2 about the vertex 0, hence in L2(Q).  With m = mean of h over Q,
(h - m, g) is admissible with mean zero, and
        kappa(Q) >= ( int h^2 - m^2 - int |g|^2 ) / ( int h^2 - m^2 + int |g|^2 )                  (|Q| = 1).

Integrals.  For f continuous on closure(Q) minus {0} and positively homogeneous of degree d > -3 (Euler + divergence
theorem; the faces through 0 do not contribute because x.normal = 0 there):
        int_Q f dx = 1/(d+3) * sum_{i=1..3} int_{[0,1]^2} f(x)|_{x_i = 1} .
On the three far faces every integrand is real-analytic on the closed square, so the vertex and edge singularities
never enter the quadrature.  With s_j on the faces we need the face sums of s_j s_k, s_j conj(s_k) and s_j.

Enclosure.  Tensor Gauss-Legendre rule (N points per direction) on rectangles [s0,s1]x[t0,t1], evaluated in Arb ball
arithmetic, plus the a-priori error bound: if f is analytic in the Bernstein ellipse E_rho (scaled to the interval)
and |f| <= M there, the Chebyshev coefficients satisfy |c_k| <= 2 M rho^-k, the rule is exact for degree <= 2N-1, so
        | int - Q_N | <= half_length * 8 M rho^(-2N) rho/(rho-1).
For f = s_j s_k (or s_j conj(s_k)), nu < 0:  |s_j| = |a_j.x|^nu <= (inf Re(a_j.x))^nu on the complexified panel, and
Re(a_j.x) is bounded below explicitly.  Panels are bisected until the bound is below the tolerance; the bound itself is
evaluated in ball arithmetic and added to the radius.

Everything that enters the proof path: rational frames and coefficients (exact), the algebraic identities (exact),
Gauss nodes/weights (Arb enclosures), the quadrature sums (Arb), the error bounds (Arb, rounded up).
The floating-point optimisation only proposes the coefficients.
"""
import sys, json, math, time, argparse, os
from fractions import Fraction as Fr
from math import isqrt
import numpy as np

# =====================================================================================================
#                                   trial spaces: exact rational frames
# =====================================================================================================

def quat_from_matrix(R):
    """unit quaternion (w,x,y,z) of the rotation with ROWS R[0],R[1],R[2] (i.e. matrix R^T maps e_k to row k)"""
    M = np.array(R).T                      # columns = images of e1,e2,e3
    t = np.trace(M)
    if t > 0:
        S = math.sqrt(t + 1.0) * 2; w = 0.25 * S; x = (M[2, 1] - M[1, 2]) / S; y = (M[0, 2] - M[2, 0]) / S; z = (M[1, 0] - M[0, 1]) / S
    elif M[0, 0] > M[1, 1] and M[0, 0] > M[2, 2]:
        S = math.sqrt(1.0 + M[0, 0] - M[1, 1] - M[2, 2]) * 2; w = (M[2, 1] - M[1, 2]) / S; x = 0.25 * S; y = (M[0, 1] + M[1, 0]) / S; z = (M[0, 2] + M[2, 0]) / S
    elif M[1, 1] > M[2, 2]:
        S = math.sqrt(1.0 + M[1, 1] - M[0, 0] - M[2, 2]) * 2; w = (M[0, 2] - M[2, 0]) / S; x = (M[0, 1] + M[1, 0]) / S; y = 0.25 * S; z = (M[1, 2] + M[2, 1]) / S
    else:
        S = math.sqrt(1.0 + M[2, 2] - M[0, 0] - M[1, 1]) * 2; w = (M[1, 0] - M[0, 1]) / S; x = (M[0, 2] + M[2, 0]) / S; y = (M[1, 2] + M[2, 1]) / S; z = 0.25 * S
    return w, x, y, z

def rational_frame(p, q, n, D=2 ** 30):
    """exact rational orthonormal frame close to the floating-point frame (p,q,n): round the quaternion to
       denominators D and rebuild the rotation matrix exactly."""
    w, x, y, z = [Fr(round(v * D), D) for v in quat_from_matrix([p, q, n])]
    s = w * w + x * x + y * y + z * z
    M = [[(w * w + x * x - y * y - z * z) / s, 2 * (x * y - w * z) / s, 2 * (x * z + w * y) / s],
         [2 * (x * y + w * z) / s, (w * w - x * x + y * y - z * z) / s, 2 * (y * z - w * x) / s],
         [2 * (x * z - w * y) / s, 2 * (y * z + w * x) / s, (w * w - x * x - y * y + z * z) / s]]
    # columns of M are the images of e1,e2,e3 = p,q,n
    P = [M[i][0] for i in range(3)]; Q = [M[i][1] for i in range(3)]; N = [M[i][2] for i in range(3)]
    return P, Q, N

def float_frames(K, geo=None):
    """K null vectors rotating about the axis (1,1,1)/sqrt3; optional 'corner' vectors whose zero direction n lies
       just outside each corner e_c of the spherical triangle: n ~ e_c - d dirv, d = d0 r^k,
       dirv = cos(pi/4+ang) e_a + sin(pi/4+ang) e_b  (geo = (d0, r, count[, angles]))."""
    p = np.ones(3) / math.sqrt(3)
    q0 = np.cross(p, [0.3, -0.5, 0.8]); q0 /= np.linalg.norm(q0); n0 = np.cross(p, q0)
    out = []
    for k in range(K):
        psi = math.pi * k / K
        q = math.cos(psi) * q0 + math.sin(psi) * n0
        out.append((p, q, np.cross(p, q)))
    if geo:
        d0, r, cnt = geo[:3]
        angs = geo[3] if len(geo) > 3 else (0.0,)
        E = np.eye(3)
        for c in range(3):
            ea, eb, ec = E[(c + 1) % 3], E[(c + 2) % 3], E[c]
            for ang in angs:
                dirv = (ea + eb) / math.sqrt(2) if ang == 0.0 else math.cos(math.pi / 4 + ang) * ea + math.sin(math.pi / 4 + ang) * eb
                for k in range(cnt):
                    d = d0 * r ** k
                    n = ec - d * dirv; n /= np.linalg.norm(n)
                    pp = dirv + d * ec; pp = pp - (pp @ n) * n; pp /= np.linalg.norm(pp)
                    out.append((pp, np.cross(n, pp), n))
    return out

SPACES = {
    'S1': dict(K=3, geo=None),
    'S2': dict(K=9, geo=None),
    'S3': dict(K=5, geo=(0.6, 0.5, 7)),
    'S4': dict(K=9, geo=(0.6, 0.5, 10)),
    'S5': dict(K=9, geo=(0.6, 0.5, 14)),
    'S6': dict(K=9, geo=(0.6, 0.5, 18)),
    'S7': dict(K=13, geo=(0.6, 0.5, 14, (-0.3, 0.0, 0.3))),
}

def build_frames(space):
    sp = SPACES[space]
    return [rational_frame(*f) for f in float_frames(sp['K'], sp['geo'])]

def cross(u, v):
    return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]

def dot(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]

def cmul(a, b):                 # Gaussian rationals as (re, im)
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

def cadd(a, b):
    return (a[0] + b[0], a[1] + b[1])

def cconj(a):
    return (a[0], -a[1])

def check_frames_exact(frames):
    """exact (rational) verification of everything admissibility rests on, frame by frame:
       p.p = q.q = 1, p.q = 0, n = p x q, p_i > 0;  a.a = 0, a.n = 0, a x n = i a   (a = p + i q)"""
    ok = True
    for (p, q, n) in frames:
        ok &= dot(p, p) == 1 and dot(q, q) == 1 and dot(p, q) == 0 and cross(p, q) == n and min(p) > 0
        a = [(p[i], q[i]) for i in range(3)]
        aa = (Fr(0), Fr(0))
        an = (Fr(0), Fr(0))
        for i in range(3):
            aa = cadd(aa, cmul(a[i], a[i])); an = cadd(an, cmul(a[i], (n[i], Fr(0))))
        ok &= aa == (0, 0) and an == (0, 0)
        # a x n = (p x n) + i (q x n) must equal i a = (-q) + i p
        ok &= cross(p, n) == [-x for x in q] and cross(q, n) == list(p)
    return bool(ok)

# =====================================================================================================
#                 floating-point part: proposes the coefficients, plausibility value of the quotient
# =====================================================================================================

def face_nodes(sig=0.2, K=16, P=10):
    xg, wg = np.polynomial.legendre.leggauss(P)
    br = [sig ** k for k in range(K + 1)] + [0.0]
    s = []; w = []
    for k in range(K + 1):
        hi, lo = br[k], br[k + 1]; s.append(0.5 * (hi - lo) * xg + 0.5 * (hi + lo)); w.append(0.5 * (hi - lo) * wg)
    s = np.concatenate(s); w = np.concatenate(w)
    S, T = np.meshgrid(s, s, indexing='ij'); W = (w[:, None] * w[None, :]).ravel()
    X = []; WW = []
    for i in range(3):
        x = np.zeros((S.size, 3)); x[:, i] = 1; x[:, (i + 1) % 3] = S.ravel(); x[:, (i + 2) % 3] = T.ravel()
        X.append(x); WW.append(W)
    return np.vstack(X), np.concatenate(WW)

def real_basis_values(frames, nu, X):
    """values of the real pairs Re G_j, Im G_j, Re K_j, Im K_j at the points X: array (n, 4, 4J)"""
    n = len(X); cols = []
    for (p, q, nn) in frames:
        p = np.array([float(v) for v in p]); q = np.array([float(v) for v in q]); nn = np.array([float(v) for v in nn])
        a = p + 1j * q
        s = (X @ a) ** nu
        G = np.concatenate([np.zeros((n, 1), complex), s[:, None] * a[None, :]], axis=1)
        Kp = np.concatenate([(1j * s)[:, None], s[:, None] * nn[None, :]], axis=1)
        for F in (G, Kp):
            cols.append(F.real); cols.append(F.imag)
    return np.stack(cols, axis=2)

def optimise_float(frames, eps, rtol=1e-11):
    """floating-point Ritz vector in the real basis (cube integrals via the face formula, mean of h removed)"""
    nu = -1.5 + eps
    X, W = face_nodes()
    B = real_basis_values(frames, nu, X)
    n, _, nf = B.shape
    A = (B * np.sqrt(W / (2 * eps))[:, None, None]).transpose(1, 0, 2).reshape(4 * n, nf)
    hm = (W / (nu + 3)) @ B[:, 0, :]
    del B
    cn = np.linalg.norm(A, axis=0)
    A = A / cn; hm = hm / cn
    Q, R = np.linalg.qr(A)
    del A
    U, sv, Vt = np.linalg.svd(R)
    keep = sv > rtol * sv[0]
    Bh = Q[:n] @ U[:, keep]
    k = int(keep.sum())
    Nm = 2 * Bh.T @ Bh - np.eye(k)
    mvec = (hm @ Vt.T[:, keep]) / sv[keep]
    Mp = np.eye(k) - np.outer(mvec, mvec); Np = Nm - np.outer(mvec, mvec)
    em, Em = np.linalg.eigh(Mp)
    Wm = Em / np.sqrt(em)
    ev, V = np.linalg.eigh(Wm.T @ Np @ Wm)
    y = Wm @ V[:, -1]
    coef = (Vt.T[:, keep] @ (y / sv[keep])) / cn
    coef = coef / np.abs(coef).max()
    return float(ev[-1]), coef, k

def quotient_float(frames, eps, coef):
    """floating-point value of the quotient of the pair with the given real coefficients (independent of the Arb path)"""
    nu = -1.5 + eps
    X, W = face_nodes()
    B = real_basis_values(frames, nu, X)
    F = B @ coef                                        # (n, 4)
    H = (W @ F[:, 0] ** 2) / (2 * eps); G = (W @ np.sum(F[:, 1:] ** 2, axis=1)) / (2 * eps)
    m = (W @ F[:, 0]) / (nu + 3)
    return float((H - m * m - G) / (H - m * m + G))

def rationalise(coef, digits=14):
    return [Fr(round(float(c) * 10 ** digits), 10 ** digits) for c in coef]

# =====================================================================================================
#                              rigorous part (python-flint / Arb ball arithmetic)
# =====================================================================================================

def panel_estimate(pf, qf, i, s0, s1, t0, t1, nu, N, rhos):
    """floating-point version of the error bound of one panel (used only to steer the bisection and choose rho)"""
    j, k = (i + 1) % 3, (i + 2) % 3
    out = []
    for (u0, u1, v0, ju, jv) in ((s0, s1, t0, j, k), (t0, t1, s0, k, j)):
        c = 0.5 * (u0 + u1); h = 0.5 * (u1 - u0)
        lo = c - h * (rhos + 1 / rhos) / 2; im = h * (rhos - 1 / rhos) / 2
        b = pf[:, i][:, None] + pf[:, ju][:, None] * lo[None, :] + pf[:, jv][:, None] * v0 - np.abs(qf[:, ju])[:, None] * im[None, :]
        bmin = b.min(axis=0)
        with np.errstate(invalid='ignore', divide='ignore'):
            M2 = np.where(bmin > 0, bmin ** (2 * nu), np.inf)
        bound = h * 8 * M2 * rhos ** (-2.0 * N) * rhos / (rhos - 1)
        ib = int(np.argmin(bound))
        out.append((float(bound[ib]), float(rhos[ib])))
    (bs, rs), (bt, rt) = out
    return (t1 - t0) * bs + (s1 - s0) * bt, rs, rt

def make_panels(frames, nu, N, tol):
    """bisect the three faces until the (floating-point) error bound of every panel is below tol * area"""
    pf = np.array([[float(v) for v in f[0]] for f in frames]); qf = np.array([[float(v) for v in f[1]] for f in frames])
    rhos = np.geomspace(1.05, 60.0, 80)
    panels = []
    for i in range(3):
        stack = [(Fr(0), Fr(1), Fr(0), Fr(1))]
        while stack:
            s0, s1, t0, t1 = stack.pop()
            est, rs, rt = panel_estimate(pf, qf, i, float(s0), float(s1), float(t0), float(t1), nu, N, rhos)
            if est <= tol * float((s1 - s0) * (t1 - t0)):
                panels.append((i, s0, s1, t0, t1, Fr(round(rs * 64), 64), Fr(round(rt * 64), 64)))
            else:
                sm = (s0 + s1) / 2; tm = (t0 + t1) / 2
                stack += [(s0, sm, t0, tm), (sm, s1, t0, tm), (s0, sm, tm, t1), (sm, s1, tm, t1)]
                if s1 - s0 < Fr(1, 2 ** 40):
                    raise RuntimeError('bisection does not terminate')
    return panels

def _fq(x):
    from flint import fmpq
    x = Fr(x)
    return fmpq(x.numerator, x.denominator)

def arb_to_ints(x):
    m = x.mid(); r = x.rad()
    mm, me = m.man_exp(); rm, re_ = r.man_exp()
    return (int(mm), int(me), int(rm), int(re_))

def ints_to_arb(t):
    from flint import arb, fmpq
    mid = arb(_fq(Fr(t[0]) * Fr(2) ** t[1]))
    rad = arb(_fq(Fr(t[2]) * Fr(2) ** t[3]))
    assert mid.rad() == 0, 'precision too small to represent a transferred midpoint exactly'
    return mid + rad.upper() * arb(0, 1)

def worker(args):
    """Arb evaluation of the Gauss sums and of the rigorous error bounds on a list of panels"""
    frames_s, nu_s, N, prec, panels = args
    from flint import arb, acb, acb_mat, arb_mat, fmpq, ctx
    ctx.prec = prec
    frames = [[[Fr(x) for x in v] for v in f] for f in frames_s]
    J = len(frames)
    nu = arb(_fq(Fr(nu_s)))
    nodes = [arb.legendre_p_root(N, k, weight=True) for k in range(N)]
    A = acb_mat(J, J); B = acb_mat(J, J); mv = acb_mat(1, J)
    EA = arb_mat(J, J); Em = arb_mat(1, J)
    P = [[arb(_fq(v)) for v in f[0]] for f in frames]; Q = [[arb(_fq(v)) for v in f[1]] for f in frames]
    Qabs = [[arb(_fq(abs(v))) for v in f[1]] for f in frames]
    for (i, s0, s1, t0, t1, rs, rt) in panels:
        j, k = (i + 1) % 3, (i + 2) % 3
        cs = arb(_fq((s0 + s1) / 2)); hs = arb(_fq((s1 - s0) / 2)); ct = arb(_fq((t0 + t1) / 2)); ht = arb(_fq((t1 - t0) / 2))
        sn = [(cs + hs * x, hs * w) for (x, w) in nodes]; tn = [(ct + ht * x, ht * w) for (x, w) in nodes]
        rows = []; rowsw = []; 
        for (s, ws) in sn:
            for (t, wt) in tn:
                w = ws * wt
                row = []
                for f in range(J):
                    L = acb(P[f][i] + P[f][j] * s + P[f][k] * t, Q[f][i] + Q[f][j] * s + Q[f][k] * t)
                    row.append(L ** nu)
                rows.append(row); rowsw.append([z * w for z in row])
        S = acb_mat(rows); SW = acb_mat(rowsw)
        St = S.transpose()
        A = A + St * SW
        B = B + St * SW.conjugate()
        ones = acb_mat(1, len(rows), [1] * len(rows))
        mv = mv + ones * SW
        # ---- rigorous error bound of this panel ----
        for (u0, u1, v0, v1, ju, jv, rho) in ((s0, s1, t0, t1, j, k, rs), (t0, t1, s0, s1, k, j, rt)):
            rho_a = arb(_fq(rho))
            c = arb(_fq((u0 + u1) / 2)); h = arb(_fq((u1 - u0) / 2))
            lo = c - h * (rho_a + 1 / rho_a) / 2; im = h * (rho_a - 1 / rho_a) / 2
            Mv = []
            for f in range(J):
                b = P[f][i] + P[f][ju] * lo + P[f][jv] * arb(_fq(v0)) - Qabs[f][ju] * im
                if not (b > 0):
                    raise RuntimeError('lower bound of Re(a.x) on the complexified panel is not positive')
                Mv.append((b ** nu).upper())
            fac = (arb(_fq(v1 - v0)) * h * 8 * rho_a ** (-2 * N) * rho_a / (rho_a - 1)).upper()
            Mrow = arb_mat(1, J, Mv)
            EA = EA + (Mrow.transpose() * Mrow) * fac
            Em = Em + Mrow * fac
    def dump_c(M):
        return [[(arb_to_ints(M[r, c].real), arb_to_ints(M[r, c].imag)) for c in range(M.ncols())] for r in range(M.nrows())]
    def dump_r(M):
        return [[arb_to_ints(M[r, c].upper()) for c in range(M.ncols())] for r in range(M.nrows())]
    return dump_c(A), dump_c(B), dump_c(mv), dump_r(EA), dump_r(Em), len(panels)

def enclose_face_sums(frames, nu, N=24, prec=160, tol=1e-22, procs=1, log=print):
    """enclosures of the face sums  A_jk = sum_faces int s_j s_k,  B_jk = sum_faces int s_j conj(s_k),  m_j = sum_faces int s_j"""
    from flint import arb, acb, acb_mat, fmpq, ctx
    ctx.prec = prec
    J = len(frames)
    panels = make_panels(frames, float(nu), N, tol)
    log(f"  {len(panels)} panels, N={N}, prec={prec} bits, {len(panels) * N * N} nodes")
    fr_s = [[[str(x) for x in v] for v in f] for f in frames]
    order = sorted(range(len(panels)), key=lambda i_: i_ % max(procs, 1))
    chunks = [[panels[i_] for i_ in range(len(panels)) if i_ % (4 * procs) == c_] for c_ in range(4 * procs)]
    chunks = [c_ for c_ in chunks if c_]
    jobs = [(fr_s, str(nu), N, prec, c_) for c_ in chunks]
    if procs > 1:
        import multiprocessing as mp
        with mp.Pool(procs) as pool:
            res = pool.map(worker, jobs, chunksize=1)
    else:
        res = [worker(j_) for j_ in jobs]
    ctx.prec = prec
    def acc_c(idx, nr):
        out = [[acb(0) for _ in range(J)] for _ in range(nr)]
        for r_ in res:
            M = r_[idx]
            for a_ in range(nr):
                for b_ in range(J):
                    out[a_][b_] = out[a_][b_] + acb(ints_to_arb(M[a_][b_][0]), ints_to_arb(M[a_][b_][1]))
        return out
    def acc_r(idx, nr):
        out = [[arb(0) for _ in range(J)] for _ in range(nr)]
        for r_ in res:
            M = r_[idx]
            for a_ in range(nr):
                for b_ in range(J):
                    out[a_][b_] = out[a_][b_] + ints_to_arb(M[a_][b_])
        return out
    A = acc_c(0, J); B = acc_c(1, J); mv = acc_c(2, 1)[0]
    EA = acc_r(3, J); Em = acc_r(4, 1)[0]
    box = acb(arb(0, 1), arb(0, 1))
    maxerr = 0.0
    for a_ in range(J):
        for b_ in range(J):
            e = EA[a_][b_].upper()
            maxerr = max(maxerr, float(e))
            A[a_][b_] = A[a_][b_] + e * box; B[a_][b_] = B[a_][b_] + e * box
        mv[a_] = mv[a_] + Em[a_].upper() * box
    return A, B, mv, dict(n_panels=len(panels), n_nodes=len(panels) * N * N, N=N, prec=prec, tol=tol,
                          max_quadrature_error_bound=maxerr)

def enclose_quotient(frames, eps, coef, A, B, mv):
    """quotient of the pair with exact rational real coefficients coef (order per frame: Re G, Im G, Re K, Im K)"""
    from flint import arb, acb, fmpq
    J = len(frames)
    nu = Fr(-3, 2) + eps
    def C(z):
        return acb(arb(_fq(z[0])), arb(_fq(z[1])))
    eta = []; vv = []
    for j in range(J):
        p, q, n = frames[j]
        gam = (coef[4 * j], -coef[4 * j + 1]); dlt = (coef[4 * j + 2], -coef[4 * j + 3])
        eta.append(cmul((Fr(0), Fr(1)), dlt))                      # h-coefficient of s_j:  i * delta_j
        vv.append([cadd(cmul(gam, (p[c], q[c])), cmul(dlt, (n[c], Fr(0)))) for c in range(3)])   # gamma a + delta n
    H = acb(0); G = acb(0); m = acb(0)
    for j in range(J):
        m = m + C(eta[j]) * mv[j]
        for k in range(J):
            H = H + C(cmul(eta[j], eta[k])) * A[j][k] + C(cmul(eta[j], cconj(eta[k]))) * B[j][k]
            vvA = (Fr(0), Fr(0)); vvB = (Fr(0), Fr(0))
            for c in range(3):
                vvA = cadd(vvA, cmul(vv[j][c], vv[k][c])); vvB = cadd(vvB, cmul(vv[j][c], cconj(vv[k][c])))
            G = G + C(vvA) * A[j][k] + C(vvB) * B[j][k]
    Hf = H.real / 2; Gf = G.real / 2                                 # face sums of h^2 and |g|^2
    mean = m.real / arb(_fq(nu + 3))                                # mean of h over the cube (|Q| = 1)
    e2 = arb(_fq(2 * eps))
    num = Hf - Gf - e2 * mean * mean; den = Hf + Gf - e2 * mean * mean
    if not (den > 0):
        raise RuntimeError('denominator not certified positive')
    quot = num / den
    return quot, dict(int_h2=(Hf / e2), int_g2=(Gf / e2), mean_h=mean)

def arb_lower_fraction(x):
    lo = x.lower(); mm, me = lo.man_exp()
    return Fr(int(mm)) * Fr(2) ** int(me)

def arb_upper_fraction(x):
    up = x.upper(); mm, me = up.man_exp()
    return Fr(int(mm)) * Fr(2) ** int(me)

def floor_dec(q, nd=12):
    s = 10 ** nd
    return Fr((q.numerator * s) // q.denominator, s)

def sqrt_up(t, nd=12):
    s = 10 ** (2 * nd); a, b = t.numerator * s, t.denominator
    m = isqrt(a // b)
    while m * m * b < a:
        m += 1
    return Fr(m, 10 ** nd)

def dec_str(q, nd=12):
    s = 10 ** nd; v = q * s; assert v.denominator == 1
    v = int(v); sign = '-' if v < 0 else ''; v = abs(v)
    return f"{sign}{v // s}.{v % s:0{nd}d}"


# =====================================================================================================
#     NEW (ess. spectrum): the eps -> 0 limit of the vertex-singular quotient, enclosed at nu = -3/2
# =====================================================================================================
#
# For a fixed real coefficient vector c, let F_eps = Re sum_j (gamma_j G_j + delta_j K_j) with nu = -3/2 + eps.
# With Phi_h(nu), Phi_g(nu) the sums over the three far faces {x_i = 1} of h^2 and |g|^2,
#      int_Q h^2 = Phi_h / (2 eps),   int_Q |g|^2 = Phi_g / (2 eps),
# and the quotient of the mean-corrected pair tends, as eps -> 0+, to
#      Q_0(c) = (Phi_h - Phi_g) / (Phi_h + Phi_g)  evaluated at nu = -3/2 exactly.
# Phi_h, Phi_g are quadratic forms c^T H c, c^T G c with real 4J x 4J Gram matrices H, G of the real basis
#      phi_{4j+0} = Re(s_j (0,a_j)), phi_{4j+1} = Im(s_j (0,a_j)), phi_{4j+2} = Re(s_j (i,n_j)), phi_{4j+3} = Im(s_j (i,n_j)),
# assembled exactly (rational multipliers) from the enclosed complex face sums A_jk = sum int s_j s_k,
# B_jk = sum int s_j conj(s_k):
#      Re(s_j w) . Re(s_k w') = 1/2 Re( (w.w') s_j s_k + (w.conj w') s_j conj(s_k) ).
# This is the same basis and ordering as in enclose_quotient above (Re(gamma z) = c0 Re z + c1 Im z for
# gamma = c0 - i c1).

def basis_w(frame):
    """the four complex 4-vectors w (entries Gaussian rationals (re,im)) with phi = Re(s_j w)"""
    p, q, n = frame
    Z = Fr(0)
    a = [(p[c], q[c]) for c in range(3)]
    w0 = [(Z, Z)] + a                                    # G = s (0,a)
    w2 = [(Z, Fr(1))] + [(n[c], Z) for c in range(3)]    # K = s (i,n)
    mi = (Z, Fr(-1))
    w1 = [cmul(mi, z) for z in w0]                       # Im z = Re(-i z)
    w3 = [cmul(mi, z) for z in w2]
    return [w0, w1, w2, w3]

def real_gram(frames, A, B, prec=160):
    """rigorous ball matrices H_rt = sum_faces int h_r h_t,  G_rt = sum_faces int g_r . g_t  at nu = -3/2"""
    from flint import arb, acb, arb_mat, ctx
    ctx.prec = prec
    J = len(frames); n = 4 * J
    W = [w for f in frames for w in basis_w(f)]
    def C(z):
        return acb(arb(_fq(z[0])), arb(_fq(z[1])))
    H = arb_mat(n, n); G = arb_mat(n, n)
    half = arb(_fq(Fr(1, 2)))
    for r in range(n):
        jr = r // 4; wr = W[r]
        for t in range(r, n):
            jt = t // 4; wt = W[t]
            a = A[jr][jt]; b = B[jr][jt]
            hA = cmul(wr[0], wt[0]); hB = cmul(wr[0], cconj(wt[0]))
            gA = (Fr(0), Fr(0)); gB = (Fr(0), Fr(0))
            for c_ in range(1, 4):
                gA = cadd(gA, cmul(wr[c_], wt[c_])); gB = cadd(gB, cmul(wr[c_], cconj(wt[c_])))
            hv = (C(hA) * a + C(hB) * b).real * half
            gv = (C(gA) * a + C(gB) * b).real * half
            H[r, t] = hv; H[t, r] = hv; G[r, t] = gv; G[t, r] = gv
    return H, G

def mid_np(M):
    return np.array([[float(M[i, j].mid()) for j in range(M.ncols())] for i in range(M.nrows())])

def ritz_highprec(H, G, prec=256, iters=6, log=print):
    """PROPOSES the coefficient vector (not on the proof path): double-precision generalized eigenvector of
       (H-G, H+G) on the midpoints, refined by inverse iteration with the midpoint matrices at `prec` bits."""
    from flint import arb, arb_mat, ctx
    Hm = mid_np(H); Gm = mid_np(G)
    N = Hm - Gm; M = Hm + Gm
    d = 1 / np.sqrt(np.diag(M))
    Ms = M * d[:, None] * d[None, :]; Ns = N * d[:, None] * d[None, :]
    em, Em = np.linalg.eigh(Ms)
    keep = em > 1e-13 * em[-1]
    Wm = Em[:, keep] / np.sqrt(em[keep])
    ev, V = np.linalg.eigh(Wm.T @ Ns @ Wm)
    x = d * (Wm @ V[:, -1])
    lam_f = float(ev[-1]); gap_f = float(ev[-1] - ev[-2])
    log(f"  double Ritz {lam_f:.15f}, gap to 2nd {gap_f:.3e}, kept {int(keep.sum())}/{len(keep)}, cond(M_scaled) {em[-1]/em[0]:.2e}")
    ctx.prec = prec
    n = len(x)
    Nb = arb_mat(n, n); Mb = arb_mat(n, n)
    for i in range(n):
        for j in range(n):
            Nb[i, j] = H[i, j].mid() - G[i, j].mid(); Mb[i, j] = H[i, j].mid() + G[i, j].mid()
    mu = arb(lam_f) + arb(1e-9)
    Sh = Nb - Mb * mu
    xv = arb_mat([[arb(float(v))] for v in x / np.abs(x).max()])
    hist = []
    for it in range(iters):
        try:
            y = Sh.solve(Mb * xv)
        except Exception:
            y = Sh.solve(Mb * xv, nonstop=True)
        mx = max(abs(float(y[i, 0].mid())) for i in range(n))
        xv = arb_mat([[arb(y[i, 0].mid()) / arb(mx)] for i in range(n)])
        xv = arb_mat([[arb(xv[i, 0].mid())] for i in range(n)])
        num = (xv.transpose() * Nb * xv)[0, 0]; den = (xv.transpose() * Mb * xv)[0, 0]
        rq = num / den
        hist.append(rq.mid().str(40))
        log(f"  inverse iteration {it}: RQ(midpoints) {rq.mid().str(35)}")
    return xv, dict(ritz_double=lam_f, gap_double=gap_f, kept_double=int(keep.sum()), inverse_iteration_RQ=hist)

def dyadic_round(xv, bits=80):
    out = []
    for i in range(xv.nrows()):
        m = xv[i, 0].mid()
        mm, me = m.man_exp()
        v = Fr(int(mm)) * Fr(2) ** int(me)
        out.append(Fr(round(v * 2 ** bits), 2 ** bits))
    return out

def enclose_limit_quotient(H, G, coef, prec=160):
    """RIGOROUS: Q_0 = (c^T H c - c^T G c)/(c^T H c + c^T G c) with exact dyadic c and the ball matrices H, G"""
    from flint import arb, arb_mat, ctx
    ctx.prec = prec
    cv = arb_mat([[arb(_fq(v))] for v in coef])
    for i in range(len(coef)):
        assert cv[i, 0].rad() == 0, 'coefficient not exactly representable'
    Ph = (cv.transpose() * H * cv)[0, 0]; Pg = (cv.transpose() * G * cv)[0, 0]
    if not (Ph > 0):
        raise RuntimeError('Phi_h(-3/2) not certified positive')
    den = Ph + Pg
    if not (den > 0):
        raise RuntimeError('denominator not certified positive')
    return (Ph - Pg) / den, Ph, Pg

def ceil_dec(q, nd=12):
    s = 10 ** nd
    return Fr(-((-q.numerator * s) // q.denominator), s)

# additional, denser trial spaces (same construction as S6/S7, longer corner families)
SPACES.update({
    'S8': dict(K=9, geo=(0.6, 0.5, 22)),
    'S9': dict(K=9, geo=(0.6, 0.5, 26)),
    'S10': dict(K=13, geo=(0.6, 0.5, 22, (-0.3, 0.0, 0.3))),
})

def run_limit(space, N=24, prec=160, tol=1e-22, procs=1, ritz_prec=256, log=print):
    t0 = time.time()
    frames = build_frames(space)
    ok = check_frames_exact(frames)
    if not ok:
        raise RuntimeError('exact frame identities failed')
    pmin = min(min(f[0]) for f in frames)
    nu = Fr(-3, 2)
    log(f"[{space}] J={len(frames)}, nu=-3/2 exactly, min p-component {float(pmin):.3e}")
    A, B, mv, info = enclose_face_sums(frames, nu, N=N, prec=prec, tol=tol, procs=procs, log=log)
    t1 = time.time()
    H, G = real_gram(frames, A, B, prec=prec)
    xv, rinfo = ritz_highprec(H, G, prec=ritz_prec, log=log)
    coef = dyadic_round(xv)
    quot, Ph, Pg = enclose_limit_quotient(H, G, coef, prec=prec)
    lo = arb_lower_fraction(quot); up = arb_upper_fraction(quot)
    klo = floor_dec(lo)
    res = dict(space=space, K_axis=SPACES[space]['K'], corner_family=SPACES[space]['geo'], J=len(frames),
               n_real_coefficients=4 * len(frames), nu='-3/2', frames_exact_identities_ok=ok,
               min_p_component=float(pmin),
               limit_quotient_enclosure=quot.str(32), limit_quotient_lower=float(lo), limit_quotient_upper=float(up),
               limit_quotient_radius=float(up - lo) / 2,
               L_star_lower_ENCLOSED=dec_str(klo),
               inf_sigma_ess_upper_ENCLOSED=dec_str(ceil_dec((1 - klo) / 2)),
               Phi_h=Ph.str(25), Phi_g=Pg.str(25), Phi_h_lower=float(arb_lower_fraction(Ph)),
               ritz=rinfo, quadrature=info, seconds_quadrature=t1 - t0, seconds_total=time.time() - t0,
               frames=[[[f"{x.numerator}/{x.denominator}" for x in v] for v in f] for f in frames],
               coefficients=[f"{c.numerator}/{c.denominator}" for c in coef],
               coefficient_order='per frame j: Re G_j, Im G_j, Re K_j, Im K_j (phi = Re(s_j w), see basis_w)')
    log(f"[{space}] ENCLOSED limit quotient {quot.str(25)} => kappa_ess >= {res['L_star_lower_ENCLOSED']}, "
        f"inf sigma_ess(S) <= {res['inf_sigma_ess_upper_ENCLOSED']}  ({time.time()-t0:.0f}s)")
    return res, (frames, coef)

def check_eps(frames, coef, eps, N=24, prec=160, tol=1e-22, procs=1, log=print):
    """consistency check (not needed for the theorem): rigorous quotient of the SAME coefficients at nu=-3/2+eps,
       including the mean correction (enclose_quotient of the original script)."""
    nu = Fr(-3, 2) + eps
    A, B, mv, info = enclose_face_sums(frames, nu, N=N, prec=prec, tol=tol, procs=procs, log=log)
    quot, parts = enclose_quotient(frames, eps, coef, A, B, mv)
    return dict(eps=str(eps), quotient_enclosure=quot.str(30), mean_h=parts['mean_h'].str(15))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--spaces', default='S2')
    ap.add_argument('--N', type=int, default=24)
    ap.add_argument('--prec', type=int, default=160)
    ap.add_argument('--tol', type=float, default=1e-22)
    ap.add_argument('--procs', type=int, default=1)
    ap.add_argument('--check_eps', default='')
    ap.add_argument('--out', default='lbb3d_ess_results.json')
    a = ap.parse_args()
    def log(msg):
        print(msg, flush=True)
    import flint, platform
    env = dict(python=sys.version, flint=flint.__version__, numpy=np.__version__, cmdline=' '.join(sys.argv))
    rows = []
    for sp in a.spaces.split(','):
        res, (frames, coef) = run_limit(sp, N=a.N, prec=a.prec, tol=a.tol, procs=a.procs, log=log)
        if a.check_eps:
            res['eps_checks'] = []
            for e in a.check_eps.split(','):
                chk = check_eps(frames, coef, Fr(e), N=a.N, prec=a.prec, tol=a.tol, procs=a.procs, log=log)
                log(f"  check eps={e}: quotient {chk['quotient_enclosure']}")
                res['eps_checks'].append(chk)
        rows.append(res)
        json.dump(dict(kind='ess_vertex_limit', env=env, rows=rows), open(a.out, 'w'), indent=1)
    log('DONE_MARKER')

if __name__ == '__main__':
    main()
