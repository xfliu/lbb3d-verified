#!/usr/bin/env python3
"""
L-prism  Omega = L x (0,1),  L = (-1,1)^2 \ [0,1)^2 :  trial pairs  F = P + S  with
  P : exact rational admissible polynomial pair (Cauchy-Kovalevskaya extension, from lbb3d_trial.py),
  S : real combination of re-entrant-edge-singular admissible pairs built from harmonic potentials.

Edge-singular potentials (rotated frame: zeta = xi + i eta = c (x + i y), c = exp(-i 5pi/4), so that the
domain occupies arg(zeta) in (-3pi/4, 3pi/4); z' = z - 1/2):
     u_{mu,p,k} = sum_n c_n zeta^{mu+p+n} zbar^n z'^{k-2n},  c_0 = 1,
     c_{n+1} = -c_n (k-2n)(k-2n-1) / (4 (mu+p+n+1)(n+1))          =>  Delta u = 0 exactly
(Delta = 4 d_zeta d_zbar + d_z'^2;  zeta^mu = exp(mu Log zeta), principal branch, cut outside Omega).
Admissible pairs from a harmonic u:  P_0(u) = (0, grad u),  P_j(u) = (d_j u, grad u x e_j)  (j = xi, eta, z').
Real pairs: Re(F), Re(iF).  The identities grad h = curl g, div g = 0 are checked EXACTLY (Gaussian rationals)
term by term in the rotated frame.  Back-rotation (x -> Qx, g -> Q^T g(Qx), det Q = 1) preserves the pair space
and both norms.

Integrals: every component is Re(zeta^{mu-1} Pi(x,y,z')) with a complex polynomial Pi.  The z'-integrals are exact.
The 2D moments  int_L x^i y^j K(x,y),  K in {zeta^g, zeta^a conj(zeta)^b}  (homogeneous of degree D > -2)
are reduced by Euler's identity to the four far edges of L (x.n = 1 there, x.n = 0 on the edges through 0):
     int_L f = 1/(D+2) * int_{far edges} f ds,
and the edge integrals (integrands analytic in a neighbourhood of each edge) are enclosed with Arb's rigorous
Gauss-Legendre integration acb.integral (python-flint).

Rigorous quotient: exact rational poly-poly part (exact_forms of lbb3d_trial.py), Arb balls for the cross and
singular-singular parts, exact z'-moments, mean of h removed exactly; lower end point of the ball rounded down.
"""
import sys, os, json, time, math, argparse, itertools, hashlib
from fractions import Fraction as Fr
import numpy as np
import flint
from flint import arb, acb, acb_mat, arb_mat, ctx

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lbb3d_trial as T

# ------------------------------------------------------------------------------------------------
# Gaussian rationals
# ------------------------------------------------------------------------------------------------
class GQ:
    __slots__ = ('re', 'im')
    def __init__(self, re=0, im=0):
        self.re = Fr(re); self.im = Fr(im)
    def __add__(s, o):
        o = o if isinstance(o, GQ) else GQ(o); return GQ(s.re + o.re, s.im + o.im)
    __radd__ = __add__
    def __sub__(s, o):
        o = o if isinstance(o, GQ) else GQ(o); return GQ(s.re - o.re, s.im - o.im)
    def __neg__(s): return GQ(-s.re, -s.im)
    def __mul__(s, o):
        o = o if isinstance(o, GQ) else GQ(o)
        return GQ(s.re * o.re - s.im * o.im, s.re * o.im + s.im * o.re)
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = o if isinstance(o, GQ) else GQ(o)
        n = o.re * o.re + o.im * o.im
        return GQ((s.re * o.re + s.im * o.im) / n, (s.im * o.re - s.re * o.im) / n)
    def iszero(s): return s.re == 0 and s.im == 0
    def conj(s): return GQ(s.re, -s.im)
    def to_acb(s): return acb(arb(s.re.numerator) / s.re.denominator, arb(s.im.numerator) / s.im.denominator)
    def __repr__(s): return f"({s.re}{'+' if s.im >= 0 else '-'}{abs(s.im)}i)"

I_ = GQ(0, 1)

# term dict: key (m, a, b, k) -> GQ, meaning zeta^{mu_m + a} zbar^b z'^k
def tadd(p, q, s=GQ(1)):
    r = dict(p)
    for k, v in q.items():
        r[k] = r.get(k, GQ(0)) + s * v
    return {k: v for k, v in r.items() if not v.iszero()}

def tscale(p, s):
    return {k: s * v for k, v in p.items() if not (s * v).iszero()}

def d_zeta(p, MU):
    q = {}
    for (m, a, b, k), v in p.items():
        e = MU[m] + a
        q[(m, a - 1, b, k)] = q.get((m, a - 1, b, k), GQ(0)) + e * v
    return {k: v for k, v in q.items() if not v.iszero()}

def d_zbar(p):
    q = {}
    for (m, a, b, k), v in p.items():
        if b > 0:
            q[(m, a, b - 1, k)] = q.get((m, a, b - 1, k), GQ(0)) + b * v
    return {k: v for k, v in q.items() if not v.iszero()}

def d_z(p):
    q = {}
    for (m, a, b, k), v in p.items():
        if k > 0:
            q[(m, a, b, k - 1)] = q.get((m, a, b, k - 1), GQ(0)) + k * v
    return q

def d_xi(p, MU):  return tadd(d_zeta(p, MU), d_zbar(p))
def d_eta(p, MU): return tscale(tadd(d_zeta(p, MU), d_zbar(p), GQ(-1)), I_)
def grad(p, MU):  return [d_xi(p, MU), d_eta(p, MU), d_z(p)]

def potential(m, p, k, MU):
    """harmonic u = sum_n c_n zeta^{mu+p+n} zbar^n z'^{k-2n}"""
    u = {}
    cn = GQ(1); n = 0
    while k - 2 * n >= 0:
        u[(m, p + n, n, k - 2 * n)] = cn
        if k - 2 * n < 2:
            break
        cn = cn * GQ(-(k - 2 * n) * (k - 2 * n - 1)) / (GQ(4 * (n + 1)) * (MU[m] + p + n + 1))
        n += 1
    return u

def laplacian(u, MU):
    return tadd(tscale(d_zeta(d_zbar(u), MU), GQ(4)), d_z(d_z(u)))

def pair_from_potential(u, op, MU):
    """op 0: (0, grad u); op j=1,2,3: (d_j u, grad u x e_j).  Returns [h, g1, g2, g3] (rotated frame)."""
    G = grad(u, MU)
    if op == 0:
        return [{}, G[0], G[1], G[2]]
    j = op - 1
    # grad u x e_j :  (G x e)_i = eps_{i l j} G_l
    gx = [{}, {}, {}]
    for i in range(3):
        for l in range(3):
            e = eps(i, l, j)
            if e:
                gx[i] = tadd(gx[i], G[l], GQ(e))
    return [G[j], gx[0], gx[1], gx[2]]

def eps(i, j, k):
    if (i, j, k) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)): return 1
    if (i, j, k) in ((0, 2, 1), (2, 1, 0), (1, 0, 2)): return -1
    return 0

def pde_check(F, MU):
    h, g1, g2, g3 = F
    gh = grad(h, MU); G1 = grad(g1, MU); G2 = grad(g2, MU); G3 = grad(g3, MU)
    curl = [tadd(G3[1], G2[2], GQ(-1)), tadd(G1[2], G3[0], GQ(-1)), tadd(G2[0], G1[1], GQ(-1))]
    r = [tadd(gh[i], curl[i], GQ(-1)) for i in range(3)]
    div = tadd(tadd(G1[0], G2[1]), G3[2])
    return all(len(x) == 0 for x in r) and len(div) == 0

# ------------------------------------------------------------------------------------------------
# singular basis
# ------------------------------------------------------------------------------------------------
def parse_mu(s):
    """'a/b' or 'a/b+c/di' style:  re[,im] as fractions separated by ':'  e.g. '533/1000' or '951/1000:83/1000'"""
    parts = s.split(':')
    return GQ(Fr(parts[0]), Fr(parts[1]) if len(parts) > 1 else 0)

def singular_basis(MU, Dsing, zpar_h=0):
    """real singular pairs of class 'h even in z'' (zpar_h=0).  Returns list of dict(m,p,k,op,phase,F)
       F in rotated frame (term dicts), with the phase (1 or i) already applied."""
    out = []
    if isinstance(Dsing, str) and ':' in Dsing:
        Pm, Km = (int(t) for t in Dsing.split(':'))
        pk = [(p, k) for p in range(Pm + 1) for k in range(Km + 1)]
    else:
        Dsing = int(Dsing)
        pk = [(p, k) for p in range(Dsing + 1) for k in range(Dsing + 1 - p)]
    for m in range(len(MU)):
        for (p, k) in pk:
            if True:
                ops = (0, 3) if k % 2 == 1 else (1, 2)
                if zpar_h == 1:
                    ops = (1, 2) if k % 2 == 1 else (0, 3)
                u = potential(m, p, k, MU)
                for op in ops:
                    F = pair_from_potential(u, op, MU)
                    if all(len(c) == 0 for c in F):
                        continue
                    for ph in (GQ(1), I_):
                        out.append(dict(m=m, p=p, k=k, op=op, phase=ph,
                                        F=[tscale(c, ph) for c in F], u=u))
    return out

# ------------------------------------------------------------------------------------------------
# conversion to the original frame:  component = Re( zeta^{mu_m - 1} * Pi_m(x,y,z') ),  Pi with acb coefficients
# ------------------------------------------------------------------------------------------------
def setup_consts():
    s2 = arb(2).sqrt() / 2
    c = acb(-s2, s2)                 # exp(-i 5 pi/4)
    cb = acb(-s2, -s2)
    return dict(c=c, cb=cb, cos0=-s2, sin0=-s2)

def binom(n, k): return math.comb(n, k)

_expand_cache = {}
def expand_xy(A, B):
    """(x+iy)^A (x-iy)^B = sum coef x^i y^j ; returns dict {(i,j): GQ-int}"""
    key = (A, B)
    if key in _expand_cache:
        return _expand_cache[key]
    out = {}
    ip = [GQ(1), GQ(0, 1), GQ(-1), GQ(0, -1)]
    for r in range(A + 1):
        for s in range(B + 1):
            co = GQ(binom(A, r) * binom(B, s)) * ip[r % 4] * ip[(-s) % 4]
            kk = (A - r + B - s, r + s)
            out[kk] = out.get(kk, GQ(0)) + co
    out = {k: v for k, v in out.items() if not v.iszero()}
    _expand_cache[key] = out
    return out

def to_original(F, K):
    """F rotated-frame pair (4 term dicts).  Returns list of 4 dicts  m -> {(i,j,k): acb}  (original frame)."""
    c, cb = K['c'], K['cb']
    cpow = {}
    def cp(n):  # c^n c̄^0 for n>=0 and handles via exponent difference: c^A cb^B = c^(A-B) since |c|=1
        if n not in cpow:
            cpow[n] = c ** n if n >= 0 else cb ** (-n)
        return cpow[n]
    comps = []
    for t in F:
        D = {}
        for (m, a, b, k), v in t.items():
            A = a + 1; B = b
            fac = v.to_acb() * cp(A - B)
            for (i, j), co in expand_xy(A, B).items():
                dm = D.setdefault(m, {})
                key = (i, j, k)
                dm[key] = dm.get(key, acb(0)) + fac * co.to_acb()
        comps.append(D)
    h, g1, g2, g3 = comps
    co, si = K['cos0'], K['sin0']
    def lin(A, B, a, b):   # a*A + b*B
        out = {}
        for m in set(A) | set(B):
            dm = {}
            for key, v in A.get(m, {}).items():
                dm[key] = dm.get(key, acb(0)) + a * v
            for key, v in B.get(m, {}).items():
                dm[key] = dm.get(key, acb(0)) + b * v
            out[m] = dm
        return out
    G1 = lin(g1, g2, co, -si)
    G2 = lin(g1, g2, si, co)
    return [h, G1, G2, g3]

# ------------------------------------------------------------------------------------------------
# rigorous 2D moments over L via far edges
# ------------------------------------------------------------------------------------------------
EDGES = [  # (x(t), y(t)) as (ax, bx, ay, by): x = ax + bx t, y = ay + by t ; t-range
    ((-1, 0, 0, 1), (-1, 1)),   # x = -1, y = t
    ((0, 1, -1, 0), (-1, 1)),   # y = -1, x = t
    ((0, 1, 1, 0), (-1, 0)),    # y = 1, x = t
    ((1, 0, 0, 1), (-1, 0)),    # x = 1, y = t
]

def edge_moments(alpha, beta, nmax, K, prec):
    """for kernel zeta^alpha * zbar^beta (principal branches; zbar = conj zeta on real points):
       returns list over edges of lists [int t^n K dt, n=0..nmax] (acb balls)."""
    c, cb = K['c'], K['cb']
    out = []
    for (ax, bx, ay, by), (t0, t1) in EDGES:
        row = []
        for n in range(nmax + 1):
            def f(t, analytic, n=n):
                x = ax + bx * t; y = ay + by * t
                z = c * (x + acb(0, 1) * y)
                zb = cb * (x - acb(0, 1) * y)
                L1 = z.log(analytic=analytic)
                v = alpha * L1
                if beta is not None:
                    v = v + beta * zb.log(analytic=analytic)
                return v.exp() * t ** n if n > 0 else v.exp()
            row.append(acb.integral(f, t0, t1))
        out.append(row)
    return out

def moments2d(alpha, beta, dmax, K, prec):
    """M[(i,j)] = int_L x^i y^j zeta^alpha zbar^beta dxdy for i+j <= dmax (acb balls)."""
    em = edge_moments(alpha, beta, dmax, K, prec)
    deg0 = alpha + (beta if beta is not None else 0)
    M = {}
    for i in range(dmax + 1):
        for j in range(dmax + 1 - i):
            # edge contributions: x=-1,y=t: (-1)^i t^j ; y=-1,x=t: t^i (-1)^j ; y=1,x=t: t^i ; x=1,y=t: t^j
            s = ((-1) ** i) * em[0][j] + ((-1) ** j) * em[1][i] + em[2][i] + em[3][j]
            M[(i, j)] = s / (deg0 + i + j + 2)
    return M

def zmom(k):
    """exact int_{-1/2}^{1/2} z^k dz"""
    return Fr(0) if k % 2 else Fr(1, 2 ** k * (k + 1))

def arbq(q):
    q = Fr(q)
    return arb(q.numerator) / q.denominator

# ------------------------------------------------------------------------------------------------
# float evaluation (for checks)
# ------------------------------------------------------------------------------------------------
def eval_float(comp_m, MUc, x, y, z):
    """comp_m: m -> {(i,j,k): acb} ; returns float array of Re(sum_m zeta^{mu_m-1} Pi_m)"""
    w = x + 1j * y
    zeta = np.exp(-1j * 5 * np.pi / 4) * w
    tot = np.zeros(np.shape(x), dtype=complex)
    for m, terms in comp_m.items():
        P = np.zeros(np.shape(x), dtype=complex)
        for (i, j, k), v in terms.items():
            P = P + complex(v) * x ** i * y ** j * z ** k
        tot = tot + np.exp((MUc[m] - 1) * np.log(zeta)) * P
    return tot.real

def fd_check(Forig, MUc, nsamp=40, step=1e-5, seed=1):
    rng = np.random.default_rng(seed)
    pts = []
    while len(pts) < nsamp:
        x, y = rng.uniform(-1, 1, 2)
        if x >= 0 and y >= 0: continue
        if math.hypot(x, y) < 0.05: continue
        pts.append((x, y, rng.uniform(-0.5, 0.5)))
    pts = np.array(pts)
    def E(c, P): return eval_float(Forig[c], MUc, P[:, 0], P[:, 1], P[:, 2])
    def D(c, ax):
        e = np.zeros(3); e[ax] = step
        return (E(c, pts + e) - E(c, pts - e)) / (2 * step)
    gh = [D(0, a) for a in range(3)]
    curl = [D(3, 1) - D(2, 2), D(1, 2) - D(3, 0), D(2, 0) - D(1, 1)]
    div = D(1, 0) + D(2, 1) + D(3, 2)
    scale = max(max(np.max(np.abs(D(c, a))) for c in range(4) for a in range(3)), 1e-300)
    return float(max(np.max(np.abs(np.array(gh) - np.array(curl))), np.max(np.abs(div))) / scale)

# ================================================================================================
#                       enriched Rayleigh-Ritz (float) and rigorous certificate
# ================================================================================================
DOM = 'lprism'
SYM = (None, None, 1)

def acb2c(z):
    return complex(float(z.real.mid()), float(z.imag.mid()))

class Setup:
    def __init__(self, d, MU, Dsing, prec=200, log=print):
        ctx.prec = prec
        self.d, self.MU, self.Dsing, self.log = d, MU, Dsing, log
        self.K = setup_consts()
        t0 = time.time()
        B = singular_basis(MU, Dsing)
        self.exact_lap = all(len(laplacian(b['u'], MU)) == 0 for b in B)
        self.exact_pde = all(pde_check(b['F'], MU) for b in B)
        if not (self.exact_lap and self.exact_pde):
            raise RuntimeError('exact admissibility check failed')
        self.B = B
        self.Forig = [to_original(b['F'], self.K) for b in B]
        mons = set()
        for Fo in self.Forig:
            for comp in Fo:
                for m, t in comp.items():
                    mons |= set(t.keys())
        self.mons = sorted(mons)
        self.mon_index = {k: n for n, k in enumerate(self.mons)}
        self.Dxy = max(i + j for (i, j, k) in self.mons)
        self.Kz = max(k for (i, j, k) in self.mons)
        nm, ns, nmu = len(self.mons), len(B), len(MU)
        # float coefficient matrices A[m][c] (ns x nmon)
        self.A = [[np.zeros((ns, nm), dtype=complex) for c in range(4)] for m in range(nmu)]
        for s, Fo in enumerate(self.Forig):
            for c in range(4):
                for m, t in Fo[c].items():
                    for key, v in t.items():
                        self.A[m][c][s, self.mon_index[key]] = acb2c(v)
        log(f"[sing] {ns} singular pairs, {nm} monomials, Dxy={self.Dxy}, Kz={self.Kz}, exact checks ok "
            f"({time.time()-t0:.1f}s)")
        # rigorous moments
        t0 = time.time()
        MUa = [mu.to_acb() for mu in MU]
        self.MUa = MUa
        self.M1 = [moments2d(MUa[m] - 1, None, d + self.Dxy, self.K, prec) for m in range(nmu)]
        self.M11 = {}; self.M12 = {}
        for m in range(nmu):
            for n in range(m, nmu):
                self.M11[(m, n)] = moments2d(MUa[m] + MUa[n] - 2, None, 2 * self.Dxy, self.K, prec)
            for n in range(nmu):
                if n < m:
                    continue
                self.M12[(m, n)] = moments2d(MUa[m] - 1, MUa[n].conjugate() - 1, 2 * self.Dxy, self.K, prec)
        self.t_moments = time.time() - t0
        rads = [max(float(v.real.rad()), float(v.imag.rad())) for D in [*self.M1, *self.M11.values(), *self.M12.values()] for v in D.values()]
        self.max_moment_rad = max(rads)
        log(f"[sing] rigorous moments done ({self.t_moments:.1f}s), max radius {self.max_moment_rad:.2e}")

    def m11(self, m, n):
        return self.M11[(m, n)] if m <= n else self.M11[(n, m)]
    def m12(self, m, n, key):
        if m <= n:
            return self.M12[(m, n)][key]
        return self.M12[(n, m)][key].conjugate()

    # ------------------------------ float matrices ------------------------------
    def float_blocks(self, ps):
        d = self.d; nmu = len(self.MU); nm = len(self.mons); ns = len(self.B)
        mons = self.mons
        # Legendre coefficient matrix (orthonormal on (-1,1)), exact rationals -> arb
        P = T.legendre_coeffs(d)
        Lc = arb_mat(d + 1, d + 1)
        for a in range(d + 1):
            sc = (arb(2 * a + 1) / 2).sqrt()
            for i, ci in enumerate(P[a]):
                if ci != 0:
                    Lc[a, i] = sc * arbq(ci)
        Lca = acb_mat(Lc); LcaT = Lca.transpose()
        shifts = sorted(set((i, j) for (i, j, k) in mons))
        Tm = []
        for m in range(nmu):
            D = {}
            for (ip, jp) in shifts:
                Ms = acb_mat(d + 1, d + 1)
                for i in range(d + 1):
                    for j in range(d + 1 - i):
                        Ms[i, j] = self.M1[m][(i + ip, j + jp)]
                R = Lca * Ms * LcaT
                D[(ip, jp)] = np.array([[acb2c(R[a, b]) for b in range(d + 1)] for a in range(d + 1)])
            Tm.append(D)
        # z' Legendre moments (orthonormal on (-1/2,1/2))
        xg, wg = np.polynomial.legendre.leggauss(d + self.Kz + 2)
        zq = 0.5 * xg; wq = 0.5 * wg
        Lz = T.leg_orthonormal(d, zq, 0.5)
        Zleg = np.array([[np.sum(wq * Lz[cz] * zq ** k) for k in range(self.Kz + 1)] for cz in range(d + 1)])
        Z, idx, coff = ps['Z'], ps['idx'], ps['coff']
        CM = np.zeros((Z.shape[1], ns)); CN = np.zeros_like(CM)
        for c in range(4):
            I = idx[c]
            Bc = np.zeros((len(I), ns))
            for m in range(nmu):
                Q = np.zeros((len(I), nm), dtype=complex)
                for n_, (ip, jp, kp) in enumerate(mons):
                    TT = Tm[m][(ip, jp)]
                    Q[:, n_] = np.array([TT[a, b] * Zleg[cz, kp] for (a, b, cz) in I])
                Bc += (Q @ self.A[m][c].T).real
            Zc = Z[coff[c]:coff[c + 1]]
            blk = Zc.T @ Bc
            CM += blk; CN += blk if c == 0 else -blk
        # singular-singular
        GS = [np.zeros((ns, ns)) for c in range(4)]
        ii = np.array([k[0] for k in mons]); jj = np.array([k[1] for k in mons]); kk = np.array([k[2] for k in mons])
        Zz = np.array([float(zmom(k)) for k in range(2 * self.Kz + 1)])
        for m in range(nmu):
            for n in range(nmu):
                M11 = self.m11(m, n)
                W1 = np.zeros((nm, nm), dtype=complex); W2 = np.zeros((nm, nm), dtype=complex)
                for a_ in range(nm):
                    for b_ in range(nm):
                        zz = Zz[kk[a_] + kk[b_]]
                        if zz == 0:
                            continue
                        key = (ii[a_] + ii[b_], jj[a_] + jj[b_])
                        W1[a_, b_] = zz * acb2c(M11[key])
                        W2[a_, b_] = zz * acb2c(self.m12(m, n, key))
                for c in range(4):
                    Am = self.A[m][c]; An = self.A[n][c]
                    GS[c] += 0.5 * (Am @ W1 @ An.T + Am @ W2 @ An.conj().T).real
        MS = GS[0] + GS[1] + GS[2] + GS[3]; NS = GS[0] - GS[1] - GS[2] - GS[3]
        mus = np.zeros(ns)
        for m in range(nmu):
            vec = np.array([float(zmom(k)) * acb2c(self.M1[m][(i, j)]) for (i, j, k) in mons])
            mus += (self.A[m][0] @ vec).real
        return CM, CN, MS, NS, mus

    # ------------------------------ rigorous quotient ------------------------------
    def rigorous_quotient(self, Fpoly, coeffs):
        """Fpoly: exact admissible rational pair (4 dicts {(i,j,k): Fraction}, centred coords);
           coeffs: list of Fractions (one per singular pair).  Returns dict with arb results."""
        nmu = len(self.MU); mons = self.mons
        boxes = T.boxes_centred(DOM)
        t0 = time.time()
        H, G, Ih, vol = T.exact_forms(Fpoly, boxes)
        t_exact = time.time() - t0
        ca = [arbq(q) for q in coeffs]
        # combined singular coefficients sigma[m][c] : dict mon -> acb
        sig = [[dict() for c in range(4)] for m in range(nmu)]
        for s, Fo in enumerate(self.Forig):
            if coeffs[s] == 0:
                continue
            for c in range(4):
                for m, t in Fo[c].items():
                    D = sig[m][c]
                    for key, v in t.items():
                        D[key] = D.get(key, acb(0)) + ca[s] * v
        Zx = [arbq(zmom(k)) for k in range(2 * max(self.d, self.Kz) + self.Kz + 2)]
        # cross terms  int P_c S_c
        t0 = time.time()
        X = [arb(0)] * 4
        for c in range(4):
            Pc = [(k, arbq(v)) for k, v in Fpoly[c].items()]
            tot = acb(0)
            for m in range(nmu):
                M1 = self.M1[m]
                for (ip, jp, kp), sv in sig[m][c].items():
                    acc = acb(0)
                    for (i, j, k), pv in Pc:
                        z = Zx[k + kp]
                        if (k + kp) % 2:
                            continue
                        acc += pv * z * M1[(i + ip, j + jp)]
                    tot += sv * acc
            X[c] = tot.real
        t_cross = time.time() - t0
        # singular-singular
        t0 = time.time()
        SS = [arb(0)] * 4
        nm = len(mons)
        for m in range(nmu):
            for n in range(nmu):
                M11 = self.m11(m, n)
                W1 = acb_mat(nm, nm); W2 = acb_mat(nm, nm)
                for a_, (i1, j1, k1) in enumerate(mons):
                    for b_, (i2, j2, k2) in enumerate(mons):
                        if (k1 + k2) % 2:
                            continue
                        key = (i1 + i2, j1 + j2)
                        z = Zx[k1 + k2]
                        W1[a_, b_] = z * M11[key]
                        W2[a_, b_] = z * self.m12(m, n, key)
                for c in range(4):
                    if not sig[m][c] or not sig[n][c]:
                        continue
                    vm = acb_mat(1, nm); vn = acb_mat(nm, 1); vnc = acb_mat(nm, 1)
                    for key, v in sig[m][c].items():
                        vm[0, self.mon_index[key]] = v
                    for key, v in sig[n][c].items():
                        vn[self.mon_index[key], 0] = v
                        vnc[self.mon_index[key], 0] = v.conjugate()
                    val = (vm * W1 * vn)[0, 0] + (vm * W2 * vnc)[0, 0]
                    SS[c] = SS[c] + val.real / 2
        t_ss = time.time() - t0
        # mean of h
        Ihs = acb(0)
        for m in range(nmu):
            for (i, j, k), v in sig[m][0].items():
                Ihs += v * Zx[k] * self.M1[m][(i, j)]
        Hp = arbq(H); Gp = arbq(G); Ihp = arbq(Ih); V = arbq(vol)
        Htot = Hp + 2 * X[0] + SS[0]
        Gtot = Gp + 2 * (X[1] + X[2] + X[3]) + SS[1] + SS[2] + SS[3]
        Ihtot = Ihp + Ihs.real
        H0 = Htot - Ihtot * Ihtot / V
        q = (H0 - Gtot) / (H0 + Gtot)
        return dict(q=q, H0=H0, G=Gtot, poly_only_quot=float((H - Ih * Ih / vol - G) / (H - Ih * Ih / vol + G)),
                    t_exact=t_exact, t_cross=t_cross, t_ss=t_ss)

def arb_lower_fraction(x):
    lo = x.lower()
    m, e = lo.man_exp()
    m = int(m); e = int(e)
    return Fr(m * 2 ** e) if e >= 0 else Fr(m, 2 ** (-e))

def exact_poly_pair(u, ps, bits=96):
    """steps 0-2 of lbb3d_trial.exact_certificate: rational admissible pair from the float vector u"""
    dom = T.DOMAINS[DOM]
    idx, ridx, pinv = ps['idx'], ps['ridx'], ps['pinv']
    Lfr = dom['L']
    dmax = max(sum(a) for I in idx for a in I)
    P = T.legendre_coeffs(dmax)
    vv, hist = T.refine_rational(u, idx, ridx, Lfr, pinv)
    trace = [dict() for _ in range(4)]
    pos = 0
    for c in range(4):
        for a in idx[c]:
            val = vv[pos]; pos += 1
            if a[2] % 2 == 1 or val == 0:
                continue
            v = val * P[a[2]][0]
            for i, ci in enumerate(P[a[0]]):
                if ci == 0: continue
                for j, cj in enumerate(P[a[1]]):
                    if cj == 0: continue
                    trace[c][(i, j)] = trace[c].get((i, j), 0) + v * ci * cj / (Lfr[0] ** i * Lfr[1] ** j)
    mx = max((abs(v) for t in trace for v in t.values()), default=Fr(1))
    q = bits - (mx.numerator.bit_length() - mx.denominator.bit_length()) + 1
    scale = Fr(2) ** q
    tr_r = []
    for t in trace:
        tr = {}
        for k, v in t.items():
            r = Fr(round(v * scale)) / scale
            if r != 0:
                tr[k] = r
        tr_r.append(tr)
    F = T.ck_extend(tr_r)
    adm = T.is_admissible_exact(F)
    return F, tr_r, adm, hist

def dyadic(x, bits=60):
    if x == 0:
        return Fr(0)
    e = math.frexp(x)[1]
    sc = 2 ** (bits - e)
    return Fr(round(x * sc), sc)

def run(d, MU, Dsing, rtol=1e-12, prec=200, log=print, ps=None, setup=None, certify=True):
    t_all = time.time()
    if ps is None:
        t0 = time.time()
        ps = T.poly_space(DOM, d, SYM)
        log(f"[poly] d={d} dim={ps['Z'].shape[1]} ({time.time()-t0:.1f}s)")
    lam_p, v_p, cond_p, _ = T.top_eig(ps['M'], ps['N'], ps['mu'], False)
    log(f"[poly] polynomial Ritz value {lam_p:.12f}")
    S_ = setup or Setup(d, MU, Dsing, prec=prec, log=log)
    t0 = time.time()
    CM, CN, MS, NS, mus = S_.float_blocks(ps)
    t_blocks = time.time() - t0
    sc = 1 / np.sqrt(np.diag(MS))
    MS = MS * np.outer(sc, sc); NS = NS * np.outer(sc, sc); CM = CM * sc; CN = CN * sc; mus = mus * sc
    npz = ps['Z'].shape[1]
    Mt = np.block([[ps['M'], CM], [CM.T, MS]]); Nt = np.block([[ps['N'], CN], [CN.T, NS]])
    mut = np.concatenate([ps['mu'], mus])
    lam, v, cond, w = T.top_eig(Mt, Nt, mut, False, rtol=rtol)
    lam_s, _, _, _ = T.top_eig(MS, NS, mus, False, rtol=rtol)
    log(f"[ritz] d={d} Dsing={Dsing} nmu={len(MU)}: enriched {lam:.12f}  (poly {lam_p:.12f}, sing only {lam_s:.9f}) "
        f"cond {cond:.2e} blocks {t_blocks:.1f}s")
    res = dict(d=d, Dsing=str(Dsing), mu=[[str(m.re), str(m.im)] for m in MU], n_poly=int(npz), n_sing=len(S_.B),
               ritz_poly_float=lam_p, ritz_enriched_float=lam, ritz_sing_only_float=lam_s, condM=cond, rtol=rtol,
               exact_lap=S_.exact_lap, exact_pde=S_.exact_pde, max_moment_rad=S_.max_moment_rad,
               t_moments=S_.t_moments, t_blocks=t_blocks)
    if certify:
        u = ps['Z'] @ v[:npz]
        csing = v[npz:] * sc
        t0 = time.time()
        Fp, tr, adm, hist = exact_poly_pair(u, ps)
        t_poly = time.time() - t0
        coeffs = [dyadic(float(x)) for x in csing]
        R = S_.rigorous_quotient(Fp, coeffs)
        q = R['q']
        kl = T.floor_dec(arb_lower_fraction(q))
        bu = T.sqrt_up((1 - kl) / 2)
        res.update(cert=dict(poly_admissible_exact=adm, kappa_lower=T.dec_str(kl), beta_upper=T.dec_str(bu),
                             q_mid=float(q.mid()), q_rad=float(q.rad()), q_minus_ritz=float(q.mid()) - lam,
                             refinement_residuals=hist, t_polypair=t_poly, t_exact=R['t_exact'],
                             t_cross=R['t_cross'], t_ss=R['t_ss'], n_trace=sum(len(t) for t in tr)),
                   _cert=dict(trace=T.trace_to_json(tr), coeffs=[f"{c.numerator}/{c.denominator}" for c in coeffs]))
        log(f"[cert] d={d} Dsing={Dsing}: admissible poly={adm}  q in [{q.mid()} +/- {float(q.rad()):.2e}]  "
            f"kappa >= {T.dec_str(kl)}  beta <= {T.dec_str(bu)}  (cert-ritz {float(q.mid())-lam:.2e})")
    res['t_total'] = time.time() - t_all
    return res, ps, S_

def verify(results_file, certs_file, log=print, prec=200):
    """recompute every certified bound from the stored rational trace (exact CK extension) and the stored rational
       singular coefficients; the singular basis and the moments are rebuilt from (d, mu, Dsing)."""
    R = json.load(open(results_file)); C = json.load(open(certs_file))
    out = []
    for row, cert in zip(R['rows'], C):
        if cert is None or 'cert' not in row:
            continue
        MU = [GQ(Fr(a), Fr(b)) for a, b in row['mu']]
        St = Setup(row['d'], MU, row['Dsing'], prec=prec, log=log)
        tr = T.trace_from_json(cert['trace']); Fp = T.ck_extend(tr)
        adm = T.is_admissible_exact(Fp)
        coeffs = [Fr(int(a), int(b)) for a, b in (x.split('/') for x in cert['coeffs'])]
        Rq = St.rigorous_quotient(Fp, coeffs)
        kl = T.floor_dec(arb_lower_fraction(Rq['q'])); bu = T.sqrt_up((1 - kl) / 2)
        ok = adm and T.dec_str(kl) == row['cert']['kappa_lower'] and T.dec_str(bu) == row['cert']['beta_upper']
        log(f"[verify] d={row['d']} Dsing={row['Dsing']} admissible={adm} kappa>={T.dec_str(kl)} beta<={T.dec_str(bu)} matches={ok}")
        out.append(dict(d=row['d'], Dsing=row['Dsing'], admissible_exact=adm, kappa_lower=T.dec_str(kl),
                        beta_upper=T.dec_str(bu), matches_stored=ok))
    return out

def main():
    if len(sys.argv) > 1 and sys.argv[1] == 'verify':
        res = verify(sys.argv[2], sys.argv[3], log=lambda s: print(s, flush=True))
        json.dump(res, open(sys.argv[4], 'w'), indent=1)
        print('DONE_MARKER'); return
    ap = argparse.ArgumentParser()
    ap.add_argument('--d', type=int, default=8)
    ap.add_argument('--Dsing', default='3')
    ap.add_argument('--mu', default='533/1000;951/1000:83/1000;951/1000:-83/1000;2/3')
    ap.add_argument('--rtol', type=float, default=1e-12)
    ap.add_argument('--prec', type=int, default=200)
    ap.add_argument('--nocert', action='store_true')
    ap.add_argument('--out', default='sing.json')
    a = ap.parse_args()
    MU = [parse_mu(s) for s in a.mu.split(';')]
    log = lambda s: print(s, flush=True)
    rows = []; ps = None
    for Ds in a.Dsing.split(','):
        r, ps, _ = run(a.d, MU, Ds, rtol=a.rtol, prec=a.prec, log=log, ps=ps, certify=not a.nocert)
        rows.append(r)
        json.dump(dict(kind='lprism_edge_singular', python_flint=flint.__version__, rows=[{k: v for k, v in x.items() if k != '_cert'} for x in rows]),
                  open(a.out, 'w'), indent=1)
        json.dump([x.get('_cert') for x in rows], open(a.out.replace('.json', '_certs.json'), 'w'))
    log('DONE_MARKER')

if __name__ == '__main__':
    main()
