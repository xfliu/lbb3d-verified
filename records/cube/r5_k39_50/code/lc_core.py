"""lc_core: exact and enclosed building blocks for the 3D LBB certificate (cube).
   - midpoint-radius interval arithmetic on numpy float64 arrays (round-to-nearest, radii inflated)
   - Grundmann-Moeller rules on tetrahedra (exact rationals), exactness machine-checked
   - Gauss-Legendre rules on [0,1] with Arb-enclosed nodes/weights, exactness machine-checked in Arb
   - exact positive-definiteness of integer 4x4 matrices (fraction-free Bareiss, Python ints)"""
import itertools, math
from fractions import Fraction as Fr
import numpy as np

U = 2.0 ** -53            # unit roundoff (binary64, round to nearest)
ETA = 2.0 ** -1000        # absolute floor added to every radius (covers underflow; no subnormals expected)
def rup(x):
    """inflate a nonnegative float array computed by a few rounded operations: true value <= result"""
    return x * (1.0 + 64 * U) + ETA

class IA:
    """vectorised midpoint-radius intervals [m - r, m + r]; every operation returns an enclosure of the exact result"""
    __slots__ = ('m', 'r')
    def __init__(self, m, r=None):
        self.m = np.asarray(m, dtype=np.float64)
        self.r = np.zeros_like(self.m) if r is None else np.asarray(r, dtype=np.float64)
    @staticmethod
    def exact(x): return IA(np.asarray(x, dtype=np.float64))   # caller guarantees x is exactly representable
    def __add__(s, o):
        if not isinstance(o, IA): o = IA.exact(o)
        m = s.m + o.m; return IA(m, rup(s.r + o.r + 2 * U * np.abs(m)))
    __radd__ = __add__
    def __neg__(s): return IA(-s.m, s.r)
    def __sub__(s, o):
        if not isinstance(o, IA): o = IA.exact(o)
        m = s.m - o.m; return IA(m, rup(s.r + o.r + 2 * U * np.abs(m)))
    def __rsub__(s, o): return IA.exact(o) - s
    def __mul__(s, o):
        if not isinstance(o, IA): o = IA.exact(o)
        m = s.m * o.m; return IA(m, rup(np.abs(s.m) * o.r + s.r * np.abs(o.m) + s.r * o.r + 2 * U * np.abs(m)))
    __rmul__ = __mul__
    def scale2(s, k):          # multiplication by 2**k: exact
        return IA(np.ldexp(s.m, k), np.ldexp(s.r, k))
    def __getitem__(s, i): return IA(s.m[i], s.r[i])
    def sq(s):
        m = s.m * s.m; a = np.abs(s.m); return IA(m, rup(2 * a * s.r + s.r * s.r + 2 * U * m))
    def upper(s): return rup(s.m + s.r) if False else (s.m + s.r) * (1 + 4 * U) + ETA * np.sign(s.m + s.r) + np.where(s.m + s.r >= 0, ETA, ETA)
    def lower(s):
        v = s.m - s.r; return v - np.abs(v) * 4 * U - ETA
    def mag(s): return rup(np.abs(s.m) + s.r)

def ia_from_fracs(fr):
    """enclosure of an array of Fractions (any shape via nested lists)"""
    a = np.array(fr, dtype=object); f = np.vectorize(float, otypes=[np.float64])(a)
    return IA(f, rup(np.abs(f) * U))

def ia_matmul_exact(A, C, out_rows_first=True):
    """A: IA (..., n), C: exact float array (n, k) -> IA (..., k).  rounding of the dot products: gamma_n bound"""
    n = C.shape[0]; g = n * U / (1 - n * U)
    m = A.m @ C; Ca = np.abs(C)
    r = (A.r + g * np.abs(A.m)) @ Ca
    return IA(m, rup(r * (1 + 2 * g) + 2 * U * np.abs(m)))

# ---------------------------------------------------------------- Grundmann-Moeller rules (n = 3)
def gm_rule(s, n=3):
    """returns list of (weight Fraction, barycentric tuple of Fractions); rule = average over the simplex:
       int_T f ~= |T| * sum w_i f(x_i), exact for polynomials of degree <= 2s+1 (checked by gm_check)"""
    d = 2 * s + 1; pts = {}
    for i in range(s + 1):
        w = Fr((-1) ** i * (d + n - 2 * i) ** d, 2 ** (2 * s) * math.factorial(i) * math.factorial(d + n - i))
        den = d + n - 2 * i
        for beta in itertools.product(range(s - i + 1), repeat=n + 1):
            if sum(beta) != s - i: continue
            lam = tuple(Fr(2 * b + 1, den) for b in beta)
            pts[lam] = pts.get(lam, Fr(0)) + w
    out = [(w, lam) for lam, w in pts.items() if w != 0]
    tot = sum(w for w, _ in out)
    return [(w / tot, lam) for w, lam in out]

def gm_check(rule, deg, n=3):
    """exact check: rule reproduces the simplex average of every barycentric monomial of degree <= deg"""
    for k in range(deg + 1):
        for al in itertools.product(range(k + 1), repeat=n + 1):
            if sum(al) != k: continue
            q = sum(w * math.prod(l ** a for l, a in zip(lam, al)) for w, lam in rule)
            ex = Fr(math.prod(math.factorial(a) for a in al) * math.factorial(n), math.factorial(k + n))
            if q != ex: return False
    return True

# ---------------------------------------------------------------- Gauss-Legendre on [0,1], Arb enclosures
def gl_rule_arb(npt, prec=200):
    import flint
    flint.ctx.prec = prec
    P = flint.fmpq_poly.legendre_p(npt)
    den = P.denom(); Pz = flint.fmpz_poly([int(c * den) for c in P.coeffs()])
    roots = [r for r, mlt in Pz.complex_roots()]
    xs = sorted([r.real for r in roots], key=lambda a: float(a.mid()))
    assert len(xs) == npt and all(abs(r.imag) < 1e-50 for r in roots)
    dP = Pz.derivative()
    out = []
    for x in xs:
        d = flint.arb(0)
        for i, c in enumerate(dP.coeffs()): d += flint.arb(int(c)) * x ** i
        d = d / int(den)
        w = 2 / ((1 - x * x) * d * d)
        out.append(((x + 1) / 2, w / 2))
    return out

def gl_check(rule, deg):
    import flint
    for k in range(deg + 1):
        q = sum(w * x ** k for x, w in rule); ex = flint.arb(1) / (k + 1)
        if not (q - ex).contains(0): return False
    return True

def arb_to_ia(xs):
    m = np.array([float(x.mid()) for x in xs]); r = np.array([float(x.rad()) for x in xs])
    return IA(m, rup(r + np.abs(m) * U))

# ---------------------------------------------------------------- exact PD test (integer matrices, Python ints)
def pd_bareiss(A):
    """A: object array (..., 4, 4) of Python ints, symmetric.  True where all leading principal minors are > 0.
       Fraction-free Gaussian elimination (Bareiss): after step k the pivot equals the (k+1)-th leading minor."""
    A = [[A[..., i, j].copy() for j in range(4)] for i in range(4)]
    shp = A[0][0].shape; ok = np.ones(shp, dtype=bool); prev = np.ones(shp, dtype=object)
    for k in range(4):
        piv = A[k][k]
        ok &= np.array([p > 0 for p in piv.ravel()], dtype=bool).reshape(shp)
        if k == 3: break
        for i in range(k + 1, 4):
            for j in range(k + 1, 4):
                A[i][j] = (A[i][j] * piv - A[i][k] * A[k][j]) // prev
        prev = piv
    return ok
