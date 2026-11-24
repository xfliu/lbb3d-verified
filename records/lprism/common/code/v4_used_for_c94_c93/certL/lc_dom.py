"""lc_dom: [L-prism generalisation] exact descriptions of the computational domain for the 3D LBB certifier.

   Domain 'lprism':  Omega = L x (-1/2, 1/2),  L = (-1,1)^2 minus [0,1)^2  (the L-shaped prism ((-1,1)^2 minus [0,1)^2) x (0,1) shifted by -1/2 in z;
                     kappa is translation invariant).  Re-entrant edge {x = y = 0}, opening 3 pi/2.
   Symmetry group G (signed permutations, all involutions):
       diag = 1:  G = {I, Z, Q, QZ},  Z(x,y,z) = (x,y,-z),  Q(x,y,z) = (y,x,z)     fundamental region F = {y >= x} cap L x [0,1/2]  (|G| = 4)
       diag = 0:  G = {I, Z}                                                       fundamental region F = L x [0,1/2]               (|G| = 2)
   Class (s_1, s_2, s_3, e):  character chi(g) = (-1)^(e q(g)) prod_{i : S_i = -1} (-1)^(s_i)  for g = (perm, S), q(g) = 1 iff perm swaps x,y;
       s_1 = s_2 = 0 (no mirror in x or y), e = 0 if diag = 0.  U_g F(x) = (det g h(gx), g^T g(gx)); class = {U_g F = chi(g) F for all g}.
   Everything here is exact (Fractions / Python integers)."""
import itertools
from fractions import Fraction as Fr

# ------------------------------------------------------------------ group elements: (perm, sign), (g x)_i = sign_i * x[perm_i]
def g_apply(g, x):
    p, s = g; return tuple(s[i] * x[p[i]] for i in range(3))
def g_det(g):
    p, s = g; inv = sum(1 for i in range(3) for j in range(i + 1, 3) if p[i] > p[j]); return (-1) ** inv * s[0] * s[1] * s[2]
def g_compose(g, h):          # (g o h) x = g(h(x))
    # (g(hx))_i = sg_i (hx)_{pg_i} = sg_i sh_{pg_i} x_{ph_{pg_i}}
    pg, sg = g; ph, sh = h; return (tuple(ph[pg[i]] for i in range(3)), tuple(sg[i] * sh[pg[i]] for i in range(3)))
def g_inv(g):
    for h in all_signed_perms():
        if g_compose(g, h) == ((0, 1, 2), (1, 1, 1)): return h
def all_signed_perms():
    for p in itertools.permutations(range(3)):
        for s in itertools.product((1, -1), repeat=3): yield (p, s)
def g_swaps_xy(g): return g[0] != (0, 1, 2)

def poly_compose(terms, g):
    """terms: dict monomial exponent tuple -> coefficient; returns the polynomial z -> P(g z) as dict"""
    p, s = g; out = {}
    for al, c in terms.items():
        sgn = 1; be = [0, 0, 0]
        for i in range(3):
            sgn *= s[i] ** al[i]; be[p[i]] += al[i]
        be = tuple(be); out[be] = out.get(be, 0) + sgn * c
    return {k: v for k, v in out.items() if v != 0}

# ------------------------------------------------------------------ convex pieces: (equalities [(a, b)]: a.x = b, inequalities [(a, b)]: a.x <= b)
def _in_piece(piece, x):
    eqs, ineqs = piece
    return all(sum(a[i] * x[i] for i in range(3)) == b for a, b in eqs) and all(sum(a[i] * x[i] for i in range(3)) <= b for a, b in ineqs)

def _box_ineqs(lo, hi):
    out = []
    for i in range(3):
        e = [0, 0, 0]; e[i] = 1; out.append((tuple(e), hi[i]))
        e = [0, 0, 0]; e[i] = -1; out.append((tuple(e), -lo[i]))
    return out

class LPrism:
    name = 'lprism'
    def __init__(self, diag=1):
        self.diag = int(diag); h = Fr(1, 2); o = Fr(0); one = Fr(1)
        I = ((0, 1, 2), (1, 1, 1)); Z = ((0, 1, 2), (1, 1, -1)); Q = ((1, 0, 2), (1, 1, 1)); QZ = g_compose(Q, Z)
        self.group = [I, Z, Q, QZ] if self.diag else [I, Z]
        self.mirror_axes = (2,)
        X = (1, 0, 0); Y = (0, 1, 0); Zc = (0, 0, 1); mX = (-1, 0, 0); mY = (0, -1, 0); mZ = (0, 0, -1)
        D = (1, -1, 0); mD = (-1, 1, 0)                           # D.x = x - y
        zr = [(Zc, h), (mZ, o)]                                   # 0 <= z <= 1/2
        if self.diag:
            # F = A u B,  A = [-1,0] x [0,1] x [0,1/2],  B = {-1 <= x <= y <= 0} x [0,1/2]
            self.cells = [([], _box_ineqs((-one, o, o), (o, one, h))), ([], [(mX, one), (D, o), (Y, o)] + zr)]
            self.volume = Fr(3, 4)
            A2 = [(mX, one), (X, o), (mY, o), (Y, one)]; B2 = [(mX, one), (D, o), (Y, o)]
            self.bpieces = [('true', ([(X, -one)], [(mY, one), (Y, one)] + zr)),          # x = -1, -1 <= y <= 1
                            ('true', ([(Y, one)], [(mX, one), (X, o)] + zr)),             # y = 1, -1 <= x <= 0
                            ('true', ([(X, o)], [(mY, o), (Y, one)] + zr)),               # notch face x = 0, 0 <= y <= 1
                            ('true', ([(Zc, h)], A2)), ('true', ([(Zc, h)], B2)),         # top face z = 1/2
                            ('mirror_z', ([(Zc, o)], A2)), ('mirror_z', ([(Zc, o)], B2)), # mirror z = 0
                            ('mirror_diag', ([(D, o)], [(mX, one), (X, o)] + zr))]         # mirror x = y, -1 <= x <= 0
        else:
            sq = [((-one, -one), (o, o)), ((o, -one), (one, o)), ((-one, o), (o, one))]
            self.cells = [([], _box_ineqs((a[0], a[1], o), (b[0], b[1], h))) for a, b in sq]
            self.volume = Fr(3, 2)
            S2 = [[(mX, -a[0]), (X, b[0]), (mY, -a[1]), (Y, b[1])] for a, b in sq]
            self.bpieces = [('true', ([(X, -one)], [(mY, one), (Y, one)] + zr)), ('true', ([(X, one)], [(mY, one), (Y, o)] + zr)),
                            ('true', ([(Y, -one)], [(mX, one), (X, one)] + zr)), ('true', ([(Y, one)], [(mX, one), (X, o)] + zr)),
                            ('true', ([(X, o)], [(mY, o), (Y, one)] + zr)), ('true', ([(Y, o)], [(mX, o), (X, one)] + zr))] + \
                           [('true', ([(Zc, h)], s)) for s in S2] + [('mirror_z', ([(Zc, o)], s)) for s in S2]
        self.classes = ['0000', '0001', '0010', '0011'] if self.diag else ['000', '001']

    # ---- class characters
    def parse_class(self, cs):
        t = tuple(int(c) for c in cs)
        if len(t) == 3: t = t + (0,)
        if not (len(t) == 4 and t[0] == 0 and t[1] == 0 and (self.diag or t[3] == 0)): raise ValueError('class %s not valid for lprism (diag=%d)' % (cs, self.diag))
        return t
    def chi(self, cls, g):
        p, s = g; v = 1
        for i in self.mirror_axes:
            if s[i] < 0 and cls[i] == 1: v = -v
        if g_swaps_xy(g) and cls[3] == 1: v = -v
        return v

    # ---- exact tests
    def in_closed_F(self, x):
        return any(_in_piece(c, x) for c in self.cells)
    def dist_ok(self, a, R):
        """exact: the open ball B(a, R) is contained in Omega = L x (-1/2,1/2)  <=>  R <= dist(a, complement of Omega)
           = min(1-x, 1+x, 1-y, 1+y, 1/2-z, 1/2+z, dist_2D((x,y), [0,1]^2)) for a in closure(Omega)"""
        x, y, z = a; h = Fr(1, 2)
        lin = min(1 - x, 1 + x, 1 - y, 1 + y, h - z, h + z)
        d2n = max(Fr(0), -x) ** 2 + max(Fr(0), -y) ** 2 + max(Fr(0), x - 1) ** 2 + max(Fr(0), y - 1) ** 2
        return R > 0 and R <= lin and R * R <= d2n
    def pieces_of_point(self, x):
        """indices of the boundary pieces containing the point x (Fractions)"""
        return [k for k, (_, pc) in enumerate(self.bpieces) if _in_piece(pc, x)]

DOMAINS = {'lprism': LPrism}
