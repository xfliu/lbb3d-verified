#!/usr/bin/env python
"""lbb3d_poly.py -- FLOATING-POINT design of multiplier certificates (spec v2) for two more polyhedra:
   'box'    : (0,2)x(0,1)^2, scaled and centred to (-1,1)x(-1/2,1/2)^2; fundamental region [0,1]x[0,1/2]^2 (three mirror planes x_i = 0),
              extra symmetry y <-> z (classes 010 ~ 001 and 110 ~ 101).
   'lprism' : ((-1,1)^2 \\ [0,1)^2) x (0,1), shifted to z in (-1/2,1/2); fundamental region L x [0,1/2] (mirror plane z = 0),
              extra symmetry x <-> y (imposed on the design: m equivariant, balls in mirror pairs with common beta; NOT used to reduce the classes).
NOTHING computed here is certified.  Only the mesh vertices, the multiplier nodal values, ball centres/radii and beta are exact dyadic data.
The numerical core (harmonic basis, W(m), SDP, Gram matrices) is that of lbb3d.py v2; this module replaces the cube-specific parts
(mesh, multiplier boundary/symmetry constraints, ball lattice and distances, reflections, Cartesian grids, Q1 corrector space).

Usage:  python lbb3d_poly.py design cfgs.json out.csv nproc      (mesh + joint SDP only)
        python lbb3d_poly.py run cfgs.json                        (SDP + class evaluations at cfg['klist'], appends rows to cfg['csv'])
"""
import os, sys, json, time, math, itertools, hashlib, csv
from fractions import Fraction as F
import numpy as np
import scipy.sparse as sp
import scipy.linalg as sla
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lbb3d as L
from lbb3d import HarmBasis, tet_geom, W_from_Dm, W_of_m, svec, gauss01, q1_ref, ball_J, Pb, log, peak_gb, betafn, NotPositiveDefinite

KAPPA_LOWER = dict(box=0.856899468588, lprism=0.904417176994)     # rigorous lower bounds supplied with the task: nothing may pass at or below
KAPPA_ESS = 0.767204562046

# =====================================================================================================
# domains
# =====================================================================================================
class Domain:
    """fundamental region = union of axis-parallel boxes (exact Fractions); red[i]: mirror plane x_i = 0 belongs to the fundamental region boundary
       (reflection symmetry, reduced by classes); perm: extra coordinate permutation symmetry (involution) of the whole configuration."""
    def __init__(self, name):
        self.name = name
        if name == 'box':
            self.boxes = [((F(0), F(0), F(0)), (F(1), F(1, 2), F(1, 2)))]; self.red = (True, True, True); self.perm = (0, 2, 1)
            self.classes = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0), (0, 1, 1), (1, 1, 1)]
            self.class_mult = {(0, 0, 0): 1, (1, 0, 0): 1, (0, 1, 0): 2, (1, 1, 0): 2, (0, 1, 1): 1, (1, 1, 1): 1}   # number of classes represented (y<->z)
        elif name == 'lprism':
            self.boxes = [((F(-1), F(-1), F(0)), (F(0), F(0), F(1, 2))), ((F(0), F(-1), F(0)), (F(1), F(0), F(1, 2))), ((F(-1), F(0), F(0)), (F(0), F(1), F(1, 2)))]
            self.red = (False, False, True); self.perm = (1, 0, 2)
            self.classes = [(0, 0, 0), (0, 0, 1)]; self.class_mult = {(0, 0, 0): 1, (0, 0, 1): 1}
        else: raise ValueError(name)
        self.lo = tuple(min(b[0][i] for b in self.boxes) for i in range(3)); self.hi = tuple(max(b[1][i] for b in self.boxes) for i in range(3))
        self.vol = sum(math.prod(b[1][i] - b[0][i] for i in range(3)) for b in self.boxes)
        self.group = [np.array(S) for S in itertools.product(*[((1, -1) if self.red[i] else (1,)) for i in range(3)])]

    # ---- exact geometry of the FULL domain (image of the fundamental region under the reflections)
    def inside_closed(self, x):           # x in the closed fundamental region (Fractions or floats)
        return any(all(b[0][i] <= x[i] <= b[1][i] for i in range(3)) for b in self.boxes)
    def on_boundary(self, x):
        """x (Fractions) in the closed fundamental region: True iff x lies on the boundary of the full domain"""
        if self.name == 'box':
            return x[0] == 1 or x[1] == F(1, 2) or x[2] == F(1, 2)
        X, Y, Z = x
        if Z == F(1, 2) or abs(X) == 1 or abs(Y) == 1: return True
        if X >= 0 and Y >= 0: return X == 0 or Y == 0           # closed notch [0,1]^2: only its boundary belongs to the closed region
        return False
    def dist2_lower(self, a):
        """exact squared distance of a (Fractions, inside) to the boundary of the full domain"""
        if self.name == 'box':
            return min(1 - abs(a[0]), F(1, 2) - abs(a[1]), F(1, 2) - abs(a[2])) ** 2
        X, Y, Z = a
        d = min(1 - abs(X), 1 - abs(Y), F(1, 2) - abs(Z)); d2 = d * d
        dx = max(F(0), -X); dy = max(F(0), -Y)                  # distance to the notch square [0,1]^2 (X, Y < 1)
        return min(d2, dx * dx + dy * dy)
    def R_of(self, a, den=4096):
        """largest R = k/den with R^2 <= dist^2 (exact)"""
        d2 = self.dist2_lower(a); k = math.isqrt(int(math.floor(d2 * den * den)))
        while F(k + 1, den) ** 2 <= d2: k += 1
        while F(k, den) ** 2 > d2: k -= 1
        return F(k, den)
    def permute(self, x): return tuple(x[self.perm[j]] for j in range(3))

# =====================================================================================================
# meshes
# =====================================================================================================
def graded_segment(p, q, toward, rho0, ratio, hmax, qa=12):
    """nodes of [p,q] (Fractions) graded geometrically toward the end(s) in toward ('lo','hi','both','none'): distances rho0*ratio^k from the end
       while the step is < hmax, then uniform steps <= hmax; rounded to 2^-qa (exact dyadic, strictly increasing)"""
    Lg = q - p; den = 1 << qa; rd = lambda v: F(round(float(v) * den), den)
    def one_side(length):
        d = [F(0)]; x = float(rho0)
        while x < float(length) and (len(d) < 2 or x - float(d[-1]) < hmax):
            d.append(rd(x)); x *= ratio
        return d
    if toward == 'none':
        n = max(1, math.ceil(float(Lg) / hmax)); return [p + rd(Lg * F(k, n)) for k in range(n)] + [q]
    if toward == 'both':
        h = one_side(Lg / 2); mid_lo = h[-1]; rem = Lg - 2 * mid_lo; n = max(1, math.ceil(float(rem) / hmax))
        lo = [p + v for v in h]; mid = [p + mid_lo + rd(rem * F(k, n)) for k in range(1, n)]; hi = [q - v for v in reversed(h)]
        out = lo + mid + hi
    else:
        h = one_side(Lg * F(3, 4)); rem = Lg - h[-1]; n = max(1, math.ceil(float(rem) / hmax))
        side = h + [h[-1] + rd(rem * F(k, n)) for k in range(1, n)] + [Lg]
        out = [p + v for v in side] if toward == 'lo' else [q - v for v in reversed(side)]
    out = sorted(set(out)); assert out[0] == p and out[-1] == q and all(a < b for a, b in zip(out, out[1:]))
    return out

_LAST = {}
def kuhn_mesh(dom, cfg):
    """tensor-product graded grid on the fundamental region, every cell split into 6 Kuhn tetrahedra along the diagonal that points to the
       'target corner' of the cell (union-jack orientation: per axis segment the end toward which the grading goes); orientation flips only on grid
       planes, hence conforming.  Returns Xi (int, scale 2^qv), qv, tets."""
    rho0 = cfg['rho0']; ratio = cfg.get('ratio', 2.0); hmax = cfg['hmax']; qa = cfg.get('qa', 12)
    axes = []; orient = []                       # per axis: nodes, and per cell interval the sign (+1: target = hi end)
    for i in range(3):
        segs = cfg['segments'][i]                # list of [p, q, toward] with toward in lo/hi/none
        nodes = []; sg = []
        for p, q, tw in segs:
            p = F(p); q = F(q); nd = graded_segment(p, q, tw, rho0, ratio, hmax, qa)
            if nodes: assert nodes[-1] == nd[0]; nd = nd[1:]
            else: nodes.append(nd[0]); nd = nd[1:]
            sg += [(-1 if tw == 'lo' else 1)] * len(nd); nodes += nd
        axes.append(nodes); orient.append(sg)
    _LAST['orient'] = orient
    den = 1
    for ax in axes:
        for v in ax: den = max(den, v.denominator)
    qv = den.bit_length() - 1; assert den == 1 << qv
    vid = {}; Xi = []; tets = []
    def V(c):
        if c not in vid: vid[c] = len(Xi); Xi.append(c)
        return vid[c]
    perms = list(itertools.permutations(range(3)))
    n = [len(a) - 1 for a in axes]
    for i in range(n[0]):
        for j in range(n[1]):
            for k in range(n[2]):
                lo = (axes[0][i], axes[1][j], axes[2][k]); hi = (axes[0][i + 1], axes[1][j + 1], axes[2][k + 1])
                ctr = tuple((lo[d] + hi[d]) / 2 for d in range(3))
                if not dom.inside_closed(ctr): continue
                sgn = (orient[0][i], orient[1][j], orient[2][k])
                start = [lo[d] if sgn[d] > 0 else hi[d] for d in range(3)]; step = [hi[d] - lo[d] if sgn[d] > 0 else lo[d] - hi[d] for d in range(3)]
                for pm in perms:
                    c = list(start); vs = [V(tuple(int(x * den) for x in c))]
                    for d in pm:
                        c[d] = c[d] + step[d]; vs.append(V(tuple(int(x * den) for x in c)))
                    tets.append(vs)
    return np.array(Xi, dtype=np.int64), qv, np.array(tets, dtype=np.int64), axes

def kuhn_ref(nt, sigma):
    """quadrature on the unit cell split into its 6 Kuhn tetrahedra with orientation sigma (+-1 per axis; diagonal from the corner opposite to the
       target corner); Stroud rule with nt^3 points per tetrahedron (exact for degree 2nt-1 on each tetrahedron).  Returns xi, w (sum 1), Bd (Q1 D* pattern)."""
    bq, wq = L.tet_quad(nt); start = np.array([0.0 if sg > 0 else 1.0 for sg in sigma]); step = np.array([1.0 if sg > 0 else -1.0 for sg in sigma])
    X = []; W = []
    for pm in itertools.permutations(range(3)):
        V = [start.copy()]
        for d in pm:
            v = V[-1].copy(); v[d] += step[d]; V.append(v)
        V = np.array(V); X.append(bq @ V); W.append(wq * 6.0 / 6.0)          # each Kuhn tet has volume 1/6; sum of wq = 1/6
    xi = np.concatenate(X); w = np.concatenate(W); assert abs(w.sum() - 1) < 1e-12
    nq = len(w); Bd = np.zeros((3, nq, 4, 32))
    for a in range(8):
        ab = [(a >> 2) & 1, (a >> 1) & 1, a & 1]
        N1 = [xi[:, d] if ab[d] else 1 - xi[:, d] for d in range(3)]
        s1 = [1.0 if ab[d] else -1.0 for d in range(3)]
        dN = [s1[0] * N1[1] * N1[2], N1[0] * s1[1] * N1[2], N1[0] * N1[1] * s1[2]]
        for j in range(3):
            Bd[j, :, 0, 4 * a + j] = dN[j]
            for k in range(3):
                if k != j:
                    i = 3 - k - j; Bd[k, :, 1 + i, 4 * a + j] += L.eps3(i, k, j) * dN[k]
        for i in range(3): Bd[i, :, 1 + i, 4 * a + 3] = dN[i]
    return xi, w, Bd

def conical_box_mesh(cfg):
    """the cube octant conical mesh of lbb3d.polar_conical_mesh scaled by diag(1, 1/2, 1/2) (vertex (1,1/2,1/2)); exact"""
    Xi, qv, tets = L.polar_conical_mesh(cfg['nsec'], cfg['nrad'], cfg['rho0'], L.frac_list(cfg['layers']), cfg.get('qa', 10), cfg.get('qt', 6))
    Xi = Xi.copy(); Xi[:, 0] *= 2; return Xi, qv + 1, tets, None

def mesh_symmetry_check(dom, Xi, tets):
    """True if the tetrahedral mesh is invariant under the extra permutation symmetry dom.perm"""
    vid = {tuple(x): i for i, x in enumerate(Xi.tolist())}
    S = set(tuple(sorted(t)) for t in tets.tolist())
    try: pm = np.array([vid[tuple(x)] for x in Xi[:, list(dom.perm)].tolist()])
    except KeyError: return False
    return set(tuple(sorted(t)) for t in pm[tets].tolist()) == S

def multiplier_dofs_dom(dom, Xi, qv, permsym=True):
    """dofmap[node, comp] -> free variable index or -1:  m = 0 on the boundary of the domain, m_i = 0 on the mirror planes x_i = 0 (red),
       m(Px) = P m(x) for the extra permutation P (if permsym):  m_j(Px) = m_{p[j]}(x)."""
    one = 1 << qv; keys = {}; dm = -np.ones((len(Xi), 3), dtype=np.int64); p = dom.perm
    for nidx, xi in enumerate(Xi.tolist()):
        x = tuple(F(v, one) for v in xi)
        if dom.on_boundary(x): continue
        for i in range(3):
            if dom.red[i] and x[i] == 0: continue
            if permsym:
                px = dom.permute(x)
                if px == x: key = (x, min(i, p[i]))
                elif x < px: key = (x, i)
                else: key = (px, p[i])
            else: key = (x, i)
            if key not in keys: keys[key] = len(keys)
            dm[nidx, i] = keys[key]
    # consistency: a component fixed to zero must have its partner fixed too (mirror plane x_i = 0 maps to x_p[i] = 0)
    return dm, len(keys)

# =====================================================================================================
# balls
# =====================================================================================================
def make_balls_dom(dom, cfg):
    """families dict(h, Rmin, Rmax, theta, p, q): centres on h Z^3 in the closed fundamental region with Rmin <= R <= Rmax (R = dist to the boundary,
       rounded down to 2^-12); r = theta R rounded down to 2^-12.  Orbits under dom.perm share beta (if permsym)."""
    out = {}
    for fam, spec in enumerate(cfg['balls']):
        h = F(spec['h']).limit_denominator(1 << 12)
        rng = [range(math.floor(dom.lo[i] / h), math.ceil(dom.hi[i] / h) + 1) for i in range(3)]
        for ijk in itertools.product(*rng):
            a = tuple(h * v for v in ijk)
            if not dom.inside_closed(a) or dom.on_boundary(a) or a in out: continue
            R = dom.R_of(a)
            if not (F(spec.get('Rmin', 0)).limit_denominator(4096) <= R <= F(spec.get('Rmax', 9)).limit_denominator(4096)) or R <= 0: continue
            r = F(math.floor(float(spec['theta'] * R) * 4096), 4096)
            out[a] = (R, r, spec.get('p', 3), spec.get('q', 1), fam)
    cl = sorted(out); ps = cfg.get('permsym', True)
    keys = [((min(a, dom.permute(a)) if ps else a), out[a][4]) for a in cl]; reps = sorted(set(keys))
    B = Pb(); B.C = np.array([[float(x) for x in a] for a in cl]); B.cfrac = cl
    B.Rfrac = [out[a][0] for a in cl]; B.R = np.array([float(out[a][0]) for a in cl]); B.r = np.array([float(out[a][1]) for a in cl]); B.rfrac = [out[a][1] for a in cl]
    B.p = np.array([out[a][2] for a in cl]); B.q = np.array([out[a][3] for a in cl]); B.orb = np.array([reps.index(k) for k in keys]); B.norb = len(reps)
    B.fam = np.array([out[a][4] for a in cl])
    B.copies = [np.array(sorted(set(tuple(B.C[k] * S) for S in dom.group))) for k in range(len(cl))]      # all reflected copies of each ball
    return B

# =====================================================================================================
# Cartesian grids (per-axis), weight rows
# =====================================================================================================
def grid_axes(dom, hcell):
    """uniform grids with cell size hcell (dyadic) on the bounding box of the fundamental region"""
    out = []
    for i in range(3):
        hf = F(hcell).limit_denominator(1 << 20); n = (dom.hi[i] - dom.lo[i]) / hf; assert n.denominator == 1
        out.append(float(dom.lo[i]) + np.arange(int(n) + 1) * float(hf))
    return out

def cell_boxes(G3):
    gx, gy, gz = G3
    lo = np.stack(np.meshgrid(gx[:-1], gy[:-1], gz[:-1], indexing='ij'), -1).reshape(-1, 3); hi = np.stack(np.meshgrid(gx[1:], gy[1:], gz[1:], indexing='ij'), -1).reshape(-1, 3)
    return lo, hi

def cell_index(G3, I, J, K): return (I * (len(G3[1]) - 1) + J) * (len(G3[2]) - 1) + K

def tet_cell_pairs3(X, tets, G3, eps=1e-12):
    """(tet, cell) pairs whose closures meet (floating separating-axis test, conservative superset)"""
    gx, gy, gz = G3; P = X[tets]; PT = []; PC = []; ns = [len(g) - 1 for g in G3]
    E = np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]); Fc = np.array([[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]]); U = np.eye(3)
    for t in range(len(tets)):
        p = P[t]; lo = p.min(0); hi = p.max(0); rngs = []
        for d in range(3):
            g = G3[d]; i0 = max(np.searchsorted(g, lo[d], 'right') - 1, 0); i1 = min(np.searchsorted(g, hi[d], 'left'), ns[d]); i1 = max(i1, i0 + 1); rngs.append(np.arange(i0, i1))
        I, J, K = [a.ravel() for a in np.meshgrid(*rngs, indexing='ij')]
        if len(I) > 1:
            blo = np.stack([gx[I], gy[J], gz[K]], 1); bhi = np.stack([gx[I + 1], gy[J + 1], gz[K + 1]], 1)
            axes = [np.cross(p[f[1]] - p[f[0]], p[f[2]] - p[f[0]]) for f in Fc] + [np.cross(p[e[1]] - p[e[0]], u) for e in E for u in U]
            sep = np.zeros(len(I), bool)
            for Lv in axes:
                nL = np.abs(Lv).sum()
                if nL < 1e-14: continue
                tp = p @ Lv; a = blo * Lv; b = bhi * Lv
                sep |= (tp.max() < np.minimum(a, b).sum(1) - eps * nL) | (np.maximum(a, b).sum(1) < tp.min() - eps * nL)
            I, J, K = I[~sep], J[~sep], K[~sep]
        PT.append(np.full(len(I), t)); PC.append(cell_index(G3, I, J, K))
    return np.concatenate(PT), np.concatenate(PC)

def phi_low_rows3(B, G3):
    """row[c, v, orbit] = sum over the copies (of the balls of the orbit) whose closed bump ball CONTAINS THE WHOLE CELL c of phi_k(corner v)"""
    lo, hi = cell_boxes(G3); corners = [np.where(np.array(bits)[None, :] == 1, hi, lo) for bits in itertools.product((0, 1), repeat=3)]
    rows = np.zeros((len(lo), 8, B.norb), dtype=np.float32 if len(lo) * 8 * B.norb > 2e8 else np.float64)
    for k in range(len(B.C)):
        for a in B.copies[k]:
            dfar2 = (np.maximum(np.abs(lo - a), np.abs(hi - a)) ** 2).sum(1); ins = np.where(dfar2 <= B.r[k] ** 2)[0]
            if len(ins) == 0: continue
            for v in range(8): rows[ins, v, B.orb[k]] += 1.0 if B.q[k] == 0 else 1 - ((corners[v][ins] - a) ** 2).sum(1) / B.r[k] ** 2
    return rows

def rho_rows3(B, G3, rem, count=False):
    lo, hi = cell_boxes(G3); out = np.zeros((len(lo), B.norb))
    for k in range(len(B.C)):
        for a in B.copies[k]:
            hit = (np.maximum(np.maximum(lo - a, a - hi), 0) ** 2).sum(1) < B.R[k] ** 2
            out[hit, B.orb[k]] += 1.0 if count else rem[k]
    return out

def phi_avg_rows3(B, G3, ng=2):
    xg, wg = gauss01(ng); ns = [len(g) - 1 for g in G3]; out = np.zeros((math.prod(ns), B.norb))
    ax = [(g[:-1, None] + np.diff(g)[:, None] * xg[None, :]).ravel() for g in G3]; w1 = [np.tile(wg, n) for n in ns]
    for k in range(len(B.C)):
        for a in B.copies[k]:
            d = [(ax[i] - a[i]) ** 2 / B.r[k] ** 2 for i in range(3)]; idx = [np.where(d[i] < 1)[0] for i in range(3)]
            if min(len(i_) for i_ in idx) == 0: continue
            t2 = d[0][idx[0]][:, None, None] + d[1][idx[1]][None, :, None] + d[2][idx[2]][None, None, :]
            v = (t2 <= 1) * (1.0 if B.q[k] == 0 else 1 - t2) * w1[0][idx[0]][:, None, None] * w1[1][idx[1]][None, :, None] * w1[2][idx[2]][None, None, :]
            cell = ((idx[0] // ng)[:, None, None] * ns[1] + (idx[1] // ng)[None, :, None]) * ns[2] + (idx[2] // ng)[None, None, :]
            out[:, B.orb[k]] += np.bincount(cell.ravel(), weights=v.ravel(), minlength=out.shape[0])
    return out

def phi_true3(B, beta_orb, x):
    out = np.zeros(len(x))
    for k in range(len(B.C)):
        if beta_orb[B.orb[k]] == 0: continue
        for a in B.copies[k]:
            t2 = ((x - a) ** 2).sum(1) / B.r[k] ** 2; out += beta_orb[B.orb[k]] * (t2 <= 1) * (1.0 if B.q[k] == 0 else 1 - t2)
    return out

def rho_true3(B, beta_orb, rem, x):
    out = np.zeros(len(x))
    for k in range(len(B.C)):
        if beta_orb[B.orb[k]] == 0: continue
        for a in B.copies[k]: out += beta_orb[B.orb[k]] * rem[k] * ((((x - a) ** 2).sum(1)) < B.R[k] ** 2)
    return out

def rem_const3(B, cfg):
    th = B.r / B.R
    return th ** (2 * B.p + 5) if cfg.get('remainder', 'bump') == 'spec' else np.array([(2 * B.p[k] + 5) * ball_J(th[k], B.q[k], B.p[k] + 1) for k in range(len(B.C))])

# =====================================================================================================
# joint SDP for m and beta (as lbb3d.solve_design, generalised domain)
# =====================================================================================================
def solve_design3(P, cfg, pt, pc, rows, beta_fixed=None, bzero=None):
    import clarabel
    X = P.X; tets = P.tets; grads, vol = tet_geom(X, tets); nt = len(tets); B = P.balls; no = B.norb; k0 = cfg['kappa0_design']
    dm, nz = multiplier_dofs_dom(P.dom, P.Xi, P.qv, cfg.get('permsym', True))
    Wd = np.zeros((nt, 4, 3, 10))
    for a in range(4):
        for i in range(3):
            Dm = np.zeros((nt, 3, 3)); Dm[:, i, :] = grads[:, a, :]
            Wd[:, a, i] = svec(W_from_Dm(Dm) - W_from_Dm(np.zeros((1, 3, 3))))
    var = dm[tets]; tt, aa, ii = np.nonzero(var >= 0)
    absorb = cfg.get('rem_mode', 'absorb') == 'absorb'; rrow = rho_rows3(B, P.gs, rem_const3(B, cfg))
    rr = rows[pc].reshape(len(pc), 8, no).astype(np.float64)
    if absorb: rr = rr - rrow[pc][:, None, :]
    st = np.arange(nt); ns_ = nt; smax = cfg.get('sigma_max', 4.0); cap = np.full(nt, smax)
    if beta_fixed is None:
        R_t = np.repeat(pt, 8); R_rows = rr.reshape(-1, no)
        key = np.concatenate([R_t[:, None].astype(np.float64), np.round(R_rows, 9)], axis=1)
        _, ui = np.unique(key, axis=0, return_index=True); R_t = R_t[ui]; R_rows = R_rows[ui]; nrow = len(R_t)
    else:
        np.minimum.at(cap, pt, (rr @ beta_fixed).min(1)); R_t = np.zeros(0, dtype=np.int64); R_rows = np.zeros((0, no)); nrow = 0
    nvar = nz + no + ns_ + nt + 1; ob, os_, ot = nz, nz + no, nz + no + ns_; otm = nvar - 1
    W0 = svec(np.diag([1.0, -1, -1, -1])); I4 = svec(np.eye(4))
    Rr = []; Cc = []; Vv = []; bb = []; cones = []; row = 0
    rws = (row + 10 * tt)[:, None] + np.arange(10)[None, :]
    Rr.append(rws.ravel()); Cc.append(np.repeat(var[tt, aa, ii][:, None], 10, 1).ravel()); Vv.append(Wd[tt, aa, ii].ravel())
    Rr.append(row + 10 * st); Cc.append(os_ + np.arange(ns_)); Vv.append(-np.ones(ns_))
    d_rows = (row + 10 * np.arange(nt))[:, None] + np.array([0, 2, 5, 9])[None, :]
    Rr.append(d_rows.ravel()); Cc.append(np.repeat(ot + np.arange(nt), 4)); Vv.append(np.ones(4 * nt))
    bb.append(np.tile(k0 * I4 - W0, nt)); cones += [clarabel.PSDTriangleConeT(4)] * nt; row += 10 * nt
    nzr, nzo = np.nonzero(R_rows)
    Rr.append(row + nzr); Cc.append(ob + nzo); Vv.append(-R_rows[nzr, nzo].astype(np.float64))
    Rr.append(row + np.arange(nrow)); Cc.append(os_ + R_t); Vv.append(np.ones(nrow)); bb.append(np.zeros(nrow)); row += nrow
    cf = cfg.get('c_floor', 0.01) if beta_fixed is None else cfg.get('c_floor_polish', cfg.get('c_floor', 0.01)); tc = cfg.get('tau_cap', 0.1); bmax = cfg.get('beta_max', 2.0)
    Rr.append(row + np.arange(nt)); Cc.append(ot + np.arange(nt)); Vv.append(-np.ones(nt)); bb.append(np.full(nt, -cf)); row += nt
    Rr.append(row + np.arange(nt)); Cc.append(ot + np.arange(nt)); Vv.append(np.ones(nt)); bb.append(np.full(nt, tc)); row += nt
    Rr.append(row + np.arange(no)); Cc.append(ob + np.arange(no)); Vv.append(-np.ones(no)); bb.append(np.zeros(no)); row += no
    ub = np.full(no, bmax)
    if bzero is not None: ub[bzero] = 0.0                    # pruned orbits: beta = 0
    Rr.append(row + np.arange(no)); Cc.append(ob + np.arange(no)); Vv.append(np.ones(no)); bb.append(ub); row += no
    Rr.append(row + np.arange(ns_)); Cc.append(os_ + np.arange(ns_)); Vv.append(np.ones(ns_)); bb.append(cap); row += ns_
    Rr.append(row + np.arange(nt)); Cc.append(ot + np.arange(nt)); Vv.append(-np.ones(nt)); Rr.append(row + np.arange(nt)); Cc.append(np.full(nt, otm)); Vv.append(np.ones(nt)); bb.append(np.zeros(nt)); row += nt
    cones.append(clarabel.NonnegativeConeT(nrow + 2 * nt + 2 * no + ns_ + nt))
    q = np.zeros(nvar); q[ot:ot + nt] = -vol / vol.sum(); q[otm] = -(cfg.get('mu_t', 5.0) if beta_fixed is None else cfg.get('mu_t_polish', 50.0))
    cost = np.zeros(no)
    for k in range(len(B.C)): cost[B.orb[k]] += (B.p[k] + 1) ** 2 * len(B.copies[k])
    q[ob:ob + no] = cfg.get('mu_beta', 0.02) * cost / cost.max()
    if beta_fixed is not None: q[ob:ob + no] = 0.0
    elif cfg.get('mu_loss'):                     # loss density Phi - Phi_low (+ rho) on the SDP grid, volume mean over the fundamental region cells meeting tets
        cm = np.zeros(rows.shape[0], bool); cm[np.unique(pc)] = True
        Lo = (phi_avg_rows3(B, P.gs)[cm] - rows[cm].min(1)).mean(0) + (rrow[cm].mean(0) if absorb else 0.0); q[ob:ob + no] += cfg['mu_loss'] * Lo
    A = sp.csc_matrix((np.concatenate(Vv), (np.concatenate(Rr), np.concatenate(Cc))), shape=(row, nvar))
    stg = clarabel.DefaultSettings(); stg.verbose = False; stg.max_iter = cfg.get('sdp_iter', 200)
    t0 = time.time(); sol = clarabel.DefaultSolver(sp.csc_matrix((nvar, nvar)), q, A, np.concatenate(bb), cones, stg).solve(); x = np.array(sol.x)
    info = dict(sdp_status=str(sol.status), sdp_obj=float(sol.obj_val), sdp_time=time.time() - t0, sdp_rows=int(nrow), sdp_lmis=int(nt), nz=int(nz),
                tau_mean=float((x[ot:ot + nt] * vol).sum() / vol.sum()), tau_min=float(x[ot:ot + nt].min()), t_min=float(x[otm]))
    qm = cfg.get('qm', 30); zi = np.round(x[:nz] * (1 << qm)).astype(np.int64)
    mi = np.zeros((len(P.Xi), 3), dtype=np.int64); msk = dm >= 0; mi[msk] = zi[dm[msk]]
    qb = cfg.get('qb', 10); bx = np.maximum(x[ob:ob + no], 0) * (1 << qb)
    bi = (np.ceil(bx - 1e-9) if cfg.get('beta_round', 'nearest') == 'ceil' else np.round(bx)).astype(np.int64); bi[bi < cfg.get('beta_drop', 0.02) * (1 << qb)] = 0
    return mi, qm, bi, qb, info

# =====================================================================================================
# setup
# =====================================================================================================
DKEYS = ['domain', 'mesh', 'segments', 'rho0', 'ratio', 'hmax', 'qa', 'nsec', 'nrad', 'layers', 'qt', 'balls', 'permsym', 'kappa0_design', 'c_floor', 'tau_cap',
         'beta_max', 'sigma_max', 'mu_beta', 'qm', 'qb', 'beta_drop', 'beta_round', 'c_floor_polish', 'prune', 'sdp_h', 'sdp_iter', 'rem_mode', 'remainder', 'mu_t', 'mu_loss', 'polish', 'mu_t_polish']

def setup3(cfg):
    P = Pb(); P.cfg = cfg; P.k0d = cfg['kappa0_design']; t0 = time.time(); dom = P.dom = Domain(cfg['domain'])
    if cfg.get('mesh', 'kuhn') == 'kuhn': Xi, qv, tets, axes = kuhn_mesh(dom, cfg)
    else: Xi, qv, tets, axes = conical_box_mesh(cfg)
    X = Xi / float(1 << qv); grads, vol = tet_geom(X, tets); assert abs(vol.sum() - float(dom.vol)) < 1e-10, (vol.sum(), dom.vol); assert vol.min() > 0
    P.Xi, P.qv, P.X, P.tets, P.vol = Xi, qv, X, tets, vol
    P.mesh_sym = mesh_symmetry_check(dom, Xi, tets)
    if cfg.get('permsym', True): assert P.mesh_sym, 'mesh not invariant under the extra symmetry'
    P.balls = B = make_balls_dom(dom, cfg)
    P.g = grid_axes(dom, cfg['hc'])
    if cfg.get('corr_grid'):                                   # graded tensor corrector grid (same generator as the mesh): dict(rho0, ratio, hmax[, segments])
        cg = dict(cfg, **cfg['corr_grid']); _, _, _, axes_c = kuhn_mesh(dom, cg); P.g = [np.array([float(v) for v in a]) for a in axes_c]
    if cfg.get('quad') == 'kuhn':                              # corrector cells = mesh tensor cells refined kref times; quadrature on their Kuhn sub-tets
        assert cfg.get('mesh', 'kuhn') == 'kuhn'; kr = cfg.get('kref', 2); P.g = []; P.gor = []
        for ax_, or_ in zip(axes, _LAST['orient']):
            a = np.array([float(v) for v in ax_]); P.g.append(np.concatenate([a[i] + (a[i + 1] - a[i]) * np.arange(kr) / kr for i in range(len(a) - 1)] + [a[-1:]])); P.gor.append(np.repeat(or_, kr))
    P.csub = cfg.get('csub', 2); P.gw = grid_axes(dom, F(cfg['hc']).limit_denominator(1 << 20) / P.csub); P.gs = grid_axes(dom, cfg.get('sdp_h', cfg['hc']))
    kd = {k: cfg.get(k) for k in DKEYS}; key = hashlib.md5(json.dumps(kd, sort_keys=True).encode()).hexdigest()[:12]; P.mkey = key
    fn = os.path.join(cfg.get('cache', '.'), 'design3_%s.npz' % key)
    if os.path.exists(fn):
        d = np.load(fn, allow_pickle=True); mi = d['mi']; qm = int(d['qm']); bi = d['bi']; qb = int(d['qb']); info = json.loads(str(d['info']))
    else:
        pt, pc = tet_cell_pairs3(X, tets, P.gs); rows = phi_low_rows3(B, P.gs)
        log('design SDP: %d tets, %d ball orbits (%d balls), %d (tet,cell) pairs' % (len(tets), B.norb, len(B.C), len(pt)))
        mi, qm, bi, qb, info = solve_design3(P, cfg, pt, pc, rows); info['sdp_pairs'] = int(len(pt))
        if cfg.get('prune'):                                   # second stage-1 solve without the orbits whose beta < prune (fewer functionals)
            bz = bi < cfg['prune'] * (1 << qb); n0 = int((bi > 0).sum())
            mi, qm, bi, qb, i1 = solve_design3(P, cfg, pt, pc, rows, bzero=bz); bi[bz] = 0
            info.update(prune_status=i1['sdp_status'], prune_time=i1['sdp_time'], orbits_before_prune=n0, orbits_after_prune=int((bi > 0).sum()), tau_min_stage1=i1['tau_min'])
        if cfg.get('polish', True) and bi.max() > 0:
            mi, qm, _, _, i2 = solve_design3(P, cfg, pt, pc, rows, beta_fixed=bi / float(1 << qb))
            info.update(polish_status=i2['sdp_status'], polish_time=i2['sdp_time'], tau_min_stage1=info['tau_min'], tau_min=i2['tau_min'], tau_mean=i2['tau_mean'], t_min=i2['t_min'])
        del rows
        os.makedirs(cfg.get('cache', '.'), exist_ok=True); np.savez(fn, mi=mi, qm=qm, bi=bi, qb=qb, info=json.dumps(info))
    P.mi, P.qm, P.bi, P.qb, P.sdp = mi, qm, bi, qb, info; bo = bi / float(1 << qb); P.beta_orb = bo; P.beta = bo[B.orb]
    P.W = W_of_m(grads, tets, mi / float(1 << qm)); P.Wnorm = float(np.abs(np.linalg.eigvalsh(P.W)).max()); P.lamW_max = float(np.linalg.eigvalsh(P.W)[:, -1].max())
    act = P.beta > 0; P.nballs = int(act.sum())
    P.pmax = int(B.p[act].max()) if act.any() else 0; P.HB = HarmBasis(P.pmax); P.mu = cfg.get('psi_mu', 1)
    P.Ik = np.array([0.5 * betafn(k + 1.5, P.mu + 1) for k in range(P.pmax + 1)])
    gw = P.gw; rows_w = phi_low_rows3(B, gw); Phl = (rows_w @ bo.astype(rows_w.dtype)).min(1).astype(np.float64); del rows_w
    rem = rem_const3(B, cfg); P.rem = rem
    rho = rho_rows3(B, gw, rem) @ bo; P.rho_cell = rho; P.max_overlap = int((rho_rows3(B, gw, rem, count=True) @ (bo > 0).astype(float)).max())
    ptw, pcw = tet_cell_pairs3(X, tets, gw)
    cm = np.zeros(len(Phl), bool); cm[np.unique(pcw)] = True
    Pav = phi_avg_rows3(B, gw) @ bo; P.Phi_mean = float(Pav[cm].mean()); P.loss_box = float((Pav - Phl)[cm].mean()); P.loss_rho = float(rho[cm].mean()); del Pav
    P.absorb = cfg.get('rem_mode', 'absorb') == 'absorb'
    if P.absorb: Phl = Phl - rho
    P.Phi_low = Phl
    Cd = P.k0d * np.eye(4)[None] - P.W[ptw]; Cd[:, 0, 0] += Phl[pcw]
    lam, V = np.linalg.eigh(Cd); del Cd
    P.lam_min_design = float(lam.min()); P.kappa_pd_limit = P.k0d - P.lam_min_design
    im = int(np.argmin(lam[:, 0])); xc = X[tets[ptw[im]]].mean(0); P.mineig_at = 'tet centroid (%.4f %.4f %.4f), Phi_low %.3f' % (xc[0], xc[1], xc[2], Phl[pcw[im]])
    P.edges = np.array([lam.min() - 1e-9]); P.plam = lam; P.pV = V; P.v0sq = V[:, 0, :] ** 2; P.pt = ptw; P.pc = pcw
    order = np.lexsort((-vol[ptw], pcw)); P.corder = order; P.cptr = np.searchsorted(pcw[order], np.arange(len(Phl) + 1), 'left')
    M = np.concatenate([np.ones((len(tets), 4, 1)), X[tets]], axis=2); P.Mi = np.linalg.inv(M)
    P.pair_rho = np.zeros(len(pcw)) if P.absorb else rho[pcw]
    lam_m = np.linalg.eigvalsh(P.k0d * np.eye(4)[None] - P.W)[:, 0]; P.vol_mult_alone = float(vol[lam_m > 0].sum() / vol.sum())
    log('setup %s: %d tets, %d balls with beta > 0 (of %d), SDP %s/%s, PD for kappa0 > %.5f (min eig at %s), max lam(W) %.4f, Phi mean %.3f, loss box %.4f, loss rho %.4f, %.0f s' %
        (cfg.get('name'), len(tets), P.nballs, len(B.C), info['sdp_status'], info.get('polish_status'), P.kappa_pd_limit, P.mineig_at, P.lamW_max, P.Phi_mean, P.loss_box, P.loss_rho, time.time() - t0))
    return P

def locate3(P, xa):
    G3 = P.gw; ijk = np.stack([np.clip(np.searchsorted(G3[d], xa[:, d], 'right') - 1, 0, len(G3[d]) - 2) for d in range(3)], 1)
    cell = cell_index(G3, ijk[:, 0], ijk[:, 1], ijk[:, 2])
    out = -np.ones(len(xa), dtype=np.int64); best = np.full(len(xa), -np.inf); bestp = np.zeros(len(xa), dtype=np.int64)
    cnt = P.cptr[cell + 1] - P.cptr[cell]; rem = np.arange(len(xa)); r = 0; x1 = np.concatenate([np.ones((len(xa), 1)), xa], 1)
    while len(rem):
        act = rem[cnt[rem] > r]
        if len(act) == 0: break
        pr = P.corder[P.cptr[cell[act]] + r]; lam = np.einsum('nj,nja->na', x1[act], P.Mi[P.pt[pr]]); mn = lam.min(1); ok = mn >= -1e-10
        upd = mn > best[act]; best[act[upd]] = mn[upd]; bestp[act[upd]] = pr[upd]
        out[act[ok]] = pr[ok]; rem = act[~ok]; r += 1
    miss = out < 0; out[miss] = bestp[miss]
    return out, int(miss.sum())

# =====================================================================================================
# class evaluation: Q1 correctors on the uniform grid of the fundamental region (active cells), single-kappa0 Gram matrices
# =====================================================================================================
def domain3(P):
    D = Pb(); B = P.balls; dom = P.dom; D.group = dom.group; D.red = dom.red
    act = np.where(P.beta > 0)[0]; D.C = B.C[act]; D.k = act
    return D

def funcs3(P, D, s):
    HB = P.HB; B = P.balls; keep = []; off = [0]; scale = []
    for a, k in zip(D.C, D.k):
        kk = HB.deg <= B.p[k]
        for i in range(3):
            if D.red[i] and a[i] == 0: kk &= HB.par[:, i] == 1 - s[i]
        kk = np.where(kk)[0]; keep.append(kk); off.append(off[-1] + len(kk))
        mult = 2 ** sum(1 for i in range(3) if D.red[i] and a[i] != 0)
        scale += [math.sqrt(mult * P.beta[k] * B.R[k] ** 3 * ball_J(B.r[k] / B.R[k], B.q[k], d)) for d in HB.deg[kk]]
    return keep, np.array(off), np.array(scale)

def class_run3(P, D, s, klist):
    from sksparse.cholmod import cho_factor
    cfg = P.cfg; t00 = time.time(); nG = len(D.group); red = D.red; dom = P.dom
    keep, off, scale = funcs3(P, D, s); N = int(off[-1]); usegam = all(s[i] == 1 for i in range(3) if red[i]); Nc = N + (1 if usegam else 0)
    ax = P.g; nn = [len(a) - 1 for a in ax]; q = cfg.get('quad', 2); m = P.csub
    kuhnq = cfg.get('quad') == 'kuhn'
    if kuhnq:
        ORS = list(itertools.product((1, -1), repeat=3)); RR = [kuhn_ref(cfg.get('nt', 2), o) for o in ORS]
        XI = np.stack([r_[0] for r_ in RR]); wq = RR[0][1]; BD = np.stack([r_[2] for r_ in RR]); nq = len(wq); xi = XI[0]; Bd = BD[0]
    else:
        xi, wq, qsub, Bd = q1_ref(q, m); nq = len(wq)
    ci, cj, ck = [a.ravel() for a in np.meshgrid(np.arange(nn[0]), np.arange(nn[1]), np.arange(nn[2]), indexing='ij')]
    ctr = np.stack([(ax[0][ci] + ax[0][ci + 1]) / 2, (ax[1][cj] + ax[1][cj + 1]) / 2, (ax[2][ck] + ax[2][ck + 1]) / 2], 1)
    actc = np.array([dom.inside_closed(tuple(c)) for c in ctr]); ci, cj, ck = ci[actc], cj[actc], ck[actc]
    nnode = (nn[0] + 1) * (nn[1] + 1) * (nn[2] + 1)
    ldof = np.zeros((len(ci), 32), dtype=np.int64)
    for a in range(8):
        nid = ((ci + ((a >> 2) & 1)) * (nn[1] + 1) + (cj + ((a >> 1) & 1))) * (nn[2] + 1) + (ck + (a & 1))
        for c in range(4): ldof[:, 4 * a + c] = 4 * nid + c
    used = np.zeros(nnode, bool); used[ldof[:, ::4] // 4] = True
    I, J, K = np.meshgrid(np.arange(nn[0] + 1), np.arange(nn[1] + 1), np.arange(nn[2] + 1), indexing='ij'); I, J, K = I.ravel(), J.ravel(), K.ravel()
    fixed = np.zeros((nnode, 4), bool); fixed[~used] = True
    den = 1 << 20
    for nidx in np.where(used)[0]:
        x = (F(round(ax[0][I[nidx]] * den), den), F(round(ax[1][J[nidx]] * den), den), F(round(ax[2][K[nidx]] * den), den))
        if dom.on_boundary(x): fixed[nidx] = True; continue
        for i in range(3):
            if red[i] and x[i] == 0:
                for j in range(3):
                    if (s[i] + (1 if i == j else 0)) % 2 == 0: fixed[nidx, j] = True
                if s[i] == 1: fixed[nidx, 3] = True
    fmap = -np.ones(nnode * 4, dtype=np.int64); fr = ~fixed.ravel(); nfree = int(fr.sum()); fmap[fr] = np.arange(nfree)
    ncell = len(ci); h = np.stack([np.diff(ax[0])[ci], np.diff(ax[1])[cj], np.diff(ax[2])[ck]], 1); cvol = h.prod(1); org = np.stack([ax[0][ci], ax[1][cj], ax[2][ck]], 1)
    lmap = fmap[ldof]
    if kuhnq:
        oc = np.array([ORS.index((P.gor[0][a], P.gor[1][b], P.gor[2][c_])) for a, b, c_ in zip(ci, cj, ck)])
        def cell_pts(cc): return (org[cc][:, None, :] + XI[oc[cc]] * h[cc][:, None, :]).reshape(-1, 3)
    else:
        def cell_pts(cc): return (org[cc][:, None, :] + xi[None, :, :] * h[cc][:, None, :]).reshape(-1, 3)
    pointw = cfg.get('weight', 'cell') == 'point'
    nmiss = 0
    if pointw:      # weight = TRUE C(x) = kappa0 I - W_T + (Phi(x) - rho(x)) e0 e0^T at every quadrature point (float analogue of the certifier's exact weight)
        Wp = np.zeros((ncell, nq, 4, 4)); phr = np.zeros((ncell, nq))
        for c0 in range(0, ncell, 4096):
            cc = np.arange(c0, min(ncell, c0 + 4096)); x_ = cell_pts(cc); pr, mi_ = locate3(P, x_); nmiss += mi_
            Wp[cc] = P.W[P.pt[pr]].reshape(len(cc), nq, 4, 4); phr[cc] = (phi_true3(P.balls, P.beta_orb, x_) - rho_true3(P.balls, P.beta_orb, P.rem, x_)).reshape(len(cc), nq)
        def Mi_at(dk):
            Cx = (P.k0d + dk) * np.eye(4)[None, None] - Wp; Cx[:, :, 0, 0] += phr
            lmin = np.linalg.eigvalsh(Cx)[:, :, 0].min()
            if lmin <= 0: raise NotPositiveDefinite('refused: pointwise C(x) not positive definite at kappa0 = %.6f (min eig %.3e)' % (P.k0d + dk, lmin))
            return np.linalg.inv(Cx)
    else:
        plam = np.zeros((ncell, nq, 4)); pV = np.zeros((ncell, nq, 4, 4))
        for c0 in range(0, ncell, 4096):
            cc = np.arange(c0, min(ncell, c0 + 4096)); pr, mi_ = locate3(P, cell_pts(cc)); nmiss += mi_
            plam[cc] = P.plam[pr].reshape(len(cc), nq, 4); pV[cc] = P.pV[pr].reshape(len(cc), nq, 4, 4)
        def Mi_at(dk): return np.einsum('cqfi,cqi,cqgi->cqfg', pV, 1.0 / (plam + dk), pV)
    def Bcell(cc): return np.einsum('cdqfa,cd->cqfa', BD[oc[cc]], 1.0 / h[cc]) if kuhnq else np.einsum('dqfa,cd->cqfa', Bd, 1.0 / h[cc])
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
        Dv = np.zeros((len(cc) * nq, Nc)); L.eval_PsD_h(P, D, s, keep, off, cell_pts(cc), Dv)
        if usegam: Dv[:, N] = 1.0
        return Dv.reshape(len(cc), nq, Nc)
    def scatter(Xz_, cc, Bl):
        r = lmap[cc].ravel(); ok = r >= 0; r = r[ok]; Bv = Bl.reshape(-1, Nc)[ok]; u, inv = np.unique(r, return_inverse=True)
        Xz_[u] += sp.csr_matrix((np.ones(len(r)), (inv, np.arange(len(r)))), shape=(len(u), len(r))) @ Bv
    for k0 in klist:
        if P.lam_min_design + (k0 - P.k0d) <= 0: raise NotPositiveDefinite('refused: C_low is not positive definite at kappa0 = %.6f (needs kappa0 > %.6f)' % (k0, P.kappa_pd_limit))
        if k0 <= KAPPA_LOWER[dom.name]: raise NotPositiveDefinite('refused: kappa0 = %.6f is not above the rigorous lower bound %.12f' % (k0, KAPPA_LOWER[dom.name]))
    nk = len(klist); tm = dict(locate=time.time() - t00, asm=0.0, fac=0.0, load=0.0, solve=0.0, gram=0.0); lams = []; tops = []; Gs = []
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
        if cfg.get('chol64', A.shape[0] > 600000): A.indices = A.indices.astype(np.int64); A.indptr = A.indptr.astype(np.int64)    # 64-bit CHOLMOD (avoids the int overflow)
        fac = cho_factor(A); tm['fac'] += time.time() - t0; t0 = time.time(); X = Ls[j]
        for j0 in range(0, Nc, 256): X[:, j0:j0 + 256] = fac.solve(np.ascontiguousarray(X[:, j0:j0 + 256]))
        del fac; tm['solve'] += time.time() - t0; t0 = time.time()
        R = np.triu(DG[j]) + np.triu(DG[j], 1).T
        for j0 in range(0, Nc, 256): R[:, j0:j0 + 256] -= X.T @ (A @ X[:, j0:j0 + 256])
        del A; Ls[j] = None; DG[j] = None
        if usegam: R = R[:N, :N] - np.outer(R[:N, N], R[:N, N]) / R[N, N]
        G = R * np.outer(scale, scale); G = (G + G.T) / 2; wv, v = sla.eigh(G, subset_by_index=[N - 1, N - 1]); lams.append(float(wv[0])); tops.append(L.top_stats_v2(P, D, keep, v[:, 0])); Gs.append(G); tm['gram'] += time.time() - t0
    log('class %s eval at %s: lambda %s, N %d, dofs %d, cells %d, missed points %d, times %s, peak %.1f GB' %
        (''.join(map(str, s)), ['%.5f' % k for k in klist], ['%.5f' % l for l in lams], N, nfree, ncell, nmiss, {k: round(v) for k, v in tm.items()}, peak_gb()))
    return dict(lams=lams, tops=tops, N=N, nfree=nfree, times=tm, Gs=Gs, nmiss=nmiss)

# =====================================================================================================
# driver
# =====================================================================================================
_G3 = {}
def _class_job3(s):
    P = _G3['P']; D = _G3['D']; t0 = time.time()
    try:
        r = class_run3(P, D, s, P.cfg['klist'])
    except NotPositiveDefinite as e:
        return dict(cls=''.join(map(str, s)), error=str(e))
    return dict(cls=''.join(map(str, s)), N=r['N'], dofs=r['nfree'], lam_table=' '.join('%.5f:%.5f' % (k, l) for k, l in zip(P.cfg['klist'], r['lams'])),
                lams=r['lams'], top_by_R=r['tops'][0][0], top_by_degree=r['tops'][0][1], t_class=time.time() - t0, peak_gb=peak_gb(), nmiss=r['nmiss'],
                **{'t_' + k: v for k, v in r['times'].items()})

def base_row3(P, cfg):
    B = P.balls
    return dict(name=cfg.get('name', ''), host=os.environ.get('LBB_HOST', '?'), arith='floating point', domain=cfg['domain'], weight=cfg.get('weight', 'cell'), mesh=cfg.get('mesh', 'kuhn'), ntets=len(P.tets),
                nverts=len(P.Xi), mesh_sym=P.mesh_sym, kappa0_design=P.k0d, nballs_candidates=len(B.C), nballs=P.nballs, norbits=B.norb, pmax=P.pmax, hc=str(cfg['hc']), csub=P.csub,
                quad=cfg.get('quad', 2), kappa_pd_limit=P.kappa_pd_limit, lamW_max=P.lamW_max, Wnorm=P.Wnorm, mineig_at=P.mineig_at, Phi_low_max=float(P.Phi_low.max()),
                Phi_mean=P.Phi_mean, loss_box_mean=P.loss_box, loss_rho_mean=P.loss_rho, max_overlap=P.max_overlap, vol_mult_alone_pd=P.vol_mult_alone,
                sdp_status=P.sdp['sdp_status'], polish_status=P.sdp.get('polish_status'), sdp_time=P.sdp['sdp_time'], polish_time=P.sdp.get('polish_time'), tau_min=P.sdp.get('tau_min'),
                tau_mean=P.sdp.get('tau_mean'), beta_orbits=' '.join('%.3f' % b for b in P.beta_orb if b > 0), mkey=P.mkey)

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
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader()
        for r in old + rows: w.writerow({k: r.get(k, '') for k in keys})

def run_one3(cfg):
    import multiprocessing as mp
    t0 = time.time(); P = setup3(cfg); D = domain3(P); _G3['P'] = P; _G3['D'] = D
    base = base_row3(P, cfg); base['t_setup'] = time.time() - t0; base['peak_gb_setup'] = peak_gb()
    classes = [tuple(c) for c in cfg.get('classes', P.dom.classes)]
    if cfg.get('klist_offsets'): cfg['klist'] = sorted(set([round(P.kappa_pd_limit + o, 5) for o in cfg['klist_offsets']] + cfg.get('klist', [])))
    cfg['klist'] = [k for k in cfg['klist'] if k > max(P.kappa_pd_limit, KAPPA_LOWER[P.dom.name])]
    rows = []
    if not cfg['klist'] or cfg.get('design_only'):
        rows.append(dict(base, cls='DESIGN')); write_csv(cfg.get('csv', 'runs_poly.csv'), rows); return rows, P
    npr = min(len(classes), cfg.get('class_procs', 2))
    if npr > 1:
        with mp.get_context('fork').Pool(npr) as pool: res = pool.map(_class_job3, classes)
    else: res = [_class_job3(s) for s in classes]
    for r in res: rows.append(dict(base, **{k: v for k, v in r.items() if k != 'lams'}))
    passk = None
    if all('lams' in r for r in res):
        for j, k in enumerate(cfg['klist']):
            if all(r['lams'][j] <= 1 for r in res): passk = k; break
    rows.append(dict(base, cls='ALL', kappa0_pass=passk if passk is not None else '', klist=' '.join('%.5f' % k for k in cfg['klist']),
                     lam_max_table=' '.join('%.5f:%.5f' % (k, max(r['lams'][j] for r in res)) if all('lams' in r for r in res) else '' for j, k in enumerate(cfg['klist'])),
                     N_max=max(r.get('N', 0) for r in res), t_total=time.time() - t0, peak_gb=max([r.get('peak_gb', 0) for r in res] + [peak_gb()])))
    log('RESULT %s: smallest evaluated passing kappa0 = %s  (PD limit %.5f) per class %s' % (cfg.get('name'), passk, P.kappa_pd_limit, [(r['cls'], r.get('lam_table', r.get('error'))) for r in res]))
    write_csv(cfg.get('csv', 'runs_poly.csv'), rows)
    if cfg.get('save_npz') and (passk is not None or cfg.get('save_always')): save_cert3(P, cfg, rows, res, passk, cfg['save_npz'])
    return rows, P

def save_cert3(P, cfg, rows, res, passk, fn):
    """data in the layout of lbb3d_cert_data_v2_*.npz (keys read by lbb3d_certify.py / lc_cert.Data) plus domain keys"""
    B = P.balls; dom = P.dom; act = np.where(P.beta > 0)[0]
    cnum = np.array([[int(x * 4096) for x in B.cfrac[k]] for k in act], dtype=np.int64)
    assert all(F(int(cnum[i, j]), 4096) == B.cfrac[k][j] for i, k in enumerate(act) for j in range(3))
    gw = P.gw; shp = tuple(len(g) - 1 for g in gw)
    desc = {'README': 'FLOATING-POINT DESIGN DATA (spec v2), NOT A CERTIFICATE. Domain %s; fundamental region %s (union of boxes, exact), mirror planes x_i = 0 for i with symmetry_red; '
                      'the configuration is the image under these reflections (m(Sx) = S m(x), balls reflected) and is invariant under the coordinate permutation symmetry_perm '
                      '(m(Px) = P m(x), balls in permutation orbits with common beta).' % (dom.name, [[[str(v) for v in b[0]], [str(v) for v in b[1]]] for b in dom.boxes]),
            'vert_int / vert_q': 'int64 (nv,3): mesh vertices = vert_int / 2**vert_q (exact); the tetrahedra tile the fundamental region',
            'm_int / m_q': 'multiplier nodal values = m_int / 2**m_q (exact); m = 0 on the boundary of the domain, m_i = 0 on mirror planes x_i = 0',
            'ball_*': 'centres a_k = num/den (closed fundamental region; all reflections belong to the configuration), R_k = largest k/4096 with R_k <= dist(a_k, boundary) '
                      '(equal to the distance when it is a multiple of 1/4096), r_k = support radius of the window, q = 1: window 1 - |x-a|^2/r^2, beta = num/den, p = Taylor degree',
            'ball_rem': 'c_k = 2 theta^(2p+5)/(2p+7) (paraboloid window)', 'Phi_low': 'float array of shape wgrid_shape on the uniform weight grid (cell wgrid_h) of the bounding box '
                      'of the fundamental region (cells outside the domain are meaningless): min over cell corners of sum beta phi over the windows containing the cell, minus rho_up(cell)',
            'criterion': 'absorbed remainder: lambda_max(G) <= 1, G[a,b] = sqrt(beta_a beta_b) int k_a^T C_low^-1 k_b over the domain (class projected), C_low = kappa0 I - W_T + Phi_low e0 e0^T',
            'corrector_space': 'float evaluation: continuous Q1 on the uniform grid with cell corrector_grid_h of the fundamental region (active cells), zero on the boundary, class parities on mirror planes',
            'classes': 'symmetry classes s (s_i meaningful for mirror axes only); class_mult = number of classes represented via the permutation symmetry',
            'class_lambda_table': 'per class: kappa0:lambda_max(G) (floating point)'}
    QS = max(P.qv, 23); Xs = P.Xi << (QS - P.qv)                  # vertex integers at scale 2^-23 (as in the cube data; radii/representer radii are dyadic at scale 2^(QV+LMAX))
    np.savez_compressed(fn, vert_int=Xs, vert_q=QS, tets=P.tets, m_int=P.mi, m_q=P.qm, ball_centre_num=cnum, ball_centre_den=4096,
        ball_R_num=np.array([int(B.Rfrac[k] * 4096) for k in act], dtype=np.int64), ball_R_den=4096, ball_r_num=np.array([int(B.rfrac[k] * 4096) for k in act], dtype=np.int64), ball_r_den=4096,
        ball_q=B.q[act], ball_p=B.p[act], ball_beta_num=P.bi[B.orb[act]], ball_beta_den=1 << P.qb, ball_rem=P.rem[act], ball_orbit=B.orb[act],
        kappa0_design=P.k0d, wgrid_n=shp[0], wgrid_shape=np.array(shp), wgrid_h=str(F(cfg['hc']).limit_denominator(1 << 20) / P.csub), Phi_low=P.Phi_low.reshape(shp),
        gram_interp_nodes=P.edges, kappa_pd_limit=P.kappa_pd_limit, remainder=cfg.get('remainder', 'bump'), rem_mode=cfg.get('rem_mode', 'absorb'), eps_target=None,
        corrector_grid_n=len(P.g[0]) - 1, corrector_grid_h=str(cfg['hc']), psi_mu=P.mu,
        classes=np.array([[int(c) for c in r['cls']] for r in res]), class_mult=np.array([dom.class_mult[tuple(int(c) for c in r['cls'])] for r in res]),
        class_kappa=np.array([min([k for k, l in zip(cfg['klist'], r['lams']) if l <= 1], default=np.nan) for r in res]), kappa0=np.nan if passk is None else passk,
        class_lambda_table=np.array([[r['cls'], r['lam_table']] for r in res]),
        harm_monomials=P.HB.MLa, harm_coef_int=P.HB.Cint,
        harm_nu_num=np.array([int(x.numerator) for x in P.HB.nu], dtype=np.int64), harm_nu_den=np.array([int(x.denominator) for x in P.HB.nu], dtype=np.int64),
        harm_degree=P.HB.deg, harm_parity=P.HB.par, W_tet_float=P.W,
        domain=dom.name, domain_boxes_num=np.array([[[int(v * 4096) for v in b[0]], [int(v * 4096) for v in b[1]]] for b in dom.boxes]), domain_boxes_den=4096,
        octant_hi_num=np.array([int(v * 4096) for v in dom.hi]), octant_hi_den=4096, symmetry_red=np.array(dom.red), symmetry_perm=np.array(dom.perm),
        kappa_lower_rigorous=KAPPA_LOWER[dom.name], config_json=json.dumps(cfg), description=json.dumps(desc))
    log('saved', fn)

def main():
    cmd = sys.argv[1]
    if cmd == 'run':
        for cfg in json.load(open(sys.argv[2])):
            try: run_one3(cfg)
            except Exception as e:
                import traceback; traceback.print_exc()
                write_csv(cfg.get('csv', 'runs_poly.csv'), [dict(name=cfg.get('name', ''), cls='ERROR', error=repr(e)[:300])])
        log('RUN_DONE')
    elif cmd == 'save':                    # export the (cached) design in the certifier data layout; lambda tables taken from a run CSV if given
        cfg = json.load(open(sys.argv[2]))[0]; P = setup3(cfg); res = []
        if len(sys.argv) > 4 and os.path.exists(sys.argv[4]):
            for r in csv.DictReader(open(sys.argv[4])):
                if r.get('cls') not in ('ALL', 'ERROR', 'DESIGN', None, '') and r.get('lam_table'):
                    tab = [tuple(map(float, t.split(':'))) for t in r['lam_table'].split()]
                    res.append(dict(cls=r['cls'], lam_table=r['lam_table'], lams=[l for _, l in tab], klist=[k for k, _ in tab]))
        if res: cfg['klist'] = res[0]['klist']
        passk = None
        if res and all(len(r['lams']) == len(cfg['klist']) for r in res):
            for j, k in enumerate(cfg['klist']):
                if all(r['lams'][j] <= 1 for r in res): passk = k; break
        save_cert3(P, cfg, [], res, passk, sys.argv[3])
    elif cmd == 'design':
        for cfg in json.load(open(sys.argv[2])):
            cfg = dict(cfg, design_only=True)
            try: run_one3(cfg)
            except Exception as e:
                import traceback; traceback.print_exc()
        log('DESIGN_DONE')

if __name__ == '__main__':
    main()
