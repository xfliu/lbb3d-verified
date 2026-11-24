"""lc_cert2.py -- computer-assisted proof of kappa(cube) <= kappa0 via Theorem 'reliability' of lbb3d_cube.tex (plan B).
 pieces   : sub-tetrahedra of the conical multiplier mesh (adaptive red refinement; exact dyadic barycentric vertices)
 weight   : on a piece P of tet T:  C'(x) = B_P + psi_P(x) e0 e0^T <= C(x) - rho_up e0 e0^T,
            B_P = kappa0' I - W_up(T) + (phi_min - rho_up) e0e0^T (exact dyadic, PD checked exactly),
            psi_P(x) = Phi_poly(x) - phi_min >= 0 (quadratic: sum of the bumps containing P);
            C'^-1 <= B_P^-1 - lam_P psi_P(x) u u^T,  u = B_P^-1 e0,  lam_P <= 1/(1 + psi_max b00)   (Sherman-Morrison + chord of a concave function)
 correctors: continuous P2 on the conical mesh (zero on x_i = 1, class parity on x_i = 0) + gamma e0 (class 111)
 Gram     : exact Grundmann-Moeller rules, midpoint-radius interval arithmetic, rim of representer spheres by Young's inequality; final test in Arb."""
import sys, os, time, json, math, itertools, hashlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import numpy as np
import lc_core as C
import lc_geom as G
import lc_cert as L1
from lc_cert import IA, Fail, require, log, peak_gb, Data, ClassData, eval_D, Acc, d2_bounds, rem_const, harmonic_checks, final_lambda, Dstar_pattern
U = C.U; QW = G.QW
KAPPA_LOWER_ENCLOSED = L1.KAPPA_LOWER_ENCLOSED
PRM = dict(LR=2, LMAX=4, LMAXC=3, EPSB=1e9, EPSC=0.08, RHOLM=0.05, DIP=0.0, MU=1, RULES=(1, 2, 3, 4, 5, 6), CREF=0, PDEG=3, SDELTA=3)   # [L-prism generalisation] CREF; [audit r3 ported] PDEG: max Taylor degree, SDELTA: rule of the Young remainder

def ball_checks2(D):
    res = dict(R_is_dist=True, r_le_R=True, Rp_lt_R=True, beta_pos=True)
    for b in D.balls:
        if D.dom is not None:                                                                    # [L-prism generalisation]
            if not (D.dom.in_closed_F(b['a']) and D.dom.dist_ok(b['a'], b['R'])): res['R_is_dist'] = False   # a in closed F, B(a,R) in Omega (exact)
        elif b['R'] != min(h - x for h, x in zip(D.hi, b['a'])) or min(b['a']) < 0: res['R_is_dist'] = False      # [box generalisation] R = dist(a, boundary of the box)
        if not (0 < b['r'] <= b['R']): res['r_le_R'] = False
        if not (0 < b['Rp'] < b['R']): res['Rp_lt_R'] = False
        if not b['beta'] > 0: res['beta_pos'] = False
    res['all'] = all(res.values()); return res

def _children_bary():
    e = np.eye(4, dtype=np.int64) * 2; m = lambda i, j: (e[i] + e[j]) // 2
    m01, m02, m03, m12, m13, m23 = m(0, 1), m(0, 2), m(0, 3), m(1, 2), m(1, 3), m(2, 3)
    ch = [(e[0], m01, m02, m03), (m01, e[1], m12, m13), (m02, m12, e[2], m23), (m03, m13, m23, e[3]),
          (m01, m02, m03, m13), (m01, m02, m12, m13), (m02, m03, m13, m23), (m02, m12, m13, m23)]
    return np.array([np.stack(c) for c in ch])
CHB = _children_bary()                         # child k, vertex v, parent-barycentric coordinate (x2)
def refine_bary(Lam): return np.einsum('kvw,nwj->nkvj', CHB, Lam).reshape(-1, 4, 4)

def red_tiling_check():
    """exact: the 8 children have volume 1/8 each and tile the parent (each child's barycentric vertices are >= 0 -> child inside parent;
       volumes sum to the parent's; distinct children have disjoint interiors: checked by a separating barycentric plane test)"""
    ok = True; vols = []
    for k in range(8):
        M = np.array([[Fr(int(x), 2) for x in CHB[k, v]] for v in range(4)])
        Mm = [[M[v][j] for j in range(1, 4)] for v in range(4)]
        d = G.det3(tuple(Mm[1][i] - Mm[0][i] for i in range(3)), tuple(Mm[2][i] - Mm[0][i] for i in range(3)), tuple(Mm[3][i] - Mm[0][i] for i in range(3)))
        vols.append(abs(d))
    ok &= all(v == Fr(1, 8) for v in vols)
    # disjointness: random dense points inside the parent belong to exactly one child (exact rational barycentric test)
    rng = np.random.default_rng(3)
    for _ in range(400):
        w = rng.integers(1, 1000, 4); p = [Fr(int(x), int(w.sum())) for x in w]
        cnt = 0
        for k in range(8):
            M = [[Fr(int(x), 2) for x in CHB[k, v]] for v in range(4)]
            # solve p = sum_v mu_v M[v]  (4x4 exact)
            A = [[M[v][j] for v in range(4)] for j in range(4)]
            mu = _solve4(A, p)
            if all(m > 0 for m in mu): cnt += 1
        ok &= cnt == 1
    return ok
def _solve4(A, b):
    A = [row[:] + [b[i]] for i, row in enumerate(A)]; n = 4
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c] != 0); A[c], A[p] = A[p], A[c]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c] / A[c][c]; A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [A[i][n] / A[i][i] for i in range(n)]


def face_planes(V):
    """outward unit normals and offsets of the 4 faces of each tet (float); a face whose orientation test is ambiguous gets offset +inf (unused).
       Used only for the lower bound dist(c, T) >= max_f (n_f.c - o_f) - 1e-10  (|coordinates| <= 2, float errors < 1e-13)"""
    n = V.shape[0]; Ns = np.zeros((n, 4, 3)); Os = np.full((n, 4), np.inf)
    for k, (f, o) in enumerate((((1, 2, 3), 0), ((0, 2, 3), 1), ((0, 1, 3), 2), ((0, 1, 2), 3))):
        a, b, c = V[:, f[0]], V[:, f[1]], V[:, f[2]]; nr = np.cross(b - a, c - a); ln = np.linalg.norm(nr, axis=1)
        so = ((V[:, o] - a) * nr).sum(1); good = (np.abs(so) > 1e-9 * ln * np.linalg.norm(V[:, o] - a, axis=1)) & (ln > 0)
        nr = np.where(good[:, None], -np.sign(so)[:, None] * nr / np.where(ln > 0, ln, 1)[:, None], 0.0)
        Ns[:, k] = nr; Os[:, k] = np.where(good, (nr * a).sum(1), np.inf)
    return Ns, Os

def d2_exact(D, V, c, planes=None):
    """exact squared distances for exact dyadic vertices V (n,4,3) (scale 2^(QV+LMAX)) and a dyadic centre c (Fractions):
       returns (d2max, d2box) as int64 in units 2^-2(QV+LMAX): max over the vertices of |v-c|^2, and dist^2(c, bounding box);
       plus a float lower bound of dist(c, piece) from the face planes (interval arithmetic) in units 1"""
    sc = D.QV + PRM['LMAX']; Vi = np.rint(np.ldexp(V, sc)).astype(np.int64)
    require(bool((np.ldexp(Vi.astype(np.float64), -sc) == V).all()), 'piece vertices are dyadic at scale 2^-%d' % sc)
    ci = np.array([int(x * (1 << sc)) for x in c], dtype=np.int64); require(all(Fr(int(ci[i]), 1 << sc) == c[i] for i in range(3)), 'centre dyadic')
    dv = Vi - ci[None, None, :]; d2max = (dv * dv).sum(2).max(1)
    lo = Vi.min(1); hi = Vi.max(1); gap = np.maximum(np.maximum(lo - ci, ci - hi), 0); d2box = (gap * gap).sum(1)
    if planes is None: planes = face_planes(V)
    cf = np.array([float(x) for x in c]); pg = np.maximum((planes[0] @ cf - planes[1]).max(1) - 1e-10, 0.0)
    return d2max, d2box, pg, sc

def _sq_int(q, sc):
    """q^2 * 2^(2 sc) as an exact integer (q dyadic)"""
    v = q * (1 << sc); require(v.denominator == 1, 'radius dyadic at scale'); return int(v.numerator) ** 2

# ======================================================================================== pieces
_G2 = {}
def _phys(D, t, Lam):
    Xt = np.ldexp(D.Xi[D.tets[t]].astype(np.float64), -D.QV)
    return np.einsum('nvj,jd->nvd', Lam.astype(np.float64), Xt) / float(1 << PRM['LMAX'])      # exact: dyadic, < 53 bits

def piece_data(D, V, Wf_t, k0f):
    """exact dyadic vertices V (n,4,3) -> bump use (contained), phi_min, phi_max, rho_up, representer status (all containment and
       disjointness decisions exact in integers; the open balls B(a,R), B(a,R') and the closed bump balls are treated exactly)"""
    n = V.shape[0]; nc = len(D.copies)
    cont = np.zeros((n, nc), bool); phmin = np.zeros(n); phmax = np.zeros(n); rho = np.zeros(n); crossb = np.zeros(n); rcross = np.zeros(n, bool)
    rst = np.full((n, nc), 2, dtype=np.int8); pl = face_planes(V)
    for ci, cp in enumerate(D.copies):
        b = D.balls[cp['k']]; d2max, d2box, pg, sc = d2_exact(D, V, cp['c'], pl)
        f2 = float(2 ** (-2 * sc)); bt = float(b['beta'])
        r2i = _sq_int(b['r'], sc); R2i = _sq_int(b['R'], sc); Rp2i = _sq_int(b['Rp'], sc)
        r = float(b['r']); R = float(b['R']); Rp = float(b['Rp'])
        dlow2 = np.maximum(d2box * f2, (pg * pg) * (1 - 16 * U))            # lower bound of dist^2 (float, for phi_max only)
        ct = d2max <= r2i; cont[:, ci] = ct                                     # piece inside the closed bump ball (exact)
        disj_b = (d2box >= r2i) | (pg >= r * (1 + 1e-12))
        crossb += np.where(~ct & ~disj_b, 1.0, 0.0)
        phmin += np.where(ct, bt * ((1 - d2max * f2 / float(b['r'] ** 2) * (1 + 4 * U)) - 8 * U), 0.0)
        phmax += np.where(ct, bt * ((1 - dlow2 / float(b['r'] ** 2) * (1 - 4 * U)) + 8 * U), 0.0)
        disj_R = (d2box >= R2i) | (pg >= R * (1 + 1e-12))                       # piece does not meet the open ball B(a,R) (exact or plane bound)
        rho += np.where(~disj_R, float(b['beta'] * rem_const(b)) * (1 + 4 * U), 0.0)
        rcross |= ~disj_R & ~(d2max < R2i)
        ins = d2max <= Rp2i; out = (d2box >= Rp2i) | (pg >= Rp * (1 + 1e-12))
        rst[ins, ci] = 1; rst[out & ~ins, ci] = 0
    phmin = phmin - 64 * U * nc * np.abs(phmin) - 1e-300; phmax = phmax + 64 * U * nc * np.abs(phmax) + 1e-300; rho = rho * (1 + 64 * U * nc) + 1e-300
    return cont, phmin, phmax, rho, rst, (crossb, rcross)

def _refine_tet(t):
    D = _G2['D']; k0f = float(_G2['k0']); Wf = np.ldexp(_G2['Wup'][t].astype(np.float64), -QW); LM = PRM['LMAX']
    Lam = (np.eye(4, dtype=np.int64) << LM)[None]; lev = 0; acc = []; ch = np.zeros(1, np.int64)     # [L-prism generalisation] ch: level-1 child containing the piece
    while len(Lam):
        V = _phys(D, t, Lam); cont, phmin, phmax, rho, rst, (crossb, rcross) = piece_data(D, V, Wf, k0f)
        rim = (rst == 2).any(1)
        Bm = np.repeat((k0f * np.eye(4) - Wf)[None], len(Lam), 0); Bm[:, 0, 0] += phmin - rho
        lmin = np.linalg.eigvalsh(Bm)[:, 0]; ok = lmin > 0
        Bm0 = Bm.copy(); Bm0[:, 0, 0] += rho; lmin0 = np.linalg.eigvalsh(Bm0)[:, 0]          # margin without the remainder density
        b00 = np.full(len(Lam), np.inf); b00[ok] = np.linalg.inv(Bm[ok])[:, 0, 0]
        m_ = np.maximum(phmax - phmin, 0.0); c_ = m_ * b00
        chord_loss = np.where(np.isfinite(c_), m_ * np.minimum(c_, 1e300) / (4 * (1 + np.minimum(c_, 1e300) / 2)), np.inf)     # Phi-equivalent loss of the chord bound
        ref = ((rim & (lev < PRM['LR'])) | (crossb > PRM['EPSB']) | (chord_loss > PRM['EPSC'])) & (lev < PRM['LMAXC']) | (rcross & (lmin < PRM['RHOLM']) & (lmin < 0.5 * lmin0))
        if PRM['CREF'] and lev == 0: ref[:] = True                                    # [L-prism generalisation] correctors on the red-refined mesh: pieces at level >= 1
        ref &= lev < LM
        kp = ~ref
        if kp.any(): acc.append((Lam[kp], np.full(int(kp.sum()), lev), ch[kp]))
        ch = np.tile(np.arange(8), int(ref.sum())) if lev == 0 else np.repeat(ch[ref], 8)
        Lam = refine_bary(Lam[ref]) // 2 if False else _ref_scaled(Lam[ref], lev); lev += 1
    L_ = np.concatenate([a[0] for a in acc]); lv = np.concatenate([a[1] for a in acc]); cc = np.concatenate([a[2] for a in acc])
    return np.full(len(L_), t, dtype=np.int64), lv, L_, cc

def _ref_scaled(Lam, lev):
    """children of sub-tets stored at the fixed scale 2^LMAX (exact: lev < LMAX)"""
    if len(Lam) == 0: return Lam
    return np.einsum('kvw,nwj->nkvj', CHB, Lam).reshape(-1, 4, 4) // 2

_LOC = {}
def w_diagnostics(D, Wf):
    """[L-prism generalisation] informational only (the proof checks B_P > 0 exactly on every piece): lambda_max(W_T) over the tetrahedra touching
       the re-entrant edge x = y = 0, its end vertex (0,0,1/2), the convex edges and the convex vertices of the true boundary, and elsewhere"""
    one = 1 << D.QV; X = D.Xi; h = one // 2
    if D.domain == 'fichera': return w_diagnostics_fichera(D, Wf)                          # [Fichera generalisation]
    vp = G.vertex_pieces(X, D.QV, D.dom); kinds = [k for k, _ in D.dom.bpieces]
    def planes(v):
        out = set()
        for k in vp[v]:
            if kinds[k] == 'true': out.add(tuple(D.dom.bpieces[k][1][0][0][0]) + (D.dom.bpieces[k][1][0][0][1],))
        return out
    npl = np.array([len(planes(v)) for v in range(len(X))])
    reent = (X[:, 0] == 0) & (X[:, 1] == 0); endv = reent & (X[:, 2] == h)
    T = D.tets; lmax = np.linalg.eigvalsh(Wf)[:, -1]
    cat = dict(reentrant_edge=reent[T].any(1), reentrant_end_vertex=endv[T].any(1),
               convex_edges=((npl >= 2) & ~reent)[T].any(1), convex_vertices=((npl >= 3) & ~reent)[T].any(1))
    cat['elsewhere'] = ~(cat['reentrant_edge'] | cat['convex_edges'])
    _LOC.clear(); _LOC.update({k: np.where(v)[0] for k, v in cat.items()})
    return {k: dict(n_tets=int(v.sum()), max_lambda_max_W=(float(lmax[v].max()) if v.any() else None)) for k, v in cat.items()}

def w_diagnostics_fichera(D, Wf):
    """[Fichera generalisation] informational only: lambda_max(W_T) for tetrahedra touching the three re-entrant edges [0,1] e_i, the Fichera vertex 0,
       the convex edges and convex vertices of the true boundary (>= 2 / >= 3 boundary planes through the vertex, off the re-entrant edges), elsewhere"""
    one = 1 << D.QV; X = D.Xi
    vp = G.vertex_pieces(X, D.QV, D.dom); kinds = [k for k, _ in D.dom.bpieces]
    def planes(v):
        out = set()
        for k in vp[v]:
            if kinds[k] == 'true': out.add(tuple(D.dom.bpieces[k][1][0][0][0]) + (D.dom.bpieces[k][1][0][0][1],))
        return out
    npl = np.array([len(planes(v)) for v in range(len(X))])
    nz = (X == 0).sum(1); reent = (nz >= 2) & (X >= 0).all(1) & (X <= one).all(1); fv = nz == 3
    T = D.tets; lmax = np.linalg.eigvalsh(Wf)[:, -1]
    cat = dict(reentrant_edges=reent[T].any(1), fichera_vertex=fv[T].any(1),
               convex_edges=((npl >= 2) & ~reent)[T].any(1), convex_vertices=((npl >= 3) & ~reent)[T].any(1))
    cat['elsewhere'] = ~(cat['reentrant_edges'] | cat['convex_edges'])
    _LOC.clear(); _LOC.update({k: np.where(v)[0] for k, v in cat.items()})
    return {k: dict(n_tets=int(v.sum()), max_lambda_max_W=(float(lmax[v].max()) if v.any() else None)) for k, v in cat.items()}

# ======================================================================================== [L-prism generalisation] refined corrector mesh
def _child_inv():
    """B_k (4x4): rows = vertices of red child k in parent barycentric coordinates (CHB/2); B_k^-1 is an integer matrix (checked exactly)"""
    out = []
    for k in range(8):
        B = [[Fr(int(x), 2) for x in CHB[k, v]] for v in range(4)]
        Bi = [[None] * 4 for _ in range(4)]
        for j in range(4):
            col = _solve4([[B[v][i] for v in range(4)] for i in range(4)], [Fr(int(i == j)) for i in range(4)])    # B^T y = e_j  -> column j of B^-T
            for v in range(4): Bi[j][v] = col[v]
        # Bi[j][v] = (B^-T)[v][j] = (B^-1)[j][v]
        require(all(x.denominator == 1 for row in Bi for x in row), 'red child inverse integral')
        require(all(sum(Bi[i][m] * B[m][j] for m in range(4)) == (1 if i == j else 0) for i in range(4) for j in range(4)), 'red child inverse exact')
        out.append(np.array([[int(x) for x in row] for row in Bi], dtype=np.int64))
    return np.array(out)

def child_coords(D, P):
    """per piece: child-relative barycentric vertices (exact integers, scale 2^LMAX) lam_rel = lam @ B_k^-1, level lev - 1, child id 8 t + k;
       check: lam_rel >= 0 (piece inside its child) and lam_rel @ B_k == lam exactly"""
    BI = _child_inv(); require(bool((P['lev'] >= 1).all()), 'all pieces at level >= 1 (CREF)')
    P['lam_rel'] = np.einsum('nvj,njk->nvk', P['lam'], BI[P['ch']])
    require(bool((P['lam_rel'] >= 0).all()), 'every piece lies in its red child')
    back = np.einsum('nvk,nkj->nvj', P['lam_rel'], CHB[P['ch']]); require(bool((back == 2 * P['lam']).all()), 'child-relative coordinates exact')
    P['lev_rel'] = P['lev'] - 1; P['ct'] = 8 * P['t'] + P['ch']
    return dict(kind='P2 on the red refinement of every multiplier tetrahedron', n_child_tets=int(8 * len(D.tets)))

class RefinedMesh:
    """[L-prism generalisation] red refinement of the multiplier mesh as a mesh object for SpaceP2 / p1_grads / tet_setup (vertex scale 2^(QV+1))"""
    def __init__(self, D):
        nv = len(D.Xi); E = {}
        for t in D.tets:
            for i, j in itertools.combinations(sorted(int(v) for v in t), 2): E.setdefault((i, j), None)
        edges = sorted(E); eid = {e: nv + k for k, e in enumerate(edges)}
        ea = np.array([e[0] for e in edges]); eb = np.array([e[1] for e in edges])
        self.Xi = np.concatenate([2 * D.Xi, D.Xi[ea] + D.Xi[eb]]).astype(np.int64); self.QV = D.QV + 1
        T = []
        for t in D.tets:
            v = [int(x) for x in t]
            def node(bc):
                nz = [i for i in range(4) if bc[i]]
                return v[nz[0]] if len(nz) == 1 else eid[tuple(sorted((v[nz[0]], v[nz[1]])))]
            for k in range(8): T.append([node(CHB[k, q]) for q in range(4)])
        self.tets = np.array(T, dtype=np.int64)
        for a_ in ('dom', 'group', 'chi', 'domain', 'hi', 'hi_int', 'nG'): setattr(self, a_, getattr(D, a_))
        # exact: every child has volume |T|/8 (sum of 6|det| = 8 * parent's at the doubled scale... i.e. |det_child| (scale 2^(QV+1)) = |det_parent| (scale 2^QV))
        dp = np.array([abs(G.tdet([tuple(int(c) for c in D.Xi[j]) for j in t])) for t in D.tets], dtype=object)
        dc = np.array([abs(G.tdet([tuple(int(c) for c in self.Xi[j]) for j in t])) for t in self.tets], dtype=object).reshape(-1, 8)
        require(all(all(x == dp[i] for x in dc[i]) for i in range(len(dp))), 'red children have volume |T|/8')


def build2(D, kappa0, procs):
    import multiprocessing as mp
    res = {}
    KL = L1.KAPPA_LOWER_BY_DOMAIN[D.domain]                 # [box generalisation] domain-dependent refusal threshold
    if not PRM.get('PDTEST'):                               # [L-prism generalisation] --pdtest (diagnostic, never certifies) skips only this refusal
        require(kappa0 > KL, 'refused: kappa0 = %s is not above the enclosed lower bound %s of kappa(%s)' % (kappa0, KL, D.domain))
    if D.dom is not None:                                   # [L-prism generalisation] non-convex fundamental region, true boundary incl. notch faces, mirrors z = 0 and x = y
        res['domain'] = dict(name=D.domain, diag=D.dom.diag, group_order=D.nG, classes=D.classes, volume_F=str(D.dom.volume), **getattr(D, 'diag_info', {}))
        t0 = time.time(); mc, dets = G.mesh_checks_dom(D.Xi, D.tets, D.QV, D.dom); res['mesh'] = mc; require(mc['tiling'], 'mesh tiling of the fundamental region')
        res['multiplier'] = G.multiplier_checks_dom(D.Xi, D.mi, D.QV, D.dom)
    else:
        t0 = time.time(); mc, dets = G.mesh_checks(D.Xi, D.tets, D.QV, D.hi_int); res['mesh'] = mc; require(mc['tiling'], 'mesh tiling of the octant')
        res['multiplier'] = G.multiplier_checks(D.Xi, D.mi, D.QV, D.tets, D.hi_int)
    require(res['multiplier']['m_zero_on_faces_x=1'] and res['multiplier']['m_normal_component_zero_on_symmetry_planes'], 'multiplier boundary/equivariance')
    res['harmonic'] = harmonic_checks(D); require(res['harmonic']['all'], 'harmonic basis')
    res['balls'] = ball_checks2(D); require(res['balls']['all'], 'ball conditions')
    res['red_refinement_tiling'] = red_tiling_check(); require(res['red_refinement_tiling'], 'red refinement tiles the parent')
    log('exact data checks passed (%.0f s)' % (time.time() - t0))
    t0 = time.time(); Wup, Wf = G.W_exact(D.Xi, D.mi, D.tets, D.QV, D.QM); log('W_T exact -> W_up (%.0f s)' % (time.time() - t0))
    if D.dom is not None: res['W_by_location'] = w_diagnostics(D, Wf)       # [L-prism generalisation] informational (edges / vertices)
    t0 = time.time(); _G2.update(D=D, Wup=Wup, k0=kappa0)
    with mp.get_context('fork').Pool(procs) as pool: R = pool.map(_refine_tet, range(len(D.tets)), chunksize=32)
    P = dict(t=np.concatenate([r[0] for r in R]), lev=np.concatenate([r[1] for r in R]), lam=np.concatenate([r[2] for r in R]), ch=np.concatenate([r[3] for r in R]))
    order = np.argsort(P['t'], kind='stable'); P = {k: v[order] for k, v in P.items()}
    P['tptr'] = np.searchsorted(P['t'], np.arange(len(D.tets) + 1))
    # exact volume identity: sum over the pieces of each tet of 8^-lev = 1
    vs = np.zeros(len(D.tets)); np.add.at(vs, P['t'], np.ldexp(1.0, -3 * P['lev']))
    require(bool((vs == 1.0).all()), 'pieces of every tet have total volume |T| (sum 8^-level = 1, exact in binary)')
    log('pieces: %d (levels %s) (%.0f s)' % (len(P['t']), np.bincount(P['lev']).tolist(), time.time() - t0))
    if PRM['CREF']: res['corrector_mesh'] = child_coords(D, P)                    # [L-prism generalisation]
    res['pieces'] = dict(n=int(len(P['t'])), per_level=np.bincount(P['lev']).tolist())
    # per piece data
    t0 = time.time()
    chunks = np.array_split(np.arange(len(D.tets)), procs * 4)
    _G2['P'] = P
    with mp.get_context('fork').Pool(procs) as pool: R = pool.map(_piece_weights, chunks)
    keys = ['cont', 'phmin', 'phmax', 'rho', 'rst', 'sig']
    for k in keys: P[k] = np.concatenate([r[k] for r in R])
    k0i = (kappa0.numerator << QW) // kappa0.denominator
    uk, inv = np.unique(np.stack([P['t'], P['sig']], 1), axis=0, return_inverse=True); P['widx'] = inv.ravel()
    Bi = np.empty((len(uk), 4, 4), dtype=object)
    for a in range(4):
        for b in range(4): Bi[:, a, b] = [(-int(w) + (k0i if a == b else 0)) for w in Wup[uk[:, 0], a, b]]
    Bi[:, 0, 0] = Bi[:, 0, 0] + np.array([int(s) for s in uk[:, 1]], dtype=object)
    ch = np.array_split(np.arange(len(uk)), procs * 4)
    with mp.get_context('fork').Pool(procs) as pool:
        pd = np.concatenate(pool.map(C.pd_bareiss, [Bi[c] for c in ch]))
    Bf = np.ldexp(Bi.astype(np.float64), -QW); lam = np.linalg.eigvalsh(Bf)[:, 0]
    res['weights'] = dict(n_weights=int(len(uk)), all_pd=bool(pd.all()), min_eig_float=float(lam.min()), kappa0_dyadic_num_2pow50=str(k0i))
    im = int(np.argmin(lam)); pi = int(np.where(P['widx'] == im)[0][0]); tt = int(P['t'][pi])
    Vm = _phys(D, tt, P['lam'][[pi]])[0].mean(0)
    res['weights']['min_eig_at'] = dict(tet=tt, level=int(P['lev'][pi]), centroid=[round(float(v), 4) for v in Vm], phi_min=float(P['phmin'][pi]), rho_up=float(P['rho'][pi]),
                                        min_eig_without_rho=float(np.linalg.eigvalsh(Bf[im] + np.diag([P['rho'][pi], 0, 0, 0]))[0]))
    lw = np.linalg.eigvalsh(np.ldexp(np.array(Wup[:, :, :].astype(np.float64)), -QW))[:, -1]
    res['weights']['kappa0_minus_max_lam_W'] = float(float(kappa0) - lw.max())
    if D.dom is not None:                                   # [L-prism generalisation] informational: smallest eigenvalue of B_P by location
        lamP = lam[P['widx']]; res['weights']['min_eig_by_location'] = {k: (float(lamP[np.isin(P['t'], v)].min()) if np.isin(P['t'], v).any() else None) for k, v in _LOC.items()}
    if not pd.all(): raise Fail('refused: B_P (hence C\') is not positive definite on every piece at kappa0 = %s (min eigenvalue %.3e)' % (kappa0, lam.min()))
    # exact inverse: B^-1 = adj(B)/det(B) -> interval enclosures (entries), u = B^-1 e0, b00
    with mp.get_context('fork').Pool(procs) as pool:
        RI = pool.map(_inv_enclose, [Bi[c] for c in ch])
    P['Minv_m'] = np.concatenate([r[0] for r in RI]); P['Minv_r'] = np.concatenate([r[1] for r in RI])
    b00up = (P['Minv_m'][:, 0, 0] + P['Minv_r'][:, 0, 0])[P['widx']] * (1 + 4 * U)
    psimax = np.maximum(P['phmax'] - P['phmin'], 0.0) * (1 + 4 * U)
    P['lamc'] = (1.0 / (1.0 + psimax * b00up)) * (1 - 1e-12)
    res['weights'].update(max_b00=float(b00up.max()), mean_lamc_where_psi=float(P['lamc'][psimax > 0].mean()) if (psimax > 0).any() else 1.0)
    log('weights: %s (%.0f s)' % (json.dumps(res['weights']), time.time() - t0))
    res['Phi_low_max'] = float(P['phmin'].max()); res['rho_up_max'] = float(P['rho'].max())
    return res, P, Wup

def _piece_weights(tidx):
    D = _G2['D']; P = _G2['P']; Wup = _G2['Wup']; k0f = float(_G2['k0']); out = {k: [] for k in ('cont', 'phmin', 'phmax', 'rho', 'rst', 'sig')}
    for t in tidx:
        a, b = P['tptr'][t], P['tptr'][t + 1]
        if a == b: continue
        V = _phys(D, t, P['lam'][a:b]); cont, phmin, phmax, rho, rst, _ = piece_data(D, V, None, k0f)
        sig = np.floor(np.ldexp(phmin - rho, QW)).astype(np.int64) - 1
        for k, v in zip(('cont', 'phmin', 'phmax', 'rho', 'rst', 'sig'), (cont, phmin, phmax, rho, rst, sig)): out[k].append(v)
    nc = len(D.copies)
    return {k: (np.concatenate(v) if v else (np.zeros((0, nc), bool) if k == 'cont' else np.zeros((0, nc), np.int8) if k == 'rst' else np.zeros(0, np.int64 if k == 'sig' else np.float64))) for k, v in out.items()}

def _inv_enclose(Bi):
    n = Bi.shape[0]; Mm = np.zeros((n, 4, 4)); Mr = np.zeros((n, 4, 4))
    for i in range(n):
        A = [[Fr(int(Bi[i, a, b])) for b in range(4)] for a in range(4)]
        inv = _inv4(A)
        for a in range(4):
            for b in range(4):
                q = inv[a][b] * (1 << QW); f = float(q); Mm[i, a, b] = f; Mr[i, a, b] = abs(f) * 2 * U + 1e-300
    return Mm, Mr
def _inv4(A):
    n = 4; M = [row[:] + [Fr(int(i == j)) for j in range(n)] for i, row in enumerate(A)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0); M[c], M[p] = M[p], M[c]
        pv = M[c][c]; M[c] = [x / pv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]; M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [row[n:] for row in M]

# ======================================================================================== P2 corrector space
class SpaceP2:
    def __init__(self, D, s):
        nv = len(D.Xi); E = set()
        for t in D.tets:
            for i, j in itertools.combinations(sorted(int(v) for v in t), 2): E.add((i, j))
        self.edges = sorted(E); self.eid = {e: nv + k for k, e in enumerate(self.edges)}; self.nn = nv + len(self.edges)
        one = 1 << D.QV; X = D.Xi
        ea = np.array([e[0] for e in self.edges]); eb = np.array([e[1] for e in self.edges])
        self.tie_s = np.zeros(0, np.int64); self.tie_m = np.zeros(0, np.int64); self.tie_g = np.zeros(0, np.int64)
        if D.dom is not None: self._constraints_dom(D, s, ea, eb); return          # [L-prism generalisation]
        # node lies on plane x_i = c iff (vertex coordinate == c) or (both edge endpoints have coordinate c)
        fixed = np.zeros((self.nn, 4), bool)
        for i in range(3):
            Hi = D.hi_int[i]                                    # [box generalisation] outer face x_i = hi_i
            on1 = np.concatenate([X[:, i] == Hi, (X[ea, i] == Hi) & (X[eb, i] == Hi)]); fixed[on1] = True
            on0 = np.concatenate([X[:, i] == 0, (X[ea, i] == 0) & (X[eb, i] == 0)])
            for j in range(3):
                if (s[i] + (1 if i == j else 0)) % 2 == 0: fixed[on0, j] = True
            if s[i] == 1: fixed[on0, 3] = True
        self.fixed = np.concatenate([fixed.ravel(), [not (s == (1, 1, 1))]]); self.ndof = len(self.fixed); self.gdof = self.ndof - 1
        self.free = np.where(~self.fixed)[0]
    def _constraints_dom(self, D, s, ea, eb):
        """[L-prism generalisation] node = vertex or edge midpoint; its boundary pieces are decided exactly from its coordinates (2x scaled integers).
           true boundary: all 4 components fixed (chi in H^1_0).  mirror z = 0 (class s_3): as on x_i = 0 for the cube.
           mirror x = y (class e, g = Q, det Q = -1): the extension is continuous iff phi = chi(Q) det(Q) Q phi, s = chi(Q) s on the plane:
             e = 0: phi_3 = 0, phi_2 = -phi_1, s free;   e = 1: s = 0, phi_2 = phi_1, phi_3 free   (ties slave phi_2 -> master phi_1)."""
        one = 1 << D.QV; X = D.Xi.astype(object)
        PI = [G._piece_int(pc, one) for _, pc in D.dom.bpieces]; kinds = [k for k, _ in D.dom.bpieces]
        PI2 = [([(a, 2 * b) for a, b in eqs], [(a, 2 * b) for a, b in ineqs]) for eqs, ineqs in PI]
        pts2 = [tuple(2 * int(c) for c in x) for x in D.Xi.tolist()] + [tuple(int(D.Xi[a, i]) + int(D.Xi[b, i]) for i in range(3)) for a, b in zip(ea, eb)]
        fixed = np.zeros((self.nn, 4), bool); ts = []; tm = []; tg = []; sz = s[2]; e = s[3]
        self.n_nodes_by_kind = {}
        for nd, x in enumerate(pts2):
            ks = {kinds[k] for k, pi in enumerate(PI2) if G._in_int(pi, x)}
            for kd in ks: self.n_nodes_by_kind[kd] = self.n_nodes_by_kind.get(kd, 0) + 1
            if 'true' in ks: fixed[nd] = True; continue
            if 'mirror_z' in ks:
                for j in range(3):
                    if (sz + (1 if j == 2 else 0)) % 2 == 0: fixed[nd, j] = True
                if sz == 1: fixed[nd, 3] = True
            if 'mirror_diag' in ks:
                if e == 0: fixed[nd, 2] = True; sg = -1
                else: fixed[nd, 3] = True; sg = 1
                if fixed[nd, 0] or fixed[nd, 1]: fixed[nd, 0] = fixed[nd, 1] = True
                else: ts.append(4 * nd + 1); tm.append(4 * nd); tg.append(sg)
            mk = [kd for kd in sorted(ks) if kd in getattr(D.dom, 'mirror_elems', {})]          # [Fichera generalisation] mirrors of transpositions g
            if mk:
                # continuity of the class extension on the mirror of g:  phi = chi(g) det(g) g phi,  s = chi(g) s;  all mirrors through the node,
                # solved exactly by a signed union-find over the 4 components (root = smallest index = master; contradiction x = -x => 0)
                par = list(range(4)); sgn = [1, 1, 1, 1]; zr = [bool(fixed[nd, c]) for c in range(4)]
                def fnd(i):
                    sg_ = 1
                    while par[i] != i: sg_ *= sgn[i]; i = par[i]
                    return i, sg_
                def rel(a_, b_, c_):                                      # x_a = c x_b
                    ra, sa = fnd(a_); rb, sb = fnd(b_); t_ = sa * c_ * sb    # x_ra = t x_rb
                    if ra == rb:
                        if t_ == -1: zr[ra] = True
                        return
                    lo_, hi_ = min(ra, rb), max(ra, rb); par[hi_] = lo_; sgn[hi_] = t_; zr[lo_] = zr[lo_] or zr[hi_]
                for kd in mk:
                    g = D.dom.mirror_elems[kd]; cg = D.chi(s, g) * L1.DOM.g_det(g); p = g[0]
                    for i in range(3):
                        if p[i] == i:
                            if cg * g[1][i] == -1: zr[i] = True
                        else: rel(i, p[i], cg * g[1][i])
                    if D.chi(s, g) == -1: zr[3] = True
                for c_ in range(4):
                    r_, sg_ = fnd(c_)
                    if zr[r_]: fixed[nd, c_] = True
                    elif r_ != c_: ts.append(4 * nd + c_); tm.append(4 * nd + r_); tg.append(sg_)
        usegam = all(D.chi(s, g) == L1.DOM.g_det(g) for g in D.group)
        self.fixed = np.concatenate([fixed.ravel(), [not usegam]]); self.ndof = len(self.fixed); self.gdof = self.ndof - 1
        self.tie_s = np.array(ts, np.int64); self.tie_m = np.array(tm, np.int64); self.tie_g = np.array(tg, np.int64)
        slave = np.zeros(self.ndof, bool); slave[self.tie_s] = True
        require(not slave[self.tie_m].any() and not self.fixed[self.tie_m].any() and not self.fixed[self.tie_s].any(), 'tie structure')
        self.free = np.where(~self.fixed & ~slave)[0]
    def prolong(self):
        """T (ndof x nfree): full dof vector = T @ free vector (identity on free dofs, ties slave = sign * master, zero on fixed dofs)"""
        import scipy.sparse as sp
        pos = -np.ones(self.ndof, np.int64); pos[self.free] = np.arange(len(self.free))
        r = np.concatenate([self.free, self.tie_s]); c = np.concatenate([np.arange(len(self.free)), pos[self.tie_m]])
        v = np.concatenate([np.ones(len(self.free)), self.tie_g.astype(np.float64)])
        require(bool((c >= 0).all()), 'tie masters are free dofs')
        return sp.csr_matrix((v, (r, c)), shape=(self.ndof, len(self.free)))
    def tet_dofs(self, D, t):
        v = [int(x) for x in D.tets[t]]; nodes = v + [self.eid[tuple(sorted((v[i], v[j])))] for i, j in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))]
        return np.array([4 * nd + c for nd in nodes for c in range(4)])

EDG = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
def p2_grads(lamT, g):
    """lamT: IA (n,4) barycentric coordinates w.r.t. T; g: list of 4 IA (1,3) exact barycentric gradients -> 10 IA (n,3)"""
    n = lamT.m.shape[0]; out = []
    gl = [IA(np.broadcast_to(gi.m, (n, 3)), np.broadcast_to(gi.r, (n, 3))) for gi in g]
    lc = [IA(lamT.m[:, i:i + 1], lamT.r[:, i:i + 1]) for i in range(4)]
    for i in range(4): out.append((lc[i] * 4.0 - 1.0) * gl[i])
    for i, j in EDG: out.append((lc[i] * gl[j] + lc[j] * gl[i]) * 4.0)
    return out

def p2_grads_float(lam, g):
    out = [(4 * lam[:, i:i + 1] - 1) * g[i][None] for i in range(4)]
    for i, j in EDG: out.append(4 * (lam[:, i:i + 1] * g[j][None] + lam[:, j:j + 1] * g[i][None]))
    return out

# ======================================================================================== per-tet integration
class Rules2:
    def __init__(self):
        self.gm = {}; self.ok = {}
        for s in PRM['RULES']:
            R = C.gm_rule(s); ok = C.gm_check(R, 2 * s + 1); require(ok, 'GM rule s=%d exact to degree %d' % (s, 2 * s + 1)); self.ok['GM%d_deg%d' % (s, 2 * s + 1)] = ok
            Lm = np.array([[float(l) for l in lam] for _, lam in R]); Wm = np.array([float(w) for w, _ in R])
            self.gm[s] = (IA(Lm, np.abs(Lm) * U + C.ETA), IA(Wm, np.abs(Wm) * U + C.ETA), Lm, Wm)

_GV = {}
def tet_setup(t, D=None):
    """exact per-tet data: barycentric gradients (IA), |T| (IA), physical vertices (exact floats)"""
    D = _GV['D'] if D is None else D; g = L1.p1_grads(D, t)                                # [L-prism generalisation] D may be the refined corrector mesh
    v = [tuple(int(c) for c in D.Xi[j]) for j in D.tets[t]]; d6 = abs(G.tdet(v))
    vol = Fr(d6, 6 * (1 << (3 * D.QV))); vf = float(vol); volT = IA(np.array(vf), np.array(abs(vf) * U + 1e-300))
    Xt = np.ldexp(D.Xi[D.tets[t]].astype(np.float64), -D.QV)
    return g, volT, Xt

def pieces_points(RU, s, Lam_sub, lev, volT, Xt):
    """GM rule s on sub-tets with barycentric vertex matrix Lam_sub (n,4,4) (scale 2^LMAX) of T:
       returns lamT IA (n*nq,4), x IA (n*nq,3), w IA (n*nq)"""
    Lq, Wq, Lqm, Wqm = RU.gm[s]; n = Lam_sub.shape[0]; nq = Lqm.shape[0]
    Lf = Lam_sub.astype(np.float64) / float(1 << PRM['LMAX'])          # exact
    lm = np.einsum('qv,nvj->nqj', Lq.m, Lf); lr = np.einsum('qv,nvj->nqj', Lq.r, Lf)
    lr = C.rup(lr + 8 * U * np.einsum('qv,nvj->nqj', np.abs(Lq.m), Lf))
    lamT = IA(lm.reshape(-1, 4), lr.reshape(-1, 4))
    x = C.ia_matmul_exact(lamT, Xt)
    vs = np.ldexp(1.0, -3 * lev)                                         # |P| = |T| 8^-lev (exact factor)
    wm = (Wq.m[None, :] * vs[:, None]); wr = (Wq.r[None, :] * vs[:, None])
    w = IA(wm.ravel(), wr.ravel()) * volT
    return lamT, x, w

def apply_Mia(Mm, Mr, K):
    """interval matrix (n,4,4) times IA (n,4,N)"""
    m = np.einsum('nij,njk->nik', Mm, K.m)
    r = np.einsum('nij,njk->nik', np.abs(Mm), K.r) + np.einsum('nij,njk->nik', Mr, np.abs(K.m) + K.r)
    r = C.rup(r + 5 * U * np.einsum('nij,njk->nik', np.abs(Mm), np.abs(K.m)))
    return IA(m, r)

def psi_at(D, x, cont_row, phmin):
    """psi(x) = sum_{bump copies containing the piece} beta (1 - |x-c|^2/r^2) - phi_min   (IA, per point)"""
    n = x.m.shape[0]; acc = IA(np.full(n, -phmin), np.zeros(n))
    for ci in np.where(cont_row)[0]:
        cp = D.copies[ci]; b = D.balls[cp['k']]; c = np.array([float(v) for v in cp['c']])
        z = x - c[None, :]; r2 = IA(z.m[:, 0], z.r[:, 0]).sq() + IA(z.m[:, 1], z.r[:, 1]).sq() + IA(z.m[:, 2], z.r[:, 2]).sq()
        ir2 = float(1 / b['r'] ** 2); acc = acc + (1.0 - r2 * IA(np.array(ir2), np.array(ir2 * 2 * U))) * float(b['beta'])
    return acc

def _ia_col(A, j): return IA(A.m[:, j], A.r[:, j])
def _psi_points(D, P, sel, x, nq):
    """psi at the points of the pieces sel (nq points each), vectorised over the bump copies"""
    n = len(sel) * nq; contp = np.repeat(P['cont'][sel], nq, 0)
    m = -np.repeat(P['phmin'][sel], nq); r = np.zeros(n)
    for ci in np.where(contp.any(0))[0]:
        msk = contp[:, ci]; cp = D.copies[ci]; b = D.balls[cp['k']]; c = np.array([float(v) for v in cp['c']])
        z = IA(x.m[msk], x.r[msk]) - c[None, :]
        r2 = IA(z.m[:, 0], z.r[:, 0]).sq() + IA(z.m[:, 1], z.r[:, 1]).sq() + IA(z.m[:, 2], z.r[:, 2]).sq()
        ir2 = float(1 / b['r'] ** 2); tm = (1.0 - r2 * IA(np.array(ir2), np.array(ir2 * 2 * U))) * float(b['beta'])
        m[msk] += tm.m; r[msk] += tm.r
    r = C.rup(r + 2 * U * (np.abs(m) + 1) * contp.sum(1))
    return IA(m, r)

def verify_tets(tidx):
    """integrand on a piece (chord form):  (M00 - lam psi M00^2) D D^T - 2 sym[ D ((Mc)_0 (1 - lam psi M00))^T ] + [ c^T M c - lam psi (Mc)_0^2 ],
       M = B^-1 (interval), c = D* chi + gamma e0;  degrees 12 / 8 / 4 (with psi) and 10 / 6 / 2 (without): GM s = 6/5, 4/3, 2/1"""
    D = _GV['D']; CD = _GV['CD']; SP = _GV['SP']; RU = _GV['RU']; P = _GV['P']; CHI = _GV['CHI']; N = CD.N
    aM = Acc(N); aR = Acc(N); aD = Acc(N); delta = 0.0; npts = 0; nrim = 0
    act_cols = CD.cop_active
    LAM, LEV = (P['lam_rel'], P['lev_rel']) if PRM['CREF'] else (P['lam'], P['lev'])     # [L-prism generalisation] corrector-tet relative pieces
    for t in tidx:
      for idx, g, volT, Xt, dofs in tet_groups(t):                                         # [L-prism generalisation] one group per corrector tetrahedron
        chiT = CHI[dofs]; gam = CHI[SP.gdof] if CD.usegam else None
        rst = P['rst'][idx]; hasD = (rst[:, act_cols] != 0).any(1); rim = (rst[:, act_cols] == 2).any(1); haspsi = P['cont'][idx].any(1)
        # branch for rim pieces (exactly the same polynomial branch is used in all three terms) and Young remainder
        actp_all = rst == 1
        if rim.any():
            ri = idx[rim]; Vs = _phys(D, t, P['lam'][ri])
            b00r = P['Minv_m'][P['widx'][ri], 0, 0] + P['Minv_r'][P['widx'][ri], 0, 0]
            br, dl, ebar = rim_branch(D, CD, Vs, rst[rim], b00r, np.ldexp(1.0, -3 * P['lev'][ri]) * (volT.m + volT.r))
            delta += dl; nrim += int(rim.sum()); actp_all[rim] = br
            # matrix remainder: Delta += b00 n_P ebar_c^2 int_P v_c v_c^T  (v_c = omega_c P_j(x - c), exact rule s = 3)
            nP = (ebar > 0).sum(1)
            lamT, x, w = pieces_points(RU, PRM['SDELTA'], LAM[ri], LEV[ri], volT, Xt); nq3 = RU.gm[PRM['SDELTA']][2].shape[0]   # [audit r3 ported] v_c v_c^T has degree 2*PDEG
            for ci in np.where((ebar > 0).any(0))[0]:
                sel_p = np.where(ebar[:, ci] > 0)[0]; pts = (sel_p[:, None] * nq3 + np.arange(nq3)[None]).ravel()
                cols, Cm, Rp2, cen = CD.cop_cols[ci]
                z = IA(x.m[pts], x.r[pts]) - np.array([float(v) for v in cen])[None, :]
                Pv = C.ia_matmul_exact(L1.monomials_ia(z, D.hmono), Cm)
                Vfull = IA(np.zeros((len(pts), CD.N)), np.zeros((len(pts), CD.N))); Vfull.m[:, cols] = np.ldexp(Pv.m, CD.k2[cols][None, :]); Vfull.r[:, cols] = np.ldexp(Pv.r, CD.k2[cols][None, :])
                coef = np.repeat(b00r[sel_p] * nP[sel_p] * ebar[sel_p, ci] ** 2 * (1 + 1e-12), nq3)
                aD.add(Vfull, Vfull, IA(w.m[pts], w.r[pts]) * IA(coef, np.zeros(len(coef))))
        dD = 2 * PRM['MU'] + PRM['PDEG']; sr = lambda deg: (deg) // 2            # smallest s with 2s+1 >= deg   [audit r3 ported] degree of psi^mu P_j is 2 mu + PDEG
        for gm_, (sDD, sX, sC) in (((hasD & haspsi), (sr(2 * dD + 2), sr(dD + 3), 2)), ((hasD & ~haspsi), (sr(2 * dD), sr(dD + 1), 1)), ((~hasD & haspsi), (0, 0, 2)), ((~hasD & ~haspsi), (0, 0, 1))):
            allsel = np.where(gm_)[0]
            if len(allsel) == 0: continue
            for term, s_ in (('DD', sDD), ('X', sX), ('CC', sC)):
                if s_ == 0: continue
                nq = RU.gm[s_][2].shape[0]; csz = max(1, 8000 // nq)
                for c0 in range(0, len(allsel), csz):
                    loc = allsel[c0:c0 + csz]; sel = idx[loc]
                    lamT, x, w = pieces_points(RU, s_, LAM[sel], LEV[sel], volT, Xt); n = len(w.m)
                    wi = P['widx'][sel]; Mm = np.repeat(P['Minv_m'][wi], nq, 0); Mr = np.repeat(P['Minv_r'][wi], nq, 0)
                    M00 = IA(Mm[:, 0, 0], Mr[:, 0, 0])
                    trow = np.repeat(rim[loc], nq)
                    lps = _psi_points(D, P, sel, x, nq) * IA(np.repeat(P['lamc'][sel], nq), np.zeros(n)) if haspsi[loc].any() else IA(np.zeros(n))
                    if term in ('DD', 'X'):
                        act = np.repeat(actp_all[loc], nq, 0); Dh = eval_D(D, CD, x, act); Dh = IA(np.ldexp(Dh.m, CD.k2[None, :]), np.ldexp(Dh.r, CD.k2[None, :]))
                    if term in ('X', 'CC'):
                        Bq = Dstar_pattern(p2_grads(lamT, g))
                        c = C.ia_matmul_exact(IA(Bq.m.reshape(n * 4, 40), Bq.r.reshape(n * 4, 40)), chiT)
                        cm = c.m.reshape(n, 4, N); cr = c.r.reshape(n, 4, N)
                        if gam is not None: cm = cm.copy(); cm[:, 0, :] += gam[None]; cr = C.rup(cr + 2 * U * np.abs(cm))
                        c = IA(cm, cr); Y = apply_Mia(Mm, Mr, c); Y0 = IA(Y.m[:, 0, :], Y.r[:, 0, :])
                    for tgt, msk in ((aR, trow), (aM, ~trow)):
                        if not msk.any(): continue
                        sub = lambda A: IA(A.m[msk], A.r[msk])
                        if term == 'DD':
                            om = M00 - lps * M00 * M00
                            tgt.add(sub(Dh), sub(Dh), sub(w * om))
                        elif term == 'X':
                            fac = 1.0 - lps * M00; z = IA(Y0.m * fac.m[:, None], C.rup(np.abs(Y0.m) * fac.r[:, None] + Y0.r * (np.abs(fac.m) + fac.r)[:, None] + 2 * U * np.abs(Y0.m * fac.m[:, None])))
                            tgt.add(sub(Dh), sub(z), sub(w), sym=True, sign=-1.0)
                        else:
                            mk = np.repeat(msk, 4); ww = IA(np.repeat(w.m, 4), np.repeat(w.r, 4))
                            tgt.add(IA(c.m.reshape(n * 4, N)[mk], c.r.reshape(n * 4, N)[mk]), IA(Y.m.reshape(n * 4, N)[mk], Y.r.reshape(n * 4, N)[mk]), IA(ww.m[mk], ww.r[mk]))
                            if haspsi[loc].any():
                                tgt.add(sub(Y0), sub(Y0), sub(w * lps), sign=-1.0)
                    npts += n
    return aM, aR, delta, npts, nrim, aD

def rim_branch(D, CD, V, st, b00up, volup):
    """branch per rim copy (polynomial if the centroid is inside the sphere, else zero) and the Young remainder
       delta = sum |P| b00 sum_a s_a^2 (sum_C |omega_Ca| e_C sup_P |P_j(x-c)|)^2  (E e0 enters only through (C'^-1)_00 <= b00)"""
    n = V.shape[0]; act = st == 1; E = np.zeros((n, CD.N)); Vi = IA(V); ebar = np.zeros((n, len(D.copies)))
    for ci in CD.cop_active:
        rim = st[:, ci] == 2
        if not rim.any(): continue
        cols, Cm, Rp2, cen = CD.cop_cols[ci]; c = np.array([float(v) for v in cen])
        d2max, d2low = d2_bounds(IA(V[rim]), c)
        ctr = V[rim].mean(1); inside = ((ctr - c) ** 2).sum(1) < Rp2
        e = (np.where(inside, np.maximum(d2max / Rp2 * (1 + 4 * U) - 1, 0), np.maximum(1 - d2low / Rp2 * (1 - 4 * U), 0)) * (1 + 8 * U) + 1e-300) ** PRM['MU'] * (1 + 16 * U)
        ebar[np.where(rim)[0], ci] = e
        lo = V[rim].min(1); hi = V[rim].max(1)
        Zm = np.maximum(np.abs(lo - c), np.abs(hi - c)) * (1 + 4 * U)
        mono = np.stack([Zm[:, 0] ** a_[0] * Zm[:, 1] ** a_[1] * Zm[:, 2] ** a_[2] for a_ in D.hmono], 1) * (1 + 16 * U)
        supP = (mono @ np.abs(Cm)) * (1 + 64 * U)
        E[np.ix_(np.where(rim)[0], cols)] += e[:, None] * supP
        a2 = act[:, ci].copy(); a2[rim] = inside; act[:, ci] = a2
    E = E * (1 + 64 * U)
    dl = volup * b00up * ((E * E) @ CD.s2_up)
    return act, float(dl.sum() * (1 + 1e-12)), ebar

# ======================================================================================== oracle (float)
def oracle_tets(tidx):
    D = _GV['D']; CD = _GV['CD']; SP = _GV['SP']; RU = _GV['RU']; P = _GV['P']; N = CD.N
    rows = []; cols = []; vals = []; Lr = []; Lc = []; DD = np.zeros((N, N))     # [L-prism generalisation] DD: float int D^T C'^-1 D (estimate only)
    LAM, LEV = (P['lam_rel'], P['lev_rel']) if PRM['CREF'] else (P['lam'], P['lev'])     # [L-prism generalisation]
    for t in tidx:
      for idx, g, volT, Xt, dofs in tet_groups(t):                                         # [L-prism generalisation]
        gf = [gi.m[0] for gi in g]
        loc = list(dofs) + ([SP.gdof] if CD.usegam else []); nl = len(loc)
        A = np.zeros((nl, nl)); Lm = np.zeros((nl, N))
        rst = P['rst'][idx]; hasD = (rst[:, CD.cop_active] != 0).any(1)
        for grp0, s_ in ((hasD, 4 if 4 in RU.gm else 3), (~hasD, 2)):
          nq = RU.gm[s_][2].shape[0]; csz = max(1, 6000 // nq); allsel = idx[grp0]
          for c0 in range(0, len(allsel), csz):
            sel = allsel[c0:c0 + csz]; grp = np.ones(len(sel), bool)
            if len(sel) == 0: continue
            lamT, x, w = pieces_points(RU, s_, LAM[sel], LEV[sel], volT, Xt); n = len(w.m)
            Bq = Dstar_pattern([IA(q) for q in p2_grads_float(lamT.m, gf)]).m          # (n,4,40)
            if CD.usegam: Bq = np.concatenate([Bq, np.tile(np.eye(4)[:, :1], (n, 1, 1))], 2)
            wi = P['widx'][sel]; M = np.repeat(P['Minv_m'][wi], nq, 0)
            psi = _psi_points(D, P, sel, x, nq).m
            lamc = np.repeat(P['lamc'][sel], nq); u = M[:, :, 0]
            Mw = M - (lamc * np.maximum(psi, 0))[:, None, None] * np.einsum('ni,nj->nij', u, u)
            MB = np.einsum('nij,njl->nil', Mw, Bq) * w.m[:, None, None]
            A += np.einsum('nil,nim->lm', Bq, MB)
            if s_ in (3, 4):
                act = np.zeros((n, len(D.copies)), bool)
                for ci in CD.cop_active:
                    cols_, Cm, Rp2, cen = CD.cop_cols[ci]; act[:, ci] = ((x.m - np.array([float(v) for v in cen])) ** 2).sum(1) < Rp2
                Dh = eval_D(D, CD, IA(x.m), act).m
                Lm += np.einsum('nl,nk->lk', MB[:, 0, :], Dh)
                DD += Dh.T @ (Dh * (Mw[:, 0, 0] * w.m)[:, None])
        loc = np.array(loc); r_, c_ = np.meshgrid(loc, loc, indexing='ij')
        rows.append(r_.ravel()); cols.append(c_.ravel()); vals.append(A.ravel()); Lr.append(loc); Lc.append(Lm)
    if rows:                                                                               # [L-prism generalisation] sum duplicates inside the chunk
        import scipy.sparse as sp
        ndof = SP.ndof; Ac = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(ndof, ndof)).tocsr()
        lr = np.concatenate(Lr); u, inv = np.unique(lr, return_inverse=True); Lu = np.zeros((len(u), N)); np.add.at(Lu, inv, np.concatenate(Lc))
        return Ac, None, None, [u], [Lu], DD
    return rows, cols, vals, Lr, Lc, DD

def corr_mesh(D):
    """[L-prism generalisation] mesh of the corrector space: the multiplier mesh, or its red refinement (CREF)"""
    if not PRM['CREF']: return D
    if 'DC' not in _GV: _GV['DC'] = RefinedMesh(D)
    return _GV['DC']

def tet_groups(t):
    """[L-prism generalisation] pieces of multiplier tet t grouped by corrector tetrahedron: (piece indices, exact barycentric gradients, |K|, vertices, dofs)"""
    P = _GV['P']; SP = _GV['SP']; DC = corr_mesh(_GV['D']); a, b = P['tptr'][t], P['tptr'][t + 1]
    if a == b: return []
    if not PRM['CREF']:
        g, volT, Xt = tet_setup(t); return [(np.arange(a, b), g, volT, Xt, SP.tet_dofs(DC, t))]
    out = []; ct = P['ct'][a:b]
    for c_ in np.unique(ct):
        idx = a + np.where(ct == c_)[0]; g, volT, Xt = tet_setup(int(c_), DC); out.append((idx, g, volT, Xt, SP.tet_dofs(DC, int(c_))))
    return out

def setup_class2(D, P, s, CHI=None):
    CD = ClassData(D, s); SP = SpaceP2(corr_mesh(D), s); CD.k2 = np.rint(0.5 * np.log2(CD.s2_up)).astype(np.int64)
    dD = 2 * PRM['MU'] + PRM['PDEG']                                                       # [audit r3 ported] every integrand degree within its rule
    require(max(int(D.hdeg[j]) for _, j in CD.funcs) <= PRM['PDEG'] and 2 * PRM['SDELTA'] + 1 >= 2 * PRM['PDEG'] and PRM['SDELTA'] in PRM['RULES']
            and all(sd in PRM['RULES'] and 2 * sd + 1 >= dg for sd, dg in (((2 * dD + 2) // 2, 2 * dD + 2), ((2 * dD) // 2, 2 * dD), ((dD + 3) // 2, dD + 3), ((dD + 1) // 2, dD + 1), (2, 4), (1, 2))),
            'rules exact for the Taylor degree of every functional')
    _GV.update(D=D, CD=CD, SP=SP, P=P); _GV.setdefault('RU', Rules2())
    if CHI is not None: _GV['CHI'] = np.ldexp(CHI, CD.k2[None, :])         # exact column scaling by 2^k2 (verifier only)
    return CD, SP

def tet_order(D, P):
    w = np.diff(P['tptr']).astype(np.float64); order = np.argsort(-w)
    return order

def run_oracle2(D, P, s, procs, fn):
    import multiprocessing as mp, scipy.sparse as sp
    from sksparse.cholmod import cho_factor
    t0 = time.time(); CD, SP = setup_class2(D, P, s); log('class %s: corrector space %d dofs (%.0f s)' % (s, SP.ndof, time.time() - t0)); t0 = time.time()
    chunks = np.array_split(np.arange(len(D.tets)), procs * 16)                            # [L-prism generalisation] contiguous chunks (local dof sets)
    with mp.get_context('fork').Pool(procs) as pool: R = pool.map(oracle_tets, chunks)
    log('class %s oracle: chunk assembly done (%.0f s)' % (s, time.time() - t0))
    Cs = [r[0].tocoo() for r in R if not isinstance(r[0], list)]                         # [L-prism generalisation] one COO concatenation (no repeated sparse sums)
    A = sp.coo_matrix((np.concatenate([q.data for q in Cs]), (np.concatenate([q.row for q in Cs]), np.concatenate([q.col for q in Cs]))), shape=(SP.ndof, SP.ndof)).tocsc()
    del Cs; L = np.zeros((SP.ndof, CD.N))
    for r in R:
        for lr, lc in zip(r[3], r[4]): np.add.at(L, lr, lc)
    fr = SP.free; Tp = SP.prolong()                         # [L-prism generalisation] prolongation (free dofs + ties) instead of plain restriction
    Af = (Tp.T @ A @ Tp).tocsc(); Af = (Af + Af.T) / 2; Af = Af + sp.diags(1e-13 * Af.diagonal() + 1e-300)
    log('class %s oracle: %d free dofs (%d tied), nnz %d (%.0f s)' % (s, len(fr), len(SP.tie_s), Af.nnz, time.time() - t0)); t1 = time.time()
    Lf = np.asarray(Tp.T @ L); X = np.zeros_like(Lf)
    try:
        from threadpoolctl import threadpool_limits; tpl = threadpool_limits(min(procs, 48))      # [L-prism generalisation] threaded BLAS for CHOLMOD only (oracle, float)
    except ImportError: tpl = None
    Af = sp.csc_matrix(Af)
    if Af.shape[0] > 600000: Af.indices = Af.indices.astype(np.int64); Af.indptr = Af.indptr.astype(np.int64)    # [L-prism generalisation] 64-bit CHOLMOD
    F = cho_factor(Af)
    for j0 in range(0, Lf.shape[1], 64): X[:, j0:j0 + 64] = F.solve(np.ascontiguousarray(Lf[:, j0:j0 + 64]))
    if tpl is not None: tpl.unregister()
    log('factor+solve %.0f s, relative residual %.2e' % (time.time() - t1, float(np.linalg.norm(Af @ X - Lf) / max(np.linalg.norm(Lf), 1e-300))))
    # [L-prism generalisation] FLOAT estimate of lambda_max(G) by the Galerkin identity (oracle quadrature, no rim/Young terms; not part of the proof)
    DD = sum(r[5] for r in R); Gf = DD - Lf.T @ X; sq = np.sqrt(CD.s2_up); Gf = D.nG * sq[:, None] * ((Gf + Gf.T) / 2) * sq[None, :]
    lam_est = float(np.linalg.eigvalsh(Gf)[-1]); log('class %s oracle FLOAT estimate lambda_max(G) = %.5f (not a bound)' % (s, lam_est))
    ORACLE_EST[tuple(s)] = lam_est
    CHI = np.asarray(Tp @ X)
    # float estimate of G (Galerkin identity, oracle only): G = DD - X^T A X   (not used by the proof)
    mx = np.abs(CHI).max(); q = 50 - int(math.ceil(math.log2(mx))) if mx > 0 else 0
    ci = np.rint(np.ldexp(CHI, q)).astype(np.int64)
    require(bool(np.array_equal(ci[SP.tie_s], SP.tie_g[:, None] * ci[SP.tie_m])), 'rounded corrector keeps the ties')
    np.savez_compressed(fn, chi_int=ci, q=q, cls=np.array(s), ndof=SP.ndof, N=CD.N, data_sha=D.sha, lam_float_oracle=lam_est)
    log('class %s oracle done: N %d, ndof %d, scale 2^-%d -> %s' % (s, CD.N, SP.ndof, q, fn))

ORACLE_EST = {}
def load_corr2(fn, D, SP, CD, s, corrupt=0.0):
    z = np.load(fn); require(tuple(int(x) for x in z['cls']) == tuple(s) and int(z['ndof']) == SP.ndof and int(z['N']) == CD.N, 'corrector file matches class/space')
    require(bool((np.abs(z['chi_int']) < 2 ** 53).all()), 'corrector integers exactly representable')
    CHI = np.ldexp(z['chi_int'].astype(np.float64), -int(z['q']))
    require(not np.any(CHI[SP.fixed]), 'corrector vanishes on all fixed dofs (true boundary, parity on the mirror planes)')
    require(bool(np.array_equal(CHI[SP.tie_s], SP.tie_g[:, None].astype(np.float64) * CHI[SP.tie_m])), 'corrector satisfies the mirror ties on x = y exactly')   # [L-prism generalisation]
    if corrupt:
        rng = np.random.default_rng(7); sc = np.abs(CHI).max()
        pert = np.ldexp(np.rint(rng.standard_normal(CHI.shape) * corrupt * 2 ** 20), -20) * 2.0 ** math.floor(math.log2(sc)); pert[SP.fixed] = 0
        pert[SP.tie_s] = SP.tie_g[:, None] * pert[SP.tie_m]; CHI = CHI + pert          # [L-prism generalisation] corrupted corrector stays conforming
    return CHI

def run_verify2(D, P, s, procs, fn, corrupt=0.0):
    import multiprocessing as mp
    CD = ClassData(D, s); SP = SpaceP2(corr_mesh(D), s); CHI = load_corr2(fn, D, SP, CD, s, corrupt)     # [L-prism generalisation]
    CD, SP = setup_class2(D, P, s, CHI); order = tet_order(D, P); chunks = [order[i::procs * 8] for i in range(procs * 8)]
    t0 = time.time()
    with mp.get_context('fork').Pool(procs) as pool: R = pool.map(verify_tets, chunks)
    aM = Acc(CD.N); aR = Acc(CD.N); aD = Acc(CD.N); delta = 0.0; pts = 0; nr = 0
    for a, b, dl, np_, nr_, d_ in R: aM.merge(a); aR.merge(b); aD.merge(d_); delta += dl; pts += np_; nr += nr_
    nG = D.nG                                               # [L-prism generalisation] |G| copies of the fundamental region (8 for cube/box)
    Gm = nG * aM.G; Gr = nG * aR.G; Gd = nG * aD.G; em = nG * aM.bound(); er = nG * aR.bound(); ed = nG * aD.bound(); delta = nG * delta * (1 + 1e-12)
    tg = time.time() - t0
    log('class %s Gram: %d points, %d rim pieces, eps_main %.2e, eps_rim %.2e, delta %.3e (%.0f s, peak %.1f GB)' % (s, pts, nr, em, er, delta, tg, peak_gb()))
    t0 = time.time(); fl = final_lambda2(CD, Gm, em, Gr, er, Gd, ed); fl['delta_trace_bound'] = delta; fl.update(N=CD.N, ndof=SP.ndof, points=pts, rim_pieces=nr, gram_time_s=tg, final_time_s=time.time() - t0)
    log('class %s final: %s' % (s, json.dumps(fl)))
    return fl, Gm, Gr, Gd

def final_lambda2(CD, Gm, em, Gr, er, Gd, ed, prec=128):
    """G <= S (Gm + (1+t) Gr + (1+1/t) Gd) S + [ (em + (1+t) er + (1+1/t) ed) |s|^2 ] I  (entrywise error bounds em, er, ed of the float matrices);
       t chosen in floating point, lambda_max of the matrix part by Gershgorin after congruence in Arb"""
    import flint
    flint.ctx.prec = prec; N = CD.N
    k2 = getattr(CD, 'k2', np.zeros(N, dtype=np.int64))
    s = [(flint.arb(q.numerator) / q.denominator / (4 * flint.arb.pi())).sqrt() * flint.arb(2) ** (-int(k)) for q, k in zip(CD.s2q, k2)]   # G_hat was accumulated with columns scaled by 2^k2
    sf = np.array([float(x.mid()) for x in s])
    sym = lambda A: (A + A.T) / 2
    Gm, Gr, Gd = sym(Gm), sym(Gr), sym(Gd)
    Sc = lambda A: sf[:, None] * A * sf[None, :]
    if np.abs(Gr).max() == 0 and np.abs(Gd).max() == 0: t = 0.0
    else:
        ts = np.logspace(-4, 1, 101); vals = [np.linalg.eigvalsh(Sc(Gm + (1 + t) * Gr + (1 + 1 / t) * Gd))[-1] for t in ts]; t = float(ts[int(np.argmin(vals))])
    tt = flint.arb(t); A = flint.arb_mat(N, N)
    cr = (1 + tt); cd = (1 + 1 / tt) if t > 0 else flint.arb(0)
    for i in range(N):
        for j in range(N):
            A[i, j] = s[i] * s[j] * (flint.arb(float(Gm[i, j])) + cr * flint.arb(float(Gr[i, j])) + cd * flint.arb(float(Gd[i, j])))
    Af = np.array([[float(A[i, j].mid()) for j in range(N)] for i in range(N)])
    ev, V = np.linalg.eigh((Af + Af.T) / 2)
    Vm = flint.arb_mat(N, N, [float(v) for v in V.ravel()]); Vt = Vm.transpose()
    Y = Vt * A * Vm; Gg = Vt * Vm; lam = flint.arb(0); okg = True
    for i in range(N):
        num = Y[i, i]; den = Gg[i, i]
        for j in range(N):
            if j != i: num += abs(Y[i, j]); den -= abs(Gg[i, j])
        if not (den > 0): okg = False; break
        lam = lam.max(num / den)
    if not okg: return dict(certified=False, reason='Gershgorin denominator not positive')
    s2sum = sum((x * x for x in s), flint.arb(0))
    shift = (flint.arb(em) + cr * flint.arb(er) + cd * flint.arb(ed)) * s2sum
    lam_up = lam + shift; ub = float(lam_up.mid() + lam_up.rad())
    return dict(lambda_up=ub, lambda_float=float(ev[-1]), lam_matrix_up=float(lam.mid() + lam.rad()), shift=float(shift.mid() + shift.rad()), t=t,
                eps_main=em, eps_rim=er, eps_delta=ed, lam_main=float(np.linalg.eigvalsh(Sc(Gm))[-1]), lam_rim=float(np.linalg.eigvalsh(Sc(Gr))[-1]),
                lam_delta=float(np.linalg.eigvalsh(Sc(Gd))[-1]), lam_main_plus_rim=float(np.linalg.eigvalsh(Sc(Gm + Gr))[-1]), certified=bool(lam_up < 1))

def beta_round_down(kappa0, digits=6):
    """largest b = k/10^digits with b^2 <= (1 - kappa0)/2 (exact)"""
    v = (1 - kappa0) / 2; k = int(math.isqrt(int(v * 10 ** (2 * digits))))
    while Fr(k + 1, 10 ** digits) ** 2 <= v: k += 1
    while Fr(k, 10 ** digits) ** 2 > v: k -= 1
    return k / 10 ** digits, '%d/%d' % (k, 10 ** digits)

def main():
    import argparse
    ap = argparse.ArgumentParser(); ap.add_argument('cmd'); ap.add_argument('--data', required=True); ap.add_argument('--kappa0', required=True)
    ap.add_argument('--procs', type=int, default=8); ap.add_argument('--classes', default='000,100,110,111')
    ap.add_argument('--corr', default='corr_{cls}.npz'); ap.add_argument('--out', default='cert_result.json'); ap.add_argument('--corrupt', type=float, default=0.0)
    ap.add_argument('--lr', type=int, default=PRM['LR']); ap.add_argument('--lmax', type=int, default=PRM['LMAX'])
    ap.add_argument('--epsb', type=float, default=PRM['EPSB']); ap.add_argument('--epsc', type=float, default=PRM['EPSC']); ap.add_argument('--maxtets', type=int, default=0)
    ap.add_argument('--rholm', type=float, default=PRM['RHOLM']); ap.add_argument('--dip', type=float, default=PRM['DIP'])
    ap.add_argument('--lmaxc', type=int, default=PRM['LMAXC']); ap.add_argument('--mu', type=int, default=PRM['MU'])
    ap.add_argument('--diag', type=int, default=1); ap.add_argument('--pdtest', type=int, default=0); ap.add_argument('--cref', type=int, default=0)        # [L-prism generalisation]
    a = ap.parse_args(); PRM.update(LR=a.lr, LMAX=max(a.lmax, a.lr, a.lmaxc, 1), LMAXC=a.lmaxc, EPSB=a.epsb, EPSC=a.epsc, RHOLM=a.rholm, DIP=a.dip, MU=a.mu, PDTEST=bool(a.pdtest), CREF=a.cref)
    L1.DIAG[0] = a.diag
    if a.pdtest: require(a.cmd == 'build', '--pdtest only with cmd build')
    L1.PSI_MU[0] = a.mu
    kappa0 = Fr(a.kappa0)
    _pz = np.load(a.data, allow_pickle=True); _isf = 'domain' in _pz.files and str(_pz['domain']) == 'fichera'; del _pz      # [Fichera generalisation]
    modes = [None]
    if _isf:                                                       # [Fichera generalisation] classes Qe on F2 (mode Q) and Se on F6 (mode S3), in the order given
        modes = []
        for cs in a.classes.split(','):
            md = 'Q' if cs.startswith('Q') else 'S3'
            if md not in modes: modes.append(md)
        L1.FGROUP[0] = modes[0]
    D = Data(a.data)
    PRM['PDEG'] = max(min(b['p'], int(D.hdeg.max())) for b in D.balls); PRM['SDELTA'] = PRM['PDEG']; dD = 2 * a.mu + PRM['PDEG']   # [audit r3 ported]
    PRM['RULES'] = tuple(sorted(set([1, 2, 3, PRM['SDELTA'], (2 * dD + 2) // 2, (2 * dD) // 2, (dD + 3) // 2, (dD + 1) // 2])))   # [audit r3 ported]
    me = lambda f: hashlib.sha256(open(f, 'rb').read()).hexdigest()
    res = dict(script_sha256=me(__file__), modules_sha256={m.__name__: me(m.__file__) for m in (C, G, L1, L1.DOM)}, data=a.data, data_sha256=D.sha,
               kappa0=str(kappa0), cmd=a.cmd, corrupt=a.corrupt, params={k: str(v) for k, v in PRM.items()}, RPF=str(L1.RPF), psi_mu=L1.PSI_MU[0])
    try:
      res['classes'] = {}
      for imode, mode in enumerate(modes):                                     # [Fichera generalisation] one pass per mode (a single pass for the other domains)
        if imode > 0: L1.FGROUP[0] = mode; D = Data(a.data); _GV.pop('DC', None)
        bres, P, Wup = build2(D, kappa0, a.procs)
        if mode is None: res['build'] = bres
        else: res.setdefault('build', {})[mode] = bres
        if a.cmd == 'build':
            if imode == len(modes) - 1: raise Fail('build only (diagnostic run)')
            continue
        _GV['RU'] = Rules2(); res['rules'] = _GV['RU'].ok
        for cs in a.classes.split(','):
            if mode is not None and cs[0] != mode[0]: continue                 # [Fichera generalisation] classes of this mode
            s = D.parse_class(cs); fn = a.corr.format(cls=cs)                  # [L-prism generalisation] (s_1, s_2, s_3, e) for the L-prism
            if a.cmd == 'oracle' or (a.cmd == 'run' and not os.path.exists(fn)): run_oracle2(D, P, s, a.procs, fn)
            if a.cmd in ('run', 'certify'):
                fl, Gm, Gr, Gd = run_verify2(D, P, s, a.procs, fn, a.corrupt)
                fl['corrector_sha256'] = me(fn); res['classes'][cs] = fl
                CDx = ClassData(D, s); fl['n_merged_duplicate_functionals'] = CDx.n_merged; fl['usegam'] = bool(CDx.usegam)
                try: fl['lam_float_oracle'] = float(np.load(fn)['lam_float_oracle'])
                except Exception: pass
                np.savez_compressed(a.out.replace('.json', '_G%s.npz' % cs), Gm=Gm, Gr=Gr, Gd=Gd)
                json.dump(res, open(a.out, 'w'), indent=1)
        del P
      if a.cmd in ('run', 'certify'):
            ok = all(res['classes'][c]['certified'] for c in a.classes.split(','))
            if modes[0] is None: full = a.classes == D.classes                                     # [box generalisation] all class representatives of the domain
            else: cl = set(a.classes.split(',')); full = {'Q0', 'S1'} <= cl or {'Q1', 'S0'} <= cl   # [Fichera generalisation] kappa = max(kappa(Q_e), kappa(S_{1-e}))
            res['CERTIFIED'] = bool(ok and full and a.corrupt == 0.0 and not a.maxtets and not a.pdtest)
            if res['CERTIFIED']: res['beta_lower_rounded_down'], res['beta_lower_exact_fraction'] = beta_round_down(kappa0)
            log('RESULT: %s kappa(%s) <= %s' % ('CERTIFIED' if res['CERTIFIED'] else 'NOT CERTIFIED', D.domain, kappa0))
    except Fail as e:
        res['CERTIFIED'] = False; res['refused'] = str(e); log(str(e))
    res['wall_s'] = time.time() - L1.T0; res['peak_rss_gb'] = peak_gb()
    json.dump(res, open(a.out, 'w'), indent=1); log('wrote', a.out)

if __name__ == '__main__':
    main()
