"""lc_geom: exact mesh checks, exact multiplier matrices W_T, exact tet-box clipping (pieces) for the octant [0,1]^3.
   Integer coordinates: vertices = vert_int / 2**QV (QV = 23); boxes of the 1/NW grid (NW = 64) have integer corners i*2**(QV-6)."""
import itertools, math, time
from fractions import Fraction as Fr
import numpy as np

FACES = ((1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2))   # face opposite vertex k

def det3(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0]))
def sub(a, b): return (a[0] - b[0], a[1] - b[1], a[2] - b[2])
def tdet(p):  # 6 * signed volume
    return det3(sub(p[1], p[0]), sub(p[2], p[0]), sub(p[3], p[0]))

# ------------------------------------------------------------------ mesh checks (exact, Python ints)
def mesh_checks(Xi, tets, QV, hi_int=None):
    """returns dict of exact checks: positive orientation, volume sum = 1, face matching, boundary faces on the octant boundary,
       interior faces with the two tets on opposite sides (=> the tets tile the octant, see audit)"""
    one = 1 << QV; Xl = [tuple(int(v) for v in x) for x in Xi]
    H = tuple(hi_int) if hi_int is not None else (one, one, one)      # [box generalisation] octant corner (integers, scale 2^QV)
    res = {}
    res['vertices_in_closed_octant'] = all(0 <= x[i] <= H[i] for x in Xl for i in range(3))
    dets = [tdet([Xl[v] for v in t]) for t in tets]
    res['all_tets_nondegenerate'] = all(d != 0 for d in dets)
    res['volume_sum_equals_1'] = (sum(abs(d) for d in dets) == 6 * H[0] * H[1] * H[2])      # [box generalisation] = volume of the octant (1 for the cube)
    fmap = {}
    for ti, t in enumerate(tets):
        for k, f in enumerate(FACES):
            key = tuple(sorted(int(t[i]) for i in f)); fmap.setdefault(key, []).append((ti, int(t[k])))
    nb = 0; ok_mult = True; ok_bnd = True; ok_opp = True
    for key, lst in fmap.items():
        if len(lst) > 2: ok_mult = False
        elif len(lst) == 1:
            nb += 1; P = [Xl[v] for v in key]
            if not any(all(p[i] == c for p in P) for i in range(3) for c in (0, H[i])): ok_bnd = False      # [box generalisation]
        else:
            P = [Xl[v] for v in key]; s = [det3(sub(P[1], P[0]), sub(P[2], P[0]), sub(Xl[o], P[0])) for _, o in lst]
            if not (s[0] * s[1] < 0): ok_opp = False
    res.update(faces_shared_by_at_most_two=ok_mult, boundary_faces_on_octant_boundary=ok_bnd, interior_faces_opposite_sides=ok_opp, n_boundary_faces=nb, n_faces=len(fmap))
    res['tiling'] = all(res[k] for k in ('vertices_in_closed_octant', 'all_tets_nondegenerate', 'volume_sum_equals_1', 'faces_shared_by_at_most_two',
                                          'boundary_faces_on_octant_boundary', 'interior_faces_opposite_sides'))
    return res, dets

def multiplier_checks(Xi, mi, QV, tets, hi_int=None):
    """m = 0 at vertices on the faces x_i = 1 (=> m = 0 on the boundary of the cube after reflection; P1 on boundary triangles);
       m_i = 0 at vertices on x_i = 0 (=> the reflected extension m(Sx) = S m(x) is continuous, hence Lipschitz);
       permutation equivariance m(Px) = P m(x) (informational; not used by the proof)"""
    one = 1 << QV; res = {}
    H = np.array(hi_int if hi_int is not None else (one, one, one), dtype=np.int64)   # [box generalisation] outer faces x_i = hi_i
    on1 = (Xi == H[None, :]).any(1); res['m_zero_on_faces_x=1'] = bool((mi[on1] == 0).all())
    ok = True
    for i in range(3):
        on0 = Xi[:, i] == 0
        if not (mi[on0, i] == 0).all(): ok = False
    res['m_normal_component_zero_on_symmetry_planes'] = ok
    idx = {tuple(x): k for k, x in enumerate(Xi.tolist())}; ok = True
    for perm in itertools.permutations(range(3)):
        if any(H[perm[a]] != H[a] for a in range(3)): continue          # [box generalisation] only permutations preserving the octant (informational check)
        for k, x in enumerate(Xi.tolist()):
            j = idx.get(tuple(x[p] for p in perm))
            if j is None or any(mi[j][a] != mi[k][perm[a]] for a in range(3)): ok = False; break
        if not ok: break
    res['m_permutation_equivariant (informational)'] = ok
    return res

# ------------------------------------------------------------------ exact W_T and dyadic upper bounds W_up (units 2**-QW)
QW = 50
def W_exact(Xi, mi, tets, QV, QM):
    """W_T as (numerators (nt,4,4) Python ints, common denominator per tet), W = num/den exactly; and W_up integer (units 2^-QW) with W_up >= W"""
    nt = len(tets); out_up = np.zeros((nt, 4, 4), dtype=object); Wf = np.zeros((nt, 4, 4))
    for t in range(nt):
        v = [tuple(int(c) for c in Xi[j]) for j in tets[t]]; m = [tuple(int(c) for c in mi[j]) for j in tets[t]]
        E = [sub(v[k], v[0]) for k in (1, 2, 3)]; dM = [sub(m[k], m[0]) for k in (1, 2, 3)]
        det = det3(*E)
        # adj(E): E^{-1} = adj / det ; adj[i][j] = cofactor C[j][i]
        C = [[None] * 3 for _ in range(3)]
        for i in range(3):
            for j in range(3):
                r = [k for k in range(3) if k != i]; c = [k for k in range(3) if k != j]
                C[i][j] = (-1) ** (i + j) * (E[r[0]][c[0]] * E[r[1]][c[1]] - E[r[0]][c[1]] * E[r[1]][c[0]])
        adj = [[C[j][i] for j in range(3)] for i in range(3)]
        # Dm = dM^T E^{-T} * 2^(QV-QM):  N[i][j] = sum_k dM[k][i] * adj[j][k]   (E^{-T}[k][j] = adj[j][k]/det)
        N = [[sum(dM[k][i] * adj[j][k] for k in range(3)) for j in range(3)] for i in range(3)]
        # Dm = N / Q0, Q0 = det * 2^(QM-QV)
        sh = QM - QV; Q0 = det << sh
        tr = N[0][0] + N[1][1] + N[2][2]
        cu = (N[2][1] - N[1][2], N[0][2] - N[2][0], N[1][0] - N[0][1])
        Q = 2 * Q0
        Wn = [[0] * 4 for _ in range(4)]
        Wn[0][0] = Q - tr
        for a in range(3):
            Wn[0][a + 1] = Wn[a + 1][0] = -cu[a]
            for b in range(3):
                Wn[a + 1][b + 1] = (-(Q) + tr if a == b else 0) - (N[a][b] + N[b][a])
        # W = Wn / Q  (check: W00 = 1 - tr/(2 Q0), offdiag -curl/2 / Q0, block (-1 + tr/(2Q0)) I - (N+N^T)/(2 Q0))
        for a in range(4):
            for b in range(4):
                num = Wn[a][b] << QW; q = Q
                if q < 0: num, q = -num, -q
                rn = (2 * num + q) // (2 * q)            # nearest integer to W * 2^QW, error <= 1/2
                out_up[t, a, b] = rn + (2 if a == b else 0)   # + 2 I: dominates the rounding error (Gershgorin)
                Wf[t, a, b] = Wn[a][b] / Q
    return out_up, Wf

# ------------------------------------------------------------------ exact clipping of a tetrahedron by axis half-spaces
def _lerp(p, q, ax, c):
    t = Fr(c - p[ax], q[ax] - p[ax]); return tuple(p[i] + t * (q[i] - p[i]) if i != ax else Fr(c) for i in range(3))

def clip_half(tets, ax, c, keep_le):
    """tets: list of 4-tuples of points (Fraction/int coords); returns tets covering (union) intersect {x_ax <= c} (keep_le) or {x_ax >= c}.
       standard decomposition: the kept part of each tetrahedron is a tetrahedron, a pyramid (2 tets) or a prism (3 tets)."""
    out = []
    for T in tets:
        d = [(p[ax] - c) if keep_le else (c - p[ax]) for p in T]    # inside: d < 0
        I = [T[k] for k in range(4) if d[k] < 0]; O = [T[k] for k in range(4) if d[k] > 0]; Z = [T[k] for k in range(4) if d[k] == 0]
        if not O: out.append(T); continue
        if not I: continue
        if len(I) == 1:
            out.append((I[0],) + tuple(_lerp(I[0], o, ax, c) for o in O) + tuple(Z))
        elif len(I) == 2 and len(O) == 1:
            z = Z[0]; q0 = _lerp(I[0], O[0], ax, c); q1 = _lerp(I[1], O[0], ax, c)
            out += [(z, I[0], I[1], q1), (z, I[0], q1, q0)]
        elif len(I) == 2 and len(O) == 2:
            p00 = _lerp(I[0], O[0], ax, c); p01 = _lerp(I[0], O[1], ax, c); p10 = _lerp(I[1], O[0], ax, c); p11 = _lerp(I[1], O[1], ax, c)
            out += [(I[0], p00, p01, p11), (I[0], p00, p10, p11), (I[0], I[1], p10, p11)]
        elif len(I) == 3:
            q = [_lerp(I[k], O[0], ax, c) for k in range(3)]
            out += [(I[0], I[1], I[2], q[2]), (I[0], I[1], q[1], q[2]), (I[0], q[0], q[1], q[2])]
        else: raise RuntimeError('clip case')
    return [T if tdet(T) > 0 else (T[1], T[0], T[2], T[3]) for T in out if tdet(T) != 0]   # positively oriented

def clip_box(T, lo, hi):
    L = [T]
    for ax in range(3):
        L = clip_half(L, ax, hi[ax], True)
        if not L: return L
        L = clip_half(L, ax, lo[ax], False)
        if not L: return L
    return L

def inside_tet_planes(Tv):
    """integer half-space description of a positively oriented tet: list of (n, n.p0) with n.x <= b inside... returns function testing points"""
    pl = []
    for k, f in enumerate(FACES):
        a, b, c = (Tv[i] for i in f); n = (lambda u, v: (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]))(sub(b, a), sub(c, a))
        s = sum(n[i] * (Tv[k][i] - a[i]) for i in range(3))
        if s < 0: n = tuple(-x for x in n)
        pl.append((n, sum(n[i] * a[i] for i in range(3))))          # inside: n.x >= n.a
    return pl

def tet_pieces(args):
    """for one tetrahedron: box pieces (boxes contained in T), clipped tet pieces (non-Z boxes), volume of T in Z boxes,
       and the volume check sum = |T| (exact).  Returns dict."""
    t, Tv, QV, NW, zlo, inZ = args
    sh = QV - int(math.log2(NW)); Tv = [tuple(int(c) for c in v) for v in Tv]
    vol6 = tdet(Tv)
    if vol6 < 0: Tv = [Tv[1], Tv[0], Tv[2], Tv[3]]; vol6 = -vol6
    out = dict(t=t, boxes=[], tets=[], zvol6=Fr(0), vol6=vol6, boxvol6={})
    if inZ:
        out['zvol6'] = Fr(vol6); out['check'] = True; out['allz'] = True; return out
    lo = [min(v[i] for v in Tv) >> sh for i in range(3)]; hi = [-((-max(v[i] for v in Tv)) >> sh) for i in range(3)]
    pl = inside_tet_planes(Tv); acc = Fr(0); bs = 1 << sh
    for i in range(lo[0], max(hi[0], lo[0] + 1)):
        for j in range(lo[1], max(hi[1], lo[1] + 1)):
            for k in range(lo[2], max(hi[2], lo[2] + 1)):
                if i >= NW or j >= NW or k >= NW: continue
                blo = (i << sh, j << sh, k << sh); bhi = ((i + 1) << sh, (j + 1) << sh, (k + 1) << sh)
                zb = sum(1 for x in (i, j, k) if x >= zlo) >= 2
                if not zb:
                    full = all(all(sum(n[a] * c[a] for a in range(3)) >= b for n, b in pl) for c in itertools.product(*zip(blo, bhi)))
                    if full:
                        out['boxes'].append((i, j, k)); acc += 6 * bs ** 3; out['boxvol6'][(i, j, k)] = Fr(6 * bs ** 3); continue
                P = clip_box(Tv, blo, bhi)
                if not P: continue
                v6 = sum(Fr(abs(tdet(p))) for p in P)
                acc += v6; out['boxvol6'][(i, j, k)] = v6
                if zb: out['zvol6'] += v6
                else: out['tets'].append(((i, j, k), P))
    out['check'] = (acc == vol6); out['allz'] = False
    return out

# ------------------------------------------------------------------ plane-sweep slicing (output-sensitive), exact rationals
try:
    import flint as _fl
    def QQ(a, b=1): return _fl.fmpq(a, b)
except ImportError:
    def QQ(a, b=1): return Fr(a, b)

def _lerpq(p, q, ax, c):
    t = (c - p[ax]) / (q[ax] - p[ax]); return tuple(p[i] + t * (q[i] - p[i]) if i != ax else c for i in range(3))

def split_plane(tets, ax, c):
    """exact split of a list of tets by the plane x_ax = c: returns (below, above) lists (zero-volume pieces dropped)"""
    lo_out = []; hi_out = []
    for T in tets:
        d = [p[ax] - c for p in T]
        if all(x <= 0 for x in d): lo_out.append(T); continue
        if all(x >= 0 for x in d): hi_out.append(T); continue
        for keep_le, out in ((True, lo_out), (False, hi_out)):
            dd = d if keep_le else [-x for x in d]
            I = [T[k] for k in range(4) if dd[k] < 0]; O = [T[k] for k in range(4) if dd[k] > 0]; Z = [T[k] for k in range(4) if dd[k] == 0]
            if len(I) == 1:
                out.append((I[0],) + tuple(_lerpq(I[0], o, ax, c) for o in O) + tuple(Z))
            elif len(I) == 2 and len(O) == 1:
                z = Z[0]; q0 = _lerpq(I[0], O[0], ax, c); q1 = _lerpq(I[1], O[0], ax, c)
                out += [(z, I[0], I[1], q1), (z, I[0], q1, q0)]
            elif len(I) == 2 and len(O) == 2:
                p00 = _lerpq(I[0], O[0], ax, c); p01 = _lerpq(I[0], O[1], ax, c); p10 = _lerpq(I[1], O[0], ax, c); p11 = _lerpq(I[1], O[1], ax, c)
                out += [(I[0], p00, p01, p11), (I[0], p00, p10, p11), (I[0], I[1], p10, p11)]
            elif len(I) == 3:
                q = [_lerpq(I[k], O[0], ax, c) for k in range(3)]
                out += [(I[0], I[1], I[2], q[2]), (I[0], I[1], q[1], q[2]), (I[0], q[0], q[1], q[2])]
            else: raise RuntimeError('split case')
    return lo_out, hi_out

def sweep(tets, ax, bs, n):
    """slab index -> tets of the slab [i bs, (i+1) bs] along axis ax"""
    lo = min(p[ax] for T in tets for p in T); hi = max(p[ax] for T in tets for p in T)
    i0 = int(math.floor(lo / bs)) if not isinstance(lo, int) else lo // bs
    i0 = min(max(i0, 0), n - 1)
    out = {}; rest = tets; i = i0
    while rest:
        c = (i + 1) * bs
        if i == n - 1 or all(p[ax] <= c for T in rest for p in T):
            out[i] = rest; break
        below, rest = split_plane(rest, ax, QQ(c))
        if below: out[i] = below
        i += 1
    return out

def tet_pieces_sweep(args):
    t, Tv, QV, NW, zlo, inZ = args
    sh = QV - int(math.log2(NW)); bs = 1 << sh
    Tv = [tuple(int(c) for c in v) for v in Tv]; vol6 = tdet(Tv)
    if vol6 < 0: Tv = [Tv[1], Tv[0], Tv[2], Tv[3]]; vol6 = -vol6
    out = dict(t=t, boxes=[], tets=[], zvol6=Fr(0), vol6=vol6, boxvol6={}, allz=bool(inZ))
    if inZ:
        out['zvol6'] = Fr(vol6); out['check'] = True; return out
    pl = inside_tet_planes(Tv); acc = Fr(0); T0 = [tuple(QQ(c) for c in v) for v in Tv]
    def tofr(x): return Fr(int(x.p), int(x.q)) if hasattr(x, 'p') else Fr(x)
    for i, Li in sweep([T0], 0, bs, NW).items():
        for j, Lj in sweep(Li, 1, bs, NW).items():
            for k, Lk in sweep(Lj, 2, bs, NW).items():
                v6 = sum(Fr(abs(int(tdet(p) * 1)) if False else 0) for p in ()) 
                v6 = sum((tofr(abs(tdet(p))) for p in Lk), Fr(0))
                if v6 == 0: continue
                acc += v6; out['boxvol6'][(i, j, k)] = v6
                zb = sum(1 for x in (i, j, k) if x >= zlo) >= 2
                if zb: out['zvol6'] += v6; continue
                blo = (i << sh, j << sh, k << sh); bhi = ((i + 1) << sh, (j + 1) << sh, (k + 1) << sh)
                full = all(all(sum(n[a] * c[a] for a in range(3)) >= b for n, b in pl) for c in itertools.product(*zip(blo, bhi)))
                if full:
                    if v6 != 6 * bs ** 3: out['check'] = False; return out
                    out['boxes'].append((i, j, k)); continue
                P = [tuple(tuple(tofr(c) for c in v) for v in p) for p in Lk]
                P = [p if tdet(p) > 0 else (p[1], p[0], p[2], p[3]) for p in P]
                out['tets'].append(((i, j, k), P))
    out['check'] = (acc == vol6)
    return out

# ------------------------------------------------------------------ [L-prism generalisation] checks for a fundamental region given by lc_dom
def _piece_int(piece, one):
    """scale a convex piece (Fractions) to the integer vertex lattice: a.x_int (=|<=) b * 2^QV; b * 2^QV must be an integer"""
    eqs, ineqs = piece; out = []
    for L in (eqs, ineqs):
        M = []
        for a, b in L:
            bi = b * one; assert bi.denominator == 1; M.append((tuple(int(v) for v in a), int(bi)))
        out.append(M)
    return out
def _in_int(pi, x):
    eqs, ineqs = pi
    return all(a[0] * x[0] + a[1] * x[1] + a[2] * x[2] == b for a, b in eqs) and all(a[0] * x[0] + a[1] * x[1] + a[2] * x[2] <= b for a, b in ineqs)

def vertex_pieces(Xi, QV, dom):
    """per vertex: frozenset of indices of the boundary pieces (closed convex polygons) of the fundamental region containing it (exact)"""
    one = 1 << QV; PI = [_piece_int(pc, one) for _, pc in dom.bpieces]
    return [frozenset(k for k, pi in enumerate(PI) if _in_int(pi, x)) for x in Xi.tolist()]

def mesh_checks_dom(Xi, tets, QV, dom):
    """exact tiling checks of the closed fundamental region F (union of convex cells, possibly non-convex):
       every vertex in closed F; all tets nondegenerate; sum of volumes = |F|; every face shared by at most two tets; every boundary face
       contained in one closed boundary piece of F (convex polygon in a boundary plane); the two tets at an interior face on opposite sides.
       => the covering number is locally constant off the boundary faces, which lie in dF; it is 0 outside closure(F) (connected exterior),
          hence a constant d on the connected open set F, and the volume identity gives d = 1."""
    one = 1 << QV; Xl = [tuple(int(v) for v in x) for x in Xi]
    CI = [_piece_int(c, one) for c in dom.cells]; PI = [_piece_int(pc, one) for _, pc in dom.bpieces]
    res = {}
    res['vertices_in_closed_region'] = all(any(_in_int(ci, x) for ci in CI) for x in Xl)
    dets = [tdet([Xl[v] for v in t]) for t in tets]
    res['all_tets_nondegenerate'] = all(dd != 0 for dd in dets)
    vol6 = dom.volume * 6 * one ** 3; assert vol6.denominator == 1
    res['volume_sum_equals_region_volume'] = (sum(abs(dd) for dd in dets) == int(vol6))
    fmap = {}
    for ti, t in enumerate(tets):
        for k, f in enumerate(FACES):
            key = tuple(sorted(int(t[i]) for i in f)); fmap.setdefault(key, []).append((ti, int(t[k])))
    nb = 0; ok_mult = True; ok_bnd = True; ok_opp = True; nbk = {}
    for key, lst in fmap.items():
        if len(lst) > 2: ok_mult = False
        elif len(lst) == 1:
            nb += 1; P = [Xl[v] for v in key]
            hit = [k for k, pi in enumerate(PI) if all(_in_int(pi, p) for p in P)]
            if not hit: ok_bnd = False
            else: kind = dom.bpieces[hit[0]][0]; nbk[kind] = nbk.get(kind, 0) + 1
        else:
            P = [Xl[v] for v in key]; sg = [det3(sub(P[1], P[0]), sub(P[2], P[0]), sub(Xl[o], P[0])) for _, o in lst]
            if not (sg[0] * sg[1] < 0): ok_opp = False
    res.update(faces_shared_by_at_most_two=ok_mult, boundary_faces_in_boundary_pieces=ok_bnd, interior_faces_opposite_sides=ok_opp,
               n_boundary_faces=nb, n_faces=len(fmap), boundary_faces_by_kind=nbk)
    res['tiling'] = all(res[k] for k in ('vertices_in_closed_region', 'all_tets_nondegenerate', 'volume_sum_equals_region_volume',
                                          'faces_shared_by_at_most_two', 'boundary_faces_in_boundary_pieces', 'interior_faces_opposite_sides'))
    return res, dets

def multiplier_checks_dom(Xi, mi, QV, dom):
    """exact: m = 0 at every vertex on the true boundary (outer faces, notch faces x = 0 / y = 0, top face; P1 => m = 0 on dOmega after extension);
       m_3 = 0 at vertices on the mirror z = 0 and m_1 = m_2 at vertices on the mirror x = y (=> the extension m(gx) = g m(x) is continuous,
       hence Lipschitz on closure(Omega))"""
    vp = vertex_pieces(Xi, QV, dom); kinds = [k for k, _ in dom.bpieces]; res = {}
    on = lambda v, kd: any(kinds[k] == kd for k in vp[v])
    res['m_zero_on_true_boundary'] = all((mi[v] == 0).all() for v in range(len(Xi)) if on(v, 'true'))
    res['m3_zero_on_mirror_z'] = all(mi[v, 2] == 0 for v in range(len(Xi)) if on(v, 'mirror_z'))
    res['m1_eq_m2_on_mirror_diag'] = all(mi[v, 0] == mi[v, 1] for v in range(len(Xi)) if on(v, 'mirror_diag'))
    res['n_vertices_true_boundary'] = sum(1 for v in range(len(Xi)) if on(v, 'true'))
    res['n_vertices_mirror_z'] = sum(1 for v in range(len(Xi)) if on(v, 'mirror_z')); res['n_vertices_mirror_diag'] = sum(1 for v in range(len(Xi)) if on(v, 'mirror_diag'))
    # aliases used by the driver's require()
    res['m_zero_on_faces_x=1'] = res['m_zero_on_true_boundary']
    res['m_normal_component_zero_on_symmetry_planes'] = res['m3_zero_on_mirror_z'] and res['m1_eq_m2_on_mirror_diag']
    for kd, g in getattr(dom, 'mirror_elems', {}).items():                       # [Fichera generalisation] mirror of the transposition g: m = g m on the plane
        p = g[0]; okg = all(all(mi[v, i] == g[1][i] * mi[v, p[i]] for i in range(3)) for v in range(len(Xi)) if on(v, kd))
        res['m_eq_gm_on_' + kd] = okg; res['n_vertices_' + kd] = sum(1 for v in range(len(Xi)) if on(v, kd))
        res['m_normal_component_zero_on_symmetry_planes'] = res['m_normal_component_zero_on_symmetry_planes'] and okg
    return res
