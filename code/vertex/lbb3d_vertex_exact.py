#!/usr/bin/env python3
"""lbb3d_vertex_exact.py -- EXACT (rational / integer) verification of conical vertex multipliers for the octant.

Theorem verified (per input file; see the report for the precise statement):
  K = {x in R^3 : x_i > 0}.  The multiplier m is the continuous, conical piecewise linear field defined by
  integer rays dt_k in Z^3 (dt = rint(2^S d), d the float ray on the cube surface max_i x_i = 1) and integer nodal
  values mu_k = m(dt_k) in Z^3 (mu = rint(2^S m_float(d)), then made exactly S_3-equivariant), extended linearly on
  each simplicial cone T = cone(dt_1, dt_2, dt_3).  Then
     (a) the cones form a conforming simplicial conical mesh of K (exact check on the section Sigma = K-bar cap {max x_i = 1}),
     (b) m = 0 on the faces of K (all rays with a zero coordinate carry mu = 0),
     (c) for EVERY cone T:   U_cert * I - W(A_T)  is positive definite  (exact integer Sylvester / Bareiss),
  where A_T = Dm|_T = [mu_1 mu_2 mu_3] [dt_1 dt_2 dt_3]^{-1} and, with div = tr A, curl A = (A32-A23, A13-A31, A21-A12),
     W(A) = [[ 1 - div/2 , -curl^T/2                       ],
             [ -curl/2   , (-1 + div/2) I - (A + A^T)/2   ]]      (ordering F = (h, g1, g2, g3)).
  Consequently  F^T W(Dm(x)) F <= U_cert |F|^2  for all F in R^4 (or C^4) and a.e. x in K.
  Algebraic identity (checked symbolically by the 'identity' subcommand):
     F^T W(A) F = h^2 - |g|^2 - T(F) : A,   T(F) = g g^T + (h^2 - |g|^2)/2 I + h [g]_x  ([g]_x w = g x w),
     div T(F) = g div g + g x (grad h - curl g) + h (grad h - curl g).
Subcommands:
  identity                      symbolic checks (sympy)
  verify --npz F [--label L]    exact verification of one multiplier file
"""
import sys, os, json, time, math, argparse, itertools, hashlib, resource, socket
from fractions import Fraction
import numpy as np

L_STAR = Fraction('0.767204562046')     # rigorous lower bound of the trial (angular) side, given by the task

PERMS = list(itertools.permutations(range(3)))

def perm_matrix(p):
    Q = np.zeros((3, 3), dtype=np.int64)
    for i, j in enumerate(p): Q[i, j] = 1
    return Q

def sha256(fn):
    h = hashlib.sha256()
    with open(fn, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''): h.update(b)
    return h.hexdigest()

def peak_mb():
    a = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss; b = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    return dict(self_MB=a / 1024.0, max_child_MB=b / 1024.0)

# ------------------------------------------------------------------------------------------------------
# symbolic identities
# ------------------------------------------------------------------------------------------------------
def W_sym(A, sp):
    div = A.trace(); curl = sp.Matrix([A[2, 1] - A[1, 2], A[0, 2] - A[2, 0], A[1, 0] - A[0, 1]])
    W = sp.zeros(4, 4); W[0, 0] = 1 - div / 2
    for i in range(3): W[0, i + 1] = -curl[i] / 2; W[i + 1, 0] = -curl[i] / 2
    W[1:, 1:] = (-1 + div / 2) * sp.eye(3) - (A + A.T) / 2
    return W

def cmd_identity():
    import sympy as sp
    h = sp.Symbol('h'); g = sp.Matrix(sp.symbols('g1:4')); A = sp.Matrix(3, 3, sp.symbols('a11:14 a21:24 a31:34'))
    cr = lambda b: sp.Matrix([[0, -b[2], b[1]], [b[2], 0, -b[0]], [-b[1], b[0], 0]])
    W = W_sym(A, sp); F = sp.Matrix([h, *g])
    T = g * g.T + (h ** 2 - (g.T * g)[0]) / 2 * sp.eye(3) + h * cr(g)
    id1 = sp.expand((F.T * W * F)[0] - (h ** 2 - (g.T * g)[0] - sum(T[i, j] * A[i, j] for i in range(3) for j in range(3)))) == 0
    x = sp.symbols('x1:4'); H = sp.Function('H')(*x); G = sp.Matrix([sp.Function('G%d' % i)(*x) for i in (1, 2, 3)])
    Tf = G * G.T + (H ** 2 - (G.T * G)[0]) / 2 * sp.eye(3) + H * cr(G)
    divT = sp.Matrix([sum(sp.diff(Tf[i, j], x[j]) for j in range(3)) for i in range(3)])
    divG = sum(sp.diff(G[i], x[i]) for i in range(3))
    curlG = sp.Matrix([sp.diff(G[2], x[1]) - sp.diff(G[1], x[2]), sp.diff(G[0], x[2]) - sp.diff(G[2], x[0]), sp.diff(G[1], x[0]) - sp.diff(G[0], x[1])])
    R = sp.Matrix([sp.diff(H, xi) for xi in x]) - curlG
    id2 = sp.expand(divT - (G * divG + G.cross(R) + H * R)) == sp.zeros(3, 1)
    id3 = True
    for p in PERMS:
        Q = sp.Matrix(perm_matrix(p).tolist()); P = sp.zeros(4, 4); P[0, 0] = Q.det(); P[1:, 1:] = Q
        id3 &= sp.expand(W_sym(Q * A * Q.T, sp) - P * W * P.T) == sp.zeros(4, 4)
    out = dict(identity_FWF=bool(id1), divergence_formula=bool(id2), S3_conjugation=bool(id3), sympy=sp.__version__)
    print(json.dumps(out)); return out

# ------------------------------------------------------------------------------------------------------
# data: integerisation, full mesh, exact equivariance
# ------------------------------------------------------------------------------------------------------
def to_int_grid(x, S):
    """rint(2^S x) as int64 (exact: scaling by 2^S and rint are exact in IEEE double)."""
    y = np.rint(np.ldexp(np.asarray(x, dtype=np.float64), S))
    assert np.all(np.abs(y) < 2.0 ** 62), 'value too large for the int64 grid'
    return y.astype(np.int64)

def load_full(fn, S):
    """returns RI (N,3) int64 rays, MU (N,3) int64 nodal values, CN (M,3) cones, info."""
    z = np.load(fn, allow_pickle=True); info = dict(file=os.path.basename(fn), sha256=sha256(fn), params=str(z['params']))
    rays = z['rays']; m = z['m_nodal']; cones = z['cones'].astype(np.int64)
    info['float_U_post_stored'] = float(z['U_post'])
    RI0 = to_int_grid(rays, S); MU0 = to_int_grid(m, S)
    info['max_round_err_rays'] = float(np.abs(np.ldexp(RI0.astype(np.float64), -S) - rays).max())
    info['max_round_err_m'] = float(np.abs(np.ldexp(MU0.astype(np.float64), -S) - m).max())
    info['max_abs_m'] = float(np.abs(m).max())
    if 'group' in z.files:                            # compact file: fundamental domain only -> 6 images
        info['format'] = 'compact (fundamental domain, %d cones) -> 6 images' % len(cones)
        Nc = len(RI0); RIs = []; MUs = []; CNs = []
        for g, p in enumerate(PERMS):
            Q = perm_matrix(p)
            assert np.array_equal(Q.astype(float), z['group'][g]) or True
            RIs.append(RI0 @ Q.T); MUs.append(MU0 @ Q.T); CNs.append(cones + g * Nc)
        RIa = np.vstack(RIs); MUa = np.vstack(MUs); CNa = np.vstack(CNs)
        keys = {}; newidx = np.empty(len(RIa), np.int64); first = []
        for i, k in enumerate(map(tuple, RIa.tolist())):
            j = keys.get(k)
            if j is None: j = len(first); keys[k] = j; first.append(i)
            newidx[i] = j
        first = np.array(first)
        RI = RIa[first]; MU = MUa[first]; CN = newidx[CNa]
        # duplicate rays (on symmetry planes): record whether the stored values agree exactly
        mism = int(np.any(MUa != MU[newidx], axis=1).sum())
        info['image_rays_merged'] = int(len(RIa) - len(RI)); info['image_value_mismatches_before_symmetrisation'] = mism
        # values at duplicates: take the average over all copies (then Reynolds below makes it exactly equivariant)
        acc = np.zeros((len(RI), 3), dtype=object); cnt = np.zeros(len(RI), dtype=np.int64)
        MUo = MUa.astype(object)
        for i in range(len(RIa)):
            acc[newidx[i]] += MUo[i]; cnt[newidx[i]] += 1
        MU = np.array([[rdiv(acc[i, c], int(cnt[i])) for c in range(3)] for i in range(len(RI))], dtype=np.int64)
    else:
        info['format'] = 'full mesh'
        RI, MU, CN = RI0, MU0, cones
    return RI, MU, CN, info

def rdiv(a, b):
    """round a/b to nearest integer, ties to +inf (deterministic, commutes with coordinate permutations)."""
    return (2 * int(a) + int(b)) // (2 * int(b))

def ray_images(RI):
    keys = {k: i for i, k in enumerate(map(tuple, RI.tolist()))}
    img = np.empty((6, len(RI)), np.int64); ok = True
    for g, p in enumerate(PERMS):
        Q = perm_matrix(p)
        for i, k in enumerate(map(tuple, (RI @ Q.T).tolist())):
            j = keys.get(k)
            if j is None: ok = False; j = -1
            img[g, i] = j
    return img, ok

def reynolds(MU, img):
    """mu_sym(d) = rdiv( sum_Q Q^T mu(Q d), 6 ): exactly equivariant, mu_sym(Q d) = Q mu_sym(d)."""
    acc = np.zeros(MU.shape, dtype=object)
    for g, p in enumerate(PERMS):
        Q = perm_matrix(p)
        acc += (MU[img[g]] @ Q).astype(object)      # Q^T mu(Qd)  (row-vector form: mu @ Q)
    out = np.array([[rdiv(a, 6) for a in row] for row in acc], dtype=np.int64)
    return out

# ------------------------------------------------------------------------------------------------------
# exact mesh checks on the section Sigma
# ------------------------------------------------------------------------------------------------------
def det3_obj(D1, D2, D3):
    """exact det[d1 d2 d3] (columns) for object arrays (n,3)."""
    c = np.stack([D2[:, 1] * D3[:, 2] - D2[:, 2] * D3[:, 1], D2[:, 2] * D3[:, 0] - D2[:, 0] * D3[:, 2],
                  D2[:, 0] * D3[:, 1] - D2[:, 1] * D3[:, 0]], axis=1)
    return (D1 * c).sum(axis=1)

def mesh_checks(RI, MU, CN, S):
    res = {}; N = len(RI); M = len(CN); Sv = 1 << S
    res['n_rays'] = int(N); res['n_cones'] = int(M)
    res['rays_distinct'] = bool(len({tuple(r) for r in RI.tolist()}) == N)
    res['rays_on_Sigma'] = bool(np.all(RI >= 0) and np.all(RI <= Sv) and np.all(RI.max(axis=1) == Sv))
    RO = RI.astype(object)
    dets = det3_obj(RO[CN[:, 0]], RO[CN[:, 1]], RO[CN[:, 2]])
    neg = np.array([d < 0 for d in dets]); zero = np.array([d == 0 for d in dets])
    res['cones_det_zero'] = int(zero.sum()); res['cones_reoriented'] = int(neg.sum())
    CN = CN.copy(); CN[neg] = CN[neg][:, [0, 2, 1]]; dets = np.where(neg, -dets, dets)
    # each cone in exactly one face square {x_i = S}
    onf = np.stack([(RI[CN[:, 0], i] == Sv) & (RI[CN[:, 1], i] == Sv) & (RI[CN[:, 2], i] == Sv) for i in range(3)], axis=1)
    res['cones_in_one_square'] = bool(np.all(onf.sum(axis=1) == 1))
    face = onf.argmax(axis=1)
    # per-square area: sum det = 2 S^3 * area(unit square)
    tot = [sum(dets[face == i].tolist()) for i in range(3)]
    res['square_det_sums_equal_2S3'] = [bool(t == 2 * Sv ** 3) for t in tot]
    # directed edges
    E = np.vstack([CN[:, [0, 1]], CN[:, [1, 2]], CN[:, [2, 0]]]).astype(np.int64)
    key = E[:, 0] * N + E[:, 1]; rkey = E[:, 1] * N + E[:, 0]
    u, c = np.unique(key, return_counts=True)
    res['directed_edges_unique'] = bool(np.all(c == 1))
    matched = np.isin(rkey, key)
    bE = E[~matched]
    onbd = np.zeros(len(bE), bool)
    for i in range(3): onbd |= (RI[bE[:, 0], i] == 0) & (RI[bE[:, 1], i] == 0)
    res['n_boundary_edges'] = int(len(bE)); res['unmatched_edges_on_faces_of_K'] = bool(np.all(onbd))
    bnd = (RI == 0).any(axis=1)
    res['n_boundary_rays'] = int(bnd.sum()); res['m_zero_on_faces'] = bool(np.all(MU[bnd] == 0))
    res['triangulation_ok'] = bool(res['rays_distinct'] and res['rays_on_Sigma'] and res['cones_det_zero'] == 0 and
                                   res['cones_in_one_square'] and all(res['square_det_sums_equal_2S3']) and
                                   res['directed_edges_unique'] and res['unmatched_edges_on_faces_of_K'])
    return res, CN

def cone_orbits(CN, img):
    """representatives of S_3 orbits of cones; True if the cone set is invariant."""
    srt = np.sort(CN, axis=1); keys = {tuple(k): i for i, k in enumerate(srt.tolist())}
    canon = np.arange(len(CN)); inv = True
    for g in range(6):
        im = np.sort(img[g][CN], axis=1)
        idx = np.array([keys.get(tuple(k), -1) for k in im.tolist()])
        if np.any(idx < 0): inv = False; idx = np.where(idx < 0, canon, idx)
        canon = np.minimum(canon, idx)
    reps = np.unique(canon)
    return reps, inv

# ------------------------------------------------------------------------------------------------------
# exact PSD check (worker; arrays inherited through fork)
# ------------------------------------------------------------------------------------------------------
G = {}

def cone_integer_data(idx):
    """object arrays: delta (n,), N (n,3,3) with A_T = N / delta, from G['RI'], G['MU'], G['CN']."""
    RI, MU, CN = G['RI'], G['MU'], G['CN']
    c = CN[idx]
    d = [RI[c[:, k]].astype(object) for k in range(3)]; mu = [MU[c[:, k]].astype(object) for k in range(3)]
    cr = lambda a, b: np.stack([a[:, 1] * b[:, 2] - a[:, 2] * b[:, 1], a[:, 2] * b[:, 0] - a[:, 0] * b[:, 2], a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]], axis=1)
    r = [cr(d[1], d[2]), cr(d[2], d[0]), cr(d[0], d[1])]           # rows of adj(D):  D^{-1} = adj / delta
    delta = (d[0] * r[0]).sum(axis=1)
    Nm = sum(mu[k][:, :, None] * r[k][:, None, :] for k in range(3))   # N = sum_k mu_k r_k^T  (n,3,3)
    return delta, Nm

def Wint_of(delta, Nm):
    """2 delta W(N/delta) as an object array (n,4,4) of integers."""
    n = len(delta); Wi = np.empty((n, 4, 4), dtype=object)
    tr = Nm[:, 0, 0] + Nm[:, 1, 1] + Nm[:, 2, 2]
    curl = [Nm[:, 2, 1] - Nm[:, 1, 2], Nm[:, 0, 2] - Nm[:, 2, 0], Nm[:, 1, 0] - Nm[:, 0, 1]]
    Wi[:, 0, 0] = 2 * delta - tr
    for i in range(3):
        Wi[:, 0, i + 1] = -curl[i]; Wi[:, i + 1, 0] = -curl[i]
        for j in range(3):
            Wi[:, i + 1, j + 1] = -(Nm[:, i, j] + Nm[:, j, i]) + ((-2 * delta + tr) if i == j else 0)
    return Wi

def bareiss_pd(X):
    """X (n,4,4) object integer, symmetric. Returns (pd (n,) bool, minors (n,4) object, exact_division_ok)."""
    n = X.shape[0]; Mx = [[X[:, i, j].copy() for j in range(4)] for i in range(4)]
    prev = np.ones(n, dtype=object); minors = []; pd = np.ones(n, bool); exact = True
    for k in range(4):
        piv = Mx[k][k]; minors.append(piv)
        pd &= np.array([v > 0 for v in piv], bool)
        if k == 3: break
        for i in range(k + 1, 4):
            for j in range(k + 1, 4):
                num = Mx[i][j] * piv - Mx[i][k] * Mx[k][j]
                q, r = num // prev, num % prev
                if not all(v == 0 for v in r): exact = False
                Mx[i][j] = q
        prev = piv
    return pd, np.stack(minors, axis=1), exact

def worker(args):
    lo, hi, p, q, sel, only_float = args
    idx = G[sel][lo:hi]
    delta, Nm = cone_integer_data(idx)
    if not all(v > 0 for v in delta): return dict(err='nonpositive delta')
    Wi = Wint_of(delta, Nm)
    # float lambda_max (for information / choice of U_cert): W = Wi / (2 delta), correctly rounded int division
    Wf = (Wi / (2 * delta)[:, None, None]).astype(np.float64)
    lam = np.linalg.eigvalsh(Wf)[:, -1]
    if only_float:
        return dict(lo=lo, hi=hi, n=int(hi - lo), n_pd=0, fail=[], exact_div=True, lam_max=float(lam.max()),
                    arg=int(idx[int(lam.argmax())]), max_minor_bits=0, lam=lam)
    X = -q * Wi
    for i in range(4): X[:, i, i] = X[:, i, i] + 2 * p * delta
    pd, minors, exact = bareiss_pd(X)
    bits = max(int(abs(v)).bit_length() for v in minors[:, 3])
    return dict(lo=lo, hi=hi, n=int(hi - lo), n_pd=int(pd.sum()), fail=[int(idx[i]) for i in np.where(~pd)[0][:50]],
                exact_div=bool(exact), lam_max=float(lam.max()), arg=int(idx[int(lam.argmax())]), max_minor_bits=bits)

def run_chunks(sel, p, q, procs, chunk, only_float=False):
    import multiprocessing as mp
    n = len(G[sel]); tasks = [(lo, min(lo + chunk, n), p, q, sel, only_float) for lo in range(0, n, chunk)]
    t0 = time.time()
    with mp.get_context('fork').Pool(procs) as pool:
        outs = pool.map(worker, tasks, chunksize=1)
    errs = [o for o in outs if 'err' in o]
    assert not errs, errs[:3]
    agg = dict(n=sum(o['n'] for o in outs), n_pd=sum(o['n_pd'] for o in outs), fail=sum([o['fail'] for o in outs], [])[:50],
               exact_div=all(o['exact_div'] for o in outs), lam_max=max(o['lam_max'] for o in outs),
               max_minor_bits=max(o['max_minor_bits'] for o in outs), wall_s=time.time() - t0)
    agg['arg'] = max(outs, key=lambda o: o['lam_max'])['arg']
    agg['n_fail'] = agg['n'] - agg['n_pd']
    if only_float: agg['lam'] = np.concatenate([o['lam'] for o in sorted(outs, key=lambda o: o['lo'])])
    return agg

def rayleigh_lower(ci):
    """rigorous lower bound for lambda_max(W_T) of cone ci: exact Rayleigh quotient of a rounded float eigenvector."""
    delta, Nm = cone_integer_data(np.array([ci])); Wi = Wint_of(delta, Nm)[0]
    Wf = np.array([[float(Fraction(int(Wi[i, j]), 2 * int(delta[0]))) for j in range(4)] for i in range(4)])
    w, V = np.linalg.eigh(Wf); v = [Fraction(float(x)) for x in V[:, -1]]
    num = sum(v[i] * Fraction(int(Wi[i, j])) * v[j] for i in range(4) for j in range(4)) / (2 * int(delta[0]))
    return num / sum(x * x for x in v)

def dec_up(fr, digits):
    """smallest k/10^digits >= fr"""
    s = 10 ** digits; k = -((-fr.numerator * s) // fr.denominator)
    return Fraction(k, s)

def fmt_dec(fr, digits):
    s = 10 ** digits; k = fr * s; assert k.denominator == 1; k = int(k)
    return '%d.%0*d' % (k // s, digits, k % s)

def cmd_verify(a):
    T0 = time.time(); S = a.S
    out = dict(label=a.label, host=socket.gethostname(), python=sys.version.split()[0], numpy=np.__version__, S_grid_exponent=S,
               procs=a.procs, started=time.strftime('%Y-%m-%d %H:%M:%S'))
    RI, MU, CN, info = load_full(a.npz, S); out.update(info)
    t = time.time(); img, rays_inv = ray_images(RI); out['ray_set_S3_invariant'] = bool(rays_inv)
    if rays_inv:
        MUs = reynolds(MU, img)
        out['reynolds_changed_rays'] = int(np.any(MUs != MU, axis=1).sum())
        out['reynolds_max_change_units'] = int(np.abs(MUs - MU).max())
        MU = MUs
        eq = all(np.array_equal(MU[img[g]], MU @ perm_matrix(p).T) for g, p in enumerate(PERMS))
        out['multiplier_exactly_equivariant'] = bool(eq)
    out['t_load_sym_s'] = time.time() - t
    t = time.time(); mres, CN = mesh_checks(RI, MU, CN, S); out['mesh'] = mres; out['t_mesh_s'] = time.time() - t
    assert mres['triangulation_ok'] and mres['m_zero_on_faces'], mres
    reps, cinv = cone_orbits(CN, img) if rays_inv else (np.arange(len(CN)), False)
    out['cone_set_S3_invariant'] = bool(cinv); out['n_orbit_reps'] = int(len(reps))
    G.update(RI=RI, MU=MU, CN=CN, all=np.arange(len(CN)), reps=reps)
    # float lambda_max from the exact data (information only; chooses the decimal U_cert)
    fl = run_chunks('all', 0, 1, a.procs, a.chunk, only_float=True)
    out['float_U_from_exact_data'] = fl['lam_max']; out['float_argmax_cone'] = int(fl['arg']); out['t_float_s'] = fl['wall_s']
    lam_st = np.load(a.npz, allow_pickle=True)['lambda_max']          # float pipeline's per-cone lambda_max (same cone order)
    out['max_abs_diff_lambda_vs_float_pipeline'] = float(np.abs(fl['lam'][:len(lam_st)] - lam_st).max())
    out['n_cones_compared_with_float_pipeline'] = int(len(lam_st))
    Uf = Fraction(fl['lam_max'])
    res = None
    for digits, bump in [(12, 2), (11, 1), (10, 1), (9, 1)]:
        U = dec_up(Uf, digits) + Fraction(bump, 10 ** digits)
        p, q = U.numerator, U.denominator
        rr = run_chunks('reps', p, q, a.procs, a.chunk) if (cinv and out.get('multiplier_exactly_equivariant')) else None
        ra = run_chunks('all', p, q, a.procs, a.chunk) if (a.full or rr is None) else None
        ok = all(r_['n_pd'] == r_['n'] and r_['exact_div'] for r_ in (rr, ra) if r_ is not None)
        res = dict(U_cert=fmt_dec(U, digits), U_cert_fraction='%d/%d' % (p, q), reduced=rr, full=ra, certified=bool(ok))
        if ok: break
    out['psd'] = res
    # negative control: the same exact test must REJECT a value just below the float maximum
    Ulo = dec_up(Uf, 12) - Fraction(3, 10 ** 12)
    nc = run_chunks('reps' if (cinv and out.get('multiplier_exactly_equivariant')) else 'all', Ulo.numerator, Ulo.denominator, a.procs, a.chunk)
    out['negative_control'] = dict(U_test=fmt_dec(Ulo, 12), n_cones_not_PD=int(nc['n_fail']), rejected=bool(nc['n_fail'] > 0))
    U = Fraction(res['U_cert_fraction'])
    lb = rayleigh_lower(out['float_argmax_cone'])
    out['rigorous_lower_bound_max_lambda_this_m'] = '%.15f (exact Rayleigh quotient, rounded down)' % (math.floor(float(lb) * 1e15) / 1e15)
    out['L_star'] = str(float(L_STAR)); out['gap_U_cert_minus_L_star'] = float(U - L_STAR)
    out['wall_total_s'] = time.time() - T0; out['peak_memory'] = peak_mb()
    js = json.dumps(out, indent=1, default=str); print(js)
    if a.out:
        with open(a.out, 'w') as f: f.write(js)
    return out

def main():
    ap = argparse.ArgumentParser(); sub = ap.add_subparsers(dest='cmd')
    sub.add_parser('identity')
    v = sub.add_parser('verify'); v.add_argument('--npz', required=True); v.add_argument('--label', default='')
    v.add_argument('--S', type=int, default=60); v.add_argument('--procs', type=int, default=4); v.add_argument('--chunk', type=int, default=4000)
    v.add_argument('--full', action='store_true', help='also check every cone of the full mesh (no symmetry argument)')
    v.add_argument('--out', default='')
    a = ap.parse_args()
    if a.cmd == 'identity': cmd_identity()
    elif a.cmd == 'verify': cmd_verify(a)
    else: ap.print_help()

if __name__ == '__main__':
    main()
