"""lc_cert.py -- computer-assisted proof of kappa(cube) <= kappa0 (Theorem 'reliability' of lbb3d_cube.tex).
   Stages: build (exact data checks, pieces, C'' and M with exact proofs), oracle (float correctors), verify (enclosed Gram, Arb final test)."""
import sys, os, time, json, math, itertools, pickle, hashlib, resource
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import numpy as np
import lc_core as C
import lc_geom as G
IA = C.IA; U = C.U

KAPPA_LOWER_ENCLOSED = Fr(767204561906, 10 ** 12)      # exact lower bound kappa(cube) >= 0.767204561906 (supplied, enclosed): nothing at or below may be certified
# [box generalisation] supplied rigorous lower bounds per domain; the domain is read from the data file (key 'domain', default 'cube')
KAPPA_LOWER_BY_DOMAIN = {'cube': Fr(767204561906, 10 ** 12), 'box': Fr(856899468588, 10 ** 12),
                         'lprism': Fr(913334979008, 10 ** 12),          # [L-prism generalisation] supplied rigorous lower bound kappa(L-prism) >= 0.913334979008
                         'fichera': Fr(802453899040, 10 ** 12)}         # [Fichera generalisation] rigorous lower bound kappa(Om_F) >= 0.802453899040 (Table 1, degree 20)
CLASSES_BY_DOMAIN = {'cube': '000,100,110,111', 'box': '000,100,010,110,011,111'}   # [box generalisation] class representatives modulo the octant-preserving permutations
import lc_dom as DOM                                    # [L-prism generalisation] exact domain / group descriptions
DIAG = [1]                                              # [L-prism generalisation] 1: use the diagonal mirror x <-> y (4 classes on a quarter), 0: z-mirror only (2 classes on the half)
FGROUP = ['Q']                                          # [Fichera generalisation] 'Q': H = {I, x<->y} on F2 = {x <= y};  'S3': G = S3 on F6 = {x <= y <= z}
SIGN_GROUP = [((0, 1, 2), S) for S in itertools.product((1, -1), repeat=3)]     # [L-prism generalisation] reflections of the cube/box, in the order of the original copy loop
QW = G.QW                                              # C'' and W_up in units 2^-50
QM_ = 40                                               # M in units 2^-40
NW = 64; NC = 32; ZLO = 56                             # pieces on the 1/64 grid, Q1 correctors on the 1/32 grid, Z zone: two coordinates >= 56/64
PSI_MU = [1]                                           # representer weight psi^mu, psi = 1 - |x-a|^2/R'^2 (set by the driver)
RPF = Fr(63, 64)                                       # representer radius R' = RPF * R_k < R_k = dist(a_k, boundary)
P1ZONE = Fr(3, 4)                                      # P1 corrector dofs at conical-mesh vertices with >= 2 coordinates >= P1ZONE
CLASSES = ((0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1))

def log(*a):
    print('[%8.1fs] ' % (time.time() - T0) + ' '.join(str(x) for x in a), flush=True)
T0 = time.time()
def peak_gb(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6 + resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1e6

class Fail(Exception): pass
def require(c, msg):
    if not c: raise Fail('CHECK FAILED: ' + msg)

# ======================================================================================== data
class Data:
    def __init__(self, fn):
        d = np.load(fn, allow_pickle=True); self.fn = fn
        self.sha = hashlib.sha256(open(fn, 'rb').read()).hexdigest()
        self.Xi = d['vert_int'].astype(np.int64); self.QV = int(d['vert_q']); self.tets = d['tets'].astype(np.int64)
        # [box generalisation] octant [0,hi_1]x[0,hi_2]x[0,hi_3] of the box prod(-hi_i, hi_i); default: cube octant [0,1]^3
        self.domain = str(d['domain']) if 'domain' in d.files else 'cube'
        require(self.domain in KAPPA_LOWER_BY_DOMAIN, 'known domain')
        self.dom = DOM.DOMAINS[self.domain](FGROUP[0] if self.domain == 'fichera' else DIAG[0]) if self.domain in DOM.DOMAINS else None      # [L-prism generalisation] [Fichera generalisation] mode
        if self.dom is None:
            self.hi = tuple(Fr(int(x), int(d['octant_hi_den'])) for x in d['octant_hi_num']) if 'octant_hi_num' in d.files else (Fr(1), Fr(1), Fr(1))
            require(self.domain != 'cube' or self.hi == (1, 1, 1), 'cube octant')
            require(all((h * (1 << self.QV)).denominator == 1 for h in self.hi), 'octant corner on the vertex lattice')
            self.hi_int = tuple(int(h * (1 << self.QV)) for h in self.hi)
            self.group = SIGN_GROUP; self.classes = CLASSES_BY_DOMAIN[self.domain]
        else:
            self.hi = None; self.hi_int = None
            self.group = self.dom.group; self.classes = ','.join(self.dom.classes)
        self.nG = len(self.group)                                                                   # [L-prism generalisation] |G| (8 for cube/box)
        self.mi = d['m_int'].astype(np.int64); self.QM = int(d['m_q'])
        cd = int(d['ball_centre_den']); Rd = int(d['ball_R_den']); rd = int(d['ball_r_den']); bd = int(d['ball_beta_den'])
        self.balls = []
        for k in range(len(d['ball_R_num'])):
            a = tuple(Fr(int(x), cd) for x in d['ball_centre_num'][k]); R = Fr(int(d['ball_R_num'][k]), Rd); r = Fr(int(d['ball_r_num'][k]), rd)
            self.balls.append(dict(a=a, R=R, r=r, beta=Fr(int(d['ball_beta_num'][k]), bd), p=int(d['ball_p'][k]), q=int(d['ball_q'][k]), Rp=RPF * R))
        self.psi_mu = int(d['psi_mu']); self.hmono = d['harm_monomials'].astype(np.int64)
        self.hcoef = np.rint(d['harm_coef_int']).astype(np.int64); require(np.abs(d['harm_coef_int'] - self.hcoef).max() == 0, 'harmonic coefficients integral')
        self.hnu = [Fr(int(a), int(b)) for a, b in zip(d['harm_nu_num'], d['harm_nu_den'])]
        self.hdeg = d['harm_degree'].astype(np.int64); self.hpar = d['harm_parity'].astype(np.int64)
        if self.dom is not None and self.domain == 'lprism':                                        # [audit r2 F2 analogue] tie the label to the declared geometry  [Fichera generalisation: lprism only]
            require('domain_boxes_num' in d.files and 'symmetry_red' in d.files and 'symmetry_perm' in d.files, 'lprism data declare region and symmetries')
            bx = sorted(tuple(tuple(Fr(int(v), int(d['domain_boxes_den'])) for v in corner) for corner in box) for box in d['domain_boxes_num'])
            h_ = Fr(1, 2); exp = sorted([((-1, -1, 0), (0, 0, h_)), ((0, -1, 0), (1, 0, h_)), ((-1, 0, 0), (0, 1, h_))])
            require(bx == [tuple(tuple(Fr(v) for v in c) for c in b) for b in exp], 'declared region = L x [0,1/2] (three boxes)')
            require(list(map(bool, d['symmetry_red'])) == [False, False, True] and list(map(int, d['symmetry_perm'])) == [1, 0, 2], 'declared symmetries: z-mirror, x <-> y')
        if self.dom is not None and self.domain == 'fichera':                                       # [Fichera generalisation] declared geometry, S3 invariance, reduction
            require('domain_boxes_num' in d.files and 'symmetry_group' in d.files, 'fichera data declare region and symmetry group')
            bx = sorted(tuple(tuple(Fr(int(v), int(d['domain_boxes_den'])) for v in corner) for corner in box) for box in d['domain_boxes_num'])
            exp = sorted(tuple(tuple(Fr(v) for v in c) for c in (tuple(-1 if sg < 0 else 0 for sg in sgn), tuple(0 if sg < 0 else 1 for sg in sgn)))
                         for sgn in itertools.product((-1, 1), repeat=3) if not all(sg > 0 for sg in sgn))
            require(bx == exp, 'declared region = the seven octant boxes of (-1,1)^3 minus [0,1]^3')
            require(str(d['symmetry_group']) == 'S3', 'declared symmetry group S3 (coordinate permutations)')
            self._reduce_fichera()
        if self.dom is not None and self.dom.diag: self._reduce_diag()                              # [L-prism generalisation]
        # all images (distinct centres) of every ball under the group
        self.copies = []
        for k, b in enumerate(self.balls):
            seen = set()
            for g in self.group:
                cen = DOM.g_apply(g, b['a'])
                if cen in seen: continue
                seen.add(cen); self.copies.append(dict(k=k, S=g[1], g=g, c=cen))

    def chi(self, s, g):
        """[L-prism generalisation] class character; cube/box: chi_s(S) = prod_{S_i = -1} (-1)^{s_i}"""
        if self.dom is not None: return self.dom.chi(s, g)
        return math.prod((-1) ** s[i] for i in range(3) if g[1][i] < 0)
    def parse_class(self, cs):
        return self.dom.parse_class(cs) if self.dom is not None else tuple(int(x) for x in cs)

    def _reduce_diag(self):
        """[L-prism generalisation] the data describe L x [0,1/2] (z-mirror only) with a configuration invariant under Q: x <-> y.
           Checks exactly that mesh, multiplier and balls are Q-invariant (m(Qx) = Q m(x), balls in Q-orbits with equal data),
           then keeps the tetrahedra in {y >= x} and one ball per Q-orbit (the one with a_y >= a_x)."""
        X = self.Xi; idx = {tuple(x): k for k, x in enumerate(X.tolist())}
        Qv = np.array([idx.get((x[1], x[0], x[2]), -1) for x in X.tolist()], dtype=np.int64)
        require(bool((Qv >= 0).all()), 'diag reduction: vertex set Q-invariant')
        ts = {tuple(sorted(t)) for t in self.tets.tolist()}
        require(all(tuple(sorted(Qv[t].tolist())) in ts for t in self.tets.tolist()), 'diag reduction: tetrahedra Q-invariant')
        require(bool(np.array_equal(self.mi[Qv][:, [1, 0, 2]], self.mi)), 'diag reduction: m(Qx) = Q m(x) at every vertex')
        dxy = (X[:, 1] - X[:, 0])[self.tets]
        require(not bool(((dxy > 0).any(1) & (dxy < 0).any(1)).any()), 'diag reduction: no tetrahedron crosses x = y')
        keep = (dxy >= 0).all(1)
        T = self.tets[keep]; used = np.unique(T); newid = -np.ones(len(X), dtype=np.int64); newid[used] = np.arange(len(used))
        self.diag_info = dict(tets_half=int(len(self.tets)), tets_quarter=int(keep.sum()), verts_half=int(len(X)), verts_quarter=int(len(used)))
        self.tets = newid[T]; self.Xi = X[used]; self.mi = self.mi[used]
        key = lambda b: (b['R'], b['r'], b['beta'], b['p'], b['q'])
        byc = {b['a']: b for b in self.balls}; require(len(byc) == len(self.balls), 'distinct ball centres')
        for b in self.balls:
            qa = (b['a'][1], b['a'][0], b['a'][2]); require(qa in byc and key(byc[qa]) == key(b), 'diag reduction: balls in Q-orbits with equal R, r, beta, p, q')
        self.balls_half = len(self.balls)
        self.balls = [b for b in self.balls if b['a'][1] >= b['a'][0]]
        self.diag_info.update(balls_half=self.balls_half, balls_quarter=len(self.balls))

    def _reduce_fichera(self):
        """[Fichera generalisation] the data describe the WHOLE domain Om_F.  Checks exactly that the vertex set, the tetrahedra, the multiplier
           (m(gx) = g m(x)) and the balls (S3-orbits with equal R, r, beta, p, q) are invariant under all six coordinate permutations, and that no
           tetrahedron crosses a wall of the fundamental region of the mode; then keeps the tetrahedra in the closed fundamental region (F2 = {x <= y}
           or F6 = {x <= y <= z}) and one ball per orbit of the mode's group (the one in the closed fundamental region)."""
        X = self.Xi; idx = {tuple(x): k for k, x in enumerate(X.tolist())}; ts = {tuple(sorted(t)) for t in self.tets.tolist()}
        S3 = [(p, (1, 1, 1)) for p in itertools.permutations(range(3))]
        for g in S3:
            p = g[0]; Gv = np.array([idx.get(DOM.g_apply(g, x), -1) for x in X.tolist()], dtype=np.int64)
            require(bool((Gv >= 0).all()), 'fichera: vertex set invariant under %s' % (p,))
            require(all(tuple(sorted(Gv[t].tolist())) in ts for t in self.tets.tolist()), 'fichera: tetrahedra invariant under %s' % (p,))
            require(bool(np.array_equal(self.mi[Gv], self.mi[:, list(p)])), 'fichera: m(gx) = g m(x) at every vertex for %s' % (p,))
        for i, j in ((0, 1), (1, 2), (0, 2)):
            dd = (X[:, i] - X[:, j])[self.tets]
            require(not bool(((dd > 0).any(1) & (dd < 0).any(1)).any()), 'fichera: no tetrahedron crosses x_%d = x_%d' % (i + 1, j + 1))
        keep = self.dom.in_closed_F_int(X)[self.tets].all(1)
        T = self.tets[keep]; used = np.unique(T); newid = -np.ones(len(X), dtype=np.int64); newid[used] = np.arange(len(used))
        self.diag_info = dict(mode=self.dom.mode, tets_full=int(len(self.tets)), tets_F=int(keep.sum()), verts_full=int(len(X)), verts_F=int(len(used)))
        require(int(keep.sum()) * (6 if self.dom.mode == 'S3' else 2) == len(self.tets), 'fichera: |tets in F| = |tets| / |G| (consistent with the invariance)')
        self.tets = newid[T]; self.Xi = X[used]; self.mi = self.mi[used]
        key = lambda b: (b['R'], b['r'], b['beta'], b['p'], b['q'])
        byc = {b['a']: b for b in self.balls}; require(len(byc) == len(self.balls), 'distinct ball centres')
        for b in self.balls:
            for g in S3:
                ga = DOM.g_apply(g, b['a']); require(ga in byc and key(byc[ga]) == key(b), 'fichera: balls in S3-orbits with equal R, r, beta, p, q')
        allc = set(byc)
        if self.dom.mode == 'S3': self.balls = [b for b in self.balls if b['a'][0] <= b['a'][1] <= b['a'][2]]
        else: self.balls = [b for b in self.balls if b['a'][0] <= b['a'][1]]
        orbits = set(DOM.g_apply(g, b['a']) for b in self.balls for g in self.dom.group)
        require(orbits == allc, 'fichera: the orbits of the kept balls under the mode group are exactly all balls of the data')
        self.diag_info.update(balls_full=len(allc), balls_F=len(self.balls))

def sph_mom(e):
    """(1/4pi) int_{S^2} x^a y^b z^c, exact"""
    if any(x % 2 for x in e): return Fr(0)
    a, b, c = (x // 2 for x in e)
    def df(n): return math.prod(range(n, 0, -2)) if n > 0 else 1
    return Fr(df(2 * a - 1) * df(2 * b - 1) * df(2 * c - 1), df(2 * (a + b + c) + 1))

def harmonic_checks(D):
    """exact: each P_j homogeneous of its degree, harmonic, parity as stated, orthogonal on S^2 within its degree, (1/4pi)int P_j^2 = nu_j, 2d+1 per degree"""
    mono = [tuple(int(x) for x in m) for m in D.hmono]; res = {}
    ok_h = ok_lap = ok_par = True
    for j in range(len(D.hdeg)):
        terms = {mono[i]: int(D.hcoef[j, i]) for i in range(len(mono)) if D.hcoef[j, i] != 0}
        if any(sum(m) != D.hdeg[j] for m in terms): ok_h = False
        if any(any(m[i] % 2 != D.hpar[j, i] for i in range(3)) for m in terms): ok_par = False
        lap = {}
        for m, cf in terms.items():
            for i in range(3):
                if m[i] >= 2:
                    m2 = tuple(m[t] - (2 if t == i else 0) for t in range(3)); lap[m2] = lap.get(m2, 0) + cf * m[i] * (m[i] - 1)
        if any(v != 0 for v in lap.values()): ok_lap = False
    ok_orth = True
    for i in range(len(D.hdeg)):
        for j in range(len(D.hdeg)):
            if D.hdeg[i] != D.hdeg[j]: continue
            v = sum(Fr(int(D.hcoef[i, a]) * int(D.hcoef[j, b])) * sph_mom(tuple(x + y for x, y in zip(mono[a], mono[b])))
                    for a in range(len(mono)) if D.hcoef[i, a] for b in range(len(mono)) if D.hcoef[j, b])
            if (i == j and v != D.hnu[i]) or (i != j and v != 0): ok_orth = False
    cnt = all(int((D.hdeg == d).sum()) == 2 * d + 1 for d in range(int(D.hdeg.max()) + 1))
    res.update(homogeneous=ok_h, harmonic=ok_lap, parity=ok_par, sphere_orthogonal_with_nu=ok_orth, dim_2d_plus_1=cnt, pmax=int(D.hdeg.max()))
    res['all'] = ok_h and ok_lap and ok_par and ok_orth and cnt
    return res

def dist2_point_box(c, lo, hi):
    return sum((max(lo[i] - c[i], c[i] - hi[i], 0)) ** 2 for i in range(3))

def ball_checks(D):
    """exact: R_k = dist(a_k, boundary of the cube) (a_k in the closed octant), r_k <= R_k, R' < R_k; no representer ball B(S a_k, R') meets the zone Z"""
    res = dict(R_is_dist=True, r_le_R=True, Rp_lt_R=True, Z_free_of_representers=True, beta_pos=True)
    zl = Fr(ZLO, NW)
    Zb = [tuple((Fr(0), Fr(1)) if i == j else (zl, Fr(1)) for i in range(3)) for j in range(3)]
    for b in D.balls:
        if b['R'] != 1 - max(b['a']) or min(b['a']) < 0: res['R_is_dist'] = False
        if not (0 < b['r'] <= b['R']): res['r_le_R'] = False
        if not (0 < b['Rp'] < b['R']): res['Rp_lt_R'] = False
        if not b['beta'] > 0: res['beta_pos'] = False
    for cp in D.copies:
        Rp = D.balls[cp['k']]['Rp']
        for zb in Zb:
            if dist2_point_box(cp['c'], [z[0] for z in zb], [z[1] for z in zb]) < Rp * Rp: res['Z_free_of_representers'] = False
    res['all'] = all(res.values())
    return res

# ======================================================================================== build: pieces
def _inZ(Xi, t, one):
    P = Xi[t]; thr = (ZLO * one) // NW
    return any(((P[:, a] >= thr) & (P[:, b] >= thr)).all() for a, b in ((0, 1), (0, 2), (1, 2)))

_GB = {}
def _piece_job(ti):
    D = _GB['D']; one = 1 << D.QV
    return G.tet_pieces_sweep((ti, D.Xi[D.tets[ti]], D.QV, NW, ZLO, _inZ(D.Xi, D.tets[ti], one)))

def frac_ia(fr_list, scale_pow):
    """Fractions -> IA, divided by 2^scale_pow (exact scaling)"""
    f = np.array([float(x) for x in fr_list]); return IA(np.ldexp(f, -scale_pow), np.ldexp(np.abs(f) * U, -scale_pow) + C.ETA)

def build_pieces(D, procs):
    import multiprocessing as mp
    _GB['D'] = D; nt = len(D.tets); t0 = time.time()
    with mp.get_context('fork').Pool(procs) as pool:
        R = pool.map(_piece_job, range(nt), chunksize=32)
    log('clipping done: %d tets, %.0f s' % (nt, time.time() - t0))
    require(all(r['check'] for r in R), 'per tetrahedron: sum of exact piece volumes = |T|')
    boxacc = {}
    for r in R:
        for b, v in r['boxvol6'].items(): boxacc[b] = boxacc.get(b, Fr(0)) + v
    sh = D.QV - int(math.log2(NW)); bv6 = Fr(6 * (1 << sh) ** 3)
    zbox = lambda b: sum(1 for x in b if x >= ZLO) >= 2
    nonZ_boxes = [b for b in itertools.product(range(NW), repeat=3) if not zbox(b)]
    # every non-Z box must be exactly covered: sum over tets of |T cap b| = |b|   (Z boxes: their tets entirely in Z are not clipped)
    require(all(boxacc.get(b, 0) == bv6 for b in nonZ_boxes), 'per non-Z box: sum of exact piece volumes = |box|')
    # Z part: total volume of all Z parts + all non-Z boxes = 1
    ztot = sum((r['zvol6'] for r in R), Fr(0)); one3 = Fr(6 * (1 << D.QV) ** 3)
    require(ztot + bv6 * len(nonZ_boxes) == one3, 'volume of Z parts + non-Z boxes = 1')
    # arrays
    bx_t = []; bx_b = []; fr_t = []; fr_b = []; fr_v = []; z_t = []; z_v6 = []
    for r in R:
        for b in r['boxes']: bx_t.append(r['t']); bx_b.append(b)
        for b, P in r['tets']:
            for p in P: fr_t.append(r['t']); fr_b.append(b); fr_v.append([c for v in p for c in v])
        if r['zvol6'] > 0: z_t.append(r['t']); z_v6.append(r['zvol6'])
    PC = dict(bx_t=np.array(bx_t, dtype=np.int64), bx_b=np.array(bx_b, dtype=np.int64).reshape(-1, 3),
              fr_t=np.array(fr_t, dtype=np.int64), fr_b=np.array(fr_b, dtype=np.int64).reshape(-1, 3),
              z_t=np.array(z_t, dtype=np.int64))
    flat = [x for row in fr_v for x in row]; V = frac_ia(flat, D.QV)
    PC['fr_vm'] = V.m.reshape(-1, 4, 3); PC['fr_vr'] = V.r.reshape(-1, 4, 3)
    zv = frac_ia([v / 6 for v in z_v6], 3 * D.QV); PC['z_volm'] = zv.m; PC['z_volr'] = zv.r
    log('pieces: %d box pieces, %d fragment tets, %d Z parts (%d tets entirely in Z); checks passed' % (len(bx_t), len(fr_t), len(z_t), sum(1 for r in R if r['allz'])))
    return PC

# ======================================================================================== Phi_low, rho_up, C'', M
def rem_const(b):
    """c_k = 2 theta^(2p+5)/(2p+7) >= sup_{d>p} int phi_k h_d^2 / ||h_d||^2_{B(a,R)} (Lemma ball(b)), exact rational"""
    th = b['r'] / b['R']; p = b['p']; return 2 * th ** (2 * p + 5) / (2 * p + 7)

def vertices_ia(D, PC):
    """vertex enclosures of all pieces: list of (kind, IA (n, nv, 3))"""
    lo = PC['bx_b'].astype(np.float64) / NW; h = 1.0 / NW
    cor = np.array(list(itertools.product((0, 1), repeat=3)), dtype=np.float64)
    Vb = IA(lo[:, None, :] + h * cor[None, :, :])
    Vf = IA(PC['fr_vm'], PC['fr_vr'])
    Xt = np.ldexp(D.Xi.astype(np.float64), -D.QV); Vz = IA(Xt[D.tets[PC['z_t']]])     # exact (dyadic, < 2^53)
    return [('box', Vb), ('frag', Vf), ('z', Vz)]

def _plane_gap(V, c):
    """lower bound of dist(c, conv(V)) for tetrahedra (nv = 4) from the four face planes (interval arithmetic); 0 if undecided"""
    n = V.m.shape[0]; out = np.zeros(n); cc = IA(np.broadcast_to(np.array(c, dtype=np.float64), (n, 3)))
    def col(A, k): return IA(A.m[:, k], A.r[:, k])
    def cross(a, b):
        return [col(a, 1) * col(b, 2) - col(a, 2) * col(b, 1), col(a, 2) * col(b, 0) - col(a, 0) * col(b, 2), col(a, 0) * col(b, 1) - col(a, 1) * col(b, 0)]
    Vv = [IA(V.m[:, k], V.r[:, k]) for k in range(4)]
    for f, o in (((1, 2, 3), 0), ((0, 2, 3), 1), ((0, 1, 3), 2), ((0, 1, 2), 3)):
        a, b, cv = (Vv[i] for i in f)
        nrm = cross(b - a, cv - a)
        def dot(u, w): return u[0] * col(w, 0) + u[1] * col(w, 1) + u[2] * col(w, 2)
        so = dot(nrm, Vv[o] - a)                       # opposite vertex: inside side
        sp = dot(nrm, cc - a)
        sgn = np.where(so.m - so.r > 0, -1.0, np.where(so.m + so.r < 0, 1.0, 0.0))     # outward orientation (0: undecided -> skip)
        num_low = np.where(sgn > 0, sp.m - sp.r, np.where(sgn < 0, -(sp.m + sp.r), -np.inf))
        n2 = nrm[0].sq() + nrm[1].sq() + nrm[2].sq(); nlen_up = np.sqrt(C.rup(n2.m + n2.r)) * (1 + 4 * U)
        g = np.where((num_low > 0) & (nlen_up > 0), num_low / nlen_up * (1 - 8 * U), 0.0)
        out = np.maximum(out, g)
    return out

def d2_bounds(V, c):
    """upper bound of max_v |v-c|^2 over the vertices and lower bound of dist^2(c, piece):
       max of the bounding-box bound and (for tetrahedra) the face-plane bound"""
    dm = np.abs(V.m - np.array(c)[None, None, :]) + V.r
    d2max = C.rup((dm * dm).sum(2)).max(1)
    lo = (V.m - V.r).min(1); hi = (V.m + V.r).max(1); cc = np.array(c)[None, :]
    gap = np.maximum(np.maximum(lo - cc, cc - hi), 0.0) * (1 - 8 * U)
    d2low = (gap * gap).sum(1) * (1 - 16 * U)
    if V.m.shape[1] == 4:
        pg = _plane_gap(V, c); d2low = np.maximum(d2low, pg * pg * (1 - 16 * U))
    return d2max, d2low

def phi_rho(D, V, kind):
    n = V.m.shape[0]; Phi = np.zeros(n); rho = np.zeros(n); nin = np.zeros(n, dtype=np.int64)
    for cp in D.copies:
        b = D.balls[cp['k']]; c = [float(x) for x in cp['c']]
        d2max, d2low = d2_bounds(V, c)
        r2 = float(b['r'] ** 2); inv_r2 = float(1 / b['r'] ** 2) * (1 + 2 * U)
        if kind != 'z':
            cont = d2max <= r2 * (1 - 4 * U)
            ph = np.maximum(1.0 - d2max * inv_r2 * (1 + 4 * U), 0.0) - 4 * U
            ph = np.maximum(ph, 0.0)
            Phi += np.where(cont, float(b['beta']) * ph * (1 - 4 * U), 0.0); nin += cont
        R2 = float(b['R'] ** 2)
        meets = ~(d2low >= R2 * (1 + 4 * U))
        rho += np.where(meets, float(b['beta'] * rem_const(b)) * (1 + 4 * U), 0.0)
    Phi = Phi * (1 - 64 * U * len(D.copies)) ; rho = rho * (1 + 64 * U * len(D.copies)) + 1e-300
    return Phi, rho

def mats_build(D, PC, kappa0, Wup, procs):
    """sigma per piece, C''_int = k0 I - W_up + sigma e0e0^T (units 2^-50), exact PD check, M (units 2^-40) with exact proof M >= C''^-1"""
    k0i = (kappa0.numerator << QW) // kappa0.denominator          # floor(kappa0 * 2^50): C'' uses a dyadic kappa0' <= kappa0
    out = {}; allkeys = []
    for kind, V in vertices_ia(D, PC):
        Phi, rho = phi_rho(D, V, kind)
        sig = Phi - rho; sig_i = np.floor(np.ldexp(sig, QW)).astype(np.int64) - 1       # sigma'' <= Phi_low - rho_up
        tt = PC[{'box': 'bx_t', 'frag': 'fr_t', 'z': 'z_t'}[kind]]
        out[kind] = dict(sig=sig_i, Phi=Phi, rho=rho); allkeys.append(np.stack([tt, sig_i], 1))
    keys = np.concatenate(allkeys); uk, inv = np.unique(keys, axis=0, return_inverse=True)
    log('distinct (tet, sigma) weights: %d of %d pieces' % (len(uk), len(keys)))
    Ci = np.empty((len(uk), 4, 4), dtype=object)
    for a in range(4):
        for b in range(4):
            Ci[:, a, b] = [(-int(w) + (k0i if a == b else 0)) for w in Wup[uk[:, 0], a, b]]
    Ci[:, 0, 0] = Ci[:, 0, 0] + np.array([int(s) for s in uk[:, 1]], dtype=object)
    # exact PD of C'' (leading principal minors, Bareiss), parallel
    import multiprocessing as mp
    chunks = np.array_split(np.arange(len(uk)), procs * 4)
    with mp.get_context('fork').Pool(procs) as pool:
        pd = np.concatenate(pool.map(C.pd_bareiss, [Ci[ch] for ch in chunks]))
    Cf = np.array([[[float(Ci[i, a, b]) for b in range(4)] for a in range(4)] for i in range(len(uk))]) if False else np.ldexp(Ci.astype(np.float64), -QW)
    lam = np.linalg.eigvalsh(Cf)[:, 0]
    res = dict(n_weights=int(len(uk)), all_pd=bool(pd.all()), min_eig_float=float(lam.min()), kappa0_dyadic_num=str(k0i))
    if not pd.all():
        return res, None, None
    # M = (1 + 2^-30) * inv(C''), rounded to 2^-40; exact proof: M > 0 and M C'' M - M > 0  (=> M - C''^-1 >= 0)
    X = np.linalg.inv(Cf); X = (X + X.transpose(0, 2, 1)) / 2
    Mi = np.zeros((len(uk), 4, 4), dtype=np.int64); todo = np.arange(len(uk)); fac = 2.0 ** -30
    for it in range(4):
        Mi[todo] = np.rint(np.ldexp(X[todo] * (1 + fac), QM_)).astype(np.int64)
        Mo = Mi[todo].astype(object)
        H = np.matmul(np.matmul(Mo, Ci[todo]), Mo) - Mo * (1 << (QW + QM_))
        ch = np.array_split(np.arange(len(todo)), procs * 4)
        with mp.get_context('fork').Pool(procs) as pool:
            okM = np.concatenate(pool.map(C.pd_bareiss, [Mo[c] for c in ch])); okH = np.concatenate(pool.map(C.pd_bareiss, [H[c] for c in ch]))
        bad = ~(okM & okH); log('M check pass %d: %d of %d failed (factor %.1e)' % (it, int(bad.sum()), len(todo), fac))
        todo = todo[bad]; fac *= 2.0 ** 10
        if len(todo) == 0: break
    require(len(todo) == 0, 'M >= C\'\'^-1 proven for every weight')
    Mf = np.ldexp(Mi.astype(np.float64), -QM_)
    res.update(M_proof='exact for all', max_M00=float(Mf[:, 0, 0].max()), max_normM=float(np.abs(np.linalg.eigvalsh(Mf)).max()))
    n0 = 0
    for kind in ('box', 'frag', 'z'):
        n = len(out[kind]['sig']); out[kind]['widx'] = inv.ravel()[n0:n0 + n]; n0 += n
    return res, Mf, out

# ======================================================================================== class data: functionals, scales, copies
class ClassData:
    """[L-prism generalisation] group-generic class data.  For ball k (representative, centre a) and harmonic Y_j (deg <= p_k) the class-projected
       representer is  Pi D_kj = sum over the copies c = g^{-1} a of psi(|x - c|) P_{c,j}(x - c) e0  with
       P_{c,j}(z) = (1/|G|) sum_{g : g^{-1} a = c} chi(g) det(g) Y_j(g z)   (exact rational coefficients; for the sign group this is the
       original omega * P_j).  Functionals with Pi D = 0 are dropped (they vanish on the class); a functional equal up to sign to an earlier one of the
       same ball is merged into it with weight count + 1 (exact identity l_j(F)^2 + l_j'(F)^2 = 2 l_j(F)^2 on the class).
       Weight of functional a: mult_k * count_a * beta_k, mult_k = number of distinct copies (orbit size)."""
    def __init__(self, D, s):
        self.s = s; G = D.group; nG = len(G)
        mono = [tuple(int(x) for x in m) for m in D.hmono]; self.mono = mono; midx = {m: i for i, m in enumerate(mono)}
        self.funcs = []; self.cnt = []; vecs = []; self.fodd = []          # [Fichera generalisation] fodd: odd rescaling factor per functional
        for k, b in enumerate(D.balls):
            cps = [ci for ci, cp in enumerate(D.copies) if cp['k'] == k]; kept = []
            for j in range(len(D.hdeg)):
                if D.hdeg[j] > b['p']: continue
                Yj = {mono[i]: int(D.hcoef[j, i]) for i in range(len(mono)) if D.hcoef[j, i] != 0}
                vec = {}
                for ci in cps:
                    c = D.copies[ci]['c']; acc = {}
                    for g in G:
                        if DOM.g_apply(DOM.g_inv(g), b['a']) != c: continue
                        f = Fr(D.chi(s, g) * DOM.g_det(g), nG)
                        for m, v in DOM.poly_compose(Yj, g).items():
                            require(m in midx, 'monomial set closed under the group'); acc[m] = acc.get(m, 0) + f * v
                    acc = {m: v for m, v in acc.items() if v != 0}
                    if acc: vec[ci] = acc
                if not vec: continue
                # [Fichera generalisation] exact rescaling: multiply the projected representer by the odd part f of the lcm of its coefficient
                # denominators (f = 3 for |G| = 6, f = 1 for the cube, box and L-prism), so that all coefficients are dyadic (exact in binary64);
                # the functional becomes f * l_a, and its weight is divided by f^2 below (beta_a l_a^2 = (beta_a / f^2) (f l_a)^2)
                den = 1
                for ci_ in vec:
                    for v_ in vec[ci_].values(): den = den * v_.denominator // math.gcd(den, v_.denominator)
                fo = den
                while fo % 2 == 0: fo //= 2
                if fo != 1: vec = {ci_: {m: v_ * fo for m, v_ in vv_.items()} for ci_, vv_ in vec.items()}
                dup = None
                for t, vv in kept:
                    for sg in (1, -1):
                        if vv.keys() == vec.keys() and all(vv[ci].keys() == vec[ci].keys() and all(vv[ci][m] == sg * vec[ci][m] for m in vec[ci]) for ci in vec): dup = t
                if dup is not None: self.cnt[dup] += 1; continue
                kept.append((len(self.funcs), vec)); self.funcs.append((k, j)); self.cnt.append(1); vecs.append(vec); self.fodd.append(fo)   # [Fichera generalisation]
        self.N = len(self.funcs)
        self.usegam = all(D.chi(s, g) == DOM.g_det(g) for g in G)          # gamma e0 only where the constants belong to the class (cube: 111)
        self.n_merged = int(sum(c - 1 for c in self.cnt))
        # s_a^2 = mult cnt beta R^3 J_d R^{2d} / (4 pi nu_j R'^{4d+6} I_d^2)  as  rational q_a / (4 pi)
        self.s2q = []
        for a_, (k, j) in enumerate(self.funcs):
            b = D.balls[k]; d = int(D.hdeg[j]); th = b['r'] / b['R']
            Jd = 2 * th ** (2 * d + 3) / ((2 * d + 3) * (2 * d + 5)); mu = PSI_MU[0]
            Id = sum((Fr(math.comb(mu, kk) * (-1) ** kk, 2 * d + 3 + 2 * kk) for kk in range(mu + 1)), Fr(0))      # int_0^1 (1-t^2)^mu t^(2d+2) dt
            mult = sum(1 for cp in D.copies if cp['k'] == k) * self.cnt[a_]
            self.s2q.append(mult * b['beta'] * b['R'] ** 3 * Jd * b['R'] ** (2 * d) / (D.hnu[j] * b['Rp'] ** (4 * d + 6) * Id * Id) / (self.fodd[a_] ** 2))   # [Fichera generalisation] / f^2 (= 1 for the other domains)
        self.s2_up = np.array([float(q) / (4 * math.pi) for q in self.s2q]) * (1 + 1e-12)
        # per copy: functional columns and coefficient matrix (monomials -> P_{c,a}); exact in binary64 (integers / |G|)
        self.cop_cols = {}; act = set()
        for v in vecs: act |= set(v.keys())
        self.cop_active = np.array(sorted(act), dtype=np.int64)
        for ci in self.cop_active:
            cols = np.array([a_ for a_, v in enumerate(vecs) if ci in v], dtype=np.int64)
            Cm = np.zeros((len(mono), len(cols)))
            for t, a_ in enumerate(cols):
                for m, v in vecs[a_][ci].items():
                    Cm[midx[m], t] = float(v); require(Fr(Cm[midx[m], t]) == v, 'representer coefficient exact in binary64')
            self.cop_cols[ci] = (cols, Cm, float(D.balls[D.copies[ci]['k']]['Rp'] ** 2), D.copies[ci]['c'])

def monomials_ia(z, mono):
    """z: IA (n,3) -> IA (n, nm) of z^alpha for alpha in mono"""
    pw = [[IA(np.ones(z.m.shape[0]))] for _ in range(3)]
    pmax = int(mono.max())
    for i in range(3):
        zi = z[:, i] if False else IA(z.m[:, i], z.r[:, i])
        for k in range(1, pmax + 1): pw[i].append(pw[i][-1] * zi)
    cols_m = []; cols_r = []
    for al in mono:
        t = pw[0][al[0]] * pw[1][al[1]] * pw[2][al[2]]; cols_m.append(t.m); cols_r.append(t.r)
    return IA(np.stack(cols_m, 1), np.stack(cols_r, 1))

def eval_D(D, CD, x, act):
    """class-projected computational representers at points x (IA (n,3)); act: (n, ncopies) bool -- copy contributes its polynomial
       psi(x-c) * P_j(x-c) (inside or polynomial branch).  Returns IA (n, N)."""
    n = x.m.shape[0]; Dm = np.zeros((n, CD.N)); Dr = np.zeros((n, CD.N))
    for ci in CD.cop_active:
        sel = np.where(act[:, ci])[0]
        if len(sel) == 0: continue
        cols, Cm, Rp2, cen = CD.cop_cols[ci]
        z = IA(x.m[sel], x.r[sel]) - np.array([float(v) for v in cen])[None, :]
        r2 = z[:, 0].sq() if False else (IA(z.m[:, 0], z.r[:, 0]).sq() + IA(z.m[:, 1], z.r[:, 1]).sq() + IA(z.m[:, 2], z.r[:, 2]).sq())
        psi = 1.0 - r2 * IA(np.array(1.0 / Rp2), np.array(abs(1.0 / Rp2) * 2 * U))
        psi0 = psi
        for _ in range(PSI_MU[0] - 1): psi = psi * psi0
        mon = monomials_ia(z, D.hmono)
        P = C.ia_matmul_exact(mon, Cm)
        V = P * IA(psi.m[:, None], psi.r[:, None])
        Dm[np.ix_(sel, cols)] += V.m; Dr[np.ix_(sel, cols)] += V.r
    nact = act.sum(1).max() if act.size else 0
    Dr = C.rup(Dr + 4 * U * np.abs(Dm) * max(int(nact), 1))
    return IA(Dm, Dr)

# ---------------------------------------------------------------- quadrature rules (enclosed)
class Rules:
    def __init__(self):
        self.gm = {}
        for s in (2, 3, 5):
            R = C.gm_rule(s); require(C.gm_check(R, 2 * s + 1), 'GM rule s=%d exact to degree %d' % (s, 2 * s + 1))
            lam = C.ia_from_fracs([[float(0)] * 4]) if False else None
            L = np.array([[float(l) for l in lam] for _, lam in R]); Lr = np.abs(L) * U
            W = np.array([float(w) for w, _ in R]); Wr = np.abs(W) * U
            self.gm[s] = (IA(L, Lr + C.ETA), IA(W, Wr + C.ETA))
        self.gl = {}
        for n in (2, 4, 6):
            R = C.gl_rule_arb(n); require(C.gl_check(R, 2 * n - 1), 'Gauss-Legendre %d exact to degree %d' % (n, 2 * n - 1))
            self.gl[n] = (C.arb_to_ia([x for x, _ in R]), C.arb_to_ia([w for _, w in R]))
        self.checks = dict(GM2_exact_deg5=True, GM3_exact_deg7=True, GM5_exact_deg11=True, GL2_deg3=True, GL4_deg7=True, GL6_deg11=True)

def box_points(RU, n, lo, h):
    """lo: (nb,3) exact floats, h: exact power of 2.  Returns x IA (nb*n^3, 3), w IA (nb*n^3) (weights include the volume)"""
    xi, wi = RU.gl[n]; nb = lo.shape[0]
    idx = np.array(list(itertools.product(range(n), repeat=3)))
    xm = lo[:, None, :] + h * xi.m[idx][None, :, :]; xr = C.rup(h * xi.r[idx][None, :, :] + 2 * U * np.abs(xm))
    wm = (wi.m[idx[:, 0]] * wi.m[idx[:, 1]] * wi.m[idx[:, 2]]); w = IA(wi.m[idx[:, 0]], wi.r[idx[:, 0]]) * IA(wi.m[idx[:, 1]], wi.r[idx[:, 1]]) * IA(wi.m[idx[:, 2]], wi.r[idx[:, 2]])
    W = IA(np.tile(w.m * h ** 3, nb), np.tile(w.r * h ** 3, nb))
    return IA(xm.reshape(-1, 3), xr.reshape(-1, 3)), W

def tet_vol(V):
    """V: IA (n,4,3) -> IA (n) of |det|/6 (orientation: positive by construction for clip outputs; abs taken on the enclosure)"""
    e = [IA(V.m[:, k] - V.m[:, 0], C.rup(V.r[:, k] + V.r[:, 0] + 2 * U * np.abs(V.m[:, k] - V.m[:, 0]))) for k in (1, 2, 3)]
    def g(v, i): return IA(v.m[:, i], v.r[:, i])
    det = g(e[0], 0) * (g(e[1], 1) * g(e[2], 2) - g(e[1], 2) * g(e[2], 1)) - g(e[0], 1) * (g(e[1], 0) * g(e[2], 2) - g(e[1], 2) * g(e[2], 0)) \
        + g(e[0], 2) * (g(e[1], 0) * g(e[2], 1) - g(e[1], 1) * g(e[2], 0))
    require(bool((np.abs(det.m) > det.r).all()), 'fragment volume enclosure excludes 0')
    return IA(np.abs(det.m), det.r) * IA(np.array(1 / 6.0), np.array(U / 6.0))

def tet_points(RU, s, V, vol):
    L, Wq = RU.gm[s]; nt = V.m.shape[0]; nq = L.m.shape[0]
    xm = np.einsum('qk,nkd->nqd', L.m, V.m)
    xr = np.einsum('qk,nkd->nqd', np.abs(L.m), V.r) + np.einsum('qk,nkd->nqd', L.r, np.abs(V.m) + V.r)
    xr = C.rup(xr + 8 * U * np.einsum('qk,nkd->nqd', np.abs(L.m), np.abs(V.m)))
    W = IA(np.broadcast_to(Wq.m[None, :], (nt, nq)), np.broadcast_to(Wq.r[None, :], (nt, nq))) * IA(np.repeat(vol.m[:, None], nq, 1), np.repeat(vol.r[:, None], nq, 1))
    return IA(xm.reshape(-1, 3), xr.reshape(-1, 3)), IA(W.m.ravel(), W.r.ravel())

def red_children(V):
    """V IA (n,4,3) -> IA (8n,4,3) red refinement (exact midpoints enclosed)"""
    def mid(i, j): return IA((V.m[:, i] + V.m[:, j]) * 0.5, C.rup((V.r[:, i] + V.r[:, j]) * 0.5 + U * np.abs(V.m[:, i] + V.m[:, j])))
    v = [IA(V.m[:, i], V.r[:, i]) for i in range(4)]
    m01, m02, m03, m12, m13, m23 = mid(0, 1), mid(0, 2), mid(0, 3), mid(1, 2), mid(1, 3), mid(2, 3)
    ch = [(v[0], m01, m02, m03), (m01, v[1], m12, m13), (m02, m12, v[2], m23), (m03, m13, m23, v[3]),
          (m01, m02, m03, m13), (m01, m02, m12, m13), (m02, m03, m13, m23), (m02, m12, m13, m23)]
    M = np.stack([np.stack([p.m for p in c], 1) for c in ch], 1); R = np.stack([np.stack([p.r for p in c], 1) for c in ch], 1)
    return IA(M.reshape(-1, 4, 3), R.reshape(-1, 4, 3))

def classify(D, V):
    """status per (piece, copy): 1 inside closed ball B(c,R') (psi >= 0 on the piece), 0 outside (psi <= 0), 2 rim.  V: IA (n, nv, 3)"""
    st = np.full((V.m.shape[0], len(D.copies)), 2, dtype=np.int8)
    for ci, cp in enumerate(D.copies):
        Rp2 = float(D.balls[cp['k']]['Rp'] ** 2); d2max, d2low = d2_bounds(V, [float(x) for x in cp['c']])
        st[d2max <= Rp2 * (1 - 4 * U), ci] = 1; st[d2low >= Rp2 * (1 + 4 * U), ci] = 0
    return st

def box_vertices(lo, h):
    cor = np.array(list(itertools.product((0, 1), repeat=3)), dtype=np.float64)
    return IA(lo[:, None, :] + h * cor[None, :, :])

# ======================================================================================== corrector space: Q1 (1/32 grid, zero on Z cells) + P1 (conical mesh, edge zone) + gamma e0
class Space:
    def __init__(self, D, s):
        n1 = NC + 1; self.nq1 = n1 ** 3
        I, J, K = np.meshgrid(np.arange(n1), np.arange(n1), np.arange(n1), indexing='ij'); idx = [I.ravel(), J.ravel(), K.ravel()]
        fq = np.zeros((self.nq1, 4), bool)
        for i in range(3):
            fq[idx[i] == NC] = True
            on = idx[i] == 0
            for j in range(3):
                if (s[i] + (1 if i == j else 0)) % 2 == 0: fq[on, j] = True
            if s[i] == 1: fq[on, 3] = True
        zq = sum((idx[i] >= ZLO // 2).astype(int) for i in range(3)) >= 2
        fq[zq] = True                                                      # Q1 vanishes on every Z cell
        one = 1 << D.QV; X = D.Xi; thr = int(P1ZONE * one)
        inz = (X >= thr).sum(1) >= 2
        self.p1v = np.where(inz)[0]; self.p1map = -np.ones(len(X), dtype=np.int64); self.p1map[self.p1v] = np.arange(len(self.p1v))
        fp = np.zeros((len(self.p1v), 4), bool); Xv = X[self.p1v]
        for i in range(3):
            fp[Xv[:, i] == one] = True
            on = Xv[:, i] == 0
            for j in range(3):
                if (s[i] + (1 if i == j else 0)) % 2 == 0: fp[on, j] = True
            if s[i] == 1: fp[on, 3] = True
        self.fixed = np.concatenate([fq.ravel(), fp.ravel(), [not (s == (1, 1, 1))]])
        self.ndof = len(self.fixed); self.gdof = self.ndof - 1; self.off_p1 = 4 * self.nq1
        self.free = np.where(~self.fixed)[0]

    def q1_dofs(self, cell):
        i, j, k = cell; n1 = NC + 1; out = []
        for a in itertools.product((0, 1), repeat=3):
            nid = ((i + a[0]) * n1 + (j + a[1])) * n1 + (k + a[2]); out += [4 * nid + c for c in range(4)]
        return np.array(out)
    def p1_dofs(self, D, t):
        out = []
        for v in D.tets[t]:
            pv = self.p1map[v]; out += ([self.off_p1 + 4 * pv + c for c in range(4)] if pv >= 0 else [-1] * 4)
        return np.array(out)

def Dstar_pattern(grads):
    """grads: list over local basis functions of IA (n,3) gradients -> IA (n, 4, 4*nb): columns 4*a + comp, comp = phi_1..3, s.
       row 0: div phi; rows 1..3: curl phi + grad s"""
    nb = len(grads); n = grads[0].m.shape[0]; Bm = np.zeros((n, 4, 4 * nb)); Br = np.zeros((n, 4, 4 * nb))
    for a, g in enumerate(grads):
        for c in range(3):
            Bm[:, 0, 4 * a + c] = g.m[:, c]; Br[:, 0, 4 * a + c] = g.r[:, c]
        pat = [(1, 2, 1, 1), (1, 1, 2, -1), (2, 0, 2, 1), (2, 2, 0, -1), (3, 1, 0, 1), (3, 0, 1, -1)]   # (row, comp, deriv, sign)
        for row, comp, der, sg in pat:
            Bm[:, row, 4 * a + comp] = sg * g.m[:, der]; Br[:, row, 4 * a + comp] = g.r[:, der]
        for row, der in ((1, 0), (2, 1), (3, 2)):
            Bm[:, row, 4 * a + 3] = g.m[:, der]; Br[:, row, 4 * a + 3] = g.r[:, der]
    return IA(Bm, Br)

def q1_grads(x, cell):
    """gradients of the 8 trilinear basis functions of the 1/32 cell at points x (IA)"""
    o = np.array(cell, dtype=np.float64) / NC
    xi = (x - o[None, :]).scale2(int(math.log2(NC)))
    N = [[IA(1.0 - xi.m[:, i], C.rup(xi.r[:, i] + 2 * U * np.abs(1.0 - xi.m[:, i]))), IA(xi.m[:, i], xi.r[:, i])] for i in range(3)]
    dN = [-float(NC), float(NC)]
    out = []
    for a in itertools.product((0, 1), repeat=3):
        g = []
        for c in range(3):
            t = IA(np.full(x.m.shape[0], dN[a[c]]))
            for j in range(3):
                if j != c: t = t * N[j][a[j]]
            g.append(t)
        out.append(IA(np.stack([q.m for q in g], 1), np.stack([q.r for q in g], 1)))
    return out

def p1_grads(D, t):
    """exact barycentric gradients of tet t -> list of 4 IA (1,3)"""
    v = [tuple(int(c) for c in D.Xi[j]) for j in D.tets[t]]
    E = [G.sub(v[k], v[0]) for k in (1, 2, 3)]; det = G.det3(*E)
    Cf = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            r = [k for k in range(3) if k != i]; c = [k for k in range(3) if k != j]
            Cf[i][j] = (-1) ** (i + j) * (E[r[0]][c[0]] * E[r[1]][c[1]] - E[r[0]][c[1]] * E[r[1]][c[0]])
    # E^{-1}[i][j] = Cf[j][i] / det ; grad lambda_k (k=1..3) = column k-1 of E^{-1}, scaled by 2^QV (coordinates are int / 2^QV)
    g = [[Fr(Cf[k][i] << D.QV, det) for i in range(3)] for k in range(3)]
    g0 = [-(g[0][i] + g[1][i] + g[2][i]) for i in range(3)]
    return [C.ia_from_fracs([gg]) for gg in [g0] + g]

def apply_M(Mp, K):
    """Mp: exact (n,4,4) floats per point, K: IA (n,4,N) -> IA (n,4,N) = M K"""
    m = np.einsum('nij,njk->nik', Mp, K.m); Ma = np.abs(Mp)
    r = np.einsum('nij,njk->nik', Ma, K.r + 5 * U * np.abs(K.m))
    return IA(m, C.rup(r))

class Acc:
    """Gram accumulator with a rigorous entrywise error bound eps (every entry of the exact sum lies within eps of the float sum)"""
    def __init__(self, N): self.G = np.zeros((N, N)); self.err = 0.0; self.S = 0.0; self.calls = 0
    def add(self, A, B, w, sym=False, sign=1.0):
        """adds sign * sum_i w_i A_i^T B_i (rows i); A, B: IA (rows, N); w: IA (rows); sym: add X + X^T"""
        if A.m.shape[0] == 0: return
        am = np.abs(A.m).max(1); ar = A.r.max(1); bm = np.abs(B.m).max(1); br = B.r.max(1)
        wa = np.abs(w.m) + w.r
        X = A.m.T @ (w.m[:, None] * B.m)
        e = (wa * (am * br + ar * bm + ar * br) + w.r * am * bm).sum() * (1 + 1e-12)
        S = (np.abs(w.m) * am * bm).sum() * (1 + 1e-12)
        n = A.m.shape[0]; g = (n + 4) * U / (1 - (n + 4) * U)
        f = 2.0 if sym else 1.0
        self.G += sign * (X + X.T) if sym else sign * X
        self.err += f * (e + g * S); self.S += f * S; self.calls += 1
    def merge(self, o): self.G += o.G; self.err += o.err; self.S += o.S; self.calls += o.calls
    def bound(self):
        """entrywise error bound including the float summation of all contributions"""
        return C.rup(np.array(self.err + (self.calls + 2) * 2 * U * self.S)).item()

# ======================================================================================== box structure
def box_structure(D, PC):
    nb = NW ** 3; kind = -np.ones(nb, dtype=np.int64); bpiece = -np.ones(nb, dtype=np.int64)
    bid = lambda b: (b[:, 0] * NW + b[:, 1]) * NW + b[:, 2]
    bb = bid(PC['bx_b']); kind[bb] = 0; bpiece[bb] = np.arange(len(bb))
    fb = bid(PC['fr_b']); kind[fb] = 1
    order = np.argsort(fb, kind='stable'); ptr = np.searchsorted(fb[order], np.arange(nb + 1))
    require(not np.any((np.bincount(bb, minlength=nb) > 0) & (np.bincount(fb, minlength=nb) > 0)), 'a box is either one box piece or fragments')
    require(bool((np.bincount(bb, minlength=nb) <= 1).all()), 'at most one box piece per box')
    PC['bkind'] = kind; PC['bpiece'] = bpiece; PC['forder'] = order; PC['fptr'] = ptr
    lo = np.array(list(itertools.product(range(NW), repeat=3)), dtype=np.float64) / NW
    PC['bstat'] = classify(D, box_vertices(lo, 1.0 / NW))
    PC['fstat'] = classify(D, IA(PC['fr_vm'], PC['fr_vr']))

_GV = {}
def _ctx(): return _GV['D'], _GV['CD'], _GV['SP'], _GV['RU'], _GV['PC'], _GV['MW']

def c_at(x, cell, tets, need_q1=True):
    """c = D*chi + gamma e0 at points x (IA (n,3)) in a 1/32 cell; tets: tet id per point (for the P1 part). Returns IA (n,4,N)"""
    D, CD, SP, RU, PC, MW = _ctx(); CHI = _GV['CHI']; N = CD.N; n = x.m.shape[0]
    if need_q1:
        Bq = Dstar_pattern(q1_grads(x, cell)); chi = CHI[SP.q1_dofs(cell)]
        c = C.ia_matmul_exact(IA(Bq.m.reshape(n * 4, 32), Bq.r.reshape(n * 4, 32)), chi)
        cm = c.m.reshape(n, 4, N); cr = c.r.reshape(n, 4, N)
    else:
        cm = np.zeros((n, 4, N)); cr = np.zeros((n, 4, N))
    for t in np.unique(tets):
        cp = _GV['P1c'].get(int(t))
        if cp is None: continue
        sel = tets == t; cm[sel] += cp.m[None]; cr[sel] += cp.r[None] + 2 * U * np.abs(cm[sel])
    if CD.usegam: cm[:, 0, :] += CHI[SP.gdof][None, :]; cr[:, 0, :] += 2 * U * np.abs(cm[:, 0, :])
    return IA(cm, C.rup(cr))

def p1_consts(D, CD, SP, CHI, tets_needed):
    out = {}
    for t in tets_needed:
        dofs = SP.p1_dofs(D, t)
        if (dofs < 0).all(): continue
        chi = np.zeros((16, CD.N)); ok = dofs >= 0; chi[ok] = CHI[dofs[ok]]
        if not np.any(chi): continue
        B = Dstar_pattern(p1_grads(D, t)); c = C.ia_matmul_exact(IA(B.m.reshape(4, 16), B.r.reshape(4, 16)), chi)
        out[int(t)] = c
    return out

def K_full(x, w, Mp, cell, tets, act, need_q1=True):
    """rows (n*4) of K = Dhat e0 - c and Y = M K, weights repeated"""
    D, CD, SP, RU, PC, MW = _ctx(); n = x.m.shape[0]; N = CD.N
    c = c_at(x, cell, tets, need_q1)
    Km = -c.m; Kr = c.r.copy()
    if act.any():
        Dh = eval_D(D, CD, x, act); Km[:, 0, :] += Dh.m; Kr[:, 0, :] = C.rup(Kr[:, 0, :] + Dh.r + 2 * U * np.abs(Km[:, 0, :]))
    K = IA(Km, Kr); Y = apply_M(Mp, K)
    w4 = IA(np.repeat(w.m, 4), np.repeat(w.r, 4))
    return IA(K.m.reshape(n * 4, N), K.r.reshape(n * 4, N)), IA(Y.m.reshape(n * 4, N), Y.r.reshape(n * 4, N)), w4

def _rim_delta(D, CD, Vv, st, Mp00, vol):
    """Young remainder: sum over rim sub-pieces of |P| M00 sum_a s_a^2 (sum_C |omega_Ca| e_C sup|P_j|)^2 ; also returns the branch mask"""
    n = Vv.m.shape[0]; act = st == 1; E = np.zeros((n, CD.N))
    for ci in CD.cop_active:
        rim = st[:, ci] == 2
        if not rim.any(): continue
        cols, Cm, Rp2, cen = CD.cop_cols[ci]; c = np.array([float(v) for v in cen])
        d2max, d2low = d2_bounds(IA(Vv.m[rim], Vv.r[rim]), c)
        ctr = Vv.m[rim].mean(1); inside = ((ctr - c) ** 2).sum(1) < Rp2
        e = np.where(inside, np.maximum(d2max / Rp2 * (1 + 4 * U) - 1, 0), np.maximum(1 - d2low / Rp2 * (1 - 4 * U), 0)) * (1 + 8 * U) + 1e-300
        lo = (Vv.m[rim] - Vv.r[rim]).min(1); hi = (Vv.m[rim] + Vv.r[rim]).max(1)
        Zm = np.maximum(np.abs(lo - c), np.abs(hi - c)) * (1 + 4 * U)
        mono = np.stack([Zm[:, 0] ** a[0] * Zm[:, 1] ** a[1] * Zm[:, 2] ** a[2] for a in D.hmono], 1) * (1 + 16 * U)
        supP = (mono @ np.abs(Cm)) * (1 + 64 * U)                      # |omega| included in Cm
        E[np.ix_(np.where(rim)[0], cols)] += e[:, None] * supP
        a2 = act[:, ci].copy(); a2[rim] = inside; act[:, ci] = a2
    E = E * (1 + 64 * U)
    dl = (vol.m + vol.r) * Mp00 * ((E * E) @ CD.s2_up)
    return act, float(dl.sum() * (1 + 1e-12))

def verify_cells(cells):
    D, CD, SP, RU, PC, MW = _ctx(); N = CD.N; LR = _GV['LR']
    aM = Acc(N); aR = Acc(N); delta = 0.0; st_n = dict(rim_sub=0, pts=0)
    h64 = 1.0 / NW
    for cell in cells:
        for sb in itertools.product((0, 1), repeat=3):
            b = tuple(2 * cell[i] + sb[i] for i in range(3)); bi = (b[0] * NW + b[1]) * NW + b[2]
            kd = PC['bkind'][bi]
            if kd < 0: continue
            st = PC['bstat'][bi]; lo = np.array(b, dtype=np.float64) / NW
            hasD = bool(((st[CD.cop_active] != 0)).any()); rim = bool((st[CD.cop_active] == 2).any())
            if kd == 0:
                p = PC['bpiece'][bi]; t = PC['bx_t'][p]; Mb = MW[PC['wbox'][p]]
                # recursive treatment of a single box piece
                los = lo[None, :]; h = h64; stc = st[None, :]; level = 0
                while len(los):
                    if level > 0: stc = classify(D, box_vertices(los, h))
                    rimm = (stc[:, CD.cop_active] == 2).any(1); hasd = (stc[:, CD.cop_active] != 0).any(1)
                    done = ~rimm if level < LR else np.ones(len(los), bool)
                    for grp, nq in (((done & hasd), 6), ((done & ~hasd), 2)):
                        sel = np.where(grp)[0]
                        if len(sel) == 0: continue
                        x, w = box_points(RU, nq, los[sel], h); npb = nq ** 3
                        stp = np.repeat(stc[sel], npb, 0)
                        if level == LR and rimm[sel].any():
                            Vv = box_vertices(los[sel], h); vol = IA(np.full(len(sel), h ** 3))
                            actb, dl = _rim_delta(D, CD, Vv, stc[sel], Mb[0, 0], vol); delta += dl
                            act = np.repeat(actb, npb, 0); tgt_rim = np.repeat(rimm[sel], npb)
                        else:
                            act = stp == 1; tgt_rim = np.zeros(len(stp), bool)
                        Mp = np.broadcast_to(Mb, (len(act), 4, 4)); tt = np.full(len(act), t)
                        for tgt, msk in ((aR, tgt_rim), (aM, ~tgt_rim)):
                            if not msk.any(): continue
                            xs = IA(x.m[msk], x.r[msk]); ws = IA(w.m[msk], w.r[msk])
                            Kr, Yr, w4 = K_full(xs, ws, Mp[msk], cell, tt[msk], act[msk])
                            tgt.add(Kr, Yr, w4); st_n['pts'] += int(msk.sum())
                    nxt = np.where(~done)[0]; st_n['rim_sub'] += int(rimm[done].sum()) if level == LR else 0
                    if len(nxt) == 0: break
                    h /= 2; los = (los[nxt][:, None, :] + h * np.array(list(itertools.product((0, 1), repeat=3)))[None]).reshape(-1, 3); level += 1
            else:
                fi = PC['forder'][PC['fptr'][bi]:PC['fptr'][bi + 1]]
                ft = PC['fr_t'][fi]; Mf = MW[PC['wfrag'][fi]]
                Vf = IA(PC['fr_vm'][fi], PC['fr_vr'][fi]); vol = tet_vol(Vf)
                if not hasD:
                    x, w = tet_points(RU, 2, Vf, vol); nq = len(RU.gm[2][1].m)
                    Kr, Yr, w4 = K_full(x, w, np.repeat(Mf, nq, 0), cell, np.repeat(ft, nq), np.zeros((len(fi) * nq, len(D.copies)), bool))
                    aM.add(Kr, Yr, w4); st_n['pts'] += len(fi) * nq
                elif not rim:
                    # DD part on the whole box with M00max (Loewner upper bound), cross + CC parts on the fragments (exact rules)
                    M00 = float(Mf[:, 0, 0].max())
                    x, w = box_points(RU, 6, lo[None, :], h64); act = np.repeat(st[None, :] == 1, len(w.m), 0)
                    Dh = eval_D(D, CD, x, act); aM.add(Dh, Dh, w * M00); st_n['pts'] += len(w.m)
                    x, w = tet_points(RU, 3, Vf, vol); nq = len(RU.gm[3][1].m); n = len(w.m)
                    act = np.repeat(PC['fstat'][fi] == 1, nq, 0)
                    c = c_at(x, cell, np.repeat(ft, nq)); Y = apply_M(np.repeat(Mf, nq, 0), c)
                    w4 = IA(np.repeat(w.m, 4), np.repeat(w.r, 4))
                    aM.add(IA(c.m.reshape(n * 4, N), c.r.reshape(n * 4, N)), IA(Y.m.reshape(n * 4, N), Y.r.reshape(n * 4, N)), w4)
                    Dh = eval_D(D, CD, x, act); aM.add(Dh, IA(Y.m[:, 0, :], Y.r[:, 0, :]), w, sym=True, sign=-1.0); st_n['pts'] += n
                else:
                    Vs = Vf; vs = vol; tts = ft; Ms = Mf; stc = PC['fstat'][fi]; level = 0
                    while len(tts):
                        if level > 0: stc = classify(D, Vs)
                        rimm = (stc[:, CD.cop_active] == 2).any(1); hasd = (stc[:, CD.cop_active] != 0).any(1)
                        done = ~rimm if level < LR else np.ones(len(tts), bool)
                        for grp, s_ in (((done & hasd), 5), ((done & ~hasd), 2)):
                            sel = np.where(grp)[0]
                            if len(sel) == 0: continue
                            nq = len(RU.gm[s_][1].m)
                            Vsel = IA(Vs.m[sel], Vs.r[sel]); vsel = IA(vs.m[sel], vs.r[sel])
                            x, w = tet_points(RU, s_, Vsel, vsel)
                            if level == LR and rimm[sel].any():
                                actb, dl = _rim_delta(D, CD, Vsel, stc[sel], Ms[sel][:, 0, 0], vsel); delta += dl
                                act = np.repeat(actb, nq, 0); tgt_rim = np.repeat(rimm[sel], nq)
                            else:
                                act = np.repeat(stc[sel] == 1, nq, 0); tgt_rim = np.zeros(len(sel) * nq, bool)
                            Mp = np.repeat(Ms[sel], nq, 0); tt = np.repeat(tts[sel], nq)
                            for tgt, msk in ((aR, tgt_rim), (aM, ~tgt_rim)):
                                if not msk.any(): continue
                                Kr, Yr, w4 = K_full(IA(x.m[msk], x.r[msk]), IA(w.m[msk], w.r[msk]), Mp[msk], cell, tt[msk], act[msk])
                                tgt.add(Kr, Yr, w4); st_n['pts'] += int(msk.sum())
                        if level == LR: st_n['rim_sub'] += int(rimm.sum())
                        nxt = np.where(~done)[0]
                        if len(nxt) == 0: break
                        Vs = red_children(IA(Vs.m[nxt], Vs.r[nxt])); vs = IA(np.repeat(vs.m[nxt] / 8, 8), np.repeat(vs.r[nxt] / 8, 8))
                        tts = np.repeat(tts[nxt], 8); Ms = np.repeat(Ms[nxt], 8, 0); level += 1
    return aM, aR, delta, st_n

def verify_z(zidx):
    """Z parts: K = -(P1 part + gamma e0), constant on T cap Z; contribution |T cap Z| K^T M K"""
    D, CD, SP, RU, PC, MW = _ctx(); N = CD.N; a = Acc(N)
    for i in zidx:
        t = int(PC['z_t'][i]); cp = _GV['P1c'].get(t)
        cm = np.zeros((1, 4, N)); cr = np.zeros((1, 4, N))
        if cp is not None: cm[0] += cp.m; cr[0] += cp.r
        if CD.usegam: cm[0, 0] += _GV['CHI'][SP.gdof]
        if not np.any(cm): continue
        K = IA(-cm, C.rup(cr + 2 * U * np.abs(cm))); Mp = MW[PC['wz'][i]][None]; Y = apply_M(Mp, K)
        vol = IA(np.array([PC['z_volm'][i]] * 4), np.array([PC['z_volr'][i]] * 4))
        a.add(IA(K.m[0], K.r[0]), IA(Y.m[0], Y.r[0]), vol)
    return a

# ---------------------------------------------------------------- oracle (floating point; proposes correctors only)
def oracle_cells(cells):
    D, CD, SP, RU, PC, MW = _ctx(); N = CD.N; h64 = 1.0 / NW
    rows = []; cols = []; vals = []; Lr = []; Lc = []
    for cell in cells:
        pts = []; ws = []; Mps = []; tts = []
        for sb in itertools.product((0, 1), repeat=3):
            b = tuple(2 * cell[i] + sb[i] for i in range(3)); bi = (b[0] * NW + b[1]) * NW + b[2]; kd = PC['bkind'][bi]
            if kd < 0: continue
            if kd == 0:
                p = PC['bpiece'][bi]; x, w = box_points(RU, 4, np.array(b, dtype=np.float64)[None] / NW, h64)
                pts.append(x.m); ws.append(w.m); Mps.append(np.broadcast_to(MW[PC['wbox'][p]], (len(w.m), 4, 4))); tts.append(np.full(len(w.m), PC['bx_t'][p]))
            else:
                fi = PC['forder'][PC['fptr'][bi]:PC['fptr'][bi + 1]]; Vf = IA(PC['fr_vm'][fi], PC['fr_vr'][fi]); vol = tet_vol(Vf)
                x, w = tet_points(RU, 3, Vf, vol); nq = len(RU.gm[3][1].m)
                pts.append(x.m); ws.append(w.m); Mps.append(np.repeat(MW[PC['wfrag'][fi]], nq, 0)); tts.append(np.repeat(PC['fr_t'][fi], nq))
        if not pts: continue
        x = np.concatenate(pts); w = np.concatenate(ws); Mp = np.concatenate(Mps); tt = np.concatenate(tts); n = len(w)
        act = np.zeros((n, len(D.copies)), bool)
        for ci in CD.cop_active:
            cols_, Cm, Rp2, cen = CD.cop_cols[ci]; act[:, ci] = ((x - np.array([float(v) for v in cen])) ** 2).sum(1) < Rp2
        Dh = eval_D(D, CD, IA(x), act).m
        # local dofs
        q1 = SP.q1_dofs(cell); ut = np.unique(tt); p1 = {int(t): SP.p1_dofs(D, t) for t in ut}
        loc = list(q1) + [d for t in ut for d in p1[int(t)] if d >= 0] + ([SP.gdof] if CD.usegam else [])
        loc = np.unique(np.array(loc)); pos = {d: i for i, d in enumerate(loc)}; nl = len(loc)
        Bl = np.zeros((n, 4, nl))
        Bq = Dstar_pattern(q1_grads(IA(x), cell)).m; iq = np.array([pos[d] for d in q1]); Bl[:, :, iq] += Bq
        for t in ut:
            dofs = p1[int(t)]; ok = dofs >= 0
            if not ok.any(): continue
            Bt = Dstar_pattern(p1_grads(D, int(t))).m[0]; sel = tt == t
            Bl[np.ix_(sel, np.arange(4), np.array([pos[d] for d in dofs[ok]]))] += Bt[:, ok][None]
        if CD.usegam: Bl[:, 0, pos[SP.gdof]] += 1.0
        MB = np.einsum('nij,njl->nil', Mp, Bl) * w[:, None, None]
        A = np.einsum('nil,nim->lm', Bl, MB); L = np.einsum('nl,nk->lk', MB[:, 0, :], Dh)
        r_, c_ = np.meshgrid(loc, loc, indexing='ij'); rows.append(r_.ravel()); cols.append(c_.ravel()); vals.append(A.ravel())
        Lr.append(loc); Lc.append(L)
    return rows, cols, vals, Lr, Lc

def oracle_z(zidx):
    D, CD, SP, RU, PC, MW = _ctx(); rows = []; cols = []; vals = []
    for i in zidx:
        t = int(PC['z_t'][i]); dofs = SP.p1_dofs(D, t); ok = dofs >= 0
        loc = list(dofs[ok]) + ([SP.gdof] if CD.usegam else [])
        if not loc: continue
        Bt = Dstar_pattern(p1_grads(D, t)).m[0][:, ok]
        if CD.usegam: Bt = np.concatenate([Bt, np.eye(4)[:, :1]], 1)
        M = MW[PC['wz'][i]]; A = PC['z_volm'][i] * Bt.T @ M @ Bt
        r_, c_ = np.meshgrid(loc, loc, indexing='ij'); rows.append(r_.ravel()); cols.append(c_.ravel()); vals.append(A.ravel())
    return rows, cols, vals

# ======================================================================================== final test in Arb
def final_lambda(CD, Gm, em, Gr, er, delta, prec=128):
    """G <= S (Gm + (1+t) Gr) S + [ (em + (1+t) er) |s|^2 + (1+1/t) delta ] I ;  lambda_max of the matrix part by Gershgorin after congruence"""
    import flint
    flint.ctx.prec = prec; N = CD.N
    s = [ (flint.arb(q.numerator) / q.denominator / (4 * flint.arb.pi())).sqrt() for q in CD.s2q ]
    sf = np.array([float(x.mid()) for x in s])
    Gm = (Gm + Gm.T) / 2; Gr = (Gr + Gr.T) / 2          # exact symmetric parts: the float matrices are symmetric up to rounding; (A+A^T)/2 is within the error bound
    # choose t (float)
    Am = sf[:, None] * Gm * sf[None, :]; Rm = sf[:, None] * Gr * sf[None, :]
    lr = max(float(np.linalg.eigvalsh(Rm)[-1]), 1e-300)
    t = math.sqrt(delta / lr) if delta > 0 else 0.0; t = min(max(t, 1e-12), 1.0) if delta > 0 else 0.0
    ssum = sum(s, flint.arb(0))  # not used
    s2sum = sum((x * x for x in s), flint.arb(0))
    A = flint.arb_mat(N, N); tt = flint.arb(t)
    for i in range(N):
        for j in range(N):
            A[i, j] = s[i] * s[j] * (flint.arb(float(Gm[i, j])) + (1 + tt) * flint.arb(float(Gr[i, j])))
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
    shift = (flint.arb(em) + (1 + tt) * flint.arb(er)) * s2sum + (flint.arb(delta) * (1 + 1 / tt) if delta > 0 else flint.arb(0))
    lam_up = lam + shift
    ub = float(lam_up.upper()) if hasattr(lam_up, 'upper') else float(lam_up.mid() + lam_up.rad())
    return dict(lambda_up=ub, lambda_float=float(ev[-1]), lam_matrix_up=float((lam.mid() + lam.rad())), shift=float(shift.mid() + shift.rad()), t=t,
                eps_main=em, eps_rim=er, delta=delta, rim_lambda_float=lr, certified=bool(lam_up < 1))

# ======================================================================================== driver
def build(D, kappa0, procs):
    res = {}
    require(kappa0 > KAPPA_LOWER_ENCLOSED, 'refused: kappa0 = %s is not above the enclosed lower bound %s of kappa(cube)' % (kappa0, KAPPA_LOWER_ENCLOSED))
    t0 = time.time(); mc, dets = G.mesh_checks(D.Xi, D.tets, D.QV); res['mesh'] = mc; require(mc['tiling'], 'mesh tiling of the octant')
    res['multiplier'] = G.multiplier_checks(D.Xi, D.mi, D.QV, D.tets)
    require(res['multiplier']['m_zero_on_faces_x=1'] and res['multiplier']['m_normal_component_zero_on_symmetry_planes'], 'multiplier boundary/equivariance conditions')
    res['harmonic'] = harmonic_checks(D); require(res['harmonic']['all'], 'harmonic basis')
    res['balls'] = ball_checks(D); require(res['balls']['all'], 'ball conditions')
    log('exact data checks passed (%.0f s): %s' % (time.time() - t0, json.dumps({k: v for k, v in mc.items() if k != 'tiling'})))
    t0 = time.time(); Wup, Wf = G.W_exact(D.Xi, D.mi, D.tets, D.QV, D.QM); log('W_T exact, W_up dyadic (%.0f s)' % (time.time() - t0))
    PC = build_pieces(D, procs)
    res['pieces'] = dict(box=int(len(PC['bx_t'])), frag=int(len(PC['fr_t'])), z=int(len(PC['z_t'])))
    t0 = time.time(); mres, MW, out = mats_build(D, PC, kappa0, Wup, procs); res['weights'] = mres
    if MW is None:
        raise Fail('refused: C\'\' is not positive definite on every piece at kappa0 = %s (min eigenvalue %.3e)' % (kappa0, mres['min_eig_float']))
    PC['wbox'] = out['box']['widx']; PC['wfrag'] = out['frag']['widx']; PC['wz'] = out['z']['widx']
    res['Phi_low_max'] = float(max(out['box']['Phi'].max(), out['frag']['Phi'].max())); res['rho_up_max'] = float(max(out[k]['rho'].max() for k in out))
    log('C\'\' positive definite on all pieces (exact), M >= C\'\'^-1 proven (exact) (%.0f s); %s' % (time.time() - t0, json.dumps(mres)))
    t0 = time.time(); box_structure(D, PC); log('box structure and sphere classification (%.0f s)' % (time.time() - t0))
    return res, PC, MW

def setup_class(D, PC, MW, s, CHI=None):
    CD = ClassData(D, s); SP = Space(D, s)
    _GV.update(D=D, CD=CD, SP=SP, RU=_GV.get('RU') or Rules(), PC=PC, MW=MW)
    if CHI is not None:
        _GV['CHI'] = CHI
        need = np.unique(np.concatenate([PC['bx_t'], PC['fr_t'], PC['z_t']]))
        need = [t for t in need if (SP.p1map[D.tets[t]] >= 0).any()]
        _GV['P1c'] = p1_consts(D, CD, SP, CHI, need)
    return CD, SP

def cell_list():
    cl = [c for c in itertools.product(range(NC), repeat=3) if sum(1 for x in c if x >= ZLO // 2) < 2]
    rng = np.random.default_rng(0); rng.shuffle(cl); return cl

def run_oracle(D, PC, MW, s, procs, fn):
    import multiprocessing as mp, scipy.sparse as sp
    from sksparse.cholmod import cholesky
    CD, SP = setup_class(D, PC, MW, s); t0 = time.time(); cl = cell_list()
    chunks = [cl[i::procs * 8] for i in range(procs * 8)]; zi = np.array_split(np.arange(len(PC['z_t'])), procs)
    with mp.get_context('fork').Pool(procs) as pool:
        R = pool.map(oracle_cells, chunks); RZ = pool.map(oracle_z, zi)
    rows = np.concatenate([np.concatenate(r[0]) for r in R if r[0]] + [np.concatenate(r[0]) for r in RZ if r[0]])
    cols = np.concatenate([np.concatenate(r[1]) for r in R if r[1]] + [np.concatenate(r[1]) for r in RZ if r[1]])
    vals = np.concatenate([np.concatenate(r[2]) for r in R if r[2]] + [np.concatenate(r[2]) for r in RZ if r[2]])
    A = sp.csc_matrix((vals, (rows, cols)), shape=(SP.ndof, SP.ndof)); L = np.zeros((SP.ndof, CD.N))
    for r in R:
        for lr, lc in zip(r[3], r[4]): L[lr] += lc
    fr = SP.free; Af = A[fr][:, fr]; Af = (Af + Af.T) / 2; dg = Af.diagonal(); Af = Af + sp.diags(1e-12 * dg + 1e-300)
    log('class %s oracle: assembled %d free dofs, nnz %d (%.0f s)' % (s, len(fr), Af.nnz, time.time() - t0)); t1 = time.time()
    F = cholesky(sp.csc_matrix(Af)); X = F(L[fr]); log('factor+solve %.0f s' % (time.time() - t1))
    CHI = np.zeros((SP.ndof, CD.N)); CHI[fr] = X
    mx = np.abs(CHI).max(); q = 50 - int(math.ceil(math.log2(mx))) if mx > 0 else 0
    ci = np.rint(np.ldexp(CHI, q)).astype(np.int64)
    np.savez_compressed(fn, chi_int=ci, q=q, cls=np.array(s), ndof=SP.ndof, N=CD.N, data_sha=D.sha)
    log('class %s oracle done: N %d, ndof %d, chi scale 2^-%d -> %s' % (s, CD.N, SP.ndof, q, fn))
    return fn

def load_corr(fn, D, SP, CD, s, corrupt=0.0):
    z = np.load(fn); require(tuple(int(x) for x in z['cls']) == tuple(s) and int(z['ndof']) == SP.ndof and int(z['N']) == CD.N, 'corrector file matches class/space')
    CHI = np.ldexp(z['chi_int'].astype(np.float64), -int(z['q']))       # exact (|int| < 2^53)
    require(bool((np.abs(z['chi_int']) < 2 ** 53).all()), 'corrector integers exactly representable')
    require(not np.any(CHI[SP.fixed]), 'corrector vanishes on fixed dofs (boundary, parity, Z)')
    if corrupt:
        rng = np.random.default_rng(7); pert = np.ldexp(np.rint(rng.standard_normal(CHI.shape) * corrupt * 2 ** 30), -30) * np.abs(CHI).max()
        pert[SP.fixed] = 0; CHI = CHI + pert
    return CHI

def run_verify(D, PC, MW, s, procs, corr_fn, LR, corrupt=0.0):
    import multiprocessing as mp
    CD = ClassData(D, s); SP = Space(D, s); CHI = load_corr(corr_fn, D, SP, CD, s, corrupt)
    t0 = time.time(); setup_class(D, PC, MW, s, CHI); _GV['LR'] = LR; log('class %s: N %d, P1 constants for %d tets (%.0f s)' % (s, CD.N, len(_GV['P1c']), time.time() - t0))
    cl = cell_list(); chunks = [cl[i::procs * 8] for i in range(procs * 8)]; zi = np.array_split(np.arange(len(PC['z_t'])), procs)
    t0 = time.time()
    with mp.get_context('fork').Pool(procs) as pool:
        R = pool.map(verify_cells, chunks); RZ = pool.map(verify_z, zi)
    aM = Acc(CD.N); aR = Acc(CD.N); delta = 0.0; pts = 0; rs = 0
    for a, b, dl, stn in R: aM.merge(a); aR.merge(b); delta += dl; pts += stn['pts']; rs += stn['rim_sub']
    for a in RZ: aM.merge(a)
    delta *= (1 + 1e-12) * 8; Gm = 8 * aM.G; Gr = 8 * aR.G; em = 8 * aM.bound(); er = 8 * aR.bound()     # cube = 8 x octant (exact scaling)
    log('class %s Gram: %d points, %d rim sub-pieces, eps_main %.2e, eps_rim %.2e, delta %.3e (%.0f s, peak %.1f GB)' % (s, pts, rs, em, er, delta, time.time() - t0, peak_gb()))
    t0 = time.time(); fl = final_lambda(CD, Gm, em, Gr, er, delta); log('class %s final: %s (%.0f s)' % (s, json.dumps(fl), time.time() - t0))
    fl.update(N=CD.N, ndof=SP.ndof, points=pts, rim_subpieces=rs, gram_time=time.time() - t0)
    return fl, Gm, Gr

def main():
    import argparse
    ap = argparse.ArgumentParser(); ap.add_argument('cmd'); ap.add_argument('--data', required=True); ap.add_argument('--kappa0', required=True)
    ap.add_argument('--procs', type=int, default=8); ap.add_argument('--classes', default='000,100,110,111'); ap.add_argument('--lr', type=int, default=2)
    ap.add_argument('--corr', default='corr_{cls}.npz'); ap.add_argument('--out', default='cert_result.json'); ap.add_argument('--corrupt', type=float, default=0.0)
    a = ap.parse_args(); kappa0 = Fr(a.kappa0); D = Data(a.data)
    res = dict(script_sha256=hashlib.sha256(open(__file__, 'rb').read()).hexdigest(), core_sha256=hashlib.sha256(open(C.__file__, 'rb').read()).hexdigest(),
               geom_sha256=hashlib.sha256(open(G.__file__, 'rb').read()).hexdigest(), data=a.data, data_sha256=D.sha, kappa0=str(kappa0), lr=a.lr, cmd=a.cmd,
               corrupt=a.corrupt, params=dict(NW=NW, NC=NC, ZLO=ZLO, RPF=str(RPF), P1ZONE=str(P1ZONE), QW=QW, QM=QM_))
    try:
        bres, PC, MW = build(D, kappa0, a.procs); res['build'] = bres; res['classes'] = {}
        _GV['RU'] = Rules(); res['rules'] = _GV['RU'].checks
        for cs in a.classes.split(','):
            s = tuple(int(x) for x in cs); fn = a.corr.format(cls=cs)
            if a.cmd == 'oracle' or (a.cmd == 'run' and not os.path.exists(fn)): run_oracle(D, PC, MW, s, a.procs, fn)
            if a.cmd in ('run', 'certify'):
                fl, Gm, Gr = run_verify(D, PC, MW, s, a.procs, fn, a.lr, a.corrupt)
                fl['corrector_sha256'] = hashlib.sha256(open(fn, 'rb').read()).hexdigest(); res['classes'][cs] = fl
                np.savez_compressed(a.out.replace('.json', '_G%s.npz' % cs), Gm=Gm, Gr=Gr)
                json.dump(res, open(a.out, 'w'), indent=1)
        if a.cmd in ('run', 'certify'):
            ok = all(res['classes'][c]['certified'] for c in a.classes.split(','))
            res['CERTIFIED'] = bool(ok and a.classes == '000,100,110,111' and a.corrupt == 0.0)
            if res['CERTIFIED']:
                b = math.sqrt((1 - float(kappa0)) / 2); res['beta_lower_rounded_down'] = math.floor(b * 1e6 * (1 - 1e-12)) / 1e6
            log('RESULT: %s kappa(cube) <= %s' % ('CERTIFIED' if res['CERTIFIED'] else 'NOT CERTIFIED', kappa0))
    except Fail as e:
        res['CERTIFIED'] = False; res['refused'] = str(e); log(str(e))
    res['wall_s'] = time.time() - T0; res['peak_rss_gb_self_plus_children_max'] = peak_gb()
    json.dump(res, open(a.out, 'w'), indent=1); log('wrote', a.out)

if __name__ == '__main__':
    main()
