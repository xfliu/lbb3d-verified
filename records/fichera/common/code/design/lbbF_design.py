#!/usr/bin/env python
"""lbbF_design.py -- FLOATING-POINT design (not on the proof path) of a matrix-weight multiplier certificate for the Fichera domain
   Om_F = (-1,1)^3 minus [0,1]^3.

   Symmetry: the coordinate permutations S3 map Om_F onto itself.  The design is posed on the Weyl chamber
       F6 = {x <= y <= z} cap Om_F   (volume 7/6, union of the convex cells {-1<=x<=y<=z<=0}, {-1<=x<=y<=0<=z<=1}, {-1<=x<=0<=y<=z<=1}),
   and extended S3-equivariantly:  m(g x) = g m(x),  balls in S3-orbits with one beta per orbit.
   Mesh: tensor-product graded Kuhn mesh of the whole domain (same 1D grid and union-jack orientation in every coordinate, hence invariant under S3;
   no tetrahedron crosses a plane x_i = x_j); the SDP uses only the tetrahedra of F6.
   Joint SDP for (m, beta): lbb3d_poly.solve_design3 (box/L-prism recipe), with the Fichera multiplier constraints:
       m = 0 on the boundary of Om_F; on the mirror x = y: m_1 = m_2; on y = z: m_2 = m_3 (continuity of the equivariant extension).
   Output: data file in the certifier layout (lc_cert.Data) on the WHOLE domain (mesh, m, all balls of all orbits), plus domain keys.
   NOTHING computed here is certified."""
import os, sys, json, time, math, itertools, hashlib
from fractions import Fraction as F
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lbb3d as L
import lbb3d_poly as LP
from lbb3d import HarmBasis, tet_geom, W_of_m, Pb, log, peak_gb

KAPPA_LOWER = 0.802453899040          # rigorous lower bound (Table 1, polynomial degree 20)
PERMS = list(itertools.permutations(range(3)))

class FullFichera:
    name = 'fichera_full'
    lo = (F(-1), F(-1), F(-1)); hi = (F(1), F(1), F(1))
    def inside_closed(self, x):           # closure of Om_F (used for cell centres)
        return all(-1 <= v <= 1 for v in x) and not all(v > 0 for v in x)

class FichDom:
    """chamber F6 = {x <= y <= z} cap Om_F; exact geometry of the whole domain"""
    name = 'fichera'
    lo = (F(-1), F(-1), F(-1)); hi = (F(0), F(1), F(1))      # bounding box of F6
    vol = F(7, 6)
    red = (False, False, False); group = [np.array((1, 1, 1))]
    def in_domain_closed(self, x): return all(-1 <= v <= 1 for v in x) and not all(v > 0 for v in x)
    def inside_closed(self, x): return x[0] <= x[1] <= x[2] and self.in_domain_closed(x)
    def on_boundary(self, x):
        return any(abs(v) == 1 for v in x) or all(v >= 0 for v in x)
    def dist2_lower(self, a):
        d = min(1 - abs(v) for v in a); dn2 = sum(max(F(0), -v, v - 1) ** 2 for v in a)
        return min(d * d, dn2)
    def R_of(self, a, den=4096):
        d2 = self.dist2_lower(a); k = math.isqrt(int(math.floor(d2 * den * den)))
        while F(k + 1, den) ** 2 <= d2: k += 1
        while F(k, den) ** 2 > d2: k -= 1
        return F(k, den)

def g_apply(p, x): return tuple(x[p[i]] for i in range(3))       # (g x)_i = x_{p_i}

def fichera_mesh(cfg):
    dom = FullFichera(); Xi, qv, tets, axes = LP.kuhn_mesh(dom, cfg)
    one = 1 << qv; X = Xi
    # S3 invariance of the full mesh (vertex set and tetrahedra)
    vid = {tuple(x): i for i, x in enumerate(X.tolist())}; S = set(tuple(sorted(t)) for t in tets.tolist())
    for p in PERMS:
        pm = np.array([vid[g_apply(p, x)] for x in X.tolist()])
        assert set(tuple(sorted(t)) for t in pm[tets].tolist()) == S, 'mesh not S3 invariant'
    P = X[tets]
    for a, b in ((0, 1), (1, 2), (0, 2)):
        d = P[:, :, a] - P[:, :, b]; assert not ((d > 0).any(1) & (d < 0).any(1)).any(), 'tet crosses a mirror plane'
    in6 = ((P[:, :, 0] <= P[:, :, 1]) & (P[:, :, 1] <= P[:, :, 2])).all(1)
    assert in6.sum() * 6 == len(tets), (in6.sum(), len(tets))
    return Xi, qv, tets, in6, axes

def multiplier_dofs_F6(dom, Xi, qv, permsym=True):
    """dofmap[node, comp] -> variable or -1: m = 0 on dOm_F; m_1 = m_2 on x = y, m_2 = m_3 on y = z (F6 vertices only)"""
    one = 1 << qv; keys = {}; dm = -np.ones((len(Xi), 3), dtype=np.int64)
    for n, xi in enumerate(Xi.tolist()):
        x = tuple(F(v, one) for v in xi)
        if dom.on_boundary(x): continue
        grp = [0, 1, 2]
        if x[0] == x[1]: grp[1] = grp[0]
        if x[1] == x[2]: grp[2] = grp[1]
        for i in range(3):
            key = (tuple(xi), grp[i])
            if key not in keys: keys[key] = len(keys)
            dm[n, i] = keys[key]
    return dm, len(keys)
LP.multiplier_dofs_dom = multiplier_dofs_F6          # used inside lbb3d_poly.solve_design3

def make_balls_F6(dom, cfg):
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
    cl = sorted(out); B = Pb(); B.C = np.array([[float(x) for x in a] for a in cl]); B.cfrac = cl
    B.Rfrac = [out[a][0] for a in cl]; B.R = np.array([float(out[a][0]) for a in cl]); B.r = np.array([float(out[a][1]) for a in cl]); B.rfrac = [out[a][1] for a in cl]
    B.p = np.array([out[a][2] for a in cl]); B.q = np.array([out[a][3] for a in cl]); B.orb = np.arange(len(cl)); B.norb = len(cl)
    B.fam = np.array([out[a][4] for a in cl])
    B.orbit_frac = [sorted(set(g_apply(p, a) for p in PERMS)) for a in cl]
    B.copies = [np.array([[float(v) for v in c] for c in o]) for o in B.orbit_frac]
    return B

DKEYS = ['segments', 'rho0', 'ratio', 'hmax', 'qa', 'balls', 'kappa0_design', 'c_floor', 'tau_cap', 'beta_max', 'sigma_max', 'mu_beta', 'qm', 'qb',
         'beta_drop', 'beta_round', 'c_floor_polish', 'prune', 'sdp_h', 'sdp_iter', 'rem_mode', 'remainder', 'mu_t', 'mu_loss', 'polish', 'mu_t_polish']

def setupF(cfg):
    P = Pb(); P.cfg = cfg; P.k0d = cfg['kappa0_design']; t0 = time.time(); dom = P.dom = FichDom()
    Xf, qv, tf, in6, axes = fichera_mesh(cfg)
    T6 = tf[in6]; used = np.unique(T6); nid = -np.ones(len(Xf), np.int64); nid[used] = np.arange(len(used))
    Xi = Xf[used]; tets = nid[T6]
    X = Xi / float(1 << qv); grads, vol = tet_geom(X, tets); assert abs(vol.sum() - 7 / 6) < 1e-10, vol.sum()
    P.Xfull, P.tfull, P.used = Xf, tf, used
    P.Xi, P.qv, P.X, P.tets, P.vol = Xi, qv, X, tets, vol
    P.balls = B = make_balls_F6(dom, cfg)
    P.gs = LP.grid_axes(dom, cfg.get('sdp_h', cfg['hc']))
    kd = {k: cfg.get(k) for k in DKEYS}; key = hashlib.md5(json.dumps(kd, sort_keys=True).encode()).hexdigest()[:12]; P.mkey = key
    fn = os.path.join(cfg.get('cache', '.'), 'designF_%s.npz' % key)
    log('Fichera mesh: %d tets (full), %d in F6, %d F6 vertices; %d candidate balls' % (len(tf), len(tets), len(Xi), len(B.C)))
    if os.path.exists(fn):
        d = np.load(fn, allow_pickle=True); mi = d['mi']; qm = int(d['qm']); bi = d['bi']; qb = int(d['qb']); info = json.loads(str(d['info']))
    else:
        pt, pc = LP.tet_cell_pairs3(X, tets, P.gs); rows = LP.phi_low_rows3(B, P.gs)
        log('design SDP: %d tets, %d ball orbits, %d (tet,cell) pairs' % (len(tets), B.norb, len(pt)))
        mi, qm, bi, qb, info = LP.solve_design3(P, cfg, pt, pc, rows); info['sdp_pairs'] = int(len(pt))
        log('stage 1: %s' % json.dumps(info))
        if cfg.get('prune'):
            bz = bi < cfg['prune'] * (1 << qb); n0 = int((bi > 0).sum())
            mi, qm, bi, qb, i1 = LP.solve_design3(P, cfg, pt, pc, rows, bzero=bz); bi[bz] = 0
            info.update(prune_status=i1['sdp_status'], prune_time=i1['sdp_time'], orbits_before_prune=n0, orbits_after_prune=int((bi > 0).sum()), tau_min_stage1=i1['tau_min'])
            log('prune: %s' % json.dumps(i1))
        if cfg.get('polish', True) and bi.max() > 0:
            mi, qm, _, _, i2 = LP.solve_design3(P, cfg, pt, pc, rows, beta_fixed=bi / float(1 << qb))
            info.update(polish_status=i2['sdp_status'], polish_time=i2['sdp_time'], tau_min=i2['tau_min'], tau_mean=i2['tau_mean'], t_min=i2['t_min'])
            log('polish: %s' % json.dumps(i2))
        del rows
        os.makedirs(cfg.get('cache', '.'), exist_ok=True); np.savez(fn, mi=mi, qm=qm, bi=bi, qb=qb, info=json.dumps(info))
    P.mi, P.qm, P.bi, P.qb, P.sdp = mi, qm, bi, qb, info; bo = bi / float(1 << qb); P.beta_orb = bo; P.beta = bo[B.orb]
    P.W = W_of_m(grads, tets, mi / float(1 << qm)); P.lamW_max = float(np.linalg.eigvalsh(P.W)[:, -1].max())
    act = P.beta > 0; P.nballs = int(act.sum()); P.pmax = int(B.p[act].max()) if act.any() else 0
    # cell-wise PD limit on the weight grid (as lbb3d_poly.setup3)
    P.csub = cfg.get('csub', 2); gw = LP.grid_axes(dom, F(cfg['hc']).limit_denominator(1 << 20) / P.csub)
    rows_w = LP.phi_low_rows3(B, gw); Phl = (rows_w @ bo.astype(rows_w.dtype)).min(1).astype(np.float64); del rows_w
    rem = LP.rem_const3(B, cfg); P.rem = rem; rho = LP.rho_rows3(B, gw, rem) @ bo
    ptw, pcw = LP.tet_cell_pairs3(X, tets, gw); cm = np.zeros(len(Phl), bool); cm[np.unique(pcw)] = True
    Pav = LP.phi_avg_rows3(B, gw) @ bo; P.Phi_mean = float(Pav[cm].mean()); P.loss_box = float((Pav - Phl)[cm].mean()); P.loss_rho = float(rho[cm].mean())
    Phl = Phl - rho
    Cd = P.k0d * np.eye(4)[None] - P.W[ptw]; Cd[:, 0, 0] += Phl[pcw]; lam = np.linalg.eigvalsh(Cd)[:, 0]
    P.kappa_pd_limit = P.k0d - float(lam.min()); im = int(np.argmin(lam)); xc = X[tets[ptw[im]]].mean(0)
    P.mineig_at = 'tet centroid (%.4f %.4f %.4f), Phi_low %.3f' % (xc[0], xc[1], xc[2], Phl[pcw[im]])
    # informational: PD limit of the multiplier alone near edges / vertices (lambda_max(W_T) over tets touching the true boundary)
    one = 1 << qv; onb = np.array([dom.on_boundary(tuple(F(v, one) for v in x)) for x in Xi.tolist()])
    P.lamW_boundary = float(np.linalg.eigvalsh(P.W[onb[tets].any(1)])[:, -1].max())
    log('setup %s: F6 %d tets, %d balls (orbits) with beta > 0 of %d, SDP %s/%s, cell-wise PD limit %.5f (min eig at %s), max lam(W) at boundary tets %.5f, '
        'Phi mean %.3f, loss box %.4f, loss rho %.4f, %.0f s' % (cfg.get('name'), len(tets), P.nballs, B.norb, info['sdp_status'], info.get('polish_status'),
        P.kappa_pd_limit, P.mineig_at, P.lamW_boundary, P.Phi_mean, P.loss_box, P.loss_rho, time.time() - t0))
    return P

def extend_m(P):
    """m on the full mesh: m(g x) = g m(x), (g m)_i = m_{p_i}; checked consistent at every vertex"""
    one = 1 << P.qv; vid6 = {tuple(x): i for i, x in enumerate(P.Xi.tolist())}; mf = np.zeros((len(P.Xfull), 3), dtype=np.int64)
    for n, y in enumerate(P.Xfull.tolist()):
        order = sorted(range(3), key=lambda i: y[i]); x = tuple(y[i] for i in order)         # x = sorted(y), x_j = y_{order_j}
        mx = P.mi[vid6[x]]
        # y = g x with y_i = x_{p_i}: p_i = position of i in order
        pinv = [0] * 3
        for j, i in enumerate(order): pinv[i] = j
        mf[n] = [mx[pinv[i]] for i in range(3)]
    # equivariance check for every permutation
    vid = {tuple(x): i for i, x in enumerate(P.Xfull.tolist())}
    for p in PERMS:
        idx = np.array([vid[g_apply(p, x)] for x in P.Xfull.tolist()])
        assert np.array_equal(mf[idx], mf[:, list(p)]), 'm not equivariant'
    return mf

def save_data(P, fn):
    B = P.balls; act = np.where(P.beta > 0)[0]; cen = []; Rn = []; rn = []; bn = []; pp = []; qq = []; orb = []; rem = []
    for o, k in enumerate(act):
        for c in B.orbit_frac[k]:
            cen.append([int(v * 4096) for v in c]); assert all(F(int(v * 4096), 4096) == v for v in c)
            Rn.append(int(B.Rfrac[k] * 4096)); rn.append(int(B.rfrac[k] * 4096)); bn.append(int(P.bi[k])); pp.append(int(B.p[k])); qq.append(int(B.q[k])); orb.append(o); rem.append(P.rem[k])
    HB = HarmBasis(P.pmax); mf = extend_m(P)
    QS = max(P.qv, 23); Xs = P.Xfull << (QS - P.qv)
    boxes = [[[(-1 if s < 0 else 0) * 4096 for s in sg], [(0 if s < 0 else 1) * 4096 for s in sg]] for sg in itertools.product((-1, 1), repeat=3) if not all(s > 0 for s in sg)]
    desc = dict(README='FLOATING-POINT DESIGN DATA, NOT A CERTIFICATE. Fichera domain (-1,1)^3 minus [0,1]^3 (whole domain); configuration invariant under the '
                       'coordinate permutations S3: mesh S3-invariant, m(gx) = g m(x), balls = full S3-orbits with one beta per orbit (ball_orbit).',
                vert='vert_int / 2**vert_q exact; tets tile the whole domain', m='m_int / 2**m_q; m = 0 on the boundary',
                balls='R = largest k/4096 with R <= dist(a, complement); r = window radius; beta = num/den; p = Taylor degree; q = 1 paraboloid window')
    np.savez_compressed(fn, vert_int=Xs, vert_q=QS, tets=P.tfull, m_int=mf, m_q=P.qm,
        ball_centre_num=np.array(cen, dtype=np.int64), ball_centre_den=4096, ball_R_num=np.array(Rn, dtype=np.int64), ball_R_den=4096,
        ball_r_num=np.array(rn, dtype=np.int64), ball_r_den=4096, ball_beta_num=np.array(bn, dtype=np.int64), ball_beta_den=1 << P.qb,
        ball_p=np.array(pp), ball_q=np.array(qq), ball_orbit=np.array(orb), ball_rem=np.array(rem), psi_mu=1,
        harm_monomials=HB.MLa, harm_coef_int=HB.Cint, harm_nu_num=np.array([int(x.numerator) for x in HB.nu], dtype=np.int64),
        harm_nu_den=np.array([int(x.denominator) for x in HB.nu], dtype=np.int64), harm_degree=HB.deg, harm_parity=HB.par,
        domain='fichera', domain_boxes_num=np.array(boxes, dtype=np.int64), domain_boxes_den=4096, symmetry_group='S3',
        kappa0_design=P.k0d, kappa_pd_limit_cellwise=P.kappa_pd_limit, lamW_boundary=P.lamW_boundary, kappa_lower_rigorous=KAPPA_LOWER,
        sdp_info=json.dumps(P.sdp), config_json=json.dumps(P.cfg), description=json.dumps(desc))
    log('saved %s: %d full tets, %d balls in %d orbits, sha256 %s' % (fn, len(P.tfull), len(cen), len(act), hashlib.sha256(open(fn, 'rb').read()).hexdigest()))

def main():
    cfgs = json.load(open(sys.argv[1]))
    for cfg in cfgs:
        P = setupF(cfg)
        row = dict(name=cfg.get('name'), ntets_full=int(len(P.tfull)), ntets_F6=int(len(P.tets)), nballs_orbits=P.nballs, ncand=int(P.balls.norb), pmax=P.pmax,
                   kappa0_design=P.k0d, pd_limit_cellwise=P.kappa_pd_limit, mineig_at=P.mineig_at, lamW_boundary=P.lamW_boundary, lamW_max=P.lamW_max,
                   Phi_mean=P.Phi_mean, loss_box=P.loss_box, loss_rho=P.loss_rho, sdp=P.sdp, mkey=P.mkey, peak_gb=peak_gb(),
                   beta_orbits=[[str(P.balls.cfrac[k]), float(P.beta[k]), str(P.balls.Rfrac[k]), len(P.balls.orbit_frac[k])] for k in np.where(P.beta > 0)[0]])
        json.dump(row, open(cfg['name'] + '_design.json', 'w'), indent=1)
        if cfg.get('save_npz'): save_data(P, cfg['save_npz'])
    log('DESIGN_DONE')

if __name__ == '__main__':
    main()
