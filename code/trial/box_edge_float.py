#!/usr/bin/env python3
"""FLOAT-ONLY diagnostic: box (0,2)x(0,1)^2, class s=011, polynomials of degree d + convex-edge-singular pairs
(potentials of lbb3d_lprism_sing.py with exponents of the right-angle edge, sin(lam pi/2) = lam/kappa), projected
onto the class.  Gram matrices by graded tensor Gauss quadrature on one octant (not rigorous)."""
import sys, os, json, time, math, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lbb3d_trial as T
import lbb3d_lprism_sing as S

def eval_rot_terms(t, MUc, xi, eta, z):
    zeta = xi + 1j * eta
    L = np.log(zeta)
    tot = np.zeros(xi.shape, dtype=complex)
    for (m, a, b, k), v in t.items():
        tot += complex(float(v.re), float(v.im)) * np.exp((MUc[m] + a) * L) * np.conj(zeta) ** b * z ** k
    return tot.real

def edge_frame(a, Lh):
    b, c = (a + 1) % 3, (a + 2) % 3
    e = np.eye(3)
    exi = (-e[b] - e[c]) / math.sqrt(2); eeta = (e[b] - e[c]) / math.sqrt(2); ez = e[a]
    y0 = np.zeros(3); y0[b] = Lh[b]; y0[c] = Lh[c]
    return np.array([exi, eeta, ez]), y0

def eval_global(Frot, MUc, Q, y0, Y):
    """Y: (3, n) centred points. returns (4, n)"""
    loc = Q @ (Y - y0[:, None])
    vals = [eval_rot_terms(t, MUc, loc[0], loc[1], loc[2]) if t else np.zeros(Y.shape[1]) for t in Frot]
    h = vals[0]; g = Q.T @ np.array(vals[1:])
    return np.vstack([h[None], g])

def class_project(fun, Y, sym):
    """P_s F at points Y (octant), F given as callable Y -> (4,n)"""
    out = np.zeros((4, Y.shape[1]))
    for eps in np.ndindex(2, 2, 2):
        e = np.array([1 - 2 * x for x in eps], float)
        chi = np.prod([e[i] ** sym[i] for i in range(3)])
        F = fun(e[:, None] * Y)
        det = np.prod(e)
        out[0] += chi * det * F[0]
        out[1:] += chi * e[:, None] * F[1:]
    return out / 8

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--d', type=int, default=16)
    ap.add_argument('--Dsing', default='2:4')
    ap.add_argument('--mu', default='8247/10000')
    ap.add_argument('--K', type=int, default=14); ap.add_argument('--p', type=int, default=8)
    ap.add_argument('--sigma', type=float, default=0.2)
    ap.add_argument('--rtol', type=float, default=1e-11)
    ap.add_argument('--out', default='boxedge.json')
    a = ap.parse_args()
    sym = (0, 1, 1)
    dom = T.DOMAINS['box211']; Lh = [float(x) for x in dom['L']]
    MU = [S.parse_mu(s) for s in a.mu.split(';')]; MUc = [complex(float(m.re), float(m.im)) for m in MU]
    t0 = time.time()
    ps = T.poly_space('box211', a.d, sym)
    lam_p, _, _, _ = T.top_eig(ps['M'], ps['N'], ps['mu'], True)
    print(f"poly d={a.d} dim={ps['Z'].shape[1]} ritz={lam_p:.12f}", flush=True)
    rules = []
    for ax in range(3):
        s, w = T.graded_rule(Lh[ax], a.sigma, a.K, a.p)
        rules.append((Lh[ax] - s, w))
    G1, G2, G3 = np.meshgrid(rules[0][0], rules[1][0], rules[2][0], indexing='ij')
    W = (rules[0][1][:, None, None] * rules[1][1][None, :, None] * rules[2][1][None, None, :]).ravel() * 8
    Y = np.vstack([G1.ravel(), G2.ravel(), G3.ravel()])
    shape = G1.shape
    B = S.singular_basis(MU, a.Dsing, 0) + S.singular_basis(MU, a.Dsing, 1)
    vals = []
    tags = []
    for ax in range(3):
        Q, y0 = edge_frame(ax, Lh)
        for bi, b in enumerate(B):
            # only the class-compatible parity in the edge variable is not imposed here; projection does it
            Fv = class_project(lambda P: eval_global(b['F'], MUc, Q, y0, P), Y, sym)
            nrm = np.sqrt(np.sum(W * Fv ** 2))
            if nrm < 1e-10:
                continue
            vals.append(Fv / nrm); tags.append((ax, bi))
    print(f"{len(vals)} projected singular functions ({time.time()-t0:.0f}s)", flush=True)
    V = np.array(vals)                      # (ns, 4, n)
    ns = V.shape[0]
    MS = np.einsum('scn,tcn,n->st', V, V, W)
    NS = np.einsum('sn,tn,n->st', V[:, 0], V[:, 0], W) - np.einsum('scn,tcn,n->st', V[:, 1:], V[:, 1:], W)
    mus = V[:, 0] @ W
    # cross with poly basis: Legendre tables
    leg = [T.leg_orthonormal(a.d, rules[ax][0], Lh[ax]) for ax in range(3)]
    idx, coff, Z = ps['idx'], ps['coff'], ps['Z']
    CM = np.zeros((Z.shape[1], ns)); CN = np.zeros_like(CM)
    w3 = W.reshape(shape)
    for c in range(4):
        I = np.array(idx[c])
        Bc = np.zeros((len(I), ns))
        for s in range(ns):
            f = (V[s, c].reshape(shape) * w3)
            t1 = np.einsum('ijk,ai->ajk', f, leg[0])
            t2 = np.einsum('ajk,bj->abk', t1, leg[1])
            t3 = np.einsum('abk,ck->abc', t2, leg[2])
            Bc[:, s] = t3[I[:, 0], I[:, 1], I[:, 2]]
        blk = Z[coff[c]:coff[c + 1]].T @ Bc
        CM += blk; CN += blk if c == 0 else -blk
    # check of the quadrature on the polynomial block
    Mt = np.block([[ps['M'], CM], [CM.T, MS]]); Nt = np.block([[ps['N'], CN], [CN.T, NS]])
    mut = np.concatenate([ps['mu'], mus])
    scan = []
    for rt in (1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10, 1e-11):
        l_, _, c_, _ = T.top_eig(Mt, Nt, mut, False, rtol=rt)
        scan.append(dict(rtol=rt, ritz=l_, cond=c_)); print(scan[-1], flush=True)
    emin = float(np.linalg.eigvalsh(0.5 * (Mt + Mt.T))[0])
    lam, v, cond, w = T.top_eig(Mt, Nt, mut, False, rtol=a.rtol)
    lam_s, _, _, _ = T.top_eig(MS, NS, mus, False, rtol=a.rtol)
    fd = S.fd_check  # admissibility of the raw functions checked in the L-prism module
    res = dict(label='FLOAT ONLY (graded quadrature, not certified)', d=a.d, Dsing=a.Dsing, mu=a.mu, K=a.K, p=a.p,
               sigma=a.sigma, n_poly=int(Z.shape[1]), n_sing=ns, ritz_poly=lam_p, ritz_enriched=lam, ritz_sing_only=lam_s,
               condM=cond, rtol=a.rtol, rtol_scan=scan, min_eig_M=emin, seconds=time.time() - t0)
    print(json.dumps(res), flush=True)
    json.dump(res, open(a.out, 'w'), indent=1)

if __name__ == '__main__':
    main()
