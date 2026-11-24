#!/usr/bin/env python3
"""Independent cross-checks (not on the proof path) for lbb3d_vertex_enclosed.py.
 (a) mpmath (30 digits, adaptive 2D quadrature of the real functions h^2, |g|^2, h on the three faces) for the rational
     pairs of the small spaces stored in the result file: must lie inside / agree with the Arb enclosure.
 (b) the reduction of cube integrals to face integrals (Euler + divergence theorem) against a direct 3D tensor
     quadrature graded towards the vertex, for eps = 1/4 (floating point)."""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import numpy as np, mpmath as mp
import lbb3d_vertex_enclosed as V

def pair_mp(frames, coef, nu):
    fr = [[[mp.mpf(x.numerator) / x.denominator for x in v] for v in f] for f in frames]
    cf = [mp.mpf(c.numerator) / c.denominator for c in coef]
    def F(x):
        h = mp.mpf(0); g = [mp.mpf(0)] * 3
        for j, (p, q, n) in enumerate(fr):
            a = [mp.mpc(p[i], q[i]) for i in range(3)]
            s = (a[0] * x[0] + a[1] * x[1] + a[2] * x[2]) ** nu
            gam = mp.mpc(cf[4 * j], -cf[4 * j + 1]); dlt = mp.mpc(cf[4 * j + 2], -cf[4 * j + 3])
            h += mp.re(dlt * 1j * s)
            for i in range(3):
                g[i] += mp.re((gam * a[i] + dlt * n[i]) * s)
        return h, g
    return F

def check_mp(row, dps=30):
    mp.mp.dps = dps
    frames = [[[Fr(x) for x in v] for v in f] for f in row['frames']]
    coef = [Fr(c) for c in row['coefficients']]
    eps = Fr(row['eps']); nu = mp.mpf(-3) / 2 + mp.mpf(eps.numerator) / eps.denominator
    F = pair_mp(frames, coef, nu)
    H = G = M = mp.mpf(0)
    for i in range(3):
        def pt(s, t):
            x = [None] * 3; x[i] = mp.mpf(1); x[(i + 1) % 3] = s; x[(i + 2) % 3] = t
            return x
        H += mp.quad(lambda s, t: F(pt(s, t))[0] ** 2, [0, 1], [0, 1])
        G += mp.quad(lambda s, t: sum(v * v for v in F(pt(s, t))[1]), [0, 1], [0, 1])
        M += mp.quad(lambda s, t: F(pt(s, t))[0], [0, 1], [0, 1])
    e2 = 2 * mp.mpf(eps.numerator) / eps.denominator
    m = M / (nu + 3)
    q = (H - G - e2 * m * m) / (H + G - e2 * m * m)
    lo = mp.mpf(row['quotient_lower']); up = mp.mpf(row['quotient_upper'])
    return dict(space=row['space'], eps=row['eps'], mpmath_quotient=mp.nstr(q, 25), arb_enclosure=row['quotient_enclosure'],
                abs_diff_to_float_of_enclosure=float(abs(q - (lo + up) / 2)))

def check_euler(space='S1', eps=0.25):
    frames = V.build_frames(space)
    lam, coef, kept = V.optimise_float(frames, eps)
    q_face = V.quotient_float(frames, eps, coef)
    nu = -1.5 + eps
    xg, wg = np.polynomial.legendre.leggauss(8)
    br = [0.2 ** k for k in range(23)] + [0.0]
    s = np.concatenate([0.5 * (br[k] - br[k + 1]) * xg + 0.5 * (br[k] + br[k + 1]) for k in range(23)])
    w = np.concatenate([0.5 * (br[k] - br[k + 1]) * wg for k in range(23)])
    H = G = Mh = 0.0
    for a_, wa in zip(s, w):                         # slabs in x1 to limit memory
        S2, S3 = np.meshgrid(s, s, indexing='ij')
        X = np.stack([np.full(S2.size, a_), S2.ravel(), S3.ravel()], axis=1)
        W = wa * (w[:, None] * w[None, :]).ravel()
        Fv = V.real_basis_values(frames, nu, X) @ coef
        H += W @ Fv[:, 0] ** 2; G += W @ np.sum(Fv[:, 1:] ** 2, axis=1); Mh += W @ Fv[:, 0]
    q_3d = (H - Mh * Mh - G) / (H - Mh * Mh + G)
    return dict(space=space, eps=eps, quotient_via_face_formula=q_face, quotient_via_direct_3D_quadrature=float(q_3d), difference=float(q_3d - q_face))

if __name__ == '__main__':
    t0 = time.time()
    rows = json.load(open(sys.argv[1]))['rows']
    out = dict(mpmath=[], euler=[])
    out['euler'].append(check_euler('S1', 0.25)); print(out['euler'][-1], flush=True)
    out['euler'].append(check_euler('S2', 0.25)); print(out['euler'][-1], flush=True)
    for r in rows:
        if r['space'] in ('S1',):
            out['mpmath'].append(check_mp(r)); print(out['mpmath'][-1], flush=True)
    out['seconds'] = time.time() - t0
    json.dump(out, open('checks_r2.json', 'w'), indent=1)
    print('DONE_MARKER')
