#!/usr/bin/env python3
"""FLOAT cross-check of a stored L-prism certificate, independent of the moment/Euler machinery:
the certified pair F = P + S is evaluated pointwise and its quotient computed by graded tensor Gauss quadrature
on the three unit squares (graded towards the re-entrant corner) x Gauss in z.  Also a finite-difference check of
grad h = curl g, div g = 0 for the combined pair.  Usage: check_quad.py results.json certs.json row_index out.json"""
import sys, os, json, time
import numpy as np
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lbb3d_trial as T
import lbb3d_lprism_sing as S

def graded(n, sig, K):
    xs, ws = np.polynomial.legendre.leggauss(n)
    br = [sig ** k for k in range(K + 1)] + [0.0]
    P, W = [], []
    for k in range(K + 1):
        hi, lo = br[k], br[k + 1]
        P.append(0.5 * (hi - lo) * xs + 0.5 * (hi + lo)); W.append(0.5 * (hi - lo) * ws)
    return np.concatenate(P), np.concatenate(W)

def main():
    R = json.load(open(sys.argv[1])); C = json.load(open(sys.argv[2])); ir = int(sys.argv[3])
    row, cert = R['rows'][ir], C[ir]
    MU = [S.GQ(Fr(a), Fr(b)) for a, b in row['mu']]
    MUc = [complex(float(m.re), float(m.im)) for m in MU]
    B = S.singular_basis(MU, row['Dsing']); K = S.setup_consts()
    coeffs = [Fr(int(a), int(b)) for a, b in (x.split('/') for x in cert['coeffs'])]
    sig = [[{} for c in range(4)] for m in range(len(MU))]
    for s, b in enumerate(B):
        cf = float(coeffs[s])
        if cf == 0: continue
        Fo = S.to_original(b['F'], K)
        for c in range(4):
            for m, t in Fo[c].items():
                for key, v in t.items():
                    sig[m][c][key] = sig[m][c].get(key, 0) + cf * complex(v)
    Fp = T.ck_extend(T.trace_from_json(cert['trace']))
    Pf = [[(k, float(v)) for k, v in Fp[c].items()] for c in range(4)]
    degP = max(i + j for c in range(4) for (i, j, k), _ in Pf[c])
    degS = max([i + j for m in range(len(MU)) for c in range(4) for (i, j, k) in sig[m][c]] + [0])
    def coefmat(terms, z, n, dtype):
        C = np.zeros((n + 1, n + 1), dtype=dtype)
        for (i, j, k), p in terms:
            C[i, j] += p * z ** k
        return C
    def evalF_grid(x, y, z):
        """tensor grid x (nx) times y (ny) at fixed z: returns 4 arrays (nx, ny)"""
        n = max(degP, degS)
        Vx = np.vander(x, n + 1, increasing=True).T; Vy = np.vander(y, n + 1, increasing=True).T
        X, Y = np.meshgrid(x, y, indexing='ij')
        zeta = np.exp(-1j * 5 * np.pi / 4) * (X + 1j * Y); L = np.log(zeta)
        ker = [np.exp((mu - 1) * L) for mu in MUc]
        out = []
        for c in range(4):
            v = Vx.T @ coefmat(Pf[c], z, n, float) @ Vy
            for m in range(len(MUc)):
                if sig[m][c]:
                    Pm = Vx.T @ coefmat(list(sig[m][c].items()), z, n, complex) @ Vy
                    v = v + (ker[m] * Pm).real
            out.append(v)
        return out
    def evalF(X, Y, Z):   # pointwise (for finite differences)
        out = []
        for c in range(4):
            v = np.zeros_like(X)
            for (i, j, k), p in Pf[c]:
                v += p * X ** i * Y ** j * Z ** k
            zeta = np.exp(-1j * 5 * np.pi / 4) * (X + 1j * Y); L = np.log(zeta)
            for m in range(len(MUc)):
                Pm = np.zeros(X.shape, dtype=complex)
                for (i, j, k), a in sig[m][c].items():
                    Pm += a * X ** i * Y ** j * Z ** k
                v += (np.exp((MUc[m] - 1) * L) * Pm).real
            out.append(v)
        return out
    res = dict(label='FLOAT cross-check (not rigorous)', d=row['d'], Dsing=row['Dsing'],
               certified_kappa_lower=row['cert']['kappa_lower'], cert_q_mid=row['cert']['q_mid'], quad=[])
    nz = row['d'] // 2 + 8
    for (n, K_) in [(10, 25), (14, 35), (18, 45)]:
        t0 = time.time()
        s_, w_ = graded(n, 0.15, K_)
        zg, wz = np.polynomial.legendre.leggauss(nz); zg = 0.5 * zg; wz = 0.5 * wz
        H = G = Ih = vol = 0.0
        for sx, sy in [(-1, 1), (-1, -1), (1, -1)]:
            for iz in range(nz):
                W = np.outer(w_, w_) * wz[iz]
                F = evalF_grid(sx * s_, sy * s_, zg[iz])
                H += np.sum(W * F[0] ** 2); G += np.sum(W * (F[1] ** 2 + F[2] ** 2 + F[3] ** 2))
                Ih += np.sum(W * F[0]); vol += np.sum(W)
        H0 = H - Ih ** 2 / vol
        q = (H0 - G) / (H0 + G)
        res['quad'].append(dict(n=n, K=K_, nz=nz, quotient=q, minus_cert_mid=q - row['cert']['q_mid'], vol=vol,
                                seconds=time.time() - t0))
        print(res['quad'][-1], flush=True)
    rng = np.random.default_rng(5); pts = []
    while len(pts) < 30:
        x, y = rng.uniform(-1, 1, 2)
        if (x >= 0 and y >= 0) or np.hypot(x, y) < 0.05: continue
        pts.append((x, y, rng.uniform(-.5, .5)))
    pts = np.array(pts)
    fd = []
    for st in (1e-3, 1e-4):
        E = lambda c, P: evalF(P[:, 0], P[:, 1], P[:, 2])[c]
        def D(c, ax):
            e = np.zeros(3); e[ax] = st; return (E(c, pts + e) - E(c, pts - e)) / (2 * st)
        gh = np.array([D(0, a) for a in range(3)])
        curl = np.array([D(3, 1) - D(2, 2), D(1, 2) - D(3, 0), D(2, 0) - D(1, 1)])
        div = D(1, 0) + D(2, 1) + D(3, 2)
        fd.append(dict(step=st, max_abs_curl_resid=float(np.max(np.abs(gh - curl))), max_abs_div=float(np.max(np.abs(div))),
                       max_abs_grad_h=float(np.max(np.abs(gh)))))
    res['fd_check'] = fd
    print(fd, flush=True)
    json.dump(res, open(sys.argv[4], 'w'), indent=1)

if __name__ == '__main__':
    main()
