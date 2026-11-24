#!/usr/bin/env python3
"""Symbolic (sympy) verification of the admissibility of the complex pairs used in lbb3d_vertex_enclosed.py.
(1) General identity, all symbols free:  for s = (a.x)^nu and constants c0, c:
        grad(c0 s) - curl(s c) = nu (a.x)^(nu-1) (c0 a - a x c),     div(s c) = nu (a.x)^(nu-1) a.c
(2) For concrete rational frames of the trial spaces, with symbolic nu: the pairs G = s (0, a) and K = s (i, n)
    satisfy grad h - curl g = 0 and div g = 0 identically (direct differentiation)."""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import lbb3d_vertex_enclosed as V
x1, x2, x3, nu = sp.symbols('x1 x2 x3 nu')
X = (x1, x2, x3)
def residuals(h, g):
    grad = [sp.diff(h, v) for v in X]
    curl = [sp.diff(g[2], x2) - sp.diff(g[1], x3), sp.diff(g[0], x3) - sp.diff(g[2], x1), sp.diff(g[1], x1) - sp.diff(g[0], x2)]
    div = sum(sp.diff(g[i], X[i]) for i in range(3))
    return [grad[i] - curl[i] for i in range(3)] + [div]
t0 = time.time()
# (1) general identity
a = sp.symbols('a1:4'); cc = sp.symbols('c1:4'); c0 = sp.Symbol('c0')
L = sum(a[i] * X[i] for i in range(3)); s = L ** nu
res = residuals(c0 * s, [s * cc[i] for i in range(3)])
axc = [a[1] * cc[2] - a[2] * cc[1], a[2] * cc[0] - a[0] * cc[2], a[0] * cc[1] - a[1] * cc[0]]
claim = [nu * L ** (nu - 1) * (c0 * a[i] - axc[i]) for i in range(3)] + [nu * L ** (nu - 1) * sum(a[i] * cc[i] for i in range(3))]
general_ok = all(sp.simplify(sp.expand((res[i] - claim[i]) / L ** (nu - 1))) == 0 for i in range(4))
# (2) concrete frames
out = dict(general_identity=bool(general_ok), spaces={})
for space in sys.argv[1:]:
    frames = V.build_frames(space)
    ok = True
    for (p, q, n) in frames:
        A = [sp.Rational(p[i].numerator, p[i].denominator) + sp.I * sp.Rational(q[i].numerator, q[i].denominator) for i in range(3)]
        Nn = [sp.Rational(n[i].numerator, n[i].denominator) for i in range(3)]
        Lc = sum(A[i] * X[i] for i in range(3)); sc = Lc ** nu
        for (h, g) in ((sp.Integer(0), [sc * A[i] for i in range(3)]), (sp.I * sc, [sc * Nn[i] for i in range(3)])):
            for r_ in residuals(h, g):
                ok &= sp.expand(sp.simplify(r_ / (nu * Lc ** (nu - 1)))) == 0
    out['spaces'][space] = dict(J=len(frames), all_pairs_admissible_symbolically=bool(ok), exact_frame_identities=V.check_frames_exact(frames))
out['seconds'] = time.time() - t0
json.dump(out, open('symcheck.json', 'w'), indent=1)
print(out)
