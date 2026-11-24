"""Exact check (rational arithmetic) of the group-algebra identities used in the Fichera symmetry reduction (audit section 2.1):
   e_E p_- c^-1 p_+ c p_- = (3/4) e_E p_-   and   e_E p_+ c^-1 p_- c p_+ = (3/4) e_E p_+   in Q[S3],
   e_E = (2/6) sum_g chi_E(g) g  (central idempotent of the 2-dim irrep), p_+- = (1 +- q)/2, q = transposition (x <-> y), c = 3-cycle.
   Also: e_triv + e_sgn + e_E = 1, idempotence and mutual orthogonality, centrality, p_- e_triv = 0, p_+ e_sgn = 0."""
import itertools
from fractions import Fraction as Fr
G = list(itertools.permutations(range(3)))
def mul(g, h): return tuple(g[h[i]] for i in range(3))          # (g h)(i) = g(h(i))
def inv(g): return tuple(sorted(range(3), key=lambda i: g[i]))
def sgn(g): return (-1) ** sum(1 for i in range(3) for j in range(i + 1, 3) if g[i] > g[j])
def order(g):
    k, x = 1, g
    while x != (0, 1, 2): x = mul(x, g); k += 1
    return k
def chiE(g): return {1: 2, 2: 0, 3: -1}[order(g)]
def A(d): return {g: Fr(v) for g, v in d.items() if v != 0}
def am(a, b):
    out = {}
    for g, x in a.items():
        for h, y in b.items():
            k = mul(g, h); out[k] = out.get(k, 0) + x * y
    return A(out)
def add(*xs):
    out = {}
    for a in xs:
        for g, v in a.items(): out[g] = out.get(g, 0) + v
    return A(out)
def sc(s, a): return A({g: s * v for g, v in a.items()})
one = A({(0, 1, 2): 1}); q = A({(1, 0, 2): 1}); c = A({(1, 2, 0): 1}); ci = A({inv((1, 2, 0)): 1})
eT = A({g: Fr(1, 6) for g in G}); eS = A({g: Fr(sgn(g), 6) for g in G}); eE = A({g: Fr(2 * chiE(g), 6) for g in G})
pp = sc(Fr(1, 2), add(one, q)); pm = sc(Fr(1, 2), add(one, sc(-1, q)))
res = {}
res['sum_of_isotypic_idempotents_is_1'] = add(eT, eS, eE) == one
res['idempotent'] = all(am(e, e) == e for e in (eT, eS, eE))
res['orthogonal'] = all(am(a, b) == {} for a, b in ((eT, eS), (eT, eE), (eS, eE)))
res['central_eE'] = all(am(eE, A({g: 1})) == am(A({g: 1}), eE) for g in G)
res['p_minus_kills_triv'] = am(pm, eT) == {}
res['p_plus_kills_sgn'] = am(pp, eS) == {}
lhs1 = am(am(am(am(am(eE, pm), ci), pp), c), pm); rhs1 = sc(Fr(3, 4), am(eE, pm))
lhs2 = am(am(am(am(am(eE, pp), ci), pm), c), pp); rhs2 = sc(Fr(3, 4), am(eE, pp))
res['eE p- c^-1 p+ c p- = 3/4 eE p-'] = lhs1 == rhs1
res['eE p+ c^-1 p- c p+ = 3/4 eE p+'] = lhs2 == rhs2
print(res)
assert all(res.values())
print('ALL IDENTITIES HOLD (exact)')
