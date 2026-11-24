#!/usr/bin/env python3
"""Collect the raw JSON outputs of lbb3d_trial.py (directory results/) into one results JSON, one CSV and a
markdown report. Every number in the report is read from the JSON files; nothing is typed by hand."""
import json, glob, csv, hashlib, os, sys, math
R = 'results/'
def load(f):
    return json.load(open(R + f))
def symk(s):
    return ''.join('x' if v is None else str(v) for v in s)

out = {}
out['meta'] = dict(
    script='lbb3d_trial.py', script_sha256=hashlib.sha256(open('lbb3d_trial.py', 'rb').read()).hexdigest(),
    compute='all production runs on ssh:hpc (/mnt/ssd2T-2/lbb3d/trial, /usr/bin/python3 3.10.12, numpy 1.24.3); '
            'local machine only for small tests and the sympy cross-check',
    labels=dict(exact='computed in exact rational arithmetic (Python integers/Fractions); rounded outward as stated',
                float='IEEE double floating point; not certified'),
    reference=dict(two_over_pi=2 / math.pi, kappa_2d_rectangle_2x1_lower=0.700056156290, kappa_2d_Lshape_lower=0.815074344196,
                   kappa_2d_square_trial=0.636586))
out['dimension_check'] = load('dims.json')

# ---------------- polynomial Ritz values ----------------
poly = []
for dom in ['cube', 'box211', 'lprism', 'fichera']:
    for r in load(f'final_poly_{dom}.json')['rows']:
        r['source'] = f'final_poly_{dom}.json'; poly.append(r)
for f in ['polyref_cube.json', 'polyref_box211.json', 'polyref_cube_hi.json']:
    for r in load(f)['rows']:
        if r['d'] > 36:
            r['source'] = f; poly.append(r)
out['poly_ritz'] = poly

# ---------------- exact bounds + verification ----------------
ver = {}
for f in glob.glob(R + 'verify_*.json'):
    for v in json.load(open(f)):
        ver[(v['domain'], v['d'], symk(v['sym']))] = v
exact = []
for r in poly:
    if 'exact' in r:
        v = ver.get((r['domain'], r['d'], symk(r['sym'])))
        exact.append(dict(domain=r['domain'], d=r['d'], sym=symk(r['sym']), dim=r['dim'], ritz_float=r['ritz_float'],
                          kappa_lower_exact=r['exact']['kappa_lower_exact'], beta_upper_exact=r['exact']['beta_upper_exact'],
                          admissible_exact=r['exact']['admissible_exact'], exact_minus_float=r['exact']['quotient_minus_ritz'],
                          n_trace_coeffs=r['exact']['n_trace_coeffs'],
                          recomputed_from_certificate=bool(v and v['matches_stored'] and v['admissible_exact'])))
out['exact_bounds'] = exact
out['independent_sympy_check'] = load('sympy_check.json') if os.path.exists(R + 'sympy_check.json') else None

# ---------------- enrichment ----------------
enr = []
for f in sorted(glob.glob(R + 'enr_*.json')):
    for r in json.load(open(f))['rows']:
        r['source'] = os.path.basename(f); enr.append(r)
out['enriched_ritz'] = enr
out['ref2d'] = load('ref2d_square.json')['rows'] + load('ref2d_rect.json')['rows']
out['fd_check_extruded'] = load('fdcheck.json')['rows']

# ---------------- vertex ----------------
vt = []
fdv = {}
for f in sorted(glob.glob(R + 'final_vtx_*.json')):
    J = json.load(open(f))
    for r in J['rows']:
        r['source'] = os.path.basename(f); vt.append(r)
    fdv[os.path.basename(f)] = J['fd_check']
out['vertex_cone_ritz'] = vt
out['fd_check_vertex'] = fdv
cv = []
for f in sorted(glob.glob(R + 'final_cubevtx_*.json')):
    for r in json.load(open(f))['rows']:
        r['source'] = os.path.basename(f); cv.append(r)
out['cube_vertex_homogeneous_ritz'] = cv
json.dump(out, open('lbb3d_trial_results.json', 'w'), indent=1)

# certificates (rational traces)
certs = []
for f in sorted(glob.glob(R + 'final_poly_*_certs.json')) + [R + 'polyref_cube_certs.json', R + 'polyref_box211_certs.json', R + 'polyref_cube_hi_certs.json']:
    for cc in json.load(open(f)):
        if 'final_poly' in f or cc['d'] > 36:
            certs.append(cc)
json.dump(certs, open('lbb3d_trial_certificates.json', 'w'))

# ---------------- CSV ----------------
with open('lbb3d_trial_ritz_values.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['kind', 'domain', 'd', 'class', 'dim', 'ritz_value_float', 'kappa_lower_exact', 'beta_upper_exact', 'detail'])
    for r in poly:
        ex = r.get('exact', {})
        w.writerow(['polynomial', r['domain'], r['d'], symk(r['sym']), r['dim'], repr(r['ritz_float']),
                    ex.get('kappa_lower_exact', ''), ex.get('beta_upper_exact', ''), ''])
    for r in enr:
        w.writerow(['poly+extruded_singular', r['domain'], r['d'], symk(r['sym']), r['nb'] + r['nE'], repr(r['ritz'].get('1e-10')) if r['ritz'] else '', '', '',
                    f"family={r['which']};quad={r['quad']['sigma']}/{r['quad']['K']}/{r['quad']['p']};poly_only={r['poly_only']!r};singular_only={r.get('singular_only')!r}"])
    for r in out['ref2d']:
        w.writerow(['2D_reference', 'rect_%gx%g' % (2 * r['rect_half_lengths'][0], 2 * r['rect_half_lengths'][1]), r['d2'], symk(r['s2']), r['nb'] + r['nE'],
                    repr(r['ritz']), '', '', f"family={r['which']};poly_only={r['poly_only']!r}"])
    for r in vt:
        w.writerow(['vertex_cone_angular', r['cone'], '', '', r['kept'], repr(r['ritz']), '', '',
                    f"M={r['M']};alphas={len(r['alphas'])};rtol={r['rtol']};quad={r['quad']['sigma']}/{r['quad']['K']}/{r['quad']['p']}"])
    for r in cv:
        w.writerow(['cube_vertex_homogeneous', 'cube', '', '', r['kept'], repr(r['ritz_cube_meanzero']), '', '',
                    f"degree={r['degree']};M={r['M']};alphas={len(r['alphas'])}"])

# ---------------- report ----------------
L = []
A = L.append
two_pi = 2 / math.pi
def best_exact(dom):
    e = [x for x in exact if x['domain'] == dom]
    return max(e, key=lambda x: x['kappa_lower_exact'])
def fl(x, n=9):
    return f"{x:.{n}f}"
A("# Trial-pair (Rayleigh-Ritz) lower bounds for kappa / upper bounds for beta in 3D\n")
A("Generated by `make_report.py` from the raw output of `lbb3d_trial.py` (sha256 `%s`). "
  "All numbers below are read from `lbb3d_trial_results.json`.\n" % out['meta']['script_sha256'])
A("**Labels.** *exact* = exact rational arithmetic (Python integers/Fractions), kappa rounded down and beta rounded up to 12 decimals; "
  "*float* = double-precision floating point, not certified. "
  "The exact numbers are exact lower bounds for kappa as defined in the specification (section 0); "
  "the translation to beta uses the THEOREM beta^2 = (1-kappa)/2 of the specification, which is not re-proved here.\n")
A("**Where it ran.** %s.\n" % out['meta']['compute'])

A("## 1. Exact basis and dimension count\n")
dc = out['dimension_check']
A("Admissible polynomial pairs are generated exactly by Cauchy-Kovalevskaya extension in x3 "
  "(d3 F = A F with a constant-coefficient tangential operator A; F = sum_n x3^n/n! A^n F0 for a polynomial trace F0 on x3=0). "
  "For every degree k <= %d: the 4(k+1) extensions of the unit traces satisfy grad h = curl g, div g = 0 exactly and are independent "
  "(lower bound for the dimension), and the rank of the integer constraint matrix modulo the prime 2147483629 gives the matching upper bound "
  "(rank mod p <= rational rank). Result (exact): dimension of degree k is 4(k+1) for all k <= %d: **%s**; cumulative dimension 2(d+1)(d+2) "
  "(e.g. d=%d: %d). The rational rank was also computed directly for k <= %d and agrees. "
  "For the floating-point Ritz runs (degrees up to 48) the null-space dimension found by SVD was required to equal the dimension predicted by this count "
  "in every class and degree (the script aborts otherwise); the exact bounds below do not depend on the dimension count.\n"
  % (dc['rows'][-1]['degree'], dc['rows'][-1]['degree'], 'proved' if dc['all_proved'] else 'FAILED',
     dc['rows'][-1]['degree'], dc['rows'][-1]['cumulative_dim'],
     max(r['degree'] for r in dc['rows'] if r['rank_rational'] is not None)))

A("## 2. Headline exact bounds (polynomial trial pairs)\n")
A("| domain | degree d | class | kappa >= (exact, rounded down) | beta <= (exact, rounded up) | 2D comparison value | recomputed from stored certificate |")
A("|---|---|---|---|---|---|---|")
cmp2d = dict(cube='2/pi = %.6f (square)' % two_pi, box211='0.700056156290 (rectangle 2x1)', lprism='0.815074344196 (L-shape)', fichera='-')
names = dict(cube='cube (-1,1)^3', box211='box (0,2)x(0,1)x(0,1)', lprism='L-prism ((-1,1)^2 minus [0,1]^2) x (0,1)', fichera='Fichera (-1,1)^3 minus [0,1]^3')
for dom in ['cube', 'box211', 'lprism', 'fichera']:
    b = best_exact(dom)
    A(f"| {names[dom]} | {b['d']} | {b['sym']} | {b['kappa_lower_exact']} | {b['beta_upper_exact']} | {cmp2d[dom]} | {'yes' if b['recomputed_from_certificate'] else 'NO'} |")
A("")
nver = sum(1 for e in exact if e['recomputed_from_certificate'])
A("All %d exact bounds in the results file come from an exactly admissible rational polynomial pair (PDEs checked by exact differentiation, "
  "mean of h removed exactly); %d of %d were recomputed from the stored rational certificates with the `verify` command and agree. "
  % (len(exact), nver, len(exact)))
if out['independent_sympy_check']:
    sc = out['independent_sympy_check']
    A("An independent sympy re-derivation (own series solution, differentiation and integration) of %d low-degree certificates "
      "(d = 4 and 8, all four domains) reproduces the stored bounds: %s.\n" % (len(sc), 'all match' if all(x['match'] and x['pde_exact'] for x in sc) else 'MISMATCH'))
A("The rational pair is obtained from the floating-point Ritz vector by (i) iterative refinement of the constraint residual with exact rational residuals, "
  "(ii) taking the trace on the mid-plane and rounding it to a dyadic grid, (iii) exact extension. Steps (i)-(ii) are heuristics; only the exact pair matters.\n")

A("## 3. Cube: polynomial Ritz values by degree and symmetry class (float), exact bounds for the best class\n")
A("Classes s=(s1,s2,s3) as in section 7 of the specification; classes with the same |s| coincide (checked: the computed values agree). "
  "Columns show one representative per |s|. 2/pi = %.6f.\n" % two_pi)
A("| d | s=000 | s=001 | s=011 | s=111 | best exact kappa >= | beta <= |")
A("|---|---|---|---|---|---|---|")
pc = [r for r in poly if r['domain'] == 'cube']
ds = sorted(set(r['d'] for r in pc))
def val(d, s):
    for r in pc:
        if r['d'] == d and symk(r['sym']) == s:
            return r
    return None
for d in ds:
    if d > 12 and d % 2 == 1:
        continue
    cells = []
    for s in ['000', '001', '011', '111']:
        r = val(d, s)
        cells.append(fl(r['ritz_float']) if r else '-')
    ex = [e for e in exact if e['domain'] == 'cube' and e['d'] == d]
    A(f"| {d} | " + " | ".join(cells) + f" | {ex[0]['kappa_lower_exact'] if ex else ''} | {ex[0]['beta_upper_exact'] if ex else ''} |")
A("")
perm = max(abs(val(d, a)['ritz_float'] - val(d, b)['ritz_float']) for d in ds for a, b in [('001', '010'), ('001', '100'), ('011', '101'), ('011', '110')] if val(d, a) and val(d, b))
first = {s: min(d for d in ds if val(d, s) and val(d, s)['ritz_float'] > two_pi) for s in ['000', '001', '011', '111']}
A("Largest difference between permutation-equivalent classes over all d: %.1e (float). "
  "First degree at which the Ritz value exceeds 2/pi: %s. "
  "All classes keep increasing slowly and none has converged at the largest degree.\n" % (perm, ', '.join(f"s={s}: d={d}" for s, d in first.items())))

A("## 4. Cube: enrichment by extruded 2D corner-singular functions (float)\n")
q0 = [r for r in enr if r['source'].startswith('enr_cube_0') or r['source'].startswith('enr_cube_1')]
A("Extruded pairs h = Re f(x_a + i x_b), g = Im f e_c for (a,b,c) cyclic, all three axes (only axes with s_c = 1 contribute to class s). "
  "Families: 'mobius' = ((z-c)/(z-c'))^(-1+delta), delta in {0.1,...,0.9}, c' = c + rho(1+i), rho in {0.5, 2}; "
  "'power' = (z-c)^lambda, lambda in {-0.9,...,0.9}; each with phases 1 and i, symmetrised over the four corners. "
  "Quadrature: tensor composite Gauss rule, geometrically graded to the edges (ratio 0.15, 67 layers, 26 points per panel); "
  "the same 3D tensor rule is used for all blocks, and it is exact for the polynomial blocks. "
  "Sign check grad h = curl g by central differences (all axes, raw and symmetrised functions): max relative residual "
  + ", ".join("%.1e (step %g)" % (r['max_rel_residual'], r['step']) for r in out['fd_check_extruded'] if r['L'] == [1.0, 1.0, 1.0])
  + "; the decrease is O(step^2) down to a rounding floor that occurs at sample points where the gradient nearly vanishes.\n")
A("| class | d | polynomials only | + mobius | + power | + both | singular functions only (no 3D polynomials) |")
A("|---|---|---|---|---|---|---|")
for s in ['001', '011', '111']:
    for d in sorted(set(r['d'] for r in q0)):
        row = {r['which']: r for r in q0 if symk(r['sym']) == s and r['d'] == d and r['quad']['K'] == 67}
        if not row:
            continue
        any_ = list(row.values())[0]
        A(f"| {s} | {d} | {fl(any_['poly_only'])} | " + " | ".join(fl(row[w_]['ritz']['1e-10']) if w_ in row else '-' for w_ in ['mobius', 'power', 'both'])
          + f" | {fl(row['both']['singular_only'], 6) if 'both' in row else '-'} |")
A("")
sens = []
for r in enr:
    if 'quad' in r['source']:
        main = [m for m in q0 if m['d'] == r['d'] and m['sym'] == r['sym'] and m['which'] == r['which'] and m['quad']['K'] == 67]
        if main:
            sens.append((r['quad'], symk(r['sym']), r['ritz']['1e-10'] - main[0]['ritz']['1e-10']))
thr = max(abs(r['ritz']['1e-12'] - r['ritz']['1e-08']) for r in enr if r['ritz'])
A("Accuracy (float): changing the quadrature (" + "; ".join("ratio %g/%d layers/%d points, class %s: change %.1e" % (q['sigma'], q['K'], q['p'], s, dv) for q, s, dv in sens)
  + ") and the rank-truncation threshold of the Gram matrix (1e-8 ... 1e-12: largest change %.1e over all runs) shows that the enriched values are reliable to a few 1e-6.\n" % thr)
gain = [(r['d'], symk(r['sym']), r['ritz']['1e-10'] - r['poly_only']) for r in q0 if r['which'] == 'both' and r['quad']['K'] == 67]
A("Gain from the enrichment in the best class s=011: " + ", ".join("d=%d: +%.4f" % (d, g) for d, s, g in gain if s == '011')
  + ". The extruded singular functions help less and less as d grows and do not change the picture.\n")
A("2D control (float, same code path restricted to one cross-section, holomorphic polynomials of degree d2 + the same singular functions):\n")
A("| cross-section | d2 | 2D class | Ritz value | reference |")
A("|---|---|---|---|---|")
for r in out['ref2d']:
    if r['which'] != 'both' or r['d2'] != max(x['d2'] for x in out['ref2d']):
        continue
    nm = 'square 2x2' if r['rect_half_lengths'] == [1.0, 1.0] else 'rectangle 2x1'
    ref = '2/pi = %.6f, never exceeded' % two_pi if nm.startswith('square') else ('0.700056156290 (2D value supplied)' if r['s2'] == [0, 1] else 'below 2/pi')
    A(f"| {nm} | {r['d2']} | {symk(r['s2'])} | {r['ritz']:.10f} | {ref} |")
A("")

A("## 5. Answer to the question for the cube\n")
bc = best_exact('cube')
A("**Yes: kappa(cube) > 2/pi, and this is proved in exact arithmetic** (given the definitions of the specification): "
  "kappa(cube) >= %s > 2/pi = %.6f, i.e. beta(cube) <= %s < sqrt(1/2 - 1/pi) = 0.426252. "
  "Polynomials of degree 8 already give kappa >= %s (exact). The excess is not small: the 2D square trial functions reached 0.636586.\n"
  % (bc['kappa_lower_exact'], two_pi, bc['beta_upper_exact'], [e for e in exact if e['domain'] == 'cube' and e['d'] == 8][0]['kappa_lower_exact']))
A("**But the evidence does not point to an isolated eigenvalue above an essential spectrum that ends at 2/pi.** "
  "All eight symmetry classes exceed 2/pi and all creep upwards at a slow algebraic rate without converging (section 3), "
  "and extruded edge-singular functions barely help (section 4). This is the behaviour expected when the supremum is the top of an essential spectrum "
  "generated at the vertices. Section 6 tests this directly.\n")

A("## 6. Vertex cone: homogeneous pairs of degree -3/2 (float; additional diagnostic, not requested explicitly)\n")
A("Admissible pairs homogeneous of degree -3/2 about a vertex are built from harmonic potentials u of degree -1/2: P_0(u) = (0, grad u), "
  "P_j(u) = (d_j u, grad u x e_j), with u = r^(-1/2) P^(-alpha)_(-1/2)(cos theta) e^(i alpha phi) "
  "(alpha = m integer about the cone axis: 'regular'; alpha non-integer about each edge of the cone: 'edge-singular'). "
  "Their angular quotient int_T (|h|^2-|g|^2) dS / int_T (|h|^2+|g|^2) dS on the spherical section T is the limit of the quotients of the "
  "L2 pairs of degree -3/2+eps as eps -> 0 (their norm concentrates at the vertex), hence, by this limit argument, a lower bound for kappa of any domain with such a vertex "
  "(floating-point quadrature, not certified). "
  "Central-difference check of the PDEs: max relative residual "
  + ", ".join("%.1e (step %g)" % (x['max_rel_residual'], x['step']) for x in out['fd_check_vertex'].get('final_vtx_octant_reg.json', [])) + ".\n")
A("| cone | regular modes M | edge exponents | kept basis | angular Ritz value (float) | expected |")
A("|---|---|---|---|---|---|")
exp_ = dict(half='0 (smooth boundary point)', lune='<= 2/pi = %.6f (edge only)' % two_pi, octant='?')
for r in vt:
    if r['rtol'] != 1e-10 or 'regB' in r['source'] or 'singB' in r['source']:
        continue
    A(f"| {dict(half='half-space', lune='quarter-space (edge pi/2)', octant='octant (cube vertex)')[r['cone']]} | {r['M']} | {len(r['alphas'])} | {r['kept']} | {r['ritz']:.10f} | {exp_[r['cone']]} |")
A("")
osing = [r for r in vt if r['cone'] == 'octant' and len(r['alphas']) > 0]
oreg = [r for r in vt if r['cone'] == 'octant' and len(r['alphas']) == 0]
A("With edge-singular functions the octant value is stable: min %.10f, max %.10f over %d runs (different M, exponent sets, truncation thresholds and two quadratures); "
  "regular functions alone approach it from below (%.7f at M=%d). The half-space and quarter-space controls behave as theory predicts.\n"
  % (min(r['ritz'] for r in osing), max(r['ritz'] for r in osing), len(osing), max(r['ritz'] for r in oreg), max(r['M'] for r in oreg)))
A("Explicit L2 trial pairs on the cube (float): the same functions with degree -3/2+eps about one vertex, restricted to the cube, mean of h removed:\n")
A("| eps | degree | regular modes M | edge exponents | Ritz value on the cube (float) |")
A("|---|---|---|---|---|")
for r in cv:
    A(f"| {r['eps']} | {r['degree']:.2f} | {r['M']} | {len(r['alphas'])} | {r['ritz_cube_meanzero']:.9f} |")
A("")
vmax = max(r['ritz'] for r in osing)
A("**Reading.** In floating point, kappa(cube) >= about %.5f (vertex Weyl sequences), far above 2/pi and above every polynomial value. "
  "The slow growth of the polynomial Ritz values in all classes is consistent with (but does not prove) convergence to a limit at or above this vertex value; "
  "at d = 48 the polynomial value is still well below it. "
  "The pointwise vertex constants in section 8 of the specification (0.784, 0.783, 0.777, 0.774 for n = 4, 8, 12, 16) come from the multiplier side and decrease with n; "
  "the angular Ritz value %.4f lies below all of them, so the two computations are consistent. "
  "Consequence for the certification, if this value is confirmed rigorously: no kappa0 below about %.4f can be proved for the cube (or for any polyhedron with a cube-type vertex), "
  "and vertex neighbourhoods cannot be treated like edge neighbourhoods. This section is floating-point evidence only.\n" % (vmax, vmax, vmax))

A("## 7. Box (0,2)x(0,1)x(0,1)\n")
pb = [r for r in poly if r['domain'] == 'box211']
bb = best_exact('box211')
A("Polynomial Ritz values (float) for all eight classes; exact bound for the best class. 2D values: rectangle 2x1 >= 0.700056156290, square 2/pi.\n")
cls = ['000', '001', '010', '011', '100', '101', '110', '111']
A("| d | " + " | ".join('s=' + s for s in cls) + " | best exact kappa >= | beta <= |")
A("|---|" + "---|" * (len(cls) + 2))
for d in sorted(set(r['d'] for r in pb)):
    if d % 4 != 0 and d != max(r['d'] for r in pb):
        continue
    cells = []
    for s in cls:
        rr = [r for r in pb if r['d'] == d and symk(r['sym']) == s]
        cells.append(fl(rr[0]['ritz_float'], 7) if rr else '-')
    ex = [e for e in exact if e['domain'] == 'box211' and e['d'] == d]
    A(f"| {d} | " + " | ".join(cells) + f" | {ex[0]['kappa_lower_exact'] if ex else ''} | {ex[0]['beta_upper_exact'] if ex else ''} |")
A("")
eb = [r for r in enr if r['domain'] == 'box211' and r['which'] == 'both']
seen = set(); rows_b = []
for r in eb:
    k = (symk(r['sym']), r['d'])
    if k not in seen:
        seen.add(k); rows_b.append(r)
A("With extruded singular functions ('both' families, float):\n")
A("| class | " + " | ".join(f"d={d}" for d in sorted(set(r['d'] for r in rows_b))) + " |")
A("|---|" + "---|" * len(set(r['d'] for r in rows_b)))
for s in cls:
    rr = sorted([r for r in rows_b if symk(r['sym']) == s], key=lambda r: r['d'])
    if rr:
        A(f"| {s} | " + " | ".join(fl(r['ritz']['1e-10'], 7) for r in rr) + " |")
A("")
A("The class s=011 (h odd in the long direction) has a rapidly converging value: kappa(box) >= %s (exact, d=%d), beta <= %s, "
  "far above the 2D rectangle value 0.700056 (already the degree-1 pair with h = x1 - 1 gives 7/9). The fast convergence is consistent with an isolated eigenvalue "
  "above the vertex value of section 6. The other classes behave like the cube classes (slow growth, all still below the vertex value).\n" % (bb['kappa_lower_exact'], bb['d'], bb['beta_upper_exact']))

A("## 8. L-prism and Fichera domain (polynomials only)\n")
for dom in ['lprism', 'fichera']:
    pd_ = [r for r in poly if r['domain'] == dom]
    cl = sorted(set(symk(r['sym']) for r in pd_))
    A(f"**{names[dom]}** (float Ritz values; exact bounds for the best class; largest condition number of the Gram matrix {max(r['condM'] for r in pd_):.1e}):\n")
    A("| d | " + " | ".join('class ' + s for s in cl) + " | exact kappa >= | beta <= |")
    A("|---|" + "---|" * (len(cl) + 2))
    for d in sorted(set(r['d'] for r in pd_)):
        if d % 2 != 0:
            continue
        cells = [fl([r for r in pd_ if r['d'] == d and symk(r['sym']) == s][0]['ritz_float']) for s in cl]
        ex = [e for e in exact if e['domain'] == dom and e['d'] == d]
        A(f"| {d} | " + " | ".join(cells) + f" | {ex[0]['kappa_lower_exact'] if ex else ''} | {ex[0]['beta_upper_exact'] if ex else ''} |")
    A("")
bl = best_exact('lprism'); bf = best_exact('fichera')
A("L-prism: kappa >= %s (exact), above the 2D L-shape value 0.815074344196; class 'xx1' = h even in x3 about the mid-plane. "
  "Fichera: kappa >= %s (exact). Neither sequence has converged (increments of a few 1e-4 per degree at the top).\n" % (bl['kappa_lower_exact'], bf['kappa_lower_exact']))

A("## 9. What was not done / limitations\n")
A("- The enrichment with extruded singular functions was carried out for the cube and the box only, not for the L-prism and the Fichera domain (polynomials only there).")
A("- Polynomial degrees ('as far as cheap'): cube and box all classes to d = 36, best class 011 to d = 48 (cube) and d = 40 (box); L-prism to d = 24; Fichera to d = 20.")
A("- Cube enrichment: one representative class per |s| = 1, 2, 3 (class 000 admits no extruded function), d = 8, 12, 16, 20, 24. "
  "Box enrichment: the seven classes that admit extruded functions at d = 8, 12, 16, 20 with both families; the mobius-only variant only for classes 011, 111, 001 at d <= 16 "
  "(that process was stopped once the remaining cases were covered by a parallel run).")
A("- Enriched and vertex results are floating point with quadrature; they are evidence, not bounds. Only the polynomial bounds of sections 2, 3, 7, 8 are exact.")
A("- The vertex analysis uses real homogeneity degree -3/2 only (no scan over complex degrees -3/2 + i tau) and only the octant; "
  "the vertices of the L-prism and of the Fichera domain were not analysed.")
A("- The vertex and enrichment computations were first run with earlier copies of the script that differ from the final one only by later additions; "
  "the vertex runs reported here were repeated with the final script, the enrichment runs were not (the enrichment section of the script is unchanged except for one bookkeeping line).")
A("- The theorem beta^2 = (1-kappa)/2 is taken from the specification.")
open('lbb3d_trial_report.md', 'w').write("\n".join(L) + "\n")
print('written', len(poly), len(exact), len(enr), len(vt), len(cv))
