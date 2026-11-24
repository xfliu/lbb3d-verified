#!/usr/bin/env python3
"""Collect the round-3 outputs (run directory on ssh:waseda-hpc, copied locally) into lbb3d_trial_r3.json and
lbb3d_trial_r3_certificates.json.  Every number is read from the run outputs; nothing is retyped."""
import json, glob, os, re, sys, hashlib

D = sys.argv[1] if len(sys.argv) > 1 else 'runs'

def timefile(name):
    p = os.path.join(D, name + '.time')
    if not os.path.exists(p):
        return None
    s = open(p, errors='replace').read()
    el = re.search(r'Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)', s)
    rss = re.search(r'Maximum resident set size \(kbytes\): (\d+)', s)
    ex = re.search(r'Exit status: (\d+)', s)
    def secs(t):
        parts = [float(x) for x in t.split(':')]
        v = 0
        for x in parts: v = v * 60 + x
        return v
    return dict(wall_s=secs(el.group(1)) if el else None, peak_rss_gb=int(rss.group(1)) / 1024 ** 2 if rss else None,
                exit_status=int(ex.group(1)) if ex else None)

def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()

out = dict(meta=dict(
    description='Round 3 trial-pair lower bounds for kappa (upper bounds for beta, beta^2=(1-kappa)/2): box (0,2)x(0,1)^2 '
                'and L-prism ((-1,1)^2 minus [0,1)^2) x (0,1).',
    host='ssh:waseda-hpc (all production runs and verifications); local machine only for small tests',
    scripts={os.path.basename(p): sha(p) for p in sorted(glob.glob(os.path.join(D, 'final', '*.py')))},
    labels=dict(exact='exact rational arithmetic, kappa rounded down / beta rounded up to 12 decimals',
                rigorous='exact rational polynomial part + Arb ball enclosures (python-flint acb.integral) for the singular parts; '
                         'lower end point of the ball, rounded down to 12 decimals',
                float='double precision, not certified')),
    previous=dict(box=dict(d=40, kappa_lower='0.856899468588'), lprism=dict(d=24, kappa_lower='0.904417176994')))
certs = []

# polynomial runs
poly = dict(box211=[], lprism=[])
for p in sorted(glob.glob(os.path.join(D, 'box_d*.json')) + glob.glob(os.path.join(D, 'lp_d*.json'))):
    if p.endswith('_certs.json'):
        continue
    name = os.path.basename(p)[:-5]
    J = json.load(open(p))
    for r in J['rows']:
        if 'exact' not in r:
            continue
        poly[J['domain']].append(dict(d=r['d'], sym=r['sym'], dim=r['dim'], ritz_float=r['ritz_float'],
                                      kappa_lower_exact=r['exact']['kappa_lower_exact'],
                                      beta_upper_exact=r['exact']['beta_upper_exact'],
                                      exact_minus_float=r['exact']['quotient_minus_ritz'],
                                      admissible_exact=r['exact']['admissible_exact'], condM=r['condM'],
                                      process=name, **(timefile(name) or {})))
    cp = p.replace('.json', '_certs.json')
    if os.path.exists(cp):
        for c in json.load(open(cp)):
            c['kind'] = 'polynomial'; certs.append(c)
for k in poly:
    poly[k].sort(key=lambda r: r['d'])
out['polynomial_exact'] = poly

# enriched L-prism runs
enr = []
for p in sorted(glob.glob(os.path.join(D, '[Fst][0-9]*.json'))):
    if p.endswith('_certs.json') or 'verify' in p or 'quad' in p:
        continue
    name = os.path.basename(p)[:-5]
    J = json.load(open(p))
    if J.get('kind') != 'lprism_edge_singular':
        continue
    C = json.load(open(p.replace('.json', '_certs.json')))
    tf = timefile(name)
    for r, c in zip(J['rows'], C):
        row = dict(process=name, **{k: r[k] for k in ('d', 'Dsing', 'mu', 'n_poly', 'n_sing', 'ritz_poly_float',
                                                       'ritz_enriched_float', 'ritz_sing_only_float', 'condM', 'rtol',
                                                       'exact_lap', 'exact_pde', 'max_moment_rad', 't_total')})
        if 'cert' in r:
            row.update({('cert_' + k): v for k, v in r['cert'].items() if k != 'refinement_residuals'})
            if c is not None:
                certs.append(dict(kind='lprism_poly_plus_edge_singular', process=name, d=r['d'], Dsing=r['Dsing'],
                                  mu=r['mu'], kappa_lower=r['cert']['kappa_lower'], beta_upper=r['cert']['beta_upper'],
                                  trace=c['trace'], coeffs=c['coeffs']))
        row['process_time'] = tf
        enr.append(row)
out['lprism_enriched'] = enr

for key, pat in (('lprism_verify', 'verify_*.json'), ('lprism_quad_crosscheck', 'quad_*.json'),
                 ('box_edge_float_diagnostic', 'be[0-9].json')):
    rows = []
    for p in sorted(glob.glob(os.path.join(D, pat))):
        rows.append(dict(file=os.path.basename(p), data=json.load(open(p)),
                         process_time=timefile(os.path.basename(p)[:-5])))
    out[key] = rows

pvs = []
for p in sorted(glob.glob(os.path.join(D, 'polyverify_*.json'))):
    pvs += json.load(open(p))
out['polyverify'] = pvs

def best(rows, key):
    rows = [r for r in rows if r.get(key)]
    return max(rows, key=lambda r: r[key]) if rows else None
bb = best(poly['box211'], 'kappa_lower_exact')
bl = best([r for r in enr if 'cert_kappa_lower' in r], 'cert_kappa_lower')
out['headline'] = dict(
    box=dict(kappa_lower=bb['kappa_lower_exact'], beta_upper=bb['beta_upper_exact'], d=bb['d'], kind='exact polynomial'),
    lprism=dict(kappa_lower=bl['cert_kappa_lower'], beta_upper=bl['cert_beta_upper'], d=bl['d'], Dsing=bl['Dsing'],
                kind='rigorous: exact polynomial + Arb-enclosed edge-singular pairs'))
json.dump(out, open('lbb3d_trial_r3.json', 'w'), indent=1)
json.dump(certs, open('lbb3d_trial_r3_certificates.json', 'w'))
print(json.dumps(out['headline'], indent=1))
print(len(certs), 'certificates')
