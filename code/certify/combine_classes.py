"""combine per-class certificate JSONs (one process per symmetry class) into one statement.
   A statement kappa(cube) <= kappa0 is made only if: all four classes 000,100,110,111 are present, each with certified = true and
   lambda_up < 1, no corruption, and all runs agree on script/module hashes, data hash, kappa0 and all parameters, and every exact
   build check passed (mesh tiling, multiplier, harmonic basis, balls, red refinement, B_P positive definite)."""
import json, sys, math
from fractions import Fraction as F
def combine(files, host):
    R = [json.load(open(f)) for f in files]
    key = lambda r: (r['script_sha256'], json.dumps(r['modules_sha256'], sort_keys=True), r['data_sha256'], r['kappa0'], json.dumps(r['params'], sort_keys=True), r['RPF'], r['psi_mu'], r['corrupt'])
    errs = []
    if len(set(key(r) for r in R)) != 1: errs.append('runs disagree on code/data/kappa0/parameters')
    cls = {}
    for r in R:
        for c, v in r.get('classes', {}).items(): cls[c] = v
        b = r.get('build', {})
        if not (b.get('mesh', {}).get('tiling') and b.get('multiplier', {}).get('m_zero_on_faces_x=1') and b.get('multiplier', {}).get('m_normal_component_zero_on_symmetry_planes')
                and b.get('harmonic', {}).get('all') and b.get('balls', {}).get('all') and b.get('red_refinement_tiling') and b.get('weights', {}).get('all_pd')):
            errs.append('exact build checks not all passed in ' + str(r.get('classes', {}).keys()))
        if 'refused' in r: errs.append('refused: ' + r['refused'])
    for c in ('000', '100', '110', '111'):
        if c not in cls: errs.append('class %s missing' % c)
        elif not (cls[c]['certified'] and cls[c]['lambda_up'] < 1): errs.append('class %s not certified' % c)
    if R[0]['corrupt'] != 0.0: errs.append('corrupted run')
    k0 = F(R[0]['kappa0']); ok = not errs
    out = dict(kappa0=R[0]['kappa0'], CERTIFIED=ok, errors=errs, host=host, data_sha256=R[0]['data_sha256'], script_sha256=R[0]['script_sha256'], modules_sha256=R[0]['modules_sha256'],
               params=R[0]['params'], psi_mu=R[0]['psi_mu'], RPF=R[0]['RPF'], build=R[0]['build'],
               per_class={c: cls[c] for c in sorted(cls)}, wall_s_per_run={f: r.get('wall_s') for f, r in zip(files, R)}, peak_rss_gb_per_run={f: r.get('peak_rss_gb') for f, r in zip(files, R)})
    if ok:
        v = (1 - k0) / 2; k = math.isqrt(int(v * 10 ** 12))
        while F(k + 1, 10 ** 6) ** 2 <= v: k += 1
        while F(k, 10 ** 6) ** 2 > v: k -= 1
        out['beta_lower_rounded_down'] = k / 10 ** 6; out['beta_lower_exact_fraction'] = '%d/1000000' % k
    return out
if __name__ == '__main__':
    print(json.dumps(combine(sys.argv[2:], sys.argv[1]), indent=1))
