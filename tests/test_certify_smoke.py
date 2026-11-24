"""Smoke tests of the unified lower-bound verifier (code/certify) and of the records (records/, data/).

Fast tests (seconds): hashes of data and code against the certificate JSONs; threshold refusals for all four domains.
Medium tests (each a few minutes on 8 cores, < 2 GB): exact build checks with coarse pieces (cube refusal below the PD limit of
the coarse pieces, compared with the output of the frozen cube verifier r6; L-prism and Fichera G2 build checks).
Slow test (opt-in, LBB_SLOW=1; about 2 h on 8 cores): a complete one-class verification on the cube data at kappa0 = 9/10,
compared number by number with the frozen cube verifier r6.

Run from the repository root:   pytest -v tests/            (fast + medium)
                                LBB_SLOW=1 pytest -v tests/  (also the slow test, about 2 h)
Only the fast ones:             pytest -v tests/ -m "not medium and not slow"
"""
import hashlib, json, os, subprocess, sys
from fractions import Fraction
import pytest

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
CERTIFY = os.path.join(ROOT, 'code', 'certify', 'certify.py')
REF = os.path.join(ROOT, 'tests', 'reference')
PROCS = int(os.environ.get('LBB_PROCS', min(8, os.cpu_count() or 1)))
ENV = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''): h.update(b)
    return h.hexdigest()


def rp(*a): return os.path.join(ROOT, *a)


def load(p): return json.load(open(rp(p)))


def run_certify(tmp_path, args, timeout=900):
    out = str(tmp_path / 'out.json')
    cp = subprocess.run([sys.executable, CERTIFY] + args + ['--procs', str(PROCS), '--out', out], cwd=str(tmp_path), env=ENV,
                        capture_output=True, text=True, timeout=timeout)
    assert os.path.exists(out), 'no output JSON; stderr:\n' + cp.stderr[-3000:]
    return json.load(open(out)), cp.stdout + cp.stderr


# certificate JSON -> (frozen verifier directory, data file)
CERTS = {
    'records/cube/r5_k39_50/logs/cert_k78.json': ('records/cube/r5_k39_50/code', 'data/cube_n16_12balls.npz'),
    'records/cube/r6/logs/cert_k770.json': ('records/cube/r6/code', 'data/cube_n16_12balls.npz'),
    'records/cube/r6/logs/cert_n32_k768_c000.json': ('records/cube/r6/code', 'data/cube_n32_22balls.npz'),
    'records/cube/r6/logs/cert_n32_k768_c100.json': ('records/cube/r6/code', 'data/cube_n32_22balls.npz'),
    'records/cube/r6/logs/cert_n32_k768_c110.json': ('records/cube/r6/code', 'data/cube_n32_22balls.npz'),
    'records/cube/r6/logs/cert_n32_k768_c111.json': ('records/cube/r6/code', 'data/cube_n32_22balls.npz'),
    'records/box/r3_k87_100/lbb3d_cert_box_B20_k87_r3.json': ('records/box/r3_k87_100/code/code_r3', 'data/box_B20.npz'),
    'records/lprism/k37_40_v5/lbb3d_cert_lprism_k925.json': ('records/lprism/common/code', 'data/lprism_L7.npz'),
    'records/lprism/k93_100_v4/lbb3d_cert_lprism_k93.json': ('records/lprism/common/code/v4_used_for_c94_c93/certL', 'data/lprism_L7.npz'),
    'records/lprism/k47_50_v4/lbb3d_cert_lprism_k94.json': ('records/lprism/common/code/v4_used_for_c94_c93/certL', 'data/lprism_L7.npz'),
    'records/fichera/k169_200/lbb3d_cert_fichera_k845.json': ('records/fichera/common/code/certF', 'data/fichera_G2.npz'),
    'records/fichera/k17_20/lbb3d_cert_fichera_k85.json': ('records/fichera/common/code/certF', 'data/fichera_G2.npz'),
    'records/fichera/k87_100/lbb3d_cert_fichera_k87.json': ('records/fichera/common/code/certF', 'data/fichera_V4.npz'),
    'records/fichera/k9_10/lbb3d_cert_fichera_k90.json': ('records/fichera/common/code/certF', 'data/fichera_V4.npz'),
}


# ------------------------------------------------------------------ fast: hashes
def test_data_sha256sums():
    for line in open(rp('data', 'SHA256SUMS')):
        h, fn = line.split()
        assert sha(rp('data', fn)) == h, fn


def test_data_hashes_match_certificates():
    for j, (_, data) in CERTS.items():
        assert load(j)['data_sha256'] == sha(rp(data)), j


@pytest.mark.parametrize('cert', sorted(CERTS))
def test_frozen_code_hashes(cert):
    d = load(cert); code = CERTS[cert][0]
    assert sha(rp(code, 'lc_cert2.py')) == d['script_sha256']
    for m, h in d['modules_sha256'].items():
        assert sha(rp(code, m + '.py')) == h, (cert, m)


def test_maintained_code_is_the_fichera_verifier():
    """code/certify/lc_*.py are byte-identical to the verifier of Theorem 9.21 (records/fichera/k169_200)."""
    d = load('records/fichera/k169_200/lbb3d_cert_fichera_k845.json')
    assert d['CERTIFIED'] is True and d['kappa0'] == '169/200'
    assert sha(rp('code/certify/lc_cert2.py')) == d['script_sha256'] == '3be970e4498ee201cae2da3cc7e9a9fec25c362ee990060c691c3e8e6e8fc97c'
    for m, h in d['modules_sha256'].items():
        assert sha(rp('code/certify', m + '.py')) == h, m
    assert sha(rp('data/fichera_G2.npz')) == d['data_sha256']


def test_beta_values_in_records():
    """beta >= sqrt((1-kappa0)/2) rounded down to 6 digits, re-checked in rationals for the headline certificates."""
    c = load('records/cube/r6/lbb3d_cert_r6_certified.json')['certificates']['n32_k768']
    assert c['kappa0'] == '96/125' and c['CERTIFIED'] and max(c['lambda_up'].values()) < 1
    b = Fraction(c['beta_lower_exact_fraction']); v = (1 - Fraction(c['kappa0'])) / 2
    assert b * b <= v < (b + Fraction(1, 10 ** 6)) ** 2
    for j in ['records/box/r3_k87_100/lbb3d_cert_box_B20_k87_r3.json', 'records/lprism/k37_40_v5/lbb3d_cert_lprism_k925.json',
              'records/fichera/k169_200/lbb3d_cert_fichera_k845.json']:
        d = load(j); assert d['CERTIFIED'] is True
        assert all(v['certified'] and v['lambda_up'] < 1 for v in d['classes'].values())
        k0 = Fraction(d['kappa0']); b = Fraction(d['beta_lower_exact_fraction']); v = (1 - k0) / 2
        assert b * b <= v < (b + Fraction(1, 10 ** 6)) ** 2, j


# ------------------------------------------------------------------ fast: threshold refusals (before any build)
THRESH = [  # (domain, data, kappa0 = the verifier's supplied lower bound, recorded refusal of the same check)
    ('cube', 'data/cube_n16_12balls.npz', '383602280953/500000000000', 'records/cube/r6/logs/sc1_n16_lower.json'),
    ('box', 'data/box_B20.npz', '214224867147/250000000000', 'records/box/r3_k87_100/logs/A1_thr.json'),
    ('lprism', 'data/lprism_L7.npz', '14270859047/15625000000', 'records/lprism/common/selfchecks/st/ref_klow.json'),
    ('fichera', 'data/fichera_G2.npz', '5015336869/6250000000', 'records/fichera/common/selfchecks/sc_logs/st__ref_klow.json'),
]


@pytest.mark.parametrize('domain,data,kappa0,rec', THRESH, ids=[t[0] for t in THRESH])
def test_threshold_refusal(tmp_path, domain, data, kappa0, rec):
    extra = ['--classes', 'S1'] if domain == 'fichera' else []
    d, log = run_certify(tmp_path, ['certify', '--domain', domain, '--data', rp(data), '--kappa0', kappa0, '--corr', 'none_{cls}.npz'] + extra, timeout=300)
    assert d['CERTIFIED'] is False
    assert 'is not above the enclosed lower bound' in d['refused'], d.get('refused')
    assert d['refused'] == load(rec)['refused']          # same message as the recorded self-check


def test_domain_mismatch_is_rejected(tmp_path):
    cp = subprocess.run([sys.executable, CERTIFY, 'build', '--domain', 'fichera', '--data', rp('data/cube_n16_12balls.npz'), '--kappa0', '9/10'],
                        cwd=str(tmp_path), env=ENV, capture_output=True, text=True, timeout=120)
    assert cp.returncode != 0 and "declares domain 'cube'" in cp.stderr


# ------------------------------------------------------------------ medium: exact build checks with coarse pieces
COARSE = ['--lr', '0', '--lmaxc', '0', '--lmax', '1', '--epsc', '0.15', '--mu', '2']


def piece_lines(s):
    return [l.split('] ', 1)[1].rsplit(' (', 1)[0] for l in s.splitlines() if '] pieces:' in l]


@pytest.mark.medium
def test_cube_pd_refusal_matches_frozen_r6(tmp_path):
    """cube n=16 data, kappa0 = 9/10, coarse pieces: B_P is not PD on every piece -> refusal; same output as the frozen r6 verifier."""
    d, log = run_certify(tmp_path, ['build', '--domain', 'cube', '--data', rp('data/cube_n16_12balls.npz'), '--kappa0', '9/10'] + COARSE)
    ref = json.load(open(os.path.join(REF, 'frozen_r6_cube_n16_k90_coarse.json')))
    reflog = open(os.path.join(REF, 'frozen_r6_cube_n16_k90_coarse.log')).read()
    assert ref['script_sha256'] == sha(rp('records/cube/r6/code/lc_cert2.py'))
    assert d['CERTIFIED'] is False and 'is not positive definite' in d['refused']
    assert d['refused'] == ref['refused']
    assert piece_lines(log) and piece_lines(log) == piece_lines(reflog)
    for k in ('data_sha256', 'kappa0', 'RPF', 'psi_mu'): assert d[k] == ref[k]
    for k, v in ref['params'].items(): assert d['params'][k] == v, k


@pytest.mark.medium
def test_lprism_build_coarse(tmp_path):
    """L-prism L7: exact data checks pass; same refusal and pieces as the frozen L-prism verifier v5 (coarse pieces)."""
    d, log = run_certify(tmp_path, ['build', '--domain', 'lprism', '--data', rp('data/lprism_L7.npz'), '--kappa0', '19/20', '--diag', '1', '--cref', '0'] + COARSE)
    ref = json.load(open(os.path.join(REF, 'frozen_v5_lprism_L7_k95_coarse.json')))
    assert ref['script_sha256'] == sha(rp('records/lprism/common/code/lc_cert2.py'))
    assert 'exact data checks passed' in log
    assert d['refused'] == ref['refused'] and d.get('build') == ref.get('build')
    assert piece_lines(log) == piece_lines(open(os.path.join(REF, 'frozen_v5_lprism_L7_k95_coarse.log')).read())


@pytest.mark.medium
def test_fichera_G2_build_coarse(tmp_path):
    """Fichera G2, mode S3 (class S1 on F6): exact data checks incl. S3-equivariance pass; same refusal and pieces as the reference
    run of this release (the frozen Fichera verifier is byte-identical to code/certify, so the reference is also the frozen output)."""
    d, log = run_certify(tmp_path, ['build', '--domain', 'fichera', '--data', rp('data/fichera_G2.npz'), '--kappa0', '19/20', '--classes', 'S1', '--cref', '0'] + COARSE)
    ref = json.load(open(os.path.join(REF, 'unified_fichera_G2_S3_k95_coarse.json')))
    assert 'exact data checks passed' in log
    assert d['refused'] == ref['refused'] and d.get('build') == ref.get('build')
    assert piece_lines(log) == piece_lines(open(os.path.join(REF, 'unified_fichera_G2_S3_k95_coarse.log')).read())


# ------------------------------------------------------------------ slow (opt-in): one complete class against frozen r6
@pytest.mark.slow
@pytest.mark.skipif(os.environ.get('LBB_SLOW') != '1', reason='set LBB_SLOW=1 (about 2 h on 8 cores)')
def test_cube_class110_k90_matches_frozen_r6(tmp_path):
    d, log = run_certify(tmp_path, ['run', '--domain', 'cube', '--data', rp('data/cube_n16_12balls.npz'), '--kappa0', '9/10', '--classes', '110',
                                    '--lr', '2', '--epsc', '0.15', '--mu', '2', '--corr', str(tmp_path / 'corr_{cls}.npz')], timeout=8 * 3600)
    ref = json.load(open(os.path.join(REF, 'frozen_r6_cube_n16_k90_c110.json')))
    assert ref['script_sha256'] == sha(rp('records/cube/r6/code/lc_cert2.py'))
    a, b = d['classes']['110'], ref['classes']['110']
    assert a['certified'] and a['lambda_up'] < 1
    assert d['build'] == ref['build']                      # exact build record (pieces, weights, PD test): identical
    # The floating-point corrector (oracle) of the two versions agrees only to rounding level (relative 5e-15 in the reference run),
    # so the rigorous quantities agree to rounding level as well; integers and flags must agree exactly.
    for k in b:
        if k in ('gram_time_s', 'final_time_s', 'corrector_sha256'): continue
        if isinstance(b[k], float): assert abs(a[k] - b[k]) <= 1e-12 * max(1.0, abs(b[k])), (k, a[k], b[k])
        else: assert a[k] == b[k], k
