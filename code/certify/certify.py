#!/usr/bin/env python3
"""certify.py -- command-line front end of the unified lower-bound verifier (lc_cert2.py and its modules).

The verifier proper is lc_cert2.py with lc_cert.py, lc_core.py, lc_dom.py, lc_geom.py (and lc_mc.py for the
floating-point Monte Carlo plausibility check).  Those modules are byte-identical to the verifier that produced the
Fichera certificates of the paper (lc_cert2.py sha256 3be970e4498ee201...).  This wrapper adds no mathematics:
it checks the domain of the data file, fills in defaults for the class list, optionally takes the arguments of a
paper certificate from a preset, and then calls lc_cert2.main() unchanged (or, with --verifier, a frozen
lc_cert2.py from records/ in a subprocess).  The certificate JSON therefore records the sha256 of lc_cert2.py and
of the modules exactly as in the paper's records.

Examples (paths relative to the repository root):
  python code/certify/certify.py build   --domain cube    --data data/cube_n16_12balls.npz --kappa0 9/10 --lr 0 --lmaxc 0 --lmax 1
  python code/certify/certify.py certify --domain fichera --data data/fichera_G2.npz --kappa0 169/200 \
         --classes Q0,S1 --lr 2 --lmaxc 4 --lmax 5 --epsc 0.05 --mu 2 --cref 0 --corr corr_c845_{cls}.npz --procs 32
  python code/certify/certify.py --preset fichera_169_200 --show      # print the recorded command of a paper certificate
  python code/certify/certify.py --preset fichera_169_200 --procs 32 --corr /path/to/corr_c845_{cls}.npz

Commands (passed to lc_cert2.py): build (exact data checks + pieces + exact PD test of B_P, no Gram), oracle
(floating-point corrector; needs scikit-sparse/CHOLMOD), certify (rigorous Gram bound with given corrector files),
run (oracle where a corrector file is missing, then certify).
"""
import os, sys, shlex, subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..'))

DOMAINS = ('cube', 'box', 'lprism', 'fichera')
DEFAULT_CLASSES = {'cube': '000,100,110,111', 'box': '000,100,010,110,011,111',
                   'lprism': '0000,0001,0010,0011', 'fichera': 'Q0,S1'}

# Recorded arguments of the certificates of the paper (from the certificate JSON 'params' fields and run scripts in records/).
# 'verifier' is the frozen verifier directory that produced the record; 'corr' is the corrector file pattern of the record
# (correctors are large files, see records/<area>/LARGE_FILES.md).
PRESETS = {
    'cube_39_50':      dict(domain='cube', cmd='run', data='data/cube_n16_12balls.npz', kappa0='39/50', classes='000,100,110,111',
                            args='--lr 2 --epsc 0.15 --mu 2', corr='corrM2_{cls}.npz', verifier='records/cube/r5_k39_50/code',
                            paper='Table 3, row n=16, 39/50'),
    'cube_96_125':     dict(domain='cube', cmd='run', data='data/cube_n32_22balls.npz', kappa0='96/125', classes='000,100,110,111',
                            args='--lr 2 --epsc 0.15 --mu 2', corr='corrN32_768_{cls}.npz', verifier='records/cube/r6/code',
                            paper='Theorem 6.1; Table 3, row n=32, 96/125 (recorded as one process per class + combine_classes.py)'),
    'box_87_100':      dict(domain='box', cmd='run', data='data/box_B20.npz', kappa0='87/100', classes='000,100,010,110,011,111',
                            args='--lr 2 --epsc 0.15 --mu 2', corr='corr_B20_{cls}.npz', verifier='records/box/r3_k87_100/code/code_r3',
                            paper='Theorem 9.17, Table 6'),
    'lprism_37_40':    dict(domain='lprism', cmd='certify', data='data/lprism_L7.npz', kappa0='37/40', classes='0000,0001,0010,0011',
                            args='--diag 1 --cref 1 --lr 3 --lmaxc 4 --lmax 5 --epsc 0.03 --mu 2', corr='corr_c925_{cls}.npz',
                            verifier='records/lprism/common/code', paper='Theorem 9.18, Table 6 row 37/40'),
    'lprism_93_100':   dict(domain='lprism', cmd='run', data='data/lprism_L7.npz', kappa0='93/100', classes='0000,0001,0010,0011',
                            args='--diag 1 --cref 1 --lr 3 --lmaxc 4 --lmax 5 --epsc 0.03 --mu 2', corr='corr_c93_{cls}.npz',
                            verifier='records/lprism/common/code/v4_used_for_c94_c93/certL', paper='Table 6 row 93/100'),
    'lprism_47_50':    dict(domain='lprism', cmd='certify', data='data/lprism_L7.npz', kappa0='94/100', classes='0000,0001,0010,0011',
                            args='--diag 1 --cref 0 --lr 2 --epsc 0.15 --mu 2', corr='corr_d1c0_{cls}_k94.npz',
                            verifier='records/lprism/common/code/v4_used_for_c94_c93/certL', paper='Table 6 row 47/50'),
    'fichera_169_200': dict(domain='fichera', cmd='certify', data='data/fichera_G2.npz', kappa0='169/200', classes='Q0,S1',
                            args='--cref 0 --lr 2 --lmaxc 4 --lmax 5 --epsc 0.05 --mu 2', corr='corr_c845_{cls}.npz',
                            verifier='code/certify', paper='Theorem 9.19, Table 6'),
    'fichera_17_20':   dict(domain='fichera', cmd='certify', data='data/fichera_G2.npz', kappa0='17/20', classes='S1,Q0',
                            args='--cref 0 --lr 2 --lmaxc 4 --lmax 5 --epsc 0.05 --mu 2', corr='corr_c85_{cls}.npz',
                            verifier='code/certify', paper='weaker certificate, docs/validation.md'),
    'fichera_87_100':  dict(domain='fichera', cmd='certify', data='data/fichera_V4.npz', kappa0='87/100', classes='S1,Q0',
                            args='--cref 0 --lr 2 --lmaxc 4 --lmax 5 --epsc 0.05 --mu 2', corr='corr_c87_{cls}.npz',
                            verifier='code/certify', paper='weaker certificate, docs/validation.md'),
    'fichera_9_10':    dict(domain='fichera', cmd='certify', data='data/fichera_V4.npz', kappa0='9/10', classes='S1,Q0',
                            args='--cref 0 --lr 2 --lmaxc 3 --lmax 4 --epsc 0.15 --mu 2', corr='corr_c90_{cls}.npz',
                            verifier='code/certify', paper='weaker certificate, docs/validation.md'),
}


def data_domain(path):
    import numpy as np
    with np.load(path, allow_pickle=True) as z:
        return str(z['domain']) if 'domain' in z.files else 'cube'


def opt_value(argv, name):
    """value of --name in argv (forms '--name v' and '--name=v'), else None"""
    for i, a in enumerate(argv):
        if a == name and i + 1 < len(argv): return argv[i + 1]
        if a.startswith(name + '='): return a.split('=', 1)[1]
    return None


def drop_opt(argv, name):
    out, skip = [], False
    for i, a in enumerate(argv):
        if skip: skip = False; continue
        if a == name: skip = True; continue
        if a.startswith(name + '='): continue
        out.append(a)
    return out


def usage():
    print(__doc__)
    print('Wrapper options: --domain {%s}  --preset NAME  --show  --verifier DIR|frozen  -h/--help' % ','.join(DOMAINS))
    print('All other options are those of lc_cert2.py: --data --kappa0 --classes --corr --out --procs --corrupt --lr --lmax --lmaxc')
    print('  --epsb --epsc --rholm --dip --mu --diag --pdtest --cref --maxtets')
    print('Presets: ' + ', '.join(sorted(PRESETS)))


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv or argv[0] in ('-h', '--help'):
        usage(); return 0
    preset = opt_value(argv, '--preset'); argv = drop_opt(argv, '--preset')
    show = '--show' in argv; argv = [a for a in argv if a != '--show']
    domain = opt_value(argv, '--domain'); argv = drop_opt(argv, '--domain')
    verifier = opt_value(argv, '--verifier'); argv = drop_opt(argv, '--verifier')
    if preset is not None:
        if preset not in PRESETS: sys.exit('unknown preset %r; known: %s' % (preset, ', '.join(sorted(PRESETS))))
        p = PRESETS[preset]
        base = [p['cmd'], '--data', os.path.join(ROOT, p['data']), '--kappa0', p['kappa0'], '--classes', p['classes'], '--corr', p['corr']] + shlex.split(p['args'])
        # explicit user options override the preset (argparse keeps the last occurrence)
        if argv and not argv[0].startswith('-'): base[0] = argv.pop(0)
        argv = base + argv
        domain = domain or p['domain']
        if verifier == 'frozen': verifier = p['verifier']
        if show:
            print('# %s  (%s)\n# recorded verifier: %s' % (preset, p['paper'], p['verifier']))
            disp = [p['data'] if a == os.path.join(ROOT, p['data']) else a for a in argv]   # show paths relative to the repository root
            print('python code/certify/certify.py ' + ' '.join(shlex.quote(a) for a in [disp[0], '--domain', domain] + disp[1:]))
            return 0
    if not argv or argv[0].startswith('-'): sys.exit('first argument must be the command: build, oracle, certify or run')
    data = opt_value(argv, '--data')
    if data is None or opt_value(argv, '--kappa0') is None: sys.exit('--data and --kappa0 are required')
    if not os.path.exists(data): sys.exit('data file not found: %s' % data)
    dd = data_domain(data)
    if domain is not None:
        if domain not in DOMAINS: sys.exit('--domain must be one of %s' % ', '.join(DOMAINS))
        if dd != domain: sys.exit('data file %s declares domain %r, not %r' % (data, dd, domain))
    if opt_value(argv, '--classes') is None: argv += ['--classes', DEFAULT_CLASSES[dd]]
    if verifier in (None, '', 'maintained', HERE):
        sys.path.insert(0, HERE)
        import lc_cert2
        sys.argv = [lc_cert2.__file__] + argv
        lc_cert2.main()
        return 0
    vdir = verifier if os.path.isabs(verifier) else os.path.join(ROOT, verifier)
    script = os.path.join(vdir, 'lc_cert2.py')
    if not os.path.exists(script): sys.exit('no lc_cert2.py in %s' % vdir)
    return subprocess.call([sys.executable, script] + argv)


if __name__ == '__main__':
    sys.exit(main())
