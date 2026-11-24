"""TEST HARNESS ONLY (never used for a certificate): runs the unmodified certifier lc_cert2.main() from CODE_DIR with the
refusal threshold of the domain 'box' replaced by TEST_KL (exact fraction), so that the exact B_P positive-definiteness
check can be exercised below the supplied lower bound.  Any run through this wrapper is labelled TEST in its log."""
import sys, os
from fractions import Fraction as Fr
code = os.environ['CODE_DIR']; sys.path.insert(0, code)
import lc_cert as L1
kl = Fr(os.environ['TEST_KL']); L1.KAPPA_LOWER_BY_DOMAIN['box'] = kl
print('[TEST HARNESS] box refusal threshold replaced by %s (code %s)' % (kl, code), flush=True)
import lc_cert2
assert lc_cert2.L1 is L1
sys.argv[0] = os.path.join(code, 'lc_cert2.py')
lc_cert2.main()
