"""TEST HARNESS ONLY (never used for a certificate): runs lc_cert2.main() from CODE_DIR with the Gram integration restricted to every
SUBSET_STRIDE-th tetrahedron (of the certifier's own work-sorted order).  Every per-piece integrand of the certified bound is positive
semidefinite (M - lam psi u u^T >= C'^-1 > 0, exact rules; the rim and Young terms are PSD), so the subset Gram matrix is <= the full one in
the Loewner order: lambda_max(subset) > 1 implies that the full run cannot certify.  Used only for the corrupted-corrector test."""
import sys, os
code = os.environ['CODE_DIR']; sys.path.insert(0, code)
import lc_cert2 as B
k = int(os.environ['SUBSET_STRIDE']); _orig = B.tet_order
B.tet_order = lambda D, P: _orig(D, P)[::k]
print('[TEST HARNESS] Gram restricted to every %d-th tetrahedron (code %s)' % (k, code), flush=True)
sys.argv[0] = os.path.join(code, 'lc_cert2.py')
B.main()
