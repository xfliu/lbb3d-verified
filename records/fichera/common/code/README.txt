Fichera-domain generalisation of the matrix-weight multiplier certifier (lbb3d_cube.tex, Theorem rel / Corollary cor:class).
certF/      verifier modules (lc_core unchanged; lc_cert, lc_cert2, lc_dom, lc_geom, lc_mc changed, every change marked [Fichera generalisation]);
            driver: python certF/lc_cert2.py certify --data <fichera.npz> --kappa0 p/q --classes S1,Q0 --cref 0 --lr 2 --lmaxc 4 --lmax 5 --epsc 0.05 --mu 2 --corr corr_{cls}.npz
lbb3d_fichera_certifier_changes.diff   unified diff against the L-prism v5 modules (base: lbb3d_certify_lprism_code.tgz, lc_cert2 sha256 2b8b9d85...)
design/     float design (not on the proof path): lbbF_design.py (new) + unchanged lbb3d.py v2 and lbb3d_poly.py (imported)
theory/     exact check of the S3 group-algebra identities used in the symmetry reduction
configs/    design configurations and summaries (V*, D*, E*, F*, G*), run scripts of all server runs
