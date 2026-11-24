# code/design — floating-point design and SDP code (not on the proof path)

These scripts propose the exact data of the lower-bound certificates (mesh, multiplier, balls and weights). Only the
exact data files (data/ of the Certifier part) and the verifier enter the proofs; this code documents how they were
found. Paper: Section 6 (design of the cube certificate), Appendix B and Table 9 (designs of all four domains).

| file | role | frozen |
|---|---|---|
| lbb3d.py | cube design v2: graded meshes, multiplier SDP (Clarabel), ball selection, float oracle (CHOLMOD) | yes (e0e657d00f9cf830) |
| lbb3d_poly.py | box / L-prism designs (`solve_design3`), imports lbb3d.py | yes (e46deae743a407e4) |
| lbbF_design.py | Fichera design (S3-invariant Kuhn mesh, SDP on the fundamental region), imports both | yes (29a122136a09d574) |
| lbb3d_configs_helpers.tgz | cube design configurations, helper and report scripts, runs tables | yes |
| lbb3d_runs.csv | cube design runs table | yes |
| fichera_configs/ | Fichera design configurations `d*__*.json` and run scripts (designs V1-V6, D, E, F, G; G2 is the design of Theorem 9.19 (kappa0 = 169/200); V4 is the design of the earlier, weaker Fichera certificates 9/10 and 87/100 (17/20 is a weaker certificate on G2)) | yes (members of the Fichera code bundle, sha256 79d52af8...) |
| box_lprism_runs/ | box / L-prism design runs r1-r15 (configs, launch scripts, csv summaries, logs); the design .npz files of that bundle (18.5 MB) are omitted — the certified data are in data/ | yes (members of bundle sha256 9a649a2b...) |

lbb3d.py, lbb3d_poly.py and lbbF_design.py are byte-identical to the copies in the Fichera code bundle.

## How to run

The configurations are JSON files passed to the design drivers (`lbbF_design.py <config.json>`), e.g. the Fichera design G2
(original command line in fichera_configs/d5__run.sh, where the file was named G2.json; it contains server paths):

    cd code/design && python lbbF_design.py fichera_configs/d5__G2.json

Design runs take 15-100 min and up to 40 GB (Fichera audit, Section 3); they are not part of the smoke tests.

## Requirements

requirements.txt: numpy, scipy, clarabel; scikit-sparse (CHOLMOD, needs SuiteSparse) for the float oracle in
lbb3d.py / lbb3d_poly.py. Versions of the certificate hosts: Python 3.11, numpy 2.4.6, scipy 1.17.1,
python-flint 0.9.0, scikit-sparse 0.5.1, clarabel 0.11.1.

## Notes

Frozen files are byte-identical copies of the files that produced the published records (sha256 in the repository MANIFEST). Some of them contain absolute paths of the original compute servers or host labels in comments, default paths or recorded metadata; they are kept unchanged so that their hashes match the records. Paths are irrelevant for re-running: run the scripts from any directory as shown below. The run scripts and logs in fichera_configs/ and box_lprism_runs/ contain server paths.
