# tests/ — smoke and regression tests of the unified lower-bound verifier

`test_certify_smoke.py` (pytest). Run it from the repository root in the environment of `code/certify/requirements.txt`:

```
pytest -v tests/                              # fast + medium tests: about 15 min on 8 cores, < 1 GB
pytest -v tests/ -m "not medium and not slow" # fast tests only: about 10 s
LBB_SLOW=1 pytest -v tests/                   # also the slow test: about 2 h on 8 cores
```
`LBB_PROCS` sets the number of worker processes (default min(8, cores)).

| test | what it checks | runtime (8 cores, this release) |
|---|---|---|
| `test_data_sha256sums`, `test_data_hashes_match_certificates` | `data/*.npz` against `data/SHA256SUMS` and against `data_sha256` of the certificate JSONs | < 1 s |
| `test_frozen_code_hashes[...]` (14 certificates) | each frozen verifier in `records/` against `script_sha256` / `modules_sha256` of the certificates it produced | < 1 s |
| `test_maintained_code_is_the_fichera_verifier` | `code/certify/lc_*.py` against the Theorem 9.19 certificate JSON (code and data hashes) | < 1 s |
| `test_beta_values_in_records` | beta of the headline certificates (cube, box, L-prism, Fichera) re-checked in rationals, all classes `lambda_up < 1` | < 1 s |
| `test_threshold_refusal[cube/box/lprism/fichera]` | the verifier refuses kappa0 equal to its supplied lower bound; the message equals the recorded self-check | 0.2–8 s |
| `test_domain_mismatch_is_rejected` | `certify.py --domain` refuses data of another domain | < 1 s |
| `test_cube_pd_refusal_matches_frozen_r6` (medium) | cube n = 16 data, kappa0 = 9/10, coarse pieces (`--lr 0 --lmaxc 0 --lmax 1 --epsc 0.15 --mu 2`): exact data checks pass and the exact PD test refuses (B_P not PD, min eigenvalue -1.356); same refusal, piece count (73 218) and parameters as the frozen cube verifier r6 on the same input (`reference/frozen_r6_cube_n16_k90_coarse.*`) | 268 s |
| `test_lprism_build_coarse` (medium) | L-prism L7, kappa0 = 19/20, coarse pieces: exact data checks pass; same refusal (min eigenvalue -0.3791) and pieces (67 801) as the frozen L-prism verifier v5 (`reference/frozen_v5_lprism_L7_k95_coarse.*`) | 350 s |
| `test_fichera_G2_build_coarse` (medium) | Fichera G2, mode S3 (class S1), kappa0 = 19/20, coarse pieces: exact data checks including S3-equivariance pass; same refusal (min eigenvalue -0.2632) and pieces (81 648) as the reference run (`reference/unified_fichera_G2_S3_k95_coarse.*`; for the Fichera domain the frozen verifier is byte-identical to `code/certify`) | 299 s |
| `test_cube_class110_k90_matches_frozen_r6` (slow, `LBB_SLOW=1`) | complete verification of class 110 on the cube n = 16 data at kappa0 = 9/10 with the certificate piece parameters (`--lr 2 --epsc 0.15 --mu 2`), corrector computed by the run (needs scikit-sparse). It is compared with the frozen r6 verifier (`reference/frozen_r6_cube_n16_k90_c110.json`): identical exact build record and integer counts; floats agree to relative 1e-12 | 6440 s |

The coarse pieces are far too coarse for a certificate (B_P is not PD), so the medium tests exercise the exact data checks, the piece
construction and the exact PD test with its refusal, but not the Gram bound. The Gram bound is exercised by the slow test.

**Results of this release** (local machine, Linux, 8 cores, Python 3.11.18, numpy 2.4.6, scipy 1.17.1, python-flint 0.9.0, scikit-sparse 0.5.1):
`pytest -v tests/`: 26 passed, 1 skipped (the slow test), 925.6 s. `LBB_SLOW=1` run of the slow test: passed, 6439.6 s.

**Server regression (run for this release in a private scratch directory of a shared server, 16 processes per run).** This compares the unified verifier
with the frozen cube verifier r6 and the frozen box verifier r3 at the weak kappa0 = 9/10, one class each, with the certificate piece parameters:

| run | lambda_up | exact build record | correctors (float oracle) | Gram matrices |
|---|---|---|---|---|
| cube n = 16, class 110, `run` with each version's own corrector | r6: 0.5986942903120307, unified: 0.5986942903120305 | identical (1 003 980 pieces) | not bit-identical: the integer coefficients (scale 2^-53) differ by at most 3, relative 5.0e-15 | relative difference <= 4.6e-15 |
| cube n = 16, class 110, unified `certify` with the r6 corrector | 0.5986942903120307 (= r6, bit for bit) | identical | same file | not bit-identical; relative difference <= 2.6e-16 (last-bit summation order) |
| box B20, class 011, `run` with each version's own corrector | r3: 0.8038054750964894, unified: 0.8038054750964891 | identical (1 767 366 pieces) | relative difference 1.9e-13 | relative difference <= 2.5e-14 |
| box B20, class 011, unified `certify` with the r3 corrector | 0.8038054750964893 (r3: 0.8038054750964894; difference 1 ulp) | identical | same file | not bit-identical; relative difference <= 7.9e-15 (Gm), 8.4e-17 (Gr), 4.3e-17 (Gd) |

All runs certify their class (`lambda_up < 1`). A one-class run never prints `CERTIFIED` for the whole domain; this is by design.
The record JSONs of these runs are in `reference/` (`frozen_r6_cube_n16_k90_c110.json` from r6; `server_regression_*.json` from the unified verifier).
The Fichera audit (`records/fichera/common/lbb3d_fichera_cert_audit.md`, section 5.6) reports bit-identical correctors and Gram matrices between
the unified verifier and its direct predecessor, L-prism v5. The versions compared here are the older cube r6 and box r3 verifiers. Their floating-point
summation order differs at the last bit, so only the exact parts are bit-identical; the rigorous bounds agree to rounding level.

The reference JSON files of this release record the data path as `data/<file>`. The path given on the command line was replaced by that
relative path; nothing else was changed.
