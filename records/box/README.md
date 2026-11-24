# records/box — box (0,2)x(0,1)^2: Theorem 9.17 and Table 6

Certificate r3: kappa(box) <= 87/100, beta(box) >= 0.25495 (`CERTIFIED` = True). Verifier r3 `lc_cert2.py` sha256 `bccfc5509e0ed0f7…`
(frozen copy in `r3_k87_100/code/code_r3/`; `lc_cert.py` `8f59a488…`, `lc_geom.py` `d4966540…`, `lc_core.py` `9febc673…`). Data `data/box_B20.npz` (`7b37e68b…`).
Wall time 11860 s, peak RSS 11.140756 GB (record).

lambda_up rounded to nine decimals (to nearest; the paper rounds up):

| class | N | lambda_up |
|---|---|---|
| 000 | 244 | 0.058763585 |
| 100 | 246 | 0.058818124 |
| 010 | 265 | 0.123335403 |
| 110 | 265 | 0.121787005 |
| 011 | 286 | 0.968926254 |
| 111 | 289 | 0.260628395 |

r3 is the corrected verifier of the box audit (`r3_k87_100/lbb3d_box_audit.md`): degree-exact quadrature rules (F3), the rigorous threshold
0.856921056806 (F1), and the octant-corner check (F2). It re-certified 87/100 with the six correctors of the original run (same sha256).
The original box run (superseded) is not part of this release.

**Unified verifier on box data.** In principle, the unified verifier (`code/certify`) can reproduce this certificate with the same criterion (Theorem 4.7 with the six box classes).
It derives the same quadrature rule set from the data (PDEG = 4 → rules (1, 2, 3, 4, 5, 8, 9)). The L-prism audit checked its group-generic `ClassData`
to be identical to the box one on B20 (functionals, weights, copy coefficients; N = 244, 246, 265, 265, 286, 289). It differs from r3 in the stale box threshold, the missing octant-corner check and the weaker ball check
(details in `code/certify/README.md`). **The box certificate was not re-run with the unified verifier.** A one-class regression at the weaker kappa0 = 9/10 was run for this release
(class 011, certificate piece parameters, 16 processes; `tests/README.md`). It gave an identical exact build record (1 767 366 pieces, all B_P PD).
The bounds were lambda_up = 0.8038054750964894 (r3) and 0.8038054750964891 (unified), each with its own float corrector (correctors differ at relative 1.9e-13). With the r3 corrector, the unified verifier gave 0.8038054750964893 (1 ulp from r3).

Large files (six correctors 0.58–0.66 GB, Gram matrices): `LARGE_FILES.md`.
