# records/lprism — L-shaped prism: Theorem 9.18 and Table 6

Data `data/lprism_L7.npz` (`d5e75392…`) for all rows. Values from the record files, rounded to nine decimals (to nearest; the paper rounds lambda_up up):

| kappa0 | verifier | lambda_up 0000 / 0001 / 0010 / 0011 | beta >= | record |
|---|---|---|---|---|
| 47/50 | v4 `57ca516513ab97aa` | 0.077468141 / 0.077244165 / 0.957193498 / 0.475133688 | 0.173205 | `k47_50_v4/lbb3d_cert_lprism_k94.json` |
| 93/100 | v4 `57ca516513ab97aa` | 0.075986952 / 0.075792884 / 0.954153639 / 0.476340178 | 0.187082 | `k93_100_v4/lbb3d_cert_lprism_k93.json` |
| 37/40 | v5 `2b8b9d854d5df998` | 0.076857855 / 0.076664915 / 0.982951223 / 0.485093615 | 0.193649 | `k37_40_v5/lbb3d_cert_lprism_k925.json` |

Theorem 9.18 is the row 37/40: kappa <= 37/40, beta >= 0.193649.
Frozen verifiers: v5 in `common/code/` (top level, with the run scripts), v4 in `common/code/v4_used_for_c94_c93/certL/`. For the L7 data (p = 3), v4 and v5 select
the same quadrature rules. A v5 re-verification of class 0010 at 47/50 agreed to 2e-15 (audit `common/lbb3d_lprism_cert_audit.md`, section 5.7).
Self-checks (refusals, PD floors, corrupted correctors, Monte Carlo): `common/selfchecks/`. Hashes of all records: `common/lbb3d_cert_lprism_all.sha256`.
Large files (correctors 0.34–3.45 GB per class, Gram matrices): `LARGE_FILES.md`.
