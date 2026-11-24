# records/fichera — Fichera domain (-1,1)^3 \ [0,1]^3: Theorem 9.19, Table 6, `docs/validation.md`

All four certificates were produced by the unified verifier, `lc_cert2.py` sha256 `3be970e4498ee201…`, frozen in `common/code/certF/` and byte-identical to `code/certify/`.
Values below are rounded to nine decimals (to nearest); the paper rounds lambda_up up. They use the classes Q0 (group {I, x<->y}, region F2) and S1 (group S3, region F6). Values from the record files:

| kappa0 | data | lambda_up Q0 / S1 | beta >= | wall (record) | record |
|---|---|---|---|---|---|
| 169/200 | G2 | 0.967969332 / 0.440939564 | 0.278388 | 19121 s | `k169_200/lbb3d_cert_fichera_k845.json` |
| 17/20 | G2 | 0.942551103 / 0.431461533 | 0.273861 | 16678 s | `k17_20/lbb3d_cert_fichera_k85.json` |
| 87/100 | V4 | 0.922347094 / 0.529670790 | 0.25495 | 12109 s | `k87_100/lbb3d_cert_fichera_k87.json` |
| 9/10 | V4 | 0.846601168 / 0.492901956 | 0.223606 | 3119 s | `k9_10/lbb3d_cert_fichera_k90.json` |

Theorem 9.19 is the row 169/200 on data G2 (`data/fichera_G2.npz`, `fa851496…`): kappa <= 169/200, beta >= 0.278388.
The other rows are the weaker certificates of `docs/validation.md` (weaker certificates); V4 is `data/fichera_V4.npz` (`0a7ce2e4…`).
The per-certificate sha256 lists (inputs including correctors, and outputs) are `common/lbb3d_fichera_G2_all.sha256` (169/200, 17/20)
and `common/lbb3d_fichera_k87_all.sha256` (87/100, 9/10). The per-run lists are in `common/selfchecks/`.
Self-checks of `docs/validation.md`: (a) refusals `common/selfchecks/sc_logs/st__*` (G2) and `st4__*` (V4); (b) corrupted correctors
`k85/sc85__corrupt_k85.*`, `sc_logs/sc87__corrupt_k90.*`; (c) Monte Carlo `k845/sc845__mc_*`, `k85/sc85__mc_*`, `sc87__mc_*`;
(d) `common/code/theory/s3_identity_check.py` with output `.out`; (e) regression `sc_logs/reg_*`.
Audit with every change of the Fichera generalisation: `common/lbb3d_fichera_cert_audit.md`; diff: `common/lbb3d_fichera_certifier_changes.diff`.
Large files (correctors 0.12–3.33 GB per class, Gram matrices): `LARGE_FILES.md`.
