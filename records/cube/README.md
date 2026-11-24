# records/cube — cube (-1,1)^3: Theorem 6.1 and Table 3

All rows are certified with the same verifier, `lc_cert2.py` sha256 `b3bbdff5d54ac8a9…`; its modules are identical in `r5_k39_50/code/` and `r6/code/`.
The data are `data/cube_n16_12balls.npz` (n = 16, 12 balls, `102a1ae1…`) and `data/cube_n32_22balls.npz` (n = 32, 22 balls, `f1ff217a…`).
Values from the record files (lambda_up to 6 decimals; the paper rounds up to 4 decimals):

| n | kappa0 | lambda_up 000 / 100 / 110 / 111 | pieces | beta >= | record |
|---|---|---|---|---|---|
| 16 | 39/50 | 0.478680 / 0.616826 / 0.798994 / 0.585945 | 1,635,660 | 0.331662 | `r5_k39_50/logs/cert_k78.json` |
| 16 | 77/100 | 0.532171 / 0.670409 / 0.852326 / 0.634270 | 3,204,276 | 0.339116 | `r6/logs/cert_k770.json` (combined: `r6/logs/combined_all.json` → `n16_k770`) |
| 16 | 769/1000 | 0.541777 / 0.679638 / 0.861149 / 0.641542 | 3,373,788 | 0.339852 | `r6/logs/cert_k769_c*.json, comb_k769.json` (combined: `r6/logs/combined_all.json` → `n16_k769`) |
| 16 | 1537/2000 | 0.549090 / 0.686248 / 0.867190 / 0.645612 | 3,464,214 | 0.34022 | `r6/logs/cert_k7685*.json, comb_k7685.json` (combined: `r6/logs/combined_all.json` → `n16_k7685`) |
| 16 | 7681/10000 | 0.579795 / 0.711870 / 0.888735 / 0.659697 | 3,653,046 | 0.340514 | `r6/logs/sc3_nearfloor_k7681_c*.json` (combined: `r6/logs/combined_all.json` → `n16_k7681`) |
| 32 | 1537/2000 | 0.672943 / 0.762010 / 0.903264 / 0.635566 | 4,371,174 | 0.34022 | `r6/logs/cert_n32_k7685_c*.json, comb_n32_k7685.json` (combined: `r6/logs/combined_all.json` → `n32_k7685`) |
| 32 | 96/125 | 0.691571 / 0.779146 / 0.918489 / 0.646376 | 4,484,238 | 0.340587 | `r6/logs/cert_n32_k768_c*.json` (combined: `r6/logs/combined_all.json` → `n32_k768`) |

The row 96/125 (n = 32) is Theorem 6.1: kappa(cube) <= 96/125, beta(cube) >= 0.340587.
The 7681/10000 row comes from the near-floor self-check sc3 of round 6 (four per-class `certify` runs with the 1537/2000 correctors, combined in `combined_all.json`).
The round-6 classes ran in separate processes (except n = 16, 77/100). The statement for the whole domain is made by `r6/code/combine_classes.py`, which
requires all four classes certified with identical code, data and parameters.

Self-checks: refusals at the enclosed lower bound and below the PD floor, corrupted correctors, `check_gram`, `check_global` (Monte Carlo).
They are in `r5_k39_50/logs/` (sc1–sc6) and `r6/logs/` (sc1–sc4, sc6); see the audits `lbb3d_cert_r5_audit.md` (with the derivation D1–D8 of what the verifier proves) and `lbb3d_cert_r6_audit.md`.
Large files (correctors 0.24–1.18 GB per class, Gram matrices): `LARGE_FILES.md`.
Runtime (records): n = 32 per class about 5 h and 45 GB per run (e.g. class 000 at 96/125: 5:03:49, 45.0 GB); n = 16 four classes in one run, 39/50: 4376 s.
