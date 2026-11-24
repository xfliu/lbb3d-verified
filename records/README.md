# records/ — certificate records of the lower bounds (cube, box, L-prism, Fichera)

The files here are **byte-identical copies** of the records of the computer-assisted lower bounds for beta in the paper
"Verified two-sided bounds for the inf-sup constant of the divergence on rectangular polyhedra". The records are certificate JSON and logs,
sha256 lists, self-check logs, audits and the frozen verifier of each certificate. Every copied file was checked against the hashes
recorded in the certificate JSONs and sha256 lists (`MANIFEST` of this release; test log). Large files (correctors, Gram matrices)
are not included; they are listed with size and sha256 in `<area>/LARGE_FILES.md`.

Theorem, table and remark numbers refer to the current compiled version of the paper.

| paper result | record | command of the record (paths relative to the repository root; correctors from LARGE_FILES.md) |
|---|---|---|
| Theorem 6.1 (cube: kappa <= 96/125, beta >= 0.340587); Theorem 1.1 (cube part) | records/cube/r6/ (lbb3d_cert_r6_certified.json -> certificates.n32_k768; logs/cert_n32_k768_c{000,100,110,111}.json/.log; logs/combined_all.json -> n32_k768) | `for c in 000 100 110 111: python records/cube/r6/code/lc_cert2.py run --data data/cube_n32_22balls.npz --kappa0 96/125 --classes $c --procs 30 --lr 2 --epsc 0.15 --mu 2 --corr corrN32_768_{cls}.npz --out cert_n32_k768_c$c.json; then python records/cube/r6/code/combine_classes.py HOST cert_n32_k768_c*.json` |
| Table 3, row n=16, 39/50 | records/cube/r5_k39_50/ (logs/cert_k78.json, logs/cert_k78_clean.log, lbb3d_cert_r5_certified.json) | `python records/cube/r5_k39_50/code/lc_cert2.py run --data data/cube_n16_12balls.npz --kappa0 39/50 --procs 30 --classes 000,100,110,111 --lr 2 --epsc 0.15 --mu 2 --corr corrM2_{cls}.npz --out cert_k78.json` |
| Table 3, row n=16, 77/100 | records/cube/r6/logs/cert_k770.json | `python records/cube/r6/code/lc_cert2.py run --data data/cube_n16_12balls.npz --kappa0 77/100 --classes 000,100,110,111 --lr 2 --epsc 0.15 --mu 2 --corr corr770_{cls}.npz` |
| Table 3, row n=16, 769/1000 | records/cube/r6/logs/cert_k769_c*.json, comb_k769.json | `per class: python records/cube/r6/code/lc_cert2.py run --data data/cube_n16_12balls.npz --kappa0 769/1000 --classes <c> --lr 2 --epsc 0.15 --mu 2 --corr corr769_{cls}.npz; combine_classes.py` |
| Table 3, row n=16, 1537/2000 | records/cube/r6/logs/cert_k7685.json (000,100), cert_k7685_c110.json, cert_k7685_c111.json, comb_k7685.json | `as above with --kappa0 1537/2000 --corr corr7685_{cls}.npz` |
| Table 3, row n=16, 7681/10000 | records/cube/r6/logs/sc3_nearfloor_k7681_c*.json, combined_all.json -> n16_k7681 | `per class: python records/cube/r6/code/lc_cert2.py certify --data data/cube_n16_12balls.npz --kappa0 7681/10000 --classes <c> --lr 2 --epsc 0.15 --mu 2 --corr corr7685_{cls}.npz; combine_classes.py` |
| Table 3, row n=32, 1537/2000 | records/cube/r6/logs/cert_n32_k7685_c*.json, comb_n32_k7685.json | `per class: python records/cube/r6/code/lc_cert2.py run --data data/cube_n32_22balls.npz --kappa0 1537/2000 --classes <c> --lr 2 --epsc 0.15 --mu 2 --corr corrN32_7685_{cls}.npz; combine_classes.py` |
| Theorem 9.17, Table 6 (box: kappa <= 87/100, beta >= 0.254950) | records/box/r3_k87_100/ (lbb3d_cert_box_B20_k87_r3.json/.log/.sha256, lbb3d_box_audit.md) | `python records/box/r3_k87_100/code/code_r3/lc_cert2.py run --data data/box_B20.npz --kappa0 87/100 --procs 50 --classes 000,100,010,110,011,111 --lr 2 --epsc 0.15 --mu 2 --corr corr_B20_{cls}.npz` |
| Theorem 9.18, Table 6 row 37/40 (L-prism: kappa <= 37/40, beta >= 0.193649) | records/lprism/k37_40_v5/ | `python records/lprism/common/code/lc_cert2.py certify --data data/lprism_L7.npz --kappa0 37/40 --procs 72 --diag 1 --cref 1 --classes 0000,0001,0010,0011 --lr 3 --lmaxc 4 --lmax 5 --epsc 0.03 --mu 2 --corr corr_c925_{cls}.npz` |
| Table 6 row 93/100 | records/lprism/k93_100_v4/ | `python records/lprism/common/code/v4_used_for_c94_c93/certL/lc_cert2.py run --data data/lprism_L7.npz --kappa0 93/100 --procs 64 --diag 1 --cref 1 --classes 0000,0001,0010,0011 --lr 3 --lmaxc 4 --lmax 5 --epsc 0.03 --mu 2 --corr corr_c93_{cls}.npz` |
| Table 6 row 47/50 | records/lprism/k47_50_v4/ | `python records/lprism/common/code/v4_used_for_c94_c93/certL/lc_cert2.py certify --data data/lprism_L7.npz --kappa0 94/100 --procs 44 --diag 1 --cref 0 --classes 0000,0001,0010,0011 --lr 2 --epsc 0.15 --mu 2 --corr corr_d1c0_{cls}_k94.npz` |
| Theorem 9.19, Table 6 (Fichera: kappa <= 169/200, beta >= 0.278388) | records/fichera/k169_200/ | `python code/certify/certify.py --preset fichera_169_200 --procs 32 --corr corr_c845_{cls}.npz   (= lc_cert2.py certify --data data/fichera_G2.npz --kappa0 169/200 --cref 0 --classes Q0,S1 --lr 2 --lmaxc 4 --lmax 5 --epsc 0.05 --mu 2)` |
| `docs/validation.md` (weaker certificates): Fichera 17/20 (G2) | records/fichera/k17_20/ | `python code/certify/certify.py --preset fichera_17_20 --procs 32 --corr corr_c85_{cls}.npz` |
| `docs/validation.md` (weaker certificates): Fichera 87/100 (V4) | records/fichera/k87_100/ | `python code/certify/certify.py --preset fichera_87_100 --procs 32 --corr corr_c87_{cls}.npz` |
| `docs/validation.md` (weaker certificates): Fichera 9/10 (V4) | records/fichera/k9_10/ | `python code/certify/certify.py --preset fichera_9_10 --procs 32 --corr corr_c90_{cls}.npz` |
| `docs/validation.md` (Fichera validation: refusals, corrupted correctors, Monte Carlo, S3 identities, regression) | records/fichera/common/selfchecks/ (sc_logs/st__*, logs_hpc/st4__*, k85/sc85__*, k845/sc845__*, sc_logs/reg_*), records/fichera/common/code/theory/s3_identity_check.py | `see records/fichera/common/code/configs/*__run.sh (frozen run scripts)` |
| `docs/validation.md` (box validation) | records/box/r3_k87_100/logs/ and lbb3d_box_audit.md | `records/box/r3_k87_100/code/scripts/phase*.sh` |
| `docs/validation.md` (L-prism validation) | records/lprism/common/selfchecks/ and lbb3d_lprism_cert_audit.md | `records/lprism/common/code/run_*.sh` |
| Section 10.6 (`docs/records.md`) (hash records of the computer-assisted statements: lower-bound rows) | data/SHA256SUMS; certificate JSONs (script_sha256, data_sha256) | `pytest -v tests/ -m 'not medium and not slow'` |
| Section 10 (verification steps), Lemma 10.1-10.6 | code/certify/ (lc_cert2.py, lc_cert.py, lc_geom.py, lc_core.py); records/cube/r5_k39_50/lbb3d_cert_r5_audit.md (derivation D1-D8) | `-` |

`HOST` in `combine_classes.py` is a free label that is written into the combined JSON.
The presets of `code/certify/certify.py` reproduce the commands of the certificates (`--show` prints them;
`--verifier frozen` runs the frozen verifier of the record).

**How to check a record.** (1) `sha256sum data/<file>` equals `data_sha256` of the certificate JSON. (2) `sha256sum <frozen code>/lc_*.py`
equals `script_sha256` / `modules_sha256`. (3) The correctors listed in `LARGE_FILES.md` have the `corrector_sha256` of the JSON. (4) Re-run
the command; the build record is exact and reproducible, and the float parts reproduce up to the summation order, which depends on `--procs`.
Steps (1)–(2) are automated in `tests/test_certify_smoke.py`.

**Layout.**
- `cube/r5_k39_50/` – round-5 certificate (39/50): JSON, audit, `logs/` (certificate log, self-checks sc1–sc6, check_global, check_gram), `code/` (frozen verifier and run scripts).
- `cube/r6/` – round-6 certificates (Theorem 6.1 and Table 3 rows 77/100 to 96/125): certified summary JSON, audit, sha256 list, `logs/` (per-class JSON and logs, combined statements, self-checks, environment versions), `code/` (frozen verifier, `combine_classes.py`, `check_global.py`, `check_gram.py`).
- `box/r3_k87_100/` – corrected box certificate r3: JSON, log, sha256, audit, `logs/` (all audit self-checks), `code/code_r3/` (frozen verifier r3), `code/scripts/` (audit harnesses).
- `lprism/k37_40_v5/`, `lprism/k93_100_v4/`, `lprism/k47_50_v4/` – JSON, log and sha256 per certificate; `lprism/common/` – audit, overall sha256 list, `selfchecks/`, `code/` (frozen v5 at top level, frozen v4 in `v4_used_for_c94_c93/certL/`, run scripts, diffs).
- `fichera/k169_200/`, `fichera/k17_20/`, `fichera/k87_100/`, `fichera/k9_10/` – JSON and log per certificate. `fichera/common/` holds the audit, the sha256 lists (`lbb3d_fichera_G2_all.sha256`, `lbb3d_fichera_k87_all.sha256`), the diff of the Fichera generalisation, `selfchecks/` (logs and per-run sha256 lists) and `code/` (frozen verifier `certF/`, run configs, design code, the S3 identity check). `fichera/maintained_vs_frozen_certF.diff` is the diff of `code/certify/` against the frozen `certF/`: only `certify.py` and `combine_classes.py` are added.

**Not reproduced here.** Some self-checks in the box audit (`box/r3_k87_100/logs/A*`, `D*`) ran with the original box verifier
(lc_cert2.py sha256 `652bbde2d1790142…`, superseded by r3; not included). The early L-prism runs `lprism/common/selfchecks/r1`, `r3` ran with
L-prism verifiers v1–v3 (not included). None of them is a certificate used in the paper.

**Public hygiene.** The frozen records are kept byte-identical, so their hashes still match. As a result, 368 of them (logs, run scripts,
sha256 lists, audits, the box audit scripts `check_gram_box.py`, `check_gram_box_r3.py`, `check_quad.py`) still contain the absolute paths
and host labels of the machines where the runs were made (absolute home-directory and mount paths, compute-target names). These paths only document the provenance.
No code in `code/certify/` depends on them. No credentials, tokens or e-mail addresses were found (scan of this release).
