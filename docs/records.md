# Records and supplementary documents

This page belongs to the paper *Verified two-sided bounds for the inf-sup constant of the divergence on rectangular polyhedra* (X. Liu). The paper refers to the computer-assisted data by the labels **R1–R12** (records) and **D1–D10** (supplementary documents) defined here (paper, Section 10.5). Theorem and table numbers are those of the submitted version.

Paths are relative to the repository root. The hash column gives the first 16 hexadecimal digits of the SHA-256 of the file. Full hashes of every file in `records/` and `data/` are in [`records/INDEX.sha256`](../records/INDEX.sha256). The corrector files and Gram matrices are too large for the repository; their hashes are in `records/<area>/LARGE_FILES.md` and in the certificate JSON files.

## Records of the computer-assisted statements

| record | statement in the paper | file | role | SHA-256 (first 16) |
|---|---|---|---|---|
| **R1** | Proposition 5.4, Table 1; Proposition 9.15 (polynomial trial pairs: cube, L-prism $d=24$, Fichera $d=20$) | [`records/trial/polynomial_r2/lbb3d_trial_certificates.json`](../records/trial/polynomial_r2/lbb3d_trial_certificates.json) | data / result | `8e453ab3e2c797c7` |
|  |  | [`code/trial/lbb3d_trial.py`](../code/trial/lbb3d_trial.py) | verifier | `de93f32cc4334028` |
| **R2** | Propositions 9.5, 9.10 (box $d=64$, L-prism $36^\ast$) | [`records/trial/polynomial_r3/lbb3d_trial_r3_certificates.json`](../records/trial/polynomial_r3/lbb3d_trial_r3_certificates.json) | data / result | `629375fd9ee7de3c` |
|  |  | [`code/trial/lbb3d_lprism_sing.py`](../code/trial/lbb3d_lprism_sing.py) | verifier | `4397201b15779f92` |
| **R3** | Theorem 5.9 (vertex-singular space V6, $\epsilon=10^{-12}$) | [`records/trial/vertex_singular/server_runs/final_enc_eps12.json`](../records/trial/vertex_singular/server_runs/final_enc_eps12.json) | data / result | `c8b93f553773d4ca` |
|  |  | [`code/trial/lbb3d_vertex_enclosed.py`](../code/trial/lbb3d_vertex_enclosed.py) | verifier | `2ea1f7e8192cd5c8` |
| **R4** | vertex-singular spaces V1–V7, $\epsilon=10^{-9}$ (document D4) | [`records/trial/vertex_singular/server_runs/final_enc_main.json`](../records/trial/vertex_singular/server_runs/final_enc_main.json) | data / result | `e8a8b13fc7f1873f` |
| **R5** | Theorem 6.1, Table 3 (cube, $n=32$, $\kappa_0=96/125$) | [`data/cube_n32_22balls.npz`](../data/cube_n32_22balls.npz) | data / result | `f1ff217aae1403f9` |
|  |  | [`records/cube/r6/code/lc_cert2.py`](../records/cube/r6/code/lc_cert2.py) | verifier | `b3bbdff5d54ac8a9` |
| **R6** | Table 3 (cube, $n=16$); all runs in `records/cube/` | [`data/cube_n16_12balls.npz`](../data/cube_n16_12balls.npz) | data / result | `102a1ae10feeaa95` |
|  |  | [`records/cube/r5_k39_50/code/lc_cert2.py`](../records/cube/r5_k39_50/code/lc_cert2.py) | verifier | `b3bbdff5d54ac8a9` |
| **R7** | Lemma 7.6 (essential spectrum, space V9) | [`records/ess/lbb3d_ess_results.json`](../records/ess/lbb3d_ess_results.json) | data / result | `e84bcce447539a30` |
|  |  | [`code/ess/lbb3d_ess_enclosure.py`](../code/ess/lbb3d_ess_enclosure.py) | verifier | `82e2136a654e6cbe` |
| **R8** | Theorem 8.3 (vertex multipliers, $n=64,128,384$) | [`records/vertex/exact/lbb3d_vertex_exact.json`](../records/vertex/exact/lbb3d_vertex_exact.json) | data / result | `0ec4937bd6ba0acd` |
|  |  | [`code/vertex/lbb3d_vertex_exact.py`](../code/vertex/lbb3d_vertex_exact.py) | verifier | `44eec18abda6b1a6` |
| **R9** | Theorem 9.17 (box, $\kappa_0=87/100$) | [`data/box_B20.npz`](../data/box_B20.npz) | data / result | `7b37e68b1a93106e` |
|  |  | [`records/box/r3_k87_100/code/code_r3/lc_cert2.py`](../records/box/r3_k87_100/code/code_r3/lc_cert2.py) | verifier | `bccfc5509e0ed0f7` |
| **R10** | Theorem 9.18, Table 6 (L-shaped prism, $\kappa_0=37/40$; other rows in `records/lprism/`) | [`data/lprism_L7.npz`](../data/lprism_L7.npz) | data / result | `d5e75392f88f925f` |
|  |  | [`records/lprism/common/code/lc_cert2.py`](../records/lprism/common/code/lc_cert2.py) | verifier | `2b8b9d854d5df998` |
| **R11** | Theorem 9.19, Table 6 (Fichera domain, $\kappa_0=169/200$) | [`data/fichera_G2.npz`](../data/fichera_G2.npz) | data / result | `fa851496b59c104c` |
|  |  | [`code/certify/lc_cert2.py`](../code/certify/lc_cert2.py) | verifier | `3be970e4498ee201` |
| **R12** | Section 10.6 (Lean 4 / Mathlib checks; projects in `lean/`) | [`records/lean/VALIDATION_REPORT.md`](../records/lean/VALIDATION_REPORT.md) | data / result | `2f70acd8cc20a1c4` |

Each record directory also contains the command line, the full output with all per-class bounds, the logs, the software versions, the self-checks and the frozen verifier; see [`records/README.md`](../records/README.md) for the command that reproduces each record.

## Supplementary documents

| document | file | content |
|---|---|---|
| **D1** | [`docs/notation.md`](notation.md) | table of notation |
| **D2** | [`docs/proofs_literature.md`](proofs_literature.md) | proofs of published results cited in the paper |
| **D3** | [`docs/notes.md`](notes.md) | remarks moved from the paper |
| **D4** | [`docs/upper_bounds.md`](upper_bounds.md) | cube: trial spaces and all vertex-singular enclosures |
| **D5** | [`docs/vertex.md`](vertex.md) | floating-point vertex study, $U$ versus $n$, convergence figure |
| **D6** | [`docs/upper_bounds_polyhedra.md`](upper_bounds_polyhedra.md) | upper-bound sequences for the box, L-prism and Fichera domain |
| **D7** | [`docs/designs.md`](designs.md) | designs of the certificates |
| **D8** | [`docs/validation.md`](validation.md) | validation runs (refusals, corrupted correctors, Monte Carlo, regression, weaker certificates); not part of the proofs |
| **D9** | [`docs/face_integrals.md`](face_integrals.md) | face integrals of vertex-singular pairs |
| **D10** | [`docs/trust_base.md`](trust_base.md) | trust base of every numbered result |
