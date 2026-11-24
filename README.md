# lbb3d-verified

Code, exact data and certificate records for the paper

> Xuefeng Liu, **Verified two-sided bounds for the inf-sup constant of the divergence on rectangular polyhedra**, submitted to *Mathematics of Computation* (2026).

The inf-sup (Ladyzhenskaya–Babuška–Brezzi) constant $\beta(\Omega)$ of the divergence is bounded from both sides on four polyhedra.

- **Lower bounds** come from a certificate. It uses the Friedrichs–Velte formulation $\beta^2=(1-\kappa)/2$, a multiplier identity, a matrix weight near the boundary and Taylor functionals on balls. The criterion is checked in exact rational and Arb ball arithmetic.
- **Upper bounds** come from polynomial, edge-singular and vertex-singular trial pairs whose Rayleigh quotients are enclosed rigorously.

| domain | $\kappa_0$ | $\beta \ge$ | $\beta \le$ | paper |
|---|---|---|---|---|
| cube $(-1,1)^3$ | 96/125 | 0.340587 | 0.3411711 | Thm 1.1, Thm 5.8, Thm 6.1 |
| box $(0,2)\times(0,1)^2$ | 87/100 | 0.254950 | 0.267469 | Prop 9.5, Thm 9.17 |
| L-shaped prism $((-1,1)^2\setminus[0,1)^2)\times(0,1)$ | 37/40 | 0.193649 | 0.208165 | Prop 9.10, Thm 9.18 |
| Fichera domain $(-1,1)^3\setminus[0,1]^3$ | 169/200 | 0.278388 | 0.314282 | Prop 9.15, Thm 9.19 |

Every convex rectangular vertex produces essential spectrum of the Cosserat operator at or below $0.116397718977$ (Lemma 7.6, Corollaries 7.7–7.8). Theorem, table and section numbers refer to the submitted version of the paper (44 pages).

## Contents

| directory | content |
|---|---|
| `code/certify/` | Unified lower-bound verifier: one code base for the cube, box, L-prism and Fichera domain, with a CLI (`certify.py`) and presets for every certificate in the paper. See `code/certify/README.md`. |
| `code/trial/` | Upper bounds: polynomial trial pairs (exact rational quotients), L-prism edge-singular pairs, vertex-singular pairs enclosed in ball arithmetic. |
| `code/ess/` | Enclosures of the limit quotients that bound the essential spectrum (Lemma 7.6). |
| `code/vertex/` | Exact verification of conical multipliers at the cube vertex (Theorem 8.3) and the floating-point SDP study. |
| `code/design/` | Floating-point design and SDP code that produced the certificate data. It is not on the proof path. |
| `code/figures/` | Script and data for the vertex-convergence figure (`docs/vertex.md`). |
| `data/` | Exact input data of the certificates (`.npz`; integers and dyadic rationals), checked by `data/SHA256SUMS`. |
| `records/` | Byte-identical certificate records: JSON, logs, SHA-256 lists, audits, self-checks and the **frozen verifier** of each certificate. `records/INDEX.sha256` holds the SHA-256 of every file in `records/` and `data/`. |
| `lean/` | Lean 4 / Mathlib projects that check the decimal steps, the cube polynomial pairs and the reliability statement (Section 10.7). |
| `docs/` | Material that accompanies the paper: designs, validation runs, convergence tables, proofs of published results, notation, record and trust-base tables. See `docs/README.md`. |
| `tests/` | Quick tests (`pytest`). |

## Quick start

```bash
conda create -n lbb3d -c conda-forge python=3.11 numpy=2.4.6 scipy=1.17.1 python-flint=0.9.0 scikit-sparse=0.5.1 mpmath pytest
conda activate lbb3d
pytest -v tests/ -m "not medium and not slow"   # hashes, frozen code, beta re-check, refusals: ~10 s
pytest -v tests/                                 # + build/refusal tests on cube, L-prism, Fichera data: ~15 min on 8 cores
LBB3D_PROCS=8 pytest -v tests/test_upper_smoke.py   # upper-bound, ess, vertex smoke tests: ~2.5 min
```

scikit-sparse (CHOLMOD) is only needed to *compute* correctors in floating point. The rigorous verification (`build`, `certify`) does not use it.

## Reproducing the results

| paper result | where | command (from the repository root) |
|---|---|---|
| Thm 6.1, Table 3 (cube, $\kappa\le 96/125$) | `records/cube/r6/` | see `records/README.md` (per class `lc_cert2.py run … --corr corrN32_768_{cls}.npz`, then `combine_classes.py`) |
| Thm 9.17 (box, 87/100) | `records/box/r3_k87_100/` | `python code/certify/certify.py --preset box_87_100 --verifier frozen --corr corr_B20_{cls}.npz` |
| Thm 9.18, Table 6 (L-prism, 37/40) | `records/lprism/` | `python code/certify/certify.py --preset lprism_37_40 --verifier frozen --corr corr_c925_{cls}.npz` |
| Thm 9.19, Table 6 (Fichera, 169/200) | `records/fichera/k169_200/` | `python code/certify/certify.py --preset fichera_169_200 --procs 32 --corr corr_c845_{cls}.npz` |
| Prop 5.3, Table 1 (polynomial pairs) | `records/trial/polynomial_r2/` | `python code/trial/lbb3d_trial.py verify --cert records/trial/polynomial_r2/server_runs/final_poly_cube_certs.json --out v.json` |
| Prop 9.5 (box), Prop 9.10 (L-prism) | `records/trial/polynomial_r3/` | see `code/trial/README.md` |
| Thm 5.8, Table 2 (vertex-singular pairs) | `records/trial/vertex_singular/` | `python code/trial/lbb3d_vertex_enclosed.py run --spaces S5,S6,S7 --eps 1/1000000000000 --procs 8 --out final_enc_eps12.json` |
| Lemma 7.6, Cor 7.7–7.8 (essential spectrum) | `records/ess/` | `python code/ess/lbb3d_ess_enclosure.py --spaces S8,S9,S7,S10 --procs 4 --out res_more.json` |
| Thm 8.3 (vertex, exact) | `records/vertex/exact/` | `python code/vertex/lbb3d_vertex_exact.py verify --npz records/vertex/exact/oct_main_n64.npz --label n64 --procs 8 --full --out n64.json` |
| Section 10.7 (Lean) | `lean/` | `cd lean/lbbcheck && lake exe cache get && lake build Lbbcheck` |

Full per-certificate commands, including the weaker certificates and self-checks, are in `records/README.md`.

**Records R1–R12 and documents D1–D10.** The paper cites the computational data by these labels. Their files and SHA-256 hashes are listed in [`docs/records.md`](docs/records.md).

## Large files

Correctors and Gram matrices (0.1–3.3 GB each, 106 files) are not in the repository. Each is listed with size and SHA-256 in `records/<area>/LARGE_FILES.md`, and the certificate JSONs record the same hashes. They are available from the author and will be deposited on Zenodo with the release.

## What was checked for this release

- **Copied files:** every copied file was compared with its source (about 1,500 files, 0 mismatches). Data and verifier hashes agree with the hashes recorded in the certificate JSONs.
- **Unified verifier:** `code/certify/` is byte-identical to the frozen Fichera verifier. On the cube ($n=16$, class 110) and the box (class 011) at $\kappa_0=9/10$ it reproduces the frozen cube (r6) and box (r3) verifiers:
  - build records identical;
  - $\lambda_{\rm up}$ identical (cube) or within one unit in the last place (box), with the same corrector.
- **What was not re-run:** the certificates of the paper themselves were not re-run for this release. The Lean projects were not rebuilt for the release; their results are documented in `records/lean/VALIDATION_REPORT.md`.

Some frozen record files (logs, run scripts) contain absolute paths and host labels of the machines where the runs were made. They are kept byte-identical so that their hashes stay valid.

## Citation

See `CITATION.cff`. Please cite the paper, and cite this repository for the code and the records.

## License

MIT (see `LICENSE`).
