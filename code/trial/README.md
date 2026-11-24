# code/trial — trial pairs (rigorous lower bounds for kappa = upper bounds for beta)

Paper results: Proposition 5.3 / Table 1 (polynomial pairs on the cube, the L-prism d=24, the Fichera domain d=20),
Proposition 9.5 (box, d=64), Proposition 9.10 (L-prism, degree 36 + edge-singular pairs, row 36*),
Proposition 9.15 (Fichera, d=20), Appendix `docs/upper_bounds_polyhedra.md`-`docs/upper_bounds_polyhedra.md` (lower degrees), Theorem 5.8 / Table 2 (vertex-singular
pairs V1-V7 on the cube). beta^2 <= (1-kappa)/2 (Theorem 2.6).

| file | role | frozen | sha256 (first 16) |
|---|---|---|---|
| lbb3d_trial.py | exact admissible polynomial pairs (Cauchy-Kovalevskaya extension), float Ritz, exact quotient; subcommands `poly`, `verify`, ... | yes | de93f32cc4334028 |
| lbb3d_lprism_sing.py | L-prism edge-singular pairs: exact admissibility in Gaussian rationals, Arb moments, `verify` | yes | 4397201b15779f92 |
| lbb3d_vertex_enclosed.py | vertex-singular pairs on Q=(0,1)^3, Arb face quadrature (Section 10.6 (`docs/records.md`) verifier 2ea1f7e8192cd5c8) | yes | 2ea1f7e8192cd5c8 |
| checks_r2.py, symcheck.py | consistency / symbolic admissibility checks of the vertex pairs | yes | |
| check_quad.py, box_edge_float.py | floating-point cross-checks (not on the proof path) | yes | |
| tools/collect_r3.py, tools/make_report.py | collectors that assembled the record JSON files | yes | |

## How to run (from the repository root)

Exact re-verification of stored pairs (no floating point on the proof path):

    # Prop. 5.3, 9.15 and Table 1 rows cube/Fichera/L-prism d=24 (record 8e453ab3..., 41 pairs)
    python -c "import json,importlib.util as u; s=u.spec_from_file_location('t','code/trial/lbb3d_trial.py'); t=u.module_from_spec(s); s.loader.exec_module(t); c=[x for x in json.load(open('records/trial/polynomial_r2/lbb3d_trial_certificates.json')) if x['domain']=='cube' and x['d']==8][0]; print(t.verify_certificate(c))"
    # whole certificate files, as on the server (records/trial/polynomial_r2/server_runs/run_final_poly.sh):
    python code/trial/lbb3d_trial.py verify --cert records/trial/polynomial_r2/server_runs/final_poly_cube_certs.json --out verify_cube.json
    # Prop. 9.5 (box d=64) and Prop. 9.10 (L-prism 36*): per-run files are in records/trial/polynomial_r3/lbb3d_trial_r3_raw_runs.tgz
    tar xzf records/trial/polynomial_r3/lbb3d_trial_r3_raw_runs.tgz box_d64_certs.json F7.json F7_certs.json
    python code/trial/lbb3d_trial.py verify --cert box_d64_certs.json --out polyverify_box_d64.json
    python code/trial/lbb3d_lprism_sing.py verify F7.json F7_certs.json verify_F7.json

Recomputation from scratch (float Ritz, rounding, exact quotient):

    python code/trial/lbb3d_trial.py poly --domain cube --dlist 8 --exact 8 --out poly_cube_d8.json

Vertex-singular pairs (Theorem 5.8, Table 2), commands of records/trial/vertex_singular/server_runs/run_final_enc.sh:

    python code/trial/lbb3d_vertex_enclosed.py run --spaces S1,S2,S3,S4,S5,S6,S7 --eps 1/1000000000 --procs 8 --out final_enc_main.json
    python code/trial/lbb3d_vertex_enclosed.py run --spaces S5,S6,S7 --eps 1/1000000000000 --procs 8 --out final_enc_eps12.json

The script names S1-S9 are the trial spaces V1-V9 of the paper (`docs/upper_bounds.md`).

## Expected output (from the records)

* cube d=8: admissible=True, kappa >= 0.689070697130 (records/trial/polynomial_r2/lbb3d_trial_certificates.json);
  reproduced in this release: exact quotient of the stored pair in 0.3 s, from scratch in 1.1 s (tests/README_upper.md).
* cube d=16/24/48: 0.720518045319 / 0.731395446879 / 0.743070318916; Fichera d=20: 0.802453899040;
  L-prism d=24: 0.904417176994 (same file).
* box d=64: 0.856921056806 (beta <= 0.267468636661); L-prism 36*: 0.913334979008 (beta <= 0.208164623546)
  (records/trial/polynomial_r3/lbb3d_trial_r3.json, field `headline`).
* V6 at eps=1e-12: [0.76720456190628513928961686424 +/- 9.14e-30], kappa >= 0.767204561906
  (records/trial/vertex_singular/lbb3d_vertex_enclosed_results.json).

## Runtimes (recorded)

The box d=64 Ritz run took 3095.7 s and the L-prism degree-36 polynomial Ritz 3706.8 s (logs in the r3 raw-runs tgz).
V6 at eps=1e-12 took 65 s on the server (24 processes; `seconds` field of the enclosure record).

## Requirements

requirements.txt (numpy; python-flint for the Arb parts; sympy only for symcheck.py). The original runs used
Python 3.10.12 with numpy 1.24.3 (polynomial pairs) and python-flint 0.9.0 (vertex-singular and L-prism pairs).
The smoke tests of this release ran with Python 3.11.18, numpy 2.4.6, python-flint 0.9.0.

## Notes

Frozen files are byte-identical copies of the files that produced the published records (sha256 in the repository MANIFEST). Some of them contain absolute paths of the original compute servers or host labels in comments, default paths or recorded metadata; they are kept unchanged so that their hashes match the records. Paths are irrelevant for re-running: run the scripts from any directory as shown below. `tools/collect_r3.py` and `tools/make_report.py` contain server labels and paths in metadata strings.
