# records/trial — trial-pair records

| directory / file | paper | Section 10.6 (`docs/records.md`) |
|---|---|---|
| polynomial_r2/lbb3d_trial_certificates.json | rational traces of the polynomial pairs (cube d<=48, box d<=40, L-prism d<=24, Fichera d<=20): Prop. 5.3, Table 1, Prop. 9.15, `docs/upper_bounds_polyhedra.md`-`docs/upper_bounds_polyhedra.md` | 8e453ab3e2c797c7 |
| polynomial_r2/lbb3d_trial_results.json, lbb3d_trial_ritz_values.csv | all Ritz values, exact bounds, checks (script sha256 de93f32c... recorded in `meta`) | |
| polynomial_r2/server_runs/ | raw outputs and logs of the server runs (`final_poly_*`, `verify_final_poly_*` are the final ones; others exploratory) and run scripts | |
| polynomial_r3/lbb3d_trial_r3_certificates.json | 44 certificates incl. box d=64 and L-prism 36* (run F7): Props. 9.6, 9.13 | 629375fd9ee7de3c |
| polynomial_r3/lbb3d_trial_r3.json | all numbers of round 3, headline box 0.856921056806, L-prism 0.913334979008; script hashes in `meta.scripts` | |
| polynomial_r3/lbb3d_trial_r3_raw_runs.tgz | per-run JSON, certificates, logs, `/usr/bin/time -v` files, launch scripts, frozen script copies | |
| vertex_singular/lbb3d_vertex_enclosed_results.json | summary of the enclosures V1-V7 (frames/coefficients omitted; sha256 of full files) | |
| vertex_singular/server_runs/final_enc_eps12.json | V5-V7 at eps=1e-12 incl. frames and Gaussian-rational coefficients: Thm. 5.8, Table 2 | c8b93f553773d4ca |
| vertex_singular/server_runs/final_enc_main.json | V1-V7 at eps=1e-9: Table 2 rows V1-V4 | e8a8b13fc7f1873f |
| vertex_singular/server_runs/ (others) | eps-checks, S4 check at higher precision, symbolic checks, pip logs, run scripts | |

Script names S1-S9 = trial spaces V1-V9 of the paper. All files are frozen (byte-identical to the originals; sha256
in the MANIFEST and in SHA256SUMS). Logs, run scripts and JSON metadata contain the original server paths and host
labels. Nothing in this area exceeds 20 MB.
