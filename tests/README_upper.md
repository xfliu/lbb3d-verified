# tests/test_upper_smoke.py — upper-bound smoke tests

    pip install -r code/trial/requirements.txt -r code/ess/requirements.txt pandas matplotlib pytest
    LBB3D_PROCS=8 pytest -v tests/test_upper_smoke.py

| test | checks | runtime in this release (8 cores) |
|---|---|---|
| test_table14_hash (9 cases) | first 16 hex digits of Section 10.6 (`docs/records.md`) for every upper-bound record and verifier | < 0.01 s each |
| test_hashes_recorded_in_records | script/input sha256 recorded inside the JSON records (trial, r3, ess, vertex exact, vertex-singular) | 0.10 s |
| test_cube_d8_stored_pair_exact | exact rational quotient of the stored cube d=8 pair, admissible, floor_12 = 0.689070697130 (Table 1) | 0.16 s |
| test_cube_d8_from_scratch | `lbb3d_trial.py poly --domain cube --dlist 8 --exact 8` reproduces kappa >= 0.689070697130 | 0.24 s |
| test_ess_V6_reduced_precision | V6 limit quotient at N=16, 96 bits, tol 1e-14: enclosure [0.767204561906560107 +/- 3.91e-19] overlaps the record [0.7672045619065601071019849086 +/- 1.01e-29]; same frames; same rounded bound 0.767204561906 (Table 2) | 137.7 s |
| test_vertex_exact_n64 | `lbb3d_vertex_exact.py verify --full` on oct_main_n64.npz: U_cert 0.767254086675, 49 344 cones PD, negative control rejected (Thm. 8.3) | 3.9 s |
| test_figure1_data | regenerated vertex_U_vs_n.csv byte-identical to the frozen one (`docs/vertex.md`) | 2.6 s |

Total: 15 passed, 142 s + 2.6 s, peak RSS 200 MB (Python 3.11.18, numpy 2.4.6, scipy 1.17.1, python-flint 0.9.0,
pandas 3.1.1, matplotlib 3.11.2). Not part of the suite, run once: V6 at the record settings (N=24, 160 bits) gives the
identical enclosure string as the record in 224 s on 8 processes.
