# code/vertex — vertex SDP study and exact vertex verification

Paper results: Theorem 8.3 (exact verification, U_cert = 0.767254086675, 0.767218014123, 0.767206641725 for
n = 64, 128, 384 fan sectors per edge), `docs/vertex.md` and `docs/vertex.md` (floating-point SDP study), Proposition 8.5 (context), `docs/vertex.md` (numerical angular value L).

| file | role | frozen | sha256 (first 16) |
|---|---|---|---|
| lbb3d_vertex_exact.py | exact integer verification of a conical multiplier: conformity of the cone mesh, m=0 on the boundary, positive leading minors of the scaled U_cert I - W(Dm) on every cone (Section 10.5 (`docs/records.md`) verifier 44eec18abda6b1a6) | yes | 44eec18abda6b1a6 |
| lbb3d_vertex.py | floating-point SDP (Clarabel) for the octant multiplier, FE angular symbol, Trefftz checks (not on the proof path) | yes | 26ca2d9a076e2adc |

The copy of lbb3d_vertex.py used on the server for the last SDP runs is in
records/vertex/sdp/server_runs/lbb3d_vertex.py (different hash; per the original vertex report it differs only in
the report text).

## How to run (from the repository root)

    python code/vertex/lbb3d_vertex_exact.py verify --npz records/vertex/exact/oct_main_n64.npz  --label n64  --procs 8 --full --out n64.json
    python code/vertex/lbb3d_vertex_exact.py verify --npz records/vertex/exact/oct_main_n128.npz --label n128 --procs 8 --full --out n128.json
    # n = 384: input best_octant_main_n384.npz (31 MB) is not in the repository, see records/vertex/LARGE_FILES.md

## Expected output (records/vertex/exact/lbb3d_vertex_exact.json)

| n | cones | U_cert | wall (record, 20 procs) |
|---|---|---|---|
| 64 | 49 344 | 0.767254086675 | 3.7 s |
| 128 | 184 704 | 0.767218014123 | 10.6 s |
| 384 | 1 660 032 | 0.767206641725 | 104 s |

Each run also checks a negative control (U slightly below U_cert must be rejected). Reproduced in this release for
n = 64 with `--full`: identical U_cert, 49 344 / 49 344 cones positive definite, negative control rejected,
4.1 s on 8 processes. The output JSON records the local host name (`socket.gethostname()`); remove it before
publishing outputs if that matters.

## Requirements

requirements.txt. Exact verification: numpy (+ sympy import). SDP study: scipy, clarabel, scs, pandas; original
SDP runs used Python 3.10, numpy 2.2.6, scipy 1.15.3, clarabel 0.11.1, scs 3.3.2; the exact runs used
Python 3.12.15, numpy 2.5.5.

## Notes

Frozen files are byte-identical copies of the files that produced the published records (sha256 in the repository MANIFEST). Some of them contain absolute paths of the original compute servers or host labels in comments, default paths or recorded metadata; they are kept unchanged so that their hashes match the records. Paths are irrelevant for re-running: run the scripts from any directory as shown below.
