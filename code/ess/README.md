# code/ess — essential-spectrum enclosures

Paper results: Lemma 7.6, Table 2, Corollary 7.7 (L_* = 0.767204562046, inf sigma_ess(S) <= 0.116397718977),
Corollary 7.8. Section 10.6 (`docs/records.md`) record: data `records/ess/lbb3d_ess_results.json` (e84bcce447539a30), verifier
`lbb3d_ess_enclosure.py` (82e2136a654e6cbe), frozen.

The script encloses, in Arb ball arithmetic, the eps -> 0 limit R_0(c) of the Rayleigh quotient of the
vertex-singular pairs for the trial spaces V6-V9 (named S6-S9 in the script; S10 is an extra space). It proposes the
coefficients by a floating-point Ritz step plus inverse iteration, rounds them to dyadic rationals (denominator 2^80)
and encloses the quotient rigorously; the stored frames and coefficients are in the `rows` field of the record.

## How to run (from the repository root)

    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
    # record settings (records/ess/server_runs/run1.sh)
    python code/ess/lbb3d_ess_enclosure.py --spaces S6 --check_eps 1/1000000000000,1/1000000 --procs 4 --out res_S6.json
    python code/ess/lbb3d_ess_enclosure.py --spaces S8,S9,S7,S10 --procs 4 --out res_more.json
    # reduced precision (smoke test)
    python code/ess/lbb3d_ess_enclosure.py --spaces S6 --N 16 --prec 96 --tol 1e-14 --procs 8 --out ess_S6.json

## Expected output

* Record (records/ess/lbb3d_ess_results.json): V6 [0.7672045619065601071019849086 +/- 1.01e-29];
  V8 [0.7672045620427101489312052970 +/- 3.23e-29]; V9 [0.7672045620461987022298030299 +/- 1.94e-29]
  => L_* = 0.767204562046; V7 [0.767204561352 +/- 9.13e-13].
* Reproduced in this release (8 cores, Python 3.11.18, numpy 2.4.6, python-flint 0.9.0):
  V6 at record settings gives the identical enclosure string [0.7672045619065601071019849086 +/- 1.01e-29]
  (804 panels, 224 s); at reduced precision [0.767204561906560107 +/- 3.91e-19] (1389 panels, 139 s), same
  rounded bound 0.767204561906. The proposed dyadic coefficients differ in their last bits from the record
  (they are re-proposed by floating-point Ritz/inverse iteration on another BLAS); the frames are identical.

## Runtimes (recorded, 4 processes on the original server)

V6 100 s, V8 329 s, V9 579 s, V7 516 s (`seconds_total` in the record).

## Requirements

requirements.txt. Original runs: Python 3.10.12, python-flint 0.9.0, numpy 2.2.6, mpmath 1.4.1.

## Notes

Frozen files are byte-identical copies of the files that produced the published records (sha256 in the repository MANIFEST). Some of them contain absolute paths of the original compute servers or host labels in comments, default paths or recorded metadata; they are kept unchanged so that their hashes match the records. Paths are irrelevant for re-running: run the scripts from any directory as shown below.
