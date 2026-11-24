# lean — Lean 4 / Mathlib projects

Paper: Section 10, "Formal checks and trust base", items 1-3, and `docs/trust_base.md` (trust base). Toolchain
`leanprover/lean4:v4.35.0-rc3`, Mathlib tag `v4.35.0-rc3` (lake-manifest.json of each project). The report of the
checks is records/lean/VALIDATION_REPORT.md; build and run logs are records/lean/lbbcheck_build_logs_v2.txt and the
`logs/`, `*.out`, `axioms.log` files inside the projects.

| project | what is checked | paper |
|---|---|---|
| lbbcheck | Level A (`Lbbcheck/LevelA.lean`): for every certified statement except the Fichera theorem, the step from the rational kappa_0 to the decimal bound for beta, and for the trial bounds kappa >= kappa_low => sqrt((1-kappa)/2) <= beta_up; Level C (`TrialCubeD08/16/24/48.lean`, `Poly3.lean`): admissibility and exact quotient of the cube polynomial pairs d = 8, 16, 24, 48; Level B (`FinalStep.lean`, `Checker.lean`, `Cert*.lean`): final matrix inequality of the planar certificates (square x2, rectangle, square with hole, L-shape) | items 1, 2, 3 |
| lbbreliab | planar reliability theorem (multiplier identity, Taylor lemma, representer identity on the Bergman space of a bounded open set) | item 3 |
| lbbfull | lbbreliab + checker + all mesh facts (cover, conformity, Lipschitz continuity of the multiplier) for the two square certificates sqf_n64, sqf_n256 (`LbbFull/*`) | item 3 |

The fourth project on the original machine, `mathproofs`, is the Mathlib host template (one 21-byte `Basic.lean`)
whose `.lake/packages` the three projects reuse; it is not included.

## Build

    cd lean/lbbcheck && lake exe cache get && lake build Lbbcheck          # Level A, FinalStep, Checker, Poly3, d8/d16/d24
    lake build Lbbcheck.TrialCubeD48                                        # d = 48 (native_decide)

lbbfull/lakefile.toml and lbbreliab/lakefile.toml set `packagesDir = "../mathproofs/.lake/packages"`; either create a
sibling Mathlib project `mathproofs` with the same Mathlib revision, or delete that line before `lake exe cache get`
(the files are kept byte-identical here). Level B runs need the verifier exports and proposals listed in
records/lean/LARGE_FILES.md, placed under `lbbcheck/data/` (see the `cert*.sh`, `chole.sh`, `crect.sh`, `clsh.sh`
scripts for the command lines, e.g. `lake env lean --load-dynlib=.lake/build/lib/liblbbcheck_LbbExec.so Lbbcheck/CertSqf64.lean`).

## Expected output and runtimes (from VALIDATION_REPORT.md; not re-run in this release)

`lake build Lbbcheck` exits 0 in 186 s with 92 `#print axioms` lines, each with only the three standard axioms except
the six `native_decide` steps of d16/d24; C-d8 is entirely kernel-checked (12 s); C-d48 364 s, 6.7 GB; Level B square
certificates 43-44 s, rectangle 25 min 38 s, hole 42 min 26 s, L-shape 35 min 30 s.

## Contents and hashes

All files are byte-identical copies of the project directories (without `.lake/`); sha256 in the repository
MANIFEST. Excluded: `.lake/` (build products and Mathlib), files > 20 MB and the proposal files (records/lean/LARGE_FILES.md),
and `lbbreliab/build.log` (withheld, see LARGE_FILES.md; `lbbreliab/axioms.log` and `sorry_grep.txt` are included).

Hash notes. `lbbcheck/run/sha_inputs.txt` and `lbbcheck/run256/sha_inputs.txt` record the verifier
`../verifier/lbb_polygon_certify.py` with sha256 2cefdc3a9c39214c..., while `lbbcheck/verifier/lbb_polygon_certify.py`
has sha256 cbe4b5afd3ee3f21.... The first is the version-1 export patch used for the sqf_n64/sqf_n256 exports; the
second is the version-2 streaming patch (VALIDATION_REPORT §B.1), used by run_rect_n2, run_sqh3_n2, run_lsh_n2 (whose
sha_inputs.txt match) and validated by the byte-identical rerun in runreg64/. The version-1 file is included as
records/lean/verifier_v1/lbb_polygon_certify.py (sha256 2cefdc3a9c39214c..., matches the two records).

Several shell scripts and logs contain the absolute paths of the original machine; they are kept unchanged.
