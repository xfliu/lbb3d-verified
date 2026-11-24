# code/certify — unified verifier of the lower bounds (rigorous upper bounds for kappa, lower bounds for beta)

**What.** This verifier checks the matrix-weight multiplier criterion of Theorem 4.7 (`thm:rel`) with the symmetry reduction of
Corollary 4.11 (`cor:class`). It computes everything in exact rational arithmetic, with rigorous interval error bounds, and with Arb ball
arithmetic (python-flint). From exact input data (`data/`) and a floating-point corrector it either proves
`kappa(Omega) <= kappa0` (hence `beta(Omega) >= sqrt((1 - kappa0)/2)`) or refuses. It handles the four domains of the paper:
cube, box `(0,2)x(0,1)^2`, L-shaped prism and Fichera domain. Section 10 of the paper describes the verification steps.
The audits in `records/<area>/` give the derivation D1–D8 (cube, round 5) and the changes for each domain.

| file | sha256 | role |
|---|---|---|
| `lc_cert2.py` | `3be970e4498ee201cae2da3cc7e9a9fec25c362ee990060c691c3e8e6e8fc97c` | driver: pieces, exact PD test of B_P, Gram enclosure, Arb eigenvalue bound, CLI of record |
| `lc_cert.py` | `a27950129dafc318c743a0e019ce9c2fa9dba8ebf026ed657fe14197f9c34642` | exact data checks, weights, class data, refusal thresholds |
| `lc_core.py` | `9febc673fe91198be569a21206ace25a13ed9404b018363f02e7076f18c1b7d2` | interval / exact arithmetic helpers |
| `lc_dom.py` | `e42b7eb2e4602f42c0fc9c0df360a3570d1b4e8560a0aa376d08294dad6d81fd` | exact domain and symmetry-group descriptions (L-prism, Fichera) |
| `lc_geom.py` | `fb212c571f7c18610318c5a0005a79eafbf2461801e49f5d1c021f4e44840c4f` | exact geometry: tiling, multiplier checks, quadrature rules |
| `lc_mc.py` | `ec322a7dcf1d7041d90ea69846a4a69bc06f53bbb3929fa1c27ce728972586d0` | floating-point Monte Carlo plausibility check (not part of any proof) |
| `certify.py` | (new in this release) | command-line front end (domain check, default classes, presets of the paper certificates, frozen-verifier option) |
| `combine_classes.py` | `f21cfb666877fa5cd9f96287df3f99f16accddd07ee564cdeb949d86764eac6d` | frozen copy from the cube r6 records: combines per-class cube JSONs into one statement (cube only) |

**Relation to the frozen versions.** The six `lc_*.py` modules are **byte-identical** to the verifier `certF` that produced the
Fichera certificates (Theorem 9.19, kappa0 = 169/200; `docs/validation.md` (weaker certificates): 17/20, 87/100, 9/10). Each certificate JSON records the
sha256 values of the code that produced it (`script_sha256`, `modules_sha256`), and these modules match those values. They contain no hard-coded
absolute paths: all inputs and outputs are command-line arguments, and module imports are relative to the directory of `lc_cert2.py`.
So no module was edited for this release. The only additions are `certify.py` and the copy of `combine_classes.py`.
The diff against the frozen Fichera version is `records/fichera/maintained_vs_frozen_certF.diff`.
The frozen, byte-identical verifier of every certificate in the paper is kept with its records:

| certificate (paper) | frozen verifier | `lc_cert2.py` sha256 (first 16) |
|---|---|---|
| cube 39/50 (Table 3, first row) | `records/cube/r5_k39_50/code/` | `b3bbdff5d54ac8a9` |
| cube 96/125 (Theorem 6.1) and the other Table 3 rows | `records/cube/r6/code/` (same modules as r5) | `b3bbdff5d54ac8a9` |
| box 87/100 (Theorem 9.17) | `records/box/r3_k87_100/code/code_r3/` | `bccfc5509e0ed0f7` |
| L-prism 37/40 (Theorem 9.18) | `records/lprism/common/code/` (v5) | `2b8b9d854d5df998` |
| L-prism 93/100, 47/50 (Table 6) | `records/lprism/common/code/v4_used_for_c94_c93/certL/` (v4) | `57ca516513ab97aa` |
| Fichera 169/200 (Theorem 9.19), 17/20, 87/100, 9/10 (`docs/validation.md`) | `records/fichera/common/code/certF/` = this directory | `3be970e4498ee201` |

The unified verifier is the L-prism v5 verifier generalised to the Fichera domain. v5 descends from the box verifier, with the box-audit
fix r3 (degree-exact quadrature rules) ported. The Fichera audit
(`records/fichera/common/lbb3d_fichera_cert_audit.md`, section 5.6) records a regression against v5 on cube data (n = 16, class 000 at 769/1000) and on L-prism data
(class 0010 at 47/50). The build records were identical, the cube correctors bit-identical, and on the L-prism the Gram matrices were bit-identical with
lambda_up = 0.9571934981085075 in both runs. Regression runs of this release (cube against the frozen r6 verifier, box against the frozen r3 verifier, L-prism
against the frozen v5 verifier) are described in `tests/README.md`.

**Known differences for box data** (unified verifier compared with the frozen box verifier r3; found by code reading for this release, not changed here):
1. The refusal threshold for `box` is the stale value 0.856899468588. r3 uses the rigorous lower bound 0.856921056806
   (box-audit finding F1). The threshold is a guard against inputs at or below a proven lower bound. It plays no role in the certificate at
   87/100, where the exact PD test of B_P and the Gram bound decide.
2. The check that ties the label `box` to the octant corner `(1, 1/2, 1/2)` (box-audit finding F2, `DOMAIN_OCTANT` in r3) is
   absent. The certified data B20 have this corner. The unified verifier checks only that the corner lies on the vertex lattice.
3. Ball containment is checked as `R <= dist(a, boundary)` (L-prism generalisation) instead of `R = dist`. This check is weaker, and still sufficient for Lemma 4.2.
The quadrature rule set is derived from the data in the same way as in r3 (PDEG = 4 for B20, rules (1, 2, 3, 4, 5, 8, 9)).
To reproduce the box certificate exactly, use the frozen r3 verifier (`--preset box_87_100 --verifier frozen`).

**Requirements.** `requirements.txt` (Python 3.11; numpy 2.4.6, scipy 1.17.1, python-flint 0.9.0; scikit-sparse 0.5.1, which needs
CHOLMOD from SuiteSparse, only for the floating-point corrector computation `oracle`). Set `OMP_NUM_THREADS=1`; the verifier
parallelises with `--procs` worker processes (fork start method, so Linux or macOS).

**How to run.** From the repository root:

```
# help, presets of the paper certificates, recorded command of one of them
python code/certify/certify.py --help
python code/certify/certify.py --preset fichera_169_200 --show

# exact data checks + pieces + exact PD test of B_P only (no Gram, no corrector needed)
python code/certify/certify.py build --domain cube --data data/cube_n16_12balls.npz --kappa0 9/10 --lr 2 --epsc 0.15 --mu 2 --procs 8

# full certificate with existing corrector files (correctors: records/<area>/LARGE_FILES.md)
python code/certify/certify.py --preset fichera_169_200 --procs 32 --corr /path/to/corr_c845_{cls}.npz --out cert_k845.json

# the same with the frozen verifier of the record (runs records/.../lc_cert2.py in a subprocess)
python code/certify/certify.py --preset box_87_100 --verifier frozen --procs 50 --corr /path/to/corr_B20_{cls}.npz

# no correctors at hand: 'run' computes floating-point correctors first (needs scikit-sparse); any corrector gives a valid bound
python code/certify/certify.py run --domain cube --data data/cube_n16_12balls.npz --kappa0 9/10 --classes 110 --lr 2 --epsc 0.15 --mu 2 --procs 8
```

Commands: `build` (exact checks and PD test only; ends with `build only (diagnostic run)` or a refusal), `oracle` (corrector
only), `certify` (rigorous bound with the given correctors), `run` (oracle where a corrector file is missing, then certify).
Output: a JSON file (`--out`). It holds the hashes of code and data, all parameters, the exact build record, and per class `lambda_up`
(a rigorous upper bound for lambda_max of the Gram matrix; the class is certified iff `lambda_up < 1`). It holds `CERTIFIED`, with the rounded-down
beta, when all classes needed for the domain are certified. Gram matrices are written to `<out>_G<class>.npz`.
A statement for the whole domain requires all classes of the domain in one run: cube `000,100,110,111`; box
`000,100,010,110,011,111`; L-prism `0000,0001,0010,0011`; Fichera `Q0,S1` (or `Q1,S0`). Cube runs split by class are combined with
`combine_classes.py`.

**Expected output and runtime.** The paper-scale runs took hours on a shared server (from the records):
Fichera 169/200: 5:18:41 on 32 processes, 17.6 GB in the largest process.
Cube n = 32, class 000 at 96/125: 5:03:49, 45.0 GB.
Box r3 (six classes): 3:17:40 on 50 processes.
L-prism 37/40: 6733 s wall on 72 processes.
Run for this release on 8 local cores: a `build` of the cube n = 16 data at kappa0 = 9/10 with the certificate piece parameters
(`--lr 2 --epsc 0.15 --mu 2`) took 520 s and 1.4 GB. It gave 1 003 980 pieces, all B_P positive definite, smallest eigenvalue 0.1209128953111959.
Smoke tests: `tests/README.md`.
