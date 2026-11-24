# Audit of the box certificate kappa((0,2)x(0,1)^2) <= 87/100 (beta >= 0.254950)

**Verdict.**
- **The delivered certificate (certifier sha256 `652bbde2…`, run of 2026-11-20) is not a rigorous proof as delivered.** It has one soundness bug (F3). The Gram integrals were computed with Grundmann–Möller rules chosen for Taylor degree p = 3, the cube's value, but the box data use p = 4. As a result, the quadrature error of two of the three integrand terms is not enclosed.
- Numerically the bug is harmless. On sampled pieces the computed integrals agree with exact (positive-weight, degree-27) quadrature to ~2·10^-4 of the reported enclosure radius, and the margin in class 011 is 0.031.
- **Fixed and re-certified.** The corrected certifier r3 (degree-exact rules, plus two added checks F1/F2) re-certifies **kappa(box) <= 87/100, beta(box) >= 0.254950** on the same data and correctors: all six classes certified, max lambda_up = **0.968926** (class 011, margin 0.031), certifier r3 sha256 `bccfc550…`, ssh:waseda-hpc, 50 procs, wall 3:17:40.
- All self-checks requested in the task behave as required (section 4). Every number below was produced on **ssh:waseda-hpc** unless stated otherwise. Float results are labelled; only lines marked *rigorous* come from the certification pipeline.

## 0. Inputs audited

| item | identity |
|---|---|
| box certifier `lbb3d_certify_box.py` = `lc_cert2.py` | sha256 `652bbde2d17901424c55bbce8222d3be09d3ceddaf4cbab2474ffbb8f6fb80c8` (identical to the copy on the host) |
| modules `lc_cert.py`, `lc_geom.py`, `lc_core.py` | `f1719a80…`, `d4966540…`, `9febc673…` (identical to the host copies used for the run) |
| cube certifier r5 (comparison) | `b3bbdff5…` |
| data `box_B20.npz` | `7b37e68b1a93106e7ca75b637c4ddadad1aeea453ba4b739376a5aafcf6c5ba2` |
| six corrector files `corr_B20_{000,100,010,110,011,111}.npz` | copied from `~/App/lbbpoly/work/cert` to `~/App/lbbaudit/work`; `sha256sum -c` against the certificate's hash file: all OK |

`diff` of the four box modules against the r5 bundle shows exactly the lines produced by `patch_certbox.py` (9 / 15 / 0 / 16 changed lines in `lc_cert.py` / `lc_geom.py` / `lc_core.py` / `lc_cert2.py`). There are no other differences.

## 1. Code audit

### 1.1 The eight box changes (all correct)

| # | change | verdict |
|---|---|---|
| 1 | `Data`: reads `domain`, `octant_hi_num/den` (here 4096,2048,2048 / 4096 → hi = (1, 1/2, 1/2)); requires hi on the vertex lattice (2^-23); `hi_int` | correct; but see F2 (the domain label is not tied to hi) |
| 2 | `KAPPA_LOWER_BY_DOMAIN`, `CLASSES_BY_DOMAIN` | class list correct (section 2). Threshold 0.856899468588 is stale (F1) |
| 3 | `mesh_checks`: vertices in prod [0, hi_i]; volume sum = 6 H1 H2 H3 (exact ints); boundary faces on x_i ∈ {0, hi_i} | correct. With these three checks plus face matching on opposite sides, the tets tile the octant (degree argument of the cube audit, unchanged) |
| 4 | `multiplier_checks`: m = 0 at vertices with some x_i = hi_i; m_i = 0 at x_i = 0; permutation check only over octant-preserving permutations (informational) | correct. m is P1 and the boundary faces are mesh faces, so vertex values suffice |
| 5 | `ball_checks2`: R_k = min_i (hi_i − a_ki) exactly, a_k ≥ 0 | correct. For a in the closed octant of a box centred at 0, dist(a, ∂Ω) = min_i (hi_i − |a_i|). For all 16 balls R equals this distance (checked by hand from the data and by the code) |
| 6 | `build2`: domain threshold; `hi` passed to the checks | correct (F1 concerns the value only) |
| 7 | `SpaceP2`: all 4 components fixed at P2 nodes on x_i = hi_i (vertex on the plane, or both edge ends on it) | correct. Re-derived independently: 7 513 of 122 713 nodes lie on the outer faces and all are fixed. The cube rule (x_i = 1 only) would have left 5 832 of them free. Parity fixing on x_i = 0 re-derived (phi_j = 0 iff s_i + delta_ij even, q = 0 iff s_i = 1): matches. No other node is fixed; gamma is free only in class 111 |
| 8 | `main`: `CERTIFIED` requires the full six-class list of the domain; result line names the domain | correct |

### 1.2 Unchanged code checked for hidden cube assumptions

- **Reflection copies and class projection** (`Data.copies`, `ClassData.omega`, `mult = 2^#{a_i ≠ 0}`, parity filter of harmonics on symmetry planes, scale s_a²): these depend only on the reflection group diag(±1), which is the same for every origin-centred box. They were re-derived and re-implemented independently (section 4, S7); they agree to 0 (scales) and 4.6·10^-15 (representers).
- **Lemma ball / remainder constant** `rem_const`: domain independent; it needs only B(a,R) ⊂ Ω (item 5).
- **Integer ranges**: `d2_exact` uses int64 at scale 2^27; |coordinate differences| ≤ 1.5·2^27, so squared sums < 2^57. `face_planes` assumes |coordinates| ≤ 2. Both hold.
- `W_exact`, `p1_grads`, `tet_setup` (exact volumes), red refinement, `final_lambda2` (Arb), factor 8 (∫_Ω = 8 ∫_octant): domain independent.
- The cube-era Q1 machinery of `lc_cert.py` (`NW`, `ZLO`, the zone Z, `ball_checks` with 1 − max a) is **not** on the `lc_cert2` path (only `Data`, `ClassData`, `eval_D`, `Acc`, `d2_bounds`, `rem_const`, `harmonic_checks`, `p1_grads`, `monomials_ia`, `Dstar_pattern` are imported). Checked by reading the import list and every call site.
- **Not domain-related, but an implicit cube assumption: the Taylor degree.** See F3.

### 1.3 Findings

**F3 (soundness bug; invalidates the rigour of the delivered certificate; fixed in r3).**
In `verify_tets` and `main` the degree of the computational representer psi^mu P_j is hard-coded as `dD = 2*MU + 3`, i.e. Taylor degree p = 3 (the cube data). The Young-remainder integral of v_c v_c^T uses the hard-coded rule s = 3 (exact to degree 7). The box design B20 has **p = 4 for all 16 balls**; 99 of the 286 functionals of class 011 have degree 4. With mu = 2:

| term | true degree | rule used | exact to |
|---|---|---|---|
| DD with psi | 2(2mu+4)+2 = **18** | GM s = 8 | 17 |
| DD without psi | **16** | GM s = 7 | 15 |
| X with / without psi | 11 / 9 | s = 5 / 4 | 11 / 9 (ok) |
| CC | 4 / 2 | s = 2 / 1 | ok |
| Young remainder v_c v_c^T | **8** | s = 3 | 7 |

The rules were machine-checked exact only up to 2s+1, and the error bounds of `Acc` cover rounding only. So the entries Gm, Gr, Gd of the delivered certificate are not enclosed. The non-exactness was confirmed in exact rational arithmetic: `gm_check(GM s=7, 16)` and `gm_check(GM s=3, 8)` are False (local check).

Numerical size: on 5 tets of class 011 (194 pieces, including the two pieces with the smallest B_P eigenvalue), the certified kernel was compared with collapsed Gauss–Jacobi rules with positive weights, exact to degrees 19, 23 and 27. These three agree with each other to 2·10^-15, so the integrand is reproduced exactly. The original kernel differs from them by at most 1.37·10^-15 in absolute entry terms, i.e. **2.4·10^-4 of its own enclosure radius** eps_main + eps_rim = 5.70·10^-12; r3 differs by 2.3·10^-4 of its radius. The rule error is therefore far below rounding: for pieces of diameter ~1/128 against R' ≈ 0.17 it scales like (h/R')^18 ≈ 10^-23.

The certificate's *numbers* are thus essentially right, but the proof did not enclose the error. **Fix (r3, `patch_r3.py`):** PDEG = max Taylor degree of the data; dD = 2 mu + PDEG; Young-remainder rule s = PDEG; rule list (1, 2, 3, 4, 5, 8, 9); a guard in `setup_class2` requires every functional's degree ≤ PDEG and the remainder rule to be exact. For p = 3 data (the cube) nothing changes, so **the cube certificate is not affected.**

The bug was found by reading the degree bookkeeping. The `check_gram` comparison (S5, max relative entry difference 1.3·10^-10 – 1.0·10^-9 against GM s = 9) prompted the closer look, but those differences turned out to be float cancellation in the reference computation on the near-singular pieces (b00 up to 10^4), not quadrature error (see the table above).

**F1 (minor; no effect on soundness; fixed in r2/r3).** The box refusal threshold is 0.856899468588. The rigorous lower bound in the manuscript (Table tab:poly, degree 64) is **0.856921056806**. With the stale value the original certifier accepts kappa0 = 0.856921056806 as input; it then refuses at the exact PD check (S2c). r2/r3 use 0.856921056806 and refuse there at once (S1c).

**F2 (robustness; no effect on this run; fixed in r2/r3).** The label `domain = 'box'` selects the threshold and the six-class list, but nothing tied it to hi = (1, 1/2, 1/2). The class reduction 001 → 010, 101 → 110 needs hi_2 = hi_3. The data file has the correct hi. r2/r3 require hi = DOMAIN_OCTANT[domain] (test S1d).

**F4 (observation, report accuracy).** The design report quotes a PD limit of 0.8498 for B20. That is the float, cell-wise C_low of the design code. The certifier's exact piece-wise weight B_P is much tighter. At 87/100 its smallest eigenvalue is 9.61·10^-5 (tet 43712, a level-2 piece inside a remainder ball: phi_min − rho_up loses 0.00509 of a 0.00518 margin). The exact-weight PD floor of this data and refinement lies in **(0.866, 0.8695]**: B_P is PD at 0.8695, 0.8698, 0.8699, 0.86995, 0.87 and not PD at 0.866, 0.863, 0.860, 0.858, 0.856921 (table S2). Consequences:
1. 87/100 is within 0.0035 of what this data can certify at all, whatever the correctors.
2. The report's statement that going below 0.87 "needs a finer corrector space" is incomplete: the weight (rho_up, phi_min on pieces, refinement) must also improve.

This is not a soundness issue: PD is proven exactly on every piece.

**F5 (cosmetic, pre-existing in the cube code).** A failing `require` inside `Data(...)` (load-time checks) is raised outside the `try` of `main`, so the run ends with a traceback and no JSON. It is still a refusal (S1d).

**F6 (observation).** `--maxtets` is parsed but unused by `lc_cert2` (it only blocks `CERTIFIED`). `load_corr2` does not compare the corrector file's `data_sha` with the data. Both are harmless: any corrector with vanishing fixed dofs is admissible, and that condition is checked. The class-011 corrector of the certificate came from the earlier single-class trial (same data, same kappa0) and is admissible.

## 2. Symmetry reduction for the box (written out)

Let Ω = (−1,1)×(−1/2,1/2)² (translate of (0,2)×(0,1)²; kappa and beta are translation invariant). For an orthogonal Q with QΩ = Ω set (U_Q F)(x) = (det Q · h(Qx), Qᵀ g(Qx)) as in the manuscript (Sec. 3.4). U_Q preserves 𝓜, 𝓜₀ (curl(Qᵀg∘Q) = det Q · Qᵀ(curl g)∘Q, and ∫h is invariant) and both forms ‖h‖², ‖g‖². Moreover U_A U_B = U_{BA}.

1. **Reflections.** S = diag(ε₁,ε₂,ε₃) maps the origin-centred box onto itself. The U_S are commuting unitary involutions, so 𝓜₀ = ⊕_s 𝓜₀^s orthogonally, with 𝓜₀^s = {U_S F = χ_s(S) F ∀S}, χ_s(S) = ∏ ε_i^{s_i}, and both forms split. Hence kappa = max_s kappa_s. In class s, h has x_i-parity −(−1)^{s_i} and g_j has (−1)^{s_i+δ_ij}. For the representer k = D − D*χ − γe0 to lie in class s, D*χ must have the same parities: φ_j has x_i-parity (−1)^{s_i+1+δ_ij} and q has (−1)^{s_i}. So φ_j = 0 on {x_i = 0} iff s_i + δ_ij is even, q = 0 on {x_i = 0} iff s_i = 1, and γ ≠ 0 only in class 111 (h even in all variables). This is exactly the fixing in `SpaceP2`, re-derived and checked node by node (S0). All class-s integrands are reflection invariant, so ∫_Ω = 8∫_octant (exact factor 8). The class-projected representer is (1/8) Σ_S χ_s(S) U_S D, implemented through `omega`, and independently re-implemented as a sum over the 8 reflections (S7).
2. **The y↔z swap.** P (swap of x₂, x₃) maps Ω onto itself **because hi₂ = hi₃ = 1/2** (the only property used; enforced in r2/r3 by F2). With S′ = PSP⁻¹ we have U_S U_P = U_{PS} = U_{S′P} = U_P U_{S′}. For F ∈ 𝓜₀^s this gives U_S(U_P F) = χ_s(S′) U_P F = χ_{Ps}(S) U_P F with Ps = (s₁, s₃, s₂). So U_P is an isometric bijection 𝓜₀^s → 𝓜₀^{Ps} for both forms, and **kappa_s = kappa_{Ps}**. No property of m, of the balls or of the correctors enters: the certificate for class s is a statement about kappa_s, a quantity defined by the domain alone.
3. **Orbits.** Under s ↦ Ps the 8 classes form the orbits {000}, {100}, {010, 001}, {110, 101}, {011}, {111}. The representatives 000, 100, 010, 110, 011, 111 are exactly `CLASSES_BY_DOMAIN['box']`, and `CERTIFIED` requires all six. Hence kappa(box) = max over these six kappa_s ≤ kappa0. No further reduction is available: the x-permutations do not map the box onto itself.

**Octant-patch geometry.** In the centred coordinates the octant is [0,1]×[0,1/2]². Its eight vertices are (0,0,0) (the box centre), (1,0,0), (0,1/2,0), (0,0,1/2), (1,1/2,0), (1,0,1/2), (0,1/2,1/2), (1,1/2,1/2) (a box corner).
- Faces: three mirror faces x=0, y=0, z=0 (the planes x=1, y=1/2, z=1/2 of (0,2)×(0,1)²) and three outer faces x=1, y=1/2, z=1/2 (the box faces x=2 [and x=0 after reflection], y=1, z=1).
- Edges: the outer box edges are {x=1, y=1/2}, {x=1, z=1/2}, {y=1/2, z=1/2}. Edges between a mirror face and an outer face are not edges of Ω, and neither are those between two mirror faces.
- Boundary conditions:
  - m = 0 and χ = 0 on the outer faces (Dirichlet; edges and corner included because they lie in the outer faces).
  - On the mirror faces: m_i = 0 on x_i = 0 (continuity of the reflected extension m(Sx) = S m(x), hence Lipschitz) and class parity of χ.
  - Mutation tests (S0) show each of these conditions is actually enforced: a single nonzero m-value on y = 1/2, z = 1/2 or x = 1, or a nonzero m_y on y = 0, is rejected.

## 3. Weight evaluation and ball containment

Unchanged from the cube; audited against the box geometry:
- B_P = kappa0' I − W_up(T) + (phi_min − rho_up) e0e0ᵀ, with PD checked exactly (Bareiss) on 697 772 distinct matrices (1 782 878 pieces; the rebuild A8 reproduces the same piece counts per level, number of distinct matrices and minimum eigenvalue).
- phi_min uses only the bump copies whose closed ball contains the piece (exact integer test).
- rho_up adds beta c_k for every copy whose open ball B(c,R) meets the piece (exact bounding-box test, or a face-plane bound with margin 10^-10).
- Representer status (inside / outside / rim) uses the same exact tests with R' = 63/64 R.

All tests use the reflected centres S a_k, which is correct for any origin-centred box. The independent MC (S7) evaluates the true Phi(x), rho(x), C(x) = kappa0 I − W + (Phi − rho) e0e0ᵀ and the true psi_+^mu representers pointwise. In every class it finds λ_min(certified bound − G_true) > 0, which is consistent with C′ ≤ C − rho e0e0ᵀ and with the chord and Young bounds.

## 4. Self-checks (ssh:waseda-hpc; "orig" = certifier of the certificate, r2/r3 = revised)

S0 – mutation tests of the exact data checks (local machine, 16 s, all 12 refused as intended):

| mutation of `box_B20.npz` | refused by |
|---|---|
| hi claimed (1,1,1) / (1,1/2,1) / (1,1/2,1/4) | tiling (volume, boundary faces), balls (and vertices-in-octant, m on outer faces for the last) |
| domain = cube with box hi | load check "cube octant" |
| one ball radius +1/4096 / one centre with y < 0 | ball check |
| m_x ≠ 0 at one vertex on y = 1/2; m_z ≠ 0 on z = 1/2; m_y ≠ 0 on x = 1 | m = 0 on outer faces |
| m_y ≠ 0 at one vertex on y = 0 | m_i = 0 on symmetry planes |
| one tetrahedron removed | tiling |

S1/S2 – refusals and the PD floor of the exact weight:

| id | code | kappa0 | expected | outcome | wall / max RSS |
|---|---|---|---|---|---|
| S1a | orig | 0.856899468588 (its threshold) | threshold refusal | **refused** (threshold), 0.2 s | 0:00.21 / 0.06 GB |
| S1b | orig | 0.849 (below the design's float PD floor 0.8498) | refusal | **refused** (threshold) | 0:00.17 |
| S1c | r2 | **0.856921056806** (rigorous lower bound) | threshold refusal | **refused** (threshold) | 0:00.20 |
| S1d | r2 / orig | mutated hi = (1,1,1/2) labelled box | refusal | r2: **refused** at load (F2); orig: **refused** (tiling) | – |
| S2a | orig via test harness (threshold disabled) | 0.849 | exact PD check fails | **refused: B_P not PD** (min eig −1.828e-2; 20 109 186 pieces) | 4:01 / 15.4 GB |
| S2b | same | 0.8495 | same | **refused: B_P not PD** (−1.778e-2) | 3:43 / 13.3 GB |
| S2c | orig | **0.856921056806**, class 011, fresh oracle requested | not certified | **refused: B_P not PD** (min eig −1.036e-2) before any Gram | 1:41 / 2.3 GB |
| S2d | orig | 0.858 / 0.860 / 0.863 / 0.866 | – | refused, min eig −9.28e-3 / −7.28e-3 / −4.28e-3 / −1.28e-3 | ≤ 3:36 |
| S2e | orig | 0.8695 / 0.8698 / 0.8699 / 0.86995 / 0.87 | – | PD, min eig 4.76e-5 / 1.23e-5 / 2.79e-6 / 4.61e-5 / 9.61e-5 (adaptive refinement) | ≤ 2:03 / 2.5 GB |
| S2f | r2 | 0.87 build | new checks pass | pass; identical pieces and weights to the certificate | 1:48 |

Because of the PD floor (F4), no Gram computation is reachable between the lower bound and 0.866. The analogue of the cube's S3 (just above the PD floor, not certified) is therefore not meaningful for this data. S2c is the refusal at the rigorous lower bound.

S3 – corrupted correctors at 87/100 (noise of relative size 10^-2 on every free nodal value, `--corrupt 0.01`):

| id | code | classes | Gram domain | outcome (lambda_up) | wall / max RSS |
|---|---|---|---|---|---|
| S3a | orig, full certificate command + `--corrupt 0.01` | 000 (run stopped after class 000 when F3 was found; obsolete code) | all tets | 000: **6.126e7, NOT certified** | class 000 Gram 1444 s on 32 procs |
| S3b | r3 via test harness `wrap_subset.py` (Gram on every 10th tet, 117 552 956 points per class; subset Gram ⪯ full Gram in Loewner order since every per-piece integrand is PSD) | all six | 1/10 of the tets | 000: 6.22e6, 100: 6.22e6, 010: 2.47e7, 110: 2.48e7, 011: 4.02e8, 111: 4.04e8 → **all NOT certified**; `RESULT: NOT CERTIFIED` | 1:27:15 on 12 procs / 6.1 GB |
| S3c | r3, full certificate command for the binding class + `--corrupt 0.01` | 011 | all tets | 011: **3.936e9, NOT certified**; `RESULT: NOT CERTIFIED kappa(box) <= 87/100` (≈ 9.8 × the 1/10-subset value 4.02e8) | 45:32 on 50 procs / 5.0 GB (Gram 2402 s) |

S3b is a valid non-certification test for the full domain: the full certified matrix dominates the subset matrix, so its lambda_max is also > 1. As a consistency check, the subset value for class 000 (6.22e6) is about 1/10 of the full-domain value 6.13e7 of S3a.

S5 – Gram entries against alternative quadrature on sampled tetrahedra (orig code, 14 tets per class = 8 interior + 4 near outer edges/corner + tets 43712, 19461; 378 pieces, 209 rim). The certified kernel was compared with the same integrand under an independent GM s = 9 rule, max relative entry difference per class: 000 1.0e-9, 100 7.6e-10, 010 9.7e-10, 110 7.9e-10, **011 1.3e-10**, 111 4.7e-10. The finer diagnostic for class 011 (5 tets, 194 pieces) uses positive collapsed Gauss–Jacobi rules exact to degrees 19/23/27 (mutually 2e-15). It gives max |G_cert − G_exact| = 1.37e-15 (orig) and 2.83e-15 (r3), i.e. 2.4e-4 and 2.3e-4 of the respective enclosure radii. r3 against GM s = 10: 9.8e-10 relative (cancellation, as above). *Float diagnostics, not part of the proof.*

S6/S7 – end-to-end Monte Carlo of the TRUE Gram matrix. `indep_mc.py` re-implements, from the data file alone, W(m), Phi, rho, the class-projected representers (sum over the 8 reflections), the scales s_a, the P2 basis and D*. It uses stratified sampling over every tetrahedron (points proportional to volume, at least 8 resp. 4 per tet), and its batches give a standard error. Its pointwise cross-checks against the certifier's functions:
- functional lists identical; scales identical (rel. diff 0);
- representers 4.6e-15, k = D − D*χ − γe0 2.7e-14, W 0;
- J_d and I_d by 200-point Gauss–Legendre: 2e-16.

*Float, not part of the proof:*

| class | MC points (batches) | **λ_true (MC) ± s.e.** | certified main+rim | certified bound matrix | **λ_up orig** | λ_min(bound − true) | λ_min(main+rim − true) | wall / RSS |
|---|---|---|---|---|---|---|---|---|
| 000 | 20 130 504 (4) | 0.057964 ± 1.2e-6 | 0.058141 | 0.058696 | 0.058726 | +4.5e-5 | +1.5e-7 | 2:21 / 1.9 GB |
| 100 | 20 130 504 (4) | 0.058003 ± 1.2e-6 | 0.058180 | 0.058734 | 0.058772 | +4.5e-5 | +1.5e-7 | 1:51 |
| 010 | 20 130 504 (4) | 0.121838 ± 4.7e-6 | 0.122461 | 0.123207 | 0.123264 | +6.6e-5 | +1.5e-7 | 1:56 |
| 110 | 20 130 504 (4) | 0.120244 ± 4.6e-6 | 0.120851 | 0.121600 | 0.121683 | +6.6e-5 | +1.5e-7 | 2:08 |
| **011** | **100 330 608 (8)** | **0.936334 ± 1.1e-5** | 0.967281 | 0.968585 | **0.968738** | +1.0e-4 | +1.5e-7 | 8:28 / 2.3 GB (24 procs) |
| 111 | 20 130 504 (4) | 0.256589 ± 5.4e-6 | 0.259706 | 0.260234 | 0.260411 | +6.4e-5 | +1.4e-7 | 2:13 |

In the binding class 011 the true lambda_max ≈ 0.93633 (8 batches 0.93630–0.93640) is **below the certified 0.96874** by 0.032. The loss of the certified bound against the true value is 0.031 (chord bound, rims, error shift). This agrees with the design report's float value 0.935–0.937 at 0.87. The same MC matrices against the **r3** certified matrices give λ_min(r3 bound − true) = +4.5e-5 (000, 100), +6.6e-5 (010, 110), **+1.0e-4 (011)**, +6.4e-5 (111) (`compare_r3_mc.json`). The lambda_max of the certified main+rim matrices of orig and r3 agree to ≤ 4e-13 (class 011: 0.967280847375425 vs 0.967280847375112; class 000: 0.058140758925081 vs 0.058140758924976). Only λ values were compared, not individual entries. As expected, only the enclosure radii changed materially.

## 5. Re-certification with r3

Certifier **r3** = the delivered modules + `patch_r2.py` (F1, F2) + `patch_r3.py` (F3). sha256: `lc_cert2.py` `bccfc5509e0ed0f71d24a2385009025e93bc6ac35fe53327ea3aa23ed91e7a95`, `lc_cert.py` `8f59a488bee4c07c585c018bb19ed2aee8a03c62c8d986122024d2c8c3e6168b`, `lc_geom.py` `d4966540…` and `lc_core.py` `9febc673…` (both unchanged). Each change is marked `[audit r2]` / `[audit r3]`. With p = 3 (cube) data r3 computes exactly what r5 computes; r2's threshold and octant checks only refuse more.

Command (ssh:waseda-hpc, `~/App/lbbaudit/work/r3`): `lc_cert2.py run --data box_B20.npz --kappa0 87/100 --procs 50 --classes 000,100,010,110,011,111 --lr 2 --epsc 0.15 --mu 2 --corr corr_B20_{cls}.npz`. It used the same data (sha256 `7b37e68b…`) and the same six corrector files as the certificate (sha256 in `cert_r3.sha256`, identical to the certificate's). No oracle ran: the files exist and any corrector is admissible.

**Result line: `RESULT: CERTIFIED kappa(box) <= 87/100`; `beta_lower_exact_fraction` = 254950/1000000.** Params PDEG = 4, SDELTA = 4, RULES (1, 2, 3, 4, 5, 8, 9); GM s = 8, 9 machine-checked exact to degrees 17, 19. Exact data checks, tiling, B_P PD on all 1 782 878 pieces (697 772 matrices, min eig (float) 9.61e-5), and 1 175 468 422 quadrature points per class (orig: 856 516 118).

| class | N | **lambda_up (r3, Arb, rigorous)** | lambda_up (orig, not enclosed) | main+rim (float) | Young t | error shift r3 | eps_main / eps_rim r3 | Gram s (50 procs) |
|---|---|---|---|---|---|---|---|---|
| 000 | 244 | **0.058763585** | 0.058725784 | 0.058141 | 0.0126 | 6.8e-05 | 1.6e-7 / 8.9e-8 | 1717 |
| 100 | 246 | **0.058818124** | 0.058771693 | 0.058180 | 0.0126 | 8.4e-05 | 2.2e-7 / 9.3e-8 | 1448 |
| 010 | 265 | **0.123335403** | 0.123264349 | 0.122461 | 0.0071 | 1.3e-04 | 3.1e-7 / 1.4e-7 | 2069 |
| 110 | 265 | **0.121787005** | 0.121683417 | 0.120851 | 0.0071 | 1.9e-04 | 5.0e-7 / 1.5e-7 | 1918 |
| **011** | **286** | **0.968926254** (margin 0.031) | 0.968737506 | 0.967281 | 0.0022 | 3.4e-04 | 8.5e-7 / 2.4e-7 | 1693 |
| 111 | 289 | **0.260628395** | 0.260410603 | 0.259706 | 0.0040 | 3.9e-04 | 1.0e-6 / 2.5e-7 | 2108 |

Compute: wall **3:17:40** on 50 processes, max RSS of the largest process 5.7 GB, getrusage peak (self + children) 11.1 GB. The r3 bounds are slightly larger than the original ones (by ≤ 1.9e-4) only because the higher-order rule s = 9 has larger weight cancellation (Σ|w|/Σw = 1.19e3 versus 5.4e2 for s = 8), hence larger rigorous rounding bounds. The float Gram matrices are unchanged (lambda_float of class 011: 0.968584835392 in both runs).

## 6. Final verdict

1. **Delivered certificate (orig, sha256 `652bbde2…`): not rigorous as delivered.** Bug F3: the GM rules for the DD term (degree 18/16) and the Young remainder (degree 8) were not exact for the p = 4 box data, so part of the quadrature error was not enclosed. The statement it printed is nevertheless true. A posteriori, on sampled pieces the omitted error is ~10^-4 of the enclosure radius, and the corrected run reproduces every class bound within 1.9·10^-4.
2. **Corrected certificate (r3, sha256 `bccfc550…`): CERTIFIED (computer-assisted, ssh:waseda-hpc) kappa((0,2)x(0,1)^2) <= 87/100, hence beta((0,2)x(0,1)^2) >= 0.254950** (= 254950/10^6, rounded down exactly). All six classes are certified, max lambda_up = 0.968926 (class 011, margin 0.031). With the manuscript's rigorous lower bound: **0.856921056806 <= kappa(box) <= 0.87**.
3. The box generalisation itself is correct: geometry, boundary and reflection conditions, weight, ball containment, P2 fixing and six-class reduction. Its only other defects are the stale threshold (F1) and the missing domain/octant tie (F2); both are fixed in r2/r3 and neither affected this run.
4. Self-checks:
   - refusal below the PD floor and at the rigorous lower bound: **refused**;
   - corrupted correctors: **not certified** in all six classes;
   - alternative-quadrature Gram check: agreement within the enclosures;
   - independent MC: **true lambda_max in class 011 ≈ 0.93633 ± 0.00001 < 0.96874 (orig) / 0.96893 (r3)**, and bound − true PSD within noise in all classes.
5. Required manuscript and report updates:
   - replace `lbb3d_certify_box.py` by r3 and cite the r3 run (λ_up(011) = 0.968926, not 0.968737506);
   - state the Taylor degree p = 4 and rules s ≤ 9;
   - correct the PD-limit remark (F4: the certifier's exact-weight floor for this data is in (0.866, 0.8695], not 0.8498);
   - update the box threshold to 0.856921056806.
   The cube certificate (p = 3) is unaffected by F3.

## 7. Deviations

1. **Corrupted-corrector test (S3):** the full-domain test with the certificate's own command ran for class 000 only on the original certifier, which I stopped after F3 was found. On r3 the full-domain test ran for the binding class 011. The other five classes on r3 used the test harness with the Gram restricted to every 10th tetrahedron (10% of the points; a valid Loewner lower bound, so non-certification of the full run follows), not the full-domain pipeline.
2. **Refusal tests below the threshold** (S2a/b at 0.849, 0.8495) used a test harness that replaces the refusal threshold by 0 in memory, so that the exact PD check is reached. The certifier files were not modified.
3. **"Refusal at the rigorous lower bound" for the Gram path** (cube S3 analogue) is not reachable for this data: B_P is not PD at 0.856921056806 (and at every tested kappa0 ≤ 0.866), so all such runs are refused before any Gram. It was run for class 011 only (the PD check is class independent).
4. **check_gram (S5) part (2)** (per-tet Monte Carlo against the bound) was stopped after ~80 min, redundant with the global MC S7. Part (1) finished for all six classes. The finer quadrature diagnostic used 5 tets of class 011 only.
5. **MC sizes:** 1.003·10^8 points for class 011 and 2.01·10^7 for each other class; float estimates with batch standard errors, not proofs. The **smoke test** of the MC script (class 011) was launched with ntot = 2·10^4 and 1 process (172 800 points because of the per-tet minimum), not 2·10^5 / 8 procs as I first wrote in my progress notes.
6. **F3 attribution:** I first read the 1e-9 check_gram differences as quadrature error. The positive-weight diagnostic showed they are float cancellation. F3 stands on the code's degree bookkeeping and the exact-rational rule checks, and its numerical size was measured as ~10^-4 of the enclosure radius on 5 tets only (provisional for the rest of the mesh; the r3 run makes this moot).
7. **PD floor (F4)** is bracketed by builds at 10 values of kappa0, not bisected further. The floor depends on the adaptive refinement parameters (lr 2, epsc 0.15, lmax 4).
8. r3 reused the six corrector files of the delivered certificate (identical sha256). No oracle was re-run (any corrector is admissible).
9. The mutation tests (S0), the exact rule-exactness checks, the module hash comparison and the GM weight sums ran on the local machine (each < 1 min, < 2 GB). One local check (GM s = 8 exactness to degree 18) hit `timeout 58` and was killed; the s = 7 and s = 3 failures were completed.

## 8. Compute record

All runs on **ssh:waseda-hpc** in `~/App/lbbaudit` (own micromamba env `~/App/lbbaudit/env`, an explicit clone of the box env: Python 3.11, numpy 2.4.6, scipy 1.17.1, python-flint 0.9.0, scikit-sparse). Started with `setsid nohup` and polled; `free -g` read before every launch (> 1.8 TB available). ssh:hpc and ssh:a100 were not used. At most 62 of my processes were busy at any time (budget 64); max RSS of any of my processes 15.4 GB (S2a); total ≪ 400 GB.

| job | procs | wall | max RSS (largest process) |
|---|---|---|---|
| refusals / builds A1–A13, D (16 runs) | 4–32 | 0.2 s – 4:01 each | ≤ 15.4 GB |
| S3a corrupt, orig (stopped after class 000) | 32 | ~55 min | 8.7 GB |
| S5 check_gram part (1), 6 classes | 6 × 1 | 20–28 min each (part (2) stopped at ~80 min) | 3.4 GB |
| S7 independent MC, 6 classes | 24 | 8:28 (011), ~2 min each (others) | 2.3 GB |
| quadrature diagnostic (2 runs) + V | 1–2 | 10–25 min | 3.6 GB |
| **r3 re-certification, six classes** | **50** | **3:17:40** | 5.7 GB (self + children peak 11.1 GB) |
| S3b corrupt subset, r3, six classes | 12 | 1:27:15 | 6.1 GB |
| S3c corrupt full, r3, class 011 | 50 | 45:32 | 5.0 GB |

End state: **no process of mine runs on ssh:waseda-hpc** (`ps -u` shows 0 matching processes). Nothing runs locally. Left on the host: `~/App/lbbaudit` (4.2 GB: env 0.7 GB, copies of the six correctors 3.7 GB, r3 Gram matrices `r3/cert_r3_B20_all_87_100_G*.npz`, all logs). The originals in `~/App/lbbpoly/work/cert` were only read. Another user's job (`~/App/lbbLcert`) was running on the host at the same time; it is not mine and was not touched.

## 9. Files

- [lbb3d_certify_box_r3.py]({{artifact:d41a06f4-b6f6-429a-a6b3-da3db49ebce3}}) – corrected certifier r3 (`lc_cert2.py`, sha256 bccfc550…); needs `lc_cert.py` r3 and the unchanged `lc_geom.py`, `lc_core.py` from the code bundle
- [lbb3d_cert_box_B20_k87_r3.json]({{artifact:deac4023-a220-4483-b3c9-752dc8cfa2cb}}), [log]({{artifact:2a6cab27-cff3-4409-bc42-314c73c4d8d7}}), [sha256]({{artifact:284c371d-4de3-4de0-8a81-35665573bdf0}}) – the r3 certificate kappa(box) <= 87/100
- [lbb3d_box_audit_code.tgz]({{artifact:087cd548-8eb4-40ea-94ab-b9b0c0b6d587}}) – r3 modules, `patch_r2.py`, `patch_r3.py`, all audit scripts (test harnesses, check_gram_box(_r3), check_quad, indep_mc, compare_r3, mutation tests, phase scripts)
- [lbb3d_box_audit_logs.tgz]({{artifact:503d2e5e-6a24-4591-a121-a66dfe8fbda6}}) – all self-check logs and JSONs (A*, D*, B, E1, E2, MC, check_gram, quad, V, r3)
