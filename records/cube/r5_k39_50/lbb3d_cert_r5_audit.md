# Proof audit (3D, round 5): computer-assisted proof of kappa((-1,1)^3) <= 39/50

**STATUS: CERTIFIED (computer-assisted).** κ(cube) ≤ κ0 = **39/50 = 0.78**, hence β(cube)² = (1−κ)/2 ≥ 11/100 and **β(cube) ≥ 0.331662** (= 331662/10^6, rounded down; (331662·10^-6)² ≤ 0.11 < (331663·10^-6)² checked exactly).
Every step on the proof path is exact (integers / rationals) or enclosed (midpoint-radius intervals in binary64, Arb balls). Floating point without enclosure is used only to *propose* data
(correctors, refinement, Young parameter, congruence matrix). The mathematics (manuscript `lbb3d_cube.tex`, Sections 2–4, and the extensions D1–D8 below) is pen and paper.
Milestone 1 (κ0 ≤ 0.80) and the aim (κ0 ≤ 0.78) are reached; no value below 39/50 was attempted (report after milestone, as instructed).

Script: `lbb3d_certify.py` (= `lc_cert2.py`, sha256 `b3bbdff5d54ac8a9…`) with the modules `lc_cert.py`, `lc_core.py`, `lc_geom.py` (bundle `lbb3d_cert_r5_code.tgz`); Python 3.11, numpy 2.4.6, python-flint 0.9.0, scikit-sparse (oracle only), on ssh:hpc.
Data: `lbb3d_cert_data_n16_12balls.npz` (sha256 `102a1ae10feeaa95…`, identical to the float track's recommended file: 16 sectors, 68640 tetrahedra, 12 balls, multiplier m and ball weights β of the float design, unchanged).

## 0. Certified statement and margins

| class | N | λmax main+rim (float) | λmax Δ (float) | Young t | error shift | **λ_up (Arb upper bound)** | margin 1−λ_up | quadrature points | Gram time s | corrector sha256 |
|---|---|---|---|---|---|---|---|---|---|---|
| 000 | 117 | 0.456007 | 0.003033 | 0.0398 | 5.50e-06 | **0.478679866** | 0.5213 | 754510380 | 754 | `e21a01d48a7fe2b5…` |
| 100 | 125 | 0.593327 | 0.003033 | 0.0316 | 7.10e-06 | **0.616825960** | 0.3832 | 754510380 | 794 | `9c272e8a41f6f265…` |
| 110 | 135 | 0.774572 | 0.003033 | 0.0224 | 9.46e-06 | **0.798993807** | 0.2010 | 754510380 | 868 | `0450b58634056d15…` |
| 111 | 143 | 0.568849 | 0.003033 | 0.0251 | 1.24e-05 | **0.585944857** | 0.4141 | 754510380 | 952 | `57f78f8bbaef8e10…` |

Float oracle of the design track at κ0 = 0.78 (Q1 correctors, Gauss quadrature, not rigorous), for comparison: 000: 0.5139, 100: 0.6727, 110: 0.8720, 111: 0.6295. The certified bounds are *below* these values because the
corrector space (P2 on the conical mesh) and the weight (Sherman–Morrison chord form instead of a cell-wise minimum of Φ) are better; the end-to-end Monte Carlo check (§5, S6) confirms this:
the true Gram matrix of class 110 has λmax ≈ 0.7361 ≤ 0.7746 (certified matrix part) ≤ 0.7990 (certified bound).

Exact data checks of the run (all passed): mesh tiling of the octant (140325 faces, 6090 on the octant boundary), m = 0 on x_i = 1, m_i = 0 on x_i = 0, m permutation
equivariant (informational), harmonic basis (degree ≤ 3), ball conditions (R = dist, r ≤ R, R' = 63/64 R < R, β > 0), red-refinement tiling, GM rules exact (s = 1,2,3,4,5,7,8),
B_P positive definite on all 1635660 pieces (466428 distinct matrices; smallest eigenvalue (float) 0.011988, attained at the vertex/edge zone, tet 22 —
this equals the floating-point PD margin κ0 − 0.76801 of the design, i.e. the exact weights lose nothing there).

## 1. Derivation: what the verifier proves and why it implies kappa(cube) <= kappa0

Notation as in `lbb3d_cube.tex` (Sections 2-4). Omega = (-1,1)^3, F = (h, g) in M_0, |F|^2 = h^2 + |g|^2, ordering (h, g1, g2, g3), e0 = (1,0,0,0).

**(D1) Theorem reliability (manuscript, pen and paper).** If a measurable symmetric matrix field C' with 0 < C' <= C - rho e0 e0^T a.e. is given, where
C = kappa0 I - W(m) + Phi e0 e0^T, Phi = sum_k beta_k phi_k, rho >= sum_k beta_k c_k 1_{B(a_k,R_k)}, c_k >= sup_{d>p} int phi_k h_d^2 / ||h_d||^2_{B(a_k,R_k)},
and if lambda_max(G) <= 1 for G_ab = sqrt(beta_a beta_b) int k_a^T C'^-1 k_b (representers k_a of the Taylor functionals on M_0), then kappa(Omega) <= kappa0.
The proof in the manuscript uses only: Lemma mult (int h^2 - |g|^2 = int F^T W F), Lemma ball, the representer identity (rep3) and Cauchy-Schwarz with weight C'.
Nothing in it requires C' to be piecewise constant; it requires C' > 0 a.e., C' <= C - rho e0 e0^T, and int k^T C'^-1 k finite.

**(D2) Symmetry reduction (pen and paper; the needed properties of m are machine-checked).** Let m be the continuous P1 field of the data on the octant [0,1]^3, extended to the cube by m(Sx) = S m(x)
for the 8 reflections S = diag(+-1). The extension is continuous (hence Lipschitz) iff m_i = 0 on the plane x_i = 0 (machine-checked at all mesh vertices on these planes; P1 on the faces), and it vanishes on the
boundary of the cube iff m = 0 on the faces x_i = 1 of the octant (machine-checked at all vertices on these faces). For such m, Dm(Sx) = S Dm(x) S, div m(Sx) = div m(x), curl m(Sx) = det(S) S curl m(x),
hence W(Sx) = L_S W(x) L_S with L_S = diag(det S, S); the bumps and remainder balls are reflection invariant (all 8 copies of every ball are used), so C(Sx) = L_S C(x) L_S and the same holds for C'.
For a class s in {0,1}^3 the class-s fields satisfy F(Sx) = chi_s(S) L_S F(x) (chi_s(S) = prod_i eps_i^{s_i}); the representers are projected, k^s = (1/8) sum_S chi_s(S) U_S k, so every integrand
k_a^T C'^-1 k_b is reflection invariant and int_cube = 8 int_octant (exact factor 8 in the code). The 8 classes are mutually orthogonal for both quadratic forms, so kappa = max_s kappa_s; a coordinate
permutation Q maps class s onto class Qs isometrically for ||h||^2 and ||g||^2 (this does not need any property of m: the certificate for class 100 is a certificate for 010 and 001), hence the four classes
000, 100, 110, 111 suffice. Parities of the class-s fields: h has parity -(-1)^{s_i} in x_i, g_j has parity (-1)^{s_i + delta_ij}; correctors chi = (phi, q) must give D*chi of the same parity:
phi_j = 0 on {x_i = 0} if s_i + delta_ij is even, q = 0 on {x_i = 0} if s_i = 1 (P2 nodes on these planes are fixed accordingly; together with chi = 0 on x_i = 1 the reflected extension of chi is in H^1_0(Omega)^4).
On a ball centred on a symmetry plane only the harmonic polynomials with x_i-parity 1 - s_i are kept (the others have zero coefficient on class-s fields).

**(D3) Functionals and scaling (exact rationals + Arb).** For ball k (centre a_k, R_k = dist(a_k, boundary) = 1 - max_i a_ki, bump radius r_k <= R_k, representer radius R'_k = (63/64) R_k < R_k) and the
integer-coefficient harmonic polynomial P_j of degree d <= p_k (exact checks: homogeneous, harmonic, parity, (1/4pi) int_{S^2} P_i P_j = nu_j delta_ij, 2d+1 per degree), the functional is the coefficient of
P_j((x - a_k)/R_k) in h_d. Its representer is D = psi^mu P_j((x-a)/R) e0 / nu_a with mu = 2, psi = (1 - |x-a|^2/R'^2)_+, nu_a = 4 pi nu_j R'^{2d+3} R^{-2d} I_d, I_d = int_0^1 (1-t^2)^mu t^{2d+2} dt = sum_k C(mu,k)(-1)^k/(2d+3+2k)
(any radial weight supported in B(a,R') subset Omega gives a representer, by the orthogonality of homogeneous harmonics of different degree or different index on spheres centred at a). The weight is w_a = mult_k beta_k 4 pi nu_j R^3 J_d, J_d = 2 theta^{2d+3}/((2d+3)(2d+5)), mult_k = 2^{#nonzero coordinates of a_k}.
The verifier integrates the computational representer Dhat_a = psi(x-a)^mu P_j(x-a) (class-projected: sum over the 8 reflections with the exact coefficients omega in multiples of 1/8) and uses
G = S Ghat S, S = diag(s_a), s_a^2 = mult beta R^3 J_d R^{2d} / (4 pi nu_j R'^{4d+6} I_d^2) (rational / 4 pi; enclosed in Arb). For the floating-point accumulation all functional columns (representers and correctors) are
prescaled by exact powers of two 2^{k_a}, k_a = round(log2 s_a); the final test uses r_a = s_a 2^{-k_a} (exact rescaling in Arb).

**(D4) Weight on a piece (exact).** The octant is tiled by the 68640 tetrahedra T of the data (machine-checked: non-degenerate, total volume 1, every face shared by two tetrahedra on opposite sides or lying in the
boundary of the octant). Each T is tiled by sub-tetrahedra P (pieces; red refinement, exact dyadic barycentric vertices; per T the volumes sum to |T|, checked exactly in binary; the 8-children tiling of
the red refinement is checked exactly). On P:
* W_up(T) = round(W_T 2^50)/2^50 + 2^-49 I >= W_T (W_T exact rational from the integer data; Gershgorin on the rounding error).
* Phi_poly(x) = sum over the bump copies whose closed ball contains P (exact integer test, all four vertices) of beta (1 - |x - c|^2/r^2) <= Phi(x) on P;
  phi_min <= min_P Phi_poly (minimum of a concave polynomial over a tetrahedron at a vertex), phi_max >= max_P Phi_poly.
* rho_up = sum over the copies whose open remainder ball B(c,R) meets P of beta c_k (disjointness decided exactly in integers via the bounding box, or by a face-plane lower bound of dist(c,P) >= R + margin),
  c_k = 2 theta^{2p+5}/(2p+7) (Lemma ball(b) with the paraboloid bump; theta = r/R).
* B_P = kappa0' I - W_up(T) + sigma e0 e0^T with kappa0' = floor(kappa0 2^50)/2^50 <= kappa0 and sigma = floor((phi_min - rho_up) 2^50)/2^50 - 2^-50; B_P is an integer matrix / 2^50;
  **positive definiteness is checked exactly** (fraction-free Bareiss elimination; all four leading principal minors > 0).
* C'(x) := B_P + psi_P(x) e0 e0^T with psi_P = Phi_poly - phi_min_true >= 0 (in the code psi uses the computed phi_min, and B_P uses sigma <= phi_min - rho_up, so C' <= C - rho_up e0e0^T and C' >= B_P > 0).
* Sherman-Morrison: C'(x)^-1 = B^-1 - g(psi) u u^T, u = B^-1 e0, g(psi) = psi/(1 + psi b00), b00 = (B^-1)_00 > 0. g is concave with g(0) = 0, so on [0, psi_max] g(psi) >= lam psi with
  lam = 1/(1 + psi_max b00); the code uses lam <= 1/(1 + psi_max_up b00_up). Hence **C'(x)^-1 <= M - lam psi(x) u u^T** with M = B^-1 = adj(B)/det(B) **exact rational** (enclosed entrywise), u = M e0.
  Consequently every Gram integrand is a polynomial on P.

**(D5) Correctors.** chi = (phi_1, phi_2, phi_3, q) continuous P2 on the conical mesh with dyadic nodal values (integers / 2^q, read from the corrector file; the verifier checks that all fixed nodal values
vanish), plus gamma e0 in class 111 (k = D - D*chi - gamma e0; int F.e0 = 0 on M_0). D*chi = (div phi, curl phi + grad q) is linear on every T (P2 gradients with the exact barycentric gradients of T).

**(D6) Gram integrals (exact rules, interval arithmetic).** With K = Dhat e0 - c, c = D*chi + gamma e0, Y0 = (M c)_0 and u = M e0 (so u^T c = Y0, u_0 = M00):
K^T (M - lam psi u u^T) K = (M00 - lam psi M00^2) Dhat Dhat^T - 2 sym[ Dhat (Y0 (1 - lam psi M00))^T ] + [ c^T M c - lam psi Y0 Y0^T ].
Degrees on P: Dhat 2 mu + 3 = 7, c 1, psi 2: the three terms have degree <= 16, 10, 4 (14, 8, 2 if psi = 0) and are integrated with Grundmann-Moeller rules s = 8, 5, 2 (7, 4, 1), i.e. of degree 17, 11, 5 (15, 9, 3);
the rules are rational and their exactness up to degree 2s+1 is **machine-checked in exact rational arithmetic on all barycentric monomials** (and failure at degree 2s+2).
All point coordinates, weights, basis values, representers, psi and M are midpoint-radius intervals; every accumulated product carries an entrywise error bound (gamma_n bounds for the BLAS products,
radii of the factors, final float summation); G_hat in [G_mid - eps, G_mid + eps] entrywise.

**(D7) Rims of the representer spheres (Young).** A piece P whose status for some active sphere |x - c| = R' is undecided (not inside the closed ball, not disjoint from the open ball) is a rim piece.
On a rim piece Dhat is replaced by a polynomial branch Dhat^poly (for each undecided copy: the polynomial if the centroid of P is inside the sphere, else 0), Dhat = Dhat^poly + E, and
E(x) = sum_c e_c(x) v_c(x) with v_c(x) = (omega_{c,a} P_{j(a)}(x - c))_a (polynomial) and |e_c| <= ebar_c = sup_P |psi_+^mu - branch| <= max(0, d2max/R'^2 - 1)^mu (polynomial branch) or
max(0, 1 - d2low/R'^2)^mu (zero branch). For y in R^N: (K y)^T C'^-1 (K y) <= (1+t) (K^poly y)^T C'^-1 (K^poly y) + (1 + 1/t) (C'^-1)_00 (E.y)^2, (C'^-1)_00 <= b00, and
(E.y)^2 <= n_P sum_c ebar_c^2 (v_c.y)^2 (Cauchy-Schwarz over the n_P undecided copies). Hence
G <= S (G_main + (1+t) G_rim + (1+1/t) G_Delta) S with G_Delta = sum_rim b00 n_P sum_c ebar_c^2 int_P v_c v_c^T (degree 6, exact rule s = 3),
with the same branch used in all three terms of (D6). (A cruder trace bound delta I, delta = trace(S G_Delta S)-type, is also computed and reported, not used.)

**(D8) Final test (Arb).** A = R (G_mid,main + (1+t) G_mid,rim + (1+1/t) G_mid,Delta) R is formed in Arb (R = diag(r_a), r_a = sqrt(q_a / 4 pi) 2^{-k_a}); then
G <= A + [ (eps_main + (1+t) eps_rim + (1+1/t) eps_Delta) sum_a r_a^2 ] I (entrywise errors: |y^T R E R y| <= eps (sum r_a |y_a|)^2 <= eps |r|^2 |y|^2); t is chosen in floating point.
lambda_max(A) is bounded by Gershgorin after the congruence with the floating-point eigenvector matrix V (exact dyadic): with Y = V^T A V and Gg = V^T V in Arb,
lambda_max(A) <= max_i (Y_ii + sum_{j != i} |Y_ij|) / (Gg_ii - sum_{j != i} |Gg_ij|) provided all denominators are > 0 (generalised Gershgorin for the pencil (Y, Gg), largest eigenvalue >= 0).
The class is certified if the resulting Arb upper bound is < 1.


## 2. Step-by-step enclosure table

| step | what is checked / enclosed | code (`lc_cert2.py` unless stated) | arithmetic |
|---|---|---|---|
| data | integer mesh vertices (scale 2^-23), tetrahedra, multiplier nodal values (scale 2^-30), ball centres / radii (2^-12), beta (2^-10), harmonic polynomials (integer coefficients, exact nu) | `Data` (`lc_cert.py`) | exact integers / rationals |
| tiling of the octant | non-degenerate tets, sum of volumes = 1, face matching with opposite sides, boundary faces on the octant boundary | `mesh_checks` (`lc_geom.py`) | exact integers |
| multiplier | m = 0 at all vertices on x_i = 1; m_i = 0 at all vertices on x_i = 0 (continuity of the reflected extension); permutation equivariance (informational) | `multiplier_checks` (`lc_geom.py`) | exact integers |
| harmonic basis | homogeneous, harmonic, parity, sphere-orthogonal with the stated nu, 2d+1 per degree | `harmonic_checks` (`lc_cert.py`) | exact rationals |
| balls | R_k = dist(a_k, boundary), 0 < r_k <= R_k, R'_k = (63/64) R_k < R_k, beta_k > 0 | `ball_checks2` | exact rationals |
| W_T | W(grad m) on every tet exactly (adjugate formula), W_up = round(2^50 W)/2^50 + 2^-49 I >= W (Gershgorin on the rounding error) | `W_exact` (`lc_geom.py`) | exact integers |
| pieces | red refinement of every tet (8-children tiling checked exactly on the reference tet; per tet sum of 8^-level = 1, exact in binary) | `_refine_tet`, `red_tiling_check`, `build2` | exact integers / dyadics |
| Phi_poly, phi_min, phi_max, rho_up, sphere status | containment in closed bump balls and disjointness from open remainder / representer balls decided exactly (integer squared distances, bounding box) or by a face-plane distance bound with margin 1e-10; phi_min, phi_max, rho_up as rounded-outward floats | `piece_data`, `d2_exact`, `face_planes` | exact int64 + outward-rounded floats |
| B_P positive definite | B_P = kappa0' I - W_up + sigma e0e0^T as integer / 2^50; all leading principal minors > 0 (Bareiss) | `build2`, `pd_bareiss` (`lc_core.py`) | exact Python integers |
| B_P^-1 | adj(B)/det(B) exactly (Fractions), enclosed entrywise | `_inv_enclose` | exact rationals -> intervals |
| chord factor lam_P | lam <= 1/(1 + psi_max b00) (outward rounding) | `build2` | outward-rounded floats |
| quadrature rules | Grundmann-Moeller rules s = 1,2,3,4,5,7,8: exact for degree 2s+1, checked on all barycentric monomials (exact rationals) | `gm_rule`, `gm_check` (`lc_core.py`), `Rules2` | exact rationals |
| corrector | P2 nodal values = integer / 2^q, fixed (boundary/parity) values checked to vanish; exact power-of-two column prescaling | `load_corr2`, `setup_class2` | exact dyadics |
| Gram integrals | three-term polynomial integrand (D6), interval evaluation of points, weights, barycentric gradients, representers psi^mu P_j, psi, B^-1; entrywise error bounds for every product and sum | `verify_tets`, `Acc` (`lc_cert.py`), `apply_Mia`, `eval_D` (`lc_cert.py`) | midpoint-radius intervals (binary64, round to nearest, radii inflated) |
| rims | branch per undecided sphere, ebar_c, matrix remainder Delta (exact rule s = 3) | `rim_branch`, `verify_tets` | intervals |
| final test | A = S (Gm + (1+t) Gr + (1+1/t) Gd) S in Arb (s_a = sqrt(q_a/(4 pi)) 2^-k_a), shift for all entrywise error bounds, Gershgorin after congruence, decision lambda_up < 1 | `final_lambda2` | Arb balls (python-flint 0.9.0, 128 bits) |

Floating point without enclosure occurs only in the oracle (`run_oracle2`: assembly and CHOLMOD solve of the corrector systems, which only *propose* the dyadic corrector values that the verifier then uses exactly),
in the choice of the refinement of the pieces and of the Young parameter t (any choice is admissible), in the eigenvector matrix V used for the congruence (used as an exact dyadic matrix), and in log output.

## 3. Trust base (not machine-checked)

* The mathematics of `lbb3d_cube.tex`: Theorem 2.1 (Friedrichs-Velte formulation), Lemma T and Lemma mult (multiplier identity, including the truncation argument for m vanishing on the boundary), Lemma ball,
  the representer identity (rep3), Theorem reliability, and the symmetry reduction of Section 4.4. They are pen-and-paper statements; the 3D reliability theorem is not formalised.
* The extensions written down in section 1 of this audit: (D1) C' need not be piecewise constant; (D2) reflection extension of m and of the correctors, class parities, factor 8, permutations;
  (D3) representers with psi^mu (mu = 2) on B(a, R'), R' < R, and the scaling; (D4) Sherman-Morrison + chord bound; (D6) the three-term decomposition; (D7) the Young splitting with the matrix remainder;
  (D8) Gershgorin for the pencil (Y, V^T V).
* The implemented formulas (the code is the specification of the computation: e.g. the red-refinement children, the P2 basis gradients, the D* pattern, the GM nodes) and the software stack:
  CPython 3.11 integers and `fractions`, numpy 2.4 / OpenBLAS (IEEE binary64, round to nearest; the error bounds assume that every BLAS dot product is a sequence of rounded operations, possibly with FMA),
  python-flint 0.9.0 (FLINT/Arb), CHOLMOD (oracle only, not on the proof path), process forking.


## 4. Data and sizes

* Octant mesh: 13281 vertices, 68640 tetrahedra (conical mesh from the cube vertex, 16 sectors per edge, 32 radial steps from 1/256, 8 layers; data of the float design).
* Pieces: 1635660 sub-tetrahedra, per refinement level [57084, 14796, 552252, 486024, 525504] (refinement driven by: representer-sphere rims to level 2; chord loss m·c/(4(1+c/2)) > 0.15 to level 3;
  remainder-sphere crossings where ρ costs more than half the local PD margin (margin < 0.05) to level 4). Rim pieces: 984696 (class independent).
* Balls: 12 (centres on (1/4)Z³ with max-coordinate ≤ 1/2), all 8 reflected copies; Taylor degree p = 3 (16 harmonic polynomials per ball off the symmetry planes); N = 117 / 125 / 135 / 143 functionals.
* Correctors: continuous P2 on the conical mesh, 392985 dofs per class (≈356296 free) + γ (class 111); nodal values integer / 2^q (q = 53–56); four files of 238–263 MB, kept on ssh:hpc
  (`/mnt/ssd2T-2/lbbcert/r5/w2/corrM2_{000,100,110,111}.npz`), identified by sha256 in `corr_sha256.txt` and in the certificate JSON.

## 5. Self-checks (all on ssh:hpc)

| id | check | expected | outcome | log |
|---|---|---|---|---|
| S1 | κ0 = 0.767204561906 (= the enclosed lower bound) and κ0 = 0.76 | refused before any computation | **refused**: `CHECK FAILED: refused: kappa0 = 383602280953/500000000000 is not above the enclosed lower bound…` | `clean_sc1_refuse_lower.log`, `clean_sc1b_refuse_lower.log` |
| S2 | κ0 = 0.7675 (above the lower bound, below the PD limit 0.76801 of the multiplier data) | refused: C' not PD | **refused**: `refused: B_P (hence C') is not positive definite on every piece at kappa0 = 307/400 (min eigenvalue -5.116e-04)` | `clean_sc2_refuse_pd.log` |
| S3 | just above the PD limit, κ0 = 7681/10000, class 110 (same correctors) | not certified | λ_up = 3.3405 → **NOT CERTIFIED** | `clean_sc3_below.log` |
| S4 | deliberately corrupted correctors (independent noise of relative size 10^-2 on every free nodal value), class 110, κ0 = 0.78 | not certified | λ_up = 9.868e+06 → **NOT CERTIFIED** | `clean_sc4_corrupt.log` |
| S5a | certified kernel (degree-split, exact rules, intervals) vs the same integrand with an independent GM rule s = 9, 12 sample tets (600 pieces, 376 rim) | agreement to rounding | max relative entry difference 3.7e-13 | `clean_sc5_check_gram.log` |
| S5b | bound Gm + (1+t)Gr + (1+1/t)Gd vs the TRUE integrand (pointwise C(x)^-1 with true Φ, ρ(x), ψ₊²), Monte Carlo 4·10^5 points per tet, same 12 tets | λmin(bound − true) ≥ −noise | λmin = 1.73e-13 (relative 4.3e-09) | `check_gram_110.json` |
| S6 | end-to-end: TRUE Gram matrix of class 110 over the whole octant by stratified Monte Carlo (30496896 points, every tet), independent of pieces, chord, rules and rims | λ_true ≤ certified | λ_true ≈ 0.7361; certified matrix part 0.7746; λmin(certified − true) = 6.9e-07; λ_up = 0.7990 | `clean_sc6_check_global.log`, `check_global_110.json` |

S3 and S4 are failures of the verifier to certify, not proofs that κ exceeds those values. S5/S6 are floating-point plausibility checks of the implementation, not part of the proof.
Before the final run the development runs on class 110 showed the effect of each ingredient (logs included): μ = 1 representers with a trace Young bound (λ_up = 22.3, `clean_t110B_k78.log`),
μ = 1 with the matrix remainder (λ_up = 1.514, `clean_t110C_k78.log`), μ = 2 and rim level 2 (λ_up = 0.8098 without, 0.7990 with the power-of-two prescaling of the error bounds, `clean_t110M2_k78.log`, final run).

## 6. Departures from the task specification, and open items

1. **Correctors are P2 on the conical multiplier mesh, not Q1 on a Cartesian grid.** Exact (tet ∩ box) clipping was implemented and tested, but the conical tets are slivers: a single interior tet
   produces 5·10³–1.7·10⁴ exact fragments against the 1/64 grid (≈10^8 pieces in total), which is infeasible. With P2 on the mesh itself every piece is a sub-tetrahedron of one mesh tetrahedron and no clipping is needed.
   A test with Q1 correctors set to zero in an edge zone (float, design track's code) failed class 111 (λ = 1.052 at 0.78) and was abandoned.
2. **The weight is not piecewise constant**: C'(x) = B_P + ψ_P(x) e0e0^T with B_P exact and PD (exact leading minors on every piece) and ψ_P ≥ 0 quadratic; the Gram integrand is made polynomial by the exact
   Sherman–Morrison formula and the chord bound of a concave function (D4). Theorem reliability needs only 0 < C' ≤ C − ρ e0e0^T a.e. (D1). The float track's `Phi_low` array is not used (recomputed exactly).
3. **Representers use ψ² (μ = 2)** with R' = (63/64)R < dist(a, ∂Ω) ("or a power of it" in the task); in the float oracle μ = 2 changes λ by < 2·10^-3 in every class (e.g. 110: 0.8720 → 0.8709).
4. **Rims**: Young's inequality with a *matrix* remainder (D7) instead of δI; the trace bound δ (reported as `delta_trace_bound`, ≈ 0.07–0.08) is not used.
5. **Corrector files (≈1 GB) are not delivered as artifacts**; they stay on ssh:hpc with sha256 recorded. They are data proposed by the floating-point oracle; anyone re-running the oracle obtains
   correctors that are equally admissible but not bit-identical. The certificate refers to the stored files.
6. Only the recommended 16-sector data were used; the 32-sector data (tighter PD limit 0.76764) and κ0 < 0.78 were not attempted. The PD margin at 0.78 is 0.012 and the binding class 110 has margin 0.20,
   so smaller κ0 should be certifiable with the same data (not run).
7. The independent Gram checks (S5, S6) were run for class 110 only; S3/S4 only for class 110.
8. Not machine-checked: the trust base of §3 (no Lean formalisation of the 3D reliability theorem).

## 7. Compute record

* ssh:hpc, workdir `/mnt/ssd2T-2/lbbcert/r5` (`w1`: clipping counts, `w2`: certificate and checks, `fexp`: float oracle experiments with the design track's script). Python env `/mnt/ssd2T-2/lbb2d_poly/env` (read only).
* Certificate run: 30 processes, wall 1:12:56, user CPU 101347 s (average 24.4 cores), max RSS of the largest process 22.2 GB (`/usr/bin/time`); per class: oracle ≈ 2.5 min (assembly) + 25 s (CHOLMOD), Gram 754–952 s, final test < 1 s.
* Self-checks: S2 build 191 s; S3 2686 s and S4 2030 s (14 processes each, concurrently with S5 = 1 process); S6 79 s (29 processes, max RSS 1.0 GB).
* Development: float oracle experiments (4 + 2 configurations, 8 processes × 4 threads each), exact-clipping counts (stopped), build diagnostics, three class-110 development runs.
* Limits: at most 30 of my processes at a time, except **one overlap of about one minute** (a 24-process verify was started while the 32-thread float experiment was still running; it was stopped
  immediately and restarted later); memory of my jobs stayed far below 60 GB in all spot readings (`free -g`: at most 20 GB used on the host during the runs).
* Local machine: editing, syntax checks and smoke tests on 1–4 tetrahedra; every local run was below 30 s except **one smoke test that hit `timeout 30` and was killed at 30 s**; the smoke tests that build the
  P2 space with a random corrector array (0.42 GB) may have had a transient peak of about 1 GB (not measured).
* End state: no process of mine is running on ssh:hpc (checked with `ps -u`); the upload staging directory under `/home/xfliu/scratch2` was removed; results remain in `/mnt/ssd2T-2/lbbcert/r5`.

## 8. Files

Artifacts of this round: `lbb3d_certify.py` (verifier main module), `lbb3d_cert_r5_code.tgz` (all modules, self-check scripts, run scripts), `lbb3d_cert_data_n16_12balls.npz` (exact input data),
`corr_sha256.txt` (hashes of the corrector files and of the data), `lbb3d_cert_r5_certified.json` (certified statement, sizes, margins, compute), `lbb3d_cert_r5_logs.tgz` (run and self-check logs, result JSONs), this audit.
