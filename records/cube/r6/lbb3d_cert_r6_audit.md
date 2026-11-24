# Proof audit (3D, round 6): kappa((-1,1)^3) <= 96/125 = 0.768

**STATUS: CERTIFIED (computer-assisted).** κ(cube) ≤ κ0 = **96/125 = 0.768**, hence β(cube)² = (1−κ)/2 ≥ 0.116 and **β(cube) ≥ 0.340587** (= 340587/10^6, rounded down; (340587·10^-6)² ≤ 0.116 < (340588·10^-6)² checked exactly).
Certified on the 32-sector / 22-ball float data (`lbb3d_cert_data_v2_tight_n32_22balls.npz`, sha256 `f1ff217aae1403f9…`) on **ssh:waseda-hpc**, all four symmetry classes, correctors re-optimised at 0.768.
Same pipeline and same rigour as round 5 (`lbb3d_cert_r5_audit.md`): verifier `lc_cert2.py` sha256 `b3bbdff5d54ac8a9…` (unchanged since r5; modules `lc_cert.py`, `lc_core.py`, `lc_geom.py` unchanged), with r5 parameters (LR = 2, EPSC = 0.15, μ = 2, R' = 63/64 R).
Every step on the proof path is exact (integers / rationals) or enclosed (midpoint-radius intervals in binary64, Arb balls); floating point only proposes the correctors, the refinement, the Young parameter and the congruence matrix.
The mathematics (manuscript Sections 2–4 and the extensions D1–D8 below) is pen and paper.

## 0. Certified statements of round 6 (every row: all four classes certified, λ_up = Arb upper bound of λmax(G_up))

| data | κ0 | β ≥ (rounded down) | λ_up 000 / 100 / 110 / 111 | N per class | pieces | P2 dofs per class | min eig B_P (float, exact PD check passed) | host |
|---|---|---|---|---|---|---|---|---|
| n32 | 96/125 = 0.7680 | **0.340587** | 0.691571 / 0.779146 / 0.918489 / 0.646376 | 277 / 285 / 295 / 303 | 4,484,238 | 773,625 | 3.554e-04 | waseda-hpc |
| n16 | 7681/10000 = 0.7681 | **0.340514** | 0.579795 / 0.711870 / 0.888735 / 0.659697 | 117 / 125 / 135 / 143 | 3,653,046 | 392,985 | 8.836e-05 | hpc (000,100) + waseda-hpc (110,111) |
| n16 | 1537/2000 = 0.7685 | **0.340220** | 0.549090 / 0.686248 / 0.867190 / 0.645612 | 117 / 125 / 135 / 143 | 3,464,214 | 392,985 | 4.884e-04 | hpc (000,100) + waseda-hpc (110,111) |
| n32 | 1537/2000 = 0.7685 | **0.340220** | 0.672943 / 0.762010 / 0.903264 / 0.635566 | 277 / 285 / 295 / 303 | 4,371,174 | 773,625 | 8.554e-04 | waseda-hpc |
| n16 | 769/1000 = 0.7690 | **0.339852** | 0.541777 / 0.679638 / 0.861149 / 0.641542 | 117 / 125 / 135 / 143 | 3,373,788 | 392,985 | 9.884e-04 | waseda-hpc |
| n16 | 77/100 = 0.7700 | **0.339116** | 0.532171 / 0.670409 / 0.852326 / 0.634270 | 117 / 125 / 135 / 143 | 3,204,276 | 392,985 | 1.988e-03 | hpc |

Tasks: (1) n16 at 0.770 and 0.769 with re-optimised correctors: **both certified**. (3) n32 at 0.7685: **certified**; n32 at 0.768: **certified** (margin in the binding class 110: 1 − λ_up = 0.0815).
Additionally (not requested): n16 at 0.7685 (re-optimised correctors) and n16 at 0.7681 = PD floor + 0.0001 (with the 0.7685 correctors re-used — any corrector is admissible), both certified.
The PD floors of the multiplier data are 0.768012 (n16) and 0.767645 (n32); the enclosed lower bound is κ ≥ 0.767204561906, so the remaining gap is 0.768 − 0.7672046 = 8.0·10^-4 (n32), of which 4.4·10^-4 is the floor of the 32-sector conical multiplier.

**How classes were combined.** In round 6 each class ran in its own process (n16 0.770 was one four-class run). A statement is made only by `combine_classes.py`, which requires: classes 000/100/110/111 present and certified with λ_up < 1, no corruption,
identical script/module/data hashes, κ0 and parameters in all runs, and all exact build checks passed in every run (tiling, multiplier, harmonic basis, balls, red refinement, B_P PD). For n16 at 0.7685 and 0.7681
classes 000/100 ran on hpc and 110/111 on waseda-hpc (identical code and identical package versions, see §5); the n16 0.7685 hpc run was stopped by me after its class-100 result had been written (classes 110/111 of
that run would have duplicated the waseda runs), so its JSON has no wall-time field.

## 1. Self-checks (all four classes)

| id | check | data / κ0 | expected | outcome (λ_up 000 / 100 / 110 / 111, or message) |
|---|---|---|---|---|
| S1 | refusal at the enclosed lower bound κ0 = 0.767204561906 (all four classes requested) | n16 and n32 | refused before any computation | n16: `CHECK FAILED: refused: kappa0 = 383602280953/500000000000 is not above the enclo…`; n32: same message |
| S2 | refusal just below the PD floor | n16 at 0.768 (floor 0.768012); n32 at 0.7676 (floor 0.767645) | refused: C' not PD | n16: `refused: B_P (hence C') is not positive definite on every piece at kappa0 = 96/125 (min eigenvalue -1.164e-05)`; n32: `refused: B_P (hence C') is not positive definite on every piece at kappa0 = 1919/2500 (min eigenvalue -4.464e-05)` |
| S4a | corrupted correctors (independent noise of relative size 10^-2 on every free nodal value) | n16, κ0 = 0.769 | not certified | 1.38e+06 / 5.56e+06 / 9.05e+07 / 9.01e+07 → **all NOT CERTIFIED** |
| S4b | corrupted correctors | n16, κ0 = 0.7685 | not certified | 2.51e+06 / 1.01e+07 / 1.64e+08 / 1.63e+08 → **all NOT CERTIFIED** |
| S4c | corrupted correctors | n32, κ0 = 0.7685 | not certified | 2.17e+07 / 8.82e+07 / 1.41e+09 / 1.42e+09 → **all NOT CERTIFIED** |
| S3 | near the floor with re-used correctors | n16, κ0 = 0.7681 (floor + 1e-4), 0.7685 correctors | (informative) | 0.58 / 0.712 / 0.889 / 0.66 → all four pass: an additional certificate (row n16 0.7681 above), not a failure |
| S6 | end-to-end: TRUE Gram matrix of class 110 over the whole octant, stratified Monte Carlo (~3·10^7 points), independent of pieces, chord bound, rules and rims | n16 0.769; n32 0.768 | λ_true ≤ certified | n16 0.769: λ_true ≈ 0.7907 ≤ certified matrix part 0.8359 ≤ λ_up 0.8611; n32 0.768: λ_true ≈ 0.8051 ≤ 0.8575 ≤ λ_up 0.9185 (λmin(certified − true) = 1.7e-07) |

The "failure just below the floor" requested is S2 (below the floor the verifier must refuse: B_P is not positive definite). Just above the floor (S3) the verifier does *not* fail on n16, which shows that the n16
certificate is limited by the multiplier floor, not by the functionals. S4 was run at 0.769 and 0.7685 (n16) and at 0.7685 (n32), **not at the headline κ0 = 0.768** (same code and data; see deviations).
S3/S4 failures are failures of the verifier to certify, not proofs that κ exceeds those values; S6 is a floating-point plausibility check, not part of the proof.

## 2. Compute record (wall time and peak memory from `/usr/bin/time -v`, maximum RSS of the largest process; Gram = enclosed Gram stage of each class, s)

| certificate | run (log) | wall | max RSS GB | Gram s | CHOLMOD factor+solve s |
|---|---|---|---|---|---|
| n32_k768 | cert_n32_k768_c000 | 5:03:49 | 45.0 | 15776 | 96 |
| n32_k768 | cert_n32_k768_c100 | 5:00:40 | 45.86 | 15494 | 110 |
| n32_k768 | cert_n32_k768_c110 | 5:12:26 | 46.5 | 16215 | 114 |
| n32_k768 | cert_n32_k768_c111 | 5:16:35 | 48.24 | 16453 | 110 |
| n16_k7681 | sc3_nearfloor_k7681_c000 | 45:18.17 | 3.3 | 2456 |  |
| n16_k7681 | sc3_nearfloor_k7681_c100 | 46:54.78 | 3.46 | 2552 |  |
| n16_k7681 | sc3_nearfloor_k7681_c110 | 1:26:47 | 3.59 | 4898 |  |
| n16_k7681 | sc3_nearfloor_k7681_c111 | 2:02:40 | 3.61 | 6883 |  |
| n16_k7685 | cert_k7685 | killed after 100 (see note) | n/a | 1259, 1466 | 24, 26 |
| n16_k7685 | cert_k7685_c110 | 1:13:44 | 16.22 | 3512 | 34 |
| n16_k7685 | cert_k7685_c111 | 1:19:56 | 17.44 | 3871 | 35 |
| n32_k7685 | cert_n32_k7685_c000 | 3:07:37 | 45.25 | 9286 | 111 |
| n32_k7685 | cert_n32_k7685_c100 | 3:19:06 | 45.93 | 9993 | 111 |
| n32_k7685 | cert_n32_k7685_c110 | 3:16:00 | 46.49 | 9770 | 110 |
| n32_k7685 | cert_n32_k7685_c111 | 3:38:27 | 48.15 | 11078 | 114 |
| n16_k769 | cert_k769_c000 | 1:10:00 | 16.21 | 3457 | 25 |
| n16_k769 | cert_k769_c100 | 1:12:01 | 16.23 | 3559 | 25 |
| n16_k769 | cert_k769_c110 | 1:17:34 | 16.88 | 3890 | 26 |
| n16_k769 | cert_k769_c111 | 1:24:30 | 17.6 | 4268 | 25 |
| n16_k770 | cert_k770 | 2:10:41 | 21.78 | 1426, 1456, 1558, 1770 | 25, 27, 27, 27 |

* waseda-hpc (luzin2, 224 logical cores): my jobs used at most 96 cores at a time (8 × 12 or 4 × 9 + 4 × 12 + … processes) and at most ≈ 172 GB in total (sum of proportional set sizes, measured several times;
  the summed RSS overcounts the fork-shared pages). Other tracks shared the host (load up to ≈ 150), which slowed the n32 0.768 Gram stages (≈ 15.5–16.5 ks at 9 processes per class).
* hpc: at most 26 processes of mine (n16 0.770 four-class run, n16 0.7685 classes 000/100, self-checks), memory of my jobs ≤ ≈ 35 GB (sum of PSS measured 16 GB during the 0.770 run; largest process 21.8 GB).
* Local machine: only editing, combining JSONs and writing reports (all < 30 s, < 1 GB).
* End state: no process of mine is running on hpc or waseda-hpc (checked with `ps`; two `lc_cert2.py` processes seen on waseda belong to another track in `/home/xfliu/App/lbbpoly`). Upload staging directories were removed.
  Disk: waseda `/home/xfliu/App/lbbcert_r6` 11 GB (env + 10.7 GB of corrector files), hpc `/mnt/ssd2T-2/lbbcert/r6` 1.5 GB.

## 3. Data, code and corrector hashes

* n16 data sha256 `102a1ae10feeaa9515062369d0e489bc11beb826bdd795bcbb24caa8d93f563d`; n32 data sha256 `f1ff217aae1403f903e30456de7e16935c8a3f2d994e3d8f0420ff64e0a66d0d`.
* Code: `lc_cert2.py` `b3bbdff5d54ac8a974c53d5d54f085aa76cd213e95d4600b323dda8093e15ce6`, `lc_cert.py` `840871bd5c5561090652bce010fd7c32c8ba05b52a6bb34f67d1a9f5f56e03e5`, `lc_core.py` `9febc673fe91198be569a21206ace25a13ed9404b018363f02e7076f18c1b7d2`, `lc_geom.py` `17b7e7d44dbad819927173e1ca6f464697de6bd1a1d6812ca0e692138f135b02` (identical to r5).
* Corrector files (exact data of the certificates; kept on the hosts, not artifacts): see `corrector_sha256` per certificate in `lbb3d_cert_r6_certified.json`; headline: `corrN32_768_000.npz` 4e6c92108de0950c…, `corrN32_768_100.npz` dcbf17a012e4a1d6…, `corrN32_768_110.npz` df589601784f0bc6…, `corrN32_768_111.npz` c9e73f5e008b45c7… in `/home/xfliu/App/lbbcert_r6/work` on waseda-hpc.

## 4. Environments

* waseda-hpc: `{'python': '3.11.18', 'numpy': '2.4.6', 'scipy': '1.17.1', 'python_flint': '0.9.0', 'scikit_sparse': '0.5.1'}`; private micromamba environment `/home/xfliu/App/lbbcert_r6/env` (conda-forge, created for this round; no system packages modified).
* hpc: `{'python': '3.11.18', 'numpy': '2.4.6', 'scipy': '1.17.1', 'python_flint': '0.9.0', 'scikit_sparse': '0.5.1'}`; environment `/mnt/ssd2T-2/lbb2d_poly/env` (read only, as in r5). Identical Python / numpy / scipy / python-flint versions on both hosts.

## 5. Departures and open items

1. Classes were verified in separate processes (and for n16 0.7685 / 0.7681 on two hosts); the four-class statement is produced by `combine_classes.py` from the per-class JSONs (§0), not by a single run.
2. Corrupted-corrector checks were not repeated at the headline κ0 = 0.768 (run for all four classes at n16 0.769, n16 0.7685 and n32 0.7685 with the same code); refusal checks S1/S2 cover both data sets.
3. n16 at 0.7681 re-uses the correctors optimised at 0.7685 (admissible: the reliability theorem holds for any corrector).
4. β at 0.769 is 0.339852 rounded down (task text: 0.339853, rounded to nearest; √0.1155 = 0.3398529…).
5. As in r5: correctors P2 on the conical mesh, non-constant weight B_P + ψ e0e0^T with Sherman–Morrison chord bound, ψ² representers, matrix Young remainder; mathematics not machine-checked (trust base §B).
6. Corrector files (10.7 GB on waseda, 1.4 GB on hpc) are not artifacts; identified by sha256.

---
# Appendix A. Derivation (unchanged from round 5)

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


# Appendix B. Enclosure table and trust base (unchanged from round 5)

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

