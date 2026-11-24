# Rigorous lower bound for the inf-sup constant of the Fichera domain: kappa(Om_F) <= 169/200 (fallback 17/20)

Domain Om_F = (-1,1)^3 \ [0,1]^3. Certifier: the matrix-weight multiplier certifier of `lbb3d_cube.tex` (Theorem rel, Corollary cor:class), in its L-prism version v5, generalised to the Fichera domain (section 2). Host of every certified result: **ssh:waseda-hpc**. Self-checks ran on ssh:waseda-hpc and on ssh:hpc (section 5). The local machine was used for editing, small checks of Data/ClassData (< 1 min), and one 14-min float design smoke test (t1, not used for any result).

## 0. Headline

| kappa0 | status | beta(Om_F) >= (rounded down) | lambda_up Q0 (binding) | lambda_up S1 | data | pieces Q / S3 | wall (host, procs) |
|---|---|---|---|---|---|---|---|
| 9/10 | **CERTIFIED** | 0.223606 | 0.846601 | 0.492902 | V4 | 2.10 M / 0.70 M (coarse) | 51:59 (waseda, 32) |
| 87/100 | **CERTIFIED** | 0.254950 | 0.922347 | 0.529671 | V4 | 6.39 M / 2.13 M (fine) | 3:21:49 (waseda, 32) |
| 17/20 (fallback) | **CERTIFIED** | 0.273861 | 0.942551 | 0.431462 | G2 | 8.04 M / 2.68 M (fine) | 4:37:58 (waseda, 32) |
| **169/200** (headline) | **CERTIFIED** | **0.278388** | **0.967969** | **0.440940** | G2 | 8.12 M / 2.71 M (fine) | 5:18:41 (waseda, 32) |

**Result (computer-assisted, rigorous): kappa(Om_F) <= 169/200, hence beta(Om_F)^2 = (1 - kappa)/2 >= 31/400 and beta(Om_F) >= 0.278388** (= 278388/10^6, rounded down exactly by `beta_round_down`: 0.278388^2 <= 31/400 < 0.278389^2, re-checked in rationals).
Together with the rigorous bound of Table 1 (polynomial degree 20; an upper bound for beta, i.e. the lower bound 0.802453899040 for kappa): **0.802453899040 <= kappa(Om_F) <= 0.845, i.e. 0.278388 <= beta(Om_F) <= 0.314282**.
The certificate is the line `RESULT: CERTIFIED kappa(fichera) <= 169/200` of a single run (`cert_k845.log`, ssh:waseda-hpc `~/App/lbbFichera/work/c845/`) covering the classes Q0 (on F2, group {I, x<->y}) and S1 (on F6, group S3). By the reduction theorem of section 2.1, these two classes suffice.

**Fallback: kappa(Om_F) <= 17/20, beta(Om_F) >= 0.273861** (= 273861/10^6; 0.273861^2 <= 3/40 < 0.273862^2), `RESULT: CERTIFIED kappa(fichera) <= 17/20` of the run `c85/cert_k85.log`, same data G2 and verifier.

**Self-checks (section 5.A).**
- 17/20 (complete set at its own kappa0): refusals at and below the rigorous lower bound and below the PD limit on the data G2; Monte Carlo of the binding class Q0 with the certificate corrector, 0.907930 / 0.907823 < oracle 0.938315 < lambda_up 0.942551; corrupted correctors at 17/20 certify nothing (S1 lambda_up 2.73e7, Q0 lambda_up 1.03e7).
- 169/200: **the refusals and the corruption test are those of 17/20, run on the same G2 data with the same verifier (taken over, not repeated at 169/200)**; its own Monte Carlo of Q0 with the 169/200 certificate corrector gives 0.931371 / 0.931259 < oracle 0.963386 < lambda_up 0.967969.
The earlier certificates 9/10 and 87/100 (design V4) are kept with their own self-checks (sections 4, 5.B); they are superseded.

## 1. Domain, classes, criterion

- Om_F = (-1,1)^3 \ [0,1]^3, computational domain as given (no shift or scaling), volume 7.
- Symmetry group: S3 (the six coordinate permutations), non-abelian. Two reductions are used (section 2.1):
  - mode **S3**: group S3, fundamental region F6 = {x <= y <= z} cap Om_F (volume 7/6), classes S0 (chi = 1) and S1 (chi = sign); these are the two one-dimensional isotypic components.
  - mode **Q**: the abelian subgroup H = {I, Q}, Q = (x <-> y), fundamental region F2 = {x <= y} cap Om_F (volume 7/2), classes Q0 (chi(Q) = +1) and Q1 (chi(Q) = -1). Q0 = S0 + E^+ and Q1 = S1 + E^-, where E^+- are the Q-even/odd parts of the two-dimensional isotypic component E.
  - **Certificate classes: Q0 and S1**; kappa(Om_F) = max(kappa(Q0), kappa(S1)) (Theorem in 2.1).
- Meaning: U_g F(x) = (det g h(gx), g^T g(gx)); class chi = {U_g F = chi(g) F}. Since det Q = -1: in Q0 the scalar h is odd under x <-> y (h(y,x,z) = -h(x,y,z)); in S1 h is symmetric under all permutations (S1 contains the constants, so gamma e0 is used there); in S0 h is alternating; E is the two-dimensional "mixed" symmetry type.
- Binding class: **Q0**, and by the float design study its binding part is the E-sector (S0 alone is about 0.15 at kappa0 = 0.9, Q0 is 0.83; section 3).
- Criterion: Theorem rel of `lbb3d_cube.tex` unchanged, with C' = B_P + psi_P e0e0^T on every piece (Sherman-Morrison chord bound), Grundmann-Moeller rules with rational exactness checks, interval accumulation, Young rims, Gershgorin test in Arb.

## 2. Generalisation of the certifier to Om_F (every change)

Base: the L-prism v5 modules (`lbb3d_certify_lprism_code.tgz`: `lc_cert2.py` sha256 2b8b9d85..., `lc_cert.py` 925743bc..., `lc_dom.py` 11c2e0da..., `lc_geom.py` 189d4afb..., `lc_mc.py` 4f15a39c..., `lc_core.py` 9febc673...). Every changed line is marked `[Fichera generalisation]`; the unified diff is `lbb3d_fichera_certifier_changes.diff` (349 lines: 200 added lines, 12 replaced lines -- each replaced line is re-added in modified form: the refusal table, the domain constructor call, the L-prism region check (now restricted to `lprism`), three ClassData lines (rescaling), the driver block (loop over modes) and the domain table). `lc_core.py` is unchanged. With cube, box or L-prism data the old code paths are taken (regression in section 5.6: bit-identical).

### 2.1 Mathematics used (pen and paper, beyond the round-5 cube audit and the L-prism audit)

**Domain.** Om_F = (-1,1)^3 \ [0,1]^3 (the closed notch is removed), volume 7. Its boundary consists of parts of the six outer faces x_i = +-1 and of the three notch faces {x_i = 0, x_j, x_k in [0,1]}. Edges: the outer convex edges, the three convex edges {x_i = 1, x_j = 1, x_k in [-1,0]} at the notch, and the three **re-entrant edges** [0,1] e_i (opening 3 pi/2). Vertices: seven convex outer corners, the three convex corners (1,1,0), (1,0,1), (0,1,1), the three ends e_i of the re-entrant edges on the outer faces, and the **Fichera vertex** 0, where the three re-entrant edges meet.
- Theorem fv, Theorem rel, Lemma mult, Lemma ball and the representer identities are domain-independent (proofs unchanged; for Lemma mult the Lipschitz argument across the notch is the one of the L-prism audit: if a segment [x,y] leaves Om_F at boundary points p, q, then |m(x)-m(y)| <= L(|x-p| + |q-y|) <= L|x-y| because m(p) = m(q) = 0).
- Ball containment: B(a,R) is contained in Om_F iff R <= dist(a, R^3 \ Om_F) = min( min_i (1 - |a_i|), dist(a, [0,1]^3) ), and dist(a,[0,1]^3)^2 = sum_i max(0, -a_i, a_i - 1)^2. The certifier tests R <= min_i(1-|a_i|) and R^2 <= sum_i max(0,-a_i,a_i-1)^2 in rationals (`lc_dom.Fichera.dist_ok`); R = 1773/4096 < sqrt(3)/4 (ball at -(1/4,1/4,1/4)) and R = 181/512 < sqrt(2)/4 are the irrational cases.
- Re-entrant edges, Fichera vertex, all other edges and vertices: nothing in Theorem rel is local. B_P > 0 is checked exactly (integer Bareiss minors) on every piece, wherever it lies. No fan or vertex constant is assumed; the per-location values of lambda_max(W_T) and min eig B_P are reported for information only (section 4).

**Symmetry group.** The isometries of R^3 that map Om_F onto itself and fix 0 are the six coordinate permutations, G = S3 (non-abelian; the point reflection and the coordinate reflections do not preserve Om_F). For a permutation matrix g, U_g F(x) = (det g h(gx), g^T g(gx)) is unitary on L^2(Om_F)^4, maps M and M_0 onto themselves and commutes with the two component projections Pi_h F = (h,0), Pi_g F = (0,g); hence it preserves a(F) = ||h||^2 and b(F) = ||g||^2 (proof of the manuscript's symmetry reduction, verbatim for any orthogonal g with g Om = Om). One has U_g U_k = U_{kg}; V_g := U_{g^{-1}} is a unitary representation of S3 on M_0.

**Isotypic decomposition.** S3 has three irreducible characters: chi_triv = 1, chi_sgn = sign, chi_E (dimension 2; values 2, 0, -1 on the identity, the transpositions and the 3-cycles). The operators P_rho = (d_rho/6) sum_g chi_rho(g) V_g are orthogonal projections on M_0, mutually orthogonal, sum to the identity, and commute with every V_g and with Pi_h, Pi_g. Hence M_0 = X_triv + X_sgn + X_E orthogonally for both forms, and, as in the manuscript, kappa(Om_F) = max(kappa(X_triv), kappa(X_sgn), kappa(X_E)) (kappa(X) = sup over X \ 0 of (a-b)/(a+b)).

**Classes used by the certifier.** For a group H of permutations and a character chi of H with values +-1, the class is {F in M_0 : U_g F = chi(g) F for all g in H} (as in Corollary cor:class).
- mode S3 (H = S3, fundamental region F6 = {x <= y <= z} cap Om_F): S0 (chi = 1) = X_triv and S1 (chi = sign = det) = X_sgn (U_g F = chi(g)F for all g iff V_g F = chi(g)F, since chi(g^-1) = chi(g)).
- mode Q (H = {I, Q}, Q = (x <-> y), abelian; fundamental region F2 = {x <= y} cap Om_F): Q0 (chi(Q) = +1) and Q1 (chi(Q) = -1). With P_+- = (I +- U_Q)/2 (U_Q = V_Q): Q0 = X_triv + X_E^+ and Q1 = X_sgn + X_E^-, where X_E^+- = P_+- X_E (P_+- commute with P_E; P_- kills X_triv and P_+ kills X_sgn).

**Lemma (E-sector).** kappa(X_E^-) = kappa(X_E^+) (both equal kappa(X_E)).
*Proof.* Let c be a 3-cycle. In the group algebra Q[S3] one has, with e_E = (2/6) sum chi_E(g) g and p_+- = (1 +- q)/2,
  e_E p_- c^{-1} p_+ c p_- = (3/4) e_E p_-   and   e_E p_+ c^{-1} p_- c p_+ = (3/4) e_E p_+
(exact rational check in `s3_identity_check.py`, output in the logs). Apply the representation V: for F in X_E^- (so F = P_E P_- F) put T F = (2/sqrt 3) P_+ V_c F. Then TF is in X_E^+ (P_E is central, V_c and P_+ preserve M_0), and for Pi in {Pi_h, Pi_g}, which commutes with every V_g and P_+-,
  <TF, Pi TF> = (4/3) <F, Pi P_- V_c^* P_+ V_c P_- F> = (4/3)(3/4) <F, Pi P_E P_- F> = <F, Pi F>,
using V_c^* = V_{c^{-1}}. So a(TF) = a(F), b(TF) = b(F): T maps X_E^- isometrically for both forms into X_E^+, hence kappa(X_E^-) <= kappa(X_E^+); the second identity gives the reverse inequality. Since X_E = X_E^+ + X_E^- orthogonally for both forms (U_Q commutes with Pi_h, Pi_g), kappa(X_E) = max of the two. QED.

**Theorem (reduction used by the certificate).** For e in {0,1}: kappa(Om_F) = max(kappa(Q_e), kappa(S_{1-e})).
*Proof.* Q_e contains X_E^{+-} (sign (-1)^e) and the one-dimensional class S_e; S_{1-e} is the other one-dimensional class; by the Lemma the remaining E-part X_E^{-+} has the same kappa as X_E^{+-}. "<=" follows from the isotypic decomposition, ">=" from Q_e, S_{1-e} being subspaces of M_0. QED.
The certificate uses e = 0: **classes Q0 (on F2, |H| = 2) and S1 (on F6, |G| = 6)**. The driver prints `CERTIFIED` only if the classes run include {Q0, S1} or {Q1, S0}, all of them pass, and there is no corruption / pdtest. The float design study shows the E-sector is binding (Q0 >> S0; section 3).

**Corollary cor:class for H in {S3, {I,Q}}** (non-abelian H with one-dimensional characters). The manuscript's proof uses that each U_S is an involution; for the 3-cycles we use U_g^* = U_g^{-1} = U_{g^{-1}} instead: for F in the class, int F . U_g k = int U_{g^{-1}} F . k = chi(g^{-1}) l(F) = chi(g) l(F), so the projection k^s = (1/|H|) sum_g chi(g) U_g k represents l on the class, and U_h k^s = (1/|H|) sum_g chi(g) U_{gh} k = chi(h) k^s. Since (U_g k)(x) = L_g^T k(gx) with the orthogonal L_g = diag(det g, g), this gives k^s(gx) = chi(g) L_g k^s(x). If m(gx) = g m(x) (W(gx) = L_g W(x) L_g^T, manuscript formula for any orthogonal g), Phi and rho_up are H-invariant and C' is assembled on the fundamental region F and extended by C'(gx) = L_g C'(x) L_g^T, then the integrands k_a^s(x)^T C'(x)^{-1} k_b^s(x) are H-invariant, and int_Om = |H| int_F because the images gF (g in H) tile Om_F up to null sets (they are the chambers of the walls x = y, resp. x = y, y = z, x = z). The corrector chi = (phi, s) given on F is extended by the class rule det g g^T phi(gx) = chi(g) phi(x), s(gx) = chi(g) s(x) (well defined: H acts simply transitively on the chambers). The extension is continuous across a wall {g x = x} (g a transposition, det g = -1) iff phi = chi(g) det(g) g phi = -chi(g) g phi and s = chi(g) s on the wall; it vanishes on dOm_F iff chi = 0 on the true-boundary pieces of F. Then chi_ext in H^1_0(Om_F)^4 and D* chi_ext is in the class (U_g D*(phi,s) = D*(det g g^T phi(g.), s(g.)), checked in the L-prism audit for any orthogonal g). The constants (gamma e0) belong to the class iff chi = det on H: S1 and Q1 (not Q0, S0).
- Wall conditions implemented (signed union-find over the 4 components of every node on one or more walls; `SpaceP2._constraints_dom`): for the swap (i j) with c = -chi(g): phi_k = c phi_k for k not in {i,j} (so phi_k = 0 if c = -1), phi_i = c phi_j, and s = 0 if chi(g) = -1. On the axis x = y = z (two walls of F6): class S0: phi = 0, s free; class S1: phi_1 = phi_2 = phi_3, s = 0. Q0 on x = y: phi_3 = 0, phi_2 = -phi_1, s free (the L-prism e = 0 rule).
- Multiplier: the data give m on the whole mesh of Om_F; the verifier checks exactly that the vertex set, the tetrahedra and m are invariant under all six permutations (m(gx) = g m(x) at every vertex) and that m = g m on the walls of F and m = 0 on the true-boundary vertices of F (P1: m = 0 on dOm_F after extension). So the H-equivariant extension of m|_F is the design multiplier itself.
- Balls: the data give all balls of all S3-orbits (equal R, r, beta, p, q within an orbit; checked exactly). The verifier keeps one representative per H-orbit in the closed fundamental region (mode S3: a_x <= a_y <= a_z; mode Q: a_x <= a_y) and checks exactly that the H-orbits of the kept balls are exactly the balls of the data, so Phi and rho_up are the design's and H-invariant.
- Class projection with |H| = 6: the coefficients of P_{c,j} are integers / 6, not dyadic. `ClassData` multiplies the projected representer by the odd part f of the lcm of its denominators (f = 3 here, f = 1 for cube, box and L-prism, so nothing changes there) and divides the weight by f^2: beta_a l_a^2 = (beta_a/f^2)(f l_a)^2, an exact identity; the scaled coefficients are integers / 2 (exact in binary64, checked).

### 2.2 Code changes (file by file)

1. `lc_dom.py`: new class `Fichera(mode)`. Mode 'Q': group [I, Q], F2 as three closed convex cells, ten boundary pieces (eight on the true boundary: x = -1, y = 1 (two), z = -1, z = 1 (two), notch faces x = 0 and z = 0; two on the wall x = y). Mode 'S3': group = six permutations, F6 as three convex cells (-1<=x<=y<=z<=0, -1<=x<=y<=0<=z<=1, -1<=x<=0<=y<=z<=1), five pieces (true: x = -1, z = 1, notch face x = 0; walls x = y, y = z). Class tuples (1,0,0,e) for Qe and (3,0,0,e) for Se; chi(g) = (-1)^(e parity(g)); exact `dist_ok` (section 2.1); `mirror_elems` (wall kind -> reflecting transposition); `in_closed_F_int` (wall inequalities on integer points). Helpers `perm_parity`, `transposition`. `DOMAINS['fichera']`.
2. `lc_cert.py`: refusal threshold `KAPPA_LOWER_BY_DOMAIN['fichera'] = 802453899040/10^12`; global `FGROUP` (mode); the L-prism region check is now applied to `lprism` only; for `fichera` the data must declare the seven octant boxes of (-1,1)^3 \ [0,1]^3 and `symmetry_group = 'S3'` (checked exactly); new `Data._reduce_fichera()`: exact checks that vertex set, tetrahedra and multiplier are invariant under all six permutations (m(gx) = g m(x) at every vertex), that no tetrahedron crosses x = y, y = z or x = z, that |tets in F| x |H| = |tets|, that the balls form S3-orbits with equal (R, r, beta, p, q); restriction to the closed fundamental region of the mode; one ball per H-orbit (S3: a_x <= a_y <= a_z; Q: a_x <= a_y) and the exact check that the H-orbits of the kept balls are exactly the balls of the data. `ClassData`: exact odd-denominator rescaling of the projected representers and weights (factor f = 3 for |H| = 6, f = 1 otherwise; section 2.1).
3. `lc_geom.multiplier_checks_dom`: for every wall kind in `mirror_elems`: m = g m exactly at the vertices on that wall (added to `m_normal_component_zero_on_symmetry_planes`).
4. `lc_cert2.SpaceP2._constraints_dom`: generic wall conditions (signed union-find over the 4 components of a node, all walls through the node: phi = chi(g) det(g) g phi, s = chi(g) s; contradiction x = -x gives 0); the ties go through the existing prolongation `T` and the existing exact tie check of `load_corr2`.
5. `lc_cert2.w_diagnostics_fichera` (informational): lambda_max(W_T) and min eig(B_P) for tetrahedra touching the three re-entrant edges, the Fichera vertex, convex edges/vertices, elsewhere.
6. `lc_cert2.main`: for Fichera data, one pass per mode in the order of the class list (Data and build are redone for each mode; the cached refined corrector mesh is dropped between modes); `CERTIFIED` requires all listed classes certified, the class set to contain {Q0, S1} or {Q1, S0}, no corruption, no pdtest. For other domains the old rule (class list = all class representatives) is unchanged.
7. `lc_mc.py`: the mode is taken from the class name.
8. New (not on the proof path): `lbbF_design.py` (float design, section 3), `s3_identity_check.py` (exact group-algebra identities of section 2.1).

## 3. Floating-point design (not on the proof path)

`lbbF_design.py` (new; imports the unchanged `lbb3d.py` v2 and `lbb3d_poly.py`): tensor-product graded Kuhn mesh of the whole domain with the same 1D grid and union-jack orientation in all three coordinates (segments [-1,-1/2] lo, [-1/2,0] hi, [0,1/2] lo, [1/2,1] hi; distances rho0 2^k from every grid plane x_i in {-1, 0, 1}, then steps <= hmax), so the mesh is S3-invariant and no tetrahedron crosses a wall (both asserted). The joint SDP for (m, beta) of `lbb3d_poly.solve_design3` (box/L-prism recipe: tau cap 0.02, c_floor 0.01, polish 0.002, mu_t 1, mu_loss 100, beta rounded up to 2^-10, Clarabel) is posed on the tetrahedra of F6 only, with m = 0 on dOm_F, m_1 = m_2 on x = y, m_2 = m_3 on y = z, balls on lattices in the closed F6 with all their S3 images (one beta per orbit). The design is exported on the whole domain (m extended by m(gx) = g m(x), all balls of all orbits).

Design table (all runs; rows with an infeasible prune/polish stage produced no usable design; "cell-wise PD limit" = kappa0_design minus the smallest eigenvalue of the cell-wise C_low; run identifiers = design names, run batches d1 (waseda), d2-d7 (hpc)):

| design | batch | rho0 | hmax | tets (full) | tets F6 | kappa0_design | c_floor | mu_beta | prune | sdp_h | ball families | SDP status (stage1/prune/polish) | orbits | balls | cell-wise PD limit | Phi mean | rho mean | peak GB |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| V1 | d1 | 0.015625 | 0.125 | 115248 | 19208 | 0.86 | 0.01 | 0.02 | 0.2 | 1/16 | h0.25 th0.7 p3 | AlmostSolved/AlmostSolved/AlmostSolved | 25 | 107 | 0.84994 | 0.58 | 0.0146 | 1.8 |
| V2 | d1 | 0.015625 | 0.125 | 115248 | 19208 | 0.86 | 0.01 | 0.2 | 0.15 | 1/16 | h0.25 th0.7 p2+h0.125 R<=0.25 th0.7 p2 | AlmostSolved/PrimalInfeasible/PrimalInfeasible | 24 | 101 | 1.00016 | 0.001 | 0.0 | 7.0 |
| V3 | d1 | 0.015625 | 0.125 | 115248 | 19208 | 0.86 | 0.01 | 0.1 | 0.15 | 1/16 | h0.25 th0.7 p1+h0.125 R<=0.25 th0.7 p1 | AlmostSolved/PrimalInfeasible/PrimalInfeasible | 148 | 765 | 1.00048 | 0.002 | 0.0002 | 7.0 |
| V4 | d1 | 0.015625 | 0.125 | 115248 | 19208 | 0.86 | 0.01 | 0.5 | 0.2 | 1/16 | h0.25 th0.7 p3+h0.125 R<=0.25 th0.7 p3 | AlmostSolved/AlmostSolved/AlmostSolved | 18 | 68 | 0.84994 | 0.6 | 0.015 | 7.0 |
| V5 | d1 | 0.015625 | 0.125 | 115248 | 19208 | 0.86 | 0.01 | 0.2 | 0.2 | 1/16 | h0.25 th0.7 p2 | AlmostSolved/AlmostSolved/AlmostSolved | 36 | 158 | 0.84994 | 0.718 | 0.0434 | 1.8 |
| V6 | d1 | 0.015625 | 0.125 | 115248 | 19208 | 0.86 | 0.01 | 0.1 | 0.2 | 1/16 | h0.25 th0.7 p1 | PrimalInfeasible/PrimalInfeasible/- | 0 | 0 | 1.0 | 0.0 | 0.0 | 1.8 |
| D1 | d2 | 0.015625 | 0.125 | 115248 | 19208 | 0.83 | 0.01 | 0.5 | 0.2 | 1/16 | h0.25 th0.7 p3+h0.125 R<=0.25 th0.7 p3 | AlmostSolved/PrimalInfeasible/PrimalInfeasible | 47 | 230 | 1.00006 | 0.001 | 0.0 | 6.9 |
| D2 | d2 | 0.015625 | 0.125 | 115248 | 19208 | 0.8 | 0.01 | 0.5 | 0.2 | 1/16 | h0.25 th0.7 p3+h0.125 R<=0.25 th0.7 p3 | PrimalInfeasible/PrimalInfeasible/- | 0 | 0 | 1.0 | 0.0 | 0.0 | 6.9 |
| D4 | d2 | 0.015625 | 0.125 | 115248 | 19208 | 0.86 | 0.01 | 1.0 | 0.2 | 1/16 | h0.25 th0.7 p3+h0.125 R<=0.25 th0.7 p3 | AlmostSolved/AlmostSolved/AlmostSolved | 18 | 68 | 0.84994 | 0.6 | 0.015 | 6.9 |
| D5 | d2 | 0.015625 | 0.125 | 115248 | 19208 | 0.84 | 0.01 | 2.0 | 0.2 | 1/16 | h0.25 th0.7 p3+h0.125 R<=0.25 th0.7 p3 | AlmostSolved/PrimalInfeasible/PrimalInfeasible | 19 | 74 | 1.00006 | 0.001 | 0.0 | 6.9 |
| E1 | d3 | 0.015625 | 0.125 | 115248 | 19208 | 0.83 | 0.01 | 0.5 | 0.1 | 1/16 | h0.25 th0.7 p3+h0.125 R<=0.25 th0.7 p3 | AlmostSolved/AlmostSolved/AlmostSolved | 73 | 365 | 0.81992 | 0.693 | 0.0176 | 6.9 |
| E2 | d3 | 0.015625 | 0.125 | 115248 | 19208 | 0.84 | 0.01 | 0.5 | 0.1 | 1/16 | h0.25 th0.7 p3+h0.125 R<=0.25 th0.7 p3 | AlmostSolved/AlmostSolved/AlmostSolved | 60 | 299 | 0.8299 | 0.646 | 0.0163 | 6.9 |
| E3 | d3 | 0.015625 | 0.125 | 115248 | 19208 | 0.84 | 0.01 | 1.0 | 0.15 | 1/16 | h0.25 th0.7 p3+h0.125 R<=0.25 th0.7 p3 | AlmostSolved/PrimalInfeasible/PrimalInfeasible | 35 | 155 | 1.00006 | 0.001 | 0.0 | 6.9 |
| F1 | d4 | 0.015625 | 0.125 | 115248 | 19208 | 0.84 | 0.01 | 0.5 | 0.1 | 1/16 | h0.25 th0.7 p3+h0.125 R>=0.375 th0.7 p3 | AlmostSolved/AlmostSolved/AlmostSolved | 52 | 248 | 0.82984 | 0.577 | 0.0145 | 4.7 |
| F2 | d4 | 0.0078125 | 0.0625 | 447216 | 74536 | 0.84 | 0.01 | 0.5 | 0.1 | 1/16 | h0.25 th0.7 p3+h0.125 R<=0.25 th0.7 p3 | AlmostSolved/AlmostSolved/AlmostSolved | 15 | 61 | 0.82989 | 0.363 | 0.0091 | 9.6 |
| F3 | d4 | 0.015625 | 0.125 | 115248 | 19208 | 0.85 | 0.01 | 0.5 | 0.1 | 1/16 | h0.25 th0.7 p3+h0.125 R<=0.25 th0.7 p3 | AlmostSolved/AlmostSolved/AlmostSolved | 41 | 188 | 0.83993 | 0.607 | 0.0153 | 6.9 |
| F4 | d4 | 0.0078125 | 0.0625 | 447216 | 74536 | 0.84 | 0.01 | 0.5 | 0.1 | 1/16 | h0.25 th0.7 p3+h0.125 R>=0.375 th0.7 p3 | AlmostSolved/AlmostSolved/AlmostSolved | 29 | 127 | 0.82978 | 0.347 | 0.0087 | 8.0 |
| G1 | d5 | 0.0078125 | 0.0625 | 447216 | 74536 | 0.82 | 0.01 | 0.5 | 0.1 | 1/16 | h0.25 th0.7 p3+h0.125 R<=0.25 th0.7 p3 | PrimalInfeasible/PrimalInfeasible/- | 0 | 0 | 1.0 | 0.0 | 0.0 | 9.6 |
| G2 | d5 | 0.0078125 | 0.0625 | 447216 | 74536 | 0.83 | 0.01 | 0.5 | 0.1 | 1/16 | h0.25 th0.7 p3+h0.125 R<=0.25 th0.7 p3 | AlmostSolved/AlmostSolved/AlmostSolved | 16 | 64 | 0.81991 | 0.398 | 0.01 | 9.6 |
| G3 | d6 | 0.0078125 | 0.0625 | 447216 | 74536 | 0.83 | 0.02 | 0.5 | 0.1 | 1/16 | h0.25 th0.7 p3+h0.125 R<=0.25 th0.7 p3 | PrimalInfeasible/PrimalInfeasible/- | 0 | 0 | 1.0 | 0.0 | 0.0 | 9.6 |
| G4 | d6 | 0.0078125 | 0.0625 | 447216 | 74536 | 0.825 | 0.01 | 0.5 | 0.1 | 1/16 | h0.25 th0.7 p3+h0.125 R<=0.25 th0.7 p3 | PrimalInfeasible/PrimalInfeasible/- | 0 | 0 | 1.0 | 0.0 | 0.0 | 9.6 |
| G5 | d6 | 0.0078125 | 0.0625 | 447216 | 74536 | 0.83 | 0.01 | 0.5 | 0.1 | 1/32 | h0.25 th0.7 p3+h0.125 R<=0.25 th0.7 p3 | AlmostSolved/AlmostSolved/AlmostSolved | 16 | 64 | 0.8199 | 0.373 | 0.0088 | 40.0 |
| G6 | d7 | 0.0078125 | 0.0625 | 447216 | 74536 | 0.83 | 0.01 | 0.5 | 0.1 | 1/16 | h0.25 th0.65 p3+h0.125 R<=0.25 th0.65 p3 | AlmostSolved/AlmostSolved/AlmostSolved | 22 | 94 | 0.81992 | 0.421 | 0.0059 | 9.6 |
| G7 | d7 | 0.0078125 | 0.0625 | 447216 | 74536 | 0.83 | 0.01 | 0.5 | 0.1 | 1/16 | h0.25 th0.7 p4+h0.125 R<=0.25 th0.7 p4 | AlmostSolved/AlmostSolved/AlmostSolved | 16 | 64 | 0.81989 | 0.385 | 0.0041 | 9.6 |

Functionals per class (exact, from `ClassData`; p = 3, merged duplicates included in the weights):

| design | Q0 | Q1 | S0 | S1 |
|---|---|---|---|---|
| t1 (smoke test, 254 balls) | 1996 | 2068 | 673 | 734 |
| V1 | 830 | 882 | 276 | 322 |
| V5 (p = 2) | 684 | 738 | 210 | 264 |
| **V4** (certificates 9/10, 87/100) | **520** | 568 | 174 | **216** |
| E1 / E2 (kd 0.83 / 0.84, coarse mesh) | 2874 / 2354 | | | 1050 / 858 |
| F2 / F4 / F3 | 470 / 986 / 1468 | 506 / 1046 / 1540 | 159 / 326 / 497 | 190 / 380 / 558 |
| **G2** (certificate 17/20) | **492** | 532 | 168 | **202** |

Float oracle estimates of lambda_max(G) (Galerkin identity with the certifier's pieces and P2 correctors; no rim/Young terms; not bounds). "coarse" = lr 2, lmaxc 3, lmax 4, epsc 0.15; "fine" = lr 2, lmaxc 4, lmax 5, epsc 0.05:

| run | design | kappa0 | pieces | corrector | S0 | S1 | Q0 |
|---|---|---|---|---|---|---|---|
| o1 | t1 | 0.90 | coarse | P2 | | 0.4690 | (stopped: N = 1996) |
| o2 | V4 | 0.90 | coarse | P2 | 0.1454 | 0.4821 | 0.8316 |
| o2 | V5 | 0.90 | coarse | P2 | 0.1667 | 0.5825 | 0.8917 |
| o3 | V4 | 0.88 | coarse | P2 | | | 0.8919 |
| o3 | V4 | 0.87 | coarse | P2 | | | refused: B_P not PD (min eig -6.85e-3) |
| o4 | V4 | 0.87 | fine | P2 | | 0.5164 | 0.9032 |
| o4 | V4 | 0.87 | fine | P2 on red refinement (2.55 M dofs, 177 GB) | | | 0.8861 |
| o5 | G2 | 0.85 | coarse | P2 | | 0.4323 | 0.9576 |
| o6 | G2 | 0.85 | fine | P2 | | 0.4292 | 0.9383 |
| o7 | G2 | 0.845 | fine | P2 | | 0.4384 | 0.9634 |

Exact-weight PD of B_P (build only; min eig float, PD decided exactly):

| run | design | kappa0 | pieces | B_P PD? | min eig |
|---|---|---|---|---|---|
| pd1 | V4 | 0.87 | fine (6.39 M) | yes | 0.01020 (floor about 0.860) |
| st4 | V4 | 0.85 | fine (13.8 M) | **no** | -0.00980 |
| pd2 | F2 | 0.85 / 0.84 | coarse | yes / no | 2.2e-5 / -6.09e-3 |
| pd3 | G2 | 0.84 | coarse / fine | yes / yes | 2.30e-4 / 8.55e-3 |
| pd3, st | G2 | 0.83 | fine (17.5 M) | yes | 5.05e-4 (identical on both hosts) |
| pdh | G5 / G6 / G7 | 0.84 | fine | no / yes / yes | -4.71e-3 / 6.78e-3 / 7.31e-3 |

Findings: (1) with the coarse multiplier mesh (hmax 1/8) a design with kappa0_design below 0.86 needs many small balls (E1/E2: 2354-2874 functionals in Q0); the finer mesh (hmax 1/16, rho0 1/128) lets the multiplier do the work: G2 at kappa0_design 0.83 has only 16 orbits (64 balls, all but one of radius 1/2). (2) The edge/vertex limit of these Kuhn meshes lies between 0.815 and 0.82 (G1 at 0.82 and G4 at 0.825 infeasible with c_floor 0.01; D2 at 0.80 infeasible on the coarse mesh). (3) The certifier's exact-weight PD floor lies about 0.01 above the cell-wise design limit, at interior pieces where phi_min - rho_up is small (rho_up about 0.025 there). (4) The E-sector binds: Q0 >> S0, S1.

**Design V4** (data of the 9/10 and 87/100 certificates; `lbb3d_fichera_design_V4.npz`, sha256 `0a7ce2e49b4274359934196bc0ad2c67e809cbe8cfebbeec415ed207baff54cf`): graded Kuhn mesh rho0 1/64, hmax 1/8 (115 248 tetrahedra on Om_F; 57 624 in F2, 19 208 in F6; 21 645 vertices), multiplier rounded to 2^-30; SDP at kappa0_design 0.86 (stage 1, prune 0.2 (126 -> 18 orbits) and polish all AlmostSolved), mu_beta 0.5; 68 balls in 18 S3-orbits, Taylor degree p = 3, window paraboloid, theta = 0.7: 61 balls of R = 1/2, one of R = 1773/4096 (centre -(1/4,1/4,1/4), dist sqrt(3)/4), six of R = 181/512 (dist sqrt(2)/4); beta between 0.294 and 1025/1024 (8 orbits at 1025/1024, the cap 1 rounded up). Cell-wise PD limit 0.84994 (attained near the convex outer edges and at the re-entrant edges, section 4). Functionals: Q0 520 (48 merged), S1 216 (54 merged).

## 4. Certified runs (ssh:waseda-hpc)

Common: certifier `certF` (`lc_cert2.py` sha256 `3be970e4498ee201cae2da3cc7e9a9fec25c362ee990060c691c3e8e6e8fc97c`, `lc_cert.py` a2795012..., `lc_dom.py` e42b7eb2..., `lc_geom.py` fb212c57..., `lc_core.py` 9febc673...), `--cref 0 --mu 2`, rules GM s in (1, 2, 3, 4, 5, 7, 8), each machine-checked exact to degree 2s+1; PDEG 3. Exact build checks passed in both modes for both data sets. Data G2 (sha256 fa851496...): tiling of F6 (152 460 faces; boundary faces true 3872, x = y 1452, y = z 1452) and of F2 (454 476 faces; true 11 616, x = y 2904); multiplier (m = 0 at 2025 / 5897 true-boundary vertices, m = g m at 782 + 782 / 1541 wall vertices). Data V4 (sha256 0a7ce2e4...): tiling of F6 (39 788 faces; boundary faces true 1568, x = y 588, y = z 588) and of F2 (118 188 faces; true 4704, x = y 1176); multiplier (m = 0 at 841 / 2409 true-boundary vertices, m = g m at 330 + 330 / 645 wall vertices). Both: S3-equivariance of the whole data; harmonic basis (degree <= 3); balls (B(a,R) in Om_F exactly, r <= R, R' = 63/64 R); red-refinement tiling.

### kappa0 = 169/200 (CERTIFIED, headline value; data G2)

Command (ssh:waseda-hpc, `~/App/lbbFichera/work/c845/`): `lc_cert2.py certify --data fichera_G2.npz --kappa0 169/200 --procs 32 --cref 0 --classes Q0,S1 --lr 2 --lmaxc 4 --lmax 5 --epsc 0.05 --mu 2 --corr corr_c845_{cls}.npz --out cert_k845.json`. Same data G2 (sha256 fa851496...) and verifier as 17/20; correctors from the oracle run o7 (`corr_G2_{Q0,S1}_k845_lr2.npz`, same data, kappa0 and piece parameters). Wall 5:18:41 on 32 procs, max RSS of the largest process 17.6 GB, getrusage peak (self + children) 34.1 GB; `RESULT: CERTIFIED kappa(fichera) <= 169/200`; beta >= 0.278388 (= 278388/10^6; 0.278388^2 <= 31/400 < 0.278389^2, re-checked in rationals).
B_P is positive definite on every piece (exact): S3 mode 2 706 144 pieces (1 434 947 distinct weights), Q mode 8 118 432 pieces (4 304 841 distinct); smallest eigenvalue (float) 0.013547 at an interior level-3 piece (centroid (-0.377, -0.316, 0.068)); re-entrant edges 0.025089, Fichera vertex 0.029170, convex edges 0.025088.

| class | group / region | N (merged) | corrector dofs | lambda_up (Arb) | margin 1 - lambda_up | lambda_float | oracle estimate | Young t | shift | delta | points | rim pieces | Gram time | corrector sha256 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| S1 | S3 / F6 | 202 (43) | 425 221 | 0.440939564 | 0.5591 | 0.440844 | 0.438434 | 7.94e-3 | 9.5e-5 | 8.56e-3 | 1 413 917 306 | 1 336 712 | 2831 s | `57e035e10529089c...` |
| **Q0** (binding) | {I,Q} / F2 | 492 (40) | 1 251 541 | **0.967969332** | 0.0320 | 0.966916 | 0.963386 | 5.01e-3 | 1.05e-3 | 1.70e-2 | 4 241 751 918 | 4 010 136 | 15 481 s | `f7710e1e01c0d03f...` |

Full values: lambda_up(Q0) = 0.967969332272187, lambda_up(S1) = 0.4409395644430539 (`lbb3d_cert_fichera_k845.json`).

**Self-checks of 169/200** (section 5.A): refusals (5.A.1) and corrupted correctors (5.A.2) were run on the same data G2 with the same verifier and are taken over from 17/20 (they test the data and the verifier, not the kappa0-specific correctors); its own Monte Carlo of the binding class Q0 with the 169/200 certificate corrector is in 5.A.3.

### kappa0 = 17/20 (CERTIFIED, fallback value; data G2; design G2 described here)

Command (ssh:waseda-hpc, `~/App/lbbFichera/work/c85/`): `lc_cert2.py certify --data fichera_G2.npz --kappa0 17/20 --procs 32 --cref 0 --classes S1,Q0 --lr 2 --lmaxc 4 --lmax 5 --epsc 0.05 --mu 2 --corr corr_c85_{cls}.npz --out cert_k85.json`. Correctors from the oracle run o6 (same data, kappa0 and piece parameters). Wall 4:37:58 on 32 procs (2974 % CPU), max RSS of the largest process 18.4 GB, getrusage peak (self + children) 36.4 GB; exit status 0.
Design G2 (`lbb3d_fichera_design_G2.npz`, sha256 `fa851496b59c104c4075010068ae8f78c815486c9a74a5dce332a4b84a9c59b4`): graded Kuhn mesh rho0 1/128, hmax 1/16 (447 216 tetrahedra on Om_F, 80 477 vertices; 223 608 in F2, 74 536 in F6), same pipeline (`lbbF_design.py`) and multiplier rounding as V4; SDP at kappa0_design 0.83 (stage 1, prune 34 -> 16 orbits, polish: all AlmostSolved; 398 candidate balls); 64 balls in 16 S3-orbits, Taylor degree p = 3, theta = 0.7: 61 balls of R = 1/2 (15 orbits, centres with a coordinate -1/2 and the others in {-1/2, -1/4, 0, 1/4, 1/2}) and 3 balls of R = 1/4 (centres (-1/2, 3/4, 3/4) and permutations); cell-wise PD limit 0.81991 (edges, re-entrant edges and vertices balanced at lambda_max(W_T) = 0.81991).
B_P is positive definite on every piece (exact): S3 mode 2 679 726 pieces (1 412 325 distinct weights), Q mode 8 039 178 pieces (4 236 978 distinct); smallest eigenvalue (float) 0.015514 at an interior level-2 piece (centroid (-0.559, -0.074, 0.617) and its images; phi_min 1.167, rho_up 0.0155).

| class | group / region | N (merged) | corrector dofs (free, tied) | lambda_up (Arb) | margin 1 - lambda_up | lambda_float | oracle estimate | Young t | shift | delta | points | rim pieces | Gram time | corrector sha256 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| S1 | S3 / F6 | 202 (43) | 425 221 (382 228, 5 676) | 0.431461533 | 0.5685 | 0.431372 | 0.429147 | 7.08e-3 | 9.0e-5 | 7.57e-3 | 1 397 394 914 | 1 330 054 | 1955 s | `95c166359a62863f...` |
| **Q0** (binding) | {I,Q} / F2 | 492 (40) | 1 251 541 (1 146 638, 5 633) | **0.942551103** | 0.0574 | 0.941564 | 0.938315 | 5.01e-3 | 9.9e-4 | 1.51e-2 | 4 192 184 742 | 3 990 162 | 13 977 s | `57413eb0cfd235ba...` |

Full values: lambda_up(S1) = 0.43146153282667354, lambda_up(Q0) = 0.9425511033204313 (`lbb3d_cert_fichera_k85.json`, field `classes`). Edges and vertices (Q build, F2): re-entrant edges 588 tetrahedra, max lambda_max(W_T) 0.819911, min eig B_P 0.030089; Fichera vertex 21 / 0.814366 / 0.034170; convex edges 1524 / 0.819912 / 0.030088; convex vertices 18 / 0.819912 / 0.030088; elsewhere 221 502 / 3.26997 / 0.015514 (the limit is in the interior, as for V4).

### kappa0 = 87/100 (CERTIFIED, data V4)

Command: `lc_cert2.py certify --data fichera_V4.npz --kappa0 87/100 --procs 32 --cref 0 --classes S1,Q0 --lr 2 --lmaxc 4 --lmax 5 --epsc 0.05 --mu 2 --corr corr_c87_{cls}.npz`. Correctors from the oracle run o4 (same data, kappa0 and piece parameters). Wall 3:21:49, max RSS of the largest process 12.2 GB, getrusage peak (self + children) 22.0 GB.
B_P is positive definite on every piece (exact): S3 mode 2 130 534 pieces (1 402 613 distinct matrices), Q mode 6 391 602 pieces (4 207 479 distinct); smallest eigenvalue (float) 0.010200 at an interior level-4 piece (centroid (-0.131, 0.621, -0.252) and its image; phi_min 0.652, rho_up 0.0255).

| class | group / region | N | corrector dofs (free, tied) | lambda_up (Arb) | margin | lambda_float | oracle estimate | Young t | shift | delta | points | rim pieces | Gram time | corrector sha256 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| S1 | S3 / F6 | 216 | 113 797 (96 292, 2 268) | 0.529670790 | 0.4703 | 0.529627 | 0.516391 | 2.51e-2 | 4.3e-5 | 0.112 | 1 206 084 678 | 1 080 434 | 1787 s | `e9bf64e271b2eff8...` |
| **Q0** (binding) | {I,Q} / F2 | 520 | 331 413 (288 846, 2 241) | **0.922347094** | 0.0777 | 0.921840 | 0.903161 | 2.00e-2 | 5.1e-4 | 0.249 | 3 618 254 034 | 3 241 302 | 9866 s | `affc5625725581fb...` |

### kappa0 = 9/10 (CERTIFIED, first certificate)

Same data and certifier, coarse pieces (`--lr 2 --lmaxc 3 --lmax 4 --epsc 0.15`), correctors from oracle o2. S1: N 216, lambda_up 0.492902, 3.31e8 points, Gram 423 s; Q0: N 520, lambda_up 0.846601, 9.94e8 points, Gram 2370 s. Pieces 699 132 (S3) / 2 097 396 (Q); min eig B_P 0.02116. Wall 51:59 on 32 procs, max RSS 5.9 GB. `RESULT: CERTIFIED kappa(fichera) <= 9/10`.

### Edges and vertices (informational, 87/100 build, data V4)

| location (tetrahedra of F2 touching it) | tets | max lambda_max(W_T) | min eig B_P at 0.87 |
|---|---|---|---|
| re-entrant edges [0,1] e_i | 372 | 0.849941 | 0.020059 |
| Fichera vertex 0 | 21 | 0.846272 | 0.022385 |
| convex edges | 948 | 0.849941 | 0.020059 |
| convex vertices | 18 | 0.849941 | 0.020059 |
| elsewhere | 56 310 | 3.3106 | 0.010200 |

The SDP balanced all edges, the re-entrant edges and the vertices to lambda_max(W_T) = 0.84994 (the design limit; the planar fan value of the 3pi/2 edges, 0.21-0.33 for 3-6 sectors, and the Fichera vertex value U about 0.2124 of the vertex study are far below). The limit of the certificate is in the interior (min eig 0.0102 there).

## 5. Self-checks

### 5.A Self-checks of the G2 certificates 17/20 and 169/200 (data G2)

Refusals (5.A.1) and corrupted correctors (5.A.2) test the data G2 and the verifier; they were run once (at 17/20) and apply to both G2 certificates. The Monte Carlo (5.A.3) was run for each kappa0 with its own certificate corrector.

#### 5.A.1 Refusals (data G2, certifier certF)

All runs on the G2 data (sha256 fa851496..., `st_inputs.sha256`), ssh:hpc `/mnt/ssd2T-2/lbbFichera/work/st/`:

| test | kappa0 | piece parameters | result | wall |
|---|---|---|---|---|
| at the rigorous lower bound | 802453899040/10^12 (= 5015336869/6250000000) | certificate | **refused** (`not above the enclosed lower bound`) | 8 s |
| below it | 4/5 | certificate | **refused** (threshold) | 8 s |
| just below the cell-wise PD limit 0.81991 | 819/1000 | lmaxc 2, lmax 2, epsc 0.15 | **refused: B_P not PD**, min eig -6.975e-02 | 8:34 |
| just above it, below the exact-weight floor | 41/50 | lmaxc 2, lmax 2, epsc 0.15 | **refused: B_P not PD**, min eig -6.875e-02 | 7:57 |
| `--pdtest` (skips only the threshold, build only, can never certify) | 4/5 | lmaxc 2, lmax 2, epsc 0.15 | **refused: B_P not PD**, min eig -8.875e-02 | 9:52 |
| PD floor (build only, diagnostic) | 83/100 | certificate (refines to 17.5 M pieces) | PD, min eig 5.05e-04 (same value on ssh:waseda-hpc) | 12:38 |

0.81991 is the cell-wise PD limit of the design (reported by the design SDP; attained at the edges, re-entrant edges and vertices, where lambda_max(W_T) = 0.81991); the exact-weight floor with the certificate refinement lies in (0.82, 0.83] for the refinement depths tried. No certificate below 169/200 was attempted.

#### 5.A.2 Corrupted correctors (ssh:waseda-hpc, `sc85/`)

`certify` at kappa0 = 17/20 on the G2 data with `--corrupt 0.01` (1 % of max|chi|, zero on fixed dofs and consistent with the wall ties) in the coarse-piece configuration (`--lr 2 --lmaxc 3 --lmax 4 --epsc 0.15`; pieces 2 052 197 (S3) / 6 156 591 (Q), all B_P PD, min eig 5.7e-4) with the oracle-o5 correctors of that configuration (`corr_G2_Q0_k85_c3.npz` sha256 824d7e2e..., `corr_G2_S1_k85_c3.npz` 258c6898...), 24 procs:

| class | lambda_up (corrupted) | certified |
|---|---|---|
| S1 | **2.7297e7** (27 296 536.65; Gram 2358 s, 1.00e9 points) | no |
| Q0 | **1.0337e7** (10 336 635.96; Gram 14 291 s, 3.01e9 points) | no |

`RESULT` line: `RESULT: NOT CERTIFIED kappa(fichera) <= 17/20` (wall 4:53:32 on 24 procs, max RSS 21.2 GB). The run cannot certify by construction (`--corrupt` != 0) and the bound explodes in both classes, as for the cube, the L-prism and the 9/10 test (5.B.2).

#### 5.A.3 Monte Carlo estimate of the true lambda_max (binding class Q0; float, `lc_mc.py`, not a bound)

Certificate correctors `corr_c85_Q0.npz` (sha256 57413eb0..., `sc85/`) and `corr_c845_Q0.npz` (sha256 f7710e1e..., `sc845/`), 32 uniform points per multiplier tetrahedron of F2 (7 155 456 points), seeds 11 and 12, 8 procs on ssh:waseda-hpc, 11-14 min wall each, 9.8 GB:

| kappa0 | lambda_MC (seed 11 / 12) | oracle estimate | lambda_up |
|---|---|---|---|
| 17/20 | 0.907930 / 0.907823 | 0.938315 | 0.942551 |
| 169/200 | 0.931371 / 0.931259 | 0.963386 | 0.967969 |

lambda_MC < oracle < lambda_up in both cases, no point with a non-positive weight (exact values 0.9079300866020275 / 0.9078226529679589 in `mc_k85_Q0_s11.json` / `_s12.json`; 0.9313711272269755 / 0.9312586977246258 in `mc_k845_Q0_s11.json` / `_s12.json`). The gap MC -> oracle (0.030-0.032) is the piecewise weight; oracle -> lambda_up (0.004-0.005) the rims, Young terms (delta 0.015-0.017) and interval radii.

### 5.B Self-checks of the 87/100 certificate (data V4)

#### 5.B.1 Refusals (data V4, certifier certF; ssh:hpc, `st4/`)

| test | kappa0 | result | wall |
|---|---|---|---|
| at the rigorous lower bound | 802453899040/10^12 (= 5015336869/6250000000) | **refused** (`not above the enclosed lower bound`) | 2 s |
| below it | 4/5 | **refused** (threshold) | 2 s |
| below the exact-weight PD floor, certificate piece parameters | 17/20 | **refused: B_P not PD**, min eig -9.800e-03 (13.8 M pieces) | 3:28 |
| just below the design's cell-wise PD limit 0.84994 | 849/1000 | **refused: B_P not PD**, min eig -7.213e-02 (lmaxc 2) | 2:33 |
| `--pdtest` (skips only the threshold, build only, can never certify) | 4/5 | **refused: B_P not PD**, min eig -1.211e-01 | 4:02 |
| (design study) coarse pieces | 87/100 | refused: B_P not PD, min eig -6.848e-03 (o3, waseda) | |

#### 5.B.2 Corrupted correctors (ssh:hpc, `sc87/`)

`certify` at kappa0 = 9/10 on the V4 data with the c90 correctors and `--corrupt 0.01` (1 % of max|chi|, zero on fixed dofs and consistent with the wall ties, so the corrupted corrector stays admissible; the test measures only the Gram). Class S1: **lambda_up = 5.711e5** (Gram 1675 s on 16 procs). Class Q0: **lambda_up = 2.151e5** (215 076.65; Gram 8225 s on 16 procs, 9.94e8 points). Result line: `RESULT: NOT CERTIFIED kappa(fichera) <= 9/10` (wall 3:03:01, max RSS 6.2 GB). The run cannot certify by construction (`--corrupt` != 0) and the bound explodes, as for the cube and the L-prism. The test used the cheaper 9/10 configuration (same data, verifier and corrector space as 87/100, coarser pieces), as in the L-prism audit.

#### 5.B.3 Monte Carlo estimate of the true lambda_max (binding class Q0, 87/100; float, `lc_mc.py`, not a bound)

True Gram G_ab = sqrt(w_a w_b) |H| int_F2 k_a^T C'(x)^-1 k_b with the pointwise weight C'(x) = kappa0 I - W_T + (Phi(x) - rho_up(x)) e0e0^T and the certificate's corrector (`corr_c87_Q0.npz`), 64 uniform points per multiplier tetrahedron (3 687 936 points), seeds 11 and 12 (ssh:hpc, 6 procs, 12-13 min each, 2.8 GB):

| kappa0 | lambda_MC (seed 11 / 12) | oracle estimate | lambda_up |
|---|---|---|---|
| 0.87 | 0.866822 / 0.866386 | 0.903161 | 0.922347 |

lambda_MC < oracle < lambda_up, no point with a non-positive weight. The gap MC -> oracle (0.036) is the piecewise weight (phi_min with the chord bound); oracle -> lambda_up (0.019) the rims/Young terms (delta 0.249) and interval radii.

### 5.4 Reduction checks

- Exact: `s3_identity_check.py` verifies in Q[S3] the identities e_E p_- c^-1 p_+ c p_- = (3/4) e_E p_- and e_E p_+ c^-1 p_- c p_+ = (3/4) e_E p_+, the isotypic idempotents (sum 1, idempotent, orthogonal, e_E central) and p_- e_triv = p_+ e_sgn = 0 (all True).
- Float consistency: the E-sector dominates Q0 (V4 at 0.9: S0 0.145 vs Q0 0.832), as the theorem requires for the certificate classes to be sufficient (S0 is contained in Q0 anyway).
- Exact data symmetry: S3-invariance of mesh, multiplier and balls on the whole domain, checked in every run (section 2.2).

### 5.5 Reproducibility across hosts

The build of G2 at 0.84 (fine pieces) gives the same smallest eigenvalue 0.008546993192434484 on ssh:waseda-hpc and ssh:hpc, and at 0.83 0.0005050805745469732 on both.

### 5.6 Regression on the cube and the L-prism (ssh:waseda-hpc, `reg/`)

Old = L-prism v5 modules, new = certF, same command, 16 procs:
- **Cube** (data `rec.npz`, n = 16, sha256 102a1ae1...; class 000 at 769/1000, the r6 parameters): `oracle` with both versions: the entire build record (tiling, multiplier, harmonic, balls, 3 373 788 pieces, weights) is identical, the float estimate is 0.51769 in both, and the corrector files are **bit-identical** (sha256 52c40f1370b74b52...).
- **L-prism** (data L7, sha256 d5e75392...; class 0010 at 94/100 with the archived c94 corrector, sha256 2704eec7...): `certify` with both versions: lambda_up = **0.9571934981085075** in both (= the value of the v5 re-verification in the L-prism audit), the Gram matrices Gm, Gr, Gd are bit-identical, the build records are identical; only the timings differ.

## 6. Compute record

Private env on ssh:waseda-hpc: `~/App/lbbFichera/env` (micromamba, conda-forge: Python 3.11, numpy 2.4.6, scipy 1.17.1, python-flint 0.9.0, scikit-sparse, clarabel 0.11.1, threadpoolctl; created as a clone of the setup of `~/App/lbbLcert/env`). Code `~/App/lbbFichera/code/{certF, base_lprism_v5, lbbF_design.py, lbb3d.py, lbb3d_poly.py}`; work dir `~/App/lbbFichera/work/`. On ssh:hpc: work dir `/mnt/ssd2T-2/lbbFichera/work/`, code `/mnt/ssd2T-2/lbbFichera/code/`, interpreter `/mnt/ssd2T-2/lbbcert/env/bin/python` (existing env with the same numpy/scipy/flint/clarabel versions, used read-only; no scikit-sparse, so no oracle runs there). `~/App/lbbLcert`, `~/App/lbbpoly`, `~/App/lbbaudit`, `~/App/lbbcert_r6` were only read (regression inputs). All jobs were started detached (`setsid nohup`) and polled; `free -g` was read before launches (waseda always > 1.8 TB available; hpc > 100 GB available).

| run | host | what | procs | wall | max RSS |
|---|---|---|---|---|---|
| d1 (V1-V6) | waseda | 6 coarse designs in parallel (2-4 threads each) | ~20 | 5-14 min | <= 7 GB |
| d2-d7 (D, E, F, G) | hpc | 20 designs (coarse 15-20 min, fine 20-100 min) | 12-24 | | <= 40 GB (G5) |
| o1 | waseda | pipeline test, t1 at 0.9 (stopped in Q0: N = 1996) | 16 | ~25 min | |
| o2 | waseda | V4, V5 oracles at 0.9 (Q1 parts stopped) | 16 + 16 | 22-29 min | |
| reg | waseda | regression old/new on cube and L-prism | 16 | 4 x 12-20 min | 5.3 GB |
| **c90** | waseda | **certificate 9/10** | 32 | **51:59** | 5.9 GB |
| o3, pd1, pd2, pd3 | waseda | V4 at 0.88/0.87, PD builds V4, F2, G2 | 8-16 | 2-20 min each | |
| o4 | waseda | V4 at 0.87 fine, P2 and refined P2 | 32 + 32 | 39 / 41 min | 24 / 177 GB |
| **c87** | waseda | **certificate 87/100** | 32 | **3:21:49** | 12.2 GB (22.0 GB self + children) |
| o5, o6, o7 | waseda | G2 at 0.85 (coarse, fine), 0.845 (lr 3 attempt stopped at 32 M pieces; lr 2) | 16-32 | 36-55 min | |
| **c85** | waseda | **certificate 17/20** (fallback) | 32 | **4:37:58** | 18.4 GB (36.4 GB self + children) |
| **c845** | waseda | **certificate 169/200** (headline) | 32 | **5:18:41** | 17.6 GB (34.1 GB self + children) |
| st, st4, pdh | hpc | refusals, PD builds | 4-16 | 2 s - 13 min | <= 11 GB |
| sc87 | hpc | Monte Carlo (2 seeds) + corrupted correctors (9/10) | 6 + 16 | 13 min each / 3:03:01 | 2.8 GB / 6.2 GB |
| sc85 | waseda | Monte Carlo (2 seeds) + corrupted correctors for 17/20 | 8 + 24 | 11:38, 14:10 / 4:53:32 | 9.8 GB / 21.2 GB |
| sc845 | waseda | Monte Carlo (2 seeds) for 169/200 | 8 | 13:37, 11:55 | 9.8 GB |

Cores: my processes stayed within 64 on ssh:waseda-hpc (peak 64: two 32-process certificates, or 32 + 32 oracles) and within 24 on ssh:hpc. Memory: largest single run 177 GB (o4, refined-corrector oracle); otherwise <= 40 GB. Disk: ~25-30 GB in `~/App/lbbFichera` (correctors 0.12-0.9 GB each with P2 on the mesh, 3 GB for the refined one). Other users' jobs loaded both hosts heavily part of the time (waseda load average up to ~240), which lengthened the Gram phases.
One incident: when stopping my own pd1 run I used `pkill -f '[r]un.sh' -P 1`, a pattern broader than necessary (it targets every detached `run.sh` of the account). A process list taken immediately afterwards showed no foreign `run.sh` job and all other users' long-running processes intact; later stops were done by explicit PIDs only.

## 7. Smaller kappa0 (status at the time of this report)

- **169/200: CERTIFIED** (headline; sections 0, 4, 5.A). **17/20: CERTIFIED** (fallback).
- No certificate below 169/200 was attempted. The exact-weight PD floor of G2 with the certificate refinement lies in (0.82, 0.83] (PD at 0.83 with min eig 5.1e-4 after refinement to 17.5 M pieces; refused at 0.82 with shallower refinement); the cell-wise edge/vertex limit of the Kuhn meshes tried is 0.815-0.82. The float oracle of Q0 rises from 0.938 (17/20) to 0.963 (169/200), so the oracle-to-1 margin at 0.84 would be small with this design and corrector space. A certificate below about 0.84 would need a design with a lower edge/vertex limit (finer grading at the edges and the Fichera vertex) and a richer corrector space (`--cref 1`, about 10 M dofs for G2). The true kappa(Om_F) is >= 0.80245.

## 8. Deviations (honest list)

1. **Symmetry reduction**: Q0 (abelian subgroup {I, x<->y}) plus S1 (one-dimensional character of S3), instead of two transposition classes. This needs the E-sector lemma (section 2.1), proved on paper with an exactly checked group-algebra identity; it is not machine-checked as a whole. The unreduced (no-symmetry) computation was not run, and no float cross-check of the E-sector equality (e.g. an oracle of Q1 against Q0) was completed (the V4 Q1 oracle was stopped to free cores).
2. **Correctors computed in separate oracle runs** (o2 for 9/10, o4 for 87/100, o6 for 17/20, o7 for 169/200) with the same data, kappa0 and piece parameters; correctors are not part of the trust base (sha256 recorded).
3. **Corrector space**: P2 on the multiplier mesh (`--cref 0`) in all certificates. The refined space (`--cref 1`) improves the V4 oracle at 0.87 by 0.017 but needs 177 GB for V4 and would exceed the memory budget for G2 (about 10 M dofs).
4. **Corrupted-corrector tests** with the coarse-piece configuration of the same data (verifier and corrector space unchanged): at 17/20 on G2 (correctors of oracle o5) for the G2 certificates 17/20 and 169/200, and at 9/10 on V4 for the 87/100 certificate; not with the fine certificate pieces themselves (a fine run costs 3.4-4.6 h on 32 procs).
5. **Monte Carlo**: binding class Q0 only, two seeds each (169/200, 17/20 and 87/100); the error is estimated from the seed spread, not by a confidence interval; the `half_sample_quotients` field of `lc_mc.py` splits chunks spatially and is not an error estimate.
6. **PD floors** not bisected: G2 with the certificate piece parameters is PD at 0.83 (min eig 5.1e-4); the refusals at 0.82 and 0.819 used shallower pieces (lmaxc 2, lmax 2), so (0.82, 0.83] is not a bracket for the certificate refinement itself and no G2 floor was extrapolated; V4 bracketed in (0.85, 0.87), estimated at about 0.860.
7. **Design runs with an infeasible prune or polish stage** (V2, V3, D1, D5, E3; and G1, G3, G4, D2, V6 infeasible in stage 1) were discarded; their exported files are not used anywhere.
8. **Local machine**: one float design smoke test (t1, 14 min, 7 GB) ran locally by mistake of scale; nothing from it is on the proof path (its data were used only for the first pipeline test o1).
9. **Trust base**: as in the round-5 cube audit and the L-prism audit, plus the pen-and-paper points of section 2.1 (domain independence of Theorems fv, rel, Lemmas mult, ball; the S3 isotypic decomposition and the E-sector lemma; Corollary cor:class for non-involutive group elements; the wall conditions of the correctors; the exact rescaling identity of the functionals). Software stack unchanged (CPython integers and Fractions, IEEE arithmetic with the interval error bounds, FLINT/Arb, CHOLMOD only in the float oracle).
10. **Self-checks of 169/200 taken over from 17/20**: the refusals (5.A.1) and the corrupted-corrector test (5.A.2) were run on the same G2 data with the same verifier, at 17/20 (corruption) and at the listed kappa0 (refusals); they were not repeated at 169/200. Only the Monte Carlo was run with the 169/200 corrector.
11. **Stale comment in a script**: the comment line of `st4/run.sh` (ssh:hpc) cites the V4 data hash as 'fa2...'; this is wrong (fa851496... is the G2 hash). The input hash actually recorded by that run in `st4_inputs.sha256` is 0a7ce2e4... = V4, as stated in 5.B.1. The comment has no effect on any result.

## 9. Files left on the hosts

- ssh:waseda-hpc `~/App/lbbFichera/`: env (~0.5 GB), code (`code/certF/`), `work/` with all runs: certificates `c90/`, `c87/`, **`c85/`** (17/20: `fichera_G2.npz`, `corr_c85_Q0.npz`, `corr_c85_S1.npz`, Gram matrices `cert_k85_G*.npz`, `cert_k85.json`, `cert_k85.log`, `cert_k85.sha256`, `run.sh`), **`c845/`** (169/200: `fichera_G2.npz`, `corr_c845_Q0.npz`, `corr_c845_S1.npz`, `cert_k845_G*.npz`, `cert_k845.json`, `cert_k845.log`, `cert_k845.sha256`, `run.sh`), oracles `o1-o7/` (correctors; `o5/corr_G2_{Q0,S1}_k85_c3.npz` used by the 17/20 corruption test, `o6/` the source of the 17/20 correctors), PD builds `pd1-pd3/`, regression `reg/`, self-checks **`sc85/`** (17/20: `mc_k85_Q0_s11/12.json/.log`, `corrupt_k85.json/.log`, `sc85_inputs.sha256`, `run.sh`), self-checks **`sc845/`** (169/200 Monte Carlo: `mc_k845_Q0_s11/12.json/.log`, `sc845_inputs.sha256`, `run.sh`), transfer chunks `xfer/` (2 GB, the split c87/c90 correctors).
- ssh:hpc `/mnt/ssd2T-2/lbbFichera/`: code, designs `work/d2-d7/` (G2 in `d5/`, copy in `d6/`), self-checks `work/st/` (G2 refusals), `work/st4/` (V4 refusals), `work/sc87/` (87/100: Monte Carlo and 9/10 corruption; copies of corr_c87_Q0, corr_c90_Q0, corr_c90_S1, sha256-checked), PD builds `work/pdh/`; `/home/xfliu/scratch2/lbbFichera/` (upload staging incl. 1.9 GB corrector chunks).
- Correctors are not downloaded (0.46-3.3 GB each); they are identified by sha256 and path in `lbb3d_fichera_G2_all.sha256`.

## 10. Artifacts

Final (169/200 and 17/20, data G2): 
- [lbb3d_cert_fichera_k845.json]({{artifact:01c397eb-6133-4b88-8645-c49e2d378ae5}}) - certificate 169/200
- [lbb3d_cert_fichera_k845.log]({{artifact:3a0f44e4-b6fa-483a-80f6-054a3256b98d}}) - log 169/200
- [lbb3d_cert_fichera_k85.json]({{artifact:3b856795-4b54-4351-a34c-21069fe365ef}}) - certificate 17/20
- [lbb3d_cert_fichera_k85.log]({{artifact:97f2a0e8-6136-4d43-a394-a176fa5ee958}}) - log 17/20
- [lbb3d_fichera_G2_all.sha256]({{artifact:19520d15-348e-4c10-b5ce-58ec918bd52e}}) - sha256 of data, verifier, correctors (hash + server path), outputs
- [lbb3d_fichera_design_G2.npz]({{artifact:89dade02-9661-4894-8d1b-0839ba45bfb7}}) - exact data G2
- [lbb3d_fichera_selfchecks_logs.tgz]({{artifact:6e074324-e158-4651-9d1e-ff153736827f}}) - all run scripts, logs, MC and corruption JSON (v2)
- [fichera_macros_169.tex]({{artifact:f7236964-b829-4855-b793-ed33a5540173}}) - paper macros for 169/200
- [fichera_macros_169_review.md]({{artifact:02235e8d-37d3-4c5b-9143-b73dd2a98589}}) - macros whose surrounding text needs review


Earlier (9/10, 87/100, version 1 of this report): 
- [lbb3d_cert_fichera_k87.json]({{artifact:44ef0d93-0123-4573-b319-de3a0751455d}})
- [lbb3d_cert_fichera_k87.log]({{artifact:3a30d5f8-1003-425d-ba70-32ebe7639dd1}})
- [lbb3d_fichera_k87_all.sha256]({{artifact:eef9e6ee-d04f-4448-a756-cceb5abb86ee}})
- [lbb3d_cert_fichera_k90.json]({{artifact:9e7833fa-23e4-4d84-91f3-8e47377d39b4}})
- [lbb3d_cert_fichera_k90.log]({{artifact:99b6ec99-91b9-439d-aad5-d1402f0e9112}})
- [lbb3d_fichera_design_V4.npz]({{artifact:8449a948-62a7-4734-b7e0-f1af42362a32}})
- [lbb3d_fichera_code.tgz]({{artifact:44ba3dfb-1232-477d-99de-2df8af5c7136}})
- [lbb3d_fichera_certifier_changes.diff]({{artifact:63402996-9b2c-42c6-9c04-bd9da3561c60}})
- code bundle and diff (unchanged, used by all certificates) are in the list above.

