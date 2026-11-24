# Rigorous lower bound for the inf-sup constant of the L-shaped prism: kappa(L-prism) <= 37/40

Domain Om = ((-1,1)^2 \ [0,1)^2) x (0,1): L-shaped prism with re-entrant edge x = y = 0 (opening 3pi/2). Data: float design L7 (`lbb3d_poly_lprism_L7.npz`, sha256 `d5e75392f88f925fb22926d006e90714f24f89cbcbd7a0f99fdceedc97919126`).
Certifier: the matrix-weight multiplier certifier of the cube/box (`lbb3d_certify.py`, box generalisation), generalised to the L-prism (section 2). Host of every result: **ssh:waseda-hpc**. The local machine was used only for editing and tiny tests (< 1 min, < 2 GB).

## 0. Headline

| kappa0 | status | beta(L-prism) >= (rounded down) | max lambda_up (class) | lambda_up 0000 / 0001 / 0010 / 0011 | certifier | wall (host) |
|---|---|---|---|---|---|---|
| 94/100 = 0.9400 | **CERTIFIED** | 0.173205 | 0.957193 (0010) | 0.077468 / 0.077244 / 0.957193 / 0.475134 | v4 | 47:33.51 on 44 procs |
| 93/100 = 0.9300 | **CERTIFIED** | 0.187082 | 0.954154 (0010) | 0.075987 / 0.075793 / 0.954154 / 0.476340 | v4 | 4:29:44 on 64 procs |
| 37/40 = 0.9250 | **CERTIFIED** | 0.193649 | 0.982951 (0010) | 0.076858 / 0.076665 / 0.982951 / 0.485094 | v5 | 1:52:13 on 72 procs |

**Result (computer-assisted, rigorous): kappa(L-prism) <= 37/40, hence beta(L-prism)^2 = (1 - kappa)/2 >= 3/80 and beta(L-prism) >= 0.193649** (= 193649/1000000, rounded down exactly).
Together with the supplied rigorous lower bound: 0.913334979008 <= kappa(L-prism) <= 0.9250, i.e. 0.193649 <= beta(L-prism) <= 0.208165.
Each certificate is the line `RESULT: CERTIFIED kappa(lprism) <= kappa0` of a single run that covers all four symmetry classes 0000, 0001, 0010, 0011 (section 2.1). No corruption, no pdtest, and the full class list are required by the driver.

## 1. Domain, classes, criterion

- Computational domain: Omega = L x (-1/2, 1/2), L = (-1,1)^2 \ [0,1)^2 (the L-prism shifted by -1/2 in z).
- Symmetry group G = {I, Z, Q, QZ}, with the z-mirror Z and the diagonal mirror Q: x <-> y. There are four classes (s_3, e), written 0000, 0001, 0010, 0011. The fundamental region is the quarter F = {y >= x} ∩ L x [0,1/2], with |G| = 4.
- The design report's z-classes are unions of these: 000 = 0000 ⊕ 0001 and 001 = 0010 ⊕ 0011. The binding class is **0010**: h even in z and odd under x <-> y.
- Criterion: Theorem `rel` of `lbb3d_cube.tex`, unchanged, with C' = B_P + psi_P e0e0^T on every piece (Sherman–Morrison chord bound). Grundmann–Möller rules with exactness checked in rational arithmetic, midpoint-radius interval accumulation, Young rims, and the final Gershgorin test in Arb.

## 2. Generalisation of the certifier to the L-prism (every change)

Base: the box-generalised modules of `lbb3d_certify_box_code.tgz` (`lc_core.py`, `lc_geom.py`, `lc_cert.py`, `lc_cert2.py`, sha256 of `lc_cert2.py` 652bbde2...).
New module `lc_dom.py` (exact domain and group description). Every changed line in the old modules is marked `[L-prism generalisation]`; the unified diff is `certL_changes.diff`.
`lc_core.py` is unchanged. With a cube/box data file (no `lprism` domain key) the old code paths are used, except `ClassData`, which was rewritten group-generically. It was checked to be **bit-identical** to the old one on the certified box data B20 (functionals, weights `s2q`, copy coefficient matrices, `usegam`, all six classes; N = 244, 246, 265, 265, 286, 289).

### 2.1 Mathematics used (pen and paper, beyond the round-5 cube audit)

**Domain.** In computational coordinates Omega = L x (-1/2, 1/2), with L = (-1,1)^2 \ [0,1)^2. This is the L-prism shifted by -1/2 in z (kappa is translation invariant). The re-entrant edge is {x = y = 0}, with opening 3pi/2. Omega is bounded and connected but not convex.
- Theorem fv (beta^2 = (1-kappa)/2) holds for every bounded domain (manuscript, proof unchanged).
- Lemma mult needs m Lipschitz on closure(Omega) with m = 0 on dOmega; the truncation argument is domain-independent.
  For a continuous piecewise-linear m on a conforming tiling, the Euclidean Lipschitz property also holds across the notch. If the segment [x,y] leaves Omega at boundary points p, q, then |m(x)-m(y)| <= |m(x)-m(p)| + |m(q)-m(y)| <= L(|x-p|+|q-y|) <= L|x-y|, since m(p) = m(q) = 0.
- Lemma ball and the representers need only B(a_k, R_k) ⊂ Omega. The certifier now checks the inequality R_k <= dist(a_k, R^3 \ Omega) exactly, instead of the equality R_k = dist used for the box. One ball has the irrational distance sqrt(2)/4 to the re-entrant edge, and its R = 181/512 < sqrt(2)/4.
  The exact test is R <= min(1 -+ x, 1 -+ y, 1/2 -+ z) and R^2 <= dist_2D((x,y), [0,1]^2)^2 = max(0,-x)^2 + max(0,-y)^2 (+ terms for x, y > 1). The test uses rationals only.
- Re-entrant edge, its two end vertices (0,0,+-1/2), and the convex edges and vertices: nothing in Theorem rel or its proof is local. The certifier checks B_P > 0 exactly on every piece, wherever it is. The fan structure of the design multiplier at the re-entrant edge (4 sectors 45/45/90/90 degrees, as built by the design code) enters only through W_T. No fan constant is assumed anywhere.
  For information only, the build reports lambda_max(W_T) and min eig(B_P) for tetrahedra touching the re-entrant edge, its end vertex, the convex edges, the convex vertices, and elsewhere (section 4).

**Symmetry group and classes.** G = {I, Z, Q, QZ}, with Z(x,y,z) = (x,y,-z) and Q(x,y,z) = (y,x,z). All elements map Omega onto itself and are involutions; G is isomorphic to Z2 x Z2.
- U_g F(x) = (det g h(gx), g^T g(gx)) preserves M and M_0, and both quadratic forms (proof of the manuscript's symmetry reduction, verbatim for any orthogonal g with g Omega = Omega). If m(gx) = g m(x), it also preserves int F^T W F.
- The characters are chi(Z) = (-1)^{s_3} and chi(Q) = (-1)^e. M_0 splits orthogonally into four classes (s_3, e), labelled `00 s_3 e`: 0000, 0001, 0010, 0011. kappa is the maximum over the classes.
  In class (s_3, e), h is odd in z if s_3 = 0 and even if s_3 = 1; h is odd under x <-> y if e = 0 (det Q chi(Q) = -1) and even if e = 1. The constants (gamma e0) belong only to 0011, the class with chi = det on G.
- The z-class 001 of the design report (h even in z) = 0010 ⊕ 0011, and 000 = 0000 ⊕ 0001. In exact arithmetic its Gram matrix is block diagonal, so lambda_max(z-class) = max over the two blocks.
  This was confirmed numerically: the unreduced z-class 001 on the half-prism (N = 508) gives the float estimate 0.9519130735039. The quarter classes 0010 / 0011 (N = 252 / 256) give 0.9519130735042 / 0.4722841 (section 5.4).
- Fundamental region F = {y >= x} ∩ L x [0,1/2] (a union of the square [-1,0]x[0,1] and the triangle {-1 <= x <= y <= 0}, times [0,1/2]), with volume 3/4. Integrals over Omega are |G| = 4 times the integrals over F. This replaces the factor 8 of the cube/box code (it applies to Gm, Gr, Gd, their error bounds, and delta).
- **Multiplier on Omega** = the G-equivariant extension of m|_F. It is continuous iff m_3 = 0 on z = 0 and m_1 = m_2 on x = y (checked exactly at the vertices, P1). It vanishes on dOmega iff m = 0 at all vertices on the true boundary pieces of F (checked).
  The design m on the half-prism was additionally checked to be exactly Q-equivariant (the mesh is Q-invariant and m(Qx) = Q m(x) at every vertex). The extension is therefore the design multiplier itself.
- **Balls**: one representative per Q-orbit (the one with a_y >= a_x). It was checked exactly that the 40 design balls form Q-orbits with equal (R, r, beta, p, q): 21 representatives, 2 of them on the diagonal. The copies are the G-orbits (58 copies), so Phi and rho_up are the design's.
- **Class-projected representers** (`ClassData`, group-generic): Pi D_kj = (1/|G|) sum_g chi(g) U_g D_kj = sum over copies c = g^{-1} a of psi(|x-c|)^mu P_{c,j}(x-c) e0, where P_{c,j}(z) = (1/|G|) sum_{g: g^{-1}a = c} chi(g) det(g) Y_j(gz).
  The coefficients are exact rationals (integers / 4, exact in binary64, checked). For F in the class, l_kj(F) = int F . Pi D_kj.
  - Functionals with Pi D_kj = 0 vanish on the class and are dropped. For balls on z = 0 this is the old parity filter.
  - For a ball on the diagonal, Y_j o Q = +-Y_j' (the harmonic basis is closed under the swap up to sign; checked). A functional whose projected representer equals +-an earlier one of the same ball is merged into it with count 2. This is an exact identity on the class, l_j(F)^2 + l_j'(F)^2 = 2 l_j(F)^2. The merged counts are 2, 2, 6, 6 for classes 0000, 0001, 0010, 0011.
  - Weight w_a = mult_k * count_a * beta_k, with mult_k = |G-orbit of a_k|, since sum over the orbit of int phi h_d^2 = mult_k int phi_k h_d^2 for F in the class (basis independent).
- **Correctors** chi = (phi, s) on F, extended by U_g D*(phi, s) = D*(det g g^T phi(g.), s(g.)). The class condition is det g g^T phi(gx) = chi(g) phi(x), s(gx) = chi(g) s(x).
  On the mirror plane of g, continuity of the extension requires phi = chi(g) det(g) g phi and s = chi(g) s.
  - z = 0: the old parity rule (s_3 = 0: phi_1 = phi_2 = 0; s_3 = 1: phi_3 = 0, s = 0).
  - x = y: e = 0: phi_3 = 0, phi_2 = -phi_1, s free; e = 1: s = 0, phi_2 = phi_1, phi_3 free.
  - The ties phi_2 = +-phi_1 are new. They are handled by a prolongation matrix in the oracle (A_red = T^T A T), and checked **exactly** in the verifier on the loaded integer corrector, together with the zero conditions on all fixed dofs.

### 2.2 Code changes (file by file)

1. `lc_dom.py` (new): signed-permutation group elements (apply, det, inverse, compose; polynomial substitution Y(gz)); class characters; the fundamental region as convex cells and boundary pieces tagged `true` / `mirror_z` / `mirror_diag`, with exact membership tests on the integer vertex lattice; the exact ball-in-Omega test; option diag = 0 (G = {I, Z} on L x [0,1/2], 2 classes 000, 001) for cross-checks.
2. `lc_cert.Data`: refusal threshold `KAPPA_LOWER_BY_DOMAIN['lprism'] = 913334979008/10^12` (supplied rigorous lower bound); group and class list from `lc_dom`; `_reduce_diag()` = the exact Q-invariance checks of mesh, m and balls, then restriction to the quarter (62 208 of 124 416 tetrahedra; no tetrahedron crosses x = y, checked); copies = G-orbits.
3. `lc_cert.ClassData`: group-generic projection, dropping, merging and weights as above; `usegam` iff chi = det on G.
4. `lc_geom.mesh_checks_dom`: exact tiling of the non-convex F. The checks are: vertices in closed F; nondegenerate tets; sum of |det| = 6 |F|; faces shared by <= 2 tets; every boundary face inside one closed convex boundary piece of F; the two tets of an interior face on opposite sides. The covering number is then locally constant off dF, 0 on the connected exterior, hence 1 on F by the volume identity.
5. `lc_geom.multiplier_checks_dom`: m = 0 on true-boundary vertices (outer faces x = -1, y = 1, notch face x = 0, top z = 1/2), m_3 = 0 on z = 0, m_1 = m_2 on x = y.
6. `lc_cert2.ball_checks2`: a_k in closed F and B(a_k, R_k) ⊂ Omega (exact), r <= R, R' = 63/64 R < R, beta > 0.
7. `lc_cert2.SpaceP2._constraints_dom`: node pieces are decided exactly from the coordinates (vertices, and edge midpoints at doubled scale). All 4 components are fixed on true-boundary nodes, the parity rules apply on mirror nodes, and the ties apply on x = y. `prolong()` builds T.
8. `lc_cert2.run_oracle2`: prolongation T; 64-bit CHOLMOD indices above 600 000 dofs; threaded BLAS (threadpoolctl) for the factorization only; contiguous chunks with in-chunk summation of A and L; one COO concatenation.
   The oracle also prints a **float** estimate of lambda_max(G) by the Galerkin identity, S(DD - L^T A^-1 L)S|G|. It uses the oracle quadrature and no Young/rim terms, and is not part of the proof.
9. `lc_cert2.load_corr2`: exact check of the ties; the corrupted-corrector test perturbs consistently with the ties (so that the corrupted corrector is still admissible).
10. `lc_cert2.run_verify2`: factor |G| instead of 8.
11. `lc_cert2`, optional refined corrector space `--cref 1`: continuous P2 on the red refinement of every multiplier tetrahedron (8 children; conforming, since face refinements are canonical). All pieces are at level >= 1, and each lies in one child; its child-relative barycentric coordinates are lam B_k^-1 with integer B_k^-1. Checked exactly: B_k^-1 integral, B_k^-1 B_k = I, lam_rel >= 0, lam_rel B_k = lam, and every child has volume |T|/8. Gram integration per corrector tetrahedron (`tet_groups`); the weights stay per piece.
12. `lc_cert2.w_diagnostics` (informational): lambda_max(W_T) and min eig(B_P) by location.
13. Driver: `--diag`, `--cref`, `--pdtest`. `--pdtest` skips only the kappa-lower-bound refusal, is allowed only with `build`, and can never certify. `CERTIFIED` requires the full class list 0000,0001,0010,0011, no corruption, and no pdtest.
14. `lc_mc.py` (new, float): Monte Carlo estimate of the true Gram matrix with the pointwise weight C'(x) = kappa0 I - W_T + (Phi(x) - rho_up(x)) e0e0^T (section 5.3).

## 3. Certified runs (all on ssh:waseda-hpc)

### kappa0 = 94/100 (CERTIFIED)

Command parameters: `--diag 1 --cref 0 --lr 2 --lmaxc 3 --lmax 4 --epsc 0.15 --mu 2 --procs 44`; certifier v4 (`lc_cert2.py` sha256 `57ca516513ab97aa49c8c0a857e21887753ac2109d44c6535f1bfcededb98520`); data sha256 `d5e75392f88f925fb22926d006e90714f24f89cbcbd7a0f99fdceedc97919126`; rules (GM s) (1, 2, 3, 4, 5, 7, 8), each machine-checked exact to degree 2s+1.
Exact build checks passed: tiling of F (127584 faces, 6336 boundary faces: {'true': 4032, 'mirror_diag': 576, 'mirror_z': 1728}), multiplier conditions, harmonic basis, balls, red refinement. Pieces 1010218 (per level [40082, 63768, 905856, 512]). B_P is positive definite on every piece (265773 distinct matrices); the smallest eigenvalue (float) is 0.004074, at the level-2 piece with centroid [-0.4414, 0.3086, 0.1172] (phi_min 1.356, rho_up 0.0091).
Wall 47:33.51, max RSS of the largest process 3.1 GB, getrusage peak (self + children) 6.2 GB.

| class | N | corrector dofs | lambda_up (Arb upper bound) | margin | main+rim (enclosed float) | oracle float estimate | Young t | shift | delta | points | rim pieces | Gram time | corrector sha256 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0000 | 208 | 357701 | 0.077468141 | 0.9225 | 0.074870 | 0.074870 | 3.55e-02 | 1.8e-05 | 2.76e-02 | 422046126 | 543297 | 635 s | `ad49289f19e28d02...` |
| 0001 | 212 | 357701 | 0.077244165 | 0.9228 | 0.074637 | 0.074636 | 3.55e-02 | 2.3e-05 | 2.77e-02 | 422046126 | 543297 | 412 s | `fbe0d8d920cc48b9...` |
| 0010 (binding) | 252 | 357701 | 0.957193498 | 0.0428 | 0.951913 | 0.951913 | 7.08e-03 | 4.3e-05 | 3.12e-02 | 422046126 | 543297 | 689 s | `2704eec7bad9b2b6...` |
| 0011 | 256 | 357701 | 0.475133688 | 0.5249 | 0.472284 | 0.472284 | 1.00e-02 | 5.3e-05 | 3.13e-02 | 422046126 | 543297 | 797 s | `e5131adb24dd267a...` |

### kappa0 = 93/100 (CERTIFIED)

Command parameters: `--diag 1 --cref 1 --lr 3 --lmaxc 4 --lmax 5 --epsc 0.03 --mu 2 --procs 64`; certifier v4 (`lc_cert2.py` sha256 `57ca516513ab97aa49c8c0a857e21887753ac2109d44c6535f1bfcededb98520`); data sha256 `d5e75392f88f925fb22926d006e90714f24f89cbcbd7a0f99fdceedc97919126`; rules (GM s) (1, 2, 3, 4, 5, 7, 8), each machine-checked exact to degree 2s+1.
Exact build checks passed: tiling of F (127584 faces, 6336 boundary faces: {'true': 4032, 'mirror_diag': 576, 'mirror_z': 1728}), multiplier conditions, harmonic basis, balls, red refinement. Pieces 5679176 (per level [0, 359599, 509109, 4756548, 53920]). B_P is positive definite on every piece (1388475 distinct matrices); the smallest eigenvalue (float) is 0.0157, at the level-4 piece with centroid [-0.3145, -0.2529, 0.0615] (phi_min 1.776, rho_up 0.0164).
Wall 4:29:44, max RSS of the largest process 214.2 GB, getrusage peak (self + children) 301.1 GB.

| class | N | corrector dofs | lambda_up (Arb upper bound) | margin | main+rim (enclosed float) | oracle float estimate | Young t | shift | delta | points | rim pieces | Gram time | corrector sha256 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0000 | 208 | 2756741 | 0.075986952 | 0.9240 | 0.075535 | 0.075535 | 7.08e-03 | 1.2e-04 | 1.01e-04 | 2504366382 | 2437307 | 2912 s | `3910367509b698d8...` |
| 0001 | 212 | 2756741 | 0.075792884 | 0.9242 | 0.075302 | 0.075302 | 7.08e-03 | 1.6e-04 | 1.02e-04 | 2504366382 | 2437307 | 2795 s | `452bb935aa526b26...` |
| 0010 (binding) | 252 | 2756741 | 0.954153639 | 0.0458 | 0.953216 | 0.953216 | 1.41e-03 | 2.7e-04 | 1.15e-04 | 2504366382 | 2437307 | 3293 s | `746aeb06ab4cdc8e...` |
| 0011 | 256 | 2756741 | 0.476340178 | 0.5237 | 0.475659 | 0.475659 | 2.24e-03 | 3.3e-04 | 1.15e-04 | 2504366382 | 2437307 | 2359 s | `0573efc4a0d01f8a...` |

### kappa0 = 37/40 (CERTIFIED)

Command parameters: `--diag 1 --cref 1 --lr 3 --lmaxc 4 --lmax 5 --epsc 0.03 --mu 2 --procs 72`; certifier v5 (`lc_cert2.py` sha256 `2b8b9d854d5df9980770dee4a6a8fb2c1f7bd4cbce09f7db12ef789c7afe57fa`); data sha256 `d5e75392f88f925fb22926d006e90714f24f89cbcbd7a0f99fdceedc97919126`; rules (GM s) (1, 2, 3, 4, 5, 7, 8), each machine-checked exact to degree 2s+1.
Exact build checks passed: tiling of F (127584 faces, 6336 boundary faces: {'true': 4032, 'mirror_diag': 576, 'mirror_z': 1728}), multiplier conditions, harmonic basis, balls, red refinement. Pieces 5710774 (per level [0, 359272, 508761, 4779037, 63704]). B_P is positive definite on every piece (1404904 distinct matrices); the smallest eigenvalue (float) is 0.0107, at the level-4 piece with centroid [-0.3145, -0.2529, 0.0615] (phi_min 1.776, rho_up 0.0164).
Wall 1:52:13, max RSS of the largest process 22.4 GB, getrusage peak (self + children) 39.9 GB.

| class | N | corrector dofs | lambda_up (Arb upper bound) | margin | main+rim (enclosed float) | oracle float estimate | Young t | shift | delta | points | rim pieces | Gram time | corrector sha256 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0000 | 208 | 2756741 | 0.076857855 | 0.9231 | 0.076380 | 0.076380 | 7.08e-03 | 1.3e-04 | 1.11e-04 | 2524241524 | 2438729 | 1351 s | `c13b4f15af1aa49f...` |
| 0001 | 212 | 2756741 | 0.076664915 | 0.9233 | 0.076146 | 0.076146 | 7.08e-03 | 1.7e-04 | 1.12e-04 | 2524241524 | 2438729 | 1367 s | `a2cf017fa487d9ce...` |
| 0010 (binding) | 252 | 2756741 | 0.982951223 | 0.0170 | 0.981955 | 0.981955 | 1.41e-03 | 2.9e-04 | 1.26e-04 | 2524241524 | 2438729 | 1633 s | `4b5cfa0aa603156d...` |
| 0011 | 256 | 2756741 | 0.485093615 | 0.5149 | 0.484376 | 0.484376 | 2.24e-03 | 3.5e-04 | 1.26e-04 | 2524241524 | 2438729 | 1792 s | `9c4d2479a7966460...` |

## 4. Edges and vertices (informational, from the 94/100 and 93/100 builds)

The proof does not use any local constant: B_P > 0 is checked exactly on every piece. For the record, the tetrahedra of the quarter F give:

| location | tets | max lambda_max(W_T) | min eig B_P at 0.94 | at 0.93 | at 0.925 |
|---|---|---|---|---|---|
| re-entrant edge x = y = 0 | 108 | 0.8948950 | 0.045105 | 0.035105 | 0.030105 |
| its end vertex (0,0,1/2) (the other end is the z-mirror image) | 9 | 0.8948878 | 0.045112 | 0.035112 | 0.030112 |
| convex edges (outer, notch/top) | 689 | 0.8948953 | 0.045105 | 0.035105 | 0.030105 |
| convex vertices | 12 | 0.8948952 | 0.045105 | 0.035105 | 0.030105 |
| elsewhere (interior, Phi > 0) | 61 413 | 3.0458 | 0.004074 | 0.015698 | 0.010698 |

The design SDP has balanced every edge and vertex to the same value, lambda_max(W_T) = 0.894895, which is the design's float PD limit 0.8948954. This is the "edge floor": below it no weight with Phi = 0 near the edges can be positive definite.
The 3pi/2 re-entrant edge is not a bottleneck of the multiplier. Its planar fan constant (0.21–0.33 for 3–6 sectors) would allow a much smaller value. The SDP did not need it, because the convex edges (2D constant 1/sqrt2 for 2 sectors) bind at the same level.
The 0.94 column is with the coarse pieces (lmaxc 3); the 0.93 and 0.925 columns are with the fine pieces of variant B.

## 5. Self-checks (all on ssh:waseda-hpc)

### 5.1 Refusals

| test | kappa0 | result | wall |
|---|---|---|---|
| at the supplied rigorous lower bound | 14270859047/15625000000 = 0.913334979008 | **refused** (`not above the enclosed lower bound`) | 1 s |
| just below it | 9133/10000 = 0.9133 | **refused** (threshold) | 1 s |
| below the PD floor | 89/100 | **refused** (threshold) | 1 s |
| PD refusal (`--pdtest`: skips only the threshold, build only, can never certify) | 89/100 | **refused: B_P not PD**, min eig -8.788e-02 | 5:40 |
| PD refusal just below the design's float PD limit 0.8948954 | 2237/2500 = 0.8948 | **refused: B_P not PD**, min eig -8.308e-02 | 5:37 |

The two PD tests used bounded refinement (lr 2, lmaxc 2, lmax 2, epsc 0.15, cref 0). A first attempt with lmaxc 4 refined every non-PD edge piece to the cap (161 723 078 pieces) and was stopped; that was pointless, since W_T is constant per tetrahedron and Phi = 0 there.

### 5.2 Exact-weight PD floor (box audit item F4, for the L-prism)

The certifier's B_P = kappa0' I - W_up + (phi_min - rho_up) e0e0^T is piecewise exact, and its floor depends on the adaptive pieces. At fixed pieces the smallest eigenvalue shifts exactly by Delta kappa0 (identity term). The minimiser is the same interior level-4 piece (tet 41368, centroid (-0.3145, -0.2529, 0.0615), inside the large central balls, phi_min 1.776).

| pieces | kappa0 | B_P PD? | min eig B_P |
|---|---|---|---|
| A: lr 2, lmaxc 3, lmax 4, epsc 0.15 (1.01 M / 1.29 M pieces) | 0.94 | yes | 0.004074 → floor ~0.9359 |
| A | 0.93 | **no** (refused) | -0.004600 |
| A′: lr 2, lmaxc 4, lmax 5, epsc 0.15 | 0.93 | yes | 0.000178 → floor ~0.9298 |
| B: lr 3, lmaxc 4, lmax 5, epsc 0.03 (5.68–5.76 M pieces) | 0.9134 (4567/5000) | **no** | -0.000902 |
| B | 0.916 (229/250) | yes | 0.001698 |
| B | 0.92 (23/25) | yes | 0.005698 |
| B | 0.925 (37/40) | yes | 0.010698 |
| B | 0.93 | yes | 0.015698 |

**The exact-weight PD floor of the L7 data with the variant-B pieces lies in (0.9134, 0.916], at about 0.9143** (linear in kappa0: 0.916 - 0.001698). This is above the rigorous lower bound 0.913335. With the coarser pieces it is 0.930–0.936. The float, cell-wise design value 0.8949 is only the edge floor.
So, as for the box, no Gram computation is reachable between the lower bound and ~0.9143 with these data and pieces. Pushing the floor down to the edge value would need finer pieces where Phi varies, i.e. inside the large balls.

### 5.3 Corrupted correctors

Full certificate command at 94/100 (cref 0, the c94 correctors) with `--corrupt 0.01`. The relative perturbation is 1 % of max|chi|, zero on fixed dofs and **consistent with the x = y ties**, so the corrupted corrector is still admissible and the test measures only the Gram.

| class | 0000 | 0001 | 0010 | 0011 |
|---|---|---|---|---|
| lambda_up | 3.533e6 | 3.559e6 | 1.464e7 | 5.691e7 |

`RESULT: NOT CERTIFIED kappa(lprism) <= 47/50`; wall 1:16:28 on 24 procs.

### 5.4 Monte Carlo estimate of the true lambda_max (binding class 0010; float, `lc_mc.py`, not a bound)

The true Gram is G_ab = sqrt(w_a w_b) |G| int_F k_a^T C'(x)^-1 k_b. It uses the pointwise weight C'(x) = kappa0 I - W_T + (Phi(x) - rho_up(x)) e0e0^T and the certificate's corrector. Points are stratified, uniform in every corrector tetrahedron. G_true <= G_up, so lambda_MC < lambda_up is expected.

| kappa0 | corrector | points | seeds | lambda_MC | oracle estimate | lambda_up |
|---|---|---|---|---|---|---|
| 0.94 | c94 (P2 on the mesh) | 3.98 M / 15.9 M / 15.9 M | 11 / 21 / 22 | 0.898044 / 0.897819 / 0.897658 | 0.951913 | 0.957193 |
| 0.93 | c93 (P2 refined) | 15.9 M / 15.9 M | 31 / 32 | 0.930730 / 0.930777 | 0.953216 | 0.954154 |
| 0.925 | c925 (P2 refined) | 15.9 M / 15.9 M | 41 / 42 | 0.958234 / 0.958248 | 0.981960 | 0.982951 |

There are no points with non-positive C'(x). The seed spread is <= 4e-4. The gap MC → oracle (0.023–0.054) is the cost of the piecewise weight: phi_min on the piece plus the chord bound for Sherman–Morrison. It shrinks with finer pieces (0.054 with A pieces, 0.022 with B pieces). The gap oracle → lambda_up (rims and Young terms, interval radii) is 0.0009–0.005.

### 5.5 Diagonal reduction: end-to-end check

Float oracle estimates at 0.94, P2 on the mesh, same pieces:
- unreduced z-class 001 on the half-prism (diag 0, |G| = 2, N = 508, 631 775 free dofs): **0.9519130735038588**;
- the two quarter classes 0010 / 0011 (diag 1, |G| = 4, N = 252 / 256, 315 887 / 315 888 free dofs, 1 128 ties): **0.9519130735042101** / 0.4722840820694141.

The maximum agrees to 3.5e-13 relative. This tests the characters, the projected representers, the merges, the weights mult × count, the ties and the factor |G| together. Piece counts: 2 020 436 on the half, 1 010 218 on the quarter (exactly half). Functional counts: 420 = 208 + 212 and 508 = 252 + 256.

### 5.6 Regression on the box

The group-generic `ClassData` was compared with the original on the certified box data B20 (all six classes). Functionals, weights `s2q`, copy coefficient matrices, `cop_active` and `usegam` are **identical** (N = 244, 246, 265, 265, 286, 289).

### 5.7 Quadrature exactness (box audit F3) and the ported fix

The L-prism certifier inherited the cube's hard-coded `dD = 2 mu + 3` and the rule s = 3 for the Young remainder. **The L7 data have p = 3 for all 40 balls and harmonic degree <= 3, so every term is exact.** With mu = 2: D = psi^2 P_j has degree 7.

| term | degree | GM rule s | exact to |
|---|---|---|---|
| DD with psi / without | 16 / 14 | 8 / 7 | 17 / 15 |
| X with / without | 10 / 8 | 5 / 4 | 11 / 9 |
| CC with / without | 4 / 2 | 2 / 1 | 5 / 3 |
| Young remainder v_c v_c^T | 6 | 3 | 7 |

The L-prism changes (ties, class projection, refined correctors) add no integrand: the corrector is P2 on each corrector tetrahedron in both modes, and the weights and representers are unchanged.
**None of the certified runs is affected.** Still, I ported the r3 fix into v5: PDEG from the data, dD = 2 mu + PDEG, SDELTA = PDEG, rules from PDEG, plus a guard in `setup_class2` requiring every functional degree <= PDEG and every term's rule exact.
For L7, v5 selects the identical rule set (1, 2, 3, 4, 5, 7, 8) recorded in the c94/c93 certificates. Re-verifying class 0010 at 0.94 with v5 gave lambda_up = 0.9571934981085075, against 0.9571934981085096 with v4. The difference (2e-15) is float summation order (16 vs 44 processes). The 37/40 certificate was produced by v5.
Box items F1/F2: the refusal threshold is the current 0.913334979008 (section 5.1). The domain label `lprism` is tied to the geometry in two ways. First, by the exact tiling of the hard-coded region of `lc_dom` (any other geometry fails the tiling check). Second, by a new v5 check that the data's declared region `domain_boxes` = L x [0,1/2] and the declared symmetries (z-mirror, x <-> y) are exactly those assumed.

## 6. What limits kappa0 (float study of the binding class 0010; oracle estimates are float, not bounds)

| kappa0 | corrector space | pieces | float estimate | certified lambda_up |
|---|---|---|---|---|
| 0.94 | P2 on mesh (358 k dofs) | A, 1.01 M | 0.951913 | 0.957193 |
| 0.94 | P2 on red-refined mesh (2.76 M dofs) | A, 1.29 M | 0.933100 | - |
| 0.93 | P2 refined | A (lmaxc 3) | refused: B_P not PD | - |
| 0.93 | P2 refined | A′, 1.29 M | 0.990440 | - |
| 0.93 | P2 refined | B, 5.68 M | 0.953216 | 0.954154 |
| 0.925 | P2 refined | B, 5.71 M | 0.981960 | **0.982951** |
| (design report, float, Q1 x2 grid, pointwise weight) | | | 0.93: 0.95565, 0.925: 0.98580, 0.922: 1.00507 | |

1. Corrector resolution: refining the P2 corrector mesh once lowers lambda by 0.019 at 0.94.
2. Piecewise weight (phi_min + chord bound) on coarse pieces: 0.037 at 0.93 (A′ → B), and a PD failure with lmaxc 3.
3. Young/rim remainder: about 0.005 with lr 2, about 0.0009 with lr 3.

With variant B the certifier's estimate at 0.925 (0.982) is already below the design's own float value (0.9858). **The limit below 0.925 is the design L7 itself**: its float criterion fails at 0.922 (1.005), and the exact-weight PD floor of these pieces is ~0.9143.
Going below 0.925 needs a new design (a finer multiplier mesh in the interior, as the design report noted) rather than certifier changes. Further refinement of pieces or correctors can gain at most the remaining ~0.01–0.02 in lambda. Nothing below 37/40 was attempted.

## 7. Compute record (all on ssh:waseda-hpc; private env `~/App/lbbLcert/env`)

Env: micromamba, conda-forge: Python 3.11, numpy 2.4.6, scipy 1.17.1, python-flint 0.9.0, scikit-sparse, threadpoolctl. Work dir: `~/App/lbbLcert/work`. Uploads: `~/.claude-science-scratch/lbbLcert`. All jobs were started detached (`setsid nohup`) and polled, with `free -g` read before each launch. The earlier work dir `~/App/lbbpoly` was not modified.

| run | what | procs | wall | max RSS (largest process) |
|---|---|---|---|---|
| r1 | build + oracle, 4 quarter classes, 0.94, cref 0 | 48 | 19:28 | 29.0 GB |
| r1 | build + oracle, unreduced z-class 001 (cross-check) | 40 | 16:50 | 60.3 GB |
| r2 | oracle 0010 at 0.94, cref 1 (v4; a v2 attempt was stopped for a quadratic sparse sum, a v3 attempt failed with a CHOLMOD int32 overflow, fixed by 64-bit indices) | 48 | 24:01 | 155.1 GB |
| r3 | verify 0010 at 0.94 (first rigorous bound) | 44 | 12:50 | 2.8 GB |
| **c94** | **certificate 94/100** (certify, r1 correctors) | 44 | **47:34** | 3.1 GB (6.2 GB self + children) |
| r4 | oracles at 0.93: A (refused, PD), A′, B | 24 + 24 | 1:36 / 25:37 / 36:37 | 1.4 / 146.6 / 149.3 GB |
| r5 | oracle 0010 at 0.925, B | 24 | 29:39 | 149.4 GB |
| **c93** | **certificate 93/100** (run: 3 oracles + 4 verifications; 0010 corrector from r4) | 64 | **4:29:44** | 214.2 GB (301.1 GB self + children) |
| c925 | first 0.925 run, stopped during the verification of class 0000 (projected ~13 h at 24 procs); its class-0000 corrector (written 03:16, before verification began) was kept | 24 | ~56 min (02:41–03:37) | ~150 GB |
| c925 | oracles 0001, 0011 at 0.925 | 24 | 59:33 | 162.8 GB |
| **c925** | **certificate 37/40** (certify with v5, all 4 correctors precomputed by r5 / c925 oracles) | 72 | **1:52:13** | 22.4 GB (39.9 GB self + children) |
| st | refusals (3 x 1 s), PD refusals (2 x 5:40) | 4 / 8 | | <= 2.2 GB |
| pdl | PD floor ladder (3 builds) | 8 | 5:21 / 6:46 / 6:43 | 6.8 GB |
| cor | corrupted correctors, 4 classes | 24 | 1:16:28 | 3.9 GB |
| mc | 7 Monte Carlo runs | 8 each | 2:00 – 9:00 | <= 11.1 GB |
| v5chk | v5 re-verification of 0010 at 0.94 | 16 | 24:52 | 2.8 GB |

Cores: my processes stayed within 96 (peak about 96: 64 + 24 + 8). Another user's/agent's box-audit job (32 procs) ran on the same host part of the time and is not counted. Memory: largest 301 GB (c93, self + children); `free -g` was always > 1.6 TB available. Disk: my work dir was 15–35 GB (correctors 2.8–3.4 GB each with cref 1), below the 60 GB limit.
ssh:hpc and ssh:a100 were not used.

## 8. Deviations (honest list)

1. **kappa0 values.** I certified 94/100, 93/100 and 37/40. The requested 0.935 was not run: 0.93 certified directly, and then 0.925, which goes beyond the requested list. Nothing below 37/40 was attempted. By the float study (oracle 0.982 at 0.925; design 1.005 at 0.922) and the exact-weight PD floor (~0.9143), values below ~0.923 are not expected to certify with the L7 data. This is an extrapolation, not tested.
2. **Two certificates use the pre-port code v4** (c94, c93); 37/40 uses v5 (the r3 fix ported). For the L7 data (p = 3) v4 and v5 select identical rules and integrands. A v5 re-verification of the binding class at 0.94 agrees to 2e-15, the summation order. Not every class of c94/c93 was re-run with v5.
3. **Correctors computed in separate runs.** Correctors are not part of the trust base (any admissible corrector is valid; its sha256 is recorded):
   - c93: the class-0010 corrector came from the oracle run r4 (variant B, same data, kappa0 and parameters).
   - c94: all four correctors came from r1.
   - c925: the class-0010 corrector came from r5; class 0000 from the first, stopped c925 run; classes 0001 and 0011 from a separate oracle run. All used the same data, kappa0 and parameters.
   The certifying runs used `certify` (or `run`, which skips the oracle when the file exists) and loaded these exact files.
4. **Different piece and corrector settings per kappa0.** 0.94: P2 on the mesh, coarse pieces. 0.93 and 0.925: P2 on the red-refined mesh, fine pieces. Each certificate is internally uniform.
5. **The diagonal reduction is used** (4 classes on the quarter). The unreduced z-class form was run only as a float oracle cross-check at 0.94 (binding class), not as a certificate.
6. **Corrupted-corrector test** at 0.94 (cref 0, cheaper) only, all four classes, full domain. It was not repeated at 0.93 / 0.925.
7. **Monte Carlo**: binding class 0010 only (at all three kappa0). MC error was estimated by seed replicates, not by a formal confidence interval. The 'half_sample_quotients' field in the MC JSON splits by contiguous chunks (spatial halves) and is **not** an error estimate; ignore it.
8. **PD floor** bracketed by builds at 0.9134 and 0.916 (variant-B pieces), not bisected further; the value ~0.9143 is the linear extrapolation of the min eigenvalue (exact shift by kappa0 at fixed pieces). The PD refusal tests at 0.89 / 0.8948 used coarser pieces (lmaxc 2) than the certificates. A first PD test with lmaxc 4 was stopped (161 M pieces).
9. **Stopped / failed runs** (no result used):
   - v2 cref oracle (quadratic sparse sum, stopped);
   - v3 cref oracle (CHOLMOD int32 overflow; fixed with 64-bit indices);
   - variant-A oracle at 0.93 (refused by the PD check, a correct refusal);
   - first c925 run (stopped for speed after its class-0000 oracle);
   - first PD test with lmaxc 4.
10. **Trust base**: as in the round-5 cube audit, plus the pen-and-paper points of section 2.1 (domain-independence of Theorems fv, rel and Lemmas mult, ball; the G-symmetry reduction with the diagonal mirror; the tie conditions on x = y; the class projection and merge identities). None of these is machine-checked. No independent Gram check against an alternative quadrature (box S5 analogue) was run for the L-prism.
11. **Compute**: everything on ssh:waseda-hpc; another agent's box-audit job shared the host part of the time. Local machine: editing and tests < 1 min, < 2 GB (regression on box data, data/class/space checks of the L-prism).
12. **Files left on the host**: correctors (2.8–3.4 GB each) and Gram matrices are in `~/App/lbbLcert/work/{c94,c93,c925}` (31 GB total, with the env). Their sha256 values are in the certificate sha256 files. No process of mine is running (checked with `ps -u` after the last run).

## 9. Files

- [lbb3d_cert_lprism_k925.json]({{artifact:428942c2-9de1-403a-b140-a10af8da7d53}}), [log]({{artifact:7d2c4261-2bce-471b-851d-70b52d48ecad}}), [sha256]({{artifact:b27e0def-f42a-4364-a083-2445dcef8d8a}}): **certificate kappa(L-prism) <= 37/40** (v5)
- [lbb3d_cert_lprism_k93.json]({{artifact:50c00c2d-09e8-4ca8-a29d-d2057d4f9132}}), [log]({{artifact:41b9cb76-a3a0-4575-84cd-6d72e67ff944}}), [sha256]({{artifact:f0dbefbb-b0f9-4b88-a1aa-bd97f6ad0f94}}): certificate kappa <= 93/100 (v4)
- [lbb3d_cert_lprism_k94.json]({{artifact:ad41dee5-4166-463c-8fcb-2f6213b49dd4}}), [log]({{artifact:3feff609-a6ab-4dde-b2a5-192825dfc9e2}}), [sha256]({{artifact:3560a661-d401-43fa-9296-1bf6477fc75b}}): certificate kappa <= 94/100 (v4)
- [lbb3d_certify_lprism.py]({{artifact:29d4f6aa-8af4-4157-9562-ed6fdf654738}}): the generalised driver `lc_cert2.py` (v5, sha256 2b8b9d85...)
- [lbb3d_certify_lprism_code.tgz]({{artifact:2fb3df7c-fe7f-4579-8203-7eaeba42b070}}): all modules (v5: `lc_core`, `lc_geom`, `lc_cert`, `lc_cert2`, `lc_dom`, `lc_mc`), the v4 modules used for c94/c93, the v4→v5 diff, and all run scripts
- [lbb3d_certify_lprism_changes.diff]({{artifact:9593b441-6c72-42fb-9a9e-67fc33536b00}}): unified diff against the box-generalised modules (plus the new files)
- [lbb3d_cert_lprism_selfchecks_logs.tgz]({{artifact:16cc80b6-cd01-484b-b9bc-93b4169d8419}}): refusal, PD-floor, corrupted-corrector, Monte Carlo, oracle and v5-check JSON/logs
- [lbb3d_cert_lprism_all.sha256]({{artifact:b955c686-366a-40b5-be79-d6316af7ffe6}}): sha256 of all files above and of the data
