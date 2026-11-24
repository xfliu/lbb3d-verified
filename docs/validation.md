# Validation runs of the verifiers

This page belongs to the paper *Verified two-sided bounds for the inf-sup constant of the divergence on rectangular polyhedra* (X. Liu). It collects the runs that
test the verifiers: refusals, corrupted correctors, independent quadrature, Monte Carlo estimates, regression and weaker certificates. **None of these runs is part
of a proof.** The proofs rest only on the exact checks and the interval-arithmetic bounds of the records listed in Section 10 of the paper (table of records,
`tab:certs`). Monte Carlo and oracle values are floating-point estimates. "Build-only mode" skips only the refusal threshold of the verifier and can never certify.

## 1. The cube

* *Refusals.* The verifier refuses $\kappa_0=0.768$ for $n=16$ and $\kappa_0=0.7676$ for $n=32$, just below the exact floors
  $\kappa_{\rm PD}^{\rm ex}=0.768012$ and $0.767645$ of these designs, and in particular the enclosed lower bound $0.767204561906$ of the cube upper-bound theorem. The
  exact floors lie slightly above the floating-point values $\kappa_{\rm PD}=0.76795$ ($n=16$, $25$ balls) and $0.76764$ ($n=32$) of the floating-point scan
  (paper, Table `tab:lower`), which are evaluated with $C_{\rm low}$, in agreement with Lemma (floors)(a). (This item is also stated in Appendix B of the paper.)
* *Corrupted correctors.* With corrupted correctors the verifier certifies nothing ($\lambda_{\rm up}$ between $10^6$ and $1.6\cdot10^8$). This was tested for all four
  classes at $n=16$, $\kappa_0=0.769$ and $0.7685$, and at $n=32$, $\kappa_0=0.7685$.
* *Independent rule.* The Gram kernels were compared with an independent rule (relative difference $4\cdot10^{-13}$).
* *Monte Carlo.* Monte Carlo estimates of the true $\lambda_{\max}(G)$ in class $110$ lie below the certified bounds: $0.7361$ against $0.7990$ for $n=16$,
  $\kappa_0=\frac{39}{50}$ ($3\cdot10^7$ points), and $0.8051$ against $0.9185$ for $n=32$, $\kappa_0=0.768$.
* *Cost.* A certification at $n=32$ takes about five hours per class with nine processes on a shared server, with at most $48$ GB in the largest process. The exact
  check of all $1\,660\,032$ cones of the exact vertex theorem takes $104$ s with $20$ processes.

## 2. The box

(a) *Exact data checks.* Twelve mutations of the data (a wrong octant corner, a ball radius increased by $\frac1{4096}$, a centre outside the octant, nonzero
multiplier values on an outer face or a mirror plane, one tetrahedron removed) are all refused.

(b) *Refusals.* The verifier refuses $\kappa_0=0.856921056806$, the lower bound of the box upper-bound proposition. With its refusal threshold disabled,
$B_P$ is not positive definite at $\kappa_0=0.849$, $0.8495$, $0.856921056806$, $0.858$, $0.860$, $0.863$, $0.866$ (smallest eigenvalues from $-1.83\cdot10^{-2}$ to
$-1.28\cdot10^{-3}$) and positive definite at $0.8695$, $0.8698$, $0.8699$, $0.86995$, $0.87$; this gives the bracket of $\kappa_{\rm PD}^{\rm ex}$ in the design table
([designs](designs.md#5-full-design-table)).

(c) *Corrupted correctors.* With a relative perturbation of size $10^{-2}$ of all free corrector values at $\kappa_0=\frac{87}{100}$, class $011$ gives
$\lambda_{\rm up}=3.9\cdot10^9$; the Gram matrices of all six classes restricted to every tenth tetrahedron, which are lower bounds in the Loewner order for the full
ones, give $6.2\cdot10^6$ to $4.0\cdot10^8$. Nothing is certified.

(d) *Monte Carlo.* An independent implementation, written from the data file alone, estimates the true Gram matrices with the pointwise weight. In class $011$,
with $1.0\cdot10^8$ points, $\lambda_{\max}\approx0.936334\pm1.1\cdot10^{-5}$, below the certified $0.968926254$; in every class the certified bound matrix minus the
estimate is positive definite.

(e) *Quadrature.* On $194$ sampled pieces of class $011$ the Gram kernel agrees with positive Gauss–Jacobi rules exact to degrees $19$–$27$ to within
$2.3\cdot10^{-4}$ of its enclosure radius.

(f) *Upper bound.* The stored trace of the degree-$64$ trial pair was re-extended and the quotient recomputed, with the same result $0.856921056806$.

## 3. The L-shaped prism

(a) *Refusals.* The verifier refuses $\kappa_0=0.913334979008$ (the lower bound of the L-prism upper-bound proposition), $0.9133$ and $0.89$. In a build-only mode,
which skips only this threshold and can never certify, $B_P$ is not positive definite at $0.89$ and $0.8948$ (smallest eigenvalues $-8.8\cdot10^{-2}$ and $-8.3\cdot10^{-2}$,
with coarser pieces). With the piece parameters of the $\frac{37}{40}$ certificate, $B_P$ is not positive definite at $0.9134$ (smallest eigenvalue $-9.0\cdot10^{-4}$) and
positive definite at $0.916$, $0.92$, $0.925$, $0.93$; since the smallest eigenvalue moves with $\kappa_0$ at fixed pieces, $\kappa_{\rm PD}^{\rm ex}\approx0.9143$.

(b) *Corrupted correctors.* At $\kappa_0=\frac{47}{50}$, with a relative perturbation of $10^{-2}$ that respects the corrector conditions, the four classes give
$\lambda_{\rm up}=3.5\cdot10^6$, $3.6\cdot10^6$, $1.5\cdot10^7$, $5.7\cdot10^7$; nothing is certified.

(c) *Monte Carlo.* Estimates of the true $\lambda_{\max}$ in class $0010$ with the pointwise weight and the certificate's correctors ($1.6\cdot10^7$ points, two seeds):
$0.958234$, $0.958248$ at $\frac{37}{40}$ (certified $0.982951223$); $0.930730$, $0.930777$ at $\frac{93}{100}$ (certified $0.954153640$).

(d) *Diagonal reduction.* At $\frac{47}{50}$ the floating-point criterion for all pairs with $h$ even in $x_3$ on the half-prism, without the reduction by $\Pi_{12}$ ($252+256=508$
functionals), gives $0.9519130735039$; the larger of the two quarter classes $0010$, $0011$ gives $0.9519130735042$ (relative difference $3.5\cdot10^{-13}$). This tests the
characters, the projected representers, the merges, the weights and the factor $|\mathcal G_{\rm L}|$ together. The group-generic class projection also reproduces the
functionals and weights of the box data exactly.

(e) *Upper bound.* An independent floating-point evaluation of the pair of the L-prism upper-bound proposition by graded tensor Gauss quadrature, without
the face-integral lemma (Lemma `lem:face`(b)), gives $0.9133349791137$, against the certified midpoint $0.9133349790088$.

(f) *Weaker certificates.* The certificates at $\kappa_0=\frac{47}{50}$ and $\frac{93}{100}$ below use the same data `d5e75392f88f925f` and the verifier
`57ca516513ab97aa`, an earlier version that selects the same integration rules for these data (Taylor degree $3$). They are not used in any theorem; they give the
weaker bounds $\beta\ge0.173205$ and $\beta\ge0.187082$ and show how the bound depends on the corrector space and on the pieces. The row $\frac{37}{40}$ is the
certificate of the L-prism theorem (verifier `2b8b9d854d5df998`). Classes $0000$, $0001$, $0010$, $0011$ have $208$, $212$, $252$, $256$ functionals; in $00s_3e$, $h$ is
even in $x_3$ iff $s_3=1$ and even under $x_1\leftrightarrow x_2$ iff $e=1$. Bounds $\lambda_{\rm up}\ge\lambda_{\max}(G^\chi)$ rounded up to nine decimals; lower
bound for $\beta$ rounded down.

| $\kappa_0$ | correctors (dofs) | pieces | $\lambda_{\rm up}$ ($0000$) | ($0001$) | ($0010$) | ($0011$) | $\beta\ge$ |
|---|---|---:|---|---|---|---|---|
| $\frac{47}{50}$ | P2, mesh ($357\,701$) | $1\,010\,218$ | $0.077468141$ | $0.077244166$ | $0.957193499$ | $0.475133688$ | $0.173205$ |
| $\frac{93}{100}$ | P2, refined ($2\,756\,741$) | $5\,679\,176$ | $0.075986952$ | $0.075792885$ | $0.954153640$ | $0.476340178$ | $0.187082$ |
| $\frac{37}{40}$ | P2, refined ($2\,756\,741$) | $5\,710\,774$ | $0.076857855$ | $0.076664915$ | $0.982951223$ | $0.485093615$ | $0.193649$ |

## 4. The Fichera domain

(a) *Refusals.* The verifier refuses $\kappa_0=0.802453899040$, the lower bound of the Fichera upper-bound proposition, and $\kappa_0=\frac45$ at its
threshold. With coarser pieces ($\ell_{\max}=2$) $B_P$ is not positive definite at $\frac{41}{50}$ (smallest eigenvalue $-6.875\cdot10^{-2}$) and at
$\frac{819}{1000}$, just below the cell-wise limit of the design ($-6.975\cdot10^{-2}$); with the certificate piece parameters it is positive definite at $\frac{83}{100}$
(smallest eigenvalue $5.05\cdot10^{-4}$). In the build-only mode, which skips only the threshold and can never certify, $B_P$ is not positive definite at $\frac45$
($-8.875\cdot10^{-2}$). In the coarse-piece run at $\frac{41}{50}$ there were $6.33\cdot10^6$ pieces. These refusals were run once on the
data G2 with the verifier of the certificate; they apply to the certificate at $\kappa_0^{\rm F}=\frac{169}{200}$ and to the one at $\frac{17}{20}$ in (f), and were not
repeated at $\kappa_0^{\rm F}$.

(b) *Corrupted correctors.* With the correctors of the coarse-piece configuration at $\frac{17}{20}$ on the same data perturbed by $10^{-2}$ of their maximum (zero on
the fixed values and consistent with the wall conditions, so that the representers stay admissible), the verifier at $\kappa_0=\frac{17}{20}$ gives
$\lambda_{\rm up}=2.730\cdot10^7$ in class ${\rm S}1$ and $\lambda_{\rm up}=1.034\cdot10^7$ in class ${\rm Q}0$; nothing is certified (a run with a perturbation can never
certify). The test uses the same data, verifier and corrector space as the certificate of the Fichera theorem (Theorem `oth:thm:fich`), with coarser pieces and at $\kappa_0=\frac{17}{20}$. This property of the verifier was not tested again at $\kappa_0^{\rm F}$.

(c) *Monte Carlo.* Estimates of the true $\lambda_{\max}$ in the binding class ${\rm Q}0$ at $\kappa_0^{\rm F}$, with the pointwise weight
$\kappa_0I-W_\tau+(\Phi-\rho_{\rm up})e_0e_0^{\mathsf T}$ and the certificate's correctors ($7\,155\,456$ points, $32$ per tetrahedron of $\Omega_{\mathcal H_{\rm F}}$,
two seeds): $0.931371$ and $0.931259$, below the oracle value $0.963386$ and the certified $0.967969333$; no sample point has a non-positive weight. These are
floating-point estimates; the spread of the two seeds is the only error indication. In class ${\rm Q}0$ the oracle value exceeds the Monte Carlo estimate by about
$0.032$ (piecewise weight) and $\lambda_{\rm up}$ exceeds the oracle value by about $0.005$ (rim and Young terms and interval radii).

(d) *Symmetry reduction.* The identities (oth:eq:s3id) of the $E$-sector lemma, the relations of the idempotents $e_\rho$ used in the proof of the isotypic
decomposition lemma, $p_-e_{\rm triv}=0$ and $p_+e_{\rm sgn}=0$ hold in exact rational arithmetic. In floating point (oracle, the earlier and coarser design V4 of (f),
coarse pieces, $\kappa_0=\frac9{10}$) the classes give $0.1454$ (${\rm S}0$), $0.4821$ (${\rm S}1$) and $0.8316$ (${\rm Q}0$), so the binding part of
${\rm Q}0=X_{\rm triv}\oplus X_E^+$ is the $E$-sector. Not done: a computation without symmetry reduction, and a floating-point comparison of ${\rm Q}1$ with ${\rm Q}0$,
which would test the $E$-sector lemma numerically.

(e) *Regression.* On data of the cube ($n=16$, one class at $\kappa_0=\frac{769}{1000}$) and of the L-shaped prism (class $0010$ at $\frac{47}{50}$ with its
archived corrector), the verifier of the Fichera theorem and the verifier of the L-prism theorem give identical build records; on the cube the computed
correctors are bit-identical, and on the L-prism the Gram matrices are bit-identical and both give $\lambda_{\rm up}=0.9571934981085075$ (first row of the table in
Section 3(f)). Exact-weight builds of another design repeated on a second machine give identical smallest eigenvalues.

(f) *Weaker certificates.* Three further runs of the same verifier `3be970e4498ee201` certify smaller values of $\beta$; none is used in any
theorem. On the data G2 (`fa851496b59c104c`), $\kappa_0=\frac{17}{20}$ is certified with $\lambda_{\rm up}=0.942551104$ (${\rm Q}0$) and $0.431461533$
(${\rm S}1$), hence $\beta(\Omega_{\rm F})\ge0.273861$; for this run the corruption test of (b) and a Monte Carlo estimate in ${\rm Q}0$ ($0.907930$ and $0.907823$ for two
seeds, below its $\lambda_{\rm up}$) were carried out at its own $\kappa_0$, and the refusals of (a) on the same data. The earlier and coarser design V4
(`0a7ce2e49b427435`; first layer $\frac1{64}$, steps of at most $\frac18$, $115\,248$ tetrahedra, $68$ balls in $18$ orbits) gives $\kappa_0=\frac{87}{100}$ with
$\lambda_{\rm up}=0.922347095$ (${\rm Q}0$) and $0.529670790$ (${\rm S}1$), hence $\beta(\Omega_{\rm F})\ge0.254950$, and, with coarser pieces ($2\,097\,396$ in
$\Omega_{\mathcal H_{\rm F}}$, $699\,132$ in $\Omega_{\mathcal G_{\rm F}}$), $\kappa_0=\frac9{10}$ with $\lambda_{\rm up}=0.846601168$ (${\rm Q}0$) and $0.492901956$
(${\rm S}1$), hence $\beta(\Omega_{\rm F})\ge0.223606$. On V4 the corrupted correctors of the $\frac9{10}$ configuration give $\lambda_{\rm up}=2.15\cdot10^5$ (${\rm Q}0$)
and $5.711\cdot10^5$ (${\rm S}1$); nothing is certified.
