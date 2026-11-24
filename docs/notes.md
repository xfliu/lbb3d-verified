# Notes: remarks, comparisons and run details moved from Sections 1–8

> Companion page of the paper *Verified two-sided bounds for the inf-sup constant of the divergence on rectangular polyhedra* (X. Liu).
> Numbers such as "Lemma 2.5" or "(4.4)" refer to Sections 1–8 and Appendix A of the paper; objects of Sections 9–10 and Appendix B are named by their LaTeX label (e.g. `oth:eq:domains`).
> The material was moved here from the paper to shorten it; it is not used in any proof unless stated otherwise.


## 1. Checks of the multiplier identity (formerly Remark `A:rem:checks`, Section 3)

The identity of Lemma 3.1 was also checked symbolically for general smooth $h,g$, and the planar analogue of the argument of Lemma 3.2 is formalised in Lean; see Section `sec:verif`.

## 2. Fan multipliers near an edge (formerly Remark `A:rem:fan`, Section 3; numerical observation, not used in the proofs)

For the optimal planar fan multipliers with $n$ equal sectors [companion], $|w|=|\sin\omega|/(n\sin(\omega/n))$ on every sector, and we checked for $\omega\in\lbrace \pi/2,3\pi/2\rbrace$, $n\in\lbrace 4,8,16\rbrace$ that the $(g_1,g_2)$-block is smaller, so that $\lambda_{\max}(W)$ equals the planar fan constant; a semidefinite program over all piecewise linear fields on the same fan, including a third component, gives the same optimum. This is numerical evidence, for the tested fans, that near an edge general piecewise linear multipliers do no better than the planar fan constant, whose limit $|\sin\omega|/\omega$ corresponds to the lower end of the edge interval of [CCDL, Thm. 4.1]; we do not prove a reduction theorem for general three-dimensional multipliers. At a vertex no such closed form is available; Section 8 of the paper reports the values for conical multipliers.

## 3. Comparison with the planar certificate (formerly Remark `A:rem:planar`, Section 4)

Compared with the planar certificate of [companion], the test has no cross terms between Taylor parts and remainders, no auxiliary parameter (the Young-inequality parameter $\eta$ of the planar test), and requires only the coefficients of $h$, $(p+1)^2$ per ball instead of $2(p+1)(p+2)$ for the full pair.

## 4. Remainder factor of the designs (formerly part of Remark `A:rem:theta`)

For the designs of Section 6, $\theta_k\approx0.7$ and $p_k=3$, so the remainder factor is $2\theta^{11}/13\approx3.0\cdot10^{-3}$.

## 5. The bound $\kappa((-1,1)^3)\ge2/\pi$ (Section 2.4)

The bound $\kappa((-1,1)^3)\ge2/\pi$ also follows from the edge contribution [CCDL, Thm. 4.1] and $\beta^2=\min\sigma(\mathcal S)$ [CCDL, (1.5)].

## 6. Comparison with the edges and with planar cross-sections (formerly Remark `B-rem:edge`, Section 5)

By Theorem 7.2 [CCDL, Thm. 4.1], every edge of the cube contributes the interval $[\frac12-\frac1\pi,\frac12+\frac1\pi]$ to $\sigma_{\rm ess}(\mathcal S)$. Since $\beta^2=\min\sigma(\mathcal S)$ (Lemma 2.5), Theorem 5.8 shows that the bottom of the spectrum lies strictly below this interval. It is therefore either an isolated eigenvalue of finite multiplicity or a point of $\sigma_{\rm ess}(\mathcal S)$ below the edge interval. Section 7 shows that the vertices produce such points of $\sigma_{\rm ess}$. The value $\beta\le0.358420$ obtained from polynomials alone, and the bounds for the other domains in Table 1, are below the upper bounds for $\beta$ inherited from the planar cross-sections through the extrusion of Section 2 (Corollary 2.8) and the planar upper bounds of [companion]: $0.426252$ for the cube and the Fichera domain, $0.387263$ for the box, and $0.304078$ for the L-shaped prism [companion].

## 7. Floating-point limits of positive definiteness of the cube designs (Section 6)

The floating-point values are $0.7705$, $0.76795$, $0.76764$ for $n=8,16,32$ (Table `tab:lower` in Appendix `app:design`). For comparison, the floating-point vertex value of Table `tab:vertex` is $0.767207$ ($n=384$) and the edge value is $2/\pi$.

## 8. Further certified values for the cube (Section 6)

Table 3 of the paper lists the certificates used in the text ($n=16$, $\kappa_0=7681/10000$, and $n=32$, $\kappa_0=96/125$, which gives Theorem 6.1). Table C lists the other certified values of the same runs (same records, see `docs/records.md`); the columns are as in Table 3 of the paper: number $n$ of sectors, certified $\kappa_0$, number of balls, number of pieces, certified bounds $\lambda_{\rm up}\ge\lambda_{\max}(G)$ per class, and the resulting lower bound for $\beta$ (rounded down).

**Table C.**

| $n$ | $\kappa_0$ | balls | pieces | $\lambda_{\rm up}$: $000$ | $100$ | $110$ | $111$ | $\beta\ge$ |
|---|---|---|---|---|---|---|---|---|
| 16 | $39/50$ | 12 | $1\ 635\ 660$ | $0.4787$ | $0.6168$ | $0.7990$ | $0.5859$ | $0.331662$ |
| 16 | $77/100$ | 12 | $3\ 204\ 276$ | $0.5322$ | $0.6704$ | $0.8523$ | $0.6343$ | $0.339116$ |
| 16 | $769/1000$ | 12 | $3\ 373\ 788$ | $0.5418$ | $0.6796$ | $0.8611$ | $0.6415$ | $0.339852$ |
| 16 | $1537/2000$ | 12 | $3\ 464\ 214$ | $0.5491$ | $0.6862$ | $0.8672$ | $0.6456$ | $0.340220$ |
| 32 | $1537/2000$ | 22 | $4\ 371\ 174$ | $0.6729$ | $0.7620$ | $0.9033$ | $0.6356$ | $0.340220$ |

The correctors are recomputed for each $\kappa_0$, except for $\kappa_0=0.7681$, which uses those of $0.7685$. With the correctors of $\kappa_0=0.78$ the value $0.7681$ is not certified ($\lambda_{\rm up}=3.34$).

**Numbers of functionals.** With $16$ sectors and $12$ balls (Taylor degree $p=3$) the classes $000$, $100$, $110$, $111$ have $117$, $125$, $135$, $143$ functionals. With $32$ sectors and $22$ balls they have $277$, $285$, $295$, $303$, and a design with $16$ sectors and $25$ balls has at most $351$ functionals per class.

## 9. Corners in the literature (Section 7)

For axisymmetric cones the corresponding regions were computed numerically [CCDL, Sect. 4.2]. For cuboids it was left open whether the bottom of the essential spectrum comes from the edges or from the corners [CCDL, Sect. 5.2], where a corner contribution is conjectured from the computations.

## 10. Reading guide for the lower bound (formerly in Section 1)

A reader interested only in the logic of the lower bound can read Theorem 2.6; Lemmas 3.1, 3.2, 4.1, 4.2 and 4.4; Definition 4.6; Theorem 4.7; Lemma 4.9; Corollary 4.11; Proposition 4.13 with Corollary 4.15 for the cube; Definition `B-def:BP` and Lemmas `lem:verif`, `B-lem:gramerr`, `B-lem:Cprime` and `B-lem:cut`; for non-convex domains also Lemma `oth:lem:lip`; for the Fichera domain also Lemmas `oth:lem:genclass`, `oth:lem:isotypic`, `oth:lem:Esector` and Proposition `oth:prop:fichclasses`.

## 11. The trace of $W(A)$ (formerly Remark `A:rem:trace`, Section 3)

(a) $\operatorname{tr} W(A)=(1-\frac12\operatorname{tr} A)+3(-1+\frac12\operatorname{tr} A)-\operatorname{tr} A=-2$ for every $A$: a multiplier redistributes the eigenvalues of $W$ but cannot change their sum.

(b) With $m=0$, $W=\operatorname{diag}(1,-1,-1,-1)$ and Lemma 3.2 is trivial; the content of the lemma is that $W$ may be changed near $\partial\Omega$, where pairs are not controlled.

## 12. Role of $\Phi$ and $m$ (formerly Remark `A:rem:role`, Section 4)

The term $\Phi h^2$ is added and subtracted on purpose: on the right of (4.2) it makes $C$ positive definite in the interior, and on the left it is a weighted norm of $h$ on balls, which is controlled by finitely many Taylor coefficients (Lemma 4.2). The multiplier is needed only near $\partial\Omega$, to make $C$ positive definite where $\Phi$ vanishes; in the interior one may take $Dm=0$, so that $W(m)=\operatorname{diag}(1,-1,-1,-1)$, $C=\operatorname{diag}(\kappa_0-1+\Phi,\kappa_0+1,\kappa_0+1,\kappa_0+1)$, and $C$ is positive definite as soon as $\Phi>1-\kappa_0$.

## 13. Remarks on Theorem 7.5 (formerly Remark `B-rem:ess`, Section 7)

(a) The mean correction enters only through $|\Omega|\bar h_\nu^2\le|\Omega|K_2^2$, which is negligible against $N_\nu^2\sim A_h/(2\epsilon)$.

(b) The same proof applies to any polyhedral vertex whose tangent cone is a convex cone $\Gamma'$ contained in the half-spaces $\lbrace \mathbf p_j\cdot x>0\rbrace$, with $\Sigma_i$ replaced by a cross-section of $\Gamma'$. We use only the rectangular case.

(c) The exponent $-\frac32$ of $h$ corresponds to velocities of degree $-\frac12$, the critical abscissa $1-\frac d2$ of [CCDL, Thm. 2.2]. Pairs carry no boundary condition, so the construction does not involve the Dirichlet Mellin symbol.

A further observation on the same quotients is in `docs/upper_bounds.md`, Section 4.

## 14. The remaining gap for the cube (formerly Remark `B-rem:gap`, Section 6)

The gap in $\kappa$ is $0.768-0.767204562046=8.0\cdot10^{-4}$. Of this, $4.4\cdot10^{-4}$ is the distance from $L_*$ to the limit of positive definiteness $0.76764$ of the $32$-sector design (Table `tab:lower`). This part is fixed by the multiplier near the vertices, where $\Phi=0$, so no choice of balls and correctors removes it; by Corollary 8.6, no multiplier can lower $\kappa_{\rm PD}$ below $L_*$. Closing it requires finer multipliers at the vertices (Section 8).

## 15. The multiplier identity and Payne's bound (formerly after Lemma 3.2)

For star-shaped domains and one particular radial multiplier, an identity of this type underlies Payne's bound for the three-dimensional Friedrichs–Velte constant [Payne2007] (see [Zsuppan2020, Sect. 3.2]); the form above, for arbitrary Lipschitz multipliers vanishing on $\partial\Omega$ and without regularity of $\Omega$ or traces of $F$, is the one used by the certificate.

## 16. Stress-tensor analogy (Section 3)

$T$ plays the role of a stress tensor for pairs, as the Maxwell stress tensor does for electromagnetic fields; Lemma 3.2 tests the conservation law $\operatorname{div} T=0$ with a vector field $m$.

## 17. Functionals per ball (formerly Remark `A:rem:theta`, Section 4)

In Lemma 4.2(c) each ball contributes $(p_k+1)^2$ functionals, and there is no cross term between the Taylor part and the remainder. The proof also works for $\theta_k=1$.

## 18. Examples of symmetry classes of the cube (Section 4)

For instance $h$ is odd in all variables in class $000$ (example $x_1x_2x_3$) and even in all variables in class $111$; only class $111$ contains functions $h$ with nonzero mean, so the term $\gamma_\iota e_0$ in (4.7) is needed only there, and a ball centred on a symmetry plane contributes only the harmonic polynomials of the parity of the class.

## 19. Isotropy (Section 5)

The isotropy $\mathbf a\cdot\mathbf a=0$ is what makes $(\mathbf a\cdot x)^\nu$ harmonic, as $z^\nu$ is in the plane.

## 20. No cut-off (formerly Remark `B-rem:nocut`, Section 7)

The components of a pair $F\in\mathcal M$ are real-analytic in $\Omega$ (Lemma 2.1), so a nonzero pair cannot vanish on a nonempty open subset of the connected set $\Omega$, and localisation at a vertex cannot be achieved by cutting off a pair. We localise instead through the homogeneity degree: the pairs of degree $-\frac32+\epsilon$ concentrate at the vertex as $\epsilon\to0+$.

## References

- **[companion]** X. Liu, *Verified two-sided bounds for the inf-sup constant of the divergence on planar polygons*, manuscript, 2026.
- **[CCDL]** M. Costabel, M. Crouzeix, M. Dauge, and Y. Lafranche, *The inf-sup constant for the divergence on corner domains*, Numer. Methods Partial Differential Equations **31** (2015), 439–458. doi:10.1002/num.21916
- **[Payne2007]** L. E. Payne, *A bound for the optimal constant in an inequality of Ladyzhenskaya and Solonnikov*, IMA J. Appl. Math. **72** (2007), no. 5, 563–569. doi:10.1093/imamat/hxm028
- **[Zsuppan2020]** S. Zsuppán, *Connections between optimal constants in some norm inequalities for differential forms*, Z. Anal. Anwend. **39** (2020), no. 2, 171–184. doi:10.4171/ZAA/1656
