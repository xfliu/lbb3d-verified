# Face integrals of vertex-singular pairs

This page belongs to the paper *Verified two-sided bounds for the inf-sup constant of the divergence on rectangular polyhedra* (X. Liu). It gives the full description of the enclosure of the face integrals (Section 10.4 of the paper) and the full text of Remark 10.7; the paper keeps a summary, the statement of Lemma 10.6 and its proof (Appendix A.3).

> Numbering of theorems, tables and equations is that of the journal version of the paper (build of the Track C revision); if numbering changes in a later revision, regenerate this page from the paper's `.aux` file.

## Procedure

For the trial pairs of Definition 5.7 on $Q$, all integrands are homogeneous of degree $2\nu$ or $\nu$, larger than $-3$. By (5.15), every integral reduces to integrals over the three far faces $\Sigma_i$, on which the integrands are real-analytic up to the boundary. These face integrals are enclosed as follows.

1. *Frames.* Each frame is obtained from a quaternion $\omega\in\mathbb Q^4\setminus\{0\}$ with dyadic entries of denominator $2^{30}$, rounded from the floating-point frame. The matrix $R(\omega)/|\omega|^2$, with $R(\omega)$ the quadratic rotation matrix of $\omega$, is exactly orthogonal with rational entries and determinant one, and its columns are taken as $(\mathbf p,\mathbf q,\mathbf n)$. The identities $|\mathbf p|=|\mathbf q|=1$, $\mathbf p\cdot\mathbf q=0$, $\mathbf n=\mathbf p\times\mathbf q$ and those of Lemma 5.6(a) are checked in rational arithmetic.
2. *Panels and nodes.* The faces are bisected into dyadic squares (panels). On each panel the integrand is approximated by the tensor Gauss–Legendre rule with $N_\mathrm{GL}$ nodes per direction. Nodes and weights are Arb enclosures (`arb.legendre_p_root`), computed with python-flint 0.9.0 [Johansson 2017; FLINT].
3. *Quadrature error.* On a panel $[s_0,s_1]\times[t_0,t_1]$ the integrand $\zeta_j(x(z)) \overline{\zeta_k(x(\bar z))}$ (resp. $\zeta_j(x(z))\zeta_k(x(z))$) is holomorphic in each variable separately. On the Bernstein ellipse of the panel side in one variable, with dyadic parameter $\varrho>1$ and the other variable real, $\Re(\mathbf a_j\cdot x)\ge b_j>0$ with an explicit lower bound $b_j$, computed in Arb and required to be positive; hence $|\zeta_j|\le b_j^{-3/2}$ for $\nu=-\frac32$. The ellipse is symmetric under conjugation, so the same bound holds for the conjugated factor. Lemma 10.6 then bounds the error. Panels are bisected until this bound is below the panel tolerance ($10^{-22}$), and the bound is added to the radius of the enclosure.
4. *Coefficients.* The coefficients are proposed by a floating-point Rayleigh–Ritz computation. They are rounded to Gaussian rationals (Table 2) or, after refinement by inverse iteration, to dyadic rationals (Table 2), and are then exact data.

## Lemma 10.6 (Gauss–Legendre quadrature for analytic integrands)

(a) Let $f$ be holomorphic and bounded by $M$ in the open region bounded by the Bernstein ellipse $\mathcal E_\varrho$ with foci $\pm1$, $\varrho>1$, and let $\mathcal Q_{N_\mathrm{GL}}$ be the $N_\mathrm{GL}$-point Gauss–Legendre rule on $[-1,1]$. Then 

$$\Big|\int_{-1}^1f-\mathcal Q_{N_\mathrm{GL}}(f)\Big|\le\frac{8M\varrho^{1-2N_\mathrm{GL}}}{\varrho-1}.$$

 (b) On a rectangle $[s_0,s_1]\times[t_0,t_1]$, let $f$ be continuous and, in each variable separately (the other one fixed and real in its interval), satisfy the hypothesis of (a), transplanted to the side in question, with bounds $M_s$ and $M_t$. Then the tensor rule has error at most 

$$(t_1-t_0) \frac{s_1-s_0}2 \frac{8M_s\varrho^{1-2N_\mathrm{GL}}}{\varrho-1}+(s_1-s_0) \frac{t_1-t_0}2 \frac{8M_t\varrho^{1-2N_\mathrm{GL}}}{\varrho-1}.$$

The proof (Appendix A.3) combines the bound $|c_m|\le2M\varrho^{-m}$ on the Chebyshev coefficients [Trefethen 2019, Thm. 8.1], the exactness of $\mathcal Q_{N_\mathrm{GL}}$ up to degree $2N_\mathrm{GL}-1$ and its positive weights; compare [Trefethen 2019, Thm. 19.3], which gives an estimate of the same type with a different constant.

## Printed versus internal enclosures (Remark 10.7, full text)

The radii displayed for $A_h(-\frac32)$ and $A_g(-\frac32)$ in Lemma 7.6 are those of their $25$-digit decimal printout, which rounds the midpoint and adds the rounding error to the radius. $\mathcal R_0(c)$ is evaluated from the internal $160$-bit balls, not from the printed ones. Since the enclosure of $\mathcal R_0$ contains $(A_h'-A_g')/(A_h'+A_g')$ for all $A_h',A_g'$ in the internal balls, and $|\partial\mathcal R_0/\partial A_h|=2A_g/(A_h+A_g)^2\ge1.9\cdot10^{-3}$, $|\partial\mathcal R_0/\partial A_g|\ge1.4\cdot10^{-2}$, the internal radii are at most $3.2\cdot10^{-27}$ and $4.2\cdot10^{-28}$. Propagating the printed balls instead gives a radius of about $1.5\cdot10^{-25}$ for $\mathcal R_0$, which does not change the twelve-digit bound $L_*$. The same remark applies to the printed values of $\int h^2$, $\int|g|^2$ in the records of Section 5.

References in brackets are those of the paper's bibliography.
