# The vertex of the cube: convergence plot and numerical observations

> Companion page of the paper *Verified two-sided bounds for the inf-sup constant of the divergence on rectangular polyhedra* (X. Liu).
> Numbers such as "Lemma 2.5" or "(4.4)" refer to Sections 1–8 and Appendix A of the paper; objects of Sections 9–10 and Appendix B are named by their LaTeX label (e.g. `oth:eq:domains`).
> The material was moved here from the paper to shorten it; it is not used in any proof unless stated otherwise.


## 1. Convergence of the multiplier bound (formerly Figure 1)

![Octant vertex: distance of the multiplier bound to the enclosed angular quotient]({{artifact:art_a1b4a0e1-c6e3-4e19-adae-1a8f193772b9}})

*Octant vertex: distance of the multiplier bound $U$ to the enclosed angular quotient $L_*=0.767204562046$ against the number $n$ of fan sectors per edge. Grey: floating point, meshes with alternating diagonals (Table `tab:vertex`); red: exactly verified (Theorem 8.3, record `0ec4937bd6ba0acd`).*

The gap $U_{\rm cert}-L_*$ between the exactly verified multipliers and the enclosed angular quotient $L_*$ is $4.95\cdot10^{-5}$, $1.35\cdot10^{-5}$ and $2.08\cdot10^{-6}$ for $n=64,128,384$; it decreases at about second order in $n$.

## 2. Numerical observations, not used in any proof (formerly Remark `B-rem:vnum`)

(a) Two independent discretisations of the angular problem, finite elements and a Trefftz basis, both without error analysis, give $L\approx0.7672045620$. The analogous angular quotient for pairs of complex degree $-\frac32+i\tau$ appears maximal at $\tau=0$ and decreases to about $0.63$ for $\tau\ge2$.

(b) Extrapolation of Table `tab:vertex` gives $\lim U-L$ between $2\cdot10^{-7}$ and $10^{-6}$.

(c) The dual variables of the semidefinite programs are, to high accuracy, rank one and aligned with $FF^{\mathsf T}$ for the extremal angular pair. Their limit differs from it by about $8\cdot10^{-4}$ in a stable way; a heuristic first-order argument, not given here, relates the difference to the helicity density of the extremal pair.

We therefore do not claim that $U_*$ and $L$ coincide. Proposition 8.5 shows rigorously that both lie in $[L_*,U_{\rm cert}]$, an interval of width $2.1\cdot10^{-6}$.

## 3. Real frames in the definition of $L$

Rational orthonormal frames are dense among all orthonormal frames (for instance through rational quaternions, Section `B-sec:faceint`), and $A_h(-\frac32)$, $A_g(-\frac32)$ depend continuously on the frames as long as all components of the $\mathbf p_j$ stay positive; so the supremum (8.2) does not change if real frames are admitted. This is not used in the paper.

## 4. Optimised conical multipliers (formerly in Section 8 and Table 4 of the paper; floating point, not used in any proof)

*Multiplier computations.* For a continuous field $m$ on $\Gamma$ that is homogeneous of degree one, piecewise linear on a conical mesh and zero on $\partial\Gamma$, minimising $U(m)$ over the nodal values is a semidefinite program with one $4\times4$ inequality per cone. On meshes with alternating diagonals the optimal $U$ converges at second order in the number $n$ of fan sectors per edge (Table U); meshes with parallel diagonals converge only at first order.

**Table U.** Octant: pointwise multiplier bound $U$ of the optimised conical multiplier against the number of sectors $n$ per edge (floating point; solver brackets $\le1.2\cdot10^{-6}$), compared with the numerical angular value $L\approx0.7672045620$ of Section 2 above (not certified).

| $n$ | cones | $U$ | $U-L$ |
|---|---|---|---|
| 8 | 1 560 | $0.7699471$ | $2.7\cdot10^{-3}$ |
| 16 | 3 120 | $0.7679661$ | $7.6\cdot10^{-4}$ |
| 32 | 12 384 | $0.7673988$ | $1.9\cdot10^{-4}$ |
| 64 | 49 344 | $0.7672541$ | $5.0\cdot10^{-5}$ |
| 128 | 184 704 | $0.7672180$ | $1.3\cdot10^{-5}$ |
| 256 | 738 048 | $0.7672085$ | $3.9\cdot10^{-6}$ |
| 384 | 1 660 032 | $0.7672066$ | $2.1\cdot10^{-6}$ |

## 5. Former Remark `B-rem:vnum` (short version that was in the paper)

Two independent discretisations of the angular problem, finite elements and a Trefftz basis, both without error analysis, give $L\approx0.7672045620$; further observations are recorded in `docs/vertex.md`. We do not claim that $U_*$ and $L$ coincide. Proposition 8.5 shows rigorously that both lie in $[L_*,U_{\rm cert}]$, an interval of width $2.1\cdot10^{-6}$.

