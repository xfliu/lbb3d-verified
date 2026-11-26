# Upper bounds: polynomial and vertex-singular trial pairs

> Companion page of the paper *Verified two-sided bounds for the inf-sup constant of the divergence on rectangular polyhedra* (X. Liu).
> Numbers such as "Lemma 2.5" or "(4.4)" refer to Sections 1–8 and Appendix A of the paper; objects of Sections 9–10 and Appendix B are named by their LaTeX label (e.g. `oth:eq:domains`).
> The material was moved here from the paper to shorten it; it is not used in any proof unless stated otherwise.


## 1. Polynomial trial pairs (Section 5.1)

Table P is the full version of Table 1 of the paper; the paper keeps the cube row $d=48$ and the rows of the other domains. The computation is described in Section 5.1 of the paper (Proposition 5.4).

**Table P.** Lower bounds for $\kappa$ from polynomial trial pairs of degree $d$ (rational coefficients, exact quotients), and the resulting upper bounds for $\beta$. $^\ast$: polynomials of degree $36$ enriched by pairs singular at the re-entrant edge (exponents from $\sin(\lambda\omega)=\pm\lambda\sin\omega/\kappa^\sharp$, $\omega=\frac{3\pi}2$, at the design value $\kappa^\sharp=0.913$ of Section `oth:ssec:lp`; polynomial in $z$ up to degree $8$); exact admissibility, Gram entries enclosed in ball arithmetic.

| domain | $d$ | $\kappa\ge$ | $\beta\le$ |
|---|---|---|---|
| cube $(-1,1)^3$ | 8 | $0.689070697130$ | $0.394291$ |
|   | 16 | $0.720518045319$ | $0.373820$ |
|   | 24 | $0.731395446879$ | $0.366473$ |
|   | 48 | $0.743070318916$ | $0.358420$ |
| box $(0,2)\times(0,1)^2$ | 64 | $0.856921056806$ | $0.267469$ |
| L-prism $\Omega_{\rm L}=\omega_{\rm L}\times(0,1)$ (`oth:eq:domains`) | 24 | $0.904417176994$ | $0.218613$ |
|   | $36^\ast$ | $0.913334979008$ | $0.208165$ |
| Fichera domain $(-1,1)^3\setminus[0,1]^3$ | 20 | $0.802453899040$ | $0.314282$ |

The polynomial sequences are not converged: for the cube the Ritz value still grows by about $5\cdot10^{-4}$ per degree at $d=48$. Enriching the space by extruded edge-singular functions changes little ($+1.9\cdot10^{-3}$ at $d=24$). The singular behaviour that matters is located at the vertices.

We also checked the dimension count of Lemma 5.2(b) in exact arithmetic for $d\le30$.

## 2. Vertex-singular trial spaces (Section 5.3)

The trial spaces V1–V9 are built from two kinds of rational frames (Table S).

-  $K$ *axis frames*: $\mathbf p$ is a rational approximation of $(1,1,1)/\sqrt3$ (all components equal to $1/\sqrt3$ up to $2.4\cdot10^{-10}$), and $\mathbf q$ is rotated about $\mathbf p$ by the angles $\pi k/K$, $k=0,\dots,K-1$.
-  *Corner families*: for each corner $e_i$ of the spherical triangle $S^2\cap\Gamma$, the vector $\mathbf n$ (the direction in which $\mathbf a\cdot x$ vanishes) is a rational approximation of $(e_i-d_kv)/|e_i-d_kv|$, with $d_k:=0.6\cdot2^{-k}$, $k=0,1,\dots$, and $v:=(e_{i'}+e_{i''})/\sqrt2$, where $e_{i'},e_{i''}$ are the other two unit vectors, and $\mathbf p$ is the normalised projection of $v+d_ke_i$ onto $\mathbf n^\perp$. In V7, three directions $v=\cos(\frac\pi4+\theta)e_{i'}+\sin(\frac\pi4+\theta)e_{i''}$, $\theta\in\lbrace -0.3,0,0.3\rbrace$, are used. So $\mathbf n$ approaches $e_i$ geometrically from just outside the triangle.

The rounding to exact rational frames is described in Section `B-sec:faceint` of the paper.

**Table S.** Trial spaces: number $K$ of axis frames, frames per corner family (number of directions $v$ in parentheses), number $J$ of frames ($4J$ real coefficients), and use.

| space | $K$ | corner families | $J$ | used in |
|---|---|---|---|---|
| V1 | 3 | — | 3 | Table V |
| V2 | 9 | — | 9 | Table V |
| V3 | 5 | $3\times7$ | 26 | Table V |
| V4 | 9 | $3\times10$ | 39 | Table V |
| V5 | 9 | $3\times14$ | 51 | Table V |
| V6 | 9 | $3\times18$ | 63 | Theorem 5.9, Tables V, E |
| V7 | 13 | $3\times14\ (3)$ | 139 | Tables V, E |
| V8 | 9 | $3\times22$ | 75 | Table E |
| V9 | 9 | $3\times26$ | 87 | Lemma 7.6, Table E |

## 3. Enclosed Rayleigh quotients on the cube

Table V is the full version of the V6 row of Table 2 of the paper (Theorem 5.9 uses V6).

**Table V.** Enclosed Rayleigh quotients (5.16) of vertex-singular trial pairs on the cube: $J$ frames, $4J$ real coefficients, $\epsilon=10^{-12}$ for V5–V7 and $10^{-9}$ for V1–V4.

| space | $J$ | $\kappa\ge$ | $\beta\le$ |
|---|---|---|---|
| V1 | 3 | $0.760730221862$ | $0.345883$ |
| V2 | 9 | $0.766683922459$ | $0.341553$ |
| V3 | 26 | $0.767201440188$ | $0.341174$ |
| V4 | 39 | $0.767204354725$ | $0.341172$ |
| V5 | 51 | $0.767204556610$ | $0.341172$ |
| V6 | 63 | $0.767204561906$ | $0.341172$ |
| V7 | 139 | $0.767204469380$ | $0.341172$ |

**Remarks on Table V** (formerly Remark `B-rem:vtx`).

(a) V6 gives the largest certified value. The basis of V7 is ill-conditioned, and its rounded Ritz vector gives a smaller value.

(b) Table E lists a second enclosure for V6 at $\epsilon=10^{-12}$, with a different midpoint. There the coefficient vector is the one refined by inverse iteration and rounded to dyadic rationals; here it is the floating-point Ritz vector rounded to Gaussian rationals. Both are valid lower bounds.

(c) $\beta^2<\frac12-\frac1\pi$ already follows from Proposition 5.4: for $d=48$, $(1-0.743070318916)/2=0.128464840542$.

(d) The quotients agree to $10^{-10}$ with the numerical angular value $L\approx0.7672045620$ of Remark `B-rem:vnum` (now in `docs/vertex.md`) (not certified), as they should for $\epsilon\to0$. Corollary 7.8(c) improves Theorem 5.9 by about $1.4\cdot10^{-10}$, to $\kappa\ge L_*=0.767204562046$; both give $\beta\le0.3411711$.

## 4. Enclosed limit quotients (Section 7)

Table E is the full version of the V9 row of Table 2 of the paper (Lemma 7.6 uses V9).

**Table E.** Enclosed limit quotients $\mathcal R_0(c)$ (Lemma 7.6) for the trial spaces V6–V9 of Table S ($J$ frames, $4J$ dyadic coefficients). The bound for V7 is weaker because its Gram matrix is numerically singular; this affects only the proposed coefficients. Last rows, for comparison: the enclosed quotient (5.16) of the V6 coefficients at $\nu=-\frac32+\epsilon$, including the mean correction. All runs: $N_{\rm GL}=24$, $160$ bits, panel tolerance $10^{-22}$.

| space | $J$ | panels | $\mathcal R_0(c)$ (enclosure) | $\kappa_{\rm e}\ge$ |
|---|---|---|---|---|
| V6 | 63 | 804 | $[0.7672045619065601071019849086\pm1.01\cdot10^{-29}]$ | $0.767204561906$ |
| V7 | 139 | 777 | $[0.767204561352\pm9.13\cdot10^{-13}]$ | $0.767204561351$ |
| V8 | 75 | 1263 | $[0.7672045620427101489312052970\pm3.23\cdot10^{-29}]$ | $0.767204562042$ |
| V9 | 87 | 1767 | $[0.7672045620461987022298030299\pm1.94\cdot10^{-29}]$ | $0.767204562046$ |
| V6, $\epsilon=10^{-12}$ | 63 | 804 | $[0.76720456190633039344309389846\pm6.58\cdot10^{-30}]$ |   |
| V6, $\epsilon=10^{-6}$ | 63 | 804 | $[0.76720433219286906999700751374\pm7.13\cdot10^{-30}]$ |   |

**Observation** (formerly part of Remark `B-rem:ess`). For fixed $\epsilon>0$, the quotient (5.16) of the mean-corrected pair on the cube is the number enclosed in Section 5. It tends to $\mathcal R_0(c)$ as $\epsilon\to0$ by (7.2). Table E shows a difference of about $0.23\ \epsilon$; this is observed, not proved, and not needed.

