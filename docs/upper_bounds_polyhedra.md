# Upper bounds on the other polyhedra: convergence data

This page belongs to the paper *Verified two-sided bounds for the inf-sup constant of the divergence on rectangular polyhedra* (X. Liu). It lists the rigorous lower
bounds for $\kappa$, and hence upper bounds for $\beta$ via $\beta^2\le\frac12(1-\kappa)$, from trial pairs of lower degree than those used in the paper, together
with floating-point observations. Only the final values (box: degree $64$; L-prism: degree $36$ with $924$ singular pairs; Fichera: degree $20$) are used in the
paper (Propositions "upper bound for the box / the L-shaped prism / the Fichera domain"). The values below are exact or enclosed rigorously as stated, but **they
are not used in any proof**.

## 1. The box $\Omega_{\rm B}=(0,2)\times(0,1)^2$

Box, class $011$: exact lower bounds for $\kappa$ from polynomial pairs of degree $d$ (rounded down) and the resulting upper bounds for $\beta$ (rounded up).

| $d$ | $\kappa\ge$ | $\beta\le$ |
|---:|---|---|
| 4 | $0.847149067432$ | $0.276452$ |
| 8 | $0.855591513896$ | $0.268709$ |
| 16 | $0.856668780769$ | $0.267705$ |
| 24 | $0.856816484469$ | $0.267567$ |
| 32 | $0.856879008737$ | $0.267508$ |
| 40 | $0.856899468588$ | $0.267489$ |
| 48 | $0.856910859604$ | $0.267479$ |
| 56 | $0.856917693405$ | $0.267472$ |
| 64 | $0.856921056806$ | $0.267469$ |

*Observations on the upper bound (not used in proofs).*

(a) The class $011$ is separated from the others: at $d=36$ the floating-point Ritz values of the other classes are $0.7349914$ ($001\cong010$), $0.7343397$
($101\cong110$), $0.7326751$ ($100$), $0.7321958$ ($000$) and $0.7283495$ ($111$), all below the octant value $L_*$ and still growing slowly, as for the cube. Already
the pair $h=x_1-1$, $g=\frac12(0,-(x_3-\frac12),x_2-\frac12)$ on $\Omega_{\rm B}$ has quotient exactly $\frac79$, larger than the value $0.700056156290$ of the
cross-section $(0,2)\times(0,1)$ (companion paper on planar domains).

(b) The increments of the class-$011$ sequence decrease slowly ($6.1\cdot10^{-6}$ from $d=40$ to $44$, $1.6\cdot10^{-6}$ from $d=60$ to $64$). This is consistent with
singular behaviour at the convex edges: for $\kappa=0.857$ the equation $\sin(\lambda\frac\pi2)=\lambda/\kappa$ has the root $\lambda=0.8247$, so that a maximiser would
behave like $r^{\lambda-1}=r^{-0.175}$ near an edge. In floating point, adding pairs singular at the three edges through the vertex $(2,1,1)$ to the polynomials of degree
$16$ raises the Ritz value from $0.856669$ to $0.856908$. These pairs are not certified: their quotient contains products of functions singular at different edges, to
which the single-centre reduction of the face-integral lemma (Lemma `lem:face`) does not apply.

## 2. The L-shaped prism $\Omega_{\rm L}=\omega_{\rm L}\times(0,1)$

L-shaped prism, pairs with $h$ even in $x_3$: rigorous lower bounds for $\kappa$ (rounded down) and upper bounds for $\beta$ (rounded up). Polynomial pairs of degree
$d$ (exact), and polynomial pairs enriched by $n_{\rm s}$ pairs singular at the re-entrant edge built from the potentials $u_{\lambda,p,k}$ of the paper (exact
polynomial part, Arb enclosures). Singular sets: "$p+k\le2$, 4 $\lambda$": $p+k\le2$ and the first four exponents; "$p\le2$, $k\le k_{\max}$": all seven exponents.

| $d$ | singular set | $n_{\rm s}$ | $\kappa\ge$ | $\beta\le$ |
|---:|---|---:|---|---|
| 4 | — | 0 | $0.869695737450$ | $0.255250$ |
| 8 | — | 0 | $0.893420994279$ | $0.230846$ |
| 16 | — | 0 | $0.901224284290$ | $0.222234$ |
| 24 | — | 0 | $0.904417176994$ | $0.218613$ |
| 32 | — | 0 | $0.905498863358$ | $0.217372$ |
| 12 | $p+k\le2$, 4 $\lambda$ | 96 | $0.913049594712$ | $0.208508$ |
| 24 | $p\le2$, $k\le12$ | 1092 | $0.913321100440$ | $0.208182$ |
| 28 | $p\le2$, $k\le10$ | 924 | $0.913327000426$ | $0.208175$ |
| 32 | $p\le2$, $k\le8$ | 756 | $0.913331734925$ | $0.208169$ |
| 36 | $p\le2$, $k\le10$ | 924 | $0.913334979008$ | $0.208165$ |

The first five rows are polynomial pairs only; the last five are enriched by singular pairs.

*Choice of the exponents.* The exponents of the singular pairs are a heuristic choice: they are the roots of $\sin(\lambda\omega)=\pm\lambda\sin\omega/\kappa^\sharp$ for
$\omega=\frac{3\pi}2$ at the design value $\kappa^\sharp=0.913$ ($\lambda_1=0.53407$, $\lambda_{2,3}=0.95137\pm0.07894i$, $\lambda_{4,5}=1.62726\pm0.25505i$; corner
exponents of the Lamé-type system $\Delta v=\frac2{1-\kappa}\nabla\operatorname{div} v$ that a maximiser satisfies formally) together with the antiplane exponents
$\frac23$, $\frac43$. The choice affects only the quality of the bound, not its validity.

## 3. The Fichera domain $\Omega_{\rm F}=(-1,1)^3\setminus[0,1]^3$

Fichera domain, polynomial pairs of degree $d$ (no symmetry reduction): exact lower bounds for $\kappa$ (rounded down) and upper bounds for $\beta$ (rounded up).

| $d$ | $\kappa\ge$ | $\beta\le$ |
|---:|---|---|
| 4 | $0.692997534167$ | $0.391793$ |
| 8 | $0.779594407799$ | $0.331969$ |
| 12 | $0.792727628045$ | $0.321926$ |
| 16 | $0.798615299037$ | $0.317321$ |
| 20 | $0.802453899040$ | $0.314282$ |

*Observations on the upper bound.* The sequence has not converged (the bound grows by $2.1\cdot10^{-3}$ from $d=18$ to $d=20$), and no singular enrichment has been
computed for this domain; the binding class is not known. Already at $d=8$ the bound exceeds the octant value $L_*$, and all values exceed the local constants of the
edges and of the L-cone and Fichera-cone vertices (table of local constants in Section 9.1 of the paper).
