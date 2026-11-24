# Designs of the certificates

This page belongs to the paper *Verified two-sided bounds for the inf-sup constant of the divergence on rectangular polyhedra* (X. Liu). It collects the
floating-point design data of the certified lower bounds: how the meshes, multipliers, balls and correctors were built, the full design table, the counts
reported by the exact checks of the verifier, and the floors that limit each design. **Nothing on this page is used in a proof.** The paper's Appendix B
("Design and verifier data") keeps one compact table with the data the verifier checks. Cross references such as "Section 6" or "Lemma (floors)" refer to the paper.

Notation: $\kappa_0$ is the value being certified, $\kappa_{\rm PD}$ the floating-point limit of positive definiteness of the weight, $\kappa_{\rm PD}^{\rm ex}$ the
exact positive-definiteness floor and $\kappa_\partial$ the boundary floor of a design (Section 9.1 of the paper, equation (oth:eq:kpd)).

## 1. The cube

*Floating-point scan.* For the best design per $n$, the table lists the value $\kappa_{\rm PD}$ and the smallest $\kappa_0$ for which all four symmetry classes pass
the criterion of the reliability theorem in floating point (Gram integrals by Gaussian quadrature). The $16$-sector design with $12$ balls, used for the $n=16$
certificates, passes at $\kappa_0=0.76851$; Section 6 of the paper explains why the $n=16$ certificate table nevertheless certifies $\kappa_0=0.7681$ with it.
(This table is also Table `tab:lower` of the paper.)

Cube, floating point: limit of positive definiteness $\kappa_{\rm PD}$ and smallest $\kappa_0$ passing the criterion in all four classes, for the best design per $n$
($n=8$: the best of the $8$-sector designs tested in the floating-point design study, not used in any certificate; $n=16$: $25$ balls; $n=32$: $22$ balls, the design
of the certificate). Floating-point evaluation with $Q_1$ correctors and the cellwise weight.

| sectors $n$ | $\kappa_{\rm PD}$ | $\kappa_0$ | $\beta\ge$ (if certified) |
|---:|---|---|---|
| 8 | $0.7705$ | $0.7745$ | $0.3357$ |
| 16 | $0.76795$ | $0.76845$ | $0.3402$ |
| 32 | $0.76764$ | $0.76784$ | $0.3407$ |

*Observations on the optimised multipliers.* Proposition (local constants)(a) of the paper shows that the faces impose no restriction. The optimised field need not
coincide with the reflection multiplier there: in the $16$-sector, $12$-ball design no tetrahedron carries the reflection weight $\operatorname{diag}(0,0,0,-2)$. On
most tetrahedra where $\Phi=0$, the semidefinite program drives $\lambda_{\max}(W)$ close to $\kappa_{\rm PD}$.

## 2. The box $\Omega_{\rm B}$

The octant is meshed by a tensor-product grid graded geometrically towards the three outer faces (first layer $\frac1{512}$, ratio $2$, then uniform
steps of at most $\frac1{32}$; all nodes dyadic), and each cell is divided into six tetrahedra along the diagonal that points to the nearest boundary corner (Kuhn
subdivision). Near each outer edge the cross-section of the mesh is a fan of two sectors, and near the vertex the mesh is self-similar with ratio $2$. The mesh is
invariant under the swap $\Pi_{23}$. The multiplier is continuous and piecewise linear with nodal values on the grid $2^{-30}$, vanishes on the outer faces, satisfies
$m_i=0$ on $\{x_i=0\}$ (so that its reflected extension is continuous and $\mathcal G_{\rm B}$-equivariant) and $m(\Pi_{23}x)=\Pi_{23}m(x)$; together with the ball weights it is
determined by a semidefinite program at the design value $\kappa_0=0.86$, as in Section 6 of the paper. The balls are $16$ balls in $11$ orbits of $\Pi_{23}$, all of Taylor degree
$p=4$ and with $r/R\approx0.70$: three balls of radius $R=\frac12$ centred on the $x_1$-axis at $x_1=0,\frac14,\frac12$ (weight $\frac{1025}{1024}$), and $13$ balls of radius
$\frac14$ near the end $x_1=1$, with centres $x_1\in\{\frac58,\frac34\}$, $x_2,x_3\in\{0,\frac18,\frac14\}$ (weights $0.073$–$0.271$). The correctors are continuous piecewise
quadratic on the multiplier mesh, zero on the outer faces, and of the parity of the class on the mirror planes. The centres and weights of all balls are listed in the
data file of the record (`7b37e68b1a93106e`).

## 3. The L-shaped prism $\Omega_{\rm L}$

The half-prism $\omega_{\rm L}\times[0,\frac12]$ is meshed by a tensor-product grid graded geometrically towards all boundary planes (the outer sides, the notch sides
and the top face; first layer $\frac1{256}$, ratio $2$, then steps of at most $\frac1{16}$), with Kuhn subdivision oriented towards the nearest boundary corner and flipped
only on the grid planes $x_1,x_2\in\{-\frac12,0,\frac12\}$, so that the mesh is conforming. Near the re-entrant edge the cross-section of the mesh is a fan of four
sectors (of $45^\circ$, $45^\circ$, $90^\circ$, $90^\circ$), near the convex edges a fan of two. The mesh is invariant under $\Pi_{12}$, has $124\,416$ tetrahedra, and no
tetrahedron crosses the plane $x_1=x_2$; $62\,208$ of them form $\Omega_{\mathcal G}$. The multiplier is continuous and piecewise linear, $m=0$ on $\partial\Omega$, $m_3=0$ on
$\{x_3=0\}$ and $m_1=m_2$ on $\{x_1=x_2\}$; these are the conditions under which the $\mathcal G_{\rm L}$-equivariant extension of $m|_{\Omega_{\mathcal G}}$ is continuous, and it is
Lipschitz on $\overline\Omega$ by the Lipschitz lemma (Lemma oth:lem:lip). It is determined, with the ball weights, by a semidefinite program at the design value $\kappa_0=0.905$. The $40$ balls
of the half-prism form $21$ orbits of $\Pi_{12}$ (two balls lie on the diagonal); there are $58$ balls in $\Omega$. Nine have radius $R=\frac12$, thirty have $R=\frac14$, and one has
$R=\frac{181}{512}$, slightly less than the irrational distance $\frac{\sqrt2}4$ of its centre to the re-entrant edge; all have Taylor degree $p=3$. The correctors are continuous
piecewise quadratic on the red refinement of the multiplier mesh (each tetrahedron divided into eight), vanish on $\partial\Omega$, have the parity of the class on $\{x_3=0\}$,
and satisfy on $\{x_1=x_2\}$ the linear conditions that express membership in the class (for $e=0$: $\varphi_2=-\varphi_1$, $\varphi_3=0$ for the vector part $\varphi$; for
$e=1$: $\varphi_2=\varphi_1$ and the scalar part vanishes). The centres and weights of all balls are listed in the data file of the record (`d5e75392f88f925f`).

## 4. The Fichera domain $\Omega_{\rm F}$

The design (G2) is given on all of $\Omega_{\rm F}$ and is invariant under $\mathcal G_{\rm F}$. The grid is a tensor-product grid with the same
nodes in the three coordinates, graded geometrically towards the planes $x_i\in\{-1,0,1\}$ (first layer $\frac1{128}$, ratio $2$, then steps of at most $\frac1{16}$; all
nodes dyadic). Each cell is divided into six tetrahedra (Kuhn subdivision), with the orientation of the diagonals alternating between the coordinate intervals
$[-1,-\frac12]$, $[-\frac12,0]$, $[0,\frac12]$, $[\frac12,1]$, so that the mesh is conforming, invariant under the six permutations, and no tetrahedron crosses a
plane $\{x_i=x_j\}$. It has $447\,216$ tetrahedra and $80\,477$ vertices on $\Omega_{\rm F}$; $223\,608$ of them form $\Omega_{\mathcal H_{\rm F}}$ and
$74\,536$ form $\Omega_{\mathcal G_{\rm F}}$, and the tilings are checked exactly (proof of the Fichera theorem). No special fan is built at the edges or
vertices: near the convex and re-entrant edges, the L-cone vertices and the Fichera vertex the mesh is the restriction of this graded grid. The multiplier is
continuous and piecewise linear with nodal values on the grid $2^{-30}$, $m=0$ on $\partial\Omega_{\rm F}$, $m(\Pi x)=\Pi m(x)$ for $\Pi\in\mathcal G_{\rm F}$ (so
$m_1=m_2$ on $\{x_1=x_2\}$ and $m_2=m_3$ on $\{x_2=x_3\}$), and it is Lipschitz on $\overline{\Omega_{\rm F}}$ by the Lipschitz lemma. It is determined, with the
ball weights, by a semidefinite program on the tetrahedra of $\Omega_{\mathcal G_{\rm F}}$ at the design value $\kappa_0=0.83$, as in Section 6 of the paper, and
extended to $\Omega_{\rm F}$ by equivariance. The $64$ balls form $16$ orbits of $\mathcal G_{\rm F}$, all of Taylor degree $p=3$ with
$r/R\approx0.70$: $61$ balls of radius $R=\frac12$ and three of radius $\frac14$ (centres $(-\frac12,\frac34,\frac34)$ and its permutations, equal to
their distance $\frac14$ to the outer faces). The weights lie between $\frac{125}{512}$ and $\frac{1025}{1024}$. The classes
${\rm Q}0$ and ${\rm S}1$ have $492$ and $202$ functionals (the classes ${\rm Q}1$ and ${\rm S}0$, not needed by Proposition (classes of the Fichera domain), would
have $532$ and $168$). The correctors are continuous piecewise quadratic on the multiplier mesh, zero on $\partial\Omega_{\rm F}$, with the wall conditions
stated after Lemma (one-dimensional classes of a finite group) ($1\,251\,541$ dofs in ${\rm Q}0$, $425\,221$ in ${\rm S}1$); they are computed in floating point by the oracle of the
verifier with the same data, $\kappa_0$ and pieces, and are identified in the record by hash. The centres and weights of all balls are listed in the data file of the
record (`fa851496b59c104c`).

*Floors and floating point.* The semidefinite program balanced the edges and vertices at the boundary floor: the largest $\lambda_{\max}(W_\tau)$ on the
tetrahedra at the re-entrant edges, the convex edges and the convex vertices is $0.819911$, and at the Fichera vertex $0.814366$, far above the local
constants $2/(3\pi)$ and $U\approx0.2124$ of the table of local constants. With the piece parameters of the certificate, $B_P$ is positive definite at $\kappa_0^{\rm F}=\frac{169}{200}$, with smallest eigenvalue $1.35\cdot10^{-2}$, and at
$\kappa_0=\frac{83}{100}$, with smallest eigenvalue $5.05\cdot10^{-4}$; hence $\kappa_{\rm PD}^{\rm ex}\le0.83$ for these parameters. Below $\frac{83}{100}$
positive definiteness was tested only with coarser pieces ([validation](validation.md#4-the-fichera-domain), item (a)), so $\kappa_{\rm PD}^{\rm ex}$ is not bracketed from below.
The floating-point criterion of the design code was not run for this design; instead the oracle of the verifier (Galerkin identity with the certificate's pieces
and correctors, without the rim and Young terms of the cut-off lemma; not a bound) gives $0.963386$ in ${\rm Q}0$ and $0.438434$ in ${\rm S}1$ at
$\kappa_0^{\rm F}$. The certificate run took 5 h 18 min on $32$ processes of a shared server, with at most $17.6$ GB in the largest process
($34.1$ GB for all processes together).

## 5. Full design table

Numbers of tetrahedra and vertices refer to the fundamental region; "pieces" are the pieces on which the exact weight $B_P$ is evaluated; "rules" are the orders $s$
of the Grundmann–Möller rules used (exact to degree $2s+1$, checked in rational arithmetic). Float pass: smallest $\kappa_0$ on the tested list at which the
floating-point criterion of the design code passes in all classes. (The paper keeps the rows needed to state what was verified.)

| | box $\Omega_{\rm B}$ | L-prism $\Omega_{\rm L}$ | Fichera $\Omega_{\rm F}$ |
|---|---|---|---|
| fundamental region | octant $[0,1]\times[0,\frac12]^2$, $\vert\mathcal G\vert=8$ | $\{x_2\ge x_1\}\cap(\overline{\omega_{\rm L}}\times[0,\frac12])$, $\vert\mathcal G\vert=4$ | ${\rm Q}0$: $\Omega_{\mathcal H_{\rm F}}$, $\vert\mathcal H_{\rm F}\vert=2$; ${\rm S}1$: $\Omega_{\mathcal G_{\rm F}}$, $\vert\mathcal G_{\rm F}\vert=6$ |
| multiplier mesh | Kuhn, graded to the outer faces ($\frac1{512}$, ratio 2, $\le\frac1{32}$); $86\,400$ tetrahedra, $16\,317$ vertices | Kuhn, graded to all boundary planes ($\frac1{256}$, ratio 2, $\le\frac1{16}$); $62\,208$ tetrahedra, $12\,025$ vertices | Kuhn, graded to all planes $x_i\in\{-1,0,1\}$ ($\frac1{128}$, ratio 2, $\le\frac1{16}$); $74\,536$ tetrahedra, $14\,191$ vertices ($223\,608$, $41\,009$ in $\Omega_{\mathcal H_{\rm F}}$) |
| balls | $16$ ($11$ orbits of $\Pi_{23}$), $p=4$, $R\in\{\frac12,\frac14\}$ | $21$ (orbit representatives; $40$ in $\omega_{\rm L}\times[0,\frac12]$, $58$ in $\Omega$), $p=3$, $R\in\{\frac12,\frac14,\frac{181}{512}\}$ | $16$ ($\mathcal G_{\rm F}$-orbits; $37$ in $\Omega_{\mathcal H_{\rm F}}$, $64$ in $\Omega$), $p=3$, $R\in\{\frac12,\frac14\}$ |
| functionals per class | $244$, $246$, $265$, $265$, $286$, $289$ | $208$, $212$, $252$, $256$ | ${\rm Q}0$: $492$, ${\rm S}1$: $202$ |
| correctors | P2 on the mesh, $490\,853$ dofs | P2 on the red refinement ($497\,664$ tetrahedra), $2\,756\,741$ dofs | P2 on the mesh, $1\,251\,541$ (${\rm Q}0$), $425\,221$ (${\rm S}1$) dofs |
| pieces (distinct $B_P$) | $1\,782\,878$ ($697\,772$) | $5\,710\,774$ ($1\,404\,904$) | $8\,118\,432$ ($4\,304\,841$); $2\,706\,144$ ($1\,434\,947$) |
| rules; points per class | $s\le9$; $1.18\cdot10^9$ | $s\le8$; $2.52\cdot10^9$ | $s\le8$; $4.24\cdot10^9$, $1.41\cdot10^9$ |
| boundary floor $\kappa_\partial$ (design SDP at) | $0.84982$ ($0.86$) | $0.89490$ ($0.905$) | $0.81991$ ($0.83$) |
| $\kappa_{\rm PD}^{\rm ex}$ | $(0.866,\,0.8695]$ | $(0.9134,\,0.916]$ | $\le0.83$ |
| float pass | $0.862$ ($0.860$ fails) | $0.925$ ($0.922$ fails) | oracle at $0.845$ (see Section 4) |
| certified $\kappa_0$ | $\frac{87}{100}$ | $\frac{37}{40}$ | $\frac{169}{200}$ |
| run | 3 h 18 min, $50$ processes, $11.1$ GB | 1 h 52 min, $72$ processes, $39.9$ GB | 5 h 18 min, $32$ processes, $17.6$ GB |

## 6. Counts reported by the exact checks

Counts belonging to the exact checks (E1)–(E5) of Proposition (verified certificate) of the paper, for the certified records.

* **Box** (octant): $176\,480$ faces, $7\,360$ of them on the boundary of the octant, total volume $\frac14$; $B_P\succ0$ on all $1\,782\,878$ pieces ($697\,772$ distinct matrices).
* **L-shaped prism** ($\Omega_{\mathcal G}$, volume $\frac34$): $127\,584$ faces; $6\,336$ boundary faces, of which $4\,032$ on $\partial\Omega$, $1\,728$ on $\{x_3=0\}$, $576$ on
  $\{x_1=x_2\}$. $m=0$ at the $2\,089$ mesh vertices on $\partial\Omega$, $m_3=0$ at the $925$ on $\{x_3=0\}$, $m_1=m_2$ at the $325$ on $\{x_1=x_2\}$; harmonic basis of degree
  $\le3$; $B_P\succ0$ on all $5\,710\,774$ pieces ($1\,404\,904$ distinct matrices).
* **Fichera domain**: $\Omega_{\mathcal G_{\rm F}}$ has $152\,460$ faces and $6\,776$ boundary faces, of which $3\,872$ on $\partial\Omega_{\rm F}$,
  $1\,452$ on $\{x_1=x_2\}$ and $1\,452$ on $\{x_2=x_3\}$; $\Omega_{\mathcal H_{\rm F}}$ has $454\,476$ faces and $14\,520$ boundary faces, of which
  $11\,616$ on $\partial\Omega_{\rm F}$ and $2\,904$ on $\{x_1=x_2\}$. $m=0$ at the $2\,025$ (resp. $5\,897$) mesh vertices on
  $\partial\Omega_{\rm F}$, $m_1=m_2$ at the $782$ (resp. $1\,541$) on $\{x_1=x_2\}$ and $m_2=m_3$ at the $782$ on $\{x_2=x_3\}$ (first number:
  $\Omega_{\mathcal G_{\rm F}}$, second: $\Omega_{\mathcal H_{\rm F}}$). $B_P\succ0$ on all $8\,118\,432$ pieces of $\Omega_{\mathcal H_{\rm F}}$ ($4\,304\,841$ distinct matrices)
  and all $2\,706\,144$ pieces of $\Omega_{\mathcal G_{\rm F}}$ ($1\,434\,947$ distinct matrices). Integration points: $4.24\cdot10^9$ (${\rm Q}0$) and $1.41\cdot10^9$ (${\rm S}1$).

## 7. Containment tests for the balls

The containment $B(x_k,R_k)\subset\Omega$ of (E3) is decided in rational arithmetic:

* box: $R_k=\min_i(\frac{w_i}2-x_{k,i})=\operatorname{dist}(x_k,\partial\Omega)$ exactly, for the side lengths $(w_1,w_2,w_3)=(2,1,1)$ of the centred box;
* L-shaped prism: $R_k\le\min(1-|x_{k,1}|,1-|x_{k,2}|,\frac12-|x_{k,3}|)$ and $R_k^2\le\max(0,-x_{k,1})^2+\max(0,-x_{k,2})^2$, the squared distance from
  $(x_{k,1},x_{k,2})$ to the removed square;
* Fichera domain: $R_k\le\min_i(1-|x_{k,i}|)$ and $R_k^2\le\sum_i\max(0,-x_{k,i},x_{k,i}-1)^2$, the squared distance from $x_k$ to the removed octant $[0,1]^3$.

## 8. What limits each certificate (detailed floors)

The paper merges the three remarks below into one remark ("what limits the certificates"). Here they are in full.

**Box.** The gap between the box theorem and the box upper bound is $0.013078943194$ in $\kappa$. Since $\kappa_{\rm PD}^{\rm ex}>0.866$, no $\kappa_0\le0.866$
can be certified with these data and refinement parameters, whatever the correctors; at $\kappa_0=\frac{87}{100}$ the smallest eigenvalue of $B_P$ is
$9.6\cdot10^{-5}$, on a piece inside a ball where the remainder term $\rho_{\rm up}\approx0.0051$ nearly cancels the margin. The boundary floor $\kappa_\partial=0.84982$ lies below
both, and far above the octant value $L_*$. The design passes the floating-point criterion at $0.862$; the difference
to the certified value comes from the corrector space and from the piecewise weight. Lowering $\kappa_0$ therefore needs a finer design (multiplier mesh, pieces inside
the balls and correctors), not a different treatment of edges or vertices.

**L-shaped prism.** The gap between the L-prism theorem and the L-prism upper bound is $0.011665020992$ in $\kappa$. With these data and pieces no $\kappa_0$ below
$\kappa_{\rm PD}^{\rm ex}\approx0.9143$ can be certified, and the design itself passes the floating-point criterion only from about $0.925$ on ($0.922$ fails). The edges and vertices are
not the limit: on the tetrahedra at the re-entrant edge, at its end vertex, at the convex edges and at the convex vertices the largest values of $\lambda_{\max}(W_\tau)$ are
$0.8948950$, $0.8948878$, $0.8948953$ and $0.8948952$, i.e. the semidefinite program has balanced all of them at the boundary floor $\kappa_\partial=0.89490$, although the re-entrant edge
alone would allow the much smaller value $2/(3\pi)$. The smallest eigenvalue of $B_P$ is attained inside the large central balls. Going below
$\frac{37}{40}$ needs a finer multiplier mesh in the interior.

**Fichera domain.** The gap between the Fichera theorem and the Fichera upper bound is $0.042546100960$ in $\kappa$, larger than for the box and the L-prism. With these data
and the certificate's piece parameters, $B_P$ is positive definite down to $\frac{83}{100}$ at least; the remaining limitation is the size of $\lambda_{\rm up}$, whose
margin in class ${\rm Q}0$ is $0.032$. At $\kappa_0^{\rm F}$ the
smallest eigenvalue of $B_P$, $1.35\cdot10^{-2}$, is attained on an interior piece (centroid $(-0.377,\,-0.316,\,0.068)$ and its images) where $\phi_P^{\min}=1.344$ and
$\rho_{\rm up}=0.0250$; at the edges and vertices it is about twice as large. The edges and vertices are not the limit: the boundary floor
$\kappa_\partial=0.81991$ lies below $\frac{83}{100}$ and far above the local constants. In class ${\rm Q}0$ the
oracle value exceeds the Monte Carlo estimate by about $0.032$ (piecewise weight) and $\lambda_{\rm up}$ exceeds the oracle value by about $0.005$ (rim and Young terms
and interval radii). Going below $\kappa_0^{\rm F}$ therefore needs a finer multiplier mesh and finer pieces in the interior.

## 9. Per-class margins

Margins $1-\lambda_{\rm up}$ (rounded down) of the certified bounds of the paper's per-class table (Table `oth:tab:cert`).

| domain, $\kappa_0$ | class | margin $1-\lambda_{\rm up}$ |
|---|---|---|
| box, $\frac{87}{100}$ | $000$ | $0.941$ |
| | $100$ | $0.941$ |
| | $010\cong001$ | $0.876$ |
| | $110\cong101$ | $0.878$ |
| | $011$ | $0.031$ |
| | $111$ | $0.739$ |
| Fichera, $\frac{169}{200}$ | ${\rm Q}0$ | $0.032$ |
| | ${\rm S}1$ | $0.559$ |

## 10. Geometry of the Fichera domain (full list)

*Geometry.* $\Omega_{\rm F}=(-1,1)^3\setminus[0,1]^3$ is the cube with one closed octant removed. Its faces are the three squares $\{x_i=-1\}$, the three L-shaped
faces $\{x_i=1\}\cap\partial\Omega_{\rm F}$ and the three inner squares $\{x_i=0\}\cap[0,1]^3$. Its edges of opening $\frac\pi2$ are the nine edges of $(-1,1)^3$ that do not
pass through $(1,1,1)$, the three remaining halves of the edges through $(1,1,1)$ (for instance $\{x_2=x_3=1,\,-1<x_1<0\}$), and six edges where an inner square meets an
L-shaped face (for instance $\{x_1=0,\,x_2=1,\,0<x_3<1\}$); its edges of opening $\frac{3\pi}2$ are the three edges $\{x_i=x_j=0,\,0<x_k<1\}$ of the removed octant. The
vertices are the seven vertices of $(-1,1)^3$ other than $(1,1,1)$ and the three points $(0,1,1)$, $(1,0,1)$, $(1,1,0)$, all with an octant as tangent cone; the three
L-cone vertices $(1,0,0)$, $(0,1,0)$, $(0,0,1)$, where a re-entrant edge ends on an outer face; and the Fichera vertex $0$ (table of faces, edges and vertices in Section 9.1 of the paper).
