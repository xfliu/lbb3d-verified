# Formal checks and trust base

This page belongs to the paper *Verified two-sided bounds for the inf-sup constant of the divergence on rectangular polyhedra* (X. Liu). It contains the list of formal checks and the trust-base table of Section 10, which were moved here from the paper.

> Numbering of theorems, tables and equations is that of the journal version of the paper (build of the Track C revision); if numbering changes in a later revision, regenerate this page from the paper's `.aux` file.

## Formal checks

The following parts are checked in Lean 4 [de Moura–Ullrich 2021] with Mathlib [mathlib Community 2020]:

1. for every certified statement except Theorem 9.19, the step from the rational $\kappa_0$ to the stated decimal bound for $\beta$ (kernel-checked); for Theorem 9.19 this step is checked in exact rational arithmetic (Corollary 9.22);
2. for the polynomial trial pairs of degrees $8$, $16$, $24$, $48$ on the cube, admissibility as polynomial identities and the exact value of the quotient (degree $8$ entirely in the kernel; the quotients of degrees $16$ and $24$, and admissibility and quotient of degree $48$, by compiled evaluation);
3. for the planar method of [Liu, planar companion paper]: the reliability theorem itself, with the multiplier identity, the Taylor lemma and the representer identity proved for the Bergman space of a bounded open set; the final matrix inequality of the certificates for the square, the rectangle, the L-shape and the square with a hole; and, for two square certificates, all mesh facts (cover, conformity, Lipschitz continuity of the multiplier).

The table below lists how each numbered result of the paper is established. Not machine-checked, besides the results marked "paper" only, are the implemented formulas and the software stack: CPython integers and rationals, IEEE arithmetic with the error bounds used for the interval accumulation, FLINT and Arb.

## Table: trust base

Trust base. "Paper": proof in this paper or its appendix; "lit.": also in the literature; "symb.": checked symbolically; "CA": computer-assisted, with the record listed in [records.md](records.md); "Lean": checked in Lean as described in the list above. The three-dimensional reliability theorem and Theorem 2.6 are not formalised.

| result | established by |
|---|---|
| Theorem 1.1 | summary of the results below |
| Lemmas 2.1, 2.3, 2.7, Corollary 2.8 | paper |
| Theorem 2.6 | paper (Section 2.3); lit. [Velte 1998; Costabel 2017] |
| Lemmas 2.2, 2.5 | lit. [Costabel 2017; Costabel–Crouzeix–Dauge–Lafranche 2015]; proofs reproduced in D2 |
| Proposition 5.3 (explicit degree-7 pair) | paper (exact rational integrals, checkable by hand) |
| Lemma 3.1, Proposition 3.3 | paper; symb. |
| Lemma 3.2, Lemma 4.2, Theorem 4.7 | paper; planar analogues in Lean |
| Lemmas 4.1, 4.4, 4.9, 4.10, 4.14 | paper |
| Corollary 4.11, Proposition 4.13, Corollaries 4.15, 9.4, 9.7 | paper; transformation rules symb. |
| Lemmas 9.11, 9.12, 9.13, Proposition 9.14 | paper; identities (9.14) and the idempotent relations in exact rationals |
| Lemmas 5.1, 5.2, 5.5, 5.6, 5.8, 9.8, 9.9 | paper |
| Proposition 5.4 | CA (exact rationals); cube: Lean |
| Propositions 9.5, 9.15 | CA (exact rationals) |
| Theorem 5.9, Lemma 7.6, Proposition 9.10 | CA (ball arithmetic) |
| Theorems 6.1, 9.17, 9.18; Corollaries 6.2, 9.20, 9.21 | CA; final decimal step: Lean |
| Theorem 9.19, Corollary 9.22 | CA; final decimal step: exact rational arithmetic (not in Lean) |
| Lemma 7.4, Theorem 7.5, Corollaries 7.7, 7.8 | paper |
| Lemma 7.3 | lit. [Haeseler–Keller–Wojciechowski 2013, Prop. 2.1]; Appendix A.1 |
| Theorem 7.2 | lit. [Costabel–Crouzeix–Dauge–Lafranche 2015, Thm. 4.1] |
| Theorem 8.3 | CA (exact rationals) |
| Propositions 8.2, 8.5, Lemma 8.4, Corollary 8.6 | paper |
| Lemmas 9.1, 9.2 | paper |
| Lemmas 10.1, 10.6 | lit.; Appendices A.6, A.7 |
| Lemmas 10.2, 10.4, 10.5 | paper |

References in brackets are those of the paper's bibliography.
