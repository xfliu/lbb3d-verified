# Proofs of results quoted from the literature

> Companion page of the paper *Verified two-sided bounds for the inf-sup constant of the divergence on rectangular polyhedra* (X. Liu).
> Numbers such as "Lemma 2.5" or "(4.4)" refer to Sections 1–8 and Appendix A of the paper; objects of Sections 9–10 and Appendix B are named by their LaTeX label (e.g. `oth:eq:domains`).
> The material was moved here from the paper to shorten it; it is not used in any proof unless stated otherwise.


The paper cites the following results and does not prove them. The proofs below were given in Appendix A of earlier versions of the paper; they are reproduced here unchanged in substance, for the reader's convenience.


## 1. The div–curl identity (Lemma 2.2; [CostabelForms, (1.1)])

The identity is [CostabelForms, (1.1)]; we recall the argument. For $v\in C_c^\infty(\Omega)^3$, two integrations by parts and $\Delta=\nabla\operatorname{div}-\operatorname{curl}\operatorname{curl}$ give

$$|v|_1^2=-(v,\Delta v)=-(v,\nabla\operatorname{div} v)+(v,\operatorname{curl}\operatorname{curl} v)=\Vert \operatorname{div} v\Vert ^2+\Vert \operatorname{curl} v\Vert ^2 .$$

Both sides are continuous on $H^1_0(\Omega)^3$, and $C_c^\infty(\Omega)^3$ is dense in $H^1_0(\Omega)^3$. No regularity of $\partial\Omega$ is used.

## 2. The Cosserat operator (Lemma 2.5; [CCDL, (1.5)])

For $v\in H^1_0(\Omega)^3$, $\int_\Omega\operatorname{div} v=0$ (by density of $C_c^\infty(\Omega)^3$), so $\mathcal Sq=\operatorname{div} v_q\in L^2_0(\Omega)$. For $p,q\in L^2_0(\Omega)$, $(\mathcal Sq,p)=(\operatorname{div} v_q,p)=(\nabla v_p,\nabla v_q)$, which is symmetric in $p,q$; hence $\mathcal S$ is self-adjoint, and $(\mathcal Sq,q)=|v_q|_1^2\ge0$. By Lemma 2.2, $|v_q|_1^2=(q,\operatorname{div} v_q)\le\Vert q\Vert \ \Vert \operatorname{div} v_q\Vert \le\Vert q\Vert \ |v_q|_1$, so $|v_q|_1\le\Vert q\Vert$; this gives boundedness and $(\mathcal Sq,q)\le\Vert q\Vert ^2$, i.e. $0\le\mathcal S\le I$. By the Cauchy–Schwarz inequality in $H^1_0$, $(q,\operatorname{div} v)^2=(\nabla v_q,\nabla v)^2\le|v_q|_1^2|v|_1^2$, with equality for $v=v_q$; hence $\sup_{v\ne0}(q,\operatorname{div} v)/|v|_1=|v_q|_1=(\mathcal Sq,q)^{1/2}$ (the supremum is nonnegative because $v$ may be replaced by $-v$), and (1.1) gives $\beta^2=\inf_{\Vert q\Vert =1}(\mathcal Sq,q)$. For a bounded self-adjoint operator the infimum of the numerical range is the minimum of the spectrum.

## 3. The Friedrichs–Velte formulation (Theorem 2.6; [CostabelForms, Thm. 2.1])

*The paper (v1.1 of this repository onward) contains its own short proof of Theorem 2.6 in Section 2.3; the version below is kept for reference.*

The theorem is [CostabelForms, Thm. 2.1] (case $n=3$, $\ell=1$); see the discussion after its statement. The following proof uses Lemmas 2.2, 2.3 and 2.5, and no regularity of $\partial\Omega$. *Proof of Theorem 2.6.*  *$\kappa\le1-2\beta^2$.* Let $F=(h,g)\in\mathcal M_0\setminus\lbrace 0\rbrace$. If $g=0$ then $\nabla h=0$, so $h$ is constant on the connected set $\Omega$ and $\int h=0$ gives $h=0$; hence $g\ne0$. Let $v^*:=v_h$ be the velocity of Definition 2.4 for $q=h\in L^2_0(\Omega)$, and $\Lambda:=|v^*|_1^2=(h,\operatorname{div} v^*)=(\mathcal Sh,h)$. By Lemma 2.5, $\Lambda\ge\beta^2\Vert h\Vert ^2$. Let $A_{\rm div}:=\Vert \operatorname{div} v^*\Vert ^2$ and $A_{\rm curl}:=\Vert \operatorname{curl} v^*\Vert ^2$, so that $A_{\rm div}+A_{\rm curl}=\Lambda$ by Lemma 2.2. The Cauchy–Schwarz inequality in $L^2$ and (2.3) give

$$\Lambda=(h,\operatorname{div} v^*)\le\Vert h\Vert \sqrt{A_{\rm div}},\qquad \Lambda=-(g,\operatorname{curl} v^*)\le\Vert g\Vert \sqrt{A_{\rm curl}} .$$

If $h\ne0$, then $\Lambda^2/\Vert h\Vert ^2\le A_{\rm div}$ and $\Lambda^2/\Vert g\Vert ^2\le A_{\rm curl}$; adding, $\Lambda^2(\Vert h\Vert ^{-2}+\Vert g\Vert ^{-2})\le\Lambda$, i.e.  $\Lambda\le\Vert h\Vert ^2\Vert g\Vert ^2/(\Vert h\Vert ^2+\Vert g\Vert ^2)$. Together with $\Lambda\ge\beta^2\Vert h\Vert ^2$ this gives $\beta^2\le\Vert g\Vert ^2/(\Vert h\Vert ^2+\Vert g\Vert ^2)$, and therefore

$$\frac{\Vert h\Vert ^2-\Vert g\Vert ^2}{\Vert h\Vert ^2+\Vert g\Vert ^2}=1-\frac{2\Vert g\Vert ^2}{\Vert h\Vert ^2+\Vert g\Vert ^2}\le1-2\beta^2 .$$

If $h=0$ the quotient is $-1$, which is at most $1-2\beta^2$ because $\beta\le1$ (Lemma 2.5).

*$\beta^2<1$.* The pair $F:=(x_1-\bar x_1,(0,0,x_2))$, $\bar x_1$ the mean of $x_1$ over $\Omega$, belongs to $\mathcal M_0$, since $\nabla x_1=e_1=\operatorname{curl}(0,0,x_2)$ and $\operatorname{div}(0,0,x_2)=0$. Its first component does not vanish, so its quotient is larger than $-1$; by the first part, $\beta^2<1$.

*$\kappa\ge1-2\beta^2$.* By Lemma 2.5, $\beta^2=\min\sigma(\mathcal S)$, so there are $q_n\in L^2_0(\Omega)$, $\Vert q_n\Vert =1$, with $\Vert \mathcal Sq_n-\beta^2q_n\Vert \to0$. For $q\in L^2_0(\Omega)$, $\Delta v_q=\nabla q$ in $\mathcal D'(\Omega)$, and $\Delta=\nabla\operatorname{div}-\operatorname{curl}\operatorname{curl}$; hence the pair $h:=\mathcal Sq-q$, $g:=\operatorname{curl} v_q$ satisfies $\nabla h=\operatorname{curl} g$, $\operatorname{div} g=0$ and $\int h=0$, i.e. it belongs to $\mathcal M_0$. For $q=q_n$, with $h_n:=\mathcal Sq_n-q_n$ and $g_n:=\operatorname{curl} v_{q_n}$, $\Vert h_n\Vert ^2=\Vert \mathcal Sq_n\Vert ^2-2(\mathcal Sq_n,q_n)+1\to(1-\beta^2)^2$ and, by Lemma 2.2, $\Vert g_n\Vert ^2=|v_{q_n}|_1^2-\Vert \operatorname{div} v_{q_n}\Vert ^2=(\mathcal Sq_n,q_n)-\Vert \mathcal Sq_n\Vert ^2\to\beta^2-\beta^4$. Since $\beta^2<1$, the quotient tends to

$$\frac{(1-\beta^2)^2-\beta^2(1-\beta^2)}{(1-\beta^2)^2+\beta^2(1-\beta^2)}=\frac{(1-\beta^2)(1-2\beta^2)}{1-\beta^2}=1-2\beta^2 .$$

∎

On the cube the quotient of the pair $(x_1,(0,0,x_2))$ used for $\beta^2<1$ is $0$, so $\beta((-1,1)^3)^2\le\frac12$.

## 4. Orthogonality of homogeneous harmonic polynomials ([ABR, Prop. 5.9]; used in Lemma 4.2)

The following is [ABR, Prop. 5.9]; we recall the argument used in Lemma 4.2. Let $Y,Y'$ be homogeneous harmonic polynomials in $x-x_k$ of degrees $d\ne d'$. By Green's identity on $B(x_k,\rho)$,

$$\int_{|x-x_k|=\rho}(Y\partial_nY'-Y'\partial_nY)\ dS=0,$$

and $\partial_nY=dY/\rho$, $\partial_nY'=d'Y'/\rho$ by Euler's relation, so $(d'-d)\int_{|x-x_k|=\rho}YY'\ dS=0$. Integrating over $\rho$ with a radial weight shows that $Y$ and $Y'$ are orthogonal for every radial weight.

## 5. Gauss–Legendre quadrature for analytic integrands (Lemma `B-lem:gl`)

The paper gives a short version of this proof in Appendix A.3. Part (a) is the argument of [TrefethenATAP, Thm. 19.3] with a cruder constant. Detailed version:

*Proof of Lemma `B-lem:gl`.*  (a) Write $I(f):=\int_{-1}^1f$. By [TrefethenATAP, Thm. 8.1], the Chebyshev series $f=\sum_{m\ge0}c_mT_m$ converges uniformly on $[-1,1]$ and $|c_m|\le2M\varrho^{-m}$. The rule $\mathcal Q_{N_{\rm GL}}$ is exact for polynomials of degree at most $2N_{\rm GL}-1$, and it has positive weights with sum $2$. Since $|T_m|\le1$ on $[-1,1]$, $|I(T_m)|\le2$ and $|\mathcal Q_{N_{\rm GL}}(T_m)|\le2$. Both functionals are continuous for uniform convergence, hence

$$|I(f)-\mathcal Q_{N_{\rm GL}}(f)|\le\sum_{m\ge2N_{\rm GL}}|c_m|\ \big(|I(T_m)|+|\mathcal Q_{N_{\rm GL}}(T_m)|\big)\le\sum_{m\ge2N_{\rm GL}}4\cdot2M\varrho^{-m}=\frac{8M\varrho^{-2N_{\rm GL}}\varrho}{\varrho-1}.$$

On an interval $[s_0,s_1]$ the affine change of variables multiplies the error by the half-length $(s_1-s_0)/2$.

(b) Let $I_s,\mathcal Q_s$ and $I_t,\mathcal Q_t$ be the integrals and the rules in the two variables. They act on different variables and commute, so

$$I_sI_tf-\mathcal Q_s\mathcal Q_tf=I_t\big[(I_s-\mathcal Q_s)f\big]+\mathcal Q_s\big[(I_t-\mathcal Q_t)f\big].$$

For each real $t$, (a) bounds $|(I_s-\mathcal Q_s)f(\cdot,t)|$ by $\frac{s_1-s_0}2\cdot8M_s\varrho^{1-2N_{\rm GL}}/(\varrho-1)$; integrating over $t$ gives the first term. For each node $s$, (a) bounds $|(I_t-\mathcal Q_t)f(s,\cdot)|$ by $\frac{t_1-t_0}2\cdot8M_t\varrho^{1-2N_{\rm GL}}/(\varrho-1)$. The weights of $\mathcal Q_s$ are positive with sum $s_1-s_0$, which gives the second term. Continuity of $f$ makes the functions of $t$ in the first term measurable. ∎

## 6. Extruded pairs (Lemma 2.7; cf. [Zsuppan2016, Sect. 2])

Detailed proof (the paper gives a two-line sketch).

*Proof.*  By the Cauchy–Riemann equations $\partial_1u=\partial_2v$, $\partial_2u=-\partial_1v$,

$$\operatorname{curl}(0,0,v)=(\partial_2v,-\partial_1v,0)=(\partial_1u,\partial_2u,0)=\nabla u,\qquad \operatorname{div}(0,0,v)=\partial_3v=0 .$$

The components lie in $L^2(\omega\times I)$, and $\int_{\omega\times I}u=|I|\Re\int_\omega f=0$, so $F_f\in\mathcal M_0(\omega\times I)$; $F_f\ne0$ because $f\ne0$. The pair does not depend on $x_3$, so the factor $|I|$ cancels in its quotient, which equals $(\Vert u\Vert ^2-\Vert v\Vert ^2)/(\Vert u\Vert ^2+\Vert v\Vert ^2)$ with norms on $\omega$. Since $u^2-v^2=\Re f^2$ and $u^2+v^2=|f|^2$, this is $\Re\int_\omega f^2/\Vert f\Vert ^2$. The function $e^{i\phi}f$ is again holomorphic with mean zero, and $\Re\int_\omega(e^{i\phi}f)^2=\Re\big(e^{2i\phi}\int_\omega f^2\big)$, whose maximum over $\phi$ is $|\int_\omega f^2|$. ∎

## 7. Polynomial pairs (Lemma 5.2; Poincaré homotopy [CostabelMcIntosh] and Cauchy–Kovalevskaya expansion)

Detailed proof (the paper gives a short sketch). The dimension count of (b) was also checked in exact arithmetic for $d\le30$.

*Proof.*  (a) $\nabla h$ has degree at most $d-1$, so the integrand of (5.4) is a polynomial in $(t,x)$ of degree at most $d$ in $x$. Put $B:=\nabla h$; then $\operatorname{div} B=\Delta h=0$ and $\operatorname{curl} B=0$. With $\operatorname{curl}(u\times v)=u\operatorname{div} v-v\operatorname{div} u+(v\cdot\nabla)u-(u\cdot\nabla)v$ for $u=B(tx)$, $v=x$ we get $\operatorname{curl}_x\big(B(tx)\times x\big)=3B(tx)-t\ (\operatorname{div} B)(tx)\ x+t\ \frac{d}{dt}B(tx)-B(tx)=2B(tx)+t\frac{d}{dt}B(tx)$, hence $\operatorname{curl} g_h(x)=\int_0^1\frac{d}{dt}\big(t^2B(tx)\big)\ dt=B(x)$. Similarly $\operatorname{div}_x(B(tx)\times x)=x\cdot\operatorname{curl}_x(B(tx))-B(tx)\cdot\operatorname{curl} x=t\ x\cdot(\operatorname{curl} B)(tx)=0$.

(b) By (a), $(h,g_h+\nabla\vartheta)$ satisfies $\nabla h=\operatorname{curl}(g_h+\nabla\vartheta)$ and $\operatorname{div}(g_h+\nabla\vartheta)=\Delta\vartheta=0$, and its components have degree at most $d$. Conversely, let $(h,g)\in\mathcal M_d$. Then $\Delta h=\operatorname{div}\operatorname{curl} g=0$, so $h\in\mathcal H_{\le d}$, and $\tilde g:=g-g_h$ is a polynomial field of degree at most $d$ with $\operatorname{curl}\tilde g=0$ and $\operatorname{div}\tilde g=0$. The polynomial $\vartheta(x):=\int_0^1\tilde g(tx)\cdot x\ dt$ has degree at most $d+1$, and $\partial_i\vartheta(x)=\int_0^1\big(\tilde g_i(tx)+t\ x_j(\partial_i\tilde g_j)(tx)\big)dt=\int_0^1\frac{d}{dt}\big(t\tilde g_i(tx)\big)dt=\tilde g_i(x)$, because $\partial_i\tilde g_j=\partial_j\tilde g_i$; moreover $\Delta\vartheta=\operatorname{div}\tilde g=0$. Hence the linear map $\mathcal H_{\le d}\times(\mathcal H_{\le d+1}/\mathbb{R})\to\mathcal M_d$, $(h,\vartheta)\mapsto(h,g_h+\nabla\vartheta)$, is onto; it is one-to-one, since $h=0$ and $\nabla\vartheta=0$ force $\vartheta$ to be constant. The homogeneous components of a harmonic polynomial are harmonic, and the homogeneous harmonic polynomials of degree $j$ in $\mathbb{R}^3$ form a space of dimension $2j+1$ [ABR, Prop. 5.9]; hence $\dim\mathcal H_{\le k}=(k+1)^2$ and $\dim\mathcal M_d=(d+1)^2+(d+2)^2-1=2(d+1)(d+2)$.

(c) The constant pair $(1,0)$ belongs to $\mathcal M_d$ and $\int_\Omega1=|\Omega|>0$.

(d) The four equations $\partial_1h=\partial_2g_3-\partial_3g_2$, $\partial_2h=\partial_3g_1-\partial_1g_3$, $\partial_3h=\partial_1g_2-\partial_2g_1$ and $\operatorname{div} g=0$ of $\nabla h=\operatorname{curl} g$, $\operatorname{div} g=0$ are equivalent to $\partial_3F=\mathcal AF$. The operator $\mathcal A$ involves only $\partial_1,\partial_2$ and lowers the degree by one. For polynomial $F_0$ of degree at most $d$, $F:=\sum_{k\le d}\frac{x_3^k}{k!}\mathcal A^kF_0$ has degree at most $d$, $F|_{x_3=0}=F_0$ and $\partial_3F=\sum_{1\le k\le d}\frac{x_3^{k-1}}{(k-1)!}\mathcal A^kF_0=\mathcal AF$, because $\mathcal A^{d+1}F_0=0$; so $F\in\mathcal M_d$. Conversely, for $F\in\mathcal M_d$ induction gives $\partial_3^kF=\mathcal A^kF$, and Taylor's formula in $x_3$ gives $F=\sum_k\frac{x_3^k}{k!}(\mathcal A^kF)|_{x_3=0}=\sum_k\frac{x_3^k}{k!}\mathcal A^k(F|_{x_3=0})$; so $F$ is determined by its trace. The dimension $4\cdot\frac{(d+1)(d+2)}2$ of the space of traces agrees with (b). ∎

## 8. Similarities (Lemma 4.10)

Detailed proof (the paper gives the change of variables in two lines).

*Proof.*  Put $\tilde h:=h\circ\Psi^{-1}$, $\tilde g:=Rg\circ\Psi^{-1}$ and $x:=\Psi^{-1}(y)$. By the chain rule, $\nabla\tilde h(y)=r^{-1}R\nabla h(x)$ and $D\tilde g(y)=r^{-1}RDg(x)R^{\mathsf T}$, so $\operatorname{div}\tilde g(y)=r^{-1}\operatorname{div} g(x)$ and, by the identity $\operatorname{ax}(RAR^{\mathsf T})=\det R\ R\operatorname{ax}(A)$ of the proof of Lemma 4.9 with $\det R=1$, $\operatorname{curl}\tilde g(y)=r^{-1}R\operatorname{curl} g(x)$. For $F\in\mathcal M(\Omega)$ the components are smooth (Lemma 2.1), so $\nabla\tilde h=\operatorname{curl}\tilde g$ and $\operatorname{div}\tilde g=0$; the inverse map has the same form with $\Psi^{-1}$. The Jacobian of $\Psi$ is $r^3$, which gives the factor $r^3$ in the norms and $\int_{\Psi\Omega}\tilde h=r^3\int_\Omega h$. The same change of variables in the equation of Definition 2.4, with the test fields $Rv\circ\Psi^{-1}$, $v\in H^1_0(\Omega)^3$, shows $v_{q\circ\Psi^{-1}}=r\ Rv_q\circ\Psi^{-1}$, hence $\operatorname{div} v_{q\circ\Psi^{-1}}=(\operatorname{div} v_q)\circ\Psi^{-1}$. A multiple of a unitary map that intertwines the operators preserves the quotients (2.2), the spectrum and its essential part; $\beta^2=\min\sigma(\mathcal S)$ by Lemma 2.5. ∎

## 9. The conservation law (Lemma 3.1; cf. [Payne2007, (2.9)])

Detailed version of the computation in the paper.

*Proof.*  We differentiate the three terms of $T_{ij}$:

$$\partial_j(g_ig_j)=g_j\partial_jg_i+g_i\operatorname{div} g,\qquad \partial_i\big(\tfrac12(h^2-|g|^2)\big)=h\partial_ih-g_j\partial_ig_j,$$

$$-\partial_j(h\varepsilon_{ijk}g_k)=-\varepsilon_{ijk}(\partial_jh)g_k-h\varepsilon_{ijk}\partial_jg_k=-(\nabla h\times g)_i-h(\operatorname{curl} g)_i .$$

By the identity $\nabla\frac12|g|^2=(g\cdot\nabla)g+g\times\operatorname{curl} g$, $g_j\partial_jg_i-g_j\partial_ig_j=-(g\times\operatorname{curl} g)_i=(\operatorname{curl} g\times g)_i$. Adding the three lines,

$$\partial_jT_{ij}=g_i\operatorname{div} g+\big((\operatorname{curl} g-\nabla h)\times g\big)_i+h(\nabla h-\operatorname{curl} g)_i=g_i\operatorname{div} g-(E\times g)_i+hE_i .$$

The components of $F\in\mathcal M$ are smooth in $\Omega$ (Lemma 2.1), $E=0$ and $\operatorname{div} g=0$, so $\operatorname{div} T=0$ holds pointwise. ∎

## 10. Symmetries (Lemma 4.9)

Detailed version of the proof in the paper.

*Proof.*  (a) Since $x\mapsto Rx$ is a measure-preserving bijection of $\Omega$ and $\Lambda_R$ is orthogonal, $\mathcal T_R$ is an isometry, with inverse $\mathcal T_{R^{-1}}$ because $\Lambda_R\Lambda_{R^{-1}}=I$, and $|(\mathcal T_RF)_h(x)|=|h(Rx)|$ and $|(\mathcal T_RF)_g(x)|=|g(Rx)|$. Let $F\in\mathcal M$; its components are smooth (Lemma 2.1). Put $\tilde h(x):=\det R\ h(Rx)$ and $\tilde g(x):=R^{\mathsf T}g(Rx)$. Then $\nabla\tilde h(x)=\det R\ R^{\mathsf T}(\nabla h)(Rx)$ and $D\tilde g(x)=R^{\mathsf T}Dg(Rx)R$, so

$$\operatorname{div}\tilde g(x)=(\operatorname{div} g)(Rx)=0,\quad\operatorname{curl}\tilde g(x)=\operatorname{ax}(R^{\mathsf T}Dg(Rx)R)=\det R\ R^{\mathsf T}(\operatorname{curl} g)(Rx)$$

by the identity $\operatorname{ax}(R^{\mathsf T}AR)=\det R\ R^{\mathsf T}\operatorname{ax}(A)$ for $R\in O(3)$ (equivalently $(Ra)\times(Rb)=\det R\ R(a\times b)$). Hence $\nabla\tilde h=\operatorname{curl}\tilde g$, and $\int_\Omega\tilde h=\det R\int_\Omega h$; so $\mathcal T_R$ maps $\mathcal M$ into $\mathcal M$ and $\mathcal M_0$ into $\mathcal M_0$, and onto, by the same argument for $R^{-1}$.

(b) Differentiating $m(Rx)=Rm(x)$ gives $Dm(Rx)=R\ Dm(x)R^{\mathsf T}$. Hence $\operatorname{tr} Dm(Rx)=\operatorname{tr} Dm(x)$,

$$\operatorname{sym} Dm(Rx)=R\ \operatorname{sym} Dm(x)R^{\mathsf T},\qquad\operatorname{curl} m(Rx)=\det R\ R\operatorname{curl} m(x),$$

and the blocks of (3.2) give $W(m)(Rx)=\Lambda_RW(m)(x)\Lambda_R^{\mathsf T}$. Therefore

$$(\mathcal T_RF)(x)^{\mathsf T}W(m)(x)(\mathcal T_RF)(x)=F(Rx)^{\mathsf T}W(m)(Rx)F(Rx),$$

and the change of variables $x\mapsto Rx$ gives the second claim. ∎

## References

- **[CostabelForms]** M. Costabel, *Inequalities of Babuška–Aziz and Friedrichs–Velte for differential forms*, Recent Trends in Operator Theory and Partial Differential Equations, Oper. Theory Adv. Appl., vol. 258, Birkh\"auser, Cham, 2017, pp. 79–88; arXiv:1507.08464. doi:10.1007/978-3-319-47079-5\_4
- **[ABR]** S. Axler, P. Bourdon, and W. Ramey, *Harmonic function theory*, 2nd ed., Grad. Texts in Math., vol. 137, Springer, New York, 2001. doi:10.1007/978-1-4757-8137-3
- **[TrefethenATAP]** L. N. Trefethen, *Approximation theory and approximation practice*, extended ed., SIAM, Philadelphia, 2019.
