# A sharp tradeoff between the two one-step objectives

Independent research under the [Newton assumptions](README.md).

**Theorem.** On the attained class allowing open restrictions, in dimension
at least two, put
$$
 Z=\frac{\lambda_1-\lambda^2}{\lambda^4},\qquad
 R=\frac{\delta_1/\delta_0-\lambda^2}{2\lambda^4}.
$$
For each $0\le\alpha\le1$ the following is the sharp joint estimate
as $\lambda\downarrow0$:
$$
 \sup\{\alpha Z+(1-\alpha)R\}
 =G(\alpha)+o(1),\qquad
 G(\alpha)=\frac5{48}+\frac\alpha3+\frac{\alpha^2}{16}
                +\frac18\log\frac{4-\alpha}{3}.
$$
The coordinatewise maximal finite limit pairs $(Z,R)$ are exactly
$$
 \big(G+(1-\alpha)G',\ G-\alpha G'\big),\qquad 0\le\alpha\le1.
$$
In particular the two separate maxima cannot occur on the same
sequence. In fact $Z\to1/2$ forces $R\to1/12$, so the ratio has
fourth-order coefficient $1/6$ on every such sequence. Here the
attained class requires a global minimizer and attained ray minima.
The upper inequalities only require attainment on the first two rays.

**Proof.** Use the estimates of [the ratio comparison](ratio.md) and [the attained estimate](attained-order.md).
For a maximizing sequence we can assume $Z,R$ bounded below when
their weights are positive, since both are bounded above and the
matching examples below give finite limits. The weighted argument is
needed only for $0<\alpha<1$, the two endpoints being known.
Thus the same estimates on $N$ and the metric hold, and
$R=(\delta_1-\lambda^2 q)/L^6+o(1)$.

## A common comparison

Replace $b_*$ in the curve family by $b=\sqrt{3/(4-\alpha)}$.
Use the uniform family from (R) with weight $1-\alpha$.
For the remaining weight $\alpha$ use the single curve $p=1$,
$\kappa=1$, with this same new $b$. Its endpoint depth is
$L^2/2$, so the vertical estimate from (P) gives
$\lambda_1\le g(L)+L^2/2+9L^4/4+o(L^4)$ on this curve.
All curves are feasible by the same slope argument. To check (SH)
on the single curve, write $d(x)=(x-x_*)_+^2/(2b^2)$ and
$E(x,s)=|T_{xxy}(x,-s)-1|+|T_{yyy}(x,-s)+1|$. Since
$1/\kappa<2$ for small $\lambda$, the target depth $d(x)$ is in the
original family $\kappa p d(x)$, $0\le p\le2$. A change of
variables in the nonnegative integral gives
$$
 \int_0^L\int_0^{d(x)}E(x,s)\,ds\,dx
 \le \kappa\|d\|_\infty
       \int_0^2\int_0^L E(x,\kappa p d(x))\,dx\,dp
 =o(L^3).
$$
The depths are zero for $x\le x_*$, so no division by zero is
needed. Together with the zero-depth estimates this proves (SH)
for the single curve. As in (U) set $\kappa=1$ after evaluating
the leading term. Use the new mixture for all brackets.

The subtracted coefficient of $h$ is now
$(1+\alpha)L+(1-\alpha)x$, from combining (Q) for the ratio with
$\lambda^2=L^2+2L\int h+o(L^4)$ for the decrement. The vanishing
coefficient of $h'$ after integration gives $U=L F_\alpha((L-x)/L)$,
where
$$
 F_\alpha(t)=\begin{cases}
 2/b-3t,&0\le t\le b,\\
 1/(2t)-(1+\alpha/2)t,& b\le t\le1 .
 \end{cases}
$$
Indeed substituting this $U$ in the cancellation identity following
(U), with the stated replacement of $L+y$, gives zero on both
intervals. The constant term including the endpoint adjustments
equals
$$
 2+\alpha/4+
 L^{-4}\int_0^L (L-x)\langle-2(1+J)S-16Kx-2K^2-4Jx^2\rangle dx
 =b^2/4+1-1/b^2.
$$
Adding $\int_0^1 tF_\alpha^2\,dt$ gives $G(\alpha)$.

The profile is continuous, with derivative at least $-3$ on
each piece. Use smooth approximations as in [the ratio comparison](ratio.md), extending by the
respective endpoint formulas (for $b=1$ continue the first piece).
The limiting weighted coefficient equals
$$
 \int_0^1\big[(1-(2+\alpha)t^2)F_\alpha-tF_\alpha^2\big]dt
 -(1-\alpha)/3=G(\alpha).
$$
The identities with the parameter left symbolic are checked in [the checker](../../checks/check_decrease_ratio.py).
At any fixed smoothing width the two coefficients converge by the
expansion (O) and the scalar line expansion used in the ratio proof.
Taking a sequence of widths tending to zero and sufficiently small
decrements at each width gives a finite limit pair attaining the
support value.

## The limit pairs and the endpoint

For $0<\alpha<1$, equality at the supporting line of weight
$\alpha$ determines both coordinates. The slope $Z-R$ must equal
$G'(\alpha)$ by testing weights on either side. Continuity of the
profile integrals gives the displayed pairs also at the two endpoints.
Conversely each finite limit pair satisfies every supporting
inequality, including the endpoint ones. Since
$G''=(1-1/(4-\alpha)^2)/8>0$, the displayed first coordinate
increases strictly and the second decreases strictly. Any pair with
first coordinate below the left endpoint is dominated by that
endpoint, and at any other allowed first coordinate the corresponding
displayed pair maximizes the second coordinate by the supporting
inequality or its one-sided limit. This proves the characterization.

To see the stronger necessity at $Z\to1/2$, the square in the
last upper bound of [the attained estimate](attained-order.md) must have vanishing normalized integral:
$$
 \int_0^L(L-x)\frac{(A'/2+(L+x)A)^2}{A}\,dx=o(L^4)
$$
on the original parabola $S=x^2/2$. As $A=1+o(1)$, Cauchy--Schwarz
after integration by parts gives
$$
 \int_0^L(L-x)(A-1)\,dx
 =-\int_0^L(L-x)^2(L+x)\,dx+o(L^4).
$$
Using (SH) for this curve, $A\simeq1+h-4x^2$, whence
$\int_0^L(L-x)h\,dx=-L^4/12+o(L^4)$. By (Q),
$q=\lambda^2/2+\lambda^4/12+o(\lambda^4)$.
The scalar estimate $\delta_1\ge\omega(\lambda_1)$ gives
$\liminf R\ge1/12$. The supporting inequalities with weights
increasing to one give $\limsup R\le G(1)-G'(1)=1/12$.
This proves the last assertion.
