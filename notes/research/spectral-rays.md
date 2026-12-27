# Two-ray restrictions from the full endpoint metric

Retain the first-ray frame $(e,w)$ at $X$ with $Y-X=Ue-Vw$ and
$Y-X_1=-V_1 w_1$ at the ray endpoint. The comparison point $Y=X_2$
from the next exact search has this orthogonality. In the unit
axial coordinate at $X$, let $T$ be the distance to $X_1$, $L$ the
remaining intrinsic length, $\rho=p(T)$ the reciprocal tangent
scale, and $Q=f(X)-f(X_1)$. Put
$$
 S=(U-T)/V,\qquad B=V_1/V,\qquad E=e^L .
$$
Then $e_1=\rho e$ and $w=S e+B w_1$. As a result the terminal
metric in the initial frame has matrix
$$
 \mathcal H=\begin{pmatrix}\rho^{-2}&S\rho^{-2}\\
                       S\rho^{-2}&S^2\rho^{-2}+B^2\end{pmatrix}.
$$
In arc length, the logarithmic derivative of the Hessian quadratic
form on any fixed nonzero vector is in $[-2,2]$. This gives
$E^{-2}I\preceq\mathcal H\preceq E^2 I$ and hence
$$
 S^2\le\min\{(\rho^2 E^2-1)(1-B^2/E^2),
                (1-\rho^2/E^2)(B^2 E^2-1)\}. \tag{1}
$$
Both factors in each product are nonnegative. The two products
intersect at $B^2=\rho^2$ and are respectively decreasing and
increasing in $B^2$. In particular
$$
 S^2\le(\rho^2 E^2-1)(1-\rho^2/E^2). \tag{2}
$$
Maximizing (2) over $\rho^2\in[E^{-2},E^2]$ recovers the earlier
$|S|\le\sinh(2L)$; the maximizing scale is
$\rho^2=(E^2+E^{-2})/2$. Keeping the terminal scales often makes
the bound stronger. For example if $B=E$, (1) forces $S=0$.
For an interval of possible $\rho$, the largest right-hand side
of (2) occurs at the nearest allowed square to that maximizing
scale. Equation (1) can be combined with the
[fixed-cost and fixed-scale lengths](conditional-arc.md). The
rational motion check uses the unconditional upper $E$ and $T_+$
at fixed cost, the possible $\rho$ interval, and the two end
bounds on $V_1$. The scalar angle and radius still use the
original rational charts.

## An endpoint test that retains signed gradient transport

Put $G=(z_1V_1-zV)/V$. The difference of the endpoint gradients
has coordinate pairs $(a,G)$ and $(a\rho,(G-aS)/B)$ in their
respective orthonormal frames, since $g(e)=-a$ and $g_1(e)=0$.
With $M=\sqrt{a^2+G^2}$ and
$N=\sqrt{a^2\rho^2+(G-aS)^2/B^2}$, on a closed objective the
[primal and dual chord bounds](dual-endpoints.md) imply
$$
 Q\ge\omega(M),\qquad a T-Q\ge\omega(N),\qquad
 aT\ge M+N-\frac{4MN}{M+N+MN}. \tag{3}
$$
The first two follow by applying the lower self-concordant
model on the segment of endpoint gradients in the conjugate
domain. Its two Bregman divergences are $Q$ and $aT-Q$; the
shared symmetric pairing is $aT$. The first two inequalities
also follow directly from the upper model on the respective
primal open unit balls by conjugacy of $\omega$ and $\omega_*$,
without assuming the full conjugate-domain conditions. In (3)
the nontrivial term $G-aS$ uses the same $G$ and $S$ as (1), not
independent endpoint gradient bounds. In particular if
$\omega^{-1}(Q)<a$, or if $aT-Q<\omega(a\rho)$, the state is
impossible. These tests do not require a global minimizer beyond
the assumptions used to place the ray and the comparator.

## Sharp second-ray gradient bands at a fixed decrease and length

On the second ray normalize the starting curvature to one and
let $v>0$ be its affine length and $Q_2$ its decrease. Its starting
axial gradient magnitude is $z_1=\int_0^v p(t)^{-2}dt$ by
stationarity. Put $p_+(t)=1+t$ for $0\le t\le r$ and
$p_+(t)=1+2r-t$ for $r\le t\le v$, with positive final value
$P=1+2r-v$. The gradient and cost for this profile are
$$
 z_+(r)=1+P^{-1}-2/(1+r),\qquad
 Q_+(r)=\log P+(1+2r)/P-(1+3r)/(1+r).
$$
As $r$ moves from $v$ toward $\max(0,(v-1)/2)$, the profile
decreases pointwise and its cost increases strictly. Its costs
exhaust the complete interval from the lower curvature model to
the upper curvature model when $v<1$, and to infinity otherwise.
Choose $r$ with cost $Q_2$. Against $p_+$ any feasible $p$ starts
below it and its difference is nondecreasing on the last piece.
Thus $F=p^{-2}-p_+^{-2}$ starts nonnegative and ends nonpositive.
With $t_c$ separating the signs and $\int tF=0$, the identity
$t_c\int F=\int |t-t_c|\,|F|$ proves $z_1\ge z_+(r)$. A sign
that never changes with zero first moment forces $F=0$ directly.
If equality holds, the continuous profiles coincide. The same
argument proves the bound whenever $Q_2\ge Q_+(r)$.

The reversed slopes give the upper gradient bound. Here
$P=1-2r+v$, $0\le r\le v$, $r<1$, and
$$
 z_-(r)=-1+2/(1-r)-P^{-1},\qquad
 Q_-(r)=\log P+(1-2r)/P-1+2r/(1-r).
$$
A comparator satisfying $Q_-(r)\ge Q_2$ gives $z_1\le z_-(r)$.
These envelopes are sharp in the closure of scalar ray data by
smoothing the slopes and extending the positive reciprocal
curvature along the line. At an interior prescribed cost, a
small change of switch restores the cost, by strict monotonicity
and continuity under smoothing. If the switch lies at an
endpoint, the constant-slope case already attains it.

At a first comparison failure one can use any lower comparator
with $Q_+(r)\le q$ and any upper comparator with $Q_-(r)\ge r_1$.
This replaces the separate bounds on $z_1$ and $V_1$ by a coupled
range. The explicit state tests (1)–(3) are independent of this
scalar comparison.
