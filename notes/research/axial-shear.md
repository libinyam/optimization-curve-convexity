# Cost of transverse motion at the axial interpolation bound

Use the frame and notation of the [reverse comparison](reverse-domain.md).
At a point $X$ of the first ray normalize its remaining affine
coordinate to $t\in[0,T]$, so the curvature in this direction is
$h(t)$ and $h(0)=1$. Set $p=h^{-1/2}$, $\rho=p(T)$ and
$a=\int_0^T h(t)\,dt$. Let $p_*$ be the clipped affine profile of
(AX) with endpoints $1,\rho$ and the same gradient integral.
Write
$$
 \varepsilon=\int_0^T t(p^{-2}-p_*^{-2})\,dt,\qquad
 M=(1+\rho+T)/2.
$$
Let $Y$ be a comparator orthogonal to the first ray at $X_1$ in
the terminal Hessian metric, with nonzero transverse distance
$V_1$. In particular one may take $Y=X_2$ after two attained
exact searches.

**Proposition.** Let $U,V$ be the moving longitudinal and
transverse components at $X$, and let $z=g^\top w$, with
$z_1$ denoting its value at $X_1$. For $a>0$ put
$$
 S=\max\left\{|U-T|,\frac{|z_1V_1-zV|}{a}\right\}.
$$
Then
$$
 S^3\ \le\
 \frac{675}{2} M^3(VV_1)^{3/2}\exp(3\sqrt{aT}/2)\,\varepsilon.
$$
Thus the lower scalar cost envelope can only be approached while
the transverse displacement and the signed gradient transport both
go to zero after the displayed normalization, provided the state
factors stay bounded. At the start, $z=0$. If the first decrease is
$q$ and the second exceeds $q$, the lower model at $X_1$ gives
$z_1V_1>q+\omega(V_1)$. The inequality therefore gives a strictly
positive cost gap above (AX) at that state. No boundary blow-up
is needed.

**Proof.** Use the unit frame $e,w$ and mixed cubic coefficient
$b=\tfrac12D^3 f[e,e,w]$ along the first ray. In the affine
coordinate $t$, $p'=-u$. Matrix contraction implies
$b^2\le1-p'^2$. At the same time
$$
 U-T=2\int_0^T b(t)V(t)\,dt.
$$
In fact $(Vw)^{\cdot}=-2bVe$ in intrinsic arc length and
$e=p(t)e(0)$. Integrating this identity and
$Y-X_1=-V_1 w_1$ gives the formula. The intrinsic length satisfies
$s=\int_0^T p^{-1}\,dt\le\sqrt{aT}$. Applying
$|\dot V|\le V$ from both endpoints gives
$V(t)^2\le VV_1 e^s$ along the remaining ray.

The signed-gradient identity from (G) gives
$$
 z_1V_1-zV=2\int_0^T \frac{a(t)}{p(t)}b(t)V(t)\,dt .
$$
The weight $a(t)/p(t)$ is the negative derivative of the
objective in the fixed affine coordinate. It decreases from
$a$ to zero, hence both terms of $S$ are bounded by
$2\sqrt{VV_1e^s}\int_0^T |b|\,dt$.

There are at most two switches $\ell,r$ of $p_*$, with slopes
$-1,+1,-1$. The initial and terminal pieces are the lower and
upper endpoint envelopes, respectively. Thus $p-p_*$ is
nonnegative before $\ell$, nonpositive after $r$, and
nonincreasing between the two. Pick a crossing $t_c\in[\ell,r]$.
Zero-length pieces and a crossing interval are allowed. The
single-slope degeneracies follow directly from the Lipschitz
bound or by the same argument with a switch at an endpoint.

The gradient integrals agree, and $0<p,p_*\le M$ by the
endpoint envelopes. Therefore
$$
 \varepsilon=\int_0^T |t-t_c|\,|p^{-2}-p_*^{-2}|\,dt
 \ \ge\ \frac{2}{M^3}\int_0^T |t-t_c|\,|p-p_*|\,dt.
$$
Write $E(t)=1-p_*'(t)p'(t)$. Then $b^2+(1-E)^2\le1$. On each of
$[0,\ell], [\ell,t_c], [t_c,r], [r,T]$, $|p-p_*|$ is the
integral of $E$ from its vanishing end. These ends are
$0,t_c,t_c,T$, respectively. After exchanging integrals the
weights are exactly $d^2/2+g d$. The first two intervals use
$d=|t-\ell|$ and $g=t_c-\ell$, and the last two use
$d=|t-r|$ and $g=r-t_c$. For example the first weight is
$\int_\tau^\ell(t_c-t)\,dt=(\ell-\tau)^2/2+(t_c-\ell)(\ell-\tau)$.
Thus, writing $A=M^3\varepsilon$,
$$
 \int_0^T (d^2+2gd)E\,dt\le A.
$$
The two integrals of $E$ on opposite sides of each switch are
equal. Both are the value of $|p-p_*|$ at that switch.

For any real $y$, the pointwise inequality
$$
 |b|-yE\le \Phi(y):=\sqrt{1+y^2}-y
$$
follows from Cauchy--Schwarz on the disk $(1-E)^2+b^2\le1$.
Equality requires $1-E=y/\sqrt{1+y^2}$ and
$|b|=1/\sqrt{1+y^2}$. Using only $d^2$ in the weight and
integrating with $y=d^2/d_0^2$ over four half-lines gives
$$
 \int |b|\le A/d_0^2+4Cd_0,\qquad
 C=\int_0^\infty\Phi(x^2)\,dx
   =\frac{\Gamma(1/4)^2}{6\sqrt\pi}.
$$
For the evaluation, integration by parts gives
$3C=2\int_0^\infty(1+x^4)^{-1/2}\,dx$, which is a beta integral.
The ninth-order binomial upper polynomial on $[0,1]$ in
$\sqrt{1+t}$, with $t=x^4$ on $[0,1]$ and $t=x^{-4}$ on the
other half, gives
$C\le2161497777187/1748334182400$. The resulting transport
constant is $864C^2<1321$.

To use the full weights, fix $d_0>0$. At one switch use
$y=x^2+2gx/d_0+\nu$ on its outer interval and
$y=x^2+2gx/d_0-\nu$ on its middle interval, where $x=d/d_0$.
The term with $\nu$ cancels by equality of the two integrals of
$E$. With $G=g/d_0$, the remaining integrals are bounded by $d_0$
times
$$
 B(G,\nu)=
 \int_0^\infty\Phi(x^2+2Gx+\nu)\,dx+
 \int_0^G\Phi(x^2+2Gx-\nu)\,dx .
$$
For every $G\ge0$ there is a rational $\nu\ge0$ with
$B(G,\nu)<5/4$. The exact check uses 34 rational intervals for
$G\in[0,6/5]$, replacing $G$ by its lower endpoint in the
decreasing integrands and by its upper endpoint in the second
integration limit. Each upper Riemann sum uses a rational
square-root bound. The outer tail after $x=4$ is bounded by
integrating $1/(2(x^2+2Gx))$.

For $G\ge6/5$ take $\nu=0$. The first integral decreases in
$G$. In the second integral put $x=Gv$ and use
$\sqrt{y}\Phi(y)\le3^{-3/4}$ for $y\ge0$, whose maximum
occurs at $y=1/\sqrt3$. This bounds that integral by
$3^{-3/4}\log(2+\sqrt3)$. The rational check bounds the sum
at the edge $G=6/5$ using this middle-integral bound.

Together the two switches give
$\int |b|\le A/d_0^2+(5/2)d_0$. Optimization gives
$(\int |b|)^3\le(675/16)A$, valid also at $A=0$ by
$d_0\downarrow0$. The two transport bounds yield the result.
A zero-length side or crossing interval uses the same equal-mass
identity. For a single slope of unit magnitude, the endpoint
constraints force $p=p_*$ and $b=0$.

    python3 checks/check_axial_shear.py

This is an additional simultaneous restriction on the axial
and transverse parts of a ray. Its scalar cost term is the
clipped-envelope calculation in (AX). The inequality does not
use a sampled trajectory.
