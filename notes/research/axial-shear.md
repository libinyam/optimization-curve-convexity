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
 1536 M^3(VV_1)^{3/2}\exp(3\sqrt{aT}/2)\,\varepsilon.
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
Write $E(t)=1-p_*'(t)p'(t)$, so $0\le b^2\le2E$. On each of
$[0,\ell], [\ell,t_c], [t_c,r], [r,T]$, $|p-p_*|$ is the
integral of $E$ from its vanishing end. These ends are
$0,t_c,t_c,T$, respectively. After exchanging integrals, the
weight of $E(\tau)$ is at least $d(\tau)^2/2$, where $d$ is
distance to $\ell$ on the first two intervals and to $r$ on
the last two. For example the first weight is
$\int_\tau^\ell(t_c-t)\,dt\ge(\ell-\tau)^2/2$.
The three other cases follow by the same integration in their
respective directions. Hence
$$
 \int_0^T d^2 b^2\,dt\le 2M^3\varepsilon.
$$

On a half-line with distance $d\ge0$, for each $z\in[0,1]$ and
$d_0>0$ use
$$
 z\le \frac{d^2 z^2}{2d_0^2}
       +\sup_{0\le w\le1}\left(w-\frac{d^2w^2}{2d_0^2}\right).
$$
The supremum equals $1-d^2/(2d_0^2)$ for $d\le d_0$ and
$d_0^2/(2d^2)$ otherwise. Its integral is $4d_0/3$.
Each of the four intervals is part of one such half-line.
Taking $z=|b|$ gives
$$
 \int_0^T |b|\,dt\le \frac{M^3\varepsilon}{d_0^2}+\frac{16d_0}3.
$$
Minimizing in $d_0$ yields $(\int|b|)^3\le192 M^3\varepsilon$,
also valid at $\varepsilon=0$ by letting $d_0$ go to zero.
Combine with the two transport bounds.

This is an additional simultaneous restriction on the axial
and transverse parts of a ray. Its scalar cost term is the
clipped-envelope calculation in (AX). The inequality does not
use a sampled trajectory.
