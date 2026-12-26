# The sharp fourth-order term with attained searches

Independent research under the [Newton assumptions](README.md).

**Theorem.** Let $Z_{\rm att}(\lambda)$ be the supremum of the next decrement
on the class with an attained global minimum and all exact searches
attained, allowing open restrictions. For dimension at least two,
or over all such dimensions,
$$
 Z_{\rm att}(\lambda)=\lambda^2+\tfrac12\lambda^4+o(\lambda^4)
 \qquad(\lambda\downarrow0).
$$
The upper bound needs only the first two searches to exist. In
particular for all sufficiently small positive $\lambda$,
$$
 Z_{\rm cl}(\lambda)<Z_{\rm att}(\lambda)<Z_{\rm loc}(\lambda).
$$

**Proof.** Use the planar reduction, notation and expansion (O) of [the closed and local estimates](decrement-order.md).
Only starts with $z_{\rm end}\ge\lambda^2$ need be considered
for the upper bound. We first record metric estimates which also
hold if $z_{\rm end}\ge\lambda^2-O(\lambda^4\log(1/\lambda))$.

## Estimates on a near-extremal ray

Write $l=\log(1/\lambda)$. Reserving $N$ as in the proof of [the closed and local estimates](decrement-order.md)
gives $N=O(\lambda^4 l)$. Thus $M=O(\lambda^2 l)$ by splitting
the integral at $a=\lambda^2$. Also
$$
 \int_0^\lambda(|u|+|c|)\,da=O(\lambda^2 l),
$$
by Cauchy--Schwarz with weight $a$ above this splitting point.
Normalize the first point to zero, with Hessian $I$ and gradient
$(-\lambda,0)$. Use the transverse orientation with positive
terminal gradient and write $E=(L,0)$ for the first endpoint,
$B=\sqrt{H_{yy}-H_{xy}^2/H_{xx}}$ there, so $f_y(E)=z_{\rm end}B$.
The frame equations with $e=(\rho,0)$ and $w=(\sigma,\xi)$ give
$\rho,\xi=1+O(\lambda^2 l)$ and $\sigma=-2x+O(\lambda^2 l)$
on the first ray segment. Indeed $d\sigma/dx=-2b-c\sigma/\rho$
and $M$ bounds the integrated deficit up to a bounded factor.
Consequently on this segment
$$
 H_{xx},H_{yy}=1+O(\lambda^2 l),\qquad H_{xy}=2x+O(\lambda^2 l).
$$
The length is $O(\lambda)$ by the change of clocks, so integrating
$H_{xx}$ gives $L=\lambda+O(\lambda^3 l)$. The metric estimates
also hold within feasible vertical distances $O(\lambda^2)$ of
the segment by the uniform local Hessian Lipschitz bound.

The second ray ends at
$E+(V/B)(H_{xy}/H_{xx},-1)$, with Hessian entries at $E$ and
$V\ge z_{\rm end}/(1+z_{\rm end})$ by the scalar upper curvature
bound. In particular $V\ge(1-o(1))\lambda^2$. The triangle of
these two rays contains
$$
 P(x)=(x,-x^2/2),\quad 0\le x\le L.
$$
Indeed the third vertex has first coordinate greater than $L$
and the slope in absolute value from the origin to that vertex
is at least $(1-o(1))\lambda$ by the lower bound on $V$. The
required slope is at most $L/2$.

## A parabolic comparison

Put $W=(0,1)$, $D=P'$, $A=H[D,D]$, $g=f_y(P)$ and $m=f_x(P)$,
with derivatives evaluated on the parabola. The following inequality
is exact:
$$
 g''\le A^2-\frac{(A')^2}{4A},\qquad m'=A+xg'. \tag{P}
$$
In fact put $p=T[D,D,\cdot]$, $T=D^3 f/2$.
Then $g''=2p[W]-H[W,W]$ and $A'/2=(p-HW)[D]$.
The mixed bound gives $\|p\|_{H^{-1}}\le A$, so
$A^2-g''\ge\|p-HW\|_{H^{-1}}^2\ge(A')^2/(4A)$.
In particular $A=1+O(\lambda^2 l)$ on this curve.

Let $s=L^2/2$. The vertical Taylor formula gives
$g(L)=z_{\rm end}B-s H_{yy}(E)+O(\lambda^4)
=L^2/2+O(\lambda^4 l)$ by the local upper bound.
Since $g(0)=g'(0)=0$ and $g''\le1+O(\lambda^2 l)$, we have
$g(x)=x^2/2+O(\lambda^4 l)$ uniformly. Indeed the deficit from
$(1+C\lambda^2 l)x^2/2$ is nonnegative and nondecreasing.
Also $m(L)=-s H_{xy}(E)+O(\lambda^4)=-L^3+O(\lambda^4 l)$.
Integrating $m'$ and using $\int_0^L xg'\,dx=L^3/3+O(\lambda^5 l)$
gives
$$
 \lambda=\int_0^L A\,dx+4L^3/3+o(\lambda^3).
$$

For a sharper one-sided estimate in the vertical direction,
the scalar upper curvature bound from $E$ gives
$$
 z_{\rm end} B\le g(L)+
 \frac{s H_{yy}(E)}{1-s\sqrt{H_{yy}(E)}}.
$$
Since $H_{yy}(E)=B^2+4L^2+o(\lambda^2)$,
$B=1+O(\lambda^2 l)$, and $z_{\rm end}=L^2+O(\lambda^4 l)$,
the terms linear in $B-1$ cancel, giving
$$
 z_{\rm end}\le g(L)+L^2/2+9L^4/4+o(\lambda^4).
$$
Subtract the square of the formula for $\lambda$, and use (P)
in $g(L)=\int_0^L (L-x)g''\,dx$. Since $A(0)=1$, integration
by parts in $-2\int x(A-1)\,dx$ gives
$$
 \begin{aligned}
 z_{\rm end}-\lambda^2
 &\le -5L^4/12
 -\int_0^L(L-x)\left((L+x)A'+\frac{(A')^2}{4A}\right)dx
 +o(\lambda^4)\\
 &\le -5L^4/12+\int_0^L(L-x)(L+x)^2 A\,dx+o(\lambda^4)
 = L^4/2+o(\lambda^4).
 \end{aligned}
$$
Here $\int_0^1(1-t)(1+t)^2dt=11/12$.

## Matching the coefficient on an attained trajectory

Use the smooth cubic controls of [the local control theorem](local-control.md) along the first segment
with
$$
 u=2\lambda-3a,\qquad b=\sqrt{(1-\lambda^{5/2})^2-u^2},
 \qquad c=-u,\quad d=-b .
$$
The moving cubic is harmonic with amplitude $1-\lambda^{5/2}$.
We have $n=u^2/2+o(\lambda^2)$ uniformly. In (O) the error is
now $o(\lambda^4)$: $u=O(\lambda)$, $u+c=0$, $N=O(\lambda^4)$,
and $1+ua=1+O(\lambda^2)$ in the exact equation. The coefficient is
$$
 \int_0^1\big[(1-3t^2)(2-3t)-t(2-3t)^2\big]dt=1/2.
$$
We must realize this control on a sufficiently wide neighborhood.

In fixed coordinates extend the line construction of [the local control theorem](local-control.md) by
adding $H_{yy}(x,0)^2 y^4/4$ to its transverse Taylor polynomial.
All derivatives of any fixed finite order are uniformly bounded
in a fixed small neighborhood. This follows by continuing the frame
and jet equations slightly beyond both ends, using the smooth
formula above for $a$ near zero. The square root stays away from
zero, and the horizontal speed stays positive.
On the line, with $Q=D^4 f/2$, we have as tensors
$$
 Q[v^4]=3H[v^2]^2+O(\lambda)|v|^4
$$
for $-4\lambda^2\le x\le L+4\lambda^2$. Indeed $a=O(\lambda)$,
and in forward arc length the derivatives of the four cubic entries
are $(3,0,-3,0)+O(\lambda)$ since $\dot a=-1-ua$.
Subtracting the frame-slot derivatives as in (K) gives the four
entries of $Q[e,\cdot,\cdot,\cdot]$ equal to
$(3,0,1,0)+O(\lambda)$. The added quartic gives the missing
pure vertical entry exactly. This proves the display in the fixed
coordinates since $e$ is horizontal.

For a unit test vector in the line metric let $d_0$ be its distance
to the nearest positive maximum of the normalized harmonic cubic.
The half cubic minus the $3/2$ power of the Hessian form on the
line is at most $-\lambda^{5/2}-c_0 d_0^2$ for an absolute $c_0>0$.
Its derivative in the vertical direction, keeping the vector fixed,
is $Q[W,v,v,v]-3T[W,v,v]$. It is $O(\lambda+d_0)$ by the preceding
display and the contact identity for the unit-amplitude cubic.
The second derivative is uniformly bounded. For $|y|\le4\lambda^2$
the total is therefore at most
$-\lambda^{5/2}-c_0d_0^2+O(\lambda^3+\lambda^2 d_0+\lambda^4)<0$
for small $\lambda$. The Hessian is $I+O(\lambda)$ there.

Take the open rectangle with the indicated horizontal and vertical
bounds. The first search terminates at $E=(L,0)$. Every point of
the circle of radius $3\lambda^2$ about $E$ has larger value than
$f(E)$ by Taylor's inequality, since
$|\nabla f(E)|=(1+o(1))\lambda^2$. Convexity thus traps the
sublevel of $E$ in a compact subset of the rectangle. This ensures
a global minimum and all later searches. Quadratic lifting preserves
the trajectory. Together with [the closed and local estimates](decrement-order.md) this proves strict separation
of the three classes for small positive decrements.
