# Sharp small-decrement orders for exact search

Independent research under the [Newton assumptions](README.md).

**Theorem.** Let $Z_{\rm cl}(\lambda)$ and $Z_{\rm loc}(\lambda)$ be the
closed and local suprema of the next decrement for a single
exact Newton line search as in [the local control theorem](local-control.md), in any dimension at least
two. As $\lambda\downarrow0$,
$$
 \begin{aligned}
 Z_{\rm cl}(\lambda)&=\lambda^2-\Theta(\lambda^3),\\
 Z_{\rm loc}(\lambda)&=\lambda^2+
   \tfrac14\lambda^4\log(1/\lambda)+O(\lambda^4).
 \end{aligned}
$$
The first line means that $\lambda^2-Z_{\rm cl}$ is between two
strictly positive constant multiples of $\lambda^3$ for small
$\lambda$. Both estimates are dimension independent. The first
line still holds if one restricts to real analytic functions on
the whole space with two-sided positive Hessian bounds allowed to
depend on the example.

**Proof.** Use the planar reduction and exact clock $\tau=\lambda-a$ of [the local control theorem](local-control.md).
Choose transverse orientation so that the terminal $z$ is nonnegative.
With $u,b,c$ the moving contraction entries set
$$
 n=1-b,\qquad M=\int_0^\lambda n\,da,\qquad
 N=\int_0^\lambda a n\,da.
$$
We have $u^2,c^2\le2n$ and $|u+c|\le2n$, by the column bounds
and the tests on the sum and difference of the coordinate vectors.

## Expansion in the exact clock

The equation $z'=(2ab-cz)/(1+ua)$ in the increasing clock gives
$|z|=O(\lambda^2)$ uniformly by integration. More precisely
$$
 z'-2a=\frac{-2an+u(z-2a^2)-(u+c)z}{1+ua},
 \qquad z=\lambda^2-a^2+O(N+\lambda^3).
$$
The second estimate follows by integrating the first. In the
terminal integral replace $z$ in the term $uz$ by $\lambda^2-a^2$,
and replace the denominator by one. The total error, including the
term with $u+c$, is at most a constant times
$\lambda N+\lambda^2 M+\lambda^4$. Thus
$$
 z_{\rm end}-\lambda^2
 =\int_0^\lambda[-2an+(\lambda^2-3a^2)u]\,da
   +O(\lambda N+\lambda^2 M+\lambda^4). \tag{O}
$$

Write $B=\lambda^2-3a^2$. For any $A>0$, the maximum of
$-2A(1-b)+Bu$ over the unit disk $u^2+b^2\le1$ is
$\sqrt{4A^2+B^2}-2A$. In the upper bound in (O) we may take
$A=a-C(\lambda a+\lambda^2)$, omitting the interval
$0\le a\le K\lambda^2$ for a sufficiently large fixed $K$
at a cost $O(\lambda^4)$. On the rest $A\ge a/2$ and
$$
 \sqrt{4A^2+B^2}-2A=\frac{B^2}{4a}
 + O\left(\frac{\lambda^4}{a}(\lambda+\lambda^2/a)
                  +\frac{\lambda^8}{a^3}\right).
$$
The error integrates to $O(\lambda^4)$. The integral of the main
term is $\lambda^4\log(1/\lambda)/4+O(\lambda^4)$, since replacing
$B^2$ by $\lambda^4$ costs $O(\lambda^4)$ after integration.

For the local lower bound take $(u,b)=(B,2a)/\sqrt{4a^2+B^2}$,
$c=-u$, $d=-b$ in the cubic control. This realizes the pointwise
maximum for $A=a$, with $n\le C\min(1,\lambda^4/a^2)$, hence
$M=O(\lambda^2)$ and $N=O(\lambda^4\log(1/\lambda))$.
Equation (O) gives the matching expansion. The control gives a
supremum by local strict approximation in [the local control theorem](local-control.md).

## Why a closed function must lose a cubic term

We prove that $N\ge c_0\lambda^3$ for all sufficiently small
$\lambda$ on closed functions, with $c_0>0$ absolute. Suppose
to the contrary that $N=o(\lambda^3)$ along a sequence. On the
first half of the clock $\int n\,d\ell=o(\lambda^2)$ in arc length
since $a\ge\lambda/2$ and the change of clock has bounded distortion.
Also $\int (|u|+|c|)\,d\ell=o(\lambda^{3/2})$ by Cauchy--Schwarz.

Normalize at $a=3\lambda/4$ with Hessian identity and the two frame
vectors the coordinate axes, subtracting affine terms from the
function for the following comparisons only. Write $x$ for the
horizontal coordinate, $e=(\rho,0)$, $w=(\sigma,\xi)$.
The frame equations give
$$
 \rho,\xi=1+o(\lambda^{3/2}),\qquad
 \frac{d\sigma}{dx}=-2b-c\sigma/\rho,\qquad
 \sigma=-2x+o(\lambda^2)
$$
uniformly on this half-segment, including backwards from the center.
Here $dx/d\ell=\rho$ and $\sigma=O(\lambda)$ first follows by
integration. Orthonormality now yields
$$
 H_{xx},H_{yy}=1+o(\lambda),\quad
 H_{xy}=-\sigma/(\xi\rho^2)=2x+o(\lambda^2),\quad
 f_y(x,0)=x^2+o(\lambda^3).
$$
Use the harmonic cubic $C(x,y)=3x^2y-y^3$ and put $r=\lambda/12$.
The interval contains $[-\sqrt3 r,\sqrt3 r]$ for small $\lambda$
since each half has coordinate length $(1+o(1))\lambda/4$.
Pair each positive vertex $W_+=(x,y)$ of the radius-$r$ hexagon
with a negative vertex $W_-=(x,-y)$, and use the following base
points $(s,0)$ on the line:
$$
 (x,y,s)=(\pm\sqrt3 r/2,r/2,\pm\sqrt3 r/2),
 \qquad (0,-r,\sqrt3 r).
$$
Apply the lower model to $W_+$ and upper model to $W_-$ from the
same base. All vertices are feasible by closedness. Put $d=x-s$
and $l=\sqrt{d^2+y^2}$. The displacements $(d,\pm y)$ point
respectively along a negative and a positive contact.
Their squared norms at the base are
$l^2\pm4sdy+o(\lambda^3)$. Thus the sum of the cubed norms
is $2l^3+o(\lambda^4)$, since the first-order corrections cancel.
The fourth powers agree up to $O(\lambda^5)$. The scalar models
therefore give
$$
 f(W_+)-f(W_-)
 \ge 2ys^2+4sdy-2l^3/3+o(\lambda^4)
 = 2r^3/3+o(\lambda^4).
$$
In the quadratic term we used the more accurate mixed Hessian
estimate above. Summing contradicts [the hexagon inequality](hexagon.md). This proves the asserted
lower bound for $N$.

To finish the upper estimate, apply the previous disk maximization
with a further $N$ reserved on the left of (O). That is, replace $A$
by $a/2-C(\lambda a+\lambda^2)$ and enlarge $K$ if necessary.
This gives $z_{\rm end}\le\lambda^2-N+O(\lambda^4\log(1/\lambda))$,
and hence the strict cubic loss.

## Matching the order

Take the closed realization in [the matching realization](critical-jet.md) rotated to have the last
displayed harmonic cubic $3x^2y-y^3$ at zero. Choose the initial
gradient $(-\lambda,0)$ by an affine adjustment. The segment has
length $O(\lambda)$ in both metrics. The pointwise linear modulus
and the frame equations give $b=1+O(\lambda)$ throughout. Thus
$N=O(\lambda^3)$, and the exact clock equation yields
$z_{\rm end}=\lambda^2+O(\lambda^3)$. This gives the required lower
estimate. To obtain analytic examples with the same prescribed
initial decrement, apply [the analytic realization](realization.md) to the two endpoint jets with
multiplier $1+\lambda$ and
initial decrement $\lambda/\sqrt{1+\lambda}$ instead. The ray and
endpoint are unchanged by the common scaling of the jets and the
new decrements are multiplied by $\sqrt{1+\lambda}$. This preserves
the bound $\lambda^2-O(\lambda^3)$. Quadratic lifting completes
the argument.
