# Stronger counterexamples from the shifted logarithm

Use the [closed Newton assumptions](README.md). With the stricter
closedness condition, the optimal uniform tail threshold is below
$0.9565759$ and the optimal uniform residual-halving threshold is
below $0.9409696$. Both examples are planar. They extend to higher
dimensions by adding independent quadratic coordinates initialized at zero.

## Closed realization

The [piecewise polynomial extension](closed-extension.md) uses
$P^{(3)}(x)=-2(m+3)(m+4)x^m(1-x)$ for $0\le x\le1$ and the conditions
$P(0)=P'(0)=P''(1)=0$. Use $m=25$, so $u=P'(1)=58/27$.
Continue $P$ by $ux-1$, take $t=1/(u(u-1))$, and define the
closed objective from $-\log(xy+tP(x)P(y))$ on the positive quadrant.
As before $0\le P(x)\le ux$ and the Hessian and cubic reduce to the
same spatial polynomials in the inner and mixed regions. On the outer
region the shifted logarithm argument applies directly since
$$
 \eta=\frac{t}{(1+t u(u-1))^2}=\frac{729}{7192}<\frac12.
$$
For the mixed and inner polynomials the same sign conditions suffice
as in the original extension. Some tests now require subdivision.
On the selected axis, for a polynomial of degree $n$ the two
transformed polynomials are $2^n p(x/2)$ and $2^n p((1+x)/2)$.
These have integer coefficients and test the full two closed halves.
All accepted boxes use the same coefficient sign test as before.
There are 41 terminal polynomial sign boxes in the mixed region and
64 in the inner square, counted
over its determinant and cubic tests. This gives positive Hessian
and standard self-concordance on the entire domain.

In the rescaled coordinates of the original extension this realizes
$-\log(XY+\eta B)$ on $X\ge1,Y\ge B$, up to an irrelevant additive
constant. A positive affine tilt yields compact sublevels and attained
global and ray minima by comparison with the tilted two-log objective.

## Certified examples

Start at $(1,1)$ and add $cX+dY$. All decimals in the table are rational.
The first search time bracket has width $10^{-12}$. The comparison
point is specified either by a trial on the second Newton ray using
the unscaled Newton direction, or by its two coordinates.

| Property violated | $B$ | $c$ | $d$ | First time bracket | Comparison |
| --- | ---: | ---: | ---: | --- | --- |
| Nonincreasing decreases | 0.45996978 | 0.10667023 | 1.33362206 | [1.452790280264, 1.452790280265] | second ray at 2.6615931 |
| Residual halving | 0.46797412 | 0.12443805 | 1.33676619 | [1.411944368127, 1.411944368128] | $(7.97221,0.742124)$ |

The [checker](../../checks/check_larger_extension.py) verifies the
agreement region, the signs of the first directional derivative at
each bracket endpoint, and lower bounds greater than $2.8\cdot10^{-6}$
on $2f(X_1)-f(X_0)-f(Y)$. In the first row exact search gives
$f(X_2)\le f(Y)$. In the second row the minimum satisfies
$f^\star\le f(Y)$. Squared decrements are compared to exact squared
bounds giving $0.9565758<\lambda_0<0.9565759$ and
$0.9409695<\lambda_0<0.9409696$, respectively.

    python3 checks/check_larger_extension.py

The exponent and tilts were chosen experimentally. The proof uses only
the given finite rational checks and makes no claim of optimality of
the extension. The earlier $m=18$ examples and their checks remain
available.
