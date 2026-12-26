# A closed extension of the shifted logarithm

Independent research under the [Newton assumptions](README.md).

**Theorem.** Let $A,B,\kappa>0$ satisfy $\kappa/(AB)\le25/264$. On
$X\ge A,Y\ge B$, the shifted logarithm $-\log(XY+\kappa)$ agrees
exactly with a closed standard self-concordant function of positive
definite Hessian on a larger open translated quadrant. Any affine
tilt is preserved. Strictly positive linear coefficients give compact
sublevels and attained exact searches. In particular, on a closed
two-dimensional objective one can have
$$
 0.9569654<\lambda_0<0.9569655,\qquad
 \delta_1-\delta_0>7\cdot10^{-7}.
$$
The same obstruction holds in every higher dimension. A second closed
example violates residual halving at $0.9414599<\lambda_0<0.94146$.

## A piecewise polynomial inside the logarithm

Set $m=18$, $C=2(m+3)(m+4)$, $u=11/5$, $t=25/66$.
Define $P$ on $[0,1]$ by
$$
 P'''(x)=-C x^m(1-x),\qquad P(0)=P'(0)=P''(1)=0.
$$
Then $P'(1)=u$, $P(1)=u-1$, by integration. Continue by
$P(x)=ux-1$ for $x\ge1$. The resulting function is $C^3$, with
$0\le P(x)\le ux$ by convexity and the bound on its derivative.
On $x,y>0$ use
$$
 F=xy+tP(x)P(y),\qquad f=-\log F .
$$
Since $xy\le F\le (1+tu^2)xy$, this function blows up at finite
boundary points. With a positive linear tilt, comparison with the
tilted sum of two logarithms gives compact sublevels.

For $x,y\ge1$ put $s=tu/(1+tu^2)=5/17$. Completing the product gives
$$
 F=(1+tu^2)\big[(x-s)(y-s)+t/(1+tu^2)^2\big].
$$
In the coordinates $U=(x-s)/(1-s)$, $V=(y-s)/(1-s)$, this is a positive
multiple of $UV+\eta$ with $\eta=t/(1+t(u^2-u))^2=25/264$.
Taking $U=X/A$, $V=Y/B'$ where $B'=\kappa/(\eta A)\le B$ proves the
claimed agreement after adding a constant. The domain in these
coordinates has $U,V>-s/(1-s)$. The value of $t$ maximizes the
displayed ratio for this fixed $u$ by differentiation. No optimality
among extensions is asserted.

## Global differential inequality

For $U,V\ge1$, the logarithm changes along any nonzero direction
$(d,e)$ by $-\log(1+ph+qh^2)$, where $p=(Vd+Ue)/(UV+\eta)$,
$q=de/(UV+\eta)$ and $h$ is the line parameter. The second and
half third derivatives at zero are $p^2-2q$ and $-p^3+3pq$.
The cube of the former minus the square of the latter equals
$q^2(3p^2-8q)$. For $q>0$ use
$p^2\ge4UVq/(UV+\eta)>8q/3$ from $UV>2\eta$. For $q\le0$ the
inequalities are immediate. Hence this region has positive definite
Hessian and satisfies self-concordance.

In the inner square and the mixed region
$0<x\le1\le y$, use the direction $(x,by)$ with real $b$.
Homogeneity and continuity include the vertical direction.
Write $F_j$ for the $j$th directional derivative, including $F_0=F$,
all multiplied by the same positive factor clearing denominators
and dividing by $xy$. Differentiate before scaling. With
$$
 H=F_1^2-F_0F_2,\qquad
 R=-2F_1^3+3F_0F_1F_2-F_0^2F_3,
$$
the second and third derivatives of $f$ are $H/F_0^2$ and
$R/F_0^3$. For $H=h_0+h_1 b+h_2 b^2$, the checker verifies
$4h_0h_2-h_1^2>0$. The Hessian is therefore positive definite by
continuity from the outer region and symmetry.

Put $S(b)=4H^3-R^2=\sum_{j=0}^6 c_j b^j$. In both regions the
checker tests $c_0,c_2,c_4,c_6\ge0$ and $c_1,c_5\le0$.
In the inner square it tests $c_3\le0$. In the mixed region
$c_6=c_5=0$ and $4c_2c_4\ge c_3^2$. These facts give $S(b)\ge0$
for $b\le0$, using the quadratic $c_2+c_3 b+c_4 b^2$ in the mixed region.

For $b\ge0$ apply the following tests to the coefficients in both
orders, covering the ranges $b\le1$ and $1/b\le1$.
On $[1/6,1]$ substitute $b=(1/6+r)/(1+r)$ and check all
coefficients after multiplying by $6^6(1+r)^6$. On $[0,1/6]$,
$6c_4+c_5\ge0$ disposes of degrees four and higher. When
$c_0=c_1=0$, check $6c_2+c_3\ge0$. Otherwise the tests are
$$
 6c_2+5c_3\ge0,\qquad
 4c_0(4c_2^2-5c_3c_1)\ge4c_1^2 c_2 .
$$
For the mixed region the checker also verifies $4c_0c_2\ge c_1^2$ in
the original order, settling the case $c_3>0$. For $c_3\le0$ and
$c_2>0$, if $b\ge-5c_1/(4c_2)$ then $c_1 b\ge-4c_2 b^2/5$
and $c_3 b^3\ge-c_2 b^2/5$. Otherwise replace $c_2+c_3 b$ by
its lower bound $c_2-5c_3 c_1/(4c_2)$. The second test proves the
quadratic lower bound nonnegative by its discriminant, with the
zero-constant case covered by $c_1=0$ and the preceding large-$b$
argument. Each $c_2$ tested is a nonzero nonnegative polynomial,
so continuity covers its zeros as well.

Every spatial test uses $x,y$ in the square and $x,1/y$ in the
mixed region. A monomial $x^{i+1}y^{j+1}$ contributes after division
by $xy$ the monomial $x^i y^j$ times the appropriate binomial
coefficient and falling factorials. In the mixed region $j=0,-1$.
For either spatial variable $z$ and its degree $n$, replace a polynomial
$Q$ by $(1+w)^n Q(1/(1+w))$. All coefficients are checked for
nonnegativity, with strict positivity for the Hessian determinant.
This covers the full unit square, including endpoints by continuity
and the leading coefficients. It proves $S\ge0$ everywhere.

## Two exact searches

Use $A=1$, $B=0.46$, $\kappa=25B/264$ and the extension of
$$
 -\log(XY+\kappa)+0.10634885 X+1.3344212 Y
$$
from $(1,1)$. All decimals are rational. The squared decrement is
$1526152060786390607/1666500000000000000$. With the unscaled Newton
direction, the first derivative along the ray changes sign from
negative to positive on $[1.459383563116,1.459383563117]$.
This bracket and the initial point lie in the agreement rectangle.
Positive definiteness makes the stationary point the unique ray
minimizer. From it the feasible trial at time $2.675107$ on the second
Newton ray also lies in the rectangle. The checker encloses these
points by rational interval arithmetic. For the logarithmic contribution
to twice the first iterate's value minus the initial and trial values,
it rounds the positive product ratio down to a multiple of $10^{-12}$
and uses the odd logarithm series with a geometric tail bound.
This yields the stated strict lower bound for the difference of
decreases. Adding independent quadratic variables initialized at zero
preserves the entire computation.

For the residual comparison take $B=0.468$, $\kappa=25B/264$
and tilts $0.12401217$, $1.33754423$ with the same starting point.
The first minimizing step lies in $[1.418965074576,1.418965074577]$.
Use the feasible comparator $Q=(8.004,0.7421)$. The same rational
checks, now using $Q$ in place of the second trial, give
$2f(X_1)-f(X_0)-f(Q)>2\cdot10^{-7}$. Thus $2r_1>r_0$.
This comparator need not lie on the second ray. In particular, the
sharp halving threshold for affine slices and hyperbolic barriers is
strictly greater than the general closed-class halving threshold.


The [checker](../../checks/check_closed_extension.py) uses Python 3,
SymPy and python-flint (tested with 0.9.0), with assertions enabled.

    python3 checks/check_closed_extension.py
