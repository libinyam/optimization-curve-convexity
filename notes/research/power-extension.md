# Closed witnesses from a two-power curvature profile

**Proposition.** There is a closed standard self-concordant function
with positive Hessian on an open quadrant whose exact Newton decreases
increase at the first comparison for an initial decrement below
$0.95656515$. Another function of the same form violates residual
halving below $0.94037194$. A seam-crossing search on the earlier
$1-x$ profile further lowers the halving upper bound to $0.94036874$.
The global minimum and every exact ray
minimum are attained. Both witnesses are two-dimensional and lift to
any higher dimension by adding independent quadratic variables.

## Closing the shifted logarithm

Choose $m=19$, $p=20$ and prescribe
$$
 P'''(x)=-C x^m(1-x^p),\qquad
 C=\frac{2(m+3)(m+p+3)}p,\qquad P(0)=P'(0)=P''(1)=0
$$
on $[0,1]$. Integrating gives
$$
 u=P'(1)=\frac{2(m+3)(m+p+3)}{(m+2)(m+p+2)}=\frac{88}{41},
 \qquad P(1)=u-1.
$$
Indeed $u-P(1)=\tfrac12\int_0^1 x^2 C x^m(1-x^p)\,dx=1$.
Continue by $P(x)=ux-1$ on $x\ge1$. Both pieces agree through third
order. The inner $P'$ increases from zero to $u$, hence
$0\le P(x)\le ux$ on the positive half-line.

Set $t=1681/4400$ and $F(x,y)=xy+tP(x)P(y)$. Then
$xy\le F\le(1+tu^2)xy$. This gives finite-boundary blow-up of
$-\log F$. Any strictly positive affine tilt gives a proper
closed function with compact sublevel sets. The positive Hessian
implies strict convexity and uniqueness of all nonconstant ray
minima. Compact sublevels and closure give existence.

On the outer quadrant complete the product as in the
[earlier extension](closed-extension.md). In rescaled coordinates
the normalized shift is
$$
 \eta=\frac{t}{[1+t u(u-1)]^2}=\frac{42025}{413996}>
 \frac{729}{7192}.
$$
Here $\eta<1/2$, so positive Hessian and self-concordance in the
outer quadrant follow from the shifted-log derivative test.
The earlier maximum $729/7192$ applies to the cutoff $1-x$.

In the mixed and inner regions use the same determinant and sextic
identities as in the earlier extension. The monomials of $P(x)/x$
have exponents $1,m+2,m+p+2$. In a mixed region differentiate
before substituting $1/y$ for the unbounded coordinate. The
determinant and sufficient sextic coefficient tests pass in
49 mixed-region and 39 inner-region Bernstein boxes. The tests
include the seams and the full interval of direction ratios.
Scaling covers vertical directions by continuity. Positive
determinant in the remaining connected regions together with
the positive outer Hessian gives positive Hessian everywhere.

## Two exact-search witnesses

Use $s=tu/(1+tu^2)$ and the affine coordinates
$x=s+(1-s)X$, $y=s+(1-s)Y/B$. Start at $(X,Y)=(1,1)$ and add
the tilt $cX+dY$ to $-\log F(x,y)$. The data are rational.

| Violation | $B$ | $c$ | $d$ | First minimizing time bracket | Comparator |
| --- | ---: | ---: | ---: | --- | --- |
| Nonincreasing decreases | 0.460322986 | 0.106671159 | 1.333576992 | $[1.45265403538,1.45265403540]$ | Second ray at $2.6611373$ |
| Residual halving | 0.520275847 | 0.12441217 | 1.334244909 | $[1.42118840190,1.42118840192]$ | $(7.96670384,0.74285831)$ in $(X,Y)$ |

Both first minimizers lie in the mixed region $x>1$, $0<y<1$,
where the inner polynomial in the second coordinate affects the
search. The bracket endpoints have opposite directional derivative
signs. Strict convexity makes the unique bracketed solution the
exact minimizer on the ray. The two comparators are in the
domain. Rational interval arithmetic gives
$2 f(X_1)-f(X_0)-f(\text{comparator})>3.8\cdot10^{-6}$
in both rows. Exact search in the first row bounds $f(X_2)$
above by the trial value. The global minimum in the second row
bounds $f^\star$ above by the comparator's value. The exact
squared-decrement brackets imply
$$
 0.95656513<\lambda_0<0.95656515,\qquad
 0.94037191<\lambda_0<0.94037194,
$$
respectively. These are strict upper bounds for the two optimal
closed-class thresholds.

## A smaller halving witness using the earlier profile

Use the [certified profile with $m=25$ and $p=1$](larger-extension.md)
with $t=729/1798$. In the same affine coordinates take
$(B,c,d)=(0.521327536,0.124411469,1.334229954)$ and choose the
comparator $(X,Y)=(7.96670974,0.742863)$. Its first exact
search time is in $[1.42116564355,1.42116564357]$. The bracketed
iterate is again in $x>1$, $0<y<1$. The same exact checks give
a strict halving gap above $3.8\cdot10^{-6}$ and
$0.94036870<\lambda_0<0.94036874$.

    python3 checks/check_power_extension.py

The profile and tilt candidates were selected numerically. The
global sign tests and the two violations use rational arithmetic.
