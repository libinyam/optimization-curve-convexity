# A single scalar equation for the optimal second slice

Consider an immediate exact-search comparison in the affine-sum classes
of [the monotonicity theorem](slice-immediate.md), at fixed $\lambda<1$.
At a strict failure the two Newton displacement vectors are independent.
Otherwise first-search stationarity would make the second direction
stationary. Use planar affine coordinates $X_0=(0,0)$, $X_1=(1,0)$,
and the second trial at $(1,1)$. The two-ray majorization and
[three-piece comparison](separable-immediate.md) reduce the problem
to finitely many scalar profiles with prescribed first lengths $a_i$,
initial reciprocal one, terminal reciprocal $P_i$, and curvature
mass $M_i$. Include the least-curvature exterior rays before capping
and smoothing. Two nonnegative lengths select each three-piece
interior profile with slopes $-1,+1,-1$. A term with $a_i=0$
can be dropped from worst-case optimization: its linear contribution
to either loss and to the orthogonality is zero, and its nonlinear
second remainder is nonnegative.

## Affine normalization and optimizing over the second forms

Write $\phi_i(0)=\phi_i'(0)=0$, $S=\sum_i a_i^2$, and define
$$
 s=\frac{\sum_i a_i M_i}{S},\qquad r_i=M_i-s a_i,\qquad
 h_i=\frac{a_i}{P_i^2}.
$$
For second coefficients $b_i$ the objective on the plane is
$$
 f(x,y)=\sum_i\big[
  \phi_i(a_i x+b_i y)-s a_i(a_i x+b_i y)\big].                \tag{1}
$$
The initial Newton direction is $(s,0)$, its decrement is $s\sqrt S$,
and $X_1=(1,0)$ is stationary along the first ray. The first decrease
is $q=sS-\sum_i\phi_i(a_i)$. The second direction is vertical
and oriented towards positive $y$ if $h^\top b=0$ and $r^\top b<0$.
Conversely these are the mixed Hessian identity and descent condition
for a nonstationary second search on this chart.

At fixed first profiles let
$$
 L_i(z)=\phi_i(a_i+z)-\phi_i(a_i)-M_i z.
$$
The best possible second trial decrease over choices of the affine
coefficients is the strictly concave maximization
$$
 \max_{h^\top b=0} \big[-r^\top b-\textstyle\sum_i L_i(b_i)\big]
 =\min_\mu\textstyle\sum_i L_i^*(-r_i-\mu h_i).                 \tag{2}
$$
There is no need to retain the second coefficients as independent
optimization variables. Take the unique root of
$$
 \sum_i h_i\big[(\phi_i')^{-1}(s a_i-\mu h_i)-a_i\big]=0 .       \tag{3}
$$
The derivative of $\phi_i$ ranges from $-1$ to $M_i+1/P_i$;
the latter is at least one. Since $s a_i\le\lambda<1$,
$\mu=0$ is inside each scalar interval for (3). The common
open interval is nonempty. The left side is strictly decreasing,
tending to $+\infty$ at its left end and to $-\infty$ at its
right end. At either boundary at least one scalar inverse diverges
and none diverges with the opposite sign. The resulting coefficients
attain the constrained maximum; the first-order condition gives
Fenchel equality in (2).

If the decrease in (2) is positive, then $r^\top b<0$ since
$L_i\ge0$. Moreover $(a_i)_i$ and $(b_i)_i$ are independent:
a multiple of $(a_i)_i$ in the hyperplane $h^\top b=0$ must
be zero. Thus (1) has positive definite Hessian on the plane.
Any strict gap above $q$ then gives a closed smooth example by
capping and smoothing as in the three-piece theorem. At the
same initial decrement the gap converges to the profile
gap, regardless of a small change in either minimizing time.
Together with the comparison, this gives an exact variational
description of the infimum decrement for an immediate failure
among arbitrary finite affine sums. It also gives that same
infimum for the larger class allowing matrix and hyperbolic
summands, by their two-ray majorization. The reduction fixes
the number of continuous parameters per summand; it does
not bound the number of summands in a minimizer.

## Rational evaluation and a closed example with three forms

On any affine reciprocal piece, starting at scalar coordinate $u$
with reciprocal $P$ and derivative $g$, the derivative at
displacement $\xi$ is $g+\xi/[P(P+\sigma\xi)]$ with slope
$\sigma=\pm1$. A derivative difference $e$ in that piece
therefore gives $\xi=e P^2/(1-\sigma P e)$. At rational first
profiles all derivative breakpoints and their multipliers are
rational. Between them (3) is rational, and positive
denominators can be cleared to give a polynomial of degree at
most the number of summands. Bracketing the unique root also
gives a finite exact witness: round the multiplier and adjust
one coefficient to satisfy the mixed equation exactly.

For a closed three-log example use signs $(+1,-1,+1)$ and
$$
 (a_1,a_2,a_3)=(1.3649909443816,\ 0.5372934451057,\ 0.0001).
$$
Take the profiles to have constant slope equal to their sign
through the first segment. The test constructs its rational second
trial as above. The analytic objective realizing those trial data
is (1) with $\phi_i(u)=\sigma_i u-\log(1+\sigma_i u)$ on the
intersection of the three positive affine slack domains. The
three forms in the checker are pairwise nonparallel. The
primal objective is closed and coercive on its domain:
each tilted scalar term grows at its finite boundary and on its
infinite ray because $s a_i<1$. The affine map has rank two.
Thus every sublevel is compact and the global and ray minima
exist. The exact arithmetic gives
$$
 0.96236955<\lambda_0<0.96236956,\qquad
 \delta_1-\delta_0>7.9\cdot10^{-8}.
$$
This is a closed example in the scalar-affine and diagonal
matrix-log classes. It does not improve the better general
closed-class obstruction. The search over three unrestricted
profile terms approximately returned a two-log configuration;
that numerical outcome gives no restriction on the optimum.

    python3 checks/check_slice_profiles.py
