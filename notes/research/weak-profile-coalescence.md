# Physical coalescence of weak Newton-slice profiles

Fix $0<\Lambda<1$. Consider the attained exact-search classes of the
[affine-slice theorem](slice-immediate.md), with positive definite Hessian.
Suppose an initial decrement $0<\lambda\le\Lambda$ has a strict first
comparison gap $\Delta=\delta_1-\delta_0>0$. A closed smooth planar scalar
affine sum can preserve $\lambda$ exactly and preserve any prescribed
fraction of $\Delta$. Moreover the required number of nonquadratic
summands is bounded by a function of $\Lambda$ and $\Delta/\lambda^2$.
The construction uses one additional scalar quadratic with its actual
curvature. This is a physical reduction into the scalar affine-sum class,
including when the starting instance is a matrix or hyperbolic barrier.

More precisely, in the finite-profile comparison let $Q^2$ be the sum
of squared first speeds at most $\eta$. There are explicit constants
$\eta_\Lambda,C_\Lambda>0$ such that, for $0<\eta\le\eta_\Lambda$,
coalescing those terms into one quadratic reduces the gap by at most
$C_\Lambda\eta Q^2$ before smoothing. If the resulting lower bound is
positive, the smoothed gap can be arbitrarily close to it from below.
The number of retained nonquadratic terms is at most
$\lfloor\Lambda^2/\eta^2\rfloor$. Consequently this is a uniform
finite reduction at any fixed strictly positive failure margin. The
bound on the number of terms grows as the margin tends to zero.

## Normalized data and uniform bounds

Use the [two-ray comparison](slice-immediate.md), the
[three-piece replacement](separable-immediate.md), and the
[second-ray multiplier](finite-slice-profiles.md). Each first speed
$u_i$ is nonnegative, with $\sum_i u_i^2=\lambda^2$. Take first time
$t$ and a maximizing second displacement $b$ under the mixed identity
$\sum_i u_i b_i/P_i^2=0$, where $P_i$ is the reciprocal curvature at
$t u_i$. Terms of zero speed can be discarded in this maximization.
Use planar coordinates with start $(0,0)$, first iterate $(t,0)$,
and optimal trial $(t,1)$. The comparison objective is
$$
 f(x,y)=\sum_i[\phi_i(u_ix+b_iy)-u_i(u_ix+b_iy)],
 \quad \phi_i(0)=\phi_i'(0)=0,\quad \phi_i''(0)=1.
$$
Its gap $G=2f(t,0)-f(t,1)-f(0,0)$ is at least $\Delta$.
The reciprocal profiles are positive and 1-Lipschitz on the whole
line with the least-curved exterior extensions.

For explicit constants put
$$
 T=(1-\Lambda)^{-1},\quad P_+=1+T\Lambda,\quad
 C_M=\max(4T,4\Lambda^2T^2),\quad R=1+C_M\Lambda,\quad
 L=R^2,\quad K=2R^3.
$$
First stationarity and $M_i=\phi_i'(t u_i)\ge tu_i/(1+t u_i)$
give $t\le T$ and $\sum_i u_iM_i=\lambda^2$. If $u_i\le1/(2T)$,
the reciprocal on its first segment is at least $1/2$, giving
$M_i\le4T u_i$. Otherwise $u_i M_i\le\Lambda^2$ gives
$M_i\le4\Lambda^2T^2u_i$. On that segment the derivative of the inverse
reciprocal has magnitude bounded by the curvature, so the reciprocal
is at least $1/R$. Its exterior also has this bound. Consequently
$|\phi_i''|\le L$ and $\phi_i''$ is $K$-Lipschitz globally.

The second multiplier $\mu$ lies between the smallest and largest
$(1-M_i/u_i)P_i^2$, the multipliers at which the separate optimizing
second displacements vanish. Thus for $U=1+(1+C_M)P_+^2 L$ the second
positions $z_i=tu_i+b_i$ satisfy $|\phi_i'(z_i)|\le Uu_i$.
For $u_i\le1/(2U)$ the lower scalar derivative bound
$|z_i|/(1+|z_i|)\le|\phi_i'(z_i)|$ gives $|z_i|\le 2Uu_i$.
For the other speeds, the product objective at the maximizing
trial is at most its starting value, and its standard lower model
gives $\omega(\|z\|)\le\Lambda\|z\|$. This also follows by summing
scalar lower models since $\omega(r)/r^2$ decreases. The inequality
$\log(1+r)\le\sqrt r$ follows by differentiation in $\sqrt r$ and
implies $\|z\|\le T^2$. In either case
$$
 |b_i|\le B u_i,\qquad B=T+2UT^2.
$$

## Coalescence and the actual Newton rays

Let $J$ be the weak group with $0<u_i\le\eta$ and
$Q^2=\sum_{i\in J}u_i^2$. When $Q>0$, set
$\beta=\sum_{i\in J}u_i b_i/Q^2$ and replace those terms by
$$
 \tfrac12 Q^2(x+\beta y)^2-Q^2(x+\beta y).
$$
When $Q=0$ skip the replacement. This preserves the initial axial
and mixed Hessian entries and the initial two gradient entries.
Replacing the weak nonlinear terms first by separate quadratics
would yield this new quadratic plus
$\tfrac12y^2(\sum_{i\in J}b_i^2-Q^2\beta^2)\ge0$.
Dropping that nonnegative term can only help at the second trial.
The new plane objective $\widetilde f$ has initial first direction
$(1,0)$ and decrement $\lambda$ whenever its Hessian is positive
definite; positivity is verified below when the gap is positive.

Every replacement error follows from the uniform Taylor bounds
$|\phi_i'(z)-z|\le K z^2/2$ and
$|\phi_i(z)-z^2/2|\le K|z|^3/6$.
At the old time, $|\widetilde f_x(t,0)|\le KT^2\eta Q^2/2$.
The new minimizing time $\widetilde t$ also lies in $(0,T]$ by
the product comparison on the axis, whose curvature there is at
least $\lambda^2/P_+^2$. Hence
$$
 |\widetilde t-t|\le C_t\eta Q^2/\lambda^2,
 \qquad C_t=KT^2P_+^2/2.
$$
At $t$ the mixed Hessian error is at most $KTB\eta Q^2$.
Moving to $\widetilde t$ adds at most $KB\Lambda\lambda^2|\widetilde t-t|$.
Therefore the trial at $(\widetilde t+d,1)$ with
$d=-\widetilde f_{xy}(\widetilde t,0)/\widetilde f_{xx}(\widetilde t,0)$
is mixed-orthogonal with
$$
 |d|\le C_d\eta Q^2/\lambda^2,\qquad
 C_d=P_+^2 KB(T+\Lambda C_t).
$$
All profiles have full real domains. If
$\eta_\Lambda=\min(\Lambda,1/(C_t+C_d))$, the shift of the trial's
$x$ coordinate has magnitude at most one. On that interval
$|\widetilde f_x(x,1)|\le[1+L(T+1+B)]\lambda^2$ by the derivative
bounds and $|\beta|\le B$.

The first value at $t$ changes by at most $KT^3\eta Q^2/6$.
Its further decrease at $\widetilde t$ is at most
$|\widetilde f_x(t,0)|\cdot|\widetilde t-t|$ by the supporting line.
The trial value at $(t,1)$ increases by at most
$K(T+B)^3\eta Q^2/6$, including the discarded nonnegative square.
The last trial shift uses the derivative bound above. It follows that
$2\widetilde f(\widetilde t,0)-\widetilde f(\widetilde t+d,1)$
is at least $G-C_\Lambda\eta Q^2$, with
$$
 C_\Lambda= KT^3/3+KT^2C_t\Lambda+K(T+B)^3/6
              +[1+L(T+1+B)](C_t+C_d).
$$

If the new columns spanned only one direction, their second-to-first
coefficient ratios would all be the same, and $d$ would cancel that
ratio exactly. The trial value would then equal the first-iterate
value, making the gap negative. Thus a positive gap implies rank two
and a positive definite Hessian everywhere. The mixed-orthogonal
trial is a positive-time trial on the second Newton ray: its value
is strictly below the current value, so its directional derivative
at the current point is negative, and the mixed-orthogonal direction
space is one-dimensional. Exact search has a gap at least as large.

Finally cap and smooth the reciprocals as in the three-piece theorem,
keeping their value one at zero and keeping all individual initial
linear terms. This gives a full-domain smooth standard self-concordant
objective with uniformly positive Hessian, compact sublevels, and
attained global and ray minima. The initial decrement is unchanged.
Strictly positive curvature and the opposite signs of the first
axis derivative around its minimum imply convergence of the minimizing
time, mixed trial and gap. Taking $\eta$ small relative to
$\Delta/\lambda^2$ and then smoothing proves the claims. Independent
quadratic variables lift the closed example to higher dimensions.

    python3 checks/check_profile_coalescence.py

## An exact compactification for a positive supremum

Fix the nonzero decrement $\lambda<1$. Take the supremum of the
first comparison gaps over finite affine sums of scalar profiles,
requiring attainment in the original objectives. If it is positive,
then it is attained in the following extended profile family:
a nonincreasing square-summable list of first speeds and one scalar
quadratic. Each nonquadratic profile may use its exact three-piece
reciprocal with the least-curved exterior. This supplies an exact
variational compactification. Its quadratic is the limit of
ordinary curvature contributions.

First use the ray comparison and optimize the second displacement
in every term of a maximizing sequence. The comparison model's
positive gaps are approximable from below by smooth closed finite
objectives at the same decrement by the closing argument. Thus their
supremum equals the starting one. It is finite since all optimized
trial values lie above the product's lower self-concordant model
and the initial decrement is fixed below one.

Order the speeds in each list and pad by zeros. The $i$th speed
is at most $\lambda/\sqrt i$. Extract a diagonal subsequence on
which the first time, every speed and second coefficient, and the
two total Gram sums $\sum_i u_ib_i$ and $\sum_i b_i^2$ converge.
The positive, uniformly bounded-away-from-zero reciprocal functions
are 1-Lipschitz and normalized at zero. They converge along a further
diagonal subsequence on compact intervals for each index. Equivalently,
use their first-segment breakpoint positions and endpoint reciprocal.
An index with zero limiting speed has zero limiting second coefficient.

At every index subtract the full quadratic Taylor term with its
starting tilt. On each compact subset of the plane the remaining
function and its first two derivatives are bounded in absolute value
by a constant times $u_i^3$. The uniform bound follows from $K$,
$|b_i|\le Bu_i$ and the Taylor formulas. The tails of these series
are uniformly summable since
$\sum_{i>N} u_i^3\le\lambda^3/\sqrt{N+1}$. The quadratic terms
converge through the total Gram sums. The limiting plane model
therefore converges in $C^2$ on compact sets, including at the
first iterate and the second trial. The missing Gram matrix is the
limit of positive semidefinite tail Gram matrices as the tail index
increases. Its axial entry $Q^2$ is the lost squared speed. Its
linear part is minus its first column. If $Q=0$, its other entries
also vanish by $|b_i|\le Bu_i$. Otherwise decompose it as in
coalescence into one physical quadratic and a nonnegative square
in the second coordinate. Dropping the latter preserves the first
stationarity, mixed identity and initial decrement, while improving
the trial value.

The resulting objective has rank two since the limiting gap is
positive. It is a finite-valued $C^2$ function on the plane. Each
surviving scalar summand is coercive in its coordinate and bounded
below by $-\omega_*(u_i)$, whose sum is finite. Two independent
forms suffice to give compact sublevels for the sum. The quadratic
has the same property in its own coordinate. The nonquadratic
reciprocals may have slope jumps. The comparison and coalescence
bounds extend to this countable model by absolute convergence
and the same Taylor estimates. Apply them to its tail and then
smooth the finitely many retained profiles. Therefore a limiting
trial cannot have greater gap than the finite-objective supremum.
If its second exact search gave a larger gap, use the exact point
as a new trial. This only multiplies all the second coefficients
by the same finite positive factor, so the bound $|b_i|=O(u_i)$
still holds. The same finite approximation would contradict the
supremum. This proves attainment in the
extended family, with no change to the infimum decrement for a
strict failure.

The exact checker uses two leading logarithms and two weak logarithms.
It tests the rank-one quadratic replacement, brackets both exact
first times, and certifies both positive gaps by feasible trials at
the same initial decrement. This example illustrates the replacement
without improving the sharp two-log upper bound.
