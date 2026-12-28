# Finite moments for the slice relaxation

The [scalar multiplier reduction](finite-slice-profiles.md) eliminates the
second forms for a fixed list of profiles. The following relaxation also
eliminates the number of profiles. The relaxed weights need not define a
standard self-concordant objective.

## Three supported profiles in the relaxation

Fix a common first time $t>0$ and a decrement $\lambda<1$. An
individual profile has first speed $p>0$, first length $a=tp$,
terminal reciprocal $P$, mass $M=\phi'(a)$, and a second trial
displacement $b$. Its normalized stationarity and gap data are
$$
 X=\frac{p(M-p)}{p^2},\qquad
 Y=\frac{p b/P^2}{p^2},\qquad
 Z=\frac{2\phi(a)-\phi(a+b)+p(b-a)}{p^2}.
$$
The last entry is the contribution to the increase in decreases
at the second trial. For actual profiles the weights
$\nu_i=p_i^2/\lambda^2$ satisfy
$$
 \sum\nu_i=1,\qquad \sum\nu_i X_i=\sum\nu_i Y_i=0,\qquad
 \lambda^2\sum\nu_i Z_i=\delta_{\rm trial}-\delta_0.
$$
If one allows independent nonnegative weights, a feasible finite
list can be compressed to at most **three** of its profiles
without decreasing its gap. Maximize $\sum\nu_i Z_i$ over the
weights of this finite list, keeping the three equalities.
The feasible set is a compact polytope. An extreme optimizer
has at most three positive weights, by linear dependence of
the columns $(1,X_i,Y_i)^\top$. The same argument works if a
distinguished largest term must keep its weight exactly:
then retain it and at most three other terms. If the precise
gap rather than a lower bound on it must be retained, adding
the fourth equality gives at most four supported terms.

Each new weight amounts to multiplying a summand by
$\nu'_i\lambda^2/p_i^2$. Multiplication by a factor at least one
preserves standard self-concordance. Hence a compression that
meets all those lower weight bounds is legal. In particular,
a group of total squared speed $Q^2$ replaced by one profile
of speed at most $Q$ has a legal overall scalar factor, provided
the two moment constraints and the required gap are actually
met. The linear-programming argument does not supply such a
one-profile replacement.

In fact coefficient bounds at one fail for generic conic lists.
Consider the columns
$(1,0,0,0),(1,1,0,0),(1,0,2,0),(1,1,-1,0),(1,0,0,1)$.
Their rank is four and the only relation is proportional to
$(1,2,-1,-2,0)$. To keep the sum of the five columns with
nonnegative weights requires weights
$(1+v,1+2v,1-v,1-2v,1)$ with $|v|\le1/2$. Dropping any
column requires an endpoint, at which some coefficient is
$1/2$. This abstract example is a statement about the algebraic
compression. The following actual-profile example shows why the
issue matters for the threshold.

## The unrestricted weight relaxation already fails at 0.9

Use two logarithmic profiles with slopes $(+1,-1)$ and first
lengths $(1.36499651672,0.53729379908)$. Compute the orthogonal
second trial by the same rational multiplier bracketing rule
as in the [three-log example](finite-slice-profiles.md). Both
initial scalar speeds are below $0.9$, and the unscaled initial
decrement is above $0.9$. Let
$\theta=0.9^2/\lambda_{\rm unscaled}^2$. The weighted objective
with both coefficients equal to $\theta<1$ has unchanged
Newton directions and line searches. Its apparent decrement
is exactly $0.9$, and the rational decrease gap is greater
than $10^{-6}$. Thus even imposing the physical per-profile cap
$p_i\le\lambda$ does not make this free-weight relaxation
strong enough to recover the known $0.95$ monotonicity result.

This two-log objective has two independent affine forms.
In a direction that moves only one form, its normalized cubic
ratio on the scaled objective is $\theta^{-1/2}>1$.
It is consequently a counterexample to the relaxation only.
Keeping the largest term's true weight is one way of excluding
this specific example.

## A compact normalized search for the relaxation

Fix an upper decrement $\Lambda<1$. One may restrict the profile
parameters to compact ranges for any actual candidate after
optimizing the second trial. This makes scalar moment searches
on the relaxation well defined even as individual speeds tend to
zero. Here are bounds that do not depend on the number of terms.

The first stationary time satisfies $t\le T_\Lambda=1/(1-\Lambda)$,
since $\sum p_iM_i=\lambda^2$ and
$M_i\ge tp_i/(1+tp_i)$. For $p_i\le1/(2T_\Lambda)$, the
reciprocal on the first segment is at least $1/2$, and
$M_i/p_i\le4T_\Lambda$. For larger $p_i$, stationarity and
nonnegative masses give $M_i/p_i\le4\Lambda^2T_\Lambda^2$.
Also $1/P_i(u)\le1+M_i$ everywhere on the first segment,
by integration of $|P_i'|\le1$. Together these give a
uniform positive lower reciprocal on all the first segments.

Use the multiplier equation in the normalized-speed coordinates.
The scalar derivative at its chosen trial equals
$p_i-\mu p_i/P_i^2$. The optimizing $\mu$ lies between the
smallest and largest individual multipliers for which $b_i=0$,
which are $(1-M_i/p_i)P_i^2$. These are uniformly bounded in
magnitude by a constant $C_\Lambda$, using the two mass-ratio
bounds and $P_i\le1+T_\Lambda\Lambda$. If $p_i$ is small enough
that $P_i\ge1/2$ and $(1+4C_\Lambda)p_i\le1/2$, its trial
coordinate has absolute value at most
$2(1+4C_\Lambda)p_i$. This follows by inverting the lower
scalar derivative bound $|u|/(1+|u|)$.

For the remaining speeds, the whole trial vector $u$ has
$\|u\|\le(1-\Lambda)^{-2}$. Indeed its value in the ambient
product is at most its initial value, whereas the lower
self-concordant model gives $\omega(\|u\|)\le\Lambda\|u\|$.
Use $\log(1+z)\le\sqrt z$ for $z\ge0$. Thus $b_i/p_i$ is
uniformly bounded also for the remaining speeds. The two
interior breakpoints may be encoded by the fractions of the
first segment spent at each exterior slope.

With $b_i=p_i\xi_i$ the normalized data have a continuous
extension at $p_i=0$ on bounded $t,\xi_i$ ranges. The scalar
reciprocal tends uniformly to one on the coordinate intervals
of length $O(p_i)$, and the limiting atom is
$$
 \left(t-1,\ \xi_i,\
   - (t-1)\xi_i-\xi_i^2/2-t+t^2/2\right).
$$
This extension just supplies a compact upper-bound domain.
It does not assert realization of a zero-speed profile with
positive normalized weight.

    python3 checks/check_weighted_profiles.py
