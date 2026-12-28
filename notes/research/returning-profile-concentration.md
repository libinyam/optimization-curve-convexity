# Concentrating all returning profiles in the scalar dual

Use the [two multipliers](profile-fenchel-elimination.md) for the
first and mixed second stationarity equalities. Fix first rate
$0<s\le1$, the first-mass multiplier $\gamma\le0$, and the
mixed multiplier $\mu\ge0$. Write $a$ for a first length,
$P$ for its reciprocal endpoint, and $y$ for its second trial
coordinate. The scalar dual summand is
$$
 E(a,\phi,y)=2\phi(a)-\phi(y)+sa(y-2a)
          -\gamma a(M-sa)-\mu a(y-a)/P^2.
$$

## Pointwise shape comparison

On $[0,a]$ the curvature weight in this expression is
$W(x)=(2-\gamma)a-2x-(y-x)_+$. If $y\le a$, then
$W(x)\ge0$. For $a<1$, the descending logarithmic reciprocal
$p(x)=1-x$ maximizes this curvature contribution, since every
admissible $p$ has $p(x)\ge1-x$. It also maximizes the positive
mixed contribution $\mu a(a-y)/P^2$. If $y<0$, the optimal
left exterior is already the same reciprocal. Thus the descending
logarithm gives the sharp per-coordinate upper bound for all
returning trials. Its first profile is unique at equality because
$W(x)>0$ in the interior, even when $\gamma=0$.

For the opposite regime $y\ge\max(a,(2-\gamma)a)$, the curvature
weight is nonpositive on the first segment and on the right
exterior. The ascending logarithmic reciprocal $p(x)=1+x$
maximizes the same expression, including the mixed term because
now $y-a\ge0$. This is a separate long-forward comparison.
Each pure logarithmic profile is an upper comparator even if a
supplementary mass constraint rules out that particular profile.

## Uniform return test and concentration

Let $A\in(0,1)$ be the square root of the sum of squared first
lengths in a group of profiles. Suppose
$$
 s-\frac{\mu}{(1+A)^2}\le\frac{1}{1+A},
 \qquad \alpha_A=A\left(s-\frac{\mu}{(1-A)^2}\right)>-1.       \tag{1}
$$
Every length in the group is at most $A$. Its optimal effective
second gradient is $\alpha=sa-\mu a/P^2$. The first inequality
in (1), which is hardest at $a=A$, implies
$$
 \alpha\le a\left(s-\frac{\mu}{(1+a)^2}\right)
          \le\frac{a}{1+a}\le M.
$$
The uncapped dual maximizer therefore returns to $y\le a$.
It is finite: $\alpha\ge a(s-\mu/(1-a)^2)>-1$ by concavity
of the last expression as a function of $a$ on $[0,A]$ and the
second condition in (1). These facts apply without capping the
second coordinate. Any capped maximum is bounded above by the
same uncapped returning comparison.

For the pure negative logarithm, $P=1-a$ and $M=a/(1-a)$. Its
Fenchel maximum is $\omega(a k)$, where
$c=\mu/(1-a)^2$ and $k=s-c$.
Thus $E\le a^2F(a)$ with
$$
 F(a)=2I(-a)-(2-\gamma)s-\frac{\gamma}{1-a}+c+k^2 I(ak),
 \qquad I(z)=\int_0^1\frac{1-r}{(1+rz)^2}\,dr.
$$
This sharp normalized payoff is strictly increasing. Holding $c$
fixed, the derivative of $2I(-a)+k^2I(ak)$ is
$-2I'(-a)+k^3I'(ak)>0$. If $k\le0$ the second term is nonnegative.
If $0<k\le1$ this follows from $I'$ increasing and negative,
with $ak\ge-a$. The other $a$-dependent term $-\gamma/(1-a)$
is nondecreasing. At fixed $a$, the derivative of
$c+\omega(a(s-c))/a^2$ in $c$ is
$$
 1-\frac{k}{1+ak}=\frac{1-(1-a)k}{1+ak}>0,
$$
using $s\le1$, $a>0$, and $\alpha>-1$. Consequently the increase
of $c(a)$ preserves strict monotonicity.
For the entire group this gives the joint bound
$$
 \sum_i E(a_i,\phi_i,y_i)\le\sum_i a_i^2F(a_i)\le A^2F(A).
$$
In the scalar dual this is attained by concentrating the group
in one actual unit-weight descending logarithm. If two group
speeds are positive the final inequality is strict. This is a
statement about a dual upper bound: the individual maximizing
trial and mass data are not required to satisfy the two global
stationarity equations.

Thus for rate and multipliers satisfying (1) with the companion
norm $A$, the full arbitrary-size affine-sum upper bound reduces
to the largest term and one exact scalar formula. In the remaining
largest-term objective the previous quintic reduction applies;
its long-forward region is an ascending logarithm by the first
comparison above. The intermediate forward region and the choice
of multipliers over the entire state space remain to be controlled.

## Allowing a small positive first-mass multiplier

The same concentration holds for $\gamma>0$ if, in addition to
(1),
$$
 \gamma\le\frac{1-A}{3},\qquad
 \frac{\gamma^2}{2}\le\mu(1-r),\qquad
 r=\frac{k_+}{1-Ak_+},\quad
 k_+=\max\{0,s-\mu/(1+A)^2\} .
$$
In fact (1) implies $r\le1$. A positive maximizing $y$ has
$\alpha=\phi'(y)\ge y/(1+y)$, so $y/a\le r$ by the same upper
bound on $\alpha/a$. A nonpositive maximizing $y$ also satisfies
this bound. The possible negative part of $W$ has integral at
most $\gamma^2 a^2/2$, by $W(x)\ge a-x-\gamma a$.
Set $d=P-(1-a)$. On the first segment the actual reciprocal
is between $1-x$ and $1-x+d$. The curvature deficit from the
descending logarithm is at most
$(1-a)^{-2}-P^{-2}$ pointwise, since
$(1-x)^{-2}-(1-x+d)^{-2}$ increases in $x$.
The change of mixed term in favor of the logarithm is
$\mu a(a-y)[(1-a)^{-2}-P^{-2}]$. It pays for the adverse part
of the curvature integral by the displayed condition.

For concentration, the possible loss in the derivative of
$-\gamma/(1-a)$ is $\gamma/(1-a)^2$. In the preceding proof,
$-2I'(-a)+k^3I'(ak)\ge -I'(-a)\ge1/[3(1-a)]$, using the
power series $-I'(-a)=\sum_{j\ge1} j a^{j-1}/(j+2)$.
The condition $\gamma\le(1-A)/3$ absorbs this loss, with a
strict derivative in the interior of the interval. The group's
return and strict concentration therefore hold for this
additional range of multipliers.

    python3 checks/check_profile_fenchel_elimination.py
