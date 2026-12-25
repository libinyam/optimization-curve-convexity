# Exact line search at an intermediate point

Independent research supplement to [the original comparison](exact-tail.md).
The [certificate](../../checks/check_exact_checkpoint.py) is standalone Python.
It checks finite inequalities by integer or rational arithmetic. No formal
or historical verification status is claimed.

**Theorem.** Under the [Newton hypotheses](README.md), if the Newton
decrement at an iterate is at most $79/100$, every subsequent exact
line-search step, including that iterate's step, at least halves the
objective residual. Consequently the decreases are nonincreasing from
that iterate onward. This also holds without closedness on an existing
trajectory. We do not assert invariance of the decrement interval.

## Why stop partway along a step?

Write $T=79/100$. It suffices to prove that from $\lambda\le T$ one has

$$
r_+\le\delta,\qquad r_+<2\omega(T).
$$

In fact, once the residual is below $2\omega(T)$ it stays below by
monotonicity. Even if a later decrement exceeds $T$, its decrease then
exceeds $\omega(T)$ and so exceeds half its residual. At every index where
the residual is halved one has $\delta_+\le r_+\le\delta$.

For $\lambda\le13/20$, the [earlier theorem](exact-tail.md) already
gives the entire conclusion. A trajectory entering that range needs
no further analysis. For $13/20<\lambda\le T$, use the
[moving frame](damped-sharp.md) and clock $-a$ of the earlier theorem.
The longitudinal component $a$ decreases from $\lambda$ to zero and
$z$ is the norm of the transverse component. Stop at $a=1/2$. Denote by
$D$ the decrease so far and by $E$ that still to come. The scalar estimate
for the remaining ray gives $E\ge\omega(1/2)$ since the derivative in
its unit direction is $-1/2$ and its minimum is attained. Also

$$
 D\ge\int_{1/2}^{\lambda}\frac{x}{1+x}\,dx
 > \omega(13/20)-\omega(1/2)>0.054.
$$

At this point the residual is bounded above by
$R(z)=\omega_*(\sqrt{1/4+z^2})$ whenever the argument is below one.
We will show

$$
 R(z)\le D+2\omega(1/2),\qquad
 R(z)<\omega(1/2)+2\omega(T).
$$

Subtracting $E$ proves the two desired bounds, since $\delta=D+E$.
This saves the cost of estimating the entire transverse growth to the end
of the step.

## Transporting affine bounds on the decrease

Primes denote derivatives in the clock $-a$. For $A>0$ and $r=0$ or $1$,
a sufficient test for $A z'-r D'\le p$ is

$$
 (1-a)p+ra\ge Az,\qquad
 p+ra\ge\big\|(2Aa,Az-ap)\big\|_2. \tag{1}
$$

This is (E1) by scaling, also valid for signed $p$. Indeed the first
inequality treats $M=-I$, the second treats trace-zero reflections and
implies $p+ra\ge -Az-ap$ for $M=I$. Convex combinations give the
general case. At zeros of $z$ its derivative vanishes almost everywhere,
and the same test suffices.

On the mesh $1/5000$ from $a=T$ down to $1/2$ take continuous piecewise
affine $Z,A,B$. Start $Z=B=0$. For $Z$ enforce (1) with $A=1,r=0$,
$z=Z,p=Z'$, at both ends of each cell. Convexity gives the test throughout.
The nonnegative slopes and the scalar comparison in the earlier theorem
give $z\le Z$, including starts below $T$.

For each of three choices $A(T)=0.7,1,1.4$, require $A>0$, $B'\ge0$
and (1) for $r=1$, $p=B'-A'z$ throughout $0\le z\le Z$.
This gives $(Az-D)'\le B'$ and hence $D\ge Az-B$, since $z=D=0$
at the actual start and $B\ge0$ there. On each mesh cell use the box
whose coordinates are the endpoint ranges of $a,A$ and the range
$[0,\max Z]$ on that cell for $z$. All quantities entering the linear
and second-order cone constraints are affine separately in each box
coordinate, so testing the eight vertices suffices by convexity.
The slopes are found by numerical trial, then checked independently
by clearing denominators in (1). Trial accuracy is irrelevant to acceptance.

The script prints the exact endpoint values, with $Z=0.4499847369$.
Set $H(z)=\max(0.054,\max_i (A_i z-B_i))$ using the three terminal
pairs. It checks

$$
 R(z)<H(z)+0.189\quad(0\le z\le Z),\qquad
 R(Z)<0.0945+2(0.207).
$$

The first check needs only the endpoints and pairwise intersections
of the four lines since $R$ is convex. The second uses monotonicity.
For $R(z)<h$ the check rounds the square root up to $v<1$, then uses
$(1-v)\sum_{j=0}^{18}(v+h)^j/j!>1$. The same exponential lower
polynomial verifies the scalar constants, including
$\omega(1/2)>0.0945$ and $\omega(T)>0.207$. This proves the theorem.

Reproduce from the repository root with Python 3 and assertions enabled.

    python3 checks/check_exact_checkpoint.py
