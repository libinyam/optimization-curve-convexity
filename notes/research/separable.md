# Sharp residual halving for affinely separable exact Newton search

This independent proof concerns a subclass of the [Newton assumptions](README.md).
Assume $f$ becomes a sum of univariate functions in some invertible
affine coordinates. The domain can be an open convex restriction provided
that the minimum and the searches under discussion are attained. Work in
dimension at least two. In dimension one the first search terminates.

**Theorem.** The best universal threshold $\tau$ for the assertion

$$
 \lambda_N\le\tau\quad\Longrightarrow\quad
 r_{k+1}\le r_k/2\quad(k\ge N)
$$

satisfies $0.94823090<\tau<0.94823092$. It is the same in every
dimension at least two, with or without the additional closedness
assumption. An exact definition by a unique scalar crossing is given
below. Consequently $\lambda_N\le\tau$ suffices for a convex tail.
This is sharp for residual halving. Sharpness for monotonicity of
decreases is a separate question.

In particular the [open example](radial.md) with failure below
$0.867503$ cannot be affinely separable. The infimum of decrements admitting
a failure in the attained-trajectory class is strictly smaller than the
corresponding infimum for affine sums of scalar functions.

## Scalar comparisons

By affine invariance and coordinate reflections the current point is
zero, the Hessian is the identity and the gradient components are $-p_i$
with $p_i\ge0$. Then $\sum_i p_i^2=\lambda^2$. Zero coordinates stay at
their minima for this step and are omitted. Write the scalar minimizer as
$\ell p$ in each coordinate, suppressing the index. It is an interior
minimum because the full minimum is attained. Define $D(s)$ as the
scalar decrease at coordinate $sp$, with $r=D(\ell)$. Every **common**
trial time gives a lower bound on the actual decrease by summation.

A trial is used only if $s\le\ell$ or $sp<1$. In the latter case one
can extend the scalar function along the trial if needed. Indeed the
inverse square root of its second derivative is 1-Lipschitz and at least
$1-u$ at coordinate $u\in[0,sp]$. At a premature right endpoint extend
it by its positive limit and integrate twice. The extension is convex and
agrees with the original function. The attained exact step is stationary
in the original open domain and therefore minimizes the extended sum on
the trial segment and the segment to that step. This uses no feasibility
claim for a point outside the original domain.

For $k=1,2$ put

$$
 A_k(p,s)=\omega_*(p)+k[\omega(sp)-sp^2],\qquad
 B_k(p,s)=\omega(p)+k[\omega_*(sp)-sp^2].
$$

Use $A_k$ only for $p<1$, $B_k$ only for $sp<1$. The residual
at the trial has the following upper bounds.

* If $\ell\ge ks$, then $r-kD(s)\le A_k(p,s)$.
* If $\ell\le s$, then $r-kD(s)\le B_k(p,s)$.
* For $k=2,\ s\le\ell\le2s$, one has $r-2D(s)\le0$.
* If $s\ge1$ and $sp<1$ then $r-kD(s)\le B_k(p,s)$ in **all** cases.

To prove these claims, write $H$ for scalar curvature, with
$(1+u)^{-2}\le H(u)$ and $H(u)\le(1-u)^{-2}$ for $u<1$.
The integral coefficient of $H(u)$ in $r-kD(s)$ is

$$
 k(sp-u)_+-(\ell p-u)_+ .
$$

It is nonpositive in the first case, nonnegative in the second. Plug in
the corresponding extremal curvature, then upper bound its decrease at
$\ell$ by its scalar maximum. The third claim follows from concavity
of the scalar decrease. For the last claim let $J=\omega_*-\omega$,
increasing on $[0,1)$. We have $A_k-B_k=J(p)-kJ(sp)\le0$. In the only
remaining case $k=2,\ s<\ell<2s$, the coefficient is positive precisely
up to $v=(2s-\ell)p$, where it equals $v-u$. Use lower curvature
everywhere and add the upper-curvature correction $J(v)$. The result
is at most $A_2+J(v)\le B_2$.

In what follows $A=A_2$, $B=B_2$. We use three elementary shape facts.

1. Both $A/p^2$ and $B/p^2$ are convex in $p$ on their intervals by
   $\omega(z)/z^2=\int_0^1 u/(1+uz)\,du$. The value at zero is
   $1/2-2s+s^2$.
2. For $s\ge1$, $B_k$ has nonnegative power series coefficients
   from degree three onward. Those of degree $j\ge3$ are
   $((-1)^j+ks^j)/j$ and the quadratic coefficient is nonnegative
   for $k=1$ but may be negative for $k=2$. In particular, regardless
   of the quadratic coefficient, $B_k/p^2$ is nondecreasing and $B_k$
   is convex as a function of $p^2$. Therefore the sum over coordinates
   of squared norm $q^2$ is at most $B_k(q,s)$. Also $B_k(q,s)$
   increases with $s\ge1$ by differentiation.
3. For $p\ge3/4$, $1\le s\le 7/2$, $A_k$ is convex in $p^2$.
   Differentiation reduces this to
   $(1+sp)^2\ge k s^3(1-p)^2$, immediate since
   $(1+3s/4)^2/s^3$ decreases on this interval.

## The scalar crossing

Let $L=0.94823090$, $H_0=0.94823092$, $I=[0.875,0.884]$.
For $\rho\in[L,H_0]$, $p\in I$, put $q=\sqrt{\rho^2-p^2}$ and

$$
 F=A(p,s)+B(q,s),\qquad
 G(p^2,\rho^2)=\min_{0\le s<1/q}F.
$$

The minimizer is unique since $F$ is strictly convex in $s$.
It solves

$$
 p^2\left(\frac{s}{1+sp}-1\right)+
 q^2\left(\frac{s}{1-sq}-1\right)=0.
$$

The following strict inequalities are verified by the
[rational script](../../checks/check_separable.py). Details of the
finite tests are given below. Throughout this rectangle the minimizer
has $s>1$ and $0<B(q,s)<P(p)$, where
$P(v)=2\log(1+v)-\log(1+2v)$ increases for $v>0$.
Writing $x=p^2,\ y=\rho^2$, one has $G_y>0$, $G_{xx}<-1$ and
$G_x$ is positive at the left and negative at the right endpoint of
the $x$ range. Thus there is a unique interior maximum in $x$.
Its value is negative at $\rho=L$ and positive at $\rho=H_0$.
Define $\tau$ by the unique zero of this maximum.

This already gives the necessary side. For every $\tau<\rho\le H_0$
take the maximizing $p$ and use $x-\log x+y-\log y$ from $(1-p,1+q)$.
The coordinate curvatures in normalized variables are exactly the lower
and upper models, respectively. Hence $r_0-2\delta_0=G(p^2,\rho^2)>0$.
Adding independent quadratic coordinates at zero preserves the example.

## Sufficiency for one step

Suppose $\lambda\le\tau$. If every $p_i\le0.75$, use $s=0.85$.
Both $A,B$ are nonpositive by the endpoint tests below, hence the
residual is halved. Otherwise let $p>0.75$ be the largest coordinate
and $q$ the Euclidean norm of all others. Then $q<0.581$.
In this paragraph $\ell$ refers to the largest coordinate.

* If $\ell\le1.4$ take $s=0.7$. For the largest coordinate use $B$
  or the middle case above. For the others both $A,B$ are nonpositive.
* If $1.4\le\ell\le2$ take $s=1$. Lower curvature gives
  $\ell D(1)-D(\ell)\ge\omega(\ell p)-\ell\omega(p)>0.03$.
  Indeed the integral coefficient is nonnegative, and the bound
  increases in $\ell,p$. Since $D(1)\ge0$ the largest coordinate
  contributes less than $-0.03$. The others contribute at most
  $B(q,1)<0.03$ by convexity in $q^2$.

For $\ell\ge2$ we use the following comparison property. There exists
$s\ge1$ with $sq<1$ such that

$$
 A(p,s)+B(q,s)\le0,\qquad B(q,s)<P(p). \tag{S}
$$

Outside $I$ this follows from the endpoint checks below with
$q_0=\sqrt{H_0^2-p^2}$, replacing $B(q,s)$ by
$\max(0,B(q_0,s))$. Inside $I$ take the minimizer defining $G$ at
$\rho=\max(L,\lambda)$. The definition of $\tau$ and positivity of $B$
there give (S), again using convexity in $q^2$.

If $\ell\ge2s$, use this trial time directly. If $2\le\ell<2s$ take
$s'=\ell/2$ instead. The first comparison, before maximizing the scalar
model in $\ell$, gives a contribution at most
$2\omega(s'p)-\omega(2s'p)=-P(s'p)\le-P(p)$. For the remaining
coordinates $B(q,s')\le B(q,s)$. This proves residual halving.

## Why the guarantee persists

First $r_+\le0.8$ after the step just analyzed. If every $p_i\le0.75$,
$r\le\lambda^2\omega_*(0.75)/0.75^2<1.6$ suffices. Otherwise use
the largest coordinate and the other norm $q$ as above. If $\ell\le1$,
$r\le p^2+\omega_*(q)<1.6$ by the tangent at the start. For $\ell>1$
the finite comparisons below give $1\le s\le3.5$ with
$A_1(p,s)+B_1(q,s)<0.8$ and $sq<1$. Use the trial $\min(s,\ell)$.
When truncated, the largest coordinate has zero remaining residual,
and $A_1(p,s)\ge0$ as the residual of the lower model.

Second, **any** separable point with $r\le0.8$ admits residual halving.
Suppose otherwise. We need only consider $\lambda>\tau>0.948$.
Then $\omega(\lambda)\le\delta<0.4$ implies $\lambda<1.18$.
For a trial time with $sp_i<1$ for every coordinate, a scalar positive
contribution $r_i>2D_i(s)$ is necessary. In the cases below that
coordinate has $\ell_i>2s$. With $t=sp_i$, $D=D_i(s)$, let $b$ be its
remaining scalar decrement. The residual comparison gives
$b\ge\omega_*^{-1}(D)$, even if $b\ge1$. Lower curvature, integrated
backwards from the derivative at $t$, gives

$$
 D\ge \log(1+t)-(1-b)t/(1+t).
$$

Indeed the final negative derivative has magnitude at least $b/(1+t)$,
and the other integral is $\int_0^t u(1+u)^{-2}du$. To prove $D>h>0$
it therefore suffices to find $0<v<1$ with
$\omega_*(v)<h$ and $\log(1+t)-(1-v)t/(1+t)>h$.
The right side with $b=\omega_*^{-1}(D)$ minus $D$ is concave on
$[0,h]$ and positive at both endpoints.

If some coordinate $p_j>0.85$ has $\ell_j<0.8$, use $s=0.65$.
The endpoint tests force a different positive contributor $p_i>0.66$
with $\ell_i>2s$. The preceding test gives $D_i(s)>0.20$. The other
coordinates have norm $0.85<q<0.98$, so their total decrease is at
least $sq^2-\omega_*(sq)>0.20$ by the scalar estimates and convexity
of $\omega_*(s\sqrt{x})$ in $x$. This contradicts $\delta<0.4$.

Otherwise use $s=0.8$. A positive contributor must have $p_i>0.75$,
$\ell_i>2s$, since $B$ is needed only for $p_i\le0.85$.
For the other coordinates
$\max(0,0.948^2-p_i^2)\le q^2\le1.18^2-p_i^2$.
The same two estimates give $D_i(s)+sq^2-\omega_*(sq)>0.4$ throughout,
as checked below. This final contradiction proves the persistence claim.
Induct and use $\delta_{k+1}\le r_{k+1}\le\delta_k$.

## Reproducible finite checks

Run from the repository root with Python 3 and assertions enabled.

    python3 checks/check_separable.py

All inequalities are checked with rational intervals. Square roots
are enclosed by integer square roots. Logarithms are reduced to $[1,2]$
by powers of two and bounded by the odd series for twice the inverse
hyperbolic tangent with a geometric tail.

* The endpoint tests use the triples $(s,p_A,p_B)$ equal to
  $(0.85,0.75,0.75)$, $(0.7,0.59,H_0)$, $(0.65,0.66,1.18)$
  and $(0.8,0.75,0.85)$. Each gives nonpositive $A,B$ up to its
  respective endpoint by normalized convexity.
* For (S) outside $I$ the two outer intervals are bisected adaptively.
  A single proposed rational $s$ works on each accepted interval.
  Check $A$ and $A+B$ at the endpoints by convexity in $p^2$,
  and $B<P(p)$ by the largest $q_0$ and smallest $p$, using also
  $B(0,s)=0$. The trial for $r_+$ uses seven intervals in the same way.
* The critical rectangle uses 80 equal intervals of $p$. Enclose the
  minimizing $s$ by checking derivative signs. Then
  $G_y=F_y,\ G_x=F_x,\ G_{xx}=F_{xx}-F_{xs}^2/F_{ss}$.
  At $x_0=0.87917265^2$ the upper bound on the maximum at $L$ is
  $G(x_0,L^2)+G_x(x_0,L^2)^2/2$ by the second derivative test.
  At $H_0$ the value at $x_0$ alone is positive.
* In the last low-residual case split $[0.75,1.18]$ into 100 equal
  intervals. The lower bound on $D_i$ uses the smallest $p_i$ in
  each interval. The lower bound for the remaining decrease uses
  both endpoints of the enclosing $q^2$ interval by concavity.
