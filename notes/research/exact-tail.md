# Tail convexity

The stronger [4/5 tail guarantee](exact-transport.md) and [nonseparable witness](exact-witness.md) build on the estimates here.

Independent research proof · [Assumptions and index](README.md) · [Paper](../../paper/main.pdf) · [Source](../../paper/exact-tail.tex)

This proof uses the [moving frame](damped-sharp.md) below. The [common estimate](#a-common-comparison-on-existing-trajectories) uses only scalar inequalities.

## A common comparison on existing trajectories.

Here and in the subsequent bounds one may drop closedness if every step under discussion exists (in particular, exact minima are attained). Indeed, for a feasible segment and $`\psi(t)=f(x+tv)`$, $`|(\psi''^{-1/2})'|\le1`$ for $`v\ne0`$. Integrating the ensuing Hessian bounds gives

$$
 \omega(\|v\|_x)\le f(x+v)-f(x)-\nabla f(x)^\top v
 \le\omega_*(\|v\|_x),
$$

with the upper estimate used only for $`\|v\|_x<1`$. Using the lower estimate towards the minimizer and maximizing $`\lambda u-\omega(u)`$ over $`u\ge0`$ gives $`r(x)\le\omega_*(\lambda)`$ when $`\lambda<1`$.

For a nonzero Newton direction $`d`$, at every feasible $`0\le t<1/(1+\lambda)`$ one has

$$
 \frac{d}{dt}f(x+td)
 \le-\lambda^2+\frac{t\lambda^2}{1-t\lambda}<0 .
$$

An attained exact minimizer is interior and occurs no earlier than the damped point, so this point is feasible also in the open-domain case. At the damped point the preceding upper estimate gives, for either rule, $`\delta\ge\omega(\lambda)`$ and hence $`r\ge\omega(\lambda)`$. The zero direction yields a stationary trajectory.

Let $`c_0`$ be the unique root in $`(1/3,1)`$ of

$$
 2\omega(t)-\omega_*(t)=3t-2\log(1+t)+\log(1-t)=0 .
$$

The derivative is $`t(1-3t)/(1-t^2)`$, and the left side tends to $`-\infty`$ at 1. In particular $`0.48699<c_0<0.487`$, by bounding $`\exp(3t)`$ against $`(1+t)^2/(1-t)`$ at the two rational endpoints using the degree-18 series and a geometric tail (`checks/check_research.py`). For $`\lambda_k\le c_0`$,

$$
 \omega(\lambda_{k+1})\le r_{k+1}
 \le\omega_*(\lambda_k)-\omega(\lambda_k)
 \le\omega(\lambda_k)\le\delta_k .
$$

Thus the decrement cannot increase, the residual is at least halved, and $`\delta_{k+1}\le\delta_k`$. This already proves a common invariant threshold by induction. It works also for any mixture of the two rules.

**Theorem (exact line search).**  If $`\lambda_N\le13/20`$, then for every $`k\ge N`$ one has $`\lambda_k\le13/20`$, $`2r_{k+1}\le r_k`$ and $`\delta_{k+1}\le\delta_k`$.

**Proof.**  It remains to handle $`c_0<\lambda\le13/20`$ for one exact step. Use the moving frame of Section [6.3](damped-sharp.md) along the entire line search, without the variable $`t`$ measuring the remaining step. Here $`a`$ decreases from $`\lambda`$ to zero by $`\dot a=-1-ua`$ and stationarity at the endpoint. Thus $`-a`$ is a valid clock, $`z`$ starts at zero and ends at $`\lambda_+`$. Write $`D`$ for the decrease accumulated so far. Where $`z>0`$,

$$
 \frac{d(z-mD)}{d(-a)}
 =\frac{2ab-cz-ma}{1+ua}.
$$

A nonnegative number $`p`$ bounds this derivative above whenever

$$
 (1-a)p+ma\ge z,\qquad (p+ma)^2\ge4a^2+(z-ap)^2. \tag{E1}
$$

Indeed the first condition covers $`M=-I`$, and $`M=I`$ is immediate. For $`c=-u`$, $`u^2+b^2=1`$ use Cauchy--Schwarz, then use the convex combination argument of Section [6.3](damped-sharp.md). The norm $`z`$ is locally Lipschitz, with derivative zero almost everywhere on its zero set, so the upper bounds integrate across zeros.

Here is a piecewise linear certificate. On $`[0,13/20]`$, with mesh $`1/1000`$, let $`Z,W`$ start at zero at $`13/20`$ and have nonnegative slopes in the clock $`-a`$. For $`Z`$ require (E1) with $`m=0,z=Z`$, and for $`W`$ require (E1) with $`m=5/4,z=0`$ and $`z=Z`$. It suffices to check both endpoints of each cell: with fixed slope the conditions are convex in $`(a,z)`$ by taking the positive square root. Then $`z\le Z`$ by scalar comparison. Explicitly, on $`\{z>Z\}`$ its excess derivative is at most $`(z-Z)/(1-a)`$ and the initial excess is nonpositive. Now (E1) for $`W`$ holds throughout $`0\le z\le Z`$, so $`z-5D/4\le W`$. These comparisons also hold starting at any smaller $`\lambda`$ since the bounding functions are nonnegative there.

For reproducibility the following recurrence specifies all slopes. Round upward to multiples of $`10^{-9}`$ the maximum of zero and

$$
 \frac{z-ma}{1-a},\qquad
 \frac{\sqrt{(z+ma^2)^2+4a^2(1-a^2)}-a(m+z)}{1-a^2}.
$$

In the radical round the numerator's square root strictly upward to the next multiple of $`10^{-15}`$ first. For $`Z`$ start with this slope at the right endpoint, increase to the maximum with the slope required at the resulting left endpoint and repeat until both tests pass. For $`W`$ take the maximum for the four endpoint tests. The integer loops in `checks/check_research.py` check (E1) directly, giving

$$
 Z(0)=0.525602769992,\qquad W(0)=0.241380377969.
$$

Consequently $`\lambda_+\le0.526`$ and $`\lambda_+\le0.242+5\delta/4`$. We have $`\delta\ge\omega(c_0)>0.09`$. On $`0\le v\le0.526`$,

$$
 \omega_*(v)\le\max(0.09,4(v-0.242)/5).
$$

Indeed check $`v=0.3545,0.526`$ by the rational exponential bounds in the same script, then use monotonicity and convexity. Hence $`r_+\le\omega_*(\lambda_+)\le\delta`$, proving the result by induction.

**Corollary.**  Every existing trajectory for either rule is eventually convex. For exact search each failure index has $`\lambda_k>13/20`$. In particular, for $`m\ge1`$ failures from $`x_n`$ onwards one has $`m\omega(13/20)<r(x_n)`$, and for a block of length $`L\ge1`$ one has $`(L+1)\omega(13/20)<r(x_n)`$.

**Proof.**  Since $`\sum_k\omega(\lambda_k)\le\sum_k\delta_k\le r(x_0)`$, the decrements tend to zero. Use the common comparison for eventual convexity and Theorem [4.1](exact-tail.md) for the failure count. The final decrease of a block exceeds its first.

**Example (upper bound on the exact threshold).**  For $`f(x,y)=x-\log x+y-\log y`$ start at $`(1.352474,0.1045013)`$. Then $`\lambda_0<0.96237`$ and $`\delta_1-\delta_0>10^{-6}`$. To reproduce the rigorous comparison, bracket the first derivative zero between $`1.5243537`$ and $`1.5243539`$, bisect ten times and use the feasible competitor $`2.8519`$ on the second ray. The script `checks/check_research.py` encloses each logarithm by the first 40 terms of the odd series for $`2\operatorname{arctanh}((x-1)/(x+1))`$ with geometric remainder. Thus $`13/20`$ is a sufficient threshold and the optimum remains open.
