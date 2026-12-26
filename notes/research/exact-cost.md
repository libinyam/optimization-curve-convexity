# Quantitative bounds for exact search

Independent research proof · [Assumptions and index](README.md) · [Paper](../../paper/main.pdf) · [Source](../../paper/exact-cost.tex)

For the notation and exact piecewise-linear tests see the [exact-search comparison](exact-tail.md). The coefficient below concerns the full class. The [simplex subfamily](simplex-sharp.md) has a different sharp coefficient.

**Proposition.**  Every exact-search block of length $`L`$ satisfies

$$
 r(x_n)>
 \begin{cases}
 0.62 & L=1,\\
 0.327(L+1) & L=2,\\
 0.335(L+1) & L\ge3 .
 \end{cases}
$$

For the largest possible leading coefficient in such a bound, an upper limit is $`-2\log\theta_*`$, where $`\theta_*\in(2/3,0.68)`$ solves $`\theta_*^3+3\theta_*^2-\theta_*-1=0`$.

## Lower bound.

The [two-ray theorem](coupled-rays.md), [delayed bound](closed-rays.md) and [transport tests](horizon.md) give these lower bounds. For $L=1$ use $\delta_n>0.31$.
For $L\ge2$ both $\lambda_n,\lambda_{n+1}$ exceed $0.844$,
so $\delta_n>0.327$. For $L\ge3$ each of those indices has a
strictly later failure, so both decrements exceed $0.87$, even
without closedness. Thus $\delta_n>0.335$, also valid for $L=2$
under closedness. All subsequent decreases in the block are larger. Sum them and use nonnegativity of the terminal
residual. The earlier coefficient $11/40$ and its independent integer
check are retained in the history and in the research script.

The [gradient comparison](progress.md) gives the stronger asymptotic lower coefficient $C>0.520086$.

## A cheaper family of long blocks.

Fix $`2/3<\theta<\theta_*`$ and set $`b=(1-\theta^2)/(2\theta)`$. Choose a smooth even $`\phi`$ on the line with $`\phi''(b)=1`$, $`\phi'(b)=\theta`$, $`-2\le\phi'''(b)\le0`$ and $`|(\phi''^{-1/2})'|\le1`$. To see existence, take

$$
 (\phi''(x))^{-1/2}
 =1-\kappa\big(\sqrt{b^2+\epsilon^2}-\sqrt{x^2+\epsilon^2}\big),
 \qquad 0\le\kappa\le1,
$$

and integrate twice from zero. This expression is positive since $`b<1`$. The integral of $`\phi''`$ from 0 to $`b`$ is $`b<\theta`$ at $`\kappa=0`$, and at $`\kappa=1`$ tends to $`b/(1-b)>\theta`$ as $`\epsilon\downarrow0`$ by the defining cubic. Continuity gives the required $`\kappa`$ for sufficiently small $`\epsilon`$.

Now take the separable standard self-concordant function

$$
 f(x,y)=\phi(x)-\log y-y+y^2/2,\qquad y>0 .
$$

It is closed, strictly convex with positive Hessian, and has an attained minimum since $`\phi'(0)=0`$ and the scalar $`y`$ term is coercive. Fold by symmetry to $`x>0`$ near $`(b,0)`$, so a step across zero gives $`X=-x+T\phi'(x)/\phi''(x)`$, $`Y=y(1+T\rho)`$ with $`\rho=(1+y-y^2)/(1+y^2)`$. The decrease before optimizing in $`T`$ is

$$
 \phi(x)-\phi(X)+\log(1+T\rho)+(Y-y)-(Y^2-y^2)/2.
$$

Put $`R=1/\theta^2`$, $`T_0=R-1`$, $`k=1-\theta\phi'''(b)`$. At $`(b,0)`$ we have $`X=b`$, $`Y=0`$, $`\Delta=\log R`$ at $`T_0`$. The first trial derivative vanishes and the second is $`-\theta^2(1+\theta^2)`$, so the optimizing step extends smoothly. Differentiating the stationary equation and the decrease gives

$$
 X_x=-d=-\frac{\theta^2(1+k)}{1+\theta^2},\quad
 X_y=\frac{1+\theta^4}{\theta(1+\theta^2)},\quad
 \Delta_x=\theta(2-T_0 k),\quad \Delta_y=R-1/R.
$$

For $`p=X_y/(R+d)`$ the graph $`x=b+py`$ is invariant to first order and $`\Delta_y+p\Delta_x>0`$. Indeed $`R>2`$, $`T_0<2`$, $`1\le k<2.36`$, and $`0<\theta p<1/2`$. Also $`d<2<R`$. In graph coordinates $`\xi=x-b-py`$ we have

$$
 \xi'=-d\xi+O(\xi^2+y^2),\quad
 Y=y(R+O(|\xi|+y)),\quad
 \Delta=\log R+(\Delta_y+p\Delta_x)y+O(|\xi|+y^2).
$$

For sufficiently large fixed $`K`$ and sufficiently small $`y`$, $`|\xi|\le Ky^2`$ is preserved since $`R^2>d`$. The decreases then strictly increase. Starting on the graph and fixing a small terminal $`y`$ as in Section [5.2](simplex-sharp.md) gives $`r(x_0)=L\log R+O_\theta(1)`$. Letting $`\theta\uparrow\theta_*`$ proves the upper limit.
