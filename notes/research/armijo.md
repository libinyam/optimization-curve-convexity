# Geometric Armijo backtracking

Independent research proof · [Assumptions and index](README.md) · [Paper](../../paper/main.pdf) · [Source](../../paper/armijo.tex)

We assume boundary blow-up. The [damped proof](damped-sharp.md) records the scalar barrier $`f_2`$ and the local Hessian comparison used here.

Consider the following precise rule under the standing closedness hypothesis. Fix $`0<\alpha,\beta<1`$ and at every iteration restart the trial list $`1,\beta,\beta^2,\ldots`$. Accept the first feasible $`t`$ with $`\delta(t)=f(x)-f(x+td)\ge\alpha t\lambda^2`$. Let $`q=2(1-\alpha)`$ and $`D(t)=t-t^2/2`$.

**Theorem.**  For every such pair of parameters the fixed scalar barrier $`f_2`$ of Theorem [6.3](damped-sharp.md) admits arbitrarily long blocks. There is a positive universal decrement threshold for tail convexity unless both

$$
 q\in\{1,\beta,\beta^2,\ldots\},\qquad
 (1-\beta q)^2D(q)\ge D(\beta q). \tag{A1}
$$

In the exceptional cases one smooth strongly convex scalar self-concordant function has an infinite trajectory with infinitely many isolated failures and decrements tending to zero.

**Proof.**  Near the right endpoint $`x=1-e`$ of $`f_2`$, direct expansion using $`d=-e-e^2+O(e^3)`$ and $`\lambda=1+e+O(e^2)`$ gives, for each fixed trial,

$$
 \delta(t)=\log(1+t)+e(t+t/(1+t))+O(e^2).
$$

Thus the first grid point with $`\log(1+t)\ge\alpha t`$ is selected for all sufficiently small positive $`e`$. At equality the linear difference is $`t+t/(1+t)-2\log(1+t)>0`$, by differentiation. The next $`e`$ equals $`(1+t)e+O(e^2)`$, and the analytic decrease has positive derivative at zero. This gives every finite block by starting sufficiently close to the endpoint.

All trajectories exist and have $`\lambda_k\to0`$. Indeed $`t\le(1-\alpha)/(1+\lambda)`$ implies feasibility and acceptance by $`\omega_*(t\lambda)\le(t\lambda)^2/(2(1-t\lambda))`$. Hence the accepted $`t`$ is at least $`\beta(1-\alpha)/(1+\lambda)`$, and summability of decreases proves the limit.

As $`\lambda\downarrow0`$, uniformly over the function class and $`0<t\le1`$, the self-concordant estimates give

$$
 \delta(t)=D(t)\lambda^2+O(t^3\lambda^3),\qquad
 \lambda(x+td)=(1-t)\lambda+O(\lambda^2).
$$

For the second estimate normalize the initial Hessian to the identity. Integrating the mixed derivative estimate from Section [6.3](damped-sharp.md) along the step bounds the Hessian between $`(1-t\lambda)^2I`$ and $`(1-t\lambda)^{-2}I`$. Integrating again gives $`\nabla f(x+td)=(1-t)\nabla f(x)+O(\lambda^2)`$ in this frame. For small positive $`\lambda`$ the only possible choices are the first grid point below $`q`$ and, if present, $`q`$ itself. This follows by checking the finite list through the first strict acceptance. These fixed positive trials strictly contract the decrement locally. For consecutive choices $`t,s`$, the limiting decrease ratio is $`(1-t)^2D(s)/D(t)`$. With only one choice it is strictly below one. With two choices its largest value is obtained at $`t=\beta q`$, $`s=q`$. The strict reverse of the second condition in (A1) therefore gives a uniform invariant neighborhood with nonincreasing decreases. Zero decrement is stationary.

Suppose (A1) holds. Put $`p=\beta q`$. We construct a single function by perturbing $`x^2/2`$ in disjoint intervals near the positive half-axis. Choose $`x_0>0`$ sufficiently small. Recursively put $`y_i=(1-p)x_i`$, $`\epsilon_i=\exp(-1/x_i)`$ and

$$
 x_{i+1}=\begin{cases}
 (1-q)y_i,&q<1,\\
 \epsilon_i y_i/(1+\epsilon_i),&q=1 .
 \end{cases}
$$

At $`x_i`$ add a smooth bump constant $`-\epsilon_i x_i^2`$ near the center. In the case $`q=1`$ also add a bump equal to $`\epsilon_i(x-y_i)^2/2`$ near $`y_i`$. Use fixed smooth cutoffs, equal to one near zero, supported at a sufficiently small fixed fraction of the center coordinate. Such supports can be disjoint: for $`q<1`$ the four consecutive locations $`x_i>y_i>(1-q)x_i>x_{i+1}`$ have fixed ratios and leave the two intermediate points untouched. For $`q=1`$, $`x_{i+1}/y_i\to0`$ and $`y_i/x_i=1-p`$ is fixed. Each derivative of order $`k`$ of a bump is bounded by $`C_k\epsilon_i x_i^{2-k}`$. The sum therefore extends smoothly and flatly at zero. By choosing $`x_0`$ small we have $`f''\ge3/4`$, $`|f'''|\le1`$, so the function is standard self-concordant on the line with minimizer zero.

At $`x_i`$ the Newton direction is $`-x_i`$. Trial $`q`$ fails strictly because its target is unperturbed and the starting value was lowered. Trial $`p`$ passes with decrease $`(D(p)-\epsilon_i)x_i^2`$. At $`y_i`$ trial $`q`$ passes: for $`q<1`$ its target value is lowered, and for $`q=1`$ the Hessian is $`1+\epsilon_i`$, the gradient is $`y_i`$, and the quadratic decrease alone is at least $`y_i^2/(2(1+\epsilon_i))`$. All earlier trials fail by the uniform local estimate and fixed strict gaps. Thus the trajectory alternates as prescribed. The second decrease is at least $`D(q)y_i^2-\epsilon_i^2 y_i^2/2`$. Even in the equality case of (A1) this exceeds the first decrease. The following first decrease is strictly smaller since $`x_{i+1}<y_i`$ and $`D(p)<D(q)`$, shrinking $`x_0`$ if necessary. This proves the exceptional assertion.
