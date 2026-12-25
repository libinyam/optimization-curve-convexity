# Alternation on a fixed separable logarithm

Independent research proof · [Assumptions and index](README.md) · [Paper](../../paper/main.pdf) · [Source](../../paper/isolated.tex)

The [audit addendum](audit.md) explains the two gaps repaired in the earlier chain. Here $`h(u)=u-\log u`$ and $`f(x,y)=h(x)+h(y)`$ on the positive quadrant. The Hessian has diagonal $`1/x^2,1/y^2`$. The Newton direction is $`(x(1-x),y(1-y))`$. Boundary blow-up and growth at infinity give compact sublevel sets, so exact line searches are attained.

This independent proof quantifies archived `newton-isolated` F019. A failure is an index with $`\delta_k<\delta_{k+1}`$. It is isolated if neither neighboring comparison, when defined, is a failure.

**Proposition.**  Let $`a>b`$ be the roots of $`X^2-(1+\sqrt5)X+2=0`$. For $`f(x,y)=h(x)+h(y)`$, $`h(x)=x-\log x`$, start at $`(a,y)`$. As $`y\downarrow0`$, both the total number of failures and the number of isolated failures are

$$
 \frac{\log(1/y)}{2\log(2+\sqrt5)}+O(1).
$$

In particular the first $`2M`$ comparisons can be made to fail precisely at the even indices for every prescribed $`M`$.

**Proof.**  On the Newton ray the change of objective is $`\Phi_x(t)+\Phi_y(t)`$, where $`\Phi_u(t)=tu(1-u)-\log(1+t(1-u))`$. Near $`y=0`$ the second term extends smoothly to $`-\log(1+t)`$. At $`y=0`$, solving for the new first coordinate $`X=x+tx(1-x)`$ gives

$$
 X^2-(x^2+2)X+x^2=0,\qquad
 T(x)=\tfrac12(x^2+2\pm\sqrt{x^4+4}).
$$

The quadratic is negative at $`x`$ and has two positive roots, so take the smaller for $`x>1`$, the larger for $`0<x<1`$. The step $`\tau(x)=(T(x)-x)/(x(1-x))`$ is strictly positive and feasible for the first coordinate. Strict positivity of $`\Phi_x''(\tau)+(1+\tau)^{-2}`$ gives a smooth stationary step near each such $`(x,0)`$ by the implicit function theorem. For $`y>0`$ small it is feasible and exact by strict convexity. This is a local argument at each root. On any compact set avoiding $`0,1`$ finitely many local charts give uniform $`O(y)`$ errors for the step, first coordinate and decrease. In particular no common feasible interval containing all limiting steps is required.

Here $`ab=2`$, $`a+b=1+\sqrt5`$ and $`a^2+b^2=2(a+b)`$, so $`T(a)=b`$, $`T(b)=a`$. One has $`2.40<a<2.41`$ and $`0.83<b<0.84`$ by direct substitution. Put $`c_x=1+\tau(x)`$ and $`D(x)=h(x)-h(T(x))+\log c_x`$. Both cycle decreases are positive since the limiting derivative at zero is negative. The quadratic gives

$$
 c_a=\frac{b}{a(a-1)(1-b)},\quad c_b=\frac{a}{b(a-1)(1-b)},\quad
 D(b)-D(a)=4\left(\log(a/b)-(a-b)/2\right)>0 .
$$

Indeed $`\log(a/b)>2(a-b)/(a+b)`$ and $`a+b<4`$. Also $`T'(x)=2x(1-T(x))/(x^2+2-2T(x))`$ and the above intervals give $`0<T'(a)<1/6`$, $`0<T'(b)<6/5`$.

The two-step map $`(x,y)\mapsto(\hat x,\hat y)`$ is smooth near $`(a,0)`$ with

$$
 |\hat x-a|\le\tfrac12|x-a|+Cy,\qquad
 \hat y/y=R+O(|x-a|+y),\qquad R=c_a c_b=(2+\sqrt5)^2 .
$$

The ratio extends because the actual update is $`Y=y(1+t(1-y))`$. Choose a small rectangle so the multiplier is between $`2`$ and $`2R`$ and each consecutive pair of decreases is within $`(D(b)-D(a))/4`$ of the respective cycle values. Take a fixed small $`\epsilon>0`$ and stop at the first even iterate $`2J`$ with $`y_{2J}\ge\epsilon`$. The bounds hold up to that exit: starting from $`x_0=a`$, the recurrence gives $`|x_{2j}-a|\le 2C\epsilon`$ through exit, and $`y_{2J}\le2R\epsilon`$. Shrink $`\epsilon`$ to fit the rectangle. The multiplier lower bound ensures finite exit and $`\sum_{j<J}y_{2j}=O(1)`$, hence also $`\sum_{j<J}|x_{2j}-a|=O(1)`$ by the contraction. Taking logarithms gives $`J\log R=\log(1/y)+O(1)`$. All comparisons through $`2J-1`$ alternate strictly, including the last one by the rectangle at exit. Thus the $`J`$ even failures are isolated. The exit points lie in a fixed compact interior set, so there are only $`O(1)`$ further failures by Corollary [4.2](exact-tail.md).
