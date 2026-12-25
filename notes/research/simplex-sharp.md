# Necessity of the simplex threshold

Independent research proof · [Assumptions and index](README.md) · [Paper](../../paper/main.pdf) · [Source](../../paper/simplex-sharp.tex)

On $`x,y,s=1-x-y>0`$ let $`f_B=-By-\log(xys)`$ and $`B_*=\frac{15}{4}(\sqrt3-1)`$. Use $`\ell=-(1+By^2)/(x^2+y^2+s^2)`$. The [paper, Sec. 5.1](../../paper/main.tex) proves sufficiency and provides the first-order identities. In particular $`r=2+\sqrt3`$, $`v=\sqrt{2\sqrt3/3-1}`$, $`\alpha=(1-v)/2`$, $`\beta=(1+v)/2`$, $`p=-1/2+(9/8+(3-4B)\sqrt3/24)v`$. The edge step exchanges $`\alpha,\beta`$ with $`Y_y=r`$, $`X_x=1/r`$. On $`x=\alpha+py`$ the successor obeys $`X=\beta+(-1-p)Y+O(y^2)`$ and $`\Delta=\log r+r(B-B_*)y+O(y^2)`$. The symmetry exchanges $`x`$ and $`s`$. These inputs have exact tests in [the symbolic checker](../../paper/verify/check_fB_symbolic.py).

**Theorem.**  For each fixed real $`B`$, arbitrarily long blocks for $`f_B`$ exist if and only if $`B>B_*`$. In that regime every block of length $`L`$ satisfies $`r(x_n)\ge L\log(2+\sqrt3)-O_B(1)`$, and there are starts with $`r(x_0)=L\log(2+\sqrt3)+O_B(1)`$ producing such blocks.

## Successors at the boundary.

Use barycentric coordinates $`w=(x,y,1-x-y)`$ and write $`w'`$ for a successor. At a nonstationary step of length $`T`$, stationarity gives

$$
 \sum_i w_i/w_i'=3+B(y'-y),\qquad
 w_i'=w_i(1+T\rho_i),\quad \rho_i=1+(\ell+B{\bf1}_{i=2})w_i .
$$

The $`\rho_i`$ extend continuously to the closed simplex and are 1 on their respective zero faces. Suppose successors tend to a boundary point $`v`$, passing to a subsequence with predecessors tending to $`u`$ and $`T`$ tending to a limit in $`[0,\infty]`$. Boundedness of the ratios implies that $`u`$ lies in the same closed face. On each index missing from $`v`$, $`w_i/w_i'`$ tends to $`1/(1+\lim T)`$, interpreted as zero at infinity. In fact $`\lim T>0`$, since $`T\to0`$ would imply $`u=v`$ and the derivative along the Newton line at $`T`$ would tend to $`-\sum_i\rho_i(u)^2<0`$. Here use $`\sum w_i\rho_i=0`$ and the formula for $`\ell`$ to obtain the derivative identity at zero.

If $`v`$ is a vertex or a stationary point of the barrier restricted to the positive coordinates of its face, then

$$
 \sum_{i:v_i>0}u_i/v_i=|\{i:v_i>0\}|+B(v_2-u_2).
$$

This is the zero directional derivative in direction $`u-v`$ on that face. The missing ratios, each strictly less than 1, now contradict stationarity of the line search. Thus the closure of the set of all successors avoids vertices and stationary points of open edges.

At any remaining edge point the limiting Newton direction tangent to the edge is $`d=-g/H`$ in an edge coordinate $`x`$, where

$$
 \phi(x)=-\log(x(1-x))-C x,\quad g=\phi',\quad H=\phi'' .
$$

Indeed this follows by setting the missing coordinate to zero in the direction formula. Here $`C=0`$ on the edge $`y=0`$, and on the others $`C=|B|`$ after reversing the edge coordinate if necessary. Since $`d\ne0`$, the limiting line search minimizes $`\phi(x+Td)-\log(1+T)`$ up to a constant. This function is strictly convex, with negative derivative at zero and divergence at the far endpoint. Its root and the decrease extend smoothly from the interior by the implicit function theorem applied to the derivative, as in Lemma [5.2](../../paper/main.tex). In particular decreases after the first step are uniformly bounded for fixed $`B`$, using $`\delta\le r`$ on compact interior sets.

## Dynamics on an edge.

Write $`m`$ for the unique zero of $`g`$, so $`m\ge1/2`$. The successor $`X`$ crosses $`m`$ because

$$
 g(X)=1/(X-N(x)),\qquad N(x)=x+g(x)/H(x).
$$

The map $`N`$ extends continuously to the closed interval. On either branch $`X`$ increases as a function of $`N`$ since $`X-1/g(X)`$ is strictly increasing. The images stay in compact subintervals on the two sides of $`m`$ since $`N`$ is bounded, $`N(x)<m`$ on the left and $`N(x)>m`$ on the right, and $`X-1/g(X)`$ tends to infinity in magnitude at $`m`$ and to the corresponding endpoint at 0 or 1.

We check monotonicity of $`N`$ where the dynamics occurs. $`N'=2-gH'/H^2`$ is positive on the right, since $`0<g<1/(1-x)`$ and $`0\le H'<2/(1-x)^3`$ there. It is also positive for $`1/2\le x<m`$. Any image $`x<m`$ of a point on the right has $`|g(x)|(m-x)<1`$. This condition describes an interval adjoining $`m`$. For $`x<1/2`$ in that interval, if $`m\le1-x`$ then $`|g(x)|\le H(x)(m-x)`$ by integration, so $`|g(x)|<\sqrt{H(x)}`$. Use $`|H'|\le2H^{3/2}`$. Otherwise $`|g(x)|<1/(1-2x)`$ and

$$
 \frac{|H'|}{2H^2(1-2x)}
 =\frac{x(1-x)(1-x+x^2)}{(x^2+(1-x)^2)^2}<1 .
$$

This proves $`N'>0`$ in all needed cases. On any two-sided infinite edge orbit the even and odd subsequences are therefore monotone, since two steps preserve order on each side. Both time directions have limits forming two-cycles.

## When can a two-cycle have equal decreases?

Let the cycle be $`a<m<b`$, with $`h=b-a`$, $`P=-hg(a)`$, $`Q=hg(b)`$, $`U=h^2H(a)`$, $`V=h^2H(b)`$. Stationarity gives

$$
 P+PQ/V=Q+PQ/U=1 .
$$

The step multipliers $`1+T`$ from $`a,b`$ are $`U/(PQ),V/(PQ)`$ respectively. Put $`u=h/(a+b)`$, $`v=h/(2-a-b)`$, both in $`(0,1)`$. After reversing the coordinate if necessary assume $`v>u`$ in the asymmetric case. Algebra gives

$$
\begin{aligned}
 P+Q&=\frac{4u^2}{1-u^2}+\frac{4v^2}{1-v^2}<2,\qquad
 U+V=\sum_{\xi=u,v}\frac{8\xi^2(1+\xi^2)}{(1-\xi^2)^2}<4(P+Q),\\
 V-U&=16\left(\frac{v^3}{(1-v^2)^2}-\frac{u^3}{(1-u^2)^2}\right)>0,
 \qquad P-Q=(2-P-Q)\frac{V-U}{V+U}.
\end{aligned}
$$

The strict upper bound uses $`u^2,v^2<1/3`$. With $`J(t)=4(t/(1-t^2)-\operatorname{arctanh}t)`$, subtracting the trapezoidal integral of $`g`$ from the exact integral yields

$$
 2(\phi(b)-\phi(a))=Q-P+J(u)-J(v).
$$

Since $`J'(t)=8t^2/(1-t^2)^2`$, one has $`J(v)-J(u)\le(V-U)/6`$ by differentiating $`16t^3/(1-t^2)^2`$. Thus the decrease from $`b`$ minus that from $`a`$ is

$$
 2(\phi(b)-\phi(a))+\log(V/U)
 \ge (V-U)\left(\frac{P+Q}{V+U}-\frac16\right)>0.
$$

Equality of decreases consequently requires $`u=v`$, hence $`a+b=1`$, $`U=V`$, $`P=Q`$ and $`C=0`$. Substitution gives $`3h^4+6h^2-1=0`$, exactly the cycle $`\alpha,\beta`$ of Lemma [5.2](../../paper/main.tex). In particular, every two-sided infinite edge orbit with constant decrease is this cycle, since the monotone parity subsequences have the same limits in both time directions.

## Concentration of long blocks.

Fix a small open neighborhood of the symmetric cycle on the edge $`y=0`$, including its permuted copies on the other edges when $`B=0`$. The number of indices outside this neighborhood in any block is bounded in terms of $`B`$ and the neighborhood alone. Otherwise for each $`j`$ we can choose a block and a center outside the neighborhood with a window of radius $`j`$ after the first step, variation of the decreases at most $`1/j`$, and at least $`j`$ more comparisons following the window. Indeed the total variation after the first step is bounded, and the sum of the variations over all such windows is at most $`2j`$ times that bound. Only finitely many endpoint indices are excluded for each $`j`$.

Every point in each window has residual tending uniformly to infinity by Corollary [4.2](exact-tail.md). A diagonal subsequence therefore gives a two-sided infinite boundary orbit, with constant decrease, centered outside the neighborhood. The successor exclusion and smooth extension proved above ensure that the limiting points all belong to the same open edge and obey its map. This contradicts the cycle classification.

## Local obstruction, including the critical tilt.

Near the symmetric cycle write $`z=(x-(1-x-y))^2`$, $`z_*=2\sqrt3/3-1`$ and denote the new coordinates by $`Z,Y`$ after a step. The symmetry identifies the two cycle points, and $`Z,Y,\Delta`$ are analytic near $`(z_*,0)`$. With $`r=2+\sqrt3`$,

$$
 Z_z=-1/r,\qquad \Delta_z=3/2,\qquad Y=y(r+o(1)).
$$

The first derivative follows from Lemma [5.2](../../paper/main.tex) and the sign change of $`x-(1-x-y)`$. Both derivatives can also be checked by the formulas below since the boundary map is independent of $`B`$. For $`B<B_*`$ take $`j=1`$ and let $`z=\gamma(y)`$ be the linearization of $`z`$ along $`x=\alpha+py`$. Lemma [5.2](../../paper/main.tex) gives $`Z-\gamma(Y)=O(y^2)`$ and $`\Delta=\log r+r(B-B_*)y+O(y^2)`$ on this graph.

For $`B=B_*`$ take $`j=2`$. The required graph and decrease are

$$
\begin{aligned}
 \gamma(y)&=z_*+(-9+5\sqrt3)y+(-1721/8+2977\sqrt3/24)y^2,\\
 Z-\gamma(Y)&=O(y^3),\qquad
 \Delta=\log r+\tfrac{-1275+535\sqrt3}{16}y^2+O(y^3).
\end{aligned}
$$

For reproducibility put $`w=1-y`$, $`\ell=-(1+By^2)/((w^2+z)/2+y^2)`$, $`\rho=1+(\ell+B)y`$. Then

$$
 Y=y(1+T\rho),\quad Z=z(1+T(1+\ell w))^2,\quad
 \Delta=B(Y-y)+\log(1+T\rho)+\log\frac{(1-Y)^2-Z}{w^2-z}.
$$

Substituting $`z=\gamma(y)`$ and $`T=1+\sqrt3-(9+\sqrt3)y+(-783+369\sqrt3)y^2/16`$ gives $`\partial_T\Delta=O(y^3)`$ and the identities above. Since $`\partial_{TT}\Delta\ne0`$ at the cycle this determines the actual jet. Exact arithmetic in $`\mathbb Q(\sqrt3)[y]/(y^3)`$ is provided in `checks/check_simplex_edge.py`.

In both cases write $`\xi=z-\gamma(y)`$, $`d=1/r`$. For some $`c>0`$,

$$
 \xi'=-d\xi+o(|\xi|+y^j),\qquad
 \Delta=\log r+\tfrac32\xi-cy^j+o(|\xi|+y^j).
$$

Consequently two consecutive increases are impossible sufficiently near the cycle. Indeed the first difference is $`-\tfrac32(1+d)\xi-c(r^j-1)y^j+o(|\xi|+y^j)`$ and the second is $`\tfrac32d(1+d)\xi-cr^j(r^j-1)y^j+o(|\xi|+y^j)`$. Use the first for $`\xi\ge0`$ and the second otherwise. Together with concentration this bounds the lengths for each $`B\le B_*`$.

## Cost above threshold.

For $`B>B_*`$, in a sufficiently small fixed neighborhood, $`Y\ge 2y`$, $`|Z-z_*|\le\tfrac12|z-z_*|+C_B y`$ and $`|\Delta-\log r|\le C_B(|z-z_*|+y)`$. The sum of these errors on any uninterrupted visit is bounded by geometric summation, first backwards for $`y`$, then forwards for $`|z-z_*|`$. Concentration bounds the number of visits. All other decreases are nonnegative, proving the asserted lower bound. Conversely in Theorem [5.1](../../paper/main.tex) start on its linear graph and fix a small target $`\eta>0`$ for the last $`y_{L+1}`$. Such a start exists by continuity: on the interval component adjoining zero where all $`y_i<\eta`$ through $`L+1`$, the graph estimates keep the iterates in the neighborhood, and at the positive endpoint some $`y_i=\eta`$, necessarily the last by strict growth. This endpoint exists since $`y_{L+1}\ge3^{L+1}y_0`$ there. The final residual is bounded and the same geometric sums bound all errors. This finishes the proof of Theorem [5.5](simplex-sharp.md).
