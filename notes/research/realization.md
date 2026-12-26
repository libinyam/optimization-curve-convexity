# Realizing closed Newton data on the whole space

Independent proof under the [Newton assumptions](README.md).

**Theorem.** Let $f$ satisfy the closed Newton assumptions in dimension $d$.
For any finite subset $S$ of its domain and any $c>1$, there is a
real analytic standard self-concordant $G$ on $\mathbb R^d$ with
$0<m I\preceq\nabla^2G\preceq M I$ for some $m,M$, such that
$$
 D^j G(p)=cD^j f(p)\qquad(p\in S,\ 0\le j\le 3).
$$
Here $D^0$ means the function value. One can take $c=1$ if the
self-concordance inequality is strict on every nonzero direction at
each point of $S$. The constants $m,M$ may depend on all the data.

We give the construction because the simultaneous preservation of
values and derivatives is useful for exact searches. For related
smoothing by infimal convolution see [Adeoye and Bemporad](https://arxiv.org/abs/2309.01781).

## A global function agreeing locally

Write $h=cf$ and choose disjoint small closed balls about the distinct
points of $S$ inside the domain. On their union the Hessian has a
positive uniform lower bound and the inequality
$$
 |D^3 h[v,v,v]|\le 2\theta (D^2 h[v,v])^{3/2}
$$
holds for some $\theta<1$. For $c>1$ take $\theta=c^{-1/2}$.
In the other case shrink the balls, using continuity and compactness
of the unit sphere. The empty set is immediate by a quadratic.

For $\epsilon>0$ let
$$
 E(x)=\min_y \left(h(y)+\frac{\|x-y\|^2}{2\epsilon}\right).
$$
The minimizer $y$ is unique and interior by compact sublevels and
strict convexity. Write $H=\nabla^2 h(y)$, $B=(I+\epsilon H)^{-1}$.
Implicit differentiation of $x=y+\epsilon\nabla h(y)$ gives
$Dy=B$, $\nabla E=\nabla h(y)$ and
$$
 \nabla^2 E=HB,\qquad D^3 E[v,v,v]=D^3 h(y)[Bv,Bv,Bv].
$$
Indeed the differential of $HB$ is $B(dH)B$. Because
$BHB\preceq HB\preceq\epsilon^{-1}I$, $E$ is standard
self-concordant. For
$E_+=E+\epsilon\|x\|^2/2$ the Hessian is between $\epsilon I$
and $(\epsilon^{-1}+\epsilon)I$, and the third derivative bound
holds globally with factor $(1+\epsilon^2)^{-3/2}<1$.

On the chosen balls $E_+\to h$ in $C^3$ as $\epsilon\downarrow0$.
Indeed $\|x-y\|\le\epsilon\|\nabla h(x)\|$ by monotonicity,
the value correction therefore tends to zero uniformly, and the
derivative formulas give the remaining assertions. Use a smooth cutoff
$\chi$ supported inside the balls and identically one near $S$. Add
$\chi(h-E_+)$ to $E_+$, extending the correction by zero. On the
balls the result is $C^3$-close to $h$, so the strict uniform bounds
there persist for small $\epsilon$. Elsewhere use the global bounds
just proved. Fix such an $\epsilon$. We now have a global $C^3$
function $g$ equal to $h$ near $S$, with Hessian between $m_0 I$
and $M_0 I$ and a global third derivative factor $\theta_0<1$.

## Analytic smoothing and exact correction

Convolve $g$ with the centered Gaussian of covariance $\sigma^2 I$.
The result $g_\sigma$ is real analytic by differentiating the
Gaussian kernel, or by its complex extension and quadratic growth
of $g$. Its derivatives through order three converge locally uniformly
to those of $g$, by the approximate identity property and the growth
bounds just proved. The Hessian bounds persist under averaging.

For every unit $v$, $a(x)=D^2g(x)[v,v]$ is uniformly Lipschitz,
independently of $v$, by polarization of the bounded third derivative.
For $Z$ standard Gaussian put $A=a(x+\sigma Z)$. Then
$$
 \mathbb E A^{3/2}\le(\mathbb E A)^{3/2}+O(\sigma)
$$
uniformly in $x,v$, since $t^{3/2}$ is Lipschitz on $[m_0,M_0]$
and $\mathbb E|A-\mathbb EA|\le2\mathbb E|A-a(x)|=O(\sigma)$.
Averaging the third derivative inequality and using $m_0>0$
gives a uniform factor strictly below one for all sufficiently
small $\sigma$.

For $p\in S$ put
$$
 B_p(x)=e^{-\|x-p\|^2}\prod_{q\in S\setminus\{p\}}\|x-q\|^4.
$$
Add to $g_\sigma$, for each $p$, the product of $B_p$ with the
degree-three Taylor polynomial at $p$ of $(h-g_\sigma)/B_p$.
This quotient is used only near $p$. The term corrects all derivatives
through order three there and contributes zero to these derivatives
at all the other nodes. Its polynomial coefficients in powers of $x-p$
tend to zero, and every Gaussian times a fixed polynomial has bounded
derivatives through order three. Hence the correction is uniformly
small in those derivatives. The positive Hessian bounds and the strict
third derivative margin persist. This proves the result.

## Why a scale factor can be necessary

On $(0,\infty)$ consider $f(x)=x-\log x$ and the nodes $1,2$.
Matching just the two second derivatives at scale one would force
$(G'')^{-1/2}$ to equal $x$ on $[1,2]$ by the 1-Lipschitz property
and equality at the two endpoints. Analyticity would imply
$x^2G''(x)=1$ everywhere, impossible at zero.

## Consequences for exact Newton search

**Corollary.** Fix the dimension. For exact line search the optimal closed-class
thresholds for a convex tail and for residual halving, respectively,
are unchanged by restricting to real analytic functions on
$\mathbb R^d$ whose Hessians have positive lower and finite upper
bounds. Each finite block length also has the same infimal starting
residual in these two classes. In dimensions at least two both
supremal thresholds are valid at the endpoint, both in the closed
class and, separately, in the class allowing open restrictions with
attained searches.

Include the minimizer and all iterates of any finite prefix in $S$.
At each point the common factor leaves the Newton direction unchanged.
At the next point stationarity on that very line is preserved. Strict
convexity makes it the unique minimizing point whenever the direction
is nonzero. A stationary point stays fixed. The same minimizer therefore
works, and the decreases and residuals multiply by $c$, while the
decrements multiply by $\sqrt c$. Any failure of a tail property has a
finite witness. Taking $c\downarrow1$ gives equality of infima over
violating starts and equality of block costs. The reverse comparisons
follow by inclusion. This argument does not impose a common condition
number and does not transfer a decrement-dependent damping rule.

To see endpoint validity, the closed examples give thresholds
strictly below one, and the sufficient bounds give positivity. On a
fixed objective, nonstationary Newton steps depend continuously
on the starting point by the implicit function theorem at the interior
line minimum, where the ray curvature is positive. A finite prefix
ending in a strict violation cannot have stopped earlier, so this
violation persists under small perturbations. In the initial unit
Newton direction $e$, with $u=D^3f[e,e,e]/2$, differentiation gives
$$
 D_e\lambda=-1-u\lambda<0\qquad(0<\lambda<1).
$$
Thus a violating start at either infimum would give a violating start
of smaller decrement, a contradiction. Closedness ensures continuation of the perturbed trajectory.

For open restrictions, continuation also holds locally around any
start with all searches attained. Choose a small closed Euclidean
ball about the minimizer inside the domain. Its sphere has a positive
minimum residual by strict convexity. By convexity along rays from
the minimizer, the sublevel with half that residual lies inside this
ball, hence is compact. Every start in that sublevel permits every
subsequent line search by compactness. Along the given trajectory
$\sum_j\omega(\lambda_j)\le r_0$, so $\lambda_j\to0$ and
$r_j\to0$ by the upper residual bound. A finite prefix thus reaches
the strict interior of the sublevel. Stop the prefix at its first
entry, before any zero direction needs to be taken. The implicit
function theorem used above shows that nearby starts also reach this
sublevel. This justifies the same strict-violation argument in the
attained class.
