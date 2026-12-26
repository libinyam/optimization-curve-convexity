# Research notes on consecutive increases

These independent proofs accompany the [paper](../../paper/main.pdf).
A block of length $L$ contains $L+1$ decreases
$\delta_i=f(x_i)-f(x_{i+1})$ in strictly increasing order. A failure at
$i$ means $\delta_i<\delta_{i+1}$. The cost is measured by the objective
residual $r(x)=f(x)-f^\star$ at the start of the block.

| Question | Result and proof |
| --- | --- |
| Fixed-step gradient descent | [Every fixed normalized step below 2 has a dimension-free bound. The sharp leading constant as the step approaches 2 is 1/2 in every fixed dimension at least two.](gradient-blocks.md) |
| Exact-search tail | [Two rays give 0.844 from the current step and 0.868 from the next](coupled-rays.md). [Closedness strictly improves the guarantee to 0.86](closed-rays.md). [Open obstruction below 0.851311](triangle.md), [explicit square root and logarithm](radial.md), [simpler shifted log](shifted-log.md), [closed obstruction below 0.96235](exact-witness.md) |
| Exact-search residual halving | [Common comparison](exact-tail.md), [0.79](exact-checkpoint.md), [0.80](exact-transport.md), [0.825 by free endpoint comparison](coupled-rays.md), [sharp separable threshold between 0.94823090 and 0.94823092](separable.md), [same sharp result for affine slices and hyperbolic barriers](slices.md) |
| Exploratory calculation | [Relaxed ray control and its limitations](relaxation.md) |
| Isolated failures | [A new proof of F019 and an asymptotic count on one separable logarithm](isolated.md) |
| Simplex family | [The tilt criterion is necessary and sufficient, including the critical endpoint](simplex-sharp.md) |
| Exact-search block cost | [Universal lower coefficient 13/40 and upper limit about 0.786](exact-cost.md) |
| Standard damping | [Optimal tail threshold 1 and sharp leading cost log(3/2)](damped-sharp.md) |
| Backtracking | [Complete parameter criterion for the specified geometric Armijo rule](armijo.md) |
| Whole-plane interpolation | [Section 5.4 of the source realizes any prescribed finite positive decrease profile up to a common scale](../../paper/main.tex) |

## Newton assumptions

Work on an open convex domain, with an attained minimum, positive definite
Hessian and a convex $C^3$ objective satisfying
$|D^3 f(x)[v,v,v]|\le 2(D^2f(x)[v,v])^{3/2}$. Closedness means blow-up at
finite boundary points. It ensures feasibility of the open unit Dikin
ellipsoid, by the scalar estimates on any segment. Closedness and the
unique minimizer imply compact sublevels, hence attainment on Newton
rays. The exact and damped tail arguments also hold without closedness
on existing trajectories. The [audit addendum](audit.md) details this
distinction and the isolated-failure proof repairs.

Write $H=\nabla^2 f(x)$, $d=-H^{-1}\nabla f(x)$,
$\lambda=\sqrt{d^\top H d}$, $\omega(t)=t-\log(1+t)$ and
$\omega_*(t)=-t-\log(1-t)$. Exact search minimizes on the feasible
nonnegative ray, damping takes $t=1/(1+\lambda)$, and both leave
stationary points fixed.

## Reproduce the calculations

Run from the repository root with Python 3, NumPy, SymPy and mpmath, with assertions enabled.

    python3 checks/check_gradient_blocks.py
    python3 checks/check_research.py
    python3 checks/check_simplex_edge.py
    python3 checks/check_exact_checkpoint.py
    python3 checks/check_exact_transport.py
    python3 checks/check_exact_witness.py
    python3 checks/check_coupled_rays.py
    python3 checks/check_closed_rays.py
    python3 checks/check_failure_cost.py
    python3 checks/check_triangle.py
    python3 checks/check_slice_identities.py
    python3 checks/check_radial.py
    python3 checks/check_shifted_log.py
    python3 checks/check_separable.py
    python3 checks/check_ray_identities.py
    python3 paper/verify/check_fB_symbolic.py
    python3 paper/verify/check_fB_remaining.py
    cd paper && latexmk -pdf -halt-on-error main.tex

The first fifteen scripts check the new identities, rational witnesses,
enclosures and finite polynomial tests. The other two recompute the
first-order data on which the simplex proof builds.
The archived controller and verifier records apply to their original
facts only. No new F-number or formal certificate is assigned.

## Relation to earlier work

[Barzilai, Shamir and Zamani, §5](https://arxiv.org/pdf/2503.10138)
ask whether violations can occur repeatedly or consecutively.
[Le Duc Hieu](https://arxiv.org/abs/2509.08954) also discusses the
one-comparison threshold. The limit for the longest consecutive block
requires keeping track of multiple comparisons at a common step.
The interpolating function construction is a special case of
[Taylor, Hendrickx and Glineur, Theorem 4](https://arxiv.org/pdf/1502.05666).

[Hildebrand](https://arxiv.org/abs/2003.08650) treats optimal step
choice for the next Newton decrement by optimal control. We use a
related two-component local description. The comparisons here track
the decrease and the next decrement together, for the actual damping
rule or up to the first stationary point of the ray. Neither optimal
decrement control nor a guarantee for a single decrease implies
monotonicity of successive decreases on its own.

[Ivanova and Hildebrand](https://arxiv.org/abs/2202.06909) optimize
the guaranteed decrease of one Newton step.
[De Klerk, Glineur and Taylor](https://optimization-online.org/2017/09/6207/)
use semidefinite performance estimation for Newton's method.
[Rubbens et al.](https://arxiv.org/abs/2506.22764) develop univariate
interpolation tests. The two-ray comparison uses stationarity and
Hessian orthogonality of the actual searches. The separable theorem
must account for a common minimizing time in all coordinates.

These comparisons are based on a targeted search. Priority across
the full literature has not been established.

## Remaining work

* The optimal exact-search tail threshold belongs to $[0.844,0.851311)$
  on existing trajectories if closedness is optional. The first comparison
  determines it. The corresponding interval with closedness imposed is
  $[0.86,0.96235)$. It remains to test realizability of near-extremal
  contractions by the Hessian of a single function on a convex domain.
* The sharp halving threshold for affine slices and hyperbolic barriers is known. The corresponding
  sharp threshold for monotonicity of decreases is open.
* The leading residual cost of exact search over all standard
  self-concordant objectives is unresolved. The simplex constant is
  sharp within that family, but the separable construction costs less.
* The fixed-step gradient formula gives a sharp limit. The finite
  staircase of maximal lengths at intermediate steps is unknown.
* For the simplex obstruction, a first-order expansion alone vanishes
  at the critical tilt. The second-order term is negative. A random
  start scan cannot exclude arbitrarily long blocks close to a face.
