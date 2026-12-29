# Research notes on consecutive increases

These independent proofs accompany the [paper](../../paper/main.pdf).
A block of length $L$ contains $L+1$ decreases
$\delta_i=f(x_i)-f(x_{i+1})$ in strictly increasing order. A failure at
$i$ means $\delta_i<\delta_{i+1}$. The cost is measured by the objective
residual $r(x)=f(x)-f^\star$ at the start of the block.

| Question | Result and proof |
| --- | --- |
| Fixed-step gradient descent | [Every fixed normalized step below 2 has a dimension-free bound. The sharp leading constant as the step approaches 2 is 1/2 in every fixed dimension at least two.](gradient-blocks.md) |
| Exact-search tail | [Two rays give 0.844 from the current step and 0.868 from the next](coupled-rays.md). [The next-step guarantee reaches 0.87, and closedness gives 0.87 from the current step](closed-rays.md). [Transport comparison up to 0.87325 for closed functions](reverse-domain.md). [Delayed guarantees up to 0.8885 after one step and 0.932 after two](delayed-tail.md). [Open obstruction below 0.851311](triangle.md), [explicit square root and logarithm](radial.md), [simpler shifted log](shifted-log.md), [two-power closed extension below 0.95656515](power-extension.md), [largest shift for the cutoff $1-x$](larger-extension.md), [earlier polynomial perturbation](exact-witness.md) |
| Exact-search residual halving | [Common comparison](exact-tail.md), [0.79](exact-checkpoint.md), [0.80](exact-transport.md), [0.825 by free endpoint comparison](coupled-rays.md), [0.83 for closed objectives, reduction of both thresholds to four dimensions](horizon.md), [closed obstruction below 0.94036874](power-extension.md), [sharp separable threshold between 0.94823090 and 0.94823092](separable.md), [same sharp result for affine slices and hyperbolic barriers](slices.md), [finite profiles for the immediate separable comparison](separable-immediate.md), [0.95 for decrease monotonicity of affine slices](slice-immediate.md), [0.953 with shared endpoint stationarity](slice-stationarity.md), [one-variable second comparison and a closed three-log example](finite-slice-profiles.md), [finite moments and the obstruction to free weights](weighted-profiles.md), [the two-log interval certificate](two-log-threshold.md), [the sharp threshold for independent log weights](weighted-two-logs.md), [local profile and weak-term stability](log-profile-stability.md), [rank-one weak-profile coalescence](weak-profile-coalescence.md), [sharp first costs and scalar Fenchel elimination](profile-fenchel-elimination.md), [sharp returning-group concentration](returning-profile-concentration.md), [forward mass endpoints and unrestricted dual concentration](forward-fenchel-endpoints.md), [the 0.956 common-multiplier tail certificate](slice-dual-certificate.md), [delayed guarantees at 0.958 and 0.975 from the residual bridge](affine-residual-bridge.md) |
| Closed objectives on the whole space | [Finite data realization, equality of sharp thresholds and validity at the endpoints](realization.md) |
| Closed interpolation | [Two-endpoint dual test and insufficiency of bidirectional Dikin trials](dual-endpoints.md). [A certified domain for the reverse comparison](reverse-domain.md). [Cost of transverse motion near the axial envelope](axial-shear.md). [Sharp ray length and endpoint curvature at fixed cost](arc-cost.md). [Sharp conditional length bounds and transverse rigidity](conditional-arc.md). [Joint endpoint metric and signed gradient tests](spectral-rays.md). [A diagonal lower-model loss from second-search stationarity](chord-gap.md). [Interior chord interpolation and common endpoint budget](diagonal-interpolation.md). [A common endpoint shear and second-ray cost test](ray-coupling.md). [Centered chord transport and one terminal Gram interval](terminal-moments.md). [Polynomial elimination for the shared Gram entry](gram-elimination.md). [Sharp transverse growth and symmetric Dikin trials](schur-rigidity.md). [Signed stationarity and linked second lengths](signed-stationarity.md). [A strict analytic germ passes all forward trials but fails a reverse trial](reverse-jets.md) |
| One-step control | [Smooth saturated arcs are impossible even as limits of closed line data](saturated-arc.md). [Local realization and strict closed gap for the next decrement](local-control.md) |
| Prescribing third derivatives | [Complete one-point planar classification](point-jets.md), [a three-dimensional obstruction](tetrahedron.md), [arbitrary assignments at a finite set with a strict realization of the lower jets](assign-jets.md) |
| Small-decrement asymptotics | [Joint tradeoff at fourth order](joint.md) and [rigidity of the first-ray Hessian profile](joint-rigidity.md), [Sharp fourth-order ratios of consecutive decreases and residuals](ratio.md), [Sharp hexagon deficit](hexagon.md), [matching pointwise linear modulus](critical-jet.md), [closed and local orders](decrement-order.md), [strict separation of all three classes](attained-order.md) |
| Exploratory calculation | [Relaxed ray control and its limitations](relaxation.md) |
| Isolated failures | [A new proof of F019 and an asymptotic count on one separable logarithm](isolated.md) |
| Simplex family | [The tilt criterion is necessary and sufficient, including the critical endpoint](simplex-sharp.md) |
| Exact-search block cost | [Lower coefficient above 0.520086 and a complexity bound](progress.md), [upper limit about 0.786](exact-cost.md) |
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

Run from the repository root with Python 3, NumPy, SymPy, mpmath and python-flint (0.9.0), with assertions enabled.

    python3 checks/check_gradient_blocks.py
    python3 checks/check_research.py
    python3 checks/check_simplex_edge.py
    python3 checks/check_exact_checkpoint.py
    python3 checks/check_exact_transport.py
    python3 checks/check_exact_witness.py
    python3 checks/check_coupled_rays.py
    python3 checks/check_closed_rays.py
    python3 checks/check_closed_band.py
    python3 checks/check_midpoint.py
    python3 checks/check_delayed_tail.py
    python3 checks/check_reverse_jets.py
    python3 checks/check_reverse_domain.py
    python3 checks/check_dual_endpoints.py
    python3 checks/check_saturated_arc.py
    python3 checks/check_point_jets.py
    python3 checks/check_decrement_orders.py
    python3 checks/check_decrease_ratio.py
    python3 checks/check_joint_rigidity.py
    python3 checks/check_closed_horizon.py
    python3 checks/check_closed_extension.py
    python3 checks/check_larger_extension.py
    python3 checks/check_closed_identities.py
    python3 checks/check_exact_progress.py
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

The first thirty-one scripts check the new identities, rational witnesses,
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
related two-component local description. The [one-step result](local-control.md)
uses his prescribed-step control set and scalar branches. It distinguishes the
realization on thin convex neighborhoods from the additional restrictions
on objectives that blow up at their finite boundaries. The comparisons here track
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

[Adeoye and Bemporad](https://arxiv.org/abs/2309.01781) use infimal
convolution for self-concordant smoothing. The [realization proof](realization.md)
also restores prescribed finite jets. For the [progress bound](progress.md),
the extra datum is a lower bound for the decrement on a complete ray
segment up to its minimizing point. A residual at that point supplies
such a lower bound, independently of the initial decrement.

The [consecutive ratio](ratio.md) and [joint bound](joint.md) concern
two consecutive exact searches and the limit of small initial decrement.
The parabolic comparison is inside the triangle of those searches.
The single-segment control in Hildebrand concerns a prescribed
damping coefficient. Its control set gives an upper bound here
for prescribed steps even though a thin local realization need not
have a closed extension. The distinction between the three classes
does not invalidate such an upper bound.

These comparisons are based on a targeted search. Priority across
the full literature has not been established.

## Remaining work

* The [three small-decrement orders](attained-order.md) do not identify
  the optimal cubic-loss constant for closed objectives or the optimal
  constants away from the asymptotic regime.
* The optimal exact-search tail threshold belongs to $[0.844,0.851311)$
  on existing trajectories if closedness is optional. The first comparison
  determines it. The corresponding interval with closedness imposed is
  $[0.87325,0.95656515)$. It remains to test realizability of near-extremal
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
