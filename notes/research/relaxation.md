# Numerical comparison of two endpoint conditions

This is an exploratory record. No solver output is used in the
[proof](coupled-rays.md). The [experiment](../../experiments/relaxed_rays.py)
uses the same variables and the signed transverse gradient component
$z=g^\top w$. The frame equations give $\dot z=2ab-cz$.
Use midpoint discretization in the clock $-a$, impose the matrix
contraction conditions at cell centers and require $J\ge2q$ at nodes.
The numerical search uses a finite box and a local optimizer.

The free endpoint has no orthogonality constraint. For the second version
impose $U=0$ at the end of the first ray and $z\ge V/(1+V)$ there.
The latter follows from integrating the lower curvature bound to the
stationary point of the second ray. The following numbers are local
objective values for minimizing the initial decrement.

| Cells | Free endpoint | Two rays |
| ---: | ---: | ---: |
| 60 | 0.82617502 | 0.84495927 |
| 120 | 0.82617377 | 0.84496162 |
| 240 | 0.82617349 | 0.84496225 |

Reproduce with Python 3, NumPy and CasADi (tested with 3.8.2 and its
bundled IPOPT).

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 experiments/relaxed_rays.py

These numbers do not prove a lower or upper bound. A feasible discrete
path need not solve the continuous inequalities, and even a continuous
matrix contraction path need not be the restriction of a Hessian field
on the triangle of the two rays. In particular the scalar lower models
for many distinct segments to the same endpoint can be almost tight
in the relaxation. A natural next constraint would couple the endpoint
gradients and Hessians forced by these segments. Independent constraints
at more points on just the first line leave that issue unresolved.

A separate numerical linear optimization suggested the rational spline
tables. The finite checker reads the tables directly and tests every
retained box, so the linear solver is not a dependency of the proof.

## One trial based at each end

For a closed objective and $Y=X_2$, put $e=\rho e_0$ and
$X-X_0=L e_0$. Then $\dot\rho=-u\rho$ and $\dot L=\rho$.
At the endpoint write $B=V_1/V_0$. Taking the best forward trial
in (F) for fixed $r$ in place of its tangent slope gives
$$
 q\ge \omega\left(\sqrt{\lambda^2+((z_1+r)B)^2}\right)-\omega_*(r).
$$
This follows by maximizing a linear function minus the radial upper
model on the open unit disk. The experiment uses $r=0,0.1,\ldots,0.5$.

Also try $W=X_1+x e_1+y w_1$, with $(x,y)=(-0.44,0.51)$.
Its displacement from the start has components
$$
 S=L_1+x\rho_1-y(U_0-L_1)/V_1,\qquad T=y/B,
$$
by $U_1=0$. The upper estimate at the end and lower estimate at the
start require
$$
 -q+z_1 y+\lambda S+\omega_*(\sqrt{x^2+y^2})
 -\omega(\sqrt{S^2+T^2})\ge0.
$$
For a free endpoint the numerator $U_0-L_1$ must be replaced by
$U_0-L_1-\rho_1 U_1$. The experiment uses only the orthogonal endpoint.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 experiments/relaxed_rays.py --closed

With 80 cells the forward trials alone gave 0.87504160 and adding
the trial at the other end gave 0.88259459. These are local objective
values in a discretization. With a fourth control for the remaining
cubic entry and the directional cubic bounds sampled at 42 equally
spaced angles in $[0,\pi)$, the latter objective becomes 0.88288339.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 experiments/relaxed_rays.py --cubic

No value from the discretization is a universal bound or an example.
In particular the improvement to [0.873](midpoint.md) is from the
midpoint cap and a forward trial. The [saturation obstruction](saturated-arc.md)
illustrates a restriction applying even in the continuous control problem.

## Two exact ways to use the reverse trial

The following are analytic necessary conditions, independent of IPOPT.
In the reverse inequality use the radial conjugate lower bound
$$
 \omega(\sqrt{S^2+T^2})\ge p S+\eta T-\omega_*(\sqrt{p^2+\eta^2}),
 \qquad p^2+\eta^2<1.
$$
For $p=\lambda$, set $x=0$ and minimize over $|y|<1$, using
$y=-(z_1-\eta/B)/(1+|z_1-\eta/B|)$. This gives
$$
 q+\omega(|z_1-\eta/B|)\le\omega_*(\sqrt{\lambda^2+\eta^2}).
$$
This projection, derived during the accompanying mathematical review, removes
the longitudinal frame variables. It weakens the full trial by
discarding the longitudinal discrepancy. No external model endorsement
is implied.

A stronger transport needs only one extra scalar state. Set $p=\lambda-g$
and use $x=-\kappa(1+d)$, $y=dV_1$ with fixed nonnegative $d,\kappa$
such that $s^2=\kappa^2(1+d)^2+d^2V_1^2<1$. Define $W$ by
$$
 X_1-\kappa e_1-X=W e,\qquad
 \dot W=-1+uW,\qquad W_1=-\kappa.
$$
Here $W$ is a scalar and not the trial point used above. Direct
substitution gives $S=(1+d)W_0-dU_0$, $T=dV_0$. Consequently
$$
 -d z_1 V_1\le
 G:=g((1+d)W_0-dU_0)-\eta d V_0+
 \omega_*(s)+\omega_*(\sqrt{(\lambda-g)^2+\eta^2})-q.
$$
For any $\nu\ge0$ subtract $\nu d(z_1 V_1-zV)$ from the comparison
$K$ of [(G)](closed-rays.md), with general multiplier $k$ on $q-D$.
Under a first-comparison failure this modified function starts at most at
$$
 J_0+(k-2)q+\mu(q+C_0-\alpha\lambda)V_0+\nu G
$$
and ends at least at $\mu\beta\rho V_1$. A comparison function
$L(a,U,V,W)$ therefore suffices if it dominates the displayed starting
bound, is strictly below the ending bound and satisfies
$$
 \dot L+ka+\gamma(a)\frac{UR+P}{1+R}
       +2(\mu\beta-\nu d)abV\ge0,
$$
where $P=uU^2-2bUV+cV^2$ as in (C) and $\dot L$ includes
$(-1+uW)L_W$. This follows by differentiation using
$d(zV)/d\ell=2abV$ and $J>2q$. The term
$\nu\omega_*(s)$ can equivalently be moved to the end by
subtracting it from both endpoint bounds, since $V_1$ is constant
along the comparison. Feasibility of $s<1$ must hold throughout
any endpoint interval on which this argument is used.

A trial spline with only separable terms in $W,W^2$ gave spurious
positive margins when intermediate values of $W$ were not tested.
Adding cross terms $WU,WV$ improved sampled margins on some bands
but has not given a rational covering of the full state space and
the endpoint ranges. No stronger threshold is inferred. The parabolic
tests in [the fourth-order proof](ratio.md) give another way to use
off-ray points, one that can also work inside an open triangle.

## Rejected routes and checks

* The scalar tilt and displacement searches were useful for locating
  candidates. Passing only their floating-point gradient tests is
  insufficient at the small margins of the shifted-log examples.
  The [extension](closed-extension.md) instead tests exact intervals
  and global derivative inequalities. On the mixed patch the cubic
  coefficient of the sextic need not be assumed negative. A discriminant
  test handles that case. A cubic joining term that changes abruptly
  to zero would only match through order two.
* Some trial splines passed the optimization grid and failed the rational
  tests near $t=1$ or near the largest decrement. Those fits were discarded.
  For a minimizing comparator the [finite distance bound](horizon.md)
  gives a rigorous smaller domain. For the upper residual estimates
  refinements near the largest starting angles were also useful.
* [Supplementary identities](../../checks/check_closed_identities.py)
  differentiate the piecewise logarithm independently at patch and
  seam samples, check the moving frame and the signed projection with
  $U_1$ free, compare endpoint and transport formulas at rational states
  with symbolic spline data, and sample tensor interpolation and both
  subdivision halves. The global sign checks are separate. No external
  proof assistant or independent reviewer endorsement is implied.

## Follow-up from the joint tradeoff and delayed comparison

The targeted literature check compared the prescribed-step control in
Hildebrand (arXiv:2003.08650), single-step decrease bounds in Ivanova
and Hildebrand (arXiv:2202.06909), and the univariate interpolation
in Rubbens et al. (arXiv:2506.22764). The [joint result](joint.md)
uses a weighted family of two-step comparisons inside the actual
convex triangle. A separate symbolic audit re-expanded (T) into (U).
The uniform $O(L^2\log(1/L))$ discrepancy in $H[D,W]$ is multiplied
by a weight of order $L^2$ and integrated over length $L$. The
$O(L^5\log(1/L))$ error is therefore $o(L^4)$.

The sampled forward fits for moving the immediate closed guarantee
past 0.873 lost their margin on finer grids. The reverse constraint
still lacks a certified comparison on the full set of reachable
states. The improved delayed bounds come from comparisons with the
attained minimizer. They leave the immediate comparison open.

Adding a positive rank-one quadratic, a third affine log, and a
single switched scalar curvature to two logarithms did not improve
the closed witness in local numerical trials. Failure of a sampled
fit gives no exclusion theorem for these families. In the
[larger polynomial extension](larger-extension.md), tests at
$m=26,27$ did not pass the same mixed-region coefficient checks at
$t=1/(u(u-1))$. The accepted $m=25$ data are certified independently
of the numerical proposals.

## Dual endpoint envelopes in the sampled comparison

For an intermediate first-ray point put
$L_r=(L_1-L)/\rho$, $\rho_r=\rho_1/\rho$ and $B=V_1/V$.
For the chord from its gradient to the terminal gradient the two
dual lengths and the pairing in the [dual endpoint test](dual-endpoints.md)
are
$$
 M^2=a^2+(z_1B-z)^2,\quad
 N^2=(a\rho_r)^2+(z_1-z/B+a(L_r-U)/V_1)^2,\quad \Pi=aL_r .
$$
Here $w_1=(L_r-U)e/V_1+w/B$ in the moving frame, where $w$
is the transverse unit vector.
The scalar reciprocal curvature endpoint feasibility and gradient
integral bounds give
$$
 |M-N|\le MN,\quad (M+N-\Pi)(M+N+MN)\le4MN,\quad
 (M+N+\Pi)(M+N-MN)\le4MN .
$$
The last condition is automatic if $M+N-MN\le0$. Otherwise it
follows by integrating the upper curvature envelope from the two
ends of the dual chord.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 experiments/relaxed_rays.py --dual
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 experiments/relaxed_rays.py --dual --cubic

On the 80-cell grid the dual tests increased the local objective
with forward trials from 0.87504160 to 0.87717948
(0.87736331 with the sampled cubic constraints). The tested
reverse trial kept its previous objective, 0.88259459
(0.88288339 with sampled cubics). These are numerical comparisons
of relaxations. No bound on the optimal Newton threshold follows
from their solver objectives.

## Two-power profiles and further reverse trials

The [two-power extension](power-extension.md) replaces $1-x$ by
$1-x^{20}$ and uses a slightly smaller coupling than the
unconstrained shift-maximizing weight. A mixed-region Newton
endpoint then improves the bounds for both comparisons. Using
the full mixed patch of the earlier profile also improves the
halving example. This identifies the agreement-rectangle
constraint in the earlier witness search as a consequential
restriction, especially for halving.

The axial mixed-region test rejected the trial piecewise-linear
pulses concentrated near the seam and the tested mixtures of a
certified pulse with a higher-degree pulse. The second pulse
improved the nominal shift while increasing the axial cubic
before the seam. The reflected Fenchel conjugate of the complete
two-power extension and its explicit outer formula were also
tested numerically. The resulting feasible candidates had
higher decrements than the certified primal witnesses.

For a three-state reverse comparison we replaced the initial
longitudinal state $W_0$ in the projected reverse trial by a
cost-dependent scalar cap derived from (AX). With the tested
trial parameters, the sampled optimization typically set the
reverse multiplier to zero. Denser first-ray grids exposed
the motion boundary at small $a$ and near spline knots. The
tests at $0.874$ left retained boxes unverified. They include
boxes where the reflection inequality, rather than the trace
bound, was active.

The trace restriction follows by testing the planar cubic at
$(\sqrt{3}/2,\pm1/2)$ and averaging. In the frame of (C) it gives
$|u+c|\le8/(3\sqrt{3})$. Together with matrix contraction it
bounds the support function for coefficients $(d_1,d_2,d_3)$ by
the larger of $N$ and $0.77|d_1+d_3|+0.23N$, where
$N=\sqrt{(d_1-d_3)^2+d_2^2}$. This follows by writing the
matrix as a scalar part of magnitude at most $0.77$ and a
trace-free part whose norm plus the scalar magnitude is at most
one. The tested reflection constraints remain unchanged by that
restriction.

The [axial shear inequality](axial-shear.md) makes the
longitudinal and transverse bounds dependent: achieving the
scalar minimum cost forces $U=T$. The cubic modulus in that
result applies to continuous ray data. The spline trials and
conjugate witness searches above are numerical evidence.

The next comparison used the exact switch weights and the new
[fixed-cost length bounds](arc-cost.md). At $\lambda\le0.874$ the
Bernstein certificate excludes a first failure for $q\le0.3995$
and $q\ge0.44$, where $q$ is the first exact-line decrease. The
standalone shear-deficit test did not discard the first retained
motion boxes of the earlier $0.874$ trial. The remaining middle
cost interval calls for more information linking the two rays.
Sampled vertical perturbations of the current closed extension
failed the sampled self-concordance test. Those trials give no
lower bound on the best possible closed extension.

The diagonal-chord approach uses stationarity of the second
search to bound the slack of the scalar lower model at the first
start. The [proof and rational exclusions](chord-gap.md) are
independent of the numerical spline design. Two previously
retained start boxes have a certified loss above $10^{-4}$.
The complete endpoint metric also gives a
[narrower motion corridor](spectral-rays.md).

Trying an off-ray Dikin point at each position of the first ray
gives local upper and lower bounds on the comparison potential.
Those bounds did not address the first unresolved initial boxes
in the tested $0.874$ middle bands. Raising the potential near its
initial endpoint could improve the starting sign but introduced
motion failures around axial decrements $0.71$–$0.73$. The retained
boxes in these trials are gaps of the certificates, not objective
counterexamples.

The interior reciprocal interpolation test refines the diagonal
stationarity bound with 16 rational mass intervals. It certifies
the additional left-cost interval through $q=0.4$ at $0.874$.
The shared endpoint test also proves positive loss at a retained
middle-band box where the signed diagonal estimate alone gives zero.

Extending the previous potential directly to $0.8733$ leaves an
initial comparison box near $(a,t,w)=(0.8733,0.784751,0.671875)$.
A trial extending the right band down to $0.4385$ at $0.874$
also leaves an initial box, near $(0.874,0.788764,0.693357)$.
An uncovered box records a gap in the certificate and gives no
realizable objective by itself. The complete shared $H_2$ system
in the coupling note is an analytic necessary system; the checked
middle-box exclusion uses its first endpoint subset.
