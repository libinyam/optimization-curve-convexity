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
values in a discretization. They neither certify improvements over
0.87 nor exhibit actual counterexamples. To use the extra trial for a
proof one still needs to control the two frame variables and endpoint
ratios in the differential comparison.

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
