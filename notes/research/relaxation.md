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
