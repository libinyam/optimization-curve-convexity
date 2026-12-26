# Closedness strictly improves the exact-search tail threshold

Independent proof under the [Newton assumptions](README.md).

**Theorem.** Consider an attained trajectory of exact Newton line search. If
$\lambda_N\le0.87$ and the open ball of radius $0.538$ in the Hessian
norm at $X_N$ is feasible, then $\delta_{j+1}\le\delta_j$ for every
$j\ge N$. In particular this holds for closed objectives.
Without any ball assumption, $\lambda_N\le0.87$ guarantees the
same inequalities for $j\ge N+1$.

Thus in every dimension at least two the optimal closed-class threshold
lies in $[0.87,0.9569655)$, strictly above the threshold in
$[0.844,0.851311)$ when arbitrary open restrictions are allowed.

Renumber the starting index as zero. We first prove the result up to
$0.86$, then use narrower cost intervals to reach $0.87$. By [the two-ray theorem](coupled-rays.md) only a failure
$\delta_1>q=\delta_0$ at $0.844<\lambda\le0.86$ remains possible.
In that case $0.31<q<0.59$, by the failure cost and the bound
$r_1\le0.59$. Use the plane, notation and frame of (C) with $Y=X_2$.
Write $z=g^\top w$ for the signed transverse gradient. Subscripts zero
and one indicate the start and end of the first ray.

## A trial off both rays

Take $\alpha=0.37$, $\beta=0.39$, $\rho=0.27$, $C_0=0.27843$ and
$s=\sqrt{\alpha^2+\beta^2}<0.538$. Only feasibility of
$W=X_0+\alpha e_0+\beta w_0$ is needed. In the closed case this
follows by the scalar upper bound along the segment, which precludes
boundary blow-up at a displacement of norm less than one in the starting metric.
By orthogonality $Y-X_1=-V_1 w_1$. Comparing this with
$Y-X_0=U_0 e_0-V_0 w_0$ shows that $w_0-(V_1/V_0)w_1$ is parallel
to the first ray. Thus the signed component of $W-X_1$ along $w_1$
in the Hessian metric at $X_1$ is $\beta V_1/V_0$.
Using stationarity along that ray at $X_1$, we get
$$
 f(X_1)+z_1\beta V_1/V_0+\omega(\beta V_1/V_0)
 \le f(W)\le f(X_0)-\alpha\lambda+\omega_*(s).
$$
For $d\ge0$ use $\omega(d)\ge\rho d-\omega_*(\rho)$, by minimizing
$\omega(d)-\rho d$. Since $\omega_*(s)+\omega_*(\rho)\le C_0$,
$$
 \beta(z_1+\rho)V_1\le (q+C_0-\alpha\lambda)V_0. \tag{F}
$$
This uses one transverse trial on the opposite side of the first ray
from the second step. A thin open triangle need not contain that trial.

## Transport of the signed component

Differentiating orthonormality gives $\dot w=-2b e-cw$ within the
plane. In arc length $\ell$ this gives $\dot z=2ab-cz$ and $\frac{d}{d\ell}(zV)=2abV$.
For $\mu>0$ and a scalar $v$, put $k=2-\mu v$. With the same type
of nondecreasing spline $0\le\gamma(a)\le1$ as in (C), define
$$
 K=\gamma(a)(J-2q)+k(q-D)+\mu\beta\big((z_1+\rho)V_1-zV\big).
$$
We have $z_0=0$ and $J>2q$ along the ray. Thus (F) gives
$$
 K_0\le J_0+\mu\big[(C_0-\alpha\lambda)V_0+q(V_0-v)\big],
 \qquad K_1\ge\mu\beta\rho V_1 .
$$
In particular $k$ multiplies the remaining decrease, while the
comparison inside the first term of $K$ still uses $2q$.
Since $a$ decreases, it suffices to find $L$ with
$$
 L_0\ge J_0+\mu\big[(C_0-\alpha\lambda)V_0+q(V_0-v)\big],\qquad
 L_1<\mu\beta\rho V_1,
$$
$$
 \dot L+ka+\gamma(a)\frac{UR+P}{1+R}+2\mu\beta abV\ge0. \tag{G}
$$
Indeed the last inequality gives $\dot L\ge\dot K$, contradicting
the two endpoint conditions.

## Rational checks

Use the spline representation and Bernstein tests of (C) with
$T=0.86$ and $n=15$. The table specifies the full data apart from
the spline coefficients.
$$
\begin{array}{c|c|r|r|r}
 \text{file stem}&q\text{ range}&\mu&v&\text{terminal boxes}\\ \hline
 \text{closed0}&[0.31,0.38]&0.70&1.10&4588\\
 \text{closed1}&[0.38,0.43]&0.60&1.25&3271\\
 \text{closed2}&[0.43,0.59]&0.48&1.40&3716
\end{array}
$$
With $l$ the left endpoint of a row, (D) holds with $b_0=l$
because $J>2q$ and $q-D\ge\omega(a)$. At the start $J_0>2l$,
so one may use $Z=0$ and $b_0=2l-\omega(T)$ in (D), rounded down.
Check both endpoints of the interval of $q$ at the start by affinity.
At the end impose $U=0$. In (G) the coefficient of $b$ in (C)
gains $2\mu\beta aV$. After multiplication by $1-t$ this adds
$2\mu\beta a t y$, preserving the polynomial degree bounds. The
endpoint adjustments are affine in $V$ with coefficients affine in $a$.
The checker bounds $s$ above by an integer square root rounded up,
then checks $C_0$ by the rational logarithm estimates of (C).
This proves the first stage.

## From 0.86 to 0.87

For $0.86\le\lambda\le0.87$ first take the true minimizer as
comparator in (C), with $k=1$, $m=b_0=0.61$. The table band7 uses
$T=0.87$, $n=12$ and the full angular interval at the end.
The 496 terminal boxes give $r_1\le0.61$. Any failure has initial
residual greater than $2(0.31)=0.62$. Thus all later comparisons
are settled even without an off-ray trial. For smaller decrements
use the earlier delayed guarantee.

A failure at the first comparison now requires $0.31<q<0.61$.
Under the ball hypothesis apply (F) and (G) with the same
$\alpha,\beta,\rho,C_0$, but with $T=0.87$, $n=18$ and the
following choices in increasing order of cost.
$$
\begin{array}{c|c|r|r|r}
 \text{file stem}&q\text{ range}&\mu&v&\text{terminal boxes}\\ \hline
 \text{band0}&[0.31,0.36]&0.79&0.51&5886\\
 \text{band1}&[0.36,0.39]&0.70&0.89&7773\\
 \text{band2}&[0.39,0.41]&0.64&1.15&5615\\
 \text{band3}&[0.41,0.43]&0.60&1.32&4773\\
 \text{band4}&[0.43,0.46]&0.57&1.49&3237\\
 \text{band5}&[0.46,0.50]&0.54&1.68&4559\\
 \text{band6}&[0.50,0.61]&0.55&1.55&2620
\end{array}
$$
Every table uses the same endpoint, differential and pruning tests as
above, including both endpoints of its cost interval and both boundary
values of $\lambda$. This excludes the first failure.

The strict separation follows from
[the open triangle](triangle.md) and the closed upper bound from [the closed extension](closed-extension.md).

Run with Python 3, NumPy, SymPy and assertions enabled.

    python3 checks/check_closed_rays.py
    python3 checks/check_closed_band.py

The [coefficient tables](../../checks/ray_certificates/) and integer tests are independent of the numerical optimizer.
