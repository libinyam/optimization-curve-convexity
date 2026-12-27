# Signed stationarity and linked intervals for the second length

## Charging axial excess to the signed projection

Use the normalization of the [diagonal stationarity
test](chord-gap.md), with $R-Tx\ge0$ and
$\Gamma=(R-Tx)/(Ty)$. Let $A_0=R/(1+R)$ be the axial gradient
change at the saturated forward model, $A=\int_0^R p^{-2}$
the actual change, and $G$ its transverse change. Exact
stationarity on the second ray says
$$
 K=G-\Gamma(A-A_0).
$$
In a proof of a positive stationary projection, the subtracted
axial excess can be charged to the same cubic that produces $G$.

With $F=1-p'\ge0$ and $W=(R-s)^2/[(1+s)^2(1+R)]$ as in the
chord-gap proof, one has
$$
 \epsilon\ge\int WF,\qquad
 A-A_0\ge \int W_A F,\qquad
 W_A(s)=(1+s)^{-2}-(1+R)^{-2}.
$$
The second bound follows by integrating
$p^{-2}-(1+s)^{-2}\ge 2(1+s-p)/(1+s)^3$ and exchanging the
integrals. For every $\lambda>0$, use $b^2\le2F$ to obtain
$$
 K\le \lambda\epsilon+
     \int_0^R\frac{2B(s)^2 I(s)^2}{\lambda W(s)+\Gamma W_A(s)}\,ds .
                                                        \tag{1}
$$
Indeed $2bBI-(\lambda W+\Gamma W_A)F$ is at most the
maximum of $2bBI-(\lambda W+\Gamma W_A)b^2/2$ over real $b$.
The endpoint zero in the denominator is of measure zero.

For a proposed loss budget $\epsilon_0>0$, the
[interior-defect bounds](diagonal-interpolation.md) already
supply piecewise right-node caps $C_j$ for $I/I_0$ in
$u=s(1+R)/(R(1+s))$ and the bound $B(s)/(1+s)\le e^\sigma$.
Then $I_0^2/W=1/(1+R)$ and
$$
 \frac{W_A}{W}=\frac2{R-s}-\frac1{1+R}
              =\frac{1+2/[R(1-u)]}{1+R}.
$$
This ratio increases in $u$ and decreases in $R$. In each
cell use its left node and the upper length in this ratio.
In the numerator use exactly the weights of the earlier
stratified proof. The checker evaluates (1) for three
positive rational multipliers around the optimal
unpenalized multiplier. It rounds the resulting upper
bounds outward.

To lower bound the loss at an initial box, first use the
absolute transverse bound to find $T\le T_+$ if
$\epsilon\le\epsilon_0$. The bound supplies a lower
$\Gamma\ge(R/T_+-x)/y$. Apply (1) with this value to improve
the upper bound on $T$. Two steps suffice to give the
stated verified examples, without choosing an additional
point outside the rays.

## Using the same second length in both determinant factors

In the [first-endpoint cut](ray-coupling.md), the bound on
the terminal reciprocal contains the term
$r+(a(U-T)-D)/v$ when its numerator added to $r$ is
nonnegative. The determinant contains a different factor
$1-v^2/(V^2E_1^2)$. These two occurrences refer to the same
second length $v$. Therefore on a proposed subinterval
$[v_-,v_+]$, use $v_+$ in the reciprocal bound and use
$v_-$ in the determinant. This maintains their dependence
and tightens the test as the intervals narrow. The upper
end of the whole length range uses the previously proved
sharp scalar gradient band and the original forward trial.

In addition, $z_1\le\omega^{-1}(Q_{2,+})$ for any certified
upper bound $Q_{2,+}$ on the second decrease. This follows
from comparing the full unit ball upper model at $X_1$
with the affine support at $X_2$. The corresponding
Bregman divergence is $D_f(X_1,X_2)=Q_2$, and the dual
norm of the gradient difference is at least its
second-ray axial component $z_1$. For a proposed
$T\le T_+$ and $v\le v_+$ this gives the further lower bound
$$
 \left|z_1-\frac{a(U-T)}v\right|
 \ge \max\left(0,\frac{a(U-T_+)}{v_+}
                   -\omega^{-1}(Q_{2,+})\right)
$$
if $U>T_+$. Use the maximum of this and the previous
one-sided bound when testing the reverse dual norm. In
the verifier $Q_{2,+}$ comes from $Q_2\le J_0-q$.
These are closed-class tests. The same tests apply if the
two used unit-ball and trial feasibility assumptions
hold directly.

The interval checker uses at most eight second-length
pieces for this step. In a retained start box with
$q\in[0.4388,0.43882]$, it certifies $\epsilon>1/50000$.
On that entire box the upper bound on $J_0-2q$ is below
$1/50000$, so the joint test excludes a failure on it.
The corresponding older comparison gives no certificate at
that proposed loss.

    python3 checks/check_ray_coupling.py

## A certified extension of the right-hand cost band

For the closed class with attained minima, at
$\lambda_N\le 0.874$ the same tests certify the entire band
$0.43895\le q\le0.439$. The checker uses row 7 of the
[transport comparison](reverse-domain.md), its tuned forward
trial, and the linked floor $0.5555$. Inside each starting
box the comparison asks for a diagonal loss strictly larger
than the rational upper bound on $J_0-2q$ over the portion
where the linked polynomial comparison would fail. The signed
stationarity and linked second-length tests certify this loss
on the boxes where the polynomial comparison needs it. The
complete verification uses 16,002 terminal boxes and includes
both stated cost endpoints. With the earlier bands, a failure
at $\lambda_N\le0.874$ still requires $0.4<q<0.43895$.

    python3 checks/check_tenth_corridor.py
