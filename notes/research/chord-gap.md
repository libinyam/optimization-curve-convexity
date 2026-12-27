# Second-search stationarity forces a gap in the first lower model

Let $X_0,X_1,X_2$ be successive attained exact searches for a
standard self-concordant objective with positive Hessian. No
closedness or attained global minimum is needed. Take the initial
Hessian as the Euclidean metric, with $e,w$ the initial first-ray
frame and $g_0=-a e$. Write
$$
 X_1-X_0=T e,\quad X_2-X_0=Ue-Vw,\quad R=\sqrt{U^2+V^2},\quad
 J_0=aU-\omega(R),\quad q=f(X_0)-f(X_1).
$$
Assume $V>0$, with the sign of $w$ chosen accordingly. Define the
lower-model loss on the diagonal chord by
$$
 \epsilon=f(X_2)-f(X_0)-g_0^\top(X_2-X_0)-\omega(R)\ge0.
$$
If $\delta_1>q$, then $2q<J_0-\epsilon$.

**Proposition.** Suppose $R-TU/R\ge0$ and put
$$
 K=\frac{R}{T V}\left(\frac{R^2}{1+R}-aU
                         + T\Big(a-\frac{U}{1+R}\Big)\right).
$$
For any $\epsilon_0\in(0,1/12)$ define $\eta=(12\epsilon_0)^{1/3}$
and $\sigma=\sqrt{\epsilon_0\eta}/(1-\eta)$. If
$$
 K>0,\qquad K^2>\frac{8\epsilon_0 e^{2\sigma}}{3(1-\eta)^4}
                      \left((1+R)^2-\frac{1}{1+R}\right), \tag{1}
$$
then $\epsilon>\epsilon_0$. At a failed first comparison,
$2q<J_0-\epsilon_0$ holds in this case. In particular any state
with $K>0$ has a strictly positive diagonal chord loss.

**Proof.** Put $n=(Ue-Vw)/R$, $m=(Ve+Uw)/R$. Write the diagonal
chord as $X_0+t n$, $0\le t\le R$. Let $p(t)=(n^\top H(t)n)^{-1/2}$
and $P(t)=1+t$. Then $p(0)=1$, $|p'|\le1$, $p\le P$, and
$F=1-p'\in[0,2]$. Integrating the scalar curvature excess gives
$$
 \begin{aligned}
 \epsilon&=\int_0^R(R-t)(p(t)^{-2}-P(t)^{-2})\,dt\\
 &\ge\int_0^R W(s)F(s)\,ds,
 \qquad W(s)=\frac{(R-s)^2}{(1+s)^2(1+R)}.
 \end{aligned} \tag{2}
$$
The lower bound uses $p^{-2}-P^{-2}\ge 2(P-p)/P^3$ and exchanges
integrals. For $s\le t$ the weight $W(s)$ is at least
$(t-s)^2/(1+t)^3$, since $(R-s)^2/(1+R)$ increases with $R\ge s$.
At fixed mass $d(t)=\int_0^t F$, its least second moment about
$t$ fills $[t-d(t)/2,t]$ with density two. Hence
$\epsilon\ge d(t)^3/(12(1+t)^3)$. If $\epsilon\le\epsilon_0$, then
$p(t)\ge(1-\eta)(1+t)$ on the entire chord and
$\int F=d(R)\le\eta(1+R)$. Moreover,
$$
 \begin{aligned}
 \int_0^R\left(p(t)^{-1}-P(t)^{-1}\right)dt
 &\le\frac{1}{1-\eta}\int_0^R\frac{d(t)}{(1+t)^2}\,dt\\
 &=\frac{\int_0^R \sqrt{W(s)}F(s)\,ds}{(1-\eta)\sqrt{1+R}}
 \le \sigma .
 \end{aligned} \tag{3}
$$

Use the oriented moving frame $(p n,\widetilde w)$ on the
chord, with $\widetilde w$ initially $m$. Decompose $m$ into its
moving longitudinal and transverse components $(A,B)$. In
intrinsic length, $\dot B=cB$ and $\dot A=uA+2bB$, where
$u=-p'$. Thus $B(t)\le (1+t)e^\sigma$ by (3), and
$\frac{d}{dt}(pA)=2bB$. Since $pA(0)=0$ and
$H[n,m]=p^{-2}(pA)$, the transverse gradient change is
$$
 (g_2-g_0)^\top m=2\int_0^R b(s)B(s)I(s)\,ds,
 \qquad I(s)=\int_s^R p(t)^{-2}dt.
$$
By the matrix contraction bound $b^2\le1-p'^2\le2F$.
In addition, $I(s)\le(1-\eta)^{-2}I_0(s)$ with
$I_0(s)=1/(1+s)-1/(1+R)$, and $I_0(s)^2=W(s)/(1+R)$.
Applying Cauchy–Schwarz with weight $W$ and using (2) gives
$$
 |(g_2-g_0)^\top m|^2
 \le \frac{8\epsilon_0 e^{2\sigma}}{3(1-\eta)^4}
                      \left((1+R)^2-\frac{1}{1+R}\right).
$$
The zero of $W$ at the terminal point does not affect the
integral since the ratio used here is bounded.

By the second exact search, $g_2^\top(X_2-X_1)=0$.
The axial and transverse components of $X_2-X_1$ in $(n,m)$
are $R-TU/R\ge0$ and $-TV/R<0$. The axial gradient change
$(g_2-g_0)^\top n=\int_0^R p^{-2}dt$ is at least $R/(1+R)$.
Substituting these into stationarity gives $(g_2-g_0)^\top m\ge K$.
This contradicts the estimate when (1) holds, proving the claim.

For the rational test, bound $T$ below and above using
[the sharp first-ray distance at fixed cost](arc-cost.md), with
$q$ over its current band. Use $e^{2\sigma}\le1/(1-2\sigma)$
when $2\sigma<1$, rounding the square and cube roots outward.
A certified loss is subtracted from the upper bound for $J_0$
before taking the upper endpoint of the admissible $q$ interval.

    python3 checks/check_chord_gap.py

## Sharp leading transport constant on a local chord

For fixed $R$, the coefficient of $\epsilon$ in the squared
transverse bound tends to
$$
 \frac{8}{3}\left((1+R)^2-(1+R)^{-1}\right).
$$
This limit is sharp for isolated chord data on convex open
neighborhoods, without prescribing two searches. Indeed take a
nonnegative smooth cutoff $\chi$ supported away from $R$ and set
$f_0=(\chi(1+s)I_0/W)^2$. For a parameter $\tau\downarrow0$, prescribe
$u=-1+\tau^2 f_0$, $c=-u$, $b=(1-u^2)^{1/2}$ and the remaining
cubic entry $-b$. The normalized binary cubic is a harmonic of
amplitude one. Multiply all four entries by $1-\tau^3$ to obtain
strict self-concordance. This changes $1-p'$ only by $O(\tau^3)$.
For a fixed smooth cutoff and small $\tau$ the data are smooth and
have compatible jets. The [local realization](local-control.md)
then gives a standard self-concordant objective on a convex tube.
In fixed affine chord coordinates,
$$
 \epsilon=\tau^2\int W f_0+O(\tau^3),\qquad
 (g_2-g_0)^\top m=2\sqrt2\,\tau\int(1+s)I_0\sqrt{f_0}+O(\tau^2).
$$
The first comes from expanding (2) before its inequality and the
second from the exact transport integral, since $B\to1+s$ and
$I\to I_0$. Letting the cutoff tend to one after taking the
small-$\tau$ limit gives equality in the limiting Cauchy–Schwarz
bound. This construction does not claim sharpness for a closed
objective or a chord connecting two attained Newton searches.

The same loss budget also bounds the axial excess, so it can
exclude a sufficiently negative $K$. If $\epsilon\le\epsilon_0$,
then by integrating $p^{-2}-P^{-2}\le 2d/((1-\eta)^3P^3)$ and
using (2),
$$
 0\le (g_2-g_0)^\top n-\frac R{1+R}
 \le \frac{(1+(1+R)^{-1})\sqrt{\epsilon_0\eta}}{(1-\eta)^3}=:H.
$$
Indeed the integrated weight multiplying $F(s)$ is at most
$(1+(1+R)^{-1})\sqrt{W(s)/(1+R)}/(1-\eta)^3$.
When $\Gamma=(R^2-TU)/(TV)\ge0$, stationarity gives the exact
identity $(g_2-g_0)^\top m=K+\Gamma((g_2-g_0)^\top n-R/(1+R))$.
Consequently the interval $[K,K+\Gamma H]$ must intersect the
symmetric transverse-bound interval in (1). The checker above
uses only its positive-side exclusion.
