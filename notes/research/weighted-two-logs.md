# The sharp threshold for two logarithms with independent weights

Consider a sum of two logarithms of independent positive affine forms,
with coefficients at least one and an affine tilt. Assume positive
definite Hessian and that the global minimum and the exact ray minima
are attained. Then the optimal uniform decrement threshold for
nonincreasing exact Newton decreases is the **same** for this class
and for the two unit-weight logarithms. The threshold is the unique
critical zero described below and lies in

$$
 0.9623695308<\tau_{\log,2}<0.9623695309.
$$

At the threshold the only equality in the initial comparison is at
unit weights and the isolated signed start, up to interchange and
invertible affine reparametrization. This theorem concerns two
independent forms. It also gives a strict upper example for the larger
affine-slice class at decrement $0.9623695309$.

## Compact coordinates and both exact searches

In the two affine coordinates attainment forces the tilts to be
positive. Scale the coordinates so the objective, up to a constant,
is $\mu(x-\log x)+\nu(y-\log y)$ with $\mu,\nu\ge1$. An attained
minimum on an open convex restriction is stationary, so it is the
minimum on the whole quadrant. The same argument along each ray
shows that an attained restricted ray minimum has the same time.
The quadrant objective is closed in the extended sense and all
its sublevels are compact. In particular the upper example is in
the closed class, with full ray and global attainment.

Write $p=1-x$, $q=1-y$, $\lambda^2=\mu p^2+\nu q^2$, and swap the
coordinates so $\sqrt\mu|p|\ge\sqrt\nu |q|$. At a nonstationary start
put $w=(1+v^2)^{-1}$, $v=\sqrt\nu|q|/(\sqrt\mu|p|)$. The four sign
charts have

$$
 p=\sigma_1\lambda\sqrt w\,u,\qquad
 q=\sigma_2\lambda v\sqrt w\,z,\qquad
 0\le v,u,z\le1,
$$

where $u=\mu^{-1/2}$ and $z=\nu^{-1/2}$. Zero values of $u,z$ are
included only as continuous limits for the interval argument.
The time $t$ is the unique stationary time with positive slacks:

$$
 \frac{wt}{1+tp}+\frac{(1-w)t}{1+tq}=1,
 \qquad
 t=\frac2{1-p-q+\sqrt{(1+p-q)^2-4w(p-q)}}.
$$

Multiply by the slacks to obtain the quadratic. Its leading
coefficient is $p+w(q-p)-pq$, and the derivative at the feasible
root is positive. At active coordinate zero the formula agrees
with the one remaining coordinate. For use at artificial interval
corners with a vanishing share, the formula gives the one-sided
limit, possibly a slack pole of an inactive coordinate. To see
this, take interior shares to the endpoint in the quadratic formula.
For $p,q<1$, if $1-p-q\le0$, then $p,q>0$ and the leading coefficient
is positive, so the denominator is strictly positive even at either
share endpoint. If $1-p-q>0$ this holds directly. The stationary time
is nondecreasing in each of $p,q$ in the interior since the left
side is increasing in time and decreases when either raw coordinate
increases. In $w$ it is monotone, in the direction of $p-q$.
The bounds by interval corners therefore extend to all shares.

Define $K=1-t(1-p)$, $L=1-t(1-q)$, $P=pK$, $Q=qL$,
$M=wK^2$, and $N=(1-w)L^2$. The second time $T$ has the same formula
at $(P,Q)$ with share $M/(M+N)$, unless $M+N=0$, when the second
step is stationary. With

$$
 I(s)=\int_0^1\frac{1-r}{(1+rs)^2}\,dr
     =\frac{s-\log(1+s)}{s^2},\qquad
 A(p,t)=t-t^2 I(tp),
$$

the two decreases, divided by $\lambda^2$, are respectively
$F=wA(p,t)+(1-w)A(q,t)$ and $H=MA(P,T)+NA(Q,T)$.
The remaining residual divided by $\lambda^2$ is
$M I(-P)+N I(-Q)$, and $\lambda_1^2=\lambda^2(M+N)$.

## Weight domination and continuation certificate

The checker covers $\lambda\in[0.953,0.96236956]$ and the three
independent unit intervals of the chart in each sign combination.
It encloses $t,T$ by the monotone corner method. At fixed $t$,
$A(p,t)$ increases with $p$. At fixed $p$, it is concave in $t$
with derivative $1-t/(1+tp)$, so its extremal test times are the
two endpoints and the clipped peak $1/(1-p)$. The normalized
first-decrease lower bound $1/[2(1+\lambda)]$ follows from the
standard damped comparison $\omega(\lambda)/\lambda^2$.
$ I $ decreases and $I'$ increases. Near zero, use their signed
Taylor series with absolute error at most $|s|^{12}/(1-|s|)$
after 12 terms, since both sets of coefficients are at most one
in absolute value.

Every comparison terminal box proves either $H-F<0$ or, in the
$(+,-)$ chart, domination by the **same** $(\lambda,v)$ with
$u=z=1$. For the latter box the code extends both weight coordinates
all the way to one and verifies strictly positive partial derivatives.
This proves strict domination if a weight differs from one. It is
also allowed to move to a face in a weight coordinate when the
corresponding partial derivative is strict. This preserves strict
domination or negativity, including when the new face itself has
unit weight. The dangerous chart never projects $\lambda$ or $v$
to a face, so its domination really preserves both parameters.
The other three charts prove strict negativity and can use every
coordinate in a face reduction. Interval derivative bounds and
mean-value estimates about box centers certify the remaining tests.

For the derivatives use $A_p=-t^3 I'(tp)$. The time derivatives
follow by implicit differentiation with positive denominator
$C=w/(1+tp)^2+(1-w)/(1+tq)^2$. In particular
$t_p=wt^2/[C(1+tp)^2]$, $t_q=(1-w)t^2/[C(1+tq)^2]$, and
$t_w=t^2(p-q)/[C(1+tp)(1+tq)]$. Both time derivatives disappear
from the partial derivatives of the decrease evaluated on the
same ray by stationarity. The dependence of the second ray on the
first time is included through $K,L,P,Q,M,N$.

The separate continuation certificate in each chart shows that
$\lambda_1\le0.953$ or that the remaining residual is at most
$0.815$. In either case the [affine-slice guarantee](slice-stationarity.md)
controls every later comparison. Starts below $0.953$ are already
covered by the same theorem.

## Exact critical-zero description

Let $G(\lambda,v)=\lambda^2(H-F)$ for $u=z=1$ in the $(+,-)$ chart.
On the strip $[0.96236950,0.96236956]$ the earlier angle verifier
establishes negativity on all other sign charts, and on
$v\notin(0.392,0.395)$ in this one. On the indicated angle interval
128 rational boxes prove $G_{vv}<-2$ and $G_\lambda>3$.
The angular derivative is positive at the left end and negative
at the right end. Thus each fixed decrement on the strip has a
unique maximizing angle in this interval, and its maximum is a
strictly increasing continuous function of the decrement. For the
angular second derivative the verifier differentiates each
stationarity identity twice, enclosing the derivative and second
derivative by division by the positive time derivative. It then
applies the chain rule to the actual logarithmic decreases.

At $0.9623695308$ use the test angle $v_0=0.393624296556$.
Concavity gives $\max_v G\le G(\lambda,v_0)+G_v(\lambda,v_0)^2/4<0$.
At $0.9623695309$, $G(\lambda,v_0)>2.88\cdot10^{-10}$ at the same angle. The
unique pair solving $G=G_v=0$ in this rectangle defines the
exact threshold. The critical angle is in $(0.39362426,0.39362432)$.
The old two-unit-log certificate covers decrements up to
$0.96236950$. Together with weight domination and continuation this
identifies the threshold for the full weighted two-log class, and
the strict endpoint comparison certifies the smaller closed
upper witness.

    python3 checks/check_two_log_threshold.py
    python3 checks/check_weighted_two_logs.py
    python3 checks/check_two_log_critical.py
