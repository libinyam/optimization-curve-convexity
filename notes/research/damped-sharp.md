# Sharp damped threshold and asymptotic cost of a block

Independent research proof · [Assumptions and index](README.md) · [Paper](../../paper/main.pdf) · [Source](../../paper/damped-sharp.tex)

For a scalar example put $`f_2(x)=-\log x-\log(1-x)+2x`$ on $`(0,1)`$. Adding independent Euclidean quadratic coordinates initialized at zero leaves the direction $`(d,0)`$, the decrement and the decreases unchanged, since the new Hessian is block diagonal. The new third derivative is that of $`f_2`$ and the squared local norm can only increase. Thus the scalar result lifts to all dimensions.

## The scalar obstruction

**Theorem (damped unbounded blocks).**  For every $`d\ge1`$ a single function admits globally feasible damped trajectories with $`\delta_0<\cdots<\delta_L`$ for each $`L\ge1`$.

**Proof.**  Take $`f_2(x)=-\log x-\log(1-x)+2x`$ on $`(0,1)`$ with unique minimizer $`1-1/\sqrt2`$. The logarithms give self-concordance, boundary blow-up and a positive Hessian. Write $`x=1-e`$ near the right endpoint. Put $`A=1-2e+2e^2`$, $`B=1-2e^2`$. Then

$$
 d=-e(1-e)B/A,\qquad \lambda=B/\sqrt A=1+e+O(e^2),\qquad
 E(e)=e-d/(1+\lambda)=\tfrac32 e+\tfrac14 e^2+O(e^3).
$$

The damped map sends $`e`$ to $`E(e)`$ and the decrease is

$$
 \log(E/e)+\log((1-E)/(1-e))+2(E-e)=\log(3/2)+\tfrac23 e+O(e^2).
$$

This extends analytically to $`e=0`$ with positive derivative. Choose $`\epsilon>0`$ so the decrease increases strictly and $`e<E(e)<2e`$ on $`(0,\epsilon)`$. Taking $`0<e_0<2^{-(L+1)}\epsilon`$ proves the claim. All later steps exist by closedness. Use the quadratic lift for $`d>1`$.

This independent proof uses a moving local frame, as in Hildebrand's analysis of the next decrement [on step lengths](https://arxiv.org/abs/2003.08650). We need a joint bound involving the actual function decrease. The polynomial comparison below is proved directly. It does not require solving an optimal-control problem.

**Theorem.**  On any existing damped trajectory, including on an open domain without boundary blow-up, $`\lambda_N\le1`$ implies $`\delta_{k+1}\le\delta_k`$ for $`k\ge N`$. The threshold $`1`$ is best possible in every dimension. Moreover any block of length $`L`$ from $`x_n`$ satisfies

$$
 L\log(3/2)\le r(x_n)+\frac{10}{19}\left((23/20)^2-1\right).
$$

The coefficient of $`L`$ is sharp even for one fixed scalar function.

## A moving frame.

Write $`\lambda>0`$ for the starting decrement, $`v=d/\lambda`$, $`s=\lambda/(1+\lambda)`$ and $`x(q)=x+qv`$ for $`0\le q\le s`$. Use $`H=\nabla^2 f(x(q))`$, $`g=\nabla f(x(q))`$, $`h=\sqrt{v^\top H v}`$ and intrinsic length $`d\ell=h\,dq`$. A dot denotes $`d/d\ell`$. Define

$$
 e=v/h,\quad t=(s-q)h,\quad a=-g^\top e,\qquad
 z^2=g^\top H^{-1}g-a^2,\quad z\ge0.
$$

All local inner products below use $`H`$. Choose a unit $`w`$ perpendicular to $`e`$ such that $`H^{-1}g=-ae+zw`$ when $`z>0`$. In dimension one we can add a dummy quadratic coordinate. Put

$$
 M=\begin{pmatrix}u&b\\b&c\end{pmatrix}
 =\tfrac12 D^3f[e,\,\cdot\,,\,\cdot\,]\big|_{(e,w)},\qquad -I\preceq M\preceq I.
$$

For clarity, the mixed derivative estimate follows by maximizing $`|T[p,r,r]|`$ over unit vectors for the symmetric trilinear form $`T=D^3f/2`$. Choose a maximizing pair with the largest $`|\langle p,r\rangle|`$, changing signs to give a nonnegative inner product and positive value $`m_0`$ (the zero form is trivial). Stationarity gives $`T[\cdot,r,r]=m_0p`$ and $`T[p,r,\cdot]=m_0 r`$ under the metric identification. If $`p\ne r`$, the unit vector $`j`$ along $`p+r`$ satisfies $`T[r,j,j]=m_0`$ and $`\langle r,j\rangle>\langle p,r\rangle`$, a contradiction. Thus the diagonal self-concordance bound suffices.

Differentiating the definitions, using $`\dot g=He`$ and $`\dot h=uh`$, gives

$$
 \dot t=-1+ut,\qquad \dot a=-1-ua,\qquad
 \tfrac{d}{d\ell}z^2=4abz-2cz^2,\qquad
 \frac{d}{d\ell}f(x(q))=-a.
$$

These identities also hold at $`z=0`$ with arbitrary perpendicular $`w`$. Initially $`(t,a,z)=(s,\lambda,0)`$. Throughout the segment

$$
 0\le t\le s<1,\qquad a\ge\frac{t}{1-t}.
$$

Indeed $`t`$ decreases, and $`B=(1-t)a-t`$ starts at zero and satisfies $`\dot B=(1-u)(a+t)=(1-u)(B+2t-t^2)/(1-t)`$. If $`\lambda\le1`$ then also $`a\le1`$ by $`\dot a\le a-1`$. At the endpoint $`t=0`$ and $`\lambda_+^2=a^2+z^2`$.

## Two polynomial comparisons.

Write $`U(l)=(l-1)l/(1+l)+\log(1+l/(1+l))`$. The lower Hessian bound $`h(q)\ge1/(1+q)`$ gives $`\delta\le U(\lambda)`$ by integration. For either of the following triples $`(m,T,R)`$, when $`s\le T`$ we claim

$$
 \lambda_+^2+m\big(U(\lambda)-\delta\big)
 \le A_0^2+4s^3(1-A_0)_+^2,\qquad A_0=2\lambda s,
 \tag{D1}
$$

where $`(v)_+=\max(v,0)`$. The triples are

$$
\begin{aligned}
 m=3,\quad T&=\tfrac12,&
 R(t)&=1-2t+(18t^2-46t^3+29t^4)/20,\\
 m=\tfrac{19}{10},\quad T&=\tfrac{23}{43},&
 R(t)&=1-2t+(97t^2-228t^3+252t^4-133t^5)/100.
\end{aligned}
$$

Set $`A=(1+t)a-t`$, $`D=(a-1)t+\log(1+t)`$ and

$$
 V=A^2+4t^3(1-A)_+^2+z^2/R(t)-mD.
$$

We prove $`\dot V\le ma`$. This gives (D1) by integration since $`D`$ starts at $`U(\lambda)`$ and ends at zero. Write

$$
\begin{aligned}
 P&=2(A-4t^3(1-A)_+)(a+t)-mt^2/(1+t),&
 S&=12t^2(1-A)_+^2,\\
 J&=2R-(1+t)R',& K&=-2R-(1-t)R',\qquad F=2P+(1-t)S .
\end{aligned}
$$

The scalar inequalities needed for $`0\le t\le T`$, $`a\ge t/(1-t)`$ are

$$
 R>0,\quad K\ge0,\quad J>0,\quad F\ge0,\qquad
 \sqrt{JF}+\sqrt{(1+t)SK}\ge4a. \tag{D2}
$$

Indeed $`\dot A=-(1+u)(a+t)`$ and $`\dot D=-a-(1+u)t^2/(1+t)`$. Thus $`ma-\dot V`$ equals

$$
 P(1+u)+(1-ut)(S-R'z^2/R^2)+2cz^2/R-4abz/R .
$$

This is affine in $`M`$. By diagonalizing and taking convex combinations, it suffices to test $`I,-I`$ and matrices with $`c=-u`$, $`u^2+b^2=1`$. For the latter, the terms independent of $`b`$ interpolate between $`F+Kz^2/R^2`$ at $`u=1`$ and $`(1+t)S+Jz^2/R^2`$ at $`u=-1`$. Their weighted arithmetic mean is at least $`|b|`$ times the square root of their product, which in turn is at least $`|b|(z/R)(\sqrt{JF}+\sqrt{(1+t)SK})`$ by Cauchy--Schwarz. For $`I`$ the expression only increases compared with $`u=1,c=-1`$. For $`-I`$ it is nonnegative since $`-(1+t)R'-2R\ge K\ge0`$.

## Exact verification of (D2).

Use $`k=8`$ for the first triple and $`k=7`$ for the second. On $`[0,T]`$ the following polynomials are respectively positive, nonnegative and nonnegative:

$$
 R,\qquad 12(1+t)K-k^2t^2,\qquad
 E=J(2(1+t)^2-mt^2)-8(1+t).
$$

In particular $`J>0`$. For $`a\ge1`$ one has $`S=0`$ and $`P\ge a^2(2(1+t)-mt^2/(1+t))`$, so $`JF\ge16a^2`$. For $`a\le1`$ necessarily $`t\le1/2`$. In this range the polynomial

$$
 (1-t)^2(1+t)\big[J F-(4a-kt^2(1-A))^2\big],
 \qquad a=\frac{t+(1-2t)y}{1-t},\quad 0\le y\le1,
$$

with $`(1-A)_+=1-A`$, is nonnegative. These tests imply (D2).

Here are reproducible details of the finite arithmetic. Use $`t=Tx`$ in the first two tests, $`t=T(i+x)/4`$ in $`E`$, and $`t=(i+x)/8`$ in the last test, $`i=0,1,2,3`$. In each resulting polynomial $`\sum c_{jl}x^j y^l`$ of bidegree $`(n,p)`$ on the unit square all the numbers

$$
 \sum_{j\le b,\,l\le d}c_{jl}
 \frac{\binom bj\binom dl}{\binom nj\binom pl},
 \qquad 0\le b\le n,\quad 0\le d\le p,
$$

are nonnegative. For $`R`$ their minima are $`9/320`$ and $`25289831/3675211075`$ respectively. These are Bernstein coefficients, so their minimum bounds the polynomial below by the binomial theorem. The exact rational loops are supplied in `checks/check_research.py` at the repository root.

## The threshold.

For $`0<l=\lambda\le1`$, the first triple gives

$$
 l^2-A_0^2-4s^3(1-A_0)^2
 =\frac{l^2(1-l)(19l^4+10l^3+2l+1)}{(1+l)^5}\ge0 .
$$

Thus $`\lambda_+^2\le l^2-3(U(l)-\delta)\le l^2`$. Also

$$
 \frac{U'(l)}{2l}-\frac13
 =\frac{(1-l)(4l^2+8l+1)}{6(1+l)^2(2l+1)}\ge0 .
$$

Integration shows $`\delta_+\le U(\lambda_+)\le\delta`$. Induction proves tail convexity, with zero decrement giving a stationary trajectory. The scalar construction in Theorem [6.3](damped-sharp.md) has $`\lambda=1+e+O(e^2)`$ and a strict increase for arbitrarily small $`e>0`$. Hence no larger threshold works.

## Charging the decreases below $`\log(3/2)`$.

Put $`D_*=\log(3/2)`$. For $`1\le l=\lambda\le23/20`$ the second triple gives

$$
 \lambda_+^2\le l^2-\tfrac{19}{10}(D_*-\delta). \tag{D3}
$$

Indeed $`A_0\ge1`$ and $`\tfrac{19}{10}(U(l)-D_*)-(A_0^2-l^2)`$ is bounded below, by $`\log p\ge2(p-1)/(p+1)`$ for $`p=2(1+s)/3\ge1`$, by

$$
 -\frac{(l-1)(210l^4+87l^3-216l^2-171l-38)}
 {10(l+1)^2(7l+5)}\ge0 .
$$

The quartic is increasing on this interval and negative at $`23/20`$.

If $`l\ge23/20`$ and $`\delta<D_*`$, we claim $`\lambda_+<1`$. The lower bound $`\omega(l)\le\delta`$ gives $`l<6/5`$ and $`I=\delta-\omega(l)<21/1000`$ (rational exponential bounds in the script). Differentiating $`(a+1)t+\log(1-t)`$ gives $`-a+(1-u)t^2/(1-t)`$, so $`I=\int (1-u)t^2/(1-t)\,d\ell`$. To convert this small gap to a bound on the final gradient, use the covector $`G=g+\tfrac{t}{1-t}He`$, which starts at zero and ends at the final gradient. Extend $`M`$ here to the full local space, $`M=\tfrac12 H^{-1}D^3 f[e,\cdot,\cdot]`$, a self-adjoint contraction. Since $`\dot e=-ue`$ and $`\dot H=2HM`$, we get

$$
 H^{-1}\dot G=-\frac{(1-u)t(2-t)}{(1-t)^2}e+
              \frac{2t}{1-t}(Me-ue).
$$

The two terms are orthogonal and $`\|Me-ue\|_H^2\le1-u^2`$. Using $`2(1-t)\le2-t`$ therefore yields

$$
 \|\dot G\|_{H^{-1}}\le\sqrt{2(1-u)}\,t(2-t)/(1-t)^2.
$$

The dual norm of any fixed covector grows by at most the exponential of the remaining intrinsic length by the contraction bound on $`M`$. Since $`d\ell\le-dt/(1-t)`$ this factor is at most $`1/(1-t)`$. Integrate $`\dot G`$ in the final dual norm and apply Cauchy--Schwarz with the integral for $`I`$ to get

$$
 \lambda_+^2\le 2I\int\frac{(2-t)^2}{(1-t)^5}\,d\ell
 \le 2I\int_0^s\frac{(2-t)^2}{(1-t)^6}\,dt=I\,C(l),
$$

where $`C(l)=2\sum_{j=3}^5 b_j((1+l)^j-1)/j`$ with $`(b_3,b_4,b_5)=(1,2,1)`$. For $`l\le1.17`$, $`C(l)<47`$. Otherwise $`I<D_*-\omega(1.17)<0.011`$ and $`C(l)<50`$. Both bounds give $`\lambda_+<1`$.

Along a block, the first $`L`$ decrements exceed $`1`$. Among its first $`L-1`$ steps the decreases below $`D_*`$ form a prefix, and their successors still have decrement above $`1`$. Hence (D3) applies on that prefix and telescopes to bound the sum of the deficits by $`\tfrac{10}{19}((23/20)^2-1)`$. To include the last comparison, observe that if $`\delta_{n+L-1}<D_*`$, the previous argument only guarantees $`\lambda_{n+L-1}>1`$. If $`\lambda_{n+L}\le1`$, that last deficit is covered by $`\delta_{n+L}>\delta_{n+L-1}>\omega(1)>D_*/2`$. If $`\lambda_{n+L}>1`$, include that step in the telescoping prefix. Since $`r(x_n)`$ pays for all $`L+1`$ decreases, the bound follows.

Finally, near the right endpoint of the scalar example the map $`e\mapsto E(e)`$ is increasing with $`E(0)=0`$ and $`E'(0)=3/2`$. Fix sufficiently small $`e_{L+1}>0`$ and iterate its local inverse $`L+1`$ times. The chain is strictly increasing in decreases and $`\sum_{i=0}^L e_i=O(1)`$ by geometric decay backwards. Consequently $`r(x_0)=r(x_{L+1})+\sum_{i=0}^L(D_*+O(e_i))=L D_*+O(1)`$. This proves sharpness and completes the proof of Theorem [6.4](damped-sharp.md).
