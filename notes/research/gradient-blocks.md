# How long can a concave block be in gradient descent?

Independent research proof. F-numbers elsewhere refer to the historical archive.
The question about consecutive steps is in [Barzilai, Shamir and Zamani, §5](https://arxiv.org/pdf/2503.10138).
The finite interpolation principle used below is classical
([Taylor, Hendrickx and Glineur, Theorem 4](https://arxiv.org/abs/1502.05666)).
We include its needed special case.

Let $M_d(h)$ be the supremum of lengths $L$ of chains
$\delta_0<\cdots<\delta_L$ for gradient descent with step $h\in(0,2)$ on
convex functions on $\mathbb R^d$ with 1-Lipschitz gradient. Here
$\delta_i=f(x_i)-f(x_{i+1})$. We allow $L=0$. Restarting handles any
starting index. For smoothness constant $K>0$, use $h=K\eta$ and divide
the function by $K$.

**Theorem.** For every $d$ and $0<h<2$,
$$
M_d(h)<1+\frac{1}{2(2-h)}.
$$
For every fixed $d\ge2$,
$$
\lim_{h\uparrow2}(2-h)M_d(h)=\frac12 .
$$
The limit is unchanged if the functions must be smooth ($C^\infty$),
strongly convex and have an attained minimum. The strong convexity modulus
is allowed to depend on the example.

Thus for a single fixed step there is a dimension-free bound. If the step
can approach 2, even the plane has no finite bound. The archived
one-dimensional obstruction (GD F009) distinguishes these dimensions.

## A short construction for unbounded length

Let $C$ be a planar wedge of opening $\theta$, bisected by the positive
horizontal axis, and $f=\tfrac12\operatorname{dist}(\cdot,C)^2$. Projection
onto a closed convex set gives $\nabla f=I-P_C$ with Lipschitz constant at
most one. Take $x_0=(0,1)$ and $0<\theta<\pi/(4(L+2))$. At the auxiliary
step $h=2$ the iterates are unit vectors of argument
$(-1)^k(\pi/2-k\theta)$ through $k=L+1$. Indeed, the nearer edge ray
makes an acute angle $\pi/2-(k+1/2)\theta$ with the vector, and the step
reflects in its supporting line. Hence
$$
f(x_k)=\tfrac12\cos^2((k+1/2)\theta),\qquad
\delta_k=\tfrac12\sin\theta\,\sin(2(k+1)\theta).
$$
These decreases strictly increase through $k=L$. All finitely many
inequalities persist for $h<2$ sufficiently close to 2 by continuity.
One can truncate the rays at distance 2 and take their convex hull with
the vertex, obtaining the same examples with triangles.

## Upper bound

Write $a=2-h$, $p=h-1$, $g_i=\nabla f(x_i)$, $d_i=g_i-g_{i+1}$,
$z_i=\|d_i\|^2$. Introduce the nonnegative slacks
$$
u_i=h\|g_i\|^2-z_i/2-\delta_i,\qquad
l_i=\delta_i-h\langle g_i,g_{i+1}\rangle-z_i/2 .
$$
Indeed, for any points $x,y$,
$f(x)-f(y)-\langle g(y),x-y\rangle\ge\|g(x)-g(y)\|^2/2$,
by taking a unit gradient step on $f(\cdot)-\langle g(y),\cdot\rangle$,
which is minimized at $y$. Also
$h\langle g_i,d_i\rangle=z_i+u_i+l_i$.

Suppress $i$ and denote $i+1$ by a prime. At each strict increase,
$$
z'<(1-2a)z-2u-4l-2u'. \tag{1}
$$
This follows by substituting the upper-slack expressions into
$2(\delta'-\delta)>0$. In particular $z>0$ and $a<1/2$.
Apply the same interpolation inequalities in both orders at $i,i+2$,
using $x_i-x_{i+2}=h(g_i+g_{i+1})$. The upper and lower slacks are
respectively
$$
2u+l+u'-p z-\langle d,d'\rangle\ge0,\qquad
l+2l'+u'+z'+p\langle d,d'\rangle\ge0. \tag{2}
$$
Using the first in $\|p d+d'\|^2\ge0$ and then (1) gives
$$
0<-a^2z+(2-4a)u-(2+2a)l-2a u',
$$
so $u>l$. Adding $p$ times the first inequality of (2) to the second
and again using (1) gives
$$
2l'>a^2 z+2a u+(2+a)l+a u'. \tag{3}
$$
In particular $l'>l$. Until the penultimate increase inclusive
($0\le i\le L-2$), $u'>l'$ also holds. Thus
$$
z'<(1-2a)z-8l,\qquad l'>(1+2a)l+a^2 z/2.
$$
Set $w=4l/a$. Then $z'<z-2a(z+w)$ and $w'>w+2a(z+w)$.
Since $z'>0$, monotonicity of the ratio in its two arguments gives
$$
\frac{w'}{z'+w'}>\frac{w}{z+w}+2a .
$$
The ratio stays in $[0,1)$, hence $2a(L-1)<1$ for $L\ge2$.
This proves the bound, also for the supremum since lengths are integers.

## Matching asymptotic construction in two dimensions

Fix $0<T<1/2$. Choose $B>2$ and $\epsilon>0$ so that
$1-BT-\epsilon T^2>0$. Choose $0<c<\epsilon/4$. On $[0,T]$ set
$$
Y(t)=\sqrt{1-Bt-\epsilon t^2},\qquad
W(t)=-\tfrac12(Y(t)+Y'(t)).
$$
All derivatives needed below are bounded, and $W>0$ since $B>2$.
The design uses $-(YY')'=\epsilon$.

Let $a>0$ be small, $h=2-a$, $p=1-a$, $N=\lfloor T/a\rfloor$,
$t_i=ia$ for $0\le i\le N$. Use the following real numbers:
$$
A_i=1-ca t_i,\quad W_i=W(t_i),\quad y_0=1,\quad
y_{i+1}=p y_i-a(W_i+W_{i+1}),\quad
P_0=0,\quad P_i-P_{i+1}=pA_i+A_{i+1}.
$$
The recurrence for $y$ has local error $O(a^2)$ on the exact solution
$Y'=-Y-2W$. Since $0<p<1$ and $N\le T/a$, summation gives, uniformly,
$$
y_i=Y(t_i)+O(a),\qquad (y_{i+1}-y_i)/a=Y'(t_i)+O(a).
$$
In particular all $y_i>0$. The constants here and below may depend on
$T,B,\epsilon,c$, never on $i,a$.

Prescribe gradients $g_i=(A_i,(-1)^i y_i)$ and points
$b_i=(P_i,(-1)^i aW_i)$, $x_i=b_i+g_i$.
Both recurrences give exactly $x_i-x_{i+1}=h g_i$.
For specifying the values, first remove the alternating signs:
$\bar b_i=(P_i,aW_i)$, $\bar g_i=(A_i,y_i)$. Put $V_0=0$ and use
$$
V_i-V_{i+1}=\left\langle
  \tfrac12(\bar g_i+\bar g_{i+1}),\bar b_i-\bar b_{i+1}\right\rangle.
$$

**All pairs interpolate.** For any $j<k$ and any $m<N$,
$$
\langle\bar g_j-\bar g_k,\bar b_m-\bar b_{m+1}\rangle
\ge c a^2(k-j)-C a^3(k-j)>0 .
$$
Indeed $P_m-P_{m+1}\ge1$ for small $a$, $A_j-A_k=ca^2(k-j)$,
$|y_j-y_k|\le C_1a(k-j)$ and $a|W_m-W_{m+1}|\le C_2a^2$.
Thus on each increment from $j$ through $k-1$ the trapezoidal average lies
between the two endpoint support slopes in that increment's direction.
Summing proves
$V_k\ge V_j+\langle\bar g_j,\bar b_k-\bar b_j\rangle$ in both orders.
Restoring the signs can only decrease the right side, by $2ay_j W_k$
for opposite parities and zero otherwise.

For completeness let
$$
H(b)=\max_j \{V_j+\langle g_j,b-b_j\rangle\},\qquad
f(x)=\min_b\{H(b)+\tfrac12\|x-b\|^2\}.
$$
Then $H(b_i)=V_i$ and $g_i\in\partial H(b_i)$, so the unique minimizing
$b$ at $x_i$ is $b_i$. For general $x$, writing this minimizer as $b(x)$,
$G(x)=x-b(x)\in\partial H(b(x))$. Monotonicity of subgradients implies
$\langle G(x)-G(v),x-v\rangle\ge\|G(x)-G(v)\|^2$.
The support at $b(x)$ gives a lower affine bound for $f$ with slope
$G(x)$ and using the same $b(x)$ at $v$ gives an upper bound differing
from it by $\|x-v\|^2/2$. Hence $f$ is convex, $\nabla f=G$ is
1-Lipschitz, and $f(x_i)=V_i+\|g_i\|^2/2$.

**Strict increases.** The preceding values and the two recurrences give
$$
\delta_i=\tfrac h2 A_i(A_i+A_{i+1})+
  \tfrac a2(y_i+y_{i+1})(y_i+2W_i).
$$
For the horizontal term the forward difference divided by $a^2$ tends
uniformly to $-4c$ since $A_{i+1}-A_i=-ca^2$. For the vertical term,
the same quotient tends uniformly to $(Y(Y+2W))'(t_i)=\epsilon$.
Indeed each factor in $(y_i+y_{i+1})(y_i+2W_i)/2$ and its forward
difference divided by $a$ approximate the corresponding smooth factor
and derivative to $O(a)$ by the recurrence estimates. Thus
$$
\delta_{i+1}-\delta_i=a^2(\epsilon-4c+O(a))>0 \qquad(0\le i\le N-2).
$$
We obtain $L=N-1$ and hence $\liminf_{a\downarrow0}aM_2(2-a)\ge T$.
Let $T\uparrow1/2$ and apply the upper bound.

**Regularity and attainment.** For each finite example, mollify by a
smooth compactly supported probability density of radius $\rho$, then
take a convex combination with $\|x\|^2/2$ with weight $\rho\in(0,1)$
on the quadratic. This is smooth, 1-smooth and strongly convex, so it has
a unique minimizer. Values and gradients converge locally uniformly as
$\rho\downarrow0$, and by induction each iterate through the finite horizon
converges. All strict margins persist for some $\rho>0$. Adding independent
quadratic coordinates initialized at zero proves the result in higher
dimensions.

The exact maximal length for each intermediate step is left open.
