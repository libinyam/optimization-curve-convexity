# Longitudinal Hessians on approaching the sharp tradeoff
**Corollary.**
Use $G,Z,R$ and $F_\alpha$ of [the sharp tradeoff](joint.md), and fix
$\alpha\in[0,1]$. Normalize coordinates by the initial Hessian, with
the first ray in direction $e_1$ of Euclidean norm one. Write $L$
for the Euclidean length of the first step in these coordinates,
$H_{11}(x)$ for the Hessian entry at first-ray coordinate $x$,
and $q=\delta_0$. Define
$$
 g_\alpha(v)=2\int_0^v F_\alpha(1-s)\,ds,\qquad 0\le v\le1.
$$
On any sequence with $\lambda\downarrow0$ and
$\alpha Z+(1-\alpha)R\longrightarrow G(\alpha)$, one has
$$
 \frac{H_{11}(Lv)-1}{L^2}\longrightarrow g_\alpha(v)
 \quad\text{in }L^1[0,1].
$$
In particular
$$
 \begin{aligned}
 L&=\lambda-\frac{1-\alpha}{3}\lambda^3+o(\lambda^3),\\
 q&=\frac{\lambda^2}{2}
     +\frac{1}{8}\left(\alpha-\frac{1}{4-\alpha}\right)
          \lambda^4+o(\lambda^4).
 \end{aligned}
$$
More generally, if the weighted objective stays bounded below, the
$L^1$ error is at most
$$
 \sqrt{2\max(0,G(\alpha)-\alpha Z-(1-\alpha)R)}+o(1).
$$
These implications only require the first two searches to
attain their minima.

**Proof.**
Use the mixture of curves in [the sharp tradeoff](joint.md), including its
endpoint choices. The near-extremal estimates (SH) hold along
any sequence under consideration. For an interior weight each
individual objective is bounded above and below. For $\alpha=1$
the lower bound on $Z$ gives $\lambda_1\ge\lambda^2-O(\lambda^4)$,
which suffices for the line estimates in [the attained one-step bound](attained-order.md).
For $\alpha=0$ the lower bound on $R$ gives
$\delta_1\ge\lambda^2 q-O(\lambda^6)$, sufficient for the same
$N=O(\lambda^4\log(1/\lambda))$ argument as in
[the ratio proof](ratio.md). The projection onto the plane of the first
two directions preserves the longitudinal Hessian entry.

Retain the square that was dropped in (T). With
$\Pi=A'/2+(J-1)H[D,W]$ and $v_0=U-2x-2K$, its extra nonnegative
deficit is $(\Pi-Av_0)^2/A$. In the normalized weighted objective
it is subtracted with measure $(L-x)dx/L^4$ and averaged over
the mixture of curves. For the ratio term its multiplier also
includes $\kappa=1-o(1)$ from (R). For the decrement term the
vertical estimate has the same coefficient as in the proof of
[the sharp tradeoff](joint.md). The algebra for the other terms is unchanged.
Writing $\Delta=G(\alpha)-\alpha Z-(1-\alpha)R$, this gives
$$
 \left\langle\int_0^L (L-x)\frac{(\Pi-Av_0)^2}{A}\,dx
            \right\rangle
 \le L^4\big(\max(0,\Delta)+o(1)\big). \tag{V}
$$
Here and below the brackets use the actual curves with their
respective values of $\kappa$. The deficit is $O(L^4)$ because the
weighted objective is bounded below.

Set $h_*(x)=L^2g_\alpha(x/L)$ and
$A_*=1+h_*-2S-4Kx+K^2$. Then $h_*'=2U$. Direct differentiation
on each piece gives
$$
 A_*'/2=U-3K-2Jx+KJ.
$$
Since $A=1+O(L^2\log(1/L))$ and
$H[D,W]=2x-K+O(L^2\log(1/L))$, it follows that
$(A-A_*)'/2=\Pi-Av_0+O(L^2\log(1/L))$ uniformly on the pieces.
The error has norm $o(L^2)$ in the weighted $L^2$ space of (V).
Thus the triangle inequality and (V) bound the norm of
$(A-A_*)'$ by $2L^2(\sqrt{\max(0,\Delta)}+o(1))$.
Since $A(0)=A_*(0)$, integration gives
$$
 \left\langle\int_0^L |A-A_*|\,dx\right\rangle
 \le \left\langle\int_0^L (L-x)|(A-A_*)'|\,dx\right\rangle
 \le \sqrt{2}L^3(\sqrt{\max(0,\Delta)}+o(1)).
$$
By (SH) this is also the bound for $\int_0^L |h-h_*|\,dx$ up to
$o(L^3)$, where $h=H_{11}-1$. This proves the error claim and
the convergence.

Finally (Q) gives $\lambda-L=\int h$ and
$q=\lambda^2/2-\int(L-x)h\,dx+o(L^4)$. Integrating the
limiting profile gives
$$
 \int_0^1 g_\alpha(v)\,dv=2\int_0^1 tF_\alpha(t)\,dt
     =\frac{1-\alpha}{3},\qquad
 \int_0^1(1-v)g_\alpha(v)\,dv=\int_0^1t^2F_\alpha(t)\,dt
     =\frac{1/(4-\alpha)-\alpha}{8}.
$$
The claimed coefficients follow as $L/\lambda\to1$.
