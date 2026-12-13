# Verified proof

Project: `newton-concave-length`
Fact: F017
Fact id: `0ed75dfc7b4bd8cf`
Title: Asymptotic prepend augmentation for separable weighted-log Newton blocks
Status: verified
Verifier: independent-codex
Verdict: correct
Verification run: 20261212T114634Z_3361193f5da6
Predecessors in this project: none
Revalidation label: independent-verifier-only
Controller full-proof revalidation: not part of this project's passing completion chain. Accepted by the independent verifier only. `formal_certificate: false` for the project completion.

<!-- hyprover:body -->
Put \(h(y)=y-\log y\). The old function \(F\) is standard self-concordant, with positive definite Hessian and unique attained minimizer \(p^*=(1,\ldots,1)\). The same holds for \(S_YF\) because \(S_Y\ge1\). Since \(h\) is standard self-concordant on \((0,\infty)\), the block-diagonal sum \(\widetilde F_Y(x,y)=S_YF(x)+h(y)\) is standard self-concordant: for \(v=(u,w)\),
\[
|D^3\widetilde F_Y[v,v,v]|
\le |D^3(S_YF)[u,u,u]|+|h'''(y)w^3|
\le2\|u\|_{S_Y\nabla^2F}^3+2|w|^3/y^3
\le2\|v\|_{\nabla^2\widetilde F_Y}^3.
\]
Its Hessian is positive definite and its unique minimizer \((p^*,1)\) is attained.

Write \(p=(p_1,\ldots,p_d)\), \(v_i=p_i(1-p_i)\), and define the old line derivative
\[
P(t)=\sum_{i=1}^d c_i v_i\left(1-\frac1{p_i+t v_i}\right).
\]
At \(t=0\),
\[
P(0)=-\Lambda^2,\qquad \Lambda^2=\sum_{i=1}^d c_i(1-p_i)^2>0.
\]
We first locate the preliminary step caused by the new coordinate. Set
\[
A=Y(Y-1),\qquad \tau=1/Y.
\]
For \(t=\tau+u\) with \(0\le u<1/A\), the new coordinate is
\[
Y(t)=Y+tY(1-Y)=1-Au,
\]
and its contribution to the line derivative is exactly
\[
R_Y(t)=Y(1-Y)\left(1-\frac1{Y(t)}\right)
=\frac{A^2u}{1-Au}.
\]
Thus the total derivative is \(S_YP(\tau+u)+R_Y(\tau+u)\).

The old derivative has an explicit local linear bound. If \(|t|\le\rho\), where \(\rho>0\) is chosen so small that \(p_i+t v_i\ge p_i/2\) for every \(i\) with \(v_i\ne0\), then
\[
P(t)-P(0)
=\sum_i \frac{c_i t v_i^2}{p_i(p_i+t v_i)},
\]
and hence
\[
|P(t)+\Lambda^2|\le B|t|,\qquad
B=2\sum_{i=1}^d\frac{c_i v_i^2}{p_i^2}.
\]
Shrink \(\rho\) further so that \(B\rho\le\Lambda^2/2\). Such a positive \(\rho\) exists because \(\Lambda^2>0\).

Now let
\[
u_Y=\frac{2S_Y\Lambda^2}{A^2}.
\]
For all sufficiently large \(Y\), we have \(\tau+u_Y\le\rho\) and \(Au_Y=2S_Y\Lambda^2/A\le1/2\). At \(u=0\), the total derivative is \(S_YP(\tau)<0\). At \(u=u_Y\),
\[
S_YP(\tau+u_Y)\ge-\frac32S_Y\Lambda^2,
\]
while
\[
R_Y(\tau+u_Y)=\frac{2S_Y\Lambda^2}{1-Au_Y}\ge4S_Y\Lambda^2.
\]
Therefore the total derivative is positive at \(u_Y\). Strict convexity of the line restriction gives a unique root \(u_Y^*\in(0,u_Y]\). Consequently the preliminary exact-line-search step is attained, has length \(t_Y^*=\tau+u_Y^*\), and leaves the new coordinate at
\[
y_Y^*=1-Au_Y^*\in[1-Au_Y,1).
\]
The old coordinates after this step are \(p_Y=p+t_Y^*v\), so \(p_Y\to p\). Also \(y_Y^*\to1\), because \(Au_Y^*\le2S_Y\Lambda^2/A=O(Y^{-1})\).

The full decrease in the preliminary step is
\[
D_{\mathrm{pre},Y}=S_Y\bigl(F(p)-F(p_Y)\bigr)+h(Y)-h(y_Y^*).
\]
The new-coordinate term is at most \(h(Y)-h(1)=Y-\log Y-1\). For the old-coordinate term, \(P\) is bounded on \(|t|\le\rho\); say \(|P(t)|\le M\). Since \(t_Y^*\le\tau+u_Y=O(Y^{-1})\) and \(S_Y=O(Y)\),
\[
0\le S_Y\bigl(F(p)-F(p_Y)\bigr)
\le S_YMt_Y^*=O(1).
\]
Therefore, for all sufficiently large \(Y\),
\[
D_{\mathrm{pre},Y}\le Y-\log Y-1+O(1)<Y.
\]
On the other hand, \(S_Y\Delta_0\ge2Y\).

It remains to show that the old block reappears after this preliminary step, up to the scale \(S_Y\). We prove this by induction over the old steps. Suppose the new trajectory has reached a state \((q,z)\) close to the \(k\)-th old state \(p^{(k)}\), with \(z\) close to \(1\). Its line derivative, divided by \(S_Y\), is
\[
P_q(t)+S_Y^{-1}R_z(t),
\]
where
\[
P_q(t)=\sum_i c_i v_i(q)\left(1-\frac1{q_i+t v_i(q)}\right),\qquad
R_z(t)=z(1-z)\left(1-\frac1{z+t z(1-z)}\right).
\]
At the old step length \(t_k\), \(P_{p^{(k)}}(t_k)=0\) and
\[
\partial_tP_{p^{(k)}}(t_k)
=\sum_i\frac{c_i v_i(p^{(k)})^2}{(p_i^{(k)}+t_kv_i(p^{(k)}))^2}>0.
\]
Hence \(P_q(t)\) has opposite signs at \(t_k-\varepsilon\) and \(t_k+\varepsilon\) for all \(q\) sufficiently close to \(p^{(k)}\), with fixed \(\varepsilon>0\). When \(z\to1\), both \(z(1-z)\) and \(z+t z(1-z)-1\) are \(O(|z-1|)\) uniformly for \(t\) in this fixed interval, so \(R_z(t)=O(|z-1|^2)\). Therefore \(S_Y^{-1}R_z(t)\to0\) uniformly. The signs persist, and strict convexity gives a unique new root \(t_{k,Y}\) in \((t_k-\varepsilon,t_k+\varepsilon)\). Thus \(t_{k,Y}\to t_k\), the next old coordinates converge to \(p^{(k+1)}\), and the next new coordinate converges to \(1\). This starts the next induction step.

For the decrease over this step, write its starting and ending states as \((q_Y,z_Y)\) and \((q_Y^+,z_Y^+)\). Then
\[
D_{k,Y}=S_Y\bigl(F(q_Y)-F(q_Y^+)\bigr)+h(z_Y)-h(z_Y^+).
\]
The convergences just proved give
\[
\frac{D_{k,Y}}{S_Y}\longrightarrow F(p^{(k)})-F(p^{(k+1)})=\Delta_k,
\qquad k=0,\ldots,L.
\]
Choose \(Y\) so large that, in addition to the preceding root estimates,
\[
\left|\frac{D_{k,Y}}{S_Y}-\Delta_k\right|
<\frac{\Delta_{k+1}-\Delta_k}{4}\quad(0\le k<L),
\qquad
D_{0,Y}>\frac{S_Y\Delta_0}{2}.
\]
These choices are possible because \(S_Y\to\infty\) and all the old margins \(\Delta_{k+1}-\Delta_k\) are strictly positive. They imply
\[
D_{0,Y}<D_{1,Y}<\cdots<D_{L,Y}.
\]
Finally,
\[
D_{\mathrm{pre},Y}<Y\le\frac{S_Y\Delta_0}{2}<D_{0,Y}.
\]
Thus the full new decrease chain is
\[
D_{\mathrm{pre},Y}<D_{0,Y}<D_{1,Y}<\cdots<D_{L,Y},
\]
which has length \(L+1\). All line-search minima used above are attained by the certified positive roots. This proves the augmentation. \(\square\)
<!-- hyprover:end-body -->
