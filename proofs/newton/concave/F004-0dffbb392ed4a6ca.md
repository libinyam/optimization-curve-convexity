# Verified proof

Project: `newton-concave`
Fact: F004
Fact id: `0dffbb392ed4a6ca`
Title: Log-cosh self-concordance correction and explicit failure of L001 hypothesis
Status: verified
Verifier: independent-codex
Verdict: correct
Verification run: 20261212T035721Z_9e9840034c76
Predecessors in this project: none
Revalidation label: independent-verifier-only
Controller full-proof revalidation: not part of this project's passing completion chain. Accepted by the independent verifier only. `formal_certificate: false` for the project completion.

<!-- hyprover:body -->
Write \(H_f(x)=\nabla^2f(x)\) and \(h_f(x,v)=v^TH_f(x)v\).

First let \(g(x)=\log\cosh x\). Then
\[
g''(x)=\operatorname{sech}^2x,\qquad
g'''(x)=-2\operatorname{sech}^2x\tanh x.
\]
Consequently
\[
\frac{|g'''(x)|}{(g''(x))^{3/2}}
=\frac{2|\tanh x|}{\operatorname{sech}x}
=2|\sinh x|,
\]
which is unbounded on \(\mathbb R\). Thus \(g\) is not standard self-concordant. This also shows that no positive scalar multiple of \(g\) is standard self-concordant, since the same ratio for \(ag\) is \(2|\sinh x|/\sqrt a\).

Positive scalar multiplication can fail even for a standard self-concordant function. On \(D=(0,\infty)\), the function \(u(x)=-\log x\) satisfies
\[
u''(x)=x^{-2},\qquad |u'''(x)|=2x^{-3}=2(u''(x))^{3/2},
\]
so it is standard self-concordant. For \(c=1/2\), however,
\[
(cu)''(x)=c x^{-2},\qquad |(cu)'''(x)|=2c x^{-3}
>2c^{3/2}x^{-3}=2((cu)''(x))^{3/2}.
\]
Hence arbitrary positive scalar multiples need not preserve the property.

For the positive closure assertions, let \(f_1,\dots,f_m\) be standard self-concordant on a common open convex domain, and put \(h_i=h_{f_i}(x,v)\ge0\). Since the third derivative is additive,
\[
\left|D^3\Bigl(\sum_i f_i\Bigr)(x)[v,v,v]\right|
\le \sum_i |D^3f_i(x)[v,v,v]|
\le 2\sum_i h_i^{3/2}.
\]
For nonnegative \(h_i\), not all zero, set \(u_i=h_i/\sum_jh_j\). Then \(u_i\in[0,1]\), so \(u_i^{3/2}\le u_i\), and therefore
\[
\sum_i h_i^{3/2}
=\Bigl(\sum_jh_j\Bigr)^{3/2}\sum_i u_i^{3/2}
\le \Bigl(\sum_jh_j\Bigr)^{3/2}.
\]
The Hessian of the sum is \(\sum_iH_{f_i}(x)\), which is positive definite. Thus the sum is standard self-concordant. If \(q(x)=\tfrac12x^TAx\) with \(A\succeq0\), then \(D^3q=0\) and \(H_q=A\succeq0\). For \(F=f+q\),
\[
|D^3F(x)[v,v,v]|=|D^3f(x)[v,v,v]|
\le2h_f(x,v)^{3/2}\le2h_F(x,v)^{3/2},
\]
and \(H_F\) remains positive definite. Finally, if \(c\ge1\), then
\[
|D^3(cf)[v,v,v]|=c|D^3f[v,v,v]|
\le2c\,h_f^{3/2}\le2c^{3/2}h_f^{3/2}
=2h_{cf}^{3/2}.
\]

It remains to disprove standard self-concordance of \(f_L\). Its Hessian is
\[
H_L(x,y)=
\begin{pmatrix}
\frac{909}{100}\operatorname{sech}^2x+\frac{11}{50}&\frac{23}{20}\\[2mm]
\frac{23}{20}&\frac{2757}{100}\operatorname{sech}^2y+\frac{156}{25}
\end{pmatrix}.
\]
Take \(p=(2,-10)\) and \(v=(1,-1/5)\). Put \(s=\operatorname{sech}^2 2\) and \(t=\operatorname{sech}^2 10\). Direct substitution gives
\[
h_L(p,v)=\frac{909}{100}s+\frac{2757}{2500}t+\frac{6}{625}.
\]
We use the elementary bounds
\[
54<e^4<55,\qquad \frac{7}{100}<s<\frac{216}{3025},\qquad
\tanh 2>\frac{53}{55},\qquad 0<t<\frac1{100}.
\]
Indeed, with \(E=e^4\), \(s=4E/(E+1)^2\), a decreasing function for \(E>1\), and \(\tanh2=(E-1)/(E+1)\). The exponential bounds follow, for example, from the usual series for \(e\). Also \(\cosh10>e^{10}/2>2^9>10\), giving \(t<1/100\). Therefore
\[
h_L(p,v)
<\frac{909}{100}\frac{216}{3025}
+\frac{2757}{2500}\frac1{100}
+\frac{6}{625}
<\frac{67}{100}.
\]
The only third derivatives of \(f_L\) are the pure derivatives. At \(p\) and in direction \(v\), both contributions have the same sign, so
\[
|D^3f_L(p)[v,v,v]|
=\frac{2\cdot909}{100}s\tanh2
+\frac{2\cdot2757}{100\cdot125}t\tanh10
>\frac{2\cdot909}{100}\frac7{100}\frac{53}{55}
=\frac{674478}{550000}
>\frac{11}{10}.
\]
On the other hand,
\[
2h_L(p,v)^{3/2}
<2\Bigl(\frac{67}{100}\Bigr)^{3/2}
<\frac{11}{10},
\]
where the last inequality is the exact rational comparison
\((67/100)^3<(11/20)^2\). Hence
\[
|D^3f_L(p)[v,v,v]|>2h_L(p,v)^{3/2},
\]
so \(f_L\) is not standard self-concordant.

Finally, the displayed matrix \(Q\) represents the quadratic part of \(f_L\). Its leading diagonal entry is positive and
\[
\det Q=\frac{11}{100}\frac{78}{25}-\Bigl(\frac{23}{40}\Bigr)^2
=\frac{503}{40000}>0.
\]
By Sylvester's criterion \(Q\) is positive definite. This concerns only the quadratic part and does not repair the failed self-concordance inequality for \(f_L\).
<!-- hyprover:end-body -->
