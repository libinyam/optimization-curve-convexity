# 梯度下降优化曲线的凸性

本库记录 Guy Barzilai、Ohad Shamir 与 Moslem Zamani 的论文 *Are Convex Optimization Curves Convex?*（[arXiv:2503.10138](https://arxiv.org/abs/2503.10138)，v3，2025-06-28）讨论中两个问题的回答。笔记整理于 2026 年 12 月。英文说明见下方 [English](#english)。

## 两个问题

设 \(f\) 凸且 \(L\)-光滑，常步长梯度下降为
\[
x_{n+1}=x_n-\eta\nabla f(x_n).
\]
优化曲线是点列 \((n,f(x_n))\) 的线性插值。它为凸，当且仅当下降量
\[
\delta_n=f(x_n)-f(x_{n+1})
\]
非增。在 \(\eta\in(0,2/L)\) 上函数值下降。论文证明：当 \(\eta\in(0,7/(4L)]\) 时曲线为凸；并且对每个 \(L>0\)，存在凸的 \(L\)-光滑一维例子，使得对每个 \(\eta\in(7/(4L),2/L)\)，曲线不凸。该证明只给出第一步的违背。梯度流曲线 \(t\mapsto f(x(t))\) 在此类函数上总是凸的。

下文除非另行声明，把 \(L\) 规范为 \(1\)（1-光滑即梯度 \(1\)-Lipschitz，亦即 \(C^{1,1}\)）。此时有关的步长窗口是 \(\eta\in(7/4,2)\)。

长度为 \(k\) 的连续凹块是指 \(k\) 次相继的严格上升。长度 2 即 \(\delta_n<\delta_{n+1}<\delta_{n+2}\)；长度 5 即 \(\delta_0<\cdots<\delta_5\)。

### 问题 1：凸性能否在多个指标上失败？

**可以，而且在一维就已经可以。**

- **F002.** 存在显式的凸、1-光滑、但不是 \(C^2\) 的一维函数，在 \(\eta=31/16\) 上有无穷多个孤立的偶数指标违背。取
  \[
  f(t)=\begin{cases}
  t^2/2,&t\le 0,\\
  (4/9)t^2,&0\le t\le 1,\\
  (8/9)t-4/9,&t\ge 1,
  \end{cases}
  \qquad x_0=-1,\qquad \eta=31/16.
  \]
  则 \(x_{2k}=-(65/96)^k\)，\(x_{2k+1}=(15/16)(65/96)^k\)，
  \(\delta_{2k}=(7/64)(65/96)^{2k}\)，\(\delta_{2k+1}=(2975/18432)(65/96)^{2k}\)，
  故 \(\delta_{2k}/\delta_{2k+1}=2016/2975<1\)，同时 \(\delta_{2k+1}>\delta_{2k+2}\)。
- **F006、F011.** 若未磨光轨道上的裕量足够大，磨光可以得到 \(C^2\) 以及 \(C^\infty\) 的凸 1-光滑函数，并保留任意预先指定的有限个孤立违背。
- **F004.** 若 \(f:\mathbb R\to\mathbb R\) 为 \(C^2\)、凸、1-光滑且有极小点，则对任意 \(\eta\in(0,2)\)，轨道收敛到某个极小点，严格违背 \(\delta_n<\delta_{n+1}\) 只有有限次。F004 写稿在未使用的 \(\lambda=0\) 压缩估计中有一处笔误；结论仍然成立。
- 孤立违背可以出现无穷多次，而不出现任何连续块。
- 一维例子按 \(F(x)=f_*(x_1)\) 嵌入任意维。

### 问题 2：能否出现长度至少为 2 的连续凹块？

**在一维，对每个 \(\eta\in(0,2)\)，不可以**（F008、F009、F010）。更强地，当 \(1<\eta<2\) 时，对每个 \(n\ge 0\) 有 \(\delta_{n+2}\le\delta_n\)（F009）。

**可分和不能。** 设 \(1<\eta<2\)，且每个 \(f_i:\mathbb R\to\mathbb R\) 凸且 1-光滑。可分和 \(F(x)=\sum_i f_i(x_i)\) 的下降量是各坐标下降量之和。F009 给出每个坐标 \(\delta^{(i)}_{n+2}\le\delta^{(i)}_n\)，相加后 \(F\) 满足同一两步不等式，因而没有长度至少为 2 的连续块。F012 对 \(\eta\in(7/4,2)\) 的 C001 型坐标和记录了这一结论。

**在维数 \(\ge 2\) 的耦合（不可分）函数上，可以。** 显式例子取 \(f=\frac12\mathrm{dist}(\cdot,C)^2\)，其中 \(C\) 为凸多面体，步长 \(\eta\in(7/4,2)\)。坐标填充（F022）把这些二维例子嵌入每个 \(d\ge 2\)；这不是新的现象。

这里没有一般分类，也没有连续块长度的上界。长度 5 是已经写出的显式例子，不是已证明的最大值。

## 主要例子

### 一维：无穷多个孤立违背

即上面的 F002。它回答问题 1，不产生连续块。

### 长度 2：三角形距离平方

**F015.** \(C=\mathrm{conv}\{(1,-3),(2,-3),(1,0)\}\)，\(\eta=99/50\)，\(x_0=(0,0)\)。\(f\) 凸且 1-光滑，且
\[
\delta_0=\frac{3391}{50000},\qquad
\delta_1=\frac{173157719}{1250000000},\qquad
\delta_2=\frac{4813918254271}{31250000000000},
\]
故 \(\delta_0<\delta_1<\delta_2\)。这些分数已经独立复算。

磨光（F006 在一维，F016 在 \(\mathbb R^n\)）。长度为 \(k\) 的块 \(\delta_0<\cdots<\delta_k\) 需要 \(N=k+1\)，才能盖住每一个裕量。

- \(C^2\)：F017、F018（多项式核，\(\varepsilon=10^{-3}\)，\(N=3\)）。
- \(C^\infty\)：F020（标准 bump，\(\varepsilon=1/2000\)，\(N=3\)）。
- 不要把 **F021** 当作首选的 \(C^2\) 文献：它使用 \(N=2\)，盖不住第二个裕量。**F019** 因同一 \(N=2\) 错误已撤销；正确的 \(C^\infty\) 证明是 F020。

### 长度 3：三个不同的三角形，以及一个严格凸四边形

均在开区间 \(\eta\in(7/4,2)\) 内。

| 事实 | 集合 | 步长与初值 |
| --- | --- | --- |
| F026 | \(T=\mathrm{conv}\{(-7/2,-5/2),(0,3),(-7/2,-1/2)\}\) | \(\eta=101/51\)，\(x_0=(3/2,2)\) |
| F028 | \(T=\mathrm{conv}\{(1,-4),(2,-3),(3,0)\}\) | \(\eta=199/100\)，\(x_0=(-1,2)\) |
| F029 | \(T=\mathrm{conv}\{(0,0),(2,3),(2,4)\}\) | \(\eta=99/50\)，\(x_0=(69/10,-47/10)\) |
| F038 | \(K=\mathrm{conv}\{(0,-5),(2,-2),(4,2),(2,-1)\}\) | \(\eta=99/50\)，\(x_0=(7,-10)\) |

F038 的 \(K\) 是严格凸四边形。未磨光的块长度为 3；\(f\) 不可分，也不是一维嵌入。该轨道已独立复算。其 \(C^\infty\) 磨光是 F041（\(\varepsilon=1/2000\)）。F029 的 \(C^\infty\) 磨光是 F032。

**F025** 只在边界 \(\eta=2\) 上给出长度 3：\(K=\mathrm{conv}\{(0,0),(1,0),(3,2)\}\)，\(x_0=(5,0)\)。它不是论文开区间 \((7/4,2)\) 中的例子。

### 长度 5

- **F027.** \(C=\mathrm{conv}\{(-3,-3),(-3,-2),(-2,1)\}\)，\(\eta=199/100\)，\(x_0=(0,0)\)，未磨光，\(\delta_0<\cdots<\delta_5\)。\(C^2\) 磨光为 F033（\(\varepsilon=1/50000\)）；\(C^\infty\) 磨光为 F036。F037 是同一例子的另一份 \(C^\infty\) 写稿，不是新例子。
- **F031.** 把 F028 的三角形延到长度 5：同一 \(T\)、\(\eta=199/100\)、\(x_0=(-1,2)\)，\(\delta_0<\cdots<\delta_5\)。\(C^\infty\) 磨光为 F035（\(\varepsilon=1/300000\)）。

F027、F031 的精确裕量已独立复算，与证明一致。

### 不是多面体距离平方的闭式例子

**F039** 是 log-sum-exp 族的光滑性与强凸、1-光滑判据。**F043** 是其中的例子，不是 \(\frac12\mathrm{dist}(\cdot,C)^2\)。

取位点 \(a_1=(0,0)\)，\(a_2=(1,0)\)，\(a_3=(14/15,1/3)\)，\(\tau=12\)，\(c=48/49\)，
\[
f(x_1,x_2)=\frac{48}{49}\left[\frac{x_1^2+x_2^2}{2}+12\log\left(1+e^{(1/2-x_1)/12}+e^{(221/450-(14/15)x_1-(1/3)x_2)/12}\right)\right].
\]
令 \(\eta=637/320\in(7/4,2)\)，\(x_0=(28,11)\)。则 \(f\) 为 \(C^\infty\)、\(48/49\)-强凸、1-光滑、不可分，并且对任何多面体都不是距离平方的一半。原点处的混合偏导落在 \([0.002574,0.002575]\) 中，因而非零。证明中的外向区间估计给出 \(\delta_1-\delta_0\ge 5.47009>5.47\)，故 \(\delta_0<\delta_1\)，连续凹块的长度为 2。

独立复算：`python3 checks/check_f043.py`（80 位十进制精度）。该脚本的打印值落在证明的外向区间内，且 \(\delta_1-\delta_0\approx 5.48213>5.47\)，原点混合偏导约为 \(0.0025741\)。

## 不作为主要结论的事实

完整陈述见 [`notes/statements.md`](notes/statements.md)，索引见 [`notes/fact-manifest.tsv`](notes/fact-manifest.tsv)。

- **F003.** 正确的一维有限轨道插值定理。F001 已撤销（指标差一）。
- **F005、F007、F013、F014.** 一维子类或尾部的分类。在 F008、F009、F010 之后，这些是增量结果。
- **F024、F040.** 插值数据，不是闭式函数。
- **F030.** 多面体距离平方的一般引理（法锥分解与有限区域证书）。
- **F034、F042.** 条件磨光，依赖于尚未证明的插值假设或投影表假设。不要把它们当作闭式例子。即便假设成立，F042 仍是多面体距离平方。
- **F023.** 定性结论成立：F015 的未磨光轨道满足 \(\delta_0<\delta_1<\delta_2\) 但 \(\delta_3<\delta_2\)。证明文件里写出的差 \(x_4-p_4\) 的分子是错的。分数以 [`notes/F023-fraction-correction.md`](notes/F023-fraction-correction.md) 为准，不要引用证明文件中的错误分子。这不排除耦合高维函数上长度至少为 3 的块。

已撤销的 F001、F019 只放在 [`proofs/revoked/`](proofs/revoked/)，并带有警告。不要把它们用作前提。

## 模型与费用

本项研究的增量费用为 **612.8037 元**（CNY），对应 2837 次官方调用。

阶跃星辰 StepThesis 科研助力计划（阶跃科研助力计划）的官方用量可能有短暂延迟。两次官方已用读数如下。

- 本轮优化曲线研究开始时的基线：已用 152.2114 元，记录于 2026-12-06 23:55:02（Asia/Shanghai，UTC+8），官方调用 1264 次。
- 整理这些笔记时的最近一次官方读数：已用 765.0151 元，官方调用 4101 次。该读数的 `last_updated_at` 为 2026-12-07 01:36:36（Asia/Shanghai）。同一时间戳、相同调用次数下，曾有一次 763.7942 元的读数，其后已用金额向上结算为 765.0151 元，与延迟计费相符。
- 增量：\(765.0151-152.2114=612.8037\) 元（2837 次官方调用）。

本项目中 HyProver 的全部角色（main、workers 与 verifier）都使用 step-5，经由上述 StepThesis 计划。

这些证明由该多代理证明程序写出，并经过独立的自动验证器检查。F015、F027、F031、F038、F041、F043 的关键轨道与不等式另经独立复算。这不是 Lean 形式化，也不是证明助手中的形式验证。该自动验证器曾经接受过 F023 中不正确的分数；因此 F023 被单独标出，并且数值例子作了复算。

## 引用

Guy Barzilai, Ohad Shamir, Moslem Zamani, *Are Convex Optimization Curves Convex?*, arXiv:2503.10138, v3, 28 June 2025. <https://arxiv.org/abs/2503.10138>

上述两个讨论问题的笔记，2026 年 12 月整理：<https://github.com/libinyam/optimization-curve-convexity>

---

## English

These notes record answers to two questions in the discussion of Guy Barzilai, Ohad Shamir, and Moslem Zamani, *Are Convex Optimization Curves Convex?* ([arXiv:2503.10138](https://arxiv.org/abs/2503.10138), v3, 28 June 2025). The notes were compiled in December 2026.

### The two questions

Let \(f\) be convex and \(L\)-smooth, and let constant-step gradient descent be \(x_{n+1}=x_n-\eta\nabla f(x_n)\). The optimization curve is the linear interpolation of the points \((n,f(x_n))\). It is convex if and only if the decreases \(\delta_n=f(x_n)-f(x_{n+1})\) are nonincreasing. Values decrease for \(\eta\in(0,2/L)\). The paper proves that the curve is convex for \(\eta\in(0,7/(4L)]\), and that for every \(L>0\) there is a convex \(L\)-smooth one-dimensional example such that, for every \(\eta\in(7/(4L),2/L)\), the curve is not convex. That argument only exhibits a violation at the first step. Gradient-flow curves \(t\mapsto f(x(t))\) are always convex in this class.

Normalize \(L=1\) (1-smooth means that the gradient is \(1\)-Lipschitz, i.e. \(f\) is \(C^{1,1}\)) unless a statement says otherwise. The relevant stepsize window is then \(\eta\in(7/4,2)\).

A block of length \(k\) means \(k\) successive strict increases. Length 2 is \(\delta_n<\delta_{n+1}<\delta_{n+2}\). Length 5 is \(\delta_0<\cdots<\delta_5\).

#### Question 1. Can convexity fail at more than one index?

**Yes, already in one dimension.**

- **F002.** There is an explicit convex 1-smooth function on \(\mathbb R\), not \(C^2\), with infinitely many isolated even-index violations at \(\eta=31/16\). Take
  \[
  f(t)=\begin{cases}
  t^2/2,&t\le 0,\\
  (4/9)t^2,&0\le t\le 1,\\
  (8/9)t-4/9,&t\ge 1,
  \end{cases}
  \qquad x_0=-1,\qquad \eta=31/16.
  \]
  Then \(x_{2k}=-(65/96)^k\), \(x_{2k+1}=(15/16)(65/96)^k\), \(\delta_{2k}=(7/64)(65/96)^{2k}\), and \(\delta_{2k+1}=(2975/18432)(65/96)^{2k}\), so \(\delta_{2k}/\delta_{2k+1}=2016/2975<1\), while \(\delta_{2k+1}>\delta_{2k+2}\).
- **F006 and F011.** If the unsmoothed margins are large enough, mollification produces a \(C^2\), and a \(C^\infty\), convex 1-smooth function with any prescribed finite number of isolated violations.
- **F004.** If \(f:\mathbb R\to\mathbb R\) is \(C^2\), convex, and 1-smooth and has a minimizer, then for every \(\eta\in(0,2)\) the orbit converges to a minimizer and only finitely many strict violations occur. The F004 writeup has a typographical error in an unused \(\lambda=0\) contraction bound; the conclusion still stands.
- Isolated violations can occur infinitely often with no consecutive block.
- The one-dimensional pattern embeds in every dimension as \(F(x)=f_*(x_1)\).

#### Question 2. Can a consecutive concave block of length at least 2 occur?

**No in one dimension, for every \(\eta\in(0,2)\)** (F008, F009, F010). For \(1<\eta<2\) the stronger bound \(\delta_{n+2}\le\delta_n\) holds for every \(n\ge 0\) (F009).

**Separable sums cannot produce such a block.** If \(1<\eta<2\) and each \(f_i:\mathbb R\to\mathbb R\) is convex and 1-smooth, the decrease of \(F(x)=\sum_i f_i(x_i)\) is the sum of the coordinate decreases. F009 gives \(\delta^{(i)}_{n+2}\le\delta^{(i)}_n\) on each coordinate, and therefore on \(F\). F012 records the same conclusion for finite sums of C001-type coordinates when \(\eta\in(7/4,2)\).

**Yes for coupled (nonseparable) functions in dimension at least 2.** The explicit unsmoothed examples have the form \(f=\frac12\mathrm{dist}(\cdot,C)^2\) for a convex polytope \(C\), with \(\eta\in(7/4,2)\). Coordinate padding (F022) embeds the two-dimensional examples into every dimension \(d\ge 2\). That is not a new phenomenon.

No general classification is claimed, and no upper bound on block length is claimed. Length 5 is an explicit example, not a proved maximum.

### Main examples

#### Length 2, from a triangle

**F015.** Let \(C=\mathrm{conv}\{(1,-3),(2,-3),(1,0)\}\), \(\eta=99/50\), and \(x_0=(0,0)\). Then \(f\) is convex and 1-smooth, and
\[
\delta_0=\frac{3391}{50000},\qquad
\delta_1=\frac{173157719}{1250000000},\qquad
\delta_2=\frac{4813918254271}{31250000000000},
\]
so \(\delta_0<\delta_1<\delta_2\). These fractions were recomputed independently.

Mollification is F006 in one dimension and F016 in \(\mathbb R^n\). A block \(\delta_0<\cdots<\delta_k\) of length \(k\) needs \(N=k+1\), so that every margin is covered.

- \(C^2\): F017 and F018 (polynomial kernel, \(\varepsilon=10^{-3}\), \(N=3\)).
- \(C^\infty\): F020 (standard bump, \(\varepsilon=1/2000\), \(N=3\)).
- **F021** is not the preferred \(C^2\) reference: it uses \(N=2\), which does not cover the second margin. **F019** was revoked for the same \(N=2\) error. The correct \(C^\infty\) proof is F020.

#### Length 3

All of the following use a stepsize in the open interval \((7/4,2)\).

| Fact | Set | Stepsize and initial point |
| --- | --- | --- |
| F026 | \(T=\mathrm{conv}\{(-7/2,-5/2),(0,3),(-7/2,-1/2)\}\) | \(\eta=101/51\), \(x_0=(3/2,2)\) |
| F028 | \(T=\mathrm{conv}\{(1,-4),(2,-3),(3,0)\}\) | \(\eta=199/100\), \(x_0=(-1,2)\) |
| F029 | \(T=\mathrm{conv}\{(0,0),(2,3),(2,4)\}\) | \(\eta=99/50\), \(x_0=(69/10,-47/10)\) |
| F038 | \(K=\mathrm{conv}\{(0,-5),(2,-2),(4,2),(2,-1)\}\) | \(\eta=99/50\), \(x_0=(7,-10)\) |

In F038, \(K\) is a strictly convex quadrilateral. The unsmoothed block has length 3. The function is nonseparable and is not a one-dimensional embedding. The orbit was recomputed independently. Its \(C^\infty\) mollification is F041 (\(\varepsilon=1/2000\)). The \(C^\infty\) mollification of F029 is F032.

**F025** gives length 3 only at the endpoint \(\eta=2\), for \(K=\mathrm{conv}\{(0,0),(1,0),(3,2)\}\) and \(x_0=(5,0)\). It is not an example in the open interval \((7/4,2)\).

#### Length 5

- **F027.** \(C=\mathrm{conv}\{(-3,-3),(-3,-2),(-2,1)\}\), \(\eta=199/100\), \(x_0=(0,0)\), unsmoothed, with \(\delta_0<\cdots<\delta_5\). The \(C^2\) mollification is F033 (\(\varepsilon=1/50000\)). The \(C^\infty\) mollification is F036. F037 is another \(C^\infty\) writeup of the same example, not a new example.
- **F031.** The F028 triangle extended to length 5, with the same \(T\), \(\eta=199/100\), and \(x_0=(-1,2)\), and with \(\delta_0<\cdots<\delta_5\). The \(C^\infty\) mollification is F035 (\(\varepsilon=1/300000\)).

The exact margins in F027 and F031 were recomputed independently and match the proofs.

#### A closed form that is not squared distance to a polytope

**F039** is the smoothness, strong-convexity, and 1-smoothness lemma for a log-sum-exp family. **F043** is an example from that family. It is not \(\frac12\mathrm{dist}(\cdot,C)^2\) for any polytope.

The sites are \(a_1=(0,0)\), \(a_2=(1,0)\), and \(a_3=(14/15,1/3)\), with \(\tau=12\) and \(c=48/49\):
\[
f(x_1,x_2)=\frac{48}{49}\left[\frac{x_1^2+x_2^2}{2}+12\log\left(1+e^{(1/2-x_1)/12}+e^{(221/450-(14/15)x_1-(1/3)x_2)/12}\right)\right].
\]
Take \(\eta=637/320\in(7/4,2)\) and \(x_0=(28,11)\). Then \(f\) is \(C^\infty\), \(48/49\)-strongly convex, 1-smooth, and nonseparable. The mixed partial at the origin lies in \([0.002574,0.002575]\), hence is nonzero. The proof's outward enclosures give \(\delta_1-\delta_0\ge 5.47009>5.47\), so \(\delta_0<\delta_1\) and the consecutive block has length 2.

Independent check: `python3 checks/check_f043.py`, at 80 decimal digits. The printed values satisfy the proof's outward enclosures, with \(\delta_1-\delta_0\approx 5.48213>5.47\) and mixed partial at the origin about \(0.0025741\).

### Facts that are not main results

Statements: [`notes/statements.md`](notes/statements.md). Index: [`notes/fact-manifest.tsv`](notes/fact-manifest.tsv).

- **F003.** The correct finite one-dimensional interpolation theorem. F001 is revoked (an off-by-one).
- **F005, F007, F013, F014.** Classifications of one-dimensional subclasses or tails. They are incremental once F008, F009, and F010 are in place.
- **F024, F040.** Interpolation data, not closed-form functions.
- **F030.** A general lemma on squared distance to a polytope.
- **F034, F042.** Conditional mollifications. Each depends on an interpolation hypothesis or a projection-table hypothesis that is not proved. They are not closed-form examples. Even if the hypothesis held, F042 would still be squared distance to a polytope.
- **F023.** The qualitative claim stands: on the unsmoothed F015 orbit, \(\delta_0<\delta_1<\delta_2\) but \(\delta_3<\delta_2\). The numerator of the displayed difference \(x_4-p_4\) in the proof file is wrong. Use [`notes/F023-fraction-correction.md`](notes/F023-fraction-correction.md), and do not cite that incorrect numerator. This does not rule out blocks of length at least 3 for coupled functions.

F001 and F019 are revoked. They are kept only under [`proofs/revoked/`](proofs/revoked/), with a warning, and are not premises.

### Model and cost

The incremental cost of this research is **612.8037 CNY**, over 2837 official calls.

Official StepThesis usage, from StepFun's research support program (阶跃科研助力计划 / 阶跃星辰), may have a short delay. The two official used readings are as follows.

- Baseline at the start of this optimization-curves run: official used 152.2114 CNY, recorded 2026-12-06 23:55:02 Asia/Shanghai (UTC+8), 1264 official calls.
- Latest official reading when these notes were prepared: official used 765.0151 CNY, 4101 official calls. The `last_updated_at` value on that reading is 2026-12-07 01:36:36 Asia/Shanghai. At that same timestamp and the same call count, a reading of 763.7942 CNY was followed by an upward settlement to 765.0151 CNY, consistent with delayed billing.
- Increment: \(765.0151-152.2114=612.8037\) CNY (2837 official calls).

Every HyProver role in this project (main, workers, and verifier) used step-5, through that StepThesis program.

The proofs were produced by this multi-agent prover and checked by an independent automated verifier. Key orbits and inequalities, including F015, F027, F031, F038, F041, and F043, were recomputed independently. This is not a Lean formalization, and it is not formal verification in a proof assistant. The automated verifier once accepted the incorrect F023 fractions. That is why F023 is flagged separately and why the numerical examples were recomputed.

### Citation

Guy Barzilai, Ohad Shamir, and Moslem Zamani, *Are Convex Optimization Curves Convex?*, arXiv:2503.10138, v3, 28 June 2025. <https://arxiv.org/abs/2503.10138>

Notes on the two discussion questions, compiled December 2026: <https://github.com/libinyam/optimization-curve-convexity>
