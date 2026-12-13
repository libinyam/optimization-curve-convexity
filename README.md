# 优化曲线的凸性

梯度下降的结论：一维可以有无穷多个孤立违背，但没有连续凹块；维数至少为 2 时已经写出长度 2、3 与 5 的连续凹块，长度 5 不是已证上界。精确线搜索 Newton 的结论：步长被取到且减量不超过 $`1/4`$ 之后下降量非增，但整条曲线不必为凸；固定的可分对数可以有任意多个孤立失败；每个长度 $`L\ge 2`$ 的连续凹块都存在，而且每个固定维数 $`d\ge 2`$ 都没有有限上界 $`L(d)`$ 。笔记整理于 2026 年 12 月。

## 梯度下降

本仓库记录对 Guy Barzilai、Ohad Shamir 与 Moslem Zamani, *Are Convex Optimization Curves Convex?*（[arXiv:2503.10138](https://arxiv.org/abs/2503.10138)，v3，2025-06-28）中两个公开问题的回答。笔记整理于 2026 年 12 月。

## 问题与结论

设 $`f`$ 凸且 $`L`$-光滑，常步长梯度下降为 $`x_{n+1}=x_n-\eta\nabla f(x_n)`$。优化曲线是点列 $`(n,f(x_n))`$ 的线性插值，它为凸当且仅当下降量 $`\delta_n=f(x_n)-f(x_{n+1})`$ 非增。论文已证明：$`\eta\in(0,7/(4L)]`$ 时曲线为凸；而对每个 $`L`$，存在一维反例使得每个 $`\eta\in(7/(4L),2/L)`$ 上曲线不凸。下文取 $`L=1`$，关注 $`\eta\in(7/4,2)`$。长度为 $`k`$ 的连续凹块是指 $`k`$ 次相继的严格上升，例如长度 2 即 $`\delta_n\lt \delta_{n+1}\lt \delta_{n+2}`$。

- **问题 1（凸性可否在多个迭代处失败？）** 可以，一维即可。F002 给出凸、1-光滑、非 $`C^2`$ 的显式例子，在 $`\eta=31/16`$ 上有无穷多个孤立的偶数指标违背。裕量足够时，磨光可得到带任意有限个孤立违背的 $`C^2`$ 或 $`C^\infty`$ 例子（F006、F011）。若再假定 $`C^2`$ 且有极小点，则严格违背只有有限次（F004）。
- **问题 2（可否出现连续凹块？）** 一维对所有 $`\eta\in(0,2)`$ 都不可以（F008–F010）；当 $`1\lt \eta\lt 2`$ 时更有 $`\delta_{n+2}\le\delta_n`$（F009）。可分和 $`F(x)=\sum_i f_i(x_i)`$ 同样不行（F012）。维数 $`\ge 2`$ 的耦合函数上可以，已有长度 2、3、5 的闭式例子，并可磨成 $`C^\infty`$。长度 5 是已写出的例子，不是已证的上界。

## 主要例子

F002 取 $`x_0=-1`$、$`\eta=31/16`$，

$$
f(t)=\begin{cases}
t^2/2, & t\le 0,\\
(4/9)t^2, & 0\le t\le 1,\\
(8/9)t-4/9, & t\ge 1,
\end{cases}
$$

则 $`\delta_{2k}/\delta_{2k+1}=2016/2975\lt 1`$，同时 $`\delta_{2k+1}\gt \delta_{2k+2}`$。一维模式按 $`F(x)=f_*(x_1)`$ 嵌入任意维。

以下耦合例子除 F043 外均取 $`f=\tfrac12\mathrm{dist}(\cdot,C)^2`$。磨光依据 F016；长度为 $`k`$ 的块需要 $`N=k+1`$。二维例子经坐标填充嵌入每个 $`d\ge 2`$（F022）。

| 事实 | 集合 | $`\eta`$ | $`x_0`$ | 块长 | 磨光 |
| --- | --- | --- | --- | --- | --- |
| F015 | $`\mathrm{conv}\{(1,-3),(2,-3),(1,0)\}`$ | $`99/50`$ | $`(0,0)`$ | 2 | $`C^2`$：F017、F018；$`C^\infty`$：F020 |
| F026 | $`\mathrm{conv}\{(-7/2,-5/2),(0,3),(-7/2,-1/2)\}`$ | $`101/51`$ | $`(3/2,2)`$ | 3 | |
| F028 | $`\mathrm{conv}\{(1,-4),(2,-3),(3,0)\}`$ | $`199/100`$ | $`(-1,2)`$ | 3 | |
| F029 | $`\mathrm{conv}\{(0,0),(2,3),(2,4)\}`$ | $`99/50`$ | $`(69/10,-47/10)`$ | 3 | $`C^\infty`$：F032 |
| F038 | $`\mathrm{conv}\{(0,-5),(2,-2),(4,2),(2,-1)\}`$（严格凸四边形） | $`99/50`$ | $`(7,-10)`$ | 3 | $`C^\infty`$：F041 |
| F027 | $`\mathrm{conv}\{(-3,-3),(-3,-2),(-2,1)\}`$ | $`199/100`$ | $`(0,0)`$ | 5 | $`C^2`$：F033；$`C^\infty`$：F036 |
| F031 | 与 F028 相同 | $`199/100`$ | $`(-1,2)`$ | 5 | $`C^\infty`$：F035 |

F015 的下降量为 $`\delta_0=3391/50000`$，$`\delta_1=173157719/1250000000`$，$`\delta_2=4813918254271/31250000000000`$。F038 不可分，也不是一维嵌入。F025 只在边界 $`\eta=2`$ 上给出长度 3，不是开区间 $`(7/4,2)`$ 中的例子。F021 不能作为 $`C^2`$ 依据（$`N=2`$ 盖不住第二个裕量）；F019 因同一错误已撤销。F037 是 F027 的另一份 $`C^\infty`$ 写稿，不是新例子。

**F043** 不是多面体距离平方。取 $`a_1=(0,0)`$，$`a_2=(1,0)`$，$`a_3=(14/15,1/3)`$，$`\tau=12`$，$`c=48/49`$，

$$
f(x_1,x_2)=\frac{48}{49}\Bigl[\frac{x_1^2+x_2^2}{2}+12\log\bigl(1+e^{(1/2-x_1)/12}+e^{(221/450-(14/15)x_1-(1/3)x_2)/12}\bigr)\Bigr],
$$

再取 $`\eta=637/320`$、$`x_0=(28,11)`$。则 $`f`$ 为 $`C^\infty`$、$`48/49`$-强凸、1-光滑、不可分，且 $`\delta_0\lt \delta_1`$（$`\delta_1-\delta_0\approx 5.48213`$）。光滑性依据见 F039。独立校验：`python3 checks/check_f043.py`。

## 其他事实

完整陈述见 [`notes/statements.md`](notes/statements.md)，索引见 [`notes/fact-manifest.tsv`](notes/fact-manifest.tsv)，证明见 [`proofs/`](proofs/)。

- F003：正确的一维有限轨道插值定理。F001 已撤销（指标差一）。
- F005、F007、F013、F014：一维子类或尾部分类。
- F024、F040：插值数据，不是闭式函数。
- F030：多面体距离平方的一般引理。
- F034、F042：条件磨光，依赖未证明的假设，不是闭式例子。
- F023：定性结论 $`\delta_0\lt \delta_1\lt \delta_2`$ 但 $`\delta_3\lt \delta_2`$ 成立，但证明文件中的精确分数有误，以 [`notes/F023-fraction-correction.md`](notes/F023-fraction-correction.md) 为准。
- 已撤销的 F001、F019 仅放在 [`proofs/revoked/`](proofs/revoked/)。

这些证明由 HyProver（模型 step-5）生成，并经自动验证器检查；F015、F027、F031、F038、F041、F043 的关键数值另经独立复算。这不是 Lean 形式化。

## 模型与费用

模型为 step-5（阶跃星辰 StepThesis 科研助力计划），本项研究费用 612.8037 元（2837 次调用）。

## 引用

Guy Barzilai, Ohad Shamir, Moslem Zamani, *Are Convex Optimization Curves Convex?*, arXiv:2503.10138, v3, 28 June 2025. <https://arxiv.org/abs/2503.10138>

## 精确线搜索 Newton

设 $`f`$ 是开凸域上的标准自协调函数，Hessian 处处正定，最小值被取到。Newton 方向为 $`d(x)=-\nabla^2 f(x)^{-1}\nabla f(x)`$ ，减量为 $`\lambda(x)=\sqrt{\nabla f(x)^\top\nabla^2 f(x)^{-1}\nabla f(x)}`$ 。精确线搜索在可行射线上取到最小值，下降量记为 $`\delta_k=f(x_k)-f(x_{k+1})`$ 。长度为 $`L`$ 的连续凹块是 $`L`$ 次相继严格上升，即 $`\delta_n\lt \delta_{n+1}\lt \cdots\lt \delta_{n+L}`$ 。以下 F 编号按项目分开，与梯度下降的 F001–F043 不是同一批事实。

- **尾部凸性，`newton-tail` F010。** 若每一步的线搜索最小值都被取到，且 $`\lambda_N\le 1/4`$ ，则对所有 $`k\ge N`$ 有 $`\delta_{k+1}\le\delta_k`$ 。 $`1/4`$ 是显式保守阈值，不是最优常数。这只约束尾部。整条优化曲线不必为凸：可分对数 $`f(x,y)=x-\log x+y-\log y`$ 从 $`(2,1/10)`$ 出发满足 $`\delta_0\lt \delta_1`$ 且 $`\delta_1\gt \delta_2`$ ，其中 $`\delta_0\approx 0.661494`$ ， $`\delta_1\approx 0.907354`$ 。这是孤立上升，不是长度 2 的连续凹块。同一项目的 F007 证明，即使 $`\lambda\lt 1/4`$ ，线搜索最小值也不必被取到，所以“被取到”不能从假设里删去。F011 说明，射线走到端点时函数值趋于 $`+\infty`$ ，最小值就被取到。
- **孤立失败无上界，`newton-isolated` F019。** 对上面这个固定的 $`f`$ ，线搜索步长被取到，因此一旦减量降到 $`1/4`$ ，尾部定理就排除之后的失败。F019 证明的是，当初值变动时孤立失败的个数没有上界。有效闭包是 F019，以及 F016、F015、F005、F001、F002。这些事实已被独立验证器接受。归档里没有通过的控制器全文复验：一次完成复验因后来撤销的 F008 记为 `fact_defect` ，另一次因引用已撤销的 F017 记为 `stale` 。F007、F008、F010、F011、F013、F014、F017、F018 已撤销，不是定理。
- **长度至少为 2 的连续凹块，`newton-concave` F002。** 取 $`D=(0,\infty)^3`$ ， $`a=(1600,1/25000,32)`$ ， $`f(x)=\sum_i(a_i x_i-\log x_i)`$ ， $`z_0=(17/10000,\,3/4,\,23/500)`$ 。有理区间为 $`\delta_0\in[1.11173337,\,1.11173338]`$ ， $`\delta_1\in[1.19718056,\,1.19718175]`$ ， $`\delta_2\in[1.28611926,\,1.28615442]`$ ，故 $`\delta_0\lt \delta_1\lt \delta_2`$ 。二维例子 F006 与 F007 也给出长度至少 2 的块。它们由独立验证器接受，不在只复验 F002 的完成链里。
- **任意长度，`newton-concave-length` F015。** 对每个整数 $`L\ge 2`$ ，令 $`M=L+1`$ 。在整个 $`\mathbb R^M`$ 上有 $`C^\infty`$ 标准自协调函数，Hessian 正定，最小值被取到，精确线搜索下降量为 $`\delta_k=S(1+k/M)`$ ，其中 $`S`$ 充分大。于是 $`\delta_0\lt \cdots\lt \delta_L`$ 。可分对数路线 F019 独立地得到每个 $`L\ge 2`$ ，维数也随 $`L`$ 增长。F019 由独立验证器接受，不在只复验 F015 的完成链里。
- **固定维数没有有限上界，`newton-concave-dimension` F019。** 对每个固定的 $`d\ge 2`$ 和每个 $`L\ge 2`$ ，整个 $`\mathbb R^d`$ 上都存在标准自协调函数，Hessian 正定，最小值被取到，且 $`\Delta_0\lt \cdots\lt \Delta_L`$ 。因此不存在只依赖于 $`d`$ 的有限上界 $`L(d)`$ 。完成链是 F003、F013、F015、F017、F019：先在平面上做出任意长度，再添上欧氏二次坐标升到 $`\mathbb R^d`$ 。

F021 与 F025 是独立验证器接受的二维固定函数结果，不在上面这条五事实完成链里。F021 取开单纯形上 $`x\gt 0`$ ， $`y\gt 0`$ 且 $`x+y\lt 1`$ 的函数 $`f(x,y)=-24y-\log x-\log y-\log(1-x-y)`$ ，对每个 $`L\ge 2`$ 都有长度 $`L`$ 的连续凹块。F025 把竖直项推广为 $`f_B(x,y)=-By-\log x-\log y-\log(1-x-y)`$ ，对所有 $`B\gt \tfrac{15}{4}(\sqrt{3}-1)`$ 同样成立。

| 项目 | 结论 | 复验 |
| --- | --- | --- |
| `newton-tail` F010 | 减量不超过 $`1/4`$ 则尾部下降量非增 | 控制器全文复验，5 个事实 |
| `newton-isolated` F019 | 固定可分对数上孤立失败次数无上界 | 仅独立验证器；无通过的完成复验 |
| `newton-concave` F002 | 三维可分对数， $`\delta_0\lt \delta_1\lt \delta_2`$ | 控制器全文复验，1 个事实 |
| `newton-concave-length` F015 | 每个 $`L\ge 2`$ ，定义在 $`\mathbb R^{L+1}`$ | 控制器全文复验，1 个事实 |
| `newton-concave-dimension` F019 | 每个固定 $`d\ge 2`$ 都没有有限 $`L(d)`$ | 控制器全文复验，5 个事实 |

独立校验：`python3 checks/check_newton_concave_f002.py` ，`python3 checks/check_newton_f015_quadratics.py` ，`python3 checks/check_newton_simplex.py` ，`python3 checks/check_newton_tail.py` 。

这些证明由 HyProver 生成，模型为 step-5 ，并经独立验证器检查。上表中四个已完成项目的目标链通过了控制器全文复验，完成记录均为 `formal_certificate: false` ，目前没有 Lean 形式化证书。`newton-isolated` 没有通过的完成复验，也没有形式化证书。陈述见 [`notes/newton/statements.md`](notes/newton/statements.md) ，索引见 [`notes/newton/fact-manifest.tsv`](notes/newton/fact-manifest.tsv) ，证明见 [`proofs/newton/`](proofs/newton/) 。已撤销的记录只放在 [`proofs/newton/revoked/`](proofs/newton/revoked/) ，说明见 [`notes/newton/revoked.md`](notes/newton/revoked.md) 。

---

# Convexity of Optimization Curves

Gradient descent: one dimension can have infinitely many isolated violations and no consecutive concave block; in dimension at least 2 there are explicit blocks of lengths 2, 3, and 5, and length 5 is not a proved upper bound. Exact-line-search Newton: once an attained step has Newton decrement at most $`1/4`$ , later decreases are nonincreasing, but the whole curve need not be convex; one fixed separable logarithm has arbitrarily many isolated failures; every length $`L\ge 2`$ occurs, and no finite bound $`L(d)`$ exists in any fixed dimension $`d\ge 2`$ . Compiled in December 2026.

## Gradient descent

Notes on two open questions in Guy Barzilai, Ohad Shamir, and Moslem Zamani, *Are Convex Optimization Curves Convex?* ([arXiv:2503.10138](https://arxiv.org/abs/2503.10138), v3, 28 June 2025). Compiled in December 2026.

## Questions and answers

Let $`f`$ be convex and $`L`$-smooth, and let constant-step gradient descent be $`x_{n+1}=x_n-\eta\nabla f(x_n)`$. The optimization curve is the linear interpolation of the points $`(n,f(x_n))`$. It is convex if and only if the decreases $`\delta_n=f(x_n)-f(x_{n+1})`$ are nonincreasing. The paper proves convexity for $`\eta\in(0,7/(4L)]`$, and that for every $`L`$ there is a one-dimensional counterexample for every $`\eta\in(7/(4L),2/L)`$. Below we take $`L=1`$ and focus on $`\eta\in(7/4,2)`$. A consecutive concave block of length $`k`$ means $`k`$ successive strict increases; length 2 is $`\delta_n\lt \delta_{n+1}\lt \delta_{n+2}`$.

- **Question 1 (can convexity fail at more than one iterate?).** Yes, already in one dimension. F002 gives an explicit convex 1-smooth function that is not $`C^2`$, with infinitely many isolated even-index violations at $`\eta=31/16`$. If unsmoothed margins are large enough, mollification yields $`C^2`$ or $`C^\infty`$ examples with any prescribed finite number of isolated violations (F006, F011). If the function is also $`C^2`$ and has a minimizer, only finitely many strict violations occur (F004).
- **Question 2 (can a consecutive concave block occur?).** No in one dimension, for every $`\eta\in(0,2)`$ (F008–F010); moreover $`\delta_{n+2}\le\delta_n`$ whenever $`1\lt \eta\lt 2`$ (F009). Separable sums $`F(x)=\sum_i f_i(x_i)`$ likewise cannot (F012). Yes for coupled functions in dimension $`\ge 2`$: there are closed-form examples of lengths 2, 3, and 5, including $`C^\infty`$ smoothings. Length 5 is an explicit example, not a proved upper bound.

## Main examples

F002 uses $`x_0=-1`$ and $`\eta=31/16`$, with the piecewise function displayed above, and satisfies $`\delta_{2k}/\delta_{2k+1}=2016/2975\lt 1`$ while $`\delta_{2k+1}\gt \delta_{2k+2}`$. The one-dimensional pattern embeds into every dimension as $`F(x)=f_*(x_1)`$.

Except for F043, the coupled examples below are $`f=\tfrac12\mathrm{dist}(\cdot,C)^2`$. Mollification follows F016; a block of length $`k`$ needs $`N=k+1`$. Coordinate padding embeds the two-dimensional examples into every $`d\ge 2`$ (F022).

| Fact | Set | $`\eta`$ | $`x_0`$ | Length | Smoothing |
| --- | --- | --- | --- | --- | --- |
| F015 | $`\mathrm{conv}\{(1,-3),(2,-3),(1,0)\}`$ | $`99/50`$ | $`(0,0)`$ | 2 | $`C^2`$: F017, F018; $`C^\infty`$: F020 |
| F026 | $`\mathrm{conv}\{(-7/2,-5/2),(0,3),(-7/2,-1/2)\}`$ | $`101/51`$ | $`(3/2,2)`$ | 3 | |
| F028 | $`\mathrm{conv}\{(1,-4),(2,-3),(3,0)\}`$ | $`199/100`$ | $`(-1,2)`$ | 3 | |
| F029 | $`\mathrm{conv}\{(0,0),(2,3),(2,4)\}`$ | $`99/50`$ | $`(69/10,-47/10)`$ | 3 | $`C^\infty`$: F032 |
| F038 | $`\mathrm{conv}\{(0,-5),(2,-2),(4,2),(2,-1)\}`$ (strictly convex quadrilateral) | $`99/50`$ | $`(7,-10)`$ | 3 | $`C^\infty`$: F041 |
| F027 | $`\mathrm{conv}\{(-3,-3),(-3,-2),(-2,1)\}`$ | $`199/100`$ | $`(0,0)`$ | 5 | $`C^2`$: F033; $`C^\infty`$: F036 |
| F031 | same as F028 | $`199/100`$ | $`(-1,2)`$ | 5 | $`C^\infty`$: F035 |

The decreases in F015 are $`\delta_0=3391/50000`$, $`\delta_1=173157719/1250000000`$, $`\delta_2=4813918254271/31250000000000`$. F038 is nonseparable and is not a one-dimensional embedding. F025 gives length 3 only at the endpoint $`\eta=2`$, so it is not an example in $`(7/4,2)`$. Do not use F021 as the $`C^2`$ reference ($`N=2`$ misses the second margin); F019 was revoked for the same error. F037 is another $`C^\infty`$ writeup of F027, not a new example.

**F043** is not squared distance to a polytope. With sites $`a_1=(0,0)`$, $`a_2=(1,0)`$, $`a_3=(14/15,1/3)`$, $`\tau=12`$, and $`c=48/49`$, the function $`f`$ displayed above, $`\eta=637/320`$, and $`x_0=(28,11)`$, one has a $`C^\infty`$, $`48/49`$-strongly convex, 1-smooth, nonseparable example with $`\delta_0\lt \delta_1`$ ($`\delta_1-\delta_0\approx 5.48213`$). The smoothness lemma is F039. Check: `python3 checks/check_f043.py`.

## Other facts

Full statements: [`notes/statements.md`](notes/statements.md). Index: [`notes/fact-manifest.tsv`](notes/fact-manifest.tsv). Proofs: [`proofs/`](proofs/).

- F003: the correct finite one-dimensional interpolation theorem. F001 is revoked (off-by-one).
- F005, F007, F013, F014: one-dimensional subclass or tail classifications.
- F024, F040: interpolation data, not closed-form functions.
- F030: a general lemma on squared distance to a polytope.
- F034, F042: conditional mollifications, depending on unproved hypotheses; not closed-form examples.
- F023: the qualitative claim $`\delta_0\lt \delta_1\lt \delta_2`$ but $`\delta_3\lt \delta_2`$ stands, but the exact fractions in the proof file are wrong; use [`notes/F023-fraction-correction.md`](notes/F023-fraction-correction.md).
- Revoked F001 and F019 are kept only under [`proofs/revoked/`](proofs/revoked/).

The proofs were produced by HyProver (model step-5) and checked by an automated verifier. Key numerical claims in F015, F027, F031, F038, F041, and F043 were recomputed independently. This is not a Lean formalization.

## Model and cost

The model is step-5, via StepFun's StepThesis program (阶跃科研助力计划 / 阶跃星辰). This research cost 612.8037 CNY (2837 calls).

## Citation

Guy Barzilai, Ohad Shamir, Moslem Zamani, *Are Convex Optimization Curves Convex?*, arXiv:2503.10138, v3, 28 June 2025. <https://arxiv.org/abs/2503.10138>

## Exact-line-search Newton

Let $`f`$ be standard self-concordant on an open convex domain, with positive definite Hessian and an attained minimum. The Newton direction is $`d(x)=-\nabla^2 f(x)^{-1}\nabla f(x)`$ , the Newton decrement is $`\lambda(x)=\sqrt{\nabla f(x)^\top\nabla^2 f(x)^{-1}\nabla f(x)}`$ , and exact line search attains the minimum of $`f`$ along the feasible ray. Write $`\delta_k=f(x_k)-f(x_{k+1})`$ . A consecutive concave block of length $`L`$ is $`L`$ successive strict increases, $`\delta_n\lt \delta_{n+1}\lt \cdots\lt \delta_{n+L}`$ . Fact numbers restart in each Newton project and are not the gradient-descent facts F001–F043.

- **Tail convexity, `newton-tail` F010.** If every exact-line-search minimum is attained and $`\lambda_N\le 1/4`$ , then $`\delta_{k+1}\le\delta_k`$ for every $`k\ge N`$ . The threshold $`1/4`$ is an explicit conservative constant, not an optimal one. It controls only the tail. The whole optimization curve need not be convex: for $`f(x,y)=x-\log x+y-\log y`$ started at $`(2,1/10)`$ , one has $`\delta_0\lt \delta_1`$ and $`\delta_1\gt \delta_2`$ , with $`\delta_0\approx 0.661494`$ and $`\delta_1\approx 0.907354`$ . That increase is isolated, not a block of length 2. F007 in the same project shows that the line-search minimum need not be attained even when $`\lambda\lt 1/4`$ , so attainment stays an explicit hypothesis. F011 shows that a ray whose values tend to $`+\infty`$ at the endpoint does attain its minimum.
- **Unbounded isolated failures, `newton-isolated` F019.** For this fixed $`f`$ , line search is attained, so the tail theorem rules out later failures once the decrement drops to $`1/4`$ . F019 shows that the number of isolated failures is unbounded as the initial point varies. The active closure is F019 together with F016, F015, F005, F001, and F002. Those facts were accepted by the independent verifier. The archive contains no passing controller full-proof revalidation. One completion attempt is recorded as `fact_defect` on the later-revoked F008, and a later attempt is recorded as `stale` because it cited the revoked F017. Revoked F007, F008, F010, F011, F013, F014, F017, and F018 are not theorems.
- **A consecutive block of length at least 2, `newton-concave` F002.** On $`D=(0,\infty)^3`$ , with $`a=(1600,1/25000,32)`$ , $`f(x)=\sum_i(a_i x_i-\log x_i)`$ , and $`z_0=(17/10000,\,3/4,\,23/500)`$ , the certified rational intervals are $`\delta_0\in[1.11173337,\,1.11173338]`$ , $`\delta_1\in[1.19718056,\,1.19718175]`$ , and $`\delta_2\in[1.28611926,\,1.28615442]`$ , so $`\delta_0\lt \delta_1\lt \delta_2`$ . The two-dimensional examples F006 and F007 also give a block of length at least 2. They were accepted by the independent verifier and are outside the completion chain, which revalidated F002 only.
- **Arbitrary length, `newton-concave-length` F015.** For every integer $`L\ge 2`$ , put $`M=L+1`$ . There is a $`C^\infty`$ standard self-concordant function on all of $`\mathbb R^M`$ , with positive definite Hessian and an attained minimum, whose exact-line-search decreases are $`\delta_k=S(1+k/M)`$ for a sufficiently large $`S`$ . Thus $`\delta_0\lt \cdots\lt \delta_L`$ . The separable-log route F019 independently gives every $`L\ge 2`$ , again with dimension growing in $`L`$ . F019 was accepted by the independent verifier and is outside the completion chain, which revalidated F015 only.
- **No finite bound in fixed dimension, `newton-concave-dimension` F019.** For every fixed $`d\ge 2`$ and every $`L\ge 2`$ , some standard self-concordant function on all of $`\mathbb R^d`$ , with positive definite Hessian and an attained minimum, satisfies $`\Delta_0\lt \cdots\lt \Delta_L`$ . No finite bound $`L(d)`$ exists. The completion chain is F003, F013, F015, F017, and F019: arbitrary length is built in the plane, then Euclidean quadratic coordinates raise the construction to $`\mathbb R^d`$ .

F021 and F025 were accepted by the independent verifier and lie outside that five-fact completion chain. F021 takes $`f(x,y)=-24y-\log x-\log y-\log(1-x-y)`$ on the open simplex $`x\gt 0`$ , $`y\gt 0`$ , $`x+y\lt 1`$ , and produces a block of every length $`L\ge 2`$ . F025 extends the vertical tilt to $`f_B(x,y)=-By-\log x-\log y-\log(1-x-y)`$ for every $`B\gt \tfrac{15}{4}(\sqrt{3}-1)`$ .

| Project | Conclusion | Revalidation |
| --- | --- | --- |
| `newton-tail` F010 | decreases are nonincreasing once the decrement is at most $`1/4`$ | controller full-proof revalidation, 5 facts |
| `newton-isolated` F019 | isolated failures of one separable logarithm are unbounded over initial points | independent verifier only; no passing completion |
| `newton-concave` F002 | a 3D separable logarithm with $`\delta_0\lt \delta_1\lt \delta_2`$ | controller full-proof revalidation, 1 fact |
| `newton-concave-length` F015 | every $`L\ge 2`$ , on $`\mathbb R^{L+1}`$ | controller full-proof revalidation, 1 fact |
| `newton-concave-dimension` F019 | no finite $`L(d)`$ for any fixed $`d\ge 2`$ | controller full-proof revalidation, 5 facts |

Checks: `python3 checks/check_newton_concave_f002.py`, `python3 checks/check_newton_f015_quadratics.py`, `python3 checks/check_newton_simplex.py`, and `python3 checks/check_newton_tail.py`.

The proofs were produced by HyProver, model step-5, and checked by an independent verifier. For the four completed projects in the table, the target chain passed controller full-proof revalidation with `formal_certificate: false`. There is no Lean formal certificate. `newton-isolated` has neither a passing completion revalidation nor a formal certificate. Statements: [`notes/newton/statements.md`](notes/newton/statements.md). Index: [`notes/newton/fact-manifest.tsv`](notes/newton/fact-manifest.tsv). Proofs: [`proofs/newton/`](proofs/newton/). Revoked records are kept only under [`proofs/newton/revoked/`](proofs/newton/revoked/); see [`notes/newton/revoked.md`](notes/newton/revoked.md).
