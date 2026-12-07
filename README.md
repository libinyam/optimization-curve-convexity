# 梯度下降优化曲线的凸性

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

模型为 step-5（阶跃星辰 StepThesis 科研助力计划）。本项研究的官方增量费用为 **612.8037 元**（2837 次调用）：开始前已用 152.2114 元（2026-12-06 23:55:02，Asia/Shanghai），整理时官方已用 765.0151 元。用量接口可能有短暂延迟。

## 引用

Guy Barzilai, Ohad Shamir, Moslem Zamani, *Are Convex Optimization Curves Convex?*, arXiv:2503.10138, v3, 28 June 2025. <https://arxiv.org/abs/2503.10138>

---

# Convexity of Gradient-Descent Optimization Curves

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

The model is step-5, via StepFun's StepThesis program (阶跃科研助力计划 / 阶跃星辰). The official incremental cost of this research is **612.8037 CNY** (2837 calls): official used 152.2114 CNY at the start (2026-12-06 23:55:02 Asia/Shanghai) and 765.0151 CNY when these notes were prepared. The usage API may have a short delay.

## Citation

Guy Barzilai, Ohad Shamir, Moslem Zamani, *Are Convex Optimization Curves Convex?*, arXiv:2503.10138, v3, 28 June 2025. <https://arxiv.org/abs/2503.10138>
