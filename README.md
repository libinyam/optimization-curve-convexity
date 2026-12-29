# 优化曲线的凸性

## 独立研究更新

[论文 PDF](paper/main.pdf) · [LaTeX](paper/main.tex) · [证明与复现入口](notes/research/README.md) · [审计补记](notes/research/audit.md)

连续凹块的长度 $`L`$ 指 $`L+1`$ 个下降量中的 $`L`$ 次相继严格上升。以下是本次独立研究的结论。下文保留的 F 编号、旧阈值、模型费用及复验记录只描述原 HyProver 项目。

- **梯度下降。** 对凸、1-光滑函数，固定步长 $`0<h<2`$ 时，任意维数的最大块长 $`M_d(h)<1+1/(2(2-h))`$。在每个固定维数 $`d\ge2`$，有 $`\lim_{h\uparrow2}(2-h)M_d(h)=1/2`$，光滑强凸例子也能达到这个极限。单看无界性，只需窄三角形的距离平方。[证明](notes/research/gradient-blocks.md) · [长度 60、99 的有理例子](checks/check_gradient_blocks.py)
- **相邻下降量之比。** 初始减量 $`\lambda\downarrow0`$ 时，精确线搜索的 $`\delta_1/\delta_0`$ 上确界在可达类中为 $`\lambda^2+(5/24+\log(4/3)/4)\lambda^4+o(\lambda^4)`$，在闭函数类中为 $`\lambda^2-\Theta(\lambda^3)`$。[两项指标的最优权衡](notes/research/joint.md) · [抛物线族比较与匹配构造](notes/research/ratio.md)
- **精确线搜索的小减量渐近。** 初始减量 $`\lambda\downarrow0`$ 时，下一步减量的上确界在三个类中严格分离。闭函数类为 $`\lambda^2-\Theta(\lambda^3)`$，全局极小值与每次搜索都可达但允许开域限制的类为 $`\lambda^2+\tfrac12\lambda^4+o(\lambda^4)`$，只要求首段局部实现的类为 $`\lambda^2+\tfrac14\lambda^4\log(1/\lambda)+O(\lambda^4)`$。[正六边形界](notes/research/hexagon.md) · [匹配构造](notes/research/critical-jet.md) · [闭类与局部类](notes/research/decrement-order.md) · [中间类证明](notes/research/attained-order.md)
- **平面上的三阶导数。** 单点满足自协调不等式的任意三阶数据，都可在全平面上实现，三阶导数的 Hölder 指数可指定为任意 $`0<\alpha<1`$。若要求三阶导数局部 Lipschitz，恰好排除饱和谐和三次型。[完整分类](notes/research/point-jets.md) · [三维障碍](notes/research/tetrahedron.md) · [保持有限轨迹的三阶数据替换](notes/research/assign-jets.md)
- **单步减量与可实现性。** 固定初始减量在 $`(0,1)`$ 内，维数至少二。对精确线搜索和全步 Newton，闭函数类的下一步减量上确界严格小于只在首段邻域满足自协调不等式的局部类。局部类不要求全局最小值或后续搜索存在。[局部控制与严格差距](notes/research/local-control.md) · [饱和三阶导数的障碍](notes/research/saturated-arc.md)
- **精确线搜索 Newton。** 假设全局极小值和每次射线搜索的极小值都取到。$`\lambda_N\le 0.844`$ 保证从第 $`N`$ 次比较起下降量非增。$`\lambda_N\le 0.8885`$ 保证从第 $`N+1`$ 次比较起成立。$`\lambda_N\le0.932`$ 保证从第 $`N+2`$ 次比较起成立。不要求函数在有限边界处发散时，最优统一阈值在 $`[0.844,0.851311)`$ 内，且由第一次比较决定。若要求有限边界处函数值发散，最优阈值严格提高到 $`[0.87325,0.95656515)`$ 内。在闭函数类中，若 $`\lambda_N\le0.874`$，首次下降量反转要求首步下降量满足 $`0.4<q<0.43895`$。[延后保证](notes/research/delayed-tail.md) · [收紧后的中点界](notes/research/reverse-domain.md) · [正反试探分离](notes/research/reverse-jets.md) · [严格分离证明](notes/research/closed-rays.md) · [代价区间证书](notes/research/signed-stationarity.md) · [仿射切片的 0.956 保证](notes/research/slice-dual-certificate.md) · [延后一步的 0.958 与延后两步的 0.975 保证](notes/research/affine-residual-bridge.md) · [两项独立权重对数的锐阈值](notes/research/weighted-two-logs.md) · [弱项二次合并](notes/research/weak-profile-coalescence.md) · [曲率质量与第二射消元](notes/research/profile-fenchel-elimination.md) · [回程项对偶集中](notes/research/returning-profile-concentration.md) · [证明](notes/research/coupled-rays.md) · [开域反例](notes/research/triangle.md) · [两幂闭延拓与反例](notes/research/power-extension.md) · [F019 的独立证明与计数](notes/research/isolated.md)
- **全空间实现。** 对闭函数，限定到全空间实解析、强凸且梯度全局 Lipschitz 的目标，不改变精确线搜索的两个最优阈值或给定块长的残差下确界。两个阈值在[四维即稳定](notes/research/horizon.md)。闭类和一般可达类各自的最优阈值端点都有效。[证明](notes/research/realization.md)
- **残差减半。** 一般情形下 $`\lambda_N\le 0.825`$ 足以保证此后残差每步至少减半。闭类的最优阈值在 $`[0.83,0.94036874)`$ 内。[闭函数例子](notes/research/power-extension.md)在初始减量低于 0.94036874 时已违反减半。对任意仿射切片上的单变量函数之和、矩阵对数行列式障碍及双曲多项式的对数障碍（权重至少为 1），二维及以上的最优减半阈值 $`\tau`$ 满足 $`0.94823090<\tau<0.94823092`$。这也保证下降量非增，后者的最优阈值仍未定。[一般证明](notes/research/coupled-rays.md) · [可分情形](notes/research/separable.md) · [仿射切片与双曲障碍](notes/research/slices.md)
- **单纯形。** 对固定 $`B`$，函数 $`f_B=-By-\log(xy(1-x-y))`$ 有任意长块，当且仅当 $`B>\tfrac{15}{4}(\sqrt3-1)`$。临界点用二阶展开处理。该族的最优首项代价是 $`L\log(2+\sqrt3)`$。一般情形下，单次失败要求 $`r(x_n)>0.62`$。若 $`L\ge 2`$，则 $`r(x_n)>0.327(L+1)`$。一般情形的渐近下界为 $`0.520086L-O(1)`$。[逐步下降界](notes/research/progress.md) · [分类](notes/research/simplex-sharp.md) · [残差界](notes/research/exact-cost.md)
- **标准阻尼 Newton。** 已存在轨道的最优统一阈值是 $`1`$，最优残差首项为 $`L\log(3/2)`$。F004 的同一个一维函数已能产生任意长块。不加边界条件时，轨道可行性仍须单独保证。[证明](notes/research/damped-sharp.md)
- **Armijo 几何回溯。** 每次从 1 开始试步的规则有完整参数判据。部分临界参数允许一维光滑强凸函数出现无穷多个孤立失败。[证明](notes/research/armijo.md)

这些证明尚未经同行评审或形式化验证。原始审计文件保持不变。

## 梯度下降

本仓库记录对 Guy Barzilai、Ohad Shamir 与 Moslem Zamani, *Are Convex Optimization Curves Convex?*（[arXiv:2503.10138](https://arxiv.org/abs/2503.10138)，v3，2025-06-28）中两个公开问题的回答。笔记整理于 2026 年 12 月。

## 问题与结论

设 $`f`$ 凸且 $`L`$-光滑，常步长梯度下降为 $`x_{n+1}=x_n-\eta\nabla f(x_n)`$。优化曲线是点列 $`(n,f(x_n))`$ 的线性插值，它为凸当且仅当下降量 $`\delta_n=f(x_n)-f(x_{n+1})`$ 非增。论文已证明：$`\eta\in(0,7/(4L)]`$ 时曲线为凸；而对每个 $`L`$，存在一维反例使得每个 $`\eta\in(7/(4L),2/L)`$ 上曲线不凸。下文取 $`L=1`$，关注 $`\eta\in(7/4,2)`$。长度为 $`k`$ 的连续凹块是指 $`k`$ 次相继的严格上升，例如长度 2 即 $`\delta_n\lt \delta_{n+1}\lt \delta_{n+2}`$。

- **问题 1（凸性可否在多个迭代处失败？）** 可以，一维即可。F002 给出凸、1-光滑、非 $`C^2`$ 的显式例子，在 $`\eta=31/16`$ 上有无穷多个孤立的偶数指标违背。裕量足够时，磨光可得到带任意有限个孤立违背的 $`C^2`$ 或 $`C^\infty`$ 例子（F006、F011）。若再假定 $`C^2`$ 且有极小点，则严格违背只有有限次（F004）。
- **问题 2（可否出现连续凹块？）** 一维对所有 $`\eta\in(0,2)`$ 都不可以（F008–F010）；当 $`1\lt \eta\lt 2`$ 时更有 $`\delta_{n+2}\le\delta_n`$（F009）。可分和 $`F(x)=\sum_i f_i(x_i)`$ 同样不行（F012）。维数 $`d\ge2`$ 的耦合函数可以有任意长块，步长可随块长趋近 2。[独立证明](notes/research/gradient-blocks.md)给出固定步长时的上界及渐近式。下表列出原始有限例子。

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

- **历史尾部结论，`newton-tail` F010。** 若每一步的线搜索最小值都被取到，且 $`\lambda_N\le 1/4`$ ，则对所有 $`k\ge N`$ 有 $`\delta_{k+1}\le\delta_k`$ 。 $`1/4`$ 是显式保守阈值，不是最优常数。这只约束尾部。整条优化曲线不必为凸：可分对数 $`f(x,y)=x-\log x+y-\log y`$ 从 $`(2,1/10)`$ 出发满足 $`\delta_0\lt \delta_1`$ 且 $`\delta_1\gt \delta_2`$ ，其中 $`\delta_0\approx 0.661494`$ ， $`\delta_1\approx 0.907354`$ 。这是孤立上升，不是长度 2 的连续凹块。同一项目的 F007 证明，即使 $`\lambda\lt 1/4`$ ，线搜索最小值也不必被取到，所以“被取到”不能从假设里删去。F011 说明，射线走到端点时函数值趋于 $`+\infty`$ ，最小值就被取到。
- **历史孤立失败结论，`newton-isolated` F019。** 对上面这个固定的 $`f`$ ，线搜索步长被取到，因此一旦减量降到 $`1/4`$ ，尾部定理就排除之后的失败。F019 证明的是，当初值变动时孤立失败的个数没有上界。有效闭包是 F019，以及 F016、F015、F005、F001、F002。这些事实已被独立验证器接受。归档里没有通过的控制器全文复验：一次完成复验因后来撤销的 F008 记为 `fact_defect` ，另一次因引用已撤销的 F017 记为 `stale` 。F007、F008、F010、F011、F013、F014、F017、F018 已撤销，不是定理。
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


## 阻尼 Newton

标准阻尼 Newton 法不做线搜索，更新为 $`z_{k+1}=z_k+d_k/(1+\lambda_k)`$ 。下面的事实编号属于 `damped-newton-curve` ，与精确线搜索各项目、以及梯度下降里同号的事实，不是同一批。

- **下降量不必非增，一维即可。** $`f(x)=-\log x-\log(1-x)+4x`$ 在 $`(0,1)`$ 上，从 $`x_0=4/5`$ 出发，满足 $`\delta_0\lt \delta_1`$ （F016）。
- **固定维数上的任意长度。** 对每个固定的 $`d\ge 1`$ 和每个有限长度，都有连续严格上升的下降量块。一维函数 $`f_2(x)=-\log x-\log(1-x)+2x`$ 在右端点附近给出任意长度，欧氏二次坐标再把它升到 $`\mathbb R^d`$ （F004、F001、F010）。
- **开域上没有正的统一可行阈值。** 只假定开凸域、标准自协调、Hessian 正定、最小值被取到，而不假定函数在每个有限边界点趋于 $`+\infty`$ 时，没有任何 $`\lambda_*\gt 0`$ 能单凭 $`\lambda(z)\le\lambda_*`$ 保证阻尼后继点仍在域内。减量可以任意小，而下一步离开域（F018，以及 F015、F017）。这说的是轨道可以不存在，不是一条已经取好的轨道上下降量上升。
- **已存在轨道的尾部。** F020 的原阈值是 $`1/3`$。[独立证明](notes/research/damped-sharp.md)将它提高到最优值 $`1`$。
- **边界趋于无穷时从任意起点可行。** 若 $`f`$ 在每个有限边界点趋于 $`+\infty`$ ，单位 Dikin 椭球含于域内，每条阻尼轨道都可行，F021 的原 $`1/3`$ 阈值从任意起点适用（F021）。

已撤销、不得当作前提的是 F008、F013、F014、F019 。F008 与 F013 曾把 $`1/3`$ 写成不要求轨道已经存在的普遍阈值。它们与精确线搜索项目里同号的事实无关。

控制器全文复验 V044 的记录是 `accepted: true` ，`outcome: passed` ，`checked_facts: 7` 。这 7 个事实是 F001、F002、F004、F010、F018、F020、F021 。完成记录为 `formal_certificate: false` ，没有 Lean 形式化证书。索引见 [`notes/newton/damped-fact-index.tsv`](notes/newton/damped-fact-index.tsv) ，问题陈述见 [`notes/newton/damped-problem.md`](notes/newton/damped-problem.md) ，证明见 [`proofs/newton/damped/`](proofs/newton/damped/) ，撤销件见 [`proofs/newton/damped/revoked/`](proofs/newton/damped/revoked/) 。

草稿 [`paper/main.tex`](paper/main.tex) 与 [`paper/main.pdf`](paper/main.pdf) 的题目是 *Convexity of Optimization Curves for Newton's Method with Exact Line Search, and for Damped Newton* 。作者行仍是占位，草稿标记保持源文件中的写法。精确线搜索的校验脚本在 [`paper/verify/`](paper/verify/) ，阻尼部分在 [`paper/verify/damped/`](paper/verify/damped/) 。独立审计见 [`notes/newton/damped-audit.md`](notes/newton/damped-audit.md) ，完成记录见 [`notes/newton/damped-completion/`](notes/newton/damped-completion/) 。


---

# Convexity of Optimization Curves

## Independent research update

[Paper](paper/main.pdf) · [LaTeX](paper/main.tex) · [Proofs and reproduction](notes/research/README.md) · [Audit addendum](notes/research/audit.md)

A block of length $`L`$ contains $`L`$ successive strict increases among $`L+1`$ decreases. The following results are independent research proofs. The historical F-numbers, costs, old thresholds and verification records below retain their original scope.

- **Gradient descent.** For convex 1-smooth functions at any fixed step $`0<h<2`$, the maximal block length satisfies $`M_d(h)<1+1/(2(2-h))`$ in every dimension. In each fixed $`d\ge2`$, $`\lim_{h\uparrow2}(2-h)M_d(h)=1/2`$, even for smooth strongly convex examples. Narrow triangles alone suffice for unbounded length as the step varies. [Proof](notes/research/gradient-blocks.md) · [Rational examples of lengths 60 and 99](checks/check_gradient_blocks.py)
- **Consecutive decreases in exact search.** As $`\lambda\downarrow0`$ the supremum of $`\delta_1/\delta_0`$ is $`\lambda^2+(5/24+\log(4/3)/4)\lambda^4+o(\lambda^4)`$ in the attained class and $`\lambda^2-\Theta(\lambda^3)`$ for closed functions. [Sharp joint tradeoff](notes/research/joint.md) · [Parabolic comparison and matching construction](notes/research/ratio.md)
- **Small-decrement exact search.** As $`\lambda\downarrow0`$ the supremum of the next decrement is $`\lambda^2-\Theta(\lambda^3)`$ on closed functions, $`\lambda^2+\tfrac12\lambda^4+o(\lambda^4)`$ with attained minimum and searches on open restrictions, and $`\lambda^2+\tfrac14\lambda^4\log(1/\lambda)+O(\lambda^4)`$ when only the first segment is required locally. [Hexagon bound](notes/research/hexagon.md) · [Matching construction](notes/research/critical-jet.md) · [Closed and local](notes/research/decrement-order.md) · [Attained](notes/research/attained-order.md)
- **Planar third derivatives.** Every admissible one-point jet has a whole-plane realization with third derivative Hölder continuous of any prescribed exponent strictly between zero and one. Local Lipschitz continuity of the third derivative excludes exactly the saturated harmonic cubics. [Classification](notes/research/point-jets.md) · [Three-dimensional obstruction](notes/research/tetrahedron.md) · [Finite assignments](notes/research/assign-jets.md)
- **One-step decrements.** For each initial decrement in $`(0,1)`$ in dimension at least two, the closed supremum of the next decrement is strictly smaller than the local one for both exact search and full Newton steps. The local class only requires a neighborhood of the first segment, with no global minimum or further searches assumed. [Local control and strict gap](notes/research/local-control.md) · [Saturation obstruction](notes/research/saturated-arc.md)
- **Exact Newton search.** Assume the minimum and all ray minima are attained. If $`\lambda_N\le 0.844`$, decreases are nonincreasing from $`N`$. For $`\lambda_N\le 0.8885`$ this holds from $`N+1`$, and for $`\lambda_N\le0.932`$ it holds from $`N+2`$. Without requiring boundary blow-up, the optimal universal threshold belongs to $`[0.844,0.851311)`$ and depends only on the first comparison. Closedness strictly increases the threshold to within $`[0.87325,0.95656515)`$. For the closed class at $`\lambda_N\le0.874`$, a first comparison failure requires a first decrease $`0.4<q<0.43895`$. [Delayed guarantee](notes/research/delayed-tail.md) · [Refined midpoint bound](notes/research/reverse-domain.md) · [Reverse obstruction](notes/research/reverse-jets.md) · [Separation proof](notes/research/closed-rays.md) · [Cost-band certificate](notes/research/signed-stationarity.md) · [0.956 guarantee for affine slices](notes/research/slice-dual-certificate.md) · [Delayed guarantees at 0.958 and 0.975](notes/research/affine-residual-bridge.md) · [Sharp threshold for two independently weighted logs](notes/research/weighted-two-logs.md) · [Physical weak-term coalescence](notes/research/weak-profile-coalescence.md) · [First-mass and second-ray elimination](notes/research/profile-fenchel-elimination.md) · [Returning-group dual concentration](notes/research/returning-profile-concentration.md) · [Proof](notes/research/coupled-rays.md) · [Open example](notes/research/triangle.md) · [Two-power closed extension](notes/research/power-extension.md) · [Independent proof and count for F019](notes/research/isolated.md)
- **Whole-space realization.** Both sharp closed-class thresholds and all infimal block costs are unchanged on restriction to real analytic, strongly convex objectives with globally Lipschitz gradient on the whole space. [Four dimensions suffice](notes/research/horizon.md). The optimal endpoints are valid in both the closed and attained classes. [Proof](notes/research/realization.md)
- **Residual halving.** In general $`\lambda_N\le 0.825`$ suffices for halving at every subsequent step. The closed threshold belongs to $`[0.83,0.94036874)`$. A [closed example](notes/research/power-extension.md) violates halving below 0.94036874. For affine slices of scalar sums and logarithmic barriers of positive definite pencils or hyperbolic polynomials with weights at least one, the sharp halving threshold in dimensions two and up satisfies $`0.94823090<\tau<0.94823092`$. It also guarantees a convex tail. Sharpness for tail convexity remains open. [General proof](notes/research/coupled-rays.md) · [Separable proof](notes/research/separable.md) · [Affine slices and barriers](notes/research/slices.md)
- **Simplex.** For each fixed $`B`$, $`f_B=-By-\log(xy(1-x-y))`$ admits arbitrary lengths exactly when $`B>\tfrac{15}{4}(\sqrt3-1)`$. A second-order calculation settles equality. The sharp leading cost in this family is $`L\log(2+\sqrt3)`$. In the full class $`r(x_n)>0.62`$ for a single failure, and $`r(x_n)>0.327(L+1)`$ for $`L\ge 2`$. The [asymptotic lower bound](notes/research/progress.md) is $`0.520086L-O(1)`$. [Classification](notes/research/simplex-sharp.md) · [Cost](notes/research/exact-cost.md)
- **Standard damping.** The sharp existing-trajectory threshold is $`1`$. The sharp leading cost is $`L\log(3/2)`$. The same scalar barrier from F004 gives all lengths. Feasibility still needs separate care without closedness. [Proof](notes/research/damped-sharp.md)
- **Geometric Armijo backtracking.** A parameter criterion covers the rule restarted at 1. Certain ties allow infinitely many isolated failures on a smooth strongly convex scalar function. [Proof](notes/research/armijo.md)

These research proofs await peer review and have no formal certificate. The original audit files are unchanged.

## Gradient descent

Notes on two open questions in Guy Barzilai, Ohad Shamir, and Moslem Zamani, *Are Convex Optimization Curves Convex?* ([arXiv:2503.10138](https://arxiv.org/abs/2503.10138), v3, 28 June 2025). Compiled in December 2026.

## Questions and answers

Let $`f`$ be convex and $`L`$-smooth, and let constant-step gradient descent be $`x_{n+1}=x_n-\eta\nabla f(x_n)`$. The optimization curve is the linear interpolation of the points $`(n,f(x_n))`$. It is convex if and only if the decreases $`\delta_n=f(x_n)-f(x_{n+1})`$ are nonincreasing. The paper proves convexity for $`\eta\in(0,7/(4L)]`$, and that for every $`L`$ there is a one-dimensional counterexample for every $`\eta\in(7/(4L),2/L)`$. Below we take $`L=1`$ and focus on $`\eta\in(7/4,2)`$. A consecutive concave block of length $`k`$ means $`k`$ successive strict increases; length 2 is $`\delta_n\lt \delta_{n+1}\lt \delta_{n+2}`$.

- **Question 1 (can convexity fail at more than one iterate?).** Yes, already in one dimension. F002 gives an explicit convex 1-smooth function that is not $`C^2`$, with infinitely many isolated even-index violations at $`\eta=31/16`$. If unsmoothed margins are large enough, mollification yields $`C^2`$ or $`C^\infty`$ examples with any prescribed finite number of isolated violations (F006, F011). If the function is also $`C^2`$ and has a minimizer, only finitely many strict violations occur (F004).
- **Question 2 (can a consecutive concave block occur?).** No in one dimension, for every $`\eta\in(0,2)`$ (F008–F010); moreover $`\delta_{n+2}\le\delta_n`$ whenever $`1\lt \eta\lt 2`$ (F009). Separable sums $`F(x)=\sum_i f_i(x_i)`$ likewise cannot (F012). For coupled functions in $`d\ge2`$ every length occurs as the step varies. The [independent proof](notes/research/gradient-blocks.md) gives the fixed-step bound and sharp asymptotic. The older finite examples follow.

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

- **Historical tail result, `newton-tail` F010.** If every exact-line-search minimum is attained and $`\lambda_N\le 1/4`$ , then $`\delta_{k+1}\le\delta_k`$ for every $`k\ge N`$ . The threshold $`1/4`$ is an explicit conservative constant, not an optimal one. It controls only the tail. The whole optimization curve need not be convex: for $`f(x,y)=x-\log x+y-\log y`$ started at $`(2,1/10)`$ , one has $`\delta_0\lt \delta_1`$ and $`\delta_1\gt \delta_2`$ , with $`\delta_0\approx 0.661494`$ and $`\delta_1\approx 0.907354`$ . That increase is isolated, not a block of length 2. F007 in the same project shows that the line-search minimum need not be attained even when $`\lambda\lt 1/4`$ , so attainment stays an explicit hypothesis. F011 shows that a ray whose values tend to $`+\infty`$ at the endpoint does attain its minimum.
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

## Damped Newton

Standard damped Newton uses no line search:
$`z_{k+1}=z_k+d_k/(1+\lambda_k)`$ .
Fact numbers below belong to `damped-newton-curve`. They are not the exact-line-search facts, and they are not the gradient-descent facts with the same labels.

- **Decreases need not be nonincreasing, already in dimension 1.** For $`f(x)=-\log x-\log(1-x)+4x`$ on $`(0,1)`$ and $`x_0=4/5`$ , one has $`\delta_0\lt \delta_1`$ (F016).
- **Every finite length in every fixed dimension $`d\ge 1`$ .** The scalar barrier $`f_2(x)=-\log x-\log(1-x)+2x`$ produces arbitrarily long strictly increasing decrease blocks near the right endpoint, and a Euclidean quadratic lift carries them to $`\mathbb R^d`$ (F004, F001, F010).
- **No positive universal feasibility threshold on a literal open domain.** With only an open convex domain, standard self-concordance, a positive definite Hessian, and an attained minimum, no $`\lambda_*\gt 0`$ makes $`\lambda(z)\le\lambda_*`$ alone keep the damped successor inside the domain. The decrement can be arbitrarily small while the next point leaves the domain (F018, and also F015 and F017). This is an obstruction to existence of the trajectory. It is not an example in which later decreases are defined and increase.
- **Tail convexity for an existing trajectory.** F020 gives $`1/3`$. The [independent proof](notes/research/damped-sharp.md) raises this to the sharp threshold $`1`$.
- **Boundary blow-up restores feasibility from every start.** If $`f`$ tends to $`+\infty`$ at every finite boundary point, the open unit Dikin ellipsoid lies in the domain, every damped trajectory is feasible, and the historical threshold $`1/3`$ applies from every start (F021).

Revoked F008, F013, F014, and F019 are not premises. F008 and F013 stated $`1/3`$ as a universal threshold that did not require the trajectory to exist already. Those four records are unrelated to exact-line-search facts that share the same labels.

Controller full-proof revalidation V044 is recorded as `accepted: true`, `outcome: passed`, and `checked_facts: 7`. The seven facts are F001, F002, F004, F010, F018, F020, and F021. The completion has `formal_certificate: false`. There is no Lean formal certificate. Index: [`notes/newton/damped-fact-index.tsv`](notes/newton/damped-fact-index.tsv). Problem statement: [`notes/newton/damped-problem.md`](notes/newton/damped-problem.md). Proofs: [`proofs/newton/damped/`](proofs/newton/damped/). Revoked records: [`proofs/newton/damped/revoked/`](proofs/newton/damped/revoked/).

The draft in [`paper/main.tex`](paper/main.tex) and [`paper/main.pdf`](paper/main.pdf) is titled *Convexity of Optimization Curves for Newton's Method with Exact Line Search, and for Damped Newton*. The author line is still a placeholder, and the draft marker is the one in the source file. Exact-line-search checks are in [`paper/verify/`](paper/verify/); damped checks are in [`paper/verify/damped/`](paper/verify/damped/). The independent audit is [`notes/newton/damped-audit.md`](notes/newton/damped-audit.md). The completion record is [`notes/newton/damped-completion/`](notes/newton/damped-completion/).

