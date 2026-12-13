# 作用域推理与可核查积分

[English](SYMBOLIC_REASONING.md) · [架构](../ARCHITECTURE.zh-CN.md)

## 积分混合微分域塔

```python
import rssn

s = rssn.Session()
request = s.parse("integral(x*exp(atan(x))/(1+x^2)^(3/2), x)")
print(s.compute(request).text)
```

在实轴上，结果等价于 $(x-1)e^{\arctan x}/(2\sqrt{1+x^2})$。普通符号入口使用快速分流，也可能按兼容性启发式舍弃候选。需要可核查判定时，在 Rust 中把被积式和变量分别传给 `Session::analyze_integral` 或 `Session::analyze_elementary_integral`，后者将求解范围限定为初等函数。

| 判定 | 含义 |
|---|---|
| `Solved` | 已在结果声明的片段内核查原函数的导数。 |
| `Partial` | 已核查原函数部分，并保留精确余项。 |
| `ProvenObstruction` | 证书排除了所声明范围内的初等原函数。用原被积式、变量和配置调用 `Session::check_integration_obstruction` 重放。 |
| `Unknown` | 算法或配置的计算预算内未能判定。 |

已准入的原始层、指数层、切向层和代数层共用算术、求导、分支检查与精确换基。实现支持可核查的有限代数常数嵌入及若干类 Trager 留数和主除子判定。注册的特殊函数规则可为支持的余项构造并核查原函数。一般相对奇异曲线、具有多个未经约束特殊点的相对模型、缺乏完整界的微分方程仍可返回未定。[数学模型与证书边界](RECURSIVE_INTEGRATION.zh.md)

## 分圆因子的积分

对于 `integral(1/(1+x^10),x)`，有理部分分式分解后，积分器逐项比较系数来识别分圆因子 $F$。重因子先经 Hermite 降幂。单极点处的留数由 $N(F')^{-1} \bmod F$ 在原根上的值给出，共轭根配对得到实对数和反正切。对于 $1/(1+x^n)$，每个根 $z$ 上的留数简化为 $-z/n$。阶数筛选和因式分解均受资源预算约束。这里的识别仅适用于分圆因子。[积分与极点回归](../tests/calculus_algebra_release.rs)

## 稀疏矩阵运算

`sparse(m,n,list(list(i,j,v),...))` 的行列编号从 1 开始。重复位置相加后，`nnz(S)` 和 `sp_nnz(S)` 都只统计非零项。加法、数乘、转置及乘积保留稀疏表示。乘积对共享维和输出列的有效坐标进行压缩，再还原逻辑索引。构造浮点预条件器时，使用 `num_csr_model_from_triplets` 传入从 0 开始的索引，其五字段记录可直接交给 `num_sparse_{lu,ilu,ic,auto}_model_build`。

## 检查 Gröbner 基计算过程

Rust 函数 [`f4_basis_with_stats_in`](../src/rules/poly/f4.rs) 和 [`f5_basis_with_stats_in`](../src/rules/poly/f5.rs) 接收系数域、生成元、单项式序和各自的资源上限，返回 `(Option<Vec<GPoly>>, stats)`。计算中止时保留计数，基为 `None`。零理想对应的空基是成功结果。

F4 统计出队的临界对、链判据剔除的对、完成消元的矩阵、行减法及新增多项式的数量。行列峰值涵盖所有提交消元的矩阵，即使消元因预算耗尽而中止。F5 统计签名约化与判据剔除次数，并用两个标志区分签名循环耗尽资源（`matrix_fallback`）与 FGLM 无法转换单项式序（`matrix_order_fallback`）。两种情况都可能转用 F4，所需矩阵运算不计入 F5 的计数。

这些诊断仅描述单个系数域上的运行。有理数输入会跳过多素数重构，F4 直接使用指定的单项式序。算子的实际计算路径见 `f4_via_in` 和 `f5_basis_in`。

## 特殊函数乘积积分

`integral` 和 `Session::analyze_integral` 都可以在求导封闭的有限函数族中寻找有理函数系数的原函数。后一入口对已核查的解报告 `SpecialFunctionIdentity`。例如，令 $A=\operatorname{Ai}$，由 $A''(x)=xA(x)$ 可直接验证 $x A(x)^2-A'(x)^2$ 的导数为 $A(x)^2$。

| RSSN 表达式 | 求解结构 |
|---|---|
| `integral(airyai(x)^2,x)` | Ai 及其导数组成的三个单项式 |
| `integral(x*besselj(2,x)^2,x)` | 同族相邻阶 Bessel 函数 |
| `integral(airyaiprime(x)*si(x)+airyai(x)*sin(x)/x,x)` | Airy 函数对与终止于正弦、余弦的微分链的乘积 |
| `integral(polylog(2,x/2)/x,x)` | 向上扩充一阶得到 $\operatorname{Li}_3(x/2)$ |

被积式可包含以 $x$ 的有理函数为权重和自变量的乘积。已支持的生成元包括 Ai、Bi 及其一阶导数，有理阶 Bessel J、Y、I、K，`ei`、`si`、`ci`、`shi`、`chi`、`erf`、`erfc`、`erfi`，有理形状参数的上不完全伽马函数 `gamma_inc`，以及正整数阶 `polylog`。这些生成元可以与指数、三角、双曲、对数及有理次幂因子组合。阶数相差整数的同族 Bessel 函数共用递推式。单个函数对的 $d$ 次齐次乘积只需至多 $d+1$ 个单项式。

对满足 $B'=M B$ 的基列向量，若 $c'+M^T c=b$，则 $b^T B$ 有原函数 $c^T B$。求解器按莱布尼茨公式中非零系数构建有向边，将弱连通分量拆成相互独立的有理微分系统。当每个强连通分量至多有 12 个坐标，且联合有限维系统满足现有的 262,144 个矩阵单元预算时，可以处理总维数超过 12 的分量。求解器沿缩点后的有向无环图传播极点阶和增长阶界，将所有积分常数保留到最后联立求解。对耦合块 $y'=A y+f$，恒等式 $D^k y_i=v_k y+w_k$ 满足递推
$$
v_{k+1}=v_k'+v_k A,\qquad w_{k+1}=w_k'+v_k f,\qquad (v_0,w_0)=(e_i^T,0).
$$
利用 $v_k$ 的线性相关性得到标量微分方程，对 $w_k$ 的同一线性组合求界可计入来自前驱块的极点。输出前，在 $\mathbb Q(x)$ 中重新对各候选求导核查。独立分量、超指数模式和共轭 Fourier 模式按执行策略并行求解，按确定顺序合并。工作线程不修改表达式图。

求解器只对内置算子及其内置伴随函数使用微分方程，不会凭名称认定用户注册的同名函数满足相同方程。这些恒等式在共同正则分支上局部成立。直接作端点差前，求解器会检查被积式与原函数，并在有理端点区间上使用精确 Sturm 计数排除极点、检查实分支条件。遇到不支持的参数、预算耗尽或当前基内无解时，仍可继续尝试其他方法。当前基内无解不足以证明不存在初等原函数。[乘积测试](../src/rules/calculus/risch/holonomic/tests.rs) · [分块极点界](../src/rules/calculus/risch/linear_rde/triangular.rs)

## 声明前提与检查证据

将实数、标量域或解析前提放入 `deduction::Context`，通过 `Config::with_deduction` 传给 `Session`。已有的 `Config::assume` 声明也进入同一上下文。`Session::compute_with_support` 可返回所选等式的证明支持，记录实际使用的前提和实数域要求，供宿主在表达式离开作用域时保留。

独立的 `deduction::higher_order` API 将 `prove` 与 `check` 分开。`Goal` 在给定 `Theory` 和明确 `Limits` 的条件下检查。命题支持带类型的函数抽象、应用、全称与存在量词、精确实数原子和逻辑联结词。等价图产生候选等式和实例，再由检查器重放，包括绑定环境中的防捕获检查。用 `Installer::scoped_theorem` 安装作用域重写。缺少证明或预算耗尽时保留未定目标。[证明用例](../tests/higher_order.rs) · [作用域重写用例](../tests/scoped_theorems.rs)

## 类型化等式的证明路径与多项式恒等式

`graph::prove_typed_graph_candidate` 按具体节点和符号身份翻译表达式。幂运算要求指数是正整数字面量，不能用重写后与整数等价的节点替代。等式与大小关系前提须先在给定精确实数上下文中通过核查。过程不修改原图。

类型化搜索在路径压缩并查集之外单独保存证明森林。对 $N$ 个驻留节点，按类大小合并使每个子节点引用最多迁移 $\lfloor\log_2 N\rfloor$ 次。只重新计算被合并方父节点的签名。每条边记录原始等式或同余理由，同余所需的子路径先于该边形成。含 $k$ 条边的路径增加 $\lceil\log_2 k\rceil$ 层传递性证明。重建时用新鲜刚性变量打开绑定。回放只在假设、变量作用域和剩余深度都相同的条件下复用结论。

设实数等式两端之差为 $p$。`Certificate::Polynomial` 携带的 `PolynomialIdentity` 满足

$$p^k \prod_j g_j^{e_j} + \sum_l w_l h_l^2 = \sum_i q_i f_i.$$

检查器重放 $f_i=0$ 和严格比较 $g_j<0$ 的证据，要求各指数和权重为正，再用有理数精确展开恒等式。存在平方和项时所有指数都必须为偶数。若所有指数均为偶数，也可用非负常数乘以 $f_i\le 0$ 的前提。例如由 $xy=xz$ 及 $0<x$，通过 $(-x)(y-z)=-(xy-xz)$ 得到 $y=z$。将前提改为 $0\le x$ 后，该证书无法通过回放。

搜索只生成通过共同单项式与目标相连的 Macaulay 行，约化成功后沿消元记录反向求余因子。判断根理想成员时还会加入 $1-u_0p$、$1-u_jg_j$，寻找常数 1 的表示，清除分母后再交给检查器。对非正的平方和，有理 Gram 分解能给出新的分量等式，每个分量为零均须单独验证。规范化的实值函数应用作为不定元。搜索预算耗尽时目标保持未定。[回放与作用域用例](../tests/typed_algebra.rs)

## 有理移位商的创造性望远镜求和

无额外参数的 `zeilberger` 图算子搜索 $J=1,\ldots,6$ 阶递推，按次数从高到低对多项式差分算子的像约化全部移位。共振时将例外的像单独保留为一列，余项系统最多有 $J+2$ 列。证书分子关于 $k$ 的次数上限为 256，重建最多使用 64 个特化点。含额外参数的路径仍限二阶。

`zeilberger_certify_ratios` 接受精确的二元移位商。验证覆盖零阶移位、迭代移位、基本移位交换律和清分母后的望远镜恒等式。关于 $n$ 的次数上界为 $d$ 时，在 $d+1$ 个不同整数处核查关于 $k$ 的多项式相等，即可证明恒等式。证书覆盖被求和项的递推关系。有限支撑边界转换及 `definite_sum` 给出的闭式仍采用数值交叉检查。

## 检查换序与收敛

用 `Session::explain_measure_integral` 和 `Session::explain_disintegrated_integral` 查询证书，对应的 `check_*` 方法按原请求和当前前提重放。`Session::explain_convergence` 区分通常收敛、条件收敛、绝对收敛及已有证书支持的发散结论。

Tonelli 检查相关的 σ-有限性、可测性及非负性。带符号的 Fubini 换序要求绝对可积。支持的模型包括依赖边界、加权和限制积、计数与原子因子、部分非线性联合奇点，以及有显式后验核的有限标签联合测度。其他命名测度需要可核查模型或显式前提。缺少支持的坐标图或比较证书时，收敛分析可以保留未定。[有限联合测度](../tests/joint_measure_source.rs) · [测度用例](../tests/general_measure.rs)

### 符号构造器的签名

清单将这些请求的返回类型声明为 `Dyn<term>`。假设可能尚未判定，条件表达式可能保留两个未求值的分支，积分也可能保留符号形式。`ite` 按数值真值选择分支，`exact_ite` 要求能判定精确命题，`guarded` 在无法证明替换有效时保留原计算。

- 分析假设中的函数名和测度名，以及 `measure_named` 的参数均为 `Symbol`。标量域谓词也接受数值字面量。`assumption_geometric(f, first, lower, upper, coefficient, ratio)` 中的 `first` 是整数。
- `evaluate_at`、区间积分、`measure_integral`、联合积分和 `measure_fiber` 的第二个参数是绑定符号。`measure_integral(body, x, measure, lower, upper)` 中的 `x` 同时作用于被积表达式和测度，积分限可以引用外层坐标。
- `measure_atomic` 接受一系列 `measure_atom(point, mass)` 项。`finite_joint_measure(lower, upper, fibers...)` 要求提供 1 到 64 个形如 `measure_fiber(label, x, measure)` 的分量。检查器会核实端点、标签、原子位置和质量均为精确有理数，并拒绝负质量。仅匹配 `Real` 参数无法保证数值精确。

## 默认计算图融合、非线性 PolySign 与统一诊断

- **自动 SOS 推导与共图传播**：在常规 `Session::compute` 中，`Graph::derive_facts` 通过 对角与稀疏 Gram SOS 自动推导多项式符号，`propagate_props` 将 `deduction::Context` 判定同步至 `Prop` 共图，`Conditional` 通过 `deduction::try_case_merge` 自动合并分支。
- **默认微积分换序内核**：当 `deduction::Context` 中存在相应前提时，`DifferentiateIntegral`（含广义积分 `ImproperLeibnizCertificate`）、`SchwarzSymmetry`（混合偏导对称）与 `LimitIntegralInterchange`（MCT/DCT）会在 `Tier::Reduce` 自动触发，并将 `Judgment` 写入可信证明内核。
- **非线性多项式符号判定（`PolySign`）**：通过 `deduction::prove_sparse_poly_sign` 使用 SOS/CAD 证明或反驳多项式不等式，若存在可报告的有理样本则给出精确反例。
- **统一验证与诊断**：使用 `Session::verify_judgment` 核查任意 `Judgment`，使用 `Session::diagnose_integral` 获取结构化 `ProofDiagnostic`（已尝试策略、最小缺失前提、反例或预算状态）。[极限证明测试](../tests/extreme_proving.rs) · [极限积分测试](../tests/extreme_integration.rs)

### 换序前提与回放边界

用 `Context::assuming_predicate` 声明下列 `Predicate::Custom`，名称和参数顺序均参与检查。这里 $f(t,x)$ 的第一坐标为参数，$m$ 是测度名。自动极限换序只处理 $t\to+\infty$、固定有限上下限和 `lebesgue`。

| 前提 | 调用方保证的性质 |
|---|---|
| `C2Binary(f)` | 混合偏导换序要求全局二阶连续可微。单独的 `C1Binary` 不充分。 |
| `MonotoneIntegrableLimitFirst(f,m)` | 第一参数单调不减，逐点极限有限且在每个紧区间可积。另查可测、非负。 |
| `DominatedLimitFirst(f,g,m)` | 存在逐点极限，且具名的共同可积上界 $g$ 在每个固定紧区间上控制 $\lvert f(t,x)\rvert$。另查 $f$ 可测。自动发现要求直接声明这一关系。 |
| `UniformLeibnizFirst(f)` | 在固定半轴和整轴上积分绝对收敛，参数导数的积分局部一致收敛。另查 `C1Binary(f)`。 |
| `LinearOperator(op,c)` | 独立的线性证书要求调用方保证该算子允许提出标量 $c$。 |

构造器的布尔参数只表示宿主声明。跨作用域重放要求目标上下文仍能提供上述前提。含积分的证明使用原会话的 `Session::verify_judgment`。微分恒等式需重建相同的方法和原函数，故不同写法的等价原函数也可能被拒绝。独立的 `Judgment::verify` 只接受与图无关的证书。闭合高阶命题使用空理论，带声明和假设的证明请使用 `higher_order::check`。

## 作用域匹配与具体命题

`ScopedPattern::match_term` 只读取给定具体项。检查换序命题时，绑定变量、被积函数和端点必须来自同一项。`ScopedPattern::search` 在嵌套等价类和可交换参数之间回溯，生成候选。搜索命中本身不能证明绑定算子内的等式。树中后续约束失败时，匹配器回滚捕获记录，并在同一预算内尝试其他代表。

`Graph::substitute_many` 同时插入各键的原始替换值。绑定算子只在声明的作用域中屏蔽自由依赖其变量的键。例如同时进行 x ↦ a 与 y ↦ x 时，λx.(x,y) 的结果为 λu.(u,x)，其中 u 是新名字。复合键命中后不再替换其子项。

隐式曲线的消去子、分支证据与局部原函数核查见[局部展开](LOCAL_EXPANSIONS.zh.md)。

## 精确求解和采样

`cad(list(x^2-y), list(x,y))` 返回九个样本。投影保留决定符号变化的系数。提升时若多项式降次或恒为零，采样与量词消去路径都会用 Collins 投影重建分解。

`diophantine(x+y+z-1, list(x,y,z))` 用两个独立整数参数表示完整解集。算法先清除分母，再用 Bézout 幺模变换求整数格基。`diophantine(x^2+y^2-25, list(x,y))` 返回十二个有序数对。平方和算法分解高斯整数并枚举共轭因子的分配，支持归一化后能以无符号 64 位整数表示的范数。

`graph_isomorphic` 在 1024 个顶点以内联合细化颜色并精确检查候选映射。`graph_isomorphic_heuristic` 仅检查必要条件，返回真仍需验证映射。

## 展开与分配上限

`taylor`、`laurent` 和 `fourier_series` 的阶数须为 0 至 512 的精确整数。这个范围限制所请求的系数或谐波数量，输入可以含更高次幂。例如，`taylor(x^1000+x,x,0,1)` 返回 `x`，`coeff(3*y*x^1000+x,x,1000)` 返回 `3*y`。提取单个系数时程序直接扫描稀疏项，无需分配长度随最高次数增长的稠密数组。

`ode_series` 请求的次数须介于微分方程的阶数和 60 之间，含两个端点。符号矩阵构造器 `identity` 和 `zeros` 最多接受 65,536 个元素。即使某个轴为空，另一个轴也不能超过 65,536。超过这些上限的请求会产生定义域诊断。

## 解读符号结果

`degree(0,x)` 和 `degree(x-x,x)` 的次数未定义。两者保持未求值，`degree(5,x)` 则得到 0。含有 `oo-oo`、`oo/oo`、`0*oo`、`1^oo` 或 `oo^0` 的符号结果也保持未求值。在这些未定义的情形下，检查 `Answer::operator_diagnostics` 或绑定的 `rssn.diag.domain` 诊断码。数值请求不能把这些幂当作 1。

`graph_min_cost_flow(g,s,t)` 返回流量和总费用组成的二元组。无向边上的反向增广先撤销原有流量，并退回对应费用。例如，在容量为 5、单位费用为 −1 的单条边上，从一端向另一端发送最大流的结果为 `list(5,-5)`。[公开接口回归](../tests/symbolic_diagnostics.rs)

`find_extrema` 返回具体代表点。对于 `x^2*exp(y)`，采样点 `(0, 1)` 与 `(0, -1)` 都取得最小值 0。要得到整条直线，可用 `solve(list(2*x*exp(y), x^2*exp(y)), list(x,y))`，结果保留自由变量 `y`。对于 `sin(2*x)`，`solve_general(2*cos(2*x), x)` 给出 `pi/4 + n*pi/2`，其中 `n` 是整数。偶数对应极大值，奇数对应极小值。

`crt(list(2,3), list(3,5))` 返回标量 8。要同时获得余数和周期，可用允许模数具有公因子的 `crt_general`。模数为 4 和 6 时，余数 1 和 3 对应 `list(9, 12)`。余数 1 和 2 的奇偶性矛盾，请求保留未求值状态。

浮点参数可以得到复数主值，例如 `sqrt(-4.0)` 得到 `2*I`。当实标量无法表示结果时，可用 `Term::eval_complex` 读取结果项。对数的第一个参数是底，因此 `log(2, -1.0)` 返回虚数 `pi*I/ln(2)` 的浮点近似值。

`solve(x^3-1,x)` 在实数域返回 `list(1)`。有理系数多项式存在非实根时，即使已经列出全部实根，结果仍会附带 `rssn.diag.domain`。Rust 中可检查 `Answer::operator_diagnostics`，Python 中可检查 `answer.diagnostic_codes`。用 `solve_complex(x^3-1,x)` 可以取得全部三个根。仅有实重根不会触发该诊断。

对常系数方程 $a y'' + b y' + c y = f(x)$，若 $(4ac-b^2)(v-u)^2/(4a^2\pi^2)$ 为正整数的平方，则 $u$ 和 $v$ 处的两个狄利克雷边界条件线性相关。例如，$y'' + \pi^2 y = 0$ 与 $y(1/7)=0$ 可推出 $y(8/7)=0$，即使指定的末端值只有 $10^{-9}$ 也不相容。精确共振检查会保留未求值的请求，并报告 `rssn.diag.singular`。共振时相容的边界条件仍会留下自由振幅。
