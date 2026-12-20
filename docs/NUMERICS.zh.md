# 数值算子及其契约

[English](NUMERICS.md) · [内核嵌入接口](KERNEL.zh.md) · [执行后端](BACKENDS.zh.md)

按数学适用范围、数据表示和误差契约选择算法。运行时清单列出当前构建所公开的算子。Rust 函数与动态算子可以用不同接口调用同一实现，因此本指南记录受检查 ABI 的约定：接受哪些输入、结果意味着什么、行为在哪里被验证。

## 选择调用接口

`rules::numeric` 下的字面项算子接受数值、列表与方法符号。未解析的输入或失败的前置条件会让调用保持符号形式，可用 `Session::apply_diag` 查看被报告的数值拒绝。表达式层族覆盖稳健统计、傅里叶与小波变换、`coherence`、`wavelet_packet`、`inverse_wavelet_packet`、稀疏迭代求解、精确整数卷积、张量分解、采样函数、多项式根与网格求解器。接口中出现的索引均为零基。原生数值清单以 `num_signal_*` 公开余弦与正弦变换、解析信号、Hilbert 变换、包络与 zoom FFT。

类型化数值 ABI 另外公开受检查的记录、张量与会话拥有的模型，支持可复用的 CHOL/LU 与多重网格状态、张量列代数、复数变换数据、受检查的同伦证书，以及带求解器专属控制项的 ODE/SDE 对象。可调用名称与签名可在 `KernelManifest` 或 Aevia 的 `aevia rssn` 输出中查询。接受 Rust 回调或借用宿主存储的原生方法同样可直接使用。

## 数值输入

受检查的 ABI 对无效形状和不受支持的定义域返回错误或算子规定的 IEEE 值。覆盖空张量、形状与数据长度不一致、非有限数值以及超出范围的控制参数。底层 Rust 访问器要求索引有效，宿主回调遵循自身 Rust panic 契约。

| 领域 | 输入和结果约定 |
|---|---|
| 稠密线性代数 | 受检查的接口区分非有限数据、形状不匹配和奇异分解。`Lu::solve_into` 复用大小精确匹配的输出存储，要求右端项有限。秩亏问题可选 `pinv`、`lstsq_svd`、`null_space` 或 `orth`，并按问题设定奇异值阈值。 |
| 矩阵函数 | 对称矩阵的 `sqrtm`、`logm` 与 `powm_psd` 使用谱分解，对角矩阵逐项计算。半正定矩阵即使奇异也可求平方根和正指数幂。对称矩阵的对数与负指数幂要求特征值均为正。一般实矩阵使用 Denman–Beavers 或逆缩放平方方法。 若 1-范数较大且非对角图无环，`expm` 用最长路径与对角极差逐路径控制级数截断误差。路径间相消仍可能放大相对误差。 |
| 统计 | 各样本统计与检验遵循各自的缺失值和空样本约定。`percentile` 接收 `[0,100]` 内的百分位。生存函数路径保留极小尾概率，避免从一减去已被舍入到一的 CDF。加权经验统计要求有限的非负权重和正的总权重，零权重样本不计质量。 |
| 实数与复数特殊函数 | 极点与分支切口采用对应函数规定的值，无效数值可能产生 NaN。复 `ln_gamma` 使用解析分支，`LambertW` 接收分支索引，复 Bessel J 与 I 接收实阶。菲涅耳与复误差函数族在浮点范围边缘保留缩放尾项。`bessel_i0e` 消去实数修正 Bessel I₀ 的主导指数因子，Kaiser 窗使用该形式保持归一化有限。 |
| 精确整数算法 | 64 位模运算使用更宽的精确中间整数。`is_prime` 对 `u64` 是确定性的，因式分解采用 Pollard–Brent。`checked_lcm` 报告溢出。离散对数先去除公因子，再在互素情形采用大步小步法，其表空间可能与约化模数的平方根成正比。符号规则集提供任意精度算法。 |
| 数值求积 | 可积端点奇点适合双曲正切–双曲正弦求积。自适应 Gauss–Kronrod 提供误差估计，`integrate_gk_breakpoints` 可在已知内部间断点或奇点分段。提供相位导数时，`levin_adaptive` 处理振荡积分。Simpson 与 Romberg 有工作量上限。 按几何间隔采样，估算节点舍入到端点时遗漏的幂次与幂对数尾项。该估计无法排除比最近采样点更靠近端点的行为变化。 |
| ODE、SDE 与求根 | 求解器有各自的求值或步数限制，并返回类型化错误。刚性常微分方程可用隐式方法。SDE 可用漂移隐式方法，并须选择匹配的噪声结构与 Itô 或 Stratonovich 约定。Brent 需要两端异号或某端点恰为根。容差与诊断见具体签名。 |

## 回调驱动求解器

`numerical_callback` 规则集通过与其他 RSSN 算子相同的清单与动态调用协议注册有宿主副作用的串行数值运算。末尾的函数实参是注册在该次 `CallCtx` 中的 `CallbackRef`，回调库在注册时快照其具体签名。按名称调用与按 `OpKey` 调用使用同一求值器。回调的注册方式见[内核嵌入接口](KERNEL.zh.md#宿主回调)。

| 算子 | 普通实参 | 回调 | 结果字段 |
|---|---|---|---|
| `num_integrate` | `a`、`b`、绝对容差、相对容差、子区间预算 | `Float[D] -> Float[E]` | `value: Float[D*E]`、`error: Float[D*E]`、`evaluations`、`converged` |
| `num_brent` | `a`、`b`、正的自变量容差、正的迭代预算 | `Float[D] -> Float[E]` | `root: Float[D]`、`evaluations` |
| `num_brent_with_bracket` | 同一夹逼区间实参 | 同一标量残差 | `root: Float[D]`、`evaluations`、`bracket: Tensor<[2], Float[D]>` |
| `num_least_squares` | 初始参数向量、残差容差、梯度容差、步长容差、初始阻尼、迭代预算、求值预算 | `Tensor<1, Float[D]> -> Tensor<1, Float[E]>` | `x: Tensor<1, Float[D]>`、`residual_norm: Float[E]`、`iterations`、`evaluations`、`jacobian_evaluations`、`accepted_steps`、`rejected_steps`、`converged`、`status` |
| `num_ode_dopri5` | 初始时间、终止时间、状态向量、状态绝对容差、相对容差、最大时间步长、尝试预算 | `(Float[D], Tensor<1, Float[E]>) -> Tensor<1, Float[E/D]>` | `times: Tensor<1, Float[D]>`、`states: Tensor<2, Float[E]>`、`evaluations`、`rejected` |
| `num_ode_rosenbrock23` | 同一初值问题实参 | 同一向量右端项 | 同一初值问题结果 |
| `num_ode_radau5` | 同一初值问题实参 | 同一向量右端项 | 同一初值问题结果 |
| `num_ode_bdf` | 同一初值问题实参 | 同一向量右端项 | 同一初值问题结果 |

表中的数值系数要求有限浮点数。线性物理量在进入求解器前转为相干数值，仿射点会被拒绝。定义域、状态与导数的量纲按实际回调签名检查，与宿主随后请求的结果类型无关。恰为零的绝对容差不贡献绝对误差且是多态的。相对与绝对容差非负且不能同时为零。ODE 最大步长在此 ABI 上必须为正且有限，起始步长在指定区间内自动选择。

`num_least_squares` 通过作用域内残差回调实现 Levenberg–Marquardt 型阻尼非线性最小二乘。参数向量与残差向量的量纲 `D`、`E` 相互独立；残差容差具有 `E`，梯度容差、步长容差与阻尼无量纲，参数向量非空。雅可比由回调的有限差分得到（解析雅可比只能通过 Rust 内核 `kernels::rootfind::least_squares` 使用）。`status` 为 `residual_converged`、`gradient_converged`、`iteration_limit`、`evaluation_limit` 或 `stagnated`，只有前两种状态的 `converged` 为真。

ODE 算子的状态向量必须非空，每次导数的宽度与状态一致。签名中给出具体回调尺寸时，在调用宿主前检查，返回的每个张量还要检查秩、形状与存储一致性、宽度与物理量纲。状态结果每个接受的时间点一行。四种方法均支持反向时间。需要事件、质量矩阵、微分代数方程或稠密输出时，可使用独立的原生算子与 Rust 求解器接口。

`num_ode_rk4_adaptive` 等自适应几何方法在 `rtol` 为正时接受 `atol = 0.0`，仅按相对误差控制。若拒绝一步后无法在 `h_min` 约束下继续细分，即使最小步长覆盖整个区间，求解器也会报告不收敛。这些方法、自适应 DAE 求解器和 `num_dde_constant_adaptive` 的宿主回调可省略输出向量长度。求解器会逐次核对返回长度与对应初始状态向量或代数变量向量的长度。

`num_analysis_integrate_adaptive_scaled` 的归一化参数向量可混用整数和浮点数。例如，当 `pi` 取数值时，`[0, pi, 1e-9]` 与 `[0.0, pi, 1e-9]` 表示相同的区间和容差。每个元素必须有限且无量纲，物理单位由参考尺度指定。

首个宿主错误或回调结果转换错误原样传递，包括 `OpError::HostDiagnostic` 的错误码。首次失败后该操作不再调用宿主。ODE 适配器还通过内部取消检查停止自适应重试，该检查不会展开经过宿主代码。`evaluations` 记录实际宿主调用次数。求根结果不会仅为填写报告而再求一次残差。Brent 的预算统计端点采样之后的迭代；ODE 预算统计所有尝试步，包括被拒绝的尝试。预算耗尽产生显式 `NotReduced`，数值积分保留自己的 `converged` 字段。

数值积分与 ODE 的估计均为启发式浮点误差估计。Brent 需要两端异号或端点恰为根，其容差使用定义域单位，不承诺残差大小。`num_brent_with_bracket` 按升序返回最终区间端点，精确零点会返回同一坐标两次。

`num_native_hessian_diagonal_scaled` 接收带量纲的坐标点、正的坐标与输出参考量、求值预算和标量回调。`num_native_hessian_diagonal_with_steps_scaled` 在回调之前接收每个坐标方向的正步长。回调输入量纲为 `D`、输出量纲为 `E` 时，对角项的量纲为 `E/D²`。拉普拉斯使用同一组采样对并对相关对角项求和。

### 共用契约

`numerical_callbacks::common::CallbackRun` 为所有适配器保存首个错误并提供可观测的调用计数。注册为每个算子提供相同的状态化与发散副作用、会话绑定线程以及解释器后端元数据。这些宿主句柄没有符号重写、标量 JIT、GPU 或 C 函数指针解释。

`tools/rssn-api-gen` 的结构化模式从公开 Rust 结构生成记录编解码器。穷尽的类型化解构模式使源字段变更成为编译错误，直到其策略被审查。数值积分的 `Integral` 记录与 SVD 记录都从同一份生成的字段策略推导清单字段类型与运行时量纲装饰。生成的编解码器可用性与可调用导出覆盖率分别报告：仅有记录布局并不构成其求解器的量纲契约。

## Rust 自适应谱求积

在闭区间上求积且函数值有限时，`kernels::quadrature::integrate_hp` 在选中的子区间上将 Clenshaw–Curtis 插值次数加倍或将区间二分。`integrate_hp_par` 跨子区间并行计算新增节点，再并行计算各子区间的变换。对纯函数回调，两种模式返回的报告一致。动态算子 `num_integrate` 保持原有 Gauss–Kronrod 契约。

```rust
use rssn::kernels::quadrature::{HpError, HpStop, integrate_hp};

let report = integrate_hp(f64::exp, -1.0, 1.0, 1e-12, 1e-12, 256)?;
assert_eq!(report.stop, HpStop::Converged);
assert!((report.integral.value - 2.0 * 1.0_f64.sinh()).abs() < 1e-12);
# Ok::<(), HpError>(())
```

在参考区间上令 $P_n = \sum_{j=0}^n c_j T_j$ 为 Lobatto 节点的插值多项式。偶数编号节点处有 $T_j = T_{n-j}$，因此

$$P_n - P_{n/2} = \sum_{j>n/2} c_j (T_j - T_{n-j}).$$

一次余弦变换即可给出积分差以及上述多项式在 $dt/(\pi\sqrt{1-t^2})$ 下的均方根。再次折叠系数可得前两层网格的均方根差。位于 $t=\pm1/3$ 的两个探针能识别部分在两层网格上同时发生的混叠。例如，$T_{32}$ 在 16 次插值的所有节点上都表现为常数。算法将当前均方根差与最大探针残差中的较大值和上一层均方根差比较。降到四分之一或更低时提示快速衰减，增至四倍或更高时提示混叠。这两种情况优先加倍插值次数，最高到 128 次。其余待细化区间执行二分。

初始网格调用函数 19 次。从 $n$ 次升到 $2n$ 次需新增 $n$ 次调用。二分时复用两端点、中点及两个探针，只需新增 32 次调用。左探针成为左子区间的右探针，右探针同理。预算按实际调用次数计算，非空区间包括两个端点。交换积分上下限会翻转积分值的符号。

已知跳跃点可使用 `integrate_hp_breakpoints` 或 `integrate_hp_breakpoints_par`。无论积分方向如何，断点都需严格递增且位于区间内部。回调 `f(x, side)` 在断点处分别提供有限的左右极限（`HpSide::FromLeft` 与 `HpSide::FromRight`），在外端点处提供来自区间内部的极限，在其余点提供 `HpSide::Interior` 的值。每个初始子区间调用 19 次，公共断点的两个极限分别计数。

优先队列按指标从大到小排序，指标相同时按固定叶序排序。每批冻结指标之和覆盖当前误差超额的最短前缀，受剩余预算和 32 个父区间的批宽上限约束。按冻结顺序将结果写入成对归约树。`refinement_batches` 记录自适应批次数，`peak_batch_panels` 记录一次选中的最多父区间数。

每个子区间在积分差绝对值、分别乘以区间宽度的均方根差和探针残差、舍入误差下限中取最大值。当各子区间指标之和不超过 `max(abs_tol, rel_tol * |value|)` 时判定收敛。此启发式指标可能遗漏采样点之间的局部特征。`HpStop` 区分预算耗尽、舍入限制与网格节点重合。初始网格无效、非有限数据及宿主取消返回 `HpError`。[实现与测试](../src/kernels/quadrature/hp.rs)

## Rust 维度自适应稀疏求积

在长方体上对仅有少数主导方向或混合项的光滑函数求积时，可用 `kernels::quadrature::cubature_smolyak` 或 `cubature_smolyak_par`。两者都接受以坐标切片为输入的回调、两组有限边界、绝对与相对容差和全局求值预算。每反转一条轴都会改变结果符号，任一轴宽度为零时直接返回零。

令 $U_0$ 为中点公式，$U_{-1}=0$，正层级 $\ell$ 上的 $U_\ell$ 为 $2^\ell$ 次归一化 Clenshaw–Curtis 公式。在向下封闭的多重指标集合 $I$ 上计算

$$A(I)=\sum_{i\in I}\bigotimes_{j=1}^d (U_{i_j}-U_{i_j-1}).$$

另外两个通道在相同公式中使用 Lobatto 插值，预测两个固定网格外探针的值。初始网格覆盖总层级不超过二的所有指标，连同探针共调用 $2d^2+2d+3$ 次。例如，$[-1,1]^3$ 上的 $x^2y^2z^2$ 在整个初始网格上取零。即使各层级增量均为零，探针实测值与插值预测之间的差异仍会触发进一步探索。

每个节点按各轴首次出现的层级元组和局部序号缓存。新增张量项仅需 $\prod_j m_{i_j}$ 个新样本，其中 $m_0=1$，$m_1=2$，$\ell\ge2$ 时 $m_\ell=2^{\ell-1}$。优先级按三个通道中最大的贡献绝对值除以新增样本数计算。相近优先级的指标成批推进，只有全部直接前驱都已推进时才接纳新指标，并在采样前预留完整扩展的预算。并行路径分两阶段计算新增样本和独立张量项，再按固定顺序使用双双精度累加。

`SmolyakReport` 给出各轴最高层级与张量差分项数。误差指标在极大指标项的贡献绝对值之和、最大探针残差、舍入误差下限中取最大值，三者都换算到积分单位。收敛阈值为 `max(abs_tol, rel_tol * |value|)`，其中 `value` 为带符号总积分。网格和两个探针同时错过的特征仍可能被遗漏。密集的高阶交互项可能耗尽预算，请检查 `SmolyakStop` 后再使用结果。[实现与测试](../src/kernels/quadrature/smolyak.rs)

## 复用线性化与高阶灵敏度

`krylov_ext::fgcrot` 在相邻线性系统间保留解空间方向，用当前算子重建像空间，并在重启和预测收敛时重新计算原系统残差。单次求解要求线性算子固定，右预条件器可变。求隐式方程的高阶混合导数时，`implicit_taylor_vjp` 对原方程和伴随方程复用同一份基点线性化。[系数布局、算法和适用条件](LOCAL_EXPANSIONS.zh.md)

## 振荡积分与符号积分

| 输入 | 方法与结果 |
|---|---|
| 同一区间、相位与频率下的多组振幅 | `LevinPlan` 预先计算并复用权重，可传入振幅函数或按节点排序的样本。慢变相位使用 Gauss–Legendre 求积。`levin_adaptive` 从八个节点起比较至少两次求积，要求有限正容差且最大节点数至少为九。[一维测试](../tests/levin_plan.rs) |
| 驻点、耦合振子或共享振子的多组振幅 | `levin_stationary` 允许相位导数过零。`levin_bessel_j01` 处理 J₀/J₁ 组合。`levin_system_batch` 在各子区间复用截断 SVD。请在振子方程分母的零点分段。独立节点的缺陷估计可能漏掉窄峰。[模型与误差](../src/kernels/oscillatory/system.rs) |
| 有向矩形上的光滑复振幅和光滑相位 | Rust `levin_2d` 的相位回调提供相位角与两个偏导数。算法沿坐标线求解，结合边界求积与矩形细分，支持含驻点的不可分离相位。返回的误差由细分结果估算。[二维测试](../tests/levin_2d.rs) |
| 关于 $z$ 的多项式，系数属于 $\mathbb{Q}(t,y)$，满足 $y^2=q(t)$ | Rust `Session::reduce_abelian` 给出 $F=D(G)+R$，其中 $D(z)=1$、$D(t)=y$、$D(y)=q'(t)/2$，$q$ 是次数至少为三的无重因子有理系数多项式。`Exact` 证明 $G$ 是原函数，`NonElementary` 证明不存在初等原函数，`NoRationalPrimitive` 排除域内有理原函数，仍可能存在初等扩张中的原函数。[符号测试](../tests/abelian_reduction.rs) |

## Rust 并行常微分方程求解器

对光滑、非刚性的初值问题，可用 [`ode::extrapolation`](../src/kernels/ode/extrapolation.rs) 并行计算同一步内的多个独立网格。需要指定时刻的状态且细求解开销较高时，可用 [`ode::parareal`](../src/kernels/ode/parareal.rs) 并行计算多个时间片。两者都要求 Rust 回调具有确定性、可安全并发调用，并写入导数的全部分量。动态算子 `num_ode_*` 的契约保持不变。

```rust
use rssn::kernels::ode::{extrapolation, parareal};

let rhs = |_: f64, y: &[f64], dy: &mut [f64]| dy[0] = -y[0];
let fine = extrapolation::ExtrapolationOptions {
    max_evaluations: 100_000,
    ..extrapolation::ExtrapolationOptions::default()
};
let end = extrapolation::solve_final(rhs, &[1.0], (0.0, 1.0), &fine)?;
assert!((end.state[0] - (-1.0_f64).exp()).abs() < 1e-8);

let options = parareal::PararealOptions {
    fine,
    acceleration: Some(parareal::SecantOptions { memory: 2, max_gain: 1.0 }),
    max_evaluations: 500_000,
    ..parareal::PararealOptions::default()
};
let times = [0.0, 0.3, 0.7, 1.0];
let run = parareal::solve(rhs, &[1.0], &times, &options)?;
assert_eq!(run.trajectory.t.as_slice(), &times);
assert!((run.trajectory.last()[0] - (-1.0_f64).exp()).abs() < 1e-8);
# Ok::<(), Box<dyn std::error::Error>>(())
```

### 步长与阶数控制

`extrapolation::solve` 保存接受的轨迹、阶数和局部误差比。`solve_final` 使用相同步骤，只保留终态和汇总诊断。状态维数为 $n$、最高阶数为 $2k$ 时，后者的空间复杂度为 $O(nk)$。`min_order` 和 `max_order` 均取 4 至 20 之间的偶数，设为相同值即可固定阶数。

尝试 $2k$ 阶步时，取序列 $(2,4,6,8,10,14,18,26,34,46)$ 的前 $k$ 个偶数作为各网格的子步数。将修正中点法的平滑终点 $M_i$ 按 $m_i^{-2}$ 外推至零，得到

$$T_k=\sum_{i=1}^{k}w_i M_i,\qquad
w_i=\prod_{j\ne i}\frac{m_i^2}{m_i^2-m_j^2}.$$

每个前缀均满足 $\sum_i|w_i|\le16$，因此各网格终点的扰动对精确线性组合的影响至多为 $16\max_i\|\delta M_i\|_\infty$。此条件数界不包含截断误差。求解器使用双双精度累积。将 $T_k-T_{k-1}$ 的每个分量按 `atol + rtol * max(abs(start), abs(T_k))` 缩放，均方根不超过一时接受该步。尺度为零要求对应的差也为零。右端项光滑时该差的局部阶为 $O(h^{2k-1})$，仍可能遗漏未解析的振荡。应限制 `ode.hmax` 以分辨外部激励，在已知间断处分段，刚性问题宜选用隐式求解器。

阶数控制器按右端项调用次数计量工作量 $1+\sum_i m_i$ 和关键路径长度 $1+\max_i m_i$，结合两者的几何平均值比较各阶预计能推进的时间。重试时复用初始斜率。`ode.max_steps` 统计全部尝试步。`max_evaluations` 包括可选的启动探测和被拒绝的尝试，每批开始前须能容纳整批调用。预算耗尽或子步无法在浮点时间轴上推进时返回 `OdeError::StepLimit`，导数写入不完整或含非有限值时返回 `OdeError::NonFinite`。

### 时间切片与收敛判据

至少提供两个有限、严格递增或严格递减的时间边界。细传播映射 $F_i$ 在第 $i$ 片重新启动 `solve_final`，粗传播映射 $G_i$ 采用 `coarse_steps` 个等长 RK4 子步。工作线程计算输入有变化的时间片，并关闭片内网格并行。粗传播初始化后，经典串行校正为

$$U_{i+1}^{p+1}=F_i(U_i^p)+G_i(U_i^{p+1})-G_i(U_i^p).$$

可选的[多割线模型](../src/kernels/ode/parareal/secant.rs) 在校正中加入 $B_i(U_i^{p+1}-U_i^p)$。它将近期输入差组成 $S$，将 $F_i-G_i$ 的对应差组成 $Y$，通过两遍正交化拟合 $B_i=YS^+$。模型丢弃无法分辨、线性相关或增益过高的方向。`max_gain` 限制拟合矩阵的 Frobenius 范数。每个活动时间片至多保留 `min(memory, state_dimension)` 个样本。终点直接取自最后一个时间片的细求解结果。

默认 `Convergence::Exact` 与在**相同网格**上逐片串行执行细求解得到的结果逐位一致。单次连续自适应积分可能采用不同步长。每轮校正至少再锁定一个精确时间片，因此在传播成功且预算充足时，$N$ 片至多需要 $N$ 轮验证。实际加速依赖于较少的迭代轮数以及稳定、低成本的粗预测。

若需要提前停止，`Convergence::Transport { gain, atol, rtol }` 要求给出所有**数值细传播映射**在无穷范数下的 Lipschitz 常数的有限非负上界 $L$。自适应求解器会改变步长，仅有连续流的界可能不足。设已求值的界面状态为 $U_i$，串行逐片细求解的状态为 $V_i$，由三角不等式有

$$d_0=0,\qquad \|U_{i+1}-V_{i+1}\|_\infty\le d_{i+1}
=Ld_i+\|F_i(U_i)-U_{i+1}\|_\infty.$$

每个 $d_i$ 都必须不超过 `atol + rtol * norm_inf(U_i)`，包括传播到最后一片终点的误差。实现对非零误差项向上舍入，对容差向下舍入。此条件界不包含细求解器的离散化误差。启用多割线加速后仍采用相同的验证判据。

每次细求解独立使用其预算。`PararealOptions::max_evaluations` 覆盖所有轮次的**全部**粗、细传播调用。`nfev` 已包含 `coarse_evaluations`。每轮的 `Sweep` 记录新增细求解的调用总数、单片最大调用数、精确前缀长度和最大界面残差。总预算耗尽返回 `EvaluationLimit`，达到 `max_iterations` 仍未通过验证则返回含最后一轮诊断的 `IterationLimit`。[时间切片测试](../src/kernels/ode/parareal/tests.rs)

## 结构化及精确算法

| 领域 | 选择与输入契约 |
|---|---|
| 精确多项式 | `root_of(k, c0, …, cn)` 使用零基索引。有理系数时先排相异实根，再排非实根。`resultant` 与 `discriminant` 要求系数与消去变量无关。[源码或测试](../tests/symbolic_rootof_order.rs) |
| 整数同余 | `crt_general` 接受相容同余式，模数为正且可非互素。返回最小非负剩余与各模数的最小公倍数。[源码或测试](../tests/math_number_theory.rs) |
| 精确稀疏矩阵 | 稀疏符号矩阵保留逻辑形状并精确合并重复项。秩与指定域上的模线性代数使用精确消元。[源码或测试](../tests/sparse_exact_elimination.rs) |
| 终端 ODE 状态 | `ode::solve_fixed_final` 使用完整轨迹求解器的 Euler、Heun 或经典 RK4 步，仅保留终态。[源码或测试](../src/kernels/ode.rs) |
| 有限元 | `PreparedTriangles` 在扩散–反应问题间复用 P1/P2 三角网格的几何与求积。原生计划与问题必须共用物理参考系。[源码或测试](../tests/fem_triangles_prepared.rs) |
| 泊松方程 | `PreparedCartesianPoisson` 在均匀方形网格上复用可分离 Q1 刚度谱。[源码或测试](../tests/cartesian_poisson_prepared.rs) |
| 波传播 | `SchrodingerPlan2D` 为不同初始波函数复用势场、带符号时间增量与动能相位。[源码或测试](../tests/schrodinger_prepared.rs) |
| 三次插值 | `CubicSpline` 支持自然、钳制与非扭结端点条件，构造开销随递增节点数线性增长，网格外求值延伸端点三次式。[源码或测试](../tests/interp_shape_preserving.rs) |

## 向量、多项式与稠密、稀疏线性代数

`num_vector_axpy(alpha, x, y)` 计算 `alpha*x + y`，每个缩放增量必须与目标同量纲。`num_vector_axpby` 缩放两个向量，要求两个乘积同量纲。两者都返回自有向量。

```python
import rssn

with rssn.Session() as session:
    updated = session.call_value("num_vector_axpy", 2.0, [1.0, 3.0], [5.0, 7.0])
    print([x.float() for x in updated])  # [7.0, 13.0]
```

Hadamard 积与外积使输入量纲相乘，`num_vector_hadamard_div` 使其相除。固定分块欧氏范数与含端点的前缀和保留输入量纲，`num_par_dot_fixed` 在公共前缀上返回乘积量纲。固定分块算子中，块大小决定浮点分组，`grain` 设置并行阈值；跨 worker 数比较结果时应保持块大小不变。

对称正定三对角系统用 `num_dense_solve_spd_tridiagonal(diag, off, rhs)`，一般三对角系统（消元主元非零）用 `num_dense_solve_tridiagonal(sub, diag, sup, rhs)`。二者时间与空间开销都随系统规模线性增长。`diag` 与 `rhs` 长度为 `n`，非对角元长度为 `max(n - 1, 0)`，对角元同量纲，解的量纲为右端项量纲除以矩阵量纲。一般求解器使用无主元的 Thomas 算法；需要主元的非奇异系统请改用完整矩阵的 `num_dense_solve`。

结构化 CSR 记录包含 `rows`、`cols`、`indptr`、`indices` 与 `values`，列索引零基且在每行内严格递增。`num_csr_transpose` 保留存储值的量纲，`num_csr_matmul_sparse` 与 `num_csr_matmul_dense` 使两个输入的量纲相乘。`num_csr_lsqr(matrix, rhs, damping, tolerance, max_iterations)` 求解矩形最小二乘：阻尼系数与存储项同量纲，解的量纲为右端项量纲除以矩阵元素量纲，返回值包含解、未增广的相对残差、迭代次数与收敛标志。最小二乘最优解的残差可以非零。

`num_sqp_solve(initial, shape, tolerance, trust_radius, max_iterations, max_evaluations, evaluate, hessian)` 以类型化回调求解归一化非线性规划。求值包给出某点处的目标、梯度、约束与稀疏雅可比。Hessian 回调接收该点与两个乘子向量，返回拉格朗日 Hessian 的上三角。稀疏项记录包含零基 `rows`、`columns` 与 `values` 张量。等式约束行位于不等式之前，形式为 `g(x) <= 0`。

构建这些回调前，请归一化决策变量、目标与约束函数。求解器对每个连续点调用一次求值回调，并在求值与 Hessian 调用间共享工作预算。它报告最终点、乘子、KKT 残差、收敛性与回调计数。`num_sqp_oracle_*` 算子可在求解前检查每个类型化 oracle 组件。接口最多接受 128 个坐标与 128 个约束，每个稀疏记录最多 16,384 个三元组。

可移植多项式在归一化坐标 `x / coordinate_scale` 中按降幂存储系数。拟合一次模型后传回内核，可在一次调用中对一组坐标求值，样本顺序保持不变。

```python
import rssn

with rssn.Session() as session:
    model = session.call_value(
        "num_polynomial_model_interpolate_lagrange", [0.0, 2.0, 4.0], [1.0, 5.0, 17.0], 2.0
    )
    values = session.call_value("num_polynomial_model_eval_batch", model, [3.0, 1.0])
    print([v.float() for v in values])  # [10.0, 2.0]
```

对带量纲数据，正的尺度与查询坐标共用拟合轴的单位，预测值取纵坐标单位。用 `num_polynomial_model_from_roots` 构建的模型在归一化坐标中为首一多项式。串联两个模型时，把外层模型作为第一个参数传给 `num_polynomial_model_compose`，其坐标量纲必须匹配内层模型的纵坐标量纲。

`kernels::lowrank::interpolative_decomposition` 运行截断列主元 QR，用原始列与无量纲系数矩阵逼近矩阵。秩亏输入下实际秩可能低于请求上限。`num_linear_interpolative_decomposition` 接收原生矩阵句柄，按原始列顺序返回选中的列索引与系数。

### 多移位幂、对数与迹

Rust 模块 [`kernels::matfun::stieltjes`](../src/kernels/matfun/stieltjes.rs) 对无矩阵实对称算子只建立一次 Lanczos 投影，供全部移位和函数共用。`actions` 计算 $f(A+sI)b$，`quadratic_forms` 计算 $b^T f(A+sI)b$，`traces` 共用随机探针估计迹。最后一个接口选用 `Function::Log` 时估计对数行列式。幂指数范围为 −1 到 1。须提供谱下界 $A\succeq aI$，且 $a\ge0$、$s\ge0$、$a+s>0$。回放模式以第二遍算子调用换取线性向量存储，要求回调可重现。

设移位三对角投影为 $B=T+sI$，移位线性系统的残差范数为 $r$，令 $d=1/(k\operatorname{tr}(B^{-1}))$。精确算术下，利用一阶差商得到投影误差界 $r^k d |f[a+s,d]|$。向量作用取 $k=1$，二次型取 2。该界不含舍入和正交性损失。迹估计还须给出谱上界，分别报告抽样和投影半径。在独立随机符号和有效谱界前提下，对 $q$ 个目标的每一侧，检查点 $j\ge1$ 分配 $\delta/(2qj(j+1))$ 的失败概率。达到探针上限后须查看 `converged`。

## 特殊函数与带证书的算术

向 `num_special_gamma_batch` 传入一个一阶 Float 张量，并按相同顺序读回张量；输入较大时内核使用其并行执行策略。对数伽马、digamma、误差函数、互补误差函数与 Bessel 变体共享该接口。

```python
import rssn

with rssn.Session() as session:
    result = session.call_value("num_special_gamma_batch", [1.0, 2.0, 3.0, 4.0])
    print([item.float() for item in result])  # [1.0, 1.0, 2.0, 6.0]
```

输入与输出均无量纲。标量内核产生非有限值时（例如伽马极点），值 ABI 报告定义域错误。

### 实数自变量与解析延拓

`num_sinc(x)` 采用归一化定义 `sin(πx)/(πx)`，在零和一处的值分别为 1 和 0。对浮点自变量，`legendre(n, x)`、`chebyshevt(n, x)` 和 `chebyshevu(n, x)` 使用三项递推。在区间端点附近求值时，应先绑定 `x` 再进行数值计算。将高次多项式展开为单项式之和会在此处损失有效数字。

整数阶 `besseli(n, x)` 根据阶数和自变量选用幂级数、缩放展开或反向递推。例如，`besseli(50, 0.5)` 约为 `2.596915260602652e-95`。超出 32 位有符号整数范围的阶数使用大阶 Debye 展开。对于常规整数阶，数值大小超出浮点表示范围时可使用 Rust 内核 `bessel_in_log_abs`。

当实数 `s <= -1/2` 时，`zeta(s)` 使用函数方程，在对数域合并伽马因子与幂因子。负偶整数处返回精确零，极点恰在 `s = 1`。例如，浮点计算得到的 `zeta(-201)` 约为 `-1.8568690810125945e216`。

当 `q` 为正实数时，实数与复数 Hurwitz 内核在实轴上共享同一求值路径。对于接近零的 `q`，当阶数为绝对值较小的负非整数时，在 1 处作 Taylor 展开。当 `s <= -6` 时，使用 Fourier 展开。尾项估计覆盖所有剩余谐波，遇到单个零项也会考虑后续贡献。例如，`hurwitz_zeta(-12.5, 0.5)` 约为 `0.04056796288289077`。

当 `q` 为负非整数时，内核一次反射所有底数为负的前缀项。此时若 `s` 为非整数，实数内核返回 NaN，复数内核根据 `q` 的虚部是正零还是负零选取切口侧。例如 `q = -1.25 ± 0i` 且 `s = -12.5` 时，结果的虚部约为 `±16.26953585652365`。实数内核拒绝非正整数 `q` 以及低于 `-10000` 的阶数。上述计算给出浮点估计。[参考值与宿主调用测试](../tests/special_continuation.rs)覆盖解析延拓、分支选择与大幅移位。

### 极端输入

对极端特殊函数输入，以下变体保留所关心的量：

- `hyp2f1_cplx` 在收敛的正实 Gauss 值于 1 处求值而不产生中间 Gamma 溢出。[NIST DLMF §15.4.20](https://dlmf.nist.gov/15.4.E20)
- `ln_bessel_k` 对实阶返回第二类修正 Bessel 函数的对数。中心化缩放积分使对数在普通函数下溢或上溢时仍可用。[NIST DLMF §10.32.9](https://dlmf.nist.gov/10.32.E9)
- 精确 Chebyshev 函数用倍增计算次数，并在周期自变量处保留有理值。`chebyshev_tu_mod` 以全宽 `u64` 次数与模数计算两个余数。[NIST DLMF §18.5](https://dlmf.nist.gov/18.5)

### 双曲坐标图与椭圆函数

用 `num_uhp_to_disk` 与 `num_disk_to_uhp` 在开上半平面与开 Poincaré 圆盘之间移动复点。`num_uhp_distance` 与 `num_poincare_disk_distance` 在曲率 −1 坐标中测量同一测地长度，例如半平面点 `i` 与 `4i` 的距离为 `ln(4)`。各输入与结果均无量纲。边界点以及舍入后落在开目标图之外的图值返回定义域错误。

Weierstrass 导数 `num_weierstrass_p_prime_complex(z, omega1, omega2)` 接收两个复半周期，基本周期为 `2 * omega1` 与 `2 * omega2`。用 `num_weierstrass_invariants_complex(omega1, omega2)` 求关联的 `g2` 与 `g3`。这些调用要求有限的非共线半周期对，导数拒绝格点极点，计算使用 binary64：底层 theta 求值产生非有限值时返回定义域错误。

### 带证书的实函数

`num_mp_real_sin`、`num_mp_real_cos` 与 `num_mp_real_tan` 包含精确二进角度（弧度）的三角函数值，支持的最大幅值为 2^20 弧度。用 `num_mp_real_sin_cos` 以一次自变量约简同时得到正弦与余弦，用相应的 `num_mp_ball_*` 算子处理中点落在支持范围内的闭角度区间。计算出的余弦包含区间含零时，正切返回定义域错误。

`num_mp_real_sinh`、`num_mp_real_cosh` 与 `num_mp_real_tanh` 对精确实数输入返回向外的二进包含，`num_mp_ball_*` 变体接受闭区间。余弦变体在区间跨零时包含最小值一；正切在函数趋近 ±1 时对大的有限输入保持有限包含。

`num_mp_real_atan` 与 `num_mp_ball_atan` 包含精确实数值或闭实数区间的反正切。`num_mp_real_atan2(y, x, precision)` 包含 (-π, π] 内的主角，原点不在其定义域内，负实轴的角度为 +π。矩形适配器 `num_mp_ball_atan2` 拒绝包含原点或接触负实轴的盒子，除非盒子完全位于该轴上；复矩形参数适配器 `num_mp_complex_arg` 排除非正实轴，包括完全落在切口上的盒子。

`num_mp_real_asin` 与 `num_mp_real_acos` 包含 [-1, 1] 内精确二进数的反正弦与反余弦主角，包括两个端点；相应的 `num_mp_ball_*` 变体包含该定义域内的闭区间，输入任一部分落在域外时返回定义域错误。在 1 处，反余弦返回半径恰为零的精确零。

`num_mp_real_powi` 与 `num_mp_ball_powi` 包含带符号 64 位整数指数的幂；指数为零时结果为 1，负幂拒绝含零的底数区间。有理变体 `num_mp_real_pow_ratio` 与 `num_mp_ball_pow_ratio` 接受带符号 64 位分子与正 32 位分母，负底数要求约化后的分母为奇数。`num_mp_real_pow` 与 `num_mp_ball_pow` 接受二进指数：非零实底数上的非整数指数要求底数为正，区间指数变化时要求底数区间严格为正。

`num_mp_real_ln`、`num_mp_real_log2`、`num_mp_real_log10` 与 `num_mp_real_exp2` 对精确实数输入返回向外二进包含，`num_mp_ball_*` 变体接受闭二进区间。对数要求输入严格为正，包括区间两个端点；二进制指数在输入为整数且结果可表示时保留二的精确幂。`num_mp_real_scale_decimal(value, exponent, precision)` 把二进数乘以十的带符号整数次幂并对精确结果舍入一次，`num_mp_real_scale_decimal_in` 接受显式舍入方向。

`num_mp_real_cbrt_in(value, precision, rounding)` 对精确实数（含负数）做定向立方根舍入；`num_mp_real_cbrt` 与 `num_mp_real_hypot` 给出包含立方根与两个精确二进数欧氏范数的二进区间，`num_mp_ball_sqrt` 对完全位于非负实数的闭区间取平方根。`num_mp_real_limits()` 报告支持的位精度与二进制指数范围，`num_mp_real_rounding_mode(rounding)` 给出受支持模式的规范拼写。

`num_mp_real_const_named(name, precision)` 返回数学常数的带证书最近偶数二进数，名称包括 `pi`、`tau`、`e`、`ln2`、`sqrt2` 与 `phi`。用 `num_mp_real_const_enclose` 保留向外区间。`num_mp_real_const_pi_scaled(bits)` 返回 π × 2^bits 的精确整数下取整，小数位数可取 0 到 32,768。名称目录报告多精度解析器接受哪些常数与表达式函数。

### 精确多精度值

`num_mp_real_round(mantissa, exponent, precision, mode)` 返回无量纲记录 `{mantissa, exponent, precision}`，各字段均为精确整数，值为 `mantissa * 2^exponent`。非零尾数在绝对值上恰有 `precision` 位，零的指数为零并保留请求的精度。精度可选 1 到 32,768 位；构造器接受最多 65,536 位的输入尾数，输入与归一化指数绝对值不超过 262,144，舍入模式为 `nearest`（就近偶数）、`zero`、`away`、`up` 与 `down`。

`num_mp_real_exp(value, precision)` 接收精确二进数，`num_mp_ball_exp(interval, precision)` 接收闭二进区间；两者返回包含结果的无量纲二进球，中点具有请求的位精度，半径覆盖舍入与级数误差。超出支持范围的指数返回定义域错误。

`num_mp_real_zero` 与 `num_mp_real_one` 给出指定精度的常数。`num_mp_real_from_i64` 把带符号 64 位整数舍入到最近偶数；`num_mp_real_from_bigint` 还接受更宽整数与显式舍入模式；`num_mp_real_from_f64` 把有限 binary64 输入舍入到请求精度，两个带符号零表示为同一个二进零。`num_mp_real_to_f64` 直接以就近偶数舍入到 binary64，保留次正规数并把带符号下溢保留为零，溢出报告定义域错误。`num_mp_real_sign` 依据精确尾数返回 -1、0 或 1。

`num_mp_real_compare(left, right)` 跨精度返回精确序 -1、0 或 1。`num_mp_real_add`、`num_mp_real_sub`、`num_mp_real_mul` 与 `num_mp_real_div` 接受 `(left, right, precision, mode)` 并对精确结果只舍入一次，除法拒绝零除数。把结果传回值 API 时应保持记录字段为整数。

`num_mp_ball_add`、`num_mp_ball_sub`、`num_mp_ball_mul` 与 `num_mp_ball_div` 接受 `(left, right, precision)`，包含两个闭区间（写作 `{midpoint, radius}`，均为精确二进记录且半径非负）的和、差、积与商。记录表示 `[midpoint - radius, midpoint + radius]`，请求的精度设定中点精度，半径可使用不同精度以保持包含。除数区间必须排除零（含端点），超出可表示范围的指数返回定义域错误。

复矩形是无量纲记录 `{real, imag}`，两个字段都是闭二进区间。用 `num_mp_complex_new` 组合两个区间，`num_mp_complex_point` 表示精确坐标，`num_mp_complex_from_real` 提升虚部为零的区间。加法、减法、乘法、除法、倒数、模平方与带符号整数幂使用与实区间算术相同的精度范围；模平方返回二进区间，除数包含原点时除法、倒数与负幂报告定义域错误。

`num_mp_decimal_from_text(text, precision)` 把十进制字面量直接以就近偶数舍入为二进数，`from_text_in` 变体接受舍入模式。`num_mp_decimal_to_text(value, digits)` 格式化精确二进数，`to_text_in` 用于定向格式化。位数参数接受 1 到 10,000 个有效数字。十进制解析与包含路径在去除尾随零前接受最多 100,000 字节和 ±100,000 范围内的带符号十进制尺度；结果超出二进制指数范围时返回定义域错误。

`num_mp_decimal_enclose` 返回包含精确输入的二进球，`num_mp_decimal_format_ball` 在两个端点舍入结果相同时返回文本。纯文本的 `num_mp_decimal_round_text` 接受 ±40,000 内的十进制尺度并在不做二进制转换的情况下舍入。

### 带证书的复函数

`num_mp_complex_abs(value, precision)` 返回复矩形模的闭二进区间。`num_mp_complex_exp` 在虚部中点位于 ±2^20 弧度内时返回包含指数的矩形，`num_mp_complex_ln` 返回包含主对数的矩形并拒绝接触非正实轴的输入。超出指数或精度限制的算术返回错误。

圆算子 `num_mp_complex_sin`、`num_mp_complex_cos` 与 `num_mp_complex_tan` 及其双曲对应 `num_mp_complex_sinh`、`num_mp_complex_cosh` 与 `num_mp_complex_tanh` 同样接收并返回二进矩形。圆算子约简实部中点，双曲算子约简虚部中点，角度约简支持 ±2^20 弧度。计算出的分母矩形含零时正切返回定义域错误。正切在虚轴上、双曲正切在实轴上时，有界的实双曲正切路径可处理大的有限输入。

`num_mp_complex_sqrt` 包含主根，在负实轴上虚部为正；跨越切口的输入矩形可能同时包含虚部两种符号的根。`num_mp_complex_pow` 接收底数与指数矩形：取值为精确实整数的点指数走带符号 64 位整数路径（含零），一般情形通过带证书的对数与指数计算主值，要求底数避开非正实轴并遵守指数角度范围。

`num_mp_complex_{asin,acos,atan,asinh,acosh,atanh}` 算子包含无量纲二进矩形的主值反函数。Asin 与 acos 对 [-1, 1] 内的实区间包含两个端点，asinh 包含相应的虚部端点。Acosh 包含点 1，并拒绝在 1 以下接触实轴的矩形。Atan 与 atanh 拒绝接触各自虚轴与实轴切口（含分支点）的矩形。中间包含触及奇点或超出指数范围时，操作返回定义域错误。

需要从有界算术解析器得到精确二进中点与向外半径时，使用 `num_mp_expression_enclose(text, precision)`，精度参数为位数。例如 `sqrt(81) + hypot(3, 4) + cbrt(-8)` 包含精确值 12。非法语法、不安全的操作数区间与超范围指数返回定义域错误。

`num_mp_ball_lipschitz(interval, mapped_midpoint, bound, precision)` 通过给定的非负 Lipschitz 界传播输入半径，并包含映射中点的舍入误差；调用方给出输入中点的精确像以及在整个区间上成立的界。

类型化 `num_mp_complex_erf` 与 `num_mp_complex_erfc` 算子包含闭无量纲二进矩形的像。Taylor 级数使用一致的几何余项界。在右扇区 `Re(z) >= |Im(z)|` 中，互补函数可使用渐近展开的首个略去项界，以保留小的正实尾项。过宽的输入或不足的级数预算产生定义域错误。参见 [DLMF §7.6](https://dlmf.nist.gov/7.6) 与 [DLMF §7.12](https://dlmf.nist.gov/7.12)。

`num_mp_complex_bessel_j(value, order, precision)` 在两个自变量的二进矩形上包含主值 Bessel J。绝对值不超过 512 的精确带符号整数阶允许位于负实轴任一侧。一般阶要求阶矩形内实部非负、请求位数不超过 512，且自变量与非正实轴切口不相交。在精确原点处，零阶给出一，实部严格为正或精确整数阶非零的阶给出零。其他自变量必须在其矩形内满足 `abs(Re(value)) + abs(Im(value)) <= 256`。请用返回的半径检查操作数不确定性对结果的影响。幂级数尾项与 Stirling 归一化使用 [DLMF §10.2](https://dlmf.nist.gov/10.2#E2) 与 [DLMF §5.11](https://dlmf.nist.gov/5.11.ii) 的向外界。

类型化伽马族使用与 Bessel J 相同的带证书 Stirling 展开。`num_mp_complex_gamma` 与 `num_mp_complex_digamma` 接受避开非正整数极点的二进矩形。`num_mp_complex_log_gamma` 改用解析延拓，在正自变量上取实值并排除整个非正实轴。三者请求位数最多 1024，递推预算耗尽返回错误，支持的正整数伽马在向外舍入前使用精确阶乘。

类型化 zeta 与多对数算子返回向外二进包含。`num_mp_complex_riemann_zeta(order, precision)` 的矩形须排除 1 处的极点：有界 Euler–Maclaurin 路径支持实部至少 -32、模不超过 256，具有闭式公式的整数阶（含负偶数零点）可走直接路径。`num_mp_complex_polylog(value, order, precision)` 要求整个自变量矩形严格位于单位圆盘内，实阶至少 -256。级数预算耗尽返回错误。两者请求位数最多 512，其带证书尾项使用 [DLMF §25.2](https://dlmf.nist.gov/25.2#E9) 与 [DLMF §25.12](https://dlmf.nist.gov/25.12#E10) 的展开。

### 经验证的复圆盘

复圆盘在张量最后一轴使用 `[real, imaginary, radius]`。特殊函数算子 `num_complex_disk_erf`、`num_complex_disk_gamma`、`num_complex_disk_log_gamma` 与 `num_complex_disk_bessel_j` 接收归一化坐标，并返回整个输入圆盘的可选包含。包含触及极点、跨越分支切口或超出支持的有限范围时可能给出 `None`。

求根认证用 `num_complex_disk_certify_root` 处理标量射流，用 `num_complex_disk_certify_system` 处理最多 64 个圆盘的归一化盒子。为完整圆盘或盒子提供包含回调，包括导数或雅可比；标量检验需要两次回调调用，系统检验需要三次。Krawczyk 检验成功时，可选结果包含带证书的根包含。

`num_complex_disk_certify_rouche` 证明沿圆周的严格不等式 `|g(z)| < |f(z)|`。两个解析回调都在每个覆盖圆弧的圆盘上包含其像。弧数取 4 到 4,096，预算至少为每弧两次回调调用。`false` 表示检验未能建立该不等式。

### 多项式根簇

[`kernels::complex_roots::count_roots_verified`](../src/kernels/complex_roots/pellet.rs) 接受系数按升幂排列、最高 256 次的非零多项式。将 binary64 各分量视为精确二进有理数，以高斯整数计算 $Q_0(w)=p(c+rw)$，后续 Graeffe 迭代 $Q_{j+1}(w)=Q_j(\sqrt{w})Q_j(-\sqrt{w})$ 使用向外舍入包围。若第 $k$ 项系数严格占优，则圆盘内按重数计恰有 $k$ 个根，边界无根。`Ok(None)` 表示未判定。

`isolate_root_clusters_verified` 用 Jacobi–Aberth 迭代与导数 Newton 修正提出候选盘，仅将互不相交且通过认证的盘计入覆盖。请查看 `unresolved`，并用原系数调用 `verify`。计数大于一的盘可含多个不同根。只有中心的精确消失阶数 `center_multiplicity` 与计数相等时，才能据此认定这些根都重合于中心。

## 数论、模运算与有限域

符号筛法算子 `primes(n)` 与 `prime_pi(n)` 接受不超过 1,000,000 的整数上界。取上限时，后者返回 78,498。上界小于 2 时，前者返回空列表，后者返回零。上界超限时保留未求值的请求并报告定义域诊断。符号上界在取值确定前保持未求值。对于 `primitive_root(8)` 这类单位群非循环的情况，由于不存在生成元，请求保持未求值并报告 `rssn.diag.incompatible`。

`num_finite_field_` 下的数值向量算子使用 `Tensor<1, Int>`，接受完整 `u64` 范围，支持任何不小于 2 的模数，包括合数模。加、减、AXPY 与点积要求向量等长。严格批量求逆在任一元素不可逆时报告定义域错误，`num_finite_field_batch_inverse_skip_zeros` 在每个不可逆位置留零。空向量有效，空点积为零。

`num_number_theory_gcd_u128`、`num_number_theory_mul_mod_u128` 与 `num_number_theory_mod_pow_u128` 接受完整无符号 128 位范围。模标量运算要求正模数。输入与输出为无量纲精确整数。各宿主语言的宽整数单元见[绑定契约](../bindings/api/CONTRACT.zh-CN.md)。

`num_number_theory_extended_gcd_u64(a, b)` 返回含带符号 Bézout 系数的精确记录 `{gcd, x, y}`，`num_number_theory_mod_inv_u64` 对互素输入与不小于二的模数返回最小非负逆元。Jacobi 与 Legendre 算子区分非法分母与合法值零。

`num_number_theory_primitive_root` 返回剩余类循环乘法群的最小正生成元。`num_finite_field_primitive_root_prime` 要求素模数，也接受 2。`num_finite_field_poly_mul_ntt_mod(a, b, p)` 在奇素数 `p` 下返回系数卷积：两个输入使用相同的系数顺序，非空结果长度的下一个二的幂必须整除 `p - 1`，对合法素数而言空输入得到空张量。该值算子适用原生张量尺寸上限。

用 `num_finite_field_ntt_plan(modulus, length)` 校验奇素数以及整除 `modulus - 1` 的二的幂长度，可移植结果包含 `modulus` 与 `length`。把它与等长的无符号 64 位系数张量传给 `num_finite_field_ntt_transform(values, plan, inverse)`。正变换使用由最小正生成元导出的根，逆变换在域内除以长度。两次调用都使用普通剩余类，缓存旋转因子留在内部，重建的计划在使用时重新校验，长度必须符合原生值预算。

`num_modular_montgomery_new(modulus)` 预备大于一的奇无符号 64 位模数，`num_modular_barrett_new(modulus)` 还支持偶数模；两个构造器在会话拥有的句柄生命周期内复用同一个 Rust 归约器。需要检查素性时使用 `_new_prime` 构造器。Barrett 支持素数 2。

标量算子接受精确无符号字并返回整数剩余。分母与模数不互素时，求逆或求商返回 `None`。非法输入、错误的归约器类型或过期句柄返回错误。Montgomery 编码字运算要求输入小于该计划的模数：用 `num_modular_montgomery_to_mont` 或其 128 位对应版本转换，并用 `num_modular_montgomery_from_mont` 转换回结果，且传入编码剩余时所用的同一计划。原始 Montgomery 归约接受小于 `modulus * 2^64` 的 u128，Barrett 归约支持完整 u128 范围。

不可变归约器在会话的有界原生对象存储中保留少量机器字。重复计算时保留其句柄，完成后用 `num_native_release` 释放。语言绑定可在运行时清单中找到这些方法并使用同一套原生对象 ABI。

`num_harmonic(0)` 返回零。`num_ln_binomial(n, k)` 对 `0 <= k <= n` 求对数，系数超出 binary64 时仍然可用。`num_multinomial(n, parts)` 检查各部分精确求和为 `n`，溢出报告定义域错误。需要任意精度整数系数时使用符号 `binomial` 与 `multinomial` 算子。

`num_inverse_beta_reg(a, b, p)` 接受有限正形状参数与 `[0, 1]` 内的概率。端点与单位形状情形使用解析公式。一般情形在 binary64 中夹逼解，精度由正向概率求值决定；无法表示的求值返回错误。

### 多项式根界与单位圆盘

`num_cauchy_root_bound`、`num_cauchy_sharp_root_bound` 与 `num_fujiwara_root_bound` 接受升幂排列的有限复系数。`num_enestrom_kakeya_bounds` 接受至少两个严格正实系数，返回含 `lower` 与 `upper` 半径的记录。输入多项式使用无量纲坐标，其系数可共用纵坐标单位，该单位在界中相消。超出 binary64 范围的界通过值 API 产生定义域错误。

对单位圆盘上的归一化单叶函数，`num_koebe_growth_bounds(r)` 与 `num_koebe_distortion_bounds(r)` 给出函数与导数模的下界与上界，`num_koebe_rotation_bound(r)` 给出连续导数辐角的弧度界。无量纲半径必须满足 `0 <= r < 1`。

## 信号、变换与时间序列

`num_signal_filtfilt(b, a, samples)` 以奇对称反射与稳态初始化在正反两个方向应用数字滤波器。系数向量 `b` 与 `a` 无量纲，结果保持原长度与样本单位。填充长度取滤波器阶数的三倍与样本数减一中的较小者；单样本情形使用两次滤波的稳态响应。空系数、首项分母为零、稳态未定义以及非有限值都产生定义域错误。

`DwtPlan` 为等长单层小波变换保留滤波器与边界布局，其 Rust 分析与合成方法写入调用方缓冲区，带量纲的清单适配器在两个系数带中保持信号量纲。

`kernels::signal` 使用缓存的 FFT 计划实现正交 DCT-II 与 DST-II 及其逆变换。旧的 `signal::fft`、`signal::ifft` 入口与 FFT 卷积使用与 `kernels::fft` 相同的计划与暂存池。多维实 FFT 在处理其他轴之前收缩 Hermitian 轴，大型独立 FFT 批次与 STFT 帧可并行执行并保持确定性顺序。

[实轴变换](../src/kernels/fft/real.rs)将长度为 $2m$ 的通道按偶数和奇数下标配对，执行一次长度为 $m$ 的复 FFT，直接写入 $m+1$ 个频点。奇数长度沿用逐通道全长变换。并行任务按外部块或跨步轴的互不相交列分工，无需为整个实张量另建复数副本。逆变换对各通道分别缩放，归一化后再恢复幅值。若输入幅值极小，正变换先将各通道按二的整数次幂缩放，解包频点后再恢复幅值。

`welch_psd` 把完整且可重叠的加窗帧平均为单边功率谱密度。`welch_cross_spectrum` 还用 `conj(X) * Y` 返回互谱密度与幅度平方相干性；任一输入功率为零的频段相干性为零。`inverse_stft` 由完整 STFT 谱重建被覆盖区间，并拒绝任何窗口贡献为零的样本。`upfirdn` 应用显式 FIR 抽头而不物化上采样信号。类型化 `num_signal_welch_psd` 与 `num_signal_welch_cross_spectrum` 记录分别为频率、密度与相干性携带量纲：频段使用采样率单位，密度按单位频率计量，相干性无量纲。

Welch 累积分块处理大型工作负载并按序合并谱。`num_signal_autocovariance` 中心化样本并在每个滞后除以完整样本数；`num_signal_autocorrelation` 用零滞后协方差归一化，`num_signal_partial_autocorrelation` 使用 Yule–Walker 方程。三者都返回 `0..=max_lag` 的滞后。协方差具有样本单位的平方，两种相关系数均无量纲。

`analytic_signal`、`hilbert` 与 `analytic_envelope` 使用周期边界。`zoom_fft` 通过 chirp 卷积在每输入样本周期的均匀间隔频率上求值；输入长度、频段数与频率步长匹配的中等规模变换共享卷积计划，即使起始频率变化也是如此。类型化 `num_signal_zoom_fft` 算子接收并返回复样本向量。

`kernels::wavelets::wavelet_packet` 把低频与高频分支都分解为等宽叶带，低频分支位于高频之前，`inverse_wavelet_packet` 由该叶矩阵重建信号。`FrftPlan` 为同长度信号的多个阶复用离散分数傅里叶变换的特征基。

[构造计划](../src/kernels/wavelets/fractional.rs)时，按反射奇偶性将周期 Harper 算子拆成两个三对角块。每个模态独立使用 Sturm 二分和双端消元求解，并以一个傅里叶样本核查相位。固定 binary64 精度下，构造计划和执行一次变换的工作量均为 $O(n^2)$。折叠特征向量只需存储完整基约一半的元素。显式构造整个变换矩阵仍需 $O(n^3)$ 的工作量。投影前先缩放幅值极小的输入，可将次正规数舍入推迟到合成阶段。

一维实 FFT 共享其偶长打包与旋转因子。宽的跨步轴可通过连续批次并行执行。`kernels::transforms` 中二的幂次复入口保持其历史标量基 2 舍入顺序。

`fftconv::convolve_overlap_save` 在独立块中计算完整线性卷积。`OverlapSavePlan` 复用滤波器谱，并在变换前缩放极端幅值；其原生批量算子接受扁平带量纲记录与零基行偏移，保留空行，并给出样本单位与抽头单位的乘积。`autocorrelate` 返回线性自相关的非负滞后，起始于平方和。

`firwin_lowpass` 与 `firwin_bandpass` 设计以 Nyquist 归一化截止频率的 Kaiser 窗 FIR 滤波器。`frequency_response` 改用每样本周期数，Nyquist 为 0.5。`sos_filter` 接受二阶节，`resample_poly` 应用中心化有理速率多相 FIR 重采样。

平稳小波对 `swt` 与 `iswt` 使用周期边界，每个带的每个样本一个系数，奇数长度输入亦然。二者在层间复用近似缓冲区，并在不同 worker 数下保持系数顺序。`wavelet_soft_threshold` 与 `wavelet_hard_threshold` 以输入样本单位表示的阈值对细节带去噪。

### 有限数值变换

`num_transform_*_checked` 导出报告值、绝对误差估计、`converged` 与实际求值次数。Mellin、逆 Mellin、Hilbert、Hankel 与 Stieltjes 回调使用无量纲变换坐标并保留回调幅值量纲。对带物理单位的尺度，请归一化坐标并把解析尺度因子应用到结果。自适应误差估计只覆盖有限区间。Laplace 围道与 Gaver–Stehfest 比较两种分辨率，因此其误差估计是经验性的。请在所选整个围道上提供解析回调，并选择位于相关奇点右侧的位移。

Mellin–Barnes 使用无极点垂直段。Meijer G 还要求垂直线分开两个分子极点族。两种有限估计都排除被略去的围道尾部。Borel 多项式保留公共系数量纲，并要求无量纲的级数自变量。

### 时间序列与状态估计

`num_timeseries_integrate(differences, initial)` 撤销由 `initial` 长度指定的一阶差分次数。输入同量纲，重建样本保留该量纲。

`num_timeseries_rolling_moments(samples, window, ddof)` 按起始顺序为完整窗口返回 `mean` 与 `variance` 向量。均值保留样本量纲，方差使其平方。`ddof=0` 为总体方差，`ddof=1` 为样本方差且窗口至少为二。正宽度大于序列长度时返回两个空向量；样本必须有限且 `ddof` 小于宽度。

`num_timeseries_kalman_filter(y, f, h, q, r, x0, p0, observation_scale)` 返回滤波与预测均值、按时间顺序的三阶滤波协方差历史以及对数似然。首次预测使用给定先验。状态分量同量纲，观测另属一个量纲，观测矩阵在两者之间映射。正的 `observation_scale` 使用观测单位，并为无量纲对数似然定义参考量。协方差矩阵使用相应状态或观测单位的平方。

`num_timeseries_kalman_smooth(y, f, h, q, r, x0, p0)` 按时间顺序为每个观测返回一个平滑状态均值。该求解要求每个反向步的预测协方差正定。

## 控制与状态空间模型

`num_control_c2d_zoh(a, b, c, d, dt)` 在零阶保持下离散化连续模型，返回可移植记录 `{a, b, c, d, dt}`。`dt` 为正且带时间单位。对 `n` 个状态、`m` 个输入、`p` 个输出，矩阵形状为 `[n,n]`、`[n,m]`、`[p,n]` 与 `[p,m]`。连续 `a` 具有时间的倒数量纲，其离散对应无量纲，离散 `b` 增加一个时间因子。

`num_control_simulate_discrete(model, x0, inputs)` 直接接受该记录。`num_control_simulate_continuous(a, b, c, d, x0, inputs, times)` 还接受严格递增的带量纲时间网格，每个时间一行输入。两者都为每个输入行返回一个输出行，起始于给定初始状态处的输出，并包含直接馈通 `d`。连续仿真把每个输入保持到下一个采样点。

`num_control_transfer_new` 由按 Laplace 变量降幂排列的有限分子与分母系数向量预备归一化连续时间 SISO 模型；需要状态空间阶跃响应时使用 `_new_proper`。原生句柄可复用于频率求值、零点、稳定性、串联、并联与负反馈连接，极点与零点查询在该句柄的会话内复用结果。

调用 ABI 前请选择公共参考时间，并用该尺度表示系数与样本。系数、频率、时间与响应在此边界上都是无量纲归一化值。内部对数频率网格上不存在的裕度为 `None`，极点或数值失败产生受检查的错误。幅值裕度以 dB 计，相位裕度以度计。完成后用 `num_native_release` 释放句柄。

`num_control_pid_response` 使用真分式预备传递模型与归一化时间网格。`num_control_simulate_pid` 接受采样误差、正的时间间隔以及可选的有序输出限幅。两者都使用并联增益 `kp`、`ki`、`kd` 与可选的正 `filter_time`；请把增益与样本限定在同一参考时间与误差尺度上。输出饱和会在下一项贡献把积分器推得更超出边界时冻结积分器。

`num_control_era` 由归一化输入样本与样本×输出张量拟合离散单输入模型，首个输入样本必须非零。用 `num_control_era_matrices` 检查拟合得到的 A、B、C 矩阵。`num_control_impulse_response` 从零首样本开始，每个输出返回一列。该模型没有直接馈通。用 `num_native_release` 释放。

`num_control_mpc_prepare` 接收归一化离散 A、B 矩阵、正的采样时间，以及含时域、对角权重与可选分量边界的记录。输入权重必须为正。预备句柄保存预测映射、Hessian 与约束行，在多次 `num_control_mpc_closed_loop` 调用间复用；每个采样把约束平移到当前状态，不可行或非有限求解返回错误。原生路径限制矩阵规模、时域与滚动工作量。每条轨迹都包含初始状态。完成后用 `num_native_release` 释放计划。

## 统计与生存分析

均匀分布在两个端点都取完整密度，混用精确数和浮点数时也遵守这一规则。离散分布在整数格点之外的概率质量为零。`poisson_dist` 与 `chi2_dist` 分别是 `poisson` 和 `chi_squared` 的别名。对于退化为单点的伯努利分布，两个端点的分位数均为该点。`NormalDist` 与 `Distribution::Normal` 共用密度、分布函数和分位数内核。

`num_descriptive_quantiles`、`num_stats_percentile`、`num_iqr` 与 `num_robust_iqr` 使用 Hyndman–Fan 第 7 类插值。对排序后的样本，从零开始计数，在索引 `(n - 1) * p / 100` 处插值得到第 `p` 百分位数。样本 `[1, 2]` 的第 25、75 百分位数分别为 1.25 与 1.75，四分位距为 0.5。`num_robust_quantiles` 接受全部九种 Hyndman–Fan 定义，`num_robust_weighted_quantiles` 反演加权经验 CDF。每个批次共享一个有序样本，按查询顺序返回结果并保留样本单位。`num_robust_ecdf_batch` 要求样本与查询同量纲并返回概率。

`bootstrap_ci` 返回百分位区间，`bootstrap_basic_ci` 以观测样本统计量为中心反射百分位边界。两者都使用带种子的重采样流，并为有限归一化数据返回上下界。中位数、MAD 与 IQR 路径在当前 worker 上求值大批量并复用重采样存储。Aevia 在 `Rssn_Numeric` 中公开这两个操作。

`num_descriptive_histogram` 由样本导出均匀边界，`num_descriptive_histogram_edges` 接受以样本单位表示的严格递增有限边界，使不同数据集共用同一组分箱。两者都把内部边界计入上方分箱，并把最高边界计入最后分箱。显式边界操作要求每个观测都落在给定范围内。分箱数适中的大样本使用私有计数器，在任何 worker 数下合并为相同的整数计数。

`num_stats_ext_adjust_p_bh`、`num_stats_ext_adjust_p_by` 与 `num_stats_ext_adjust_p_holm` 按原顺序调整无量纲 p 值。Benjamini–Hochberg 在独立或正回归相依下控制错误发现率；Benjamini–Yekutieli 允许任意相依；Holm 控制族错误率。

`num_native_online_covariance_push_batch` 接受与累加器同量纲的行主序观测矩阵。它只在整批成功后才提交，并以固定顺序合并大型分片，与 worker 数无关。`num_native_online_covariance_correlation` 返回无量纲 Pearson 相关矩阵，任一列恒定或观测少于两个时返回 `None`。`num_distributions_multivariate_normal_log_pdfs` 为所有查询行只分解一次协方差，要求数据归一化到公共无量纲参考量。

`num_survival_kaplan_meier(time, event, confidence)` 返回事件时间、处于风险与事件计数、概率、Greenwood 方差以及对数对数置信界。时间张量可带物理量纲。`num_survival_median(curve)` 返回曲线首次降到一半或以下的时间，从未降到时返回空 option。

`num_survival_fit_cox(time, event, covariates, ties, max_iterations, tolerance)` 在无量纲协变量行上拟合无截距的偏似然。删失观测保留在其所在时间的风险集中。ties 使用 `"breslow"` 或 `"efron"`。拟合记录包含系数与收敛诊断，可传给 `num_survival_predict_cox(fit, covariates)` 得到相对风险。预测要求列顺序与数量与设计一致。

## 几何、网格与 CAD

`num_meshgen_delaunay_2d_incremental(points)` 接受 3 到 4096 个互异平面点，返回带零基顶点索引的逆时针三角形。坐标张量使用同一公共量纲。`num_meshgen_triangle_areas(points, triangles)` 与 `num_meshgen_tetra_volumes(points, tetrahedra)` 按单元顺序给出面积与体积，单位为坐标单位的平方与立方。越界顶点索引产生定义域错误，退化单元度量为零。`num_meshgen_min_angle_deg` 报告最小角度（度）。`num_meshgen_boundary_faces` 保留恰好属于一个四面体的面并保持其绕向；正向四面体给出外向面。

`num_cad_mesh_new` 在三个独立的三列张量中接受带量纲笛卡尔顶点与零基精确三角形索引。网格查询共享缓存的边关联摘要。有符号体积量纲为 `Length³`，要求封闭且绕向一致的曲面。焊接与修复接受长度容差，返回新网格并报告改动内容。

`num_cad_mesh_boolean` 以 `union`、`difference` 或 `intersection` 组合两个连通、外向绕向的凸壳，返回新的带量纲网格。空交集返回空网格，不支持的几何或耗尽的工作限制返回错误。Aevia 中使用同名三种操作的 `Rssn_Cad.mesh_boolean`。

STL 操作接受并返回内存中的 ASCII 文本或字节张量。请传入文件中一个坐标单位代表的长度（正值）。读入的模型可能在不同三角形间重复顶点，检查拓扑前应先焊接。每个句柄用 `num_native_release` 释放。

`num_cad_step_read_text` 读取带 `LINE` 直边的有界平面 STEP 实体，返回网格句柄张量。STEP 中声明的长度单位转换为米，无单位坐标按米解释。

## 图、网格与偏微分方程

`kernels::graph::Graph` 存储有向弧，包括自环与平行弧。`Graph::from_edges` 校验一批边并在插入前为每个邻接表预留空间。无向加权图用每条边两条等权弧表示。

| 操作 | 契约 |
|---|---|
| Dijkstra | 非负权重下的单源最短路径 |
| Bellman–Ford | 含负权重的单源最短路径，拒绝从源可达的负环 |
| DAG 最短路径 | 有向无环图上的线性时间单源最短路径，支持负权重 |
| Floyd–Warshall | 行主序全对最短路径；矩阵对角为负表示负环 |
| 拓扑排序、强连通与弱连通分量 | 忽略边权重。强分量标签按拓扑顺序，弱分量标签取各分量中最小顶点。符号 SCC 算子共享迭代式强连通遍历。 |
| 多源 BFS 与凝聚图 | BFS 报告最近的源跳数，不可达顶点无距离。凝聚图返回按拓扑编号的强连通分量及其去重边。 |
| 割点与桥 | 每条无向边一个端点对，保留平行边。返回割顶点与桥端点。 |
| Prim 最小生成森林 | 保留由对称弧表示的无向输入的所有分量与孤立顶点 |
| PageRank | 每条出弧单独计数，悬垂质量均匀重分配 |
| Dinic 最大流与最小割 | 使用有限非负容量与互异端点。返回流量值与最小割源侧的布尔掩码。 |

`num_native_graph_*` 句柄保留边权重的物理量纲。批量构造接受两列端点矩阵与一阶权重张量。路径记录以相干边单位返回 `distances`，以可选前驱索引返回 `previous`；不可达距离为正无穷。最大流以相干容量单位返回 `value` 与无量纲 `source_side` 掩码。原生加权图最多 256 个顶点与 65,536 条弧，最大流调用进一步限制 `V² E` 不超过五千万。可调用名称与类型化模式请查阅清单。

`solve_transport_sampled_nd` 保留初始状态、按请求步长间隔的快照，以及落在间隔之间的最终状态。其类型化适配器 `num_grid_dimensional_solve_transport_sampled_nd` 把保留的快照数与推进全部步所需的工作量分开计数。

符号热传导、波动、Laplace 与泊松方程每个族使用一个算子。问题本身决定空间维数，兼容别名包括 `_1d`、`_2d` 与 `_3d`。`heat_fd`、`wave_fd`、`poisson_fd` 与 `advect_fd` 等有限差分族在单位盒上由输入形状推断空间秩。边界感知变体接受 Dirichlet 或 Neumann 面。纯 Neumann 泊松方程检查源项与外向通量相容性并返回零均值结果。直线法辅助函数针对一维网格；具体方法支持的边界条件请查阅其说明。

对正半径的圆盘或球，`pde_poisson_integral(g, radius, dimension)` 把角向边界数据延拓到内部。常数数据原样返回，单一整数频率的圆盘正弦或余弦化简为闭式。一般数据使用定积分，其绑定变量与数据中的参数互异。

`sim::dimensional` 使用 x 最快的扁平场，轴为 `[nx]`、`[nx, ny]` 或 `[nx, ny, nz]`。共享输运路径支持平流、扩散及其组合，泊松路径提供松弛与多重网格。其他求解器包括波动、Euler、几何场与场景专属仿真驱动。场景维数、场布局与方法选项属于运行时场景目录。验证对照解析解、维数约化、对称性、收敛阶或守恒律，使用 `tests/sim/dimension_coverage.rs` 与 `tests/kernels/dimension_coverage.rs`。

定步与自适应标量有限体积求解器对四种格式共用相同的重构与通量求值。它们在步间复用工作缓冲区，并保持回调求值按单元顺序进行。自适应求解器在固定网格上控制时间误差。经典 Lax–Friedrichs 的数值黏性依赖时间步长，可能需要更宽松的容差。参见 `tests/fvm_facade_reuse.rs` 与 `tests/pde_adaptive.rs`。

## 验证索引

| 领域 | 代表性测试 |
|---|---|
| 稠密线性代数、矩阵函数与零空间 | `tests/math_linear_algebra.rs`、`tests/kernels/dense.rs` |
| 复函数与实数尾项 | `tests/math_special_complex.rs`、`tests/math_special_edges.rs`、`kernels::fresnel` 回归 |
| 素性、因子、模根、离散对数与广义同余 | `tests/math_number_theory.rs`、`tests/symbolic_modular_exact.rs` |
| 统计、求积、插值与反问题 | `tests/math_numeric_edges.rs`、`tests/math_robustness.rs`、`tests/kernels/robust.rs` |
| 批量分位数、p 值调整、协方差与正态密度 | `tests/statistics_batch.rs`、`tests/native_discrete.rs`、`tests/source_policy_math.rs` |
| ABI 定义域、形状与工作预算行为 | `tests/abi_fuzz.rs`、`tests/analysis_native.rs`、`tests/source_policy_math.rs` |
| 积分、极限、求和、级数与符号求解 | `tests/math_symbolic_classics.rs`、`tests/symbolic_battery.rs` |
| Gosper 反差分与位移因子阶 | `src/rules/calculus/gosper.rs`、`tests/symbolic_gosper.rs` |
| 有限和递推拟合与留出检验 | `src/rules/calculus/recurrence.rs` |
| 直接 Taylor 与 Laurent 复合 | `src/rules/calculus/powerseries.rs`、`tests/symbolic_power_series.rs` |
| 复根分支与整数周期 | `src/rules/complex/branches.rs`、`tests/symbolic_complex_branches.rs` |
| 复球、矩形 `Cball` 与任意精度 `MpComplex` | `src/kernels/complex_ball.rs`、`src/kernels/ball.rs`、`src/kernels/mp/complex.rs`、`src/kernels/mp/special_complex.rs`、`tests/complex_ball_and_mp.rs`、`tests/complex_interval_ball.rs` |
| 复坐标、Riemann 曲面、Wirtinger 与调和共轭 | `src/kernels/complex_coords.rs`、`src/rules/complex/riemann.rs`、`src/rules/complex/analysis.rs`、`tests/complex_coords_branches_diff.rs` |
| 全矩阵复特殊函数（`f64`、`MpComplex`、`ComplexBall`） | `src/kernels/special_complex.rs`、`src/kernels/special_complex_ext/`、`tests/complex_special_matrix.rs` |
| 特殊围道、路径形变、Laurent/Padé/Borel、全纯 ODE 与最速下降 | `src/kernels/contour_deform.rs`、`src/kernels/analytic_continuation.rs`、`src/kernels/steepest_descent.rs`、`tests/complex_contours_asymptotics.rs` |
| 经验证的复根隔离、辐角原理、Rouché 与一维同伦 | `src/kernels/complex_roots.rs`、`src/rules/solve/complex_roots.rs`、`tests/complex_roots_conformal_univalent.rs` |
| 共形映射、Schwarz–Christoffel、Szegő/Bergman 核与单叶理论 | `src/kernels/conformal.rs`、`src/kernels/univalent.rs`、`src/rules/complex/conformal.rs`、`tests/complex_roots_conformal_univalent.rs` |
| 复积分变换、Riemann–Hilbert 与复 Risch–Bronstein | `src/kernels/complex_transforms.rs`、`src/kernels/riemann_hilbert.rs`、`src/rules/complex/transforms.rs`、`tests/complex_transforms_rh_risch.rs` |
| 复动力系统、Böttcher/Koenigs、外射线与 Newton 盆 | `src/kernels/complex_dynamics.rs`、`src/rules/complex/dynamics.rs`、`tests/complex_dynamics.rs` |
| 有限群同构见证与自同构 | `src/rules/discrete/group_theory.rs`、`tests/symbolic_group_isomorphisms.rs` |
| 表现群与 Todd–Coxeter 作用 | `src/rules/discrete/perm_groups.rs`、`tests/symbolic_presented_groups.rs` |
| 并行 Cayley 表构造 | `src/rules/discrete/perm_groups.rs`、`tests/symbolic_cayley_tables.rs` |
| F4 对调度与精确矩阵预备 | `src/rules/poly/f4.rs`、`tests/symbolic_groebner_f4.rs` |
| F5 签名约化、资源限制与系数域 | `src/rules/poly/f5.rs`、`tests/f4_f5.rs` |
| 精确部分分式与重复分母幂 | `src/rules/poly/apart.rs`、`tests/math_symbolic_classics.rs` |
| 精确实根索引与隔离 | `src/rules/poly/rootof.rs`、`tests/symbolic_rootof_order.rs` |
| 精确有理与含参结式 | `src/rules/poly/univariate.rs`、`src/rules/poly/algebra.rs`、`tests/symbolic_resultant.rs` |
| 实代数域的精确范数 | `src/rules/solve/qe_alg.rs`、`src/rules/solve/qe_field.rs` |
| 有理无平方因子分解及其类型化符号参数 | `src/rules/poly/algebra.rs`、`tests/symbolic_square_free_factors.rs` |
| 六次与七次 Galois 预解式及根标号 | `src/rules/poly/galois_high.rs`、`src/rules/solve/mod.rs` |
| 不动点 Newton 精化与符号 Gröbner 默认值 | `src/rules/poly/galois.rs`、`src/rules/poly/mod.rs`、`tests/f4_f5.rs` |
| 精确与采样符号断言验证，含单侧极限 | `tests/symbolic_verify_residual.rs`、`tests/symbolic_verify_limit.rs` |
| 有理微分算子复合与本征环分解 | `src/rules/ode/ore.rs`、`tests/symbolic_ode_ore.rs` |
| 形式 ODE 截断与 Borel–Padé 求值 | `src/rules/ode/formal.rs`、`tests/symbolic_formal_ode.rs` |
| Borel–Padé 阶选择与 Stokes 中位数 | `src/rules/ode/resum.rs`、`tests/symbolic_borel_stokes.rs` |
| Frobenius 报告与共轭分支选择 | `src/rules/ode/frobenius.rs`、`tests/symbolic_frobenius_embeddings.rs` |
| 共享符号多项式展开与精确指数限制 | `tests/symbolic_poly_repr.rs` |
| 科学布局与不变量 | `tests/native_*.rs`、`tests/dimensioned_coverage.rs` |
| 信号分析、FIR 重采样、有向图遍历 | `tests/numerical_signal_graph.rs` |
| 实张量 FFT、余弦与正弦变换、Hilbert、zoom FFT、相干性、小波包、平稳小波、重叠保留卷积与数字滤波 | `tests/signal_transforms.rs` |
| 加权路径、最小割、图同构与原生图模式 | `tests/kernels/graph.rs`、`tests/native_discrete.rs` |
| 低秩逼近与插值系数量纲 | `src/kernels/lowrank.rs`、`tests/native_linear.rs` |
| 优化、控制、时间序列、生存分析、MCMC、网格、CAD 与任意精度 | `src/kernels/{convex,milp,glm,timeseries,survival,mcmc,control,meshgen,cad,mp}/` 中的单元测试 |

符号测试集区分精确值检查与在符号模式下保持未解析的文档化请求。请以具体测试作为其期望行为的依据。数值答案还取决于精度、条件数与适用的误差阈值。

### 使用会话回调的自适应积分

以下三个入口依次接受参数向量、整数向量 `[max_evaluations]`、正参考尺度 D 和 E、
回调预算和被积函数。容差作用于归一化坐标。积分值和绝对误差指标的量纲为 D × E。
存在初始估计时，耗尽数值预算会返回未收敛标志。耗尽宿主回调预算会报 `BudgetExceeded`。

- `num_analysis_quadrature_integrate_hp_scaled` 接受
  `[a,b,abs_tol,rel_tol]`，回调参数为标量 x。
- `num_analysis_quadrature_integrate_hp_breakpoints_scaled` 在上述参数末尾追加递增的
  内部断点。回调第二个参数为整数，−1 表示左极限，+1 表示右极限，0 表示区间内部值。
- `num_analysis_quadrature_cubature_smolyak_scaled` 接受
  `[abs_tol,rel_tol,...lower,...upper]`，向回调传入坐标向量。
  D 为各坐标尺度之积，E 为被积函数尺度。

Rust 调用方可以用对应的 `_par` 函数和满足 `Sync` 的被积函数并发计算独立节点。
会话回调按顺序执行。

### 标量求根与分布端点

`solve_root_newton` 接受精确零点。其余情况下，最后一步的步长和更新后的残差都必须在指定容差内。自动求根 `solve_root` 在回退到二分法后还会检查残差，因为变号区间可能跨越极点。直接调用 `solve_root_bisection` 时仍按区间契约处理，耗尽迭代预算后可能返回剩余区间的中点。

连续分布的 `pdf` 在有限端点采用从支撑集内部趋近时的单侧极限。例如，`a = 1/2`、`1`、`3/2` 时，`pdf(gamma_dist(a,3),0)` 分别给出 `oo`、`3`、`0`。贝塔分布的两个端点也遵循这一规则。
