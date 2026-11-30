# 数学覆盖与输入约定

[English](MATH_COVERAGE.md) · [内核嵌入](KERNEL.zh.md)

按数学适用范围、数据表示和误差契约选择算法。运行时清单列出当前构建所公开的算子。Rust 函数和动态算子可以使用不同接口调用同一实现。

## 数值输入

受检查的 ABI 对无效形状和不受支持的定义域返回错误或算子规定的 IEEE 值。覆盖空张量、形状和数据长度不一致、非有限数值以及超出范围的控制参数。底层 Rust 访问器要求索引有效，宿主回调遵循自身 Rust panic 契约。

| 领域 | 输入和结果约定 |
|---|---|
| 稠密线性代数 | 受检查的接口区分非有限数据、形状不匹配和奇异分解。`Lu::solve_into` 复用大小精确匹配的输出存储，要求右端项有限。秩亏问题可选 `pinv`、`lstsq_svd`、`null_space` 或 `orth`，并按问题设定奇异值阈值。 |
| 矩阵函数 | 对称矩阵的 `sqrtm`、`logm` 和 `powm_psd` 使用谱分解，对角矩阵直接逐项计算。半正定矩阵即使奇异，也可以求平方根和正指数幂。对称矩阵的对数和负指数幂要求特征值均为正。一般实矩阵使用 Denman–Beavers 或逆缩放平方方法。 |
| 统计 | 各样本统计和检验遵循各自的缺失值与空样本约定。`percentile` 接收 `[0,100]` 内的百分位。生存函数可保留极小尾概率，避免从一减去已被舍入到一的 CDF。加权经验统计要求有限的非负权重和正的总权重，零权重不计质量。 |
| 实数与复数特殊函数 | 极点与分支切口采用对应函数规定的值。无效数值可能产生 NaN。复 `ln_gamma` 使用解析分支，Lambert W 接收分支索引，复 Bessel J 和 I 接收实阶。菲涅耳和复误差函数在浮点范围边缘使用缩放尾项。`bessel_i0e` 消去实数修正 Bessel I₀ 的主导指数因子，Kaiser 窗使用该形式保持归一化有限。 |
| 精确整数算法 | 64 位模运算使用更宽的精确中间整数。`is_prime` 对 `u64` 是确定性的，因式分解采用 Pollard–Brent。`checked_lcm` 报告溢出。离散对数先去除公因子，再在互素情形采用大步小步法，其表空间可能与约化模数的平方根成正比。符号规则集提供任意精度算法。 |
| 数值求积 | 可积端点奇点适合双曲正切–双曲正弦求积。自适应 Gauss–Kronrod 提供误差估计，`integrate_gk_breakpoints` 可在已知内部间断点或奇点分段。提供相位导数时，可用 `levin_adaptive` 处理振荡积分。Simpson 和 Romberg 有工作量上限。 |
| ODE、SDE 和求根 | 求解器有各自的求值或步数限制，并返回类型化错误。刚性常微分方程可用隐式方法。SDE 可用漂移隐式方法，并须选择匹配的噪声结构和 Itô 或 Stratonovich 约定。Brent 需要两端异号或某端点恰为根。容差和诊断见具体签名。 |

## 振荡积分与符号积分

| 输入 | 方法与结果 |
|---|---|
| 同一区间、相位与频率下的多组振幅 | `LevinPlan` 预先计算并复用权重，可传入振幅函数或按节点排序的样本。慢变相位使用 Gauss–Legendre 求积。`levin_adaptive` 从八个节点起，比较至少两次求积。它要求有限正容差，允许的最大节点数至少为九。 [一维测试](../tests/levin_plan.rs) |
| 有向矩形上的光滑复振幅和光滑相位 | Rust `levin_2d` 的相位回调提供相位角和两个偏导数。算法沿坐标线求解，结合边界求积与矩形细分，支持含驻点的不可分离相位。返回的误差由细分结果估算。[二维测试](../tests/levin_2d.rs) |
| 关于 $z$ 的多项式，系数属于 $\mathbb{Q}(t,y)$，满足 $y^2=q(t)$ | Rust `Session::reduce_abelian` 给出 $F=D(G)+R$，其中 $D(z)=1$、$D(t)=y$、$D(y)=q'(t)/2$，$q$ 是次数至少为三的无重因子有理系数多项式。`Exact` 证明 $G$ 是原函数，`NonElementary` 证明不存在初等原函数，`NoRationalPrimitive` 排除域内有理原函数，仍可能存在初等扩张中的原函数。[符号测试](../tests/abelian_reduction.rs) |

## 结构化及精确算法

| 领域 | 选择方法与输入约定 |
|---|---|
| 精确多项式 | `root_of(k, c0, …, cn)` 从零编号。有理系数多项式的互异实根排在非实根之前。`resultant` 和 `discriminant` 的系数必须与消去变量无关。 [源码或测试](../tests/symbolic_rootof_order.rs) |
| 整数同余 | `crt_general` 接受正模数下相容的同余式，模数可以不互素。它返回最小非负剩余和模数的最小公倍数。 [源码或测试](../tests/math_number_theory.rs) |
| 精确稀疏矩阵 | 符号稀疏矩阵保留逻辑形状，并精确合并重复条目。精确消元可计算秩，也可用于指定域上的模线性代数。 [源码或测试](../tests/sparse_exact_elimination.rs) |
| 常微分方程末态 | `ode::solve_fixed_final` 使用与完整轨迹求解器相同的 Euler、Heun 或经典 RK4 步进，仅保留末态。 [源码或测试](../src/kernels/ode.rs) |
| 有限元 | `PreparedTriangles` 在多个扩散–反应问题间复用 P1/P2 三角网格的几何与求积数据。原生计算计划和问题须使用同一物理参照系。 [源码或测试](../tests/fem_triangles_prepared.rs) |
| Poisson 方程 | `PreparedCartesianPoisson` 可在均匀正方形网格上复用可分离的 Q1 刚度谱。 [源码或测试](../tests/cartesian_poisson_prepared.rs) |
| 波传播 | `SchrodingerPlan2D` 对不同初始波函数复用势、带符号的时间步长及动能相位。 [源码或测试](../tests/schrodinger_prepared.rs) |
| 三次插值 | `CubicSpline` 支持自然、固定端点导数和非扭结三种边界条件。构建成本随严格递增的节点数线性增长，超出网格后沿邻近端段的三次多项式外推。 [源码或测试](../tests/interp_shape_preserving.rs) |

特殊函数输入接近极端范围时，可按所需结果选择以下接口。

- `hyp2f1_cplx` 对收敛的正实参数计算 Gauss 超几何函数在 1 处的值，避免 Gamma 中间量溢出。[NIST DLMF §15.4.20](https://dlmf.nist.gov/15.4.E20)
- `ln_bessel_k` 返回实阶第二类修正 Bessel 函数的对数。积分围绕峰值平移并缩放，原值上溢或下溢时仍可求得对数。[NIST DLMF §10.32.9](https://dlmf.nist.gov/10.32.E9)
- 精确 Chebyshev 函数按次数做二进制倍增，并保留周期点的有理值。`chebyshev_tu_mod` 同时计算两类函数的余数，支持完整的 `u64` 次数和模数范围。[NIST DLMF §18.5](https://dlmf.nist.gov/18.5)

## 信号处理

- `DwtPlan` 为等长信号的单层小波变换保留滤波器和边界布局。Rust 正逆变换支持调用方缓冲区，清单适配器在两个频带中保留样本量纲。

- `kernels::signal` 使用可复用的 FFT 计划实现正交归一的 DCT-II、DST-II 及其逆变换。既有的 `signal::fft` 和 `signal::ifft`、FFT 卷积与 `kernels::fft` 共用计划和工作缓冲区。多维实 FFT 在计算其余各轴前利用 Hermitian 对称性缩减一轴。规模较大的独立 FFT 批次和 STFT 帧可并行计算，结果顺序固定。
- `welch_psd` 对完整加窗帧取平均，得到单边功率谱密度，窗口可以重叠。`welch_cross_spectrum` 还计算 `conj(X) * Y` 的互谱密度和幅值平方相干度。任一信号在某个频点功率为零时，该频点的相干度为零。`inverse_stft` 用完整的短时傅里叶频谱重建各帧覆盖的区间，某个样本缺少非零窗口贡献时返回错误。`upfirdn` 在重采样时应用给定的 FIR 系数，无需生成上采样信号。
- 带类型的 `num_signal_welch_psd` 和 `num_signal_welch_cross_spectrum` 为各返回字段记录各自的量纲。频率沿用采样率单位，谱密度按单位频率计，相干度无量纲。
- 大规模 Welch 计算按固定的帧数分块，并按块顺序合并频谱。`num_signal_autocovariance` 先将样本中心化，再把各延迟的结果除以总样本数。`num_signal_autocorrelation` 用零延迟自协方差归一化，`num_signal_partial_autocorrelation` 使用 Yule–Walker 方程。三者均返回延迟 `0..=max_lag`。自协方差的量纲为样本量纲的平方，两种相关系数均无量纲。
- `analytic_signal`、`hilbert` 和 `analytic_envelope` 使用周期边界。`zoom_fft` 通过线性调频卷积计算等间隔频点，频率单位为每输入样本的周期数。中等规模的变换只要输入长度、频点数和频率步长相同，就可以复用卷积计划，起始频率可以不同。带类型的 `num_signal_zoom_fft` 算子接收和返回复数向量。
- `kernels::wavelets::wavelet_packet` 对低频和高频分支继续分解，得到等宽的叶子频带，每个低频子带排列在相应高频子带之前。`inverse_wavelet_packet` 从叶子矩阵重建信号。对长度相同的信号计算多个阶数的离散分数傅里叶变换时，`FrftPlan` 可以复用特征基。
- 一维实 FFT 共用奇偶长度处理和旋转因子。宽跨步轴通过连续缓冲区分批并行计算。`kernels::transforms` 在二次幂长度上保留原有标量基二 FFT 的舍入次序。
- `fftconv::convolve_overlap_save` 用独立的重叠保留块计算完整线性卷积。`OverlapSavePlan` 为多段信号复用滤波器频谱，并在变换前缩放极端振幅。原生批量算子接收带量纲的展平采样及零基行偏移，保留空行，结果量纲为采样与滤波系数的量纲乘积。`autocorrelate` 返回非负延迟的线性自相关，零延迟等于平方和。
- `firwin_lowpass` 和 `firwin_bandpass` 设计 Kaiser 窗 FIR，截止频率以 Nyquist 频率为 1。`frequency_response` 则使用每采样周期数（Nyquist 为 0.5）。`sos_filter` 接收二阶节系数，`resample_poly` 用居中的多相 FIR 完成有理倍率重采样。
- `swt` 和 `iswt` 提供周期平稳小波变换，各频带与输入等长，支持奇数长度。不同层级复用近似系数缓冲区，不同线程数保持相同的系数顺序。`wavelet_soft_threshold` 和 `wavelet_hard_threshold` 对细节频带去噪，阈值与样本量纲一致。

## 加权图

`kernels::graph::Graph` 存储有向边，支持自环和平行边。`Graph::from_edges` 先验证整批输入，并为每个邻接表预分配空间。无向加权图的每条边用两条权值相等、方向相反的有向边表示。

| 算法 | 输入与结果 |
|---|---|
| Dijkstra | 计算非负权图的单源最短路。 |
| Bellman–Ford | 支持带负权的单源最短路，拒绝从源点可达的负环。 |
| DAG 最短路 | 在有向无环图上以线性时间计算单源最短路，支持负权。 |
| Floyd–Warshall | 返回按行排列的全点对最短路矩阵。负对角元表明图中存在负环。 |
| 拓扑排序、强连通和弱连通分量 | 忽略边权。强连通分量按拓扑顺序编号，弱连通分量按各自的最小顶点编号。符号强连通分量算子复用同一迭代遍历。 |
| 多源 BFS 与缩点图 | BFS 返回到最近源点的最少边数，不可达顶点无距离。缩点图按拓扑顺序为强连通分量编号，并去除分量间的重复边。 |
| 割点与桥 | 每条无向边以一对端点表示，支持平行边。返回割点与桥的端点。 |
| Prim 最小生成森林 | 输入为以对称有向边表示的无向图，结果保留各分量及孤立顶点。 |
| PageRank | 平行边分别计入出度，出度为零的顶点将其权重均匀分配。 |
| Dinic 最大流与最小割 | 容量必须有限且非负，源点与汇点必须不同。返回流量值和最小割源侧顶点的布尔掩码。 |

`num_native_graph_*` 句柄保留边权的物理量纲。批量构造接收两列端点矩阵和一阶权值张量。路径记录的 `distances` 使用边权的一贯单位，`previous` 为可选的前驱顶点编号。不可达顶点的距离为正无穷。最大流的 `value` 使用容量的一贯单位，`source_side` 为无量纲掩码。原生加权图最多支持 256 个顶点和 65,536 条有向边，最大流还要求 `V² E` 不超过 5,000 万。可调用的算子名称及类型签名见清单。

## 低秩矩阵

`kernels::lowrank::interpolative_decomposition` 通过截断列主元 QR 分解，用原矩阵的部分列和无量纲系数矩阵近似输入矩阵。输入秩不足时，实际秩可能低于指定的上限。`num_linear_interpolative_decomposition` 接收原生矩阵句柄，返回所选列的索引以及按原始列顺序排列的插值系数。

## 空间维数与网格

`solve_transport_sampled_nd` 保留初态、指定步距上的快照以及未落在步距上的终态。其带类型的适配器 `num_grid_dimensional_solve_transport_sampled_nd` 分别限制保存的快照数和推进全部时间步的工作量。

热传导、波动、Laplace 和 Poisson 符号方程每个系列有一个算子。问题本身决定空间维数，并保留 `_1d`、`_2d` 和 `_3d` 兼容别名。`heat_fd`、`wave_fd`、`poisson_fd` 和 `advect_fd` 等有限差分算子从输入形状推导单位盒上的空间秩。边界版本允许 Dirichlet 和 Neumann 面。全 Neumann Poisson 检查源项与外向通量的相容性，返回零均值解。线方法的辅助接口用于一维网格，具体方法规定其支持的边界条件。

`pde_poisson_integral(g, radius, dimension)` 将角向边界数据延拓至正半径的圆盘或球体内部。常量边界数据保持原值，圆盘上单个整数频率的正弦或余弦有闭式解。一般数据用定积分表示，积分变量与数据中的参数分别绑定。

`sim::dimensional` 使用 x 轴变化最快的平坦字段，轴大小为 `[nx]`、`[nx, ny]` 或 `[nx, ny, nz]`。共享输运接口支持平流、扩散及两者组合。Poisson 版本提供松弛及多重网格。其他算法包括波动、Euler 方程、几何物理场及专用场景。场景清单描述空间维数、字段布局和方法选项。`tests/sim/dimension_coverage.rs` 和 `tests/kernels/dimension_coverage.rs` 使用解析解、低维退化、对称性、收敛阶或守恒律验证结果。

标量有限体积的定步长与自适应求解器对四种格式共用同一重构和通量计算，在各时间步之间复用工作缓冲区，并按原网格顺序调用回调。自适应求解器在固定网格上控制时间离散误差。经典 Lax–Friedrichs 格式的数值黏性依赖时间步长，因此可能需要放宽误差容限。参见 `tests/fvm_facade_reuse.rs` 和 `tests/pde_adaptive.rs`。

## 选择可调用接口

`rules::numeric` 下的字面项算子接收数字、列表和表示方法的符号。输入未求值或不满足前置条件时，可以保留为符号请求。可用 `Session::apply_diag` 查看所报告的拒绝原因。表达式算子覆盖稳健统计、傅里叶与小波变换、稀疏迭代、精确整数卷积、张量分解、采样函数、多项式求根和网格求解。接口中的索引从零计数。

类型化数值 ABI 还公开受检查的记录、张量和会话所属模型，支持复用 Cholesky、LU 与多重网格状态、张量列车代数、复数变换数据、受检查的同伦认证，以及具备专用求解控制的 ODE 和 SDE 对象。可从 `KernelManifest` 或 Aevia 的 `aevia rssn` 输出查询确切名称与签名。需要 Rust 回调或借用宿主存储的原生方法也可直接调用。[内核嵌入契约](KERNEL.zh.md) · [数值回调](NUMERICAL_CALLBACKS.zh.md)

## 统计

`num_descriptive_quantiles` 使用第 7 型插值。`num_robust_quantiles` 支持九种 Hyndman–Fan 定义，`num_robust_weighted_quantiles` 求加权经验分布函数的逆。每批查询共享排序后的样本，按查询顺序返回结果并保留样本量纲。`num_robust_ecdf_batch` 要求样本与查询量纲相同，返回概率。

`bootstrap_ci` 返回百分位置信区间。`bootstrap_basic_ci` 以原始样本的统计量为中心反射百分位边界。两者对有限且归一化的观测数据进行带种子的重采样，返回下界和上界。中位数、MAD 和 IQR 的大量重采样批次在当前工作线程之间并行计算，并复用重采样缓冲区。Aevia 的 `Rssn_Numeric` 提供这两个算子。

`num_descriptive_histogram` 根据样本生成等宽区间。`num_descriptive_histogram_edges` 接收有限、严格递增且与样本量纲一致的边界，可在不同数据集中使用同一组区间。内部边界计入右侧区间，最高边界计入最后一个区间。显式边界必须覆盖所有观测值。样本较大且区间数适中时，各工作线程分别计数再合并，最终整数计数与线程数无关。

`num_stats_ext_adjust_p_bh`、`num_stats_ext_adjust_p_by` 和 `num_stats_ext_adjust_p_holm` 按原顺序返回校正后的无量纲 p 值。Benjamini–Hochberg 在检验独立或零假设满足正回归依赖时控制错误发现率，Benjamini–Yekutieli 适用于任意依赖，Holm 控制族错误率。

`num_native_online_covariance_push_batch` 接收与累加器量纲相符的行主序观测矩阵。整个批次成功后才提交，并始终按固定顺序合并大型输入的分块。`num_native_online_covariance_correlation` 返回无量纲 Pearson 相关矩阵。任一列为常量或观测不足两条时，返回 `None`。`num_distributions_multivariate_normal_log_pdfs` 对所有查询行复用一次协方差分解，输入须按同一参考尺度归一化为无量纲值。

## 验证位置

| 领域 | 代表测试 |
|---|---|
| 稠密线性代数、矩阵函数与零空间 | `tests/math_linear_algebra.rs`、`tests/kernels/dense.rs` |
| 复函数与实函数尾部 | `tests/math_special_complex.rs`、`tests/math_special_edges.rs`、`kernels::fresnel` 的回归测试 |
| 素性、因子、模根、离散对数及广义同余方程组 | `tests/math_number_theory.rs`、`tests/symbolic_modular_exact.rs` |
| 统计、求积、插值与逆问题 | `tests/math_numeric_edges.rs`、`tests/math_robustness.rs`、`tests/kernels/robust.rs` |
| 批量分位数、p 值校正、协方差和正态密度 | `tests/statistics_batch.rs`、`tests/native_discrete.rs`、`tests/source_policy_math.rs` |
| ABI 定义域、形状及工作量控制 | `tests/abi_fuzz.rs`、`tests/analysis_native.rs`、`tests/source_policy_math.rs` |
| 积分、极限、求和、级数和符号求解 | `tests/math_symbolic_classics.rs`、`tests/symbolic_battery.rs` |
| Gosper 反差分与移位公因子搜索顺序 | `src/rules/calculus/gosper.rs`、`tests/symbolic_gosper.rs` |
| 有限和递推拟合与额外下标验证 | `src/rules/calculus/recurrence.rs` |
| 直接 Taylor 和 Laurent 级数组合 | `src/rules/calculus/powerseries.rs`、`tests/symbolic_power_series.rs` |
| 复数根的分支与整数周期 | `src/rules/complex/branches.rs`、`tests/symbolic_complex_branches.rs` |
| 复球、矩形复区间与任意精度复数算术 | `src/kernels/complex_ball.rs`、`src/kernels/ball.rs`、`src/kernels/mp/complex.rs`、`src/kernels/mp/special_complex.rs`、`tests/complex_ball_and_mp.rs` |
| 复坐标系、黎曼曲面拓扑、Wirtinger 导数与调和共轭 | `src/kernels/complex_coords.rs`、`src/rules/complex/riemann.rs`、`src/rules/complex/analysis.rs`、`tests/complex_coords_branches_diff.rs` |
| 全矩阵复特殊函数（`f64`、`MpComplex`、`ComplexBall`） | `src/kernels/special_complex.rs`、`src/kernels/special_complex_ext/`、`tests/complex_special_matrix.rs` |
| 特殊围道、自适应变形、Laurent/Padé/Borel、完整微分方程延拓与最速下降法 | `src/kernels/contour_deform.rs`、`src/kernels/analytic_continuation.rs`、`src/kernels/steepest_descent.rs`、`tests/complex_contours_asymptotics.rs` |
| 经验证的复根隔离、辐角原理、Rouché 定理与 1D 同伦延拓 | `src/kernels/complex_roots.rs`、`src/rules/solve/complex_roots.rs`、`tests/complex_roots_conformal_univalent.rs` |
| 共形映射、Schwarz–Christoffel、Szegő/Bergman 核与单叶函数理论 | `src/kernels/conformal.rs`、`src/kernels/univalent.rs`、`src/rules/complex/conformal.rs`、`tests/complex_roots_conformal_univalent.rs` |
| 复积分变换、Riemann–Hilbert 求解器与 Risch–Bronstein 复数域扩展 | `src/kernels/complex_transforms.rs`、`src/kernels/riemann_hilbert.rs`、`src/rules/complex/transforms.rs`、`tests/complex_transforms_rh_risch.rs` |
| 复动力系统、Böttcher/Koenigs 坐标、外部射线与 Newton 吸引盆 | `src/kernels/complex_dynamics.rs`、`src/rules/complex/dynamics.rs`、`tests/complex_dynamics.rs` |
| 有限群同构见证与自同构 | `src/rules/discrete/group_theory.rs`、`tests/symbolic_group_isomorphisms.rs` |
| 群呈示与 Todd–Coxeter 陪集作用 | `src/rules/discrete/perm_groups.rs`、`tests/symbolic_presented_groups.rs` |
| 并行构造 Cayley 表 | `src/rules/discrete/perm_groups.rs`、`tests/symbolic_cayley_tables.rs` |
| F4 临界对调度与精确矩阵准备 | `src/rules/poly/f4.rs`、`tests/symbolic_groebner_f4.rs` |
| F5 签名约化、资源上限与系数域 | `src/rules/poly/f5.rs`、`tests/f4_f5.rs` |
| 精确部分分式与重复分母幂 | `src/rules/poly/apart.rs`、`tests/math_symbolic_classics.rs` |
| 精确实根下标与隔离 | `src/rules/poly/rootof.rs`、`tests/symbolic_rootof_order.rs` |
| 精确有理与含参数的结式 | `src/rules/poly/univariate.rs`、`src/rules/poly/algebra.rs`、`tests/symbolic_resultant.rs` |
| 实代数域的精确范数 | `src/rules/solve/qe_alg.rs`、`src/rules/solve/qe_field.rs` |
| 有理无平方因子分解与符号参数类型 | `src/rules/poly/algebra.rs`、`tests/symbolic_square_free_factors.rs` |
| 六次和七次 Galois 预解式与根的标号 | `src/rules/poly/galois_high.rs`、`src/rules/solve/mod.rs` |
| 定点 Newton 根精化与符号 Gröbner 默认次序 | `src/rules/poly/galois.rs`、`src/rules/poly/mod.rs`、`tests/f4_f5.rs` |
| 符号结论验证的精确残差、数值采样和单侧极限 | `tests/symbolic_verify_residual.rs`、`tests/symbolic_verify_limit.rs` |
| 有理系数微分算子的复合与特征环分解 | `src/rules/ode/ore.rs`、`tests/symbolic_ode_ore.rs` |
| 常微分方程形式解的截断与 Borel–Padé 求值 | `src/rules/ode/formal.rs`、`tests/symbolic_formal_ode.rs` |
| Borel–Padé 阶数选择与 Stokes 中值 | `src/rules/ode/resum.rs`、`tests/symbolic_borel_stokes.rs` |
| Frobenius 展开报告与共轭分支选择 | `src/rules/ode/frobenius.rs`、`tests/symbolic_frobenius_embeddings.rs` |
| 共享子项的符号多项式展开与精确指数限制 | `tests/symbolic_poly_repr.rs` |
| 科学计算布局与不变量 | `tests/native_*.rs`、`tests/dimensioned_coverage.rs` |
| 信号分析、FIR 重采样与有向图遍历 | `tests/numerical_signal_graph.rs` |
| 实数张量 FFT、余弦与正弦变换、Hilbert 变换、局部 FFT、相干度、小波包、平稳小波、重叠保留卷积、数字滤波 | `tests/signal_transforms.rs` |
| 带权路径、最小割、图同构与原生图算子类型 | `tests/kernels/graph.rs`、`tests/native_discrete.rs` |
| 低秩近似及插值系数的量纲 | `src/kernels/lowrank.rs`、`tests/native_linear.rs` |

符号测试区分可检查的精确值与保持为符号请求的已记录样例。具体期望以测试用例为准。数值结果还受精度、条件数和相应误差阈值影响。
