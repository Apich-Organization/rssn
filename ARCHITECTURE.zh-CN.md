# RSSN 实现参考

[English](ARCHITECTURE.md) | [简体中文](ARCHITECTURE.zh-CN.md)

[系统架构手册](https://aevia.apich.org/architecture/03-rssn-engine?lang=zh)介绍了 Aevia 上下文中的 RSSN 与注册表设计；本文档记录内核内部实现细节。

**rssn** 围绕一个核心理念构建：**所有符号运算都是恒等变换**。`diff(f, x)`、`solve(eq, x)` 等算子在带有等价类（e-graph）的哈希驻留 DAG 上由规则集重写，再由提取器按目标*阶段*（闭式或数值）选出最优等价项。

非恒等计算（时间步进、离散场、粒子系统）位于 `sim`，与符号侧共享 `kernels` 中的纯数值算法。

```
 Rust 用户 ────────► api ──────────────────────────────────┐
 C / C++ / Python ► ffi（基于 api + sim 的 C ABI）─────────┤
 宿主、插件 ───────► kernel（动态调用 ABI、清单）──────────┤
                                                          │ 请求项 + 目标阶段
               ┌──────────────────────────────────────────▼───┐
               │ graph：哈希驻留 DAG + 等价类                  │  算子注册表、模式、
               │ 分层调度器 · 提取 · 量纲推导                   │  事实、数值区间球
               └───────┬──────────────────────────┬───────────┘
            重写 + 内核 │                          │ 数值证据
               ┌───────▼───────┐   ┌──────────────▼─┐   ┌──────────────┐
               │ rules/<domain>│──▶│ kernels/<area> │   │ sim/（数据，  │
               │ （恒等式）     │   │ （纯数值算法）  │   │  非符号项）   │
               └───────────────┘   └────────────────┘   └──────────────┘
                      io/（解析、LaTeX、Typst、排版、绘图）· backend/（编译、JIT）
                      dim/（单位、物理常数、单位制 — graph::dim 的门面）
```

## 会话内的数值适配器

数值注册表为每个适配器发布 Rust 源码路径和类型签名。Taylor 计划、带证书的延拓路径等可复用对象由会话句柄持有。回调层恢复归一化估计值的物理单位，并独立于求解器预算记录宿主调用次数。并行积分要求 Rust 被积函数实现 `Sync`。

Python、Julia、R 和 C++ 生成器共用同一份清单。本地 JSON 快照与各语言封装同步刷新。检查模式比对封装，不会写入工作区。

## 模块结构

| 模块 | 职责 |
|---|---|
| `graph` | 与具体数学领域无关的等价图引擎：`store`（哈希驻留节点、并查集等价类、字面量折叠）、`op`（开放算子注册表，含 `HEAVY`/`OPAQUE_ON_APPLY`/`COMMUTATIVE` 标志、代价与绑定器）、`pattern`/`subst`、`rule`（`RuleSet`、`Installer`）、`schedule`（Reduce → Normalize → Explore 分层不动点调度，带预算与禁用机制）、`window`（局部树窗口搜索）、`extract`（`ClosedForm`、`SizeCost`）、`facts`（假设与符号/整数性分析）、`eval`（区间球求值）、`soundness` 及 `dim*`（量纲类型层）。 |
| `rules` | 每个数学领域对应一个 `RuleSet`；`rules::standard()` 安装全部标准规则集。 |
| `kernels` | 基于 `f64`、切片与 `ndarray` 的纯数值算法：求积、ODE/SDE/PDE（`pde.rs`、`pde/three.rs`）、特殊函数、线性代数（稠密/CSR/BSR、Krylov、特征值）、FFT、优化（`kernels::optimize`）、有限域、图论、同调、李代数、`convex`（LP/QP/SOCP/SDP）、`milp`、`glm`、`timeseries`、`survival`、`mcmc`、`control`、`meshgen`（2D/3D Delaunay）、`cad`（STL/STEP、BSP CSG）、`interpolate` 与 `mp`（任意精度）。Checked API 记录输入校验规则；底层构造器（如 `csr_from_triplets`）在越界时可能 panic（[docs/NUMERICS.zh.md](docs/NUMERICS.zh.md)）。 |
| `api` | `Session`、`Term<'s>`（重载运算符的 `Copy` 句柄）、`Config`、`Answer`、`ComputeError`、`api::cache` 及 `api::value`（`call_value`、`call_key`、`call_ho`、`fork`/`merge`、插件注册）。 |
| `kernel` | 嵌入表面：签名/类型语言、动态 `Value` ABI、`CallCtx`/`OpError`、插件与回调、`KernelManifest`、`bincode-next` 编解码及 `kernel::cdylib`（`plugin-cdylib`）（[docs/KERNEL.zh.md](docs/KERNEL.zh.md)）。 |
| `dim` | 公开量纲与单位层（`UnitDef`、`UnitRegistry`、CODATA 常数、自然/普朗克/原子/几何单位制），重导出 `graph::dim` 类型。 |
| `io` | 可往返文本、LaTeX、Typst、Unicode 排版、绘图、`.npy`（`npy`）、`io::frame`（`DataFrame`、CSV、JSON）、`io::parquet`（v1/v2 页、嵌套列表/映射、Snappy/gzip/Zstd/LZ4）、`io::hdf5`（superblock 0/2/3、分形堆、v2 B 树、分块过滤）与 `io::netcdf`（CDF-1/2/5）。编解码器将文件长度与偏移视为不可信输入，出错返回 `Err` 而非 panic。 |
| `backend` | `Backend` trait 将闭式编译为 `Interpreter`、SSA 磁带 IR 或 Cranelift JIT（`jit`）。`backend::device` 提供类型化内核 IR、CPU 设备、wgpu（`gpu.rs`，`ds.rs` 提供双单精度 `f64` 模拟）、WGSL/GLSL/OpenCL/CUDA/Metal 代码生成、启动融合（`plan.rs`）与数组程序（[docs/BACKENDS.zh.md](docs/BACKENDS.zh.md)）。 |
| `sim` | 时间步进、场与粒子：FDM/FEM/FVM/BEM、CFD、MD、SPH、谱方法、多重网格、`fem_triangles`、`gas_dynamics`、`integrators`、Ising 及 `sim::dimensional`（`[nx]`/`[nx, ny]`/`[nx, ny, nz]` 内核）。`sim::scenario::run(name, json)` 为统一入口，`sim::schema::catalog()` 描述所有仿真场景。 |
| `ffi` | 覆盖 `api`、`kernel::manifest` 与 `sim::scenario` 的精简 C ABI；由 cbindgen 生成 `rssn.h`/`rssn.hpp`（`bazel run //:refresh_headers`；[docs/BUILDING.zh.md](docs/BUILDING.zh.md)）。 |
| `prelude`、`constant` | `use rssn::prelude::*` 常用重导出；构建元数据与数学常数。 |

### 规则集

标准会话共享已安装的规则模板与当前单位注册表修订版的不可变清单，同时各自持有独立的项图、原生对象存储与答案缓存。`rules::standard()` 安装：

- **核心代数与分析**：`arith`、`elementary`、`calculus`、`poly`、`solve`、`ode`、`linalg`、`sparse_symbolic`（模行列式、Dixon 提升、Wiedemann）、`holonomic`（D-有限方程与恒等式）、`geometry`、`complex`、`number_theory`、`combinatorics`、`logic`、`special`、`stats`、`transforms`。
- **数值算子**（`src/rules/numeric/` 子模块）：`bridge.rs`、`decomp.rs`、`functions.rs`、`ode.rs`、`resample.rs`、`solvers.rs`、`special.rs`、`transform.rs`、`conic.rs`、`milp.rs`、`glm.rs`、`timeseries.rs`、`control.rs`、`survival.rs`、`mcmc.rs`、`mesh.rs`、`mp.rs`（[docs/NUMERICS.zh.md](docs/NUMERICS.zh.md)），以及生成的动态 ABI 族（`numerical_vector`、`numerical_stats`、`numerical_special`、`numerical_matrix`）、`numerical_callback`（[docs/NUMERICS.zh.md](docs/NUMERICS.zh.md#回调驱动求解器)）与 `sde`。
- **应用数学与物理**：`variational`、`pde`、`functional`、`physics`、`physics_quantum`、`optimize`、`verify`。
- **离散与抽象代数**：`discrete`（图、有限群与置换群、同调、编码、密码）、`rewriting`（Knuth–Bendix）、`lie`、`lie_structure`、`geometric_algebra`。
- **单位与工具**：`units`、`radicals`、`cse`。

每个规则集包含**算子**、带守卫的**重写规则**、**定义**、**内核**（返回 `Equal`、`Pinned`、`Approx` 或 `Pass`）及算子**属性**（量纲规则、签名、后端降级、积分表）。

数论内核采用两层设计：`u64` 字长快速路径（`kernels::modular` Montgomery/Barrett/NTT）与同一 `Domain` 接口下的通用精确路径，二者相互进行差分测试。重型算法（Risch–Bronstein/Risch–Norman、Hermite 归约、Meijer G、Gosper、Zassenhaus/Kronecker 分解、Gröbner/F4/F5/FGLM/CAD、ODE/PDE 求解器、二次筛、Schreier–Sims/Todd–Coxeter、`kernels::permgroup`）均作为内核实现并将结果以等式写回等价图。多项式二次筛将每个模根调度到下一次命中的 32 KiB 分块。对数评分和精确试除复用同一等差数列。每个多项式的完整关系和部分关系计数汇总所有分块，包括末尾不足一块的区间。

## 阶段

- **`Target::Symbolic`**：使用 `ClosedForm` 提取（不允许残留重算子）；若无闭式，返回最小尺寸项并标记 `reduced = false`。
- **`Target::Numeric { tolerance }`**：对最优项求值，失败时回退至内核生成的数值证据（区间球）。近似数值不会作为精确项混入等价图。

## 会话、隔离与并发

每次 `Session::compute` 克隆规则配置模板图、导入请求、在克隆上运行引擎，并仅将答案导回会话。`Session` 为单线程（内部使用 `RefCell`）；跨线程请使用 `Session::fork` / `Session::merge`，语言绑定使用 `TermRef`（`Copy + Send + Sync`）。

- **缓存（`api::cache`、`CachePolicy`）**：答案按请求节点、模板及影响结果的 `Config` 指纹记忆化（超时运行不缓存）。可选**引理（Lemmas）**缓存重型子请求的闭式。注册插件或单位会清空两张表。
- **批处理（`Session::compute_all`）**：入口处快照命中与引理，在工作线程克隆上并行执行未命中项（每个 Rayon worker 最多保留 2 个私有任务），按输入顺序导入答案。`execution` 遵循 `RAYON_NUM_THREADS`；`kernels::reuse` 池化有界 FFT 计划与临时缓冲区。
- **增量匹配与索引**：等价类记录 `Graph::touched` 纪元，深度 `d` 重写与窗口遍历跳过未变更子图（`RSSN_FULL_SEARCH=1` 可关闭）。`Engine` 构建一次 `TierIndex`，按需构建算子索引，并按图修订号记忆化 `Graph::facts`、`looks_reduced` 与失败窗口单元。当交换运算窗口至少有 16 个操作数时，含重复变量的二元重写规则可在回溯前排除不可能的匹配。匹配器按来源操作数索引候选绑定，也考虑末尾变量吸收多个子项的情形。指纹冲突只会让更多候选进入精确匹配。
- **并行分层与性能剖析**：`Engine::apply_tier` 在 512 个候选节点以上并行搜索重写批次，并按确定性顺序串行提交。两阶段内核（`Kernel::two_phase`）并行执行 `PreparedWork` 后按节点顺序提交。设置 `RSSN_PROFILE_RULES=1` 开启逐规则计时统计（`graph::profile`、`examples/engine_timing.rs`）。
- **取消机制**：运行在达到不动点、预算上限或协作式 `rssn::cancellation` 检查点时终止。

## 作用域推导与积分判定

[作用域推理指南](docs/SYMBOLIC_REASONING.zh.md)介绍公共入口。[递归积分设计](docs/RECURSIVE_INTEGRATION.zh.md)记录各精确求解器和证书适用的数学模型。

`deduction::Context` 保存精确实数前提、标量定义域和分析声明。旧 `Config::assume` 入口将有来源的声明添加到同一上下文。独立检查器重建有界命题搜索的分支覆盖，检查分析声明之间的蕴含关系，并逐分支重放算术与定义域证书。`Session` 把上下文装入请求的私有图，并纳入答案缓存键。等价图先展开影响作用域的定义，再为遮蔽外层符号的绑定变量分配独立标识。微分、Taylor 展开等算子声明各自需要改变的坐标。求解保留定义域声明，并将逐点前提投影到独立坐标上。

`Session::compute_with_support` 将选定结果追溯到具体源项。检查器记录推导实际采用的前提和原始语法所需的有限实输入。回放沿受检等式、对应的同余关系及已提交的窗口改写取出依赖。分支和盒域前提由引入它们的定理实例消解。证据链不足的结果携带完整请求作用域。

`ScopedPattern` 检查模式捕获项能引用哪些绑定位置。符号 `exact_ite` 的各分支将语法项导入独立的图，并在对应前提下求解。提取只将带守卫的分支传回外层图，分支内的等价关系留在原作用域。惰性分支的选择器在同余合并和提取中保留原始语法。`ite` 以 binary64 运算求值选择器，`exact_ite` 在精确实数模型中判断命题，`guarded` 在命题未知时使用原式。固定区间的积分号下求导与级数逐项积分规则分别与 `Session::explain_integral_interchange` 和 `Session::explain_series_interchange` 共用匹配器与定理检查器。级数检查依据连续性、一致几何控制和端点包含证书。

组合式被积函数的正则性证书保留具体表达式，按词法位置抽象变化的坐标，并在盒域上检查每个部分定义的运算。调度器只把原始语法和经过独立验证的派生项交给这条证明路径。内建算子的分析性质随实现登记。固定区间的积分号下求导需要一个包含当前参数点的开邻域。逐点前提可以证明当前点属于该邻域，被积函数的正则性则在整个邻域内单独检查。带几何因子的级数可以使用在两个坐标上连续且一致有界的系数项，例如紧积分区间上的 `sin(k*t)/(1+t^2)`。交错级数检查公比的绝对值，出现负指数时还要求公比非零。两个定积分的边界独立且原始被积函数在紧矩形上连续时，可以交换积分次序。若乘积的因子按坐标分离，图还可以生成两个一元积分的乘积。组合定理的诊断会给出缺失的定义域或正则性前提。

LIR 前端可以声明一条指令需要的 binary64 值类别。后端根据生成的控制流检查该要求，包括传给汇合块的实参。值类别区分 ±1 两侧的有限区间、端点、带符号的零、无穷与 NaN，因此能根据分支比较证明反函数的开区间和闭区间定义域。布尔前提绑定到比较时的值，寄存器重新赋值后不会继承旧前提。循环回边后的检查从未受限制的寄存器值重新开始。前提无法验证时，前端可以保留运行时检查。

数值求值只访问选中的分支。`guarded` 化简项在当前绑定能精确确认守卫时选用候选表达式，其余情况由调度器和求值器使用原项。守卫中的有限 binary64 绑定按精确有理数处理。

`Installer::scoped_theorem` 注册高阶绑定模式、候选模板和可选条件，供预算限制下的搜索使用。注册阶段校验模式结构，每次应用时无捕获地实例化，再用可独立检查的精确实数、代入或同余证据推出等式。搜索可以尝试同一等价类中代价较低且顶层算子匹配的代表项，并重放到原操作数的已证路径。积分换序等解析定理在各自检查器重放后也提供这种路径。普通重写的依赖记录单独保留。Aevia 通过 `verified = true` 的字面 `@rule` 声明发布同一类定理模式。

### CERG–TPK 融合架构（默认计算图原生接入）

同余修复在每轮并行查询时冻结分区，并在下一轮前用更细的证明分区索引同级节点间的同余依据。结果所需前提和认证等级仍由回放器确定。结合交换律匹配器先过滤操作数单射，并按路径确定的共享变量联接候选，再求解嵌套目标。[不变量与复杂度](docs/CONGRUENCE.zh.md)

自动证明与演绎内核已直接融入 `Session::compute` 的默认饱和化闭环中：

```mermaid
flowchart LR
    Graph["Graph (等价图 + Prop 共图)"] -->|"Facts::derive_facts + SOS + Gram"| Facts["按修订号缓存的 Facts"]
    Facts -->|"schedule::propagate_props"| CoGraph["Prop True/False 共图"]
    Ctx["deduction::Context + DecisionCache"] -->|"exact_condition / decide_predicate"| CoGraph
    CoGraph -->|"try_case_merge"| Cond["Conditional 内核 (exact_ite / guarded)"]
    CoGraph -->|"解锁条件重写"| Rules["条件规则 (abs, sqrt, atan, ln)"]
    Ctx -->|"DifferentiateIntegral / Schwarz / LimitIntegral"| Interchange["默认微积分换序内核"]
    Interchange -->|"Judgment::from_operator_commutativity"| TPK["证明轨迹 DAG (propose_judgment)"]
    Rules -->|"PolySignChecker (SOS/CAD) & ProofDiagnostic"| TPK
```

- **多项式 SOS 符号自动推断（`graph/deduction.rs`、`graph/facts.rs`）**：`Graph::derive_facts` 对已知实数叶子的有界多项式节点执行 对角与稀疏 Gram 平方和检查，并将 `POSITIVE`/`NONNEGATIVE`/`NEGATIVE`/`NONPOSITIVE` 结论按图修订号缓存，自动解锁 `abs`、`sqrt`、`atan`、`ln` 等条件规则。
- **共图传播与分支合并（`graph/schedule.rs`、`deduction/branch.rs`、`rules/logic.rs`）**：`propagate_props` 增量将 `deduction::Context` 判定同步到 `Prop` 共图，`Conditional` 内核优先通过 `try_case_merge` 折叠真假已决或两臂等价的 `exact_ite`/`guarded`。
- **默认微积分换序内核（`rules/calculus/interchange.rs`、`deduction/interchange_ext.rs`）**：`DifferentiateIntegral`（固定区间与广义积分 `ImproperLeibnizCertificate`）、`SchwarzSymmetry`（按字典序规范化混合偏导）与 `LimitIntegralInterchange`（MCT/DCT 控制/单调收敛）作为默认 `Tier::Reduce` 内核运行；其中 `SchwarzSymmetry` 与 `LimitIntegralInterchange` 实现 `CertifiedKernel` 并通过 `Installer::certified_kernel`（`CertifiedKernelBridge`）自动完成 `Judgment` 校验与证明轨迹记录。
- **统一 Risch–Trager–Bronstein 积分塔（`rules/calculus/risch/`、`trager/`）**：共享 `TowerCache`、小矩阵 `rref_small` 与 `modular_linear` Dixon 提升、`SpecialResidualRegistry` 以及 `Session::diagnose_integral` 诊断入口。

#### 证明依赖与并行提交

将等式证明所需的词法前提、域声明与实数输入记为集合 $S$。同一等式可以有多个不可比较的充分条件。用 $m$ 删除真超集，备选推导的和为 $m(A\cup B)$，合取推导的积为 $m(\{a\cup b:a\in A,b\in B\})$。因为 $a\subseteq b$ 推出 $a\cup c\subseteq b\cup c$，删去被支配的标签不会丢失更优延续。若两个子证明共享前提，分别取最短路径则未必最优。回放同余边时，只能使用在该边之前建立的子等式。缓存键包含端点、历史截点与剩余深度。受保护的坐标在搜索和回放时使用同一个向下封闭的前提过滤器。反链最坏可指数增长。耗尽搜索预算或取消时，该路径不能提供证明。

匹配阶段在只读图上按连续根节点分片。各分片仅提交完整根节点的结果与开销，协调线程按原顺序用剩余预算继续未完成的尾部。核查器对比源项、目标项、算子身份、参数与当前词法前提，再暂存合并理由。调度器提交等式时才发布证明边。证明 DAG 按对象身份去重，分批并行重放独立证书。积分声明单独交给原会话重放。自由命名的组合仅能汇总子证明，不能凭空给出标量命题。

匹配数量上限与计算预算的重试条件不同。退避后数量上限会提高，计算预算保持不变。符号图没有变化时，调度器直接前进到最早的重试轮次，保留逻辑轮次编号。如果所有等待重试的规则都在本轮耗尽计算预算，调度器报告迭代预算耗尽。更早的退避可能发生在图变化之前，因此仍需重试。数值传播按原轮次执行。

谓词判定缓存在每个上下文中按需分配，分为 8 个读写锁保护的分片，每片至多 16 项。路由哈希只缩小检索范围，命中必须比较完整命题。作用域投影、增加声明或保留新引理都会清除缓存。具体蕴含规则按结论反向索引，逐层并行搜索可证明的起点，并按注册顺序消解同层平局。回放需要起点证书和仍然有效的完整规则链。

对稀疏有理多项式，以正偶次项的平方根单项式构造基底 $z$。混合系数 $c_m$ 按对角元乘积分配至满足 $uv=m$ 的对称位置，并保持 $2\sum_{u<v}G_{uv}=c_m$。选取消元图的独立顶点作为对角块 $D$，其余各行并行计算 $C-BD^{-1}B^T$。常数坐标最后消去。只有经精确展开等于原多项式且各权重非负的平方和才能推出符号。候选基底不完备，失败时仍可尝试 CAD。

测度层处理有限个独立区间测度的乘积。`lebesgue_integral` 和 `counting_integral` 保留扩展实数语义，并区分连续坐标与整数坐标。Tonelli 需要联合 Borel 可测和非负性。带符号的 Fubini 由有限乘积上的有界性、已声明的绝对可积性，或可重放的绝对收敛比较证明。收敛检查覆盖有限核心、各轴尾部和受支持的反常积分有限奇异端点，可用精确有理多项式、指数或几何比较取得支配证据和有理尾界。一维积分和级数也可依据 Dirichlet 或 Abel 证书判定部分振荡情形。普通收敛、条件收敛、绝对发散和普通发散分别记录。 [Tao《测度论》§1.7.4](https://terrytao.wordpress.com/wp-content/uploads/2012/12/gsm-126-tao5-measure-book.pdf#page=218)

在某点应用形式微积分结果时，保留尚未求解的算子所使用的变化坐标。`evaluate_at` 绑定该坐标，直到内层运算可以求解。结果允许无捕获代入时，直接使用代入后的表达式。

`Session::analyze_integral` 和 `analyze_elementary_integral` 返回已验证原函数、精确部分约化、已证障碍或未判定结果。在已认证独立的有理原始扩张与有理函数指数扩张组成的塔中，正常留数约化和联立 Risch 微分方程可给出障碍证书。代数路径在支持的扩张上执行 Trager 约化并检查留数。常数留数用精确实根隔离表示复共轭对，并在有理基域上去除反正切表达式引入的伪分支跳跃。超出求解预算或遇到暂不支持的扩张时，保留已经验证的约化或返回未判定。[Bronstein](https://doi.org/10.1007/b138171) · [Trager](https://hdl.handle.net/1721.1/15391) · [Rioboo 反正切方法](https://www.csd.uwo.ca/~mmorenom/Publications/Symbolic-Numeric-Integration-of-Rational-Functions.pdf)

在代数系数域上，基底上的微分连接将一个指数模态转化为有理线性微分方程组。精确消耦以及有限处与无穷远处的极点界给出有理解空间的界，求解器把所得向量代回原始方程组检查。多项式求值节点在符号归一化、求导和数值求值中紧凑保留数域多项式和有理参数化代入。

代数系数域上的独立原始扩张也可位于指数层之下。当外层对数导数是该原始生成元的正次数多项式时，各指数模态使用有限正常处的 Hermite 约化和无穷远次数界，检查可解系数或确认障碍。

系数随变量变化的显式 `root_of` 可以在支持的曲线与分支上进入同一个微分商域。曲线具有 `A(y)*x + B(y) = 0` 形式的有理投影时，可在 `y` 坐标复用有理约化。其他受支持的曲线可从齐次微分连接的非零解取得对数候选，并在商域中验证。特殊函数路径利用精确换元、留数约化与 Kummer 矩处理部分指数和振荡相位。

对定义在 `Q` 上且留数为有理数的光滑超椭圆曲线，Trager 路径在正规化后的有限点和无穷远处构造留数除子。两个不同剩余特征的好约化给出消去 Jacobian 挠子群的倍数。精确的 Riemann–Roch 计算为倍乘后的除子构造对数参数，或证出相应空间为零维。即使除子是主除子，也要继续检查剩余微分是否形成初等可积性障碍。

相同的除子判定也用于受支持的、留数为有理数的光滑平面模型。证书携带规范化的定义方程、微分、选定的两个好约化以及零维空间证明。对 `root_of` 所指定的微分重放时，检查器直接核对这些数据，无需重新搜索素数或主除子倍数。

对有理超指数或一对复共轭的 Fourier 模态，障碍证书携带 `Q` 或 `Q(i)` 上的线性泛函。它消去极点界所确定的微分方程的每一列，并在右端取非零值。重放重建有理方程及其次界后，直接逐列验算该泛函。Aevia 的 RSSN 适配层使用会话内的表达式句柄重放同一证书。

## 嵌入：`kernel` 与 `dim`

宿主读取 `Session::manifest`（算子、签名、单位、常数与构建能力的确定性可哈希目录），并通过 `Session::call_value`、`call_key` 或 `call_ho` 调用算子。每个算子必须具备类型签名或 `DynamicReason`（`bazel run //:signature_audit`）。签名由测试轨迹（`signatures.witnessed.json`）与人工覆写（`signatures.overlay.json`）共同提供，`build.rs` 要求两者均存在。

`kernel` 与 `dim` 作为模块而非独立 crate 保留，因为二者共享表达式图、算子表与量纲竞技场，避免跨 crate 门面开销。详见 [docs/KERNEL.zh.md](docs/KERNEL.zh.md) 与 [docs/NUMERICS.zh.md](docs/NUMERICS.zh.md)。

## 诊断

当求值器拒绝参数时，引擎保留未归约调用项。`kernel::diag` 在不改变归约行为的前提下提供原因说明：

- 求值器调用 `diag::fail(kind, arg, ...)`（或 `rules::numeric::bridge` 辅助函数），仅在激活时向**线程局部收集器**写入 `Diag { op, arg, kind, message }`。
- `Session::apply_diag` 与 `Session::explain` 在调用线程的 `diag::capture` 下重放该调用。
- 表驱动数值算子（`rules::numeric::TABLES`）记录精确参数错误；重型算子通过 `diag::classify` 推导 `Arity`、`Shape`、`Symbolic` 或 `Unsupported`。`From<Diag> for OpError` 将诊断映射为 `OpError::HostDiagnostic`（`rssn.diag.<kind>`）。

## 任意精度

`graph::number::Number` 仅包含整数、有理数与 `f64`。任意精度作为值层能力位于 `kernels::mp`：

| 层 | 内容 |
|---|---|
| `kernels::mp::real` | `Real`（`mant * 2^exp`），在 `BigInt` 中精确计算并按 `Round` 模式单次舍入。 |
| `kernels::mp::funcs` | 初等与超越函数返回严谨的 `Ball` 区间包络，以及按需缓存的整数级数常数（`pi`、`e`、`ln 2`、`sqrt 2`、黄金比例）。 |
| `kernels::mp::decimal` | 精确十进制输入输出；仅当区间两端点舍入一致时输出数字。 |

`rules::numeric::mp`（`mp_eval`、`mp_ball`、`mp_to_float` 等）在项图中以**十进制字符串字面量**传递数值，使高精度值可直接参与哈希驻留与缓存而无需改动 `Value` 或引擎。`mp_eval` 采用 Ziv 策略提升精度（上限 `MAX_BITS` 约 9,800 位十进制数字，指数上限 `2^18`）。

## 量纲

`graph::dim` 为标量项推导精确有理数或有理函数指数的物理量纲（`x^n`、`x^(a+b)`、`x^(1/n)`），并通过合一求解未知符号与多态插件签名（`dim_signature`）。每个标准算子必须绑定 `DimRule`。`Advisory` 模式在 `Answer::diagnostics` 中报告冲突；`DimensionMode::Strict` 抛出 `ComputeError::Dimension`；`Config::bypass_dimension_checks` 可显式跳过检查（[docs/DIMENSIONS.zh.md](docs/DIMENSIONS.zh.md)）。

## 编译求值与 JIT

`backend::current()` 按 `backend::with_backend` → `backend::set_default` → `Interpreter` 顺序解析后端。

- **Tape IR（`backend::tape`）**：将项降级为 SSA 磁带（常量折叠、死代码消除、结构哈希），支持 `f64`、对偶数（`tape::autodiff` 反向微分与 Hessian-向量积）与外向舍入区间。`Tape::eval_columns` 按最多 256 行分块求值。
- **Cranelift JIT（`backend::jit`，`jit` 特性）**：将磁带编译为 `fn(inputs, params, out)` 并按结构哈希与清单/目标键缓存；`TieredBackend` 先解释执行并在后台编译。`unsafe` 仅限于 `abi` 与两处调用点。
- **LIR（`backend::lir`、`backend::lir_jit`）**：带控制流的类型化寄存器机，服务于原生行循环、`device::native` 及 Aevia `@jit` 函数（[docs/BACKENDS.zh.md](docs/BACKENDS.zh.md)）。
- **调用方**：数值积分、无穷级数、`odeint`、`nminimize`、`chebyshev_approx`/`rational_approx`、数值求解器与 `Term::compile`。

## C 接口

`src/ffi`（`term.rs`、`compute.rs`、`manifest.rs`）提供基于句柄与 JSON/`bincode-next` 的 C ABI（会话内 `uint32_t` 项句柄、`rssn_term_apply`、`rssn_compute*`、`rssn_manifest_*`、`rssn_sim_run`）。在 `ffi` 配置下，受保护入口会捕获展开的 panic 并返回 `RSSN_STATUS_PANIC`。详见 `examples/c/smoke.c` 与 [docs/BUILDING.zh.md](docs/BUILDING.zh.md)。

## 扩展 rssn

- **新增算子或领域**：通过 `Config::with` 或 `Session::with_rules` 添加 `RuleSet`，并附带 `DimRule` 与 `Signature`（或 `DynamicReason`）。
- **外部插件**：通过 `Session::register` 或 `plugin-cdylib` 动态库加载（[docs/KERNEL.zh.md](docs/KERNEL.zh.md)）。
- **积分表 / 降级 / 后端**：扩展 `rules::calculus::IntegralTable`、附加 `backend::Lowering` 或实现 `backend::Backend`。

## 代码检查策略

`src/lib.rs` 拒绝 `clippy::all`、`pedantic`、`nursery`、`unwrap_used`、`expect_used`、`indexing_slicing`、`arithmetic_side_effects`、`single_call_fn` 与 `missing_docs`，并对科学计算常见模式保留带说明的豁免（`suboptimal_flops`、`cast_precision_loss`、`many_single_char_names`、`similar_names`、`tuple_array_conversions`、`needless_range_loop`、`unreadable_literal`、`excessive_precision`、`while_float` 及基础类型转换 lint）。局部 `#[allow]` 须附原因注释。

## 测试

- **单元测试与正确性验证**：各模块单元测试、`graph::soundness`（`no_standard_rewrite_is_refuted`）、`graph::proptests` 与 `graph::dim` 覆盖率扫描。
- **集成测试（`tests/`）**：`tests/kernels.rs`、`tests/sim.rs`、`tests/dimensions*.rs` 与 `tests/coverage_*.rs`（`coverage_algebra`、`coverage_api_complex`、`coverage_numeric_a`、`coverage_numeric_b`）。`src/backend/device/tests.rs` 中的 GPU 测试需启用 `--features gpu-wgpu` 与真实适配器。
- **生成绑定与基准**：`bazel test //:generated_sources_check_test //:contracts_test`（[tools/rssn-api-gen/README.zh-CN.md](tools/rssn-api-gen/README.zh-CN.md)）、`bazel run //:benchmark -- engine`。快速过滤运行见[构建指南](docs/BUILDING.zh.md)。

## 延伸阅读

| 文档 | 主题 |
|---|---|
| [README.zh-CN.md](README.zh-CN.md) | 特性与快速开始 |
| [docs/KERNEL.zh.md](docs/KERNEL.zh.md) | 嵌入内核：清单、动态 ABI、插件与单位 |
| [docs/DIMENSIONS.zh.md](docs/DIMENSIONS.zh.md) | 量纲代数、推导与嵌入 API |
| [docs/BACKENDS.zh.md](docs/BACKENDS.zh.md) | 执行后端、设备、GPU 精度与仿真加速 |
| [docs/NUMERICS.zh.md](docs/NUMERICS.zh.md) | 数值算子、回调驱动求解器与各领域约定 |
| [docs/BUILDING.zh.md](docs/BUILDING.zh.md) | 工具链、构建目标、产物、发布与基准测试 |
| [CONTRIBUTING.zh-CN.md](CONTRIBUTING.zh-CN.md) | 开发流程与检查项 |
