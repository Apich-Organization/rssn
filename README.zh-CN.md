# RSSN · Rust 科学计算库

[English](README.md) | [简体中文](README.zh-CN.md)

[![Crates.io](https://img.shields.io/crates/v/rssn.svg)](https://crates.io/crates/rssn)
[![Docs.rs](https://docs.rs/rssn/badge.svg)](https://docs.rs/rssn)
[![Discord Server](https://img.shields.io/discord/1459399539403522074.svg?label=Discord&logo=discord&color=blue)](https://discord.gg/D5e2czMTT9)
[![Zulip Chat](https://img.shields.io/badge/chat-on%20Zulip-5e7ce2?logo=zulip&logoColor=white)](https://apich.zulipchat.com/)
[![License](https://img.shields.io/crates/l/rssn)](https://opensource.org/license/apache-2.0)
[![Scc Count Badge Code](https://sloc.xyz/github/Apich-Organization/rssn/?category=code)](https://github.com/Apich-Organization/rssn/)
[![DOI](https://zenodo.org/badge/DOI/10.6084/m9.figshare.31044715.svg)](https://doi.org/10.6084/m9.figshare.31044715)
[![OpenSSF Best Practices](https://www.bestpractices.dev/projects/17314/badge)](https://www.bestpractices.dev/projects/17314)
[![OpenSSF Scorecard](https://api.scorecard.dev/projects/github.com/Apich-Organization/rssn/badge)](https://securityscorecards.dev/viewer/?uri=github.com/Apich-Organization/rssn)

RSSN 集成了符号表达式引擎、数值内核与物理仿真。一个 Rust 会话可以对公式求导、代入数值，也可以编译表达式以供反复求值。Python、Julia、C++ 和 R 通过同一套原生库执行计算。[语言绑定指南](bindings/README.zh-CN.md)

[数值回调指南](docs/NUMERICS.zh.md#使用会话回调的自适应积分) 介绍单侧积分和稀疏网格积分。[绑定契约](bindings/api/CONTRACT.zh-CN.md) 说明了各语言接口的更新方式。

## 同一导数的两种结果

RSSN 0.3.0 需要 Rust 1.100 或更高版本。在已有 Cargo 项目中运行 `cargo add rssn@0.3.0` 即可添加依赖。要先试用本地发布分支，可改用 `cargo add --path ../rssn`。将下面的代码保存为 `src/main.rs`，运行 `cargo run`。

```rust
use rssn::api::*;

fn main() -> Result<(), ComputeError> {
    let s = Session::new();
    let x = s.sym("x");
    let request = diff(sin(x) * cos(x), x);

    let formula = s.compute(request, &Config::new())?;
    assert_eq!(formula.term.to_string(), "cos(2*x)");

    let at_zero = Config::new().numeric(1e-12).bind("x", 0.0);
    assert_eq!(s.compute(request, &at_zero)?.value, Some(1.0));
    Ok(())
}
```

## 可核查的符号积分判定

`Session::compute` 可在混合微分域上积分 `x*exp(atan(x))/(1+x^2)^(3/2)`。Rust 调用方可通过 `Session::analyze_integral` 获取经核查的原函数、精确余项，或带可重放证书的作用域障碍。同一会话也为条件重写和测度换序提供词法前提。[示例与支持范围](docs/SYMBOLIC_REASONING.zh.md)

符号积分支持一部分 Airy、Bessel 与多对数函数的乘积。Rust 数值内核还提供自适应 hp 求积、Smolyak 稀疏网格、4–20 阶外推及 Parareal 时间并行。[数值接口与误差条件](docs/NUMERICS.zh.md)

[多元因式分解](docs/MULTIFACTOR.zh.md)使用仿射截线绕开过大的混合进制次数盒。Rust 内核还支持[连续同伦路径证书与回路群](docs/HOMOTOPY_TUBES.zh.md)及[隐式张量的 TT-cross 采样](docs/TT_CROSS.zh.md)。

## 自动化证明与可核查算子交换

RSSN 在 `Session::compute` 中将条件 E-图（`CERG`）与可信证明内核（`TPK`）融合：多项式平方和（`PolySign`）自动解锁条件重写，`CertifiedKernelBridge` 在内核中核查 Schwarz 混合偏导对称、控制/单调收敛及反常 Leibniz 交换证书，并在分支细化后于 E-图上自动合并等价条件分支。

```rust
use std::sync::Arc;
use rssn::api::*;
use rssn::deduction::{Context, Predicate};

let ctx = Context::default()
    .with_real("x")
    .with_real("y")
    .assuming_predicate(Predicate::Custom {
        name: Arc::from("C2Binary"),
        args: vec![Arc::from("K")],
    });
let s = Session::new();
let cfg = Config::new().with_deduction(ctx);

// 在 compute() 中依据 C2(K) 自动应用 Schwarz 对称性消去混合偏导差。
let expr = s.parse("diff(diff(K(x, y), y), x) - diff(diff(K(x, y), x), y)").unwrap();
assert_eq!(s.compute(expr, &cfg).unwrap().term.to_string().trim(), "0");
```

[可运行 Rust 示例](examples/automated_proving_and_interchange.rs) · [架构文档](ARCHITECTURE.zh-CN.md) · [符号推理指南](docs/SYMBOLIC_REASONING.zh.md)

## 高属曲线上的精确积分与不可初等积分证明

`Session::reduce_abelian` 对 $D(z)=1$、$D(t)=y$、$y^2=q(t)$、$D(y)=q'(t)/2$ 定义的微分域做约化，其中 $q$ 是次数至少为三、系数为有理数的无平方因子多项式。它以精确有理数运算返回 $F=D(G)+R$。$R=0$ 证明存在域内原函数。若 $R$ 的多项式部分次数超过论文给出的界，则可证明不存在初等原函数。

测试在属 5 和属 20 的曲线上从含普通极点与分歧极点的被积式恢复原函数。向属 20 算例加入 $(z-1)t^{38}$ 后，算法返回这一精确余项，并证明不可初等积分。CI 用 SymPy 独立求导并验证恒等式。[Rust 测试](tests/abelian_reduction.rs) · [SymPy 验证器](tests/abelian_oracle.py) · [定理 25 与推论 26](https://arxiv.org/html/2602.06873v1)

## 对二维振荡相位求积分

RSSN 的 Rust 接口 `kernels::oscillatory::levin_2d` 支持矩形区域上的复振幅积分。它沿一个坐标方向把切比雪夫配点拆为小系统，自适应积分两条边上的贡献，并按需细分矩形。相位回调提供弧度值和两个偏导数。

| 测试 | 实测结果 |
|---|---|
| 内部鞍点，$[-1,1]^2$ 上的 $e^{4096 ixy}$ | 与 $4\operatorname{Si}(4096)/4096$ 的绝对误差为 $6.34\times10^{-15}$。 |
| 光滑耦合相位，角频率 2048 | Levin 耗时 **0.35 毫秒**，张量 Gauss–Legendre 耗时 **20.2 毫秒**。两者的绝对误差均小于 $2\times10^{-15}$。 |

基准使用每轴 12 个切比雪夫配点，Gauss 节点与权重提前生成。耗时为 Core Ultra 7 258V 上 9 次单线程运行的中位数，使用 Rust 1.100 和 `opt-level=1`。在鞍点算例及角频率为 128 的耦合相位算例上，Gauss–Legendre 更快。[回归和基准测试](tests/levin_2d.rs) · [Chen 等人论文第 5 节](https://arxiv.org/abs/2506.02424)

## 用 12 个节点计算高频振荡积分

在 $1 \le x \le 2$ 上，$e^{i\,100000x^2}$ 的相位约转过 47,746 圈。Levin 配点法用相位及其导数预先求出一组权重。本例只需在 12 个节点上计算每个新振幅 $f(x)$，就能复用这些权重。左图给出累计的相位圈数，右图标出两种振幅在相同节点上的采样值。

![累计相位圈数与两种振幅在 12 个节点上的采样值](docs/figures/levin-nodes.png)

两个积分都能独立校验。代换 $u=x^2$ 后，只需求 $e^{iwu}$ 与 $u e^{iwu}$ 在 $[1,4]$ 上的积分，两者都有初等原函数。

```rust
use rssn::kernels::oscillatory::LevinPlan;

let w = 100_000.0_f64;
let plan = LevinPlan::new(&|x| x * x, &|x| 2.0 * x, 1.0, 2.0, w, 12).unwrap();
let first = plan.integrate(&|x| 2.0 * x).unwrap();
let cubic = plan.integrate(&|x| 2.0 * x.powi(3)).unwrap();

let (s1, c1) = w.sin_cos();
let (s4, c4) = (4.0 * w).sin_cos();
let first_re = (s4 - s1) / w;
let first_im = (c1 - c4) / w;
let cubic_re = (4.0 * s4 - s1) / w + (c4 - c1) / w.powi(2);
let cubic_im = (c1 - 4.0 * c4) / w + (s4 - s1) / w.powi(2);
assert!((first.re - first_re).hypot(first.im - first_im) < 1e-17);
assert!((cubic.re - cubic_re).hypot(cubic.im - cubic_im) < 1e-17);
```

固定节点法适用于光滑振幅以及区间内没有驻点的高频相位。这里分别用解析值校验两个复数积分，要求绝对误差小于 $10^{-17}$。[Levin 积分测试](tests/levin_plan.rs)

建立计划时，相位函数调用了 2 次，相位导函数调用了 12 次。随后每算一个积分，只调用振幅函数 12 次。在一次双精度浮点实测中，以前述公式为参照，$2x$ 的复数绝对误差在该精度下为零，$2x^3$ 的误差为 $1.37 \times 10^{-20}$。

## 在割线两侧求值矩阵跳跃问题

矩阵 Riemann–Hilbert 求值器把 Gauss–Legendre 配点所表示的多项式与柯西核一起积分。整张矩阵共用一组 Legendre 矩；当求值点贴近配点时，直接计算可去奇点的稳定形式。原样复用已有回调预算和可移植解记录。

对上三角跳跃 $G_{01}(t)=1-t^2$，使用 16 个配点，在 `z = iy` 的两侧取 48 个求值点，$|y|$ 从 $10^{-8}$ 到 $3$ 按对数间距变化。以闭式积分为准，最大误差从 $3.61\times10^{-4}$ 降至 $3.90\times10^{-16}$。回归另覆盖配点、端点附近和远场。[矩阵回归](tests/riemann_hilbert_matrix_abi.rs) · [谱法柯西积分](https://epubs.siam.org/doi/10.1137/1.9781611974201.ch6)

## 构建非扭结三次样条

对 $n$ 个节点，非扭结三次样条现在使用带主元选取的带状求解器，构建时间与存储量均随节点数线性增长。下表使用 Rust `CubicSpline` 接口，令 $t$ 在 $[0,1]$ 上等距，取 $x=t+t^2$ 为节点，并以 $y=1+x(0.5+x(2-x))$ 为参照。每种规模下，所有子区间中点处的最大绝对误差均不超过 $8.89 \times 10^{-16}$。[三次多项式重现测试](tests/interp_shape_preserving.rs)

| 节点数 | 4,097 | 8,193 | 16,385 | 32,769 | 65,537 |
|---|---:|---:|---:|---:|---:|
| 构建时间中位数（毫秒） | 0.510 | 1.075 | 2.050 | 3.929 | 8.092 |

每个中位数来自 9 次构建，输入数组在计时前准备。测试环境为 Intel Core Ultra 7 258V、Windows 11、Rust 1.100.0，优化级别为 `opt-level=1`。

## 从求和式推导递推关系

只给 RSSN 提供被求和项 $\binom{n}{k}^3$，Zeilberger 算子就会返回二阶递推关系及其有理望远镜证书。示例从 $F_0=1$、$F_1=2$ 出发，得到 $F_{20}=20\,836\,827\,035\,351\,596$，并对 $F_2$ 到 $F_{20}$ 逐项做独立的精确求和验证。[可运行的 Rust 示例](examples/creative_telescoping.rs) · [Zeilberger 原论文](https://sites.math.rutgers.edu/~zeilberg/mamarim/mamarimhtml/fast.html)

## 追踪强场中的带电粒子

洛伦兹解析推进可在指定的观察者时间同时求出粒子的位置和动量，支持恒定电磁场，包括两个场不变量均为零的交叉场。使用中点场采样时，同一推进器也可对平滑变化的给定场做二阶追踪。[可运行示例](examples/relativistic_particle.rs) · [解析推进方法论文](https://arxiv.org/abs/1910.04591)

在示例的零不变量场中，一步推进到观察者时间 93⅓ 秒，结果在浮点精度内吻合闭式解。让独立的观察者时间 RK4 计算逐次将步数加倍，到 8,192 步时才首次达到同一端点误差目标 $10^{-8}$。在 Core Ultra 7 258V 上采用 Rust 1.100、`opt-level=2` 单线程运行，两者耗时中位数分别为 **0.44 微秒**和 **512 微秒**。[精度与基准](tests/relativistic_particle.rs)

## 模拟物理场与粒子

显式热扩散、输运、波动与 FDTD 求解器可将推进中的场保留在选定的 GPU 上。CPU 在适用时使用向量化的差分模板与粒子内核。在 i5-7300U 上用四个工作线程将 `513 × 511` 热扩散网格推进 32 步，AVX2 耗时从 **35.87 毫秒**降到 **6.90 毫秒**，结果完全一致。另一组单线程基准中，1,024 个粒子的三维直接 N-body 场计算从 **6.66 毫秒**降到 **1.90 毫秒**，保留了每个目标的求和顺序。[求解器覆盖和回退条件](docs/BACKENDS.zh.md#仿真加速)

## 更多计算路径

| 任务 | 入口 |
|---|---|
| 在给定假设下化简、积分或解方程 | [符号微积分示例](examples/symbolic_calculus.rs)与[等价图架构](ARCHITECTURE.zh-CN.md) |
| 校验物理量纲、精确换算单位 | [单位与量纲示例](examples/units_and_dimensions.rs) |
| 拟合三次样条并求积分 | `kernels::approx::CubicSpline` 支持自然、固定端点导数和非扭结（not-a-knot）边界，三种边界的构造时间与空间均随节点数线性增长。[参考测试](tests/interp_shape_preserving.rs) |
| 编译公式并反复求值 | [编译表达式示例](examples/compile_expression.rs)与[执行后端](docs/BACKENDS.zh.md) |
| 模拟物理场并导出结果 | [仿真后处理示例](examples/sim_postprocess_vis.rs)涵盖 HDF5、VTK 和图像输出。 |
| 从数值求解器调用宿主语言的函数 | [Python、Julia、C++ 与 R 示例](bindings/examples/README.zh-CN.md) |

默认构建包含 Cranelift 即时编译器、NumPy 文件支持与 wgpu 设备后端。最小 Rust 构建可使用 `--no-default-features`。在源码目录运行 `bazel run //:example -- quickstart` 可体验计算 API，运行 `bazel test //:bindings_test` 可验证四种语言的绑定。[构建指南](docs/BUILDING.zh.md) · [示例索引](examples/README.zh-CN.md) · [数值算法覆盖与限制](docs/NUMERICS.zh.md)

[文档](docs/README.zh.md) · [预印本与复现指南](preprint/README.md) · [API 参考](https://docs.rs/rssn) · [变更记录](CHANGELOG.zh-CN.md) · [参与贡献](CONTRIBUTING.zh-CN.md) · [安全策略](SECURITY.zh-CN.md) · [行为准则](CODE_OF_CONDUCT.md) · [Apache 2.0 许可证](LICENSE) · [第三方归属](ATTRIBUTIONS.md)
