# 参数积分的微分方程

[English](PERIODS.md)

Rust 模块 [`rules::holonomic::periods`](../src/rules/holonomic/periods/mod.rs) 为下列积分构造标量 Picard–Fuchs 算子或一阶 Gauss–Manin 系统。

$$
I_P(t)=\int_{\gamma(t)}P(x,t)W(x,t)\,dx,\qquad P\in\mathbb Q(t)[x].
$$

权重的两个对数偏导数须为有理函数。例如，可将有理函数的有理次幂和有理函数的指数相乘。同一个 `Plan` 可以处理不同的多项式振幅。所有多项式系数均按幂次升序排列。

## 在方程奇点展开椭圆积分

令 $W=[x(1-x)(1-tx)]^{-1/2}$，在 $0<t<1$ 上取正分支。两个端点都是可积分歧点。$t=0$ 时权重的积分为 $\pi$。归一化函数 $F=I_1/\pi$ 满足

$$
4t(t-1)F''+(8t-4)F'+F=0,\qquad
F(0)=1,\qquad
4(k+1)^2 f_{k+1}=(2k+1)^2 f_k.
$$

```rust
use num_rational::BigRational as Q;
use rssn::kernels::holonomic::RatFn;
use rssn::rules::holonomic::periods::{Contour, Error, Limits, Plan, Weight};

fn elliptic() -> Result<Vec<Q>, Error> {
    let limits = Limits::default();
    let one = RatFn::constant(Q::from_integer(1.into()));
    let t = RatFn::poly(vec![Q::from_integer(0.into()), Q::from_integer(1.into())]);
    let base = vec![RatFn::zero(), one.clone(), one.add(&t).neg(), t];
    let w = Weight::power(&base, &Q::new((-1).into(), 2.into()), limits)?;
    let plan = Plan::new(&w, limits)?;
    let contour = Contour::Path { from: RatFn::zero(), to: one.clone() };
    let p = vec![one];
    let germ = plan.euler_series(&p, 16)?;
    assert!(plan.verify(&p, &contour, &germ.certificate)?);
    assert!(plan.verify_euler(&p, 16, &germ)?);
    let system = plan.system(&contour)?;
    let row = plan.project(&p, &contour)?;
    assert_eq!(row.coordinates.len(), system.basis.len());
    Ok(germ.coefficients)
}
```

前四项系数为 $1,1/4,9/64,25/256$。恢复原积分时乘以 $\pi$。一般地，`euler_series` 只将**权重 W** 在零点的积分归一为一。调用方需自行恢复常数因子，包括所选分支的因子。

## 图接口与调度

`Integrand::from_term(graph, f, x, t, limits)` 读取具体表达式 DAG，要求两个变量是不同的符号节点。支持精确有理运算、乘积、有理次幂、内置平方根及有理函数的指数。加法限于有理部分。仅凭对数导数相同无法确定各加数相差的常数倍，因此应先提取公共权重。对读取到的 `input` 调用 `input.plan(limits)?.integrate(&input.amplitude, &contour)`。路径的选择不会在图中建立等价关系。

```rust
use rssn::graph::Graph;
use rssn::rules::holonomic::periods::{Integrand, Limits};

fn from_graph() -> Result<(), Box<dyn std::error::Error>> {
    let mut graph = Graph::new();
    let x = graph.sym("x");
    let t = graph.sym("t");
    let f = graph.parse("(x*(1-x)*(1-t*x))^(-1/2)")?;
    let limits = Limits::default();
    let input = Integrand::from_term(&graph, f, x, t, limits)?;
    let plan = input.plan(limits)?;
    let germ = plan.euler_series(&input.amplitude, 16)?;
    assert!(plan.verify_euler(&input.amplitude, 16, &germ)?);
    Ok(())
}
```

现有的 `holonomic_ode`、`holonomic_recurrence`、`holonomic_series`、`holonomic_zero` 和 `holonomic_equal` 共用[后序快照](../src/rules/holonomic/work.rs)。准备阶段提取具体操作数并统计 DAG 各值的使用次数。工作线程在单次请求内只展开一次共享有理子树，在最后一次使用时移出该值，完成精确计算后返回纯数据。图写入按节点顺序提交。执行策略决定独立请求是否并发运行。未增设动态算子或外部函数签名。

图适配器使用现有 `max_terms` 预算限制单个根展开后的树规模、稠密幂次数和未压缩的乘积迭代次数。幂运算首项的预估大小上限为同等数量的 64 位字。截断级数在常数项为零或单位时可以保留很大的外层指数。超出图适配器预算时，请求保持未约化。

## 水平提升与有限维上界

写成 $W_x/W=A/B$ 和 $W_t/W=T/B$。构造时检查 $B\ne0$，约去关于 x 的公共因子，核验 $(A_t-T_x)B=AB_t-TB_x$。用 Bézout 等式求解 $AU=T\bmod B$。缺少整除条件时返回 `NoLift`。令 $H=(T-AU)/B-U_x$，则有

$$
\partial_t(RW)=(R_t-U R_x+HR)W+\partial_x(URW).
$$

这样连续求导时无需构造越来越高次的极点分母。要除去恰当微分 $\partial_x(BCW)$，从最高次幂开始消去映射 $C\mapsto BC'+(B'+A)C$ 的像。设 $s=\max(\deg B-1,\deg A)\ge0$，对应 $m+s$ 次幂的主元为

$$
[x^s](B'+A)+m[x^{s+1}]B.
$$

保留最低的 $s$ 个幂次及至多一个主元为零的额外幂次。若 $s=-1$，直接积分即可消去所有幂次。每个正则端点再引入一个坐标。由此得到的维数给出精确算术下标量方程的阶数上界。额外对称性、端点值之间的关系及未使用的共振像都可能使最小阶数更低。

`system` 并行构造 $Y'=MY$ 中相互独立的行，并逐行检查局部恒等式。`project` 返回满足 $I_P=cY$ 的行向量。例如在区间 $[0,1]$ 上取 $W=e^{tx}$、$P=1$，基为端点值 $1,e^t$，对应 $c=(-1/t,1/t)$。在积分结果中，零点的极点可去。`moments` 对多个振幅分别搜索标量方程，依次返回结果及各自的诊断。

## 回验与解析前提

`integrate` 存储 $R_i,S_i$，`verify` 检查

$$
PW=R_0W+\partial_x(S_0W),\qquad
\partial_t(R_{i-1}W)=R_iW+\partial_x(S_iW).
$$

检查器规范化所有输入分式，乘以公分母 $B$ 后逐项比较系数，无需重新构造水平提升或执行消元。对方向为 $\sigma=\pm1$ 的移动正则端点 $e(t)$，乘在 $W(e,t)$ 前的坐标初值为 $\sigma S_0(e)$，递推为

$$
z_i=z'_{i-1}+\left[(T+e'A)/B\right]_{x=e}z_{i-1}
+\sigma(S_i(e)+e'R_{i-1}(e)).
$$

若对数导数有简单极点且留数为有理常数 $\alpha>-1$，则要求 $T(e)+e'A(e)=0$。初始原函数与后续各阶移动通量都须在该点消失。距离端点 $\epsilon$ 处截断后，相应边界项为 $O(\epsilon^{1+\alpha})$。更高阶极点及不支持的留数会被拒绝。闭路需在所选权重分支上闭合。调用方应保证参数局部正则、分支可连续延拓、没有极点穿过路径内部且路径变形可微，并保留原始表达式中的所有定义域限制。

增量消元保留各阶导数的线性组合见证。最终回验同时检查**多项式余项与边界坐标**的线性组合。`Certificate::operator` 可交给 `kernels::holonomic::recurrence`。如需核查级数本身，使用 `verify_euler`。它会回验方程，重算例外位置所需的 Beta 矩，然后把各微分单项直接作用于待查系数，不依赖生成时使用的递推转换。

## 精确 Euler 初值及限制

在 $[0,1]$ 上剥离固定因子 $x^\alpha(1-x)^\beta$，两个指数都须大于 $-1$。在 $t=0$，剩余权重须为关于 x 的常数，其规范化分母也应与 x 无关，振幅须正则。令 $W=W(x,0)E$，取同一个满足 $D(0)=1$ 的多项式 $D(t)$ 清除其余标量分母。清分母后的传输系数为 $\widehat B,\widehat T$，其中 $\widehat B_0=1$。于是

$$
n E_n=\sum_{j<n}(\widehat T_{n-1-j}-j\widehat B_{n-j})E_j,\qquad
\frac{\mu_j}{\mu_{j-1}}=\frac{\alpha+j}{\alpha+\beta+j+1},\quad\mu_0=1.
$$

用 Beta 矩 $\mu_j$ 对 $(DP)E$ 的系数求积分，然后将所得级数除以 $D$。环形缓冲区只保留由清分母后多项式次数决定的历史项。直接计算到所需前缀内递推主元最后一次为零的位置，逐项核对初值满足的全部递推式，再由标量递推生成后续系数。

`Limits` 限制阶数、请求长度、x 和 t 次数、标量位长以及卷积时的公共分母位长。限制也适用于中间表示，因此即使最终答案很小也可能被拒绝。它们不限制总内存字节数。取消与预算耗尽均返回错误。搜索失败不能证明函数不属于 D-finite 类。
