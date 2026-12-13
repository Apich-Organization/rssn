# 递归积分与证书的适用范围

[English](RECURSIVE_INTEGRATION.md) · [公共入口](SYMBOLIC_REASONING.zh.md)

积分判定核查的是正则局部分支上的导数恒等式。记 $D=d/dx$，一次约化给出

$$
f = Dg + r.
$$

`Solved` 给出的原函数 $g$ 允许相差局部常数。`Partial` 同时返回 $g$ 和剩余的**被积函数** $r$。若能继续求出 $r$ 的原函数，将它与 $g$ 相加即可。两种结论都不能保证原函数跨越割线时连续，也不能保证积分在端点收敛。

## 系数域为何重要

设微分域 $K$ 上的指数生成元 $t$ 满足 $Dt=at$。对非零整数 $m$，要为 $bt^m$ 求出形如 $ut^m$ 的原函数，只需在下层域中求解

$$
Du + ma u = b, \qquad u \in K.
$$

取 $K=\mathbb Q(x)$、$t=\exp(x^2)$、$m=1$，此时 $a=2x$。当 $b=2x$ 时可取 $u=1$。当 $b=1$ 时，若 $u$ 有有限极点，则 $Du$ 在此处的极点阶数高于 $2xu$，无法抵消。所以有理解只能是多项式，而对任意非零多项式 $u$，$2xu$ 的最高次项也无法抵消。这一推导排除了有理系数解。要进一步得出初等可积性障碍，求解器还须核实该系数方程在所用微分域中是必要条件。

[判定类型](../src/rules/calculus/integration_result.rs) 区分有理超指数项、独立塔、代数微分等适用范围。在代数层中，所选分支和生成元之间的关系会影响系数域。例如，将 $\sqrt{x+2}$ 换为 $\sqrt{(x+2)^2}$ 后，原来的二次扩张可能不再成立。[代数积分指南](ALGEBRAIC_INTEGRATION.zh.md) 介绍了 Kummer 覆盖上的留数与除子核查。

## 重放判定

1. 将被积函数和积分变量分别传给 `Session::analyze_elementary_integral`。若允许使用已注册的特殊函数，调用 `Session::analyze_integral`。
2. 收到 `ProvenObstruction` 时，保留返回的 `scope` 和 `certificate`，用原被积函数、积分变量、配置和证书调用 `Session::check_integration_obstruction`。仅在重放成功后，在给定范围内接受否定结论。
3. 收到 `Unknown` 时，保留原因。取消、域关系超出支持范围、搜索不完备都可能让问题保持未定。

[域塔回归测试](../tests/risch_tower.rs) 验证了 `exp(x^2)` 的证书能重放，改用 `x` 时同一证书会被拒绝。测试还通过比较 $Dg+r$ 与输入的取值检查部分约化。
