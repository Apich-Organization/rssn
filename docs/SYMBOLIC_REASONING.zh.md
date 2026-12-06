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

## 声明前提与检查证据

将实数、标量域或解析前提放入 `deduction::Context`，通过 `Config::with_deduction` 传给 `Session`。已有的 `Config::assume` 声明也进入同一上下文。`Session::compute_with_support` 可返回所选等式的证明支持，记录实际使用的前提和实数域要求，供宿主在表达式离开作用域时保留。

独立的 `deduction::higher_order` API 将 `prove` 与 `check` 分开。`Goal` 在给定 `Theory` 和明确 `Limits` 的条件下检查。命题支持带类型的函数抽象、应用、全称与存在量词、精确实数原子和逻辑联结词。等价图产生候选等式和实例，再由检查器重放，包括绑定环境中的防捕获检查。用 `Installer::scoped_theorem` 安装作用域重写。缺少证明或预算耗尽时保留未定目标。[证明用例](../tests/higher_order.rs) · [作用域重写用例](../tests/scoped_theorems.rs)

## 检查换序与收敛

用 `Session::explain_measure_integral` 和 `Session::explain_disintegrated_integral` 查询证书，对应的 `check_*` 方法按原请求和当前前提重放。`Session::explain_convergence` 区分通常收敛、条件收敛、绝对收敛及已有证书支持的发散结论。

Tonelli 检查相关的 σ-有限性、可测性及非负性。带符号的 Fubini 换序要求绝对可积。支持的模型包括依赖边界、加权和限制积、计数与原子因子、部分非线性联合奇点，以及有显式后验核的有限标签联合测度。其他命名测度需要可核查模型或显式前提。缺少支持的坐标图或比较证书时，收敛分析可以保留未定。[有限联合测度](FINITE_JOINT_MEASURES.md) · [测度用例](../tests/general_measure.rs)
