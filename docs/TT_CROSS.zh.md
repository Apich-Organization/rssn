# 隐式网格上的自适应 TT-cross

[English](TT_CROSS.md)

`rssn::kernels::tensor_train::tt_cross(shape, &options, f)` 通过 Rust 回调读取张量元素。已知重要稀疏区域时，可使用 `tt_cross_with_anchors` 显式指定锚点。回调接收从零开始的坐标，可能并发执行，对同一坐标必须重复返回相同的有限值。

## 大网格上的加权求和

下例的网格有 $4^{32}$ 个元素，在所有坐标都为 2 的位置有一项局部贡献。均匀随机抽样极难命中该点。指定的锚点参与每轮双向扫描和验证。此例加权和的解析值为 $1 + 32(1.9) + 1000(0.85)^{32}$。

```rust
use rssn::kernels::tensor_train::{CrossOptions, CrossStop, tt_cross_with_anchors};

fn weighted_sum() -> Result<f64, Box<dyn std::error::Error>> {
    let point = [2; 32];
    let report = tt_cross_with_anchors(
        &[4; 32], &CrossOptions::default(), &[&point], |i| {
            let spike = if i == point.as_slice() { 1000.0 } else { 0.0 };
            1.0 + i.iter().sum::<usize>() as f64 + spike
        },
    )?;
    if report.stop == CrossStop::SweepLimit {
        return Err("TT-cross validation failed".into());
    }
    let weights = [0.05, 0.05, 0.85, 0.05];
    Ok(report.train.contract_product(&[weights.as_slice(); 32])?)
}
```

`TensorTrain::contract_product` 先沿物理维与权重收缩，再推进连接向量。两阶段点积各自舍入。结果是当前张量列车表示的加权和，验证统计量不能直接给出积分误差界。

## 嵌套骨架与换行

设 $I_k$ 为选出的长度为 $k$ 的前缀集合。反向扫描构造嵌套后缀集，正向扫描再加入全局路径在相应位置的后缀。路径包括用户提供的锚点、探索点以及保留的验证失败点。扩展后的集合仍满足 $J_k \subseteq [n_{k+1}] \times J_{k+1}$。正向面板采样 $A_k=f(I_{k-1},i_k,J_k)$，其行由父前缀和一个物理坐标指定。选中的行构成下一层前缀 $I_k$。

按面板元素的最大绝对值归一化，并保持
$$ A = C A[I,:] + E,\quad C[I,:]=\mathrm{Id},\quad E[I,:]=0. $$
选取绝对值最大的残差 $(p,q)$ 时，在 $C$ 末尾追加零列 $j$，令 $u=E[:,q]/E[p,q]$。当 $|C[p,j]|>\tau=1.25$ 时执行换行，令 $u=C[:,j]/C[p,j]$。两种操作均把第 $j$ 个基行改为行 $p$，并同步更新
$$ E' = E-u E[p,:],\qquad C' = C-u C[p,:]+u e_j^T. $$
同步更新使后续主元搜索与新基保持一致，全程无需显式求逆。零面板保留一个基行，其余行的插值系数取零。

精确算术下，每次增秩后系数绝对值至多为 $2\tau$。秩为 $r$ 时，Hadamard 不等式将换行的总体积增益限制在 $(2\tau\sqrt r)^r$ 以内。每次换行使所选主元列上的行列式绝对值增大超过 $\tau$ 倍。若超出由此推得的换行次数上界，返回 `UnstableExchange`。

对于 $d$ 阶张量，初始相对主元阈值为 $\min(0.5,\mathrm{rtol}/d)$。每轮验证失败后阈值缩小十倍，数值下限为 $8r\epsilon$。达到秩上限的面板可提前停止。最终逐点容差始终保持不变。

## 解读诊断量

- `max_panel_defect` 记录正向面板中最大的归一化残差。以原始量纲下每行的最大绝对残差 $e_k(a,i)$ 估计误差。直接采样的末维取 $B_d=0$，反向递推
  $$ B_k(a)=\max_i\left[e_k(a,i)+\sum_b |C_k(a,i,b)| B_{k+1}(b)\right]. $$
  后缀嵌套性保证每个所需尾部都在下一面板中。对所有维和父前缀取最大值得到 `forward_error_estimate`。精确算术下它覆盖所有正向面板样本，不含未采样点与舍入误差。估计溢出时返回 `None`。
- 验证在正交化后检查 $|\widehat f-f|\leq \mathrm{atol}+\mathrm{rtol}|f|$。`Exhaustive` 表示逐点检查了大小不超过 `validation_samples` 的网格，或直接复制了一维网格。更大的网格采用新一轮均匀有放回抽样，并检查全部固定锚点、缓存见证点和归一化残差最大的非零正向面板位置。`Sampled` 表示这些检查均通过。`SweepLimit` 返回最后一轮仍有超差点的张量列车。列车自带的截断诊断仅针对输入核心。
- 验证失败点参与下一轮两个方向的扫描。按超差量保留至多 `max_rank` 个不同见证点，空余位置可继续保留旧点。探索与验证使用从同一种子跳跃分离的伪随机流。在每轮新验证点条件独立且均匀的模型下，超差比例为 $p$ 的张量逃过 $m$ 个新探针的概率是 $(1-p)^m$。若双向扫描最多执行 $S$ 轮，抽样成功后的 `violation_fraction_bound(delta)` 采用 $1-(\delta/S)^{1/m}$。并集界涵盖自适应停止。固定种子不能证明独立性，也不能约束漏检误差的幅度。

## 代价与限制

有 $m=n_k r_{k-1}$ 行和 $s$ 个不同列的面板调用回调 $ms$ 次。每次选主元或换行耗时 $O(ms)$。采样、峰值查找和逐行更新按独立块并行，并列值按索引顺序处理。骨架存储父节点偏移，仅当前扫描边界展开完整坐标。允许网格元素总数超过 `usize`。

`max_evaluations` 限制回调总次数，包含重复调用。`max_workspace_bytes` 默认为 256 MiB，分配前先保守估算坐标表，再按实际面板尺寸、保留核心及正交化所需的最大核心估算。可能在达到预测峰值前拒绝请求。分配器开销、线程局部暂存、用户回调和外部 SVD 的工作区不在估算内。超预算、取消和非有限采样值分别返回不同错误。
