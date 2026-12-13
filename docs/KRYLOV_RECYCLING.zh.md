# 线性系统变化时的块 Krylov 子空间回收

[English](KRYLOV_RECYCLING.md)

多个实右端项共用一个方阵线性算子时，可使用 [`rssn::kernels::krylov::block`](../src/kernels/krylov/block.rs)。每次调用中算子保持固定，下一次调用可以更换算子。一次块搜索会更新所有未收敛列。即使某列因线性相关或块宽限制未能成为搜索方向，它也会利用整个块获得的子空间。

```rust
use rssn::kernels::krylov::{Csr, block};

fn shifted_systems() -> Result<Vec<block::Report>, block::Error> {
    let mut space = block::Space::default();
    let options = block::Options {
        width: 2,
        recycle: 2,
        ..block::Options::default()
    };
    let rhs = vec![vec![1., 2., 0.], vec![2., 4., 0.], vec![0., 1., 1.]];
    let mut reports = Vec::new();
    for shift in [0., 0.25] {
        let a = Csr::from_triplets(3, 3, &[
            (0, 0, 2. + shift), (0, 1, -1.),
            (1, 0, -1.), (1, 1, 3. + shift), (1, 2, -1.),
            (2, 1, -1.), (2, 2, 2. + shift),
        ]);
        reports.push(block::solve_csr(
            &a, block::identity, &rhs, None, options, &mut space,
        )?);
    }
    Ok(reports)
}
```

`solve` 接收无需显式矩阵的块算子回调。回调首参 `Product::Refresh` 表示对传入的回收方向重新求像，`Product::Search` 表示对新搜索方向求像，`Product::Verify` 表示在原系统上独立验算。右预条件器回调的首参是从零开始的块步号，可以使用随步号变化的预条件器或非线性预条件器。两种回调都接收输入列切片和初始化为 NaN 的可变输出列切片，返回 `Result<(), String>`，必须写满每个元素并保持列长不变。`solve_csr` 检查 CSR 每行的列号已排序且无重复，使用 `Csr::spmm` 处理多列搜索与刷新，并以精确累加行点积的 `Csr::matvec` 验算原系统残差。

## 成对投影

每轮开始时令 $R=B-AX$。始终保持 $AU=C$、$C^TC=I$。给定预条件后的块 $Z$ 以及 $W=AZ$，对两者施加相同的列缩放，使每个非零像的范数归一。执行两轮投影

$$
G=C^TW,\qquad W\gets W-CG,\qquad Z\gets Z-UG.
$$

每轮可同时计算整块独立点积。块内使用带列主元的 QR 继续做成对更新，再用像向量的范数同时除对应两列。线性相关的像不占用后续空间。解方向将指数与尾数分开存储，以容纳极小像范数的倒数。在精确算术下，每个右端项在同一个子空间内独立完成最小二乘

$$
\arg\min_y \lVert r_j-AUy\rVert_2=C^Tr_j,\qquad
X_+=X+UC^TR,\qquad R_+=(I-CC^T)R .
$$

第一步从归一化的投影残差中选取起始块。首个主元轮流从符合条件的列中选择，后续主元按剩余范数最大选取。下一步用最新正交像块驱动预条件器，因此残差暂时不变时仍可推进搜索。在没有传入回收空间、右预条件器 $M$ 固定且线性非奇异、$A$ 非奇异、无截断的情形下，解空间依次由 $MR,M(AM)R,\ldots$ 张成。使用可变预条件器时，最小二乘性质仍适用于实际生成的空间。

## 如何选择回收方向

每轮起始单位残差组成矩阵 $F$。这样量级很大的右端项与量级很小的右端项具有相同的起始权重。对存储的单位解方向 $d_i$ 及权重 $\sigma_i$，在当前算子下计算 $h_i=\sigma_i A d_i/\lVert A d_i\rVert_2$，并跳过零像。令 $\eta=$ `history`。压缩目标为

$$
D=C^T[\,F\ \ \sqrt{\eta}H\,],\qquad
\min_{Y^TY=I_k}\lVert D-YY^TD\rVert_F^2 .
$$

$D$ 最大的 $k$ 个奇异值对应的左奇异向量使 $\lVert Y^TD\rVert_F^2$ 最大，从而使损失最小。舍弃的能量等于剩余奇异值的平方和。`captured_energy` 给出**投影后**快照能量的保留比例，无法据此认证解的精度。截断目标覆盖本轮数据及已压缩历史，多轮截断可能丢失较早数据中的信息。

同一次求解中，将 $Y$ 同时作用于 $U$ 和 $C$，保持 $A(UY)=CY$，并以成对再正交化限制漂移。下一轮可直接沿用回收像坐标，节省这部分块算子调用。跨次求解只保存归一化解方向和奇异值权重。下次调用会重新计算对应的像，允许更换算子。`Space::from_directions` 以相同权重初始化各方向。`recycle = 0` 禁用回收方向的加载与保存。

## 验算与成本

- 在初始点和候选解检查时，对各列独立重算原系统相对残差。零右端项从经过验算的零解出发。零容差要求残差精确为零。若正的残差比值下溢，用最小正次正规数保留其与零的区别。
- 投影估计只用于触发候选解检查。逐列接受有改进的解，锁定已收敛列。使用回收空间却没有进展时，会重新从空空间发起搜索。如果空空间搜索也停滞，算法将尝试其余未收敛列作为起始方向，之后才会返回 `Stop::Stagnation`。
- `max_steps` 计数预条件器调用次数。预算为零时仍允许一次传入空间投影。`restart` 限制每轮尝试的新方向列数。`width` 限制每次回调的列数。有效秩阈值至少为 binary64 的 $32\epsilon$。`Stop::StepLimit` 和 `Stop::Stagnation` 都返回经过验算的迭代点。回调、算术、输入、压缩和取消错误均保留调用方原有的回收空间。
- 设维数为 $n$，右端项数为 $s$，最多保留 $k$ 个模式，每轮最多尝试 $m$ 个新方向，存活的像列数 $p\le\min(n,k+m)$。存储量为 $O(n(s+p+k)+p(s+k))$，另需回调和稠密 SVD 工作区。每轮投影工作量为 $O(np(p+s+k))$，薄 SVD 工作量为 $O(p(s+k)\min(p,s+k))$。内存紧张时，可减小右端项批量、重启长度与回收容量。仅减小 `width` 不会减少保存每列解和残差的内存。
- 病态算子可能同时具有很小的残差与显著的解误差。秩截断、奇异系统、过短的重启长度、可变预条件器与浮点误差都可能阻碍收敛。接口返回各列残差和工作量计数，不承诺固定加速比或前向误差界。
