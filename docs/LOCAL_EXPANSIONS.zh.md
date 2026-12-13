# 局部展开与隐式微分

[English](LOCAL_EXPANSIONS.md)

在一点附近做精确有理系数展开时，可以使用代数曲线内核，处理极点和分数幂。需要光滑映射的混合偏导或多未知量隐式系统的灵敏度时，可以使用 Tape。以下入口均为原生 Rust API。

## 精确曲线与局部积分

[holonomic::algebraic](../src/kernels/holonomic/algebraic.rs) 的 `Curve::new` 按 y 的升幂接收多项式，每个系数向量按 x 的升幂排列。约化后的方程 S 在 Q(x) 上首一且无重因子。在 Q(x)[y]/S 中有

$$D y=-S_x/S_y,\qquad D h=h_x+(D y)h_y.$$

即使 S 可约，$S_y$ 仍可逆。`Curve::rational` 要求输入分母在每个一般分支上均可逆。`Section::annihilator` 依次消去各阶导数坐标，`Section::verify` 在商模中直接计算候选算子的作用。特定分支可能满足更低阶方程。`Curve::pullback` 将标量线性微分方程沿 y 拉回。

原点处有单有理根时，`Curve::branch` 用精确牛顿提升生成递推的初值。遇到奇点时，从 `Curve::newton_chart` 开始，先在 `edges()` 中选边，再选取特征多项式的非零有理根。`NewtonEdge::rational_roots` 通过模素数映射、Hensel 提升、有界有理重构和精确重数核查枚举候选。若在 `RootLimits` 内找不到适用素数，会返回错误。每次 `refine` 执行坐标变换

$$x=t^q,\qquad y=t^p(c+z).$$

允许 p 为负。可在余项具有单根时结束，也可显式选择恒零余项。[展开结果](../src/kernels/holonomic/algebraic/newton/expansion.rs) 按最终参数 t 的连续幂保存，其中 $x=t^e$。`Curve::verify_puiseux` 回放路径并将系数代入末端方程。调用方还应核对所需路径和精度。每一步都要求有理首项系数。

对于根或有理函数 $f=\sum_j c_j(x)y^j$，写作 $y=t^bY$。[局部积分](../src/kernels/holonomic/algebraic/primitive_series.rs) 求解 $tH'=e t^e f$，保留至指数 M 本身。指数下界可取

$$w=\min\bigl(0,\min_{c_j\ne0}\{e(1+\operatorname{ord}_x c_j)+bj\}\bigr).$$

项数预算计入所有 $M-w+1$ 个位置，包括首部抵消产生的零项。右侧的常数项成为 $\log t$ 的系数，即微分的留数。积分常数取零。例如在 $y^2=x$ 的 $y=t$ 分支上，$((1+y)/x^2+1/x)\,dx$ 的原函数为 $-t^{-2}-2t^{-1}+2\log t$。调用 `verify_local_primitive` 时传入原路径、终止条件和 M。核查器对候选原函数求导，清除可逆幂级数分母后验证恒等式。结论限于形式局部展开，不涉及全局周期或收敛半径。

## Tape 混合导数

[`TaylorPlan::new(orders, max_coefficients)`](../src/backend/tape/taylor.rs) 为每个标量安排 $B=\prod_i(m_i+1)$ 个系数。预算限制单个系数块宽度 B，实际内存还取决于寄存器等数量。第零轴变化最快。阶数为 [1,1] 时，系数块依次表示 $a+b t+c u+d t u$。多重指标对应的系数等于相应导数除以该指标的阶乘。

* `Tape::taylor_values` 为每个输入接收一个系数块，参数取固定标量。前向寄存器的系数块在最后一次读取后释放。
* `Tape::taylor_vjp` 另为每个输出接收一个权重块，返回形式点上的 $F(X)$ 和 $J_F(X)^T W$ 两组级数。
* `TaylorPlan::mixed_gradient` 接收普通输入、常数权重和每个轴的方向向量，为最高混合项恢复阶乘。阶数 [1,1] 对三阶导数沿两个方向做收缩，保留一个自由指标。

Taylor 解释器拒绝无法确定光滑性的活动分支边界和选中路径上的不透明调用。未选中的分支可以含有未定义运算。计算使用浮点数，系数量级过大或过小时应缩放方向向量。

## 隐式系统与重复线性求解

对光滑方程 $F(y,x)=0$，Tape 输入先排 y，再排 x。提供已知基点解和 x 的 Taylor 系数块。每个正总阶 d 满足

$$J_y(0)y_\alpha=-[t^\alpha]F(y_{<d},x),\quad |\alpha|=d.$$

[`implicit_taylor`](../src/kernels/krylov_ext/gcrot/implicit.rs) 在一次扫描中形成同阶所有右端。`implicit_taylor_vjp` 另求解 $J_y(t)^T\lambda(t)=W(t)$，返回 $-J_x(t)^T\lambda(t)$。伴随计算要求方程额外光滑一阶。以 $y^2=4+t$、基点 $y=2$ 为例，单位权重下得到 $1/4-t/32+O(t^2)$。

[`Tape::linearize_at`](../src/backend/tape/taylor/sweep/linearization.rs) 保存选中路径上的局部偏导。若写作 $dz=B\,dx+L\,dz$，矩阵 L 严格下三角。正向与转置乘积按相反方向遍历同一组边。修改基点、程序或参数后需要重新线性化。

[`fgcrot`](../src/kernels/krylov_ext/gcrot.rs) 维护 $AU=C$、$C^TC=I$。重启时通过分块 QR 和小型 SVD 压缩解空间方向。每次调用都会用当前算子重新计算这些方向的像。原方程与转置方程分别使用独立的回收空间和预条件器。隐式求解器复核方程的每个系数，并报告工作量和残差。调用方需保证分支光滑且基点雅可比矩阵非奇异。若系统病态，即使残差很小，解的前向误差也可能很大。
