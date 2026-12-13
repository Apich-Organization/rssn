# 内核嵌入接口

[English](KERNEL.md) · [量纲与单位](DIMENSIONS.zh.md) · [数值算子](NUMERICS.zh.md) · [执行后端](BACKENDS.zh.md)

RSSN 为宿主程序提供两个嵌入模块。它们共用表达式图、算子表和量纲域。

| 模块 | 接口 |
|---|---|
| `rssn::kernel` | 清单、动态值、签名、插件、编码和结构化结果 |
| `rssn::dim` | 量纲表达式、量纲域、单位注册表和物理常数 |

本指南规定宿主所依赖的契约：清单承诺了什么、一次调用如何解析、宿主代码如何进入计算，以及哪些内容跨越 C ABI。各算子的数值约定见 [NUMERICS.zh.md](NUMERICS.zh.md)。

## 内核契约

### 编码

`kernel::codec` 是唯一把值转换为字节的位置，且始终使用 `bincode-next`：

* `encode_binary` 与 `decode_binary` 使用原生确定性 bincode-next 3.2 编码，用于哈希与存储。同一个值总是产生相同字节。
* `encode_cbor` 与 `decode_cbor` 使用确定性的自描述 CBOR，用于跨系统交换。
* `digest` 与 `short_digest` 对确定性编码计算 BLAKE3。

`KernelManifest::to_json` 与 C ABI 的 JSON 接口提供可读的元数据和结果。构建会嵌入必需的 `signatures.overlay.json` 与 `signatures.witnessed.json`：需要声明更精确的契约时改写 overlay，见证表由实际运算重放生成，缺少任一文件都会导致构建失败。[构建指南](BUILDING.zh.md#必需的构建输入)

使用 Serde 类型的 Rust 宿主可以调用 `encode_deterministic` 与 `decode_deterministic`。对支持的内核记录，原生与 Serde 编码遵循相同的确定性二进制格式。原生解码器要求缓冲区完整且仅含一个值。确定性 CBOR 使用自描述的 Serde 表示。

### 算子标识

`OpDescriptor` 是算子的注册描述，它产生：

* 一个 `Signature`（来自声明、`signatures.overlay.json` 或推导）；
* 一个 `OpKey`，即 `(rule_set, name, signature_hash)`，不随构建或注册顺序改变；
* 清单中的 `OpInfo`。

```rust
let session = rssn::Session::new();
let manifest = session.manifest();
let sin = manifest.op("sin").expect("sin is a core operator");
assert!(!sin.overloads.is_empty());
let key = &sin.keys[0];                 // cache on (manifest_hash, key)
```

`OpInfo` 的每个字段对每个算子都有值，因为生成接口的宿主无法为空洞做特殊处理。注册未说明时，其中两个字段有默认值：

* `category` — 宿主用于分组算子的类别。注册可用 `.category(..)` 指定更细的类别，否则取规则集名称，因此永不为空。
* `since` — 算子出现的版本。注册未记录时为空；宿主必须把空值读作“未记录”而非“未发布”，算子是否稳定由 `stability` 说明。

`doc`、`doc_source` 与 `doc_path`（描述、其来源，以及提供该 rustdoc 的函数）遵循[文档来源](#文档来源)的规则。`tests/manifest_completeness.rs` 声明这些不变量，并在算子违反时失败。

### 签名推导

内核优先采用源码声明，其次采用经审核的手工签名。两者都不存在时，内核按照下表从注册信息推导基础签名。

| 算子声明 | 因此 |
|---|---|
| 标量求值器（`eval`） | `n` 个实数输入，一个实数输出 |
| `OpFlags::PREDICATE` | 结果为 `Bool` |
| 索引 `k` 处的 `Binder` | 第 `k` 个参数是被绑定的 `Symbol` |
| `Arity::Variadic` | 最后一个参数可重复 |
| `OpFlags::LEAF` | 无调用签名，改为提供 `dynamic_reason` |

推导过程还提供接受 `n` 个项并返回一个项的符号契约。因此，推导出的标量求值器既能处理 `sin(0.5)` 这样的数值调用，也能处理 `sin(x)` 这样的符号表达式。源码声明与手工签名各自定义完整的重载集合。

`SignatureSource` 说明签名来源：`Declared`（规则集声明）、`Overlay`（在 `signatures.overlay.json` 中人工修正）、`Derived`（上述规则）、`Witnessed`（推导加引擎实际满足的重载）或 `None`。

标准清单中的每个算子都需有声明、人工审核的签名或可回放的证据。重新生成见证表后请运行 `bazel test //:witness_test` 和 `cargo test --test manifest_completeness --test signature_overlay`。回放检查会拒绝缺失的重载和过期的证据。集成测试还会核对源表、嵌入表、导出的示例和签名，包括结果类型的细化。`mode` 在并列时返回 `None`，因此结果保留符号类型。两种图规范化操作都接受有向图和无向图，返回一对一阶和二阶整数张量。Aevia 桥接层将两个字段命名为 `order` 和 `adjacency`。`poly_eval` 必须提供求值点，其余系数与求值点的标量类型一致。

有限次数的观测无法确定算子允许多少个可选参数。每个可变参数注册项都需要源码声明或经审核的手工签名。例如，`exp_map(A, n)` 使用整数泰勒阶数，`lorenz` 接受零个或三个参数，偏微分方程求解器可在第三个参数中接收一组条件。对于具有重复参数的两个重载，一致性检查从双方都接受的最小参数个数开始比较固定前缀。若双方都允许再加一个参数，则再检查一次，因为之后每个位置都会重复同一对类型。

overlay 只是那些规则集未声明签名的算子的类型来源，也仅限这些算子：已声明的签名优先，因此为已有声明的算子写 overlay 条目只是负担，并会在声明改变时悄悄与代码不符。因此该文件恰好包含清单报告为 `overlay` 来源的算子，`tests/signature_overlay.rs` 在两个集合任一方向出现偏差时失败：为未注册算子写了条目，或清单从未读取某个条目。

### 见证签名

对 `factorint` 这类只声明参数个数的算子，注册推导出的只是宽泛的符号契约 `(Term, ..) -> Term`。成功图计算留下的证据可以给出更具体的结果。

`kernel::sort` 利用引擎已产生的证据补上这一缺口。一次完成的运行会把 `factorint(360)` 这样的请求与其答案 `list(list(2, 3), list(3, 2), list(5, 1))` 放进同一等价类，而该等价类就是一个类型判断。该模块：

1. 定义一个小型**排序**格（`Int`、`Rat`、`Float`、`Sym`、`Expr`、`Bool`、`Prop`、`Obj<name>`、带矩形性标记的列表、元组）及其 join，并仅依据图本身陈述的信息（字面量、列表构造器、`PREDICATE` 标志、非标量量纲规则）把任意等价类归类；
2. 设置 `RSSN_SORT_TRACE=<file>` 时，在每次顶层运行结束时为每个算子应用记录一条*事实*：算子、参数排序、结果排序，以及体现该事实的调用；
3. `signature-mine` 把日志当作*调用*来源而非真值来源（测试可能只加载了部分规则集，且一次应用永远不是关于自身的证据：仅含 `gcd(12, 18)` 的等价类对 `gcd` 毫无说明）。它在完整引擎上重跑每个不同调用，保留能得到答案的调用，按参数种类聚类并对每个簇做 join（反合一）；
4. 对每个候选进行**探针**检验：改变其见证约化参数中的数值、保持形状后重跑该调用。这能阻止把 `sin(0) = 0` 判为 `(Int) -> Int`，或用一个全为完全平方数的矩阵把 `matsqrt` 判为整数取值；当事实少于三条且含符号参数时，结果中的确切数值叶子也会放宽为表达式；
5. 当签名对*答案*有所说明，且其参数表与该算子的其他每个重载可比或不相交时保留该签名。若其参数与注册已声明的某个重载相同，则作为该重载结果的**细化**保留（如符号契约旁的 `holonomic_zero: (Term, Term) -> Bool`），在清单中单独列出且不参与解析。

记录器按算子、参数个数类别、参数排序和结果排序分组，每组保留两个最短的不同调用，等长时按字典序选择。合并日志时再应用同一选择规则，因此输入顺序不会改变样例集。日志格式错误或回放结果为空时，工具在写入前退出。替换 `signatures.witnessed.json` 前还会逐项确认所有缺少手工契约的算子都有回放证据。工具先将结果写入同目录的临时文件，成功同步后再更名。

```text
bazel run //:refresh_witness   # collect the corpus and regenerate the table
bazel test //:witness_test      # replay the checked-in witnesses
```

必需的 `signatures.witnessed.json` 表由生成产生并纳入版本控制。清单记录 `signature_source: witnessed`、各重载来源 `overload_sources`、更精确的结果 `refinements`，以及可重放的调用 `witnesses`。

见证签名的承诺，相当于渐进类型在动态边界上的承诺。它是证据，而非完全性证明：参数侧可能比算子实际接受的范围更窄（符号契约仍是最一般的重载，因此不会有调用变得不可用），宿主必须校验自己解码的结果。重载集合在构造上保持无歧义：只有当见证签名的参数表与其他每个重载可比或不相交（`sort::coherent`）时才保留，重载匹配器对可比重载按逐点支配打破平局。

### 文档来源

`doc` 是 markdown，`doc_source` 说明其来源，`doc_path` 指出补齐该文档的公开函数。注册在 `rust_path` 中声明它导出的函数，即宿主称呼该项所用的路径；采集记录的是该项被*定义*的路径。三种情形可以桥接二者，且每种都要求唯一候选——可能属于另一个函数的描述比没有描述更糟：

1. 路径相同；
2. 去掉类型泛型参数后路径相同（`FdMode<F>::parallel` 对应 `FdMode::parallel`）；
3. 最后两段相同，或在命名模块的子模块中同名，且恰有一个已文档化的函数匹配——正因如此，指向公开重导出的 `rust_path`（`crate::sim::md_engine::FlexibleBarostat::energy`）才能找到定义于 `md_cell` 的项。

对未给出显式 Rust 路径的标量回调，同名匹配还必须属于其规则集或类别。这样普通 `acos` 的文档才不会与多精度区间版本混淆。注册自己写下的描述会被保留；当描述过于简略时追加 rustdoc，因此只有当算子自身文本就是宿主所读内容时，`doc_source` 才为 `declared` 且 `doc_path` 为空。

### 动态算子原因

每个算子要么有类型，要么有解释。解释是一个 `DynamicReason`：

| 原因 | 含义 |
|---|---|
| `request` | 由规则约化，结果类型取决于触发的规则 |
| `variadic` | 参数个数不固定 |
| `fully_polymorphic` | 接受任意类型 |
| `shape_dependent` | 形状取决于参数的容器 |
| `opaque_payload` | 携带内核不解释的宿主数据 |
| `not_yet_specified` | 缺少声明，审计将其视为缺陷 |

`bazel test //:contracts_test --test_output=all` 中的签名审计按签名来源报告当前算子数量。若某算子既无签名也无被接受的原因，其退出状态非零。

### 确定性

由同一算子表与同一组规则集构建的清单逐字节相同，与进程和注册顺序无关。机制如下：

* 清单中的每个列表都已排序并去重；
* 不出现 id、地址、时间戳或哈希表迭代顺序；
* `manifest_hash` 是对哈希字段置零后的清单确定性编码计算 BLAKE3。

宿主以 `(manifest_hash, OpKey, target)` 作为缓存键。

### 语义契约

用 `Session::operator_contracts` 查询语义契约目录。插件通过 `register_operator_contract` 为已注册的重载附加 `OperatorContract`。谓词使用实际参数、结果和支持的函数性质。保证可以附带生效条件。固定重载与动态调用检查同一份契约，后续变换只能采用经过验证的事实。该目录与普通重载签名一同描述算子的数学前提。[作用域推理指南](SYMBOLIC_REASONING.zh.md)

## 调用算子

```rust
use rssn::kernel::{CallCtx, OpError, Value};

let session = rssn::api::Session::new();

// By name, with values.
let value = session.call_value("sin", &[Value::Float(0.5)], &CallCtx::new())?;

// An answer that does not reduce comes back as a handle to a term.
let x = Value::Symbol("x".to_owned());
let derivative = session.call_value("diff", &[x.clone(), x], &CallCtx::new())?;
# Ok::<(), Box<dyn std::error::Error>>(())
```

`CallCtx` 携带目标（符号或数值）、预算、量纲模式、假设、符号绑定、替换、宿主回调和可选追踪。对正在调用的算子而言它是只读的，只有追踪会被追加。

错误是结构化的，而非字符串：

```rust
use rssn::kernel::{CallCtx, OpError};

let session = rssn::Session::new();
match session.call_value("sin", &[], &CallCtx::new()) {
    Err(OpError::Arity { expected, got }) => { /* ... */ },
    Err(OpError::UnknownOp(key)) => { /* ... */ },
    _ => unreachable!(),
}
```

### 选择重载

`call_value` 先按参数个数、再按类型解析，最具体的优先；出现平局时返回 `OpError::Ambiguous`，而不是悄悄选择。生成的门面应先解析一次，再通过得到的键调用，使静态选择与实际执行的算子不可能不一致：

```rust
use rssn::kernel::{CallCtx, Value};

let session = rssn::Session::new();
let args = [Value::Float(0.5)];
let key = session.resolve_overload("sin", &args)?;   // OpKey
session.call_key(&key, &args, &CallCtx::new())?;     // exact dispatch
# Ok::<(), Box<dyn std::error::Error>>(())
```

`Session::overloads(name)` 列出每个签名及其键。无签名的算子没有重载，只能按名称调用，其键的 `signature_hash` 全为零。

匹配格为 `Exact` > `Widened`（`Int` 转入 `Real`，`Real` 转入 `Complex`）> `Shaped`（同一构造器，参数更宽松）> `Generic`（类型变量或 `Dyn`），一次调用的得分取其*最差*参数。

## 宿主回调

动态 ABI 支持串行、同步的宿主回调。在 `CallCtx` 中注册 `HostCallback`，再把返回的句柄传给 `Session::call_ho`。句柄按提供顺序追加在普通实参之后，在算子声明的签名中它们是普通的函数参数。若回调槽位位于普通实参之前或之间，请按清单声明的位置放置 `Value::Function(handle)`，并使用同一上下文的 `Session::call_value` 或 `Session::call_key`。

```rust
use std::sync::Arc;
use rssn::api::Session;
use rssn::kernel::{CallCtx, OpError, Value};
use rssn::kernel::plugin::NativeCallback;
use rssn::kernel::signature::{Signature, TypeExpr};

let session = Session::new();
let mut context = CallCtx::new();
let square = context.add_callback(Arc::new(NativeCallback::new(
    |args: &[Value]| {
        let x = args.first().and_then(Value::as_f64)
            .ok_or_else(|| OpError::Host("expected a floating-point input".into()))?;
        Ok(Value::Float(x * x))
    },
    Signature::new(vec![TypeExpr::Float], TypeExpr::Float),
)))?;
let result = session.call_ho(
    "num_integrate",
    &[
        Value::Float(0.0), Value::Float(1.0),
        Value::Float(1e-10), Value::Float(1e-10), Value::int(128),
    ],
    &[square], &context,
)?;
# Ok::<(), OpError>(())
```

结果为含 `value`、`error`、`evaluations` 与 `converged` 字段的记录。`error` 是自适应 Gauss–Kronrod 误差估计，而非严格包含。用尽子区间预算会得到 `converged = false`；端点相等时不调用宿主直接返回零积分，端点反序则积分变号。回调错误按原错误码与消息传播，首次失败后求值器不再调用宿主。各回调驱动求解器的算子契约见 [NUMERICS.zh.md](NUMERICS.zh.md#回调驱动求解器)。

回调库在注册时一次性快照并校验签名。签名必须是具体的、参数个数固定且无约束的；结构化张量、记录与变体值在调用时递归检查。回调句柄的类型来自该库，而不是在 `Value::type_expr()` 中伪造的函数类型。输入在宿主代码运行前检查，输出在返回数值内核前检查。函数类型检查使用参数逆变、返回协变与精确参数个数。

回调可以嵌套调用同一 `Session`：RSSN 在分发动态求值器前释放会话图借用，运行宿主签名或调用代码时不持有回调库锁或图借用。只要句柄仍在使用，上下文就必须保留已注册的回调对象。`NativeCallback` 要求 `Send + Sync`；RSSN 不会隐式并行化回调，需要回调的算子会在清单中声明会话绑定执行与宿主副作用。除非描述符显式提供，它们没有符号重写，也没有 JIT、FFI 或 GPU 实现。

### 物理量纲

`num_integrate` 声明如下多态契约：

```text
(a: Float[D], b: Float[D], abs_tol: Float[D*E], rel_tol: Float,
 max_panels: Int, f: (Float[D]) -> Float[E])
  -> {value: Float[D*E], error: Float[D*E], evaluations: Int, converged: Bool}
```

必须提供具体的回调量纲。适配器在调用宿主前把物理量转换为相干数值，并校验回调返回的量纲。上下界必须同量纲，相对容差无量纲，非零绝对容差具有积分量纲。恰为零的绝对容差是多态的。容差非负且不能同时为零。未知量纲永不构成具体回调契约。

该边界不会把浮点数值变成精确实数。语言桥接必须保留自身的浮点表示、闭包生命周期、线程限制以及具体类型与量纲证据。桥接可为每次内核调用创建新的作用域回调句柄；持久化的源语言回调对象必须与 RSSN 上下文内的原始句柄保持区分。

### 从 C 与语言绑定调用

C 宿主没有可交出的闭包，因此 C ABI 注册普通函数指针（`src/ffi/callback.rs`）：

```c
typedef RssnStatus (*RssnCallbackFn)(void *user,
                                     const struct RssnSession *session,
                                     const uint32_t *args, size_t count,
                                     uint32_t *out);
```

`args` 是 `count` 个持有实参的活动单元 id；`out` 必须设为持有结果的单元。二者都用普通的 `rssn_value_*` 读取器与构造器读写，因此回调不需要第二套 API。

| 入口 | 作用 |
|---|---|
| `rssn_callback_new(session, signature_json, fn, user, out)` | 以显式 `{"params": [...], "ret": ...}` 签名注册 `fn` |
| `rssn_callback_new_for(session, op, index, fn, user, out)` | 复制 `op` 在第 `index` 个参数处声明的签名 |
| `rssn_callback_signatures(session, op, index, out_json)` | 列出 `op` 在该处接受的形式，供少数声明多个函数类型的算子使用 |
| `rssn_callback_free(session, cell)` | 退役一个注册，把槽位交还复用 |

注册保存在会话的回调库中，`rssn_value_call` 以该库的克隆运行，因此持有 `Value::Function` 的单元就是普通实参。提及量纲变量的声明签名按无量纲实例化：C 回调看到的是普通数值，这正是引擎传给它的内容。四种语言绑定完全建立在这一表面上；`bindings/examples/` 每种语言各有一个程序。

### 清单兼容性

当前清单 API 版本为 2。算子元数据包含可选的 `rust_path` 来源，回调以 `HostCallback` 求值器出现。二进制消费者必须在解码前协商 API 版本，因为新增字段会改变二进制结构布局。JSON 读取器在读取旧文档时可以给缺失的来源字段填默认值。源码来源描述适配器的出处，并不承诺每个后端或 Rust 签名都能通过值 ABI 执行。

## 插件

插件是通过 `Registry` 注册的一组扩展：

```rust
use rssn::kernel::{Registry, SimplePlugin};

let mut session = rssn::Session::new();
let plugin = SimplePlugin::new("acme/twice", "0.1.0", |reg: &mut Registry<'_>| {
    reg.register_op(
        rssn::graph::OpDescriptor::new("acme_twice", rssn::graph::Arity::Fixed(1))
            .signature(rssn::kernel::Signature::scalars(1, rssn::kernel::TypeExpr::Real)),
    )?;
    reg.register_rewrites(
        rssn::graph::Tier::Normalize,
        &["acme/twice-zero: acme_twice(0) => 0"],
    )?;
    Ok(())
});
session.register(Box::new(plugin))?;
# Ok::<(), Box<dyn std::error::Error>>(())
```

注册会拒绝既未声明签名也未声明 `DynamicReason` 的算子：插件无法让清单不完整。它同样拒绝与已有算子形状不同的同名冲突；为同名算子增加重载需要在描述符上调用 `.overload()`。

`kernel::cdylib` 定义了从动态库加载插件的字节级 C ABI：输入一个 `Vec<Value>` 的 `bincode-next` 缓冲区，输出一个 `Result<Value, String>` 缓冲区。为 `Value` 手写 `#[repr(C)]` 镜像必须在两个独立编译的产物间跟踪每个变体，并会在新增变体时悄悄出错；确定性编码本身就是值的稳定描述。该功能位于 `plugin-cdylib` 特性之后，因为动态库会在宿主进程中执行任意代码。`Features::plugin_kinds` 报告构建能否加载插件，因此遇到 `kind = "cdylib"` 却缺少该能力的宿主会以精确诊断拒绝它。`tests/cdylib_plugin.rs` 用 `cc` 编译一个 C 插件并端到端调用。

## 构建能力

`KernelManifest.features` 是宿主生成绑定前进行门控的依据：

| 字段 | 含义 |
|---|---|
| `dynamic_call`、`parallel_symbolic`、`higher_order` | 动态值 ABI、并行符号阶段、宿主回调 |
| `jit`、`jit_branch`、`jit_index` | 可选 JIT 及其降低范围 |
| `exact_units`、`affine_units`、`user_base_dimensions` | 精确单位层 |
| `structured_results` | `Solutions` 与 `OdeSolution` 记录可跨 ABI |
| `sde` | 随附 `sde` 规则集，其噪声算子可调用 |
| `plugin_abi`、`plugin_kinds` | 插件 ABI，以及插件接触本构建的方式 |

`sde` 标志覆盖 SDE 规则集。`sde_wiener(seed, m, steps, h)` 返回形状为 `steps × m`、量纲为 `sqrt(dim(h))` 的带种子 Brownian 增量；`sde_levy_areas(seed, h, dw, terms)` 返回具有该步量纲的条件迭代积分；`sde_scheme_info(name)` 报告指定格式的强阶、随机微积分类型、可交换性、自适应性与 Lévy 面积需求。独立的原生 SDE 绑定提供自有的漂移与扩散指令带、保留的噪声样本与实际积分方法。`num_analysis_sde_ensemble` 以共享求值预算执行轨迹组，Rust 驱动也接受原生闭包。宿主回调值及其校验见[宿主回调](#宿主回调)与[数值回调](NUMERICS.zh.md#回调驱动求解器)。

## 哪些值可以进入表达式图

`KernelManifest.value_kinds` 列出每个 `Value` 变体及其 `in_term_graph: bool`。`in_term_graph = true` 的变体成为表达式图的节点，可传给任意算子；为 `false` 的变体只能到达带动态求值器的算子，或作为结果返回。

`Int`、`Real`、`Float`、`Bool`、`String`、`Symbol`、`Unit`、`Quantity`、`Tensor`、`Term` 与 `Dyn` 可以进入图。`Complex` 仅当虚部为零时进入。`Sparse`、`Record`、`Variant`、`Function` 与 `Opaque` 不进入，清单在每个 `note` 中说明原因。

用 `rssn_value_with_coherent_dimension` 为已有的 Float 或稠密 binary64 张量附加具体量纲，其数值应已是相干单位。表示米时传入 `{"base":"Length"}` 的 UTF-8 JSON 及其字节长度。结果在同一会话中拥有自己的值单元，秩、空维度与 Float 表示在附加后保持不变。操作需要带量纲参数时，请提供带量纲的零值。

该 JSON 使用与清单相同的量纲模式。附加量纲前请把具名单位换算为相干值，并用 `rssn_value_json` 查看生成的线格式量纲。

## 结构化结果

结果不止一个数值时，它是带声明 `FlattenSchema` 的 `Value::Record`。这是有意为之：它原样跨越动态 ABI，可免费通过 `bincode-next` 序列化，且布局随值一起传递。

| 类型 | 字段 |
|---|---|
| `Solutions` | `variable`、`roots`、`multiplicities`、`conditions`、`complete` |
| `OdeSolutionView` | `t`、`y`、`flatten_order`、`events`、`nfev`、`rejected` |
| `SimResult` | `scenario`、`t`、`fields`、`schema` |

已证明结果不存在时，内核返回闭项 `None`，值接口将其与无载荷的 `None` 变体双向转换。例如 `primitive_root(8)` 和 `mode(list(1,2,3))` 都化简为 `None`。模数未知时，`primitive_root(n)` 保留为符号请求。数值描述统计内核在并列时选取最小观测值。

`Session::solve_structured` 和 `Session::solve_complex_structured` 分别返回实数域和复数域上的 `Solutions`。两者都会逐个展开符号根列表，并拒绝未化简的求解调用。`OdeSolution::view` 为积分器的匿名列命名。

对于有理数求解路径之外的闭合复系数，`solve_complex` 支持最高 16 次的多项式。求解器先检查每个系数都与未知量无关，再使用 Aberth–Ehrlich 算法。`sin(x)-x=0` 等超越方程保留为未求解状态，有限阶泰勒展开无法证明其根集。

`multiplicities` 为空表示求解器未区分重数，并不表示“全为一”这一断言。只有当求解器以穷举的 `list(...)` 形式作答时 `complete` 才为真；途中找到的单个根以 `complete = false` 报告，因为这不是“其他根不存在”的断言。

`OdeSolutionView::dimensions` 随记录一起传递，读取该 `Value` 的宿主无需再回 Rust 查询。

## 量纲与单位

`rssn::dim` 拥有 crate 中唯一的单位表。量纲代数、推导与诊断见 [DIMENSIONS.zh.md](DIMENSIONS.zh.md)；宿主从清单读取的内容是：

* `UnitDef` — 名称、别名、`DimExpr` 量纲、精确 `Scale`（`rat * pi^pi`）、可选仿射偏移、可加前缀性、显示形式与类别。
* `UnitRegistry` — `list`、`lookup`、`resolve`、`register`、`format`、`snapshot`。`StandardRegistry` 是 SI 表；`register` 写入进程级 overlay，已属于其他单位的名称或别名会被拒绝，因此插件无法悄悄重定义米。
* 一切皆为精确值：英尺的尺度是有理数 `381/1250`，度的尺度是 `pi/180`，`degC` 的偏移是 `27315/100`。浮点数会在几次换算后失去 `1 in` 与 `0.0254 m` 的区别。
* 该表覆盖 SI、随 SI 接受的非 SI 单位、IAU 天文单位（`au`、`ly`、`pc`、`Rsun`、`Msun`、`Mearth`、`jup`）、CGS 单位集（`dyn`、`erg`、`Gal`、`P`、`St`、`G`、`Oe`、`Mx`、`Ba`），以及 Aevia 设计标准中常见的非 SI 单位（`Da`/`u`、`kn`、`mph`、`acre`，以及无量纲信息单位 `bit`、`B`、`KiB`）。
* `KernelManifest.units` 除名称、量纲与尺度外还携带 `aliases`、`prefixable`、`category` 与 `since`，宿主仅凭清单即可生成单位表。

`dim::constants` 携带 CODATA 2022 常数，每项含精确有理值、量纲与 SI 单位，并区分**按定义精确**的常数（七个 SI 定义常数及其一切导出量）与带标准不确定度的**测量**常数。`c` 确实是整数 `299792458`；`hbar` 精确等于 `h/(2π)`，以有理数乘以 `π^-1` 表示。`KernelManifest.constants` 列出这些常数，宿主无需第二张表即可生成 `Units.Constants`。注意 `G` 在此表示万有引力常数，在单位表中表示高斯——两者分属不同命名空间，这是有意设计。

类型化前端应使用 `Config::dimension_term` 声明量纲，它接受 `DimExpr` 且从不解析文本：

```rust
use rssn::api::Config;
use rssn::kernel::DimExpr;

let config = Config::new().dimension_term("x", DimExpr::base("Currency"));
```

与 `Config::dimension(symbol, "Currency")` 不同，它不会把单位符号误认为基本量纲，而量纲域从未见过的基本量纲会在传入时定义。

`DimExpr` 是量纲的*类型层*镜像：用名称而非域内 id，因此可以放进清单并被另一进程读回。`DimExpr::to_term` 按需驻留未知名称，宿主正是以此定义引擎从未见过的基本量纲（如 `Currency`）。

## 线程与句柄

`Session` 是单线程的（其存储位于 `RefCell` 之后，因此不是 `Sync`）：每个线程使用一个会话。`Term<'s>` 借用会话，不能比会话存活更久；`TermRef` 是 `Copy + Send + Sync` 且不拥有任何东西——它是一个 `(session_id, node)` 对，解析时需要原始会话。Rust 的 `Session::call` 与 `Session::compute` 收到其他会话的项时返回 `ComputeError::ForeignTerm`；`compute_all` 把错误报告在该请求的槽位中，不可失败的 Rust 表达式构造器在操作数属于不同会话时会 panic。

`fork` 让会话拥有自己的图，可移动到其他线程；`merge` 导入另一会话的每个节点，并在两个量纲域之间转换量纲假设，遇到不一致时失败而非任选一方。`Session::compute_all` 是在单个会话内并行计算多个受支持请求的方式。

`Session::with_native_object_scope` 让 Rust 宿主在当前会话中执行临时操作。作用域在正常返回或展开时释放该操作创建的原生对象。更早的对象仍然可用，本地句柄必须留在该操作内。

## C ABI

```c
#include "rssn.h"

int main(void) {
    char *json = rssn_manifest_json();
    if (!json) return 1;
    int ok = json[0] == '{' && rssn_manifest_hash() != 0;
    rssn_string_free(json);
    return ok ? 0 : 1;
}
```

C ABI 与 Rust API 描述同一份*标准*清单快照，包括首次调用清单时可见的进程级单位。JSON 编码被复用，每次调用返回各自的字符串。安装了插件的宿主应通过 Rust API 读取更丰富的会话清单。C 接口的其余部分见 [ARCHITECTURE.zh-CN.md](../ARCHITECTURE.zh-CN.md#c-接口)。

## 新增算子

对于由可组合编解码器支持的数值函数，在 `codec-policy.tsv` 中补充 Rust 源路径、ABI 名称、命名空间与量纲策略，运行 `bazel run //:refresh_contracts`，并通过同一套清单与值调用 API 使用生成的重载。[绑定生成与支持的契约形状](../tools/rssn-api-gen/README.md)

对于直接注册的算子，包括符号规则以及回调或原生对象适配器：

1. 用 `Installer::op` 或 `Registry::register_op` 注册。
2. 声明 `Signature`（`.signature(..)`）或 `DynamicReason`（`.dynamic_reason(..)`）。
3. 添加 `.doc(..)`、`.category(..)` 与 `.since(..)`——清单就是宿主阅读的文档。
4. 运行 `bazel test //:contracts_test` 与相应算子测试。

类型化原生对象适配器从同一份参数列表推导签名与参数个数。运行时适配器在解码前检查参数个数。值按深度优先顺序校验，在原生方法运行前限制深度、元素数与张量形状。需要原生编译的算子用 `OpDescriptor::jit` 声明其降低方式，详见 [JIT](BACKENDS.zh.md#jit)。
