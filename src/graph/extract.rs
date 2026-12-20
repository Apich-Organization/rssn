//! Extraction: choosing one concrete term out of an equivalence class.
//!
//! A [`CostModel`] prices individual e-nodes; the [`Extractor`] finds, for
//! every class reachable from the roots, the member whose total cost is
//! minimal and rebuilds that term as a concrete DAG node. Because the result
//! is hash-consed like everything else, shared subterms of the answer are
//! shared in memory.
//!
//! A model may return `None` to *forbid* an e-node. That is how phases are
//! expressed: [`ClosedForm`] forbids heavy operators, so a class only has a
//! closed-form extraction once some rule has actually reduced the request.

mod dag;

pub use dag::DagBounds;

use std::cell::RefCell;

use super::id::ClassId;
use super::id::NodeId;
use super::id::SymbolId;
use super::op::OpFlags;
use super::op::core;
use super::store::Graph;
use crate::backend::Intrinsic;
use crate::backend::Lowering;
use crate::backend::tape::Inst;

/// Prices e-nodes for extraction.
pub trait CostModel {
    /// Cost of `node` itself, excluding its children. `None` forbids it.
    fn cost(
        &self,
        graph: &Graph,
        node: NodeId,
    ) -> Option<u64>;

    /// Factor applied to the summed cost of `node`'s children.
    ///
    /// The default of `1` gives plain additive term size. A larger factor
    /// on an operator makes extraction prefer terms in which that operator
    /// is applied to *smaller* arguments.
    fn scale(
        &self,
        _graph: &Graph,
        _node: NodeId,
    ) -> u64 {
        1
    }
}

/// Term size weighted by the operators' declared costs. Accepts everything.
///
/// The arguments of heavy operators count eightfold, so among terms that
/// are not fully reduced the one where the unevaluated requests have been
/// pushed furthest towards the leaves wins: `f + x*diff(f, x)` is preferred
/// over `diff(x*f, x)` although it is longer.
#[derive(Copy, Clone, Debug, Default)]
pub struct SizeCost;

impl CostModel for SizeCost {
    fn cost(
        &self,
        graph: &Graph,
        node: NodeId,
    ) -> Option<u64> {
        Some(base_cost(graph, node))
    }

    fn scale(
        &self,
        graph: &Graph,
        node: NodeId,
    ) -> u64 {
        if graph.ops().get(graph.op(node)).flags.has(OpFlags::HEAVY) {
            8
        } else {
            1
        }
    }
}

/// Penalty for arithmetic applied to a list: `2 * list(a, b)` equals
/// `list(2*a, 2*b)`, and a vector should read as one.
const LIST_ARITHMETIC: u64 = 1_000;

/// Cost of a constant or a symbol load.
const LEAF: u64 = 1;
/// Cost of an add, subtract, multiply, negate, compare or select.
const ARITHMETIC: u64 = 1;
/// Cost of a square root or cube root (a hardware instruction).
const ROOT: u64 = 4;
/// Cost of a division or an integer power (square-and-multiply).
const DIVISION: u64 = 4;
/// Cost of an integer power.
const POW_INT: u64 = 4;
/// Cost of a real power (`powf`).
const POW_REAL: u64 = 6;
/// Cost of a transcendental function (`exp`, `ln`, trigonometry, ...).
const TRANSCENDENTAL: u64 = 10;
/// Cost of `atan2` (two reductions and a division).
const ATAN2: u64 = 10;
/// Cost of a scalar call without a dedicated instruction.
const OPAQUE_CALL: u64 = 8;
/// Cost of an external C function: an ABI call, opaque to the count.
const EXTERN: u64 = 20;
/// Cost of a tensor gather (index arithmetic plus a load).
const GATHER: u64 = 3;
/// Cost of an unevaluated heavy request (`diff`, `integrate`, ...). Such a
/// term cannot be evaluated numerically at all, so it is priced far above any
/// closed form to keep extraction moving towards a reducible spelling.
const HEAVY: u64 = 100;

/// Evaluation-cost model: prices an e-node by the tape instruction its
/// operator lowers to, and a whole class by the weighted instruction count of
/// its cheapest representative.
///
/// Unlike [`SizeCost`], which counts term shape, this estimates the work a
/// numerical evaluation would do. The weights mirror the tape lowering:
///
/// | instruction | weight |
/// |---|---|
/// | constant, input, parameter | 1 |
/// | add, subtract, multiply, negate, compare, select | 1 |
/// | division, integer power | 4 |
/// | real power | 6 |
/// | `sqrt`, `cbrt` | 4 |
/// | `abs`, `floor`, `ceil` | 1 |
/// | other elementary functions, `atan2` | 10 |
/// | scalar call through the interpreter | 8 |
/// | external C function | 20 |
/// | tensor gather | 3 |
/// | heavy/unevaluatable operator | 100 |
///
/// The [`CostModel`] price of one e-node is the weight of its own operator;
/// the extractor sums these over the term, which approximates
/// [`EvalCost::term_cost`]. That method is the exact version — it lowers the
/// concrete term to the tape IR and sums the weighted instructions — and a
/// class is priced by [`EvalCost::class_cost`] from its cheapest member.
///
/// Both caches assume the graph does not change between calls; create a fresh
/// model (or call [`EvalCost::clear`]) for a graph that was unioned or
/// rewritten since.
#[derive(Debug, Default)]
pub struct EvalCost {
    /// Weighted tape cost of a concrete term, by node.
    terms: RefCell<super::id::FastMap<NodeId, Option<u64>>>,
    /// Price of a class, by class (lowest over its members).
    classes: RefCell<super::id::FastMap<ClassId, Option<u64>>>,
    /// Own-node instruction price used by the [`CostModel`] implementation.
    nodes: RefCell<super::id::FastMap<NodeId, u64>>,
}

impl EvalCost {
    /// A model with empty caches.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Weighted instruction count of evaluating the concrete term `node`.
    ///
    /// The term is lowered to the tape IR with its free symbols as
    /// parameters, optimised (constant folding and dead-code elimination), and
    /// every remaining instruction is priced by its class. `None` when the
    /// term cannot be lowered (an operator without scalar semantics). The
    /// result is cached per node.
    #[must_use]
    pub fn term_cost(
        &self,
        graph: &Graph,
        node: NodeId,
    ) -> Option<u64> {
        if let Some(cached) = self.terms.borrow().get(&node).copied() {
            return cached;
        }
        let symbols = symbols_of(graph, node);
        let computed = crate::backend::tape::lower(graph, &[node], &[], &symbols)
            .ok()
            .map(|tape| tape.optimise())
            .map(|tape| {
                tape.insts
                    .iter()
                    .map(instruction_cost)
                    .fold(0_u64, u64::saturating_add)
            });
        self.terms.borrow_mut().insert(node, computed);
        computed
    }

    /// Weighted instruction count of the cheapest representative of `node`'s
    /// class.
    ///
    /// The result is cached per class, so repeated extraction over an
    /// unchanged graph pays for the lowering once.
    #[must_use]
    pub fn class_cost(
        &self,
        graph: &Graph,
        node: NodeId,
    ) -> Option<u64> {
        let class = graph.find(node);
        if let Some(cached) = self.classes.borrow().get(&class).copied() {
            return cached;
        }
        let computed = graph
            .enodes(class)
            .filter_map(|member| self.term_cost(graph, member))
            .min();
        self.classes.borrow_mut().insert(class, computed);
        computed
    }

    /// Drops both caches, for use after the graph changed.
    pub fn clear(&mut self) {
        self.terms.get_mut().clear();
        self.classes.get_mut().clear();
        self.nodes.get_mut().clear();
    }

    /// Number of concrete terms in the per-node cache (diagnostics).
    #[must_use]
    pub fn cached_terms(&self) -> usize {
        self.terms.borrow().len()
    }

    /// Number of classes in the per-class cache (diagnostics).
    #[must_use]
    pub fn cached_classes(&self) -> usize {
        self.classes.borrow().len()
    }

    /// Number of e-nodes whose own price is cached (diagnostics).
    #[must_use]
    pub fn cached_nodes(&self) -> usize {
        self.nodes.borrow().len()
    }
}

impl CostModel for EvalCost {
    fn cost(
        &self,
        graph: &Graph,
        node: NodeId,
    ) -> Option<u64> {
        if let Some(&cached) = self.nodes.borrow().get(&node) {
            return Some(cached);
        }
        let value = own_cost(graph, node);
        self.nodes.borrow_mut().insert(node, value);
        Some(value)
    }
}

/// Weight of the instruction a tape interpreter would run for `node` itself.
fn own_cost(
    graph: &Graph,
    node: NodeId,
) -> u64 {
    let op = graph.op(node);
    if op == core::LIT || op == core::SYM {
        return LEAF;
    }
    if op == core::ADD || op == core::MUL || op == core::EQ {
        return ARITHMETIC;
    }
    if op == core::POW {
        // An exact literal exponent lowers to square-and-multiply (or a root
        // followed by it); a general exponent is a `powf`.
        let exact_exponent = graph
            .children(node)
            .get(1)
            .and_then(|&e| graph.number_of(e))
            .is_some_and(|n| n.to_rational().is_some());
        return if exact_exponent {
            POW_INT
        } else {
            POW_REAL
        };
    }
    let desc = graph.ops().get(op);
    if desc.flags.has(OpFlags::HEAVY) {
        return HEAVY;
    }
    if let Some(lowering) = graph.ops().attr::<Lowering>(op).copied().or(desc.jit) {
        return match lowering {
            | Lowering::Intrinsic(kind) => intrinsic_cost(kind),
            | Lowering::Extern1(_) | Lowering::Extern2(_) => EXTERN,
            | Lowering::Gather => GATHER,
        };
    }
    if let Some(cost) = named_cost(&desc.name) {
        return cost;
    }
    if desc.eval.is_some() {
        // A scalar semantics with no dedicated instruction: the interpreter
        // calls it through a `Call`.
        return if graph.children(node).is_empty() {
            LEAF
        } else {
            OPAQUE_CALL
        };
    }
    // No scalar semantics at all: the term cannot be evaluated numerically.
    HEAVY
}

/// Weight of a named operator that the tape lowers by name.
fn named_cost(name: &str) -> Option<u64> {
    Some(match name {
        | "exp" | "ln" | "sin" | "cos" | "tan" | "asin" | "acos" | "atan" | "sinh" | "cosh"
        | "tanh" | "asinh" | "acosh" | "atanh" => TRANSCENDENTAL,
        | "sqrt" | "cbrt" => ROOT,
        | "atan2" => ATAN2,
        | "abs" | "floor" | "ceil" | "lt" | "le" | "gt" | "ge" | "ne" => ARITHMETIC,
        | _ => return None,
    })
}

/// Weight of an elementary intrinsic.
const fn intrinsic_cost(kind: Intrinsic) -> u64 {
    match kind {
        | Intrinsic::Sqrt | Intrinsic::Cbrt => ROOT,
        | Intrinsic::Abs | Intrinsic::Floor | Intrinsic::Ceil => ARITHMETIC,
        | Intrinsic::Exp
        | Intrinsic::Ln
        | Intrinsic::Sin
        | Intrinsic::Cos
        | Intrinsic::Tan
        | Intrinsic::Asin
        | Intrinsic::Acos
        | Intrinsic::Atan
        | Intrinsic::Sinh
        | Intrinsic::Cosh
        | Intrinsic::Tanh
        | Intrinsic::Asinh
        | Intrinsic::Acosh
        | Intrinsic::Atanh => TRANSCENDENTAL,
    }
}

/// Weight of one tape instruction.
const fn instruction_cost(inst: &Inst) -> u64 {
    match *inst {
        | Inst::Const(_) | Inst::Input(_) | Inst::Param(_) => LEAF,
        | Inst::Add(..)
        | Inst::Sub(..)
        | Inst::Mul(..)
        | Inst::Neg(..)
        | Inst::Cmp(..)
        | Inst::Select(..) => ARITHMETIC,
        | Inst::Div(..) | Inst::PowI(..) => DIVISION,
        | Inst::PowF(..) => POW_REAL,
        | Inst::Unary(kind, _) => intrinsic_cost(kind),
        | Inst::Atan2(..) => ATAN2,
        | Inst::Call(..) => OPAQUE_CALL,
        | Inst::Extern1(..) | Inst::Extern2(..) => EXTERN,
        | Inst::Gather(..) => GATHER,
    }
}

/// Sorted distinct symbols of the concrete term `node`.
fn symbols_of(
    graph: &Graph,
    node: NodeId,
) -> Vec<SymbolId> {
    let mut seen: super::id::FastSet<NodeId> = super::id::FastSet::default();
    let mut symbols = Vec::new();
    let mut stack = vec![node];
    while let Some(cur) = stack.pop() {
        if !seen.insert(cur) {
            continue;
        }
        if let Some(symbol) = graph.as_symbol(cur) {
            symbols.push(symbol);
        } else {
            stack.extend(graph.children(cur));
        }
    }
    symbols.sort_unstable();
    symbols.dedup();
    symbols
}

/// The declared cost of `node`'s operator, plus [`LIST_ARITHMETIC`] for a
/// sum or product with a list operand.
fn base_cost(
    graph: &Graph,
    node: NodeId,
) -> u64 {
    let op = graph.op(node);
    let mut cost = u64::from(graph.ops().get(op).cost);
    // A fraction is a little more complex than an integer: between two
    // spellings of one size, `-2^(1/2)` beats `-1/2*2^(3/2)`.
    if op == super::op::core::LIT && graph.as_number(node).is_some_and(|n| !n.is_integer()) {
        cost = cost.saturating_add(1);
    }
    if let &[arg] = graph.children(node)
        && matches!(
            graph.ops().get(op).name.as_ref(),
            "sin"
                | "cos"
                | "tan"
                | "cot"
                | "sec"
                | "csc"
                | "sinh"
                | "cosh"
                | "tanh"
                | "coth"
                | "sech"
                | "csch"
                | "asin"
                | "atan"
                | "asinh"
                | "atanh"
                | "abs"
        )
        && (graph
            .as_number(arg)
            .is_some_and(super::number::Number::is_negative)
            || (graph.op(arg) == super::op::core::MUL
                && graph.children(arg).iter().any(|&c| {
                    graph
                        .as_number(c)
                        .is_some_and(super::number::Number::is_negative)
                })))
    {
        cost = cost.saturating_add(1);
    }
    if (op == super::op::core::ADD || op == super::op::core::MUL)
        && graph.children(node).iter().any(|&c| {
            graph
                .enodes(graph.find(c))
                .any(|n| graph.op(n) == super::op::core::LIST)
        })
    {
        cost = cost.saturating_add(LIST_ARITHMETIC);
    }
    cost
}

/// Like [`SizeCost`] but refuses heavy operators: only fully reduced terms
/// can be extracted.
#[derive(Copy, Clone, Debug, Default)]
pub struct ClosedForm;

impl CostModel for ClosedForm {
    fn cost(
        &self,
        graph: &Graph,
        node: NodeId,
    ) -> Option<u64> {
        let desc = graph.ops().get(graph.op(node));
        (!desc.flags.has(OpFlags::HEAVY) || opaque_on_apply(graph, node, 8))
            .then(|| base_cost(graph, node))
    }
}

/// Whether `node` is an [`OpFlags::OPAQUE_ON_APPLY`] request applied to an
/// undetermined function (directly or through a chain of such requests).
fn opaque_on_apply(
    graph: &Graph,
    node: NodeId,
    depth: u8,
) -> bool {
    if depth == 0
        || !graph
            .ops()
            .get(graph.op(node))
            .flags
            .has(OpFlags::OPAQUE_ON_APPLY)
    {
        return false;
    }
    let Some(&first) = graph.children(node).first() else {
        return false;
    };
    graph.enodes(graph.find(first)).any(|n| {
        graph.op(n) == super::op::core::APPLY || opaque_on_apply(graph, n, depth.saturating_sub(1))
    })
}

/// Whether the concrete term contains a heavy operator.
///
/// The traversal follows the selected node's children and visits each shared
/// subterm once.
pub(crate) fn contains_heavy_operator(
    graph: &Graph,
    node: NodeId,
) -> bool {
    let mut stack = vec![node];
    let mut seen = super::id::FastSet::default();
    while let Some(n) = stack.pop() {
        if !seen.insert(n) {
            continue;
        }
        if graph.ops().get(graph.op(n)).flags.has(OpFlags::HEAVY) {
            return true;
        }
        stack.extend_from_slice(graph.children(n));
    }
    false
}

/// Reusable bitset and stack scratch for [`reachable`] / [`reachable_into`].
#[derive(Default)]
pub(super) struct ReachableScratch {
    seen: Vec<u64>,
    stack: Vec<ClassId>,
}

/// Fills `order` with classes reachable from `roots` using reusable `scratch`.
pub(super) fn reachable_into(
    graph: &Graph,
    roots: &[NodeId],
    scratch: &mut ReachableScratch,
    order: &mut Vec<ClassId>,
    environment: Option<&super::rule::Env>,
) {
    // One bit per node: this runs on every scheduler pass, and inside nested
    // runs on a graph that already holds a whole template, so the table is
    // kept eight times smaller than a `Vec<bool>`.
    let words = graph.len().div_ceil(64);
    scratch.seen.clear();
    scratch.seen.resize(words, 0);
    scratch.stack.clear();
    scratch
        .stack
        .extend(roots.iter().rev().map(|&r| graph.find(r)));
    order.clear();
    let seen = &mut scratch.seen;
    let stack = &mut scratch.stack;
    let is_seen = |seen: &[u64], index: usize| {
        seen.get(index / 64)
            .is_none_or(|word| word & (1 << (index % 64)) != 0)
    };
    while let Some(class) = stack.pop() {
        let index = class.index();
        let Some(word) = seen.get_mut(index / 64) else {
            continue;
        };
        let bit = 1_u64 << (index % 64);
        if *word & bit != 0 {
            continue;
        }
        *word |= bit;
        order.push(class);
        // A class holding a literal is fully known: its other members
        // (`sin(pi)`, `x - x`, a reduced request ...) lead nowhere useful,
        // and following them would turn every constant into a hub that
        // makes the whole graph reachable from any term mentioning it.
        if graph
            .enodes(class)
            .any(|n| graph.op(n) == super::op::core::LIT)
        {
            continue;
        }
        for enode in graph.enodes(class) {
            let children = graph.children(enode);
            let children = if let Some(env) = environment
                && graph
                    .ops()
                    .get(graph.op(enode))
                    .flags
                    .has(super::op::OpFlags::DEFER_BRANCHES)
            {
                if env.numeric
                    && let Some(arm) = graph.numeric_branch(enode, env)
                {
                    stack.push(graph.find(arm));
                }
                children.get(..1).unwrap_or_default()
            } else {
                children
            };
            for &child in children {
                let child_class = graph.find(child);
                if !is_seen(seen, child_class.index()) {
                    stack.push(child_class);
                }
            }
        }
    }
}

/// Classes reachable from `roots` through e-node children, in discovery
/// order (roots first).
///
/// Class ids are dense arena indices, so membership is a bit-vector lookup
/// rather than a hash. Scheduler phases share the traversal until the graph
/// changes, and extraction computes one for its own roots.
#[must_use]
pub fn reachable(
    graph: &Graph,
    roots: &[NodeId],
) -> Vec<ClassId> {
    let mut scratch = ReachableScratch::default();
    let mut order = Vec::new();
    reachable_into(graph, roots, &mut scratch, &mut order, None);
    order
}

/// An admissible e-node with its price, gathered once per extraction.
struct Candidate {
    /// Local index (see [`Extractor`]) of its class.
    class: u32,
    enode: NodeId,
    own: u64,
    scale: u64,
    /// Range of its children's local class indices in the shared `kids`
    /// array ([`NOT_REACHED`] for a child outside the reachable set).
    kids: std::ops::Range<usize>,
}

impl Candidate {
    /// Updates the class choice and says whether the class acquired a
    /// strictly better cost. Equal-cost choices still prefer the newer node.
    fn improve(
        &self,
        best: &mut [Option<(u64, NodeId)>],
        children: &[u32],
    ) -> Option<bool> {
        let below = children
            .get(self.kids.clone())?
            .iter()
            .try_fold(0_u64, |sum, &child| {
                best.get(child as usize)
                    .copied()
                    .flatten()
                    .map(|(cost, _)| sum.saturating_add(cost))
            })?;
        self.improve_with_sum(best, below)
    }

    fn improve_with_sum(
        &self,
        best: &mut [Option<(u64, NodeId)>],
        below: u64,
    ) -> Option<bool> {
        let total = self.own.saturating_add(below.saturating_mul(self.scale));
        let slot = best.get_mut(self.class as usize)?;
        let better_cost = slot.is_none_or(|(cost, _)| total < cost);
        if better_cost || slot.is_some_and(|(cost, node)| total == cost && self.enode > node) {
            *slot = Some((total, self.enode));
            Some(better_cost)
        } else {
            None
        }
    }
}

/// Contiguous reverse incidence lists. The count pass produces *end*
/// offsets. Reverse insertion turns those into start offsets in place,
/// retaining occurrence order (including duplicates) without a cursor copy.
struct ReverseUses<T> {
    offsets: Vec<usize>,
    entries: Vec<T>,
}

#[allow(
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    reason = "The internal iterators enumerate the same in-range arcs in both passes. Each occurrence consumes one counted slot."
)]
impl<T: Copy + Default> ReverseUses<T> {
    fn new(
        vertices: usize,
        arcs: impl DoubleEndedIterator<Item = (usize, T)> + Clone,
    ) -> Self {
        let mut offsets = vec![0_usize; vertices + 1];
        for (kid, _) in arcs.clone() {
            offsets[kid] += 1;
        }
        let mut total = 0;
        for end in &mut offsets {
            total += *end;
            *end = total;
        }
        let mut entries = vec![T::default(); total];
        for (kid, parent) in arcs.rev() {
            offsets[kid] -= 1;
            entries[offsets[kid]] = parent;
        }
        Self { offsets, entries }
    }

    fn of(
        &self,
        kid: usize,
    ) -> &[T] {
        &self.entries[self.offsets[kid]..self.offsets[kid + 1]]
    }
}

// One cache line of child IDs. Keep the direct scan for small arities;
// the sparse accumulator is allocated only for wide hyperedges.
const WIDE: usize = 64 / std::mem::size_of::<u32>();

/// A saturated u64 subtotal cannot be decremented correctly: the excess
/// above MAX would be lost. There are at most `usize::MAX` child occurrences,
/// so a u128 holds the exact sum on all supported targets. Clamp only when
/// pricing the candidate, including for a zero multiplier.
#[derive(Default)]
struct ChildSum {
    exact: u128,
    missing: usize,
}

#[allow(
    clippy::arithmetic_side_effects,
    reason = "The exact subtotal is bounded by the slice length times u64::MAX. Each old or missing term is removed exactly once per incidence."
)]
impl ChildSum {
    #[allow(
        clippy::single_call_fn,
        reason = "Keep the accumulator initialization and incremental update invariants together."
    )]
    fn gather(
        children: &[u32],
        best: &[Option<(u64, NodeId)>],
    ) -> Self {
        let mut state = Self::default();
        for &kid in children {
            if let Some(Some((cost, _))) = best.get(kid as usize) {
                state.exact += u128::from(*cost);
            } else {
                state.missing += 1;
            }
        }
        state
    }

    fn decrease(
        &mut self,
        old: Option<u64>,
        new: u64,
    ) {
        if let Some(previous) = old {
            self.exact -= u128::from(previous);
        } else {
            self.missing -= 1;
        }
        self.exact += u128::from(new);
    }
}

/// Propagates decreases from each child class to its dependent candidates.
/// Pins are initialized by the caller and never change. Changes to tie-breaks
/// affect reconstruction but have no effect on any parent's extraction cost.
fn relax_pending(
    items: &[Candidate],
    children: &[u32],
    best: &mut [Option<(u64, NodeId)>],
) {
    use std::collections::VecDeque;

    let n_classes = best.len();
    let uses = ReverseUses::new(
        n_classes,
        items.iter().enumerate().flat_map(|(index, item)| {
            children
                .get(item.kids.clone())
                .unwrap_or_default()
                .iter()
                .filter_map(move |&kid| {
                    ((kid as usize) < n_classes).then_some((kid as usize, index))
                })
        }),
    );
    let mut wide = super::id::FastMap::default();
    for (index, item) in items.iter().enumerate() {
        if item.kids.len() >= WIDE
            && let Some(kids) = children.get(item.kids.clone())
        {
            wide.insert(index, ChildSum::gather(kids, best));
        }
    }
    let mut pending: VecDeque<_> = (0..items.len()).collect();
    let mut queued = vec![true; items.len()];
    while let Some(index) = pending.pop_front() {
        if let Some(q) = queued.get_mut(index) {
            *q = false;
        }
        let Some(item) = items.get(index) else {
            continue;
        };
        let class = item.class as usize;
        let old = best.get(class).copied().flatten().map(|(cost, _)| cost);
        let improvement = if item.kids.len() >= WIDE {
            wide.get(&index).and_then(|state| {
                if state.missing == 0 {
                    item.improve_with_sum(best, u64::try_from(state.exact).unwrap_or(u64::MAX))
                } else {
                    None
                }
            })
        } else {
            item.improve(best, children)
        };
        if improvement != Some(true) {
            continue;
        }
        let Some(&Some((new, _))) = best.get(class) else {
            continue;
        };
        for &dependent in uses.of(class) {
            // Update every occurrence, even if a sibling already queued the
            // candidate. The accumulator is current at every FIFO boundary.
            if !wide.is_empty()
                && items.get(dependent).is_some_and(|c| c.kids.len() >= WIDE)
                && let Some(state) = wide.get_mut(&dependent)
            {
                state.decrease(old, new);
            }
            if let Some(q) = queued.get_mut(dependent)
                && !*q
            {
                *q = true;
                pending.push_back(dependent);
            }
        }
    }
}

/// A child class outside the reachable set: it has no extraction.
const NOT_REACHED: u32 = u32::MAX;

/// The cheapest member of every class reachable from a set of roots.
///
/// Classes are numbered locally, in discovery order: the table holds one
/// entry per *reachable* class rather than one per graph node. Extraction
/// runs on every scheduler iteration and inside every nested simplification,
/// on graphs that keep growing while a request is solved, so sizing the
/// table by the graph made each call pay for the whole arena.
#[derive(Clone, Debug)]
pub struct Extractor {
    /// Local index of each reachable class, by class id.
    local: super::id::FastMap<u32, u32>,
    /// Best `(cost, e-node)` per reachable class, by local index.
    best: Vec<Option<(u64, NodeId)>>,
}

/// Scratch for materializing several roots of one extraction snapshot.
#[derive(Default)]
pub(super) struct BuildMemo {
    built: super::id::FastMap<ClassId, NodeId>,
    open: super::id::FastSet<ClassId>,
    stack: Vec<(ClassId, bool)>,
    children: Vec<NodeId>,
}

impl Extractor {
    /// Computes best members under `model` for everything reachable from
    /// `roots`. The graph must be rebuilt (no pending unions).
    #[must_use]
    pub fn new(
        graph: &Graph,
        roots: &[NodeId],
        model: &dyn CostModel,
    ) -> Self {
        Self::for_classes(graph, &reachable(graph, roots), model)
    }

    /// The same extraction using an existing reachable-class traversal.
    pub(super) fn for_classes(
        graph: &Graph,
        classes: &[ClassId],
        model: &dyn CostModel,
    ) -> Self {
        let mut local: super::id::FastMap<u32, u32> = super::id::FastMap::default();
        local.reserve(classes.len());
        for (i, class) in classes.iter().enumerate() {
            local.insert(class.raw(), u32::try_from(i).unwrap_or(NOT_REACHED));
        }
        let mut best: Vec<Option<(u64, NodeId)>> = vec![None; classes.len()];
        // Bellman-Ford style relaxation. Processing in reverse discovery
        // order visits most children before their parents, so this usually
        // converges in two or three sweeps.
        for (slot, &class) in best.iter_mut().zip(classes) {
            if let Some(pin) = graph.pinned(class) {
                *slot = Some((1, pin));
            }
        }
        // The prices and child classes of the candidate e-nodes do not change
        // between sweeps: gather them once, in sweep order, so every sweep is
        // a pass over two flat arrays instead of re-walking class rings,
        // re-running the cost model and re-resolving children.
        let mut items: Vec<Candidate> = Vec::new();
        let mut kids: Vec<u32> = Vec::new();
        for (index, &class) in classes.iter().enumerate().rev() {
            if graph.pinned(class).is_some() {
                continue;
            }
            for enode in graph.enodes(class) {
                let Some(own) = model.cost(graph, enode) else {
                    continue;
                };
                let start = kids.len();
                kids.extend(graph.children(enode).iter().map(|&c| {
                    local
                        .get(&graph.find(c).raw())
                        .copied()
                        .unwrap_or(NOT_REACHED)
                }));
                items.push(Candidate {
                    class: u32::try_from(index).unwrap_or(NOT_REACHED),
                    enode,
                    own,
                    scale: model.scale(graph, enode),
                    kids: start..kids.len(),
                });
            }
        }
        // Keep the contiguous sweeps for the usual case where reverse
        // discovery roughly follows dependency order. Shared roots or
        // deeply interleaved classes may need many more sweeps. When that
        // happens, visit only candidates whose child costs can change.
        for sweep in 0.. {
            let mut changed = false;
            for item in &items {
                changed |= item.improve(&mut best, &kids).is_some();
            }
            if !changed {
                break;
            }
            if sweep == 3 && items.len() >= 512 {
                relax_pending(&items, &kids, &mut best);
                break;
            }
        }
        Self { local, best }
    }

    /// Optimise common subexpressions jointly across all roots. This uses
    /// the bounded search of [`Self::new_dag_with_budget`] with 65,536
    /// candidate visits per independent component.
    #[must_use]
    pub fn new_dag(
        graph: &Graph,
        roots: &[NodeId],
        model: &dyn CostModel,
    ) -> Self {
        Self::new_dag_with_budget(graph, roots, model, 65_536).0
    }

    /// Optimise the sum of own costs of selected reachable classes.
    /// Repeated children are free after their first use. Pins are opaque
    /// unit-cost answers. Concrete selectors of deferred conditionals are
    /// priced in a separate, shared syntax DAG, as they cannot be rewritten.
    /// `scale` influences the initial tree and [`Self::cost`], not the DAG sum.
    ///
    /// The bounds apply to all roots together on the [`reachable`] snapshot.
    /// A zero budget still supplies an acyclic incumbent when one exists.
    /// Missing bounds mean that some root has no admissible finite term.
    #[must_use]
    pub fn new_dag_with_budget(
        graph: &Graph,
        roots: &[NodeId],
        model: &dyn CostModel,
        visits_per_component: usize,
    ) -> (Self, Option<DagBounds>) {
        dag::optimise(graph, roots, model, visits_per_component)
    }

    /// Shared cost of the selected DAG. Returns `None` if the root is
    /// absent, a choice is forbidden, or the selected dependencies cycle.
    #[must_use]
    pub fn dag_cost(
        &self,
        graph: &Graph,
        root: NodeId,
        model: &dyn CostModel,
    ) -> Option<u64> {
        dag::price(self, graph, root, model)
    }

    /// The best `(cost, e-node)` of `class`, if it was reachable and has an
    /// admissible member.
    fn best_of(
        &self,
        class: ClassId,
    ) -> Option<(u64, NodeId)> {
        let index = *self.local.get(&class.raw())?;
        self.best.get(index as usize).copied().flatten()
    }

    /// Total cost of the best term of `node`'s class, or `None` when the
    /// model forbids every member.
    #[must_use]
    pub fn cost(
        &self,
        graph: &Graph,
        node: NodeId,
    ) -> Option<u64> {
        self.best_of(graph.find(node)).map(|(c, _)| c)
    }

    /// Builds the best term of `node`'s class as a concrete node.
    ///
    /// Returns `None` when the class has no admissible term, or when the
    /// graph was changed by unions since the extractor was created in a way
    /// that makes the recorded choices cyclic.
    pub fn build(
        &self,
        graph: &mut Graph,
        node: NodeId,
    ) -> Option<NodeId> {
        self.build_shared(graph, node, &mut BuildMemo::default())
    }

    /// Reuses materialized terms across roots. The caller must use a fresh
    /// memo for each extractor and discard it before merging graph classes.
    pub(super) fn build_shared(
        &self,
        graph: &mut Graph,
        node: NodeId,
        memo: &mut BuildMemo,
    ) -> Option<NodeId> {
        let root = graph.find(node);
        let BuildMemo {
            built,
            open,
            stack,
            children,
        } = memo;
        open.clear();
        stack.clear();
        stack.push((root, false));
        while let Some((class, expanded)) = stack.pop() {
            if built.contains_key(&class) {
                continue;
            }
            if !expanded && !open.insert(class) {
                // The class is its own descendant: stale choices.
                return None;
            }
            let (_, enode) = self.best_of(class)?;
            if graph.pinned(class) == Some(enode) {
                built.insert(class, enode);
                continue;
            }
            // A selector must be re-evaluated in the conditional's own
            // theory. Equivalences found while reducing surrounding
            // mathematical expressions do not preserve that evaluation.
            let selector = usize::from(
                graph
                    .ops()
                    .get(graph.op(enode))
                    .flags
                    .has(OpFlags::DEFER_BRANCHES),
            );
            if graph.children(enode).is_empty() {
                built.insert(class, enode);
            } else if expanded {
                children.clear();
                for (index, &child) in graph.children(enode).iter().enumerate() {
                    if index < selector {
                        children.push(child);
                    } else {
                        children.push(*built.get(&graph.find(child))?);
                    }
                }
                let term = graph.try_node(graph.op(enode), children)?;
                built.insert(class, term);
            } else {
                stack.push((class, true));
                for &child in graph.children(enode).iter().skip(selector) {
                    let child_class = graph.find(child);
                    if !built.contains_key(&child_class) {
                        stack.push((child_class, false));
                    }
                }
            }
        }
        built.get(&root).copied()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::op::Arity;
    use crate::graph::op::OpDescriptor;
    use crate::graph::op::core;

    #[test]
    fn picks_the_cheapest_member() {
        let mut g = Graph::new();
        let big = g.parse("a*b + a*c").unwrap_or(NodeId::NONE);
        let small = g.parse("a*(b + c)").unwrap_or(NodeId::NONE);
        g.union(big, small);
        g.rebuild();
        let ex = Extractor::new(&g, &[big], &SizeCost);
        assert_eq!(ex.build(&mut g, big), Some(small));
        assert_eq!(ex.cost(&g, big), ex.cost(&g, small));
    }

    #[test]
    fn improvements_propagate_upwards() {
        let mut g = Graph::new();
        assert!(
            g.ops_mut()
                .register(OpDescriptor::new("f", Arity::Fixed(1)))
                .is_ok()
        );
        let inner = g.parse("x + y + z").unwrap_or(NodeId::NONE);
        let outer = g.parse("f(f(x + y + z))").unwrap_or(NodeId::NONE);
        let w = g.sym("w");
        g.union(inner, w);
        g.rebuild();
        let ex = Extractor::new(&g, &[outer], &SizeCost);
        let out = ex.build(&mut g, outer);
        assert_eq!(out.map(|n| g.display(n)).as_deref(), Some("f(f(w))"));
    }

    #[test]
    fn extraction_propagates_costs_across_many_shared_roots() {
        struct UnitCost;

        impl CostModel for UnitCost {
            fn cost(
                &self,
                _graph: &Graph,
                _node: NodeId,
            ) -> Option<u64> {
                Some(1)
            }
        }

        let mut graph = Graph::new();
        let operator = graph
            .ops_mut()
            .register(OpDescriptor::new("chain", Arity::Fixed(1)))
            .expect("fresh unary operator");
        let mut last = graph.sym("start");
        let mut roots = vec![last];
        for _ in 1..640 {
            last = graph.node(operator, &[last]);
            roots.push(last);
        }
        let extractor = Extractor::new(&graph, &roots, &UnitCost);
        for (expected, node) in (1..).zip(roots) {
            assert_eq!(extractor.cost(&graph, node), Some(expected));
        }
        assert_eq!(extractor.build(&mut graph, last), Some(last));
    }

    #[test]
    fn dependency_relaxation_revisits_candidates_after_strict_cost_changes() {
        let candidates = [
            Candidate {
                class: 0,
                enode: NodeId::from_raw(100),
                own: 0,
                scale: 2,
                kids: 0..1,
            },
            Candidate {
                class: 1,
                enode: NodeId::from_raw(103),
                own: 8,
                scale: 1,
                kids: 1..1,
            },
            Candidate {
                class: 1,
                enode: NodeId::from_raw(104),
                own: 2,
                scale: 1,
                kids: 1..2,
            },
            Candidate {
                class: 1,
                enode: NodeId::from_raw(105),
                own: 2,
                scale: 1,
                kids: 1..2,
            },
            Candidate {
                class: 2,
                enode: NodeId::from_raw(106),
                own: 1,
                scale: 1,
                kids: 2..2,
            },
            Candidate {
                class: 2,
                enode: NodeId::from_raw(107),
                own: 0,
                scale: 1,
                kids: 2..3,
            },
            Candidate {
                class: 2,
                enode: NodeId::from_raw(108),
                own: 0,
                scale: 0,
                kids: 3..4,
            },
        ];
        let children = [1, 2, 0, NOT_REACHED];
        let mut best = [None; 3];
        relax_pending(&candidates, &children, &mut best);
        assert_eq!(
            best,
            [
                Some((6, NodeId::from_raw(100))),
                Some((3, NodeId::from_raw(105))),
                Some((1, NodeId::from_raw(106))),
            ]
        );
    }

    #[test]
    fn wide_prices_recover_from_saturation_and_keep_duplicate_arguments() {
        let mut children = vec![1; WIDE];
        children.extend([2, 2, NOT_REACHED]);
        let make = |class, id, own, scale, kids| {
            Candidate {
                class,
                enode: NodeId::from_raw(id),
                own,
                scale,
                kids,
            }
        };
        let items = [
            make(0, 100, 1, 2, 0..WIDE.saturating_add(2)),
            make(3, 101, 0, 0, 0..children.len()),
            make(1, 102, u64::MAX, 1, 0..0),
            make(1, 103, 1, 1, WIDE..WIDE.saturating_add(1)),
            make(2, 104, 2, 1, 0..0),
            make(2, 105, 2, 1, 0..0),
        ];
        // First the wide candidate sees missing arguments. Then its
        // subtotal overflows u64. Finally all WIDE copies of class 1
        // drop to 3, making the scaled price finite again.
        let mut best = [None; 4];
        relax_pending(&items, &children, &mut best);
        let expected = 9_u64.saturating_add((WIDE as u64).saturating_mul(6));
        assert_eq!(
            best,
            [
                Some((expected, NodeId::from_raw(100))),
                Some((3, NodeId::from_raw(103))),
                Some((2, NodeId::from_raw(105))),
                None,
            ]
        );
    }

    #[test]
    fn reverse_uses_keep_stable_order_and_empty_rows() {
        let uses = ReverseUses::new(4, [(1, 2), (0, 6), (1, 1), (1, 1)].into_iter());
        assert_eq!(uses.of(0), &[6]);
        assert_eq!(uses.of(1), &[2, 1, 1]);
        assert!(uses.of(2).is_empty() && uses.of(3).is_empty());
    }

    #[test]
    fn shared_extraction_materializes_overlapping_roots() {
        let mut g = Graph::new();
        let first = g.parse("sin(x + y)").unwrap_or(NodeId::NONE);
        let second = g.parse("cos(x + y)").unwrap_or(NodeId::NONE);
        let sum = g.parse("x + y").unwrap_or(NodeId::NONE);
        let replacement = g.sym("z");
        g.union(sum, replacement);
        g.rebuild();
        let extractor = Extractor::new(&g, &[first, second], &SizeCost);
        let mut memo = BuildMemo::default();
        let first = extractor.build_shared(&mut g, first, &mut memo);
        let second = extractor.build_shared(&mut g, second, &mut memo);
        assert_eq!(first.map(|node| g.display(node)).as_deref(), Some("sin(z)"));
        assert_eq!(
            second.map(|node| g.display(node)).as_deref(),
            Some("cos(z)")
        );
        assert_eq!(memo.built.get(&g.find(sum)), Some(&replacement));
    }

    #[test]
    fn closed_form_refuses_heavy_ops_until_reduced() {
        let mut g = Graph::new();
        let heavy = OpDescriptor::new("diff", Arity::Fixed(2)).flags(OpFlags::HEAVY);
        assert!(g.ops_mut().register(heavy).is_ok());
        let request = g.parse("diff(x^2, x) + 1").unwrap_or(NodeId::NONE);
        let ex = Extractor::new(&g, &[request], &ClosedForm);
        assert_eq!(ex.cost(&g, request), None);
        assert_eq!(ex.build(&mut g, request), None);
        assert!(
            Extractor::new(&g, &[request], &SizeCost)
                .cost(&g, request)
                .is_some()
        );

        let d = g.parse("diff(x^2, x)").unwrap_or(NodeId::NONE);
        let answer = g.parse("2*x").unwrap_or(NodeId::NONE);
        g.union(d, answer);
        g.rebuild();
        let ex = Extractor::new(&g, &[request], &ClosedForm);
        let out = ex.build(&mut g, request);
        assert_eq!(out.map(|n| g.display(n)).as_deref(), Some("2*x + 1"));
    }

    #[test]
    fn pinned_terms_are_returned_verbatim() {
        let mut g = Graph::new();
        assert!(
            g.ops_mut()
                .register(OpDescriptor::new("f", Arity::Fixed(1)))
                .is_ok()
        );
        let factored = g.parse("(a + b)^2").unwrap_or(NodeId::NONE);
        let expanded = g.parse("a^2 + 2*a*b + b^2").unwrap_or(NodeId::NONE);
        g.union(factored, expanded);
        g.pin(expanded);
        g.rebuild();
        let outer = g.parse("f((a + b)^2)").unwrap_or(NodeId::NONE);
        let ex = Extractor::new(&g, &[outer], &SizeCost);
        let out = ex.build(&mut g, outer);
        assert_eq!(
            out.map(|n| g.display(n)).as_deref(),
            Some("f(a^2 + 2*a*b + b^2)")
        );
        // A later pin does not displace the first.
        g.pin(factored);
        assert_eq!(g.pinned(g.find(factored)), Some(expanded));
    }

    #[test]
    fn cyclic_classes_terminate() {
        let mut g = Graph::new();
        assert!(
            g.ops_mut()
                .register(OpDescriptor::new("f", Arity::Fixed(1)))
                .is_ok()
        );
        let x = g.sym("x");
        let fx = g.parse("f(x)").unwrap_or(NodeId::NONE);
        // x = f(x): the class now contains a node whose child is the class.
        g.union(x, fx);
        g.rebuild();
        let ex = Extractor::new(&g, &[fx], &SizeCost);
        assert_eq!(ex.build(&mut g, fx), Some(x));
    }

    #[test]
    fn stale_extractor_fails_instead_of_looping() {
        let mut g = Graph::new();
        let term = g.parse("x * y").unwrap_or(NodeId::NONE);
        let ex = Extractor::new(&g, &[term], &SizeCost);
        // Merge the product with its own factor *after* extraction.
        let x = g.sym("x");
        g.union(term, x);
        g.rebuild();
        let out = ex.build(&mut g, term);
        assert!(out.is_none() || out == Some(x) || out == Some(term));
    }

    #[test]
    fn deep_terms_do_not_overflow_the_stack() {
        let mut g = Graph::new();
        let f = g
            .ops_mut()
            .register(OpDescriptor::new("f", Arity::Fixed(1)))
            .unwrap_or(crate::graph::OpId::NONE);
        let mut node = g.sym("x");
        for _ in 0..50_000 {
            node = g.node(f, &[node]);
        }
        let ex = Extractor::new(&g, &[node], &SizeCost);
        assert_eq!(ex.build(&mut g, node), Some(node));
        assert_eq!(ex.cost(&g, node), Some(150_003));
    }

    #[test]
    fn reachable_lists_roots_first_and_each_class_once() {
        let mut g = Graph::new();
        let root = g.parse("(a + b) * (a + b) * c").unwrap_or(NodeId::NONE);
        let classes = reachable(&g, &[root]);
        assert_eq!(classes.first(), Some(&g.find(root)));
        // root, a+b, a, b, c
        assert_eq!(classes.len(), 5);
    }

    /// Deterministic layered DAG with a few thousand distinct classes, used
    /// by the extraction benchmark below. A registered non-associative binary
    /// operator keeps the nodes from being flattened into one another, which
    /// is what a real mixed workload looks like.
    fn benchmark_graph() -> (Graph, NodeId) {
        let mut g = Graph::new();
        let op = g
            .ops_mut()
            .register(OpDescriptor::new("g", Arity::Fixed(2)))
            .unwrap_or(crate::graph::OpId::NONE);
        let mut nodes: Vec<NodeId> = (0..32).map(|i| g.sym(&format!("v{i}"))).collect();
        let mut state: u64 = 0x9e37_79b9_7f4a_7c15;
        let pick = |state: &mut u64| {
            *state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (*state >> 33) as usize
        };
        let mut last = nodes[0];
        for _ in 0..2_000 {
            // A chain of nested operators with a shared random subterm keeps
            // the graph deep *and* wide, like a simplification run.
            let b = nodes[pick(&mut state) % nodes.len()];
            last = g.node(op, &[last, b]);
            nodes.push(last);
        }
        (g, last)
    }

    /// Reports deterministic timings of the reachability and extraction hot
    /// paths. Timing is printed, never asserted on.
    ///
    /// Measured on a development machine in the `test` profile (opt-level 1),
    /// 100 runs over the 2032-class DAG below: before the class-indexed
    /// tables `Extractor::new` took 19.2 ms/run and `reachable` 449 µs/run;
    /// after them, 8.5 ms/run (2.25×) and 149 µs/run (3.0×).
    #[test]
    fn extraction_hot_path_timing_report() {
        use std::hint::black_box;
        use std::time::Instant;

        let (g, root) = benchmark_graph();
        let classes = reachable(&g, &[root]);
        let (nodes, reachable_classes) = (g.len(), classes.len());
        println!("benchmark graph: {nodes} nodes, {reachable_classes} reachable classes");
        assert!(classes.len() > 1_500, "{} classes", classes.len());

        let runs = 100_u32;
        let start = Instant::now();
        let mut cost = None;
        for _ in 0..runs {
            let extractor = Extractor::new(&g, &[root], &SizeCost);
            cost = extractor.cost(&g, root);
            black_box(&extractor);
        }
        let per_extract = start.elapsed() / runs;
        let start = Instant::now();
        let mut count = 0;
        for _ in 0..runs {
            count += black_box(reachable(&g, &[root])).len();
        }
        let per_reachable = start.elapsed() / runs;
        assert!(count > 0 && cost.is_some());
        let reachable_count = classes.len();
        println!(
            "hot path: {reachable_count} classes; Extractor::new {per_extract:?}/run; \
             reachable {per_reachable:?}/run"
        );
    }

    /// Registers a real-valued unary `sin` without the rules, for weight
    /// tests that must not depend on a rule set.
    fn register_sin(g: &mut Graph) -> crate::graph::OpId {
        g.ops_mut()
            .register(
                OpDescriptor::new("sin", Arity::Fixed(1))
                    .eval(|a| a.first().map_or(f64::NAN, |x| x.sin())),
            )
            .unwrap_or(crate::graph::OpId::NONE)
    }

    #[test]
    fn eval_cost_term_weights_follow_the_tape() {
        let mut g = Graph::new();
        let sin = register_sin(&mut g);
        let x = g.sym("x");
        let one = g.int(1);
        let two = g.int(2);
        let sin_x = g.node(sin, &[x]);
        let square = g.node(core::POW, &[x, two]);
        let sum = g.node(core::ADD, &[x, one]);
        let model = EvalCost::new();
        assert_eq!(model.term_cost(&g, x), Some(1), "parameter load");
        assert_eq!(
            model.term_cost(&g, sin_x),
            Some(11),
            "load plus a transcendental"
        );
        assert_eq!(
            model.term_cost(&g, square),
            Some(5),
            "load plus an integer power"
        );
        assert_eq!(model.term_cost(&g, sum), Some(3), "two loads plus an add");
        assert_eq!(model.cached_terms(), 4);
        // The extractor's per-node prices are the same instruction classes.
        assert_eq!(model.cost(&g, sum), Some(1));
        assert_eq!(model.cost(&g, square), Some(POW_INT));
        assert_eq!(model.cost(&g, sin_x), Some(TRANSCENDENTAL));
        assert_eq!(model.cost(&g, x), Some(LEAF));
        assert_eq!(model.cached_nodes(), 4);
    }

    #[test]
    fn eval_cost_prefers_a_cheaper_operation_where_size_ties() {
        let mut g = Graph::new();
        let x = g.sym("x");
        let two = g.int(2);
        // Both spellings have the same term size (operator + symbol + literal),
        // and only the evaluation cost separates a multiplication from a
        // power. The product is created first so that size alone — which
        // breaks ties towards the younger node — would pick the power.
        let product = g.node(core::MUL, &[x, two]);
        let square = g.node(core::POW, &[x, two]);
        g.union(product, square);
        g.rebuild();
        let by_size = Extractor::new(&g, &[product], &SizeCost);
        let by_eval = Extractor::new(&g, &[product], &EvalCost::new());
        assert_eq!(by_size.cost(&g, product), Some(5));
        assert_eq!(by_eval.cost(&g, product), Some(3));
        let size_term = by_size.build(&mut g, product).map(|n| g.display(n));
        let eval_term = by_eval.build(&mut g, product).map(|n| g.display(n));
        assert_eq!(
            size_term.as_deref(),
            Some("x^2"),
            "a size tie goes to the younger node"
        );
        assert_eq!(
            eval_term.as_deref(),
            Some("2*x"),
            "a multiplication is cheaper to evaluate than a power"
        );
    }

    #[test]
    fn eval_cost_agrees_with_size_cost_on_a_trivial_family() {
        let mut g = Graph::new();
        let (a, b, c) = (g.sym("a"), g.sym("b"), g.sym("c"));
        let small = g.node(core::ADD, &[a, b]);
        let large = g.node(core::ADD, &[a, b, c]);
        g.union(small, large);
        g.rebuild();
        let by_size = Extractor::new(&g, &[small], &SizeCost);
        let by_eval = Extractor::new(&g, &[small], &EvalCost::new());
        assert_eq!(
            by_size
                .build(&mut g, small)
                .map(|n| g.display(n))
                .as_deref(),
            Some("a + b")
        );
        assert_eq!(
            by_eval
                .build(&mut g, small)
                .map(|n| g.display(n))
                .as_deref(),
            Some("a + b")
        );
    }

    #[test]
    fn cached_eval_cost_extractions_are_identical() {
        let mut g = Graph::new();
        let x = g.sym("x");
        let y = g.sym("y");
        let product = g.node(core::MUL, &[x, y]);
        let two = g.int(2);
        let square = g.node(core::POW, &[x, two]);
        let model = EvalCost::new();
        let first = Extractor::new(&g, &[product], &model);
        let second = Extractor::new(&g, &[product], &model);
        assert!(model.cached_nodes() > 0, "the model caches node prices");
        let first_term = first.build(&mut g, product).map(|n| g.display(n));
        let second_term = second.build(&mut g, product).map(|n| g.display(n));
        assert_eq!(first_term, second_term);
        assert_eq!(first.cost(&g, product), second.cost(&g, product));
        // The class-level view uses the cached per-term lowerings.
        g.union(product, square);
        g.rebuild();
        assert!(model.class_cost(&g, product).is_some());
        let cached = model.class_cost(&g, product);
        assert_eq!(cached, model.class_cost(&g, product));
        assert!(model.cached_classes() >= 1 && model.cached_terms() >= 1);
    }

    #[test]
    fn eval_cost_benchmark_report() {
        use std::time::Instant;

        // A large term built from real arithmetic: a chain of products, sums
        // and powers with shared operands.
        let mut g = Graph::new();
        let mut nodes: Vec<NodeId> = (0..16).map(|i| g.sym(&format!("v{i}"))).collect();
        let mut state: u64 = 0x243f_6a88_85a3_08d3;
        let pick = |state: &mut u64| {
            *state ^= *state << 13;
            *state ^= *state >> 7;
            *state ^= *state << 17;
            (*state >> 11) as usize
        };
        let two = g.int(2);
        let three = g.int(3);
        let mut last = nodes[0];
        for i in 0..1_500 {
            let b = nodes[pick(&mut state) % nodes.len()];
            last = match i % 4 {
                | 0 => g.node(core::ADD, &[last, b]),
                | 1 => g.node(core::MUL, &[last, b]),
                | 2 => g.node(core::POW, &[last, two]),
                | _ => {
                    let scaled = g.node(core::MUL, &[b, three]);
                    g.node(core::ADD, &[last, scaled])
                },
            };
            nodes.push(last);
        }
        let model = EvalCost::new();
        let start = Instant::now();
        let cost = model.class_cost(&g, last);
        let first = start.elapsed();
        let start = Instant::now();
        let again = model.class_cost(&g, last);
        let cached = start.elapsed();
        assert_eq!(cost, again);
        let nodes = g.len();
        println!("EvalCost: {nodes} nodes, term cost {cost:?}; first {first:?}, cached {cached:?}");
    }
}
