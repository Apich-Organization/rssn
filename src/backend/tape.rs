//! # Tape IR
//!
//! The common input of every compiling backend: a typed SSA program over
//! `f64` registers with input, parameter and output tables. It is lowered
//! straight from the graph's DAG ([`lower`]) and optimised once
//! ([`Tape::optimise`]); the Cranelift JIT and the reference interpreters
//! below all consume it.
//!
//! Lowering undoes the canonical form of the engine, which only has
//! n-ary `add`/`mul` and `pow`:
//!
//! | graph form | instruction |
//! |---|---|
//! | `add(a, mul(-c, b))` | `Sub(a, c·b)` |
//! | `mul(-1, a)` | `Neg(a)` |
//! | `mul(a, pow(b, -k))` | `Div(a, b^k)` |
//! | `pow(x, n)`, small integer `n` | `PowI` (square-and-multiply) |
//! | `pow(x, k/2)`, `pow(x, k/3)` | `Sqrt` / `Cbrt` then `PowI` |
//! | n-ary `add`/`mul` | balanced pairwise trees (bounded rounding error) |
//!
//! Operators are matched first through the [`Lowering`]
//! attribute, then by name for the elementary functions, and otherwise
//! fall back to calling their [`EvalFn`] through a shim, so every
//! operator with scalar semantics compiles.
//!
//! Besides plain evaluation the same program can be interpreted over
//! dual numbers ([`Tape::gradient`]), with reverse accumulation for gradients
//! ([`Tape::gradient_reverse`] and [`Tape::vjp`]) and forward-over-reverse Hessian-vector products
//! ([`Tape::hessian_vector_product`]), over [`HyperDual`] numbers ([`Tape::hessian`],
//! forward-over-forward second derivatives) and over outward-rounded
//! intervals ([`Tape::enclose`]), which turns a numeric witness into a
//! rigorous enclosure.
//!
//! # Limitations
//!
//! * Second derivatives are exact for every instruction with an analytic
//!   rule: the arithmetic, the elementary functions, `atan2`, integer and
//!   real powers, and any composition of them. A full Hessian costs `n²`
//!   forward passes for `n` inputs ([`Tape::hessian`]). Reverse gradients and Hessian-vector
//!   products use one forward pass and one reverse sweep, with linear storage;
//!   no dense Hessian is needed for the latter.
//! * Opaque operators (`Call`, `Extern1`, `Extern2`) have no analytic
//!   second-order rule. Their values are exact and their first derivatives
//!   remain central differences (as in [`Tape::gradient`]), but the mixed
//!   hyper-dual component is NaN, so a Hessian that crosses one reports NaN
//!   instead of a differenced second derivative.
//! * The non-smooth intrinsics (`abs`, `floor`, `ceil`) report a zero second
//!   derivative everywhere, including at their kinks, where the derivative
//!   does not exist; the caller must know to stay away from them.
//! * A domain error (`ln` or `sqrt` of a negative number, `asin` outside
//!   `[-1, 1]`, ...) makes every component of the result NaN; a NaN value
//!   never carries a finite slope or curvature.
//! * Mixed higher derivatives are available as contractions through
//!   [`TaylorPlan::mixed_gradient`] or coefficient blocks via [`Tape::taylor_vjp`].
//!   The Taylor interpreter rejects ambiguous active branches and opaque calls.
//! * Interval rules cover the arithmetic, `exp`/`ln`, roots, `atan`, the
//!   trigonometric `sin`/`cos`/`tan`, their inverses, the hyperbolics and
//!   `abs`. `tan` and `atan2` are sound but deliberately loose where their
//!   domain breaks: a box containing a `tan` pole encloses the whole line, and
//!   a box that can reach the negative x axis encloses `[-π, π]`. Any other
//!   instruction in [`Tape::enclose`] returns the whole line, which is sound
//!   and says nothing.

mod autodiff;
mod contracts;
pub mod taylor;
pub use taylor::Linearization;
pub use taylor::TaylorError;
pub use taylor::TaylorFault;
pub use taylor::TaylorPlan;
pub use taylor::TaylorVjp;

use std::hash::Hash;
use std::hash::Hasher;

use num_traits::Signed;

use super::BackendError;
use super::Intrinsic;
use super::Lowering;
use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::SymbolId;
use crate::graph::op::EvalFn;
use crate::graph::op::core;

/// A register: the index of the instruction that produced it.
pub type Reg = u32;

/// Comparisons; they produce `1.0` or `0.0`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Cmp {
    /// `a < b`.
    Lt,
    /// `a <= b`.
    Le,
    /// `a > b`.
    Gt,
    /// `a >= b`.
    Ge,
    /// `a == b`.
    Eq,
    /// `a != b` (true for NaN operands).
    Ne,
}

/// One instruction of the tape.
#[derive(Clone, Copy, Debug)]
pub enum Inst {
    /// A constant.
    Const(f64),
    /// Input `i`.
    Input(u32),
    /// Parameter `i` (constant during a batch).
    Param(u32),
    /// `a + b`.
    Add(Reg, Reg),
    /// `a - b`.
    Sub(Reg, Reg),
    /// `a * b`.
    Mul(Reg, Reg),
    /// `a / b`.
    Div(Reg, Reg),
    /// `-a`.
    Neg(Reg),
    /// `a^n` for an integer `n`.
    PowI(Reg, i32),
    /// `a^b` (`powf`).
    PowF(Reg, Reg),
    /// An elementary function of one argument.
    Unary(Intrinsic, Reg),
    /// `atan2(a, b)`.
    Atan2(Reg, Reg),
    /// A comparison.
    Cmp(Cmp, Reg, Reg),
    /// `if c != 0 { a } else { b }`.
    Select(Reg, Reg, Reg),
    /// A call of an operator's scalar semantics: the function and the
    /// range `args[start..start + len]` of argument registers.
    Call(EvalFn, u32, u32),
    /// An external C function of one argument.
    Extern1(extern "C" fn(f64) -> f64, Reg),
    /// An external C function of two arguments.
    Extern2(extern "C" fn(f64, f64) -> f64, Reg, Reg),
    /// `inputs[base + trunc(index)]`: one element of a tensor the caller has
    /// flattened into the input buffer.
    ///
    /// This is the load/index instruction. A tensor has no representation of
    /// its own on the tape — the tape is scalar — so indexing is expressed as
    /// an offset into the flat input buffer, with `base` the constant offset
    /// of the tensor and `index` a computed element offset. An index outside
    /// `[0, declared_inputs - base)` reads NaN, as does a missing input element,
    /// which is the same convention as every
    /// other out-of-range read here.
    Gather(u32, Reg),
}

/// A lowered program: instructions in dependency order, argument lists of
/// calls, and the output registers.
#[derive(Clone, Debug, Default)]
pub struct Tape {
    /// The instructions; register `r` is the value of `insts[r]`.
    pub insts: Vec<Inst>,
    /// Argument registers of [`Inst::Call`].
    pub args: Vec<Reg>,
    /// Number of inputs.
    pub inputs: usize,
    /// Number of parameters.
    pub params: usize,
    /// Output registers.
    pub outputs: Vec<Reg>,
}

// Full equality resolves hash collisions; all constant/function bit patterns
// and operand order are retained for the native cache.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
#[cfg(feature = "jit")]
pub(super) struct ProgramKey {
    inputs: usize,
    params: usize,
    insts: Vec<(u8, u64, u64, u64)>,
    args: Vec<Reg>,
    outputs: Vec<Reg>,
}

/// Floating-point relaxations the optimiser may apply (all off by default,
/// which keeps IEEE semantics and NaN propagation).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub struct FastMath {
    /// Reassociate n-ary sums and products freely.
    pub reassoc: bool,
    /// Replace `a / b` by `a * (1/b)` and share reciprocals.
    pub reciprocal: bool,
}

fn key_of(inst: &Inst) -> (u8, u64, u64, u64) {
    let r = |x: Reg| u64::from(x);
    match *inst {
        | Inst::Const(c) => (0, c.to_bits(), 0, 0),
        | Inst::Input(i) => (1, u64::from(i), 0, 0),
        | Inst::Param(i) => (2, u64::from(i), 0, 0),
        | Inst::Add(a, b) => (3, r(a.min(b)), r(a.max(b)), 0),
        | Inst::Sub(a, b) => (4, r(a), r(b), 0),
        | Inst::Mul(a, b) => (5, r(a.min(b)), r(a.max(b)), 0),
        | Inst::Div(a, b) => (6, r(a), r(b), 0),
        | Inst::Neg(a) => (7, r(a), 0, 0),
        | Inst::PowI(a, n) => (8, r(a), u64::from(n.cast_unsigned()), 0),
        | Inst::PowF(a, b) => (9, r(a), r(b), 0),
        | Inst::Unary(f, a) => (10, f as u64, r(a), 0),
        | Inst::Atan2(a, b) => (11, r(a), r(b), 0),
        | Inst::Cmp(c, a, b) => (12, c as u64, r(a), r(b)),
        | Inst::Select(c, a, b) => (13, r(c), r(a) << 32 | r(b), 0),
        | Inst::Call(f, s, l) => (14, f as usize as u64, u64::from(s), u64::from(l)),
        | Inst::Extern1(f, a) => (15, f as usize as u64, r(a), 0),
        | Inst::Extern2(f, a, b) => (16, f as usize as u64, r(a), r(b)),
        | Inst::Gather(base, i) => (17, u64::from(base), r(i), 0),
    }
}

/// Builds a tape with hash-consing of identical instructions.
struct Builder {
    tape: Tape,
    seen: crate::graph::id::FastMap<(u8, u64, u64, u64), Reg>,
}

impl Builder {
    fn push(
        &mut self,
        inst: Inst,
    ) -> Reg {
        // Calls with argument lists are keyed by their arguments too.
        let mut key = key_of(&inst);
        if let Inst::Call(_, start, len) = inst {
            let mut h = std::collections::hash_map::DefaultHasher::new();
            self.tape
                .args
                .get(start as usize..(start as usize).saturating_add(len as usize))
                .hash(&mut h);
            key.2 = h.finish();
        }
        if let Some(&r) = self.seen.get(&key) {
            return r;
        }
        let r = Reg::try_from(self.tape.insts.len()).unwrap_or(Reg::MAX);
        self.tape.insts.push(inst);
        self.seen.insert(key, r);
        r
    }

    fn constant(
        &mut self,
        c: f64,
    ) -> Reg {
        self.push(Inst::Const(c))
    }

    /// Balanced pairwise reduction.
    fn tree(
        &mut self,
        mut items: Vec<Reg>,
        combine: fn(Reg, Reg) -> Inst,
    ) -> Option<Reg> {
        while items.len() > 1 {
            let mut next = Vec::with_capacity(items.len().div_ceil(2));
            for pair in items.chunks(2) {
                match *pair {
                    | [a, b] => next.push(self.push(combine(a, b))),
                    | [a] => next.push(a),
                    | _ => {},
                }
            }
            items = next;
        }
        items.first().copied()
    }

    fn pow_int(
        &mut self,
        base: Reg,
        n: i64,
    ) -> Reg {
        match n {
            | 0 => self.constant(1.0),
            | 1 => base,
            | _ => self.push(Inst::PowI(base, i32::try_from(n).unwrap_or(i32::MAX))),
        }
    }
}

fn by_name(name: &str) -> Option<Intrinsic> {
    Some(match name {
        | "exp" => Intrinsic::Exp,
        | "ln" => Intrinsic::Ln,
        | "sin" => Intrinsic::Sin,
        | "cos" => Intrinsic::Cos,
        | "tan" => Intrinsic::Tan,
        | "asin" => Intrinsic::Asin,
        | "acos" => Intrinsic::Acos,
        | "atan" => Intrinsic::Atan,
        | "sinh" => Intrinsic::Sinh,
        | "cosh" => Intrinsic::Cosh,
        | "tanh" => Intrinsic::Tanh,
        | "asinh" => Intrinsic::Asinh,
        | "acosh" => Intrinsic::Acosh,
        | "atanh" => Intrinsic::Atanh,
        | "sqrt" => Intrinsic::Sqrt,
        | "abs" => Intrinsic::Abs,
        | "floor" => Intrinsic::Floor,
        | "ceil" => Intrinsic::Ceil,
        | "cbrt" => Intrinsic::Cbrt,
        | _ => return None,
    })
}

fn comparison(name: &str) -> Option<Cmp> {
    Some(match name {
        | "lt" => Cmp::Lt,
        | "le" => Cmp::Le,
        | "gt" => Cmp::Gt,
        | "ge" => Cmp::Ge,
        | "ne" => Cmp::Ne,
        | _ => return None,
    })
}

/// Lowers the concrete terms `roots` to one tape with an output per root,
/// as functions of `inputs` and `params` (in that order).
///
/// # Errors
/// An unbound symbol, a non-numeric literal or an operator without scalar
/// semantics.
pub fn lower(
    graph: &Graph,
    roots: &[NodeId],
    inputs: &[SymbolId],
    params: &[SymbolId],
) -> Result<Tape, BackendError> {
    let mut b = Builder {
        tape: Tape {
            inputs: inputs.len(),
            params: params.len(),
            ..Tape::default()
        },
        seen: crate::graph::id::FastMap::default(),
    };
    let mut slot: crate::graph::id::FastMap<NodeId, Reg> = crate::graph::id::FastMap::default();
    for &root in roots {
        let r = lower_node(graph, root, inputs, params, &mut b, &mut slot)?;
        b.tape.outputs.push(r);
    }
    Ok(b.tape)
}

/// A numeric literal of `node`, if it is one.
fn literal(
    graph: &Graph,
    node: NodeId,
) -> Option<f64> {
    graph.as_number(node).map(crate::graph::Number::to_f64)
}

fn lower_node(
    graph: &Graph,
    root: NodeId,
    inputs: &[SymbolId],
    params: &[SymbolId],
    b: &mut Builder,
    slot: &mut crate::graph::id::FastMap<NodeId, Reg>,
) -> Result<Reg, BackendError> {
    // Iterative post-order so that deep terms cannot overflow the stack.
    let mut stack = vec![(root, false)];
    while let Some((node, expanded)) = stack.pop() {
        if slot.contains_key(&node) {
            continue;
        }
        let children = graph.children(node);
        if !expanded && !children.is_empty() {
            stack.push((node, true));
            stack.extend(
                children
                    .iter()
                    .filter(|c| !slot.contains_key(c))
                    .map(|&c| (c, false)),
            );
            continue;
        }
        let reg = lower_one(graph, node, inputs, params, b, slot)?;
        slot.insert(node, reg);
    }
    slot.get(&root).copied().ok_or(BackendError::NotNumeric)
}

fn lower_one(
    graph: &Graph,
    node: NodeId,
    inputs: &[SymbolId],
    params: &[SymbolId],
    b: &mut Builder,
    slot: &crate::graph::id::FastMap<NodeId, Reg>,
) -> Result<Reg, BackendError> {
    if let Some(c) = literal(graph, node) {
        return Ok(b.constant(c));
    }
    if let Some(symbol) = graph.as_symbol(node) {
        if let Some(i) = inputs.iter().position(|&s| s == symbol) {
            return Ok(b.push(Inst::Input(u32::try_from(i).unwrap_or(u32::MAX))));
        }
        if let Some(i) = params.iter().position(|&s| s == symbol) {
            return Ok(b.push(Inst::Param(u32::try_from(i).unwrap_or(u32::MAX))));
        }
        return Err(BackendError::UnboundSymbol(
            graph.interner().symbol_name(symbol).to_owned(),
        ));
    }
    if graph.payload(node).is_some() {
        return Err(BackendError::NotNumeric);
    }
    let op = graph.op(node);
    let children = graph.children(node);
    let reg = |c: &NodeId| slot.get(c).copied().ok_or(BackendError::NotNumeric);
    let args: Vec<Reg> = children.iter().map(reg).collect::<Result<_, _>>()?;
    if op == core::ADD {
        let (mut positive, mut negative) = (Vec::new(), Vec::new());
        for &child in children {
            match negated(graph, child, b, slot)? {
                | Some(r) => negative.push(r),
                | None => positive.push(reg(&child)?),
            }
        }
        let p = b.tree(positive, Inst::Add);
        let n = b.tree(negative, Inst::Add);
        return Ok(match (p, n) {
            | (Some(p), Some(n)) => b.push(Inst::Sub(p, n)),
            | (Some(p), None) => p,
            | (None, Some(n)) => b.push(Inst::Neg(n)),
            | (None, None) => b.constant(0.0),
        });
    }
    if op == core::MUL {
        let (mut numerator, mut denominator, mut sign) = (Vec::new(), Vec::new(), false);
        for &child in children {
            if let Some(c) = literal(graph, child) {
                if c < 0.0 {
                    sign = !sign;
                    if (c + 1.0).abs() > 0.0 {
                        numerator.push(b.constant(-c));
                    }
                } else {
                    numerator.push(b.constant(c));
                }
                continue;
            }
            if let (true, &[base, e]) = (graph.op(child) == core::POW, graph.children(child))
                && let Some(k) = literal(graph, e).filter(|k| *k < 0.0)
            {
                let base = reg(&base)?;
                denominator.push(power(graph, b, base, e, -k));
                continue;
            }
            numerator.push(reg(&child)?);
        }
        let n = b
            .tree(numerator, Inst::Mul)
            .unwrap_or_else(|| b.constant(1.0));
        let value = match b.tree(denominator, Inst::Mul) {
            | Some(d) => b.push(Inst::Div(n, d)),
            | None => n,
        };
        return Ok(if sign {
            b.push(Inst::Neg(value))
        } else {
            value
        });
    }
    if op == core::POW {
        let (&[base_node, e], [base, exponent]) = (children, args.as_slice()) else {
            return Err(BackendError::NoSemantics("pow".to_owned()));
        };
        let _ = base_node;
        return match literal(graph, e) {
            | Some(k) if k < 0.0 => {
                let positive = power(graph, b, *base, e, -k);
                let one = b.constant(1.0);
                Ok(b.push(Inst::Div(one, positive)))
            },
            | Some(k) => Ok(power(graph, b, *base, e, k)),
            | None => Ok(b.push(Inst::PowF(*base, *exponent))),
        };
    }
    let desc = graph.ops().get(op);
    if let Some(lowering) = graph.ops().attr::<Lowering>(op) {
        match (lowering, args.as_slice()) {
            | (Lowering::Intrinsic(f), &[a]) => return Ok(b.push(Inst::Unary(*f, a))),
            | (Lowering::Extern1(f), &[a]) => return Ok(b.push(Inst::Extern1(*f, a))),
            | (Lowering::Extern2(f), &[a, c]) => return Ok(b.push(Inst::Extern2(*f, a, c))),
            | (Lowering::Gather, &[_, offset]) => {
                // The tensor must be an input symbol: the tape has no other
                // way to name a buffer.
                let base = children
                    .first()
                    .copied()
                    .and_then(|tensor| graph.as_symbol(tensor))
                    .and_then(|symbol| inputs.iter().position(|&s| s == symbol));
                if let Some(base) = base {
                    return Ok(b.push(Inst::Gather(
                        u32::try_from(base).unwrap_or(u32::MAX),
                        offset,
                    )));
                }
            },
            | _ => {},
        }
    }
    let name: &str = &desc.name;
    match (by_name(name), comparison(name), name, args.as_slice()) {
        | (Some(f), _, _, &[a]) => return Ok(b.push(Inst::Unary(f, a))),
        | (_, Some(c), _, &[x, y]) => return Ok(b.push(Inst::Cmp(c, x, y))),
        | (_, _, "atan2", &[y, x]) => return Ok(b.push(Inst::Atan2(y, x))),
        | _ => {},
    }
    if op == core::EQ
        && let &[x, y] = args.as_slice()
    {
        return Ok(b.push(Inst::Cmp(Cmp::Eq, x, y)));
    }
    let f = desc
        .eval
        .ok_or_else(|| BackendError::NoSemantics(desc.name.to_string()))?;
    if args.is_empty() {
        // Constants such as `pi`.
        return Ok(b.constant(f(&[])));
    }
    let start = u32::try_from(b.tape.args.len()).unwrap_or(u32::MAX);
    b.tape.args.extend_from_slice(&args);
    Ok(b.push(Inst::Call(
        f,
        start,
        u32::try_from(args.len()).unwrap_or(u32::MAX),
    )))
}

/// `c · rest` for a summand `mul(c, rest...)` with a negative literal `c`:
/// the register of `|c| · rest`, else `None`.
fn negated(
    graph: &Graph,
    child: NodeId,
    b: &mut Builder,
    slot: &crate::graph::id::FastMap<NodeId, Reg>,
) -> Result<Option<Reg>, BackendError> {
    if let Some(c) = literal(graph, child) {
        return Ok((c < 0.0).then(|| b.constant(-c)));
    }
    if graph.op(child) != core::MUL {
        return Ok(None);
    }
    let factors = graph.children(child);
    let Some(c) = factors
        .iter()
        .find_map(|&f| literal(graph, f))
        .filter(|c| *c < 0.0)
    else {
        return Ok(None);
    };
    let mut rest = Vec::new();
    let mut skipped = false;
    let mut denominator = Vec::new();
    for &f in factors {
        if !skipped && literal(graph, f) == Some(c) {
            skipped = true;
            continue;
        }
        if let (true, &[base, e]) = (graph.op(f) == core::POW, graph.children(f))
            && let Some(k) = literal(graph, e).filter(|k| *k < 0.0)
        {
            let base = slot.get(&base).copied().ok_or(BackendError::NotNumeric)?;
            denominator.push(power(graph, b, base, e, -k));
            continue;
        }
        rest.push(slot.get(&f).copied().ok_or(BackendError::NotNumeric)?);
    }
    if (c + 1.0).abs() > 0.0 {
        rest.push(b.constant(-c));
    }
    let n = b.tree(rest, Inst::Mul).unwrap_or_else(|| b.constant(1.0));
    Ok(Some(match b.tree(denominator, Inst::Mul) {
        | Some(d) => b.push(Inst::Div(n, d)),
        | None => n,
    }))
}

/// `base^k` for a literal `k >= 0` (the node `e` gives its exact value).
fn power(
    graph: &Graph,
    b: &mut Builder,
    base: Reg,
    e: NodeId,
    k: f64,
) -> Reg {
    let exact = graph
        .as_number(e)
        .and_then(crate::graph::Number::to_rational)
        .map(|r| r.abs());
    if let Some(r) = exact {
        let (numer, denom) = (r.numer().clone(), r.denom().clone());
        if let (Ok(p), Ok(q)) = (i64::try_from(numer), i64::try_from(denom))
            && p <= 64
        {
            match q {
                | 1 => return b.pow_int(base, p),
                | 2 => {
                    let s = b.push(Inst::Unary(Intrinsic::Sqrt, base));
                    return b.pow_int(s, p);
                },
                | 3 => {
                    let s = b.push(Inst::Unary(Intrinsic::Cbrt, base));
                    return b.pow_int(s, p);
                },
                | _ => {},
            }
        }
    }
    let k = b.constant(k);
    b.push(Inst::PowF(base, k))
}

impl Tape {
    /// Constant folding, then dead-code elimination (registers renumbered).
    #[must_use]
    pub fn optimise(&self) -> Self {
        // Fold instructions whose operands are all constants.
        let mut folded = self.clone();
        let mut constants: Vec<Option<f64>> = Vec::with_capacity(folded.insts.len());
        for i in 0..folded.insts.len() {
            let inst = folded.insts.get(i).copied();
            let value = inst.and_then(|inst| {
                let operands = operands(&inst, &folded.args);
                if matches!(inst, Inst::Input(_) | Inst::Param(_) | Inst::Gather(..)) {
                    return None;
                }
                if let Inst::Const(c) = inst {
                    return Some(c);
                }
                let values: Option<Vec<f64>> = operands
                    .iter()
                    .map(|&r| constants.get(r as usize).copied().flatten())
                    .collect();
                let values = values?;
                Some(apply::<f64>(&inst, &values))
            });
            if let (Some(v), Some(slot)) = (value, folded.insts.get_mut(i)) {
                *slot = Inst::Const(v);
            }
            constants.push(value);
        }
        // Liveness from the outputs.
        let mut live = vec![false; folded.insts.len()];
        let mut work: Vec<Reg> = folded.outputs.clone();
        while let Some(r) = work.pop() {
            match live.get_mut(r as usize) {
                | Some(flag) if !*flag => {
                    *flag = true;
                    if let Some(inst) = folded.insts.get(r as usize) {
                        work.extend(operands(inst, &folded.args));
                    }
                },
                | _ => {},
            }
        }
        let mut map = vec![Reg::MAX; folded.insts.len()];
        let mut out = Self {
            inputs: folded.inputs,
            params: folded.params,
            ..Self::default()
        };
        for (i, inst) in folded.insts.iter().enumerate() {
            if !live.get(i).copied().unwrap_or(false) {
                continue;
            }
            let m = |r: Reg| map.get(r as usize).copied().unwrap_or(Reg::MAX);
            let renamed = match *inst {
                | Inst::Add(a, b) => Inst::Add(m(a), m(b)),
                | Inst::Sub(a, b) => Inst::Sub(m(a), m(b)),
                | Inst::Mul(a, b) => Inst::Mul(m(a), m(b)),
                | Inst::Div(a, b) => Inst::Div(m(a), m(b)),
                | Inst::Neg(a) => Inst::Neg(m(a)),
                | Inst::PowI(a, n) => Inst::PowI(m(a), n),
                | Inst::PowF(a, b) => Inst::PowF(m(a), m(b)),
                | Inst::Unary(f, a) => Inst::Unary(f, m(a)),
                | Inst::Atan2(a, b) => Inst::Atan2(m(a), m(b)),
                | Inst::Cmp(c, a, b) => Inst::Cmp(c, m(a), m(b)),
                | Inst::Select(c, a, b) => Inst::Select(m(c), m(a), m(b)),
                | Inst::Extern1(f, a) => Inst::Extern1(f, m(a)),
                | Inst::Extern2(f, a, b) => Inst::Extern2(f, m(a), m(b)),
                | Inst::Gather(base, index) => Inst::Gather(base, m(index)),
                | Inst::Call(f, start, len) => {
                    let new_start = u32::try_from(out.args.len()).unwrap_or(u32::MAX);
                    let range = start as usize..(start as usize).saturating_add(len as usize);
                    for &r in folded.args.get(range).unwrap_or(&[]) {
                        out.args.push(m(r));
                    }
                    Inst::Call(f, new_start, len)
                },
                | other => other,
            };
            if let Some(slot) = map.get_mut(i) {
                *slot = Reg::try_from(out.insts.len()).unwrap_or(Reg::MAX);
            }
            out.insts.push(renamed);
        }
        out.outputs = folded
            .outputs
            .iter()
            .map(|&r| map.get(r as usize).copied().unwrap_or(Reg::MAX))
            .collect();
        out
    }

    /// A structural hash, independent of node ids (for compilation caches).
    #[must_use]
    pub fn structural_hash(&self) -> u64 {
        let mut h = std::collections::hash_map::DefaultHasher::new();
        self.inputs.hash(&mut h);
        self.params.hash(&mut h);
        self.insts.len().hash(&mut h);
        for inst in &self.insts {
            contracts::ordered_key_of(inst).hash(&mut h);
        }
        self.args.hash(&mut h);
        self.outputs.hash(&mut h);
        h.finish()
    }

    /// Builds a tape that selects one of `sources` input columns.
    ///
    /// Input zero supplies a zero-based offset and the remaining inputs hold
    /// the sources. [`Inst::Gather`] defines the offset and missing-value rules.
    /// Returns `None` if there are no sources or the input count cannot be represented.
    #[must_use]
    pub fn column_gather(sources: usize) -> Option<Self> {
        if sources == 0 || u32::try_from(sources).is_err() {
            return None;
        }
        Some(Self {
            insts: vec![Inst::Input(0), Inst::Gather(1, 0)],
            args: Vec::new(),
            inputs: sources.checked_add(1)?,
            params: 0,
            outputs: vec![1],
        })
    }

    /// Evaluates every output over an arbitrary number type.
    pub fn run<T: Scalar>(
        &self,
        inputs: &[T],
        params: &[T],
        values: &mut Vec<T>,
        out: &mut [T],
    ) {
        values.clear();
        let mut scratch: Vec<T> = Vec::new();
        for inst in &self.insts {
            let value = match *inst {
                | Inst::Input(i) => inputs.get(i as usize).copied().unwrap_or_else(T::nan),
                | Inst::Param(i) => params.get(i as usize).copied().unwrap_or_else(T::nan),
                | Inst::Gather(base, index) => {
                    let offset = values
                        .get(index as usize)
                        .copied()
                        .map_or(f64::NAN, T::to_f64);
                    gather_slot(base, offset, self.inputs)
                        .and_then(|slot| inputs.get(slot).copied())
                        .unwrap_or_else(T::nan)
                },
                | _ => apply_regs(inst, values, &self.args, &mut scratch),
            };
            values.push(value);
        }
        for (slot, &r) in out.iter_mut().zip(&self.outputs) {
            *slot = values.get(r as usize).copied().unwrap_or_else(T::nan);
        }
    }

    /// Whether any instruction invokes an opaque host callback (`Call`,
    /// `Extern1`, `Extern2`) whose side-effects or invocation order depend on
    /// sequential row ordering.
    pub(super) fn has_ordered_callbacks(&self) -> bool {
        self.insts
            .iter()
            .any(|inst| matches!(inst, Inst::Call(..) | Inst::Extern1(..) | Inst::Extern2(..)))
    }

    /// Evaluates the program at every row of a batch, column-wise.
    ///
    /// `columns[i][row]` is input `i` (a missing element reads NaN, like a
    /// missing input of [`Tape::eval`]); `out[k][row]` receives output `k`
    /// for `row < min(out lengths)`. Rows are processed in blocks of
    /// [`COLUMN_BLOCK`]: each instruction runs over a whole block before
    /// the next one, which turns the per-instruction dispatch of the scalar
    /// interpreter into one dispatch per block and lets the arithmetic
    /// vectorise. Large pure batches split independent row chunks across the
    /// active CPU pool while respecting cancellation and producing the exact
    /// same bits as [`Tape::eval`].
    pub fn eval_columns(
        &self,
        columns: &[&[f64]],
        params: &[f64],
        out: &mut [&mut [f64]],
    ) {
        use rayon::prelude::*;

        const PAR_BLOCK: usize = COLUMN_BLOCK * 16;
        const PAR_WORK_THRESHOLD: usize = 65_536;
        let rows = out.iter().map(|o| o.len()).min().unwrap_or(0);
        if rows == 0 || self.outputs.is_empty() || crate::cancellation::is_cancelled() {
            return;
        }
        let can_par = !self.has_ordered_callbacks()
            && rows.saturating_mul(self.insts.len()) >= PAR_WORK_THRESHOLD
            && crate::execution::should_split(rows.div_ceil(PAR_BLOCK), 2);
        if !can_par {
            self.eval_columns_range(columns, params, out, 0, rows);
            return;
        }
        if out.len() == 1 {
            if let Some(single) = out.first_mut()
                && let Some(slice) = single.get_mut(..rows)
            {
                crate::kernels::par::for_chunks_mut(slice, PAR_BLOCK, 2, |chunk_idx, chunk_out| {
                    let row_offset = chunk_idx.saturating_mul(PAR_BLOCK);
                    let chunk_rows = chunk_out.len();
                    self.eval_columns_range(
                        columns,
                        params,
                        &mut [chunk_out],
                        row_offset,
                        chunk_rows,
                    );
                });
            }
            return;
        }
        let n_chunks = rows.div_ceil(PAR_BLOCK);
        let mut chunk_cols: Vec<Vec<&mut [f64]>> = (0..n_chunks)
            .map(|_| Vec::with_capacity(out.len()))
            .collect();
        for col in out.iter_mut() {
            let Some(mut rest) = col.get_mut(..rows) else {
                return;
            };
            for chunk in &mut chunk_cols {
                let take = PAR_BLOCK.min(rest.len());
                let (head, tail) = rest.split_at_mut(take);
                chunk.push(head);
                rest = tail;
            }
        }
        let cancellation = crate::cancellation::current();
        chunk_cols.par_iter_mut().enumerate().for_each_init(
            || crate::cancellation::install_optional(cancellation.clone()),
            |_, (chunk_idx, cols)| {
                let row_offset = chunk_idx.saturating_mul(PAR_BLOCK);
                let chunk_rows = cols.first().map_or(0, |c| c.len());
                self.eval_columns_range(columns, params, cols, row_offset, chunk_rows);
            },
        );
    }

    fn eval_columns_range(
        &self,
        columns: &[&[f64]],
        params: &[f64],
        out: &mut [&mut [f64]],
        row_offset: usize,
        rows: usize,
    ) {
        static NAN_BLOCK: [f64; COLUMN_BLOCK] = [f64::NAN; COLUMN_BLOCK];
        if rows == 0 || self.outputs.is_empty() {
            return;
        }
        let stride = rows.min(COLUMN_BLOCK);
        let register_slots = self.insts.len().saturating_mul(stride);
        let mut pooled = crate::kernels::reuse::f64_scratch(register_slots);
        pooled.resize(register_slots, 0.0);
        let regs = pooled.as_mut_slice();
        let mut v: Vec<f64> = Vec::new();
        let mut row0 = 0_usize;
        while row0 < rows {
            if crate::cancellation::is_cancelled() {
                return;
            }
            let n = stride.min(rows.saturating_sub(row0));
            let abs_row0 = row_offset.saturating_add(row0);
            for (r, inst) in self.insts.iter().enumerate() {
                let reg_offset = r.saturating_mul(stride);
                let (before, after) = regs.split_at_mut(reg_offset);
                let Some(dst) = after.get_mut(..n) else {
                    continue;
                };
                let nan_slice = NAN_BLOCK.get(..n).unwrap_or(&[]);
                let src = |reg: Reg| -> &[f64] {
                    let start = (reg as usize).saturating_mul(stride);
                    // An out-of-range register reads as NaN, as in the generic
                    // arm: an empty slice would end the `zip` early and leave
                    // `dst` holding the previous block's values.
                    before
                        .get(start..start.saturating_add(n))
                        .unwrap_or(nan_slice)
                };
                match *inst {
                    | Inst::Const(c) => dst.fill(c),
                    | Inst::Param(i) => {
                        dst.fill(params.get(i as usize).copied().unwrap_or(f64::NAN));
                    },
                    | Inst::Input(i) => {
                        let column = columns.get(i as usize).copied().unwrap_or(&[]);
                        if let Some(block) = column.get(abs_row0..abs_row0.saturating_add(n)) {
                            dst.copy_from_slice(block);
                        } else {
                            for (k, d) in dst.iter_mut().enumerate() {
                                *d = column
                                    .get(abs_row0.saturating_add(k))
                                    .copied()
                                    .unwrap_or(f64::NAN);
                            }
                        }
                    },
                    | Inst::Add(a, b) => eval_binary_slice(dst, src(a), src(b), |x, y| x + y),
                    | Inst::Sub(a, b) => eval_binary_slice(dst, src(a), src(b), |x, y| x - y),
                    | Inst::Mul(a, b) => eval_binary_slice(dst, src(a), src(b), |x, y| x * y),
                    | Inst::Div(a, b) => eval_binary_slice(dst, src(a), src(b), |x, y| x / y),
                    | Inst::Neg(a) => eval_unary_slice(dst, src(a), |x| -x),
                    | Inst::PowI(a, k) => eval_powi_slice(dst, src(a), k),
                    | Inst::PowF(a, b) => {
                        eval_binary_slice(dst, src(a), src(b), <f64 as Scalar>::powf);
                    },
                    | Inst::Unary(f, a) => {
                        match f {
                            | Intrinsic::Sqrt => eval_unary_slice(dst, src(a), f64::sqrt),
                            | Intrinsic::Abs => eval_unary_slice(dst, src(a), f64::abs),
                            | Intrinsic::Floor => eval_unary_slice(dst, src(a), f64::floor),
                            | Intrinsic::Ceil => eval_unary_slice(dst, src(a), f64::ceil),
                            | other => eval_unary_slice(dst, src(a), |x| other.apply(x)),
                        }
                    },
                    | Inst::Atan2(a, b) => {
                        eval_binary_slice(dst, src(a), src(b), <f64 as Scalar>::atan2);
                    },
                    | Inst::Cmp(c, a, b) => {
                        match c {
                            | Cmp::Lt => eval_binary_slice(dst, src(a), src(b), |x, y| bit(x < y)),
                            | Cmp::Le => {
                                eval_binary_slice(dst, src(a), src(b), |x, y| bit(x <= y));
                            },
                            | Cmp::Gt => eval_binary_slice(dst, src(a), src(b), |x, y| bit(x > y)),
                            | Cmp::Ge => {
                                eval_binary_slice(dst, src(a), src(b), |x, y| bit(x >= y));
                            },
                            | Cmp::Eq => {
                                eval_binary_slice(dst, src(a), src(b), |x, y| {
                                    bit(compare_f64(x, Cmp::Eq, y))
                                });
                            },
                            | Cmp::Ne => {
                                eval_binary_slice(dst, src(a), src(b), |x, y| {
                                    bit(compare_f64(x, Cmp::Ne, y))
                                });
                            },
                        }
                    },
                    | Inst::Select(c, a, b) => {
                        eval_select_slice(dst, src(c), src(a), src(b));
                    },
                    | Inst::Gather(base, index) => {
                        for (k, (d, &offset)) in dst.iter_mut().zip(src(index)).enumerate() {
                            *d = gather_slot(base, offset, self.inputs)
                                .and_then(|slot| columns.get(slot)?.get(abs_row0.saturating_add(k)))
                                .copied()
                                .unwrap_or(f64::NAN);
                        }
                    },
                    | _ => {
                        with_operands(inst, &self.args, |ops| {
                            let mut stack = [0.0_f64; 8];
                            if let Some(buf) = stack.get_mut(..ops.len()) {
                                for (k, d) in dst.iter_mut().enumerate() {
                                    for (slot, &o) in buf.iter_mut().zip(ops) {
                                        *slot = before
                                            .get(
                                                (o as usize)
                                                    .saturating_mul(stride)
                                                    .saturating_add(k),
                                            )
                                            .copied()
                                            .unwrap_or(f64::NAN);
                                    }
                                    *d = apply(inst, buf);
                                }
                            } else {
                                for (k, d) in dst.iter_mut().enumerate() {
                                    v.clear();
                                    v.extend(ops.iter().map(|&o| {
                                        before
                                            .get(
                                                (o as usize)
                                                    .saturating_mul(stride)
                                                    .saturating_add(k),
                                            )
                                            .copied()
                                            .unwrap_or(f64::NAN)
                                    }));
                                    *d = apply(inst, &v);
                                }
                            }
                        });
                    },
                }
            }
            for (column, &r) in out.iter_mut().zip(&self.outputs) {
                let start = (r as usize).saturating_mul(stride);
                if let (Some(dst), Some(src)) = (
                    column.get_mut(row0..row0.saturating_add(n)),
                    regs.get(start..start.saturating_add(n)),
                ) {
                    dst.copy_from_slice(src);
                }
            }
            row0 = row0.saturating_add(n);
        }
    }

    /// Plain evaluation of every output.
    pub fn eval(
        &self,
        inputs: &[f64],
        params: &[f64],
        out: &mut [f64],
    ) {
        // This is the per-point path of every compiled function under the
        // interpreter backend (quadrature nodes, ODE right-hand sides,
        // objective evaluations), so the register file is reused per thread
        // instead of allocated per call. A nested evaluation (a `Call` whose
        // scalar semantics evaluate another tape) finds the buffer taken and
        // uses a fresh one.
        thread_local! {
            static REGISTERS: std::cell::RefCell<Vec<f64>> = const {
                std::cell::RefCell::new(Vec::new())
            };
        }
        REGISTERS.with(|registers| {
            match registers.try_borrow_mut() {
                | Ok(mut values) => self.run(inputs, params, &mut values, out),
                | Err(_) => {
                    let mut values = Vec::with_capacity(self.insts.len());
                    self.run(inputs, params, &mut values, out);
                },
            }
        });
    }

    /// The gradient of output `k` with respect to every input at `inputs`
    /// (forward mode, one pass per input).
    ///
    /// This reference path retains its floating-point evaluation order; use [`Self::gradient_reverse`] for
    /// one forward pass and one reverse sweep on large input spaces.
    #[must_use]
    pub fn gradient(
        &self,
        k: usize,
        inputs: &[f64],
        params: &[f64],
    ) -> Vec<f64> {
        let params: Vec<Dual> = params.iter().map(|&p| Dual(p, 0.0)).collect();
        let mut seeded: Vec<Dual> = inputs.iter().map(|&x| Dual(x, 0.0)).collect();
        let mut values = Vec::with_capacity(self.insts.len());
        let mut out = vec![Dual(0.0, 0.0); self.outputs.len()];
        let mut grad = Vec::with_capacity(inputs.len());
        for i in 0..inputs.len() {
            if let Some(slot) = seeded.get_mut(i) {
                slot.1 = 1.0;
            }
            self.run(&seeded, &params, &mut values, &mut out);
            grad.push(out.get(k).map_or(f64::NAN, |d| d.1));
            if let Some(slot) = seeded.get_mut(i) {
                slot.1 = 0.0;
            }
        }
        grad
    }

    /// The Hessian of output `k` with respect to every input at `inputs`,
    /// row-major (`n` rows of `n` entries), by hyper-dual arithmetic.
    ///
    /// Entry `(i, j)` is the `ε₁ε₂` component of a run whose two directions
    /// are seeded by `e_i` and `e_j`. Every entry is computed by its own
    /// pass, so symmetry is a property of the rules rather than of the
    /// assembly. The cost is `n²` forward passes for `n` inputs.
    ///
    /// Entries are NaN when the tape reaches an opaque operator
    /// (`Call`, `Extern1`, `Extern2`) or a domain error; see the module
    /// limitations. Large tapes with independent built-in instructions can
    /// evaluate rows concurrently in the active CPU pool.
    #[must_use]
    pub fn hessian(
        &self,
        k: usize,
        inputs: &[f64],
        params: &[f64],
    ) -> Vec<f64> {
        const BLOCK_ROWS: usize = 4;
        let n = inputs.len();
        if n == 0 {
            return Vec::new();
        }
        let params: Vec<_> = params.iter().copied().map(HyperDual::constant).collect();
        let cells = n.saturating_mul(n);
        let mut hessian = vec![0.0; cells];
        let fill_rows = |start: usize, rows: &mut [f64]| {
            let mut seeded: Vec<_> = inputs.iter().copied().map(HyperDual::constant).collect();
            let mut values = Vec::with_capacity(self.insts.len());
            let mut out = vec![HyperDual::nan(); self.outputs.len()];
            for (offset, row) in rows.chunks_exact_mut(n).enumerate() {
                let i = start + offset;
                seeded[i].d1 = 1.0;
                for (j, cell) in row.iter_mut().enumerate() {
                    seeded[j].d2 = 1.0;
                    self.run(&seeded, &params, &mut values, &mut out);
                    *cell = out.get(k).map_or(f64::NAN, |value| value.mixed());
                    seeded[j].d2 = 0.0;
                }
                seeded[i].d1 = 0.0;
            }
        };
        if cells.saturating_mul(self.insts.len()) >= 65_536
            && crate::execution::should_split(n.div_ceil(BLOCK_ROWS), 3)
            && !self
                .insts
                .iter()
                .any(|inst| matches!(inst, Inst::Call(..) | Inst::Extern1(..) | Inst::Extern2(..)))
        {
            crate::kernels::par::for_chunks_mut(&mut hessian, n * BLOCK_ROWS, 3, |block, rows| {
                fill_rows(block * BLOCK_ROWS, rows);
            });
        } else {
            fill_rows(0, &mut hessian);
        }
        hessian
    }

    /// Rigorous enclosures of every output over the input boxes `inputs`
    /// (interval arithmetic with outward rounding; calls of operator
    /// semantics without interval rules give the whole line).
    #[must_use]
    pub fn enclose(
        &self,
        inputs: &[Interval],
        params: &[Interval],
    ) -> Vec<Interval> {
        let mut values = Vec::with_capacity(self.insts.len());
        let mut out = vec![Interval::ENTIRE; self.outputs.len()];
        self.run(inputs, params, &mut values, &mut out);
        out
    }
}

fn operands(
    inst: &Inst,
    args: &[Reg],
) -> Vec<Reg> {
    with_operands(inst, args, <[Reg]>::to_vec)
}

fn with_operands<R>(
    inst: &Inst,
    args: &[Reg],
    use_regs: impl FnOnce(&[Reg]) -> R,
) -> R {
    match *inst {
        | Inst::Const(_) | Inst::Input(_) | Inst::Param(_) => use_regs(&[]),
        | Inst::Neg(a) | Inst::PowI(a, _) | Inst::Unary(_, a) | Inst::Extern1(_, a) => {
            use_regs(&[a])
        },
        | Inst::Add(a, b)
        | Inst::Sub(a, b)
        | Inst::Mul(a, b)
        | Inst::Div(a, b)
        | Inst::PowF(a, b)
        | Inst::Atan2(a, b)
        | Inst::Cmp(_, a, b)
        | Inst::Extern2(_, a, b) => use_regs(&[a, b]),
        | Inst::Select(c, a, b) => use_regs(&[c, a, b]),
        | Inst::Gather(_, index) => use_regs(&[index]),
        | Inst::Call(_, start, len) => {
            use_regs(
                args.get(start as usize..(start as usize).saturating_add(len as usize))
                    .unwrap_or(&[]),
            )
        },
    }
}

/// Number types a tape can be interpreted over.
pub trait Scalar: Copy + FromExtern {
    /// NaN (or the whole line).
    #[must_use]
    fn nan() -> Self;
    /// This number as a plain `f64`.
    ///
    /// Only [`Inst::Gather`] needs it: an element offset has to become an
    /// integer before the tape can read memory, and a dual number or an
    /// interval cannot index anything meaningfully. Those types therefore
    /// report a value that indexes nothing.
    fn to_f64(self) -> f64;
    /// A constant.
    #[must_use]
    fn constant(c: f64) -> Self;
    /// `a + b`.
    #[must_use]
    fn add(
        self,
        b: Self,
    ) -> Self;
    /// `a - b`.
    #[must_use]
    fn sub(
        self,
        b: Self,
    ) -> Self;
    /// `a * b`.
    #[must_use]
    fn mul(
        self,
        b: Self,
    ) -> Self;
    /// `a / b`.
    #[must_use]
    fn div(
        self,
        b: Self,
    ) -> Self;
    /// `-a`.
    #[must_use]
    fn neg(self) -> Self;
    /// `a^n`.
    #[must_use]
    fn powi(
        self,
        n: i32,
    ) -> Self;
    /// `a^b`.
    #[must_use]
    fn powf(
        self,
        b: Self,
    ) -> Self;
    /// An elementary function.
    #[must_use]
    fn unary(
        self,
        f: Intrinsic,
    ) -> Self;
    /// `atan2(self, x)`.
    #[must_use]
    fn atan2(
        self,
        x: Self,
    ) -> Self;
    /// A comparison (`1` or `0`).
    #[must_use]
    fn compare(
        self,
        c: Cmp,
        b: Self,
    ) -> Self;
    /// `if self != 0 { a } else { b }`.
    #[must_use]
    fn select(
        self,
        a: Self,
        b: Self,
    ) -> Self;
    /// A call of scalar semantics.
    fn call(
        f: EvalFn,
        args: &[Self],
    ) -> Self;
}

/// Rows per block of [`Tape::eval_columns`].
pub const COLUMN_BLOCK: usize = 256;

/// Shares the exponent control flow across eight rows while retaining each
/// row's square-and-multiply order from [`int_pow`].
#[inline]
pub(super) fn eval_powi_slice(
    dst: &mut [f64],
    src: &[f64],
    exponent: i32,
) {
    debug_assert_eq!(dst.len(), src.len());
    let magnitude = exponent.unsigned_abs();
    if magnitude == 0 {
        dst.fill(1.0);
        return;
    }

    let (inputs, input_tail) = src.as_chunks::<8>();
    let (outputs, output_tail) = dst.as_chunks_mut::<8>();
    let initial_squares = magnitude.trailing_zeros();
    let remaining = magnitude >> initial_squares;
    for (xs, ys) in inputs.iter().zip(outputs) {
        let mut power = *xs;
        for _ in 0..initial_squares {
            for value in &mut power {
                *value *= *value;
            }
        }
        // The first set bit initializes the accumulator without multiplying by 1.
        let mut result = power;
        let mut bits = remaining >> 1;
        while bits != 0 {
            for value in &mut power {
                *value *= *value;
            }
            if bits & 1 != 0 {
                for (value, factor) in result.iter_mut().zip(power) {
                    *value *= factor;
                }
            }
            bits >>= 1;
        }
        if exponent < 0 {
            result = result.map(|value| 1.0 / value);
        }
        *ys = result;
    }
    for (dst, &src) in output_tail.iter_mut().zip(input_tail) {
        *dst = int_pow(src, exponent);
    }
}

#[inline]
fn eval_unary_slice(
    dst: &mut [f64],
    src: &[f64],
    f: impl Fn(f64) -> f64,
) {
    let (d_chunks, d_rem) = dst.as_chunks_mut::<8>();
    let (s_chunks, s_rem) = src.as_chunks::<8>();
    for ([d0, d1, d2, d3, d4, d5, d6, d7], &[s0, s1, s2, s3, s4, s5, s6, s7]) in
        d_chunks.iter_mut().zip(s_chunks)
    {
        *d0 = f(s0);
        *d1 = f(s1);
        *d2 = f(s2);
        *d3 = f(s3);
        *d4 = f(s4);
        *d5 = f(s5);
        *d6 = f(s6);
        *d7 = f(s7);
    }
    for (d, &s) in d_rem.iter_mut().zip(s_rem) {
        *d = f(s);
    }
}

#[inline]
fn eval_binary_slice(
    dst: &mut [f64],
    lhs: &[f64],
    rhs: &[f64],
    f: impl Fn(f64, f64) -> f64,
) {
    let (d_chunks, d_rem) = dst.as_chunks_mut::<8>();
    let (l_chunks, l_rem) = lhs.as_chunks::<8>();
    let (r_chunks, r_rem) = rhs.as_chunks::<8>();
    for (
        ([d0, d1, d2, d3, d4, d5, d6, d7], &[l0, l1, l2, l3, l4, l5, l6, l7]),
        &[r0, r1, r2, r3, r4, r5, r6, r7],
    ) in d_chunks.iter_mut().zip(l_chunks).zip(r_chunks)
    {
        *d0 = f(l0, r0);
        *d1 = f(l1, r1);
        *d2 = f(l2, r2);
        *d3 = f(l3, r3);
        *d4 = f(l4, r4);
        *d5 = f(l5, r5);
        *d6 = f(l6, r6);
        *d7 = f(l7, r7);
    }
    for ((d, &l), &r) in d_rem.iter_mut().zip(l_rem).zip(r_rem) {
        *d = f(l, r);
    }
}

#[inline]
#[allow(clippy::single_call_fn, reason = "factored helper for readability")]
fn eval_select_slice(
    dst: &mut [f64],
    cond: &[f64],
    lhs: &[f64],
    rhs: &[f64],
) {
    let (d_chunks, d_rem) = dst.as_chunks_mut::<8>();
    let (c_chunks, c_rem) = cond.as_chunks::<8>();
    let (l_chunks, l_rem) = lhs.as_chunks::<8>();
    let (r_chunks, r_rem) = rhs.as_chunks::<8>();
    for (
        (
            ([d0, d1, d2, d3, d4, d5, d6, d7], &[c0, c1, c2, c3, c4, c5, c6, c7]),
            &[l0, l1, l2, l3, l4, l5, l6, l7],
        ),
        &[r0, r1, r2, r3, r4, r5, r6, r7],
    ) in d_chunks
        .iter_mut()
        .zip(c_chunks)
        .zip(l_chunks)
        .zip(r_chunks)
    {
        *d0 = <f64 as Scalar>::select(c0, l0, r0);
        *d1 = <f64 as Scalar>::select(c1, l1, r1);
        *d2 = <f64 as Scalar>::select(c2, l2, r2);
        *d3 = <f64 as Scalar>::select(c3, l3, r3);
        *d4 = <f64 as Scalar>::select(c4, l4, r4);
        *d5 = <f64 as Scalar>::select(c5, l5, r5);
        *d6 = <f64 as Scalar>::select(c6, l6, r6);
        *d7 = <f64 as Scalar>::select(c7, l7, r7);
    }
    for (((d, &c), &l), &r) in d_rem.iter_mut().zip(c_rem).zip(l_rem).zip(r_rem) {
        *d = <f64 as Scalar>::select(c, l, r);
    }
}

/// The input slot a `Gather(base, offset)` reads, if any.
///
/// Truncation, not rounding: an index is an offset, and a fractional one is
/// a bug in whatever produced it rather than a reason to read a
/// neighbouring element.
fn gather_slot(
    base: u32,
    offset: f64,
    inputs: usize,
) -> Option<usize> {
    if !offset.is_finite() {
        return None;
    }
    let offset = offset.trunc();
    if offset < 0.0 || offset > 1.0e18 {
        return None;
    }
    #[allow(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "precision/range checked by caller invariants"
    )]
    let offset = offset as usize;
    usize::try_from(base)
        .ok()
        .and_then(|base| base.checked_add(offset))
        .filter(|&slot| slot < inputs)
}

/// [`apply`] reading the operands straight from the register file: no
/// operand vector per instruction (the scalar interpreter's hot path).
fn apply_regs<T: Scalar>(
    inst: &Inst,
    values: &[T],
    args: &[Reg],
    scratch: &mut Vec<T>,
) -> T {
    let r = |reg: Reg| values.get(reg as usize).copied().unwrap_or_else(T::nan);
    match *inst {
        | Inst::Const(c) => T::constant(c),
        | Inst::Input(_) | Inst::Param(_) | Inst::Gather(..) => T::nan(),
        | Inst::Add(a, b) => r(a).add(r(b)),
        | Inst::Sub(a, b) => r(a).sub(r(b)),
        | Inst::Mul(a, b) => r(a).mul(r(b)),
        | Inst::Div(a, b) => r(a).div(r(b)),
        | Inst::Neg(a) => r(a).neg(),
        | Inst::PowI(a, n) => r(a).powi(n),
        | Inst::PowF(a, b) => r(a).powf(r(b)),
        | Inst::Unary(f, a) => r(a).unary(f),
        | Inst::Atan2(a, b) => r(a).atan2(r(b)),
        | Inst::Cmp(c, a, b) => r(a).compare(c, r(b)),
        | Inst::Select(c, a, b) => r(c).select(r(a), r(b)),
        | Inst::Call(f, start, len) => {
            scratch.clear();
            scratch.extend(
                args.get(start as usize..(start as usize).saturating_add(len as usize))
                    .unwrap_or(&[])
                    .iter()
                    .map(|&a| r(a)),
            );
            T::call(f, scratch)
        },
        | Inst::Extern1(f, a) => T::from_extern1(f, r(a)),
        | Inst::Extern2(f, a, b) => T::from_extern2(f, r(a), r(b)),
    }
}

fn apply<T: Scalar>(
    inst: &Inst,
    v: &[T],
) -> T {
    let get = |i: usize| v.get(i).copied().unwrap_or_else(T::nan);
    match *inst {
        | Inst::Const(c) => T::constant(c),
        | Inst::Input(_) | Inst::Param(_) | Inst::Gather(..) => T::nan(),
        | Inst::Add(..) => get(0).add(get(1)),
        | Inst::Sub(..) => get(0).sub(get(1)),
        | Inst::Mul(..) => get(0).mul(get(1)),
        | Inst::Div(..) => get(0).div(get(1)),
        | Inst::Neg(_) => get(0).neg(),
        | Inst::PowI(_, n) => get(0).powi(n),
        | Inst::PowF(..) => get(0).powf(get(1)),
        | Inst::Unary(f, _) => get(0).unary(f),
        | Inst::Atan2(..) => get(0).atan2(get(1)),
        | Inst::Cmp(c, ..) => get(0).compare(c, get(1)),
        | Inst::Select(..) => get(0).select(get(1), get(2)),
        | Inst::Call(f, ..) => T::call(f, v),
        | Inst::Extern1(f, _) => T::from_extern1(f, get(0)),
        | Inst::Extern2(f, ..) => T::from_extern2(f, get(0), get(1)),
    }
}

/// How a number type evaluates external functions.
pub trait FromExtern: Sized {
    /// `f(a)`.
    fn from_extern1(
        f: extern "C" fn(f64) -> f64,
        a: Self,
    ) -> Self;
    /// `f(a, b)`.
    fn from_extern2(
        f: extern "C" fn(f64, f64) -> f64,
        a: Self,
        b: Self,
    ) -> Self;
}

impl Intrinsic {
    /// The function on `f64`.
    #[must_use]
    pub fn apply(
        self,
        x: f64,
    ) -> f64 {
        match self {
            | Self::Exp => x.exp(),
            | Self::Ln => x.ln(),
            | Self::Sin => x.sin(),
            | Self::Cos => x.cos(),
            | Self::Tan => x.tan(),
            | Self::Asin => x.asin(),
            | Self::Acos => x.acos(),
            | Self::Atan => x.atan(),
            | Self::Sinh => x.sinh(),
            | Self::Cosh => x.cosh(),
            | Self::Tanh => x.tanh(),
            | Self::Asinh => x.asinh(),
            | Self::Acosh => x.acosh(),
            | Self::Atanh => x.atanh(),
            | Self::Sqrt => x.sqrt(),
            | Self::Abs => x.abs(),
            | Self::Floor => x.floor(),
            | Self::Ceil => x.ceil(),
            | Self::Cbrt => x.cbrt(),
        }
    }

    /// The derivative on `f64`.
    #[must_use]
    pub fn derivative(
        self,
        x: f64,
    ) -> f64 {
        match self {
            | Self::Exp => x.exp(),
            | Self::Ln => 1.0 / x,
            | Self::Sin => x.cos(),
            | Self::Cos => -x.sin(),
            | Self::Tan => 1.0 / (x.cos() * x.cos()),
            | Self::Asin => 1.0 / (1.0 - x * x).sqrt(),
            | Self::Acos => -1.0 / (1.0 - x * x).sqrt(),
            | Self::Atan => 1.0 / (1.0 + x * x),
            | Self::Sinh => x.cosh(),
            | Self::Cosh => x.sinh(),
            | Self::Tanh => 1.0 / (x.cosh() * x.cosh()),
            | Self::Asinh => 1.0 / (x * x + 1.0).sqrt(),
            | Self::Acosh => 1.0 / (x * x - 1.0).sqrt(),
            | Self::Atanh => 1.0 / (1.0 - x * x),
            | Self::Sqrt => 0.5 / x.sqrt(),
            | Self::Abs => x.signum(),
            | Self::Floor | Self::Ceil => 0.0,
            | Self::Cbrt => 1.0 / (3.0 * x.cbrt() * x.cbrt()),
        }
    }

    /// The second derivative on `f64`.
    ///
    /// These are the classical formulas. `abs`, `floor` and `ceil` report
    /// zero everywhere, including at their kinks, where the derivative does
    /// not exist.
    #[must_use]
    pub fn second_derivative(
        self,
        x: f64,
    ) -> f64 {
        match self {
            | Self::Exp => x.exp(),
            | Self::Ln => -1.0 / (x * x),
            | Self::Sin => -x.sin(),
            | Self::Cos => -x.cos(),
            | Self::Tan => {
                let c = x.cos();
                2.0 * x.sin() / (c * c * c)
            },
            | Self::Asin => {
                let u = 1.0 - x * x;
                x / (u * u.sqrt())
            },
            | Self::Acos => {
                let u = 1.0 - x * x;
                -x / (u * u.sqrt())
            },
            | Self::Atan => {
                let u = 1.0 + x * x;
                -2.0 * x / (u * u)
            },
            | Self::Sinh => x.sinh(),
            | Self::Cosh => x.cosh(),
            | Self::Tanh => {
                let c = x.cosh();
                -2.0 * x.tanh() / (c * c)
            },
            | Self::Asinh => {
                let u = x * x + 1.0;
                -x / (u * u.sqrt())
            },
            | Self::Acosh => {
                let u = x * x - 1.0;
                -x / (u * u.sqrt())
            },
            | Self::Atanh => {
                let u = 1.0 - x * x;
                2.0 * x / (u * u)
            },
            | Self::Sqrt => -1.0 / (4.0 * x * x.sqrt()),
            | Self::Abs | Self::Floor | Self::Ceil => 0.0,
            | Self::Cbrt => {
                let c = x.cbrt();
                -2.0 / (9.0 * c * c * c * c * c)
            },
        }
    }
}

const fn bit(b: bool) -> f64 {
    if b { 1.0 } else { 0.0 }
}

fn compare_f64(
    a: f64,
    c: Cmp,
    b: f64,
) -> bool {
    match c {
        | Cmp::Lt => a < b,
        | Cmp::Le => a <= b,
        | Cmp::Gt => a > b,
        | Cmp::Ge => a >= b,
        | Cmp::Eq => a.partial_cmp(&b) == Some(std::cmp::Ordering::Equal),
        | Cmp::Ne => a.partial_cmp(&b) != Some(std::cmp::Ordering::Equal),
    }
}

impl Scalar for f64 {
    fn nan() -> Self {
        Self::NAN
    }

    fn to_f64(self) -> f64 {
        self
    }

    fn constant(c: f64) -> Self {
        c
    }

    fn add(
        self,
        b: Self,
    ) -> Self {
        self + b
    }

    fn sub(
        self,
        b: Self,
    ) -> Self {
        self - b
    }

    fn mul(
        self,
        b: Self,
    ) -> Self {
        self * b
    }

    fn div(
        self,
        b: Self,
    ) -> Self {
        self / b
    }

    fn neg(self) -> Self {
        -self
    }

    fn powi(
        self,
        n: i32,
    ) -> Self {
        int_pow(self, n)
    }

    fn powf(
        self,
        b: Self,
    ) -> Self {
        Self::powf(self, b)
    }

    fn unary(
        self,
        f: Intrinsic,
    ) -> Self {
        f.apply(self)
    }

    fn atan2(
        self,
        x: Self,
    ) -> Self {
        Self::atan2(self, x)
    }

    fn compare(
        self,
        c: Cmp,
        b: Self,
    ) -> Self {
        bit(compare_f64(self, c, b))
    }

    fn select(
        self,
        a: Self,
        b: Self,
    ) -> Self {
        if (self - 0.0).abs() > 0.0 || self.is_nan() {
            a
        } else {
            b
        }
    }

    fn call(
        f: EvalFn,
        args: &[Self],
    ) -> Self {
        f(args)
    }
}

impl FromExtern for f64 {
    fn from_extern1(
        f: extern "C" fn(f64) -> f64,
        a: Self,
    ) -> Self {
        f(a)
    }

    fn from_extern2(
        f: extern "C" fn(f64, f64) -> f64,
        a: Self,
        b: Self,
    ) -> Self {
        f(a, b)
    }
}

/// `x^n` by square-and-multiply (the same sequence the JIT emits).
#[must_use]
pub fn int_pow(
    x: f64,
    n: i32,
) -> f64 {
    let mut e = n.unsigned_abs();
    let mut base = x;
    let mut acc: Option<f64> = None;
    while e > 0 {
        if e & 1 == 1 {
            acc = Some(acc.map_or(base, |a| a * base));
        }
        e >>= 1;
        if e > 0 {
            base *= base;
        }
    }
    let value = acc.unwrap_or(1.0);
    if n < 0 { 1.0 / value } else { value }
}

/// A dual number `a + b ε`, `ε² = 0`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Dual(pub f64, pub f64);

impl Scalar for Dual {
    fn nan() -> Self {
        Self(f64::NAN, f64::NAN)
    }

    /// The value, not the derivative: an index has no derivative.
    fn to_f64(self) -> f64 {
        self.0
    }

    fn constant(c: f64) -> Self {
        Self(c, 0.0)
    }

    fn add(
        self,
        b: Self,
    ) -> Self {
        Self(self.0 + b.0, self.1 + b.1)
    }

    fn sub(
        self,
        b: Self,
    ) -> Self {
        Self(self.0 - b.0, self.1 - b.1)
    }

    fn mul(
        self,
        b: Self,
    ) -> Self {
        Self(self.0 * b.0, self.0 * b.1 + self.1 * b.0)
    }

    fn div(
        self,
        b: Self,
    ) -> Self {
        Self(self.0 / b.0, (self.1 * b.0 - self.0 * b.1) / (b.0 * b.0))
    }

    fn neg(self) -> Self {
        Self(-self.0, -self.1)
    }

    fn powi(
        self,
        n: i32,
    ) -> Self {
        let (value, slope, _) = autodiff::integer_power_derivatives(self.0, n);
        Self(value, autodiff::product_unless_zero(self.1, slope))
    }

    fn powf(
        self,
        b: Self,
    ) -> Self {
        let value = self.0.powf(b.0);
        if value.is_nan() {
            return Self::nan();
        }
        let [dx, db, _, _, _] = autodiff::power_partials(self.0, b.0);
        Self(
            value,
            autodiff::product_unless_zero(self.1, dx) + autodiff::product_unless_zero(b.1, db),
        )
    }

    fn unary(
        self,
        f: Intrinsic,
    ) -> Self {
        Self(f.apply(self.0), f.derivative(self.0) * self.1)
    }

    fn atan2(
        self,
        x: Self,
    ) -> Self {
        let r2 = self.0 * self.0 + x.0 * x.0;
        Self(self.0.atan2(x.0), (x.0 * self.1 - self.0 * x.1) / r2)
    }

    fn compare(
        self,
        c: Cmp,
        b: Self,
    ) -> Self {
        Self(bit(compare_f64(self.0, c, b.0)), 0.0)
    }

    fn select(
        self,
        a: Self,
        b: Self,
    ) -> Self {
        if (self.0 - 0.0).abs() > 0.0 || self.0.is_nan() {
            a
        } else {
            b
        }
    }

    fn call(
        f: EvalFn,
        args: &[Self],
    ) -> Self {
        // Value exactly; directional derivative by central differences.
        let mut point: Vec<f64> = args.iter().map(|d| d.0).collect();
        let value = f(&point);
        let mut slope = 0.0;
        for (k, d) in args.iter().enumerate() {
            if d.1 == 0.0 {
                continue;
            }
            let h = 1e-6 * (1.0 + d.0.abs());
            if let Some(&orig) = point.get(k) {
                if let Some(slot) = point.get_mut(k) {
                    *slot = orig + h;
                }
                let up = f(&point);
                if let Some(slot) = point.get_mut(k) {
                    *slot = orig - h;
                }
                let down = f(&point);
                if let Some(slot) = point.get_mut(k) {
                    *slot = orig;
                }
                slope += (up - down) / (2.0 * h) * d.1;
            }
        }
        Self(value, slope)
    }
}

impl FromExtern for Dual {
    fn from_extern1(
        f: extern "C" fn(f64) -> f64,
        a: Self,
    ) -> Self {
        let h = 1e-6 * (1.0 + a.0.abs());
        Self(f(a.0), (f(a.0 + h) - f(a.0 - h)) / (2.0 * h) * a.1)
    }

    fn from_extern2(
        f: extern "C" fn(f64, f64) -> f64,
        a: Self,
        b: Self,
    ) -> Self {
        let (ha, hb) = (1e-6 * (1.0 + a.0.abs()), 1e-6 * (1.0 + b.0.abs()));
        let da = (f(a.0 + ha, b.0) - f(a.0 - ha, b.0)) / (2.0 * ha);
        let db = (f(a.0, b.0 + hb) - f(a.0, b.0 - hb)) / (2.0 * hb);
        Self(f(a.0, b.0), da * a.1 + db * b.1)
    }
}

/// A second-order hyper-dual number `a + b ε₁ + c ε₂ + d ε₁ε₂`, with
/// `ε₁² = ε₂² = 0` and `ε₁ε₂ ≠ 0`.
///
/// Seeding the two directions with unit vectors `e_i` and `e_j` makes the
/// `ε₁ε₂` component of `f(x)` the Hessian entry `∂²f/∂x_i∂x_j`. The value and
/// both first derivatives are carried exactly, so no step size enters and a
/// tiny second derivative is never differenced out of a large value.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HyperDual {
    v: f64,
    d1: f64,
    d2: f64,
    d12: f64,
}

impl HyperDual {
    /// `a + b ε₁ + c ε₂ + d ε₁ε₂`.
    #[must_use]
    pub const fn new(
        v: f64,
        d1: f64,
        d2: f64,
        d12: f64,
    ) -> Self {
        Self { v, d1, d2, d12 }
    }

    /// The value `a`.
    #[must_use]
    pub const fn value(self) -> f64 {
        self.v
    }

    /// The coefficient of `ε₁` (the first derivative along direction one).
    #[must_use]
    pub const fn first(self) -> f64 {
        self.d1
    }

    /// The coefficient of `ε₂` (the first derivative along direction two).
    #[must_use]
    pub const fn second(self) -> f64 {
        self.d2
    }

    /// The coefficient of `ε₁ε₂` (the mixed second derivative).
    #[must_use]
    pub const fn mixed(self) -> f64 {
        self.d12
    }
}

impl Scalar for HyperDual {
    fn nan() -> Self {
        Self {
            v: f64::NAN,
            d1: f64::NAN,
            d2: f64::NAN,
            d12: f64::NAN,
        }
    }

    /// The value, not a derivative: an index has no derivative.
    fn to_f64(self) -> f64 {
        self.v
    }

    fn constant(c: f64) -> Self {
        Self {
            v: c,
            d1: 0.0,
            d2: 0.0,
            d12: 0.0,
        }
    }

    fn add(
        self,
        b: Self,
    ) -> Self {
        Self {
            v: self.v + b.v,
            d1: self.d1 + b.d1,
            d2: self.d2 + b.d2,
            d12: self.d12 + b.d12,
        }
    }

    fn sub(
        self,
        b: Self,
    ) -> Self {
        Self {
            v: self.v - b.v,
            d1: self.d1 - b.d1,
            d2: self.d2 - b.d2,
            d12: self.d12 - b.d12,
        }
    }

    fn mul(
        self,
        b: Self,
    ) -> Self {
        Self {
            v: self.v * b.v,
            d1: self.v * b.d1 + self.d1 * b.v,
            d2: self.v * b.d2 + self.d2 * b.v,
            d12: self.v * b.d12 + self.d1 * b.d2 + self.d2 * b.d1 + self.d12 * b.v,
        }
    }

    fn div(
        self,
        b: Self,
    ) -> Self {
        let q = self.v / b.v;
        let d1 = (self.d1 * b.v - self.v * b.d1) / (b.v * b.v);
        let d2 = (self.d2 * b.v - self.v * b.d2) / (b.v * b.v);
        Self {
            v: q,
            d1,
            d2,
            d12: (self.d12 - d1 * b.d2 - d2 * b.d1 - q * b.d12) / b.v,
        }
    }

    fn neg(self) -> Self {
        Self {
            v: -self.v,
            d1: -self.d1,
            d2: -self.d2,
            d12: -self.d12,
        }
    }

    fn powi(
        self,
        n: i32,
    ) -> Self {
        let (value, slope, curve) = autodiff::integer_power_derivatives(self.v, n);
        let term = autodiff::product_unless_zero;
        Self {
            v: value,
            d1: term(self.d1, slope),
            d2: term(self.d2, slope),
            d12: term(self.d1 * self.d2, curve) + term(self.d12, slope),
        }
    }

    fn powf(
        self,
        b: Self,
    ) -> Self {
        let value = self.v.powf(b.v);
        if value.is_nan() {
            return Self::nan();
        }
        let [dx, db, dxx, dxb, dbb] = autodiff::power_partials(self.v, b.v);
        let term = autodiff::product_unless_zero;
        Self {
            v: value,
            d1: term(self.d1, dx) + term(b.d1, db),
            d2: term(self.d2, dx) + term(b.d2, db),
            d12: term(self.d12, dx)
                + term(b.d12, db)
                + term(self.d1 * self.d2, dxx)
                + term(self.d1 * b.d2 + self.d2 * b.d1, dxb)
                + term(b.d1 * b.d2, dbb),
        }
    }

    fn unary(
        self,
        f: Intrinsic,
    ) -> Self {
        let value = f.apply(self.v);
        if value.is_nan() {
            return Self::nan();
        }
        let slope = f.derivative(self.v);
        let curve = f.second_derivative(self.v);
        Self {
            v: value,
            d1: slope * self.d1,
            d2: slope * self.d2,
            d12: curve * self.d1 * self.d2 + slope * self.d12,
        }
    }

    fn atan2(
        self,
        x: Self,
    ) -> Self {
        let r2 = self.v * self.v + x.v * x.v;
        let value = self.v.atan2(x.v);
        if value.is_nan() {
            return Self::nan();
        }
        let d1 = (x.v * self.d1 - self.v * x.d1) / r2;
        let d2 = (x.v * self.d2 - self.v * x.d2) / r2;
        let r4 = r2 * r2;
        let f_yy = -2.0 * self.v * x.v / r4;
        let f_xx = 2.0 * self.v * x.v / r4;
        let f_xy = (self.v * self.v - x.v * x.v) / r4;
        Self {
            v: value,
            d1,
            d2,
            d12: f_yy * self.d1 * self.d2
                + f_xx * x.d1 * x.d2
                + f_xy * (self.d1 * x.d2 + x.d1 * self.d2)
                + (x.v / r2) * self.d12
                - (self.v / r2) * x.d12,
        }
    }

    fn compare(
        self,
        c: Cmp,
        b: Self,
    ) -> Self {
        Self::constant(bit(compare_f64(self.v, c, b.v)))
    }

    fn select(
        self,
        a: Self,
        b: Self,
    ) -> Self {
        if (self.v - 0.0).abs() > 0.0 || self.v.is_nan() {
            a
        } else {
            b
        }
    }

    fn call(
        f: EvalFn,
        args: &[Self],
    ) -> Self {
        // Values exactly; first derivatives by central differences, as for
        // `Dual`; no second-order rule, so the mixed component is NaN.
        let mut point: Vec<f64> = args.iter().map(|d| d.v).collect();
        let value = f(&point);
        let mut slope1 = 0.0;
        let mut slope2 = 0.0;
        for (k, d) in args.iter().enumerate() {
            if d.d1 == 0.0 && d.d2 == 0.0 {
                continue;
            }
            let h = 1e-6 * (1.0 + d.v.abs());
            if let Some(&orig) = point.get(k) {
                if let Some(slot) = point.get_mut(k) {
                    *slot = orig + h;
                }
                let up = f(&point);
                if let Some(slot) = point.get_mut(k) {
                    *slot = orig - h;
                }
                let down = f(&point);
                if let Some(slot) = point.get_mut(k) {
                    *slot = orig;
                }
                let derivative = (up - down) / (2.0 * h);
                slope1 += derivative * d.d1;
                slope2 += derivative * d.d2;
            }
        }
        Self {
            v: value,
            d1: slope1,
            d2: slope2,
            d12: f64::NAN,
        }
    }
}

impl FromExtern for HyperDual {
    fn from_extern1(
        f: extern "C" fn(f64) -> f64,
        a: Self,
    ) -> Self {
        let h = 1e-6 * (1.0 + a.v.abs());
        Self {
            v: f(a.v),
            d1: (f(a.v + h) - f(a.v - h)) / (2.0 * h) * a.d1,
            d2: (f(a.v + h) - f(a.v - h)) / (2.0 * h) * a.d2,
            d12: f64::NAN,
        }
    }

    fn from_extern2(
        f: extern "C" fn(f64, f64) -> f64,
        a: Self,
        b: Self,
    ) -> Self {
        let (ha, hb) = (1e-6 * (1.0 + a.v.abs()), 1e-6 * (1.0 + b.v.abs()));
        let da = (f(a.v + ha, b.v) - f(a.v - ha, b.v)) / (2.0 * ha);
        let db = (f(a.v, b.v + hb) - f(a.v, b.v - hb)) / (2.0 * hb);
        Self {
            v: f(a.v, b.v),
            d1: da * a.d1 + db * b.d1,
            d2: da * a.d2 + db * b.d2,
            d12: f64::NAN,
        }
    }
}

/// A closed interval `[lo, hi]` (NaN bounds mean "no information").
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Interval {
    /// Lower bound.
    pub lo: f64,
    /// Upper bound.
    pub hi: f64,
}

impl Interval {
    /// The whole line.
    pub const ENTIRE: Self = Self {
        lo: f64::NEG_INFINITY,
        hi: f64::INFINITY,
    };

    /// The degenerate interval `[x, x]`.
    #[must_use]
    pub const fn point(x: f64) -> Self {
        Self { lo: x, hi: x }
    }

    /// `[lo, hi]` widened by one ulp on each side.
    const fn outward(
        lo: f64,
        hi: f64,
    ) -> Self {
        if lo.is_nan() || hi.is_nan() {
            return Self::ENTIRE;
        }
        Self {
            lo: lo.next_down(),
            hi: hi.next_up(),
        }
    }

    /// Whether `x` lies in the interval.
    #[must_use]
    pub fn contains(
        &self,
        x: f64,
    ) -> bool {
        self.lo <= x && x <= self.hi
    }

    fn monotone(
        self,
        f: fn(f64) -> f64,
        increasing: bool,
    ) -> Self {
        let (a, b) = (f(self.lo), f(self.hi));
        if increasing {
            Self::outward(a, b)
        } else {
            Self::outward(b, a)
        }
    }

    fn contains_point_of(
        self,
        offset: f64,
        period: f64,
    ) -> bool {
        // Whether some x = offset + k period lies in [lo, hi].
        let k = ((self.lo - offset) / period).ceil();
        offset + k * period <= self.hi
    }
}

impl Scalar for Interval {
    fn nan() -> Self {
        Self::ENTIRE
    }

    /// The midpoint, which indexes nothing on its own; an interval index is
    /// not a thing a tape can do.
    fn to_f64(self) -> f64 {
        f64::midpoint(self.lo, self.hi)
    }

    fn constant(c: f64) -> Self {
        if c.is_finite() {
            Self::point(c)
        } else {
            Self { lo: c, hi: c }
        }
    }

    fn add(
        self,
        b: Self,
    ) -> Self {
        Self::outward(self.lo + b.lo, self.hi + b.hi)
    }

    fn sub(
        self,
        b: Self,
    ) -> Self {
        Self::outward(self.lo - b.hi, self.hi - b.lo)
    }

    fn mul(
        self,
        b: Self,
    ) -> Self {
        let p = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        if p.iter().any(|v| v.is_nan()) {
            return Self::ENTIRE;
        }
        Self::outward(
            p.iter().copied().fold(f64::INFINITY, f64::min),
            p.iter().copied().fold(f64::NEG_INFINITY, f64::max),
        )
    }

    fn div(
        self,
        b: Self,
    ) -> Self {
        if b.lo <= 0.0 && b.hi >= 0.0 {
            return Self::ENTIRE;
        }
        self.mul(
            Self {
                lo: 1.0 / b.hi,
                hi: 1.0 / b.lo,
            }
            .widen(),
        )
    }

    fn neg(self) -> Self {
        Self {
            lo: -self.hi,
            hi: -self.lo,
        }
    }

    fn powi(
        self,
        n: i32,
    ) -> Self {
        if n == 0 {
            return Self::point(1.0);
        }
        if n < 0 {
            return Self::point(1.0).div(self.powi(-n));
        }
        let (a, b) = (int_pow(self.lo, n), int_pow(self.hi, n));
        if n % 2 == 0 {
            if self.lo <= 0.0 && self.hi >= 0.0 {
                Self::outward(0.0, a.max(b)).clamp_low(0.0)
            } else {
                Self::outward(a.min(b), a.max(b))
            }
        } else {
            Self::outward(a, b)
        }
    }

    fn powf(
        self,
        b: Self,
    ) -> Self {
        // x^y = exp(y ln x) for x > 0.
        if self.lo <= 0.0 {
            return Self::ENTIRE;
        }
        b.mul(self.unary(Intrinsic::Ln)).unary(Intrinsic::Exp)
    }

    fn unary(
        self,
        f: Intrinsic,
    ) -> Self {
        use std::f64::consts::FRAC_PI_2;
        use std::f64::consts::PI;
        match f {
            | Intrinsic::Exp => self.monotone(f64::exp, true).clamp_low(0.0),
            | Intrinsic::Ln => {
                if self.hi <= 0.0 {
                    Self::ENTIRE
                } else {
                    Self {
                        lo: if self.lo <= 0.0 {
                            f64::NEG_INFINITY
                        } else {
                            self.lo.ln()
                        },
                        hi: self.hi.ln(),
                    }
                    .widen()
                }
            },
            | Intrinsic::Sqrt => {
                if self.hi < 0.0 {
                    Self::ENTIRE
                } else {
                    Self::outward(self.lo.max(0.0).sqrt(), self.hi.sqrt()).clamp_low(0.0)
                }
            },
            | Intrinsic::Cbrt => self.monotone(f64::cbrt, true),
            | Intrinsic::Atan => self.monotone(f64::atan, true),
            | Intrinsic::Sinh => self.monotone(f64::sinh, true),
            | Intrinsic::Tanh => self.monotone(f64::tanh, true),
            | Intrinsic::Asinh => self.monotone(f64::asinh, true),
            | Intrinsic::Floor => {
                Self {
                    lo: self.lo.floor(),
                    hi: self.hi.floor(),
                }
            },
            | Intrinsic::Ceil => {
                Self {
                    lo: self.lo.ceil(),
                    hi: self.hi.ceil(),
                }
            },
            | Intrinsic::Asin if self.lo >= -1.0 && self.hi <= 1.0 => {
                self.monotone(f64::asin, true)
            },
            | Intrinsic::Acos if self.lo >= -1.0 && self.hi <= 1.0 => {
                self.monotone(f64::acos, false)
            },
            | Intrinsic::Acosh if self.lo >= 1.0 => self.monotone(f64::acosh, true),
            | Intrinsic::Atanh if self.lo > -1.0 && self.hi < 1.0 => {
                self.monotone(f64::atanh, true)
            },
            | Intrinsic::Abs => {
                if self.lo >= 0.0 {
                    self
                } else if self.hi <= 0.0 {
                    self.neg()
                } else {
                    Self {
                        lo: 0.0,
                        hi: (-self.lo).max(self.hi),
                    }
                }
            },
            | Intrinsic::Cosh => {
                let (a, b) = (self.lo.cosh(), self.hi.cosh());
                let lo = if self.lo <= 0.0 && self.hi >= 0.0 {
                    1.0
                } else {
                    a.min(b)
                };
                Self::outward(lo, a.max(b))
            },
            | Intrinsic::Sin | Intrinsic::Cos => {
                let width = self.hi - self.lo;
                if !width.is_finite() || width >= 2.0 * PI {
                    return Self { lo: -1.0, hi: 1.0 };
                }
                // Periodic range reduction beyond 2*pi with outward error margin.
                let reduced = if self.lo.abs() > 2.0 * PI || self.hi.abs() > 2.0 * PI {
                    let tau = std::f64::consts::TAU;
                    let k = (self.lo / tau).floor();
                    let shift = k * tau;
                    let err = self.lo.abs().max(self.hi.abs()) * f64::EPSILON * 4.0;
                    let rlo = self.lo - shift - err;
                    let rhi = self.hi - shift + err;
                    if rhi - rlo >= tau {
                        return Self { lo: -1.0, hi: 1.0 };
                    }
                    Self { lo: rlo, hi: rhi }
                } else {
                    self
                };
                let g = if f == Intrinsic::Sin {
                    f64::sin
                } else {
                    f64::cos
                };
                let (a, b) = (g(reduced.lo), g(reduced.hi));
                let (max_at, min_at) = if f == Intrinsic::Sin {
                    (FRAC_PI_2, -FRAC_PI_2)
                } else {
                    (0.0, PI)
                };
                let hi = if reduced.contains_point_of(max_at, 2.0 * PI) {
                    1.0
                } else {
                    a.max(b)
                };
                let lo = if reduced.contains_point_of(min_at, 2.0 * PI) {
                    -1.0
                } else {
                    a.min(b)
                };
                Self::outward(lo, hi).clamp(-1.0, 1.0)
            },
            | Intrinsic::Tan => {
                let width = self.hi - self.lo;
                if !width.is_finite() || width >= PI {
                    return Self::ENTIRE;
                }
                // Periodic range reduction modulo pi with outward error margin.
                let reduced = if self.lo.abs() > PI || self.hi.abs() > PI {
                    let k = (self.lo / PI).floor();
                    let shift = k * PI;
                    let err = self.lo.abs().max(self.hi.abs()) * f64::EPSILON * 4.0;
                    let rlo = self.lo - shift - err;
                    let rhi = self.hi - shift + err;
                    if rhi - rlo >= PI {
                        return Self::ENTIRE;
                    }
                    Self { lo: rlo, hi: rhi }
                } else {
                    self
                };
                if reduced.contains_point_of(FRAC_PI_2, PI) {
                    return Self::ENTIRE;
                }
                reduced.monotone(f64::tan, true)
            },
            | _ => Self::ENTIRE,
        }
    }

    fn atan2(
        self,
        x: Self,
    ) -> Self {
        use std::f64::consts::PI;

        // `self` is `y`. The angle of a box is bounded by its corners whenever
        // the box stays in one branch: in the right half-plane `(x > 0)` the
        // function is continuous and monotone in each argument once the other
        // is fixed, and in the left half-plane it is monotone on a box that
        // does not cross `y = 0`. A box that can touch `x = 0` or cross the
        // negative x axis (the branch cut) reaches both signs of the full
        // range, so `[-π, π]` is the sound answer there — loose, but never
        // missing a value.
        if !(self.lo.is_finite() && self.hi.is_finite() && x.lo.is_finite() && x.hi.is_finite()) {
            return Self::ENTIRE;
        }
        let corners = [
            self.lo.atan2(x.lo),
            self.lo.atan2(x.hi),
            self.hi.atan2(x.lo),
            self.hi.atan2(x.hi),
        ];
        let lo = corners.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = corners.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        // Right half-plane (x > 0), strictly upper half-plane (y > 0), or
        // strictly lower half-plane (y < 0): atan2 is continuous and monotone
        // in each coordinate, so corners bound the range.
        if x.lo > 0.0 || self.lo > 0.0 || self.hi < 0.0 {
            return Self::outward(lo, hi).clamp(-PI, PI);
        }
        Self { lo: -PI, hi: PI }
    }

    fn compare(
        self,
        c: Cmp,
        b: Self,
    ) -> Self {
        let certain = match c {
            | Cmp::Lt => (self.hi < b.lo, self.lo >= b.hi),
            | Cmp::Le => (self.hi <= b.lo, self.lo > b.hi),
            | Cmp::Gt => (self.lo > b.hi, self.hi <= b.lo),
            | Cmp::Ge => (self.lo >= b.hi, self.hi < b.lo),
            | Cmp::Eq => (false, self.hi < b.lo || self.lo > b.hi),
            | Cmp::Ne => (self.hi < b.lo || self.lo > b.hi, false),
        };
        match certain {
            | (true, _) => Self::point(1.0),
            | (_, true) => Self::point(0.0),
            | _ => Self { lo: 0.0, hi: 1.0 },
        }
    }

    fn select(
        self,
        a: Self,
        b: Self,
    ) -> Self {
        if !self.contains(0.0) {
            a
        } else if self.lo == 0.0 && self.hi == 0.0 {
            b
        } else {
            Self {
                lo: a.lo.min(b.lo),
                hi: a.hi.max(b.hi),
            }
        }
    }

    fn call(
        f: EvalFn,
        args: &[Self],
    ) -> Self {
        // Degenerate arguments: the value, widened; otherwise no information.
        if args.iter().all(Self::is_point) {
            let point: Vec<f64> = args.iter().map(|a| a.lo).collect();
            let v = f(&point);
            return Self::outward(v, v);
        }
        Self::ENTIRE
    }
}

impl FromExtern for Interval {
    fn from_extern1(
        f: extern "C" fn(f64) -> f64,
        a: Self,
    ) -> Self {
        if a.is_point() {
            let v = f(a.lo);
            return Self::outward(v, v);
        }
        Self::ENTIRE
    }

    fn from_extern2(
        f: extern "C" fn(f64, f64) -> f64,
        a: Self,
        b: Self,
    ) -> Self {
        if a.is_point() && b.is_point() {
            let v = f(a.lo, b.lo);
            return Self::outward(v, v);
        }
        Self::ENTIRE
    }
}

impl Interval {
    /// Whether the interval is a single point.
    #[must_use]
    pub fn is_point(&self) -> bool {
        self.lo.total_cmp(&self.hi).is_eq()
    }

    const fn widen(self) -> Self {
        Self::outward(self.lo, self.hi)
    }

    const fn clamp_low(
        self,
        lo: f64,
    ) -> Self {
        Self {
            lo: self.lo.max(lo),
            hi: self.hi,
        }
    }

    const fn clamp(
        self,
        lo: f64,
        hi: f64,
    ) -> Self {
        Self {
            lo: self.lo.max(lo),
            hi: self.hi.min(hi),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::Engine;
    use crate::rules;

    fn tape(src: &str) -> Tape {
        let mut g = Graph::new();
        assert!(Engine::install(&mut g, &rules::standard()).is_ok());
        let root = g.parse(src).unwrap_or_else(|e| panic!("{e}"));
        let inputs = [g.interner_mut().symbol("x"), g.interner_mut().symbol("y")];
        lower(&g, &[root], &inputs, &[])
            .unwrap_or_else(|e| panic!("{e}"))
            .optimise()
    }

    fn tape_x(src: &str) -> Tape {
        let mut g = Graph::new();
        assert!(Engine::install(&mut g, &rules::standard()).is_ok());
        let root = g.parse(src).unwrap_or_else(|e| panic!("{e}"));
        let x = g.interner_mut().symbol("x");
        lower(&g, &[root], &[x], &[])
            .unwrap_or_else(|e| panic!("{e}"))
            .optimise()
    }

    fn hyper_seeded(
        t: &Tape,
        k: usize,
        inputs: &[f64],
        i: usize,
        j: usize,
    ) -> HyperDual {
        let seeded: Vec<HyperDual> = inputs
            .iter()
            .enumerate()
            .map(|(l, &x)| {
                HyperDual::new(
                    x,
                    if l == i { 1.0 } else { 0.0 },
                    if l == j { 1.0 } else { 0.0 },
                    0.0,
                )
            })
            .collect();
        let mut values = Vec::new();
        let mut out = vec![HyperDual::nan(); t.outputs.len()];
        t.run(&seeded, &[], &mut values, &mut out);
        out.get(k).copied().unwrap_or_else(HyperDual::nan)
    }

    #[test]
    fn canonical_forms_become_native_operations() {
        let t = tape("x - y");
        assert!(
            t.insts.iter().any(|i| matches!(i, Inst::Sub(..)))
                && !t.insts.iter().any(|i| matches!(i, Inst::Mul(..)))
        );
        let t = tape("x / y");
        assert!(
            t.insts.iter().any(|i| matches!(i, Inst::Div(..)))
                && !t.insts.iter().any(|i| matches!(i, Inst::PowF(..)))
        );
        let t = tape("x^(1/2) + y^(3/2) + x^5");
        assert_eq!(
            t.insts
                .iter()
                .filter(|i| matches!(i, Inst::Unary(Intrinsic::Sqrt, _)))
                .count(),
            2
        );
        assert!(!t.insts.iter().any(|i| matches!(i, Inst::PowF(..))));
        // Constants fold (`x + 0.0` stays: it maps -0.0 to +0.0).
        let t = tape("2^10*x + sin(0)");
        assert!(
            !t.insts
                .iter()
                .any(|i| matches!(i, Inst::Unary(..) | Inst::PowI(..))),
            "{:?}",
            t.insts
        );
    }

    #[test]
    fn gradients_by_forward_mode() {
        let t = tape("x^3*y + sin(x*y) + exp(y)/x");
        let (x, y) = (1.3, -0.4);
        let g = t.gradient(0, &[x, y], &[]);
        let dx = 3.0 * x * x * y + y * (x * y).cos() - y.exp() / (x * x);
        let dy = x.powi(3) + x * (x * y).cos() + y.exp() / x;
        assert!(
            (g[0] - dx).abs() < 1e-12 && (g[1] - dy).abs() < 1e-12,
            "{g:?}"
        );
    }

    #[test]
    fn special_functions_lower_to_direct_calls() {
        let mut g = Graph::new();
        assert!(crate::graph::Engine::install(&mut g, &crate::rules::standard()).is_ok());
        let root = g
            .parse("gamma(x) + erf(x) + besselj(1, x) + floor(x)")
            .unwrap_or_else(|e| panic!("{e}"));
        let x = g.interner_mut().symbol("x");
        let tape = lower(&g, &[root], &[x], &[])
            .unwrap_or_else(|e| panic!("{e}"))
            .optimise();
        assert!(
            !tape.insts.iter().any(|i| matches!(i, Inst::Call(..))),
            "{:?}",
            tape.insts
        );
        let mut out = [0.0];
        tape.eval(&[2.5], &[], &mut out);
        let want = 1.329_340_388_179_137 + 0.999_593_047_982_555 + 0.497_094_102_464_274_4 + 2.0;
        assert!((out[0] - want).abs() < 1e-12, "{}", out[0]);
    }

    #[test]
    fn interval_enclosures_are_rigorous() {
        let t = tape("x^2 - 2*x*y + sin(x) + exp(-y^2)");
        let boxed = [
            Interval { lo: 0.9, hi: 1.1 },
            Interval { lo: -0.2, hi: 0.3 },
        ];
        let enclosure = t.enclose(&boxed, &[]);
        let e = enclosure[0];
        let mut out = [0.0];
        for i in 0..=20 {
            for j in 0..=20 {
                let (x, y) = (0.9 + 0.01 * f64::from(i), -0.2 + 0.025 * f64::from(j));
                t.eval(&[x, y], &[], &mut out);
                assert!(e.contains(out[0]), "{} not in {e:?}", out[0]);
            }
        }
        // A sign decided rigorously: x^2 + 1 > 0 on any box.
        let positive =
            tape("x^2 + 1").enclose(&[Interval { lo: -5.0, hi: 3.0 }, Interval::point(0.0)], &[]);
        assert!(positive[0].lo > 0.0);
    }

    #[test]
    fn interval_tan_and_atan2_are_sound_across_poles_and_branches() {
        use std::f64::consts::FRAC_PI_2;
        use std::f64::consts::PI;

        let tangent = tape("tan(x)");
        let mut out = [0.0];
        // One monotone branch: a finite enclosure that contains every point of
        // the box, and is already tight enough to exclude the pole value.
        let branch =
            tangent.enclose(&[Interval { lo: -0.5, hi: 0.4 }, Interval::point(0.0)], &[])[0];
        assert!(branch.lo.is_finite() && branch.hi.is_finite(), "{branch:?}");
        for i in 0..=20 {
            let x = -0.5 + 0.045 * f64::from(i);
            tangent.eval(&[x, 0.0], &[], &mut out);
            assert!(branch.contains(out[0]), "{x}: {} not in {branch:?}", out[0]);
        }
        // Any box containing a pole has no finite enclosure; a width of one
        // period always does.
        for boxed in [
            [Interval { lo: 1.2, hi: 1.8 }, Interval::point(0.0)],
            [Interval { lo: 1.5, hi: 1.6 }, Interval::point(0.0)],
            [Interval { lo: -2.0, hi: 2.5 }, Interval::point(0.0)],
        ] {
            let enclosure = tangent.enclose(&boxed, &[])[0];
            assert!(
                enclosure.lo.is_infinite() && enclosure.hi.is_infinite(),
                "{enclosure:?}"
            );
        }

        // atan2 in the right half-plane: the tight continuous branch.
        let angle = tape("atan2(y, x)");
        let right = angle.enclose(&[Interval::point(1.0), Interval { lo: 0.5, hi: 1.0 }], &[])[0];
        assert!(right.lo > -FRAC_PI_2 && right.hi < FRAC_PI_2, "{right:?}");
        for i in 0..=20 {
            let y = 0.5 + 0.025 * f64::from(i);
            angle.eval(&[1.0, y], &[], &mut out);
            assert!(right.contains(out[0]), "{y}: {} not in {right:?}", out[0]);
        }
        // Left half-plane, one sign of y: still corner-tight.
        let left = angle.enclose(
            &[
                Interval { lo: -2.0, hi: -1.0 },
                Interval { lo: 0.5, hi: 1.5 },
            ],
            &[],
        )[0];
        assert!(left.hi <= PI && left.lo > FRAC_PI_2, "{left:?}");
        // A box crossing the negative x axis reaches both sides of the branch
        // cut: the whole angle range is the sound enclosure.
        let cut = angle.enclose(
            &[
                Interval { lo: -2.0, hi: -1.0 },
                Interval { lo: -1.0, hi: 1.0 },
            ],
            &[],
        )[0];
        assert!(cut.lo <= -PI && cut.hi >= PI, "{cut:?}");
        let whole = angle.enclose(
            &[
                Interval { lo: -1.0, hi: 1.0 },
                Interval { lo: -1.0, hi: 1.0 },
            ],
            &[],
        )[0];
        assert!(whole.lo <= -PI && whole.hi >= PI, "{whole:?}");
    }

    #[test]
    fn hyper_dual_first_derivatives_are_bit_identical() {
        let cases = [
            ("x^3*y + sin(x*y) + exp(y)/x", 1.3, -0.4),
            ("sin(exp(x^2))", 0.7, 0.0),
            ("(x^2+1)/(x+2)", 3.0, 0.0),
            ("ln(x) + atan2(y, x)", 1.9, 0.6),
        ];
        for (src, x, y) in cases {
            let t = tape(src);
            let dual = t.gradient(0, &[x, y], &[]);
            let hyper: Vec<f64> = (0..2)
                .map(|i| hyper_seeded(&t, 0, &[x, y], i, 0).first())
                .collect();
            assert_eq!(dual.len(), hyper.len());
            for (a, b) in dual.iter().zip(&hyper) {
                assert_eq!(
                    a.to_bits(),
                    b.to_bits(),
                    "{src}: Dual {a:?} != HyperDual {b:?}"
                );
            }
        }
    }

    #[test]
    fn second_derivatives_match_analytic() {
        let composition = |x: f64| {
            let g = (x * x).exp();
            let gp = 2.0 * x * g;
            let gpp = (2.0 + 4.0 * x * x) * g;
            -g.sin() * gp * gp + g.cos() * gpp
        };
        let cases: [(&str, f64, f64); 5] = [
            ("sin(x)", 0.7, -(0.7f64).sin()),
            ("exp(x)", 0.4, (0.4f64).exp()),
            ("ln(x)", 1.9, -1.0 / (1.9 * 1.9)),
            ("(x^2+1)/(x+2)", 3.0, 10.0 / 125.0),
            ("sin(exp(x^2))", 0.7, composition(0.7)),
        ];
        for (src, x, want) in cases {
            let t = tape_x(src);
            let h = t.hessian(0, &[x], &[]);
            let got = h.first().copied().unwrap_or(f64::NAN);
            let tol = 1e-12 * want.abs().max(1.0);
            assert!(
                (got - want).abs() <= tol,
                "{src} at {x}: got {got:.17e}, want {want:.17e}"
            );
        }
    }

    #[test]
    fn hessian_of_multivariate_function_is_analytic_and_symmetric() {
        let t = tape("x^2*y + sin(x*y)");
        let (x, y) = (1.2, -0.7);
        let h = t.hessian(0, &[x, y], &[]);
        let s = (x * y).sin();
        let c = (x * y).cos();
        let hxx = 2.0 * y - y * y * s;
        let hyy = -x * x * s;
        let hxy = 2.0 * x + c - x * y * s;
        let want = [hxx, hxy, hxy, hyy];
        for (got, want) in h.iter().zip(want) {
            assert!(
                (got - want).abs() <= 1e-12 * want.abs().max(1.0),
                "Hessian {h:?}, want {want:?}"
            );
        }
        let off = (h[1] - h[2]).abs();
        assert!(off <= 4e-15, "asymmetric off-diagonals: {off:.3e}");
    }

    #[test]
    fn second_derivative_is_exact_where_finite_differences_cancel() {
        let x = 1e-3;
        let t = tape_x("sin(x)");
        let ad = t.hessian(0, &[x], &[]).first().copied().unwrap_or(f64::NAN);
        let exact = -x.sin();
        let h = 1e-4;
        let fd = ((x + h).sin() - 2.0 * x.sin() + (x - h).sin()) / (h * h);
        let ad_error = (ad - exact).abs();
        let fd_error = (fd - exact).abs();
        let fd_relative = fd_error / exact.abs();
        println!(
            "sin''(1e-3): AD = {ad:.17e} (abs error {ad_error:.3e}); \
             FD(h=1e-4) = {fd:.17e} (abs error {fd_error:.3e}, \
             relative error {fd_relative:.3e})"
        );
        assert_eq!(ad.to_bits(), exact.to_bits(), "AD must be exact");
        assert!(
            fd_relative > 1e-12,
            "finite differences unexpectedly accurate: {fd_relative:.3e}"
        );
    }

    #[test]
    fn chain_rule_holds_to_second_order() {
        let x = 0.6;
        let t = tape_x("sin(exp(x^2))");
        let got = t.hessian(0, &[x], &[]).first().copied().unwrap_or(f64::NAN);
        let g = (x * x).exp();
        let gp = 2.0 * x * g;
        let gpp = (2.0 + 4.0 * x * x) * g;
        let f_gg = -g.sin();
        let f_g = g.cos();
        let want = f_gg * gp * gp + f_g * gpp;
        assert!(
            (got - want).abs() <= 1e-12 * want.abs().max(1.0),
            "f''(g)g'^2 + f'(g)g'': got {got:.17e}, want {want:.17e}"
        );
    }

    #[test]
    fn domain_errors_make_every_component_nan() {
        for (src, x) in [("ln(x)", -1.0), ("sqrt(x)", -1.0), ("asin(x)", 2.0)] {
            let t = tape_x(src);
            let d = hyper_seeded(&t, 0, &[x], 0, 0);
            assert!(d.value().is_nan(), "{src}({x}): value {}", d.value());
            assert!(d.first().is_nan(), "{src}({x}): d1 {}", d.first());
            assert!(d.second().is_nan(), "{src}({x}): d2 {}", d.second());
            assert!(d.mixed().is_nan(), "{src}({x}): d12 {}", d.mixed());
        }
    }

    #[test]
    fn eval_columns_reads_an_out_of_range_register_as_nan() {
        let tape = Tape {
            insts: vec![Inst::Input(0), Inst::Add(0, 99)],
            args: Vec::new(),
            inputs: 1,
            params: 0,
            outputs: vec![1],
        };
        // Two blocks, so a stale register file from the first would show.
        let rows = COLUMN_BLOCK * 2;
        let xs = vec![1.0; rows];
        let mut out = vec![7.0; rows];
        tape.eval_columns(&[&xs], &[], &mut [&mut out]);
        assert!(out.iter().all(|v| v.is_nan()), "{out:?}");
    }

    #[test]
    fn eval_columns_serial_and_parallel_match_scalar_bit_exact() {
        let mut g = Graph::new();
        assert!(Engine::install(&mut g, &rules::standard()).is_ok());
        let r0 = g
            .parse("sin(x) * exp(-y/4) + sqrt(abs(x - y) + 1) + (x^3 - y^2) / (1 + x^2)")
            .unwrap_or_else(|e| panic!("{e}"));
        let r1 = g
            .parse("atan2(y, x) + lt(x, y) * (x + 2)^(1/3) + p")
            .unwrap_or_else(|e| panic!("{e}"));
        let x = g.interner_mut().symbol("x");
        let y = g.interner_mut().symbol("y");
        let p = g.interner_mut().symbol("p");
        let base_tape = lower(&g, &[r0, r1], &[x, y], &[p])
            .unwrap_or_else(|e| panic!("{e}"))
            .optimise();
        // Also test Select + Gather edge cases in a larger (> 16 insts, > 4096 slots) tape.
        let mut big_insts = base_tape.insts.clone();
        let base_len = Reg::try_from(big_insts.len()).unwrap_or(0);
        let out0_reg = base_tape.outputs.first().copied().unwrap_or(0);
        let out1_reg = base_tape.outputs.get(1).copied().unwrap_or(0);
        big_insts.push(Inst::Const(1.0)); // base_len
        big_insts.push(Inst::Gather(0, base_len)); // base_len + 1 => input[1]
        big_insts.push(Inst::Select(out1_reg, out0_reg, base_len.saturating_add(1)));
        let tape = Tape {
            insts: big_insts,
            args: base_tape.args,
            inputs: 2,
            params: 1,
            outputs: vec![out0_reg, base_len.saturating_add(2)],
        };
        assert!(tape.insts.len().saturating_mul(COLUMN_BLOCK) > 4_096);

        let params = [0.625];
        for rows in [0_usize, 1, 7, 255, 256, 257, 4_096, 4_097, 9_217] {
            let mut xs: Vec<f64> = (0..rows)
                .map(|i| (f64::from(u32::try_from(i).unwrap_or(0)) * 0.037) - 3.5)
                .collect();
            let mut ys: Vec<f64> = (0..rows.saturating_sub(3))
                .map(|i| (f64::from(u32::try_from(i % 29).unwrap_or(0)) - 14.0) * 0.25)
                .collect();
            if rows > 6 {
                for (slot, val) in
                    xs.iter_mut()
                        .zip([f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -0.0])
                {
                    *slot = val;
                }
                if let Some(slot) = ys.get_mut(4) {
                    *slot = f64::NAN;
                }
                if let Some(slot) = ys.get_mut(5) {
                    *slot = -0.0;
                }
            }
            let mut scalar0 = Vec::with_capacity(rows);
            let mut scalar1 = Vec::with_capacity(rows);
            let single_tape = Tape {
                outputs: vec![out0_reg],
                ..tape.clone()
            };
            for row in 0..rows {
                let mut vals = [0.0; 2];
                let xi = xs.get(row).copied().unwrap_or(f64::NAN);
                let yi = ys.get(row).copied().unwrap_or(f64::NAN);
                tape.eval(&[xi, yi], &params, &mut vals);
                scalar0.push(vals[0]);
                scalar1.push(vals[1]);
            }
            for workers in [1_usize, 4] {
                let pool = rayon::ThreadPoolBuilder::new()
                    .num_threads(workers)
                    .build()
                    .unwrap_or_else(|e| panic!("{e}"));
                pool.install(|| {
                    let mut out0 = vec![-99.0; rows];
                    let mut out1 = vec![-99.0; rows];
                    tape.eval_columns(&[&xs, &ys], &params, &mut [&mut out0, &mut out1]);
                    for (row, ((&got0, &want0), (&got1, &want1))) in out0
                        .iter()
                        .zip(&scalar0)
                        .zip(out1.iter().zip(&scalar1))
                        .enumerate()
                    {
                        assert_eq!(
                            got0.to_bits(),
                            want0.to_bits(),
                            "rows={rows} workers={workers} row={row} out0"
                        );
                        assert_eq!(
                            got1.to_bits(),
                            want1.to_bits(),
                            "rows={rows} workers={workers} row={row} out1"
                        );
                    }
                    let mut single_out = vec![-99.0; rows];
                    single_tape.eval_columns(&[&xs, &ys], &params, &mut [&mut single_out]);
                    for (row, (&got, &want)) in single_out.iter().zip(&scalar0).enumerate() {
                        assert_eq!(
                            got.to_bits(),
                            want.to_bits(),
                            "rows={rows} workers={workers} row={row} single"
                        );
                    }
                });
            }
        }
    }

    #[test]
    fn eval_columns_stops_when_cancelled() {
        use std::sync::Arc;
        use std::sync::atomic::AtomicBool;
        use std::sync::atomic::Ordering;

        let t = tape("sin(x) + cos(y)");
        let rows = 512;
        let xs = vec![1.0; rows];
        let ys = vec![2.0; rows];
        let mut out = vec![42.0; rows];
        let token = Arc::new(AtomicBool::new(true));
        let _guard = crate::cancellation::install(Arc::clone(&token));
        t.eval_columns(&[&xs, &ys], &[], &mut [&mut out]);
        assert!(out.iter().all(|v| v.to_bits() == 42.0_f64.to_bits()));
        token.store(false, Ordering::Relaxed);
        t.eval_columns(&[&xs, &ys], &[], &mut [&mut out]);
        let mut expected = [0.0];
        t.eval(&[1.0, 2.0], &[], &mut expected);
        assert!(out.iter().all(|v| v.to_bits() == expected[0].to_bits()));
    }
}
