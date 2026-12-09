//! Full symbolic Gruntz algorithm for limits of exp-log and analytic expressions.
//!
//! Implements Gruntz's 1996 algorithm (`mrv`, `compare`, `rewrite`,
//! `mrv_leadterm`, and symbolic `sign`) with:
//! - Protected power normalization (`a^b -> exp(b * ln(a))`) without
//!   reversion by `elementary/exp-n-ln`.
//! - Generalized power series `GSeries` in `w -> 0+` supporting arbitrary
//!   symbolic exponents `w^c` and `ln(w) = logw` substitution.
//! - Analytic trig/hyperbolic support when arguments have finite limits.
//! - Variable lifting (`x -> exp(s)`) when `x` itself is in the MRV set.

#![allow(
    clippy::single_call_fn,
    clippy::too_many_arguments,
    clippy::too_many_lines,
    reason = "solver/kernel signature matches mathematical parameterization"
)]

use std::cmp::Ordering;
use std::collections::HashMap;
use std::collections::HashSet;

use num_bigint::BigInt;
use num_rational::BigRational;

use crate::graph::ClassId;
use crate::graph::Cx;
use crate::graph::Env;
use crate::graph::Facts;
use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::OpId;
use crate::graph::SymbolId;
use crate::graph::op::core;
use crate::rules::poly::best;
use crate::rules::poly::ratio;
use crate::rules::poly::repr::Gens;
use crate::rules::poly::repr::Limits;

use super::limits::Side;

/// Deepest recursion of the growth comparison.
const MAX_DEPTH: usize = 64;
/// Maximum total recursive steps per Gruntz invocation.
const MAX_STEPS: usize = 25_000;
/// Number of series terms retained in `GSeries`.
const SERIES_TERMS: usize = 4;
/// Extended series terms when cancellation occurs.
const SERIES_TERMS_EXTENDED: usize = 8;

/// Memoization and step-budget state for a single Gruntz limit call.
struct GruntzCtx {
    mrv_cache: HashMap<(ClassId, SymbolId), Option<Vec<NodeId>>>,
    limit_cache: HashMap<(ClassId, SymbolId), Option<NodeId>>,
    sign_cache: HashMap<(ClassId, SymbolId), Option<i8>>,
    const_sign_cache: HashMap<ClassId, Option<i8>>,
    zero_cache: HashMap<ClassId, bool>,
    exp_op: OpId,
    steps: usize,
}

impl GruntzCtx {
    fn new(exp_op: OpId) -> Self {
        Self {
            mrv_cache: HashMap::new(),
            limit_cache: HashMap::new(),
            sign_cache: HashMap::new(),
            const_sign_cache: HashMap::new(),
            zero_cache: HashMap::new(),
            exp_op,
            steps: 0,
        }
    }

    fn tick(&mut self) -> Option<()> {
        self.steps += 1;
        (self.steps <= MAX_STEPS).then_some(())
    }
}

/// The symbolic value `±∞` of an operator.
fn infinity(
    graph: &mut Graph,
    op: OpId,
    positive: bool,
) -> NodeId {
    let node = graph.node(op, &[]);
    if positive {
        node
    } else {
        let minus_one = graph.int(-1);
        graph.node(core::MUL, &[minus_one, node])
    }
}

/// `Some(true)` for `+∞`, `Some(false)` for `-∞`.
fn infinite_sign(
    graph: &Graph,
    op: OpId,
    node: NodeId,
) -> Option<bool> {
    if graph.op(node) == op {
        return Some(true);
    }
    if graph.op(node) == core::MUL {
        let children = graph.children(node);
        if children.len() == 2
            && children
                .iter()
                .any(|&c| graph.number_of(c).is_some_and(Number::is_negative))
            && children.iter().any(|&c| graph.op(c) == op)
        {
            return Some(false);
        }
    }
    None
}

fn depends(
    graph: &Graph,
    node: NodeId,
    symbol: SymbolId,
) -> bool {
    graph.depends_on(graph.find(node), symbol)
}

fn mul_of(
    graph: &mut Graph,
    factors: &[NodeId],
) -> NodeId {
    match factors {
        | [] => graph.int(1),
        | [only] => *only,
        | _ => graph.node(core::MUL, factors),
    }
}

fn pow_of(
    graph: &mut Graph,
    base: NodeId,
    exponent: NodeId,
) -> NodeId {
    graph.node(core::POW, &[base, exponent])
}

fn neg_of(
    graph: &mut Graph,
    a: NodeId,
) -> NodeId {
    let minus_one = graph.int(-1);
    graph.node(core::MUL, &[minus_one, a])
}

fn sub_of(
    graph: &mut Graph,
    a: NodeId,
    b: NodeId,
) -> NodeId {
    let neg_b = neg_of(graph, b);
    graph.node(core::ADD, &[a, neg_b])
}

fn div_of(
    graph: &mut Graph,
    a: NodeId,
    b: NodeId,
) -> NodeId {
    let minus_one = graph.int(-1);
    let inv_b = graph.node(core::POW, &[b, minus_one]);
    graph.node(core::MUL, &[a, inv_b])
}

fn neg_fast(
    graph: &mut Graph,
    a: NodeId,
) -> NodeId {
    if let Some(n) = graph.number_of(a) {
        return graph.num(n.neg());
    }
    if graph.op(a) == core::MUL {
        let cs = graph.children(a);
        if cs.len() == 2 {
            if graph
                .number_of(cs[0])
                .is_some_and(|n| n.to_i64() == Some(-1))
            {
                return cs[1];
            }
            if graph
                .number_of(cs[1])
                .is_some_and(|n| n.to_i64() == Some(-1))
            {
                return cs[0];
            }
        }
    }
    neg_of(graph, a)
}

fn add_fast(
    graph: &mut Graph,
    a: NodeId,
    b: NodeId,
) -> NodeId {
    if let (Some(na), Some(nb)) = (graph.number_of(a), graph.number_of(b)) {
        return graph.num(na.add(&nb));
    }
    if graph.number_of(a).is_some_and(Number::is_zero) {
        return b;
    }
    if graph.number_of(b).is_some_and(Number::is_zero) {
        return a;
    }
    graph.node(core::ADD, &[a, b])
}

fn sub_fast(
    graph: &mut Graph,
    a: NodeId,
    b: NodeId,
) -> NodeId {
    if let (Some(na), Some(nb)) = (graph.number_of(a), graph.number_of(b)) {
        return graph.num(na.add(&nb.neg()));
    }
    if graph.number_of(b).is_some_and(Number::is_zero) {
        return a;
    }
    let nb = neg_fast(graph, b);
    add_fast(graph, a, nb)
}

fn mul_fast(
    graph: &mut Graph,
    a: NodeId,
    b: NodeId,
) -> NodeId {
    if let (Some(na), Some(nb)) = (graph.number_of(a), graph.number_of(b)) {
        return graph.num(na.mul(&nb));
    }
    if graph.number_of(a).is_some_and(Number::is_zero)
        || graph.number_of(b).is_some_and(Number::is_zero)
    {
        return graph.int(0);
    }
    if graph.number_of(a).is_some_and(Number::is_one) {
        return b;
    }
    if graph.number_of(b).is_some_and(Number::is_one) {
        return a;
    }
    if graph.number_of(a).is_some_and(|n| n.to_i64() == Some(-1)) {
        return neg_fast(graph, b);
    }
    if graph.number_of(b).is_some_and(|n| n.to_i64() == Some(-1)) {
        return neg_fast(graph, a);
    }
    graph.node(core::MUL, &[a, b])
}

fn div_fast(
    graph: &mut Graph,
    a: NodeId,
    b: NodeId,
) -> NodeId {
    if let (Some(na), Some(nb)) = (graph.number_of(a), graph.number_of(b))
        && let Some(rec) = nb.recip()
    {
        return graph.num(na.mul(&rec));
    }
    if graph.number_of(a).is_some_and(Number::is_zero) {
        return graph.int(0);
    }
    if graph.number_of(b).is_some_and(Number::is_one) {
        return a;
    }
    if let Some(nb) = graph.number_of(b)
        && let Some(rec) = nb.recip()
    {
        let r_node = graph.num(rec);
        return mul_fast(graph, a, r_node);
    }
    div_of(graph, a, b)
}

/// Bindings for the free symbols other than the limit variable.
fn generic_env(
    graph: &Graph,
    node: NodeId,
    symbol: SymbolId,
) -> Env {
    let mut env = Env::numeric(0.0);
    for &other in graph.free_symbols(graph.find(node)) {
        if other != symbol {
            env.bind(other, 2.0 + f64::from(other.raw() % 5));
        }
    }
    env
}

/// Small positive bindings to avoid `f64` overflow in nested exponentials.
fn small_probe_env(
    graph: &Graph,
    node: NodeId,
) -> Env {
    let mut env = Env::numeric(0.0);
    for &other in graph.free_symbols(graph.find(node)) {
        env.bind(other, 1.07 + 0.03 * f64::from(other.raw() % 5));
    }
    env
}

/// Evaluates `node` numerically with overflow fallback to a smaller probe point.
fn probe_eval(
    graph: &Graph,
    node: NodeId,
    env: &Env,
) -> Option<f64> {
    if let Some(v) = graph.eval(node, env)
        && v.is_finite()
    {
        return Some(v);
    }
    let small = small_probe_env(graph, node);
    graph.eval(node, &small).filter(|v| v.is_finite())
}

/// Whether `node` is structurally zero (fast check with numeric probe & memoization before `cx.is_zero`).
fn is_zero_fast(
    cx: &mut Cx<'_>,
    state: &mut GruntzCtx,
    node: NodeId,
) -> bool {
    if let Some(n) = cx.graph.number_of(node) {
        return n.is_zero();
    }
    let key = cx.graph.find(node);
    if let Some(&cached) = state.zero_cache.get(&key) {
        return cached;
    }
    let op = cx.graph.op(node);
    if op == core::SYM || op == state.exp_op {
        state.zero_cache.insert(key, false);
        return false;
    }
    let mut env = Env::numeric(0.0);
    for &other in cx.graph.free_symbols(key) {
        env.bind(other, 2.0 + f64::from(other.raw() % 5));
    }
    if let Some(v) = probe_eval(cx.graph, node, &env)
        && v.abs() > 1e-9
    {
        state.zero_cache.insert(key, false);
        return false;
    }
    if let Some(r) = ratio(
        cx.graph,
        &mut Gens::default(),
        node,
        Limits {
            terms: 256,
            exponent: 16,
        },
    ) && r.numer.is_zero()
        && !r.denom.is_zero()
    {
        state.zero_cache.insert(key, true);
        return true;
    }
    let res = cx.is_zero(node);
    state.zero_cache.insert(key, res);
    res
}

/// Evaluates a constant node's sign (`-1`, `0`, `1`) if decidable.
fn const_sign(
    cx: &mut Cx<'_>,
    state: &mut GruntzCtx,
    node: NodeId,
    symbol: SymbolId,
) -> Option<i8> {
    if let Some(n) = cx.graph.number_of(node) {
        return Some(if n.is_zero() {
            0
        } else if n.is_negative() {
            -1
        } else {
            1
        });
    }
    let key = cx.graph.find(node);
    if let Some(&cached) = state.const_sign_cache.get(&key) {
        return cached;
    }
    if !depends(cx.graph, node, symbol) {
        let env = generic_env(cx.graph, node, symbol);
        if let Some(v) = probe_eval(cx.graph, node, &env)
            && v.abs() > 1e-9
        {
            let res = Some(if v > 0.0 { 1 } else { -1 });
            state.const_sign_cache.insert(key, res);
            return res;
        }
    }
    let simp = cx.simplify(node);
    if let Some(n) = cx.graph.number_of(simp) {
        let res = Some(if n.is_zero() {
            0
        } else if n.is_negative() {
            -1
        } else {
            1
        });
        state.const_sign_cache.insert(key, res);
        return res;
    }
    let env = generic_env(cx.graph, simp, symbol);
    if let Some(v) = probe_eval(cx.graph, simp, &env)
        && v.abs() > 1e-11
    {
        let res = Some(if v > 0.0 { 1 } else { -1 });
        state.const_sign_cache.insert(key, res);
        return res;
    }
    if is_zero_fast(cx, state, simp) {
        state.const_sign_cache.insert(key, Some(0));
        return Some(0);
    }
    state.const_sign_cache.insert(key, None);
    None
}

/// Rewrites `a^b` (when `b` depends on `symbol`) to `exp(b * ln(a))`
/// (or `exp(b * u)` when `a = exp(u)`), and `sqrt(a)` to `a^(1/2)`,
/// WITHOUT running `cx.simplify` afterwards (so `elementary/exp-n-ln` cannot undo it).
fn normalize_powers(
    graph: &mut Graph,
    node: NodeId,
    symbol: SymbolId,
    exp_op: OpId,
    ln_op: OpId,
    memo: &mut HashMap<NodeId, NodeId>,
) -> NodeId {
    if let Some(&cached) = memo.get(&node) {
        return cached;
    }
    if !depends(graph, node, symbol) {
        memo.insert(node, node);
        return node;
    }
    let op = graph.op(node);
    let children = graph.children(node).to_vec();
    if children.is_empty() {
        memo.insert(node, node);
        return node;
    }
    let new_children: Vec<NodeId> = children
        .iter()
        .map(|&c| normalize_powers(graph, c, symbol, exp_op, ln_op, memo))
        .collect();

    let name = graph.ops().get(op).name.to_string();
    let out = if op == core::POW
        && let &[base, exponent] = new_children.as_slice()
    {
        if depends(graph, exponent, symbol) {
            if graph.op(base) == exp_op
                && let &[u] = graph.children(base)
            {
                let prod = graph.node(core::MUL, &[exponent, u]);
                graph.node(exp_op, &[prod])
            } else {
                let ln_base = graph.node(ln_op, &[base]);
                let prod = graph.node(core::MUL, &[exponent, ln_base]);
                graph.node(exp_op, &[prod])
            }
        } else if graph.op(base) == exp_op
            && let &[u] = graph.children(base)
        {
            let prod = graph.node(core::MUL, &[exponent, u]);
            graph.node(exp_op, &[prod])
        } else {
            graph.node(op, &new_children)
        }
    } else if name == "sqrt"
        && let &[arg] = new_children.as_slice()
    {
        let half = graph.num(Number::fraction(1, 2).unwrap_or_else(|| Number::from(1)));
        if graph.op(arg) == exp_op
            && let &[u] = graph.children(arg)
        {
            let prod = graph.node(core::MUL, &[half, u]);
            graph.node(exp_op, &[prod])
        } else {
            graph.node(core::POW, &[arg, half])
        }
    } else if name == "ln"
        && let &[arg] = new_children.as_slice()
        && graph.op(arg) == exp_op
        && let &[u] = graph.children(arg)
    {
        u
    } else {
        graph.node(op, &new_children)
    };
    memo.insert(node, out);
    out
}

/// Whether `node` uses only operations understood by the Gruntz kernel.
fn supported_expr(
    graph: &Graph,
    node: NodeId,
    symbol: SymbolId,
) -> bool {
    if !depends(graph, node, symbol) {
        return true;
    }
    let op = graph.op(node);
    if op == core::SYM {
        return true;
    }
    if op == core::ADD || op == core::MUL || op == core::POW {
        return graph
            .children(node)
            .iter()
            .all(|&c| supported_expr(graph, c, symbol));
    }
    let name = graph.ops().get(op).name.as_ref();
    matches!(
        name,
        "exp"
            | "ln"
            | "sqrt"
            | "sin"
            | "cos"
            | "tan"
            | "sinh"
            | "cosh"
            | "tanh"
            | "atan"
            | "asin"
            | "atanh"
            | "asinh"
    ) && graph
        .children(node)
        .iter()
        .all(|&c| supported_expr(graph, c, symbol))
}

/// Returns `ln(f)` for an MRV element `f` (either `x` or `exp(u)`).
fn log_of_mrv(
    graph: &mut Graph,
    f: NodeId,
    x: NodeId,
    exp_op: OpId,
    ln_op: OpId,
) -> Option<NodeId> {
    if graph.same(f, x) {
        return Some(graph.node(ln_op, &[x]));
    }
    if graph.op(f) == exp_op
        && let &[u] = graph.children(f)
    {
        return Some(u);
    }
    None
}

/// Compares growth rates of two MRV elements `f` and `g` as `x -> +∞`.
fn compare_mrv(
    cx: &mut Cx<'_>,
    state: &mut GruntzCtx,
    infinity_op: OpId,
    exp_op: OpId,
    ln_op: OpId,
    f: NodeId,
    g: NodeId,
    x: NodeId,
    symbol: SymbolId,
    depth: usize,
) -> Option<Ordering> {
    if cx.graph.same(f, g) {
        return Some(Ordering::Equal);
    }
    let is_linear_in_x = |node: NodeId| -> bool {
        if cx.graph.same(node, x) {
            return true;
        }
        if cx.graph.op(node) == core::MUL {
            let cs = cx.graph.children(node);
            return cs.len() == 2
                && ((cx.graph.same(cs[0], x) && !depends(cx.graph, cs[1], symbol))
                    || (cx.graph.same(cs[1], x) && !depends(cx.graph, cs[0], symbol)));
        }
        false
    };
    if cx.graph.op(f) == exp_op
        && cx.graph.same(g, x)
        && let &[u] = cx.graph.children(f)
        && is_linear_in_x(u)
    {
        return Some(Ordering::Greater);
    }
    if cx.graph.op(g) == exp_op
        && cx.graph.same(f, x)
        && let &[u] = cx.graph.children(g)
        && is_linear_in_x(u)
    {
        return Some(Ordering::Less);
    }
    let lf = log_of_mrv(cx.graph, f, x, exp_op, ln_op)?;
    let lg = log_of_mrv(cx.graph, g, x, exp_op, ln_op)?;
    if cx.graph.same(lf, lg) {
        return Some(Ordering::Equal);
    }
    let ratio = div_fast(cx.graph, lf, lg);
    let c = gruntz_limit(
        cx,
        state,
        infinity_op,
        exp_op,
        ln_op,
        ratio,
        x,
        symbol,
        depth + 1,
    )?;
    if is_zero_fast(cx, state, c) {
        return Some(Ordering::Less);
    }
    if infinite_sign(cx.graph, infinity_op, c).is_some() {
        return Some(Ordering::Greater);
    }
    Some(Ordering::Equal)
}

fn mrv_max(
    cx: &mut Cx<'_>,
    state: &mut GruntzCtx,
    infinity_op: OpId,
    exp_op: OpId,
    ln_op: OpId,
    a: Vec<NodeId>,
    b: Vec<NodeId>,
    x: NodeId,
    symbol: SymbolId,
    depth: usize,
) -> Option<Vec<NodeId>> {
    if a.is_empty() {
        return Some(b);
    }
    if b.is_empty() {
        return Some(a);
    }
    match compare_mrv(
        cx,
        state,
        infinity_op,
        exp_op,
        ln_op,
        a[0],
        b[0],
        x,
        symbol,
        depth,
    )? {
        | Ordering::Greater => Some(a),
        | Ordering::Less => Some(b),
        | Ordering::Equal => {
            let mut merged = a;
            for item in b {
                if !merged.iter().any(|&m| cx.graph.same(m, item)) {
                    merged.push(item);
                }
            }
            Some(merged)
        },
    }
}

/// Computes the Most Rapidly Varying (MRV) subexpressions of `node` as `x -> +∞`.
fn mrv(
    cx: &mut Cx<'_>,
    state: &mut GruntzCtx,
    infinity_op: OpId,
    exp_op: OpId,
    ln_op: OpId,
    node: NodeId,
    x: NodeId,
    symbol: SymbolId,
    depth: usize,
) -> Option<Vec<NodeId>> {
    state.tick()?;
    if depth > MAX_DEPTH {
        return None;
    }
    if !depends(cx.graph, node, symbol) {
        return Some(Vec::new());
    }
    if cx.graph.same(node, x) {
        return Some(vec![x]);
    }
    let key = (cx.graph.find(node), symbol);
    if let Some(cached) = state.mrv_cache.get(&key) {
        return cached.clone();
    }
    let op = cx.graph.op(node);
    let children = cx.graph.children(node).to_vec();
    if children.is_empty() {
        state.mrv_cache.insert(key, Some(Vec::new()));
        return Some(Vec::new());
    }
    let res = if op == core::ADD || op == core::MUL {
        let mut acc = Some(Vec::new());
        for c in children {
            let Some(sub) = mrv(cx, state, infinity_op, exp_op, ln_op, c, x, symbol, depth) else {
                acc = None;
                break;
            };
            let cur = acc.take().unwrap_or_default();
            let Some(next) = mrv_max(
                cx,
                state,
                infinity_op,
                exp_op,
                ln_op,
                cur,
                sub,
                x,
                symbol,
                depth,
            ) else {
                acc = None;
                break;
            };
            acc = Some(next);
        }
        acc
    } else if op == core::POW {
        if let &[base, exponent] = children.as_slice() {
            let mb = mrv(
                cx,
                state,
                infinity_op,
                exp_op,
                ln_op,
                base,
                x,
                symbol,
                depth,
            );
            let me = mrv(
                cx,
                state,
                infinity_op,
                exp_op,
                ln_op,
                exponent,
                x,
                symbol,
                depth,
            );
            match (mb, me) {
                | (Some(a), Some(b)) => {
                    mrv_max(
                        cx,
                        state,
                        infinity_op,
                        exp_op,
                        ln_op,
                        a,
                        b,
                        x,
                        symbol,
                        depth,
                    )
                },
                | _ => None,
            }
        } else {
            None
        }
    } else if op == exp_op {
        if let &[arg] = children.as_slice() {
            if let Some(sub) = mrv(cx, state, infinity_op, exp_op, ln_op, arg, x, symbol, depth)
                && let Some(lim_arg) = gruntz_limit(
                    cx,
                    state,
                    infinity_op,
                    exp_op,
                    ln_op,
                    arg,
                    x,
                    symbol,
                    depth + 1,
                )
            {
                if infinite_sign(cx.graph, infinity_op, lim_arg).is_some() {
                    mrv_max(
                        cx,
                        state,
                        infinity_op,
                        exp_op,
                        ln_op,
                        vec![node],
                        sub,
                        x,
                        symbol,
                        depth,
                    )
                } else {
                    Some(sub)
                }
            } else {
                None
            }
        } else {
            None
        }
    } else if let &[arg] = children.as_slice() {
        mrv(cx, state, infinity_op, exp_op, ln_op, arg, x, symbol, depth)
    } else {
        None
    };
    state.mrv_cache.insert(key, res.clone());
    res
}

/// Rewrites `node` by replacing every `exp(u_i)` in `omega` with
/// `exp(u_i - c_i * logw) * w^c_i`, where `w = exp(logw) -> 0+` and
/// `c_i = limit(u_i / logw, x -> +∞)`.
fn rewrite_mrv(
    cx: &mut Cx<'_>,
    infinity_op: OpId,
    exp_op: OpId,
    ln_op: OpId,
    node: NodeId,
    omega: &[NodeId],
    x: NodeId,
    symbol: SymbolId,
    w_node: NodeId,
    logw: NodeId,
    depth: usize,
    replacements: &HashMap<NodeId, NodeId>,
    memo: &mut HashMap<NodeId, NodeId>,
) -> Option<NodeId> {
    if let Some(&cached) = memo.get(&node) {
        return Some(cached);
    }
    if let Some(&rep) = replacements.get(&node) {
        memo.insert(node, rep);
        return Some(rep);
    }
    for &m in omega {
        if cx.graph.same(node, m)
            && let Some(&rep) = replacements.get(&m)
        {
            memo.insert(node, rep);
            return Some(rep);
        }
    }
    if !depends(cx.graph, node, symbol) {
        memo.insert(node, node);
        return Some(node);
    }
    let op = cx.graph.op(node);
    let children = cx.graph.children(node).to_vec();
    if children.is_empty() {
        memo.insert(node, node);
        return Some(node);
    }
    let mut new_children = Vec::with_capacity(children.len());
    for c in children {
        new_children.push(rewrite_mrv(
            cx,
            infinity_op,
            exp_op,
            ln_op,
            c,
            omega,
            x,
            symbol,
            w_node,
            logw,
            depth,
            replacements,
            memo,
        )?);
    }
    let out = cx.graph.node(op, &new_children);
    memo.insert(node, out);
    Some(out)
}

/// Generalized power series in `w -> 0+` with arbitrary symbolic exponents.
/// Terms `(exp, coeff)` are sorted strictly ascending by `exp`, where `exp`
/// is independent of `w` and `x`.
#[derive(Clone, Debug)]
struct GSeries {
    terms: Vec<(NodeId, NodeId)>,
}

impl GSeries {
    fn zero() -> Self {
        Self { terms: Vec::new() }
    }
}

fn gs_const(
    cx: &mut Cx<'_>,
    state: &mut GruntzCtx,
    c: NodeId,
) -> GSeries {
    if is_zero_fast(cx, state, c) {
        return GSeries::zero();
    }
    let z = cx.graph.int(0);
    GSeries { terms: vec![(z, c)] }
}

fn gs_compare_exp(
    cx: &mut Cx<'_>,
    state: &mut GruntzCtx,
    e1: NodeId,
    e2: NodeId,
    symbol: SymbolId,
) -> Option<Ordering> {
    if cx.graph.same(e1, e2) {
        return Some(Ordering::Equal);
    }
    if let (Some(n1), Some(n2)) = (cx.graph.number_of(e1), cx.graph.number_of(e2)) {
        let diff = n1.add(&n2.neg());
        return Some(if diff.is_zero() {
            Ordering::Equal
        } else if diff.is_negative() {
            Ordering::Less
        } else {
            Ordering::Greater
        });
    }
    let diff = sub_fast(cx.graph, e1, e2);
    let s = const_sign(cx, state, diff, symbol)?;
    Some(match s {
        | -1 => Ordering::Less,
        | 0 => Ordering::Equal,
        | _ => Ordering::Greater,
    })
}

fn gs_add(
    cx: &mut Cx<'_>,
    state: &mut GruntzCtx,
    a: &GSeries,
    b: &GSeries,
    symbol: SymbolId,
    max_terms: usize,
) -> Option<GSeries> {
    let mut out = Vec::with_capacity((a.terms.len() + b.terms.len()).min(max_terms));
    let (mut i, mut j) = (0, 0);
    while (i < a.terms.len() || j < b.terms.len()) && out.len() < max_terms {
        match (a.terms.get(i), b.terms.get(j)) {
            | (Some(&(ea, ca)), Some(&(eb, cb))) => {
                match gs_compare_exp(cx, state, ea, eb, symbol)? {
                    | Ordering::Less => {
                        if !is_zero_fast(cx, state, ca) {
                            out.push((ea, ca));
                        }
                        i += 1;
                    },
                    | Ordering::Greater => {
                        if !is_zero_fast(cx, state, cb) {
                            out.push((eb, cb));
                        }
                        j += 1;
                    },
                    | Ordering::Equal => {
                        let sum = add_fast(cx.graph, ca, cb);
                        if !is_zero_fast(cx, state, sum) {
                            out.push((ea, sum));
                        }
                        i += 1;
                        j += 1;
                    },
                }
            },
            | (Some(&(ea, ca)), None) => {
                if !is_zero_fast(cx, state, ca) {
                    out.push((ea, ca));
                }
                i += 1;
            },
            | (None, Some(&(eb, cb))) => {
                if !is_zero_fast(cx, state, cb) {
                    out.push((eb, cb));
                }
                j += 1;
            },
            | (None, None) => break,
        }
    }
    Some(GSeries { terms: out })
}

fn gs_scale(
    cx: &mut Cx<'_>,
    state: &mut GruntzCtx,
    s: &GSeries,
    factor: NodeId,
) -> GSeries {
    if is_zero_fast(cx, state, factor) {
        return GSeries::zero();
    }
    let mut out = Vec::with_capacity(s.terms.len());
    for &(e, c) in &s.terms {
        let p = mul_fast(cx.graph, c, factor);
        if !is_zero_fast(cx, state, p) {
            out.push((e, p));
        }
    }
    GSeries { terms: out }
}

fn gs_mul(
    cx: &mut Cx<'_>,
    state: &mut GruntzCtx,
    a: &GSeries,
    b: &GSeries,
    symbol: SymbolId,
    max_terms: usize,
) -> Option<GSeries> {
    if a.terms.is_empty() || b.terms.is_empty() {
        return Some(GSeries::zero());
    }
    let mut acc = GSeries::zero();
    for &(ea, ca) in &a.terms {
        let mut row = Vec::with_capacity(b.terms.len());
        for &(eb, cb) in &b.terms {
            let e = add_fast(cx.graph, ea, eb);
            let c = mul_fast(cx.graph, ca, cb);
            if !is_zero_fast(cx, state, c) {
                row.push((e, c));
            }
        }
        acc = gs_add(cx, state, &acc, &GSeries { terms: row }, symbol, max_terms)?;
    }
    acc.terms.truncate(max_terms);
    Some(acc)
}

fn gs_shift_exp(
    cx: &mut Cx<'_>,
    s: &GSeries,
    shift: NodeId,
) -> GSeries {
    let terms = s
        .terms
        .iter()
        .map(|&(e, c)| (add_fast(cx.graph, e, shift), c))
        .collect();
    GSeries { terms }
}

/// Splits `s` into `(e0, c0, u)` where `s = c0 * w^e0 * (1 + u)` and `u` has
/// strictly positive exponents.
fn gs_normalize_unit(
    cx: &mut Cx<'_>,
    state: &mut GruntzCtx,
    s: &GSeries,
    symbol: SymbolId,
    max_terms: usize,
) -> Option<(NodeId, NodeId, GSeries)> {
    let &(e0, c0) = s.terms.first()?;
    let zero = cx.graph.int(0);
    let mut u_terms = Vec::with_capacity(s.terms.len().saturating_sub(1));
    for &(e, c) in s.terms.iter().skip(1) {
        let de = sub_fast(cx.graph, e, e0);
        if matches!(
            gs_compare_exp(cx, state, de, zero, symbol)?,
            Ordering::Greater
        ) {
            let dc = div_fast(cx.graph, c, c0);
            if !is_zero_fast(cx, state, dc) {
                u_terms.push((de, dc));
            }
        }
    }
    u_terms.truncate(max_terms);
    Some((e0, c0, GSeries { terms: u_terms }))
}

/// Computes `s^p` for an arbitrary exponent `p` independent of `w`.
fn gs_pow_const(
    cx: &mut Cx<'_>,
    state: &mut GruntzCtx,
    s: &GSeries,
    p: NodeId,
    symbol: SymbolId,
    max_terms: usize,
) -> Option<GSeries> {
    if is_zero_fast(cx, state, p) {
        let one = cx.graph.int(1);
        return Some(gs_const(cx, state, one));
    }
    if s.terms.is_empty() {
        let p_sign = const_sign(cx, state, p, symbol)?;
        return (p_sign > 0).then(GSeries::zero);
    }
    let (e0, c0, u) = gs_normalize_unit(cx, state, s, symbol, max_terms)?;
    let out_e0 = mul_fast(cx.graph, p, e0);
    let out_c0 = pow_of(cx.graph, c0, p);

    // (1 + u)^p = sum_{k=0..max_terms} binom(p, k) * u^k
    let one_node = cx.graph.int(1);
    let mut sum = gs_const(cx, state, one_node);
    let mut u_pow = gs_const(cx, state, one_node);
    let mut binom = one_node;
    for k in 1..max_terms {
        if u.terms.is_empty() {
            break;
        }
        u_pow = gs_mul(cx, state, &u_pow, &u, symbol, max_terms)?;
        if u_pow.terms.is_empty() {
            break;
        }
        let k_minus_1 = cx.graph.int(i64::try_from(k - 1).ok()?);
        let p_minus = sub_fast(cx.graph, p, k_minus_1);
        let k_node = cx.graph.int(i64::try_from(k).ok()?);
        let ratio = div_fast(cx.graph, p_minus, k_node);
        binom = mul_fast(cx.graph, binom, ratio);
        let term = gs_scale(cx, state, &u_pow, binom);
        sum = gs_add(cx, state, &sum, &term, symbol, max_terms)?;
    }
    let scaled = gs_scale(cx, state, &sum, out_c0);
    Some(gs_shift_exp(cx, &scaled, out_e0))
}

/// Computes `ln(s)` where `ln(w) = logw`.
fn gs_ln(
    cx: &mut Cx<'_>,
    state: &mut GruntzCtx,
    s: &GSeries,
    exp_op: OpId,
    ln_op: OpId,
    logw: NodeId,
    symbol: SymbolId,
    max_terms: usize,
) -> Option<GSeries> {
    let (e0, c0, u) = gs_normalize_unit(cx, state, s, symbol, max_terms)?;
    let e0_logw = mul_fast(cx.graph, e0, logw);
    let lead = if cx.graph.number_of(c0).is_some_and(Number::is_one) {
        e0_logw
    } else if cx.graph.op(c0) == exp_op
        && let &[arg] = cx.graph.children(c0)
    {
        add_fast(cx.graph, e0_logw, arg)
    } else {
        let ln_c0 = cx.graph.node(ln_op, &[c0]);
        add_fast(cx.graph, e0_logw, ln_c0)
    };
    let mut sum = gs_const(cx, state, lead);
    let one_node = cx.graph.int(1);
    let mut u_pow = gs_const(cx, state, one_node);
    for k in 1..max_terms {
        if u.terms.is_empty() {
            break;
        }
        u_pow = gs_mul(cx, state, &u_pow, &u, symbol, max_terms)?;
        if u_pow.terms.is_empty() {
            break;
        }
        let sign = if k % 2 == 1 { 1_i64 } else { -1_i64 };
        let coeff = cx
            .graph
            .num(Number::fraction(sign, i64::try_from(k).ok()?)?);
        let term = gs_scale(cx, state, &u_pow, coeff);
        sum = gs_add(cx, state, &sum, &term, symbol, max_terms)?;
    }
    Some(sum)
}

/// Evaluates `GSeries` of `expr` in `w -> 0+` where `ln(w) = logw`.
fn gseries(
    cx: &mut Cx<'_>,
    state: &mut GruntzCtx,
    infinity_op: OpId,
    exp_op: OpId,
    ln_op: OpId,
    expr: NodeId,
    w_node: NodeId,
    logw: NodeId,
    x: NodeId,
    symbol: SymbolId,
    max_terms: usize,
    depth: usize,
) -> Option<GSeries> {
    crate::cancellation::checkpoint().ok()?;
    state.tick()?;
    if cx.graph.same(expr, w_node) {
        let one = cx.graph.int(1);
        return Some(GSeries {
            terms: vec![(one, one)],
        });
    }
    if !depends_node(cx.graph, expr, w_node) {
        return Some(gs_const(cx, state, expr));
    }
    let op = cx.graph.op(expr);
    let children = cx.graph.children(expr).to_vec();
    if op == core::ADD {
        let mut acc = GSeries::zero();
        for c in children {
            let sub = gseries(
                cx,
                state,
                infinity_op,
                exp_op,
                ln_op,
                c,
                w_node,
                logw,
                x,
                symbol,
                max_terms,
                depth,
            )?;
            acc = gs_add(cx, state, &acc, &sub, symbol, max_terms)?;
        }
        return Some(acc);
    }
    if op == core::MUL {
        let one_node = cx.graph.int(1);
        let mut acc = gs_const(cx, state, one_node);
        for c in children {
            let sub = gseries(
                cx,
                state,
                infinity_op,
                exp_op,
                ln_op,
                c,
                w_node,
                logw,
                x,
                symbol,
                max_terms,
                depth,
            )?;
            acc = gs_mul(cx, state, &acc, &sub, symbol, max_terms)?;
        }
        return Some(acc);
    }
    if op == core::POW
        && let &[base, exponent] = children.as_slice()
        && !depends_node(cx.graph, exponent, w_node)
        && !cx.graph.depends_on(cx.graph.find(exponent), symbol)
    {
        let sb = gseries(
            cx,
            state,
            infinity_op,
            exp_op,
            ln_op,
            base,
            w_node,
            logw,
            x,
            symbol,
            max_terms,
            depth,
        )?;
        return gs_pow_const(cx, state, &sb, exponent, symbol, max_terms);
    }
    if op == ln_op
        && let &[arg] = children.as_slice()
    {
        let sa = gseries(
            cx,
            state,
            infinity_op,
            exp_op,
            ln_op,
            arg,
            w_node,
            logw,
            x,
            symbol,
            max_terms,
            depth,
        )?;
        return gs_ln(cx, state, &sa, exp_op, ln_op, logw, symbol, max_terms);
    }
    if op == exp_op
        && let &[arg] = children.as_slice()
    {
        let sa = gseries(
            cx,
            state,
            infinity_op,
            exp_op,
            ln_op,
            arg,
            w_node,
            logw,
            x,
            symbol,
            max_terms,
            depth,
        )?;
        let zero = cx.graph.int(0);
        // Split sa into negative exponents, constant term c0, and positive-exponent u.
        let mut c0 = zero;
        let mut u_terms = Vec::new();
        for &(e, c) in &sa.terms {
            match gs_compare_exp(cx, state, e, zero, symbol)? {
                | Ordering::Less => {
                    // Exponential of negative power of w should have been in MRV;
                    // abort so caller retries or fails cleanly.
                    return None;
                },
                | Ordering::Equal => {
                    c0 = add_fast(cx.graph, c0, c);
                },
                | Ordering::Greater => {
                    u_terms.push((e, c));
                },
            }
        }
        let u = GSeries { terms: u_terms };
        let exp_c0 = cx.graph.node(exp_op, &[c0]);
        let one_node = cx.graph.int(1);
        let mut sum = gs_const(cx, state, one_node);
        let mut u_pow = gs_const(cx, state, one_node);
        let mut fact = 1_i64;
        for k in 1..max_terms {
            if u.terms.is_empty() {
                break;
            }
            u_pow = gs_mul(cx, state, &u_pow, &u, symbol, max_terms)?;
            if u_pow.terms.is_empty() {
                break;
            }
            fact = fact.checked_mul(i64::try_from(k).ok()?)?;
            let inv_f = cx.graph.num(Number::fraction(1, fact)?);
            let term = gs_scale(cx, state, &u_pow, inv_f);
            sum = gs_add(cx, state, &sum, &term, symbol, max_terms)?;
        }
        return Some(gs_scale(cx, state, &sum, exp_c0));
    }

    // Analytic trig/hyperbolic functions when argument has non-negative valuation.
    let name = cx.graph.ops().get(op).name.to_string();
    if let &[arg] = children.as_slice()
        && matches!(
            name.as_str(),
            "sin" | "cos" | "tan" | "sinh" | "cosh" | "tanh" | "atan" | "asin" | "atanh" | "asinh"
        )
    {
        let sa = gseries(
            cx,
            state,
            infinity_op,
            exp_op,
            ln_op,
            arg,
            w_node,
            logw,
            x,
            symbol,
            max_terms,
            depth,
        )?;
        let zero = cx.graph.int(0);
        let mut c0 = zero;
        let mut u_terms = Vec::new();
        for &(e, c) in &sa.terms {
            match gs_compare_exp(cx, state, e, zero, symbol)? {
                | Ordering::Less => return None,
                | Ordering::Equal => c0 = add_fast(cx.graph, c0, c),
                | Ordering::Greater => u_terms.push((e, c)),
            }
        }
        let u = GSeries { terms: u_terms };
        if name == "sin" || name == "cos" || name == "sinh" || name == "cosh" {
            let hyp = name.ends_with('h');
            let (odd_s, even_s) = gs_sin_cos(cx, state, &u, hyp, symbol, max_terms)?;
            let s_op = cx.graph.ops().lookup(if hyp { "sinh" } else { "sin" })?;
            let c_op = cx.graph.ops().lookup(if hyp { "cosh" } else { "cos" })?;
            let s0 = cx.graph.node(s_op, &[c0]);
            let c0_val = cx.graph.node(c_op, &[c0]);
            return if name == "sin" || name == "sinh" {
                let t1 = gs_scale(cx, state, &even_s, s0);
                let t2 = gs_scale(cx, state, &odd_s, c0_val);
                gs_add(cx, state, &t1, &t2, symbol, max_terms)
            } else {
                let t1 = gs_scale(cx, state, &even_s, c0_val);
                let s0_signed = if hyp {
                    s0
                } else {
                    neg_fast(cx.graph, s0)
                };
                let t2 = gs_scale(cx, state, &odd_s, s0_signed);
                gs_add(cx, state, &t1, &t2, symbol, max_terms)
            };
        }
        if name == "tan" || name == "tanh" {
            let hyp = name == "tanh";
            let (odd_s, even_s) = gs_sin_cos(cx, state, &u, hyp, symbol, max_terms)?;
            let s_op = cx.graph.ops().lookup(if hyp { "sinh" } else { "sin" })?;
            let c_op = cx.graph.ops().lookup(if hyp { "cosh" } else { "cos" })?;
            let s0 = cx.graph.node(s_op, &[c0]);
            let c0_val = cx.graph.node(c_op, &[c0]);
            let t_num1 = gs_scale(cx, state, &even_s, s0);
            let t_num2 = gs_scale(cx, state, &odd_s, c0_val);
            let num = gs_add(cx, state, &t_num1, &t_num2, symbol, max_terms)?;
            let s0_signed = if hyp {
                s0
            } else {
                neg_fast(cx.graph, s0)
            };
            let t_den1 = gs_scale(cx, state, &even_s, c0_val);
            let t_den2 = gs_scale(cx, state, &odd_s, s0_signed);
            let den = gs_add(cx, state, &t_den1, &t_den2, symbol, max_terms)?;
            let minus_one = cx.graph.int(-1);
            let inv_den = gs_pow_const(cx, state, &den, minus_one, symbol, max_terms)?;
            return gs_mul(cx, state, &num, &inv_den, symbol, max_terms);
        }
        if is_zero_fast(cx, state, c0) {
            return gs_odd_inverse_trig(cx, state, &u, name.as_str(), symbol, max_terms);
        }
    }
    let _ = (infinity_op, x, depth);
    None
}

fn gs_sin_cos(
    cx: &mut Cx<'_>,
    state: &mut GruntzCtx,
    u: &GSeries,
    hyperbolic: bool,
    symbol: SymbolId,
    max_terms: usize,
) -> Option<(GSeries, GSeries)> {
    let mut sin_s = GSeries::zero();
    let one_node = cx.graph.int(1);
    let mut cos_s = gs_const(cx, state, one_node);
    let mut u_pow = gs_const(cx, state, one_node);
    let mut fact = 1_i64;
    for k in 1..max_terms {
        if u.terms.is_empty() {
            break;
        }
        u_pow = gs_mul(cx, state, &u_pow, u, symbol, max_terms)?;
        if u_pow.terms.is_empty() {
            break;
        }
        fact = fact.checked_mul(i64::try_from(k).ok()?)?;
        let sign = if hyperbolic || (k / 2) % 2 == 0 {
            1_i64
        } else {
            -1_i64
        };
        let coeff = cx.graph.num(Number::fraction(sign, fact)?);
        let term = gs_scale(cx, state, &u_pow, coeff);
        if k % 2 == 1 {
            sin_s = gs_add(cx, state, &sin_s, &term, symbol, max_terms)?;
        } else {
            cos_s = gs_add(cx, state, &cos_s, &term, symbol, max_terms)?;
        }
    }
    Some((sin_s, cos_s))
}

fn gs_odd_inverse_trig(
    cx: &mut Cx<'_>,
    state: &mut GruntzCtx,
    u: &GSeries,
    name: &str,
    symbol: SymbolId,
    max_terms: usize,
) -> Option<GSeries> {
    let mut sum = GSeries::zero();
    let one_node = cx.graph.int(1);
    let mut u_pow = gs_const(cx, state, one_node);
    for k in 1..max_terms {
        if u.terms.is_empty() {
            break;
        }
        u_pow = gs_mul(cx, state, &u_pow, u, symbol, max_terms)?;
        if u_pow.terms.is_empty() {
            break;
        }
        if k % 2 == 0 {
            continue;
        }
        let m = (k - 1) / 2;
        let coeff_rat = match name {
            | "atan" => {
                let sign = if m % 2 == 0 { 1_i64 } else { -1_i64 };
                BigRational::new(BigInt::from(sign), BigInt::from(k))
            },
            | "atanh" => BigRational::new(BigInt::from(1), BigInt::from(k)),
            | "asin" | "asinh" => {
                let mut num = BigInt::from(1);
                let mut den = BigInt::from(1);
                for j in 0..m {
                    num *= 2 * j + 1;
                    den *= 2 * j + 2;
                }
                den *= k;
                if name == "asinh" && m % 2 == 1 {
                    num = -num;
                }
                BigRational::new(num, den)
            },
            | _ => return None,
        };
        let coeff = cx.graph.num(Number::rat(coeff_rat));
        let term = gs_scale(cx, state, &u_pow, coeff);
        sum = gs_add(cx, state, &sum, &term, symbol, max_terms)?;
    }
    Some(sum)
}

fn depends_node(
    graph: &Graph,
    node: NodeId,
    target: NodeId,
) -> bool {
    let target_c = graph.find(target);
    let mut stack = vec![node];
    let mut seen = HashSet::new();
    while let Some(cur) = stack.pop() {
        let c = graph.find(cur);
        if c == target_c {
            return true;
        }
        if !seen.insert(c) {
            continue;
        }
        stack.extend_from_slice(graph.children(cur));
    }
    false
}

/// Symbolic sign of `expr` as `x -> +∞`.
fn sign_at_inf(
    cx: &mut Cx<'_>,
    state: &mut GruntzCtx,
    infinity_op: OpId,
    exp_op: OpId,
    ln_op: OpId,
    expr: NodeId,
    x: NodeId,
    symbol: SymbolId,
    depth: usize,
) -> Option<i8> {
    state.tick()?;
    if is_zero_fast(cx, state, expr) {
        return Some(0);
    }
    if !depends(cx.graph, expr, symbol) {
        return const_sign(cx, state, expr, symbol);
    }
    if cx.graph.same(expr, x) {
        return Some(1);
    }
    if cx.graph.op(expr) == exp_op {
        return Some(1);
    }
    if depth > MAX_DEPTH {
        return None;
    }
    let key = (cx.graph.find(expr), symbol);
    if let Some(&cached) = state.sign_cache.get(&key) {
        return cached;
    }
    let res = if let Some((c0, _e0)) = mrv_leadterm(
        cx,
        state,
        infinity_op,
        exp_op,
        ln_op,
        expr,
        x,
        symbol,
        depth + 1,
    ) {
        sign_at_inf(
            cx,
            state,
            infinity_op,
            exp_op,
            ln_op,
            c0,
            x,
            symbol,
            depth + 1,
        )
    } else {
        None
    };
    state.sign_cache.insert(key, res);
    res
}

/// Computes the DAG-memoized AST size of `node` (used to order MRV elements bottom-up).
fn ast_size(
    graph: &Graph,
    node: NodeId,
) -> usize {
    fn go(
        graph: &Graph,
        node: NodeId,
        memo: &mut HashMap<NodeId, usize>,
    ) -> usize {
        if let Some(&sz) = memo.get(&node) {
            return sz;
        }
        let mut sz = 1_usize;
        for &c in graph.children(node) {
            sz = sz.saturating_add(go(graph, c, memo));
        }
        memo.insert(node, sz);
        sz
    }
    let mut memo = HashMap::new();
    go(graph, node, &mut memo)
}

/// Computes `(c0, e0)` where `expr ~ c0 * w^e0` as `x -> +∞` (`w -> 0+`).
fn mrv_leadterm(
    cx: &mut Cx<'_>,
    state: &mut GruntzCtx,
    infinity_op: OpId,
    exp_op: OpId,
    ln_op: OpId,
    expr: NodeId,
    x: NodeId,
    symbol: SymbolId,
    depth: usize,
) -> Option<(NodeId, NodeId)> {
    state.tick()?;
    if !depends(cx.graph, expr, symbol) {
        return Some((expr, cx.graph.int(0)));
    }
    if depth > MAX_DEPTH {
        return None;
    }
    let mut omega = mrv(
        cx,
        state,
        infinity_op,
        exp_op,
        ln_op,
        expr,
        x,
        symbol,
        depth,
    )?;
    if omega.is_empty() {
        return (!depends(cx.graph, expr, symbol)).then(|| (expr, cx.graph.int(0)));
    }

    // If `x` itself is in the MRV set, lift `x -> exp(s)` so all MRV elements are `exp(...)`.
    if omega.iter().any(|&m| cx.graph.same(m, x)) {
        let fresh = cx.graph.interner_mut().fresh_symbol("s");
        cx.graph.assume(fresh, Facts::POSITIVE);
        let s = cx.graph.symbol_node(fresh);
        let exp_s = cx.graph.node(exp_op, &[s]);
        let lifted = cx.graph.substitute(expr, x, exp_s);
        let mut norm_memo = HashMap::new();
        let lifted = normalize_powers(cx.graph, lifted, fresh, exp_op, ln_op, &mut norm_memo);
        let (c0, e0) = mrv_leadterm(
            cx,
            state,
            infinity_op,
            exp_op,
            ln_op,
            lifted,
            s,
            fresh,
            depth + 1,
        )?;
        let ln_x = cx.graph.node(ln_op, &[x]);
        let c0 = cx.graph.substitute(c0, s, ln_x);
        let e0 = cx.graph.substitute(e0, s, ln_x);
        return Some((c0, e0));
    }

    // Sort omega by ascending AST size so innermost MRV elements are processed first.
    omega.sort_by_key(|&m| (ast_size(cx.graph, m), m));

    // Pick innermost g = exp(h) in omega; ensure h -> -∞ so w = exp(h) -> 0+.
    let g = omega[0];
    let &[h_raw] = cx.graph.children(g) else {
        return None;
    };
    let h_sign = sign_at_inf(
        cx,
        state,
        infinity_op,
        exp_op,
        ln_op,
        h_raw,
        x,
        symbol,
        depth + 1,
    )?;
    let logw = if h_sign > 0 {
        neg_fast(cx.graph, h_raw)
    } else {
        h_raw
    };
    let neg_logw = neg_fast(cx.graph, logw);

    let w_sym = cx.graph.interner_mut().fresh_symbol("w");
    cx.graph.assume(w_sym, Facts::POSITIVE);
    let w_node = cx.graph.symbol_node(w_sym);

    // Build replacements for every exp(u_i) in omega in ascending size order,
    // rewriting any nested smaller MRV elements inside `diff = u - c*logw`.
    let mut replacements: HashMap<NodeId, NodeId> = HashMap::new();
    for (idx, &m) in omega.iter().enumerate() {
        if cx.graph.op(m) == exp_op
            && let &[u] = cx.graph.children(m)
        {
            if cx.graph.same(m, g) || cx.graph.same(u, logw) {
                let rep = if h_sign > 0 && cx.graph.same(u, h_raw) {
                    let minus_one = cx.graph.int(-1);
                    pow_of(cx.graph, w_node, minus_one)
                } else {
                    w_node
                };
                replacements.insert(m, rep);
                continue;
            }
            if cx.graph.same(u, neg_logw) {
                let minus_one = cx.graph.int(-1);
                replacements.insert(m, pow_of(cx.graph, w_node, minus_one));
                continue;
            }
            let ratio = div_fast(cx.graph, u, logw);
            let c = gruntz_limit(
                cx,
                state,
                infinity_op,
                exp_op,
                ln_op,
                ratio,
                x,
                symbol,
                depth + 1,
            )?;
            let c_logw = mul_fast(cx.graph, c, logw);
            let diff = sub_fast(cx.graph, u, c_logw);
            let exp_part = if is_zero_fast(cx, state, diff) {
                cx.graph.int(1)
            } else {
                let mut diff_memo = HashMap::new();
                let diff_rw = rewrite_mrv(
                    cx,
                    infinity_op,
                    exp_op,
                    ln_op,
                    diff,
                    &omega[..idx],
                    x,
                    symbol,
                    w_node,
                    logw,
                    depth,
                    &replacements,
                    &mut diff_memo,
                )
                .unwrap_or(diff);
                cx.graph.node(exp_op, &[diff_rw])
            };
            let w_pow = pow_of(cx.graph, w_node, c);
            let rep = mul_of(cx.graph, &[exp_part, w_pow]);
            replacements.insert(m, rep);
        }
    }
    omega.sort_unstable();

    let mut rw_memo = HashMap::new();
    let rewritten = rewrite_mrv(
        cx,
        infinity_op,
        exp_op,
        ln_op,
        expr,
        &omega,
        x,
        symbol,
        w_node,
        logw,
        depth,
        &replacements,
        &mut rw_memo,
    )?;

    let series = gseries(
        cx,
        state,
        infinity_op,
        exp_op,
        ln_op,
        rewritten,
        w_node,
        logw,
        x,
        symbol,
        SERIES_TERMS,
        depth,
    )
    .or_else(|| {
        gseries(
            cx,
            state,
            infinity_op,
            exp_op,
            ln_op,
            rewritten,
            w_node,
            logw,
            x,
            symbol,
            SERIES_TERMS_EXTENDED,
            depth,
        )
    })?;

    if let Some(&(e0, c0)) = series.terms.first() {
        return Some((c0, e0));
    }
    // Retry at extended order in case all terms in SERIES_TERMS cancelled.
    let series_ext = gseries(
        cx,
        state,
        infinity_op,
        exp_op,
        ln_op,
        rewritten,
        w_node,
        logw,
        x,
        symbol,
        SERIES_TERMS_EXTENDED,
        depth,
    )?;
    if let Some(&(e0, c0)) = series_ext.terms.first() {
        return Some((c0, e0));
    }
    Some((cx.graph.int(0), cx.graph.int(0)))
}

/// Core symbolic Gruntz limit as `x -> +∞`.
fn gruntz_limit(
    cx: &mut Cx<'_>,
    state: &mut GruntzCtx,
    infinity_op: OpId,
    exp_op: OpId,
    ln_op: OpId,
    expr: NodeId,
    x: NodeId,
    symbol: SymbolId,
    depth: usize,
) -> Option<NodeId> {
    crate::cancellation::checkpoint().ok()?;
    state.tick()?;
    if depth > MAX_DEPTH {
        return None;
    }
    if !depends(cx.graph, expr, symbol) {
        return Some(cx.simplify(expr));
    }
    if cx.graph.same(expr, x) {
        return Some(infinity(cx.graph, infinity_op, true));
    }
    let key = (cx.graph.find(expr), symbol);
    if let Some(&cached) = state.limit_cache.get(&key) {
        return cached;
    }
    let res = (|| {
        let (c0, e0) = mrv_leadterm(
            cx,
            state,
            infinity_op,
            exp_op,
            ln_op,
            expr,
            x,
            symbol,
            depth,
        )?;
        let e0_sign = const_sign(cx, state, e0, symbol)?;
        match e0_sign {
            | 1 => Some(cx.graph.int(0)),
            | 0 => {
                if cx.graph.same(c0, expr) {
                    None
                } else {
                    gruntz_limit(
                        cx,
                        state,
                        infinity_op,
                        exp_op,
                        ln_op,
                        c0,
                        x,
                        symbol,
                        depth + 1,
                    )
                }
            },
            | -1 => {
                let s = sign_at_inf(
                    cx,
                    state,
                    infinity_op,
                    exp_op,
                    ln_op,
                    c0,
                    x,
                    symbol,
                    depth + 1,
                )?;
                if s == 0 {
                    Some(cx.graph.int(0))
                } else {
                    Some(infinity(cx.graph, infinity_op, s > 0))
                }
            },
            | _ => None,
        }
    })();
    state.limit_cache.insert(key, res);
    res
}

/// Whether the expression contains an exponential, logarithm, or varying-exponent power.
fn interesting(
    graph: &Graph,
    node: NodeId,
    symbol: SymbolId,
) -> bool {
    let mut stack = vec![node];
    let mut seen = HashSet::new();
    while let Some(current) = stack.pop() {
        if !seen.insert(current) {
            continue;
        }
        let op = graph.op(current);
        if graph.depends_on(graph.find(current), symbol) {
            let name = graph.ops().get(op).name.as_ref();
            if name == "exp" || name == "ln" {
                return true;
            }
            if op == core::POW
                && let &[_, exponent] = graph.children(current)
                && graph.depends_on(graph.find(exponent), symbol)
            {
                return true;
            }
        }
        stack.extend_from_slice(graph.children(current));
    }
    false
}

/// Whether the real function `term` has no value on one side of the finite `target`.
fn undefined_beside(
    cx: &Cx<'_>,
    term: NodeId,
    symbol: SymbolId,
    target: f64,
    below: bool,
) -> bool {
    if !target.is_finite() {
        return false;
    }
    let mut env = generic_env(cx.graph, term, symbol);
    (4..14).all(|k| {
        let step = 0.5_f64.powi(k) * target.abs().max(1.0);
        env.bind(
            symbol,
            if below {
                target - step
            } else {
                target + step
            },
        );
        cx.graph.eval(term, &env).is_none_or(f64::is_nan)
    })
}

/// The limit of `f` as `x -> a` from `side`, by the Gruntz core.
pub(super) fn limit(
    cx: &mut Cx<'_>,
    infinity_op: OpId,
    f: NodeId,
    x: NodeId,
    point: NodeId,
    target: f64,
    side: Side,
) -> Option<NodeId> {
    let symbol = cx.graph.symbol_of(x)?;
    if !interesting(cx.graph, f, symbol) {
        return None;
    }
    let exp_op = cx.graph.ops().lookup("exp")?;
    let ln_op = cx.graph.ops().lookup("ln")?;

    let fresh = cx.graph.interner_mut().fresh_symbol("t");
    cx.graph.assume(fresh, Facts::POSITIVE);
    let t = cx.graph.symbol_node(fresh);
    let term = cx.simplify(f);
    let inverse = {
        let minus_one = cx.graph.int(-1);
        cx.graph.node(core::POW, &[t, minus_one])
    };
    let run = |cx: &mut Cx<'_>, replacement: NodeId| -> Option<NodeId> {
        let substituted = cx.graph.substitute(term, x, replacement);
        let substituted = cx.simplify(substituted);
        if !supported_expr(cx.graph, substituted, fresh) {
            return None;
        }
        let mut norm_memo = HashMap::new();
        let normalized =
            normalize_powers(cx.graph, substituted, fresh, exp_op, ln_op, &mut norm_memo);
        let mut state = GruntzCtx::new(exp_op);
        let ans = gruntz_limit(
            cx,
            &mut state,
            infinity_op,
            exp_op,
            ln_op,
            normalized,
            t,
            fresh,
            0,
        )?;
        Some(cx.simplify(ans))
    };

    if target == f64::INFINITY {
        return run(&mut *cx, t);
    }
    if target == f64::NEG_INFINITY {
        let negated = neg_of(cx.graph, t);
        return run(&mut *cx, negated);
    }
    let point = best(cx.graph, point)?;
    let above = cx.graph.node(core::ADD, &[point, inverse]);
    let below = sub_of(cx.graph, point, inverse);
    match side {
        | Side::Above => run(&mut *cx, above),
        | Side::Below => run(&mut *cx, below),
        | Side::Both => {
            let above_res = run(&mut *cx, above);
            let below_res = run(&mut *cx, below);
            if undefined_beside(cx, term, symbol, target, true) {
                return above_res;
            }
            if undefined_beside(cx, term, symbol, target, false) {
                return below_res;
            }
            let (Some(above_val), Some(below_val)) = (above_res, below_res) else {
                return None;
            };
            if cx.graph.same(above_val, below_val) {
                return Some(above_val);
            }
            let sign = infinite_sign(cx.graph, infinity_op, above_val);
            if sign.is_some() && sign == infinite_sign(cx.graph, infinity_op, below_val) {
                return Some(above_val);
            }
            let env = generic_env(cx.graph, above_val, fresh);
            let (Some(a), Some(b)) = (
                cx.graph.eval(above_val, &env),
                cx.graph.eval(below_val, &env),
            ) else {
                return None;
            };
            if a.is_finite() && b.is_finite() && (a - b).abs() <= 1e-8 * (1.0 + a.abs()) {
                Some(above_val)
            } else {
                None
            }
        },
    }
}
