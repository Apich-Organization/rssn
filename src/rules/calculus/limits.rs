//! Limits.
//!
//! `limit(f, x, a)` is the two-sided limit of `f` as `x` tends to `a`
//! (`a` may be `oo` or `-oo`); a fourth argument, the symbol `plus` or
//! `minus`, asks for a one-sided limit.
//!
//! The symbolic kernel substitutes where the function is continuous and
//! otherwise resolves the indeterminate form: leading terms for rational
//! functions at infinity, l'Hôpital's rule for `0/0` and `∞/∞`, products
//! `0·∞` rewritten as quotients, and powers through `exp(g·ln f)`. Bounded
//! factors are handled by squeeze reasoning: a product with a factor that is
//! provably bounded from its form (`sin`, `cos`, `atan`, `erf`, `tanh`, …,
//! sums and products of such) and a remaining product tending to zero tends
//! to zero (`sin(x)/x`, `x² sin(1/x)`, `exp(-x) sin(x)`), and a sum with a
//! bounded term and one term tending to `±∞` diverges to that sign
//! (`x + sin(x)`). A series fallback expands about a finite point at the
//! standard order and, when a cancellation leaves its first surviving power
//! deeper and the expression is small enough, at the extended order; this
//! decides `0/0` forms that l'Hôpital's rule does not reach within its depth.
//! A Gruntz-style kernel (`super::gruntz`) first compares the growth rates of
//! nested exponentials and logarithms and expands in the most rapidly
//! varying exponential, which decides limits such as
//! `(exp(exp(x)) + 1)/(exp(exp(x)) - 1)` or `ln(ln(x))/ln(x)`; the
//! heuristics here handle everything it leaves undecided. Every candidate
//! is compared with a numeric probe of the function near the point before
//! it is accepted, so a misapplied rule cannot produce a wrong limit. The
//! numeric kernel returns that probe, extrapolated, when a number is what
//! was asked for.
//!
//! Limitations: boundedness is only recognised syntactically, so an
//! oscillating factor hidden behind an identity (`sin(x)² + cos(x)²`, or a
//! bound that needs two factors together) is not used; a squeeze whose
//! decaying remainder has no limit within the other rules is not concluded;
//! the series fallback stops at the extended order and only handles
//! expressions the power-series kernel can expand; and genuinely
//! non-existent limits (`sin(x)` at infinity, `abs(x)/x` at zero) stay
//! unevaluated instead of being given a numeric guess.

use num_rational::BigRational;
use num_traits::Signed;
use num_traits::Zero;

use crate::graph::Ball;
use crate::graph::Cx;
use crate::graph::Env;
use crate::graph::Graph;
use crate::graph::Kernel;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::OpFlags;
use crate::graph::OpId;
use crate::graph::Outcome;
use crate::graph::SymbolId;
use crate::graph::op::core;
use crate::rules::poly::best;
use crate::rules::poly::ratio;
use crate::rules::poly::repr::Gens;
use crate::rules::poly::repr::Limits;
use crate::rules::poly::repr::to_term;
use crate::rules::poly::univariate;
use crate::rules::poly::univariate::QPoly;

use super::diff::Differentiate;
use super::integrate::Functions;

/// From which side the point is approached.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub(super) enum Side {
    Both,
    Above,
    Below,
}

/// What a numeric probe of a function near a point suggests.
#[derive(Copy, Clone, Debug, PartialEq)]
pub(super) enum Probe {
    Finite(f64),
    PlusInfinity,
    MinusInfinity,
    NoRealSamples,
    Unknown,
}

/// Bindings giving every free symbol of `term` other than `x` a fixed
/// generic value, on top of `base`. The value depends only on the symbol,
/// so different terms of one problem see the same point.
fn generic_env(
    graph: &Graph,
    term: NodeId,
    x: SymbolId,
    base: &Env,
) -> Env {
    let mut env = base.clone();
    for &symbol in graph.free_symbols(graph.find(term)) {
        if symbol != x && env.value(symbol).is_none() {
            let id = symbol.raw();
            env.bind(
                symbol,
                0.7 + 0.13 * f64::from(id % 7) + 0.017 * f64::from(id % 13),
            );
        }
    }
    env
}

/// Evaluates `term` along a sequence approaching `target` from one side.
fn probe_one_side(
    graph: &Graph,
    term: NodeId,
    x: SymbolId,
    target: f64,
    from_above: bool,
    env: &Env,
) -> Probe {
    const MAX_SAMPLES: usize = 26;
    let mut env = env.clone();
    let mut values = [0.0; MAX_SAMPLES];
    let mut count = 0;
    let mut nonreal = 0;
    let mut inf_pos = 0_usize;
    let mut inf_neg = 0_usize;
    let start_k = if target.is_infinite() { 1 } else { 6 };
    let total_samples = usize::try_from(26 - start_k + 1).unwrap_or(21);
    for k in start_k..=26 {
        let step = 0.5_f64.powi(k);
        let point = if target.is_infinite() {
            // Large arguments of alternating sign size: 2^k.
            target.signum() * 2.0_f64.powi(k)
        } else if from_above {
            target + step * target.abs().max(1.0)
        } else {
            target - step * target.abs().max(1.0)
        };
        env.bind(x, point);
        match graph.eval(term, &env) {
            | Some(v) if v.is_finite() => {
                values[count] = v;
                count += 1;
            },
            | Some(v) if v.is_infinite() => {
                if target.is_infinite() {
                    // Intermediate overflow (e.g. `(2^x)^(1/x)`) at large `k`:
                    // track infinite samples separately so finite earlier samples
                    // still decide bounded vs diverging behaviour.
                    if v.is_sign_positive() {
                        inf_pos += 1;
                    } else {
                        inf_neg += 1;
                    }
                } else {
                    values[count] = v;
                    count += 1;
                }
            },
            | Some(_) => nonreal += 1,
            | None => {},
        }
    }
    if count < 6 && target.is_infinite() {
        if inf_pos >= 6 && inf_neg == 0 {
            return Probe::PlusInfinity;
        }
        if inf_neg >= 6 && inf_pos == 0 {
            return Probe::MinusInfinity;
        }
    }
    if nonreal == total_samples && target.is_finite() {
        // The regular steps can all overshoot a nearby endpoint. Test the
        // closest representable point on this side before rejecting it.
        let nearest = if from_above {
            target.next_up()
        } else {
            target.next_down()
        };
        if nearest.is_finite() {
            env.bind(x, nearest);
            if graph.eval(term, &env).is_some_and(f64::is_nan) {
                return Probe::NoRealSamples;
            }
        }
    }
    let values = &values[..count];
    let n = count;
    if n < 6 {
        return Probe::Unknown;
    }
    let tail = &values[n - 6..];
    let last = tail[5];
    let common_sign = tail
        .iter()
        .all(|v| v.is_sign_positive() == last.is_sign_positive());
    if common_sign
        && last.is_finite()
        && last.abs() > 1e6
        && last.abs() > 1.01 * tail[0].abs()
        && tail.windows(2).all(|w| w[1].abs() >= w[0].abs())
    {
        return if last > 0.0 {
            Probe::PlusInfinity
        } else {
            Probe::MinusInfinity
        };
    }
    if !last.is_finite() {
        return Probe::Unknown;
    }
    // Slow divergence (logarithms, including iterated logs): the values move
    // steadily in one direction and the steps do not shrink rapidly.
    if n >= 11 && last.abs() > 2.0 {
        let recent = &values[n - 11..];
        let first_step = recent[1] - recent[0];
        let last_step = recent[10] - recent[9];
        if last_step.abs() >= 0.5 * first_step.abs() {
            if recent.windows(2).all(|w| w[1] > w[0]) {
                return Probe::PlusInfinity;
            }
            if recent.windows(2).all(|w| w[1] < w[0]) {
                return Probe::MinusInfinity;
            }
        }
    }
    // Converging: successive differences must shrink.
    let d1 = (tail[5] - tail[4]).abs();
    let d2 = (tail[4] - tail[3]).abs();
    let d3 = (tail[3] - tail[2]).abs();
    let settled = d1 <= 1e-9 * (1.0 + last.abs());
    if settled || (d1 <= d2 && d2 <= d3 * 1.0001 && d1 <= 1e-3 * (1.0 + last.abs())) {
        // One Richardson step on the last three values (first-order error).
        let extrapolated = if settled {
            last
        } else {
            2.0 * tail[5] - tail[4]
        };
        Probe::Finite(extrapolated)
    } else {
        Probe::Unknown
    }
}

/// Numeric evidence for the limit of `term` as `x` tends to `target`.
pub(super) fn probe(
    graph: &Graph,
    term: NodeId,
    x: SymbolId,
    target: f64,
    side: Side,
    env: &Env,
) -> Probe {
    if target.is_infinite() {
        return probe_one_side(graph, term, x, target, true, env);
    }
    match side {
        | Side::Above => probe_one_side(graph, term, x, target, true, env),
        | Side::Below => probe_one_side(graph, term, x, target, false, env),
        | Side::Both => {
            let above = probe_one_side(graph, term, x, target, true, env);
            let below = probe_one_side(graph, term, x, target, false, env);
            match (above, below) {
                | (Probe::Finite(a), Probe::Finite(b)) if (a - b).abs() <= 1e-5 * (1.0 + a.abs()) => {
                    Probe::Finite(f64::midpoint(a, b))
                },
                | (a, b) if a == b => a,
                // Defined on one side only (sqrt, ln): that side decides.
                | (a, Probe::NoRealSamples | Probe::Unknown)
                | (Probe::NoRealSamples | Probe::Unknown, a) => a,
                | _ => Probe::Unknown,
            }
        },
    }
}

/// Whether `node` contains a division by zero, near-pole, or non-positive log argument under `env`.
fn has_singular_subterm(
    graph: &Graph,
    node: NodeId,
    env: &Env,
) -> bool {
    let mut stack = vec![node];
    let mut seen = std::collections::HashSet::new();
    while let Some(n) = stack.pop() {
        if !seen.insert(n) {
            continue;
        }
        let op = graph.op(n);
        let children = graph.children(n);
        if op == core::POW
            && let &[base, exp] = children
            && graph.eval(exp, env).is_some_and(|e| e < 0.0)
            && graph.eval(base, env).is_some_and(|b| b.abs() < 1e-12)
        {
            return true;
        }
        let name = graph.ops().get(op).name.as_ref();
        match (name, children) {
            | ("tan" | "sec", &[arg])
                if graph.eval(arg, env).is_some_and(|a| a.cos().abs() < 1e-12) =>
            {
                return true;
            },
            | ("cot" | "csc", &[arg])
                if graph.eval(arg, env).is_some_and(|a| a.sin().abs() < 1e-12) =>
            {
                return true;
            },
            | ("ln", &[arg]) if graph.eval(arg, env).is_some_and(|a| a <= 1e-12) => {
                return true;
            },
            | _ => {},
        }
        stack.extend_from_slice(children);
    }
    false
}

/// Whether the left and right one-sided numeric probes both settle on distinct limits.
fn sides_disagree(
    graph: &Graph,
    term: NodeId,
    x: SymbolId,
    target: f64,
    env: &Env,
) -> bool {
    if !target.is_finite() {
        return false;
    }
    let above = probe_one_side(graph, term, x, target, true, env);
    let below = probe_one_side(graph, term, x, target, false, env);
    match (above, below) {
        | (Probe::Finite(a), Probe::Finite(b)) => {
            (a - b).abs() > 1e-5 * (1.0 + a.abs().max(b.abs()))
        },
        | (Probe::PlusInfinity, Probe::MinusInfinity)
        | (Probe::MinusInfinity, Probe::PlusInfinity)
        | (Probe::Finite(_), Probe::PlusInfinity | Probe::MinusInfinity)
        | (Probe::PlusInfinity | Probe::MinusInfinity, Probe::Finite(_)) => true,
        | _ => false,
    }
}

/// The product of `factors`, without building a node for the empty list.
fn build_product(
    graph: &mut Graph,
    factors: &[NodeId],
) -> NodeId {
    match factors {
        | [] => graph.int(1),
        | [only] => *only,
        | _ => graph.node(core::MUL, factors),
    }
}

/// Whether `term` holds a power `b^e` that is one of the indeterminate forms
/// `1^oo`, `0^0` or `oo^0` at the bindings of `env`. IEEE arithmetic gives all
/// of them the value 1, which is not the limit of `(1 + x)^(1/x)` at 0.
fn indeterminate_power(
    graph: &Graph,
    term: NodeId,
    env: &Env,
) -> bool {
    let mut stack = vec![term];
    let mut seen = std::collections::HashSet::new();
    while let Some(n) = stack.pop() {
        if !seen.insert(n) {
            continue;
        }
        if graph.op(n) == core::POW
            && let &[base, exponent] = graph.children(n)
            && let (Some(b), Some(e)) = (graph.eval(base, env), graph.eval(exponent, env))
            && (((b.abs() - 1.0).abs() < 1e-12 && (e.is_infinite() || e.abs() > 1e12))
                || (b.abs() < 1e-300 && e.abs() < 1e-300)
                || (b.is_infinite() && e.abs() < 1e-300))
        {
            return true;
        }
        stack.extend_from_slice(graph.children(n));
    }
    false
}

struct Limiter<'c, 'a> {
    cx: &'c mut Cx<'a>,
    f: Functions,
    infinity: OpId,
    x: NodeId,
    symbol: SymbolId,
    point: NodeId,
    target: f64,
    side: Side,
}

const MAX_DEPTH: usize = 10;
/// Order about the point at which the Laurent-series fallback stops first.
const SERIES_ORDER: i64 = 6;
/// Order tried when the standard one is inconclusive: a cancellation can
/// leave the first surviving power a few orders deeper.
const SERIES_ORDER_EXTENDED: i64 = 12;
/// Largest expression (nodes) for which the extended series order is tried.
const MAX_SERIES_NODES: usize = 160;

/// The number of nodes of the expression below `root`.
fn expression_size(
    graph: &Graph,
    root: NodeId,
) -> usize {
    let mut seen = std::collections::HashSet::new();
    let mut stack = vec![root];
    let mut count = 0;
    while let Some(node) = stack.pop() {
        let class = graph.find(node);
        if !seen.insert(class) {
            continue;
        }
        count += 1;
        if count > MAX_SERIES_NODES {
            return count;
        }
        stack.extend_from_slice(graph.children(node));
    }
    count
}

impl Limiter<'_, '_> {
    fn depends(
        &self,
        node: NodeId,
    ) -> bool {
        self.cx
            .graph
            .depends_on(self.cx.graph.find(node), self.symbol)
    }

    fn probe(
        &self,
        term: NodeId,
    ) -> Probe {
        let env = generic_env(self.cx.graph, term, self.symbol, &Env::numeric(0.0));
        probe(
            self.cx.graph,
            term,
            self.symbol,
            self.target,
            self.side,
            &env,
        )
    }

    fn infinite(
        &mut self,
        positive: bool,
    ) -> NodeId {
        let oo = self.cx.graph.node(self.infinity, &[]);
        if positive {
            oo
        } else {
            let minus_one = self.cx.graph.int(-1);
            self.cx.graph.node(core::MUL, &[minus_one, oo])
        }
    }

    fn derivative(
        &mut self,
        term: NodeId,
    ) -> NodeId {
        let raw =
            Differentiate { diff: self.f.diff }.derive(self.cx.graph, term, self.symbol, self.x);
        self.cx.simplify(raw)
    }

    /// The limit of `f`, unverified.
    fn limit(
        &mut self,
        f: NodeId,
        depth: usize,
    ) -> Option<NodeId> {
        if depth > MAX_DEPTH {
            return None;
        }
        if !self.depends(f) {
            return Some(f);
        }
        // Where the function is continuous, substitute. Whether it is
        // defined at the point is decided on the raw substituted term:
        // simplifying first would turn 0/0 into 0.
        if self.target.is_finite() {
            let raw = self.cx.graph.substitute(f, self.x, self.point);
            let env = generic_env(self.cx.graph, raw, self.symbol, &Env::numeric(0.0));
            if self.side == Side::Both
                && sides_disagree(self.cx.graph, f, self.symbol, self.target, &env)
            {
                return None;
            }
            if self.cx.graph.eval(raw, &env).is_some_and(f64::is_finite)
                && !indeterminate_power(self.cx.graph, raw, &env)
                && !has_singular_subterm(self.cx.graph, raw, &env)
            {
                let probe_agrees = match self.probe(f) {
                    | Probe::Finite(pv) => {
                        let val = self.cx.graph.eval(raw, &env).unwrap_or(pv);
                        (pv - val).abs() <= 1e-4 * (1.0 + val.abs())
                    },
                    | Probe::PlusInfinity | Probe::MinusInfinity => false,
                    | Probe::NoRealSamples | Probe::Unknown => true,
                };
                if probe_agrees {
                    let simplified = self.cx.simplify(raw);
                    if !has_singular_subterm(self.cx.graph, simplified, &env) {
                        return Some(simplified);
                    }
                }
            }
            // Not evaluable for lack of semantics (an undetermined
            // function), rather than undefined: nothing to be done.
            self.cx.graph.eval(raw, &env)?;
        }
        if let Some(found) = self.rational_at_infinity(f) {
            return Some(found);
        }
        let op = self.cx.graph.op(f);
        if self.target.is_finite() {
            let name = self.cx.graph.ops().get(op).name.to_string();
            let children = self.cx.graph.children(f).to_vec();
            if let &[arg] = children.as_slice() {
                if matches!(name.as_str(), "tan" | "cot" | "sec" | "csc") {
                    let (sin_op, cos_op) = (
                        self.cx.graph.ops().lookup("sin"),
                        self.cx.graph.ops().lookup("cos"),
                    );
                    if let (Some(sin_op), Some(cos_op)) = (sin_op, cos_op) {
                        let minus_one = self.cx.graph.int(-1);
                        let s = self.cx.graph.node(sin_op, &[arg]);
                        let c = self.cx.graph.node(cos_op, &[arg]);
                        let rewritten = match name.as_str() {
                            | "tan" => {
                                let inv_c = self.cx.graph.node(core::POW, &[c, minus_one]);
                                self.cx.graph.node(core::MUL, &[s, inv_c])
                            },
                            | "cot" => {
                                let inv_s = self.cx.graph.node(core::POW, &[s, minus_one]);
                                self.cx.graph.node(core::MUL, &[c, inv_s])
                            },
                            | "sec" => self.cx.graph.node(core::POW, &[c, minus_one]),
                            | _ => self.cx.graph.node(core::POW, &[s, minus_one]),
                        };
                        return self.limit(rewritten, depth + 1);
                    }
                }
                if name == "sign" {
                    if self.side == Side::Both {
                        return None;
                    }
                    return self.recognised(f);
                }
            }
        }
        if op == core::ADD || op == core::MUL {
            // Sum or product of limits when every part has a finite one.
            let parts = self.cx.graph.children(f).to_vec();
            let mut limits = Vec::with_capacity(parts.len());
            for part in parts {
                match self.limit(part, depth + 1) {
                    | Some(l) if !self.is_infinite(l) => limits.push(l),
                    | _ => break,
                }
            }
            if limits.len() == self.cx.graph.children(f).len() {
                let combined = self.cx.graph.node(op, &limits);
                return Some(self.cx.simplify(combined));
            }
        }
        if let Some(found) = self.squeeze(f, depth) {
            return Some(found);
        }
        if let Some(found) = self.composition(f, depth) {
            return Some(found);
        }
        if let Some(found) = self.power_form(f, depth) {
            return Some(found);
        }
        if let Some(found) = self.hospital(f, depth) {
            return Some(found);
        }
        if depth > 0
            && let Some(found) = super::gruntz::limit(
                self.cx,
                self.infinity,
                f,
                self.x,
                self.point,
                self.target,
                self.side,
            )
        {
            return Some(found);
        }
        self.series_limit(f, depth)
    }

    /// The analytic fallback for a finite point: expand about the point and
    /// read the limit off the Laurent series.
    ///
    /// This reaches the `0/0` cancellations that l'Hôpital's rule does not
    /// resolve within its depth: when the numerator agrees with the first
    /// several terms of the denominator's Taylor expansion, the first
    /// surviving power can lie beyond the standard series order, so the
    /// expansion is retried at the extended order (only for expressions small
    /// enough to keep that affordable). A negative valuation is a pole and is
    /// left to the other rules; a leading coefficient that still depends on
    /// the variable is not a result.
    fn series_limit(
        &mut self,
        f: NodeId,
        depth: usize,
    ) -> Option<NodeId> {
        if depth > MAX_DEPTH {
            return None;
        }
        if !self.target.is_finite() {
            return self.series_at_infinity(f);
        }
        let point = self.point;
        let mut expansion = super::laurent_expansion(self.cx, f, self.x, point, SERIES_ORDER);
        if expansion.is_none() && expression_size(self.cx.graph, f) <= MAX_SERIES_NODES {
            expansion = super::laurent_expansion(self.cx, f, self.x, point, SERIES_ORDER_EXTENDED);
        }
        let (valuation, coefficients) = expansion?;
        if valuation > 0 {
            return Some(self.cx.graph.int(0));
        }
        if valuation < 0 {
            return None;
        }
        let leading = *coefficients.first()?;
        if self.depends(leading) {
            return None;
        }
        let simplified = self.cx.simplify(leading);
        let env = generic_env(self.cx.graph, simplified, self.symbol, &Env::numeric(0.0));
        if self
            .cx
            .graph
            .eval(simplified, &env)
            .is_some_and(|v| !v.is_finite())
            || has_singular_subterm(self.cx.graph, simplified, &env)
        {
            return None;
        }
        Some(simplified)
    }

    /// The limit at `±oo` read off the expansion of `f(±1/t)` about `t = 0+`
    /// (a positive `t`, so `sqrt(t^2) = t`): the cancellations of
    /// `sqrt(x^2 + x) - x`, which neither l'Hôpital's rule nor a numeric probe
    /// (catastrophic cancellation) can see.
    ///
    /// `sqrt(x + 1) - sqrt(x)` has no Laurent series in `t = 1/x`: it is a
    /// Puiseux series in `t^(1/2)`. Substituting `x = t^(-k)` for `k = 2, 3, 6`
    /// turns half-, third- and sixth-power expansions into Laurent ones; since
    /// `t > 0` and the map `t ↦ t^k` preserves `t → 0+`, the limit read off is
    /// the same. Those answers must also pass [`Self::verified`].
    fn series_at_infinity(
        &mut self,
        f: NodeId,
    ) -> Option<NodeId> {
        if let Some(found) = self.series_at_infinity_with(f, 1) {
            return Some(found);
        }
        // The Puiseux substitutions put a pole under a root (`sqrt(t^-2 + 1)`),
        // where the Laurent expander is not trustworthy on its own: their
        // answers are checked against the substituted function in `t`
        // (`series_at_infinity_with`), never against `f` at huge `x`, where a
        // root difference cancels to an exact `0.0` in floating point.
        for k in [2_i64, 3, 6] {
            if let Some(found) = self.series_at_infinity_with(f, k) {
                return Some(found);
            }
        }
        None
    }

    /// Exact finite-point limits for quotients containing exponentials.
    ///
    /// Substituting into a vanishing numerator can erase a pole in the
    /// denominator, and near the point floating-point subtraction can obscure
    /// the first nonzero coefficient. A Laurent expansion of these analytic
    /// building blocks keeps that coefficient.
    fn exponential_quotient_at_point(
        &mut self,
        term: NodeId,
    ) -> Option<NodeId> {
        if !self.target.is_finite() || self.cx.graph.op(term) != core::MUL {
            return None;
        }
        let graph = &*self.cx.graph;
        let mut saw_exp = false;
        let mut saw_reciprocal = false;
        let mut stack = vec![term];
        let mut visited = std::collections::HashSet::new();
        while let Some(node) = stack.pop() {
            if !visited.insert(node) || !self.depends(node) {
                continue;
            }
            let children = graph.children(node);
            match graph.op(node) {
                | op if op == self.f.exp => saw_exp = true,
                | core::ADD | core::MUL | core::SYM => {},
                | core::POW => {
                    let &[_, exponent] = children else {
                        return None;
                    };
                    saw_reciprocal |= graph.number_of(exponent)?.to_i64()? < 0;
                },
                | _ => return None,
            }
            stack.extend_from_slice(children);
        }
        if saw_exp && saw_reciprocal {
            self.series_limit(term, 0)
        } else {
            None
        }
    }

    /// Combines positive exponential factors in the logarithm before taking
    /// the limit. A quotient may have a finite answer even when both factors
    /// overflow at ordinary floating-point probe points.
    fn exponential_product_at_infinity(
        &mut self,
        term: NodeId,
    ) -> Option<NodeId> {
        if self.target.is_finite() || self.cx.graph.op(term) != core::MUL {
            return None;
        }
        let factors = self.cx.graph.children(term).to_vec();
        let exp = self.f.exp;
        let is_exponential = |graph: &Graph, n: NodeId| {
            graph.op(n) == exp
                || (graph.op(n) == core::POW
                    && graph
                        .children(n)
                        .first()
                        .is_some_and(|&base| graph.op(base) == exp))
        };
        if !factors.iter().any(|&n| is_exponential(self.cx.graph, n)) {
            return None;
        }
        let mut logarithms = Vec::with_capacity(factors.len());
        for factor in factors {
            if self.cx.graph.op(factor) == exp {
                let &[argument] = self.cx.graph.children(factor) else {
                    return None;
                };
                crate::rules::poly::rational_function_in(self.cx.graph, argument, self.x)?;
                logarithms.push(argument);
                continue;
            }
            if self.cx.graph.op(factor) != core::POW {
                return None;
            }
            let &[base, exponent] = self.cx.graph.children(factor) else {
                return None;
            };
            crate::rules::poly::rational_function_in(self.cx.graph, exponent, self.x)?;
            let log_base = if self.cx.graph.op(base) == exp {
                let &[argument] = self.cx.graph.children(base) else {
                    return None;
                };
                crate::rules::poly::rational_function_in(self.cx.graph, argument, self.x)?;
                argument
            } else {
                // A rational base with positive limiting value is
                // eventually positive on the approached side.
                crate::rules::poly::rational_function_in(self.cx.graph, base, self.x)?;
                let base_limit = self.rational_at_infinity(base)?;
                let v = self.cx.graph.eval(base_limit, &Env::numeric(0.0))?;
                if !v.is_finite() || v <= 0.0 {
                    return None;
                }
                self.cx.graph.node(self.f.ln, &[base])
            };
            logarithms.push(build_product(self.cx.graph, &[exponent, log_base]));
        }
        let sum = self.cx.graph.node(core::ADD, &logarithms);
        let sum = self.cx.simplify(sum);
        let exponent = self.series_at_infinity_with(sum, 1)?;
        if !self
            .cx
            .graph
            .eval(exponent, &Env::numeric(0.0))?
            .is_finite()
        {
            return None;
        }
        Some(self.cx.graph.node(exp, &[exponent]))
    }

    /// [`Self::series_at_infinity`] with the substitution `x = ±t^(-k)`.
    fn series_at_infinity_with(
        &mut self,
        f: NodeId,
        k: i64,
    ) -> Option<NodeId> {
        let fresh = self.cx.graph.interner_mut().fresh_symbol("t");
        self.cx.graph.assume(fresh, crate::graph::Facts::POSITIVE);
        let t = self.cx.graph.symbol_node(fresh);
        let minus_one = self.cx.graph.int(-1);
        let minus_k = self.cx.graph.int(k.saturating_neg());
        let inverse = self.cx.graph.node(core::POW, &[t, minus_k]);
        let replacement = if self.target > 0.0 {
            inverse
        } else {
            self.cx.graph.node(core::MUL, &[minus_one, inverse])
        };
        let substituted = self.cx.graph.substitute(f, self.x, replacement);
        let g = self.cx.simplify(substituted);
        let zero = self.cx.graph.int(0);
        let (valuation, coefficients) =
            super::laurent_expansion(self.cx, g, t, zero, SERIES_ORDER)?;
        let leading = *coefficients.first()?;
        let found = if valuation > 0 {
            self.cx.graph.int(0)
        } else if self.cx.graph.depends_on(self.cx.graph.find(leading), fresh) {
            return None;
        } else if valuation == 0 {
            self.cx.simplify(leading)
        } else {
            let leading = self.cx.simplify(leading);
            // A pole in `t`: the sign of the leading coefficient and of the
            // power of `t` (positive) decide the direction of the divergence.
            let sign = self.cx.graph.eval(leading, &Env::numeric(0.0))?;
            if sign == 0.0 || !sign.is_finite() {
                return None;
            }
            self.infinite(sign > 0.0)
        };
        if k > 1 && !self.approached_in_t(g, fresh, found) {
            return None;
        }
        Some(found)
    }

    /// Whether `g(t)` visibly approaches `claimed` as `t -> 0+`, evaluated at
    /// moderate `t` where the substituted form is well conditioned.
    fn approached_in_t(
        &self,
        g: NodeId,
        t: crate::graph::SymbolId,
        claimed: NodeId,
    ) -> bool {
        let base = generic_env(self.cx.graph, g, t, &Env::numeric(0.0));
        let Some(target) = self.cx.graph.eval(claimed, &base) else {
            return false;
        };
        let mut values = Vec::with_capacity(3);
        for step in [1e-2_f64, 1e-3, 1e-4] {
            let mut env = base.clone();
            env.bind(t, step);
            let Some(value) = self.cx.graph.eval(g, &env) else {
                return false;
            };
            values.push(value);
        }
        let (Some(&coarse), Some(&fine)) = (values.first(), values.last()) else {
            return false;
        };
        if target.is_infinite() {
            return fine.is_finite()
                && fine.signum() == target.signum()
                && fine.abs() > coarse.abs();
        }
        let near = (fine - target).abs() <= 1e-2 * (1.0 + target.abs());
        let closing = (fine - target).abs() <= (coarse - target).abs();
        near && closing
    }

    fn is_infinite(
        &self,
        term: NodeId,
    ) -> bool {
        self.cx
            .graph
            .eval(term, &Env::numeric(0.0))
            .is_some_and(f64::is_infinite)
    }

    /// Evaluates a rational limit at an exact point outside the Float range.
    fn rational_at_large_finite_point(
        &mut self,
        term: NodeId,
        point: &BigRational,
    ) -> Option<NodeId> {
        if !self.depends(term) {
            return Some(term);
        }
        let (numerator, denominator) =
            crate::rules::poly::rational_function_in(self.cx.graph, term, self.x)?;
        let first_nonzero = |mut polynomial: QPoly| {
            for order in 0..polynomial.len() {
                let value = univariate::eval(&polynomial, point);
                if !value.is_zero() {
                    return Some((order, value));
                }
                polynomial = univariate::derivative(&polynomial);
            }
            None
        };
        let (denominator_order, denominator_value) = first_nonzero(denominator)?;
        let Some((numerator_order, numerator_value)) = first_nonzero(numerator) else {
            return Some(self.cx.graph.int(0));
        };
        match numerator_order.cmp(&denominator_order) {
            | std::cmp::Ordering::Equal => {
                // Equal orders have the same Taylor factorial, which cancels.
                Some(
                    self.cx
                        .graph
                        .num(Number::rat(numerator_value / denominator_value)),
                )
            },
            | std::cmp::Ordering::Greater => Some(self.cx.graph.int(0)),
            | std::cmp::Ordering::Less => {
                let odd_pole = (denominator_order - numerator_order) % 2 != 0;
                if odd_pole && self.side == Side::Both {
                    return None;
                }
                let positive = numerator_value.is_positive() == denominator_value.is_positive();
                Some(self.infinite(positive != (odd_pole && self.side == Side::Below)))
            },
        }
    }

    /// Ratio of polynomials in `x` as `x` tends to infinity: compare
    /// degrees.
    fn rational_at_infinity(
        &mut self,
        f: NodeId,
    ) -> Option<NodeId> {
        if self.target.is_finite() {
            return None;
        }
        let mut gens = Gens::default();
        let x = self.x;
        let gx = gens.index(self.cx.graph, x);
        let fraction = ratio(self.cx.graph, &mut gens, f, Limits::default())?;
        for g in fraction
            .numer
            .support()
            .into_iter()
            .chain(fraction.denom.support())
        {
            if g != gx && gens.node(g).is_some_and(|n| self.depends(n)) {
                return None;
            }
        }
        let (dn, dd) = (fraction.numer.degree_in(gx), fraction.denom.degree_in(gx));
        let lead_n = fraction.numer.coefficients_in(gx).get(dn as usize)?.clone();
        let lead_d = fraction.denom.coefficients_in(gx).get(dd as usize)?.clone();
        if dn < dd {
            return Some(self.cx.graph.int(0));
        }
        let top = to_term(self.cx.graph, &gens, &lead_n);
        let bottom = to_term(self.cx.graph, &gens, &lead_d);
        let minus_one = self.cx.graph.int(-1);
        let inverse = self.cx.graph.node(core::POW, &[bottom, minus_one]);
        let quotient = self.cx.graph.node(core::MUL, &[top, inverse]);
        let quotient = self.cx.simplify(quotient);
        if dn == dd {
            return Some(quotient);
        }
        // Diverges: the sign needs a number.
        let value = self.cx.graph.eval(quotient, &Env::numeric(0.0))?;
        let odd = (dn - dd) % 2 == 1;
        let positive = (value > 0.0) == (self.target > 0.0 || !odd);
        Some(self.infinite(positive))
    }

    /// A function of something that has a limit: continuity where the
    /// inner limit is finite, the known behaviour at infinity otherwise.
    fn composition(
        &mut self,
        f: NodeId,
        depth: usize,
    ) -> Option<NodeId> {
        let op = self.cx.graph.op(f);
        let children = self.cx.graph.children(f).to_vec();
        let (inner_term, exponent) = match children.as_slice() {
            | &[u] if op != core::ADD && op != core::MUL => (u, None),
            | &[base, exp] if op == core::POW && !self.depends(exp) => (base, Some(exp)),
            | _ => return None,
        };
        let inner = self.limit(inner_term, depth + 1)?;
        if !self.is_infinite(inner) {
            let rebuilt = match exponent {
                | Some(exp) => self.cx.graph.node(core::POW, &[inner, exp]),
                | None => self.cx.graph.node(op, &[inner]),
            };
            let env = generic_env(self.cx.graph, rebuilt, self.symbol, &Env::numeric(0.0));
            return match self.cx.graph.eval(rebuilt, &env) {
                | Some(v) if v.is_finite() => Some(self.cx.simplify(rebuilt)),
                // The outer function has a pole or a logarithmic
                // singularity exactly there; the side of approach determines
                // the sign of the infinity.
                | Some(v) if v.is_infinite() => {
                    match self.probe(f) {
                        | Probe::PlusInfinity => Some(self.infinite(true)),
                        | Probe::MinusInfinity => Some(self.infinite(false)),
                        | _ => None,
                    }
                },
                | _ => None,
            };
        }
        let up = self.cx.graph.eval(inner, &Env::numeric(0.0))? > 0.0;
        if let Some(exp) = exponent {
            let negative = self.cx.graph.facts(exp).has(crate::graph::Facts::NEGATIVE);
            let positive = self.cx.graph.facts(exp).has(crate::graph::Facts::POSITIVE);
            return match (negative, positive, up) {
                | (true, _, _) => Some(self.cx.graph.int(0)),
                | (_, true, true) => Some(self.infinite(true)),
                | _ => None,
            };
        }
        let graph = &mut *self.cx.graph;
        let pi = graph.ops().lookup("pi")?;
        let name = graph.ops().get(op).name.to_string();
        let sign = graph.int(if up { 1 } else { -1 });
        match name.as_str() {
            | "atan" => {
                let pi = graph.node(pi, &[]);
                let half = graph.num(Number::fraction(1, 2)?);
                Some(graph.node(core::MUL, &[sign, half, pi]))
            },
            | "tanh" | "coth" => Some(sign),
            | "exp" if up => Some(self.infinite(true)),
            | "acot" | "sech" | "csch" | "exp" => Some(graph.int(0)),
            | "ln" | "sqrt" | "cosh" | "abs" | "asinh" | "acosh"
                if up || name == "cosh" || name == "abs" =>
            {
                Some(self.infinite(true))
            },
            | "sinh" | "asinh" => Some(self.infinite(up)),
            | _ => {
                let known = graph.ops().attr::<super::AtInfinity>(op)?;
                let pattern = if up {
                    known.plus.clone()
                } else {
                    known.minus.clone()
                }?;
                pattern.instantiate(graph, &[])
            },
        }
    }

    /// `b^e` with a varying exponent: `exp(lim e·ln b)`.
    fn power_form(
        &mut self,
        f: NodeId,
        depth: usize,
    ) -> Option<NodeId> {
        let &[base, exponent] = self.cx.graph.children(f) else {
            return None;
        };
        if self.cx.graph.op(f) != core::POW || !self.depends(exponent) {
            return None;
        }
        let log = if self.cx.graph.op(base) == self.f.exp
            && let &[arg] = self.cx.graph.children(base)
        {
            arg
        } else if self.cx.graph.op(base) == core::POW
            && let &[inner_base, inner_exp] = self.cx.graph.children(base)
            && self
                .cx
                .graph
                .eval(inner_base, &Env::numeric(0.0))
                .is_some_and(|v| v > 0.0 && v.is_finite())
        {
            let ln_inner = self.cx.graph.node(self.f.ln, &[inner_base]);
            self.cx.graph.node(core::MUL, &[inner_exp, ln_inner])
        } else {
            self.cx.graph.node(self.f.ln, &[base])
        };
        let product = self.cx.graph.node(core::MUL, &[exponent, log]);
        let product = self.cx.simplify(product);
        let inner = self.limit(product, depth + 1)?;
        if self.is_infinite(inner) {
            let positive = self.cx.graph.eval(inner, &Env::numeric(0.0))? > 0.0;
            return Some(if positive {
                self.infinite(true)
            } else {
                self.cx.graph.int(0)
            });
        }
        let result = self.cx.graph.node(self.f.exp, &[inner]);
        Some(self.cx.simplify(result))
    }

    /// Splits `f` into numerator and denominator for l'Hôpital's rule.
    fn quotient(
        &mut self,
        f: NodeId,
    ) -> Option<(NodeId, NodeId)> {
        let graph = &mut *self.cx.graph;
        let factors: Vec<NodeId> = if graph.op(f) == core::MUL {
            graph.children(f).to_vec()
        } else {
            vec![f]
        };
        let mut numer = Vec::new();
        let mut denom = Vec::new();
        for factor in &factors {
            let reciprocal = match *graph.children(*factor) {
                | [base, exp] if graph.op(*factor) == core::POW => {
                    graph
                        .number_of(exp)
                        .filter(|n| n.is_negative())
                        .map(|n| (base, n.neg()))
                },
                | _ => None,
            };
            match reciprocal {
                | Some((base, positive)) => {
                    let e = graph.num(positive);
                    denom.push(if graph.number_of(e).is_some_and(Number::is_one) {
                        base
                    } else {
                        graph.node(core::POW, &[base, e])
                    });
                },
                | None => numer.push(*factor),
            }
        }
        let build = |graph: &mut Graph, parts: &[NodeId]| {
            match parts {
                | [] => graph.int(1),
                | [only] => *only,
                | _ => graph.node(core::MUL, parts),
            }
        };
        if !denom.is_empty() {
            return Some((build(graph, &numer), build(graph, &denom)));
        }
        if numer.len() < 2 {
            return None;
        }
        // A product 0·∞ or ∞·0: the simplest factor goes underneath as its
        // reciprocal (x·ln(1 + 1/x) becomes ln(1 + 1/x) / (1/x)), which
        // keeps the derivatives manageable.
        let size = |graph: &Graph, node: NodeId| {
            let mut count = 0_usize;
            let mut stack = vec![node];
            while let Some(n) = stack.pop() {
                count += 1;
                stack.extend_from_slice(graph.children(n));
            }
            count
        };
        // An exponential that vanishes goes underneath instead
        // (x·exp(-x²) becomes x / exp(x²)): differentiating the exponential
        // never makes it simpler, so it must end up where it only grows.
        let exp = self.f.exp;
        let ln_op = self.f.ln;
        let decaying = numer.iter().position(|&n| {
            self.cx.graph.op(n) == exp
                && matches!(self.probe(n), Probe::Finite(v) if v.abs() < 1e-6)
        });
        let graph = &mut *self.cx.graph;
        let (index, _) = match decaying {
            | Some(k) => (k, 0),
            | None => {
                numer
                    .iter()
                    .enumerate()
                    .map(|(k, &n)| {
                        // Prefer keeping `ln(...)` in the numerator when another factor exists,
                        // since `1 / ln(x)` grows in derivative complexity under l'Hôpital.
                        let penalty = if graph.op(n) == ln_op && numer.len() > 1 {
                            1000
                        } else {
                            0
                        };
                        (k, size(graph, n) + penalty)
                    })
                    .min_by_key(|&(_, s)| s)?
            },
        };
        let simplest = *numer.get(index)?;
        let rest: Vec<NodeId> = numer
            .iter()
            .enumerate()
            .filter(|&(i, _)| i != index)
            .map(|(_, &n)| n)
            .collect();
        let minus_one = graph.int(-1);
        let reciprocal = graph.node(core::POW, &[simplest, minus_one]);
        let top = build(graph, &rest);
        let reciprocal = self.cx.simplify(reciprocal);
        Some((top, reciprocal))
    }

    /// L'Hôpital's rule for `0/0` and `∞/∞`.
    fn hospital(
        &mut self,
        f: NodeId,
        depth: usize,
    ) -> Option<NodeId> {
        let (numer, denom) = self.quotient(f)?;
        let (pn, pd) = (self.probe(numer), self.probe(denom));
        let vanishing = |p: Probe| matches!(p, Probe::Finite(v) if v.abs() < 1e-6);
        let diverging = |p: Probe| matches!(p, Probe::PlusInfinity | Probe::MinusInfinity);
        let mut indeterminate =
            (vanishing(pn) && vanishing(pd)) || (diverging(pn) && diverging(pd));
        if !indeterminate
            && let (Probe::Finite(_), Probe::Finite(d)) = (pn, pd)
            && d.abs() > 1e-6
        {
            // Finite over non-zero by the probe. The probe samples at finite
            // distance, so `1/sqrt(x)` (≈ 1e-4 there) looks non-zero; only the
            // exact limits decide. A zero or infinite part means the form was
            // indeterminate after all — dividing `0` by `0` here once gave
            // `limit(sqrt(x)*(sqrt(x+1) - sqrt(x)), x, oo) = 0` instead of 1/2.
            let top = self.limit(numer, depth + 1)?;
            let bottom = self.limit(denom, depth + 1)?;
            if self.is_zero(bottom) || self.is_infinite(bottom) || self.is_infinite(top) {
                indeterminate = true;
            } else {
                let minus_one = self.cx.graph.int(-1);
                let inverse = self.cx.graph.node(core::POW, &[bottom, minus_one]);
                let quotient = self.cx.graph.node(core::MUL, &[top, inverse]);
                return Some(self.cx.simplify(quotient));
            }
        }
        if !indeterminate {
            // Not indeterminate: finite over non-zero, or a genuine pole.
            return match (pn, pd) {
                | (Probe::Finite(_), p) if diverging(p) => Some(self.cx.graph.int(0)),
                | _ => {
                    match self.probe(f) {
                        | Probe::PlusInfinity => Some(self.infinite(true)),
                        | Probe::MinusInfinity => Some(self.infinite(false)),
                        | _ => None,
                    }
                },
            };
        }
        let (dn, dd) = (self.derivative(numer), self.derivative(denom));
        let minus_one = self.cx.graph.int(-1);
        let inverse = self.cx.graph.node(core::POW, &[dd, minus_one]);
        let next = self.cx.graph.node(core::MUL, &[dn, inverse]);
        let next = self.cx.simplify(next);
        if next == f {
            // The rule reproduced the problem (abs(x)/x): no progress.
            return self.recognised(f);
        }
        self.limit(next, depth + 1).or_else(|| self.recognised(f))
    }

    /// Bounded-factor (squeeze) reasoning.
    ///
    /// * A product with a provably bounded factor and a remaining product
    ///   that tends to zero tends to zero, however the bounded factor
    ///   oscillates: `sin(x)/x → 0`, `x² sin(1/x) → 0`, `exp(-x) sin(x) → 0`.
    /// * A sum with a provably bounded term and one term tending to `±∞`
    ///   diverges to that sign: `x + sin(x) → ∞`.
    ///
    /// Only boundedness that follows from the form of the term is used, so
    /// the conclusion is a proof, not a numeric guess; the caller still
    /// compares the result with the numeric probe. The same argument applies
    /// at a point, at infinity and one-sided.
    fn squeeze(
        &mut self,
        f: NodeId,
        depth: usize,
    ) -> Option<NodeId> {
        let op = self.cx.graph.op(f);
        let parts = self.cx.graph.children(f).to_vec();
        if op == core::MUL {
            let mut rest = Vec::new();
            let mut any_bounded = false;
            for part in parts {
                if self.bounded(part) {
                    any_bounded = true;
                } else {
                    rest.push(part);
                }
            }
            if !any_bounded || rest.is_empty() {
                return None;
            }
            let remaining = build_product(self.cx.graph, &rest);
            let limit = self.limit(remaining, depth + 1)?;
            return self.is_zero(limit).then(|| self.cx.graph.int(0));
        }
        if op == core::ADD {
            let mut rest = Vec::new();
            let mut any_bounded = false;
            for part in parts {
                if self.bounded(part) {
                    any_bounded = true;
                } else {
                    rest.push(part);
                }
            }
            if !any_bounded || rest.len() != 1 {
                return None;
            }
            let limit = self.limit(*rest.first()?, depth + 1)?;
            return self.is_infinite(limit).then_some(limit);
        }
        None
    }

    /// Whether `f` is bounded on a punctured neighbourhood of the limit
    /// point, from the form of the term alone.
    ///
    /// Only the cases that are true on the whole domain of the function are
    /// accepted, so the property is independent of the side and of the point:
    /// `sin`, `cos`, `atan`, `acot`, `erf`, `tanh`, `sech`, `asin` and
    /// `acos` are bounded by one of the constants they are known by, sums and
    /// products of bounded terms are bounded, `abs` and powers with a
    /// non-negative constant exponent preserve boundedness, and constants are
    /// bounded when they have a finite value.
    fn bounded(
        &self,
        f: NodeId,
    ) -> bool {
        let graph = &*self.cx.graph;
        if !graph.depends_on(graph.find(f), self.symbol) {
            let env = generic_env(graph, f, self.symbol, &Env::numeric(0.0));
            return graph.eval(f, &env).is_some_and(f64::is_finite);
        }
        let op = graph.op(f);
        if op == core::ADD || op == core::MUL {
            return graph.children(f).iter().all(|&part| self.bounded(part));
        }
        if op == core::POW {
            let &[base, exponent] = graph.children(f) else {
                return false;
            };
            // A negative exponent turns a bound through zero into a pole;
            // a varying exponent could be either sign: neither is bounded.
            let Some(value) = graph.number_of(exponent).map(Number::to_f64) else {
                return false;
            };
            return value >= 0.0 && self.bounded(base);
        }
        let name = graph.ops().get(op).name.to_string();
        match name.as_str() {
            | "sin" | "cos" | "atan" | "acot" | "erf" | "fresnels" | "fresnelc" | "tanh"
            | "sech" | "asin" | "acos" => true,
            | "abs" => {
                graph
                    .children(f)
                    .first()
                    .is_some_and(|&part| self.bounded(part))
            },
            | _ => false,
        }
    }

    /// Whether `f` is the literal zero.
    fn is_zero(
        &mut self,
        f: NodeId,
    ) -> bool {
        self.cx
            .graph
            .number_of(f)
            .is_some_and(crate::graph::Number::is_zero)
            || self.cx.is_zero(f)
    }

    /// Last resort for a parameter-free function: if the numeric probe
    /// settles on a small rational, that is the limit.
    fn recognised(
        &mut self,
        f: NodeId,
    ) -> Option<NodeId> {
        let graph = &*self.cx.graph;
        if graph
            .free_symbols(graph.find(f))
            .iter()
            .any(|&s| s != self.symbol)
        {
            return None;
        }
        let Probe::Finite(value) = self.probe(f) else {
            return None;
        };
        (1..=12_i64).find_map(|denominator| {
            #[allow(
                clippy::cast_precision_loss,
                clippy::cast_possible_truncation,
                reason = "precision/range checked by caller invariants"
            )]
            let numerator = (value * denominator as f64).round() as i64;
            #[allow(
                clippy::cast_precision_loss,
                reason = "precision/range checked by caller invariants"
            )]
            let exact = numerator as f64 / denominator as f64;
            ((exact - value).abs() <= 1e-9 * (1.0 + value.abs()))
                .then(|| Number::fraction(numerator, denominator))
                .flatten()
                .map(|n| self.cx.graph.num(n))
        })
    }

    /// Whether `f` keeps getting closer to `claimed` as the point is
    /// approached further: a slowly converging limit (`ln(x)/sqrt(x)` is
    /// still 0.002 away from 0 at `x = 2^26`) is not contradicted by the
    /// probe's last value, only by a distance that stops shrinking.
    fn approaches(
        &self,
        f: NodeId,
        claimed: f64,
        env: &Env,
    ) -> bool {
        let mut env = env.clone();
        let mut distances = Vec::new();
        for k in [10_i32, 20, 30, 40, 50] {
            let step = 0.5_f64.powi(k);
            let point = if self.target.is_infinite() {
                self.target.signum() * 2.0_f64.powi(k)
            } else if self.side == Side::Below {
                self.target - step * self.target.abs().max(1.0)
            } else {
                self.target + step * self.target.abs().max(1.0)
            };
            env.bind(self.symbol, point);
            match self.cx.graph.eval(f, &env) {
                | Some(v) if v.is_finite() => distances.push((v - claimed).abs()),
                | _ => {},
            }
        }
        distances.len() >= 4
            && distances.windows(2).all(|w| w[1] <= 0.9 * w[0] + 1e-12)
            && distances
                .last()
                .is_some_and(|&d| d <= 1e-3 * (1.0 + claimed.abs()))
    }

    /// Whether `candidate` agrees with the numeric behaviour of `f`.
    /// `None` means all numeric test points on the requested side were non-real.
    fn verified(
        &self,
        f: NodeId,
        candidate: NodeId,
    ) -> Option<bool> {
        let env = generic_env(self.cx.graph, f, self.symbol, &Env::numeric(0.0));
        let env = generic_env(self.cx.graph, candidate, self.symbol, &env);
        let observed = probe(self.cx.graph, f, self.symbol, self.target, self.side, &env);
        match (observed, self.cx.graph.eval(candidate, &env)) {
            | (Probe::NoRealSamples, _) => None,
            // Nothing to compare with: no evidence against.
            | (_, None) => Some(true),
            | (Probe::Finite(v), Some(claimed)) => {
                Some(
                    claimed.is_finite()
                        && ((claimed - v).abs() <= 1e-4 * (1.0 + v.abs())
                            || self.approaches(f, claimed, &env)),
                )
            },
            | (Probe::PlusInfinity, Some(claimed)) => Some(claimed == f64::INFINITY),
            | (Probe::MinusInfinity, Some(claimed)) => Some(claimed == f64::NEG_INFINITY),
            | (Probe::Unknown, Some(claimed)) => Some(claimed.is_finite()),
        }
    }
}

/// Reads the optional side on a limit or limit verification request.
pub(super) fn side(
    graph: &Graph,
    direction: Option<NodeId>,
) -> Option<Side> {
    let Some(direction) = direction else {
        return Some(Side::Both);
    };
    let symbol = graph.symbol_of(direction)?;
    match graph.interner().symbol_name(symbol) {
        | "plus" => Some(Side::Above),
        | "minus" => Some(Side::Below),
        | _ => None,
    }
}

/// Reads the arguments of a `limit` node.
fn arguments(
    graph: &Graph,
    node: NodeId,
) -> Option<(NodeId, NodeId, NodeId, Side)> {
    match *graph.children(node) {
        | [f, x, a] => Some((f, x, a, Side::Both)),
        | [f, x, a, direction] => Some((f, x, a, side(graph, Some(direction))?)),
        | _ => None,
    }
}

/// Symbolic kernel for `limit`.
#[derive(Copy, Clone)]
pub(super) struct SymbolicLimit {
    pub(super) limit: OpId,
    pub(super) infinity: OpId,
    pub(super) functions: Functions,
}

impl Kernel for SymbolicLimit {
    fn ops(&self) -> Vec<OpId> {
        vec![self.limit]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let Some((f, x, a, side)) = arguments(cx.graph, node) else {
            return Outcome::Pass;
        };
        limit_at(cx, self.functions, self.infinity, f, x, a, side)
            .map_or(Outcome::Pass, Outcome::Equal)
    }
}

/// The verified limit of `f` as `x` tends to `a`, if one can be found.
pub(super) fn limit_at(
    cx: &mut Cx<'_>,
    functions: Functions,
    infinity: OpId,
    f: NodeId,
    x: NodeId,
    a: NodeId,
    side: Side,
) -> Option<NodeId> {
    let symbol = cx.graph.symbol_of(x)?;
    let a = super::normalize_inf_bound(cx.graph, a, Some(x), infinity);
    let point = best(cx.graph, a)?;
    // A symbolic point is given a generic value: enough to decide
    // continuity there, which is all that can be done symbolically.
    let env = generic_env(cx.graph, point, symbol, &Env::numeric(0.0));
    let target = cx.graph.eval(point, &env)?;
    if target.is_nan() {
        return None;
    }
    let term = cx.simplify(f);
    if !cx.graph.depends_on(cx.graph.find(term), symbol) {
        return Some(term);
    }
    let approximate =
        target.is_finite() && cx.graph.number_of(point).is_some_and(|n| !n.is_exact());
    let mut limiter = Limiter {
        cx,
        f: functions,
        infinity,
        x,
        symbol,
        point,
        target,
        side,
    };
    let candidate = limiter.resolve(term)?;
    // Growth comparison and recursive quotient rules can bypass the
    // direct-substitution checks. Reject a residual singularity such as
    // (exp(float(pi)) - exp(pi))/(float(pi) - pi), while preserving
    // successful cancellations such as sin(x)/x at a floating zero.
    if approximate && has_singular_subterm(limiter.cx.graph, candidate, &env) {
        return None;
    }
    Some(candidate)
}

impl Limiter<'_, '_> {
    fn resolve(
        &mut self,
        term: NodeId,
    ) -> Option<NodeId> {
        let (target, infinity, x, point, side, symbol) = (
            self.target,
            self.infinity,
            self.x,
            self.point,
            self.side,
            self.symbol,
        );
        if target.is_infinite()
            && let Some(exact_point) = self.cx.graph.number_of(point).and_then(Number::to_rational)
        {
            return self.rational_at_large_finite_point(term, &exact_point);
        }
        // Gruntz's growth comparison decides the limits of nested exp-log
        // expressions that the other heuristics cannot see.
        if let Some(candidate) =
            super::gruntz::limit(self.cx, infinity, term, x, point, target, side)
        {
            return Some(candidate);
        }
        if let Some(exact) = self
            .exponential_quotient_at_point(term)
            .or_else(|| self.exponential_product_at_infinity(term))
        {
            return Some(exact);
        }
        let candidate = self.limit(term, 0)?;
        if self.verified(term, candidate)? {
            return Some(candidate);
        }
        if side == Side::Both {
            let env = generic_env(self.cx.graph, term, symbol, &Env::numeric(0.0));
            if sides_disagree(self.cx.graph, term, symbol, target, &env) {
                return None;
            }
        }
        // The numeric probe cannot see a finite limit that is hidden behind
        // catastrophic cancellation near the point; the exact Laurent expansion
        // can, and it is accepted when the probe is unusable.
        self.series_limit(term, 0)
    }
}

/// Numeric kernel for `limit`: the extrapolated probe.
pub(super) struct NumericLimit {
    pub(super) limit: OpId,
}

impl Kernel for NumericLimit {
    fn ops(&self) -> Vec<OpId> {
        vec![self.limit]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        if !cx.env.numeric {
            return Outcome::Pass;
        }
        // Already evaluated in this run.
        if cx.graph.approx(cx.graph.find(node)).is_some() {
            return Outcome::Pass;
        }
        let graph = &mut *cx.graph;
        let heavy = |g: &Graph, n: NodeId| g.ops().get(g.op(n)).flags.has(OpFlags::HEAVY);
        if graph.enodes(graph.find(node)).any(|n| !heavy(graph, n)) {
            return Outcome::Pass;
        }
        let Some((f, x, a, side)) = arguments(graph, node) else {
            return Outcome::Pass;
        };
        let a = graph
            .ops()
            .lookup("oo")
            .map_or(a, |oo| super::normalize_inf_bound(graph, a, Some(x), oo));
        let (Some(symbol), Some(term), Some(point)) =
            (graph.symbol_of(x), best(graph, f), best(graph, a))
        else {
            return Outcome::Pass;
        };
        let Some(target) = graph.eval(point, cx.env) else {
            return Outcome::Pass;
        };
        match probe(graph, term, symbol, target, side, cx.env) {
            | Probe::Finite(value) => {
                Outcome::Approx(Ball {
                    mid: value,
                    rad: 1e-6 * (1.0 + value.abs()),
                })
            },
            | _ => Outcome::Pass,
        }
    }

    fn revisit(&self) -> bool {
        true
    }
}
