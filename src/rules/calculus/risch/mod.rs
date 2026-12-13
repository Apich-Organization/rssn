//! Risch–Bronstein integration over a tower of monomial extensions.
//!
//! The integrator in `integrate` is a search over rewriting heuristics. This
//! module reduces integrands in a tower
//!
//! ```text
//! Q(x) = K_1 < K_2 < ... < K_n
//! ```
//!
//! The towers can contain primitive, exponential and tangent generators.
//! Their derivations are defined over the field below them. The variable
//! `x` is the first level, which makes rational functions the base case.
//!
//! Integration at the top level follows Bronstein's algorithm:
//!
//! 1. **Hermite reduction** (`hermite`): `f = g' + A/D` with `D` squarefree.
//!    Each highest-multiplicity normal factor `V` yields a modular equation
//!    for an exact term `B/V^(m-1)`. Subtracting its full derivative lowers
//!    the order of the pole and preserves the differential identity.
//! 2. **The logarithmic part** (`log_part`): invert the total derivative
//!    `D_x d` modulo the squarefree denominator `d`. The element `r = A/(D_x d)`
//!    in that residue algebra yields `c*log(gcd(d, r-c))` for each rational
//!    residue `c`. An algebraic residue factor gives the trace of this
//!    expression across its embeddings. Its derivative is checked exactly,
//!    and conjugate pairs render as real logarithms and arctangents.
//! 3. **The polynomial part**: an exponential gives independent first-order
//!    Risch equations for each Laurent mode. The rational-base equations
//!    use pole bounds and descending coefficient elimination. Other levels
//!    also have a bounded simultaneous ansatz, which carries the constants
//!    of the coupled recurrences, as in `∫ log(x)/x = log(x)^2/2`.
//!
//! In an exponential layer `D(theta) = a*theta`, so the factor `theta` is
//! special. Negative Laurent modes at this factor reduce to first-order
//! differential equations over the coefficient field. A tangent layer
//! similarly handles the special factors of `1 + theta^2` separately from
//! the ordinary Hermite reduction.
//!
//! Every candidate is checked by differentiating it back (`Integral` is only
//! returned when `p' == h` holds exactly), and the caller verifies the answer
//! numerically like every other antiderivative.

mod alg;
mod algebraic_extension;
mod certified;
mod constant_residue;
mod ei;
pub(super) mod elem;
mod flat;
pub(super) mod holonomic;
mod hyper;
mod linear_rde;
mod mixed_hyper;
pub(super) mod modular_linear;
mod moments;
mod monomial_rde;
pub(super) mod poly;
mod primitive_rational;
mod rational_rde;
mod recursive_field;
mod residue_obstruction;
mod solve;
mod tangent;
pub(super) mod tower;
mod tower_rde;

#[cfg(test)]
mod tests;

use std::collections::HashMap;

use num_rational::BigRational;

use super::diff::Differentiate;
use super::integrate::Functions;
use crate::graph::Cx;
use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::SymbolId;
use crate::graph::op::core;
use elem::Coeff;
use elem::Elem;
use tower::Kind;
use tower::Tower;

pub(super) use algebraic_extension::ExplicitAnalysis;
pub(super) use algebraic_extension::PrimitiveObstruction;
pub(super) use algebraic_extension::analyze_algebraic_exponential;
pub(super) use algebraic_extension::analyze_algebraic_primitive;
pub(super) use algebraic_extension::analyze_explicit;
pub(super) use algebraic_extension::analyze_quadratic_curve;
pub(super) use algebraic_extension::check_explicit_plane_obstruction;
pub(super) use algebraic_extension::integrate_curve_special;
pub(super) use algebraic_extension::obstruction as kummer_exponential_obstruction;
pub(super) use hyper::check_elementary_obstruction as check_hyperexponential_obstruction;
pub(super) use hyper::check_fourier_obstruction;
pub(super) use hyper::elementary_obstruction as hyperexponential_obstruction;
pub(super) use hyper::fourier_obstruction;
pub(super) use hyper::integrate as integrate_hyperexponential;
pub(super) use hyper::integrate_elementary as integrate_hyperexponential_elementary;
pub(super) use hyper::integrate_kummer;
pub(super) use rational_rde::FourierInconsistency;
pub(super) use rational_rde::RationalInconsistency;
pub(super) use recursive_field::MonomialObstruction;
pub(super) use recursive_field::NormalObstruction;
pub(super) use recursive_field::RelativePrincipalObstruction;
pub(super) use recursive_field::TowerAnalysis;
pub(super) use recursive_field::analyze_expression;
pub(super) use recursive_field::check_monomial_obstruction;
pub(super) use recursive_field::check_normal_obstruction;
pub(super) use recursive_field::check_relative_obstruction;
pub(super) use recursive_field::reduce_expression;
pub(super) use residue_obstruction::logarithmic_integral;
pub(super) use residue_obstruction::nonconstant_residue;

/// Rational numbers, the constant field of the tower.
pub(super) type Q = BigRational;

/// Outer absence means the computation was inconclusive. A successful
/// computation can prove either absence or presence of the requested object.
#[allow(
    clippy::option_option,
    reason = "The outer option propagates an unavailable field operation or exhausted work via ?. The inner option preserves a certified negative answer."
)]
pub(super) type CheckedSearch<T> = Option<Option<T>>;

/// Resource ceiling for conversion and recursive reduction of an input DAG.
const MAX_LEVELS: usize = 16;

pub(super) fn integrate_mixed_hyperexponential(
    cx: &mut Cx<'_>,
    functions: Functions,
    f: NodeId,
    x: NodeId,
) -> Option<NodeId> {
    integrate_mixed_radical(cx, functions, f, x)
        .or_else(|| analyze_algebraic_primitive(cx, functions, f, x)?.ok())
        .or_else(|| {
            match analyze_explicit(cx, functions, f, x, false)? {
                | ExplicitAnalysis::Solved(primitive) => Some(primitive),
                | ExplicitAnalysis::Obstruction(_)
                | ExplicitAnalysis::PlaneObstruction(_)
                | ExplicitAnalysis::Partial { .. } => None,
            }
        })
}

pub(super) fn integrate_mixed_radical(
    cx: &mut Cx<'_>,
    functions: Functions,
    f: NodeId,
    x: NodeId,
) -> Option<NodeId> {
    mixed_hyper::integrate(cx, functions, f, x)
        .or_else(|| algebraic_extension::integrate(cx, functions, f, x))
}

/// A generator of the tower together with the node that spells it.
#[derive(Clone, Copy)]
struct Generator {
    node: NodeId,
    kind: Kind,
}

/// An antiderivative of `f` with respect to `x` when the exact tower
/// algorithms can render one.
pub(super) fn integrate(
    cx: &mut Cx<'_>,
    functions: Functions,
    f: NodeId,
    x: NodeId,
) -> Option<NodeId> {
    match analyze_tower(cx, functions, f, x)? {
        | Ok(primitive) => Some(primitive),
        | Err(_) => None,
    }
}

/// The exact tower result, including qualified failures when every
/// generator of the rational-rate field has been certified independent.
pub(super) fn analyze_tower(
    cx: &mut Cx<'_>,
    functions: Functions,
    f: NodeId,
    x: NodeId,
) -> Option<Result<NodeId, certified::Obstruction>> {
    let symbol = cx.graph.symbol_of(x)?;
    let mut generators = Vec::new();
    collect(cx.graph, f, symbol, functions, &mut generators);
    if generators.len() > MAX_LEVELS {
        return None;
    }
    let (tower, index) = build_tower(cx, functions, &generators, x, symbol)?;
    let depth = tower.depth();
    let element = elem_of(cx.graph, f, depth, x, &index, &mut HashMap::new())?;
    if let Some(primitive) = alg::integrate(&element, &tower)
        .and_then(|integral| render_integral(cx, functions, x, &generators, &integral))
    {
        return Some(Ok(primitive));
    }
    certified::analyze(cx, functions, f, x, generators, Some((&tower, &element)))
}

#[allow(
    dead_code,
    reason = "retained for certified algebraic obstruction checks"
)]
pub(super) fn has_certified_obstruction(
    cx: &mut Cx<'_>,
    functions: Functions,
    f: NodeId,
    x: NodeId,
) -> bool {
    let Some(symbol) = cx.graph.symbol_of(x) else {
        return false;
    };
    let mut generators = Vec::new();
    collect(cx.graph, f, symbol, functions, &mut generators);
    matches!(
        certified::analyze(cx, functions, f, x, generators, None),
        Some(Err(_))
    )
}

/// Endpoint subtraction requires a continuous real branch. Reject
/// unevaluated root ordering and angles whose negative-axis cut has
/// not been excluded.
pub(super) fn has_continuous_real_arguments(
    graph: &Graph,
    input: NodeId,
    variable: NodeId,
) -> bool {
    let atan2 = graph.ops().lookup("atan2");
    let root_of = graph.ops().lookup("root_of");
    if atan2.is_none() && root_of.is_none() {
        return true;
    }
    let variable = graph.symbol_of(variable);
    let mut pending = vec![input];
    let mut visited = std::collections::HashSet::new();
    while let Some(node) = pending.pop() {
        if !visited.insert(node) {
            continue;
        }
        let children = graph.children(node);
        let op = Some(graph.op(node));
        if op == root_of
            && variable.is_some_and(|variable| {
                children
                    .iter()
                    .skip(1)
                    .any(|&coefficient| graph.depends_on(graph.find(coefficient), variable))
            })
        {
            // An ordered root can change branches at a discriminant
            // zero. Local implicit differentiation does not justify
            // comparing the same branch at two endpoints.
            return false;
        }
        if op == atan2
            && let [imaginary, real] = children
            && !graph.facts(*imaginary).has(crate::graph::Facts::NONZERO)
            && !graph.facts(*real).has(crate::graph::Facts::NONNEGATIVE)
        {
            return false;
        }
        pending.extend(children);
    }
    true
}

fn render_integral(
    cx: &mut Cx<'_>,
    functions: Functions,
    x: NodeId,
    generators: &[Generator],
    found: &alg::Integral,
) -> Option<NodeId> {
    let nodes: Vec<NodeId> = generators.iter().map(|g| g.node).collect();
    let mut pieces = Vec::new();
    if !found.rational.is_zero() {
        pieces.push(term_of(cx.graph, &found.rational, x, &nodes)?);
    }
    for term in &found.logs {
        match term {
            | alg::LogTerm::Rational(coefficient, argument) => {
                let inner = term_of(cx.graph, argument, x, &nodes)?;
                let log = cx.graph.node(functions.ln, &[inner]);
                let scale = cx.graph.num(Number::rat(coefficient.clone()));
                pieces.push(product(cx.graph, &[scale, log]));
            },
            | alg::LogTerm::Algebraic(term) => {
                let real = cx.graph.facts(x).has(crate::graph::Facts::REAL);
                pieces.extend(term.render(cx.graph, functions.ln, real, |graph, value| {
                    term_of(graph, value, x, &nodes)
                })?);
            },
        }
    }
    match pieces.len() {
        | 0 => Some(cx.graph.int(0)),
        | 1 => pieces.first().copied(),
        | _ => Some(sum(cx.graph, &pieces)),
    }
}

/// Collects the exponential and logarithmic generators of `f`, ordered by
/// nesting depth.
fn collect(
    graph: &mut Graph,
    f: NodeId,
    symbol: SymbolId,
    functions: Functions,
    out: &mut Vec<Generator>,
) {
    let mut found: Vec<(NodeId, Kind, usize)> = Vec::new();
    let mut memo: HashMap<NodeId, usize> = HashMap::new();
    height(graph, f, symbol, functions, &mut found, &mut memo);
    // Shallower generators come first: each one is a monomial over the
    // field its predecessors generate.
    found.sort_by_key(|&(node, _, level)| (level, node));
    for (node, kind, _) in found {
        if out.iter().any(|g| g.node == node) {
            continue;
        }
        out.push(Generator { node, kind });
    }
}

/// Height of `node`: one more than the deepest generator inside it.
fn height(
    graph: &mut Graph,
    node: NodeId,
    symbol: SymbolId,
    functions: Functions,
    found: &mut Vec<(NodeId, Kind, usize)>,
    memo: &mut HashMap<NodeId, usize>,
) -> usize {
    if let Some(&value) = memo.get(&node) {
        return value;
    }
    let op = graph.op(node);
    let mut inner = 0;
    for child in graph.children(node).to_vec() {
        inner = inner.max(height(graph, child, symbol, functions, found, memo));
    }
    let variable_power = is_variable_power(graph, node, symbol);
    if variable_power {
        // The value keeps its power spelling. Its defining logarithmic
        // derivative still depends on ln(base), even when that generator
        // does not appear elsewhere in the input.
        if let Some(phase) = exponential_phase(graph, functions, node, symbol) {
            inner = inner.max(height(graph, phase, symbol, functions, found, memo));
        }
    }
    let value = if (op == functions.exp
        || op == functions.ln
        || op == functions.atan
        || op == functions.tan
        || variable_power)
        && graph.depends_on(graph.find(node), symbol)
    {
        let kind = if op == functions.exp || variable_power {
            Kind::Exp
        } else if op == functions.ln {
            Kind::Log
        } else if op == functions.tan {
            Kind::Tangent
        } else {
            Kind::Primitive
        };
        let level = inner + 1;
        found.push((node, kind, level));
        level
    } else {
        inner
    };
    memo.insert(node, value);
    value
}

fn is_variable_power(
    graph: &Graph,
    node: NodeId,
    symbol: SymbolId,
) -> bool {
    graph.op(node) == core::POW
        && graph
            .children(node)
            .get(1)
            .is_some_and(|&exponent| graph.depends_on(graph.find(exponent), symbol))
}

/// A logarithmic coordinate for a nonzero exponential generator on the
/// selected analytic branch. This provides a derivative relation and
/// leaves the original power node in the returned expression. In the real
/// model the varying power uses the regular positive-base branch.
fn exponential_phase(
    graph: &mut Graph,
    functions: Functions,
    node: NodeId,
    symbol: SymbolId,
) -> Option<NodeId> {
    if graph.op(node) == functions.exp {
        return graph.children(node).first().copied();
    }
    if !is_variable_power(graph, node, symbol) {
        return None;
    }
    let &[base, exponent] = graph.children(node) else {
        return None;
    };
    let log = graph.node(functions.ln, &[base]);
    Some(product(graph, &[exponent, log]))
}

/// Builds the tower and the map from generator node to level.
fn build_tower(
    cx: &mut Cx<'_>,
    functions: Functions,
    generators: &[Generator],
    x: NodeId,
    symbol: SymbolId,
) -> Option<(Tower, HashMap<NodeId, usize>)> {
    let mut tower = Tower::with_variable();
    let mut index: HashMap<NodeId, usize> = HashMap::new();
    for (position, generator) in generators.iter().enumerate() {
        let level = position + 2;
        let argument = *cx.graph.children(generator.node).first()?;
        let differentiand = match generator.kind {
            | Kind::Primitive => generator.node,
            | Kind::Exp => exponential_phase(cx.graph, functions, generator.node, symbol)?,
            | _ => argument,
        };
        let derivative =
            Differentiate { diff: functions.diff }.derive(cx.graph, differentiand, symbol, x);
        let mut memo = HashMap::new();
        let slope = elem_of(cx.graph, derivative, level - 1, x, &index, &mut memo)?;
        let monomial = match generator.kind {
            | Kind::Exp => (slope, Elem::zero_at(level - 1)),
            | Kind::Log => {
                let mut memo = HashMap::new();
                let value = elem_of(cx.graph, argument, level - 1, x, &index, &mut memo)?;
                (Elem::zero_at(level - 1), slope.mul(&value.inv()?))
            },
            | Kind::Primitive | Kind::Tangent => (Elem::zero_at(level - 1), slope),
        };
        tower.push(generator.kind, monomial.0, monomial.1);
        index.insert(generator.node, level);
    }
    Some((tower, index))
}

/// Converts a term to an element of level `depth`.
fn elem_of(
    graph: &Graph,
    node: NodeId,
    depth: usize,
    x: NodeId,
    index: &HashMap<NodeId, usize>,
    memo: &mut HashMap<NodeId, Elem>,
) -> Option<Elem> {
    if let Some(value) = memo.get(&node) {
        return Some(value.clone());
    }
    let value = if let Some(number) = graph.number_of(node) {
        Elem::Const(number.to_rational()?)
    } else if node == x {
        Elem::gen_at(1)
    } else if let Some(&level) = index.get(&node) {
        if level > depth {
            return None;
        }
        Elem::gen_at(level)
    } else {
        let children = graph.children(node);
        match graph.op(node) {
            | op if op == core::ADD => {
                let mut acc = Elem::zero_at(depth);
                for &child in children {
                    acc = acc.add(&elem_of(graph, child, depth, x, index, memo)?);
                }
                acc
            },
            | op if op == core::MUL => {
                let mut acc = Elem::one_at(depth);
                for &child in children {
                    acc = acc.mul(&elem_of(graph, child, depth, x, index, memo)?);
                }
                acc
            },
            | op if op == core::POW => {
                let [base, exponent] = children else {
                    return None;
                };
                let power = graph.number_of(*exponent)?.to_i64()?;
                if power.unsigned_abs() > 256 {
                    return None;
                }
                elem_of(graph, *base, depth, x, index, memo)?.pow_i(power)?
            },
            | _ => return None,
        }
    };
    memo.insert(node, value.clone());
    Some(value)
}

/// Converts an element of the tower back to a term.
fn term_of(
    graph: &mut Graph,
    element: &Elem,
    x: NodeId,
    generators: &[NodeId],
) -> Option<NodeId> {
    match element {
        | Elem::Const(value) => Some(graph.num(Number::rat(value.clone()))),
        | Elem::Ext(ext) => {
            let theta = if ext.depth == 1 {
                x
            } else {
                *generators.get(ext.depth - 2)?
            };
            let numerator = polynomial_of(graph, &ext.num, theta, x, generators)?;
            let denominator = polynomial_of(graph, &ext.den, theta, x, generators)?;
            if denominator == graph.int(1) {
                return Some(numerator);
            }
            let inverse = {
                let minus_one = graph.int(-1);
                graph.node(core::POW, &[denominator, minus_one])
            };
            Some(product(graph, &[numerator, inverse]))
        },
    }
}

/// `sum c_i theta^i` by Horner's rule.
fn polynomial_of(
    graph: &mut Graph,
    coefficients: &[Elem],
    theta: NodeId,
    x: NodeId,
    generators: &[NodeId],
) -> Option<NodeId> {
    let mut acc = graph.int(0);
    for coefficient in coefficients.iter().rev() {
        let shifted = product(graph, &[acc, theta]);
        acc = if coefficient.is_zero() {
            shifted
        } else {
            let value = term_of(graph, coefficient, x, generators)?;
            sum(graph, &[shifted, value])
        };
    }
    Some(acc)
}

fn sum(
    graph: &mut Graph,
    terms: &[NodeId],
) -> NodeId {
    match terms {
        | [] => graph.int(0),
        | [only] => *only,
        | _ => graph.node(core::ADD, terms),
    }
}

fn product(
    graph: &mut Graph,
    factors: &[NodeId],
) -> NodeId {
    match factors {
        | [] => graph.int(1),
        | [only] => *only,
        | _ => graph.node(core::MUL, factors),
    }
}
