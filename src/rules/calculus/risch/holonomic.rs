//! Exact primitives in tensor products of differential modules.
//!
//! If the columns of a basis B satisfy B' = M B, integration of bᵀ B
//! amounts to c' = -Mᵀ c + b. We form only the orbit of each monomial
//! under the Leibniz rule. A degree-d product in a single pair has at most
//! d+1 states, not 2^d. Inhomogeneous chains can lower the degree and
//! couple different families. Only weakly disconnected parts of the
//! reachable derivative graph are safe to solve independently.
//!
//! The free module can map non-injectively to functions (Wronskians,
//! trigonometric identities). Equality in the module is sufficient; a
//! failed solve is never a certificate of non-integrability. All identities
//! are local on common regular branches of the input and the primitive.

mod chains;
mod hypergeometric;
pub(in crate::rules::calculus) use hypergeometric::pfq_derivative;
mod orbit;
#[cfg(test)]
mod tests;

use std::collections::BTreeMap;
use std::collections::HashSet;

use num_traits::One;
use num_traits::Signed;
use num_traits::ToPrimitive;
use num_traits::Zero;

use super::Q;
use super::linear_rde;
use super::product;
use super::sum;
use crate::deduction::polynomial_root_free;
use crate::graph::Cx;
use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::op::core;
use crate::rules::calculus::algebraic_field::Frac;
use crate::rules::calculus::algebraic_term::frac_node;
use crate::rules::calculus::integrate::BesselKind;
use crate::rules::calculus::integrate::Functions;
use crate::rules::elementary::builtin;
use crate::rules::poly::ratio;
use crate::rules::poly::repr::Gens;
use crate::rules::poly::repr::Limits;
use crate::rules::poly::repr::Poly;
use crate::rules::poly::univariate::QPoly;
use crate::rules::poly::univariate::eval;

const AIRY: [&str; 4] = ["airyai", "airyaiprime", "airybi", "airybiprime"];

/// Fast dispatch before expanding products. Keep the existing Bessel table
/// on its short path, and avoid sending Weber integrals through heuristics.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(in crate::rules::calculus) enum Family {
    Differential,
    Cylindrical,
}

pub(in crate::rules::calculus) fn family(
    graph: &Graph,
    term: NodeId,
    x: NodeId,
) -> Option<Family> {
    let symbol = graph.symbol_of(x)?;
    let cylindrical = [
        "besselj", "bessely", "besseli", "besselk", "hankel1", "hankel2",
    ]
    .map(|name| graph.ops().lookup(name));
    let airy = AIRY.map(|name| builtin(graph, name));
    let chains = chains::NAMES.map(|name| builtin(graph, name));
    let hyper = hypergeometric::NAMES.map(|name| builtin(graph, name));
    let mut stack = vec![term];
    let mut seen = HashSet::new();
    let mut found = None;
    while let Some(node) = stack.pop() {
        if !seen.insert(node) {
            continue;
        }
        let op = Some(graph.op(node));
        if cylindrical.contains(&op) && graph.depends_on(graph.find(node), symbol) {
            return Some(Family::Cylindrical);
        }
        if (airy.contains(&op) || chains.contains(&op) || hyper.contains(&op))
            && graph.depends_on(graph.find(node), symbol)
        {
            found = Some(Family::Differential);
        }
        stack.extend_from_slice(graph.children(node));
    }
    found
}

/// Guard the input before rational normalization and the primitive before
/// endpoint evaluation. An alias or a host overload cannot certify an ODE.
fn is_module_operator(
    graph: &Graph,
    node: NodeId,
) -> bool {
    let op = graph.op(node);
    [core::ADD, core::MUL, core::POW].contains(&op)
        || builtin(graph, &graph.ops().get(op).name) == Some(op)
}

/// A Sturm check on both sides of the quotient rules out roots and poles.
/// The original syntax is traversed too, so cancellations cannot erase
/// domain guards. With unknown bounds only nonzero constants pass here.
fn strict_sign(
    graph: &mut Graph,
    value: NodeId,
    x: NodeId,
    interval: Option<&(Q, Q)>,
) -> Option<bool> {
    if builtin(graph, "pi") == Some(graph.op(value)) {
        return Some(true);
    }
    let fraction = rational(graph, value, x)?;
    let Some((lower, upper)) = interval else {
        return match (fraction.num.as_slice(), fraction.den.as_slice()) {
            | ([c], [_]) => Some(c.is_positive()),
            | _ => None,
        };
    };
    if !polynomial_root_free(&fraction.num, lower, upper)
        || !polynomial_root_free(&fraction.den, lower, upper)
    {
        return None;
    }
    Some(eval(&fraction.num, lower).is_positive() == eval(&fraction.den, lower).is_positive())
}

/// A local differential identity does not license subtraction across a
/// branch cut or a pole. Check the original integrand and the rendered
/// primitive. J and I of integer order are entire; Y, K, fractional orders
/// and fractional powers require a positive real argument here.
pub(in crate::rules::calculus) fn regular_on_interval(
    graph: &mut Graph,
    f: Functions,
    expressions: &[NodeId],
    x: NodeId,
    bounds: [NodeId; 2],
) -> bool {
    let [lower, upper] = bounds.map(|bound| {
        let Some(n) = graph.number_of(bound) else {
            return constant(graph, bound, x);
        };
        n.to_rational().or_else(|| Q::from_float(n.to_f64()))
    });
    let interval = lower
        .zip(upper)
        .map(|(a, b)| if a <= b { (a, b) } else { (b, a) });
    let mut stack = expressions.to_vec();
    let mut seen = HashSet::new();
    let airy = AIRY.map(|name| builtin(graph, name));
    while let Some(node) = stack.pop() {
        if !seen.insert(node) || node == x || graph.as_number(node).is_some() {
            continue;
        }
        let op = graph.op(node);
        if !is_module_operator(graph, node) {
            return false;
        }
        let children = graph.children(node).to_vec();
        if op == core::POW
            && let &[base, exponent] = children.as_slice()
        {
            let Some(n) = constant(graph, exponent, x) else {
                return false;
            };
            if n.is_integer() {
                if n.is_negative() && strict_sign(graph, base, x, interval.as_ref()).is_none() {
                    return false;
                }
            } else if strict_sign(graph, base, x, interval.as_ref()) != Some(true) {
                return false;
            }
        } else if let Some(kind) = BesselKind::of(graph, node)
            && let &[order, z] = children.as_slice()
        {
            let Some(nu) = constant(graph, order, x) else {
                return false;
            };
            if !(nu.is_integer() && matches!(kind, BesselKind::J | BesselKind::I))
                && strict_sign(graph, z, x, interval.as_ref()) != Some(true)
            {
                return false;
            }
        } else if op == f.sqrt
            || op == f.ln
            || builtin(graph, "gamma_inc") == Some(op)
            || ["ei", "ci", "chi"]
                .iter()
                .any(|name| builtin(graph, name) == Some(op))
        {
            if children
                .last()
                .is_none_or(|&z| strict_sign(graph, z, x, interval.as_ref()) != Some(true))
            {
                return false;
            }
        } else if hypergeometric::recognizes(graph, node) {
            if !hypergeometric::regular(graph, node, x, interval.as_ref()) {
                return false;
            }
            if let Some((a, b, z)) = hypergeometric::lists(graph, node) {
                stack.extend_from_slice(a);
                stack.extend_from_slice(b);
                stack.push(z);
                continue;
            }
        } else if builtin(graph, "polylog") == Some(op)
            && let &[_, argument] = children.as_slice()
        {
            let one = graph.int(1);
            let minus_one = graph.int(-1);
            let minus_z = graph.node(core::MUL, &[minus_one, argument]);
            let cut = graph.node(core::ADD, &[one, minus_z]);
            if strict_sign(graph, cut, x, interval.as_ref()) != Some(true) {
                return false;
            }
        } else if !airy.contains(&Some(op))
            && !["pi", "erf", "erfc", "erfi", "si", "shi"]
                .iter()
                .any(|name| builtin(graph, name) == Some(op))
            && ![core::ADD, core::MUL, f.exp, f.sin, f.cos, f.sinh, f.cosh].contains(&op)
        {
            return false;
        }
        stack.extend(children);
    }
    true
}

type Word = BTreeMap<NodeId, u32>;
type Sparse = BTreeMap<Word, Frac>;
type Linear = Vec<(NodeId, Frac)>;

fn add(
    polynomial: &mut Sparse,
    word: Word,
    value: &Frac,
) -> Option<()> {
    if !value.is_zero() {
        let v = polynomial.entry(word).or_insert_with(Frac::zero);
        *v = v.add(value)?;
    }
    Some(())
}

fn rational_polynomial(
    p: &Poly,
    variable: u32,
) -> Option<QPoly> {
    if p.degree_in(variable) as usize > linear_rde::MAX_DEGREE {
        return None;
    }
    if p.is_zero() {
        return Some(Vec::new());
    }
    p.univariate_in(variable)?
        .iter()
        .map(Number::to_rational)
        .collect()
}

fn rational(
    graph: &mut Graph,
    input: NodeId,
    x: NodeId,
) -> Option<Frac> {
    let mut gens = Gens::default();
    let variable = gens.index(graph, x);
    let r = ratio(graph, &mut gens, input, Limits::default())?;
    if gens.len() != 1 {
        return None;
    }
    Frac::new(
        &rational_polynomial(&r.numer, variable)?,
        &rational_polynomial(&r.denom, variable)?,
    )
}

fn constant(
    graph: &mut Graph,
    input: NodeId,
    x: NodeId,
) -> Option<Q> {
    if graph.depends_on(graph.find(input), graph.symbol_of(x)?) {
        return None;
    }
    let value = rational(graph, input, x)?;
    match value.num.as_slice() {
        | [] => Some(Q::zero()),
        | [c] if value.den.len() == 1 => Some(c.clone()),
        | _ => None,
    }
}

/// Linear substitutions express contiguous orders in their companion bases.
/// The action maps each atom to its derivative;
/// a missing target denotes the constant monomial. Optional higher-order
/// atoms extend the trial basis only if the original orbit is insufficient.
#[derive(Default)]
struct Module {
    action: BTreeMap<NodeId, Vec<(Option<NodeId>, Frac)>>,
    higher: BTreeMap<NodeId, NodeId>,
    expansion: BTreeMap<NodeId, Linear>,
    rational_atoms: BTreeMap<NodeId, Frac>,
}

impl Module {
    fn pair(
        &mut self,
        u: NodeId,
        v: NodeId,
        matrix: [[Frac; 2]; 2],
    ) {
        for (node, [a, b]) in [u, v].into_iter().zip(matrix) {
            self.action.insert(node, vec![(Some(u), a), (Some(v), b)]);
        }
    }

    fn scalar(
        &mut self,
        node: NodeId,
        log_derivative: Frac,
    ) {
        self.action.insert(node, vec![(Some(node), log_derivative)]);
    }

    fn unary(
        &mut self,
        graph: &mut Graph,
        functions: Functions,
        node: NodeId,
        z: NodeId,
        x: NodeId,
    ) -> Option<()> {
        let op = graph.op(node);
        let argument = rational(graph, z, x)?;
        let dz = argument.derivative()?;
        if op == functions.exp {
            self.scalar(node, dz);
            return Some(());
        }
        if op == functions.sqrt {
            let half = Q::new(1.into(), 2.into());
            self.scalar(node, dz.div(&argument)?.scale_poly(&[half])?);
            return Some(());
        }
        if op == functions.ln
            || chains::NAMES
                .iter()
                .any(|name| builtin(graph, name) == Some(op))
        {
            return self.chain(graph, functions, node, z, &argument);
        }
        let (first, second, rate) = if op == functions.sin || op == functions.cos {
            (functions.sin, functions.cos, dz.neg())
        } else if op == functions.sinh || op == functions.cosh {
            (functions.sinh, functions.cosh, dz.clone())
        } else {
            let (first, second) = [("airyai", "airyaiprime"), ("airybi", "airybiprime")]
                .into_iter()
                .find(|&(u, v)| builtin(graph, u) == Some(op) || builtin(graph, v) == Some(op))?;
            (
                builtin(graph, first)?,
                builtin(graph, second)?,
                argument.mul(&dz)?,
            )
        };
        if builtin(graph, &graph.ops().get(first).name) != Some(first)
            || builtin(graph, &graph.ops().get(second).name) != Some(second)
        {
            return None;
        }
        let u = graph.node(first, &[z]);
        let v = graph.node(second, &[z]);
        self.pair(u, v, [[Frac::zero(), dz], [rate, Frac::zero()]]);
        Some(())
    }

    /// The two signs are shared with the Bessel integration table:
    /// Z'ν = ν/z Zν + d Zν+1 and Z'ν+1 = u Zν - (ν+1)/z Zν+1.
    /// Equating the two spellings of Z'ν+1 gives the shift recurrence.
    fn cylindrical(
        &mut self,
        graph: &mut Graph,
        x: NodeId,
        z: NodeId,
        kind: BesselKind,
        orders: &BTreeMap<Q, NodeId>,
    ) -> Option<()> {
        let op = builtin(graph, kind.name())?;
        let argument = rational(graph, z, x)?;
        let dz = argument.derivative()?;
        let rate = dz.div(&argument)?;
        let up = Q::from_integer(kind.up_sign().into());
        let down = Q::from_integer(kind.down_sign().into());
        let (base, _) = orders.first_key_value()?;
        let (last, _) = orders.last_key_value()?;
        let span = (last - base).to_integer().to_usize()?;
        if span > linear_rde::MAX_DEGREE {
            return None;
        }
        let next = base + Q::one();
        let lower = graph.num(Number::rat(base.clone()));
        let higher = graph.num(Number::rat(next.clone()));
        let u = graph.node(op, &[lower, z]);
        let v = graph.node(op, &[higher, z]);
        self.pair(
            u,
            v,
            [
                [
                    rate.scale_poly(std::slice::from_ref(base))?,
                    dz.scale_poly(std::slice::from_ref(&down))?,
                ],
                [
                    dz.scale_poly(std::slice::from_ref(&up))?,
                    rate.scale_poly(&[-next])?,
                ],
            ],
        );
        let one = Frac::constant(Q::one());
        let mut previous = [one.clone(), Frac::zero()];
        let mut current = [Frac::zero(), one];
        for i in 0..=span {
            crate::cancellation::checkpoint().ok()?;
            let order = base + Q::from_integer(i.into());
            if let Some(&node) = orders.get(&order) {
                let [a, b] = previous.clone();
                self.expansion.insert(node, vec![(u, a), (v, b)]);
            }
            if i == span {
                break;
            }
            if i.checked_add(1)? == span {
                previous = current.clone();
                continue;
            }
            // Z_(k+2) = u*d Z_k - 2*d*(k+1)/z Z_(k+1).
            let scale = Frac::constant(-(&down + &down) * (order + Q::one())).div(&argument)?;
            let shift = &up * &down;
            for (p, c) in previous.iter_mut().zip(&current) {
                *p = p
                    .scale_poly(std::slice::from_ref(&shift))?
                    .add(&scale.mul(c)?)?;
                if p.num.len().max(p.den.len()) > linear_rde::MAX_DEGREE + 1 {
                    return None;
                }
            }
            std::mem::swap(&mut previous, &mut current);
        }
        Some(())
    }

    fn build(
        graph: &mut Graph,
        functions: Functions,
        gens: &Gens,
        x: NodeId,
        numerator: &Poly,
    ) -> Option<Self> {
        let mut module = Self::default();
        let mut families = BTreeMap::<_, BTreeMap<Q, NodeId>>::new();
        let mut hyper = hypergeometric::Families::default();
        for index in numerator.support() {
            crate::cancellation::checkpoint().ok()?;
            let node = gens.node(index)?;
            if node == x {
                continue;
            }
            if hypergeometric::recognizes(graph, node) {
                hyper.collect(graph, node, x, &mut module)?;
                continue;
            }
            match *graph.children(node) {
                | [z] => module.unary(graph, functions, node, z, x)?,
                | [base, exponent] if graph.op(node) == core::POW => {
                    let value = rational(graph, base, x)?;
                    let power = constant(graph, exponent, x)?;
                    module.scalar(node, value.derivative()?.div(&value)?.scale_poly(&[power])?);
                },
                | [order, z] if builtin(graph, "polylog") == Some(graph.op(node)) => {
                    let order = constant(graph, order, x)?;
                    let depth = order
                        .is_integer()
                        .then(|| order.to_integer().to_usize())??;
                    let argument = rational(graph, z, x)?;
                    module.polylog(graph, node, z, &argument, depth)?;
                },
                | [order, z] if builtin(graph, "gamma_inc") == Some(graph.op(node)) => {
                    let argument = rational(graph, z, x)?;
                    let shape = constant(graph, order, x)?;
                    module.upper_gamma(graph, node, z, &argument, shape)?;
                },
                | [order, z] => {
                    let kind = BesselKind::of(graph, node)?;
                    let nu = constant(graph, order, x)?;
                    let residue = &nu - nu.floor();
                    families
                        .entry((kind, z, residue))
                        .or_default()
                        .insert(nu, node);
                },
                | _ => return None,
            }
        }
        hyper.install(graph, x, &mut module)?;
        for ((kind, z, _), orders) in families {
            module.cylindrical(graph, x, z, kind, &orders)?;
        }
        Some(module)
    }

    /// Expand contiguous orders, keeping the other factors sparse. No
    /// reciprocal of a non-rational atom is admitted.
    fn lower(
        &self,
        numerator: &Poly,
        denominator: &[Q],
        gens: &Gens,
        variable: u32,
    ) -> Option<Sparse> {
        let mut out = Sparse::new();
        for (monomial, coefficient) in numerator.terms() {
            crate::cancellation::checkpoint().ok()?;
            let mut terms =
                Sparse::from([(Word::new(), Frac::constant(coefficient.to_rational()?))]);
            for &(index, power) in monomial {
                let node = gens.node(index)?;
                if index == variable {
                    if power as usize > linear_rde::MAX_DEGREE {
                        return None;
                    }
                    let mut polynomial = vec![Q::zero(); power as usize];
                    polynomial.push(Q::one());
                    for value in terms.values_mut() {
                        *value = value.scale_poly(&polynomial)?;
                    }
                } else if let Some(factor) = self.rational_atoms.get(&node) {
                    let scaled = hypergeometric::rational_power(factor, power)?;
                    for value in terms.values_mut() {
                        *value = value.mul(&scaled)?;
                    }
                } else if let Some(expansion) = self.expansion.get(&node) {
                    if power as usize >= linear_rde::MAX_ORBIT_DIMENSION {
                        return None;
                    }
                    for _ in 0..power {
                        let mut next = Sparse::new();
                        for (word, c) in terms {
                            for (atom, factor) in expansion {
                                if !factor.is_zero() {
                                    let mut target = word.clone();
                                    let k = target.entry(*atom).or_default();
                                    *k = k.checked_add(1)?;
                                    add(&mut next, target, &c.mul(factor)?)?;
                                }
                            }
                        }
                        if next.len() > linear_rde::MAX_ORBIT_DIMENSION {
                            return None;
                        }
                        terms = next;
                    }
                } else {
                    let mut next = Sparse::new();
                    for (mut word, value) in terms {
                        let count = word.entry(node).or_default();
                        *count = count.checked_add(power)?;
                        add(&mut next, word, &value)?;
                    }
                    terms = next;
                }
            }
            for (word, value) in terms {
                add(&mut out, word, &value)?;
            }
        }
        out.retain(|_, value| !value.is_zero());
        let divisor = Frac::polynomial(denominator);
        if divisor.is_zero() {
            return None;
        }
        for value in out.values_mut() {
            *value = value.div(&divisor)?;
        }
        Some(out)
    }
}

fn render(
    graph: &mut Graph,
    x: NodeId,
    primitive: Sparse,
) -> NodeId {
    let mut terms = Vec::with_capacity(primitive.len());
    for (word, coefficient) in primitive {
        let mut factors = vec![frac_node(graph, x, &coefficient)];
        for (node, exponent) in word {
            factors.push(if exponent == 1 {
                node
            } else {
                let n = graph.int(i64::from(exponent));
                graph.node(core::POW, &[node, n])
            });
        }
        terms.push(product(graph, &factors));
    }
    sum(graph, &terms)
}

pub(in crate::rules::calculus) fn integrate(
    cx: &mut Cx<'_>,
    functions: Functions,
    input: NodeId,
    x: NodeId,
) -> Option<NodeId> {
    family(cx.graph, input, x)?;
    // ratio distributes sums over products recursively. Bound that walk
    // before allocating polynomials, including repeated uses of a shared
    // subtree, and reject binary floats before any cancellation can occur.
    let limits = Limits::default();
    let mut budget = limits.terms;
    let mut pending = vec![(input, 0usize)];
    while let Some((node, depth)) = pending.pop() {
        budget = budget.checked_sub(1)?;
        if depth > linear_rde::MAX_ORBIT_DIMENSION
            || (node != x
                && cx
                    .graph
                    .as_number(node)
                    .map_or_else(|| !is_module_operator(cx.graph, node), |n| !n.is_exact()))
        {
            return None;
        }
        if budget.is_multiple_of(256) {
            crate::cancellation::checkpoint().ok()?;
        }
        let next = depth.checked_add(1)?;
        let mut push = |children: &[NodeId]| {
            if children.len() > budget.saturating_sub(pending.len()) {
                return None;
            }
            pending.extend(children.iter().map(|&child| (child, next)));
            Some(())
        };
        if let Some((a, b, z)) = hypergeometric::lists(cx.graph, node) {
            push(a)?;
            push(b)?;
            push(&[z])?;
        } else {
            push(cx.graph.children(node))?;
        }
    }
    let mut gens = Gens::default();
    let variable = gens.index(cx.graph, x);
    let r = ratio(cx.graph, &mut gens, input, Limits::default())?;
    let denominator = rational_polynomial(&r.denom, variable)?;
    let module = Module::build(cx.graph, functions, &gens, x, &r.numer)?;
    let value = module.lower(&r.numer, &denominator, &gens, variable)?;
    let primitive = module.solve(&value)?;
    Some(render(cx.graph, x, primitive))
}
