//! Contiguous hypergeometric jets over Q(x).
//!
//! Write `H_j = pFq(a+j; b+j; z), r = q+1, ρ_j = ∏(a+j)/∏(b+j)`.
//! The power-series coefficient recurrence gives
//!
//! ```text
//! [θ ∏(θ+b-1) - z ∏(θ+a)] H_0 = 0,    θ = z d/dz.
//! ```
//!
//! In the falling-factorial basis θ^{underline k} = z^k d^k/dz^k.
//! Thus `H_0, …, H_{r-1}` carry the entire connection. Every other
//! simultaneous parameter shift is transported into the same basis
//! before taking tensor powers. The jet is built without inverting z',
//! so stationary points of a pullback introduce no extra poles in the
//! companion matrix. No irreducibility of the equation is assumed.

#![allow(
    clippy::single_call_fn,
    clippy::arithmetic_side_effects,
    reason = "exact rational connection stages with nonzero denominators certified at admission"
)]

use std::collections::BTreeMap;

use num_traits::One;
use num_traits::Signed;
use num_traits::ToPrimitive;
use num_traits::Zero;

use super::Frac;
use super::Graph;
use super::Linear;
use super::Module;
use super::NodeId;
use super::Number;
use super::Q;
use super::builtin;
use super::constant;
use super::core;
use super::linear_rde;
use super::rational;
use super::strict_sign;
use crate::graph::OpId;

pub(super) const NAMES: [&str; 3] = ["hyper1f1", "hyper2f1", "hyperpfq"];

pub(super) fn recognizes(
    graph: &Graph,
    node: NodeId,
) -> bool {
    NAMES
        .iter()
        .any(|name| builtin(graph, name) == Some(graph.op(node)))
}

/// Only the two parameter lists of the built-in call are metadata.
/// A general list must never pass the scalar module's operator guard.
pub(super) fn lists(
    graph: &Graph,
    node: NodeId,
) -> Option<(&[NodeId], &[NodeId], NodeId)> {
    let &[u, v, z] = graph.children(node) else {
        return None;
    };
    (graph.op(u) == core::LIST
        && graph.op(v) == core::LIST
        && builtin(graph, "hyperpfq") == Some(graph.op(node)))
    .then(|| (graph.children(u), graph.children(v), z))
}

#[derive(PartialEq, Eq, PartialOrd, Ord)]
struct Parameters {
    op: OpId,
    z: NodeId,
    upper: Vec<Q>,
    lower: Vec<Q>,
}

impl Parameters {
    fn read(
        graph: &mut Graph,
        node: NodeId,
        x: NodeId,
    ) -> Option<Self> {
        let op = graph.op(node);
        let mut args = graph.children(node).to_vec();
        let z = args.pop()?;
        let (a, b) = if builtin(graph, "hyper1f1") == Some(op) && args.len() == 2 {
            args.split_at_checked(1)?
        } else if builtin(graph, "hyper2f1") == Some(op) && args.len() == 3 {
            args.split_at_checked(2)?
        } else if builtin(graph, "hyperpfq") == Some(op) {
            if let Some((a, b, _)) = lists(graph, node) {
                (a, b)
            } else {
                let (&p, tail) = args.split_first()?;
                let count = constant(graph, p, x)?;
                if !count.is_integer() {
                    return None;
                }
                tail.split_at_checked(count.to_integer().to_usize()?)?
            }
        } else {
            return None;
        };
        let (a, b) = (a.to_vec(), b.to_vec());
        let mut parameters = |nodes: Vec<NodeId>| {
            let mut values = nodes
                .into_iter()
                .map(|n| constant(graph, n, x))
                .collect::<Option<Vec<_>>>()?;
            values.sort();
            Some(values)
        };
        let upper = parameters(a)?;
        let lower = parameters(b)?;
        // Nonpositive denominator integers require a separate convention
        // even in the presence of a formally cancellable numerator.
        if lower.iter().any(|v| v.is_integer() && !v.is_positive()) {
            return None;
        }
        let params = Self { op, z, upper, lower };
        (params.upper.len() <= params.rank()? || params.termination().is_some()).then_some(params)
    }

    const fn rank(&self) -> Option<usize> {
        self.lower.len().checked_add(1)
    }

    fn termination(&self) -> Option<&Q> {
        self.upper
            .iter()
            .rev()
            .find(|v| v.is_integer() && !v.is_positive())
    }

    fn translate(
        &mut self,
        offset: &Q,
    ) {
        for value in self.upper.iter_mut().chain(&mut self.lower) {
            *value += offset;
        }
    }

    fn rate(
        &self,
        k: usize,
    ) -> Q {
        let shift = Q::from_integer(k.into());
        let product = |params: &[Q]| params.iter().fold(Q::one(), |acc, v| acc * (v + &shift));
        product(&self.upper) / product(&self.lower)
    }

    fn atom(
        &self,
        graph: &mut Graph,
        k: usize,
    ) -> Option<NodeId> {
        let mut args = Vec::new();
        if builtin(graph, "hyperpfq") == Some(self.op) {
            args.push(graph.int(i64::try_from(self.upper.len()).ok()?));
        }
        let shift = Q::from_integer(k.into());
        for v in self.upper.iter().chain(&self.lower) {
            args.push(graph.num(Number::rat(v + &shift)));
        }
        args.push(self.z);
        graph.try_node(self.op, &args)
    }

    /// One extra atom G = z · (p+1)F(q+1)(a,1; b,2; z). Its k-th
    /// series coefficient before multiplication by z gains exactly
    /// `(1)_k / (2)_k = 1/(k+1)`, hence `D_x G = z' H_0`. Retaining the
    /// product as a single atom keeps the connection regular at z = 0.
    /// This row is unreachable unless the original orbit fails to close.
    fn primitive_atom(
        &self,
        graph: &mut Graph,
    ) -> Option<NodeId> {
        let op = builtin(graph, "hyperpfq")?;
        let count = i64::try_from(self.upper.len().checked_add(1)?).ok()?;
        let mut args = vec![graph.int(count)];
        for (parameters, extra) in [(&self.upper, 1), (&self.lower, 2)] {
            args.extend(parameters.iter().map(|v| graph.num(Number::rat(v.clone()))));
            args.push(graph.int(extra));
        }
        args.push(self.z);
        let lifted = graph.try_node(op, &args)?;
        Some(graph.node(core::MUL, &[self.z, lifted]))
    }

    /// The last row of the connection before multiplying by z'. In
    /// particular the coefficient of `H_0` has no spurious 1/z for rank 1.
    fn last_row(
        &self,
        z: &Frac,
        rates: &[Q],
    ) -> Option<Vec<Frac>> {
        let rank = self.rank()?;
        let left =
            falling(std::iter::once(Q::zero()).chain(self.lower.iter().map(|b| b - Q::one())));
        let right = falling(self.upper.iter().cloned());
        let one = Frac::constant(Q::one());
        let mut divisor = if self.upper.len() == rank {
            one.sub(z)?
        } else {
            one
        };
        let mut row = Vec::with_capacity(rank);
        for j in (0..rank).rev() {
            if let Some(rate) = rates.get(j) {
                divisor = divisor.scale_poly(std::slice::from_ref(rate))?;
            }
            // (z R_j - L_j) / [z^(r-j) (1-δz) ρ_j…ρ_{r-2}].
            let right_j = Frac::constant(right.get(j).cloned().unwrap_or_default());
            let left_j = Frac::constant(left.get(j)?.clone());
            let value = right_j.sub(&left_j.div(z)?)?.div(&divisor)?;
            bounded(&value)?;
            row.push(value);
            if j != 0 {
                divisor = divisor.mul(z)?;
            }
        }
        row.reverse();
        Some(row)
    }

    fn polynomial(
        &self,
        z: &Frac,
        degree: usize,
    ) -> Option<Frac> {
        if degree > linear_rde::MAX_DEGREE {
            return None;
        }
        let one = Frac::constant(Q::one());
        let mut sum = one.clone();
        for j in (0..degree).rev() {
            crate::cancellation::checkpoint().ok()?;
            let ratio = self.rate(j) / Q::from_integer(j.checked_add(1)?.into());
            sum = one.add(&sum.mul(z)?.scale_poly(&[ratio])?)?;
            bounded(&sum)?;
        }
        Some(sum)
    }
}

/// Multiply by θ+c in the falling basis. Only two neighbors contribute
/// since θ θ^{underline j} = θ^{underline j+1} + j θ^{underline j}.
fn falling(factors: impl Iterator<Item = Q>) -> Vec<Q> {
    let mut coefficients = vec![Q::one()];
    for factor in factors {
        let mut previous = Q::zero();
        for (j, value) in coefficients.iter_mut().enumerate() {
            let old = value.clone();
            *value = previous + &old * (&factor + Q::from_integer(j.into()));
            previous = old;
        }
        coefficients.push(previous);
    }
    coefficients
}

fn bounded(value: &Frac) -> Option<()> {
    (value.num.len().max(value.den.len()).saturating_sub(1) <= linear_rde::MAX_DEGREE).then_some(())
}

pub(super) fn rational_power(
    base: &Frac,
    mut n: u32,
) -> Option<Frac> {
    if usize::try_from(n).ok()? > linear_rde::MAX_DEGREE {
        return None;
    }
    let mut value = Frac::constant(Q::one());
    let mut factor = base.clone();
    while n > 0 {
        if n & 1 != 0 {
            value = value.mul(&factor)?;
            bounded(&value)?;
        }
        n >>= 1;
        if n != 0 {
            factor = factor.mul(&factor)?;
            bounded(&factor)?;
        }
    }
    Some(value)
}

/// Chain rule for variadic pFq calls. The fixed-arity functions have
/// separate partial-derivative patterns. Variable parameters are rejected
/// by the same admission checks used to construct the connection.
pub(in crate::rules::calculus) fn pfq_derivative(
    graph: &mut Graph,
    node: NodeId,
    x: NodeId,
    dz: NodeId,
) -> Option<NodeId> {
    let params = Parameters::read(graph, node, x)?;
    let rate = params.rate(0);
    if rate.is_zero() {
        return Some(graph.int(0));
    }
    let factor = graph.num(Number::rat(rate));
    let shifted = params.atom(graph, 1)?;
    Some(graph.node(core::MUL, &[factor, shifted, dz]))
}

pub(super) fn regular(
    graph: &mut Graph,
    node: NodeId,
    x: NodeId,
    interval: Option<&(Q, Q)>,
) -> bool {
    let Some(params) = Parameters::read(graph, node, x) else {
        return false;
    };
    if params.upper.len() <= params.lower.len()
        || (params.termination().is_some() && builtin(graph, "hyper2f1") != Some(params.op))
    {
        return true;
    }
    // Gauss's real evaluator also restricts terminating inputs to z < 1.
    let one = graph.int(1);
    let minus = graph.int(-1);
    let neg = graph.node(core::MUL, &[minus, params.z]);
    let cut = graph.node(core::ADD, &[one, neg]);
    strict_sign(graph, cut, x, interval) == Some(true)
}

type Shifts = BTreeMap<Q, Vec<NodeId>>;

#[derive(Default)]
pub(super) struct Families(BTreeMap<Parameters, Shifts>);

impl Families {
    pub(super) fn collect(
        &mut self,
        graph: &mut Graph,
        node: NodeId,
        x: NodeId,
        module: &mut Module,
    ) -> Option<()> {
        let mut params = Parameters::read(graph, node, x)?;
        if let Some(last) = params.termination() {
            let degree = (-last).to_integer().to_usize()?;
            let argument = rational(graph, params.z, x)?;
            module
                .rational_atoms
                .insert(node, params.polynomial(&argument, degree)?);
            return Some(());
        }
        let offset = params
            .upper
            .first()
            .or_else(|| params.lower.first())
            .map_or_else(Q::zero, Q::floor);
        params.translate(&(-&offset));
        self.0
            .entry(params)
            .or_default()
            .entry(offset)
            .or_default()
            .push(node);
        Some(())
    }

    pub(super) fn install(
        self,
        graph: &mut Graph,
        x: NodeId,
        module: &mut Module,
    ) -> Option<()> {
        for (mut params, shifts) in self.0 {
            crate::cancellation::checkpoint().ok()?;
            let (origin, _) = shifts.first_key_value()?;
            params.translate(origin);
            let z = rational(graph, params.z, x)?;
            let dz = z.derivative()?;
            let rank = params.rank()?;
            if rank > linear_rde::MAX_DIMENSION || dz.is_zero() {
                return None;
            }
            let last = rank.checked_sub(1)?;
            let rates: Vec<_> = (0..last).map(|k| params.rate(k)).collect();
            let closure = params.last_row(&z, &rates)?;
            let atoms = (0..rank)
                .map(|j| params.atom(graph, j))
                .collect::<Option<Vec<_>>>()?;
            for (pair, rate) in atoms.windows(2).zip(&rates) {
                let &[u, v] = pair else { return None };
                module.action.insert(
                    u,
                    vec![(Some(v), dz.scale_poly(std::slice::from_ref(rate))?)],
                );
            }
            let row = atoms
                .iter()
                .zip(&closure)
                .map(|(&atom, factor)| Some((Some(atom), factor.mul(&dz)?)))
                .collect::<Option<Vec<_>>>()?;
            module.action.insert(*atoms.last()?, row);
            if let Some(primitive) = params.primitive_atom(graph)
                && let std::collections::btree_map::Entry::Vacant(slot) =
                    module.action.entry(primitive)
            {
                let base = *atoms.first()?;
                slot.insert(vec![(Some(base), dz.clone())]);
                module.higher.insert(base, primitive);
            }

            let mut order = last;
            let mut jet = vec![Frac::zero(); rank];
            *jet.last_mut()? = Frac::constant(Q::one());
            for (offset, nodes) in &shifts {
                let shift = (offset - origin).to_integer().to_usize()?;
                if shift > linear_rde::MAX_DEGREE {
                    return None;
                }
                let expansion: Linear = if let Some(&atom) = atoms.get(shift) {
                    vec![(atom, Frac::constant(Q::one()))]
                } else {
                    while order < shift {
                        crate::cancellation::checkpoint().ok()?;
                        jet = advance(&jet, &closure, &rates, &dz, &params.rate(order))?;
                        order = order.checked_add(1)?;
                    }
                    atoms
                        .iter()
                        .copied()
                        .zip(jet.iter().cloned())
                        .filter(|(_, c)| !c.is_zero())
                        .collect()
                };
                for &node in nodes {
                    if atoms.get(shift) != Some(&node) {
                        module.expansion.insert(node, expansion.clone());
                    }
                }
            }
        }
        Some(())
    }
}

/// `H_{k+1} = (D_x H_k)/(z' ρ_k)`. Rational normalization cancels z'
/// in each transported coefficient before rendering.
fn advance(
    jet: &[Frac],
    closure: &[Frac],
    rates: &[Q],
    dz: &Frac,
    rate: &Q,
) -> Option<Vec<Frac>> {
    let tail = jet.last()?;
    let inverse = rate.recip();
    let mut out = Vec::with_capacity(jet.len());
    for (j, (value, factor)) in jet.iter().zip(closure).enumerate() {
        let mut next = value.derivative()?.div(dz)?.add(&tail.mul(factor)?)?;
        if let Some(i) = j.checked_sub(1) {
            next = next.add(
                &jet.get(i)?
                    .scale_poly(std::slice::from_ref(rates.get(i)?))?,
            )?;
        }
        let reduced = next.scale_poly(std::slice::from_ref(&inverse))?;
        bounded(&reduced)?;
        out.push(reduced);
    }
    Some(out)
}
