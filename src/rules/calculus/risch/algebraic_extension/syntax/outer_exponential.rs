//! An exponential over a primitive above a finite algebraic field.
//!
//! The lower primitive is independent, so each finite irreducible
//! polynomial in it is normal. If D(phi) has a pole of order greater
//! than one there, or is polynomial of positive degree, exp(phi) is
//! again independent: an algebraic exponential would have
//! n D(phi)=Dv/v by taking its norm. A nontrivial divisor of v in the
//! primitive gives only simple finite poles, while absence of such
//! divisors forces Dv/v into the lower algebraic field.

use std::collections::BTreeMap;
use std::collections::HashMap;

use crate::graph::Cx;
use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::op::core;
use crate::rules::calculus::integrate::Functions;
use crate::rules::calculus::risch::Q;
use crate::rules::calculus::risch::collect;
use crate::rules::calculus::risch::elem::Coeff;
use crate::rules::calculus::risch::exponential_phase;
use crate::rules::calculus::risch::sum;
use crate::rules::calculus::risch::tower::Kind;
use crate::rules::calculus::risch::{
    self,
};

use super::super::primitive_fraction::Algebraic;
use super::super::primitive_fraction::Field;
use super::super::primitive_fraction::Fraction;
use super::Domain;
use super::over_rational_base;
use super::primitive::FractionReader;
use super::primitive::primitive_rate;
use super::product;

const MAX_MODES: usize = 32;
const MAX_POWER: u64 = 32;

pub(super) fn analyze(
    cx: &mut Cx<'_>,
    functions: Functions,
    input: NodeId,
    x: NodeId,
) -> Option<Result<NodeId, usize>> {
    let symbol = cx.graph.symbol_of(x)?;
    let mut generators = Vec::new();
    collect(cx.graph, input, symbol, functions, &mut generators);
    let [lower, upper] = generators.as_slice() else {
        return None;
    };
    if !matches!(lower.kind, Kind::Log | Kind::Primitive) || upper.kind != Kind::Exp {
        return None;
    }
    let phase = exponential_phase(cx.graph, functions, upper.node, symbol)?;
    over_rational_base(cx, functions, input, x, |cx, domain| {
        analyze_over_domain(cx, functions, input, x, domain, phase, lower, upper)
    })
}

fn analyze_over_domain(
    cx: &mut Cx<'_>,
    functions: Functions,
    input: NodeId,
    x: NodeId,
    domain: &Domain,
    phase: NodeId,
    lower: &risch::Generator,
    upper: &risch::Generator,
) -> Option<Result<NodeId, usize>> {
    if !domain.generator.algebraic_independence_can_be_certified() {
        return None;
    }
    let extension = domain.extension()?;
    let field = Field::new(&extension)?;
    let mut decoder = domain.decoder(cx.graph, &extension, x);
    let rate = field.constant(primitive_rate(&mut decoder, lower)?);
    let mut reader = Laurent {
        fraction: FractionReader::new(&field, decoder, lower.node),
        exponential: upper.node,
        memo: HashMap::new(),
        fuel: 4096,
    };
    let phase = reader.fraction.read(phase, 0)?;
    let multiplier = phase.differential(&rate)?;
    let polynomial =
        multiplier.denominator.as_slice() == [Algebraic::one()] && multiplier.numerator.len() > 1;
    if !polynomial && phase.denominator.len() <= 1 {
        return None;
    }
    let mut modes = reader.read(input, 0)?;
    let inverses = reader.fraction.inverse_bases();
    let constant = modes.remove(&0);
    let mut parts = Vec::new();
    for (mode, coefficient) in modes {
        let scale = Fraction::constant(Algebraic::from_q(&Q::from_integer(mode.into())));
        let scaled = multiplier.mul(&scale)?;
        let solved = if polynomial {
            coefficient.solve_exponential_mode(&scaled, &rate)
        } else {
            coefficient.solve_rational_phase_mode(&phase, &scaled, &rate, &extension)
        };
        let Some(primitive) = solved? else {
            return Some(Err(domain.generator.order()));
        };
        parts.push((mode, primitive));
    }
    let render_polynomial = |graph: &mut Graph, coefficients: Vec<Algebraic<'_>>| {
        let coefficients = coefficients
            .into_iter()
            .map(|coefficient| {
                domain.render(graph, &extension, coefficient.element()?, &inverses, x)
            })
            .collect::<Option<Vec<_>>>()?;
        Some(crate::rules::calculus::poly_eval::node(
            graph,
            lower.node,
            &coefficients,
        ))
    };
    let render = |graph: &mut Graph, value: Fraction<'_>| {
        let numerator = render_polynomial(graph, value.numerator)?;
        if value.denominator.as_slice() == [Algebraic::one()] {
            return Some(numerator);
        }
        let denominator = render_polynomial(graph, value.denominator)?;
        let power = graph.int(-1);
        let inverse = graph.node(core::POW, &[denominator, power]);
        Some(product(graph, &[numerator, inverse]))
    };
    let mut primitives = Vec::new();
    for (mode, primitive) in parts {
        let value = render(cx.graph, primitive)?;
        let exponential = if mode == 1 {
            upper.node
        } else {
            let exponent = cx.graph.int(mode);
            cx.graph.node(core::POW, &[upper.node, exponent])
        };
        primitives.push(product(cx.graph, &[value, exponential]));
    }
    if let Some(constant) = constant {
        let value = render(cx.graph, constant)?;
        let primitive = risch::integrate_mixed_hyperexponential(cx, functions, value, x)
            .or_else(|| crate::rules::calculus::trager::integrate(cx, value, x))
            .or_else(|| risch::integrate(cx, functions, value, x))?;
        primitives.push(primitive);
    }
    Some(Ok(sum(cx.graph, &primitives)))
}

type Modes<'f> = BTreeMap<i64, Fraction<'f>>;

struct Laurent<'f, 'a, 'g> {
    fraction: FractionReader<'f, 'a, 'g>,
    exponential: NodeId,
    memo: HashMap<NodeId, Modes<'f>>,
    fuel: usize,
}

impl<'f> Laurent<'f, '_, '_> {
    fn read(
        &mut self,
        node: NodeId,
        depth: usize,
    ) -> Option<Modes<'f>> {
        if let Some(value) = self.memo.get(&node) {
            return Some(value.clone());
        }
        if depth > 96 || self.memo.len() >= 1024 {
            return None;
        }
        crate::cancellation::checkpoint().ok()?;
        let next = depth.checked_add(1)?;
        let value = if node == self.exponential {
            Modes::from([(1, Fraction::constant(Algebraic::one()))])
        } else if let Some(value) = self.fraction.read(node, next) {
            if value.numerator.is_empty() {
                Modes::new()
            } else {
                Modes::from([(0, value)])
            }
        } else {
            let graph = self.fraction.graph();
            match (graph.op(node), graph.children(node)) {
                | (core::ADD, children) => {
                    let mut sum = Modes::new();
                    for &child in children {
                        for (mode, coefficient) in self.read(child, next)? {
                            Self::insert(&mut sum, mode, coefficient)?;
                        }
                    }
                    sum
                },
                | (core::MUL, children) => {
                    let mut product = Self::one();
                    for &child in children {
                        let factor = self.read(child, next)?;
                        product = self.multiply(&product, &factor)?;
                    }
                    product
                },
                | (core::POW, &[base, power]) => {
                    let power = graph.number_of(power)?.to_i64()?;
                    let base = self.read(base, next)?;
                    self.power(base, power)?
                },
                | _ => return None,
            }
        };
        self.memo.insert(node, value.clone());
        Some(value)
    }

    fn one() -> Modes<'f> {
        Modes::from([(0, Fraction::constant(Algebraic::one()))])
    }

    fn insert(
        out: &mut Modes<'f>,
        mode: i64,
        coefficient: Fraction<'f>,
    ) -> Option<()> {
        if mode.unsigned_abs() > MAX_POWER {
            return None;
        }
        let combined = if let Some(previous) = out.remove(&mode) {
            previous.add(&coefficient)?
        } else {
            coefficient
        };
        if !combined.numerator.is_empty() {
            out.insert(mode, combined);
        }
        (out.len() <= MAX_MODES).then_some(())
    }

    fn multiply(
        &mut self,
        left: &Modes<'f>,
        right: &Modes<'f>,
    ) -> Option<Modes<'f>> {
        self.fuel = self
            .fuel
            .checked_sub(left.len().checked_mul(right.len())?)?;
        let mut out = Modes::new();
        for (&m, a) in left {
            for (&n, b) in right {
                let mode = m.checked_add(n)?;
                Self::insert(&mut out, mode, a.mul(b)?)?;
            }
        }
        Some(out)
    }

    fn power(
        &mut self,
        mut base: Modes<'f>,
        power: i64,
    ) -> Option<Modes<'f>> {
        let mut remaining = power.unsigned_abs();
        if remaining > MAX_POWER {
            return None;
        }
        if power < 0 {
            if base.len() != 1 {
                return None;
            }
            let (mode, coefficient) = base.pop_first()?;
            let mut out = Modes::new();
            Self::insert(
                &mut out,
                mode.checked_mul(power)?,
                coefficient.power(power)?,
            )?;
            return Some(out);
        }
        let mut out = Self::one();
        while remaining > 0 {
            if remaining & 1 != 0 {
                out = self.multiply(&out, &base)?;
            }
            remaining >>= 1;
            if remaining > 0 {
                base = self.multiply(&base, &base)?;
            }
        }
        Some(out)
    }
}
