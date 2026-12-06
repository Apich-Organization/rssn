//! Integration in a primitive over a finite algebraic field.
//! A negative in-field primitive test certifies the trace obstruction
//! to algebraic dependence. Liouville's positive-degree coefficients
//! must therefore be exact. Limited integration preserves the constant
//! left open by the derivative of each previous coefficient.

use super::super::primitive_fraction::Algebraic;
use super::super::primitive_fraction::Field;
use super::super::primitive_fraction::Fraction;
use super::super::primitive_fraction::Reduction;
use super::Domain;
use super::Element;
use super::Lower;
use super::Q;
use super::hyperexponential::LaurentReader;
use super::over_rational_base;
use super::product;
use crate::graph::Cx;
use crate::graph::NodeId;
use crate::graph::op::core;
use crate::rules::calculus::integrate::Functions;
use crate::rules::calculus::risch::collect;
use crate::rules::calculus::risch::elem::Coeff;
use crate::rules::calculus::risch::elem::Elem;
use crate::rules::calculus::risch::sum;
use crate::rules::calculus::risch::tower::Kind;
use std::collections::BTreeMap;
use std::collections::HashMap;

#[derive(Clone, Copy, PartialEq, Eq)]
pub(in crate::rules::calculus) enum Obstruction {
    Polynomial(usize),
    NormalResidue(usize),
}

pub(in crate::rules::calculus) fn analyze(
    cx: &mut Cx<'_>,
    functions: Functions,
    input: NodeId,
    x: NodeId,
) -> Option<Result<NodeId, Obstruction>> {
    let symbol = cx.graph.symbol_of(x)?;
    let mut generators = Vec::new();
    collect(cx.graph, input, symbol, functions, &mut generators);
    let [generator] = generators.as_slice() else {
        return None;
    };
    if !matches!(generator.kind, Kind::Log | Kind::Primitive) {
        return None;
    }
    over_rational_base(cx, functions, input, x, |cx, domain| {
        analyze_over_domain(cx, functions, input, x, domain, generator)
    })
}

fn analyze_over_domain(
    cx: &mut Cx<'_>,
    functions: Functions,
    input: NodeId,
    x: NodeId,
    domain: &Domain,
    generator: &crate::rules::calculus::risch::Generator,
) -> Option<Result<NodeId, Obstruction>> {
    if !domain.generator.algebraic_independence_can_be_certified() {
        return None;
    }
    let order = domain.generator.order();
    let extension = domain.extension()?;
    let mut reader = domain.decoder(cx.graph, &extension, x);
    let rate = primitive_rate(&mut reader, generator)?;
    let mut laurent = LaurentReader::new(reader, std::slice::from_ref(generator));
    let polynomial = laurent
        .read(input)
        .filter(|terms| terms.keys().all(|mode| mode[0] >= 0));
    let (coefficients, inverses, mut pieces) = if let Some(terms) = polynomial {
        (
            terms
                .into_iter()
                .map(|(mode, coefficient)| Some((*mode.first()?, coefficient)))
                .collect::<Option<BTreeMap<_, _>>>()?,
            laurent.inverse_bases(),
            Vec::new(),
        )
    } else {
        let field = Field::new(&extension)?;
        let mut reader = FractionReader::new(
            &field,
            domain.decoder(cx.graph, &extension, x),
            generator.node,
        );
        let fraction = reader.read(input, 0)?;
        let inverses = reader.inverse_bases();
        let Reduction::Elementary {
            rational,
            logarithms,
            algebraic_logs,
            polynomial,
        } = fraction.reduce(&field.constant(rate.clone()))?
        else {
            return Some(Err(Obstruction::NormalResidue(order)));
        };
        let mut pieces = Vec::new();
        let render = |graph: &mut crate::graph::Graph, polynomial: Vec<Algebraic<'_>>| {
            let coefficients = polynomial
                .into_iter()
                .map(|coefficient| {
                    domain.render(graph, &extension, coefficient.element()?, &inverses, x)
                })
                .collect::<Option<Vec<_>>>()?;
            Some(crate::rules::calculus::poly_eval::node(
                graph,
                generator.node,
                &coefficients,
            ))
        };
        if !rational.numerator.is_empty() {
            let numerator = render(cx.graph, rational.numerator)?;
            let denominator = render(cx.graph, rational.denominator)?;
            let minus_one = cx.graph.int(-1);
            let denominator = cx.graph.node(core::POW, &[denominator, minus_one]);
            pieces.push(product(cx.graph, &[numerator, denominator]));
        }
        // Keep the argument positive on a real nonsingular branch of
        // a real primitive. The square represents 2*log|argument|.
        for (residue, argument) in logarithms {
            let argument = render(cx.graph, argument)?;
            let two = cx.graph.int(2);
            let square = cx.graph.node(core::POW, &[argument, two]);
            let logarithm = cx.graph.node(functions.ln, &[square]);
            let half = Elem::from_q(&Q::new(1.into(), 2.into()));
            let weighted = extension.mul(&residue.element()?, &extension.scalar(half))?;
            let residue = domain.render(cx.graph, &extension, weighted, &inverses, x)?;
            pieces.push(product(cx.graph, &[residue, logarithm]));
        }
        for logarithm in algebraic_logs {
            pieces.extend(logarithm.render(
                cx.graph,
                generator.node,
                functions.ln,
                |graph, coefficient| {
                    domain.render(
                        graph,
                        &extension,
                        coefficient.clone().element()?,
                        &inverses,
                        x,
                    )
                },
            )?);
        }
        let polynomial = polynomial
            .into_iter()
            .enumerate()
            .map(|(degree, coefficient)| {
                Some((i64::try_from(degree).ok()?, coefficient.element()?))
            })
            .collect::<Option<BTreeMap<_, _>>>()?;
        (polynomial, inverses, pieces)
    };
    let maximum = coefficients
        .last_key_value()
        .map_or(0, |(&degree, _)| degree);
    let zero = Element::default();
    let at = |power| coefficients.get(&power).unwrap_or(&zero);
    let mut previous = Element::default();
    let mut terms = Vec::new();
    for power in (1..=maximum).rev() {
        crate::cancellation::checkpoint().ok()?;
        let exponent = power.checked_add(1)?;
        let scale = extension.scalar(Elem::from_q(&Q::from_integer((-exponent).into())));
        let multiplier = extension.mul(&scale, &rate)?;
        let target = extension.add(at(power), &extension.mul(&multiplier, &previous)?);
        let Some((primitive, constant)) =
            extension.limited_connection(&target, &multiplier).ok()?
        else {
            return Some(Err(Obstruction::Polynomial(order)));
        };
        let adjusted = extension.add(&previous, &constant);
        if !adjusted.is_zero() {
            terms.push((exponent, adjusted));
        }
        previous = primitive;
    }
    let residual = extension.sub(at(0), &extension.mul(&rate, &previous)?);
    if !previous.is_zero() {
        terms.push((1, previous));
    }
    // Replay the full polynomial identity before emitting any terms.
    let mut checked = vec![Element::default(); usize::try_from(maximum.checked_add(2)?).ok()?];
    checked[0] = residual.clone();
    for (power, coefficient) in &terms {
        let index = usize::try_from(*power).ok()?;
        let scale = extension.scalar(Elem::from_q(&Q::from_integer((*power).into())));
        let lowered = extension.mul(&scale, &extension.mul(coefficient, &rate)?)?;
        checked[index - 1] = extension.add(&checked[index - 1], &lowered);
        checked[index] = extension.add(&checked[index], &extension.derivative(coefficient)?);
    }
    for (degree, coefficient) in checked.iter().enumerate() {
        let degree = i64::try_from(degree).ok()?;
        if !extension.sub(coefficient, at(degree)).is_zero() {
            return None;
        }
    }
    for (power, coefficient) in terms {
        let coefficient = domain.render(cx.graph, &extension, coefficient, &inverses, x)?;
        let monomial = if power == 1 {
            generator.node
        } else {
            let power = cx.graph.int(power);
            cx.graph.node(core::POW, &[generator.node, power])
        };
        pieces.push(product(cx.graph, &[coefficient, monomial]));
    }
    if !residual.is_zero() {
        let residual = domain.render(cx.graph, &extension, residual, &inverses, x)?;
        let primitive = crate::rules::calculus::risch::integrate_mixed_hyperexponential(
            cx, functions, residual, x,
        )
        .or_else(|| crate::rules::calculus::trager::integrate(cx, residual, x))
        .or_else(|| crate::rules::calculus::risch::integrate(cx, functions, residual, x))?;
        pieces.push(primitive);
    }
    Some(Ok(sum(cx.graph, &pieces)))
}

pub(super) fn primitive_rate(
    reader: &mut Lower<'_, '_>,
    generator: &crate::rules::calculus::risch::Generator,
) -> Option<Element> {
    let extension = reader.extension;
    let &[argument] = reader.graph.children(generator.node) else {
        return None;
    };
    let argument = reader.read(argument, 0)?;
    let denominator = if generator.kind == Kind::Log {
        argument.clone()
    } else {
        let square = extension.mul(&argument, &argument)?;
        extension.add(&square, &extension.scalar(Elem::one()))
    };
    let rate = extension.mul(
        &extension.derivative(&argument)?,
        &extension.inverse(&denominator)?,
    )?;
    if rate.is_zero() {
        return None;
    }
    // A nonconstant algebraic logarithm argument has a nonzero divisor
    // on the compact curve. Its logarithmic differential cannot be
    // exact in the field. Arctangent uses the same argument with the
    // Cayley transform (1+i*u)/(1-i*u).
    Some(rate)
}

pub(super) struct FractionReader<'f, 'a, 'g> {
    field: &'f Field,
    lower: Lower<'a, 'g>,
    generator: NodeId,
    memo: HashMap<NodeId, Fraction<'f>>,
}

impl<'f, 'a, 'g> FractionReader<'f, 'a, 'g> {
    pub(super) fn new(
        field: &'f Field,
        lower: Lower<'a, 'g>,
        generator: NodeId,
    ) -> Self {
        Self {
            field,
            lower,
            generator,
            memo: HashMap::new(),
        }
    }

    pub(super) fn graph(&self) -> &'g crate::graph::Graph {
        self.lower.graph
    }

    pub(super) fn inverse_bases(self) -> Vec<(NodeId, Element)> {
        self.lower.inverse_bases
    }

    pub(super) fn read(
        &mut self,
        node: NodeId,
        depth: usize,
    ) -> Option<Fraction<'f>> {
        if let Some(value) = self.memo.get(&node) {
            return Some(value.clone());
        }
        if depth > 96 || self.memo.len() >= 1024 {
            return None;
        }
        crate::cancellation::checkpoint().ok()?;
        let next = depth.checked_add(1)?;
        let graph = self.lower.graph;
        let value = if node == self.generator {
            Fraction::generator()
        } else if let Some(coefficient) = self.lower.read(node, 0) {
            Fraction::constant(self.field.constant(coefficient))
        } else if graph.ops().lookup(crate::rules::calculus::poly_eval::NAME)
            == Some(graph.op(node))
        {
            let (&argument, coefficients) = graph.children(node).split_first()?;
            let at = self.read(argument, next)?;
            coefficients.iter().rev().try_fold(
                Fraction::constant(Algebraic::zero()),
                |sum, &coefficient| sum.mul(&at)?.add(&self.read(coefficient, next)?),
            )?
        } else {
            match (graph.op(node), graph.children(node)) {
                | (core::ADD, children) => {
                    let mut sum = Fraction::constant(Algebraic::zero());
                    for &child in children {
                        sum = sum.add(&self.read(child, next)?)?;
                    }
                    sum
                },
                | (core::MUL, children) => {
                    let mut product = Fraction::constant(Algebraic::one());
                    for &child in children {
                        product = product.mul(&self.read(child, next)?)?;
                    }
                    product
                },
                | (core::POW, &[base, exponent]) => {
                    let power = graph.number_of(exponent)?.to_i64()?;
                    if power.unsigned_abs() > 32 {
                        return None;
                    }
                    self.read(base, next)?.power(power)?
                },
                | _ => return None,
            }
        };
        self.memo.insert(node, value.clone());
        Some(value)
    }
}
