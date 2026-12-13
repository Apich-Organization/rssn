//! Exponential Laurent integration over a finite algebraic coefficient field.
//!
//! For a geometrically irreducible algebraic curve, a nonconstant
//! algebraic function h has a pole on its smooth compact model. Thus dh
//! has a multiple pole, whereas a logarithmic differential has only
//! simple poles. The norm condition for algebraicity of exp(h) is
//! impossible. The same argument for integer combinations proves
//! independence of exponential generators whose dh are independent over
//! the constants. Liouville's exponential reduction then separates the
//! nonzero Laurent modes into in-field Risch equations.
//!
//! The coefficient field is finite over Q(x), so these equations use a
//! rational differential system in its power basis. A system inconsistency
//! rules out an elementary primitive because its exact pole bounds and
//! ranks remain valid after base change to C. In an irreducible number
//! field the embeddings are conjugate over Q. A rational solution on
//! one embedding exists on every embedding by conjugation, and together
//! they solve the connection over C(x). The rational linear system
//! then descends the solution to the original coefficient field.

use std::collections::BTreeMap;
use std::collections::HashMap;

use super::Domain;
use super::Element;
use super::Lower;
use super::MAX_POWER;
use super::integrate_rational_coordinate;
use super::is_bounded;
use super::over_rational_base;
use super::rational_curve;
use crate::graph::Cx;
use crate::graph::NodeId;
use crate::graph::op::core;
use crate::rules::calculus::algebraic_field::Frac;
use crate::rules::calculus::algebraic_term;
use crate::rules::calculus::integrate::Functions;
use crate::rules::calculus::risch::Generator;
use crate::rules::calculus::risch::Q;
use crate::rules::calculus::risch::collect;
use crate::rules::calculus::risch::elem::Coeff;
use crate::rules::calculus::risch::elem::Elem;
use crate::rules::calculus::risch::rational_rde;
use crate::rules::calculus::risch::sum;
use crate::rules::calculus::risch::tower_rde;
use crate::rules::calculus::trager;

const MAX_EXPONENTIALS: usize = 6;
const MAX_MODES: usize = 64;
const MAX_WORK: usize = 4096;
const MAX_BASE_DEGREE: usize = 192;

type Modes = BTreeMap<Vec<i64>, Element>;

/// The error payload is the algebraic degree of a proved obstruction.
/// Unsupported operations, unproved phase dependence and resource limits
/// all return None.
pub(in crate::rules::calculus) fn analyze(
    cx: &mut Cx<'_>,
    functions: Functions,
    f: NodeId,
    x: NodeId,
) -> Option<Result<NodeId, usize>> {
    analyze_inner(cx, functions, f, x, false)
        .or_else(|| super::outer_exponential::analyze(cx, functions, f, x))
}

pub(in crate::rules::calculus) fn integrate_special(
    cx: &mut Cx<'_>,
    functions: Functions,
    f: NodeId,
    x: NodeId,
) -> Option<NodeId> {
    analyze_inner(cx, functions, f, x, true)?.ok()
}

fn analyze_inner(
    cx: &mut Cx<'_>,
    functions: Functions,
    f: NodeId,
    x: NodeId,
    allow_special: bool,
) -> Option<Result<NodeId, usize>> {
    let symbol = cx.graph.symbol_of(x)?;
    let mut generators = Vec::new();
    collect(cx.graph, f, symbol, functions, &mut generators);
    if generators.is_empty()
        || generators.len() > MAX_EXPONENTIALS
        || generators
            .iter()
            .any(|g| cx.graph.op(g.node) != functions.exp)
    {
        return None;
    }
    if allow_special {
        let domain = Domain::from_explicit(cx.graph, functions.sqrt, f, x)?;
        domain.rational_coordinate()?;
        return analyze_over_domain(cx, functions, f, x, &domain, &generators, true);
    }
    over_rational_base(cx, functions, f, x, |cx, domain| {
        analyze_over_domain(cx, functions, f, x, domain, &generators, false)
    })
}

fn analyze_over_domain(
    cx: &mut Cx<'_>,
    functions: Functions,
    f: NodeId,
    x: NodeId,
    domain: &Domain,
    generators: &[Generator],
    allow_special: bool,
) -> Option<Result<NodeId, usize>> {
    let extension = domain.extension()?;
    let mut decoder = domain.decoder(cx.graph, &extension, x);
    let mut rates = Vec::with_capacity(generators.len());
    let mut phases = Vec::with_capacity(generators.len());
    let mut coordinates = Vec::with_capacity(generators.len());
    for generator in generators {
        let &[argument] = cx.graph.children(generator.node) else {
            return None;
        };
        let phase = decoder.read(argument, 0)?;
        let rate = extension.derivative(&phase)?;
        let mut row = vec![Frac::zero(); domain.generator.order()];
        for (out, coefficient) in row.iter_mut().zip(&rate.0) {
            *out = tower_rde::as_fraction(coefficient)?;
        }
        rates.push(rate);
        phases.push(phase);
        coordinates.push(row);
    }
    let can_obstruct = domain.generator.algebraic_independence_can_be_certified()
        && rational_rde::independent_rational_vectors(&coordinates, MAX_BASE_DEGREE) == Some(true);
    let mut reader = LaurentReader::new(decoder, generators);
    let input = reader.read(f)?;
    let inverses = reader.decoder.inverse_bases;
    if let Some((branch, projection)) = domain.rational_coordinate() {
        match integrate_on_curve(
            cx,
            functions,
            branch,
            projection,
            &input,
            &phases,
            allow_special,
        ) {
            | Some(Ok(primitive)) => return Some(Ok(primitive)),
            | Some(Err(())) if can_obstruct => return Some(Err(domain.generator.order())),
            | _ => (),
        }
    }
    if allow_special {
        return None;
    }
    let mut primitives = Vec::new();
    let mut unresolved = false;
    for (mode, b) in input {
        crate::cancellation::checkpoint().ok()?;
        if mode.iter().all(|power| *power == 0) {
            let exact = domain
                .generator
                .is_constant()
                .then(|| {
                    extension
                        .rational_connection(&Element::default(), &b)
                        .ok()
                        .flatten()
                })
                .flatten();
            match exact {
                | Some(primitive) => primitives.push((mode, primitive, true)),
                | None => primitives.push((mode, b, false)),
            }
            continue;
        }
        let slope = mode
            .iter()
            .zip(&rates)
            .filter(|(power, _)| **power != 0)
            .try_fold(Element::default(), |sum, (&power, rate)| {
                let scale = extension.scalar(Elem::from_q(&Q::from_integer(power.into())));
                Some(extension.add(&sum, &extension.mul(rate, &scale)?))
            })?;
        match domain.connection(&extension, &slope, &b) {
            | Ok(Some(primitive)) => primitives.push((mode, primitive, true)),
            | Ok(None) if can_obstruct => return Some(Err(domain.generator.order())),
            | Ok(None) | Err(_) => unresolved = true,
        }
    }
    if unresolved {
        return None;
    }
    let mut terms = Vec::new();
    for (mode, coefficient, integrated) in primitives {
        let coefficient = domain.render(cx.graph, &extension, coefficient, &inverses, x)?;
        if !integrated {
            if let Some(trager::TragerDecision::Solved {
                primitive,
                elementary: true,
            }) = trager::analyze(cx, coefficient, x)
            {
                terms.push(primitive);
            } else {
                terms.push(crate::rules::calculus::risch::integrate(
                    cx,
                    functions,
                    coefficient,
                    x,
                )?);
            }
            continue;
        }
        terms.push(render_mode(cx.graph, coefficient, mode, generators));
    }
    Some(Ok(sum(cx.graph, &terms)))
}

fn integrate_on_curve(
    cx: &mut Cx<'_>,
    functions: Functions,
    branch: NodeId,
    projection: &Frac,
    input: &Modes,
    phases: &[Element],
    allow_special: bool,
) -> Option<Result<NodeId, ()>> {
    let jacobian = projection.derivative()?;
    let phases = phases
        .iter()
        .map(|phase| rational_curve::coefficient(phase, projection))
        .collect::<Option<Vec<_>>>()?;
    let mut grouped: Vec<(Frac, Frac)> = Vec::new();
    for (mode, b) in input {
        crate::cancellation::checkpoint().ok()?;
        let rhs = rational_curve::density(b, projection, &jacobian)?;
        let phase = mode
            .iter()
            .zip(&phases)
            .try_fold(Frac::zero(), |sum, (&power, phase)| {
                sum.add(&phase.scale_poly(&[Q::from_integer(power.into())])?)
            })?;
        if let Some((_, coefficient)) = grouped.iter_mut().find(|(old, _)| *old == phase) {
            *coefficient = coefficient.add(&rhs)?;
        } else {
            grouped.push((phase, rhs));
        }
    }

    let mut terms = Vec::new();
    for (phase, rhs) in grouped.into_iter().filter(|(_, rhs)| !rhs.is_zero()) {
        crate::cancellation::checkpoint().ok()?;
        let slope = phase.derivative()?;
        let primitive = if slope.is_zero() {
            integrate_rational_coordinate(cx, functions, branch, rhs)?
        } else if let Some(primitive) = rational_rde::solve(&slope, &rhs, MAX_BASE_DEGREE).ok()? {
            algebraic_term::frac_node(cx.graph, branch, &primitive)
        } else if allow_special {
            let term = crate::rules::calculus::risch::hyper::special_rational_exponential(
                cx.graph, functions, branch, &phase, &rhs,
            )?;
            terms.push(term);
            continue;
        } else {
            return Some(Err(()));
        };
        let term = if phase.is_zero() {
            primitive
        } else {
            let argument = algebraic_term::frac_node(cx.graph, branch, &phase);
            let amplitude = cx.graph.node(functions.exp, &[argument]);
            super::product(cx.graph, &[primitive, amplitude])
        };
        terms.push(term);
    }
    Some(Ok(sum(cx.graph, &terms)))
}

fn render_mode(
    graph: &mut crate::graph::Graph,
    coefficient: NodeId,
    mode: Vec<i64>,
    generators: &[Generator],
) -> NodeId {
    let mut factors = vec![coefficient];
    for (power, generator) in mode.into_iter().zip(generators) {
        match power {
            | 0 => {},
            | 1 => factors.push(generator.node),
            | _ => {
                let power = graph.int(power);
                factors.push(graph.node(core::POW, &[generator.node, power]));
            },
        }
    }
    super::product(graph, &factors)
}

/// Laurent lowering leaves arbitrary rational algebraic expressions in
/// the coefficient decoder and only expands arithmetic in exp modes.
pub(super) struct LaurentReader<'a, 'g> {
    decoder: Lower<'a, 'g>,
    index: HashMap<NodeId, usize>,
    zero: Vec<i64>,
    fuel: usize,
    memo: HashMap<NodeId, Modes>,
}

impl<'a, 'g> LaurentReader<'a, 'g> {
    pub(super) fn new(
        decoder: Lower<'a, 'g>,
        generators: &[Generator],
    ) -> Self {
        Self {
            decoder,
            index: generators
                .iter()
                .enumerate()
                .map(|(index, generator)| (generator.node, index))
                .collect(),
            zero: vec![0; generators.len()],
            fuel: MAX_WORK,
            memo: HashMap::new(),
        }
    }

    pub(super) fn inverse_bases(self) -> Vec<(NodeId, Element)> {
        self.decoder.inverse_bases
    }

    fn spend(
        &mut self,
        amount: usize,
    ) -> Option<()> {
        self.fuel = self.fuel.checked_sub(amount)?;
        if self.fuel.is_multiple_of(16) {
            crate::cancellation::checkpoint().ok()?;
        }
        Some(())
    }

    pub(super) fn read(
        &mut self,
        node: NodeId,
    ) -> Option<Modes> {
        if let Some(value) = self.memo.get(&node) {
            return Some(value.clone());
        }
        self.spend(1)?;
        let result = if let Some(value) = self.decoder.read(node, 0) {
            if value.is_zero() {
                Modes::new()
            } else {
                Modes::from([(self.zero.clone(), value)])
            }
        } else {
            self.expansion(node)?
        };
        self.memo.insert(node, result.clone());
        Some(result)
    }

    fn expansion(
        &mut self,
        node: NodeId,
    ) -> Option<Modes> {
        if let Some(&index) = self.index.get(&node) {
            let mut mode = self.zero.clone();
            mode[index] = 1;
            return Some(Modes::from([(
                mode,
                self.decoder.extension.scalar(Elem::one()),
            )]));
        }
        let graph = self.decoder.graph;
        let op = graph.op(node);
        let operands = graph.children(node).to_vec();
        match (op, operands.as_slice()) {
            | (core::ADD, _) => {
                let mut out = Modes::new();
                for operand in operands {
                    for (mode, value) in self.read(operand)? {
                        self.insert(&mut out, mode, value)?;
                    }
                }
                Some(out)
            },
            | (core::MUL, _) => {
                let mut product = self.one();
                for operand in operands {
                    let term = self.read(operand)?;
                    product = self.multiply(&product, &term)?;
                }
                Some(product)
            },
            | (core::POW, &[base, exponent]) => {
                let exponent = graph.number_of(exponent)?.to_i64()?;
                let argument = self.read(base)?;
                self.power(argument, exponent)
            },
            | _ => None,
        }
    }

    fn one(&self) -> Modes {
        Modes::from([(
            self.zero.clone(),
            self.decoder.extension.scalar(Elem::one()),
        )])
    }

    fn power(
        &mut self,
        mut value: Modes,
        power: i64,
    ) -> Option<Modes> {
        if power.unsigned_abs() > MAX_POWER {
            return None;
        }
        if power < 0 {
            if value.len() != 1 {
                return None;
            }
            let (mode, coefficient) = value.pop_first()?;
            // Any algebraic denominator from the original expression
            // is lowered and retained separately by the field decoder.
            if !matches!(coefficient.0.as_slice(), [unit] if unit.is_one()) {
                return None;
            }
            let mode = mode
                .into_iter()
                .map(|frequency| frequency.checked_mul(power))
                .collect::<Option<Vec<_>>>()?;
            return Some(Modes::from([(mode, coefficient)]));
        }
        let mut out = self.one();
        let mut count = power.unsigned_abs();
        while count > 0 {
            if count & 1 == 1 {
                out = self.multiply(&out, &value)?;
            }
            count >>= 1;
            if count > 0 {
                value = self.multiply(&value, &value)?;
            }
        }
        Some(out)
    }

    fn multiply(
        &mut self,
        left: &Modes,
        right: &Modes,
    ) -> Option<Modes> {
        self.spend(left.len().checked_mul(right.len())?)?;
        let mut out = Modes::new();
        for (left_mode, a) in left {
            for (right_mode, b) in right {
                let mode = left_mode
                    .iter()
                    .zip(right_mode)
                    .map(|(&l, &r)| l.checked_add(r))
                    .collect::<Option<Vec<_>>>()?;
                let product = self.decoder.extension.mul(a, b)?;
                self.insert(&mut out, mode, product)?;
            }
        }
        Some(out)
    }

    fn insert(
        &self,
        out: &mut Modes,
        mode: Vec<i64>,
        value: Element,
    ) -> Option<()> {
        let value = match out.remove(&mode) {
            | Some(previous) => self.decoder.extension.add(&previous, &value),
            | None => value,
        };
        if !is_bounded(&value) {
            return None;
        }
        if !value.is_zero() {
            out.insert(mode, value);
        }
        (out.len() <= MAX_MODES).then_some(())
    }
}
