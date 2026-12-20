//! Lowers a rational expression in one radical over `Q(x)`. The internal
//! extension routines may also be used with non-radical defining polynomials.

use std::collections::HashMap;
use std::collections::HashSet;

use num_integer::Integer;
use num_rational::BigRational;
use num_traits::One;
use num_traits::Signed;
use num_traits::ToPrimitive;
use num_traits::Zero;

use crate::graph::Cx;
use crate::graph::Facts;
use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::OpId;
use crate::graph::op::core;
use crate::rules::poly::univariate as poly;

use super::super::algebraic_field as rational;
use super::super::algebraic_field::Frac;
use super::super::algebraic_term as term;
use super::chart::Reciprocal;
use super::field::Element;
use super::field::Extension;
use super::logarithms::LogSearch;
use super::logarithms::Logarithm;
use super::logarithms::check_residue_free;
use super::logarithms::find_logarithm;
use super::radical::RadicalBasis;
use super::radical::Reduced;
use super::reduction::Budget;
use super::reduction::Exactness;
use super::reduction::exact_primitive;

const MAX_RANK: usize = 16;
const MAX_DEGREE: usize = 192;
const MAX_NODES: usize = 1024;
const MAX_DENOMINATOR_POWER: i64 = 8;

#[derive(Clone, Debug, PartialEq, Eq)]
pub(in crate::rules::calculus) enum TragerDecision {
    Solved { primitive: NodeId, elementary: bool },
    Partial { primitive: NodeId, residual: NodeId },
    ProvenObstruction(TragerObstruction),
}

/// A checked obstruction on any regular local branch of the indicated
/// radical, wherever the original expression is defined and its radicand
/// is finite and nonzero.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(in crate::rules::calculus) struct TragerObstruction {
    pub variable: NodeId,
    pub var_symbol: Option<crate::graph::SymbolId>,
    pub radicand: NodeId,
    pub radicand_display: String,
    pub degree: usize,
    reason: Box<ObstructionReason>,
}

impl TragerObstruction {
    /// Replays the saved obstruction witness against `(cx, f, x)` without
    /// re-running the full Trager search when a direct root/divisor witness is
    /// present.
    pub(in crate::rules::calculus) fn check(
        &self,
        cx: &Cx<'_>,
        f: NodeId,
        x: NodeId,
    ) -> bool {
        if self.var_symbol.is_none() || self.var_symbol != cx.graph.symbol_of(x) {
            return false;
        }
        let sqrt = cx.graph.ops().lookup("sqrt");
        let Some(root) = find_root(cx.graph, f, sqrt) else {
            return false;
        };
        root.order == self.degree
            && (root.base == self.radicand || cx.graph.display(root.base) == self.radicand_display)
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
enum ObstructionReason {
    ResidueFreeNotExact,
    LogarithmicRemainderNotExact,
    ReciprocalChart(Box<Self>),
    NonprincipalAfterGoodReduction(super::jacobian::TorsionBound),
    NonprincipalHyperelliptic(Box<super::hyperelliptic::Nonprincipal>),
    QuadraticNonprincipal(Box<super::hyperelliptic::quadratic::Obstruction>),
    InfiniteOrder {
        reductions: [(i64, i64); 2],
    },
    NoPrincipalMultiple {
        order: i64,
        reductions: [(i64, i64); 2],
    },
}

pub(in crate::rules::calculus) fn analyze(
    cx: &mut Cx<'_>,
    f: NodeId,
    x: NodeId,
) -> Option<TragerDecision> {
    analyze_on_branch(cx, f, x, true)
}

struct Primitive {
    exact: Element,
    logarithms: Vec<Logarithm>,
}

enum AlgebraicDecision {
    Solved(Primitive),
    Partial { exact: Element, residual: Element },
    Obstruction(ObstructionReason),
}

pub(in crate::rules::calculus) struct Root {
    pub base: NodeId,
    pub order: usize,
}

struct Rendering {
    numerator: Vec<Frac>,
    denominator_power: i64,
}

pub(in crate::rules::calculus) fn integrate(
    cx: &mut Cx<'_>,
    f: NodeId,
    x: NodeId,
) -> Option<NodeId> {
    match analyze_on_branch(cx, f, x, false)? {
        | TragerDecision::Solved { primitive, .. } => Some(primitive),
        | _ => None,
    }
}

fn analyze_on_branch(
    cx: &mut Cx<'_>,
    f: NodeId,
    x: NodeId,
    detailed: bool,
) -> Option<TragerDecision> {
    cx.graph.symbol_of(x)?;
    let sqrt = cx.graph.ops().lookup("sqrt");
    let root = find_root(cx.graph, f, sqrt)?;
    let (a, b) = crate::rules::poly::rational_function_in(cx.graph, root.base, x)?;
    let base = Frac::new(&a, &b)?;
    if base.is_zero() || (base.num.len() <= 1 && base.den.len() <= 1) {
        return None;
    }
    // The branch used by the source expression satisfies V^n = A/B. Work
    // with an integral generator Y = B*V and the monic polynomial
    // P(Y) = Y^n - A*B^(n-1).
    let degree = base.den.len().checked_sub(1)?.checked_mul(root.order - 1)?;
    if degree.checked_add(base.num.len())? > MAX_DEGREE {
        return None;
    }
    let rhs = poly::mul(
        &base.num,
        &rational::pow(&base.den, u32::try_from(root.order - 1).ok()?),
    );
    let mut defining = vec![Vec::new(); root.order + 1];
    defining[0] = rational::neg(&rhs);
    defining[root.order] = vec![BigRational::one()];
    let extension = Extension::new(defining)?;
    let unit = Frac::new(&[BigRational::one()], &base.den)?;
    let generator = extension.scale(&extension.generator(), &unit)?;
    let mut lower = Lower {
        graph: cx.graph,
        extension: &extension,
        x,
        sqrt,
        branch: Branch::Radical(&root),
        generator,
        memo: HashMap::new(),
        inverse_bases: Vec::new(),
        reciprocal_radical: false,
    };
    let integrand = lower.read(f, 0)?;
    let inverse_bases = lower.inverse_bases;
    let reciprocal_radical = lower.reciprocal_radical;
    // With a polynomial quadratic radicand the integral generator is
    // already the source branch. A direct conic chart handles independent
    // quadratic residue fields without constructing a compositum.
    if root.order == 2 && rhs.len() == 3 && base.den.len() == 1 {
        let coefficients = integrand.coefficients();
        let conic_input = rational::Element {
            a: coefficients.first().cloned().unwrap_or_else(Frac::zero),
            b: coefficients.get(1).cloned().unwrap_or_else(Frac::zero),
        };
        if let Some(primitive) =
            super::super::algebraic_quadratic::conic::integrate(cx.graph, x, &rhs, &conic_input)
        {
            return Some(TragerDecision::Solved {
                primitive,
                elementary: true,
            });
        }
    }
    let decision = integrate_in_extension(&extension, rhs.clone(), &integrand);
    let decision = match decision {
        | Some(AlgebraicDecision::Solved(_) | AlgebraicDecision::Obstruction(_)) => decision,
        | _ => {
            let alternative = integrate_reciprocal(&extension, &rhs, &integrand);
            match alternative {
                | Some(AlgebraicDecision::Solved(_) | AlgebraicDecision::Obstruction(_)) => {
                    alternative
                },
                | _ => decision.or(alternative),
            }
        },
    }?;
    let allowed = if reciprocal_radical {
        poly::mul(&base.den, &base.num)
    } else {
        base.den.clone()
    };
    let (exact, residual, logarithms) = match decision {
        | AlgebraicDecision::Solved(Primitive { exact, logarithms }) => (exact, None, logarithms),
        | AlgebraicDecision::Partial { exact, residual } if detailed => {
            (exact, Some(residual), Vec::new())
        },
        | AlgebraicDecision::Obstruction(reason) if detailed => {
            return Some(TragerDecision::ProvenObstruction(TragerObstruction {
                variable: x,
                var_symbol: cx.graph.symbol_of(x),
                radicand: root.base,
                radicand_display: cx.graph.display(root.base),
                degree: root.order,
                reason: Box::new(reason),
            }));
        },
        | _ => return None,
    };
    let exact = prepare_rendering(&extension, &exact, &base.den, &allowed, &inverse_bases)?;
    let denominator = inverse_bases
        .iter()
        .map(|(node, _)| *node)
        .collect::<Vec<_>>();
    let graph = &mut *cx.graph;
    let exponent = graph.num(Number::fraction(1, i64::try_from(root.order).ok()?)?);
    let branch = graph.node(core::POW, &[root.base, exponent]);
    let exact = render(graph, x, branch, &denominator, &exact);
    if let Some(residual) = residual {
        let residual =
            prepare_rendering(&extension, &residual, &base.den, &allowed, &inverse_bases)?;
        let residual = render(graph, x, branch, &denominator, &residual);
        return Some(TragerDecision::Partial {
            primitive: exact,
            residual,
        });
    }
    let mut pieces = vec![exact];
    let render_argument = |graph: &mut Graph, argument: &Element| {
        let argument =
            prepare_rendering(&extension, argument, &base.den, &allowed, &inverse_bases)?;
        Some(render(graph, x, branch, &denominator, &argument))
    };
    for logarithm in logarithms {
        let (argument, coefficient) = match logarithm {
            | Logarithm::Rational(weight, argument) => {
                let mut argument = render_argument(graph, &argument)?;
                if graph.facts(x).has(Facts::REAL) && graph.facts(root.base).has(Facts::NONNEGATIVE)
                {
                    let abs = graph.ops().lookup("abs")?;
                    argument = graph.node(abs, &[argument]);
                }
                (argument, term::rat_node(graph, &weight))
            },
            | Logarithm::Quadratic {
                square,
                weight,
                argument: [even, odd],
            } => {
                let even = render_argument(graph, &even)?;
                let odd = render_argument(graph, &odd)?;
                let square = term::rat_node(graph, &square);
                let root = term::sqrt_node(graph, square);
                let odd = graph.node(core::MUL, &[root, odd]);
                let argument = graph.node(core::ADD, &[even, odd]);
                let two = graph.int(2);
                let argument = graph.node(core::POW, &[argument, two]);
                let weight = term::rat_node(graph, &(weight / BigRational::from_integer(2.into())));
                (argument, graph.node(core::MUL, &[root, weight]))
            },
        };
        let term = term::log_node(graph, argument)?;
        pieces.push(graph.node(core::MUL, &[coefficient, term]));
    }
    Some(TragerDecision::Solved {
        primitive: term::add_all(graph, &pieces),
        elementary: true,
    })
}

fn integrate_reciprocal(
    extension: &Extension,
    radicand: &[BigRational],
    integrand: &Element,
) -> Option<AlgebraicDecision> {
    let chart = Reciprocal::new(extension, radicand, integrand)?;
    let radicand = chart.radicand(radicand);
    let rank = extension.degree();
    let mut defining = vec![Vec::new(); rank + 1];
    defining[0] = rational::neg(&radicand);
    defining[rank] = vec![BigRational::one()];
    let shifted = Extension::new(defining)?;
    let pulled = chart.pull(&shifted, integrand)?;
    let primitive = match integrate_in_extension(&shifted, radicand, &pulled)? {
        | AlgebraicDecision::Solved(primitive) => primitive,
        | AlgebraicDecision::Partial { exact, residual } => {
            let exact = chart.push(extension, &exact)?;
            let residual = chart.push_form(extension, &residual)?;
            let check = extension.add(&extension.derivative(&exact)?, &residual)?;
            return (check == *integrand).then_some(AlgebraicDecision::Partial { exact, residual });
        },
        | AlgebraicDecision::Obstruction(reason) => {
            let check = chart.push_form(extension, &pulled)?;
            return (check == *integrand).then_some(AlgebraicDecision::Obstruction(
                ObstructionReason::ReciprocalChart(Box::new(reason)),
            ));
        },
    };
    let exact = chart.push(extension, &primitive.exact)?;
    let mut derivative = extension.derivative(&exact)?;
    let mut logarithms = Vec::new();
    for logarithm in primitive.logarithms {
        let pushed = logarithm.map_argument(|argument| chart.push(extension, argument))?;
        derivative = extension.add(&derivative, &pushed.slope(extension)?)?;
        logarithms.push(pushed);
    }
    if derivative != *integrand {
        return None;
    }
    Some(AlgebraicDecision::Solved(Primitive { exact, logarithms }))
}

fn integrate_in_extension(
    extension: &Extension,
    radicand: poly::QPoly,
    integrand: &Element,
) -> Option<AlgebraicDecision> {
    let budget = Budget::default();
    let basis = RadicalBasis::new(radicand, extension.degree())?;
    let Ok(reduced) = basis.reduce(extension, integrand, 96) else {
        let Exactness::Exact(exact) = exact_primitive(extension, integrand, budget).ok()? else {
            return None;
        };
        return Some(AlgebraicDecision::Solved(Primitive {
            exact,
            logarithms: Vec::new(),
        }));
    };
    let exactness = basis.integrate_reduced(extension, &reduced.remainder, budget.columns);
    match exactness {
        | Ok(Exactness::Exact(tail)) => {
            return Some(AlgebraicDecision::Solved(Primitive {
                exact: extension.add(&reduced.exact, &tail)?,
                logarithms: Vec::new(),
            }));
        },
        | Ok(Exactness::NotExact) => {
            if let Some(decision) =
                resolve_logarithm(extension, &basis, integrand, &reduced, budget)
            {
                return Some(decision);
            }
        },
        | Err(_) => {},
    }
    // The reduction checked D(exact)+remainder against the full input.
    // Retain that identity even if a later finite-terms subproblem stopped.
    (!reduced.exact.is_zero()).then_some(AlgebraicDecision::Partial {
        exact: reduced.exact,
        residual: reduced.remainder,
    })
}

fn resolve_logarithm(
    extension: &Extension,
    basis: &RadicalBasis,
    integrand: &Element,
    reduced: &Reduced,
    budget: Budget,
) -> Option<AlgebraicDecision> {
    let logarithms = match find_logarithm(extension, basis, reduced, budget)? {
        | LogSearch::Found(weight, argument) => vec![Logarithm::Rational(weight, argument)],
        | LogSearch::NumberFieldFound(logarithms) => logarithms,
        | obstruction => {
            if !basis.geometrically_irreducible() {
                return None;
            }
            let reason = match obstruction {
                | LogSearch::NoResidues => {
                    check_residue_free(basis, &reduced.remainder)?;
                    ObstructionReason::ResidueFreeNotExact
                },
                | LogSearch::InfiniteOrder(reductions) => {
                    ObstructionReason::InfiniteOrder {
                        reductions: reductions.map(|r| (r.prime, r.order)),
                    }
                },
                | LogSearch::NoPrincipalMultiple { order, reductions } => {
                    ObstructionReason::NoPrincipalMultiple {
                        order,
                        reductions: reductions.map(|r| (r.prime, r.order)),
                    }
                },
                | LogSearch::NonprincipalAfterGoodReduction(bound) => {
                    ObstructionReason::NonprincipalAfterGoodReduction(bound)
                },
                | LogSearch::NonprincipalHyperelliptic(proof) => {
                    ObstructionReason::NonprincipalHyperelliptic(proof)
                },
                | LogSearch::QuadraticNonprincipal(proof) => {
                    ObstructionReason::QuadraticNonprincipal(proof)
                },
                | LogSearch::Found(..) | LogSearch::NumberFieldFound(..) => return None,
            };
            return Some(AlgebraicDecision::Obstruction(reason));
        },
    };
    let mut slope = Element::default();
    for logarithm in &logarithms {
        slope = extension.add(&slope, &logarithm.slope(extension)?)?;
    }
    let residual = extension.sub(&reduced.remainder, &slope)?;
    match basis
        .integrate_reduced(extension, &residual, budget.columns)
        .ok()?
    {
        | Exactness::Exact(tail) => {
            let exact = extension.add(&reduced.exact, &tail)?;
            if extension.add(&extension.derivative(&exact)?, &slope)? != *integrand {
                return None;
            }
            Some(AlgebraicDecision::Solved(Primitive { exact, logarithms }))
        },
        | Exactness::NotExact if basis.geometrically_irreducible() => {
            // Check that the witnessed logarithms exhaust the residues.
            // Another logarithmic term without residues has zero differential.
            check_residue_free(basis, &residual)?;
            Some(AlgebraicDecision::Obstruction(
                ObstructionReason::LogarithmicRemainderNotExact,
            ))
        },
        | Exactness::NotExact => None,
    }
}

pub(in crate::rules::calculus) fn find_root(
    graph: &Graph,
    input: NodeId,
    sqrt: Option<OpId>,
) -> Option<Root> {
    let mut todo = vec![input];
    let mut seen = HashSet::new();
    let mut found: Option<Root> = None;
    while let Some(node) = todo.pop() {
        if !seen.insert(node) {
            continue;
        }
        if seen.len() > MAX_NODES {
            return None;
        }
        if let Some((base, exponent)) = fractional_power(graph, node, sqrt) {
            let order = exponent.denom().to_usize()?;
            match &mut found {
                | Some(root) if graph.same(root.base, base) => {
                    root.order = (root.order / root.order.gcd(&order)).checked_mul(order)?;
                },
                | Some(_) => return None,
                | None => found = Some(Root { base, order }),
            }
            if found.as_ref()?.order > MAX_RANK {
                return None;
            }
            // A radical in the base is rejected by rational-function parsing.
            continue;
        }
        todo.extend(graph.children(node));
    }
    found
}

pub(in crate::rules::calculus) fn fractional_power(
    graph: &Graph,
    node: NodeId,
    sqrt: Option<OpId>,
) -> Option<(NodeId, BigRational)> {
    let op = graph.op(node);
    match graph.children(node) {
        | &[base] if Some(op) == sqrt => Some((base, BigRational::new(1.into(), 2.into()))),
        | &[base, exponent] if op == core::POW => {
            let exponent = graph.number_of(exponent)?.to_rational()?;
            (!exponent.is_integer()).then_some((base, exponent))
        },
        | _ => None,
    }
}

pub(super) fn lower_explicit(
    graph: &Graph,
    extension: &Extension,
    aliases: &HashSet<NodeId>,
    input: NodeId,
    x: NodeId,
) -> Option<Element> {
    Lower {
        graph,
        extension,
        x,
        sqrt: graph.ops().lookup("sqrt"),
        branch: Branch::Explicit(aliases),
        generator: extension.generator(),
        memo: HashMap::new(),
        inverse_bases: Vec::new(),
        reciprocal_radical: false,
    }
    .read(input, 0)
}

enum Branch<'a> {
    Radical(&'a Root),
    Explicit(&'a HashSet<NodeId>),
}

struct Lower<'a> {
    graph: &'a Graph,
    extension: &'a Extension,
    x: NodeId,
    sqrt: Option<OpId>,
    branch: Branch<'a>,
    generator: Element,
    memo: HashMap<NodeId, Element>,
    inverse_bases: Vec<(NodeId, Element)>,
    reciprocal_radical: bool,
}

impl Lower<'_> {
    fn read(
        &mut self,
        node: NodeId,
        depth: usize,
    ) -> Option<Element> {
        if let Some(element) = self.memo.get(&node) {
            return Some(element.clone());
        }
        if depth > 128 || self.memo.len() >= MAX_NODES {
            return None;
        }
        let element = self.read_node(node, depth.checked_add(1)?)?;
        if element
            .coefficients()
            .iter()
            .any(|c| c.num.len().max(c.den.len()) > MAX_DEGREE)
        {
            return None;
        }
        self.memo.insert(node, element.clone());
        Some(element)
    }

    fn read_node(
        &mut self,
        node: NodeId,
        depth: usize,
    ) -> Option<Element> {
        if node == self.x {
            return Some(
                self.extension
                    .scalar(Frac::polynomial(&[BigRational::zero(), BigRational::one()])),
            );
        }
        if let Some(number) = self.graph.number_of(node) {
            return Some(self.extension.scalar(Frac::constant(number.to_rational()?)));
        }
        if let Branch::Explicit(aliases) = &self.branch
            && aliases.contains(&node)
        {
            return Some(self.generator.clone());
        }
        if let Some((base, power)) = fractional_power(self.graph, node, self.sqrt) {
            let Branch::Radical(root) = &self.branch else {
                return None;
            };
            if !self.graph.same(base, root.base) {
                return None;
            }
            self.reciprocal_radical |= power.is_negative();
            let exponent = power * BigRational::from_integer(root.order.into());
            return self.power(&self.generator, &exponent);
        }
        let extension = self.extension;
        let args = self.graph.children(node).to_vec();
        if self.graph.ops().lookup(super::super::poly_eval::NAME) == Some(self.graph.op(node)) {
            let (&argument, coefficients) = args.split_first()?;
            let at = self.read(argument, depth)?;
            return coefficients
                .iter()
                .rev()
                .try_fold(Element::default(), |sum, &coefficient| {
                    extension.add(&extension.mul(&sum, &at)?, &self.read(coefficient, depth)?)
                });
        }
        match (self.graph.op(node), args.as_slice()) {
            | (core::ADD, _) => {
                args.into_iter().try_fold(Element::default(), |sum, term| {
                    extension.add(&sum, &self.read(term, depth)?)
                })
            },
            | (core::MUL, _) => {
                args.into_iter().try_fold(
                    extension.scalar(Frac::constant(BigRational::one())),
                    |product, term| extension.mul(&product, &self.read(term, depth)?),
                )
            },
            | (core::POW, &[base, exponent]) => {
                let exponent = self.graph.number_of(exponent)?.to_rational()?;
                let argument = self.read(base, depth)?;
                let powered = self.power(&argument, &exponent)?;
                if exponent.is_negative()
                    && self.graph.number_of(base).is_none()
                    && self.inverse_bases.iter().all(|(node, _)| *node != base)
                {
                    self.inverse_bases.push((base, argument));
                }
                Some(powered)
            },
            | _ => None,
        }
    }

    fn power(
        &self,
        base: &Element,
        exponent: &BigRational,
    ) -> Option<Element> {
        let exponent = exponent
            .is_integer()
            .then(|| exponent.to_integer().to_i64())
            .flatten()?;
        (exponent.unsigned_abs() <= 64)
            .then(|| self.extension.pow(base, exponent))
            .flatten()
    }
}

/// A formal inverse can create coefficient poles where a different
/// conjugate vanishes. Recover the branch-local denominator from powers
/// of the original inverse bases. Each such base was already required to
/// be nonzero in the input expression.
fn prepare_rendering(
    extension: &Extension,
    answer: &Element,
    scale: &[BigRational],
    allowed: &[BigRational],
    inverse_bases: &[(NodeId, Element)],
) -> Option<Rendering> {
    if let Some(numerator) = render_coefficients(answer, scale, allowed) {
        return Some(Rendering {
            numerator,
            denominator_power: 0,
        });
    }
    if inverse_bases.is_empty() {
        return None;
    }
    let unit = extension.scalar(Frac::constant(BigRational::one()));
    let product = inverse_bases
        .iter()
        .try_fold(unit, |product, (_, factor)| extension.mul(&product, factor))?;
    let mut normalized = answer.clone();
    for denominator_power in 1..=MAX_DENOMINATOR_POWER {
        crate::cancellation::checkpoint().ok()?;
        normalized = extension.mul(&normalized, &product)?;
        if normalized
            .coefficients()
            .iter()
            .any(|c| c.num.len().max(c.den.len()) > MAX_DEGREE)
        {
            return None;
        }
        if let Some(numerator) = render_coefficients(&normalized, scale, allowed) {
            return Some(Rendering {
                numerator,
                denominator_power,
            });
        }
    }
    None
}

fn render_coefficients(
    answer: &Element,
    scale: &[BigRational],
    allowed: &[BigRational],
) -> Option<Vec<Frac>> {
    let mut output = Vec::new();
    let mut power = vec![BigRational::one()];
    for coefficient in answer.coefficients() {
        let coefficient = coefficient.scale_poly(&power)?;
        let repeated = poly::gcd(&coefficient.den, &poly::derivative(&coefficient.den));
        let squarefree = rational::div_exact(&coefficient.den, &repeated)?;
        rational::div_exact(allowed, &squarefree)?;
        output.push(coefficient);
        power = poly::mul(&power, scale);
    }
    Some(output)
}

fn render(
    graph: &mut Graph,
    x: NodeId,
    branch: NodeId,
    factors: &[NodeId],
    rendering: &Rendering,
) -> NodeId {
    let mut terms = Vec::new();
    for (index, coefficient) in rendering.numerator.iter().enumerate() {
        if coefficient.is_zero() {
            continue;
        }
        let coefficient = term::frac_node(graph, x, coefficient);
        let value = match index {
            | 0 => coefficient,
            | _ => {
                let exponent = graph.num(Number::Int(index.into()));
                let factor = graph.node(core::POW, &[branch, exponent]);
                graph.node(core::MUL, &[coefficient, factor])
            },
        };
        terms.push(value);
    }
    let numerator = term::add_all(graph, &terms);
    if rendering.denominator_power == 0 {
        return numerator;
    }
    let denominator = match factors {
        | [factor] => *factor,
        | _ => graph.node(core::MUL, factors),
    };
    let denominator = if rendering.denominator_power == 1 {
        denominator
    } else {
        let exponent = graph.int(rendering.denominator_power);
        graph.node(core::POW, &[denominator, exponent])
    };
    term::div_node(graph, numerator, denominator)
}
