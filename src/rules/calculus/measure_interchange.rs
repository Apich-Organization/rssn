//! Symbolic reductions for extended-real Lebesgue and counting integrals.

use std::collections::BTreeMap;
use std::collections::BTreeSet;
use std::sync::Arc;

use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

use crate::deduction::AnalyticExpr;
use crate::deduction::AnalyticOperator;
use crate::deduction::BoxAxis;
use crate::deduction::BoxEndpoint;
use crate::deduction::Context;
use crate::deduction::ConvergenceClaim;
use crate::deduction::ConvergenceDecision;
use crate::deduction::ConvergenceMeasure;
use crate::deduction::ConvergenceUnknown;
use crate::deduction::GeometricFactor;
use crate::deduction::IntervalMeasure;
use crate::deduction::ProductIntegral;
use crate::deduction::ProductInterchangeDecision as Decision;
use crate::deduction::Rational;
use crate::deduction::RealForm;
use crate::graph::AnalyticPrimitive;
use crate::graph::Cx;
use crate::graph::Graph;
use crate::graph::Kernel;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::OpId;
use crate::graph::Outcome;
use crate::graph::ScopedPattern;
use crate::graph::SymbolId;
use crate::graph::op::core;

use super::interchange::lower_analytic;
const MAX_FACTORS: usize = 16;

#[derive(Clone, Copy)]
pub(super) struct MeasureIntegrals {
    pub(super) lebesgue: OpId,
    pub(super) counting: OpId,
    pub(super) infinity: OpId,
}

#[derive(Clone, Debug)]
enum Endpoint {
    Finite(RealForm),
    NegativeInfinity,
    PositiveInfinity,
}

#[derive(Clone, Copy)]
struct FactorBinding {
    operator: OpId,
    variable: NodeId,
    symbol: SymbolId,
    endpoints: [NodeId; 2],
}

struct MeasureChain {
    body: NodeId,
    /// Innermost factor first.
    factors: Vec<FactorBinding>,
}

impl MeasureChain {
    #[allow(
        clippy::result_large_err,
        reason = "Only unit rejection variants are returned here, the common decision type also carries successful proofs"
    )]
    fn parse(
        graph: &Graph,
        root: NodeId,
        accepts: impl Fn(OpId) -> bool,
    ) -> Result<Self, Decision> {
        let mut body = root;
        let mut factors: Vec<FactorBinding> = Vec::new();
        while accepts(graph.op(body)) {
            if factors.len() >= MAX_FACTORS {
                return Err(Decision::UnsupportedForm);
            }
            let &[inner, variable, lower, upper] = graph.children(body) else {
                return Err(Decision::UnsupportedForm);
            };
            let symbol = graph.as_symbol(variable).ok_or(Decision::UnsupportedForm)?;
            if factors.iter().any(|outer| outer.symbol == symbol) {
                return Err(Decision::UnsupportedForm);
            }
            if factors.iter().any(|outer| {
                [lower, upper]
                    .into_iter()
                    .any(|end| graph.contains_free(end, outer.symbol))
            }) {
                return Err(Decision::DependentBounds);
            }
            factors.push(FactorBinding {
                operator: graph.op(body),
                variable,
                symbol,
                endpoints: [lower, upper],
            });
            body = inner;
        }
        if factors.is_empty() {
            return Err(Decision::UnsupportedForm);
        }
        factors.reverse();
        let pattern = ScopedPattern::Capture {
            id: 0,
            arguments: (0..factors.len()).collect(),
        };
        let pattern = factors
            .iter()
            .enumerate()
            .fold(pattern, |body, (depth, factor)| {
                let left = 2 * depth as u32 + 1;
                let endpoint = |id| {
                    ScopedPattern::Capture {
                        id,
                        arguments: Vec::new(),
                    }
                };
                ScopedPattern::Node(
                    factor.operator,
                    vec![
                        body,
                        ScopedPattern::Declaration,
                        endpoint(left),
                        endpoint(left + 1),
                    ],
                )
            });
        pattern
            .match_term(graph, root, 4096)
            .ok_or(Decision::UnsupportedForm)?;
        Ok(Self { body, factors })
    }

    fn reverse(
        &self,
        graph: &mut Graph,
    ) -> Option<NodeId> {
        let mut body = self.body;
        let mut variables = Vec::with_capacity(self.factors.len());
        for (index, factor) in self.factors.iter().enumerate() {
            // An originally outer endpoint stays outside any original
            // inner binding. After reversal its free names must stay free.
            if self.factors[index + 1..].iter().any(|outer| {
                outer
                    .endpoints
                    .iter()
                    .any(|&end| graph.contains_free(end, factor.symbol))
            }) {
                let fresh = graph.interner_mut().fresh_symbol("measure");
                let renamed = graph.symbol_node(fresh);
                body = graph.substitute(body, factor.variable, renamed);
                variables.push(renamed);
            } else {
                variables.push(factor.variable);
            }
        }
        for (factor, variable) in self.factors.iter().zip(variables).rev() {
            let [lower, upper] = factor.endpoints;
            body = graph.try_node(factor.operator, &[body, variable, lower, upper])?;
        }
        Some(body)
    }
}

impl MeasureIntegrals {
    fn endpoint(
        &self,
        graph: &Graph,
        node: NodeId,
        symbols: &mut BTreeSet<Arc<str>>,
    ) -> Option<Endpoint> {
        if graph.op(node) == self.infinity && graph.children(node).is_empty() {
            return Some(Endpoint::PositiveInfinity);
        }
        if graph.op(node) == core::MUL
            && let [a, b] = graph.children(node)
            && [(*a, *b), (*b, *a)].into_iter().any(|(factor, other)| {
                graph
                    .as_number(factor)
                    .is_some_and(|number| number == &Number::from(-1))
                    && graph.op(other) == self.infinity
                    && graph.children(other).is_empty()
            })
        {
            return Some(Endpoint::NegativeInfinity);
        }
        graph
            .exact_real_form(node, |symbol| {
                symbols.insert(symbol.into());
                true
            })
            .map(Endpoint::Finite)
    }

    fn interval(
        &self,
        graph: &Graph,
        operator: OpId,
        lower: NodeId,
        upper: NodeId,
        symbols: &mut BTreeSet<Arc<str>>,
    ) -> Option<IntervalMeasure> {
        let lower = match self.endpoint(graph, lower, symbols)? {
            | Endpoint::NegativeInfinity => None,
            | Endpoint::Finite(endpoint) => Some(BoxEndpoint::Closed(endpoint)),
            | Endpoint::PositiveInfinity => return None,
        };
        let upper = match self.endpoint(graph, upper, symbols)? {
            | Endpoint::PositiveInfinity => None,
            | Endpoint::Finite(endpoint) => Some(BoxEndpoint::Closed(endpoint)),
            | Endpoint::NegativeInfinity => return None,
        };
        let axis = BoxAxis { lower, upper };
        Some(if operator == self.lebesgue {
            IntervalMeasure::Lebesgue(axis)
        } else {
            IntervalMeasure::Counting(axis)
        })
    }

    #[allow(
        clippy::result_large_err,
        reason = "Only unit rejection variants are returned here, the common decision type also carries successful proofs"
    )]
    fn request(
        &self,
        graph: &Graph,
        root: NodeId,
    ) -> Result<(MeasureChain, ProductIntegral), Decision> {
        let request =
            MeasureChain::parse(graph, root, |op| op == self.lebesgue || op == self.counting)?;
        if request.factors.len() < 2 {
            return Err(Decision::UnsupportedForm);
        }
        let mut endpoint_symbols = BTreeSet::new();
        let measures = request
            .factors
            .iter()
            .map(|factor| {
                let [lower, upper] = factor.endpoints;
                self.interval(graph, factor.operator, lower, upper, &mut endpoint_symbols)
                    .ok_or(Decision::UnsupportedBounds)
            })
            .collect::<Result<Vec<_>, _>>()?;
        let coordinates = request
            .factors
            .iter()
            .map(|factor| factor.variable)
            .collect::<Vec<_>>();
        let integrand = lower_analytic(graph, request.body, &coordinates, &mut 512, 96)
            .ok_or(Decision::UnsupportedForm)?;
        Ok((
            request,
            ProductIntegral {
                integrand,
                measures,
                endpoint_symbols,
            },
        ))
    }

    fn interchange(
        &self,
        graph: &mut Graph,
        root: NodeId,
    ) -> Option<NodeId> {
        let (request, claim) = self.request(graph, root).ok()?;
        let empty = Context::default();
        let context = graph.deduction_context().unwrap_or(&empty);
        let Decision::Proven(proof) = context.decide_product_interchange(claim) else {
            return None;
        };
        let support = if graph.traces_proofs() {
            Some(context.check_product_interchange_with_support(proof.claim(), &proof)?)
        } else {
            if !context.check_product_interchange(proof.claim(), &proof) {
                return None;
            }
            None
        };
        let answer = request.reverse(graph)?;
        if let Some(support) = support {
            graph.propose_certified_equality(root, answer, support.into());
        }
        Some(answer)
    }

    fn constant_integral(
        &self,
        graph: &mut Graph,
        root: NodeId,
    ) -> Option<NodeId> {
        let &[body, variable, lower, upper] = graph.children(root) else {
            return None;
        };
        let mut symbols = BTreeSet::new();
        let lower = self.endpoint(graph, lower, &mut symbols)?;
        let upper = self.endpoint(graph, upper, &mut symbols)?;
        if !symbols.is_empty() {
            return None;
        }
        let (source, value) = match self.endpoint(graph, body, &mut symbols) {
            | Some(value) => (body, value),
            | None => {
                if graph.contains_free(body, graph.as_symbol(variable)?) {
                    return None;
                }
                graph.enodes(graph.find(body)).take(16).find_map(|node| {
                    let mut inputs = BTreeSet::new();
                    let value = self.endpoint(graph, node, &mut inputs)?;
                    inputs.is_empty().then_some((node, value))
                })?
            },
        };
        if !symbols.is_empty() {
            return None;
        }
        let support = if graph.traces_proofs() {
            Some(graph.certified_proof_support(body, source)?)
        } else {
            None
        };
        let answer = self.integrate_constant(graph, root, value, lower, upper)?;
        if let Some(support) = support {
            graph.propose_certified_equality(root, answer, support);
        }
        Some(answer)
    }

    fn integrate_constant(
        &self,
        graph: &mut Graph,
        root: NodeId,
        value: Endpoint,
        lower: Endpoint,
        upper: Endpoint,
    ) -> Option<NodeId> {
        let mass = match (lower, upper) {
            | (Endpoint::Finite(lower), Endpoint::Finite(upper)) => {
                let lower = lower.constant_value()?;
                let upper = upper.constant_value()?;
                let mass = if graph.op(root) == self.lebesgue {
                    upper - lower
                } else {
                    upper.floor() - lower.ceil() + Rational::one()
                };
                Some(mass.max(Rational::zero()))
            },
            | (Endpoint::NegativeInfinity, Endpoint::Finite(_) | Endpoint::PositiveInfinity)
            | (Endpoint::Finite(_), Endpoint::PositiveInfinity) => None,
            | _ => return None,
        };
        if mass.as_ref().is_some_and(Zero::is_zero) {
            return Some(graph.int(0));
        }
        let negative = match value {
            | Endpoint::Finite(form) => {
                let finite = form.constant_value()?;
                if let Some(mass) = mass {
                    return Some(graph.num(Number::rat(finite * mass)));
                }
                if finite.is_zero() {
                    return Some(graph.int(0));
                }
                finite.is_negative()
            },
            | Endpoint::NegativeInfinity => true,
            | Endpoint::PositiveInfinity => false,
        };
        let infinity = graph.try_node(self.infinity, &[])?;
        if negative {
            let minus_one = graph.int(-1);
            graph.try_node(core::MUL, &[minus_one, infinity])
        } else {
            Some(infinity)
        }
    }
}

impl Kernel for MeasureIntegrals {
    fn ops(&self) -> Vec<OpId> {
        vec![self.lebesgue, self.counting]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        root: NodeId,
    ) -> Outcome {
        if cx.env.numeric || !cx.graph.is_proof_source(root) {
            return Outcome::Pass;
        }
        self.interchange(cx.graph, root)
            .map_or(Outcome::Pass, Outcome::Equal)
    }
}

pub(super) struct MeasureConstants(pub(super) MeasureIntegrals);

impl Kernel for MeasureConstants {
    fn ops(&self) -> Vec<OpId> {
        self.0.ops()
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        root: NodeId,
    ) -> Outcome {
        self.0
            .constant_integral(cx.graph, root)
            .map_or(Outcome::Pass, Outcome::Equal)
    }

    fn revisit(&self) -> bool {
        true
    }
}

pub fn explain_product_interchange(
    graph: &Graph,
    root: NodeId,
    context: &Context,
) -> Decision {
    let (Some(lebesgue), Some(counting), Some(infinity)) = (
        graph.ops().lookup("lebesgue_integral"),
        graph.ops().lookup("counting_integral"),
        graph.ops().lookup("oo"),
    ) else {
        return Decision::UnsupportedForm;
    };
    match (MeasureIntegrals {
        lebesgue,
        counting,
        infinity,
    })
    .request(graph, root)
    {
        | Ok((_, claim)) => context.decide_product_interchange(claim),
        | Err(decision) => decision,
    }
}

pub fn explain_convergence(
    graph: &Graph,
    root: NodeId,
    context: &Context,
) -> ConvergenceDecision {
    let result = convergence_request(graph, root);
    match result {
        | Ok(claim) => context.decide_improper_convergence(claim),
        | Err(reason) => ConvergenceDecision::Unknown(reason),
    }
}

fn convergence_request(
    graph: &Graph,
    root: NodeId,
) -> Result<ConvergenceClaim, ConvergenceUnknown> {
    use ConvergenceUnknown as Unknown;

    let lookup = |name| graph.ops().lookup(name).ok_or(Unknown::UnsupportedForm);
    let canonical = MeasureIntegrals {
        lebesgue: lookup("lebesgue_integral")?,
        counting: lookup("counting_integral")?,
        infinity: lookup("oo")?,
    };
    let definite = lookup("defint")?;
    let sum = lookup("sum")?;
    let chain = MeasureChain::parse(graph, root, |op| {
        op == canonical.lebesgue || op == canonical.counting || op == definite || op == sum
    })
    .map_err(|error| {
        if error == Decision::DependentBounds {
            Unknown::UnsupportedBounds
        } else {
            Unknown::UnsupportedForm
        }
    })?;
    let mut outer_symbols = BTreeSet::new();
    let mut axes = Vec::new();
    let mut measures = Vec::new();
    for factor in &chain.factors {
        let [lower, upper] = factor.endpoints;
        let operator = if factor.operator == definite {
            canonical.lebesgue
        } else if factor.operator == sum {
            canonical.counting
        } else {
            factor.operator
        };
        let measure = canonical
            .interval(graph, operator, lower, upper, &mut outer_symbols)
            .ok_or(Unknown::UnsupportedBounds)?;
        let mut axis = measure.axis().clone();
        if factor.operator == definite {
            // A signed definite integral is oriented. Magnitudes use the
            // unoriented interval rather than measuring a reversed interval
            // as empty. A symbolic order requires additional evidence.
            if let (Some(BoxEndpoint::Closed(lower)), Some(BoxEndpoint::Closed(upper))) =
                (&axis.lower, &axis.upper)
                && lower != upper
            {
                let lower = lower.constant_value().ok_or(Unknown::UnsupportedBounds)?;
                let upper = upper.constant_value().ok_or(Unknown::UnsupportedBounds)?;
                if lower > upper {
                    std::mem::swap(&mut axis.lower, &mut axis.upper);
                }
            }
            // This diagnostic interprets a definite integral as improper
            // when a finite endpoint is singular. Internal poles still
            // require their own split and left/right convergence proofs.
            if axis.lower != axis.upper {
                for end in [&mut axis.lower, &mut axis.upper] {
                    if let Some(BoxEndpoint::Closed(value)) = end {
                        *end = Some(BoxEndpoint::Open(value.clone()));
                    }
                }
            }
        }
        axes.push(axis);
        measures.push(measure.convergence_measure());
    }
    let coordinates: Vec<_> = chain.factors.iter().map(|factor| factor.variable).collect();
    let mut lowerer = ConvergenceLowerer {
        graph,
        coordinates: &coordinates,
        measures: &measures,
        ratios: BTreeMap::new(),
        fuel: 512,
    };
    let expression = lowerer
        .lower(chain.body, false, 96)
        .ok_or(Unknown::UnsupportedForm)?;
    let geometric_factors = lowerer
        .ratios
        .into_iter()
        .map(|(coordinate, ratio)| GeometricFactor { coordinate, ratio })
        .collect();
    Ok(ConvergenceClaim {
        expression,
        axes,
        measures,
        geometric_factors,
        outer_symbols,
    })
}

struct ConvergenceLowerer<'a> {
    graph: &'a Graph,
    coordinates: &'a [NodeId],
    measures: &'a [ConvergenceMeasure],
    ratios: BTreeMap<usize, Rational>,
    fuel: usize,
}

impl ConvergenceLowerer<'_> {
    fn lower(
        &mut self,
        node: NodeId,
        reciprocal: bool,
        depth: usize,
    ) -> Option<Arc<AnalyticExpr>> {
        self.fuel = self.fuel.checked_sub(1)?;
        let depth = depth.checked_sub(1)?;
        let op = self.graph.op(node);
        let children = self.graph.children(node);
        if op == core::POW
            && let &[base, exponent] = children
            && let Some(coordinate) = self.coordinates.iter().position(|&slot| slot == exponent)
            && self.measures[coordinate] == ConvergenceMeasure::Counting
            && let Some(ratio) = self
                .graph
                .exact_real_form(base, |_| false)
                .and_then(|form| form.constant_value().cloned())
            && !ratio.is_zero()
        {
            let ratio = if reciprocal {
                ratio.recip()
            } else {
                ratio
            };
            *self.ratios.entry(coordinate).or_insert_with(Rational::one) *= ratio;
            return Some(Arc::new(AnalyticExpr::Rational(Rational::one())));
        }
        let operation = if op == core::MUL {
            Some(AnalyticOperator::Multiply)
        } else {
            self.graph
                .ops()
                .attr::<AnalyticPrimitive>(op)
                .map(|item| item.0)
        };
        // A nonzero rational raised to an integer power never vanishes.
        // Pulling it from these multiplicative positions preserves the
        // original denominator guards for every remaining factor.
        let factors = match operation {
            | Some(AnalyticOperator::Multiply | AnalyticOperator::Negate) => {
                children
                    .iter()
                    .map(|&child| self.lower(child, reciprocal, depth))
                    .collect::<Option<Vec<_>>>()?
            },
            | Some(AnalyticOperator::Divide) => {
                let &[a, b] = children else { return None };
                vec![
                    self.lower(a, reciprocal, depth)?,
                    self.lower(b, !reciprocal, depth)?,
                ]
            },
            | _ => {
                return lower_analytic(self.graph, node, self.coordinates, &mut self.fuel, depth);
            },
        };
        Some(Arc::new(AnalyticExpr::Primitive(operation?, factors)))
    }
}
