//! Termwise integration driven by a checked convergence judgment.

use std::sync::Arc;

use crate::deduction::AnalyticExpr;
use crate::deduction::AnalyticOperator;
use crate::deduction::Context;
use crate::deduction::GeometricSeriesIntegral;
use crate::deduction::GeometricSeriesInterchangeDecision;
use crate::deduction::Rational;
use crate::deduction::SeriesIntegral;
use crate::deduction::SeriesInterchangeDecision;
use crate::graph::AnalyticPrimitive;
use crate::graph::Cx;
use crate::graph::Graph;
use crate::graph::Kernel;
use crate::graph::NodeId;
use crate::graph::OpId;
use crate::graph::Outcome;
use crate::graph::ScopedPattern;
use crate::graph::SymbolId;
use crate::graph::op::core;

use super::interchange::exact_endpoints;
use super::interchange::lower_analytic;

/// Move an infinite sum outside a compact definite integral when a
/// uniform convergence argument verifies.
pub(super) struct IntegrateSeries {
    pub(super) integral: OpId,
    pub(super) sum: OpId,
    pub(super) infinity: OpId,
}

impl Kernel for IntegrateSeries {
    fn ops(&self) -> Vec<OpId> {
        vec![self.integral]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        self.propose(cx.graph, node)
            .map_or(Outcome::Pass, Outcome::Pinned)
    }
}

impl IntegrateSeries {
    fn propose(
        &self,
        graph: &mut Graph,
        root: NodeId,
    ) -> Option<NodeId> {
        if !graph.is_proof_source(root) {
            return None;
        }
        let empty = Context::default();
        let context = graph.deduction_context().unwrap_or(&empty);
        let trace = graph.traces_proofs();
        let support = match self.decide(graph, root, context) {
            | SeriesInterchangeDecision::Proven(proof) => {
                if trace {
                    context.check_series_interchange_with_support(proof.claim(), &proof)
                } else {
                    context
                        .check_series_interchange(proof.claim(), &proof)
                        .then(Default::default)
                }
            },
            | _ => {
                match self.decide_factor(graph, root, context) {
                    | GeometricSeriesInterchangeDecision::Proven(proof) => {
                        if trace {
                            context.check_geometric_series_interchange_with_support(
                                proof.claim(),
                                &proof,
                            )
                        } else {
                            context
                                .check_geometric_series_interchange(proof.claim(), &proof)
                                .then(Default::default)
                        }
                    },
                    | _ => None,
                }
            },
        }?;
        let &[series, variable, lower, upper] = graph.children(root) else {
            return None;
        };
        let &[body, index, first, last] = graph.children(series) else {
            return None;
        };
        let symbol = graph.as_symbol(index)?;
        let (body, index) =
            if graph.contains_free(lower, symbol) || graph.contains_free(upper, symbol) {
                let name = graph.interner().symbol_name(symbol).to_owned();
                let fresh = graph.interner_mut().fresh_symbol(&name);
                let name = graph.interner().symbol_name(fresh).to_owned();
                let fresh = graph.sym(&name);
                (graph.substitute(body, index, fresh), fresh)
            } else {
                (body, index)
            };
        let integral = graph.try_node(self.integral, &[body, variable, lower, upper])?;
        let answer = graph.try_node(self.sum, &[integral, index, first, last])?;
        graph.retain_proof_source(answer);
        if trace {
            graph.propose_certified_equality(root, answer, support.into());
        }
        Some(answer)
    }

    fn decide_factor(
        &self,
        graph: &Graph,
        root: NodeId,
        context: &Context,
    ) -> GeometricSeriesInterchangeDecision {
        self.factor_claim(graph, root).map_or(
            GeometricSeriesInterchangeDecision::UnsupportedForm,
            |claim| context.decide_geometric_series_interchange(claim),
        )
    }

    fn factor_claim(
        &self,
        graph: &Graph,
        root: NodeId,
    ) -> Option<GeometricSeriesIntegral> {
        let &[series, variable, lower, upper] = graph.children(root) else {
            return None;
        };
        let &[body, index, first, last] = graph.children(series) else {
            return None;
        };
        if graph.op(last) != self.infinity || index == variable {
            return None;
        }
        let index_name = graph.as_symbol(index)?;
        let integration_name = graph.as_symbol(variable)?;
        let first = graph
            .as_number(first)
            .filter(|number| number.is_exact())?
            .to_rational()?;
        if !first.is_integer() {
            return None;
        }
        let free = |id| {
            ScopedPattern::Capture {
                id,
                arguments: Vec::new(),
            }
        };
        let binders = ScopedPattern::Node(
            self.integral,
            vec![
                ScopedPattern::Node(
                    self.sum,
                    vec![
                        ScopedPattern::Capture {
                            id: 0,
                            arguments: vec![0, 1],
                        },
                        ScopedPattern::Declaration,
                        free(1),
                        ScopedPattern::Exact(last),
                    ],
                ),
                ScopedPattern::Declaration,
                free(2),
                free(3),
            ],
        );
        binders.match_term(graph, root, 1024)?;
        let mut geometric = GeometricFactor {
            graph,
            coordinates: [index, variable],
            bound_symbols: [index_name, integration_name],
            ratio: None,
            fuel: 512,
        };
        let amplitude = geometric.amplitude(body, 96)?;
        let ratio = geometric.ratio?;
        let endpoints = exact_endpoints(graph, lower, upper)?;
        let mut outer_symbols = endpoints.symbols;
        let ratio = graph.exact_real_form(ratio, |name| {
            outer_symbols.insert(Arc::from(name));
            true
        })?;
        Some(GeometricSeriesIntegral {
            amplitude,
            ratio,
            first: first.to_integer(),
            lower: endpoints.lower,
            upper: endpoints.upper,
            outer_symbols,
        })
    }

    fn decide(
        &self,
        graph: &Graph,
        root: NodeId,
        context: &Context,
    ) -> SeriesInterchangeDecision {
        let &[series, variable, lower, upper] = graph.children(root) else {
            return SeriesInterchangeDecision::UnsupportedForm;
        };
        let &[_, index, first, last] = graph.children(series) else {
            return SeriesInterchangeDecision::UnsupportedForm;
        };
        if graph.op(last) != self.infinity {
            return SeriesInterchangeDecision::UnsupportedForm;
        }
        let Some(first) = graph
            .as_number(first)
            .filter(|number| number.is_exact())
            .and_then(crate::graph::number::Number::to_rational)
            .filter(num_rational::Ratio::is_integer)
        else {
            return SeriesInterchangeDecision::UnsupportedForm;
        };
        let free = |id| {
            ScopedPattern::Capture {
                id,
                arguments: Vec::new(),
            }
        };
        let pattern = ScopedPattern::Node(
            self.integral,
            vec![
                ScopedPattern::Node(
                    self.sum,
                    vec![
                        ScopedPattern::Node(
                            core::APPLY,
                            vec![free(0), ScopedPattern::Bound(0), ScopedPattern::Bound(1)],
                        ),
                        ScopedPattern::Declaration,
                        free(1),
                        ScopedPattern::Exact(last),
                    ],
                ),
                ScopedPattern::Declaration,
                free(2),
                free(3),
            ],
        );
        let Some(matched) = pattern.match_term(graph, root, 128) else {
            return SeriesInterchangeDecision::UnsupportedForm;
        };
        let symbol = |node| {
            Some(Arc::from(
                graph.interner().symbol_name(graph.as_symbol(node)?),
            ))
        };
        let (Some(function), Some(index), Some(integration_variable)) = (
            matched
                .captures
                .get(&0)
                .and_then(|capture| symbol(capture.body())),
            symbol(index),
            symbol(variable),
        ) else {
            return SeriesInterchangeDecision::UnsupportedForm;
        };
        let Some(endpoints) = exact_endpoints(graph, lower, upper) else {
            return SeriesInterchangeDecision::UnsupportedBounds;
        };
        context.decide_series_interchange(SeriesIntegral {
            function,
            index,
            integration_variable,
            first: first.to_integer(),
            lower: endpoints.lower,
            upper: endpoints.upper,
            endpoint_symbols: endpoints.symbols,
        })
    }
}

struct GeometricFactor<'a> {
    graph: &'a Graph,
    coordinates: [NodeId; 2],
    bound_symbols: [SymbolId; 2],
    ratio: Option<NodeId>,
    fuel: usize,
}

impl GeometricFactor<'_> {
    /// Peel one factor from scalar products and division numerators. Every
    /// remaining node, including each denominator, supplies domain evidence.
    fn amplitude(
        &mut self,
        node: NodeId,
        depth: usize,
    ) -> Option<Arc<AnalyticExpr>> {
        if self.ratio.is_some() {
            return lower_analytic(self.graph, node, &self.coordinates, &mut self.fuel, depth);
        }
        let next_depth = depth.checked_sub(1)?;
        let op = self.graph.op(node);
        let children = self.graph.children(node);
        if op == core::POW
            && let &[ratio, exponent] = children
            && exponent == self.coordinates[0]
            && self
                .bound_symbols
                .iter()
                .all(|symbol| !self.graph.contains_free(ratio, *symbol))
        {
            self.fuel = self.fuel.checked_sub(1)?;
            self.ratio = Some(ratio);
            return Some(Arc::new(AnalyticExpr::Rational(Rational::from_integer(
                1.into(),
            ))));
        }
        if op == core::MUL {
            self.fuel = self.fuel.checked_sub(1)?;
            let factors = children
                .iter()
                .map(|&child| self.amplitude(child, next_depth))
                .collect::<Option<Vec<_>>>()?;
            return Some(Arc::new(AnalyticExpr::Primitive(
                AnalyticOperator::Multiply,
                factors,
            )));
        }
        if self
            .graph
            .ops()
            .attr::<AnalyticPrimitive>(op)
            .is_some_and(|primitive| primitive.0 == AnalyticOperator::Divide)
        {
            self.fuel = self.fuel.checked_sub(1)?;
            let &[numerator, denominator] = children else {
                return None;
            };
            let numerator = self.amplitude(numerator, next_depth)?;
            let denominator = lower_analytic(
                self.graph,
                denominator,
                &self.coordinates,
                &mut self.fuel,
                next_depth,
            )?;
            return Some(Arc::new(AnalyticExpr::Primitive(
                AnalyticOperator::Divide,
                vec![numerator, denominator],
            )));
        }
        lower_analytic(self.graph, node, &self.coordinates, &mut self.fuel, depth)
    }
}

pub fn explain_series_interchange(
    graph: &Graph,
    request: NodeId,
    context: &Context,
) -> SeriesInterchangeDecision {
    let ops = graph.ops();
    let (Some(integral), Some(sum), Some(infinity)) =
        (ops.lookup("defint"), ops.lookup("sum"), ops.lookup("oo"))
    else {
        return SeriesInterchangeDecision::UnsupportedForm;
    };
    IntegrateSeries {
        integral,
        sum,
        infinity,
    }
    .decide(graph, request, context)
}

pub fn explain_geometric_series_interchange(
    graph: &Graph,
    request: NodeId,
    context: &Context,
) -> GeometricSeriesInterchangeDecision {
    let ops = graph.ops();
    let (Some(integral), Some(sum), Some(infinity)) =
        (ops.lookup("defint"), ops.lookup("sum"), ops.lookup("oo"))
    else {
        return GeometricSeriesInterchangeDecision::UnsupportedForm;
    };
    IntegrateSeries {
        integral,
        sum,
        infinity,
    }
    .decide_factor(graph, request, context)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::deduction::Comparison;
    use crate::deduction::RealForm;
    use crate::deduction::Relation;
    use crate::graph::Engine;

    #[test]
    fn generic_equalities_cannot_supply_an_analytic_domain() {
        let mut graph = Graph::new();
        Engine::install(&mut graph, &[crate::rules::calculus::calculus()]).unwrap();
        let original = graph
            .parse("defint(sum((x/x)*sin(k*t)*(1/2)^k,k,0,oo),t,0,1)")
            .unwrap();
        let canceled = graph
            .parse("defint(sum(sin(k*t)*(1/2)^k,k,0,oo),t,0,1)")
            .unwrap();
        let context = Context::default().assuming(Comparison::new(
            RealForm::symbol("x"),
            Relation::Eq,
            &RealForm::default(),
        ));
        graph.set_deduction_context(Arc::new(context.clone()));
        graph.retain_proof_source(original);
        assert!(graph.union(original, canceled));
        let installer = IntegrateSeries {
            integral: graph.ops().lookup("defint").unwrap(),
            sum: graph.ops().lookup("sum").unwrap(),
            infinity: graph.ops().lookup("oo").unwrap(),
        };
        assert!(matches!(
            installer.decide_factor(&graph, canceled, &context),
            GeometricSeriesInterchangeDecision::Proven(_)
        ));
        assert!(installer.propose(&mut graph, original).is_none());
        assert!(installer.propose(&mut graph, canceled).is_none());
    }
}
