//! Scope-aware integration order for repeated integrals.

use crate::deduction::Context;
use crate::deduction::RectangularIntegral;
use crate::deduction::RectangularInterchangeDecision as Decision;
use crate::graph::Cx;
use crate::graph::Graph;
use crate::graph::Kernel;
use crate::graph::NodeId;
use crate::graph::OpId;
use crate::graph::Outcome;
use crate::graph::ScopedPattern;
use crate::graph::op::core;

use super::interchange::exact_endpoints;
use super::interchange::lower_analytic;

pub(super) struct IntegrateRectangle {
    pub(super) integral: OpId,
}

pub(super) struct RepeatedIntegral {
    pub(super) body: NodeId,
    pub(super) inner: [NodeId; 3],
    pub(super) outer: [NodeId; 3],
    pub(super) inner_op: OpId,
    pub(super) outer_op: OpId,
}

impl Kernel for IntegrateRectangle {
    fn ops(&self) -> Vec<OpId> {
        vec![self.integral]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        if cx.env.numeric || !cx.graph.is_proof_source(node) {
            return Outcome::Pass;
        }
        self.propose(cx.graph, node)
            .map_or(Outcome::Pass, Outcome::Equal)
    }
}

impl IntegrateRectangle {
    fn propose(
        &self,
        graph: &mut Graph,
        root: NodeId,
    ) -> Option<NodeId> {
        let request = self.match_request(graph, root).ok()?;
        let empty = Context::default();
        let context = graph.deduction_context().unwrap_or(&empty);
        let Decision::Proven(proof) = self.decide(graph, &request, context) else {
            return None;
        };
        let support = if graph.traces_proofs() {
            Some(context.check_rectangular_interchange_with_support(proof.claim(), &proof)?)
        } else {
            if !context.check_rectangular_interchange(proof.claim(), &proof) {
                return None;
            }
            None
        };
        // The alternative joins this e-class once. It is intentionally not
        // a new source request, keeping the search bounded for nested boxes.
        let answer = request
            .separate_product(graph, self.integral)
            .or_else(|| request.swap(graph))?;
        if let Some(support) = support {
            graph.propose_certified_equality(root, answer, support.into());
        }
        Some(answer)
    }

    fn match_request(
        &self,
        graph: &Graph,
        root: NodeId,
    ) -> Result<RepeatedIntegral, Decision> {
        RepeatedIntegral::parse(graph, root, |op| op == self.integral)
    }

    fn decide(
        &self,
        graph: &Graph,
        request: &RepeatedIntegral,
        context: &Context,
    ) -> Decision {
        let [inside, lower, upper] = request.inner;
        let [outside, left, right] = request.outer;
        let Some(inner) = exact_endpoints(graph, lower, upper) else {
            return Decision::UnsupportedBounds;
        };
        let Some(outer) = exact_endpoints(graph, left, right) else {
            return Decision::UnsupportedBounds;
        };
        let Some(integrand) = lower_analytic(graph, request.body, &[inside, outside], &mut 512, 96)
        else {
            return Decision::UnsupportedForm;
        };
        let mut endpoint_symbols = inner.symbols;
        endpoint_symbols.extend(outer.symbols);
        context.decide_rectangular_interchange(RectangularIntegral {
            integrand,
            bounds: [[inner.lower, inner.upper], [outer.lower, outer.upper]],
            endpoint_symbols,
        })
    }
}

impl RepeatedIntegral {
    pub(super) fn parse(
        graph: &Graph,
        root: NodeId,
        allowed: impl Fn(OpId) -> bool,
    ) -> Result<Self, Decision> {
        let outer_op = graph.op(root);
        if !allowed(outer_op) {
            return Err(Decision::UnsupportedForm);
        }
        let &[inner, outside, left, right] = graph.children(root) else {
            return Err(Decision::UnsupportedForm);
        };
        let inner_op = graph.op(inner);
        if !allowed(inner_op) {
            return Err(Decision::UnsupportedForm);
        }
        let &[body, inside, lower, upper] = graph.children(inner) else {
            return Err(Decision::UnsupportedForm);
        };
        let outside_symbol = graph.as_symbol(outside).ok_or(Decision::UnsupportedForm)?;
        if inside == outside || graph.as_symbol(inside).is_none() {
            return Err(Decision::UnsupportedForm);
        }
        if graph.contains_free(lower, outside_symbol) || graph.contains_free(upper, outside_symbol)
        {
            return Err(Decision::DependentBounds);
        }
        let capture = |id| {
            ScopedPattern::Capture {
                id,
                arguments: Vec::new(),
            }
        };
        let pattern = ScopedPattern::Node(
            outer_op,
            vec![
                ScopedPattern::Node(
                    inner_op,
                    vec![
                        ScopedPattern::Capture {
                            id: 0,
                            arguments: vec![0, 1],
                        },
                        ScopedPattern::Declaration,
                        capture(1),
                        capture(2),
                    ],
                ),
                ScopedPattern::Declaration,
                capture(3),
                capture(4),
            ],
        );
        pattern
            .match_term(graph, root, 1024)
            .ok_or(Decision::UnsupportedForm)?;
        Ok(RepeatedIntegral {
            body,
            inner: [inside, lower, upper],
            outer: [outside, left, right],
            inner_op,
            outer_op,
        })
    }

    pub(super) fn swap(
        &self,
        graph: &mut Graph,
    ) -> Option<NodeId> {
        let [mut inside, lower, upper] = self.inner;
        let [outside, left, right] = self.outer;
        let mut body = self.body;
        let symbol = graph.as_symbol(inside)?;
        if graph.contains_free(left, symbol) || graph.contains_free(right, symbol) {
            let fresh = graph.interner_mut().fresh_symbol("integral");
            let fresh = graph.symbol_node(fresh);
            body = graph.substitute(body, inside, fresh);
            inside = fresh;
        }
        let new_inner = graph.try_node(self.outer_op, &[body, outside, left, right])?;
        graph.try_node(self.inner_op, &[new_inner, inside, lower, upper])
    }

    fn separate_product(
        &self,
        graph: &mut Graph,
        integral: OpId,
    ) -> Option<NodeId> {
        let [inside, lower, upper] = self.inner;
        let [outside, left, right] = self.outer;
        let inner_symbol = graph.as_symbol(inside)?;
        let outer_symbol = graph.as_symbol(outside)?;
        let factors = if graph.op(self.body) == core::MUL {
            graph.children(self.body)
        } else {
            std::slice::from_ref(&self.body)
        };
        let mut inner_factors = Vec::new();
        let mut outer_factors = Vec::new();
        for &factor in factors {
            if graph.contains_free(factor, outer_symbol) {
                if graph.contains_free(factor, inner_symbol) {
                    return None;
                }
                outer_factors.push(factor);
            } else {
                inner_factors.push(factor);
            }
        }
        let inner = graph.try_node(core::MUL, &inner_factors)?;
        let outer = graph.try_node(core::MUL, &outer_factors)?;
        let inner = graph.try_node(integral, &[inner, inside, lower, upper])?;
        let outer = graph.try_node(integral, &[outer, outside, left, right])?;
        graph.try_node(core::MUL, &[inner, outer])
    }
}

pub(crate) fn explain_rectangular_interchange(
    graph: &Graph,
    root: NodeId,
    context: &Context,
) -> Decision {
    let Some(integral) = graph.ops().lookup("defint") else {
        return Decision::UnsupportedForm;
    };
    let rule = IntegrateRectangle { integral };
    match rule.match_request(graph, root) {
        | Ok(request) => rule.decide(graph, &request, context),
        | Err(decision) => decision,
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use super::*;
    use crate::graph::Engine;

    #[test]
    fn proof_backed_swap_does_not_capture_an_outer_endpoint() {
        let mut graph = Graph::new();
        Engine::install(&mut graph, &[crate::rules::calculus::calculus()]).unwrap();
        let request = graph.parse("defint(defint(f(x,y),x,0,1),y,x,2)").unwrap();
        let expected = graph.parse("defint(defint(f(t,y),y,x,2),t,0,1)").unwrap();
        let context = Context::default()
            .with_real("x")
            .with_continuous_binary("f");
        graph.set_deduction_context(Arc::new(context));
        let rule = IntegrateRectangle {
            integral: graph.ops().lookup("defint").unwrap(),
        };
        let actual = rule
            .propose(&mut graph, request)
            .expect("verified rectangle");
        assert!(graph.alpha_equivalent(actual, expected));
    }

    #[test]
    fn independent_factors_expose_two_univariate_integrals() {
        let mut graph = Graph::new();
        Engine::install(&mut graph, &[crate::rules::calculus::calculus()]).unwrap();
        let request = graph
            .parse("defint(defint(sin(x)*exp(y),x,0,1),y,0,2)")
            .unwrap();
        let expected = graph
            .parse("defint(sin(x),x,0,1)*defint(exp(y),y,0,2)")
            .unwrap();
        let rule = IntegrateRectangle {
            integral: graph.ops().lookup("defint").unwrap(),
        };
        let actual = rule
            .propose(&mut graph, request)
            .expect("verified rectangle");
        assert!(graph.alpha_equivalent(actual, expected));
    }
}
