//! Evaluation of a formal calculus result at a specified point.

use crate::graph::Arity;
use crate::graph::ClosedForm;
use crate::graph::Cx;
use crate::graph::DimRule;
use crate::graph::Extractor;
use crate::graph::Kernel;
use crate::graph::NodeId;
use crate::graph::OpDescriptor;
use crate::graph::OpFlags;
use crate::graph::OpId;
use crate::graph::Outcome;
use crate::graph::RuleError;
use crate::graph::Tier;
use crate::graph::rule::Installer;
use crate::kernel::infer::term;
use crate::kernel::signature::Signature;
use crate::kernel::signature::TypeExpr;

pub(super) fn install(i: &mut Installer<'_>) -> Result<(), RuleError> {
    let operator = i.op(OpDescriptor::new("evaluate_at", Arity::Fixed(3))
        .flags(OpFlags::HEAVY.with(OpFlags::OPAQUE_ON_APPLY))
        .cost(100)
        .binder(1, 0b1)
        .signature(Signature::new(vec![term(), TypeExpr::Symbol, term()], term()).with_dim(DimRule::Same(0)))
        .doc("`evaluate_at(expr,x,p)` evaluates a formal calculus result at x=p after its varied-coordinate operations."))?;
    i.graph().mark_point_substitution(operator);
    i.dim(operator, DimRule::Same(0));
    i.kernel("calculus/evaluate-at", Tier::Reduce, EvaluateAt(operator));
    Ok(())
}

struct EvaluateAt(OpId);

impl Kernel for EvaluateAt {
    fn ops(&self) -> Vec<OpId> {
        vec![self.0]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let graph = &mut *cx.graph;
        let &[body, variable, point] = graph.children(node) else {
            return Outcome::Pass;
        };
        if let Some(applied) = graph.substitute_at(body, variable, point) {
            return Outcome::Equal(applied);
        }
        let roots = [body];
        let Some(resolved) = Extractor::new(graph, &roots, &ClosedForm).build(graph, body) else {
            return Outcome::Pass;
        };
        graph
            .substitute_at(resolved, variable, point)
            .map_or(Outcome::Pass, Outcome::Equal)
    }

    fn revisit(&self) -> bool {
        true
    }
}
