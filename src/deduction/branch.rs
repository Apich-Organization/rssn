//! Automated conditional branch reasoning, refinement, and piecewise lifting.
//!
//! Connects [`Context`] predicate decisions with CERG `exact_ite` / `ite`
//! e-nodes so symbolic passes can:
//! - Decide a branch condition in the current [`Context`].
//! - Refine child [`Context`] scopes along true/false arms.
//! - Collapse `ite(P, a, b)` when both arms simplify to the same class.
//! - Lift pure unary operators across `ite(P, a, b)` into `ite(P, op(a), op(b))`.

use super::Certificate;
use super::Context;
use super::Decision;
use super::Predicate;
use super::ProofDiagnostic;
use crate::graph::Graph;
use crate::graph::NodeId;

/// Result of querying a conditional branch guard in [`Context`].
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum BranchDecision {
    /// The guard is proven true in the current scope.
    ProvenTrue(Certificate),
    /// The guard is proven false (refuted) in the current scope.
    ProvenFalse(Certificate),
    /// Neither truth nor falsity could be established within budget.
    Undecided(ProofDiagnostic),
}

/// Decides whether `condition` holds, fails, or remains open in `context`.
#[must_use]
pub fn decide_branch(
    context: &Context,
    condition: &Predicate,
) -> BranchDecision {
    match context.decide_predicate(condition) {
        | Decision::Proven(cert) | Decision::Inconsistent(cert) => BranchDecision::ProvenTrue(cert),
        | Decision::Refuted(cert) => BranchDecision::ProvenFalse(cert),
        | Decision::Unknown => {
            BranchDecision::Undecided(
                ProofDiagnostic::new(format!("{condition:?}"))
                    .with_attempted("branch::decide_branch")
                    .with_missing_premise(condition.clone()),
            )
        },
    }
}

/// Produces a refined child [`Context`] assuming `condition` is `truth` (`true`
/// for the then-branch, `false` for the else-branch).
#[must_use]
pub fn refine_for_branch(
    context: &Context,
    condition: &Predicate,
    truth: bool,
) -> Context {
    let premise = if truth {
        condition.clone()
    } else {
        condition.negate()
    };
    context.clone().assuming_predicate(premise)
}

/// Outcome of attempting to merge a conditional `ite(cond, true_arm, false_arm)`.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum CaseMergeResult {
    /// The conditional collapsed to a single branch node.
    Collapsed(NodeId),
    /// Both branches remain distinct.
    Remaining {
        /// Then-branch node.
        true_arm: NodeId,
        /// Else-branch node.
        false_arm: NodeId,
    },
}

/// Attempts to collapse `ite(cond, true_arm, false_arm)` in `graph` using
/// co-graph truth facts (`is_true` / `is_false`) and e-class equivalence.
#[must_use]
pub fn try_case_merge(
    graph: &Graph,
    cond: NodeId,
    true_arm: NodeId,
    false_arm: NodeId,
) -> CaseMergeResult {
    if graph.is_true(cond) || graph.same(true_arm, false_arm) {
        return CaseMergeResult::Collapsed(true_arm);
    }
    if graph.is_false(cond) {
        return CaseMergeResult::Collapsed(false_arm);
    }
    CaseMergeResult::Remaining { true_arm, false_arm }
}

/// Lifts a unary operator `op_name` over `ite_op(cond, true_arm, false_arm)`,
/// returning `ite_op(cond, op(true_arm), op(false_arm))`.
pub fn lift_piecewise_unary(
    graph: &mut Graph,
    op_name: &str,
    cond: NodeId,
    true_arm: NodeId,
    false_arm: NodeId,
) -> Option<NodeId> {
    let op = graph.ops().lookup(op_name)?;
    let ite_op = graph
        .ops()
        .lookup("exact_ite")
        .or_else(|| graph.ops().lookup("ite"))?;
    let lhs = graph.try_node(op, &[true_arm])?;
    let rhs = graph.try_node(op, &[false_arm])?;
    graph.try_node(ite_op, &[cond, lhs, rhs])
}
