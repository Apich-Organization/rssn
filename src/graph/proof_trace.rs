//! Dependency slices for chosen concrete equalities.
//!
//! An equality can join a scoped e-class without a trace. Such a merge is
//! usable by ordinary search but cannot justify dropping any premises from
//! an escaping result. A recorded congruence requires concrete child
//! equalities that existed before that congruence was asserted.
//! For theorem applications, only independently certified edges and
//! their structural, non-binding congruence may prove a child equality.

use std::cmp::Reverse;
use std::collections::BTreeSet;
use std::collections::BinaryHeap;
use std::sync::Arc;

use crate::deduction::JudgmentId;
use crate::deduction::ProofSupport;

use super::Graph;
use super::NodeId;
use super::deduction::VaryingArguments;
use super::id::FastMap;
use super::op::OpFlags;

const MAX_REPLAY_STEPS: usize = 65_536;

/// Handle to a deduplicated justification node in [`ProofTrace`].
pub(crate) type JustificationId = u32;

/// Requirements carried by a checked equality in a scoped exact-real model.
#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct EqualitySupport {
    /// Logical facts used by the independent checker.
    pub premises: ProofSupport,
    /// Source symbols that must denote finite reals before applying the
    /// exact-real step, including inputs eliminated by normalization.
    pub real_inputs: BTreeSet<Arc<str>>,
}

impl From<ProofSupport> for EqualitySupport {
    fn from(premises: ProofSupport) -> Self {
        let real_inputs = premises.required_real_inputs().clone();
        Self {
            premises,
            real_inputs,
        }
    }
}

impl EqualitySupport {
    pub(super) fn extend(
        &mut self,
        other: Self,
    ) {
        self.premises.extend(other.premises);
        self.real_inputs.extend(other.real_inputs);
    }

    fn cost(&self) -> usize {
        self.premises
            .uses()
            .len()
            .saturating_add(self.premises.domain_uses().len())
            .saturating_add(self.real_inputs.len())
    }
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum Level {
    RuleApplication,
    Certified,
}

#[derive(Clone, Debug)]
struct Proposed {
    support: EqualitySupport,
    level: Level,
    judgment: Option<JudgmentId>,
}

#[derive(Clone, Debug)]
enum Justification {
    Checked(Proposed),
    Congruence {
        operands: Vec<(NodeId, NodeId)>,
        level: Level,
    },
}

#[derive(Clone, Debug)]
struct Edge {
    left: NodeId,
    right: NodeId,
    reason: JustificationId,
}

/// A persistent, deduplicated justification DAG on e-graph merges, owned by a
/// single request's premise scope.
#[derive(Clone, Debug, Default)]
pub(super) struct ProofTrace {
    justifications: Vec<Justification>,
    congruence_dedup: FastMap<(u8, Vec<(NodeId, NodeId)>), JustificationId>,
    judgment_dedup: FastMap<(u8, JudgmentId), JustificationId>,
    edge_dedup: FastMap<(NodeId, NodeId, JustificationId), usize>,
    edges: Vec<Edge>,
    adjacent: FastMap<NodeId, Vec<usize>>,
    proposed: FastMap<(NodeId, NodeId), Proposed>,
}

impl ProofTrace {
    fn intern_justification(
        &mut self,
        reason: Justification,
    ) -> JustificationId {
        match &reason {
            | Justification::Checked(Proposed {
                level,
                judgment: Some(jid),
                ..
            }) => {
                let key = (*level as u8, *jid);
                if let Some(&existing) = self.judgment_dedup.get(&key) {
                    return existing;
                }
                let id = u32::try_from(self.justifications.len()).unwrap_or(u32::MAX);
                self.judgment_dedup.insert(key, id);
                self.justifications.push(reason);
                id
            },
            | Justification::Congruence { operands, level } => {
                let lvl = match level {
                    | Level::RuleApplication => 0,
                    | Level::Certified => 1,
                };
                let key = (lvl, operands.clone());
                if let Some(&existing) = self.congruence_dedup.get(&key) {
                    return existing;
                }
                let id = u32::try_from(self.justifications.len()).unwrap_or(u32::MAX);
                self.congruence_dedup.insert(key, id);
                self.justifications.push(reason);
                id
            },
            | Justification::Checked(_) => {
                let id = u32::try_from(self.justifications.len()).unwrap_or(u32::MAX);
                self.justifications.push(reason);
                id
            },
        }
    }

    fn add(
        &mut self,
        left: NodeId,
        right: NodeId,
        reason: Justification,
    ) {
        if left == right {
            return;
        }
        let is_congruence = matches!(reason, Justification::Congruence { .. });
        let reason_id = self.intern_justification(reason);
        let dedup_key = (left.min(right), left.max(right), reason_id);
        if let Some(&prev_len) = self.edge_dedup.get(&dedup_key)
            && (!is_congruence || prev_len == self.edges.len())
        {
            return;
        }
        let edge = self.edges.len();
        self.adjacent.entry(left).or_default().push(edge);
        self.adjacent.entry(right).or_default().push(edge);
        self.edges.push(Edge {
            left,
            right,
            reason: reason_id,
        });
        self.edge_dedup.insert(dedup_key, self.edges.len());
    }

    fn explain(
        &self,
        left: NodeId,
        right: NodeId,
        minimum: Level,
    ) -> Option<EqualitySupport> {
        Replay {
            trace: self,
            minimum,
            fuel: MAX_REPLAY_STEPS,
            memo: FastMap::default(),
        }
        .equivalence(left, right, self.edges.len(), 64)
    }
}

struct Replay<'a> {
    trace: &'a ProofTrace,
    minimum: Level,
    fuel: usize,
    memo: FastMap<(NodeId, NodeId, usize), Option<EqualitySupport>>,
}

impl Replay<'_> {
    fn equivalence(
        &mut self,
        left: NodeId,
        right: NodeId,
        before: usize,
        depth: usize,
    ) -> Option<EqualitySupport> {
        if left == right {
            return Some(EqualitySupport::default());
        }
        let key = (left.min(right), left.max(right), before);
        if let Some(known) = self.memo.get(&key) {
            return known.clone();
        }
        let remaining = depth.checked_sub(1)?;
        let support = self.path(left, right, before, remaining);
        self.memo.insert(key, support.clone());
        support
    }

    /// Explore concrete equality paths, preferring the support with fewer
    /// checked premises. Exhaustion leaves the original full scope in force.
    fn path(
        &mut self,
        from: NodeId,
        to: NodeId,
        before: usize,
        depth: usize,
    ) -> Option<EqualitySupport> {
        let trace = self.trace;
        let mut pending = BinaryHeap::from([Reverse((0, from))]);
        let mut best = FastMap::default();
        best.insert(from, EqualitySupport::default());
        while let Some(Reverse((cost, node))) = pending.pop() {
            self.fuel = self.fuel.checked_sub(1)?;
            let Some(support) = best.get(&node).filter(|s| s.cost() == cost).cloned() else {
                continue;
            };
            if node == to {
                return Some(support);
            }
            for &index in trace
                .adjacent
                .get(&node)
                .into_iter()
                .flatten()
                .take_while(|&&edge| edge < before)
            {
                self.fuel = self.fuel.checked_sub(1)?;
                let edge = trace.edges.get(index)?;
                let next = if node == edge.left {
                    edge.right
                } else {
                    edge.left
                };
                if best
                    .get(&next)
                    .is_some_and(|previous| previous.cost() <= cost)
                {
                    continue;
                }
                let Some(added) = self.support(index, depth) else {
                    continue;
                };
                let mut candidate = support.clone();
                candidate.extend(added);
                let cost = candidate.cost();
                if best
                    .get(&next)
                    .is_none_or(|previous| previous.cost() > cost)
                {
                    best.insert(next, candidate);
                    pending.push(Reverse((cost, next)));
                }
            }
        }
        None
    }

    fn support(
        &mut self,
        edge: usize,
        depth: usize,
    ) -> Option<EqualitySupport> {
        let trace = self.trace;
        let reason_id = trace.edges.get(edge)?.reason;
        match trace.justifications.get(reason_id as usize)? {
            | Justification::Checked(step) if step.level >= self.minimum => {
                Some(step.support.clone())
            },
            | Justification::Congruence { operands, level } if *level >= self.minimum => {
                let mut result = EqualitySupport::default();
                for &(left, right) in operands {
                    result.extend(self.equivalence(left, right, edge, depth)?);
                }
                Some(result)
            },
            | _ => None,
        }
    }
}

impl Graph {
    pub(crate) const fn traces_proofs(&self) -> bool {
        self.proof_trace.is_some()
    }

    pub(crate) const fn searches_certified_equalities(&self) -> bool {
        self.certified_search
    }

    pub(crate) fn begin_proof_trace(&mut self) {
        self.proof_trace = Some(ProofTrace::default());
    }

    pub(crate) fn proof_support(
        &self,
        left: NodeId,
        right: NodeId,
    ) -> Option<EqualitySupport> {
        self.proof_trace
            .as_ref()?
            .explain(left, right, Level::RuleApplication)
    }

    /// Replay an equality without relying on legacy rule assertions.
    pub(crate) fn certified_proof_support(
        &self,
        left: NodeId,
        right: NodeId,
    ) -> Option<EqualitySupport> {
        self.proof_trace
            .as_ref()?
            .explain(left, right, Level::Certified)
    }

    /// The caller has replayed the side conditions for this concrete
    /// assertion. Redundant edges can still supply a better proof path.
    pub(crate) fn union_proven(
        &mut self,
        left: NodeId,
        right: NodeId,
        support: EqualitySupport,
    ) -> bool {
        self.record_checked_step(left, right, support);
        self.union(left, right)
    }

    /// The caller independently checked the full equality, not just
    /// the assumptions attached to a rewrite.
    pub(super) fn union_certified(
        &mut self,
        left: NodeId,
        right: NodeId,
        support: EqualitySupport,
    ) -> bool {
        self.record_step(
            left,
            right,
            Proposed {
                support,
                level: Level::Certified,
                judgment: None,
            },
        );
        self.union(left, right)
    }

    /// Unions `left` and `right` justified by a unified [`JudgmentId`].
    pub(crate) fn union_certified_judgment(
        &mut self,
        left: NodeId,
        right: NodeId,
        judgment: JudgmentId,
        support: EqualitySupport,
    ) -> bool {
        self.record_step(
            left,
            right,
            Proposed {
                support,
                level: Level::Certified,
                judgment: Some(judgment),
            },
        );
        self.union(left, right)
    }

    /// Number of deduplicated justification nodes in the active proof trace.
    #[must_use]
    pub fn justification_count(&self) -> usize {
        self.proof_trace
            .as_ref()
            .map_or(0, |trace| trace.justifications.len())
    }

    pub(super) fn record_checked_step(
        &mut self,
        left: NodeId,
        right: NodeId,
        support: EqualitySupport,
    ) {
        self.record_step(
            left,
            right,
            Proposed {
                support,
                level: Level::RuleApplication,
                judgment: None,
            },
        );
    }

    fn record_step(
        &mut self,
        left: NodeId,
        right: NodeId,
        step: Proposed,
    ) {
        if let Some(trace) = &mut self.proof_trace {
            trace.add(left, right, Justification::Checked(step));
        }
    }

    pub(super) fn record_congruence(
        &mut self,
        left: NodeId,
        right: NodeId,
    ) {
        if self.proof_trace.is_none() {
            return;
        }
        let mut left_children = self.children(left).to_vec();
        let mut right_children = self.children(right).to_vec();
        let descriptor = self.ops().get(self.op(left));
        let flags = descriptor.flags;
        // Open bodies and varied coordinates need theorem-specific
        // replay, including the scope of any supporting premises.
        let level = if descriptor.binder.is_none()
            && self.ops().attr::<VaryingArguments>(self.op(left)).is_none()
            && self.op(left) == self.op(right)
            && self.payload(left) == self.payload(right)
            && left_children.len() == right_children.len()
        {
            Level::Certified
        } else {
            Level::RuleApplication
        };
        if flags.has(OpFlags::COMMUTATIVE) {
            let key = |node: &NodeId| (self.find(*node), *node);
            let first = usize::from(flags.has(OpFlags::DEFER_BRANCHES)).min(left_children.len());
            left_children[first..].sort_unstable_by_key(key);
            right_children[first..].sort_unstable_by_key(key);
        }
        let children = left_children
            .into_iter()
            .zip(right_children)
            .filter(|(a, b)| a != b)
            .collect();
        if let Some(trace) = &mut self.proof_trace {
            trace.add(
                left,
                right,
                Justification::Congruence {
                    operands: children,
                    level,
                },
            );
        }
    }

    /// Stage a proof alongside a kernel outcome. The scheduler records it
    /// only when it commits that same equality.
    pub(crate) fn propose_proof(
        &mut self,
        left: NodeId,
        right: NodeId,
        support: EqualitySupport,
    ) {
        self.stage_step(
            left,
            right,
            Proposed {
                support,
                level: Level::RuleApplication,
                judgment: None,
            },
        );
    }

    /// Stage a replayed theorem, publishing it only if the corresponding
    /// kernel outcome actually commits.
    pub(crate) fn propose_certified_equality(
        &mut self,
        left: NodeId,
        right: NodeId,
        support: EqualitySupport,
    ) {
        self.stage_step(
            left,
            right,
            Proposed {
                support,
                level: Level::Certified,
                judgment: None,
            },
        );
    }

    fn stage_step(
        &mut self,
        left: NodeId,
        right: NodeId,
        step: Proposed,
    ) {
        if let Some(trace) = &mut self.proof_trace {
            let entry = trace
                .proposed
                .entry((left, right))
                .or_insert_with(|| step.clone());
            if step.level > entry.level
                || (step.level == entry.level && step.support.cost() < entry.support.cost())
            {
                *entry = step;
            }
        }
    }

    pub(super) fn commit_proposed_equality(
        &mut self,
        left: NodeId,
        right: NodeId,
    ) -> bool {
        if let Some(step) = self
            .proof_trace
            .as_mut()
            .and_then(|trace| trace.proposed.remove(&(left, right)))
        {
            self.record_step(left, right, step);
        }
        self.union(left, right)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::Arity;
    use crate::graph::OpDescriptor;

    #[test]
    fn legacy_dependencies_do_not_prove_a_congruence() {
        let mut graph = Graph::new();
        let a = graph.sym("a");
        let b = graph.sym("b");
        let fa = graph.parse("f(a)").unwrap();
        let fb = graph.parse("f(b)").unwrap();
        graph.begin_proof_trace();
        assert!(graph.union_proven(a, b, EqualitySupport::default()));
        graph.record_congruence(fa, fb);
        assert!(graph.proof_support(fa, fb).is_some());
        assert!(graph.certified_proof_support(fa, fb).is_none());
        assert!(!graph.union_certified(a, b, EqualitySupport::default()));
        graph.record_congruence(fa, fb);
        assert!(graph.certified_proof_support(fa, fb).is_some());
    }

    #[test]
    fn generic_congruence_cannot_certify_binding_declaration_equality() {
        let mut graph = Graph::new();
        graph
            .ops_mut()
            .register(OpDescriptor::new("bind", Arity::Fixed(2)).binder(0, 0b10))
            .unwrap();
        let a = graph.sym("a");
        let b = graph.sym("b");
        let left = graph.parse("bind(a,a)").unwrap();
        let right = graph.parse("bind(b,a)").unwrap();
        graph.begin_proof_trace();
        assert!(graph.union_certified(a, b, EqualitySupport::default()));
        graph.record_congruence(left, right);
        assert!(graph.proof_support(left, right).is_some());
        assert!(graph.certified_proof_support(left, right).is_none());
    }

    #[test]
    fn generic_congruence_does_not_certify_an_operator_with_varied_coordinates() {
        let mut graph = Graph::new();
        let varied = graph
            .ops_mut()
            .register(OpDescriptor::new("varied", Arity::Fixed(2)))
            .unwrap();
        graph.ops_mut().set_attr(varied, VaryingArguments(&[1]));
        let a = graph.sym("a");
        let b = graph.sym("b");
        let left = graph.parse("varied(a,a)").unwrap();
        let right = graph.parse("varied(b,a)").unwrap();
        graph.begin_proof_trace();
        assert!(graph.union_certified(a, b, EqualitySupport::default()));
        graph.record_congruence(left, right);
        assert!(graph.proof_support(left, right).is_some());
        assert!(graph.certified_proof_support(left, right).is_none());
    }
}
