//! Dependency slices for chosen concrete equalities.
//!
//! An equality can join a scoped e-class without a trace. Such a merge is
//! usable by ordinary search but cannot justify dropping any premises from
//! an escaping result. A recorded congruence requires concrete child
//! equalities that existed before that congruence was asserted.
//! For theorem applications, only independently certified edges and
//! their structural, non-binding congruence may prove a child equality.

mod multiset;
mod projection;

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
type JustificationId = u32;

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

    fn subsumes(
        &self,
        other: &Self,
    ) -> bool {
        self.real_inputs.is_subset(&other.real_inputs)
            && self
                .premises
                .required_real_inputs()
                .is_subset(other.premises.required_real_inputs())
            && self
                .premises
                .uses()
                .iter()
                .all(|u| other.premises.uses().contains(u))
            && self
                .premises
                .domain_uses()
                .iter()
                .all(|u| other.premises.domain_uses().contains(u))
    }

    fn join(
        left: &Arc<Self>,
        right: &Arc<Self>,
    ) -> Arc<Self> {
        if right.subsumes(left) {
            return Arc::clone(left);
        }
        if left.subsumes(right) {
            return Arc::clone(right);
        }
        let mut result = left.as_ref().clone();
        result.extend(right.as_ref().clone());
        Arc::new(result)
    }

    fn cost(&self) -> usize {
        self.premises
            .uses()
            .len()
            .saturating_add(self.premises.domain_uses().len())
            .saturating_add(
                self.real_inputs
                    .union(self.premises.required_real_inputs())
                    .count(),
            )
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
        // Only a genuinely commutative, non-binding operator can
        // discharge its obligations by balancing multiplicities.
        permutable: bool,
        level: Level,
    },
}

#[derive(Clone, Debug)]
struct Edge {
    left: NodeId,
    right: NodeId,
    reason: JustificationId,
}

type CongruenceKey = (u8, bool, Vec<(NodeId, NodeId)>);

/// A persistent, deduplicated justification DAG on e-graph merges, owned by a
/// single request's premise scope.
#[derive(Clone, Debug, Default)]
pub(super) struct ProofTrace {
    projection: projection::Projection,
    justifications: Vec<Justification>,
    congruence_dedup: FastMap<CongruenceKey, JustificationId>,
    judgment_dedup: FastMap<(u8, JudgmentId), JustificationId>,
    edge_dedup: FastMap<(NodeId, NodeId, JustificationId), usize>,
    edges: Vec<Edge>,
    adjacent: FastMap<NodeId, Vec<usize>>,
    proposed: FastMap<(NodeId, NodeId), Vec<Proposed>>,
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
                // Judgment ids cross plugin boundaries. Reusing an id must
                // never substitute another proof's lexical dependencies.
                if let Some(&existing) = self.judgment_dedup.get(&key)
                    && let (Some(Justification::Checked(old)), Justification::Checked(new)) =
                        (self.justifications.get(existing as usize), &reason)
                    && old.support == new.support
                {
                    return existing;
                }
                let id = super::id::to_u32(self.justifications.len());
                self.judgment_dedup.insert(key, id);
                self.justifications.push(reason);
                id
            },
            | Justification::Congruence {
                operands,
                permutable,
                level,
            } => {
                let lvl = match level {
                    | Level::RuleApplication => 0,
                    | Level::Certified => 1,
                };
                let key = (lvl, *permutable, operands.clone());
                if let Some(&existing) = self.congruence_dedup.get(&key) {
                    return existing;
                }
                let id = super::id::to_u32(self.justifications.len());
                self.congruence_dedup.insert(key, id);
                self.justifications.push(reason);
                id
            },
            | Justification::Checked(_) => {
                let id = super::id::to_u32(self.justifications.len());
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
        admissible: &dyn Fn(&EqualitySupport) -> bool,
    ) -> Option<EqualitySupport> {
        let mut replay = Replay {
            trace: self,
            minimum,
            admissible,
            fuel: MAX_REPLAY_STEPS,
            memo: FastMap::default(),
        };
        let result = replay.paths(left, right, self.edges.len(), 64, true)?;
        result.into_iter().next().map(Arc::unwrap_or_clone)
    }
}

// Sum = union followed by removal of supersets. Product = pairwise set
// union followed by the same minimisation. Subset is a congruence for
// pruning: A ⊆ B implies A ∪ C ⊆ B ∪ C for *any* continuation C. A scalar
// shortest path does not have this property when premises can be reused.
type Frontier = Vec<Arc<EqualitySupport>>;
type ReplayKey = (NodeId, NodeId, usize, usize);

struct Replay<'a> {
    trace: &'a ProofTrace,
    minimum: Level,
    // Downward closed in support inclusion, fixed for the entire query.
    admissible: &'a dyn Fn(&EqualitySupport) -> bool,
    fuel: usize,
    memo: FastMap<ReplayKey, Frontier>,
}

impl Replay<'_> {
    fn spend(
        &mut self,
        work: usize,
    ) -> Option<()> {
        self.fuel = self.fuel.checked_sub(work)?;
        (!crate::cancellation::is_cancelled()).then_some(())
    }

    fn insert(
        &mut self,
        labels: &mut Frontier,
        candidate: &Arc<EqualitySupport>,
    ) -> Option<bool> {
        self.spend(labels.len().saturating_add(1))?;
        if labels.iter().any(|old| old.subsumes(candidate)) {
            return Some(false);
        }
        labels.retain(|old| !candidate.subsumes(old));
        labels.push(Arc::clone(candidate));
        Some(true)
    }

    // Only the outer query may stop at the cheapest settled label.
    // A subquery of a congruence must supply *all* incomparable supports,
    // because a sibling may already require one of them.
    fn paths(
        &mut self,
        from: NodeId,
        to: NodeId,
        before: usize,
        depth: usize,
        first_only: bool,
    ) -> Option<Frontier> {
        let unit = Arc::new(EqualitySupport::default());
        if from == to {
            return Some(vec![unit]);
        }
        if depth == 0 {
            return Some(Vec::new());
        }
        let key = (from.min(to), from.max(to), before, depth);
        if let Some(known) = self.memo.get(&key) {
            return Some(known.clone());
        }
        let trace = self.trace;
        let mut pending = BinaryHeap::from([Reverse((0, from, 0_usize))]);
        let mut arena = vec![Arc::clone(&unit)];
        let mut best = FastMap::default();
        best.insert(from, vec![unit]);
        while let Some(Reverse((cost, node, id))) = pending.pop() {
            self.spend(1)?;
            let support = Arc::clone(arena.get(id)?);
            if !best.get(&node)?.iter().any(|s| Arc::ptr_eq(s, &support)) {
                continue;
            }
            if node == to {
                // An empty set dominates every other label at this target.
                // Cache it even on the early exit for shared child DAGs.
                if !first_only && cost == 0 {
                    self.memo.insert(key, vec![Arc::clone(&support)]);
                }
                if first_only || cost == 0 {
                    return Some(vec![support]);
                }
                continue;
            }
            if best
                .get(&to)
                .is_some_and(|end| end.iter().any(|s| s.subsumes(&support)))
            {
                continue;
            }
            for &index in trace
                .adjacent
                .get(&node)
                .into_iter()
                .flatten()
                .take_while(|&&i| i < before)
            {
                self.spend(1)?;
                let edge = trace.edges.get(index)?;
                let next = if node == edge.left {
                    edge.right
                } else {
                    edge.left
                };
                let labels = best.entry(next).or_default();
                if labels.iter().any(|s| s.subsumes(&support)) {
                    continue;
                }
                for added in self.support(index, depth.checked_sub(1)?)? {
                    let candidate = EqualitySupport::join(&support, &added);
                    if (self.admissible)(&candidate) && self.insert(labels, &candidate)? {
                        pending.push(Reverse((candidate.cost(), next, arena.len())));
                        arena.push(candidate);
                    }
                }
            }
        }
        let result = best.remove(&to).unwrap_or_default();
        if !first_only {
            self.memo.insert(key, result.clone());
        }
        Some(result)
    }

    fn support(
        &mut self,
        edge: usize,
        depth: usize,
    ) -> Option<Frontier> {
        let trace = self.trace;
        let reason_id = trace.edges.get(edge)?.reason;
        match trace.justifications.get(reason_id as usize)? {
            | Justification::Checked(step)
                if step.level >= self.minimum && (self.admissible)(&step.support) =>
            {
                Some(vec![Arc::new(step.support.clone())])
            },
            | Justification::Congruence {
                operands,
                permutable,
                level,
            } if *level >= self.minimum => {
                if *permutable {
                    return self.multiset(operands, edge, depth);
                }
                let mut product = vec![Arc::new(EqualitySupport::default())];
                for &(left, right) in operands {
                    let choices = self.paths(left, right, edge, depth, false)?;
                    let mut joined = Frontier::new();
                    for a in &product {
                        for b in &choices {
                            let candidate = EqualitySupport::join(a, b);
                            self.insert(&mut joined, &candidate)?;
                        }
                    }
                    if joined.is_empty() {
                        return Some(joined);
                    }
                    product = joined;
                }
                Some(product)
            },
            | _ => Some(Vec::new()),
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
            .explain(left, right, Level::RuleApplication, &|_| true)
    }

    /// Replay an equality without relying on legacy rule assertions.
    pub(crate) fn certified_proof_support(
        &self,
        left: NodeId,
        right: NodeId,
    ) -> Option<EqualitySupport> {
        self.certified_support_where(left, right, &|_| true)
    }

    /// The admissibility filter must be downward closed under inclusion.
    pub(super) fn certified_support_where(
        &self,
        left: NodeId,
        right: NodeId,
        admissible: &dyn Fn(&EqualitySupport) -> bool,
    ) -> Option<EqualitySupport> {
        self.proof_trace
            .as_ref()?
            .explain(left, right, Level::Certified, admissible)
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

    /// A tactic has been replayed. Only the scheduler commits the edge.
    pub(crate) fn propose_judgment(
        &mut self,
        left: NodeId,
        right: NodeId,
        judgment: JudgmentId,
        support: EqualitySupport,
    ) {
        self.stage_step(
            left,
            right,
            Proposed {
                support,
                level: Level::Certified,
                judgment: Some(judgment),
            },
        );
    }

    /// Unions `left` and `right` justified by a unified [`JudgmentId`].
    #[cfg(test)]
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
        if flags.has(OpFlags::DEFER_BRANCHES) && left_children.first() != right_children.first() {
            // Frozen selectors must agree as concrete syntax, including
            // when the remaining children can be permuted.
            return;
        }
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
            let key = |node: &NodeId| {
                let projected = self.proof_trace.as_ref().map(|t| t.projection.root(*node));
                (self.find(*node), projected, *node)
            };
            let first = usize::from(flags.has(OpFlags::DEFER_BRANCHES)).min(left_children.len());
            left_children[first..].sort_unstable_by_key(key);
            right_children[first..].sort_unstable_by_key(key);
        }
        let children = left_children
            .into_iter()
            .zip(right_children)
            .filter(|(a, b)| a != b)
            .collect::<Vec<_>>();
        // Distinct ordinary classes force the pairing. Sorting above makes
        // repeated classes consecutive. The coarse partition only selects
        // an algorithm and is never evidence for a particular edge.
        let permutable = level == Level::Certified
            && flags.has(OpFlags::COMMUTATIVE)
            && children.len() > 1
            && (children
                .windows(2)
                .any(|pair| self.find(pair[0].0) == self.find(pair[1].0))
                || children.iter().any(|&(a, b)| self.find(a) != self.find(b)));
        if let Some(trace) = &mut self.proof_trace {
            trace.add(
                left,
                right,
                Justification::Congruence {
                    operands: children,
                    permutable,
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
            // Keep the Pareto frontier in proof level × premise inclusion.
            // A smaller ordinary proof must not displace a certified one.
            let choices = trace.proposed.entry((left, right)).or_default();
            if choices
                .iter()
                .any(|old| old.level >= step.level && old.support.subsumes(&step.support))
            {
                return;
            }
            choices.retain(|old| old.level > step.level || !step.support.subsumes(&old.support));
            choices.push(step);
        }
    }

    pub(super) fn commit_proposed_equality(
        &mut self,
        left: NodeId,
        right: NodeId,
    ) -> bool {
        if let Some(steps) = self
            .proof_trace
            .as_mut()
            .and_then(|trace| trace.proposed.remove(&(left, right)))
        {
            for step in steps {
                self.record_step(left, right, step);
            }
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

    fn needs(inputs: &[&str]) -> EqualitySupport {
        EqualitySupport {
            real_inputs: inputs.iter().copied().map(Arc::from).collect(),
            ..EqualitySupport::default()
        }
    }

    #[test]
    fn overlapping_premises_require_incomparable_prefixes() {
        let mut graph = Graph::new();
        let [a, b, c] = ["a", "b", "c"].map(|n| graph.sym(n));
        graph.begin_proof_trace();
        graph.union_certified(a, b, needs(&["x"]));
        graph.union_certified(a, b, needs(&["y", "z"]));
        graph.union_certified(b, c, needs(&["y", "z"]));
        assert_eq!(
            graph.certified_proof_support(a, c),
            Some(needs(&["y", "z"]))
        );
        assert_eq!(
            graph.certified_proof_support(c, a),
            Some(needs(&["y", "z"]))
        );
    }

    #[test]
    fn congruence_optimises_shared_premises_across_children_at_the_edge_epoch() {
        let mut graph = Graph::new();
        let [a, b, c, d] = ["a", "b", "c", "d"].map(|n| graph.sym(n));
        let left = graph.parse("pair(a,c)").unwrap();
        let right = graph.parse("pair(b,d)").unwrap();
        graph.begin_proof_trace();
        graph.union_certified(a, b, needs(&["x"]));
        graph.union_certified(a, b, needs(&["y", "z"]));
        graph.union_certified(c, d, needs(&["y", "z"]));
        graph.record_congruence(left, right);
        graph.union_certified(a, b, EqualitySupport::default());
        graph.union_certified(c, d, EqualitySupport::default());
        assert_eq!(
            graph.certified_proof_support(left, right),
            Some(needs(&["y", "z"]))
        );
        graph.record_congruence(left, right);
        assert_eq!(
            graph.certified_proof_support(left, right),
            Some(EqualitySupport::default())
        );
    }

    #[test]
    fn staged_reasons_keep_incomparable_and_stronger_proof_levels() {
        let mut graph = Graph::new();
        let [a, b, c] = ["a", "b", "c"].map(|n| graph.sym(n));
        graph.begin_proof_trace();
        graph.propose_proof(a, b, EqualitySupport::default());
        graph.propose_judgment(a, b, 11, needs(&["x"]));
        graph.propose_judgment(a, b, 12, needs(&["y", "z"]));
        assert!(graph.commit_proposed_equality(a, b));
        graph.union_certified(b, c, needs(&["y", "z"]));
        assert_eq!(graph.proof_support(a, b), Some(EqualitySupport::default()));
        assert_eq!(
            graph.certified_proof_support(a, c),
            Some(needs(&["y", "z"]))
        );
    }

    #[test]
    fn only_a_commutative_parent_can_exchange_operands_under_a_guard() {
        let mut graph = Graph::new();
        let [a, b, c, d] = ["a", "b", "c", "d"].map(|n| graph.sym(n));
        let sum = graph.node(crate::graph::op::core::ADD, &[a, b]);
        let other = graph.node(crate::graph::op::core::ADD, &[c, d]);
        let pair = graph
            .ops_mut()
            .register(OpDescriptor::new("ordered_pair", Arity::Fixed(2)))
            .unwrap();
        let ordered = graph.node(pair, &[a, b]);
        let opposite = graph.node(pair, &[c, d]);
        graph.begin_proof_trace();
        graph.union_certified(a, c, needs(&["axis"]));
        graph.union_certified(b, d, needs(&["axis"]));
        graph.union_certified(a, d, needs(&["free"]));
        graph.union_certified(b, c, needs(&["free"]));
        graph.record_congruence(sum, other);
        graph.record_congruence(ordered, opposite);
        let uniform = |s: &EqualitySupport| !s.real_inputs.contains("axis");
        assert_eq!(
            graph.certified_support_where(sum, other, &uniform),
            Some(needs(&["free"]))
        );
        assert_eq!(
            graph.certified_support_where(ordered, opposite, &uniform),
            None
        );
        // A later pair of unconditional proofs cannot retroactively
        // strengthen this particular congruence.
        graph.union_certified(a, d, EqualitySupport::default());
        graph.union_certified(b, c, EqualitySupport::default());
        assert_eq!(
            graph.certified_support_where(sum, other, &uniform),
            Some(needs(&["free"]))
        );
    }

    #[test]
    fn reusing_a_judgment_id_cannot_erase_dependencies() {
        let mut graph = Graph::new();
        let [a, b, c] = ["a", "b", "c"].map(|n| graph.sym(n));
        graph.begin_proof_trace();
        graph.union_certified_judgment(a, b, 7, needs(&["x"]));
        graph.union_certified_judgment(b, c, 7, needs(&["z"]));
        assert_eq!(
            graph.certified_proof_support(a, c),
            Some(needs(&["x", "z"]))
        );
    }
}
