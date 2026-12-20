//! Support-minimal replay of a commutative congruence.
//!
//! Give each operand v signed demand b(v) = #left(v) - #right(v).
//! For a proposed support S, open exactly those earlier undirected edges
//! with a replayable justification contained in S. A pairing exists iff
//! every connected component C has sum_{v in C} b(v) = 0. Necessity follows
//! by conservation. Sufficiency follows by pairing occurrences arbitrarily
//! inside each balanced component and composing its paths.
//!
//! If C is unbalanced, every feasible extension of S must enable an edge
//! across its cut. Branch only on inclusion-minimal extensions enabling
//! such an edge. A balanced component can still serve as a transit vertex
//! in a later extension. No permutation table or all-pairs paths are built.

use std::collections::BTreeMap;
use std::sync::Arc;

use super::EqualitySupport;
use super::FastMap;
use super::Frontier;
use super::NodeId;
use super::Replay;

struct Problem {
    balance: BTreeMap<NodeId, i64>,
    before: usize,
    depth: usize,
    // These labels are local to one historical prefix, admissibility
    // predicate, replay level and depth. Never share them between queries.
    labels: FastMap<usize, Frontier>,
}

// Unlike the public cost, rank counts the two real-input sets separately.
// It therefore grows strictly under proper inclusion of supports.
fn rank(s: &EqualitySupport) -> usize {
    s.premises
        .uses()
        .len()
        .saturating_add(s.premises.domain_uses().len())
        .saturating_add(s.premises.required_real_inputs().len())
        .saturating_add(s.real_inputs.len())
}

struct State {
    support: Arc<EqualitySupport>,
    // Every demand strictly before this one lies in a component already
    // known to balance. Extensions can only merge such components. A new
    // imbalance must therefore contain a vertex from the remaining suffix.
    resume: NodeId,
}

enum Step {
    Balanced,
    Extend(NodeId, Frontier),
}

impl Problem {
    fn separate(
        &mut self,
        replay: &mut Replay<'_>,
        state: &State,
    ) -> Option<Step> {
        let support = &state.support;
        let trace = replay.trace;
        let mut component = FastMap::default();
        let mut pending = Vec::new();
        let mut boundary = Vec::new();
        for (&seed, _) in self.balance.range(state.resume..) {
            if component.contains_key(&seed) {
                continue;
            }
            component.insert(seed, seed);
            pending.push(seed);
            boundary.clear();
            let mut net = 0_i64;
            while let Some(node) = pending.pop() {
                replay.spend(1)?;
                net = net.checked_add(self.balance.get(&node).copied().unwrap_or(0))?;
                for &index in trace
                    .adjacent
                    .get(&node)
                    .into_iter()
                    .flatten()
                    .take_while(|&&i| i < self.before)
                {
                    replay.spend(1)?;
                    let edge = trace.edges.get(index)?;
                    let other = if node == edge.left {
                        edge.right
                    } else {
                        edge.left
                    };
                    if component.get(&other) == Some(&seed) {
                        continue;
                    }
                    let choices = match self.labels.entry(index) {
                        | std::collections::hash_map::Entry::Occupied(entry) => entry.into_mut(),
                        | std::collections::hash_map::Entry::Vacant(entry) => {
                            entry.insert(replay.support(index, self.depth.checked_sub(1)?)?)
                        },
                    };
                    replay.spend(choices.len())?;
                    if choices.iter().any(|label| label.subsumes(support)) {
                        // Only enabled edges can add vertices. A previously
                        // closed component cannot have an enabled exit.
                        component.insert(other, seed);
                        pending.push(other);
                    } else if !choices.is_empty() {
                        boundary.push((other, index));
                    }
                }
            }
            if net == 0 {
                continue;
            }
            let mut extensions = Frontier::new();
            for &(other, index) in &boundary {
                // A disabled chord may have become internal by the end
                // of the walk. Keep edges into earlier balanced components.
                if component.get(&other) == Some(&seed) {
                    continue;
                }
                for label in self.labels.get(&index)? {
                    let joined = EqualitySupport::join(support, label);
                    if (replay.admissible)(&joined) {
                        replay.insert(&mut extensions, &joined)?;
                    }
                }
            }
            // An empty cut certifies infeasibility for every extension.
            return Some(Step::Extend(seed, extensions));
        }
        Some(Step::Balanced)
    }
}

impl Replay<'_> {
    pub(super) fn multiset(
        &mut self,
        operands: &[(NodeId, NodeId)],
        before: usize,
        depth: usize,
    ) -> Option<Frontier> {
        self.spend(operands.len())?;
        let mut balance = BTreeMap::new();
        for &(left, right) in operands {
            let value = balance.entry(left).or_insert(0_i64);
            *value = value.checked_add(1)?;
            let value = balance.entry(right).or_insert(0_i64);
            *value = value.checked_sub(1)?;
        }
        balance.retain(|_, count| *count != 0);
        if depth == 0 && !balance.is_empty() {
            return Some(Vec::new());
        }
        let mut problem = Problem {
            balance,
            before,
            depth,
            labels: FastMap::default(),
        };
        let mut open = vec![State {
            support: Arc::new(EqualitySupport::default()),
            resume: NodeId::from_raw(0),
        }];
        let mut answers = Frontier::new();
        while !open.is_empty() {
            self.spend(open.len().saturating_add(answers.len()))?;
            let (index, _) = open
                .iter()
                .enumerate()
                .min_by_key(|(_, s)| rank(&s.support))?;
            let state = open.swap_remove(index);
            if answers.iter().any(|s| s.subsumes(&state.support)) {
                continue;
            }
            match problem.separate(self, &state)? {
                | Step::Balanced => {
                    self.insert(&mut answers, &state.support)?;
                },
                | Step::Extend(resume, extensions) => {
                    // A smaller pending state covers all feasible extensions
                    // of a larger one. After removal this is true only of a
                    // solved state. Each transition increases rank, so the
                    // same state can never be expanded a second time.
                    for next in extensions {
                        self.spend(open.len().saturating_add(1))?;
                        if !open.iter().any(|old| old.support.subsumes(&next)) {
                            open.retain(|old| !next.subsumes(&old.support));
                            open.push(State {
                                support: next,
                                resume,
                            });
                        }
                    }
                },
            }
        }
        Some(answers)
    }
}

#[cfg(test)]
mod tests {
    use super::super::Justification;
    use super::super::Level;
    use super::super::MAX_REPLAY_STEPS;
    use super::super::ProofTrace;
    use super::super::Proposed;
    use super::*;

    fn support(mask: u32) -> EqualitySupport {
        let mut result = EqualitySupport::default();
        for (i, name) in ["a", "b", "c", "d"].iter().enumerate() {
            if mask & (1 << i) != 0 {
                result.real_inputs.insert(Arc::from(*name));
            }
        }
        result
    }

    fn trace(edges: &[(u32, u32, u32)]) -> ProofTrace {
        let mut trace = ProofTrace::default();
        for &(a, b, mask) in edges {
            trace.add(
                NodeId::from_raw(a),
                NodeId::from_raw(b),
                Justification::Checked(Proposed {
                    support: support(mask),
                    level: Level::Certified,
                    judgment: None,
                }),
            );
        }
        trace
    }

    fn replay(trace: &ProofTrace) -> Replay<'_> {
        Replay {
            trace,
            minimum: Level::Certified,
            admissible: &|_| true,
            fuel: MAX_REPLAY_STEPS,
            memo: FastMap::default(),
        }
    }

    #[test]
    fn inclusion_frontier_matches_exhaustive_bijections() {
        // Four independent requirements, overlapping labels, a transit
        // vertex, a cycle and parallel edges. Compare against all six
        // permutations of the right-hand occurrences, including repeats.
        let edges = [
            (0, 3, 1),
            (0, 4, 2),
            (1, 3, 2),
            (1, 4, 1),
            (2, 5, 4),
            (0, 5, 8),
            (2, 4, 9),
            (0, 3, 6),
            (1, 5, 0),
        ];
        let trace = trace(&edges);
        for left in [[0, 1, 2], [0, 0, 1], [1, 2, 1], [2, 2, 2]] {
            for right in [[3, 4, 5], [4, 3, 4], [3, 3, 3], [2, 4, 5]] {
                let pairs = left
                    .into_iter()
                    .zip(right)
                    .map(|(a, b)| (NodeId::from_raw(a), NodeId::from_raw(b)))
                    .collect::<Vec<_>>();
                let actual = replay(&trace).multiset(&pairs, edges.len(), 8).unwrap();
                let mut expected = Vec::new();
                for mask in 0..16 {
                    let mut reachable = [1_u32, 2, 4, 8, 16, 32];
                    for (a, b, label) in edges {
                        if mask & label == label {
                            reachable[a as usize] |= 1 << b;
                            reachable[b as usize] |= 1 << a;
                        }
                    }
                    for k in 0..6 {
                        for i in 0..6 {
                            if reachable[i] & (1 << k) != 0 {
                                reachable[i] |= reachable[k];
                            }
                        }
                    }
                    let matched = [
                        [0, 1, 2],
                        [0, 2, 1],
                        [1, 0, 2],
                        [1, 2, 0],
                        [2, 0, 1],
                        [2, 1, 0],
                    ]
                    .iter()
                    .any(|perm| {
                        (0..3).all(|i| reachable[left[i] as usize] & (1 << right[perm[i]]) != 0)
                    });
                    if matched && !expected.iter().any(|&old| mask & old == old) {
                        expected.push(mask);
                    }
                }
                assert_eq!(expected.len(), actual.len(), "{pairs:?}");
                for mask in expected {
                    assert!(
                        actual.iter().any(|s| **s == support(mask)),
                        "{pairs:?} {mask}"
                    );
                }
            }
        }
    }

    #[test]
    fn balanced_components_can_deliver_flow_between_other_operands() {
        // The empty proof initially balances 0 and 1. The proof of 2=3
        // still needs to pass through that entire component.
        let trace = trace(&[(0, 1, 0), (0, 2, 1), (1, 3, 2), (2, 3, 0)]);
        let n = NodeId::from_raw;
        let pairs = [(n(0), n(1)), (n(2), n(3))];
        let mut replay = replay(&trace);
        assert!(replay.multiset(&pairs, 2, 4).unwrap().is_empty());
        assert_eq!(*replay.multiset(&pairs, 3, 4).unwrap()[0], support(3));
        assert_eq!(*replay.multiset(&pairs, 4, 4).unwrap()[0], support(0));
        assert!(replay.multiset(&pairs, 4, 0).unwrap().is_empty());
        replay.fuel = 1;
        assert!(replay.multiset(&pairs, 4, 4).is_none());
    }
}
