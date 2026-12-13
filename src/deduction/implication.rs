//! Goal-directed traversal of the finite graph of ground implications.
//! Breadth-first layers are immutable. Proof attempts for distinct sources
//! in a layer are independent, with ties broken by registration order.

use super::Certificate;
use super::Context;
use super::CustomPredicateImplication;
use super::Predicate;
use super::Proof;
use super::ProofSupport;
use super::decision_cache::route;
use crate::kernels::par;
use std::collections::BTreeMap;

impl Context {
    pub(super) fn prove_via_implications(
        &self,
        goal: &Predicate,
    ) -> Option<Certificate> {
        let edges = &self.axioms.implications;
        if edges.is_empty() {
            return None;
        }
        // Each discovered vertex stores one shortest outgoing edge and
        // the previously discovered vertex it reaches. Cycles cannot be
        // their own proof, nor can they force an arbitrary depth cutoff.
        let mut vertices = vec![(goal, None::<(usize, usize)>)];
        let mut reverse = BTreeMap::<u64, Vec<usize>>::new();
        for (i, edge) in edges.iter().enumerate() {
            reverse.entry(route(&edge.conclusion)).or_default().push(i);
        }
        let mut visited = BTreeMap::from([(route(goal), vec![goal])]);
        let mut first = 0;
        while first < vertices.len() {
            if crate::cancellation::is_cancelled() {
                return None;
            }
            let end = vertices.len();
            let mut candidates = Vec::new();
            for parent in first..end {
                let (conclusion, _) = *vertices.get(parent)?;
                for &id in reverse.get(&route(conclusion)).into_iter().flatten() {
                    if &edges.get(id)?.conclusion == conclusion {
                        candidates.push((id, parent));
                    }
                }
            }
            candidates.sort_unstable();
            for (id, parent) in candidates {
                let premise = &edges.get(id)?.premise;
                let bucket = visited.entry(route(premise)).or_default();
                if !bucket.contains(&premise) {
                    bucket.push(premise);
                    vertices.push((premise, Some((id, parent))));
                }
            }
            let layer = vertices.get(end..)?;
            let decisions = par::map_slice(layer, 4, |(premise, _)| self.prove_predicate(premise));
            if let Some((offset, base)) = decisions
                .into_iter()
                .enumerate()
                .find_map(|(i, p)| p.map(|c| (i, c)))
            {
                let mut rules = Vec::new();
                let mut index = end.checked_add(offset)?;
                while let Some((id, parent)) = vertices.get(index)?.1 {
                    rules.push(edges.get(id)?.clone());
                    index = parent;
                }
                let candidate = Certificate(Proof::Implications {
                    rules,
                    base: Box::new(base),
                });
                return self.check_predicate(goal, &candidate).then_some(candidate);
            }
            first = end;
        }
        None
    }

    pub(super) fn replay_implications(
        &self,
        goal: &Predicate,
        rules: &[CustomPredicateImplication],
        base: &Certificate,
    ) -> Option<ProofSupport> {
        let start = &rules.first()?.premise;
        let mut registered = BTreeMap::<&str, Vec<&CustomPredicateImplication>>::new();
        for edge in &self.axioms.implications {
            registered
                .entry(edge.rule_name.as_ref())
                .or_default()
                .push(edge);
        }
        let mut current = start;
        for rule in rules {
            if current != &rule.premise || !registered.get(rule.rule_name.as_ref())?.contains(&rule)
            {
                return None;
            }
            current = &rule.conclusion;
        }
        (current == goal).then_some(())?;
        self.check_predicate_with_support(start, base)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::deduction::Decision;
    use crate::deduction::PremiseOrigin;
    use std::sync::Arc;

    fn atom(i: usize) -> Predicate {
        Predicate::Custom {
            name: Arc::from(format!("P{i}")),
            args: vec![],
        }
    }

    #[test]
    fn reverse_layers_require_a_live_root_and_replay_each_registered_edge() {
        let mut ctx = Context::default();
        for i in (0_usize..12).rev() {
            ctx = ctx.with_implication(CustomPredicateImplication {
                rule_name: Arc::from(format!("r{i}")),
                premise: atom(i),
                conclusion: atom(i.saturating_add(1)),
            });
        }
        ctx = ctx.with_implication(CustomPredicateImplication {
            rule_name: Arc::from("cycle"),
            premise: atom(12),
            conclusion: atom(0),
        });
        assert!(matches!(ctx.decide_predicate(&atom(12)), Decision::Unknown));
        let origin = PremiseOrigin::Lexical(3);
        let scoped = ctx.clone().assuming_predicate_from(atom(0), origin);
        let Decision::Proven(proof) = scoped.decide_predicate(&atom(12)) else {
            panic!("missing implication chain")
        };
        let support = scoped
            .check_predicate_with_support(&atom(12), &proof)
            .unwrap();
        assert_eq!(
            support.uses().first().map(super::super::PremiseUse::origin),
            Some(origin)
        );
        assert!(!scoped.check_predicate(&atom(11), &proof));
        assert!(!ctx.check_predicate(&atom(12), &proof));
        assert!(
            !Context::default()
                .assuming_predicate(atom(0))
                .check_predicate(&atom(12), &proof)
        );
    }
}
