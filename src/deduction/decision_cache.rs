//! Request-local, bounded decision memoization. Shard selection is only a
//! routing hint. A hit always requires equality of the complete predicate.

use super::Decision;
use super::Predicate;
use std::collections::VecDeque;
use std::hash::DefaultHasher;
use std::hash::Hash;
use std::hash::Hasher;
use std::sync::Arc;
use std::sync::OnceLock;
use std::sync::RwLock;

const SHARDS: usize = 8;
const PER_SHARD: usize = 128 / SHARDS;
type Bucket = RwLock<VecDeque<(Predicate, Arc<Decision>)>>;

// Bounded sampling avoids walking an entire propositional DAG on a miss.
// The same routing key indexes ground implications, also with exact replay.
pub(super) fn route(predicate: &Predicate) -> u64 {
    let mut hash = DefaultHasher::new();
    let mut head = predicate;
    for _ in 0..8 {
        std::mem::discriminant(head).hash(&mut hash);
        match head {
            | Predicate::And(a, b) | Predicate::Or(a, b) => {
                std::mem::discriminant(b.as_ref()).hash(&mut hash);
                head = a;
                continue;
            },
            | Predicate::Not(p) => {
                head = p;
                continue;
            },
            | Predicate::Custom { name, args } => {
                name.hash(&mut hash);
                args.hash(&mut hash);
            },
            | Predicate::Truth(value) => value.hash(&mut hash),
            | Predicate::Analytic(p) => {
                std::mem::discriminant(p).hash(&mut hash);
                p.function().hash(&mut hash);
            },
            | Predicate::Domain(p) => {
                std::mem::discriminant(p).hash(&mut hash);
                p.symbol().hash(&mut hash);
            },
            | Predicate::Comparison(c) => {
                std::mem::discriminant(&c.relation).hash(&mut hash);
                c.form.coefficients.len().hash(&mut hash);
                c.form.constant.hash(&mut hash);
                if let Some((super::Atom::Symbol(name), _)) = c.form.coefficients.first_key_value()
                {
                    name.hash(&mut hash);
                }
            },
        }
        break;
    }
    hash.finish()
}

#[derive(Debug, Default)]
pub(super) struct DecisionCache(OnceLock<Box<[Bucket; SHARDS]>>);

impl Clone for DecisionCache {
    fn clone(&self) -> Self {
        Self::default()
    }
}

impl PartialEq for DecisionCache {
    fn eq(
        &self,
        _other: &Self,
    ) -> bool {
        true
    }
}

impl Eq for DecisionCache {}

impl DecisionCache {
    pub(super) fn get(
        &self,
        key: &Predicate,
    ) -> Option<Decision> {
        let bucket = self.0.get()?.get((route(key) as usize) % SHARDS)?;
        let shared = bucket
            .read()
            .ok()?
            .iter()
            .rev()
            .find_map(|(k, v)| (k == key).then(|| Arc::clone(v)))?;
        // Cloning a proof may involve large coefficient vectors. Keep it
        // outside the read lock, as with disposal of an evicted proof.
        Some(Arc::unwrap_or_clone(shared))
    }

    pub(super) fn insert(
        &self,
        key: Predicate,
        value: Decision,
    ) {
        if crate::cancellation::is_cancelled() {
            return;
        }
        let shards = self
            .0
            .get_or_init(|| Box::new(std::array::from_fn(|_| Bucket::default())));
        let Some(bucket) = shards.get((route(&key) as usize) % SHARDS) else {
            return;
        };
        let value = Arc::new(value);
        let Ok(mut guard) = bucket.write() else {
            return;
        };
        if guard.iter().any(|(k, _)| k == &key) {
            return;
        }
        let evicted = (guard.len() >= PER_SHARD).then(|| guard.pop_front());
        guard.push_back((key, value));
        drop(guard);
        drop(evicted);
    }

    pub(super) fn clear(&mut self) {
        drop(self.0.take());
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::deduction::AnalyticPredicate;
    use crate::deduction::Comparison;
    use crate::deduction::Context;
    use crate::deduction::RealForm;
    use crate::deduction::Relation;

    #[test]
    fn strengthening_and_projecting_a_scope_drop_stale_decisions() {
        let f = Predicate::Analytic(AnalyticPredicate::C1Binary("f".into()));
        let context = Context::default();
        assert!(matches!(context.decide_predicate(&f), Decision::Unknown));
        let mut context = context.with_c1_binary("f");
        assert!(matches!(context.decide_predicate(&f), Decision::Proven(_)));
        let x = RealForm::symbol("x");
        let p = Predicate::Comparison(Comparison::new(x, Relation::Gt, &RealForm::default()));
        let guard = p.and(f);
        context = context.assuming_predicate(guard.clone());
        assert!(matches!(
            context.decide_predicate(&guard),
            Decision::Proven(_)
        ));
        context.remove_point_facts(None);
        assert!(matches!(
            context.decide_predicate(&guard),
            Decision::Unknown
        ));
    }
}
