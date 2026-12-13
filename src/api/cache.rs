//! # The compute cache
//!
//! A [`Session`](crate::api::Session) remembers what it has already computed,
//! at two granularities.
//!
//! * **Answers** (request level, on by default). The store is hash-consed, so
//!   a request *is* its store node: the same term built twice is the same
//!   [`NodeId`]. An answer is keyed by that node, the template it ran on, the
//!   template generation and a canonical fingerprint of every [`Config`]
//!   field that can change the result (target, bindings, assumptions,
//!   dimension assumptions and mode, base dimensions, the budget). A hit
//!   returns a value identical to the one a fresh run would produce, report
//!   included, so enabling the cache never changes an answer. Runs that hit
//!   the wall-clock limit ([`Stop::Time`]) are not stored: their outcome
//!   depends on the machine, not on the request.
//! * **Lemmas** (sub-term level, opt-in). After a run, every *heavy*
//!   sub-request of the original term (an `integral`, a `diff`, a `solve`, …)
//!   whose class reached a closed form is recorded as the proven identity
//!   `heavy = closed`. A later request that contains the same heavy sub-term
//!   under the same context starts with that equality already asserted, so
//!   `diff(integral(f, x), x)` after `integral(f, x)` does not integrate
//!   twice. The context of a lemma is the answer fingerprint *without* the
//!   budget: an identity proven under a small budget is still an identity
//!   under a large one. Because a seeded equality can let extraction reach a
//!   different (equal) closed form than a cold run would, lemma reuse is off
//!   by default; turn it on with [`CachePolicy::lemmas`].
//!
//! Both tables are cleared when the session's templates are rebuilt (a
//! plugin or unit is registered, or the policy disables a table), so a stale
//! entry can never be returned. A [`fork`](crate::api::Session::fork) copies
//! the store and therefore the cache; a merge keeps the receiving session's
//! node ids, so its cache stays valid.
//!
//! Capacity is a bound on the number of answers and on the number of lemmas,
//! enforced by LRU (answers) and second-chance clock eviction (lemmas);
//! `capacity = 0` disables storing altogether.

use std::collections::HashMap;
use std::collections::VecDeque;
use std::fmt::Write as _;
use std::sync::OnceLock;
use std::sync::atomic::AtomicU64;
use std::sync::atomic::Ordering;

use crate::api::ComputeError;
use crate::api::Config;
use crate::api::Target;
use crate::graph::DimError;
use crate::graph::Dimension;
use crate::graph::NodeId;
use crate::graph::Report;
use crate::graph::Stop;

/// Which results a [session](crate::api) caches.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct CachePolicy {
    /// Memoise whole answers (exact: a hit equals a fresh run).
    pub answers: bool,
    /// Record and reuse closed forms of heavy sub-requests.
    pub lemmas: bool,
    /// Maximum number of entries in each table.
    pub capacity: usize,
}

impl Default for CachePolicy {
    fn default() -> Self {
        Self {
            answers: true,
            lemmas: false,
            capacity: 4096,
        }
    }
}

impl CachePolicy {
    /// No caching at all.
    #[must_use]
    pub const fn off() -> Self {
        Self {
            answers: false,
            lemmas: false,
            capacity: 0,
        }
    }

    /// Answers and lemmas.
    #[must_use]
    pub const fn full() -> Self {
        Self {
            answers: true,
            lemmas: true,
            capacity: 4096,
        }
    }
}

/// Counters of a session's cache, for tests and profiling.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq)]
pub struct CacheStats {
    /// Requests answered from the answer table.
    pub answer_hits: u64,
    /// Requests that ran the engine.
    pub answer_misses: u64,
    /// Answers currently stored.
    pub answers: usize,
    /// Lemmas currently stored.
    pub lemmas: usize,
    /// Lemma equalities asserted into a job before its run.
    pub lemma_hits: u64,
    /// Entries dropped to respect the capacity.
    pub evictions: u64,
    /// Times the tables were cleared because the templates changed.
    pub invalidations: u64,
}

/// An answer as the store holds it, without the session borrow.
#[derive(Clone, Debug)]
pub struct StoredAnswer {
    pub node: NodeId,
    pub value: Option<f64>,
    pub error: Option<f64>,
    pub reduced: bool,
    pub dimension: Option<Dimension>,
    pub diagnostics: Vec<DimError>,
    pub operator_diagnostics: Vec<crate::kernel::diag::Diag>,
    pub scope_support: Option<crate::graph::EqualitySupport>,
    pub report: Report,
}

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
struct AnswerKey {
    template: usize,
    root: NodeId,
    config: Fingerprint,
}

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
struct LemmaKey {
    template: usize,
    context: Fingerprint,
    heavy: NodeId,
}

#[derive(Debug)]
struct LemmaEntry {
    closed: NodeId,
    stamp: AtomicU64,
}

impl Clone for LemmaEntry {
    fn clone(&self) -> Self {
        Self {
            closed: self.closed,
            stamp: AtomicU64::new(self.stamp.load(Ordering::Relaxed)),
        }
    }
}

#[derive(Debug, Default)]
struct AtomicCounter(AtomicU64);

impl AtomicCounter {
    fn next(&self) -> u64 {
        self.0.fetch_add(1, Ordering::Relaxed).saturating_add(1)
    }
}

impl Clone for AtomicCounter {
    fn clone(&self) -> Self {
        Self(AtomicU64::new(self.0.load(Ordering::Relaxed)))
    }
}

/// The two tables and their counters.
#[derive(Clone, Debug, Default)]
pub struct ComputeCache {
    pub policy: CachePolicy,
    answers: HashMap<AnswerKey, (Result<StoredAnswer, ComputeError>, u64)>,
    answer_order: VecDeque<(AnswerKey, u64)>,
    answer_stamp: u64,
    lemmas: HashMap<LemmaKey, LemmaEntry>,
    lemma_order: VecDeque<(LemmaKey, u64)>,
    lemma_stamp: AtomicCounter,
    stats: CacheStats,
}

/// Shared by all cache entries and lookups for one batch configuration.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(super) struct Fingerprint {
    bytes: [u8; 32],
}

struct Blake3Fmt<'a>(&'a mut blake3::Hasher);

impl std::fmt::Write for Blake3Fmt<'_> {
    fn write_str(
        &mut self,
        s: &str,
    ) -> std::fmt::Result {
        self.0.update(s.as_bytes());
        Ok(())
    }
}

#[allow(clippy::single_call_fn, reason = "factored helper for readability")]
fn compute_fingerprint(
    config: &Config,
    with_budget: bool,
) -> Fingerprint {
    let Config {
        sets: _,
        target,
        bindings,
        assumptions,
        deduction,
        capture_support,
        budget,
        dimension_mode,
        dimension_assumptions,
        dimension_terms,
        base_dimensions,
        bypass_dimensions,
        cancel_token: _,
    } = config;
    let mut hasher = blake3::Hasher::new();
    match target {
        | Target::Symbolic => {
            hasher.update(b"S");
        },
        | Target::Numeric { tolerance } => {
            hasher.update(b"N");
            hasher.update(&tolerance.to_le_bytes());
        },
    }
    hasher.update(&[u8::from(*bypass_dimensions), u8::from(*capture_support)]);
    {
        let mut sink = Blake3Fmt(&mut hasher);
        let _ = write!(sink, "m={dimension_mode:?};");
    }
    // User-supplied names and dimensions can contain separators.
    // Prefix each raw string with its byte length to retain boundaries.
    for (name, value) in bindings {
        hasher.update(b"b");
        hasher.update(&(name.len() as u64).to_le_bytes());
        hasher.update(name.as_bytes());
        hasher.update(&value.to_le_bytes());
    }
    for (name, facts) in assumptions {
        hasher.update(b"a");
        hasher.update(&(name.len() as u64).to_le_bytes());
        hasher.update(name.as_bytes());
        let mut sink = Blake3Fmt(&mut hasher);
        let _ = write!(sink, "{facts:?}");
    }
    if let Some(context) = deduction {
        let encoded = format!("{context:?}");
        hasher.update(b"r");
        hasher.update(&(encoded.len() as u64).to_le_bytes());
        hasher.update(encoded.as_bytes());
    }
    for (name, dim) in dimension_assumptions {
        hasher.update(b"d");
        hasher.update(&(name.len() as u64).to_le_bytes());
        hasher.update(name.as_bytes());
        hasher.update(&(dim.len() as u64).to_le_bytes());
        hasher.update(dim.as_bytes());
    }
    for (name, dim) in dimension_terms {
        hasher.update(b"D");
        hasher.update(&(name.len() as u64).to_le_bytes());
        hasher.update(name.as_bytes());
        let mut sink = Blake3Fmt(&mut hasher);
        let _ = write!(sink, "{dim:?}");
    }
    for name in base_dimensions {
        hasher.update(b"B");
        hasher.update(&(name.len() as u64).to_le_bytes());
        hasher.update(name.as_bytes());
    }
    if with_budget {
        let mut sink = Blake3Fmt(&mut hasher);
        let _ = write!(sink, "u={budget:?};");
    }
    Fingerprint {
        bytes: *hasher.finalize().as_bytes(),
    }
}

/// Encodes every field that can change an answer. Rule sets select the
/// template, which is keyed separately. Lemmas only depend on the context.
pub(super) fn fingerprint(
    config: &Config,
    with_budget: bool,
) -> Fingerprint {
    static DEFAULT_NO_BUDGET: OnceLock<Fingerprint> = OnceLock::new();
    let is_default_no_budget = !with_budget
        && config.bindings.is_empty()
        && config.assumptions.is_empty()
        && config.deduction.is_none()
        && !config.capture_support
        && config.dimension_assumptions.is_empty()
        && config.dimension_terms.is_empty()
        && config.base_dimensions.is_empty()
        && matches!(config.target, Target::Symbolic)
        && config.dimension_mode == crate::graph::DimensionMode::Advisory
        && !config.bypass_dimensions;
    if is_default_no_budget {
        return DEFAULT_NO_BUDGET
            .get_or_init(|| compute_fingerprint(config, false))
            .clone();
    }
    compute_fingerprint(config, with_budget)
}

impl ComputeCache {
    /// Forgets everything; called when the templates are rebuilt.
    pub fn invalidate(&mut self) {
        if !self.answers.is_empty() || !self.lemmas.is_empty() {
            self.stats.invalidations = self.stats.invalidations.saturating_add(1);
        }
        self.answers.clear();
        self.answer_order.clear();
        self.lemmas.clear();
        self.lemma_order.clear();
    }

    pub fn stats(&self) -> CacheStats {
        CacheStats {
            answers: self.answers.len(),
            lemmas: self.lemmas.len(),
            ..self.stats
        }
    }

    /// The stored answer for a request, counting a hit or a miss.
    pub(super) fn answer(
        &mut self,
        template: usize,
        root: NodeId,
        config: &Fingerprint,
    ) -> Option<Result<StoredAnswer, ComputeError>> {
        if !self.policy.answers {
            return None;
        }
        let key = AnswerKey {
            template,
            root,
            config: config.clone(),
        };
        if let Some((stored, stamp)) = self.answers.get_mut(&key) {
            self.stats.answer_hits = self.stats.answer_hits.saturating_add(1);
            self.answer_stamp = self.answer_stamp.saturating_add(1);
            let new_stamp = self.answer_stamp;
            *stamp = new_stamp;
            let result = stored.clone();
            self.answer_order.push_back((key, new_stamp));
            if self.answer_order.len() > self.policy.capacity.saturating_mul(2) {
                let answers = &self.answers;
                self.answer_order
                    .retain(|(k, s)| answers.get(k).is_some_and(|(_, cur)| cur == s));
            }
            return Some(result);
        }
        self.stats.answer_misses = self.stats.answer_misses.saturating_add(1);
        None
    }

    /// Stores an answer unless the run's outcome depended on the clock.
    pub(super) fn store_answer(
        &mut self,
        template: usize,
        root: NodeId,
        config: Fingerprint,
        answer: Result<StoredAnswer, ComputeError>,
    ) {
        if !self.policy.answers
            || self.policy.capacity == 0
            || matches!(&answer, Err(ComputeError::Cancelled))
        {
            return;
        }
        if let Ok(stored) = &answer
            && stored.report.stop == Stop::Time
        {
            return;
        }
        let key = AnswerKey {
            template,
            root,
            config,
        };
        self.answer_stamp = self.answer_stamp.saturating_add(1);
        let stamp = self.answer_stamp;
        self.answers.insert(key.clone(), (answer, stamp));
        self.answer_order.push_back((key, stamp));
        if self.answer_order.len() > self.policy.capacity.saturating_mul(2) {
            let answers = &self.answers;
            self.answer_order
                .retain(|(k, s)| answers.get(k).is_some_and(|(_, cur)| cur == s));
        }
        while self.answers.len() > self.policy.capacity {
            let Some((oldest, recorded_stamp)) = self.answer_order.pop_front() else {
                break;
            };
            if self
                .answers
                .get(&oldest)
                .is_some_and(|(_, cur)| *cur == recorded_stamp)
            {
                self.answers.remove(&oldest);
                self.stats.evictions = self.stats.evictions.saturating_add(1);
            }
        }
    }

    /// The closed form recorded for the heavy store node `heavy`.
    pub(super) fn lemma(
        &self,
        template: usize,
        context: &Fingerprint,
        heavy: NodeId,
    ) -> Option<NodeId> {
        if !self.policy.lemmas {
            return None;
        }
        let entry = self.lemmas.get(&LemmaKey {
            template,
            context: context.clone(),
            heavy,
        })?;
        let stamp = self.lemma_stamp.next();
        entry.stamp.store(stamp, Ordering::Relaxed);
        Some(entry.closed)
    }

    pub const fn note_lemma_hits(
        &mut self,
        count: usize,
    ) {
        self.stats.lemma_hits = self.stats.lemma_hits.saturating_add(count as u64);
    }

    /// Records `heavy = closed` (both store nodes).
    pub(super) fn store_lemma(
        &mut self,
        template: usize,
        context: &Fingerprint,
        heavy: NodeId,
        closed: NodeId,
    ) {
        if !self.policy.lemmas || self.policy.capacity == 0 || heavy == closed {
            return;
        }
        let key = LemmaKey {
            template,
            context: context.clone(),
            heavy,
        };
        let stamp = self.lemma_stamp.next();
        if let Some(existing) = self.lemmas.get_mut(&key) {
            existing.closed = closed;
            existing.stamp.store(stamp, Ordering::Relaxed);
        } else {
            let mut remaining = self.lemma_order.len();
            while self.lemmas.len() >= self.policy.capacity {
                let Some((oldest, recorded_stamp)) = self.lemma_order.pop_front() else {
                    break;
                };
                let Some(entry) = self.lemmas.get(&oldest) else {
                    continue;
                };
                let current_stamp = entry.stamp.load(Ordering::Relaxed);
                if current_stamp != recorded_stamp && remaining > 0 {
                    remaining = remaining.saturating_sub(1);
                    self.lemma_order.push_back((oldest, current_stamp));
                    continue;
                }
                if self.lemmas.remove(&oldest).is_some() {
                    self.stats.evictions = self.stats.evictions.saturating_add(1);
                }
            }
            self.lemmas.insert(
                key.clone(),
                LemmaEntry {
                    closed,
                    stamp: AtomicU64::new(stamp),
                },
            );
            self.lemma_order.push_back((key, stamp));
        }
    }
}

#[cfg(test)]
#[allow(
    clippy::unwrap_used,
    reason = "invariant guaranteed by preceding validation"
)]
mod tests {
    use crate::api::CachePolicy;
    use crate::api::ComputeError;
    use crate::api::Config;
    use crate::api::Session;

    #[test]
    fn a_repeated_request_is_answered_from_the_cache() {
        let s = Session::new();
        let request = s.parse("diff(sin(x) * cos(x), x)").unwrap();
        let first = s.compute(request, &Config::new()).unwrap();
        let second = s.compute(request, &Config::new()).unwrap();
        assert_eq!(first.term.to_string(), second.term.to_string());
        assert_eq!(first.report.iterations, second.report.iterations);
        let stats = s.cache_stats();
        assert_eq!(stats.answer_hits, 1);
        assert_eq!(stats.answer_misses, 1);
        assert_eq!(stats.answers, 1);
        // The same term built again is the same store node: still a hit.
        let rebuilt = s.parse("diff(sin(x) * cos(x), x)").unwrap();
        let _ = s.compute(rebuilt, &Config::new()).unwrap();
        assert_eq!(s.cache_stats().answer_hits, 2);
    }

    #[test]
    fn a_different_configuration_misses() {
        let s = Session::new();
        let request = s.parse("diff(x^3, x)").unwrap();
        let symbolic = s.compute(request, &Config::new()).unwrap();
        let at_two = s
            .compute(request, &Config::new().numeric(1e-12).bind("x", 2.0))
            .unwrap();
        let at_three = s
            .compute(request, &Config::new().numeric(1e-12).bind("x", 3.0))
            .unwrap();
        assert_eq!(symbolic.term.to_string(), "3*x^2");
        assert_eq!(at_two.value, Some(12.0));
        assert_eq!(at_three.value, Some(27.0));
        assert_eq!(s.cache_stats().answer_hits, 0);
        assert_eq!(s.cache_stats().answers, 3);
    }

    #[test]
    fn binding_names_with_separators_cannot_alias_a_cached_answer() {
        let session = Session::new();
        let x = session.sym("x");
        let bound = Config::new().numeric(1e-12).bind("x", 1.0).bind("y", 2.0);
        let combined_name = format!("x={};b:y", 1.0f64.to_bits());
        let unbound = Config::new().numeric(1e-12).bind(&combined_name, 2.0);
        assert_eq!(session.compute(x, &bound).unwrap().value, Some(1.0));
        assert!(matches!(
            session.compute(x, &unbound),
            Err(ComputeError::NotNumeric(_))
        ));
        let results = session.compute_all(&[x, x], &bound);
        assert!(
            results
                .into_iter()
                .all(|result| result.unwrap().value == Some(1.0))
        );
        assert_eq!(session.cache_stats().answer_hits, 2);
    }

    #[test]
    fn independently_defined_recipes_with_the_same_name_do_not_share_templates() {
        use crate::graph::Arity;
        use crate::graph::OpDescriptor;
        use crate::graph::RuleSet;

        let recipe = |eval: fn(&[f64]) -> f64| {
            RuleSet::new("cache_recipe", move |installer| {
                installer
                    .op(OpDescriptor::new("cache_gain", Arity::Fixed(1)).eval(eval))
                    .map(|_| ())
            })
        };
        let first = recipe(|args| args.first().map_or(f64::NAN, |value| 3.0 * value));
        let session = Session::with_rules(std::slice::from_ref(&first)).unwrap();
        let term = session.parse("cache_gain(2)").unwrap();
        let config = |recipe| Config::empty().with(recipe).numeric(1e-12);
        assert_eq!(
            session.compute(term, &config(first.clone())).unwrap().value,
            Some(6.0)
        );
        assert_eq!(
            session
                .compute(
                    term,
                    &config(recipe(|args| {
                        args.first().map_or(f64::NAN, |value| 5.0 * value)
                    }))
                )
                .unwrap()
                .value,
            Some(10.0)
        );
        assert_eq!(
            session.compute(term, &config(first)).unwrap().value,
            Some(6.0)
        );
        assert_eq!(session.cache_stats().answer_hits, 1);
    }

    #[test]
    fn the_policy_can_switch_the_cache_off() {
        let s = Session::new();
        s.set_cache_policy(CachePolicy::off());
        let request = s.parse("diff(x^3, x)").unwrap();
        let _ = s.compute(request, &Config::new()).unwrap();
        let _ = s.compute(request, &Config::new()).unwrap();
        let stats = s.cache_stats();
        assert_eq!(stats.answer_hits, 0);
        assert_eq!(stats.answers, 0);
    }

    #[test]
    fn capacity_bounds_the_table() {
        let s = Session::new();
        s.set_cache_policy(CachePolicy {
            capacity: 2,
            ..CachePolicy::default()
        });
        for k in 1..=4 {
            let request = s.parse(&format!("diff(x^{k}, x)")).unwrap();
            let _ = s.compute(request, &Config::new()).unwrap();
        }
        let stats = s.cache_stats();
        assert_eq!(stats.answers, 2);
        assert_eq!(stats.evictions, 2);
    }

    #[test]
    fn compute_all_uses_and_fills_the_cache() {
        let s = Session::new();
        let a = s.parse("diff(x^2, x)").unwrap();
        let b = s.parse("diff(x^5, x)").unwrap();
        let _ = s.compute(a, &Config::new()).unwrap();
        let all = s.compute_all(&[a, b, a], &Config::new());
        let texts: Vec<String> = all
            .into_iter()
            .map(|answer| answer.unwrap().term.to_string())
            .collect();
        assert_eq!(texts, ["2*x", "5*x^4", "2*x"]);
        // `a` twice from the cache, `b` once from the engine.
        assert_eq!(s.cache_stats().answer_hits, 2);
        let again = s.compute(b, &Config::new()).unwrap();
        assert_eq!(again.term.to_string(), "5*x^4");
        assert_eq!(s.cache_stats().answer_hits, 3);
    }

    #[test]
    fn registering_a_unit_invalidates_the_cache() {
        let mut s = Session::new();
        let request = s.parse("diff(x^3, x)").unwrap();
        let _ = s.compute(request, &Config::new()).unwrap();
        assert_eq!(s.cache_stats().answers, 1);
        let unit = crate::dim::UnitDef::linear(
            "stoneish",
            crate::kernel::signature::DimExpr::base("Mass"),
            crate::dim::Scale::one(),
        );
        if s.register_unit(unit).is_ok() {
            assert_eq!(s.cache_stats().answers, 0);
            assert_eq!(s.cache_stats().invalidations, 1);
        }
    }

    #[test]
    fn a_lemma_is_reused_by_a_larger_request() {
        let s = Session::new();
        s.set_cache_policy(CachePolicy::full());
        let inner = s.parse("integral(x^2 * exp(x), x)").unwrap();
        let first = s.compute(inner, &Config::new()).unwrap();
        assert!(first.reduced, "{}", first.term);
        assert!(s.cache_stats().lemmas >= 1);
        let outer = s
            .parse("diff(integral(x^2 * exp(x), x), x) + integral(x^2 * exp(x), x)")
            .unwrap();
        let warm = s.compute(outer, &Config::new()).unwrap();
        assert!(warm.reduced, "{}", warm.term);
        assert!(s.cache_stats().lemma_hits >= 1);
        // The warm answer is equal to the cold one (compare numerically).
        let cold_session = Session::new();
        let cold_outer = cold_session
            .parse("diff(integral(x^2 * exp(x), x), x) + integral(x^2 * exp(x), x)")
            .unwrap();
        let cold = cold_session.compute(cold_outer, &Config::new()).unwrap();
        for x in [0.3_f64, 1.7] {
            let w = s
                .compute(warm.term, &Config::new().numeric(1e-12).bind("x", x))
                .unwrap()
                .value
                .unwrap();
            let c = cold_session
                .compute(cold.term, &Config::new().numeric(1e-12).bind("x", x))
                .unwrap()
                .value
                .unwrap();
            // Antiderivatives may differ by a constant; the derivative part
            // pins everything else.
            let wd = s
                .compute(
                    s.parse(&format!("diff({}, x)", warm.term)).unwrap(),
                    &Config::new().numeric(1e-12).bind("x", x),
                )
                .unwrap()
                .value
                .unwrap();
            let cd = cold_session
                .compute(
                    cold_session
                        .parse(&format!("diff({}, x)", cold.term))
                        .unwrap(),
                    &Config::new().numeric(1e-12).bind("x", x),
                )
                .unwrap()
                .value
                .unwrap();
            assert!((wd - cd).abs() < 1e-9, "{wd} vs {cd}");
            assert!(w.is_finite() && c.is_finite());
        }
    }

    #[test]
    fn lemmas_respect_their_context() {
        let s = Session::new();
        s.set_cache_policy(CachePolicy::full());
        let request = s.parse("integral(x^2, x)").unwrap();
        let _ = s.compute(request, &Config::new()).unwrap();
        let lemmas = s.cache_stats().lemmas;
        assert!(lemmas >= 1);
        // A different assumption set is a different context: no reuse.
        let other = s.parse("integral(x^2, x) + 1").unwrap();
        let _ = s
            .compute(
                other,
                &Config::new().assume("x", crate::graph::Facts::POSITIVE),
            )
            .unwrap();
        assert_eq!(s.cache_stats().lemma_hits, 0);
    }

    #[test]
    fn store_lemma_does_not_evict_new_entry_when_existing_was_touched() {
        use crate::graph::id::NodeId;
        let mut policy = CachePolicy::full();
        policy.capacity = 1;
        let mut cache = super::ComputeCache {
            policy,
            ..Default::default()
        };
        let ctx = super::Fingerprint { bytes: [0; 32] };

        cache.store_lemma(1, &ctx, NodeId(10), NodeId(100));
        assert_eq!(cache.lemma(1, &ctx, NodeId(10)), Some(NodeId(100)));

        // Second insert at capacity=1 gives A a second chance, then must evict A rather than B.
        cache.store_lemma(2, &ctx, NodeId(20), NodeId(200));
        assert_eq!(cache.lemma(2, &ctx, NodeId(20)), Some(NodeId(200)));
        assert_eq!(cache.lemma(1, &ctx, NodeId(10)), None);
    }
}
