//! The heuristic scheduler: decides which rules run where and when.
//!
//! Plain equality saturation applies every rule everywhere until nothing
//! changes. That does not survive contact with a computer algebra workload,
//! so the [`Engine`] departs from it in five ways:
//!
//! 1. **Relevance.** Only classes reachable from the roots of the current
//!    request are considered; a long-lived graph does not slow a run down.
//! 2. **Tiers.** Heavy operators are reduced first and to a fixpoint
//!    ([`Tier::Reduce`]); simplification follows ([`Tier::Normalize`]);
//!    structure-changing identities ([`Tier::Explore`]) run last, under a
//!    node budget.
//! 3. **Windows.** Simplifying rewrites and window passes run destructively
//!    inside [`TreeWindow`]s, so the bulk of algebraic clean-up never
//!    creates e-nodes. An optional beam search uses the exploring rewrites
//!    as moves.
//! 4. **Back-off.** A rule that matches explosively is banned for a number
//!    of iterations that doubles each time.
//! 5. **Goals.** A run stops as soon as its [`Goal`] is reached — for
//!    example when the root has a closed form, or a numeric witness.
//!
//! When the environment asks for numerics, the engine also propagates
//! numeric witnesses bottom-up through every operator that declares scalar
//! semantics, so numeric kernels higher up find their inputs evaluated.

use rayon::prelude::*;
use std::sync::Arc;
use std::time::Duration;
use std::time::Instant;

use super::extract::BuildMemo;
use super::extract::ClosedForm;
use super::extract::CostModel;
use super::extract::Extractor;
use super::extract::ReachableScratch;
use super::extract::SizeCost;
#[cfg(test)]
use super::extract::reachable;
use super::extract::reachable_into;
use super::id::ClassId;
use super::id::NodeId;
use super::id::OpId;
use super::op::OpFlags;
use super::op::core;
use super::pattern::Match;
use super::rule::Action;
use super::rule::Cx;
use super::rule::Env;
use super::rule::Outcome;
use super::rule::Prepared;
use super::rule::PreparedWork;
use super::rule::Program;
use super::rule::Rewrite;
use super::rule::RuleError;
use super::rule::RuleSet;
use super::rule::Tier;
use super::store::Ball;
use super::store::Graph;
use super::window::RewriteIndex;
use super::window::TreeWindow;
use super::window::WindowPass;

/// Resource limits and heuristic knobs of a run.
#[derive(Clone, Debug)]
pub struct Budget {
    /// Maximum number of outer iterations.
    pub max_iterations: usize,
    /// Exploring rules stop firing once the graph holds this many nodes.
    pub max_nodes: usize,
    /// Matches a rewrite may produce per iteration before it is banned.
    pub match_limit: usize,
    /// Iterations a rule is banned for the first time it exceeds the limit.
    pub ban_length: usize,
    /// Inner fixpoint rounds for the reduce tier per iteration.
    pub reduce_rounds: usize,
    /// Cell count at which carving stops expanding child subtrees.
    /// The root and opaque frontier children are retained.
    pub window_cells: usize,
    /// Maximum rewrites applied per window optimisation.
    pub window_steps: usize,
    /// Beam width for window search; `0` disables the beam.
    pub beam_width: usize,
    /// Beam depth for window search.
    pub beam_depth: usize,
    /// Search steps a rewrite may spend looking for matches per
    /// iteration before it is banned like a rule that matched too often.
    pub match_fuel: usize,
    /// Stop after this many consecutive iterations that changed the graph
    /// without making the best term of any root cheaper; `0` disables the
    /// check.
    pub patience: usize,
    /// Wall-clock limit.
    pub time_limit: Option<Duration>,
}

impl Default for Budget {
    fn default() -> Self {
        Self {
            max_iterations: 48,
            max_nodes: 64_000,
            match_limit: 4_000,
            ban_length: 2,
            reduce_rounds: 64,
            window_cells: 512,
            window_steps: 1_024,
            beam_width: 0,
            beam_depth: 4,
            match_fuel: 500_000,
            patience: 4,
            time_limit: None,
        }
    }
}

/// Decides when a run has produced what was asked for.
pub trait Goal {
    /// Whether the run can stop now.
    fn reached(
        &self,
        graph: &Graph,
        roots: &[NodeId],
        env: &Env,
    ) -> bool;
}

/// Never satisfied early: run until saturation or budget exhaustion.
#[derive(Copy, Clone, Debug, Default)]
pub struct Saturate;

impl Goal for Saturate {
    fn reached(
        &self,
        _graph: &Graph,
        _roots: &[NodeId],
        _env: &Env,
    ) -> bool {
        false
    }
}

/// Satisfied once every root has a literal value or a numeric witness at
/// least as tight as the environment's tolerance.
#[derive(Copy, Clone, Debug, Default)]
pub struct Evaluated;

impl Goal for Evaluated {
    fn reached(
        &self,
        graph: &Graph,
        roots: &[NodeId],
        env: &Env,
    ) -> bool {
        roots.iter().all(|&r| {
            graph
                .approx(graph.find(r))
                .is_some_and(|b| b.rad <= env.tolerance.max(0.0))
        })
    }
}

/// Why a run ended.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum Stop {
    /// Nothing changed during a whole iteration.
    Saturated,
    /// The goal was reached.
    Goal,
    /// Exploration kept changing the graph without improving the answer.
    Plateau,
    /// The iteration budget ran out.
    Iterations,
    /// The time limit was hit.
    Time,
    /// The embedding host cancelled the current computation scope.
    Cancelled,
}

/// Summary of a run.
#[derive(Clone, Debug)]
pub struct Report {
    /// Why the run ended.
    pub stop: Stop,
    /// Logical outer iterations, including skipped idle back-off rounds.
    pub iterations: usize,
    /// Classes merged during the run, congruence included.
    pub unions: u64,
    /// How often each rule changed the graph, in program order; rules that
    /// never fired are omitted.
    pub applied: Vec<(Arc<str>, usize)>,
    /// Whether every root has a term free of heavy operators.
    pub solved: bool,
}

#[derive(Default)]
struct RuleState {
    banned_until: usize,
    times_banned: u32,
    fuel_exhausted_at: Option<usize>,
    /// Nodes a non-revisiting kernel has seen, with how many of their
    /// arguments looked fully reduced at the time. A node is shown to the
    /// kernel again when that number grows: a request whose argument was
    /// itself an unreduced request gets a second chance once the inner one
    /// is resolved.
    visited: super::id::FastMap<NodeId, usize>,
    applied: usize,
    /// Graph epoch of this rewrite's last complete search, if any; see
    /// [`Frontier`].
    searched: Option<u64>,
}

/// The per-rule state of one run, materialised only for rules that had
/// something to look at.
///
/// A standard program holds about 1500 rules and a request's candidates
/// reach a few dozen of them; every run (and every nested `Cx::simplify`
/// run) used to allocate, initialise and drop a state for all of them.
/// A rule without an entry is in the default state: never banned, never
/// searched, nothing applied.
///
/// Rules are looked up on every sweep, so the table is a dense array of
/// `u32` slots (one per rule, 4 bytes each) into a small vector of the
/// states actually created.
struct RuleStates {
    slots: Vec<u32>,
    states: Vec<(usize, RuleState)>,
}

impl RuleStates {
    const EMPTY: u32 = u32::MAX;

    fn new(rules: usize) -> Self {
        Self {
            slots: vec![Self::EMPTY; rules],
            states: Vec::new(),
        }
    }

    fn get(
        &self,
        rule: usize,
    ) -> Option<&RuleState> {
        let slot = *self.slots.get(rule)?;
        self.states.get(slot as usize).map(|(_, state)| state)
    }

    /// The state of `rule`, created on first use.
    fn entry(
        &mut self,
        rule: usize,
    ) -> &mut RuleState {
        if rule >= self.slots.len() {
            self.slots.resize(rule.saturating_add(1), Self::EMPTY);
        }
        let known = self
            .slots
            .get(rule)
            .copied()
            .filter(|&slot| slot != Self::EMPTY)
            .map(|slot| slot as usize);
        let index = known.unwrap_or_else(|| {
            let index = self.states.len();
            self.states.push((rule, RuleState::default()));
            if let Some(slot) = self.slots.get_mut(rule) {
                *slot = u32::try_from(index).unwrap_or(Self::EMPTY);
            }
            index
        });
        // `index` is a valid position: either recorded by an earlier push
        // or the push just above.
        match self.states.get_mut(index) {
            | Some((_, state)) => state,
            | None => unreachable!("rule state slot {index} out of range"),
        }
    }

    fn banned_until(
        &self,
        rule: usize,
    ) -> usize {
        self.get(rule).map_or(0, |s| s.banned_until)
    }

    /// On a stationary graph only a larger match cap can unblock a search.
    /// Fuel is fixed. An older ban may predate a graph change, so it must
    /// still be retried at its original deadline.
    fn next_retry(
        &self,
        iteration: usize,
        stationary: bool,
    ) -> Option<usize> {
        let mut next = None;
        let mut fuel_only = stationary;
        for (_, state) in &self.states {
            if state.banned_until > iteration {
                next = Some(state.banned_until.min(next.unwrap_or(usize::MAX)));
                fuel_only &= state.fuel_exhausted_at == Some(iteration);
            }
        }
        next.map(|deadline| {
            if fuel_only {
                usize::MAX
            } else if stationary {
                deadline
            } else {
                iteration.saturating_add(1)
            }
        })
    }

    /// `(rule, applied)` for every rule that changed the graph, in program
    /// order.
    fn applied(&self) -> Vec<(usize, usize)> {
        let mut out: Vec<(usize, usize)> = self
            .states
            .iter()
            .filter(|(_, s)| s.applied > 0)
            .map(|&(rule, ref s)| (rule, s.applied))
            .collect();
        out.sort_unstable();
        out
    }
}

/// Incremental (semi-naive) matching.
///
/// A rewrite whose left-hand side has depth `d` only inspects, at a root
/// node, the classes at most `d` child steps below it, and a guard that
/// reads only the bound classes' own data (free symbols, literal values,
/// identity) adds nothing outside that neighbourhood. If no class in the
/// neighbourhood changed since the rule's last complete search
/// ([`Graph::touched`]), and the node was already a candidate then, the
/// search finds exactly the matches it found before — all of which have
/// been applied. Such nodes are skipped.
///
/// Guards that consult derived facts (`positive`, `integer`, ...) or custom
/// predicates can change their verdict when something far below changes,
/// so rewrites carrying them are always searched in full, as are banned
/// rewrites coming back (their last search did not complete).
///
/// Setting `RSSN_FULL_SEARCH=1` disables the skipping (for differential
/// testing of the scheduler).
#[derive(Default)]
struct Frontier {
    /// `(class, depth)` to the latest epoch at which a class within `depth`
    /// child steps of it changed.
    memo: super::id::FastMap<(u32, usize), u64>,
}

enum SearchNodes<'a> {
    All(&'a [NodeId]),
    Changed(Arc<[NodeId]>),
}

impl AsRef<[NodeId]> for SearchNodes<'_> {
    fn as_ref(&self) -> &[NodeId] {
        match self {
            | Self::All(nodes) => nodes,
            | Self::Changed(nodes) => nodes,
        }
    }
}

impl Frontier {
    fn clear(&mut self) {
        self.memo.clear();
    }

    fn enabled() -> bool {
        static FULL: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
        !*FULL.get_or_init(|| std::env::var_os("RSSN_FULL_SEARCH").is_some_and(|v| v != "0"))
    }

    fn class(
        &mut self,
        graph: &Graph,
        node: NodeId,
        depth: usize,
    ) -> u64 {
        let class = graph.find(node);
        let own = graph.touched(node);
        if depth == 0 {
            return own;
        }
        if let Some(&known) = self.memo.get(&(class.raw(), depth)) {
            return known;
        }
        // Seed the entry first: an e-graph may be cyclic, and the cycle
        // contributes nothing beyond what the walk finds anyway.
        self.memo.insert((class.raw(), depth), own);
        let mut latest = own;
        for enode in graph.enodes(class) {
            for &child in graph.children(enode) {
                latest = latest.max(self.class(graph, child, depth - 1));
            }
        }
        self.memo.insert((class.raw(), depth), latest);
        latest
    }

    fn node(
        &mut self,
        graph: &Graph,
        node: NodeId,
        depth: usize,
    ) -> u64 {
        let mut latest = graph.touched(node);
        if depth > 0 {
            for &child in graph.children(node) {
                latest = latest.max(self.class(graph, child, depth - 1));
            }
        }
        latest
    }
}

/// Whether a guard reads only data of the classes it names.
fn local_guard(guard: &super::rule::Guard) -> bool {
    use super::rule::Guard;
    match guard {
        | Guard::FreeOf(..) | Guard::IsNumber(_) | Guard::IsSymbol(_) | Guard::Same(..) => true,
        | Guard::Not(inner) => local_guard(inner),
        | Guard::IsInteger(_)
        | Guard::NonZero(_)
        | Guard::Positive(_)
        | Guard::Negative(_)
        | Guard::NonNegative(_)
        | Guard::Real(_)
        | Guard::Finite(_)
        | Guard::Holds(_)
        | Guard::Prop(_)
        | Guard::Custom(_) => false,
    }
}

/// Applies what a kernel found out about `node`; whether the graph changed.
#[allow(
    clippy::needless_pass_by_value,
    reason = "small Copy/value type passed by value"
)] // `Outcome` is a small value type
fn apply_outcome(
    graph: &mut Graph,
    node: NodeId,
    outcome: Outcome,
) -> bool {
    match outcome {
        | Outcome::Pass => false,
        | Outcome::Equal(other) => graph.commit_proposed_equality(node, other),
        | Outcome::Pinned(other) => {
            let merged = graph.commit_proposed_equality(node, other);
            graph.pin(other);
            merged
        },
        | Outcome::Approx(ball) => graph.set_approx(graph.find(node), ball),
    }
}

/// A node of a two-phase kernel: its immediate outcome, or the work still to run.
type Staged = (NodeId, Option<Outcome>, Option<Box<dyn PreparedWork>>);

/// Outcome of searching one rewrite against the frozen graph.
enum Search {
    /// The match cap grows after a ban.
    Banned,
    /// A larger match cap cannot complete this search on the same inputs.
    OutOfFuel,
    /// The matches, in candidate order.
    Found(Vec<Match>),
}

/// Candidate nodes (summed over the batch) from which the batch search runs
/// in parallel; below it the same search runs sequentially.
const ENGINE_PAR_MIN_CANDIDATES: usize = 512;

/// A shard is a prefix of *complete* root searches. A speculative root
/// hitting a local ceiling has no visible matches or fuel charge. Only
/// this one root per shard can need replay.
struct MatchPrefix {
    out_of_fuel: bool,
    complete: usize,
    spent: usize,
    matches: Vec<Match>,
}

impl Rewrite {
    fn match_prefix<'p>(
        &'p self,
        graph: &Graph,
        nodes: &[NodeId],
        fuel: usize,
        cap: usize,
        scratch: &mut super::pattern::MatchScratch<'p>,
    ) -> MatchPrefix {
        let mut matches = Vec::new();
        let mut remaining = fuel;
        for (complete, &node) in nodes.iter().enumerate() {
            let previous = matches.len();
            let start = remaining;
            if !crate::cancellation::is_cancelled() {
                self.lhs.matches_into(
                    graph,
                    node,
                    self.nvars,
                    cap,
                    &mut remaining,
                    scratch,
                    &mut matches,
                );
            }
            if remaining == 0 || matches.len() >= cap || crate::cancellation::is_cancelled() {
                matches.truncate(previous);
                return MatchPrefix {
                    out_of_fuel: remaining == 0,
                    complete,
                    spent: fuel.saturating_sub(start),
                    matches,
                };
            }
        }
        MatchPrefix {
            out_of_fuel: false,
            complete: nodes.len(),
            spent: fuel.saturating_sub(remaining),
            matches,
        }
    }

    /// Divide the speculation budget, then return unused credits to the
    /// coordinator. Prefix concatenation in root order is identical to
    /// serial matching. Exceeding either global ceiling bans the whole rule.
    fn search_sharded<'p>(
        &'p self,
        graph: &Graph,
        nodes: &[NodeId],
        fuel: usize,
        cap: usize,
        scratch: &mut super::pattern::MatchScratch<'p>,
    ) -> Search {
        let workers = crate::execution::effective_threads();
        let width = nodes.len().div_ceil(workers.saturating_mul(4)).max(128);
        let count = nodes.len().div_ceil(width).max(1);
        let local_fuel = fuel.checked_div(count).unwrap_or_default();
        let local_cap = cap.checked_div(count).unwrap_or_default();
        if count <= 1 || local_fuel == 0 || local_cap <= 1 {
            let prefix = self.match_prefix(graph, nodes, fuel, cap, scratch);
            return if prefix.complete == nodes.len() && fuel > 0 {
                Search::Found(prefix.matches)
            } else if prefix.out_of_fuel || fuel == 0 {
                Search::OutOfFuel
            } else {
                Search::Banned
            };
        }
        let backend = crate::backend::worker_context();
        let cancellation = crate::cancellation::current();
        let shards = nodes
            .par_chunks(width)
            .map_init(
                || {
                    (
                        backend.enter(),
                        crate::cancellation::install_optional(cancellation.clone()),
                        super::pattern::MatchScratch::default(),
                    )
                },
                |(_, _, local), chunk| {
                    self.match_prefix(graph, chunk, local_fuel, local_cap, local)
                },
            )
            .collect::<Vec<_>>();
        let mut available = fuel;
        let mut matches = Vec::new();
        for (chunk, prefix) in nodes.chunks(width).zip(shards) {
            if prefix.spent >= available {
                return Search::OutOfFuel;
            }
            if crate::cancellation::is_cancelled()
                || prefix.matches.len() >= cap.saturating_sub(matches.len())
            {
                return Search::Banned;
            }
            available = available.saturating_sub(prefix.spent);
            matches.extend(prefix.matches);
            if let Some(tail) = chunk.get(prefix.complete..)
                && !tail.is_empty()
            {
                let rest = self.match_prefix(
                    graph,
                    tail,
                    available,
                    cap.saturating_sub(matches.len()),
                    scratch,
                );
                if rest.complete != tail.len() {
                    return if rest.out_of_fuel {
                        Search::OutOfFuel
                    } else {
                        Search::Banned
                    };
                }
                available = available.saturating_sub(rest.spent);
                matches.extend(rest.matches);
            }
        }
        Search::Found(matches)
    }
}

/// Searches `rewrite` over `nodes` using reusable `scratch`, honouring its
/// (ban-scaled) match limit and fuel. Pure in `graph`.
fn search_rewrite_with_scratch<'p>(
    graph: &Graph,
    rewrite: &'p Rewrite,
    nodes: &[NodeId],
    times_banned: u32,
    budget: &Budget,
    scratch: &mut super::pattern::MatchScratch<'p>,
) -> Search {
    let shift = times_banned.min(16);
    let limit = budget.match_limit.saturating_mul(1_usize << shift);
    let cap = limit.saturating_add(1);
    let started = super::profile::start();
    let result = if crate::execution::should_split(nodes.len(), ENGINE_PAR_MIN_CANDIDATES) {
        rewrite.search_sharded(graph, nodes, budget.match_fuel, cap, scratch)
    } else {
        let prefix = rewrite.match_prefix(graph, nodes, budget.match_fuel, cap, scratch);
        if prefix.complete == nodes.len() && budget.match_fuel > 0 {
            Search::Found(prefix.matches)
        } else if prefix.out_of_fuel || budget.match_fuel == 0 {
            Search::OutOfFuel
        } else {
            Search::Banned
        }
    };
    let hits = match &result {
        | Search::Found(matches) => matches.len(),
        | Search::Banned | Search::OutOfFuel => 0,
    };
    super::profile::record(
        started,
        "search",
        std::ptr::from_ref(rewrite) as usize,
        hits,
        || super::profile::describe(&rewrite.lhs, graph.ops()),
    );
    result
}

const _: fn() = || {
    const fn sync<T: Sync>() {}
    const fn send<T: Send>() {}
    sync::<Graph>();
    send::<Graph>();
    sync::<Rewrite>();
    sync::<crate::graph::pattern::Pat>();
    sync::<Engine>();
};

/// Whether the class of `node` has a member free of heavy operators,
/// looking at most `depth` levels down (deeper levels are assumed fine).
fn looks_reduced(
    graph: &Graph,
    node: NodeId,
    depth: u8,
    memo: &mut ReducedMemo,
) -> bool {
    if depth == 0 {
        return true;
    }
    let class = graph.find(node);
    if let Some(&known) = memo.map.get(&(class.raw(), depth)) {
        return known;
    }
    let closed = ClosedForm;
    let answer = graph.enodes(class).any(|n| {
        closed.cost(graph, n).is_some()
            && graph
                .children(n)
                .iter()
                .all(|&c| looks_reduced(graph, c, depth.saturating_sub(1), memo))
    });
    memo.map.insert((class.raw(), depth), answer);
    answer
}

/// Memo of [`looks_reduced`] by `(class, depth)`, valid for one graph
/// revision: the answer reads only class members and operator flags, which
/// change only through unions (each of which bumps the revision).
#[derive(Default)]
struct ReducedMemo {
    revision: u64,
    map: super::id::FastMap<(u32, u8), bool>,
}

/// How many arguments of `node` look fully reduced.
fn reduced_arguments(
    graph: &Graph,
    node: NodeId,
    memo: &mut ReducedMemo,
) -> usize {
    if memo.revision != graph.revision() {
        memo.revision = graph.revision();
        memo.map.clear();
    }
    graph
        .children(node)
        .iter()
        .filter(|&&c| looks_reduced(graph, c, 4, memo))
        .count()
}

/// A program together with the scheduling logic that runs it.
///
/// The engine also owns the [manifest](crate::kernel::manifest) of what it
/// installed. The manifest is rebuilt whenever the program grows, so a
/// session's manifest always describes the operators it can actually call.
#[derive(Clone, Default)]
pub struct Engine {
    program: Program,
    sets: Vec<RuleSet>,
    plugins: Vec<crate::kernel::plugin::PluginManifest>,
    /// The session's unit registry, when it has one. `None` means the
    /// process-wide table, which is what [`KernelManifest::build`] reads.
    ///
    /// [`KernelManifest::build`]: crate::kernel::manifest::KernelManifest::build
    units: Option<Arc<dyn crate::dim::UnitRegistry + Send + Sync>>,
    manifest: std::sync::Arc<crate::kernel::manifest::KernelManifest>,
    /// The program grouped by tier, built on first use and dropped whenever
    /// the program can change; see [`TierIndex`].
    index: std::sync::OnceLock<Arc<TierIndex>>,
}

/// A set of operators, one bit per operator id.
#[derive(Default)]
struct OpSet {
    words: Vec<u64>,
}

impl OpSet {
    fn clear(&mut self) {
        self.words.fill(0);
    }

    fn insert(
        &mut self,
        op: OpId,
    ) {
        let index = op.index();
        let word = index / 64;
        if word >= self.words.len() {
            self.words.resize(word.saturating_add(1), 0);
        }
        if let Some(bits) = self.words.get_mut(word) {
            *bits |= 1_u64 << (index % 64);
        }
    }

    fn contains(
        &self,
        op: OpId,
    ) -> bool {
        let index = op.index();
        self.words
            .get(index / 64)
            .is_some_and(|bits| bits & (1_u64 << (index % 64)) != 0)
    }
}

/// Reusable scratch buffers across `apply_tier` calls within one `Engine::run`.
#[derive(Default)]
struct TierWorkspace {
    op_buckets: Vec<Vec<NodeId>>,
    present_ops: Vec<OpId>,
    present: OpSet,
    active_positions: Vec<u32>,
    frontier: Frontier,
    changed_nodes: super::id::FastMap<(OpId, u64, usize), Arc<[NodeId]>>,
}

/// One step of a tier's sweep over the program.
#[derive(Debug)]
enum Segment {
    /// A maximal run of consecutive rewrites of the tier (rule indices),
    /// searched in one batch.
    Rewrites(std::ops::Range<usize>),
    /// A kernel at this rule index.
    Kernel(usize),
}

/// The operators a kernel wants, listed once.
#[derive(Debug, Default)]
struct KernelOps {
    /// The kernel looks at every operator.
    all: bool,
    ops: Vec<OpId>,
}

/// Discovery order for the fixed roots of one engine run. Each phase
/// requests it after the previous phase's rebuild.
#[derive(Default)]
struct RunReachability {
    revision: Option<u64>,
    classes: Vec<ClassId>,
    scratch: ReachableScratch,
}

impl RunReachability {
    fn classes(
        &mut self,
        graph: &Graph,
        roots: &[NodeId],
        env: &Env,
    ) -> &[ClassId] {
        let revision = graph.revision();
        if self.revision != Some(revision) {
            reachable_into(
                graph,
                roots,
                &mut self.scratch,
                &mut self.classes,
                Some(env),
            );
            self.revision = Some(revision);
        }
        &self.classes
    }
}

/// The program's rules grouped by tier, with every kernel's operator list.
///
/// `apply_tier` runs many times per request (and again inside every nested
/// `Cx::simplify`), while a standard program holds thousands of rules of
/// which a request's candidates touch a handful. Walking the whole rule list
/// and asking each kernel for a freshly allocated operator list on every
/// call was most of the engine's own overhead.
#[derive(Debug, Default)]
struct TierIndex {
    /// Number of rules the index was built from.
    rules: usize,
    /// Segments of `Reduce`, `Normalize` and `Explore`, in program order.
    tiers: [Vec<Segment>; 3],
    /// Per tier: the positions (in `tiers`) every sweep visits — rewrite
    /// batches and kernels that look at every operator.
    always: [Vec<u32>; 3],
    /// Per tier: for each operator, the positions of the kernels that want
    /// it. A sweep visits only the kernels of the operators present.
    by_op: [super::id::FastMap<OpId, Vec<u32>>; 3],
    /// Operators of the kernel at each rule index (empty for rewrites).
    kernel_ops: Vec<KernelOps>,
    /// Pre-grouped normalizing rewrite indices by trigger operator.
    normalizing_by_op: Vec<(OpId, Vec<usize>)>,
    /// Stable index id for normalizing rewrites.
    normalizing_id: u64,
    /// Indices of exploring rewrites in `program.rules`.
    exploring_indices: Vec<usize>,
}

impl TierIndex {
    fn build(program: &Program) -> Self {
        static NEXT_NORM_ID: std::sync::atomic::AtomicU64 =
            std::sync::atomic::AtomicU64::new(1_000_000);
        let rules = &program.rules;
        let mut tiers: [Vec<Segment>; 3] = Default::default();
        let mut at = 0;
        while let Some(rule) = rules.get(at) {
            let slot = tier_slot(rule.tier);
            if matches!(rule.action, Action::Rewrite(_)) {
                // Consecutive in the whole program: a rule of another tier
                // ends the run, exactly as the sweep always treated it.
                let mut end = at;
                while rules
                    .get(end)
                    .is_some_and(|r| r.tier == rule.tier && matches!(r.action, Action::Rewrite(_)))
                {
                    end += 1;
                }
                if let Some(segments) = tiers.get_mut(slot) {
                    segments.push(Segment::Rewrites(at..end));
                }
                at = end;
            } else {
                if let Some(segments) = tiers.get_mut(slot) {
                    segments.push(Segment::Kernel(at));
                }
                at += 1;
            }
        }
        let kernel_ops: Vec<KernelOps> = rules
            .iter()
            .map(|rule| {
                match &rule.action {
                    | Action::Kernel(kernel) => {
                        let ops = kernel.ops();
                        KernelOps {
                            all: ops.contains(&OpId::NONE),
                            ops,
                        }
                    },
                    | Action::Rewrite(_) => KernelOps::default(),
                }
            })
            .collect();
        let mut always: [Vec<u32>; 3] = Default::default();
        let mut by_op: [super::id::FastMap<OpId, Vec<u32>>; 3] = Default::default();
        for (slot, segments) in tiers.iter().enumerate() {
            for (position, segment) in segments.iter().enumerate() {
                let position = super::id::to_u32(position);
                let wanted = match segment {
                    | Segment::Kernel(at) => kernel_ops.get(*at).filter(|k: &&KernelOps| !k.all),
                    | Segment::Rewrites(_) => None,
                };
                match wanted {
                    | Some(kernel) => {
                        if let Some(map) = by_op.get_mut(slot) {
                            for &op in &kernel.ops {
                                let list = map.entry(op).or_default();
                                if list.last() != Some(&position) {
                                    list.push(position);
                                }
                            }
                        }
                    },
                    | None => {
                        if let Some(list) = always.get_mut(slot) {
                            list.push(position);
                        }
                    },
                }
            }
        }
        let mut norm_map: super::id::FastMap<OpId, Vec<usize>> = super::id::FastMap::default();
        let mut exploring_indices = Vec::new();
        for (idx, rule) in rules.iter().enumerate() {
            if let Action::Rewrite(rw) = &rule.action {
                match rule.tier {
                    | Tier::Normalize => {
                        norm_map.entry(rw.trigger()).or_default().push(idx);
                    },
                    | Tier::Explore => {
                        exploring_indices.push(idx);
                    },
                    | Tier::Reduce => {},
                }
            }
        }
        let normalizing_by_op: Vec<(OpId, Vec<usize>)> = norm_map.into_iter().collect();
        let normalizing_id = NEXT_NORM_ID.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        Self {
            rules: rules.len(),
            tiers,
            always,
            by_op,
            kernel_ops,
            normalizing_by_op,
            normalizing_id,
            exploring_indices,
        }
    }

    fn segments(
        &self,
        tier: Tier,
    ) -> &[Segment] {
        self.tiers.get(tier_slot(tier)).map_or(&[], Vec::as_slice)
    }

    /// Collects the sorted, deduplicated positions of segments in `tier`
    /// that a sweep over candidates with operators `present` must visit.
    fn collect_active_positions(
        &self,
        tier: Tier,
        present: &[OpId],
        positions: &mut Vec<u32>,
    ) {
        let slot = tier_slot(tier);
        positions.clear();
        if let Some(always) = self.always.get(slot) {
            positions.extend_from_slice(always);
        }
        if let Some(map) = self.by_op.get(slot) {
            for op in present {
                if let Some(list) = map.get(op) {
                    positions.extend_from_slice(list);
                }
            }
        }
        positions.sort_unstable();
        positions.dedup();
    }
}

const fn tier_slot(tier: Tier) -> usize {
    match tier {
        | Tier::Reduce => 0,
        | Tier::Normalize => 1,
        | Tier::Explore => 2,
    }
}

impl std::fmt::Debug for Engine {
    fn fmt(
        &self,
        f: &mut std::fmt::Formatter<'_>,
    ) -> std::fmt::Result {
        f.debug_struct("Engine")
            .field("program", &self.program)
            .field("sets", &self.sets)
            .field("plugins", &self.plugins)
            .field("units", &self.units.as_ref().map(|_| "<session registry>"))
            .field("manifest", &self.manifest)
            .field("index", &self.index.get().is_some())
            .finish()
    }
}

impl Engine {
    /// Installs `sets` (and their dependencies) into `graph`.
    ///
    /// # Errors
    /// Propagates the first [`RuleError`].
    pub fn install(
        graph: &mut Graph,
        sets: &[RuleSet],
    ) -> Result<Self, RuleError> {
        let mut engine = Self::install_rules(graph, sets)?;
        engine.refresh_manifest(graph);
        Ok(engine)
    }

    /// Installs rules before the caller registers plugins and units and
    /// builds the complete manifest.
    pub(crate) fn install_rules(
        graph: &mut Graph,
        sets: &[RuleSet],
    ) -> Result<Self, RuleError> {
        let mut engine = Self::default();
        engine.extend_rules(graph, sets)?;
        Ok(engine)
    }

    /// Installs further rule sets; sets already present are skipped.
    ///
    /// # Errors
    /// Propagates the first [`RuleError`].
    pub fn extend(
        &mut self,
        graph: &mut Graph,
        sets: &[RuleSet],
    ) -> Result<(), RuleError> {
        self.extend_rules(graph, sets)?;
        self.refresh_manifest(graph);
        Ok(())
    }

    fn extend_rules(
        &mut self,
        graph: &mut Graph,
        sets: &[RuleSet],
    ) -> Result<(), RuleError> {
        self.index = std::sync::OnceLock::new();
        for set in sets {
            set.install_into(graph, &mut self.program)?;
            if !self.sets.iter().any(|s| s.name() == set.name()) {
                self.sets.push(set.clone());
            }
        }
        Ok(())
    }

    /// Mutable access to the program, for a plugin that registers rules.
    ///
    /// Call [`Engine::refresh_manifest`] afterwards so that the new
    /// operators appear in the manifest.
    pub fn program_mut(&mut self) -> &mut Program {
        self.index = std::sync::OnceLock::new();
        &mut self.program
    }

    /// The tier index of the current program (see [`TierIndex`]).
    fn tier_index(&self) -> Arc<TierIndex> {
        let cached = self
            .index
            .get_or_init(|| Arc::new(TierIndex::build(&self.program)));
        if cached.rules == self.program.rules.len() {
            Arc::clone(cached)
        } else {
            // `Program::rules` is public: a program changed behind the
            // engine's back gets a fresh index rather than a stale one.
            Arc::new(TierIndex::build(&self.program))
        }
    }

    /// Records a plugin's declaration, so that it appears in the manifest.
    pub fn add_plugin(
        &mut self,
        manifest: crate::kernel::plugin::PluginManifest,
    ) {
        self.plugins.push(manifest);
    }

    /// Records the session's unit registry.
    ///
    /// After the next [`Engine::refresh_manifest`] the manifest lists this
    /// registry's units instead of the process-wide table, so a unit the
    /// session registered is described to a host that generates a units
    /// module from the manifest.
    pub fn set_unit_registry<R>(
        &mut self,
        registry: R,
    ) where
        R: crate::dim::UnitRegistry + Send + Sync + 'static,
    {
        self.units = Some(Arc::new(registry));
    }

    /// Rebuilds the manifest from the graph's operator table.
    pub fn refresh_manifest(
        &mut self,
        graph: &Graph,
    ) {
        let manifest = match self.units.as_ref() {
            | Some(units) => {
                crate::kernel::manifest::KernelManifest::build_with_units(
                    graph,
                    &self.sets,
                    &self.plugins,
                    &**units,
                )
            },
            | None => {
                crate::kernel::manifest::KernelManifest::build(graph, &self.sets, &self.plugins)
            },
        };
        self.manifest = std::sync::Arc::new(manifest);
    }

    /// The manifest of this engine's configuration.
    #[must_use]
    pub fn manifest(&self) -> &crate::kernel::manifest::KernelManifest {
        &self.manifest
    }

    /// The manifest, shared.
    #[must_use]
    pub fn manifest_arc(&self) -> std::sync::Arc<crate::kernel::manifest::KernelManifest> {
        std::sync::Arc::clone(&self.manifest)
    }

    /// The installed program.
    #[must_use]
    pub const fn program(&self) -> &Program {
        &self.program
    }

    /// Runs the program on the classes reachable from `roots`.
    pub fn run(
        &self,
        graph: &mut Graph,
        roots: &[NodeId],
        env: &Env,
        goal: &dyn Goal,
        budget: &Budget,
    ) -> Report {
        if crate::cancellation::is_cancelled() {
            return Report {
                stop: Stop::Cancelled,
                iterations: 0,
                unions: 0,
                applied: Vec::new(),
                solved: false,
            };
        }
        if graph.certified_search && !env.numeric && !graph.traces_proofs() {
            graph.begin_proof_trace();
        }
        let start = Instant::now();
        let unions_at_start = graph.union_count();
        let mut states = RuleStates::new(self.program.rules.len());
        let mut windowed: super::id::FastMap<NodeId, u64> = super::id::FastMap::default();
        let mut seen: super::id::FastMap<NodeId, u64> = super::id::FastMap::default();
        let mut reachability = RunReachability::default();
        let mut tier_ws = TierWorkspace::default();
        let tier_idx = self.tier_index();
        let passes: Vec<&dyn WindowPass> = self.program.passes.iter().map(|p| &**p).collect();
        let normalizing: Vec<&Rewrite> = self.rewrites_of(Tier::Normalize);
        let normalizing_index = (!tier_idx.normalizing_by_op.is_empty() || !passes.is_empty())
            .then(|| {
                RewriteIndex::from_precomputed(
                    &self.program.rules,
                    &tier_idx.normalizing_by_op,
                    tier_idx.normalizing_id,
                    |r| {
                        match &r.action {
                            | Action::Rewrite(rw) => Some(rw),
                            | _ => None,
                        }
                    },
                )
            });
        let exploring: Vec<&Rewrite> = if budget.beam_width > 0 && normalizing_index.is_some() {
            tier_idx
                .exploring_indices
                .iter()
                .filter_map(|&idx| {
                    match &self.program.rules.get(idx)?.action {
                        | Action::Rewrite(rw) => Some(rw),
                        | _ => None,
                    }
                })
                .collect()
        } else {
            Vec::new()
        };

        graph.rebuild();
        // A nested run works inside its parent's numeric context and must
        // leave the parent's witnesses alone.
        if env.depth == 0 {
            graph.clear_witnesses();
            for &(symbol, value) in env.bindings() {
                let node = graph.symbol_node(symbol);
                graph.set_approx(graph.find(node), Ball::exact(value));
            }
        }

        let mut stop = Stop::Iterations;
        let mut iterations = 0;
        let mut best_cost = u64::MAX;
        let mut stalled = 0_usize;
        let mut last_prop_nodes = usize::MAX;
        'run: while iterations < budget.max_iterations {
            let iteration = iterations;
            let before = (graph.revision(), graph.len());
            if crate::cancellation::is_cancelled() {
                stop = Stop::Cancelled;
                break;
            }
            iterations = iteration.saturating_add(1);
            let mut progress = false;

            // Tier 0: reduce heavy operators to a local fixpoint.
            for _ in 0..budget.reduce_rounds {
                let unions_before = graph.union_count();
                let mut changed = self.apply_tier(
                    graph,
                    roots,
                    env,
                    Tier::Reduce,
                    iteration,
                    budget,
                    &mut states,
                    &mut seen,
                    &mut reachability,
                    &mut tier_ws,
                );
                if crate::cancellation::is_cancelled() {
                    stop = Stop::Cancelled;
                    break 'run;
                }
                if budget
                    .time_limit
                    .is_some_and(|limit| start.elapsed() >= limit)
                {
                    graph.rebuild();
                    stop = Stop::Time;
                    break 'run;
                }
                graph.rebuild();
                changed |= graph.union_count() != unions_before;
                progress |= changed;
                if !changed {
                    break;
                }
            }
            if !env.numeric
                && !roots.is_empty()
                && roots.iter().all(|&r| graph.pinned(graph.find(r)).is_some())
            {
                stop = Stop::Saturated;
                break 'run;
            }

            if crate::cancellation::is_cancelled() {
                stop = Stop::Cancelled;
                break;
            }
            // Tier 1: destructive clean-up in windows, then the same
            // simplifications modulo the graph's equalities.
            if let Some(normalizing_index) = &normalizing_index {
                progress |= Self::windows(
                    graph,
                    roots,
                    env,
                    budget,
                    &normalizing,
                    normalizing_index,
                    &exploring,
                    &passes,
                    &mut windowed,
                    &mut reachability,
                );
                graph.rebuild();
            }
            progress |= self.apply_tier(
                graph,
                roots,
                env,
                Tier::Normalize,
                iteration,
                budget,
                &mut states,
                &mut seen,
                &mut reachability,
                &mut tier_ws,
            );
            graph.rebuild();
            if iteration == 0 || progress || graph.len() != last_prop_nodes {
                let classes = reachability.classes(graph, roots, env).to_vec();
                if propagate_props(graph, &classes) {
                    progress = true;
                    graph.rebuild();
                }
                last_prop_nodes = graph.len();
            }

            if crate::cancellation::is_cancelled() {
                stop = Stop::Cancelled;
                break;
            }
            if env.numeric {
                let classes = reachability.classes(graph, roots, env);
                progress |= propagate_witnesses(graph, classes);
            }
            if goal.reached(graph, roots, env) {
                stop = Stop::Goal;
                break;
            }

            // Tier 2: exploration, while there is room.
            if graph.len() < budget.max_nodes {
                progress |= self.apply_tier(
                    graph,
                    roots,
                    env,
                    Tier::Explore,
                    iteration,
                    budget,
                    &mut states,
                    &mut seen,
                    &mut reachability,
                    &mut tier_ws,
                );
                graph.rebuild();
            }

            if crate::cancellation::is_cancelled() {
                stop = Stop::Cancelled;
                break;
            }
            if !progress {
                // Banned rules may still have work to do; a run is only
                // saturated when none is waiting.
                let stationary = !env.numeric && before == (graph.revision(), graph.len());
                if let Some(next) = states.next_retry(iteration, stationary) {
                    // Preserve the logical iteration budget, including idle
                    // back-off rounds. A fuel-only stall is not saturation.
                    iterations = next.min(budget.max_iterations);
                    continue;
                }
                stop = Stop::Saturated;
                break;
            }
            if budget
                .time_limit
                .is_some_and(|limit| start.elapsed() >= limit)
            {
                stop = Stop::Time;
                break;
            }
            if budget.patience > 0 {
                // Progress is measured on the closed form when there is one
                // and on the best partially reduced term otherwise.
                let total = |extractor: &Extractor, graph: &Graph| {
                    roots.iter().try_fold(0_u64, |acc, &r| {
                        extractor.cost(graph, r).map(|c| acc.saturating_add(c))
                    })
                };
                let classes = reachability.classes(graph, roots, env);
                let cost = total(&Extractor::for_classes(graph, classes, &ClosedForm), graph)
                    .or_else(|| {
                        total(&Extractor::for_classes(graph, classes, &SizeCost), graph)
                            .map(|c| c.saturating_add(1 << 40))
                    })
                    .unwrap_or(u64::MAX);
                if cost < best_cost {
                    best_cost = cost;
                    stalled = 0;
                } else {
                    stalled = stalled.saturating_add(1);
                    if stalled >= budget.patience {
                        stop = Stop::Plateau;
                        break;
                    }
                }
            }
        }

        if crate::cancellation::is_cancelled() {
            stop = Stop::Cancelled;
        }
        // The finished graph is a set of typing judgements (a request and
        // its answer share a class); with tracing on they are logged.
        if env.depth == 0 && stop != Stop::Cancelled {
            crate::kernel::sort::observe(graph);
        }
        let solved = if stop == Stop::Cancelled {
            false
        } else {
            let classes = reachability.classes(graph, roots, env);
            let closed = Extractor::for_classes(graph, classes, &ClosedForm);
            roots.iter().all(|&r| closed.cost(graph, r).is_some())
        };
        Report {
            stop,
            iterations,
            unions: graph.union_count().saturating_sub(unions_at_start),
            applied: states
                .applied()
                .into_iter()
                .filter_map(|(rule, applied)| {
                    let rule = self.program.rules.get(rule)?;
                    Some((Arc::clone(&rule.name), applied))
                })
                .collect(),
            solved,
        }
    }

    fn rewrites_of(
        &self,
        tier: Tier,
    ) -> Vec<&Rewrite> {
        let index = self.tier_index();
        index
            .segments(tier)
            .iter()
            .filter_map(|segment| {
                match segment {
                    | Segment::Rewrites(span) => self.program.rules.get(span.clone()),
                    | Segment::Kernel(_) => None,
                }
            })
            .flatten()
            .filter_map(|r| {
                match &r.action {
                    | Action::Rewrite(rw) => Some(rw),
                    | Action::Kernel(_) => None,
                }
            })
            .collect()
    }

    /// Applies every unbanned rule of `tier` once. Returns whether anything
    /// changed.
    #[allow(
        clippy::too_many_arguments,
        reason = "scheduler and matcher helpers thread explicit graph state"
    )]
    fn apply_tier(
        &self,
        graph: &mut Graph,
        roots: &[NodeId],
        env: &Env,
        tier: Tier,
        iteration: usize,
        budget: &Budget,
        states: &mut RuleStates,
        seen: &mut super::id::FastMap<NodeId, u64>,
        reachability: &mut RunReachability,
        ws: &mut TierWorkspace,
    ) -> bool {
        let index = self.tier_index();
        let segments = index.segments(tier);
        if segments.is_empty() {
            return false;
        }
        let incremental = Frontier::enabled();
        let heavy =
            |graph: &Graph, node: NodeId| graph.ops().get(graph.op(node)).flags.has(OpFlags::HEAVY);
        for &op in &ws.present_ops {
            if let Some(bucket) = ws.op_buckets.get_mut(op.index()) {
                bucket.clear();
            }
        }
        ws.present_ops.clear();
        ws.present.clear();
        for &class in reachability.classes(graph, roots, env) {
            if crate::cancellation::is_cancelled() {
                return false;
            }
            // A request that already has an answer is not reduced again
            // through its other spellings.
            if tier == Tier::Reduce {
                // (A literal is not heavy, so this also covers the literal
                // test below.)
                if graph.enodes(class).any(|n| !heavy(graph, n)) {
                    continue;
                }
            } else if graph.enodes(class).any(|n| graph.op(n) == core::LIT) {
                // Rules have nothing to gain on a class already equal to a
                // literal (see `reachable`).
                continue;
            }
            let epoch = graph.epoch();
            for enode in graph.enodes(class) {
                let op = graph.op(enode);
                let op_idx = op.index();
                if op_idx >= ws.op_buckets.len() {
                    ws.op_buckets
                        .resize_with(op_idx.saturating_add(1), Vec::new);
                }
                if !ws.present.contains(op) {
                    ws.present.insert(op);
                    ws.present_ops.push(op);
                }
                if let Some(bucket) = ws.op_buckets.get_mut(op_idx) {
                    bucket.push(enode);
                }
                seen.entry(enode).or_insert(epoch);
            }
        }
        // Preserve ascending OpId order for `wanted.all` kernels (matching `BTreeMap`).
        ws.present_ops.sort_unstable();
        index.collect_active_positions(tier, &ws.present_ops, &mut ws.active_positions);
        let mut changed = false;
        let rules = &self.program.rules;
        for pos_idx in 0..ws.active_positions.len() {
            if crate::cancellation::is_cancelled() {
                return changed;
            }
            let Some(&pos) = ws.active_positions.get(pos_idx) else {
                continue;
            };
            let Some(segment) = segments.get(pos as usize) else {
                continue;
            };
            // A maximal run of consecutive rewrites of this tier is searched
            // in one batch against the frozen graph (egg's scheme) and then
            // applied in program order; kernels keep their place.
            if let Segment::Rewrites(span) = segment {
                let TierWorkspace {
                    op_buckets,
                    present,
                    frontier,
                    changed_nodes,
                    ..
                } = ws;
                let searched_at = graph.epoch();
                frontier.clear();
                changed_nodes.clear();
                // The nodes each rewrite must search: all candidates of its
                // trigger, minus (incrementally) those whose neighbourhood
                // is unchanged since its last complete search. A full search
                // borrows the bucket; incremental searches with the same
                // trigger, epoch and depth share a filtered list.
                let todo: Vec<(usize, &Rewrite, SearchNodes<'_>)> =
                    span.clone()
                        .filter_map(|i| {
                            let rule = rules.get(i)?;
                            let Action::Rewrite(rw) = &rule.action else {
                                return None;
                            };
                            if states.banned_until(i) > iteration {
                                return None;
                            }
                            let trigger = rw.trigger();
                            if !present.contains(trigger) {
                                return None;
                            }
                            let nodes = op_buckets.get(trigger.index()).map(Vec::as_slice)?;
                            let since = states.get(i).and_then(|s| s.searched);
                            let Some(since) =
                                since.filter(|_| incremental && rw.guards.iter().all(local_guard))
                            else {
                                return Some((i, rw, SearchNodes::All(nodes)));
                            };
                            let depth = rw.lhs.depth();
                            let filtered = changed_nodes
                                .entry((trigger, since, depth))
                                .or_insert_with(|| {
                                    nodes
                                        .iter()
                                        .copied()
                                        .filter(|&n| {
                                            seen.get(&n).copied().unwrap_or(u64::MAX) > since
                                                || frontier.node(graph, n, depth) > since
                                        })
                                        .collect()
                                });
                            Some((i, rw, SearchNodes::Changed(Arc::clone(filtered))))
                        })
                        .collect();
                if todo.is_empty() {
                    graph.advance_epoch();
                    continue;
                }
                let work: usize = todo.iter().map(|(_, _, nodes)| nodes.as_ref().len()).sum();
                let found = {
                    let frozen: &Graph = graph;
                    let states_ro: &RuleStates = states;
                    let cancellation = crate::cancellation::current();
                    if todo.len() >= 2
                        && crate::execution::should_split(work, ENGINE_PAR_MIN_CANDIDATES)
                    {
                        let backend = crate::backend::worker_context();
                        todo.par_iter()
                            .map_init(
                                || {
                                    (
                                        backend.enter(),
                                        crate::cancellation::install_optional(cancellation.clone()),
                                        super::pattern::MatchScratch::default(),
                                    )
                                },
                                |(_, _, scratch), &(i, rw, ref nodes)| {
                                    let times = states_ro.get(i).map_or(0, |s| s.times_banned);
                                    search_rewrite_with_scratch(
                                        frozen,
                                        rw,
                                        nodes.as_ref(),
                                        times,
                                        budget,
                                        scratch,
                                    )
                                },
                            )
                            .collect::<Vec<_>>()
                    } else {
                        let mut scratch = super::pattern::MatchScratch::default();
                        todo.iter()
                            .map(|&(i, rw, ref nodes)| {
                                let times = states_ro.get(i).map_or(0, |s| s.times_banned);
                                search_rewrite_with_scratch(
                                    frozen,
                                    rw,
                                    nodes.as_ref(),
                                    times,
                                    budget,
                                    &mut scratch,
                                )
                            })
                            .collect::<Vec<_>>()
                    }
                };
                // Everything applied from here on is stamped with a later
                // epoch than the search saw.
                graph.advance_epoch();
                for (&(i, rewrite, _), result) in todo.iter().zip(found) {
                    if crate::cancellation::is_cancelled() {
                        return changed;
                    }
                    let state = states.entry(i);
                    match result {
                        | Search::Banned | Search::OutOfFuel => {
                            state.fuel_exhausted_at =
                                matches!(result, Search::OutOfFuel).then_some(iteration);
                            let shift = state.times_banned.min(16);
                            state.banned_until = iteration
                                .saturating_add(budget.ban_length.saturating_mul(1_usize << shift))
                                .saturating_add(1);
                            state.times_banned = state.times_banned.saturating_add(1);
                        },
                        | Search::Found(matches) => {
                            state.searched = Some(searched_at);
                            for m in &matches {
                                if crate::cancellation::is_cancelled() {
                                    return changed;
                                }
                                if rewrite.apply(graph, m) {
                                    state.applied = state.applied.saturating_add(1);
                                    changed = true;
                                }
                            }
                        },
                    }
                }
                continue;
            }
            let Segment::Kernel(at) = *segment else {
                continue;
            };
            let Some(rule) = rules.get(at) else {
                break;
            };
            if states.banned_until(at) > iteration {
                continue;
            }
            // The kernel's operators were listed once per program; a kernel
            // none of whose operators occurs among the candidates has no
            // node to look at, so it costs one lookup per operator.
            let Some(wanted) = index.kernel_ops.get(at) else {
                continue;
            };
            if !wanted.all && !wanted.ops.iter().any(|&op| ws.present.contains(op)) {
                continue;
            }
            let state = states.entry(at);
            match &rule.action {
                | Action::Rewrite(_) => {},
                | Action::Kernel(kernel) => {
                    let revisit = kernel.revisit();
                    let all = wanted
                        .all
                        .then(|| {
                            ws.present_ops
                                .iter()
                                .filter_map(|op| ws.op_buckets.get(op.index()))
                        })
                        .into_iter()
                        .flatten();
                    let specific = (!wanted.all)
                        .then_some(wanted.ops.as_slice())
                        .into_iter()
                        .flatten()
                        .filter_map(|op| ws.op_buckets.get(op.index()));
                    let nodes = all.chain(specific).flatten().copied();
                    let two_phase = kernel.two_phase();
                    // Two-phase kernels: prepare every eligible node, run the
                    // heavy parts in parallel when justified, commit in node order.
                    let mut staged: Vec<Staged> = Vec::new();
                    let mut heavy_jobs = 0_usize;
                    let mut memo = ReducedMemo {
                        revision: graph.revision(),
                        map: super::id::FastMap::default(),
                    };
                    for node in nodes {
                        if crate::cancellation::is_cancelled() {
                            return changed;
                        }
                        if !revisit {
                            let ready = reduced_arguments(graph, node, &mut memo);
                            match state.visited.get(&node) {
                                | Some(&seen) if seen >= ready => continue,
                                | _ => {
                                    state.visited.insert(node, ready);
                                },
                            }
                        }
                        let mut cx = Cx {
                            graph,
                            env,
                            engine: self,
                        };
                        if two_phase {
                            match kernel.prepare(&mut cx, node) {
                                | Prepared::Done(outcome) => {
                                    staged.push((node, Some(outcome), None));
                                },
                                | Prepared::Work(work) => {
                                    heavy_jobs = heavy_jobs.saturating_add(1);
                                    staged.push((node, None, Some(work)));
                                },
                            }
                            continue;
                        }
                        let started = super::profile::start();
                        let outcome = kernel.reduce(&mut cx, node);
                        let hit = !matches!(outcome, Outcome::Pass);
                        super::profile::record(started, "kernel", at, usize::from(hit), || {
                            rule.name.to_string()
                        });
                        if apply_outcome(graph, node, outcome) {
                            state.applied = state.applied.saturating_add(1);
                            changed = true;
                        }
                    }
                    if two_phase {
                        let mut par_results: Vec<Option<Box<dyn std::any::Any + Send>>> =
                            Vec::new();
                        let parallel =
                            heavy_jobs > 0 && crate::execution::should_split(heavy_jobs, 2);
                        if parallel {
                            let mut jobs: Vec<(usize, Box<dyn PreparedWork>)> =
                                Vec::with_capacity(heavy_jobs);
                            for (idx, (_, _, work)) in staged.iter_mut().enumerate() {
                                if let Some(work) = work.take() {
                                    jobs.push((idx, work));
                                }
                            }
                            let cancellation = crate::cancellation::current();
                            let backend = crate::backend::worker_context();
                            let completed: Vec<_> = jobs
                                .into_par_iter()
                                .map_init(
                                    || {
                                        (
                                            backend.enter(),
                                            crate::cancellation::install_optional(
                                                cancellation.clone(),
                                            ),
                                        )
                                    },
                                    |_, (idx, work)| {
                                        (!crate::cancellation::is_cancelled())
                                            .then(|| (idx, work.run()))
                                    },
                                )
                                .collect();
                            par_results.resize_with(staged.len(), || None);
                            for (idx, out) in completed.into_iter().flatten() {
                                if let Some(slot) = par_results.get_mut(idx) {
                                    *slot = Some(out);
                                }
                            }
                        }
                        let mut results_iter = par_results.into_iter();
                        for (node, done, work) in staged {
                            if crate::cancellation::is_cancelled() {
                                return changed;
                            }
                            let work_result = if parallel {
                                results_iter.next().flatten()
                            } else if crate::cancellation::is_cancelled() {
                                None
                            } else {
                                work.map(PreparedWork::run)
                            };
                            let outcome = match (done, work_result) {
                                | (Some(outcome), _) => outcome,
                                | (None, Some(result)) => {
                                    kernel.commit(
                                        &mut Cx {
                                            graph,
                                            env,
                                            engine: self,
                                        },
                                        node,
                                        result,
                                    )
                                },
                                | (None, None) => Outcome::Pass,
                            };
                            if apply_outcome(graph, node, outcome) {
                                state.applied = state.applied.saturating_add(1);
                                changed = true;
                            }
                        }
                    }
                },
            }
        }
        changed
    }

    /// Optimises one window per root and per shared class, children first.
    #[allow(
        clippy::too_many_arguments,
        reason = "scheduler and matcher helpers thread explicit graph state"
    )]
    fn windows(
        graph: &mut Graph,
        roots: &[NodeId],
        env: &Env,
        budget: &Budget,
        normalizing: &[&Rewrite],
        normalizing_index: &RewriteIndex<'_>,
        exploring: &[&Rewrite],
        passes: &[&dyn WindowPass],
        done: &mut super::id::FastMap<NodeId, u64>,
        reachability: &mut RunReachability,
    ) -> bool {
        if normalizing.is_empty() && passes.is_empty() {
            return false;
        }
        let classes = reachability.classes(graph, roots, env);
        let extractor = Extractor::for_classes(graph, classes, &SizeCost);
        let mut root_stack = [ClassId::NONE; 8];
        let mut root_set = super::id::FastSet::default();
        let use_stack_roots = roots.len() <= root_stack.len();
        if use_stack_roots {
            for (slot, &r) in root_stack.iter_mut().zip(roots) {
                *slot = graph.find(r);
            }
        } else {
            root_set.extend(roots.iter().map(|&r| graph.find(r)));
        }
        let is_root_class = |class: ClassId| {
            if use_stack_roots {
                root_stack
                    .get(..roots.len())
                    .is_some_and(|s| s.contains(&class))
            } else {
                root_set.contains(&class)
            }
        };
        // Build every window's term before merging anything: the extractor
        // describes the graph as it is now.
        let mut terms = Vec::new();
        let mut memo = BuildMemo::default();
        let mut touched_scratch = TermTouchedScratch::default();
        for &class in classes.iter().rev() {
            if crate::cancellation::is_cancelled() {
                return false;
            }
            if !is_root_class(class) && graph.has_single_parent(class) {
                // Unshared: some ancestor's window covers it.
                continue;
            }
            let origin = NodeId::from_raw(class.raw());
            let Some(term) = extractor.build_shared(graph, origin, &mut memo) else {
                continue;
            };
            // A term is worth another look once the graph has learnt
            // something about one of its classes since its last window:
            // what its atoms are known to equal may have changed.
            if graph.children(term).is_empty() {
                continue;
            }
            let fresh = done
                .get(&term)
                .is_none_or(|&last| term_touched_into(graph, term, &mut touched_scratch) > last);
            if fresh {
                terms.push((origin, term));
            }
        }
        let mut changed = false;
        for (origin, term) in terms {
            if crate::cancellation::is_cancelled() {
                return changed;
            }
            // Changes this window makes are stamped with its own epoch, so
            // they do not send it back to work; the next window's are later.
            let epoch = graph.advance_epoch();
            done.insert(term, epoch);
            // Building the term may have flattened it into a shape the
            // graph does not yet know to be in the class it came from.
            changed |= graph.union(origin, term);
            let mut window = TreeWindow::carve(graph, term, budget.window_cells);
            let mut steps =
                window.optimize_with(graph, normalizing_index, passes, budget.window_steps);
            if budget.beam_width > 0 && !exploring.is_empty() {
                let before = window.cost(graph);
                let best = window.beam(
                    graph,
                    exploring,
                    normalizing,
                    passes,
                    budget.beam_width,
                    budget.beam_depth,
                    budget.window_steps,
                );
                if best.cost(graph) < before {
                    window = best;
                    steps = steps.saturating_add(1);
                }
            }
            if steps > 0 {
                let out = window.commit(graph);
                window.record_committed_proof(graph);
                done.insert(out, epoch);
                changed |= graph.union(term, out);
            }
        }
        graph.advance_epoch();
        changed
    }
}

#[derive(Default)]
struct TermTouchedScratch {
    stack: Vec<NodeId>,
    visited: super::id::FastSet<NodeId>,
}

/// The latest epoch at which a class of the concrete term `term` changed.
#[allow(clippy::single_call_fn, reason = "factored helper for readability")]
fn term_touched_into(
    graph: &Graph,
    term: NodeId,
    scratch: &mut TermTouchedScratch,
) -> u64 {
    let mut latest = 0;
    scratch.stack.clear();
    scratch.stack.push(term);
    scratch.visited.clear();
    while let Some(node) = scratch.stack.pop() {
        if !scratch.visited.insert(node) {
            continue;
        }
        latest = latest.max(graph.touched(node));
        scratch.stack.extend_from_slice(graph.children(node));
    }
    latest
}

/// Propagates proposition truth values (`True`/`False` co-graph) across
/// reachable classes so conditional rewrites guarded by them unlock.
fn propagate_props(
    graph: &mut Graph,
    classes: &[ClassId],
) -> bool {
    let mut changed = false;
    let eq_op = core::EQ;
    let gt_op = graph.ops().lookup("gt");
    let lt_op = graph.ops().lookup("lt");
    let ge_op = graph.ops().lookup("ge");
    let ne_op = graph.ops().lookup("ne");
    let and_op = graph.ops().lookup("and");
    let not_op = graph.ops().lookup("not");

    let mut to_true = Vec::new();
    let mut to_false = Vec::new();
    let mut to_union = Vec::new();
    let mut to_assume: Vec<(super::id::SymbolId, super::facts::Facts)> = Vec::new();

    for &class in classes {
        let Some(rep) = graph.enodes(class).next() else {
            continue;
        };
        let is_true_class = graph.is_true(rep);
        let is_false_class = graph.is_false(rep);

        for enode in graph.ring_enodes(class) {
            let op = graph.op(enode);
            let kids = graph.children(enode);
            if op == eq_op && kids.len() == 2 {
                if is_true_class && !graph.same(kids[0], kids[1]) {
                    to_union.push((kids[0], kids[1]));
                } else if !is_true_class && graph.same(kids[0], kids[1]) {
                    to_true.push(enode);
                }
            } else if Some(op) == and_op && is_true_class {
                for &k in kids {
                    if !graph.is_true(k) {
                        to_true.push(k);
                    }
                }
            } else if Some(op) == not_op && kids.len() == 1 {
                if is_true_class && !graph.is_false(kids[0]) {
                    to_false.push(kids[0]);
                } else if is_false_class && !graph.is_true(kids[0]) {
                    to_true.push(kids[0]);
                }
            } else if is_true_class && kids.len() == 2 {
                let rhs_zero = graph
                    .number_of(kids[1])
                    .is_some_and(super::number::Number::is_zero);
                if rhs_zero && let Some(sym) = graph.symbol_of(kids[0]) {
                    let fact = if Some(op) == gt_op {
                        Some(super::facts::Facts::POSITIVE)
                    } else if Some(op) == lt_op {
                        Some(super::facts::Facts::NEGATIVE)
                    } else if Some(op) == ge_op {
                        Some(super::facts::Facts::NONNEGATIVE)
                    } else if Some(op) == ne_op {
                        Some(super::facts::Facts::NONZERO)
                    } else {
                        None
                    };
                    if let Some(f) = fact
                        && !graph.facts(kids[0]).has(f)
                    {
                        to_assume.push((sym, f));
                    }
                }
            } else if !is_true_class && kids.len() == 2 {
                let rhs_zero = graph
                    .number_of(kids[1])
                    .is_some_and(super::number::Number::is_zero);
                if rhs_zero {
                    let f = graph.facts(kids[0]);
                    let holds = (Some(op) == gt_op && f.has(super::facts::Facts::POSITIVE))
                        || (Some(op) == lt_op && f.has(super::facts::Facts::NEGATIVE))
                        || (Some(op) == ge_op && f.has(super::facts::Facts::NONNEGATIVE))
                        || (Some(op) == ne_op && f.has(super::facts::Facts::NONZERO));
                    if holds {
                        to_true.push(enode);
                    }
                }
            }
        }
    }

    for (a, b) in to_union {
        changed |= graph.union(a, b);
    }
    for n in to_true {
        changed |= graph.assert_prop_true(n);
    }
    for n in to_false {
        changed |= graph.assert_prop_false(n);
    }
    for (sym, fact) in to_assume {
        graph.assume(sym, fact);
        changed = true;
    }
    changed
}

/// Computes numeric witnesses bottom-up for every reachable class whose
/// e-nodes have scalar semantics and whose children are already evaluated.
/// Returns whether any witness was added or tightened.
fn propagate_witnesses(
    graph: &mut Graph,
    classes: &[ClassId],
) -> bool {
    let mut changed = false;
    let mut args: Vec<f64> = Vec::new();
    // Reverse discovery order approximates children-first; iterate until
    // stable to cover the rest (cycles cannot produce new witnesses).
    loop {
        let mut round = false;
        for &class in classes.iter().rev() {
            if crate::cancellation::is_cancelled() {
                return changed;
            }
            if graph.approx(class).is_some() {
                continue;
            }
            let mut found = None;
            for enode in graph.enodes(class) {
                let op = graph.op(enode);
                let Some(eval) = graph.ops().get(op).eval else {
                    continue;
                };
                args.clear();
                let mut rad = 0.0_f64;
                // Outward-rounded ball arithmetic for the additive and
                // multiplicative structure: the radius of a sum is the sum of
                // the radii, the radius of a product carries the cross terms.
                // Every other operator has no interval rule here and only
                // inherits the largest child radius.
                let mut sum = Ball::exact(0.0);
                let mut product = Ball::exact(1.0);
                let mut complete = true;
                for &child in graph.children(enode) {
                    let Some(ball) = graph.approx(graph.find(child)) else {
                        complete = false;
                        break;
                    };
                    args.push(ball.mid);
                    rad = rad.max(ball.rad);
                    match op {
                        | core::ADD => sum = sum.add(ball),
                        | core::MUL => product = product.mul(ball),
                        | _ => {},
                    }
                }
                if !complete {
                    continue;
                }
                let value = eval(&args);
                if value.is_finite() {
                    // Exact (zero-radius) witnesses stay exact, as before.
                    let amplified = if rad > 0.0 {
                        match op {
                            | core::ADD => sum.rad,
                            | core::MUL => product.rad,
                            | _ => rad,
                        }
                    } else {
                        0.0
                    };
                    let radius = if amplified.is_finite() {
                        rad.max(amplified)
                    } else {
                        rad
                    };
                    found = Some(Ball {
                        mid: value,
                        rad: radius,
                    });
                    break;
                }
            }
            if let Some(ball) = found {
                round |= graph.set_approx(class, ball);
            }
        }
        changed |= round;
        if !round {
            return changed;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dim::UnitRegistry as _;
    use crate::graph::number::Number;
    use crate::graph::op::Arity;
    use crate::graph::op::OpDescriptor;
    use crate::graph::op::OpFlags;
    use crate::graph::op::core;
    use crate::graph::rule::Kernel;

    #[test]
    fn run_reachability_tracks_rebuilds_after_new_equalities() {
        let mut graph = Graph::new();
        let root = graph.parse("(a + b) * c").unwrap_or(NodeId::NONE);
        let roots = [root];
        let mut reachability = RunReachability::default();
        let before = reachability.classes(&graph, &roots, &Env::symbolic());
        assert_eq!(before, reachable(&graph, &roots));
        assert_eq!(before.len(), 5);
        let literal = graph.num(Number::from(2));
        assert!(graph.union(root, literal));
        graph.rebuild();
        assert_eq!(
            reachability.classes(&graph, &roots, &Env::symbolic()),
            [graph.find(root)]
        );
    }

    /// Folds sums, products and powers of literal numbers.
    struct Fold;

    impl Kernel for Fold {
        fn ops(&self) -> Vec<OpId> {
            vec![core::ADD, core::MUL, core::POW]
        }

        fn reduce(
            &self,
            cx: &mut Cx<'_>,
            node: NodeId,
        ) -> Outcome {
            let values: Option<Vec<Number>> = cx
                .graph
                .children(node)
                .iter()
                .map(|&c| cx.graph.number_of(c).cloned())
                .collect();
            let Some(values) = values else {
                return Outcome::Pass;
            };
            let folded = match (cx.graph.op(node), values.as_slice()) {
                | (core::ADD, vs) => Some(vs.iter().fold(Number::from(0), |a, b| a.add(b))),
                | (core::MUL, vs) => Some(vs.iter().fold(Number::from(1), |a, b| a.mul(b))),
                | (core::POW, [b, e]) => b.pow(e),
                | _ => None,
            };
            folded.map_or(Outcome::Pass, |n| Outcome::Equal(cx.graph.num(n)))
        }

        fn revisit(&self) -> bool {
            true
        }
    }

    fn calculus() -> RuleSet {
        RuleSet::new("mini-calculus", |i| {
            i.op(OpDescriptor::new("sin", Arity::Fixed(1))
                .eval(|a| a.first().map_or(f64::NAN, |x| x.sin())))?;
            i.op(OpDescriptor::new("cos", Arity::Fixed(1))
                .eval(|a| a.first().map_or(f64::NAN, |x| x.cos())))?;
            i.op(OpDescriptor::new("diff", Arity::Fixed(2))
                .flags(OpFlags::HEAVY)
                .cost(50))?;
            i.kernel("fold", Tier::Normalize, Fold);
            i.rewrites(
                Tier::Reduce,
                &[
                    "d-const: diff(?c, ?x) => 0 if free_of(?c, ?x)",
                    "d-var: diff(?x, ?x) => 1",
                    "d-sum: diff(?a + ?b, ?x) => diff(?a, ?x) + diff(?b, ?x)",
                    "d-prod: diff(?a * ?b, ?x) => diff(?a, ?x) * ?b + ?a * diff(?b, ?x)",
                    "d-pow: diff(?a ^ ?n, ?x) => ?n * ?a^(?n - 1) * diff(?a, ?x) if free_of(?n, ?x)",
                    "d-sin: diff(sin(?a), ?x) => cos(?a) * diff(?a, ?x)",
                    "d-cos: diff(cos(?a), ?x) => -sin(?a) * diff(?a, ?x)",
                ],
            )?;
            i.rewrites(
                Tier::Normalize,
                &[
                    "add-0: ?a + 0 => ?a",
                    "mul-1: ?a * 1 => ?a",
                    "mul-0: ?a * 0 => 0",
                    "pow-1: ?a ^ 1 => ?a",
                    "pow-0: ?a ^ 0 => 1 if nonzero(?a)",
                    "pythagoras: sin(?x)^2 + cos(?x)^2 => 1",
                ],
            )?;
            i.rewrites(
                Tier::Explore,
                &["distribute: ?a * (?b + ?c) <=> ?a*?b + ?a*?c"],
            )
        })
    }

    fn run(
        src: &str,
        env: &Env,
        goal: &dyn Goal,
    ) -> (Graph, NodeId, Report) {
        let mut g = Graph::new();
        let engine = Engine::install(&mut g, &[calculus()]).unwrap_or_else(|e| panic!("{e}"));
        let root = g.parse(src).unwrap_or_else(|e| panic!("{e}"));
        let report = engine.run(&mut g, &[root], env, goal, &Budget::default());
        assert_eq!(g.validate(), Ok(()));
        assert!(g.conflicts().is_empty(), "unsound: {:?}", g.conflicts());
        (g, root, report)
    }

    fn best(
        g: &mut Graph,
        root: NodeId,
    ) -> String {
        let ex = Extractor::new(g, &[root], &ClosedForm);
        ex.build(g, root)
            .map_or_else(|| "<unreduced>".to_owned(), |n| g.display(n))
    }

    #[test]
    fn derivative_is_reduced_and_cleaned_up() {
        let (mut g, root, report) = run("diff(x^2, x)", &Env::symbolic(), &Saturate);
        assert!(report.solved);
        assert_eq!(best(&mut g, root), "2*x");
    }

    #[test]
    fn chain_and_product_rules() {
        let (mut g, root, report) = run("diff(x * sin(x^2), x)", &Env::symbolic(), &Saturate);
        assert!(report.solved);
        let text = best(&mut g, root);
        // d/dx x·sin(x²) = sin(x²) + 2x²·cos(x²); check by evaluation rather
        // than by shape.
        let node = g.parse(&text).unwrap_or(NodeId::NONE);
        let x = g
            .interner()
            .find_symbol("x")
            .unwrap_or(crate::graph::SymbolId::NONE);
        let engine = Engine::install(&mut g, &[calculus()]).unwrap_or_else(|e| panic!("{e}"));
        let mut env = Env::numeric(1e-9);
        env.bind(x, 0.7);
        engine.run(&mut g, &[node], &env, &Evaluated, &Budget::default());
        let got = g.approx(g.find(node)).map_or(f64::NAN, |b| b.mid);
        let want = (0.49_f64).sin() + 2.0 * 0.49 * (0.49_f64).cos();
        assert!(
            (got - want).abs() < 1e-12,
            "{text} evaluated to {got}, expected {want}"
        );
    }

    #[test]
    fn unknown_dependencies_stay_unreduced() {
        // Nothing says how `apply(f, x)` depends on x: no rule may guess.
        let (mut g, root, report) = run("diff(f(x), x)", &Env::symbolic(), &Saturate);
        assert!(!report.solved);
        assert_eq!(best(&mut g, root), "<unreduced>");
    }

    #[test]
    fn numeric_goal_stops_early_with_a_witness() {
        let mut g = Graph::new();
        let engine = Engine::install(&mut g, &[calculus()]).unwrap_or_else(|e| panic!("{e}"));
        let root = g.parse("diff(sin(x)*cos(x), x)").unwrap_or(NodeId::NONE);
        let x = g
            .interner()
            .find_symbol("x")
            .unwrap_or(crate::graph::SymbolId::NONE);
        let mut env = Env::numeric(1e-9);
        env.bind(x, 0.0);
        let report = engine.run(&mut g, &[root], &env, &Evaluated, &Budget::default());
        assert_eq!(report.stop, Stop::Goal);
        let value = g.approx(g.find(root)).map(|b| b.mid);
        assert_eq!(value, Some(1.0), "cos(0)^2 - sin(0)^2");
        // The binding is an environment, not an equality.
        let zero = g.int(0);
        let xn = g.sym("x");
        assert!(!g.same(xn, zero));
    }

    #[test]
    fn witnesses_do_not_leak_between_runs() {
        let mut g = Graph::new();
        let engine = Engine::install(&mut g, &[calculus()]).unwrap_or_else(|e| panic!("{e}"));
        let root = g.parse("sin(x) + 1").unwrap_or(NodeId::NONE);
        let x = g
            .interner()
            .find_symbol("x")
            .unwrap_or(crate::graph::SymbolId::NONE);
        for value in [0.0, 1.0] {
            let mut env = Env::numeric(1e-9);
            env.bind(x, value);
            engine.run(&mut g, &[root], &env, &Evaluated, &Budget::default());
            let got = g.approx(g.find(root)).map_or(f64::NAN, |b| b.mid);
            assert!((got - (value.sin() + 1.0)).abs() < 1e-15);
        }
        engine.run(
            &mut g,
            &[root],
            &Env::symbolic(),
            &Saturate,
            &Budget::default(),
        );
        assert_eq!(g.approx(g.find(root)), None);
    }

    #[test]
    fn witness_radii_are_amplified_through_arithmetic() {
        let mut g = Graph::new();
        let x = g.sym("x");
        let y = g.sym("y");
        let two = g.int(2);
        assert!(g.set_approx(g.find(x), Ball { mid: 1.0, rad: 0.05 }));
        assert!(g.set_approx(g.find(y), Ball::exact(3.0)));
        let two_x = g.node(core::MUL, &[two, x]);
        let root = g.node(core::MUL, &[two_x, y]);
        let classes = reachable(&g, &[root]);
        assert!(propagate_witnesses(&mut g, &classes));
        let ball = g.approx(g.find(root)).unwrap_or(Ball::ENTIRE);
        assert!((ball.mid - 6.0).abs() < 1e-15, "{ball:?}");
        // 2·(1 ± 0.05)·3 has radius about 0.3; inheriting the largest child
        // radius (the old estimate) would have said 0.05.
        assert!(ball.rad > 0.29 && ball.rad < 0.4, "{ball:?}");

        // An exact child keeps the witness exact.
        let z = g.sym("z");
        assert!(g.set_approx(g.find(z), Ball::exact(2.5)));
        let exact = g.node(core::MUL, &[two, z]);
        let classes = reachable(&g, &[exact]);
        assert!(propagate_witnesses(&mut g, &classes));
        assert_eq!(g.approx(g.find(exact)).map(|b| b.rad), Some(0.0));
    }

    #[test]
    fn windows_do_the_cleanup_without_bloating_the_graph() {
        let mut g = Graph::new();
        let engine = Engine::install(&mut g, &[calculus()]).unwrap_or_else(|e| panic!("{e}"));
        let root = g
            .parse("(a + 0) * 1 * (sin(t)^2 + cos(t)^2 + b*0)")
            .unwrap_or(NodeId::NONE);
        let before = g.len();
        let budget = Budget {
            max_nodes: 0,
            ..Budget::default()
        };
        let report = engine.run(&mut g, &[root], &Env::symbolic(), &Saturate, &budget);
        assert_eq!(best(&mut g, root), "a");
        assert!(
            g.len() - before <= 12,
            "cleanup created {} nodes",
            g.len() - before
        );
        assert_eq!(report.stop, Stop::Saturated);
    }


    #[test]
    fn retry_preserves_cap_growth_and_fuel_exhaustion() {
        // Commutativity gives two ordered matches of the same identity.
        // The first cap is one, the second is two after two idle rounds.
        for (fuel, stop, rounds) in [(1000, Stop::Saturated, 4), (1, Stop::Iterations, 12)] {
            let mut graph = Graph::new();
            let rules = RuleSet::new("cap-retry", |i| {
                i.rewrites(Tier::Explore, &["swap: ?a + ?b => ?b + ?a"])
            });
            let engine = Engine::install(&mut graph, &[rules]).expect("identity");
            let sum = graph.parse("x + y").expect("sum");
            let budget = Budget {
                match_limit: 1,
                ban_length: 2,
                match_fuel: fuel,
                max_iterations: 12,
                ..Budget::default()
            };
            let report = engine.run(&mut graph, &[sum], &Env::symbolic(), &Saturate, &budget);
            assert_eq!(report.stop, stop);
            assert_eq!(report.iterations, rounds);
            assert_eq!(graph.validate(), Ok(()));
        }
    }

    #[test]
    fn idle_backoff_distinguishes_fuel_and_match_limits() {
        let mut states = RuleStates::new(2);
        assert_eq!(states.next_retry(2, true), None);
        states.entry(0).banned_until = 8;
        states.entry(0).fuel_exhausted_at = Some(2);
        assert_eq!(states.next_retry(2, true), Some(usize::MAX));
        assert_eq!(states.next_retry(2, false), Some(3));
        // A cap-limited search may progress and enable the other rule.
        states.entry(1).banned_until = 5;
        assert_eq!(states.next_retry(2, true), Some(5));
        assert_eq!(states.next_retry(5, true), Some(8));
        assert_eq!(states.next_retry(8, true), None);
    }

    #[test]
    fn explosive_rules_are_banned_but_the_run_still_terminates() {
        let mut g = Graph::new();
        let engine = Engine::install(&mut g, &[calculus()]).unwrap_or_else(|e| panic!("{e}"));
        let root = g
            .parse("(a + b) * (c + d) * (e + f) * (g + h)")
            .unwrap_or(NodeId::NONE);
        let budget = Budget {
            match_limit: 8,
            max_iterations: 12,
            ..Budget::default()
        };
        let report = engine.run(&mut g, &[root], &Env::symbolic(), &Saturate, &budget);
        assert!(report.iterations <= 12);
        assert_eq!(g.validate(), Ok(()));
        assert_eq!(g.conflicts(), []);
    }

    #[test]
    fn unrelated_terms_are_left_alone() {
        let mut g = Graph::new();
        let engine = Engine::install(&mut g, &[calculus()]).unwrap_or_else(|e| panic!("{e}"));
        let bystander = g.parse("diff(y^3, y)").unwrap_or(NodeId::NONE);
        let root = g.parse("diff(x^2, x)").unwrap_or(NodeId::NONE);
        engine.run(
            &mut g,
            &[root],
            &Env::symbolic(),
            &Saturate,
            &Budget::default(),
        );
        assert_eq!(
            g.class_size(g.find(bystander)),
            1,
            "only reachable classes are worked on"
        );
    }

    #[test]
    fn time_limit_is_honoured() {
        let mut g = Graph::new();
        let engine = Engine::install(&mut g, &[calculus()]).unwrap_or_else(|e| panic!("{e}"));
        let root = g
            .parse("(a + b) * (c + d) * (e + f)")
            .unwrap_or(NodeId::NONE);
        let budget = Budget {
            time_limit: Some(Duration::ZERO),
            ..Budget::default()
        };
        let report = engine.run(&mut g, &[root], &Env::symbolic(), &Saturate, &budget);
        assert!(matches!(report.stop, Stop::Time | Stop::Saturated));
        assert!(report.iterations <= 2);
    }

    #[test]
    fn plateau_stops_fruitless_exploration() {
        let mut g = Graph::new();
        let engine = Engine::install(&mut g, &[calculus()]).unwrap_or_else(|e| panic!("{e}"));
        let root = g
            .parse("(a + b) * (c + d) * (e + f)")
            .unwrap_or(NodeId::NONE);
        let budget = Budget {
            max_iterations: 50,
            patience: 2,
            ..Budget::default()
        };
        let report = engine.run(&mut g, &[root], &Env::symbolic(), &Saturate, &budget);
        assert_eq!(report.stop, Stop::Plateau);
        assert!(
            report.iterations <= 4,
            "ran {} iterations",
            report.iterations
        );
        assert_eq!(best(&mut g, root), "(a + b)*(c + d)*(e + f)");
    }

    /// A session registry: the built-in table plus what this session added,
    /// without touching the process-wide one.
    #[derive(Default)]
    struct SessionUnits {
        extra: Vec<crate::dim::UnitDef>,
    }

    impl crate::dim::UnitRegistry for SessionUnits {
        fn list(&self) -> Vec<crate::dim::UnitDef> {
            let mut units = crate::dim::units::all();
            units.extend(self.extra.iter().cloned());
            units.sort_by(|a, b| a.name.cmp(&b.name));
            units
        }

        fn lookup(
            &self,
            name: &str,
        ) -> Option<crate::dim::UnitDef> {
            self.extra
                .iter()
                .find(|u| u.name == name || u.aliases.iter().any(|a| a == name))
                .cloned()
                .or_else(|| crate::dim::units::lookup(name))
        }

        fn resolve(
            &self,
            expr: &str,
        ) -> Result<crate::dim::ResolvedUnit, crate::dim::DimError> {
            crate::dim::units::resolve(expr)
        }

        fn register(
            &mut self,
            unit: crate::dim::UnitDef,
        ) -> Result<(), crate::dim::DimError> {
            self.extra.push(unit);
            Ok(())
        }

        fn format(
            &self,
            dim: &crate::dim::DimTerm,
            value: &crate::kernel::value::Value,
        ) -> String {
            crate::dim::StandardRegistry.format(dim, value)
        }

        fn snapshot(&self) -> crate::dim::UnitRegistrySnapshot {
            let units = self.list();
            crate::dim::UnitRegistrySnapshot {
                hash: crate::kernel::codec::digest(&units),
                units,
            }
        }
    }

    #[test]
    fn the_manifest_lists_the_session_unit_registry() {
        let mut g = Graph::new();
        let mut engine = Engine::install(&mut g, &[calculus()]).unwrap_or_else(|e| panic!("{e}"));
        assert!(
            !engine.manifest().units.iter().any(|u| u.name == "furlong"),
            "nothing has registered it yet"
        );
        let mut units = SessionUnits::default();
        units
            .register(crate::dim::UnitDef::linear(
                "furlong",
                crate::kernel::signature::DimExpr::base("Length"),
                crate::dim::Scale::one(),
            ))
            .unwrap_or_else(|e| panic!("{e}"));
        engine.set_unit_registry(units);
        engine.refresh_manifest(&g);
        assert!(
            engine.manifest().units.iter().any(|u| u.name == "furlong"),
            "the session's registry must reach the manifest"
        );
        assert!(engine.manifest().verify());
    }

    #[test]
    fn engine_run_serial_and_parallel_match_deterministically() {
        use super::super::rule::Prepared;
        use super::super::rule::PreparedWork;

        struct Work(i64);
        impl PreparedWork for Work {
            fn run(self: Box<Self>) -> Box<dyn std::any::Any + Send> {
                Box::new(self.0.saturating_mul(2))
            }
        }

        struct TwoPhaseDouble(OpId);
        impl Kernel for TwoPhaseDouble {
            fn ops(&self) -> Vec<OpId> {
                vec![self.0]
            }

            fn reduce(
                &self,
                _cx: &mut Cx<'_>,
                _node: NodeId,
            ) -> Outcome {
                Outcome::Pass
            }

            fn revisit(&self) -> bool {
                true
            }

            fn two_phase(&self) -> bool {
                true
            }

            fn prepare(
                &self,
                cx: &mut Cx<'_>,
                node: NodeId,
            ) -> Prepared {
                if let Some(&arg) = cx.graph.children(node).first()
                    && let Some(n) = cx.graph.number_of(arg).and_then(Number::to_i64)
                {
                    return Prepared::Work(Box::new(Work(n)));
                }
                Prepared::Done(Outcome::Pass)
            }

            fn commit(
                &self,
                cx: &mut Cx<'_>,
                _node: NodeId,
                result: Box<dyn std::any::Any + Send>,
            ) -> Outcome {
                match result.downcast::<i64>() {
                    | Ok(v) => Outcome::Equal(cx.graph.num(Number::from(*v))),
                    | Err(_) => Outcome::Pass,
                }
            }
        }

        let make_set = || {
            RuleSet::new("par-det", |i| {
                let _tag = i.op(OpDescriptor::new("tag", Arity::Fixed(1)).flags(OpFlags::HEAVY))?;
                let dbl = i.op(OpDescriptor::new("dbl", Arity::Fixed(1)).flags(OpFlags::HEAVY))?;
                i.kernel("two-phase-dbl", Tier::Reduce, TwoPhaseDouble(dbl));
                i.kernel("fold", Tier::Normalize, Fold);
                i.rewrites(
                    Tier::Normalize,
                    &[
                        "untag: tag(?x) => ?x + 0",
                        "add-zero: ?x + 0 => ?x",
                        "mul-one: ?x * 1 => ?x",
                    ],
                )?;
                Ok(())
            })
        };

        let run_with_threads = |threads: usize| {
            let mut g = Graph::new();
            let set = make_set();
            let engine = Engine::install(&mut g, &[set]).unwrap_or_else(|e| panic!("{e}"));
            let tag_op = g.ops().lookup("tag").unwrap_or(OpId::NONE);
            let dbl_op = g.ops().lookup("dbl").unwrap_or(OpId::NONE);
            // Build >512 tagged & doubled candidates to exercise parallel batch search & two-phase commit.
            let mut layer: Vec<NodeId> = Vec::with_capacity(320);
            let one = g.num(Number::from(1));
            for k in 1_i64..=320 {
                let lit = g.num(Number::from(k));
                let tagged = g.node(tag_op, &[lit]);
                let doubled = g.node(dbl_op, &[tagged]);
                layer.push(g.node(core::MUL, &[doubled, one]));
            }
            while layer.len() > 1 {
                let mut next = Vec::with_capacity(layer.len().div_ceil(2));
                let mut i = 0_usize;
                while i < layer.len() {
                    if let (Some(&a), Some(&b)) = (layer.get(i), layer.get(i.saturating_add(1))) {
                        next.push(g.node(core::ADD, &[a, b]));
                    } else if let Some(&a) = layer.get(i) {
                        next.push(a);
                    }
                    i = i.saturating_add(2);
                }
                layer = next;
            }
            let acc = layer.first().copied().unwrap_or(one);
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap_or_else(|e| panic!("{e}"));
            let report = pool.install(|| {
                engine.run(
                    &mut g,
                    &[acc],
                    &Env::symbolic(),
                    &Saturate,
                    &Budget::default(),
                )
            });
            assert_eq!(g.validate(), Ok(()));
            (report, best(&mut g, acc))
        };

        let (r1, term1) = run_with_threads(1);
        let (r4, term4) = run_with_threads(4);
        assert_eq!(r1.stop, r4.stop);
        assert_eq!(r1.iterations, r4.iterations);
        assert_eq!(r1.unions, r4.unions);
        assert_eq!(r1.applied, r4.applied);
        assert_eq!(r1.solved, r4.solved);
        assert!(r1.solved);
        assert_eq!(term1, "102720");
        assert_eq!(term1, term4);
    }

    #[test]
    fn sharded_matching_reclaims_credit_for_skewed_ac_roots_in_order() {
        use crate::graph::Pat;
        let mut graph = Graph::new();
        let pattern = Rewrite {
            lhs: Pat::Node(core::ADD, vec![Pat::Var(0), Pat::Var(1)]),
            rhs: Pat::Var(0),
            guards: vec![],
            nvars: 2,
        };
        let a = graph.sym("a");
        let b = graph.sym("b");
        let small = graph.node(core::ADD, &[a, b]);
        let many = (0..20)
            .map(|i| graph.sym(&format!("v{i}")))
            .collect::<Vec<_>>();
        let large = graph.node(core::ADD, &many);
        let mut nodes = vec![small; 768];
        nodes.insert(115, large);
        let mut reference = Vec::new();
        let mut fuel = usize::MAX;
        for &root in &nodes {
            reference.extend(pattern.lhs.matches_bounded(
                &graph,
                root,
                pattern.nvars,
                usize::MAX,
                &mut fuel,
            ));
        }
        let spent = usize::MAX.saturating_sub(fuel);
        let count = reference.len();
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        let run = |budget, cap| {
            pool.install(|| {
                pattern.search_sharded(
                    &graph,
                    &nodes,
                    budget,
                    cap,
                    &mut super::super::pattern::MatchScratch::default(),
                )
            })
        };
        let Search::Found(actual) = run(spent.saturating_add(1), count.saturating_add(1)) else {
            panic!("local ceilings must not cause a global ban");
        };
        assert_eq!(actual, reference);
        assert!(matches!(run(spent, usize::MAX), Search::OutOfFuel));
        assert!(matches!(run(usize::MAX, count), Search::Banned));
        assert!(matches!(run(0, usize::MAX), Search::OutOfFuel));
    }
}
