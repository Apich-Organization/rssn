//! The graph store: a hash-consed DAG whose nodes are threaded into
//! equivalence classes by intrusive circular lists.
//!
//! # Two layers over one arena
//!
//! 1. **The DAG (structural layer).** Every node is a concrete term. Its
//!    children are concrete nodes. Building the same term twice returns the
//!    same [`NodeId`], so memory is shared maximally and construction is
//!    O(arity).
//! 2. **The e-graph (congruence layer).** Nodes proven equal are linked into
//!    a *ring*: each node stores the id of the next member of its class, and
//!    a union splices two rings in O(1) without copying anything. A
//!    union-find gives the canonical [`ClassId`]; a second hash table keyed
//!    by *canonical* children maintains congruence closure (`a = b` implies
//!    `f(a) = f(b)`).
//!
//! Parent pointers are intrusive singly linked lists as well ("use lists"),
//! concatenated in O(1) on union. [`Graph::rebuild`] rekeys only users
//! of the displaced representative. Closed intervals in the append-only
//! lists survive later concatenations, even in cyclic classes.
//!
//! Nodes whose canonical form coincides with an older node of the same class
//! are flagged *redundant*: they stay valid concrete terms but are skipped
//! by matching, so the e-graph never processes the same e-node twice.

mod rebuild;

use rebuild::UseSpan;
use std::cmp::Ordering;
use std::collections::HashMap;
use std::hash::BuildHasherDefault;
use std::hash::Hasher;
use std::sync::OnceLock;

use super::facts::Facts;
use super::id::ClassId;
use super::id::FastMap;
use super::id::NodeId;
use super::id::OpId;
use super::id::PayloadId;
use super::id::SymbolId;
use super::id::to_u32;
use super::number::Number;
use super::op::OpFlags;
use super::op::OpTable;
use super::op::core;
use super::payload::Interner;
use super::payload::Payload;

/// A hasher for keys that already are well-mixed 64-bit hashes.
#[derive(Default)]
pub(crate) struct PassThrough(u64);

impl Hasher for PassThrough {
    fn finish(&self) -> u64 {
        self.0
    }

    fn write(
        &mut self,
        bytes: &[u8],
    ) {
        for &b in bytes {
            self.0 = mix(self.0, u64::from(b));
        }
    }

    fn write_u64(
        &mut self,
        value: u64,
    ) {
        self.0 = value;
    }
}

type HashTable = HashMap<u64, NodeId, BuildHasherDefault<PassThrough>>;

#[inline]
const fn mix(
    h: u64,
    x: u64,
) -> u64 {
    (h.rotate_left(5) ^ x).wrapping_mul(0x517c_c1b7_2722_0a95)
}

fn hash_key(
    op: OpId,
    payload: PayloadId,
    children: &[u32],
) -> u64 {
    let mut h = mix(0x9e37_79b9_7f4a_7c15, u64::from(op.0));
    h = mix(h, u64::from(payload.0));
    for &c in children {
        h = mix(h, u64::from(c));
    }
    // Final avalanche so that the low bits used by the table are good.
    h ^= h >> 32;
    h.wrapping_mul(0xd6e8_feb8_6659_fd93)
}

/// A numeric enclosure `mid ± rad` attached to a class as a *witness*.
///
/// Approximations are deliberately not e-nodes: `∫₀¹ x² dx` and `0.3333333`
/// are not identical, so merging them would poison congruence closure. A
/// witness records what numeric kernels found out about a class while
/// leaving its exact members untouched.
///
/// A witness is not automatically a rigorous enclosure. Literals and
/// environment bindings are exact; the arithmetic in this file is outward
/// rounded, so it maps rigorous enclosures to rigorous enclosures; but the
/// numeric kernels that report [`Outcome::Approx`](super::rule::Outcome)
/// supply convergence *estimates*. Sign facts therefore never rest on a
/// witness (see [`Graph::facts`]); use [`Graph::approx_interval`] when a
/// certificate is needed.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct Ball {
    /// Centre of the enclosure.
    pub mid: f64,
    /// Radius: an error estimate, not a rigorous bound unless a kernel says
    /// so.
    pub rad: f64,
}

// The arithmetic below is deliberately inherent rather than `std::ops`: the
// method names carry the enclosure semantics (`add` is outward-rounded on the
// closed interval, `div` returns `ENTIRE` on a zero-containing divisor), which
// operator syntax would hide. Call sites read as interval operations.
#[allow(
    clippy::should_implement_trait,
    reason = "helper signature differs from standard trait semantics"
)]
impl Ball {
    /// The whole line: no finite enclosure is available.
    pub const ENTIRE: Self = Self {
        mid: 0.0,
        rad: f64::INFINITY,
    };

    /// An enclosure with zero radius.
    #[must_use]
    pub const fn exact(mid: f64) -> Self {
        Self { mid, rad: 0.0 }
    }

    /// Whether zero is certainly outside the enclosure.
    #[must_use]
    pub fn excludes_zero(&self) -> bool {
        self.mid.abs() > self.rad
    }

    /// The real interval the ball stands for, widened outward by one ulp at
    /// each end.
    ///
    /// A NaN centre or radius means "no information" and gives the whole
    /// line; an infinite radius does the same.
    #[must_use]
    pub fn bounds(self) -> (f64, f64) {
        if self.mid.is_nan() || self.rad.is_nan() {
            return (f64::NEG_INFINITY, f64::INFINITY);
        }
        let lo = (self.mid - self.rad).next_down();
        let hi = (self.mid + self.rad).next_up();
        (lo, hi)
    }

    /// The ball enclosing the interval `[lo, hi]`, or `None` when the bounds
    /// are NaN or reversed.
    ///
    /// The construction rounds the centre to a float and the radius upward,
    /// so the returned ball contains the whole interval. Bounds at infinity
    /// give [`Ball::ENTIRE`], which is still a valid (vacuous) enclosure.
    #[must_use]
    pub fn from_interval(
        lo: f64,
        hi: f64,
    ) -> Option<Self> {
        if lo.is_nan() || hi.is_nan() || lo > hi {
            return None;
        }
        if !lo.is_finite() || !hi.is_finite() {
            return Some(Self::ENTIRE);
        }
        let mid = f64::midpoint(lo, hi);
        if mid.is_nan() {
            return Some(Self::ENTIRE);
        }
        let rad = (mid - lo).next_up().max((hi - mid).next_up());
        Some(Self { mid, rad })
    }

    /// Like [`Ball::from_interval`] but total; unusable bounds widen to
    /// [`Ball::ENTIRE`].
    fn from_bounds(
        lo: f64,
        hi: f64,
    ) -> Self {
        Self::from_interval(lo, hi).unwrap_or(Self::ENTIRE)
    }

    /// `self + other`, outward rounded.
    ///
    /// If the operands enclose the exact values then so does the result:
    /// every operation here is a *sound* map of enclosures to enclosures.
    #[must_use]
    pub fn add(
        self,
        other: Self,
    ) -> Self {
        let (a_lo, a_hi) = self.bounds();
        let (b_lo, b_hi) = other.bounds();
        Self::from_bounds((a_lo + b_lo).next_down(), (a_hi + b_hi).next_up())
    }

    /// `self - other`, outward rounded.
    #[must_use]
    pub fn sub(
        self,
        other: Self,
    ) -> Self {
        self.add(other.neg())
    }

    /// `-self`.
    #[must_use]
    pub fn neg(self) -> Self {
        Self {
            mid: -self.mid,
            rad: self.rad,
        }
    }

    /// `self * other`, outward rounded.
    #[must_use]
    pub fn mul(
        self,
        other: Self,
    ) -> Self {
        let (a_lo, a_hi) = self.bounds();
        let (b_lo, b_hi) = other.bounds();
        let products = [a_lo * b_lo, a_lo * b_hi, a_hi * b_lo, a_hi * b_hi];
        if products.iter().any(|p| p.is_nan()) {
            return Self::ENTIRE;
        }
        Self::from_bounds(
            products
                .iter()
                .copied()
                .fold(f64::INFINITY, f64::min)
                .next_down(),
            products
                .iter()
                .copied()
                .fold(f64::NEG_INFINITY, f64::max)
                .next_up(),
        )
    }

    /// `self / other`, outward rounded.
    ///
    /// A divisor whose enclosure contains zero has no finite enclosure, so
    /// the result is [`Ball::ENTIRE`]; this is the interval convention, not
    /// a NaN.
    #[must_use]
    pub fn div(
        self,
        other: Self,
    ) -> Self {
        let (b_lo, b_hi) = other.bounds();
        if b_lo <= 0.0 && b_hi >= 0.0 {
            return Self::ENTIRE;
        }
        let recip = Self::from_bounds((1.0 / b_hi).next_down(), (1.0 / b_lo).next_up());
        self.mul(recip)
    }

    /// `self^n` for a machine-sized integer, outward rounded.
    #[must_use]
    pub fn powi(
        self,
        n: i32,
    ) -> Self {
        if n == 0 {
            return Self::exact(1.0);
        }
        if n < 0 {
            return Self::exact(1.0).div(self.powi(n.saturating_neg()));
        }
        let (lo, hi) = self.bounds();
        let (a, b) = (lo.powi(n), hi.powi(n));
        if n % 2 == 0 {
            if lo <= 0.0 && hi >= 0.0 {
                Self::from_bounds(0.0, a.max(b))
            } else {
                Self::from_bounds(a.min(b), a.max(b))
            }
        } else {
            Self::from_bounds(a, b)
        }
    }

    /// The strict sign the ball certifies: `Some(Greater)` when it lies
    /// entirely above zero, `Some(Less)` when entirely below, `None` when
    /// zero is a possible value.
    #[must_use]
    pub fn sign(self) -> Option<Ordering> {
        let (lo, hi) = self.bounds();
        if lo > 0.0 {
            Some(Ordering::Greater)
        } else if hi < 0.0 {
            Some(Ordering::Less)
        } else {
            None
        }
    }
}

/// Largest operand count produced by flattening at construction.
const MAX_FLAT_ARITY: usize = 64;
const REDUNDANT: u8 = 1;
const NO_USE: u32 = u32::MAX;

#[derive(Clone, Debug)]
struct Node {
    op: OpId,
    payload: PayloadId,
    child_start: u32,
    child_len: u32,
    /// Union-find parent.
    parent: NodeId,
    /// Next member of the class ring.
    ring_next: NodeId,
    /// Next node in the structural hash bucket.
    struct_next: NodeId,
    /// Next node in the congruence hash bucket.
    memo_next: NodeId,
    /// Hash under which this node currently sits in the congruence table.
    chash: u64,
    /// Visit stamp used to deduplicate use-list walks.
    stamp: u32,
    flags: u8,
}

#[derive(Copy, Clone, Debug)]
struct UseCell {
    node: NodeId,
    next: u32,
}

/// Per-class analysis data. Only meaningful at class representatives.
#[derive(Clone, Debug)]
struct ClassData {
    size: u32,
    uses_head: u32,
    uses_tail: u32,
    /// Payload of the literal number this class is equal to, if known.
    konst: PayloadId,
    /// Sorted symbols the class may depend on.
    free: Vec<SymbolId>,
    approx: Option<Ball>,
    /// Concrete term that must be returned for this class, if any.
    pin: NodeId,
    /// A childless member (literal, symbol, nullary operator), if any.
    leaf: NodeId,
    /// The graph epoch of the last change to this class: a new member, a
    /// union, or a change of its analysis data (see [`Graph::epoch`]).
    touched: u64,
}

/// The expression graph. See the [module documentation](self).
///
/// # Cloning
///
/// Cloning gives a request a private workspace. The operator table and
/// dimension arena remain shared until a mutation copies them. User-defined
/// base dimensions and operator registrations then stay local to the request.
#[derive(Debug)]
pub struct Graph {
    ops: std::sync::Arc<OpTable>,
    interner: Interner,
    nodes: Vec<Node>,
    classes: Vec<ClassData>,
    child_pool: Vec<NodeId>,
    uses: Vec<UseCell>,
    structural: HashTable,
    memo: HashTable,
    /// Built on demand for inspection and sort tracing.
    by_op: OnceLock<FastMap<OpId, Vec<NodeId>>>,
    pending: Vec<UseSpan>,
    analysis_pending: Vec<UseSpan>,
    stamp: u32,
    class_count: usize,
    unions: u64,
    conflicts: Vec<(Number, Number)>,
    domain_errors: FastMap<NodeId, String>,
    scratch: Vec<u32>,
    /// Reused operand buffer of [`Graph::try_node`].
    operands: Vec<NodeId>,
    assumptions: FastMap<SymbolId, Facts>,
    pub(super) deduction: Option<std::sync::Arc<crate::deduction::Context>>,
    pub(super) point_context: Option<(NodeId, std::sync::Arc<crate::deduction::Context>)>,
    pub(super) proved_equalities:
        Vec<(crate::deduction::Comparison, crate::deduction::Certificate)>,
    pub(super) proof_roots: Vec<NodeId>,
    pub(super) proof_members: OnceLock<super::id::FastSet<NodeId>>,
    pub(super) proof_trace: Option<super::proof_trace::ProofTrace>,
    pub(super) certified_search: bool,
    scoped_search: Option<ScopedSearch>,
    /// Interned base dimensions, exponent atoms and dimension variables.
    pub(crate) dims: std::sync::Arc<std::sync::RwLock<crate::graph::dim::DimArena>>,
    /// Declared dimensions of symbols.
    pub(crate) dim_assumptions: HashMap<SymbolId, crate::graph::dim::DimTerm>,
    /// Sums whose terms print lowest degree first: the truncated series of
    /// `taylor` / `laurent`. A print hint only; it never changes a value.
    ascending: super::id::FastSet<NodeId>,
    /// Modification clock; see [`Graph::epoch`].
    epoch: u64,
    /// Bumped by every change that can alter a derived fact: a union, an
    /// assumption, or write access to the operator table (attributes).
    revision: u64,
    /// Answers of [`Graph::facts`] at `revision`, by root class.
    pub(super) facts_cache: FactsCache,
    /// Alpha-equivalence buckets for binder-headed e-nodes.
    alpha_binders: FastMap<u64, Vec<NodeId>>,
    /// Canonical `true` literal node, lazily initialized.
    true_node: NodeId,
    /// Canonical `false` literal node, lazily initialized.
    false_node: NodeId,
}

/// Free-slot signature carried by an e-class.
#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct SlotSignature {
    /// Sorted free symbol slots that the e-class may depend on.
    pub free: Vec<SymbolId>,
}

/// Memoised [`Graph::facts`] answers; valid while the revision is unchanged.
///
/// Guards such as `positive(?a)` ask for facts during (possibly parallel)
/// matching against a frozen graph, so the cache sits behind a lock.
#[derive(Debug, Default)]
pub(super) struct FactsCache {
    pub(super) table: std::sync::RwLock<(u64, super::id::FastMap<u32, Facts>)>,
}

/// Work shared by the root and every speculative branch of one request.
#[derive(Debug)]
struct ScopedSearch {
    remaining: std::sync::Arc<std::sync::atomic::AtomicUsize>,
    attempted: super::id::FastSet<NodeId>,
}

impl Default for ScopedSearch {
    fn default() -> Self {
        Self {
            remaining: std::sync::Arc::new(std::sync::atomic::AtomicUsize::new(8)),
            attempted: super::id::FastSet::default(),
        }
    }
}

impl Clone for Graph {
    /// A shallow clone with copy-on-write for the two shared tables.
    ///
    /// `ops` and `dims` are `Arc`s: a clone shares them until one side
    /// mutates, at which point `Arc::make_mut` gives the mutator its own copy.
    /// That keeps the two properties that matter at once — a request cannot
    /// leak a base dimension into the template it was cloned from, and a
    /// request that never defines one does not pay for a copy of the arena.
    fn clone(&self) -> Self {
        Self {
            ops: std::sync::Arc::clone(&self.ops),
            interner: self.interner.clone(),
            nodes: self.nodes.clone(),
            classes: self.classes.clone(),
            child_pool: self.child_pool.clone(),
            uses: self.uses.clone(),
            structural: self.structural.clone(),
            memo: self.memo.clone(),
            by_op: OnceLock::new(),
            pending: self.pending.clone(),
            analysis_pending: self.analysis_pending.clone(),
            stamp: self.stamp,
            class_count: self.class_count,
            unions: self.unions,
            conflicts: self.conflicts.clone(),
            domain_errors: self.domain_errors.clone(),
            scratch: Vec::new(),
            operands: Vec::new(),
            assumptions: self.assumptions.clone(),
            deduction: self.deduction.clone(),
            point_context: self.point_context.clone(),
            proved_equalities: self.proved_equalities.clone(),
            proof_roots: self.proof_roots.clone(),
            proof_members: OnceLock::new(),
            proof_trace: self.proof_trace.clone(),
            certified_search: self.certified_search,
            scoped_search: self.deduction.as_ref().map(|_| ScopedSearch::default()),
            // Shared until written; see the note on this impl.
            dims: std::sync::Arc::clone(&self.dims),
            dim_assumptions: self.dim_assumptions.clone(),
            ascending: self.ascending.clone(),
            epoch: self.epoch,
            revision: self.revision,
            facts_cache: FactsCache::default(),
            alpha_binders: self.alpha_binders.clone(),
            true_node: self.true_node,
            false_node: self.false_node,
        }
    }
}

impl Default for Graph {
    fn default() -> Self {
        Self::new()
    }
}

impl Graph {
    /// Creates an empty graph with the core operators.
    #[must_use]
    pub fn new() -> Self {
        Self::with_ops(OpTable::new())
    }

    /// Creates an empty graph using a prepared operator table.
    #[must_use]
    pub fn with_ops(ops: OpTable) -> Self {
        Self::with_shared_ops(std::sync::Arc::new(ops))
    }

    fn with_shared_ops(ops: std::sync::Arc<OpTable>) -> Self {
        Self {
            ops,
            interner: Interner::default(),
            nodes: Vec::new(),
            classes: Vec::new(),
            child_pool: Vec::new(),
            uses: Vec::new(),
            structural: HashTable::default(),
            memo: HashTable::default(),
            by_op: OnceLock::new(),
            pending: Vec::new(),
            analysis_pending: Vec::new(),
            stamp: 0,
            class_count: 0,
            unions: 0,
            conflicts: Vec::new(),
            domain_errors: FastMap::default(),
            scratch: Vec::new(),
            operands: Vec::new(),
            assumptions: FastMap::default(),
            deduction: None,
            point_context: None,
            proved_equalities: Vec::new(),
            proof_roots: Vec::new(),
            proof_members: OnceLock::new(),
            proof_trace: None,
            certified_search: false,
            scoped_search: None,
            dims: std::sync::Arc::new(std::sync::RwLock::new(crate::graph::dim::DimArena::new())),
            dim_assumptions: HashMap::new(),
            ascending: super::id::FastSet::default(),
            epoch: 1,
            revision: 0,
            facts_cache: FactsCache::default(),
            alpha_binders: FastMap::default(),
            true_node: NodeId::NONE,
            false_node: NodeId::NONE,
        }
    }

    // ------------------------------------------------------------------
    // Modification epochs
    // ------------------------------------------------------------------

    /// Revision of everything [`Graph::facts`] reads; see the field.
    #[must_use]
    pub(super) const fn revision(&self) -> u64 {
        self.revision
    }

    /// The current modification epoch.
    ///
    /// Every change to a class — a new member, a union, new analysis data,
    /// a witness or a pin — stamps the class with the current epoch
    /// ([`Graph::touched`]). A scheduler that searched the graph at epoch
    /// `e` and then called [`Graph::advance_epoch`] knows that a class with
    /// `touched(c) <= e` is exactly as it was during that search, which is
    /// what makes incremental (semi-naive) rule matching possible.
    #[must_use]
    pub const fn epoch(&self) -> u64 {
        self.epoch
    }

    /// Starts a new epoch and returns it. Changes made from now on are
    /// stamped with the new value.
    pub const fn advance_epoch(&mut self) -> u64 {
        self.epoch = self.epoch.saturating_add(1);
        self.epoch
    }

    /// The epoch of the last change to the class of `node`.
    #[must_use]
    pub fn touched(
        &self,
        node: NodeId,
    ) -> u64 {
        self.c(self.find(node)).touched
    }

    fn touch(
        &mut self,
        class: ClassId,
    ) {
        let epoch = self.epoch;
        self.c_mut(class).touched = epoch;
    }

    // ------------------------------------------------------------------
    // Registries
    // ------------------------------------------------------------------

    /// The operator table.
    #[must_use]
    pub fn ops(&self) -> &OpTable {
        &self.ops
    }

    /// Mutable access to the operator table, for registering operators.
    ///
    /// The table is shared copy-on-write: registering into a graph that was
    /// cloned from a template gives this graph its own table and leaves the
    /// template alone.
    pub fn ops_mut(&mut self) -> &mut OpTable {
        self.revision = self.revision.wrapping_add(1);
        std::sync::Arc::make_mut(&mut self.ops)
    }

    /// The payload and symbol interner.
    #[must_use]
    pub const fn interner(&self) -> &Interner {
        &self.interner
    }

    /// Mutable access to the interner.
    pub const fn interner_mut(&mut self) -> &mut Interner {
        &mut self.interner
    }

    // ------------------------------------------------------------------
    // Node accessors
    // ------------------------------------------------------------------

    #[inline]
    fn n(
        &self,
        id: NodeId,
    ) -> &Node {
        match self.nodes.get(id.index()) {
            | Some(n) => n,
            | None => foreign_node(id),
        }
    }

    #[inline]
    fn n_mut(
        &mut self,
        id: NodeId,
    ) -> &mut Node {
        match self.nodes.get_mut(id.index()) {
            | Some(n) => n,
            | None => foreign_node(id),
        }
    }

    #[inline]
    fn c(
        &self,
        id: ClassId,
    ) -> &ClassData {
        match self.classes.get(id.index()) {
            | Some(c) => c,
            | None => foreign_node(NodeId(id.0)),
        }
    }

    #[inline]
    fn c_mut(
        &mut self,
        id: ClassId,
    ) -> &mut ClassData {
        match self.classes.get_mut(id.index()) {
            | Some(c) => c,
            | None => foreign_node(NodeId(id.0)),
        }
    }

    /// Whether `id` names a node of this graph.
    ///
    /// A handle from another graph in the same session is a valid `NodeId`
    /// with no node here; indexing would panic, so a caller that did not
    /// create the id itself asks first.
    #[must_use]
    pub fn contains(
        &self,
        id: NodeId,
    ) -> bool {
        self.nodes.get(id.index()).is_some()
    }

    /// Operator of a node.
    #[must_use]
    pub fn op(
        &self,
        id: NodeId,
    ) -> OpId {
        self.n(id).op
    }

    /// Concrete children of a node.
    #[must_use]
    pub fn children(
        &self,
        id: NodeId,
    ) -> &[NodeId] {
        let n = self.n(id);
        let start = n.child_start as usize;
        self.child_pool
            .get(start..start.saturating_add(n.child_len as usize))
            .unwrap_or(&[])
    }

    /// Payload of a leaf node.
    #[must_use]
    pub fn payload(
        &self,
        id: NodeId,
    ) -> Option<&Payload> {
        self.interner.get(self.n(id).payload)
    }

    /// The literal number held by this very node, if it is a numeric leaf.
    #[must_use]
    pub fn as_number(
        &self,
        id: NodeId,
    ) -> Option<&Number> {
        match self.payload(id) {
            | Some(Payload::Num(n)) if self.n(id).op == core::LIT => Some(n),
            | _ => None,
        }
    }

    /// The symbol held by this very node, if it is a symbol leaf.
    #[must_use]
    pub fn as_symbol(
        &self,
        id: NodeId,
    ) -> Option<SymbolId> {
        match self.payload(id) {
            | Some(Payload::Sym(s)) if self.n(id).op == core::SYM => Some(*s),
            | _ => None,
        }
    }

    /// Whether the node duplicates an older e-node of its class. Redundant
    /// nodes are skipped by [`Graph::enodes`].
    #[must_use]
    pub fn is_redundant(
        &self,
        id: NodeId,
    ) -> bool {
        self.n(id).flags & REDUNDANT != 0
    }

    /// Number of concrete nodes.
    #[must_use]
    pub const fn len(&self) -> usize {
        self.nodes.len()
    }

    /// Whether the graph holds no nodes.
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.nodes.is_empty()
    }

    /// Number of equivalence classes.
    #[must_use]
    pub const fn class_count(&self) -> usize {
        self.class_count
    }

    /// Free-slot symbols that `class` may depend on.
    #[must_use]
    pub fn free_slots(
        &self,
        class: ClassId,
    ) -> &[SymbolId] {
        self.free_symbols(class)
    }

    /// The full free-slot signature of `class`.
    #[must_use]
    pub fn slot_signature(
        &self,
        class: ClassId,
    ) -> SlotSignature {
        SlotSignature {
            free: self.free_symbols(class).to_vec(),
        }
    }

    /// Interns a boolean literal (`true` or `false`) in the co-graph.
    pub fn bool(
        &mut self,
        value: bool,
    ) -> NodeId {
        let payload = self.interner.payload(Payload::Bool(value));
        let id = self.intern(core::LIT, payload, &[]);
        if value {
            self.true_node = id;
        } else {
            self.false_node = id;
        }
        id
    }

    /// Returns the canonical `true` literal node, creating it if needed.
    pub fn true_node(&mut self) -> NodeId {
        if self.true_node.is_none() {
            self.bool(true)
        } else {
            self.true_node
        }
    }

    /// Returns the canonical `false` literal node, creating it if needed.
    pub fn false_node(&mut self) -> NodeId {
        if self.false_node.is_none() {
            self.bool(false)
        } else {
            self.false_node
        }
    }

    /// Returns the canonical `true` literal node if already interned.
    #[must_use]
    pub(crate) const fn find_true_node(&self) -> NodeId {
        self.true_node
    }

    /// Returns the canonical `false` literal node if already interned.
    #[allow(dead_code, reason = "retained for graph inspection and tests")]
    #[must_use]
    pub(crate) const fn find_false_node(&self) -> NodeId {
        self.false_node
    }

    /// Whether `node` has been merged into the canonical `True` e-class.
    #[must_use]
    pub fn is_true(
        &self,
        node: NodeId,
    ) -> bool {
        !node.is_none() && !self.true_node.is_none() && self.same(node, self.true_node)
    }

    /// Whether `node` has been merged into the canonical `False` e-class.
    #[must_use]
    pub fn is_false(
        &self,
        node: NodeId,
    ) -> bool {
        !node.is_none() && !self.false_node.is_none() && self.same(node, self.false_node)
    }

    /// Merges a proposition node into the canonical `True` e-class.
    pub fn assert_prop_true(
        &mut self,
        prop: NodeId,
    ) -> bool {
        let t = self.true_node();
        self.union(prop, t)
    }

    /// Merges a proposition node into the canonical `False` e-class.
    pub fn assert_prop_false(
        &mut self,
        prop: NodeId,
    ) -> bool {
        let f = self.false_node();
        self.union(prop, f)
    }

    /// Number of successful unions performed so far. Schedulers use the
    /// difference between two readings to detect a fixpoint.
    #[must_use]
    pub const fn union_count(&self) -> u64 {
        self.unions
    }

    /// Pairs of distinct literal numbers that were proven equal. A non-empty
    /// result means an unsound rule fired; the graph must not be trusted.
    #[must_use]
    pub fn conflicts(&self) -> &[(Number, Number)] {
        &self.conflicts
    }

    /// Records that reducing `node` failed because inputs fell outside the
    /// operator's domain. Cleared automatically if `node` later reduces.
    #[allow(clippy::single_call_fn, reason = "factored helper for readability")]
    pub(crate) fn record_domain_error(
        &mut self,
        node: NodeId,
        message: String,
    ) {
        self.domain_errors.insert(node, message);
    }

    /// Clears any recorded domain error for `node` and its equivalence class.
    #[allow(clippy::single_call_fn, reason = "factored helper for readability")]
    pub(crate) fn clear_domain_error(
        &mut self,
        node: NodeId,
    ) {
        self.domain_errors.remove(&node);
        let class = self.find(node);
        let members: Vec<NodeId> = self.members(class).collect();
        for member in members {
            self.domain_errors.remove(&member);
        }
    }

    /// Whether any node in the graph recorded a domain error.
    #[must_use]
    #[allow(clippy::single_call_fn, reason = "factored helper for readability")]
    pub(crate) fn has_domain_errors(&self) -> bool {
        !self.domain_errors.is_empty()
    }

    /// Recorded domain error for `node` or any member in its equivalence class.
    #[must_use]
    #[allow(clippy::single_call_fn, reason = "factored helper for readability")]
    pub(crate) fn class_domain_error(
        &self,
        node: NodeId,
    ) -> Option<&str> {
        if let Some(message) = self.domain_errors.get(&node) {
            return Some(message.as_str());
        }
        let class = self.find(node);
        self.members(class)
            .find_map(|member| self.domain_errors.get(&member).map(String::as_str))
    }

    /// All nodes built with `op`, in creation order (including redundant
    /// ones). The first query builds an index from the existing nodes.
    #[must_use]
    pub fn nodes_with_op(
        &self,
        op: OpId,
    ) -> &[NodeId] {
        self.operator_index().get(&op).map_or(&[], Vec::as_slice)
    }

    /// The operators with concrete nodes, in registration order, with their
    /// corresponding node slices. Sort tracing visits only these operators.
    pub(crate) fn operator_nodes(&self) -> Vec<(OpId, &[NodeId])> {
        let mut groups: Vec<_> = self
            .operator_index()
            .iter()
            .map(|(&op, nodes)| (op, nodes.as_slice()))
            .collect();
        groups.sort_unstable_by_key(|(op, _)| *op);
        groups
    }

    fn operator_index(&self) -> &FastMap<OpId, Vec<NodeId>> {
        self.by_op.get_or_init(|| {
            let mut index = FastMap::<OpId, Vec<NodeId>>::default();
            for (id, node) in self.nodes.iter().enumerate() {
                index.entry(node.op).or_default().push(NodeId(to_u32(id)));
            }
            index
        })
    }

    // ------------------------------------------------------------------
    // Classes
    // ------------------------------------------------------------------

    /// Canonical class of a node.
    #[must_use]
    pub fn find(
        &self,
        id: NodeId,
    ) -> ClassId {
        let mut cur = id;
        loop {
            let parent = self.n(cur).parent;
            if parent == cur {
                return ClassId(cur.0);
            }
            cur = parent;
        }
    }

    fn find_compress(
        &mut self,
        id: NodeId,
    ) -> NodeId {
        let mut cur = id;
        loop {
            let parent = self.n(cur).parent;
            if parent == cur {
                return cur;
            }
            let grand = self.n(parent).parent;
            self.n_mut(cur).parent = grand;
            cur = grand;
        }
    }

    /// Whether two nodes are known to be equal.
    #[must_use]
    pub fn same(
        &self,
        a: NodeId,
        b: NodeId,
    ) -> bool {
        self.find(a) == self.find(b)
    }

    /// All concrete members of a class, redundant ones included.
    pub fn members(
        &self,
        class: ClassId,
    ) -> impl Iterator<Item = NodeId> + '_ {
        let start = NodeId(self.find(NodeId(class.0)).0);
        let mut cur = Some(start);
        std::iter::from_fn(move || {
            let id = cur?;
            let next = self.n(id).ring_next;
            cur = (next != start).then_some(next);
            Some(id)
        })
    }

    /// The e-nodes of a class: what rules match against and extraction
    /// chooses from.
    ///
    /// Redundant members are skipped. A class that contains a *leaf* (a
    /// literal, a symbol, a nullary operator) exposes only that leaf: once
    /// something is known to equal `x` or `2`, its other spellings can
    /// never be a better answer, and matching through them (`x = x^1 =
    /// (x^1)^1 = ...`) is what makes naive saturation explode.
    pub fn enodes(
        &self,
        class: ClassId,
    ) -> impl Iterator<Item = NodeId> + '_ {
        let root = NodeId(self.find(NodeId(class.0)).0);
        let leaf = self.c(ClassId(root.0)).leaf;
        if leaf.is_none() {
            Enodes {
                graph: self,
                leaf: None,
                next: Some(root),
                start: root,
            }
        } else {
            Enodes {
                graph: self,
                leaf: Some(leaf),
                next: None,
                start: root,
            }
        }
    }

    /// Iterates every non-redundant e-node in `class`, even when the class
    /// contains a leaf (used by proposition co-graph and property propagation).
    pub(crate) fn ring_enodes(
        &self,
        class: ClassId,
    ) -> impl Iterator<Item = NodeId> + '_ {
        let root = NodeId(self.find(NodeId(class.0)).0);
        Enodes {
            graph: self,
            leaf: None,
            next: Some(root),
            start: root,
        }
    }

    /// Whether `id` is currently an e-node of its class (see
    /// [`Graph::enodes`]).
    #[must_use]
    pub fn is_enode(
        &self,
        id: NodeId,
    ) -> bool {
        let leaf = self.c(self.find(id)).leaf;
        if leaf.is_none() {
            !self.is_redundant(id)
        } else {
            leaf == id
        }
    }

    /// Number of concrete members of a class.
    #[must_use]
    pub fn class_size(
        &self,
        class: ClassId,
    ) -> usize {
        self.c(self.find(NodeId(class.0))).size as usize
    }

    /// The literal number this class is known to equal.
    #[must_use]
    pub fn class_number(
        &self,
        class: ClassId,
    ) -> Option<&Number> {
        match self.interner.get(self.c(self.find(NodeId(class.0))).konst) {
            | Some(Payload::Num(n)) => Some(n),
            | _ => None,
        }
    }

    /// Shorthand for [`Graph::class_number`] of a node's class.
    #[must_use]
    pub fn number_of(
        &self,
        id: NodeId,
    ) -> Option<&Number> {
        self.class_number(self.find(id))
    }

    /// Sorted set of symbols the class may depend on.
    ///
    /// This is an over-approximation that only shrinks: when two classes
    /// are merged the intersection is kept, because a value equal to an
    /// expression without `x` does not depend on `x`.
    #[must_use]
    pub fn free_symbols(
        &self,
        class: ClassId,
    ) -> &[SymbolId] {
        &self.c(self.find(NodeId(class.0))).free
    }

    /// Whether the class may depend on `symbol`.
    #[must_use]
    pub fn depends_on(
        &self,
        class: ClassId,
        symbol: SymbolId,
    ) -> bool {
        self.free_symbols(class).binary_search(&symbol).is_ok()
    }

    /// The numeric witness of a class.
    #[must_use]
    pub fn approx(
        &self,
        class: ClassId,
    ) -> Option<Ball> {
        let root = self.find(NodeId(class.0));
        if let Some(n) = self.class_number(root) {
            let value = n.to_f64();
            // An exact number outside the binary64 range has no honest
            // witness: `inf` would let `atan2(10^400, 2*10^400)` read as
            // `atan2(inf, inf)`. Such classes are left to rewrites that
            // rescale them back into range.
            if value.is_finite() || !n.is_exact() {
                return Some(Ball::exact(value));
            }
            return self.c(root).approx;
        }
        self.c(root).approx
    }

    /// Records a numeric witness, keeping the tighter one if the class
    /// already has one. Returns `true` when the stored witness changed.
    pub fn set_approx(
        &mut self,
        class: ClassId,
        ball: Ball,
    ) -> bool {
        let root = self.find(NodeId(class.0));
        let epoch = self.epoch;
        let data = self.c_mut(root);
        match data.approx {
            | Some(old) if old.rad <= ball.rad => false,
            | _ => {
                data.approx = Some(ball);
                data.touched = epoch;
                true
            },
        }
    }

    /// Pins `term` as *the* answer of its class.
    ///
    /// Some identity transformations exist only to choose a form: `expand`,
    /// `factor`, `collect`. Their result is equal to many cheaper terms, so
    /// cost-based extraction would undo them. A pin tells extraction to
    /// return this concrete term for the class, verbatim. The first pin of
    /// a class wins.
    pub fn pin(
        &mut self,
        term: NodeId,
    ) {
        let root = self.find(term);
        let epoch = self.epoch;
        let data = self.c_mut(root);
        if data.pin.is_none() {
            data.pin = term;
            data.touched = epoch;
        }
    }

    /// The pinned term of a class, if any.
    #[must_use]
    pub fn pinned(
        &self,
        class: ClassId,
    ) -> Option<NodeId> {
        let pin = self.c(self.find(NodeId(class.0))).pin;
        (!pin.is_none()).then_some(pin)
    }

    /// The active facts about this symbol from the request and graph model.
    #[must_use]
    pub fn assumption(
        &self,
        symbol: SymbolId,
    ) -> Facts {
        self.local_assumption(symbol) | self.contextual_symbol_facts(symbol)
    }

    pub(super) fn local_assumption(
        &self,
        symbol: SymbolId,
    ) -> Facts {
        self.assumptions
            .get(&symbol)
            .copied()
            .unwrap_or(Facts::NONE)
    }

    pub(super) fn set_assumption(
        &mut self,
        symbol: SymbolId,
        facts: Facts,
    ) {
        self.revision = self.revision.wrapping_add(1);
        self.assumptions.insert(symbol, facts);
    }

    pub(super) fn remove_point_assumptions(
        &mut self,
        mut varies: impl FnMut(&str) -> bool,
    ) -> bool {
        let interner = &self.interner;
        let mut changed = false;
        self.assumptions.retain(|symbol, facts| {
            if varies(interner.symbol_name(*symbol)) {
                let keep = facts.and(Facts::REAL);
                changed |= keep != *facts;
                *facts = keep;
            }
            *facts != Facts::NONE
        });
        if changed {
            self.revision = self.revision.wrapping_add(1);
        }
        changed
    }

    /// Revert to assumption-free search when concrete scope preparation
    /// cannot safely expose every definition in the request.
    #[allow(
        clippy::single_call_fn,
        reason = "keeps graph-local proof state consistent when a scope is dropped"
    )]
    pub(super) fn clear_deduction_scope(&mut self) {
        self.assumptions.clear();
        self.deduction = None;
        self.point_context = None;
        self.proved_equalities.clear();
        self.proof_trace = None;
        self.scoped_search = None;
        self.revision = self.revision.wrapping_add(1);
    }

    /// Install the exact-real assumptions on a fresh request graph.
    pub(crate) fn set_deduction_context(
        &mut self,
        context: std::sync::Arc<crate::deduction::Context>,
    ) {
        // Kernel-generated local symbols must also be distinct from names
        // that occur only in premises and have no expression node yet.
        for symbol in context.referenced_symbols() {
            self.interner.symbol(symbol);
        }
        self.scoped_search.get_or_insert_with(ScopedSearch::default);
        self.proved_equalities.clear();
        self.proof_trace = None;
        self.revision = self.revision.wrapping_add(1);
        self.deduction = Some(context);
    }

    pub(super) fn begin_scoped_search(
        &mut self,
        node: NodeId,
    ) -> bool {
        self.scoped_search
            .as_mut()
            .is_some_and(|search| search.attempted.insert(node))
    }

    /// Create an empty, isolated graph for a branch. Operator definitions,
    /// dimensions and the shared work budget cross the boundary. E-classes,
    /// numeric witnesses and domain errors belong to their original scope.
    pub(super) fn fork_scope(
        &self,
        context: crate::deduction::Context,
    ) -> Option<Self> {
        use std::sync::Arc;
        use std::sync::atomic::Ordering;

        let search = self.scoped_search.as_ref()?;
        search
            .remaining
            .try_update(Ordering::Relaxed, Ordering::Relaxed, |left| {
                left.checked_sub(1)
            })
            .ok()?;
        let mut branch = Self::with_shared_ops(Arc::clone(&self.ops));
        branch.dims = Arc::clone(&self.dims);
        for (&symbol, &facts) in &self.assumptions {
            let symbol = branch.interner.symbol(self.interner.symbol_name(symbol));
            branch.assumptions.insert(symbol, facts);
        }
        for (&symbol, dimension) in &self.dim_assumptions {
            let symbol = branch.interner.symbol(self.interner.symbol_name(symbol));
            branch.dim_assumptions.insert(symbol, dimension.clone());
        }
        branch.scoped_search = Some(ScopedSearch {
            remaining: Arc::clone(&search.remaining),
            attempted: super::id::FastSet::default(),
        });
        branch.set_deduction_context(Arc::new(context));
        Some(branch)
    }

    /// Forgets every numeric witness. Witnesses depend on variable bindings,
    /// so a run with different bindings must start clean.
    pub fn clear_witnesses(&mut self) {
        for class in &mut self.classes {
            class.approx = None;
        }
    }

    /// The e-nodes that have `class` among their children.
    #[must_use]
    pub fn parents(
        &self,
        class: ClassId,
    ) -> Vec<NodeId> {
        let mut out = self.users(class);
        out.retain(|&n| self.is_enode(n));
        out
    }

    /// Every non-redundant node with `class` among its children, whether
    /// or not its own class has collapsed to a leaf. Congruence repair and
    /// analysis propagation need all of them.
    fn users(
        &self,
        class: ClassId,
    ) -> Vec<NodeId> {
        let root = self.find(NodeId(class.0));
        let mut out = Vec::new();
        // Hub classes (a symbol, the literal `1`) have thousands of users; a
        // linear `contains` would make this quadratic. Small lists stay on
        // the cheap scan, larger ones switch to a set. Order is first
        // occurrence either way.
        let mut seen: Option<super::id::FastSet<NodeId>> = None;
        let mut cell = self.c(root).uses_head;
        while let Some(u) = self.uses.get(cell as usize) {
            cell = u.next;
            if self.is_redundant(u.node) {
                continue;
            }
            let fresh = match &mut seen {
                | Some(set) => set.insert(u.node),
                | None if out.len() < 32 => !out.contains(&u.node),
                | None => {
                    let mut set: super::id::FastSet<NodeId> = out.iter().copied().collect();
                    let fresh = set.insert(u.node);
                    seen = Some(set);
                    fresh
                },
            };
            if fresh {
                out.push(u.node);
            }
        }
        out
    }

    /// Whether `class` has at most one distinct e-node parent; the same
    /// answer as `parents(class).len() <= 1`, without collecting them.
    #[must_use]
    pub fn has_single_parent(
        &self,
        class: ClassId,
    ) -> bool {
        let root = self.find(NodeId(class.0));
        let mut first = NodeId::NONE;
        let mut cell = self.c(root).uses_head;
        while let Some(u) = self.uses.get(cell as usize) {
            cell = u.next;
            let node = u.node;
            if node == first || self.is_redundant(node) || !self.is_enode(node) {
                continue;
            }
            if first.is_none() {
                first = node;
            } else {
                return false;
            }
        }
        true
    }

    // ------------------------------------------------------------------
    // Construction
    // ------------------------------------------------------------------

    /// Interns a literal leaf.
    pub fn lit(
        &mut self,
        payload: Payload,
    ) -> NodeId {
        if let Payload::Unit(unit) = &payload {
            // A unit carries arena-independent base names. Register them in
            // every receiving graph, including graphs built by host code.
            // Invalid literal definitions remain unresolved, never dimensionless.
            let _ = self.with_dim_arena_mut(|arena| unit.dimension.to_term(arena));
        }
        let (op, payload) = match payload {
            | Payload::Sym(_) => (core::SYM, payload),
            | other => (core::LIT, other),
        };
        let pid = self.interner.payload(payload);
        self.intern(op, pid, &[])
    }

    /// Interns a literal number.
    pub fn num(
        &mut self,
        n: Number,
    ) -> NodeId {
        self.lit(Payload::Num(n))
    }

    /// Interns an exact integer.
    pub fn int(
        &mut self,
        v: i64,
    ) -> NodeId {
        self.num(Number::from(v))
    }

    /// Interns a float.
    pub fn float(
        &mut self,
        v: f64,
    ) -> NodeId {
        self.num(Number::from(v))
    }

    /// Interns the symbol named `name`.
    pub fn sym(
        &mut self,
        name: &str,
    ) -> NodeId {
        let s = self.interner.symbol(name);
        self.symbol_node(s)
    }

    /// Interns the leaf for an already interned symbol.
    pub fn symbol_node(
        &mut self,
        symbol: SymbolId,
    ) -> NodeId {
        self.lit(Payload::Sym(symbol))
    }

    /// Builds `op(children...)`.
    ///
    /// Associative operators are flattened one level (`f(f(a,b),c)` becomes
    /// `f(a,b,c)`, up to a fixed operand count so that shared subterms are
    /// not duplicated without bound) and collapse to their only child when
    /// given exactly one;
    /// commutative operators get their children sorted. Both are identities
    /// of the operator, so the returned node is always equal to the request.
    ///
    /// # Panics
    /// Panics when the number of children does not match the operator's
    /// arity. Use [`Graph::try_node`] for untrusted input.
    pub fn node(
        &mut self,
        op: OpId,
        children: &[NodeId],
    ) -> NodeId {
        match self.try_node(op, children) {
            | Some(id) => id,
            | None => arity_mismatch(&self.ops.get(op).name, children.len()),
        }
    }

    /// Like [`Graph::node`] but returns `None` on an arity mismatch.
    pub fn try_node(
        &mut self,
        op: OpId,
        children: &[NodeId],
    ) -> Option<NodeId> {
        let desc = self.ops.get(op);
        if !desc.arity.accepts(children.len()) || desc.flags.has(OpFlags::LEAF) {
            return None;
        }
        let flags = desc.flags;
        let mut buf = std::mem::take(&mut self.operands);
        buf.clear();
        if flags.has(OpFlags::ASSOCIATIVE) {
            for &c in children {
                let inner = self.children(c);
                // Flattening copies the child's operands. Without a cap,
                // `s = s + s` repeated n times would build 2^n operands out
                // of n shared nodes.
                if self.n(c).op == op && buf.len().saturating_add(inner.len()) <= MAX_FLAT_ARITY {
                    buf.extend_from_slice(inner);
                } else {
                    buf.push(c);
                }
            }
            if op == core::ADD || op == core::MUL {
                self.merge_literals(op, &mut buf);
            }
            if let [only] = buf.as_slice() {
                let only = *only;
                self.operands = buf;
                return Some(only);
            }
        } else {
            buf.extend_from_slice(children);
        }
        if flags.has(OpFlags::COMMUTATIVE) {
            buf.sort_unstable();
        }
        let id = self.intern(op, PayloadId::NONE, &buf);
        self.operands = buf;
        Some(id)
    }

    /// Combines the literal operands of a sum or product into one and
    /// drops it when it is the identity element: `2 * x * 3` is built as
    /// `6 * x`, `(-1) * (-1) * x` as `x`. An identity of the operator, and
    /// without it repeated negation piles up ever longer products of `-1`
    /// in one class.
    fn merge_literals(
        &mut self,
        op: OpId,
        buf: &mut Vec<NodeId>,
    ) {
        let literals = buf.iter().filter(|&&c| self.as_number(c).is_some()).count();
        let identity = Number::from(i64::from(op == core::MUL));
        let has_identity = buf.iter().any(|&c| self.as_number(c) == Some(&identity));
        if literals < 2 && !has_identity {
            return;
        }
        let mut value = identity.clone();
        let mut write = 0_usize;
        for read in 0..buf.len() {
            let Some(&c) = buf.get(read) else {
                continue;
            };
            if let Some(n) = self.as_number(c) {
                value = if op == core::ADD {
                    value.add(n)
                } else {
                    value.mul(n)
                };
            } else {
                if write != read
                    && let Some(slot) = buf.get_mut(write)
                {
                    *slot = c;
                }
                write = write.saturating_add(1);
            }
        }
        buf.truncate(write);
        if value != identity || buf.is_empty() {
            let literal = self.num(value);
            buf.insert(0, literal);
        }
    }

    fn intern(
        &mut self,
        op: OpId,
        payload: PayloadId,
        children: &[NodeId],
    ) -> NodeId {
        // --- structural layer -------------------------------------------
        let mut key = std::mem::take(&mut self.scratch);
        key.clear();
        key.extend(children.iter().map(|c| c.0));
        let shash = hash_key(op, payload, &key);
        let mut cur = self.structural.get(&shash).copied().unwrap_or(NodeId::NONE);
        while !cur.is_none() {
            let n = self.n(cur);
            if n.op == op && n.payload == payload && self.children(cur) == children {
                self.scratch = key;
                return cur;
            }
            cur = n.struct_next;
        }

        let id = NodeId(to_u32(self.nodes.len()));
        let child_start = to_u32(self.child_pool.len());
        self.child_pool.extend_from_slice(children);
        let bucket = self.structural.insert(shash, id).unwrap_or(NodeId::NONE);
        self.nodes.push(Node {
            op,
            payload,
            child_start,
            child_len: to_u32(children.len()),
            parent: id,
            ring_next: id,
            struct_next: bucket,
            memo_next: NodeId::NONE,
            chash: 0,
            stamp: 0,
            flags: 0,
        });
        let data = self.make(id);
        self.classes.push(data);
        if let Some(index) = self.by_op.get_mut() {
            index.entry(op).or_default().push(id);
        }

        // --- congruence layer -------------------------------------------
        self.canonical_key(id, &mut key);
        let chash = hash_key(op, payload, &key);
        if let Some(rep) = self.memo_lookup(chash, op, payload, &key) {
            self.record_congruence(id, rep);
            // Congruent to an existing e-node: join its class as a redundant
            // member. The fresh singleton has no parents, so nothing needs
            // repairing.
            let root = self.find_compress(rep);
            let node = self.n_mut(id);
            node.flags |= REDUNDANT;
            node.parent = root;
            self.splice(root, id);
            let epoch = self.epoch;
            let class = self.c_mut(ClassId(root.0));
            class.size = class.size.saturating_add(1);
            class.touched = epoch;
        } else {
            self.class_count = self.class_count.saturating_add(1);
            self.memo_insert(chash, id);
            if self.ops.get(op).flags.has(OpFlags::DEFER_BRANCHES)
                && let (Some(first), Some(&selector)) = (key.first_mut(), children.first())
            {
                *first = self.find(selector).raw();
            }
            key.sort_unstable();
            key.dedup();
            for &child in &key {
                self.push_use(ClassId(child), id);
            }
        }
        self.scratch = key;
        if op == core::LIT {
            match self.interner.get(payload) {
                | Some(Payload::Bool(true)) => self.true_node = id,
                | Some(Payload::Bool(false)) => self.false_node = id,
                | _ => {},
            }
        }
        if self.ops.get(op).binder.is_some()
            && let Some(fp) = self.alpha_fingerprint(id)
        {
            let existing = self.alpha_binders.get(&fp).and_then(|bucket| {
                bucket
                    .iter()
                    .copied()
                    .find(|&other| other != id && self.alpha_equivalent(id, other))
            });
            if let Some(other) = existing {
                if !self.same(id, other) {
                    self.record_checked_step(id, other, super::EqualitySupport::default());
                    self.union(id, other);
                }
            } else {
                self.alpha_binders.entry(fp).or_default().push(id);
            }
        }
        id
    }

    /// Writes the canonical child classes of `id` into `out`.
    fn canonical_key(
        &self,
        id: NodeId,
        out: &mut Vec<u32>,
    ) {
        out.clear();
        let flags = self.ops.get(self.n(id).op).flags;
        let selector = usize::from(flags.has(OpFlags::DEFER_BRANCHES)).min(self.children(id).len());
        // A lazy selector retains its own evaluation theory. In particular,
        // a real-algebra equality on a condition does not preserve IEEE
        // control flow or which raw inputs an exact condition requires.
        out.extend(
            self.children(id)
                .iter()
                .take(selector)
                .map(|child| child.raw()),
        );
        out.extend(
            self.children(id)
                .iter()
                .skip(selector)
                .map(|&c| self.find(c).0),
        );
        if flags.has(OpFlags::COMMUTATIVE) {
            out[selector..].sort_unstable();
        }
    }

    fn memo_lookup(
        &self,
        chash: u64,
        op: OpId,
        payload: PayloadId,
        key: &[u32],
    ) -> Option<NodeId> {
        let mut cur = self.memo.get(&chash).copied().unwrap_or(NodeId::NONE);
        let mut other = Vec::new();
        while !cur.is_none() {
            let n = self.n(cur);
            if n.op == op && n.payload == payload && n.child_len as usize == key.len() {
                // Non-commutative nodes compare child by child, with no
                // buffer; commutative ones need the sorted key.
                let flags = self.ops.get(op).flags;
                let equal =
                    if flags.has(OpFlags::COMMUTATIVE) {
                        self.canonical_key(cur, &mut other);
                        other == key
                    } else {
                        self.children(cur).iter().zip(key).enumerate().all(
                            |(index, (&child, &key))| {
                                let member = if index == 0 && flags.has(OpFlags::DEFER_BRANCHES) {
                                    child.raw()
                                } else {
                                    self.find(child).raw()
                                };
                                member == key
                            },
                        )
                    };
                if equal {
                    return Some(cur);
                }
            }
            cur = n.memo_next;
        }
        None
    }

    /// Look up a product already represented by a sorted multiset of
    /// operand classes. A stale bucket can miss during a pending rebuild,
    /// but a hit always compares the complete, current canonical key.
    pub(super) fn ac_class(
        &self,
        op: OpId,
        key: &[u32],
    ) -> Option<ClassId> {
        let flags = self.ops.get(op).flags;
        if flags.has(OpFlags::DEFER_BRANCHES)
            || !flags.has(OpFlags::ASSOCIATIVE)
            || !flags.has(OpFlags::COMMUTATIVE)
        {
            return None;
        }
        let hash = hash_key(op, PayloadId::NONE, key);
        self.memo_lookup(hash, op, PayloadId::NONE, key)
            .map(|id| self.find(id))
    }

    fn memo_insert(
        &mut self,
        chash: u64,
        id: NodeId,
    ) {
        let head = self.memo.insert(chash, id).unwrap_or(NodeId::NONE);
        let node = self.n_mut(id);
        node.chash = chash;
        node.memo_next = head;
    }

    fn memo_remove(
        &mut self,
        id: NodeId,
    ) {
        let chash = self.n(id).chash;
        let next = self.n(id).memo_next;
        let Some(&head) = self.memo.get(&chash) else {
            return;
        };
        if head == id {
            if next.is_none() {
                self.memo.remove(&chash);
            } else {
                self.memo.insert(chash, next);
            }
        } else {
            let mut cur = head;
            while !cur.is_none() {
                let after = self.n(cur).memo_next;
                if after == id {
                    self.n_mut(cur).memo_next = next;
                    break;
                }
                cur = after;
            }
        }
        self.n_mut(id).memo_next = NodeId::NONE;
    }

    fn push_use(
        &mut self,
        class: ClassId,
        user: NodeId,
    ) {
        let cell = to_u32(self.uses.len());
        self.uses.push(UseCell {
            node: user,
            next: NO_USE,
        });
        let tail = self.c(class).uses_tail;
        if let Some(prev) = self.uses.get_mut(tail as usize) {
            prev.next = cell;
        } else {
            self.c_mut(class).uses_head = cell;
        }
        self.c_mut(class).uses_tail = cell;
    }

    /// Splices the rings containing `a` and `b`, which must be disjoint.
    fn splice(
        &mut self,
        a: NodeId,
        b: NodeId,
    ) {
        let an = self.n(a).ring_next;
        let bn = self.n(b).ring_next;
        self.n_mut(a).ring_next = bn;
        self.n_mut(b).ring_next = an;
    }

    /// Deferred selectors are frozen in the congruence key. Their evaluation
    /// can require a symbol even when a sibling spelling omits it. Visit the
    /// raw DAG once, then check scope only for names declared by a binder.
    fn selector_inputs(
        &self,
        selector: NodeId,
    ) -> Vec<SymbolId> {
        let mut seen = super::id::FastSet::default();
        let mut bound = super::id::FastSet::default();
        let mut symbols = Vec::new();
        let mut pending = vec![selector];
        while let Some(node) = pending.pop() {
            if !seen.insert(node) {
                continue;
            }
            if let Some(symbol) = self.as_symbol(node) {
                symbols.push(symbol);
                continue;
            }
            let children = self.children(node);
            if let Some(binder) = self.ops.get(self.op(node)).binder
                && let Some(&declaration) = children.get(usize::from(binder.var))
                && let Some(symbol) = self.as_symbol(declaration)
            {
                bound.insert(symbol);
            }
            pending.extend_from_slice(children);
        }
        symbols.retain(|&s| !bound.contains(&s) || self.contains_free(selector, s));
        symbols
    }

    /// Stream sorted runs whose union gives this spelling's free names.
    /// Construction materializes the union. Rebuild only needs the part
    /// intersecting the current class and can stop once it is covered.
    fn visit_free_inputs(
        &self,
        id: NodeId,
        mut complete: impl FnMut(&[SymbolId]) -> bool,
    ) {
        let op = self.n(id).op;
        if op == core::SYM
            && let Some(symbol) = self.as_symbol(id)
            && complete(&[symbol])
        {
            return;
        }
        let children = self.children(id);
        let binder = self.ops.get(op).binder.and_then(|b| {
            let var = children
                .get(usize::from(b.var))
                .and_then(|&v| self.as_symbol(v))?;
            Some((usize::from(b.var), b.scope, var))
        });
        let frozen = self.ops.get(op).flags.has(OpFlags::DEFER_BRANCHES);
        for (i, &child) in children.iter().enumerate() {
            if binder.is_some_and(|(declaration, _, _)| declaration == i) {
                continue;
            }
            let mut concrete;
            let free = if i == 0 && frozen {
                // Raw selector DAG traversal has no symbol order.
                concrete = self.selector_inputs(child);
                concrete.sort_unstable();
                concrete.dedup();
                concrete.as_slice()
            } else {
                self.c(self.find(child)).free.as_slice()
            };
            if let Some((_, scope, var)) = binder
                && i < 32
                && scope & (1 << i) != 0
                && let Ok(pos) = free.binary_search(&var)
            {
                let (before, rest) = free.split_at(pos);
                if complete(before) || complete(rest.split_at(1).1) {
                    break;
                }
            } else if complete(free) {
                break;
            }
        }
    }

    /// Computes the analysis data of a single node from its children.
    fn make(
        &self,
        id: NodeId,
    ) -> ClassData {
        let node = self.n(id);
        let mut data = ClassData {
            size: 1,
            uses_head: NO_USE,
            uses_tail: NO_USE,
            konst: PayloadId::NONE,
            free: Vec::new(),
            approx: None,
            pin: NodeId::NONE,
            // A nullary *request* (a defined constant such as a matrix)
            // is not a final answer and must not hide what it reduces to.
            leaf: if node.child_len == 0 && !self.ops.get(node.op).flags.has(OpFlags::HEAVY) {
                id
            } else {
                NodeId::NONE
            },
            touched: self.epoch,
        };
        if node.op == core::LIT
            && let Some(Payload::Num(_)) = self.interner.get(node.payload)
        {
            data.konst = node.payload;
        }
        self.visit_free_inputs(id, |free| {
            data.free.extend_from_slice(free);
            false
        });
        data.free.sort_unstable();
        data.free.dedup();
        data
    }

    /// Marks the sum `node` as a truncated series: it prints with its terms
    /// in ascending degree (`1 - x^2/6 + x^4/120`) instead of the descending
    /// order of an ordinary polynomial. The mark is a print hint carried with
    /// the node by [`Graph::import`]; it is not part of the term's value.
    pub fn mark_ascending(
        &mut self,
        node: NodeId,
    ) {
        if self.op(node) == core::ADD {
            self.ascending.insert(node);
        }
    }

    /// Whether `node` was marked by [`Graph::mark_ascending`].
    #[must_use]
    pub fn is_ascending(
        &self,
        node: NodeId,
    ) -> bool {
        self.ascending.contains(&node)
    }

    /// Copies the concrete term `node` of another graph into this one.
    ///
    /// Operators are matched by name (and registered here if missing),
    /// symbols by name, other payloads by value. Equalities known to `src`
    /// are not transferred: only the term itself.
    pub fn import(
        &mut self,
        src: &Self,
        node: NodeId,
    ) -> NodeId {
        let mut copied: super::id::FastMap<NodeId, NodeId> = super::id::FastMap::default();
        let shared_ops = std::sync::Arc::ptr_eq(&self.ops, &src.ops);
        let mut operators = super::id::FastMap::default();
        let mut stack = vec![(node, false)];
        let mut kids = Vec::new();
        while let Some((cur, expanded)) = stack.pop() {
            if copied.contains_key(&cur) {
                continue;
            }
            let children = src.children(cur);
            if !expanded && !children.is_empty() {
                stack.push((cur, true));
                stack.extend(
                    children
                        .iter()
                        .filter(|c| !copied.contains_key(c))
                        .map(|&c| (c, false)),
                );
                continue;
            }
            let id = src.op(cur);
            let op = if shared_ops {
                id
            } else {
                *operators.entry(id).or_insert_with(|| {
                    let desc = src.ops.get(id);
                    match self.ops().lookup_exact(desc) {
                        | Some(op) => op,
                        | None => self.ops_mut().register(desc.clone()).unwrap_or(OpId::NONE),
                    }
                })
            };
            let payload = match src.payload(cur) {
                | Some(Payload::Sym(s)) => {
                    let symbol = self.interner.symbol(src.interner.symbol_name(*s));
                    self.interner.payload(Payload::Sym(symbol))
                },
                | Some(Payload::Unit(unit)) => {
                    // Private job graphs and merged sessions can assign
                    // different ids to custom bases; the literal's names are
                    // the authority, not ids in the source graph's arena.
                    let _ = self.with_dim_arena_mut(|arena| unit.dimension.to_term(arena));
                    self.interner.payload(Payload::Unit(unit.clone()))
                },
                | Some(other) => self.interner.payload(other.clone()),
                | None => PayloadId::NONE,
            };
            kids.clear();
            kids.extend(children.iter().filter_map(|c| copied.get(c).copied()));
            // The source already is in canonical form: intern verbatim.
            let new = self.intern(op, payload, &kids);
            if src.ascending.contains(&cur) {
                self.ascending.insert(new);
            }
            copied.insert(cur, new);
        }
        copied.get(&node).copied().unwrap_or(NodeId::NONE)
    }

    // ------------------------------------------------------------------
    // Equality
    // ------------------------------------------------------------------

    /// Asserts that `a` and `b` denote the same value.
    ///
    /// Returns `true` when two distinct classes were merged. Congruence is
    /// restored lazily: call [`Graph::rebuild`] before matching again.
    pub fn union(
        &mut self,
        a: NodeId,
        b: NodeId,
    ) -> bool {
        let ra = self.find_compress(a);
        let rb = self.find_compress(b);
        if ra == rb {
            return false;
        }
        let (win, lose) = if self.c(ClassId(ra.0)).size >= self.c(ClassId(rb.0)).size {
            (ra, rb)
        } else {
            (rb, ra)
        };
        self.n_mut(lose).parent = win;
        self.splice(win, lose);
        self.class_count = self.class_count.saturating_sub(1);
        self.unions = self.unions.saturating_add(1);
        self.revision = self.revision.wrapping_add(1);

        let lost = std::mem::replace(
            self.c_mut(ClassId(lose.0)),
            ClassData {
                size: 0,
                uses_head: NO_USE,
                uses_tail: NO_USE,
                konst: PayloadId::NONE,
                free: Vec::new(),
                approx: None,
                pin: NodeId::NONE,
                leaf: NodeId::NONE,
                touched: 0,
            },
        );
        // Only a displaced representative can invalidate a child key.
        // Capture *both* pre-union lists for directional analysis updates.
        let winner_users = UseSpan::of(self.c(ClassId(win.0)));
        let loser_users = UseSpan::of(&lost);
        self.pending.extend(loser_users);
        // Concatenate use lists.
        if lost.uses_head != NO_USE {
            let tail = self.c(ClassId(win.0)).uses_tail;
            if let Some(prev) = self.uses.get_mut(tail as usize) {
                prev.next = lost.uses_head;
            } else {
                self.c_mut(ClassId(win.0)).uses_head = lost.uses_head;
            }
            self.c_mut(ClassId(win.0)).uses_tail = lost.uses_tail;
        }
        // Merge analysis data.
        // Two literal numbers in one class: a contradiction if both are
        // exact, or if they differ by more than rounding allows. An exact
        // value next to its own floating-point approximation is what the
        // numeric phase produces and is fine; the exact one is kept.
        let (conflict, prefer_lost) = {
            let a = self.interner.get(self.c(ClassId(win.0)).konst);
            let b = self.interner.get(lost.konst);
            match (a, b) {
                | (Some(Payload::Num(x)), Some(Payload::Num(y))) if x != y => {
                    let (fx, fy) = (x.to_f64(), y.to_f64());
                    let close = (fx - fy).abs() <= 1e-6 * (1.0 + fx.abs().max(fy.abs()));
                    let contradiction = (x.is_exact() && y.is_exact()) || !close;
                    (
                        contradiction.then(|| (x.clone(), y.clone())),
                        !x.is_exact() && y.is_exact(),
                    )
                },
                | (None, Some(_)) => (None, true),
                | _ => (None, false),
            }
        };
        if let Some(pair) = conflict {
            self.conflicts.push(pair);
        }
        let class = self.c_mut(ClassId(win.0));
        class.size = class.size.saturating_add(lost.size);
        if prefer_lost {
            class.konst = lost.konst;
        }
        if class.pin.is_none() {
            class.pin = lost.pin;
        }
        // The class's leaf is its literal number if it has one, else
        // whichever childless member was there first.
        if prefer_lost || class.leaf.is_none() {
            class.leaf = if lost.leaf.is_none() {
                class.leaf
            } else {
                lost.leaf
            };
        }
        let before = class.free.len();
        rebuild::filter_free(&mut class.free, &lost.free, true);
        let winner_shrank = class.free.len() != before;
        let loser_shrank = class.free.len() != lost.free.len();
        class.approx = match (class.approx, lost.approx) {
            | (Some(x), Some(y)) => Some(if x.rad <= y.rad { x } else { y }),
            | (x, y) => x.or(y),
        };
        if winner_shrank {
            self.analysis_pending.extend(winner_users);
        }
        if loser_shrank {
            self.analysis_pending.extend(loser_users);
        }
        self.touch(ClassId(win.0));
        true
    }

    fn next_stamp(&mut self) -> u32 {
        self.stamp = self.stamp.wrapping_add(1);
        if self.stamp == 0 {
            for n in &mut self.nodes {
                n.stamp = 0;
            }
            self.stamp = 1;
        }
        self.stamp
    }

    // ------------------------------------------------------------------
    // Diagnostics
    // ------------------------------------------------------------------

    /// Checks the structural invariants of the store.
    ///
    /// Intended for tests and for debugging rule sets; it is O(n²) in the
    /// worst case.
    ///
    /// # Errors
    /// Returns a description of the first violated invariant.
    pub fn validate(&self) -> Result<(), String> {
        if !self.pending.is_empty() || !self.analysis_pending.is_empty() {
            return Err("validate() called with pending unions; call rebuild() first".to_owned());
        }
        let mut roots = 0_usize;
        let mut seen: FastMap<(OpId, PayloadId, Vec<u32>), ClassId> = FastMap::default();
        let mut key = Vec::new();
        for i in 0..self.nodes.len() {
            let id = NodeId(to_u32(i));
            let class = self.find(id);
            if class.0 == id.0 {
                roots = roots.saturating_add(1);
                let ring: Vec<NodeId> = self.members(class).collect();
                if ring.len() != self.c(class).size as usize {
                    return Err(format!(
                        "{class:?}: ring has {} members, size says {}",
                        ring.len(),
                        self.c(class).size
                    ));
                }
                if let Some(stray) = ring.iter().find(|&&m| self.find(m) != class) {
                    return Err(format!(
                        "{class:?}: ring contains {stray:?} of another class"
                    ));
                }
            }
            self.canonical_key(id, &mut key);
            let node = self.n(id);
            let entry = (node.op, node.payload, key.clone());
            match seen.get(&entry) {
                | Some(&other) if other != class => {
                    return Err(format!(
                        "congruence violated: {id:?} in {class:?} matches a node of {other:?}"
                    ));
                },
                | Some(_) => {},
                | None => {
                    seen.insert(entry, class);
                },
            }
            if !self.is_redundant(id) {
                let chash = hash_key(node.op, node.payload, &key);
                if self.memo_lookup(chash, node.op, node.payload, &key) != Some(id) {
                    return Err(format!(
                        "{id:?} is an e-node but the congruence table does not resolve to it"
                    ));
                }
                for &child in self.children(id) {
                    if !self.users(self.find(child)).contains(&id) {
                        return Err(format!(
                            "{id:?} missing from the use list of its child {child:?}"
                        ));
                    }
                }
            }
        }
        if roots != self.class_count {
            return Err(format!(
                "class_count is {} but {roots} roots exist",
                self.class_count
            ));
        }
        Ok(())
    }
}

/// The iterator of [`Graph::enodes`]: the collapsed leaf, or the
/// non-redundant members of the class ring.
///
/// A dedicated type rather than an adapter chain: this is the innermost
/// loop of matching, extraction and the scheduler.
struct Enodes<'g> {
    graph: &'g Graph,
    leaf: Option<NodeId>,
    next: Option<NodeId>,
    start: NodeId,
}

impl Iterator for Enodes<'_> {
    type Item = NodeId;

    #[inline]
    fn next(&mut self) -> Option<NodeId> {
        if let Some(leaf) = self.leaf.take() {
            return Some(leaf);
        }
        loop {
            let id = self.next?;
            let node = self.graph.n(id);
            self.next = (node.ring_next != self.start).then_some(node.ring_next);
            if node.flags & REDUNDANT == 0 {
                return Some(id);
            }
        }
    }
}

#[cold]
fn foreign_node(id: NodeId) -> ! {
    panic!("rssn graph kernel: {id:?} does not belong to this graph")
}

#[cold]
fn arity_mismatch(
    name: &str,
    got: usize,
) -> ! {
    panic!("rssn graph kernel: operator `{name}` cannot take {got} children")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::op::Arity;
    use crate::graph::op::OpDescriptor;

    fn f_op(g: &mut Graph) -> OpId {
        g.ops_mut()
            .register(OpDescriptor::new("f", Arity::Fixed(1)))
            .unwrap_or(OpId::NONE)
    }

    #[test]
    fn structural_sharing() {
        let mut g = Graph::new();
        let x = g.sym("x");
        let y = g.sym("y");
        let a = g.node(core::ADD, &[x, y]);
        let b = g.node(core::ADD, &[y, x]);
        assert_eq!(a, b, "commutative children are sorted");
        assert_eq!(g.sym("x"), x);
        assert_eq!(g.len(), 3);
        assert_eq!(g.validate(), Ok(()));
    }

    #[test]
    fn associative_flattening_and_singleton_collapse() {
        let mut g = Graph::new();
        let (x, y, z) = (g.sym("x"), g.sym("y"), g.sym("z"));
        let xy = g.node(core::ADD, &[x, y]);
        let nested = g.node(core::ADD, &[xy, z]);
        let flat = g.node(core::ADD, &[x, y, z]);
        assert_eq!(nested, flat);
        assert_eq!(g.node(core::ADD, &[x]), x);
    }

    #[test]
    fn arity_is_checked() {
        let mut g = Graph::new();
        let x = g.sym("x");
        assert_eq!(g.try_node(core::POW, &[x]), None);
        assert_eq!(g.try_node(core::SYM, &[]), None, "leaves need a payload");
    }

    #[test]
    fn union_propagates_by_congruence() {
        let mut g = Graph::new();
        let f = f_op(&mut g);
        let (a, b) = (g.sym("a"), g.sym("b"));
        let fa = g.node(f, &[a]);
        let fb = g.node(f, &[b]);
        let ffa = g.node(f, &[fa]);
        let ffb = g.node(f, &[fb]);
        assert!(!g.same(ffa, ffb));
        assert!(g.union(a, b));
        assert_eq!(g.rebuild(), 2, "f(a)=f(b) and f(f(a))=f(f(b)) follow");
        assert!(g.same(fa, fb));
        assert!(g.same(ffa, ffb));
        assert_eq!(g.validate(), Ok(()));
        assert_eq!(g.class_count(), 3);
    }

    #[test]
    fn ring_enumerates_members_and_skips_redundant() {
        let mut g = Graph::new();
        let f = f_op(&mut g);
        let (a, b) = (g.sym("a"), g.sym("b"));
        let fa = g.node(f, &[a]);
        let fb = g.node(f, &[b]);
        g.union(a, b);
        g.rebuild();
        let class = g.find(fa);
        let mut members: Vec<NodeId> = g.members(class).collect();
        members.sort_unstable();
        assert_eq!(members, vec![fa, fb]);
        assert_eq!(g.enodes(class).count(), 1, "f(a) and f(b) are one e-node");
        assert_eq!(g.class_size(class), 2);
    }

    #[test]
    fn late_construction_joins_existing_class() {
        let mut g = Graph::new();
        let f = f_op(&mut g);
        let (a, b) = (g.sym("a"), g.sym("b"));
        let fa = g.node(f, &[a]);
        g.union(a, b);
        g.rebuild();
        // Built after the union: a new concrete term, but the same e-node.
        let fb = g.node(f, &[b]);
        assert_ne!(fa, fb);
        assert!(g.same(fa, fb));
        assert!(g.is_redundant(fb));
        assert_eq!(g.validate(), Ok(()));
    }

    #[test]
    fn commutative_congruence() {
        let mut g = Graph::new();
        let (a, b, c) = (g.sym("a"), g.sym("b"), g.sym("c"));
        let ac = g.node(core::MUL, &[a, c]);
        let cb = g.node(core::MUL, &[c, b]);
        g.union(a, b);
        g.rebuild();
        assert!(g.same(ac, cb));
        assert_eq!(g.validate(), Ok(()));
    }

    #[test]
    fn constants_and_conflicts() {
        let mut g = Graph::new();
        let x = g.sym("x");
        let two = g.int(2);
        assert_eq!(g.number_of(x), None);
        g.union(x, two);
        g.rebuild();
        assert_eq!(g.number_of(x), Some(&Number::from(2)));
        assert_eq!(g.conflicts(), []);
        let three = g.int(3);
        g.union(x, three);
        g.rebuild();
        assert_eq!(g.conflicts().len(), 1, "2 = 3 must be reported");
    }

    #[test]
    fn a_float_next_to_the_exact_value_it_approximates_is_not_a_conflict() {
        let mut g = Graph::new();
        let third = g.parse("1/3").unwrap_or(NodeId::NONE);
        let approx = g.float(1.0 / 3.0);
        g.union(approx, third);
        g.rebuild();
        assert_eq!(g.conflicts(), []);
        assert_eq!(
            g.number_of(approx).map(Number::is_exact),
            Some(true),
            "the exact value is kept"
        );
        assert_eq!(g.enodes(g.find(approx)).collect::<Vec<_>>(), vec![third]);
        let wrong = g.float(0.34);
        g.union(wrong, third);
        g.rebuild();
        assert_eq!(g.conflicts().len(), 1, "0.34 is not 1/3");
    }

    #[test]
    fn free_symbols_shrink_on_union_and_propagate() {
        let mut g = Graph::new();
        let f = f_op(&mut g);
        let x = g.sym("x");
        let sx = g.interner().find_symbol("x").unwrap_or(SymbolId::NONE);
        let minus_one = g.int(-1);
        let neg_x = g.node(core::MUL, &[minus_one, x]);
        let diff = g.node(core::ADD, &[x, neg_x]);
        let outer = g.node(f, &[diff]);
        assert!(g.depends_on(g.find(outer), sx));
        let zero = g.int(0);
        g.union(diff, zero);
        g.rebuild();
        assert!(!g.depends_on(g.find(diff), sx));
        assert!(
            !g.depends_on(g.find(outer), sx),
            "f(x - x) no longer depends on x"
        );
    }

    #[test]
    fn binders_hide_their_variable() {
        let mut g = Graph::new();
        let int = g
            .ops_mut()
            .register(OpDescriptor::new("integral", Arity::Fixed(4)).binder(1, 0b1))
            .unwrap_or(OpId::NONE);
        let (x, a) = (g.sym("x"), g.sym("a"));
        let body = g.node(core::MUL, &[a, x]);
        let (lo, hi) = (g.int(0), g.sym("b"));
        let node = g.node(int, &[body, x, lo, hi]);
        let names: Vec<&str> = g
            .free_symbols(g.find(node))
            .iter()
            .map(|&s| g.interner().symbol_name(s))
            .collect();
        assert_eq!(names, vec!["a", "b"]);
    }

    #[test]
    fn ball_bounds_and_signs_round_outward() {
        let b = Ball::from_interval(1.0, 2.0).unwrap_or(Ball::ENTIRE);
        let (lo, hi) = b.bounds();
        assert!(lo <= 1.0 && hi >= 2.0, "{lo}..{hi}");
        assert_eq!(b.sign(), Some(std::cmp::Ordering::Greater));

        let straddling = Ball::from_interval(-1.0, 1.0).unwrap_or(Ball::ENTIRE);
        let (lo, hi) = straddling.bounds();
        assert!(lo <= -1.0 && hi >= 1.0, "{lo}..{hi}");
        assert_eq!(straddling.sign(), None, "zero is possible");

        let negative = Ball::from_interval(-3.0, -2.0).unwrap_or(Ball::ENTIRE);
        assert_eq!(negative.sign(), Some(std::cmp::Ordering::Less));

        assert_eq!(Ball::from_interval(f64::NAN, 1.0), None);
        assert_eq!(Ball::from_interval(2.0, 1.0), None);
        assert_eq!(
            Ball::from_interval(f64::NEG_INFINITY, 1.0),
            Some(Ball::ENTIRE)
        );
        assert_eq!(Ball::ENTIRE.sign(), None);
    }

    #[test]
    fn ball_arithmetic_encloses_exactly_representable_results() {
        let a = Ball::from_interval(1.0, 2.0).unwrap_or(Ball::ENTIRE);
        let b = Ball::from_interval(-4.0, -2.0).unwrap_or(Ball::ENTIRE);
        // Every sampled value and every operation result below is exactly
        // representable, so containment is a real-arithmetic statement.
        let xs = [1.0, 1.25, 1.5, 1.75, 2.0];
        let ys = [-4.0, -3.5, -3.0, -2.5, -2.0];
        let inside = |ball: Ball, value: f64| {
            let (lo, hi) = ball.bounds();
            assert!(lo <= value && value <= hi, "{value} outside {lo}..{hi}");
        };
        for &x in &xs {
            inside(a.neg(), -x);
            for &y in &ys {
                inside(a.add(b), x + y);
                inside(a.sub(b), x - y);
                inside(a.mul(b), x * y);
            }
            // Powers of two divisors keep the quotients exact.
            for &y in &[-4.0, -2.0] {
                inside(a.div(b), x / y);
            }
            for n in [2_i32, 3, 5] {
                inside(a.powi(n), x.powi(n));
            }
        }
        // A divisor whose box contains zero has no finite enclosure.
        assert_eq!(
            a.div(Ball::from_interval(-1.0, 1.0).unwrap_or(Ball::ENTIRE)),
            Ball::ENTIRE
        );
    }

    #[test]
    fn ball_powers_are_tighter_than_repeated_multiplication() {
        // `x = 1 ± 0.1`; `x - 1` is `0 ± 0.1`, so its square is `[0, 0.01]`.
        // Squaring by `powi` knows the lower bound is zero; multiplying the
        // ball by itself loses that and must widen by the cross terms.
        let x = Ball::from_interval(0.9, 1.1).unwrap_or(Ball::ENTIRE);
        let d = x.sub(Ball::exact(1.0));
        let squared = d.powi(2);
        let naive = d.mul(d);
        let (_, square_hi) = squared.bounds();
        let (naive_lo, naive_hi) = naive.bounds();
        assert!(square_hi <= 0.0101, "{square_hi}");
        assert!(naive_lo < 0.0, "{naive_lo}");
        assert!(naive_hi > square_hi);
        // Both enclose every value the expression can take.
        for i in 0..=32 {
            let v = 0.9 + 0.2 * (f64::from(i) / 32.0) - 1.0;
            let square = v * v;
            let (lo, hi) = squared.bounds();
            assert!(lo <= square && square <= hi);
            let (lo, hi) = naive.bounds();
            assert!(lo <= square && square <= hi);
        }
    }

    #[test]
    fn witnesses_keep_the_tighter_ball() {
        let mut g = Graph::new();
        let x = g.sym("x");
        let c = g.find(x);
        assert!(g.set_approx(c, Ball { mid: 1.0, rad: 0.1 }));
        assert!(!g.set_approx(c, Ball { mid: 1.0, rad: 0.5 }));
        assert!(g.set_approx(c, Ball { mid: 1.01, rad: 0.01 }));
        assert_eq!(g.approx(c).map(|b| b.mid), Some(1.01));
        g.clear_witnesses();
        assert_eq!(g.approx(c), None);
        let two = g.int(2);
        assert_eq!(g.approx(g.find(two)), Some(Ball::exact(2.0)));
    }

    #[test]
    fn classes_with_a_leaf_expose_only_the_leaf() {
        let mut g = Graph::new();
        let f = f_op(&mut g);
        let x = g.sym("x");
        let one = g.int(1);
        let x_pow_1 = g.node(core::POW, &[x, one]);
        let outer = g.node(f, &[x_pow_1]);
        assert_eq!(g.enodes(g.find(x_pow_1)).count(), 1);
        g.union(x, x_pow_1);
        g.rebuild();
        let class = g.find(x);
        assert_eq!(
            g.enodes(class).collect::<Vec<_>>(),
            vec![x],
            "x^1 is no longer matched against"
        );
        assert_eq!(g.members(class).count(), 2, "but it is still a member");
        assert!(g.is_enode(x) && !g.is_enode(x_pow_1));
        // `x^1` dropped out of the parents of `x` and of `1`.
        assert!(!g.parents(g.find(one)).contains(&x_pow_1));
        // Congruence still sees through it.
        let direct = g.node(f, &[x]);
        assert!(g.same(outer, direct));
        assert_eq!(g.validate(), Ok(()));
        // A number beats a symbol as the leaf.
        let two = g.int(2);
        g.union(x, two);
        g.rebuild();
        assert_eq!(g.enodes(g.find(x)).collect::<Vec<_>>(), vec![two]);
    }

    #[test]
    fn import_copies_terms_between_graphs() {
        let mut a = Graph::new();
        let fa = f_op(&mut a);
        let inner = a.parse("(x + 1/2)^2 * y").unwrap_or(NodeId::NONE);
        let term = a.node(fa, &[inner]);
        let mut b = Graph::new();
        // Different symbol numbering in the destination.
        b.sym("y");
        let copy = b.import(&a, term);
        assert_eq!(b.display(copy), a.display(term));
        assert_eq!(b.import(&a, term), copy, "importing twice shares");
        assert!(
            b.ops().lookup("f").is_some(),
            "unknown operators are registered"
        );
        assert_eq!(b.validate(), Ok(()));
    }

    #[test]
    fn use_lists_survive_chained_unions() {
        let mut g = Graph::new();
        let f = f_op(&mut g);
        let leaves: Vec<NodeId> = (0..8).map(|i| g.sym(&format!("v{i}"))).collect();
        let apps: Vec<NodeId> = leaves.iter().map(|&l| g.node(f, &[l])).collect();
        for pair in leaves.windows(2) {
            if let [a, b] = pair {
                g.union(*a, *b);
            }
        }
        g.rebuild();
        assert_eq!(g.validate(), Ok(()));
        let class = g.find(*apps.first().unwrap_or(&NodeId::NONE));
        assert!(apps.iter().all(|&n| g.find(n) == class));
        let leaf_class = g.find(*leaves.first().unwrap_or(&NodeId::NONE));
        assert_eq!(g.parents(leaf_class).len(), 1);
    }
}
