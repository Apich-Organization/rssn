//! Rules and rule sets.
//!
//! Every algorithm in rssn is an *identity transformation*: it replaces a
//! term by an equal one. Two kinds of rules express that:
//!
//! * a [`Rewrite`] is declarative — a pattern, a replacement and guards,
//!   written as text: `"sin(?x)^2 + cos(?x)^2 => 1"`;
//! * a [`Kernel`] is procedural — arbitrary code that looks at a node and
//!   returns an equal term (or a numeric witness). Risch integration,
//!   Buchberger's algorithm and an adaptive quadrature are all kernels.
//!
//! Both are [`Rule`]s, registered in the same [`RuleSet`]s and driven by the
//! same scheduler. That is what fuses symbolic and numeric computation: a
//! quadrature kernel and an antiderivative table compete for the same
//! `integral` node.

use std::fmt;
use std::sync::Arc;

use super::EqualitySupport;
use super::definition::DefinitionBody;
use super::extract::Extractor;
use super::extract::SizeCost;
use super::facts::Facts;
use super::id::NodeId;
use super::id::OpId;
use super::id::SymbolId;
use super::op::OpConflict;
use super::op::OpDescriptor;
use super::op::OpFlags;
use super::pattern::Match;
use super::pattern::ParseError;
use super::pattern::Parser;
use super::pattern::Pat;
use super::pattern::VarNames;
use super::schedule::Budget;
use super::schedule::Engine;
use super::schedule::Saturate;
use super::store::Ball;
use super::store::Graph;
use super::window::WindowPass;
use crate::deduction::DomainClaim;
use crate::deduction::PremiseOrigin;
use crate::deduction::Relation;

/// Scheduling tier of a rule.
#[derive(Copy, Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Tier {
    /// Reduces heavy operators (derivatives, integrals, solves). Runs first
    /// and to a fixpoint so that requests are resolved before the search
    /// space grows.
    Reduce,
    /// Simplifications that never enlarge a term. Also eligible for
    /// destructive application inside tree windows.
    Normalize,
    /// Structure-changing identities (expansion, factoring, angle
    /// addition). Budgeted and subject to back-off.
    Explore,
}

/// An arbitrary predicate over a substitution, for [`Guard::Custom`].
pub type Predicate = dyn Fn(&Graph, &[NodeId]) -> bool + Send + Sync;

/// A side condition of a [`Rewrite`]. Arguments are pattern variable
/// indices.
#[derive(Clone)]
pub enum Guard {
    /// `free_of(?a, ?x)`: `?a` does not depend on the symbol `?x`.
    FreeOf(u32, u32),
    /// `number(?a)`: `?a` equals a literal number.
    IsNumber(u32),
    /// `integer(?a)`: `?a` is certainly an integer: a literal one, or a
    /// term known to be integer-valued.
    IsInteger(u32),
    /// `symbol(?a)`: `?a` is a symbol.
    IsSymbol(u32),
    /// `nonzero(?a)`: `?a` is certainly not zero.
    NonZero(u32),
    /// `positive(?a)`: `?a` is certainly greater than zero.
    Positive(u32),
    /// `negative(?a)`: `?a` is certainly less than zero.
    Negative(u32),
    /// `nonnegative(?a)`: `?a` is certainly real and not less than zero.
    NonNegative(u32),
    /// `real(?a)`: `?a` is certainly a real number.
    Real(u32),
    /// `finite(?a)`: `?a` is not known to be infinite, undefined (`NaN`), or
    /// a division by zero (`0^negative`).
    Finite(u32),
    /// `same(?a, ?b)`: both are known equal.
    Same(u32, u32),
    /// `holds(?a)`: `?a` is a proposition merged into the canonical `True` e-class.
    Holds(u32),
    /// A proposition pattern whose instantiated term is merged into `True`.
    Prop(Pat),
    /// Negation of another guard, written `!guard(...)`.
    Not(Box<Self>),
    /// An arbitrary predicate over the substitution.
    Custom(Arc<Predicate>),
}

impl fmt::Debug for Guard {
    fn fmt(
        &self,
        f: &mut fmt::Formatter<'_>,
    ) -> fmt::Result {
        match self {
            | Self::FreeOf(a, x) => write!(f, "free_of(?{a}, ?{x})"),
            | Self::IsNumber(a) => write!(f, "number(?{a})"),
            | Self::IsInteger(a) => write!(f, "integer(?{a})"),
            | Self::IsSymbol(a) => write!(f, "symbol(?{a})"),
            | Self::NonZero(a) => write!(f, "nonzero(?{a})"),
            | Self::Positive(a) => write!(f, "positive(?{a})"),
            | Self::Negative(a) => write!(f, "negative(?{a})"),
            | Self::NonNegative(a) => write!(f, "nonnegative(?{a})"),
            | Self::Real(a) => write!(f, "real(?{a})"),
            | Self::Finite(a) => write!(f, "finite(?{a})"),
            | Self::Same(a, b) => write!(f, "same(?{a}, ?{b})"),
            | Self::Holds(a) => write!(f, "holds(?{a})"),
            | Self::Prop(p) => write!(f, "prop({p:?})"),
            | Self::Not(g) => write!(f, "!{g:?}"),
            | Self::Custom(_) => write!(f, "custom(..)"),
        }
    }
}

impl Graph {
    /// The symbol a class is known to equal, if any.
    #[must_use]
    pub fn symbol_of(
        &self,
        node: NodeId,
    ) -> Option<SymbolId> {
        self.as_symbol(node)
            .or_else(|| self.enodes(self.find(node)).find_map(|n| self.as_symbol(n)))
    }
}

impl Guard {
    fn checked_support(
        &self,
        graph: &Graph,
        subst: &[NodeId],
        positive: bool,
    ) -> Option<EqualitySupport> {
        let get = |v: u32| subst.get(v as usize).copied().filter(|n| !n.is_none());
        let exact = |slot, relation| {
            let relation = if positive {
                relation
            } else {
                match relation {
                    | Relation::Eq => Relation::Ne,
                    | Relation::Ne => Relation::Eq,
                    | Relation::Le => Relation::Gt,
                    | Relation::Lt => Relation::Ge,
                    | Relation::Ge => Relation::Lt,
                    | Relation::Gt => Relation::Le,
                }
            };
            graph.guard_support(get(slot)?, Some(relation))
        };
        let structural = |test| (test == positive).then(EqualitySupport::default);
        match self {
            | Self::NonZero(slot) => {
                exact(*slot, Relation::Ne).or_else(|| {
                    if positive {
                        graph.domain_guard_support(get(*slot)?, DomainClaim::NonZero)
                    } else {
                        None
                    }
                })
            },
            | Self::Positive(slot) => exact(*slot, Relation::Gt),
            | Self::Negative(slot) => exact(*slot, Relation::Lt),
            | Self::NonNegative(slot) => exact(*slot, Relation::Ge),
            | Self::Real(slot) if positive => graph.guard_support(get(*slot)?, None),
            | Self::Finite(slot) if positive => structural(is_finite_class(graph, get(*slot)?)),
            | Self::FreeOf(a, x) => {
                structural(!graph.contains_free(get(*a)?, graph.as_symbol(get(*x)?)?))
            },
            | Self::IsNumber(slot) if positive => {
                structural(graph.as_number(get(*slot)?).is_some())
            },
            | Self::IsInteger(slot) => {
                let value = get(*slot)?;
                if let Some(number) = graph.as_number(value) {
                    structural(number.to_rational()?.is_integer())
                } else if positive {
                    graph.domain_guard_support(value, DomainClaim::Integer)
                } else {
                    None
                }
            },
            | Self::IsSymbol(slot) if positive => {
                structural(graph.as_symbol(get(*slot)?).is_some())
            },
            | Self::Same(a, b) if positive => graph.proof_support(get(*a)?, get(*b)?),
            | Self::Not(inner) => inner.checked_support(graph, subst, !positive),
            | _ => None,
        }
    }

    /// Evaluates the guard under a substitution.
    #[must_use]
    pub fn holds(
        &self,
        graph: &Graph,
        subst: &[NodeId],
    ) -> bool {
        let get = |v: u32| subst.get(v as usize).copied().filter(|n| !n.is_none());
        match self {
            | Self::FreeOf(a, x) => {
                match (get(*a), get(*x).and_then(|x| graph.symbol_of(x))) {
                    | (Some(a), Some(x)) => !graph.depends_on(graph.find(a), x),
                    | _ => false,
                }
            },
            | Self::IsNumber(a) => get(*a).is_some_and(|a| graph.number_of(a).is_some()),
            | Self::IsInteger(a) => get(*a).is_some_and(|a| graph.facts(a).has(Facts::INTEGER)),
            | Self::IsSymbol(a) => get(*a).is_some_and(|a| graph.symbol_of(a).is_some()),
            | Self::NonZero(a) => {
                get(*a).is_some_and(|a| {
                    graph.facts(a).has(Facts::NONZERO) || cograph_cmp_true(graph, "ne", a)
                })
            },
            | Self::Positive(a) => {
                get(*a).is_some_and(|a| {
                    graph.facts(a).has(Facts::POSITIVE) || cograph_cmp_true(graph, "gt", a)
                })
            },
            | Self::Negative(a) => {
                get(*a).is_some_and(|a| {
                    graph.facts(a).has(Facts::NEGATIVE) || cograph_cmp_true(graph, "lt", a)
                })
            },
            | Self::NonNegative(a) => {
                get(*a).is_some_and(|a| {
                    graph.facts(a).has(Facts::NONNEGATIVE) || cograph_cmp_true(graph, "ge", a)
                })
            },
            | Self::Real(a) => get(*a).is_some_and(|a| graph.facts(a).has(Facts::REAL)),
            | Self::Finite(a) => get(*a).is_some_and(|a| is_finite_class(graph, a)),
            | Self::Same(a, b) => {
                match (get(*a), get(*b)) {
                    | (Some(a), Some(b)) => {
                        graph.same(a, b)
                            || graph.alpha_equivalent(a, b)
                            || graph.prove_real_equality(a, b).is_some()
                            || cograph_eq_true(graph, a, b)
                    },
                    | _ => false,
                }
            },
            | Self::Holds(a) => get(*a).is_some_and(|a| graph.is_true(a)),
            | Self::Prop(pat) => cograph_pat_true(graph, pat, subst),
            | Self::Not(inner) => inner.refuted(graph, subst),
            | Self::Custom(f) => f(graph, subst),
        }
    }

    fn refuted(
        &self,
        graph: &Graph,
        subst: &[NodeId],
    ) -> bool {
        let get = |v: u32| subst.get(v as usize).copied().filter(|n| !n.is_none());
        let fact = |v, facts| get(v).is_some_and(|node| graph.facts(node).has(facts));
        match self {
            // These are structural tests on an existing substitution.
            | Self::IsNumber(a) | Self::IsSymbol(a) => {
                get(*a).is_some() && !self.holds(graph, subst)
            },
            | Self::IsInteger(a) => {
                get(*a)
                    .and_then(|n| graph.as_number(n))
                    .and_then(super::number::Number::to_rational)
                    .is_some_and(|number| !number.is_integer())
            },
            | Self::NonZero(a) => fact(*a, Facts::NONNEGATIVE | Facts::NONPOSITIVE),
            | Self::Positive(a) => fact(*a, Facts::NONPOSITIVE),
            | Self::Negative(a) => fact(*a, Facts::NONNEGATIVE),
            | Self::NonNegative(a) => fact(*a, Facts::NEGATIVE),
            | Self::Holds(a) => get(*a).is_some_and(|a| graph.is_false(a)),
            | Self::Not(inner) => inner.holds(graph, subst),
            | Self::FreeOf(..)
            | Self::Real(_)
            | Self::Finite(_)
            | Self::Same(..)
            | Self::Prop(_)
            | Self::Custom(_) => false,
        }
    }
}

/// Whether `root` is free of infinities (`oo`, non-finite floats), `NaN`, and
/// zero-base negative powers (`0^negative`) within its arithmetic spine.
pub(crate) fn is_finite_class(
    graph: &Graph,
    root: NodeId,
) -> bool {
    let oo = graph.ops().lookup("oo");
    let mut stack = vec![graph.find(root)];
    let mut seen = super::id::FastSet::default();
    while let Some(class) = stack.pop() {
        if !seen.insert(class) {
            continue;
        }
        for member in graph.enodes(class) {
            if let Some(super::number::Number::Float(f)) = graph.as_number(member)
                && !f.is_finite()
            {
                return false;
            }
            let op = graph.op(member);
            if Some(op) == oo || op == super::op::core::LIST {
                return false;
            }
            let kids = graph.children(member);
            if op == super::op::core::POW
                && let [base, exp] = kids
            {
                if graph
                    .number_of(*base)
                    .is_some_and(super::number::Number::is_zero)
                    && graph
                        .number_of(*exp)
                        .is_some_and(super::number::Number::is_negative)
                {
                    return false;
                }
                stack.push(graph.find(*base));
                stack.push(graph.find(*exp));
            } else if op == super::op::core::ADD || op == super::op::core::MUL {
                for &kid in kids {
                    stack.push(graph.find(kid));
                }
            }
        }
    }
    true
}

fn cograph_cmp_true(
    graph: &Graph,
    op_name: &str,
    lhs: NodeId,
) -> bool {
    let Some(t) = graph.ops().lookup(op_name) else {
        return false;
    };
    let true_node = graph.find_true_node();
    if true_node.is_none() {
        return false;
    }
    graph.ring_enodes(graph.find(true_node)).any(|member| {
        if graph.op(member) != t {
            return false;
        }
        let kids = graph.children(member);
        kids.len() == 2
            && graph.same(kids[0], lhs)
            && graph
                .number_of(kids[1])
                .is_some_and(super::number::Number::is_zero)
    })
}

fn cograph_eq_true(
    graph: &Graph,
    a: NodeId,
    b: NodeId,
) -> bool {
    let true_node = graph.find_true_node();
    if true_node.is_none() {
        return false;
    }
    graph.ring_enodes(graph.find(true_node)).any(|member| {
        if graph.op(member) != super::op::core::EQ {
            return false;
        }
        let kids = graph.children(member);
        kids.len() == 2
            && ((graph.same(kids[0], a) && graph.same(kids[1], b))
                || (graph.same(kids[0], b) && graph.same(kids[1], a)))
    })
}

fn cograph_pat_true(
    graph: &Graph,
    pat: &Pat,
    subst: &[NodeId],
) -> bool {
    let true_node = graph.find_true_node();
    if true_node.is_none() {
        return false;
    }
    pat_matches_class(graph, pat, graph.find(true_node), subst, true)
}

fn pat_matches_class(
    graph: &Graph,
    pat: &Pat,
    class: super::id::ClassId,
    subst: &[NodeId],
    use_ring: bool,
) -> bool {
    match pat {
        | Pat::Var(v) => {
            subst
                .get(*v as usize)
                .copied()
                .is_some_and(|n| !n.is_none() && graph.find(n) == class)
        },
        | Pat::Exact(n) => graph.find(*n) == class,
        | Pat::Num(num) => {
            graph
                .enodes(class)
                .any(|m| graph.as_number(m).is_some_and(|n| n == num))
        },
        | Pat::Node(op, sub_pats) => {
            let matches_member = |m: NodeId| {
                graph.op(m) == *op
                    && graph.children(m).len() == sub_pats.len()
                    && graph
                        .children(m)
                        .iter()
                        .zip(sub_pats)
                        .all(|(&c, p)| pat_matches_class(graph, p, graph.find(c), subst, false))
            };
            if use_ring {
                graph.ring_enodes(class).any(matches_member)
            } else {
                graph.enodes(class).any(matches_member)
            }
        },
    }
}

/// A declarative identity `lhs = rhs`, applied left to right.
#[derive(Clone, Debug)]
pub struct Rewrite {
    /// Pattern to find. Its root is always an operator application.
    pub lhs: Pat,
    /// Replacement.
    pub rhs: Pat,
    /// Side conditions, all of which must hold.
    pub guards: Vec<Guard>,
    /// Number of pattern variables.
    pub nvars: usize,
}

impl Rewrite {
    pub(super) fn apply(
        &self,
        graph: &mut Graph,
        matched: &Match,
    ) -> bool {
        let Some(result) = self.build(graph, matched) else {
            return false;
        };
        if matched.rest.is_empty()
            && matched.multi.is_empty()
            && let Some(support) = self.instantiation_support(graph, matched.root, &matched.subst)
        {
            return graph.union_proven(matched.root, result, support);
        }
        graph.union(matched.root, result)
    }

    pub(super) fn instantiation_support(
        &self,
        graph: &mut Graph,
        root: NodeId,
        subst: &[NodeId],
    ) -> Option<EqualitySupport> {
        graph.proof_trace.as_ref()?;
        let left = self.lhs.instantiate(graph, subst)?;
        let mut support = graph.proof_support(root, left)?;
        for guard in &self.guards {
            support.extend(guard.checked_support(graph, subst, true)?);
        }
        Some(support)
    }

    /// Operator at the root of the left-hand side.
    #[must_use]
    pub fn trigger(&self) -> OpId {
        self.lhs.root_op().unwrap_or(OpId::NONE)
    }

    /// Whether every guard holds for `subst`.
    #[must_use]
    pub fn admits(
        &self,
        graph: &Graph,
        subst: &[NodeId],
    ) -> bool {
        self.guards.iter().all(|g| g.holds(graph, subst))
    }

    /// Checks the guards for a match and, if they hold, builds the
    /// right-hand side, re-attaching the rest of an associative-commutative
    /// match.
    pub fn build(
        &self,
        graph: &mut Graph,
        m: &Match,
    ) -> Option<NodeId> {
        let mut subst_buf = Vec::new();
        let subst = m.materialize_into(graph, &mut subst_buf);
        if !self.admits(graph, subst) {
            return None;
        }
        let rhs = self.rhs.instantiate(graph, subst)?;
        if m.rest.is_empty() {
            return Some(rhs);
        }
        let total = m.rest.len().saturating_add(1);
        let mut stack = [NodeId::NONE; 4];
        let mut heap = Vec::new();
        let children: &mut [NodeId] = if total <= stack.len() {
            stack.get_mut(..total).unwrap_or(&mut [])
        } else {
            heap.resize(total, NodeId::NONE);
            &mut heap
        };
        if let Some((first, tail)) = children.split_first_mut() {
            *first = rhs;
            tail.copy_from_slice(&m.rest);
        }
        graph.try_node(self.trigger(), children)
    }
}

/// What a [`Kernel`] found out about a node.
#[derive(Clone, Debug, PartialEq)]
pub enum Outcome {
    /// Nothing; the kernel does not apply.
    Pass,
    /// The node is identical to this term.
    Equal(NodeId),
    /// The node is identical to this term *and* this term is the requested
    /// form: extraction must return it verbatim (see
    /// [`Graph::pin`](super::store::Graph::pin)).
    Pinned(NodeId),
    /// The node's value lies in this enclosure under the current bindings.
    Approx(Ball),
}

/// Numeric environment of a run: variable bindings and tolerance.
#[derive(Clone, Debug, Default)]
pub struct Env {
    bindings: Vec<(SymbolId, f64)>,
    /// Requested absolute tolerance for numeric kernels.
    pub tolerance: f64,
    /// Whether the run wants a numeric answer. Numeric kernels stay idle
    /// otherwise.
    pub numeric: bool,
    /// How many engine runs this one is nested in: `0` for a run started
    /// by the user, more for runs a kernel started through
    /// [`Cx::simplify`].
    pub depth: u8,
}

impl Env {
    /// An environment with no bindings that does not ask for numerics.
    #[must_use]
    pub const fn symbolic() -> Self {
        Self {
            bindings: Vec::new(),
            tolerance: 1e-10,
            numeric: false,
            depth: 0,
        }
    }

    /// An environment asking for numeric results to `tolerance`.
    #[must_use]
    pub const fn numeric(tolerance: f64) -> Self {
        Self {
            bindings: Vec::new(),
            tolerance,
            numeric: true,
            depth: 0,
        }
    }

    /// Binds `symbol` to `value`, replacing an earlier binding.
    pub fn bind(
        &mut self,
        symbol: SymbolId,
        value: f64,
    ) {
        match self.bindings.binary_search_by_key(&symbol, |b| b.0) {
            | Ok(i) => {
                if let Some(slot) = self.bindings.get_mut(i) {
                    slot.1 = value;
                }
            },
            | Err(i) => self.bindings.insert(i, (symbol, value)),
        }
    }

    /// The value bound to `symbol`.
    #[must_use]
    pub fn value(
        &self,
        symbol: SymbolId,
    ) -> Option<f64> {
        let i = self.bindings.binary_search_by_key(&symbol, |b| b.0).ok()?;
        self.bindings.get(i).map(|b| b.1)
    }

    /// All bindings, sorted by symbol.
    #[must_use]
    pub fn bindings(&self) -> &[(SymbolId, f64)] {
        &self.bindings
    }
}

/// Context handed to a [`Kernel`].
#[derive(Debug)]
pub struct Cx<'a> {
    /// The graph; kernels may add nodes but must not union.
    pub graph: &'a mut Graph,
    /// Numeric environment of the run.
    pub env: &'a Env,
    /// The engine that is running this kernel.
    pub engine: &'a Engine,
}

/// Deepest nesting of engine runs started from kernels.
const MAX_NESTING: u8 = 4;

impl Cx<'_> {
    /// Specialize both arms of a symbolic conditional under the appropriate
    /// signed premise. Only the resulting syntax is imported, where it
    /// remains under its original guard.
    pub(crate) fn specialize_cases(
        &mut self,
        conditional: NodeId,
        selector: NodeId,
        arms: [NodeId; 2],
    ) -> Option<NodeId> {
        if self.env.numeric
            || self.env.depth >= MAX_NESTING
            || !self.graph.is_proof_source(conditional)
        {
            return None;
        }
        let context = self.graph.deduction_context()?.clone();
        let condition = self.graph.exact_predicate(selector, &context)?;
        if !self.graph.begin_scoped_search(conditional) {
            return None;
        }
        let [yes, no] = arms;
        let case_id = (u64::from(self.env.depth) << 32) | u64::from(conditional.raw());
        let origin = PremiseOrigin::Local(case_id);
        let (yes, yes_support) = self.simplify_case(yes, &context, &condition, origin);
        let (no, no_support) = self.simplify_case(no, &context, &condition.negate(), origin);
        if [yes, no] == arms {
            return None;
        }
        let result = self
            .graph
            .try_node(self.graph.op(conditional), &[selector, yes, no])?;
        if let (Some(mut yes), Some(no)) = (yes_support, no_support) {
            yes.extend(no);
            self.graph.propose_proof(conditional, result, yes);
        }
        Some(result)
    }

    fn simplify_case(
        &mut self,
        term: NodeId,
        context: &crate::deduction::Context,
        assumption: &crate::deduction::Predicate,
        origin: PremiseOrigin,
    ) -> (NodeId, Option<EqualitySupport>) {
        if self.graph.children(term).is_empty() {
            return (term, Some(EqualitySupport::default()));
        }
        let context = context
            .clone()
            .assuming_predicate_from(assumption.clone(), origin);
        let Some(mut branch) = self.graph.fork_scope(context) else {
            return (term, Some(EqualitySupport::default()));
        };
        let root = branch.import(self.graph, term);
        let (root, names) = branch.isolate_scoped_binders(root);
        branch.retain_proof_source(root);
        branch.restrict_point_facts(root);
        if self.graph.proof_trace.is_some() {
            branch.begin_proof_trace();
        }
        let candidate = Cx {
            graph: &mut branch,
            env: self.env,
            engine: self.engine,
        }
        .simplify(root);
        if candidate == root
            || !branch.conflicts().is_empty()
            || crate::cancellation::is_cancelled()
        {
            return (term, Some(EqualitySupport::default()));
        }
        let support = branch.proof_support(root, candidate).map(|mut support| {
            support.premises.discharge(origin, assumption);
            support
        });
        let candidate = branch.restore_scoped_binders(candidate, &names);
        (self.graph.import(&branch, candidate), support)
    }

    /// Simplifies `term` with the running program and returns the best
    /// form found.
    ///
    /// Algorithms that need a zero test or a canonical form in the middle
    /// of their work — integration by substitution, limits, series — call
    /// this instead of reimplementing simplification. The nested run is
    /// symbolic, has a small budget, and is refused (returning `term`
    /// unchanged) beyond a fixed nesting depth so that kernels calling
    /// each other cannot recurse without bound.
    pub fn simplify(
        &mut self,
        term: NodeId,
    ) -> NodeId {
        if self.env.depth >= MAX_NESTING {
            return term;
        }
        let mut env = Env::symbolic();
        env.depth = self.env.depth.saturating_add(1);
        // No exploring rules (`max_nodes: 0`): a nested run is asked for a
        // normal form, quickly, not for a search.
        let budget = Budget {
            max_iterations: 10,
            max_nodes: 0,
            patience: 3,
            ..Budget::default()
        };
        let started = super::profile::start();
        let before = self.graph.revision();
        self.engine
            .run(self.graph, &[term], &env, &Saturate, &budget);
        let unchanged = self.graph.revision() == before;
        let out = Extractor::new(self.graph, &[term], &SizeCost)
            .build(self.graph, term)
            .unwrap_or(term);
        super::profile::record(
            started,
            "simplify",
            usize::from(unchanged),
            usize::from(out == term),
            || {
                if unchanged {
                    "Cx::simplify (graph unchanged by the run)".to_string()
                } else {
                    "Cx::simplify (graph changed)".to_string()
                }
            },
        );
        out
    }

    /// Whether `term` simplifies to the literal zero.
    pub fn is_zero(
        &mut self,
        term: NodeId,
    ) -> bool {
        let simplified = self.simplify(term);
        self.graph
            .number_of(simplified)
            .is_some_and(super::number::Number::is_zero)
    }
}

/// A procedural identity transformation: a *reduction kernel*.
pub trait Kernel: Send + Sync {
    /// Operators whose nodes this kernel wants to see. A list containing
    /// [`OpId::NONE`] means every operator.
    fn ops(&self) -> Vec<OpId>;

    /// Inspects `node` and reports what it equals.
    ///
    /// The returned term must be *identical* in value to `node` for every
    /// assignment of its free symbols ([`Outcome::Equal`]), or enclose its
    /// value under the bindings of `cx.env` ([`Outcome::Approx`]).
    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome;

    /// Whether the kernel should see a node again after the graph changed.
    ///
    /// Cheap kernels whose answer depends on what is known about the
    /// children (constant folding) return `true`. Expensive ones that fully
    /// decide a node on first sight keep the default.
    fn revisit(&self) -> bool {
        false
    }

    /// Whether this kernel splits its work into [`Kernel::prepare`] and
    /// [`Kernel::commit`] (two-phase execution).
    ///
    /// The scheduler then prepares *all* eligible nodes of an iteration
    /// first (sequentially, with graph access), runs the returned
    /// [`PreparedWork`] items in parallel on the rayon pool, and commits the
    /// results in node order. Because every node is prepared before any is
    /// committed, a two-phase kernel does not see the unions its own earlier
    /// commits made during the same iteration; the semantics are the same
    /// whether the work runs on one thread or many. The default is `false`
    /// and the sequential [`Kernel::reduce`] is used.
    fn two_phase(&self) -> bool {
        false
    }

    /// First phase: extracts the pure data the heavy computation needs.
    ///
    /// Called only for kernels with [`Kernel::two_phase`]. May add nodes to the
    /// graph (like `reduce`) but must not union. Return
    /// [`Prepared::Done`] when the node needs no heavy work.
    fn prepare(
        &self,
        _cx: &mut Cx<'_>,
        _node: NodeId,
    ) -> Prepared {
        Prepared::Done(Outcome::Pass)
    }

    /// Second phase: turns the result of the [`PreparedWork`] of `node` into an
    /// outcome (runs sequentially, in node order, with graph access).
    fn commit(
        &self,
        _cx: &mut Cx<'_>,
        _node: NodeId,
        _result: Box<dyn std::any::Any + Send>,
    ) -> Outcome {
        Outcome::Pass
    }
}

/// Heavy computation of a two-phase [`Kernel`] that no longer needs the graph.
pub trait PreparedWork: Send {
    /// Runs the computation; the result is handed to [`Kernel::commit`].
    fn run(self: Box<Self>) -> Box<dyn std::any::Any + Send>;
}

/// Result of [`Kernel::prepare`].
pub enum Prepared {
    /// The node is decided without heavy work.
    Done(Outcome),
    /// Heavy work to run (possibly in parallel) before `commit`.
    Work(Box<dyn PreparedWork>),
}

/// The executable part of a rule.
#[derive(Clone)]
pub enum Action {
    /// Declarative rewrite.
    Rewrite(Rewrite),
    /// Procedural kernel.
    Kernel(Arc<dyn Kernel>),
}

/// A named, tiered identity transformation.
#[derive(Clone)]
pub struct Rule {
    /// Name for reports and debugging.
    pub name: Arc<str>,
    /// Scheduling tier.
    pub tier: Tier,
    /// What the rule does.
    pub action: Action,
}

impl fmt::Debug for Rule {
    fn fmt(
        &self,
        f: &mut fmt::Formatter<'_>,
    ) -> fmt::Result {
        write!(f, "Rule({:?}, {:?})", self.name, self.tier)
    }
}

/// Error raised while installing a rule set into a graph.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum RuleError {
    /// Rule text could not be parsed.
    Parse {
        /// The rule text.
        rule: String,
        /// The parser's complaint.
        error: ParseError,
    },
    /// An operator clashes with an existing registration.
    Op(OpConflict),
    /// The rule is syntactically fine but not a valid identity schema.
    Invalid {
        /// The rule text.
        rule: String,
        /// Why it was rejected.
        reason: &'static str,
    },
}

impl fmt::Display for RuleError {
    fn fmt(
        &self,
        f: &mut fmt::Formatter<'_>,
    ) -> fmt::Result {
        match self {
            | Self::Parse { rule, error } => write!(f, "in rule `{rule}`: {error}"),
            | Self::Op(conflict) => write!(f, "{conflict}"),
            | Self::Invalid { rule, reason } => write!(f, "rule `{rule}` rejected: {reason}"),
        }
    }
}

impl std::error::Error for RuleError {}

impl From<OpConflict> for RuleError {
    fn from(value: OpConflict) -> Self {
        Self::Op(value)
    }
}

/// The installed form of one or more rule sets: rules and window passes
/// bound to the operator ids of one particular graph.
#[derive(Clone, Default)]
pub struct Program {
    /// All rules, in installation order.
    pub rules: Vec<Rule>,
    /// Window passes, in installation order.
    pub passes: Vec<Arc<dyn WindowPass>>,
    installed: Vec<Arc<str>>,
}

impl fmt::Debug for Program {
    fn fmt(
        &self,
        f: &mut fmt::Formatter<'_>,
    ) -> fmt::Result {
        write!(
            f,
            "Program({:?}: {} rules, {} passes)",
            self.installed,
            self.rules.len(),
            self.passes.len()
        )
    }
}

impl Program {
    /// Names of the rule sets installed so far, dependencies included.
    #[must_use]
    pub fn installed(&self) -> &[Arc<str>] {
        &self.installed
    }
}

/// Collects the operators, rules and passes of a rule set while it is
/// installed into a particular graph.
pub struct Installer<'g> {
    graph: &'g mut Graph,
    program: &'g mut Program,
    rule_set: Arc<str>,
}

impl<'g> Installer<'g> {
    /// Starts an installation into `graph`, appending to `program`.
    ///
    /// Operators registered through this installer are attributed to the
    /// empty rule set; use [`Installer::for_set`] inside a rule set so that
    /// the manifest can say where an operator came from.
    pub fn new(
        graph: &'g mut Graph,
        program: &'g mut Program,
    ) -> Self {
        Self {
            graph,
            program,
            rule_set: Arc::from(""),
        }
    }

    /// Starts an installation attributed to the rule set `name`.
    pub fn for_set(
        graph: &'g mut Graph,
        program: &'g mut Program,
        name: &str,
    ) -> Self {
        Self {
            graph,
            program,
            rule_set: Arc::from(name),
        }
    }

    /// The graph being installed into.
    pub const fn graph(&mut self) -> &mut Graph {
        self.graph
    }

    /// Registers (or re-finds) an operator.
    ///
    /// # Errors
    /// Fails when the name is taken by an incompatible operator.
    pub fn op(
        &mut self,
        desc: OpDescriptor,
    ) -> Result<OpId, RuleError> {
        let name = desc.name.to_string();
        let lowering = desc.jit;
        let desc = desc.owned_by(&self.rule_set);
        let op = self.graph.ops_mut().register(desc)?;
        if let Some(lowering) = lowering {
            self.graph.ops_mut().set_attr(op, lowering);
        }
        if self
            .graph
            .ops()
            .attr::<crate::graph::dim::DimRule>(op)
            .is_none()
            && let Some(rule) = crate::graph::dim::default_rule(&name)
        {
            self.graph.ops_mut().set_attr(op, rule);
        }
        Ok(op)
    }

    /// Attaches a dimension rule to an operator (see `docs/DIMENSIONS.md`).
    pub fn dim(
        &mut self,
        op: OpId,
        rule: crate::graph::dim::DimRule,
    ) {
        self.graph.ops_mut().set_attr(op, rule);
    }

    /// Attach the ordinary dimension rule and mark the separate absent branch.
    pub(crate) fn optional_scalar(
        &mut self,
        name: &str,
        rule: crate::graph::dim::DimRule,
    ) -> Result<(), RuleError> {
        let op = self.graph.ops().lookup(name).ok_or_else(|| {
            RuleError::Invalid {
                rule: format!("dimensions/{name}"),
                reason: "operator is not registered",
            }
        })?;
        self.dim(op, rule);
        self.graph
            .ops_mut()
            .set_attr(op, crate::graph::dim::OptionalScalar);
        Ok(())
    }

    /// Adds rewrites written as text, one per entry:
    ///
    /// ```text
    /// name: lhs => rhs
    /// name: lhs => rhs if guard(?a), !guard(?b, ?c)
    /// name: lhs <=> rhs          (both directions)
    /// ```
    ///
    /// # Errors
    /// Fails on the first entry that does not parse or is not a valid
    /// identity schema (for example a right-hand side using a variable the
    /// left-hand side does not bind).
    pub fn rewrites(
        &mut self,
        tier: Tier,
        texts: &[&str],
    ) -> Result<(), RuleError> {
        for text in texts {
            self.rewrite(tier, text)?;
        }
        Ok(())
    }

    /// Legacy declarative plugin rules remain available to saturation.
    /// Their applications have no proof of the asserted equality.
    #[allow(
        clippy::single_call_fn,
        reason = "expose distinct provenance for the plugin registration boundary"
    )]
    pub(crate) fn plugin_rewrites(
        &mut self,
        tier: Tier,
        texts: &[&str],
    ) -> Result<(), RuleError> {
        let start = self.program.rules.len();
        self.rewrites(tier, texts)?;
        let unchecked: Arc<Predicate> = Arc::new(|_, _| true);
        for rule in self.program.rules.iter_mut().skip(start) {
            if let Action::Rewrite(rewrite) = &mut rule.action {
                rewrite.guards.push(Guard::Custom(Arc::clone(&unchecked)));
            }
        }
        Ok(())
    }

    fn rewrite(
        &mut self,
        tier: Tier,
        text: &str,
    ) -> Result<(), RuleError> {
        let parse_err = |error: ParseError| {
            RuleError::Parse {
                rule: text.to_owned(),
                error,
            }
        };
        let invalid = |reason: &'static str| {
            RuleError::Invalid {
                rule: text.to_owned(),
                reason,
            }
        };
        let (name, body) = text
            .split_once(':')
            .ok_or_else(|| invalid("missing `name:` prefix"))?;
        let name = name.trim();

        let mut vars = VarNames::default();
        let mut parser = Parser::new(body, self.graph, &mut vars, false);
        let lhs = parser.expr().map_err(parse_err)?;
        let both_ways = if parser.eat("<=>") {
            true
        } else if parser.eat("=>") {
            false
        } else {
            return Err(parse_err(ParseError {
                message: "expected `=>` or `<=>`".to_owned(),
                offset: parser.offset(),
            }));
        };
        let rhs = parser.expr().map_err(parse_err)?;
        let mut guards = Vec::new();
        if parser.ident() == Some("if") {
            loop {
                guards.push(parse_guard(&mut parser).map_err(parse_err)?);
                if !parser.eat(",") {
                    break;
                }
            }
        }
        if !parser.at_end() {
            return Err(parse_err(ParseError {
                message: "unexpected trailing input".to_owned(),
                offset: parser.offset(),
            }));
        }
        let nvars = vars.len();

        let mut directions = vec![(lhs.clone(), rhs.clone(), name.to_owned())];
        if both_ways {
            directions.push((rhs, lhs, format!("{name}-rev")));
        }
        for (lhs, rhs, name) in directions {
            let Some(root) = lhs.root_op() else {
                return Err(invalid("left-hand side must be an operator application"));
            };
            if self.graph.ops().get(root).flags.has(OpFlags::LEAF) {
                return Err(invalid("left-hand side must be an operator application"));
            }
            let (mut bound, mut used) = (Vec::new(), Vec::new());
            lhs.vars(&mut bound);
            rhs.vars(&mut used);
            if used.iter().any(|v| !bound.contains(v)) {
                return Err(invalid(
                    "right-hand side uses a variable the left-hand side does not bind",
                ));
            }
            self.program.rules.push(Rule {
                name: Arc::from(name),
                tier,
                action: Action::Rewrite(Rewrite {
                    lhs,
                    rhs,
                    guards: guards.clone(),
                    nvars,
                }),
            });
        }
        Ok(())
    }

    /// Adds *definitions*: operators whose meaning is a formula in their
    /// arguments, one per entry:
    ///
    /// ```text
    /// kinetic_energy(m, v) := m * v^2 / 2
    /// lorentz_factor(v) := (1 - v^2 / c_0^2)^(-1/2)
    /// ```
    ///
    /// Each name is registered as a heavy operator of the given arity and
    /// reduced by instantiating its body, so a definition may use any
    /// operator installed before it — including requests such as `diff`,
    /// which are then reduced in turn. Identifiers in the body that are
    /// not parameters are ordinary symbols (or nullary operators).
    ///
    /// # Errors
    /// Fails when an entry is malformed, its body does not parse, or the
    /// name clashes with an operator of a different signature.
    pub fn define(
        &mut self,
        texts: &[&str],
    ) -> Result<(), RuleError> {
        for text in texts {
            self.definition(text)?;
        }
        Ok(())
    }

    fn definition(
        &mut self,
        text: &str,
    ) -> Result<(), RuleError> {
        let invalid = |reason: &'static str| {
            RuleError::Invalid {
                rule: text.to_owned(),
                reason,
            }
        };
        let (head, body) = text
            .split_once(":=")
            .ok_or_else(|| invalid("missing `:=`"))?;
        let head = head.trim();
        let (name, params) = match head.split_once('(') {
            | Some((name, rest)) => {
                let inner = rest
                    .trim_end()
                    .strip_suffix(')')
                    .ok_or_else(|| invalid("missing `)` in the head"))?;
                let params: Vec<&str> = inner
                    .split(',')
                    .map(str::trim)
                    .filter(|p| !p.is_empty())
                    .collect();
                (name.trim(), params)
            },
            | None => (head, Vec::new()),
        };
        let is_ident = |s: &str| {
            s.chars()
                .next()
                .is_some_and(|c| c.is_alphabetic() || c == '_')
                && s.chars().all(|c| c.is_alphanumeric() || c == '_')
        };
        // A plugin operator keeps its namespace in its name
        // (`mydomain/softplus`): every `/`-separated segment is an identifier.
        let is_name = |s: &str| s.split('/').all(is_ident);
        if !is_name(name) || !params.iter().all(|p| is_ident(p)) {
            return Err(invalid("the head must be `name(param, ...)`"));
        }
        let arity = u8::try_from(params.len()).map_err(|_| invalid("too many parameters"))?;
        let op = self.op(OpDescriptor::new(name, super::op::Arity::Fixed(arity))
            .flags(OpFlags::HEAVY)
            .cost(100))?;
        let mut vars = VarNames::default();
        for p in &params {
            vars.index(p);
        }
        let marked = mark_parameters(body, &params);
        let mut parser = Parser::new(&marked, self.graph, &mut vars, false);
        let parse_err = |error: ParseError| {
            RuleError::Parse {
                rule: text.to_owned(),
                error,
            }
        };
        let pat = parser.expr().map_err(parse_err)?;
        if !parser.at_end() {
            return Err(parse_err(ParseError {
                message: "unexpected trailing input".to_owned(),
                offset: parser.offset(),
            }));
        }
        if vars.len() != params.len() {
            return Err(invalid(
                "the body uses a pattern variable that is not a parameter",
            ));
        }
        let body = Arc::new(
            DefinitionBody::from_pattern(self.graph, op, pat)
                .ok_or_else(|| invalid("the body contains an unsupported literal"))?,
        );
        if let Some(previous) = self.graph.ops().attr::<Arc<DefinitionBody>>(op) {
            return if *previous == body {
                Ok(())
            } else {
                Err(invalid("the operator already has a different definition"))
            };
        }
        self.graph.ops_mut().set_attr(op, Arc::clone(&body));
        self.kernel(
            &format!("define/{name}"),
            Tier::Reduce,
            Definition { op, body },
        );
        Ok(())
    }

    /// Adds a procedural kernel.
    pub fn kernel(
        &mut self,
        name: &str,
        tier: Tier,
        kernel: impl Kernel + 'static,
    ) {
        self.program.rules.push(Rule {
            name: Arc::from(name),
            tier,
            action: Action::Kernel(Arc::new(kernel)),
        });
    }

    /// Installs a [`CertifiedKernel`](super::deduction::CertifiedKernel) via
    /// [`CertifiedKernelBridge`](super::deduction::CertifiedKernelBridge),
    /// automatically verifying judgments and recording proof-trace edges.
    pub fn certified_kernel<K: super::deduction::CertifiedKernel + 'static>(
        &mut self,
        tier: Tier,
        ops: Vec<OpId>,
        kernel: K,
    ) {
        let name = kernel.name();
        self.kernel(
            name,
            tier,
            super::deduction::CertifiedKernelBridge { ops, inner: kernel },
        );
    }

    /// Adds a window pass, run during local optimisation of tree windows.
    pub fn pass(
        &mut self,
        pass: impl WindowPass + 'static,
    ) {
        self.program.passes.push(Arc::new(pass));
    }
}

/// Prefixes every parameter name occurring as an identifier in `body`
/// with `?`, turning it into a pattern variable. An identifier directly
/// followed by `(` is a function name and left alone.
fn mark_parameters(
    body: &str,
    params: &[&str],
) -> String {
    let mut out = String::with_capacity(body.len().saturating_add(8));
    let chars: Vec<char> = body.chars().collect();
    let mut k = 0;
    while k < chars.len() {
        let c = chars[k];
        let starts_ident = (c.is_alphabetic() || c == '_')
            && (k == 0
                || !(chars[k - 1].is_alphanumeric() || chars[k - 1] == '_' || chars[k - 1] == '?'))
            && (k == 0 || !chars[k - 1].is_ascii_digit());
        if !starts_ident {
            out.push(c);
            k += 1;
            continue;
        }
        let start = k;
        while k < chars.len() && (chars[k].is_alphanumeric() || chars[k] == '_') {
            k += 1;
        }
        let ident: String = chars[start..k].iter().collect();
        let next = chars[k..].iter().find(|c| !c.is_whitespace());
        if params.contains(&ident.as_str()) && next != Some(&'(') {
            out.push('?');
        }
        out.push_str(&ident);
    }
    out
}

/// The kernel behind [`Installer::define`].
struct Definition {
    op: OpId,
    body: Arc<DefinitionBody>,
}

impl Kernel for Definition {
    fn ops(&self) -> Vec<OpId> {
        vec![self.op]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        // Concrete input definitions have already expanded before search.
        // A scope-sensitive call generated by a rewrite cannot safely vary an
        // argument once its e-class may contain point-specialized forms.
        if self.body.scope_sensitive && cx.graph.deduction_context().is_some() {
            return Outcome::Pass;
        }
        let args = cx.graph.children(node).to_vec();
        self.body
            .instantiate(cx.graph, &args)
            .map_or(Outcome::Pass, Outcome::Equal)
    }
}

fn parse_guard(parser: &mut Parser<'_>) -> Result<Guard, ParseError> {
    let fail = |parser: &Parser<'_>, message: &str| {
        ParseError {
            message: message.to_owned(),
            offset: parser.offset(),
        }
    };
    if parser.eat("!") {
        return Ok(Guard::Not(Box::new(parse_guard(parser)?)));
    }
    let name = parser
        .ident()
        .ok_or_else(|| fail(parser, "expected a guard name"))?;
    if !parser.eat("(") {
        return Err(fail(parser, "expected `(` after guard name"));
    }
    let mut args = Vec::new();
    loop {
        match parser.expr()? {
            | Pat::Var(v) => args.push(v),
            | _ => return Err(fail(parser, "guard arguments must be pattern variables")),
        }
        if parser.eat(")") {
            break;
        }
        if !parser.eat(",") {
            return Err(fail(parser, "expected `,` or `)`"));
        }
    }
    match (name, args.as_slice()) {
        | ("free_of", [a, x]) => Ok(Guard::FreeOf(*a, *x)),
        | ("same", [a, b]) => Ok(Guard::Same(*a, *b)),
        | ("number", [a]) => Ok(Guard::IsNumber(*a)),
        | ("integer", [a]) => Ok(Guard::IsInteger(*a)),
        | ("symbol", [a]) => Ok(Guard::IsSymbol(*a)),
        | ("nonzero", [a]) => Ok(Guard::NonZero(*a)),
        | ("positive", [a]) => Ok(Guard::Positive(*a)),
        | ("negative", [a]) => Ok(Guard::Negative(*a)),
        | ("nonnegative", [a]) => Ok(Guard::NonNegative(*a)),
        | ("real", [a]) => Ok(Guard::Real(*a)),
        | ("finite", [a]) => Ok(Guard::Finite(*a)),
        | ("holds", [a]) => Ok(Guard::Holds(*a)),
        | _ => Err(fail(parser, "unknown guard or wrong number of arguments")),
    }
}

type InstallFn = dyn Fn(&mut Installer<'_>) -> Result<(), RuleError> + Send + Sync;

/// What a rule set declares about itself, for the manifest.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RuleSetMeta {
    /// Version of the set's rules and operators.
    pub version: String,
    /// Version of rssn it appeared in.
    pub since: String,
    /// How settled it is.
    pub stability: crate::kernel::signature::Stability,
    /// Capabilities it provides (`calculus`, `ode`, `units`, ...).
    pub capabilities: Vec<String>,
}

impl RuleSetMeta {
    /// The metadata of a set named `name` that declares nothing: it is
    /// stable, appeared in `0.1`, and provides a capability of its own name.
    #[must_use]
    pub fn of(name: &str) -> Self {
        Self {
            version: env!("CARGO_PKG_VERSION").to_owned(),
            since: "0.1".to_owned(),
            stability: crate::kernel::signature::Stability::Stable,
            capabilities: vec![name.to_owned()],
        }
    }
}

/// A named group of operators and rules for one mathematical domain.
///
/// A rule set is a *recipe*: installing it into a graph registers its
/// operators there and yields rules bound to that graph's operator ids.
#[derive(Clone)]
pub struct RuleSet {
    name: Arc<str>,
    deps: Vec<Self>,
    install: Arc<InstallFn>,
    meta: RuleSetMeta,
}

impl fmt::Debug for RuleSet {
    fn fmt(
        &self,
        f: &mut fmt::Formatter<'_>,
    ) -> fmt::Result {
        write!(f, "RuleSet({:?})", self.name)
    }
}

impl RuleSet {
    /// Defines a rule set.
    pub fn new(
        name: &str,
        install: impl Fn(&mut Installer<'_>) -> Result<(), RuleError> + Send + Sync + 'static,
    ) -> Self {
        Self {
            name: Arc::from(name),
            deps: Vec::new(),
            install: Arc::new(install),
            meta: RuleSetMeta::of(name),
        }
    }

    /// Declares the set's version, the version it appeared in and the
    /// capabilities it provides.
    #[must_use]
    pub fn about(
        mut self,
        version: &str,
        since: &str,
        capabilities: &[&str],
    ) -> Self {
        version.clone_into(&mut self.meta.version);
        since.clone_into(&mut self.meta.since);
        self.meta.capabilities = capabilities.iter().map(|c| (*c).to_owned()).collect();
        self
    }

    /// Declares the set's stability.
    #[must_use]
    pub const fn stability(
        mut self,
        stability: crate::kernel::signature::Stability,
    ) -> Self {
        self.meta.stability = stability;
        self
    }

    /// The set's metadata.
    #[must_use]
    pub const fn meta(&self) -> &RuleSetMeta {
        &self.meta
    }

    /// Declares that `dep` must be installed before this set.
    #[must_use]
    pub fn needs(
        mut self,
        dep: Self,
    ) -> Self {
        self.deps.push(dep);
        self
    }

    /// The set's name.
    #[must_use]
    pub fn name(&self) -> &str {
        &self.name
    }

    /// A clone of this recipe, including the manifest and dependency recipes.
    pub(crate) fn same_recipe(
        &self,
        other: &Self,
    ) -> bool {
        Arc::ptr_eq(&self.install, &other.install)
            && self.name == other.name
            && self.meta == other.meta
            && self.deps.len() == other.deps.len()
            && self
                .deps
                .iter()
                .zip(&other.deps)
                .all(|(left, right)| left.same_recipe(right))
    }

    /// Installs this set and its dependencies (each at most once, in
    /// dependency order) into `graph`, appending to `program`.
    ///
    /// # Errors
    /// Propagates the first [`RuleError`].
    pub fn install_into(
        &self,
        graph: &mut Graph,
        program: &mut Program,
    ) -> Result<(), RuleError> {
        if program.installed.contains(&self.name) {
            return Ok(());
        }
        program.installed.push(Arc::clone(&self.name));
        for dep in &self.deps {
            dep.install_into(graph, program)?;
        }
        (self.install)(&mut Installer::for_set(graph, program, &self.name))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::op::Arity;

    fn trig() -> RuleSet {
        RuleSet::new("trig", |i| {
            i.op(OpDescriptor::new("sin", Arity::Fixed(1)))?;
            i.op(OpDescriptor::new("cos", Arity::Fixed(1)))?;
            i.rewrites(Tier::Normalize, &["pythagoras: sin(?x)^2 + cos(?x)^2 => 1"])
        })
    }

    fn install(set: &RuleSet) -> Result<(Graph, Vec<Rule>), RuleError> {
        let mut g = Graph::new();
        let mut program = Program::default();
        set.install_into(&mut g, &mut program)?;
        Ok((g, program.rules))
    }

    #[test]
    fn install_registers_ops_and_rules() {
        let (g, rules) = install(&trig()).unwrap_or_else(|e| panic!("{e}"));
        assert!(g.ops().lookup("sin").is_some());
        assert_eq!(rules.len(), 1);
        assert_eq!(rules.first().map(|r| &*r.name), Some("pythagoras"));
    }

    #[test]
    fn dependencies_install_once() {
        let a = trig();
        let b = RuleSet::new("b", |_| Ok(())).needs(a.clone());
        let c = RuleSet::new("c", |_| Ok(())).needs(a).needs(b);
        let (_, rules) = install(&c).unwrap_or_else(|e| panic!("{e}"));
        assert_eq!(rules.len(), 1);
    }

    #[test]
    fn bidirectional_rules_expand_to_two() {
        let set = RuleSet::new("s", |i| {
            i.rewrites(Tier::Explore, &["dist: ?a*(?b + ?c) <=> ?a*?b + ?a*?c"])
        });
        let (_, rules) = install(&set).unwrap_or_else(|e| panic!("{e}"));
        let names: Vec<&str> = rules.iter().map(|r| &*r.name).collect();
        assert_eq!(names, vec!["dist", "dist-rev"]);
    }

    #[test]
    fn invalid_rules_are_rejected() {
        let cases = [
            "no-name ?a + 0 => ?a",
            "unbound: ?a + 0 => ?b",
            "var-root: ?a => ?a + 0",
            "arrow: ?a + 0 -> ?a",
            "guard: ?a + 0 => ?a if wibble(?a)",
            "guard-arity: ?a + 0 => ?a if number(?a, ?a)",
            "trailing: ?a + 0 => ?a )",
            "unknown-op: frob(?a) => ?a",
        ];
        for case in cases {
            let set = RuleSet::new("s", move |i| i.rewrites(Tier::Normalize, &[case]));
            assert!(install(&set).is_err(), "`{case}` should be rejected");
        }
        // A reversed rule whose new left-hand side is a bare variable.
        let set = RuleSet::new("s", |i| {
            i.rewrites(Tier::Normalize, &["rev: ?a + 0 <=> ?a"])
        });
        assert!(install(&set).is_err());
    }

    #[test]
    fn finite_guard_checks_the_entire_arithmetic_spine() {
        let mut graph = Graph::new();
        let two = graph.int(2);
        let mut finite = graph.sym("x");
        let mut infinite = graph.float(f64::INFINITY);
        for _ in 0..100 {
            finite = graph.node(crate::graph::op::core::POW, &[finite, two]);
            infinite = graph.node(crate::graph::op::core::POW, &[infinite, two]);
        }
        assert!(is_finite_class(&graph, finite));
        assert!(!is_finite_class(&graph, infinite));
    }

    #[test]
    fn guards_evaluate() {
        let set = RuleSet::new("s", |i| {
            i.rewrites(
                Tier::Normalize,
                &["g: ?a * ?x => ?a if free_of(?a, ?x), !number(?x), nonzero(?a)"],
            )
        });
        let (mut g, rules) = install(&set).unwrap_or_else(|e| panic!("{e}"));
        let Some(Action::Rewrite(rw)) = rules.first().map(|r| r.action.clone()) else {
            panic!("expected a rewrite");
        };
        let (two, x, y) = (g.int(2), g.sym("x"), g.sym("y"));
        let zero = g.int(0);
        assert!(rw.admits(&g, &[two, x]));
        assert!(!rw.admits(&g, &[x, x]), "x is not free of x");
        assert!(!rw.admits(&g, &[y, x]), "y is not known to be nonzero");
        assert!(!rw.admits(&g, &[zero, x]));
        assert!(
            !rw.admits(&g, &[two, two]),
            "2 is not a symbol, so free_of cannot be established"
        );
    }

    #[test]
    fn definitions_expand() {
        let set = RuleSet::new("s", |i| {
            i.op(OpDescriptor::new("sin", Arity::Fixed(1)))?;
            i.define(&[
                "sq(x) := x * x",
                "wave(a, x) := list(a, sin(x), x_0)",
                "two := 2",
            ])
        })
        .needs(RuleSet::new("arith", |_| Ok(())));
        let mut g = Graph::new();
        let engine = Engine::install(&mut g, &[set]).unwrap_or_else(|e| panic!("{e}"));
        let root = g.parse("wave(sq(y), two)").unwrap_or(NodeId::NONE);
        engine.run(
            &mut g,
            &[root],
            &Env::symbolic(),
            &Saturate,
            &Budget::default(),
        );
        let expected = g.parse("list(y * y, sin(2), x_0)").unwrap_or(NodeId::NONE);
        assert!(g.same(root, expected));
        for bad in ["nohead x", "f(x := x", "f(1) := 1", "f(x) := ?y"] {
            let set = RuleSet::new("s", move |i| i.define(&[bad]));
            assert!(install(&set).is_err(), "`{bad}` should be rejected");
        }
    }

    #[test]
    fn env_bindings() {
        let mut g = Graph::new();
        let (x, y) = (g.interner_mut().symbol("x"), g.interner_mut().symbol("y"));
        let mut env = Env::numeric(1e-6);
        env.bind(y, 2.0);
        env.bind(x, 1.0);
        env.bind(y, 3.0);
        assert_eq!(env.value(x), Some(1.0));
        assert_eq!(env.value(y), Some(3.0));
        assert_eq!(env.bindings().len(), 2);
        assert!(env.numeric);
        assert!(!Env::symbolic().numeric);
    }

    #[test]
    fn rewrite_build_reattaches_rest() {
        let (mut g, rules) = install(&trig()).unwrap_or_else(|e| panic!("{e}"));
        let Some(Action::Rewrite(rw)) = rules.first().map(|r| r.action.clone()) else {
            panic!("expected a rewrite");
        };
        let node = g.parse("sin(t)^2 + cos(t)^2 + k").unwrap_or(NodeId::NONE);
        let matches = rw.lhs.matches(&g, node, rw.nvars, 8);
        let built = matches.first().and_then(|m| rw.build(&mut g, m));
        assert_eq!(built, g.parse("1 + k").ok());
    }
}
