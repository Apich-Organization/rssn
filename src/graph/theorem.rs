//! Checked applications of binder-aware theorem schemas.
//!
//! Registration only supplies proposals. The trusted kernel below derives
//! and checks concrete equality. A registration cannot install a new axiom.

use std::borrow::Cow;
use std::collections::BTreeMap;
use std::collections::BTreeSet;
use std::sync::Arc;

use super::CostModel;
use super::Cx;
use super::EqualitySupport;
use super::Facts;
use super::Graph;
use super::Installer;
use super::Kernel;
use super::NodeId;
use super::OpId;
use super::Outcome;
use super::RuleError;
use super::ScopedMatch;
use super::ScopedPattern;
use super::SizeCost;
use super::Tier;
use super::deduction::VaryingArguments;
use super::op::core;
use super::subst::in_scope;
use crate::deduction::Certificate;
use crate::deduction::Comparison;
use crate::deduction::Context;
use crate::deduction::Relation;

const SCHEMA_FUEL: usize = 96;
const MATCH_FUEL: usize = 512;
const PROOF_FUEL: usize = 96;
const TERM_FUEL: usize = 512;
const MAX_DEPTH: usize = 48;
const MAX_CLASS_CANDIDATES: usize = 24;

/// A term built from the captures of a scoped theorem.
///
/// Template binders always choose fresh names. A capture can be applied to entire terms,
/// including newly bound variables and other capture applications.
#[derive(Clone, Debug)]
pub enum ScopedTemplate {
    /// A concrete term from the installer's graph.
    Exact(NodeId),
    /// A reference to the enclosing variable at this de Bruijn depth.
    Bound(usize),
    /// The declaration slot of a registered binding operator.
    Declaration,
    /// Rebuild one operator with instantiated children.
    Node(OpId, Vec<Self>),
    /// Instantiate the matched abstraction by simultaneous substitution.
    Apply {
        /// The matched metavariable.
        id: u32,
        /// Terms replacing the parameters in their declared order.
        arguments: Vec<Self>,
    },
}

/// A binder-aware theorem proposal, replayed for each concrete application.
#[derive(Clone, Debug)]
pub struct ScopedTheorem {
    left: ScopedPattern,
    right: ScopedTemplate,
    conditions: Vec<ScopedTemplate>,
}

impl ScopedTheorem {
    /// Propose the template as a smaller equivalent of the matched pattern.
    #[must_use]
    pub const fn new(
        left: ScopedPattern,
        right: ScopedTemplate,
    ) -> Self {
        Self {
            left,
            right,
            conditions: Vec::new(),
        }
    }

    /// Require an additional concrete exact predicate for an application.
    /// The instantiated equality still requires its own independent proof.
    #[must_use]
    pub fn requiring(
        mut self,
        condition: ScopedTemplate,
    ) -> Self {
        self.conditions.push(condition);
        self
    }
}

impl Installer<'_> {
    /// Register a terminating, binder-aware theorem candidate.
    ///
    /// Registration supplies neither an axiom nor a verification callback.
    /// Every candidate equality goes through the same proof checker.
    /// Heavy requests are handled during reduction. Theorems with ordinary
    /// operator heads run during normalization.
    ///
    /// # Errors
    /// The pattern must have a concrete operator head. Binding depth,
    /// capture arity, graph-local nodes and template size must be valid.
    pub fn scoped_theorem(
        &mut self,
        name: &str,
        theorem: ScopedTheorem,
    ) -> Result<(), RuleError> {
        let invalid = || {
            RuleError::Invalid {
                rule: name.to_owned(),
                reason: "invalid or oversized scoped pattern, template, or condition",
            }
        };
        let ScopedPattern::Node(op, _) = theorem.left else {
            return Err(invalid());
        };
        let mut schema = Schema {
            graph: self.graph(),
            captures: BTreeMap::new(),
            fuel: SCHEMA_FUEL,
        };
        schema.pattern(&theorem.left, 0).ok_or_else(&invalid)?;
        schema.template(&theorem.right, 0).ok_or_else(&invalid)?;
        for condition in &theorem.conditions {
            schema.template(condition, 0).ok_or_else(&invalid)?;
        }
        let tier = if self.graph().ops().get(op).flags.has(super::OpFlags::HEAVY) {
            Tier::Reduce
        } else {
            Tier::Normalize
        };
        self.graph().certified_search = true;
        self.kernel(name, tier, TheoremKernel { op, theorem });
        Ok(())
    }
}

struct Schema<'a> {
    graph: &'a Graph,
    captures: BTreeMap<u32, usize>,
    fuel: usize,
}

impl Schema<'_> {
    fn spend(&mut self) -> Option<()> {
        self.fuel = self.fuel.checked_sub(1)?;
        Some(())
    }

    fn exact(
        &self,
        id: NodeId,
    ) -> Option<()> {
        (id.index() < self.graph.len()).then_some(())
    }

    fn shape(
        &self,
        op: OpId,
        children: usize,
    ) -> Option<&super::op::OpDescriptor> {
        let desc = self.graph.ops().try_get(op)?;
        if !desc.arity.accepts(children) || desc.flags.has(super::OpFlags::LEAF) {
            return None;
        }
        if let Some(binder) = desc.binder
            && (usize::from(binder.var) >= children
                || in_scope(usize::from(binder.var), binder.scope))
        {
            return None;
        }
        Some(desc)
    }

    fn pattern(
        &mut self,
        item: &ScopedPattern,
        height: usize,
    ) -> Option<()> {
        self.spend()?;
        match item {
            | ScopedPattern::Exact(node) => self.exact(*node),
            | ScopedPattern::Bound(depth) => (*depth < height).then_some(()),
            | ScopedPattern::Declaration => None,
            | ScopedPattern::Capture { id, arguments } => {
                let distinct: BTreeSet<_> = arguments.iter().copied().collect();
                if distinct.len() != arguments.len()
                    || arguments.iter().any(|&depth| depth >= height)
                {
                    return None;
                }
                let declared = self.captures.entry(*id).or_insert(arguments.len());
                (*declared == arguments.len()).then_some(())
            },
            | ScopedPattern::Node(op, children) => {
                let binder = self.shape(*op, children.len())?.binder;
                for (i, child) in children.iter().enumerate() {
                    if binder.is_some_and(|b| usize::from(b.var) == i) {
                        self.spend()?;
                        if !matches!(child, ScopedPattern::Declaration) {
                            return None;
                        }
                    } else {
                        let step = usize::from(binder.is_some_and(|b| in_scope(i, b.scope)));
                        self.pattern(child, height.checked_add(step)?)?;
                    }
                }
                Some(())
            },
        }
    }

    fn template(
        &mut self,
        item: &ScopedTemplate,
        height: usize,
    ) -> Option<()> {
        self.spend()?;
        match item {
            | ScopedTemplate::Exact(node) => self.exact(*node),
            | ScopedTemplate::Bound(depth) => (*depth < height).then_some(()),
            | ScopedTemplate::Declaration => None,
            | ScopedTemplate::Apply { id, arguments } => {
                if self.captures.get(id) != Some(&arguments.len()) {
                    return None;
                }
                for child in arguments {
                    self.template(child, height)?;
                }
                Some(())
            },
            | ScopedTemplate::Node(op, children) => {
                let binder = self.shape(*op, children.len())?.binder;
                for (i, child) in children.iter().enumerate() {
                    if binder.is_some_and(|b| usize::from(b.var) == i) {
                        self.spend()?;
                        if !matches!(child, ScopedTemplate::Declaration) {
                            return None;
                        }
                    } else {
                        let step = usize::from(binder.is_some_and(|b| in_scope(i, b.scope)));
                        self.template(child, height.checked_add(step)?)?;
                    }
                }
                Some(())
            },
        }
    }
}

impl ScopedTemplate {
    fn instantiate(
        &self,
        graph: &mut Graph,
        matched: &ScopedMatch,
        ambient: &mut Vec<NodeId>,
    ) -> Option<NodeId> {
        match self {
            | Self::Exact(node) => Some(*node),
            | Self::Bound(depth) => ambient.iter().rev().nth(*depth).copied(),
            | Self::Declaration => None,
            | Self::Apply { id, arguments } => {
                let capture = matched.captures.get(id)?;
                let arguments = arguments
                    .iter()
                    .map(|term| term.instantiate(graph, matched, ambient))
                    .collect::<Option<Vec<_>>>()?;
                capture.instantiate(graph, &arguments)
            },
            | Self::Node(op, children) => {
                let binder = graph.ops().try_get(*op)?.binder;
                let local = binder.map(|_| {
                    let symbol = graph.interner_mut().fresh_symbol("theorem");
                    graph.symbol_node(symbol)
                });
                let mut built = Vec::with_capacity(children.len());
                for (i, child) in children.iter().enumerate() {
                    let node = if let Some(binder) = binder {
                        let local = local?;
                        if i == usize::from(binder.var) {
                            local
                        } else if in_scope(i, binder.scope) {
                            ambient.push(local);
                            let node = child.instantiate(graph, matched, ambient);
                            ambient.pop();
                            node?
                        } else {
                            child.instantiate(graph, matched, ambient)?
                        }
                    } else {
                        child.instantiate(graph, matched, ambient)?
                    };
                    built.push(node);
                }
                graph.try_node(*op, &built)
            },
        }
    }
}

#[derive(Clone, Copy)]
struct PointSubstitution;

impl Graph {
    /// Opt in a built-in operator with the semantics of `evaluate_at`. The
    /// marker is crate-private so rule-set clients cannot assign semantics.
    pub(crate) fn mark_point_substitution(
        &mut self,
        op: OpId,
    ) {
        self.ops_mut().set_attr(op, PointSubstitution);
    }
}

struct TheoremKernel {
    op: OpId,
    theorem: ScopedTheorem,
}

impl Kernel for TheoremKernel {
    fn ops(&self) -> Vec<OpId> {
        vec![self.op]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        if cx.env.numeric {
            return Outcome::Pass;
        }
        self.application(cx.graph, node)
            .map_or(Outcome::Pass, Outcome::Equal)
    }

    fn revisit(&self) -> bool {
        true
    }
}

impl TheoremKernel {
    fn application(
        &self,
        graph: &mut Graph,
        root: NodeId,
    ) -> Option<NodeId> {
        let mut match_fuel = MATCH_FUEL;
        let matched = self.theorem.left.propose_at(graph, root, &mut match_fuel)?;
        let before = term_cost(graph, root, TERM_FUEL)?;
        let target = self
            .theorem
            .right
            .instantiate(graph, &matched, &mut Vec::new())?;
        if graph.same(root, target) || term_cost(graph, target, TERM_FUEL)? >= before {
            return None;
        }
        let mut support = EqualitySupport::default();
        for condition in &self.theorem.conditions {
            let term = condition.instantiate(graph, &matched, &mut Vec::new())?;
            support.extend(condition_support(graph, term)?);
        }
        let mut search_fuel = PROOF_FUEL;
        let proof = find_proof(
            graph,
            root,
            target,
            &Axes::new(),
            &mut search_fuel,
            MAX_DEPTH,
        )?;
        let mut replay_fuel = PROOF_FUEL;
        support.extend(check_proof(
            graph,
            root,
            target,
            &proof,
            &mut replay_fuel,
            MAX_DEPTH,
        )?);
        if scoped_support(&support) && !graph.is_proof_source(root) {
            return None;
        }
        graph.propose_certified_equality(root, target, support);
        Some(target)
    }
}

fn scoped_support(support: &EqualitySupport) -> bool {
    !support.premises.is_empty()
        || !support.premises.required_real_inputs().is_empty()
        || !support.real_inputs.is_empty()
}

fn term_cost(
    graph: &Graph,
    root: NodeId,
    mut fuel: usize,
) -> Option<u64> {
    let mut total = 0_u64;
    let mut pending = vec![(root, 1_u64)];
    while let Some((node, weight)) = pending.pop() {
        fuel = fuel.checked_sub(1)?;
        total = total.saturating_add(SizeCost.cost(graph, node)?.saturating_mul(weight));
        let next = weight.saturating_mul(SizeCost.scale(graph, node));
        pending.extend(graph.children(node).iter().map(|&child| (child, next)));
    }
    Some(total)
}

// These are proof objects, never rule registration callbacks. Replay derives
// each local judgment from the concrete terms supplied by its caller.
enum Proof {
    Alpha,
    Trace,
    Real(Certificate),
    ViaLeft(NodeId, Box<Self>),
    ViaRight(NodeId, Box<Self>),
    BetaLeft(NodeId, Box<Self>),
    BetaRight(NodeId, Box<Self>),
    Congruence {
        fresh: Option<NodeId>,
        parts: Vec<Self>,
    },
}

// Keep the typed and scoped kernels on exactly the same private
// interpretation. Neither a name nor a binder mask grants beta reduction.
pub(super) fn point_parts(
    graph: &Graph,
    root: NodeId,
) -> Option<[NodeId; 3]> {
    let op = graph.op(root);
    graph.ops().attr::<PointSubstitution>(op)?;
    let binder = graph.ops().get(op).binder?;
    if binder.var != 1 || binder.scope != 1 {
        return None;
    }
    graph.children(root).try_into().ok()
}

fn try_beta(
    graph: &mut Graph,
    root: NodeId,
) -> Option<NodeId> {
    let [body, variable, point] = point_parts(graph, root)?;
    graph.substitute_at(body, variable, point)
}

type Axes = BTreeSet<Arc<str>>;

struct CongruenceArgs {
    operands: Vec<CongruenceOperand>,
    varying: Axes,
    opened: Option<Axes>,
}

struct CongruenceOperand {
    left: NodeId,
    right: NodeId,
    opened: bool,
}

fn uniform_support(
    graph: &Graph,
    support: &EqualitySupport,
    axes: &Axes,
) -> bool {
    if axes.is_empty() || !scoped_support(support) {
        return true;
    }
    let Some(context) = graph.deduction_context() else {
        return false;
    };
    support
        .premises
        .uses()
        .len()
        .saturating_add(support.premises.domain_uses().len())
        .saturating_add(support.real_inputs.len())
        .saturating_add(support.premises.required_real_inputs().len())
        <= PROOF_FUEL
        && support.real_inputs.is_disjoint(axes)
        && support
            .real_inputs
            .iter()
            .all(|name| context.declares_real(name))
        && support
            .premises
            .required_real_inputs()
            .iter()
            .all(|name| context.declares_real(name))
        && context.supports_unvaried(&support.premises, axes)
}

fn add_axis(
    graph: &Graph,
    coordinate: NodeId,
    axes: &mut Axes,
) -> Option<()> {
    let coordinates = if graph.op(coordinate) == core::LIST {
        graph.children(coordinate)
    } else {
        std::slice::from_ref(&coordinate)
    };
    for &coordinate in coordinates {
        let symbol = graph.as_symbol(coordinate)?;
        axes.insert(Arc::from(graph.interner().symbol_name(symbol)));
    }
    Some(())
}

fn congr_args(
    graph: &mut Graph,
    left: NodeId,
    right: NodeId,
    fresh: Option<NodeId>,
) -> Option<CongruenceArgs> {
    let op = graph.op(left);
    let lhs = graph.children(left).to_vec();
    let rhs = graph.children(right).to_vec();
    if op != graph.op(right)
        || graph.payload(left) != graph.payload(right)
        || lhs.len() != rhs.len()
        || lhs.is_empty()
    {
        return None;
    }
    let descriptor = graph.ops().get(op);
    let binder = descriptor.binder;
    let varied = graph
        .ops()
        .attr::<VaryingArguments>(op)
        .map_or(&[][..], |spec| spec.0);
    let open = match (binder, fresh) {
        | (Some(binder), Some(fresh)) => {
            let slot = usize::from(binder.var);
            let left_parameter = *lhs.get(slot)?;
            let right_parameter = *rhs.get(slot)?;
            graph.as_symbol(left_parameter)?;
            graph.as_symbol(right_parameter)?;
            let symbol = graph.as_symbol(fresh)?;
            let name = graph.interner().symbol_name(symbol);
            if fresh == left_parameter
                || fresh == right_parameter
                || graph.contains_free(left, symbol)
                || graph.contains_free(right, symbol)
                || graph.local_assumption(symbol) != Facts::NONE
                || graph
                    .deduction_context()
                    .is_some_and(|context| context.mentions_symbol(name))
            {
                return None;
            }
            Some((
                binder,
                fresh,
                left_parameter,
                right_parameter,
                Arc::from(name),
            ))
        },
        | (None, None) => None,
        | _ => return None,
    };
    let mut operands = Vec::with_capacity(lhs.len());
    let mut varying = Axes::new();
    if varied.iter().any(|&slot| slot >= lhs.len()) {
        return None;
    }
    for (index, (mut a, mut b)) in lhs.into_iter().zip(rhs).enumerate() {
        let mut opened = false;
        if let Some((binder, fresh, left_parameter, right_parameter, _)) = &open {
            if index == usize::from(binder.var) {
                if varied.contains(&index) {
                    add_axis(graph, *fresh, &mut varying)?;
                }
                continue;
            }
            if in_scope(index, binder.scope) {
                a = graph.substitute_at(a, *left_parameter, *fresh)?;
                b = graph.substitute_at(b, *right_parameter, *fresh)?;
                opened = true;
            }
        }
        if varied.contains(&index) {
            // Coordinates specify the operation. Equality of their values
            // at a point cannot identify their differentiation directions.
            if a != b {
                return None;
            }
            add_axis(graph, a, &mut varying)?;
        } else {
            operands.push(CongruenceOperand {
                left: a,
                right: b,
                opened,
            });
        }
    }
    let opened = open.map(|(_, _, _, _, name)| {
        let mut axes = varying.clone();
        axes.insert(name);
        axes
    });
    Some(CongruenceArgs {
        operands,
        varying,
        opened,
    })
}

fn joined_axes<'a>(
    outer: &'a Axes,
    inner: &'a Axes,
) -> Cow<'a, Axes> {
    if outer.is_empty() {
        Cow::Borrowed(inner)
    } else if inner.is_empty() {
        Cow::Borrowed(outer)
    } else {
        Cow::Owned(outer.union(inner).cloned().collect())
    }
}

fn trace_under(
    graph: &Graph,
    left: NodeId,
    right: NodeId,
    axes: &Axes,
) -> Option<EqualitySupport> {
    if axes.is_empty() {
        graph.certified_proof_support(left, right)
    } else {
        graph.certified_support_where(left, right, &|support| {
            uniform_support(graph, support, axes)
        })
    }
}

fn find_proof(
    graph: &mut Graph,
    left: NodeId,
    right: NodeId,
    protected: &Axes,
    fuel: &mut usize,
    depth: usize,
) -> Option<Proof> {
    *fuel = fuel.checked_sub(1)?;
    let depth = depth.checked_sub(1)?;
    if graph.alpha_equivalent(left, right) {
        return Some(Proof::Alpha);
    }
    if graph.same(left, right) && trace_under(graph, left, right, protected).is_some() {
        return Some(Proof::Trace);
    }
    if let Some(next) = try_beta(graph, left)
        && next != left
        && let Some(nested) = find_proof(graph, next, right, protected, fuel, depth)
    {
        return Some(Proof::BetaLeft(next, Box::new(nested)));
    }
    if let Some(next) = try_beta(graph, right)
        && next != right
        && let Some(nested) = find_proof(graph, left, next, protected, fuel, depth)
    {
        return Some(Proof::BetaRight(next, Box::new(nested)));
    }
    let empty = Context::default();
    let context = graph.deduction_context().unwrap_or(&empty);
    if let Some((goal, real_inputs)) = real_goal(graph, context, left, right)
        && real_inputs.is_disjoint(protected)
        && let Some(proof) = context.prove(&goal)
        && (protected.is_empty()
            || context
                .check_with_support(&goal, &proof)
                .is_some_and(|support| context.supports_unvaried(&support, protected)))
    {
        return Some(Proof::Real(proof));
    }
    if graph.op(left) != graph.op(right) {
        return certified_bridge(graph, left, right, protected, fuel, depth, true)
            .or_else(|| certified_bridge(graph, right, left, protected, fuel, depth, false));
    }
    let fresh = graph.ops().get(graph.op(left)).binder.map(|_| {
        let symbol = graph.interner_mut().fresh_symbol("theorem");
        graph.symbol_node(symbol)
    });
    let args = congr_args(graph, left, right, fresh)?;
    let varying = joined_axes(protected, &args.varying);
    let opened = args
        .opened
        .as_ref()
        .map(|axes| joined_axes(protected, axes));
    let mut parts = Vec::with_capacity(args.operands.len());
    for operand in args.operands {
        let axes = if operand.opened {
            opened.as_deref()?
        } else {
            &varying
        };
        parts.push(find_proof(
            graph,
            operand.left,
            operand.right,
            axes,
            fuel,
            depth,
        )?);
    }
    Some(Proof::Congruence { fresh, parts })
}

// E-classes guide the search. An alternative contributes a step only if a
// certified path connects it to the original operand in the same scope.
fn certified_bridge(
    graph: &mut Graph,
    source: NodeId,
    target: NodeId,
    protected: &Axes,
    fuel: &mut usize,
    depth: usize,
    source_on_left: bool,
) -> Option<Proof> {
    if !graph.traces_proofs() {
        return None;
    }
    let head = graph.op(target);
    let arity = graph.children(target).len();
    let mut candidates: Vec<_> = graph
        .members(graph.find(source))
        .take(MAX_CLASS_CANDIDATES.min(*fuel))
        .filter(|&node| graph.op(node) == head && graph.children(node).len() == arity)
        .collect();
    candidates.sort_unstable_by_key(|&node| term_cost(graph, node, TERM_FUEL).unwrap_or(u64::MAX));
    // Each read-only replay sees the same prefix. Keep deterministic
    // candidate priority and reserve the mutating proof search for the
    // coordinator. Small classes stay lazy, including the first candidate.
    let mut candidates = candidates.into_iter();
    let first = candidates.next()?;
    let feasible = |next: &NodeId| trace_under(graph, source, *next, protected).is_some();
    let first_ok = feasible(&first);
    let tail = candidates.as_slice();
    let checked = (!first_ok && crate::execution::should_split(tail.len(), 8))
        .then(|| crate::kernels::par::map_slice(tail, 8, feasible));
    for (index, next) in std::iter::once(first).chain(candidates).enumerate() {
        *fuel = fuel.checked_sub(1)?;
        let admissible = if index == 0 {
            first_ok
        } else {
            checked
                .as_ref()
                .and_then(|v| v.get(index.saturating_sub(1)))
                .copied()
                .unwrap_or_else(|| trace_under(graph, source, next, protected).is_some())
        };
        if !admissible {
            continue;
        }
        let (left, right) = if source_on_left {
            (next, target)
        } else {
            (target, next)
        };
        if let Some(proof) = find_proof(graph, left, right, protected, fuel, depth) {
            return Some(if source_on_left {
                Proof::ViaLeft(next, Box::new(proof))
            } else {
                Proof::ViaRight(next, Box::new(proof))
            });
        }
    }
    None
}

fn check_proof(
    graph: &mut Graph,
    left: NodeId,
    right: NodeId,
    proof: &Proof,
    fuel: &mut usize,
    depth: usize,
) -> Option<EqualitySupport> {
    replay_under(graph, left, right, proof, &Axes::new(), fuel, depth)
}

fn replay_under(
    graph: &mut Graph,
    left: NodeId,
    right: NodeId,
    proof: &Proof,
    protected: &Axes,
    fuel: &mut usize,
    depth: usize,
) -> Option<EqualitySupport> {
    *fuel = fuel.checked_sub(1)?;
    let depth = depth.checked_sub(1)?;
    match proof {
        | Proof::Alpha => {
            graph
                .alpha_equivalent(left, right)
                .then(EqualitySupport::default)
        },
        | Proof::Trace => trace_under(graph, left, right, protected),
        | Proof::ViaLeft(next, nested) => {
            let mut support = trace_under(graph, left, *next, protected)?;
            support.extend(replay_under(
                graph, *next, right, nested, protected, fuel, depth,
            )?);
            Some(support)
        },
        | Proof::ViaRight(next, nested) => {
            let mut support = trace_under(graph, *next, right, protected)?;
            support.extend(replay_under(
                graph, left, *next, nested, protected, fuel, depth,
            )?);
            Some(support)
        },
        | Proof::Real(proof) => {
            let empty = crate::deduction::Context::default();
            let context = graph.deduction_context().unwrap_or(&empty);
            let (goal, real_inputs) = real_goal(graph, context, left, right)?;
            let premises = context.check_with_support(&goal, proof)?;
            Some(EqualitySupport {
                premises,
                real_inputs,
            })
        },
        | Proof::BetaLeft(next, nested) => {
            let actual = try_beta(graph, left)?;
            if !graph.alpha_equivalent(*next, actual) {
                return None;
            }
            replay_under(graph, *next, right, nested, protected, fuel, depth)
        },
        | Proof::BetaRight(next, nested) => {
            let actual = try_beta(graph, right)?;
            if !graph.alpha_equivalent(*next, actual) {
                return None;
            }
            replay_under(graph, left, *next, nested, protected, fuel, depth)
        },
        | Proof::Congruence { fresh, parts } => {
            let args = congr_args(graph, left, right, *fresh)?;
            if args.operands.len() != parts.len() {
                return None;
            }
            let mut support = EqualitySupport::default();
            let varying = joined_axes(protected, &args.varying);
            let opened = args
                .opened
                .as_ref()
                .map(|axes| joined_axes(protected, axes));
            for (operand, proof) in args.operands.into_iter().zip(parts) {
                let axes = if operand.opened {
                    opened.as_deref()?
                } else {
                    &varying
                };
                let child =
                    replay_under(graph, operand.left, operand.right, proof, axes, fuel, depth)?;
                if !uniform_support(graph, &child, axes) {
                    return None;
                }
                support.extend(child);
            }
            Some(support)
        },
    }
}

fn real_goal(
    graph: &Graph,
    context: &crate::deduction::Context,
    left: NodeId,
    right: NodeId,
) -> Option<(Comparison, BTreeSet<Arc<str>>)> {
    let mut inputs = BTreeSet::new();
    let mut declared = |name: &str| {
        inputs.insert(Arc::from(name));
        context.declares_real(name)
    };
    let left = graph.exact_real_form(left, &mut declared)?;
    let right = graph.exact_real_form(right, &mut declared)?;
    inputs
        .iter()
        .all(|name| context.declares_real(name))
        .then_some((Comparison::new(left, Relation::Eq, &right), inputs))
}

fn condition_support(
    graph: &Graph,
    predicate: NodeId,
) -> Option<EqualitySupport> {
    let empty = crate::deduction::Context::default();
    let context = graph.deduction_context().unwrap_or(&empty);
    let inputs = std::cell::RefCell::new(BTreeSet::new());
    let predicate = graph.lower_real_predicate(predicate, &|name| {
        inputs.borrow_mut().insert(Arc::from(name));
        context.declares_real(name)
    })?;
    let premises =
        context.check_predicate_with_support(&predicate, &context.prove_predicate(&predicate)?)?;
    let real_inputs = inputs.into_inner();
    real_inputs
        .iter()
        .all(|name| context.declares_real(name))
        .then_some(EqualitySupport {
            premises,
            real_inputs,
        })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::deduction::Predicate;
    use crate::deduction::PremiseOrigin;
    use crate::deduction::RealForm;
    use crate::graph::Arity;
    use crate::graph::OpDescriptor;

    #[test]
    fn replay_proves_congruence_of_alpha_renamed_open_bodies() {
        let mut graph = Graph::new();
        let point = graph
            .ops_mut()
            .register(OpDescriptor::new("point", Arity::Fixed(3)).binder(1, 0b1))
            .unwrap();
        graph.mark_point_substitution(point);
        graph
            .ops_mut()
            .register(OpDescriptor::new("bind", Arity::Fixed(2)).binder(1, 0b1))
            .unwrap();
        let left = graph.parse("bind(point(f(s),s,x),x)").unwrap();
        let right = graph.parse("bind(f(y),y)").unwrap();
        let mut fuel = PROOF_FUEL;
        let certificate =
            find_proof(&mut graph, left, right, &Axes::new(), &mut fuel, MAX_DEPTH).unwrap();
        assert!(matches!(
            certificate,
            Proof::Congruence { fresh: Some(_), .. }
        ));
        let support = check_proof(&mut graph, left, right, &certificate, &mut fuel, MAX_DEPTH)
            .expect("replay of hygienic binder congruence");
        assert!(!scoped_support(&support));
        let different = graph.parse("bind(f(x),y)").unwrap();
        assert!(
            check_proof(
                &mut graph,
                left,
                different,
                &certificate,
                &mut fuel,
                MAX_DEPTH
            )
            .is_none()
        );
    }

    #[test]
    fn varying_congruence_replays_the_external_projection_and_refuses_a_moved_axis() {
        let mut graph = Graph::new();
        let varied = graph
            .ops_mut()
            .register(OpDescriptor::new("varied", Arity::Fixed(2)))
            .unwrap();
        graph.ops_mut().set_attr(varied, VaryingArguments(&[1]));
        let comparison = |name, relation| {
            Comparison::new(RealForm::symbol(name), relation, &RealForm::default())
        };
        let external: Predicate = comparison("b", Relation::Eq).into();
        let coordinate: Predicate = comparison("x", Relation::Gt).into();
        let premise = external.clone().and(coordinate);
        let source = PremiseOrigin::Lexical(8);
        let context = Context::default()
            .with_real("a")
            .assuming_predicate_from(premise.clone(), source);
        graph.set_deduction_context(Arc::new(context));
        let left = graph.parse("varied(opaque(x,a+b),list(x,y))").unwrap();
        let right = graph.parse("varied(opaque(x,a),list(x,y))").unwrap();
        let certificate = find_proof(
            &mut graph,
            left,
            right,
            &Axes::new(),
            &mut { PROOF_FUEL },
            MAX_DEPTH,
        )
        .unwrap();
        let support = check_proof(
            &mut graph,
            left,
            right,
            &certificate,
            &mut { PROOF_FUEL },
            MAX_DEPTH,
        )
        .unwrap();
        let [used] = support.premises.uses() else {
            panic!("expected one checked source")
        };
        assert_eq!(used.origin(), source);
        assert_eq!(used.premise(), &premise);
        assert_eq!(used.requirement(), &external);
        assert_eq!(
            support.real_inputs,
            Axes::from([Arc::from("a"), Arc::from("b")])
        );

        for invalid in [
            "varied(opaque(x,a),list(y,x))",
            "varied(opaque(x,a),list(x,x))",
            "varied(opaque(x,a),list(x,z))",
        ] {
            let target = graph.parse(invalid).unwrap();
            assert!(
                check_proof(
                    &mut graph,
                    left,
                    target,
                    &certificate,
                    &mut { PROOF_FUEL },
                    MAX_DEPTH
                )
                .is_none()
            );
        }
        let point = Context::default()
            .with_real("a")
            .assuming_from(comparison("x", Relation::Eq), source);
        graph.set_deduction_context(Arc::new(point));
        let from = graph.parse("opaque(x,a+x)").unwrap();
        let to = graph.parse("opaque(x,a)").unwrap();
        let point_proof = find_proof(
            &mut graph,
            from,
            to,
            &Axes::new(),
            &mut { PROOF_FUEL },
            MAX_DEPTH,
        )
        .unwrap();
        let invalid = Proof::Congruence {
            fresh: None,
            parts: vec![point_proof],
        };
        let from = graph.parse("varied(opaque(x,a+x),list(x,y))").unwrap();
        assert!(
            find_proof(
                &mut graph,
                from,
                right,
                &Axes::new(),
                &mut { PROOF_FUEL },
                MAX_DEPTH
            )
            .is_none()
        );
        assert!(
            check_proof(
                &mut graph,
                from,
                right,
                &invalid,
                &mut { PROOF_FUEL },
                MAX_DEPTH
            )
            .is_none()
        );
    }

    #[test]
    fn trace_paths_can_discharge_children_without_a_new_axiom() {
        let mut graph = Graph::new();
        let a = graph.parse("opaque_a(x)").unwrap();
        let b = graph.parse("opaque_b(x)").unwrap();
        let left = graph.parse("outer(opaque_a(x))").unwrap();
        let right = graph.parse("outer(opaque_b(x))").unwrap();
        let mut rejected_fuel = PROOF_FUEL;
        assert!(
            find_proof(
                &mut graph,
                left,
                right,
                &Axes::new(),
                &mut rejected_fuel,
                MAX_DEPTH
            )
            .is_none()
        );
        graph.begin_proof_trace();
        assert!(graph.union_proven(a, b, EqualitySupport::default()));
        assert!(graph.proof_support(a, b).is_some());
        assert!(graph.certified_proof_support(a, b).is_none());
        let mut rejected_fuel = PROOF_FUEL;
        assert!(
            find_proof(
                &mut graph,
                left,
                right,
                &Axes::new(),
                &mut rejected_fuel,
                MAX_DEPTH
            )
            .is_none()
        );
        assert!(!graph.union_certified(a, b, EqualitySupport::default()));
        let mut fuel = PROOF_FUEL;
        let certificate =
            find_proof(&mut graph, left, right, &Axes::new(), &mut fuel, MAX_DEPTH).unwrap();
        assert!(matches!(
            &certificate,
            Proof::Congruence { parts, .. } if matches!(parts.last(), Some(Proof::Trace))
        ));
        assert!(check_proof(&mut graph, left, right, &certificate, &mut fuel, MAX_DEPTH).is_some());
    }

    #[test]
    fn certified_representative_can_change_the_head_before_binder_replay() {
        let mut graph = Graph::new();
        let point = graph
            .ops_mut()
            .register(OpDescriptor::new("point", Arity::Fixed(3)).binder(1, 0b1))
            .unwrap();
        graph.mark_point_substitution(point);
        graph
            .ops_mut()
            .register(OpDescriptor::new("bind", Arity::Fixed(2)).binder(1, 0b1))
            .unwrap();
        let source = graph.parse("opaque()").unwrap();
        let intermediate = graph.parse("bind(point(f(s),s,x),x)").unwrap();
        let target = graph.parse("bind(f(y),y)").unwrap();
        graph.begin_proof_trace();
        graph.union_proven(source, intermediate, EqualitySupport::default());
        let mut fuel = PROOF_FUEL;
        assert!(
            find_proof(
                &mut graph,
                source,
                target,
                &Axes::new(),
                &mut fuel,
                MAX_DEPTH
            )
            .is_none()
        );
        graph.union_certified(source, intermediate, EqualitySupport::default());
        let mut fuel = PROOF_FUEL;
        let proof = find_proof(
            &mut graph,
            source,
            target,
            &Axes::new(),
            &mut fuel,
            MAX_DEPTH,
        )
        .unwrap();
        assert!(matches!(&proof, Proof::ViaLeft(node, _) if *node == intermediate));
        assert!(check_proof(&mut graph, source, target, &proof, &mut fuel, MAX_DEPTH).is_some());
        let wrong_target = graph.parse("bind(f(y)+1,y)").unwrap();
        assert!(
            check_proof(
                &mut graph,
                source,
                wrong_target,
                &proof,
                &mut fuel,
                MAX_DEPTH
            )
            .is_none()
        );
    }

    #[test]
    fn replay_finds_an_independent_path_beneath_a_varying_operator() {
        let mut graph = Graph::new();
        let varied = graph
            .ops_mut()
            .register(OpDescriptor::new("varied", Arity::Fixed(2)))
            .unwrap();
        graph.ops_mut().set_attr(varied, VaryingArguments(&[1]));
        graph.set_deduction_context(Arc::new(
            Context::default()
                .with_real("x")
                .with_real("u")
                .with_real("v"),
        ));
        let a = graph.parse("opaque_a(x)").unwrap();
        let b = graph.parse("opaque_b(x)").unwrap();
        let left = graph.parse("varied(opaque_a(x),x)").unwrap();
        let right = graph.parse("varied(opaque_b(x),x)").unwrap();
        graph.begin_proof_trace();
        graph.union_certified(
            a,
            b,
            EqualitySupport {
                real_inputs: Axes::from([Arc::from("x")]),
                ..EqualitySupport::default()
            },
        );
        let mut fuel = PROOF_FUEL;
        assert!(find_proof(&mut graph, left, right, &Axes::new(), &mut fuel, MAX_DEPTH).is_none());
        let safe = EqualitySupport {
            real_inputs: Axes::from([Arc::from("u"), Arc::from("v")]),
            ..EqualitySupport::default()
        };
        graph.union_certified(a, b, safe.clone());
        let proof =
            find_proof(&mut graph, left, right, &Axes::new(), &mut fuel, MAX_DEPTH).unwrap();
        assert_eq!(
            check_proof(&mut graph, left, right, &proof, &mut fuel, MAX_DEPTH),
            Some(safe)
        );
    }
}
