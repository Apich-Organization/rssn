//! Concrete alpha equivalence for operators with declared scopes.

use std::hash::Hash;
use std::hash::Hasher;

use super::Facts;
use super::Graph;
use super::NodeId;
use super::OpId;
use super::Payload;
use super::SymbolId;
use super::id::FastMap;
use super::op::Binder;
use super::op::OpFlags;
use super::subst::in_scope;

/// Exact structural keys after resolving bound variables. IDs are local to
/// one table and are assigned only after comparing the full key.
#[derive(Eq, Hash, PartialEq)]
pub(super) enum AlphaShape<'g> {
    Leaf(NodeId),
    Local(usize),
    Parameter(usize),
    Declaration,
    Node(OpId, Option<&'g Payload>, Vec<usize>),
}

#[derive(Default)]
pub(super) struct AlphaTerms<'g> {
    table: FastMap<AlphaShape<'g>, usize>,
    hashes: Vec<u64>,
}

const fn mix_u64(
    h: u64,
    x: u64,
) -> u64 {
    (h.rotate_left(5) ^ x).wrapping_mul(0x517c_c1b7_2722_0a95)
}

impl<'g> AlphaTerms<'g> {
    pub(super) fn intern(
        &mut self,
        shape: AlphaShape<'g>,
    ) -> usize {
        if let Some(&id) = self.table.get(&shape) {
            return id;
        }
        let h = match &shape {
            | AlphaShape::Leaf(n) => mix_u64(0x1111_2222_3333_4444, u64::from(n.0)),
            | AlphaShape::Local(d) => mix_u64(0x5555_6666_7777_8888, *d as u64),
            | AlphaShape::Parameter(p) => mix_u64(0x9999_aaaa_bbbb_cccc, *p as u64),
            | AlphaShape::Declaration => 0xdddd_eeee_ffff_0000,
            | AlphaShape::Node(op, payload, children) => {
                let mut acc = mix_u64(0x9e37_79b9_7f4a_7c15, u64::from(op.0));
                if let Some(p) = payload {
                    let mut hasher = std::collections::hash_map::DefaultHasher::new();
                    p.hash(&mut hasher);
                    acc = mix_u64(acc, hasher.finish());
                }
                for &c in children {
                    acc = mix_u64(acc, self.hashes.get(c).copied().unwrap_or(0));
                }
                acc ^ (acc >> 32)
            },
        };
        let next = self.hashes.len();
        self.hashes.push(h);
        self.table.insert(shape, next);
        next
    }

    pub(super) fn hash_of(
        &self,
        id: usize,
    ) -> u64 {
        self.hashes.get(id).copied().unwrap_or(0)
    }

    pub(super) fn node(
        &mut self,
        graph: &'g Graph,
        node: NodeId,
        mut children: Vec<usize>,
    ) -> usize {
        let op = graph.op(node);
        let desc = graph.ops().get(op);
        if desc.binder.is_none() && desc.flags.has(OpFlags::COMMUTATIVE) {
            // Concrete children were sorted by NodeId, which can change its
            // ordering relative to a free symbol when a binder is renamed.
            children.sort_unstable_by_key(|&c| (self.hash_of(c), c));
        }
        self.intern(AlphaShape::Node(op, graph.payload(node), children))
    }
}

#[derive(Default)]
pub struct BinderRenames(FastMap<SymbolId, SymbolId>);

impl BinderRenames {
    pub(crate) fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    pub(super) fn insert(
        &mut self,
        fresh: SymbolId,
        original: SymbolId,
    ) {
        self.0.insert(fresh, original);
    }
}

impl Graph {
    /// A shared e-class cannot distinguish free occurrences of a symbol from
    /// occurrences referring to a same-named local binder. Rename the latter
    /// before running the engine in a request with scoped assumptions.
    pub(crate) fn isolate_scoped_binders(
        &mut self,
        root: NodeId,
    ) -> (NodeId, BinderRenames) {
        let mut names = BinderRenames::default();
        let Some(expanded) = self.expand_scoped_definitions(root, &mut names) else {
            if self.deduction_context().is_some() {
                self.clear_deduction_scope();
            }
            return (root, names);
        };
        if self.deduction_context().is_none() {
            return (expanded, names);
        }
        let scoped = self.rename_binders(expanded, |graph, symbol, _, _| {
            if !graph.is_assumed_symbol(symbol) {
                return None;
            }
            let stem = graph.interner().symbol_name(symbol).to_owned();
            loop {
                let fresh = graph.interner_mut().fresh_symbol(&stem);
                if !graph.is_assumed_symbol(fresh) {
                    names.insert(fresh, symbol);
                    return Some(fresh);
                }
            }
        });
        (scoped, names)
    }

    /// Restore source names for binders that survived extraction, when the
    /// original spelling would not capture a free symbol in the result.
    pub(crate) fn restore_scoped_binders(
        &mut self,
        root: NodeId,
        names: &BinderRenames,
    ) -> NodeId {
        if names.is_empty() {
            return root;
        }
        self.rename_binders(root, |graph, symbol, binder, children| {
            let original = *names.0.get(&symbol)?;
            let captures = children.iter().enumerate().any(|(index, &child)| {
                index != usize::from(binder.var)
                    && in_scope(index, binder.scope)
                    && graph.contains_free(child, original)
            });
            (!captures).then_some(original)
        })
    }

    fn is_assumed_symbol(
        &self,
        symbol: SymbolId,
    ) -> bool {
        self.local_assumption(symbol) != Facts::NONE
            || self
                .deduction_context()
                .is_some_and(|context| context.mentions_symbol(self.interner().symbol_name(symbol)))
    }

    fn rename_binders(
        &mut self,
        root: NodeId,
        mut replace: impl FnMut(&mut Self, SymbolId, Binder, &[NodeId]) -> Option<SymbolId>,
    ) -> NodeId {
        let mut done = FastMap::default();
        let mut pending = vec![(root, false)];
        while let Some((node, children_ready)) = pending.pop() {
            if done.contains_key(&node) {
                continue;
            }
            let source = self.children(node);
            if source.is_empty() {
                done.insert(node, node);
                continue;
            }
            if !children_ready {
                pending.push((node, true));
                pending.extend(source.iter().map(|&child| (child, false)));
                continue;
            }
            let mut children = source
                .iter()
                .map(|child| done.get(child).copied().unwrap_or(*child))
                .collect::<Vec<_>>();
            let op = self.op(node);
            if let Some(binder) = self.ops().get(op).binder
                && let Some(&declaration) = children.get(usize::from(binder.var))
                && let Some(bound) = self.as_symbol(declaration)
                && let Some(target) = replace(self, bound, binder, &children)
            {
                let target = self.symbol_node(target);
                for (index, child) in children.iter_mut().enumerate() {
                    if index == usize::from(binder.var) {
                        *child = target;
                    } else if in_scope(index, binder.scope) {
                        *child = self.substitute(*child, declaration, target);
                    }
                }
            }
            let rewritten = if children == self.children(node) {
                node
            } else {
                self.try_node(op, &children).unwrap_or(node)
            };
            if self.is_ascending(node) {
                self.mark_ascending(rewritten);
            }
            done.insert(node, rewritten);
        }
        done.get(&root).copied().unwrap_or(root)
    }

    /// Compare terms up to renaming of bound variables and declared
    /// commutativity. Free symbols are compared by identity, including
    /// those in children outside an operator's scope.
    #[must_use]
    pub fn alpha_equivalent(
        &self,
        left: NodeId,
        right: NodeId,
    ) -> bool {
        if left.is_none() || right.is_none() {
            return false;
        }
        if left == right {
            return true;
        }
        if self.op(left) != self.op(right) {
            return false;
        }
        let mut terms = AlphaTerms::default();
        let mut fuel = 8192;
        let Some(left) = alpha_key(self, left, &mut terms, &mut fuel) else {
            return false;
        };
        alpha_key(self, right, &mut terms, &mut fuel) == Some(left)
    }

    /// Structural 64-bit alpha-equivalence fingerprint of `root`.
    /// Alpha-equivalent terms share the exact same fingerprint.
    #[must_use]
    pub(super) fn alpha_fingerprint(
        &self,
        root: NodeId,
    ) -> Option<u64> {
        if root.is_none() {
            return None;
        }
        let mut terms = AlphaTerms::default();
        let mut fuel = 8192;
        let id = alpha_key(self, root, &mut terms, &mut fuel)?;
        Some(terms.hash_of(id))
    }
}

type ScopedNode = (NodeId, Option<usize>);

#[derive(Clone, Copy, Eq, Hash, PartialEq)]
struct Frame {
    parent: Option<usize>,
    symbol: SymbolId,
}

#[derive(Clone, Copy)]
struct Declaration {
    slot: usize,
    scope: usize,
    mask: u32,
}

impl Declaration {
    fn children(
        declaration: Option<Self>,
        children: &[NodeId],
        parent: Option<usize>,
    ) -> impl Iterator<Item = Option<ScopedNode>> + '_ {
        children.iter().enumerate().map(move |(index, &child)| {
            match declaration {
                | Some(declaration) if index == declaration.slot => None,
                | Some(declaration) if in_scope(index, declaration.mask) => {
                    Some((child, Some(declaration.scope)))
                },
                | _ => Some((child, parent)),
            }
        })
    }
}

#[derive(Clone, Copy)]
pub(super) struct Abstraction<'a> {
    pub(super) ambient: &'a [(SymbolId, NodeId)],
    pub(super) parameters: &'a [SymbolId],
}

enum AlphaVisit {
    Descend(ScopedNode),
    Build(ScopedNode, Option<Declaration>),
}

fn alpha_key<'g>(
    graph: &'g Graph,
    root: NodeId,
    terms: &mut AlphaTerms<'g>,
    fuel: &mut usize,
) -> Option<usize> {
    scoped_key(graph, root, terms, fuel, None)
}

/// Use the same hash-consed stack for standalone alpha equivalence and
/// abstractions. A local declaration always takes precedence over an
/// enclosing parameter, including a shadow with the same symbol ID.
pub(super) fn scoped_key<'g>(
    graph: &'g Graph,
    root: NodeId,
    terms: &mut AlphaTerms<'g>,
    fuel: &mut usize,
    abstraction: Option<Abstraction<'_>>,
) -> Option<usize> {
    let mut frames = Vec::<Frame>::new();
    let mut frame_ids = FastMap::default();
    let mut quoted = FastMap::default();
    let mut pending = vec![AlphaVisit::Descend((root, None))];
    while let Some(visit) = pending.pop() {
        let scoped @ (node, parent) = match visit {
            | AlphaVisit::Descend(scoped) => scoped,
            | AlphaVisit::Build(scoped @ (node, parent), declaration) => {
                let mut keys = Vec::with_capacity(graph.children(node).len());
                for child in Declaration::children(declaration, graph.children(node), parent) {
                    let key = match child {
                        | Some(child) => *quoted.get(&child)?,
                        | None => terms.intern(AlphaShape::Declaration),
                    };
                    keys.push(key);
                }
                quoted.insert(scoped, terms.node(graph, node, keys));
                continue;
            },
        };
        *fuel = fuel.checked_sub(1)?;
        if quoted.contains_key(&scoped) {
            continue;
        }
        let children = graph.children(node);
        if children.is_empty() {
            let mut shape = AlphaShape::Leaf(node);
            if let Some(symbol) = graph.as_symbol(node) {
                let mut scope = parent;
                let mut depth = 0;
                while let Some(index) = scope {
                    *fuel = fuel.checked_sub(1)?;
                    let frame = frames.get(index)?;
                    if frame.symbol == symbol {
                        shape = AlphaShape::Local(depth);
                        break;
                    }
                    depth += 1;
                    scope = frame.parent;
                }
            }
            if let Some(outer) = abstraction
                && matches!(shape, AlphaShape::Leaf(_))
                && let Some(symbol) = graph.as_symbol(node)
                && outer.ambient.iter().any(|&(name, _)| name == symbol)
            {
                let position = outer.parameters.iter().position(|&name| name == symbol)?;
                shape = AlphaShape::Parameter(position);
            }
            quoted.insert(scoped, terms.intern(shape));
            continue;
        }
        let op = graph.ops().get(graph.op(node));
        let declaration = op.binder.and_then(|binder| {
            let slot = usize::from(binder.var);
            let symbol = graph.as_symbol(*children.get(slot)?)?;
            let frame = Frame { parent, symbol };
            let scope = *frame_ids.entry(frame).or_insert_with(|| {
                let scope = frames.len();
                frames.push(frame);
                scope
            });
            Some(Declaration {
                slot,
                scope,
                mask: binder.scope,
            })
        });
        if abstraction.is_some() && op.binder.is_some() && declaration.is_none() {
            return None;
        }
        // Bound memory even when a variadic node has many repeated children.
        if pending.len().saturating_add(children.len()) > *fuel {
            return None;
        }
        pending.push(AlphaVisit::Build(scoped, declaration));
        pending.extend(
            Declaration::children(declaration, children, parent)
                .flatten()
                .map(AlphaVisit::Descend),
        );
    }
    quoted.get(&(root, None)).copied()
}

#[cfg(test)]
mod tests {
    use crate::graph::Arity;
    use crate::graph::Graph;
    use crate::graph::OpDescriptor;

    #[test]
    fn checks_shadowing_and_free_symbols_outside_the_binder() {
        let mut graph = Graph::new();
        graph
            .ops_mut()
            .register(OpDescriptor::new("defint", Arity::Fixed(4)).binder(1, 0b1))
            .expect("register integral");
        let a = graph
            .parse("defint(defint(f(y, x), y, x, 1), x, a, 1)")
            .expect("valid term");
        let b = graph
            .parse("defint(defint(f(z, w), z, w, 1), w, a, 1)")
            .expect("valid term");
        let c = graph
            .parse("defint(defint(f(z, w), z, w, 1), w, w, 1)")
            .expect("valid term");
        let d = graph
            .parse("defint(defint(f(w, w), z, w, 1), w, a, 1)")
            .expect("valid term");
        assert!(graph.alpha_equivalent(a, b));
        assert!(!graph.alpha_equivalent(a, c));
        assert!(!graph.alpha_equivalent(a, d));
    }

    #[test]
    fn compares_commutative_children_after_resolving_bound_names() {
        let mut graph = Graph::new();
        graph
            .ops_mut()
            .register(OpDescriptor::new("defint", Arity::Fixed(4)).binder(1, 0b1))
            .expect("register integral");
        for name in ["x", "b", "y"] {
            let _ = graph.sym(name);
        }
        let x = graph.parse("defint(x + b, x, 0, 1)").expect("valid term");
        let y = graph.parse("defint(y + b, y, 0, 1)").expect("valid term");
        assert!(graph.alpha_equivalent(x, y));

        let repeated = graph
            .parse("defint(x + b + x, x, 0, 1)")
            .expect("valid term");
        let renamed = graph
            .parse("defint(y + b + y, y, 0, 1)")
            .expect("valid term");
        assert!(graph.alpha_equivalent(repeated, renamed));
        let different = graph
            .parse("defint(y + b + b, y, 0, 1)")
            .expect("valid term");
        let free = graph
            .parse("defint(y + b + x, y, 0, 1)")
            .expect("valid term");
        assert!(!graph.alpha_equivalent(repeated, different));
        assert!(!graph.alpha_equivalent(repeated, free));
    }
}
