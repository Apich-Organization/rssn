//! Lexical simultaneous substitution on a shared concrete DAG.
//!
//! A scope is the restriction of the original substitution to keys whose
//! free symbols do not intersect the binding stack. It is interned by that
//! restriction, not by the path from the root. For a binder of x we compute
//! the predicate H(t, scope, x) "some *selected* replacement in t contains
//! free x". At a matching key H tests the image and stops, otherwise H is
//! the disjunction over children in their respective scopes. In particular
//! H propagates through a second binder of x: BOTH binders must move.
//!
//! Emission has a separate environment for renaming original bound leaves.
//! Images never pass through it or through the substitution again. Both
//! folds are iterative. Work scales with distinct reachable (node, scope,
//! renaming) states and demanded hazard queries, not unfolded occurrences.

use super::FastMap;
use super::Graph;
use super::NodeId;
use super::SymbolId;
use super::in_scope;
use crate::graph::op::Binder;
use std::collections::BTreeMap;
use std::rc::Rc;

type Rules = BTreeMap<NodeId, NodeId>;
type Site = (NodeId, usize);
type State = (Site, usize);

#[derive(Clone, Copy)]
struct Binding {
    binder: Binder,
    symbol: SymbolId,
    inner: usize,
}

impl Binding {
    fn slot(self) -> usize {
        usize::from(self.binder.var)
    }

    fn covers(
        self,
        index: usize,
    ) -> bool {
        index != self.slot() && in_scope(index, self.binder.scope)
    }
}

#[derive(Default)]
struct Environments {
    ids: FastMap<Rc<Rules>, usize>,
    entries: Vec<Rc<Rules>>,
}

impl Environments {
    fn intern(
        &mut self,
        rules: Rules,
    ) -> usize {
        if let Some(&id) = self.ids.get(&rules) {
            return id;
        }
        let id = self.entries.len();
        let rules = Rc::new(rules);
        self.entries.push(Rc::clone(&rules));
        self.ids.insert(rules, id);
        id
    }

    #[allow(
        clippy::indexing_slicing,
        reason = "environment IDs come from this append-only arena"
    )]
    fn get(
        &self,
        id: usize,
    ) -> &Rules {
        &self.entries[id]
    }
}

#[derive(Default)]
struct Substitution {
    scopes: Environments,
    restricted: FastMap<(usize, SymbolId), usize>,
    possible: FastMap<(usize, SymbolId), bool>,
    free: FastMap<(NodeId, SymbolId), bool>,
    hazards: FastMap<(Site, SymbolId), bool>,
    renamings: Environments,
}

impl Substitution {
    fn binding(
        &mut self,
        graph: &Graph,
        (node, scope): Site,
    ) -> Option<Binding> {
        let binder = graph.ops().get(graph.op(node)).binder?;
        let declaration = *graph.children(node).get(usize::from(binder.var))?;
        let symbol = graph.as_symbol(declaration)?;
        let inner = *self.restricted.entry((scope, symbol)).or_insert_with(|| {
            let outer = self.scopes.get(scope);
            // Symbol-only maps, the common case, need no free-variable
            // traversal. A compound key is eligible only as a free subterm.
            let mut filtered = None;
            for &key in outer.keys() {
                let blocked = graph.as_symbol(key).map_or_else(
                    || {
                        *self
                            .free
                            .entry((key, symbol))
                            .or_insert_with(|| graph.contains_free(key, symbol))
                    },
                    |name| name == symbol,
                );
                if blocked {
                    filtered.get_or_insert_with(|| outer.clone()).remove(&key);
                }
            }
            filtered.map_or(scope, |rules| self.scopes.intern(rules))
        });
        Some(Binding {
            binder,
            symbol,
            inner,
        })
    }

    /// Demand-driven Boolean fold. A declaration is never a use, and
    /// the bounds of e.g. a definite integral remain in the outer scope.
    fn hazard(
        &mut self,
        graph: &Graph,
        root: Site,
        symbol: SymbolId,
    ) -> bool {
        let mut pending = vec![(root, false)];
        while let Some((site @ (node, scope), exit)) = pending.pop() {
            if self.hazards.contains_key(&(site, symbol)) {
                continue;
            }
            if let Some(&image) = self.scopes.get(scope).get(&node) {
                let hit = *self
                    .free
                    .entry((image, symbol))
                    .or_insert_with(|| graph.contains_free(image, symbol));
                self.hazards.insert((site, symbol), hit);
                continue;
            }
            let binding = self.binding(graph, site);
            let mut children = graph
                .children(node)
                .iter()
                .enumerate()
                .filter_map(|(i, &child)| {
                    match binding {
                        | Some(b) if i == b.slot() => None,
                        | Some(b) if b.covers(i) => Some((child, b.inner)),
                        | _ => Some((child, scope)),
                    }
                });
            if exit {
                let hit = children.any(|child| self.hazards.get(&(child, symbol)) == Some(&true));
                self.hazards.insert((site, symbol), hit);
            } else {
                pending.push((site, true));
                pending.extend(children.map(|child| (child, false)));
            }
        }
        self.hazards.get(&(root, symbol)) == Some(&true)
    }

    fn enter(
        &mut self,
        graph: &mut Graph,
        node: NodeId,
        b: Binding,
        outer: usize,
    ) -> (NodeId, usize) {
        let original = graph.symbol_node(b.symbol);
        // Avoid walking every remaining subtree once per enclosing
        // declaration when no eligible image can introduce this name.
        let risk = *self.possible.entry((b.inner, b.symbol)).or_insert_with(|| {
            self.scopes.get(b.inner).values().any(|&image| {
                *self
                    .free
                    .entry((image, b.symbol))
                    .or_insert_with(|| graph.contains_free(image, b.symbol))
            })
        });
        let fresh = risk
            && graph
                .children(node)
                .iter()
                .enumerate()
                .any(|(i, &child)| b.covers(i) && self.hazard(graph, (child, b.inner), b.symbol));
        let previous = self.renamings.get(outer);
        if !fresh && !previous.contains_key(&original) {
            return (original, outer);
        }
        let mut renaming = previous.clone();
        let declaration = if fresh {
            let stem = graph.interner().symbol_name(b.symbol).to_owned();
            let symbol = graph.interner_mut().fresh_symbol(&stem);
            let new = graph.symbol_node(symbol);
            renaming.insert(original, new);
            new
        } else {
            renaming.remove(&original);
            original
        };
        (declaration, self.renamings.intern(renaming))
    }

    #[allow(
        clippy::indexing_slicing,
        reason = "postorder Write visits follow every child Read, including cache hits"
    )]
    fn emit(
        &mut self,
        graph: &mut Graph,
        root: State,
    ) -> NodeId {
        enum Child {
            Term(State),
            Declaration(NodeId),
        }
        enum Visit {
            Read(State),
            Write(State, Vec<Child>),
        }
        let mut done = FastMap::default();
        let mut work = vec![Visit::Read(root)];
        while let Some(visit) = work.pop() {
            let state @ (site @ (node, scope), names) = match visit {
                | Visit::Read(state) => state,
                | Visit::Write(state @ ((node, _), _), children) => {
                    let rewritten: Vec<_> = children
                        .into_iter()
                        .map(|child| {
                            match child {
                                | Child::Term(key) => done[&key],
                                | Child::Declaration(declaration) => declaration,
                            }
                        })
                        .collect();
                    let output = if graph.children(node) == rewritten {
                        node
                    } else {
                        graph.node(graph.op(node), &rewritten)
                    };
                    done.insert(state, output);
                    continue;
                },
            };
            if done.contains_key(&state) {
                continue;
            }
            if let Some(&image) = self.scopes.get(scope).get(&node) {
                done.insert(state, image);
                continue;
            }
            if graph.children(node).is_empty() {
                let leaf = self
                    .renamings
                    .get(names)
                    .get(&node)
                    .copied()
                    .unwrap_or(node);
                done.insert(state, leaf);
                continue;
            }
            let binding = self
                .binding(graph, site)
                .map(|b| (b, self.enter(graph, node, b, names)));
            let children: Vec<_> = graph
                .children(node)
                .iter()
                .enumerate()
                .map(|(i, &child)| {
                    match binding {
                        | Some((b, (declaration, _))) if i == b.slot() => {
                            Child::Declaration(declaration)
                        },
                        | Some((b, (_, inner))) if b.covers(i) => {
                            Child::Term(((child, b.inner), inner))
                        },
                        | _ => Child::Term(((child, scope), names)),
                    }
                })
                .collect();
            let start = work.len();
            work.extend(children.iter().filter_map(|child| {
                match child {
                    | Child::Term(key) => Some(Visit::Read(*key)),
                    | Child::Declaration(_) => None,
                }
            }));
            work.insert(start, Visit::Write(state, children));
        }
        done[&root]
    }
}

impl Graph {
    /// Simultaneously replace free concrete keys, with capture avoidance.
    /// The outermost matching key wins. Its image is inserted verbatim.
    /// The last non-sentinel image of a repeated key wins. Binders shadow
    /// only keys mentioning their variable freely, in the declared slots.
    pub fn substitute_many(
        &mut self,
        term: NodeId,
        pairs: &[(NodeId, NodeId)],
    ) -> NodeId {
        if let &[(from, to)] = pairs
            && !from.is_none()
            && self.as_symbol(from).is_some()
        {
            return self.substitute(term, from, to);
        }
        let rules: Rules = pairs
            .iter()
            .copied()
            .filter(|(k, v)| !k.is_none() && !v.is_none())
            .collect();
        if rules.is_empty() {
            return term;
        }
        let mut plan = Substitution::default();
        let scope = plan.scopes.intern(rules);
        let names = plan.renamings.intern(Rules::new());
        plan.emit(self, ((term, scope), names))
    }
}
