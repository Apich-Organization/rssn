//! Substitution on concrete terms.

use super::id::FastMap;
use super::id::FastSet;
use super::id::NodeId;
use super::id::SymbolId;
use super::store::Graph;

enum Visit {
    Descend(NodeId),
    Build {
        node: NodeId,
        children: Vec<NodeId>,
        protected: Vec<bool>,
    },
}

pub(super) fn in_scope(
    index: usize,
    mask: u32,
) -> bool {
    index < u32::BITS as usize && mask & (1 << index) != 0
}

impl Graph {
    /// Substitute a point only when every unresolved operator can keep its
    /// original varied coordinate, or when the substitution is a fresh rename.
    pub(crate) fn substitute_at(
        &mut self,
        body: NodeId,
        parameter: NodeId,
        point: NodeId,
    ) -> Option<NodeId> {
        use super::deduction::VaryingArguments;

        let variable = self.as_symbol(parameter)?;
        if self
            .as_symbol(point)
            .is_some_and(|target| target == variable || !self.contains_free(body, target))
        {
            return Some(self.substitute(body, parameter, point));
        }
        let mut pending = vec![body];
        let mut seen = FastSet::default();
        while let Some(node) = pending.pop() {
            if !seen.insert(node) {
                continue;
            }
            let children = self.children(node);
            let op = self.op(node);
            if let Some(VaryingArguments(slots)) = self.ops().attr(op)
                && slots
                    .iter()
                    .filter_map(|&slot| children.get(slot).copied())
                    .any(|coordinate| {
                        self.as_symbol(coordinate) == Some(variable)
                            || self.op(coordinate) == super::op::core::LIST
                                && self
                                    .children(coordinate)
                                    .iter()
                                    .any(|&axis| self.as_symbol(axis) == Some(variable))
                    })
            {
                return None;
            }
            let binder = self.ops().get(op).binder.filter(|binder| {
                children
                    .get(usize::from(binder.var))
                    .and_then(|&declaration| self.as_symbol(declaration))
                    == Some(variable)
            });
            pending.extend(children.iter().enumerate().filter_map(|(slot, &child)| {
                binder
                    .is_none_or(|binder| {
                        slot != usize::from(binder.var) && !in_scope(slot, binder.scope)
                    })
                    .then_some(child)
            }));
        }
        Some(self.substitute(body, parameter, point))
    }

    /// Replace free occurrences of multiple symbols simultaneously in one
    /// DAG-memoized pass (`O(V + E)`).
    pub fn substitute_many(
        &mut self,
        term: NodeId,
        pairs: &[(NodeId, NodeId)],
    ) -> NodeId {
        if pairs.is_empty() {
            return term;
        }
        if pairs.len() == 1 {
            return self.substitute(term, pairs[0].0, pairs[0].1);
        }
        let mut sym_map: FastMap<SymbolId, NodeId> = FastMap::default();
        let mut node_map: FastMap<NodeId, NodeId> = FastMap::default();
        for &(from, to) in pairs {
            if from == to || to.is_none() {
                continue;
            }
            if let Some(sym) = self.as_symbol(from) {
                sym_map.insert(sym, to);
            } else {
                node_map.insert(from, to);
            }
        }
        if sym_map.is_empty() && node_map.is_empty() {
            return term;
        }
        let mut done: FastMap<NodeId, NodeId> = FastMap::default();
        let mut stack = vec![Visit::Descend(term)];
        while let Some(visit) = stack.pop() {
            match visit {
                | Visit::Build {
                    node,
                    children,
                    protected,
                } => {
                    let rewritten = children
                        .iter()
                        .zip(protected)
                        .map(|(&child, prot)| {
                            if prot {
                                child
                            } else {
                                done.get(&child).copied().unwrap_or(child)
                            }
                        })
                        .collect::<Vec<_>>();
                    let next = if rewritten == self.children(node) {
                        node
                    } else {
                        self.try_node(self.op(node), &rewritten).unwrap_or(node)
                    };
                    done.insert(node, next);
                },
                | Visit::Descend(node) => {
                    if done.contains_key(&node) {
                        continue;
                    }
                    if let Some(&to) = node_map.get(&node) {
                        done.insert(node, to);
                        continue;
                    }
                    if let Some(sym) = self.as_symbol(node)
                        && let Some(&to) = sym_map.get(&sym)
                    {
                        done.insert(node, to);
                        continue;
                    }
                    let children = self.children(node).to_vec();
                    if children.is_empty() {
                        done.insert(node, node);
                        continue;
                    }
                    let mut protected = vec![false; children.len()];
                    if let Some(binder) = self.ops().get(self.op(node)).binder
                        && let Some(&declaration) = children.get(usize::from(binder.var))
                        && let Some(bound) = self.as_symbol(declaration)
                        && sym_map.contains_key(&bound)
                    {
                        let slot = usize::from(binder.var);
                        for (index, protect) in protected.iter_mut().enumerate() {
                            *protect = index == slot || in_scope(index, binder.scope);
                        }
                    }
                    stack.push(Visit::Build {
                        node,
                        children: children.clone(),
                        protected: protected.clone(),
                    });
                    for (child, prot) in children.into_iter().zip(protected) {
                        if !prot && !done.contains_key(&child) {
                            stack.push(Visit::Descend(child));
                        }
                    }
                },
            }
        }
        done.get(&term).copied().unwrap_or(term)
    }

    /// Replace free occurrences of a symbol, renaming binders that would
    /// capture a free variable of the replacement.
    pub fn substitute(
        &mut self,
        term: NodeId,
        from: NodeId,
        to: NodeId,
    ) -> NodeId {
        let Some(symbol) = self.as_symbol(from) else {
            return term;
        };
        if from == to || to.is_none() {
            return term;
        }
        let mut done = FastMap::default();
        let mut capture = FastMap::default();
        let mut stack = vec![Visit::Descend(term)];
        while let Some(visit) = stack.pop() {
            match visit {
                | Visit::Build {
                    node,
                    children,
                    protected,
                } => {
                    let rewritten = children
                        .iter()
                        .zip(protected)
                        .map(|(&child, protected)| {
                            if protected {
                                child
                            } else {
                                done.get(&child).copied().unwrap_or(child)
                            }
                        })
                        .collect::<Vec<_>>();
                    let next = if rewritten == self.children(node) {
                        node
                    } else {
                        self.try_node(self.op(node), &rewritten).unwrap_or(node)
                    };
                    done.insert(node, next);
                },
                | Visit::Descend(node) => {
                    if done.contains_key(&node) {
                        continue;
                    }
                    if self.as_symbol(node) == Some(symbol) {
                        done.insert(node, to);
                        continue;
                    }
                    let mut children = self.children(node).to_vec();
                    if children.is_empty() {
                        done.insert(node, node);
                        continue;
                    }
                    let mut protected = vec![false; children.len()];
                    if let Some(binder) = self.ops().get(self.op(node)).binder
                        && let Some(&declaration) = children.get(usize::from(binder.var))
                        && let Some(bound) = self.as_symbol(declaration)
                    {
                        let slot = usize::from(binder.var);
                        if bound == symbol {
                            for (index, protect) in protected.iter_mut().enumerate() {
                                *protect = index == slot || in_scope(index, binder.scope);
                            }
                        } else {
                            let replacement_mentions_bound = *capture
                                .entry(bound)
                                .or_insert_with(|| self.contains_free(to, bound));
                            if replacement_mentions_bound
                                && children.iter().enumerate().any(|(index, &child)| {
                                    index != slot
                                        && in_scope(index, binder.scope)
                                        && self.contains_free(child, symbol)
                                })
                            {
                                let stem = self.interner().symbol_name(bound).to_owned();
                                let fresh = self.interner_mut().fresh_symbol(&stem);
                                let name = self.interner().symbol_name(fresh).to_owned();
                                let fresh = self.sym(&name);
                                for (index, child) in children.iter_mut().enumerate() {
                                    if index == slot {
                                        *child = fresh;
                                    } else if in_scope(index, binder.scope) {
                                        *child = self.substitute(*child, declaration, fresh);
                                    }
                                }
                            }
                        }
                    }
                    let pending = children
                        .iter()
                        .zip(&protected)
                        .filter(|&(&child, &protected)| !protected && !done.contains_key(&child))
                        .map(|(&child, _)| Visit::Descend(child))
                        .collect::<Vec<_>>();
                    stack.push(Visit::Build {
                        node,
                        children,
                        protected,
                    });
                    stack.extend(pending);
                },
            }
        }
        done.get(&term).copied().unwrap_or(term)
    }

    /// Check free occurrence in concrete syntax. E-class analyses can leave
    /// out a symbol that is absent from an equivalent representative.
    pub(crate) fn contains_free(
        &self,
        term: NodeId,
        symbol: SymbolId,
    ) -> bool {
        let mut seen = FastSet::default();
        let mut stack = vec![term];
        while let Some(node) = stack.pop() {
            if !seen.insert(node) {
                continue;
            }
            if self.as_symbol(node) == Some(symbol) {
                return true;
            }
            let children = self.children(node);
            let stop = self.ops().get(self.op(node)).binder.filter(|binder| {
                children
                    .get(usize::from(binder.var))
                    .and_then(|&node| self.as_symbol(node))
                    == Some(symbol)
            });
            for (index, &child) in children.iter().enumerate() {
                if stop.is_none_or(|binder| {
                    index != usize::from(binder.var) && !in_scope(index, binder.scope)
                }) {
                    stack.push(child);
                }
            }
        }
        false
    }
}

impl Graph {
    /// Replaces every occurrence of the concrete subterm `from` in `term`
    /// by `to`, purely structurally (no regard for binders). Used to turn a
    /// compound subterm into a fresh symbol and back.
    pub fn replace_subterm(
        &mut self,
        term: NodeId,
        from: NodeId,
        to: NodeId,
    ) -> NodeId {
        let mut done: crate::graph::id::FastMap<NodeId, NodeId> =
            crate::graph::id::FastMap::default();
        done.insert(from, to);
        let mut stack = vec![(term, false)];
        while let Some((node, expanded)) = stack.pop() {
            if done.contains_key(&node) {
                continue;
            }
            let children = self.children(node).to_vec();
            if children.is_empty() {
                done.insert(node, node);
                continue;
            }
            if !expanded {
                stack.push((node, true));
                stack.extend(
                    children
                        .iter()
                        .filter(|c| !done.contains_key(c))
                        .map(|&c| (c, false)),
                );
                continue;
            }
            let rebuilt: Vec<NodeId> = children
                .iter()
                .map(|c| done.get(c).copied().unwrap_or(*c))
                .collect();
            let new = if rebuilt == children {
                node
            } else {
                self.try_node(self.op(node), &rebuilt).unwrap_or(node)
            };
            done.insert(node, new);
        }
        done.get(&term).copied().unwrap_or(term)
    }
}

#[cfg(test)]
mod tests {
    use crate::graph::Arity;
    use crate::graph::Graph;
    use crate::graph::NodeId;
    use crate::graph::OpDescriptor;

    fn subst(
        g: &mut Graph,
        term: &str,
        from: &str,
        to: &str,
    ) -> String {
        let term = g.parse(term).unwrap_or(NodeId::NONE);
        let from = g.sym(from);
        let to = g.parse(to).unwrap_or(NodeId::NONE);
        let out = g.substitute(term, from, to);
        g.display(out)
    }

    #[test]
    fn replaces_free_occurrences() {
        let mut g = Graph::new();
        assert_eq!(
            subst(&mut g, "x^2 + f(x, y)", "x", "a + 1"),
            "(a + 1)^2 + f(a + 1, y)"
        );
        assert_eq!(subst(&mut g, "x + y", "z", "1"), "x + y");
        // Building a product merges its literal operands; nothing else is
        // simplified.
        assert_eq!(subst(&mut g, "x * x", "x", "3"), "9");
        assert_eq!(
            subst(&mut g, "x^2 * x", "x", "3"),
            "3*3^2",
            "substitution does not simplify"
        );
    }

    #[test]
    fn respects_binders() {
        let mut g = Graph::new();
        // integral(body, var, lo, hi) binds var inside body only.
        assert!(
            g.ops_mut()
                .register(OpDescriptor::new("integral", Arity::Fixed(4)).binder(1, 0b1))
                .is_ok()
        );
        assert_eq!(
            subst(&mut g, "integral(x*t, x, 0, x) + x", "x", "5"),
            "integral(t*x, x, 0, 5) + 5",
            "the bound x and the binder stay; the upper limit and the outer x change"
        );
        let integral = g.parse("integral(x*t, x, 0, 1)").expect("valid binder");
        let (t, x) = (g.sym("t"), g.sym("x"));
        let substituted = g.substitute(integral, t, x);
        let &[body, declaration, _, _] = g.children(substituted) else {
            panic!("expected an integral");
        };
        assert_ne!(declaration, x);
        assert!(
            g.children(body).contains(&x),
            "replacement x must stay free"
        );
        assert!(
            g.children(body).contains(&declaration),
            "old bound x follows its binder"
        );
    }

    #[test]
    fn subterm_replacement() {
        let mut g = Graph::new();
        let term = g
            .parse("f(x^2 + 1) * (x^2 + 1)^3 + x")
            .unwrap_or(NodeId::NONE);
        let inner = g.parse("x^2 + 1").unwrap_or(NodeId::NONE);
        let t = g.sym("t");
        let out = g.replace_subterm(term, inner, t);
        assert_eq!(g.display(out), "t^3*f(t) + x");
        assert_eq!(g.replace_subterm(out, t, inner), term);
    }

    #[test]
    fn non_symbol_targets_are_ignored() {
        let mut g = Graph::new();
        let term = g.parse("x + 1").unwrap_or(NodeId::NONE);
        let not_a_symbol = g.int(1);
        let y = g.sym("y");
        assert_eq!(g.substitute(term, not_a_symbol, y), term);
    }

    #[test]
    fn deep_shared_terms() {
        let mut g = Graph::new();
        let mut node = g.sym("x");
        for _ in 0..40 {
            node = g.node(crate::graph::op::core::POW, &[node, node]);
        }
        let (x, y) = (g.sym("x"), g.sym("y"));
        let out = g.substitute(node, x, y);
        assert_ne!(out, node);
        assert_eq!(g.substitute(out, y, x), node);
    }
}
