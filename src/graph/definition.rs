//! Instantiate defined operators before premise-dependent search.

use std::sync::Arc;

use super::BinderRenames;
use super::Graph;
use super::NodeId;
use super::Number;
use super::OpId;
use super::Pat;
use super::SymbolId;
use super::VaryingArguments;
use super::id::FastMap;
use super::subst::in_scope;

const MAX_EXPANSIONS: usize = 1024;
const MAX_EXPANSION_DEPTH: usize = 64;

/// A definition body independent of the graph that parsed it. Operator IDs
/// belong to the shared operator table. Symbol leaves are interned again in
/// each request graph, including branch graphs with a different interner.
#[derive(Debug, Eq, PartialEq)]
enum Body {
    Argument(u32),
    Number(Number),
    Symbol(Arc<str>),
    Apply(OpId, Vec<Self>),
}

#[derive(Debug, Eq, PartialEq)]
pub(super) struct DefinitionBody {
    body: Body,
    pub(super) scope_sensitive: bool,
}

impl DefinitionBody {
    #[allow(
        clippy::single_call_fn,
        reason = "compiles installer syntax into a graph-independent body"
    )]
    pub(super) fn from_pattern(
        graph: &Graph,
        op: OpId,
        pattern: Pat,
    ) -> Option<Self> {
        fn lower(
            graph: &Graph,
            owner: OpId,
            pattern: Pat,
            sensitive: &mut bool,
        ) -> Option<Body> {
            Some(match pattern {
                | Pat::Var(slot) => Body::Argument(slot),
                | Pat::Num(value) => Body::Number(value),
                | Pat::Exact(node) => {
                    let symbol = graph.as_symbol(node)?;
                    Body::Symbol(Arc::from(graph.interner().symbol_name(symbol)))
                },
                | Pat::Node(op, children) => {
                    *sensitive |= op == owner
                        || graph.ops().get(op).binder.is_some()
                        || graph.ops().attr::<VaryingArguments>(op).is_some()
                        || graph
                            .ops()
                            .attr::<Arc<DefinitionBody>>(op)
                            .is_some_and(|definition| definition.scope_sensitive);
                    let children = children
                        .into_iter()
                        .map(|child| lower(graph, owner, child, sensitive))
                        .collect::<Option<Vec<_>>>()?;
                    Body::Apply(op, children)
                },
            })
        }

        let mut scope_sensitive = false;
        let body = lower(graph, op, pattern, &mut scope_sensitive)?;
        Some(Self {
            body,
            scope_sensitive,
        })
    }

    pub(super) fn instantiate(
        &self,
        graph: &mut Graph,
        args: &[NodeId],
    ) -> Option<NodeId> {
        self.body
            .instantiate(graph, args, &mut Vec::new(), &mut Graph::sym)
    }

    fn instantiate_lexically(
        &self,
        graph: &mut Graph,
        args: &[NodeId],
        introduced: &mut Vec<(SymbolId, SymbolId)>,
    ) -> Option<NodeId> {
        let mut local = FastMap::default();
        let mut free_symbol = |graph: &mut Graph, name: &str| {
            let original = graph.interner_mut().symbol(name);
            let fresh = *local.entry(original).or_insert_with(|| {
                let fresh = graph.interner_mut().fresh_symbol(name);
                introduced.push((fresh, original));
                fresh
            });
            graph.symbol_node(fresh)
        };
        self.body
            .instantiate(graph, args, &mut Vec::new(), &mut free_symbol)
    }
}

impl Body {
    fn instantiate<'a>(
        &'a self,
        graph: &mut Graph,
        args: &[NodeId],
        binders: &mut Vec<(&'a str, NodeId)>,
        free_symbol: &mut impl FnMut(&mut Graph, &str) -> NodeId,
    ) -> Option<NodeId> {
        match self {
            | Self::Argument(slot) => {
                args.get(*slot as usize)
                    .copied()
                    .filter(|node| !node.is_none())
            },
            | Self::Number(value) => Some(graph.num(value.clone())),
            | Self::Symbol(name) => {
                Some(
                    binders
                        .iter()
                        .rev()
                        .find_map(|&(bound, node)| (bound == &**name).then_some(node))
                        .unwrap_or_else(|| free_symbol(graph, name)),
                )
            },
            | Self::Apply(op, children) => {
                let literal_binder = graph.ops().get(*op).binder.and_then(|binder| {
                    let Some(Self::Symbol(name)) = children.get(usize::from(binder.var)) else {
                        return None;
                    };
                    let symbol = graph.interner_mut().symbol(name);
                    let symbol = if args.iter().any(|&arg| graph.contains_free(arg, symbol)) {
                        graph.interner_mut().fresh_symbol(name)
                    } else {
                        symbol
                    };
                    Some((binder, name.as_ref(), graph.symbol_node(symbol)))
                });
                let mut built = Vec::with_capacity(children.len());
                for (index, child) in children.iter().enumerate() {
                    if let Some((binder, name, declaration)) = literal_binder {
                        if index == usize::from(binder.var) {
                            built.push(declaration);
                            continue;
                        }
                        if in_scope(index, binder.scope) {
                            binders.push((name, declaration));
                            let body = child.instantiate(graph, args, binders, free_symbol);
                            binders.pop();
                            built.push(body?);
                            continue;
                        }
                    }
                    built.push(child.instantiate(graph, args, binders, free_symbol)?);
                }
                graph.try_node(*op, &built)
            },
        }
    }
}

enum Visit {
    Descend(NodeId),
    Rebuild(NodeId),
    Expanded { source: NodeId, body: NodeId },
}

impl Graph {
    /// Expand concrete call syntax without making equality assertions. The
    /// resulting binder and varying-coordinate slots are visible to the same
    /// preparation that handles operators written directly in the request.
    #[allow(
        clippy::single_call_fn,
        reason = "keeps bounded expansion separate from alpha renaming"
    )]
    pub(super) fn expand_scoped_definitions(
        &mut self,
        root: NodeId,
        names: &mut BinderRenames,
    ) -> Option<NodeId> {
        let mut pending = vec![Visit::Descend(root)];
        let mut rebuilt = FastMap::default();
        let mut active = Vec::new();
        let mut fuel = MAX_EXPANSIONS;
        let mut introduced = Vec::new();
        while let Some(visit) = pending.pop() {
            match visit {
                | Visit::Descend(node) => {
                    if rebuilt.contains_key(&node) {
                        continue;
                    }
                    pending.push(Visit::Rebuild(node));
                    pending.extend(self.children(node).iter().copied().map(Visit::Descend));
                },
                | Visit::Rebuild(node) => {
                    let op = self.op(node);
                    let children = self.children(node);
                    let definition = self.ops().attr::<Arc<DefinitionBody>>(op).cloned();
                    if definition.is_none()
                        && children
                            .iter()
                            .all(|child| rebuilt.get(child) == Some(child))
                    {
                        rebuilt.insert(node, node);
                        continue;
                    }
                    let args = children
                        .iter()
                        .map(|child| rebuilt.get(child).copied())
                        .collect::<Option<Vec<_>>>()?;
                    if let Some(definition) = definition {
                        fuel = fuel.checked_sub(1)?;
                        if active.len() >= MAX_EXPANSION_DEPTH || active.contains(&op) {
                            return None;
                        }
                        let body =
                            definition.instantiate_lexically(self, &args, &mut introduced)?;
                        active.push(op);
                        pending.push(Visit::Expanded { source: node, body });
                        pending.push(Visit::Descend(body));
                    } else {
                        let result = self.try_node(op, &args)?;
                        if self.is_ascending(node) {
                            self.mark_ascending(result);
                        }
                        rebuilt.insert(node, result);
                    }
                },
                | Visit::Expanded { source, body } => {
                    active.pop();
                    rebuilt.insert(source, *rebuilt.get(&body)?);
                },
            }
        }
        let mut expanded = *rebuilt.get(&root)?;
        // A definition's free symbols must remain distinct from the caller's
        // bindings until its entire body has been expanded. A placeholder
        // supplied explicitly in a nested binder declaration binds the
        // matching parameter occurrences. Restore only its free occurrences
        // here, so ordinary substitution can avoid capturing global names.
        for (placeholder, original) in introduced {
            let source = self.symbol_node(placeholder);
            let target = self.symbol_node(original);
            expanded = self.substitute(expanded, source, target);
            names.insert(placeholder, original);
        }
        Some(expanded)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::Arity;
    use crate::graph::Engine;
    use crate::graph::OpDescriptor;
    use crate::graph::RuleSet;

    #[test]
    fn definition_expansion_preserves_lexical_free_symbols() {
        let definitions = RuleSet::new("lexical-definitions", |installer| {
            installer.op(OpDescriptor::new("defint", Arity::Fixed(4)).binder(1, 0b1))?;
            installer.define(&[
                "outside() := x",
                "nested() := defint(outside()+x,x,0,1)",
                "dynamic(v) := defint(x+v,v,0,1)",
                "area(f,v) := defint(f,v,0,1)",
                "delegated() := area(outside()+x,x)",
            ])
        });
        let mut graph = Graph::new();
        let _ = Engine::install(&mut graph, &[definitions]).expect("install definitions");
        for (request, expected) in [
            ("defint(outside(),x,0,1)", "defint(x,y,0,1)"),
            ("nested()", "defint(x+y,y,0,1)"),
            ("dynamic(x)", "defint(x+y,y,0,1)"),
            ("delegated()", "defint(x+y,y,0,1)"),
            ("area(x,x)", "defint(y,y,0,1)"),
        ] {
            let request = graph.parse(request).expect("valid request");
            let expected = graph.parse(expected).expect("valid expected term");
            let (expanded, names) = graph.isolate_scoped_binders(request);
            let restored = graph.restore_scoped_binders(expanded, &names);
            assert!(graph.alpha_equivalent(expanded, expected));
            assert!(graph.alpha_equivalent(restored, expected));
        }
    }
}
