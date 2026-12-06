//! Pattern matching with explicit dependencies on surrounding binders.

use std::collections::BTreeMap;

use super::ClassId;
use super::Graph;
use super::NodeId;
use super::OpId;
use super::SymbolId;
use super::alpha::AlphaShape;
use super::alpha::AlphaTerms;

/// A pattern whose function holes may depend on distinct bound variables.
/// Bound indices are zero-based, from the nearest enclosing binder.
#[derive(Clone, Debug)]
pub enum ScopedPattern {
    /// An exact term with no dependency on the surrounding binders.
    Exact(NodeId),
    /// A reference to a specific enclosing bound variable.
    Bound(usize),
    /// The declaration slot of a registered binding operator.
    Declaration,
    /// Match an operator and recursively match all of its children.
    Node(OpId, Vec<Self>),
    /// Abstract the matched expression over the indicated bound variables.
    Capture {
        /// The identity of this metavariable.
        id: u32,
        /// Its distinct ordered list of bound dependencies.
        arguments: Vec<usize>,
    },
}

/// An e-node together with the captures from one scoped pattern match.
#[derive(Clone, Debug)]
pub struct ScopedMatch {
    /// The matched representative.
    pub root: NodeId,
    /// The matched abstractions by metavariable identity.
    pub captures: BTreeMap<u32, ScopedCapture>,
}

/// The body matched by a hole, abstracted over its declared dependencies.
#[derive(Clone, Debug)]
pub struct ScopedCapture {
    body: NodeId,
    parameters: Vec<NodeId>,
    // Used only while building one match, where all keys share a table.
    abstracted: usize,
}

impl ScopedCapture {
    /// The matched concrete expression before abstraction.
    #[must_use]
    pub const fn body(&self) -> NodeId {
        self.body
    }

    /// Instantiate the abstraction by simultaneous capture-free substitution.
    #[must_use]
    pub fn instantiate(
        &self,
        graph: &mut Graph,
        arguments: &[NodeId],
    ) -> Option<NodeId> {
        if arguments.len() != self.parameters.len() || arguments.iter().any(|node| node.is_none()) {
            return None;
        }
        let mut body = self.body;
        let mut fresh = Vec::with_capacity(arguments.len());
        for &parameter in &self.parameters {
            let symbol = graph.interner_mut().fresh_symbol("pattern");
            let name = graph.interner().symbol_name(symbol).to_owned();
            let temporary = graph.sym(&name);
            body = graph.substitute(body, parameter, temporary);
            fresh.push(temporary);
        }
        for (&argument, temporary) in arguments.iter().zip(fresh) {
            body = graph.substitute(body, temporary, argument);
        }
        Some(body)
    }
}

impl ScopedPattern {
    /// Match a single concrete representative within the work budget.
    #[must_use]
    pub fn match_term(
        &self,
        graph: &Graph,
        root: NodeId,
        mut fuel: usize,
    ) -> Option<ScopedMatch> {
        self.match_with_fuel(graph, root, &mut fuel)
    }

    /// Search this class's concrete representatives under a shared work
    /// budget, returning the first matching representative.
    #[must_use]
    pub fn search(
        &self,
        graph: &Graph,
        class: ClassId,
        fuel: usize,
    ) -> Option<ScopedMatch> {
        let mut fuel = fuel;
        for root in graph.enodes(class) {
            if let Some(found) = self.match_with_fuel(graph, root, &mut fuel) {
                return Some(found);
            }
            if fuel == 0 {
                break;
            }
        }
        None
    }

    fn match_with_fuel(
        &self,
        graph: &Graph,
        root: NodeId,
        fuel: &mut usize,
    ) -> Option<ScopedMatch> {
        if root.is_none() {
            return None;
        }
        let mut captures = BTreeMap::new();
        let mut state = MatchState {
            graph,
            fuel,
            terms: AlphaTerms::default(),
        };
        match_node(self, root, &mut Vec::new(), &mut captures, &mut state, 128)?;
        Some(ScopedMatch { root, captures })
    }
}

type Binders = Vec<(SymbolId, NodeId)>;

struct MatchState<'g, 'f> {
    graph: &'g Graph,
    fuel: &'f mut usize,
    terms: AlphaTerms<'g>,
}

fn at_depth(
    binders: &Binders,
    depth: usize,
) -> Option<(SymbolId, NodeId)> {
    binders.iter().rev().nth(depth).copied()
}

fn covers(
    mask: u32,
    index: usize,
) -> bool {
    index < u32::BITS as usize && mask & (1 << index) != 0
}

fn match_node(
    pattern: &ScopedPattern,
    node: NodeId,
    ambient: &mut Binders,
    captures: &mut BTreeMap<u32, ScopedCapture>,
    state: &mut MatchState<'_, '_>,
    depth: usize,
) -> Option<()> {
    *state.fuel = state.fuel.checked_sub(1)?;
    let graph = state.graph;
    let remaining_depth = depth.checked_sub(1)?;
    match pattern {
        | ScopedPattern::Bound(depth) => {
            let (symbol, _) = at_depth(ambient, *depth)?;
            let depth_of_name = ambient.iter().rev().position(|&(id, _)| id == symbol)?;
            (depth_of_name == *depth && graph.as_symbol(node) == Some(symbol)).then_some(())
        },
        | ScopedPattern::Exact(expected) => {
            let actual = quote(state, node, ambient, &[], &mut Vec::new(), 128)?;
            let expected = quote(state, *expected, &[], &[], &mut Vec::new(), 128)?;
            (actual == expected).then_some(())
        },
        | ScopedPattern::Capture { id, arguments } => {
            let mut symbols = Vec::with_capacity(arguments.len());
            let mut parameters = Vec::with_capacity(arguments.len());
            for &depth in arguments {
                let (symbol, parameter) = at_depth(ambient, depth)?;
                if symbols.contains(&symbol)
                    || ambient.iter().rev().position(|&(id, _)| id == symbol)? != depth
                {
                    return None;
                }
                symbols.push(symbol);
                parameters.push(parameter);
            }
            let abstracted = quote(state, node, ambient, &symbols, &mut Vec::new(), 128)?;
            if let Some(previous) = captures.get(id) {
                (previous.parameters.len() == parameters.len() && previous.abstracted == abstracted)
                    .then_some(())
            } else {
                captures.insert(
                    *id,
                    ScopedCapture {
                        body: node,
                        parameters,
                        abstracted,
                    },
                );
                Some(())
            }
        },
        | ScopedPattern::Node(op, patterns) => {
            let children = graph.children(node);
            if graph.op(node) != *op || children.len() != patterns.len() {
                return None;
            }
            let binder = graph.ops().get(*op).binder;
            for (index, (&child, pattern)) in children.iter().zip(patterns).enumerate() {
                if let Some(binder) = binder {
                    let slot = usize::from(binder.var);
                    if index == slot {
                        if !matches!(pattern, ScopedPattern::Declaration) {
                            return None;
                        }
                        continue;
                    }
                    if covers(binder.scope, index) {
                        let declaration = *children.get(slot)?;
                        ambient.push((graph.as_symbol(declaration)?, declaration));
                        let matched =
                            match_node(pattern, child, ambient, captures, state, remaining_depth);
                        ambient.pop();
                        matched?;
                        continue;
                    }
                }
                match_node(pattern, child, ambient, captures, state, remaining_depth)?;
            }
            Some(())
        },
        | ScopedPattern::Declaration => None,
    }
}

fn quote(
    state: &mut MatchState<'_, '_>,
    node: NodeId,
    ambient: &[(SymbolId, NodeId)],
    parameters: &[SymbolId],
    local: &mut Vec<SymbolId>,
    depth: usize,
) -> Option<usize> {
    *state.fuel = state.fuel.checked_sub(1)?;
    let graph = state.graph;
    let next_depth = depth.checked_sub(1)?;
    if node.is_none() {
        return None;
    }
    if let Some(id) = graph.as_symbol(node) {
        if let Some(index) = local.iter().rev().position(|&bound| bound == id) {
            return Some(state.terms.intern(AlphaShape::Local(index)));
        }
        if ambient.iter().any(|&(bound, _)| bound == id) {
            let index = parameters.iter().position(|&parameter| parameter == id)?;
            return Some(state.terms.intern(AlphaShape::Parameter(index)));
        }
    }
    let children = graph.children(node);
    if children.is_empty() {
        return Some(state.terms.intern(AlphaShape::Leaf(node)));
    }
    let op = graph.op(node);
    let binder = graph.ops().get(op).binder;
    let mut abstracted = Vec::with_capacity(children.len());
    for (index, &child) in children.iter().enumerate() {
        if let Some(binder) = binder {
            let slot = usize::from(binder.var);
            let declaration = graph.as_symbol(*children.get(slot)?)?;
            if index == slot {
                abstracted.push(state.terms.intern(AlphaShape::Declaration));
                continue;
            }
            if covers(binder.scope, index) {
                local.push(declaration);
                let body = quote(state, child, ambient, parameters, local, next_depth);
                local.pop();
                abstracted.push(body?);
                continue;
            }
        }
        abstracted.push(quote(state, child, ambient, parameters, local, next_depth)?);
    }
    Some(state.terms.node(graph, node, abstracted))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::Arity;
    use crate::graph::OpDescriptor;

    #[test]
    fn captures_repeat_under_alpha_renamed_binders() {
        let mut graph = Graph::new();
        let lambda = graph
            .ops_mut()
            .register(OpDescriptor::new("lambda", Arity::Fixed(2)).binder(0, 0b10))
            .expect("lambda");
        let pair = graph
            .ops_mut()
            .register(OpDescriptor::new("pair", Arity::Fixed(2)))
            .expect("pair");
        let lambda_pattern = || {
            ScopedPattern::Node(
                lambda,
                vec![
                    ScopedPattern::Declaration,
                    ScopedPattern::Capture {
                        id: 0,
                        arguments: vec![0],
                    },
                ],
            )
        };
        let pattern = ScopedPattern::Node(pair, vec![lambda_pattern(), lambda_pattern()]);
        for name in ["x", "b", "y"] {
            let _ = graph.sym(name);
        }
        let term = graph
            .parse("pair(lambda(x, f(x)), lambda(y, f(y)))")
            .expect("term");
        let matched = pattern
            .search(&graph, graph.find(term), 128)
            .expect("same abstraction");
        let separate = graph
            .parse("pair(lambda(x, f(x)), lambda(y, f(x)))")
            .expect("term");
        assert!(pattern.search(&graph, graph.find(separate), 128).is_none());
        let target = graph.sym("z");
        let body = matched
            .captures
            .get(&0)
            .expect("capture")
            .instantiate(&mut graph, &[target])
            .expect("instantiation");
        let expected = graph.parse("f(z)").expect("term");
        assert_eq!(body, expected);

        let term = graph
            .parse("pair(lambda(x, x + b), lambda(y, y + b))")
            .expect("term");
        assert!(pattern.match_term(&graph, term, 128).is_some());
        let different = graph
            .parse("pair(lambda(x, x + b), lambda(y, x + b))")
            .expect("term");
        assert!(pattern.match_term(&graph, different, 128).is_none());
    }
}
