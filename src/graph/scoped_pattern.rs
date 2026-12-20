//! Pattern matching with explicit dependencies on surrounding binders.
//!
//! Concrete matching determines a statement. Speculative matching may
//! change representatives and is appropriate only for candidate discovery.
//! For a sequence of child patterns, the set of solutions is the natural
//! join of their capture assignments. At a class boundary it is a union
//! over representatives. A commutative head adds a bijection constraint
//! on operand occurrences. Explore these alternatives lazily, sharing
//! one fuel account and undoing assignments at every choice boundary.
//! Neither mode treats e-class membership as a proof of a scoped equality.

mod bag;

use super::OpFlags;
use bag::Bag;
use std::collections::BTreeMap;
use std::rc::Rc;

use super::ClassId;
use super::Graph;
use super::NodeId;
use super::OpId;
use super::SymbolId;
use super::alpha::Abstraction;
use super::alpha::AlphaTerms;
use super::alpha::scoped_key;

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
        if arguments.len() != self.parameters.len()
            || arguments.iter().any(|&node| !graph.contains(node))
            || self
                .parameters
                .iter()
                .any(|&node| !graph.contains(node) || graph.as_symbol(node).is_none())
            || !graph.contains(self.body)
        {
            return None;
        }
        let pairs: Vec<_> = self
            .parameters
            .iter()
            .copied()
            .zip(arguments.iter().copied())
            .collect();
        Some(graph.substitute_many(self.body, &pairs))
    }
}

impl ScopedPattern {
    /// Match the specified concrete term. No e-class equality is assumed,
    /// even below a binder. Suitable for recovering the operands of a claim
    /// that will be checked against this particular term.
    #[must_use]
    pub fn match_term(
        &self,
        graph: &Graph,
        root: NodeId,
        mut fuel: usize,
    ) -> Option<ScopedMatch> {
        if !graph.contains(root) {
            return None;
        }
        self.solve(graph, root, &mut fuel, false)
    }

    /// Search through nested e-classes, including hidden spellings of leaf
    /// classes. A match is a proposal only. The caller must independently
    /// replay any equality, especially across a lexical boundary. Exhaustion
    /// of the shared work budget returns no proposal.
    #[must_use]
    pub fn search(
        &self,
        graph: &Graph,
        class: ClassId,
        mut fuel: usize,
    ) -> Option<ScopedMatch> {
        if class.index() >= graph.len() {
            return None;
        }
        for root in graph.members(class) {
            if let Some(found) = self.propose_at(graph, root, &mut fuel) {
                return Some(found);
            }
            if fuel == 0 {
                break;
            }
        }
        None
    }

    // Keep the theorem source fixed. Only descendant classes may supply
    // alternatives. The theorem kernel checks the resulting target against
    // this same source, independently of every candidate choice.
    pub(super) fn propose_at(
        &self,
        graph: &Graph,
        root: NodeId,
        fuel: &mut usize,
    ) -> Option<ScopedMatch> {
        self.solve(graph, root, fuel, true)
    }

    fn solve(
        &self,
        graph: &Graph,
        root: NodeId,
        fuel: &mut usize,
        classes: bool,
    ) -> Option<ScopedMatch> {
        let mut state = MatchState {
            graph,
            fuel,
            terms: AlphaTerms::default(),
            captures: BTreeMap::new(),
            trail: Vec::new(),
            jobs: Vec::new(),
            bags: Vec::new(),
            classes,
        };
        let start = state.push(Goal::Match(self, root), &Rc::default(), None);
        let mut stack = vec![state.choice(start, false)?];
        while let Some(choice) = stack.last_mut() {
            state.rollback(choice.checkpoint)?;
            state.jobs.truncate(choice.jobs);
            state.bags.truncate(choice.bags);
            let Some(candidate) = choice.candidates.next(&state) else {
                stack.pop();
                continue;
            };
            state.spend(1)?;
            let Some(next) = state.advance(choice.job, candidate) else {
                continue;
            };
            match next {
                | None => {
                    return Some(ScopedMatch {
                        root,
                        captures: state.captures,
                    });
                },
                | Some(job) => stack.push(state.choice(job, classes)?),
            }
        }
        None
    }
}

// A persistent stack of outstanding conjunctions. Each choice point saves
// its exact continuation and an undo mark. Failure in a *later sibling*
// can thus revisit an earlier capture without cloning the capture map.
type Binders = Rc<Vec<(SymbolId, NodeId)>>;
type Tail = Option<usize>;

#[derive(Clone)]
enum Goal<'p> {
    Match(&'p ScopedPattern, NodeId),
    Bag { bag: usize, row: usize },
}

#[derive(Clone)]
struct Job<'p> {
    goal: Goal<'p>,
    ambient: Binders,
    tail: Tail,
}

enum Candidate {
    Member(NodeId),
    Position(usize),
}

enum Candidates<'g> {
    Members(Box<dyn Iterator<Item = NodeId> + 'g>),
    Positions {
        bag: usize,
        row: usize,
        cursor: Option<usize>,
    },
}

impl Candidates<'_> {
    fn next(
        &mut self,
        state: &MatchState<'_, '_, '_>,
    ) -> Option<Candidate> {
        match self {
            | Self::Members(nodes) => nodes.next().map(Candidate::Member),
            | Self::Positions { bag, row, cursor } => {
                let slot = (*cursor)?;
                *cursor = state.bags.get(*bag)?.next(*row, slot, &state.captures);
                Some(Candidate::Position(slot))
            },
        }
    }
}

enum Undo {
    Capture(u32),
    Position { bag: usize, row: usize, slot: usize },
}

struct Choice<'g> {
    job: usize,
    checkpoint: usize,
    jobs: usize,
    candidates: Candidates<'g>,
    bags: usize,
}

struct MatchState<'g, 'f, 'p> {
    graph: &'g Graph,
    fuel: &'f mut usize,
    terms: AlphaTerms<'g>,
    captures: BTreeMap<u32, ScopedCapture>,
    trail: Vec<Undo>,
    bags: Vec<Bag<'p>>,
    classes: bool,
    jobs: Vec<Job<'p>>,
}

fn at_depth(
    binders: &[(SymbolId, NodeId)],
    depth: usize,
) -> Option<(SymbolId, NodeId)> {
    let (symbol, declaration) = *binders.iter().rev().nth(depth)?;
    (binders.iter().rev().position(|&(id, _)| id == symbol)? == depth)
        .then_some((symbol, declaration))
}

impl<'g, 'p> MatchState<'g, '_, 'p> {
    fn spend(
        &mut self,
        n: usize,
    ) -> Option<()> {
        if *self.fuel < n {
            *self.fuel = 0;
            return None;
        }
        *self.fuel = self.fuel.checked_sub(n)?;
        Some(())
    }

    // Undo slot reservations while their lists are still in the arena.
    // The caller can truncate jobs and bags only after this succeeds.
    fn rollback(
        &mut self,
        checkpoint: usize,
    ) -> Option<()> {
        while self.trail.len() > checkpoint {
            match self.trail.pop()? {
                | Undo::Capture(id) => {
                    self.captures.remove(&id)?;
                },
                | Undo::Position { bag, row, slot } => {
                    self.bags.get_mut(bag)?.restore(row, slot);
                },
            }
        }
        Some(())
    }

    fn push(
        &mut self,
        goal: Goal<'p>,
        ambient: &Binders,
        tail: Tail,
    ) -> usize {
        let slot = self.jobs.len();
        self.jobs.push(Job {
            goal,
            ambient: Rc::clone(ambient),
            tail,
        });
        slot
    }

    fn choice(
        &self,
        job: usize,
        classes: bool,
    ) -> Option<Choice<'g>> {
        let graph = self.graph;
        let candidates = match self.jobs.get(job)?.goal {
            | Goal::Match(_, node) if classes => {
                let others = graph.members(graph.find(node)).filter(move |&n| n != node);
                Candidates::Members(Box::new(std::iter::once(node).chain(others)))
            },
            | Goal::Match(_, node) => Candidates::Members(Box::new(std::iter::once(node))),
            | Goal::Bag { bag, row } => {
                Candidates::Positions {
                    bag,
                    row,
                    cursor: self.bags.get(bag)?.start(row, &self.captures),
                }
            },
        };
        Some(Choice {
            job,
            checkpoint: self.trail.len(),
            jobs: self.jobs.len(),
            bags: self.bags.len(),
            candidates,
        })
    }

    // Outer None rejects a candidate. Inner None is the empty conjunction.
    #[allow(
        clippy::option_option,
        reason = "a rejected alternative is distinct from an accepted alternative without further obligations"
    )]
    fn advance(
        &mut self,
        job: usize,
        candidate: Candidate,
    ) -> Option<Tail> {
        let Job {
            goal,
            ambient,
            mut tail,
        } = self.jobs.get(job)?.clone();
        let graph = self.graph;
        let (pattern, node) = match (goal, candidate) {
            | (Goal::Match(pattern, _), Candidate::Member(node)) => (pattern, node),
            | (Goal::Bag { bag, row }, Candidate::Position(slot)) => {
                let (pattern, child, more) = self.bags.get_mut(bag)?.take(row, slot)?;
                self.trail.push(Undo::Position { bag, row, slot });
                if more {
                    tail = Some(self.push(
                        Goal::Bag {
                            bag,
                            row: row.checked_add(1)?,
                        },
                        &ambient,
                        tail,
                    ));
                }
                return Some(Some(self.push(Goal::Match(pattern, child), &ambient, tail)));
            },
            | _ => return None,
        };
        match pattern {
            | ScopedPattern::Bound(depth) => {
                let (symbol, _) = at_depth(&ambient, *depth)?;
                (graph.as_symbol(node) == Some(symbol)).then_some(())?;
            },
            | ScopedPattern::Exact(expected) => {
                if !graph.contains(*expected) {
                    return None;
                }
                if node != *expected || !ambient.is_empty() {
                    let key = self.quote(*expected, &[], &[])?;
                    (self.quote(node, &ambient, &[])? == key).then_some(())?;
                }
            },
            | ScopedPattern::Capture { id, arguments } => {
                let (symbols, parameters) = self.parameters(&ambient, arguments)?;
                let abstracted = self.quote(node, &ambient, &symbols)?;
                if let Some(old) = self.captures.get(id) {
                    if old.parameters.len() != arguments.len() || old.abstracted != abstracted {
                        return None;
                    }
                } else {
                    self.trail.push(Undo::Capture(*id));
                    self.captures.insert(
                        *id,
                        ScopedCapture {
                            body: node,
                            parameters,
                            abstracted,
                        },
                    );
                }
            },
            | ScopedPattern::Declaration => return None,
            | ScopedPattern::Node(op, patterns) => {
                let children = graph.children(node);
                if graph.op(node) != *op || children.len() != patterns.len() {
                    return None;
                }
                self.spend(children.len())?;
                let desc = graph.ops().get(*op);
                if desc.binder.is_none()
                    && desc.flags.has(OpFlags::COMMUTATIVE)
                    && children.len() > 1
                {
                    let mut ordered: Vec<_> = patterns.iter().collect();
                    // Constrain the multiset with rigid heads before
                    // assigning the still-unconstrained abstractions.
                    ordered.sort_by_key(|p| {
                        match p {
                            | ScopedPattern::Capture { id, .. }
                                if !self.captures.contains_key(id) =>
                            {
                                2
                            },
                            | ScopedPattern::Node(..) => 1,
                            | _ => 0,
                        }
                    });
                    let bag = self.bags.len();
                    let list = Bag::new(ordered, children, &ambient, self)?;
                    self.bags.push(list);
                    return Some(Some(self.push(Goal::Bag { bag, row: 0 }, &ambient, tail)));
                }
                let mut inner = Rc::clone(&ambient);
                if let Some(binder) = desc.binder {
                    let slot = usize::from(binder.var);
                    let declaration = *children.get(slot)?;
                    if !matches!(patterns.get(slot)?, ScopedPattern::Declaration) {
                        return None;
                    }
                    self.spend(ambient.len())?;
                    Rc::make_mut(&mut inner).push((graph.as_symbol(declaration)?, declaration));
                }
                for (i, (p, &child)) in patterns.iter().zip(children).enumerate().rev() {
                    let scope = match desc.binder {
                        | Some(b) if i == usize::from(b.var) => continue,
                        | Some(b) if super::subst::in_scope(i, b.scope) => &inner,
                        | _ => &ambient,
                    };
                    tail = Some(self.push(Goal::Match(p, child), scope, tail));
                }
            },
        }
        Some(tail)
    }

    fn parameters(
        &mut self,
        ambient: &Binders,
        arguments: &[usize],
    ) -> Option<(Vec<SymbolId>, Vec<NodeId>)> {
        if arguments.len() > ambient.len() {
            return None;
        }
        self.spend(arguments.len())?;
        let mut symbols = Vec::with_capacity(arguments.len());
        let mut parameters = Vec::with_capacity(arguments.len());
        for &depth in arguments {
            let (symbol, declaration) = at_depth(ambient, depth)?;
            if symbols.contains(&symbol) {
                return None;
            }
            symbols.push(symbol);
            parameters.push(declaration);
        }
        Some((symbols, parameters))
    }

    fn quote(
        &mut self,
        node: NodeId,
        ambient: &[(SymbolId, NodeId)],
        parameters: &[SymbolId],
    ) -> Option<usize> {
        scoped_key(
            self.graph,
            node,
            &mut self.terms,
            self.fuel,
            Some(Abstraction { ambient, parameters }),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::Arity;
    use crate::graph::OpDescriptor;

    fn capture(id: u32) -> ScopedPattern {
        ScopedPattern::Capture {
            id,
            arguments: Vec::new(),
        }
    }

    #[test]
    fn wide_interleaved_captures_fit_linear_fuel() {
        use crate::graph::op::core::ADD;
        let mut graph = Graph::new();
        let nodes: Vec<_> = (0..96).map(|i| graph.sym(&format!("x{i}"))).collect();
        let root = graph.node(ADD, &nodes.repeat(2));
        let pattern = ScopedPattern::Node(ADD, (0..96).chain(0..96).map(capture).collect());
        let matched = pattern
            .match_term(&graph, root, 1280)
            .expect("paired copies");
        assert_eq!(matched.captures.len(), nodes.len());
        let mut odd = nodes.repeat(2);
        odd.pop();
        odd.push(graph.sym("extra"));
        let impossible = graph.node(ADD, &odd);
        let mut fuel = 1280;
        assert!(
            pattern
                .solve(&graph, impossible, &mut fuel, false)
                .is_none()
        );
        assert!(fuel > 900, "odd supplies fail before permutation search");
    }

    #[test]
    fn a_later_sibling_can_reverse_a_complete_assignment() {
        use crate::graph::op::core::ADD;
        let mut graph = Graph::new();
        let pair = graph
            .ops_mut()
            .register(OpDescriptor::new("pair", Arity::Fixed(2)))
            .expect("pair");
        let a = graph.sym("a");
        let b = graph.sym("b");
        let sum = graph.node(ADD, &[a, a, b, b]);
        let root = graph.node(pair, &[sum, b]);
        let bag = ScopedPattern::Node(ADD, vec![capture(0), capture(1), capture(0), capture(1)]);
        let pattern = ScopedPattern::Node(pair, vec![bag, capture(0)]);
        let matched = pattern
            .match_term(&graph, root, 128)
            .expect("retry with b first");
        assert_eq!(matched.captures.get(&1).map(ScopedCapture::body), Some(a));
    }

    #[test]
    fn multiplicities_count_alpha_keys_only_when_spelling_is_fixed() {
        use crate::graph::op::core::ADD;
        let mut graph = Graph::new();
        graph
            .ops_mut()
            .register(OpDescriptor::new("lambda", Arity::Fixed(2)).binder(0, 0b10))
            .expect("lambda");
        let term = graph
            .parse("lambda(x, f(x)) + lambda(y, f(y))")
            .expect("sum");
        let pattern = ScopedPattern::Node(ADD, vec![capture(0), capture(0)]);
        assert!(pattern.match_term(&graph, term, 128).is_some());
        let x = graph.sym("x");
        let y = graph.sym("y");
        let sum = graph.node(ADD, &[x, y]);
        assert!(graph.union(x, y));
        let _ = graph.rebuild();
        assert!(pattern.match_term(&graph, sum, 128).is_none());
        let mut fuel = 128;
        assert!(pattern.propose_at(&graph, sum, &mut fuel).is_some());
    }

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
