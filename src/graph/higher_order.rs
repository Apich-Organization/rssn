//! Slotted e-class hints for the independently replayed typed proof search.
//!
//! Uses a lightweight slotted congruence closure directly over typed binder
//! frames without allocating a full throwaway [`super::Graph`].

mod routes;

use std::collections::HashMap;

use routes::Routes;

use crate::deduction::higher_order::Binary;
use crate::deduction::higher_order::Binder;
use crate::deduction::higher_order::CheckError;
use crate::deduction::higher_order::Sort;
use crate::deduction::higher_order::Structure;
use crate::deduction::higher_order::Term;

type Scope = usize;
type Check<T> = Result<T, CheckError>;

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum Constructor {
    Atom(u32),
    Binary(Binary),
    Binder(Binder, Scope),
}

/// A label records *why* two original terms were linked, never a proof by
/// representative identity. Input numbers refer to the caller's edge table.
#[derive(Clone, Copy)]
pub enum Reason {
    Input(usize),
    Congruence,
}

#[derive(Clone, Copy)]
pub struct Link {
    pub(crate) from: u32,
    pub(crate) to: u32,
    pub(crate) reason: Reason,
}

impl Link {
    const fn reverse(self) -> Self {
        Self {
            from: self.to,
            to: self.from,
            reason: self.reason,
        }
    }
}

#[derive(Default)]
struct Forest {
    links: Vec<Vec<Link>>,
}

impl Forest {
    fn join(
        &mut self,
        from: u32,
        to: u32,
        reason: Reason,
    ) {
        let link = Link { from, to, reason };
        self.links[from as usize].push(link);
        self.links[to as usize].push(link.reverse());
    }

    // Every successful union connects disjoint trees. Orient each tree once,
    // independently of the destructive path compression of the union-find.
    fn orient(self) -> Vec<Ancestor> {
        let mut index = vec![Ancestor::default(); self.links.len()];
        let mut stack = Vec::new();
        for (root, adjacent) in self.links.iter().enumerate() {
            if adjacent.is_empty() || index[root].up.is_some() {
                continue;
            }
            stack.push(root);
            while let Some(node) = stack.pop() {
                let parent = index[node];
                for &edge in &self.links[node] {
                    if parent.up.is_some_and(|link| link.to == edge.to) {
                        continue;
                    }
                    let next = edge.to as usize;
                    index[next] = Ancestor {
                        level: parent.level + 1,
                        up: Some(edge.reverse()),
                    };
                    stack.push(next);
                }
            }
        }
        index
    }
}

#[derive(Clone, Copy, Default)]
struct Ancestor {
    level: usize,
    up: Option<Link>,
}

/// Original syntax is preserved separately from the mutable signature table.
/// A bound position can occur at different de Bruijn depths. Its raw spelling
/// must therefore never be read out of context as a closed equality endpoint.
pub struct Syntax<'a> {
    pub(crate) term: &'a Term,
    pub(crate) open: bool,
    // Arity belongs to the constructor. Unused slots contain zero.
    pub(crate) children: [u32; 2],
}

/// Untrusted search output. A path has no standing until its proof is checked.
pub struct Closure<'a> {
    pub(crate) roots: Vec<u32>,
    pub(crate) classes: Vec<u32>,
    pub(crate) syntax: Vec<Syntax<'a>>,
    ancestors: Vec<Ancestor>,
    routes: Routes,
}

impl Closure<'_> {
    /// Walk up to the LCA, visiting exactly the links in the explanation.
    pub(crate) fn path(
        &self,
        mut a: u32,
        mut b: u32,
        steps: &mut usize,
    ) -> Check<Vec<Link>> {
        let mut left = Vec::new();
        let mut right = Vec::new();
        while a != b {
            *steps = steps.checked_sub(1).ok_or(CheckError::Budget)?;
            let x = self.ancestors[a as usize];
            let y = self.ancestors[b as usize];
            if x.level >= y.level {
                let edge = x.up.ok_or(CheckError::Rule)?;
                left.push(edge);
                a = edge.to;
            } else {
                let edge = y.up.ok_or(CheckError::Rule)?;
                right.push(edge.reverse());
                b = edge.to;
            }
        }
        left.extend(right.into_iter().rev());
        self.routes.shorten(&mut left, steps);
        Ok(left)
    }
}

#[derive(Default)]
struct SlottedEGraph<'a> {
    parents: Vec<u32>,
    sizes: Vec<usize>,
    heads: Vec<Constructor>,
    syntax: Vec<Syntax<'a>>,
    // Only the owner of the previous signature can retire it. Distinct
    // syntax nodes may share a key after a congruence collision.
    signatures: Vec<[u32; 2]>,
    memo: HashMap<(Constructor, [u32; 2]), u32>,
    uses: Vec<Vec<u32>>,
    queued: Vec<bool>,
    pending: Vec<u32>,
    forest: Forest,
}

impl<'a> SlottedEGraph<'a> {
    fn find(
        &mut self,
        mut id: u32,
    ) -> u32 {
        while self.parents[id as usize] != id {
            let parent = self.parents[id as usize];
            self.parents[id as usize] = self.parents[parent as usize];
            id = self.parents[id as usize];
        }
        id
    }

    // Interning precedes every union. The children here are the original
    // endpoints, including positions that later become equal.
    fn intern(
        &mut self,
        head: Constructor,
        children: &[u32],
        term: &'a Term,
        open: bool,
    ) -> Check<u32> {
        let mut slots = [0; 2];
        slots[..children.len()].copy_from_slice(children);
        let key = (head, slots);
        if let Some(&existing) = self.memo.get(&key) {
            return Ok(existing);
        }
        let id = u32::try_from(self.parents.len()).map_err(|_| CheckError::Budget)?;
        self.parents.push(id);
        self.sizes.push(1);
        self.uses.push(Vec::new());
        self.queued.push(false);
        self.forest.links.push(Vec::new());
        for &c in children {
            self.uses[c as usize].push(id);
        }
        self.heads.push(head);
        self.signatures.push(slots);
        self.syntax.push(Syntax {
            term,
            open,
            children: slots,
        });
        self.memo.insert(key, id);
        Ok(id)
    }

    fn union(
        &mut self,
        a: u32,
        b: u32,
        reason: Reason,
        steps: &mut usize,
    ) -> Check<bool> {
        let mut keep = self.find(a);
        let mut drop = self.find(b);
        if keep == drop {
            return Ok(false);
        }
        if self.sizes[keep as usize] < self.sizes[drop as usize] {
            std::mem::swap(&mut keep, &mut drop);
        }
        // Only uses of the losing representative can have changed signature.
        // Each occurrence moves at most floor(log2 N) times. Queue a parent
        // once even when both its children moved before its next inspection.
        let moved = std::mem::take(&mut self.uses[drop as usize]);
        *steps = steps.checked_sub(moved.len()).ok_or(CheckError::Budget)?;
        self.forest.join(a, b, reason);
        self.parents[drop as usize] = keep;
        self.sizes[keep as usize] += self.sizes[drop as usize];
        for &parent in &moved {
            if !std::mem::replace(&mut self.queued[parent as usize], true) {
                self.pending.push(parent);
            }
        }
        self.uses[keep as usize].extend(moved);
        Ok(true)
    }

    fn rebuild(
        &mut self,
        steps: &mut usize,
    ) -> Check<()> {
        while let Some(node) = self.pending.pop() {
            self.queued[node as usize] = false;
            let id = node as usize;
            let head = self.heads[id];
            let mut children = self.signatures[id];
            let arity = match head {
                | Constructor::Atom(_) => 0,
                | Constructor::Binder(..) => 1,
                | Constructor::Binary(_) => 2,
            };
            for child in &mut children[..arity] {
                *child = self.find(*child);
            }
            // A moved child makes the previous key unreachable forever.
            // Erase it immediately so the table stays bounded by the
            // original syntax size even after Θ(N log N) use-list moves.
            let previous = std::mem::replace(&mut self.signatures[id], children);
            if previous == children {
                continue;
            }
            let old = (head, previous);
            if self.memo.get(&old) == Some(&node) {
                self.memo.remove(&old);
            }
            let key = (head, children);
            if let Some(&existing) = self.memo.get(&key) {
                self.union(node, existing, Reason::Congruence, steps)?;
            } else {
                self.memo.insert(key, node);
            }
        }
        Ok(())
    }
}

struct Encoding<'a, 'work> {
    egraph: SlottedEGraph<'a>,
    next_atom: u32,
    atoms: HashMap<&'a Term, u32>,
    variables: HashMap<Scope, u32>,
    scoped_nodes: HashMap<(*const Term, Scope), u32>,
    free_bounds: HashMap<*const Term, usize>,
    scopes: HashMap<(Scope, Sort), Scope>,
    parents: Vec<Scope>,
    steps: &'work mut usize,
}

impl<'a> Encoding<'a, '_> {
    fn spend(
        &mut self,
        depth: usize,
    ) -> Check<usize> {
        *self.steps = self.steps.checked_sub(1).ok_or(CheckError::Budget)?;
        depth.checked_sub(1).ok_or(CheckError::Budget)
    }

    fn enter(
        &mut self,
        scope: Scope,
        sort: &Sort,
    ) -> Scope {
        let key = (scope, sort.clone());
        *self.scopes.entry(key).or_insert_with(|| {
            let next = self.parents.len();
            self.parents.push(scope);
            next
        })
    }

    fn fresh_atom(
        &mut self,
        term: &'a Term,
        open: bool,
    ) -> Check<u32> {
        let atom_id = self.next_atom;
        self.next_atom = self.next_atom.checked_add(1).ok_or(CheckError::Budget)?;
        self.egraph
            .intern(Constructor::Atom(atom_id), &[], term, open)
    }

    fn variable(
        &mut self,
        mut scope: Scope,
        term: &'a Term,
        index: u32,
        depth: usize,
    ) -> Check<u32> {
        for _ in 0..index {
            if scope == 0 {
                return Err(CheckError::Unbound);
            }
            self.spend(depth)?;
            scope = self.parents[scope];
        }
        if scope == 0 {
            return Err(CheckError::Unbound);
        }
        if let Some(&known) = self.variables.get(&scope) {
            return Ok(known);
        }
        let node = self.fresh_atom(term, true)?;
        self.variables.insert(scope, node);
        Ok(node)
    }

    fn required_scope(
        &mut self,
        term: &'a Term,
        depth: usize,
    ) -> Check<usize> {
        let depth = self.spend(depth)?;
        let key = std::ptr::from_ref(term);
        if let Some(&known) = self.free_bounds.get(&key) {
            return Ok(known);
        }
        let distance = match term.structure() {
            | Structure::Binary(_, a, b) => {
                self.required_scope(a, depth)?
                    .max(self.required_scope(b, depth)?)
            },
            | Structure::Binder(_, _, body) => self.required_scope(body, depth)?.saturating_sub(1),
            | Structure::Atom => {
                match term {
                    | Term::Bound(index) => {
                        (*index as usize).checked_add(1).ok_or(CheckError::Budget)?
                    },
                    | _ => 0,
                }
            },
        };
        self.free_bounds.insert(key, distance);
        Ok(distance)
    }

    fn encode(
        &mut self,
        term: &'a Term,
        scope: Scope,
        depth: usize,
    ) -> Check<u32> {
        let depth = self.spend(depth)?;
        let scope = if self.required_scope(term, depth)? == 0 {
            0
        } else {
            scope
        };
        let key = (std::ptr::from_ref(term), scope);
        if let Some(&known) = self.scoped_nodes.get(&key) {
            return Ok(known);
        }
        let node = match term.structure() {
            | Structure::Binary(head, a, b) => {
                let a = self.encode(a, scope, depth)?;
                let b = self.encode(b, scope, depth)?;
                self.egraph
                    .intern(Constructor::Binary(head), &[a, b], term, scope != 0)?
            },
            | Structure::Binder(head, sort, body) => {
                let inside = self.enter(scope, sort);
                let body = self.encode(body, inside, depth)?;
                self.egraph
                    .intern(Constructor::Binder(head, inside), &[body], term, scope != 0)?
            },
            | Structure::Atom => {
                if let Term::Bound(index) = term {
                    self.variable(scope, term, *index, depth)?
                } else if let Some(&known) = self.atoms.get(term) {
                    known
                } else {
                    let node = self.fresh_atom(term, false)?;
                    self.atoms.insert(term, node);
                    node
                }
            },
        };
        self.scoped_nodes.insert(key, node);
        Ok(node)
    }
}

/// Construct classes for typed roots and already justified equality edges.
/// No class membership is itself evidence for the proof verifier.
pub fn explain_classes<'a>(
    terms: &'a [Term],
    sorts: &[Sort],
    edges: &[(usize, usize)],
    steps: &mut usize,
    depth: usize,
) -> Check<Closure<'a>> {
    if terms.len() != sorts.len() {
        return Err(CheckError::Rule);
    }
    let mut encoding = Encoding {
        egraph: SlottedEGraph::default(),
        next_atom: 0,
        atoms: HashMap::new(),
        variables: HashMap::new(),
        scoped_nodes: HashMap::new(),
        free_bounds: HashMap::new(),
        scopes: HashMap::new(),
        parents: vec![0],
        steps,
    };
    let nodes = terms
        .iter()
        .map(|term| encoding.encode(term, 0, depth))
        .collect::<Check<Vec<_>>>()?;
    let mut redundant = false;
    for (index, &(a, b)) in edges.iter().enumerate() {
        encoding.spend(depth)?;
        let (Some(left), Some(right)) = (sorts.get(a), sorts.get(b)) else {
            return Err(CheckError::Rule);
        };
        if left != right {
            return Err(CheckError::Type);
        }
        let joined =
            encoding
                .egraph
                .union(nodes[a], nodes[b], Reason::Input(index), encoding.steps)?;
        redundant |= !joined && nodes[a] != nodes[b];
    }
    let mut graph = encoding.egraph;
    let routes = if redundant {
        Routes::build(&nodes, edges)
    } else {
        Routes::default()
    };
    graph.rebuild(encoding.steps)?;
    let classes = nodes.iter().map(|&id| graph.find(id)).collect();
    Ok(Closure {
        classes,
        roots: nodes,
        ancestors: graph.forest.orient(),
        routes,
        syntax: graph.syntax,
    })
}

#[cfg(test)]
fn equivalence_classes(
    terms: &[Term],
    sorts: &[Sort],
    edges: &[(usize, usize)],
    steps: &mut usize,
    depth: usize,
) -> Check<Vec<u32>> {
    Ok(explain_classes(terms, sorts, edges, steps, depth)?.classes)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn closed_subterms_weaken_into_binders_but_the_two_bound_positions_stay_distinct() {
        let value = Sort::base("A");
        let unary = Sort::arrow(value.clone(), value.clone());
        let binary = Sort::arrow(value.clone(), unary.clone());
        let identity = Term::lambda(value.clone(), Term::Bound(0));
        let named = Term::constant("identity");
        let lifted = |body| Term::lambda(value.clone(), Term::constant("eval").apply(body));
        let pair = |index| {
            Term::lambda(
                value.clone(),
                Term::lambda(value.clone(), Term::Bound(index)),
            )
        };
        let terms = [
            identity.clone(),
            named.clone(),
            lifted(identity),
            lifted(named),
            pair(0),
            pair(1),
            pair(0),
        ];
        let sorts = [
            unary.clone(),
            unary.clone(),
            unary.clone(),
            unary,
            binary.clone(),
            binary.clone(),
            binary,
        ];
        let classes = equivalence_classes(&terms, &sorts, &[(0, 1)], &mut 2048, 24).unwrap();
        assert_eq!(classes[2], classes[3]);
        assert_eq!(classes[4], classes[6]);
        assert_ne!(classes[4], classes[5]);
    }

    #[test]
    fn redundant_edges_shorten_both_sides_of_a_congruence_bridge() {
        let mut terms: Vec<_> = (0..8).map(Term::Parameter).collect();
        let f = Term::Parameter(8);
        terms[3] = f.clone().apply(terms[6].clone());
        terms[4] = f.apply(terms[7].clone());
        let edges = [
            (0, 1),
            (1, 2),
            (2, 3),
            (4, 5),
            (5, 6),
            (6, 7),
            (0, 3),
            (4, 6),
        ];
        let graph = explain_classes(
            &terms,
            &vec![Sort::Real; terms.len()],
            &edges,
            &mut 2048,
            24,
        )
        .unwrap();
        let path = |steps: &mut usize| graph.path(graph.roots[0], graph.roots[6], steps).unwrap();
        let route = path(&mut 512);
        assert_eq!(route.len(), 3);
        assert!(matches!(route[0].reason, Reason::Input(6)));
        assert!(matches!(route[1].reason, Reason::Congruence));
        assert!(matches!(route[2].reason, Reason::Input(7)));
        let mut tight = 6;
        assert_eq!(path(&mut tight).len(), 6);
        assert_eq!(tight, 0);
    }

    #[test]
    fn direct_inputs_improve_single_links_and_fit_a_tight_budget() {
        let terms: Vec<_> = (0..5).map(Term::Parameter).collect();
        let edges = [(1, 0), (0, 1), (0, 1), (1, 2), (2, 0), (3, 4)];
        let graph =
            explain_classes(&terms, &vec![Sort::Real; terms.len()], &edges, &mut 512, 16).unwrap();
        // Prefer the first forward evidence over the reversed forest link.
        let path = graph.path(graph.roots[0], graph.roots[1], &mut 2).unwrap();
        assert_eq!(path.len(), 1);
        assert!(matches!(path[0].reason, Reason::Input(1)));
        // A reversed shortcut still beats a two-step derivation. One extra
        // step is enough even though scanning the whole graph would fail.
        let mut budget = 3;
        let path = graph
            .path(graph.roots[0], graph.roots[2], &mut budget)
            .unwrap();
        assert_eq!(budget, 0);
        assert_eq!(path.len(), 1);
        assert!(matches!(path[0].reason, Reason::Input(4)));
        assert_eq!((path[0].from, path[0].to), (graph.roots[0], graph.roots[2]));
    }

    #[test]
    fn equal_length_explanations_prefer_fewer_symmetry_steps() {
        let terms: Vec<_> = (0..4).map(Term::Parameter).collect();
        let edges = [(1, 0), (3, 1), (0, 2), (2, 3)];
        let graph =
            explain_classes(&terms, &vec![Sort::Real; terms.len()], &edges, &mut 512, 16).unwrap();
        let path = graph
            .path(graph.roots[0], graph.roots[3], &mut 512)
            .unwrap();
        assert_eq!(path.len(), 2);
        assert!(matches!(path[0].reason, Reason::Input(2)));
        assert!(matches!(path[1].reason, Reason::Input(3)));
    }

    #[test]
    fn graph_edges_reject_different_root_sorts_and_unscoped_bound_indices() {
        let mixed = [Term::Truth, Term::constant("a")];
        let sorts = [Sort::Prop, Sort::base("A")];
        assert_eq!(
            equivalence_classes(&mixed, &sorts, &[(0, 1)], &mut 512, 16),
            Err(CheckError::Type)
        );
        assert_eq!(
            equivalence_classes(&[Term::Bound(0)], &[Sort::Prop], &[], &mut 512, 16),
            Err(CheckError::Unbound)
        );
        let all = Term::forall(Sort::Prop, Term::Bound(0));
        let some = Term::exists(Sort::Prop, Term::Bound(0));
        let classes =
            equivalence_classes(&[all, some], &[Sort::Prop, Sort::Prop], &[], &mut 512, 16)
                .unwrap();
        assert_ne!(classes[0], classes[1]);
    }
}
