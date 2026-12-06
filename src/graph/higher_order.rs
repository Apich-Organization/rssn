//! Slotted e-class hints for the independently replayed typed proof search.
//!
//! Uses a lightweight slotted congruence closure directly over typed binder
//! frames without allocating a full throwaway [`super::Graph`].

use std::collections::HashMap;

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

#[derive(Default)]
struct SlottedEGraph {
    parents: Vec<u32>,
    nodes: Vec<(Constructor, Vec<u32>)>,
    memo: HashMap<(Constructor, Vec<u32>), u32>,
    uses: Vec<Vec<u32>>,
    pending: Vec<u32>,
}

impl SlottedEGraph {
    fn find(
        &self,
        mut id: u32,
    ) -> u32 {
        while self.parents[id as usize] != id {
            id = self.parents[id as usize];
        }
        id
    }

    fn find_compress(
        &mut self,
        id: u32,
    ) -> u32 {
        let root = self.find(id);
        let mut cur = id;
        while cur != root {
            let next = self.parents[cur as usize];
            self.parents[cur as usize] = root;
            cur = next;
        }
        root
    }

    fn intern(
        &mut self,
        head: Constructor,
        children: &[u32],
    ) -> Check<u32> {
        let canon: Vec<u32> = children.iter().map(|&c| self.find(c)).collect();
        let key = (head, canon);
        if let Some(&existing) = self.memo.get(&key) {
            return Ok(self.find(existing));
        }
        let id = u32::try_from(self.parents.len()).map_err(|_| CheckError::Budget)?;
        self.parents.push(id);
        self.uses.push(Vec::new());
        for &c in &key.1 {
            self.uses[c as usize].push(id);
        }
        self.nodes.push((head, key.1.clone()));
        self.memo.insert(key, id);
        Ok(id)
    }

    fn union(
        &mut self,
        a: u32,
        b: u32,
    ) {
        let ra = self.find_compress(a);
        let rb = self.find_compress(b);
        if ra == rb {
            return;
        }
        let (keep, drop) = if ra < rb {
            (ra, rb)
        } else {
            (rb, ra)
        };
        self.parents[drop as usize] = keep;
        let dropped_uses = std::mem::take(&mut self.uses[drop as usize]);
        self.uses[keep as usize].extend(dropped_uses);
        self.pending.push(keep);
    }

    fn rebuild(&mut self) {
        while let Some(class) = self.pending.pop() {
            let root = self.find_compress(class);
            let parents = std::mem::take(&mut self.uses[root as usize]);
            let mut merged_uses = Vec::new();
            for p in parents {
                let head = self.nodes[p as usize].0;
                let raw_children = self.nodes[p as usize].1.clone();
                let canon: Vec<u32> = raw_children
                    .iter()
                    .map(|&c| self.find_compress(c))
                    .collect();
                let key = (head, canon);
                if let Some(&existing) = self.memo.get(&key) {
                    self.union(p, existing);
                } else {
                    self.memo.insert(key, p);
                }
                merged_uses.push(p);
            }
            self.uses[root as usize].extend(merged_uses);
        }
    }
}

struct Encoding<'a> {
    egraph: SlottedEGraph,
    next_atom: u32,
    atoms: HashMap<&'a Term, u32>,
    variables: HashMap<Scope, u32>,
    scoped_nodes: HashMap<(*const Term, Scope), u32>,
    free_bounds: HashMap<*const Term, usize>,
    scopes: HashMap<(Scope, Sort), Scope>,
    parents: Vec<Scope>,
    steps: &'a mut usize,
}

impl<'a> Encoding<'a> {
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

    fn fresh_atom(&mut self) -> Check<u32> {
        let atom_id = self.next_atom;
        self.next_atom = self.next_atom.checked_add(1).ok_or(CheckError::Budget)?;
        self.egraph.intern(Constructor::Atom(atom_id), &[])
    }

    fn variable(
        &mut self,
        mut scope: Scope,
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
        let node = self.fresh_atom()?;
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
                self.egraph.intern(Constructor::Binary(head), &[a, b])?
            },
            | Structure::Binder(head, sort, body) => {
                let inside = self.enter(scope, sort);
                let body = self.encode(body, inside, depth)?;
                self.egraph
                    .intern(Constructor::Binder(head, inside), &[body])?
            },
            | Structure::Atom => {
                if let Term::Bound(index) = term {
                    self.variable(scope, *index, depth)?
                } else if let Some(&known) = self.atoms.get(term) {
                    known
                } else {
                    let node = self.fresh_atom()?;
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
pub(crate) fn equivalence_classes(
    terms: &[Term],
    sorts: &[Sort],
    edges: &[(usize, usize)],
    steps: &mut usize,
    depth: usize,
) -> Check<Vec<u32>> {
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
    for &(a, b) in edges {
        encoding.spend(depth)?;
        let (Some(left), Some(right)) = (sorts.get(a), sorts.get(b)) else {
            return Err(CheckError::Rule);
        };
        if left != right {
            return Err(CheckError::Type);
        }
        encoding.egraph.union(nodes[a], nodes[b]);
    }
    encoding.egraph.rebuild();
    let mut classes = HashMap::new();
    nodes
        .iter()
        .map(|&node| {
            let next = u32::try_from(classes.len()).map_err(|_| CheckError::Budget)?;
            Ok(*classes.entry(encoding.egraph.find(node)).or_insert(next))
        })
        .collect()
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
