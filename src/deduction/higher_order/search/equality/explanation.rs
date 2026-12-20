//! Compile a congruence forest into ordinary natural deduction.
//!
//! The forest is acyclic even with cyclic e-classes. At a congruence link
//! the child pairs were connected *before* that link was installed. Their
//! unique forest paths therefore use strictly earlier links. A path through
//! an open term can contain only congruences (input equalities are closed).
//! There we descend in lockstep in the actual opened syntax, preserving the
//! binder slots. Only closed pairs can be shared across those scopes.

use std::collections::HashMap;
use std::sync::Arc;

use super::super::super::syntax::CheckError;
use super::super::super::terms::open;
use super::Attempt;
use super::Certificate;
use super::Check;
use super::Closure;
use super::Edge;
use super::Proof;
use super::Search;
use super::Structure;
use super::Term;
use super::attempt;
use super::lift_binary;
use super::lift_binder;
use crate::graph::higher_order::Reason;

struct Explanation<'a, 'terms> {
    graph: &'a Closure<'terms>,
    edges: &'a [Edge],
    proved: HashMap<(u32, u32), Proof>,
}

impl Search<'_> {
    pub(in super::super) fn explain(
        &mut self,
        graph: &Closure<'_>,
        edges: &[Edge],
        start: usize,
        end: usize,
        depth: usize,
    ) -> Attempt {
        let mut plan = Explanation {
            graph,
            edges,
            proved: HashMap::new(),
        };
        let pair = [graph.roots[start], graph.roots[end]];
        attempt(plan.closed(self, pair, depth))
    }
}

impl Explanation<'_, '_> {
    fn closed(
        &mut self,
        search: &mut Search<'_>,
        [from, to]: [u32; 2],
        depth: usize,
    ) -> Check<Proof> {
        let depth = search.kernel.work.spend(depth)?;
        if let Some(known) = self.proved.get(&(from, to)) {
            return Ok(Arc::clone(known));
        }
        if let Some(known) = self.proved.get(&(to, from)) {
            return Ok(Arc::new(Certificate::Symmetry(Arc::clone(known))));
        }
        let graph = self.graph;
        if from == to {
            return Ok(Arc::new(Certificate::Reflexivity(
                graph.syntax[from as usize].term.clone(),
            )));
        }
        let path = graph.path(from, to, &mut search.kernel.work.steps)?;
        let mut parts = Vec::with_capacity(path.len());
        for link in path {
            let proof = match link.reason {
                | Reason::Input(index) => {
                    let (left, right, proof) = &self.edges[index];
                    if graph.roots[*left] == link.from && graph.roots[*right] == link.to {
                        Arc::clone(proof)
                    } else if graph.roots[*left] == link.to && graph.roots[*right] == link.from {
                        Arc::new(Certificate::Symmetry(Arc::clone(proof)))
                    } else {
                        return Err(CheckError::Rule);
                    }
                },
                | Reason::Congruence => {
                    let ids = [link.from, link.to];
                    let terms = ids.map(|id| graph.syntax[id as usize].term);
                    self.congruent(search, ids, terms, depth)?
                },
            };
            parts.push(proof);
        }
        let proof = balanced(&parts)?;
        self.proved.insert((from, to), Arc::clone(&proof));
        Ok(proof)
    }

    fn child(
        &mut self,
        search: &mut Search<'_>,
        ids: [u32; 2],
        terms: [&Term; 2],
        depth: usize,
    ) -> Check<Proof> {
        if ids[0] == ids[1] {
            return Ok(Arc::new(Certificate::Reflexivity(terms[0].clone())));
        }
        match ids.map(|id| self.graph.syntax[id as usize].open) {
            | [false, false] => self.closed(search, ids, depth),
            | [true, true] => self.congruent(search, ids, terms, depth),
            | _ => Err(CheckError::Rule),
        }
    }

    fn congruent(
        &mut self,
        search: &mut Search<'_>,
        ids: [u32; 2],
        [left, right]: [&Term; 2],
        depth: usize,
    ) -> Check<Proof> {
        let depth = search.kernel.work.spend(depth)?;
        let graph = self.graph;
        let children = |index: usize| ids.map(|id| graph.syntax[id as usize].children[index]);
        match (left.structure(), right.structure()) {
            | (Structure::Binary(head, a, b), Structure::Binary(other, c, d)) if head == other => {
                let first = self.child(search, children(0), [a, c], depth)?;
                let second = self.child(search, children(1), [b, d], depth)?;
                let kernel = &mut search.kernel;
                let sorts = [
                    kernel.types.of(a, &mut kernel.work, depth)?,
                    kernel.types.of(b, &mut kernel.work, depth)?,
                ];
                Ok(lift_binary(head, left, [b, c], sorts, [first, second]))
            },
            | (Structure::Binder(head, sort, a), Structure::Binder(other, domain, b))
                if head == other && sort == domain =>
            {
                let eigen = search.fresh_eigen()?;
                let x = Term::Eigen(eigen);
                let first = open(a, &x, &mut search.kernel.work, depth)?;
                let second = open(b, &x, &mut search.kernel.work, depth)?;
                let body = search
                    .under_eigen(eigen, sort.clone(), |search| {
                        self.child(search, children(0), [&first, &second], depth)
                            .map(Some)
                    })?
                    .ok_or(CheckError::Rule)?;
                let equality = Arc::new(Certificate::Extensionality {
                    left: Term::lambda(sort.clone(), a.clone()),
                    right: Term::lambda(sort.clone(), b.clone()),
                    eigen,
                    body,
                });
                Ok(lift_binder(head, sort, left, equality))
            },
            | _ => Err(CheckError::Rule),
        }
    }
}

/// A k-link path adds ceil(log2 k) transitivity levels to the certificate.
fn balanced(parts: &[Proof]) -> Check<Proof> {
    match parts {
        | [] => Err(CheckError::Rule),
        | [only] => Ok(Arc::clone(only)),
        | _ => {
            let (left, right) = parts.split_at(parts.len() / 2);
            Ok(Arc::new(Certificate::Transitivity(
                balanced(left)?,
                balanced(right)?,
            )))
        },
    }
}
