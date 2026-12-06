//! Structural equality candidates and independently replayable congruence.

use std::collections::VecDeque;
use std::sync::Arc;

use super::super::syntax::Binary;
use super::super::syntax::Binder;
use super::super::syntax::Check;
use super::super::syntax::CheckError;
use super::super::syntax::Sort;
use super::super::syntax::Structure;
use super::super::syntax::Term;
use super::super::terms::compare;
use super::super::terms::convertible;
use super::super::verifier::Certificate;
use super::Application;
use super::Attempt;
use super::Fact;
use super::MAX_FACTS;
use super::MAX_REUSABLE_FACTS;
use super::Proof;
use super::Search;
use super::attempt;

const MAX_EQUALITY_TERMS: usize = 128;

type Edge = (usize, usize, Proof);

impl Search<'_> {
    pub(super) fn transport_equivalent_fact(
        &mut self,
        goal: &Term,
        facts: &[Fact],
        depth: usize,
    ) -> Attempt {
        if !facts
            .iter()
            .any(|fact| matches!(fact.term, Term::Equal(..)))
        {
            return Ok(None);
        }
        let mut nodes = vec![goal.clone()];
        nodes.extend(facts.iter().map(|fact| fact.term.clone()));
        let mut edges = Vec::new();
        self.add_fact_edges(facts, &mut nodes, &mut edges, depth)?;
        if edges.is_empty() {
            return Ok(None);
        }
        let classes = self.classes(&nodes, &edges, depth)?;
        for (index, fact) in facts.iter().enumerate() {
            if classes[0] != classes[index + 1] {
                continue;
            }
            let equality = fact.term.clone().equal(goal.clone());
            let Some(equality) = self.branch(|search| search.prove(&equality, depth))? else {
                continue;
            };
            let proof = Arc::new(Certificate::Substitute {
                equality,
                motive: Term::lambda(Sort::Prop, Term::Bound(0)),
                evidence: Arc::clone(&fact.evidence),
            });
            let Some(inferred) = attempt(self.kernel.infer(&proof, depth))? else {
                continue;
            };
            if attempt(convertible(&inferred, goal, &mut self.kernel.work, depth))?.is_none() {
                continue;
            }
            if self.reusable.len() < MAX_REUSABLE_FACTS {
                self.reusable.push(Fact {
                    term: goal.clone(),
                    evidence: Arc::clone(&proof),
                });
            }
            return Ok(Some(proof));
        }
        Ok(None)
    }

    pub(super) fn equality_chain(
        &mut self,
        start: &Term,
        goal: &Term,
        facts: &[Fact],
        applications: &[Application],
        depth: usize,
    ) -> Attempt {
        let mut nodes = vec![start.clone(), goal.clone()];
        let mut edges = Vec::new();
        self.add_fact_edges(facts, &mut nodes, &mut edges, depth)?;
        if let Some(proof) = self.guided_path(&nodes, &mut edges, depth)? {
            return Ok(Some(proof));
        }
        if let Some(proof) = self.branch(|search| search.structural_equality(start, goal, depth))? {
            return Ok(Some(proof));
        }
        let mut explored = 0;
        while explored < nodes.len().min(MAX_FACTS) {
            let endpoint = nodes[explored].clone();
            explored += 1;
            for plan in applications {
                let Term::Equal(left, right) = &plan.conclusion else {
                    continue;
                };
                for side in [left, right] {
                    let Some(candidate) =
                        self.match_application(plan, side, &endpoint, facts, depth)?
                    else {
                        continue;
                    };
                    let Term::Equal(left, right) = candidate.term else {
                        continue;
                    };
                    self.add_edge(
                        &mut nodes,
                        &mut edges,
                        &left,
                        &right,
                        &candidate.evidence,
                        depth,
                    )?;
                }
            }
        }
        self.truncated |= explored < nodes.len();
        self.guided_path(&nodes, &mut edges, depth)
    }

    fn add_fact_edges(
        &mut self,
        facts: &[Fact],
        nodes: &mut Vec<Term>,
        edges: &mut Vec<Edge>,
        depth: usize,
    ) -> Check<()> {
        for fact in facts {
            if let Term::Equal(left, right) = &fact.term {
                self.add_edge(nodes, edges, left, right, &fact.evidence, depth)?;
            }
        }
        Ok(())
    }

    fn classes(
        &mut self,
        nodes: &[Term],
        edges: &[Edge],
        depth: usize,
    ) -> Check<Vec<u32>> {
        let sorts = nodes
            .iter()
            .map(|term| self.kernel.types.of(term, &mut self.kernel.work, depth))
            .collect::<Check<Vec<_>>>()?;
        let pairs = edges.iter().map(|(a, b, _)| (*a, *b)).collect::<Vec<_>>();
        (self.hint)(nodes, &sorts, &pairs, &mut self.kernel.work.steps, depth)
    }

    fn guided_path(
        &mut self,
        nodes: &[Term],
        edges: &mut Vec<Edge>,
        depth: usize,
    ) -> Attempt {
        if edges.is_empty() {
            return Ok(None);
        }
        let classes = self.classes(nodes, edges, depth)?;
        let relevant = classes
            .iter()
            .enumerate()
            .filter_map(|(index, class)| {
                (*class == classes[0] || *class == classes[1]).then_some(index)
            })
            .collect::<Vec<_>>();
        if classes[0] == classes[1] {
            if let Some(proof) = self.compose_path(edges, &relevant, depth)? {
                return Ok(Some(proof));
            }
        } else if relevant.len() == 2 {
            return Ok(None);
        }
        // A class proposes edges. Each edge must be reconstructed from
        // ordinary typed rules before it can enter the certificate path. Try
        // near the two endpoints even if a needed edge (such as an arithmetic
        // equality under a binder) still has to be proved.
        for (index, &a) in relevant.iter().enumerate() {
            for &b in relevant.iter().skip(index.saturating_add(1)) {
                self.kernel.work.spend(depth)?;
                if edges.len() >= MAX_EQUALITY_TERMS {
                    self.truncated = true;
                    return Ok(None);
                }
                if edges.iter().any(|(left, right, _)| {
                    (*left == a && *right == b) || (*left == b && *right == a)
                }) {
                    continue;
                }
                if let Some(proof) =
                    self.branch(|search| search.structural_equality(&nodes[a], &nodes[b], depth))?
                {
                    edges.push((a, b, proof));
                    if let Some(proof) = self.compose_path(edges, &relevant, depth)? {
                        return Ok(Some(proof));
                    }
                }
            }
        }
        Ok(None)
    }

    fn structural_equality(
        &mut self,
        left: &Term,
        right: &Term,
        depth: usize,
    ) -> Attempt {
        match (left.structure(), right.structure()) {
            | (Structure::Binary(head, a, b), Structure::Binary(other, c, d)) if head == other => {
                self.binary_congruence(head, left, [(a, c), (b, d)], depth)
            },
            | (Structure::Binder(head, sort, a), Structure::Binder(other, domain, b))
                if head == other && sort == domain =>
            {
                if head == Binder::Lambda {
                    return self.extensional(left, right, depth);
                }
                self.quantifier_congruence(head, sort, left, (a, b), depth)
            },
            | _ => Ok(None),
        }
    }

    fn binary_congruence(
        &mut self,
        head: Binary,
        left: &Term,
        [(a, c), (b, d)]: [(&Term, &Term); 2],
        depth: usize,
    ) -> Attempt {
        let a_sort = self.kernel.types.of(a, &mut self.kernel.work, depth)?;
        let b_sort = self.kernel.types.of(b, &mut self.kernel.work, depth)?;
        if a_sort != self.kernel.types.of(c, &mut self.kernel.work, depth)?
            || b_sort != self.kernel.types.of(d, &mut self.kernel.work, depth)?
        {
            return Ok(None);
        }
        let Some(first) = self.prove(&a.clone().equal(c.clone()), depth)? else {
            return Ok(None);
        };
        let Some(second) = self.prove(&b.clone().equal(d.clone()), depth)? else {
            return Ok(None);
        };
        if head == Binary::Apply {
            return Ok(Some(Arc::new(Certificate::Congruence(first, second))));
        }
        let motive = |sort, body| Term::lambda(sort, left.clone().equal(body));
        let first = Arc::new(Certificate::Substitute {
            equality: first,
            motive: motive(a_sort, head.build(Term::Bound(0), b.clone())),
            evidence: Arc::new(Certificate::Reflexivity(left.clone())),
        });
        Ok(Some(Arc::new(Certificate::Substitute {
            equality: second,
            motive: motive(b_sort, head.build(c.clone(), Term::Bound(0))),
            evidence: first,
        })))
    }

    fn quantifier_congruence(
        &mut self,
        head: Binder,
        sort: &Sort,
        left: &Term,
        (a, b): (&Term, &Term),
        depth: usize,
    ) -> Attempt {
        let a = Term::lambda(sort.clone(), a.clone());
        let b = Term::lambda(sort.clone(), b.clone());
        let Some(equality) = self.extensional(&a, &b, depth)? else {
            return Ok(None);
        };
        // The extra binder is the predicate being replaced. Inside the
        // quantifier its index is 1, and the bound argument has index 0.
        let quantified = head.build(sort.clone(), Term::Bound(1).apply(Term::Bound(0)));
        Ok(Some(Arc::new(Certificate::Substitute {
            equality,
            motive: Term::lambda(
                Sort::arrow(sort.clone(), Sort::Prop),
                left.clone().equal(quantified),
            ),
            evidence: Arc::new(Certificate::Reflexivity(left.clone())),
        })))
    }

    fn add_edge(
        &mut self,
        nodes: &mut Vec<Term>,
        edges: &mut Vec<Edge>,
        left: &Term,
        right: &Term,
        proof: &Proof,
        depth: usize,
    ) -> Check<()> {
        if nodes.len().saturating_add(2) > MAX_EQUALITY_TERMS || edges.len() >= MAX_EQUALITY_TERMS {
            self.truncated = true;
            return Ok(());
        }
        let a = self.node(nodes, left, depth)?;
        let b = self.node(nodes, right, depth)?;
        if a != b
            && !edges
                .iter()
                .any(|(x, y, _)| (*x == a && *y == b) || (*x == b && *y == a))
        {
            edges.push((a, b, Arc::clone(proof)));
        }
        Ok(())
    }

    fn node(
        &mut self,
        nodes: &mut Vec<Term>,
        term: &Term,
        depth: usize,
    ) -> Check<usize> {
        for (index, candidate) in nodes.iter().enumerate() {
            if attempt(compare(candidate, term, &mut self.kernel.work, depth))?.is_some() {
                return Ok(index);
            }
        }
        let next = nodes.len();
        nodes.push(term.clone());
        Ok(next)
    }

    fn compose_path(
        &mut self,
        edges: &[Edge],
        relevant: &[usize],
        depth: usize,
    ) -> Attempt {
        let mut queue = VecDeque::from([(0, None)]);
        let mut seen = [false; MAX_EQUALITY_TERMS];
        seen[0] = true;
        while let Some((index, path)) = queue.pop_front() {
            for (a, b, proof) in edges {
                self.kernel.work.spend(depth)?;
                let (next, step) = if index == *a {
                    (*b, Arc::clone(proof))
                } else if index == *b {
                    (*a, Arc::new(Certificate::Symmetry(Arc::clone(proof))))
                } else {
                    continue;
                };
                let visited = seen.get_mut(next).ok_or(CheckError::Rule)?;
                if *visited || !relevant.contains(&next) {
                    continue;
                }
                let proof = match &path {
                    | Some(previous) => {
                        Arc::new(Certificate::Transitivity(Arc::clone(previous), step))
                    },
                    | None => step,
                };
                if next == 1 {
                    return Ok(Some(proof));
                }
                *visited = true;
                queue.push_back((next, Some(proof)));
            }
        }
        Ok(None)
    }
}
