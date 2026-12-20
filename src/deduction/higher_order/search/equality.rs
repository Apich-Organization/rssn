//! Structural equality candidates and independently replayable congruence.

mod exchange;
mod explanation;

use crate::graph::higher_order::Closure;
use std::collections::HashMap;
use std::collections::HashSet;
use std::sync::Arc;

use super::super::syntax::Binary;
use super::super::syntax::Binder;
use super::super::syntax::Check;
use super::super::syntax::Sort;
use super::super::syntax::Structure;
use super::super::syntax::Term;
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

/// Endpoint identity is structural after normalization. Keep the original
/// positions of the goal and facts for transport, even for duplicates.
struct Endpoints {
    nodes: Vec<Term>,
    edges: Vec<Edge>,
    indices: HashMap<Term, usize>,
    pairs: HashSet<(usize, usize)>,
}

impl Endpoints {
    fn new(nodes: Vec<Term>) -> Self {
        let mut indices = HashMap::new();
        for (index, node) in nodes.iter().enumerate() {
            indices.entry(node.clone()).or_insert(index);
        }
        Self {
            nodes,
            indices,
            edges: Vec::new(),
            pairs: HashSet::new(),
        }
    }

    fn intern(
        &mut self,
        term: &Term,
    ) -> usize {
        if let Some(&known) = self.indices.get(term) {
            return known;
        }
        let index = self.nodes.len();
        self.indices.insert(term.clone(), index);
        self.nodes.push(term.clone());
        index
    }
}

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
        let endpoints = self.fact_edges(facts, nodes, depth)?;
        let edges = &endpoints.edges;
        if edges.is_empty() {
            return Ok(None);
        }
        let closure = self.classes(&endpoints.nodes, edges, depth)?;
        let classes = &closure.classes;
        for (index, fact) in facts.iter().enumerate() {
            if classes[0] != classes[index + 1] {
                continue;
            }
            let equality =
                if let Some(proof) = self.explain(&closure, edges, index + 1, 0, depth)? {
                    proof
                } else {
                    let equality = fact.term.clone().equal(goal.clone());
                    let Some(proof) = self.branch(|search| search.prove(&equality, depth))? else {
                        continue;
                    };
                    proof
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
        let mut endpoints = self.fact_edges(facts, vec![start.clone(), goal.clone()], depth)?;
        if let Some(proof) = self.guided_path(&endpoints.nodes, &endpoints.edges, depth)? {
            return Ok(Some(proof));
        }
        if let Some(proof) = self.branch(|search| search.structural_equality(start, goal, depth))? {
            return Ok(Some(proof));
        }
        let original = endpoints.edges.len();
        let mut explored = 0;
        while explored < endpoints.nodes.len().min(MAX_FACTS) {
            let endpoint = endpoints.nodes[explored].clone();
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
                    self.add_edge(&mut endpoints, &left, &right, &candidate.evidence, depth)?;
                }
            }
        }
        self.truncated |= explored < endpoints.nodes.len();
        if endpoints.edges.len() == original {
            return Ok(None);
        }
        self.guided_path(&endpoints.nodes, &endpoints.edges, depth)
    }

    fn fact_edges(
        &mut self,
        facts: &[Fact],
        nodes: Vec<Term>,
        depth: usize,
    ) -> Check<Endpoints> {
        let mut endpoints = Endpoints::new(nodes);
        for fact in facts {
            if let Term::Equal(left, right) = &fact.term {
                self.add_edge(&mut endpoints, left, right, &fact.evidence, depth)?;
            }
        }
        Ok(endpoints)
    }

    fn classes<'a>(
        &mut self,
        nodes: &'a [Term],
        edges: &[Edge],
        depth: usize,
    ) -> Check<Closure<'a>> {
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
        edges: &[Edge],
        depth: usize,
    ) -> Attempt {
        if edges.is_empty() {
            return Ok(None);
        }
        let closure = self.classes(nodes, edges, depth)?;
        let classes = &closure.classes;
        if classes[0] == classes[1] {
            return self.explain(&closure, edges, 0, 1, depth);
        }
        // Try exactly one missing bridge between the two components. Every
        // internal link already has an explanation. The endpoint pair itself
        // is the caller's structural search, so it need not be retried here.
        for (a, &class) in classes.iter().enumerate() {
            if class != classes[0] {
                continue;
            }
            for (b, &other) in classes.iter().enumerate() {
                if other != classes[1] || (a == 0 && b == 1) {
                    continue;
                }
                self.kernel.work.spend(depth)?;
                let Some(mut middle) =
                    self.branch(|search| search.structural_equality(&nodes[a], &nodes[b], depth))?
                else {
                    continue;
                };
                if a != 0 {
                    let Some(prefix) = self.explain(&closure, edges, 0, a, depth)? else {
                        continue;
                    };
                    middle = Arc::new(Certificate::Transitivity(prefix, middle));
                }
                if b != 1 {
                    let Some(suffix) = self.explain(&closure, edges, b, 1, depth)? else {
                        continue;
                    };
                    middle = Arc::new(Certificate::Transitivity(middle, suffix));
                }
                return Ok(Some(middle));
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
        Ok(Some(lift_binary(
            head,
            left,
            [b, c],
            [a_sort, b_sort],
            [first, second],
        )))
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
        Ok(Some(lift_binder(head, sort, left, equality)))
    }

    fn add_edge(
        &mut self,
        endpoints: &mut Endpoints,
        left: &Term,
        right: &Term,
        proof: &Proof,
        depth: usize,
    ) -> Check<()> {
        self.kernel.work.spend(depth)?;
        let fresh = usize::from(!endpoints.indices.contains_key(left))
            + usize::from(!endpoints.indices.contains_key(right) && right != left);
        if endpoints.nodes.len().saturating_add(fresh) > MAX_EQUALITY_TERMS
            || endpoints.edges.len() >= MAX_EQUALITY_TERMS
        {
            self.truncated = true;
            return Ok(());
        }
        let a = endpoints.intern(left);
        let b = endpoints.intern(right);
        if a != b && endpoints.pairs.insert((a.min(b), a.max(b))) {
            endpoints.edges.push((a, b, Arc::clone(proof)));
        }
        Ok(())
    }
}

fn lift_binary(
    head: Binary,
    left: &Term,
    [b, c]: [&Term; 2],
    [a_sort, b_sort]: [Sort; 2],
    [first, second]: [Proof; 2],
) -> Proof {
    if head == Binary::Apply {
        return Arc::new(Certificate::Congruence(first, second));
    }
    let motive = |sort, body| Term::lambda(sort, left.clone().equal(body));
    let first = Arc::new(Certificate::Substitute {
        equality: first,
        motive: motive(a_sort, head.build(Term::Bound(0), b.clone())),
        evidence: Arc::new(Certificate::Reflexivity(left.clone())),
    });
    Arc::new(Certificate::Substitute {
        equality: second,
        motive: motive(b_sort, head.build(c.clone(), Term::Bound(0))),
        evidence: first,
    })
}

fn lift_binder(
    head: Binder,
    sort: &Sort,
    left: &Term,
    equality: Proof,
) -> Proof {
    if head == Binder::Lambda {
        return equality;
    }
    // The extra binder is the predicate being replaced. Inside the
    // quantifier its index is 1, and the bound argument has index 0.
    let quantified = head.build(sort.clone(), Term::Bound(1).apply(Term::Bound(0)));
    Arc::new(Certificate::Substitute {
        equality,
        motive: Term::lambda(
            Sort::arrow(sort.clone(), Sort::Prop),
            left.clone().equal(quantified),
        ),
        evidence: Arc::new(Certificate::Reflexivity(left.clone())),
    })
}
