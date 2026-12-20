//! Proof-producing equality exchange between slotted congruence and order.
//!
//! Abstract each distinct real application tᵢ as a fresh rigid uᵢ. Prove
//!   ∀u. C₁(u) → … → Cₙ(u) → G(u)
//! by ordered arithmetic, instantiate at the original tᵢ, then discharge
//! every Cⱼ(t) by its source proof or a compiled congruence path. No new
//! checker rules, equality axioms or names in the real context are needed.
//!
//! In the opposite direction only ask for equalities between real arguments
//! of already equivalent heads. A successful answer merges two distinct
//! classes. Each round sees only proofs from earlier rounds, so the resulting
//! certificate DAG stays acyclic even for cyclic equations such as f(x)=x.

use std::collections::BTreeSet;
use std::collections::HashMap;
use std::collections::HashSet;
use std::sync::Arc;

use super::super::super::real;
use super::super::super::syntax::CheckError;
use super::super::super::terms::Types;
use super::super::super::terms::Work;
use super::Attempt;
use super::Certificate;
use super::Check;
use super::Closure;
use super::Endpoints;
use super::Fact;
use super::MAX_EQUALITY_TERMS;
use super::Proof;
use super::Search;
use super::Sort;
use super::Structure;
use super::Term;
use crate::deduction::PremiseOrigin;

#[derive(Clone, Copy)]
struct Call {
    head: usize,
    argument: usize,
    value: usize,
    real_argument: bool,
}

#[derive(Default)]
struct Interface {
    calls: Vec<Call>,
    seen: HashSet<usize>,
    // Distinct syntax stays distinct, even if a graph suggests equality.
    // The ordering of eigenvariables follows the source traversal.
    variables: HashMap<Term, u32>,
    witnesses: Vec<(u32, Term)>,
}

#[derive(Clone)]
enum Source {
    Fact(Proof),
    Path(usize, usize),
}

struct Abstract {
    term: Term,
    variables: BTreeSet<u32>,
}

struct Cut {
    formula: Abstract,
    source: Source,
}

impl Interface {
    // The caller has already normalized the sequent. Never move a subterm
    // out of a binder: the binder can occur inside an opaque argument but
    // its body is not itself a closed endpoint in this scope.
    fn collect(
        &mut self,
        search: &mut Search<'_>,
        terms: &mut Endpoints,
        term: &Term,
        depth: usize,
    ) -> Check<()> {
        let depth = search.kernel.work.spend(depth)?;
        let Structure::Binary(_, left, right) = term.structure() else {
            return Ok(());
        };
        let application = if matches!(term, Term::Apply(..)) {
            let value = terms.intern(term);
            if !self.seen.insert(value) {
                return Ok(());
            }
            Some(value)
        } else {
            None
        };
        self.collect(search, terms, left, depth)?;
        self.collect(search, terms, right, depth)?;
        let Some(value) = application else {
            return Ok(());
        };
        let head = terms.intern(left);
        let argument = terms.intern(right);
        if terms.nodes.len() > MAX_EQUALITY_TERMS {
            return Err(CheckError::Budget);
        }
        let kernel = &mut search.kernel;
        let real_argument = kernel.types.of(right, &mut kernel.work, depth)? == Sort::Real;
        let real_value = kernel.types.of(term, &mut kernel.work, depth)? == Sort::Real;
        self.calls.push(Call {
            head,
            argument,
            value,
            real_argument,
        });
        if real_value {
            let eigen = search.fresh_eigen()?;
            self.variables.insert(term.clone(), eigen);
            self.witnesses.push((eigen, term.clone()));
        }
        Ok(())
    }

    fn abstract_term(
        &self,
        term: &Term,
        work: &mut Work,
        depth: usize,
    ) -> Check<Abstract> {
        fn visit(
            interface: &Interface,
            term: &Term,
            used: &mut BTreeSet<u32>,
            work: &mut Work,
            depth: usize,
        ) -> Check<Term> {
            let depth = work.spend(depth)?;
            match term {
                | Term::Apply(..) => {
                    let Some(&eigen) = interface.variables.get(term) else {
                        return Ok(term.clone());
                    };
                    used.insert(eigen);
                    Ok(Term::Eigen(eigen))
                },
                | Term::Equal(..)
                | Term::Less(..)
                | Term::LessEqual(..)
                | Term::AddReal(..)
                | Term::MultiplyReal(..) => {
                    term.map_children(|child, _| visit(interface, child, used, work, depth))
                },
                | _ => Ok(term.clone()),
            }
        }
        let mut variables = BTreeSet::new();
        let term = visit(self, term, &mut variables, work, depth)?;
        Ok(Abstract { term, variables })
    }

    fn cuts(
        &self,
        facts: &[Fact],
        endpoints: &Endpoints,
        graph: &Closure<'_>,
        work: &mut Work,
        depth: usize,
    ) -> Check<Vec<Cut>> {
        let mut cuts = Vec::new();
        for fact in facts {
            if !matches!(
                fact.term,
                Term::Equal(..) | Term::Less(..) | Term::LessEqual(..)
            ) {
                continue;
            }
            let formula = self.abstract_term(&fact.term, work, depth)?;
            if !formula.variables.is_empty() {
                cuts.push(Cut {
                    formula,
                    source: Source::Fact(Arc::clone(&fact.evidence)),
                });
            }
        }
        // A star spans each output class in linear space. Keep path
        // compilation lazy until the arithmetic support requests it.
        let mut roots = HashMap::new();
        let mut given = HashSet::new();
        for cut in &cuts {
            if let Term::Equal(a, b) = &cut.formula.term
                && let (Term::Eigen(a), Term::Eigen(b)) = (a.as_ref(), b.as_ref())
            {
                given.insert(((*a).min(*b), (*a).max(*b)));
            }
        }
        for call in &self.calls {
            let b = call.value;
            if !self.variables.contains_key(&endpoints.nodes[b]) {
                continue;
            }
            let a = *roots.entry(graph.classes[b]).or_insert(b);
            if a == b {
                continue;
            }
            let x = self.variables[&endpoints.nodes[a]];
            let y = self.variables[&endpoints.nodes[b]];
            if given.contains(&(x.min(y), x.max(y))) {
                continue;
            }
            let term = endpoints.nodes[a].clone().equal(endpoints.nodes[b].clone());
            cuts.push(Cut {
                formula: self.abstract_term(&term, work, depth)?,
                source: Source::Path(a, b),
            });
        }
        Ok(cuts)
    }

    fn arithmetic(
        &self,
        search: &mut Search<'_>,
        goal: &Term,
        cuts: &[Cut],
        endpoints: &Endpoints,
        graph: &Closure<'_>,
        depth: usize,
    ) -> Attempt {
        let kernel = &mut search.kernel;
        let goal = self.abstract_term(goal, &mut kernel.work, depth)?;
        let mut active: Vec<_> = cuts.iter().collect();
        let base = kernel.premises.len();
        // Removing a cut can renumber arithmetic premise positions. Produce
        // a fresh certificate after each strict support contraction.
        let (mut proof, variables) = loop {
            let mut variables = goal.variables.clone();
            let mut premises = kernel.premises.clone();
            for cut in &active {
                variables.extend(&cut.formula.variables);
                premises.push(cut.formula.term.clone());
            }
            let mut eigen = kernel.types.eigen.clone();
            eigen.extend(variables.iter().map(|&id| (id, Sort::Real)));
            let types = Types {
                theory: kernel.types.theory,
                parameters: kernel.types.parameters,
                eigen,
            };
            let Some((context, claim)) =
                real::project(&goal.term, &premises, &types, &mut kernel.work, depth)?
            else {
                return Ok(None);
            };
            let Some(evidence) = context.prove(&claim) else {
                return Ok(None);
            };
            let Some(support) = context.check_with_support(&claim, &evidence) else {
                return Ok(None);
            };
            let mut used = BTreeSet::new();
            for source in support.uses() {
                let PremiseOrigin::Lexical(index) = source.origin() else {
                    return Ok(None);
                };
                if let Some(position) = usize::try_from(index)
                    .ok()
                    .and_then(|i| i.checked_sub(base))
                {
                    used.insert(position);
                }
            }
            if used.last().is_some_and(|&index| index >= active.len()) {
                return Err(CheckError::Rule);
            }
            if used.len() == active.len() {
                break (
                    Arc::new(Certificate::OrderedReal {
                        conclusion: goal.term.clone(),
                        evidence,
                    }),
                    variables,
                );
            }
            active = active
                .into_iter()
                .enumerate()
                .filter_map(|(i, cut)| used.contains(&i).then_some(cut))
                .collect();
        };
        for cut in active.iter().rev() {
            proof = Arc::new(Certificate::ImpliesIntro(cut.formula.term.clone(), proof));
        }
        for &eigen in variables.iter().rev() {
            proof = Arc::new(Certificate::ForallIntro {
                sort: Sort::Real,
                eigen,
                body: proof,
            });
        }
        for (id, witness) in &self.witnesses {
            if variables.contains(id) {
                proof = Arc::new(Certificate::ForallElim(proof, witness.clone()));
            }
        }
        for cut in active {
            let evidence = match &cut.source {
                | Source::Fact(proof) => Arc::clone(proof),
                | Source::Path(a, b) => {
                    let Some(path) = search.explain(graph, &endpoints.edges, *a, *b, depth)? else {
                        return Ok(None);
                    };
                    path
                },
            };
            proof = Arc::new(Certificate::ImpliesElim(proof, evidence));
        }
        Ok(Some(proof))
    }
}

impl Search<'_> {
    pub(in super::super) fn exchange_real(
        &mut self,
        goal: &Term,
        facts: &[Fact],
        depth: usize,
    ) -> Attempt {
        if let Term::Equal(a, _) = goal
            && self.kernel.types.of(a, &mut self.kernel.work, depth)? != Sort::Real
        {
            return Ok(None);
        }
        let mut interface = Interface::default();
        let mut terms = Endpoints::new(Vec::new());
        interface.collect(self, &mut terms, goal, depth)?;
        for fact in facts {
            if matches!(
                fact.term,
                Term::Equal(..) | Term::Less(..) | Term::LessEqual(..)
            ) {
                interface.collect(self, &mut terms, &fact.term, depth)?;
            }
        }
        if interface.variables.is_empty() {
            return Ok(None);
        }
        for fact in facts {
            if let Term::Equal(a, b) = &fact.term {
                self.add_edge(&mut terms, a, b, &fact.evidence, depth)?;
            }
        }
        loop {
            let graph = self.classes(&terms.nodes, &terms.edges, depth)?;
            let cuts = interface.cuts(facts, &terms, &graph, &mut self.kernel.work, depth)?;
            if let Some(proof) = interface.arithmetic(self, goal, &cuts, &terms, &graph, depth)? {
                return Ok(Some(proof));
            }
            // Join by head class instead of crossing all real terms.
            // One candidate per unordered argument class pair per round.
            let mut heads: HashMap<u32, Vec<usize>> = HashMap::new();
            let mut tried = HashSet::new();
            let mut learned = Vec::new();
            for call in &interface.calls {
                if !call.real_argument {
                    continue;
                }
                let bucket = heads.entry(graph.classes[call.head]).or_default();
                let b = call.argument;
                for &a in bucket.iter() {
                    self.kernel.work.spend(depth)?;
                    let (x, y) = (graph.classes[a], graph.classes[b]);
                    if x == y || !tried.insert((x.min(y), x.max(y))) {
                        continue;
                    }
                    let claim = terms.nodes[a].clone().equal(terms.nodes[b].clone());
                    if let Some(proof) =
                        interface.arithmetic(self, &claim, &cuts, &terms, &graph, depth)?
                    {
                        learned.push((a, b, proof));
                    }
                }
                bucket.push(b);
            }
            if learned.is_empty() {
                return Ok(None);
            }
            let before = terms.edges.len();
            for (a, b, proof) in learned {
                if terms.edges.len() >= MAX_EQUALITY_TERMS {
                    self.truncated = true;
                    break;
                }
                if terms.pairs.insert((a.min(b), a.max(b))) {
                    terms.edges.push((a, b, proof));
                }
            }
            if terms.edges.len() == before {
                return Ok(None);
            }
        }
    }
}
