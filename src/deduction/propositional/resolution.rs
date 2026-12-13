//! Signed demand encoding and a small resolution kernel.
//!
//! A positive variable means "use this signed formula". Its negation means
//! *no demand*, never the opposite judgment. In particular an unused arm
//! cannot assert that a symbol is real. Only the forward halves of the
//! Tseitin definitions are needed: every model extends to demands by
//! selecting true witnesses in disjunctions. Refuting that relaxation
//! suffices. The trail, watches, component partition and choice of conflict
//! core are search data only. Replay checks clause derivations from scratch.

mod encode;
mod search;
mod theory;

use std::collections::BTreeMap;
use std::sync::Arc;

use super::Certificate;
use super::Comparison;
use super::Context;
use super::MAX_STEPS;
use super::Predicate;
use super::Proof;
use super::ProofSupport;
use super::linear;

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
struct Lit {
    var: usize,
    positive: bool,
}

impl Lit {
    const fn demand(var: usize) -> Self {
        Self { var, positive: true }
    }

    const fn flip(self) -> Self {
        Self {
            positive: !self.positive,
            ..self
        }
    }
}

type Clause = Vec<Lit>;

#[derive(Default)]
struct Formula {
    variables: usize,
    clauses: Vec<Clause>,
    // Only units from hypotheses or declarations carry support.
    sources: BTreeMap<usize, ProofSupport>,
    rows: BTreeMap<usize, Comparison>,
}

/// A clause at index k may use only indices strictly below k.
#[derive(Clone, Debug, Eq, PartialEq)]
enum Step {
    /// The complement of a jointly impossible set of active comparisons.
    Theory {
        demands: Vec<usize>,
        proof: Certificate,
    },
    /// Start with clause 'start', then resolve on successive (pivot, reason) pairs.
    Chain {
        start: usize,
        links: Vec<(usize, usize)>,
    },
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub(in crate::deduction) struct Refutation {
    steps: Vec<Step>,
}

// Neither tautological parents nor resolvents are admitted. A pivot must
// occur exactly once with opposite signs in the two canonical clauses.
fn resolve(
    left: &[Lit],
    right: &[Lit],
    pivot: usize,
) -> Option<Clause> {
    let a = left.binary_search_by_key(&pivot, |l| l.var).ok()?;
    let b = right.binary_search_by_key(&pivot, |l| l.var).ok()?;
    if left.get(a)?.positive == right.get(b)?.positive {
        return None;
    }
    let mut result = Vec::with_capacity(left.len().saturating_add(right.len()));
    let mut left = left.iter().peekable();
    let mut right = right.iter().peekable();
    while let (Some(x), Some(y)) = (left.peek(), right.peek()) {
        match x.var.cmp(&y.var) {
            | std::cmp::Ordering::Less => result.push(*left.next()?),
            | std::cmp::Ordering::Greater => result.push(*right.next()?),
            | std::cmp::Ordering::Equal => {
                let x = *left.next()?;
                let y = *right.next()?;
                if x.var != pivot {
                    if x != y {
                        return None;
                    }
                    result.push(x);
                }
            },
        }
    }
    result.extend(left.copied());
    result.extend(right.copied());
    Some(result)
}

impl Refutation {
    /// Rebuild the axioms from *this* scope. Proof steps contain no claims
    /// about lexical origins, theory decompositions or active assumptions.
    pub(in crate::deduction) fn replay(
        &self,
        context: &Context,
        goal: Option<&Predicate>,
    ) -> Option<ProofSupport> {
        let Formula {
            mut clauses,
            rows,
            sources,
            ..
        } = encode::compile(context, goal)?;
        let base = clauses.len();
        let mut fuel = MAX_STEPS;
        for step in &self.steps {
            fuel = fuel.checked_sub(1)?;
            let clause = match step {
                | Step::Theory { demands, proof } => {
                    let premises = demands
                        .iter()
                        .map(|v| rows.get(v).cloned())
                        .collect::<Option<Vec<_>>>()?;
                    if !demands.windows(2).all(|w| matches!(w, [a,b] if a < b))
                        || !linear::check(&premises, None, proof)
                    {
                        return None;
                    }
                    demands.iter().map(|&v| Lit::demand(v).flip()).collect()
                },
                | Step::Chain { start, links } => {
                    fuel = fuel.checked_sub(links.len())?;
                    let mut clause = clauses.get(*start)?.clone();
                    for &(pivot, reason) in links {
                        clause = resolve(&clause, clauses.get(reason)?, pivot)?;
                    }
                    clause
                },
            };
            clauses.push(clause);
        }
        if self.steps.is_empty() || !clauses.last()?.is_empty() {
            return None;
        }
        // Slice the proof DAG backwards, without propagating a copy of the
        // support through every intermediate resolvent.
        let mut needed = vec![false; clauses.len()];
        *needed.last_mut()? = true;
        for (i, step) in self.steps.iter().enumerate().rev() {
            if *needed.get(base.checked_add(i)?)?
                && let Step::Chain { start, links } = step
            {
                *needed.get_mut(*start)? = true;
                for &(_, reason) in links {
                    *needed.get_mut(reason)? = true;
                }
            }
        }
        let mut support = ProofSupport::default();
        for (i, source) in sources {
            if *needed.get(i)? {
                support.extend(source);
            }
        }
        Some(support)
    }
}

pub(super) fn prove(
    context: &Context,
    goal: Option<&Predicate>,
) -> Option<Certificate> {
    let formula = encode::compile(context, goal)?;
    let proof = search::refute(formula)?;
    Some(Certificate(Proof::Resolution(Arc::new(proof))))
}
