//! Bounded type checking and capture-avoiding term operations.

use std::sync::Arc;

use super::syntax::Binary;
use super::syntax::Check;
use super::syntax::CheckError;
use super::syntax::Limits;
use super::syntax::Sort;
use super::syntax::Structure;
use super::syntax::Term;
use super::syntax::Theory;

pub(super) struct Work {
    pub(super) steps: usize,
    pub(super) depth: usize,
}

impl Work {
    pub(super) const fn new(limits: Limits) -> Self {
        let depth = if limits.depth > 128 {
            128
        } else {
            limits.depth
        };
        Self {
            steps: limits.steps,
            depth,
        }
    }

    pub(super) fn spend(
        &mut self,
        depth: usize,
    ) -> Check<usize> {
        self.steps = self.steps.checked_sub(1).ok_or(CheckError::Budget)?;
        depth.checked_sub(1).ok_or(CheckError::Budget)
    }
}

pub(super) fn check_sort(
    sort: &Sort,
    work: &mut Work,
    depth: usize,
) -> Check<()> {
    let depth = work.spend(depth)?;
    if let Sort::Arrow(domain, codomain) = sort {
        check_sort(domain, work, depth)?;
        check_sort(codomain, work, depth)?;
    }
    Ok(())
}

pub(super) fn same_sort(
    a: &Sort,
    b: &Sort,
    work: &mut Work,
    depth: usize,
) -> Check<()> {
    let depth = work.spend(depth)?;
    match (a, b) {
        | (Sort::Prop, Sort::Prop) | (Sort::Real, Sort::Real) => Ok(()),
        | (Sort::Base(a), Sort::Base(b)) if a == b => Ok(()),
        | (Sort::Arrow(a, b), Sort::Arrow(c, d)) => {
            if !Arc::ptr_eq(a, c) {
                same_sort(a, c, work, depth)?;
            }
            if !Arc::ptr_eq(b, d) {
                same_sort(b, d, work, depth)?;
            }
            Ok(())
        },
        | _ => Err(CheckError::Type),
    }
}

pub(super) struct Types<'a> {
    pub(super) theory: &'a Theory,
    pub(super) parameters: &'a [Sort],
    pub(super) eigen: Vec<(u32, Sort)>,
}

// The graph bridge must infer the domain of a substitution from its
// argument *before* opening the body. Use the same type environment and
// work accounting as replay, including enclosing de Bruijn slots.
pub fn scoped_sort(
    theory: &Theory,
    parameters: &[Sort],
    mut binders: Vec<Sort>,
    term: &Term,
    steps: &mut usize,
    depth: usize,
) -> Check<Sort> {
    let types = Types {
        theory,
        parameters,
        eigen: Vec::new(),
    };
    let mut work = Work::new(Limits { steps: *steps, depth });
    let result = types.sort_at(term, &mut binders, &mut work, depth);
    *steps = work.steps;
    result
}

// Convert a closed (up to parameters) premise for the real checker. Its
// unconverted form remains in the goal for independent typed replay.
pub fn checked_normal_form(
    theory: &Theory,
    parameters: &[Sort],
    term: &Term,
    steps: &mut usize,
    depth: usize,
) -> Check<Term> {
    scoped_sort(theory, parameters, Vec::new(), term, steps, depth)?;
    let mut work = Work::new(Limits { steps: *steps, depth });
    let result = normalize(term, &mut work, depth);
    *steps = work.steps;
    result
}

impl Types<'_> {
    pub(super) fn of(
        &self,
        term: &Term,
        work: &mut Work,
        depth: usize,
    ) -> Check<Sort> {
        self.sort_at(term, &mut Vec::new(), work, depth)
    }

    pub(super) fn proposition(
        &self,
        term: &Term,
        work: &mut Work,
        depth: usize,
    ) -> Check<()> {
        if matches!(self.of(term, work, depth)?, Sort::Prop) {
            Ok(())
        } else {
            Err(CheckError::Type)
        }
    }

    fn sort_at(
        &self,
        term: &Term,
        binders: &mut Vec<Sort>,
        work: &mut Work,
        depth: usize,
    ) -> Check<Sort> {
        let depth = work.spend(depth)?;
        match term {
            | Term::Constant(name) => {
                self.theory
                    .constant_sort(name)
                    .cloned()
                    .ok_or(CheckError::Unbound)
            },
            | Term::Parameter(index) => {
                self.parameters
                    .get(*index as usize)
                    .cloned()
                    .ok_or(CheckError::Unbound)
            },
            | Term::Bound(index) => {
                binders
                    .iter()
                    .rev()
                    .nth(*index as usize)
                    .cloned()
                    .ok_or(CheckError::Unbound)
            },
            | Term::Eigen(id) => {
                self.eigen
                    .iter()
                    .rev()
                    .find(|(candidate, _)| candidate == id)
                    .map(|(_, sort)| sort.clone())
                    .ok_or(CheckError::Eigenvariable)
            },
            | Term::Apply(function, argument) => {
                let Sort::Arrow(domain, codomain) = self.sort_at(function, binders, work, depth)?
                else {
                    return Err(CheckError::Type);
                };
                let actual = self.sort_at(argument, binders, work, depth)?;
                same_sort(&domain, &actual, work, depth)?;
                Ok((*codomain).clone())
            },
            | Term::Lambda(sort, body) | Term::Forall(sort, body) | Term::Exists(sort, body) => {
                check_sort(sort, work, depth)?;
                binders.push(sort.clone());
                let body_sort = self.sort_at(body, binders, work, depth);
                binders.pop();
                let body_sort = body_sort?;
                if matches!(term, Term::Lambda(..)) {
                    Ok(Sort::arrow(sort.clone(), body_sort))
                } else if body_sort == Sort::Prop {
                    Ok(Sort::Prop)
                } else {
                    Err(CheckError::Type)
                }
            },
            | Term::Equal(left, right) => {
                let left = self.sort_at(left, binders, work, depth)?;
                let right = self.sort_at(right, binders, work, depth)?;
                same_sort(&left, &right, work, depth)?;
                Ok(Sort::Prop)
            },
            | Term::Implies(left, right) | Term::And(left, right) | Term::Or(left, right) => {
                let left = self.sort_at(left, binders, work, depth)?;
                let right = self.sort_at(right, binders, work, depth)?;
                if left == Sort::Prop && right == Sort::Prop {
                    Ok(Sort::Prop)
                } else {
                    Err(CheckError::Type)
                }
            },
            | Term::Truth | Term::Falsehood => Ok(Sort::Prop),
            | Term::Real(_) => Ok(Sort::Real),
            | Term::AddReal(left, right)
            | Term::MultiplyReal(left, right)
            | Term::Less(left, right)
            | Term::LessEqual(left, right) => {
                let a = self.sort_at(left, binders, work, depth)?;
                let b = self.sort_at(right, binders, work, depth)?;
                if a != Sort::Real || b != Sort::Real {
                    return Err(CheckError::Type);
                }
                Ok(if matches!(term, Term::Less(..) | Term::LessEqual(..)) {
                    Sort::Prop
                } else {
                    Sort::Real
                })
            },
        }
    }
}

impl Term {
    pub(super) fn map_children(
        &self,
        mut map: impl FnMut(&Self, bool) -> Check<Self>,
    ) -> Check<Self> {
        Ok(match self.structure() {
            | Structure::Binary(head, a, b) => head.build(map(a, false)?, map(b, false)?),
            | Structure::Binder(head, sort, body) => head.build(sort.clone(), map(body, true)?),
            | Structure::Atom => self.clone(),
        })
    }
}

#[derive(Clone, Copy)]
enum Edit<'a> {
    Lift(u32),
    Open(&'a Term),
    Close(u32),
}

fn edit(
    term: &Term,
    operation: Edit<'_>,
    scope: u32,
    work: &mut Work,
    depth: usize,
) -> Check<Term> {
    let depth = work.spend(depth)?;
    match (term, operation) {
        | (Term::Bound(index), Edit::Lift(amount)) if *index >= scope => {
            Ok(Term::Bound(
                index.checked_add(amount).ok_or(CheckError::Budget)?,
            ))
        },
        | (Term::Bound(index), Edit::Open(witness)) if *index == scope => {
            if scope == 0 {
                Ok(witness.clone())
            } else {
                edit(witness, Edit::Lift(scope), 0, work, depth)
            }
        },
        | (Term::Bound(index), Edit::Open(_)) if *index > scope => Ok(Term::Bound(index - 1)),
        | (Term::Eigen(found), Edit::Close(eigen)) if *found == eigen => Ok(Term::Bound(scope)),
        | _ => {
            term.map_children(|term, opens| {
                edit(term, operation, scope + u32::from(opens), work, depth)
            })
        },
    }
}

pub(super) fn open(
    body: &Term,
    witness: &Term,
    work: &mut Work,
    depth: usize,
) -> Check<Term> {
    edit(body, Edit::Open(witness), 0, work, depth)
}

pub(super) fn close(
    body: &Term,
    eigen: u32,
    work: &mut Work,
    depth: usize,
) -> Check<Term> {
    edit(body, Edit::Close(eigen), 0, work, depth)
}

pub(super) fn normalize(
    term: &Term,
    work: &mut Work,
    depth: usize,
) -> Check<Term> {
    Ok(normalized_change(term, work, depth)?.unwrap_or_else(|| term.clone()))
}

// Return None for an unchanged subtree. Normal forms dominate certificate
// replay. Preserve their shared Arcs while still charging every traversal
// and checking the same depth as a full bottom-up reconstruction.
fn normalized_change(
    term: &Term,
    work: &mut Work,
    depth: usize,
) -> Check<Option<Term>> {
    let depth = work.spend(depth)?;
    match term.structure() {
        | Structure::Atom => Ok(None),
        | Structure::Binder(head, sort, body) => {
            Ok(normalized_change(body, work, depth)?.map(|term| head.build(sort.clone(), term)))
        },
        | Structure::Binary(head, a, b) => {
            let first = normalized_change(a, work, depth)?;
            let second = normalized_change(b, work, depth)?;
            if head == Binary::Apply
                && let Term::Lambda(_, body) = first.as_ref().unwrap_or(a)
            {
                let opened = open(body, second.as_ref().unwrap_or(b), work, depth)?;
                return normalize(&opened, work, depth).map(Some);
            }
            if first.is_none() && second.is_none() {
                return Ok(None);
            }
            Ok(Some(head.build(
                first.unwrap_or_else(|| a.clone()),
                second.unwrap_or_else(|| b.clone()),
            )))
        },
    }
}

pub(super) fn compare(
    a: &Term,
    b: &Term,
    work: &mut Work,
    depth: usize,
) -> Check<()> {
    let depth = work.spend(depth)?;
    match (a, b) {
        | (Term::Constant(a), Term::Constant(b)) if a == b => Ok(()),
        | (Term::Parameter(a), Term::Parameter(b))
        | (Term::Bound(a), Term::Bound(b))
        | (Term::Eigen(a), Term::Eigen(b))
            if a == b =>
        {
            Ok(())
        },
        | (Term::Truth, Term::Truth) | (Term::Falsehood, Term::Falsehood) => Ok(()),
        | (Term::Real(a), Term::Real(b)) if a == b => Ok(()),
        | (Term::Apply(a, b), Term::Apply(c, d))
        | (Term::Equal(a, b), Term::Equal(c, d))
        | (Term::Implies(a, b), Term::Implies(c, d))
        | (Term::And(a, b), Term::And(c, d))
        | (Term::Or(a, b), Term::Or(c, d))
        | (Term::AddReal(a, b), Term::AddReal(c, d))
        | (Term::MultiplyReal(a, b), Term::MultiplyReal(c, d))
        | (Term::Less(a, b), Term::Less(c, d))
        | (Term::LessEqual(a, b), Term::LessEqual(c, d)) => {
            compare(a, c, work, depth)?;
            compare(b, d, work, depth)
        },
        | (Term::Lambda(a, b), Term::Lambda(c, d))
        | (Term::Forall(a, b), Term::Forall(c, d))
        | (Term::Exists(a, b), Term::Exists(c, d)) => {
            same_sort(a, c, work, depth)?;
            compare(b, d, work, depth)
        },
        | _ => Err(CheckError::Rule),
    }
}

pub(super) fn convertible(
    a: &Term,
    b: &Term,
    work: &mut Work,
    depth: usize,
) -> Check<()> {
    // Run conversion only when the exact structures are different. A budget
    // failure remains a failure and is never interpreted as an inequality.
    match compare(a, b, work, depth) {
        | Ok(()) => return Ok(()),
        | Err(CheckError::Budget) => return Err(CheckError::Budget),
        | Err(_) => {},
    }
    let a = normalize(a, work, depth)?;
    let b = normalize(b, work, depth)?;
    compare(&a, &b, work, depth)
}
