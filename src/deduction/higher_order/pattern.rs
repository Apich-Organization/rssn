//! Miller-style instances of theorem parameters in search patterns.

use super::syntax::Check;
use super::syntax::CheckError;
use super::syntax::Sort;
use super::syntax::Term;
use super::terms::Work;
use super::terms::convertible;
use super::terms::same_sort;

// Search markers are outside the positional environment accepted by the
// verifier. Every marker must be replaced before a certificate is assembled.
pub(super) fn marker(index: usize) -> Check<Term> {
    let index = u32::try_from(index).map_err(|_| CheckError::Budget)?;
    Ok(Term::Parameter(u32::MAX.saturating_sub(index)))
}

pub(super) fn metavariable(
    term: &Term,
    sorts: &[Sort],
) -> Option<usize> {
    let Term::Parameter(index) = term else {
        return None;
    };
    let index = (u32::MAX - index) as usize;
    sorts.get(index).map(|_| index)
}

/// A rigid head mismatch rules out a full match. Terms under binders are
/// left to the scoped matcher, which may synthesize a lambda witness there.
pub(super) fn might_match(
    pattern: &Term,
    target: &Term,
    sorts: &[Sort],
    work: &mut Work,
    depth: usize,
) -> Check<bool> {
    let depth = work.spend(depth)?;
    if metavariable(pattern, sorts).is_some() {
        return Ok(true);
    }
    Ok(match (pattern, target) {
        | (Term::Apply(pattern, _), Term::Apply(target, _)) => {
            might_match(pattern, target, sorts, work, depth)?
        },
        | (Term::Constant(a), Term::Constant(b)) => a == b,
        | (Term::Parameter(a), Term::Parameter(b))
        | (Term::Eigen(a), Term::Eigen(b))
        | (Term::Bound(a), Term::Bound(b)) => a == b,
        | (a, b) => std::mem::discriminant(a) == std::mem::discriminant(b),
    })
}

fn application_pattern(
    pattern: &Term,
    sorts: &[Sort],
    scope: u32,
) -> Option<(usize, Vec<u32>)> {
    let mut operands = Vec::new();
    let mut head = pattern;
    while let Term::Apply(function, operand) = head {
        let Term::Bound(index) = operand.as_ref() else {
            return None;
        };
        if *index >= scope || operands.contains(index) {
            return None;
        }
        operands.push(*index);
        head = function;
    }
    let index = metavariable(head, sorts)?;
    operands.reverse();
    Some((index, operands))
}

fn abstract_over(
    term: &Term,
    operands: &[u32],
    scope: u32,
    local: u32,
    work: &mut Work,
    depth: usize,
) -> Check<Term> {
    let depth = work.spend(depth)?;
    if let Term::Bound(index) = term
        && *index >= local
    {
        let outside = index - local;
        if outside >= scope {
            return Err(CheckError::Rule);
        }
        let position = operands
            .iter()
            .rev()
            .position(|candidate| *candidate == outside)
            .ok_or(CheckError::Rule)?;
        return Ok(Term::Bound(
            local + u32::try_from(position).map_err(|_| CheckError::Budget)?,
        ));
    }
    term.map_children(|term, binds| {
        abstract_over(term, operands, scope, local + u32::from(binds), work, depth)
    })
}

fn function_witness(
    target: &Term,
    sort: &Sort,
    operands: &[u32],
    scope: u32,
    work: &mut Work,
    depth: usize,
) -> Check<Term> {
    let mut current = sort;
    let mut types = Vec::with_capacity(operands.len());
    for _ in operands {
        let Sort::Arrow(domain, codomain) = current else {
            return Err(CheckError::Rule);
        };
        types.push(domain.as_ref().clone());
        current = codomain;
    }
    let mut body = abstract_over(target, operands, scope, 0, work, depth)?;
    for domain in types.into_iter().rev() {
        body = Term::lambda(domain, body);
    }
    Ok(body)
}

pub(super) fn match_goal(
    pattern: &Term,
    actual: &Term,
    sorts: &[Sort],
    work: &mut Work,
    depth: usize,
) -> Check<Vec<Option<Term>>> {
    match_scoped(pattern, actual, sorts, 0, work, depth)
}

pub(super) fn match_scoped(
    pattern: &Term,
    actual: &Term,
    sorts: &[Sort],
    scope: u32,
    work: &mut Work,
    depth: usize,
) -> Check<Vec<Option<Term>>> {
    let mut assigned = vec![None; sorts.len()];
    let mut solver = Matcher {
        sorts,
        assigned: &mut assigned,
        work,
    };
    solver.matches(pattern, actual, scope, depth)?;
    Ok(assigned)
}

struct Matcher<'a> {
    sorts: &'a [Sort],
    assigned: &'a mut [Option<Term>],
    work: &'a mut Work,
}

impl Matcher<'_> {
    fn matches(
        &mut self,
        pattern: &Term,
        target: &Term,
        scope: u32,
        depth: usize,
    ) -> Check<()> {
        let depth = self.work.spend(depth)?;
        if let Some((index, operands)) = application_pattern(pattern, self.sorts, scope) {
            let witness = function_witness(
                target,
                self.sorts.get(index).ok_or(CheckError::Rule)?,
                &operands,
                scope,
                self.work,
                depth,
            )?;
            let assignment = self.assigned.get_mut(index).ok_or(CheckError::Rule)?;
            if let Some(previous) = assignment {
                return convertible(previous, &witness, self.work, depth);
            }
            *assignment = Some(witness);
            return Ok(());
        }
        match (pattern, target) {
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
                self.matches(a, c, scope, depth)?;
                self.matches(b, d, scope, depth)
            },
            | (Term::Lambda(a, b), Term::Lambda(c, d))
            | (Term::Forall(a, b), Term::Forall(c, d))
            | (Term::Exists(a, b), Term::Exists(c, d)) => {
                same_sort(a, c, self.work, depth)?;
                self.matches(b, d, scope + 1, depth)
            },
            | _ => Err(CheckError::Rule),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::deduction::higher_order::Limits;

    #[test]
    fn an_unlisted_bound_variable_cannot_enter_a_function_metavariable() {
        let sort = Sort::base("A");
        let function = Sort::arrow(sort.clone(), sort.clone());
        let expected = Term::forall(
            sort.clone(),
            Term::forall(
                sort.clone(),
                marker(0)
                    .unwrap()
                    .apply(Term::Bound(1))
                    .equal(Term::Bound(0)),
            ),
        );
        let missing_capture = Term::forall(
            sort.clone(),
            Term::forall(sort, Term::Bound(0).equal(Term::Bound(0))),
        );
        assert_eq!(
            match_goal(
                &expected,
                &missing_capture,
                &[function],
                &mut Work::new(Limits::default()),
                96
            ),
            Err(CheckError::Rule)
        );
    }
}
