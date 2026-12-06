//! The typed certificate delegates exact arithmetic to the existing checker.

use crate::deduction::Comparison;
use crate::deduction::Context;
use crate::deduction::PremiseOrigin;
use crate::deduction::RealForm;
use crate::deduction::Relation;

use super::syntax::Check;
use super::syntax::CheckError;
use super::syntax::Sort;
use super::syntax::Term;
use super::terms::Types;
use super::terms::Work;
use super::terms::normalize;

const MAX_PREMISES: usize = 24;
const MAX_BITS: u64 = 512;
const ARITHMETIC_WORK: usize = 512;

pub(super) fn project(
    conclusion: &Term,
    premises: &[Term],
    types: &Types<'_>,
    work: &mut Work,
    depth: usize,
) -> Check<Option<(Context, Comparison)>> {
    let Some(conclusion) = comparison(conclusion, types, work, depth)? else {
        return Ok(None);
    };
    work.steps = work
        .steps
        .checked_sub(ARITHMETIC_WORK)
        .ok_or(CheckError::Budget)?;
    let mut context = Context::default();
    let mut pending = Vec::new();
    for (index, premise) in premises.iter().enumerate().take(MAX_PREMISES) {
        pending.push((
            u64::try_from(index).map_err(|_| CheckError::Budget)?,
            normalize(premise, work, depth)?,
        ));
    }
    let mut inspected = 0;
    while let Some((index, premise)) = pending.pop() {
        if inspected >= MAX_PREMISES {
            break;
        }
        inspected += 1;
        if let Term::And(a, b) = premise {
            pending.extend([(index, a.as_ref().clone()), (index, b.as_ref().clone())]);
        } else if let Some(premise) = comparison(&premise, types, work, depth)? {
            context = context.assuming_from(premise, PremiseOrigin::Lexical(index));
        }
    }
    Ok(Some((context, conclusion)))
}

fn comparison(
    term: &Term,
    types: &Types<'_>,
    work: &mut Work,
    depth: usize,
) -> Check<Option<Comparison>> {
    let (a, b, relation) = match term {
        | Term::Equal(a, b) => (a, b, Relation::Eq),
        | Term::Less(a, b) => (a, b, Relation::Lt),
        | Term::LessEqual(a, b) => (a, b, Relation::Le),
        | _ => return Ok(None),
    };
    let Some((a, _)) = form(a, types, work, depth)? else {
        return Ok(None);
    };
    let Some((b, _)) = form(b, types, work, depth)? else {
        return Ok(None);
    };
    Ok(Some(Comparison::new(a, relation, &b)))
}

fn form(
    term: &Term,
    types: &Types<'_>,
    work: &mut Work,
    depth: usize,
) -> Check<Option<(RealForm, u64)>> {
    let depth = work.spend(depth)?;
    let atom = match term {
        | Term::Parameter(index) => Some(format!("parameter:{index}")),
        | Term::Eigen(index) => Some(format!("eigen:{index}")),
        | Term::Constant(name) => Some(format!("constant:{name}")),
        | _ => None,
    };
    if let Some(atom) = atom {
        return Ok(if types.of(term, work, depth)? == Sort::Real {
            Some((RealForm::symbol(atom), 1))
        } else {
            None
        });
    }
    match term {
        | Term::Real(number) => {
            let bits = number.numer().bits().max(number.denom().bits()).max(1);
            if bits > MAX_BITS {
                return Ok(None);
            }
            Ok(Some((RealForm::constant(number.clone()), bits)))
        },
        | Term::AddReal(a, b) | Term::MultiplyReal(a, b) => {
            let Some((a, size_a)) = form(a, types, work, depth)? else {
                return Ok(None);
            };
            let Some((b, size_b)) = form(b, types, work, depth)? else {
                return Ok(None);
            };
            let bits = size_a.saturating_add(size_b).saturating_add(1);
            if bits > MAX_BITS {
                return Ok(None);
            }
            let value = if matches!(term, Term::AddReal(..)) {
                Some(a.add(&b))
            } else {
                a.multiply(b)
            };
            Ok(value.map(|value| (value, bits)))
        },
        | _ => Ok(None),
    }
}
