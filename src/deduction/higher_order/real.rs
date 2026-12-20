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
pub(super) const MAX_BITS: u64 = 512;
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
    // A cut added by equality exchange is a local hypothesis at the end
    // of the sequent. Visit these first, keeping the original lexical IDs.
    // Charge traversal to Work, but reserve the arithmetic limit for facts
    // that actually project (not conjunction nodes or opaque applications).
    let mut projected = 0;
    for (index, premise) in premises.iter().enumerate().rev() {
        let index = u64::try_from(index).map_err(|_| CheckError::Budget)?;
        let mut pending = vec![normalize(premise, work, depth)?];
        while let Some(premise) = pending.pop() {
            if let Term::And(a, b) = premise {
                pending.extend([a.as_ref().clone(), b.as_ref().clone()]);
            } else if let Some(premise) = comparison(&premise, types, work, depth)? {
                context = context.assuming_from(premise, PremiseOrigin::Lexical(index));
                projected += 1;
                if projected == MAX_PREMISES {
                    return Ok(Some((context, conclusion)));
                }
            }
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
    if let Some((left, _)) = form(a, types, work, depth)?
        && let Some((right, _)) = form(b, types, work, depth)?
    {
        return Ok(Some(Comparison::new(left, relation, &right)));
    }
    if ![a, b]
        .iter()
        .any(|side| matches!(side.as_ref(), Term::AddReal(..) | Term::MultiplyReal(..)))
        || types.of(a, work, depth)? != Sort::Real
        || types.of(b, work, depth)? != Sort::Real
    {
        return Ok(None);
    }
    super::quadratic_comparison(a, relation, b, &mut work.steps, depth, |term| {
        Ok(atom_name(term).map(Into::into))
    })
}

fn atom_name(term: &Term) -> Option<String> {
    match term {
        | Term::Parameter(index) => Some(format!("parameter:{index}")),
        | Term::Eigen(index) => Some(format!("eigen:{index}")),
        | Term::Constant(name) => Some(format!("constant:{name}")),
        | _ => None,
    }
}

fn form(
    term: &Term,
    types: &Types<'_>,
    work: &mut Work,
    depth: usize,
) -> Check<Option<(RealForm, u64)>> {
    let depth = work.spend(depth)?;
    if let Some(atom) = atom_name(term) {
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
