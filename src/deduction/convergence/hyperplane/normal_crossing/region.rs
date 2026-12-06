//! Exact box exclusion for total polynomial region operands.

use num_traits::Signed;
use num_traits::Zero;

use super::super::polynomial;
use super::MeasureRegion;
use super::Part;
use crate::deduction::Relation;

pub(super) fn excluded(
    region: &MeasureRegion,
    parts: &[Part],
) -> bool {
    constant_membership(region, parts) == Some(false)
}

fn constant_membership(
    region: &MeasureRegion,
    parts: &[Part],
) -> Option<bool> {
    match region {
        | MeasureRegion::All => Some(true),
        | MeasureRegion::Empty => Some(false),
        | MeasureRegion::Not(inner) => constant_membership(inner, parts).map(|known| !known),
        | MeasureRegion::And(items) => constant_fold(items, parts, false),
        | MeasureRegion::Or(items) => constant_fold(items, parts, true),
        | MeasureRegion::Comparison {
            left,
            relation,
            right,
        } => {
            if !polynomial::total_polynomial(left, parts.len())
                || !polynomial::total_polynomial(right, parts.len())
            {
                return None;
            }
            let left = polynomial::value_interval(left, parts)?;
            let right = polynomial::value_interval(right, parts)?;
            let mut diff = left.add(right.negated());
            if matches!(relation, Relation::Gt | Relation::Ge) {
                diff = diff.negated();
            }
            let known = match relation {
                | Relation::Lt | Relation::Gt if diff.upper.is_negative() => true,
                | Relation::Lt | Relation::Gt if !diff.lower.is_negative() => false,
                | Relation::Le | Relation::Ge if !diff.upper.is_positive() => true,
                | Relation::Le | Relation::Ge if diff.lower.is_positive() => false,
                | Relation::Eq if diff.zero_separation().is_some() => false,
                | Relation::Ne if diff.zero_separation().is_some() => true,
                | Relation::Eq | Relation::Ne if diff.lower.is_zero() && diff.upper.is_zero() => {
                    *relation == Relation::Eq
                },
                | _ => return None,
            };
            Some(known)
        },
    }
}

fn constant_fold(
    items: &[MeasureRegion],
    parts: &[Part],
    decisive: bool,
) -> Option<bool> {
    let mut unknown = false;
    for item in items {
        match constant_membership(item, parts) {
            | Some(value) if value == decisive => return Some(decisive),
            | Some(_) => {},
            | None => unknown = true,
        }
    }
    (!unknown).then_some(!decisive)
}
