//! Exact comparison projection for the graph bridge and typed replay.
//!
//! The ordinary real checker treats each square as a nonnegative atom.
//! To preserve mixed products we reduce the *difference* of the two sides,
//! then complete squares over Q. This is an identity even for indefinite
//! or singular matrices. No positive definiteness test is trusted.

use std::collections::BTreeMap;
use std::sync::Arc;

use num_traits::One;
use num_traits::Zero;

use super::polynomial::Polynomial;
use super::polynomial::Ring;
use super::polynomial::coefficient;
use super::real::MAX_BITS;
use super::syntax::Check;
use super::syntax::CheckError;
use super::syntax::Limits;
use super::syntax::Term;
use super::terms::Work;
use crate::deduction::Comparison;
use crate::deduction::Rational;
use crate::deduction::RealForm;
use crate::deduction::Relation;

/// Check the syntactic degree *before* distributing products. In particular
/// a power DAG outside this fragment must not cause exponential expansion.
fn size(
    term: &Term,
    work: &mut Work,
    depth: usize,
) -> Check<Option<(usize, u64)>> {
    let depth = work.spend(depth)?;
    let (degree, bits) = match term {
        | Term::AddReal(a, b) | Term::MultiplyReal(a, b) => {
            let Some((i, m)) = size(a, work, depth)? else {
                return Ok(None);
            };
            let Some((j, n)) = size(b, work, depth)? else {
                return Ok(None);
            };
            let degree = if matches!(term, Term::AddReal(..)) {
                i.max(j)
            } else {
                i + j
            };
            (degree, m + n + 1)
        },
        | Term::Parameter(_) | Term::Eigen(_) | Term::Constant(_) => (1, 1),
        | Term::Real(value) => (0, value.numer().bits().max(value.denom().bits()).max(1)),
        | _ => return Ok(None),
    };
    Ok((degree <= 2 && bits <= MAX_BITS).then_some((degree, bits)))
}

pub fn quadratic_comparison(
    left: &Term,
    relation: Relation,
    right: &Term,
    steps: &mut usize,
    depth: usize,
    mut symbol: impl FnMut(&Term) -> Check<Option<Arc<str>>>,
) -> Check<Option<Comparison>> {
    let mut work = Work::new(Limits { steps: *steps, depth });
    let result = (|| {
        let depth = work.depth;
        if size(left, &mut work, depth)?.is_none() || size(right, &mut work, depth)?.is_none() {
            return Ok(None);
        }
        let mut ring = Ring::default();
        let difference = ring.difference(left, right, &mut work, depth)?;
        // Validate *all* atoms even when they cancel. Names come from the
        // caller's nominal model and never from e-class representatives.
        let mut names = Vec::with_capacity(ring.atoms.len());
        for atom in &ring.atoms {
            let Some(name) = symbol(atom)? else {
                return Ok(None);
            };
            names.push(name);
        }
        let form = decompose(difference, &names, &mut work)?;
        Ok(Some(Comparison::new(form, relation, &RealForm::default())))
    })();
    *steps = work.steps;
    result
}

// Upper triangular coefficients are polynomial coefficients, i.e. we
// store the whole coefficient of x_i x_j once. The last coordinate is 1.
type Row = BTreeMap<usize, Rational>;
type Matrix = BTreeMap<usize, Row>;

fn affine(
    row: &Row,
    names: &[Arc<str>],
) -> RealForm {
    let mut result = RealForm::default();
    for (&index, value) in row {
        let term = if index == names.len() {
            RealForm::constant(value.clone())
        } else {
            RealForm::symbol(Arc::clone(&names[index])).scale(value)
        };
        result = result.add(&term);
    }
    result
}

fn decompose(
    poly: Polynomial,
    names: &[Arc<str>],
    work: &mut Work,
) -> Check<RealForm> {
    // Sorting by nominal identity makes the pivot order independent of
    // input association, operand order, and hash-consing order.
    let mut ordered = names.to_vec();
    ordered.sort_unstable();
    let unit = ordered.len();
    let positions = names
        .iter()
        .map(|name| ordered.binary_search(name).map_err(|_| CheckError::Rule))
        .collect::<Check<Vec<_>>>()?;
    let mut rows = Matrix::new();
    for (monomial, value) in poly.0 {
        let (i, j) = match monomial.variables() {
            | [] => (unit, unit),
            | [x] => (positions[*x], unit),
            | [x, y] => (positions[*x], positions[*y]),
            | _ => return Err(CheckError::Rule),
        };
        *rows
            .entry(i.min(j))
            .or_default()
            .entry(i.max(j))
            .or_default() += value;
    }

    let mut result = RealForm::default();
    while let Some((i, mut row)) = rows.pop_first() {
        if i == unit {
            return Ok(result.add(&affine(&row, &ordered)));
        }
        let x = RealForm::symbol(Arc::clone(&ordered[i]));
        let pivot = row.remove(&i).unwrap_or_default();
        if pivot.is_zero() {
            let Some((&first, value)) = row.first_key_value() else {
                continue;
            };
            if first == unit {
                result = result.add(&x.scale(value));
            } else {
                // A zero diagonal need not mean a zero row. Polarize x B
                // without dividing by the pivot or dropping a cross term.
                let b = affine(&row, &ordered);
                let quarter = Rational::new(1.into(), 4.into());
                let positive = x.clone().add(&b).square().scale(&quarter);
                let negative = x.add(&b.scale(&-Rational::one())).square().scale(&-quarter);
                result = result.add(&positive).add(&negative);
            }
            continue;
        }

        // a x² + x B = a (x + C)² - a C², C = B / (2a).
        // Apply the Schur update only to the nonzero neighbours of x.
        let twice = &pivot + &pivot;
        for value in row.values_mut() {
            *value /= &twice;
            coefficient(work, value)?;
        }
        result = result.add(&x.add(&affine(&row, &ordered)).square().scale(&pivot));
        for (&j, u) in &row {
            let target = rows.entry(j).or_default();
            for (&k, v) in row.range(j..) {
                let delta = if j == k { &pivot } else { &twice } * u * v;
                coefficient(work, &delta)?;
                let value = target.entry(k).or_default();
                *value -= delta;
                coefficient(work, value)?;
                if value.is_zero() {
                    target.remove(&k);
                }
            }
        }
    }
    Ok(result)
}
