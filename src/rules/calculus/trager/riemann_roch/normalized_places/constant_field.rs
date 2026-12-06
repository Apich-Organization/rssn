//! Finite constant splitting over an admitted effective number field.
//! Each étale component supplies a checked embedding of the previous
//! field. The result retains that embedding along with all conjugates.

use num_traits::One;
use num_traits::Zero;

use super::super::coefficients::Coefficients;
use super::super::coefficients::Polynomials;
use super::LocalBudget;
use super::Number;
use super::NumberField;
use super::Q;
use super::Stop;
use super::checkpoint;
use super::residue;

pub(in crate::rules::calculus) struct ConstantSplitting {
    pub(in crate::rules::calculus) modulus: Vec<Q>,
    /// Original primitive generator in the new power basis.
    pub(in crate::rules::calculus) original: Vec<Q>,
    /// A complete root table, one row per supplied square-free equation.
    pub(in crate::rules::calculus) roots: Vec<Vec<Vec<Q>>>,
}

/// Coefficients are ascending powers of the original constant generator.
/// Both the original modulus and each equation are monic. A finite search
/// limit or incomplete factorization returns an undecided result.
pub(in crate::rules::calculus) fn split_constant_polynomials(
    modulus: &[Q],
    equations: &[Vec<Vec<Q>>],
    max_degree: usize,
) -> Option<ConstantSplitting> {
    let budget = LocalBudget::default();
    let (field, original) = residue::monic_root(modulus, budget).ok()?;
    let evaluate = |coefficients: &[Q]| {
        coefficients
            .iter()
            .rev()
            .fold(field.embed(Q::zero()), |value, coefficient| {
                field.add(
                    &field.mul(&value, &original),
                    &field.embed(coefficient.clone()),
                )
            })
    };
    let equations = equations
        .iter()
        .map(|polynomial| polynomial.iter().map(|value| evaluate(value)).collect())
        .collect();
    let (field, original, roots) =
        split_number_field(field, original, equations, max_degree, budget).ok()?;
    Some(ConstantSplitting {
        modulus: field
            .generator()
            .iter()
            .cloned()
            .map(Q::from_integer)
            .collect(),
        original: original.coordinates().to_vec(),
        roots: roots
            .into_iter()
            .map(|row| {
                row.into_iter()
                    .map(|root| root.coordinates().to_vec())
                    .collect()
            })
            .collect(),
    })
}

pub(super) fn split_number_field(
    mut field: NumberField,
    mut original: Number,
    mut equations: Vec<Vec<Number>>,
    max_degree: usize,
    budget: LocalBudget,
) -> Result<(NumberField, Number, Vec<Vec<Number>>), Stop> {
    if field.generator().len().saturating_sub(1) > max_degree {
        return Err(Stop::Budget);
    }
    let mut roots = vec![Vec::new(); equations.len()];
    for index in 0..equations.len() {
        let equation = &equations[index];
        let degree = equation.len().checked_sub(1).ok_or(Stop::Unsupported)?;
        let one = field.embed(Q::one());
        let polynomial = Polynomials(&field);
        if degree == 0
            || equation.last() != Some(&one)
            || polynomial
                .gcd(equation, &polynomial.derivative(equation))
                .is_none_or(|value| value != [one])
        {
            return Err(Stop::Unsupported);
        }
        while roots[index].len() < degree {
            checkpoint()?;
            let mut remaining = equations[index].clone();
            for previous in &roots[index] {
                remaining = Polynomials(&field)
                    .div_exact(&remaining, &linear(&field, previous))
                    .ok_or(Stop::Arithmetic)?;
            }
            let component = residue::closed_points(&field, &remaining, budget)?
                .into_iter()
                .filter(|entry| entry.field.generator().len().saturating_sub(1) <= max_degree)
                .min_by_key(|entry| entry.field.generator().len())
                .ok_or(Stop::Budget)?;
            original = component.lift(&original);
            for value in equations
                .iter_mut()
                .flatten()
                .chain(roots.iter_mut().flatten())
            {
                *value = component.lift(value);
            }
            roots[index].push(component.root);
            field = component.field;
        }
    }
    let polynomial = Polynomials(&field);
    for (equation, roots) in equations.iter().zip(&roots) {
        let mut product = vec![field.embed(Q::one())];
        for root in roots {
            checkpoint()?;
            product = polynomial.mul(&product, &linear(&field, root));
        }
        if &product != equation {
            return Err(Stop::Arithmetic);
        }
    }
    Ok((field, original, roots))
}

fn linear(
    field: &NumberField,
    value: &Number,
) -> [Number; 2] {
    [
        field.sub(&field.embed(Q::zero()), value),
        field.embed(Q::one()),
    ]
}

pub(in crate::rules::calculus) struct ConstantComponent {
    pub(in crate::rules::calculus) modulus: Vec<Q>,
    pub(in crate::rules::calculus) previous: Vec<Q>,
    pub(in crate::rules::calculus) root: Vec<Q>,
}

/// The arithmetic components of adjoining a root. Selecting a particular
/// analytic embedding is a separate task, using both images returned here.
pub(in crate::rules::calculus) fn constant_components(
    old_modulus: &[Q],
    polynomial: &[Q],
    max_degree: usize,
) -> Option<Vec<ConstantComponent>> {
    let budget = LocalBudget::default();
    let (field, original) = residue::monic_root(old_modulus, budget).ok()?;
    let equation = polynomial
        .iter()
        .cloned()
        .map(|q| field.embed(q))
        .collect::<Vec<_>>();
    let poly = Polynomials(&field);
    if poly.gcd(&equation, &poly.derivative(&equation))?.len() != 1 {
        return None;
    }
    let components = residue::closed_points(&field, &equation, budget).ok()?;
    Some(
        components
            .into_iter()
            .filter_map(|component| {
                if component.field.generator().len().saturating_sub(1) > max_degree {
                    return None;
                }
                let old = component.lift(&original);
                Some(ConstantComponent {
                    modulus: component
                        .field
                        .generator()
                        .iter()
                        .cloned()
                        .map(Q::from_integer)
                        .collect(),
                    previous: old.coordinates().to_vec(),
                    root: component.root.coordinates().to_vec(),
                })
            })
            .collect(),
    )
}
