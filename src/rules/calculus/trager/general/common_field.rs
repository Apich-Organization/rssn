//! Candidate exact common fields for all normalized residue values.
//! The projection checks that the field contains every required conjugate.
//! An unsuccessful candidate is an unknown, never a residue obstruction.

use std::collections::BTreeMap;

use num_rational::BigRational as Q;
use num_traits::One;
use num_traits::Zero;

use crate::rules::poly::univariate::QPoly;
use crate::rules::poly::univariate::{
    self as poly,
};

use super::super::super::algebraic_field as rational;
use super::super::field::Element;
use super::super::riemann_roch::NumberField;
use super::super::riemann_roch::normalized_places::Curve;
use super::super::riemann_roch::normalized_places::LocalBudget;
use super::super::riemann_roch::normalized_places::residue_directions::Options;
use super::super::riemann_roch::normalized_places::residue_directions::PreparedResidues;
use super::super::riemann_roch::normalized_places::residue_directions::Projection;

const MAX_CONSTANT_DEGREE: usize = 16;
const MAX_RESIDUE_FIELDS: usize = 6;
const MAX_SQUARE_CLASSES: usize = 4;

pub(super) fn project(
    curve: &Curve,
    input: &Element,
    local: LocalBudget,
) -> Option<Projection> {
    let residues = PreparedResidues::new(curve, input, local).ok()?;
    let mut irrational = residues
        .minimal_polynomials()
        .filter(|poly| poly.len() > 2)
        .peekable();
    irrational.peek()?;
    if irrational.clone().all(|polynomial| polynomial.len() == 3) {
        let mut squares = Vec::new();
        for polynomial in irrational {
            insert_discriminant(&mut squares, polynomial)?;
        }
        let field = multiquadratic(&squares)?;
        return residues.project(&field, Options::default(), local).ok();
    }
    if let Ok(proof) = residues.project_over_splitting_field(MAX_CONSTANT_DEGREE, local) {
        return Some(proof);
    }
    // A residue field can already contain all the roots even if the
    // generic extension search hit its tensor or degree budget.
    let mut candidates = BTreeMap::new();
    for field in residues.point_fields() {
        let degree = field.generator().len() - 1;
        if degree > 1 && degree <= MAX_CONSTANT_DEGREE {
            candidates
                .entry(field.generator().to_vec())
                .or_insert(field);
        }
    }
    let mut candidates = candidates.into_values().collect::<Vec<_>>();
    candidates.sort_by_key(|field| field.generator().len());
    for candidate in candidates.into_iter().take(MAX_RESIDUE_FIELDS) {
        crate::cancellation::checkpoint().ok()?;
        if let Ok(proof) = residues.project(candidate, Options::default(), local) {
            return Some(proof);
        }
    }
    None
}

fn insert_discriminant(
    squares: &mut Vec<Q>,
    polynomial: &[Q],
) -> Option<()> {
    let [constant, linear, leading] = polynomial else {
        return None;
    };
    if !leading.is_one() {
        return None;
    }
    let discriminant = linear * linear - Q::from_integer(4.into()) * constant;
    if discriminant.is_zero() {
        return None;
    }
    for mask in 0..(1 << squares.len()) {
        let product = squares
            .iter()
            .enumerate()
            .filter(|(index, _)| mask & (1 << index) != 0)
            .fold(Q::one(), |product, (_, square)| product * square);
        if rational::rational_sqrt(&(&discriminant / product)).is_some() {
            return Some(());
        }
    }
    if squares.len() >= MAX_SQUARE_CLASSES {
        return None;
    }
    squares.push(discriminant);
    Some(())
}

fn multiquadratic(squares: &[Q]) -> Option<NumberField> {
    if squares.is_empty() {
        return None;
    }
    let mut polynomial = vec![Q::zero(), Q::one()];
    for square in squares {
        // Replace theta by theta+sqrt(a*b) when its square class is a/b.
        let integer_square = Q::from_integer(square.numer() * square.denom());
        let mut even = Vec::<Q>::new();
        let mut odd = Vec::<Q>::new();
        for coefficient in polynomial.iter().rev() {
            let next_odd = poly::add(&shift(odd.clone()), &even);
            let next_even = poly::add(
                &poly::add(&shift(even), &rational::scale(&odd, &integer_square)),
                std::slice::from_ref(coefficient),
            );
            odd = next_odd;
            even = next_even;
        }
        polynomial = poly::sub(
            &poly::mul(&even, &even),
            &rational::scale(&poly::mul(&odd, &odd), &integer_square),
        );
    }
    let generator = polynomial
        .into_iter()
        .map(|coefficient| coefficient.is_integer().then(|| coefficient.to_integer()))
        .collect::<Option<Vec<_>>>()?;
    NumberField::new(generator).ok()
}

fn shift(mut polynomial: QPoly) -> QPoly {
    if !polynomial.is_empty() {
        polynomial.insert(0, Q::zero());
    }
    polynomial
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn nonsplit_real_cubic_residues_construct_their_sextic_splitting_field() {
        let q = |coefficients: &[i64]| {
            coefficients
                .iter()
                .map(|&v| Q::from_integer(v.into()))
                .collect::<QPoly>()
        };
        let defining = vec![q(&[1, 0, -1]), q(&[-4]), Vec::new(), q(&[1])];
        let curve = Curve::new(defining.clone()).unwrap();
        assert!(curve.plane_model().is_none());
        let extension = curve.extension();
        let y = extension.generator();
        let cubic = extension
            .element(vec![
                super::super::super::super::algebraic_field::Frac::polynomial(&q(&[1])),
                super::super::super::super::algebraic_field::Frac::polynomial(&q(&[-4])),
                super::super::super::super::algebraic_field::Frac::zero(),
                super::super::super::super::algebraic_field::Frac::polynomial(&q(&[1])),
            ])
            .unwrap();
        let density = extension
            .mul(
                &extension.derivative(&y).unwrap(),
                &extension.inverse(&cubic).unwrap(),
            )
            .unwrap();
        let local = LocalBudget::default();
        let residues = PreparedResidues::new(&curve, &density, local).unwrap();
        assert!(
            residues
                .point_fields()
                .all(|field| field.generator().len() <= 4)
        );
        let projection = residues
            .project_over_splitting_field(MAX_CONSTANT_DEGREE, local)
            .unwrap();
        assert_eq!(projection.field().generator().len(), 7);
        assert_eq!(projection.directions().len(), 2);
        assert!(
            projection
                .check(&curve, &density, projection.field(), local)
                .unwrap()
        );
    }

    #[test]
    fn exact_square_class_basis_does_not_duplicate_a_dependent_radical() {
        let q = |v: i64| Q::from_integer(v.into());
        let mut classes = Vec::new();
        for d in [2, 3, 6] {
            insert_discriminant(&mut classes, &[q(-d), q(0), q(1)]).unwrap();
        }
        assert_eq!(classes.len(), 2);
        let field = multiquadratic(&classes).unwrap();
        assert_eq!(
            field.generator(),
            &[16.into(), 0.into(), (-40).into(), 0.into(), 1.into()]
        );
    }
    #[test]
    fn one_closed_point_field_contains_all_quadratic_residue_conjugates() {
        let q = |coefficients: &[i64]| {
            coefficients
                .iter()
                .map(|&c| Q::from_integer(c.into()))
                .collect()
        };
        let curve = Curve::new(vec![q(&[0, 1]), q(&[-2, 0, -1]), Vec::new(), q(&[1])]).unwrap();
        let input = curve
            .extension()
            .element(vec![
                super::super::super::super::algebraic_field::Frac::zero(),
                super::super::super::super::algebraic_field::Frac::new(&q(&[1]), &q(&[0, 1]))
                    .unwrap(),
            ])
            .unwrap();
        let local = LocalBudget::default();
        use super::super::super::riemann_roch::normalized_places::second_kind::PolarReduction;
        use super::super::super::riemann_roch::normalized_places::second_kind::hermite_reduce;
        let PolarReduction::Reduced(reduction) = hermite_reduce(
            &curve,
            &input,
            super::super::super::reduction::Budget::default(),
            local,
        )
        .unwrap() else {
            panic!("expected the higher poles to reduce")
        };
        let input = reduction.residual();
        let proof = project(&curve, input, local).unwrap();
        assert_eq!(proof.field().generator().len(), 3);
        assert_eq!(proof.directions().len(), 1);
        assert!(proof.check(&curve, input, proof.field(), local).unwrap());
    }
}
