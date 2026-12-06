//! Normal residues in a recursive coefficient field. The independent
//! powers are checked by a square pivot minor, separate from the search
//! for an annihilating polynomial. A failed operation has no implication
//! about the integrand's elementarity.

use super::Exact;
use super::FieldError;
use super::Polynomial;
use super::Q;
use super::Value;
use super::check_polynomial;
use super::checkpoint;
use super::normal::NormalPole;
use super::poly;
use crate::rules::calculus::risch::elem::Coeff;
use crate::rules::poly::univariate;

#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct ResiduePolynomial {
    relation: Polynomial,
    pivot_coordinates: Vec<usize>,
}

impl ResiduePolynomial {
    pub(super) fn derive(pole: &NormalPole) -> Exact<Self> {
        let dimension = poly::degree(&pole.factor).ok_or(FieldError::InvalidRelation)?;
        let relation = poly::residue_minimal_polynomial(&pole.residue, &pole.factor, dimension)
            .ok_or(FieldError::Arithmetic)?;
        check_polynomial(&relation)?;
        let degree = poly::degree(&relation).ok_or(FieldError::Arithmetic)?;
        if degree == 0 || degree > dimension {
            return Err(FieldError::Arithmetic);
        }
        let mut basis: Vec<(usize, Polynomial)> = Vec::new();
        let mut power = vec![Value::one()];
        for _ in 0..degree {
            checkpoint()?;
            let mut row = power.clone();
            for (pivot, previous) in &basis {
                if let Some(coefficient) = row.get(*pivot).filter(|c| !c.is_zero()) {
                    row = poly::sub(&row, &poly::scale(previous, coefficient));
                }
            }
            check_polynomial(&row)?;
            let pivot = poly::degree(&row).ok_or(FieldError::Arithmetic)?;
            let inverse = row[pivot].reciprocal()?;
            let row = poly::scale(&row, &inverse);
            check_polynomial(&row)?;
            basis.push((pivot, row));
            power = modular_product(&power, &pole.residue, &pole.factor)?;
        }
        let witness = Self {
            relation,
            pivot_coordinates: basis
                .into_iter()
                .map(|(coordinate, _)| coordinate)
                .collect(),
        };
        if !witness.check(pole)? {
            return Err(FieldError::Arithmetic);
        }
        Ok(witness)
    }

    pub(super) fn check(
        &self,
        pole: &NormalPole,
    ) -> Exact<bool> {
        let dimension = poly::degree(&pole.factor).ok_or(FieldError::InvalidRelation)?;
        let count = self.pivot_coordinates.len();
        if count == 0
            || self.relation.len() != count + 1
            || !self.relation[count].is_one()
            || self
                .pivot_coordinates
                .iter()
                .any(|&pivot| pivot >= dimension)
        {
            return Ok(false);
        }
        check_polynomial(&self.relation)?;
        let mut power = vec![Value::one()];
        let mut zero = Vec::new();
        let mut minor = Vec::with_capacity(count);
        for coefficient in &self.relation {
            checkpoint()?;
            zero = poly::add(&zero, &poly::scale(&power, coefficient));
            if minor.len() < count {
                minor.push(
                    self.pivot_coordinates
                        .iter()
                        .map(|&pivot| power.get(pivot).cloned().unwrap_or_else(Value::zero))
                        .collect::<Vec<_>>(),
                );
                power = modular_product(&power, &pole.residue, &pole.factor)?;
            }
        }
        check_polynomial(&zero)?;
        if !poly::is_zero(&zero) {
            return Ok(false);
        }
        // Columns are in witness order. Verification only needs the
        // stated minor, not an exhaustive rank search in the residue space.
        for pivot in 0..count {
            let diagonal = minor[pivot][pivot].reciprocal()?;
            for row in pivot + 1..count {
                let scale = minor[row][pivot].product(&diagonal)?;
                for column in pivot + 1..count {
                    minor[row][column] =
                        minor[row][column].difference(&minor[pivot][column].product(&scale)?)?;
                }
            }
        }
        Ok(true)
    }

    /// In a differential *field* the residues are all algebraic over the
    /// constants exactly when every coefficient of this monic relation
    /// has derivative zero. This condition by itself does not establish
    /// that a formal input presentation is an admitted field of functions.
    pub(super) fn constants_only(&self) -> Exact<bool> {
        for coefficient in &self.relation {
            if !coefficient.differential()?.is_zero() {
                return Ok(false);
            }
        }
        Ok(true)
    }

    fn roots_in_coefficient_field(&self) -> Exact<Option<Vec<Value>>> {
        if let [constant, _] = self.relation.as_slice() {
            return Ok(Some(vec![constant.neg()]));
        }
        let Some(rational) = self
            .relation
            .iter()
            .map(Value::as_q)
            .collect::<Option<Vec<_>>>()
        else {
            return Ok(None);
        };
        let Some((_, factors)) = univariate::factor_checked(&rational) else {
            return Ok(None);
        };
        let mut roots = Vec::new();
        for (factor, exponent) in factors {
            let ([constant, lead], 1) = (factor.as_slice(), exponent) else {
                return Ok(None);
            };
            let root = Q::new(-constant, lead.clone());
            roots.push(Value::from_q(&root));
        }
        if roots.len() != rational.len().saturating_sub(1) {
            return Ok(None);
        }
        Ok(Some(roots))
    }
}

pub(super) struct Logarithm {
    pub(super) weight: Value,
    pub(super) argument: Value,
}

/// Removes the normal simple part when its residue roots lie in the
/// current effective constants. Positive solutions are checked by the
/// combined logarithmic derivative, so the exact local relation is also
/// verified if the coefficient presentation is a separable algebra.
pub(super) fn logarithms(
    field: &super::Field,
    pole: &NormalPole,
) -> Exact<Option<(Vec<Logarithm>, Value)>> {
    let witness = ResiduePolynomial::derive(pole)?;
    if !witness.constants_only()? {
        return Ok(None);
    }
    let Some(roots) = witness.roots_in_coefficient_field()? else {
        return Ok(None);
    };
    logarithms_with_roots(field, pole, roots).map(Some)
}

fn logarithms_with_roots(
    field: &super::Field,
    pole: &NormalPole,
    roots: Vec<Value>,
) -> Exact<(Vec<Logarithm>, Value)> {
    let mut terms = Vec::new();
    let mut derivative = Value::zero();
    for weight in roots {
        if weight.is_zero() {
            continue;
        }
        let difference = poly::sub(&pole.residue, &[weight.clone()]);
        check_polynomial(&difference)?;
        let factor = poly::checked_gcd(&pole.factor, &difference).ok_or(FieldError::Arithmetic)?;
        check_polynomial(&factor)?;
        if factor.len() < 2 {
            return Err(FieldError::Arithmetic);
        }
        let argument = field.fraction(factor, vec![Value::one()])?;
        derivative =
            derivative.sum(&weight.product(&argument.differential()?.quotient(&argument)?)?)?;
        terms.push(Logarithm { weight, argument });
    }
    let expected = field.fraction(pole.numerator.clone(), pole.factor.clone())?;
    if derivative != expected {
        return Err(FieldError::Arithmetic);
    }
    Ok((terms, derivative))
}

pub(super) struct SplitLogarithms {
    pub(super) extension: super::Field,
    pub(super) modulus: Vec<Q>,
    pub(super) map: super::mapping::DifferentialMap,
    pub(super) terms: Vec<Logarithm>,
    pub(super) derivative: Value,
}

/// Factor every normal residue polynomial in one effective constant
/// field and transport the complete local logarithmic representation.
/// The result has no particular real or complex embedding attached.
pub(super) fn split_logarithms(
    field: &super::Field,
    poles: &[NormalPole],
    max_degree: usize,
) -> Exact<Option<SplitLogarithms>> {
    use super::Field;
    use super::Form;
    use super::Layer;
    let constants = field.constant_field();
    let old_modulus = match constants.0.as_ref() {
        | Layer::Rationals => vec![Q::zero(), Q::one()],
        | Layer::Algebraic {
            defining,
            number_field: true,
            ..
        } => {
            defining
                .iter()
                .map(Value::as_q)
                .collect::<Option<Vec<_>>>()
                .ok_or(FieldError::InvalidRelation)?
        },
        | _ => return Err(FieldError::InvalidRelation),
    };
    let mut equations = Vec::new();
    for pole in poles {
        let witness = ResiduePolynomial::derive(pole)?;
        if !witness.constants_only()? {
            return Ok(None);
        }
        let coefficients = witness
            .relation
            .iter()
            .map(|value| {
                match &value.0 {
                    | Form::Rational(r) => Some(vec![r.clone()]),
                    | Form::Algebraic { field, coefficients } if *field == constants => {
                        coefficients.iter().map(Value::as_q).collect()
                    },
                    | _ => None,
                }
            })
            .collect::<Option<Vec<_>>>();
        let Some(coefficients) = coefficients else {
            return Ok(None);
        };
        equations.push(coefficients);
    }
    let Some(split) = crate::rules::calculus::trager::split_constant_polynomials(
        &old_modulus,
        &equations,
        max_degree,
    ) else {
        return Ok(None);
    };
    // Degree one means the existing rational path would also suffice.
    if split.modulus.len() <= 2 {
        return Ok(None);
    }
    let extension = Field::number_field(&split.modulus)?;
    let coordinates = |coefficients: &[Q]| {
        extension.coefficients(coefficients.iter().map(Value::from_q).collect())
    };
    let original = if old_modulus.len() > 2 {
        Some(coordinates(&split.original)?)
    } else {
        None
    };
    let (target, map) = field.extend_constants(&extension, original)?;
    let lift = |coefficients: &[Value]| {
        coefficients
            .iter()
            .map(|coefficient| map.apply(coefficient))
            .collect::<Exact<Vec<_>>>()
    };
    let mut terms = Vec::new();
    let mut derivative = Value::zero();
    for (pole, roots) in poles.iter().zip(split.roots) {
        let lifted = NormalPole {
            factor: lift(&pole.factor)?,
            numerator: lift(&pole.numerator)?,
            residue: lift(&pole.residue)?,
        };
        let roots = roots
            .iter()
            .map(|root| coordinates(root))
            .collect::<Exact<Vec<_>>>()?;
        let (logarithms, part) = logarithms_with_roots(&target, &lifted, roots)?;
        terms.extend(logarithms);
        derivative = derivative.sum(&part)?;
    }
    Ok(Some(SplitLogarithms {
        extension,
        modulus: split.modulus,
        map,
        terms,
        derivative,
    }))
}

fn modular_product(
    a: &[Value],
    b: &[Value],
    modulus: &[Value],
) -> Exact<Polynomial> {
    let product = poly::mul(a, b);
    check_polynomial(&product)?;
    let remainder = poly::divrem(&product, modulus)
        .ok_or(FieldError::Arithmetic)?
        .1;
    check_polynomial(&remainder)?;
    Ok(remainder)
}
