//! Normal forms and differentiation in the presented tower.

use super::Exact;
use super::Field;
use super::FieldError;
use super::Form;
use super::Layer;
use super::Monomial;
use super::Polynomial;
use super::Value;
use super::check_polynomial;
use super::checkpoint;
use crate::rules::calculus::risch::Q;
use crate::rules::calculus::risch::elem::Coeff;
use crate::rules::calculus::risch::poly;

impl Field {
    pub(super) fn fraction(
        &self,
        numerator: Polynomial,
        denominator: Polynomial,
    ) -> Exact<Value> {
        let Layer::RationalFunction { base, .. } = self.0.as_ref() else {
            return Err(FieldError::PresentationMismatch);
        };
        for coefficient in numerator.iter().chain(&denominator) {
            base.check(coefficient)?;
        }
        let numerator = poly::trim(numerator);
        let denominator = poly::trim(denominator);
        let lead = denominator
            .last()
            .ok_or(FieldError::NonUnit)?
            .reciprocal()?;
        if numerator.is_empty() {
            return Ok(Value::zero());
        }
        if denominator.len() == 1 {
            let numerator = poly::scale(&numerator, &lead);
            return self.fraction_normalized(numerator, vec![Value::one()]);
        }
        if matches!(base.0.as_ref(), Layer::Rationals) {
            let rational = |coefficients: &[Value]| {
                coefficients
                    .iter()
                    .map(Value::as_q)
                    .collect::<Option<Vec<_>>>()
                    .ok_or(FieldError::Arithmetic)
            };
            let fraction = crate::rules::calculus::algebraic_field::Frac::new(
                &rational(&numerator)?,
                &rational(&denominator)?,
            )
            .ok_or(FieldError::Arithmetic)?;
            return self.fraction_normalized(
                fraction.num.iter().map(Value::from_q).collect(),
                fraction.den.iter().map(Value::from_q).collect(),
            );
        }
        checkpoint()?;
        let common = poly::checked_gcd(&numerator, &denominator).ok_or(FieldError::Arithmetic)?;
        let numerator = poly::exact_div(&numerator, &common).ok_or(FieldError::Arithmetic)?;
        let denominator = poly::exact_div(&denominator, &common).ok_or(FieldError::Arithmetic)?;
        let scale = denominator
            .last()
            .ok_or(FieldError::Arithmetic)?
            .reciprocal()?;
        let numerator = poly::scale(&numerator, &scale);
        let denominator = poly::scale(&denominator, &scale);
        self.fraction_normalized(numerator, denominator)
    }

    fn fraction_normalized(
        &self,
        numerator: Polynomial,
        denominator: Polynomial,
    ) -> Exact<Value> {
        check_polynomial(&numerator)?;
        check_polynomial(&denominator)?;
        if !denominator.last().is_some_and(Coeff::is_one) {
            return Err(FieldError::Arithmetic);
        }
        if denominator.len() == 1 && numerator.len() <= 1 {
            return Ok(numerator.into_iter().next().unwrap_or_else(Value::zero));
        }
        Ok(Value(Form::Fraction {
            field: self.clone(),
            numerator,
            denominator,
        }))
    }

    pub(super) fn coefficients(
        &self,
        coefficients: Polynomial,
    ) -> Exact<Value> {
        let Layer::Algebraic { base, defining, .. } = self.0.as_ref() else {
            return Err(FieldError::PresentationMismatch);
        };
        for coefficient in &coefficients {
            base.check(coefficient)?;
        }
        let coefficients = if coefficients.len() >= defining.len() {
            poly::divrem(&coefficients, defining)
                .ok_or(FieldError::Arithmetic)?
                .1
        } else {
            poly::trim(coefficients)
        };
        check_polynomial(&coefficients)?;
        if coefficients.len() <= 1 {
            return Ok(coefficients.into_iter().next().unwrap_or_else(Value::zero));
        }
        Ok(Value(Form::Algebraic {
            field: self.clone(),
            coefficients,
        }))
    }

    pub(super) fn alpha_derivative(&self) -> Exact<Polynomial> {
        match self.0.as_ref() {
            | Layer::RationalFunction {
                rate,
                kind: Monomial::Hyperexponential,
                ..
            } => Ok(vec![Value::zero(), rate.clone()]),
            | Layer::RationalFunction {
                rate,
                kind: Monomial::Tangent,
                ..
            } => Ok(vec![rate.clone(), Value::zero(), rate.clone()]),
            | Layer::RationalFunction { rate, .. } => Ok(vec![rate.clone()]),
            | Layer::Algebraic { derivative, .. } => Ok(derivative.clone()),
            | Layer::Rationals => Err(FieldError::PresentationMismatch),
        }
    }
}

impl Value {
    pub(super) fn sum(
        &self,
        other: &Self,
    ) -> Exact<Self> {
        let field = join(self, other)?;
        if self.is_zero() {
            return Ok(other.clone());
        }
        if other.is_zero() {
            return Ok(self.clone());
        }
        let Some(field) = field else {
            return rational_pair(self, other, |left, right| left + right);
        };
        match field.0.as_ref() {
            | Layer::Algebraic { .. } => {
                field.coefficients(poly::add(
                    &coordinates(self, field),
                    &coordinates(other, field),
                ))
            },
            | Layer::RationalFunction { .. } => {
                let (ln, ld) = fraction_coordinates(self, field);
                let (rn, rd) = fraction_coordinates(other, field);
                if ld == rd {
                    return field.fraction(poly::add(&ln, &rn), ld);
                }
                let shared = super::normal::gcd(&ld, &rd)?;
                let left_only = super::normal::divide(&ld, &shared)?;
                let right_only = super::normal::divide(&rd, &shared)?;
                let numerator =
                    poly::add(&poly::mul(&ln, &right_only), &poly::mul(&rn, &left_only));
                if numerator.is_empty() {
                    return Ok(Value::zero());
                }
                // The two reduced numerators are coprime to their own
                // denominators, so cancellation is confined to `shared`.
                let cancel = super::normal::gcd(&numerator, &shared)?;
                let numerator = super::normal::divide(&numerator, &cancel)?;
                let denominator = poly::mul(
                    &left_only,
                    &poly::mul(&right_only, &super::normal::divide(&shared, &cancel)?),
                );
                field.fraction_normalized(numerator, denominator)
            },
            | Layer::Rationals => Err(FieldError::PresentationMismatch),
        }
    }

    pub(super) fn difference(
        &self,
        other: &Self,
    ) -> Exact<Self> {
        self.sum(&other.neg())
    }

    pub(super) fn product(
        &self,
        other: &Self,
    ) -> Exact<Self> {
        let field = join(self, other)?;
        if self.is_zero() || other.is_zero() {
            return Ok(Self::zero());
        }
        if self.is_one() {
            return Ok(other.clone());
        }
        if other.is_one() {
            return Ok(self.clone());
        }
        let Some(field) = field else {
            return rational_pair(self, other, |left, right| left * right);
        };
        match field.0.as_ref() {
            | Layer::Algebraic { .. } => {
                field.coefficients(poly::mul(
                    &coordinates(self, field),
                    &coordinates(other, field),
                ))
            },
            | Layer::RationalFunction { .. } => {
                let (ln, ld) = fraction_coordinates(self, field);
                let (rn, rd) = fraction_coordinates(other, field);
                let left_cross = super::normal::gcd(&ln, &rd)?;
                let right_cross = super::normal::gcd(&rn, &ld)?;
                let numerator = poly::mul(
                    &super::normal::divide(&ln, &left_cross)?,
                    &super::normal::divide(&rn, &right_cross)?,
                );
                let denominator = poly::mul(
                    &super::normal::divide(&ld, &right_cross)?,
                    &super::normal::divide(&rd, &left_cross)?,
                );
                if numerator.is_empty() {
                    return Ok(Value::zero());
                }
                field.fraction_normalized(numerator, denominator)
            },
            | Layer::Rationals => Err(FieldError::PresentationMismatch),
        }
    }

    pub(super) fn quotient(
        &self,
        divisor: &Self,
    ) -> Exact<Self> {
        self.product(&divisor.reciprocal()?)
    }

    pub(super) fn reciprocal(&self) -> Exact<Self> {
        self.ensure_finished()?;
        match &self.0 {
            | Form::Rational(value) => {
                if value.is_zero() {
                    return Err(FieldError::NonUnit);
                }
                Ok(Self::from_q(&value.recip()))
            },
            | Form::Fraction {
                field,
                numerator,
                denominator,
            } => field.fraction(denominator.clone(), numerator.clone()),
            | Form::Algebraic { field, coefficients } => {
                let Layer::Algebraic { defining, .. } = field.0.as_ref() else {
                    return Err(FieldError::PresentationMismatch);
                };
                if let ([constant, linear, _], [real, imaginary]) =
                    (defining.as_slice(), coefficients.as_slice())
                {
                    let conjugate_real = real.difference(&linear.product(imaginary)?)?;
                    let norm = real
                        .product(&conjugate_real)?
                        .sum(&constant.product(&imaginary.power(2)?)?)?;
                    let inverse = norm.reciprocal()?;
                    let conjugate = field.coefficients(vec![
                        conjugate_real.product(&inverse)?,
                        imaginary.neg().product(&inverse)?,
                    ])?;
                    if !self.product(&conjugate)?.is_one() {
                        return Err(FieldError::Arithmetic);
                    }
                    return Ok(conjugate);
                }
                let common =
                    poly::checked_gcd(coefficients, defining).ok_or(FieldError::Arithmetic)?;
                if common.len() > 1 {
                    return Err(FieldError::NonUnit);
                }
                let inverse =
                    poly::inverse_mod(coefficients, defining).ok_or(FieldError::Arithmetic)?;
                let inverse = field.coefficients(inverse)?;
                if !self.product(&inverse)?.is_one() {
                    return Err(FieldError::Arithmetic);
                }
                Ok(inverse)
            },
            | Form::Unfinished(error) => Err(*error),
        }
    }

    pub(super) fn power(
        &self,
        exponent: i64,
    ) -> Exact<Self> {
        self.ensure_finished()?;
        let mut power = if exponent < 0 {
            self.reciprocal()?
        } else {
            self.clone()
        };
        let mut exponent = exponent.unsigned_abs();
        let mut result = Self::one();
        while exponent != 0 {
            checkpoint()?;
            if exponent & 1 == 1 {
                result = result.product(&power)?;
            }
            exponent >>= 1;
            if exponent > 0 {
                power = power.product(&power)?;
            }
        }
        Ok(result)
    }

    pub(super) fn differential(&self) -> Exact<Self> {
        checkpoint()?;
        match &self.0 {
            | Form::Rational(_) => Ok(Self::zero()),
            | Form::Fraction {
                field,
                numerator,
                denominator,
            } => {
                let generator_rate = field.alpha_derivative()?;
                let dn = differential_polynomial(numerator, &generator_rate)?;
                let dd = differential_polynomial(denominator, &generator_rate)?;
                let shared = super::normal::gcd(denominator, &dd)?;
                let reduced_denominator = super::normal::divide(denominator, &shared)?;
                let reduced_derivative = super::normal::divide(&dd, &shared)?;
                field.fraction(
                    poly::sub(
                        &poly::mul(&dn, &reduced_denominator),
                        &poly::mul(numerator, &reduced_derivative),
                    ),
                    poly::mul(denominator, &reduced_denominator),
                )
            },
            | Form::Algebraic { field, coefficients } => {
                field.coefficients(differential_polynomial(
                    coefficients,
                    &field.alpha_derivative()?,
                )?)
            },
            | Form::Unfinished(error) => Err(*error),
        }
    }
}

pub(super) fn differential_polynomial(
    polynomial: &[Value],
    generator_rate: &[Value],
) -> Exact<Polynomial> {
    let direct = polynomial
        .iter()
        .map(Value::differential)
        .collect::<Exact<Vec<_>>>()?;
    let result = poly::add(
        &direct,
        &poly::mul(&poly::formal_derivative(polynomial), generator_rate),
    );
    check_polynomial(&result)?;
    Ok(result)
}

fn join<'a>(
    left: &'a Value,
    right: &'a Value,
) -> Exact<Option<&'a Field>> {
    left.ensure_finished()?;
    right.ensure_finished()?;
    match (left.field(), right.field()) {
        | (None, None) => Ok(None),
        | (Some(field), None) | (None, Some(field)) => Ok(Some(field)),
        | (Some(a), Some(b)) if a.admits_field(b) => Ok(Some(a)),
        | (Some(a), Some(b)) if b.admits_field(a) => Ok(Some(b)),
        | _ => Err(FieldError::PresentationMismatch),
    }
}

fn rational_pair(
    left: &Value,
    right: &Value,
    op: impl FnOnce(&Q, &Q) -> Q,
) -> Exact<Value> {
    match (&left.0, &right.0) {
        | (Form::Rational(left), Form::Rational(right)) => Ok(Value::from_q(&op(left, right))),
        | _ => Err(FieldError::PresentationMismatch),
    }
}

pub(super) fn coordinates(
    value: &Value,
    field: &Field,
) -> Polynomial {
    match &value.0 {
        | Form::Algebraic {
            field: source,
            coefficients,
        } if source == field => coefficients.clone(),
        | _ => vec![value.clone()],
    }
}

pub(super) fn fraction_coordinates(
    value: &Value,
    field: &Field,
) -> (Polynomial, Polynomial) {
    match &value.0 {
        | Form::Fraction {
            field: source,
            numerator,
            denominator,
        } if source == field => (numerator.clone(), denominator.clone()),
        | _ => (vec![value.clone()], vec![Value::one()]),
    }
}

/// Convolves polynomials over a rational coefficient layer with one
/// shared denominator. A numerator convolution runs entirely in the
/// lower layer, so it avoids normalizing a fraction for every scalar
/// product and every accumulation of the same coefficient.
pub(super) fn multiply_with_common_denominator(
    left: &[Value],
    right: &[Value],
) -> Exact<Polynomial> {
    if left.len() <= 1 || right.len() <= 1 {
        let product = poly::mul(left, right);
        check_polynomial(&product)?;
        return Ok(product);
    }
    let mut field = None;
    for value in left.iter().chain(right) {
        if let Some(candidate) = value.field()
            && field
                .as_ref()
                .is_none_or(|current| candidate.admits_field(current))
        {
            field = Some(candidate.clone());
        }
    }
    let Some(field) =
        field.filter(|field| matches!(field.0.as_ref(), Layer::RationalFunction { .. }))
    else {
        let product = poly::mul(left, right);
        check_polynomial(&product)?;
        return Ok(product);
    };
    let (left, left_denominator) = clear_coefficients(&field, left)?;
    let (right, right_denominator) = clear_coefficients(&field, right)?;
    let denominator = poly::mul(&left_denominator, &right_denominator);
    check_polynomial(&denominator)?;
    let mut product = vec![Vec::new(); left.len() + right.len() - 1];
    for (i, left) in left.iter().enumerate() {
        checkpoint()?;
        for (j, right) in right.iter().enumerate() {
            let coefficient = poly::mul(left, right);
            product[i + j] = poly::add(&product[i + j], &coefficient);
        }
    }
    let product = product
        .into_iter()
        .map(|coefficient| field.fraction(coefficient, denominator.clone()))
        .collect::<Exact<Vec<_>>>()?;
    Ok(poly::trim(product))
}

fn clear_coefficients(
    field: &Field,
    polynomial: &[Value],
) -> Exact<(Vec<Polynomial>, Polynomial)> {
    let mut common = vec![Value::one()];
    let mut coefficients = Vec::new();
    for value in polynomial {
        field.check(value)?;
        let (numerator, denominator) = fraction_coordinates(value, field);
        if denominator.len() > 1 && denominator != common {
            let overlap = super::normal::gcd(&common, &denominator)?;
            let extra = super::normal::divide(&denominator, &overlap)?;
            common = poly::mul(&common, &extra);
            check_polynomial(&common)?;
        }
        coefficients.push((numerator, denominator));
    }
    for (numerator, denominator) in &mut coefficients {
        if *denominator == common {
            continue;
        }
        let scale = super::normal::divide(&common, denominator)?;
        *numerator = poly::mul(numerator, &scale);
        check_polynomial(numerator)?;
    }
    Ok((
        coefficients
            .into_iter()
            .map(|(numerator, _)| numerator)
            .collect(),
        common,
    ))
}
