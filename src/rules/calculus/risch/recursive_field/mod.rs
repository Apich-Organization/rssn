//! Exact arithmetic for finite towers of differential field presentations.
//!
//! A value is represented in the least layer that contains it. Independent
//! presentations are related by a checked map instead of being identified
//! by generator names or by their positions in two different towers.

mod admission;
mod arithmetic;
mod cache;
mod constants;
mod expression;
mod factor;
mod mapping;
pub(super) mod normal;
mod obstruction;
mod polar_rde;
mod relative_kummer;
mod relative_residue;
mod residues;
mod specialization;
mod system;

use std::sync::Arc;

use super::Q;
use super::elem::Coeff;
use super::poly;
use super::tower::Tower;

pub(in crate::rules::calculus) use expression::TowerAnalysis;
pub(in crate::rules::calculus) use expression::analyze_expression;
pub(in crate::rules::calculus) use expression::check_monomial_obstruction;
pub(in crate::rules::calculus) use expression::check_normal_obstruction;
pub(in crate::rules::calculus) use expression::check_relative_obstruction;
pub(in crate::rules::calculus) use expression::reduce_expression;
pub(in crate::rules::calculus) use obstruction::MonomialObstruction;
pub(in crate::rules::calculus) use obstruction::NormalObstruction;
pub(in crate::rules::calculus) use obstruction::RelativePrincipalObstruction;

#[cfg(test)]
use mapping::DifferentialMap;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(super) enum FieldError {
    PresentationMismatch,
    InvalidRelation,
    NonUnit,
    Arithmetic,
    Cancelled,
}

type Exact<T> = Result<T, FieldError>;
type Polynomial = Vec<Value>;

#[derive(Clone, Debug)]
pub(super) struct Field(Arc<Layer>);

#[derive(Debug)]
enum Layer {
    Rationals,
    RationalFunction {
        base: Field,
        rate: Value,
        kind: Monomial,
        cache: cache::SharedCache,
    },
    Algebraic {
        base: Field,
        defining: Polynomial,
        derivative: Polynomial,
        number_field: bool,
        cache: cache::SharedCache,
    },
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(super) enum Monomial {
    Variable,
    Primitive,
    Hyperexponential,
    Tangent,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct Value(Form);

#[derive(Clone, Debug, Eq, PartialEq)]
enum Form {
    Rational(Q),
    Fraction {
        field: Field,
        numerator: Polynomial,
        denominator: Polynomial,
    },
    Algebraic {
        field: Field,
        coefficients: Polynomial,
    },
    // The existing polynomial kernel uses infallible coefficient methods.
    // An unfinished coefficient cannot pass for zero, a unit, or a checked
    // field value. It is rejected at every checked arithmetic boundary.
    Unfinished(FieldError),
}

impl PartialEq for Field {
    fn eq(
        &self,
        other: &Self,
    ) -> bool {
        Arc::ptr_eq(&self.0, &other.0)
            || matches!(
                (self.0.as_ref(), other.0.as_ref()),
                (Layer::Rationals, Layer::Rationals)
            )
    }
}

impl Eq for Field {}

impl Field {
    pub(super) fn ptr_id(&self) -> usize {
        Arc::as_ptr(&self.0) as usize
    }

    pub(super) fn cache(&self) -> Option<&cache::SharedCache> {
        match self.0.as_ref() {
            | Layer::Rationals => None,
            | Layer::RationalFunction { cache, .. } | Layer::Algebraic { cache, .. } => Some(cache),
        }
    }

    pub(super) fn rationals() -> Self {
        Self(Arc::new(Layer::Rationals))
    }

    pub(super) fn variable(&self) -> Exact<Self> {
        self.monomial(Value::one(), Monomial::Variable)
    }

    pub(super) fn primitive(
        &self,
        rate: Value,
    ) -> Exact<Self> {
        self.monomial(rate, Monomial::Primitive)
    }

    pub(super) fn hyperexponential(
        &self,
        rate: Value,
    ) -> Exact<Self> {
        self.monomial(rate, Monomial::Hyperexponential)
    }

    pub(super) fn tangent(
        &self,
        rate: Value,
    ) -> Exact<Self> {
        self.monomial(rate, Monomial::Tangent)
    }

    fn monomial(
        &self,
        rate: Value,
        kind: Monomial,
    ) -> Exact<Self> {
        self.check(&rate)?;
        let cache = self
            .cache()
            .cloned()
            .unwrap_or_else(cache::new_shared_cache);
        Ok(Self(Arc::new(Layer::RationalFunction {
            base: self.clone(),
            rate,
            kind,
            cache,
        })))
    }

    /// Admits the finite separable presentation for exact arithmetic.
    /// A positive identity then holds on every component. Reducibility
    /// is decided separately before issuing branch-specific obstructions.
    pub(super) fn algebraic(
        &self,
        defining: Polynomial,
    ) -> Exact<Self> {
        self.adjoin(defining, false)
    }

    /// Checks irreducibility of a finite constant field over Q.
    pub(super) fn number_field(defining: &[Q]) -> Exact<Self> {
        use crate::rules::poly::univariate;
        let (_, factors) = univariate::factor_checked(defining).ok_or(FieldError::Arithmetic)?;
        if !matches!(factors.as_slice(), [(factor, 1)] if factor.len() == defining.len()) {
            return Err(FieldError::InvalidRelation);
        }
        Self::rationals().adjoin(defining.iter().map(Value::from_q).collect(), true)
    }

    fn adjoin(
        &self,
        defining: Polynomial,
        number_field: bool,
    ) -> Exact<Self> {
        checkpoint()?;
        check_polynomial(&defining)?;
        for coefficient in &defining {
            self.check(coefficient)?;
        }
        let defining = poly::trim(defining);
        if defining.len() < 3 {
            return Err(FieldError::InvalidRelation);
        }
        let inverse = defining
            .last()
            .ok_or(FieldError::InvalidRelation)?
            .reciprocal()?;
        let defining = poly::scale(&defining, &inverse);
        check_polynomial(&defining)?;
        let separant = poly::formal_derivative(&defining);
        let inverse = poly::inverse_mod(&separant, &defining).ok_or(FieldError::Arithmetic)?;
        let direct = defining
            .iter()
            .map(Value::differential)
            .collect::<Exact<Vec<_>>>()?;
        let derivative = poly::divrem(&poly::neg(&poly::mul(&inverse, &direct)), &defining)
            .ok_or(FieldError::Arithmetic)?
            .1;
        let relation = poly::divrem(
            &poly::add(&direct, &poly::mul(&derivative, &separant)),
            &defining,
        )
        .ok_or(FieldError::Arithmetic)?
        .1;
        check_polynomial(&derivative)?;
        if !poly::is_zero(&relation) {
            return Err(FieldError::Arithmetic);
        }
        let cache = self
            .cache()
            .cloned()
            .unwrap_or_else(cache::new_shared_cache);
        Ok(Self(Arc::new(Layer::Algebraic {
            base: self.clone(),
            defining,
            derivative,
            number_field,
            cache,
        })))
    }

    pub(super) fn base(&self) -> Option<&Self> {
        match self.0.as_ref() {
            | Layer::Rationals => None,
            | Layer::RationalFunction { base, .. } | Layer::Algebraic { base, .. } => Some(base),
        }
    }

    pub(super) fn generator(&self) -> Exact<Value> {
        let x = vec![Value::zero(), Value::one()];
        match self.0.as_ref() {
            | Layer::Rationals => Err(FieldError::PresentationMismatch),
            | Layer::RationalFunction { .. } => self.fraction(x, vec![Value::one()]),
            | Layer::Algebraic { .. } => self.coefficients(x),
        }
    }

    fn admits_field(
        &self,
        field: &Self,
    ) -> bool {
        let mut current = Some(self);
        while let Some(candidate) = current {
            if candidate == field {
                return true;
            }
            current = candidate.base();
        }
        false
    }

    fn check(
        &self,
        value: &Value,
    ) -> Exact<()> {
        value.ensure_finished()?;
        if value.field().is_some_and(|field| !self.admits_field(field)) {
            return Err(FieldError::PresentationMismatch);
        }
        Ok(())
    }
}

impl Value {
    pub(super) const fn field(&self) -> Option<&Field> {
        match &self.0 {
            | Form::Fraction { field, .. } | Form::Algebraic { field, .. } => Some(field),
            | Form::Rational(_) | Form::Unfinished(_) => None,
        }
    }

    const fn ensure_finished(&self) -> Exact<()> {
        if let Form::Unfinished(error) = &self.0 {
            Err(*error)
        } else {
            Ok(())
        }
    }

    fn from_checked(value: Exact<Self>) -> Self {
        value.unwrap_or_else(|error| Self(Form::Unfinished(error)))
    }
}

impl Coeff for Value {
    fn zero() -> Self {
        Self::from_q(&Q::zero())
    }

    fn one() -> Self {
        Self::from_q(&Q::one())
    }

    fn is_zero(&self) -> bool {
        matches!(&self.0, Form::Rational(r) if r.is_zero())
    }

    fn is_one(&self) -> bool {
        matches!(&self.0, Form::Rational(r) if r.is_one())
    }

    fn add(
        &self,
        other: &Self,
    ) -> Self {
        Self::from_checked(self.sum(other))
    }

    fn neg(&self) -> Self {
        match &self.0 {
            | Form::Rational(value) => Self::from_q(&-value),
            | Form::Fraction {
                field,
                numerator,
                denominator,
            } => {
                Self(Form::Fraction {
                    field: field.clone(),
                    numerator: poly::neg(numerator),
                    denominator: denominator.clone(),
                })
            },
            | Form::Algebraic { field, coefficients } => {
                Self(Form::Algebraic {
                    field: field.clone(),
                    coefficients: poly::neg(coefficients),
                })
            },
            | Form::Unfinished(_) => self.clone(),
        }
    }

    fn mul(
        &self,
        other: &Self,
    ) -> Self {
        Self::from_checked(self.product(other))
    }

    fn inv(&self) -> Option<Self> {
        self.reciprocal().ok()
    }

    fn pow_i(
        &self,
        exponent: i64,
    ) -> Option<Self> {
        self.power(exponent).ok()
    }

    fn from_q(value: &Q) -> Self {
        Self(Form::Rational(value.clone()))
    }

    fn as_q(&self) -> Option<Q> {
        if let Form::Rational(value) = &self.0 {
            Some(value.clone())
        } else {
            None
        }
    }

    fn deriv(
        &self,
        _tower: &Tower,
    ) -> Self {
        Self::from_checked(self.differential())
    }
}

fn checkpoint() -> Exact<()> {
    crate::cancellation::checkpoint().map_err(|_| FieldError::Cancelled)
}

fn check_polynomial(polynomial: &[Value]) -> Exact<()> {
    polynomial.iter().try_for_each(Value::ensure_finished)
}

#[cfg(test)]
mod tests;
