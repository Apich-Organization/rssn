//! Complete factor decisions over presented rational coefficient fields.
//! Flattening is only an arithmetic change of representation. Derivative
//! rates of the independent parameters play no role in polynomial factors.

mod extension;

use crate::graph::Number;
use crate::rules::calculus::risch::elem::Coeff;
use crate::rules::poly::multifactor;
use crate::rules::poly::repr::Poly;
use crate::rules::poly::univariate;

use super::Exact;
use super::Field;
use super::FieldError;
use super::Form;
use super::Layer;
use super::Polynomial;
use super::Q;
use super::Value;
use super::check_polynomial;
use super::checkpoint;
use super::normal;
use super::poly;

const MAX_TERMS: usize = 4096;

pub(super) fn over_effective_field(
    field: &Field,
    polynomial: &[Value],
) -> Exact<Option<Vec<(Polynomial, u32)>>> {
    check_polynomial(polynomial)?;
    if let [_, lead] = polynomial {
        return Ok(Some(vec![(
            poly::scale(polynomial, &lead.reciprocal()?),
            1,
        )]));
    }
    if let Some(cache) = field.cache()
        && let Ok(guard) = cache.lock()
        && let Some(hit) = guard.get_factor(field, polynomial)?
    {
        return Ok(hit);
    }
    let res = extension::factor(field, polynomial)?;
    if let Some(cache) = field.cache()
        && let Ok(mut guard) = cache.lock()
    {
        let _ = guard.insert_factor(field, polynomial.to_vec(), res.clone());
    }
    Ok(res)
}

pub(super) fn over_rational_field(
    field: &Field,
    polynomial: &[Value],
) -> Exact<Option<Vec<(Polynomial, u32)>>> {
    let chart = RationalChart::new(field)?;
    let Some(chart) = chart else {
        return Ok(None);
    };
    let mut output = Vec::new();
    for (block, multiplicity) in normal::square_free(polynomial)? {
        let Some(factors) = chart.factor(&block)? else {
            return Ok(None);
        };
        for (factor, order) in factors {
            let order = order
                .checked_mul(multiplicity)
                .ok_or(FieldError::Arithmetic)?;
            output.push((factor, order));
        }
    }
    let lead = polynomial
        .last()
        .ok_or(FieldError::InvalidRelation)?
        .reciprocal()?;
    verify(&poly::scale(polynomial, &lead), &output)?;
    Ok(Some(output))
}

struct RationalChart {
    layers: Vec<Field>,
    generators: Vec<Value>,
}

impl RationalChart {
    fn new(field: &Field) -> Exact<Option<Self>> {
        let layers = super::mapping::generators(field);
        if !layers
            .iter()
            .all(|layer| matches!(layer.0.as_ref(), Layer::RationalFunction { .. }))
        {
            return Ok(None);
        }
        let generators = layers
            .iter()
            .map(Field::generator)
            .collect::<Exact<Vec<_>>>()?;
        Ok(Some(Self { layers, generators }))
    }

    fn factor(
        &self,
        polynomial: &[Value],
    ) -> Exact<Option<Vec<(Polynomial, u32)>>> {
        check_polynomial(polynomial)?;
        let lead = polynomial.last().ok_or(FieldError::InvalidRelation)?;
        let monic = poly::scale(polynomial, &lead.reciprocal()?);
        if self.layers.is_empty() {
            let rational = monic
                .iter()
                .map(Value::as_q)
                .collect::<Option<Vec<_>>>()
                .ok_or(FieldError::PresentationMismatch)?;
            let Some((_, factors)) = univariate::factor_checked(&rational) else {
                return Ok(None);
            };
            let factors = factors
                .into_iter()
                .map(|(factor, power)| {
                    let coefficients = factor
                        .into_iter()
                        .map(|integer| Value::from_q(&Q::from_integer(integer)))
                        .collect::<Vec<_>>();
                    let lead = coefficients
                        .last()
                        .ok_or(FieldError::Arithmetic)?
                        .reciprocal()?;
                    Ok((poly::scale(&coefficients, &lead), power))
                })
                .collect::<Exact<Vec<_>>>()?;
            verify(&monic, &factors)?;
            return Ok(Some(factors));
        }
        let outer = u32::try_from(self.layers.len()).map_err(|_| FieldError::Arithmetic)?;
        let variable = Poly::monomial(vec![(outer, 1)], Number::from(1));
        let flattened = self.flatten_polynomial(&monic, &variable)?;
        let variables = (0..=outer).collect::<Vec<_>>();
        let primitive = multifactor::primitive_in_main_var(&flattened.numerator, outer)
            .map_or(flattened.numerator, |(_, primitive)| primitive);
        let Some((_, factors)) = multifactor::factor_checked(&primitive, &variables) else {
            return Ok(None);
        };
        let mut output = Vec::new();
        for (factor, order) in factors {
            if factor.degree_in(outer) == 0 {
                // Content in the base parameters is a unit over K.
                continue;
            }
            let coefficients = self.lift(&factor, outer)?;
            let inverse = coefficients
                .last()
                .ok_or(FieldError::Arithmetic)?
                .reciprocal()?;
            let coefficients = poly::scale(&coefficients, &inverse);
            output.push((coefficients, order));
        }
        verify(&monic, &output)?;
        Ok(Some(output))
    }

    fn flatten(
        &self,
        input: &Value,
    ) -> Exact<RationalPolynomial> {
        match &input.0 {
            | Form::Rational(value) => {
                Ok(RationalPolynomial::polynomial(Poly::monomial(
                    Vec::new(),
                    Number::rat(value.clone()),
                )))
            },
            | Form::Fraction {
                field,
                numerator,
                denominator,
            } => {
                let position = self
                    .layers
                    .iter()
                    .position(|layer| layer == field)
                    .ok_or(FieldError::PresentationMismatch)?;
                let index = u32::try_from(position).map_err(|_| FieldError::Arithmetic)?;
                let variable = Poly::monomial(vec![(index, 1)], Number::from(1));
                let numerator = self.flatten_polynomial(numerator, &variable)?;
                let denominator = self.flatten_polynomial(denominator, &variable)?;
                numerator.quotient(&denominator)
            },
            | Form::Algebraic { .. } => Err(FieldError::PresentationMismatch),
            | Form::Unfinished(error) => Err(*error),
        }
    }

    fn flatten_polynomial(
        &self,
        coefficients: &[Value],
        variable: &Poly,
    ) -> Exact<RationalPolynomial> {
        coefficients.iter().rev().try_fold(
            RationalPolynomial::polynomial(Poly::zero()),
            |sum, coefficient| {
                checkpoint()?;
                let coefficient = self.flatten(coefficient)?;
                sum.times_variable(variable)?.sum(coefficient)
            },
        )
    }

    fn lift(
        &self,
        input: &Poly,
        outer: u32,
    ) -> Exact<Polynomial> {
        let degree = usize::try_from(input.degree_in(outer)).map_err(|_| FieldError::Arithmetic)?;
        let mut coefficients = vec![Value::zero(); degree + 1];
        for (monomial, coefficient) in input.terms() {
            checkpoint()?;
            let coefficient = coefficient.to_rational().ok_or(FieldError::Arithmetic)?;
            let mut coefficient = Value::from_q(&coefficient);
            let mut index = 0;
            for &(variable, order) in monomial {
                if variable == outer {
                    index = usize::try_from(order).map_err(|_| FieldError::Arithmetic)?;
                    continue;
                }
                let variable = self
                    .generators
                    .get(variable as usize)
                    .ok_or(FieldError::PresentationMismatch)?;
                coefficient = coefficient.product(&variable.power(i64::from(order))?)?;
            }
            coefficients[index] = coefficients[index].sum(&coefficient)?;
        }
        check_polynomial(&coefficients)?;
        Ok(poly::trim(coefficients))
    }
}

struct RationalPolynomial {
    numerator: Poly,
    denominator: Poly,
}

impl RationalPolynomial {
    fn polynomial(numerator: Poly) -> Self {
        Self {
            numerator,
            denominator: Poly::monomial(Vec::new(), Number::from(1)),
        }
    }

    fn times_variable(
        self,
        variable: &Poly,
    ) -> Exact<Self> {
        Ok(Self {
            numerator: multiply(&self.numerator, variable)?,
            denominator: self.denominator,
        })
    }

    fn sum(
        self,
        other: Self,
    ) -> Exact<Self> {
        if self.numerator.is_zero() {
            return Ok(other);
        }
        if other.numerator.is_zero() {
            return Ok(self);
        }
        if self.denominator == other.denominator {
            return Ok(Self {
                numerator: add(&self.numerator, &other.numerator)?,
                denominator: self.denominator,
            });
        }
        let left = multiply(&self.numerator, &other.denominator)?;
        let right = multiply(&other.numerator, &self.denominator)?;
        let numerator = add(&left, &right)?;
        let denominator = multiply(&self.denominator, &other.denominator)?;
        Ok(Self {
            numerator,
            denominator,
        })
    }

    fn quotient(
        self,
        other: &Self,
    ) -> Exact<Self> {
        if other.numerator.is_zero() {
            return Err(FieldError::NonUnit);
        }
        let numerator = multiply(&self.numerator, &other.denominator)?;
        let denominator = multiply(&self.denominator, &other.numerator)?;
        Ok(Self {
            numerator,
            denominator,
        })
    }
}

fn verify(
    monic: &[Value],
    factors: &[(Polynomial, u32)],
) -> Exact<()> {
    let mut rebuilt = vec![Value::one()];
    for (factor, order) in factors {
        checkpoint()?;
        if !factor.last().is_some_and(Coeff::is_one) {
            return Err(FieldError::Arithmetic);
        }
        rebuilt = poly::mul(&rebuilt, &normal::power(factor, *order)?);
        check_polynomial(&rebuilt)?;
    }
    if rebuilt != monic {
        return Err(FieldError::Arithmetic);
    }
    Ok(())
}

fn multiply(
    left: &Poly,
    right: &Poly,
) -> Exact<Poly> {
    left.mul(right, MAX_TERMS).ok_or(FieldError::Arithmetic)
}

fn add(
    left: &Poly,
    right: &Poly,
) -> Exact<Poly> {
    let value = left.add(right);
    if value.len() > MAX_TERMS {
        return Err(FieldError::Arithmetic);
    }
    Ok(value)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn integer(value: i64) -> Value {
        Value::from_q(&Q::from_integer(value.into()))
    }

    #[test]
    fn complete_factorization_over_independent_rational_parameters_retains_multiplicity() {
        let x_field = Field::rationals().variable().unwrap();
        let x = x_field.generator().unwrap();
        let t_field = x_field.primitive(x.reciprocal().unwrap()).unwrap();
        let t = t_field.generator().unwrap();
        let linear = vec![x.quotient(&t).unwrap().neg(), Value::one()];
        let other = vec![t, Value::one()];
        let input = poly::mul(&poly::mul(&linear, &linear), &other);
        let factors = over_effective_field(&t_field, &input).unwrap().unwrap();
        assert_eq!(factors.len(), 2);
        assert!(factors.contains(&(linear, 2)));
        assert!(factors.contains(&(other, 1)));
    }

    #[test]
    fn trager_norm_splits_a_polynomial_over_a_nontrivial_constant_field() {
        let constants =
            Field::number_field(&[-Q::from_integer(2.into()), Q::zero(), Q::one()]).unwrap();
        let a = constants.generator().unwrap();
        let x_field = constants.variable().unwrap();
        let x = x_field.generator().unwrap();
        let root = a.product(&x).unwrap();
        let input = vec![root.power(2).unwrap().neg(), Value::zero(), Value::one()];
        let factors = over_effective_field(&x_field, &input).unwrap().unwrap();
        assert_eq!(factors.len(), 2);
        assert!(factors.contains(&(vec![root.clone(), Value::one()], 1)));
        assert!(factors.contains(&(vec![root.neg(), Value::one()], 1)));
    }

    #[test]
    fn trager_norm_reorders_an_algebraic_primitive_algebraic_tower_arithmetically() {
        let x_field = Field::rationals().variable().unwrap();
        let x = x_field.generator().unwrap();
        let a2 = x.sum(&integer(2)).unwrap();
        let a_field = x_field
            .algebraic(vec![a2.neg(), Value::zero(), Value::one()])
            .unwrap();
        let a = a_field.generator().unwrap();
        let t_field = a_field.primitive(x.reciprocal().unwrap()).unwrap();
        let t = t_field.generator().unwrap();
        let b2 = t.sum(&Value::one()).unwrap();
        let b_field = t_field
            .algebraic(vec![b2.neg(), Value::zero(), Value::one()])
            .unwrap();
        let input = vec![a2.neg(), Value::zero(), Value::one()];
        let factors = over_effective_field(&b_field, &input).unwrap().unwrap();
        assert_eq!(factors.len(), 2);
        assert!(factors.contains(&(vec![a.clone(), Value::one()], 1)));
        assert!(factors.contains(&(vec![a.neg(), Value::one()], 1)));
    }
}
