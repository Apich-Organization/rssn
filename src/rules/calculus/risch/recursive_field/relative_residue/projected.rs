//! Nonconstant relative residues on a singular power-basis model.
//!
//! Let p be a square-free normal block in K[t], L/K(t) a separable
//! extension of rank n, and h = p f / Dp. At a place of index e above
//! p, the logarithmic derivative of a unit times a uniformizer to the
//! power m contributes m/e to h modulo that place. If h is integral,
//! an exact derivative cannot contribute: a primitive with a pole would
//! force a pole of h, and a regular primitive has zero projection.
//!
//! By Newton identities, integrality at every place follows from regularity
//! of Tr(h^j) for 1 ≤ j ≤ n. All n checks are essential even if the first
//! trace is already nonconstant. The specialized traces sum the powers of
//! the projected residues with multiplicities. Thus any one trace outside
//! the constants of K[t]/p obstructs an elementary primitive. The field
//! admission and Liouville descent are supplied by `NormalObstruction`.
//!
//! This test makes no assertion about principal divisors and never feeds
//! projected residues into the ordinary unramified logarithm constructor.

use super::super::arithmetic::differential_polynomial;
use super::super::arithmetic::multiply_with_common_denominator;
use super::Coeff;
use super::Cover;
use super::Exact;
use super::FieldError;
use super::MAX_FIBER_DIMENSION;
use super::Polynomial;
use super::Q;
use super::Value;
use super::checkpoint;
use super::coordinates;
use super::finite_unit;
use super::normal;
use super::poly;

#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct Proof {
    order: usize,
    moment: Polynomial,
}

impl Proof {
    pub(super) fn derive(
        curve: &Cover<'_>,
        source: &Value,
        factor: &[Value],
    ) -> Exact<Option<Self>> {
        let Some(fiber) = Fiber::specialize(curve, source, factor)? else {
            return Ok(None);
        };
        for (index, moment) in fiber.moments.iter().enumerate() {
            if fiber.nonconstant(moment)? {
                return Ok(Some(Self {
                    order: index.checked_add(1).ok_or(FieldError::Arithmetic)?,
                    moment: moment.clone(),
                }));
            }
        }
        Ok(None)
    }

    /// Replay the same normal place and every integrality condition.
    /// No place search, factorization, or choice of local parameter occurs.
    pub(super) fn check(
        &self,
        curve: &Cover<'_>,
        source: &Value,
        factor: &[Value],
    ) -> Exact<bool> {
        let Some(index) = self.order.checked_sub(1) else {
            return Ok(false);
        };
        let Some(fiber) = Fiber::specialize(curve, source, factor)? else {
            return Ok(false);
        };
        Ok(fiber.moments.get(index) == Some(&self.moment) && fiber.nonconstant(&self.moment)?)
    }
}

struct Fiber<'a> {
    factor: &'a [Value],
    rate: Polynomial,
    moments: Vec<Polynomial>,
}

impl<'a> Fiber<'a> {
    fn specialize(
        curve: &Cover<'_>,
        source: &Value,
        factor: &'a [Value],
    ) -> Exact<Option<Self>> {
        let rank = curve
            .defining
            .len()
            .checked_sub(1)
            .ok_or(FieldError::Arithmetic)?;
        if factor.len() < 2
            || !factor.last().is_some_and(Coeff::is_one)
            || rank.saturating_mul(factor.len().saturating_sub(1)) > MAX_FIBER_DIMENSION
        {
            return Ok(None);
        }
        // Two different derivatives are needed. Dp uses the original
        // tower, while δ on the residue ring must satisfy δp = 0.
        let formal = poly::formal_derivative(factor);
        let Some(inverse_formal) = checked_inverse(&formal, factor)? else {
            return Ok(None);
        };
        let direct = differential_polynomial(factor, &[])?;
        let rate = modular_product(&poly::neg(&direct), &inverse_formal, factor)?;
        if !normal::remainder_mod(&differential_polynomial(factor, &rate)?, factor)?.is_empty() {
            return Err(FieldError::Arithmetic);
        }
        let dp = differential_polynomial(factor, &curve.base.alpha_derivative()?)?;
        let Some(inverse_dp) = checked_inverse(&dp, factor)? else {
            return Ok(None);
        };

        // Tr((pf)^j) is computed in the original field. Only divide by
        // Dp modulo p, keeping unrelated poles out of all n powers.
        let basis = basis_traces(curve.defining)?;
        let field = source.field().ok_or(FieldError::PresentationMismatch)?;
        let p = curve.base.fraction(factor.to_vec(), vec![Value::one()])?;
        let scaled = source.product(&p)?;
        let mut power = Value::one();
        let mut denominator = vec![Value::one()];
        let mut moments = Vec::with_capacity(rank);
        for _ in 0..rank {
            checkpoint()?;
            power = power.product(&scaled)?;
            let coefficients = coordinates(&power, field);
            if coefficients.len() > basis.len() {
                return Err(FieldError::Arithmetic);
            }
            let trace = coefficients
                .iter()
                .zip(&basis)
                .try_fold(Value::zero(), |sum, (a, b)| sum.sum(&a.product(b)?))?;
            let Some(reduced) = finite_unit(curve.base, &trace, factor)? else {
                // A higher pole or an unavailable inverse cannot certify
                // any lower-order moment.
                return Ok(None);
            };
            denominator = modular_product(&denominator, &inverse_dp, factor)?;
            moments.push(modular_product(&reduced, &denominator, factor)?);
        }
        Ok(Some(Self {
            factor,
            rate,
            moments,
        }))
    }

    fn nonconstant(
        &self,
        moment: &[Value],
    ) -> Exact<bool> {
        let derivative = differential_polynomial(moment, &self.rate)?;
        Ok(!normal::remainder_mod(&derivative, self.factor)?.is_empty())
    }
}

/// Newton sums of the defining equation, computed once per block.
/// For `Y^n + a_1 Y^(n-1) + ...` the recurrence is
/// `s_k = -k a_k - Σ_{j=1}^{k-1} a_j s_{k-j}`.
fn basis_traces(defining: &[Value]) -> Exact<Polynomial> {
    let (leading, coefficients) = defining.split_last().ok_or(FieldError::InvalidRelation)?;
    if !leading.is_one() {
        return Err(FieldError::InvalidRelation);
    }
    let rank = coefficients.len();
    let mut traces = vec![Value::from_q(&Q::from_integer(rank.into()))];
    for k in 1..rank {
        checkpoint()?;
        let mut terms = coefficients.iter().rev();
        let mut sum = Value::zero();
        for previous in traces.iter().rev().take(k.saturating_sub(1)) {
            let coefficient = terms.next().ok_or(FieldError::Arithmetic)?;
            sum = sum.sum(&coefficient.product(previous)?)?;
        }
        let coefficient = terms.next().ok_or(FieldError::Arithmetic)?;
        let weight = Value::from_q(&Q::from_integer(k.into()));
        traces.push(sum.sum(&weight.product(coefficient)?)?.neg());
    }
    Ok(traces)
}

fn modular_product(
    left: &[Value],
    right: &[Value],
    modulus: &[Value],
) -> Exact<Polynomial> {
    let product = multiply_with_common_denominator(left, right)?;
    normal::remainder_mod(&product, modulus)
}

fn checked_inverse(
    polynomial: &[Value],
    factor: &[Value],
) -> Exact<Option<Polynomial>> {
    let Some(inverse) = poly::inverse_mod(polynomial, factor) else {
        return Ok(None);
    };
    if modular_product(polynomial, &inverse, factor)? != [Value::one()] {
        return Err(FieldError::Arithmetic);
    }
    Ok(Some(inverse))
}
