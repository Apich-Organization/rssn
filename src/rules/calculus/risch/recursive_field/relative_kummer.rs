//! A tame relative integral basis for a simple radical over a rational
//! function layer. It removes the integer parts of each finite valuation,
//! so the normal residues of the connection are the fractional parts.
//!
//! [Bronstein](https://www-sop.inria.fr/cafe/Manuel.Bronstein/publications/issac98.pdf),
//! Equation (11) and Sections 3.8–3.9.

use super::Exact;
use super::Field;
use super::FieldError;
use super::Layer;
use super::Q;
use super::Value;
use super::arithmetic::coordinates;
use super::arithmetic::fraction_coordinates;
use super::checkpoint;
use super::normal;
use crate::rules::calculus::risch::elem::Coeff;

struct Fiber {
    factor: Value,
    valuation: i64,
}

struct Basis {
    degree: usize,
    generator: Value,
    rate: Value,
    fibers: Vec<Fiber>,
}

impl Basis {
    fn new(
        field: &Field,
        base: &Field,
        defining: &[Value],
    ) -> Exact<Option<Self>> {
        let Some((constant, tail)) = defining.split_first() else {
            return Ok(None);
        };
        let Some((lead, middle)) = tail.split_last() else {
            return Ok(None);
        };
        let degree = tail.len();
        if degree < 2 || !lead.is_one() || !middle.iter().all(Coeff::is_zero) {
            return Ok(None);
        }
        if !matches!(base.0.as_ref(), Layer::RationalFunction { .. }) {
            return Ok(None);
        }
        let radicand = constant.neg();
        let (numerator, denominator) = fraction_coordinates(&radicand, base);
        let mut fibers = Vec::new();
        for (polynomial, sign) in [(&numerator, 1i64), (&denominator, -1i64)] {
            for (factor, order) in normal::square_free(polynomial)? {
                let valuation = sign * i64::from(order);
                let factor = base.fraction(factor, vec![Value::one()])?;
                fibers.push(Fiber { factor, valuation });
            }
        }
        Ok(Some(Self {
            degree,
            generator: field.generator()?,
            rate: radicand.differential()?.quotient(&radicand)?,
            fibers,
        }))
    }

    /// The term in the basis is `y^i/c_i`, with `c_i` an invertible rational
    /// function and `ord_p(c_i) = floor(i * ord_p(h)/n)`. This statement also
    /// holds when a square-free block splits over the lower field.
    fn direction(
        &self,
        index: usize,
    ) -> Exact<(Value, Value)> {
        let index = i64::try_from(index).map_err(|_| FieldError::Arithmetic)?;
        let degree = i64::try_from(self.degree).map_err(|_| FieldError::Arithmetic)?;
        let weight = Value::from_q(&Q::new(index.into(), degree.into()));
        let mut scale = Value::one();
        let mut connection = self.rate.product(&weight)?;
        for fiber in &self.fibers {
            checkpoint()?;
            let shift = index
                .checked_mul(fiber.valuation)
                .ok_or(FieldError::Arithmetic)?
                .div_euclid(degree);
            if shift != 0 {
                scale = scale.product(&fiber.factor.power(shift)?)?;
                let logarithmic = fiber.factor.differential()?.quotient(&fiber.factor)?;
                let shift = Value::from_q(&Q::from_integer(shift.into()));
                connection = connection.difference(&shift.product(&logarithmic)?)?;
            }
        }
        let argument = self.generator.power(index)?.quotient(&scale)?;
        if argument.differential()? != connection.product(&argument)? {
            return Err(FieldError::Arithmetic);
        }
        Ok((scale, connection))
    }
}

/// Uses exact basis transport to solve each independent coordinate. The
/// coefficient RDE may remain undecided at special places or infinity.
/// The result is projected to the original power basis before rendering.
pub(super) fn solve(
    field: &Field,
    base: &Field,
    defining: &[Value],
    slope: &Value,
    rhs: &Value,
) -> Exact<Option<Value>> {
    let Some(basis) = Basis::new(field, base, defining)? else {
        return Ok(None);
    };
    if basis.degree > 96 {
        return Ok(None);
    }
    let mut output = Vec::new();
    for (index, input) in coordinates(rhs, field).into_iter().enumerate() {
        if input.is_zero() {
            output.push(Value::zero());
            continue;
        }
        let (scale, connection) = basis.direction(index)?;
        let coefficient = input.product(&scale)?;
        let multiplier = slope.sum(&connection)?;
        let Some(result) = super::system::solve_span(base, &multiplier, &coefficient, &[])?
            .and_then(|mut values| values.pop())
        else {
            return Ok(None);
        };
        output.push(result.quotient(&scale)?);
    }
    let value = field.coefficients(output)?;
    if value.differential()?.sum(&slope.product(&value)?)? != *rhs {
        return Err(FieldError::Arithmetic);
    }
    Ok(Some(value))
}

/// Applies the same finite normalization to the high polar part even
/// when the complete coefficient equations are unavailable.
pub(super) fn reduce(
    field: &Field,
    base: &Field,
    defining: &[Value],
    rhs: &Value,
) -> Exact<Option<super::polar_rde::Reduction>> {
    let Some(basis) = Basis::new(field, base, defining)? else {
        return Ok(None);
    };
    if basis.degree > 96 {
        return Ok(None);
    }
    let mut lifted = Vec::new();
    for (index, input) in coordinates(rhs, field).into_iter().enumerate() {
        if input.is_zero() {
            lifted.push(Value::zero());
            continue;
        }
        let (scale, connection) = basis.direction(index)?;
        let coefficient = input.product(&scale)?;
        if let Some(reduction) =
            super::polar_rde::reduce_simple_multiplier(base, &connection, &coefficient)?
        {
            lifted.push(reduction.exact.quotient(&scale)?);
        } else {
            lifted.push(Value::zero());
        }
    }
    let exact = field.coefficients(lifted)?;
    if exact.is_zero() {
        return Ok(None);
    }
    let remainder = rhs.difference(&exact.differential()?)?;
    Ok(Some(super::polar_rde::Reduction { exact, remainder }))
}
