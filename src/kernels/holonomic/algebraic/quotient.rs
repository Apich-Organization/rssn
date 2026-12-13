//! Dense polynomials in y over K = Q(x). Empty vectors represent zero.
//! All divisors are checked explicitly. A nonunit in a product of fields
//! cannot be inverted even when it is a nonzero vector.

use num_integer::Integer;
use num_traits::One;
use num_traits::Signed;

use super::super::Limits;
use super::super::Poly;
use super::super::degree_fits;
use super::super::qi;
use super::Element;
use super::Error;
use super::Q;
use super::RatFn;
use super::checkpoint;

pub(super) fn one() -> RatFn {
    RatFn::constant(Q::one())
}

pub(super) fn trim(mut p: Element) -> Element {
    while p.last().is_some_and(RatFn::is_zero) {
        p.pop();
    }
    p
}

pub(super) fn validate(c: &Q) -> Result<(), Error> {
    // BigRational::new_raw can bypass the usual canonicalization.
    if c.denom().is_one() || (c.denom().is_positive() && c.numer().gcd(c.denom()).is_one()) {
        Ok(())
    } else {
        Err(Error::InvalidRational)
    }
}

pub(super) fn validate_polys(
    coefficients: &[Poly],
    limits: &Limits,
) -> Result<(), Error> {
    checkpoint()?;
    if coefficients.len().saturating_sub(1) > limits.max_order {
        return Err(Error::OrderLimit);
    }
    for p in coefficients {
        if p.len().saturating_sub(1) > limits.max_degree {
            return Err(Error::DegreeLimit);
        }
        p.iter().try_for_each(validate)?;
    }
    Ok(())
}

pub(super) fn read(
    coefficients: &[Poly],
    limits: &Limits,
) -> Result<Element, Error> {
    validate_polys(coefficients, limits)?;
    Ok(trim(
        coefficients.iter().cloned().map(RatFn::poly).collect(),
    ))
}

#[derive(Clone, Copy, Debug)]
pub(super) struct Ring {
    pub(super) max_degree: usize,
}

impl Ring {
    pub(super) fn checked(
        self,
        value: RatFn,
    ) -> Result<RatFn, Error> {
        if degree_fits(&value, self.max_degree) {
            Ok(value)
        } else {
            Err(Error::DegreeLimit)
        }
    }

    fn divide(
        self,
        a: &RatFn,
        b: &RatFn,
    ) -> Result<RatFn, Error> {
        if b.den.len() == 1 && b.num.len() == 1 && b.num[0].is_one() {
            return Ok(a.clone());
        }
        self.checked(a.div(b).ok_or(Error::InconsistentReduction)?)
    }

    /// target += scalar * y^shift * source. The caller trims the final sum.
    fn accumulate(
        self,
        target: &mut Element,
        scalar: &RatFn,
        source: &[RatFn],
        shift: usize,
    ) -> Result<(), Error> {
        if scalar.is_zero() || source.is_empty() {
            return Ok(());
        }
        if target.len() < source.len() + shift {
            target.resize_with(source.len() + shift, RatFn::zero);
        }
        for (dst, src) in target[shift..].iter_mut().zip(source) {
            if !src.is_zero() {
                let term = scalar.mul(src);
                *dst = self.checked(if dst.is_zero() {
                    term
                } else {
                    dst.add(&term)
                })?;
            }
        }
        Ok(())
    }

    pub(super) fn add(
        self,
        mut left: Element,
        right: &[RatFn],
    ) -> Result<Element, Error> {
        if left.len() < right.len() {
            left.resize_with(right.len(), RatFn::zero);
        }
        for (dst, src) in left.iter_mut().zip(right) {
            if !src.is_zero() {
                *dst = self.checked(dst.add(src))?;
            }
        }
        Ok(trim(left))
    }

    fn divrem(
        self,
        mut dividend: Element,
        divisor: &[RatFn],
    ) -> Result<(Element, Element), Error> {
        let lead = divisor.last().ok_or(Error::InconsistentReduction)?;
        if dividend.len() < divisor.len() {
            return Ok((vec![], dividend));
        }
        let mut quotient = vec![RatFn::zero(); dividend.len() - divisor.len() + 1];
        for index in (0..quotient.len()).rev() {
            checkpoint()?;
            let top = dividend.pop().ok_or(Error::InconsistentReduction)?;
            if !top.is_zero() {
                let factor = self.divide(&top, lead)?;
                self.accumulate(
                    &mut dividend,
                    &factor.neg(),
                    &divisor[..divisor.len() - 1],
                    index,
                )?;
                quotient[index] = factor;
            }
        }
        Ok((trim(quotient), trim(dividend)))
    }

    pub(super) fn reduce(
        self,
        polynomial: Element,
        modulus: &[RatFn],
    ) -> Result<Element, Error> {
        if polynomial.len() < modulus.len() {
            Ok(polynomial)
        } else {
            Ok(self.divrem(polynomial, modulus)?.1)
        }
    }

    pub(super) fn product(
        self,
        left: &[RatFn],
        right: &[RatFn],
        modulus: &[RatFn],
    ) -> Result<Element, Error> {
        let mut product = vec![];
        for (index, c) in left.iter().enumerate() {
            self.accumulate(&mut product, c, right, index)?;
        }
        self.reduce(trim(product), modulus)
    }

    fn scale_down(
        self,
        element: &mut [RatFn],
        lead: &RatFn,
    ) -> Result<(), Error> {
        for c in element {
            if !c.is_zero() {
                *c = self.divide(c, lead)?;
            }
        }
        Ok(())
    }

    /// Return the monic gcd g and b satisfying b * value = g (mod modulus).
    /// Only the coefficient of value is needed in the extended Euclidean loop.
    fn bezout(
        self,
        modulus: &[RatFn],
        value: Element,
    ) -> Result<(Element, Element), Error> {
        let (mut previous, mut current) = (modulus.to_vec(), self.reduce(value, modulus)?);
        let (mut a, mut b) = (vec![], vec![one()]);
        while !current.is_empty() {
            checkpoint()?;
            let (q, remainder) = self.divrem(previous, &current)?;
            (previous, current) = (current, remainder);
            if current.is_empty() {
                a = b;
                break;
            }
            for (index, c) in q.iter().enumerate() {
                self.accumulate(&mut a, &c.neg(), &b, index)?;
            }
            (a, b) = (b, trim(a));
        }
        let lead = previous.last().ok_or(Error::InconsistentReduction)?.clone();
        self.scale_down(&mut previous, &lead)?;
        self.scale_down(&mut a, &lead)?;
        Ok((previous, a))
    }

    pub(super) fn inverse(
        self,
        modulus: &[RatFn],
        value: Element,
    ) -> Result<Element, Error> {
        let (gcd, inverse) = self.bezout(modulus, value)?;
        if gcd.len() != 1 {
            return Err(Error::NonUnit);
        }
        Ok(inverse)
    }

    fn partial_y(
        self,
        value: &[RatFn],
    ) -> Result<Element, Error> {
        value
            .iter()
            .enumerate()
            .skip(1)
            .map(|(i, c)| self.checked(c.mul(&RatFn::constant(qi(i as i64)))))
            .collect()
    }

    fn partial_x(
        self,
        value: &[RatFn],
    ) -> Result<Element, Error> {
        let coefficients = value
            .iter()
            .map(|c| self.checked(c.deriv()))
            .collect::<Result<Element, _>>()?;
        Ok(trim(coefficients))
    }

    /// Remove multiplicities in `K[y]` and compute the unique dy/dx in the
    /// resulting reduced algebra. Reuse the first Bezout certificate when
    /// the input was already square-free.
    pub(super) fn connection(
        self,
        mut polynomial: Element,
    ) -> Result<(Element, Element), Error> {
        if polynomial.len() < 2 {
            return Err(Error::MissingVariable);
        }
        let lead = polynomial.last().ok_or(Error::MissingVariable)?.clone();
        self.scale_down(&mut polynomial, &lead)?;
        let (gcd, inverse) = self.bezout(&polynomial, self.partial_y(&polynomial)?)?;
        let (modulus, inverse) = if gcd.len() == 1 {
            (polynomial, inverse)
        } else {
            let (square_free, remainder) = self.divrem(polynomial, &gcd)?;
            if !remainder.is_empty() || square_free.len() < 2 {
                return Err(Error::InconsistentReduction);
            }
            let inverse = self.inverse(&square_free, self.partial_y(&square_free)?)?;
            (square_free, inverse)
        };
        let dx = self.partial_x(&modulus)?;
        let velocity = self
            .product(&dx, &inverse, &modulus)?
            .iter()
            .map(RatFn::neg)
            .collect();
        Ok((modulus, velocity))
    }

    pub(super) fn derivative(
        self,
        value: &[RatFn],
        modulus: &[RatFn],
        velocity: &[RatFn],
    ) -> Result<Element, Error> {
        let dx = self.partial_x(value)?;
        let dy = self.partial_y(value)?;
        self.add(dx, &self.product(&dy, velocity, modulus)?)
    }
}
