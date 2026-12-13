//! Dense polynomials over Q(t). Coefficients are normalized at the input
//! boundary, so all internal zero and leading coefficient tests are exact.

use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

use super::BigRational;
use super::Error;
use super::Limits;
use super::Polynomial;
use super::RatFn;
use super::checkpoint;
use crate::rules::poly::univariate as uni;

pub(super) fn scalar(n: usize) -> RatFn {
    RatFn::constant(BigRational::from_integer(BigInt::from(n)))
}

pub(super) fn trim(p: &mut Polynomial) {
    while p.last().is_some_and(RatFn::is_zero) {
        p.pop();
    }
}

#[derive(Clone, Copy, Debug)]
pub(super) struct Ring(pub(super) Limits);

impl Ring {
    pub(super) fn check_coefficients(
        self,
        p: &[BigRational],
    ) -> Result<(), Error> {
        if p.len().saturating_sub(1) > self.0.max_t_degree {
            return Err(Error::Degree);
        }
        self.check_scalars(p)
    }

    pub(super) fn check_scalars(
        self,
        p: &[BigRational],
    ) -> Result<(), Error> {
        let mut common = BigInt::one();
        for c in p {
            if c.numer().bits().max(c.denom().bits()) > self.0.max_bits {
                return Err(Error::Bits);
            }
            if c.denom().is_zero() {
                return Err(Error::ZeroDenominator);
            }
            if !c.denom().is_one() {
                common = common.lcm(c.denom());
                if common.bits() > self.0.max_bits {
                    return Err(Error::Bits);
                }
            }
        }
        Ok(())
    }

    pub(super) fn read(
        self,
        c: &RatFn,
    ) -> Result<RatFn, Error> {
        self.check_coefficients(&c.num)?;
        self.check_coefficients(&c.den)?;
        // Public fields and Ratio::new_raw allow an unnormalized input.
        let normalize = |p: &[BigRational]| p.iter().map(BigRational::reduced).collect();
        self.checked(
            RatFn::new(normalize(&c.num), normalize(&c.den)).ok_or(Error::ZeroDenominator)?,
        )
    }

    pub(super) fn input(
        self,
        p: &[RatFn],
    ) -> Result<Polynomial, Error> {
        checkpoint()?;
        if p.len().saturating_sub(1) > self.0.max_x_degree {
            return Err(Error::Degree);
        }
        let mut result = p
            .iter()
            .map(|c| self.read(c))
            .collect::<Result<Polynomial, _>>()?;
        trim(&mut result);
        Ok(result)
    }

    pub(super) fn checked(
        self,
        c: RatFn,
    ) -> Result<RatFn, Error> {
        self.check_coefficients(&c.num)?;
        self.check_coefficients(&c.den)?;
        Ok(c)
    }

    pub(super) fn quotient(
        self,
        a: &RatFn,
        b: &RatFn,
    ) -> Result<RatFn, Error> {
        self.checked(a.div(b).ok_or(Error::Inconsistent)?)
    }

    pub(super) fn plus(
        self,
        a: &RatFn,
        b: &RatFn,
    ) -> Result<RatFn, Error> {
        if a.is_zero() {
            return Ok(b.clone());
        }
        if b.is_zero() {
            return Ok(a.clone());
        }
        if a.den == b.den && a.den.len() == 1 {
            return self.checked(RatFn::poly(uni::add(&a.num, &b.num)));
        }
        self.checked(a.add(b))
    }

    /// Preflight the output degree and common denominators *before*
    /// integer convolution allocates a dense cleared coefficient array.
    pub(super) fn convolution(
        self,
        a: &[BigRational],
        b: &[BigRational],
        degree: usize,
    ) -> Result<uni::QPoly, Error> {
        if a.is_empty() || b.is_empty() {
            return Ok(Vec::new());
        }
        if a.len()
            .saturating_sub(1)
            .checked_add(b.len().saturating_sub(1))
            .is_none_or(|n| n > degree)
        {
            return Err(Error::Degree);
        }
        self.check_scalars(a)?;
        self.check_scalars(b)?;
        let result = uni::mul(a, b);
        self.check_scalars(&result)?;
        Ok(result)
    }

    pub(super) fn times(
        self,
        a: &RatFn,
        b: &RatFn,
    ) -> Result<RatFn, Error> {
        if a.is_zero() || b.is_zero() {
            return Ok(RatFn::zero());
        }
        if a.den.len() == 1 && b.den.len() == 1 {
            return Ok(RatFn::poly(self.convolution(
                &a.num,
                &b.num,
                self.0.max_t_degree,
            )?));
        }
        self.checked(a.mul(b))
    }

    /// target += c x^shift source. Zero high coefficients are removed.
    pub(super) fn axpy(
        self,
        target: &mut Polynomial,
        c: &RatFn,
        shift: usize,
        source: &[RatFn],
    ) -> Result<(), Error> {
        if c.is_zero() || source.is_empty() {
            return Ok(());
        }
        let len = source.len().checked_add(shift).ok_or(Error::Degree)?;
        if len.saturating_sub(1) > self.0.max_x_degree {
            return Err(Error::Degree);
        }
        if len > target.len() {
            target.resize_with(len, RatFn::zero);
        }
        for (z, y) in target.iter_mut().skip(shift).zip(source) {
            if !y.is_zero() {
                *z = self.plus(z, &self.times(c, y)?)?;
            }
        }
        trim(target);
        Ok(())
    }

    pub(super) fn sub(
        self,
        a: &[RatFn],
        b: &[RatFn],
    ) -> Result<Polynomial, Error> {
        let mut out = a.to_vec();
        self.axpy(&mut out, &scalar(1).neg(), 0, b)?;
        Ok(out)
    }

    pub(super) fn mul(
        self,
        a: &[RatFn],
        b: &[RatFn],
    ) -> Result<Polynomial, Error> {
        let mut out = Vec::new();
        for (i, c) in a.iter().enumerate() {
            checkpoint()?;
            self.axpy(&mut out, c, i, b)?;
        }
        Ok(out)
    }

    pub(super) fn dx(
        self,
        a: &[RatFn],
    ) -> Result<Polynomial, Error> {
        a.iter()
            .enumerate()
            .skip(1)
            .map(|(i, c)| self.times(&scalar(i), c))
            .collect()
    }

    pub(super) fn dt(
        self,
        a: &[RatFn],
    ) -> Result<Polynomial, Error> {
        let mut out = a
            .iter()
            .map(|c| self.checked(c.deriv()))
            .collect::<Result<Polynomial, _>>()?;
        trim(&mut out);
        Ok(out)
    }

    pub(super) fn evaluate(
        self,
        a: &[RatFn],
        x: &RatFn,
    ) -> Result<RatFn, Error> {
        a.iter()
            .rev()
            .try_fold(RatFn::zero(), |s, c| self.plus(&self.times(&s, x)?, c))
    }

    pub(super) fn divrem(
        self,
        a: &[RatFn],
        b: &[RatFn],
    ) -> Result<(Polynomial, Polynomial), Error> {
        let lead = b.last().ok_or(Error::ZeroDenominator)?;
        let mut r = a.to_vec();
        let mut q = Vec::new();
        while let Some(k) = r.len().checked_sub(b.len()) {
            checkpoint()?;
            let factor = self.quotient(r.last().ok_or(Error::Inconsistent)?, lead)?;
            self.axpy(&mut q, &factor, k, &[scalar(1)])?;
            self.axpy(&mut r, &factor.neg(), k, b)?;
        }
        Ok((q, r))
    }

    pub(super) fn exact(
        self,
        a: &[RatFn],
        b: &[RatFn],
    ) -> Result<Polynomial, Error> {
        let (q, r) = self.divrem(a, b)?;
        if !r.is_empty() {
            return Err(Error::Inconsistent);
        }
        Ok(q)
    }

    /// g = gcd(a,b), s a = g modulo b. A unit multiple of g suffices.
    pub(super) fn bezout(
        self,
        a: &[RatFn],
        b: &[RatFn],
    ) -> Result<(Polynomial, Polynomial), Error> {
        let (mut prev, mut curr) = (b.to_vec(), a.to_vec());
        let (mut u, mut v) = (Vec::new(), vec![scalar(1)]);
        while !curr.is_empty() {
            let (q, r) = self.divrem(&prev, &curr)?;
            (prev, curr) = (curr, r);
            let next = self.sub(&u, &self.mul(&q, &v)?)?;
            (u, v) = (v, next);
        }
        Ok((prev, u))
    }

    pub(super) fn common_denominator<'a>(
        self,
        row: impl IntoIterator<Item = &'a RatFn>,
    ) -> Result<uni::QPoly, Error> {
        let mut lcm = vec![BigRational::one()];
        for c in row {
            checkpoint()?;
            if c.den.len() == 1 {
                continue;
            }
            let g = uni::gcd(&lcm, &c.den);
            let (factor, rem) = uni::divrem(&c.den, &g).ok_or(Error::Inconsistent)?;
            if !rem.is_empty() {
                return Err(Error::Inconsistent);
            }
            lcm = self.convolution(&lcm, &factor, self.0.max_t_degree)?;
            self.check_coefficients(&lcm)?;
        }
        Ok(lcm)
    }

    /// Clear a vector's common denominator and integer content, orienting
    /// the highest-order leading coefficient positively.
    #[allow(
        clippy::arithmetic_side_effects,
        reason = "arbitrary-precision scaling uses the nonzero content of a row with a nonzero leading term"
    )]
    pub(super) fn operator(
        self,
        row: &[RatFn],
    ) -> Result<Vec<uni::QPoly>, Error> {
        let lcm = self.common_denominator(row)?;
        let mut result = Vec::with_capacity(row.len());
        let mut scale = BigInt::one();
        let mut content = BigInt::zero();
        for c in row {
            let (factor, rem) = uni::divrem(&lcm, &c.den).ok_or(Error::Inconsistent)?;
            if !rem.is_empty() {
                return Err(Error::Inconsistent);
            }
            let p = self.convolution(&factor, &c.num, self.0.max_t_degree)?;
            self.check_coefficients(&p)?;
            for v in &p {
                scale = scale.lcm(v.denom());
                content = content.gcd(v.numer());
                if scale.bits() > self.0.max_bits {
                    return Err(Error::Bits);
                }
            }
            result.push(p);
        }
        let leading = result
            .last()
            .and_then(|p| p.last())
            .ok_or(Error::Inconsistent)?;
        if leading.is_negative() {
            scale = -scale;
        }
        let factor = BigRational::new(scale, content);
        for p in &mut result {
            for c in &mut *p {
                *c *= &factor;
            }
            self.check_coefficients(p)?;
        }
        Ok(result)
    }
}
