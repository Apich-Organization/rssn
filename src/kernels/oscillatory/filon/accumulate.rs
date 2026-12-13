//! Restore physical units without rounding each panel to the subnormal
//! lattice or overflowing before opposite endpoint terms can cancel.

use num_bigint::BigInt;
use num_complex::Complex64;
use num_rational::BigRational;
use num_traits::Float;
use num_traits::One;
use num_traits::ToPrimitive;
use num_traits::Zero;

use crate::kernels::dd::Dd;
use crate::kernels::numeric_common::scale_product;

// The smallest nonzero scaled factor product occurs in the derivative
// contribution, 2 * value * scale / (|omega| * |z|). Two binary64
// numerators can be as small as 2^-2148, and two denominators have
// product below 2^2048. Even there the accumulator retains >400 guard
// bits. Fixed-point division loses less than one unit per term. The
// denominator cannot grow with the number of unrelated frequencies or
// panel widths. Terms without divisors are represented exactly.
const FRACTION_BITS: usize = 4608;

fn fixed(
    value: f64,
    numerator: &[f64],
    denominator: &[f64],
) -> BigInt {
    let (mantissa, exponent, sign) = value.integer_decode();
    let mut shift = FRACTION_BITS as i32 + i32::from(exponent);
    let mut integer = BigInt::from(mantissa) * sign;
    let mut divisor = BigInt::one();
    for &factor in numerator {
        let (mantissa, exponent, _) = factor.integer_decode();
        integer *= mantissa;
        shift += i32::from(exponent);
    }
    for &factor in denominator {
        let (mantissa, exponent, _) = factor.integer_decode();
        divisor *= mantissa;
        shift -= i32::from(exponent);
    }
    if shift >= 0 {
        integer <<= shift as usize;
    } else {
        divisor <<= shift.unsigned_abs() as usize;
    }
    integer / divisor
}

#[derive(Default)]
pub(super) struct Component {
    ordinary: Dd,
    wide: Option<BigInt>,
}

impl Component {
    pub(super) fn add(
        &mut self,
        value: f64,
        numerator: &[f64],
        denominator: &[f64],
    ) {
        if value == 0.0 {
            return;
        }
        if self.wide.is_none()
            && let Ok(scaled) = scale_product(value, numerator, denominator)
            && scaled.is_normal()
            && scaled.abs() <= f64::MAX * 0.25
        {
            let next = self.ordinary + Dd::from_f64(scaled);
            if next.is_finite() {
                self.ordinary = next;
                return;
            }
        }
        // Import both parts only once. Rebuild the current contribution
        // from the unsqueezed factors, even if its f64 image was zero.
        let total = self.wide.get_or_insert_with(|| {
            let (high, low) = self.ordinary.parts();
            fixed(high, &[], &[]) + fixed(low, &[], &[])
        });
        *total += fixed(value, numerator, denominator);
    }

    // Tiny positive uncertainty must not be reported as exact zero. The
    // first representable positive value is a conservative reporting floor.
    pub(super) fn estimate(&self) -> Result<f64, String> {
        let Some(integer) = &self.wide else {
            return Ok(self.ordinary.to_f64());
        };
        let rounded = BigRational::new(integer.clone(), BigInt::one() << FRACTION_BITS)
            .to_f64()
            .filter(|value| value.is_finite())
            .ok_or("Filon error estimate overflows")?;
        if rounded == 0.0 && !integer.is_zero() {
            Ok(f64::from_bits(1))
        } else {
            Ok(rounded)
        }
    }

    fn finish(self) -> Result<f64, String> {
        let Some(integer) = self.wide else {
            return Ok(self.ordinary.to_f64());
        };
        if integer.is_zero() {
            return Ok(0.0);
        }
        BigRational::new(integer, BigInt::one() << FRACTION_BITS)
            .to_f64()
            .filter(|value| value.is_finite() && *value != 0.0)
            .ok_or_else(|| "Filon accumulated component is not representable".into())
    }
}

#[derive(Default)]
pub(super) struct Accumulator {
    real: Component,
    imaginary: Component,
}

impl Accumulator {
    pub(super) fn add(
        &mut self,
        value: Complex64,
        numerator: &[f64],
        denominator: &[f64],
    ) -> Result<(), String> {
        if !value.is_finite()
            || numerator
                .iter()
                .chain(denominator)
                .any(|s| !s.is_finite() || *s <= 0.0)
        {
            return Err("invalid scaled Filon contribution".into());
        }
        self.real.add(value.re, numerator, denominator);
        self.imaginary.add(value.im, numerator, denominator);
        Ok(())
    }

    pub(super) fn finish(self) -> Result<Complex64, String> {
        Ok(Complex64::new(
            self.real.finish()?,
            self.imaginary.finish()?,
        ))
    }
}
