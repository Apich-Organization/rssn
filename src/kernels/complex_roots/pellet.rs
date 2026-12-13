//! Verified disk counting without a floating-point rounding-mode assumption.
//!
//! Translate first, in exact Gaussian integers. Only *after* cancellation at
//! the center do we compress to fixed-point disks. The proof then needs just
//! integer operations, including the square roots in Pellet's inequality.

#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    clippy::single_call_fn,
    reason = "Taylor indices use validated degrees, BigInt arithmetic is exact and the fixed-point convolution bounds are proved below"
)]

use std::borrow::Cow;

use num_bigint::BigInt;
use num_complex::Complex;
use num_complex::Complex64;
use num_rational::BigRational;
use num_traits::ToPrimitive;
use num_traits::Zero;

use super::trim_leading_zeros;
use crate::kernels::complex_ball::ComplexBall;

// 257 terms per convolution and at most about 34 MiB of coefficient
// magnitudes for one worst-case binary64 Taylor shift. The fixed-point
// arithmetic proof relies on this degree limit.
pub(super) const MAX_DEGREE: usize = 256;
type Gaussian = Complex<BigInt>;

/// Replayable strict Pellet inequality for a disk. Every count includes
/// algebraic multiplicity. There are no roots on the certified circle.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RootCountCertificate {
    /// Disk in the original coordinates.
    pub disk: ComplexBall,
    /// Number of roots strictly inside the disk.
    pub count: usize,
    /// Exact order of vanishing at the encoded center (zero for a nonroot).
    pub center_multiplicity: usize,
    /// Number of root-squaring steps before the first successful inequality.
    pub graeffe_steps: u8,
}

impl RootCountCertificate {
    /// Recompute the certificate from the original ascending coefficients.
    /// No root approximations or data from the search are required.
    ///
    /// # Errors
    ///
    /// Returns an error for invalid inputs or cancellation, as in
    /// [`count_roots_verified`].
    pub fn verify(
        &self,
        coefficients: &[Complex64],
    ) -> Result<bool, String> {
        Ok(count_roots_verified(coefficients, self.disk, self.graeffe_steps)? == Some(*self))
    }
}

/// Certify the number of roots in a complex disk, including multiplicities.
///
/// Supply binary64 coefficients in ascending order. Each coefficient is
/// treated as an exact dyadic number. A nonzero constant gives count zero.
///
/// After the change of variables `z = disk.mid + disk.rad * w`, each Graeffe
/// step replaces every root by its square, preserving the number inside the
/// unit circle. If a single coefficient strictly dominates all others on
/// that circle, Rouché's theorem gives the count as its index. A budget of
/// zero tests the untransformed Taylor coefficients alone.
///
/// `Ok(None)` means inconclusive (e.g. a root on the boundary, insufficient
/// separation or precision). It makes no claim about the root count.
///
/// # Errors
///
/// Returns an error for a zero or nonfinite polynomial, degree above 256,
/// a nonfinite disk or nonpositive radius, or cancellation.
pub fn count_roots_verified(
    coefficients: &[Complex64],
    disk: ComplexBall,
    max_graeffe_steps: u8,
) -> Result<Option<RootCountCertificate>, String> {
    Polynomial::new(coefficients)?.count(disk, max_graeffe_steps)
}

pub(super) fn checkpoint() -> Result<(), String> {
    crate::cancellation::checkpoint().map_err(|error| error.to_string())
}

// Decode x = odd * 2^exponent. The caller has rejected infinities and NaNs.
// Zero is represented with exponent zero and needs no shifts.
fn dyadic(x: f64) -> (i64, i32) {
    if x == 0.0 {
        return (0, 0);
    }
    let bits = x.to_bits();
    let biased = ((bits >> 52) & 2047) as i32;
    let mantissa = (bits & ((1 << 52) - 1)) | (u64::from(biased != 0) << 52);
    let shift = mantissa.trailing_zeros();
    let magnitude = (mantissa >> shift) as i64;
    let exponent = biased.max(1) - 1075 + shift as i32;
    (
        if x.is_sign_negative() {
            -magnitude
        } else {
            magnitude
        },
        exponent,
    )
}

fn integer(
    x: f64,
    exponent: i32,
) -> BigInt {
    let (mantissa, power) = dyadic(x);
    BigInt::from(mantissa) << (power - exponent) as usize
}

#[derive(Clone)]
pub(super) struct Polynomial {
    coefficients: Vec<Gaussian>,
}

impl Polynomial {
    pub(super) fn new(coefficients: &[Complex64]) -> Result<Self, String> {
        checkpoint()?;
        let coefficients = trim_leading_zeros(coefficients);
        if coefficients.is_empty() || coefficients.iter().any(|c| !c.is_finite()) {
            return Err("root counting needs a nonzero polynomial with finite coefficients".into());
        }
        if coefficients.len() > MAX_DEGREE + 1 {
            return Err(format!(
                "verified root counting supports degree at most {MAX_DEGREE}"
            ));
        }
        let exponent = coefficients
            .iter()
            .fold(0, |e, c| e.min(dyadic(c.re).1).min(dyadic(c.im).1));
        let coefficients = coefficients
            .iter()
            .map(|c| Gaussian::new(integer(c.re, exponent), integer(c.im, exponent)))
            .collect();
        Ok(Self { coefficients })
    }

    pub(super) const fn degree(&self) -> usize {
        self.coefficients.len() - 1
    }

    // p^(order)/order! has coefficients binomial(k, order)*a[k].
    // Compute the row once, so every Newton step costs O(n-order)
    // Gaussian operations even for large root populations.
    pub(super) fn derivative(
        &self,
        order: usize,
    ) -> Cow<'_, Self> {
        if order == 0 {
            return Cow::Borrowed(self);
        }
        let mut binomial = BigInt::from(1u8);
        let mut coefficients = Vec::with_capacity(self.coefficients.len() - order);
        for (k, a) in self.coefficients.iter().enumerate().skip(order) {
            if k > order {
                binomial *= k;
                binomial /= k - order;
            }
            coefficients.push(Gaussian::new(&a.re * &binomial, &a.im * &binomial));
        }
        Cow::Owned(Self { coefficients })
    }

    // Write center=C/D, D=2^shift. Compute D^n p((C+w)/D) modulo
    // w^(order+1). The shift and radius are separated: a very small
    // radius need not burden *every* Taylor multiply with its denominator.
    fn translate(
        &self,
        center: Complex64,
        order: usize,
    ) -> Result<(Gaussian, usize, Vec<Gaussian>), String> {
        checkpoint()?;
        let exponent = 0.min(dyadic(center.re).1).min(dyadic(center.im).1);
        let shift = (-exponent) as usize;
        let c = Gaussian::new(integer(center.re, exponent), integer(center.im, exponent));
        if c.is_zero() {
            return Ok((c, shift, self.coefficients[..=order].to_vec()));
        }
        let mut t = vec![Gaussian::zero(); order + 1];
        for (j, coefficient) in self.coefficients.iter().rev().enumerate() {
            checkpoint()?;
            for k in (0..=j.min(order)).rev() {
                let mut re = &c.re * &t[k].re - &c.im * &t[k].im;
                let mut im = &c.re * &t[k].im + &c.im * &t[k].re;
                if k == 0 {
                    re += &coefficient.re << (shift * j);
                    im += &coefficient.im << (shift * j);
                } else {
                    re += &t[k - 1].re;
                    im += &t[k - 1].im;
                }
                t[k] = Gaussian::new(re, im);
            }
        }
        Ok((c, shift, t))
    }

    // Newton applied to the selected derivative in the scaled coordinates.
    // The next point is (C*t[1]-t[0])/(D*t[1]); round only its final real
    // and imaginary coordinates, even if the unscaled ratio would overflow.
    pub(super) fn refine(
        &self,
        center: Complex64,
    ) -> Result<Option<Complex64>, String> {
        let (c, shift, t) = self.translate(center, 1)?;
        let value = &t[0];
        let slope = &t[1];
        if value.is_zero() || slope.is_zero() {
            return Ok(None);
        }
        let norm = &slope.re * &slope.re + &slope.im * &slope.im;
        let re = c.re * &norm - (&value.re * &slope.re + &value.im * &slope.im);
        let im = c.im * &norm - (&value.im * &slope.re - &value.re * &slope.im);
        let denominator = norm << shift;
        let real = BigRational::new_raw(re, denominator.clone()).to_f64();
        let imag = BigRational::new_raw(im, denominator).to_f64();
        let Some((x, y)) = real.zip(imag) else {
            return Ok(None);
        };
        let next = Complex64::new(x, y);
        Ok((next.is_finite() && next != center).then_some(next))
    }

    // An upper estimate of storage for the two integer magnitudes per
    // coefficient, including either the center or the radius denominator.
    pub(super) fn shift_bytes(
        &self,
        disk: ComplexBall,
    ) -> usize {
        let exponent = 0
            .min(dyadic(disk.mid.re).1)
            .min(dyadic(disk.mid.im).1)
            .min(dyadic(disk.rad).1);
        let growth = [disk.mid.re, disk.mid.im, disk.rad]
            .into_iter()
            .map(|x| integer(x, exponent).bits() as usize)
            .fold(1 + (-exponent) as usize, usize::max)
            + 2;
        let bits = 2098 + self.degree() * growth;
        (self.degree() + 1) * (2 * bits.div_ceil(8) + std::mem::size_of::<Gaussian>())
    }

    pub(super) fn count(
        &self,
        disk: ComplexBall,
        max_steps: u8,
    ) -> Result<Option<RootCountCertificate>, String> {
        if !disk.is_finite() || disk.rad <= 0.0 {
            return Err("verified root counting needs a finite disk of positive radius".into());
        }
        let (_, shift, mut t) = self.translate(disk.mid, self.degree())?;
        // Now w = D * radius * z. Clear any remaining negative powers
        // of two with one common positive multiplier on the polynomial.
        let (odd, exponent) = dyadic(disk.rad);
        let power = exponent + shift as i32;
        let mut factor = BigInt::from(1u8);
        for (k, a) in t.iter_mut().enumerate() {
            checkpoint()?;
            let bits = if power < 0 {
                (self.degree() - k) * (-power) as usize
            } else {
                k * power as usize
            };
            if odd != 1 {
                a.re *= &factor;
                a.im *= &factor;
                factor *= odd;
            }
            a.re <<= bits;
            a.im <<= bits;
        }
        let center_multiplicity = t.iter().take_while(|c| c.is_zero()).count();
        let bits = t.iter().map(width).max().unwrap_or(0);
        let mut coefficients = t
            .iter()
            .map(|a| Fixed::enclose(a, bits))
            .collect::<Result<Vec<_>, _>>()?;
        drop(t);
        for graeffe_steps in 0..=max_steps {
            checkpoint()?;
            if let Some(count) = dominant(&coefficients) {
                return Ok(Some(RootCountCertificate {
                    disk,
                    count,
                    center_multiplicity,
                    graeffe_steps,
                }));
            }
            if graeffe_steps != max_steps {
                coefficients = graeffe(&coefficients);
            }
        }
        Ok(None)
    }
}

fn width(a: &Gaussian) -> u64 {
    a.re.bits().max(a.im.bits())
}

// A shared positive scaling of all coefficients does not affect a Pellet
// comparison. Normalize to 57 magnitude bits, leaving room for three units
// of outward rounding. Each component and radius then has magnitude < 2^58.
// Each product contributes at most 2*2^116 per axis, and at most 5*2^116
// to the radius. Even including symmetric products there are <=257 terms,
// so every signed accumulator fits i128 (257*5 < 2048).
const BITS: u32 = 57;
const _: () = assert!(5 * (MAX_DEGREE + 1) < 1_usize << (127 - 2 * (BITS + 1)));

#[derive(Clone, Copy, Default)]
struct Fixed {
    re: i128,
    im: i128,
    rad: i128,
}

impl Fixed {
    fn enclose(
        z: &Gaussian,
        bits: u64,
    ) -> Result<Self, String> {
        let right = bits.saturating_sub(u64::from(BITS));
        let left = u64::from(BITS).saturating_sub(bits);
        let rounded = |x: &BigInt| {
            ((x >> right) << left)
                .to_i128()
                .ok_or("integer root-count normalization exceeded its bit bound")
        };
        let lost = |x: &BigInt| i128::from(x.trailing_zeros().is_some_and(|k| k < right));
        Ok(Self {
            re: rounded(&z.re)?,
            im: rounded(&z.im)?,
            rad: lost(&z.re) + lost(&z.im),
        })
    }

    fn normalize(
        &mut self,
        bits: u32,
    ) {
        let right = bits.saturating_sub(BITS);
        let left = BITS.saturating_sub(bits);
        let mask = (1_i128 << right) - 1;
        let lost = |x: i128| i128::from(x & mask != 0);
        let rounding = lost(self.re) + lost(self.im) + lost(self.rad);
        self.re = (self.re >> right) << left;
        self.im = (self.im >> right) << left;
        self.rad = ((self.rad >> right) << left) + rounding;
    }

    const fn magnitude_squared(self) -> u128 {
        (self.re * self.re + self.im * self.im) as u128
    }

    const fn accumulate(
        &mut self,
        a: Self,
        b: Self,
        factor: i128,
    ) {
        self.re += factor * (a.re * b.re - a.im * b.im);
        self.im += factor * (a.re * b.im + a.im * b.re);
        self.rad += factor.abs()
            * ((a.re.abs() + a.im.abs()) * b.rad
                + (b.re.abs() + b.im.abs()) * a.rad
                + a.rad * b.rad);
    }
}

// Q(sqrt(w)) Q(-sqrt(w)) = E(w)^2 - w O(w)^2.
// The parity sign belongs to the lower index of each symmetric pair.
fn graeffe(q: &[Fixed]) -> Vec<Fixed> {
    let degree = q.len() - 1;
    let mut next = vec![Fixed::default(); q.len()];
    let mut largest = 0;
    for (k, out) in next.iter_mut().enumerate() {
        for j in 0..=k.min(degree - k) {
            let weight = if j == 0 { 1 } else { 2 };
            let sign = if (k - j).is_multiple_of(2) {
                1
            } else {
                -1
            };
            out.accumulate(q[k - j], q[k + j], sign * weight);
        }
        largest = largest.max(out.re.abs()).max(out.im.abs()).max(out.rad);
    }
    let bits = largest.cast_unsigned().bit_width();
    for a in &mut next {
        a.normalize(bits);
    }
    next
}

// Strict comparison against a sum of integer upper bounds, with the
// candidate's own radius also moved to the right of the inequality.
fn dominant(q: &[Fixed]) -> Option<usize> {
    let (k, pivot) = q
        .iter()
        .enumerate()
        .max_by_key(|(_, a)| a.magnitude_squared())?;
    let square = pivot.magnitude_squared();
    let mut threshold = 0_u128;
    for (j, a) in q.iter().enumerate() {
        threshold += a.rad as u128;
        if j != k {
            let norm = a.magnitude_squared();
            let floor = norm.isqrt();
            threshold += floor + u128::from(floor * floor < norm);
        }
        // An upper bound for any center norm is 2^59. Stop before squaring
        // a potential sum of 257 terms.
        if threshold >= 1 << 59 {
            return None;
        }
    }
    (square > threshold * threshold).then_some(k)
}
