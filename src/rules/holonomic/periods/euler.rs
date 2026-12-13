//! Exact germs of Euler integrals, including singular ODE origins.
//!
//! If W(x,0) is a beta density, write W(x,t)=W(x,0) E(x,t).
//! The normalized moments of x^j are rational. Expand `B E_t = T E` only
//! through the last exceptional recurrence index. Subsequent coefficients
//! need no polynomial expansion in x.

#![allow(
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    reason = "Taylor rows are resized before access, prior jets have j < n, and rational divisors are checked or positive beta shifts"
)]

use std::collections::VecDeque;

use num_bigint::BigInt;
use num_traits::One;
use num_traits::Zero;

use super::BigRational as Q;
use super::Certificate;
use super::Contour;
use super::Error;
use super::Plan;
use super::Polynomial;
use super::RatFn;
use super::Ring;
use super::algebra::scalar;
use super::checkpoint;
use crate::kernels::holonomic::recurrence;
use crate::rules::poly::univariate as uni;
use crate::rules::poly::univariate::QPoly;

/// Taylor series of the integral on `[0,1]` with W normalized to have
/// integral one at t=0. The polynomial amplitude is *outside* this normalization.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct EulerSeries {
    /// Exponent of x in W(x,0).
    pub alpha: Q,
    /// Exponent of 1-x in W(x,0).
    pub beta: Q,
    /// Number of leading coefficients determined by direct beta moments.
    pub direct_terms: usize,
    /// Ascending Taylor coefficients, including zeros through the requested length.
    pub coefficients: QPoly,
    /// Differential identities proving the recurrence used for continuation.
    pub certificate: Certificate,
}

fn integer(n: usize) -> Q {
    Q::from_integer(BigInt::from(n))
}

struct Origin {
    alpha: Q,
    beta: Q,
    b: Polynomial,
    t: Polynomial,
}

fn at_zero(p: &[RatFn]) -> Result<QPoly, Error> {
    let mut result = Vec::new();
    for c in p {
        let d = c
            .den
            .first()
            .filter(|v| !v.is_zero())
            .ok_or(Error::Origin)?;
        result.push(c.num.first().map_or_else(Q::zero, |n| n / d));
    }
    while result.last().is_some_and(Zero::is_zero) {
        result.pop();
    }
    Ok(result)
}

impl Origin {
    fn new(plan: &Plan) -> Result<Self, Error> {
        let ring = plan.ring;
        let w = &plan.weight;
        let mut b = w.denominator.clone();
        let mut a = w.dx.clone();
        let mut t = w.dt.clone();
        let mut exponents = [Q::zero(), Q::zero()];
        let bx = ring.dx(&b)?;
        for (i, exponent) in exponents.iter_mut().enumerate() {
            let point = scalar(i);
            if !ring.evaluate(&w.denominator, &point)?.is_zero() {
                continue;
            }
            let derivative = ring.evaluate(&bx, &point)?;
            if derivative.is_zero() || !ring.evaluate(&t, &point)?.is_zero() {
                return Err(Error::Endpoint);
            }
            let residue = ring.quotient(&ring.evaluate(&w.dx, &point)?, &derivative)?;
            let [value] = residue.num.as_slice() else {
                return Err(Error::Endpoint);
            };
            if residue.den.len() != 1 || value <= &-Q::one() {
                return Err(Error::Endpoint);
            }
            *exponent = value.clone();
            let factor = [point.neg(), scalar(1)];
            let base = ring.exact(&w.denominator, &factor)?;
            ring.axpy(&mut a, &residue.neg(), 0, &base)?;
            b = ring.exact(&b, &factor)?;
            t = ring.exact(&t, &factor)?;
        }
        // Strip the stationary endpoint poles in both logarithmic derivatives.
        // Normalize the remaining denominator by its constant in x. This also
        // removes a possible common t-adic scaling from the Bezout chain.
        let stationary = ring.exact(&w.denominator, &b)?;
        let a = ring.exact(&a, &stationary)?;
        let scale = b.first().filter(|c| !c.is_zero()).ok_or(Error::Origin)?;
        let normalize = |p: &[RatFn]| -> Result<Polynomial, Error> {
            p.iter().map(|c| ring.quotient(c, scale)).collect()
        };
        let t = normalize(&t)?;
        let a = normalize(&a)?;
        let b = normalize(&b)?;
        if at_zero(&b)? != [Q::one()] || !at_zero(&a)?.is_empty() {
            return Err(Error::Origin);
        }
        at_zero(&t)?;
        let [alpha, beta] = exponents;
        Ok(Self { alpha, beta, b, t })
    }

    fn initial(
        &self,
        ring: Ring,
        amplitude: &[RatFn],
        count: usize,
    ) -> Result<QPoly, Error> {
        if count == 0 {
            return Ok(Vec::new());
        }
        // A single scalar denominator D with D(0)=1 converts B,T,P
        // to polynomials. D multiplies both sides of the transport equation.
        // Thus the history length is independent of the last indicial root.
        let mut d = ring.common_denominator(self.b.iter().chain(&self.t).chain(amplitude))?;
        let d0 = d
            .first()
            .filter(|v| !v.is_zero())
            .ok_or(Error::Origin)?
            .clone();
        for v in &mut d {
            *v /= &d0;
        }
        ring.check_coefficients(&d)?;
        let b = transpose(ring, &self.b, &d, count)?;
        let t = transpose(ring, &self.t, &d, count)?;
        let p = transpose(ring, amplitude, &d, count)?;
        let history = b
            .len()
            .saturating_sub(1)
            .max(t.len())
            .max(p.len().saturating_sub(1));
        let mut weights: VecDeque<QPoly> = VecDeque::new();
        let mut moments = vec![Q::one()];
        let mut result = QPoly::new();
        for n in 0..count {
            checkpoint()?;
            let next = if n == 0 {
                vec![Q::one()]
            } else {
                // n E_n = sum_{j=0}^{n-1} (T_{n-1-j} - j B_{n-j}) E_j.
                let mut next = QPoly::new();
                for (i, prior) in weights.iter().enumerate() {
                    checkpoint()?;
                    let j = n - 1 - i;
                    let scaled = b
                        .get(i + 1)
                        .map_or_else(Vec::new, |v| uni::mul(&[integer(j)], v));
                    let factor = uni::sub(t.get(i).map_or(&[], Vec::as_slice), &scaled);
                    next = uni::add(
                        &next,
                        &ring.convolution(&factor, prior, ring.0.max_x_degree)?,
                    );
                    ring.check_scalars(&next)?;
                }
                for v in &mut next {
                    *v /= integer(n);
                    ring.check_coefficients(std::slice::from_ref(v))?;
                }
                next
            };
            weights.push_front(next);
            let mut integrand = QPoly::new();
            for (coefficient, weight) in p.iter().zip(&weights) {
                checkpoint()?;
                integrand = uni::add(
                    &integrand,
                    &ring.convolution(coefficient, weight, ring.0.max_x_degree)?,
                );
                ring.check_scalars(&integrand)?;
            }
            weights.truncate(history);
            while moments.len() < integrand.len() {
                let j = integer(moments.len());
                let ratio = (&self.alpha + &j) / (&self.alpha + &self.beta + j + Q::one());
                let moment = moments.last().ok_or(Error::Inconsistent)? * ratio;
                ring.check_coefficients(std::slice::from_ref(&moment))?;
                moments.push(moment);
            }
            let mut value: Q = integrand.iter().zip(&moments).map(|(a, b)| a * b).sum();
            // The moment just computed belongs to D times the desired germ.
            for (coefficient, prior) in d.iter().skip(1).zip(result.iter().rev()) {
                value -= coefficient * prior;
            }
            ring.check_coefficients(std::slice::from_ref(&value))?;
            result.push(value);
        }
        Ok(result)
    }
}

/// Transpose the cleared polynomial D(t) P(x,t) into Q[x][t].
fn transpose(
    ring: Ring,
    p: &[RatFn],
    d: &[Q],
    count: usize,
) -> Result<Vec<QPoly>, Error> {
    let mut out: Vec<QPoly> = Vec::new();
    for (i, c) in p.iter().enumerate() {
        checkpoint()?;
        if c.is_zero() {
            continue;
        }
        let (factor, remainder) = uni::divrem(d, &c.den).ok_or(Error::Inconsistent)?;
        if !remainder.is_empty() {
            return Err(Error::Inconsistent);
        }
        let row = ring.convolution(&factor, &c.num, ring.0.max_t_degree)?;
        ring.check_coefficients(&row)?;
        for (k, v) in row.into_iter().take(count).enumerate() {
            if !v.is_zero() {
                if k >= out.len() {
                    out.resize_with(k + 1, Vec::new);
                }
                out[k].resize(i, Q::zero());
                out[k].push(v);
            }
        }
    }
    Ok(out)
}

impl Plan {
    /// Compute the normalized Euler integral germ on `[0,1]`. After stripping
    /// x^alpha (1-x)^beta, require a regular weight with constant value at
    /// t=0 and an x-independent nonzero denominator there. A rational
    /// amplitude coefficient must be regular at the origin.
    ///
    /// # Errors
    /// Returns an error if the certificate search fails, the beta origin
    /// conditions fail, a recurrence contradicts the direct moments, the host
    /// cancels the request or the limits are exceeded.
    pub fn euler_series(
        &self,
        amplitude: &[RatFn],
        terms: usize,
    ) -> Result<EulerSeries, Error> {
        let ring = self.ring;
        if terms > ring.0.max_terms || terms > (isize::MAX as usize) / size_of::<Q>() {
            return Err(Error::Terms);
        }
        let input = ring.input(amplitude)?;
        at_zero(&input)?;
        let origin = Origin::new(self)?;
        let certificate = self.integrate(
            &input,
            &Contour::Path {
                from: scalar(0),
                to: scalar(1),
            },
        )?;
        let shifts = recurrence(&certificate.operator);
        let ((highest, lead), lower) = shifts.split_last().ok_or(Error::Inconsistent)?;
        let index = |k: usize| integer(k) - Q::from_integer(BigInt::from(*highest));
        let mut direct_terms = 0;
        for k in (0..terms).rev() {
            checkpoint()?;
            if uni::eval(lead, &index(k)).is_zero() {
                direct_terms = k + 1;
                break;
            }
        }
        let mut coefficients = origin.initial(ring, &input, direct_terms)?;
        for k in 0..terms {
            checkpoint()?;
            let n = index(k);
            let mut sum = Q::zero();
            for (shift, c) in lower {
                let gap = usize::try_from(highest.abs_diff(*shift)).map_err(|_| Error::Degree)?;
                if let Some(j) = k.checked_sub(gap) {
                    sum += uni::eval(c, &n) * coefficients.get(j).ok_or(Error::Inconsistent)?;
                }
            }
            let pivot = uni::eval(lead, &n);
            if let Some(seed) = coefficients.get(k) {
                if !(sum + pivot * seed).is_zero() {
                    return Err(Error::Inconsistent);
                }
            } else {
                if pivot.is_zero() {
                    return Err(Error::Inconsistent);
                }
                let next = -sum / pivot;
                ring.check_coefficients(std::slice::from_ref(&next))?;
                coefficients.push(next);
            }
        }
        Ok(EulerSeries {
            alpha: origin.alpha,
            beta: origin.beta,
            direct_terms,
            coefficients,
            certificate,
        })
    }

    /// Verify the normalized germ, including its length, endpoint exponents,
    /// exceptional Taylor data and the differential certificate. This checks
    /// the operator on monomials directly, independently of the conversion
    /// to a recurrence used by [`Self::euler_series`].
    ///
    /// # Errors
    /// As for [`Self::verify`], also rejecting an unsupported beta origin
    /// or an expansion exceeding the series budget.
    pub fn verify_euler(
        &self,
        amplitude: &[RatFn],
        terms: usize,
        germ: &EulerSeries,
    ) -> Result<bool, Error> {
        let ring = self.ring;
        if terms > ring.0.max_terms {
            return Err(Error::Terms);
        }
        if germ.coefficients.len() != terms || germ.direct_terms > terms {
            return Ok(false);
        }
        let input = ring.input(amplitude)?;
        at_zero(&input)?;
        let origin = Origin::new(self)?;
        let normalize = |v: &Q| -> Result<Q, Error> {
            ring.check_scalars(std::slice::from_ref(v))?;
            Ok(v.reduced())
        };
        if origin.alpha != normalize(&germ.alpha)?
            || origin.beta != normalize(&germ.beta)?
            || !self.verify(
                &input,
                &Contour::Path {
                    from: scalar(0),
                    to: scalar(1),
                },
                &germ.certificate,
            )?
        {
            return Ok(false);
        }
        let coefficients = germ
            .coefficients
            .iter()
            .map(normalize)
            .collect::<Result<Vec<_>, _>>()?;
        // At output degree m, t^j D^i reads input m-j+i with multiplier
        // (m-j+1)...(m-j+i). For each j, process i in increasing order.
        let mut columns = std::collections::BTreeMap::<usize, Vec<(usize, Q)>>::new();
        let mut shift = i128::MIN;
        for (i, p) in germ.certificate.operator.iter().enumerate() {
            for (j, q) in p.iter().enumerate() {
                if !q.is_zero() {
                    shift = shift.max(i as i128 - j as i128);
                    columns.entry(j).or_default().push((i, normalize(q)?));
                }
            }
        }
        if columns.is_empty() {
            return Ok(false);
        }
        let mut direct = 0;
        for k in 0..terms {
            checkpoint()?;
            let mut residual = Q::zero();
            let mut leading = Q::zero();
            let output = k as i128 - shift;
            for (&j, column) in &columns {
                let Ok(base) = usize::try_from(output - j as i128) else {
                    break;
                };
                let mut factor = BigInt::one();
                let mut order = 0;
                for (i, q) in column {
                    while order < *i {
                        order += 1;
                        factor *= base.checked_add(order).ok_or(Error::Degree)?;
                    }
                    let index = base.checked_add(order).ok_or(Error::Degree)?;
                    let multiplier = q * &factor;
                    if index == k {
                        leading += &multiplier;
                    }
                    residual += multiplier * coefficients.get(index).ok_or(Error::Inconsistent)?;
                }
            }
            if !residual.is_zero() {
                return Ok(false);
            }
            if leading.is_zero() {
                direct = k + 1;
            }
        }
        if direct != germ.direct_terms {
            return Ok(false);
        }
        Ok(coefficients.starts_with(&origin.initial(ring, &input, direct)?))
    }
}
