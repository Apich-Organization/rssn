//! Exact local integration of a rational differential on a selected branch.
//!
//! Write the reduced observable as `f = sum c_j(x) y^j`. In the uniformizer
//! x=t^e, y=t^b Y, the equation for a primitive H is
//!
//! ```text
//! t H' = e sum_j t^w_j Y^j N_j(t^e)/D_j(t^e)
//! w_j  = e (1 + ord_x c_j) + b j,        D_j(0) != 0.
//! ```
//!
//! The quotient algebra has already eliminated y from denominators. Thus
//! `w = min(0,min_j w_j)` is a lower bound *before* any series arithmetic.
//! Keeping n = through - w + 1 coefficients of Y suffices even when a pole
//! cancels on this particular branch. The kernel of the Euler operator is
//! the integration constant. Its missing constant image is supplied by
//! log(t). This gives a unique formal primitive at fixed zero constant.
//!
//! Generation uses triangular unit-series division and Horner evaluation.
//! Replay differentiates the answer and clears unit denominators, using
//! ascending powers of Y. No finite sampling or analytic continuation is
//! involved. The statement concerns one formal branch, not a global
//! elementary antiderivative or a choice of a complex logarithm.

use num_bigint::BigInt;
use num_traits::One;
use num_traits::Zero;

use super::super::series_mul;
use super::Error;
use super::NewtonStep;
use super::Poly;
use super::PuiseuxEnd;
use super::PuiseuxSeries;
use super::Q;
use super::Section;
use super::checkpoint;
use super::quotient::validate;

/// Formal primitive on a ramified grid.
///
/// For x=t^e this represents
/// `residue log(t) + sum_k coefficients[k] t^(first+k)`. The coefficient
/// at exponent zero is fixed to zero. A nonzero residue obstructs a
/// meromorphic primitive on this local branch.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct LocalPrimitive {
    /// Exact branch path and the Laurent prefix used in the computation.
    pub branch: PuiseuxSeries,
    /// First stored power of t, a nonpositive bound. Leading zeros matter.
    pub first: i128,
    /// Consecutive Laurent coefficients up to the requested power inclusive.
    pub coefficients: Poly,
    /// Residue of f dx in the t coordinate, the coefficient of log(t).
    pub residue: Q,
}

struct Unit<'a> {
    weight: i128,
    numerator: &'a [Q],
    denominator: &'a [Q],
}

struct Layout<'a> {
    first: i128,
    width: usize,
    units: Vec<Option<Unit<'a>>>,
}

fn scalar(n: i128) -> Q {
    Q::from_integer(BigInt::from(n))
}

impl Unit<'_> {
    fn offset(
        &self,
        first: i128,
        width: usize,
    ) -> Result<Option<usize>, Error> {
        let shift = self
            .weight
            .checked_sub(first)
            .ok_or(Error::ExponentOverflow)?;
        if shift >= width as i128 {
            return Ok(None);
        }
        Ok(Some(
            usize::try_from(shift).map_err(|_| Error::InconsistentReduction)?,
        ))
    }

    // The destination is strided by e. Do not materialize zeros between
    // adjacent powers of x, which can be very far apart on the t grid.
    fn accumulate(
        &self,
        dst: &mut [Q],
        e: usize,
    ) -> Result<(), Error> {
        let count = dst.len().div_ceil(e);
        let mut quotient = Vec::<Q>::with_capacity(count);
        for (i, output) in dst.iter_mut().step_by(e).enumerate() {
            checkpoint()?;
            let mut c = self.numerator.get(i).cloned().unwrap_or_else(Q::zero);
            for (factor, prior) in self.denominator.iter().skip(1).zip(quotient.iter().rev()) {
                if !factor.is_zero() && !prior.is_zero() {
                    c -= factor * prior;
                }
            }
            c /= &self.denominator[0];
            *output += &c;
            quotient.push(c);
        }
        Ok(())
    }
}

impl Section<'_> {
    fn layout(
        &self,
        branch: &PuiseuxSeries,
        through: usize,
    ) -> Result<Layout<'_>, Error> {
        if !self.feedback.is_empty() {
            return Err(Error::NonAlgebraicSection);
        }
        let mut units = Vec::with_capacity(self.initial.len());
        let mut first = 0;
        for (j, c) in self.initial.iter().enumerate() {
            let Some(i) = c.num.iter().position(|v| !v.is_zero()) else {
                units.push(None);
                continue;
            };
            let k = c
                .den
                .iter()
                .position(|v| !v.is_zero())
                .ok_or(Error::InconsistentReduction)?;
            let shift = branch
                .first
                .checked_mul(j as i128)
                .ok_or(Error::ExponentOverflow)?;
            let weight = (1 + i as i128 - k as i128)
                .checked_mul(branch.ramification as i128)
                .and_then(|v| v.checked_add(shift))
                .ok_or(Error::ExponentOverflow)?;
            first = first.min(weight);
            units.push(Some(Unit {
                weight,
                numerator: &c.num[i..],
                denominator: &c.den[k..],
            }));
        }
        let width = (through as i128)
            .checked_sub(first)
            .and_then(|n| n.checked_add(1))
            .and_then(|n| usize::try_from(n).ok())
            .ok_or(Error::TermLimit)?;
        if width > self.curve.limits.max_terms || width > isize::MAX as usize / size_of::<Q>() {
            return Err(Error::TermLimit);
        }
        Ok(Layout { first, width, units })
    }

    /// Integrate this root or rational observable times dx along an
    /// explicit Newton path. Include the principal part, log residue and
    /// all nonnegative powers through `through` in the uniformizer.
    ///
    /// For y²=x and the positive leading root, integrate
    /// `(1+y)/x² + 1/x`. With x=t² the primitive is
    /// `-1/t² - 2/t + 2 log(t)`.
    ///
    /// ```
    /// use num_rational::BigRational;
    /// use rssn::kernels::holonomic::Limits;
    /// use rssn::kernels::holonomic::algebraic::Curve;
    /// use rssn::kernels::holonomic::algebraic::PuiseuxEnd;
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// let q = |v: i64| BigRational::from_integer(v.into());
    /// let curve = Curve::new(&[vec![q(0), q(-1)], vec![], vec![q(1)]], &Limits::default())?;
    /// let f = curve.rational(&[vec![q(1), q(1)], vec![q(1)]], &[vec![q(0), q(0), q(1)]])?;
    /// let mut chart = curve.newton_chart()?;
    /// let edges = chart.edges()?;
    /// chart.refine(&edges[0], &q(1))?;
    /// let end = PuiseuxEnd::SimpleRoot;
    /// let h = f.local_primitive(chart.path(), end, 0)?;
    /// assert_eq!(h.coefficients, vec![q(-1), q(-2), q(0)]);
    /// assert_eq!(h.residue, q(2));
    /// assert!(f.verify_local_primitive(chart.path(), end, 0, &h)?);
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    /// Rejects outer differential modules, invalid or unresolved paths,
    /// overflow, cancellation and requests exceeding the curve's limits.
    /// The term budget includes the entire possible principal part.
    pub fn local_primitive(
        &self,
        path: &[NewtonStep],
        end: PuiseuxEnd,
        through: usize,
    ) -> Result<LocalPrimitive, Error> {
        let mut chart = self.curve.newton_chart()?;
        for step in path {
            chart.refine(&step.edge, &step.coefficient)?;
        }
        let Layout { first, width, units } = self.layout(&chart.series(0, end)?, through)?;
        let branch = chart.series(width, end)?;
        let e = branch.ramification;
        let mut coefficients = vec![Q::zero(); width];
        for (k, unit) in units.iter().rev().enumerate() {
            checkpoint()?;
            if k > 0 {
                coefficients = series_mul(&coefficients, &branch.coefficients, width);
            }
            if let Some(unit) = unit
                && let Some(start) = unit.offset(first, width)?
            {
                unit.accumulate(&mut coefficients[start..], e)?;
            }
        }
        let mut residue = Q::zero();
        let factor = scalar(e as i128);
        for (i, value) in coefficients.iter_mut().enumerate() {
            let exponent = first + i as i128;
            *value *= &factor;
            if exponent == 0 {
                residue = std::mem::take(value);
            } else {
                *value /= scalar(exponent);
            }
        }
        Ok(LocalPrimitive {
            branch,
            first,
            coefficients,
            residue,
        })
    }

    /// Verify a local primitive against this section, an independently
    /// specified branch path, termination condition and absolute precision.
    /// Checks the branch itself and the differential identity modulo
    /// `t^(through+1)` after applying the Euler operator.
    ///
    /// # Errors
    /// Reports malformed rationals, invalid computations, budget exhaustion
    /// and cancellation separately from a false identity.
    pub fn verify_local_primitive(
        &self,
        path: &[NewtonStep],
        end: PuiseuxEnd,
        through: usize,
        answer: &LocalPrimitive,
    ) -> Result<bool, Error> {
        let branch = &answer.branch;
        if branch.end != end || !self.curve.verify_puiseux(branch)? || branch.path != path {
            return Ok(false);
        }
        let Layout { first, width, units } = self.layout(branch, through)?;
        if first != answer.first
            || width != answer.coefficients.len()
            || width != branch.coefficients.len()
        {
            return Ok(false);
        }
        validate(&answer.residue)?;
        let mut residual = answer.coefficients.clone();
        for (i, c) in residual.iter_mut().enumerate() {
            validate(c)?;
            let exponent = first + i as i128;
            if exponent == 0 {
                if !c.is_zero() {
                    return Ok(false);
                }
                c.clone_from(&answer.residue);
            } else {
                *c *= scalar(exponent);
            }
        }
        // At entry to step j, basis = Y^j product_{i<j} D_i.
        // Clearing each new denominator also multiplies all prior terms.
        let e = branch.ramification;
        let mut basis = vec![Q::one()];
        let factor = scalar(e as i128);
        for (j, unit) in units.iter().enumerate() {
            checkpoint()?;
            if let Some(unit) = unit
                && let Some(offset) = unit.offset(first, width)?
            {
                let mut divisor = vec![Q::zero(); width];
                for (d, c) in divisor.iter_mut().step_by(e).zip(unit.denominator) {
                    d.clone_from(c);
                }
                residual = series_mul(&divisor, &residual, width);
                for (start, c) in (offset..width).step_by(e).zip(unit.numerator) {
                    if !c.is_zero() {
                        let scale = &factor * c;
                        for (dst, v) in residual[start..].iter_mut().zip(&basis) {
                            *dst -= &scale * v;
                        }
                    }
                }
                if j + 1 < units.len() {
                    basis = series_mul(&divisor, &basis, width);
                }
            }
            if j + 1 < units.len() {
                basis = series_mul(&basis, &branch.coefficients, width);
            }
        }
        Ok(residual.iter().all(Zero::is_zero))
    }
}
