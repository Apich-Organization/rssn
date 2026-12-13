//! Dense Laurent prefixes and replay by substitution in the final chart.

use num_traits::Zero;

use super::super::super::series_mul;
use super::super::Branch;
use super::Curve;
use super::Error;
use super::NewtonChart;
use super::NewtonStep;
use super::Q;
use super::checkpoint;
use super::validate;

/// How the residual unknown z of a Newton chart is determined.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PuiseuxEnd {
    /// A unique Taylor germ with z(0)=0 by the implicit function theorem.
    SimpleRoot,
    /// Select z=0 identically. This needs the exact polynomial identity
    /// G(t,0)=0, even when the requested truncation is empty.
    ZeroTail,
}

/// A replayable Laurent prefix on the grid `x=t^ramification`.
///
/// For n stored coefficients, the claim is
/// `y = sum_{j=0}^{n-1} coefficients[j] t^(first+j) + O(t^(first+n))`.
/// The error is a formal valuation bound. Interior and trailing zeros are
/// significant. For a nonempty path, `first` is the leading exponent in t.
/// An empty path selects a germ vanishing at zero and starts at power zero.
/// No analytic determination of the complex root of x is implied.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PuiseuxSeries {
    /// Complete path of substitutions, including edge polynomials and chosen roots.
    pub path: Vec<NewtonStep>,
    /// Reason the path can terminate.
    pub end: PuiseuxEnd,
    /// Grid denominator e, the product of the local denominators.
    pub ramification: usize,
    /// First stored power of t, signed to allow poles.
    pub first: i128,
    /// Consecutive coefficients in the uniformizing parameter t.
    pub coefficients: Vec<Q>,
}

impl NewtonChart {
    fn check_end(
        &self,
        end: PuiseuxEnd,
    ) -> Result<(), Error> {
        match end {
            | PuiseuxEnd::SimpleRoot if self.polynomial[0].first().is_some_and(|c| !c.is_zero()) => {
                Err(Error::NotOnCurve)
            },
            | PuiseuxEnd::SimpleRoot if !self.is_simple() => Err(Error::SingularBranch),
            | PuiseuxEnd::ZeroTail if !self.has_zero_tail() => Err(Error::NotExactTail),
            | _ => Ok(()),
        }
    }

    /// The known Laurent polynomial and the index at which the last chart's
    /// z contributes, clipped to the requested width. The first coefficient
    /// of z must be zero and shares its slot with the last chosen root.
    fn prefix(
        &self,
        terms: usize,
    ) -> Result<(i128, usize, Vec<Q>), Error> {
        if terms > self.limits.max_terms || terms > isize::MAX as usize / size_of::<Q>() {
            return Err(Error::TermLimit);
        }
        let mut first = 0;
        let mut coefficients = vec![Q::zero(); terms];
        let mut tail = 0;
        let mut suffix = self.ramification;
        let mut index = 0_i128;
        for (i, step) in self.path.iter().enumerate() {
            // Every denominator was checked against a current polygon
            // edge. The suffix is always divisible by the next denominator.
            suffix /= step.edge.denominator;
            let increment = step
                .edge
                .numerator
                .checked_mul(suffix as i128)
                .ok_or(Error::ExponentOverflow)?;
            if i == 0 {
                first = increment;
            } else {
                index = index
                    .checked_add(increment)
                    .ok_or(Error::ExponentOverflow)?;
            }
            if index >= terms as i128 {
                tail = terms;
                break;
            }
            tail = usize::try_from(index).map_err(|_| Error::InconsistentReduction)?;
            coefficients[tail].clone_from(&step.coefficient);
        }
        Ok((first, tail, coefficients))
    }

    /// Lift the chosen branch on its final grid. `terms` counts consecutive
    /// grid points from the first exponent, including zero coefficients.
    /// For example the positive leading root of `x y² = 1+x` gives
    /// `first=-1`, `ramification=2` and the prefix `[1, 0, 1/2, 0]`
    /// through powers strictly less than `x^(3/2)`.
    ///
    /// # Errors
    /// An unresolved branch, a false claim of zero tail, excessive length,
    /// an inconsistent lift or cancellation is returned as an error.
    pub fn series(
        &self,
        terms: usize,
        end: PuiseuxEnd,
    ) -> Result<PuiseuxSeries, Error> {
        checkpoint()?;
        self.check_end(end)?;
        let (first, tail, mut coefficients) = self.prefix(terms)?;
        if end == PuiseuxEnd::SimpleRoot && tail < terms {
            let z = Branch::lift(&self.polynomial, &Q::zero(), terms - tail)?;
            for (output, correction) in coefficients[tail..].iter_mut().zip(z) {
                *output += correction;
            }
        }
        Ok(PuiseuxSeries {
            path: self.path.clone(),
            end,
            ramification: self.ramification,
            first,
            coefficients,
        })
    }

    /// Independent of Newton lifting. A simple root lifts uniquely modulo
    /// every power of t, so direct substitution through the remaining
    /// precision suffices. Checking the original equation at the same
    /// precision would lose information at multiple roots and poles.
    fn verify_coefficients(
        &self,
        series: &PuiseuxSeries,
    ) -> Result<bool, Error> {
        let terms = series.coefficients.len();
        let (first, tail, prefix) = self.prefix(terms)?;
        if self.ramification != series.ramification || series.first != first {
            return Ok(false);
        }
        series.coefficients.iter().try_for_each(validate)?;
        if series.end == PuiseuxEnd::ZeroTail || tail == terms {
            return Ok(series.coefficients == prefix);
        }
        if series.coefficients[..=tail] != prefix[..=tail] {
            return Ok(false);
        }
        let mut z = series.coefficients[tail..].to_vec();
        z[0] = Q::zero();
        let mut value = vec![];
        for polynomial in self.polynomial.iter().rev() {
            checkpoint()?;
            value = series_mul(&value, &z, z.len());
            for (slot, c) in value.iter_mut().zip(polynomial) {
                *slot += c;
            }
        }
        Ok(value.iter().all(Zero::is_zero))
    }
}

impl Curve {
    /// Verify the path, termination condition, grid and every supplied
    /// coefficient. Rebuilds the polygon at each step and uses polynomial
    /// substitution in place of the generator's triangular Newton solves.
    /// Invalid edges, characteristic roots, terminations or coefficients
    /// return `Ok(false)`. Callers requiring a particular precision or branch
    /// must also match the requested width and path.
    ///
    /// # Errors
    /// Reports malformed rational encodings, exhausted resource bounds,
    /// arithmetic inconsistencies and cancellation.
    pub fn verify_puiseux(
        &self,
        series: &PuiseuxSeries,
    ) -> Result<bool, Error> {
        if series.path.len() > self.limits.max_terms
            || series.coefficients.len() > self.limits.max_terms
        {
            return Err(Error::TermLimit);
        }
        let mut chart = self.newton_chart()?;
        for step in &series.path {
            match chart.refine(&step.edge, &step.coefficient) {
                | Ok(()) => {},
                | Err(Error::InvalidNewtonStep) => return Ok(false),
                | Err(error) => return Err(error),
            }
        }
        match chart.check_end(series.end) {
            | Ok(()) => chart.verify_coefficients(series),
            | Err(Error::SingularBranch | Error::NotExactTail | Error::NotOnCurve) => Ok(false),
            | Err(error) => Err(error),
        }
    }
}
