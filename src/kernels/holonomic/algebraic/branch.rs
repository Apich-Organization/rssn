//! Simple rational germs. The global module can be singular at the expansion
//! point even when the selected local branch is regular.

use num_bigint::BigInt;
use num_traits::Zero;

use super::super::Expr;
use super::super::Limits;
use super::super::Operator;
use super::super::Poly;
use super::super::Q;
use super::super::annihilator;
use super::super::deciding_terms;
use super::super::primitive;
use super::super::recurrence;
use super::super::series_mul;
use super::super::sum_operator;
use super::Curve;
use super::Error;
use super::checkpoint;
use super::quotient::validate;
use super::validate_operator;

/// A Taylor branch with a simple rational root at zero. The initial data
/// select the germ. The associated differential operator acts on the whole
/// reduced curve, so different branches can share it.
#[derive(Clone, Debug)]
pub struct Branch {
    polynomial: Vec<Poly>,
    origin: Q,
    operator: Operator,
    limits: Limits,
}

impl Curve {
    /// Select the unique formal Taylor solution with `y(0) = origin` and
    /// compute its global annihilator. The primitive equation clears poles
    /// in the generic monic presentation before evaluating at zero.
    ///
    /// # Errors
    /// Rejects a missing or multiple root, invalid input, exhausted bounds
    /// and cancellation. Singular or Puiseux branches need more local data.
    pub fn branch(
        &self,
        origin: &Q,
    ) -> Result<Branch, Error> {
        checkpoint()?;
        validate(origin)?;
        let polynomial = primitive(&self.modulus);
        let mut value = Q::zero();
        let mut slope = Q::zero();
        for coefficient in polynomial.iter().rev() {
            slope = slope * origin + &value;
            value *= origin;
            if let Some(constant) = coefficient.first() {
                value += constant;
            }
        }
        if !value.is_zero() {
            return Err(Error::NotOnCurve);
        }
        if slope.is_zero() {
            return Err(Error::SingularBranch);
        }
        Ok(Branch {
            polynomial,
            origin: origin.clone(),
            operator: self.root().annihilator()?,
            limits: self.limits,
        })
    }
}

fn evaluate(
    polynomial: &[Q],
    argument: i128,
) -> Q {
    let x = BigInt::from(argument);
    polynomial
        .iter()
        .rev()
        .fold(Q::zero(), |value, c| value * &x + c)
}

impl Branch {
    /// The differential operator used to continue the selected branch.
    #[must_use]
    pub const fn operator(&self) -> &Operator {
        &self.operator
    }

    /// Newton lifting from precision m to at most 2m. If h is correct mod
    /// x^m, its correction z satisfies `P_y(x,h) z = -P(x,h) mod x^(2m)`.
    /// Thus z has no terms below x^m and the triangular division appends
    /// coefficients directly to h. Only O(m) temporary coefficients are live.
    pub(super) fn lift(
        polynomial: &[Poly],
        origin: &Q,
        terms: usize,
    ) -> Result<Vec<Q>, Error> {
        if terms == 0 {
            return Ok(vec![]);
        }
        let mut h = vec![origin.clone()];
        while h.len() < terms {
            let m = h.len();
            let end = m.saturating_mul(2).min(terms);
            let mut value = vec![];
            let mut slope = vec![];
            for coefficient in polynomial.iter().rev() {
                checkpoint()?;
                slope = series_mul(&slope, &h, end - m);
                for (partial, v) in slope.iter_mut().zip(&value) {
                    *partial += v;
                }
                value = series_mul(&value, &h, end);
                for (v, c) in value.iter_mut().zip(coefficient) {
                    *v += c;
                }
            }
            if value[..m].iter().any(|c| !c.is_zero()) || slope[0].is_zero() {
                return Err(Error::InconsistentReduction);
            }
            for k in m..end {
                checkpoint()?;
                let mut correction = -&value[k];
                for j in 1..=k - m {
                    correction -= &slope[j] * &h[k - j];
                }
                h.push(correction / &slope[0]);
            }
        }
        Ok(h)
    }

    /// Compute the first `terms` rational Taylor coefficients, including the
    /// constant term. Newton lifting seeds every exceptional index where the
    /// leading recurrence coefficient vanishes. The remaining tail takes a
    /// linear number of recurrence steps for a fixed equation.
    ///
    /// # Errors
    /// Reports an excessive request, a broken exact recurrence or
    /// cancellation. A zero leading coefficient never selects a free value.
    pub fn series(
        &self,
        terms: usize,
    ) -> Result<Vec<Q>, Error> {
        checkpoint()?;
        if terms > self.limits.max_terms || terms > isize::MAX as usize / size_of::<Q>() {
            return Err(Error::TermLimit);
        }
        if terms == 0 {
            return Ok(vec![]);
        }
        let shifts = recurrence(&self.operator);
        let ((shift, leading), rest) = shifts.split_last().ok_or(Error::InconsistentReduction)?;
        // A recurrence may have a zero at a later index than its order.
        // Scan only the requested range when the global decision bound is
        // too expensive or lies beyond the desired prefix.
        let prefix = if let Some(need) = deciding_terms(&self.operator, &self.limits)
            && need <= terms
        {
            need.max(1)
        } else {
            let mut need = 1;
            for k in (1..terms).rev() {
                checkpoint()?;
                if evaluate(leading, k as i128 - i128::from(*shift)).is_zero() {
                    need = k + 1;
                    break;
                }
            }
            need
        };
        let mut result = Self::lift(&self.polynomial, &self.origin, prefix)?;
        for k in prefix..terms {
            checkpoint()?;
            let m = k as i128 - i128::from(*shift);
            let pivot = evaluate(leading, m);
            if pivot.is_zero() {
                return Err(Error::InconsistentReduction);
            }
            let mut sum = Q::zero();
            for (s, coefficient) in rest {
                let index = m + i128::from(*s);
                if let Ok(index) = usize::try_from(index) {
                    let prior = result.get(index).ok_or(Error::InconsistentReduction)?;
                    if !prior.is_zero() {
                        sum += evaluate(coefficient, m) * prior;
                    }
                }
            }
            result.push(-sum / pivot);
        }
        Ok(result)
    }

    /// Decide equality to a D-finite expression as germs at zero. The direct
    /// sum equation annihilates the difference. Its highest recurrence shift
    /// determines the exact finite prefix sufficient for an identity proof.
    ///
    /// # Errors
    /// Returns [`Error::ExpressionUnavailable`] for an invalid expression or
    /// unavailable decision bound. Other errors signal size limits, failed
    /// exact arithmetic or cancellation.
    pub fn equals(
        &self,
        expression: &Expr,
    ) -> Result<bool, Error> {
        checkpoint()?;
        let other = annihilator(expression, &self.limits).ok_or(Error::ExpressionUnavailable)?;
        validate_operator(&other, &self.limits)?;
        let difference = sum_operator(&self.operator, &other, &self.limits)
            .ok_or(Error::ExpressionUnavailable)?;
        let terms =
            deciding_terms(&difference, &self.limits).ok_or(Error::ExpressionUnavailable)?;
        let selected = self.series(terms)?;
        let comparison = expression
            .series(terms)
            .ok_or(Error::ExpressionUnavailable)?;
        Ok(selected == comparison)
    }
}
