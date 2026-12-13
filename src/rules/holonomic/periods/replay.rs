//! Check a proof without running the reduction at infinity, differentiating
//! through the lift, or trusting an elimination pivot. Clear the common
//! denominator B and check both partial derivatives directly.

use num_traits::Zero;

use super::Certificate;
use super::Contour;
use super::Error;
use super::Plan;
use super::Polynomial;
use super::RatFn;
use super::Step;
use super::Traces;
use super::algebra::scalar;
use super::checkpoint;

impl Plan {
    pub(super) fn local_identity(
        &self,
        input: &[RatFn],
        previous: Option<&Step>,
        step: &Step,
    ) -> Result<bool, Error> {
        let ring = self.ring;
        let w = &self.weight;
        let mut lhs = if let Some(prev) = previous {
            let mut value = ring.mul(&w.denominator, &ring.dt(&prev.remainder)?)?;
            ring.axpy(
                &mut value,
                &scalar(1),
                0,
                &ring.mul(&w.dt, &prev.remainder)?,
            )?;
            value
        } else {
            ring.mul(&w.denominator, input)?
        };
        let minus_one = scalar(1).neg();
        for (p, q) in [
            (&w.denominator, &step.remainder),
            (&w.denominator, &ring.dx(&step.primitive)?),
            (&w.dx, &step.primitive),
        ] {
            ring.axpy(&mut lhs, &minus_one, 0, &ring.mul(p, q)?)?;
        }
        Ok(lhs.is_empty())
    }

    /// Check the local differential identities, vanishing endpoint fluxes
    /// at singular ends, and the final dependence including all regular
    /// boundary terms. A true result proves the equation under the contour
    /// hypotheses. It makes no claim of minimality.
    ///
    /// # Errors
    /// Returns an error for invalid arithmetic, unsupported endpoints,
    /// cancellation or exhausted limits. A well-formed false identity
    /// returns `Ok(false)`.
    pub fn verify(
        &self,
        amplitude: &[RatFn],
        contour: &Contour,
        proof: &Certificate,
    ) -> Result<bool, Error> {
        let ring = self.ring;
        let input = ring.input(amplitude)?;
        if proof.steps.len() != proof.operator.len()
            || proof.operator.last().is_none_or(Vec::is_empty)
        {
            return Ok(false);
        }
        if proof.steps.len().saturating_sub(1) > ring.0.max_order {
            return Err(Error::Order);
        }
        let mut traces = Traces::new(self, contour)?;
        let mut previous = None;
        let mut total = Polynomial::new();
        let mut boundary = Polynomial::new();
        for (coefficient, step) in proof.operator.iter().zip(&proof.steps) {
            checkpoint()?;
            ring.check_coefficients(coefficient)?;
            // A raw Ratio can compare equal to a reduced value without
            // sharing its representation. Only normalized values may reach
            // the integer polynomial fast path or the next jet.
            let step = Step {
                primitive: ring.input(&step.primitive)?,
                remainder: ring.input(&step.remainder)?,
            };
            if coefficient.last().is_some_and(Zero::is_zero)
                || !self.local_identity(&input, previous.as_ref(), &step)?
            {
                return Ok(false);
            }
            let p = ring.read(&RatFn::poly(coefficient.clone()))?;
            ring.axpy(&mut total, &p, 0, &step.remainder)?;
            let endpoints = traces.advance(ring, previous.as_ref(), &step)?;
            if boundary.len() < endpoints.len() {
                boundary.resize_with(endpoints.len(), RatFn::zero);
            }
            for (dest, trace) in boundary.iter_mut().zip(endpoints) {
                *dest = ring.plus(dest, &ring.times(&p, &trace)?)?;
            }
            previous = Some(step);
        }
        Ok(total.is_empty() && boundary.iter().all(RatFn::is_zero))
    }
}
