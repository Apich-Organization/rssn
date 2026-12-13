//! The boundary block of the relative differential module. A regular
//! endpoint carries a copy of W(e(t),t). At an integrable branch point the
//! flux must vanish before the singular weight is evaluated.

use super::BigRational;
use super::Contour;
use super::Error;
use super::Plan;
use super::Polynomial;
use super::RatFn;
use super::Ring;
use super::Step;
use super::algebra::scalar;

struct End {
    x: RatFn,
    velocity: RatFn,
    sign: RatFn,
    // None marks an integrable simple pole. No W(e,t) exists there in general.
    rate: Option<RatFn>,
    coefficient: RatFn,
}

impl End {
    fn new(
        plan: &Plan,
        point: &RatFn,
        sign: RatFn,
    ) -> Result<Self, Error> {
        let ring = plan.ring;
        let x = ring.read(point)?;
        let velocity = ring.checked(x.deriv())?;
        let w = &plan.weight;
        let b = ring.evaluate(&w.denominator, &x)?;
        let a = ring.evaluate(&w.dx, &x)?;
        let t = ring.evaluate(&w.dt, &x)?;
        let tangent = ring.plus(&t, &ring.times(&velocity, &a)?)?;
        let rate = if b.is_zero() {
            let bx = ring.evaluate(&ring.dx(&w.denominator)?, &x)?;
            if bx.is_zero() || a.is_zero() || !tangent.is_zero() {
                return Err(Error::Endpoint);
            }
            let exponent = ring.quotient(&a, &bx)?;
            let [alpha] = exponent.num.as_slice() else {
                return Err(Error::Endpoint);
            };
            if exponent.den.len() != 1 || alpha <= &-BigRational::from_integer(1.into()) {
                return Err(Error::Endpoint);
            }
            None
        } else {
            Some(ring.quotient(&tangent, &b)?)
        };
        Ok(Self {
            x,
            velocity,
            sign,
            rate,
            coefficient: RatFn::zero(),
        })
    }

    fn advance(
        &mut self,
        ring: Ring,
        previous: Option<&Step>,
        step: &Step,
    ) -> Result<(), Error> {
        let mut flux = ring.evaluate(&step.primitive, &self.x)?;
        if let Some(prev) = previous {
            let motion = ring.times(&self.velocity, &ring.evaluate(&prev.remainder, &self.x)?)?;
            flux = ring.plus(&flux, &motion)?;
        }
        if let Some(rate) = &self.rate {
            let transported = ring.plus(
                &ring.checked(self.coefficient.deriv())?,
                &ring.times(rate, &self.coefficient)?,
            )?;
            self.coefficient = ring.plus(&transported, &ring.times(&self.sign, &flux)?)?;
        } else if !flux.is_zero() {
            return Err(Error::Endpoint);
        }
        Ok(())
    }
}

pub(super) struct Traces(Vec<End>);

impl Traces {
    pub(super) fn rates(self) -> Vec<(super::Moment, RatFn)> {
        [super::Moment::Start, super::Moment::End]
            .into_iter()
            .zip(self.0)
            .filter_map(|(id, end)| end.rate.map(|rate| (id, rate)))
            .collect()
    }

    pub(super) fn new(
        plan: &Plan,
        contour: &Contour,
    ) -> Result<Self, Error> {
        Ok(match contour {
            | Contour::Cycle => Self(Vec::new()),
            | Contour::Path { from, to } => {
                Self(vec![
                    End::new(plan, from, scalar(1).neg())?,
                    End::new(plan, to, scalar(1))?,
                ])
            },
        })
    }

    pub(super) fn advance(
        &mut self,
        ring: Ring,
        previous: Option<&Step>,
        step: &Step,
    ) -> Result<Polynomial, Error> {
        for end in &mut self.0 {
            end.advance(ring, previous, step)?;
        }
        // Prefix fixed slots so changing remainder degrees never move them.
        Ok(self
            .0
            .iter()
            .filter(|end| end.rate.is_some())
            .map(|end| end.coefficient.clone())
            .collect())
    }
}
