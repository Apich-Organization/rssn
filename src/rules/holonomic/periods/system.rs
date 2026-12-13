//! Simultaneous Gauss–Manin transport for all polynomial moments. Regular
//! endpoint values come first. The remaining rows are independent to
//! construct, and each has one local exact-differential witness.

use num_traits::ToPrimitive;
use num_traits::Zero;

use super::Contour;
use super::Error;
use super::Plan;
use super::Polynomial;
use super::RatFn;
use super::Step;
use super::Traces;
use super::algebra::scalar;
use super::checkpoint;
use super::par;

/// One coordinate of the column Y satisfying dY/dt = M Y.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Moment {
    /// Value of W at the initial endpoint.
    Start,
    /// Value of W at the final endpoint.
    End,
    /// Integral of x^k W dx.
    Power(usize),
}

/// A rational first-order system. Dependent functions may be retained
/// (for example if the contour has extra symmetries).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct System {
    /// Names and ordering of the rows and columns.
    pub basis: Vec<Moment>,
    /// Square matrix M over Q(t), in row order.
    pub matrix: Vec<Vec<RatFn>>,
    /// For each moment, S such that the derivative integrand differs
    /// from its integral coordinates by ∂x(S W). Empty at endpoint rows.
    pub primitives: Vec<Polynomial>,
}

/// A linear observable of a [`System`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Projection {
    /// Row multiplying Y to give the integral of the amplitude times W.
    pub coordinates: Vec<RatFn>,
    /// Exact x-derivative witness for this projection.
    pub primitive: Polynomial,
}

impl Plan {
    /// Include the one possible extra indicial degree. If that degree
    /// exists but lies outside the budget, do not claim a complete system.
    fn powers(&self) -> Result<Vec<usize>, Error> {
        let b = &self.weight.denominator;
        let width = b.len().saturating_sub(1).max(self.weight.dx.len());
        let Some(shift) = width.checked_sub(1) else {
            return Ok(Vec::new());
        };
        let mut powers: Vec<_> = (0..shift).collect();
        if b.len().saturating_sub(1) == width {
            let leading = self
                .infinity
                .get(shift)
                .map_or_else(RatFn::zero, RatFn::neg);
            let root = self
                .ring
                .quotient(&leading, b.last().ok_or(Error::Inconsistent)?)?;
            let exceptional = match root.num.as_slice() {
                | [] => Some(0),
                | [v] if root.den.len() == 1
                    && v.is_integer()
                    && v >= &num_rational::BigRational::zero() =>
                {
                    Some(v.to_integer().to_usize().ok_or(Error::Degree)?)
                },
                | _ => None,
            };
            if let Some(m) = exceptional {
                let degree = shift
                    .checked_add(m)
                    .filter(|n| *n <= self.ring.0.max_x_degree)
                    .ok_or(Error::Degree)?;
                powers.push(degree);
            }
        }
        Ok(powers)
    }

    fn coordinates(
        &self,
        contour: &Contour,
        powers: &[usize],
        input: &[RatFn],
        derivative: bool,
    ) -> Result<Projection, Error> {
        let previous = derivative.then(|| {
            Step {
                remainder: input.to_vec(),
                primitive: Vec::new(),
            }
        });
        let step = if derivative {
            self.advance(input)?
        } else {
            self.reduce(input.to_vec(), Vec::new())?
        };
        if !self.local_identity(input, previous.as_ref(), &step)? {
            return Err(Error::Inconsistent);
        }
        let mut coordinates =
            Traces::new(self, contour)?.advance(self.ring, previous.as_ref(), &step)?;
        if step
            .remainder
            .iter()
            .enumerate()
            .any(|(i, c)| !c.is_zero() && powers.binary_search(&i).is_err())
        {
            return Err(Error::Inconsistent);
        }
        coordinates.extend(
            powers
                .iter()
                .map(|&i| step.remainder.get(i).cloned().unwrap_or_else(RatFn::zero)),
        );
        Ok(Projection {
            coordinates,
            primitive: step.primitive,
        })
    }

    /// Construct the full moment system, including boundary values.
    /// Independent power rows are computed in parallel in a fixed order.
    ///
    /// # Errors
    /// Returns an error for unsupported endpoints, failed local identities,
    /// cancellation or exhausted limits. The dimension must fit `max_order`.
    pub fn system(
        &self,
        contour: &Contour,
    ) -> Result<System, Error> {
        checkpoint()?;
        let powers = self.powers()?;
        let endpoints = Traces::new(self, contour)?.rates();
        let size = powers
            .len()
            .checked_add(endpoints.len())
            .ok_or(Error::Order)?;
        if size > self.ring.0.max_order {
            return Err(Error::Order);
        }
        let mut basis = Vec::with_capacity(size);
        let mut matrix = Vec::with_capacity(size);
        let mut primitives = Vec::with_capacity(size);
        for (i, (kind, rate)) in endpoints.into_iter().enumerate() {
            let mut row = vec![RatFn::zero(); size];
            *row.get_mut(i).ok_or(Error::Inconsistent)? = rate;
            basis.push(kind);
            matrix.push(row);
            primitives.push(Vec::new());
        }
        let rows = par::try_map_indexed(powers.len(), 2, |index| {
            let degree = *powers.get(index).ok_or(Error::Inconsistent)?;
            let mut monomial = vec![RatFn::zero(); degree];
            monomial.push(scalar(1));
            self.coordinates(contour, &powers, &monomial, true)
        })?;
        for (degree, row) in powers.into_iter().zip(rows) {
            basis.push(Moment::Power(degree));
            matrix.push(row.coordinates);
            primitives.push(row.primitive);
        }
        Ok(System {
            basis,
            matrix,
            primitives,
        })
    }

    /// Express one integral in the basis used by [`Self::system`] for the
    /// same contour. No scalar annihilator search or matrix construction.
    ///
    /// # Errors
    /// Returns an error on invalid data, unsupported endpoints, failed local
    /// identities, exhausted limits or cancellation.
    pub fn project(
        &self,
        amplitude: &[RatFn],
        contour: &Contour,
    ) -> Result<Projection, Error> {
        self.coordinates(
            contour,
            &self.powers()?,
            &self.ring.input(amplitude)?,
            false,
        )
    }
}
