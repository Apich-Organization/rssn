//! Picard–Fuchs equations for integrals of hyperexponential densities.
//!
//! Work over `K = Q(t)`. For a weight W with logarithmic derivatives
//! (A/B, T/B), solve A U = T mod B in `K[x]`. The horizontal lift gives
//!
//! ```text
//! ∂t(R W) = (R_t - U R_x + ((T - A U)/B - U_x) R) W + ∂x(U R W).
//! ```
//!
//! Polynomial reduction at infinity, augmented with endpoint values, keeps
//! all derivatives in a finite-dimensional space. Every generated operator
//! comes with a local, replayable differential certificate. The identities
//! apply on a regular parameter patch with a consistent weight branch and
//! no singularities crossing the contour. The caller chooses this patch.
//!
//! See `docs/PERIODS.md` for the analytic hypotheses and worked examples.

#![allow(
    clippy::single_call_fn,
    reason = "separate lift construction, endpoint analysis, search and replay into independently auditable steps"
)]

mod algebra;
mod boundary;
mod euler;
mod reduction;
mod replay;
mod syntax;
mod system;

pub use euler::EulerSeries;
pub use syntax::Integrand;
pub use system::Moment;
pub use system::Projection;
pub use system::System;

use num_rational::BigRational;

use crate::kernels::holonomic::Operator;
use crate::kernels::holonomic::RatFn;
use crate::kernels::par;

use self::algebra::Ring;
use self::boundary::Traces;
use self::reduction::Basis;

/// A polynomial in x in ascending powers, with rational functions of t as coefficients.
/// The zero polynomial is empty. Use [`RatFn::poly`] for coefficients in `Q[t]`.
pub type Polynomial = Vec<RatFn>;

/// A rank-one rational connection defining W up to a constant multiplier.
/// `∂x W = (dx / denominator) W` and `∂t W = (dt / denominator) W`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Weight {
    /// Nonzero common denominator B.
    pub denominator: Polynomial,
    /// Numerator A of the logarithmic x derivative.
    pub dx: Polynomial,
    /// Numerator T of the logarithmic parameter derivative.
    pub dt: Polynomial,
}

/// How exact x differentials contribute to the integral.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Contour {
    /// A locally transported cycle closed on the chosen sheet of W.
    Cycle,
    /// A path between rational functions of t, with regular endpoints or
    /// integrable simple logarithmic poles of the weight connection.
    Path {
        /// Initial x coordinate.
        from: RatFn,
        /// Final x coordinate.
        to: RatFn,
    },
}

/// Explicit resource limits. Intermediate polynomials also obey these bounds.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Limits {
    /// Maximum requested series length.
    pub max_terms: usize,
    /// Maximum operator order.
    pub max_order: usize,
    /// Maximum x degree in the polynomial arithmetic.
    pub max_x_degree: usize,
    /// Maximum t degree of normalized numerators and denominators.
    pub max_t_degree: usize,
    /// Maximum bit length of scalars and cleared common denominators.
    pub max_bits: u64,
}

impl Default for Limits {
    fn default() -> Self {
        Self {
            max_terms: 8_000,
            max_order: 32,
            max_x_degree: 512,
            max_t_degree: 512,
            max_bits: 16_384,
        }
    }
}

/// A failed search makes no assertion about the existence of an ODE.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    /// The graph term is outside the factor grammar.
    Syntax,
    /// An input fraction or the connection has a zero denominator.
    ZeroDenominator,
    /// The two partial logarithmic derivatives are incompatible.
    NotFlat,
    /// Polynomial transport is obstructed at a finite place.
    NoLift,
    /// A pole is not in the endpoint class handled here.
    Endpoint,
    /// No normalized beta density at the expansion point.
    Origin,
    /// The requested series exceeds the output limit.
    Terms,
    /// The order bound was exhausted.
    Order,
    /// Arithmetic would exceed the supplied degree bounds.
    Degree,
    /// A coefficient exceeds the supplied bit limit.
    Bits,
    /// A checked algebraic invariant failed.
    Inconsistent,
    /// The host cancelled the computation.
    Cancelled,
}

/// Local reduction of the input (index 0) or derivative of the previous remainder.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Step {
    /// Polynomial R multiplying W after removing an exact x derivative.
    pub remainder: Polynomial,
    /// Polynomial S whose product with W is the removed primitive.
    pub primitive: Polynomial,
}

/// An equation for the chosen integral and a proof in the differential module.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Certificate {
    /// Ascending coefficients of the annihilator, suitable for
    /// [`crate::kernels::holonomic::recurrence`].
    pub operator: Operator,
    /// One local identity per coefficient, including derivative zero.
    pub steps: Vec<Step>,
}

/// Immutable, reusable transport data for one parameter family.
#[derive(Clone, Debug)]
pub struct Plan {
    ring: Ring,
    weight: Weight,
    lift: Polynomial,
    drift: Polynomial,
    infinity: Polynomial,
}


impl std::fmt::Display for Error {
    fn fmt(
        &self,
        f: &mut std::fmt::Formatter<'_>,
    ) -> std::fmt::Result {
        f.write_str(match self {
            | Self::Syntax => "expected a factored two-variable hyperexponential term",
            | Self::ZeroDenominator => "zero denominator in the period data",
            | Self::NotFlat => "the mixed derivatives of log W disagree",
            | Self::NoLift => "gcd(A, B) does not divide T over Q(t)[x]",
            | Self::Endpoint => {
                "endpoint requires a regular weight or an integrable simple logarithmic pole"
            },
            | Self::Origin => "Euler integral requires a regular beta origin",
            | Self::Terms => "period series length limit exceeded",
            | Self::Order => "independent period derivatives through the order limit",
            | Self::Degree => "period polynomial degree limit exceeded",
            | Self::Bits => "period coefficient bit limit exceeded",
            | Self::Inconsistent => "inconsistent exact quotient or differential identity",
            | Self::Cancelled => "period computation cancelled",
        })
    }
}

impl std::error::Error for Error {}

fn checkpoint() -> Result<(), Error> {
    crate::cancellation::checkpoint().map_err(|_| Error::Cancelled)
}

impl Weight {
    /// Logarithmic derivatives of `base(x,t)^exponent` on any regular branch.
    ///
    /// # Errors
    /// Returns an error for a zero base, invalid coefficients, exhausted limits
    /// or cancellation.
    pub fn power(
        base: &[RatFn],
        exponent: &BigRational,
        limits: Limits,
    ) -> Result<Self, Error> {
        let ring = Ring(limits);
        let denominator = ring.input(base)?;
        if denominator.is_empty() {
            return Err(Error::ZeroDenominator);
        }
        ring.check_coefficients(std::slice::from_ref(exponent))?;
        let exponent = ring.read(&RatFn::constant(exponent.clone()))?;
        Ok(Self {
            dx: ring.mul(std::slice::from_ref(&exponent), &ring.dx(&denominator)?)?,
            dt: ring.mul(&[exponent], &ring.dt(&denominator)?)?,
            denominator,
        })
    }

    /// Logarithmic derivatives of `exp(numerator/denominator)`.
    ///
    /// # Errors
    /// Returns an error for invalid coefficients, zero denominator, exhausted
    /// limits or cancellation.
    pub fn exponential(
        numerator: &[RatFn],
        denominator: &[RatFn],
        limits: Limits,
    ) -> Result<Self, Error> {
        let ring = Ring(limits);
        let n = ring.input(numerator)?;
        let d = ring.input(denominator)?;
        if d.is_empty() {
            return Err(Error::ZeroDenominator);
        }
        Ok(Self {
            denominator: ring.mul(&d, &d)?,
            dx: ring.sub(&ring.mul(&ring.dx(&n)?, &d)?, &ring.mul(&n, &ring.dx(&d)?)?)?,
            dt: ring.sub(&ring.mul(&ring.dt(&n)?, &d)?, &ring.mul(&n, &ring.dt(&d)?)?)?,
        })
    }

    /// Combine weights multiplicatively by adding their logarithmic derivatives.
    /// [`Plan::new`] removes common factors and checks flatness.
    ///
    /// # Errors
    /// Returns an error for invalid coefficients, zero denominators, exhausted
    /// limits or cancellation.
    pub fn product(
        &self,
        rhs: &Self,
        limits: Limits,
    ) -> Result<Self, Error> {
        let ring = Ring(limits);
        let a = ring.input(&self.denominator)?;
        let b = ring.input(&rhs.denominator)?;
        if a.is_empty() || b.is_empty() {
            return Err(Error::ZeroDenominator);
        }
        let combine = |x: &[RatFn], y: &[RatFn]| -> Result<Polynomial, Error> {
            let mut out = ring.mul(&ring.input(x)?, &b)?;
            ring.axpy(
                &mut out,
                &algebra::scalar(1),
                0,
                &ring.mul(&ring.input(y)?, &a)?,
            )?;
            Ok(out)
        };
        Ok(Self {
            denominator: ring.mul(&a, &b)?,
            dx: combine(&self.dx, &rhs.dx)?,
            dt: combine(&self.dt, &rhs.dt)?,
        })
    }
}

impl Plan {
    /// Find and replay a homogeneous ODE for the integral of `amplitude * W dx`.
    ///
    /// # Errors
    /// Returns an error on unsupported endpoints, invalid data, cancellation,
    /// exhausted resources or failed certificate replay.
    pub fn integrate(
        &self,
        amplitude: &[RatFn],
        contour: &Contour,
    ) -> Result<Certificate, Error> {
        let mut traces = Traces::new(self, contour)?;
        let mut basis = Basis::default();
        let mut steps = Vec::new();
        let mut step = self.reduce(self.ring.input(amplitude)?, Vec::new())?;
        loop {
            checkpoint()?;
            let mut vector = traces.advance(self.ring, steps.last(), &step)?;
            vector.extend_from_slice(&step.remainder);
            let dependency = basis.insert(self.ring, vector)?;
            steps.push(step);
            if let Some(operator) = dependency {
                let certificate = Certificate { operator, steps };
                if !self.verify(amplitude, contour, &certificate)? {
                    return Err(Error::Inconsistent);
                }
                return Ok(certificate);
            }
            if steps.len() > self.ring.0.max_order {
                return Err(Error::Order);
            }
            step = self.advance(&steps.last().ok_or(Error::Inconsistent)?.remainder)?;
        }
    }

    /// Compute independent moments in input order, sharing the horizontal
    /// lift. Each entry retains its own diagnostic on failure. The execution
    /// policy chooses serial or parallel evaluation.
    #[must_use]
    pub fn moments(
        &self,
        amplitudes: &[Polynomial],
        contour: &Contour,
    ) -> Vec<Result<Certificate, Error>> {
        par::map_slice(amplitudes, 2, |p| self.integrate(p, contour))
    }
}
