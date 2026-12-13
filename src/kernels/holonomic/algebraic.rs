//! Exact differential equations on implicit plane curves.
//!
//! Write `P(x,y) = sum_i p_i(x) y^i` as a slice of [`Poly`] in increasing
//! powers of y. [`Curve::new`] removes vertical content and repeated factors
//! over `K = Q(x)`. For the monic square-free part S the algebra
//! `A = K[y]/S` is a product of separable fields. In particular `S_y` is a
//! unit, so there is a unique extension of d/dx to A:
//!
//! ```text
//! v = -S_x * inverse(S_y) mod S
//! D(h) = h_x + v h_y mod S.
//! ```
//!
//! This single connection serves all branches, including curves with
//! ramification at the origin. It also pulls a scalar differential equation
//! back through y without expanding its solutions. [`Section::annihilator`]
//! finds the first linear dependence of the exact jets. The resulting
//! [`Operator`] itself is a compact certificate. [`Section::verify`] replays
//! the differential action directly, without solving for the relation or
//! sampling a finite Taylor prefix.
//!
//! [`Curve::newton_chart`] exposes Newton–Puiseux edges at the origin.
//! [`NewtonEdge::rational_roots`] lists all nonzero rational choices with multiplicities.
//! A selected path of rational characteristic roots can describe a pole or
//! ramified branch. [`Curve::verify_puiseux`] checks its Laurent coefficients
//! against the transformed polynomial independently of the lifting algorithm.
//! [`Section::local_primitive`] integrates a rational differential along
//! that branch. [`Section::verify_local_primitive`] checks its principal
//! part, log residue and regular terms by clearing unit denominators.
//!
//! For the Catalan branch of `x y² - y + 1 = 0` the leading y coefficient
//! vanishes at the origin. Selecting a branch uses the primitive polynomial,
//! so a pole in its monic presentation does not obstruct the Taylor series.
//!
//! ```
//! use num_rational::BigRational;
//! use rssn::kernels::holonomic::Limits;
//! use rssn::kernels::holonomic::algebraic::Curve;
//! use rssn::kernels::holonomic::recurrence;
//!
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! let q = |v: i64| BigRational::from_integer(v.into());
//! let p = [vec![q(1)], vec![q(-1)], vec![q(0), q(1)]];
//! let curve = Curve::new(&p, &Limits::default())?;
//! let branch = curve.branch(&q(1))?;
//! assert!(curve.root().verify(branch.operator())?);
//! assert_eq!(branch.series(5)?, [1, 1, 2, 5, 14].map(q));
//! let shifts = recurrence(branch.operator());
//! assert!(!shifts.is_empty());
//! # Ok(())
//! # }
//! ```
//!
//! [`Limits::max_order`] bounds input y degrees, outer and resulting orders.
//! A pullback of order r on a degree d curve has dimension d r, but
//! elimination can stop earlier. [`Limits::max_degree`] bounds coefficient
//! degrees in inputs, stored rational coordinates, reduced pivot rows and
//! output. Temporary products and denominator clearing can exceed that
//! degree. [`Limits::max_terms`] bounds requested series lengths and the
//! number of Newton–Puiseux steps.
//! Arithmetic is exact and coefficient bit lengths are unrestricted. The
//! host's cooperative cancellation flag is polled during elimination,
//! quotient arithmetic and series generation.

mod branch;
mod newton;
mod primitive_series;
mod quotient;

use std::fmt;
use std::ops::ControlFlow;

use num_traits::Zero;

pub use branch::Branch;
pub use newton::NewtonChart;
pub use newton::NewtonEdge;
pub use newton::NewtonStep;
pub use newton::PuiseuxEnd;
pub use newton::PuiseuxSeries;
pub use newton::RationalRoot;
pub use newton::RootLimits;
pub use primitive_series::LocalPrimitive;
use quotient::Ring;
use quotient::one;
use quotient::read;
use quotient::validate_polys;

use super::DerivativeBasis;
use super::Limits;
use super::Operator;
use super::Poly;
use super::Q;
use super::RatFn;
use super::primitive;

type Element = Vec<RatFn>;

/// A failed exact construction or replay.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    /// The input has no positive power of y.
    MissingVariable,
    /// A rational coefficient was constructed with an invalid or noncanonical denominator.
    InvalidRational,
    /// A denominator vanishes identically on at least one component.
    NonUnit,
    /// Local Laurent integration requires a rational observable on the curve.
    NonAlgebraicSection,
    /// The operator has no nonzero leading polynomial.
    InvalidOperator,
    /// The requested value does not solve the primitive equation at zero.
    NotOnCurve,
    /// The origin is a multiple root in y for this value.
    SingularBranch,
    /// The proposed edge or nonzero rational root does not match the current polygon.
    InvalidNewtonStep,
    /// The residual variable cannot vanish identically on this chart.
    NotExactTail,
    /// A ramification index or transformed exponent exceeds its integer representation.
    ExponentOverflow,
    /// The bit limit for characteristic-root enumeration was exceeded.
    CoefficientLimit,
    /// No admissible lifting prime was found up to the configured bound.
    PrimeLimit,
    /// Input degree in y or differential order exceeds the configured bound.
    OrderLimit,
    /// A coefficient exceeds the degree limit.
    DegreeLimit,
    /// The requested series or path length exceeds the configured or addressable bound.
    TermLimit,
    /// The expression has no available bounded D-finite representation or series.
    ExpressionUnavailable,
    /// A required exact quotient, differential or recurrence invariant failed.
    InconsistentReduction,
    /// The current computation was cancelled by the host.
    Cancelled,
}

impl fmt::Display for Error {
    fn fmt(
        &self,
        f: &mut fmt::Formatter<'_>,
    ) -> fmt::Result {
        f.write_str(match self {
            | Self::MissingVariable => "curve must have positive degree in y",
            | Self::InvalidRational => "noncanonical rational coefficient",
            | Self::NonUnit => "denominator has a common component with the curve",
            | Self::NonAlgebraicSection => "outer differential modules have no rational observable",
            | Self::InvalidOperator => "operator requires a nonzero leading polynomial",
            | Self::NotOnCurve => "value at zero does not lie on the primitive curve",
            | Self::SingularBranch => "multiple root at zero requires additional branch data",
            | Self::InvalidNewtonStep => "invalid Newton edge or nonzero characteristic root",
            | Self::NotExactTail => "residual zero is not an exact branch",
            | Self::ExponentOverflow => "Puiseux exponent or ramification index out of range",
            | Self::CoefficientLimit => "characteristic polynomial exceeds coefficient bit limit",
            | Self::PrimeLimit => "no suitable lifting prime within the configured range",
            | Self::OrderLimit => "y degree or differential order exceeds max_order",
            | Self::DegreeLimit => "coefficient degree exceeds max_degree",
            | Self::TermLimit => "series or path length exceeds max_terms or addressable range",
            | Self::ExpressionUnavailable => {
                "expression or decision bound unavailable within limits"
            },
            | Self::InconsistentReduction => "inconsistent exact differential reduction",
            | Self::Cancelled => "algebraic computation cancelled",
        })
    }
}

impl std::error::Error for Error {}

fn checkpoint() -> Result<(), Error> {
    crate::cancellation::checkpoint().map_err(|_| Error::Cancelled)
}

fn validate_operator(
    operator: &[Poly],
    limits: &Limits,
) -> Result<(), Error> {
    validate_polys(operator, limits)?;
    if operator.last().is_none_or(|p| p.iter().all(Zero::is_zero)) {
        return Err(Error::InvalidOperator);
    }
    Ok(())
}

/// The reduced quotient algebra and its implicit differential connection.
#[derive(Clone, Debug)]
pub struct Curve {
    limits: Limits,
    ring: Ring,
    modulus: Element,
    velocity: Element,
}

impl Curve {
    /// Build the generic fibre of a curve over Q(x). Reducible, nonmonic
    /// and repeated inputs are supported without factoring into irreducibles.
    ///
    /// # Errors
    /// Rejects constant equations, malformed coefficients, exhausted bounds
    /// or cancellation.
    pub fn new(
        equation: &[Poly],
        limits: &Limits,
    ) -> Result<Self, Error> {
        let ring = Ring {
            max_degree: limits.max_degree,
        };
        let (modulus, velocity) = ring.connection(read(equation, limits)?)?;
        Ok(Self {
            limits: *limits,
            ring,
            modulus,
            velocity,
        })
    }

    /// The number of distinct generic roots, counted over an algebraic closure.
    #[must_use]
    pub const fn degree(&self) -> usize {
        self.modulus.len() - 1
    }

    /// The residue class of y, representing all generic roots simultaneously.
    #[must_use]
    pub fn root(&self) -> Section<'_> {
        let initial = if self.degree() == 1 {
            vec![self.modulus[0].neg()]
        } else {
            vec![RatFn::zero(), one()]
        };
        Section {
            curve: self,
            initial,
            feedback: vec![],
        }
    }

    /// A rational function of x and y, with the same coefficient layout as
    /// the defining equation. For polynomials use denominator `[vec![1]]`
    /// with the integer converted to a rational.
    ///
    /// # Errors
    /// Returns [`Error::NonUnit`] if the denominator vanishes identically on
    /// any component. Also reports malformed input, size limits or cancellation.
    pub fn rational(
        &self,
        numerator: &[Poly],
        denominator: &[Poly],
    ) -> Result<Section<'_>, Error> {
        let numerator = self
            .ring
            .reduce(read(numerator, &self.limits)?, &self.modulus)?;
        let inverse = self
            .ring
            .inverse(&self.modulus, read(denominator, &self.limits)?)?;
        let initial = self.ring.product(&numerator, &inverse, &self.modulus)?;
        Ok(Section {
            curve: self,
            initial,
            feedback: vec![],
        })
    }

    /// Pull back `sum_j a_j(t) F^(j)(t) = 0` along `t = y(x)`.
    ///
    /// The coefficient polynomials are in t, lowest power first. For example
    /// `[-1, 1]` as constant polynomials gives the section exp(y). With
    /// `r = order(outer)`, the basis over the quotient is `F, ..., F^(r-1)`.
    /// Its connection has subdiagonal v and last column `-v a_j(y)/a_r(y)`.
    ///
    /// # Errors
    /// A leading coefficient that is a zero divisor on the curve returns
    /// [`Error::NonUnit`]. Also rejects malformed operators, exceeded bounds
    /// and cancellation.
    pub fn pullback(
        &self,
        outer: &[Poly],
    ) -> Result<Section<'_>, Error> {
        validate_operator(outer, &self.limits)?;
        let (lead, lower) = outer.split_last().ok_or(Error::InvalidOperator)?;
        let evaluate = |p: &Poly| {
            let coefficients = p.iter().cloned().map(RatFn::constant).collect();
            self.ring
                .reduce(quotient::trim(coefficients), &self.modulus)
        };
        let inverse = self.ring.inverse(&self.modulus, evaluate(lead)?)?;
        if lower.is_empty() {
            return Ok(Section {
                curve: self,
                initial: vec![],
                feedback: vec![],
            });
        }
        let negative_velocity: Element = self.velocity.iter().map(RatFn::neg).collect();
        let scale = self
            .ring
            .product(&negative_velocity, &inverse, &self.modulus)?;
        let mut feedback = Vec::with_capacity(lower.len());
        for p in lower {
            feedback.push(self.ring.product(&evaluate(p)?, &scale, &self.modulus)?);
        }
        Ok(Section {
            curve: self,
            initial: vec![one()],
            feedback,
        })
    }
}

/// A cyclic vector in the differential module of a [`Curve`].
/// No analytic branch or initial values are needed for elimination.
#[derive(Debug)]
pub struct Section<'a> {
    curve: &'a Curve,
    initial: Element,
    feedback: Vec<Element>,
}

impl Section<'_> {
    fn start(&self) -> Result<Element, Error> {
        let dimension = self
            .curve
            .degree()
            .checked_mul(self.feedback.len().max(1))
            .ok_or(Error::OrderLimit)?;
        let mut jet = self.initial.clone();
        jet.resize_with(dimension, RatFn::zero);
        Ok(jet)
    }

    // Coordinates are flattened by outer derivative, then by power of y.
    // The last block contributes to every block via the outer equation.
    fn next(
        &self,
        jet: &[RatFn],
    ) -> Result<Element, Error> {
        let Curve {
            ring,
            modulus,
            velocity,
            ..
        } = self.curve;
        let d = self.curve.degree();
        let top = &jet[jet.len() - d..];
        let mut out = Vec::with_capacity(jet.len());
        for (i, block) in jet.chunks_exact(d).enumerate() {
            checkpoint()?;
            let mut derivative = ring.derivative(block, modulus, velocity)?;
            if i > 0 {
                let previous = &jet[(i - 1) * d..i * d];
                derivative = ring.add(derivative, &ring.product(previous, velocity, modulus)?)?;
            }
            if let Some(column) = self.feedback.get(i) {
                derivative = ring.add(derivative, &ring.product(top, column, modulus)?)?;
            }
            out.extend(derivative);
            out.resize_with((i + 1) * d, RatFn::zero);
        }
        Ok(out)
    }

    /// Find a primitive polynomial differential equation of least order in
    /// this module. A particular branch or outer solution can admit a lower
    /// order equation.
    ///
    /// # Errors
    /// Reports exhausted degree/order bounds or cancellation.
    pub fn annihilator(&self) -> Result<Operator, Error> {
        let limits = &self.curve.limits;
        let mut jet = self.start()?;
        let bound = limits.max_order.min(jet.len());
        let mut basis = DerivativeBasis::default();
        for order in 0..=bound {
            checkpoint()?;
            if let ControlFlow::Break(relation) = basis
                .insert(&jet, limits.max_degree)
                .ok_or(Error::DegreeLimit)?
            {
                let operator = primitive(&relation);
                validate_operator(&operator, limits)?;
                return Ok(operator);
            }
            if order == bound {
                break;
            }
            jet = self.next(&jet)?;
        }
        if bound == jet.len() {
            Err(Error::InconsistentReduction)
        } else {
            Err(Error::OrderLimit)
        }
    }

    /// Verify a candidate by computing `sum_i p_i D^i(initial)` exactly in
    /// the quotient module. This accepts nonminimal annihilators as well.
    /// A nonzero residual disproves the module identity, which can still
    /// hold on just one component or for special initial values.
    ///
    /// # Errors
    /// Reports malformed or zero operators, size limits and cancellation
    /// separately from a computed nonzero residual.
    pub fn verify(
        &self,
        operator: &[Poly],
    ) -> Result<bool, Error> {
        validate_operator(operator, &self.curve.limits)?;
        let mut jet = self.start()?;
        let mut residual = vec![RatFn::zero(); jet.len()];
        for (i, polynomial) in operator.iter().enumerate() {
            checkpoint()?;
            let weight = RatFn::poly(polynomial.clone());
            if !weight.is_zero() {
                for (entry, coordinate) in residual.iter_mut().zip(&jet) {
                    if !coordinate.is_zero() {
                        *entry = entry.add(&coordinate.mul(&weight));
                    }
                }
            }
            if i + 1 < operator.len() {
                jet = self.next(&jet)?;
            }
        }
        Ok(residual.iter().all(RatFn::is_zero))
    }
}
