//! Newton polygons in coordinates (power of y, valuation in x).
//!
//! A compact lower edge with slope -p/q exposes all terms of least weight
//! w = min(q i + p j). For a nonzero root c of their characteristic
//! polynomial, pass from F to
//!
//! ```text
//! G(t,z) = t^(-w) F(t^q, t^p (c+z)).
//! ```
//!
//! Every exponent in G is nonnegative, even for p < 0. Since G(0,0)=0,
//! all further changes must have strictly positive valuation in t. A
//! simple root of G(0,z) at zero determines the remaining germ uniquely.
//! An identically zero residual can instead be selected explicitly at a
//! crossing. No factorization or approximation of characteristic roots
//! participates in the choice of branch.

mod expansion;
mod roots;

use num_integer::Integer;
use num_traits::One;
use num_traits::Zero;

pub use expansion::PuiseuxEnd;
pub use expansion::PuiseuxSeries;
pub use roots::RationalRoot;
pub use roots::RootLimits;

use super::super::trim;
use super::Curve;
use super::Error;
use super::Limits;
use super::Poly;
use super::Q;
use super::checkpoint;
use super::primitive;
use super::quotient::validate;
use super::quotient::validate_polys;

/// One compact edge of the current lower Newton polygon. The exponent in
/// the current parameter is `numerator / denominator` in lowest terms.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NewtonEdge {
    /// Signed numerator p. A negative value represents a pole.
    pub numerator: i128,
    /// Positive denominator q of this local step.
    pub denominator: usize,
    /// Common weight w of the exposed terms.
    pub weight: i128,
    /// Coefficients of `sum_{q i + p j = w} a_ij Z^j` in increasing j.
    /// A zero root does not represent a nonzero leading term on this edge.
    pub characteristic: Poly,
}

/// A recorded Newton substitution. All edge data are checked on replay.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NewtonStep {
    /// Edge in the preceding chart.
    pub edge: NewtonEdge,
    /// Chosen nonzero rational root of the characteristic polynomial.
    pub coefficient: Q,
}

/// An exact chart over `x = t^e`. Initially t = x and the unknown is y.
///
/// After k choices the unknown is z with z(0)=0, where
/// `y = sum_i c_i t^b_i + t^b_k z`. For step `i` with local exponent
/// `p_i / q_i`, the increment `b_i - b_(i-1)` equals `p_i` times the
/// product of the subsequent denominators. The prefix is assembled in
/// one pass when requested, leaving earlier steps untouched on refinement.
///
/// For `(y-x)^2 = x^3 (1+x)` the first root is double and the next
/// edge separates the two branches. Selecting +1 twice gives
/// `y = t² + t³ + t⁵/2 + O(t⁷)` with `x = t²`.
///
/// ```
/// use num_rational::BigRational;
/// use rssn::kernels::holonomic::Limits;
/// use rssn::kernels::holonomic::algebraic::Curve;
/// use rssn::kernels::holonomic::algebraic::PuiseuxEnd;
/// use rssn::kernels::holonomic::algebraic::RootLimits;
///
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
/// let q = |v: i64| BigRational::from_integer(v.into());
/// let p = [
///     vec![q(0), q(0), q(1), q(-1), q(-1)],
///     vec![q(0), q(-2)],
///     vec![q(1)],
/// ];
/// let curve = Curve::new(&p, &Limits::default())?;
/// let mut chart = curve.newton_chart()?;
/// let first = chart.edges()?;
/// let roots = first[0].rational_roots(&RootLimits::default())?;
/// assert_eq!(roots[0].multiplicity, 2);
/// chart.refine(&first[0], &roots[0].coefficient)?;
/// let second = chart.edges()?;
/// chart.refine(&second[0], &q(1))?;
/// let series = chart.series(5, PuiseuxEnd::SimpleRoot)?;
/// assert_eq!((series.ramification, series.first), (2, 2));
/// assert_eq!(
///     series.coefficients,
///     vec![q(1), q(1), q(0), q(1) / q(2), q(0)]
/// );
/// assert!(curve.verify_puiseux(&series)?);
/// # Ok(())
/// # }
/// ```
#[derive(Clone, Debug)]
pub struct NewtonChart {
    polynomial: Vec<Poly>,
    limits: Limits,
    path: Vec<NewtonStep>,
    ramification: usize,
}

impl Curve {
    /// Start a Newton–Puiseux expansion at x = 0 on the primitive,
    /// square-free equation. Each step is selected by the caller.
    ///
    /// # Errors
    /// Reports cancellation or exhausted coefficient bounds.
    pub fn newton_chart(&self) -> Result<NewtonChart, Error> {
        checkpoint()?;
        let polynomial = primitive(&self.modulus);
        validate_polys(&polynomial, &self.limits)?;
        Ok(NewtonChart {
            polynomial,
            limits: self.limits,
            path: vec![],
            ramification: 1,
        })
    }
}

/// The weights involve products of indices of allocated polynomial vectors.
/// Each index is bounded by `isize::MAX`. On 32/64-bit systems the signed
/// sum or difference of two such products fits i128.
const fn weight(
    i: usize,
    j: usize,
    p: i128,
    q: usize,
) -> i128 {
    i as i128 * q as i128 + j as i128 * p
}

fn lower_hull(polynomial: &[Poly]) -> Vec<(usize, usize)> {
    let mut hull: Vec<(usize, usize)> = vec![];
    for (j, coefficient) in polynomial.iter().enumerate() {
        let Some(i) = coefficient.iter().position(|c| !c.is_zero()) else {
            continue;
        };
        while hull.len() >= 2 {
            let (a, u) = hull[hull.len() - 2];
            let (b, v) = hull[hull.len() - 1];
            let turn = (b - a) as i128 * (i as i128 - v as i128)
                - (j - b) as i128 * (v as i128 - u as i128);
            if turn > 0 {
                break;
            }
            hull.pop();
        }
        hull.push((j, i));
    }
    hull
}

impl NewtonChart {
    /// Compact lower edges ordered by increasing y degree. After the first
    /// step only positive exponents can refine this branch. A resolved
    /// nonempty path has no further choices.
    ///
    /// # Errors
    /// Reports host cancellation or an unrepresentable edge denominator.
    pub fn edges(&self) -> Result<Vec<NewtonEdge>, Error> {
        checkpoint()?;
        let mut edges = vec![];
        if !self.path.is_empty() && self.is_simple() {
            return Ok(edges);
        }
        let hull = lower_hull(&self.polynomial);
        for pair in hull.windows(2) {
            let (a, u) = pair[0];
            let (b, v) = pair[1];
            let delta = u as i128 - v as i128;
            if !self.path.is_empty() && delta <= 0 {
                continue;
            }
            let width = (b - a) as i128;
            let common = delta.gcd(&width);
            let numerator = delta / common;
            let denominator =
                usize::try_from(width / common).map_err(|_| Error::ExponentOverflow)?;
            let w = weight(u, a, numerator, denominator);
            let mut characteristic = vec![Q::zero(); b + 1];
            for j in a..=b {
                let coefficient = &self.polynomial[j];
                if let Some(i) = coefficient.iter().position(|c| !c.is_zero())
                    && weight(i, j, numerator, denominator) == w
                {
                    characteristic[j] = coefficient[i].clone();
                }
            }
            edges.push(NewtonEdge {
                numerator,
                denominator,
                weight: w,
                characteristic,
            });
        }
        Ok(edges)
    }

    /// Whether the residual variable has a simple root at zero.
    #[must_use]
    pub fn is_simple(&self) -> bool {
        self.polynomial[0].first().is_none_or(Zero::is_zero)
            && self.polynomial[1].first().is_some_and(|c| !c.is_zero())
    }

    /// Whether setting the residual variable identically to zero solves
    /// this chart, including a possible intersection with another branch.
    #[must_use]
    pub fn has_zero_tail(&self) -> bool {
        self.polynomial[0].is_empty()
    }

    /// The verified substitutions from the initial chart.
    #[must_use]
    pub const fn path(&self) -> &[NewtonStep] {
        self.path.as_slice()
    }

    /// Select a nonzero rational root on a current edge. On failure the
    /// chart is unchanged. The number of steps is bounded by `max_terms`
    /// and transformed polynomial degrees by `max_degree`.
    ///
    /// # Errors
    /// Rejects an inadmissible edge, a zero or incorrect root, malformed
    /// rationals, size limits, integer overflow and cancellation.
    pub fn refine(
        &mut self,
        edge: &NewtonEdge,
        coefficient: &Q,
    ) -> Result<(), Error> {
        if self.path.len() >= self.limits.max_terms {
            return Err(Error::TermLimit);
        }
        validate(coefficient)?;
        if edge.characteristic.len().saturating_sub(1) > self.limits.max_order {
            return Err(Error::OrderLimit);
        }
        edge.characteristic.iter().try_for_each(validate)?;
        if coefficient.is_zero() || !self.edges()?.contains(edge) {
            return Err(Error::InvalidNewtonStep);
        }
        let value = edge
            .characteristic
            .iter()
            .rev()
            .fold(Q::zero(), |acc, c| acc * coefficient + c);
        if !value.is_zero() {
            return Err(Error::InvalidNewtonStep);
        }

        let q = edge.denominator;
        let ramification = self
            .ramification
            .checked_mul(q)
            .ok_or(Error::ExponentOverflow)?;
        let polynomial = self.transform(edge, coefficient)?;
        self.polynomial = polynomial;
        self.ramification = ramification;
        self.path.push(NewtonStep {
            edge: edge.clone(),
            coefficient: coefficient.clone(),
        });
        Ok(())
    }

    fn transform(
        &self,
        edge: &NewtonEdge,
        c: &Q,
    ) -> Result<Vec<Poly>, Error> {
        let mut out = vec![vec![]; self.polynomial.len()];
        // binomial stores the coefficients of (c+z)^j.
        let mut binomial = vec![Q::one()];
        for (j, polynomial) in self.polynomial.iter().enumerate() {
            checkpoint()?;
            for (i, coefficient) in polynomial.iter().enumerate() {
                if coefficient.is_zero() {
                    continue;
                }
                let exponent = weight(i, j, edge.numerator, edge.denominator)
                    .checked_sub(edge.weight)
                    .ok_or(Error::ExponentOverflow)?;
                let k = usize::try_from(exponent).map_err(|_| Error::ExponentOverflow)?;
                if k > self.limits.max_degree || k >= isize::MAX as usize / size_of::<Q>() {
                    return Err(Error::DegreeLimit);
                }
                for (target, factor) in out.iter_mut().zip(&binomial) {
                    if target.len() <= k {
                        target.resize_with(k + 1, Q::zero);
                    }
                    target[k] += factor * coefficient;
                }
            }
            binomial.push(Q::zero());
            for k in (1..binomial.len()).rev() {
                binomial[k] = &binomial[k - 1] + &binomial[k] * c;
            }
            binomial[0] *= c;
        }
        let out: Vec<_> = out.into_iter().map(trim).collect();
        if out[0].first().is_some_and(|v| !v.is_zero()) {
            return Err(Error::InconsistentReduction);
        }
        Ok(out)
    }
}
