//! Complete rational choices without factoring the constant or leading
//! integer coefficient. The modular search is a filter with a completeness
//! proof, not a heuristic for accepting roots.

use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::One;
use num_traits::Signed;
use num_traits::ToPrimitive;
use num_traits::Zero;

use super::super::super::p_deriv;
use super::super::super::p_divrem;
use super::super::super::p_gcd;
use super::Error;
use super::NewtonEdge;
use super::Q;
use super::checkpoint;
use super::validate;

/// Independent work bounds for [`NewtonEdge::rational_roots`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RootLimits {
    /// Maximum degree of the characteristic polynomial, including zero factors.
    pub max_degree: usize,
    /// Maximum bits of each input numerator and denominator, the common
    /// denominator and each cleared coefficient, before and after removing
    /// repeated factors.
    /// Polynomial gcd, modular lifting and exact verification can use
    /// larger temporary integers.
    pub max_bits: u64,
    /// Largest candidate prime. At most `max_prime * (max_prime + 1) / 2`
    /// residue evaluations are made over all candidate fields together.
    pub max_prime: u32,
}

impl Default for RootLimits {
    fn default() -> Self {
        Self {
            max_degree: 64,
            max_bits: 16_384,
            max_prime: 257,
        }
    }
}

/// A distinct nonzero rational leading coefficient on a Newton edge.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RationalRoot {
    /// Exact value to pass to [`super::NewtonChart::refine`].
    pub coefficient: Q,
    /// Multiplicity in the original characteristic polynomial.
    pub multiplicity: usize,
}

fn primitive_integer(
    p: &[Q],
    limits: &RootLimits,
) -> Result<Vec<BigInt>, Error> {
    let mut scale = BigInt::one();
    for c in p {
        scale = scale.lcm(c.denom());
        if scale.bits() > limits.max_bits {
            return Err(Error::CoefficientLimit);
        }
    }
    let mut content = BigInt::zero();
    let mut integer = Vec::with_capacity(p.len());
    for c in p {
        let term = c.numer() * (&scale / c.denom());
        if term.bits() > limits.max_bits {
            return Err(Error::CoefficientLimit);
        }
        content = content.gcd(&term);
        integer.push(term);
    }
    if content.is_zero() {
        return Err(Error::InconsistentReduction);
    }
    for c in &mut integer {
        *c /= &content;
    }
    Ok(integer)
}

fn square_free_integer(
    p: &[Q],
    limits: &RootLimits,
) -> Result<Vec<BigInt>, Error> {
    // Clear and bound denominators before the gcd so that individually
    // small, pairwise coprime input denominators cannot multiply unchecked.
    let p: Vec<_> = primitive_integer(p, limits)?
        .into_iter()
        .map(Q::from_integer)
        .collect();
    checkpoint()?;
    let gcd = p_gcd(&p, &p_deriv(&p));
    let (radical, remainder) = p_divrem(&p, &gcd);
    if !remainder.is_empty() || radical.len() < 2 {
        return Err(Error::InconsistentReduction);
    }
    primitive_integer(&radical, limits)
}

const fn prime(n: u32) -> bool {
    let mut d = 2;
    while d <= n / d {
        if n.is_multiple_of(d) {
            return false;
        }
        d += 1;
    }
    n >= 2
}

struct Residues {
    modulus: BigInt,
    roots: Vec<(u64, u64)>,
}

/// It suffices that the leading coefficient survives and all *linear*
/// roots in the residue field are simple. Repeated irreducible factors of
/// higher degree cannot hide a rational root in that field.
fn good_image(
    polynomial: &[BigInt],
    max_prime: u32,
) -> Result<Residues, Error> {
    'candidate: for p in 2..=max_prime {
        checkpoint()?;
        if !prime(p) {
            continue;
        }
        let modulus = BigInt::from(p);
        let image = polynomial
            .iter()
            .map(|c| {
                c.mod_floor(&modulus)
                    .to_u64()
                    .ok_or(Error::InconsistentReduction)
            })
            .collect::<Result<Vec<_>, _>>()?;
        if image.last() == Some(&0) {
            continue;
        }
        let field = u64::from(p);
        let mut roots = vec![];
        for r in 0..field {
            checkpoint()?;
            let (mut value, mut slope) = (0_u64, 0_u64);
            for &c in image.iter().rev() {
                // All factors and summands are strictly below a u32 prime.
                slope = (slope * r + value) % field;
                value = (value * r + c) % field;
            }
            if value == 0 {
                if slope == 0 {
                    continue 'candidate;
                }
                roots.push((r, slope));
            }
        }
        return Ok(Residues { modulus, roots });
    }
    Err(Error::PrimeLimit)
}

fn modular_value(
    polynomial: &[BigInt],
    r: &BigInt,
    modulus: &BigInt,
) -> (BigInt, BigInt) {
    let (mut value, mut slope) = (BigInt::zero(), BigInt::zero());
    for c in polynomial.iter().rev() {
        slope = (slope * r + &value).mod_floor(modulus);
        value = (value * r + c).mod_floor(modulus);
    }
    (value, slope)
}

/// Lift both the root and its inverse derivative by Newton doubling.
/// If the current root is correct mod m then f(root) is a multiple of m,
/// so the old inverse already suffices for the root step mod m².
fn lift(
    p: &[BigInt],
    prime: &BigInt,
    residue: u64,
    derivative: u64,
    target: &BigInt,
) -> Result<(BigInt, BigInt), Error> {
    let mut m = prime.clone();
    let mut root = BigInt::from(residue);
    let inverse = BigInt::from(derivative).extended_gcd(prime);
    if !inverse.gcd.is_one() {
        return Err(Error::InconsistentReduction);
    }
    let mut inv = inverse.x.mod_floor(prime);
    while &m <= target {
        checkpoint()?;
        m = &m * &m;
        let (value, _) = modular_value(p, &root, &m);
        root = (root - value * &inv).mod_floor(&m);
        let (residual, slope) = modular_value(p, &root, &m);
        if !residual.is_zero() {
            return Err(Error::InconsistentReduction);
        }
        inv = (&inv * (BigInt::from(2) - slope * &inv)).mod_floor(&m);
    }
    Ok((root, m))
}

/// Rational reconstruction for |a| <= A and 0 < b <= B. With 2AB < m
/// the congruence a = r b mod m has at most one reduced solution. The
/// associated approximation to r/m has error < 1/(2 b²) and occurs in
/// the Euclidean convergents. Stop at the first remainder at most A.
fn reconstruct(
    r: &BigInt,
    m: &BigInt,
    a: &BigInt,
    b: &BigInt,
) -> Result<Option<Q>, Error> {
    let (mut previous, mut remainder) = (m.clone(), r.clone());
    let (mut old, mut denominator) = (BigInt::zero(), BigInt::one());
    while &remainder > a {
        checkpoint()?;
        let (quotient, next) = previous.div_rem(&remainder);
        (previous, remainder) = (remainder, next);
        let next_denominator = old - quotient * &denominator;
        (old, denominator) = (denominator, next_denominator);
    }
    if remainder.is_zero() || denominator.is_zero() || &denominator.abs() > b {
        return Ok(None);
    }
    let candidate = Q::new(remainder, denominator);
    Ok((candidate.numer() - candidate.denom() * r)
        .is_multiple_of(m)
        .then_some(candidate))
}

/// Synthetic division by z-root. Every successful pass is an exact
/// divisibility check on the original polynomial or its current cofactor.
fn multiplicity(
    p: &[Q],
    root: &Q,
) -> Result<usize, Error> {
    let mut polynomial = p.to_vec();
    let mut count = 0;
    while polynomial.len() > 1 {
        checkpoint()?;
        let mut value = polynomial.pop().ok_or(Error::InconsistentReduction)?;
        for c in polynomial.iter_mut().rev() {
            let lower = std::mem::replace(c, value);
            value = lower + &*c * root;
        }
        if !value.is_zero() {
            break;
        }
        count += 1;
    }
    Ok(count)
}

impl NewtonEdge {
    /// Enumerate **all distinct nonzero rational roots** of the
    /// characteristic polynomial in increasing order with multiplicities.
    /// Other algebraic roots require a coefficient field extension.
    ///
    /// For the square-free primitive integer polynomial, let A and B be
    /// the absolute constant and leading coefficients. Each reduced root
    /// a/b satisfies `|a| <= A` and `0 < b <= B`. A prime preserving the
    /// leading coefficient admits every such root modulo p. Enumerate
    /// simple residues, lift each to modulus greater than `2 A B`, then
    /// rationally reconstruct and check against the original polynomial.
    /// Thus an empty result excludes rational choices on this edge.
    ///
    /// # Errors
    /// Reports invalid coefficients, size limits or cancellation. If no
    /// admissible prime is found up to [`RootLimits::max_prime`], returns
    /// [`Error::PrimeLimit`] without claiming that the root set is empty.
    pub fn rational_roots(
        &self,
        limits: &RootLimits,
    ) -> Result<Vec<RationalRoot>, Error> {
        checkpoint()?;
        if self.characteristic.len().saturating_sub(1) > limits.max_degree {
            return Err(Error::DegreeLimit);
        }
        for c in &self.characteristic {
            if c.numer().bits().max(c.denom().bits()) > limits.max_bits {
                return Err(Error::CoefficientLimit);
            }
            validate(c)?;
        }
        if self.characteristic.last().is_none_or(Zero::is_zero) {
            return Err(Error::InvalidNewtonStep);
        }
        let first = self
            .characteristic
            .iter()
            .position(|c| !c.is_zero())
            .ok_or(Error::InvalidNewtonStep)?;
        let p = &self.characteristic[first..];
        if p.len() < 2 {
            return Err(Error::InvalidNewtonStep);
        }
        let square_free = square_free_integer(p, limits)?;
        let image = good_image(&square_free, limits.max_prime)?;
        let a = square_free[0].abs();
        let b = square_free
            .last()
            .ok_or(Error::InconsistentReduction)?
            .abs();
        let target = &a * &b * BigInt::from(2);
        let mut roots = Vec::with_capacity(image.roots.len());
        for (residue, derivative) in image.roots {
            checkpoint()?;
            let (r, m) = lift(&square_free, &image.modulus, residue, derivative, &target)?;
            if let Some(coefficient) = reconstruct(&r, &m, &a, &b)? {
                let multiplicity = multiplicity(&self.characteristic, &coefficient)?;
                if multiplicity != 0 {
                    roots.push(RationalRoot {
                        coefficient,
                        multiplicity,
                    });
                }
            }
        }
        roots.sort_unstable_by(|left, right| left.coefficient.cmp(&right.coefficient));
        Ok(roots)
    }
}
