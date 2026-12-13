//! Integral-basis Hermite reduction for `Y^n = H(x)`.
//!
//! The basis coordinates are eigenspaces for the action on the radical
//! generator. After adjoining the roots of unity this action also shows
//! that the integral elements decompose coordinate by coordinate. For a
//! factor p of H of multiplicity m, `ord_P(Y^j)` / ram(P) = j*m/n. Dividing
//! by p^floor(j*m/n) gives the p-part of an integral basis element.

use num_rational::BigRational;
use num_traits::One;
use num_traits::Zero;

use crate::rules::poly::univariate as poly;
use crate::rules::poly::univariate::QPoly;

use super::super::algebraic_field as rational;
use super::super::algebraic_field::Frac;
use super::field::Element;
use super::field::Extension;
use super::reduction::Exactness;
use super::reduction::Stop;

pub(super) struct RadicalBasis {
    radicand: QPoly,
    factors: Vec<(QPoly, u32)>,
    divisors: Vec<QPoly>,
    connection: Vec<Frac>,
}

pub(super) struct Reduced {
    pub exact: Element,
    pub remainder: Element,
    /// Coefficients of the remainder in the affine integral basis. Their
    /// denominators are squarefree, including over branch points.
    pub coefficients: Vec<Frac>,
}

impl RadicalBasis {
    pub(super) fn new(
        radicand: QPoly,
        rank: usize,
    ) -> Option<Self> {
        if rank < 2 || radicand.is_empty() {
            return None;
        }
        let factors = poly::square_free(&radicand);
        let logarithmic_derivative = Frac::new(&poly::derivative(&radicand), &radicand)?;
        let mut divisors = Vec::with_capacity(rank);
        let mut connection = Vec::with_capacity(rank);
        for index in 0..rank {
            let mut divisor = vec![BigRational::one()];
            for (factor, multiplicity) in &factors {
                let power = index.checked_mul(usize::try_from(*multiplicity).ok()?)? / rank;
                divisor = poly::mul(&divisor, &rational::pow(factor, u32::try_from(power).ok()?));
            }
            let power = BigRational::new(index.into(), rank.into());
            let derivative = logarithmic_derivative.scale_poly(&[power])?;
            connection.push(derivative.sub(&Frac::new(&poly::derivative(&divisor), &divisor)?)?);
            divisors.push(divisor);
        }
        Some(Self {
            radicand,
            factors,
            divisors,
            connection,
        })
    }

    pub(super) const fn radicand(&self) -> &[BigRational] {
        self.radicand.as_slice()
    }

    pub(super) const fn divisors(&self) -> &[QPoly] {
        self.divisors.as_slice()
    }

    pub(super) const fn factors(&self) -> &[(QPoly, u32)] {
        self.factors.as_slice()
    }

    /// Over the algebraic closure of the constant field the Kummer
    /// equation is irreducible iff no prime divisor of the rank divides
    /// all the finite valuations of the radicand.
    pub(super) fn geometrically_irreducible(&self) -> bool {
        rational::kummer_geometrically_irreducible(
            self.divisors.len(),
            self.factors.iter().map(|(_, order)| *order),
        )
    }

    /// Once the differential has only simple poles at the finite places,
    /// every exact primitive is integral at all finite places. Its basis
    /// coefficients are polynomials, whose degrees and leading terms follow
    /// from the connection coefficient at infinity.
    pub(super) fn integrate_reduced(
        &self,
        extension: &Extension,
        remainder: &Element,
        max_steps: usize,
    ) -> Result<Exactness, Stop> {
        let rank = self.divisors.len();
        let degree = self.radicand.len().checked_sub(1).ok_or(Stop::Arithmetic)?;
        let mut fuel = max_steps;
        let mut output = Vec::new();
        for (index, coefficient) in remainder.coefficients().iter().enumerate() {
            let divisor = self.divisors.get(index).ok_or(Stop::Arithmetic)?;
            let divisor_degree = divisor.len().checked_sub(1).ok_or(Stop::Arithmetic)?;
            let leading_weight = index.checked_mul(degree).ok_or(Stop::Budget)?;
            let slope = BigRational::new(leading_weight.into(), rank.into())
                - BigRational::from_integer(divisor_degree.into());
            let derivative = self.connection.get(index).ok_or(Stop::Arithmetic)?;
            let coordinate = coefficient.scale_poly(divisor).ok_or(Stop::Arithmetic)?;
            let Some(answer) =
                integrate_polynomial_coordinate(&coordinate, derivative, &slope, &mut fuel)?
            else {
                return Ok(Exactness::NotExact);
            };
            output.push(Frac::new(&answer, divisor).ok_or(Stop::Arithmetic)?);
        }
        let answer = extension.element(output).ok_or(Stop::Arithmetic)?;
        if extension.derivative(&answer).as_ref() != Some(remainder) {
            return Err(Stop::Arithmetic);
        }
        Ok(Exactness::Exact(answer))
    }

    pub(super) fn reduce(
        &self,
        extension: &Extension,
        integrand: &Element,
        max_steps: usize,
    ) -> Result<Reduced, Stop> {
        let mut exact = Vec::new();
        let mut remainder = Vec::new();
        let mut coefficients = Vec::new();
        let mut fuel = max_steps;
        for (index, power_coefficient) in integrand.coefficients().iter().enumerate() {
            let divisor = self.divisors.get(index).ok_or(Stop::Arithmetic)?;
            let derivative = self.connection.get(index).ok_or(Stop::Arithmetic)?;
            let coordinate = power_coefficient
                .scale_poly(divisor)
                .ok_or(Stop::Arithmetic)?;
            let (primitive, coefficient) = reduce_coordinate(coordinate, derivative, &mut fuel)?;
            let unity = [BigRational::one()];
            let to_power_basis = Frac::new(&unity, divisor).ok_or(Stop::Arithmetic)?;
            exact.push(primitive.mul(&to_power_basis).ok_or(Stop::Arithmetic)?);
            remainder.push(coefficient.mul(&to_power_basis).ok_or(Stop::Arithmetic)?);
            coefficients.push(coefficient);
        }
        let exact = extension.element(exact).ok_or(Stop::Arithmetic)?;
        let remainder = extension.element(remainder).ok_or(Stop::Arithmetic)?;
        let reconstructed = extension
            .derivative(&exact)
            .and_then(|d| extension.add(&d, &remainder));
        if reconstructed.as_ref() != Some(integrand) {
            return Err(Stop::Arithmetic);
        }
        Ok(Reduced {
            exact,
            remainder,
            coefficients,
        })
    }
}

/// Reduce an entire layer of repeated poles in one quotient algebra.
///
/// Write f=N/C, connection=a/b, T=gcd(C,C'), R=C/T and W=gcd(T,R).
/// The factors of W are precisely the repeated poles, irrespective of
/// their multiplicities or ramification indices. Write R/b=E/L in lowest
/// terms. As b is squarefree, L is a unit modulo W. Then
///
/// ```text
/// C L (D + a/b)(P/T) = L R P' + (E a - L Z) P,   Z = C'/T - R'.
/// ```
///
/// At a root of multiplicity k>=2 in C, the second coefficient equals
/// L R' (rho - (k-1)), where rho is the local connection residue. The
/// integral basis gives 0 <= rho < 1, hence this is invertible modulo
/// *all* of W. Removing W from the new numerator and denominator lowers
/// every repeated pole by at least one. The extension-level reconstruction
/// independently checks the result before the reduction can escape.
fn reduce_coordinate(
    mut coefficient: Frac,
    connection: &Frac,
    fuel: &mut usize,
) -> Result<(Frac, Frac), Stop> {
    let mut derivative = poly::derivative(&coefficient.den);
    let mut repeated = poly::gcd(&coefficient.den, &derivative);
    if repeated.len() == 1 {
        return Ok((Frac::zero(), coefficient));
    }
    let common = repeated.clone();
    let mut numerator = QPoly::new();
    while repeated.len() > 1 {
        *fuel = fuel.checked_sub(1).ok_or(Stop::Budget)?;
        crate::cancellation::checkpoint().map_err(|_| Stop::Cancelled)?;
        let exact = |n: &[BigRational], d: &[BigRational]| {
            rational::div_exact(n, d).ok_or(Stop::Arithmetic)
        };
        let radical = exact(&coefficient.den, &repeated)?;
        let layer = poly::gcd(&repeated, &radical);
        if layer.len() <= 1 {
            return Err(Stop::Arithmetic);
        }
        let shared = poly::gcd(&radical, &connection.den);
        let cleared = exact(&connection.den, &shared)?;
        let reduced_radical = exact(&radical, &shared)?;
        let z = poly::sub(&exact(&derivative, &repeated)?, &poly::derivative(&radical));
        let pivot = poly::sub(
            &poly::mul(&reduced_radical, &connection.num),
            &poly::mul(&cleared, &z),
        );
        let inverse = rational::inverse_mod(&pivot, &layer).ok_or(Stop::Arithmetic)?;
        let rhs = poly::mul(&cleared, &coefficient.num);
        let piece = rational::rem(&poly::mul(&rhs, &inverse), &layer).ok_or(Stop::Arithmetic)?;
        let tail = poly::sub(
            &poly::sub(&rhs, &poly::mul(&pivot, &piece)),
            &poly::mul(&poly::mul(&cleared, &radical), &poly::derivative(&piece)),
        );
        let next_num = exact(&tail, &layer)?;
        let next_den = poly::mul(&exact(&coefficient.den, &layer)?, &cleared);
        coefficient = Frac::new(&next_num, &next_den).ok_or(Stop::Arithmetic)?;
        // Every later denominator divides the first T. Accumulate over
        // this fixed denominator without normalizing an expanding sum.
        numerator = poly::add(&numerator, &poly::mul(&piece, &exact(&common, &repeated)?));
        derivative = poly::derivative(&coefficient.den);
        let next = poly::gcd(&coefficient.den, &derivative);
        // Any poles introduced by the connection are simple. Check that
        // no repeated factor survived with its previous multiplicity.
        exact(&exact(&repeated, &layer)?, &next)?;
        repeated = next;
    }
    let primitive = Frac::new(&numerator, &common).ok_or(Stop::Arithmetic)?;
    Ok((primitive, coefficient))
}

/// Solve b P' + a P = b f over Q[x] for a proper connection a/b.
/// The input f is reduced, so den(f) must divide b. After this one
/// division, each descending step updates only deg(b)+1 entries. There
/// are no rational-function normalizations inside the triangular solve.
fn integrate_polynomial_coordinate(
    coordinate: &Frac,
    connection: &Frac,
    slope: &BigRational,
    fuel: &mut usize,
) -> Result<Option<QPoly>, Stop> {
    if coordinate.is_zero() {
        return Ok(Some(Vec::new()));
    }
    let a = &connection.num;
    let b = &connection.den;
    let degree = b.len().checked_sub(1).ok_or(Stop::Arithmetic)?;
    if a.len() > degree || !b.last().is_some_and(One::is_one) {
        return Err(Stop::Arithmetic);
    }
    let (scale, rem) = poly::divrem(b, &coordinate.den).ok_or(Stop::Arithmetic)?;
    if !rem.is_empty() {
        return Ok(None);
    }
    let mut target = poly::mul(&coordinate.num, &scale);
    let mut answer = Vec::new();
    while target.len() > degree {
        crate::cancellation::checkpoint().map_err(|_| Stop::Cancelled)?;
        let power = target.len().checked_sub(degree).ok_or(Stop::Arithmetic)?;
        if power > *fuel {
            return Err(Stop::Budget);
        }
        *fuel = fuel.checked_sub(1).ok_or(Stop::Budget)?;
        let k = BigRational::from_integer(power.into());
        // slope is the nonnegative weight at infinity, so k+slope>0.
        let pivot = slope + &k;
        if pivot <= BigRational::zero() {
            return Err(Stop::Arithmetic);
        }
        let coefficient = target.last().ok_or(Stop::Arithmetic)? / pivot;
        let derivative = &coefficient * k;
        let offset = power.checked_sub(1).ok_or(Stop::Arithmetic)?;
        for (slot, q) in target
            .get_mut(offset..)
            .ok_or(Stop::Arithmetic)?
            .iter_mut()
            .zip(b)
        {
            *slot -= &derivative * q;
        }
        for (slot, q) in target
            .get_mut(power..)
            .ok_or(Stop::Arithmetic)?
            .iter_mut()
            .zip(a)
        {
            *slot -= &coefficient * q;
        }
        if !target.last().is_some_and(Zero::is_zero) {
            return Err(Stop::Arithmetic);
        }
        while target.last().is_some_and(Zero::is_zero) {
            target.pop();
        }
        if answer.is_empty() {
            answer.resize(
                power.checked_add(1).ok_or(Stop::Budget)?,
                BigRational::zero(),
            );
        }
        *answer.get_mut(power).ok_or(Stop::Arithmetic)? = coefficient;
    }
    if let Some(leading) = target.last() {
        let Some(pivot) = a.last() else {
            return Ok(None);
        };
        let constant = leading / pivot;
        if rational::scale(a, &constant) != target {
            return Ok(None);
        }
        if let Some(slot) = answer.first_mut() {
            *slot = constant;
        } else {
            answer.push(constant);
        }
    }
    Ok(Some(answer))
}

/// Relative integral basis for `Y^n = H(t)` over an arbitrary coefficient
/// field `K[t]` (generalizing `RadicalBasis` from `Q[x]` to `K[t]`).
#[allow(dead_code, reason = "retained for diagnostics, verification, or tests")]
pub(super) struct RelativeRadicalBasis {
    pub radicand: Vec<crate::rules::calculus::risch::elem::Elem>,
    pub factors: Vec<(Vec<crate::rules::calculus::risch::elem::Elem>, u32)>,
    pub divisors: Vec<Vec<crate::rules::calculus::risch::elem::Elem>>,
    pub connection_num: Vec<Vec<crate::rules::calculus::risch::elem::Elem>>,
    pub connection_den: Vec<Vec<crate::rules::calculus::risch::elem::Elem>>,
}

#[allow(dead_code, reason = "retained for diagnostics, verification, or tests")]
impl RelativeRadicalBasis {
    /// Builds the integral basis `(1, Y/D_1, ..., Y^(n-1)/D_{n-1})` over `K[t]`
    /// where `D_j = prod p_i^{floor(j * m_i / n)}` from square-free factorization
    /// of `H(t)` in `K[t]`.
    pub(super) fn new(
        radicand: Vec<crate::rules::calculus::risch::elem::Elem>,
        rank: usize,
        tower: &crate::rules::calculus::risch::tower::Tower,
        level: usize,
    ) -> Option<Self> {
        use crate::rules::calculus::risch::elem::Coeff as _;
        use crate::rules::calculus::risch::elem::Elem;
        use crate::rules::calculus::risch::poly as rpoly;
        if rank < 2 || rpoly::is_zero(&radicand) {
            return None;
        }
        let factors = {
            let lead = radicand.last()?.inv()?;
            let monic = rpoly::scale(&radicand, &lead);
            let mut repeated = rpoly::gcd(&monic, &rpoly::formal_derivative(&monic));
            let mut rest = rpoly::exact_div(&monic, &repeated)?;
            let mut out = Vec::new();
            let mut order = 1u32;
            while rpoly::degree(&rest).is_some_and(|d| d > 0) {
                let overlap = rpoly::gcd(&rest, &repeated);
                let factor = rpoly::exact_div(&rest, &overlap)?;
                if rpoly::degree(&factor).is_some_and(|d| d > 0) {
                    out.push((factor, order));
                }
                rest = overlap;
                repeated = rpoly::exact_div(&repeated, &rest)?;
                order += 1;
            }
            out
        };
        let h_der = rpoly::derivative_x(&radicand, level, tower);
        let mut divisors = Vec::with_capacity(rank);
        let mut connection_num = Vec::with_capacity(rank);
        let mut connection_den = Vec::with_capacity(rank);
        for index in 0..rank {
            let mut divisor = vec![Elem::one()];
            for (factor, multiplicity) in &factors {
                let power = index.checked_mul(usize::try_from(*multiplicity).ok()?)? / rank;
                for _ in 0..power {
                    divisor = rpoly::mul(&divisor, factor);
                }
            }
            let d_der = rpoly::derivative_x(&divisor, level, tower);
            let scale = Elem::from_q(&BigRational::new(index.into(), rank.into()));
            // (j/n) * H'/H - D_j'/D_j = ((j/n)*H'*D_j - H*D_j') / (H * D_j)
            let term1 = rpoly::scale(&rpoly::mul(&h_der, &divisor), &scale);
            let term2 = rpoly::mul(&radicand, &d_der);
            let num = rpoly::sub(&term1, &term2);
            let den = rpoly::mul(&radicand, &divisor);
            let g = rpoly::gcd(&num, &den);
            let num = rpoly::exact_div(&num, &g)?;
            let den = rpoly::exact_div(&den, &g)?;
            divisors.push(divisor);
            connection_num.push(num);
            connection_den.push(den);
        }
        Some(Self {
            radicand,
            factors,
            divisors,
            connection_num,
            connection_den,
        })
    }
}
