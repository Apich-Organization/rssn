//! Integral-basis Hermite reduction for `Y^n = H(x)`.
//!
//! The basis coordinates are eigenspaces for the action on the radical
//! generator. After adjoining the roots of unity this action also shows
//! that the integral elements decompose coordinate by coordinate. For a
//! factor p of H of multiplicity m, ord_P(Y^j) / ram(P) = j*m/n. Dividing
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
                integrate_polynomial_coordinate(coordinate, derivative, &slope, &mut fuel)?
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
            let mut coefficient = power_coefficient
                .scale_poly(divisor)
                .ok_or(Stop::Arithmetic)?;
            let mut primitive = Frac::zero();
            while let Some((squarefree, order)) = poly::square_free(&coefficient.den)
                .into_iter()
                .rev()
                .find(|(_, multiplicity)| *multiplicity > 1)
            {
                fuel = fuel.checked_sub(1).ok_or(Stop::Budget)?;
                crate::cancellation::checkpoint().map_err(|_| Stop::Cancelled)?;
                let (factor, ramification) = self.uniform_multiplicity(squarefree);
                let piece = self
                    .step(&coefficient, index, &factor, order, ramification)
                    .ok_or(Stop::Arithmetic)?;
                let subtraction = piece
                    .derivative()
                    .and_then(|d| d.add(&piece.mul(derivative)?))
                    .ok_or(Stop::Arithmetic)?;
                let next = coefficient.sub(&subtraction).ok_or(Stop::Arithmetic)?;
                let previous_power = rational::pow(&factor, order);
                if poly::gcd(&next.den, &previous_power) == previous_power {
                    return Err(Stop::Arithmetic);
                }
                coefficient = next;
                primitive = primitive.add(&piece).ok_or(Stop::Arithmetic)?;
            }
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

    fn uniform_multiplicity(
        &self,
        squarefree: QPoly,
    ) -> (QPoly, u32) {
        for (factor, multiplicity) in &self.factors {
            let common = poly::gcd(&squarefree, factor);
            if common.len() > 1 {
                return (common, *multiplicity);
            }
        }
        (squarefree, 0)
    }

    fn step(
        &self,
        f: &Frac,
        index: usize,
        factor: &[BigRational],
        order: u32,
        multiplicity: u32,
    ) -> Option<Frac> {
        let rank = self.divisors.len();
        let weight = index.checked_mul(usize::try_from(multiplicity).ok()?)? % rank;
        let residue = BigRational::new(weight.into(), rank.into());
        let power = order.checked_sub(1)?;
        let leading = rational::scale(
            &poly::derivative(factor),
            &(residue - BigRational::from_integer(power.into())),
        );
        let cofactor = rational::div_exact(&f.den, &rational::pow(factor, order))?;
        // The coefficient of factor^(-order) in D(B/factor^power) plus
        // the connection term is (residue - power) * factor' * B.
        // The residue lies in [0,1), and power >= 1.
        let inverse = rational::inverse_mod(&poly::mul(&cofactor, &leading), factor)?;
        let numerator = rational::rem(&poly::mul(&f.num, &inverse), factor)?;
        Frac::new(&numerator, &rational::pow(factor, power))
    }
}

/// Solves `DP + aP = f` with `P` polynomial, when `a` has order at
/// infinity at least one and its x^-1 coefficient is nonnegative. For
/// a nonconstant P the leading derivative coefficient cannot cancel.
fn integrate_polynomial_coordinate(
    mut remainder: Frac,
    connection: &Frac,
    slope: &BigRational,
    fuel: &mut usize,
) -> Result<Option<QPoly>, Stop> {
    let mut answer = Vec::new();
    while let Some(degree) = remainder.num.len().checked_sub(remainder.den.len()) {
        let power = degree.checked_add(1).ok_or(Stop::Budget)?;
        if power > *fuel {
            return Err(Stop::Budget);
        }
        *fuel -= 1;
        crate::cancellation::checkpoint().map_err(|_| Stop::Cancelled)?;
        let coefficient = remainder.num.last().ok_or(Stop::Arithmetic)?
            / (slope + BigRational::from_integer(power.into()));
        let mut primitive = vec![BigRational::zero(); power];
        primitive.push(coefficient.clone());
        let subtraction = connection
            .scale_poly(&primitive)
            .and_then(|c| c.add(&Frac::polynomial(&poly::derivative(&primitive))))
            .ok_or(Stop::Arithmetic)?;
        let next = remainder.sub(&subtraction).ok_or(Stop::Arithmetic)?;
        if next
            .num
            .len()
            .checked_sub(next.den.len())
            .is_some_and(|new_degree| new_degree >= degree)
        {
            return Err(Stop::Arithmetic);
        }
        if answer.len() < primitive.len() {
            answer.resize(primitive.len(), BigRational::zero());
        }
        *answer.get_mut(power).ok_or(Stop::Arithmetic)? = coefficient;
        remainder = next;
    }
    if !remainder.is_zero() {
        let Some(constant) = remainder.div(connection) else {
            return Ok(None);
        };
        let [coefficient] = constant.num.as_slice() else {
            return Ok(None);
        };
        if constant.den.len() != 1 {
            return Ok(None);
        }
        if answer.is_empty() {
            answer.push(coefficient.clone());
        } else {
            *answer.first_mut().ok_or(Stop::Arithmetic)? = coefficient.clone();
        }
    }
    Ok(Some(answer))
}
