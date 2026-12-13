//! Complete rational-residue divisor extraction on a hyperelliptic curve.
//!
//! The affine integral generator after Hermite reduction is Y=y/b, with
//! Y²=h square-free. At a ramified finite place the residue of the even
//! coordinate is twice its base residue. The odd differential has residue
//! zero at every place fixed by the involution. At infinity use
//! t=1/x and W=t^ceil(deg(h)/2)*Y. Both coordinates are expanded only up
//! to the residue term; higher pole terms do not enter the divisor.

pub(super) mod quadratic;

use num_bigint::BigInt;
use num_bigint::BigUint;
use num_rational::BigRational as Q;
use num_traits::One;
use num_traits::Zero;

use crate::rules::poly::univariate::QPoly;
use crate::rules::poly::univariate::{
    self as poly,
};

use super::super::algebraic_field::Frac;
use super::super::algebraic_field::{
    self as rational,
};
use super::field::Extension;
use super::jacobian::HyperellipticModel;
use super::jacobian::TorsionBound;
use super::jacobian::{
    self,
};
use super::logarithms::LogSearch;
use super::logarithms::MAX_MULTIPLE;
use super::logarithms::MAX_SERIES;
use super::logarithms::residue_unit;
use super::logarithms::series_divide;
use super::logarithms::series_power;
use super::radical::RadicalBasis;
use super::radical::Reduced;
use super::reduction::Budget;
use super::riemann_roch::Divisor;
use super::riemann_roch::FiberOrders;
use super::riemann_roch::FiniteFiber;
use super::riemann_roch::Principal;
use super::riemann_roch::{
    self,
};

#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct Nonprincipal {
    pub(super) bound: TorsionBound,
    pub(super) zero_space: Principal,
}

enum Residues {
    Uniform(Q),
    Split {
        root: QPoly,
        positive: Q,
        negative: Q,
    },
}

impl Residues {
    fn values(&self) -> impl Iterator<Item = &Q> + Clone {
        match self {
            | Self::Uniform(r) => [Some(r), None],
            | Self::Split {
                positive, negative, ..
            } => [Some(positive), Some(negative)],
        }
        .into_iter()
        .flatten()
    }

    fn orders(
        self,
        unit: &Q,
    ) -> Option<FiberOrders> {
        let needed = |residue: Q| {
            let ratio = residue / unit;
            ratio.is_integer().then(|| ratio.to_integer())
        };
        match self {
            | Self::Uniform(r) => Some(FiberOrders::Uniform(needed(r)?)),
            | Self::Split {
                root,
                positive,
                negative,
            } => {
                Some(FiberOrders::Split {
                    root,
                    positive: needed(positive)?,
                    negative: needed(negative)?,
                })
            },
        }
    }
}

pub(super) fn find_logarithm(
    extension: &Extension,
    basis: &RadicalBasis,
    reduced: &Reduced,
    budget: Budget,
) -> Option<LogSearch> {
    let [_, denominator] = basis.divisors() else {
        return None;
    };
    let h = rational::div_exact(basis.radicand(), &poly::mul(denominator, denominator))?;
    if h.len() < 4
        || poly::gcd(&h, &poly::derivative(&h)).len() != 1
        || !basis.geometrically_irreducible()
    {
        return None;
    }
    let (unit, divisor) = residue_divisor(&h, &reduced.coefficients)?;
    let Some(divisor) = divisor else {
        return Some(LogSearch::NoResidues);
    };
    let model = HyperellipticModel::rational(&h).ok()?;
    let search =
        |order: &BigUint| riemann_roch::principal_function(&h, &divisor, order, budget).ok();
    let proven = || TorsionBound::over_rationals(&model, &mut jacobian::Budget::new(65_536)).ok();
    match solve_divisor(search, proven)? {
        | DivisorDecision::Principal(order, logand) => {
            render_logand(extension, denominator, unit, order, &logand)
        },
        | DivisorDecision::Obstruction(bound, zero_space) => {
            if !bound
                .check(&model, &mut jacobian::Budget::new(65_536))
                .ok()?
                || !zero_space
                    .check(&h, &divisor, bound.multiplier(), budget)
                    .ok()?
            {
                return None;
            }
            Some(LogSearch::NonprincipalHyperelliptic(Box::new(
                Nonprincipal {
                    bound: *bound,
                    zero_space,
                },
            )))
        },
    }
}

fn render_logand(
    extension: &Extension,
    denominator: &[Q],
    unit: Q,
    order: BigUint,
    logand: &riemann_roch::Logand,
) -> Option<LogSearch> {
    let mut coefficients = logand.argument().coefficients().to_vec();
    if let Some(odd) = coefficients.get_mut(1) {
        *odd = odd.div(&Frac::polynomial(denominator))?;
    }
    let argument = extension.element(coefficients)?;
    let weight = unit / Q::from_integer(BigInt::from(order));
    Some(LogSearch::Found(weight, argument))
}

fn residue_divisor(
    h: &[Q],
    coefficients: &[Frac],
) -> Option<(Q, Option<Divisor>)> {
    let zero = Frac::zero();
    let even = coefficients.first().unwrap_or(&zero);
    let odd = coefficients.get(1).unwrap_or(&zero);
    if coefficients.len() > 2 {
        return None;
    }
    let mut finite = Vec::new();
    for p in support_factors(even, odd)? {
        crate::cancellation::checkpoint().ok()?;
        let even = at_finite(even, &p)?;
        let h_mod_p = rational::rem(h, &p)?;
        let residues = if h_mod_p.is_empty() {
            Residues::Uniform(rational_value(&even)? * Q::from_integer(2.into()))
        } else {
            split_values(&even, &at_finite(odd, &p)?, &h_mod_p, &p)?
        };
        if residues.values().any(|r| !r.is_zero()) {
            finite.push((p, residues));
        }
    }
    let even_residue = -at_infinity(even, 1, None)?;
    let degree = h.len().checked_sub(1)?;
    let infinity = if degree % 2 == 1 {
        Residues::Uniform(even_residue * Q::from_integer(2.into()))
    } else {
        let h_reverse = h.iter().rev().cloned().collect::<Vec<_>>();
        let odd_residue = -at_infinity(odd, degree / 2 + 1, Some(&h_reverse))?;
        split_values(
            &[even_residue],
            &[odd_residue],
            h_reverse.get(..1)?,
            &[Q::zero(), Q::one()],
        )?
    };
    let all = || {
        finite
            .iter()
            .map(|(_, residues)| residues)
            .chain(std::iter::once(&infinity))
            .flat_map(Residues::values)
    };
    let unit = residue_unit(all());
    if unit.is_zero() {
        return Some((unit, None));
    }
    let finite = finite
        .into_iter()
        .map(|(polynomial, residues)| {
            Some(FiniteFiber {
                polynomial,
                orders: residues.orders(&unit)?,
            })
        })
        .collect::<Option<Vec<_>>>()?;
    let infinity = infinity.orders(&unit)?;
    Some((unit, Some(Divisor { finite, infinity })))
}

fn support_factors(
    even: &Frac,
    odd: &Frac,
) -> Option<Vec<QPoly>> {
    let shared = poly::gcd(&even.den, &odd.den);
    let support = poly::mul(&even.den, &rational::div_exact(&odd.den, &shared)?);
    if support.len() == 1 {
        return Some(Vec::new());
    }
    poly::factor_checked(&support)?
        .1
        .into_iter()
        .map(|(factor, multiplicity)| {
            (multiplicity == 1)
                .then(|| poly::monic(&factor.into_iter().map(Q::from_integer).collect::<Vec<_>>()))
        })
        .collect()
}

fn rational_value(p: &[Q]) -> Option<Q> {
    let Some((first, rest)) = p.split_first() else {
        return Some(Q::zero());
    };
    rest.iter().all(Zero::is_zero).then(|| first.clone())
}

fn at_finite(
    frac: &Frac,
    p: &[Q],
) -> Option<QPoly> {
    if frac.is_zero() || !rational::rem(&frac.den, p)?.is_empty() {
        return Some(Vec::new());
    }
    let denominator_derivative = poly::derivative(&frac.den);
    let inverse = rational::inverse_mod(&denominator_derivative, p)?;
    rational::rem(&poly::mul(&frac.num, &inverse), p)
}

fn split_values(
    even: &[Q],
    odd: &[Q],
    h: &[Q],
    p: &[Q],
) -> Option<Residues> {
    let center = rational_value(even)?;
    if odd.iter().all(Zero::is_zero) {
        return Some(Residues::Uniform(center));
    }
    // A nonuniform pair of rational residues has constant midpoint and
    // squared separation. This also supplies its exact branch identifier,
    // with no factorization over an algebraic extension of Q.
    let square = rational::rem(&poly::mul(h, &poly::mul(odd, odd)), p)?;
    let half_difference = rational::rational_sqrt(&rational_value(&square)?)?;
    if half_difference.is_zero() {
        return None;
    }
    let inverse = rational::inverse_mod(odd, p)?;
    let root = rational::scale(&inverse, &half_difference);
    if rational::rem(&poly::mul(&root, &root), p)? != h {
        return None;
    }
    Some(Residues::Split {
        root,
        positive: &center + &half_difference,
        negative: center - half_difference,
    })
}

/// Coefficient of t^-1 after multiplying f(1/t) by t^(-weight-1).
/// The caller accounts for the sign of dx=-dt/t². For the odd coordinate
/// an optional reversed h supplies the normalized square root at infinity.
fn at_infinity(
    frac: &Frac,
    weight: usize,
    h: Option<&[Q]>,
) -> Option<Q> {
    let half = Q::new(1.into(), 2.into());
    at_infinity_power(frac, weight, h.map(|p| (p, &half)))
}

pub(super) fn at_infinity_power(
    frac: &Frac,
    weight: usize,
    normalized_power: Option<(&[Q], &Q)>,
) -> Option<Q> {
    if frac.is_zero() {
        return Some(Q::zero());
    }
    let Some(index) = frac
        .num
        .len()
        .checked_add(weight)?
        .checked_sub(frac.den.len())
    else {
        return Some(Q::zero());
    };
    if index >= MAX_SERIES {
        return None;
    }
    let count = index + 1;
    let mut numerator = frac.num.iter().rev().cloned().collect::<Vec<_>>();
    numerator.resize(count, Q::zero());
    let denominator = frac
        .den
        .iter()
        .rev()
        .take(count)
        .cloned()
        .collect::<Vec<_>>();
    if let Some((h, exponent)) = normalized_power {
        let inverse = h.first()?.recip();
        let mut normalized = rational::scale(h, &inverse);
        normalized.resize(count, Q::zero());
        let sqrt = series_power(&normalized, exponent)?;
        numerator = poly::mul(&numerator, &sqrt);
        numerator.resize(count, Q::zero());
    }
    series_divide(numerator, &denominator)?.pop()
}

enum DivisorDecision<T, C> {
    Principal(BigUint, riemann_roch::Logand<T, C>),
    Obstruction(Box<TorsionBound>, Principal<T, C>),
}

fn solve_divisor<T, C>(
    search: impl Fn(&BigUint) -> Option<Principal<T, C>>,
    bound: impl FnOnce() -> Option<TorsionBound>,
) -> Option<DivisorDecision<T, C>> {
    let one = BigUint::one();
    let first = search(&one)?;
    if let Principal::Found(logand) = first {
        return Some(DivisorDecision::Principal(one, logand));
    }
    let bound = bound()?;
    let order = bound.multiplier().clone();
    for candidate in 2..=MAX_MULTIPLE {
        let candidate = BigUint::try_from(candidate).ok()?;
        if candidate < order
            && (&order % &candidate).is_zero()
            && let Some(Principal::Found(logand)) = search(&candidate)
        {
            return Some(DivisorDecision::Principal(candidate, logand));
        }
    }
    let decision = if order.is_one() {
        first
    } else {
        search(&order)?
    };
    match decision {
        | Principal::Found(logand) => Some(DivisorDecision::Principal(order, logand)),
        | Principal::Empty(_) => Some(DivisorDecision::Obstruction(Box::new(bound), decision)),
    }
}
