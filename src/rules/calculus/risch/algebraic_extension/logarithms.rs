//! Verified logarithmic primitives on a separable algebraic branch.
//! If f = c*Dlog(v), the trace is c*Dlog(Norm(v)). Its rational
//! residues give the spacing of possible scales when the trace is
//! nonzero. A scale is accepted only with an exact logarithmic witness.

use num_bigint::BigInt;
use num_integer::Integer;

use super::super::alg;
use super::super::elem::Coeff;
use super::super::elem::Elem;
use super::super::rational_rde;
use super::super::tower::Tower;
use super::Element;
use super::Extension;
use super::Q;
use super::poly;
use super::tower_rde;
use crate::rules::calculus::algebraic_field as rational;
use crate::rules::calculus::algebraic_field::Frac;
use crate::rules::poly::univariate;

const MAX_MULTIPLE: i64 = 12;
const MAX_DEGREE: usize = 96;

pub(super) struct Reduction {
    pub exact: Element,
    pub residual: Element,
    pub logarithm: Option<(Q, Element)>,
}

pub(super) fn integrate(
    extension: &Extension<'_>,
    f: &Element,
) -> Option<Reduction> {
    let (exact, residual) = reduce_exact(extension, f)?;
    let logarithm = if residual.is_zero() {
        None
    } else {
        find_logarithm(extension, f, &exact, &residual)
    };
    Some(Reduction {
        exact,
        residual,
        logarithm,
    })
}

pub(super) fn reduce_exact(
    extension: &Extension<'_>,
    f: &Element,
) -> Option<(Element, Element)> {
    let (mut exact, residual) = normal_hermite(extension, f)?;
    let (ramified, mut residual) = super::lazy_hermite::reduce(extension, &residual)
        .unwrap_or_else(|| (Element::default(), residual));
    exact = extension.add(&exact, &ramified);
    let trace = extension.trace(&residual)?;
    let trace_at_x = tower_rde::as_fraction(&trace)?;
    let (polynomial, proper) = univariate::divrem(&trace_at_x.num, &trace_at_x.den)?;
    let polynomial = polynomial
        .into_iter()
        .enumerate()
        .fold(vec![Q::zero()], |mut out, (i, c)| {
            out.push(c / Q::from_integer((i + 1).into()));
            out
        });
    let x = Tower::with_variable();
    let proper = tower_rde::from_fraction(Frac::new(&proper, &trace_at_x.den)?)?;
    let (num, den) = proper.parts()?;
    let (g, _, _) = alg::hermite(num, den, 1, &x)?;
    let exact_trace = g.add(&tower_rde::from_fraction(Frac::polynomial(&poly::trim(
        polynomial,
    )))?);
    if !exact_trace.is_zero() {
        let rank = poly::degree(&extension.modulus)?;
        let lift = extension.scalar(exact_trace.mul(&Elem::from_q(&Q::new(1.into(), rank.into()))));
        residual = extension.sub(&residual, &extension.derivative(&lift)?);
        exact = extension.add(&exact, &lift);
    }
    let check = extension.add(&extension.derivative(&exact)?, &residual);
    if !extension.sub(&check, f).is_zero() {
        return None;
    }
    Some((exact, residual))
}

fn find_logarithm(
    extension: &Extension<'_>,
    f: &Element,
    exact: &Element,
    residual: &Element,
) -> Option<(Q, Element)> {
    let trace_reduced = tower_rde::as_fraction(&extension.trace(residual)?)?;
    let mut residues = trace_residues(&trace_reduced)?;
    residues.extend(fiber_residues(extension, residual).unwrap_or_default());
    let unit = residue_unit(&residues)?;
    for multiple in 1..=MAX_MULTIPLE {
        crate::cancellation::checkpoint().ok()?;
        let weight = &unit / Q::from_integer(multiple.into());
        let inverse = Elem::from_q(&weight.recip());
        let slope = Element(poly::scale(&residual.0, &inverse));
        if let Ok(Some(argument)) = extension.logarithm_argument(&slope) {
            let quotient = extension.mul(
                &extension.derivative(&argument)?,
                &extension.inverse(&argument)?,
            )?;
            let logarithmic = Element(poly::scale(&quotient.0, &Elem::from_q(&weight)));
            let check = extension.add(&extension.derivative(exact)?, &logarithmic);
            if extension.sub(&check, f).is_zero() {
                return Some((weight, argument));
            }
        }
    }
    None
}

/// Finite Hermite reduction in the power basis at places where the
/// defining polynomial and the implicit derivative are both regular.
/// At such places differentiating a basis vector cannot contribute to
/// the highest pole. The derivative of the selected lift is then
/// subtracted in the whole quotient, including derivatives of its basis.
fn normal_hermite(
    extension: &Extension<'_>,
    f: &Element,
) -> Option<(Element, Element)> {
    let denominator = |values: &[Elem]| {
        values.iter().try_fold(vec![Q::one()], |common, value| {
            let frac = tower_rde::as_fraction(value)?;
            let lcm = rational_rde::lcm(&common, &frac.den).ok()?;
            (lcm.len().saturating_sub(1) <= MAX_DEGREE).then_some(lcm)
        })
    };
    let unsafe_places = rational_rde::lcm(
        &denominator(&extension.modulus)?,
        &denominator(&extension.d_generator.0)?,
    )
    .ok()?;
    let mut exact = Element::default();
    let mut residual = f.clone();
    for (factor, order) in univariate::square_free(&denominator(&f.0)?) {
        if order <= 1 {
            continue;
        }
        let good = rational::div_exact(&factor, &univariate::gcd(&factor, &unsafe_places))?;
        if good.len() <= 1 {
            continue;
        }
        let inverse = rational::inverse_mod(&univariate::derivative(&good), &good)?;
        for power in (2..=order).rev() {
            crate::cancellation::checkpoint().ok()?;
            let lower = rational::pow(&good, power - 1);
            let scaled = univariate::mul(&lower, &good);
            let factor = -Q::one() / Q::from_integer((power - 1).into());
            let coefficients = residual
                .0
                .iter()
                .map(|value| {
                    let raised = tower_rde::as_fraction(value)?.scale_poly(&scaled)?;
                    let denominator = rational::inverse_mod(&raised.den, &good)?;
                    let residue =
                        rational::rem(&univariate::mul(&raised.num, &denominator), &good)?;
                    let quotient = rational::rem(&univariate::mul(&residue, &inverse), &good)?;
                    tower_rde::from_fraction(Frac::new(
                        &rational::scale(&quotient, &factor),
                        &lower,
                    )?)
                })
                .collect::<Option<Vec<_>>>()?;
            let term = Element(poly::trim(coefficients));
            residual = extension.sub(&residual, &extension.derivative(&term)?);
            exact = extension.add(&exact, &term);
        }
    }
    Some((exact, residual))
}

fn trace_residues(f: &Frac) -> Option<Vec<Q>> {
    if f.is_zero() {
        return Some(Vec::new());
    }
    if f.num.len() >= f.den.len() {
        return None;
    }
    let mut residues = Vec::new();
    for (p, order) in univariate::factor_checked(&f.den)?.1 {
        if order != 1 {
            return None;
        }
        let p = univariate::monic(&p.into_iter().map(Q::from_integer).collect::<Vec<_>>());
        let cofactor = rational::div_exact(&f.den, &p)?;
        let derivative = univariate::mul(&cofactor, &univariate::derivative(&p));
        let inverse = rational::inverse_mod(&derivative, &p)?;
        match rational::rem(&univariate::mul(&f.num, &inverse), &p)?.as_slice() {
            | [] => {},
            | [residue] => residues.push(residue.clone()),
            | _ => return None,
        }
    }
    Some(residues)
}

/// At an unramified rational x-fiber the residue values are the
/// eigenvalues of multiplication by the residue element in the fiber
/// algebra. This supplies scales even when a logarithmic argument has
/// constant norm.
fn fiber_residues(
    extension: &Extension<'_>,
    f: &Element,
) -> Option<Vec<Q>> {
    let fractions = |values: &[Elem]| {
        values
            .iter()
            .map(tower_rde::as_fraction)
            .collect::<Option<Vec<Frac>>>()
    };
    let f = fractions(&f.0)?;
    let modulus = fractions(&extension.modulus)?;
    let mut common = vec![Q::one()];
    for value in &f {
        common = rational_rde::lcm(&common, &value.den).ok()?;
        if common.len().saturating_sub(1) > MAX_DEGREE {
            return None;
        }
    }
    let mut residues = Vec::new();
    for (p, order) in univariate::factor_checked(&common)?.1 {
        let [constant, linear] = p.as_slice() else {
            continue;
        };
        if order != 1 {
            continue;
        }
        let point = Q::new(-constant, linear.clone());
        let evaluate = |v: &Frac| {
            let denominator = univariate::eval(&v.den, &point);
            (!denominator.is_zero()).then(|| univariate::eval(&v.num, &point) / denominator)
        };
        let Some(fiber) = modulus.iter().map(evaluate).collect::<Option<Vec<_>>>() else {
            continue;
        };
        let separant = univariate::derivative(&fiber);
        if univariate::degree(&univariate::gcd(&fiber, &separant)) != Some(0) {
            continue;
        }
        let local = [-&point, Q::one()];
        let residue = f
            .iter()
            .map(|value| evaluate(&value.scale_poly(&local)?))
            .collect::<Option<Vec<_>>>()?;
        let spectrum = poly::residue_minimal_polynomial(
            &poly::trim(residue),
            &fiber,
            fiber.len().checked_sub(1)?,
        )?;
        let roots = univariate::rational_roots_checked(&spectrum)?;
        residues.extend(roots.into_iter().filter(|root| !root.is_zero()));
    }
    Some(residues)
}

fn residue_unit(residues: &[Q]) -> Option<Q> {
    let denominator = residues
        .iter()
        .fold(BigInt::from(1), |den, residue| den.lcm(residue.denom()));
    let numerator = residues.iter().fold(BigInt::from(0), |gcd, residue| {
        gcd.gcd(&(residue.numer() * (&denominator / residue.denom())))
    });
    let unit = Q::new(numerator, denominator);
    (!unit.is_zero()).then_some(unit)
}
