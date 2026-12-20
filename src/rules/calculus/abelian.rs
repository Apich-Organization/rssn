//! Exact reduction in autonomous Weierstrass-like extensions.
//!
//! Write F = Q(t, y), y² = q(t), with q square-free of degree at least
//! three. On F the curve derivation δ is y·d/dt. Its even and odd parts
//! reduce separately by q·d/dt + q'/2 and d/dt. Square-free denominators
//! suffice for all remaining finite poles. The even polynomial remainder
//! has degree at most deg(q) − 2.
//!
//! On F[z] we apply δ coefficientwise, removing constants by integrating
//! them in z. Subtracting the full derivative of each primitive coefficient
//! passes its z-derivative to the next lower degree. This is the constant-q
//! case of Chen et al., [Theorem 25 and Corollary 26].
//!
//! [Theorem 25 and Corollary 26]: https://arxiv.org/abs/2602.06873

#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    clippy::single_call_fn,
    reason = "degree-descending loops over validated exact polynomials"
)]

mod syntax;

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::One;
use num_traits::Zero;

use crate::graph::Graph;
use crate::graph::NodeId;
use crate::rules::poly::univariate::QPoly;
use crate::rules::poly::univariate::square_free;

use super::algebraic_field::Element;
use super::algebraic_field::Frac;
use super::algebraic_field::{
    self as field,
};
use super::algebraic_hermite::element_derivative;
use super::algebraic_hermite::frac_derivative;

/// What the reduction proves about the antiderivative.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AbelianIntegrability {
    /// An antiderivative exists in the given rational differential field.
    Exact,
    /// The reduced polynomial part violates the necessary bound for an
    /// elementary antiderivative from Corollary 26 of Chen et al.
    NonElementary {
        /// Degree in the curve coordinate of the polynomial part.
        polynomial_degree: usize,
        /// Degree of the square-free polynomial defining the curve.
        curve_degree: usize,
    },
    /// The remainder rules out an antiderivative in the given field.
    /// Elementary extensions can still provide an antiderivative.
    NoRationalPrimitive,
}

/// An input or computation error from the Abelian reduction.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AbelianReductionError {
    /// A term belongs to a different session.
    ForeignTerm,
    /// The independent variable, curve coordinate and slope must be distinct symbols.
    InvalidCoordinates,
    /// The curve polynomial must be square-free of degree at least three over the rationals.
    InvalidCurve,
    /// The integrand must be polynomial in the independent variable with
    /// rational expressions in the curve coordinate and slope as coefficients.
    UnsupportedExpression,
    /// The expression exceeded the supported degree or arithmetic budget.
    Budget,
    /// The host cancelled the computation.
    Cancelled,
    /// The exact certificate or reduction invariant failed.
    Inconsistent,
}

impl std::fmt::Display for AbelianReductionError {
    fn fmt(
        &self,
        f: &mut std::fmt::Formatter<'_>,
    ) -> std::fmt::Result {
        f.write_str(match self {
            | Self::ForeignTerm => "Abelian reduction terms must belong to the same session",
            | Self::InvalidCoordinates => "Abelian reduction requires three distinct symbols",
            | Self::InvalidCurve => {
                "the curve must be a square-free rational polynomial of degree at least three"
            },
            | Self::UnsupportedExpression => {
                "the integrand must be polynomial in z with rational curve coefficients"
            },
            | Self::Budget => "Abelian reduction exceeded its exact arithmetic budget",
            | Self::Cancelled => "Abelian reduction was cancelled",
            | Self::Inconsistent => "Abelian reduction failed its exact certificate check",
        })
    }
}

impl std::error::Error for AbelianReductionError {}

const COEFFICIENT_DEGREE: usize = 512;
const COEFFICIENT_BITS: u64 = 8192;

type Failure = AbelianReductionError;
type Polynomial = Vec<Element>;

fn integer(n: impl Into<BigInt>) -> BigRational {
    BigRational::from_integer(n.into())
}

fn checkpoint() -> Result<(), Failure> {
    crate::cancellation::checkpoint().map_err(|_| Failure::Cancelled)
}

fn bounded(poly: &[BigRational]) -> bool {
    poly.len() <= COEFFICIENT_DEGREE + 1
        && poly
            .iter()
            .all(|c| c.numer().bits().max(c.denom().bits()) <= COEFFICIENT_BITS)
}

fn check(element: &Element) -> Result<(), Failure> {
    [&element.a, &element.b]
        .iter()
        .all(|f| bounded(&f.num) && bounded(&f.den))
        .then_some(())
        .ok_or(Failure::Budget)
}

struct Curve<'q> {
    q: &'q [BigRational],
    half_derivative: QPoly,
}

impl<'q> Curve<'q> {
    fn new(q: &'q [BigRational]) -> Result<Self, Failure> {
        // The scalar Hermite operator also applies to a smooth conic.
        // The public autonomous-curve analysis retains its genus guard.
        if q.len() < 3 || q.last().is_none_or(Zero::is_zero) {
            return Err(Failure::InvalidCurve);
        }
        if !bounded(q) {
            return Err(Failure::Budget);
        }
        let derivative = field::derivative(q);
        if field::gcd(q, &derivative).len() != 1 {
            return Err(Failure::InvalidCurve);
        }
        let half_derivative = field::scale(&derivative, &integer(2).recip());
        Ok(Self { q, half_derivative })
    }

    fn action(
        &self,
        b: &Frac,
    ) -> Option<Frac> {
        let a = frac_derivative(b)?.scale_poly(self.q)?;
        a.add(&b.scale_poly(&self.half_derivative)?)
    }
}

/// One leading pole of the scalar derivative or of the twisted derivative.
struct Pole {
    factor: QPoly,
    multiplicity: u32,
    ramified: bool,
}

fn reducible_pole(
    f: &Frac,
    curve: Option<&Curve<'_>>,
) -> Option<Pole> {
    for (factor, multiplicity) in square_free(&f.den).into_iter().rev() {
        let Some(curve) = curve else {
            if multiplicity > 1 {
                return Some(Pole {
                    factor,
                    multiplicity,
                    ramified: false,
                });
            }
            continue;
        };
        let shared = field::gcd(&factor, curve.q);
        if shared.len() > 1 {
            return Some(Pole {
                factor: shared,
                multiplicity,
                ramified: true,
            });
        }
        if multiplicity > 1 {
            return Some(Pole {
                factor,
                multiplicity,
                ramified: false,
            });
        }
    }
    None
}

fn cancel_pole(
    f: &Frac,
    pole: &Pole,
    curve: Option<&Curve<'_>>,
) -> Option<Frac> {
    let d = &pole.factor;
    let m = pole.multiplicity;
    let cofactor = field::div_exact(&f.den, &field::pow(d, m))?;
    let (weight, order, scale) = if pole.ramified {
        // q has one factor d. L(b/d^m) has leading part
        // (1/2-m)·(q/d)·d'·b / d^m.
        let q = curve?.q;
        (field::div_exact(q, d)?, m, integer(2).recip() - integer(m))
    } else {
        let weight = curve.map_or_else(|| vec![field::one()], |c| c.q.to_vec());
        (weight, m.checked_sub(1)?, integer(1) - integer(m))
    };
    let pivot = field::mul(&field::mul(&cofactor, &weight), &field::derivative(d));
    let inverse = field::inverse_mod(&field::scale(&pivot, &scale), d)?;
    let numerator = field::rem(&field::mul(&f.num, &inverse), d)?;
    Frac::new(&numerator, &field::pow(d, order))
}

struct ScalarReduction {
    primitive: Frac,
    remainder: Frac,
}

fn reduce_scalar(
    mut f: Frac,
    curve: Option<&Curve<'_>>,
) -> Result<ScalarReduction, Failure> {
    let mut primitive = Frac::zero();
    while let Some(pole) = reducible_pole(&f, curve) {
        checkpoint()?;
        let part = cancel_pole(&f, &pole, curve).ok_or(Failure::Inconsistent)?;
        let image = match curve {
            | Some(c) => c.action(&part),
            | None => frac_derivative(&part),
        }
        .ok_or(Failure::Inconsistent)?;
        let reduced = f.sub(&image).ok_or(Failure::Inconsistent)?;
        if reduced.den.len() >= f.den.len() {
            return Err(Failure::Inconsistent);
        }
        primitive = primitive.add(&part).ok_or(Failure::Inconsistent)?;
        f = reduced;
        if !bounded(&f.num) || !bounded(&primitive.num) || !bounded(&primitive.den) {
            return Err(Failure::Budget);
        }
    }

    let (p, proper) = field::divrem(&f.num, &f.den).ok_or(Failure::Inconsistent)?;
    let (poly_primitive, rest) = if let Some(curve) = curve {
        reduce_polynomial(p, curve)?
    } else {
        let integral = std::iter::once(BigRational::zero())
            .chain(p.iter().enumerate().map(|(i, c)| c / integer(i + 1)))
            .collect::<Vec<_>>();
        (field::add(&integral, &[]), Vec::new())
    };
    let polynomial = Frac::polynomial(&poly_primitive);
    let primitive = primitive.add(&polynomial).ok_or(Failure::Inconsistent)?;
    let numerator = field::add(&proper, &field::mul(&rest, &f.den));
    let remainder = Frac::new(&numerator, &f.den).ok_or(Failure::Inconsistent)?;
    Ok(ScalarReduction { primitive, remainder })
}

fn reduce_polynomial(
    mut p: QPoly,
    curve: &Curve<'_>,
) -> Result<(QPoly, QPoly), Failure> {
    let degree = curve.q.len() - 1;
    let lead = curve.q.last().ok_or(Failure::Inconsistent)?;
    let mut primitive = vec![BigRational::zero(); p.len().saturating_sub(degree - 1)];
    while let Some(n) = field::degree(&p).filter(|&n| n >= degree - 1) {
        checkpoint()?;
        let exponent = n - (degree - 1);
        let pivot = lead * (integer(exponent) + integer(degree) / integer(2));
        let coefficient = p.last().ok_or(Failure::Inconsistent)? / pivot;
        primitive[exponent] = coefficient.clone();
        let shift = exponent.saturating_sub(1);
        let q = field::scale(curve.q, &integer(exponent));
        let tail = if exponent == 0 {
            curve.half_derivative.clone()
        } else {
            let shifted = std::iter::once(BigRational::zero())
                .chain(curve.half_derivative.iter().cloned())
                .collect::<Vec<_>>();
            field::add(&q, &shifted)
        };
        for (value, contribution) in p[shift..].iter_mut().zip(tail) {
            *value -= &coefficient * contribution;
        }
        if p.last().is_none_or(|value| !value.is_zero()) {
            return Err(Failure::Inconsistent);
        }
        while p.last().is_some_and(Zero::is_zero) {
            p.pop();
        }
    }
    Ok((primitive, p))
}

/// Reuse the two scalar reductions for ordinary differentiation in Q(x,y).
/// For f = a + b y, the numerator of the odd differential in dx/y is b D.
/// Recompose in the input basis and replay d/dx independently before export.
pub(super) fn reduce_algebraic(
    d: &[BigRational],
    input: &Element,
) -> Option<(Element, Element)> {
    let curve = Curve::new(d).ok()?;
    check(input).ok()?;
    let even = reduce_scalar(input.a.clone(), None).ok()?;
    let odd = reduce_scalar(input.b.scale_poly(d)?, Some(&curve)).ok()?;
    let primitive = Element {
        a: even.primitive,
        b: odd.primitive,
    };
    let remainder = Element {
        a: even.remainder,
        b: odd.remainder.div(&Frac::polynomial(d))?,
    };
    check(&primitive).ok()?;
    check(&remainder).ok()?;
    let reconstructed = element_derivative(&primitive, d)?.add(&remainder)?;
    (&reconstructed == input).then_some((primitive, remainder))
}

fn coefficient(
    poly: &[Element],
    i: usize,
) -> Element {
    poly.get(i).cloned().unwrap_or_else(Element::zero)
}

fn derivative_coefficient(
    curve: &Curve<'_>,
    primitive: &[Element],
    i: usize,
) -> Option<Element> {
    // An independent check through the existing d/dt on the quadratic
    // function field, followed by multiplication by y and the z term.
    let dy = element_derivative(&coefficient(primitive, i), curve.q)?;
    let next = coefficient(primitive, i + 1);
    let scale = [integer(i + 1)];
    Some(Element {
        a: dy.b.scale_poly(curve.q)?.add(&next.a.scale_poly(&scale)?)?,
        b: dy.a.add(&next.b.scale_poly(&scale)?)?,
    })
}

fn reduce_polynomial_in_z(
    curve: &Curve<'_>,
    input: &[Element],
) -> Result<(Polynomial, Polynomial, AbelianIntegrability), Failure> {
    let mut coefficients = input.to_vec();
    let mut primitive = vec![Element::zero(); input.len() + 1];
    let mut remainder = vec![Element::zero(); input.len()];
    let mut polynomial_degree = 0;
    for i in (0..input.len()).rev() {
        checkpoint()?;
        let Element { a, b } = std::mem::replace(&mut coefficients[i], Element::zero());
        let even = reduce_scalar(a, Some(curve))?;
        let odd = reduce_scalar(b, None)?;
        let part = Element {
            a: odd.primitive,
            b: even.primitive,
        };
        check(&part)?;

        let (polynomial, _) =
            field::divrem(&even.remainder.num, &even.remainder.den).ok_or(Failure::Inconsistent)?;
        polynomial_degree = polynomial_degree.max(field::degree(&polynomial).unwrap_or(0));
        let constant = polynomial
            .first()
            .cloned()
            .unwrap_or_else(BigRational::zero);
        primitive[i + 1].a = primitive[i + 1]
            .a
            .add(&Frac::constant(&constant / integer(i + 1)))
            .ok_or(Failure::Inconsistent)?;
        primitive[i] = part;
        let even_rest = even
            .remainder
            .sub(&Frac::constant(constant))
            .ok_or(Failure::Inconsistent)?;
        remainder[i] = Element {
            a: even_rest,
            b: odd.remainder,
        };
        check(&remainder[i])?;

        if i > 0 {
            let scale = [integer(i)];
            let lower = &mut coefficients[i - 1];
            let correction = Element {
                a: primitive[i]
                    .a
                    .scale_poly(&scale)
                    .ok_or(Failure::Inconsistent)?,
                b: primitive[i]
                    .b
                    .scale_poly(&scale)
                    .ok_or(Failure::Inconsistent)?,
            };
            *lower = lower.sub(&correction).ok_or(Failure::Inconsistent)?;
            check(lower)?;
        }
    }

    for (i, expected) in input
        .iter()
        .chain(std::iter::once(&Element::zero()))
        .enumerate()
    {
        checkpoint()?;
        let derivative =
            derivative_coefficient(curve, &primitive, i).ok_or(Failure::Inconsistent)?;
        let reconstructed = derivative
            .add(&coefficient(&remainder, i))
            .ok_or(Failure::Inconsistent)?;
        if &reconstructed != expected {
            return Err(Failure::Inconsistent);
        }
    }
    let curve_degree = curve.q.len() - 1;
    let status = if remainder.iter().all(|p| p.a.is_zero() && p.b.is_zero()) {
        AbelianIntegrability::Exact
    } else if 2 * (polynomial_degree + 1) > curve_degree {
        AbelianIntegrability::NonElementary {
            polynomial_degree,
            curve_degree,
        }
    } else {
        AbelianIntegrability::NoRationalPrimitive
    };
    Ok((primitive, remainder, status))
}

/// Reduces a parsed graph term and constructs the two verified expressions.
pub fn reduce_term(
    graph: &mut Graph,
    integrand: NodeId,
    z: NodeId,
    t: NodeId,
    y: NodeId,
    q: NodeId,
) -> Result<(NodeId, NodeId, AbelianIntegrability), AbelianReductionError> {
    checkpoint()?;
    let variables = [z, t, y];
    if z == t || z == y || t == y || variables.iter().any(|&id| graph.symbol_of(id).is_none()) {
        return Err(Failure::InvalidCoordinates);
    }
    let (num, den) =
        crate::rules::poly::rational_function_in(graph, q, t).ok_or(Failure::InvalidCurve)?;
    let [denominator] = den.as_slice() else {
        return Err(Failure::InvalidCurve);
    };
    if denominator.is_zero() {
        return Err(Failure::InvalidCurve);
    }
    let q = if denominator.is_one() {
        num
    } else {
        field::scale(&num, &denominator.recip())
    };
    if q.len() < 4 {
        return Err(Failure::InvalidCurve);
    }
    let curve = Curve::new(&q)?;
    let input = syntax::parse(graph, integrand, variables, &curve)?;
    let (primitive, remainder, status) = reduce_polynomial_in_z(&curve, &input)?;
    Ok((
        syntax::emit(graph, variables, &primitive),
        syntax::emit(graph, variables, &remainder),
        status,
    ))
}
