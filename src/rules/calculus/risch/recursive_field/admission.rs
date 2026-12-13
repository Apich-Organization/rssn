//! Geometric and differential conditions needed for negative decisions.
//! Arithmetic over a presentation alone does not establish that the
//! analytic generators are algebraically independent or have the stated
//! constant field. These witnesses establish a recursive subset of the
//! monomial and Kummer admissions using exact local data.

use num_integer::Integer as _;

use super::Exact;
use super::Field;
use super::FieldError;
use super::Form;
use super::Layer;
use super::Monomial;
use super::Polynomial;
use super::Value;
use super::arithmetic::differential_polynomial;
use super::checkpoint;
use super::normal;
use super::poly;
use crate::rules::calculus::risch::elem::Coeff;

#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct Admission(Vec<LayerProof>);

#[derive(Clone, Debug, Eq, PartialEq)]
enum LayerProof {
    Variable,
    NumberField,
    Primitive(SimplePlace),
    Exponential(LogDerivativeExclusion),
    Tangent(LogDerivativeExclusion),
    Eisenstein(SimplePlace),
    Kummer {
        in_denominator: bool,
        place: SimplePlace,
    },
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum LogDerivativeExclusion {
    HighPole(SimplePlace),
    Growth,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct SimplePlace {
    prime_block: Polynomial,
    multiplicity: u32,
}

impl Admission {
    /// A finite chain is admitted when each layer has a witnessed base.
    /// Proofs of local exclusions survive finite algebraic extension of
    /// the tested lower field: trace descends primitives and norm descends
    /// logarithmic derivatives of algebraic elements.
    pub(super) fn prove(field: &Field) -> Exact<Option<Self>> {
        let mut proofs = Vec::new();
        let mut current = field;
        while let Some(previous) = current.base() {
            checkpoint()?;
            let Some(proof) = LayerProof::prove(current)? else {
                return Ok(None);
            };
            proofs.push(proof);
            current = previous;
        }
        let result = Self(proofs);
        if !result.check(field)? {
            return Err(FieldError::InvalidRelation);
        }
        Ok(Some(result))
    }

    pub(super) fn check(
        &self,
        field: &Field,
    ) -> Exact<bool> {
        let mut current = field;
        for proof in &self.0 {
            checkpoint()?;
            if !proof.check(current)? {
                return Ok(false);
            }
            let Some(previous) = current.base() else {
                return Ok(false);
            };
            current = previous;
        }
        Ok(matches!(current.0.as_ref(), Layer::Rationals))
    }
}

impl LayerProof {
    fn prove(field: &Field) -> Exact<Option<Self>> {
        match field.0.as_ref() {
            | Layer::Rationals => Ok(None),
            | Layer::RationalFunction { base, rate, kind, .. } => {
                match kind {
                    | Monomial::Variable => Ok(is_constant_field(base).then_some(Self::Variable)),
                    | Monomial::Primitive => {
                        Ok(normal_pole(base, rate, |order| order == 1)?.map(Self::Primitive))
                    },
                    | Monomial::Hyperexponential => {
                        Ok(LogDerivativeExclusion::prove(base, rate)?.map(Self::Exponential))
                    },
                    | Monomial::Tangent => {
                        Ok(LogDerivativeExclusion::prove(base, rate)?.map(Self::Tangent))
                    },
                }
            },
            | Layer::Algebraic {
                base,
                number_field: true,
                ..
            } if matches!(base.0.as_ref(), Layer::Rationals) => Ok(Some(Self::NumberField)),
            | Layer::Algebraic { base, defining, .. } => {
                let Some((degree, numerator, denominator)) = kummer_coordinates(base, defining)
                else {
                    return Ok(eisenstein(base, defining)?.map(Self::Eisenstein));
                };
                for (in_denominator, polynomial) in [(false, numerator), (true, denominator)] {
                    for (prime_block, multiplicity) in normal::square_free(polynomial)? {
                        if u32::try_from(degree).is_ok_and(|degree| degree.gcd(&multiplicity) == 1)
                        {
                            return Ok(Some(Self::Kummer {
                                in_denominator,
                                place: SimplePlace {
                                    prime_block,
                                    multiplicity,
                                },
                            }));
                        }
                    }
                }
                Ok(None)
            },
        }
    }

    fn check(
        &self,
        field: &Field,
    ) -> Exact<bool> {
        match (self, field.0.as_ref()) {
            | (
                Self::Variable,
                Layer::RationalFunction {
                    base,
                    rate,
                    kind: Monomial::Variable,
                    ..
                },
            ) => Ok(is_constant_field(base) && rate.is_one()),
            | (
                Self::NumberField,
                Layer::Algebraic {
                    base,
                    number_field: true,
                    ..
                },
            ) => Ok(matches!(base.0.as_ref(), Layer::Rationals)),
            | (
                Self::Primitive(place),
                Layer::RationalFunction {
                    base,
                    rate,
                    kind: Monomial::Primitive,
                    ..
                },
            ) => Ok(place.multiplicity == 1 && place.check_normal(base, rate)?),
            | (
                Self::Exponential(proof),
                Layer::RationalFunction {
                    base,
                    rate,
                    kind: Monomial::Hyperexponential,
                    ..
                },
            )
            | (
                Self::Tangent(proof),
                Layer::RationalFunction {
                    base,
                    rate,
                    kind: Monomial::Tangent,
                    ..
                },
            ) => proof.check(base, rate),
            | (Self::Eisenstein(place), Layer::Algebraic { base, defining, .. }) => {
                check_eisenstein(base, defining, place)
            },
            | (
                Self::Kummer {
                    in_denominator,
                    place,
                },
                Layer::Algebraic { base, defining, .. },
            ) => {
                let Some((degree, numerator, denominator)) = kummer_coordinates(base, defining)
                else {
                    return Ok(false);
                };
                let (principal, other) = if *in_denominator {
                    (denominator, numerator)
                } else {
                    (numerator, denominator)
                };
                let coprime_degree =
                    u32::try_from(degree).is_ok_and(|degree| degree.gcd(&place.multiplicity) == 1);
                Ok(coprime_degree && place.check_valuation(principal, other)?)
            },
            | _ => Ok(false),
        }
    }
}

impl LogDerivativeExclusion {
    fn prove(
        base: &Field,
        rate: &Value,
    ) -> Exact<Option<Self>> {
        if has_nonconstant_polynomial_part(base, rate) {
            return Ok(Some(Self::Growth));
        }
        Ok(normal_pole(base, rate, |order| order >= 2)?.map(Self::HighPole))
    }

    fn check(
        &self,
        base: &Field,
        rate: &Value,
    ) -> Exact<bool> {
        match self {
            | Self::Growth => Ok(has_nonconstant_polynomial_part(base, rate)),
            | Self::HighPole(place) => {
                Ok(place.multiplicity >= 2 && place.check_normal(base, rate)?)
            },
        }
    }
}

impl SimplePlace {
    pub(super) const fn squarefree(prime_block: Polynomial) -> Self {
        Self {
            prime_block,
            multiplicity: 1,
        }
    }

    fn check_valuation(
        &self,
        multiple: &[Value],
        coprime: &[Value],
    ) -> Exact<bool> {
        let factor = &self.prime_block;
        if factor.len() < 2
            || self.multiplicity == 0
            || !factor.last().is_some_and(Coeff::is_one)
            || normal::gcd(factor, &poly::formal_derivative(factor))?.len() != 1
            || normal::gcd(factor, coprime)?.len() != 1
        {
            return Ok(false);
        }
        let power = normal::power(factor, self.multiplicity)?;
        let Some(cofactor) = poly::exact_div(multiple, &power) else {
            return Ok(false);
        };
        // Every irreducible factor of this square-free block has the
        // same exact order, even after extending the constants.
        Ok(normal::gcd(factor, &cofactor)?.len() == 1)
    }

    pub(super) fn check_normal(
        &self,
        base: &Field,
        rate: &Value,
    ) -> Exact<bool> {
        let Some((field, numerator, denominator)) = relative_fraction(base, rate) else {
            return Ok(false);
        };
        let slope = differential_polynomial(&self.prime_block, &field.alpha_derivative()?)?;
        Ok(self.check_valuation(denominator, numerator)?
            && normal::gcd(&self.prime_block, &slope)?.len() == 1)
    }
}

fn normal_pole(
    base: &Field,
    rate: &Value,
    accepts: impl Fn(u32) -> bool,
) -> Exact<Option<SimplePlace>> {
    let Some((field, _, denominator)) = relative_fraction(base, rate) else {
        return Ok(None);
    };
    for (block, multiplicity) in normal::square_free(denominator)? {
        if !accepts(multiplicity) {
            continue;
        }
        let slope = differential_polynomial(&block, &field.alpha_derivative()?)?;
        let special = normal::gcd(&block, &slope)?;
        let prime_block = normal::divide(&block, &special)?;
        if prime_block.len() > 1 {
            return Ok(Some(SimplePlace {
                prime_block,
                multiplicity,
            }));
        }
    }
    Ok(None)
}

fn relative_fraction<'a>(
    base: &Field,
    value: &'a Value,
) -> Option<(&'a Field, &'a [Value], &'a [Value])> {
    let Form::Fraction {
        field,
        numerator,
        denominator,
    } = &value.0
    else {
        return None;
    };
    let mut current = base;
    while current != field {
        let Layer::Algebraic { base, .. } = current.0.as_ref() else {
            return None;
        };
        current = base;
    }
    Some((field, numerator, denominator))
}

fn has_nonconstant_polynomial_part(
    base: &Field,
    rate: &Value,
) -> bool {
    let Some((field, numerator, denominator)) = relative_fraction(base, rate) else {
        return false;
    };
    // When deg Dt <= 1, every logarithmic derivative in K(t) has
    // degree <= 0 at infinity. Scaling the rate by a nonzero constant
    // preserves this test, so it also applies to the tangent's 2i*a.
    match field.0.as_ref() {
        | Layer::RationalFunction {
            kind: Monomial::Variable,
            ..
        } => numerator.len() >= denominator.len(),
        | Layer::RationalFunction {
            kind: Monomial::Primitive | Monomial::Hyperexponential,
            ..
        } => numerator.len() > denominator.len(),
        | _ => false,
    }
}

fn kummer_coordinates<'a>(
    base: &Field,
    defining: &'a [Value],
) -> Option<(usize, &'a [Value], &'a [Value])> {
    let (constant, tail) = defining.split_first()?;
    let (_, middle) = tail.split_last()?;
    if !middle.iter().all(Coeff::is_zero) {
        return None;
    }
    let Form::Fraction {
        field,
        numerator,
        denominator,
    } = &constant.0
    else {
        return None;
    };
    // A Kummer cover is geometrically irreducible if one valuation of
    // the radicand is coprime to d: the ramification index in any root
    // field is then divisible by d, so the root field has degree d.
    // The test only uses valuations of the immediate rational layer.
    (field == base).then_some((tail.len(), numerator, denominator))
}

fn eisenstein(
    base: &Field,
    defining: &[Value],
) -> Exact<Option<SimplePlace>> {
    let Some((field, numerator, _)) = defining
        .first()
        .and_then(|value| relative_fraction(base, value))
    else {
        return Ok(None);
    };
    if field != base {
        return Ok(None);
    }
    for (factor, order) in normal::square_free(numerator)? {
        if order == 1 {
            let place = SimplePlace::squarefree(factor);
            if check_eisenstein(base, defining, &place)? {
                return Ok(Some(place));
            }
        }
    }
    Ok(None)
}

/// The exact order-one constant coefficient and the vanishing lower
/// coefficients survive over algebraic extensions of the constants.
/// Eisenstein therefore admits the entire geometric tower cover.
fn check_eisenstein(
    base: &Field,
    defining: &[Value],
    place: &SimplePlace,
) -> Exact<bool> {
    let Some((leading, coefficients)) = defining.split_last() else {
        return Ok(false);
    };
    let Some((constant, others)) = coefficients.split_first() else {
        return Ok(false);
    };
    let Some((field, num, den)) = relative_fraction(base, constant) else {
        return Ok(false);
    };
    if field != base
        || !leading.is_one()
        || place.multiplicity != 1
        || !place.check_valuation(num, den)?
    {
        return Ok(false);
    }
    for coefficient in others {
        if coefficient.is_zero() {
            continue;
        }
        let Some((field, numerator, denominator)) = relative_fraction(base, coefficient) else {
            return Ok(false);
        };
        if field != base
            || poly::exact_div(numerator, &place.prime_block).is_none()
            || normal::gcd(denominator, &place.prime_block)?.len() != 1
        {
            return Ok(false);
        }
    }
    Ok(true)
}

fn is_constant_field(field: &Field) -> bool {
    matches!(
        field.0.as_ref(),
        Layer::Rationals
            | Layer::Algebraic {
                number_field: true,
                ..
            }
    )
}

/// Structure Theorem (Risch-Ax-Rosenlicht) dependency check for hyperexponentials:
/// if `rate == k * r_i` for an existing hyperexponential generator `t_i` (`t_i'/t_i = r_i`)
/// and a nonzero small integer `k`, returns `t_i^k`.
pub(super) fn find_hyperexponential_dependency(
    field: &Field,
    rate: &Value,
) -> Exact<Option<Value>> {
    let mut current = Some(field);
    while let Some(layer) = current {
        if let Layer::RationalFunction {
            rate: layer_rate,
            kind: Monomial::Hyperexponential,
            ..
        } = layer.0.as_ref()
            && !layer_rate.is_zero()
            && let Ok(ratio) = rate.quotient(layer_rate)
            && let Some(q) = ratio.as_q()
            && q.is_integer()
            && let Some(k) = num_traits::ToPrimitive::to_i64(q.numer())
            && k != 0
            && k.abs() <= 12
        {
            return Ok(Some(layer.generator()?.power(k)?));
        }
        current = layer.base();
    }
    Ok(None)
}

/// Structure Theorem dependency check for tangent layers:
/// if `rate == k * r_i` for an existing tangent generator `t_i` (`t_i'/(1+t_i^2) = r_i`)
/// and a nonzero small integer `k`, returns `tan(k * u_i)` as a rational function of `t_i`.
pub(super) fn find_tangent_dependency(
    field: &Field,
    rate: &Value,
) -> Exact<Option<Value>> {
    let mut current = Some(field);
    while let Some(layer) = current {
        if let Layer::RationalFunction {
            rate: layer_rate,
            kind: Monomial::Tangent,
            ..
        } = layer.0.as_ref()
            && !layer_rate.is_zero()
            && let Ok(ratio) = rate.quotient(layer_rate)
            && let Some(q) = ratio.as_q()
            && q.is_integer()
            && let Some(k) = num_traits::ToPrimitive::to_i64(q.numer())
            && k != 0
            && k.abs() <= 8
        {
            let t = layer.generator()?;
            let abs_k = k.unsigned_abs();
            let mut acc = t.clone();
            for _ in 1..abs_k {
                let num = acc.sum(&t)?;
                let den = Value::one().difference(&acc.product(&t)?)?;
                acc = num.quotient(&den)?;
            }
            if k < 0 {
                acc = acc.neg();
            }
            return Ok(Some(acc));
        }
        current = layer.base();
    }
    Ok(None)
}

/// Structure Theorem dependency check for primitive layers:
/// if `rate == c * r_i` for an existing primitive generator `p_i` (`p_i' = r_i`)
/// and `c in Q`, returns `(p_i, c)`.
pub(super) fn find_primitive_dependency(
    field: &Field,
    rate: &Value,
) -> Exact<Option<(Value, super::Q)>> {
    let mut current = Some(field);
    while let Some(layer) = current {
        if let Layer::RationalFunction {
            rate: layer_rate,
            kind: Monomial::Primitive,
            ..
        } = layer.0.as_ref()
            && !layer_rate.is_zero()
            && let Ok(ratio) = rate.quotient(layer_rate)
            && let Some(c) = ratio.as_q()
        {
            return Ok(Some((layer.generator()?, c)));
        }
        current = layer.base();
    }
    Ok(None)
}
