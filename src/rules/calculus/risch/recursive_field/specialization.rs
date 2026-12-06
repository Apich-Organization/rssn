//! Finite specializations of the arithmetic presentation used by a
//! relative curve. Denominators and separants are units at the chosen
//! closed point. No compatibility with differentiation is asserted.

use num_integer::Integer as _;
use num_traits::ToPrimitive as _;

use crate::kernels::modular::Barrett;
use crate::kernels::number_theory::is_prime_miller_rabin;

use super::Exact;
use super::Field;
use super::FieldError;
use super::Form;
use super::Layer;
use super::Q;
use super::Value;
use super::checkpoint;
use super::mapping::generators;
use super::poly;

#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct Place {
    pub(super) characteristic: u64,
    images: Vec<u64>,
}

impl Place {
    pub(super) fn specialization(
        &self,
        field: &Field,
    ) -> Exact<Option<Specialization>> {
        let layers = generators(field);
        if self.images.len() != layers.len() || !is_prime_miller_rabin(self.characteristic) {
            return Ok(None);
        }
        let modulus = Barrett::new(self.characteristic).ok_or(FieldError::Arithmetic)?;
        let mut map = Specialization {
            modulus,
            characteristic: self.characteristic,
            entries: Vec::new(),
        };
        for (layer, &image) in layers.into_iter().zip(&self.images) {
            if image >= self.characteristic {
                return Ok(None);
            }
            if let Layer::Algebraic { defining, .. } = layer.0.as_ref() {
                let Some(zero) = map.evaluate(defining, image)? else {
                    return Ok(None);
                };
                let Some(separant) = map.evaluate(&poly::formal_derivative(defining), image)?
                else {
                    return Ok(None);
                };
                if zero != 0 || separant == 0 {
                    return Ok(None);
                }
            }
            map.entries.push((layer, image));
        }
        Ok(Some(map))
    }

    /// Visits possible rational residue places of the finitely generated
    /// field, stopping at the first one accepted by the geometric checker.
    /// A finite characteristic or search budget with no suitable place
    /// has no implication about the curve or divisor.
    pub(super) fn find<T>(
        field: &Field,
        characteristic: u64,
        budget: &mut usize,
        mut accept: impl FnMut(&Self, &Specialization) -> Exact<Option<T>>,
    ) -> Exact<Option<T>> {
        if !is_prime_miller_rabin(characteristic) {
            return Ok(None);
        }
        let layers = generators(field);
        let modulus = Barrett::new(characteristic).ok_or(FieldError::Arithmetic)?;
        let mut map = Specialization {
            modulus,
            characteristic,
            entries: Vec::new(),
        };
        let mut place = Self {
            characteristic,
            images: Vec::new(),
        };
        visit(&layers, &mut place, &mut map, budget, &mut accept)
    }
}

pub(super) struct Specialization {
    modulus: Barrett,
    characteristic: u64,
    entries: Vec<(Field, u64)>,
}

impl Specialization {
    pub(super) fn apply(
        &self,
        value: &Value,
    ) -> Exact<Option<u64>> {
        match &value.0 {
            | Form::Rational(r) => Ok(self.rational(r)),
            | Form::Fraction {
                field,
                numerator,
                denominator,
            } => {
                let at = self.image(field)?;
                let Some(n) = self.evaluate(numerator, at)? else {
                    return Ok(None);
                };
                let Some(d) = self.evaluate(denominator, at)? else {
                    return Ok(None);
                };
                Ok(self.inverse(d).map(|d| self.modulus.mul(n, d)))
            },
            | Form::Algebraic { field, coefficients } => {
                self.evaluate(coefficients, self.image(field)?)
            },
            | Form::Unfinished(error) => Err(*error),
        }
    }

    fn image(
        &self,
        field: &Field,
    ) -> Exact<u64> {
        self.entries
            .iter()
            .find(|(candidate, _)| candidate == field)
            .map(|(_, image)| *image)
            .ok_or(FieldError::PresentationMismatch)
    }

    fn evaluate(
        &self,
        polynomial: &[Value],
        at: u64,
    ) -> Exact<Option<u64>> {
        let mut value = 0;
        for coefficient in polynomial.iter().rev() {
            let Some(coefficient) = self.apply(coefficient)? else {
                return Ok(None);
            };
            value = self.modulus.add(self.modulus.mul(value, at), coefficient);
        }
        Ok(Some(value))
    }

    fn rational(
        &self,
        q: &Q,
    ) -> Option<u64> {
        let characteristic = num_bigint::BigInt::from(self.characteristic);
        let n = q.numer().mod_floor(&characteristic).to_u64()?;
        let d = q.denom().mod_floor(&characteristic).to_u64()?;
        self.inverse(d).map(|d| self.modulus.mul(n, d))
    }

    fn inverse(
        &self,
        value: u64,
    ) -> Option<u64> {
        (value != 0).then(|| self.modulus.pow(value, self.characteristic - 2))
    }
}

fn visit<T>(
    layers: &[Field],
    place: &mut Place,
    map: &mut Specialization,
    budget: &mut usize,
    accept: &mut impl FnMut(&Place, &Specialization) -> Exact<Option<T>>,
) -> Exact<Option<T>> {
    let Some((layer, rest)) = layers.split_first() else {
        return accept(place, map);
    };
    for value in 0..place.characteristic {
        checkpoint()?;
        if *budget == 0 {
            return Ok(None);
        }
        *budget -= 1;
        if let Layer::Algebraic { defining, .. } = layer.0.as_ref() {
            if map.evaluate(defining, value)? != Some(0) {
                continue;
            }
            if !map
                .evaluate(&poly::formal_derivative(defining), value)?
                .is_some_and(|slope| slope != 0)
            {
                continue;
            }
        }
        place.images.push(value);
        map.entries.push((layer.clone(), value));
        let result = visit(rest, place, map, budget, accept)?;
        place.images.pop();
        map.entries.pop();
        if result.is_some() {
            return Ok(result);
        }
    }
    Ok(None)
}
