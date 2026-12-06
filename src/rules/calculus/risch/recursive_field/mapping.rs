//! Checked substitution between differential presentations.

use super::Exact;
use super::Field;
use super::FieldError;
use super::Form;
use super::Layer;
use super::Monomial;
use super::Value;
use crate::rules::calculus::risch::elem::Coeff;

/// The map checks every declared relation and every generator derivative.
/// A substitution may send a transcendental generator to an algebraic
/// value. Until an embedding is established separately, applying the map
/// is conditional on the denominators used by the particular value.
pub(in super::super) struct DifferentialMap {
    source: Field,
    target: Field,
    layers: Vec<Field>,
    images: Vec<Value>,
}

impl DifferentialMap {
    pub(in super::super) fn new(
        source: Field,
        target: Field,
        images: Vec<Value>,
    ) -> Exact<Self> {
        Self::build(source, target, images, true)
    }

    fn build(
        source: Field,
        target: Field,
        images: Vec<Value>,
        differential: bool,
    ) -> Exact<Self> {
        let layers = generators(&source);
        if layers.len() != images.len() {
            return Err(FieldError::PresentationMismatch);
        }
        for image in &images {
            target.check(image)?;
        }
        let map = Self {
            source,
            target,
            layers,
            images,
        };
        for (layer, image) in map.layers.iter().zip(&map.images) {
            if let Layer::Algebraic { defining, .. } = layer.0.as_ref()
                && !map.evaluate(defining, image)?.is_zero()
            {
                return Err(FieldError::InvalidRelation);
            }
            if !differential {
                continue;
            }
            let expected = match layer.0.as_ref() {
                | Layer::RationalFunction {
                    rate,
                    kind: Monomial::Hyperexponential,
                    ..
                } => map.apply(rate)?.product(image)?,
                | Layer::RationalFunction {
                    rate,
                    kind: Monomial::Tangent,
                    ..
                } => {
                    map.apply(rate)?
                        .product(&Value::one().sum(&image.power(2)?)?)?
                },
                | Layer::RationalFunction { rate, .. } => map.apply(rate)?,
                | Layer::Algebraic { derivative, .. } => map.evaluate(derivative, image)?,
                | Layer::Rationals => return Err(FieldError::PresentationMismatch),
            };
            if image.differential()? != expected {
                return Err(FieldError::InvalidRelation);
            }
        }
        Ok(map)
    }

    pub(in super::super) fn apply(
        &self,
        value: &Value,
    ) -> Exact<Value> {
        self.source.check(value)?;
        let image = match &value.0 {
            | Form::Rational(_) => value.clone(),
            | Form::Fraction {
                field,
                numerator,
                denominator,
            } => {
                let root = self.image(field)?;
                self.evaluate(numerator, root)?
                    .quotient(&self.evaluate(denominator, root)?)?
            },
            | Form::Algebraic { field, coefficients } => {
                self.evaluate(coefficients, self.image(field)?)?
            },
            | Form::Unfinished(error) => return Err(*error),
        };
        self.target.check(&image)?;
        Ok(image)
    }

    /// A unital map from an independently checked number field is injective.
    pub(in super::super) fn embeds_constant_field(&self) -> bool {
        matches!(
            self.source.0.as_ref(),
            Layer::Rationals
                | Layer::Algebraic {
                    number_field: true,
                    ..
                }
        )
    }

    /// Checks inverse maps on all generators in both directions. The
    /// result is independent of the order or the names in which graphs
    /// happened to present their common field.
    pub(in super::super) fn mutually_inverse(
        &self,
        other: &Self,
    ) -> Exact<bool> {
        if self.source != other.target || self.target != other.source {
            return Ok(false);
        }
        for (map, inverse) in [(self, other), (other, self)] {
            for (layer, image) in map.layers.iter().zip(&map.images) {
                if inverse.apply(image)? != layer.generator()? {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    fn image(
        &self,
        field: &Field,
    ) -> Exact<&Value> {
        self.layers
            .iter()
            .zip(&self.images)
            .find(|(layer, _)| *layer == field)
            .map(|(_, image)| image)
            .ok_or(FieldError::PresentationMismatch)
    }

    fn evaluate(
        &self,
        coefficients: &[Value],
        at: &Value,
    ) -> Exact<Value> {
        coefficients
            .iter()
            .rev()
            .try_fold(Value::zero(), |sum, coefficient| {
                sum.product(at)?.sum(&self.apply(coefficient)?)
            })
    }
}

/// An arithmetic substitution carries no differential implication.
/// Factoring can reorder independent parameters in this representation,
/// even when their original derivatives depended on algebraic layers.
pub(super) struct ArithmeticMap(DifferentialMap);

impl ArithmeticMap {
    pub(super) fn new(
        source: Field,
        target: Field,
        images: Vec<Value>,
    ) -> Exact<Self> {
        DifferentialMap::build(source, target, images, false).map(Self)
    }

    pub(super) fn apply(
        &self,
        value: &Value,
    ) -> Exact<Value> {
        self.0.apply(value)
    }

    pub(super) fn mutually_inverse(
        &self,
        inverse: &Self,
    ) -> Exact<bool> {
        self.0.mutually_inverse(&inverse.0)
    }
}

impl Field {
    /// Replace the constants of the entire tower through the given field
    /// embedding. Algebraic covers are reconstructed as separable
    /// algebras because base extension can split their defining equations.
    pub(super) fn extend_constants(
        &self,
        constants: &Field,
        original_generator: Option<Value>,
    ) -> Exact<(Field, DifferentialMap)> {
        if !is_constant_field(constants) {
            return Err(FieldError::InvalidRelation);
        }
        let layers = generators(self);
        let (old, start, mut images) = match layers.first() {
            | Some(field) if is_constant_field(field) => {
                (
                    field.clone(),
                    1,
                    vec![original_generator.ok_or(FieldError::PresentationMismatch)?],
                )
            },
            | _ if original_generator.is_none() => (Self::rationals(), 0, Vec::new()),
            | _ => return Err(FieldError::PresentationMismatch),
        };
        let mut target = constants.clone();
        let mut map = DifferentialMap::new(old, target.clone(), images.clone())?;
        for source in &layers[start..] {
            target = match source.0.as_ref() {
                | Layer::RationalFunction { rate, kind, .. } => {
                    target.monomial(map.apply(rate)?, *kind)?
                },
                | Layer::Algebraic { defining, .. } => {
                    target.algebraic(
                        defining
                            .iter()
                            .map(|value| map.apply(value))
                            .collect::<Exact<Vec<_>>>()?,
                    )?
                },
                | Layer::Rationals => return Err(FieldError::InvalidRelation),
            };
            images.push(target.generator()?);
            map = DifferentialMap::new(source.clone(), target.clone(), images.clone())?;
        }
        Ok((target, map))
    }

    pub(super) fn constant_field(&self) -> Self {
        let layers = generators(self);
        layers
            .first()
            .filter(|field| is_constant_field(field))
            .cloned()
            .unwrap_or_else(Self::rationals)
    }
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

pub(super) fn generators(field: &Field) -> Vec<Field> {
    let mut reversed = Vec::new();
    let mut current = field;
    while let Some(previous) = current.base() {
        reversed.push(current.clone());
        current = previous;
    }
    reversed.reverse();
    reversed
}
