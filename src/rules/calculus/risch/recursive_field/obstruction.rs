//! Independent replay for a nonconstant normal residue in an admitted
//! recursive tower. No local or degree search is needed to verify the
//! stored finite place, differential reduction, or minimal polynomial.

use super::super::elem::Coeff;
use super::Exact;
use super::Field;
use super::FieldError;
use super::Form;
use super::Layer;
use super::Monomial;
use super::Polynomial;
use super::Q;
use super::Value;
use super::admission::Admission;
use super::admission::SimplePlace;
use super::arithmetic::differential_polynomial;
use super::normal;
use super::poly;
use super::residues::ResiduePolynomial;

#[derive(Clone, Debug)]
pub(in crate::rules::calculus) struct NormalObstruction {
    statement: Statement,
    field: Field,
    admission: Admission,
    source: Value,
    residue: LocalWitness,
}

#[derive(Clone, Debug)]
enum LocalWitness {
    Normal {
        exact: Value,
        remainder: Value,
        factor: Polynomial,
        polynomial: ResiduePolynomial,
    },
    Relative(super::relative_residue::Witness),
}

impl PartialEq for NormalObstruction {
    fn eq(
        &self,
        other: &Self,
    ) -> bool {
        self.statement == other.statement
    }
}

impl Eq for NormalObstruction {}

impl NormalObstruction {
    #[cfg(test)]
    pub(super) fn prove(source: &Value) -> Exact<Option<Self>> {
        let normal = normal::reduce(source)?;
        let relative = if normal.is_none() {
            super::relative_residue::reduce(source)?
        } else {
            None
        };
        Self::prove_reduced(source, normal.as_ref(), relative.as_ref())
    }

    pub(super) fn prove_reduced(
        source: &Value,
        normal: Option<&normal::NormalReduction>,
        relative: Option<&super::polar_rde::Reduction>,
    ) -> Exact<Option<Self>> {
        let Some(field) = source.field() else {
            return Ok(None);
        };
        let mut witness = None;
        if let Some(reduction) = normal {
            for pole in &reduction.poles {
                let polynomial = ResiduePolynomial::derive(pole)?;
                if !polynomial.constants_only()? {
                    witness = Some(LocalWitness::Normal {
                        exact: reduction.exact.clone(),
                        remainder: reduction.remainder.clone(),
                        factor: pole.factor.clone(),
                        polynomial,
                    });
                    break;
                }
            }
        } else {
            witness = super::relative_residue::Witness::prove_reduced(source, relative)?
                .map(LocalWitness::Relative);
        }
        let Some(residue) = witness else {
            return Ok(None);
        };
        let Some(admission) = Admission::prove(field)? else {
            return Ok(None);
        };
        let proof = Self {
            statement: Statement::capture(field, source)?,
            field: field.clone(),
            admission,
            source: source.clone(),
            residue,
        };
        if !proof.check_local()? {
            return Err(FieldError::Arithmetic);
        }
        Ok(Some(proof))
    }

    pub(super) fn check(
        &self,
        source: &Value,
    ) -> Exact<bool> {
        let Some(field) = source.field() else {
            return Ok(false);
        };
        if Statement::capture(field, source)? != self.statement {
            return Ok(false);
        }
        self.check_local()
    }

    fn check_local(&self) -> Exact<bool> {
        if !self.admission.check(&self.field)? {
            return Ok(false);
        }
        let LocalWitness::Normal {
            exact,
            remainder,
            factor,
            polynomial,
        } = &self.residue
        else {
            let LocalWitness::Relative(witness) = &self.residue else {
                return Ok(false);
            };
            return witness.check(&self.source);
        };
        if exact.differential()?.sum(remainder)? != self.source {
            return Ok(false);
        }
        let place = SimplePlace::squarefree(factor.clone());
        if !place.check_normal(&self.field, remainder)? {
            return Ok(false);
        }
        let Form::Fraction {
            numerator,
            denominator,
            ..
        } = &remainder.0
        else {
            return Ok(false);
        };
        let numerator = normal::component(numerator, denominator, factor)?;
        let slope = differential_polynomial(factor, &self.field.alpha_derivative()?)?;
        let inverse = poly::inverse_mod(&slope, factor).ok_or(FieldError::Arithmetic)?;
        let residue = normal::remainder_mod(&poly::mul(&numerator, &inverse), factor)?;
        let pole = normal::NormalPole {
            factor: factor.clone(),
            numerator,
            residue,
        };
        Ok(polynomial.check(&pole)? && !polynomial.constants_only()?)
    }
}

/// The exact residual and its relative divisor replay are bound to the
/// original differential statement, including any removed principal part.
#[derive(Clone, Debug)]
pub(in crate::rules::calculus) struct RelativePrincipalObstruction {
    statement: Statement,
    source: Value,
    exact: Value,
    remainder: Value,
    proof: PrincipalWitness,
}

#[derive(Clone, Debug)]
pub(super) enum PrincipalWitness {
    Rational(super::relative_residue::divisor::PrincipalObstruction),
    Extended(Box<super::relative_residue::divisor::multi::Obstruction>),
}

impl PartialEq for RelativePrincipalObstruction {
    fn eq(
        &self,
        other: &Self,
    ) -> bool {
        self.statement == other.statement
    }
}

impl Eq for RelativePrincipalObstruction {}

impl RelativePrincipalObstruction {
    pub(super) fn new(
        source: &Value,
        exact: Value,
        remainder: Value,
        proof: PrincipalWitness,
    ) -> Exact<Self> {
        let field = source.field().ok_or(FieldError::PresentationMismatch)?;
        if exact.differential()?.sum(&remainder)? != *source {
            return Err(FieldError::Arithmetic);
        }
        Ok(Self {
            statement: Statement::capture(field, source)?,
            source: source.clone(),
            exact,
            remainder,
            proof,
        })
    }

    pub(super) fn check(
        &self,
        input: &Value,
    ) -> Exact<bool> {
        let Some(field) = input.field() else {
            return Ok(false);
        };
        if Statement::capture(field, input)? != self.statement
            || self.exact.differential()?.sum(&self.remainder)? != self.source
        {
            return Ok(false);
        }
        match &self.proof {
            | PrincipalWitness::Rational(proof) => proof.check(&self.remainder),
            | PrincipalWitness::Extended(proof) => proof.check(&self.remainder),
        }
    }
}

/// Canonical coordinates bind the evidence to a differential statement
/// across graphs. Field identity during arithmetic remains pointer-based.
#[derive(Clone, Debug, Eq, PartialEq)]
struct Statement {
    layers: Vec<LayerData>,
    value: Coordinates,
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum LayerData {
    RationalFunction(Monomial, Coordinates),
    Algebraic(Vec<Coordinates>, bool),
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum Coordinates {
    Rational(Q),
    Fraction(usize, Vec<Coordinates>, Vec<Coordinates>),
    Algebraic(usize, Vec<Coordinates>),
}

impl Statement {
    fn capture(
        field: &Field,
        source: &Value,
    ) -> Exact<Self> {
        let layers = super::mapping::generators(field);
        let signature = layers
            .iter()
            .map(|field| {
                match field.0.as_ref() {
                    | Layer::RationalFunction { rate, kind, .. } => {
                        Ok(LayerData::RationalFunction(
                            *kind,
                            Coordinates::capture(&layers, rate)?,
                        ))
                    },
                    | Layer::Algebraic {
                        defining,
                        number_field,
                        ..
                    } => {
                        let coefficients = defining
                            .iter()
                            .map(|value| Coordinates::capture(&layers, value))
                            .collect::<Exact<Vec<_>>>()?;
                        Ok(LayerData::Algebraic(coefficients, *number_field))
                    },
                    | Layer::Rationals => Err(FieldError::InvalidRelation),
                }
            })
            .collect::<Exact<Vec<_>>>()?;
        Ok(Self {
            layers: signature,
            value: Coordinates::capture(&layers, source)?,
        })
    }
}

impl Coordinates {
    fn capture(
        layers: &[Field],
        value: &Value,
    ) -> Exact<Self> {
        let index = |field: &Field| {
            layers
                .iter()
                .position(|candidate| candidate == field)
                .ok_or(FieldError::PresentationMismatch)
        };
        let capture = |polynomial: &[Value]| {
            polynomial
                .iter()
                .map(|value| Self::capture(layers, value))
                .collect::<Exact<Vec<_>>>()
        };
        match &value.0 {
            | Form::Rational(r) => Ok(Self::Rational(r.clone())),
            | Form::Fraction {
                field,
                numerator,
                denominator,
            } => {
                Ok(Self::Fraction(
                    index(field)?,
                    capture(numerator)?,
                    capture(denominator)?,
                ))
            },
            | Form::Algebraic { field, coefficients } => {
                Ok(Self::Algebraic(index(field)?, capture(coefficients)?))
            },
            | Form::Unfinished(error) => Err(*error),
        }
    }
}

/// A forced rational differential equation in a nonconstant mode. Once
/// normal poles have been removed, Liouville logarithms contribute only
/// to the constant mode at the two special places of an exponential, or
/// to degree zero at infinity of a primitive.
#[derive(Clone, Debug)]
pub(in crate::rules::calculus) struct MonomialObstruction {
    statement: Statement,
    admission: Admission,
    source: Value,
    exact: Value,
    remainder: Value,
    mode: ForcedMode,
    proof: super::system::ConnectionInconsistency,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum ForcedMode {
    Primitive,
    Exponential(usize),
}

impl PartialEq for MonomialObstruction {
    fn eq(
        &self,
        other: &Self,
    ) -> bool {
        self.statement == other.statement && self.mode == other.mode
    }
}

impl Eq for MonomialObstruction {}

impl MonomialObstruction {
    pub(super) fn prove(
        source: &Value,
        normal: Option<&normal::NormalReduction>,
    ) -> Exact<Option<Self>> {
        let Some(field) = source.field() else {
            return Ok(None);
        };
        let Layer::RationalFunction { base, kind, .. } = field.0.as_ref() else {
            return Ok(None);
        };
        if !matches!(kind, Monomial::Primitive | Monomial::Hyperexponential) {
            return Ok(None);
        }
        let remainder = normal.map_or(source, |reduction| &reduction.remainder);
        let modes = ForcedMode::modes(field, remainder)?;
        if modes.is_empty() {
            return Ok(None);
        }
        let Some(admission) = Admission::prove(field)? else {
            return Ok(None);
        };
        for mode in modes {
            let Some(system) = mode.system(field, remainder)? else {
                continue;
            };
            let Some(proof) = system.prove_inconsistency(base)? else {
                continue;
            };
            return Ok(Some(Self {
                statement: Statement::capture(field, source)?,
                admission,
                source: source.clone(),
                exact: normal.map_or_else(Value::zero, |reduction| reduction.exact.clone()),
                remainder: remainder.clone(),
                mode,
                proof,
            }));
        }
        Ok(None)
    }

    pub(super) fn check(
        &self,
        input: &Value,
    ) -> Exact<bool> {
        let (Some(field), Some(input_field)) = (self.source.field(), input.field()) else {
            return Ok(false);
        };
        let Some(base) = field.base() else {
            return Ok(false);
        };
        if Statement::capture(input_field, input)? != self.statement
            || self.exact.differential()?.sum(&self.remainder)? != self.source
            || !self.admission.check(field)?
        {
            return Ok(false);
        }
        let Some(system) = self.mode.system(field, &self.remainder)? else {
            return Ok(false);
        };
        system.check_inconsistency(base, &self.proof)
    }
}

impl ForcedMode {
    fn modes(
        field: &Field,
        remainder: &Value,
    ) -> Exact<Vec<Self>> {
        use super::arithmetic::fraction_coordinates;
        use crate::rules::calculus::risch::elem::Coeff;

        let (numerator, denominator) = fraction_coordinates(remainder, field);
        let shift = denominator.len().saturating_sub(1);
        let modes = match field.0.as_ref() {
            | Layer::RationalFunction {
                kind: Monomial::Primitive,
                ..
            } if shift == 0 && numerator.len() > 1 => {
                vec![Self::Primitive]
            },
            | Layer::RationalFunction {
                kind: Monomial::Hyperexponential,
                ..
            } if denominator[..shift].iter().all(Coeff::is_zero) => {
                numerator
                    .iter()
                    .enumerate()
                    .filter(|(index, rhs)| *index != shift && !rhs.is_zero())
                    .map(|(index, _)| Self::Exponential(index))
                    .collect()
            },
            | _ => Vec::new(),
        };
        Ok(modes)
    }

    fn system(
        self,
        field: &Field,
        remainder: &Value,
    ) -> Exact<Option<super::system::System>> {
        use super::arithmetic::fraction_coordinates;
        use num_bigint::BigInt;

        if !Self::modes(field, remainder)?.contains(&self) {
            return Ok(None);
        }
        let Layer::RationalFunction { base, rate, .. } = field.0.as_ref() else {
            return Ok(None);
        };
        let (numerator, denominator) = fraction_coordinates(remainder, field);
        let system = match self {
            | Self::Primitive => {
                // In degree d > deg(remainder)+1 the two leading
                // equations would give Dc_d=0 and
                // D(c_(d-1)/c_d)=-d*rate, contrary to admission.
                super::system::primitive_polynomial_system(base, rate, &numerator)?
            },
            | Self::Exponential(index) => {
                let mode =
                    Q::from_integer(BigInt::from(index) + 1 - BigInt::from(denominator.len()));
                let slope = rate.product(&Value::from_q(&mode))?;
                super::system::scalar_system(base, &slope, &numerator[index])?
            },
        };
        Ok(Some(system))
    }
}
