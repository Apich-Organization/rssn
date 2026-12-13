//! Independent residue directions over a common effective constant field.
//! Each direction is projected to a rational logarithmic differential
//! on the same curve. Finite reductions and Riemann--Roch then apply
//! without making a separate choice of conjugate for each residue.

use super::super::super::Layer;
use super::super::super::Q;
use super::super::super::Value;
use super::super::super::mapping::DifferentialMap;
use super::super::Exact;
use super::super::Field;
use super::super::FieldError;
use super::super::Polynomial;
use super::super::ResidueAlgebra;
use super::super::checkpoint;
use super::super::normal;
use super::super::poly;
use super::Geometry;
use super::PrincipalObstruction;
use super::ResultKind;
use super::analyze as analyze_rational;
use crate::rules::calculus::risch::elem::Coeff;
use crate::rules::calculus::trager;

pub(in super::super::super) struct RelativeLogarithm {
    pub(in super::super::super) coefficient: Value,
    pub(in super::super::super) argument: Value,
}

pub(in super::super::super) enum Decision {
    Principal {
        constant_field: Field,
        modulus: Vec<Q>,
        embedding: DifferentialMap,
        logarithms: Vec<RelativeLogarithm>,
        derivative: Value,
        remainder: Box<Value>,
    },
    Obstruction(Box<Obstruction>),
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super::super) struct Obstruction {
    split: SplittingProof,
    direction: usize,
    principal: PrincipalObstruction,
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct SplittingProof {
    modulus: Vec<Q>,
    original: Vec<Q>,
    roots: Vec<Vec<Vec<Q>>>,
}

impl Obstruction {
    pub(in super::super::super) fn check(
        &self,
        source: &Value,
    ) -> Exact<bool> {
        let Some(geometry) = Geometry::new(source)? else {
            return Ok(false);
        };
        let Some(extended) = Projected::new(geometry, &self.split)? else {
            return Ok(false);
        };
        if self.direction >= self.split.modulus.len().saturating_sub(1) {
            return Ok(false);
        }
        self.principal.check(&extended.direction(self.direction)?)
    }
}

pub(in super::super::super) fn analyze(source: &Value) -> Exact<Option<Decision>> {
    let Some(geometry) = Geometry::new(source)? else {
        return Ok(None);
    };
    let Some(proof) = split(&geometry)? else {
        return Ok(None);
    };
    let Some(extended) = Projected::new(geometry, &proof)? else {
        return Ok(None);
    };
    let mut logarithms = Vec::new();
    let mut derivative = Value::zero();
    let rank = proof.modulus.len() - 1;
    let generator = extended.constants.generator()?;
    let mut weight = Value::one();
    let mut unfinished = false;
    for index in 0..rank {
        checkpoint()?;
        let direction = extended.direction(index)?;
        if !direction.is_zero() {
            let local = if direction.field() == Some(&extended.field) {
                match analyze_rational(&direction)? {
                    | Some(ResultKind::Principal {
                        logarithm, argument, ..
                    }) => {
                        Some(vec![RelativeLogarithm {
                            coefficient: logarithm,
                            argument,
                        }])
                    },
                    | Some(ResultKind::Obstruction(principal)) => {
                        return Ok(Some(Decision::Obstruction(Box::new(Obstruction {
                            split: proof,
                            direction: index,
                            principal,
                        }))));
                    },
                    | None => None,
                }
            } else {
                // A direction constant on each algebraic fiber can be
                // represented by logarithms in the base rational layer.
                rational_direction(&direction)?
            };
            if let Some(local) = local {
                for logarithm in local {
                    let coefficient = weight.product(&logarithm.coefficient)?;
                    let argument = logarithm.argument;
                    derivative = derivative.sum(
                        &coefficient.product(&argument.differential()?.quotient(&argument)?)?,
                    )?;
                    logarithms.push(RelativeLogarithm {
                        coefficient,
                        argument,
                    });
                }
            } else {
                unfinished = true;
            }
        }
        weight = weight.product(&generator)?;
    }
    if unfinished || logarithms.is_empty() {
        return Ok(None);
    }
    let remainder = extended.map.apply(source)?.difference(&derivative)?;
    Ok(Some(Decision::Principal {
        constant_field: extended.constants,
        modulus: proof.modulus,
        embedding: extended.map,
        logarithms,
        derivative,
        remainder: Box::new(remainder),
    }))
}

fn rational_direction(direction: &Value) -> Exact<Option<Vec<RelativeLogarithm>>> {
    let Some(reduction) = normal::reduce(direction)? else {
        return Ok(None);
    };
    let field = direction.field().ok_or(FieldError::PresentationMismatch)?;
    let mut logs = Vec::new();
    for pole in &reduction.poles {
        let Some((terms, _)) = super::super::super::residues::logarithms(field, pole)? else {
            return Ok(None);
        };
        logs.extend(terms.into_iter().map(|term| {
            RelativeLogarithm {
                coefficient: term.weight,
                argument: term.argument,
            }
        }));
    }
    Ok(Some(logs))
}

fn split(geometry: &Geometry<'_>) -> Exact<Option<SplittingProof>> {
    let constants = geometry.field.constant_field();
    let modulus = match constants.0.as_ref() {
        | Layer::Rationals => vec![Q::zero(), Q::one()],
        | Layer::Algebraic {
            defining,
            number_field: true,
            ..
        } => {
            defining
                .iter()
                .map(Value::as_q)
                .collect::<Option<Vec<_>>>()
                .ok_or(FieldError::InvalidRelation)?
        },
        | _ => return Err(FieldError::InvalidRelation),
    };
    let mut equations = Vec::new();
    for (_, algebra) in &geometry.fibers {
        let Some(characteristic) = squarefree_characteristic(algebra)? else {
            return Ok(None);
        };
        let Some(coordinates) = characteristic
            .iter()
            .map(|coefficient| constant_coordinates(&constants, coefficient))
            .collect::<Option<Vec<_>>>()
        else {
            return Ok(None);
        };
        equations.push(coordinates);
    }
    let Some(result) = trager::split_constant_polynomials(&modulus, &equations, 24) else {
        return Ok(None);
    };
    if result.modulus.len() <= 2 {
        return Ok(None);
    }
    Ok(Some(SplittingProof {
        modulus: result.modulus,
        original: result.original,
        roots: result.roots,
    }))
}

fn constant_coordinates(
    field: &Field,
    value: &Value,
) -> Option<Vec<Q>> {
    match &value.0 {
        | super::super::super::Form::Rational(r) => Some(vec![r.clone()]),
        | super::super::super::Form::Algebraic {
            field: owner,
            coefficients,
        } if owner == field => coefficients.iter().map(Value::as_q).collect(),
        | _ => None,
    }
}

fn squarefree_characteristic(algebra: &ResidueAlgebra) -> Exact<Option<Polynomial>> {
    let mut characteristic = vec![Value::one()];
    algebra.characteristic_prefix(algebra.dimension(), |_, coefficient| {
        if !coefficient.differential()?.is_zero() {
            return Ok(false);
        }
        characteristic.push(coefficient.clone());
        Ok(true)
    })?;
    if characteristic.len() != algebra.dimension() + 1 {
        return Ok(None);
    }
    characteristic.reverse();
    let repeated = normal::gcd(&characteristic, &poly::formal_derivative(&characteristic))?;
    normal::divide(&characteristic, &repeated).map(Some)
}

struct Projected {
    field: Field,
    base: Field,
    constants: Field,
    map: DifferentialMap,
    fibers: Vec<ProjectedFiber>,
}

struct ProjectedFiber {
    factor: Polynomial,
    projectors: Vec<(Vec<Q>, Vec<Polynomial>)>,
}

impl Projected {
    fn new(
        geometry: Geometry<'_>,
        proof: &SplittingProof,
    ) -> Exact<Option<Self>> {
        if geometry.fibers.len() != proof.roots.len() || proof.modulus.len() <= 2 {
            return Ok(None);
        }
        let source_constants = geometry.field.constant_field();
        let constants = Field::number_field(&proof.modulus)?;
        let constant = |coordinates: &[Q]| {
            constants.coefficients(coordinates.iter().map(Value::from_q).collect())
        };
        let original = if source_constants == Field::rationals() {
            None
        } else {
            Some(constant(&proof.original)?)
        };
        let (field, map) = geometry.field.extend_constants(&constants, original)?;
        let base = field
            .base()
            .ok_or(FieldError::PresentationMismatch)?
            .clone();
        let mut fibers = Vec::new();
        for ((factor, old), roots) in geometry.fibers.into_iter().zip(&proof.roots) {
            checkpoint()?;
            let lift = |coefficients: &[Value]| {
                coefficients
                    .iter()
                    .map(|coefficient| map.apply(coefficient))
                    .collect::<Exact<Vec<_>>>()
            };
            let factor = lift(&factor)?;
            let Some(polynomial) = squarefree_characteristic(&old)? else {
                return Ok(None);
            };
            let roots = roots
                .iter()
                .map(|coordinates| constant(coordinates))
                .collect::<Exact<Vec<_>>>()?;
            let product = roots.iter().fold(vec![Value::one()], |p, root| {
                poly::mul(&p, &[root.neg(), Value::one()])
            });
            if lift(&polynomial)? != product {
                return Ok(None);
            }
            let lift_rows =
                |rows: Vec<Polynomial>| rows.iter().map(|row| lift(row)).collect::<Exact<Vec<_>>>();
            let algebra = ResidueAlgebra {
                factor: factor.clone(),
                defining: lift_rows(old.defining)?,
                residue: lift_rows(old.residue)?,
            };
            let mut projectors = Vec::new();
            let mut sum = vec![Vec::new(); algebra.residue.len()];
            for root in &roots {
                let mut projector = vec![Vec::new(); algebra.residue.len()];
                projector[0] = vec![Value::one()];
                for other in &roots {
                    if root == other {
                        continue;
                    }
                    let inverse = root.difference(other)?.reciprocal()?;
                    let mut factor = algebra.residue.clone();
                    factor[0] = poly::sub(&factor[0], std::slice::from_ref(other));
                    for component in &mut factor {
                        *component = poly::scale(component, &inverse);
                    }
                    projector = algebra.product(&projector, &factor)?;
                }
                if algebra.product(&projector, &projector)? != projector {
                    return Err(FieldError::Arithmetic);
                }
                for (sum, component) in sum.iter_mut().zip(&projector) {
                    *sum = poly::add(sum, component);
                }
                let coordinates =
                    constant_coordinates(&constants, root).ok_or(FieldError::InvalidRelation)?;
                projectors.push((coordinates, projector));
            }
            if sum[0] != [Value::one()] || sum.iter().skip(1).any(|p| !p.is_empty()) {
                return Err(FieldError::Arithmetic);
            }
            fibers.push(ProjectedFiber { factor, projectors });
        }
        Ok(Some(Self {
            field,
            base,
            constants,
            map,
            fibers,
        }))
    }

    fn direction(
        &self,
        index: usize,
    ) -> Exact<Value> {
        let mut output = Value::zero();
        for fiber in &self.fibers {
            checkpoint()?;
            let Some((_, starting)) = fiber.projectors.first() else {
                return Err(FieldError::InvalidRelation);
            };
            let mut residue = vec![Vec::new(); starting.len()];
            for (coordinates, projector) in &fiber.projectors {
                let Some(coefficient) = coordinates
                    .get(index)
                    .filter(|coefficient| **coefficient != Q::zero())
                else {
                    continue;
                };
                let coefficient = Value::from_q(coefficient);
                for (sum, component) in residue.iter_mut().zip(projector) {
                    *sum = poly::add(sum, &poly::scale(component, &coefficient));
                }
            }
            let p = self
                .base
                .fraction(fiber.factor.clone(), vec![Value::one()])?;
            let residue = residue
                .into_iter()
                .map(|coefficient| self.base.fraction(coefficient, vec![Value::one()]))
                .collect::<Exact<Vec<_>>>()?;
            let coefficient = self.field.coefficients(residue)?;
            output = output.sum(&coefficient.product(&p.differential()?.quotient(&p)?)?)?;
        }
        Ok(output)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn integer(value: i64) -> Value {
        Value::from_q(&Q::from_integer(value.into()))
    }

    #[test]
    fn determines_two_independent_residue_directions_over_one_relative_model() {
        let constants =
            Field::number_field(&[-Q::from_integer(2.into()), Q::zero(), Q::one()]).unwrap();
        let a = constants.generator().unwrap();
        let x_field = constants.variable().unwrap();
        let x = x_field.generator().unwrap();
        let t_field = x_field.primitive(x.reciprocal().unwrap()).unwrap();
        let t = t_field.generator().unwrap();
        let h = t
            .power(3)
            .unwrap()
            .sum(&x.product(&t).unwrap())
            .unwrap()
            .sum(&Value::one())
            .unwrap();
        let y_field = t_field
            .algebraic(vec![h.neg(), Value::zero(), Value::one()])
            .unwrap();
        let y = y_field.generator().unwrap();
        let first = y.difference(&Value::one()).unwrap();
        let second = y.difference(&integer(2)).unwrap();
        let source = first
            .differential()
            .unwrap()
            .quotient(&first)
            .unwrap()
            .sum(
                &a.product(&second.differential().unwrap().quotient(&second).unwrap())
                    .unwrap(),
            )
            .unwrap();
        let Decision::Principal {
            embedding,
            logarithms,
            derivative,
            remainder,
            ..
        } = analyze(&source).unwrap().unwrap()
        else {
            panic!("expected both principal directions");
        };
        assert_eq!(logarithms.len(), 2);
        assert_eq!(
            embedding.apply(&source).unwrap(),
            derivative.sum(&remainder).unwrap()
        );
        assert!(remainder.is_zero());
    }

    #[test]
    fn a_nonprincipal_relative_direction_can_require_a_new_constant_field() {
        let x_field = Field::rationals().variable().unwrap();
        let x = x_field.generator().unwrap();
        let t_field = x_field.primitive(x.reciprocal().unwrap()).unwrap();
        let t = t_field.generator().unwrap();
        let p = t.difference(&integer(3)).unwrap();
        let h = t
            .power(3)
            .unwrap()
            .sum(&x.product(&p).unwrap())
            .unwrap()
            .difference(&integer(25))
            .unwrap();
        let y_field = t_field
            .algebraic(vec![h.neg(), Value::zero(), Value::one()])
            .unwrap();
        let y = y_field.generator().unwrap();
        let source = t
            .differential()
            .unwrap()
            .quotient(&p.product(&y).unwrap())
            .unwrap();
        let Decision::Obstruction(proof) = analyze(&source).unwrap().unwrap() else {
            panic!("expected a non-torsion divisor direction");
        };
        assert_eq!(proof.split.modulus.len(), 3);
        assert!(proof.check(&source).unwrap());
        let alternate = t.differential().unwrap().quotient(&p).unwrap();
        assert!(!proof.check(&alternate).unwrap());
    }
}
