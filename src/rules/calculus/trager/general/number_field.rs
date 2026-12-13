//! Elementary logarithmic reconstruction with all certified residue
//! directions represented in one exact constant field.

use num_bigint::BigUint;
use num_rational::BigRational as Q;
use num_traits::One;
use num_traits::Zero;

use crate::rules::poly::univariate::QPoly;
use crate::rules::poly::univariate::{
    self,
};

use super::super::super::algebraic_field::Frac;
use super::super::super::algebraic_field::{
    self as rational,
};
use super::super::field::Element;
use super::super::jacobian::HyperellipticModel;
use super::super::jacobian::TorsionBound;
use super::super::jacobian::plane::PlaneModel;
use super::super::jacobian::{
    self,
};
use super::super::logarithms::MAX_MULTIPLE;
use super::super::reduction::Budget;
use super::super::riemann_roch::NumberField;
use super::super::riemann_roch::normalized_places::Curve;
use super::super::riemann_roch::normalized_places::LocalBudget;
use super::super::riemann_roch::normalized_places::residue_directions::Projection;
use super::super::riemann_roch::normalized_places::second_kind::Reduction;
use super::super::riemann_roch::normalized_places::tensor_rr::Arithmetic;
use super::super::riemann_roch::normalized_places::tensor_rr::Prepared;
use super::super::riemann_roch::normalized_places::tensor_rr::Principal;
use super::super::riemann_roch::normalized_places::tensor_rr::TensorFunction;
use super::Evidence;
use super::PlaneIntegration;
use super::PlaneObstruction;
use super::common_field;

pub(in crate::rules::calculus) struct NumberLogarithm {
    pub(in crate::rules::calculus) weight: Vec<Q>,
    /// Coordinates in ascending powers of the constant generator,
    /// each a rational element of the original algebraic function field.
    pub(in crate::rules::calculus) argument: Vec<Vec<Frac>>,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct EvidenceOverConstants {
    reduction: Reduction,
    projection: Projection,
    evidence: Witness,
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum Witness {
    Nonprincipal {
        direction: usize,
        bound: Box<TorsionBound>,
        zero_space: Principal,
    },
    HolomorphicDefect {
        logarithms: Vec<(BigUint, Principal)>,
    },
}

impl EvidenceOverConstants {
    pub(super) fn check(
        &self,
        defining: &[QPoly],
        curve: &Curve,
        input: &Element,
    ) -> Option<bool> {
        let local = LocalBudget::default();
        let algebra = Budget::default();
        if !self.reduction.has_residues() || !self.reduction.check(curve, input, local).ok()? {
            return Some(false);
        }
        let field = self.projection.field();
        let Some(model) = Geometry::new(defining, curve, field) else {
            return Some(false);
        };
        let prepared =
            Prepared::new(curve, self.reduction.residual(), &self.projection, local).ok()?;
        match &self.evidence {
            | Witness::Nonprincipal {
                direction,
                bound,
                zero_space,
            } => {
                let mut count = jacobian::Budget::new(65_536);
                Some(
                    matches!(zero_space, Principal::Empty(_))
                        && model.check(field, bound, &mut count).ok()?
                        && prepared
                            .check(zero_space, *direction, bound.multiplier(), algebra)
                            .ok()?,
                )
            },
            | Witness::HolomorphicDefect { logarithms } => {
                if logarithms.len() != self.projection.directions().len() {
                    return Some(false);
                }
                for (index, (order, logarithm)) in logarithms.iter().enumerate() {
                    if !prepared.check(logarithm, index, order, algebra).ok()? {
                        return Some(false);
                    }
                }
                Some(!verifies(
                    curve,
                    &self.reduction,
                    &self.projection,
                    logarithms,
                    local,
                )?)
            },
        }
    }
}

enum Geometry<'a> {
    Plane(&'a PlaneModel),
    Hyperelliptic(HyperellipticModel),
}

impl<'a> Geometry<'a> {
    fn new(
        defining: &[QPoly],
        curve: &'a Curve,
        field: &NumberField,
    ) -> Option<Self> {
        if let Some(model) = curve.plane_model() {
            return Some(Self::Plane(model));
        }
        let [b, a, leading] = defining else {
            return None;
        };
        if leading.as_slice() != [Q::one()] {
            return None;
        }
        // Completing the square and removing square factors gives the
        // smooth hyperelliptic function field over the same constants.
        let discriminant = univariate::sub(
            &univariate::mul(a, a),
            &rational::scale(b, &Q::from_integer(4.into())),
        );
        let mut h = vec![discriminant.last()?.clone()];
        for (factor, multiplicity) in univariate::square_free(&discriminant) {
            if multiplicity % 2 == 1 {
                h = univariate::mul(&h, &factor);
            }
        }
        let mut budget = jacobian::Budget::new(65_536);
        let h = h.into_iter().map(|value| vec![value]).collect();
        HyperellipticModel::number_field(field.generator().to_vec(), h, &mut budget)
            .ok()
            .map(Self::Hyperelliptic)
    }

    fn bound(
        &self,
        field: &NumberField,
        budget: &mut jacobian::Budget,
    ) -> Result<TorsionBound, jacobian::Error> {
        match self {
            | Self::Plane(model) => model.torsion_bound_over(field, budget),
            | Self::Hyperelliptic(model) => TorsionBound::over_number_field(model, budget),
        }
    }

    fn check(
        &self,
        field: &NumberField,
        bound: &TorsionBound,
        budget: &mut jacobian::Budget,
    ) -> Result<bool, jacobian::Error> {
        match self {
            | Self::Plane(model) => model.check_over(field, bound, budget),
            | Self::Hyperelliptic(model) => bound.check(model, budget),
        }
    }
}

pub(super) fn resolve_logarithm(
    defining: &[QPoly],
    curve: &Curve,
    input: &Element,
    reduction: &Reduction,
    record_obstruction: bool,
    local: LocalBudget,
    algebra: Budget,
) -> Option<PlaneIntegration> {
    let residual = reduction.residual();
    let projection = common_field::project(curve, residual, local)?;
    let field = projection.field();
    let prepared = Prepared::new(curve, residual, &projection, local).ok()?;
    let model = Geometry::new(defining, curve, field);
    let mut bound = None;
    let mut logs = Vec::new();
    let one = BigUint::one();
    for index in 0..projection.directions().len() {
        let first = prepared.solve(index, &one, algebra).ok();
        if let Some(logarithm @ Principal::Found(_)) = first {
            logs.push((one.clone(), logarithm));
            continue;
        }
        let global = bound.get_or_insert_with(|| {
            model
                .as_ref()?
                .bound(field, &mut jacobian::Budget::new(65_536))
                .ok()
        });
        let multiple = global.as_ref().map(TorsionBound::multiplier);
        if let Some((order, logarithm)) = small_logarithm(&prepared, index, multiple, algebra) {
            logs.push((order, logarithm));
            continue;
        }
        let (Some(global), Some(order)) = (global.as_ref(), multiple) else {
            continue;
        };
        let decision = if order.is_one() {
            first
        } else {
            prepared.solve(index, order, algebra).ok()
        };
        match decision {
            | Some(logarithm @ Principal::Found(_)) => logs.push((order.clone(), logarithm)),
            | Some(zero_space @ Principal::Empty(_)) if record_obstruction => {
                let proof = EvidenceOverConstants {
                    reduction: reduction.clone(),
                    projection,
                    evidence: Witness::Nonprincipal {
                        direction: index,
                        bound: Box::new(global.clone()),
                        zero_space,
                    },
                };
                return output_obstruction(defining, input, proof);
            },
            | _ => {},
        }
    }
    if logs.len() != projection.directions().len() {
        return None;
    }
    if !verifies(curve, reduction, &projection, &logs, local)? {
        if !record_obstruction || model.is_none() {
            return None;
        }
        let proof = EvidenceOverConstants {
            reduction: reduction.clone(),
            projection,
            evidence: Witness::HolomorphicDefect { logarithms: logs },
        };
        return output_obstruction(defining, input, proof);
    }
    let logarithms = logs
        .iter()
        .enumerate()
        .map(|(index, (order, principal))| {
            let Principal::Found(logarithm) = principal else {
                return None;
            };
            let weight = projection
                .logarithm_coefficient(index, order)
                .ok()?
                .coordinates()
                .to_vec();
            let argument = argument_coordinates(field, logarithm.argument())?;
            Some(NumberLogarithm { weight, argument })
        })
        .collect::<Option<Vec<_>>>()?;
    Some(PlaneIntegration::NumberFieldSolved {
        exact: reduction.primitive().coefficients().to_vec(),
        field: field.generator().to_vec(),
        logarithms,
    })
}

fn small_logarithm(
    prepared: &Prepared<'_>,
    index: usize,
    multiple: Option<&BigUint>,
    algebra: Budget,
) -> Option<(BigUint, Principal)> {
    for candidate in 2..=MAX_MULTIPLE {
        let candidate = BigUint::try_from(candidate).ok()?;
        if multiple.is_some_and(|order| &candidate >= order || !(order % &candidate).is_zero()) {
            continue;
        }
        if let Ok(logarithm @ Principal::Found(_)) = prepared.solve(index, &candidate, algebra) {
            return Some((candidate, logarithm));
        }
    }
    None
}

fn verifies(
    curve: &Curve,
    reduction: &Reduction,
    projection: &Projection,
    logs: &[(BigUint, Principal)],
    local: LocalBudget,
) -> Option<bool> {
    let logarithms = logs
        .iter()
        .enumerate()
        .map(|(index, (order, principal))| {
            let Principal::Found(logand) = principal else {
                return None;
            };
            Some((
                projection.logarithm_coefficient(index, order).ok()?,
                logand.argument(),
            ))
        })
        .collect::<Option<Vec<_>>>()?;
    Arithmetic::new(curve, projection.field(), local.matrix_entries)
        .ok()?
        .verifies_logarithmic_derivative(reduction.residual(), &logarithms)
        .ok()
}

fn argument_coordinates(
    field: &NumberField,
    argument: &TensorFunction,
) -> Option<Vec<Vec<Frac>>> {
    let degree = field.generator().len() - 1;
    (0..degree)
        .map(|constant_index| {
            argument
                .numerator()
                .iter()
                .map(|coefficients| {
                    let polynomial = coefficients
                        .iter()
                        .map(|value| {
                            value
                                .coordinates()
                                .get(constant_index)
                                .cloned()
                                .unwrap_or_else(Q::zero)
                        })
                        .collect::<QPoly>();
                    Frac::new(&polynomial, argument.denominator())
                })
                .collect::<Option<Vec<_>>>()
        })
        .collect()
}

fn output_obstruction(
    defining: &[QPoly],
    input: &Element,
    proof: EvidenceOverConstants,
) -> Option<PlaneIntegration> {
    let proof = PlaneObstruction {
        defining: defining.to_vec(),
        integrand: input.coefficients().to_vec(),
        evidence: Evidence::OverConstants(Box::new(proof)),
    };
    proof
        .recheck()?
        .then_some(PlaneIntegration::Obstruction(Box::new(proof)))
}

#[cfg(test)]
mod tests {
    use super::super::analyze_plane;
    use super::*;

    fn q(coefs: &[i64]) -> QPoly {
        coefs
            .iter()
            .map(|&coefficient| Q::from_integer(coefficient.into()))
            .collect()
    }

    fn cubic() -> Vec<QPoly> {
        vec![q(&[0, 1]), q(&[-2, 0, -1]), Vec::new(), q(&[1])]
    }

    #[test]
    fn separate_irrational_residues_find_a_common_quartic_field_and_both_logands() {
        let defining = cubic();
        let curve = Curve::new(defining.clone()).unwrap();
        let extension = curve.extension();
        let y = extension.generator();
        let y2 = extension.mul(&y, &y).unwrap();
        let inverse = |n: i64| {
            extension
                .inverse(
                    &extension
                        .sub(
                            &y2,
                            &extension.scalar(Frac::constant(Q::from_integer(n.into()))),
                        )
                        .unwrap(),
                )
                .unwrap()
        };
        let first = extension
            .scale(&inverse(2), &Frac::constant(Q::from_integer(4.into())))
            .unwrap();
        let second = extension
            .scale(&inverse(3), &Frac::constant(Q::from_integer(6.into())))
            .unwrap();
        let residue = extension.add(&first, &second).unwrap();
        let input = extension
            .mul(&extension.derivative(&y).unwrap(), &residue)
            .unwrap();
        let Some(PlaneIntegration::NumberFieldSolved {
            field, logarithms, ..
        }) = analyze_plane(defining, input.coefficients().to_vec(), true)
        else {
            panic!("expected two logands over one constant field");
        };
        assert_eq!(field.len(), 5);
        assert_eq!(logarithms.len(), 2);
    }

    #[test]
    fn nonprincipal_divisor_over_an_irrational_constant_field_has_a_stored_witness() {
        let defining = cubic();
        let coordinates = vec![Frac::zero(), Frac::new(&q(&[1]), &q(&[0, 1])).unwrap()];
        let Some(PlaneIntegration::Obstruction(proof)) =
            analyze_plane(defining.clone(), coordinates.clone(), true)
        else {
            panic!("expected checked nonprincipality after extending constants");
        };
        assert!(matches!(proof.evidence, Evidence::OverConstants(_)));
        assert!(proof.check(&defining, &coordinates));
    }
}
