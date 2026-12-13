//! Normalized Hermite reduction and rational-residue integration on
//! explicit algebraic curves. Negative results carry either an exact
//! high-pole/holomorphic certificate, or good reductions and the
//! fixed-multiple principal-divisor zero-space certificate.

mod common_field;
mod number_field;

use crate::graph::Graph;
use crate::graph::NodeId;
use std::collections::HashSet;

use num_bigint::BigInt;
use num_bigint::BigUint;
use num_rational::BigRational as Q;
use num_traits::One;
use num_traits::Zero;

use crate::rules::poly::univariate::QPoly;

use super::super::algebraic_field::Frac;
use super::field::Element;
use super::jacobian::TorsionBound;
use super::jacobian::{
    self,
};
use super::logarithms::MAX_MULTIPLE;
use super::logarithms::residue_unit;
use super::reduction::Budget;
use super::reduction::Exactness;
use super::reduction::exact_primitive;
use super::riemann_roch::normalized_places::Curve;
use super::riemann_roch::normalized_places::Divisor;
use super::riemann_roch::normalized_places::DivisorFiber;
use super::riemann_roch::normalized_places::LocalBudget;
use super::riemann_roch::normalized_places::Principal;
use super::riemann_roch::normalized_places::principal_function;

use super::riemann_roch::normalized_places::second_kind::ElementaryDecision;
use super::riemann_roch::normalized_places::second_kind::NonElementary;
use super::riemann_roch::normalized_places::second_kind::Obstruction;
use super::riemann_roch::normalized_places::second_kind::PolarReduction;
use super::riemann_roch::normalized_places::second_kind::Reduction;
use super::riemann_roch::normalized_places::second_kind::{
    self,
};

#[derive(Clone, Debug, Eq, PartialEq)]
pub(in crate::rules::calculus) struct PlaneObstruction {
    defining: Vec<QPoly>,
    integrand: Vec<Frac>,
    evidence: Evidence,
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum Evidence {
    Nonprincipal {
        bound: Box<TorsionBound>,
        zero_space: Principal,
    },
    SecondKind(NonElementary),
    OverConstants(Box<number_field::EvidenceOverConstants>),
}

impl PlaneObstruction {
    /// Nothing in the proof is a graph identifier. The caller must lower
    /// the request on its selected regular branch before using this check.
    pub(in crate::rules::calculus) fn check(
        &self,
        defining: &[QPoly],
        integrand: &[Frac],
    ) -> bool {
        if self.defining != defining || self.integrand != integrand {
            return false;
        }
        self.recheck().unwrap_or(false)
    }

    pub(in crate::rules::calculus) const fn degree(&self) -> usize {
        self.defining.len() - 1
    }

    fn recheck(&self) -> Option<bool> {
        let curve = Curve::new(self.defining.clone()).ok()?;
        let integrand = curve.extension().element(self.integrand.clone())?;
        self.recheck_in(&curve, &integrand)
    }

    fn recheck_in(
        &self,
        curve: &Curve,
        integrand: &Element,
    ) -> Option<bool> {
        let local = LocalBudget::default();
        let algebra = Budget::default();
        match &self.evidence {
            | Evidence::SecondKind(proof) => proof.check(curve, integrand, algebra, local).ok(),
            | Evidence::OverConstants(proof) => proof.check(&self.defining, curve, integrand),
            | Evidence::Nonprincipal { bound, zero_space } => {
                let model = curve.plane_model()?;
                let (_, divisor) = residue_divisor(curve, integrand, local)?;
                let mut counted = jacobian::Budget::new(65_536);
                Some(
                    matches!(zero_space, Principal::Empty(_))
                        && model.check(bound, &mut counted).ok()?
                        && zero_space
                            .check(curve, &divisor, bound.multiplier(), algebra, local)
                            .ok()?,
                )
            },
        }
    }
}

pub(in crate::rules::calculus) enum PlaneIntegration {
    Solved {
        exact: Vec<Frac>,
        argument: Vec<Frac>,
        weight: Q,
    },
    NumberFieldSolved {
        exact: Vec<Frac>,
        field: Vec<BigInt>,
        logarithms: Vec<number_field::NumberLogarithm>,
    },
    Exact(Vec<Frac>),
    Partial {
        primitive: Vec<Frac>,
        residual: Vec<Frac>,
    },
    Obstruction(Box<PlaneObstruction>),
}

/// Direct lowering for replay and residue classification in Q(x)[Y].
/// This shares the algebraic quotient used by the local place checker.
pub(in crate::rules::calculus) fn explicit_plane_obstruction(
    graph: &Graph,
    aliases: &HashSet<NodeId>,
    input: NodeId,
    x: NodeId,
    defining: Vec<QPoly>,
) -> Option<Box<PlaneObstruction>> {
    let curve = Curve::new(defining).ok()?;
    curve.plane_model()?;
    let input = super::syntax::lower_explicit(graph, curve.extension(), aliases, input, x)?;
    let PlaneIntegration::Obstruction(proof) = resolve_logarithm(
        curve.defining(),
        &curve,
        &input,
        true,
        LocalBudget::default(),
        Budget::default(),
    )?
    else {
        return None;
    };
    Some(proof)
}

pub(in crate::rules::calculus) fn check_plane_obstruction(
    graph: &Graph,
    aliases: &HashSet<NodeId>,
    input: NodeId,
    x: NodeId,
    defining: Vec<QPoly>,
    proof: &PlaneObstruction,
) -> Option<bool> {
    if proof.defining != defining {
        return Some(false);
    }
    let curve = Curve::new(defining).ok()?;
    let input = super::syntax::lower_explicit(graph, curve.extension(), aliases, input, x)?;
    Some(proof.integrand == input.coefficients() && proof.recheck_in(&curve, &input)?)
}

/// Low-cost logarithmic divisor decisions on a proven smooth plane model.
/// The independent principal-divisor obstruction also applies in the
/// presence of higher poles, since exact differentials have no residues.
pub(in crate::rules::calculus) fn analyze_plane_residues(
    defining: Vec<QPoly>,
    integrand: Vec<Frac>,
) -> Option<PlaneIntegration> {
    let curve = Curve::new(defining).ok()?;
    curve.plane_model()?;
    let input = curve.extension().element(integrand)?;
    resolve_logarithm(
        curve.defining(),
        &curve,
        &input,
        true,
        LocalBudget::default(),
        Budget::default(),
    )
}

pub(in crate::rules::calculus) fn analyze_plane(
    defining: Vec<QPoly>,
    integrand: Vec<Frac>,
    record_obstruction: bool,
) -> Option<PlaneIntegration> {
    let curve = Curve::new(defining.clone()).ok()?;
    let input = curve.extension().element(integrand.clone())?;
    let local = LocalBudget::default();
    let algebra = Budget::default();
    let reduced = if record_obstruction {
        match second_kind::analyze(&curve, &input, algebra, local).ok() {
            | Some(
                ElementaryDecision::Exact(reduction)
                | ElementaryDecision::Logarithmic(reduction)
                | ElementaryDecision::Unqualified {
                    obstruction: Obstruction::Holomorphic(reduction),
                    ..
                },
            ) => Some(reduction),
            | Some(ElementaryDecision::NonElementary(proof)) => {
                let result = PlaneObstruction {
                    defining,
                    integrand,
                    evidence: Evidence::SecondKind(proof),
                };
                return result
                    .recheck()?
                    .then_some(PlaneIntegration::Obstruction(Box::new(result)));
            },
            | _ => None,
        }
    } else {
        match second_kind::hermite_reduce(&curve, &input, algebra, local).ok() {
            | Some(PolarReduction::Reduced(reduction)) => Some(reduction),
            | _ => None,
        }
    };
    if let Some(reduction) = &reduced
        && reduction.residual().is_zero()
        && reduction.check(&curve, &input, local).ok() == Some(true)
    {
        return Some(PlaneIntegration::Exact(
            reduction.primitive().coefficients().to_vec(),
        ));
    }
    let logarithm = resolve_logarithm(
        &defining,
        &curve,
        &input,
        record_obstruction,
        local,
        algebra,
    );
    logarithm.or_else(|| {
        let reduction = reduced?;
        if reduction.has_residues()
            && let Some(answer) = number_field::resolve_logarithm(
                &defining,
                &curve,
                &input,
                &reduction,
                record_obstruction,
                local,
                algebra,
            )
        {
            return Some(answer);
        }
        if record_obstruction {
            partial(&curve, &input, &reduction, local)
        } else {
            None
        }
    })
}

fn partial(
    curve: &Curve,
    input: &Element,
    reduction: &Reduction,
    local: LocalBudget,
) -> Option<PlaneIntegration> {
    if reduction.primitive().is_zero() || !reduction.check(curve, input, local).ok()? {
        return None;
    }
    Some(PlaneIntegration::Partial {
        primitive: reduction.primitive().coefficients().to_vec(),
        residual: reduction.residual().coefficients().to_vec(),
    })
}

fn resolve_logarithm(
    defining: &[QPoly],
    curve: &Curve,
    input: &Element,
    record_obstruction: bool,
    local: LocalBudget,
    algebra: Budget,
) -> Option<PlaneIntegration> {
    let model = curve.plane_model()?;
    let (unit, divisor) = residue_divisor(curve, input, local)?;
    let search = |order: &BigUint| principal_function(curve, &divisor, order, algebra, local).ok();
    let render = |order: BigUint, argument: &Element| {
        let extension = curve.extension();
        let weight = &unit / Q::from_integer(BigInt::from(order));
        let slope = extension.mul(
            &extension.derivative(argument)?,
            &extension.inverse(argument)?,
        )?;
        let slope = extension.scale(&slope, &Frac::constant(weight.clone()))?;
        let residual = extension.sub(input, &slope)?;
        let Exactness::Exact(answer) = exact_primitive(extension, &residual, algebra).ok()? else {
            return None;
        };
        if extension.add(&extension.derivative(&answer)?, &slope)? != *input {
            return None;
        }
        Some(PlaneIntegration::Solved {
            exact: answer.coefficients().to_vec(),
            argument: argument.coefficients().to_vec(),
            weight,
        })
    };
    let one = BigUint::one();
    let first = search(&one)?;
    if let Principal::Found(logand) = first {
        return render(one, logand.argument());
    }
    let bound = model
        .torsion_bound(&mut jacobian::Budget::new(65_536))
        .ok()?;
    let order = bound.multiplier().clone();
    for candidate in 2..=MAX_MULTIPLE {
        let candidate = BigUint::try_from(candidate).ok()?;
        if candidate < order
            && (&order % &candidate).is_zero()
            && let Some(Principal::Found(logand)) = search(&candidate)
        {
            return render(candidate, logand.argument());
        }
    }
    let decision = if order.is_one() {
        first
    } else {
        search(&order)?
    };
    match decision {
        | Principal::Found(logand) => render(order, logand.argument()),
        | Principal::Empty(_) => {
            if !record_obstruction {
                return None;
            }
            let evidence = PlaneObstruction {
                defining: defining.to_vec(),
                integrand: input.coefficients().to_vec(),
                evidence: Evidence::Nonprincipal {
                    bound: Box::new(bound),
                    zero_space: decision,
                },
            };
            evidence
                .recheck_in(curve, input)?
                .then_some(PlaneIntegration::Obstruction(Box::new(evidence)))
        },
    }
}

fn residue_divisor(
    curve: &Curve,
    integrand: &Element,
    budget: LocalBudget,
) -> Option<(Q, Divisor)> {
    let mut fibers = Vec::new();
    let mut degree = Q::zero();
    for fiber in curve.possible_pole_fibers(integrand, budget).ok()? {
        let mut residues = Vec::new();
        for (index, branch) in fiber.branches().iter().enumerate() {
            let jet = fiber
                .differential_jet(curve, index, integrand, -1, 0, budget)
                .ok()?;
            let [coefficient] = jet.coefficients() else {
                return None;
            };
            let residue = match coefficient.coordinates() {
                | [] => Q::zero(),
                | [r] => r.clone(),
                | _ => return None,
            };
            degree += &residue * Q::from_integer(branch.absolute_degree().into());
            residues.push(residue);
        }
        fibers.push((fiber, residues));
    }
    if !degree.is_zero() {
        return None;
    }
    let unit = residue_unit(fibers.iter().flat_map(|(_, residues)| residues));
    if unit.is_zero() {
        return None;
    }
    let fibers = fibers
        .into_iter()
        .map(|(fiber, residues)| {
            let orders = residues
                .into_iter()
                .map(|residue| {
                    let quotient = residue / &unit;
                    quotient.is_integer().then(|| quotient.to_integer())
                })
                .collect::<Option<Vec<_>>>()?;
            Some(DivisorFiber { fiber, orders })
        })
        .collect::<Option<Vec<_>>>()?;
    Some((unit, Divisor { fibers }))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(coefs: &[i64]) -> QPoly {
        coefs
            .iter()
            .map(|&coefficient| Q::from_integer(coefficient.into()))
            .collect()
    }

    fn cubic() -> Vec<QPoly> {
        // Y^3-(x^2+1)Y+3x, with three finite x=0 branches and
        // three rational infinity branches.
        vec![q(&[0, 3]), q(&[-1, 0, -1]), Vec::new(), q(&[1])]
    }

    #[test]
    fn normalized_plane_residues_prove_nonprincipality_with_stored_evidence() {
        let defining = cubic();
        let integrand = vec![Frac::zero(), Frac::new(&q(&[1]), &q(&[0, 1])).unwrap()];
        let Some(PlaneIntegration::Obstruction(proof)) =
            analyze_plane(defining.clone(), integrand.clone(), true)
        else {
            panic!("expected a nonprincipal divisor on a smooth plane cubic");
        };
        assert_eq!(proof.degree(), 3);
        assert!(proof.check(&defining, &integrand));
        assert!(!proof.check(&defining, &[Frac::constant(Q::one())]));
    }

    #[test]
    fn the_general_normalized_space_constructs_a_logarithmic_argument() {
        let defining = cubic();
        let curve = Curve::new(defining.clone()).unwrap();
        let extension = curve.extension();
        let y = extension.generator();
        let argument = extension
            .sub(&y, &extension.scalar(Frac::constant(Q::one())))
            .unwrap();
        let integrand = extension
            .mul(
                &extension.derivative(&argument).unwrap(),
                &extension.inverse(&argument).unwrap(),
            )
            .unwrap();
        let Some(PlaneIntegration::Solved {
            exact,
            argument,
            weight,
        }) = analyze_plane(defining, integrand.coefficients().to_vec(), true)
        else {
            panic!("expected a principal logarithmic divisor")
        };
        let exact = extension.element(exact).unwrap();
        let argument = extension.element(argument).unwrap();
        let slope = extension
            .mul(
                &extension.derivative(&argument).unwrap(),
                &extension.inverse(&argument).unwrap(),
            )
            .unwrap();
        let result = extension
            .add(
                &extension.derivative(&exact).unwrap(),
                &extension.scale(&slope, &Frac::constant(weight)).unwrap(),
            )
            .unwrap();
        assert_eq!(result, integrand);
    }
}

#[cfg(test)]
mod second_kind_tests {
    use super::*;

    #[test]
    fn inconsistent_high_poles_are_replayed_without_resolving_the_system() {
        let q = |coefficients: &[i64]| {
            coefficients
                .iter()
                .map(|&c| Q::from_integer(c.into()))
                .collect()
        };
        let defining = vec![q(&[0, 3]), q(&[-1, 0, -1]), Vec::new(), q(&[1])];
        let curve = Curve::new(defining.clone()).unwrap();
        let extension = curve.extension();
        // x²/(3*y²-x²-1) has zero residue and independent principal
        // coefficients at the three points over infinity. No affine
        // linear function has all three differentiated pole terms.
        let separant = extension
            .element(vec![
                Frac::polynomial(&q(&[-1, 0, -1])),
                Frac::zero(),
                Frac::constant(Q::from_integer(3.into())),
            ])
            .unwrap();
        let input = extension
            .scale(
                &extension.inverse(&separant).unwrap(),
                &Frac::polynomial(&q(&[0, 0, 1])),
            )
            .unwrap();
        let coordinates = input.coefficients().to_vec();
        let Some(PlaneIntegration::Obstruction(proof)) =
            analyze_plane(defining.clone(), coordinates.clone(), true)
        else {
            panic!("expected an exact high-pole incompatibility");
        };
        assert!(matches!(proof.evidence, Evidence::SecondKind(_)));
        assert!(proof.check(&defining, &coordinates));
    }
}
