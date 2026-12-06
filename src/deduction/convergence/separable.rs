//! A finite-null extension of an exactly axis-separable product.

use num_traits::One;

use super::AnalyticExpr;
use super::Arc;
use super::BTreeSet;
use super::Context;
use super::ConvergenceCertificate;
use super::ConvergenceClaim;
use super::ConvergenceConclusion;
use super::ConvergenceDecision;
use super::GeometricFactor;
use super::Op;
use super::Rational;
use super::Replay;
use super::estimate;

#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct SeparableProof {
    factors: Vec<ConvergenceCertificate>,
}

impl SeparableProof {
    pub(super) fn derive(
        context: &Context,
        source: &ConvergenceClaim,
    ) -> Option<Self> {
        let factors = split(source)?
            .into_iter()
            .map(|one| {
                let ConvergenceDecision::Proven(proof) = context.decide_improper_convergence(one)
                else {
                    return None;
                };
                (proof.conclusion() == ConvergenceConclusion::Absolute).then_some(proof)
            })
            .collect::<Option<Vec<_>>>()?;
        factors
            .iter()
            .any(ConvergenceCertificate::requires_null_extension)
            .then_some(Self { factors })
    }

    pub(super) fn check(
        &self,
        context: &Context,
        source: &ConvergenceClaim,
        replay: &mut Replay<'_>,
    ) -> bool {
        let Some(expected) = split(source) else {
            return false;
        };
        self.factors.len() == expected.len()
            && self
                .factors
                .iter()
                .any(ConvergenceCertificate::requires_null_extension)
            && self.factors.iter().zip(&expected).all(|(proof, factor)| {
                proof.conclusion() == ConvergenceConclusion::Absolute
                    && context.check_convergence_with_policy(factor, proof, true, replay)
            })
    }

    pub(super) fn quantitative_bound(&self) -> Option<Rational> {
        self.factors
            .iter()
            .map(ConvergenceCertificate::quantitative_bound)
            .product()
    }

    pub(super) fn tail_bound(
        &self,
        coordinate: usize,
        radius: &Rational,
    ) -> Option<Rational> {
        self.factors
            .iter()
            .enumerate()
            .map(|(slot, proof)| {
                if slot == coordinate {
                    proof.tail_bound(0, radius)
                } else {
                    proof.quantitative_bound()
                }
            })
            .product()
    }

    pub(super) fn factor(
        &self,
        coordinate: usize,
    ) -> Option<&ConvergenceCertificate> {
        self.factors.get(coordinate)
    }
}

fn split(claim: &ConvergenceClaim) -> Option<Vec<ConvergenceClaim>> {
    let dimensions = claim.axes.len();
    if !(2..=super::MAX_AXES).contains(&dimensions) || dimensions != claim.measures.len() {
        return None;
    }
    let mut factors = vec![Vec::new(); dimensions];
    separate(&claim.expression, false, &mut factors)?;
    Some(
        factors
            .into_iter()
            .zip(&claim.axes)
            .zip(&claim.measures)
            .enumerate()
            .map(|(slot, ((factors, axis), measure))| {
                ConvergenceClaim {
                    expression: primitive(Op::Multiply, factors),
                    axes: vec![axis.clone()],
                    measures: vec![*measure],
                    geometric_factors: claim
                        .geometric_factors
                        .iter()
                        .filter(|factor| factor.coordinate == slot)
                        .map(|factor| {
                            GeometricFactor {
                                coordinate: 0,
                                ratio: factor.ratio.clone(),
                            }
                        })
                        .collect(),
                    outer_symbols: claim.outer_symbols.clone(),
                }
            })
            .collect(),
    )
}

fn separate(
    expression: &Arc<AnalyticExpr>,
    inverse: bool,
    factors: &mut [Vec<Arc<AnalyticExpr>>],
) -> Option<()> {
    if let AnalyticExpr::Primitive(operation, arguments) = expression.as_ref() {
        match (operation, arguments.as_slice()) {
            | (Op::Multiply, _) => {
                return arguments
                    .iter()
                    .try_for_each(|arg| separate(arg, inverse, factors));
            },
            | (Op::Divide, [a, b]) if !inverse => {
                // A top-level division can be split into reciprocal factors.
                // Do not turn 1/(a/b) into b/a: it would lose the guard b!=0.
                separate(a, false, factors)?;
                return separate(b, true, factors);
            },
            | _ => {},
        }
    }
    let mut coordinates = BTreeSet::new();
    estimate::slots(expression, &mut coordinates);
    if coordinates.len() > 1 {
        return None;
    }
    let slot = coordinates.first().copied().unwrap_or(0);
    let factor = on_first_slot(expression);
    let factor = if inverse {
        primitive(Op::IntegerPower(-1), vec![factor])
    } else {
        factor
    };
    factors.get_mut(slot)?.push(factor);
    Some(())
}

fn on_first_slot(source: &Arc<AnalyticExpr>) -> Arc<AnalyticExpr> {
    match source.as_ref() {
        | AnalyticExpr::Coordinate(_) => Arc::new(AnalyticExpr::Coordinate(0)),
        | AnalyticExpr::Primitive(op, arguments) => {
            primitive(*op, arguments.iter().map(on_first_slot).collect())
        },
        | AnalyticExpr::BinaryFunction(name, [a, b]) => {
            Arc::new(AnalyticExpr::BinaryFunction(
                Arc::clone(name),
                [on_first_slot(a), on_first_slot(b)],
            ))
        },
        | _ => Arc::clone(source),
    }
}

fn primitive(
    operation: Op,
    arguments: Vec<Arc<AnalyticExpr>>,
) -> Arc<AnalyticExpr> {
    if arguments.is_empty() && operation == Op::Multiply {
        return Arc::new(AnalyticExpr::Rational(Rational::one()));
    }
    Arc::new(AnalyticExpr::Primitive(operation, arguments))
}
