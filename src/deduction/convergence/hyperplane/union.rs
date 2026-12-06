//! Finite unions of certified singular supports and their tube estimates.

use num_traits::Signed;
use num_traits::Zero;

use super::super::AnalyticExpr;
use super::super::Arc;
use super::super::Context;
use super::super::ConvergenceClaim;
use super::super::Op;
use super::super::Rational;
use super::super::Replay;
use super::super::ratios;
use super::super::tails;
use super::AffineNullHyperplane;
use super::AmplitudeProof;
use super::HyperplaneProof;
use super::NullChart;
use super::arrangement::ArrangementProof;
use super::compact_axes;
use super::finite_parts;
use super::normal_crossing::NormalCrossingProof;
use super::normal_crossing::PolynomialChart;
use super::positive_power_upper;
use super::q;
use crate::deduction::MeasureRegion;

const MAX_SUMMANDS: usize = 16;

#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super) struct JointSingularProof {
    terms: Vec<TermProof>,
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum TermProof {
    Singular(HyperplaneProof),
    Arrangement(ArrangementProof),
    NormalCrossing(NormalCrossingProof),
    Bounded(AmplitudeProof),
}

impl JointSingularProof {
    pub(in super::super) fn derive(
        context: &Context,
        source: &ConvergenceClaim,
    ) -> Option<Self> {
        Self::derive_on(context, source, None)
    }

    pub(in super::super) fn derive_on(
        context: &Context,
        source: &ConvergenceClaim,
        region: Option<&MeasureRegion>,
    ) -> Option<Self> {
        if !compact_axes(&source.axes) {
            return None;
        }
        let mut terms = Vec::new();
        for expression in summands(&source.expression)? {
            let mut statement = source.clone();
            statement.expression = Arc::clone(expression);
            let proof = if let Some(proof) = HyperplaneProof::derive(context, &statement) {
                TermProof::Singular(proof)
            } else if let Some(proof) = ArrangementProof::derive(context, &statement) {
                TermProof::Arrangement(proof)
            } else if let Some(proof) = NormalCrossingProof::derive(context, &statement, region) {
                TermProof::NormalCrossing(proof)
            } else {
                TermProof::Bounded(AmplitudeProof::derive(context, source, expression)?)
            };
            terms.push(proof);
        }
        terms
            .iter()
            .any(|term| !matches!(term, TermProof::Bounded(_)))
            .then_some(Self { terms })
    }

    pub(in super::super) fn check(
        &self,
        context: &Context,
        source: &ConvergenceClaim,
        replay: &mut Replay<'_>,
    ) -> bool {
        self.check_on(context, source, None, replay)
    }

    pub(in super::super) fn check_on(
        &self,
        context: &Context,
        source: &ConvergenceClaim,
        region: Option<&MeasureRegion>,
        replay: &mut Replay<'_>,
    ) -> bool {
        if !compact_axes(&source.axes) {
            return false;
        }
        let Some(expected) = summands(&source.expression) else {
            return false;
        };
        expected.len() == self.terms.len()
            && self
                .terms
                .iter()
                .any(|term| !matches!(term, TermProof::Bounded(_)))
            && expected
                .into_iter()
                .zip(&self.terms)
                .all(|(expression, term)| {
                    match term {
                        | TermProof::Singular(proof) => {
                            let mut statement = source.clone();
                            statement.expression = Arc::clone(expression);
                            proof.check(context, &statement, replay)
                        },
                        | TermProof::Arrangement(proof) => {
                            let mut statement = source.clone();
                            statement.expression = Arc::clone(expression);
                            proof.check(context, &statement, replay)
                        },
                        | TermProof::NormalCrossing(proof) => {
                            let mut statement = source.clone();
                            statement.expression = Arc::clone(expression);
                            proof.check(context, &statement, region, replay)
                        },
                        | TermProof::Bounded(proof) => {
                            proof.check(context, source, expression, replay)
                        },
                    }
                })
    }

    pub(in super::super) fn charts(&self) -> impl Iterator<Item = &NullChart> {
        self.terms.iter().flat_map(|term| {
            let charts = match term {
                | TermProof::Singular(proof) => std::slice::from_ref(proof.chart()),
                | TermProof::Arrangement(proof) => proof.charts(),
                | TermProof::NormalCrossing(_) | TermProof::Bounded(_) => &[],
            };
            charts.iter()
        })
    }

    pub(in super::super) fn polynomial_charts(&self) -> impl Iterator<Item = &PolynomialChart> {
        self.terms
            .iter()
            .filter_map(|term| {
                match term {
                    | TermProof::NormalCrossing(proof) => Some(proof.charts()),
                    | _ => None,
                }
            })
            .flatten()
    }

    pub(in super::super) fn hyperplane(&self) -> Option<&AffineNullHyperplane> {
        if self.charts().count() != 1 || self.polynomial_charts().next().is_some() {
            return None;
        }
        self.terms.iter().find_map(|term| {
            match term {
                | TermProof::Singular(proof) => proof.hyperplane(),
                | _ => None,
            }
        })
    }

    pub(in super::super) fn max_rank(&self) -> Option<usize> {
        self.terms
            .iter()
            .filter_map(|term| {
                match term {
                    | TermProof::Singular(_) => Some(1),
                    | TermProof::Arrangement(proof) => Some(proof.max_rank()),
                    | TermProof::NormalCrossing(proof) => Some(proof.max_rank()),
                    | TermProof::Bounded(_) => None,
                }
            })
            .max()
    }

    pub(in super::super) fn quantitative_bound(
        &self,
        source: &ConvergenceClaim,
    ) -> Option<Rational> {
        self.terms
            .iter()
            .map(|term| {
                match term {
                    | TermProof::Singular(proof) => proof.quantitative_bound(source),
                    | TermProof::Arrangement(proof) => proof.quantitative_bound(source),
                    | TermProof::NormalCrossing(proof) => proof.quantitative_bound(source),
                    | TermProof::Bounded(proof) => Some(proof.bound()? * mass(source, None)?),
                }
            })
            .sum()
    }

    pub(in super::super) fn section_bound(
        &self,
        source: &ConvergenceClaim,
        axis: usize,
        radius: &Rational,
    ) -> Option<Rational> {
        let [TermProof::Singular(proof)] = self.terms.as_slice() else {
            return None;
        };
        proof.section_bound(source, axis, radius)
    }

    pub(in super::super) fn tube_bound(
        &self,
        source: &ConvergenceClaim,
        radius: &Rational,
    ) -> Option<Rational> {
        if radius.denom() <= &0.into() || radius.is_negative() {
            return None;
        }
        if radius.is_zero() {
            return Some(Rational::zero());
        }
        if let [TermProof::Singular(proof)] = self.terms.as_slice() {
            return proof.tube_bound(source, radius);
        }
        let chart_mass = self
            .charts()
            .map(|chart| {
                let outer = mass(source, Some(chart.transverse_coordinate()))?;
                Some(outer * q(2) * radius / chart.jacobian_lower())
            })
            .sum::<Option<Rational>>()?;
        let local_mass = self
            .terms
            .iter()
            .filter_map(|term| {
                match term {
                    | TermProof::NormalCrossing(proof) => Some(proof.tube_mass(source, radius)),
                    | _ => None,
                }
            })
            .sum::<Option<Rational>>()?;
        let chart_mass = chart_mass + local_mass;
        let cut = positive_power_upper(radius, &q(2).recip())?;
        self.terms
            .iter()
            .map(|term| {
                match term {
                    | TermProof::Arrangement(proof) => proof.restricted_bound(source, &chart_mass),
                    | TermProof::NormalCrossing(proof) => {
                        proof.restricted_bound(source, &chart_mass)
                    },
                    | TermProof::Bounded(proof) => Some(proof.bound()? * &chart_mass),
                    | TermProof::Singular(proof) if !proof.order.is_negative() => {
                        let size = proof.level_magnitude(&finite_parts(source)?)?;
                        Some(
                            proof.numerical_multiplier()?
                                * positive_power_upper(&size, &proof.order)?
                                * &chart_mass,
                        )
                    },
                    | TermProof::Singular(proof) => {
                        // The part close to this term's own chart is controlled by
                        // its local power integral. On the remaining part, the
                        // level is separated from zero by cut regardless of which
                        // other chart contributed to the union.
                        let near = proof.tube_bound(source, &cut)?;
                        let inverse_power = positive_power_upper(&cut.recip(), &(-&proof.order))?;
                        Some(near + proof.numerical_multiplier()? * inverse_power * &chart_mass)
                    },
                }
            })
            .sum()
    }
}

fn summands(source: &Arc<AnalyticExpr>) -> Option<Vec<&Arc<AnalyticExpr>>> {
    let mut pending = vec![source];
    let mut result = Vec::new();
    while let Some(term) = pending.pop() {
        if let AnalyticExpr::Primitive(operation, arguments) = term.as_ref() {
            match (operation, arguments.as_slice()) {
                | (Op::Add, _) => {
                    pending.extend(arguments.iter().rev());
                    continue;
                },
                | (Op::Subtract, [a, b]) => {
                    pending.extend([b, a]);
                    continue;
                },
                | (Op::Negate, [arg]) => {
                    pending.push(arg);
                    continue;
                },
                | _ => {},
            }
        }
        if result.len() >= MAX_SUMMANDS {
            return None;
        }
        result.push(term);
    }
    Some(result)
}

fn mass(
    source: &ConvergenceClaim,
    skip_axis: Option<usize>,
) -> Option<Rational> {
    let parts = finite_parts(source)?;
    let weights = ratios(source, true)?;
    parts
        .iter()
        .zip(&source.measures)
        .zip(&weights)
        .enumerate()
        .filter(|(index, _)| Some(*index) != skip_axis)
        .map(|(_, ((part, measure), weight))| tails::core_weight(part, *measure, weight))
        .product()
}
