//! Checked transverse charts and finite unions of their zero sets.

use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

use super::super::super::ProofSupport;
use super::super::super::support::Replay;
use super::super::AnalyticExpr;
use super::super::Arc;
use super::super::BTreeSet;
use super::super::BoxAxis;
use super::super::BoxEndpoint;
use super::super::Context;
use super::super::ConvergenceClaim;
use super::super::ConvergenceMeasure;
use super::super::Op;
use super::super::Rational;
use super::super::compact_axes;
use super::super::estimate;
use super::super::tails;
use super::finite_parts;
use super::polynomial;
use super::power::AffineForm;

/// Geometry of one checked zero set. The level is total and polynomial;
/// the selected derivative stays uniformly bounded away from zero.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct NullChart {
    level: Arc<AnalyticExpr>,
    direction: usize,
    jacobian_lower: Rational,
}

impl NullChart {
    /// Total level expression whose exact zero set is excluded.
    #[must_use]
    pub const fn level(&self) -> &Arc<AnalyticExpr> {
        &self.level
    }

    /// Lebesgue coordinate transverse to this zero set.
    #[must_use]
    pub const fn transverse_coordinate(&self) -> usize {
        self.direction
    }

    /// Uniform positive lower bound for the transverse absolute derivative.
    #[must_use]
    pub const fn jacobian_lower(&self) -> &Rational {
        &self.jacobian_lower
    }
}

/// A finite union of replayable null charts on the same product domain.
/// Its quantitative tube uses the band `|level| <= radius` for each chart.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct JointNullSetCertificate {
    axes: Vec<BoxAxis>,
    measures: Vec<ConvergenceMeasure>,
    charts: Vec<NullChart>,
}

impl JointNullSetCertificate {
    /// Checked charts constituting the exceptional set union.
    #[must_use]
    pub fn charts(&self) -> &[NullChart] {
        &self.charts
    }

    /// Upper bound for the product measure of the union of the level tubes.
    #[must_use]
    pub fn quantitative_tube_measure(
        &self,
        radius: &Rational,
    ) -> Option<Rational> {
        if radius.denom() <= &0.into() || radius.is_negative() {
            return None;
        }
        let claim = claim(&self.axes, &self.measures);
        let parts = finite_parts(&claim)?;
        let weights = vec![Rational::one(); parts.len()];
        self.charts
            .iter()
            .map(|chart| {
                let outer = parts
                    .iter()
                    .zip(&self.measures)
                    .zip(&weights)
                    .enumerate()
                    .filter(|(index, _)| *index != chart.direction)
                    .map(|(_, ((part, measure), weight))| {
                        tails::core_weight(part, *measure, weight)
                    })
                    .product::<Option<Rational>>()?;
                Some(outer * Rational::from_integer(2.into()) * radius / &chart.jacobian_lower)
            })
            .sum()
    }
}

impl Context {
    /// Verify that each supplied level has a transverse Lebesgue coordinate
    /// on the ambient product box. The zero sets can be used independently
    /// of any integrand or power estimate.
    #[must_use]
    pub fn decide_joint_null_set(
        &self,
        levels: &[Arc<AnalyticExpr>],
        axes: &[BoxAxis],
        measures: &[ConvergenceMeasure],
    ) -> Option<JointNullSetCertificate> {
        if !valid_null_claim(self, levels, axes, measures) {
            return None;
        }
        let argument = claim(axes, measures);
        let charts = levels
            .iter()
            .map(|level| select(&argument, Arc::clone(level)))
            .collect::<Option<_>>()?;
        Some(JointNullSetCertificate {
            axes: axes.to_vec(),
            measures: measures.to_vec(),
            charts,
        })
    }

    /// Replay the same chart equations, sign-stable transverse derivatives
    /// and exact measured domain.
    #[must_use]
    pub fn check_joint_null_set(
        &self,
        levels: &[Arc<AnalyticExpr>],
        axes: &[BoxAxis],
        measures: &[ConvergenceMeasure],
        proof: &JointNullSetCertificate,
    ) -> bool {
        self.decide_joint_null_set(levels, axes, measures).as_ref() == Some(proof)
    }

    /// Replay the union and report the finite input symbols used in its
    /// ambient endpoints. The polynomial charts carry no assumptions.
    #[must_use]
    pub fn check_joint_null_set_with_support(
        &self,
        levels: &[Arc<AnalyticExpr>],
        axes: &[BoxAxis],
        measures: &[ConvergenceMeasure],
        proof: &JointNullSetCertificate,
    ) -> Option<ProofSupport> {
        Replay::collect(|replay| {
            if !self.check_joint_null_set(levels, axes, measures, proof) {
                return false;
            }
            replay.real_inputs(|names| collect_endpoint_inputs(axes, names));
            true
        })
    }
}

fn valid_null_claim(
    context: &Context,
    levels: &[Arc<AnalyticExpr>],
    axes: &[BoxAxis],
    measures: &[ConvergenceMeasure],
) -> bool {
    if !(1..=16).contains(&levels.len())
        || axes.is_empty()
        || axes.len() > super::super::MAX_AXES
        || axes.len() != measures.len()
        || !compact_axes(axes)
    {
        return false;
    }
    let mut required_reals = BTreeSet::new();
    collect_endpoint_inputs(axes, &mut required_reals);
    required_reals
        .iter()
        .all(|symbol| context.declares_real(symbol))
        && levels.iter().all(|level| bounded_syntax(level))
}

fn collect_endpoint_inputs(
    axes: &[BoxAxis],
    required: &mut BTreeSet<Arc<str>>,
) {
    for axis in axes {
        for endpoint in [axis.lower.as_ref(), axis.upper.as_ref()]
            .into_iter()
            .flatten()
        {
            let (BoxEndpoint::Closed(form) | BoxEndpoint::Open(form)) = endpoint;
            form.collect_symbols(required);
        }
    }
}

fn bounded_syntax(level: &AnalyticExpr) -> bool {
    let mut work = vec![(level, 0)];
    let mut budget = 192usize;
    while let Some((term, depth)) = work.pop() {
        if depth > 39 || budget == 0 {
            return false;
        }
        budget -= 1;
        if let AnalyticExpr::Primitive(_, children) = term {
            work.extend(children.iter().map(|child| (child.as_ref(), depth + 1)));
        }
    }
    true
}

fn claim(
    axes: &[BoxAxis],
    measures: &[ConvergenceMeasure],
) -> ConvergenceClaim {
    ConvergenceClaim {
        expression: Arc::new(AnalyticExpr::Rational(Rational::zero())),
        axes: axes.to_vec(),
        measures: measures.to_vec(),
        geometric_factors: Vec::new(),
        outer_symbols: BTreeSet::new(),
    }
}

pub(super) fn select(
    claim: &ConvergenceClaim,
    level: Arc<AnalyticExpr>,
) -> Option<NullChart> {
    if !compact_axes(&claim.axes)
        || claim.axes.len() != claim.measures.len()
        || !polynomial::total_polynomial(&level, claim.axes.len())
    {
        return None;
    }
    let affine = estimate::total_affine(&level, claim.axes.len());
    let parts = if affine.is_none() {
        Some(finite_parts(claim)?)
    } else {
        None
    };
    let (jacobian_lower, direction) = claim
        .measures
        .iter()
        .enumerate()
        .filter_map(|(slot, measure)| {
            if *measure != ConvergenceMeasure::Lebesgue {
                return None;
            }
            let bound = if let Some((_, coefficients)) = &affine {
                coefficients.get(slot)?.abs()
            } else {
                polynomial::slope_lower(&level, parts.as_deref()?, slot)?
            };
            bound.is_positive().then_some((bound, slot))
        })
        .max()?;
    Some(NullChart {
        level,
        direction,
        jacobian_lower,
    })
}

pub(super) fn transverse_lower(
    claim: &ConvergenceClaim,
    level: &AnalyticExpr,
    slot: usize,
) -> Option<Rational> {
    if claim.measures.get(slot) != Some(&ConvergenceMeasure::Lebesgue) {
        return None;
    }
    let coefficient =
        if let Some((_, coefficients)) = estimate::total_affine(level, claim.axes.len()) {
            coefficients.get(slot)?.abs()
        } else {
            polynomial::slope_lower(level, &finite_parts(claim)?, slot)?
        };
    coefficient.is_positive().then_some(coefficient)
}

pub(super) fn affine_level(affine: &AffineForm) -> Arc<AnalyticExpr> {
    let mut terms = vec![Arc::new(AnalyticExpr::Rational(affine.offset.clone()))];
    for (slot, coefficient) in affine.coefficients.iter().enumerate() {
        if !coefficient.is_zero() {
            terms.push(Arc::new(AnalyticExpr::Primitive(
                Op::Multiply,
                vec![
                    Arc::new(AnalyticExpr::Rational(coefficient.clone())),
                    Arc::new(AnalyticExpr::Coordinate(slot)),
                ],
            )));
        }
    }
    Arc::new(AnalyticExpr::Primitive(Op::Add, terms))
}
