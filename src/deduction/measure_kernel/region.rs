//! Borel region syntax and exact lowering of ordered dependent endpoints.

use std::sync::Arc;

use super::super::AnalyticExpr;
use super::super::BoxAxis;
use super::super::Context;
use super::super::Regularity;
use super::super::RegularityCertificate;
use super::super::RegularityDecision;
use super::super::Relation;
use super::super::regularity::CoordinateComparison;
use super::super::support::Replay;

const MAX_REGION_NODES: usize = 192;
const MAX_REGION_DEPTH: usize = 40;

/// Boolean combinations of comparisons of finite real expressions. A
/// coordinate lives in the lexical slot space of the restricted measure.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum MeasureRegion {
    /// The whole ambient region.
    All,
    /// The empty region.
    Empty,
    /// Pointwise relation between two defined Borel expressions.
    Comparison {
        /// Left operand.
        left: Arc<AnalyticExpr>,
        /// Order or equality relation.
        relation: Relation,
        /// Right operand.
        right: Arc<AnalyticExpr>,
    },
    /// Intersection of the listed regions.
    And(Vec<Self>),
    /// Union of the listed regions.
    Or(Vec<Self>),
    /// Complement, relative to the ambient measure space.
    Not(Box<Self>),
}

/// An independent or outer-coordinate-dependent endpoint of an iteration.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct DependentEndpoint {
    /// Its finite real value in the outer coordinates.
    pub expression: Arc<AnalyticExpr>,
    /// Whether equality at this boundary belongs to the domain.
    pub closed: bool,
}

/// Bounds for one lexical iteration slot, with absence denoting infinity.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct DependentInterval {
    /// Lower bound.
    pub lower: Option<DependentEndpoint>,
    /// Upper bound.
    pub upper: Option<DependentEndpoint>,
}

impl MeasureRegion {
    /// Convert ordered dependent bounds into an exact indicator region.
    /// Slots are innermost first, so an endpoint in slot i can read only
    /// slots j>i. Both endpoint comparisons are retained.
    #[must_use]
    pub fn from_dependent_bounds(bounds: &[DependentInterval]) -> Option<Self> {
        if bounds.is_empty() || bounds.len() > super::MAX_COORDINATES {
            return None;
        }
        let mut clauses = Vec::new();
        let mut budget = MAX_REGION_NODES;
        for (slot, bounds_for_slot) in bounds.iter().enumerate() {
            for (endpoint, lower) in [
                (&bounds_for_slot.lower, true),
                (&bounds_for_slot.upper, false),
            ] {
                let Some(endpoint) = endpoint else { continue };
                visit_coordinates(&endpoint.expression, &mut budget, 0, &mut |used| {
                    (used > slot && used < bounds.len()).then_some(())
                })?;
                let coordinate = Arc::new(AnalyticExpr::Coordinate(slot));
                let value = Arc::clone(&endpoint.expression);
                let (left, right) = if lower {
                    (value, coordinate)
                } else {
                    (coordinate, value)
                };
                let relation = if endpoint.closed {
                    Relation::Le
                } else {
                    Relation::Lt
                };
                clauses.push(Self::Comparison {
                    left,
                    relation,
                    right,
                });
            }
        }
        Some(Self::And(clauses))
    }

    pub(super) fn rebase(
        &self,
        offset: usize,
        n: usize,
        budget: &mut usize,
    ) -> Option<Self> {
        self.rebase_at(offset, n, budget, 0)
    }

    fn rebase_at(
        &self,
        offset: usize,
        n: usize,
        budget: &mut usize,
        depth: usize,
    ) -> Option<Self> {
        spend(budget, depth)?;
        let rebase = |source: &Arc<AnalyticExpr>, budget: &mut usize| {
            rebind(source, budget, depth + 1, &|slot| {
                (slot < n).then(|| slot.checked_add(offset)).flatten()
            })
        };
        Some(match self {
            | Self::All => Self::All,
            | Self::Empty => Self::Empty,
            | Self::Comparison {
                left,
                relation,
                right,
            } => {
                Self::Comparison {
                    left: rebase(left, budget)?,
                    relation: *relation,
                    right: rebase(right, budget)?,
                }
            },
            | Self::And(children) => {
                Self::And(
                    children
                        .iter()
                        .map(|p| p.rebase_at(offset, n, budget, depth + 1))
                        .collect::<Option<_>>()?,
                )
            },
            | Self::Or(children) => {
                Self::Or(
                    children
                        .iter()
                        .map(|p| p.rebase_at(offset, n, budget, depth + 1))
                        .collect::<Option<_>>()?,
                )
            },
            | Self::Not(child) => {
                Self::Not(Box::new(child.rebase_at(offset, n, budget, depth + 1)?))
            },
        })
    }

    pub(super) fn conjunction_constraints(
        &self,
        output: &mut Vec<CoordinateComparison>,
    ) {
        match self {
            | Self::Comparison {
                left,
                relation,
                right,
            } => {
                output.push((Arc::clone(left), *relation, Arc::clone(right)));
            },
            | Self::And(children) => {
                for child in children {
                    child.conjunction_constraints(output);
                }
            },
            | _ => {},
        }
    }

    pub(super) fn expressions<'a>(
        &'a self,
        output: &mut Vec<&'a Arc<AnalyticExpr>>,
    ) {
        match self {
            | Self::Comparison { left, right, .. } => output.extend([left, right]),
            | Self::And(children) | Self::Or(children) => {
                for child in children {
                    child.expressions(output);
                }
            },
            | Self::Not(child) => child.expressions(output),
            | Self::All | Self::Empty => {},
        }
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct RegionProof(Vec<RegularityCertificate>);

impl RegionProof {
    pub(super) fn derive(
        context: &Context,
        regions: &[MeasureRegion],
        axes: &[BoxAxis],
    ) -> Option<Self> {
        let mut expressions = Vec::new();
        for region in regions {
            region.expressions(&mut expressions);
        }
        expressions
            .into_iter()
            .map(|expr| {
                match context.decide_regularity(Arc::clone(expr), axes, Regularity::Measurable) {
                    | RegularityDecision::Proven(proof) => Some(proof),
                    | RegularityDecision::Missing(_) => None,
                }
            })
            .collect::<Option<_>>()
            .map(Self)
    }

    pub(super) fn check(
        &self,
        context: &Context,
        regions: &[MeasureRegion],
        axes: &[BoxAxis],
        replay: &mut Replay<'_>,
    ) -> bool {
        let mut expressions = Vec::new();
        for region in regions {
            region.expressions(&mut expressions);
        }
        expressions.len() == self.0.len()
            && expressions
                .iter()
                .zip(&self.0)
                .all(|(expression, certificate)| {
                    replay.regularity(
                        context,
                        expression,
                        axes,
                        Regularity::Measurable,
                        certificate,
                    )
                })
    }
}

pub(super) fn rebase_expression(
    expression: &Arc<AnalyticExpr>,
    offset: usize,
    n: usize,
    budget: &mut usize,
) -> Option<Arc<AnalyticExpr>> {
    rebind(expression, budget, 0, &|slot| {
        (slot < n).then(|| slot.checked_add(offset)).flatten()
    })
}

fn rebind(
    expression: &Arc<AnalyticExpr>,
    budget: &mut usize,
    depth: usize,
    rebinding: &impl Fn(usize) -> Option<usize>,
) -> Option<Arc<AnalyticExpr>> {
    spend(budget, depth)?;
    Some(match expression.as_ref() {
        | AnalyticExpr::Rational(value) if value.denom() <= &0.into() => return None,
        | AnalyticExpr::Coordinate(slot) => Arc::new(AnalyticExpr::Coordinate(rebinding(*slot)?)),
        | AnalyticExpr::Primitive(operation, arguments) => {
            Arc::new(AnalyticExpr::Primitive(
                *operation,
                arguments
                    .iter()
                    .map(|arg| rebind(arg, budget, depth + 1, rebinding))
                    .collect::<Option<_>>()?,
            ))
        },
        | AnalyticExpr::BinaryFunction(name, [a, b]) => {
            Arc::new(AnalyticExpr::BinaryFunction(
                Arc::clone(name),
                [
                    rebind(a, budget, depth + 1, rebinding)?,
                    rebind(b, budget, depth + 1, rebinding)?,
                ],
            ))
        },
        | _ => Arc::clone(expression),
    })
}

pub(super) fn visit_coordinates(
    expression: &AnalyticExpr,
    budget: &mut usize,
    depth: usize,
    visit: &mut impl FnMut(usize) -> Option<()>,
) -> Option<()> {
    spend(budget, depth)?;
    match expression {
        | AnalyticExpr::Coordinate(slot) => visit(*slot),
        | AnalyticExpr::Rational(value) if value.denom() <= &0.into() => None,
        | AnalyticExpr::Primitive(_, args) => {
            args.iter()
                .try_for_each(|arg| visit_coordinates(arg, budget, depth + 1, visit))
        },
        | AnalyticExpr::BinaryFunction(_, args) => {
            args.iter()
                .try_for_each(|arg| visit_coordinates(arg, budget, depth + 1, visit))
        },
        | _ => Some(()),
    }
}

fn spend(
    budget: &mut usize,
    depth: usize,
) -> Option<()> {
    if depth > MAX_REGION_DEPTH {
        return None;
    }
    *budget = budget.checked_sub(1)?;
    Some(())
}
