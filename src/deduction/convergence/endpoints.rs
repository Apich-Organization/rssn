//! Exact change of variable for a finite open endpoint. The transformed
//! closed finite core and infinite tail retain all original pole guards.

use num_traits::One;
use num_traits::Signed;

use super::AnalyticExpr;
use super::Arc;
use super::BoxAxis;
use super::BoxEndpoint;
use super::ConvergenceCertificate;
use super::ConvergenceClaim;
use super::ConvergenceConclusion as Conclusion;
use super::ConvergenceMeasure;
use super::Op;
use super::Rational;
use super::RealForm;
use super::numeric;

#[derive(Clone, Debug)]
struct Inversion {
    point: Rational,
    from_lower: bool,
    width: Rational,
}

pub(super) struct EndpointCell {
    pub(super) claim: ConvergenceClaim,
    inversions: Vec<Option<Inversion>>,
}

/// The exact source is rebuilt from the statement, with no freely supplied
/// choices of pivot, side or orientation in a certificate.
pub(super) fn split(claim: &ConvergenceClaim) -> Option<Vec<EndpointCell>> {
    let mut found = false;
    let mut cells = vec![(Vec::new(), Vec::new())];
    for (axis, measure) in claim.axes.iter().zip(&claim.measures) {
        let lower = numeric_endpoint(axis.lower.as_ref()).ok()?;
        let upper = numeric_endpoint(axis.upper.as_ref()).ok()?;
        let mut pieces = Vec::new();
        let mut inner = axis.clone();
        let width = match (lower, upper) {
            | (Some((lower, _)), Some((upper, _))) => {
                let size = upper - lower;
                if !size.is_positive() {
                    return None;
                }
                (size / Rational::from_integer(3.into())).min(Rational::one())
            },
            | _ => Rational::one(),
        };
        if *measure == ConvergenceMeasure::Lebesgue {
            for (endpoint, from_lower) in [(lower, true), (upper, false)] {
                let Some((value, false)) = endpoint else {
                    continue;
                };
                found = true;
                let inversion = Inversion {
                    point: value.clone(),
                    from_lower,
                    width: width.clone(),
                };
                let cut = if from_lower {
                    value + &width
                } else {
                    value - &width
                };
                if from_lower {
                    inner.lower = Some(closed_at(cut));
                } else {
                    inner.upper = Some(closed_at(cut));
                }
                pieces.push((
                    BoxAxis {
                        lower: Some(closed_at(width.recip())),
                        upper: None,
                    },
                    Some(inversion),
                ));
            }
        }
        pieces.push((inner, None));
        cells = cells
            .into_iter()
            .flat_map(|(axes, inversions)| {
                pieces.iter().map(move |(axis, inversion)| {
                    let mut next_axes = axes.clone();
                    next_axes.push(axis.clone());
                    let mut next_inversions = inversions.clone();
                    next_inversions.push(inversion.clone());
                    (next_axes, next_inversions)
                })
            })
            .collect();
    }
    if !found {
        return None;
    }
    Some(
        cells
            .into_iter()
            .map(|(axes, inversions)| {
                let mut subclaim = claim.clone();
                subclaim.axes = axes;
                subclaim.expression = transformed(&claim.expression, &inversions);
                EndpointCell {
                    claim: subclaim,
                    inversions,
                }
            })
            .collect(),
    )
}

pub(super) fn numeric_endpoint(
    endpoint: Option<&BoxEndpoint>
) -> Result<Option<(&Rational, bool)>, super::ConvergenceUnknown> {
    endpoint
        .map(|value| numeric(value).ok_or(super::ConvergenceUnknown::UnsupportedBounds))
        .transpose()
}

fn closed_at(value: Rational) -> BoxEndpoint {
    BoxEndpoint::Closed(RealForm::constant(value))
}

fn primitive(
    op: Op,
    arguments: Vec<Arc<AnalyticExpr>>,
) -> Arc<AnalyticExpr> {
    Arc::new(AnalyticExpr::Primitive(op, arguments))
}

fn transformed(
    expression: &Arc<AnalyticExpr>,
    inversions: &[Option<Inversion>],
) -> Arc<AnalyticExpr> {
    let mut replacements = Vec::new();
    let mut jacobian = Vec::new();
    for (slot, inversion) in inversions.iter().enumerate() {
        let coordinate = Arc::new(AnalyticExpr::Coordinate(slot));
        let replacement = inversion.as_ref().map(|change| {
            jacobian.push(primitive(
                Op::IntegerPower(-2),
                vec![Arc::clone(&coordinate)],
            ));
            let endpoint = Arc::new(AnalyticExpr::Rational(change.point.clone()));
            let reciprocal = primitive(Op::IntegerPower(-1), vec![coordinate]);
            let direction = if change.from_lower {
                Op::Add
            } else {
                Op::Subtract
            };
            primitive(direction, vec![endpoint, reciprocal])
        });
        replacements.push(replacement);
    }
    if jacobian.is_empty() {
        return Arc::clone(expression);
    }
    jacobian.push(substitute(expression, &replacements));
    primitive(Op::Multiply, jacobian)
}

fn substitute(
    expression: &Arc<AnalyticExpr>,
    replacements: &[Option<Arc<AnalyticExpr>>],
) -> Arc<AnalyticExpr> {
    match expression.as_ref() {
        | AnalyticExpr::Coordinate(slot) => {
            replacements
                .get(*slot)
                .and_then(Option::as_ref)
                .map_or_else(|| Arc::clone(expression), Arc::clone)
        },
        | AnalyticExpr::Primitive(op, arguments) => {
            primitive(
                *op,
                arguments
                    .iter()
                    .map(|term| substitute(term, replacements))
                    .collect(),
            )
        },
        | AnalyticExpr::BinaryFunction(name, [a, b]) => {
            Arc::new(AnalyticExpr::BinaryFunction(
                Arc::clone(name),
                [substitute(a, replacements), substitute(b, replacements)],
            ))
        },
        | _ => Arc::clone(expression),
    }
}

impl EndpointCell {
    pub(super) fn endpoint_radius(
        &self,
        axis: usize,
        value: &Rational,
        distance: &Rational,
    ) -> Option<Rational> {
        let change = self.inversions.get(axis)?.as_ref()?;
        (&change.point == value && distance.is_positive() && distance <= &change.width)
            .then(|| distance.recip())
    }

    pub(super) fn inverted(
        &self,
        axis: usize,
    ) -> bool {
        self.inversions.get(axis).is_some_and(Option::is_some)
    }

    pub(super) fn within_radius(
        &self,
        axis: usize,
        radius: &Rational,
    ) -> bool {
        if let Some(change) = self.inversions.get(axis).and_then(Option::as_ref) {
            let distance = if change.from_lower {
                &change.point + &change.width
            } else {
                &change.point - &change.width
            };
            return change.point.abs().max(distance.abs()) <= *radius;
        }
        self.claim.axes.get(axis).is_some_and(|axis| {
            [&axis.lower, &axis.upper].iter().all(|endpoint| {
                endpoint
                    .as_ref()
                    .and_then(numeric)
                    .is_some_and(|(point, _)| point.abs() < *radius)
            })
        })
    }

    pub(super) fn at_endpoint(
        &self,
        axis: usize,
        value: &Rational,
    ) -> bool {
        self.inversions
            .get(axis)
            .and_then(Option::as_ref)
            .is_some_and(|change| &change.point == value)
    }
}

pub(super) fn conclusion(pieces: &[ConvergenceCertificate]) -> Conclusion {
    let has = |kind| pieces.iter().any(|proof| proof.conclusion() == kind);
    if has(Conclusion::Divergent) {
        Conclusion::Divergent
    } else if has(Conclusion::NotAbsolute) {
        Conclusion::NotAbsolute
    } else if has(Conclusion::Conditional) {
        Conclusion::Conditional
    } else if has(Conclusion::Convergent) {
        Conclusion::Convergent
    } else {
        Conclusion::Absolute
    }
}
