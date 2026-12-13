//! One-dimensional partition at all isolated real events of an expression.
//! Lebesgue convergence on this cover certifies a finite-null extension.
//! Counting measure checks the original value at every included integer.

mod model;
mod roots;

use std::cmp::Ordering;

use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

use super::BoxAxis;
use super::BoxEndpoint;
use super::Context;
use super::ConvergenceCertificate;
use super::ConvergenceClaim;
use super::ConvergenceConclusion as Conclusion;
use super::ConvergenceMeasure;
use super::Evidence;
use super::Rational;
use super::RealForm;
use super::Replay;
use super::endpoints::numeric_endpoint;
use model::LocalBound;
use model::LocalExpr;
use roots::Isolation;

const MAX_REFINEMENTS: usize = 96;

#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct InteriorProof {
    root_intervals: Vec<Isolation>,
    pieces: Vec<Piece>,
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum Piece {
    Regular(ConvergenceCertificate),
    Isolated(LocalPiece),
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct LocalPiece {
    isolation: Isolation,
    left: LocalBound,
    right: LocalBound,
}

impl LocalPiece {
    fn bounds(&self) -> impl Iterator<Item = &LocalBound> {
        [&self.left, &self.right].into_iter()
    }

    fn quantitative_bound(&self) -> Option<Rational> {
        let width = self.isolation.width();
        self.bounds().map(|side| side.integral_bound(&width)).sum()
    }

    fn conclusion(&self) -> Option<Conclusion> {
        if self.bounds().any(LocalBound::ordinary_divergent) {
            Some(Conclusion::Divergent)
        } else if self.bounds().any(LocalBound::divergent) {
            Some(Conclusion::NotAbsolute)
        } else {
            self.quantitative_bound().map(|_| Conclusion::Absolute)
        }
    }
}

#[derive(Debug)]
enum ExpectedPiece {
    Regular(ConvergenceClaim),
    Isolated(Box<LocalPiece>),
}

struct Partition {
    roots: Vec<Isolation>,
    pieces: Vec<ExpectedPiece>,
}

fn narrowed_claim(
    claim: &ConvergenceClaim,
    lower: Option<BoxEndpoint>,
    upper: Option<BoxEndpoint>,
) -> ConvergenceClaim {
    let mut subclaim = claim.clone();
    subclaim.axes = vec![BoxAxis { lower, upper }];
    subclaim
}

fn closed(value: &Rational) -> BoxEndpoint {
    BoxEndpoint::Closed(RealForm::constant(value.clone()))
}

fn point(endpoint: Option<&BoxEndpoint>) -> Result<Option<&Rational>, super::ConvergenceUnknown> {
    Ok(numeric_endpoint(endpoint)?.map(|(rational, _)| rational))
}

fn partition(claim: &ConvergenceClaim) -> Option<Partition> {
    let ([axis], [measure]) = (claim.axes.as_slice(), claim.measures.as_slice()) else {
        return None;
    };
    let source_lower = point(axis.lower.as_ref()).ok()?;
    let source_upper = point(axis.upper.as_ref()).ok()?;
    if matches!((source_lower, source_upper), (Some(a), Some(b)) if a >= b) {
        return None;
    }
    let (expression, sturm) = roots::event_sequence(&claim.expression)?;
    let mut left = axis.lower.clone();
    let mut roots = Vec::new();
    let mut pieces = Vec::new();
    for mut interval in roots::isolate(&sturm)? {
        if let Some(lower) = source_lower
            && interval.compare(&sturm, lower)? != Ordering::Greater
        {
            continue;
        }
        if let Some(upper) = source_upper
            && interval.compare(&sturm, upper)? != Ordering::Less
        {
            continue;
        }
        let mut local = None;
        for _ in 0..MAX_REFINEMENTS {
            let is_inside = source_lower.is_none_or(|bound| bound < &interval.lower)
                && source_upper.is_none_or(|bound| bound > &interval.upper);
            if is_inside && interval.width() <= Rational::one() {
                match measure {
                    | ConvergenceMeasure::Lebesgue => {
                        if let (Some(a), Some(b)) = (
                            expression.bound(&interval, &sturm, true),
                            expression.bound(&interval, &sturm, false),
                        ) {
                            let piece = LocalPiece {
                                isolation: interval.clone(),
                                left: a,
                                right: b,
                            };
                            if piece.conclusion().is_some() {
                                local = Some(ExpectedPiece::Isolated(Box::new(piece)));
                                break;
                            }
                        }
                    },
                    | ConvergenceMeasure::Counting => {
                        if !interval.lower.is_integer() && !interval.upper.is_integer() {
                            let a = interval.lower.ceil();
                            let b = interval.upper.floor();
                            local = Some(ExpectedPiece::Regular(narrowed_claim(
                                claim,
                                Some(closed(&a)),
                                Some(closed(&b)),
                            )));
                            break;
                        }
                    },
                }
            }
            interval.tighten(&sturm)?;
        }
        let local = local?;
        pieces.push(ExpectedPiece::Regular(narrowed_claim(
            claim,
            left,
            Some(closed(&interval.lower)),
        )));
        pieces.push(local);
        left = Some(closed(&interval.upper));
        roots.push(interval);
    }
    if roots.is_empty() {
        return None;
    }
    pieces.push(ExpectedPiece::Regular(narrowed_claim(
        claim,
        left,
        axis.upper.clone(),
    )));
    Some(Partition { roots, pieces })
}

impl InteriorProof {
    pub(super) fn derive(
        context: &Context,
        claim: &ConvergenceClaim,
    ) -> Option<Self> {
        let plan = partition(claim)?;
        let pieces = plan
            .pieces
            .into_iter()
            .map(|cell| {
                Some(match cell {
                    | ExpectedPiece::Isolated(evidence) => Piece::Isolated(*evidence),
                    | ExpectedPiece::Regular(claim) => {
                        let evidence = context.find_convergence_with_endpoints(&claim).ok()?;
                        Piece::Regular(ConvergenceCertificate { claim, evidence })
                    },
                })
            })
            .collect::<Option<_>>()?;
        Some(Self {
            root_intervals: plan.roots,
            pieces,
        })
    }

    pub(super) fn check(
        &self,
        context: &Context,
        claim: &ConvergenceClaim,
        replay: &mut Replay<'_>,
    ) -> bool {
        let Some(plan) = partition(claim) else {
            return false;
        };
        if self.root_intervals != plan.roots {
            return false;
        }
        self.pieces.len() == plan.pieces.len()
            && self
                .pieces
                .iter()
                .zip(&plan.pieces)
                .all(|(stored, expected)| {
                    match (stored, expected) {
                        | (Piece::Isolated(a), ExpectedPiece::Isolated(b)) => a == b.as_ref(),
                        | (Piece::Regular(proof), ExpectedPiece::Regular(claim)) => {
                            !matches!(proof.evidence, Evidence::Interior { .. })
                                && context.check_convergence_using(claim, proof, replay)
                        },
                        | _ => false,
                    }
                })
    }

    pub(super) fn conclusion(&self) -> Option<Conclusion> {
        let results = self
            .pieces
            .iter()
            .map(|p| {
                match p {
                    | Piece::Regular(proof) => Some(proof.conclusion()),
                    | Piece::Isolated(proof) => proof.conclusion(),
                }
            })
            .collect::<Option<Vec<_>>>()?;
        Some(combine(&results))
    }

    pub(super) fn root_intervals(&self) -> impl Iterator<Item = (&Rational, &Rational)> {
        self.root_intervals
            .iter()
            .map(|interval| (&interval.lower, &interval.upper))
    }

    pub(super) fn quantitative_bound(&self) -> Option<Rational> {
        self.pieces
            .iter()
            .map(|p| {
                match p {
                    | Piece::Regular(proof) => proof.quantitative_bound(),
                    | Piece::Isolated(proof) => proof.quantitative_bound(),
                }
            })
            .sum()
    }

    pub(super) fn far_tail_bound(
        &self,
        radius: &Rational,
    ) -> Option<Rational> {
        if self
            .root_intervals()
            .any(|(a, b)| a.abs().max(b.abs()) >= *radius)
        {
            return None;
        }
        let mut total = Rational::zero();
        for piece in &self.pieces {
            let Piece::Regular(proof) = piece else {
                continue;
            };
            if let [axis] = proof.claim.axes.as_slice()
                && matches!((point(axis.lower.as_ref()).ok()?, point(axis.upper.as_ref()).ok()?),
                    (Some(a), Some(b)) if a.abs().max(b.abs()) < *radius)
            {
                continue;
            }
            total += proof.tail_bound(0, radius)?;
        }
        Some(total)
    }
}

pub(super) fn combine(results: &[Conclusion]) -> Conclusion {
    let has = |result| results.contains(&result);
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

#[cfg(test)]
mod tests {
    use super::super::AnalyticExpr;
    use super::super::Arc;
    use super::super::BTreeSet;
    use super::super::Op;
    use super::*;

    #[test]
    fn root_omission_and_inexact_brackets_fail_independent_replay() {
        let t = Arc::new(AnalyticExpr::Coordinate(0));
        let constant = |n: i32| Arc::new(AnalyticExpr::Rational(Rational::from_integer(n.into())));
        let square = Arc::new(AnalyticExpr::Primitive(Op::IntegerPower(2), vec![t]));
        let polynomial = Arc::new(AnalyticExpr::Primitive(
            Op::Subtract,
            vec![square, constant(2)],
        ));
        let expression = Arc::new(AnalyticExpr::Primitive(
            Op::Divide,
            vec![constant(1), polynomial],
        ));
        let statement = ConvergenceClaim {
            expression,
            axes: vec![BoxAxis {
                lower: Some(closed(&Rational::from_integer((-2).into()))),
                upper: Some(closed(&Rational::from_integer(2.into()))),
            }],
            measures: vec![ConvergenceMeasure::Lebesgue],
            geometric_factors: Vec::new(),
            outer_symbols: BTreeSet::new(),
        };
        let context = Context::default();
        let mut proof = InteriorProof::derive(&context, &statement).unwrap();
        assert_eq!(proof.root_intervals.len(), 2);
        assert!(proof.check(&context, &statement, &mut Replay::Fast));
        let original = proof.clone();
        proof.root_intervals.pop();
        assert!(!proof.check(&context, &statement, &mut Replay::Fast));
        proof = original;
        proof.root_intervals[0].upper = Rational::zero();
        assert!(!proof.check(&context, &statement, &mut Replay::Fast));
    }
}
