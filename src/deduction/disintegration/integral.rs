//! Checked interchange using both disintegrations of a finite joint measure.

use std::collections::BTreeSet;

use num_traits::One;
use num_traits::Zero;

use super::super::AnalyticExpr;
use super::super::BoxEndpoint;
use super::super::MeasureIntegralCertificate;
use super::super::MeasureIntegralClaim;
use super::super::MeasureIntegralDecision;
use super::super::MeasureIntegralUnknown;
use super::super::ProductIntegralTheorem;
use super::super::ProofSupport;
use super::super::RealForm;
use super::super::support::Replay;
use super::Arc;
use super::AtomicMass;
use super::BoxAxis;
use super::Context;
use super::DisintegrationCertificate;
use super::DisintegrationUnknown;
use super::FiniteJointMeasure;
use super::MeasureExpr;
use super::ObservationCell;
use super::Rational;
use super::partition::Table;
use super::partition::validate_syntax;

const MAX_INTEGRAND_NODES: usize = 192;
const MAX_INTEGRAL_PIECES: usize = 512;

/// One integral with respect to the joint measure. Slot zero is the label
/// and slot one is the observation. Either checked kernel may be used for
/// an iterated integral of this same function.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct DisintegratedIntegralClaim {
    /// A finite joint measure with a checkable pair of disintegrations.
    pub measure: FiniteJointMeasure,
    /// Integrand with the original joint coordinate names replaced by slots.
    pub integrand: Arc<AnalyticExpr>,
    /// Finite outer symbols required by the original formal request.
    pub outer_symbols: BTreeSet<Arc<str>>,
}

/// The two disintegrations and signed or nonnegative integral evidence on
/// every positive joint cell.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct DisintegratedIntegralCertificate {
    claim: DisintegratedIntegralClaim,
    disintegration: DisintegrationCertificate,
    theorem: ProductIntegralTheorem,
    pieces: Vec<MeasureIntegralCertificate>,
}

impl DisintegratedIntegralCertificate {
    /// Exact source of the checked interchange.
    #[must_use]
    pub const fn claim(&self) -> &DisintegratedIntegralClaim {
        &self.claim
    }

    /// Both measured marginal and conditional axes used to change order.
    #[must_use]
    pub const fn disintegration(&self) -> &DisintegrationCertificate {
        &self.disintegration
    }

    /// The nonnegative or absolute-integrability theorem that was checked.
    #[must_use]
    pub const fn theorem(&self) -> ProductIntegralTheorem {
        self.theorem
    }

    /// Number of positive coefficients of the checked joint cell table.
    #[must_use]
    pub const fn supporting_cells(&self) -> usize {
        self.pieces.len()
    }
}

/// An unsupported source or a specific conditional integral lacking proof.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum DisintegratedIntegralUnknown {
    /// The joint measure could not be disintegrated by the finite model.
    Disintegration(DisintegrationUnknown),
    /// The integral syntax or the number of supporting cells exceeds the model.
    Integrand(DisintegrationUnknown),
    /// An actual positive joint cell has an unproved integrability condition.
    Cell {
        /// Exact label of the failing cell.
        label: Rational,
        /// Observation carrier of the failing cell.
        cell: ObservationCell,
        /// Missing assumption from ordinary measure checking.
        requirement: MeasureIntegralUnknown,
    },
    /// An outer symbol lacks a finite-real declaration.
    RealScalar(Arc<str>),
}

/// Checked reordering result for a disintegrated joint integral.
#[derive(Clone, Debug, Eq, PartialEq)]
#[allow(
    clippy::large_enum_variant,
    reason = "Callers match the public cell diagnostic by value. Only internal error paths box it."
)]
pub enum DisintegratedIntegralDecision {
    /// Both possible iterated integrals represent the checked joint integral.
    Proven(Box<DisintegratedIntegralCertificate>),
    /// The requested interchange is outside the proved domain.
    Unknown(DisintegratedIntegralUnknown),
}

impl Context {
    /// Check interchange of the two axes of this joint measure. Prefer
    /// absolute integrability when available, and otherwise try Tonelli.
    #[must_use]
    pub fn decide_disintegrated_integral(
        &self,
        claim: DisintegratedIntegralClaim,
    ) -> DisintegratedIntegralDecision {
        self.decide_disintegrated_integral_using(claim, None)
    }

    /// Check only the requested joint integral theorem.
    #[must_use]
    pub fn decide_disintegrated_integral_for(
        &self,
        claim: DisintegratedIntegralClaim,
        theorem: ProductIntegralTheorem,
    ) -> DisintegratedIntegralDecision {
        self.decide_disintegrated_integral_using(claim, Some(theorem))
    }

    fn decide_disintegrated_integral_using(
        &self,
        claim: DisintegratedIntegralClaim,
        theorem: Option<ProductIntegralTheorem>,
    ) -> DisintegratedIntegralDecision {
        let derive = || -> Result<_, Box<DisintegratedIntegralUnknown>> {
            validate_integrand(self, &claim)?;
            let table = Table::derive(self, &claim.measure)
                .map_err(DisintegratedIntegralUnknown::Disintegration)?;
            let disintegration = DisintegrationCertificate::derive(claim.measure.clone(), &table)
                .ok_or(DisintegratedIntegralUnknown::Disintegration(
                DisintegrationUnknown::UnsupportedDomain,
            ))?;
            let cells = integral_cells(&claim, &table)?;
            let prove = |theorem| {
                self.disintegrated_pieces(&cells, theorem)
                    .map(|pieces| (theorem, pieces))
            };
            let (theorem, pieces) = match theorem {
                | Some(theorem) => prove(theorem),
                | None => {
                    prove(ProductIntegralTheorem::Fubini)
                        .or_else(|_| prove(ProductIntegralTheorem::Tonelli))
                },
            }?;
            Ok(DisintegratedIntegralCertificate {
                claim,
                disintegration,
                theorem,
                pieces,
            })
        };
        match derive() {
            | Ok(proof) => DisintegratedIntegralDecision::Proven(Box::new(proof)),
            | Err(reason) => DisintegratedIntegralDecision::Unknown(*reason),
        }
    }

    fn disintegrated_pieces(
        &self,
        cells: &[IntegralCell<'_>],
        theorem: ProductIntegralTheorem,
    ) -> Result<Vec<MeasureIntegralCertificate>, Box<DisintegratedIntegralUnknown>> {
        cells
            .iter()
            .map(|cell| {
                match self.decide_measure_integral_for(cell.claim.clone(), theorem) {
                    | MeasureIntegralDecision::Proven(proof) => Ok(*proof),
                    | MeasureIntegralDecision::Unknown(requirement) => {
                        Err(Box::new(DisintegratedIntegralUnknown::Cell {
                            label: cell.label.clone(),
                            cell: cell.cell.clone(),
                            requirement,
                        }))
                    },
                }
            })
            .collect()
    }

    /// Check both joint density recombinations and all measured pieces.
    #[must_use]
    pub fn check_disintegrated_integral(
        &self,
        claim: &DisintegratedIntegralClaim,
        proof: &DisintegratedIntegralCertificate,
    ) -> bool {
        self.check_disintegrated_integral_using(claim, proof, &mut Replay::Fast)
    }

    /// Replay and report precisely the premises used by the measured pieces.
    #[must_use]
    pub fn check_disintegrated_integral_with_support(
        &self,
        claim: &DisintegratedIntegralClaim,
        proof: &DisintegratedIntegralCertificate,
    ) -> Option<ProofSupport> {
        Replay::collect(|replay| self.check_disintegrated_integral_using(claim, proof, replay))
    }

    fn check_disintegrated_integral_using(
        &self,
        claim: &DisintegratedIntegralClaim,
        proof: &DisintegratedIntegralCertificate,
        replay: &mut Replay<'_>,
    ) -> bool {
        if claim != &proof.claim
            || proof.disintegration.claim() != &claim.measure
            || validate_integrand(self, claim).is_err()
        {
            return false;
        }
        let Ok(table) = Table::derive(self, &claim.measure) else {
            return false;
        };
        if !proof.disintegration.check(&table) {
            return false;
        }
        let Ok(cells) = integral_cells(claim, &table) else {
            return false;
        };
        replay.real_inputs(|names| names.extend(claim.outer_symbols.iter().cloned()));
        cells.len() == proof.pieces.len()
            && cells.iter().zip(&proof.pieces).all(|(cell, piece)| {
                piece.theorem() == proof.theorem
                    && replay.subproof(
                        || self.check_measure_integral(&cell.claim, piece),
                        || self.check_measure_integral_with_support(&cell.claim, piece),
                    )
            })
    }
}

fn validate_integrand(
    context: &Context,
    claim: &DisintegratedIntegralClaim,
) -> Result<(), Box<DisintegratedIntegralUnknown>> {
    if let Some(name) = claim
        .outer_symbols
        .iter()
        .find(|name| !context.declares_real(name))
    {
        return Err(Box::new(DisintegratedIntegralUnknown::RealScalar(
            Arc::clone(name),
        )));
    }
    let mut budget = MAX_INTEGRAND_NODES;
    validate_syntax(&claim.integrand, 2, &mut budget)
        .map_err(|why| Box::new(DisintegratedIntegralUnknown::Integrand(why)))
}

struct IntegralCell<'a> {
    label: &'a Rational,
    cell: &'a ObservationCell,
    claim: MeasureIntegralClaim,
}

fn integral_cells<'a>(
    claim: &DisintegratedIntegralClaim,
    table: &'a Table,
) -> Result<Vec<IntegralCell<'a>>, Box<DisintegratedIntegralUnknown>> {
    let mut cells = Vec::new();
    for (label, row) in table.labels.iter().zip(&table.coefficients) {
        let integrand = on_label(&claim.integrand, label);
        for (cell, coefficient) in table.cells.iter().zip(row) {
            if coefficient.is_zero() {
                continue;
            }
            if cells.len() >= MAX_INTEGRAL_PIECES {
                return Err(Box::new(DisintegratedIntegralUnknown::Integrand(
                    DisintegrationUnknown::Budget,
                )));
            }
            let (measure, axis) = match cell {
                | ObservationCell::Point(point) => {
                    (
                        MeasureExpr::FiniteAtomic(vec![AtomicMass {
                            point: point.clone(),
                            weight: Rational::one(),
                        }]),
                        BoxAxis {
                            lower: Some(BoxEndpoint::Closed(RealForm::constant(point.clone()))),
                            upper: Some(BoxEndpoint::Closed(RealForm::constant(point.clone()))),
                        },
                    )
                },
                | ObservationCell::Interval { lower, upper } => {
                    (
                        MeasureExpr::Lebesgue,
                        BoxAxis {
                            lower: Some(BoxEndpoint::Open(RealForm::constant(lower.clone()))),
                            upper: Some(BoxEndpoint::Open(RealForm::constant(upper.clone()))),
                        },
                    )
                },
            };
            cells.push(IntegralCell {
                label,
                cell,
                claim: MeasureIntegralClaim {
                    integrand: Arc::clone(&integrand),
                    measure,
                    ambient: vec![axis],
                    outer_symbols: claim.outer_symbols.clone(),
                },
            });
        }
    }
    Ok(cells)
}

fn on_label(
    expression: &Arc<AnalyticExpr>,
    label: &Rational,
) -> Arc<AnalyticExpr> {
    match expression.as_ref() {
        | AnalyticExpr::Coordinate(0) => Arc::new(AnalyticExpr::Rational(label.clone())),
        | AnalyticExpr::Coordinate(_) => Arc::new(AnalyticExpr::Coordinate(0)),
        | AnalyticExpr::Primitive(operator, children) => {
            Arc::new(AnalyticExpr::Primitive(
                *operator,
                children
                    .iter()
                    .map(|child| on_label(child, label))
                    .collect(),
            ))
        },
        | AnalyticExpr::BinaryFunction(function, [a, b]) => {
            Arc::new(AnalyticExpr::BinaryFunction(
                Arc::clone(function),
                [on_label(a, label), on_label(b, label)],
            ))
        },
        | AnalyticExpr::Rational(_) | AnalyticExpr::Free(_) => Arc::clone(expression),
    }
}
