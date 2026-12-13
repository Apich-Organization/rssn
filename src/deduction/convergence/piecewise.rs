//! Independent lexical branches of a one-dimensional measure expression.

use super::AnalyticExpr;
use super::Arc;
use super::BTreeSet;
use super::BoxAxis;
use super::BoxEndpoint;
use super::Context;
use super::ConvergenceCertificate;
use super::ConvergenceClaim;
use super::ConvergenceConclusion;
use super::ConvergenceDecision;
use super::ConvergenceMeasure;
use super::ConvergenceUnknown;
use super::GeometricFactor;
use super::ProofSupport;
use super::Rational;
use super::RealForm;
use super::Replay;
use super::interior;
use super::numeric;

/// Separate expressions on the open cells formed by the cuts. A cut's
/// own value is evaluated independently, and only on a measure that can
/// assign that point positive mass.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct PiecewiseConvergenceClaim {
    /// Original one-dimensional domain.
    pub axis: BoxAxis,
    /// Choice of real Lebesgue or integer counting measure.
    pub measure: ConvergenceMeasure,
    /// Strictly ordered rational cuts in the interior of the domain.
    pub cuts: Vec<Rational>,
    /// Expressions in axis order, with exactly one more cell than cuts.
    pub cells: Vec<Arc<AnalyticExpr>>,
    /// Cut-point expressions in cut order. A value is required at every
    /// integer cut for counting measure. Lebesgue measure ignores them.
    pub cut_values: Vec<Option<Arc<AnalyticExpr>>>,
    /// An exact geometric factor on the one counting coordinate, if any.
    pub geometric_ratio: Option<Rational>,
    /// Finite outer source symbols eliminated during lowering, if any.
    pub outer_symbols: BTreeSet<Arc<str>>,
}

/// A certificate tying the exact partition and all branch proofs together.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct PiecewiseConvergenceCertificate {
    claim: PiecewiseConvergenceClaim,
    pieces: Vec<ConvergenceCertificate>,
}

impl PiecewiseConvergenceCertificate {
    /// Exact parent claim, including the selected branch at counting cuts.
    #[must_use]
    pub const fn claim(&self) -> &PiecewiseConvergenceClaim {
        &self.claim
    }

    /// Mathematical conclusion with all improper limits taken independently.
    #[must_use]
    pub fn conclusion(&self) -> ConvergenceConclusion {
        let results: Vec<_> = self
            .pieces
            .iter()
            .map(ConvergenceCertificate::conclusion)
            .collect();
        interior::combine(&results)
    }

    /// Rational upper bound on the absolute mass, if every branch supplied
    /// a numeric bound as well as a proof of absolute convergence.
    #[must_use]
    pub fn quantitative_bound(&self) -> Option<Rational> {
        self.pieces
            .iter()
            .map(ConvergenceCertificate::quantitative_bound)
            .sum()
    }
}

impl Context {
    /// Check the independently selected open branches, plus every cut point
    /// in the support of counting measure. Each Lebesgue endpoint limit is
    /// taken from its own branch of the partition.
    ///
    /// # Errors
    /// Returns the first unresolved branch or an unsupported partition.
    pub fn decide_piecewise_convergence(
        &self,
        claim: PiecewiseConvergenceClaim,
    ) -> Result<PiecewiseConvergenceCertificate, ConvergenceUnknown> {
        let pieces = subclaims(&claim)
            .ok_or(ConvergenceUnknown::UnsupportedForm)?
            .into_iter()
            .map(|statement| {
                match self.decide_improper_convergence(statement) {
                    | ConvergenceDecision::Proven(proof) => Ok(proof),
                    | ConvergenceDecision::Unknown(reason) => Err(reason),
                }
            })
            .collect::<Result<Vec<_>, _>>()?;
        Ok(PiecewiseConvergenceCertificate { claim, pieces })
    }

    /// Replay each cell, including the exact partition and cut conventions.
    #[must_use]
    pub fn check_piecewise_convergence(
        &self,
        claim: &PiecewiseConvergenceClaim,
        proof: &PiecewiseConvergenceCertificate,
    ) -> bool {
        self.check_piecewise_using(claim, proof, &mut Replay::Fast)
    }

    /// Replay a piecewise certificate and recover its lexical support.
    #[must_use]
    pub fn check_piecewise_convergence_with_support(
        &self,
        claim: &PiecewiseConvergenceClaim,
        proof: &PiecewiseConvergenceCertificate,
    ) -> Option<ProofSupport> {
        Replay::collect(|replay| self.check_piecewise_using(claim, proof, replay))
    }

    fn check_piecewise_using(
        &self,
        claim: &PiecewiseConvergenceClaim,
        proof: &PiecewiseConvergenceCertificate,
        replay: &mut Replay<'_>,
    ) -> bool {
        if claim != &proof.claim {
            return false;
        }
        let Some(expected) = subclaims(claim) else {
            return false;
        };
        expected.len() == proof.pieces.len()
            && expected.iter().zip(&proof.pieces).all(|(claim, proof)| {
                self.check_convergence_with_policy(claim, proof, true, replay)
            })
    }
}

fn subclaims(claim: &PiecewiseConvergenceClaim) -> Option<Vec<ConvergenceClaim>> {
    let n = claim.cuts.len();
    if n > 48
        || claim.cells.len() != n.checked_add(1)?
        || claim.cut_values.len() != n
        || claim.cuts.iter().any(|q| q.denom() <= &0.into())
        || claim
            .cuts
            .windows(2)
            .any(|pair| pair.first() >= pair.last())
    {
        return None;
    }
    if let Some(first) = claim.cuts.first()
        && let Some(lower) = &claim.axis.lower
        && numeric(lower)?.0 >= first
    {
        return None;
    }
    if let Some(last) = claim.cuts.last()
        && let Some(upper) = &claim.axis.upper
        && numeric(upper)?.0 <= last
    {
        return None;
    }
    let mut lower = claim.axis.lower.clone();
    let mut pieces = Vec::new();
    let statement = |expression, lower, upper| {
        ConvergenceClaim {
            expression,
            axes: vec![BoxAxis { lower, upper }],
            measures: vec![claim.measure],
            geometric_factors: claim
                .geometric_ratio
                .iter()
                .map(|ratio| {
                    GeometricFactor {
                        coordinate: 0,
                        ratio: ratio.clone(),
                    }
                })
                .collect(),
            outer_symbols: claim.outer_symbols.clone(),
        }
    };
    for ((cut, expression), value) in claim.cuts.iter().zip(&claim.cells).zip(&claim.cut_values) {
        let boundary = BoxEndpoint::Open(RealForm::constant(cut.clone()));
        pieces.push(statement(
            Arc::clone(expression),
            lower,
            Some(boundary.clone()),
        ));
        if claim.measure == ConvergenceMeasure::Counting && cut.is_integer() {
            let endpoint = Some(BoxEndpoint::Closed(RealForm::constant(cut.clone())));
            let value = Arc::clone(value.as_ref()?);
            pieces.push(statement(value, endpoint.clone(), endpoint));
        }
        lower = Some(boundary);
    }
    pieces.push(statement(
        Arc::clone(claim.cells.last()?),
        lower,
        claim.axis.upper.clone(),
    ));
    Some(pieces)
}
