//! Minimal Trusted Proof Kernel (TPK) unifying all deduction certificates.
//!
//! Unifies scalar linear/propositional certificates, higher-order typed proofs,
//! analytic regularity certificates, convergence certificates, measure-integral
//! certificates, disintegration certificates, float-class transfer witnesses,
//! and nonlinear polynomial sign witnesses under one composable [`Judgment`] and
//! [`ProofTerm`] algebra.

mod replay;

use std::sync::Arc;
use std::sync::atomic::AtomicU32;
use std::sync::atomic::Ordering;

use super::Certificate;
use super::Context;
use super::ConvergenceCertificate;
use super::DisintegrationCertificate;
use super::FloatClassTest;
use super::FloatClasses;
use super::MeasureIntegralCertificate;
use super::OperatorCommutativityCertificate;
use super::PolySignChecker;
use super::PolySignWitness;
use super::Predicate;
use super::ProofDiagnostic;
use super::ProofSupport;
use super::RegularityCertificate;
use super::Relation;
use super::higher_order;
use crate::rules::calculus::IntegrationCertificate;
use crate::rules::calculus::IntegrationMethod;
use crate::rules::calculus::IntegrationObstructionScope;
use crate::rules::calculus::SummationCertificate;
use crate::rules::poly::groebner_cert::GroebnerCertificate;
use crate::rules::poly::groebner_cert::MonomialOrder;
use crate::rules::solve::qe_cad::CadCertificate;
use crate::rules::solve::qe_cad::CadDecision;
use crate::rules::solve::qe_poly::MPoly;

/// Identifier of an independently verified [`Judgment`] inside a proof trace.
pub type JudgmentId = u32;

static NEXT_JUDGMENT_ID: AtomicU32 = AtomicU32::new(1);

fn alloc_judgment_id() -> JudgmentId {
    NEXT_JUDGMENT_ID.fetch_add(1, Ordering::Relaxed)
}

/// A witness that a floating-point expression stays within `classes` under
/// IEEE-754 transfer semantics.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct FloatTransferWitness {
    /// Expression or symbol being classified.
    pub expr: String,
    /// Guaranteed floating-point value classes.
    pub classes: FloatClasses,
    /// Whether NaN is excluded.
    pub excludes_nan: bool,
    /// Whether infinities are excluded.
    pub excludes_infinity: bool,
}

impl FloatTransferWitness {
    /// Constructs a float-class transfer witness from `classes`.
    #[must_use]
    pub fn new(
        expr: impl Into<String>,
        classes: FloatClasses,
    ) -> Self {
        Self {
            expr: expr.into(),
            classes,
            excludes_nan: classes.excludes(FloatClassTest::Nan.edge(true)),
            excludes_infinity: classes.excludes(FloatClasses::INFINITIES),
        }
    }
}

/// The claim established by a [`Judgment`].
#[derive(Clone, Debug, Eq, PartialEq)]
#[allow(
    clippy::large_enum_variant,
    reason = "The scalar claim is a public by-value predicate. Composite proof terms already share judgments through Arc."
)]
pub enum JudgmentClaim {
    /// A scalar proposition in the real theory.
    Scalar(Predicate),
    /// A higher-order typed proposition.
    HigherOrder(higher_order::Term),
    /// An analytic regularity claim on a box.
    Regularity(String),
    /// A convergence claim for an improper integral or series.
    Convergence(String),
    /// A measure-theoretic integral claim.
    MeasureIntegral(String),
    /// A measure disintegration claim.
    Disintegration(String),
    /// A floating-point class transfer claim.
    FloatTransfer {
        /// Target expression.
        expr: String,
        /// Proven float classes.
        classes: FloatClasses,
    },
    /// A nonlinear polynomial sign claim.
    PolySign {
        /// Target polynomial.
        poly: MPoly,
        /// Relation against zero.
        relation: Relation,
        /// Polynomial assumptions.
        assumptions: Vec<(MPoly, Relation)>,
    },
    /// A verified exact differential identity `D(primitive) = integrand`.
    DifferentialIdentity {
        /// The integrand expression.
        integrand: String,
        /// The integration variable.
        variable: String,
        /// The verified primitive expression.
        primitive: String,
        /// The exact verification method used.
        method: IntegrationMethod,
    },
    /// A proven elementary nonintegrability obstruction.
    IntegrationObstruction {
        /// The integrand expression.
        integrand: String,
        /// The integration variable.
        variable: String,
        /// The mathematical scope ruled out.
        scope: IntegrationObstructionScope,
    },
    /// An operator commutativity or analytic interchange claim.
    OperatorCommutativity(String),
    /// A certified Gröbner basis / ideal membership / Nullstellensatz claim.
    GroebnerBasis {
        /// Number of input generators.
        generators: usize,
        /// Number of reduced basis polynomials.
        basis_len: usize,
        /// Monomial order used for the basis.
        order: MonomialOrder,
    },
    /// A certified cylindrical algebraic decomposition decision.
    CadDecision {
        /// Ambient dimension (number of variables).
        variables: usize,
        /// Quantifier-elimination / sign-invariance decision.
        decision: CadDecision,
    },
    /// A certified Gosper or Zeilberger hypergeometric summation identity or obstruction.
    Summation(String),
    /// A composite claim derived by kernel combinators.
    Compound(String),
}

/// Composable proof-term algebra across all deduction sub-theories.
#[derive(Clone, Debug)]
pub enum ProofTerm {
    /// Exact scalar linear/propositional certificate.
    Scalar(Certificate),
    /// Higher-order natural deduction certificate.
    HigherOrder(Arc<higher_order::Certificate>),
    /// Analytic regularity certificate.
    Regularity(RegularityCertificate),
    /// Convergence certificate.
    Convergence(ConvergenceCertificate),
    /// Measure-theoretic integral certificate.
    MeasureIntegral(MeasureIntegralCertificate),
    /// Disintegration certificate.
    Disintegration(DisintegrationCertificate),
    /// IEEE-754 float-class transfer witness.
    FloatTransfer(FloatTransferWitness),
    /// Nonlinear polynomial sign witness (SOS or CAD cells).
    PolySign(PolySignWitness),
    /// Verified exact antiderivative identity.
    DifferentialIdentity {
        /// Method that established `D(primitive) = integrand`.
        method: IntegrationMethod,
    },
    /// Graph-independent elementary nonintegrability certificate.
    IntegrationObstruction(Box<IntegrationCertificate>),
    /// Operator commutativity / analytic interchange certificate.
    OperatorCommutativity(OperatorCommutativityCertificate),
    /// Certified Gröbner basis with cofactor matrix and S-polynomial witnesses.
    GroebnerBasis(Box<GroebnerCertificate>),
    /// Certified cylindrical algebraic decomposition with isolating intervals.
    CadDecision(Box<CadCertificate>),
    /// Certified Gosper / Zeilberger summation identity or obstruction witness.
    Summation(Box<SummationCertificate>),
    /// Compositional rule application over already-verified judgments.
    Compose {
        /// Name of the composition rule.
        rule: &'static str,
        /// Verified premise judgments.
        premises: Vec<Arc<Judgment>>,
    },
    /// Cut/transitivity combinator: `lemma` discharges or feeds `body`.
    Cut {
        /// Lemma judgment.
        lemma: Arc<Judgment>,
        /// Target judgment depending on the lemma.
        body: Arc<Judgment>,
    },
    /// Congruence combinator over verified child equalities.
    Congruence {
        /// Operator name.
        operator: String,
        /// Child equality judgments.
        children: Vec<Arc<Judgment>>,
    },
}

/// An independently checkable judgment carrying its proof term and minimal
/// lexical/domain support.
#[derive(Clone, Debug)]
pub struct Judgment {
    /// Unique judgment identifier for justification DAG references.
    pub id: JudgmentId,
    /// The proven claim.
    pub claim: JudgmentClaim,
    /// The proof term witnessing the claim.
    pub proof: ProofTerm,
    /// Minimal assumptions and real-input requirements used by the proof.
    pub support: ProofSupport,
}

impl Judgment {
    /// Wraps a scalar [`Certificate`] as a unified [`Judgment`].
    #[must_use]
    pub fn from_scalar(
        claim: Predicate,
        cert: Certificate,
        support: ProofSupport,
    ) -> Self {
        Self {
            id: alloc_judgment_id(),
            claim: JudgmentClaim::Scalar(claim),
            proof: ProofTerm::Scalar(cert),
            support,
        }
    }

    /// Wraps a higher-order [`higher_order::Certificate`] as a unified [`Judgment`].
    #[must_use]
    pub fn from_higher_order(
        claim: higher_order::Term,
        cert: Arc<higher_order::Certificate>,
        support: ProofSupport,
    ) -> Self {
        Self {
            id: alloc_judgment_id(),
            claim: JudgmentClaim::HigherOrder(claim),
            proof: ProofTerm::HigherOrder(cert),
            support,
        }
    }

    /// Wraps a [`RegularityCertificate`] as a unified [`Judgment`].
    #[must_use]
    pub fn from_regularity(
        claim: impl Into<String>,
        cert: RegularityCertificate,
        support: ProofSupport,
    ) -> Self {
        Self {
            id: alloc_judgment_id(),
            claim: JudgmentClaim::Regularity(claim.into()),
            proof: ProofTerm::Regularity(cert),
            support,
        }
    }

    /// Wraps a [`ConvergenceCertificate`] as a unified [`Judgment`].
    #[must_use]
    pub fn from_convergence(
        claim: impl Into<String>,
        cert: ConvergenceCertificate,
        support: ProofSupport,
    ) -> Self {
        Self {
            id: alloc_judgment_id(),
            claim: JudgmentClaim::Convergence(claim.into()),
            proof: ProofTerm::Convergence(cert),
            support,
        }
    }

    /// Wraps a [`MeasureIntegralCertificate`] as a unified [`Judgment`].
    #[must_use]
    pub fn from_measure_integral(
        claim: impl Into<String>,
        cert: MeasureIntegralCertificate,
        support: ProofSupport,
    ) -> Self {
        Self {
            id: alloc_judgment_id(),
            claim: JudgmentClaim::MeasureIntegral(claim.into()),
            proof: ProofTerm::MeasureIntegral(cert),
            support,
        }
    }

    /// Wraps a [`DisintegrationCertificate`] as a unified [`Judgment`].
    #[must_use]
    pub fn from_disintegration(
        claim: impl Into<String>,
        cert: DisintegrationCertificate,
        support: ProofSupport,
    ) -> Self {
        Self {
            id: alloc_judgment_id(),
            claim: JudgmentClaim::Disintegration(claim.into()),
            proof: ProofTerm::Disintegration(cert),
            support,
        }
    }

    /// Wraps a [`FloatClasses`] transfer witness as a unified [`Judgment`].
    #[must_use]
    pub fn from_float_transfer(
        witness: FloatTransferWitness,
        support: ProofSupport,
    ) -> Self {
        Self {
            id: alloc_judgment_id(),
            claim: JudgmentClaim::FloatTransfer {
                expr: witness.expr.clone(),
                classes: witness.classes,
            },
            proof: ProofTerm::FloatTransfer(witness),
            support,
        }
    }

    /// Wraps a [`PolySignWitness`] as a unified [`Judgment`].
    #[must_use]
    pub fn from_poly_sign(
        poly: MPoly,
        relation: Relation,
        assumptions: Vec<(MPoly, Relation)>,
        witness: PolySignWitness,
        support: ProofSupport,
    ) -> Self {
        Self {
            id: alloc_judgment_id(),
            claim: JudgmentClaim::PolySign {
                poly,
                relation,
                assumptions,
            },
            proof: ProofTerm::PolySign(witness),
            support,
        }
    }

    /// Wraps a verified differential identity `D(primitive) = integrand` as a unified [`Judgment`].
    #[must_use]
    pub fn from_differential_identity(
        integrand: impl Into<String>,
        variable: impl Into<String>,
        primitive: impl Into<String>,
        method: IntegrationMethod,
        support: ProofSupport,
    ) -> Self {
        Self {
            id: alloc_judgment_id(),
            claim: JudgmentClaim::DifferentialIdentity {
                integrand: integrand.into(),
                variable: variable.into(),
                primitive: primitive.into(),
                method,
            },
            proof: ProofTerm::DifferentialIdentity { method },
            support,
        }
    }

    /// Wraps a proven [`IntegrationCertificate`] obstruction as a unified [`Judgment`].
    #[must_use]
    pub fn from_integration_obstruction(
        integrand: impl Into<String>,
        variable: impl Into<String>,
        scope: IntegrationObstructionScope,
        certificate: IntegrationCertificate,
        support: ProofSupport,
    ) -> Self {
        Self {
            id: alloc_judgment_id(),
            claim: JudgmentClaim::IntegrationObstruction {
                integrand: integrand.into(),
                variable: variable.into(),
                scope,
            },
            proof: ProofTerm::IntegrationObstruction(Box::new(certificate)),
            support,
        }
    }

    /// Wraps an [`OperatorCommutativityCertificate`] as a unified [`Judgment`].
    #[must_use]
    pub fn from_operator_commutativity(
        certificate: OperatorCommutativityCertificate,
        support: ProofSupport,
    ) -> Self {
        Self {
            id: alloc_judgment_id(),
            claim: JudgmentClaim::OperatorCommutativity(certificate.description()),
            proof: ProofTerm::OperatorCommutativity(certificate),
            support,
        }
    }

    /// Wraps a [`GroebnerCertificate`] as a unified [`Judgment`].
    #[must_use]
    pub fn from_groebner(
        certificate: GroebnerCertificate,
        support: ProofSupport,
    ) -> Self {
        Self {
            id: alloc_judgment_id(),
            claim: JudgmentClaim::GroebnerBasis {
                generators: certificate.generators.len(),
                basis_len: certificate.basis.len(),
                order: certificate.order,
            },
            proof: ProofTerm::GroebnerBasis(Box::new(certificate)),
            support,
        }
    }

    /// Wraps a [`CadCertificate`] as a unified [`Judgment`].
    #[must_use]
    pub fn from_cad(
        certificate: CadCertificate,
        support: ProofSupport,
    ) -> Self {
        Self {
            id: alloc_judgment_id(),
            claim: JudgmentClaim::CadDecision {
                variables: certificate.variables,
                decision: certificate.decision,
            },
            proof: ProofTerm::CadDecision(Box::new(certificate)),
            support,
        }
    }

    /// Wraps a [`SummationCertificate`] as a unified [`Judgment`].
    #[must_use]
    pub fn from_summation(
        description: impl Into<String>,
        certificate: SummationCertificate,
        support: ProofSupport,
    ) -> Self {
        Self {
            id: alloc_judgment_id(),
            claim: JudgmentClaim::Summation(description.into()),
            proof: ProofTerm::Summation(Box::new(certificate)),
            support,
        }
    }

    /// Composes multiple verified judgments into a new [`Judgment`], merging
    /// their [`ProofSupport`].
    #[must_use]
    pub fn compose(
        rule: &'static str,
        premises: Vec<Arc<Self>>,
        claim: JudgmentClaim,
    ) -> Self {
        let mut support = ProofSupport::default();
        for p in &premises {
            support.extend(p.support.clone());
        }
        Self {
            id: alloc_judgment_id(),
            claim,
            proof: ProofTerm::Compose { rule, premises },
            support,
        }
    }

    /// Applies a cut combinator between `lemma` and `body`, merging their
    /// [`ProofSupport`].
    #[must_use]
    pub fn cut(
        lemma: Arc<Self>,
        body: Arc<Self>,
    ) -> Self {
        let mut support = lemma.support.clone();
        support.extend(body.support.clone());
        Self {
            id: alloc_judgment_id(),
            claim: body.claim.clone(),
            proof: ProofTerm::Cut { lemma, body },
            support,
        }
    }

    /// Applies a congruence combinator over child equality judgments.
    #[must_use]
    pub fn congruence(
        operator: impl Into<String>,
        children: Vec<Arc<Self>>,
        claim: JudgmentClaim,
    ) -> Self {
        let mut support = ProofSupport::default();
        for c in &children {
            support.extend(c.support.clone());
        }
        Self {
            id: alloc_judgment_id(),
            claim,
            proof: ProofTerm::Congruence {
                operator: operator.into(),
                children,
            },
            support,
        }
    }

    fn verify_leaf(
        &self,
        context: &Context,
    ) -> Result<(), ProofDiagnostic> {
        match (&self.claim, &self.proof) {
            | (JudgmentClaim::Scalar(pred), ProofTerm::Scalar(cert)) => {
                if context.check_predicate(pred, cert) {
                    Ok(())
                } else {
                    Err(ProofDiagnostic::new(format!("{pred:?}")).with_attempted("TPK::Scalar"))
                }
            },
            | (
                JudgmentClaim::PolySign {
                    poly,
                    relation,
                    assumptions,
                },
                ProofTerm::PolySign(witness),
            ) => PolySignChecker::verify(witness, poly, assumptions, *relation),
            | (
                JudgmentClaim::FloatTransfer { expr, classes },
                ProofTerm::FloatTransfer(witness),
            ) => {
                if witness == &FloatTransferWitness::new(expr.clone(), *classes) {
                    Ok(())
                } else {
                    Err(
                        ProofDiagnostic::new(format!("float_class({})", witness.expr))
                            .with_attempted("TPK::FloatTransfer"),
                    )
                }
            },
            | (
                JudgmentClaim::OperatorCommutativity(text),
                ProofTerm::OperatorCommutativity(cert),
            ) if text == &cert.description() => cert.check(context),
            | (
                JudgmentClaim::GroebnerBasis {
                    generators,
                    basis_len,
                    order,
                },
                ProofTerm::GroebnerBasis(cert),
            ) if *generators == cert.generators.len()
                && *basis_len == cert.basis.len()
                && *order == cert.order =>
            {
                cert.verify()
                    .map_err(|msg| ProofDiagnostic::new(msg).with_attempted("TPK::GroebnerBasis"))
            },
            | (
                JudgmentClaim::CadDecision { variables, decision },
                ProofTerm::CadDecision(cert),
            ) if *variables == cert.variables && decision == &cert.decision => {
                cert.verify()
                    .map_err(|msg| ProofDiagnostic::new(msg).with_attempted("TPK::CadDecision"))
            },
            | (JudgmentClaim::Summation(_), ProofTerm::Summation(cert)) => {
                cert.verify()
                    .map_err(|msg| ProofDiagnostic::new(msg).with_attempted("TPK::Summation"))
            },
            | (JudgmentClaim::HigherOrder(term), ProofTerm::HigherOrder(cert)) => {
                higher_order::check(
                    &higher_order::Theory::default(),
                    &higher_order::Goal::closed(term.clone()),
                    cert,
                    higher_order::Limits::default(),
                )
                .map_err(|error| {
                    ProofDiagnostic::new(format!("{error:?}")).with_attempted("TPK::HigherOrder")
                })
            },
            | (JudgmentClaim::Regularity(_), ProofTerm::Regularity(cert))
                if cert.replay_in(context) =>
            {
                Ok(())
            },
            | (JudgmentClaim::Convergence(_), ProofTerm::Convergence(cert))
                if context.check_convergence(cert.claim(), cert) =>
            {
                Ok(())
            },
            | (JudgmentClaim::MeasureIntegral(_), ProofTerm::MeasureIntegral(cert))
                if context.check_measure_integral(cert.claim(), cert) =>
            {
                Ok(())
            },
            | (JudgmentClaim::Disintegration(_), ProofTerm::Disintegration(cert))
                if context.check_disintegration(cert.claim(), cert) =>
            {
                Ok(())
            },
            | _ => {
                Err(ProofDiagnostic::new("judgment claim/proof mismatch")
                    .with_attempted("TPK::verify"))
            },
        }
    }
}
