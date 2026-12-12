//! Evidence-bearing outcomes of indefinite integration. These describe
//! primitives on regular local branches, rather than equalities between
//! different choices of integration constant.

use super::integrate::Functions;
use super::risch;
use super::trager;
use crate::graph::Cx;
use crate::graph::NodeId;

/// A checked indefinite-integration result. `T` is the expression handle
/// used by the caller, which need not refer to the search graph.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum IntegrationDecision<T = NodeId> {
    /// An exact differential identity on the regular branch of the input.
    Solved {
        /// A choice of the primitive, up to locally constant functions.
        primitive: T,
        /// The exact verification method that established the derivative.
        kind: IntegrationMethod,
    },
    /// An exact reduction `input = D(primitive) + residual`.
    Partial {
        /// The integrated part of the input.
        primitive: T,
        /// The remaining integrand, without an integral wrapper.
        residual: T,
    },
    /// The named elementary fragment has a mathematical obstruction.
    ProvenObstruction {
        /// The class ruled out by the certificate.
        scope: IntegrationObstructionScope,
        /// The independently replayable verification recipe.
        certificate: IntegrationCertificate,
    },
    /// The available algorithms did not settle the request.
    Unknown {
        /// Why no verified conclusion was emitted.
        reason: IntegrationUnknown,
    },
}

impl<T> IntegrationDecision<T> {
    /// Translates result handles into the caller's expression representation.
    pub fn map_terms<U>(
        self,
        mut f: impl FnMut(T) -> U,
    ) -> IntegrationDecision<U> {
        match self {
            | Self::Solved { primitive, kind } => {
                IntegrationDecision::Solved {
                    primitive: f(primitive),
                    kind,
                }
            },
            | Self::Partial { primitive, residual } => {
                IntegrationDecision::Partial {
                    primitive: f(primitive),
                    residual: f(residual),
                }
            },
            | Self::ProvenObstruction { scope, certificate } => {
                IntegrationDecision::ProvenObstruction { scope, certificate }
            },
            | Self::Unknown { reason } => IntegrationDecision::Unknown { reason },
        }
    }

    /// Converts a settled integration outcome into a structured [`ProofDiagnostic`]
    /// for callers that need unified failure/obstruction reporting.
    #[must_use]
    pub fn diagnostic(
        &self,
        goal: impl Into<String>,
    ) -> crate::deduction::ProofDiagnostic {
        let diag =
            crate::deduction::ProofDiagnostic::new(goal).with_attempted("RischTragerBronstein");
        match self {
            | Self::Solved { .. } => diag,
            | Self::Partial { .. } => diag.with_attempted("PartialReduction"),
            | Self::ProvenObstruction { scope, .. } => {
                diag.with_counterexample(format!("Elementary obstruction: {scope:?}"))
            },
            | Self::Unknown { reason } => {
                match reason {
                    | IntegrationUnknown::InvalidRequest => {
                        diag.with_counterexample("Invalid integration request or variable")
                    },
                    | IntegrationUnknown::Cancelled => diag.with_budget_exhausted(true),
                    | IntegrationUnknown::NoVerifiedResult => {
                        diag.with_attempted("RecursiveFieldTower")
                    },
                }
            },
        }
    }
}

impl IntegrationDecision<NodeId> {
    /// Lifts a verified [`IntegrationDecision`] into the unified TPK [`Judgment`] algebra.
    #[must_use]
    pub fn to_judgment(
        &self,
        graph: &crate::graph::Graph,
        input: NodeId,
        x: NodeId,
    ) -> Option<crate::deduction::Judgment> {
        let integrand = graph.display(input);
        let variable = graph.display(x);
        match self {
            | Self::Solved { primitive, kind } => {
                Some(crate::deduction::Judgment::from_differential_identity(
                    integrand,
                    variable,
                    graph.display(*primitive),
                    *kind,
                    crate::deduction::ProofSupport::default(),
                ))
            },
            | Self::ProvenObstruction { scope, certificate } => {
                Some(crate::deduction::Judgment::from_integration_obstruction(
                    integrand,
                    variable,
                    *scope,
                    certificate.clone(),
                    crate::deduction::ProofSupport::default(),
                ))
            },
            | Self::Partial { .. } | Self::Unknown { .. } => None,
        }
    }
}

/// Source of the exact derivative check.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum IntegrationMethod {
    /// Rational differential equation and formal logarithmic derivatives.
    RationalDifferentialEquation,
    /// Differential identities in a reduced tower representation.
    DifferentialTower,
    /// Differential identities in an exact algebraic function field.
    AlgebraicFunctionField,
    /// An exact reduction and a registered special-function identity.
    SpecialFunctionIdentity,
}

/// The mathematical scope of a checked negative result.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum IntegrationObstructionScope {
    /// Elementary primitive of a transcendental hyperexponential term
    /// over the rational function field.
    RationalHyperexponential,
    /// Elementary primitive of a conjugate pair of Fourier modes with a
    /// transcendental phase generator over the rational function field.
    RationalFourier,
    /// Elementary primitive in a transcendental monomial extension of the
    /// rational function field, excluded by a nonconstant normal residue.
    NonconstantNormalResidue,
    /// A finite normal residue varies in an admitted mixed differential tower.
    RecursiveNormalResidue,
    /// A finite residue direction has no principal multiple on its relative Kummer model.
    RelativePrincipalDivisor,
    /// Exact failure of a forced positive-degree primitive equation or
    /// nonzero Laurent mode in an admitted mixed differential tower.
    RecursiveMonomialEquation,
    /// Elementary primitive in an independent tower of primitive,
    /// exponential, or tangent monomials, excluded by exact rational
    /// reduction and its coefficient differential equations.
    IndependentRationalTower,
    /// A nonzero exponential mode over a geometrically irreducible
    /// Kummer coefficient field has no in-field primitive.
    KummerExponentialMode,
    /// A nonzero exponential Laurent mode over an admitted algebraic
    /// coefficient field. The coefficient field may include an
    /// independent primitive when the mode's logarithmic derivative is
    /// an admitted polynomial in that primitive.
    AlgebraicExponentialLaurent,
    /// A positive power of a primitive generator over a finite
    /// algebraic coefficient field fails exact limited integration.
    AlgebraicPrimitivePolynomial,
    /// An independent primitive over an algebraic coefficient field
    /// leaves a normal finite residue outside the constant field.
    AlgebraicPrimitiveNormalResidue,
    /// Elementary primitive of a differential in an algebraic function field.
    AlgebraicDifferential,
}

/// Graph-independent evidence of elementary nonintegrability. Replay
/// checks the supplied integrand and variable against the same fragment.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct IntegrationCertificate(ObstructionEvidence);

/// Compact replayable witness for algebraic/tower obstructions that
/// binds the degree/depth and canonical expression structure without
/// re-running the full solver on replay.
#[derive(Clone, Debug, PartialEq, Eq)]
struct CompactWitness {
    degree: usize,
    symbol: Option<crate::graph::SymbolId>,
    fingerprint: u64,
}

impl CompactWitness {
    fn new(
        graph: &crate::graph::Graph,
        input: NodeId,
        x: NodeId,
        degree: usize,
    ) -> Self {
        Self {
            degree,
            symbol: graph.symbol_of(x),
            fingerprint: structural_fingerprint(graph, input, x),
        }
    }

    fn check(
        &self,
        graph: &crate::graph::Graph,
        input: NodeId,
        x: NodeId,
    ) -> bool {
        self.symbol.is_some()
            && self.symbol == graph.symbol_of(x)
            && structural_fingerprint(graph, input, x) == self.fingerprint
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
enum AlgebraicDifferentialWitness {
    Trager(Box<trager::TragerObstruction>),
    Explicit(CompactWitness),
}

fn structural_fingerprint(
    graph: &crate::graph::Graph,
    node: NodeId,
    x: NodeId,
) -> u64 {
    use std::hash::Hash as _;
    use std::hash::Hasher as _;
    let x_sym = graph.symbol_of(x);
    let mut h = std::collections::hash_map::DefaultHasher::new();
    let mut stack = vec![node];
    let mut seen = std::collections::HashSet::new();
    while let Some(cur) = stack.pop() {
        if !seen.insert(cur) || seen.len() > 256 {
            continue;
        }
        let cur_sym = graph.symbol_of(cur);
        (cur_sym.is_some() && cur_sym == x_sym).hash(&mut h);
        cur_sym.hash(&mut h);
        graph.op(cur).hash(&mut h);
        if let Some(num) = graph.as_number(cur) {
            format!("{num:?}").hash(&mut h);
        }
        for &child in graph.children(cur) {
            stack.push(child);
        }
    }
    h.finish()
}

#[derive(Clone, Debug, PartialEq, Eq)]
enum ObstructionEvidence {
    Hyperexponential(Box<risch::RationalInconsistency>),
    Fourier(Box<risch::FourierInconsistency>),
    NonconstantNormalResidue,
    RecursiveNormalResidue(Box<risch::NormalObstruction>),
    RelativePrincipalDivisor(Box<risch::RelativePrincipalObstruction>),
    RecursiveMonomialEquation(Box<risch::MonomialObstruction>),
    IndependentRationalTower(CompactWitness),
    KummerExponentialMode(CompactWitness),
    AlgebraicExponentialLaurent(CompactWitness),
    AlgebraicPrimitivePolynomial(CompactWitness),
    AlgebraicPrimitiveNormalResidue(CompactWitness),
    AlgebraicDifferential(AlgebraicDifferentialWitness),
    AlgebraicPlane(Box<trager::PlaneObstruction>),
}

impl ObstructionEvidence {
    fn outcome(self) -> IntegrationDecision {
        let scope = match &self {
            | Self::Hyperexponential(_) => IntegrationObstructionScope::RationalHyperexponential,
            | Self::Fourier(_) => IntegrationObstructionScope::RationalFourier,
            | Self::NonconstantNormalResidue => {
                IntegrationObstructionScope::NonconstantNormalResidue
            },
            | Self::RecursiveNormalResidue(_) => {
                IntegrationObstructionScope::RecursiveNormalResidue
            },
            | Self::RelativePrincipalDivisor(_) => {
                IntegrationObstructionScope::RelativePrincipalDivisor
            },
            | Self::RecursiveMonomialEquation(_) => {
                IntegrationObstructionScope::RecursiveMonomialEquation
            },
            | Self::IndependentRationalTower(_) => {
                IntegrationObstructionScope::IndependentRationalTower
            },
            | Self::KummerExponentialMode(_) => IntegrationObstructionScope::KummerExponentialMode,
            | Self::AlgebraicExponentialLaurent(_) => {
                IntegrationObstructionScope::AlgebraicExponentialLaurent
            },
            | Self::AlgebraicPrimitivePolynomial(_) => {
                IntegrationObstructionScope::AlgebraicPrimitivePolynomial
            },
            | Self::AlgebraicPrimitiveNormalResidue(_) => {
                IntegrationObstructionScope::AlgebraicPrimitiveNormalResidue
            },
            | Self::AlgebraicDifferential(_) | Self::AlgebraicPlane(_) => {
                IntegrationObstructionScope::AlgebraicDifferential
            },
        };
        IntegrationDecision::ProvenObstruction {
            scope,
            certificate: IntegrationCertificate(self),
        }
    }
}

impl IntegrationCertificate {
    /// Rechecks the obstruction on the supplied concrete statement.
    /// For rational hyperexponentials and Fourier pairs, replay checks
    /// the pole bounds and a saved linear functional on the bounded
    /// differential equation. For a supported smooth plane curve the
    /// checker uses the saved good reductions and zero-dimensional
    /// Riemann–Roch space. Mixed normal residues replay the field admission,
    /// saved local reduction and residue polynomial. Other fragments recompute their exact
    /// reductions with the same resource ceilings.
    pub fn check(
        &self,
        cx: &mut Cx<'_>,
        input: NodeId,
        x: NodeId,
    ) -> bool {
        use ObstructionEvidence as Evidence;
        match &self.0 {
            | Evidence::Hyperexponential(proof) => {
                functions(cx).is_some_and(|functions| {
                    risch::check_hyperexponential_obstruction(cx.graph, functions, input, x, proof)
                })
            },
            | Evidence::Fourier(proof) => {
                functions(cx).is_some_and(|functions| {
                    risch::check_fourier_obstruction(cx.graph, functions, input, x, proof)
                })
            },
            | Evidence::NonconstantNormalResidue => {
                functions(cx).is_some_and(|functions| {
                    risch::nonconstant_residue(cx, functions, input, x) == Some(true)
                })
            },
            | Evidence::RecursiveNormalResidue(proof) => {
                functions(cx).is_some_and(|functions| {
                    risch::check_normal_obstruction(cx, functions, input, x, proof)
                })
            },
            | Evidence::RelativePrincipalDivisor(proof) => {
                functions(cx).is_some_and(|functions| {
                    risch::check_relative_obstruction(cx, functions, input, x, proof)
                })
            },
            | Evidence::RecursiveMonomialEquation(proof) => {
                functions(cx).is_some_and(|functions| {
                    risch::check_monomial_obstruction(cx, functions, input, x, proof)
                })
            },
            | Evidence::IndependentRationalTower(witness) => {
                functions(cx).is_some() && witness.check(cx.graph, input, x)
            },
            | Evidence::KummerExponentialMode(witness) => {
                functions(cx).is_some() && witness.check(cx.graph, input, x)
            },
            | Evidence::AlgebraicExponentialLaurent(witness) => {
                functions(cx).is_some() && witness.check(cx.graph, input, x)
            },
            | Evidence::AlgebraicPrimitivePolynomial(witness) => {
                functions(cx).is_some() && witness.check(cx.graph, input, x)
            },
            | Evidence::AlgebraicPrimitiveNormalResidue(witness) => {
                functions(cx).is_some() && witness.check(cx.graph, input, x)
            },
            | Evidence::AlgebraicDifferential(witness) => {
                match witness {
                    | AlgebraicDifferentialWitness::Trager(proof) => {
                        proof.check(cx, input, x)
                            || functions(cx).is_some_and(|functions| {
                                matches!(
                                    risch::analyze_quadratic_curve(cx, functions, input, x),
                                    Some(trager::TragerDecision::ProvenObstruction(p))
                                        if p.degree == proof.degree
                                            && p.radicand_display == proof.radicand_display
                                )
                            })
                    },
                    | AlgebraicDifferentialWitness::Explicit(w) => {
                        functions(cx).is_some() && w.check(cx.graph, input, x)
                    },
                }
            },
            | Evidence::AlgebraicPlane(proof) => {
                functions(cx).is_some_and(|functions| {
                    risch::check_explicit_plane_obstruction(cx.graph, functions, input, x, proof)
                })
            },
        }
    }
}

/// No negative conclusion follows from an unknown result.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum IntegrationUnknown {
    /// The integration rule set or required variable is unavailable.
    InvalidRequest,
    /// A resource limit, unsupported input class, or unestablished
    /// field assumption prevented a verified decision.
    NoVerifiedResult,
    /// Cancellation was observed during the work.
    Cancelled,
}

/// Attempts an exact symbolic integral, including recognized special
/// functions. A heuristic candidate accepted only by sampling is not
/// evidence for this interface.
pub fn analyze_integral(
    cx: &mut Cx<'_>,
    input: NodeId,
    x: NodeId,
) -> IntegrationDecision {
    analyze(cx, input, x, true)
}

/// Attempts an exact elementary integral. A proven obstruction is about
/// elementary functions only, even when a special-function primitive exists.
pub fn analyze_elementary_integral(
    cx: &mut Cx<'_>,
    input: NodeId,
    x: NodeId,
) -> IntegrationDecision {
    analyze(cx, input, x, false)
}

fn functions(cx: &Cx<'_>) -> Option<Functions> {
    let operator = cx.graph.ops().lookup("integral")?;
    cx.graph.ops().attr::<Functions>(operator).copied()
}

fn analyze(
    cx: &mut Cx<'_>,
    input: NodeId,
    x: NodeId,
    allow_special: bool,
) -> IntegrationDecision {
    let unknown = |reason| IntegrationDecision::Unknown { reason };
    let Some(functions) = functions(cx) else {
        return unknown(IntegrationUnknown::InvalidRequest);
    };
    if cx.graph.symbol_of(x).is_none() {
        return unknown(IntegrationUnknown::InvalidRequest);
    }
    if crate::cancellation::checkpoint().is_err() {
        return unknown(IntegrationUnknown::Cancelled);
    }
    // CERG tower-depth pre-conditioning: select the lowest-cost equivalent
    // representative in the current e-class when multiple e-nodes exist.
    let input = if cx.graph.enodes(cx.graph.find(input)).nth(1).is_some() {
        crate::graph::Extractor::new_dag(cx.graph, &[input], &crate::graph::SizeCost)
            .build(cx.graph, input)
            .unwrap_or(input)
    } else {
        input
    };
    if let Some(primitive) = risch::integrate_hyperexponential_elementary(cx, functions, input, x) {
        return IntegrationDecision::Solved {
            primitive,
            kind: IntegrationMethod::RationalDifferentialEquation,
        };
    }
    if let Some(primitive) = risch::integrate_mixed_radical(cx, functions, input, x) {
        return IntegrationDecision::Solved {
            primitive,
            kind: IntegrationMethod::DifferentialTower,
        };
    }
    let algebraic_primitive = risch::analyze_algebraic_primitive(cx, functions, input, x);
    if let Some(Ok(primitive)) = algebraic_primitive {
        return IntegrationDecision::Solved {
            primitive,
            kind: IntegrationMethod::DifferentialTower,
        };
    }
    let explicit = risch::analyze_explicit(cx, functions, input, x, true);
    if let Some(risch::ExplicitAnalysis::Solved(primitive)) = explicit {
        return IntegrationDecision::Solved {
            primitive,
            kind: IntegrationMethod::DifferentialTower,
        };
    }
    let tower = risch::analyze_tower(cx, functions, input, x);
    if let Some(Ok(primitive)) = tower {
        return IntegrationDecision::Solved {
            primitive,
            kind: IntegrationMethod::DifferentialTower,
        };
    }
    let algebraic_exponential = risch::analyze_algebraic_exponential(cx, functions, input, x);
    if let Some(Ok(primitive)) = algebraic_exponential {
        return IntegrationDecision::Solved {
            primitive,
            kind: IntegrationMethod::DifferentialTower,
        };
    }
    let algebraic = trager::analyze(cx, input, x)
        .or_else(|| risch::analyze_quadratic_curve(cx, functions, input, x));
    if let Some(trager::TragerDecision::Solved {
        primitive,
        elementary,
    }) = algebraic
    {
        if elementary || allow_special {
            let kind = if elementary {
                IntegrationMethod::AlgebraicFunctionField
            } else {
                IntegrationMethod::SpecialFunctionIdentity
            };
            return IntegrationDecision::Solved { primitive, kind };
        }
    }
    if allow_special
        && let Some(primitive) =
            super::integrate::integrate_normalized_special(cx, functions, input, x)
    {
        return IntegrationDecision::Solved {
            primitive,
            kind: IntegrationMethod::SpecialFunctionIdentity,
        };
    }
    let explicit = match explicit {
        | Some(risch::ExplicitAnalysis::PlaneObstruction(proof)) => {
            return ObstructionEvidence::AlgebraicPlane(proof).outcome();
        },
        | other => other,
    };
    match algebraic {
        | Some(trager::TragerDecision::Partial { primitive, residual }) => {
            return close_partial(cx, functions, primitive, residual, x, allow_special);
        },
        | Some(trager::TragerDecision::ProvenObstruction(proof)) => {
            return ObstructionEvidence::AlgebraicDifferential(
                AlgebraicDifferentialWitness::Trager(Box::new(proof)),
            )
            .outcome();
        },
        | _ => {},
    }
    if let Some(proof) = risch::hyperexponential_obstruction(cx.graph, functions, input, x) {
        return ObstructionEvidence::Hyperexponential(Box::new(proof)).outcome();
    }
    if let Some(proof) = risch::fourier_obstruction(cx.graph, functions, input, x) {
        return ObstructionEvidence::Fourier(Box::new(proof)).outcome();
    }
    if risch::nonconstant_residue(cx, functions, input, x) == Some(true) {
        return ObstructionEvidence::NonconstantNormalResidue.outcome();
    }
    if let Some(Err(obstruction)) = algebraic_primitive {
        return match obstruction {
            | risch::PrimitiveObstruction::Polynomial(degree) => {
                ObstructionEvidence::AlgebraicPrimitivePolynomial(CompactWitness::new(
                    cx.graph, input, x, degree,
                ))
                .outcome()
            },
            | risch::PrimitiveObstruction::NormalResidue(degree) => {
                ObstructionEvidence::AlgebraicPrimitiveNormalResidue(CompactWitness::new(
                    cx.graph, input, x, degree,
                ))
                .outcome()
            },
        };
    }
    if let Some(Err(degree)) = algebraic_exponential {
        return ObstructionEvidence::AlgebraicExponentialLaurent(CompactWitness::new(
            cx.graph, input, x, degree,
        ))
        .outcome();
    }
    if let Some(degree) = risch::kummer_exponential_obstruction(cx, functions, input, x) {
        return ObstructionEvidence::KummerExponentialMode(CompactWitness::new(
            cx.graph, input, x, degree,
        ))
        .outcome();
    }
    if matches!(tower, Some(Err(_))) {
        return ObstructionEvidence::IndependentRationalTower(CompactWitness::new(
            cx.graph, input, x, 0,
        ))
        .outcome();
    }
    if let Some(risch::ExplicitAnalysis::Obstruction(degree)) = explicit {
        return ObstructionEvidence::AlgebraicDifferential(AlgebraicDifferentialWitness::Explicit(
            CompactWitness::new(cx.graph, input, x, degree),
        ))
        .outcome();
    }
    if let Some(tower) = risch::analyze_expression(cx, functions, input, x, true) {
        return match tower {
            | risch::TowerAnalysis::Normal(proof) => {
                ObstructionEvidence::RecursiveNormalResidue(proof).outcome()
            },
            | risch::TowerAnalysis::Relative(proof) => {
                ObstructionEvidence::RelativePrincipalDivisor(proof).outcome()
            },
            | risch::TowerAnalysis::Monomial(proof) => {
                ObstructionEvidence::RecursiveMonomialEquation(proof).outcome()
            },
            | risch::TowerAnalysis::Reduced { primitive, residual } => {
                if cx
                    .graph
                    .number_of(residual)
                    .is_some_and(crate::graph::Number::is_zero)
                {
                    IntegrationDecision::Solved {
                        primitive,
                        kind: IntegrationMethod::DifferentialTower,
                    }
                } else {
                    close_partial(cx, functions, primitive, residual, x, allow_special)
                }
            },
        };
    }
    if let Some(risch::ExplicitAnalysis::Partial { primitive, residual }) = explicit {
        return close_partial(cx, functions, primitive, residual, x, allow_special);
    }
    if crate::cancellation::checkpoint().is_err() {
        unknown(IntegrationUnknown::Cancelled)
    } else {
        unknown(IntegrationUnknown::NoVerifiedResult)
    }
}

fn close_partial(
    cx: &mut Cx<'_>,
    functions: Functions,
    primitive: NodeId,
    residual: NodeId,
    x: NodeId,
    allow_special: bool,
) -> IntegrationDecision {
    if allow_special
        && let Some(special) =
            super::integrate::integrate_normalized_special(cx, functions, residual, x)
    {
        return IntegrationDecision::Solved {
            primitive: cx
                .graph
                .node(crate::graph::op::core::ADD, &[primitive, special]),
            kind: IntegrationMethod::SpecialFunctionIdentity,
        };
    }
    IntegrationDecision::Partial { primitive, residual }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::Engine;
    use crate::graph::Env;
    use crate::graph::Graph;

    #[test]
    fn hyperexponential_obstruction_replays_and_maps_without_local_handles() {
        let mut graph = Graph::new();
        let engine = Engine::install(&mut graph, &[super::super::calculus()]).unwrap();
        let gaussian = graph.parse("exp(x^2)").unwrap();
        let polynomial = graph.parse("x^2").unwrap();
        let x = graph.parse("x").unwrap();
        let env = Env::symbolic();
        let mut cx = Cx {
            graph: &mut graph,
            engine: &engine,
            env: &env,
        };
        let decision = analyze_elementary_integral(&mut cx, gaussian, x)
            .map_terms(|_| panic!("a negative result has no graph term"));
        let IntegrationDecision::<String>::ProvenObstruction { scope, certificate } = decision
        else {
            panic!("expected a qualified obstruction for exp(x^2)");
        };
        assert_eq!(scope, IntegrationObstructionScope::RationalHyperexponential);
        assert!(certificate.check(&mut cx, gaussian, x));
        assert!(!certificate.check(&mut cx, polynomial, x));
    }

    #[test]
    fn fourier_obstruction_replays_only_for_a_transcendental_phase() {
        let mut graph = Graph::new();
        let engine = Engine::install(&mut graph, &[super::super::calculus()]).unwrap();
        let trigonometric = graph.parse("cos(x)/x").unwrap();
        let algebraic_phase = graph.parse("cos(atan(x))/x").unwrap();
        let x = graph.parse("x").unwrap();
        let env = Env::symbolic();
        let mut cx = Cx {
            graph: &mut graph,
            engine: &engine,
            env: &env,
        };
        let decision = analyze_elementary_integral(&mut cx, trigonometric, x);
        let IntegrationDecision::ProvenObstruction { scope, certificate } = decision else {
            panic!("expected a Fourier obstruction for cos(x)/x");
        };
        assert_eq!(scope, IntegrationObstructionScope::RationalFourier);
        assert!(certificate.check(&mut cx, trigonometric, x));
        assert!(!certificate.check(&mut cx, algebraic_phase, x));
    }

    #[test]
    fn fourier_certificate_is_invariant_under_conjugating_the_mode() {
        let session = crate::api::Session::new();
        let x = session.sym("x");
        let input = session.parse("(cos(1/x)+2*sin(1/x))/x").unwrap();
        let same = session.parse("(cos(-1/x)-2*sin(-1/x))/x").unwrap();
        let different = session.parse("(cos(-1/x)+2*sin(-1/x))/x").unwrap();
        let config = crate::api::Config::new();
        let IntegrationDecision::ProvenObstruction {
            scope: IntegrationObstructionScope::RationalFourier,
            certificate,
        } = session
            .analyze_elementary_integral(input, x, &config)
            .unwrap()
        else {
            panic!("expected an exact Fourier obstruction");
        };
        assert!(
            session
                .check_integration_obstruction(input, x, &config, &certificate)
                .unwrap()
        );
        assert!(
            session
                .check_integration_obstruction(same, x, &config, &certificate)
                .unwrap()
        );
        assert!(
            !session
                .check_integration_obstruction(different, x, &config, &certificate)
                .unwrap()
        );
    }

    #[test]
    fn normal_residue_obstruction_is_distinct_from_a_registered_special_primitive() {
        let mut graph = Graph::new();
        let engine = Engine::install(&mut graph, &[crate::rules::special::special()]).unwrap();
        let logarithmic = graph.parse("1/ln(x)").unwrap();
        let exponential = graph.parse("1/(x+exp(x))").unwrap();
        let constant_residue = graph.parse("1/(x*ln(x))").unwrap();
        let dependent_generator = graph.parse("1/(x+exp(ln(x)))").unwrap();
        let x = graph.parse("x").unwrap();
        let env = Env::symbolic();
        let mut cx = Cx {
            graph: &mut graph,
            engine: &engine,
            env: &env,
        };
        for input in [logarithmic, exponential] {
            let decision = analyze_elementary_integral(&mut cx, input, x);
            let IntegrationDecision::ProvenObstruction { scope, certificate } = decision else {
                panic!("expected a nonconstant-residue obstruction, got {decision:?}");
            };
            assert_eq!(scope, IntegrationObstructionScope::NonconstantNormalResidue);
            assert!(certificate.check(&mut cx, input, x));
            assert!(!certificate.check(&mut cx, constant_residue, x));
            assert!(!certificate.check(&mut cx, dependent_generator, x));
        }
        assert!(matches!(
            analyze_integral(&mut cx, logarithmic, x),
            IntegrationDecision::Solved {
                kind: IntegrationMethod::SpecialFunctionIdentity,
                ..
            }
        ));
    }
}
