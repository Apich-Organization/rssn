//! Lower concrete e-nodes into checkable partial theories.

use std::collections::BTreeSet;
use std::sync::Arc;

use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

use crate::deduction::AnalyticPredicate;
use crate::deduction::Certificate;
use crate::deduction::Comparison;
use crate::deduction::Context;
use crate::deduction::Decision;
use crate::deduction::DomainClaim;
use crate::deduction::GeometricMajorant;
use crate::deduction::Judgment;
use crate::deduction::MeasureContract;
use crate::deduction::Predicate;
use crate::deduction::ProofDiagnostic;
use crate::deduction::Rational;
use crate::deduction::RealForm;
use crate::deduction::Relation;
use crate::deduction::ScalarDomain;

use super::EqualitySupport;
use super::Facts;
use super::Graph;
use super::NodeId;
use super::OpFlags;
use super::Payload;
use super::SymbolId;
use super::id::FastMap;
use super::id::FastSet;
use super::op::core;
use super::rule::Env;

/// Argument slots holding coordinates that an operator varies. A slot can
/// hold one coordinate or a list of coordinates.
pub struct VaryingArguments(pub &'static [usize]);

/// A checked real interpretation attached only to a built-in implementation.
pub struct AnalyticPrimitive(pub crate::deduction::AnalyticOperator);

/// Exact-real logical meaning of the built-in predicate operators.
#[derive(Clone, Copy)]
pub enum LogicalForm {
    Truth(bool),
    Comparison(Relation),
    Domain(ScalarDomain),
    And,
    Or,
    Not,
    Implies,
    Iff,
    C1Binary,
    ContinuousBinary,
    MeasurableBinary,
    AbsolutelyIntegrableBinary,
    NonnegativeBinary,
    GeometricMajorant,
    MeasureSigmaFinite,
    MeasureMassAtMost,
    MeasureLebesgueDominated,
}

impl Graph {
    /// Record concrete syntax before ordinary algebraic rewriting. Scoped
    /// analytic judgments may also add their independently checked outputs.
    pub(crate) fn retain_proof_source(
        &mut self,
        root: NodeId,
    ) {
        const MAX_PROOF_ROOTS: usize = 64;
        if self.proof_roots.len() < MAX_PROOF_ROOTS && !self.proof_roots.contains(&root) {
            self.proof_roots.push(root);
            self.proof_members.take();
        }
    }

    /// Authorize an analytic premise from concrete syntax. E-graph edges
    /// that only establish a generic identity cannot supply definedness.
    pub(crate) fn is_proof_source(
        &self,
        node: NodeId,
    ) -> bool {
        self.proof_roots.contains(&node)
            || (!self.proof_roots.is_empty()
                && self
                    .proof_members
                    .get_or_init(|| {
                        let mut found = FastSet::default();
                        let mut pending = self.proof_roots.clone();
                        while let Some(node) = pending.pop() {
                            if found.insert(node) {
                                pending.extend(self.children(node).iter().copied());
                            }
                        }
                        found
                    })
                    .contains(&node))
    }

    pub(crate) fn deduction_context(&self) -> Option<&Context> {
        self.deduction.as_deref()
    }

    /// Point premises are available to a theorem at the request root. They
    /// can locate its anchor, while the theorem must separately establish
    /// hypotheses on fresh varied coordinates. Subterms retain the usual
    /// projected context.
    pub(crate) fn point_context(
        &self,
        root: NodeId,
    ) -> Option<&Context> {
        self.point_context
            .as_ref()
            .and_then(|(focus, context)| (*focus == root).then_some(context.as_ref()))
            .or_else(|| self.deduction_context())
    }

    /// Pointwise equalities do not justify rewriting a function before an
    /// operation that varies their coordinates. The shared e-graph keeps
    /// only the premises that are independent of those coordinates.
    pub(crate) fn restrict_point_facts(
        &mut self,
        root: NodeId,
    ) -> bool {
        let Some(mut context) = self.deduction.clone() else {
            return false;
        };
        let axes = self.varying_coordinates(root);
        if axes.as_ref().is_some_and(BTreeSet::is_empty) {
            return false;
        }
        if self.point_context.is_none() {
            self.point_context = Some((root, Arc::clone(&context)));
        }
        Arc::make_mut(&mut context).remove_point_facts(axes.as_ref());
        self.remove_point_assumptions(|name| axes.as_ref().is_none_or(|axes| axes.contains(name)));
        self.set_deduction_context(context);
        true
    }

    pub(crate) fn varying_coordinates(
        &self,
        root: NodeId,
    ) -> Option<BTreeSet<Arc<str>>> {
        let mut coordinates = BTreeSet::new();
        let mut seen = FastSet::default();
        let mut pending = vec![root];
        while let Some(node) = pending.pop() {
            if !seen.insert(node) {
                continue;
            }
            let children = self.children(node);
            let op = self.op(node);
            if let Some(binder) = self.ops().get(op).binder
                && let Some(&declaration) = children.get(usize::from(binder.var))
                && self.as_symbol(declaration).is_none()
            {
                return None;
            }
            if let Some(VaryingArguments(slots)) = self.ops().attr(op) {
                for axis in slots.iter().filter_map(|&slot| children.get(slot).copied()) {
                    let items = if self.op(axis) == core::LIST {
                        self.children(axis)
                    } else {
                        std::slice::from_ref(&axis)
                    };
                    for &coordinate in items {
                        // The scheduler may reduce a compound coordinate to
                        // a symbol later. Its dependency is unknown here.
                        let symbol = self.as_symbol(coordinate)?;
                        coordinates.insert(Arc::from(self.interner().symbol_name(symbol)));
                    }
                }
            }
            pending.extend(children);
        }
        Some(coordinates)
    }

    #[allow(
        clippy::single_call_fn,
        reason = "updates exact and legacy facts together"
    )]
    pub(crate) fn restrict_numeric_premises(
        &mut self,
        free: &BTreeSet<Arc<str>>,
    ) -> bool {
        let Some(context) = self.deduction.clone() else {
            return false;
        };
        let mut restricted = context.as_ref().clone();
        restricted.restrict_point_facts_to(free);
        let legacy_changed = self.remove_point_assumptions(|name| !free.contains(name));
        if restricted == *context {
            return legacy_changed;
        }
        self.set_deduction_context(Arc::new(restricted));
        true
    }

    /// Free inputs that can be used by a numeric request. A choice at the
    /// supplied bindings can hide a dormant arm. Operators that
    /// evaluate children at different bindings retain their lexical inputs.
    #[allow(
        clippy::single_call_fn,
        reason = "keeps numeric demand analysis with scope preparation"
    )]
    pub(crate) fn numeric_scope_symbols(
        &self,
        root: NodeId,
        env: &Env,
    ) -> BTreeSet<Arc<str>> {
        let mut relevant = BTreeSet::new();
        let mut seen = FastSet::default();
        let mut pending = vec![root];
        while let Some(node) = pending.pop() {
            if !seen.insert(node) {
                continue;
            }
            let op = self.op(node);
            let desc = self.ops().get(op);
            let children = self.children(node);
            if children.is_empty()
                || desc.binder.is_some()
                || desc.flags.has(OpFlags::HEAVY)
                || self.ops().attr::<VaryingArguments>(op).is_some()
            {
                relevant.extend(
                    self.free_symbols(self.find(node))
                        .iter()
                        .map(|&symbol| Arc::from(self.interner().symbol_name(symbol))),
                );
            } else if desc.flags.has(OpFlags::DEFER_BRANCHES)
                && let &[condition, _, _] = children
            {
                pending.push(condition);
                pending.extend(self.numeric_branch(node, env));
            } else {
                pending.extend(children);
            }
        }
        relevant
    }

    /// Ask the installed exact-real proof context about concrete terms. A
    /// proved equality can be independently replayed and shared by the graph.
    pub(crate) fn decide_scoped_real(
        &mut self,
        left: NodeId,
        relation: Relation,
        right: NodeId,
    ) -> Option<bool> {
        let context = self.deduction.as_deref()?;
        let declares_real = |name: &str| context.declares_real(name);
        let a = self.exact_real_form(left, declares_real)?;
        let b = self.exact_real_form(right, declares_real)?;
        let goal = Comparison::new(a, relation, &b);
        if self
            .proved_equalities
            .iter()
            .any(|(claim, _)| claim == &goal)
        {
            return Some(true);
        }
        match context.decide(&goal) {
            | Decision::Proven(proof) => {
                if relation == Relation::Eq {
                    self.record_real_equality(left, right, goal, &proof);
                }
                Some(true)
            },
            | Decision::Refuted(_) => Some(false),
            | Decision::Inconsistent(_) | Decision::Unknown => None,
        }
    }

    /// Ask about an entire formula in the request's proof context.
    pub(crate) fn decide_scoped_predicate(
        &self,
        node: NodeId,
    ) -> Option<bool> {
        let context = self.deduction_context()?;
        let proposition = self.exact_predicate(node, context)?;
        match context.decide_predicate(&proposition) {
            | Decision::Proven(_) => Some(true),
            | Decision::Refuted(_) => Some(false),
            | Decision::Inconsistent(_) | Decision::Unknown => None,
        }
    }

    pub(crate) fn exact_predicate(
        &self,
        root: NodeId,
        context: &Context,
    ) -> Option<Predicate> {
        self.lower_real_predicate(root, &|name| context.declares_real(name))
    }

    /// A replayed reason for choosing an exact predicate's truth value.
    pub(crate) fn predicate_support(
        &self,
        node: NodeId,
        truth: bool,
    ) -> Option<EqualitySupport> {
        self.proof_trace.as_ref()?;
        let context = self.deduction_context()?;
        let inputs = std::cell::RefCell::new(BTreeSet::new());
        let proposition = self.lower_real_predicate(node, &|name| {
            // Observe concrete occurrences before normalization cancels them.
            inputs.borrow_mut().insert(Arc::from(name));
            context.declares_real(name)
        })?;
        let goal = if truth {
            proposition
        } else {
            proposition.negate()
        };
        let premises =
            context.check_predicate_with_support(&goal, &context.prove_predicate(&goal)?)?;
        Some(EqualitySupport {
            premises,
            real_inputs: inputs.into_inner(),
        })
    }

    pub(crate) fn lower_real_predicate(
        &self,
        root: NodeId,
        declares_real: &impl Fn(&str) -> bool,
    ) -> Option<Predicate> {
        fn lower(
            graph: &Graph,
            root: NodeId,
            declares_real: &impl Fn(&str) -> bool,
            seen: &mut FastMap<NodeId, Predicate>,
            fuel: &mut usize,
        ) -> Option<Predicate> {
            if let Some(predicate) = seen.get(&root) {
                return Some(predicate.clone());
            }
            *fuel = fuel.checked_sub(1)?;
            let children = graph.children(root);
            let form = graph.ops().attr(graph.op(root));
            let predicate = match (form, children) {
                | (Some(LogicalForm::Truth(value)), []) => Predicate::Truth(*value),
                | (
                    Some(
                        form @ (LogicalForm::C1Binary
                        | LogicalForm::ContinuousBinary
                        | LogicalForm::MeasurableBinary
                        | LogicalForm::AbsolutelyIntegrableBinary
                        | LogicalForm::NonnegativeBinary),
                    ),
                    &[subject],
                ) => {
                    let name = graph
                        .interner()
                        .symbol_name(graph.as_symbol(subject)?)
                        .into();
                    Predicate::Analytic(match form {
                        | LogicalForm::C1Binary => AnalyticPredicate::C1Binary(name),
                        | LogicalForm::ContinuousBinary => {
                            AnalyticPredicate::ContinuousBinary(name)
                        },
                        | LogicalForm::MeasurableBinary => {
                            AnalyticPredicate::MeasurableBinary(name)
                        },
                        | LogicalForm::AbsolutelyIntegrableBinary => {
                            AnalyticPredicate::AbsolutelyIntegrableBinary(name)
                        },
                        | LogicalForm::NonnegativeBinary => {
                            AnalyticPredicate::NonnegativeBinary(name)
                        },
                        | _ => return None,
                    })
                },
                | (
                    Some(LogicalForm::GeometricMajorant),
                    &[subject, first, lower, upper, coefficient, ratio],
                ) => {
                    let name = graph.interner().symbol_name(graph.as_symbol(subject)?);
                    let rational = |node| {
                        graph
                            .as_number(node)
                            .filter(|number| number.is_exact())?
                            .to_rational()
                    };
                    let first = rational(first)?;
                    if !first.is_integer() {
                        return None;
                    }
                    Predicate::Analytic(AnalyticPredicate::GeometricMajorant(
                        GeometricMajorant::new(
                            name,
                            first.to_integer(),
                            rational(lower)?,
                            rational(upper)?,
                            rational(coefficient)?,
                            rational(ratio)?,
                        )?,
                    ))
                },
                | (Some(LogicalForm::MeasureSigmaFinite), &[subject]) => {
                    let name = graph
                        .interner()
                        .symbol_name(graph.as_symbol(subject)?)
                        .into();
                    Predicate::Analytic(AnalyticPredicate::Measure(
                        MeasureContract::SigmaFiniteBorel(name),
                    ))
                },
                | (
                    Some(
                        form @ (LogicalForm::MeasureMassAtMost
                        | LogicalForm::MeasureLebesgueDominated),
                    ),
                    &[subject, bound],
                ) => {
                    let name = graph
                        .interner()
                        .symbol_name(graph.as_symbol(subject)?)
                        .into();
                    let bound = graph
                        .exact_real_form(bound, |_| false)?
                        .constant_value()?
                        .clone();
                    if bound.is_negative() {
                        return None;
                    }
                    let contract = if matches!(form, LogicalForm::MeasureMassAtMost) {
                        MeasureContract::MassAtMost { name, bound }
                    } else {
                        MeasureContract::LebesgueDominated { name, density: bound }
                    };
                    Predicate::Analytic(AnalyticPredicate::Measure(contract))
                },
                | (Some(LogicalForm::Domain(domain)), &[value]) => {
                    if let Some(symbol) = graph.as_symbol(value) {
                        Predicate::Domain(domain.claim(graph.interner().symbol_name(symbol)))
                    } else {
                        let number = graph.as_number(value)?.to_rational()?;
                        Predicate::Truth(domain.contains_rational(&number))
                    }
                },
                | (Some(LogicalForm::Comparison(relation)), &[left, right]) => {
                    let left = graph.exact_real_form(left, declares_real)?;
                    let right = graph.exact_real_form(right, declares_real)?;
                    Comparison::new(left, *relation, &right).into()
                },
                | (Some(LogicalForm::Not), &[child]) => {
                    lower(graph, child, declares_real, seen, fuel)?.negate()
                },
                | (Some(LogicalForm::Implies | LogicalForm::Iff), &[left, right]) => {
                    let left = lower(graph, left, declares_real, seen, fuel)?;
                    let right = lower(graph, right, declares_real, seen, fuel)?;
                    let forward = left.negate().or(right.clone());
                    if matches!(form, Some(LogicalForm::Iff)) {
                        forward.and(right.negate().or(left))
                    } else {
                        forward
                    }
                },
                | (Some(LogicalForm::And | LogicalForm::Or), children) => {
                    let conjunction = matches!(form, Some(LogicalForm::And));
                    children
                        .iter()
                        .try_fold(Predicate::Truth(conjunction), |result, &child| {
                            let part = lower(graph, child, declares_real, seen, fuel)?;
                            Some(if conjunction {
                                result.and(part)
                            } else {
                                result.or(part)
                            })
                        })?
                },
                | _ => {
                    match graph.payload(root) {
                        | Some(Payload::Bool(value)) => Predicate::Truth(*value),
                        | _ => {
                            let literal =
                                graph.as_number(root).filter(|number| number.is_exact())?;
                            Predicate::Truth(!literal.is_zero())
                        },
                    }
                },
            };
            seen.insert(root, predicate.clone());
            Some(predicate)
        }
        lower(self, root, declares_real, &mut FastMap::default(), &mut 192)
    }

    /// Ask for independently checkable equality evidence in the request's
    /// exact-real model. The two concrete terms determine the statement.
    #[must_use]
    pub fn prove_real_equality(
        &self,
        left: NodeId,
        right: NodeId,
    ) -> Option<Certificate> {
        let context = self.deduction.as_deref()?;
        let declares_real = |name: &str| context.declares_real(name);
        let left = self.exact_real_form(left, declares_real)?;
        let right = self.exact_real_form(right, declares_real)?;
        let goal = Comparison::new(left, Relation::Eq, &right);
        self.proved_equalities
            .iter()
            .find(|(claim, _)| claim == &goal)
            .map(|(_, proof)| proof.clone())
            .or_else(|| context.prove(&goal))
    }

    /// Merge an equality only after replaying its proof in this graph's
    /// exact-real context. An absent context or a rejected proof leaves the
    /// e-classes unchanged.
    pub fn merge_real_equality(
        &mut self,
        left: NodeId,
        right: NodeId,
        proof: &Certificate,
    ) -> bool {
        let Some(context) = self.deduction.as_deref() else {
            return false;
        };
        let declares_real = |name: &str| context.declares_real(name);
        let (Some(a), Some(b)) = (
            self.exact_real_form(left, declares_real),
            self.exact_real_form(right, declares_real),
        ) else {
            return false;
        };
        self.record_real_equality(left, right, Comparison::new(a, Relation::Eq, &b), proof)
    }

    /// Scope requirements for a total exact expression and, optionally,
    /// a comparison of that expression against zero.
    pub(super) fn guard_support(
        &self,
        value: NodeId,
        relation: Option<Relation>,
    ) -> Option<EqualitySupport> {
        let context = self.deduction_context()?;
        let mut support = EqualitySupport::default();
        let form = self.exact_real_form(value, |name| {
            support.real_inputs.insert(Arc::from(name));
            context.declares_real(name)
        })?;
        if let Some(relation) = relation {
            let goal = Comparison::new(form, relation, &RealForm::default());
            support.premises = context.check_with_support(&goal, &context.prove(&goal)?)?;
        }
        Some(support)
    }

    fn record_real_equality(
        &mut self,
        left: NodeId,
        right: NodeId,
        goal: Comparison,
        proof: &Certificate,
    ) -> bool {
        const MAX_PROVED_EQUALITIES: usize = 64;
        let Some(context) = self.deduction_context() else {
            return false;
        };
        if !context.check(&goal, proof) {
            return false;
        }
        let support = self.proof_trace.as_ref().and_then(|_| {
            let premises = context.check_with_support(&goal, proof)?;
            let mut real_inputs = BTreeSet::new();
            for term in [left, right] {
                self.exact_real_form(term, |name| {
                    real_inputs.insert(Arc::from(name));
                    context.declares_real(name)
                })?;
            }
            Some(EqualitySupport {
                premises,
                real_inputs,
            })
        });
        if self.proved_equalities.len() < MAX_PROVED_EQUALITIES
            && !self
                .proved_equalities
                .iter()
                .any(|(claim, _)| claim == &goal)
        {
            self.proved_equalities.push((goal, proof.clone()));
        }
        match support {
            | Some(support) => self.union_certified(left, right, support),
            | None => self.union(left, right),
        }
    }

    /// Lower exact constants, symbols, and total arithmetic on real terms.
    /// The caller identifies symbols declared in the real model.
    pub(crate) fn exact_real_form(
        &self,
        root: NodeId,
        mut declares_real: impl FnMut(&str) -> bool,
    ) -> Option<RealForm> {
        fn lower(
            graph: &Graph,
            root: NodeId,
            declares_real: &mut impl FnMut(&str) -> bool,
            forms: &mut FastMap<NodeId, RealForm>,
            fuel: &mut usize,
        ) -> Option<RealForm> {
            if root.is_none() {
                return None;
            }
            if let Some(form) = forms.get(&root) {
                return Some(form.clone());
            }
            *fuel = fuel.checked_sub(1)?;
            let form = if let Some(number) = graph.as_number(root) {
                if !number.is_exact() {
                    return None;
                }
                RealForm::constant(number.to_rational()?)
            } else if let Some(symbol) = graph.as_symbol(root) {
                let name = graph.interner().symbol_name(symbol);
                if !declares_real(name) {
                    return None;
                }
                RealForm::symbol(name)
            } else {
                let children = graph.children(root);
                match graph.op(root) {
                    | core::ADD => {
                        let mut result = RealForm::default();
                        for &child in children {
                            let part = lower(graph, child, declares_real, forms, fuel)?;
                            result = result.add(&part);
                        }
                        result
                    },
                    | core::MUL => {
                        let mut result = RealForm::constant(Rational::from_integer(1.into()));
                        for &child in children {
                            let part = lower(graph, child, declares_real, forms, fuel)?;
                            result = result.multiply(part)?;
                        }
                        result
                    },
                    | core::POW => {
                        let &[base, power] = children else {
                            return None;
                        };
                        if graph.as_number(power)?.to_i64()? != 2 {
                            return None;
                        }
                        lower(graph, base, declares_real, forms, fuel)?.square()
                    },
                    | _ => {
                        match (
                            graph.ops().attr::<AnalyticPrimitive>(graph.op(root))?.0,
                            children,
                        ) {
                            | (crate::deduction::AnalyticOperator::Negate, &[value]) => {
                                lower(graph, value, declares_real, forms, fuel)?
                                    .scale(&(-Rational::one()))
                            },
                            | (crate::deduction::AnalyticOperator::Subtract, &[left, right]) => {
                                let left = lower(graph, left, declares_real, forms, fuel)?;
                                let right = lower(graph, right, declares_real, forms, fuel)?;
                                left.add(&right.scale(&(-Rational::one())))
                            },
                            | (crate::deduction::AnalyticOperator::Divide, &[left, right]) => {
                                let left = lower(graph, left, declares_real, forms, fuel)?;
                                let right = lower(graph, right, declares_real, forms, fuel)?;
                                let factor = right
                                    .constant_value()
                                    .filter(|value| !value.is_zero())?
                                    .recip();
                                left.scale(&factor)
                            },
                            | _ => return None,
                        }
                    },
                }
            };
            forms.insert(root, form.clone());
            Some(form)
        }

        lower(
            self,
            root,
            &mut declares_real,
            &mut FastMap::default(),
            &mut 128,
        )
    }

    /// A replayed scalar membership for a concrete symbol. Inference-only
    /// graph facts cannot be attributed to an external proof premise.
    pub(super) fn domain_guard_support(
        &self,
        value: NodeId,
        claim: impl FnOnce(Arc<str>) -> DomainClaim,
    ) -> Option<EqualitySupport> {
        let context = self.deduction_context()?;
        let symbol = self.as_symbol(value)?;
        let claim = claim(Arc::from(self.interner().symbol_name(symbol)));
        let proof = context.prove_domain(&claim)?;
        context
            .check_domain_with_support(&claim, &proof)
            .map(EqualitySupport::from)
    }

    pub(super) fn contextual_symbol_facts(
        &self,
        symbol: SymbolId,
    ) -> Facts {
        let Some(context) = self.deduction_context() else {
            return Facts::NONE;
        };
        let name = self.interner().symbol_name(symbol);
        let integer = ScalarDomain::Integer.claim(name);
        let integer = context.declares_domain(&integer)
            || (context.mentions_domain(name) && context.prove_domain(&integer).is_some());
        let mut facts = if integer || context.declares_real(name) {
            entail_facts(context, &RealForm::symbol(name))
        } else {
            Facts::NONE
        };
        if context.declares_domain(&ScalarDomain::NonZero.claim(name)) {
            facts = facts | Facts::NONZERO;
        }
        if integer {
            facts = facts | Facts::INTEGER;
        }
        facts
    }

    pub(super) fn contextual_facts(
        &self,
        node: NodeId,
    ) -> Facts {
        let Some(context) = self.deduction.as_deref() else {
            return Facts::NONE;
        };
        let Some(form) = self.exact_real_form(node, |name| {
            context.declares_real(name)
                || self
                    .interner()
                    .find_symbol(name)
                    .is_some_and(|symbol| self.local_assumption(symbol).has(Facts::REAL))
        }) else {
            return Facts::NONE;
        };
        entail_facts(context, &form)
    }
}

fn entail_facts(
    context: &Context,
    value: &RealForm,
) -> Facts {
    let zero = RealForm::default();
    let proven = |relation| {
        let goal = Comparison::new(value.clone(), relation, &zero);
        context.prove(&goal).is_some()
    };
    if proven(Relation::Gt) {
        return Facts::POSITIVE;
    }
    if proven(Relation::Lt) {
        return Facts::NEGATIVE;
    }
    let mut facts = Facts::REAL;
    for (relation, consequence) in [
        (Relation::Ge, Facts::NONNEGATIVE),
        (Relation::Le, Facts::NONPOSITIVE),
        (Relation::Ne, Facts::NONZERO),
    ] {
        if proven(relation) {
            facts = facts | consequence;
        }
    }
    facts
}

/// Structured missing atomic premises or resource exhaustion returned by a
/// [`CertifiedKernel`] when a transformation cannot yet be certified.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ResidualObligation {
    /// Missing atomic premises needed to unlock the transformation.
    MissingPremises {
        /// Minimal atomic premises required.
        premises: Vec<Predicate>,
        /// Full diagnostic trace.
        diagnostic: ProofDiagnostic,
    },
    /// Missing domain/sign facts on a specific graph node.
    MissingFacts {
        /// Target node lacking facts.
        node: NodeId,
        /// Required fact lattice bits.
        required: Facts,
        /// Full diagnostic trace.
        diagnostic: ProofDiagnostic,
    },
    /// Search or checker budget was exhausted.
    BudgetExhausted(ProofDiagnostic),
}

impl ResidualObligation {
    /// Returns the structured [`ProofDiagnostic`] for this obligation.
    #[must_use]
    pub const fn diagnostic(&self) -> &ProofDiagnostic {
        match self {
            | Self::MissingPremises { diagnostic, .. }
            | Self::MissingFacts { diagnostic, .. }
            | Self::BudgetExhausted(diagnostic) => diagnostic,
        }
    }
}

/// Result of a [`CertifiedKernel`] invocation: either a checked [`Judgment`]
/// (optionally paired with a rewritten target [`NodeId`]) or a structured
/// [`ResidualObligation`].
#[expect(
    clippy::large_enum_variant,
    reason = "The public CertifiedKernel interface returns owned judgments by value. Boxing would break existing kernel implementations."
)]
#[derive(Clone, Debug)]
pub enum CertifiedDelta {
    /// Transformation was independently certified by the proof kernel.
    Proven {
        /// The certified judgment.
        judgment: Judgment,
        /// Optional target node proven equal to the input node.
        target: Option<NodeId>,
    },
    /// Transformation is blocked on missing premises, facts, or budget.
    Obligation(ResidualObligation),
}

/// Operator ≡ Tactic isomorphism: a procedural kernel that returns either a
/// [`Judgment`] or a structured [`ResidualObligation`].
pub trait CertifiedKernel: Send + Sync {
    /// Human-readable kernel name.
    fn name(&self) -> &'static str;

    /// Attempts to certify a transformation on `node` within `env`.
    fn certify(
        &self,
        graph: &mut Graph,
        node: NodeId,
        env: &Env,
    ) -> Option<CertifiedDelta>;
}

/// Automatic e-graph [`Kernel`](super::Kernel) adapter for any [`CertifiedKernel`].
///
/// Binds the proposed [`Judgment`] to the concrete input and output in
/// the current [`Context`]. Only replayed exact-real equalities and
/// supported structural interchanges can emit `Outcome::Equal(target)`.
/// The scheduler publishes the staged reason when it commits the equality.
pub struct CertifiedKernelBridge<K> {
    /// Operators that trigger this kernel.
    pub ops: Vec<super::OpId>,
    /// Underlying certified tactic kernel.
    pub inner: K,
}

impl<K: CertifiedKernel + 'static> super::Kernel for CertifiedKernelBridge<K> {
    fn ops(&self) -> Vec<super::OpId> {
        self.ops.clone()
    }

    fn reduce(
        &self,
        cx: &mut super::Cx<'_>,
        node: NodeId,
    ) -> super::Outcome {
        let Some(CertifiedDelta::Proven {
            judgment,
            target: Some(target),
        }) = self.inner.certify(cx.graph, node, cx.env)
        else {
            return super::Outcome::Pass;
        };
        let Some(support) = cx.graph.check_delta(node, target, &judgment) else {
            return super::Outcome::Pass;
        };
        cx.graph
            .propose_judgment(node, target, judgment.id, support);
        super::Outcome::Equal(target)
    }
}

impl Graph {
    /// Attempts diagonal and sparse Gram sum-of-squares (SOS) inference on
    /// bounded polynomial e-nodes whose symbol leaves are known real.
    pub(crate) fn infer_polynomial_facts(
        &self,
        node: NodeId,
    ) -> Facts {
        use crate::deduction::PolySignChecker;
        use crate::deduction::try_sparse_sos;
        use crate::rules::solve::qe_poly::MPoly;
        use num_traits::ToPrimitive as _;

        fn bounded(poly: MPoly) -> Option<MPoly> {
            let fits = poly.len() <= 16
                && poly
                    .terms()
                    .all(|(_, q)| q.numer().bits() <= 4096 && q.denom().bits() <= 4096);
            fits.then_some(poly)
        }

        fn lower_mpoly(
            graph: &Graph,
            node: NodeId,
            vars: &mut Vec<SymbolId>,
            fuel: &mut usize,
        ) -> Option<MPoly> {
            *fuel = fuel.checked_sub(1)?;
            if let Some(num) = graph.as_number(node) {
                return num
                    .is_exact()
                    .then(|| num.to_rational())
                    .flatten()
                    .map(MPoly::constant)
                    .and_then(bounded);
            }
            if let Some(sym) = graph.as_symbol(node) {
                let name = graph.interner().symbol_name(sym);
                let is_real = graph.local_assumption(sym).has(Facts::REAL)
                    || graph.deduction_context().is_some_and(|ctx| {
                        ctx.declares_real(name)
                            || matches!(
                                ctx.decide_predicate(&Predicate::Domain(DomainClaim::Real(
                                    Arc::from(name)
                                ))),
                                Decision::Proven(_)
                            )
                    });
                if !is_real {
                    return None;
                }
                let idx = if let Some(pos) = vars.iter().position(|&s| s == sym) {
                    u32::try_from(pos).ok()?
                } else {
                    let pos = u32::try_from(vars.len()).ok()?;
                    vars.push(sym);
                    pos
                };
                return Some(MPoly::variable(idx));
            }
            let op = graph.op(node);
            let kids = graph.children(node);
            if op == core::ADD {
                let mut acc = MPoly::zero();
                for &k in kids {
                    acc = bounded(acc.add(&lower_mpoly(graph, k, vars, fuel)?))?;
                }
                return Some(acc);
            }
            if op == core::MUL {
                let mut acc = MPoly::constant(Rational::one());
                for &k in kids {
                    let rhs = lower_mpoly(graph, k, vars, fuel)?;
                    acc = bounded(acc.mul(&rhs, 16)?)?;
                }
                return Some(acc);
            }
            if op == core::POW && kids.len() == 2 {
                let exp_rat = graph
                    .as_number(kids[1])
                    .filter(|n| n.is_exact())?
                    .to_rational()?;
                if !exp_rat.is_integer() || exp_rat.is_negative() {
                    return None;
                }
                let exp = exp_rat.numer().to_u32()?;
                if exp > 8 {
                    return None;
                }
                let base = lower_mpoly(graph, kids[0], vars, fuel)?;
                let mut acc = MPoly::constant(Rational::one());
                for _ in 0..exp {
                    acc = bounded(acc.mul(&base, 16)?)?;
                }
                return Some(acc);
            }
            None
        }

        let op = self.op(node);
        if op != core::ADD && op != core::MUL && op != core::POW {
            return Facts::NONE;
        }

        let mut vars = Vec::new();
        let mut fuel = 24usize;
        let Some(poly) = lower_mpoly(self, node, &mut vars, &mut fuel) else {
            return Facts::NONE;
        };
        if let Some(sos) = try_sparse_sos(&poly) {
            if PolySignChecker::verify(&sos, &poly, &[], Relation::Gt).is_ok() {
                return Facts::POSITIVE;
            }
            if PolySignChecker::verify(&sos, &poly, &[], Relation::Ge).is_ok() {
                return Facts::NONNEGATIVE;
            }
        }
        let neg_poly = poly.scale(&(-Rational::one()));
        if let Some(neg_sos) = try_sparse_sos(&neg_poly) {
            if PolySignChecker::verify(&neg_sos, &neg_poly, &[], Relation::Gt).is_ok() {
                return Facts::NEGATIVE;
            }
            if PolySignChecker::verify(&neg_sos, &neg_poly, &[], Relation::Ge).is_ok() {
                return Facts::NONPOSITIVE;
            }
        }
        Facts::NONE
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use super::*;

    #[test]
    fn fresh_symbols_do_not_alias_names_occurring_only_in_premises() {
        let mut graph = Graph::new();
        let mut probe = graph.clone();
        let fresh = probe.interner_mut().fresh_symbol("x");
        let guarded = probe.interner().symbol_name(fresh);
        graph.set_deduction_context(Arc::new(Context::default().with_real(guarded)));
        let fresh = graph.interner_mut().fresh_symbol("x");
        assert_ne!(graph.interner().symbol_name(fresh), guarded);
    }

    #[test]
    fn graph_local_facts_do_not_admit_a_symbol_to_the_exact_checker() {
        let mut graph = Graph::new();
        let x = graph.sym("x");
        let symbol = graph.as_symbol(x).unwrap();
        graph.assume(symbol, Facts::POSITIVE | Facts::INTEGER);
        graph.set_deduction_context(Arc::new(Context::default().with_real("y")));
        assert!(graph.facts(x).has(Facts::POSITIVE | Facts::INTEGER));
        assert!(graph.exact_real_form(x, |_| false).is_none());
        assert!(graph.prove_real_equality(x, x).is_none());
        assert!(graph.guard_support(x, Some(Relation::Gt)).is_none());
        assert!(
            graph
                .domain_guard_support(x, DomainClaim::Integer)
                .is_none()
        );
        assert!(graph.exact_real_form(x, |name| name == "x").is_some());
    }

    #[test]
    fn only_a_matching_checked_equality_can_merge_classes() {
        let mut graph = Graph::new();
        let x = graph.sym("x");
        let y = graph.sym("y");
        let z = graph.sym("z");
        let equality = Comparison::new(RealForm::symbol("x"), Relation::Eq, &RealForm::symbol("y"));
        let context = Context::default().assuming(equality).with_real("z");
        graph.set_deduction_context(Arc::new(context));
        let certificate = graph.prove_real_equality(x, y).expect("assumed equality");
        assert!(!graph.merge_real_equality(x, z, &certificate));
        assert!(!graph.same(x, z));
        assert!(graph.merge_real_equality(x, y, &certificate));
        assert!(graph.same(x, y));

        let mut isolated = Graph::new();
        let isolated_x = isolated.sym("x");
        let isolated_y = isolated.sym("y");
        assert!(!isolated.merge_real_equality(isolated_x, isolated_y, &certificate));
    }

    #[test]
    fn polynomial_facts_require_a_valid_lower_bound() {
        let mut graph = Graph::new();
        graph.set_deduction_context(Arc::new(Context::default().with_real("x").with_real("y")));
        let indefinite = graph.parse("x^2 - 1").unwrap();
        assert!(
            !graph
                .infer_polynomial_facts(indefinite)
                .has(Facts::NONNEGATIVE)
        );
        let positive = graph.parse("x^2 - 2*x*y + y^2 + 1").unwrap();
        assert!(graph.infer_polynomial_facts(positive).has(Facts::POSITIVE));
    }
}
