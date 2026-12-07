//! Extended operator commutativity and analytic interchange certificates.
//!
//! Supplements `analytic.rs` (compact-interval Leibniz & composed integrals)
//! with verified certificates for:
//! - Schwarz / Clairaut mixed-partial symmetry (`d/dx d/dy f = d/dy d/dx f`)
//! - Lebesgue Dominated Convergence (`lim int f_n = int lim f_n`)
//! - Lebesgue Monotone Convergence (`lim int f_n = int sup f_n`, `f_n >= 0`)
//! - Improper Leibniz differentiation under the integral (`d/dt int_I f(t, x) dx`)

use std::sync::Arc;

use super::AnalyticPredicate;
use super::Context;
use super::Decision;
use super::Predicate;
use super::ProofDiagnostic;

/// Certificate for mixed partial derivative symmetry `d/da (d/db f) = d/db (d/da f)`
/// on an open domain where `f` is jointly `C^2` (or `C^1` with continuous mixed
/// partials / analytic).
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct SchwarzSymmetryCertificate {
    /// Name of the binary scalar function.
    pub function: Arc<str>,
    /// First differentiation variable.
    pub var_a: Arc<str>,
    /// Second differentiation variable.
    pub var_b: Arc<str>,
    /// Verified regularity hypothesis (e.g. `"C1Binary"` / `"Analytic"`).
    pub regularity_basis: &'static str,
}

impl SchwarzSymmetryCertificate {
    /// Verifies Schwarz symmetry prerequisites in `context`.
    ///
    /// # Errors
    /// Returns a [`ProofDiagnostic`] identifying the missing variable
    /// distinctness or regularity premise.
    pub fn check(
        context: &Context,
        function: &str,
        var_a: &str,
        var_b: &str,
    ) -> Result<Self, ProofDiagnostic> {
        let goal = format!("d/d{var_a} d/d{var_b} {function} == d/d{var_b} d/d{var_a} {function}");
        if var_a == var_b {
            return Err(ProofDiagnostic::new(goal)
                .with_attempted("SchwarzSymmetryCertificate::check")
                .with_counterexample(format!("variables must be distinct: {var_a} == {var_b}")));
        }
        let c1_pred = Predicate::Analytic(AnalyticPredicate::C1Binary(Arc::from(function)));
        if matches!(context.decide_predicate(&c1_pred), Decision::Proven(_)) {
            return Ok(Self {
                function: Arc::from(function),
                var_a: Arc::from(var_a),
                var_b: Arc::from(var_b),
                regularity_basis: "C1Binary",
            });
        }
        if context.analytic_symbols.contains(function) {
            return Ok(Self {
                function: Arc::from(function),
                var_a: Arc::from(var_a),
                var_b: Arc::from(var_b),
                regularity_basis: "Analytic",
            });
        }
        Err(ProofDiagnostic::new(goal)
            .with_attempted("SchwarzSymmetryCertificate::check")
            .with_missing_premise(c1_pred))
    }
}

/// Certificate for Lebesgue's Dominated Convergence Theorem:
/// `lim_{n -> inf} int f_n dmu = int (lim_{n -> inf} f_n) dmu`.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct DominatedConvergenceCertificate {
    /// Sequence of measurable functions `f_n`.
    pub sequence_fn: Arc<str>,
    /// Integrable dominating function `g` with `|f_n| <= g`.
    pub dominator_fn: Arc<str>,
    /// Ambient measure name.
    pub measure_name: Arc<str>,
}

impl DominatedConvergenceCertificate {
    /// Checks Dominated Convergence hypotheses against `context`.
    ///
    /// # Errors
    /// Returns a [`ProofDiagnostic`] if measurability, pointwise convergence,
    /// or integrable domination is missing.
    pub fn check(
        context: &Context,
        sequence_fn: &str,
        dominator_fn: &str,
        measure_name: &str,
        pointwise_converges: bool,
        dominated_by_integrable: bool,
    ) -> Result<Self, ProofDiagnostic> {
        let goal = format!(
            "lim int {sequence_fn} d{measure_name} == int lim {sequence_fn} d{measure_name}"
        );
        if !pointwise_converges {
            return Err(ProofDiagnostic::new(goal)
                .with_attempted("DominatedConvergenceCertificate::check")
                .with_counterexample(format!(
                    "pointwise convergence of {sequence_fn} not established"
                )));
        }
        let meas_pred =
            Predicate::Analytic(AnalyticPredicate::MeasurableBinary(Arc::from(sequence_fn)));
        let dom_pred = Predicate::Analytic(AnalyticPredicate::AbsolutelyIntegrableBinary(
            Arc::from(dominator_fn),
        ));
        let meas_ok = matches!(context.decide_predicate(&meas_pred), Decision::Proven(_));
        let dom_ok = dominated_by_integrable
            && matches!(context.decide_predicate(&dom_pred), Decision::Proven(_));
        if !meas_ok {
            return Err(ProofDiagnostic::new(goal)
                .with_attempted("DominatedConvergenceCertificate::check")
                .with_missing_premise(meas_pred));
        }
        if !dom_ok {
            return Err(ProofDiagnostic::new(goal)
                .with_attempted("DominatedConvergenceCertificate::check")
                .with_missing_premise(dom_pred));
        }
        Ok(Self {
            sequence_fn: Arc::from(sequence_fn),
            dominator_fn: Arc::from(dominator_fn),
            measure_name: Arc::from(measure_name),
        })
    }
}

/// Certificate for Lebesgue's Monotone Convergence Theorem (`0 <= f_n <= f_{n+1}`).
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct MonotoneConvergenceCertificate {
    /// Sequence of nonnegative measurable functions `f_n`.
    pub sequence_fn: Arc<str>,
    /// Ambient measure name.
    pub measure_name: Arc<str>,
}

impl MonotoneConvergenceCertificate {
    /// Checks Monotone Convergence hypotheses against `context`.
    ///
    /// # Errors
    /// Returns a [`ProofDiagnostic`] if nonnegativity, measurability, or
    /// monotonicity is missing.
    pub fn check(
        context: &Context,
        sequence_fn: &str,
        measure_name: &str,
        monotone_nondecreasing: bool,
    ) -> Result<Self, ProofDiagnostic> {
        let goal = format!(
            "lim int {sequence_fn} d{measure_name} == int sup {sequence_fn} d{measure_name}"
        );
        if !monotone_nondecreasing {
            return Err(ProofDiagnostic::new(goal)
                .with_attempted("MonotoneConvergenceCertificate::check")
                .with_counterexample(format!("monotonicity of {sequence_fn} not established")));
        }
        let nonneg_pred =
            Predicate::Analytic(AnalyticPredicate::NonnegativeBinary(Arc::from(sequence_fn)));
        let meas_pred =
            Predicate::Analytic(AnalyticPredicate::MeasurableBinary(Arc::from(sequence_fn)));
        if !matches!(context.decide_predicate(&nonneg_pred), Decision::Proven(_)) {
            return Err(ProofDiagnostic::new(goal)
                .with_attempted("MonotoneConvergenceCertificate::check")
                .with_missing_premise(nonneg_pred));
        }
        if !matches!(context.decide_predicate(&meas_pred), Decision::Proven(_)) {
            return Err(ProofDiagnostic::new(goal)
                .with_attempted("MonotoneConvergenceCertificate::check")
                .with_missing_premise(meas_pred));
        }
        Ok(Self {
            sequence_fn: Arc::from(sequence_fn),
            measure_name: Arc::from(measure_name),
        })
    }
}

/// Certificate for differentiation under an improper integral
/// `d/dt int_I f(t, x) dx = int_I d/dt f(t, x) dx`.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ImproperLeibnizCertificate {
    /// Integrand symbol `f(t, x)`.
    pub function: Arc<str>,
    /// Differentiation parameter `t`.
    pub parameter: Arc<str>,
    /// Integration variable `x`.
    pub integration_var: Arc<str>,
}

impl ImproperLeibnizCertificate {
    /// Checks improper Leibniz differentiation prerequisites against `context`.
    ///
    /// # Errors
    /// Returns a [`ProofDiagnostic`] when distinctness, `C^1` regularity, or
    /// uniform convergence of the differentiated integral is missing.
    pub fn check(
        context: &Context,
        function: &str,
        parameter: &str,
        integration_var: &str,
        locally_integrable: bool,
        uniformly_convergent_derivative: bool,
    ) -> Result<Self, ProofDiagnostic> {
        let goal = format!(
            "d/d{parameter} int {function} d{integration_var} == int d/d{parameter} {function} d{integration_var}"
        );
        if parameter == integration_var {
            return Err(ProofDiagnostic::new(goal)
                .with_attempted("ImproperLeibnizCertificate::check")
                .with_counterexample(format!(
                    "variables must be distinct: {parameter} == {integration_var}"
                )));
        }
        let c1_pred = Predicate::Analytic(AnalyticPredicate::C1Binary(Arc::from(function)));
        if !matches!(context.decide_predicate(&c1_pred), Decision::Proven(_)) {
            return Err(ProofDiagnostic::new(goal)
                .with_attempted("ImproperLeibnizCertificate::check")
                .with_missing_premise(c1_pred));
        }
        if !locally_integrable {
            return Err(ProofDiagnostic::new(goal)
                .with_attempted("ImproperLeibnizCertificate::check")
                .with_counterexample(format!(
                    "local integrability of {function} not established"
                )));
        }
        if !uniformly_convergent_derivative {
            return Err(ProofDiagnostic::new(goal)
                .with_attempted("ImproperLeibnizCertificate::check")
                .with_counterexample(format!(
                    "uniform convergence of d/d{parameter} {function} not established"
                )));
        }
        Ok(Self {
            function: Arc::from(function),
            parameter: Arc::from(parameter),
            integration_var: Arc::from(integration_var),
        })
    }
}

/// A user- or binding-registered implication rule `premise => conclusion`
/// evaluated by bounded forward-chaining in [`Context::decide_predicate`].
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct CustomPredicateImplication {
    /// Human-readable rule identifier.
    pub rule_name: Arc<str>,
    /// Antecedent proposition.
    pub premise: Predicate,
    /// Consequent proposition (may be a [`Predicate::Custom`] or built-in [`Predicate`]).
    pub conclusion: Predicate,
}

/// A user- or binding-registered operator commutativity / interchange axiom
/// `outer_op(inner_op(...)) = inner_op(outer_op(...))` guarded by
/// `required_predicates`.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct CustomCommutativityAxiom {
    /// Unique axiom name.
    pub name: Arc<str>,
    /// Outer operator name.
    pub outer_op: Arc<str>,
    /// Inner operator name.
    pub inner_op: Arc<str>,
    /// Predicates that must hold in the [`Context`] for the interchange to apply.
    pub required_predicates: Vec<Predicate>,
}

/// Registry of custom predicate implications and operator commutativity axioms
/// attached to a [`Context`].
#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct CustomAxiomRegistry {
    /// Registered implication rules `premise => conclusion`.
    pub implications: Vec<CustomPredicateImplication>,
    /// Registered commutativity / interchange axioms.
    pub commutativity: Vec<CustomCommutativityAxiom>,
}

/// Unified operator commutativity / interchange certificate carried by [`Judgment`].
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum OperatorCommutativityCertificate {
    /// Mixed partial derivative symmetry (`d/da d/db f = d/db d/da f`).
    Schwarz(SchwarzSymmetryCertificate),
    /// Dominated convergence (`lim int f_n = int lim f_n`).
    DominatedConvergence(DominatedConvergenceCertificate),
    /// Monotone convergence (`lim int f_n = int sup f_n`).
    MonotoneConvergence(MonotoneConvergenceCertificate),
    /// Improper differentiation under the integral sign.
    ImproperLeibniz(ImproperLeibnizCertificate),
    /// Linear operator commuting with constant scalar multiplication.
    Linearity {
        /// Operator name (e.g. `"integral"`, `"diff"`, `"sum"`).
        operator: String,
        /// Scalar expression or constant symbol.
        scalar: String,
    },
    /// User- or binding-registered custom commutativity / interchange axiom.
    Custom {
        /// Registered axiom name.
        axiom: Arc<str>,
        /// Outer operator name.
        outer_op: Arc<str>,
        /// Inner operator name.
        inner_op: Arc<str>,
        /// Verified premises that justified the interchange.
        satisfied_premises: Vec<Predicate>,
    },
}

impl OperatorCommutativityCertificate {
    /// Human-readable description of the certified commutativity claim.
    #[must_use]
    pub fn description(&self) -> String {
        match self {
            | Self::Schwarz(c) => {
                format!(
                    "Schwarz symmetry: d/d{} d/d{} {} = d/d{} d/d{} {} ({})",
                    c.var_a, c.var_b, c.function, c.var_b, c.var_a, c.function, c.regularity_basis
                )
            },
            | Self::DominatedConvergence(c) => {
                format!(
                    "Dominated convergence: lim int {} d{} = int lim {} d{} (dom {})",
                    c.sequence_fn, c.measure_name, c.sequence_fn, c.measure_name, c.dominator_fn
                )
            },
            | Self::MonotoneConvergence(c) => {
                format!(
                    "Monotone convergence: lim int {} d{} = int sup {} d{}",
                    c.sequence_fn, c.measure_name, c.sequence_fn, c.measure_name
                )
            },
            | Self::ImproperLeibniz(c) => {
                format!(
                    "Improper Leibniz: d/d{} int {} d{} = int d/d{} {} d{}",
                    c.parameter,
                    c.function,
                    c.integration_var,
                    c.parameter,
                    c.function,
                    c.integration_var
                )
            },
            | Self::Linearity { operator, scalar } => {
                format!("Linearity: {operator}({scalar} * f) = {scalar} * {operator}(f)")
            },
            | Self::Custom {
                axiom,
                outer_op,
                inner_op,
                ..
            } => {
                format!("Custom[{axiom}]: {outer_op}({inner_op}(..)) = {inner_op}({outer_op}(..))")
            },
        }
    }

    /// Verifies a registered [`CustomCommutativityAxiom`] by name against `context`.
    ///
    /// # Errors
    /// Returns a [`ProofDiagnostic`] listing the missing premises or unknown axiom.
    pub fn check_custom(
        context: &Context,
        axiom_name: &str,
    ) -> Result<Self, ProofDiagnostic> {
        let goal = format!("commutativity_axiom({axiom_name})");
        let Some(axiom) = context
            .axioms()
            .commutativity
            .iter()
            .find(|a| a.name.as_ref() == axiom_name)
        else {
            return Err(ProofDiagnostic::new(goal)
                .with_attempted("OperatorCommutativityCertificate::check_custom")
                .with_counterexample(format!("unregistered commutativity axiom `{axiom_name}`")));
        };
        let mut missing = Vec::new();
        for pred in &axiom.required_predicates {
            if !matches!(context.decide_predicate(pred), Decision::Proven(_)) {
                missing.push(pred.clone());
            }
        }
        if !missing.is_empty() {
            let mut diag = ProofDiagnostic::new(goal)
                .with_attempted("OperatorCommutativityCertificate::check_custom");
            for m in missing {
                diag = diag.with_missing_premise(m);
            }
            return Err(diag);
        }
        Ok(Self::Custom {
            axiom: Arc::clone(&axiom.name),
            outer_op: Arc::clone(&axiom.outer_op),
            inner_op: Arc::clone(&axiom.inner_op),
            satisfied_premises: axiom.required_predicates.clone(),
        })
    }

    /// Re-verifies the structural preconditions of this certificate against `context`.
    ///
    /// # Errors
    /// Returns a [`ProofDiagnostic`] if any underlying premise no longer holds.
    pub fn check(
        &self,
        context: &Context,
    ) -> Result<(), ProofDiagnostic> {
        match self {
            | Self::Schwarz(c) => {
                SchwarzSymmetryCertificate::check(context, &c.function, &c.var_a, &c.var_b)?;
                Ok(())
            },
            | Self::DominatedConvergence(c) => {
                DominatedConvergenceCertificate::check(
                    context,
                    &c.sequence_fn,
                    &c.dominator_fn,
                    &c.measure_name,
                    true,
                    true,
                )?;
                Ok(())
            },
            | Self::MonotoneConvergence(c) => {
                MonotoneConvergenceCertificate::check(
                    context,
                    &c.sequence_fn,
                    &c.measure_name,
                    true,
                )?;
                Ok(())
            },
            | Self::ImproperLeibniz(c) => {
                ImproperLeibnizCertificate::check(
                    context,
                    &c.function,
                    &c.parameter,
                    &c.integration_var,
                    true,
                    true,
                )?;
                Ok(())
            },
            | Self::Linearity { .. } => Ok(()),
            | Self::Custom {
                axiom,
                satisfied_premises,
                ..
            } => {
                let checked = Self::check_custom(context, axiom)?;
                for pred in satisfied_premises {
                    if !matches!(context.decide_predicate(pred), Decision::Proven(_)) {
                        return Err(
                            ProofDiagnostic::new(format!("commutativity_axiom({axiom})"))
                                .with_attempted("OperatorCommutativityCertificate::check")
                                .with_missing_premise(pred.clone()),
                        );
                    }
                }
                let _ = checked;
                Ok(())
            },
        }
    }
}
