//! Structured abductive diagnostics for failed or incomplete proof queries.
//!
//! Replaces ad-hoc string explanations across analytic, interchange,
//! convergence, disintegration, measure, and higher-order deduction queries
//! with a single structured [`ProofDiagnostic`] record.

use std::fmt;

use super::Predicate;

/// Structured diagnostic explaining why a proof or certified transformation
/// did not succeed, what was attempted, and what minimal premises or
/// counterexamples were found.
#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct ProofDiagnostic {
    /// Human-readable description of the proof goal.
    pub goal: String,
    /// Proof strategies or checkers that were attempted.
    pub attempted: Vec<String>,
    /// Minimal missing atomic premises needed to unlock the goal.
    pub minimal_missing_premises: Vec<Predicate>,
    /// Optional concrete counterexample (e.g. a CAD sample point or failing
    /// witness) that refutes or blocks the goal.
    pub counterexample: Option<String>,
    /// Whether search or checking stopped due to a work/resource budget.
    pub budget_exhausted: bool,
}

impl ProofDiagnostic {
    /// Creates a new diagnostic for `goal`.
    #[must_use]
    pub fn new(goal: impl Into<String>) -> Self {
        Self {
            goal: goal.into(),
            attempted: Vec::new(),
            minimal_missing_premises: Vec::new(),
            counterexample: None,
            budget_exhausted: false,
        }
    }

    /// Records a strategy or checker that was attempted.
    #[must_use]
    pub fn with_attempted(
        mut self,
        strategy: impl Into<String>,
    ) -> Self {
        let strategy = strategy.into();
        if !self.attempted.contains(&strategy) {
            self.attempted.push(strategy);
        }
        self
    }

    /// Records several attempted strategies.
    #[must_use]
    pub fn with_attempted_all(
        mut self,
        strategies: impl IntoIterator<Item = impl Into<String>>,
    ) -> Self {
        for strategy in strategies {
            self = self.with_attempted(strategy);
        }
        self
    }

    /// Adds a minimal missing atomic premise required to unlock the goal.
    #[must_use]
    pub fn with_missing_premise(
        mut self,
        premise: Predicate,
    ) -> Self {
        if !self.minimal_missing_premises.contains(&premise) {
            self.minimal_missing_premises.push(premise);
        }
        self
    }

    /// Adds multiple minimal missing premises.
    #[must_use]
    pub fn with_missing_premises(
        mut self,
        premises: impl IntoIterator<Item = Predicate>,
    ) -> Self {
        for premise in premises {
            self = self.with_missing_premise(premise);
        }
        self
    }

    /// Attaches a counterexample description.
    #[must_use]
    pub fn with_counterexample(
        mut self,
        counterexample: impl Into<String>,
    ) -> Self {
        self.counterexample = Some(counterexample.into());
        self
    }

    /// Marks the diagnostic as having hit a resource or step budget.
    #[must_use]
    pub const fn with_budget_exhausted(
        mut self,
        exhausted: bool,
    ) -> Self {
        self.budget_exhausted = exhausted;
        self
    }

    /// Formats a concise single-line summary for legacy string callers.
    #[must_use]
    pub fn summary(&self) -> String {
        self.to_string()
    }
}

impl fmt::Display for ProofDiagnostic {
    fn fmt(
        &self,
        out: &mut fmt::Formatter<'_>,
    ) -> fmt::Result {
        write!(out, "goal `{}` unresolved", self.goal)?;
        if !self.attempted.is_empty() {
            write!(out, " (attempted: {})", self.attempted.join(", "))?;
        }
        if !self.minimal_missing_premises.is_empty() {
            let missing: Vec<String> = self
                .minimal_missing_premises
                .iter()
                .map(|p| format!("{p:?}"))
                .collect();
            write!(out, "; missing premises: [{}]", missing.join(", "))?;
        }
        if let Some(counterexample) = &self.counterexample {
            write!(out, "; counterexample: {counterexample}")?;
        }
        if self.budget_exhausted {
            out.write_str("; budget exhausted")?;
        }
        Ok(())
    }
}

impl super::Decision {
    /// Converts a scalar proof-search [`Decision`](super::Decision) into a
    /// structured [`ProofDiagnostic`].
    #[must_use]
    pub fn diagnostic(
        &self,
        goal: impl Into<String>,
    ) -> ProofDiagnostic {
        let diag = ProofDiagnostic::new(goal).with_attempted("linear_propositional");
        match self {
            | Self::Proven(_) => diag,
            | Self::Refuted(_) => diag.with_counterexample("complement of goal is entailed"),
            | Self::Inconsistent(_) => diag.with_counterexample("premises are inconsistent"),
            | Self::Unknown => diag,
        }
    }
}

impl super::higher_order::SearchResult {
    /// Converts a higher-order [`SearchResult`](super::higher_order::SearchResult)
    /// into a structured [`ProofDiagnostic`].
    #[must_use]
    pub fn diagnostic(
        &self,
        goal: impl Into<String>,
    ) -> ProofDiagnostic {
        let diag = ProofDiagnostic::new(goal).with_attempted("higher_order_natural_deduction");
        match self {
            | Self::Proven(_) => diag,
            | Self::Unknown(super::higher_order::UnknownReason::Budget) => {
                diag.with_budget_exhausted(true)
            },
            | Self::Unknown(super::higher_order::UnknownReason::Unresolved) => diag,
        }
    }
}

impl super::IntegralInterchangeDecision {
    /// Converts an [`IntegralInterchangeDecision`](super::IntegralInterchangeDecision)
    /// into a structured [`ProofDiagnostic`].
    #[must_use]
    pub fn diagnostic(
        &self,
        goal: impl Into<String>,
    ) -> ProofDiagnostic {
        let diag = ProofDiagnostic::new(goal).with_attempted("integral_interchange");
        match self {
            | Self::Proven(_) => diag,
            | Self::UnsupportedForm => diag.with_counterexample("unsupported form"),
            | Self::UnsupportedBounds => diag.with_counterexample("unsupported bounds"),
            | Self::Missing(reqs) => diag.with_counterexample(format!("{reqs:?}")),
        }
    }
}

impl super::ComposedInterchangeDecision {
    /// Converts a [`ComposedInterchangeDecision`](super::ComposedInterchangeDecision)
    /// into a structured [`ProofDiagnostic`].
    #[must_use]
    pub fn diagnostic(
        &self,
        goal: impl Into<String>,
    ) -> ProofDiagnostic {
        let diag = ProofDiagnostic::new(goal).with_attempted("composed_interchange");
        match self {
            | Self::Proven(_) => diag,
            | Self::UnsupportedForm => diag.with_counterexample("unsupported form"),
            | Self::Missing(req) => diag.with_counterexample(format!("{req:?}")),
        }
    }
}

impl super::ConvergenceDecision {
    /// Converts a [`ConvergenceDecision`](super::ConvergenceDecision) into a
    /// structured [`ProofDiagnostic`].
    #[must_use]
    pub fn diagnostic(
        &self,
        goal: impl Into<String>,
    ) -> ProofDiagnostic {
        let diag = ProofDiagnostic::new(goal).with_attempted("convergence_checker");
        match self {
            | Self::Proven(_) => diag,
            | Self::Unknown(reason) => diag.with_counterexample(format!("{reason:?}")),
        }
    }
}

impl super::MeasureIntegralDecision {
    /// Converts a [`MeasureIntegralDecision`](super::MeasureIntegralDecision)
    /// into a structured [`ProofDiagnostic`].
    #[must_use]
    pub fn diagnostic(
        &self,
        goal: impl Into<String>,
    ) -> ProofDiagnostic {
        let diag = ProofDiagnostic::new(goal).with_attempted("measure_integral_checker");
        match self {
            | Self::Proven(_) => diag,
            | Self::Unknown(reason) => diag.with_counterexample(format!("{reason:?}")),
        }
    }
}

impl super::DisintegrationDecision {
    /// Converts a [`DisintegrationDecision`](super::DisintegrationDecision)
    /// into a structured [`ProofDiagnostic`].
    #[must_use]
    pub fn diagnostic(
        &self,
        goal: impl Into<String>,
    ) -> ProofDiagnostic {
        let diag = ProofDiagnostic::new(goal).with_attempted("disintegration_checker");
        match self {
            | Self::Proven(_) => diag,
            | Self::Unknown(reason) => diag.with_counterexample(format!("{reason:?}")),
        }
    }
}
