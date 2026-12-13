//! Unified mathematical compute engine.
//!
//! # The user-facing API
//!
//! One entry point, [`Session::compute`], for everything that is an identity
//! transformation. What differs between "simplify", "differentiate",
//! "evaluate" and "solve" is only the term that is handed in and the
//! [`Target`] phase of the answer.
//!
//! ```
//! use rssn::api::*;
//!
//! let s = Session::new();
//! let x = s.sym("x");
//! let request = diff(sin(x) * cos(x), x);
//!
//! // Symbolic phase: a closed form.
//! let symbolic = s.compute(request, &Config::new())?;
//! assert!(symbolic.reduced);
//!
//! // Numeric phase: the same request, evaluated at x = 0.
//! let numeric = s.compute(request, &Config::new().numeric(1e-9).bind("x", 0.0))?;
//! assert_eq!(numeric.value, Some(1.0));
//! # Ok::<(), ComputeError>(())
//! ```
//!
//! # Limitations and coverage
//!
//! This layer is the *identity-transformation* part of the crate: one entry
//! point over a general engine. In priority order:
//!
//! * **Reduction only.** [`Session::compute`](crate::api::Session::compute)
//!   replaces a term by an equal term; it does not simulate, optimise or solve
//!   an arbitrary numerical problem. Time stepping and discretised fields live
//!   in [`crate::sim`], the standalone numeric routines in [`crate::kernels`].
//!   "Solve" and "integrate" are ordinary operators handed through the same
//!   compute path, so what they do is whatever the installed rule sets derive.
//! * **One session per thread.** A [`Session`] is
//!   single-threaded (its store is a `RefCell`). Use
//!   [`Session::fork`](crate::api::Session::fork) to move work to another
//!   thread and [`Session::merge`](crate::api::Session::merge) to bring the
//!   result back; terms never leave the session that minted them. A
//!   [`Term`] borrows its session and cannot outlive it; for
//!   language bindings there is
//!   [`TermRef`](crate::kernel::value::TermRef) (a session id plus a node id),
//!   which [`Session::term_ref`](crate::api::Session::term_ref) checks before
//!   use.
//! * **Cooperative cancellation and run budgets.** Embedding hosts can install
//!   [`crate::cancellation`] scopes; graph and supported numeric kernels stop
//!   at checkpoints with [`ComputeError::Cancelled`]. The limits are
//!   the [`Budget`] (`max_iterations`, `max_nodes`, and
//!   the optional `time_limit`, which ends a run with
//!   [`Stop::Time`](crate::graph::Stop)); a pathological rule set runs until
//!   one of them is exhausted or its scope is cancelled. There is no streaming
//!   API: a computation is one call returning one answer.
//! * **Answers are cached; lemmas can be.** A session memoises whole answers
//!   by request node and configuration fingerprint (exact: a hit equals a
//!   fresh run), and can reuse the closed forms of heavy sub-requests across
//!   requests; see [`CachePolicy`] and
//!   [`Session::cache_stats`](crate::api::Session::cache_stats).
//! * **Configurations are per request; rule-set combinations are cached.**
//!   Every distinct set of rule sets used by a [`Config`]
//!   installs a template (a copy of the graph plus an engine) the first time it
//!   is seen, and the session keeps it for reuse. Cloning a `Config` per call
//!   is cheap, but a host that creates unboundedly many distinct configurations
//!   grows the session.
//! * **Answers are imported into the store.**
//!   [`Session::compute`](crate::api::Session::compute) imports the chosen
//!   answer as a term of the session, so the store grows with computations.
//!   Handles are `u32` node indices and are not stable across sessions or
//!   forks. [`Session::compute_all`](crate::api::Session::compute_all) imports
//!   in input order, which is why its answers equal a loop of `compute`.
//! * **Dimension assumptions are declarations, not validations.** Text
//!   assumptions ([`Config::dimension`](crate::api::Config::dimension)) are
//!   parsed when a request runs: an unknown unit or a malformed expression
//!   becomes a diagnostic, and only
//!   [`DimensionMode::Strict`](crate::graph::DimensionMode) turns a *blocking*
//!   finding into
//!   [`ComputeError::Dimension`]. The
//!   findings are carried as
//!   [`Answer::diagnostics`](crate::api::Answer::diagnostics); no individual
//!   `DimError` code is part of the C ABI. Structured assumptions
//!   ([`Config::dimension_term`](crate::api::Config::dimension_term)) never
//!   parse text and are what a generated typed front end should use.
//! * **`Value` conversions are total in one direction only.** Every term has
//!   a [`Value`]
//!   ([`Term::to_value`](crate::api::Term::to_value),
//!   [`Session::value_of`](crate::api::Session::value_of)); a value without a
//!   handle has a term
//!   ([`Session::term_of`](crate::api::Session::term_of)) *except* the
//!   boundary kinds: a bare
//!   [`Value::Unit`], a complex literal
//!   with a nonzero imaginary part, and sparse, record, variant, function and
//!   opaque values.
//!   [`ValueKindInfo::all`](crate::kernel::value::ValueKindInfo::all) is the
//!   machine-readable table of which kind can enter the term graph. `Value`
//!   serialises completely
//!   ([`Value::to_cbor`](crate::kernel::value::Value::to_cbor)), but a
//!   serialised `Value::Term` handle is only meaningful to the session that
//!   minted it.
//! * **Units resolve against the session.**
//!   [`Session::value_of`](crate::api::Session::value_of) reads a quantity's
//!   unit through the session's registry (the built-in table plus
//!   [`Session::register_unit`](crate::api::Session::register_unit)), so a unit
//!   the session registered keeps its dimension and display. A compound unit
//!   expression (`m/s`) keeps its resolved dimension and scale, but not a full
//!   definition; and the process-wide table is visible to every session,
//!   session units only to the one that registered them.
//! * **Text in, text out.** The parser accepts this crate's infix grammar
//!   only; LaTeX and Typst are output formats
//!   ([`Term::to_latex`](crate::api::Term::to_latex),
//!   [`Term::to_typst`](crate::api::Term::to_typst)) and are not accepted as
//!   input. [`Term::to_pretty`](crate::api::Term::to_pretty) is for display,
//!   not round-tripping; `Term::to_string` is the parseable form.
//! * **Known edges.** [`Session::rational`](crate::api::Session::rational)
//!   returns `None` for a zero denominator; a numeric target without enough
//!   bindings is
//!   [`ComputeError::NotNumeric`] and
//!   carries the best symbolic form in its message;
//!   [`Session::merge`](crate::api::Session::merge) fails when the two sessions
//!   declared different dimensions for one symbol rather than silently
//!   weakening an assumption; and
//!   [`Term::as_tensor`](crate::api::Term::as_tensor) rejects a ragged nested
//!   list instead of padding it.

mod abelian;

pub use abelian::AbelianIntegrability;
pub use abelian::AbelianReduction;
pub use abelian::AbelianReductionError;

use std::cell::RefCell;
use std::fmt;
use std::ops::Add;
use std::ops::Div;
use std::ops::Mul;
use std::ops::Neg;
use std::ops::Sub;
use std::sync::Arc;

use num_rational::BigRational;
use rayon::prelude::*;

use crate::dim::DimError;
use crate::dim::DimTerm;
use crate::dim::ResolvedUnit;
use crate::dim::Scale;
use crate::dim::UnitDef;
use crate::dim::UnitRegistry;
use crate::dim::UnitRegistrySnapshot;
use crate::graph::BinderRenames;
use crate::graph::Budget;
use crate::graph::ClosedForm;
use crate::graph::Engine;
use crate::graph::Env;
use crate::graph::Evaluated;
use crate::graph::Extractor;
use crate::graph::Facts;
use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::ParseError;
use crate::graph::Report;
use crate::graph::RuleError;
use crate::graph::RuleSet;
use crate::graph::Saturate;
use crate::graph::SizeCost;
use crate::graph::op::core;
use crate::kernel::manifest::KernelManifest;
use crate::kernel::value::ScaleValue;
use crate::kernel::value::UnitValue;
use crate::kernel::value::Value;
use crate::rules;

/// The representation the answer should be in.
///
/// This is [`crate::kernel::call::Target`]: the typed API and the dynamic
/// ABI ask for phases with the same type.
pub use crate::kernel::call::Target;

mod cache;
mod extension;
mod indeterminate;
mod value;

pub use extension::CommutativitySpec;
pub use extension::OperatorSpec;
pub use extension::PredicateSpec;

pub use crate::deduction::Judgment;
pub use crate::deduction::JudgmentClaim;
pub use crate::deduction::ProofDiagnostic;
pub use crate::deduction::ProofTerm;
pub use crate::rules::calculus::IntegrationCertificate;
pub use crate::rules::calculus::IntegrationDecision;
pub use crate::rules::calculus::IntegrationMethod;
pub use crate::rules::calculus::IntegrationObstructionScope;
pub use crate::rules::calculus::IntegrationUnknown;
pub use cache::CachePolicy;
pub use cache::CacheStats;
pub use value::MergeError;

/// What to compute with and what to aim for.
#[derive(Clone, Debug)]
pub struct Config {
    sets: Arc<Vec<RuleSet>>,
    target: Target,
    bindings: Vec<(String, f64)>,
    assumptions: Vec<(String, Facts)>,
    deduction: Option<Arc<crate::deduction::Context>>,
    capture_support: bool,
    budget: Budget,
    dimension_mode: crate::graph::DimensionMode,
    dimension_assumptions: Vec<(String, String)>,
    /// Structured dimension assumptions, applied after the text ones.
    dimension_terms: Vec<(String, crate::kernel::signature::DimExpr)>,
    base_dimensions: Vec<String>,
    bypass_dimensions: bool,
    cancel_token: Option<Arc<std::sync::atomic::AtomicBool>>,
}

fn standard_rule_sets() -> &'static Arc<Vec<RuleSet>> {
    static SETS: std::sync::OnceLock<Arc<Vec<RuleSet>>> = std::sync::OnceLock::new();
    SETS.get_or_init(|| Arc::new(rules::standard()))
}

impl Default for Config {
    fn default() -> Self {
        Self::new()
    }
}

impl Config {
    /// All standard rule sets, symbolic target, default budget.
    #[must_use]
    pub fn new() -> Self {
        Self::with_rule_sets(Arc::clone(standard_rule_sets()))
    }

    /// No rule sets at all; add some with [`Config::with`].
    #[must_use]
    pub fn empty() -> Self {
        Self::with_rule_sets(Arc::default())
    }

    fn with_rule_sets(sets: Arc<Vec<RuleSet>>) -> Self {
        Self {
            sets,
            target: Target::Symbolic,
            bindings: Vec::new(),
            assumptions: Vec::new(),
            deduction: None,
            capture_support: false,
            budget: Budget::default(),
            dimension_mode: crate::graph::DimensionMode::Advisory,
            dimension_assumptions: Vec::new(),
            dimension_terms: Vec::new(),
            base_dimensions: Vec::new(),
            bypass_dimensions: false,
            cancel_token: None,
        }
    }

    /// Adds a rule set (and, implicitly, its dependencies).
    #[must_use]
    pub fn with(
        mut self,
        set: RuleSet,
    ) -> Self {
        Arc::make_mut(&mut self.sets).push(set);
        self
    }

    /// Asks for a closed-form answer.
    #[must_use]
    pub const fn symbolic(mut self) -> Self {
        self.target = Target::Symbolic;
        self
    }

    /// Asks for a numeric answer within `tolerance`.
    #[must_use]
    pub const fn numeric(
        mut self,
        tolerance: f64,
    ) -> Self {
        self.target = Target::Numeric { tolerance };
        self
    }

    /// Binds a symbol to a value for numeric evaluation.
    #[must_use]
    pub fn bind(
        mut self,
        symbol: &str,
        value: f64,
    ) -> Self {
        self.bindings.push((symbol.to_owned(), value));
        self
    }

    /// Declares facts about a symbol — for example
    /// [`Facts::POSITIVE`] or [`Facts::REAL`] — that conditional identities
    /// may rely on.
    #[must_use]
    pub fn assume(
        mut self,
        symbol: &str,
        facts: Facts,
    ) -> Self {
        self.assumptions.push((symbol.to_owned(), facts));
        self
    }

    /// Run under typed, scoped exact-real premises. The resulting answer is
    /// valid in this context, which also participates in the cache key.
    #[must_use]
    pub fn with_deduction(
        mut self,
        context: crate::deduction::Context,
    ) -> Self {
        self.deduction = (!context.is_empty()).then(|| Arc::new(context));
        self
    }

    fn deduction_context(&self) -> Option<Arc<crate::deduction::Context>> {
        use crate::deduction::Comparison;
        use crate::deduction::PremiseOrigin;
        use crate::deduction::RealForm;
        use crate::deduction::Relation;

        if self.assumptions.is_empty() {
            return self.deduction.clone();
        }
        let origin = |index: usize| PremiseOrigin::Legacy(index as u64);
        let mut context = self.deduction.as_deref().cloned().unwrap_or_default();
        for (index, (symbol, facts)) in self.assumptions.iter().enumerate() {
            if facts.has(Facts::INTEGER) {
                context = context.with_integer_from(symbol.as_str(), origin(index));
            } else if facts.has(Facts::REAL) {
                context = context.with_real_from(symbol.as_str(), origin(index));
            }
        }
        let zero = RealForm::default();
        for (index, (symbol, facts)) in self.assumptions.iter().enumerate() {
            if !context.declares_real(symbol) {
                if facts.has(Facts::NONZERO) {
                    context = context.with_scalar_nonzero(symbol, origin(index));
                }
                continue;
            }
            for (known, relation) in [
                (Facts::NONZERO, Relation::Ne),
                (Facts::NONNEGATIVE, Relation::Ge),
                (Facts::NONPOSITIVE, Relation::Le),
            ] {
                if facts.has(known) {
                    let premise =
                        Comparison::new(RealForm::symbol(symbol.as_str()), relation, &zero);
                    context = context.assuming_from(premise, origin(index));
                }
            }
        }
        (!context.is_empty()).then(|| Arc::new(context))
    }

    fn check_deduction(&self) -> Result<(), ComputeError> {
        let Some(context) = self.deduction_context() else {
            return Ok(());
        };
        Self::check_context_consistency(&context)?;
        self.check_numeric_deduction(&context, None)
    }

    fn check_symbolic_scope(&self) -> Result<(), ComputeError> {
        if matches!(self.target, Target::Symbolic) {
            self.deduction_context()
                .as_deref()
                .map_or(Ok(()), Self::check_context_consistency)
        } else {
            Ok(())
        }
    }

    fn check_context_consistency(context: &crate::deduction::Context) -> Result<(), ComputeError> {
        if context.contradiction().is_some() {
            return Err(ComputeError::Domain(
                "contradictory scoped assumptions".to_owned(),
            ));
        }
        Ok(())
    }

    fn check_numeric_deduction(
        &self,
        context: &crate::deduction::Context,
        free: Option<&std::collections::BTreeSet<Arc<str>>>,
    ) -> Result<(), ComputeError> {
        if matches!(self.target, Target::Numeric { .. }) {
            use crate::deduction::Comparison;
            use crate::deduction::Predicate;
            use crate::deduction::Rational;
            use crate::deduction::RealForm;
            use crate::deduction::Relation;
            use crate::deduction::ScalarDomain;

            let mut bindings = context.clone();
            // Analytic contracts are scoped hypotheses, independently of
            // the numeric bindings. A mixed condition must still follow
            // from those contracts together with the actual bindings.
            bindings.remove_point_facts(None);
            let mut seen = std::collections::BTreeSet::new();
            for (symbol, value) in self.bindings.iter().rev() {
                if free.is_none_or(|free| free.contains(symbol.as_str()))
                    && (context.mentions_real_form(symbol) || context.mentions_domain(symbol))
                    && seen.insert(symbol.as_str())
                {
                    if context.mentions_domain(symbol) {
                        for domain in [
                            ScalarDomain::Real,
                            ScalarDomain::Integer,
                            ScalarDomain::NonZero,
                        ] {
                            let premise = Predicate::Domain(domain.claim(symbol.as_str()));
                            bindings =
                                bindings.assuming_predicate(if domain.contains_binary64(*value) {
                                    premise
                                } else {
                                    premise.negate()
                                });
                        }
                    }
                    let Some(value) = Rational::from_float(*value) else {
                        if context.declares_real(symbol) {
                            return Err(ComputeError::Domain(format!(
                                "the binding of `{symbol}` must be a finite real number"
                            )));
                        }
                        continue;
                    };
                    if context.declares_domain(&crate::deduction::DomainClaim::Integer(Arc::from(
                        symbol.as_str(),
                    ))) && !value.is_integer()
                    {
                        return Err(ComputeError::Domain(format!(
                            "the binding of `{symbol}` must be an integer"
                        )));
                    }
                    bindings = bindings.assuming(Comparison::new(
                        RealForm::symbol(symbol.as_str()),
                        Relation::Eq,
                        &RealForm::constant(value),
                    ));
                }
            }
            if context.integer_symbols().any(|name| !seen.contains(name))
                || context
                    .assumptions()
                    .iter()
                    .any(|premise| bindings.prove(premise).is_none())
                || context
                    .predicates()
                    .iter()
                    .any(|premise| bindings.prove_predicate(premise).is_none())
            {
                return Err(ComputeError::Domain(
                    "the numeric bindings must establish the scoped assumptions".to_owned(),
                ));
            }
        }
        Ok(())
    }

    #[allow(
        clippy::single_call_fn,
        reason = "keeps per-request premise validation separate from graph setup"
    )]
    fn prepare_numeric_scope(
        &self,
        graph: &mut Graph,
        root: NodeId,
        env: &Env,
    ) -> Result<bool, ComputeError> {
        if !matches!(self.target, Target::Numeric { .. }) {
            return Ok(false);
        }
        let Some(context) = graph.point_context(root) else {
            return Ok(false);
        };
        let mut free = graph.numeric_scope_symbols(root, env);
        context.extend_point_dependencies(&mut free);
        let restricted = graph.restrict_numeric_premises(&free);
        if let Some(context) = graph.deduction_context() {
            Self::check_context_consistency(context)?;
        }
        // Explicit typed premises are obligations on a numeric caller.
        // Legacy facts may establish a closed answer without a binding.
        if let Some(typed) = &self.deduction {
            let mut typed = typed.as_ref().clone();
            typed.restrict_point_facts_to(&free);
            self.check_numeric_deduction(&typed, Some(&free))?;
        }
        if !self.assumptions.is_empty()
            && let Some(context) = graph.point_context(root)
        {
            let mut seen = std::collections::BTreeSet::new();
            for (name, value) in self.bindings.iter().rev() {
                if free.contains(name.as_str())
                    && seen.insert(name)
                    && !context.accepts_legacy_binding(name, *value)
                {
                    return Err(ComputeError::Domain(format!(
                        "the binding of `{name}` contradicts its declared facts"
                    )));
                }
            }
        }
        Ok(restricted)
    }

    /// The search budget in effect.
    #[must_use]
    pub fn current_budget(&self) -> Budget {
        self.budget.clone()
    }

    /// Sets the dimensional checking mode. The default is
    /// [`DimensionMode::Advisory`](crate::graph::DimensionMode).
    #[must_use]
    pub const fn dimensions(
        mut self,
        mode: crate::graph::DimensionMode,
    ) -> Self {
        self.dimension_mode = mode;
        self
    }

    /// The dimensional checking mode.
    #[must_use]
    pub const fn dimension_mode(&self) -> crate::graph::DimensionMode {
        self.dimension_mode
    }

    /// Declares the dimension of a symbol as text: a unit expression
    /// (`"m/s"`, `"km/h"`), a base-dimension product (`"Length/Time"`), an
    /// explicit base dimension (`"base:T"`, needed when a custom base has
    /// the same name as a unit), or `"any"`.
    ///
    /// Unit symbols take precedence over base names for bare text, so `"T"`
    /// is always the tesla. Use `"base:Name"` to force a base dimension.
    #[must_use]
    pub fn dimension(
        mut self,
        symbol: &str,
        text: &str,
    ) -> Self {
        self.dimension_assumptions
            .push((symbol.to_owned(), text.to_owned()));
        self
    }

    /// Declares a base dimension the engine does not have.
    ///
    /// The seven SI bases always exist. A unit on a base of the host's own
    /// (`unit EUR : Currency`) needs that base in the graph's arena before its
    /// dimension can be interned, and this is the declaration that puts it
    /// there. It is idempotent: declaring the same name twice is harmless.
    ///
    /// [`Config::dimension_term`] interns the bases it names on its own, so
    /// this is only needed when a *unit* — rather than a symbol — is what
    /// carries the custom dimension.
    #[must_use]
    pub fn base_dimension(
        mut self,
        name: &str,
    ) -> Self {
        self.base_dimensions.push(name.to_owned());
        self
    }

    /// Declares the dimension of a symbol from a structured expression.
    ///
    /// This is the entry a generated typed front end should use. Unlike
    /// [`Config::dimension`] it never parses text, so a unit symbol and a base
    /// dimension that happen to share a name cannot be confused, and a base
    /// dimension the engine has never seen (`Currency`) is defined on the way
    /// in rather than rejected.
    ///
    /// Structured assumptions are applied after the text ones, so the two can
    /// be mixed and the structured one wins.
    #[must_use]
    pub fn dimension_term(
        mut self,
        symbol: &str,
        dim: crate::kernel::signature::DimExpr,
    ) -> Self {
        self.dimension_terms.push((symbol.to_owned(), dim));
        self
    }

    /// Declares the dimension of the value of a function symbol. This is the
    /// same declaration as [`Config::dimension`]; it exists for readability
    /// at call sites that describe function values.
    #[must_use]
    pub fn dimension_of(
        self,
        symbol: &str,
        text: &str,
    ) -> Self {
        self.dimension(symbol, text)
    }

    /// Registers a user-defined base dimension (for example `Currency`).
    #[must_use]
    pub fn define_base_dimension(
        mut self,
        name: &str,
    ) -> Self {
        self.base_dimensions.push(name.to_owned());
        self
    }

    /// Disables hard dimensional errors even in
    /// [`DimensionMode::Strict`](crate::graph::DimensionMode): dimensions are
    /// still inferred and reported, but a conflict never fails the computation.
    /// This is the explicit escape hatch for intentionally non-physical
    /// formulas.
    #[must_use]
    pub const fn bypass_dimension_checks(mut self) -> Self {
        self.bypass_dimensions = true;
        self
    }

    /// Replaces the search budget.
    #[must_use]
    pub const fn budget(
        mut self,
        budget: Budget,
    ) -> Self {
        self.budget = budget;
        self
    }

    /// Sets the wall-clock time limit on the search budget (`None` clears it).
    #[must_use]
    pub const fn time_limit(
        mut self,
        limit: Option<std::time::Duration>,
    ) -> Self {
        self.budget.time_limit = limit;
        self
    }

    /// Installs a cooperative cancellation token for computations using this
    /// configuration. Setting the token's flag from another thread interrupts
    /// the computation with [`ComputeError::Cancelled`].
    #[must_use]
    pub fn cancel_token(
        mut self,
        token: Option<Arc<std::sync::atomic::AtomicBool>>,
    ) -> Self {
        self.cancel_token = token;
        self
    }
}

/// Why a computation could not produce an answer.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ComputeError {
    /// The embedding host cancelled the computation.
    Cancelled,
    /// A term belongs to a different session.
    ForeignTerm {
        /// The session that owns the term.
        expected: crate::kernel::value::SessionId,
        /// The session that received it.
        got: crate::kernel::value::SessionId,
    },
    /// A rule set failed to install.
    Rule(RuleError),
    /// Input text could not be parsed.
    Parse(ParseError),
    /// An operator name is not registered.
    UnknownOperator(String),
    /// A registered operator was called with an unsupported number of arguments.
    Arity {
        /// The operator's name.
        op: String,
        /// The expected arity description.
        expected: String,
        /// The number of arguments supplied.
        got: usize,
    },
    /// A numeric answer was requested but the term could not be evaluated;
    /// carries the best symbolic form that was reached.
    NotNumeric(String),
    /// A dimension conflict in strict mode.
    Dimension(crate::graph::DimError),
    /// Inputs fell outside the operator's domain (for instance a non-finite
    /// initial objective or gradient in optimisation).
    Domain(String),
    /// The rules derived that two different numbers are equal. This is a
    /// bug in a rule set; the session must be discarded.
    Inconsistent(String),
}

impl fmt::Display for ComputeError {
    fn fmt(
        &self,
        f: &mut fmt::Formatter<'_>,
    ) -> fmt::Result {
        match self {
            | Self::Cancelled => write!(f, "computation cancelled"),
            | Self::ForeignTerm { expected, got } => {
                write!(f, "term belongs to {expected}, not to {got}")
            },
            | Self::Rule(e) => write!(f, "{e}"),
            | Self::Parse(e) => write!(f, "{e}"),
            | Self::UnknownOperator(name) => write!(f, "unknown operator `{name}`"),
            | Self::Arity { op, expected, got } => {
                write!(
                    f,
                    "operator `{op}` cannot take {got} arguments (expected {expected})"
                )
            },
            | Self::NotNumeric(term) => {
                write!(f, "no numeric value could be determined for `{term}`")
            },
            | Self::Dimension(error) => write!(f, "{error}"),
            | Self::Domain(what) => write!(f, "outside the domain of the operator: {what}"),
            | Self::Inconsistent(what) => write!(f, "rule set is unsound: derived {what}"),
        }
    }
}

impl std::error::Error for ComputeError {}

impl From<RuleError> for ComputeError {
    fn from(value: RuleError) -> Self {
        Self::Rule(value)
    }
}

impl From<ParseError> for ComputeError {
    fn from(value: ParseError) -> Self {
        Self::Parse(value)
    }
}

/// The units one session knows: the built-in table plus the units that
/// session registered.
///
/// The registry belongs to the session, not to the process. Every engine of
/// the session is given a copy (see [`Engine::set_unit_registry`]) before its
/// manifest is built, so a unit registered here is described by this
/// session's [`KernelManifest`] and by no other session's. Registering a unit
/// therefore does not go through [`crate::dim::units::register`], the table
/// every process shares.
///
/// A unit a *plugin* registers arrives here too: [`Template::with_units`]
/// hands this registry to the plugin's [`Registry`](crate::kernel::plugin::Registry),
/// so the plugin's units are the session's and not the process's.
#[derive(Clone, Debug, Default)]
pub(super) struct SessionUnits {
    /// Units registered into this session, in registration order.
    extra: Vec<UnitDef>,
}

impl SessionUnits {
    /// The registry an engine's manifest describes.
    ///
    /// The engine keeps no handle to its registry, only the manifest built
    /// from it, so this is how a session carries its units forward when its
    /// configuration changes — a unit is added, or a template is built for
    /// another set of rule sets.
    pub(super) fn from_manifest(manifest: &KernelManifest) -> Self {
        let global = crate::dim::units::all();
        let extra = manifest
            .units
            .iter()
            .map(unit_def)
            // What the shared table already describes is not this session's,
            // unless this session redefined it.
            .filter(|unit| !global.contains(unit))
            .collect();
        Self { extra }
    }
}

/// A unit as the manifest carries it, back as a definition.
fn unit_def(unit: &UnitValue) -> UnitDef {
    fn scale(value: &ScaleValue) -> Scale {
        Scale {
            rat: BigRational::new(value.numer.clone(), value.denom.clone()),
            pi: value.pi,
        }
    }
    UnitDef {
        name: unit.name.clone(),
        aliases: unit.aliases.clone(),
        dimension: unit.dimension.clone(),
        scale: scale(&unit.scale),
        offset: unit
            .offset
            .as_ref()
            .map(|offset| BigRational::new(offset.numer.clone(), offset.denom.clone())),
        prefixable: unit.prefixable,
        affine: unit.affine,
        display: unit.display.clone(),
        category: unit.category.clone(),
        since: unit.since.clone(),
    }
}

impl UnitRegistry for SessionUnits {
    fn list(&self) -> Vec<UnitDef> {
        let mut units = crate::dim::units::all();
        for unit in &self.extra {
            match units.iter_mut().find(|known| known.name == unit.name) {
                | Some(slot) => *slot = unit.clone(),
                | None => units.push(unit.clone()),
            }
        }
        units.sort_by(|a, b| a.name.cmp(&b.name));
        units
    }

    fn lookup(
        &self,
        name: &str,
    ) -> Option<UnitDef> {
        self.extra
            .iter()
            .find(|unit| unit.name == name || unit.aliases.iter().any(|alias| alias == name))
            .cloned()
            .or_else(|| crate::dim::units::lookup(name))
    }

    fn resolve(
        &self,
        expr: &str,
    ) -> Result<ResolvedUnit, DimError> {
        // A single unit, this session's own included; a compound expression
        // is resolved by the shared parser, which does not know this
        // session's units yet.
        if let Some(unit) = self.lookup(expr.trim()) {
            return Ok(ResolvedUnit {
                dimension: unit.dimension,
                scale: unit.scale,
                offset: unit.offset,
                affine: unit.affine,
            });
        }
        crate::dim::units::resolve(expr)
    }

    fn register(
        &mut self,
        unit: UnitDef,
    ) -> Result<(), DimError> {
        if unit.name.trim().is_empty() {
            return Err(DimError::Parse {
                text: unit.name,
                reason: String::from("a unit needs a name"),
            });
        }
        let clash = |other: &UnitDef| other.name != unit.name && other.dimension != unit.dimension;
        if let Some(known) = self.extra.iter().find(|known| known.name == unit.name)
            && clash(known)
        {
            return Err(DimError::Parse {
                text: unit.name.clone(),
                reason: String::from("a different unit already has this name"),
            });
        }
        if let Some(alias) = unit.aliases.iter().find(|alias| {
            self.extra
                .iter()
                .any(|known| known.aliases.contains(alias) && clash(known))
        }) {
            return Err(DimError::Parse {
                text: alias.clone(),
                reason: String::from("a different unit already has this alias"),
            });
        }
        self.extra.retain(|known| known.name != unit.name);
        self.extra.push(unit);
        Ok(())
    }

    fn format(
        &self,
        dim: &DimTerm,
        value: &Value,
    ) -> String {
        crate::dim::StandardRegistry.format(dim, value)
    }

    fn snapshot(&self) -> UnitRegistrySnapshot {
        let units = self.list();
        UnitRegistrySnapshot {
            hash: crate::kernel::codec::digest(&units),
            units,
        }
    }
}

/// A graph with a set of rule sets installed, and the engine bound to it.
#[derive(Clone)]
struct Template {
    /// The rule sets themselves, so that a dynamic call can build a
    /// [`Config`] that selects this template.
    rule_sets: Arc<Vec<RuleSet>>,
    graph: Graph,
    engine: Engine,
}

struct Inner {
    /// The term store: every [`Term`] is a node of this graph. It is a
    /// plain hash-consed DAG; no equalities are ever asserted in it.
    graph: Graph,
    templates: Vec<Arc<Template>>,
    /// Plugins registered into this session. They are part of the
    /// configuration, so a template that is built later installs them too.
    plugins: Vec<Arc<dyn crate::kernel::plugin::Plugin>>,
    /// Ids handed out to plugins, in registration order.
    plugin_count: u32,
    /// Answers and lemmas of earlier computations (see [`CachePolicy`]).
    cache: cache::ComputeCache,
}

/// Owns the term store and the engines that compute on it.
///
/// Each [`Session::compute`] call runs in a private copy of a template
/// graph: the request is copied in, the search happens there, and only the
/// answer is copied back. Requests therefore cannot slow each other down or
/// influence each other's results, and a session can live as long as the
/// program.
///
/// A session is single-threaded; create one per thread. Terms built in one
/// session must not be used in another.
pub struct Session {
    inner: RefCell<Inner>,
    id: crate::kernel::value::SessionId,
    native_objects: crate::kernel::native_objects::NativeObjects,
}

impl fmt::Debug for Session {
    fn fmt(
        &self,
        f: &mut fmt::Formatter<'_>,
    ) -> fmt::Result {
        let inner = self.inner.borrow();
        write!(
            f,
            "Session({} terms, {} rule configurations)",
            inner.graph.len(),
            inner.templates.len()
        )
    }
}

impl Default for Session {
    fn default() -> Self {
        Self::new()
    }
}

/// A handle to a term of a [`Session`]. Cheap to copy.
/// Infallible expression builders panic if combined terms come from different sessions.
#[derive(Copy, Clone)]
pub struct Term<'s> {
    session: &'s Session,
    node: NodeId,
}

/// The result of [`Session::compute`].
#[derive(Clone, Debug)]
pub struct Answer<'s> {
    /// The answer as a term: a closed form for a symbolic target, a float
    /// literal for a numeric one.
    pub term: Term<'s>,
    /// The numeric value, when one is known.
    pub value: Option<f64>,
    /// Estimated absolute error of `value`.
    pub error: Option<f64>,
    /// Whether the request was fully reduced. Pending operators and
    /// indeterminate forms involving infinity keep this flag false.
    pub reduced: bool,
    /// The inferred dimension of `term` (`None` when dimensional checking is
    /// off or no dimension could be inferred).
    pub dimension: Option<crate::graph::Dimension>,
    /// Dimensional findings of an advisory run (conflicts, coverage gaps,
    /// unresolved symbols).
    pub diagnostics: Vec<crate::graph::DimError>,
    /// Advisory findings from the requested operator. These include the
    /// real-domain restriction of `solve` when it omits non-real roots.
    pub operator_diagnostics: Vec<crate::kernel::diag::Diag>,
    /// What the engine did.
    pub report: Report,
}

/// A symbolic result with a sufficient checked set of premise dependencies.
#[derive(Clone, Debug)]
pub struct ScopedAnswer<'s> {
    /// The ordinary symbolic result from the same search.
    pub answer: Answer<'s>,
    /// A replayed dependency slice. An absent slice requires keeping the
    /// complete request scope with the result.
    pub support: Option<crate::graph::EqualitySupport>,
}

fn standard_template() -> Result<Arc<Template>, RuleError> {
    static STANDARD: crate::kernels::reuse::PlanCache<u64, Template> =
        crate::kernels::reuse::PlanCache::new(1);
    let revision = crate::dim::units::registry_revision();
    STANDARD.try_get_or_insert_with(revision, || {
        Template::new(Arc::clone(standard_rule_sets())).map(Arc::new)
    })
}

/// Reads the shared baseline manifest without creating a session.
pub(crate) fn standard_manifest() -> Arc<KernelManifest> {
    standard_template().map_or_else(
        |_| Arc::new(KernelManifest::default()),
        |template| template.engine.manifest_arc(),
    )
}

impl Session {
    /// A session with the operators of every standard rule set registered.
    /// The installed rules and manifest are shared between standard sessions
    /// created with the same process-wide unit registry revision.
    ///
    /// # Panics
    /// Panics if the built-in rule sets fail to install, which would be a
    /// bug in rssn itself.
    #[must_use]
    pub fn new() -> Self {
        let template = standard_template().unwrap_or_else(|error| broken_builtin(&error));
        Self::from_template(template)
    }

    /// A session with exactly the given rule sets pre-installed.
    ///
    /// # Errors
    /// Fails when a rule set does not install.
    pub fn with_rules(sets: &[RuleSet]) -> Result<Self, RuleError> {
        let template = Template::new(Arc::new(sets.to_vec()))?;
        Ok(Self::from_template(Arc::new(template)))
    }

    fn from_template(template: Arc<Template>) -> Self {
        let graph = template.graph.clone();
        Self {
            id: next_session_id(),
            native_objects: crate::kernel::native_objects::NativeObjects::new(),
            inner: RefCell::new(Inner {
                graph,
                templates: vec![template],
                plugins: Vec::new(),
                plugin_count: 0,
                cache: cache::ComputeCache::default(),
            }),
        }
    }

    const fn term(
        &self,
        node: NodeId,
    ) -> Term<'_> {
        Term { session: self, node }
    }

    /// Registers a unit in this session.
    ///
    /// The unit is described by this session's [manifest](Session::manifest)
    /// and by no other session's: it goes into the session's own
    /// [`UnitRegistry`], not into the table every session shares. The built-in
    /// units stay available. Every installed rule configuration must accept
    /// the unit before the session publishes it.
    ///
    /// # Errors
    /// Fails when the name or an alias already belongs to a unit with a
    /// different dimension.
    pub fn register_unit(
        &mut self,
        unit: UnitDef,
    ) -> Result<(), DimError> {
        let mut inner = self.inner.borrow_mut();
        let Some((last, earlier)) = inner.templates.split_last() else {
            return Ok(());
        };
        let prepare = |template: &Template, unit| {
            let mut units = SessionUnits::from_manifest(template.engine.manifest());
            units.register(unit)?;
            Ok::<_, DimError>(units)
        };
        let mut replacements = Vec::with_capacity(inner.templates.len());
        for template in earlier {
            replacements.push(prepare(template, unit.clone())?);
        }
        replacements.push(prepare(last, unit)?);
        for (template, units) in inner.templates.iter_mut().zip(replacements) {
            let template = Arc::make_mut(template);
            template.engine.set_unit_registry(units);
            template.engine.refresh_manifest(&template.graph);
        }
        inner.cache.invalidate();
        Ok(())
    }

    /// The symbol named `name`.
    pub fn sym(
        &self,
        name: &str,
    ) -> Term<'_> {
        self.term(self.inner.borrow_mut().graph.sym(name))
    }

    /// An exact integer.
    pub fn int(
        &self,
        value: i64,
    ) -> Term<'_> {
        self.term(self.inner.borrow_mut().graph.int(value))
    }

    /// The exact fraction `numerator / denominator`; `None` for a zero
    /// denominator.
    pub fn rational(
        &self,
        numerator: i64,
        denominator: i64,
    ) -> Option<Term<'_>> {
        let n = Number::fraction(numerator, denominator)?;
        Some(self.term(self.inner.borrow_mut().graph.num(n)))
    }

    /// A floating point number.
    pub fn float(
        &self,
        value: f64,
    ) -> Term<'_> {
        self.term(self.inner.borrow_mut().graph.float(value))
    }

    /// Stores an owned binary literal, independent of the caller's buffer.
    pub(crate) fn byte_literal(
        &self,
        bytes: &[u8],
    ) -> Term<'_> {
        let blob = crate::graph::Blob::new("bytes", bytes.to_vec());
        self.term(
            self.inner
                .borrow_mut()
                .graph
                .lit(crate::graph::Payload::Blob(blob)),
        )
    }

    /// The term with handle `id` (see [`Term::id`]); `None` when this
    /// session has no such term.
    #[must_use]
    pub fn term_by_id(
        &self,
        id: u32,
    ) -> Option<Term<'_>> {
        let node = NodeId::from_raw(id);
        (node.index() < self.inner.borrow().graph.len()).then(|| self.term(node))
    }

    /// Parses a term from infix text.
    ///
    /// # Errors
    /// Returns the parser's complaint.
    pub fn parse(
        &self,
        text: &str,
    ) -> Result<Term<'_>, ComputeError> {
        Ok(self.term(self.inner.borrow_mut().graph.parse(text)?))
    }

    /// Applies the operator named `op` to `args`.
    ///
    /// # Errors
    /// Fails when the operator is unknown, the arity is wrong, or an
    /// argument belongs to another session.
    pub fn call<'s>(
        &'s self,
        op: &str,
        args: &[Term<'s>],
    ) -> Result<Term<'s>, ComputeError> {
        for term in args {
            term.check_owner(self)?;
        }
        let mut inner = self.inner.borrow_mut();
        let id = inner
            .graph
            .ops()
            .lookup(op)
            .ok_or_else(|| ComputeError::UnknownOperator(op.to_owned()))?;
        let mut stack = [NodeId::NONE; 8];
        let node = if args.len() <= 8 {
            for (slot, t) in stack[..args.len()].iter_mut().zip(args) {
                *slot = t.node;
            }
            call_op_node(&mut inner.graph, op, id, &stack[..args.len()])?
        } else {
            let nodes: Vec<NodeId> = args.iter().map(|t| t.node).collect();
            call_op_node(&mut inner.graph, op, id, &nodes)?
        };
        Ok(self.term(node))
    }

    /// Applies the operator named `op` to raw term handles, avoiding
    /// intermediate `Vec` allocations on normal arities (`<= 8`).
    pub(crate) fn call_ids(
        &self,
        op: &str,
        ids: &[u32],
    ) -> Result<u32, ComputeError> {
        let mut inner = self.inner.borrow_mut();
        let id = inner
            .graph
            .ops()
            .lookup(op)
            .ok_or_else(|| ComputeError::UnknownOperator(op.to_owned()))?;
        let mut stack = [NodeId::NONE; 8];
        let graph_len = inner.graph.len();
        let node = if ids.len() <= 8 {
            for (slot, &raw) in stack[..ids.len()].iter_mut().zip(ids) {
                let node = NodeId::from_raw(raw);
                if node.index() >= graph_len {
                    return Err(ComputeError::UnknownOperator("invalid term".to_owned()));
                }
                *slot = node;
            }
            call_op_node(&mut inner.graph, op, id, &stack[..ids.len()])?
        } else {
            let mut nodes = Vec::with_capacity(ids.len());
            for &raw in ids {
                let node = NodeId::from_raw(raw);
                if node.index() >= graph_len {
                    return Err(ComputeError::UnknownOperator("invalid term".to_owned()));
                }
                nodes.push(node);
            }
            call_op_node(&mut inner.graph, op, id, &nodes)?
        };
        Ok(self.term(node).id())
    }

    /// Interpret a concrete term in the exact-real theory. A typed caller
    /// supplies the symbols known to range over real values. The supported
    /// syntax contains exact literals and total arithmetic only.
    #[must_use]
    pub fn exact_real_form(
        &self,
        term: Term<'_>,
        declares_real: impl Fn(&str) -> bool,
    ) -> Option<crate::deduction::RealForm> {
        term.check_owner(self).ok()?;
        self.inner
            .borrow()
            .graph
            .exact_real_form(term.node, declares_real)
    }

    /// Read a concrete proposition in the total exact-real sublanguage.
    #[must_use]
    pub fn exact_predicate(
        &self,
        term: Term<'_>,
        declares_real: impl Fn(&str) -> bool,
    ) -> Option<crate::deduction::Predicate> {
        term.check_owner(self).ok()?;
        self.inner
            .borrow()
            .graph
            .lower_real_predicate(term.node, &declares_real)
    }

    /// Explain whether a derivative of a definite integral can move under the
    /// integral. The query checks the same binder pattern and premises as the
    /// symbolic rewrite and leaves the term unchanged.
    ///
    /// # Errors
    /// Reports a foreign term, inconsistent premises, or cancellation.
    pub fn explain_integral_interchange(
        &self,
        request: Term<'_>,
        config: &Config,
    ) -> Result<crate::deduction::IntegralInterchangeDecision, ComputeError> {
        self.inspect_scoped_request(
            request,
            config,
            rules::calculus::explain_integral_interchange,
        )
    }

    /// Explain whether a fixed-interval derivative of a composed integrand
    /// has sufficient regularity over a full neighborhood.
    ///
    /// # Errors
    /// Reports a foreign term, inconsistent premises, or cancellation.
    pub fn explain_composed_interchange(
        &self,
        request: Term<'_>,
        config: &Config,
    ) -> Result<crate::deduction::ComposedInterchangeDecision, ComputeError> {
        self.inspect_scoped_request(request, config, |graph, root, context| {
            rules::calculus::explain_composed_interchange(
                graph,
                root,
                graph.point_context(root).unwrap_or(context),
            )
        })
    }

    /// Explain whether a uniformly convergent series may move outside a
    /// definite integral. The query leaves the term unchanged.
    ///
    /// # Errors
    /// Reports a foreign term, inconsistent premises, or cancellation.
    pub fn explain_series_interchange(
        &self,
        request: Term<'_>,
        config: &Config,
    ) -> Result<crate::deduction::SeriesInterchangeDecision, ComputeError> {
        self.inspect_scoped_request(request, config, rules::calculus::explain_series_interchange)
    }

    /// Explain termwise integration when a geometric factor controls a
    /// compositional amplitude on the whole interval.
    ///
    /// # Errors
    /// Reports a foreign term, inconsistent premises, or cancellation.
    pub fn explain_geometric_series_interchange(
        &self,
        request: Term<'_>,
        config: &Config,
    ) -> Result<crate::deduction::GeometricSeriesInterchangeDecision, ComputeError> {
        self.inspect_scoped_request(
            request,
            config,
            rules::calculus::explain_geometric_series_interchange,
        )
    }

    /// Explain whether repeated integration over a finite rectangle can
    /// change order using the original integrand's continuity evidence.
    ///
    /// # Errors
    /// Reports a foreign term, inconsistent premises, or cancellation.
    pub fn explain_rectangular_interchange(
        &self,
        request: Term<'_>,
        config: &Config,
    ) -> Result<crate::deduction::RectangularInterchangeDecision, ComputeError> {
        self.inspect_scoped_request(
            request,
            config,
            rules::calculus::explain_rectangular_interchange,
        )
    }

    /// Explain Tonelli or Fubini on independent extended-real measure
    /// integrals, including mixtures of Lebesgue and counting measure.
    ///
    /// # Errors
    /// Reports a foreign term, inconsistent premises, or cancellation.
    pub fn explain_product_interchange(
        &self,
        request: Term<'_>,
        config: &Config,
    ) -> Result<crate::deduction::ProductInterchangeDecision, ComputeError> {
        self.inspect_scoped_request(
            request,
            config,
            rules::calculus::explain_product_interchange,
        )
    }

    /// Explain Tonelli or Fubini for the concrete generalized measure
    /// request, including lexical dependent bounds and restricted products.
    ///
    /// # Errors
    /// Reports a foreign term, inconsistent premises, or cancellation.
    pub fn explain_measure_integral(
        &self,
        request: Term<'_>,
        config: &Config,
    ) -> Result<crate::deduction::MeasureIntegralDecision, ComputeError> {
        self.inspect_scoped_request(request, config, rules::calculus::explain_measure_integral)
    }

    /// Replay a generalized measure certificate on the original symbolic
    /// request and current lexical premises.
    ///
    /// # Errors
    /// Reports a foreign term, inconsistent premises, or cancellation.
    pub fn check_measure_integral(
        &self,
        request: Term<'_>,
        config: &Config,
        proof: &crate::deduction::MeasureIntegralCertificate,
    ) -> Result<bool, ComputeError> {
        self.inspect_scoped_request(request, config, |graph, root, context| {
            rules::calculus::check_measure_integral(graph, root, context, proof)
        })
    }

    /// Explain an integral under either disintegration of a finite joint measure.
    ///
    /// # Errors
    /// Reports a foreign term, inconsistent premises, or cancellation.
    pub fn explain_disintegrated_integral(
        &self,
        request: Term<'_>,
        config: &Config,
    ) -> Result<crate::deduction::DisintegratedIntegralDecision, ComputeError> {
        self.inspect_scoped_request(
            request,
            config,
            rules::calculus::explain_disintegrated_integral,
        )
    }

    /// Replay the exact joint law, both conditional kernels and integrability.
    ///
    /// # Errors
    /// Reports a foreign term, inconsistent premises, or cancellation.
    pub fn check_disintegrated_integral(
        &self,
        request: Term<'_>,
        config: &Config,
        proof: &crate::deduction::DisintegratedIntegralCertificate,
    ) -> Result<bool, ComputeError> {
        self.inspect_scoped_request(request, config, |graph, root, context| {
            rules::calculus::check_disintegrated_integral(graph, root, context, proof)
        })
    }

    /// Check ordinary or absolute convergence of the supported integral,
    /// series, or product of measures on the original symbolic term.
    ///
    /// # Errors
    /// Reports a foreign term, inconsistent premises, or cancellation.
    pub fn explain_convergence(
        &self,
        request: Term<'_>,
        config: &Config,
    ) -> Result<crate::deduction::ConvergenceDecision, ComputeError> {
        self.inspect_scoped_request(request, config, rules::calculus::explain_convergence)
    }

    fn inspect_scoped_request<T>(
        &self,
        request: Term<'_>,
        config: &Config,
        inspect: impl FnOnce(&Graph, NodeId, &crate::deduction::Context) -> T,
    ) -> Result<T, ComputeError> {
        crate::cancellation::checkpoint().map_err(|_| ComputeError::Cancelled)?;
        request.check_owner(self)?;
        let config = config.clone().symbolic();
        config.check_symbolic_scope()?;
        let mut inner = self.inner.borrow_mut();
        let index = template_index(&mut inner, &config)?;
        let template = inner
            .templates
            .get(index)
            .ok_or_else(|| ComputeError::UnknownOperator("engine".to_owned()))?;
        let (job, _) = prepare(template, &inner.graph, request.node, &config, false, &[])?;
        let Some(context) = job.graph.deduction_context() else {
            return Ok(inspect(
                &job.graph,
                job.root,
                &crate::deduction::Context::default(),
            ));
        };
        Ok(inspect(&job.graph, job.root, context))
    }

    /// Analyze an indefinite integral, including supported special functions.
    /// Expression handles in the decision belong to this session.
    ///
    /// # Errors
    /// Reports an invalid request, incompatible configuration or cancellation.
    pub fn analyze_integral<'s>(
        &'s self,
        input: Term<'s>,
        variable: Term<'s>,
        config: &Config,
    ) -> Result<IntegrationDecision<Term<'s>>, ComputeError> {
        self.analyze_integral_with(input, variable, config, rules::calculus::analyze_integral)
    }

    /// Analyze elementary integrability in the supported exact fragments.
    ///
    /// # Errors
    /// Reports an invalid request, incompatible configuration or cancellation.
    pub fn analyze_elementary_integral<'s>(
        &'s self,
        input: Term<'s>,
        variable: Term<'s>,
        config: &Config,
    ) -> Result<IntegrationDecision<Term<'s>>, ComputeError> {
        self.analyze_integral_with(
            input,
            variable,
            config,
            rules::calculus::analyze_elementary_integral,
        )
    }

    /// Replay evidence of elementary nonintegrability against the original
    /// problem and its configuration.
    ///
    /// # Errors
    /// Reports an invalid request, incompatible configuration or cancellation.
    pub fn check_integration_obstruction<'s>(
        &'s self,
        input: Term<'s>,
        variable: Term<'s>,
        config: &Config,
        certificate: &IntegrationCertificate,
    ) -> Result<bool, ComputeError> {
        let (_, _, valid) =
            self.with_integral_request(input, variable, config, |cx, input, variable| {
                certificate.check(cx, input, variable)
            })?;
        crate::cancellation::checkpoint().map_err(|_| ComputeError::Cancelled)?;
        Ok(valid)
    }

    /// Verifies a unified [`Judgment`] against the deduction context of `config`.
    ///
    /// # Errors
    /// Returns a structured [`ProofDiagnostic`] if any sub-proof fails verification.
    pub fn verify_judgment(
        &self,
        judgment: &Judgment,
        config: &Config,
    ) -> Result<(), ProofDiagnostic> {
        let _guard = config
            .cancel_token
            .as_ref()
            .map(|token| crate::cancellation::install(Arc::clone(token)));
        let default_ctx = crate::deduction::Context::default();
        let scoped = config.deduction_context();
        let ctx = scoped.as_deref().unwrap_or(&default_ctx);
        judgment.verify_with_graph(ctx, |leaf| self.replay_integral_judgment(leaf, config))
    }

    // Only the owning session can parse the concrete claim with its operator
    // vocabulary. A method tag alone does not establish a differential identity.
    fn replay_integral_judgment(
        &self,
        leaf: &Judgment,
        config: &Config,
    ) -> Result<(), ProofDiagnostic> {
        let diagnostic = || {
            let (goal, checker) = match &leaf.claim {
                | JudgmentClaim::DifferentialIdentity {
                    integrand,
                    variable,
                    primitive,
                    ..
                } => {
                    (
                        format!("D_{variable}({primitive}) = {integrand}"),
                        "TPK::DifferentialIdentity",
                    )
                },
                | JudgmentClaim::IntegrationObstruction {
                    integrand,
                    variable,
                    scope,
                } => {
                    (
                        format!("integral({integrand}, {variable}) in {scope:?}"),
                        "TPK::IntegrationObstruction",
                    )
                },
                | _ => (format!("integration judgment {}", leaf.id), "TPK::verify"),
            };
            ProofDiagnostic::new(goal).with_attempted(checker)
        };
        let failure = |error: ComputeError| {
            diagnostic()
                .with_budget_exhausted(matches!(error, ComputeError::Cancelled))
                .with_counterexample(error.to_string())
        };
        let request = |integrand: &str, variable: &str| {
            let input = self.parse(integrand).map_err(failure)?;
            let x = self.parse(variable).map_err(failure)?;
            if self.inner.borrow().graph.as_symbol(x.node).is_none() {
                return Err(
                    diagnostic().with_counterexample("integration variable is not a symbol")
                );
            }
            Ok((input, x))
        };
        crate::cancellation::checkpoint().map_err(|_| failure(ComputeError::Cancelled))?;
        match (&leaf.claim, &leaf.proof) {
            | (
                JudgmentClaim::DifferentialIdentity {
                    integrand,
                    variable,
                    primitive,
                    method,
                },
                ProofTerm::DifferentialIdentity { method: witness },
            ) => {
                if witness != method {
                    return Err(diagnostic().with_counterexample("claim and proof methods differ"));
                }
                let (input, x) = request(integrand, variable)?;
                let claimed = self.parse(primitive).map_err(failure)?;
                let result = self.analyze_integral(input, x, config).map_err(failure)?;
                crate::cancellation::checkpoint().map_err(|_| failure(ComputeError::Cancelled))?;
                match result {
                    | IntegrationDecision::Solved {
                        primitive: checked,
                        kind,
                    } if checked == claimed && kind == *method => Ok(()),
                    | IntegrationDecision::Solved { .. } => {
                        Err(diagnostic()
                            .with_counterexample("replayed primitive or method differs"))
                    },
                    | IntegrationDecision::Unknown {
                        reason: IntegrationUnknown::Cancelled,
                    } => Err(failure(ComputeError::Cancelled)),
                    | _ => {
                        Err(diagnostic()
                            .with_counterexample("no verified primitive for the stated integral"))
                    },
                }
            },
            | (
                JudgmentClaim::IntegrationObstruction {
                    integrand,
                    variable,
                    scope,
                },
                ProofTerm::IntegrationObstruction(certificate),
            ) => {
                if certificate.scope() != *scope {
                    return Err(
                        diagnostic().with_counterexample("claim and certificate scopes differ")
                    );
                }
                let (input, x) = request(integrand, variable)?;
                if self
                    .check_integration_obstruction(input, x, config, certificate)
                    .map_err(failure)?
                {
                    Ok(())
                } else {
                    Err(diagnostic()
                        .with_counterexample("obstruction failed on the stated integral"))
                }
            },
            | _ => Err(diagnostic().with_counterexample("integration claim/proof mismatch")),
        }
    }

    /// Analyzes an indefinite integral and returns a structured [`ProofDiagnostic`]
    /// summarizing the outcome, attempted strategies, and any obstruction or
    /// missing premise.
    ///
    /// # Errors
    /// Reports an invalid request, incompatible configuration or cancellation.
    pub fn diagnose_integral<'s>(
        &'s self,
        input: Term<'s>,
        variable: Term<'s>,
        config: &Config,
    ) -> Result<ProofDiagnostic, ComputeError> {
        let goal = format!("integral({input}, {variable})");
        let (_, _, decision) =
            self.with_integral_request(input, variable, config, rules::calculus::analyze_integral)?;
        Ok(decision.diagnostic(goal))
    }

    fn analyze_integral_with<'s>(
        &'s self,
        input: Term<'s>,
        variable: Term<'s>,
        config: &Config,
        analyze: fn(&mut crate::graph::Cx<'_>, NodeId, NodeId) -> IntegrationDecision,
    ) -> Result<IntegrationDecision<Term<'s>>, ComputeError> {
        let (mut graph, names, decision) =
            self.with_integral_request(input, variable, config, analyze)?;
        let mut inner = self.inner.borrow_mut();
        Ok(decision.map_terms(|node| {
            let node = graph.restore_scoped_binders(node, &names);
            self.term(inner.graph.import(&graph, node))
        }))
    }

    fn with_integral_request<'s, T>(
        &'s self,
        input: Term<'s>,
        variable: Term<'s>,
        config: &Config,
        analyze: impl FnOnce(&mut crate::graph::Cx<'_>, NodeId, NodeId) -> T,
    ) -> Result<(Graph, BinderRenames, T), ComputeError> {
        crate::cancellation::checkpoint().map_err(|_| ComputeError::Cancelled)?;
        let request = self.call("integral", &[input, variable])?;
        let config = config.clone().symbolic();
        config.check_deduction()?;
        let (template, mut job) = {
            let mut inner = self.inner.borrow_mut();
            let index = template_index(&mut inner, &config)?;
            let template = inner
                .templates
                .get(index)
                .cloned()
                .ok_or_else(|| ComputeError::UnknownOperator("integral".to_owned()))?;
            let (job, _) = prepare(&template, &inner.graph, request.node, &config, false, &[])?;
            (template, job)
        };
        let &[input, variable] = job.graph.children(job.root) else {
            return Err(ComputeError::UnknownOperator("integral".to_owned()));
        };
        let mut cx = crate::graph::Cx {
            graph: &mut job.graph,
            env: &job.env,
            engine: &template.engine,
        };
        let decision = analyze(&mut cx, input, variable);
        Ok((job.graph, job.binder_renames, decision))
    }

    /// Reduces `term` to the target phase of `config`.
    ///
    /// # Errors
    /// * [`ComputeError::ForeignTerm`] if `term` belongs to another session;
    /// * [`ComputeError::Rule`] if a rule set of `config` fails to install;
    /// * [`ComputeError::NotNumeric`] if a numeric target cannot be met;
    /// * [`ComputeError::Dimension`] if a dimension conflict occurs in strict mode;
    /// * [`ComputeError::Domain`] if an operator rejects inputs outside its domain;
    /// * [`ComputeError::Inconsistent`] if an unsound rule was detected.
    pub fn compute<'s>(
        &'s self,
        term: Term<'s>,
        config: &Config,
    ) -> Result<Answer<'s>, ComputeError> {
        self.compute_stored(term, config)
            .map(|stored| self.answer(stored))
    }

    /// Compute once and trace which proved premises justify the chosen form.
    /// Kernel results without a trace retain the complete scope.
    ///
    /// # Errors
    /// Reports the same failures as [`Self::compute`].
    pub fn compute_with_support<'s>(
        &'s self,
        term: Term<'s>,
        config: &Config,
    ) -> Result<ScopedAnswer<'s>, ComputeError> {
        let mut config = config.clone().symbolic();
        config.capture_support = true;
        let mut stored = self.compute_stored(term, &config)?;
        let support = stored.scope_support.take();
        Ok(ScopedAnswer {
            answer: self.answer(stored),
            support,
        })
    }

    fn compute_stored(
        &self,
        term: Term<'_>,
        config: &Config,
    ) -> Result<cache::StoredAnswer, ComputeError> {
        let _cancel_guard = config
            .cancel_token
            .as_ref()
            .map(|token| crate::cancellation::install(Arc::clone(token)));
        crate::cancellation::checkpoint().map_err(|_| ComputeError::Cancelled)?;
        term.check_owner(self)?;
        config.check_symbolic_scope()?;
        let mut guard = self.inner.borrow_mut();
        let inner = &mut *guard;
        let index = template_index(inner, config)?;
        let key = inner
            .cache
            .policy
            .answers
            .then(|| cache::fingerprint(config, true));
        if let Some(hit) = key
            .as_ref()
            .and_then(|key| inner.cache.answer(index, term.node, key))
        {
            return hit;
        }
        let Some(template) = inner.templates.get(index) else {
            return Err(ComputeError::UnknownOperator("engine".to_owned()));
        };
        let capture_lemmas = inner.cache.policy.lemmas && !config.capture_support;
        let context = capture_lemmas.then(|| cache::fingerprint(config, false));
        let seeds = context.as_ref().map_or_else(Vec::new, |context| {
            lemma_seeds(inner, index, term.node, context)
        });
        let (job, seeded) = prepare(
            template,
            &inner.graph,
            term.node,
            config,
            capture_lemmas,
            &seeds,
        )?;
        inner.cache.note_lemma_hits(seeded);
        let done = run_job(&template.engine, job, config);
        let stored = finish(inner, index, config, context.as_ref(), done);
        if let Some(key) = key {
            inner
                .cache
                .store_answer(index, term.node, key, stored.clone());
        }
        stored
    }

    /// Reduces every term of `terms` under the same `config`, running the
    /// searches in parallel.
    ///
    /// Workers copy each request into a private graph and run the engine.
    /// A bounded batch holds only a few private graphs per worker, and the
    /// session copies answers back into the store in input order. A failure
    /// in one request does not affect the others. The answer and opt-in
    /// lemma caches are sampled before the batch runs, so repeat misses are
    /// evaluated independently and only later calls reuse newly proved lemmas.
    ///
    /// # Errors
    /// One entry per term; see [`Session::compute`].
    pub fn compute_all<'s>(
        &'s self,
        terms: &[Term<'s>],
        config: &Config,
    ) -> Vec<Result<Answer<'s>, ComputeError>> {
        let _cancel_guard = config
            .cancel_token
            .as_ref()
            .map(|token| crate::cancellation::install(Arc::clone(token)));
        if let [term] = terms {
            return vec![self.compute(*term, config)];
        }
        if crate::cancellation::is_cancelled() {
            return terms.iter().map(|_| Err(ComputeError::Cancelled)).collect();
        }
        if terms.is_empty() {
            return Vec::new();
        }
        if let Err(error) = config.check_symbolic_scope() {
            return terms
                .iter()
                .map(|term| term.check_owner(self).and_then(|()| Err(error.clone())))
                .collect();
        }
        let mut guard = self.inner.borrow_mut();
        let inner = &mut *guard;
        let index = match template_index(inner, config) {
            | Ok(i) => i,
            | Err(e) => {
                return terms
                    .iter()
                    .map(|term| term.check_owner(self).and_then(|()| Err(e.clone())))
                    .collect();
            },
        };
        let key = inner
            .cache
            .policy
            .answers
            .then(|| cache::fingerprint(config, true));
        let mut slots: Vec<Option<Result<cache::StoredAnswer, ComputeError>>> = terms
            .iter()
            .map(|t| {
                if let Err(error) = t.check_owner(self) {
                    return Some(Err(error));
                }
                key.as_ref()
                    .and_then(|key| inner.cache.answer(index, t.node, key))
            })
            .collect();
        let capture_lemmas = inner.cache.policy.lemmas;
        let context = capture_lemmas.then(|| cache::fingerprint(config, false));
        let pending: Vec<_> = slots
            .iter()
            .zip(terms)
            .enumerate()
            .filter(|(_, (slot, _))| slot.is_none())
            .map(|(i, (_, term))| {
                let seeds = context.as_ref().map_or_else(Vec::new, |context| {
                    lemma_seeds(inner, index, term.node, context)
                });
                BatchRequest {
                    slot: i,
                    node: term.node,
                    seeds,
                }
            })
            .collect();
        let threads = if pending.len() >= 2 {
            crate::execution::cpu_threads()
        } else {
            1
        };
        let batch_size = if threads > 1 {
            threads.saturating_mul(2)
        } else {
            1
        };
        let cancellation = crate::cancellation::current();
        let backend = (batch_size > 1).then(crate::backend::worker_context);
        for batch in pending.chunks(batch_size) {
            let Some(template) = inner.templates.get(index) else {
                break;
            };
            let source = &inner.graph;
            let run = |request: &BatchRequest| {
                let _backend_scope = backend.as_ref().map(crate::backend::WorkerContext::enter);
                let _scope = crate::cancellation::install_optional(cancellation.clone());
                crate::cancellation::checkpoint().map_err(|_| ComputeError::Cancelled)?;
                let (job, seeded) = prepare(
                    template,
                    source,
                    request.node,
                    config,
                    capture_lemmas,
                    &request.seeds,
                )?;
                Ok((run_job(&template.engine, job, config), seeded))
            };
            let done: Vec<_> = if batch.len() >= 2 {
                batch.par_iter().map(run).collect()
            } else {
                batch.iter().map(run).collect()
            };
            for (request, result) in batch.iter().zip(done) {
                let stored = result.and_then(|(done, seeded)| {
                    inner.cache.note_lemma_hits(seeded);
                    finish(inner, index, config, context.as_ref(), done)
                });
                if let Some(key) = &key {
                    inner
                        .cache
                        .store_answer(index, request.node, key.clone(), stored.clone());
                }
                if let Some(slot) = slots.get_mut(request.slot) {
                    *slot = Some(stored);
                }
            }
        }
        slots
            .into_iter()
            .map(|slot| {
                slot.unwrap_or_else(|| Err(ComputeError::UnknownOperator("engine".to_owned())))
                    .map(|stored| self.answer(stored))
            })
            .collect()
    }

    /// The cache policy in effect.
    #[must_use]
    pub fn cache_policy(&self) -> CachePolicy {
        self.inner.borrow().cache.policy
    }

    /// Replaces the cache policy. Entries already stored stay valid (they
    /// are exact) unless the new policy disables their table, which drops
    /// them.
    pub fn set_cache_policy(
        &self,
        policy: CachePolicy,
    ) {
        let mut inner = self.inner.borrow_mut();
        let keep = inner.cache.policy.answers == policy.answers
            && inner.cache.policy.lemmas == policy.lemmas
            && policy.capacity >= inner.cache.policy.capacity;
        if !keep {
            inner.cache.invalidate();
        }
        inner.cache.policy = policy;
    }

    /// Counters of the compute cache.
    #[must_use]
    pub fn cache_stats(&self) -> CacheStats {
        self.inner.borrow().cache.stats()
    }

    /// Drops every cached answer and lemma.
    pub fn clear_cache(&self) {
        self.inner.borrow_mut().cache.invalidate();
    }

    /// An [`Answer`] borrowing this session for a stored answer.
    fn answer(
        &self,
        stored: cache::StoredAnswer,
    ) -> Answer<'_> {
        Answer {
            term: self.term(stored.node),
            value: stored.value,
            error: stored.error,
            reduced: stored.reduced,
            dimension: stored.dimension,
            diagnostics: stored.diagnostics,
            operator_diagnostics: stored.operator_diagnostics,
            report: stored.report,
        }
    }

    /// Shorthand for a symbolic [`Session::compute`] with the standard
    /// rules, returning only the term.
    ///
    /// # Errors
    /// See [`Session::compute`].
    pub fn simplify<'s>(
        &'s self,
        term: Term<'s>,
    ) -> Result<Term<'s>, ComputeError> {
        Ok(self.compute(term, &Config::new())?.term)
    }
}

struct BatchRequest {
    slot: usize,
    node: NodeId,
    seeds: Vec<(NodeId, NodeId)>,
}

/// A request copied into its private graph, ready to run.
struct Job {
    graph: Graph,
    root: NodeId,
    binder_renames: BinderRenames,
    env: Env,
    dim_errors: Vec<crate::graph::DimError>,
    /// Record closed forms of heavy sub-requests after the run.
    capture_lemmas: bool,
}

enum NumericResult {
    Scalar(crate::graph::Ball),
    List(Vec<Self>),
}

fn is_ode_or_pde_solver(
    graph: &Graph,
    node: NodeId,
) -> bool {
    let name = graph.ops().get(graph.op(node)).name.as_ref();
    name == "dsolve"
        || name.starts_with("dsolve_")
        || name.starts_with("ode_")
        || name.starts_with("pde_")
}

fn is_opaque_apply_chain(
    graph: &Graph,
    node: NodeId,
    depth: u8,
) -> bool {
    if graph.op(node) == core::APPLY {
        return true;
    }
    if depth == 0
        || !graph
            .ops()
            .get(graph.op(node))
            .flags
            .has(crate::graph::OpFlags::OPAQUE_ON_APPLY)
    {
        return false;
    }
    graph
        .children(node)
        .first()
        .is_some_and(|&child| is_opaque_apply_chain(graph, child, depth - 1))
}

fn collect_opaque_apply_nodes(
    graph: &Graph,
    root: NodeId,
) -> std::collections::HashSet<NodeId> {
    let mut allowed = std::collections::HashSet::new();
    let mut seen = std::collections::HashSet::new();
    let mut stack = vec![(root, false)];
    while let Some((node, under_opaque)) = stack.pop() {
        if !seen.insert((node, under_opaque)) {
            continue;
        }
        let op = graph.op(node);
        if op == core::APPLY {
            if under_opaque {
                allowed.insert(node);
            }
            continue;
        }
        let opaque = graph
            .ops()
            .get(op)
            .flags
            .has(crate::graph::OpFlags::OPAQUE_ON_APPLY);
        let children = graph.children(node);
        for (idx, &child) in children.iter().enumerate() {
            let child_under_opaque = under_opaque || (opaque && idx == 0);
            stack.push((child, child_under_opaque));
        }
    }
    allowed
}

// A return type such as Option<Handle> still requires the value ABI:
// the term graph cannot represent the successful case. Keep this in sync
// with _requires_native_value in bindings/tools/generate.py.
fn contains_native_handle(ty: &crate::kernel::TypeExpr) -> bool {
    use crate::kernel::TypeExpr;
    match ty {
        | TypeExpr::Opaque(tag) => tag.starts_with("rssn/native/"),
        | TypeExpr::Dim(inner, _)
        | TypeExpr::Tensor { elem: inner, .. }
        | TypeExpr::Sparse { elem: inner, .. } => contains_native_handle(inner),
        | TypeExpr::Record(fields) => {
            fields
                .iter()
                .any(|(_, field)| contains_native_handle(field))
        },
        | TypeExpr::Variant(variants) => {
            variants
                .iter()
                .any(|(_, fields)| fields.iter().any(contains_native_handle))
        },
        | TypeExpr::Function(params, ret) => {
            contains_native_handle(ret) || params.iter().any(contains_native_handle)
        },
        | TypeExpr::Table(row) => {
            row.columns
                .iter()
                .any(|(_, field)| contains_native_handle(field))
        },
        | _ => false,
    }
}

fn reduction_status(
    graph: &Graph,
    root: NodeId,
    best: NodeId,
) -> Result<bool, crate::kernel::diag::Diag> {
    let allow_eq_lhs_apply = is_ode_or_pde_solver(graph, root);
    let allowed_applies = collect_opaque_apply_nodes(graph, root);
    let mut seen = std::collections::HashSet::new();
    let mut stack = vec![best];
    let mut infinity = graph.ops().lookup("oo");
    while let Some(node) = stack.pop() {
        if !seen.insert(node) {
            continue;
        }
        let op = graph.op(node);
        // Only walk the extracted DAG a second time when it actually
        // contains infinity. Avoid indexing all speculative graph nodes.
        if infinity == Some(op) {
            infinity = None;
            if let Some(finding) = indeterminate::finding(graph, best, op) {
                return Err(finding);
            }
        }
        // A dynamic request for a native handle has no term representation.
        // Leave symbolic construction available, but never certify the
        // unanswered request as a closed form, including inside containers.
        let descriptor = graph.ops().get(op);
        if descriptor.eval_dyn.is_some()
            && !descriptor.overloads.is_empty()
            && descriptor.overloads.iter().all(|sig| {
                contains_native_handle(&sig.ret)
                    || sig.params.iter().any(contains_native_handle)
                    || sig
                        .variadic
                        .as_ref()
                        .is_some_and(|tail| contains_native_handle(&tail.elem))
            })
        {
            return Ok(false);
        }
        // A pinned form is extracted verbatim. Check its actual children
        // too, since the extractor does not apply the closed-form cost to
        // them. Preserve the formal-derivative exception for opaque calls.
        if graph.ops().get(op).flags.has(crate::graph::OpFlags::HEAVY)
            && crate::graph::CostModel::cost(&ClosedForm, graph, node).is_none()
        {
            return Ok(false);
        }
        if op == core::APPLY {
            if allowed_applies.contains(&node) {
                continue;
            }
            return Ok(false);
        }
        let children = graph.children(node);
        let skip_first = (graph
            .ops()
            .get(op)
            .flags
            .has(crate::graph::OpFlags::OPAQUE_ON_APPLY)
            && children
                .first()
                .is_some_and(|&child| is_opaque_apply_chain(graph, child, 8)))
            || (allow_eq_lhs_apply
                && op == core::EQ
                && children
                    .first()
                    .is_some_and(|&child| graph.op(child) == core::APPLY));
        for (idx, &child) in children.iter().enumerate() {
            if !(skip_first && idx == 0) {
                stack.push(child);
            }
        }
    }
    Ok(true)
}

fn eval_numeric_list(
    graph: &Graph,
    node: NodeId,
    env: &Env,
) -> Option<NumericResult> {
    if graph.op(node) != core::LIST {
        return None;
    }
    let mut items = Vec::with_capacity(graph.children(node).len());
    for &child in graph.children(node) {
        if let Some(ball) = graph
            .eval(child, env)
            .map(crate::graph::Ball::exact)
            .or_else(|| graph.approx(graph.find(child)))
        {
            items.push(NumericResult::Scalar(ball));
        } else if graph.op(child) == core::LIST {
            items.push(eval_numeric_list(graph, child, env)?);
        } else {
            return None;
        }
    }
    Some(NumericResult::List(items))
}

fn store_numeric_result(
    store: &mut Graph,
    result: &NumericResult,
) -> NodeId {
    match result {
        | NumericResult::Scalar(ball) => store.float(ball.mid),
        | NumericResult::List(items) => {
            let children: Vec<NodeId> = items
                .iter()
                .map(|item| store_numeric_result(store, item))
                .collect();
            store.node(core::LIST, &children)
        },
    }
}

/// A request after the search: the answer is chosen but not yet copied back
/// into the store.
struct Done {
    graph: Graph,
    report: Report,
    failure: Option<ComputeError>,
    best: NodeId,
    reduced: bool,
    numeric: Option<NumericResult>,
    dimension: Option<crate::graph::Dimension>,
    diagnostics: Vec<crate::graph::DimError>,
    operator_diagnostics: Vec<crate::kernel::diag::Diag>,
    scope_support: Option<crate::graph::EqualitySupport>,
    /// `(heavy, closed)` pairs of the private graph, for the lemma cache.
    lemmas: Vec<(NodeId, NodeId)>,
}

/// Most heavy sub-requests one run records as lemmas.
const LEMMAS_PER_RUN: usize = 64;
/// Most nodes walked looking for heavy sub-requests.
const LEMMA_WALK: usize = 4096;

fn first_domain_error(
    graph: &Graph,
    root: NodeId,
    select_under: Option<&Env>,
) -> Option<String> {
    let mut seen = std::collections::HashSet::new();
    let mut stack = vec![root];
    while let Some(node) = stack.pop() {
        if seen.len() >= LEMMA_WALK || !seen.insert(node) {
            continue;
        }
        if let Some(message) = graph.class_domain_error(node) {
            return Some(message.to_owned());
        }
        let flags = graph.ops().get(graph.op(node)).flags;
        let children = graph.children(node);
        if let Some(env) = select_under
            && flags.has(crate::graph::op::OpFlags::DEFER_BRANCHES)
        {
            if env.numeric
                && let Some(arm) = graph.numeric_branch(node, env)
            {
                stack.push(arm);
            }
            stack.extend(children.first().copied());
        } else {
            stack.extend(children.iter().rev().copied());
        }
    }
    None
}

/// The heavy operator nodes of the concrete term `root`, in discovery order.
fn heavy_subterms(
    graph: &Graph,
    root: NodeId,
    select_under: Option<&Env>,
) -> Vec<NodeId> {
    let mut seen = std::collections::HashSet::new();
    let mut stack = vec![root];
    let mut heavy = Vec::new();
    while let Some(node) = stack.pop() {
        if seen.len() >= LEMMA_WALK || !seen.insert(node) {
            continue;
        }
        let flags = graph.ops().get(graph.op(node)).flags;
        if flags.has(crate::graph::op::OpFlags::HEAVY) {
            heavy.push(node);
        }
        let children = graph.children(node);
        if let Some(env) = select_under
            && flags.has(crate::graph::op::OpFlags::DEFER_BRANCHES)
        {
            if env.numeric
                && let Some(arm) = graph.numeric_branch(node, env)
            {
                stack.push(arm);
            }
            stack.extend(children.first().copied());
        } else {
            stack.extend(children.iter().rev().copied());
        }
    }
    heavy
}

const _: fn() = || {
    const fn send<T: Send>() {}
    const fn sync<T: Sync>() {}
    send::<Job>();
    send::<Done>();
    sync::<Engine>();
    sync::<Config>();
    sync::<Template>();
};

/// Index of the template for `config`'s rule sets, installing it on first use.
fn template_index(
    inner: &mut Inner,
    config: &Config,
) -> Result<usize, ComputeError> {
    match inner.templates.iter().position(|template| {
        let sets = &template.rule_sets;
        Arc::ptr_eq(sets, &config.sets)
            || (sets.len() == config.sets.len()
                && sets
                    .iter()
                    .zip(config.sets.iter())
                    .all(|(left, right)| left.same_recipe(right)))
    }) {
        | Some(i) => Ok(i),
        | None => {
            // A template built for another set of rule sets describes the
            // units the session already knows, not only the built-in ones.
            let units = inner
                .templates
                .first()
                .map_or_else(SessionUnits::default, |t| {
                    SessionUnits::from_manifest(t.engine.manifest())
                });
            inner.templates.push(Arc::new(Template::with_units(
                Arc::clone(&config.sets),
                &inner.plugins,
                units,
            )?));
            Ok(inner.templates.len().saturating_sub(1))
        },
    }
}

/// Takes a snapshot of the lemma matches for one request.
fn lemma_seeds(
    inner: &Inner,
    index: usize,
    node: NodeId,
    context: &cache::Fingerprint,
) -> Vec<(NodeId, NodeId)> {
    heavy_subterms(&inner.graph, node, None)
        .into_iter()
        .filter_map(|heavy| {
            inner
                .cache
                .lemma(index, context, heavy)
                .map(|closed| (heavy, closed))
        })
        .collect()
}

/// Copies the request into a private clone of the template.
fn prepare(
    template: &Template,
    source: &Graph,
    node: NodeId,
    config: &Config,
    capture_lemmas: bool,
    seeds: &[(NodeId, NodeId)],
) -> Result<(Job, usize), ComputeError> {
    let mut graph = template.graph.clone();
    let deduction = config.deduction_context();
    if let Some(context) = &deduction {
        graph.set_deduction_context(Arc::clone(context));
    }
    for name in &config.base_dimensions {
        graph.define_base_dimension(name);
    }
    let imported = graph.import(source, node);
    let mut env = match config.target {
        | Target::Symbolic => Env::symbolic(),
        | Target::Numeric { tolerance } => Env::numeric(tolerance),
    };
    for (name, value) in &config.bindings {
        env.bind(graph.interner_mut().symbol(name), *value);
    }
    let mut dim_errors = Vec::new();
    for (name, text) in &config.dimension_assumptions {
        let symbol = graph.interner_mut().symbol(name);
        if let Err(error) = graph.assume_dimension(symbol, text) {
            dim_errors.push(error);
        }
    }
    // Structured assumptions come last so that they win over text.
    for (name, dim) in &config.dimension_terms {
        let symbol = graph.interner_mut().symbol(name);
        let term = graph.with_dim_arena_mut(|arena| dim.to_term(arena));
        match term {
            | Ok(term) => graph.assume_dimension_value(symbol, term),
            | Err(error) => dim_errors.push(error),
        }
    }
    let (root, binder_renames) = graph.isolate_scoped_binders(imported);
    graph.retain_proof_source(root);
    let restricted = graph.restrict_point_facts(root);
    let restricted_numeric = config.prepare_numeric_scope(&mut graph, root, &env)?;
    if config.capture_support {
        graph.begin_proof_trace();
    }
    // Lemma keys refer to terms and premises in the source graph. A request
    // whose local names or available premises differ needs its own search.
    let reuse_lemmas = root == imported
        && binder_renames.is_empty()
        && !restricted
        && !restricted_numeric
        && !graph.searches_certified_equalities()
        && (deduction.is_none() || graph.deduction_context().is_some());
    let seeds = if reuse_lemmas { seeds } else { &[] };
    let capture_lemmas = capture_lemmas && reuse_lemmas;
    // Lemmas: identities proven by earlier runs in the same context.
    let mut seeded = 0_usize;
    for &(heavy, closed) in seeds {
        let a = graph.import(source, heavy);
        let b = graph.import(source, closed);
        if graph.union(a, b) {
            seeded = seeded.saturating_add(1);
        }
    }
    if seeded > 0 {
        graph.rebuild();
    }
    Ok((
        Job {
            graph,
            root,
            binder_renames,
            env,
            dim_errors,
            capture_lemmas,
        },
        seeded,
    ))
}

/// Runs the engine on the private graph and chooses the answer in it.
fn run_job(
    engine: &Engine,
    job: Job,
    config: &Config,
) -> Done {
    let Job {
        mut graph,
        root,
        binder_renames,
        env,
        dim_errors,
        capture_lemmas,
    } = job;
    let mut lemmas = Vec::new();
    let roots = [root];
    let (report, mut operator_diagnostics) = crate::kernel::diag::capture_all(|| {
        match config.target {
            | Target::Symbolic => engine.run(&mut graph, &roots, &env, &Saturate, &config.budget),
            | Target::Numeric { .. } => {
                engine.run(&mut graph, &roots, &env, &Evaluated, &config.budget)
            },
        }
    });
    // Forward findings to an explicit enclosing collector as before. A
    // public answer, in contrast, must not inherit speculative failures
    // from unrelated kernels used while simplifying subexpressions.
    if crate::kernel::diag::active() {
        for finding in &operator_diagnostics {
            crate::kernel::diag::report(finding.clone());
        }
    }
    if report.stop == crate::graph::Stop::Cancelled || crate::cancellation::is_cancelled() {
        return Done {
            graph,
            report,
            failure: Some(ComputeError::Cancelled),
            best: root,
            reduced: false,
            numeric: None,
            dimension: None,
            diagnostics: dim_errors,
            operator_diagnostics: Vec::new(),
            scope_support: None,
            lemmas: Vec::new(),
        };
    }
    let mut failure = graph
        .conflicts()
        .first()
        .map(|(a, b)| ComputeError::Inconsistent(format!("{a} = {b}")));
    let witness = matches!(config.target, Target::Numeric { .. })
        .then(|| graph.approx(graph.find(root)))
        .flatten();
    let (best, reduced, indeterminate) = if failure.is_some() {
        (root, false, None)
    } else {
        let extractor = Extractor::new(&graph, &roots, &ClosedForm);
        if capture_lemmas {
            for heavy in heavy_subterms(&graph, root, None) {
                if lemmas.len() >= LEMMAS_PER_RUN {
                    break;
                }
                if extractor.cost(&graph, heavy).is_some()
                    && let Some(closed) = extractor.build(&mut graph, heavy)
                {
                    lemmas.push((heavy, closed));
                }
            }
        }
        let closed = extractor.build(&mut graph, root);
        let best = match closed {
            | Some(node) => node,
            | None => {
                Extractor::new(&graph, &roots, &SizeCost)
                    .build(&mut graph, root)
                    .unwrap_or(root)
            },
        };
        match reduction_status(&graph, root, best) {
            | Ok(complete) => (best, closed.is_some() && complete, None),
            | Err(finding) => (best, false, Some(finding)),
        }
    };
    // A real-domain solve may return a fully reduced but restricted list.
    // Other declines cease to matter once a later rewrite succeeds.
    let requested = graph.ops().get(graph.op(root)).name.as_ref();
    let mut seen_findings = std::collections::HashSet::new();
    operator_diagnostics.retain(|d| {
        d.op == requested
            && (!reduced
                || (requested == "solve" && d.kind == crate::kernel::diag::DiagKind::Domain))
            && seen_findings.insert(d.clone())
    });
    if let Some(finding) = indeterminate {
        // Floating-point pow may assign 1 to an indeterminate power.
        // Do not admit it as a numeric witness for this request.
        if matches!(config.target, Target::Numeric { .. }) {
            failure = Some(ComputeError::Domain(finding.message.clone()));
        }
        operator_diagnostics.push(finding);
    }
    let mut diagnostics = dim_errors;
    let dimension = if config.dimension_mode == crate::graph::DimensionMode::Off {
        None
    } else {
        let answer = graph.dimension(best);
        let input = if best == root {
            None
        } else if graph.same(best, root) && answer.errors.is_empty() {
            // Inference works on whole classes: the request's class is the
            // answer's, so a second run derives the same dimension from the
            // same members and, like the first, finds nothing to report.
            // (With findings, the second run is kept: their text may name
            // fresh dimension variables, which the deduplication below sees.)
            Some(crate::graph::DimOutcome {
                dimension: answer.dimension.clone(),
                errors: Vec::new(),
            })
        } else {
            Some(graph.dimension(root))
        };
        // A structured request (a decomposition, a predicate, a container)
        // is typed `NonMetric` by its own rule. Its *expanded* literal then
        // holds parts with different dimensions on purpose: `lu` returns a
        // dimensionless permutation and `L` next to a dimensionful `U`.
        // Differences between those parts are not a mixed scalar list, so
        // the structural note is suppressed for such a request.
        let structured = input
            .as_ref()
            .is_some_and(|outcome| outcome.dimension.non_metric)
            || (answer.dimension.non_metric
                && matches!(
                    graph.dim_rule(graph.op(root)),
                    Some(crate::graph::DimRule::Container)
                ));
        let mut findings = answer.errors;
        if let Some(input) = &input {
            findings.extend(input.errors.iter().cloned());
        }
        if structured {
            findings.retain(|error| !matches!(error, crate::graph::DimError::MixedList { .. }));
        }
        diagnostics.extend(findings);
        let mut seen = std::collections::HashSet::new();
        diagnostics.retain(|error| seen.insert(error.to_string()));
        if failure.is_none()
            && config.dimension_mode == crate::graph::DimensionMode::Strict
            && !config.bypass_dimensions
            && let Some(error) = diagnostics.iter().find(|error| error.is_blocking())
        {
            failure = Some(ComputeError::Dimension(error.clone()));
        }
        Some(answer.dimension)
    };
    if failure.is_none()
        && graph.has_domain_errors()
        && let Some(message) = first_domain_error(&graph, best, Some(&env))
    {
        failure = Some(ComputeError::Domain(message));
    }
    let numeric = if failure.is_none() && matches!(config.target, Target::Numeric { .. }) {
        // Prefer evaluating the chosen term; fall back to the kernel witness.
        graph
            .eval(best, &env)
            .map(crate::graph::Ball::exact)
            .or(witness)
            .map(NumericResult::Scalar)
            .or_else(|| {
                if graph.op(best) == core::LIST {
                    eval_numeric_list(&graph, best, &env)
                } else {
                    None
                }
            })
    } else {
        None
    };
    let scope_support = graph.proof_support(root, best);
    let best = graph.restore_scoped_binders(best, &binder_renames);
    Done {
        graph,
        report,
        failure,
        best,
        reduced,
        numeric,
        dimension,
        diagnostics,
        operator_diagnostics,
        scope_support,
        lemmas,
    }
}

/// Copies the chosen answer (and the lemmas of the run) back into the store.
fn finish(
    inner: &mut Inner,
    index: usize,
    config: &Config,
    context: Option<&cache::Fingerprint>,
    done: Done,
) -> Result<cache::StoredAnswer, ComputeError> {
    crate::cancellation::checkpoint().map_err(|_| ComputeError::Cancelled)?;
    let store = &mut inner.graph;
    if let Some(context) = context {
        for &(heavy, closed) in &done.lemmas {
            let heavy = store.import(&done.graph, heavy);
            let closed = store.import(&done.graph, closed);
            inner.cache.store_lemma(index, context, heavy, closed);
        }
    }
    let Done {
        graph,
        report,
        failure,
        best,
        reduced,
        numeric,
        dimension,
        diagnostics,
        operator_diagnostics,
        scope_support,
        lemmas: _,
    } = done;
    if let Some(error) = failure {
        return Err(error);
    }
    match config.target {
        | Target::Symbolic => {
            let exact = graph.as_number(best).map(Number::to_f64);
            let node = store.import(&graph, best);
            Ok(cache::StoredAnswer {
                node,
                value: exact,
                error: exact.map(|_| 0.0),
                reduced,
                dimension,
                diagnostics,
                operator_diagnostics,
                scope_support,
                report,
            })
        },
        | Target::Numeric { .. } => {
            let Some(result) = numeric else {
                return Err(ComputeError::NotNumeric(graph.display(best)));
            };
            let node = store_numeric_result(store, &result);
            let (value, error) = match result {
                | NumericResult::Scalar(ball) => (Some(ball.mid), Some(ball.rad)),
                | NumericResult::List(_) => (None, None),
            };
            Ok(cache::StoredAnswer {
                node,
                value,
                error,
                reduced,
                dimension,
                diagnostics,
                operator_diagnostics,
                scope_support,
                report,
            })
        },
    }
}

impl Template {
    fn new(sets: Arc<Vec<RuleSet>>) -> Result<Self, RuleError> {
        Self::with_units(sets, &[], SessionUnits::default())
    }

    /// Builds a template whose engine describes `units` rather than the
    /// process-wide table.
    pub(super) fn with_units(
        sets: Arc<Vec<RuleSet>>,
        plugins: &[Arc<dyn crate::kernel::plugin::Plugin>],
        units: SessionUnits,
    ) -> Result<Self, RuleError> {
        let mut graph = Graph::new();
        let mut engine = Engine::install_rules(&mut graph, &sets)?;
        let mut units = units;
        for plugin in plugins {
            let manifest = plugin.manifest();
            {
                // The registry writes a plugin's units into this session's
                // registry, not into the table every process shares, so the
                // manifest built below describes them here and nowhere else.
                let mut registry = crate::kernel::plugin::Registry::with_units(
                    &mut graph,
                    engine.program_mut(),
                    &manifest.name,
                    &mut units,
                );
                plugin.register(&mut registry).map_err(|error| {
                    RuleError::Invalid {
                        rule: manifest.name.clone(),
                        reason: leak_reason(&error.to_string()),
                    }
                })?;
            }
            engine.add_plugin(manifest);
        }
        // The session's registry must be in place before the manifest that
        // describes it is built.
        engine.set_unit_registry(units);
        engine.refresh_manifest(&graph);
        Ok(Self {
            rule_sets: sets,
            graph,
            engine,
        })
    }
}

/// A `'static` message for [`RuleError::Invalid`], which stores a static
/// string. The message is interned once per distinct text.
fn leak_reason(message: &str) -> &'static str {
    use std::collections::HashSet;
    use std::sync::Mutex;
    use std::sync::OnceLock;
    static SEEN: OnceLock<Mutex<HashSet<&'static str>>> = OnceLock::new();
    let seen = SEEN.get_or_init(|| Mutex::new(HashSet::new()));
    if let Ok(mut set) = seen.lock() {
        if let Some(existing) = set.get(message) {
            return existing;
        }
        let leaked: &'static str = Box::leak(message.to_owned().into_boxed_str());
        set.insert(leaked);
        return leaked;
    }
    "plugin registration failed"
}

/// Hands out session ids.
fn next_session_id() -> crate::kernel::value::SessionId {
    use std::sync::atomic::AtomicU64;
    use std::sync::atomic::Ordering;
    static NEXT: AtomicU64 = AtomicU64::new(1);
    crate::kernel::value::SessionId(NEXT.fetch_add(1, Ordering::Relaxed))
}

#[cold]
fn broken_builtin(error: &RuleError) -> ! {
    panic!("rssn: built-in rule sets failed to install: {error}")
}

impl<'s> Term<'s> {
    /// The session this term belongs to.
    #[must_use]
    pub const fn session(self) -> &'s Session {
        self.session
    }

    /// The literal number this term is, if it is one.
    #[must_use]
    pub fn as_number(self) -> Option<Number> {
        self.session
            .inner
            .borrow()
            .graph
            .as_number(self.node)
            .cloned()
    }

    /// The inferred dimension of the term in this session's graph (without
    /// the assumptions of a particular [`Config`]; use
    /// [`Answer::dimension`] for a configured computation).
    #[must_use]
    pub fn dimension(self) -> crate::graph::Dimension {
        self.session
            .inner
            .borrow()
            .graph
            .dimension(self.node)
            .dimension
    }

    /// The inferred dimension together with the conflicts found.
    #[must_use]
    pub fn dimension_report(self) -> crate::graph::DimOutcome {
        self.session.inner.borrow().graph.dimension(self.node)
    }

    /// A stable handle for this term within its session, for language
    /// bindings that cannot hold a borrowed [`Term`]; turn it back into a
    /// term with [`Session::term_by_id`].
    #[must_use]
    pub const fn id(self) -> u32 {
        self.node.raw()
    }

    /// The term as a dense numeric array: a literal number is a scalar
    /// (empty shape), a `list` of numbers a vector, a list of equally long
    /// lists a matrix, and so on. `None` when an entry is not a number or
    /// the nesting is ragged. Data is row-major.
    #[must_use]
    pub fn as_tensor(self) -> Option<(Vec<usize>, Vec<f64>)> {
        fn walk(
            graph: &Graph,
            node: NodeId,
            depth: usize,
            shape: &mut Vec<usize>,
            data: &mut Vec<f64>,
        ) -> Option<()> {
            if let Some(n) = graph.as_number(node) {
                return (depth == shape.len()).then(|| data.push(n.to_f64()));
            }
            if graph.op(node) != core::LIST {
                return None;
            }
            let items = graph.children(node);
            match shape.get(depth) {
                | Some(&len) if len != items.len() => return None,
                | Some(_) => {},
                | None if depth == shape.len() && data.is_empty() => shape.push(items.len()),
                | None => return None,
            }
            for &item in items {
                walk(graph, item, depth.saturating_add(1), shape, data)?;
            }
            Some(())
        }
        let inner = self.session.inner.borrow();
        let mut shape = Vec::new();
        let mut data = Vec::new();
        walk(&inner.graph, self.node, 0, &mut shape, &mut data)?;
        Some((shape, data))
    }

    pub(crate) fn literal_bytes(self) -> Option<Vec<u8>> {
        let inner = self.session.inner.borrow();
        let crate::graph::Payload::Blob(blob) = inner.graph.payload(self.node)? else {
            return None;
        };
        blob.downcast_ref::<Vec<u8>>().cloned()
    }

    /// The term as a float if it is a literal number.
    #[must_use]
    pub fn as_f64(self) -> Option<f64> {
        self.as_number().map(|n| n.to_f64())
    }

    /// The term as LaTeX math (see [`crate::io::latex::to_latex`]).
    #[must_use]
    pub fn to_latex(self) -> String {
        crate::io::latex::to_latex(&self.session.inner.borrow().graph, self.node)
    }

    /// The term as Typst math (see [`crate::io::typst::to_typst`]).
    #[must_use]
    pub fn to_typst(self) -> String {
        crate::io::typst::to_typst(&self.session.inner.borrow().graph, self.node)
    }

    /// The term as a multi-line Unicode drawing (see
    /// [`crate::io::pretty::to_pretty`]).
    #[must_use]
    pub fn to_pretty(self) -> String {
        crate::io::pretty::to_pretty(&self.session.inner.borrow().graph, self.node)
    }

    /// Evaluates the term numerically under the given bindings, without
    /// running any rules.
    #[must_use]
    pub fn eval(
        self,
        bindings: &[(&str, f64)],
    ) -> Option<f64> {
        let mut inner = self.session.inner.borrow_mut();
        let mut env = Env::numeric(0.0);
        for (name, value) in bindings {
            env.bind(inner.graph.interner_mut().symbol(name), *value);
        }
        inner.graph.eval(self.node, &env)
    }

    /// Returns the names of unregistered operator heads (uninterpreted `apply(sym, ...)` calls)
    /// present in this term, in traversal order without duplicates.
    #[must_use]
    pub fn unknown_operators(&self) -> Vec<String> {
        let inner = self.session.inner.borrow();
        let graph = &inner.graph;
        let mut out = Vec::new();
        let mut seen_names = std::collections::HashSet::new();
        let mut seen_nodes = std::collections::HashSet::new();
        let mut stack = vec![self.node];
        while let Some(node) = stack.pop() {
            if !seen_nodes.insert(node) {
                continue;
            }
            let children = graph.children(node);
            if graph.op(node) == crate::graph::op::core::APPLY
                && let Some(&head) = children.first()
                && graph.op(head) == crate::graph::op::core::SYM
                && let Some(sym) = graph.as_symbol(head)
            {
                let name = graph.interner().symbol_name(sym);
                if seen_names.insert(name.to_owned()) {
                    out.push(name.to_owned());
                }
            }
            stack.extend(children.iter().copied().rev());
        }
        out
    }

    /// Evaluates the term numerically at complex bindings, without running rules.
    #[must_use]
    pub fn eval_complex(
        self,
        bindings: &[(&str, num_complex::Complex64)],
    ) -> Option<num_complex::Complex64> {
        let mut inner = self.session.inner.borrow_mut();
        let mut map = std::collections::HashMap::with_capacity(bindings.len());
        for (name, value) in bindings {
            let sym = inner.graph.interner_mut().symbol(name);
            map.insert(sym, *value);
        }
        inner.graph.eval_complex(self.node, &map)
    }

    /// Interprets an exact predicate at finite binary64 bindings without
    /// rounding intermediate expressions. An undecided condition is `None`.
    #[must_use]
    pub fn eval_exact_predicate(
        self,
        bindings: &[(&str, f64)],
    ) -> Option<bool> {
        let inner = self.session.inner.borrow();
        inner.graph.exact_condition(self.node, &|name| {
            bindings
                .iter()
                .rev()
                .find_map(|&(symbol, value)| (symbol == name).then_some(value))
        })
    }

    /// Compiles the term to a function of the named symbols, in order,
    /// with the [current](crate::backend::current) backend (the reference
    /// [`Interpreter`](crate::backend::Interpreter) unless another one was
    /// selected).
    ///
    /// # Errors
    /// See [`BackendError`](crate::backend::BackendError).
    pub fn compile(
        self,
        inputs: &[&str],
    ) -> Result<Box<dyn crate::backend::Compiled>, crate::backend::BackendError> {
        self.compile_with(&*crate::backend::current(), inputs)
    }

    /// Compiles the term with a specific backend.
    ///
    /// # Errors
    /// See [`BackendError`](crate::backend::BackendError).
    pub fn compile_with(
        self,
        backend: &dyn crate::backend::Backend,
        inputs: &[&str],
    ) -> Result<Box<dyn crate::backend::Compiled>, crate::backend::BackendError> {
        let mut inner = self.session.inner.borrow_mut();
        let symbols: Vec<_> = inputs
            .iter()
            .map(|name| inner.graph.interner_mut().symbol(name))
            .collect();
        backend.compile(&inner.graph, self.node, &symbols)
    }

    /// The term lowered to the [tape IR](crate::backend::tape) as a function
    /// of the named symbols, in order, and optimised: the common input of
    /// the compiling backends (`backend::jit`, `backend::lir`, devices).
    ///
    /// # Errors
    /// See [`BackendError`](crate::backend::BackendError).
    pub fn tape(
        self,
        inputs: &[&str],
    ) -> Result<crate::backend::tape::Tape, crate::backend::BackendError> {
        let mut inner = self.session.inner.borrow_mut();
        let symbols: Vec<_> = inputs
            .iter()
            .map(|name| inner.graph.interner_mut().symbol(name))
            .collect();
        crate::backend::tape::lower(&inner.graph, &[self.node], &symbols, &[]).map(|t| t.optimise())
    }

    /// Applies a unary operator that the standard rule sets register.
    fn apply(
        self,
        op: &str,
        rest: &[Self],
    ) -> Self {
        let mut args = Vec::with_capacity(rest.len().saturating_add(1));
        args.push(self);
        args.extend_from_slice(rest);
        match self.session.call(op, &args) {
            | Ok(term) => term,
            | Err(e) => missing_operator(&e),
        }
    }

    fn binary(
        self,
        op: crate::graph::OpId,
        other: Self,
    ) -> Self {
        assert!(
            other.belongs_to(self.session),
            "terms belong to different sessions"
        );
        let node = self
            .session
            .inner
            .borrow_mut()
            .graph
            .node(op, &[self.node, other.node]);
        self.session.term(node)
    }

    /// `self ^ exponent`.
    ///
    /// # Panics
    /// Panics if the exponent is a term from a different session.
    #[must_use]
    pub fn pow(
        self,
        exponent: impl IntoTerm<'s>,
    ) -> Self {
        self.binary(core::POW, exponent.into_term(self.session))
    }

    fn belongs_to(
        self,
        session: &Session,
    ) -> bool {
        std::ptr::eq(self.session, session)
    }

    fn check_owner(
        self,
        session: &Session,
    ) -> Result<(), ComputeError> {
        if self.belongs_to(session) {
            Ok(())
        } else {
            Err(ComputeError::ForeignTerm {
                expected: self.session.id,
                got: session.id,
            })
        }
    }
}

#[cold]
fn missing_operator(error: &ComputeError) -> ! {
    if matches!(error, ComputeError::ForeignTerm { .. }) {
        panic!("rssn: {error}");
    }
    panic!("rssn: {error}; the session was created without the rule set that defines it")
}

impl PartialEq for Term<'_> {
    /// Structural identity: the same term of the same session.
    fn eq(
        &self,
        other: &Self,
    ) -> bool {
        std::ptr::eq(self.session, other.session) && self.node == other.node
    }
}

impl Eq for Term<'_> {}

impl fmt::Display for Term<'_> {
    fn fmt(
        &self,
        f: &mut fmt::Formatter<'_>,
    ) -> fmt::Result {
        f.write_str(&self.session.inner.borrow().graph.display(self.node))
    }
}

impl fmt::Debug for Term<'_> {
    fn fmt(
        &self,
        f: &mut fmt::Formatter<'_>,
    ) -> fmt::Result {
        write!(f, "Term({self})")
    }
}

/// Values that can stand where a [`Term`] is expected: terms themselves,
/// `i32` (exact integers) and `f64`.
///
/// Only one integer type is accepted on purpose, so that a bare literal in
/// `2 * x + 1` infers without annotations. Larger integers go through
/// [`Session::int`].
pub trait IntoTerm<'s> {
    /// Converts into a term of `session`.
    fn into_term(
        self,
        session: &'s Session,
    ) -> Term<'s>;
}

impl<'s> IntoTerm<'s> for Term<'s> {
    fn into_term(
        self,
        _session: &'s Session,
    ) -> Self {
        self
    }
}

impl<'s> IntoTerm<'s> for i32 {
    fn into_term(
        self,
        session: &'s Session,
    ) -> Term<'s> {
        session.int(i64::from(self))
    }
}

impl<'s> IntoTerm<'s> for f64 {
    fn into_term(
        self,
        session: &'s Session,
    ) -> Term<'s> {
        session.float(self)
    }
}

macro_rules! arithmetic {
    ($trait:ident, $method:ident, |$a:ident, $b:ident| $body:expr) => {
        impl<'s, R: IntoTerm<'s>> $trait<R> for Term<'s> {
            type Output = Term<'s>;

            fn $method(
                self,
                rhs: R,
            ) -> Term<'s> {
                let $a = self;
                let $b = rhs.into_term(self.session);
                $body
            }
        }
    };
    (scalar $scalar:ty) => {
        impl<'s> Add<Term<'s>> for $scalar {
            type Output = Term<'s>;

            fn add(
                self,
                rhs: Term<'s>,
            ) -> Term<'s> {
                self.into_term(rhs.session) + rhs
            }
        }

        impl<'s> Sub<Term<'s>> for $scalar {
            type Output = Term<'s>;

            fn sub(
                self,
                rhs: Term<'s>,
            ) -> Term<'s> {
                self.into_term(rhs.session) - rhs
            }
        }

        impl<'s> Mul<Term<'s>> for $scalar {
            type Output = Term<'s>;

            fn mul(
                self,
                rhs: Term<'s>,
            ) -> Term<'s> {
                self.into_term(rhs.session) * rhs
            }
        }

        impl<'s> Div<Term<'s>> for $scalar {
            type Output = Term<'s>;

            fn div(
                self,
                rhs: Term<'s>,
            ) -> Term<'s> {
                self.into_term(rhs.session) / rhs
            }
        }
    };
}

arithmetic!(Add, add, |a, b| a.binary(core::ADD, b));
arithmetic!(Mul, mul, |a, b| a.binary(core::MUL, b));
arithmetic!(Sub, sub, |a, b| a.binary(core::ADD, -b));
arithmetic!(Div, div, |a, b| a.binary(core::MUL, b.pow(-1)));
arithmetic!(scalar i32);
arithmetic!(scalar f64);

impl Neg for Term<'_> {
    type Output = Self;

    fn neg(self) -> Self {
        self.session.int(-1).binary(core::MUL, self)
    }
}

macro_rules! functions {
    ($($(#[$doc:meta])* $name:ident),* $(,)?) => {
        $(
            $(#[$doc])*
            #[must_use]
            pub fn $name(x: Term<'_>) -> Term<'_> {
                x.apply(stringify!($name), &[])
            }
        )*
    };
}

functions! {
    /// Exponential function.
    exp,
    /// Natural logarithm.
    ln,
    /// Sine.
    sin,
    /// Cosine.
    cos,
    /// Tangent.
    tan,
    /// Inverse sine.
    asin,
    /// Inverse cosine.
    acos,
    /// Inverse tangent.
    atan,
    /// Hyperbolic sine.
    sinh,
    /// Hyperbolic cosine.
    cosh,
    /// Hyperbolic tangent.
    tanh,
    /// Square root.
    sqrt,
    /// Absolute value.
    abs,
}

/// The derivative of `f` with respect to the symbol `x`, as an unevaluated
/// request.
#[must_use]
pub fn diff<'s>(
    f: Term<'s>,
    x: Term<'s>,
) -> Term<'s> {
    f.apply("diff", &[x])
}

/// The `n`-th derivative of `f` with respect to `x`.
#[must_use]
pub fn diff_n<'s>(
    f: Term<'s>,
    x: Term<'s>,
    n: usize,
) -> Term<'s> {
    (0..n).fold(f, |acc, _| diff(acc, x))
}

impl Session {
    // Keep graph borrowing inside the session while native bridge adapters lower
    // multiple roots and parameters. Only owned compiled programs may escape.
    pub(crate) fn with_native_compilation<R>(
        &self,
        expressions: &[String],
        inputs: &[String],
        params: &[String],
        build: impl FnOnce(
            &Graph,
            &[NodeId],
            &[crate::graph::SymbolId],
            &[crate::graph::SymbolId],
        ) -> Result<R, crate::backend::BackendError>,
    ) -> Result<R, crate::backend::BackendError> {
        let roots = expressions
            .iter()
            .map(|source| {
                self.parse(source)
                    .map(|term| term.node)
                    .map_err(|e| crate::backend::BackendError::Codegen(e.to_string()))
            })
            .collect::<Result<Vec<_>, _>>()?;
        let mut inner = self.inner.borrow_mut();
        let input_symbols = inputs
            .iter()
            .map(|name| inner.graph.interner_mut().symbol(name))
            .collect::<Vec<_>>();
        let param_symbols = params
            .iter()
            .map(|name| inner.graph.interner_mut().symbol(name))
            .collect::<Vec<_>>();
        build(&inner.graph, &roots, &input_symbols, &param_symbols)
    }
}

fn call_op_node(
    graph: &mut Graph,
    op: &str,
    id: crate::graph::OpId,
    nodes: &[NodeId],
) -> Result<NodeId, ComputeError> {
    if id == crate::graph::op::core::LIT || id == crate::graph::op::core::SYM {
        if nodes.len() != 1 {
            return Err(ComputeError::Arity {
                op: op.to_owned(),
                expected: "1".to_owned(),
                got: nodes.len(),
            });
        }
        let expected_op = id;
        if graph.op(nodes[0]) == expected_op {
            return Ok(nodes[0]);
        }
        return Err(ComputeError::Domain(format!(
            "`{op}` requires a {} argument",
            if id == crate::graph::op::core::LIT {
                "literal"
            } else {
                "symbol"
            }
        )));
    }
    graph.try_node(id, nodes).ok_or_else(|| {
        let arity = graph.ops().get(id).arity;
        let expected = match arity {
            | crate::graph::Arity::Fixed(k) => k.to_string(),
            | crate::graph::Arity::Variadic => "0..".to_owned(),
        };
        ComputeError::Arity {
            op: op.to_owned(),
            expected,
            got: nodes.len(),
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `compute_all` equals a loop of `compute` (same answers, same store
    /// state), also with a failing request in the middle, and does not
    /// depend on the thread count.
    #[test]
    fn compute_all_equals_a_loop_of_compute() {
        let texts = [
            "diff(sin(x)^2*exp(x^2), x)",
            "(x + 1)^4 - (x - 1)^4",
            "diff(x^3 + 2*x, x)",
            "integral(x*exp(x), x)",
            "diff(x^5, x)",
            "cos(x)^2 + sin(x)^2",
            "diff(ln(x), x)",
            "(x + 2)^2",
            "diff(x^4, x)",
        ];
        let run = |batch: bool| -> Vec<String> {
            let s = Session::new();
            let terms: Vec<_> = texts.iter().map(|t| s.parse(t).unwrap()).collect();
            let config = Config::new();
            let answers: Vec<_> = if batch {
                s.compute_all(&terms, &config)
            } else {
                terms.iter().map(|&t| s.compute(t, &config)).collect()
            };
            let mut out: Vec<String> = answers
                .into_iter()
                .map(|a| {
                    let a = a.unwrap();
                    format!("{} {:?} {:?} {}", a.term, a.value, a.error, a.reduced)
                })
                .collect();
            out.push(format!("{s:?} id {}", s.sym("zz").id()));
            out
        };
        let looped = run(false);
        assert_eq!(run(true), looped);
        let one = rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap();
        assert_eq!(one.install(|| run(true)), looped);
        let two = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        assert_eq!(two.install(|| run(true)), looped);
    }

    #[test]
    fn compute_all_reports_errors_per_request() {
        let s = Session::new();
        let t = s.parse("x + 1").unwrap();
        let u = s.parse("sin(x)").unwrap();
        // A numeric target without a binding for x has no value.
        let config = Config::new().numeric(1e-9);
        let batch = s.compute_all(&[t, u], &config);
        assert!(matches!(batch[0], Err(ComputeError::NotNumeric(_))));
        assert!(matches!(batch[1], Err(ComputeError::NotNumeric(_))));
        assert!(s.compute_all(&[], &config).is_empty());
    }

    fn symbolic(
        s: &Session,
        text: &str,
    ) -> String {
        let term = s.parse(text).unwrap_or_else(|e| panic!("{e}"));
        let answer = s
            .compute(term, &Config::new())
            .unwrap_or_else(|e| panic!("{e}"));
        assert!(
            answer.reduced,
            "`{text}` was not fully reduced: {}",
            answer.term
        );
        answer.term.to_string()
    }

    /// Checks a derivative in both phases: the symbolic answer, evaluated,
    /// must agree with the numeric answer and with a finite difference of
    /// the original function.
    fn check_derivative(
        text: &str,
        at: f64,
    ) {
        let s = Session::new();
        let f = s.parse(text).unwrap_or_else(|e| panic!("{e}"));
        let x = s.sym("x");
        let request = diff(f, x);
        let closed = s
            .compute(request, &Config::new())
            .unwrap_or_else(|e| panic!("{e}"));
        assert!(
            closed.reduced,
            "d/dx {text} was not reduced: {}",
            closed.term
        );
        let from_closed = closed.term.eval(&[("x", at)]).unwrap_or(f64::NAN);
        let numeric = s
            .compute(request, &Config::new().numeric(1e-9).bind("x", at))
            .unwrap_or_else(|e| panic!("{e}"))
            .value
            .unwrap_or(f64::NAN);
        let h = 1e-5;
        let fd = (f.eval(&[("x", at + h)]).unwrap_or(f64::NAN)
            - f.eval(&[("x", at - h)]).unwrap_or(f64::NAN))
            / (2.0 * h);
        let scale = 1.0 + fd.abs();
        assert!(
            (from_closed - numeric).abs() < 1e-9 * scale,
            "{text}: closed form {from_closed} vs numeric {numeric}"
        );
        assert!(
            (from_closed - fd).abs() < 1e-6 * scale,
            "{text}: {} = {from_closed} but finite difference = {fd}",
            closed.term
        );
    }

    #[test]
    fn operators_build_canonical_terms() {
        let s = Session::new();
        let (x, y) = (s.sym("x"), s.sym("y"));
        assert_eq!((x + y).to_string(), "x + y");
        assert_eq!((x - y).to_string(), "x - y");
        assert_eq!((x / y).to_string(), "x/y");
        assert_eq!((2 * x + 1).to_string(), "2*x + 1");
        assert_eq!((-x).to_string(), "-x");
        assert_eq!(x.pow(2).to_string(), "x^2");
        assert_eq!((1.5 * x).to_string(), "1.5*x");
        assert_eq!(sin(x + y), s.parse("sin(y + x)").unwrap_or(x));
    }

    #[test]
    fn simplification() {
        let s = Session::new();
        assert_eq!(symbolic(&s, "x + x + sin(y)^2 + cos(y)^2"), "2*x + 1");
        assert_eq!(symbolic(&s, "(x^2 * x^3) / x^4"), "x");
        assert_eq!(symbolic(&s, "exp(ln(a)) - a"), "0");
    }

    #[test]
    fn derivatives_symbolic() {
        let s = Session::new();
        assert_eq!(symbolic(&s, "diff(x^3, x)"), "3*x^2");
        assert_eq!(symbolic(&s, "diff(sin(x), x)"), "cos(x)");
        assert_eq!(symbolic(&s, "diff(a*x^2 + b*x + c, x)"), "2*a*x + b");
        assert_eq!(symbolic(&s, "diff(exp(2*x), x)"), "2*exp(2*x)");
        assert_eq!(symbolic(&s, "diff(ln(x), x)"), "1/x");
        assert_eq!(symbolic(&s, "diff(y, x)"), "0");
        assert_eq!(symbolic(&s, "diff(diff(x^4, x), x)"), "12*x^2");
        assert_eq!(symbolic(&s, "diff(sin(x)^2 + cos(x)^2, x)"), "0");
    }

    #[test]
    fn derivatives_agree_across_phases() {
        for (text, at) in [
            ("x^3 - 2*x + 1", 0.7),
            ("sin(x) * cos(x)", 0.3),
            ("exp(x^2) / (1 + x^2)", 0.5),
            ("ln(1 + x^2) * tan(x)", 0.4),
            ("x^x", 1.3),
            ("sqrt(1 + sin(x)^2)", 1.1),
            ("atan(x) + asin(x/2) + acos(x/3)", 0.6),
            ("sinh(x) * cosh(2*x) - tanh(x)", 0.2),
            ("(x + 1)^5 * (x - 2)^(-3)", 0.9),
            ("2^x + x^(1/3)", 1.5),
            ("abs(x) * x", -0.8),
            ("cot(x) + sec(x) * csc(x)", 0.7),
            ("acot(x) + asec(x + 2) + acsc(x + 2)", 0.6),
            ("coth(x) - sech(x) * csch(x)", 0.9),
            ("asinh(x) + acosh(x + 2) + atanh(x / 2)", 0.5),
            ("acoth(x + 2) + asech(x / 2) + acsch(x)", 0.8),
            ("atan2(x, 2) + log(3, x)", 1.4),
            ("x * y * sin(x * y)", 0.35),
        ] {
            if text.contains('y') {
                // `y` is an independent symbol: bind it for evaluation.
                let s = Session::new();
                let f = s.parse(text).unwrap_or_else(|e| panic!("{e}"));
                let request = diff(f, s.sym("x"));
                let closed = s
                    .compute(request, &Config::new())
                    .unwrap_or_else(|e| panic!("{e}"));
                let got = closed
                    .term
                    .eval(&[("x", at), ("y", 2.0)])
                    .unwrap_or(f64::NAN);
                let want = 2.0 * (2.0 * at).sin() + 2.0 * at * 2.0 * (2.0 * at).cos();
                assert!(
                    (got - want).abs() < 1e-12,
                    "{}: {got} vs {want}",
                    closed.term
                );
            } else {
                check_derivative(text, at);
            }
        }
    }

    #[test]
    fn derivatives_of_undetermined_functions_are_closed_forms() {
        let s = Session::new();
        let term = s
            .parse("diff(x * f(x), x)")
            .unwrap_or_else(|e| panic!("{e}"));
        let answer = s
            .compute(term, &Config::new())
            .unwrap_or_else(|e| panic!("{e}"));
        // `diff(f(x), x)` cannot be computed any further: it is the answer.
        assert!(answer.reduced);
        assert_eq!(answer.term.to_string(), "x*diff(f(x), x) + f(x)");
    }

    #[test]
    fn numeric_target_without_bindings_fails_cleanly() {
        let s = Session::new();
        let term = s.parse("x + 1").unwrap_or_else(|e| panic!("{e}"));
        let result = s.compute(term, &Config::new().numeric(1e-9));
        assert_eq!(
            result.err(),
            Some(ComputeError::NotNumeric("x + 1".to_owned()))
        );
    }

    #[test]
    fn numeric_differentiation_of_black_box_operators() {
        use crate::graph::Arity;
        use crate::graph::OpDescriptor;
        // An operator with scalar semantics but no derivative rule.
        let blackbox = RuleSet::new("blackbox", |i| {
            i.op(OpDescriptor::new("bump", Arity::Fixed(1))
                .eval(|a| a.first().map_or(f64::NAN, |x| (-x * x).exp())))
                .map(|_| ())
        });
        let config = Config::new().with(blackbox.clone());
        let s =
            Session::with_rules(&[rules::calculus(), blackbox]).unwrap_or_else(|e| panic!("{e}"));
        let term = s
            .parse("diff(bump(x), x)")
            .unwrap_or_else(|e| panic!("{e}"));

        let symbolic = s.compute(term, &config).unwrap_or_else(|e| panic!("{e}"));
        assert!(!symbolic.reduced, "there is no symbolic rule for bump");

        let numeric = s
            .compute(term, &config.numeric(1e-6).bind("x", 0.5))
            .unwrap_or_else(|e| panic!("{e}"));
        let want = -2.0 * 0.5 * (-0.25_f64).exp();
        let got = numeric.value.unwrap_or(f64::NAN);
        assert!((got - want).abs() < 1e-8, "{got} vs {want}");
        assert!(numeric.error.is_some_and(|e| e < 1e-6));
    }

    #[test]
    fn sessions_are_reusable_and_bindings_do_not_stick() {
        let s = Session::new();
        let term = s
            .parse("diff(x^2, x) + y")
            .unwrap_or_else(|e| panic!("{e}"));
        let a = s.compute(
            term,
            &Config::new().numeric(1e-9).bind("x", 1.0).bind("y", 10.0),
        );
        let b = s.compute(
            term,
            &Config::new().numeric(1e-9).bind("x", 2.0).bind("y", 20.0),
        );
        assert_eq!(a.ok().and_then(|a| a.value), Some(12.0));
        assert_eq!(b.ok().and_then(|b| b.value), Some(24.0));
        assert_eq!(symbolic(&s, "diff(x^2, x) + y"), "2*x + y");
    }

    #[test]
    fn assumptions_are_per_request() {
        let s = Session::new();
        let term = s.parse("sqrt(x^2)").unwrap_or_else(|e| panic!("{e}"));
        let plain = s
            .compute(term, &Config::new())
            .unwrap_or_else(|e| panic!("{e}"));
        let positive = s
            .compute(term, &Config::new().assume("x", Facts::POSITIVE))
            .unwrap_or_else(|e| panic!("{e}"));
        let again = s
            .compute(term, &Config::new())
            .unwrap_or_else(|e| panic!("{e}"));
        assert_eq!(plain.term.to_string(), "sqrt(x^2)");
        assert_eq!(positive.term.to_string(), "x");
        assert_eq!(
            again.term.to_string(),
            "sqrt(x^2)",
            "an assumption must not outlive its request"
        );
    }

    #[test]
    fn reduce_then_compile() {
        let s = Session::new();
        let x = s.sym("x");
        let derivative = s
            .simplify(diff(x.pow(3) * sin(x), x))
            .unwrap_or_else(|e| panic!("{e}"));
        let f = derivative.compile(&["x"]).unwrap_or_else(|e| panic!("{e}"));
        let xs: Vec<f64> = (0..100).map(|i| f64::from(i) * 0.1).collect();
        let mut out = vec![0.0; xs.len()];
        f.call_batch(&[&xs], &mut out);
        for (x, got) in xs.iter().zip(&out) {
            let want = 3.0 * x * x * x.sin() + x.powi(3) * x.cos();
            assert!(
                (got - want).abs() < 1e-9 * (1.0 + want.abs()),
                "at {x}: {got} vs {want}"
            );
        }
        // An unreduced request has no numeric semantics.
        assert!(diff(x, x).compile(&["x"]).is_err());
    }

    #[test]
    fn unknown_operators_are_reported() {
        let s = Session::new();
        let x = s.sym("x");
        assert_eq!(
            s.call("frobnicate", &[x]).err(),
            Some(ComputeError::UnknownOperator("frobnicate".to_owned()))
        );
        assert!(s.call("sin", &[x, x]).is_err());
        assert!(s.parse("1 +").is_err());
    }

    /// A unit defined by a session, not by the process.
    fn furlong() -> UnitDef {
        UnitDef::linear(
            "furlong",
            crate::kernel::signature::DimExpr::base("Length"),
            Scale::one(),
        )
    }

    fn names(manifest: &KernelManifest) -> Vec<String> {
        manifest
            .units
            .iter()
            .map(|unit| unit.name.clone())
            .collect()
    }

    /// A unit registered on one session is described by that session's
    /// manifest — and by no other session's, which is the whole point of the
    /// session owning its registry instead of sharing the global table.
    #[test]
    fn a_session_unit_stays_in_its_own_manifest() {
        let mut mine = Session::new();
        mine.register_unit(furlong())
            .unwrap_or_else(|e| panic!("{e}"));
        let theirs = Session::new();

        let mine = mine.manifest();
        let theirs = theirs.manifest();
        assert!(
            names(&mine).iter().any(|name| name == "furlong"),
            "the session that registered it must describe it"
        );
        assert!(
            !names(&theirs).iter().any(|name| name == "furlong"),
            "a unit must not leak into another session's manifest"
        );
        // Both still describe the standard units.
        for manifest in [&mine, &theirs] {
            assert!(names(manifest).iter().any(|name| name == "m"));
            assert!(names(manifest).iter().any(|name| name == "degC"));
            assert!(manifest.verify(), "the hash must match the contents");
        }
        assert_ne!(mine.manifest_hash, theirs.manifest_hash);
    }

    /// The units `spec/05-units.md` §5.3.3 declares, and the registry used to
    /// lack, reach the manifest — which is what a host generates `Units.SI`
    /// from — so the count and the exact scales are visible there.
    #[test]
    fn the_manifest_describes_the_common_non_si_units() {
        let manifest = Session::new().manifest();
        // 75 built-in units before this round plus the seven §5.3.3 units.
        assert_eq!(
            manifest.units.len(),
            82,
            "the manifest must carry every built-in unit"
        );
        for name in ["Da", "kn", "mph", "acre", "bit", "B", "KiB"] {
            let unit = manifest
                .units
                .iter()
                .find(|unit| unit.name == name)
                .unwrap_or_else(|| panic!("the manifest has no unit `{name}`"));
            let definition = crate::dim::units::lookup(name)
                .unwrap_or_else(|| panic!("the registry has no unit `{name}`"));
            assert_eq!(
                unit.scale.numer,
                definition.scale.rat.numer().clone(),
                "`{name}` has a different numerator in the manifest"
            );
            assert_eq!(
                unit.scale.denom,
                definition.scale.rat.denom().clone(),
                "`{name}` has a different denominator in the manifest"
            );
            assert_eq!(
                unit.scale.pi, definition.scale.pi,
                "`{name}` has a different power of pi in the manifest"
            );
        }
        assert!(manifest.verify(), "the hash must match the contents");
    }

    /// A second registration keeps the first: the registry a template's
    /// engine holds is carried forward, not rebuilt from the global table.
    #[test]
    fn session_units_accumulate() {
        let mut s = Session::new();
        s.register_unit(furlong()).unwrap_or_else(|e| panic!("{e}"));
        s.register_unit(UnitDef::linear(
            "stone",
            crate::kernel::signature::DimExpr::base("Mass"),
            Scale::one(),
        ))
        .unwrap_or_else(|e| panic!("{e}"));
        let manifest = s.manifest();
        assert!(names(&manifest).iter().any(|name| name == "furlong"));
        assert!(names(&manifest).iter().any(|name| name == "stone"));
        assert!(names(&manifest).iter().any(|name| name == "m"));
    }

    /// A plugin that registers one unit, `cubit`, scaled by `tenths / 10 m`.
    /// Two instances are the same plugin — same name, same unit name — with
    /// different definitions, which is exactly what two sessions must not
    /// share.
    fn cubit_plugin(tenths: i64) -> Box<dyn crate::kernel::plugin::Plugin> {
        Box::new(crate::kernel::plugin::SimplePlugin::new(
            "acme/cubit",
            "0.1.0",
            move |reg| {
                reg.register_unit(UnitDef::linear(
                    "cubit",
                    crate::kernel::signature::DimExpr::base("Length"),
                    Scale {
                        rat: BigRational::new(tenths.into(), 10.into()),
                        pi: 0,
                    },
                ))?;
                Ok(())
            },
        ))
    }

    /// The scale of `cubit` as the manifest describes it.
    fn cubit_scale(manifest: &KernelManifest) -> Option<String> {
        manifest
            .units
            .iter()
            .find(|unit| unit.name == "cubit")
            .map(|unit| format!("{}/{}", unit.scale.numer, unit.scale.denom))
    }

    /// The unit a plugin registers belongs to the session that installed the
    /// plugin. Two sessions install the same plugin with different
    /// definitions of the same unit; each manifest must report its own, and
    /// a third session that never installed the plugin must report neither —
    /// that last check is what proves the unit did not reach the process-wide
    /// table.
    #[test]
    fn a_plugin_unit_stays_in_the_session_that_installed_it() {
        let mut half = Session::new();
        half.register(cubit_plugin(5))
            .unwrap_or_else(|e| panic!("{e}"));
        let mut tenths = Session::new();
        tenths
            .register(cubit_plugin(7))
            .unwrap_or_else(|e| panic!("{e}"));
        let neither = Session::new();

        let half = half.manifest();
        let tenths = tenths.manifest();
        let neither = neither.manifest();
        assert_eq!(cubit_scale(&half), Some(String::from("1/2")));
        assert_eq!(cubit_scale(&tenths), Some(String::from("7/10")));
        assert_eq!(
            cubit_scale(&neither),
            None,
            "a plugin unit must not leak into a session that did not install the plugin"
        );
        assert!(
            crate::dim::units::lookup("cubit").is_none(),
            "a plugin unit must not reach the table every process shares"
        );
        for manifest in [&half, &tenths] {
            assert_eq!(
                manifest.units.iter().filter(|u| u.name == "cubit").count(),
                1,
                "each session describes its own definition exactly once"
            );
            assert!(manifest.verify(), "the hash must match the contents");
        }
        assert_eq!(
            neither.units.iter().filter(|u| u.name == "cubit").count(),
            0
        );
        assert!(neither.verify(), "the hash must match the contents");
        assert_ne!(half.manifest_hash, tenths.manifest_hash);
    }

    #[test]
    fn wrong_arity_reports_arity_error_not_unknown_operator() {
        let s = Session::new();
        let x = s.sym("x");
        let err = match s.call("gcd", &[x]) {
            | Ok(_) => panic!("gcd with 1 argument must fail"),
            | Err(err) => err,
        };
        assert!(
            matches!(err, ComputeError::Arity { ref op, got: 1, .. } if op == "gcd"),
            "unexpected error: {err:?}"
        );
        assert!(err.to_string().contains("cannot take 1 arguments"));
    }

    #[test]
    fn lit_accepts_single_literal_and_rejects_wrong_arity() {
        let s = Session::new();
        let five = s.int(5);
        let built = s.call("lit", &[five]).expect("lit(5) should succeed");
        assert_eq!(built.to_string(), "5");
        assert!(matches!(
            s.call("lit", &[]),
            Err(ComputeError::Arity { got: 0, .. })
        ));
    }

    #[test]
    fn unknown_operators_detects_unregistered_apply_head() {
        let s = Session::new();
        let req = s.parse("simplfy(sqrt(12))").expect("parse");
        let ans = s.compute(req, &Config::new()).expect("compute");
        assert_eq!(ans.term.unknown_operators(), vec!["simplfy".to_owned()]);
        let valid = s.parse("sqrt(12)").expect("parse");
        let valid_ans = s.compute(valid, &Config::new()).expect("compute");
        assert_eq!(valid_ans.term.unknown_operators(), Vec::<String>::new());
    }

    #[test]
    fn numeric_target_accepts_list_of_numeric_elements_for_odeint_system() {
        let s = Session::new();
        let req = s
            .parse("odeint(list(v, -u), list(u, v), t, 0, list(1, 0), pi/2)")
            .expect("parse");
        let cfg = Config::new().numeric(1e-10);
        let ans = s.compute(req, &cfg).expect("odeint system should succeed");
        assert!(ans.value.is_none());
        let (shape, data) = ans.term.as_tensor().expect("result should be a list");
        assert_eq!(shape, vec![2]);
        assert!(data[0].abs() < 1e-8, "expected ~0, got {}", data[0]);
        assert!(
            (data[1] + 1.0).abs() < 1e-8,
            "expected ~-1, got {}",
            data[1]
        );

        // Non-numeric list elements must still be rejected with NotNumeric.
        let sym_list = s.parse("list(x, 1)").expect("parse");
        assert!(matches!(
            s.compute(sym_list, &cfg),
            Err(ComputeError::NotNumeric(_))
        ));
    }

    #[test]
    fn numeric_target_accepts_list_answers_for_solve_and_linalg() {
        let s = Session::new();
        let cfg = Config::new().numeric(1e-12);
        for expr in [
            "solve(x^2 - 4, x)",
            "solve(x^2 - 2, x)",
            "solve(x^5 - x - 1, x)",
            "eigenvals(list(list(2, 0), list(0, 3)))",
            "qr(list(list(1.0, 2.0), list(3.0, 4.0)))",
            "lu(list(list(1.0, 2.0), list(3.0, 4.0)))",
            "svd(list(list(1.0, 2.0), list(3.0, 4.0)))",
        ] {
            let req = s.parse(expr).expect("parse");
            let ans = s
                .compute(req, &cfg)
                .unwrap_or_else(|e| panic!("numeric compute `{expr}` failed: {e}"));
            assert!(ans.value.is_none(), "`{expr}` is a list, not a scalar");
            assert!(ans.reduced, "`{expr}` should be reduced");
        }
    }

    #[test]
    fn reduced_flag_reflects_unevaluated_and_unknown_operators() {
        let s = Session::new();
        let cfg = Config::new();
        for expr in [
            "nonexistent_op(1)",
            "num_backend_current()",
            "list(1,num_backend_current())",
            "num_native_device_gpu_probe()",
            "num_native_root_system_new(1)",
            "1 + nonexistent_op(1)",
            "simplfy(sqrt(12))",
            "factorint(0)",
            "solve(0, x)",
        ] {
            let req = s.parse(expr).expect("parse");
            let ans = s.compute(req, &cfg).expect("compute");
            assert!(
                !ans.reduced,
                "expected reduced=false for `{expr}`, got true (term: {})",
                ans.term
            );
        }
        for expr in [
            "1 + 1",
            "x + x",
            "factorint(-12)",
            "diff(f(x), x)",
            "dsolve(diff(y(x), x) = y(x), y(x))",
        ] {
            let req = s.parse(expr).expect("parse");
            let ans = s.compute(req, &cfg).expect("compute");
            assert!(
                ans.reduced,
                "expected reduced=true for `{expr}`, got false (term: {})",
                ans.term
            );
        }
    }

    #[test]
    fn solve_domain_findings_survive_batches_and_cache_hits() {
        let session = Session::new();
        let config = Config::new();
        let cases = [
            ("solve(x^2+1,x)", true),
            ("solve(x^2+x+1,x)", true),
            ("solve(x^3-1,x)", true),
            ("solve(x^3-2,x)", true),
            ("solve(x^2-2,x)", false),
            ("solve((x-1)^2,x)", false),
            ("solve_complex(x^2+1,x)", false),
        ];
        let terms: Vec<_> = cases
            .iter()
            .map(|(src, _)| session.parse(src).unwrap())
            .collect();
        for (((src, omitted), term), result) in cases
            .into_iter()
            .zip(&terms)
            .zip(session.compute_all(&terms, &config))
        {
            for answer in [result.unwrap(), session.compute(*term, &config).unwrap()] {
                assert!(answer.reduced, "{src}: {answer:?}");
                let findings = answer.operator_diagnostics;
                assert_eq!(findings.len(), usize::from(omitted), "{src}: {findings:?}");
                if let Some(d) = findings.first() {
                    assert_eq!(d.op, "solve");
                    assert_eq!(d.kind, crate::kernel::diag::DiagKind::Domain);
                    assert!(d.message.contains("solve_complex"));
                }
            }
        }
    }

    #[test]
    fn config_cancel_token_and_time_limit_work() {
        use std::sync::atomic::AtomicBool;
        use std::sync::atomic::Ordering;

        let s = Session::new();
        let token = Arc::new(AtomicBool::new(true));
        let cfg = Config::new().cancel_token(Some(Arc::clone(&token)));
        let req = s.parse("1 + 1").expect("parse");
        assert_eq!(s.compute(req, &cfg).err(), Some(ComputeError::Cancelled));

        token.store(false, Ordering::Relaxed);
        let ans = s.compute(req, &cfg).expect("uncancelled should succeed");
        assert_eq!(ans.value, Some(2.0));

        let timed_cfg = Config::new().time_limit(Some(std::time::Duration::from_millis(50)));
        let timed_ans = s
            .compute(req, &timed_cfg)
            .expect("trivial compute finishes");
        assert_eq!(timed_ans.value, Some(2.0));
    }
}
