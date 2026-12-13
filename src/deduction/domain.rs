//! Replayable scalar membership that does not belong to affine arithmetic.

use std::sync::Arc;

use super::Atom;
use super::Certificate;
use super::Comparison;
use super::Context;
use super::Predicate;
use super::PremiseOrigin;
use super::ProofSupport;
use super::Rational;
use super::RealForm;
use super::Relation;

/// Scalar membership shared by checked judgments and concrete guards.
#[derive(
    Clone,
    Copy,
    Debug,
    Eq,
    PartialEq,
    serde::Serialize,
    serde::Deserialize,
    bincode_next::Encode,
    bincode_next::Decode,
)]
pub enum ScalarDomain {
    /// A finite real.
    Real,
    /// A finite exact integer.
    Integer,
    /// Any scalar distinct from zero.
    NonZero,
}

impl ScalarDomain {
    /// Form a proposition about a named scalar.
    #[must_use]
    pub fn claim(
        self,
        symbol: impl Into<Arc<str>>,
    ) -> DomainClaim {
        let symbol = symbol.into();
        match self {
            | Self::Real => DomainClaim::Real(symbol),
            | Self::Integer => DomainClaim::Integer(symbol),
            | Self::NonZero => DomainClaim::NonZero(symbol),
        }
    }

    /// Check the exact value represented by a binary64 input.
    #[must_use]
    pub fn contains_binary64(
        self,
        value: f64,
    ) -> bool {
        match self {
            | Self::Real => value.is_finite(),
            | Self::Integer => value.is_finite() && value.fract() == 0.0,
            | Self::NonZero => !value.is_nan() && value != 0.0,
        }
    }

    /// Check an exact rational without floating-point rounding.
    #[must_use]
    pub fn contains_rational(
        self,
        value: &Rational,
    ) -> bool {
        match self {
            | Self::Real => true,
            | Self::Integer => value.is_integer(),
            | Self::NonZero => value != &Rational::default(),
        }
    }
}

/// Membership of a single scalar. A nonzero scalar can be complex.
#[derive(Clone, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub enum DomainClaim {
    /// A finite real.
    Real(Arc<str>),
    /// A finite exact integer.
    Integer(Arc<str>),
    /// A scalar distinct from zero.
    NonZero(Arc<str>),
}

impl DomainClaim {
    /// The free symbol named in this claim.
    #[must_use]
    pub fn symbol(&self) -> &str {
        self.name()
    }

    /// The membership class, independently of the source symbol.
    #[must_use]
    pub const fn domain(&self) -> ScalarDomain {
        match self {
            | Self::Real(_) => ScalarDomain::Real,
            | Self::Integer(_) => ScalarDomain::Integer,
            | Self::NonZero(_) => ScalarDomain::NonZero,
        }
    }

    pub(super) const fn name(&self) -> &Arc<str> {
        match self {
            | Self::Real(symbol) | Self::Integer(symbol) | Self::NonZero(symbol) => symbol,
        }
    }

    pub(super) fn implies(
        &self,
        requirement: &Self,
    ) -> bool {
        self == requirement
            || matches!((self, requirement),
            (Self::Integer(a), Self::Real(b)) if a == b)
    }

    fn comparison(
        &self,
        context: &Context,
    ) -> Option<Comparison> {
        let Self::NonZero(symbol) = self else {
            return None;
        };
        context.declares_real(symbol).then(|| {
            Comparison::new(
                RealForm::symbol(Arc::clone(symbol)),
                Relation::Ne,
                &RealForm::default(),
            )
        })
    }
}

/// A source declaration required by a checked membership.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct DomainUse {
    claim: DomainClaim,
    origin: PremiseOrigin,
}

impl DomainUse {
    /// The exact source membership replayed by the checker.
    #[must_use]
    pub const fn claim(&self) -> &DomainClaim {
        &self.claim
    }

    /// The occurrence which supplied the membership.
    #[must_use]
    pub const fn origin(&self) -> PremiseOrigin {
        self.origin
    }
}

/// Untrusted evidence for a membership. Replay ties it to a claim and context.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct DomainCertificate {
    claim: DomainClaim,
    evidence: Evidence,
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum Evidence {
    Declaration(PremiseOrigin),
    RealComparison(Certificate),
    Proposition(Certificate),
}

impl Context {
    /// Add a scoped exact integer declaration. The symbol also ranges over
    /// finite reals. Only that real domain survives variation of the symbol.
    #[must_use]
    pub fn with_integer(
        self,
        symbol: impl Into<Arc<str>>,
    ) -> Self {
        self.with_integer_from(symbol, PremiseOrigin::Ambient)
    }

    /// Add an integer declaration with its source occurrence.
    #[must_use]
    pub fn with_integer_from(
        self,
        symbol: impl Into<Arc<str>>,
        origin: PremiseOrigin,
    ) -> Self {
        let symbol = symbol.into();
        self.with_real_from(Arc::clone(&symbol), origin)
            .with_scalar_domain(DomainClaim::Integer(symbol), origin)
    }

    /// Register scalar nonzero when the request has no real declaration for
    /// this symbol. A real request uses a comparison of the same symbol.
    pub(crate) fn with_scalar_nonzero(
        self,
        symbol: &str,
        origin: PremiseOrigin,
    ) -> Self {
        debug_assert!(!self.declares_real(symbol));
        self.with_scalar_domain(DomainClaim::NonZero(Arc::from(symbol)), origin)
    }

    fn with_scalar_domain(
        mut self,
        claim: DomainClaim,
        origin: PremiseOrigin,
    ) -> Self {
        self.decision_cache.clear();
        self.scalar_domains
            .entry(claim)
            .and_modify(|previous| {
                if matches!(origin, PremiseOrigin::Local(_)) || *previous == PremiseOrigin::Ambient
                {
                    *previous = origin;
                }
            })
            .or_insert(origin);
        self
    }

    /// Search for a certificate of a scalar membership.
    #[must_use]
    pub fn prove_domain(
        &self,
        claim: &DomainClaim,
    ) -> Option<DomainCertificate> {
        let evidence = if let Some(origin) = self.domain_origin(claim) {
            Evidence::Declaration(origin)
        } else if let Some(proof) = claim.comparison(self).and_then(|goal| self.prove(&goal)) {
            Evidence::RealComparison(proof)
        } else if self.mentions_domain(claim.symbol())
            || (matches!(claim, DomainClaim::Real(_)) && self.reals.contains(claim.symbol()))
        {
            Evidence::Proposition(self.prove_predicate(&Predicate::Domain(claim.clone()))?)
        } else {
            return None;
        };
        Some(DomainCertificate {
            claim: claim.clone(),
            evidence,
        })
    }

    /// Check a certificate and return the declarations it actually used.
    #[must_use]
    pub fn check_domain_with_support(
        &self,
        claim: &DomainClaim,
        certificate: &DomainCertificate,
    ) -> Option<ProofSupport> {
        if certificate.claim != *claim {
            return None;
        }
        match &certificate.evidence {
            | Evidence::Declaration(origin) => {
                let used = self.use_domain_declaration(claim)?;
                if used.origin() != *origin {
                    return None;
                }
                let mut support = ProofSupport::default();
                support.insert_domain(used);
                Some(support)
            },
            | Evidence::RealComparison(proof) => {
                self.check_with_support(&claim.comparison(self)?, proof)
            },
            | Evidence::Proposition(proof) => {
                self.check_predicate_with_support(&Predicate::Domain(claim.clone()), proof)
            },
        }
    }

    fn domain_origin(
        &self,
        claim: &DomainClaim,
    ) -> Option<PremiseOrigin> {
        if matches!(claim, DomainClaim::Real(_)) {
            self.real_origin(claim.symbol())
        } else {
            self.scalar_domains.get(claim).copied()
        }
    }

    pub(super) fn use_domain_declaration(
        &self,
        claim: &DomainClaim,
    ) -> Option<DomainUse> {
        Some(DomainUse {
            claim: claim.clone(),
            origin: self.domain_origin(claim)?,
        })
    }

    /// Whether a checked direct declaration supplies this point membership.
    pub(crate) fn declares_domain(
        &self,
        claim: &DomainClaim,
    ) -> bool {
        self.scalar_domains.contains_key(claim)
    }

    pub(crate) fn integer_symbols(&self) -> impl Iterator<Item = &str> {
        self.scalar_domains.keys().filter_map(|claim| {
            match claim {
                | DomainClaim::Integer(symbol) => Some(symbol.as_ref()),
                | DomainClaim::Real(_) | DomainClaim::NonZero(_) => None,
            }
        })
    }

    /// Validate supplied legacy input against the checked scope, using exact
    /// dyadic evaluation for its real propositions. Bare scalar nonzero
    /// retains the IEEE numeric adapter's existing treatment of infinity.
    pub(crate) fn accepts_legacy_binding(
        &self,
        symbol: &str,
        value: f64,
    ) -> bool {
        let declared_real = matches!(self.real_origin(symbol), Some(PremiseOrigin::Legacy(_)));
        let name: Arc<str> = Arc::from(symbol);
        if matches!(
            self.scalar_domains
                .get(&DomainClaim::NonZero(Arc::clone(&name))),
            Some(PremiseOrigin::Legacy(_))
        ) && (value.is_nan() || value == 0.0)
        {
            return false;
        }
        if matches!(
            self.scalar_domains
                .get(&DomainClaim::Integer(Arc::clone(&name))),
            Some(PremiseOrigin::Legacy(_))
        ) && (!value.is_finite() || value.fract() != 0.0)
        {
            return false;
        }
        let atom = Atom::Symbol(name);
        let mut exact: Option<Option<Rational>> = None;
        for tagged in &self.tagged {
            if !matches!(tagged.source.origin(), PremiseOrigin::Legacy(_)) {
                continue;
            }
            let Predicate::Comparison(comparison) = &tagged.active else {
                continue;
            };
            if !comparison.form.coefficients.contains_key(&atom) {
                continue;
            }
            let rational = exact.get_or_insert_with(|| Rational::from_float(value));
            if tagged
                .active
                .evaluate(&|name| (name == symbol).then(|| rational.clone()).flatten())
                != Some(true)
            {
                return false;
            }
        }
        !declared_real || value.is_finite()
    }
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeSet;

    use super::*;

    #[test]
    fn exact_replay_and_binary64_validation_share_the_same_legacy_premises() {
        let x = RealForm::symbol("x");
        let zero = RealForm::default();
        let nonnegative = Comparison::new(x.clone(), Relation::Ge, &zero);
        let nonzero = Comparison::new(x.clone(), Relation::Ne, &zero);
        let positive = Comparison::new(x, Relation::Gt, &zero);
        let context = Context::default()
            .with_integer_from("n", PremiseOrigin::Legacy(2))
            .with_scalar_nonzero("z", PremiseOrigin::Legacy(3))
            .assuming_from(nonnegative, PremiseOrigin::Legacy(0))
            .assuming_from(nonzero, PremiseOrigin::Legacy(1));
        let proof = context.prove(&positive).unwrap();
        let support = context.check_with_support(&positive, &proof).unwrap();
        assert_eq!(support.uses().len(), 2);
        assert!(
            support
                .uses()
                .iter()
                .any(|used| used.origin() == PremiseOrigin::Legacy(0))
        );
        assert!(
            support
                .uses()
                .iter()
                .any(|used| used.origin() == PremiseOrigin::Legacy(1))
        );
        assert!(context.accepts_legacy_binding("x", f64::MIN_POSITIVE));
        assert!(!context.accepts_legacy_binding("x", -1.));
        assert!(!context.accepts_legacy_binding("x", -0.));
        assert!(!context.accepts_legacy_binding("x", f64::INFINITY));
        assert!(context.accepts_legacy_binding("n", -0.));
        assert!(!context.accepts_legacy_binding("n", 1.5));
        assert!(context.accepts_legacy_binding("z", f64::INFINITY));
        assert!(!context.accepts_legacy_binding("z", f64::NAN));
    }

    #[test]
    fn varying_point_membership_never_reuses_the_external_certificate() {
        let origin = PremiseOrigin::Legacy(2);
        let n = DomainClaim::Integer(Arc::from("n"));
        let w = DomainClaim::NonZero(Arc::from("w"));
        let context = Context::default()
            .with_integer_from("n", origin)
            .with_scalar_nonzero("w", origin);
        let integer = context.prove_domain(&n).unwrap();
        let nonzero = context.prove_domain(&w).unwrap();
        let support = context.check_domain_with_support(&w, &nonzero).unwrap();
        assert_eq!(support.domain_uses()[0].origin(), origin);
        assert!(!context.declares_real("w"));

        let mut varied = context.clone();
        varied.remove_point_facts(Some(&BTreeSet::from([Arc::from("n")])));
        assert!(varied.declares_real("n"));
        assert!(varied.check_domain_with_support(&n, &integer).is_none());
        assert!(varied.check_domain_with_support(&w, &nonzero).is_some());

        let mut projected = context;
        projected.restrict_point_facts_to(&BTreeSet::from([Arc::from("n")]));
        assert!(projected.check_domain_with_support(&n, &integer).is_some());
        assert!(projected.check_domain_with_support(&w, &nonzero).is_none());
        assert!(!projected.mentions_symbol("w"));
    }
}

#[cfg(test)]
mod propositions {
    use std::collections::BTreeSet;

    use super::*;

    #[test]
    fn membership_implication_checks_every_branch_and_reports_its_source() {
        let n = ScalarDomain::Integer.claim("n");
        let n_real = ScalarDomain::Real.claim("n");
        let other = ScalarDomain::Real.claim("m");
        let origin = PremiseOrigin::Lexical(7);
        let disjunction = Predicate::Domain(n.clone()).or(Predicate::Domain(other.clone()));
        let child = Context::default().assuming_predicate_from(disjunction.clone(), origin);
        assert!(!child.declares_real("n"));
        assert!(!child.declares_real("m"));
        let selected = child
            .assuming_predicate_from(Predicate::Domain(other).negate(), PremiseOrigin::Lexical(8));
        assert!(selected.declares_real("n"));
        let proof = selected
            .prove_domain(&n_real)
            .expect("integer implies real in this arm");
        let support = selected.check_domain_with_support(&n_real, &proof).unwrap();
        assert!(
            support
                .uses()
                .iter()
                .any(|used| used.premise() == &disjunction && used.origin() == origin)
        );
        assert!(
            support
                .uses()
                .iter()
                .any(|used| used.origin() == PremiseOrigin::Lexical(8))
        );
        assert!(
            Context::default()
                .check_domain_with_support(&n_real, &proof)
                .is_none()
        );
        let contradiction = selected
            .clone()
            .assuming_predicate(Predicate::Domain(n_real.clone()).negate());
        assert!(contradiction.contradiction().is_some());
        let mut varied = selected;
        varied.remove_point_facts(Some(&BTreeSet::from([Arc::from("n")])));
        assert!(!varied.declares_real("n"));
        assert!(varied.check_domain_with_support(&n_real, &proof).is_none());
        assert!(varied.prove_domain(&n).is_none());
    }

    #[test]
    fn an_active_comparison_can_supply_its_finite_real_operand() {
        let x = ScalarDomain::Real.claim("x");
        let x_positive = Predicate::from(Comparison::new(
            RealForm::symbol("x"),
            Relation::Gt,
            &RealForm::default(),
        ));
        let y_integer = Predicate::Domain(ScalarDomain::Integer.claim("y"));
        let origin = PremiseOrigin::Lexical(3);
        let disjunction =
            Context::default().assuming_predicate_from(x_positive.clone().or(y_integer), origin);
        assert!(disjunction.prove_domain(&x).is_none());
        assert!(!disjunction.declares_real("x"));
        let mut projected = disjunction;
        projected.remove_point_facts(Some(&BTreeSet::from([Arc::from("y")])));
        assert!(!projected.declares_real("x"));

        let context = Context::default().assuming_predicate_from(x_positive.clone(), origin);
        let proof = context
            .prove_domain(&x)
            .expect("the asserted comparison needs a finite real x");
        let support = context.check_domain_with_support(&x, &proof).unwrap();
        let [used] = support.uses() else {
            panic!("expected one checked comparison")
        };
        assert_eq!(used.requirement(), &x_positive);
        assert_eq!(used.origin(), origin);
        assert!(
            context
                .assuming_predicate(Predicate::Domain(x).negate())
                .contradiction()
                .is_some()
        );
    }

    #[test]
    fn explicit_integer_types_discharge_the_same_domain_atom() {
        let n = ScalarDomain::Integer.claim("n");
        let atom = Predicate::Domain(n.clone());
        let origin = PremiseOrigin::Legacy(2);
        let context = Context::default().with_integer_from("n", origin);
        let evidence = context.prove_predicate(&atom).unwrap();
        let support = context
            .check_predicate_with_support(&atom, &evidence)
            .unwrap();
        let [used] = support.domain_uses() else {
            panic!("expected one checked declaration")
        };
        assert_eq!(used.claim(), &n);
        assert_eq!(used.origin(), origin);
        assert!(
            Context::default()
                .with_real("n")
                .prove_predicate(&atom)
                .is_none()
        );
    }
}
