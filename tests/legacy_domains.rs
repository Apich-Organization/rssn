//! Public request coverage of the scoped compatibility for old scalar facts.

use std::sync::Arc;

use rssn::api::ComputeError;
use rssn::api::Config;
use rssn::api::Session;
use rssn::deduction::Comparison;
use rssn::deduction::Context;
use rssn::deduction::DomainClaim;
use rssn::deduction::PremiseOrigin;
use rssn::deduction::Rational;
use rssn::deduction::RealForm;
use rssn::deduction::Relation;
use rssn::graph::Facts;

#[test]
fn legacy_numeric_validation_accumulates_declarations_and_respects_request_scope() {
    let session = Session::new();
    let root = session.parse("sqrt(x^2)-x").expect("valid expression");
    let integer = session.parse("floor(n)-n").expect("valid expression");
    let binder = session
        .parse("defint(sqrt(x^2),x,-1,0)")
        .expect("valid integral");
    let config = Config::new()
        .numeric(1e-10)
        .assume("x", Facts::POSITIVE)
        .assume("x", Facts::REAL)
        .assume("n", Facts::INTEGER)
        .assume("n", Facts::REAL);
    assert_eq!(
        session
            .compute(root, &config)
            .expect("closed legacy request")
            .value,
        Some(0.0)
    );
    assert_eq!(
        session
            .compute(integer, &config)
            .expect("closed integer request")
            .value,
        Some(0.0)
    );

    let conflicting = config.clone().bind("x", -2.0).bind("n", 1.5);
    assert!(matches!(
        session.compute(root, &conflicting),
        Err(ComputeError::Domain(_))
    ));
    let results = session.compute_all(&[root, integer, binder], &conflicting);
    assert!(matches!(results[0], Err(ComputeError::Domain(_))));
    assert!(matches!(results[1], Err(ComputeError::Domain(_))));
    assert_eq!(
        results[2]
            .as_ref()
            .expect("binder does not consult the supplied x")
            .value,
        Some(0.5)
    );

    let replaced = conflicting.bind("x", 2.0).bind("n", 3.0);
    assert_eq!(
        session
            .compute(root, &replaced)
            .expect("latest x binding")
            .value,
        Some(0.0)
    );
    assert_eq!(
        session
            .compute(integer, &replaced)
            .expect("latest n binding")
            .value,
        Some(0.0)
    );
}

#[test]
fn independent_legacy_sign_sources_are_preserved_by_checked_replay() {
    let session = Session::new();
    let query = session.parse("gt(x,0)").expect("valid comparison");
    let config = Config::new()
        .assume("x", Facts::NONNEGATIVE)
        .assume("x", Facts::NONZERO);
    let scoped = session
        .compute_with_support(query, &config)
        .expect("checked comparison");
    let support = scoped.support.expect("comparison explanation");
    let sources = support
        .premises
        .uses()
        .iter()
        .map(|used| used.origin())
        .collect::<Vec<_>>();
    assert!(sources.contains(&PremiseOrigin::Legacy(0)));
    assert!(sources.contains(&PremiseOrigin::Legacy(1)));
    assert!(support.real_inputs.contains("x"));
}

#[test]
fn integer_membership_has_the_same_proof_boundary_for_legacy_and_typed_callers() {
    let session = Session::new();
    let floor = session.parse("floor(n)").expect("valid expression");
    let n = session.parse("n").expect("valid symbol");
    let symbol = Arc::from("n");
    let claim = DomainClaim::Integer(Arc::clone(&symbol));
    let origin = PremiseOrigin::Lexical(12);
    let context = Context::default().with_integer_from(Arc::clone(&symbol), origin);
    let proof = context.prove_domain(&claim).expect("integer certificate");
    let typed = Config::new().with_deduction(context.clone());
    let legacy = Config::new().assume("n", Facts::INTEGER);
    for (config, provenance) in [(&legacy, PremiseOrigin::Legacy(0)), (&typed, origin)] {
        let result = session
            .compute_with_support(floor, config)
            .expect("integer floor");
        assert_eq!(result.answer.term.id(), n.id());
        let support = result.support.expect("floor equality explanation");
        let [used] = support.premises.domain_uses() else {
            panic!("expected one domain premise")
        };
        assert_eq!(used.claim(), &claim);
        assert_eq!(used.origin(), provenance);
    }
    let independent = Context::default().with_real(Arc::clone(&symbol));
    assert!(
        independent
            .check_domain_with_support(&claim, &proof)
            .is_none()
    );
    assert!(
        context
            .check_domain_with_support(&DomainClaim::NonZero(symbol), &proof)
            .is_none()
    );
    let numeric = typed.numeric(1e-10);
    assert!(matches!(
        session.compute(floor, &numeric),
        Err(ComputeError::Domain(_))
    ));
    assert!(matches!(
        session.compute(floor, &numeric.clone().bind("n", 1.5)),
        Err(ComputeError::Domain(_))
    ));
    assert_eq!(
        session
            .compute(floor, &numeric.bind("n", 3.0))
            .expect("integer binding")
            .value,
        Some(3.0)
    );
}

#[test]
fn nonzero_by_itself_does_not_make_an_exact_real_or_remove_ieee_infinity() {
    let session = Session::new();
    let ordered = session.parse("gt(z^2,-1)").expect("valid comparison");
    let config = Config::new().assume("z", Facts::NONZERO);
    let scoped = session
        .compute_with_support(ordered, &config)
        .expect("symbolic answer");
    assert_eq!(scoped.answer.term.op_name().as_ref(), "gt");

    let atan = session.parse("atan(z)").expect("valid expression");
    let numeric = config.numeric(1e-10);
    let infinity = numeric.clone().bind("z", f64::INFINITY);
    let result = session
        .compute(atan, &infinity)
        .expect("scalar nonzero permits infinity");
    let value = result.value.expect("finite angle");
    assert!((value - std::f64::consts::FRAC_PI_2).abs() < 1e-12);
    for invalid in [0.0, -0.0, f64::NAN] {
        assert!(matches!(
            session.compute(atan, &numeric.clone().bind("z", invalid)),
            Err(ComputeError::Domain(_))
        ));
    }
    assert!(matches!(
        session.compute(atan, &infinity.assume("z", Facts::REAL)),
        Err(ComputeError::Domain(_))
    ));

    let exact = RealForm::symbol("z");
    let typed = Context::default().with_real("z").assuming(Comparison::new(
        exact,
        Relation::Ne,
        &RealForm::constant(Rational::default()),
    ));
    let goal = DomainClaim::NonZero(Arc::from("z"));
    let proof = typed
        .prove_domain(&goal)
        .expect("exact disequality implies scalar nonzero");
    let support = typed
        .check_domain_with_support(&goal, &proof)
        .expect("check scalar nonzero");
    assert_eq!(support.uses().len(), 1);
    assert!(support.domain_uses().is_empty());
}
