//! Scalar-domain premises through the public Session and exact runtime selector.

use rssn::api::ComputeError;
use rssn::api::Config;
use rssn::api::Session;
use rssn::deduction::Context;
use rssn::deduction::Predicate;
use rssn::deduction::PremiseOrigin;
use rssn::deduction::ScalarDomain;

#[test]
fn exact_domain_atoms_distinguish_absence_and_nonfinite_binary64() {
    let session = Session::new();
    let selector = session.parse("assumption_real(x)").unwrap();
    assert_eq!(selector.eval_exact_predicate(&[]), None);
    for input in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
        assert_eq!(selector.eval_exact_predicate(&[("x", input)]), Some(false));
    }
    let mixed = session
        .parse("exact_ite(or(assumption_integer(x),assumption_real(y)),17,23)")
        .unwrap();
    assert_eq!(mixed.eval(&[("x", 2.0)]), Some(17.0));
    assert_eq!(mixed.eval(&[("x", -0.0)]), Some(17.0));
    assert_eq!(mixed.eval(&[("x", 2.5)]), None);
    assert_eq!(mixed.eval(&[("x", 2.5), ("y", f64::INFINITY)]), Some(23.0));
    let exact = session
        .parse("exact_ite(assumption_integer((x+1)/2),17,23)")
        .unwrap();
    assert_eq!(exact.eval(&[("x", 18_014_398_509_481_984.0)]), Some(23.0));
    assert_eq!(exact.eval(&[("x", 3.0)]), Some(17.0));
    assert_eq!(exact.eval(&[]), None);
}

#[test]
fn typed_integer_formula_proves_a_normal_rule_and_remains_a_numeric_obligation() {
    let session = Session::new();
    let floor = session.parse("floor(n)").unwrap();
    let other = Predicate::Domain(ScalarDomain::Integer.claim("m"));
    let n = Predicate::Domain(ScalarDomain::Integer.claim("n"));
    let intact = Context::default()
        .assuming_predicate_from(n.clone().and(other.clone()), PremiseOrigin::Lexical(2));
    let isolated =
        Context::default().assuming_predicate_from(n.clone().or(other), PremiseOrigin::Lexical(2));
    let result = session
        .compute_with_support(floor, &Config::new().with_deduction(intact.clone()))
        .unwrap();
    assert_eq!(result.answer.term.id(), session.parse("n").unwrap().id());
    let trace = result.support.unwrap();
    assert!(
        trace
            .premises
            .uses()
            .iter()
            .any(|used| used.requirement() == &n && used.origin() == PremiseOrigin::Lexical(2))
    );
    let unknown = session
        .compute(floor, &Config::new().with_deduction(isolated))
        .unwrap();
    assert_eq!(unknown.term.op_name().as_ref(), "floor");

    let numeric = Config::new().with_deduction(intact).numeric(1e-10);
    assert!(matches!(
        session.compute(floor, &numeric),
        Err(ComputeError::Domain(_))
    ));
    assert!(matches!(
        session.compute(floor, &numeric.clone().bind("n", 4.5)),
        Err(ComputeError::Domain(_))
    ));
    assert_eq!(
        session
            .compute(floor, &numeric.bind("n", 4.0))
            .unwrap()
            .value,
        Some(4.0)
    );
}

#[test]
fn a_present_nonfinite_binding_can_establish_a_negated_real_premise() {
    let session = Session::new();
    let query = session
        .parse("exact_ite(assumption_real(x),17,23)")
        .unwrap();
    let claim = Predicate::Domain(ScalarDomain::Real.claim("x")).negate();
    let context = Context::default().assuming_predicate(claim);
    let config = Config::new().with_deduction(context).numeric(1e-10);
    assert!(matches!(
        session.compute(query, &config),
        Err(ComputeError::Domain(_))
    ));
    assert!(matches!(
        session.compute(query, &config.clone().bind("x", 0.0)),
        Err(ComputeError::Domain(_))
    ));
    assert_eq!(
        session
            .compute(query, &config.bind("x", f64::INFINITY))
            .unwrap()
            .value,
        Some(23.0)
    );
}
