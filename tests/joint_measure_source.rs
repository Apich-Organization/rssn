//! Joint laws, conditional measures and replay through the Session grammar.

use rssn::api::Config;
use rssn::api::Session;
use rssn::deduction::DisintegratedIntegralDecision;
use rssn::deduction::DisintegratedIntegralUnknown;
use rssn::deduction::DisintegrationUnknown;
use rssn::deduction::KernelVersion;
use rssn::deduction::ProductIntegralTheorem;
use rssn::deduction::Rational;

const SOURCE: &str = concat!(
    "joint_label_integral(joint_observation_given_label(x*y,y),x,",
    "finite_joint_measure(0,3,",
    "measure_fiber(0,t,measure_restrict(measure_lebesgue(),le(t,2))),",
    "measure_fiber(1,t,measure_restrict(measure_weighted(measure_lebesgue(),2),ge(t,1))),",
    "measure_fiber(0,t,measure_atomic(measure_atom(1,2))),",
    "measure_fiber(1,t,measure_atomic(measure_atom(1,1)))))"
);

#[test]
fn the_source_reversal_uses_the_posterior_and_replays_both_orientations() {
    let session = Session::new();
    let config = Config::new().symbolic();
    let original = session.parse(SOURCE).unwrap();
    let DisintegratedIntegralDecision::Proven(proof) = session
        .explain_disintegrated_integral(original, &config)
        .unwrap()
    else {
        panic!("expected checked input")
    };
    assert_eq!(proof.theorem(), ProductIntegralTheorem::Fubini);
    assert!(
        session
            .check_disintegrated_integral(original, &config, &proof)
            .unwrap()
    );
    let KernelVersion::OnSupport(kernel) = proof
        .disintegration()
        .posterior_at(&Rational::from_integer(1.into()))
    else {
        panic!("positive observation atom")
    };
    assert_eq!(kernel[0].weight, Rational::new(2.into(), 3.into()));
    let swap = session
        .parse(&format!("swap_measure_integrals({SOURCE})"))
        .unwrap();
    let reverse = session.compute(swap, &config).unwrap().term;
    assert_eq!(reverse.op_name().as_ref(), "joint_observation_integral");
    assert_eq!(
        reverse.children()[0].op_name().as_ref(),
        "joint_label_posterior"
    );
    assert!(reverse.free_symbols().is_empty());
    assert!(
        session
            .check_disintegrated_integral(reverse, &config, &proof)
            .unwrap()
    );
    let changed = session
        .parse(&SOURCE.replace("measure_atom(1,2)", "measure_atom(1,3)"))
        .unwrap();
    assert!(
        !session
            .check_disintegrated_integral(changed, &config, &proof)
            .unwrap()
    );
}

#[test]
fn a_named_fiber_with_no_sigma_finiteness_cannot_be_reordered() {
    let session = Session::new();
    let config = Config::new().symbolic();
    let source = "joint_label_integral(joint_observation_given_label(x*y,y),x,finite_joint_measure(0,1,measure_fiber(0,t,measure_named(missing))))";
    let original = session.parse(source).unwrap();
    assert!(matches!(
        session
            .explain_disintegrated_integral(original, &config)
            .unwrap(),
        DisintegratedIntegralDecision::Unknown(DisintegratedIntegralUnknown::Disintegration(
            DisintegrationUnknown::SigmaFinite(_)
        ))
    ));
    let swap = session
        .parse(&format!("swap_measure_integrals({source})"))
        .unwrap();
    assert_eq!(
        session
            .compute(swap, &config)
            .unwrap()
            .term
            .op_name()
            .as_ref(),
        "swap_measure_integrals"
    );
}
