//! Generalized measure proofs and rewrites through the ordinary Session API.

use rssn::api::Config;
use rssn::api::Session;
use rssn::deduction::AnalyticPredicate;
use rssn::deduction::Context;
use rssn::deduction::MeasureContract;
use rssn::deduction::MeasureIntegralCertificate;
use rssn::deduction::MeasureIntegralDecision;
use rssn::deduction::MeasureIntegralUnknown;
use rssn::deduction::Predicate;
use rssn::deduction::PremiseOrigin;
use rssn::deduction::ProductIntegralTheorem;

fn certificate(
    session: &Session,
    source: &str,
    config: &Config,
) -> Box<MeasureIntegralCertificate> {
    let source = session.parse(source).unwrap();
    let answer = session.explain_measure_integral(source, config).unwrap();
    let MeasureIntegralDecision::Proven(proof) = answer else {
        panic!("expected a measure proof, got {answer:?}");
    };
    assert!(
        session
            .check_measure_integral(source, config, &proof)
            .unwrap()
    );
    proof
}

#[test]
fn a_triangle_reverses_as_an_independent_product_with_a_guard() {
    let session = Session::new();
    let config = Config::new().symbolic();
    let source = "measure_integral(measure_integral(sqrt(x-y),y,measure_lebesgue(),0,x),x,measure_lebesgue(),0,1)";
    let proof = certificate(&session, source, &config);
    assert_eq!(proof.theorem(), ProductIntegralTheorem::Fubini);
    let reversed = session
        .parse(&format!("swap_measure_integrals({source})"))
        .unwrap();
    let swapped = session.compute(reversed, &config).unwrap();
    let rendered = swapped.term.to_string();
    assert!(!rendered.contains("swap_measure_integrals"), "{}", rendered);
    assert!(rendered.contains("measure_restrict"), "{}", rendered);
    assert!(matches!(
        session
            .explain_measure_integral(swapped.term, &config)
            .unwrap(),
        MeasureIntegralDecision::Proven(_)
    ));
}

#[test]
fn diagonal_fubini_checks_the_original_singularity_and_both_real_sides() {
    let session = Session::new();
    let config = Config::new().symbolic();
    let proof = certificate(
        &session,
        "measure_integral(measure_integral(1/sqrt(abs(x-y)),x,measure_lebesgue(),0,1),y,measure_lebesgue(),0,1)",
        &config,
    );
    assert_eq!(proof.theorem(), ProductIntegralTheorem::Fubini);
    assert!(
        proof
            .convergence_certificate()
            .unwrap()
            .affine_null_hyperplane()
            .is_some()
    );
    let one_side_missing = session.parse(
        "measure_integral(measure_integral(1/sqrt(x-y),x,measure_lebesgue(),0,1),y,measure_lebesgue(),0,1)").unwrap();
    assert!(
        !session
            .check_measure_integral(one_side_missing, &config, &proof)
            .unwrap()
    );
    assert!(matches!(
        session
            .explain_measure_integral(one_side_missing, &config)
            .unwrap(),
        MeasureIntegralDecision::Unknown(_)
    ));
}

#[test]
fn declared_and_rational_atomic_measures_use_the_new_contracts() {
    let session = Session::new();
    let config = Config::new().symbolic();
    let eligible = "measure_integral(measure_integral(x-y,x,measure_atomic(measure_atom(1/2,2)),0,1),y,measure_lebesgue(),0,1)";
    assert_eq!(
        certificate(&session, eligible, &config).theorem(),
        ProductIntegralTheorem::Fubini
    );
    let named =
        "measure_integral(measure_integral(1,x,measure_named(mu),0,1),y,measure_counting(),0,1)";
    let request = session.parse(named).unwrap();
    assert!(matches!(
        session.explain_measure_integral(request, &config).unwrap(),
        MeasureIntegralDecision::Unknown(MeasureIntegralUnknown::SigmaFinite(_))
    ));
    let premise = Predicate::Analytic(AnalyticPredicate::Measure(
        MeasureContract::SigmaFiniteBorel("mu".into()),
    ));
    let scope = config.clone().with_deduction(
        Context::default().assuming_predicate_from(premise, PremiseOrigin::Lexical(3)),
    );
    let proof = certificate(&session, named, &scope);
    assert_eq!(proof.theorem(), ProductIntegralTheorem::Tonelli);
    assert!(
        !session
            .check_measure_integral(request, &config, &proof)
            .unwrap()
    );
    let swapped = session
        .parse(&format!("swap_measure_integrals({named})"))
        .unwrap();
    let scoped = session.compute_with_support(swapped, &scope).unwrap();
    assert!(
        !scoped
            .answer
            .term
            .to_string()
            .contains("swap_measure_integrals")
    );
    let support = scoped
        .support
        .expect("checked measure rewrite has lexical support");
    assert!(
        support
            .premises
            .uses()
            .iter()
            .any(|entry| entry.origin() == PremiseOrigin::Lexical(3))
    );
    let guard = session
        .parse("assumption_measure_sigma_finite(mu)")
        .unwrap();
    assert_eq!(
        session.compute(guard, &scope).unwrap().term.to_string(),
        "true"
    );
}

#[test]
fn weighted_related_crossings_replay_over_lebesgue_and_counting_coordinates() {
    let session = Session::new();
    let config = Config::new().symbolic();
    let source = concat!(
        "measure_integral(measure_integral(measure_integral(",
        "1/sqrt(abs(x*(x-y)*(x+y))),x,",
        "measure_weighted(measure_restrict(measure_weighted(measure_lebesgue(),1+x^2),le(x,y)),",
        "exp(-((x-y)^2+k^2))),-1,1),y,measure_lebesgue(),-1,1),k,",
        "measure_weighted(measure_counting(),1+k^2),-1,1)"
    );
    let proof = certificate(&session, source, &config);
    assert_eq!(proof.theorem(), ProductIntegralTheorem::Fubini);
    let convergence = proof.convergence_certificate().unwrap();
    assert_eq!(convergence.joint_transverse_rank(), Some(2));
    assert_eq!(convergence.null_charts().len(), 3);
    let swap = session
        .parse(&format!("swap_measure_integrals({source})"))
        .unwrap();
    let answer = session.compute(swap, &config).unwrap().term;
    let text = answer.to_string();
    assert!(!text.contains("swap_measure_integrals"), "{text}");
    assert_eq!(text.matches("measure_weighted").count(), 3, "{text}");
    assert!(text.contains("measure_restrict"), "{text}");
    let MeasureIntegralDecision::Proven(replayed) =
        session.explain_measure_integral(answer, &config).unwrap()
    else {
        panic!("expected a certified reversal: {text}");
    };
    assert!(
        session
            .check_measure_integral(answer, &config, &replayed)
            .unwrap()
    );
}

#[test]
fn a_positive_density_cannot_hide_a_divergent_counting_slice() {
    let session = Session::new();
    let config = Config::new().symbolic();
    let source = concat!(
        "measure_integral(measure_integral(1/(cbrt(abs(x-k))^2*cbrt(abs(x+k))^2),x,",
        "measure_weighted(measure_lebesgue(),exp(-(x+k)^2)),-1,1),k,measure_counting(),-1,1)"
    );
    let term = session.parse(source).unwrap();
    assert!(matches!(
        session.explain_measure_integral(term, &config).unwrap(),
        MeasureIntegralDecision::Unknown(MeasureIntegralUnknown::Integrability)
    ));
    // The k=0 atom leaves a positive multiple of |x|^(-4/3).
    let swap = session
        .parse(&format!("swap_measure_integrals({source})"))
        .unwrap();
    assert!(
        session
            .compute(swap, &config)
            .unwrap()
            .term
            .to_string()
            .contains("swap_measure_integrals")
    );
}

#[test]
fn reversing_weights_preserves_a_free_name_shared_with_the_old_inner_binder() {
    let session = Session::new();
    let config = Config::new()
        .symbolic()
        .with_deduction(Context::default().with_real("x"));
    let source = "measure_integral(measure_integral(1+x^2,x,measure_lebesgue(),0,1),y,measure_weighted(measure_counting(),exp(-x^2)),0,1)";
    assert_eq!(
        certificate(&session, source, &config).theorem(),
        ProductIntegralTheorem::Fubini
    );
    let swap = session
        .parse(&format!("swap_measure_integrals({source})"))
        .unwrap();
    let answer = session.compute(swap, &config).unwrap().term;
    assert!(!answer.to_string().contains("swap_measure_integrals"));
    assert_eq!(answer.free_symbols(), vec!["x".to_owned()]);
    let MeasureIntegralDecision::Proven(replayed) =
        session.explain_measure_integral(answer, &config).unwrap()
    else {
        panic!("expected a replayable reversed term");
    };
    assert!(
        session
            .check_measure_integral(answer, &config, &replayed)
            .unwrap()
    );
}

#[test]
fn exact_reciprocal_half_powers_preserve_the_two_real_sides() {
    let session = Session::new();
    let config = Config::new().symbolic();
    let request = "measure_integral(measure_integral(abs(x-y)^(-1/2),x,measure_lebesgue(),0,1),y,measure_lebesgue(),0,1)";
    assert_eq!(
        certificate(&session, request, &config).theorem(),
        ProductIntegralTheorem::Fubini
    );
    let unguarded = session.parse("measure_integral(measure_integral((x-y)^(-1/2),x,measure_lebesgue(),0,1),y,measure_lebesgue(),0,1)").unwrap();
    assert!(matches!(
        session
            .explain_measure_integral(unguarded, &config)
            .unwrap(),
        MeasureIntegralDecision::Unknown(MeasureIntegralUnknown::Integrability)
    ));
}

#[test]
fn nonlinear_crossing_reverses_and_replays_its_local_charts() {
    let session = Session::new();
    let config = Config::new().symbolic();
    let source = "measure_integral(measure_integral(1/sqrt(abs((x^2+y^2-2)*(x^2-y^2))),x,measure_lebesgue(),1/2,3/2),y,measure_lebesgue(),1/2,3/2)";
    let proof = certificate(&session, source, &config);
    assert!(
        proof
            .polynomial_charts()
            .iter()
            .any(|chart| chart.coordinates().len() == 2)
    );
    let request = session
        .parse(&format!("swap_measure_integrals({source})"))
        .unwrap();
    let output = session.compute(request, &config).unwrap().term;
    assert!(!output.to_string().contains("swap_measure_integrals"));
    let MeasureIntegralDecision::Proven(checked) =
        session.explain_measure_integral(output, &config).unwrap()
    else {
        panic!("the reversed crossing lost its certificate: {output}");
    };
    assert!(
        checked
            .polynomial_charts()
            .iter()
            .any(|chart| chart.coordinates().len() == 2)
    );
    assert!(
        session
            .check_measure_integral(output, &config, &checked)
            .unwrap()
    );
}

#[test]
fn a_weighted_curved_region_excludes_the_divergent_tangency_in_source() {
    let session = Session::new();
    let config = Config::new().symbolic();
    let make = |measure| {
        format!(
            "measure_integral(measure_integral(1/(sqrt(abs(y*(y-x^2)))*cbrt(abs(y*(y-x^2)))),x,{measure},-1,1),y,measure_lebesgue(),-1,1)"
        )
    };
    let weighted = "measure_weighted(measure_lebesgue(),exp(-((x-y)^2)))";
    let unrestricted = session.parse(&make(weighted)).unwrap();
    assert!(matches!(
        session
            .explain_measure_integral(unrestricted, &config)
            .unwrap(),
        MeasureIntegralDecision::Unknown(MeasureIntegralUnknown::Integrability)
    ));
    let region = format!("measure_restrict({weighted},gt(x^2+y^2,1/16))");
    let proof = certificate(&session, &make(&region), &config);
    assert_eq!(proof.theorem(), ProductIntegralTheorem::Fubini);
    assert!(!proof.polynomial_charts().is_empty());
    assert!(
        !session
            .check_measure_integral(unrestricted, &config, &proof)
            .unwrap()
    );
}
