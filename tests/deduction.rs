//! Verified mathematics through the public symbolic session.

use rssn::api::ComputeError;
use rssn::api::Config;
use rssn::api::Session;
use rssn::deduction::AnalyticPredicate;
use rssn::deduction::Comparison;
use rssn::deduction::ComposedInterchangeDecision;
use rssn::deduction::ComposedInterchangeRequirement;
use rssn::deduction::Context;
use rssn::deduction::GeometricMajorant;
use rssn::deduction::GeometricSeriesInterchangeDecision;
use rssn::deduction::GeometricSeriesInterchangeRequirement;
use rssn::deduction::IntegralInterchangeDecision;
use rssn::deduction::InterchangeRequirement;
use rssn::deduction::Predicate;
use rssn::deduction::PremiseOrigin;
use rssn::deduction::Rational;
use rssn::deduction::RealForm;
use rssn::deduction::RectangularInterchangeDecision;
use rssn::deduction::RegularityRequirement;
use rssn::deduction::Relation;
use rssn::deduction::SeriesInterchangeDecision;
use rssn::deduction::SeriesInterchangeRequirement;
use rssn::graph::Facts;
use rssn::graph::RuleSet;

#[test]
fn returned_lemmas_keep_source_provenance_and_cannot_create_new_premises() {
    let subject = RealForm::symbol("checked_argument");
    let zero = RealForm::default();
    let declared: Predicate = Comparison::new(subject.clone(), Relation::Gt, &zero).into();
    let conclusion: Predicate = Comparison::new(subject, Relation::Ne, &zero).into();
    let original =
        Context::default().assuming_predicate_from(declared.clone(), PremiseOrigin::Lexical(8));
    let proof = original
        .prove_predicate(&conclusion)
        .expect("positive implies nonzero");
    let receipt = original
        .checked_lemma(conclusion.clone(), proof)
        .expect("proof replay");

    let mut import = Context::default();
    assert!(!import.retain_lemma(receipt.clone()));
    assert!(import.prove_predicate(&conclusion).is_none());
    let mut import =
        Context::default().assuming_predicate_from(declared, PremiseOrigin::Lexical(9));
    assert!(import.retain_lemma(receipt));
    let proof = import.prove_predicate(&conclusion).expect("recalled proof");
    let support = import
        .check_predicate_with_support(&conclusion, &proof)
        .unwrap();
    assert_eq!(support.uses()[0].origin(), PremiseOrigin::Lexical(9));
    assert_eq!(import.assumptions().len(), 1);
}

#[test]
fn consumes_c1_for_fixed_bounds_on_the_public_symbolic_entry() {
    let session = Session::new();
    let fixed = session
        .parse("diff(defint(f(x,t),t,0,1),x)")
        .expect("valid integral");
    let moving = session
        .parse("diff(defint(f(x,t),t,0,x),x)")
        .expect("valid integral");
    let config = Config::new();
    let context = Context::default().with_real("x").with_c1_binary("f");
    let scoped = config.clone().with_deduction(context);
    let ordinary = session
        .compute(fixed, &config)
        .expect("ordinary symbolic query");
    assert_eq!(ordinary.term.op_name().as_ref(), "diff");
    let verified = session
        .compute(fixed, &scoped)
        .expect("symbolic query with C1");
    assert_eq!(verified.term.op_name().as_ref(), "defint");
    let moving = session
        .compute(moving, &scoped)
        .expect("moving-bound query");
    assert_eq!(moving.term.op_name().as_ref(), "diff");
}

#[test]
fn explains_missing_hypotheses_and_genuine_limit_dependence() {
    let session = Session::new();
    let ordinary = Config::new();
    let query = session
        .parse("diff(defint(f(x,t),t,a-a,1),x)")
        .expect("valid integral");
    let explain = |term, options| {
        session
            .explain_integral_interchange(term, options)
            .expect("valid query")
    };
    assert_eq!(
        explain(query, &ordinary),
        IntegralInterchangeDecision::Missing(vec![
            InterchangeRequirement::ContinuouslyDifferentiable("f".into()),
            InterchangeRequirement::RealScalar("a".into()),
            InterchangeRequirement::RealScalar("x".into()),
        ])
    );
    let context = Context::default()
        .with_real("x")
        .with_real("a")
        .with_c1_binary("f");
    let scoped = ordinary.clone().with_deduction(context.clone());
    let IntegralInterchangeDecision::Proven(certificate) = explain(query, &scoped) else {
        panic!("fixed compact interval");
    };
    assert!(context.check_integral_interchange(certificate.claim(), &certificate));
    assert!(
        !Context::default()
            .with_real("x")
            .with_c1_binary("f")
            .check_integral_interchange(certificate.claim(), &certificate)
    );

    let moving = session
        .parse("diff(defint(f(x,t),t,0,x),x)")
        .expect("valid integral");
    assert_eq!(
        explain(moving, &scoped),
        IntegralInterchangeDecision::Missing(vec![InterchangeRequirement::FixedBounds])
    );
    let unknown = session
        .parse("diff(defint(f(x,t),t,0,exp(a)),x)")
        .expect("valid integral");
    assert_eq!(
        explain(unknown, &scoped),
        IntegralInterchangeDecision::UnsupportedBounds
    );
}

#[test]
fn scoped_facts_do_not_cross_a_same_named_binder() {
    let session = Session::new();
    let context = Context::default().assuming(Comparison::new(
        RealForm::symbol("x"),
        Relation::Gt,
        &RealForm::default(),
    ));
    let config = Config::new().with_deduction(context);
    let query = session
        .parse("defint(sqrt(x^2),x,-1,0) + sqrt(x^2)")
        .expect("valid integral");
    let answer = session.compute(query, &config).expect("scoped answer");
    let evaluated = session
        .compute(answer.term, &Config::new().numeric(1e-10).bind("x", 2.0))
        .expect("numeric result");
    assert_eq!(evaluated.value, Some(2.5));

    let unresolved = session.parse("defint(f(x),x,a,b)").expect("valid integral");
    assert_eq!(
        session
            .compute(unresolved, &config)
            .expect("symbolic result")
            .term
            .to_string(),
        unresolved.to_string(),
    );
}

#[test]
fn pointwise_assumptions_do_not_prove_a_neighborhood_identity() {
    let session = Session::new();
    let context = Context::default()
        .assuming(Comparison::new(
            RealForm::symbol("x"),
            Relation::Ge,
            &RealForm::default(),
        ))
        .assuming(Comparison::new(
            RealForm::symbol("y"),
            Relation::Gt,
            &RealForm::default(),
        ));
    let config = Config::new().with_deduction(context);
    for source in ["diff(sqrt(x^2),x)", "diff(sqrt(x^2),x+sin(0))"] {
        let query = session.parse(source).expect("valid derivative");
        let result = session.compute(query, &config).expect("scoped answer");
        assert_ne!(result.term.to_string(), "1", "{source}");
    }

    let derived_coordinate = session
        .parse("diff(x^2,x+sin(0))")
        .expect("valid derivative");
    let result = session
        .compute(derived_coordinate, &config)
        .expect("derivative with a derived coordinate");
    assert_eq!(result.term.eval(&[("x", 2.0)]), Some(4.0));

    let independent = session
        .parse("diff(x*sqrt(y^2),x)")
        .expect("derivative with an independent parameter");
    let result = session
        .compute(independent, &config)
        .expect("scoped answer");
    assert_eq!(result.term.to_string(), "y");
}

#[test]
fn legacy_assumptions_respect_binding_and_derived_integral_coordinates() {
    let session = Session::new();
    let config = Config::new().assume("x", Facts::POSITIVE);
    for source in [
        "defint(sqrt(x^2),x,-1,0)",
        "action(sqrt(x^2),y(x),0,x,-1,0)",
    ] {
        let query = session.parse(source).expect("valid integral");
        let result = session.compute(query, &config).expect("scoped answer");
        assert_eq!(result.value, Some(0.5), "{source}: {}", result.term);
    }
}

#[test]
fn defined_operators_expose_binding_and_variation_before_scoped_search() {
    let definitions = RuleSet::new("scoped-definitions", |installer| {
        installer.define(&[
            "area(f, k, a, b) := defint(f, k, a, b)",
            "size(f, k, a, b) := area(abs(f), k, a, b)",
            "slope(f, k) := diff(f, k)",
            "literal_area(f) := defint(f*j, j, 0, 1)",
        ])
    })
    .needs(rssn::rules::calculus());
    let session =
        Session::with_rules(std::slice::from_ref(&definitions)).expect("operators install");
    let base = Config::empty().with(definitions);
    let x = RealForm::symbol("x");
    let assumption = Comparison::new(x, Relation::Ge, &RealForm::default());
    let scoped = base
        .clone()
        .with_deduction(Context::default().assuming(assumption));

    let area = session.parse("size(x,x,a,b)").expect("defined wrapper");
    let result = session.compute(area, &scoped).expect("symbolic area");
    let numeric = base.clone().numeric(1e-10).bind("a", -1.0).bind("b", 0.0);
    let expected = session
        .compute(result.term, &numeric)
        .expect("numerical area");
    assert!(
        (expected.value.expect("integral value") - 0.5).abs() < 1e-8,
        "{}",
        result.term
    );

    let slope = session
        .parse("slope(sqrt(x^2),x)")
        .expect("defined derivative");
    let result = session
        .compute(slope, &scoped)
        .expect("symbolic derivative");
    assert_ne!(result.term.to_string(), "1");

    // The literal binder in the definition does not capture an argument's
    // same-named free symbol, even on the ordinary equation path.
    let literal = session.parse("literal_area(j)").expect("literal binder");
    let result = session.compute(literal, &base).expect("closed form");
    assert_eq!(result.term.eval(&[("j", 6.0)]), Some(3.0));
}

#[test]
fn lexical_definition_expansion_preserves_free_symbols_inside_integrals() {
    let definitions = RuleSet::new("lexical-definitions", |installer| {
        installer.define(&[
            "outside() := x",
            "nested() := defint(outside()+x,x,0,1)",
            "dynamic(v) := defint(x+v,v,0,1)",
            "area(f,v) := defint(f,v,0,1)",
        ])
    })
    .needs(rssn::rules::calculus());
    let session =
        Session::with_rules(std::slice::from_ref(&definitions)).expect("operators install");
    let ordinary = Config::empty().with(definitions);
    let scoped = ordinary
        .clone()
        .with_deduction(Context::default().with_real("x"));
    for config in [ordinary, scoped] {
        for (request, expected) in [
            ("defint(outside(),x,0,1)", 6.0),
            ("nested()", 6.5),
            ("dynamic(x)", 6.5),
            ("area(x,x)", 0.5),
        ] {
            let term = session.parse(request).expect("valid integral");
            let answer = session.compute(term, &config).expect("symbolic integral");
            assert_eq!(answer.term.eval(&[("x", 6.0)]), Some(expected), "{request}");
        }
    }
}

#[test]
fn numeric_validation_uses_each_requests_effective_free_scope() {
    let session = Session::new();
    let integral = session
        .parse("defint(sqrt(x^2),x,-1,0)")
        .expect("bound variable");
    let free = session.parse("sqrt(x^2)").expect("free variable");
    let positive =
        |name| Comparison::new(RealForm::symbol(name), Relation::Gt, &RealForm::default());
    let context = Context::default()
        .assuming_predicate(Predicate::from(positive("x")).and(positive("unused").into()));
    let scoped = Config::new().numeric(1e-10).with_deduction(context);
    let answers = session.compute_all(&[integral, free], &scoped);
    assert_eq!(
        answers[0]
            .as_ref()
            .expect("bound premise is irrelevant")
            .value,
        Some(0.5)
    );
    assert!(matches!(answers[1], Err(ComputeError::Domain(_))));
    assert_eq!(
        session
            .compute(free, &scoped.clone().bind("x", 2.0))
            .expect("only the relevant conjunct needs a binding")
            .value,
        Some(2.0)
    );
    assert!(matches!(
        session.compute(free, &scoped.bind("x", -2.0)),
        Err(ComputeError::Domain(_))
    ));

    let linked = Context::default()
        .assuming(Comparison::new(
            RealForm::symbol("x"),
            Relation::Gt,
            &RealForm::symbol("y"),
        ))
        .assuming(positive("y"));
    let linked = Config::new()
        .numeric(1e-10)
        .with_deduction(linked)
        .bind("x", 3.0);
    assert!(matches!(
        session.compute(free, &linked),
        Err(ComputeError::Domain(_))
    ));
    assert!(matches!(
        session.compute(free, &linked.clone().bind("y", 4.0)),
        Err(ComputeError::Domain(_))
    ));
    assert_eq!(
        session
            .compute(free, &linked.bind("y", 2.0))
            .expect("connected premises hold")
            .value,
        Some(3.0)
    );

    let active = Config::new()
        .numeric(1e-10)
        .with_deduction(Context::default().assuming(positive("x")));
    let conditional = session
        .parse("ite(gt(k,0),1,sqrt(x^2))")
        .expect("piecewise request");
    assert_eq!(
        session
            .compute(conditional, &active.clone().bind("k", 1.0))
            .expect("the inactive arm does not use x")
            .value,
        Some(1.0)
    );
    assert!(matches!(
        session.compute(conditional, &active.clone().bind("k", -1.0)),
        Err(ComputeError::Domain(_))
    ));
    let varying = session
        .parse("defint(ite(gt(k,0),sqrt(x^2),0),k,-1,1)")
        .expect("varying selector");
    assert!(matches!(
        session.compute(varying, &active.bind("k", -1.0)),
        Err(ComputeError::Domain(_))
    ));

    let legacy = Config::new().numeric(1e-10).assume("x", Facts::POSITIVE);
    assert_eq!(
        session
            .compute(integral, &legacy)
            .expect("legacy binder compatibility")
            .value,
        Some(0.5)
    );
    let zero = session
        .parse("sqrt(x^2)-x")
        .expect("closed under a legacy declaration");
    assert_eq!(
        session
            .compute(zero, &legacy)
            .expect("no numeric binding is needed")
            .value,
        Some(0.0)
    );
    assert!(matches!(
        session.compute(free, &legacy.bind("x", -2.0)),
        Err(ComputeError::Domain(_))
    ));
}

#[test]
fn piecewise_branches_rewrite_in_isolated_scopes() {
    let session = Session::new();
    let config = Config::new().with_deduction(Context::default().with_real("x"));
    let request = session
        .parse("exact_ite(gt(x,0),sqrt(x^2),5+sqrt(x^2))")
        .expect("piecewise request");
    let answer = session.compute(request, &config).expect("symbolic result");
    let text = answer.term.to_string();
    assert_eq!(answer.term.op_name().as_ref(), "exact_ite");
    assert!(!text.contains("sqrt"), "{text}");
    assert_eq!(answer.term.children()[1].to_string(), "x", "{text}");
    for (number, expected) in [(2.0, 2.0), (-2.0, 7.0)] {
        let result = session
            .compute(answer.term, &Config::new().numeric(1e-10).bind("x", number))
            .expect("numeric result");
        assert_eq!(result.value, Some(expected));
    }
    let outside = session.parse("sqrt(x^2)").expect("standalone term");
    let outside = session.compute(outside, &config).expect("ordinary result");
    assert_ne!(outside.term.to_string(), "x");
    assert_ne!(outside.term.to_string(), "-x");
}

#[test]
fn numeric_refinements_are_lazy_and_replay_exact_guards() {
    let session = Session::new();
    let piecewise = session.parse("ite(gt(x,0),3,missing(y))").unwrap();
    assert_eq!(piecewise.eval(&[("x", 2.0)]), Some(3.0));
    assert_eq!(piecewise.eval(&[("x", -2.0)]), None);

    let refinement = session.parse("guarded(gt(x+1,x),19,23)").unwrap();
    assert_eq!(refinement.eval(&[("x", 1e30)]), Some(19.0));
    assert_eq!(refinement.eval(&[("x", f64::INFINITY)]), Some(23.0));
    assert_eq!(refinement.eval(&[]), Some(23.0));

    let compound = session
        .parse("guarded(gt(x,0),missing(y),defint(t,t,0,2))")
        .unwrap();
    let result = session
        .compute(compound, &Config::new().numeric(1e-10))
        .unwrap();
    assert_eq!(result.value, Some(2.0));
}

#[test]
fn piecewise_numeric_selection_respects_the_declared_condition_model() {
    let session = Session::new();
    let ieee = session.parse("ite(gt(x+1,y),17,23)").unwrap();
    let exact = session.parse("exact_ite(gt(x+1,y),17,23)").unwrap();
    let bindings = [("x", 1e30), ("y", 1e30)];
    let options = Config::new().numeric(1e-10).bind("x", 1e30).bind("y", 1e30);
    for (term, expected) in [(ieee, 23.0), (exact, 17.0)] {
        assert_eq!(term.eval(&bindings), Some(expected));
        assert_eq!(
            session.compute(term, &options).unwrap().value,
            Some(expected)
        );
    }
    let strict = session.parse("ite(gt(k+1,k),17,23)").unwrap();
    let symbolic = Config::new().with_deduction(Context::default().with_real("k"));
    let retained = session.compute(strict, &symbolic).unwrap().term;
    assert_eq!(retained.eval(&[("k", 1e30)]), Some(23.0));

    let alongside_literal = session
        .parse("list(ite(gt(k+1,k),17,23),ite(true,17,23))")
        .unwrap();
    let answer = session.compute(alongside_literal, &symbolic).unwrap();
    let values = answer.term.children();
    assert_eq!(values.len(), 2);
    assert_eq!(values[0].eval(&[("k", 1e30)]), Some(23.0));
    assert_eq!(values[1].eval(&[("k", 1e30)]), Some(17.0));

    let ordinary = session.parse("ite(gt(k+1,k),sqrt(x^2),23)").unwrap();
    let checked = session.parse("exact_ite(gt(k+1,k),sqrt(x^2),23)").unwrap();
    let scoped =
        Config::new()
            .numeric(1e-10)
            .bind("k", 1e30)
            .with_deduction(Context::default().assuming(Comparison::new(
                RealForm::symbol("x"),
                Relation::Gt,
                &RealForm::default(),
            )));
    assert_eq!(
        session.compute(ordinary, &scoped).unwrap().value,
        Some(23.0)
    );
    assert!(matches!(
        session.compute(checked, &scoped),
        Err(ComputeError::Domain(_))
    ));

    let exact = session.parse("exact_ite(gt(x,0),17,23)").unwrap();
    let ieee = session.parse("ite(gt(x,0),17,23)").unwrap();
    assert_eq!(ieee.eval(&[("x", f64::INFINITY)]), Some(17.0));
    assert_eq!(exact.eval(&[("x", f64::INFINITY)]), None);
    assert_eq!(exact.eval(&[("x", f64::NAN)]), None);
    assert_eq!(exact.eval(&[("x", 1.0), ("unused", f64::NAN)]), Some(17.0));

    let disjunction = session
        .parse("exact_ite(or(gt(x,0),gt(y,0)),17,23)")
        .unwrap();
    assert_eq!(disjunction.eval(&[("x", 1.0)]), Some(17.0));
    assert_eq!(disjunction.eval(&[("x", -1.0)]), None);
    assert_eq!(disjunction.eval(&[("x", -1.0), ("y", -1.0)]), Some(23.0));
    let conjunction = session
        .parse("exact_ite(and(gt(x,0),gt(y,0)),17,23)")
        .unwrap();
    assert_eq!(conjunction.eval(&[("x", -1.0)]), Some(23.0));
    assert_eq!(conjunction.eval(&[("x", 1.0)]), None);
}

#[test]
fn a_classical_tautology_does_not_decide_an_unknown_runtime_selector() {
    let session = Session::new();
    let source = session
        .parse("exact_ite(and(gt(x,0),or(assumption_c1(f),not(assumption_c1(f)))),17,23)")
        .unwrap();
    let positive: Predicate =
        Comparison::new(RealForm::symbol("x"), Relation::Gt, &RealForm::default()).into();
    let scope = Context::default().assuming_predicate_from(positive, PremiseOrigin::Lexical(0));
    let decision = session
        .compute_with_support(source, &Config::new().with_deduction(scope))
        .unwrap();
    assert_eq!(source.eval(&[("x", 1.0)]), None);
    assert_eq!(decision.answer.term.eval(&[("x", 1.0)]), None);
}

#[test]
fn exact_selector_keeps_required_bindings_at_each_comparison() {
    let session = Session::new();
    let cancelled = session.parse("exact_ite(gt(x+1,x),17,23)").unwrap();
    assert_eq!(cancelled.eval(&[]), None);
    assert_eq!(cancelled.eval(&[("x", 1e30)]), Some(17.0));
    for input in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(cancelled.eval(&[("x", input)]), None);
    }

    let disjunction = session
        .parse("exact_ite(or(gt(x+1,x),gt(y,0)),17,23)")
        .unwrap();
    assert_eq!(disjunction.eval(&[("y", 1.0)]), Some(17.0));
    assert_eq!(disjunction.eval(&[("y", -1.0)]), None);
    assert_eq!(disjunction.eval(&[("x", f64::NAN), ("y", 1.0)]), Some(17.0));
    let conjunction = session
        .parse("exact_ite(and(gt(x+1,x),gt(y,0)),17,23)")
        .unwrap();
    assert_eq!(conjunction.eval(&[("y", 1.0)]), None);
    assert_eq!(
        conjunction.eval(&[("x", f64::INFINITY), ("y", -1.0)]),
        Some(23.0)
    );
    let negation = session.parse("exact_ite(not(gt(x+1,x)),17,23)").unwrap();
    assert_eq!(negation.eval(&[]), None);
    assert_eq!(negation.eval(&[("x", 0.0)]), Some(23.0));
}

#[test]
fn composed_interchange_locates_an_open_neighborhood_of_the_anchor() {
    let session = Session::new();
    let declared = Context::default().with_real("x");
    let anchor = RealForm::symbol("x");
    let zero = RealForm::default();
    let positive = declared
        .clone()
        .assuming(Comparison::new(anchor.clone(), Relation::Gt, &zero));
    let config = Config::new().with_deduction(positive.clone());
    let request = session.parse("diff(defint(ln(x+t^2),t,1,0),x)").unwrap();
    let ComposedInterchangeDecision::Proven(proof) = session
        .explain_composed_interchange(request, &config)
        .unwrap()
    else {
        panic!("the current x lies in the open positive parameter half-line");
    };
    assert!(positive.check_composed_interchange(proof.claim(), &proof));
    assert!(!declared.check_composed_interchange(proof.claim(), &proof));
    let value = session.compute(request, &config).unwrap().term;
    assert_eq!(value.op_name().as_ref(), "defint", "{value}");

    let at_boundary = declared.assuming(Comparison::new(
        anchor,
        Relation::Eq,
        &RealForm::constant(Rational::from_integer(1.into())),
    ));
    let endpoint_singularity = session.parse("diff(defint(sqrt(x-t),t,0,1),x)").unwrap();
    let at_boundary = Config::new().with_deduction(at_boundary);
    assert!(matches!(
        session
            .explain_composed_interchange(endpoint_singularity, &at_boundary)
            .unwrap(),
        ComposedInterchangeDecision::Missing(ComposedInterchangeRequirement::Integrand(
            RegularityRequirement::SideCondition(_)
        ))
    ));
    let interior_pole = session
        .parse("diff(defint(exp(x*t)/(t-1/2),t,0,1),x)")
        .unwrap();
    assert!(matches!(
        session
            .explain_composed_interchange(interior_pole, &config)
            .unwrap(),
        ComposedInterchangeDecision::Missing(ComposedInterchangeRequirement::Integrand(
            RegularityRequirement::SideCondition(_)
        ))
    ));
}

#[test]
fn geometric_factor_proves_uniform_convergence_for_a_composed_amplitude() {
    let session = Session::new();
    let context = Context::default().assuming(Comparison::new(
        RealForm::symbol("q"),
        Relation::Eq,
        &RealForm::constant(Rational::new(1.into(), 2.into())),
    ));
    let config = Config::new().with_deduction(context.clone());
    let request = session
        .parse("defint(sum(sin(k*t)*q^k,k,0,oo),t,1,0)")
        .unwrap();
    let GeometricSeriesInterchangeDecision::Proven(proof) = session
        .explain_geometric_series_interchange(request, &config)
        .unwrap()
    else {
        panic!("the entire series has a uniform geometric bound");
    };
    assert!(context.check_geometric_series_interchange(proof.claim(), &proof));
    assert!(
        !Context::default()
            .with_real("q")
            .check_geometric_series_interchange(proof.claim(), &proof)
    );
    let transformed = session.compute(request, &config).unwrap().term;
    assert_eq!(transformed.op_name().as_ref(), "sum", "{transformed}");

    let no_rate = Config::new().with_deduction(Context::default().with_real("q"));
    assert!(matches!(
        session
            .explain_geometric_series_interchange(request, &no_rate)
            .unwrap(),
        GeometricSeriesInterchangeDecision::Missing(GeometricSeriesInterchangeRequirement::Ratio(
            _
        ))
    ));
    let pole = session
        .parse("defint(sum(q^k/(t-1/2),k,0,oo),t,0,1)")
        .unwrap();
    assert!(matches!(
        session
            .explain_geometric_series_interchange(pole, &config)
            .unwrap(),
        GeometricSeriesInterchangeDecision::Missing(
            GeometricSeriesInterchangeRequirement::Amplitude(RegularityRequirement::SideCondition(
                _
            ))
        )
    ));
}

#[test]
fn alternating_series_uses_compact_amplitude_without_erasing_poles() {
    let session = Session::new();
    let context = Context::default().assuming(Comparison::new(
        RealForm::symbol("q"),
        Relation::Eq,
        &RealForm::constant(Rational::new((-1).into(), 2.into())),
    ));
    let config = Config::new().with_deduction(context.clone());
    let integral = session
        .parse("defint(sum(q^k*sin(k*t)/(1+t^2),k,-2,oo),t,0,1)")
        .unwrap();
    let GeometricSeriesInterchangeDecision::Proven(proof) = session
        .explain_geometric_series_interchange(integral, &config)
        .unwrap()
    else {
        panic!("the alternating tail should be uniformly absolutely convergent");
    };
    assert!(context.check_geometric_series_interchange(proof.claim(), &proof));
    let result = session.compute(integral, &config).unwrap().term;
    assert_eq!(result.op_name().as_ref(), "sum", "{result}");

    let pole = session
        .parse("defint(sum(q^k*sin(k*t)/(t-1/2),k,0,oo),t,0,1)")
        .unwrap();
    assert!(matches!(
        session
            .explain_geometric_series_interchange(pole, &config)
            .unwrap(),
        GeometricSeriesInterchangeDecision::Missing(
            GeometricSeriesInterchangeRequirement::Amplitude(RegularityRequirement::SideCondition(
                _
            ))
        )
    ));
    let zero = Config::new().with_deduction(Context::default().assuming(Comparison::new(
        RealForm::symbol("q"),
        Relation::Eq,
        &RealForm::default(),
    )));
    assert!(matches!(
        session
            .explain_geometric_series_interchange(integral, &zero)
            .unwrap(),
        GeometricSeriesInterchangeDecision::Missing(GeometricSeriesInterchangeRequirement::Ratio(
            _
        ))
    ));
}

#[test]
fn rectangular_interchange_replays_continuity_and_fixed_bounds() {
    let session = Session::new();
    let context = Context::default().with_continuous_binary("f");
    let config = Config::new().with_deduction(context.clone());
    let ordinary = Config::new();
    let repeated = session.parse("defint(defint(f(x,y),x,2,0),y,1,0)").unwrap();
    let explain = |term, options| {
        session
            .explain_rectangular_interchange(term, options)
            .unwrap()
    };
    let RectangularInterchangeDecision::Proven(proof) = explain(repeated, &config) else {
        panic!("a declared continuous function can be integrated in either order");
    };
    assert!(context.check_rectangular_interchange(proof.claim(), &proof));
    assert!(!Context::default().check_rectangular_interchange(proof.claim(), &proof));
    assert!(matches!(
        explain(repeated, &ordinary),
        RectangularInterchangeDecision::Missing(RegularityRequirement::BinaryFunction(_, _))
    ));

    let dependent = session.parse("defint(defint(f(x,y),x,0,y),y,0,1)").unwrap();
    assert_eq!(
        explain(dependent, &config),
        RectangularInterchangeDecision::DependentBounds
    );
    let pole = session
        .parse("defint(defint(f(x,y)/(x-y),x,0,1),y,1,0)")
        .unwrap();
    assert!(matches!(
        explain(pole, &config),
        RectangularInterchangeDecision::Missing(RegularityRequirement::SideCondition(_))
    ));
}

#[test]
fn product_measure_replays_tonelli_and_fubini_on_their_own_domains() {
    use rssn::deduction::ProductIntegralTheorem;
    use rssn::deduction::ProductInterchangeDecision as Decision;

    let session = Session::new();
    let context = Context::default();
    let config = Config::new();
    let explain = |source| {
        session
            .explain_product_interchange(session.parse(source).unwrap(), &config)
            .unwrap()
    };
    for (source, theorem) in [
        (
            "lebesgue_integral(lebesgue_integral(heaviside(x-y),x,0,oo),y,-oo,1)",
            ProductIntegralTheorem::Tonelli,
        ),
        (
            "counting_integral(lebesgue_integral(heaviside(x-k),x,0,oo),k,0,oo)",
            ProductIntegralTheorem::Tonelli,
        ),
        (
            "lebesgue_integral(counting_integral(lebesgue_integral(heaviside(x-k+z),x,0,oo),k,0,oo),z,0,1)",
            ProductIntegralTheorem::Tonelli,
        ),
        (
            "lebesgue_integral(lebesgue_integral(1-2*heaviside(x-y),x,0,1),y,0,1)",
            ProductIntegralTheorem::Fubini,
        ),
    ] {
        let Decision::Proven(proof) = explain(source) else {
            panic!("{source}: {:?}", explain(source))
        };
        assert_eq!(proof.theorem(), theorem);
        assert!(context.check_product_interchange(proof.claim(), &proof));
    }
    assert!(matches!(
        explain("lebesgue_integral(lebesgue_integral(x-y,x,-oo,oo),y,0,oo)"),
        Decision::MissingIntegrability { .. }
    ));
    assert!(matches!(
        explain("lebesgue_integral(lebesgue_integral(x^-2,x,0,oo),y,0,1)"),
        Decision::MissingMeasurability(_)
    ));
    assert_eq!(
        explain("lebesgue_integral(lebesgue_integral(x^2,x,0,y),y,0,oo)"),
        Decision::DependentBounds,
    );
    let divergent = session
        .parse("counting_integral(lebesgue_integral(1,x,0,oo),k,0,2)")
        .unwrap();
    assert_eq!(
        session
            .compute(divergent, &config)
            .unwrap()
            .term
            .to_string(),
        "oo"
    );
    let traced = session.compute_with_support(divergent, &config).unwrap();
    assert_eq!(traced.answer.term.to_string(), "oo");
    let proof = traced
        .support
        .expect("composition of checked measure equalities");
    assert!(proof.premises.is_empty());
    assert!(proof.real_inputs.is_empty());
    let l1 = Context::default().assuming_predicate(Predicate::Analytic(
        AnalyticPredicate::AbsolutelyIntegrableBinary("f".into()),
    ));
    let request = session
        .parse("lebesgue_integral(lebesgue_integral(f(x,y),x,-oo,oo),y,-oo,oo)")
        .unwrap();
    let Decision::Proven(proof) = session
        .explain_product_interchange(request, &Config::new().with_deduction(l1.clone()))
        .unwrap()
    else {
        panic!("expected signed Fubini for the declared L1 function")
    };
    assert_eq!(proof.theorem(), ProductIntegralTheorem::Fubini);
    assert!(l1.check_product_interchange(proof.claim(), &proof));
    assert!(!Context::default().check_product_interchange(proof.claim(), &proof));
    let mixed = session
        .parse("counting_integral(lebesgue_integral(heaviside(x-k),x,0,oo),k,0,oo)")
        .unwrap();
    assert!(
        session
            .compute(mixed, &config)
            .unwrap()
            .report
            .applied
            .iter()
            .any(|(rule, _)| rule.as_ref() == "calculus/product-measure")
    );
}

#[test]
fn improper_integral_and_alternating_series_expose_their_convergence_certificates() {
    use rssn::deduction::ConvergenceConclusion as Conclusion;
    use rssn::deduction::ConvergenceDecision as Decision;
    let session = Session::new();
    let config = Config::new();
    let context = Context::default();
    for (source, expected) in [
        ("defint(1/sqrt(x),x,0,1)", Conclusion::Absolute),
        ("defint(1/x,x,0,1)", Conclusion::Divergent),
        ("defint(1/x,x,-1,1)", Conclusion::Divergent),
        ("defint(sin(x)/x,x,1,oo)", Conclusion::Conditional),
        ("sum((-1)^k/k,k,1,oo)", Conclusion::Conditional),
    ] {
        let term = session.parse(source).unwrap();
        let decision = session.explain_convergence(term, &config).unwrap();
        let Decision::Proven(proof) = decision else {
            panic!("{source}: {decision:?}");
        };
        assert_eq!(proof.conclusion(), expected, "{source}");
        assert!(
            context.check_improper_convergence(proof.claim(), &proof),
            "{source}"
        );
    }
}

#[test]
fn fubini_replays_null_lebesgue_fibers_and_keeps_integer_poles() {
    use rssn::deduction::ProductIntegralTheorem;
    use rssn::deduction::ProductInterchangeDecision as Decision;
    let session = Session::new();
    let context = Context::default();
    let config = Config::new();
    let explain = |source| {
        session
            .explain_product_interchange(session.parse(source).unwrap(), &config)
            .unwrap()
    };
    let integrand = "1/sqrt(abs(x))*k^-2";
    let finite = format!("counting_integral(lebesgue_integral({integrand},x,-1,1),k,1,oo)");
    let Decision::Proven(proof) = explain(&finite) else {
        panic!("expected an absolutely integrable product");
    };
    assert_eq!(proof.theorem(), ProductIntegralTheorem::Fubini);
    let convergence = proof
        .convergence_certificate()
        .expect("checked absolute mass");
    assert!(convergence.requires_null_extension());
    assert_eq!(convergence.null_fiber_intervals(0).unwrap().len(), 1);
    assert!(convergence.null_fiber_intervals(1).is_none());
    assert!(context.check_product_interchange(proof.claim(), &proof));
    let singular = format!("counting_integral(lebesgue_integral({integrand},x,-1,1),k,0,oo)");
    assert!(matches!(
        explain(&singular),
        Decision::MissingMeasurability(_)
    ));
}

#[test]
fn convergence_replays_for_improper_integrals_and_geometric_sums() {
    use rssn::deduction::ConvergenceConclusion as Conclusion;
    use rssn::deduction::ConvergenceDecision as Decision;

    let session = Session::new();
    let context = Context::default();
    let config = Config::new();
    for (source, conclusion) in [
        ("defint(1/(1+x^2),x,-oo,oo)", Conclusion::Absolute),
        ("sum((1/2)^k,k,0,oo)", Conclusion::Absolute),
        ("defint(1/x,x,1,oo)", Conclusion::Divergent),
    ] {
        let input = session.parse(source).unwrap();
        let result = session.explain_convergence(input, &config).unwrap();
        let Decision::Proven(proof) = result else {
            panic!("{source}: {result:?}")
        };
        assert_eq!(proof.conclusion(), conclusion);
        assert!(context.check_convergence(proof.claim(), &proof));
    }

    let signed = session
        .parse("lebesgue_integral(lebesgue_integral(x/(1+x^2)^2*exp(-y),x,-oo,oo),y,0,oo)")
        .unwrap();
    let result = session
        .explain_product_interchange(signed, &config)
        .unwrap();
    let rssn::deduction::ProductInterchangeDecision::Proven(proof) = result else {
        panic!("expected quantitative Fubini, got {result:?}")
    };
    assert_eq!(
        proof.theorem(),
        rssn::deduction::ProductIntegralTheorem::Fubini
    );
    assert!(context.check_product_interchange(proof.claim(), &proof));
}

#[test]
fn scoped_analytic_atoms_are_replayed_by_the_graph_and_both_theorems() {
    let session = Session::new();
    let f = "f".into();
    let c1 = Predicate::Analytic(AnalyticPredicate::C1Binary(f));
    let positive: Predicate =
        Comparison::new(RealForm::symbol("u"), Relation::Gt, &RealForm::default()).into();
    let original = Context::default()
        .with_real("x")
        .assuming_predicate(c1.or(positive.clone()));
    let narrowed = original.clone().assuming_predicate(positive.negate());
    let geometric = GeometricMajorant::new(
        "f",
        0,
        Rational::default(),
        Rational::from_integer(1.into()),
        Rational::from_integer(2.into()),
        Rational::new(1.into(), 2.into()),
    )
    .unwrap();
    let with_bound = narrowed.clone().assuming_predicate(Predicate::Analytic(
        AnalyticPredicate::GeometricMajorant(geometric),
    ));
    let config = Config::new().with_deduction(with_bound.clone());
    let continuous = session.parse("assumption_continuous(f)").unwrap();
    assert_eq!(
        session
            .compute(continuous, &config)
            .unwrap()
            .term
            .to_string(),
        "true"
    );
    let derivative = session.parse("diff(defint(f(x,t),t,0,1),x)").unwrap();
    assert!(matches!(
        session
            .explain_integral_interchange(derivative, &config)
            .unwrap(),
        IntegralInterchangeDecision::Proven(_)
    ));
    let series = session.parse("defint(sum(f(k,t),k,0,oo),t,0,1)").unwrap();
    let SeriesInterchangeDecision::Proven(proof) =
        session.explain_series_interchange(series, &config).unwrap()
    else {
        panic!("expected a declared majorant")
    };
    assert!(with_bound.check_series_interchange(proof.claim(), &proof));
    assert!(!narrowed.check_series_interchange(proof.claim(), &proof));
}

#[test]
fn scoped_extraction_replays_the_selected_guard_slice_and_caches_it() {
    let session = Session::new();
    let positive: Predicate =
        Comparison::new(RealForm::symbol("x"), Relation::Gt, &RealForm::default()).into();
    let analytic = Predicate::Analytic(AnalyticPredicate::C1Binary("f".into()));
    let whole = positive.clone().and(analytic);
    let scope =
        Context::default().assuming_predicate_from(whole.clone(), PremiseOrigin::Lexical(3));
    let config = Config::new().with_deduction(scope);
    let expression = session.parse("sqrt(x^2)").unwrap();
    for _ in 0..2 {
        let result = session.compute_with_support(expression, &config).unwrap();
        assert_eq!(result.answer.term.to_string(), "x");
        let support = result
            .support
            .expect("checked equality path to the extracted form");
        assert!(support.real_inputs.contains("x"));
        assert!(!support.premises.is_empty());
        for used in support.premises.uses() {
            assert_eq!(used.origin(), PremiseOrigin::Lexical(3));
            assert_eq!(used.premise(), &whole);
            assert_eq!(used.requirement(), &positive);
        }
    }
    assert_eq!(session.cache_stats().answer_hits, 1);
}

#[test]
fn checked_scalar_equalities_can_contribute_egraph_congruences() {
    let session = Session::new();
    let x = RealForm::symbol("x");
    let y = RealForm::symbol("y");
    let equal = Context::default().assuming(Comparison::new(x, Relation::Eq, &y));
    let request = session.parse("list(eq(x,y),f(x)-f(y))").unwrap();
    let ordinary = session.compute(request, &Config::new()).unwrap().term;
    assert_ne!(ordinary.children()[1].to_string(), "0");
    let scoped = session
        .compute(request, &Config::new().with_deduction(equal))
        .unwrap()
        .term;
    assert_eq!(scoped.children()[1].to_string(), "0", "{scoped}");
    let standalone = session.parse("f(x)-f(y)").unwrap();
    assert_ne!(
        session
            .compute(standalone, &Config::new())
            .unwrap()
            .term
            .to_string(),
        "0"
    );
}

#[test]
fn applying_calculus_results_keeps_their_unresolved_coordinates() {
    let session = Session::new();
    let x = session.sym("x");
    let three = session.parse("3").unwrap();
    let differentiable = session.parse("diff(x^2,x)").unwrap();
    let applied = differentiable.apply_at(x, three).unwrap();
    assert_eq!(applied.op_name().as_ref(), "evaluate_at");
    assert_eq!(
        session
            .compute(applied, &Config::new())
            .unwrap()
            .term
            .to_string(),
        "6"
    );

    let opaque = session.parse("diff(f(x,p),x)").unwrap();
    let at_number = opaque.apply_at(x, three).unwrap();
    assert_eq!(at_number.children()[0].children()[1], x);
    assert_eq!(at_number.children()[2], three);
    let at_existing_parameter = opaque.apply_at(x, session.sym("p")).unwrap();
    assert_eq!(at_existing_parameter.op_name().as_ref(), "evaluate_at");
    let renamed = opaque.apply_at(x, session.sym("fresh")).unwrap();
    assert_eq!(renamed.op_name().as_ref(), "diff");
    assert_eq!(renamed.children()[1], session.sym("fresh"));
}

#[test]
fn termwise_integral_uses_replayable_convergence_and_interval_evidence() {
    let session = Session::new();
    let exact = |n: i64| Rational::from_integer(n.into());
    let majorant = GeometricMajorant::new(
        "f",
        0,
        exact(-1),
        exact(1),
        exact(2),
        Rational::new(1.into(), 2.into()),
    )
    .expect("geometric bound");
    let a = RealForm::symbol("a");
    let endpoints = Predicate::from(Comparison::new(
        a.clone(),
        Relation::Eq,
        &RealForm::default(),
    ))
    .or(Comparison::new(a.clone(), Relation::Eq, &RealForm::constant(exact(1))).into());
    let declared = Context::default()
        .with_continuous_binary("f")
        .assuming_predicate(endpoints);
    let scope = declared.clone().with_geometric_majorant(majorant);
    let request = session
        .parse("defint(sum(f(k,t),k,0,oo),t,1,a)")
        .expect("valid series");
    let ordinary = Config::new().with_deduction(declared.clone());
    let config = ordinary.clone().with_deduction(scope.clone());
    let SeriesInterchangeDecision::Missing(missing) = session
        .explain_series_interchange(request, &ordinary)
        .expect("analyzable request")
    else {
        panic!("continuity alone does not establish uniform convergence");
    };
    assert!(matches!(
        missing.as_slice(),
        [SeriesInterchangeRequirement::GeometricMajorant { .. }]
    ));
    let SeriesInterchangeDecision::Proven(proof) = session
        .explain_series_interchange(request, &config)
        .expect("analyzable request")
    else {
        panic!("the endpoints are covered in both alternatives");
    };
    assert!(scope.check_series_interchange(proof.claim(), &proof));
    assert!(!declared.check_series_interchange(proof.claim(), &proof));
    assert_eq!(
        session
            .compute(request, &config)
            .expect("scoped series")
            .term
            .op_name()
            .as_ref(),
        "sum",
    );
    let shadowed = session
        .parse("defint(sum(f(a,t),a,0,oo),t,1,a)")
        .expect("shadowed sequence index");
    assert!(matches!(
        session
            .explain_series_interchange(shadowed, &config)
            .expect("scoped explanation"),
        SeriesInterchangeDecision::Proven(_)
    ));
    let too_wide = session
        .parse("defint(sum(f(k,t),k,0,oo),t,2,a)")
        .expect("valid series");
    assert_eq!(
        session
            .explain_series_interchange(too_wide, &config)
            .unwrap(),
        SeriesInterchangeDecision::Missing(vec![SeriesInterchangeRequirement::CoveredInterval]),
    );
}

#[test]
fn bounded_parameter_neighborhoods_and_typed_numeric_anchors() {
    let session = Session::new();
    let request = session
        .parse("diff(defint(ln(x)+ln(1-x),t,0,1),x)")
        .unwrap();
    let x = RealForm::symbol("x");
    let half = RealForm::constant(Rational::new(1.into(), 2.into()));
    let at_middle = Context::default().assuming(Comparison::new(x.clone(), Relation::Eq, &half));
    let config = Config::new().with_deduction(at_middle);
    assert!(matches!(
        session
            .explain_composed_interchange(request, &config)
            .unwrap(),
        ComposedInterchangeDecision::Proven(_)
    ));

    let positive =
        Context::default().assuming(Comparison::new(x, Relation::Gt, &RealForm::default()));
    let derivative = session.parse("diff(x^2,x)").unwrap();
    let invalid = Config::new()
        .with_deduction(positive.clone())
        .numeric(1e-10)
        .bind("x", -1.0);
    assert!(matches!(
        session.compute(derivative, &invalid),
        Err(ComputeError::Domain(_))
    ));
    let valid = Config::new()
        .with_deduction(positive)
        .numeric(1e-10)
        .bind("x", 2.0);
    assert_eq!(
        session.compute(derivative, &valid).unwrap().value,
        Some(4.0)
    );
}

#[test]
fn interchangeable_majorants_can_be_proved_in_each_analytic_branch() {
    let session = Session::new();
    let rational =
        |numerator: i64, denominator: i64| Rational::new(numerator.into(), denominator.into());
    let bound = |coefficient, ratio| {
        Predicate::Analytic(AnalyticPredicate::GeometricMajorant(
            GeometricMajorant::new("f", 0, rational(0, 1), rational(1, 1), coefficient, ratio)
                .unwrap(),
        ))
    };
    let premises = Context::default()
        .with_continuous_binary("f")
        .assuming_predicate(
            bound(rational(1, 1), rational(3, 4)).or(bound(rational(2, 1), rational(1, 2))),
        );
    let request = session.parse("defint(sum(f(k,t),k,0,oo),t,1,0)").unwrap();
    let config = Config::new().with_deduction(premises.clone());
    let SeriesInterchangeDecision::Proven(cert) = session
        .explain_series_interchange(request, &config)
        .unwrap()
    else {
        panic!("the two alternatives share a common majorant");
    };
    assert!(premises.check_series_interchange(cert.claim(), &cert));
    assert!(
        !Context::default()
            .with_continuous_binary("f")
            .check_series_interchange(cert.claim(), &cert)
    );
}
