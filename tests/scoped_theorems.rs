//! Checked theorem applications through ordinary Session saturation.

use rssn::api::Config;
use rssn::api::Session;
use rssn::deduction::Comparison;
use rssn::deduction::Context;
use rssn::deduction::PremiseOrigin;
use rssn::deduction::RealForm;
use rssn::deduction::Relation;
use rssn::graph::RuleSet;
use rssn::graph::ScopedPattern;
use rssn::graph::ScopedTemplate;
use rssn::graph::ScopedTheorem;

fn point_theorem(wrong: bool) -> RuleSet {
    RuleSet::new(
        if wrong {
            "invalid-candidate"
        } else {
            "equal-point-evaluation"
        },
        move |installer| {
            let at = installer
                .graph()
                .ops()
                .lookup("evaluate_at")
                .expect("calculus");
            let body = ScopedPattern::Capture {
                id: 0,
                arguments: vec![0, 1],
            };
            let argument = |id| {
                ScopedPattern::Capture {
                    id,
                    arguments: vec![],
                }
            };
            let inner =
                ScopedPattern::Node(at, vec![body, ScopedPattern::Declaration, argument(1)]);
            let source =
                ScopedPattern::Node(at, vec![inner, ScopedPattern::Declaration, argument(2)]);
            let argument = |id| {
                ScopedTemplate::Apply {
                    id,
                    arguments: vec![],
                }
            };
            let result = if wrong {
                ScopedTemplate::Exact(installer.graph().int(7))
            } else {
                ScopedTemplate::Apply {
                    id: 0,
                    arguments: vec![argument(2), argument(2)],
                }
            };
            let equal = installer.graph().ops().lookup("eq").expect("comparison");
            let condition = ScopedTemplate::Node(equal, vec![argument(1), argument(2)]);
            installer.scoped_theorem(
                "test/two-evaluations-at-equal-points",
                ScopedTheorem::new(source, result).requiring(condition),
            )
        },
    )
}

fn equal_context() -> Context {
    Context::default().with_real("a").assuming_from(
        Comparison::new(RealForm::symbol("c"), Relation::Eq, &RealForm::default()),
        PremiseOrigin::Lexical(17),
    )
}

#[test]
fn scoped_theorem_applies_only_under_checked_endpoint_equality() {
    let session = Session::new();
    let config = Config::new().with(point_theorem(false));
    let expression = session
        .parse("evaluate_at(evaluate_at(f(j,i),j,a+c),i,a)")
        .unwrap();
    let expected = session.parse("f(a,a)").unwrap();
    let ordinary = session
        .compute(
            expression,
            &config
                .clone()
                .with_deduction(Context::default().with_real("a").with_real("c")),
        )
        .unwrap();
    assert_ne!(ordinary.term, expected);
    let unregistered = session
        .compute(expression, &Config::new().with_deduction(equal_context()))
        .unwrap();
    assert_ne!(unregistered.term, expected);
    let config = config.with_deduction(equal_context());
    let verified = session.compute(expression, &config).unwrap();
    assert_eq!(verified.term, expected);
    assert!(
        verified
            .report
            .applied
            .iter()
            .any(|(rule, _)| { rule.as_ref() == "test/two-evaluations-at-equal-points" })
    );
    let explained = session.compute_with_support(expression, &config).unwrap();
    assert_eq!(explained.answer.term, expected);
    let support = explained.support.expect("checked theorem support");
    assert_eq!(support.premises.uses().len(), 1);
    assert_eq!(
        support.premises.uses()[0].origin(),
        PremiseOrigin::Lexical(17)
    );
    assert!(support.real_inputs.contains("a"));
    assert!(support.real_inputs.contains("c"));
}

#[test]
fn application_accepts_alpha_renaming_and_preserves_a_free_symbol() {
    let session = Session::new();
    let config = Config::new()
        .with(point_theorem(false))
        .with_deduction(equal_context());
    let first = session
        .parse("evaluate_at(evaluate_at(f(j,i,v),j,a+c),i,a)")
        .unwrap();
    let renamed = session
        .parse("evaluate_at(evaluate_at(f(s,r,v),s,a+c),r,a)")
        .unwrap();
    let expected = session.parse("f(a,a,v)").unwrap();
    assert_eq!(session.compute(first, &config).unwrap().term, expected);
    assert_eq!(session.compute(renamed, &config).unwrap().term, expected);
    assert!(expected.free_symbols().iter().any(|name| name == "v"));
}

#[test]
fn a_proved_condition_does_not_authorize_an_arbitrary_registered_equation() {
    let session = Session::new();
    let config = Config::new()
        .with(point_theorem(true))
        .with_deduction(equal_context());
    let expression = session
        .parse("evaluate_at(evaluate_at(f(j,i),j,a+c),i,a)")
        .unwrap();
    let arbitrary = session.parse("7").unwrap();
    assert_ne!(
        session.compute(expression, &config).unwrap().term,
        arbitrary
    );
}

#[test]
fn same_named_global_premise_does_not_authorize_a_bound_coordinate() {
    let session = Session::new();
    let config = Config::new()
        .with(point_theorem(false))
        .with_deduction(equal_context());
    let expression = session
        .parse("sum(evaluate_at(evaluate_at(f(j,i),j,a+c),i,a),c,1,2)")
        .unwrap();
    let incorrect = session.parse("2*f(a,a)").unwrap();
    let answer = session.compute(expression, &config).unwrap();
    assert_ne!(answer.term, incorrect);

    let independent = session
        .parse("evaluate_at(evaluate_at(f(j,i),j,a+c),i,a)")
        .unwrap();
    assert_eq!(
        session.compute(independent, &config).unwrap().term,
        session.parse("f(a,a)").unwrap()
    );
}

#[test]
fn reject_metavariables_with_an_out_of_scope_argument() {
    let fake = RuleSet::new("invalid-pattern", |i| {
        let at = i.graph().ops().lookup("evaluate_at").unwrap();
        let body = ScopedPattern::Capture {
            id: 0,
            arguments: vec![1],
        };
        let constant = i.graph().int(1);
        let source = ScopedPattern::Node(
            at,
            vec![
                body,
                ScopedPattern::Declaration,
                ScopedPattern::Exact(constant),
            ],
        );
        i.scoped_theorem(
            "invalid-pattern",
            ScopedTheorem::new(source, ScopedTemplate::Exact(constant)),
        )
    });
    let session = Session::new();
    let expression = session.parse("evaluate_at(x,x,1)").unwrap();
    assert!(
        session
            .compute(expression, &Config::new().with(fake))
            .is_err()
    );
}

#[test]
fn derives_the_endpoint_equality_from_two_order_premises() {
    let session = Session::new();
    let shift = RealForm::symbol("c");
    let zero = RealForm::default();
    let context = Context::default()
        .with_real("a")
        .assuming_from(
            Comparison::new(shift.clone(), Relation::Ge, &zero),
            PremiseOrigin::Lexical(3),
        )
        .assuming_from(
            Comparison::new(shift, Relation::Le, &zero),
            PremiseOrigin::Lexical(4),
        );
    let config = Config::new()
        .with(point_theorem(false))
        .with_deduction(context);
    let expression = session
        .parse("evaluate_at(evaluate_at(f(j,i),j,a+c),i,a)")
        .unwrap();
    let expected = session.parse("f(a,a)").unwrap();
    let result = session.compute_with_support(expression, &config).unwrap();
    assert_eq!(result.answer.term, expected);
    let support = result.support.unwrap();
    let mut origins: Vec<_> = support
        .premises
        .uses()
        .iter()
        .map(|premise| {
            match premise.origin() {
                | PremiseOrigin::Lexical(id) => id,
                | _ => panic!("expected a lexical source"),
            }
        })
        .collect();
    origins.sort_unstable();
    assert_eq!(origins, [3, 4]);
}

#[test]
fn a_lexical_binder_can_use_an_external_parameter_but_never_its_same_named_coordinate() {
    use rssn::graph::Arity;
    use rssn::graph::OpDescriptor;
    let rules = RuleSet::new("test-external-binder", |i| {
        let binder = i.op(OpDescriptor::new("test_bind", Arity::Fixed(2)).binder(1, 0b1))?;
        let cell = i.op(OpDescriptor::new("test_cell", Arity::Fixed(2)))?;
        let constant = i.graph().int(2);
        let before = ScopedPattern::Node(
            cell,
            vec![
                ScopedPattern::Bound(0),
                ScopedPattern::Capture {
                    id: 0,
                    arguments: vec![0],
                },
            ],
        );
        let after = ScopedTemplate::Node(
            cell,
            vec![ScopedTemplate::Bound(0), ScopedTemplate::Exact(constant)],
        );
        i.scoped_theorem(
            "test/external-binder",
            ScopedTheorem::new(
                ScopedPattern::Node(binder, vec![before, ScopedPattern::Declaration]),
                ScopedTemplate::Node(binder, vec![after, ScopedTemplate::Declaration]),
            ),
        )
    });
    let session = Session::with_rules(std::slice::from_ref(&rules)).unwrap();
    let config = Config::empty().with(rules);
    let source = PremiseOrigin::Lexical(8);
    let zero = Comparison::new(RealForm::symbol("x"), Relation::Eq, &RealForm::default());
    let config = config.with_deduction(Context::default().assuming_from(zero.clone(), source));
    let constant = session.int(2);
    for binder in ["j", "renamed"] {
        let request = session
            .parse(&format!("test_bind(test_cell({binder},2+x),{binder})"))
            .unwrap();
        let answer = session.compute_with_support(request, &config).unwrap();
        let children = answer.answer.term.children();
        assert_eq!(children[0].children()[0], children[1]);
        assert_eq!(children[0].children()[1], constant);
        let support = answer.support.unwrap();
        let [used] = support.premises.uses() else {
            panic!("expected one checked source")
        };
        assert_eq!(used.origin(), source);
        assert_eq!(used.requirement(), &zero.clone().into());
        assert_eq!(
            support
                .real_inputs
                .iter()
                .map(AsRef::as_ref)
                .collect::<Vec<&str>>(),
            ["x"]
        );
    }

    let captured = session.parse("test_bind(test_cell(x,2+x),x)").unwrap();
    let answer = session.compute(captured, &config).unwrap();
    assert_ne!(answer.term.children()[0].children()[1], constant);
    assert!(
        !answer
            .report
            .applied
            .iter()
            .any(|(rule, _)| rule.as_ref() == "test/external-binder")
    );
}

fn varying_theorem(move_axis: bool) -> RuleSet {
    use rssn::graph::Arity;
    use rssn::graph::OpDescriptor;
    RuleSet::new(
        if move_axis {
            "test-moved-axis"
        } else {
            "test-varied-external"
        },
        move |i| {
            let taylor = i.graph().ops().lookup("taylor").unwrap();
            let cell = i.op(OpDescriptor::new("test_value", Arity::Fixed(2)))?;
            let constant = i.graph().int(2);
            let capture = |id| {
                ScopedPattern::Capture {
                    id,
                    arguments: vec![],
                }
            };
            let captured = |id| {
                ScopedTemplate::Apply {
                    id,
                    arguments: vec![],
                }
            };
            let before = ScopedPattern::Node(cell, vec![capture(0), capture(1)]);
            let after =
                ScopedTemplate::Node(cell, vec![captured(0), ScopedTemplate::Exact(constant)]);
            let axis = if move_axis {
                ScopedTemplate::Exact(i.graph().sym("other"))
            } else {
                captured(2)
            };
            i.scoped_theorem(
                "test/varied-external",
                ScopedTheorem::new(
                    ScopedPattern::Node(taylor, vec![before, capture(2), capture(3), capture(4)]),
                    ScopedTemplate::Node(taylor, vec![after, axis, captured(3), captured(4)]),
                ),
            )
        },
    )
}

#[test]
fn an_ordinary_taylor_request_keeps_its_axis_and_the_external_source_guard() {
    let calculus = rssn::rules::calculus();
    let theorem = varying_theorem(false);
    let session = Session::with_rules(&[calculus.clone(), theorem.clone()]).unwrap();
    let expression = session.parse("taylor(test_value(x,2+p),x,0,n)").unwrap();
    let expected = session.parse("taylor(test_value(x,2),x,0,n)").unwrap();
    let zero = Comparison::new(RealForm::symbol("p"), Relation::Eq, &RealForm::default());
    let varies = Comparison::new(RealForm::symbol("x"), Relation::Gt, &RealForm::default());
    let guard = rssn::deduction::Predicate::from(zero.clone()).and(varies.into());
    let origin = PremiseOrigin::Lexical(9);
    let context = Context::default().assuming_predicate_from(guard.clone(), origin);
    let config = Config::empty()
        .with(calculus.clone())
        .with(theorem)
        .with_deduction(context.clone());
    let answer = session.compute_with_support(expression, &config).unwrap();
    assert_eq!(answer.answer.term, expected);
    let support = answer.support.unwrap();
    let [used] = support.premises.uses() else {
        panic!("expected one checked source")
    };
    assert_eq!(used.origin(), origin);
    assert_eq!(used.premise(), &guard);
    assert_eq!(used.requirement(), &zero.into());
    assert!(!support.real_inputs.contains("x"));

    let malicious = Config::empty()
        .with(calculus)
        .with(varying_theorem(true))
        .with_deduction(context);
    let answer = session.compute(expression, &malicious).unwrap();
    assert!(
        !answer
            .report
            .applied
            .iter()
            .any(|(rule, _)| rule.as_ref() == "test/varied-external")
    );
    assert_eq!(answer.term.children()[1], session.parse("x").unwrap());
}
