//! Public sequents have an independent, bounded replay path.

use std::sync::Arc;

use rssn::deduction::higher_order::Certificate;
use rssn::deduction::higher_order::CheckError;
use rssn::deduction::higher_order::Goal;
use rssn::deduction::higher_order::Limits;
use rssn::deduction::higher_order::SearchResult;
use rssn::deduction::higher_order::Sort;
use rssn::deduction::higher_order::Term;
use rssn::deduction::higher_order::Theory;
use rssn::deduction::higher_order::UnknownReason;
use rssn::deduction::higher_order::check;
use rssn::deduction::higher_order::check_with_support;
use rssn::deduction::higher_order::prove;

fn proof(
    theory: &Theory,
    goal: &Goal,
) -> Arc<Certificate> {
    let answer = prove(theory, goal, Limits::default()).unwrap();
    let SearchResult::Proven(certificate) = answer else {
        panic!("expected a proof, got {answer:?}")
    };
    check(theory, goal, &certificate, Limits::default()).unwrap();
    certificate
}

#[test]
fn alternating_quantifiers_choose_function_and_value_witnesses() {
    let atom = Sort::base("A");
    let function = Sort::arrow(atom.clone(), atom.clone());
    // ∀f. ∃g. ∀x. ∃y. g(x) = f(y)
    let goal = Goal::closed(Term::forall(
        function.clone(),
        Term::exists(
            function,
            Term::forall(
                atom.clone(),
                Term::exists(
                    atom,
                    Term::Bound(2)
                        .apply(Term::Bound(1))
                        .equal(Term::Bound(3).apply(Term::Bound(0))),
                ),
            ),
        ),
    ));
    assert!(matches!(
        proof(&Theory::default(), &goal).as_ref(),
        Certificate::ForallIntro { .. }
    ));
}

#[test]
fn a_registered_theorem_can_match_a_function_of_a_bound_variable() {
    let atom = Sort::base("A");
    let function = Sort::arrow(atom.clone(), atom.clone());
    let mut theory = Theory::default();
    theory.declare("h", function.clone()).unwrap();
    let witness = Term::lambda(atom.clone(), Term::Eigen(0).apply(Term::Bound(0)));
    let body = Term::exists(
        function.clone(),
        Term::Truth.and(Term::Bound(0).equal(witness.clone())),
    );
    let certificate = Certificate::ForallIntro {
        sort: function.clone(),
        eigen: 0,
        body: Arc::new(Certificate::ExistsIntro {
            statement: body,
            witness: witness.clone(),
            evidence: Arc::new(Certificate::AndIntro(
                Arc::new(Certificate::Truth),
                Arc::new(Certificate::Reflexivity(witness)),
            )),
        }),
    };
    let statement = Term::forall(
        function.clone(),
        Term::exists(
            function.clone(),
            Term::Truth.and(Term::Bound(0).equal(Term::lambda(
                atom.clone(),
                Term::Bound(2).apply(Term::Bound(0)),
            ))),
        ),
    );
    theory
        .register("lambda-witness", statement, &certificate, Limits::default())
        .unwrap();
    let instance = Term::lambda(
        atom,
        Term::constant("h").apply(Term::constant("h").apply(Term::Bound(0))),
    );
    let goal = Goal::closed(Term::exists(
        function,
        Term::Truth.and(Term::Bound(0).equal(instance)),
    ));
    assert!(matches!(proof(&theory, &goal).as_ref(),
        Certificate::ForallElim(registered, _) if matches!(registered.as_ref(), Certificate::Theorem(name) if name.as_ref() == "lambda-witness")
    ));
}

#[test]
fn a_checked_chain_uses_conditions_and_egraph_application_congruence() {
    let atom = Sort::base("A");
    let function = Sort::arrow(atom.clone(), atom.clone());
    let mut theory = Theory::default();
    for name in ["a", "b", "c"] {
        theory.declare(name, atom.clone()).unwrap();
    }
    for name in ["f", "g"] {
        theory.declare(name, function.clone()).unwrap();
    }
    theory.declare("p", Sort::Prop).unwrap();
    let term = Term::constant;
    let goal = Goal {
        parameters: Vec::new(),
        premises: vec![
            term("p"),
            term("p").implies(term("a").equal(term("f").apply(term("c")))),
            term("f").equal(term("g")),
            term("g").apply(term("c")).equal(term("b")),
        ],
        conclusion: term("a").equal(term("b")),
    };
    assert!(matches!(
        proof(&theory, &goal).as_ref(),
        Certificate::Transitivity(..)
    ));
    let blocked = Goal {
        premises: goal.premises[1..].to_vec(),
        ..goal
    };
    assert!(matches!(
        prove(&theory, &blocked, Limits::default()).unwrap(),
        SearchResult::Unknown(_)
    ));
}

#[test]
fn an_existential_witness_and_a_nested_eigenvariable_cannot_escape_or_collide() {
    let atom = Sort::base("A");
    let mut theory = Theory::default();
    theory
        .declare("p", Sort::arrow(atom.clone(), Sort::Prop))
        .unwrap();
    theory.declare("a", atom.clone()).unwrap();
    let p = |term| Term::constant("p").apply(term);
    let premise = Term::exists(atom.clone(), p(Term::Bound(0)));
    let claim = p(Term::constant("a"));
    let goal = Goal {
        parameters: Vec::new(),
        premises: vec![premise.clone()],
        conclusion: claim.clone(),
    };
    let leaked = Certificate::ExistsElim {
        existential: Arc::new(Certificate::Hypothesis(0)),
        eigen: 4,
        body: Arc::new(Certificate::Hypothesis(1)),
        conclusion: claim,
    };
    assert_eq!(
        check(&theory, &goal, &leaked, Limits::default()),
        Err(CheckError::Rule)
    );
    let escaped = Goal {
        parameters: Vec::new(),
        premises: vec![premise],
        conclusion: p(Term::Eigen(4)),
    };
    assert_eq!(
        check(&theory, &escaped, &leaked, Limits::default()),
        Err(CheckError::Eigenvariable)
    );
    let nested = Goal::closed(Term::forall(
        atom.clone(),
        Term::forall(atom.clone(), Term::Truth),
    ));
    let collision = Certificate::ForallIntro {
        sort: atom.clone(),
        eigen: 5,
        body: Arc::new(Certificate::ForallIntro {
            sort: atom,
            eigen: 5,
            body: Arc::new(Certificate::Truth),
        }),
    };
    assert_eq!(
        check(&theory, &nested, &collision, Limits::default()),
        Err(CheckError::Eigenvariable)
    );
}

#[test]
fn the_registry_rejects_unproved_equations_and_the_bounded_search_returns_unknown() {
    let mut theory = Theory::default();
    let sort = Sort::base("A");
    for name in ["a", "b"] {
        theory.declare(name, sort.clone()).unwrap();
    }
    let claimed = Term::constant("a").equal(Term::constant("b"));
    let goal = Goal::closed(claimed.clone());
    assert_eq!(
        theory.register(
            "fabrication",
            claimed,
            &Certificate::Reflexivity(Term::constant("a")),
            Limits::default()
        ),
        Err(CheckError::Rule)
    );
    assert!(theory.theorem("fabrication").is_none());
    assert!(matches!(
        prove(&theory, &goal, Limits::default()).unwrap(),
        SearchResult::Unknown(UnknownReason::Unresolved)
    ));
    let valid = Goal::closed(Term::forall(sort, Term::Bound(0).equal(Term::Bound(0))));
    assert!(matches!(
        prove(&theory, &valid, Limits { steps: 2, depth: 2 }).unwrap(),
        SearchResult::Unknown(UnknownReason::Budget)
    ));
}

#[test]
fn equality_replacement_checks_a_typed_motive_and_a_capture_avoiding_witness() {
    let atom = Sort::base("A");
    let mut theory = Theory::default();
    for name in ["a", "b"] {
        theory.declare(name, atom.clone()).unwrap();
    }
    theory
        .declare("p", Sort::arrow(atom.clone(), Sort::Prop))
        .unwrap();
    let equality = Term::constant("a").equal(Term::constant("b"));
    let p = |term| Term::constant("p").apply(term);
    let goal = Goal {
        parameters: Vec::new(),
        premises: vec![equality, p(Term::constant("a"))],
        conclusion: p(Term::constant("b")),
    };
    let certificate = Certificate::Substitute {
        equality: Arc::new(Certificate::Hypothesis(0)),
        motive: Term::lambda(atom, p(Term::Bound(0))),
        evidence: Arc::new(Certificate::Hypothesis(1)),
    };
    check(&theory, &goal, &certificate, Limits::default()).unwrap();
}

#[test]
fn exact_arithmetic_certificate_replays_only_with_the_typed_local_premise() {
    use rssn::deduction::Rational;
    let x = Term::Parameter(0);
    let zero = Term::Real(Rational::default());
    let one = Term::Real(Rational::from_integer(1.into()));
    let two = Term::Real(Rational::from_integer(2.into()));
    let goal = Goal {
        parameters: vec![Sort::Real],
        premises: vec![Term::Truth, zero.less_equal(x.clone())],
        conclusion: one.clone().less_equal(x.clone().add_real(one)),
    };
    let theory = Theory::default();
    let certificate = proof(&theory, &goal);
    let supporting = check_with_support(&theory, &goal, &certificate, Limits::default()).unwrap();
    assert_eq!(
        supporting.premises().iter().copied().collect::<Vec<_>>(),
        [1]
    );
    let Certificate::OrderedReal { evidence, .. } = certificate.as_ref() else {
        panic!("expected a scoped arithmetic certificate")
    };
    let absent = Goal {
        premises: Vec::new(),
        ..goal.clone()
    };
    assert_eq!(
        check(&theory, &absent, &certificate, Limits::default()),
        Err(CheckError::Rule)
    );
    let false_claim = two.less_equal(x);
    let false_goal = Goal {
        conclusion: false_claim.clone(),
        ..goal
    };
    let forged = Certificate::OrderedReal {
        conclusion: false_claim,
        evidence: evidence.clone(),
    };
    assert_eq!(
        check(&theory, &false_goal, &forged, Limits::default()),
        Err(CheckError::Rule)
    );
}

#[test]
fn universal_elimination_interleaves_conditional_steps_and_scoped_instances() {
    let atom = Sort::base("A");
    let mut theory = Theory::default();
    for name in ["a", "b"] {
        theory.declare(name, atom.clone()).unwrap();
    }
    theory
        .declare("p", Sort::arrow(atom.clone(), Sort::Prop))
        .unwrap();
    theory
        .declare(
            "r",
            Sort::arrow(atom.clone(), Sort::arrow(atom.clone(), Sort::Prop)),
        )
        .unwrap();
    let p = |term| Term::constant("p").apply(term);
    let r = |a, b| Term::constant("r").apply(a).apply(b);
    let premise = Term::forall(
        atom.clone(),
        p(Term::Bound(0)).implies(Term::forall(atom, r(Term::Bound(1), Term::Bound(0)))),
    );
    let a = Term::constant("a");
    let goal = Goal {
        parameters: Vec::new(),
        premises: vec![premise, p(a.clone())],
        conclusion: r(a, Term::constant("b")),
    };
    assert!(
        matches!(proof(&theory, &goal).as_ref(), Certificate::ForallElim(at_a, _) if matches!(at_a.as_ref(), Certificate::ImpliesElim(..)))
    );
}

#[test]
fn search_builds_checked_extensionality_from_a_universal_premise() {
    let atom = Sort::base("A");
    let mut theory = Theory::default();
    for name in ["f", "g"] {
        theory
            .declare(name, Sort::arrow(atom.clone(), atom.clone()))
            .unwrap();
    }
    let f = Term::constant("f");
    let g = Term::constant("g");
    let premise = Term::forall(
        atom,
        f.clone()
            .apply(Term::Bound(0))
            .equal(g.clone().apply(Term::Bound(0))),
    );
    let goal = Goal {
        parameters: Vec::new(),
        premises: vec![premise],
        conclusion: f.equal(g),
    };
    assert!(matches!(
        proof(&theory, &goal).as_ref(),
        Certificate::Extensionality { .. }
    ));
}

#[test]
fn a_function_witness_is_synthesized_under_the_next_quantifier() {
    let atom = Sort::base("A");
    let function = Sort::arrow(atom.clone(), atom.clone());
    let x = Term::Bound(0);
    let f = Term::Bound(2);
    let g = Term::Bound(1);
    // ∀f. ∃g. ∀x. g(x) = f(f(x))
    let goal = Goal::closed(Term::forall(
        function.clone(),
        Term::exists(
            function,
            Term::forall(atom, g.apply(x.clone()).equal(f.clone().apply(f.apply(x)))),
        ),
    ));
    let certificate = proof(&Theory::default(), &goal);
    assert!(
        matches!(certificate.as_ref(), Certificate::ForallIntro { body, .. }
            if matches!(body.as_ref(), Certificate::ExistsIntro { witness: Term::Lambda(_, _), .. })
        )
    );
}

#[test]
fn replay_exports_closed_lemma_names_and_discharges_local_hypotheses() {
    let mut theory = Theory::default();
    theory.declare("p", Sort::Prop).unwrap();
    let theorem = Term::forall(Sort::Prop, Term::Bound(0).implies(Term::Bound(0)));
    theory
        .register(
            "identity",
            theorem,
            &Certificate::ForallIntro {
                sort: Sort::Prop,
                eigen: 1,
                body: Arc::new(Certificate::ImpliesIntro(
                    Term::Eigen(1),
                    Arc::new(Certificate::Hypothesis(0)),
                )),
            },
            Limits::default(),
        )
        .unwrap();
    let p = Term::constant("p");
    let goal = Goal {
        parameters: Vec::new(),
        premises: vec![Term::Truth],
        conclusion: p.clone().implies(p.clone()),
    };
    let certified =
        Certificate::ForallElim(Arc::new(Certificate::Theorem(Arc::from("identity"))), p);
    let support = check_with_support(&theory, &goal, &certified, Limits::default()).unwrap();
    assert!(support.premises().is_empty());
    assert!(support.theorems().contains("identity"));
    let local =
        Certificate::ImpliesIntro(Term::constant("p"), Arc::new(Certificate::Hypothesis(1)));
    assert!(
        check_with_support(&theory, &goal, &local, Limits::default())
            .unwrap()
            .premises()
            .is_empty()
    );
}

#[test]
fn goal_directed_quantifiers_project_conditional_pairs_and_substitute_checked_values() {
    let point = Sort::base("Point");
    let mut theory = Theory::default();
    for constant in ["first", "witness"] {
        theory.declare(constant, point.clone()).unwrap();
    }
    for operator in ["f", "g"] {
        theory
            .declare(operator, Sort::arrow(point.clone(), point.clone()))
            .unwrap();
    }
    for predicate in ["gate", "ready", "property"] {
        theory
            .declare(predicate, Sort::arrow(point.clone(), Sort::Prop))
            .unwrap();
    }
    let call = |f, arg| Term::constant(f).apply(arg);
    let at = Term::Bound(0);
    for width in 1..=4 {
        let f = |argument| call("f", argument);
        let g = |argument| call("g", argument);
        let property = |argument| call("property", argument);
        let ready = |argument| call("ready", argument);
        let gate = |argument| call("gate", argument);
        let iterate = |argument, count| (0..count).fold(argument, |previous, _| f(previous));

        // gate(z) is the only use of z, and the declared constant "first"
        // is not a suitable witness. The relevant property is inside a
        // conjunction reached only after two quantifiers and a conditional.
        let mut projection = property(iterate(at.clone(), width)).and(Term::Truth);
        for _ in 1..width {
            projection = Term::Truth.and(projection);
        }
        let conditional = Term::forall(
            point.clone(),
            gate(at.clone()).implies(Term::forall(point.clone(), projection)),
        );
        let vary = Term::forall(
            point.clone(),
            ready(at.clone()).implies(f(at.clone()).equal(g(at.clone()))),
        );
        let conclusion = Term::forall(
            point.clone(),
            ready(at.clone()).implies(property(iterate(g(at.clone()), width - 1))),
        );
        let premises = vec![
            conditional,
            gate(Term::constant("witness")),
            vary,
            Term::Truth,
        ];
        let goal = Goal {
            parameters: Vec::new(),
            premises,
            conclusion,
        };
        let certificate = proof(&theory, &goal);
        let support = check_with_support(&theory, &goal, &certificate, Limits::default()).unwrap();
        assert_eq!(
            support.premises().iter().copied().collect::<Vec<_>>(),
            [0, 1, 2]
        );
        let Certificate::ForallIntro { body, .. } = certificate.as_ref() else {
            panic!("no quantifier introduction")
        };
        let Certificate::ImpliesIntro(_, body) = body.as_ref() else {
            panic!("no conditional introduction")
        };
        assert!(matches!(body.as_ref(), Certificate::Substitute { .. }));
        for missing in [1, 2] {
            let mut absent = goal.clone();
            absent.premises[missing] = Term::Truth;
            assert!(matches!(
                prove(&theory, &absent, Limits::default()),
                Ok(SearchResult::Unknown(_))
            ));
            assert!(check(&theory, &absent, &certificate, Limits::default()).is_err());
        }
    }
}

#[test]
fn substitution_moves_selected_occurrences_and_function_values_at_their_declared_sort() {
    let point = Sort::base("Point");
    let function = Sort::arrow(point.clone(), point.clone());
    let mut theory = Theory::default();
    for c in ["a", "b"] {
        theory.declare(c, point.clone()).unwrap();
    }
    for c in ["f", "g"] {
        theory.declare(c, function.clone()).unwrap();
    }
    let a = Term::constant("a");
    let b = Term::constant("b");
    let f = Term::constant("f");
    let g = Term::constant("g");

    for width in 2..=5 {
        let sort = (0..width).fold(Sort::Prop, |codomain, _| {
            Sort::arrow(point.clone(), codomain)
        });
        let name = format!("p{width}");
        theory.declare(name.as_str(), sort).unwrap();
        let predicate = |head: &Term, suffix: &Term| {
            let p = Term::constant(name.as_str()).apply(head.clone().apply(a.clone()));
            (1..width).fold(p, |partial, _| partial.apply(suffix.clone()))
        };
        // One substitution transports the function head. A different
        // substitution affects the chosen tail occurrences of a and b.
        let premise = predicate(&f, &a);
        let goal = Goal {
            parameters: Vec::new(),
            premises: vec![
                f.clone().equal(g.clone()),
                a.clone().equal(b.clone()),
                premise,
            ],
            conclusion: predicate(&g, &b),
        };
        let certificate = proof(&theory, &goal);
        let support = check_with_support(&theory, &goal, &certificate, Limits::default()).unwrap();
        assert_eq!(
            support.premises().iter().copied().collect::<Vec<_>>(),
            [0, 1, 2]
        );
        let false_goal = Goal {
            premises: goal.premises[1..].to_vec(),
            ..goal
        };
        assert!(matches!(
            prove(&theory, &false_goal, Limits::default()),
            Ok(SearchResult::Unknown(_))
        ));
    }
}

#[test]
fn a_pointwise_equality_cannot_transport_a_different_eigenvariable() {
    let point = Sort::base("Point");
    let mut theory = Theory::default();
    for operator in ["f", "g"] {
        theory
            .declare(operator, Sort::arrow(point.clone(), point.clone()))
            .unwrap();
    }
    theory
        .declare("p", Sort::arrow(point.clone(), Sort::Prop))
        .unwrap();
    let at = Term::Bound(0);
    let different = Term::Bound(1);
    let call = |f, arg| Term::constant(f).apply(arg);
    let statement = |destination: Term| {
        Term::forall(
            point.clone(),
            Term::forall(
                point.clone(),
                call("f", different.clone())
                    .equal(call("g", different.clone()))
                    .and(call("p", call("f", destination.clone())))
                    .implies(call("p", call("g", destination))),
            ),
        )
    };
    let correct = Goal::closed(statement(different.clone()));
    let certificate = proof(&theory, &correct);
    let support = check_with_support(&theory, &correct, &certificate, Limits::default()).unwrap();
    assert!(support.premises().is_empty());
    let escaping = Goal::closed(statement(at));
    assert!(matches!(
        prove(&theory, &escaping, Limits::default()),
        Ok(SearchResult::Unknown(_))
    ));
    assert_eq!(
        check(&theory, &escaping, &certificate, Limits::default()),
        Err(CheckError::Rule)
    );
}

#[test]
fn proof_search_keeps_budget_and_unresolved_distinct() {
    let goal = Goal::closed(Term::Falsehood);
    let theory = Theory::default();
    assert!(matches!(
        prove(&theory, &goal, Limits { steps: 0, depth: 8 }),
        Ok(SearchResult::Unknown(UnknownReason::Budget))
    ));
    assert!(matches!(
        prove(&theory, &goal, Limits::default()),
        Ok(SearchResult::Unknown(UnknownReason::Unresolved))
    ));
}

#[test]
fn a_truncated_condition_witness_search_reports_budget() {
    let point = Sort::base("Point");
    let mut theory = Theory::default();
    for index in 0..25 {
        theory
            .declare(format!("d{index:02}"), point.clone())
            .unwrap();
    }
    for predicate in ["gate", "ready"] {
        theory
            .declare(predicate, Sort::arrow(point.clone(), Sort::Prop))
            .unwrap();
    }
    theory.declare("claim", Sort::Prop).unwrap();
    let claim = Term::constant("claim");
    let gate = |term| Term::constant("gate").apply(term);
    let ready = |term| Term::constant("ready").apply(term);
    let selected = Term::constant("d24");
    let guard = Term::forall(
        point,
        gate(Term::Bound(0)).implies(ready(Term::Bound(0)).implies(claim.clone())),
    );
    let condition = Term::Truth.implies(ready(selected.clone()));
    let mut premises = vec![guard.clone(), condition.clone()];
    premises.extend((0..25).map(|index| gate(Term::constant(format!("d{index:02}")))));
    let goal = Goal {
        parameters: Vec::new(),
        premises,
        conclusion: claim,
    };
    assert!(matches!(
        prove(
            &theory,
            &goal,
            Limits {
                steps: 1_000_000,
                depth: 128
            }
        ),
        Ok(SearchResult::Unknown(UnknownReason::Budget))
    ));
    let focused = Goal {
        premises: vec![guard, condition, gate(selected)],
        ..goal
    };
    proof(&theory, &focused);
}

#[test]
fn existential_elimination_from_a_quantified_conditional_keeps_its_witness_local() {
    let point = Sort::base("Point");
    let mut theory = Theory::default();
    for constant in ["first", "witness"] {
        theory.declare(constant, point.clone()).unwrap();
    }
    for predicate in ["gate", "tag"] {
        theory
            .declare(predicate, Sort::arrow(point.clone(), Sort::Prop))
            .unwrap();
    }
    theory.declare("claim", Sort::Prop).unwrap();
    let claim = Term::constant("claim");
    let gate = |term| Term::constant("gate").apply(term);
    let tag = |term| Term::constant("tag").apply(term);
    let witness = Term::constant("witness");
    let quantified = Term::forall(
        point.clone(),
        gate(Term::Bound(0)).implies(Term::exists(
            point.clone(),
            tag(Term::Bound(0)).and(Term::Bound(1).equal(witness.clone())),
        )),
    );
    let finish = Term::forall(point, tag(Term::Bound(0)).implies(claim.clone()));
    let goal = Goal {
        parameters: Vec::new(),
        premises: vec![quantified, gate(witness.clone()), finish],
        conclusion: claim,
    };
    let certificate = proof(&theory, &goal);
    assert!(matches!(
        certificate.as_ref(),
        Certificate::ExistsElim { .. }
    ));
    let support = check_with_support(&theory, &goal, &certificate, Limits::default()).unwrap();
    assert_eq!(
        support.premises().iter().copied().collect::<Vec<_>>(),
        [0, 1, 2]
    );
    let invalid = Goal {
        conclusion: tag(witness),
        ..goal
    };
    assert!(matches!(
        prove(&theory, &invalid, Limits::default()),
        Ok(SearchResult::Unknown(_))
    ));
    assert_eq!(
        check(&theory, &invalid, &certificate, Limits::default()),
        Err(CheckError::Rule)
    );
}

#[test]
fn conjunctive_conditions_choose_compound_witnesses_and_retry_failed_candidates() {
    let point = Sort::base("Point");
    let mut theory = Theory::default();
    for index in 0..28 {
        theory
            .declare(format!("d{index:02}"), point.clone())
            .unwrap();
    }
    theory.declare("z", point.clone()).unwrap();
    theory
        .declare("wrap", Sort::arrow(point.clone(), point.clone()))
        .unwrap();
    for predicate in ["gate", "ready"] {
        theory
            .declare(predicate, Sort::arrow(point.clone(), Sort::Prop))
            .unwrap();
    }
    theory.declare("claim", Sort::Prop).unwrap();
    let claim = Term::constant("claim");
    let gate = |term| Term::constant("gate").apply(term);
    let ready = |term| Term::constant("ready").apply(term);
    let wrap = |term| Term::constant("wrap").apply(term);
    let witness = wrap(Term::constant("z"));
    let premise = Term::forall(
        point,
        gate(Term::Bound(0))
            .and(ready(Term::Bound(0)))
            .implies(Term::Truth.and(claim.clone())),
    );
    let goal = Goal {
        parameters: Vec::new(),
        premises: vec![
            premise,
            gate(wrap(Term::constant("d00"))),
            gate(witness.clone()),
            ready(witness),
        ],
        conclusion: claim,
    };
    let certificate = proof(&theory, &goal);
    let support = check_with_support(&theory, &goal, &certificate, Limits::default()).unwrap();
    assert_eq!(
        support.premises().iter().copied().collect::<Vec<_>>(),
        [0, 2, 3]
    );
    let mut blocked = goal.clone();
    blocked.premises[3] = ready(Term::constant("z"));
    assert!(matches!(
        prove(&theory, &blocked, Limits::default()),
        Ok(SearchResult::Unknown(_))
    ));
    assert!(check(&theory, &blocked, &certificate, Limits::default()).is_err());
}

#[test]
fn substitution_under_a_lambda_preserves_its_bound_argument() {
    let point = Sort::base("Point");
    let function = Sort::arrow(point.clone(), point.clone());
    let mut theory = Theory::default();
    for constant in ["a", "b"] {
        theory.declare(constant, point.clone()).unwrap();
    }
    theory
        .declare("f", Sort::arrow(point.clone(), function.clone()))
        .unwrap();
    theory
        .declare("observe", Sort::arrow(function, Sort::Prop))
        .unwrap();
    let a = Term::constant("a");
    let b = Term::constant("b");
    let observe = |first, second| {
        Term::constant("observe").apply(Term::lambda(
            point.clone(),
            Term::constant("f").apply(first).apply(second),
        ))
    };
    let goal = Goal {
        parameters: Vec::new(),
        premises: vec![a.clone().equal(b.clone()), observe(Term::Bound(0), a)],
        conclusion: observe(Term::Bound(0), b.clone()),
    };
    let certificate = proof(&theory, &goal);
    assert!(matches!(
        certificate.as_ref(),
        Certificate::Substitute { .. }
    ));
    let invalid = Goal {
        conclusion: observe(b.clone(), b),
        ..goal
    };
    assert!(matches!(
        prove(&theory, &invalid, Limits::default()),
        Ok(SearchResult::Unknown(_))
    ));
    assert_eq!(
        check(&theory, &invalid, &certificate, Limits::default()),
        Err(CheckError::Rule)
    );
}

#[test]
fn substitution_can_use_a_function_equality_proved_by_extensionality() {
    let point = Sort::base("Point");
    let function = Sort::arrow(point.clone(), point.clone());
    let mut theory = Theory::default();
    for name in ["f", "g"] {
        theory.declare(name, function.clone()).unwrap();
    }
    theory
        .declare("observe", Sort::arrow(function, Sort::Prop))
        .unwrap();
    let f = Term::constant("f");
    let g = Term::constant("g");
    let at = Term::Bound(0);
    let observe = |value| Term::constant("observe").apply(value);
    let goal = Goal {
        parameters: Vec::new(),
        premises: vec![
            Term::forall(
                point,
                f.clone().apply(at.clone()).equal(g.clone().apply(at)),
            ),
            observe(f),
        ],
        conclusion: observe(g),
    };
    let certificate = proof(&theory, &goal);
    assert!(
        matches!(certificate.as_ref(), Certificate::Substitute { equality, .. }
        if matches!(equality.as_ref(), Certificate::Extensionality { .. }))
    );
}

fn register_function_alias(
    theory: &mut Theory,
    point: &Sort,
    name: &str,
) {
    let function = Sort::arrow(point.clone(), point.clone());
    let witness = Term::lambda(point.clone(), Term::Eigen(0).apply(Term::Bound(0)));
    let instance = Term::exists(
        function.clone(),
        Term::Truth.and(Term::Bound(0).equal(witness.clone())),
    );
    let lemma = Term::forall(
        function.clone(),
        Term::exists(
            function.clone(),
            Term::Truth.and(Term::Bound(0).equal(Term::lambda(
                point.clone(),
                Term::Bound(2).apply(Term::Bound(0)),
            ))),
        ),
    );
    let proof = Certificate::ForallIntro {
        sort: function,
        eigen: 0,
        body: Arc::new(Certificate::ExistsIntro {
            statement: instance,
            witness: witness.clone(),
            evidence: Arc::new(Certificate::AndIntro(
                Arc::new(Certificate::Truth),
                Arc::new(Certificate::Reflexivity(witness)),
            )),
        }),
    };
    theory
        .register(name, lemma, &proof, Limits::default())
        .unwrap();
}

#[test]
fn unrelated_existential_theorems_leave_open_substitution_proofs_available() {
    let point = Sort::base("Point");
    let mut theory = Theory::default();
    for (name, sort) in [
        ("00/alias", point.clone()),
        ("01/alias", Sort::base("Other")),
    ] {
        register_function_alias(&mut theory, &sort, name);
    }
    theory.declare("witness", point.clone()).unwrap();
    for name in ["f", "g"] {
        theory
            .declare(name, Sort::arrow(point.clone(), point.clone()))
            .unwrap();
    }
    for name in ["gate", "ready"] {
        theory
            .declare(name, Sort::arrow(point.clone(), Sort::Prop))
            .unwrap();
    }
    theory
        .declare(
            "tile",
            Sort::arrow(point.clone(), Sort::arrow(point.clone(), Sort::Prop)),
        )
        .unwrap();
    let at = Term::Bound(0);
    let call = |name, term| Term::constant(name).apply(term);
    let tile = |x, y| call("tile", x).apply(y);
    let iterate = |term, width| (0..width).fold(term, |previous, _| call("f", previous));
    for width in 1..=4 {
        let packed = Term::forall(
            point.clone(),
            call("gate", at.clone()).implies(Term::forall(
                point.clone(),
                Term::Truth.and(tile(at.clone(), iterate(at.clone(), width))),
            )),
        );
        let equal = Term::forall(
            point.clone(),
            call("ready", at.clone()).implies(call("f", at.clone()).equal(call("g", at.clone()))),
        );
        let goal = Goal {
            parameters: Vec::new(),
            premises: vec![
                packed,
                call("gate", Term::constant("witness")),
                equal,
                Term::Truth,
            ],
            conclusion: Term::forall(
                point.clone(),
                call("ready", at.clone())
                    .implies(tile(at.clone(), iterate(call("g", at.clone()), width - 1))),
            ),
        };
        let certificate = proof(&theory, &goal);
        let support = check_with_support(&theory, &goal, &certificate, Limits::default()).unwrap();
        assert_eq!(
            support.premises().iter().copied().collect::<Vec<_>>(),
            [0, 1, 2]
        );
        assert!(support.theorems().is_empty());

        let mut blocked = goal.clone();
        blocked.premises[1] = Term::Truth;
        assert!(matches!(
            prove(&theory, &blocked, Limits::default()),
            Ok(SearchResult::Unknown(_))
        ));
        assert!(check(&theory, &blocked, &certificate, Limits::default()).is_err());
    }
}

#[test]
fn relevant_cases_cross_alternating_quantifiers_without_using_independent_lemmas() {
    let point = Sort::base("Point");
    let mut theory = Theory::default();
    for (name, sort) in [
        ("00/alias", point.clone()),
        ("01/alias", Sort::base("Other")),
    ] {
        register_function_alias(&mut theory, &sort, name);
    }
    theory.declare("anchor", point.clone()).unwrap();
    for name in ["gate", "tag", "local"] {
        theory
            .declare(name, Sort::arrow(point.clone(), Sort::Prop))
            .unwrap();
    }
    theory.declare("claim", Sort::Prop).unwrap();
    let claim = Term::constant("claim");
    let anchor = Term::constant("anchor");
    let guard = |term| Term::constant("gate").apply(term);
    let tag = |term| Term::constant("tag").apply(term);
    let local = |term| Term::constant("local").apply(term);
    let finish = Term::forall(point.clone(), tag(Term::Bound(0)).implies(claim.clone()));
    let mut formula = tag(Term::Bound(0));
    for layers in 1..=4 {
        formula = Term::forall(
            point.clone(),
            guard(Term::Bound(0)).implies(Term::exists(
                point.clone(),
                local(Term::Bound(0)).and(formula),
            )),
        );
        let goal = Goal {
            parameters: Vec::new(),
            premises: vec![
                guard(anchor.clone()),
                formula.clone(),
                finish.clone(),
                Term::Truth,
            ],
            conclusion: claim.clone(),
        };
        let certificate = proof(&theory, &goal);
        let support = check_with_support(&theory, &goal, &certificate, Limits::default()).unwrap();
        assert_eq!(
            support.premises().iter().copied().collect::<Vec<_>>(),
            [0, 1, 2],
            "{layers} layers"
        );
        assert!(support.theorems().is_empty());
        assert!(matches!(
            prove(
                &theory,
                &goal,
                Limits {
                    steps: 64,
                    depth: 128
                }
            ),
            Ok(SearchResult::Unknown(UnknownReason::Budget))
        ));
        let leaked = Goal {
            conclusion: tag(anchor.clone()),
            ..goal
        };
        assert!(matches!(
            prove(&theory, &leaked, Limits::default()),
            Ok(SearchResult::Unknown(_))
        ));
        assert!(check(&theory, &leaked, &certificate, Limits::default()).is_err());
    }
}

#[test]
fn independent_quantified_conjunctions_do_not_crowd_out_the_matching_plan() {
    let point = Sort::base("Point");
    let mut theory = Theory::default();
    for index in 0..24 {
        let independent = Sort::base(format!("Other{index}"));
        let mut formula = Term::Truth;
        let mut evidence = Arc::new(Certificate::Truth);
        for _ in 0..5 {
            formula = Term::Truth.and(formula);
            evidence = Arc::new(Certificate::AndIntro(
                Arc::new(Certificate::Truth),
                evidence,
            ));
        }
        theory
            .register(
                format!("independent/{index:02}"),
                Term::forall(independent.clone(), formula),
                &Certificate::ForallIntro {
                    sort: independent,
                    eigen: 0,
                    body: evidence,
                },
                Limits::default(),
            )
            .unwrap();
    }
    theory
        .declare("p", Sort::arrow(point.clone(), Sort::Prop))
        .unwrap();
    let conclude = Term::constant("p").apply(Term::Parameter(0));
    let mut body = Term::constant("p").apply(Term::Bound(0));
    for _ in 0..7 {
        body = Term::Truth.and(body);
    }
    let goal = Goal {
        parameters: vec![point.clone()],
        premises: vec![Term::forall(point, body)],
        conclusion: conclude,
    };
    let certificate = proof(&theory, &goal);
    let support = check_with_support(&theory, &goal, &certificate, Limits::default()).unwrap();
    assert_eq!(support.premises().iter().copied().collect::<Vec<_>>(), [0]);
    assert!(support.theorems().is_empty());
}

#[test]
fn substitution_continues_after_a_proved_but_unhelpful_equality_instance() {
    let point = Sort::base("Point");
    let mut theory = Theory::default();
    for name in ["decoy", "useful", "target"] {
        theory.declare(name, point.clone()).unwrap();
    }
    theory
        .declare("f", Sort::arrow(point.clone(), point.clone()))
        .unwrap();
    for name in ["allowed", "p"] {
        theory
            .declare(name, Sort::arrow(point.clone(), Sort::Prop))
            .unwrap();
    }
    let call = |name, value| Term::constant(name).apply(value);
    let target = Term::constant("target");
    let useful = Term::constant("useful");
    let example = Goal {
        parameters: Vec::new(),
        premises: vec![
            Term::forall(
                point,
                call("allowed", Term::Bound(0))
                    .implies(target.clone().equal(call("f", Term::Bound(0)))),
            ),
            call("allowed", Term::constant("decoy")),
            call("allowed", useful.clone()),
            call("p", call("f", useful)),
        ],
        conclusion: call("p", target),
    };
    let certificate = proof(&theory, &example);
    let support = check_with_support(&theory, &example, &certificate, Limits::default()).unwrap();
    assert_eq!(
        support.premises().iter().copied().collect::<Vec<_>>(),
        [0, 2, 3]
    );
    let mut blocked = example;
    blocked.premises[2] = Term::Truth;
    assert!(matches!(
        prove(&theory, &blocked, Limits::default()),
        Ok(SearchResult::Unknown(UnknownReason::Unresolved))
    ));
    assert!(check(&theory, &blocked, &certificate, Limits::default()).is_err());
}

#[test]
fn the_fallback_can_guess_a_witness_to_a_condition_that_requires_its_own_proof() {
    let point = Sort::base("Point");
    let mut theory = Theory::default();
    theory.declare("candidate", point.clone()).unwrap();
    theory
        .declare("ready", Sort::arrow(point.clone(), Sort::Prop))
        .unwrap();
    for symbol in ["given", "claim"] {
        theory.declare(symbol, Sort::Prop).unwrap();
    }
    let given = Term::constant("given");
    let claim = Term::constant("claim");
    let ready = |x| Term::constant("ready").apply(x);
    let goal = Goal {
        parameters: Vec::new(),
        premises: vec![
            Term::forall(point, ready(Term::Bound(0)).implies(claim.clone())),
            given.clone().implies(ready(Term::constant("candidate"))),
            given,
        ],
        conclusion: claim,
    };
    let certificate = proof(&theory, &goal);
    let support = check_with_support(&theory, &goal, &certificate, Limits::default()).unwrap();
    assert_eq!(
        support.premises().iter().copied().collect::<Vec<_>>(),
        [0, 1, 2]
    );
    let mut blocked = goal;
    blocked.premises.pop();
    assert!(matches!(
        prove(&theory, &blocked, Limits::default()),
        Ok(SearchResult::Unknown(UnknownReason::Unresolved))
    ));
}

#[test]
fn closure_classes_link_named_functions_through_arithmetic_and_bound_arguments() {
    use rssn::deduction::Rational;
    let mut theory = Theory::default();
    let unary = Sort::arrow(Sort::Real, Sort::Real);
    for symbol in ["f", "g"] {
        theory.declare(symbol, unary.clone()).unwrap();
    }
    for symbol in ["a", "b"] {
        theory.declare(symbol, Sort::Real).unwrap();
    }
    let a = Term::constant("a");
    let b = Term::constant("b");
    let f = Term::constant("f");
    let g = Term::constant("g");
    let two = Term::Real(Rational::from_integer(2.into()));
    for width in 1..=4 {
        let name = format!("alias_{width}");
        let alias_sort = (0..width).fold(Sort::Real, |inner, _| Sort::arrow(Sort::Real, inner));
        theory.declare(name.as_str(), alias_sort).unwrap();
        let alias = Term::constant(name.as_str());
        let closure = |head: &Term, offset: &Term, index| {
            let body = head
                .clone()
                .apply(Term::Bound(index))
                .multiply_real(two.clone())
                .add_real(offset.clone());
            (0..width).fold(body, |inner, _| Term::lambda(Sort::Real, inner))
        };
        let known = closure(&f, &a, width - 1);
        let target = closure(&g, &b, width - 1);
        let goal = Goal {
            parameters: Vec::new(),
            premises: vec![
                alias.clone().equal(known),
                f.clone().equal(g.clone()),
                a.clone().less_equal(b.clone()),
                b.clone().less_equal(a.clone()),
                Term::Truth,
            ],
            conclusion: alias.clone().equal(target),
        };
        let certificate = proof(&theory, &goal);
        assert!(matches!(
            certificate.as_ref(),
            Certificate::Transitivity(..)
        ));
        let support = check_with_support(&theory, &goal, &certificate, Limits::default()).unwrap();
        assert_eq!(
            support.premises().iter().copied().collect::<Vec<_>>(),
            [0, 1, 2, 3]
        );
        if width > 1 {
            let captured = Goal {
                conclusion: alias.equal(closure(&g, &b, 0)),
                ..goal.clone()
            };
            assert!(matches!(
                prove(&theory, &captured, Limits::default()),
                Ok(SearchResult::Unknown(_))
            ));
            assert_eq!(
                check(&theory, &captured, &certificate, Limits::default()),
                Err(CheckError::Rule)
            );
        }
        let mut missing = goal;
        missing.premises[3] = Term::Truth;
        assert!(matches!(
            prove(&theory, &missing, Limits::default()),
            Ok(SearchResult::Unknown(_))
        ));
        assert!(check(&theory, &missing, &certificate, Limits::default()).is_err());
    }
}

#[test]
fn a_replayed_graph_transport_is_reused_and_preserves_theorem_and_premise_sources() {
    let point = Sort::base("Point");
    let function = Sort::arrow(point.clone(), point.clone());
    let mut theory = Theory::default();
    for name in ["f", "g"] {
        theory.declare(name, function.clone()).unwrap();
    }
    theory
        .declare("observes", Sort::arrow(function, Sort::Prop))
        .unwrap();
    let f = Term::constant("f");
    let g = Term::constant("g");
    let eta = |value: &Term| Term::lambda(point.clone(), value.clone().apply(Term::Bound(0)));
    let eta_f = eta(&f);
    theory
        .register(
            "function-eta",
            f.clone().equal(eta_f.clone()),
            &Certificate::Extensionality {
                left: f.clone(),
                right: eta_f,
                eigen: 0,
                body: Arc::new(Certificate::Reflexivity(f.clone().apply(Term::Eigen(0)))),
            },
            Limits::default(),
        )
        .unwrap();
    let observes = |value| Term::constant("observes").apply(value);
    let target = observes(eta(&g));
    let goal = Goal {
        parameters: Vec::new(),
        premises: vec![f.clone().equal(g), observes(f), Term::Truth],
        conclusion: target.clone().and(target),
    };
    let certificate = proof(&theory, &goal);
    let Certificate::AndIntro(left, right) = certificate.as_ref() else {
        panic!("expected a conjunction")
    };
    assert!(matches!(left.as_ref(), Certificate::Substitute { .. }));
    assert!(Arc::ptr_eq(left, right));
    let support = check_with_support(&theory, &goal, &certificate, Limits::default()).unwrap();
    assert_eq!(
        support.premises().iter().copied().collect::<Vec<_>>(),
        [0, 1]
    );
    assert_eq!(
        support
            .theorems()
            .iter()
            .map(AsRef::as_ref)
            .collect::<Vec<_>>(),
        ["function-eta"]
    );
}

#[test]
fn congruence_under_quantifiers_does_not_move_a_bound_variable_or_discharge_a_guard() {
    let point = Sort::base("Point");
    let mut theory = Theory::default();
    for name in ["p", "q"] {
        theory
            .declare(name, Sort::arrow(point.clone(), Sort::Prop))
            .unwrap();
    }
    theory.declare("guard", Sort::Prop).unwrap();
    let p = Term::constant("p");
    let q = Term::constant("q");
    let guard = Term::constant("guard");
    let quantified = |predicate: &Term, index| {
        Term::forall(
            point.clone(),
            Term::exists(point.clone(), predicate.clone().apply(Term::Bound(index))),
        )
    };
    let equality = quantified(&p, 1).equal(quantified(&q, 1));
    let condition = guard.clone().implies(p.clone().equal(q.clone()));
    let goal = Goal {
        parameters: Vec::new(),
        premises: vec![condition.clone(), guard],
        conclusion: equality.clone(),
    };
    let certificate = proof(&theory, &goal);
    let support = check_with_support(&theory, &goal, &certificate, Limits::default()).unwrap();
    assert_eq!(
        support.premises().iter().copied().collect::<Vec<_>>(),
        [0, 1]
    );
    for blocked in [
        Goal {
            conclusion: quantified(&p, 1).equal(quantified(&q, 0)),
            ..goal.clone()
        },
        Goal {
            premises: vec![condition],
            ..goal
        },
    ] {
        assert!(matches!(
            prove(&theory, &blocked, Limits::default()),
            Ok(SearchResult::Unknown(_))
        ));
        assert!(check(&theory, &blocked, &certificate, Limits::default()).is_err());
    }
}

#[test]
fn a_graph_fact_proved_inside_one_disjunct_cannot_be_reused_in_the_other() {
    use rssn::deduction::Rational;
    let point = Sort::base("Point");
    let mut theory = Theory::default();
    for name in ["a", "b"] {
        theory.declare(name, point.clone()).unwrap();
    }
    let function = Sort::arrow(point.clone(), point.clone());
    theory
        .declare("score", Sort::arrow(function, Sort::Real))
        .unwrap();
    let bounded = |value| {
        Term::constant("score")
            .apply(Term::lambda(point.clone(), value))
            .less_equal(Term::Real(Rational::default()))
    };
    let a = Term::constant("a");
    let b = Term::constant("b");
    let equality = a.clone().equal(b.clone());
    let goal = Goal {
        parameters: Vec::new(),
        premises: vec![equality.clone().or(b.clone().equal(a.clone())), bounded(a)],
        conclusion: bounded(b),
    };
    let certificate = proof(&theory, &goal);
    let Certificate::OrElim { left, right, .. } = certificate.as_ref() else {
        panic!("expected a disjunction elimination")
    };
    assert!(matches!(left.as_ref(), Certificate::Substitute { .. }));
    assert!(matches!(right.as_ref(), Certificate::Substitute { .. }));
    assert!(!Arc::ptr_eq(left, right));
    let support = check_with_support(&theory, &goal, &certificate, Limits::default()).unwrap();
    assert_eq!(
        support.premises().iter().copied().collect::<Vec<_>>(),
        [0, 1]
    );
    let mut blocked = goal;
    blocked.premises[0] = equality.or(Term::Truth);
    assert!(matches!(
        prove(&theory, &blocked, Limits::default()),
        Ok(SearchResult::Unknown(_))
    ));
    assert!(check(&theory, &blocked, &certificate, Limits::default()).is_err());
}
