//! Replay and scope regressions for typed congruence and polynomial search.

use std::sync::Arc;

use rssn::deduction::Context;
use rssn::deduction::Rational;
use rssn::deduction::higher_order::Certificate;
use rssn::deduction::higher_order::Goal;
use rssn::deduction::higher_order::Limits;
use rssn::deduction::higher_order::PolynomialIdentity;
use rssn::deduction::higher_order::SearchResult;
use rssn::deduction::higher_order::Sort;
use rssn::deduction::higher_order::Term;
use rssn::deduction::higher_order::Theory;
use rssn::deduction::higher_order::check;
use rssn::deduction::higher_order::check_with_support;
use rssn::deduction::higher_order::prove;
use rssn::graph::Graph;
use rssn::graph::TypedGraphQuery;
use rssn::graph::TypedGraphResult;
use rssn::graph::op::core;
use rssn::graph::prove_typed_graph_candidate;

fn number(value: i32) -> Term {
    Term::Real(Rational::from_integer(value.into()))
}

fn square(x: &Term) -> Term {
    x.clone().multiply_real(x.clone())
}

fn proof(goal: &Goal) -> Arc<Certificate> {
    let theory = Theory::default();
    let result = prove(&theory, goal, Limits::default()).unwrap();
    let SearchResult::Proven(proof) = result else {
        panic!("no proof for {goal:?}")
    };
    check(&theory, goal, &proof, Limits::default()).unwrap();
    proof
}

#[test]
fn cancel_only_under_a_replayed_strict_guard() {
    let [x, y, z] = [0, 1, 2].map(Term::Parameter);
    let equation = x
        .clone()
        .multiply_real(y.clone())
        .equal(x.clone().multiply_real(z.clone()));
    let mut goal = Goal {
        parameters: vec![Sort::Real; 3],
        premises: vec![equation, number(0).less(x.clone()), Term::Truth],
        conclusion: y.equal(z),
    };
    let certificate = proof(&goal);
    let theory = Theory::default();
    let support = check_with_support(&theory, &goal, &certificate, Limits::default()).unwrap();
    assert_eq!(
        support.premises().iter().copied().collect::<Vec<_>>(),
        [0, 1]
    );
    goal.premises[1] = number(0).less_equal(x);
    assert!(check(&theory, &goal, &certificate, Limits::default()).is_err());
    assert!(matches!(
        prove(&theory, &goal, Limits::default()),
        Ok(SearchResult::Unknown(_))
    ));
}

#[test]
fn eliminate_a_formal_inverse_before_replay() {
    let x = Term::Parameter(0);
    let mut goal = Goal {
        parameters: vec![Sort::Real],
        premises: vec![square(&x).multiply_real(x.clone()).equal(number(0))],
        conclusion: x.clone().equal(number(0)),
    };
    let certificate = proof(&goal);
    let Certificate::Polynomial(identity) = certificate.as_ref() else {
        panic!("expected radical identity")
    };
    assert!(identity.power >= 3);
    assert!(identity.guards.is_empty());
    let mut forged = identity.as_ref().clone();
    forged.power = 1;
    let theory = Theory::default();
    assert!(
        check(
            &theory,
            &goal,
            &Certificate::Polynomial(Arc::new(forged)),
            Limits::default()
        )
        .is_err()
    );
    goal.premises[0] = x.equal(number(1));
    assert!(check(&theory, &goal, &certificate, Limits::default()).is_err());
}

#[test]
fn multiply_and_cancel_rows_across_two_distinct_equations() {
    let [x, y, z, w] = [0, 1, 2, 3].map(Term::Parameter);
    let goal = Goal {
        parameters: vec![Sort::Real; 4],
        premises: vec![
            x.clone().multiply_real(y.clone()).equal(z.clone()),
            y.multiply_real(w.clone()).equal(number(1)),
            Term::Truth,
        ],
        conclusion: z.multiply_real(w).equal(x),
    };
    let certificate = proof(&goal);
    let support =
        check_with_support(&Theory::default(), &goal, &certificate, Limits::default()).unwrap();
    assert_eq!(
        support.premises().iter().copied().collect::<Vec<_>>(),
        [0, 1]
    );
}

#[test]
fn a_nonpositive_sum_of_weighted_squares_annuls_each_component() {
    let [f, x, y] = [0, 1, 2].map(Term::Parameter);
    let value = f.apply(x.clone());
    let difference = x.add_real(number(-1).multiply_real(y));
    let expression = number(3)
        .multiply_real(square(&value))
        .add_real(square(&difference));
    let mut goal = Goal {
        parameters: vec![Sort::arrow(Sort::Real, Sort::Real), Sort::Real, Sort::Real],
        premises: vec![expression.clone().less_equal(number(0))],
        conclusion: value.equal(number(0)),
    };
    let certificate = proof(&goal);
    goal.premises[0] = number(0).less_equal(expression);
    assert!(check(&Theory::default(), &goal, &certificate, Limits::default()).is_err());
}

#[test]
fn signed_squares_and_odd_powers_cannot_prove_false_equalities() {
    let x = Term::Parameter(0);
    let goal = Goal {
        parameters: vec![Sort::Real],
        premises: vec![],
        conclusion: x.clone().equal(number(0)),
    };
    let forged = PolynomialIdentity {
        conclusion: goal.conclusion.clone(),
        power: 2,
        guards: vec![],
        squares: vec![(Rational::from_integer((-1).into()), x)],
        cofactors: vec![],
    };
    let verify = |goal: &Goal, identity| {
        check(
            &Theory::default(),
            goal,
            &Certificate::Polynomial(Arc::new(identity)),
            Limits::default(),
        )
    };
    assert!(verify(&goal, forged).is_err());
    let wrong = Goal::closed(number(-1).equal(number(0)));
    let forged = PolynomialIdentity {
        conclusion: wrong.conclusion.clone(),
        power: 1,
        guards: vec![],
        squares: vec![(Rational::from_integer(1.into()), number(1))],
        cofactors: vec![],
    };
    assert!(verify(&wrong, forged).is_err());
}

#[test]
fn a_proof_pointer_is_local_to_one_case() {
    let p = Term::Parameter(0);
    let q = Term::Parameter(1);
    let goal = Goal {
        parameters: vec![Sort::Prop; 2],
        premises: vec![p.clone().or(q)],
        conclusion: p.clone(),
    };
    let body = Arc::new(Certificate::Hypothesis(1));
    let forged = Certificate::OrElim {
        choice: Arc::new(Certificate::Hypothesis(0)),
        left: Arc::clone(&body),
        right: body,
        conclusion: p,
    };
    assert!(check(&Theory::default(), &goal, &forged, Limits::default()).is_err());
}

#[test]
fn a_long_congruence_path_is_balanced_and_retains_each_source() {
    let sort = Sort::base("point");
    let mut parameters = vec![sort.clone(); 49];
    parameters.push(Sort::arrow(sort.clone(), sort));
    let call = |index| Term::Parameter(49).apply(Term::Parameter(index));
    let goal = Goal {
        parameters,
        premises: (0..48)
            .map(|i| Term::Parameter(i + 1).equal(Term::Parameter(i)))
            .collect(),
        conclusion: call(0).equal(call(48)),
    };
    let limits = Limits {
        steps: 65_536,
        depth: 20,
    };
    let theory = Theory::default();
    let SearchResult::Proven(certificate) = prove(&theory, &goal, limits).unwrap() else {
        panic!("missing balanced path")
    };
    let support = check_with_support(&theory, &goal, &certificate, limits).unwrap();
    assert_eq!(support.premises().len(), 48);
}

#[test]
fn graph_integer_powers_are_replayed_without_using_class_membership_as_evidence() {
    let mut graph = Graph::new();
    let x = graph.sym("x");
    let y = graph.sym("y");
    let two = graph.int(2);
    let sum = graph.node(core::ADD, &[x, y]);
    let lhs = graph.node(core::POW, &[sum, two]);
    let xx = graph.node(core::POW, &[x, two]);
    let yy = graph.node(core::POW, &[y, two]);
    let cross = graph.node(core::MUL, &[two, x, y]);
    let rhs = graph.node(core::ADD, &[xx, cross, yy]);
    graph.union(lhs, rhs);
    graph.union(lhs, x);
    graph.rebuild();
    let query = TypedGraphQuery {
        left: lhs,
        right: rhs,
        bindings: &[(x, Sort::Real), (y, Sort::Real)],
        premises: &[],
    };
    let theory = Theory::default();
    let context = Context::default();
    let verify = |query: &TypedGraphQuery<'_>| {
        prove_typed_graph_candidate(&graph, &context, &theory, query, Limits::default())
    };
    assert!(matches!(verify(&query), Ok(TypedGraphResult::Proven(_))));
    assert!(matches!(
        verify(&TypedGraphQuery { right: x, ..query }),
        Ok(TypedGraphResult::Unknown(_))
    ));
}

#[test]
fn arithmetic_and_congruence_exchange_without_assuming_injectivity() {
    // x ≤ y ≤ x, 0 < f(x) entail 0 < f(x)+f(y). The inequality
    // mentioning g is unrelated and must not survive support contraction.
    let [x, y, f, g] = [0, 1, 2, 3].map(Term::Parameter);
    let fx = f.clone().apply(x.clone());
    let fy = f.apply(y.clone());
    let unary = Sort::arrow(Sort::Real, Sort::Real);
    let mut goal = Goal {
        parameters: vec![Sort::Real, Sort::Real, unary.clone(), unary],
        premises: vec![
            x.clone().less_equal(y.clone()),
            y.clone().less_equal(x.clone()),
            number(0).less(fx.clone()),
            number(0).less(g.apply(x.clone())),
        ],
        conclusion: number(0).less(fx.clone().add_real(fy.clone())),
    };
    let theory = Theory::default();
    let certificate = proof(&goal);
    let support = check_with_support(&theory, &goal, &certificate, Limits::default()).unwrap();
    assert_eq!(
        support.premises().iter().copied().collect::<Vec<_>>(),
        [0, 1, 2]
    );

    // Replaying the same proof with a weaker assumption must fail.
    goal.premises[1] = Term::Truth;
    assert!(check(&theory, &goal, &certificate, Limits::default()).is_err());
    goal.premises = vec![fx.equal(fy)];
    goal.conclusion = x.equal(y);
    assert!(matches!(
        prove(&theory, &goal, Limits::default()),
        Ok(SearchResult::Unknown(_))
    ));
}

#[test]
fn order_equality_unlocks_a_second_application_class_in_a_later_round() {
    // The pair of inequalities forces f(x)+1 = z, but only after the
    // first exchange has identified f(x) and f(y).
    let [x, y, z, f, h] = [0, 1, 2, 3, 4].map(Term::Parameter);
    let a = f.clone().apply(x.clone()).add_real(number(1));
    let b = f.apply(y.clone()).add_real(number(1));
    let unary = Sort::arrow(Sort::Real, Sort::Real);
    let goal = Goal {
        parameters: vec![Sort::Real, Sort::Real, Sort::Real, unary.clone(), unary],
        premises: vec![
            x.clone().less_equal(y.clone()),
            y.less_equal(x),
            a.clone().less_equal(z.clone()),
            z.clone().less_equal(b),
            number(2).less(h.clone().apply(z)),
        ],
        conclusion: number(1).less(h.apply(a)),
    };
    let certificate = proof(&goal);
    let support =
        check_with_support(&Theory::default(), &goal, &certificate, Limits::default()).unwrap();
    assert_eq!(support.premises().len(), 5);
}

#[test]
fn a_rigid_application_under_a_binder_can_be_purified_and_reinstantiated() {
    let f = Term::Parameter(0);
    let application = f.apply(Term::Bound(0));
    let goal = Goal {
        parameters: vec![Sort::arrow(Sort::Real, Sort::Real)],
        premises: vec![],
        conclusion: Term::forall(Sort::Real, number(0).less_equal(square(&application))),
    };
    let certificate = proof(&goal);
    let support =
        check_with_support(&Theory::default(), &goal, &certificate, Limits::default()).unwrap();
    assert!(support.premises().is_empty());
}

#[test]
fn irrelevant_propositions_do_not_hide_local_arithmetic_cuts() {
    let [x, y, f] = [0, 1, 2].map(Term::Parameter);
    let fx = f.clone().apply(x.clone());
    let fy = f.apply(y.clone());
    let mut premises = vec![x.clone().less_equal(y.clone()), y.less_equal(x)];
    premises.extend(vec![Term::Truth; 24]);
    premises.push(number(0).less(fx.clone()));
    let mut goal = Goal {
        parameters: vec![Sort::Real, Sort::Real, Sort::arrow(Sort::Real, Sort::Real)],
        premises,
        conclusion: number(0).less(fx.add_real(fy)),
    };
    let certificate = proof(&goal);
    let theory = Theory::default();
    let support = check_with_support(&theory, &goal, &certificate, Limits::default()).unwrap();
    assert_eq!(
        support.premises().iter().copied().collect::<Vec<_>>(),
        [0, 1, 26]
    );
    goal.premises[26] = Term::Truth;
    assert!(check(&theory, &goal, &certificate, Limits::default()).is_err());
}

#[test]
fn mixed_quadratic_projection_keeps_the_constant_and_the_null_direction() {
    // x² + 2xy + y² - 2x - 2y + 1 = (x+y-1)², vanishing on a line.
    let [x, y] = [0, 1].map(Term::Parameter);
    let sum = x.clone().add_real(y.clone());
    let quadratic = square(&x)
        .add_real(number(2).multiply_real(x).multiply_real(y.clone()))
        .add_real(square(&y))
        .add_real(number(-2).multiply_real(sum))
        .add_real(number(1));
    let mut goal = Goal {
        parameters: vec![Sort::Real; 2],
        premises: vec![],
        conclusion: number(0).less_equal(quadratic.clone()),
    };
    let certificate = proof(&goal);
    goal.conclusion = number(0).less(quadratic);
    let theory = Theory::default();
    assert!(check(&theory, &goal, &certificate, Limits::default()).is_err());
    assert!(matches!(
        prove(&theory, &goal, Limits::default()),
        Ok(SearchResult::Unknown(_))
    ));
}
