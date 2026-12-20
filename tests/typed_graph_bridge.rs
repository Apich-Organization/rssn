//! Normal graph candidates replayed as higher-order proofs in an explicit scope.

use std::collections::BTreeSet;
use std::sync::Arc;

use rssn::deduction::Comparison;
use rssn::deduction::Context;
use rssn::deduction::PremiseOrigin;
use rssn::deduction::Rational;
use rssn::deduction::RealForm;
use rssn::deduction::Relation;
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
use rssn::graph::Arity;
use rssn::graph::Budget;
use rssn::graph::Engine;
use rssn::graph::Env;
use rssn::graph::Graph;
use rssn::graph::NodeId;
use rssn::graph::OpDescriptor;
use rssn::graph::Saturate;
use rssn::graph::TypedGraphQuery;
use rssn::graph::TypedGraphResult;
use rssn::graph::op::core;
use rssn::graph::prove_typed_graph_candidate;

fn function_sort() -> Sort {
    Sort::arrow(Sort::Real, Sort::Real)
}

fn register_application_law() -> Theory {
    let mut theory = Theory::default();
    let function = Term::Bound(2);
    let a = Term::Bound(1);
    let b = Term::Bound(0);
    let body = a
        .clone()
        .equal(b.clone())
        .implies(function.clone().apply(a).equal(function.apply(b)));
    let law = Term::forall(
        function_sort(),
        Term::forall(Sort::Real, Term::forall(Sort::Real, body)),
    );
    let SearchResult::Proven(certificate) =
        prove(&theory, &Goal::closed(law.clone()), Limits::default()).unwrap()
    else {
        panic!("expected a checked application law");
    };
    theory
        .register("apply-equality", law, &certificate, Limits::default())
        .unwrap();
    theory
}

fn comparison(
    graph: &Graph,
    left: NodeId,
    relation: Relation,
    right: NodeId,
) -> Comparison {
    let real =
        |node| RealForm::symbol(graph.interner().symbol_name(graph.as_symbol(node).unwrap()));
    Comparison::new(real(left), relation, &real(right))
}

#[test]
fn a_saturated_application_candidate_yields_a_reusable_typed_proof_and_actual_origins() {
    let mut graph = Graph::new();
    let engine = Engine::install(&mut graph, &[]).unwrap();
    let f = graph.sym("f");
    let a = graph.sym("a");
    let b = graph.sym("b");
    let unused = graph.sym("unused");
    let left = graph.node(core::APPLY, &[f, a]);
    let right = graph.node(core::APPLY, &[f, b]);
    let guard = graph.node(core::EQ, &[a, b]);
    let irrelevant = graph.node(core::EQ, &[unused, unused]);
    graph.union(a, b);
    engine.run(
        &mut graph,
        &[left, right],
        &Env::symbolic(),
        &Saturate,
        &Budget::default(),
    );
    assert!(graph.same(left, right));

    let context = Context::default()
        .with_real("unused")
        .assuming_from(
            comparison(&graph, a, Relation::Le, b),
            PremiseOrigin::Lexical(12),
        )
        .assuming_from(
            comparison(&graph, b, Relation::Le, a),
            PremiseOrigin::Lexical(37),
        );
    let bindings = [
        (f, function_sort()),
        (a, Sort::Real),
        (b, Sort::Real),
        (unused, Sort::Real),
    ];
    let premises = [irrelevant, guard];
    let query = TypedGraphQuery {
        left,
        right,
        bindings: &bindings,
        premises: &premises,
    };
    let theory = register_application_law();
    let graph_size = graph.len();
    let TypedGraphResult::Proven(proof) =
        prove_typed_graph_candidate(&graph, &context, &theory, &query, Limits::default()).unwrap()
    else {
        panic!("expected a checked graph candidate");
    };
    assert_eq!(graph.len(), graph_size);
    assert_eq!(
        proof
            .typed_support
            .theorems()
            .iter()
            .map(AsRef::as_ref)
            .collect::<Vec<_>>(),
        ["apply-equality"]
    );
    let [source] = proof.premises.as_slice() else {
        panic!("expected only the used equality")
    };
    assert_eq!(source.index, 1);
    assert_eq!(source.node, guard);
    assert!(context.check(&source.comparison, &source.certificate));
    assert_eq!(
        source
            .support
            .real_inputs
            .iter()
            .map(AsRef::as_ref)
            .collect::<Vec<_>>(),
        ["a", "b"]
    );
    assert_eq!(
        source
            .support
            .premises
            .uses()
            .iter()
            .map(|used| {
                match used.origin() {
                    | PremiseOrigin::Lexical(index) => index,
                    | other => panic!("expected a lexical source, got {other:?}"),
                }
            })
            .collect::<BTreeSet<_>>(),
        [12, 37].into_iter().collect()
    );
    check(&theory, &proof.goal, &proof.certificate, Limits::default()).unwrap();

    let query_goal = proof.goal;
    let call = |index| Term::Parameter(0).apply(Term::Parameter(index));
    let predicate = Term::Parameter(4);
    let mut goal = Goal {
        conclusion: predicate.clone().apply(call(2)),
        ..query_goal
    };
    goal.parameters.push(Sort::arrow(Sort::Real, Sort::Prop));
    let source_index = goal.premises.len() as u32;
    goal.premises.push(predicate.clone().apply(call(1)));
    let transported = Certificate::Substitute {
        equality: Arc::clone(&proof.certificate),
        motive: predicate,
        evidence: Arc::new(Certificate::Hypothesis(source_index)),
    };
    check(&theory, &goal, &transported, Limits::default()).unwrap();
}

#[test]
fn ordinary_arithmetic_rewrites_propose_an_application_equality_for_typed_replay() {
    let mut graph = Graph::new();
    let engine = Engine::install(&mut graph, &[rssn::rules::arith()]).unwrap();
    let f = graph.sym("f");
    let x = graph.sym("x");
    let two = graph.int(2);
    let twice_as_sum = graph.node(core::ADD, &[x, x]);
    let twice_as_product = graph.node(core::MUL, &[two, x]);
    let left = graph.node(core::APPLY, &[f, twice_as_sum]);
    let right = graph.node(core::APPLY, &[f, twice_as_product]);
    assert!(!graph.same(left, right));
    let bindings = [(f, function_sort()), (x, Sort::Real)];
    let query = TypedGraphQuery {
        left,
        right,
        bindings: &bindings,
        premises: &[],
    };
    let context = Context::default().with_real("x");
    let theory = Theory::default();
    assert!(matches!(
        prove_typed_graph_candidate(&graph, &context, &theory, &query, Limits::default()),
        Ok(TypedGraphResult::Unknown(UnknownReason::Unresolved))
    ));
    engine.run(
        &mut graph,
        &[left, right],
        &Env::symbolic(),
        &Saturate,
        &Budget::default(),
    );
    assert!(graph.same(left, right));
    let TypedGraphResult::Proven(proof) =
        prove_typed_graph_candidate(&graph, &context, &theory, &query, Limits::default()).unwrap()
    else {
        panic!("expected replay of f(x + x) = f(2 * x)");
    };
    assert!(proof.premises.is_empty());
    check(&theory, &proof.goal, &proof.certificate, Limits::default()).unwrap();
}

#[test]
fn the_same_graph_class_cannot_import_a_guard_from_another_branch() {
    let mut graph = Graph::new();
    let f = graph.sym("f");
    let a = graph.sym("a");
    let b = graph.sym("b");
    let left = graph.node(core::APPLY, &[f, a]);
    let right = graph.node(core::APPLY, &[f, b]);
    let guard = graph.node(core::EQ, &[a, b]);
    graph.union(a, b);
    graph.rebuild();
    assert!(graph.same(left, right));
    let bindings = [(f, function_sort()), (a, Sort::Real), (b, Sort::Real)];
    let query = TypedGraphQuery {
        left,
        right,
        bindings: &bindings,
        premises: &[guard],
    };
    let active = Context::default().assuming_from(
        comparison(&graph, a, Relation::Eq, b),
        PremiseOrigin::Lexical(44),
    );
    let sibling = Context::default().assuming_from(
        comparison(&graph, a, Relation::Lt, b),
        PremiseOrigin::Lexical(45),
    );
    let theory = register_application_law();
    assert!(matches!(
        prove_typed_graph_candidate(&graph, &active, &theory, &query, Limits::default()),
        Ok(TypedGraphResult::Proven(_))
    ));
    assert!(matches!(
        prove_typed_graph_candidate(&graph, &sibling, &theory, &query, Limits::default()),
        Ok(TypedGraphResult::Unknown(UnknownReason::Unresolved))
    ));
    assert!(matches!(
        prove_typed_graph_candidate(
            &graph,
            &active,
            &theory,
            &query,
            Limits { steps: 0, depth: 32 }
        ),
        Ok(TypedGraphResult::Unknown(UnknownReason::Budget))
    ));
}

#[test]
fn lowering_uses_nominal_identities_even_when_aliases_share_an_eclass() {
    let mut graph = Graph::new();
    let f = graph.sym("f");
    let name = graph.interner_mut().fresh_symbol("x");
    let original = graph.symbol_node(name);
    let name = graph.interner_mut().fresh_symbol("x");
    let other = graph.symbol_node(name);
    assert_ne!(original, other);
    let expected = graph.sym("expected");
    let left = graph.node(core::APPLY, &[f, other]);
    let right = graph.node(core::APPLY, &[f, expected]);
    let original_guard = graph.node(core::EQ, &[original, expected]);
    let impostor_guard = graph.node(core::EQ, &[other, expected]);
    graph.union(original, other);
    graph.union(other, expected);
    graph.rebuild();
    let context = Context::default().assuming_from(
        comparison(&graph, original, Relation::Eq, expected),
        PremiseOrigin::Lexical(99),
    );
    let bindings = [
        (f, function_sort()),
        (other, Sort::Real),
        (expected, Sort::Real),
    ];
    let query = TypedGraphQuery {
        left,
        right,
        bindings: &bindings,
        premises: &[impostor_guard],
    };
    assert!(matches!(
        prove_typed_graph_candidate(
            &graph,
            &context,
            &Theory::default(),
            &query,
            Limits::default()
        ),
        Ok(TypedGraphResult::Unknown(UnknownReason::Unresolved))
    ));
    let unmapped = TypedGraphQuery {
        premises: &[original_guard],
        ..query
    };
    assert!(matches!(
        prove_typed_graph_candidate(
            &graph,
            &context,
            &Theory::default(),
            &unmapped,
            Limits::default()
        ),
        Err(CheckError::Unbound)
    ));
    let duplicate = [
        (f, function_sort()),
        (other, Sort::Real),
        (other, Sort::Real),
    ];
    let duplicate = TypedGraphQuery {
        bindings: &duplicate,
        ..unmapped
    };
    assert!(matches!(
        prove_typed_graph_candidate(
            &graph,
            &context,
            &Theory::default(),
            &duplicate,
            Limits::default()
        ),
        Err(CheckError::Duplicate)
    ));
}

#[test]
fn an_ordinary_binder_cannot_be_lowered_or_mapped_as_a_free_parameter() {
    let mut graph = Graph::new();
    let binder = graph
        .ops_mut()
        .register(OpDescriptor::new("bind_here", Arity::Fixed(2)).binder(0, 0b10))
        .unwrap();
    let x = graph.sym("x");
    let scoped = graph.node(binder, &[x, x]);
    graph.union(scoped, x);
    graph.rebuild();
    let bindings = [(x, Sort::Real)];
    let query = TypedGraphQuery {
        left: scoped,
        right: x,
        bindings: &bindings,
        premises: &[],
    };
    let context = Context::default().with_real("x");
    let theory = Theory::default();
    assert!(matches!(
        prove_typed_graph_candidate(&graph, &context, &theory, &query, Limits::default()),
        Err(CheckError::Rule)
    ));
    let forged = [(scoped, Sort::Real), (x, Sort::Real)];
    let query = TypedGraphQuery {
        bindings: &forged,
        ..query
    };
    assert!(matches!(
        prove_typed_graph_candidate(&graph, &context, &theory, &query, Limits::default()),
        Err(CheckError::Type)
    ));
}

#[test]
fn a_mixed_quadratic_guard_retains_the_original_real_domain_after_cancellation() {
    let mut graph = Graph::new();
    let x = graph.sym("x");
    let y = graph.sym("y");
    let z = graph.sym("z");
    let two = graph.int(2);
    let xx = graph.node(core::POW, &[x, two]);
    let yy = graph.node(core::POW, &[y, two]);
    let xy = graph.node(core::MUL, &[two, x, y]);
    let left = graph.node(core::ADD, &[xx, yy, z]);
    let right = graph.node(core::ADD, &[xy, z]);
    let guard = graph.node(core::EQ, &[left, right]);
    graph.union(left, right);
    graph.rebuild();
    let query = TypedGraphQuery {
        left,
        right,
        bindings: &[(x, Sort::Real), (y, Sort::Real), (z, Sort::Real)],
        premises: &[guard],
    };
    let theory = Theory::default();
    let replay = |context: &Context| {
        prove_typed_graph_candidate(&graph, context, &theory, &query, Limits::default()).unwrap()
    };
    let distance = RealForm::symbol("x")
        .add(&RealForm::symbol("y").scale(&Rational::from_integer((-1).into())))
        .square();
    let hypothesis = Comparison::new(distance, Relation::Eq, &RealForm::default());
    let partial = Context::default().assuming_from(hypothesis.clone(), PremiseOrigin::Lexical(8));
    assert!(matches!(replay(&partial), TypedGraphResult::Unknown(_)));
    let active = partial.with_real("z");
    let TypedGraphResult::Proven(proof) = replay(&active) else {
        panic!("expected the checked distance hypothesis");
    };
    let [source] = proof.premises.as_slice() else {
        panic!("the graph equality must use the quadratic guard");
    };
    assert_eq!(source.comparison, hypothesis);
    assert_eq!(source.node, guard);
    assert!(source.support.real_inputs.contains("z"));
    assert!(
        source
            .support
            .premises
            .uses()
            .iter()
            .any(|entry| entry.origin() == PremiseOrigin::Lexical(8))
    );
    assert!(active.check(&source.comparison, &source.certificate));
    check(&theory, &proof.goal, &proof.certificate, Limits::default()).unwrap();
    let sibling = Context::default()
        .with_real("x")
        .with_real("y")
        .with_real("z");
    assert!(matches!(replay(&sibling), TypedGraphResult::Unknown(_)));
}

fn integer(value: i32) -> Term {
    Term::Real(Rational::from_integer(value.into()))
}

#[test]
fn typed_order_replays_a_singular_affine_quadratic_and_rejects_a_stronger_bound() {
    // (2x + y - 1)^2 + (y - z)^2 + 1 in expanded form.
    let [x, y, z] = [0, 1, 2].map(Term::Parameter);
    let product = |a: &Term, b: &Term| a.clone().multiply_real(b.clone());
    let poly = integer(4)
        .multiply_real(product(&x, &x))
        .add_real(integer(2).multiply_real(product(&y, &y)))
        .add_real(product(&z, &z))
        .add_real(integer(4).multiply_real(product(&x, &y)))
        .add_real(integer(-2).multiply_real(product(&y, &z)))
        .add_real(integer(-4).multiply_real(x))
        .add_real(integer(-2).multiply_real(y))
        .add_real(integer(2));
    let theory = Theory::default();
    let mut goal = Goal {
        parameters: vec![Sort::Real; 3],
        premises: vec![],
        conclusion: integer(0).less(poly.clone()),
    };
    let SearchResult::Proven(proof) = prove(&theory, &goal, Limits::default()).unwrap() else {
        panic!("expected a positive lower bound");
    };
    check(&theory, &goal, &proof, Limits::default()).unwrap();
    let Certificate::OrderedReal { evidence, .. } = proof.as_ref() else {
        panic!("expected exact real arithmetic");
    };
    goal.conclusion = integer(1).less(poly);
    let forged = Certificate::OrderedReal {
        conclusion: goal.conclusion.clone(),
        evidence: evidence.clone(),
    };
    assert!(check(&theory, &goal, &forged, Limits::default()).is_err());
}

#[test]
fn a_zero_diagonal_pivot_keeps_both_signs_of_the_cross_term() {
    let [x, y] = [0, 1].map(Term::Parameter);
    let sum = x.clone().add_real(y.clone());
    let difference = x.clone().add_real(integer(-1).multiply_real(y.clone()));
    let mut goal = Goal {
        parameters: vec![Sort::Real; 2],
        premises: vec![x.multiply_real(y).less_equal(integer(0))],
        conclusion: sum
            .clone()
            .multiply_real(sum)
            .less_equal(difference.clone().multiply_real(difference)),
    };
    let theory = Theory::default();
    let SearchResult::Proven(proof) = prove(&theory, &goal, Limits::default()).unwrap() else {
        panic!("expected to use the signed cross term");
    };
    let support = check_with_support(&theory, &goal, &proof, Limits::default()).unwrap();
    assert_eq!(support.premises().iter().copied().collect::<Vec<_>>(), [0]);
    goal.premises.clear();
    assert!(check(&theory, &goal, &proof, Limits::default()).is_err());
}
