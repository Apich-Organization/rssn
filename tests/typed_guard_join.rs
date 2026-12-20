//! Conjunctive instantiation, replay and support recovery.

use rssn::deduction::higher_order::Goal;
use rssn::deduction::higher_order::Limits;
use rssn::deduction::higher_order::SearchResult;
use rssn::deduction::higher_order::Sort;
use rssn::deduction::higher_order::Term;
use rssn::deduction::higher_order::Theory;
use rssn::deduction::higher_order::check;
use rssn::deduction::higher_order::check_with_support;
use rssn::deduction::higher_order::prove;

#[test]
fn the_only_common_witness_is_beyond_the_scalar_guess_prefix() {
    // The last P row and the only Q row match only via f(a) = f(b).
    let point = Sort::base("point");
    let property = Sort::arrow(point.clone(), Sort::Prop);
    let mut parameters = vec![
        property.clone(),
        property,
        Sort::arrow(point.clone(), point.clone()),
        Sort::Prop,
    ];
    parameters.extend(vec![point.clone(); 30]);
    let [p, q, f, result] = [0, 1, 2, 3].map(Term::Parameter);
    let guard = p
        .clone()
        .apply(Term::Bound(0))
        .and(q.clone().apply(Term::Bound(0)));
    let mut premises = vec![Term::forall(point, guard.implies(result.clone()))];
    for id in 4..32 {
        premises.push(p.clone().apply(Term::Parameter(id)));
    }
    let a = Term::Parameter(32);
    let b = Term::Parameter(33);
    premises.push(p.apply(f.clone().apply(a.clone())));
    premises.push(q.apply(f.apply(b.clone())));
    premises.push(a.equal(b));
    let theory = Theory::default();
    let mut goal = Goal {
        parameters,
        premises,
        conclusion: result,
    };
    let limits = Limits::default();
    let SearchResult::Proven(proof) = prove(&theory, &goal, limits).unwrap() else {
        panic!("no joined witness")
    };
    let support = check_with_support(&theory, &goal, &proof, limits).unwrap();
    assert_eq!(
        support.premises().iter().copied().collect::<Vec<_>>(),
        [0, 29, 30, 31]
    );
    goal.premises[31] = Term::Truth;
    assert!(check(&theory, &goal, &proof, limits).is_err());
}

#[test]
fn cyclic_guards_keep_tuple_correlations_across_implications() {
    let point = Sort::base("point");
    let relation = Sort::arrow(point.clone(), Sort::arrow(point.clone(), Sort::Prop));
    let parameters = vec![
        relation.clone(),
        relation.clone(),
        relation,
        Sort::Prop,
        point.clone(),
        point.clone(),
    ];
    let at = |i, x, y| Term::Parameter(i).apply(x).apply(y);
    let cycle = at(0, Term::Bound(2), Term::Bound(1)).implies(
        at(1, Term::Bound(1), Term::Bound(0))
            .implies(at(2, Term::Bound(0), Term::Bound(2)).implies(Term::Parameter(3))),
    );
    let mut premises = vec![Term::forall(
        point.clone(),
        Term::forall(point.clone(), Term::forall(point, cycle)),
    )];
    for i in 0..3 {
        for j in 0..2 {
            let other = if i == 2 { 1 - j } else { j };
            premises.push(at(i, Term::Parameter(4 + j), Term::Parameter(4 + other)));
        }
    }
    let theory = Theory::default();
    let mut goal = Goal {
        parameters,
        premises,
        conclusion: Term::Parameter(3),
    };
    // Two diagonal relations and an anti-diagonal have full projections
    // but no common triple. One extra row closes just the second cycle.
    goal.premises
        .push(at(2, Term::Parameter(5), Term::Parameter(5)));
    let limits = Limits::default();
    let SearchResult::Proven(proof) = prove(&theory, &goal, limits).unwrap() else {
        panic!("missed the unique support of the cycle")
    };
    let support = check_with_support(&theory, &goal, &proof, limits).unwrap();
    assert_eq!(
        support.premises().iter().copied().collect::<Vec<_>>(),
        [0, 2, 4, 7]
    );
    goal.premises.pop();
    assert!(check(&theory, &goal, &proof, limits).is_err());
}

#[test]
fn transport_under_a_local_binder_does_not_capture_the_outer_witness() {
    let point = Sort::base("point");
    let predicate = Sort::arrow(point.clone(), Sort::Prop);
    let relation = Sort::arrow(point.clone(), predicate.clone());
    let parameters = vec![
        predicate,
        relation,
        Sort::Prop,
        point.clone(),
        point.clone(),
    ];
    let [p, r, result, a, b] = [0, 1, 2, 3, 4].map(Term::Parameter);
    let all = |x| Term::forall(point.clone(), r.clone().apply(x).apply(Term::Bound(0)));
    let rule = Term::forall(
        point.clone(),
        p.clone()
            .apply(Term::Bound(0))
            .implies(all(Term::Bound(1)).implies(result.clone())),
    );
    let goal = Goal {
        parameters,
        premises: vec![rule, p.apply(a.clone()), all(b.clone()), a.equal(b)],
        conclusion: result,
    };
    let theory = Theory::default();
    let limits = Limits::default();
    let SearchResult::Proven(proof) = prove(&theory, &goal, limits).unwrap() else {
        panic!("transport beneath a binder failed")
    };
    let support = check_with_support(&theory, &goal, &proof, limits).unwrap();
    assert_eq!(support.premises().len(), 4);
}
