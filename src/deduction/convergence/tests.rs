use super::super::AnalyticPredicate;
use super::super::Predicate;
use super::super::PremiseOrigin;
use super::*;

fn q(n: i32) -> Rational {
    Rational::from_integer(n.into())
}
fn rat(n: i32) -> Arc<AnalyticExpr> {
    Arc::new(AnalyticExpr::Rational(q(n)))
}
fn var(i: usize) -> Arc<AnalyticExpr> {
    Arc::new(AnalyticExpr::Coordinate(i))
}
fn op(
    operation: Op,
    children: Vec<Arc<AnalyticExpr>>,
) -> Arc<AnalyticExpr> {
    Arc::new(AnalyticExpr::Primitive(operation, children))
}
fn pow(
    base: Arc<AnalyticExpr>,
    order: i32,
) -> Arc<AnalyticExpr> {
    op(Op::IntegerPower(order), vec![base])
}
fn div(
    numerator: Arc<AnalyticExpr>,
    denominator: Arc<AnalyticExpr>,
) -> Arc<AnalyticExpr> {
    op(Op::Divide, vec![numerator, denominator])
}
fn add(terms: Vec<Arc<AnalyticExpr>>) -> Arc<AnalyticExpr> {
    op(Op::Add, terms)
}
fn mul(terms: Vec<Arc<AnalyticExpr>>) -> Arc<AnalyticExpr> {
    op(Op::Multiply, terms)
}
fn exp(argument: Arc<AnalyticExpr>) -> Arc<AnalyticExpr> {
    op(Op::Exp, vec![argument])
}
fn neg(argument: Arc<AnalyticExpr>) -> Arc<AnalyticExpr> {
    op(Op::Negate, vec![argument])
}
fn closed(n: i32) -> BoxEndpoint {
    BoxEndpoint::Closed(RealForm::constant(q(n)))
}
fn axis(
    lower: Option<i32>,
    upper: Option<i32>,
) -> BoxAxis {
    BoxAxis {
        lower: lower.map(closed),
        upper: upper.map(closed),
    }
}
fn claim(
    expression: Arc<AnalyticExpr>,
    axes: Vec<BoxAxis>,
    measures: Vec<ConvergenceMeasure>,
) -> ConvergenceClaim {
    ConvergenceClaim {
        expression,
        axes,
        measures,
        geometric_factors: Vec::new(),
        outer_symbols: BTreeSet::new(),
    }
}
fn real(
    expression: Arc<AnalyticExpr>,
    lower: Option<i32>,
    upper: Option<i32>,
) -> ConvergenceClaim {
    claim(
        expression,
        vec![axis(lower, upper)],
        vec![ConvergenceMeasure::Lebesgue],
    )
}
fn counting(
    expression: Arc<AnalyticExpr>,
    lower: Option<i32>,
    upper: Option<i32>,
    ratio: Option<Rational>,
) -> ConvergenceClaim {
    let mut statement = claim(
        expression,
        vec![axis(lower, upper)],
        vec![ConvergenceMeasure::Counting],
    );
    if let Some(ratio) = ratio {
        statement
            .geometric_factors
            .push(GeometricFactor { coordinate: 0, ratio });
    }
    statement
}
fn prove(
    context: &Context,
    statement: &ConvergenceClaim,
    expected: ConvergenceConclusion,
) -> ConvergenceCertificate {
    let result = context.decide_convergence(statement.clone());
    let ConvergenceDecision::Proven(proof) = result else {
        panic!("expected {expected:?}, got {result:?}");
    };
    assert_eq!(proof.conclusion(), expected);
    assert!(context.check_convergence(statement, &proof));
    proof
}

#[test]
fn gaussian_and_rational_tails_have_exact_decreasing_error_bounds() {
    let context = Context::default();
    let gaussian = real(exp(neg(pow(var(0), 2))), None, None);
    let rational = real(div(rat(1), add(vec![rat(1), pow(var(0), 4)])), None, None);
    for statement in [gaussian, rational] {
        let proof = prove(&context, &statement, ConvergenceConclusion::Absolute);
        assert!(proof.quantitative_bound().unwrap().is_positive());
        let near = proof.tail_bound(0, &q(10)).unwrap();
        let far = proof.tail_bound(0, &q(100)).unwrap();
        assert!(far.is_positive() && far < near);
    }
}

#[test]
fn rational_denominator_domain_is_checked_on_the_entire_finite_core() {
    let context = Context::default();
    // x²-2x+2 has no real root. A naive dependency interval over a
    // broad core can include zero, but exact Sturm and refinement suffice.
    let denominator = add(vec![pow(var(0), 2), mul(vec![rat(-2), var(0)]), rat(2)]);
    let good = real(div(rat(1), denominator), None, None);
    prove(&context, &good, ConvergenceConclusion::Absolute);
    let reciprocal = div(rat(1), var(0));
    let cancelled = real(
        op(Op::Subtract, vec![Arc::clone(&reciprocal), reciprocal]),
        None,
        None,
    );
    assert!(matches!(
        context.decide_convergence(cancelled),
        ConvergenceDecision::Unknown(_)
    ));
    let pole_inside = real(
        div(rat(1), op(Op::Subtract, vec![var(0), rat(1)])),
        Some(0),
        Some(2),
    );
    assert!(matches!(
        context.decide_convergence(pole_inside),
        ConvergenceDecision::Unknown(_)
    ));
}

#[test]
fn distinguishes_fractional_power_tail_convergence_from_harmonic_divergence() {
    let context = Context::default();
    let root = op(Op::Sqrt, vec![add(vec![rat(1), pow(var(0), 2)])]);
    let bad = real(div(rat(1), Arc::clone(&root)), None, None);
    prove(&context, &bad, ConvergenceConclusion::Divergent);
    let good = real(div(rat(1), pow(root, 3)), None, None);
    let proof = prove(&context, &good, ConvergenceConclusion::Absolute);
    assert!(proof.tail_bound(0, &q(100)).unwrap() < proof.tail_bound(0, &q(10)).unwrap());
}

#[test]
fn counting_measure_handles_p_tails_geometric_growth_and_reflection() {
    let context = Context::default();
    let p = counting(div(rat(1), pow(var(0), 2)), Some(1), None, None);
    prove(&context, &p, ConvergenceConclusion::Absolute);
    let harmonic = counting(div(rat(1), var(0)), Some(1), None, None);
    prove(&context, &harmonic, ConvergenceConclusion::Divergent);
    let geometric = counting(
        pow(var(0), 6),
        Some(0),
        None,
        Some(Rational::new(1.into(), 2.into())),
    );
    let proof = prove(&context, &geometric, ConvergenceConclusion::Absolute);
    assert!(proof.tail_bound(0, &q(100)).unwrap() < proof.tail_bound(0, &q(40)).unwrap());
    let reflected = counting(rat(1), None, Some(0), Some(q(2)));
    prove(&context, &reflected, ConvergenceConclusion::Absolute);
    let wrong_reflection = counting(
        rat(1),
        None,
        Some(0),
        Some(Rational::new(1.into(), 2.into())),
    );
    prove(
        &context,
        &wrong_reflection,
        ConvergenceConclusion::Divergent,
    );
}

#[test]
fn alternating_absolute_divergence_never_claims_signed_divergence_without_a_term_test() {
    let context = Context::default();
    let alternating = counting(div(rat(1), var(0)), Some(1), None, Some(q(-1)));
    let mut proof = prove(&context, &alternating, ConvergenceConclusion::Conditional);
    if let Evidence::Oscillatory { conclusion, .. } = &mut proof.evidence {
        *conclusion = ConvergenceConclusion::Divergent;
    }
    assert!(!context.check_convergence(&alternating, &proof));
    let nonvanishing = counting(rat(1), Some(1), None, Some(q(-1)));
    prove(&context, &nonvanishing, ConvergenceConclusion::Divergent);
}

#[test]
fn signed_product_dominance_proves_absolute_integrability_on_two_noncompact_axes() {
    use ConvergenceMeasure::Lebesgue;
    let context = Context::default();
    let x = div(op(Op::Sin, vec![var(0)]), add(vec![rat(1), pow(var(0), 2)]));
    let y = exp(neg(pow(var(1), 2)));
    let both = claim(
        mul(vec![x, y]),
        vec![axis(None, None), axis(None, None)],
        vec![Lebesgue, Lebesgue],
    );
    let proof = prove(&context, &both, ConvergenceConclusion::Absolute);
    assert!(proof.tail_bound(1, &q(100)).unwrap() < proof.tail_bound(1, &q(10)).unwrap());
    let exponential = claim(
        exp(add(vec![neg(var(0)), neg(var(1))])),
        vec![axis(Some(0), None), axis(Some(0), None)],
        vec![Lebesgue, Lebesgue],
    );
    prove(&context, &exponential, ConvergenceConclusion::Absolute);
    let cross = claim(
        exp(neg(mul(vec![var(0), var(1)]))),
        vec![axis(Some(1), None), axis(Some(1), None)],
        vec![Lebesgue, Lebesgue],
    );
    prove(&context, &cross, ConvergenceConclusion::Absolute);
    let missing = claim(
        div(rat(1), pow(var(1), 2)),
        vec![axis(Some(0), None), axis(Some(1), None)],
        vec![Lebesgue, Lebesgue],
    );
    prove(&context, &missing, ConvergenceConclusion::NotAbsolute);
}

#[test]
fn compact_opaque_functions_require_and_replay_regular_and_real_premises() {
    let upper = RealForm::symbol("b");
    let axes = vec![BoxAxis {
        lower: Some(closed(0)),
        upper: Some(BoxEndpoint::Closed(upper)),
    }];
    let expression = Arc::new(AnalyticExpr::BinaryFunction(
        "smooth".into(),
        [var(0), rat(0)],
    ));
    let statement = claim(expression, axes, vec![ConvergenceMeasure::Lebesgue]);
    let base = Context::default().with_real("b");
    assert!(matches!(
        base.decide_convergence(statement.clone()),
        ConvergenceDecision::Unknown(ConvergenceUnknown::Core(_))
    ));
    let premise = Predicate::Analytic(AnalyticPredicate::ContinuousBinary("smooth".into()));
    let local = base
        .clone()
        .assuming_predicate_from(premise.clone(), PremiseOrigin::Lexical(8));
    let proof = prove(&local, &statement, ConvergenceConclusion::Absolute);
    let support = local
        .check_convergence_with_support(&statement, &proof)
        .unwrap();
    assert!(support.required_real_inputs().contains("b"));
    assert!(support.uses().iter().any(|evidence| {
        evidence.origin() == PremiseOrigin::Lexical(8) && evidence.premise() == &premise
    }));
    assert!(!base.check_convergence(&statement, &proof));
    assert_eq!(proof.quantitative_bound(), None);
}

#[test]
fn mismatched_domains_and_forged_numeric_bounds_fail_replay() {
    let context = Context::default();
    let statement = real(div(rat(1), add(vec![rat(1), pow(var(0), 2)])), None, None);
    let mut proof = prove(&context, &statement, ConvergenceConclusion::Absolute);
    let mut other = statement.clone();
    other.measures[0] = ConvergenceMeasure::Counting;
    assert!(!context.check_convergence(&other, &proof));
    if let Evidence::Cover { pieces, .. } = &mut proof.evidence {
        let damaged = pieces.iter_mut().find_map(|piece| {
            match piece {
                | Piece::Estimated(estimate) => estimate.upper.as_mut()?.first_mut(),
                | _ => None,
            }
        });
        damaged.unwrap().coefficient = Rational::zero();
    }
    assert!(!context.check_convergence(&statement, &proof));
}

#[test]
fn unsafe_geometric_factors_and_undefined_singletons_are_not_accepted() {
    let context = Context::default();
    let zero = counting(rat(1), Some(0), None, Some(q(0)));
    assert_eq!(
        context.decide_convergence(zero),
        ConvergenceDecision::Unknown(ConvergenceUnknown::UnsupportedForm)
    );
    let undefined = real(div(rat(1), rat(0)), Some(2), Some(2));
    assert!(matches!(
        context.decide_convergence(undefined),
        ConvergenceDecision::Unknown(_)
    ));
}

#[test]
fn mixed_counting_and_lebesgue_product_has_both_tail_bounds() {
    use ConvergenceMeasure::Counting;
    use ConvergenceMeasure::Lebesgue;
    let context = Context::default();
    let mut statement = claim(
        mul(vec![pow(var(0), 2), exp(neg(var(1)))]),
        vec![axis(Some(0), None), axis(Some(0), None)],
        vec![Counting, Lebesgue],
    );
    statement.geometric_factors.push(GeometricFactor {
        coordinate: 0,
        ratio: Rational::new((-1).into(), 2.into()),
    });
    let proof = prove(&context, &statement, ConvergenceConclusion::Absolute);
    // The true norm is sum_{k>=0} k² / 2^k times the integral of e^-x = 6.
    assert!(proof.quantitative_bound().unwrap() >= q(6));
    for coordinate in 0..2 {
        assert!(
            proof.tail_bound(coordinate, &q(80)).unwrap()
                < proof.tail_bound(coordinate, &q(40)).unwrap()
        );
    }
    let signed_exponential = counting(exp(neg(var(0))), Some(0), None, Some(q(-1)));
    prove(
        &context,
        &signed_exponential,
        ConvergenceConclusion::Absolute,
    );
}

#[test]
fn quantification_keeps_lexical_inputs_and_refuses_unchecked_boundaries() {
    let context = Context::default().with_real("input");
    let mut statement = real(exp(neg(var(0))), Some(0), None);
    statement.outer_symbols.insert("input".into());
    let proof = prove(&context, &statement, ConvergenceConclusion::Absolute);
    let support = context
        .check_convergence_with_support(&statement, &proof)
        .unwrap();
    assert!(support.required_real_inputs().contains("input"));
    assert!(!Context::default().check_convergence(&statement, &proof));

    statement.axes[0].lower = Some(BoxEndpoint::Open(RealForm::symbol("input")));
    assert!(matches!(
        context.decide_convergence(statement),
        ConvergenceDecision::Unknown(ConvergenceUnknown::UnsupportedBounds)
    ));
    let mut singular = real(div(rat(1), var(0)), Some(0), Some(1));
    singular.axes[0].lower = Some(BoxEndpoint::Open(RealForm::constant(q(0))));
    prove(&context, &singular, ConvergenceConclusion::Divergent);
}

fn open(n: i32) -> BoxEndpoint {
    BoxEndpoint::Open(RealForm::constant(q(n)))
}

fn sqrt(argument: Arc<AnalyticExpr>) -> Arc<AnalyticExpr> {
    op(Op::Sqrt, vec![argument])
}

#[test]
fn finite_open_endpoints_preserve_the_asymptotic_order_and_quantitative_bound() {
    let context = Context::default();
    let shifted = op(Op::Subtract, vec![var(0), rat(2)]);
    let good = div(
        pow(Arc::clone(&shifted), 3),
        sqrt(pow(Arc::clone(&shifted), 7)),
    );
    let mut statement = real(good, Some(2), Some(3));
    statement.axes[0].lower = Some(open(2));
    let proof = prove(&context, &statement, ConvergenceConclusion::Absolute);
    assert!(proof.quantitative_bound().unwrap() >= q(2));
    let near = proof.endpoint_bound(0, &q(2), &q(100).recip()).unwrap();
    let far = proof.endpoint_bound(0, &q(2), &q(10_000).recip()).unwrap();
    assert!(near >= Rational::new(1.into(), 5.into()));
    assert!(far < near);
    assert!(proof.endpoint_bound(0, &q(3), &q(100).recip()).is_none());

    let singular = div(pow(Arc::clone(&shifted), 2), sqrt(pow(shifted, 6)));
    statement.expression = singular;
    prove(&context, &statement, ConvergenceConclusion::Divergent);
    statement.axes[0].lower = Some(closed(2));
    assert!(matches!(
        context.decide_convergence(statement),
        ConvergenceDecision::Unknown(_)
    ));
}

#[test]
fn endpoint_cover_handles_both_sides_and_rejects_an_interior_removable_pole() {
    let context = Context::default();
    let beta = div(
        rat(1),
        sqrt(mul(vec![var(0), op(Op::Subtract, vec![rat(1), var(0)])])),
    );
    let mut statement = real(beta, Some(0), Some(1));
    statement.axes[0] = BoxAxis {
        lower: Some(open(0)),
        upper: Some(open(1)),
    };
    let proof = prove(&context, &statement, ConvergenceConclusion::Absolute);
    assert!(proof.quantitative_bound().unwrap() > q(3));
    assert!(
        proof
            .endpoint_bound(0, &q(1), &q(100).recip())
            .unwrap()
            .is_positive()
    );

    let pole = div(
        rat(1),
        op(Op::Subtract, vec![mul(vec![rat(2), var(0)]), rat(1)]),
    );
    statement.expression = op(Op::Subtract, vec![Arc::clone(&pole), pole]);
    assert!(matches!(
        context.decide_convergence(statement),
        ConvergenceDecision::Unknown(_)
    ));
}

#[test]
fn one_open_finite_endpoint_composes_with_a_noncompact_tail_and_counting() {
    use ConvergenceMeasure::Counting;
    use ConvergenceMeasure::Lebesgue;
    let context = Context::default();
    let mut statement = claim(
        div(exp(neg(var(0))), sqrt(var(0))),
        vec![axis(Some(0), None), axis(Some(0), None)],
        vec![Lebesgue, Counting],
    );
    statement.axes[0].lower = Some(open(0));
    statement.geometric_factors.push(GeometricFactor {
        coordinate: 1,
        ratio: q(2).recip(),
    });
    let proof = prove(&context, &statement, ConvergenceConclusion::Absolute);
    assert!(
        proof
            .endpoint_bound(0, &q(0), &q(100).recip())
            .unwrap()
            .is_positive()
    );
    assert!(proof.tail_bound(0, &q(100)).unwrap().is_positive());
    assert!(proof.tail_bound(1, &q(100)).unwrap().is_positive());

    let mut sequence = counting(div(rat(1), var(0)), Some(0), None, Some(q(-1)));
    sequence.axes[0].lower = Some(open(0));
    prove(&context, &sequence, ConvergenceConclusion::Conditional);
}

#[test]
fn sine_and_alternating_fractional_tails_have_checked_dirichlet_remainders() {
    let context = Context::default();
    let phase = add(vec![mul(vec![rat(3), var(0)]), rat(2)]);
    let sinc = real(div(op(Op::Sin, vec![phase]), var(0)), Some(1), None);
    let proof = prove(&context, &sinc, ConvergenceConclusion::Conditional);
    assert_eq!(
        proof.signed_tail_bound(&q(100)),
        Some(Rational::new(1.into(), 150.into()))
    );
    assert!(proof.quantitative_bound().is_none());

    let alternating = counting(div(rat(1), sqrt(var(0))), Some(1), None, Some(q(-1)));
    let proof = prove(&context, &alternating, ConvergenceConclusion::Conditional);
    assert_eq!(proof.signed_tail_bound(&q(100)), Some(q(10).recip()));
    let not_decaying = real(op(Op::Sin, vec![var(0)]), Some(1), None);
    let proof = prove(&context, &not_decaying, ConvergenceConclusion::Divergent);
    assert!(proof.signed_tail_bound(&q(100)).is_none());
}

#[test]
fn abel_multipliers_replay_as_monotone_and_do_not_claim_unproved_absolute_divergence() {
    let context = Context::default();
    let sinc = div(op(Op::Sin, vec![var(0)]), var(0));
    let multiplier = op(Op::Atan, vec![var(0)]);
    let statement = real(mul(vec![Arc::clone(&sinc), multiplier]), Some(1), None);
    let proof = prove(&context, &statement, ConvergenceConclusion::Conditional);
    let first = proof.signed_tail_bound(&q(40)).unwrap();
    assert!(proof.signed_tail_bound(&q(80)).unwrap() < first);

    let vanishing = op(Op::Atan, vec![div(rat(1), var(0))]);
    let statement = real(mul(vec![sinc, vanishing]), Some(1), None);
    prove(&context, &statement, ConvergenceConclusion::Convergent);
}

#[test]
fn a_finite_oscillatory_endpoint_can_be_conditionally_convergent() {
    let context = Context::default();
    let phase = div(rat(1), var(0));
    let mut statement = real(div(op(Op::Sin, vec![phase]), var(0)), Some(0), Some(1));
    statement.axes[0].lower = Some(open(0));
    let mut proof = prove(&context, &statement, ConvergenceConclusion::Conditional);
    assert_eq!(
        proof.signed_endpoint_bound(&q(0), &q(100).recip()),
        Some(q(50).recip())
    );
    if let Evidence::Endpoints { pieces, .. } = &mut proof.evidence {
        pieces.pop();
    }
    assert!(!context.check_convergence(&statement, &proof));
}

#[test]
fn a_product_of_checked_abel_multipliers_keeps_a_rational_remainder() {
    let context = Context::default();
    let t = div(rat(1), var(0));
    let sinc = div(op(Op::Sin, vec![var(0)]), var(0));
    let logarithm = op(Op::Log, vec![add(vec![rat(2), Arc::clone(&t)])]);
    let expression = mul(vec![sinc, exp(t), logarithm]);
    let statement = real(expression, Some(1), None);
    let proof = prove(&context, &statement, ConvergenceConclusion::Conditional);
    assert!(proof.signed_tail_bound(&q(100)).unwrap().is_positive());
}

#[test]
fn an_endpoint_tail_bound_never_confuses_physical_and_inverted_coordinates() {
    let context = Context::default();
    let shifted = op(Op::Subtract, vec![var(0), rat(100)]);
    let mut statement = real(div(rat(1), sqrt(shifted)), Some(100), Some(101));
    statement.axes[0].lower = Some(open(100));
    let proof = prove(&context, &statement, ConvergenceConclusion::Absolute);
    assert_eq!(proof.tail_bound(0, &q(99)), None);
    assert_eq!(proof.tail_bound(0, &q(200)), Some(q(0)));
}

fn improper(
    context: &Context,
    statement: &ConvergenceClaim,
    expected: ConvergenceConclusion,
) -> ConvergenceCertificate {
    let result = context.decide_improper_convergence(statement.clone());
    let ConvergenceDecision::Proven(proof) = result else {
        panic!("expected improper {expected:?}, got {result:?}");
    };
    assert_eq!(proof.conclusion(), expected);
    assert!(context.check_improper_convergence(statement, &proof));
    proof
}

#[test]
fn algebraic_interior_root_uses_exact_one_sided_radical_orders() {
    let context = Context::default();
    let polynomial = op(Op::Subtract, vec![pow(var(0), 2), rat(2)]);
    let magnitude = op(Op::Abs, vec![polynomial]);
    let statement = real(
        div(pow(Arc::clone(&magnitude), 3), sqrt(pow(magnitude, 7))),
        Some(1),
        Some(2),
    );
    let proof = improper(&context, &statement, ConvergenceConclusion::Absolute);
    let isolations = proof.isolated_root_intervals().unwrap();
    let [(lo, hi)] = isolations.as_slice() else {
        panic!("one positive square root of two")
    };
    assert!(lo.is_positive() && lo.pow(2) < q(2) && hi.pow(2) > q(2));
    assert!(proof.quantitative_bound().unwrap().is_positive());
    assert!(!context.check_convergence(&statement, &proof));
    assert!(
        context
            .check_improper_convergence_with_support(&statement, &proof)
            .unwrap()
            .is_empty()
    );
}

#[test]
fn an_odd_pole_diverges_regardless_of_its_principal_value() {
    let context = Context::default();
    let odd = real(div(rat(1), var(0)), Some(-1), Some(1));
    let proof = improper(&context, &odd, ConvergenceConclusion::Divergent);
    assert!(proof.quantitative_bound().is_none());
    assert!(proof.signed_tail_bound(&q(100)).is_none());

    let polynomial = op(Op::Subtract, vec![pow(var(0), 2), rat(2)]);
    let two_poles = real(div(rat(1), polynomial), Some(-2), Some(2));
    let proof = improper(&context, &two_poles, ConvergenceConclusion::Divergent);
    assert_eq!(proof.isolated_root_intervals().unwrap().len(), 2);
}

#[test]
fn removable_source_holes_need_explicit_null_extension() {
    let context = Context::default();
    let reciprocal = div(rat(1), var(0));
    let statement = real(
        op(Op::Subtract, vec![Arc::clone(&reciprocal), reciprocal]),
        Some(-1),
        Some(1),
    );
    assert!(matches!(
        context.decide_convergence(statement.clone()),
        ConvergenceDecision::Unknown(_)
    ));
    let proof = improper(&context, &statement, ConvergenceConclusion::Absolute);
    assert_eq!(proof.quantitative_bound(), Some(q(0)));
    assert!(!context.check_convergence(&statement, &proof));
}

#[test]
fn invalid_real_branch_and_included_outer_pole_cannot_be_erased() {
    let context = Context::default();
    let nonreal_half = real(div(rat(1), sqrt(var(0))), Some(-1), Some(1));
    assert!(matches!(
        context.decide_improper_convergence(nonreal_half),
        ConvergenceDecision::Unknown(_)
    ));

    let mixed = real(
        div(
            rat(1),
            mul(vec![var(0), op(Op::Subtract, vec![var(0), rat(1)])]),
        ),
        Some(0),
        Some(2),
    );
    assert!(matches!(
        context.decide_improper_convergence(mixed),
        ConvergenceDecision::Unknown(_)
    ));
}

#[test]
fn integer_counting_ignores_only_events_outside_the_integer_support() {
    let context = Context::default();
    let half_integer = op(Op::Subtract, vec![mul(vec![rat(2), var(0)]), rat(1)]);
    let convergent = counting(div(rat(1), pow(half_integer, 2)), Some(0), None, None);
    let proof = prove(&context, &convergent, ConvergenceConclusion::Absolute);
    assert_eq!(proof.isolated_root_intervals().unwrap().len(), 1);
    assert!(proof.tail_bound(0, &q(100)).unwrap().is_positive());
    let actual_integer = counting(div(rat(1), var(0)), Some(-1), Some(1), None);
    assert!(matches!(
        context.decide_convergence(actual_integer),
        ConvergenceDecision::Unknown(_)
    ));
}

#[test]
fn piecewise_branches_carry_independent_improper_limits() {
    let context = Context::default();
    let mut statement = PiecewiseConvergenceClaim {
        axis: axis(Some(-1), Some(1)),
        measure: ConvergenceMeasure::Lebesgue,
        cuts: vec![q(0)],
        cells: vec![div(rat(1), sqrt(neg(var(0)))), div(rat(1), sqrt(var(0)))],
        cut_values: vec![None],
        geometric_ratio: None,
        outer_symbols: BTreeSet::new(),
    };
    let proof = context
        .decide_piecewise_convergence(statement.clone())
        .unwrap();
    assert_eq!(proof.conclusion(), ConvergenceConclusion::Absolute);
    assert!(context.check_piecewise_convergence(&statement, &proof));
    assert!(proof.quantitative_bound().unwrap() >= q(4));
    let pole = div(rat(1), var(0));
    statement.cells = vec![Arc::clone(&pole), pole];
    assert!(!context.check_piecewise_convergence(&statement, &proof));
    let proof = context
        .decide_piecewise_convergence(statement.clone())
        .unwrap();
    assert_eq!(proof.conclusion(), ConvergenceConclusion::Divergent);
    assert!(context.check_piecewise_convergence(&statement, &proof));
}

#[test]
fn a_piecewise_integer_cut_requires_its_own_defined_value() {
    let context = Context::default();
    let mut statement = PiecewiseConvergenceClaim {
        axis: axis(Some(-1), Some(1)),
        measure: ConvergenceMeasure::Counting,
        cuts: vec![q(0)],
        cells: vec![rat(1), rat(2)],
        cut_values: vec![None],
        geometric_ratio: None,
        outer_symbols: BTreeSet::new(),
    };
    assert!(
        context
            .decide_piecewise_convergence(statement.clone())
            .is_err()
    );
    statement.cut_values[0] = Some(div(rat(1), var(0)));
    assert!(
        context
            .decide_piecewise_convergence(statement.clone())
            .is_err()
    );
    statement.cut_values[0] = Some(rat(3));
    let proof = context
        .decide_piecewise_convergence(statement.clone())
        .unwrap();
    assert_eq!(proof.quantitative_bound(), Some(q(6)));
    assert!(context.check_piecewise_convergence(&statement, &proof));
}

#[test]
fn a_separable_product_has_replayable_real_null_fibers_and_absolute_mass() {
    use ConvergenceMeasure::Counting;
    use ConvergenceMeasure::Lebesgue;
    let context = Context::default();
    let pole = div(rat(1), sqrt(op(Op::Abs, vec![var(0)])));
    let mut statement = claim(
        mul(vec![pole, div(rat(1), pow(var(1), 2))]),
        vec![axis(Some(-1), Some(1)), axis(Some(1), None)],
        vec![Lebesgue, Counting],
    );
    assert!(matches!(
        context.decide_convergence(statement.clone()),
        ConvergenceDecision::Unknown(_)
    ));
    let proof = improper(&context, &statement, ConvergenceConclusion::Absolute);
    assert!(proof.requires_null_extension());
    assert_eq!(proof.null_fiber_intervals(0).unwrap().len(), 1);
    assert!(proof.null_fiber_intervals(1).is_none());
    assert!(proof.quantitative_bound().unwrap() >= q(4));
    assert!(proof.tail_bound(1, &q(100)).unwrap().is_positive());
    assert!(!context.check_convergence(&statement, &proof));
    statement.axes[1].lower = Some(closed(0));
    assert!(matches!(
        context.decide_improper_convergence(statement),
        ConvergenceDecision::Unknown(_)
    ));
}

#[test]
fn a_nonseparable_exception_does_not_get_an_axis_fiber_certificate() {
    use ConvergenceMeasure::Lebesgue;
    let context = Context::default();
    let difference = op(Op::Subtract, vec![var(0), var(1)]);
    let statement = claim(
        div(rat(1), sqrt(op(Op::Abs, vec![difference]))),
        vec![axis(Some(0), Some(1)), axis(Some(0), Some(1))],
        vec![Lebesgue, Lebesgue],
    );
    let proof = improper(&context, &statement, ConvergenceConclusion::Absolute);
    assert!(proof.requires_null_extension());
    assert!(proof.null_fiber_intervals(0).is_none());
    let plane = proof.affine_null_hyperplane().unwrap();
    assert_eq!(plane.coefficients(), &[q(1), q(-1)]);
    assert_eq!(*plane.order(), Rational::new((-1).into(), 2.into()));
    assert!(proof.quantitative_bound().unwrap().is_positive());
}

#[test]
fn a_nonconstant_borel_amplitude_preserves_the_uniform_affine_tube_bound() {
    use ConvergenceMeasure::Lebesgue;
    let context = Context::default();
    let step = op(
        Op::Heaviside,
        vec![op(Op::Subtract, vec![add(vec![var(0), var(1)]), rat(1)])],
    );
    let affine_amplitude = add(vec![var(0), var(1)]);
    let level = op(Op::Subtract, vec![var(0), var(1)]);
    let source = claim(
        mul(vec![
            step,
            affine_amplitude,
            div(rat(1), sqrt(op(Op::Abs, vec![level]))),
        ]),
        vec![axis(Some(0), Some(1)), axis(Some(0), Some(1))],
        vec![Lebesgue, Lebesgue],
    );
    let proof = improper(&context, &source, ConvergenceConclusion::Absolute);
    assert!(!context.check_convergence(&source, &proof));
    assert!(
        proof.hyperplane_tube_bound(&q(100).recip()).unwrap()
            < proof.hyperplane_tube_bound(&q(4).recip()).unwrap()
    );
    assert!(
        proof
            .hyperplane_section_bound(0, &q(100).recip())
            .unwrap()
            .is_positive()
    );
    assert!(
        proof
            .hyperplane_section_bound(1, &q(100).recip())
            .unwrap()
            .is_positive()
    );
}

#[test]
fn a_nonlinear_level_has_an_exact_transverse_polynomial_chart() {
    use ConvergenceMeasure::Lebesgue;
    let context = Context::default();
    let level = op(Op::Subtract, vec![pow(var(0), 2), pow(var(1), 2)]);
    let source = claim(
        div(rat(1), sqrt(op(Op::Abs, vec![Arc::clone(&level)]))),
        vec![axis(Some(1), Some(2)), axis(Some(-2), Some(2))],
        vec![Lebesgue, Lebesgue],
    );
    let proof = improper(&context, &source, ConvergenceConclusion::Absolute);
    let charts = proof.null_charts();
    assert_eq!(charts.len(), 1);
    assert_eq!(charts[0].level(), &level);
    assert_eq!(charts[0].transverse_coordinate(), 0);
    assert_eq!(charts[0].jacobian_lower(), &q(2));
    assert!(proof.affine_null_hyperplane().is_none());
    assert!(proof.quantitative_bound().unwrap().is_positive());
}

#[test]
fn finite_unions_replay_the_null_geometry_and_the_sum_bound_independently() {
    use ConvergenceMeasure::Lebesgue;
    let context = Context::default();
    let first = op(Op::Subtract, vec![var(0), var(1)]);
    let second = op(Op::Subtract, vec![add(vec![var(0), var(1)]), rat(1)]);
    let term = |level| div(rat(1), sqrt(op(Op::Abs, vec![level])));
    let source = claim(
        op(
            Op::Subtract,
            vec![term(Arc::clone(&first)), term(Arc::clone(&second))],
        ),
        vec![axis(Some(0), Some(1)), axis(Some(0), Some(1))],
        vec![Lebesgue, Lebesgue],
    );
    let proof = improper(&context, &source, ConvergenceConclusion::Absolute);
    assert_eq!(proof.null_charts().len(), 2);
    let levels = vec![first, second];
    let union = context
        .decide_joint_null_set(&levels, &source.axes, &source.measures)
        .unwrap();
    assert!(context.check_joint_null_set(&levels, &source.axes, &source.measures, &union));
    assert!(!context.check_joint_null_set(&levels[..1], &source.axes, &source.measures, &union));
    assert_eq!(
        union.quantitative_tube_measure(&q(100).recip()),
        Some(Rational::new(1.into(), 25.into()))
    );
    assert!(
        proof.joint_null_tube_bound(&q(10_000).recip()).unwrap()
            < proof.joint_null_tube_bound(&q(100).recip()).unwrap()
    );
}

#[test]
fn chart_certification_never_discards_counting_atoms_or_a_whole_undefined_side() {
    use ConvergenceMeasure::Counting;
    use ConvergenceMeasure::Lebesgue;
    let context = Context::default();
    let diagonal = op(Op::Subtract, vec![var(0), var(1)]);
    let mixed = claim(
        div(rat(1), sqrt(op(Op::Abs, vec![Arc::clone(&diagonal)]))),
        vec![axis(Some(0), Some(2)), axis(Some(0), Some(2))],
        vec![Lebesgue, Counting],
    );
    let proof = improper(&context, &mixed, ConvergenceConclusion::Absolute);
    assert_eq!(
        proof
            .affine_null_hyperplane()
            .unwrap()
            .transverse_coordinate(),
        0
    );
    assert!(proof.hyperplane_section_bound(1, &q(100).recip()).is_none());
    let mut counted = mixed.clone();
    counted.measures[0] = Counting;
    assert!(
        context
            .decide_joint_null_set(&[Arc::clone(&diagonal)], &counted.axes, &counted.measures)
            .is_none()
    );
    assert!(matches!(
        context.decide_improper_convergence(counted),
        ConvergenceDecision::Unknown(_)
    ));
    let mut one_side = mixed;
    one_side.measures[1] = Lebesgue;
    one_side.expression = div(rat(1), sqrt(Arc::clone(&diagonal)));
    assert!(matches!(
        context.decide_improper_convergence(one_side.clone()),
        ConvergenceDecision::Unknown(_)
    ));
    one_side.expression = div(rat(1), op(Op::Abs, vec![diagonal]));
    assert!(matches!(
        context.decide_improper_convergence(one_side),
        ConvergenceDecision::Unknown(_)
    ));
}

fn inverse_affine_radical(
    level: Arc<AnalyticExpr>,
    denominator: i32,
) -> Arc<AnalyticExpr> {
    let radical = match denominator {
        | 2 => Op::Sqrt,
        | 3 => Op::Cbrt,
        | _ => unreachable!(),
    };
    div(rat(1), op(radical, vec![op(Op::Abs, vec![level])]))
}

fn arrangement_claim(expression: Arc<AnalyticExpr>) -> ConvergenceClaim {
    claim(
        expression,
        vec![axis(Some(-2), Some(2)); 2],
        vec![ConvergenceMeasure::Lebesgue; 2],
    )
}

#[test]
fn a_joint_radical_has_two_independent_transverse_coordinates_and_uniform_tubes() {
    let context = Context::default();
    let difference = op(Op::Subtract, vec![var(0), var(1)]);
    let sum = add(vec![var(0), var(1)]);
    let body = div(rat(1), sqrt(op(Op::Abs, vec![mul(vec![difference, sum])])));
    let source = arrangement_claim(body);
    let proof = improper(&context, &source, ConvergenceConclusion::Absolute);
    assert_eq!(proof.joint_transverse_rank(), Some(2));
    assert_eq!(proof.null_charts().len(), 2);
    assert!(proof.quantitative_bound().unwrap().is_positive());
    assert!(
        proof.joint_null_tube_bound(&q(10_000).recip()).unwrap()
            < proof.joint_null_tube_bound(&q(100).recip()).unwrap()
    );
    let mut changed = source;
    changed.axes[0] = axis(Some(-1), Some(1));
    assert!(!context.check_improper_convergence(&changed, &proof));
}

#[test]
fn two_displaced_parallel_tubes_can_have_joint_power_above_one() {
    let context = Context::default();
    let level = op(Op::Subtract, vec![var(0), var(1)]);
    let shifted = op(Op::Subtract, vec![Arc::clone(&level), rat(1)]);
    let singular = |level| pow(inverse_affine_radical(level, 3), 2);
    let source = arrangement_claim(mul(vec![singular(level), singular(shifted)]));
    let proof = improper(&context, &source, ConvergenceConclusion::Absolute);
    assert_eq!(proof.joint_transverse_rank(), Some(1));
    assert_eq!(proof.null_charts().len(), 2);
    assert!(proof.quantitative_bound().unwrap().is_positive());
}

#[test]
fn coincident_factors_add_their_orders_before_testing_the_intersection() {
    let context = Context::default();
    let level = op(Op::Subtract, vec![var(0), var(1)]);
    let scaled = mul(vec![rat(2), Arc::clone(&level)]);
    let cross = inverse_affine_radical(add(vec![var(0), var(1)]), 2);
    let first = inverse_affine_radical(level, 2);
    let source = arrangement_claim(mul(vec![
        Arc::clone(&first),
        inverse_affine_radical(Arc::clone(&scaled), 3),
        Arc::clone(&cross),
    ]));
    let proof = improper(&context, &source, ConvergenceConclusion::Absolute);
    assert_eq!(proof.joint_transverse_rank(), Some(2));
    assert_eq!(proof.null_charts().len(), 2);
    let critical = arrangement_claim(mul(vec![first, inverse_affine_radical(scaled, 2), cross]));
    assert!(matches!(
        context.decide_improper_convergence(critical),
        ConvergenceDecision::Unknown(_)
    ));
}

#[test]
fn dependent_triple_intersections_use_the_rank_of_every_intersecting_subfamily() {
    let context = Context::default();
    let offset_sum = |offset| op(Op::Subtract, vec![add(vec![var(0), var(1)]), rat(offset)]);
    let body = |offset, denominator, magnitude| {
        mul(vec![var(0), var(1), offset_sum(offset)]
            .into_iter()
            .map(|level| pow(inverse_affine_radical(level, denominator), magnitude))
            .collect())
    };
    let subcritical = arrangement_claim(body(0, 2, 1));
    let proof = improper(&context, &subcritical, ConvergenceConclusion::Absolute);
    assert_eq!(proof.joint_transverse_rank(), Some(2));
    assert_eq!(proof.null_charts().len(), 3);
    let critical = arrangement_claim(body(0, 3, 2));
    assert!(matches!(
        context.decide_improper_convergence(critical),
        ConvergenceDecision::Unknown(_)
    ));
    let displaced = arrangement_claim(body(1, 3, 2));
    let proof = improper(&context, &displaced, ConvergenceConclusion::Absolute);
    assert_eq!(proof.null_charts().len(), 3);
}

#[test]
fn a_counting_coordinate_cannot_supply_a_second_transverse_direction() {
    let context = Context::default();
    let body = |magnitude| {
        let first = op(Op::Subtract, vec![var(0), var(1)]);
        let second = add(vec![var(0), var(1)]);
        mul(vec![first, second]
            .into_iter()
            .map(|level| pow(inverse_affine_radical(level, 3), magnitude))
            .collect())
    };
    let mut accepted = arrangement_claim(body(1));
    accepted.measures[1] = ConvergenceMeasure::Counting;
    let proof = improper(&context, &accepted, ConvergenceConclusion::Absolute);
    assert_eq!(proof.joint_transverse_rank(), Some(1));
    let mut rejected = accepted;
    rejected.expression = body(2);
    assert!(matches!(
        context.decide_improper_convergence(rejected),
        ConvergenceDecision::Unknown(_)
    ));
}

#[test]
fn a_multichart_factor_needs_a_defined_value_on_both_open_sides() {
    let context = Context::default();
    let difference = op(Op::Subtract, vec![var(0), var(1)]);
    let sum = add(vec![var(0), var(1)]);
    let unchecked_sign = arrangement_claim(div(rat(1), sqrt(mul(vec![difference, sum]))));
    assert!(matches!(
        context.decide_improper_convergence(unchecked_sign),
        ConvergenceDecision::Unknown(_)
    ));
}

#[test]
fn higher_rank_charts_replay_the_full_intersection_bound() {
    let context = Context::default();
    let levels = [
        var(0),
        var(1),
        var(2),
        add(vec![var(0), var(1)]),
        add(vec![var(1), var(2)]),
        add(vec![var(0), var(2)]),
    ];
    let source = claim(
        mul(levels
            .into_iter()
            .map(|level| inverse_affine_radical(level, 3))
            .collect()),
        vec![axis(Some(-1), Some(1)); 3],
        vec![ConvergenceMeasure::Lebesgue; 3],
    );
    let proof = improper(&context, &source, ConvergenceConclusion::Absolute);
    assert_eq!(proof.joint_transverse_rank(), Some(3));
    assert_eq!(proof.null_charts().len(), 6);
    assert!(proof.quantitative_bound().unwrap().is_positive());
}

#[test]
fn a_sum_turns_a_chart_from_another_term_into_a_uniform_tube_bound() {
    let context = Context::default();
    let first = inverse_affine_radical(op(Op::Subtract, vec![var(0), var(1)]), 2);
    let second = inverse_affine_radical(add(vec![var(0), var(1)]), 2);
    let third = inverse_affine_radical(op(Op::Subtract, vec![var(0), rat(1)]), 2);
    let source = arrangement_claim(add(vec![mul(vec![first, second]), third]));
    let proof = improper(&context, &source, ConvergenceConclusion::Absolute);
    assert_eq!(proof.null_charts().len(), 3);
    assert_eq!(proof.joint_transverse_rank(), Some(2));
    assert!(
        proof.joint_null_tube_bound(&q(10_000).recip()).unwrap()
            < proof.joint_null_tube_bound(&q(100).recip()).unwrap()
    );
}

fn box_away_from_zero() -> BoxAxis {
    BoxAxis {
        lower: Some(BoxEndpoint::Closed(RealForm::constant(q(2).recip()))),
        upper: Some(BoxEndpoint::Closed(RealForm::constant(q(3) / q(2)))),
    }
}

#[test]
fn curved_normal_crossings_have_an_injective_two_coordinate_chart() {
    let context = Context::default();
    let square_box = box_away_from_zero();
    for (a, b) in [(1, 1), (2, 1), (1, 3)] {
        let x2 = mul(vec![rat(a), pow(var(0), 2)]);
        let y2 = mul(vec![rat(b), pow(var(1), 2)]);
        let ellipse = op(
            Op::Subtract,
            vec![add(vec![Arc::clone(&x2), Arc::clone(&y2)]), rat(a + b)],
        );
        let second = op(Op::Subtract, vec![x2, y2]);
        let second = op(Op::Subtract, vec![second, rat(a - b)]);
        let source = claim(
            inverse_affine_radical(mul(vec![ellipse, second]), 2),
            vec![square_box.clone(); 2],
            vec![ConvergenceMeasure::Lebesgue; 2],
        );
        let proof = improper(&context, &source, ConvergenceConclusion::Absolute);
        assert_eq!(proof.joint_transverse_rank(), Some(2));
        let charts = proof.polynomial_charts();
        assert!(
            charts
                .iter()
                .any(|local| local.coordinates() == [0, 1] && local.levels().len() == 2)
        );
        assert!(
            charts
                .iter()
                .all(|local| local.bounds().len() == 2 && local.jacobian_lower().is_positive())
        );
        assert!(proof.quantitative_bound().unwrap().is_positive());
        assert!(
            proof.joint_null_tube_bound(&q(10_000).recip()).unwrap()
                < proof.joint_null_tube_bound(&q(100).recip()).unwrap()
        );
        assert!(!context.check_convergence(&source, &proof));
    }
}

#[test]
fn a_compact_circle_and_two_sheets_need_distinct_local_charts() {
    let context = Context::default();
    let x2 = pow(var(0), 2);
    let y2 = pow(var(1), 2);
    let circle = op(
        Op::Subtract,
        vec![add(vec![Arc::clone(&x2), Arc::clone(&y2)]), rat(1)],
    );
    let source = arrangement_claim(inverse_affine_radical(circle, 2));
    let proof = improper(&context, &source, ConvergenceConclusion::Absolute);
    let charts = proof.polynomial_charts();
    assert!(charts.iter().any(|cell| cell.coordinates() == [0]));
    assert!(charts.iter().any(|cell| cell.coordinates() == [1]));

    let cross = mul(vec![rat(2), var(0), var(1)]);
    for level in [1, 2] {
        let real_part = op(
            Op::Subtract,
            vec![
                op(Op::Subtract, vec![Arc::clone(&x2), Arc::clone(&y2)]),
                rat(level),
            ],
        );
        let source = arrangement_claim(inverse_affine_radical(
            mul(vec![real_part, Arc::clone(&cross)]),
            2,
        ));
        let proof = improper(&context, &source, ConvergenceConclusion::Absolute);
        assert!(
            proof
                .polynomial_charts()
                .iter()
                .filter(|cell| cell.coordinates().len() == 2)
                .count()
                >= 2
        );
    }
}

#[test]
fn nonlinear_slice_cover_uses_integer_atoms_instead_of_their_real_hull() {
    let context = Context::default();
    let x2 = pow(var(0), 2);
    let y2 = pow(var(1), 2);
    let ellipse = op(
        Op::Subtract,
        vec![add(vec![Arc::clone(&x2), Arc::clone(&y2)]), rat(2)],
    );
    let second = op(Op::Subtract, vec![x2, y2]);
    let body = |multiplier| {
        inverse_affine_radical(
            mul(vec![Arc::clone(&ellipse), Arc::clone(&second), multiplier]),
            2,
        )
    };
    let nonzero_on_atoms = op(Op::Subtract, vec![mul(vec![rat(2), var(2)]), rat(1)]);
    let mut source = claim(
        body(nonzero_on_atoms),
        vec![
            box_away_from_zero(),
            box_away_from_zero(),
            axis(Some(0), Some(1)),
        ],
        vec![
            ConvergenceMeasure::Lebesgue,
            ConvergenceMeasure::Lebesgue,
            ConvergenceMeasure::Counting,
        ],
    );
    let proof = improper(&context, &source, ConvergenceConclusion::Absolute);
    assert!(
        proof
            .polynomial_charts()
            .iter()
            .all(|chart| chart.bounds()[2][0] == chart.bounds()[2][1])
    );
    source.expression = body(var(2));
    assert!(matches!(
        context.decide_improper_convergence(source),
        ConvergenceDecision::Unknown(_)
    ));
}

#[test]
fn a_tangent_overlapping_pole_and_a_principal_value_are_both_rejected() {
    let context = Context::default();
    let tangent = op(Op::Subtract, vec![var(1), pow(var(0), 2)]);
    let product = op(Op::Abs, vec![mul(vec![var(1), Arc::clone(&tangent)])]);
    let denominator = mul(vec![
        sqrt(Arc::clone(&product)),
        op(Op::Cbrt, vec![product]),
    ]);
    // For y between x^2/4 and x^2/2 the integrand is of size x^(-10/3).
    // The width proportional to x^2 still leaves a divergent x integral.
    let claim = arrangement_claim(div(rat(1), denominator));
    assert!(matches!(
        context.decide_improper_convergence(claim),
        ConvergenceDecision::Unknown(_)
    ));

    // Each fixed x with |x| < 1 admits a logarithmic principal value in y.
    // The ordinary integrals on each side of y = x^2 diverge.
    let principal_value_only = arrangement_claim(div(rat(1), tangent));
    assert!(matches!(
        context.decide_improper_convergence(principal_value_only),
        ConvergenceDecision::Unknown(_)
    ));
}
