//! Public exact disintegration and integration of finite labeled mixtures.

use std::collections::BTreeSet;
use std::sync::Arc;

use rssn::deduction::AnalyticExpr;
use rssn::deduction::AnalyticOperator as Op;
use rssn::deduction::AnalyticPredicate;
use rssn::deduction::AtomicMass;
use rssn::deduction::BoxAxis;
use rssn::deduction::BoxEndpoint;
use rssn::deduction::CellWeight;
use rssn::deduction::Context;
use rssn::deduction::DisintegratedIntegralClaim;
use rssn::deduction::DisintegratedIntegralDecision;
use rssn::deduction::DisintegratedIntegralUnknown;
use rssn::deduction::DisintegrationDecision;
use rssn::deduction::DisintegrationUnknown;
use rssn::deduction::FiniteJointMeasure;
use rssn::deduction::KernelVersion;
use rssn::deduction::LabeledMeasure;
use rssn::deduction::MeasureContract;
use rssn::deduction::MeasureExpr;
use rssn::deduction::MeasureRegion;
use rssn::deduction::ObservationCell;
use rssn::deduction::Predicate;
use rssn::deduction::ProductIntegralTheorem;
use rssn::deduction::Rational;
use rssn::deduction::RealForm;
use rssn::deduction::Relation;

fn q(value: i32) -> Rational {
    Rational::from_integer(value.into())
}
fn val(value: i32) -> Arc<AnalyticExpr> {
    Arc::new(AnalyticExpr::Rational(q(value)))
}
fn slot(index: usize) -> Arc<AnalyticExpr> {
    Arc::new(AnalyticExpr::Coordinate(index))
}
fn op(
    operation: Op,
    args: Vec<Arc<AnalyticExpr>>,
) -> Arc<AnalyticExpr> {
    Arc::new(AnalyticExpr::Primitive(operation, args))
}

fn ambient(
    lower: BoxEndpoint,
    upper: i32,
) -> BoxAxis {
    BoxAxis {
        lower: Some(lower),
        upper: Some(BoxEndpoint::Closed(RealForm::constant(q(upper)))),
    }
}

fn closed(lower: i32) -> BoxEndpoint {
    BoxEndpoint::Closed(RealForm::constant(q(lower)))
}
fn open(lower: i32) -> BoxEndpoint {
    BoxEndpoint::Open(RealForm::constant(q(lower)))
}

fn restricted(
    base: MeasureExpr,
    region: MeasureRegion,
) -> MeasureExpr {
    MeasureExpr::Restrict {
        base: Box::new(base),
        region,
    }
}

fn weighted(
    base: MeasureExpr,
    density: Arc<AnalyticExpr>,
) -> MeasureExpr {
    MeasureExpr::Weighted {
        base: Box::new(base),
        density,
    }
}

fn comparison(
    relation: Relation,
    target: i32,
) -> MeasureRegion {
    MeasureRegion::Comparison {
        left: slot(0),
        relation,
        right: val(target),
    }
}

fn with_label(
    label: i32,
    measure: MeasureExpr,
) -> LabeledMeasure {
    LabeledMeasure {
        label: q(label),
        measure,
    }
}

fn atom(
    point: i32,
    mass: i32,
) -> AtomicMass {
    AtomicMass {
        point: q(point),
        weight: q(mass),
    }
}

fn mixture() -> FiniteJointMeasure {
    let nonnegative_two = op(
        Op::Add,
        vec![val(2), op(Op::Subtract, vec![slot(0), slot(0)])],
    );
    let both = MeasureRegion::And(vec![
        comparison(Relation::Ge, 1),
        comparison(Relation::Lt, 2),
    ]);
    FiniteJointMeasure {
        observation: ambient(open(0), 3),
        fibers: vec![
            with_label(
                0,
                restricted(MeasureExpr::Lebesgue, comparison(Relation::Le, 2)),
            ),
            with_label(
                1,
                restricted(
                    weighted(MeasureExpr::Lebesgue, nonnegative_two),
                    comparison(Relation::Ge, 1),
                ),
            ),
            with_label(0, MeasureExpr::FiniteAtomic(vec![atom(1, 1), atom(1, 1)])),
            with_label(1, restricted(MeasureExpr::CountingIntegers, both)),
            with_label(7, weighted(MeasureExpr::Lebesgue, val(0))),
        ],
    }
}

fn integral_of_observation(piece: &CellWeight) -> Rational {
    let integral = match &piece.cell {
        | ObservationCell::Point(point) => point.clone(),
        | ObservationCell::Interval { lower, upper } => (upper.pow(2) - lower.pow(2)) / q(2),
    };
    &piece.weight * integral
}

#[test]
fn weighted_continuous_and_atomic_fibers_reorder_with_a_genuine_posterior() {
    let context = Context::default();
    let claim = DisintegratedIntegralClaim {
        measure: mixture(),
        integrand: op(
            Op::Multiply,
            vec![
                op(
                    Op::Subtract,
                    vec![op(Op::Multiply, vec![val(2), slot(0)]), val(1)],
                ),
                slot(1),
            ],
        ),
        outer_symbols: BTreeSet::new(),
    };
    let DisintegratedIntegralDecision::Proven(proof) =
        context.decide_disintegrated_integral(claim.clone())
    else {
        panic!("a finite signed polynomial admits both integrations");
    };
    assert_eq!(proof.theorem(), ProductIntegralTheorem::Fubini);
    assert!(proof.supporting_cells() >= 4);
    assert!(context.check_disintegrated_integral(&claim, &proof));
    assert!(
        context
            .check_disintegrated_integral_with_support(&claim, &proof)
            .unwrap()
            .is_empty()
    );

    let joint = proof.disintegration();
    assert!(context.check_disintegration(&claim.measure, joint));
    assert_eq!(joint.total_mass(), q(9));
    assert_eq!(
        joint
            .label_fibers()
            .iter()
            .map(|fiber| fiber.marginal_mass().clone())
            .collect::<Vec<_>>(),
        vec![q(4), q(5), q(0)]
    );
    let KernelVersion::OnSupport(at_atom) = joint.posterior_at(&q(1)) else {
        panic!("integer atom")
    };
    let KernelVersion::OnSupport(on_interval) = joint.posterior_at(&(q(3) / q(2))) else {
        panic!("open cell")
    };
    assert_eq!(
        (&at_atom[0].weight, &at_atom[1].weight),
        (&(q(2) / q(3)), &(q(1) / q(3)))
    );
    assert_eq!(
        (&on_interval[0].weight, &on_interval[1].weight),
        (&(q(1) / q(3)), &(q(2) / q(3)))
    );
    assert_eq!(
        joint.posterior_at(&q(2)),
        KernelVersion::NullMarginal(&[atom(0, 1)])
    );
    assert_eq!(
        joint.posterior_at(&q(0)),
        KernelVersion::NullMarginal(&[atom(0, 1)])
    );
    assert!(matches!(
        joint.conditional_at(&q(7)),
        KernelVersion::NullMarginal(_)
    ));

    let forward: Rational = joint
        .label_fibers()
        .iter()
        .map(|fiber| {
            let KernelVersion::OnSupport(pieces) = fiber.observation_kernel() else {
                return q(0);
            };
            fiber.marginal_mass()
                * (q(2) * fiber.label() - q(1))
                * pieces.iter().map(integral_of_observation).sum::<Rational>()
        })
        .sum();
    let posterior: Rational = joint
        .observation_fibers()
        .iter()
        .map(|fiber| {
            let KernelVersion::OnSupport(labels) = fiber.label_kernel() else {
                return q(0);
            };
            integral_of_observation(fiber.marginal())
                * labels
                    .iter()
                    .map(|entry| &entry.weight * (q(2) * &entry.point - q(1)))
                    .sum::<Rational>()
        })
        .sum();
    assert_eq!(forward, q(5));
    assert_eq!(posterior, forward);

    let mut changed = claim;
    changed.measure.fibers[2].measure = MeasureExpr::FiniteAtomic(vec![atom(1, 1)]);
    assert!(!context.check_disintegrated_integral(&changed, &proof));
}

#[test]
fn zero_mass_versions_are_explicit_and_never_fill_a_positive_singular_atom() {
    let context = Context::default();
    let integral = |lower, additional| {
        DisintegratedIntegralClaim {
            measure: FiniteJointMeasure {
                observation: ambient(lower, 1),
                fibers: vec![
                    with_label(0, MeasureExpr::Lebesgue),
                    with_label(1, additional),
                ],
            },
            integrand: op(Op::Divide, vec![val(1), slot(1)]),
            outer_symbols: BTreeSet::new(),
        }
    };
    let safe = integral(open(0), MeasureExpr::FiniteAtomic(vec![atom(0, 1)]));
    let DisintegratedIntegralDecision::Proven(tonelli) =
        context.decide_disintegrated_integral_for(safe.clone(), ProductIntegralTheorem::Tonelli)
    else {
        panic!("the removed atom must not supply a domain obligation");
    };
    assert!(context.check_disintegrated_integral(&safe, &tonelli));
    assert!(matches!(
        context.decide_disintegrated_integral_for(safe, ProductIntegralTheorem::Fubini),
        DisintegratedIntegralDecision::Unknown(_)
    ));
    let bad = integral(closed(0), MeasureExpr::FiniteAtomic(vec![atom(0, 1)]));
    assert!(
        matches!(context.decide_disintegrated_integral_for(bad, ProductIntegralTheorem::Tonelli),
        DisintegratedIntegralDecision::Unknown(DisintegratedIntegralUnknown::Cell { label, cell: ObservationCell::Point(point), .. }) if label == q(1) && point == q(0))
    );
}

#[test]
fn missing_measure_laws_and_incompatible_observation_fibers_are_distinguished() {
    let context = Context::default();
    let measure = |base| {
        FiniteJointMeasure {
            observation: ambient(closed(0), 3),
            fibers: vec![with_label(0, base)],
        }
    };
    let name: Arc<str> = "unresolved".into();
    let declared = measure(MeasureExpr::Declared(Arc::clone(&name)));
    assert_eq!(
        context.decide_disintegration(declared.clone()),
        DisintegrationDecision::Unknown(DisintegrationUnknown::SigmaFinite(Arc::clone(&name)))
    );
    let scope =
        context
            .clone()
            .assuming_predicate(Predicate::Analytic(AnalyticPredicate::Measure(
                MeasureContract::SigmaFiniteBorel(Arc::clone(&name)),
            )));
    assert_eq!(
        scope.decide_disintegration(declared),
        DisintegrationDecision::Unknown(DisintegrationUnknown::UnsupportedReference(name))
    );
    let illegal_density = op(Op::Log, vec![op(Op::Subtract, vec![slot(0), val(4)])]);
    assert_eq!(
        context.decide_disintegration(measure(weighted(MeasureExpr::Lebesgue, illegal_density))),
        DisintegrationDecision::Unknown(DisintegrationUnknown::FiberMeasurability)
    );
    assert_eq!(
        context.decide_disintegration(measure(weighted(MeasureExpr::Lebesgue, val(-1)))),
        DisintegrationDecision::Unknown(DisintegrationUnknown::NegativeMass)
    );
    assert_eq!(
        context.decide_disintegration(measure(MeasureExpr::Product(vec![
            MeasureExpr::Lebesgue,
            MeasureExpr::CountingIntegers
        ]))),
        DisintegrationDecision::Unknown(DisintegrationUnknown::IncompatibleFiber)
    );
}

#[test]
fn a_sigma_finite_joint_can_have_a_non_sigma_finite_projection() {
    // Lebesgue measure at the single label 0 is sigma-finite on the joint
    // space. Its label marginal has infinite mass at one point, and hence
    // no countable cover by sets of finite marginal mass.
    let input = FiniteJointMeasure {
        observation: BoxAxis {
            lower: None,
            upper: None,
        },
        fibers: vec![with_label(0, MeasureExpr::Lebesgue)],
    };
    assert_eq!(
        Context::default().decide_disintegration(input),
        DisintegrationDecision::Unknown(DisintegrationUnknown::UnsupportedDomain)
    );
}

#[test]
fn rational_boundary_atoms_and_boolean_cuts_are_exact() {
    let context = Context::default();
    for (n, d) in [(1, 2), (2, 3), (3, 5)] {
        let point = q(n) / q(d);
        let affine = op(
            Op::Subtract,
            vec![val(n), op(Op::Multiply, vec![val(d), slot(0)])],
        );
        let negative_or_equal = MeasureRegion::Comparison {
            left: affine,
            relation: Relation::Ge,
            right: val(0),
        };
        let exclusive = MeasureRegion::Not(Box::new(MeasureRegion::Or(vec![
            MeasureRegion::Empty,
            negative_or_equal,
        ])));
        let measure = FiniteJointMeasure {
            observation: ambient(closed(0), 1),
            fibers: vec![
                with_label(
                    0,
                    MeasureExpr::FiniteAtomic(vec![AtomicMass {
                        point: point.clone(),
                        weight: q(2),
                    }]),
                ),
                with_label(1, restricted(MeasureExpr::Lebesgue, exclusive.clone())),
                with_label(
                    1,
                    restricted(
                        MeasureExpr::FiniteAtomic(vec![AtomicMass {
                            point: point.clone(),
                            weight: q(5),
                        }]),
                        exclusive,
                    ),
                ),
            ],
        };
        let DisintegrationDecision::Proven(proof) = context.decide_disintegration(measure.clone())
        else {
            panic!("rational cut")
        };
        assert!(context.check_disintegration(&measure, &proof));
        assert_eq!(proof.label_fibers()[1].marginal_mass(), &(q(1) - &point));
        assert_eq!(
            proof.posterior_at(&point),
            KernelVersion::OnSupport(&[atom(0, 1), atom(1, 0)])
        );
        assert_eq!(
            proof.posterior_at(&((&point + q(1)) / q(2))),
            KernelVersion::OnSupport(&[atom(0, 0), atom(1, 1)])
        );
    }
}

#[test]
fn disintegrated_integral_replay_preserves_finite_outer_input_requirements() {
    let parameter: Arc<str> = "outside".into();
    let claim = DisintegratedIntegralClaim {
        measure: mixture(),
        integrand: op(
            Op::Multiply,
            vec![
                Arc::new(AnalyticExpr::Free(Arc::clone(&parameter))),
                slot(1),
            ],
        ),
        outer_symbols: BTreeSet::from([Arc::clone(&parameter)]),
    };
    let empty = Context::default();
    assert!(
        matches!(empty.decide_disintegrated_integral(claim.clone()), DisintegratedIntegralDecision::Unknown(DisintegratedIntegralUnknown::RealScalar(name)) if name == parameter)
    );
    let scope = empty.clone().with_real(Arc::clone(&parameter));
    let DisintegratedIntegralDecision::Proven(proof) =
        scope.decide_disintegrated_integral_for(claim.clone(), ProductIntegralTheorem::Fubini)
    else {
        panic!("fixed finite parameter")
    };
    let support = scope
        .check_disintegrated_integral_with_support(&claim, &proof)
        .unwrap();
    assert!(support.required_real_inputs().contains(&parameter));
    assert!(!empty.check_disintegrated_integral(&claim, &proof));
}
