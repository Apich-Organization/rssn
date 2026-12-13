use super::super::AnalyticOperator as Op;
use super::super::BoxEndpoint;
use super::super::PremiseOrigin;
use super::super::RealForm;
use super::*;

fn q(n: i32) -> Rational {
    Rational::from_integer(n.into())
}

fn val(n: i32) -> Arc<AnalyticExpr> {
    Arc::new(AnalyticExpr::Rational(q(n)))
}

fn coord(i: usize) -> Arc<AnalyticExpr> {
    Arc::new(AnalyticExpr::Coordinate(i))
}

fn op(
    operation: Op,
    args: Vec<Arc<AnalyticExpr>>,
) -> Arc<AnalyticExpr> {
    Arc::new(AnalyticExpr::Primitive(operation, args))
}

fn axis(
    lo: Option<i32>,
    hi: Option<i32>,
) -> BoxAxis {
    let close = |value| BoxEndpoint::Closed(RealForm::constant(q(value)));
    BoxAxis {
        lower: lo.map(close),
        upper: hi.map(close),
    }
}

fn claim(
    measure: MeasureExpr,
    ambient: Vec<BoxAxis>,
    integrand: Arc<AnalyticExpr>,
) -> MeasureIntegralClaim {
    MeasureIntegralClaim {
        measure,
        ambient,
        integrand,
        outer_symbols: BTreeSet::new(),
    }
}

fn prove(
    context: &Context,
    source: &MeasureIntegralClaim,
    theorem: ProductIntegralTheorem,
) -> Box<MeasureIntegralCertificate> {
    let result = context.decide_measure_integral_for(source.clone(), theorem);
    let MeasureIntegralDecision::Proven(proof) = result else {
        panic!("expected {theorem:?} got {result:?}");
    };
    assert_eq!(proof.theorem(), theorem);
    assert!(context.check_measure_integral(source, &proof));
    proof
}

fn premise(contract: MeasureContract) -> Predicate {
    Predicate::Analytic(AnalyticPredicate::Measure(contract))
}

#[test]
fn a_declared_sigma_finite_measure_is_a_lexical_tonelli_premise() {
    let empty = Context::default();
    let name: Arc<str> = "custom".into();
    let statement = claim(
        MeasureExpr::Product(vec![
            MeasureExpr::Declared(Arc::clone(&name)),
            MeasureExpr::CountingIntegers,
        ]),
        vec![axis(None, None), axis(None, None)],
        val(1),
    );
    assert_eq!(
        empty.decide_measure_integral(statement.clone()),
        MeasureIntegralDecision::Unknown(MeasureIntegralUnknown::SigmaFinite(Arc::clone(&name)))
    );
    let law = premise(MeasureContract::SigmaFiniteBorel(Arc::clone(&name)));
    let scope = empty
        .clone()
        .assuming_predicate_from(law.clone(), PremiseOrigin::Lexical(6));
    let proof = prove(&scope, &statement, ProductIntegralTheorem::Tonelli);
    let support = scope
        .check_measure_integral_with_support(&statement, &proof)
        .unwrap();
    assert!(
        support
            .uses()
            .iter()
            .any(|entry| entry.origin() == PremiseOrigin::Lexical(6) && entry.premise() == &law)
    );
    assert!(!empty.check_measure_integral(&statement, &proof));
    let invalid =
        empty.assuming_predicate(premise(MeasureContract::MassAtMost { name, bound: q(-1) }));
    assert!(matches!(
        invalid.decide_measure_integral(statement),
        MeasureIntegralDecision::Unknown(MeasureIntegralUnknown::SigmaFinite(_))
    ));
}

#[test]
fn finite_noninteger_atoms_and_explicit_mass_contracts_give_fubini() {
    let context = Context::default();
    let finite = MeasureExpr::FiniteAtomic(vec![AtomicMass {
        point: Rational::new(1.into(), 2.into()),
        weight: q(2),
    }]);
    let statement = claim(
        MeasureExpr::Product(vec![finite, MeasureExpr::Lebesgue]),
        vec![axis(Some(-1), Some(1)), axis(Some(0), Some(1))],
        op(Op::Subtract, vec![coord(0), coord(1)]),
    );
    prove(&context, &statement, ProductIntegralTheorem::Fubini);

    let name: Arc<str> = "signed_density".into();
    let statement = claim(
        MeasureExpr::Product(vec![
            MeasureExpr::Declared(Arc::clone(&name)),
            MeasureExpr::Lebesgue,
        ]),
        vec![axis(None, None), axis(Some(0), Some(1))],
        op(Op::Sin, vec![coord(0)]),
    );
    let law = premise(MeasureContract::MassAtMost { name, bound: q(3) });
    let scope = context
        .clone()
        .assuming_predicate_from(law, PremiseOrigin::Lexical(11));
    let proof = prove(&scope, &statement, ProductIntegralTheorem::Fubini);
    assert!(!context.check_measure_integral(&statement, &proof));
}

#[test]
fn dependent_bounds_lower_to_the_triangle_and_discharge_its_domain_condition() {
    let context = Context::default();
    let endpoint = |expression| {
        DependentEndpoint {
            expression,
            closed: true,
        }
    };
    let triangle = MeasureRegion::from_dependent_bounds(&[
        DependentInterval {
            lower: Some(endpoint(val(0))),
            upper: Some(endpoint(coord(1))),
        },
        DependentInterval {
            lower: Some(endpoint(val(0))),
            upper: Some(endpoint(val(1))),
        },
    ])
    .unwrap();
    let base = MeasureExpr::Product(vec![MeasureExpr::Lebesgue, MeasureExpr::Lebesgue]);
    let integrand = op(Op::Sqrt, vec![op(Op::Subtract, vec![coord(1), coord(0)])]);
    let ambient = vec![axis(Some(0), Some(1)), axis(Some(0), Some(1))];
    let restricted = claim(
        MeasureExpr::Restrict {
            base: Box::new(base.clone()),
            region: triangle,
        },
        ambient.clone(),
        Arc::clone(&integrand),
    );
    let (factors, indicator) = restricted.ambient_product_and_indicator().unwrap();
    assert_eq!(factors, vec![MeasureExpr::Lebesgue, MeasureExpr::Lebesgue]);
    assert!(matches!(indicator, MeasureRegion::And(regions) if regions.len() == 1));
    let pointwise = claim(base, ambient, integrand);
    assert!(matches!(
        context.decide_measure_integral(pointwise.clone()),
        MeasureIntegralDecision::Unknown(_)
    ));
    let proof = prove(&context, &restricted, ProductIntegralTheorem::Fubini);
    assert!(
        context
            .check_measure_integral_with_support(&restricted, &proof)
            .unwrap()
            .is_empty()
    );
    assert!(!context.check_measure_integral(&pointwise, &proof));
    prove(&context, &restricted, ProductIntegralTheorem::Tonelli);
    assert!(
        MeasureRegion::from_dependent_bounds(&[
            DependentInterval {
                lower: None,
                upper: Some(endpoint(coord(0)))
            },
            DependentInterval {
                lower: None,
                upper: None
            },
        ])
        .is_none()
    );
}

#[test]
fn restricting_a_product_subtree_keeps_its_local_coordinate_scope() {
    let context = Context::default();
    let factor = MeasureExpr::Restrict {
        base: Box::new(MeasureExpr::Lebesgue),
        region: MeasureRegion::Comparison {
            left: coord(0),
            relation: super::super::Relation::Le,
            right: val(1),
        },
    };
    let statement = claim(
        MeasureExpr::Product(vec![MeasureExpr::Lebesgue, factor]),
        vec![axis(Some(0), Some(2)), axis(Some(0), Some(2))],
        op(Op::Sqrt, vec![op(Op::Subtract, vec![val(1), coord(1)])]),
    );
    prove(&context, &statement, ProductIntegralTheorem::Fubini);
}

#[test]
fn a_certified_bounded_density_preserves_joint_affine_null_sets() {
    let context = Context::default();
    let name: Arc<str> = "custom_density".into();
    let statement = claim(
        MeasureExpr::Product(vec![
            MeasureExpr::Declared(Arc::clone(&name)),
            MeasureExpr::Lebesgue,
        ]),
        vec![axis(Some(0), Some(1)), axis(Some(0), Some(1))],
        op(
            Op::Divide,
            vec![
                val(1),
                op(
                    Op::Sqrt,
                    vec![op(
                        Op::Abs,
                        vec![op(Op::Subtract, vec![coord(0), coord(1)])],
                    )],
                ),
            ],
        ),
    );
    let scope = context.clone().assuming_predicate_from(
        premise(MeasureContract::LebesgueDominated { name, density: q(3) }),
        PremiseOrigin::Lexical(12),
    );
    let proof = prove(&scope, &statement, ProductIntegralTheorem::Fubini);
    assert!(
        proof
            .convergence_certificate()
            .unwrap()
            .requires_null_extension()
    );
    assert!(proof.quantitative_bound().unwrap().is_positive());
    assert!(!context.check_measure_integral(&statement, &proof));
}

#[test]
fn a_strict_region_guard_does_not_make_an_unbounded_integrand_uniformly_bounded() {
    let context = Context::default();
    let region = MeasureRegion::Comparison {
        left: val(0),
        relation: super::super::Relation::Lt,
        right: coord(0),
    };
    let measure = MeasureExpr::Restrict {
        base: Box::new(MeasureExpr::Product(vec![
            MeasureExpr::Lebesgue,
            MeasureExpr::Lebesgue,
        ])),
        region,
    };
    let statement = claim(
        measure,
        vec![axis(Some(0), Some(1)), axis(Some(0), Some(1))],
        op(Op::Divide, vec![val(1), coord(0)]),
    );
    assert!(matches!(
        context.decide_measure_integral_for(statement.clone(), ProductIntegralTheorem::Fubini),
        MeasureIntegralDecision::Unknown(MeasureIntegralUnknown::Integrability)
    ));
    prove(&context, &statement, ProductIntegralTheorem::Tonelli);
}

#[test]
fn a_joint_nonflat_density_and_a_triangle_use_the_same_two_transverse_charts() {
    let context = Context::default();
    let density = op(
        Op::Exp,
        vec![op(
            Op::Negate,
            vec![op(
                Op::Add,
                vec![
                    op(Op::IntegerPower(2), vec![coord(0)]),
                    op(Op::IntegerPower(2), vec![coord(1)]),
                ],
            )],
        )],
    );
    let measure = MeasureExpr::Restrict {
        base: Box::new(MeasureExpr::Weighted {
            base: Box::new(MeasureExpr::Product(vec![MeasureExpr::Lebesgue; 2])),
            density,
        }),
        region: MeasureRegion::Comparison {
            left: coord(0),
            relation: super::super::Relation::Le,
            right: coord(1),
        },
    };
    let integrand = op(
        Op::Divide,
        vec![
            val(1),
            op(
                Op::Sqrt,
                vec![op(
                    Op::Abs,
                    vec![op(
                        Op::Multiply,
                        vec![
                            op(Op::Subtract, vec![coord(0), coord(1)]),
                            op(Op::Add, vec![coord(0), coord(1)]),
                        ],
                    )],
                )],
            ),
        ],
    );
    let source = claim(measure, vec![axis(Some(-1), Some(1)); 2], integrand);
    assert!(source.ambient_product_and_indicator().is_none());
    let lowered = source.ambient_integral().unwrap();
    assert_eq!(lowered.factors, vec![MeasureExpr::Lebesgue; 2]);
    assert!(
        matches!(lowered.integrand.as_ref(), AnalyticExpr::Primitive(Op::Multiply, factors) if factors.len() == 2)
    );
    let proof = prove(&context, &source, ProductIntegralTheorem::Fubini);
    let convergence = proof.convergence_certificate().unwrap();
    assert_eq!(convergence.joint_transverse_rank(), Some(2));
    assert!(convergence.requires_null_extension());
    assert!(proof.quantitative_bound().unwrap().is_positive());
}

#[test]
fn a_nonnegative_density_on_a_product_leaf_is_rebased_before_tonelli() {
    let context = Context::default();
    let density = op(
        Op::Exp,
        vec![op(
            Op::Negate,
            vec![op(Op::IntegerPower(2), vec![coord(0)])],
        )],
    );
    let statement = claim(
        MeasureExpr::Product(vec![
            MeasureExpr::CountingIntegers,
            MeasureExpr::Weighted {
                base: Box::new(MeasureExpr::Lebesgue),
                density,
            },
        ]),
        vec![axis(Some(0), Some(3)), axis(None, None)],
        val(1),
    );
    let lowered = statement.ambient_integral().unwrap();
    let rebased = op(
        Op::Exp,
        vec![op(
            Op::Negate,
            vec![op(Op::IntegerPower(2), vec![coord(1)])],
        )],
    );
    assert_eq!(lowered.integrand, op(Op::Multiply, vec![val(1), rebased]));
    prove(&context, &statement, ProductIntegralTheorem::Tonelli);
}

#[test]
fn a_density_must_be_nonnegative_and_defined_on_the_ambient_space() {
    let context = Context::default();
    for density in [val(-1), coord(0), op(Op::Divide, vec![val(1), coord(0)])] {
        let statement = claim(
            MeasureExpr::Restrict {
                base: Box::new(MeasureExpr::Weighted {
                    base: Box::new(MeasureExpr::Lebesgue),
                    density,
                }),
                region: MeasureRegion::Comparison {
                    left: val(0),
                    relation: super::super::Relation::Lt,
                    right: coord(0),
                },
            },
            vec![axis(Some(-1), Some(1))],
            val(1),
        );
        for theorem in [
            ProductIntegralTheorem::Fubini,
            ProductIntegralTheorem::Tonelli,
        ] {
            assert!(matches!(
                context.decide_measure_integral_for(statement.clone(), theorem),
                MeasureIntegralDecision::Unknown(MeasureIntegralUnknown::Integrability)
            ));
        }
    }
}

#[test]
fn a_density_can_make_a_signed_noncompact_claim_absolutely_integrable() {
    let context = Context::default();
    let density = op(
        Op::Exp,
        vec![op(
            Op::Negate,
            vec![op(Op::IntegerPower(2), vec![coord(0)])],
        )],
    );
    let weighted = claim(
        MeasureExpr::Weighted {
            base: Box::new(MeasureExpr::Lebesgue),
            density,
        },
        vec![axis(None, None)],
        coord(0),
    );
    let proof = prove(&context, &weighted, ProductIntegralTheorem::Fubini);
    assert!(proof.quantitative_bound().unwrap().is_positive());
    let mut unweighted = weighted;
    unweighted.measure = MeasureExpr::Lebesgue;
    assert!(!context.check_measure_integral(&unweighted, &proof));
    assert!(matches!(
        context.decide_measure_integral_for(unweighted, ProductIntegralTheorem::Fubini),
        MeasureIntegralDecision::Unknown(MeasureIntegralUnknown::Integrability)
    ));
}

#[test]
fn a_curved_region_can_exclude_a_tangent_obstruction_at_positive_distance() {
    let context = Context::default();
    let x2 = op(Op::IntegerPower(2), vec![coord(0)]);
    let tangent = op(Op::Subtract, vec![coord(1), Arc::clone(&x2)]);
    let product = op(Op::Abs, vec![op(Op::Multiply, vec![coord(1), tangent])]);
    let pole = op(
        Op::Divide,
        vec![
            val(1),
            op(
                Op::Multiply,
                vec![
                    op(Op::Sqrt, vec![Arc::clone(&product)]),
                    op(Op::Cbrt, vec![product]),
                ],
            ),
        ],
    );
    let difference = op(Op::Subtract, vec![coord(0), coord(1)]);
    let density = op(
        Op::Exp,
        vec![op(
            Op::Negate,
            vec![op(Op::IntegerPower(2), vec![difference])],
        )],
    );
    let weighted = MeasureExpr::Weighted {
        base: Box::new(MeasureExpr::Product(vec![MeasureExpr::Lebesgue; 2])),
        density,
    };
    let ambient = vec![axis(Some(-1), Some(1)); 2];
    let unrestricted = claim(weighted.clone(), ambient.clone(), Arc::clone(&pole));
    assert!(matches!(
        context.decide_measure_integral_for(unrestricted.clone(), ProductIntegralTheorem::Fubini),
        MeasureIntegralDecision::Unknown(_)
    ));
    let radius_squared = op(Op::Add, vec![x2, op(Op::IntegerPower(2), vec![coord(1)])]);
    let curved = MeasureRegion::Not(Box::new(MeasureRegion::Comparison {
        left: radius_squared,
        relation: super::super::Relation::Le,
        right: Arc::new(AnalyticExpr::Rational(q(16).recip())),
    }));
    let restricted = claim(
        MeasureExpr::Restrict {
            base: Box::new(weighted),
            region: curved,
        },
        ambient,
        pole,
    );
    let proof = prove(&context, &restricted, ProductIntegralTheorem::Fubini);
    assert!(proof.convergence_certificate().is_none());
    assert_ne!(proof.polynomial_charts(), Vec::<&PolynomialChart>::new());
    assert!(proof.quantitative_bound().unwrap().is_positive());
    assert!(
        proof.joint_null_tube_bound(&q(10_000).recip()).unwrap()
            < proof.joint_null_tube_bound(&q(100).recip()).unwrap()
    );
    assert!(!context.check_measure_integral(&unrestricted, &proof));
    assert!(
        context
            .check_measure_integral_with_support(&restricted, &proof)
            .unwrap()
            .is_empty()
    );
}
