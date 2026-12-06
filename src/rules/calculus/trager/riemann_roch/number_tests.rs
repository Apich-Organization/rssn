use super::*;

fn integer(value: i32) -> Q {
    Q::from_integer(value.into())
}

fn poly(
    field: &NumberField,
    values: &[i32],
) -> Vec<Number> {
    values
        .iter()
        .map(|&value| field.embed(integer(value)))
        .collect()
}

fn quadratic() -> (NumberField, Number) {
    let field = NumberField::new(vec![(-2).into(), 0.into(), 1.into()]).unwrap();
    let theta = field.constant(&[Q::zero(), Q::one()]).unwrap();
    (field, theta)
}

fn split(
    root: Vec<Number>,
    positive: i32,
    negative: i32,
) -> FiberOrders<Number> {
    FiberOrders::Split {
        root,
        positive: positive.into(),
        negative: negative.into(),
    }
}

fn assert_same_function_up_to_constant(
    field: &NumberField,
    actual: &NumberFieldArgument,
    reference: &[Vec<Number>; 2],
    denominator: &[Number],
) {
    let poly = Polynomials(field);
    let left = actual
        .numerator
        .each_ref()
        .map(|p| poly.mul(p, denominator));
    let right = reference
        .each_ref()
        .map(|p| poly.mul(p, &actual.denominator));
    let (a_pivot, b_pivot) = left
        .iter()
        .zip(&right)
        .flat_map(|(a, b)| a.iter().zip(b))
        .find(|(a, b)| !field.is_zero(a) && !field.is_zero(b))
        .unwrap();
    let scale = field.mul(a_pivot, &field.inverse(b_pivot).unwrap());
    assert!(!field.is_zero(&scale));
    for (a, b) in left.iter().zip(&right) {
        let scaled: Vec<_> = b.iter().map(|c| field.mul(c, &scale)).collect();
        assert_eq!(*a, scaled);
    }
}

#[test]
fn a_finite_torsion_divisor_defined_only_over_the_number_field() {
    let (field, theta) = quadratic();
    let h = poly(&field, &[2, 0, 0, 1]);
    let divisor = Divisor {
        finite: vec![FiniteFiber {
            polynomial: poly(&field, &[0, 1]),
            orders: split(vec![theta.clone()], 1, -1),
        }],
        infinity: FiberOrders::Uniform(0.into()),
    };
    let one = BigUint::one();
    let three = BigUint::from(3u8);
    let zero =
        number_field_principal_function(&field, &h, &divisor, &one, Budget::default()).unwrap();
    assert!(matches!(
        zero,
        Principal::Empty(ZeroSpace {
            witness_prime: None,
            ..
        })
    ));
    assert_eq!(
        zero.check(&field, &h, &divisor, &one, Budget::default()),
        Ok(true)
    );
    assert_eq!(
        zero.check(&field, &h, &divisor, &three, Budget::default()),
        Ok(false)
    );
    let decision =
        number_field_principal_function(&field, &h, &divisor, &three, Budget::default()).unwrap();
    let Principal::Found(ref found) = decision else {
        panic!("expected a logarithm argument");
    };
    assert_same_function_up_to_constant(
        &field,
        found.argument(),
        &[
            poly(&field, &[4, 0, 0, 1]),
            vec![field.mul(&theta, &field.embed(integer(-2)))],
        ],
        &poly(&field, &[0, 0, 0, 1]),
    );
    assert_eq!(
        decision.check(&field, &h, &divisor, &three, Budget::default()),
        Ok(true)
    );
}

#[test]
fn infinity_splits_only_over_the_number_field() {
    let (field, theta) = quadratic();
    let h = poly(&field, &[1, 0, 0, 0, 2]);
    let divisor = Divisor {
        finite: vec![],
        infinity: split(vec![theta.clone()], -1, 1),
    };
    let two = BigUint::from(2u8);
    let decision =
        number_field_principal_function(&field, &h, &divisor, &two, Budget::default()).unwrap();
    let Principal::Found(ref found) = decision else {
        panic!("expected y+theta*x²");
    };
    assert_same_function_up_to_constant(
        &field,
        found.argument(),
        &[
            vec![field.embed(Q::zero()), field.embed(Q::zero()), theta],
            poly(&field, &[1]),
        ],
        &poly(&field, &[1]),
    );
    assert_eq!(
        decision.check(&field, &h, &divisor, &two, Budget::default()),
        Ok(true)
    );
    assert!(matches!(
        number_field_principal_function(&field, &h, &divisor, &BigUint::one(), Budget::default()),
        Ok(Principal::Empty(_))
    ));
}

#[test]
fn groups_disjoint_normal_fibers_with_independent_split_root_signs() {
    let (field, theta) = quadratic();
    // h = r² + x(x-1)(x+1)³, r = theta*(1-2x).
    let h = poly(&field, &[2, -9, 6, 0, 2, 1]);
    let r = vec![theta.clone(), field.mul(&theta, &field.embed(integer(-2)))];
    let divisor = Divisor {
        finite: vec![
            FiniteFiber {
                polynomial: poly(&field, &[0, -1, 1]),
                orders: split(r.clone(), 1, 0),
            },
            FiniteFiber {
                polynomial: poly(&field, &[1, 1]),
                orders: split(vec![field.mul(&theta, &field.embed(integer(3)))], 3, 0),
            },
        ],
        infinity: FiberOrders::Uniform((-5).into()),
    };
    let m = BigUint::one();
    let decision =
        number_field_principal_function(&field, &h, &divisor, &m, Budget::default()).unwrap();
    let Principal::Found(ref found) = decision else {
        panic!("expected y-r");
    };
    assert_same_function_up_to_constant(
        &field,
        found.argument(),
        &[Polynomials(&field).neg(&r), poly(&field, &[1])],
        &poly(&field, &[1]),
    );
    assert_eq!(
        decision.check(&field, &h, &divisor, &m, Budget::default()),
        Ok(true)
    );
}

#[test]
fn splits_mixed_ramification_in_a_uniform_block() {
    let (field, _) = quadratic();
    let h = poly(&field, &[0, 1, 0, 0, 0, 1]); // x(1+x^4)
    let divisor = Divisor {
        finite: vec![FiniteFiber {
            polynomial: poly(&field, &[0, -1, 1]),
            orders: FiberOrders::Uniform(1.into()),
        }],
        infinity: FiberOrders::Uniform((-3).into()),
    };
    let m = BigUint::from(2u8);
    let decision =
        number_field_principal_function(&field, &h, &divisor, &m, Budget::default()).unwrap();
    let Principal::Found(ref found) = decision else {
        panic!("expected x*(x-1)^2");
    };
    assert_same_function_up_to_constant(
        &field,
        found.argument(),
        &[poly(&field, &[0, 1, -2, 1]), Vec::new()],
        &poly(&field, &[1]),
    );
    assert_eq!(
        decision.check(&field, &h, &divisor, &m, Budget::default()),
        Ok(true)
    );
    assert!(matches!(
        number_field_principal_function(&field, &h, &divisor, &BigUint::one(), Budget::default()),
        Ok(Principal::Empty(_))
    ));
}

#[test]
fn genuinely_number_field_coefficients_and_nonrational_base_place() {
    let (field, theta) = quadratic();
    let zero = field.embed(Q::zero());
    let one = field.embed(Q::one());
    let minus_theta = field.sub(&zero, &theta);
    // h=1+x^4(x-theta), div(y-1)=4*(0,+1)+(theta,+1)-5*infinity.
    let h = vec![
        one.clone(),
        zero.clone(),
        zero.clone(),
        zero,
        minus_theta.clone(),
        one.clone(),
    ];
    let divisor = Divisor {
        finite: vec![
            FiniteFiber {
                polynomial: poly(&field, &[0, 1]),
                orders: split(vec![one.clone()], 4, 0),
            },
            FiniteFiber {
                polynomial: vec![minus_theta, one.clone()],
                orders: split(vec![one], 1, 0),
            },
        ],
        infinity: FiberOrders::Uniform((-5).into()),
    };
    let m = BigUint::one();
    let decision =
        number_field_principal_function(&field, &h, &divisor, &m, Budget::default()).unwrap();
    let Principal::Found(ref found) = decision else {
        panic!("expected y-1");
    };
    assert_same_function_up_to_constant(
        &field,
        found.argument(),
        &[poly(&field, &[-1]), poly(&field, &[1])],
        &poly(&field, &[1]),
    );
    assert_eq!(
        decision.check(&field, &h, &divisor, &m, Budget::default()),
        Ok(true)
    );
}

#[test]
fn validates_biquadratic_constants_without_requiring_an_irreducible_prime_image() {
    let generator = vec![1.into(), 0.into(), (-10).into(), 0.into(), 1.into()];
    let field = NumberField::new(generator).unwrap();
    // For theta=sqrt(2)+sqrt(3), alpha=(theta^3-9theta)/2 is sqrt(2).
    let alpha = field
        .constant(&[
            Q::zero(),
            Q::new((-9).into(), 2.into()),
            Q::zero(),
            Q::new(1.into(), 2.into()),
        ])
        .unwrap();
    assert_eq!(field.mul(&alpha, &alpha).coordinates(), &[integer(2)]);
    let h = poly(&field, &[2, 0, 0, 1]);
    let divisor = Divisor {
        finite: vec![FiniteFiber {
            polynomial: poly(&field, &[0, 1]),
            orders: split(vec![alpha], 1, -1),
        }],
        infinity: FiberOrders::Uniform(0.into()),
    };
    let m = BigUint::from(3u8);
    let decision =
        number_field_principal_function(&field, &h, &divisor, &m, Budget::default()).unwrap();
    assert!(matches!(decision, Principal::Found(_)));
    assert_eq!(
        decision.check(&field, &h, &divisor, &m, Budget::default()),
        Ok(true)
    );
}

#[test]
fn rejects_overlapping_support_and_a_nonunit_split_root() {
    let (field, _) = quadratic();
    let h = poly(&field, &[0, 1, 0, 0, 0, 1]);
    let mixed = FiniteFiber {
        polynomial: poly(&field, &[0, -1, 1]),
        orders: FiberOrders::Uniform(1.into()),
    };
    let overlapping = Divisor {
        finite: vec![
            mixed,
            FiniteFiber {
                polynomial: poly(&field, &[-1, 1]),
                orders: FiberOrders::Uniform(1.into()),
            },
        ],
        infinity: FiberOrders::Uniform((-5).into()),
    };
    assert_eq!(
        number_field_principal_function(
            &field,
            &h,
            &overlapping,
            &BigUint::one(),
            Budget::default()
        ),
        Err(Stop::Unsupported)
    );
    let grouped = Divisor {
        finite: vec![FiniteFiber {
            polynomial: poly(&field, &[0, -1, 1]),
            orders: split(poly(&field, &[0, 1]), 1, -1),
        }],
        infinity: FiberOrders::Uniform(0.into()),
    };
    assert_eq!(
        number_field_principal_function(&field, &h, &grouped, &BigUint::one(), Budget::default()),
        Err(Stop::Unsupported)
    );
    assert_eq!(
        NumberField::new(vec![(-1).into(), 0.into(), 1.into()]),
        Err(Stop::Unsupported)
    );
}
