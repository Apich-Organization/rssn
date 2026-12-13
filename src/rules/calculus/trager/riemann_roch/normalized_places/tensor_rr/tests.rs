use super::super::super::Frac;
use super::super::residue_directions::Options;
use super::super::residue_directions::project;
use super::*;

fn integer(value: i32) -> Q {
    Q::from_integer(value.into())
}

fn q(values: &[i32]) -> QPoly {
    values.iter().map(|&value| integer(value)).collect()
}

fn constant_field() -> (NumberField, Number) {
    let field = NumberField::new(vec![(-2).into(), 0.into(), 1.into()]).unwrap();
    let a = field.constant(&[Q::zero(), Q::one()]).unwrap();
    (field, a)
}

fn scalar(
    curve: &Curve,
    numerator: &[i32],
    denominator: &[i32],
) -> Element {
    curve
        .extension()
        .scalar(Frac::new(&q(numerator), &q(denominator)).unwrap())
}

#[test]
fn a_nonrational_direction_with_closed_finite_points_and_split_infinity_has_a_checked_logarithm() {
    // y²=2x⁴+1. For a²=2 and v=(x-2a)/(x+2a),
    // dlog((y+a*x²)*v²)/(2a)=x*dx/y+4*dx/(x²-8).
    let curve = Curve::new(vec![q(&[-1, 0, 0, 0, -2]), vec![], q(&[1])]).unwrap();
    let extension = curve.extension();
    let (field, a) = constant_field();
    let input = extension
        .add(
            &extension
                .mul(
                    &scalar(&curve, &[0, 1], &[1]),
                    &extension.inverse(&extension.generator()).unwrap(),
                )
                .unwrap(),
            &scalar(&curve, &[4], &[-8, 0, 1]),
        )
        .unwrap();
    let basis = [field.inverse(&a).unwrap()];
    let local = LocalBudget::default();
    let algebra = Budget::default();
    let projection = project(
        &curve,
        &input,
        &field,
        Options {
            basis: Some(&basis),
            roots: None,
        },
        local,
    )
    .unwrap();
    assert_eq!(projection.directions().len(), 1);
    assert!(
        projection
            .strata()
            .any(|s| s.group.degree() == 2 && matches!(s.fiber.base(), BasePlace::Finite(_)))
    );
    assert_eq!(
        projection
            .strata()
            .filter(|s| *s.fiber.base() == BasePlace::Infinity)
            .count(),
        2
    );
    assert!(projection.descend_to_rational_curve(0).unwrap().is_none());
    let multiple = BigUint::from(2u8);
    let result =
        principal_function(&curve, &input, &projection, 0, &multiple, algebra, local).unwrap();
    let Principal::Found(ref argument) = result else {
        panic!("expected a unit in the second multiple, got {result:?}");
    };
    assert_eq!(
        result.check(&curve, &input, &projection, 0, &multiple, (algebra, local)),
        Ok(true)
    );
    let weight = projection.logarithm_coefficient(0, &multiple).unwrap();
    let arithmetic = Arithmetic::new(&curve, &field, algebra.entries).unwrap();
    assert_ne!(argument.argument().numerator(), [] as [Vec<Number>; 0]);
    assert_ne!(argument.argument().denominator(), []);
    assert_eq!(
        arithmetic.verifies_logarithmic_derivative(&input, &[(weight, argument.argument())]),
        Ok(true)
    );
    let wrong = field.embed(Q::one());
    assert_eq!(
        arithmetic.verifies_logarithmic_derivative(&input, &[(wrong, argument.argument())]),
        Ok(false)
    );
    let one = BigUint::one();
    let empty = principal_function(&curve, &input, &projection, 0, &one, algebra, local).unwrap();
    assert!(matches!(empty, Principal::Empty(_)));
    assert_eq!(
        empty.check(&curve, &input, &projection, 0, &one, (algebra, local)),
        Ok(true)
    );
    assert_eq!(
        empty.check(&curve, &input, &projection, 0, &multiple, (algebra, local)),
        Ok(false)
    );
    let Principal::Empty(mut proof) = empty else {
        panic!("expected a rank witness");
    };
    proof.rows[0] = usize::MAX;
    assert_eq!(
        Principal::Empty(proof).check(&curve, &input, &projection, 0, &one, (algebra, local)),
        Ok(false)
    );
}

#[test]
fn solves_two_independent_residue_directions_in_the_same_exact_field() {
    let curve = Curve::new(vec![q(&[1]), q(&[0, 1]), vec![], q(&[1])]).unwrap();
    let extension = curve.extension();
    let field =
        NumberField::new(vec![1.into(), 0.into(), (-10).into(), 0.into(), 1.into()]).unwrap();
    let input = extension
        .add(
            &scalar(&curve, &[1], &[-2, 0, 1]),
            &scalar(&curve, &[1], &[-3, 0, 1]),
        )
        .unwrap();
    let algebra = Budget::default();
    let local = LocalBudget::default();
    let projection = project(&curve, &input, &field, Options::default(), local).unwrap();
    let multiple = BigUint::one();
    let prepared = Prepared::new(&curve, &input, &projection, local).unwrap();
    let mut arguments = Vec::new();
    for index in 0..projection.directions().len() {
        let answer = prepared.solve(index, &multiple, algebra).unwrap();
        assert_eq!(prepared.check(&answer, index, &multiple, algebra), Ok(true));
        let Principal::Found(logand) = answer else {
            panic!("expected every direction to be principal");
        };
        arguments.push(logand);
    }
    assert_eq!(arguments.len(), 2);
    let terms: Vec<_> = arguments
        .iter()
        .enumerate()
        .map(|(index, logand)| {
            (
                projection.logarithm_coefficient(index, &multiple).unwrap(),
                logand.argument(),
            )
        })
        .collect();
    let arithmetic = Arithmetic::new(&curve, &field, algebra.entries).unwrap();
    assert_eq!(
        arithmetic.verifies_logarithmic_derivative(&input, &terms),
        Ok(true)
    );
}

#[test]
fn finds_a_unit_when_each_initial_kernel_basis_vector_can_vanish_on_a_component() {
    // Over K the curve y²=2 is split. dlog(x) on one component and
    // dlog(1/x) on the other reconstruct y/x, after multiplying by a.
    let curve = Curve::new(vec![q(&[-2]), vec![], q(&[1])]).unwrap();
    let extension = curve.extension();
    let (field, a) = constant_field();
    let y = extension.generator();
    let input = extension.mul(&y, &scalar(&curve, &[1], &[0, 1])).unwrap();
    let local = LocalBudget::default();
    let algebra = Budget::default();
    let basis = [a.clone()];
    let projection = project(
        &curve,
        &input,
        &field,
        Options {
            basis: Some(&basis),
            roots: None,
        },
        local,
    )
    .unwrap();
    let arithmetic = Arithmetic::new(&curve, &field, algebra.entries).unwrap();
    let minus_a = field.sub(&field.embed(Q::zero()), &a);
    let zero_divisor = arithmetic
        .linear_combination(
            &[y, scalar(&curve, &[1], &[1])],
            &[field.embed(Q::one()), minus_a],
        )
        .unwrap();
    assert_eq!(arithmetic.is_unit(&zero_divisor), Ok(false));
    let multiple = BigUint::one();
    let result =
        principal_function(&curve, &input, &projection, 0, &multiple, algebra, local).unwrap();
    assert_eq!(
        result.check(&curve, &input, &projection, 0, &multiple, (algebra, local)),
        Ok(true)
    );
    let Principal::Found(argument) = result else {
        panic!("expected a simultaneous unit");
    };
    assert_eq!(arithmetic.is_unit(argument.argument()), Ok(true));
    assert_eq!(
        arithmetic.verifies_logarithmic_derivative(&input, &[(a, argument.argument())]),
        Ok(true)
    );
}

#[test]
fn a_positive_dimensional_space_with_no_unit_does_not_become_a_zero_space() {
    // y*(y²-x³-1). The simple rational summand contributes constants to
    // L(-D). The elliptic summand contributes no nonzero vector for D
    // but does for 3D, so the first multiple has no simultaneous unit.
    let curve = Curve::new(vec![vec![], q(&[-1, 0, 0, -1]), vec![], q(&[1])]).unwrap();
    let extension = curve.extension();
    let field = NumberField::new(vec![0.into(), 1.into()]).unwrap();
    let input = extension
        .mul(
            &extension.generator(),
            &scalar(&curve, &[1], &[0, 1, 0, 0, 1]),
        )
        .unwrap();
    let local = LocalBudget::default();
    let algebra = Budget::default();
    let projection = project(&curve, &input, &field, Options::default(), local).unwrap();
    assert_eq!(
        principal_function(
            &curve,
            &input,
            &projection,
            0,
            &BigUint::one(),
            algebra,
            local
        ),
        Err(Failure::NoUnit)
    );
    let multiple = BigUint::from(3u8);
    let result =
        principal_function(&curve, &input, &projection, 0, &multiple, algebra, local).unwrap();
    assert_eq!(
        result.check(&curve, &input, &projection, 0, &multiple, (algebra, local)),
        Ok(true)
    );
    let Principal::Found(logand) = result else {
        panic!("expected a simultaneous unit at the third multiple");
    };
    let weight = projection.logarithm_coefficient(0, &multiple).unwrap();
    let arithmetic = Arithmetic::new(&curve, &field, algebra.entries).unwrap();
    assert_eq!(
        arithmetic.verifies_logarithmic_derivative(&input, &[(weight, logand.argument())]),
        Ok(true)
    );
}

#[test]
fn rejects_mismatched_projection_and_reports_budget_exhaustion_as_open() {
    let curve = Curve::new(vec![q(&[1]), q(&[0, 1]), vec![], q(&[1])]).unwrap();
    let (field, _) = constant_field();
    let input = scalar(&curve, &[1], &[-2, 0, 1]);
    let projection = project(
        &curve,
        &input,
        &field,
        Options::default(),
        LocalBudget::default(),
    )
    .unwrap();
    let other = scalar(&curve, &[2], &[-2, 0, 1]);
    assert_eq!(
        principal_function(
            &curve,
            &other,
            &projection,
            0,
            &BigUint::one(),
            Budget::default(),
            LocalBudget::default()
        ),
        Err(Failure::InvalidProjection)
    );
    let low = Budget {
        columns: 1,
        entries: 100,
    };
    assert_eq!(
        principal_function(
            &curve,
            &input,
            &projection,
            0,
            &BigUint::one(),
            low,
            LocalBudget::default()
        ),
        Err(Failure::Stopped(Stop::Budget))
    );
}
