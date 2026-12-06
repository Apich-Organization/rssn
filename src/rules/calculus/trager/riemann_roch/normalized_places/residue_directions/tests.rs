use super::super::super::super::reduction::Budget;
use super::super::super::Frac;
use super::super::BasePlace;
use super::super::Principal;
use super::super::principal_function;
use super::*;

fn integer(value: i32) -> Q {
    Q::from_integer(value.into())
}

fn q(values: &[i32]) -> QPoly {
    values.iter().map(|&value| integer(value)).collect()
}

fn cubic() -> Curve {
    Curve::new(vec![q(&[1]), q(&[0, 1]), vec![], q(&[1])]).unwrap()
}

fn rational_field() -> NumberField {
    NumberField::new(vec![0.into(), 1.into()]).unwrap()
}

fn shared_field() -> (NumberField, Number, Number) {
    // theta=sqrt(2)+sqrt(3), with theta^-1=sqrt(3)-sqrt(2).
    let field =
        NumberField::new(vec![1.into(), 0.into(), (-10).into(), 0.into(), 1.into()]).unwrap();
    let a = field
        .constant(&[
            Q::zero(),
            Q::new((-9).into(), 2.into()),
            Q::zero(),
            Q::new(1.into(), 2.into()),
        ])
        .unwrap();
    let b = field
        .constant(&[
            Q::zero(),
            Q::new(11.into(), 2.into()),
            Q::zero(),
            Q::new((-1).into(), 2.into()),
        ])
        .unwrap();
    assert_eq!(field.mul(&a, &a), field.embed(integer(2)));
    assert_eq!(field.mul(&b, &b), field.embed(integer(3)));
    (field, a, b)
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

fn add(
    curve: &Curve,
    left: &Element,
    right: &Element,
) -> Element {
    curve.extension().add(left, right).unwrap()
}

fn basic_input(curve: &Curve) -> Element {
    add(
        curve,
        &scalar(curve, &[1], &[-2, 0, 1]),
        &scalar(curve, &[1], &[-3, 0, 1]),
    )
}

fn roots_table(
    field: &NumberField,
    a: &Number,
    b: &Number,
) -> RootTable {
    let zero = field.embed(Q::zero());
    let a_root = field.mul(a, &field.embed(Q::new(1.into(), 4.into())));
    let b_root = field.mul(b, &field.embed(Q::new(1.into(), 6.into())));
    BTreeMap::from([
        (
            vec![Q::new((-1).into(), 8.into()), Q::zero(), Q::one()],
            vec![a_root.clone(), field.sub(&zero, &a_root)],
        ),
        (
            vec![Q::new((-1).into(), 12.into()), Q::zero(), Q::one()],
            vec![b_root.clone(), field.sub(&zero, &b_root)],
        ),
    ])
}

#[test]
fn discovers_two_independent_residue_directions_in_one_common_field() {
    let curve = cubic();
    let (field, _, _) = shared_field();
    let input = basic_input(&curve);
    let budget = LocalBudget::default();
    let proof = project(&curve, &input, &field, Options::default(), budget).unwrap();
    assert_eq!(proof.field(), &field);
    assert_eq!(proof.directions().len(), 2);
    assert_eq!(proof.check(&curve, &input, &field, budget), Ok(true));
    for p in [q(&[-2, 0, 1]), q(&[-3, 0, 1])] {
        let factors: Vec<_> = proof
            .strata()
            .filter(|stratum| stratum.fiber.base() == &BasePlace::Finite(p.clone()))
            .collect();
        assert_eq!(
            factors
                .iter()
                .map(|stratum| stratum.group.degree())
                .sum::<usize>(),
            6
        );
        assert!(factors.iter().any(|stratum| stratum.group.degree() > 1));
        for stratum in factors {
            assert!(stratum.branch < stratum.fiber.branches().len());
            assert_eq!(stratum.group.factor().len(), stratum.group.degree() + 1);
        }
    }
    for index in 0..2 {
        assert_eq!(proof.descend_to_rational_curve(index), Ok(None));
    }
}

#[test]
fn accepts_a_changed_basis_and_reconstructs_fractional_weights() {
    let curve = cubic();
    let (field, a, b) = shared_field();
    let roots = roots_table(&field, &a, &b);
    let basis = vec![field.add(&a, &b), field.sub(&a, &b)];
    let input = basic_input(&curve);
    let budget = LocalBudget::default();
    let proof = project(
        &curve,
        &input,
        &field,
        Options {
            basis: Some(&basis),
            roots: Some(&roots),
        },
        budget,
    )
    .unwrap();
    for (basis_value, direction) in basis.iter().zip(proof.directions()) {
        assert_eq!(direction.basis_value(), basis_value);
        assert_eq!(direction.denominator(), &BigUint::from(24u8));
        assert!(direction.orders().iter().any(|w| w == &BigInt::from(3u8)));
        assert!(direction.orders().iter().any(|w| w == &BigInt::from(2u8)));
    }
    assert_eq!(proof.check(&curve, &input, &field, budget), Ok(true));
}

#[test]
fn descends_a_rational_direction_without_losing_the_independent_algebraic_ones() {
    let curve = cubic();
    let (field, a, b) = shared_field();
    let mut roots = roots_table(&field, &a, &b);
    for residue in [1, -1, -2] {
        roots.insert(q(&[-residue, 1]), vec![field.embed(integer(residue))]);
    }
    let basis = vec![field.embed(Q::one()), field.add(&a, &b), field.sub(&a, &b)];
    let rational = scalar(&curve, &[1], &[0, 1]);
    let input = add(&curve, &basic_input(&curve), &rational);
    let budget = LocalBudget::default();
    let proof = project(
        &curve,
        &input,
        &field,
        Options {
            basis: Some(&basis),
            roots: Some(&roots),
        },
        budget,
    )
    .unwrap();
    assert_eq!(proof.directions().len(), 3);
    assert_eq!(proof.descend_to_rational_curve(1), Ok(None));
    assert_eq!(proof.descend_to_rational_curve(2), Ok(None));
    let divisor = proof.descend_to_rational_curve(0).unwrap().unwrap();
    let divisor_proof =
        principal_function(&curve, &divisor, &BigUint::one(), Budget::default(), budget).unwrap();
    let Principal::Found(result) = divisor_proof else {
        panic!("expected a constant multiple of x");
    };
    let extension = curve.extension();
    let derivative = extension.derivative(result.argument()).unwrap();
    let logarithm_derivative = extension
        .mul(&derivative, &extension.inverse(result.argument()).unwrap())
        .unwrap();
    assert_eq!(logarithm_derivative, rational);
    assert_eq!(proof.check(&curve, &input, &field, budget), Ok(true));
}

#[test]
fn different_minimal_polynomials_can_still_generate_the_same_rational_span() {
    let curve = cubic();
    let (field, a, b) = shared_field();
    let mut roots = roots_table(&field, &a, &b);
    let plus = field.add(&a, &b);
    let minus = field.sub(&a, &b);
    let zero = field.embed(Q::zero());
    roots.insert(
        q(&[1, 0, -10, 0, 1]),
        vec![
            plus.clone(),
            minus.clone(),
            field.sub(&zero, &plus),
            field.sub(&zero, &minus),
        ],
    );
    // The residue at any root of p is x, since x*p' is 20x²-4 mod p.
    let summand = scalar(&curve, &[-4, 0, 20], &[1, 0, -10, 0, 1]);
    let input = add(&curve, &basic_input(&curve), &summand);
    let budget = LocalBudget::default();
    let proof = project(
        &curve,
        &input,
        &field,
        Options {
            basis: None,
            roots: Some(&roots),
        },
        budget,
    )
    .unwrap();
    assert_eq!(proof.directions().len(), 2);
    assert_eq!(proof.check(&curve, &input, &field, budget), Ok(true));
    assert!(
        proof
            .points
            .iter()
            .any(|point| point.minimal == q(&[1, 0, -10, 0, 1]) && point.groups.len() == 4)
    );
}

#[test]
fn the_only_nonzero_residue_groups_can_be_irrational_points_at_infinity() {
    let curve = Curve::new(vec![q(&[-1, 0, 0, 0, -2]), vec![], q(&[1])]).unwrap();
    let field = NumberField::new(vec![(-2).into(), 0.into(), 1.into()]).unwrap();
    let extension = curve.extension();
    let x = scalar(&curve, &[0, 1], &[1]);
    let input = extension
        .mul(&x, &extension.inverse(&extension.generator()).unwrap())
        .unwrap();
    let budget = LocalBudget::default();
    let projected = project(&curve, &input, &field, Options::default(), budget).unwrap();
    let strata: Vec<_> = projected.strata().collect();
    assert_eq!(projected.directions().len(), 1);
    assert_eq!(strata.len(), 2);
    assert!(
        strata
            .iter()
            .all(|s| *s.fiber.base() == BasePlace::Infinity && s.group.degree() == 1)
    );
    assert_eq!(projected.descend_to_rational_curve(0), Ok(None));
    assert_eq!(projected.check(&curve, &input, &field, budget), Ok(true));
}

#[test]
fn rejects_missing_fields_bad_roots_bad_basis_and_incomplete_replay() {
    let curve = cubic();
    let (field, a, b) = shared_field();
    let too_small = NumberField::new(vec![(-2).into(), 0.into(), 1.into()]).unwrap();
    let input = basic_input(&curve);
    let budget = LocalBudget::default();
    assert!(matches!(
        project(&curve, &input, &too_small, Options::default(), budget),
        Err(Failure::MissingConstantExtension { .. })
    ));
    let empty = RootTable::new();
    assert!(matches!(
        project(
            &curve,
            &input,
            &field,
            Options {
                basis: None,
                roots: Some(&empty)
            },
            budget
        ),
        Err(Failure::IncompleteRootTable { .. })
    ));
    let roots = roots_table(&field, &a, &b);
    let mut invalid = roots.clone();
    for values in invalid.values_mut() {
        values[1] = values[0].clone();
    }
    assert!(matches!(
        project(
            &curve,
            &input,
            &field,
            Options {
                basis: None,
                roots: Some(&invalid)
            },
            budget
        ),
        Err(Failure::InvalidRootTable { .. })
    ));
    let dependent = vec![a.clone(), a];
    assert_eq!(
        project(
            &curve,
            &input,
            &field,
            Options {
                basis: Some(&dependent),
                roots: Some(&roots)
            },
            budget
        ),
        Err(Failure::InvalidBasis)
    );
    let proof = project(
        &curve,
        &input,
        &field,
        Options {
            basis: None,
            roots: Some(&roots),
        },
        budget,
    )
    .unwrap();
    let mut wrong_order = proof.clone();
    wrong_order.directions[0].orders[0] += 1;
    assert_eq!(wrong_order.check(&curve, &input, &field, budget), Ok(false));
    let mut missing_group = proof.clone();
    missing_group.points[0].groups.pop();
    assert_eq!(
        missing_group.check(&curve, &input, &field, budget),
        Ok(false)
    );
    let mut missing_fiber = proof;
    missing_fiber.fibers.pop();
    assert_eq!(
        missing_fiber.check(&curve, &input, &field, budget),
        Ok(false)
    );
}

#[test]
fn distinguishes_zero_residues_from_an_unreduced_higher_order_pole() {
    let curve = Curve::new(vec![q(&[-1, 0, 0, -1]), vec![], q(&[1])]).unwrap();
    let extension = curve.extension();
    let inverse_y = extension.inverse(&extension.generator()).unwrap();
    let field = rational_field();
    let budget = LocalBudget::default();
    let proof = project(&curve, &inverse_y, &field, Options::default(), budget).unwrap();
    assert!(proof.directions().is_empty());
    assert_eq!(proof.check(&curve, &inverse_y, &field, budget), Ok(true));
    let x = scalar(&curve, &[0, 1], &[1]);
    let higher = extension.mul(&x, &inverse_y).unwrap();
    assert_eq!(
        project(&curve, &higher, &field, Options::default(), budget),
        Err(Failure::HigherPoles)
    );
}

#[test]
fn univariate_closed_blocks_support_exact_direction_logarithm_arguments() {
    let curve = cubic();
    let (field, a, b) = shared_field();
    let roots = roots_table(&field, &a, &b);
    let basis = vec![field.add(&a, &b), field.sub(&a, &b)];
    let input = basic_input(&curve);
    let budget = LocalBudget::default();
    let projected = project(
        &curve,
        &input,
        &field,
        Options {
            basis: Some(&basis),
            roots: Some(&roots),
        },
        budget,
    )
    .unwrap();
    let x = scalar(&curve, &[0, 1], &[1]);
    let zero = field.embed(Q::zero());
    for (index, stratum) in projected.strata().enumerate() {
        let location = stratum
            .fiber
            .jet(&curve, stratum.branch, &x, 0, 1, budget)
            .unwrap();
        let x_at_point = stratum.restrict(&location.coefficients()[0]).unwrap();
        let (positive, strength, sign_second) = match stratum.fiber.base() {
            | BasePlace::Finite(p) if p == &q(&[-2, 0, 1]) => (&a, 3, 1),
            | BasePlace::Finite(p) if p == &q(&[-3, 0, 1]) => (&b, 2, -1),
            | _ => panic!("the two visible pole fibers are complete"),
        };
        let sign = if x_at_point == vec![positive.clone()] {
            1
        } else {
            assert_eq!(x_at_point, vec![field.sub(&zero, positive)]);
            -1
        };
        assert_eq!(
            projected.directions()[0].orders()[index],
            BigInt::from(sign * strength)
        );
        assert_eq!(
            projected.directions()[1].orders()[index],
            BigInt::from(sign * strength * sign_second)
        );
    }
    // These are the divisors of A³ B² and A³/B², where A=(x-a)/(x+a)
    // and B=(x-b)/(x+b). Their weighted dlogs restore the input.
    for (root, orders) in [(a, [3, 3]), (b, [2, -2])] {
        let weighted =
            orders
                .iter()
                .enumerate()
                .fold(field.embed(Q::zero()), |sum, (index, &order)| {
                    let coefficient = projected
                        .logarithm_coefficient(index, &BigUint::one())
                        .unwrap();
                    field.add(&sum, &field.mul(&coefficient, &field.embed(integer(order))))
                });
        // dlog((x-r)/(x+r)) = 2r/(x²-r²) dx.
        assert_eq!(
            field.mul(&weighted, &field.mul(&field.embed(integer(2)), &root)),
            field.embed(Q::one())
        );
    }
    assert_eq!(projected.check(&curve, &input, &field, budget), Ok(true));
}

#[test]
fn supports_the_full_four_dimensional_rational_span_of_a_biquadratic_field() {
    let curve = cubic();
    let (field, _, _) = shared_field();
    let input = add(
        &curve,
        &basic_input(&curve),
        &scalar(&curve, &[1], &[-6, 0, 1]),
    );
    let input = add(&curve, &input, &scalar(&curve, &[1], &[0, 1]));
    let budget = LocalBudget::default();
    let proof = project(&curve, &input, &field, Options::default(), budget).unwrap();
    assert_eq!(proof.directions().len(), 4);
    assert_eq!(proof.check(&curve, &input, &field, budget), Ok(true));
}

#[test]
fn exact_supplied_roots_bypass_the_automatic_discovery_budget_without_weakening_replay() {
    let curve = cubic();
    let (field, a, b) = shared_field();
    let input = basic_input(&curve);
    // The local fields have degree at most six. Discovering two roots over
    // this quartic common field uses an auxiliary algebra of dimension eight.
    let budget = LocalBudget {
        residue_degree: 6,
        ..LocalBudget::default()
    };
    assert_eq!(
        project(&curve, &input, &field, Options::default(), budget),
        Err(Failure::Stopped(Stop::Budget))
    );
    let roots = roots_table(&field, &a, &b);
    let proof = project(
        &curve,
        &input,
        &field,
        Options {
            basis: None,
            roots: Some(&roots),
        },
        budget,
    )
    .unwrap();
    assert_eq!(proof.directions().len(), 2);
    assert_eq!(proof.check(&curve, &input, &field, budget), Ok(true));
}
