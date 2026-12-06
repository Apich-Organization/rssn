use std::sync::Arc;
use std::sync::atomic::AtomicBool;

use super::*;

fn budget() -> Budget {
    Budget::new(100_000)
}

fn rational(coefficients: &[i64]) -> HyperellipticModel {
    let h: Vec<_> = coefficients
        .iter()
        .map(|&value| BigRational::from_integer(value.into()))
        .collect();
    HyperellipticModel::rational(&h).unwrap()
}

fn q_sqrt_two() -> HyperellipticModel {
    let one = BigRational::one();
    let theta = vec![BigRational::zero(), one.clone()];
    HyperellipticModel::number_field(
        [-2, 0, 1].map(BigInt::from).to_vec(),
        vec![vec![one.clone()], theta, vec![], vec![], vec![], vec![one]],
        &mut budget(),
    )
    .unwrap()
}

#[test]
fn odd_genus_two_counts_weil_polynomial_and_order() {
    let model = rational(&[1, -1, 0, 0, 0, 1]);
    let prime = PrimePlace::rational(3);
    let proof = JacobianOrder::prove(&model, prime, &mut budget()).unwrap();
    assert_eq!(model.genus(), 2);
    // Independently enumerate affine pairs over F_3 and F_3[t]/(t²+1).
    assert_eq!(proof.counts(), &[7, 15]);
    assert_eq!(proof.numerator(), &[1, 3, 7, 9, 9].map(BigInt::from));
    assert_eq!(proof.order(), &BigUint::from(29u8));
    assert_eq!(proof.check(&model, &mut budget()), Ok(true));
}

#[test]
fn even_genus_three_infinity_splits_over_even_extensions() {
    let model = rational(&[1, 1, 0, 0, 0, 0, 0, 0, 2]);
    let proof = JacobianOrder::prove(&model, PrimePlace::rational(3), &mut budget()).unwrap();
    assert_eq!(model.genus(), 3);
    // Affine counts 4, 10, 19. The leading 2 is a square only over F_9.
    assert_eq!(proof.counts(), &[4, 12, 19]);
    assert_eq!(
        proof.numerator(),
        &[1, 0, 1, -3, 3, 0, 27].map(BigInt::from)
    );
    assert_eq!(proof.order(), &BigUint::from(29u8));
}

#[test]
fn number_field_inert_and_split_places_replay() {
    let model = q_sqrt_two();
    let inert = PrimePlace::number_field(3, vec![1, 0, 1]);
    let split = PrimePlace::number_field(7, vec![4, 1]);
    let over_nine = JacobianOrder::prove(&model, inert.clone(), &mut budget()).unwrap();
    assert_eq!(over_nine.counts(), &[10, 90]);
    assert_eq!(over_nine.numerator(), &[1, 0, 4, 0, 81].map(BigInt::from));
    assert_eq!(over_nine.order(), &BigUint::from(86u8));
    let over_seven = JacobianOrder::prove(&model, split.clone(), &mut budget()).unwrap();
    assert_eq!(over_seven.counts(), &[11, 55]);
    assert_eq!(over_seven.order(), &BigUint::from(81u8));
    let bound = TorsionBound::prove(&model, inert, split, &mut budget()).unwrap();
    // The bare gcd(86, 81) would give 1 and lose the 3-primary allowance.
    assert_eq!(bound.multiplier(), &BigUint::from(81u8));
    assert_eq!(bound.check(&model, &mut budget()), Ok(true));
}

#[test]
fn rational_pair_preserves_known_elliptic_torsion() {
    let model = rational(&[1, 0, 0, 1]);
    let first = PrimePlace::rational(5);
    let second = PrimePlace::rational(7);
    let forward =
        TorsionBound::prove(&model, first.clone(), second.clone(), &mut budget()).unwrap();
    let backward = TorsionBound::prove(&model, second, first, &mut budget()).unwrap();
    assert_eq!(forward.multiplier(), &BigUint::from(6u8));
    assert_eq!(forward.multiplier(), backward.multiplier());
}

#[test]
fn replay_rejects_tampered_counts_polynomial_and_multiple() {
    let model = rational(&[1, -1, 0, 0, 0, 1]);
    let mut bound = TorsionBound::prove(
        &model,
        PrimePlace::rational(3),
        PrimePlace::rational(5),
        &mut budget(),
    )
    .unwrap();
    assert_eq!(bound.multiplier(), &BigUint::one());
    assert_eq!(bound.check(&model, &mut budget()), Ok(true));
    let mut wrong_numerator = bound.first.clone();
    wrong_numerator.numerator[1] = BigInt::from(4);
    assert_eq!(wrong_numerator.check(&model, &mut budget()), Ok(false));
    let mut wrong_count = bound.first.clone();
    wrong_count.counts[0] = 8;
    assert_eq!(wrong_count.check(&model, &mut budget()), Ok(false));
    bound.multiplier = BigUint::from(29u8);
    assert_eq!(bound.check(&model, &mut budget()), Ok(false));
}

#[test]
fn rejects_odd_bad_reductions_composite_and_characteristic_two() {
    let collision = rational(&[1, 0, 0, 1]);
    let leading_lost = rational(&[1, 1, 0, 0, 5]);
    let denominator = HyperellipticModel::rational(&[
        BigRational::new(1.into(), 5.into()),
        BigRational::zero(),
        BigRational::zero(),
        BigRational::one(),
    ])
    .unwrap();
    for (model, p) in [
        (&collision, 3),
        (&collision, 2),
        (&collision, 9),
        (&leading_lost, 5),
        (&denominator, 5),
    ] {
        assert_eq!(
            JacobianOrder::prove(model, PrimePlace::rational(p), &mut budget()),
            Err(Error::NotGoodReduction)
        );
    }
}

#[test]
fn rejects_bad_number_field_places_and_same_characteristic() {
    let model = q_sqrt_two();
    let not_a_factor = PrimePlace::number_field(7, vec![1, 1]);
    let reducible = PrimePlace::number_field(7, vec![5, 0, 1]);
    assert_eq!(
        JacobianOrder::prove(&model, not_a_factor, &mut budget()),
        Err(Error::NotGoodReduction)
    );
    assert_eq!(
        JacobianOrder::prove(&model, reducible, &mut budget()),
        Err(Error::NotGoodReduction)
    );
    assert_eq!(
        TorsionBound::prove(
            &model,
            PrimePlace::number_field(7, vec![4, 1]),
            PrimePlace::number_field(7, vec![3, 1]),
            &mut budget(),
        ),
        Err(Error::SameCharacteristic)
    );
    let model = HyperellipticModel::number_field(
        [-1, 0, 1].map(BigInt::from).to_vec(),
        vec![vec![BigRational::one()]; 4],
        &mut budget(),
    );
    assert_eq!(model, Err(Error::UnsupportedModel));
}

#[test]
fn work_limit_and_cancellation_remain_distinct_from_rejection() {
    let model = rational(&[1, -1, 0, 0, 0, 1]);
    let p3 = PrimePlace::rational(3);
    assert_eq!(
        JacobianOrder::prove(&model, p3.clone(), &mut Budget::new(0)),
        Err(Error::Budget)
    );
    let proof = JacobianOrder::prove(&model, p3.clone(), &mut budget()).unwrap();
    assert_eq!(proof.check(&model, &mut Budget::new(0)), Err(Error::Budget));
    let _guard = crate::cancellation::install(Arc::new(AtomicBool::new(true)));
    assert_eq!(
        JacobianOrder::prove(&model, p3, &mut budget()),
        Err(Error::Cancelled)
    );
}

#[test]
fn cubic_covers_count_affine_and_residue_infinity_fibers() {
    let curve = KummerModel::over_rationals(
        &[1, 1, 1]
            .into_iter()
            .map(|n| BigRational::from_integer(n.into()))
            .collect::<Vec<_>>(),
        3,
    )
    .unwrap();
    let mut budget = Budget::new(4_096);
    assert_eq!(curve.genus(), 1);
    assert_eq!(
        JacobianOrder::prove(&curve, PrimePlace::rational(3), &mut budget),
        Err(Error::NotGoodReduction)
    );
    let order = JacobianOrder::prove(&curve, PrimePlace::rational(7), &mut budget).unwrap();
    assert_eq!(order.counts(), &[12]);
    let h = [2, 2, 0, 2]
        .into_iter()
        .map(|n| BigRational::from_integer(n.into()))
        .collect::<Vec<_>>();
    let cubic = KummerModel::over_rationals(&h, 3).unwrap();
    assert_eq!(
        JacobianOrder::prove(&cubic, PrimePlace::rational(7), &mut budget)
            .unwrap()
            .counts(),
        &[9]
    );
}

#[test]
fn normalized_repeated_fibers_are_counted_with_their_actual_inertia() {
    // H=(x²+1)²(x+2). The quadratic block has residual degree gcd(4,2).
    let h = [2, 1, 4, 2, 2, 1]
        .into_iter()
        .map(|n| BigRational::from_integer(n.into()))
        .collect::<Vec<_>>();
    let curve = KummerModel::over_rationals(&h, 4).unwrap();
    assert_eq!(curve.genus(), 2);
    let mut budget = Budget::new(4_096);
    let order = JacobianOrder::prove(&curve, PrimePlace::rational(3), &mut budget).unwrap();
    assert_eq!(order.counts(), &[4, 18]);
    assert_eq!(*order.order(), BigUint::from(14_u64));
    let fourth = [1, 4, 6, 4, 1]
        .into_iter()
        .map(|n| BigRational::from_integer(n.into()))
        .collect::<Vec<_>>();
    let raw = univariate::mul(&h, &fourth);
    assert_eq!(KummerModel::over_rationals(&raw, 4).unwrap(), curve);
}
