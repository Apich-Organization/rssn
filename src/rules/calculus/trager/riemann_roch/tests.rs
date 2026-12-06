use std::sync::Arc;
use std::sync::atomic::AtomicBool;

use crate::rules::poly::univariate::QPoly;

use super::*;

fn polynomial(coefficients: &[i64]) -> QPoly {
    coefficients
        .iter()
        .map(|&coefficient| Q::from_integer(coefficient.into()))
        .collect()
}

fn uniform(order: i64) -> FiberOrders {
    FiberOrders::Uniform(order.into())
}

fn split(
    root: &[i64],
    positive: i64,
    negative: i64,
) -> FiberOrders {
    FiberOrders::Split {
        root: polynomial(root),
        positive: positive.into(),
        negative: negative.into(),
    }
}

fn finite(
    p: &[i64],
    orders: FiberOrders,
) -> FiniteFiber {
    FiniteFiber {
        polynomial: polynomial(p),
        orders,
    }
}

fn equivalent_argument(
    h: &[Q],
    actual: &Element,
    expected: &[Frac],
) {
    let field = Extension::new(vec![rational::neg(h), Vec::new(), polynomial(&[1])]).unwrap();
    let expected = field.element(expected.to_vec()).unwrap();
    let quotient = field
        .mul(actual, &field.inverse(&expected).unwrap())
        .unwrap();
    assert!(!quotient.is_zero());
    assert!(field.derivative(&quotient).unwrap().is_zero());
}

#[test]
fn elliptic_third_multiple_constructs_logand_and_first_multiple_has_zero_space() {
    let h = polynomial(&[1, 0, 0, 1]);
    let divisor = Divisor {
        finite: vec![finite(&[0, 1], split(&[1], 1, -1))],
        infinity: uniform(0),
    };
    let one = BigUint::one();
    let three = BigUint::from(3u8);
    let negative = principal_function(&h, &divisor, &one, Budget::default()).unwrap();
    assert!(matches!(negative, Principal::Empty(_)));
    assert_eq!(
        negative.check(&h, &divisor, &one, Budget::default()),
        Ok(true)
    );
    assert_eq!(
        negative.check(&h, &divisor, &three, Budget::default()),
        Ok(false)
    );
    let positive = principal_function(&h, &divisor, &three, Budget::default()).unwrap();
    let Principal::Found(ref logand) = positive else {
        panic!("expected a logand");
    };
    let x3 = polynomial(&[0, 0, 0, 1]);
    equivalent_argument(
        &h,
        logand.argument(),
        &[
            Frac::new(&polynomial(&[2, 0, 0, 1]), &x3).unwrap(),
            Frac::new(&polynomial(&[-2]), &x3).unwrap(),
        ],
    );
    assert_eq!(
        positive.check(&h, &divisor, &three, Budget::default()),
        Ok(true)
    );
    assert_eq!(
        positive.check(&h, &divisor, &one, Budget::default()),
        Ok(false)
    );
}

#[test]
fn split_closed_place_is_chosen_by_exact_residue_root_without_numeric_embeddings() {
    // h = 1 + x³(x²+1), div(y-1) = 3P_(0,+) + P_(x²+1,+) - 5P_infty.
    let h = polynomial(&[1, 0, 0, 1, 0, 1]);
    let divisor = Divisor {
        finite: vec![
            finite(&[0, 1], split(&[1], 3, 0)),
            finite(&[1, 0, 1], split(&[1], 1, 0)),
        ],
        infinity: uniform(-5),
    };
    let decision = principal_function(&h, &divisor, &BigUint::one(), Budget::default()).unwrap();
    let Principal::Found(ref logand) = decision else {
        panic!("expected y-1");
    };
    equivalent_argument(
        &h,
        logand.argument(),
        &[
            Frac::polynomial(&polynomial(&[-1])),
            Frac::polynomial(&polynomial(&[1])),
        ],
    );
    assert_eq!(
        decision.check(&h, &divisor, &BigUint::one(), Budget::default()),
        Ok(true)
    );
}

#[test]
fn ramified_closed_place_uses_parity_and_odd_infinity() {
    // h=(x²+1)(x³+1), div(x²+1)=2P_(x²+1)-4P_infty.
    let h = polynomial(&[1, 0, 1, 1, 0, 1]);
    let divisor = Divisor {
        finite: vec![finite(&[1, 0, 1], uniform(1))],
        infinity: uniform(-2),
    };
    let one = BigUint::one();
    let two = BigUint::from(2u8);
    let decision = principal_function(&h, &divisor, &two, Budget::default()).unwrap();
    let Principal::Found(ref logand) = decision else {
        panic!("expected x²+1");
    };
    equivalent_argument(
        &h,
        logand.argument(),
        &[Frac::polynomial(&polynomial(&[1, 0, 1])), Frac::zero()],
    );
    assert!(matches!(
        principal_function(&h, &divisor, &one, Budget::default()),
        Ok(Principal::Empty(_))
    ));
}

#[test]
fn split_infinity_preserves_two_independent_ramification_free_branches() {
    // h=x⁴+1. y+x² vanishes twice at w=-1 and has a pole of order 2 at w=1.
    let h = polynomial(&[1, 0, 0, 0, 1]);
    let divisor = Divisor {
        finite: vec![],
        infinity: split(&[1], -1, 1),
    };
    let two = BigUint::from(2u8);
    let decision = principal_function(&h, &divisor, &two, Budget::default()).unwrap();
    let Principal::Found(ref logand) = decision else {
        panic!("expected y+x²");
    };
    equivalent_argument(
        &h,
        logand.argument(),
        &[
            Frac::polynomial(&polynomial(&[0, 0, 1])),
            Frac::polynomial(&polynomial(&[1])),
        ],
    );
    assert!(matches!(
        principal_function(&h, &divisor, &BigUint::one(), Budget::default()),
        Ok(Principal::Empty(_))
    ));
}

#[test]
fn inert_infinity_and_uniform_finite_fiber_preserve_closed_point_degrees() {
    let h = polynomial(&[1, 0, 0, 0, 2]);
    let divisor = Divisor {
        finite: vec![finite(&[0, 1], uniform(1))],
        infinity: uniform(-1),
    };
    let decision = principal_function(&h, &divisor, &BigUint::one(), Budget::default()).unwrap();
    let Principal::Found(ref logand) = decision else {
        panic!("expected x");
    };
    equivalent_argument(
        &h,
        logand.argument(),
        &[Frac::polynomial(&polynomial(&[0, 1])), Frac::zero()],
    );
}

#[test]
fn checks_zero_space_prime_and_resource_bound_without_making_obstruction_claims() {
    let h = polynomial(&[1, 0, 0, 0, 1]);
    let divisor = Divisor {
        finite: vec![],
        infinity: split(&[1], -1, 1),
    };
    let one = BigUint::one();
    let mut decision = principal_function(&h, &divisor, &one, Budget::default()).unwrap();
    let Principal::Empty(ref mut proof) = decision else {
        panic!("expected a zero space");
    };
    assert!(proof.witness_prime.is_some());
    proof.witness_prime = Some(8);
    assert_eq!(
        decision.check(&h, &divisor, &one, Budget::default()),
        Ok(false)
    );
    let Principal::Empty(ref mut proof) = decision else {
        panic!("expected a zero space");
    };
    proof.witness_prime = None;
    assert_eq!(
        decision.check(&h, &divisor, &one, Budget::default()),
        Ok(true)
    );
    let too_large = &BigUint::one() << 100usize;
    assert_eq!(
        principal_function(&h, &divisor, &too_large, Budget::default()),
        Err(Stop::Budget)
    );
    let small = Budget {
        columns: 0,
        entries: 0,
    };
    assert_eq!(
        principal_function(&h, &divisor, &one, small),
        Err(Stop::Budget)
    );
    let _guard = crate::cancellation::install(Arc::new(AtomicBool::new(true)));
    assert_eq!(
        principal_function(&h, &divisor, &one, Budget::default()),
        Err(Stop::Cancelled)
    );
}

#[test]
fn rejects_unsupported_fibers_and_nonzero_degrees() {
    let h = polynomial(&[1, 0, 0, 1]);
    let one = BigUint::one();
    let wrong_degree = Divisor {
        finite: vec![],
        infinity: uniform(-1),
    };
    assert_eq!(
        principal_function(&h, &wrong_degree, &one, Budget::default()),
        Err(Stop::NonzeroDegree)
    );
    let inaccurate = Divisor {
        finite: vec![finite(&[0, 1], split(&[2], 1, -1))],
        infinity: uniform(0),
    };
    assert_eq!(
        principal_function(&h, &inaccurate, &one, Budget::default()),
        Err(Stop::Unsupported)
    );
    let root = finite(&[0, 1], split(&[1], 1, -1));
    let duplicate = Divisor {
        finite: vec![root.clone(), root],
        infinity: uniform(0),
    };
    assert_eq!(
        principal_function(&h, &duplicate, &one, Budget::default()),
        Err(Stop::Unsupported)
    );
    let reducible = Divisor {
        finite: vec![finite(&[0, -1, 1], uniform(0))],
        infinity: uniform(0),
    };
    assert_eq!(
        principal_function(&h, &reducible, &one, Budget::default()),
        Err(Stop::Unsupported)
    );
}

#[test]
fn principal_zero_divisor_can_return_one() {
    let h = polynomial(&[1, 0, 0, 0, 1]);
    let divisor = Divisor {
        finite: vec![],
        infinity: uniform(0),
    };
    let decision = principal_function(&h, &divisor, &BigUint::one(), Budget::default()).unwrap();
    let Principal::Found(ref logand) = decision else {
        panic!("expected a constant");
    };
    equivalent_argument(
        &h,
        logand.argument(),
        &[Frac::polynomial(&polynomial(&[1])), Frac::zero()],
    );
}

#[test]
fn lifts_nonconstant_closed_residue_roots_at_higher_multiplicity() {
    // h = x²+(x²+1)(x³+1). The branch of y-x is selected by beta=x in
    // two different degree-two residue fields. The third multiple exercises
    // its normalized lift modulo the cube of each irreducible polynomial.
    let h = polynomial(&[1, 0, 2, 1, 0, 1]);
    let divisor = Divisor {
        finite: vec![
            finite(&[1, 0, 1], split(&[0, 1], 1, 0)),
            finite(&[1, 1], split(&[-1], 1, 0)),
            finite(&[1, -1, 1], split(&[0, 1], 1, 0)),
        ],
        infinity: uniform(-5),
    };
    let three = BigUint::from(3u8);
    let decision = principal_function(&h, &divisor, &three, Budget::default()).unwrap();
    let Principal::Found(ref logand) = decision else {
        panic!("expected a cube of y-x");
    };
    let field = Extension::new(vec![rational::neg(&h), Vec::new(), polynomial(&[1])]).unwrap();
    let base = field
        .element(vec![
            Frac::polynomial(&polynomial(&[0, -1])),
            Frac::polynomial(&polynomial(&[1])),
        ])
        .unwrap();
    let expected = field.pow(&base, 3).unwrap();
    equivalent_argument(&h, logand.argument(), expected.coefficients());
}
