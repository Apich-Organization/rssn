use std::sync::Arc;
use std::sync::atomic::AtomicBool;

use super::super::super::Frac;
use super::super::BasePlace;
use super::*;

fn q(values: &[i32]) -> Vec<Q> {
    values.iter().map(|&x| Q::from_integer(x.into())).collect()
}

fn elliptic() -> Curve {
    Curve::new(vec![q(&[-1, 0, 0, -1]), vec![], q(&[1])]).unwrap()
}

fn cubic() -> Curve {
    Curve::new(vec![q(&[1]), q(&[0, 1]), vec![], q(&[1])]).unwrap()
}

fn rational(
    curve: &Curve,
    numerator: &[i32],
    denominator: &[i32],
) -> Element {
    curve
        .extension()
        .scalar(Frac::new(&q(numerator), &q(denominator)).unwrap())
}

#[test]
fn exact_primitive_in_a_nonbinomial_cubic_matches_finite_and_infinite_high_poles() {
    let curve = cubic();
    let extension = curve.extension();
    let numerator = extension
        .add(&extension.generator(), &rational(&curve, &[1], &[1]))
        .unwrap();
    let finite = extension
        .mul(&numerator, &rational(&curve, &[1], &[1, 1]))
        .unwrap();
    let expected = extension.add(&finite, &extension.generator()).unwrap();
    let input = extension.derivative(&expected).unwrap();
    let local = LocalBudget::default();
    let proof = analyze(&curve, &input, Budget::default(), local).unwrap();
    let ElementaryDecision::Exact(reduction) = proof else {
        panic!("expected a complete exact result, got {proof:?}");
    };
    assert!(reduction.residual().is_zero());
    assert_eq!(reduction.check(&curve, &input, local), Ok(true));
    let different_input = extension
        .add(&input, &rational(&curve, &[1], &[1]))
        .unwrap();
    assert_eq!(reduction.check(&curve, &different_input, local), Ok(false));
}

#[test]
fn nonzero_holomorphic_remainder_proves_non_elementarity_after_exact_subtraction() {
    let curve = elliptic();
    let extension = curve.extension();
    let y = extension.generator();
    let omega = extension.inverse(&y).unwrap(); // dx/y is holomorphic.
    let d_y = extension.derivative(&y).unwrap();
    let input = extension.add(&d_y, &omega).unwrap();
    let local = LocalBudget::default();
    let result = analyze(&curve, &input, Budget::default(), local).unwrap();
    let ElementaryDecision::NonElementary(proof) = result else {
        panic!("expected a holomorphic obstruction, got {result:?}");
    };
    let Obstruction::Holomorphic(reduction) = proof.obstruction() else {
        panic!("expected a regular remainder");
    };
    assert_eq!(reduction.residual(), &omega);
    assert!(!reduction.has_residues());
    assert_eq!(
        extension.derivative(reduction.primitive()),
        Some(d_y.clone())
    );
    assert_eq!(
        proof.check(&curve, &input, Budget::default(), local),
        Ok(true)
    );
    assert_eq!(
        proof.check(&curve, &d_y, Budget::default(), local),
        Ok(false)
    );
    let forged = Reduction {
        primitive: reduction.primitive().clone(),
        residual: omega,
        residues: true,
    };
    assert_eq!(forged.check(&curve, &input, local), Ok(false));
}

#[test]
fn a_pure_second_kind_pole_can_force_an_unsatisfiable_global_primitive() {
    let curve = elliptic();
    let extension = curve.extension();
    let x = rational(&curve, &[0, 1], &[1]);
    let inv_y = extension.inverse(&extension.generator()).unwrap();
    // x*dx/y has one double pole over infinity and zero residues.
    let input = extension.mul(&x, &inv_y).unwrap();
    let local = LocalBudget::default();
    let result = analyze(&curve, &input, Budget::default(), local).unwrap();
    let ElementaryDecision::NonElementary(proof) = result else {
        panic!("expected a qualified conflict, got {result:?}");
    };
    assert!(matches!(proof.obstruction(), Obstruction::HigherPoles(_)));
    assert_eq!(
        proof.check(&curve, &input, Budget::default(), local),
        Ok(true)
    );
}

#[test]
fn residues_go_to_the_logarithmic_path_after_the_second_kind_part_is_removed() {
    let curve = cubic();
    let extension = curve.extension();
    let y = extension.generator();
    let d_y = extension.derivative(&y).unwrap();
    let one_over_x = rational(&curve, &[1], &[0, 1]);
    let input = extension.add(&d_y, &one_over_x).unwrap();
    let local = LocalBudget::default();
    let result = analyze(&curve, &input, Budget::default(), local).unwrap();
    let ElementaryDecision::Logarithmic(reduction) = result else {
        panic!("expected logarithmic residue, got {result:?}");
    };
    assert!(reduction.has_residues());
    assert_eq!(reduction.residual(), &one_over_x);
    assert_eq!(extension.derivative(reduction.primitive()), Some(d_y));
    assert_eq!(reduction.check(&curve, &input, local), Ok(true));
}

#[test]
fn reducible_scope_cannot_deny_an_elementary_primitive_on_a_different_component() {
    // The curve is y*(y²-x³-1). y/(x³+1)*dx is 0 on the rational
    // component and equals the nonzero holomorphic form on the elliptic one.
    let curve = Curve::new(vec![vec![], q(&[-1, 0, 0, -1]), vec![], q(&[1])]).unwrap();
    let extension = curve.extension();
    let weight = rational(&curve, &[1], &[1, 0, 0, 1]);
    let input = extension.mul(&weight, &extension.generator()).unwrap();
    let local = LocalBudget::default();
    let result = analyze(&curve, &input, Budget::default(), local).unwrap();
    let ElementaryDecision::Unqualified {
        obstruction: Obstruction::Holomorphic(reduction),
        reason: ScopeUnknown::Reducible,
    } = result
    else {
        panic!("expected a whole-algebra obstruction with no branch verdict, got {result:?}");
    };
    assert_eq!(reduction.check(&curve, &input, local), Ok(true));
}

#[test]
fn low_budget_and_cancellation_remain_distinct_from_a_mathematical_obstruction() {
    let curve = elliptic();
    let input = curve
        .extension()
        .inverse(&curve.extension().generator())
        .unwrap();
    let short = LocalBudget {
        jet_terms: 1,
        ..LocalBudget::default()
    };
    assert_eq!(
        analyze(&curve, &input, Budget::default(), short),
        Err(Stop::Budget)
    );
    let short = Budget {
        columns: 10,
        entries: 1,
    };
    let low = analyze(&curve, &input, short, LocalBudget::default()).unwrap();
    assert!(matches!(
        low,
        ElementaryDecision::Unqualified {
            reason: ScopeUnknown::Admission(Stop::Budget),
            ..
        }
    ));
    let _guard = crate::cancellation::install(Arc::new(AtomicBool::new(true)));
    assert_eq!(
        analyze(&curve, &input, Budget::default(), LocalBudget::default()),
        Err(Stop::Cancelled)
    );
}

#[test]
fn a_regular_base_point_with_a_pole_is_retained_even_when_infinity_is_regular() {
    let curve = cubic();
    let input = rational(&curve, &[-1], &[0, 0, 1]); // d(1/x)
    let local = LocalBudget::default();
    let fibers = curve.possible_pole_fibers(&input, local).unwrap();
    assert!(
        fibers
            .iter()
            .any(|fiber| fiber.base() == &BasePlace::Finite(q(&[0, 1])))
    );
    let proof = analyze(&curve, &input, Budget::default(), local).unwrap();
    let ElementaryDecision::Exact(reduction) = proof else {
        panic!("expected an exact primitive, got {proof:?}");
    };
    assert_eq!(reduction.check(&curve, &input, local), Ok(true));
    assert!(reduction.residual().is_zero());
}

#[test]
fn exact_reduction_allows_a_nontrivial_algebraic_constant_field() {
    // y²=2 is irreducible over Q(x) although its geometric components
    // split after adjoining sqrt(2). The reduced primitive is -y/x.
    let curve = Curve::new(vec![q(&[-2]), vec![], q(&[1])]).unwrap();
    let extension = curve.extension();
    let coefficient = rational(&curve, &[1], &[0, 0, 1]);
    let input = extension.mul(&coefficient, &extension.generator()).unwrap();
    let proof = analyze(&curve, &input, Budget::default(), LocalBudget::default()).unwrap();
    let ElementaryDecision::Exact(reduction) = proof else {
        panic!("expected a constant-field primitive, got {proof:?}");
    };
    assert_eq!(
        reduction.check(&curve, &input, LocalBudget::default()),
        Ok(true)
    );
    assert_eq!(
        FieldProof::prove(&curve, 100)
            .unwrap()
            .unwrap()
            .check(&curve, 100),
        Ok(true)
    );
}
