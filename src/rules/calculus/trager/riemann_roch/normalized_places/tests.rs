use num_bigint::BigInt;
use num_bigint::BigUint;

use super::super::super::reduction::Budget;
use super::super::Frac;
use super::*;

fn q(values: &[i32]) -> QPoly {
    values.iter().map(|&x| Q::from_integer(x.into())).collect()
}

fn cubic() -> Curve {
    Curve::new(vec![q(&[1]), q(&[0, 1]), Vec::new(), q(&[1])]).unwrap()
}

fn plane_cubic() -> Curve {
    Curve::new(vec![q(&[1, 2, 0, 1]), q(&[1]), Vec::new(), q(&[1])]).unwrap()
}

fn rational_jet(jet: &LaurentJet) -> QPoly {
    jet.coefficients()
        .iter()
        .map(|x| {
            assert!(x.coordinates().len() <= 1);
            x.coordinates().first().cloned().unwrap_or_else(Q::zero)
        })
        .collect()
}

fn sizes(fiber: &Fiber) -> Vec<(usize, usize)> {
    let mut result: Vec<_> = fiber
        .branches()
        .iter()
        .map(|branch| (branch.ramification(), branch.absolute_degree()))
        .collect();
    result.sort_unstable();
    result
}

fn record(
    fiber: Fiber,
    order: impl Fn(&ClosedPlace) -> i32,
) -> DivisorFiber {
    let orders = fiber
        .branches()
        .iter()
        .map(|branch| BigInt::from(order(branch)))
        .collect();
    DivisorFiber { fiber, orders }
}

fn assert_proportional(
    curve: &Curve,
    actual: &Element,
    expected: &Element,
) {
    let extension = curve.extension();
    let ratio = extension
        .mul(actual, &extension.inverse(expected).unwrap())
        .unwrap();
    assert!(!ratio.is_zero());
    assert!(extension.derivative(&ratio).unwrap().is_zero());
}

#[test]
fn resolves_the_singular_reciprocal_cubic_into_disjoint_smooth_charts() {
    let curve = cubic();
    let budget = LocalBudget::default();
    let fiber = curve.fiber(BasePlace::Infinity, budget).unwrap();
    assert_eq!(sizes(&fiber), vec![(1, 1), (2, 1)]);
    assert_eq!(curve.check_fiber(&fiber, budget), Ok(true));
    let y = curve.extension().generator();
    let regular = fiber
        .branches()
        .iter()
        .position(|p| p.ramification() == 1)
        .unwrap();
    let branch = fiber
        .branches()
        .iter()
        .position(|p| p.ramification() == 2)
        .unwrap();
    let jet = fiber.jet(&curve, regular, &y, -2, 3, budget).unwrap();
    assert_eq!(rational_jet(&jet), q(&[0, 0, 0, -1, 0]));
    let other = fiber.jet(&curve, branch, &y, -2, 3, budget).unwrap();
    assert_eq!(rational_jet(&other), q(&[0, -1, 0, 0, -1]));
    assert_eq!(
        fiber.check_jet(&curve, branch, &y, -2, 3, &other, budget),
        Ok(true)
    );
    let truncated = LaurentJet::proposed(-2, 3, other.coefficients()[..4].to_vec());
    assert_eq!(
        fiber.check_jet(&curve, branch, &y, -2, 3, &truncated, budget),
        Ok(false)
    );
    let shifted = LaurentJet::proposed(-1, 4, other.coefficients().to_vec());
    assert_eq!(
        fiber.check_jet(&curve, branch, &y, -2, 3, &shifted, budget),
        Ok(false)
    );
    let mut incomplete = fiber;
    incomplete.branches.pop();
    assert_eq!(curve.check_fiber(&incomplete, budget), Ok(false));
}

#[test]
fn a_closed_finite_ramified_fiber_recovers_residue_degrees_and_uniformizers() {
    let curve = cubic();
    let budget = LocalBudget::default();
    // The discriminant of Y³+xY+1 is -4x³-27. Over that closed base
    // point the double and simple roots both lie in the cubic residue field.
    let p = vec![Q::new(27.into(), 4.into()), Q::zero(), Q::zero(), Q::one()];
    let fiber = curve.fiber(BasePlace::Finite(p.clone()), budget).unwrap();
    assert_eq!(sizes(&fiber), vec![(1, 3), (2, 3)]);
    let p_of_x = curve.extension().scalar(Frac::polynomial(&p));
    for (index, branch) in fiber.branches().iter().enumerate() {
        let e = i64::try_from(branch.ramification()).unwrap();
        let jet = fiber.jet(&curve, index, &p_of_x, 0, e + 1, budget).unwrap();
        assert!(
            jet.coefficients()[..e as usize]
                .iter()
                .all(|c| c.coordinates().is_empty())
        );
        assert!(!jet.coefficients()[e as usize].coordinates().is_empty());
        let pole = curve.extension().inverse(&p_of_x).unwrap();
        let jet = fiber.jet(&curve, index, &pole, -e - 1, 1, budget).unwrap();
        assert!(jet.coefficients()[0].coordinates().is_empty());
        let constant = branch.residue_field();
        let _ = constant.generator();
        assert!(!jet.coefficients()[1].coordinates().is_empty());
    }
}

#[test]
fn resolves_a_finite_non_normal_order_and_preserves_mixed_residue_degrees() {
    // This is the cubic Y³+xY+1 after multiplying its generator by x.
    let curve = Curve::new(vec![
        q(&[0, 0, 0, 1]),
        q(&[0, 0, 0, 1]),
        Vec::new(),
        q(&[1]),
    ])
    .unwrap();
    let budget = LocalBudget::default();
    let fiber = curve.fiber(BasePlace::Finite(q(&[0, 1])), budget).unwrap();
    assert_eq!(sizes(&fiber), vec![(1, 1), (1, 2)]);
    let y = curve.extension().generator();
    let rational = fiber
        .branches()
        .iter()
        .position(|p| p.absolute_degree() == 1)
        .unwrap();
    let quadratic = fiber
        .branches()
        .iter()
        .position(|p| p.absolute_degree() == 2)
        .unwrap();
    let first = fiber.jet(&curve, rational, &y, 0, 2, budget).unwrap();
    let second = fiber.jet(&curve, quadratic, &y, 0, 2, budget).unwrap();
    assert_eq!(rational_jet(&first), q(&[0, -1]));
    assert!(second.coefficients()[0].coordinates().is_empty());
    assert!(second.coefficients()[1].coordinates().len() > 1);
}

#[test]
fn rr_recovers_a_nonconstant_unit_and_detects_omitted_coverage() {
    let curve = cubic();
    let budget = LocalBudget::default();
    let fiber = curve.fiber(BasePlace::Infinity, budget).unwrap();
    let divisor = Divisor {
        fibers: vec![record(fiber.clone(), |p| {
            if p.ramification() == 1 {
                1
            } else {
                -1
            }
        })],
    };
    let multiple = BigUint::one();
    let proof = principal_function(&curve, &divisor, &multiple, Budget::default(), budget).unwrap();
    let Principal::Found(ref result) = proof else {
        panic!("expected a unit");
    };
    assert_proportional(&curve, result.argument(), &curve.extension().generator());
    assert_eq!(
        proof.check(&curve, &divisor, &multiple, Budget::default(), budget),
        Ok(true)
    );
    let absent = Divisor { fibers: vec![] };
    assert_eq!(
        proof.check(&curve, &absent, &multiple, Budget::default(), budget),
        Err(Stop::Unsupported)
    );
    let mut incomplete = divisor.clone();
    incomplete.fibers[0].fiber.branches.pop();
    incomplete.fibers[0].orders.pop();
    assert_eq!(
        proof.check(&curve, &incomplete, &multiple, Budget::default(), budget),
        Err(Stop::Unsupported)
    );
    let mut missing_order = divisor;
    missing_order.fibers[0].orders.pop();
    assert_eq!(
        proof.check(&curve, &missing_order, &multiple, Budget::default(), budget),
        Err(Stop::Unsupported)
    );
}

#[test]
fn rr_can_select_one_point_from_fibers_with_mixed_absolute_degrees() {
    let curve = plane_cubic();
    let budget = LocalBudget::default();
    let p = curve.fiber(BasePlace::Finite(q(&[1, 1])), budget).unwrap();
    let q2 = curve
        .fiber(BasePlace::Finite(q(&[3, -1, 1])), budget)
        .unwrap();
    let infinity = curve.fiber(BasePlace::Infinity, budget).unwrap();
    assert_eq!(sizes(&p), vec![(1, 1), (1, 2)]);
    assert_eq!(sizes(&q2), vec![(1, 2), (1, 4)]);
    assert_eq!(sizes(&infinity), vec![(1, 1), (1, 2)]);
    let divisor = Divisor {
        fibers: vec![
            record(p, |place| i32::from(place.absolute_degree() == 1)),
            record(q2, |place| i32::from(place.absolute_degree() == 2)),
            record(infinity, |_| -1),
        ],
    };
    let proof =
        principal_function(&curve, &divisor, &BigUint::one(), Budget::default(), budget).unwrap();
    let Principal::Found(ref result) = proof else {
        panic!("expected y-1");
    };
    let extension = curve.extension();
    let expected = extension
        .sub(
            &extension.generator(),
            &extension.scalar(Frac::polynomial(&q(&[1]))),
        )
        .unwrap();
    assert_proportional(&curve, result.argument(), &expected);
    assert_eq!(
        proof.check(&curve, &divisor, &BigUint::one(), Budget::default(), budget),
        Ok(true)
    );
}

#[test]
fn a_distinct_rational_point_difference_on_the_smooth_cubic_has_zero_space() {
    let curve = plane_cubic();
    let budget = LocalBudget::default();
    let p = curve.fiber(BasePlace::Finite(q(&[1, 1])), budget).unwrap();
    let infinity = curve.fiber(BasePlace::Infinity, budget).unwrap();
    let divisor = Divisor {
        fibers: vec![
            record(p, |place| i32::from(place.absolute_degree() == 1)),
            record(infinity, |place| -i32::from(place.absolute_degree() == 1)),
        ],
    };
    let proof =
        principal_function(&curve, &divisor, &BigUint::one(), Budget::default(), budget).unwrap();
    assert!(matches!(proof, Principal::Empty(_)));
    assert_eq!(
        proof.check(&curve, &divisor, &BigUint::one(), Budget::default(), budget),
        Ok(true)
    );
}

#[test]
fn budget_exhaustion_prevents_an_omitted_or_partial_fiber_from_becoming_a_proof() {
    let curve = cubic();
    let short = LocalBudget {
        chart_nodes: 1,
        ..LocalBudget::default()
    };
    assert_eq!(curve.fiber(BasePlace::Infinity, short), Err(Stop::Budget));
    let default = LocalBudget::default();
    let fiber = curve.fiber(BasePlace::Infinity, default).unwrap();
    let short = LocalBudget {
        jet_terms: 3,
        ..LocalBudget::default()
    };
    assert_eq!(
        fiber.jet(&curve, 0, &curve.extension().generator(), -4, 2, short),
        Err(Stop::Budget)
    );
}

#[test]
fn differential_jets_include_the_base_derivative_on_both_charts() {
    let curve = cubic();
    let budget = LocalBudget::default();
    let extension = curve.extension();
    let p = vec![Q::new(27.into(), 4.into()), Q::zero(), Q::zero(), Q::one()];
    let f = extension.scalar(Frac::new(&q(&[0, 0, 3]), &p).unwrap());
    let finite = curve.fiber(BasePlace::Finite(p), budget).unwrap();
    for (index, place) in finite.branches().iter().enumerate() {
        let proof = finite
            .differential_jet(&curve, index, &f, -2, 0, budget)
            .unwrap();
        assert_eq!(
            rational_jet(&proof),
            q(&[0, i32::try_from(place.ramification()).unwrap()])
        );
        assert_eq!(
            finite.check_differential_jet(&curve, index, &f, -2, 0, &proof, budget),
            Ok(true)
        );
    }
    let infinity = curve.fiber(BasePlace::Infinity, budget).unwrap();
    let f = extension.scalar(Frac::new(&q(&[1]), &q(&[0, 1])).unwrap());
    let y = extension.generator();
    let dy = extension.derivative(&y).unwrap();
    let log_derivative = extension.mul(&dy, &extension.inverse(&y).unwrap()).unwrap();
    for (index, place) in infinity.branches().iter().enumerate() {
        let proof = infinity
            .differential_jet(&curve, index, &f, -1, 0, budget)
            .unwrap();
        assert_eq!(
            rational_jet(&proof),
            q(&[-i32::try_from(place.ramification()).unwrap()])
        );
        let dlog = infinity
            .differential_jet(&curve, index, &log_derivative, -1, 0, budget)
            .unwrap();
        let expected = if place.ramification() == 1 {
            1
        } else {
            -1
        };
        assert_eq!(rational_jet(&dlog), q(&[expected]));
        let wrong_span = LaurentJet::proposed(-1, 0, vec![]);
        assert_eq!(
            infinity.check_differential_jet(&curve, index, &f, -1, 0, &wrong_span, budget),
            Ok(false)
        );
    }
}

#[test]
fn supports_higher_degree_total_ramification_without_a_radical_relation() {
    // Y⁴+xY+x=0, x=-Y⁴/(Y+1) and dx/x=(4/Y-1/(1+Y))*dY.
    let curve = Curve::new(vec![q(&[0, 1]), q(&[0, 1]), vec![], vec![], q(&[1])]).unwrap();
    let budget = LocalBudget::default();
    let fiber = curve.fiber(BasePlace::Finite(q(&[0, 1])), budget).unwrap();
    assert_eq!(sizes(&fiber), vec![(4, 1)]);
    let f = curve
        .extension()
        .scalar(Frac::new(&q(&[1]), &q(&[0, 1])).unwrap());
    let jet = fiber
        .differential_jet(&curve, 0, &f, -1, 3, budget)
        .unwrap();
    assert_eq!(rational_jet(&jet), q(&[4, -1, 1, -1]));
}

#[test]
fn multiple_strict_transforms_cannot_be_substituted_by_a_mismatched_fiber() {
    // An order obtained by multiplying the standard cubic generator by x³.
    let curve = Curve::new(vec![
        q(&[0, 0, 0, 0, 0, 0, 0, 0, 0, 1]),
        q(&[0, 0, 0, 0, 0, 0, 0, 1]),
        vec![],
        q(&[1]),
    ])
    .unwrap();
    let budget = LocalBudget::default();
    let base = BasePlace::Finite(q(&[0, 1]));
    let fiber = curve.fiber(base.clone(), budget).unwrap();
    assert_eq!(sizes(&fiber), vec![(1, 1), (1, 2)]);
    let rational = fiber
        .branches()
        .iter()
        .position(|p| p.absolute_degree() == 1)
        .unwrap();
    let jet = fiber
        .jet(
            &curve,
            rational,
            &curve.extension().generator(),
            0,
            4,
            budget,
        )
        .unwrap();
    assert_eq!(rational_jet(&jet), q(&[0, 0, 0, -1]));
    let wrong = cubic();
    assert_eq!(wrong.check_fiber(&fiber, budget), Ok(false));
    assert_eq!(
        fiber.jet(
            &wrong,
            rational,
            &wrong.extension().generator(),
            0,
            4,
            budget
        ),
        Err(Stop::Unsupported)
    );
}

#[test]
fn exact_support_and_complete_principal_parts_do_not_drop_high_order_poles() {
    let curve = cubic();
    let budget = LocalBudget::default();
    let p = vec![Q::new(27.into(), 4.into()), Q::zero(), Q::zero(), Q::one()];
    let x = curve
        .extension()
        .scalar(Frac::new(&q(&[1]), &q(&[0, 1])).unwrap());
    let inverse_p = curve.extension().scalar(Frac::new(&q(&[1]), &p).unwrap());
    let integrand = curve
        .extension()
        .mul(&x, &curve.extension().pow(&inverse_p, 2).unwrap())
        .unwrap();
    let fibers = curve.possible_pole_fibers(&integrand, budget).unwrap();
    assert_eq!(fibers.len(), 3);
    assert!(
        fibers
            .iter()
            .any(|fiber| fiber.base() == &BasePlace::Finite(q(&[0, 1])))
    );
    let fiber = fibers
        .iter()
        .find(|fiber| fiber.base() == &BasePlace::Finite(p.clone()))
        .unwrap();
    let ramified = fiber
        .branches()
        .iter()
        .position(|place| place.ramification() == 2)
        .unwrap();
    let complete = fiber
        .differential_principal_part(&curve, ramified, &integrand, budget)
        .unwrap();
    assert_eq!((complete.first(), complete.past_last()), (-3, 0));
    assert_eq!(complete.coefficients().len(), 3);
    assert!(!complete.coefficients()[0].coordinates().is_empty());
    assert_eq!(
        fiber.check_differential_jet(&curve, ramified, &integrand, -3, 0, &complete, budget),
        Ok(true)
    );
    let residue_only = fiber
        .differential_jet(&curve, ramified, &integrand, -1, 0, budget)
        .unwrap();
    assert_eq!(
        fiber.check_differential_jet(&curve, ramified, &integrand, -3, 0, &residue_only, budget),
        Ok(false)
    );
}
