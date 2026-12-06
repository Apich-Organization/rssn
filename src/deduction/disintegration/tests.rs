use super::super::BoxEndpoint;
use super::super::RealForm;
use super::*;

#[test]
fn a_normalized_wrong_posterior_and_an_omitted_forward_cell_fail_recombination() {
    let q = |value: i32| Rational::from_integer(value.into());
    let c = |point| Some(BoxEndpoint::Closed(RealForm::constant(q(point))));
    let claim = FiniteJointMeasure {
        observation: BoxAxis {
            lower: c(0),
            upper: c(1),
        },
        fibers: vec![
            LabeledMeasure {
                label: q(2),
                measure: MeasureExpr::FiniteAtomic(vec![AtomicMass {
                    point: q(1),
                    weight: q(1),
                }]),
            },
            LabeledMeasure {
                label: q(7),
                measure: MeasureExpr::FiniteAtomic(vec![AtomicMass {
                    point: q(1),
                    weight: q(3),
                }]),
            },
        ],
    };
    let context = Context::default();
    let DisintegrationDecision::Proven(proof) = context.decide_disintegration(claim.clone()) else {
        panic!("finite atomic mixture")
    };
    assert!(context.check_disintegration(&claim, &proof));
    let mut forged = (*proof).clone();
    let fiber = forged
        .observations
        .iter_mut()
        .find(|fiber| fiber.marginal.cell == ObservationCell::Point(q(1)))
        .unwrap();
    let [a, b] = fiber.posterior.as_mut_slice() else {
        panic!("two labels")
    };
    std::mem::swap(&mut a.weight, &mut b.weight);
    assert!(!context.check_disintegration(&claim, &forged));

    let mut omitted = *proof;
    assert!(omitted.labels[0].conditional.pop().is_some());
    assert!(!context.check_disintegration(&claim, &omitted));
}
