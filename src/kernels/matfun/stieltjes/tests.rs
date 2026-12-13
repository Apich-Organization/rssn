use std::cell::Cell;
use std::f64::consts::SQRT_2;

use super::*;
use crate::kernels::krylov::Csr;

fn laplacian() -> Csr {
    Csr::from_triplets(
        3,
        3,
        &[
            (0, 0, 2.0),
            (0, 1, -1.0),
            (1, 0, -1.0),
            (1, 1, 2.0),
            (1, 2, -1.0),
            (2, 1, -1.0),
            (2, 2, 2.0),
        ],
    )
}

const fn controls(storage: Storage) -> Options {
    Options {
        lower_bound: 0.5,
        max_steps: 3,
        storage,
    }
}

fn targets(tolerance: f64) -> [Target; 4] {
    [
        (Function::Power(-0.5), 0.4),
        (Function::Log, 0.0),
        (Function::Power(0.75), 0.2),
        (Function::Power(-1.0), 1.0),
    ]
    .map(|(function, shift)| {
        Target {
            function,
            shift,
            tolerance,
        }
    })
}

#[test]
fn shared_actions_match_three_mode_sine_basis() -> Result<(), DenseError> {
    let a = laplacian();
    let rhs = [1.0, 0.0, 0.0];
    let requests = targets(1e-12);
    for (storage, expected_calls) in [(Storage::Replay, 5), (Storage::Reorthogonalize, 3)] {
        let options = controls(storage);
        let batch = actions(|x, y| a.matvec(x, y), &rhs, &requests, options)?;
        let forms = quadratic_forms(|x, y| a.matvec(x, y), &rhs, &requests, options)?;
        assert_eq!(batch.matvecs, expected_calls);
        assert_eq!(forms.matvecs, 3);
        assert_eq!(batch.results.len(), requests.len());
        assert_eq!(forms.results.len(), requests.len());
        for ((request, result), form) in requests.iter().zip(batch.results).zip(forms.results) {
            let [left, center, right] = [2.0 - SQRT_2, 2.0, 2.0 + SQRT_2]
                .map(|x| request.function.value(x + request.shift));
            let exact = [
                0.25 * (left + right) + 0.5 * center,
                (left - right) / (2.0 * SQRT_2),
                0.25 * (left + right) - 0.5 * center,
            ];
            let [first, ..] = exact;
            assert!((first - form.value).abs() < 2e-13);
            assert_eq!(result.value.len(), exact.len());
            for (reference, computed) in exact.into_iter().zip(result.value) {
                assert!((reference - computed).abs() < 2e-13);
            }
        }
    }
    Ok(())
}

#[test]
fn one_step_envelopes_cover_both_measures_and_fix_the_gauss_sign() -> Result<(), DenseError> {
    let a = Csr::from_triplets(
        2,
        2,
        &[(0, 0, 2.0), (0, 1, -1.0), (1, 0, -1.0), (1, 1, 2.0)],
    );
    let options = Options {
        lower_bound: 1.0,
        max_steps: 1,
        storage: Storage::Replay,
    };
    let requests = targets(20.0);
    let b = [2.0, 0.0];
    let vectors = actions(|x, y| a.matvec(x, y), &b, &requests, options)?;
    let forms = quadratic_forms(|x, y| a.matvec(x, y), &b, &requests, options)?;
    for ((request, vector), form) in requests.iter().zip(vectors.results).zip(forms.results) {
        let low = request.function.value(1.0 + request.shift);
        let high = request.function.value(3.0 + request.shift);
        let [first, second] = vector.value.as_slice() else {
            return Err(DenseError::Shape);
        };
        let error = (low + high - first).hypot(low - high - second);
        assert!(error <= vector.error_estimate + 1e-13);
        let gap = form.value - 2.0 * (low + high);
        assert!(gap.abs() <= form.error_estimate + 1e-13);
        assert_eq!(
            gap < 0.0,
            matches!(request.function, Function::Power(p) if p < 0.0)
        );
    }
    Ok(())
}

#[test]
fn no_work_and_failed_projections_are_distinct() -> Result<(), DenseError> {
    let options = controls(Storage::Replay);
    let requests = targets(1e-12);
    let zero = actions(|_, out| out.fill(f64::NAN), &[0.0; 3], &requests, options)?;
    assert_eq!(zero.matvecs, 0);
    let a = laplacian();
    let b = [1.0, 0.0, 0.0];
    assert_eq!(
        actions(
            |x, y| a.matvec(x, y),
            &b,
            &requests,
            Options {
                max_steps: 1,
                ..options
            }
        ),
        Err(DenseError::NoConvergence)
    );
    assert_eq!(
        actions(
            |x, y| a.matvec(x, y),
            &b,
            &requests,
            Options {
                lower_bound: 3.0,
                ..options
            }
        ),
        Err(DenseError::Singular)
    );
    assert_eq!(
        actions(|_, y| y.fill(f64::NAN), &b, &requests, options),
        Err(DenseError::NonFinite)
    );
    Ok(())
}

#[test]
fn replay_detects_a_changed_recurrence() {
    let a = laplacian();
    let calls = Cell::new(0_usize);
    let result = actions(
        |x, y| {
            a.matvec(x, y);
            if calls.get() >= 3 {
                for entry in y {
                    *entry *= 2.0;
                }
            }
            calls.set(calls.get().saturating_add(1));
        },
        &[1.0, 0.0, 0.0],
        &targets(1e-12),
        controls(Storage::Replay),
    );
    assert_eq!(result, Err(DenseError::NoConvergence));
    assert_eq!(calls.get(), 4);
}

#[test]
fn trace_reports_probe_exhaustion_and_early_stopping() -> Result<(), DenseError> {
    let a = Csr::from_triplets(2, 2, &[(0, 0, 1.0), (1, 1, 4.0)]);
    let options = Options {
        lower_bound: 1.0,
        max_steps: 2,
        storage: Storage::Reorthogonalize,
    };
    let sampling = Sampling {
        upper_bound: 4.0,
        seed: 42,
        batch_size: 2,
        max_probes: 5,
        failure_probability: 0.05,
    };
    let request = TraceTarget {
        probe: Target {
            function: Function::Log,
            shift: 0.0,
            tolerance: 1e-10,
        },
        tolerance: 1e-12,
    };
    let run = |target| traces(|x, y| a.matvec(x, y), 2, &[target], options, sampling);
    let result = run(request)?;
    assert_eq!(result, run(request)?);
    assert_eq!(result.probes, 5);
    assert_eq!(result.matvecs, 10);
    let estimate = result.results.first().ok_or(DenseError::Shape)?;
    assert!(!estimate.converged);
    assert!((estimate.value - 4.0_f64.ln()).abs() < 1e-12);
    let early = run(TraceTarget {
        tolerance: 3.0,
        ..request
    })?;
    assert_eq!(early.probes, 2);
    assert!(early.results.first().ok_or(DenseError::Shape)?.converged);
    Ok(())
}
