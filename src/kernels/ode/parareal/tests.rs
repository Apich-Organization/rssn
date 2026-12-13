use super::*;
use crate::execution::with_scoped_pool;
use crate::kernels::ode_adaptive::OdeOptions;
use std::sync::Arc;

#[test]
fn exact_mode_equals_restarted_serial_solves_in_both_pools()
-> Result<(), Box<dyn std::error::Error>> {
    let times = [2.0, 1.7, 1.25, 0.6, 0.0, -0.5];
    let initial = [1.0, 0.0];
    let rhs = |t: f64, y: &[f64], dy: &mut [f64]| {
        dy[0] = y[1];
        dy[1] = -y[0] + t;
    };
    let options = PararealOptions {
        acceleration: Some(SecantOptions {
            memory: 2,
            max_gain: 1.0,
        }),
        ..PararealOptions::default()
    };
    let run = |threads| with_scoped_pool(Some(threads), || solve(rhs, &initial, &times, &options));
    let out = run(4)?;
    assert_eq!(out, run(1)?);
    let mut expected = initial.to_vec();
    for (i, pair) in times.windows(2).enumerate() {
        expected =
            extrapolation::solve_final(rhs, &expected, (pair[0], pair[1]), &options.fine)?.state;
        assert!(same_bits(&expected, &out.trajectory.y[i + 1]));
    }
    assert!(out.sweeps.len() < times.len());
    assert!(
        out.sweeps
            .windows(2)
            .all(|p| p[1].locked == p[0].exact_prefix + 1)
    );
    assert!(
        out.sweeps
            .last()
            .is_some_and(|s| s.exact_prefix == times.len() - 1)
    );
    let fine_work: usize = out.sweeps.iter().map(|s| s.fine_evaluations).sum();
    assert_eq!(fine_work + out.coarse_evaluations, out.nfev);
    Ok(())
}

#[test]
fn transport_checks_the_last_slice_even_with_zero_endpoint_defect() {
    // At t = 0.25 the coarse and fine flows differ by about 7.8e-6.
    // The local discrepancy alone would pass, but its propagation does not.
    let options = PararealOptions {
        max_iterations: 1,
        convergence: Convergence::Transport {
            gain: 4.0,
            atol: 1e-5,
            rtol: 0.0,
        },
        ..PararealOptions::default()
    };
    let result = solve(
        |_, y, dy| dy[0] = -y[0],
        &[1.0],
        &[0.0, 0.25, 0.5],
        &options,
    );
    assert!(matches!(result, Err(PararealError::IterationLimit(report))
        if report.max_defect < 1e-5 && report.transport_ratio.is_some_and(|ratio| ratio > 1.0)));
}

#[test]
fn multisecant_corrections_still_require_a_verified_sweep() -> Result<(), PararealError> {
    let options = PararealOptions {
        convergence: Convergence::Transport {
            gain: 1.0,
            atol: 1e-8,
            rtol: 0.0,
        },
        acceleration: Some(SecantOptions {
            memory: 1,
            max_gain: 1.0,
        }),
        ..PararealOptions::default()
    };
    let times: Vec<_> = (0..=8).map(f64::from).collect();
    let out = solve(|_, y, dy| dy[0] = -y[0], &[1.0], &times, &options)?;
    assert!(out.accelerated_corrections > 0);
    assert!(out.sweeps.len() < times.len() - 1);
    assert!(
        out.sweeps
            .last()
            .and_then(|s| s.transport_ratio)
            .is_some_and(|ratio| ratio <= 1.0)
    );
    for (state, &time) in out.trajectory.y.iter().zip(&times) {
        assert!((state[0] - (-time).exp()).abs() < 1e-8);
    }
    Ok(())
}

#[test]
fn secant_model_interpolates_independent_data_and_rejects_bad_directions() {
    let options = SecantOptions {
        memory: 2,
        max_gain: 4.0,
    };
    let mut model = secant::Model::default();
    // D(x, y) = (2x + y, x - 3y).
    for ([x, y], defect) in [
        ([0.0, 0.0], [0.0, 0.0]),
        ([1.0, 1.0], [3.0, -2.0]),
        ([1.0, 2.0], [4.0, -5.0]),
    ] {
        let fit = model.fit(&[x, y], &defect, &[0.0; 2], options);
        assert_eq!(model.commit(fit, options.memory), 0);
    }
    let prediction = model.predict(&[3.0, 1.0]);
    assert!(
        prediction
            .is_some_and(|delta| (delta[0] - 3.0).abs() < 1e-13 && (delta[1] - 5.0).abs() < 1e-13)
    );
    // One sample is identical and the remaining slope exceeds the gain gate.
    let tight = SecantOptions {
        max_gain: 0.1,
        ..options
    };
    let fit = model.fit(&[1.0, 2.0], &[4.0, -5.0], &[0.0; 2], tight);
    assert_eq!(model.commit(fit, tight.memory), 2);
    assert!(model.predict(&[3.0, 1.0]).is_none());
}

#[test]
fn aggregate_rhs_budget_covers_prediction_and_all_workers() -> Result<(), PararealError> {
    // Three coarse RK4 solves, then four one-step order-eight fine solves.
    let required = 3 * 4 + 4 * 21;
    let times = [0.0, 0.25, 0.5, 0.75, 1.0];
    for threads in [1, 4] {
        let calls = AtomicUsize::new(0);
        let rhs = |_: f64, _: &[f64], dy: &mut [f64]| {
            calls.fetch_add(1, Ordering::Relaxed);
            dy.fill(0.0);
        };
        let mut options = PararealOptions {
            fine: ExtrapolationOptions {
                ode: OdeOptions {
                    h0: Some(0.25),
                    ..OdeOptions::default()
                },
                ..ExtrapolationOptions::default()
            },
            max_evaluations: required - 1,
            ..PararealOptions::default()
        };
        let run = |options: &PararealOptions| {
            with_scoped_pool(Some(threads), || solve(rhs, &[1.0], &times, options))
        };
        assert_eq!(run(&options), Err(PararealError::EvaluationLimit));
        assert!(calls.swap(0, Ordering::Relaxed) < required);
        options.max_evaluations = required;
        let out = run(&options)?;
        assert_eq!(out.nfev, required);
        assert_eq!(out.nfev, calls.load(Ordering::Relaxed));
        assert_eq!(out.sweeps.len(), 1);
        options.fine.max_evaluations = 20;
        assert_eq!(
            run(&options),
            Err(PararealError::Fine(0, OdeError::StepLimit))
        );
    }
    Ok(())
}

#[test]
fn malformed_grid_and_options_never_call_the_rhs() {
    let calls = AtomicUsize::new(0);
    let rhs = |_: f64, _: &[f64], dy: &mut [f64]| {
        calls.fetch_add(1, Ordering::Relaxed);
        dy.fill(0.0);
    };
    let invalid: Result<PararealSolution, _> = Err(PararealError::Problem(OdeError::Invalid));
    let mut options = PararealOptions::default();
    for times in [[0.0, 1.0, 1.0], [1.0, 0.0, 1.0], [1.0, 0.0, f64::NAN]] {
        assert_eq!(solve(rhs, &[0.0], &times, &options), invalid);
    }
    options.convergence = Convergence::Transport {
        gain: -1.0,
        atol: 1.0,
        rtol: 0.0,
    };
    assert_eq!(solve(rhs, &[0.0], &[0.0, 1.0], &options), invalid);
    assert_eq!(calls.load(Ordering::Relaxed), 0);
}

#[test]
fn invalid_callbacks_and_worker_cancellation_are_not_convergence() {
    let options = PararealOptions::default();
    let partial = |_: f64, _: &[f64], dy: &mut [f64]| dy[0] = 1.0;
    assert_eq!(
        solve(partial, &[0.0; 2], &[0.0, 0.5, 1.0], &options),
        Err(PararealError::Coarse(0, OdeError::NonFinite))
    );
    assert_eq!(
        solve(partial, &[0.0; 2], &[0.0, 1.0], &options),
        Err(PararealError::Fine(0, OdeError::NonFinite))
    );
    let token = Arc::new(AtomicBool::new(false));
    let _scope = cancellation::install(Arc::clone(&token));
    let out = solve(
        |t, _, dy| {
            if t > 0.5 {
                token.store(true, Ordering::Relaxed);
            }
            dy.fill(0.0);
        },
        &[0.0],
        &[0.0, 0.5, 1.0],
        &options,
    );
    assert_eq!(out, Err(PararealError::Problem(OdeError::Cancelled)));
}
