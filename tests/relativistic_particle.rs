//! Independent references for the local analytic Lorentz flow.

use rssn::sim::relativistic_particle::ConstantLorentzField;
use rssn::sim::relativistic_particle::OrbitError;
use rssn::sim::relativistic_particle::OrbitSample;
use rssn::sim::relativistic_particle::trace_frozen_fields;

fn close(
    actual: f64,
    expected: f64,
    tolerance: f64,
) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{actual} != {expected}"
    );
}

#[test]
fn one_magnetic_step_keeps_the_gyro_phase_after_thousands_of_turns() {
    let field = ConstantLorentzField::new([0.0; 3], [0.0, 0.0, 2.0]).unwrap();
    let theta = 20_000.0 * std::f64::consts::PI + 0.625;
    let gamma = 26.0_f64.sqrt();
    let time = theta * gamma / 2.0;
    let result = field.observer_step([3.0, 0.0, 4.0], time).unwrap();
    let (s, c) = theta.sin_cos();
    close(result.momentum[0], 3.0 * c, 7e-11);
    close(result.momentum[1], -3.0 * s, 7e-11);
    close(result.momentum[2], 4.0, 1e-14);
    close(result.displacement[0], 1.5 * s, 4e-11);
    close(result.displacement[1], 1.5 * (c - 1.0), 4e-11);
    close(result.displacement[2], 4.0 * time / gamma, 1e-10);
    close(result.observer_time, time, 1e-10);
}

#[test]
fn exactly_crossed_null_fields_follow_the_cubic_worldline() {
    let field = ConstantLorentzField::new([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]).unwrap();
    for tau in [-32.0_f64, 2.0, 32.0] {
        let t = tau + tau.powi(3) / 6.0;
        let x = tau.powi(2) / 2.0;
        let y = -tau.powi(3) / 6.0;
        for step in [
            field.proper_step([0.0; 3], tau).unwrap(),
            field.observer_step([0.0; 3], t).unwrap(),
        ] {
            close(step.proper_time, tau, 4e-14);
            close(step.observer_time, t, 8e-12);
            close(step.momentum[0], tau, 4e-14);
            close(step.momentum[1], -x, 2e-12);
            close(step.displacement[0], x, 2e-12);
            close(step.displacement[1], y, 8e-12);
        }
    }
}

#[test]
fn the_time_bracket_remains_usable_at_large_accelerations() {
    let t = 1e120;
    let electric = ConstantLorentzField::new([1.0, 0.0, 0.0], [0.0; 3]).unwrap();
    let step = electric.observer_step([0.0; 3], t).unwrap();
    close(step.proper_time, t.asinh(), 1e-13);
    close(step.momentum[0] / t, 1.0, 5e-14);
    let null = ConstantLorentzField::new([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]).unwrap();
    let step = null.observer_step([0.0; 3], t).unwrap();
    close(step.displacement[1] / t, -1.0, 5e-14);
    close(step.proper_time / (6.0 * t).cbrt(), 1.0, 5e-14);
}

// Coordinate-time equations, with no proper-time inversion or field invariants.
fn rhs(
    u: [f64; 6],
    t: f64,
    rates: impl Fn(f64, f64) -> ([f64; 3], [f64; 3]),
) -> [f64; 6] {
    let ([ex, ey, ez], [bx, by, bz]) = rates(t, u[0]);
    let gamma = (1.0 + u[3] * u[3] + u[4] * u[4] + u[5] * u[5]).sqrt();
    let [x, y, z] = [u[3] / gamma, u[4] / gamma, u[5] / gamma];
    [
        x,
        y,
        z,
        ex + y * bz - z * by,
        ey + z * bx - x * bz,
        ez + x * by - y * bx,
    ]
}

fn rk4(
    mut u: [f64; 6],
    end: f64,
    steps: u32,
    rates: impl Fn(f64, f64) -> ([f64; 3], [f64; 3]) + Copy,
) -> [f64; 6] {
    let dt = end / f64::from(steps);
    let shift =
        |v: [f64; 6], k: [f64; 6], factor: f64| std::array::from_fn(|i| v[i] + dt * factor * k[i]);
    for i in 0..steps {
        let time = f64::from(i) * dt;
        let k1 = rhs(u, time, rates);
        let k2 = rhs(shift(u, k1, 0.5), time + 0.5 * dt, rates);
        let k3 = rhs(shift(u, k2, 0.5), time + 0.5 * dt, rates);
        let k4 = rhs(shift(u, k3, 1.0), time + dt, rates);
        u = std::array::from_fn(|j| u[j] + dt / 6.0 * (k1[j] + 2.0 * (k2[j] + k3[j]) + k4[j]));
    }
    u
}

#[test]
fn a_nearly_null_crossing_agrees_with_coordinate_time_rk4() {
    let initial = [0.0, 0.0, 0.0, 0.25, -0.15, 0.3];
    for e in [1.0 - 1e-9, 1.0 + 1e-9, 0.4, 1.6] {
        let field = ConstantLorentzField::new([e, 0.0, 0.0], [0.0, 0.0, 1.0]).unwrap();
        let step = field
            .observer_step([initial[3], initial[4], initial[5]], 8.0)
            .unwrap();
        let reference = rk4(initial, 8.0, 16_384, |_, _| {
            ([e, 0.0, 0.0], [0.0, 0.0, 1.0])
        });
        for (real, expected) in step
            .displacement
            .into_iter()
            .chain(step.momentum)
            .zip(reference)
        {
            close(real, expected, 5e-12);
        }
        let reverse = field.observer_step(step.momentum, -8.0).unwrap();
        for (real, expected) in reverse.momentum.into_iter().zip(&initial[3..]) {
            close(real, *expected, 5e-12);
        }
    }
}

#[test]
fn nonorthogonal_fields_match_the_general_coordinate_time_equations() {
    let electric = [0.2, -0.3, 0.7];
    let magnetic = [0.5, 0.4, 0.8];
    let field = ConstantLorentzField::new(electric, magnetic).unwrap();
    let initial = [0.1, -0.2, 0.6];
    let whole = field.observer_step(initial, 2.5).unwrap();
    let rk = rk4([0.0, 0.0, 0.0, 0.1, -0.2, 0.6], 2.5, 4_096, |_, _| {
        (electric, magnetic)
    });
    for (value, reference) in whole.displacement.into_iter().chain(whole.momentum).zip(rk) {
        close(value, reference, 5e-12);
    }
    let first = field.observer_step(initial, 1.0).unwrap();
    let second = field.observer_step(first.momentum, 1.5).unwrap();
    for i in 0..3 {
        close(
            whole.displacement[i],
            first.displacement[i] + second.displacement[i],
            8e-14,
        );
        close(whole.momentum[i], second.momentum[i], 8e-14);
    }
    let back = field.observer_step(whole.momentum, -2.5).unwrap();
    for i in 0..3 {
        close(whole.displacement[i] + back.displacement[i], 0.0, 8e-14);
        close(back.momentum[i], initial[i], 8e-14);
    }
}

#[test]
fn midpoint_freezing_is_second_order_for_smooth_nonuniform_fields() {
    let rates = |t: f64, x: f64| {
        (
            [0.3 + 0.2 * t + 0.4 * x, 0.0, 0.0],
            [0.0, 0.0, 0.7 - 0.2 * x],
        )
    };
    let initial = OrbitSample {
        time: 0.0,
        position: [0.0; 3],
        momentum: [0.25, -0.15, 0.3],
    };
    let reference = rk4([0.0, 0.0, 0.0, 0.25, -0.15, 0.3], 2.0, 16_384, rates);
    let error = |steps: u32| {
        let samples = trace_frozen_fields(initial, 2.0 / f64::from(steps), steps, |t, x| {
            let (e, b) = rates(t, x[0]);
            ConstantLorentzField::new(e, b)
        })
        .unwrap();
        assert_eq!(samples.len(), (steps + 1) as usize);
        let endpoint = samples.last().unwrap();
        close(endpoint.time, 2.0, 0.0);
        endpoint
            .position
            .into_iter()
            .chain(endpoint.momentum)
            .zip(reference)
            .map(|(real, expected)| (real - expected).abs())
            .fold(0.0, f64::max)
    };
    let coarse = error(24);
    let fine = error(48);
    assert!(
        (3.8..4.2).contains(&(coarse / fine)),
        "{coarse:e}, {fine:e}"
    );
}

#[test]
#[ignore = "manual accuracy-matched timing with a nonzero optimization level"]
fn compare_observer_step_with_rk4_on_the_null_worldline() {
    use std::hint::black_box;
    use std::time::Instant;

    fn median(
        repeat: u32,
        mut run: impl FnMut(),
    ) -> f64 {
        let mut times = [0.0; 21];
        for time in &mut times {
            let start = Instant::now();
            for _ in 0..repeat {
                run();
            }
            *time = start.elapsed().as_secs_f64() * 1e6 / f64::from(repeat);
        }
        times.sort_by(f64::total_cmp);
        times[10]
    }

    let field = ConstantLorentzField::new([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]).unwrap();
    let tau = 8.0_f64;
    let time = tau + tau.powi(3) / 6.0;
    let exact = [
        tau.powi(2) / 2.0,
        -tau.powi(3) / 6.0,
        0.0,
        tau,
        -tau.powi(2) / 2.0,
        0.0,
    ];
    let error = |end: [f64; 6]| {
        end.into_iter()
            .zip(exact)
            .map(|(actual, reference)| (actual - reference).abs())
            .fold(0.0, f64::max)
    };
    let run_rk = |n| {
        rk4(black_box([0.0; 6]), black_box(time), n, |_, _| {
            ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0])
        })
    };
    let run_analytic = || {
        black_box(field)
            .observer_step(black_box([0.0; 3]), black_box(time))
            .unwrap()
    };
    let answer = run_analytic();
    let [x, y, z] = answer.displacement;
    let [px, py, pz] = answer.momentum;
    let analytic_error = error([x, y, z, px, py, pz]);
    let n = [128, 256, 512, 1_024, 2_048, 4_096, 8_192, 16_384]
        .into_iter()
        .find(|&n| error(run_rk(n)) < 1e-8)
        .unwrap();
    let lift = median(512, || {
        black_box(run_analytic());
    });
    let rk = median(4, || {
        black_box(run_rk(n));
    });
    println!(
        "analytic {lift:.3} us, max error {analytic_error:.3e}; RK4 {n} steps, {rk:.3} us, max error {:.3e}",
        error(run_rk(n))
    );
    assert!(analytic_error < 1e-8);
}

#[test]
fn invalid_inputs_and_cancellation_have_typed_errors() {
    use std::sync::Arc;
    use std::sync::atomic::AtomicBool;

    assert!(matches!(
        ConstantLorentzField::new([f64::NAN; 3], [0.0; 3]),
        Err(OrbitError::NonFiniteInput)
    ));
    let field = ConstantLorentzField::new([0.0; 3], [0.0; 3]).unwrap();
    assert_eq!(
        field.proper_step([0.0; 3], f64::INFINITY),
        Err(OrbitError::NonFiniteInput)
    );
    let _scope = rssn::cancellation::install(Arc::new(AtomicBool::new(true)));
    assert_eq!(
        field.observer_step([0.0; 3], 3.0),
        Err(OrbitError::Cancelled)
    );
}
