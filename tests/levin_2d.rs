//! Closed-form and independently discretized checks of the public entry point.

use std::cell::Cell;
use std::hint::black_box;
use std::sync::Arc;
use std::sync::atomic::AtomicBool;
use std::time::Instant;

use num_complex::Complex64;
use rssn::kernels::oscillatory::Levin2dOptions;
use rssn::kernels::oscillatory::levin_2d;
use rssn::kernels::quadrature::gauss_legendre_rule;

const SQUARE: [[f64; 2]; 2] = [[-1.0, 1.0]; 2];
const SADDLE_REFERENCES: [(f64, f64); 5] = [
    (16.0, 0.407_825_567_067_508_2),
    (64.0, 0.097_778_265_638_251_91),
    (256.0, 0.024_546_359_375_273_247),
    (1024.0, 0.006_132_157_294_158_281),
    (4096.0, 0.001_533_789_136_221_520_4),
];

#[test]
fn nonseparable_phase_with_an_interior_saddle_matches_sine_integral() {
    // Integrating exp(i*w*x*y) analytically gives 4 Si(w)/w.
    // Values from the alternating Taylor series with up to 2050 decimal digits.
    for (w, expected) in SADDLE_REFERENCES {
        let options = Levin2dOptions {
            tolerance: 2e-9,
            ..Levin2dOptions::default()
        };
        let result = levin_2d(
            &|_, _| Complex64::ONE,
            &|x, y| [w * x * y, w * y, w * x],
            SQUARE,
            options,
        )
        .unwrap_or_else(|error| panic!("frequency {w}: {error}"));
        let error = (Complex64::new(result.re, result.im) - expected).norm();
        assert!(
            error <= options.tolerance,
            "frequency {w}: {result:?}, expected {expected}"
        );
        assert!(result.error <= options.tolerance);
        println!(
            "saddle w={w}, absolute error={error:.3e}, reported estimate={:.3e}",
            result.error
        );
    }
}

#[test]
fn zero_phase_complex_values_preserve_rectangle_orientation() {
    let value = levin_2d(
        &|x, y| Complex64::new(x * y, x + y),
        &|_, _| [0.0; 3],
        [[2.0, 0.0], [-1.0, 3.0]],
        Levin2dOptions::default(),
    )
    .unwrap();
    assert!((Complex64::new(value.re, value.im) - Complex64::new(-8.0, -16.0)).norm() < 1e-12);
    let empty = levin_2d(
        &|_, _| panic!("empty rectangles cannot sample the amplitude"),
        &|_, _| panic!("empty rectangles cannot sample the phase"),
        [[2.0, 2.0], [-1.0, 3.0]],
        Levin2dOptions::default(),
    )
    .unwrap();
    assert_eq!((empty.re, empty.im, empty.error), (0.0, 0.0, 0.0));
}

#[test]
fn direct_panels_preserve_representable_products_of_disparate_scales() {
    for (amplitude, bounds, expected) in [
        (1e-250, [[0.0, 1e-150], [0.0, 1e300]], 1e-100_f64),
        (1e308, [[0.125, 0.0], [0.0, 0.125]], -1.5625e306_f64),
    ] {
        let result = levin_2d(
            &|_, _| Complex64::new(amplitude, -amplitude),
            &|_, _| [0.0; 3],
            bounds,
            Levin2dOptions {
                tolerance: 1e-12 * expected.abs(),
                ..Levin2dOptions::default()
            },
        )
        .unwrap();
        assert!((result.re / expected - 1.0).abs() < 1e-13);
        assert!((result.im / expected + 1.0).abs() < 1e-13);
    }
    let mixed = levin_2d(
        &|_, _| Complex64::new(1e300, 1e-100),
        &|_, _| [0.0; 3],
        [[0.0, 1.0]; 2],
        Levin2dOptions {
            tolerance: 1e287,
            ..Levin2dOptions::default()
        },
    )
    .unwrap();
    assert!((mixed.re / 1e300 - 1.0).abs() < 1e-13);
    assert!((mixed.im / 1e-100 - 1.0).abs() < 1e-13);
}

#[test]
fn invalid_samples_and_exhaustion_are_reported() {
    let invalid = levin_2d(
        &|_, _| Complex64::ONE,
        &|_, _| [f64::NAN, 0.0, 0.0],
        SQUARE,
        Levin2dOptions::default(),
    );
    assert!(invalid.unwrap_err().contains("finite"));
    let limited = levin_2d(
        &|_, _| Complex64::ONE,
        &|x, y| [64.0 * x * y, 64.0 * y, 64.0 * x],
        SQUARE,
        Levin2dOptions {
            max_panels: 5,
            ..Levin2dOptions::default()
        },
    );
    assert!(limited.unwrap_err().contains("budget"));
}

#[test]
fn host_cancellation_precedes_sampling() {
    let _guard = rssn::cancellation::install(Arc::new(AtomicBool::new(true)));
    let result = levin_2d(
        &|_, _| panic!("cancelled computation sampled the amplitude"),
        &|_, _| panic!("cancelled computation sampled the phase"),
        SQUARE,
        Levin2dOptions::default(),
    );
    assert!(result.unwrap_err().contains("cancelled"));
}

fn sample_amplitude(
    x: f64,
    y: f64,
) -> Complex64 {
    Complex64::new(1.0, 0.1 * y) / (1.0 + 0.25 * x * y)
}

fn sample_phase(
    x: f64,
    y: f64,
    frequency: f64,
) -> [f64; 3] {
    [
        frequency * (x + y + 0.25 * x * y),
        frequency * (1.0 + 0.25 * y),
        frequency * (1.0 + 0.25 * x),
    ]
}

fn tensor_gauss(
    rule: &[(f64, f64)],
    integrand: impl Fn(f64, f64) -> Complex64,
) -> Complex64 {
    rule.iter()
        .map(|&(y, wy)| {
            let row: Complex64 = rule.iter().map(|&(x, wx)| wx * integrand(x, y)).sum();
            row * wy
        })
        .sum()
}

fn gauss_rule(n: usize) -> Vec<(f64, f64)> {
    let (nodes, weights) = gauss_legendre_rule(n);
    nodes.into_iter().zip(weights).collect()
}

#[test]
fn complex_amplitude_and_coupled_nonstationary_phase_match_direct_quadrature() {
    for frequency in [3.0, 16.0, 96.0] {
        let direct = |x, y| {
            sample_amplitude(x, y) * Complex64::from_polar(1.0, sample_phase(x, y, frequency)[0])
        };
        let reference = tensor_gauss(&gauss_rule(192), direct);
        assert!((tensor_gauss(&gauss_rule(224), direct) - reference).norm() < 1e-13);
        let actual = levin_2d(
            &sample_amplitude,
            &|x, y| sample_phase(x, y, frequency),
            SQUARE,
            Levin2dOptions::default(),
        )
        .unwrap();
        assert!(
            (Complex64::new(actual.re, actual.im) - reference).norm() <= 1e-10,
            "{frequency}: {actual:?}, {reference}"
        );
        let swapped = levin_2d(
            &|x, y| sample_amplitude(y, x),
            &|x, y| {
                let [a, dx, dy] = sample_phase(y, x, frequency);
                [a, dy, dx]
            },
            [[1.0, -1.0], [-1.0, 1.0]],
            Levin2dOptions::default(),
        )
        .unwrap();
        assert!((Complex64::new(swapped.re, swapped.im) + reference).norm() <= 1e-10);
    }
}

#[test]
fn tangential_stationary_points_on_both_edges_use_boundary_refinement() {
    let frequency = 40.0;
    let phase = |x: f64, y: f64| {
        let factor = 3.0 + y * y;
        [
            frequency * x * factor,
            frequency * factor,
            2.0 * frequency * x * y,
        ]
    };
    let direct = |x, y| sample_amplitude(x, y) * Complex64::from_polar(1.0, phase(x, y)[0]);
    let reference = tensor_gauss(&gauss_rule(192), direct);
    assert!((tensor_gauss(&gauss_rule(224), direct) - reference).norm() < 1e-13);
    for transpose in [false, true] {
        let coordinates = |x, y| if transpose { (y, x) } else { (x, y) };
        let amplitude = |x, y| {
            let (x, y) = coordinates(x, y);
            sample_amplitude(x, y)
        };
        let mapped_phase = |x, y| {
            let (x, y) = coordinates(x, y);
            let [angle, dx, dy] = phase(x, y);
            if transpose {
                [angle, dy, dx]
            } else {
                [angle, dx, dy]
            }
        };
        let value = levin_2d(&amplitude, &mapped_phase, SQUARE, Levin2dOptions::default()).unwrap();
        assert!((Complex64::new(value.re, value.im) - reference).norm() < 1e-10);
    }
}

fn median_micros<T>(mut run: impl FnMut() -> T) -> f64 {
    black_box(run());
    let mut samples = [0.0; 9];
    for sample in &mut samples {
        let start = Instant::now();
        black_box(run());
        *sample = start.elapsed().as_secs_f64() * 1e6;
    }
    samples.sort_by(f64::total_cmp);
    samples[samples.len() / 2]
}

/// Compares one-shot Levin integration with a supplied-node tensor Gauss rule.
/// An independently converged, higher-order rule supplies the reference.
#[test]
#[ignore = "manual performance comparison; run with a nonzero optimization level"]
fn benchmark_against_tensor_gauss() {
    for (frequency, orders) in [
        (128.0, [128, 176, 208]),
        (512.0, [432, 512, 544]),
        (2048.0, [1440, 1600, 1696]),
    ] {
        let amplitude_calls = Cell::new(0);
        let phase_calls = Cell::new(0);
        let amplitude = |x, y| {
            amplitude_calls.set(amplitude_calls.get() + 1);
            sample_amplitude(x, y)
        };
        let phase = |x, y| {
            phase_calls.set(phase_calls.get() + 1);
            sample_phase(x, y, frequency)
        };
        let direct = |x, y| {
            sample_amplitude(x, y) * Complex64::from_polar(1.0, sample_phase(x, y, frequency)[0])
        };
        let a = tensor_gauss(&gauss_rule(orders[1]), direct);
        let reference = tensor_gauss(&gauss_rule(orders[2]), direct);
        assert!(
            (a - reference).norm() < 5e-13,
            "{frequency}: baseline convergence {a}, {reference}"
        );
        let candidate_rule = gauss_rule(orders[0]);
        let baseline_error = (tensor_gauss(&candidate_rule, direct) - reference).norm();
        let options = Levin2dOptions::default();
        let got = levin_2d(&amplitude, &phase, SQUARE, options).unwrap();
        let levin_amplitude = amplitude_calls.get();
        let levin_phase = phase_calls.get();
        let levin_error = (Complex64::new(got.re, got.im) - reference).norm();
        assert!(
            levin_error <= 1e-10 && baseline_error <= 1e-10,
            "{frequency}: baseline error {baseline_error:e}, Levin error {levin_error:e}"
        );
        let levin_us = median_micros(|| {
            levin_2d(
                &sample_amplitude,
                &|x, y| sample_phase(x, y, frequency),
                SQUARE,
                options,
            )
            .unwrap()
        });
        let baseline_us = median_micros(|| tensor_gauss(&candidate_rule, direct));
        println!(
            "{frequency:>4}, reference={reference:.16e}, levin_error={levin_error:.3e}, gauss_error={baseline_error:.3e}, levin_amp={levin_amplitude}, levin_phase={levin_phase}, gauss_amp={}, levin_us={levin_us:.1}, gauss_us={baseline_us:.1}",
            candidate_rule.len().pow(2)
        );
    }
}

#[test]
#[ignore = "manual performance comparison at a stationary point"]
fn benchmark_saddle_against_tensor_gauss() {
    let options = Levin2dOptions {
        tolerance: 2e-9,
        ..Levin2dOptions::default()
    };
    for ((w, reference), order) in SADDLE_REFERENCES.into_iter().skip(3).zip([576, 2208]) {
        let direct = |x, y| Complex64::from_polar(1.0, w * x * y);
        let rule = gauss_rule(order);
        let candidate = || {
            levin_2d(
                &|_, _| Complex64::ONE,
                &|x, y| [w * x * y, w * y, w * x],
                SQUARE,
                options,
            )
            .unwrap()
        };
        let actual = candidate();
        let levin_error = (Complex64::new(actual.re, actual.im) - reference).norm();
        let gauss_error = (tensor_gauss(&rule, direct) - reference).norm();
        assert!(levin_error < options.tolerance && gauss_error < options.tolerance);
        let levin_us = median_micros(candidate);
        let gauss_us = median_micros(|| tensor_gauss(&rule, direct));
        println!(
            "saddle {w:>4}, levin_error={levin_error:.3e}, gauss_error={gauss_error:.3e}, levin_us={levin_us:.1}, gauss_us={gauss_us:.1}"
        );
    }
}
