//! Fourier moments of the Legendre basis. All translations use the
//! original endpoint coordinates to retain precision far from the origin.

use num_complex::Complex64;

use super::Accumulator;
use super::Model;
use crate::kernels::dd::Cdd;
use crate::kernels::numeric_common::scaled_difference;

const fn rotate(z: Complex64) -> Complex64 {
    Complex64::new(-z.im, z.re)
}

pub(super) fn phase(
    omega: f64,
    x: f64,
) -> Result<Complex64, String> {
    let high = omega * x;
    if !high.is_finite() {
        return Err(format!("Filon phase ω x overflows at x={x}"));
    }
    // Preserve the phase of the exact product of the two supplied floats
    // even when a unit in the last place of high spans multiple periods.
    let low = omega.mul_add(x, -high);
    Ok(Complex64::from_polar(1.0, high) * Complex64::from_polar(1.0, low))
}

pub(super) fn boundary(
    accumulator: &mut Accumulator,
    previous: Complex64,
    current: Complex64,
    phasor: Complex64,
    omega: f64,
) -> Result<(), String> {
    if previous == current {
        return Ok(());
    }
    let scale = previous
        .re
        .abs()
        .max(previous.im.abs())
        .max(current.re.abs())
        .max(current.im.abs());
    let jump = Complex64::new(
        scaled_difference(previous.re, current.re, scale),
        scaled_difference(previous.im, current.im, scale),
    );
    let value = -rotate(jump * phasor) * omega.signum();
    accumulator.add(value, &[scale], &[omega.abs()])
}

// For 0 <= t < n, compute j_0(t),...,j_n(t) without propagating the
// dominant solution forward through the recessive regime. Above floor(t)
// store successive ratios, avoiding even transient overflow for tiny t.
// Below it, descend with arbitrary normalization, then anchor at whichever
// of j_0 or j_1 is larger. In the tail k >= 2n the continued-fraction map
// r -> t/(2k+1-t*r) contracts by <= 1/9 on [0,1]. Twenty-four extra
// levels there make initialization error smaller than machine epsilon.
fn spherical(
    t: f64,
    values: &mut [f64],
) {
    let n = values.len() - 1;
    if t == 0.0 {
        values.fill(0.0);
        values[0] = 1.0;
        return;
    }
    let turn = t as usize;
    let mut ratio = 0.0;
    for k in (turn + 1..=2 * n + 24).rev() {
        ratio = t / ((2 * k + 1) as f64 - t * ratio);
        if k <= n {
            values[k] = ratio;
        }
    }
    let (sin, cos) = t.sin_cos();
    let j0 = sin / t;
    if turn == 0 {
        values[0] = j0;
    } else {
        values[turn] = 1.0;
        for k in (1..=turn).rev() {
            values[k - 1] = (2 * k + 1) as f64 / t * values[k] - values[k + 1];
        }
        let j1 = (j0 - cos) / t;
        let factor = if j0.abs() >= j1.abs() {
            j0 / values[0]
        } else {
            j1 / values[1]
        };
        for value in &mut values[..=turn] {
            *value *= factor;
        }
    }
    for k in turn + 1..=n {
        let previous = values[k - 1];
        values[k] *= previous;
    }
}

/// Sum `2 h exp(i ω c) Σ c_k i^k j_k(z)`, where z = ω h.
pub(super) fn small(
    accumulator: &mut Accumulator,
    model: &Model,
    z: f64,
    left: Complex64,
    scratch: &mut Vec<f64>,
) -> Result<(), String> {
    if model.scale == 0.0 {
        return Ok(());
    }
    scratch.resize(model.coefficients.len(), 0.0);
    spherical(z.abs(), scratch);
    let mut sum = Cdd::default();
    let mut cycle = Complex64::ONE;
    for (&coefficient, &moment) in model.coefficients.iter().zip(scratch.iter()) {
        let term = coefficient * cycle * moment;
        sum += Cdd::new(term.re, term.im);
        cycle = rotate(cycle) * z.signum();
    }
    let center = left * Complex64::from_polar(1.0, z);
    let value = Complex64::new(sum.re.to_f64(), sum.im.to_f64()) * center;
    accumulator.add(value, &model.integral_factors(), &[])
}

// On oscillatory panels integrate by parts once before summing moments.
// Endpoint terms are grouped separately in physical coordinates. For the
// derivative integral use R_k = z exp(i ω c) i^k j_k(z), which is O(1)
// even when z is near the largest finite float. The recurrence is forward
// stable throughout the requested range k < degree <= |z|.
pub(super) fn large(
    accumulator: &mut Accumulator,
    model: &Model,
    omega: f64,
    z: f64,
    left: Complex64,
    right: Complex64,
) -> Result<(), String> {
    if model.scale == 0.0 {
        return Ok(());
    }
    let mut current = -rotate(right - left) * 0.5;
    let mut next = rotate(current / z - (right + left) * 0.5);
    let mut sum = Cdd::default();
    for (k, &coefficient) in model.derivative.iter().enumerate() {
        let term = coefficient * current;
        sum += Cdd::new(term.re, term.im);
        (current, next) = (next, current + rotate(next) * ((2 * k + 3) as f64 / z));
    }
    let value = rotate(Complex64::new(sum.re.to_f64(), sum.im.to_f64()));
    accumulator.add(value, &[2.0, model.scale], &[omega.abs(), z.abs()])
}
