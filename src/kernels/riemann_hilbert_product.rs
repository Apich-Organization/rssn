//! Cauchy product integration for the polynomial on a Gauss–Legendre grid.
//!
//! For cardinal function `L_j`, its half-normalized Cauchy integral is
//! `(w_j / 2 + Q_n(z) / P'_n(x_j)) / (z - x_j)`. The removable singularity at
//! a node is evaluated in the Legendre basis. The derivative comes from the
//! Gauss weight and has alternating sign on the sorted grid.

use super::Matrix2;
use super::MatrixRhSolution;
use super::complex_quotient;
use num_complex::Complex64;
use std::f64::consts::FRAC_1_PI;

#[allow(
    clippy::single_call_fn,
    reason = "separates the branch-sensitive logarithm from the recurrence"
)]
fn q_zero(z: Complex64) -> Complex64 {
    if z.norm() < 2.0 {
        let plus = Complex64::new(z.re + 1.0, z.im);
        let minus = Complex64::new(z.re - 1.0, z.im);
        return (plus.ln() - minus.ln()) * 0.5;
    }
    // atanh(1/z), evaluated without subtracting logarithms at infinity.
    let u = complex_quotient(Complex64::ONE, z);
    let square = u * u;
    let mut polynomial = Complex64::ZERO;
    for term in (0..=26).rev() {
        polynomial = polynomial * square + 1.0 / f64::from(2 * term + 1);
    }
    u * polynomial
}

#[allow(
    clippy::single_call_fn,
    reason = "isolates the two stable recurrence directions"
)]
fn q_moments(
    z: Complex64,
    n: usize,
) -> Vec<Complex64> {
    let q0 = q_zero(z);
    // The ellipse through z has semimajor axis (|z-1| + |z+1|)/2.
    // The exterior solution Q is recessive, so use normalized backward
    // ratios before the complementary P solution can amplify roundoff.
    let log_radius = if z.norm() < 2.0 {
        f64::midpoint((z - 1.0).norm(), (z + 1.0).norm())
            .max(1.0)
            .acosh()
    } else {
        1.0
    };
    let mut moments = vec![Complex64::ZERO; n + 1];
    if n as f64 * log_radius <= 2.0 {
        moments[0] = q0;
        moments[1] = z * q0 - 1.0;
        for degree in 1..n {
            let k = degree as f64;
            moments[degree + 1] =
                (z * moments[degree] * (2.0 * k + 1.0) - moments[degree - 1] * k) / (k + 1.0);
        }
    } else {
        // The tail error decays at rate rho^(-2) per backward step. The
        // extra terms exceed binary64 accuracy at the switching ellipse.
        let limit = n + (24.0 / log_radius).ceil() as usize + 12;
        let mut next = Complex64::ZERO;
        for degree in (1..=limit).rev() {
            let k = degree as f64;
            let scale = 2.0 * k + 1.0;
            next = complex_quotient(
                Complex64::new(k / scale, 0.0),
                z - next * ((k + 1.0) / scale),
            );
            if degree <= n {
                moments[degree] = next;
            }
        }
        moments[0] = q0;
        let mut value = q0;
        for ratio in &mut moments[1..] {
            value *= *ratio;
            *ratio = value;
        }
    }
    moments
}

#[allow(
    clippy::single_call_fn,
    reason = "uses the Legendre expansion at the removable singularity"
)]
fn cardinal_at_pole(
    node: f64,
    weight: f64,
    moments: &[Complex64],
) -> Complex64 {
    let mut result = moments[0] * 0.5;
    let mut previous = 1.0;
    let mut current = node;
    // Sum w_j (k + 1/2) P_k(x_j) Q_k(z), through degree n-1.
    for (degree, &moment) in moments[1..moments.len() - 1].iter().enumerate() {
        let k = (degree + 1) as f64;
        result += moment * ((k + 0.5) * current);
        (previous, current) = (
            current,
            ((2.0 * k + 1.0) * node * current - k * previous) / (k + 1.0),
        );
    }
    result * weight
}

pub(super) fn eval(
    solution: &MatrixRhSolution,
    z: Complex64,
) -> Option<Matrix2> {
    let n = solution.nodes.len();
    if !(1..=256).contains(&n) || !z.is_finite() || z.im == 0.0 && z.re.abs() <= 1.0 {
        return None;
    }
    let grid = super::super::reuse::global_pool().gauss_legendre_rule(n);
    // Portable records also admit arbitrary quadrature grids. Their supplied
    // nodes and weights still define their legacy evaluation.
    let agrees = |actual: &[f64], expected: &[f64]| {
        actual.len() == expected.len()
            && actual.iter().zip(expected).all(|(&actual, &expected)| {
                (actual - expected).abs() <= 8.0 * f64::EPSILON * expected.abs()
            })
    };
    if !agrees(&solution.nodes, &grid.0) || !agrees(&solution.weights, &grid.1) {
        return None;
    }
    let moments = q_moments(z, n);
    let mut total = Matrix2::zero();
    for (index, ((&node, &weight), &density)) in solution
        .nodes
        .iter()
        .zip(&solution.weights)
        .zip(&solution.density)
        .enumerate()
    {
        let displacement = z - node;
        let characteristic_spacing = ((1.0 - node) * (1.0 + node)).sqrt() / n as f64;
        let integral = if displacement.norm() <= 0.25 * characteristic_spacing {
            cardinal_at_pole(node, weight, &moments)
        } else {
            let derivative_inverse = (0.5 * weight * (1.0 - node) * (1.0 + node)).sqrt();
            let signed = if (n - 1 - index).is_multiple_of(2) {
                derivative_inverse
            } else {
                -derivative_inverse
            };
            complex_quotient(moments[n] * signed + 0.5 * weight, displacement)
        };
        total = total.add(density.scale(integral));
    }
    Some(Matrix2::identity().add(total.scale(Complex64::new(0.0, FRAC_1_PI))))
}
