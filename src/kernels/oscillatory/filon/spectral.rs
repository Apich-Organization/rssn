//! Endpoint-constrained Lobatto projection and frequency-band discrepancy.

use std::f64::consts::PI;

use num_complex::Complex64;

use super::Interval;
use super::checkpoint;
use crate::kernels::dd::Cdd;
use crate::kernels::numeric_common::scale_product;

// The interior nodes are the roots of (1 - t²) P'_n. At each root,
// the Lobatto quadrature weight is 2 / [n(n+1) P_n(t)²]. Project only
// modes k >= 2. Modes 0 and 1 are determined from the endpoint values.
pub(super) struct Grid {
    degree: usize,
    interior: Vec<f64>,
    projection: Vec<f64>,
}

fn legendre(
    n: usize,
    t: f64,
) -> (f64, f64) {
    let (mut previous, mut current) = (1.0, t);
    for k in 2..=n {
        let k = k as f64;
        (previous, current) = (
            current,
            ((2.0 * k - 1.0) * t * current - (k - 1.0) * previous) / k,
        );
    }
    (previous, current)
}

fn root(
    n: usize,
    j: usize,
) -> Result<f64, String> {
    let mut t = (PI * j as f64 / n as f64).cos();
    for _ in 0..32 {
        let (previous, current) = legendre(n, t);
        // d(P_{n-1} - t P_n)/dt = -(n+1) P_n.
        let step = (previous / current - t) / (n + 1) as f64;
        t += step;
        if step.abs() <= 4.0 * f64::EPSILON && t > 0.0 && t < 1.0 {
            return Ok(t);
        }
    }
    Err(format!(
        "Filon Legendre–Lobatto node {j} of degree {n} did not converge"
    ))
}

impl Grid {
    pub(super) fn new(n: usize) -> Result<Self, String> {
        let mut interior = vec![0.0; n - 1];
        for j in 1..=(n - 1) / 2 {
            let t = root(n, j)?;
            interior[j - 1] = t;
            interior[n - 1 - j] = -t;
        }
        let mut projection = vec![0.0; (n - 1) * (n - 1)];
        for (j, &t) in interior.iter().enumerate() {
            checkpoint()?;
            let pn = legendre(n, t).1;
            let weight = 2.0 / ((n * (n + 1)) as f64 * pn * pn);
            let (mut previous, mut current) = (1.0, t);
            for k in 2..=n {
                let degree = k as f64;
                (previous, current) = (
                    current,
                    ((2.0 * degree - 1.0) * t * current - (degree - 1.0) * previous) / degree,
                );
                // Discrete squared norm of the last mode is 2/n, whereas
                // all lower modes have their continuous norms 2/(2k+1).
                let inverse_norm = if k == n {
                    0.5 * degree
                } else {
                    degree + 0.5
                };
                projection[(k - 2) * (n - 1) + j] = weight * current * inverse_norm;
            }
        }
        Ok(Self {
            degree: n,
            interior,
            projection,
        })
    }

    fn sample(
        &self,
        interval: Interval,
        amplitude: &mut dyn FnMut(f64) -> Result<Complex64, String>,
    ) -> Result<Vec<Complex64>, String> {
        let mut previous = interval.end;
        let mut values = Vec::with_capacity(self.interior.len());
        for &t in &self.interior {
            let x = if t == 0.0 {
                f64::midpoint(interval.start, interval.end)
            } else {
                interval.at(t)
            };
            if !(x > interval.start && x < previous) {
                return Err("Filon Lobatto nodes coincide at floating-point resolution".into());
            }
            values.push(amplitude(x)?);
            previous = x;
        }
        Ok(values)
    }

    fn project(
        &self,
        samples: &mut [Complex64],
        endpoints: [Complex64; 2],
        scale: f64,
    ) -> Vec<Complex64> {
        let mut coefficients = vec![Complex64::ZERO; self.degree + 1];
        if scale == 0.0 {
            return coefficients;
        }
        let [left, right] = endpoints.map(|value| value / scale);
        let mean = (left + right) * 0.5;
        let slope = (right - left) * 0.5;
        // Project after subtracting the endpoint line. Its residual
        // vanishes at both endpoints, so only interior samples contribute.
        for (value, &t) in samples.iter_mut().zip(&self.interior) {
            *value = *value / scale - (mean + slope * t);
        }
        let mut lower = [Cdd::new(mean.re, mean.im), Cdd::new(slope.re, slope.im)];
        for (index, row) in self.projection.chunks_exact(samples.len()).enumerate() {
            let mut sum = Cdd::default();
            for (&weight, &sample) in row.iter().zip(samples.iter()) {
                sum += Cdd::new(weight * sample.re, weight * sample.im);
            }
            let coefficient = Complex64::new(sum.re.to_f64(), sum.im.to_f64());
            coefficients[index + 2] = coefficient;
            lower[index % 2] -= Cdd::new(coefficient.re, coefficient.im);
        }
        for (target, value) in coefficients.iter_mut().zip(lower) {
            *target = Complex64::new(value.re.to_f64(), value.im.to_f64());
        }
        coefficients
    }
}

// P'_k = (2k-1) P_{k-1} + (2k-5) P_{k-3} + ... .
fn derivative(coefficients: &[Complex64]) -> Vec<Complex64> {
    let mut output = vec![Complex64::ZERO; coefficients.len() - 1];
    let mut suffix = [Complex64::ZERO; 2];
    for k in (0..output.len()).rev() {
        suffix[k % 2] += coefficients[k + 1];
        output[k] = suffix[k % 2] * (2 * k + 1) as f64;
    }
    output
}

fn rms(coefficients: &[Complex64]) -> f64 {
    coefficients
        .iter()
        .enumerate()
        .fold(0.0_f64, |norm, (k, value)| {
            norm.hypot(value.norm() / ((2 * k + 1) as f64).sqrt())
        })
}

fn endpoint_mean(coefficients: &[Complex64]) -> f64 {
    let mut parity = [Complex64::ZERO; 2];
    for (k, &value) in coefficients.iter().enumerate() {
        parity[k % 2] += value;
    }
    f64::midpoint(
        (parity[0] + parity[1]).norm(),
        (parity[0] - parity[1]).norm(),
    )
}

#[derive(Debug)]
pub(super) struct Model {
    // A subnormal width can be an odd multiple of the least positive
    // float. Precomputing its half would lose one quantum on restoration.
    extent: f64,
    half_factor: f64,
    pub(super) scale: f64,
    pub(super) coefficients: Vec<Complex64>,
    pub(super) derivative: Vec<Complex64>,
    pub(super) center: Option<Complex64>,
    discrepancy: [f64; 3],
}

impl Model {
    pub(super) const fn degree(&self) -> usize {
        self.derivative.len()
    }

    pub(super) fn fit(
        coarse: &Grid,
        fine: &Grid,
        interval: Interval,
        endpoints: [Complex64; 2],
        amplitude: &mut dyn FnMut(f64) -> Result<Complex64, String>,
    ) -> Result<Self, String> {
        let mut low = coarse.sample(interval, amplitude)?;
        let mut high = fine.sample(interval, amplitude)?;
        let center = if coarse.degree.is_multiple_of(2) {
            Some(low[coarse.degree / 2 - 1])
        } else {
            None
        };
        let scale = low
            .iter()
            .chain(&high)
            .chain(&endpoints)
            .fold(0.0_f64, |scale, value| {
                scale.max(value.re.abs()).max(value.im.abs())
            });
        let lower = coarse.project(&mut low, endpoints, scale);
        let coefficients = fine.project(&mut high, endpoints, scale);
        let mut residual = coefficients.clone();
        for (entry, coefficient) in residual.iter_mut().zip(lower) {
            *entry -= coefficient;
        }
        let first = derivative(&residual);
        let second = derivative(&first);
        let discrepancy = [
            rms(&residual),
            rms(&first),
            endpoint_mean(&first) + rms(&second),
        ];
        if discrepancy.iter().any(|entry| !entry.is_finite()) {
            return Err("Filon projection discrepancy is not finite".into());
        }
        Ok(Self {
            extent: interval.extent,
            half_factor: interval.half_factor,
            scale,
            derivative: derivative(&coefficients),
            coefficients,
            center,
            discrepancy,
        })
    }

    pub(super) fn scaled_frequency(
        &self,
        omega: f64,
    ) -> Result<f64, String> {
        scale_product(omega, &[self.extent, self.half_factor], &[])
            .map_err(|_| "Filon scaled frequency is not representable".into())
    }

    pub(super) const fn integral_factors(&self) -> [f64; 4] {
        [2.0, self.extent, self.half_factor, self.scale]
    }

    // R = p_fine - p_coarse vanishes at both endpoints. Cauchy–Schwarz
    // and 0, 1 or 2 integrations by parts give three upper bounds on
    // |∫ R exp(i z t) dt| / 2. Each decreases with |z|. Only the discrepancy
    // between interpolants is bounded; extrapolation to f is heuristic.
    pub(super) fn indicator(
        &self,
        abs_z: f64,
    ) -> (f64, f64) {
        if self.scale == 0.0 {
            return (0.0, 0.0);
        }
        let [mut discrepancy, first, second] = self.discrepancy;
        let n = self.degree() as f64;
        let mut noise = 8.0 * (n + 1.0) * f64::EPSILON;
        if abs_z > 0.0 {
            discrepancy = discrepancy.min(first / abs_z).min((second / abs_z) / abs_z);
            noise *= (n * n / abs_z).min(1.0);
        }
        // Restore physical units in the accumulator, just as for moments.
        (discrepancy + noise, noise)
    }
}
