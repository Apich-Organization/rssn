//! Fractional Fourier modes from reflection-reduced Harper operators.
//!
//! The cyclic shift plus its adjoint and the diagonal 2 cos(2πj/n) exchange
//! roles under the DFT. Their sum H therefore commutes with the DFT and
//! with its square, circular reflection. The constant shift -4I in the
//! usual S leaves all eigenvectors unchanged. In each parity space H is
//! irreducible tridiagonal, so every eigenvalue there is simple. Degenerate
//! eigenvalues across the two spaces never require cluster rotations.

#![allow(
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    reason = "parity blocks partition n samples and plan construction checked n squared"
)]

use std::f64::consts::FRAC_1_SQRT_2;
use std::f64::consts::SQRT_2;
use std::f64::consts::TAU;

use num_complex::Complex64;

use super::fractional_phase;
use crate::kernels::par;

/// The tridiagonal operator in the orthonormal basis of singletons and
/// normalized sums or differences of reflected samples.
struct Jacobi {
    diagonal: Vec<f64>,
    edge: Vec<f64>,
}

impl Jacobi {
    fn new(
        roots: &[Complex64],
        odd: bool,
    ) -> Self {
        let n = roots.len();
        let start = usize::from(odd);
        let len = if odd {
            (n - 1) / 2
        } else {
            n / 2 + 1
        };
        let mut diagonal: Vec<_> = roots[start..start + len]
            .iter()
            .map(|z| 2.0 * z.re)
            .collect();
        let mut edge = vec![1.0; len.saturating_sub(1)];
        if !n.is_multiple_of(2) {
            // The final pair are neighbors of one another on the cycle.
            diagonal[len - 1] += if odd { -1.0 } else { 1.0 };
        }
        if !odd {
            // Reflection fixes 0 and, for even n, n/2. For n=2 both shifts
            // go to the same neighbor, giving one edge with weight 2.
            edge[0] = if n == 2 { 2.0 } else { SQRT_2 };
            if n > 2 && n.is_multiple_of(2) {
                edge[len - 2] = SQRT_2;
            }
        }
        Self { diagonal, edge }
    }

    // Negative infinitesimal at a zero LDL pivot gives the right-hand
    // Sturm count. Edges are at most two, so their squared quotient fits.
    const fn pivot(x: f64) -> f64 {
        if x.abs() < f64::MIN_POSITIVE * 8.0 {
            -f64::MIN_POSITIVE * 8.0
        } else {
            x
        }
    }

    fn eigenvalue(
        &self,
        rank: usize,
    ) -> f64 {
        let target = self.diagonal.len() - rank;
        // ||H|| <= 4. A width of eight needs 56 halvings for absolute
        // accuracy below one binary64 epsilon, including at a zero mode.
        let (mut lo, mut hi) = (-4.0, 4.0);
        for _ in 0..56 {
            let shift = f64::midpoint(lo, hi);
            if shift <= lo || shift >= hi {
                break;
            }
            let mut pivot = Self::pivot(self.diagonal[0] - shift);
            let mut count = usize::from(pivot < 0.0);
            for (&d, &e) in self.diagonal[1..].iter().zip(&self.edge) {
                pivot = Self::pivot((d - shift) - e * e / pivot);
                count += usize::from(pivot < 0.0);
            }
            if count < target {
                lo = shift;
            } else {
                hi = shift;
            }
        }
        f64::midpoint(lo, hi)
    }

    /// Eliminate from both ends of H - λI. At each possible joining site
    /// the remaining scalar pivot is the residual for a vector pinned to
    /// one there. Minimize its magnitude, then back-substitute outwards.
    /// This avoids marching an unstable recurrence through a decaying tail.
    fn eigenvector(
        &self,
        rank: usize,
    ) -> Result<Vec<f64>, String> {
        crate::cancellation::checkpoint().map_err(|e| e.to_string())?;
        let lambda = self.eigenvalue(rank);
        let m = self.diagonal.len();
        let mut left = vec![0.0; m];
        let mut right = vec![0.0; m];
        let mut correction = 0.0;
        for i in 0..m - 1 {
            let ratio = -self.edge[i] / Self::pivot((self.diagonal[i] - lambda) + correction);
            left[i] = ratio;
            correction = self.edge[i] * ratio;
        }
        let mut twist = 0;
        let mut best = f64::INFINITY;
        correction = 0.0;
        for i in (0..m).rev() {
            let pivot = (self.diagonal[i] - lambda) + correction;
            let residual = if i == 0 {
                pivot
            } else {
                pivot + self.edge[i - 1] * left[i - 1]
            };
            if residual.abs() < best {
                twist = i;
                best = residual.abs();
            }
            if i > 0 {
                right[i] = -self.edge[i - 1] / Self::pivot(pivot);
                correction = self.edge[i - 1] * right[i];
            }
        }
        let mut vector = left;
        vector[twist] = 1.0;
        for i in (0..twist).rev() {
            let next = vector[i + 1];
            vector[i] *= next;
        }
        for i in twist + 1..m {
            vector[i] = right[i] * vector[i - 1];
        }
        let norm = vector.iter().map(|v| v * v).sum::<f64>().sqrt();
        for v in &mut vector {
            *v /= norm;
        }
        let error = (0..m)
            .map(|i| {
                let mut r = (self.diagonal[i] - lambda) * vector[i];
                if i > 0 {
                    r += self.edge[i - 1] * vector[i - 1];
                }
                if i + 1 < m {
                    r += self.edge[i] * vector[i + 1];
                }
                r * r
            })
            .sum::<f64>()
            .sqrt();
        if !error.is_finite() || error > 256.0 * f64::EPSILON * (m as f64).sqrt() {
            return Err(format!(
                "fractional Fourier eigenvector {rank} has residual {error}"
            ));
        }
        Ok(vector)
    }
}

#[derive(Clone, Debug)]
struct Mode {
    // Physical samples at j=0..floor(n/2) for even modes, 1..floor((n-1)/2) for odd.
    samples: Vec<f64>,
    index: usize,
}

const fn paired(
    j: usize,
    n: usize,
) -> bool {
    j != 0 && 2 * j != n
}

fn modes(
    roots: &[Complex64],
    odd: bool,
) -> Result<Vec<Mode>, String> {
    let n = roots.len();
    let start = usize::from(odd);
    let block = Jacobi::new(roots, odd);
    let mut modes = par::try_map_indexed(block.diagonal.len(), 48, |rank| {
        let mut samples = block.eigenvector(rank)?;
        let mut peak = 0;
        for i in 0..samples.len() {
            if paired(i + start, n) {
                samples[i] *= FRAC_1_SQRT_2;
            }
            if samples[i].abs() > samples[peak].abs() {
                peak = i;
            }
        }
        // Simplicity within a parity space makes this a DFT eigenvector.
        // One DFT row at the largest sample identifies its phase robustly.
        // Roots use positive angles, hence the odd sum gives i times the DFT.
        let value = samples
            .iter()
            .enumerate()
            .map(|(i, v)| {
                let j = i + start;
                let root = roots[(peak + start) * j % n];
                let weight = if odd { root.im } else { root.re };
                v * weight * if paired(j, n) { 2.0 } else { 1.0 }
            })
            .sum::<f64>()
            / (n as f64).sqrt();
        if !value.is_finite()
            || (value.abs() - samples[peak].abs()).abs() > 256.0 * f64::EPSILON * n as f64
        {
            return Err(format!(
                "fractional Fourier mode {rank} has inconsistent DFT phase"
            ));
        }
        let index = start + 2 * usize::from(value * samples[peak] < 0.0);
        Ok(Mode { samples, index })
    })?;
    // Within each DFT class the Hermite order follows decreasing eigenvalue.
    // Even lengths use 0..n-2 and n, skipping n-1.
    let mut next = [0, 1, 2, 3];
    for mode in &mut modes {
        let class = mode.index;
        mode.index = next[class];
        if mode.index > n || mode.index == n - usize::from(n.is_multiple_of(2)) {
            return Err("inconsistent fractional Fourier phase multiplicities".into());
        }
        next[class] += 4;
    }
    Ok(modes)
}

#[derive(Clone, Debug)]
pub(super) struct Basis {
    even: Vec<Mode>,
    odd: Vec<Mode>,
}

fn project(
    modes: &[Mode],
    signal: &[Complex64],
    order: f64,
) -> Vec<Complex64> {
    par::map_indexed(modes.len(), 256, |i| {
        let mode = &modes[i];
        let coefficient: Complex64 = signal.iter().zip(&mode.samples).map(|(x, &v)| x * v).sum();
        coefficient * fractional_phase(order, mode.index)
    })
}

fn synthesize(
    modes: &[Mode],
    coefficients: &[Complex64],
    out: &mut [Complex64],
) {
    const BLOCK: usize = 64;
    par::for_chunks_mut(out, BLOCK, 4, |i, chunk| {
        chunk.fill(Complex64::ZERO);
        for (mode, &coefficient) in modes.iter().zip(coefficients) {
            for (dst, &v) in chunk.iter_mut().zip(&mode.samples[i * BLOCK..]) {
                *dst += coefficient * v;
            }
        }
    });
}

/// Expand packed even/odd values in place. The odd block contains no fixed points.
fn unfold(
    even: &mut [Complex64],
    odd: &mut [Complex64],
) {
    odd.reverse();
    for (a, b) in even[1..].iter_mut().zip(odd.iter_mut().rev()) {
        (*a, *b) = (*a + *b, *a - *b);
    }
}

fn matrix_row(
    modes: &[Mode],
    phases: &[Complex64],
    index: usize,
    out: &mut [Complex64],
) {
    for (mode, &phase) in modes.iter().zip(phases) {
        let coefficient = phase * mode.samples[index];
        for (dst, &v) in out.iter_mut().zip(&mode.samples) {
            *dst += coefficient * v;
        }
    }
}

impl Basis {
    pub(super) fn new(n: usize) -> Result<Self, String> {
        crate::cancellation::checkpoint().map_err(|e| e.to_string())?;
        let roots: Vec<_> = (0..n)
            .map(|i| Complex64::from_polar(1.0, TAU * i as f64 / n as f64))
            .collect();
        Ok(Self {
            even: modes(&roots, false)?,
            odd: modes(&roots, true)?,
        })
    }

    pub(super) fn apply(
        &self,
        x: &[Complex64],
        order: f64,
    ) -> Vec<Complex64> {
        // The unnormalized sum and difference can overflow even when the
        // signal's Euclidean norm fits. For such inputs use an exact binary
        // scale with headroom for every partial projection and restore it
        // only after combining the two parity spaces.
        let scale = (4 * x.len().next_power_of_two()) as f64;
        let limit = f64::MAX / scale;
        let rescale = x.iter().any(|z| z.re.abs() > limit || z.im.abs() > limit);
        let mut output = if rescale {
            x.iter().map(|z| z / scale).collect()
        } else {
            x.to_vec()
        };
        let restore = if rescale {
            Some(scale)
        } else {
            crate::kernels::transforms::normalize_tiny_lane(&mut output)
        };
        let (even, odd) = output.split_at_mut(self.even.len());
        odd.reverse();
        for (a, b) in even[1..].iter_mut().zip(odd.iter_mut()) {
            (*a, *b) = (*a + *b, *a - *b);
        }
        let coefficients = project(&self.even, even, order);
        synthesize(&self.even, &coefficients, even);
        let coefficients = project(&self.odd, odd, order);
        synthesize(&self.odd, &coefficients, odd);
        unfold(even, odd);
        if let Some(scale) = restore {
            for z in &mut output {
                *z *= scale;
            }
        }
        output
    }

    pub(super) fn matrix(
        &self,
        n: usize,
        order: f64,
    ) -> Vec<Complex64> {
        let phases: Vec<_> = self
            .even
            .iter()
            .chain(&self.odd)
            .map(|mode| fractional_phase(order, mode.index))
            .collect();
        let (even_phases, odd_phases) = phases.split_at(self.even.len());
        let mut matrix = vec![Complex64::ZERO; n * n];
        // The matrix commutes with reflection. Build only representative rows,
        // reusing each row's second half for the odd contribution.
        let (top, bottom) = matrix.split_at_mut(self.even.len() * n);
        par::for_chunks_mut(top, n, 24, |i, row| {
            let (even, odd) = row.split_at_mut(self.even.len());
            matrix_row(&self.even, even_phases, i, even);
            if paired(i, n) {
                matrix_row(&self.odd, odd_phases, i - 1, odd);
            }
            unfold(even, odd);
        });
        par::for_chunks_mut(bottom, n, 128, |i, row| {
            let offset = (self.odd.len() - i) * n;
            row.copy_from_slice(&top[offset..offset + n]);
            row[1..].reverse();
        });
        matrix
    }
}

#[cfg(test)]
mod tests {
    use num_complex::Complex64;

    use crate::execution::with_scoped_pool;
    use crate::kernels::fft;
    use crate::kernels::wavelets::FrftPlan;

    #[test]
    fn reflection_blocks_recover_dft_and_repeated_fractional_orders() -> Result<(), String> {
        // Both reflection endpoints fixed, one fixed, and the doubled edge of n=2.
        for n in [2, 3, 4, 5, 6, 8, 15, 32, 63, 96, 101, 128] {
            let plan = FrftPlan::new(n)?;
            let x: Vec<_> = (0..n)
                .map(|j| Complex64::new((j as f64).cos(), ((j * j) as f64).sin()))
                .collect();
            let expected = fft::fft_norm(&x, fft::Norm::Unitary);
            let half = plan.transform(&x, 0.5)?;
            let actual = plan.transform(&half, 0.5)?;
            let matrix = plan.matrix(0.5)?;
            for ((a, b), (row, h)) in actual
                .iter()
                .zip(&expected)
                .zip(matrix.chunks_exact(n).zip(&half))
            {
                assert!((*a - *b).norm() < 5e-11, "n={n}");
                let value: Complex64 = row.iter().zip(&x).map(|(&w, &v)| w * v).sum();
                assert!((value - h).norm() < 5e-11, "n={n}");
            }
        }
        Ok(())
    }

    #[test]
    fn tiny_input_rounds_only_after_fractional_projection() -> Result<(), String> {
        let plan = FrftPlan::new(9)?;
        let x = (1..=9)
            .map(|i| Complex64::new(f64::from(i), -1.0))
            .collect::<Vec<_>>();
        let tiny = f64::from_bits(1);
        let scaled = x.iter().map(|z| *z * tiny).collect::<Vec<_>>();
        let reference = plan.transform(&x, 0.375)?;
        let actual = plan.transform(&scaled, 0.375)?;
        for (z, expected) in actual.into_iter().zip(reference) {
            assert_eq!(z, expected * tiny);
        }
        Ok(())
    }

    #[test]
    fn reflected_pair_can_sum_beyond_binary64_range() -> Result<(), String> {
        let plan = FrftPlan::new(3)?;
        let x = [
            Complex64::ZERO,
            Complex64::new(0.625, 0.0),
            Complex64::new(0.625, 0.0),
        ];
        let scaled = x.map(|z| z * f64::MAX);
        let expected = plan.transform(&x, 0.25)?;
        let observed = plan.transform(&scaled, 0.25)?;
        for (z, reference) in observed.into_iter().zip(expected) {
            assert!((z / f64::MAX - reference).norm() < 5e-14);
        }
        Ok(())
    }

    #[test]
    fn phase_order_and_matrix_are_thread_count_independent() -> Result<(), String> {
        let run = |threads| {
            with_scoped_pool(Some(threads), || {
                let plan = FrftPlan::new(103)?;
                let matrix = plan.matrix(-0.75)?;
                Ok::<_, String>(
                    matrix
                        .iter()
                        .map(|z| (z.re.to_bits(), z.im.to_bits()))
                        .collect::<Vec<_>>(),
                )
            })
        };
        assert_eq!(run(1)?, run(3)?);
        Ok(())
    }
}
