//! Candidate generation is deliberately separate from certification. A
//! tropical initialization or a failed iteration can propose bad disks,
//! but neither can contribute a single root to the reported count.

#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    clippy::single_call_fn,
    reason = "degrees are bounded at 256, hull and Jacobi indices refer to matching slices and only finite centers advance to the integer proof"
)]

use std::f64::consts::TAU;

use num_complex::Complex64;

use super::divide;
use super::eval_poly_and_deriv;
use super::exact_enclosure_coefficients;
use super::log2_magnitude;
use super::pellet::Polynomial;
use super::pellet::RootCountCertificate;
use super::pellet::checkpoint;
use super::trim_leading_zeros;
use crate::kernels::complex_ball::ComplexBall;
use crate::kernels::par;

/// Certified disjoint clusters. A cluster may contain coincident roots,
/// distinct nearby roots, or both. Its count includes multiplicities.
#[derive(Clone, Debug, PartialEq)]
pub struct RootClusterIsolation {
    /// Positive-count, pairwise disjoint disks in deterministic search order.
    pub clusters: Vec<RootCountCertificate>,
    /// Degree minus the certified count, including multiplicities.
    pub unresolved: usize,
}

impl RootClusterIsolation {
    /// Verify each count against the original polynomial, pairwise separation,
    /// and the number of unaccounted roots. A valid partial cover can have
    /// `unresolved > 0`.
    ///
    /// # Errors
    ///
    /// Returns an error for invalid coefficients or disk geometry, a degree
    /// above 256, or cancellation.
    pub fn verify(
        &self,
        coefficients: &[Complex64],
    ) -> Result<bool, String> {
        let polynomial = Polynomial::new(coefficients)?;
        let mut remaining = polynomial.degree();
        for (i, cluster) in self.clusters.iter().enumerate() {
            if cluster.count == 0
                || cluster.count > remaining
                || self.clusters[..i]
                    .iter()
                    .any(|other| other.disk.overlaps(&cluster.disk))
                || polynomial.count(cluster.disk, cluster.graeffe_steps)? != Some(*cluster)
            {
                return Ok(false);
            }
            remaining -= cluster.count;
        }
        Ok(self.unresolved == remaining)
    }
}

/// Isolate roots of a complex polynomial in certified disks of radius at most
/// `tolerance`.
///
/// Supply coefficients in ascending order. Multiplicities are counted even
/// when individual roots cannot be separated. A nonzero constant yields an
/// empty cover.
///
/// Starts one circle of approximations per edge of the upper Newton polygon
/// of the log-magnitudes, then performs simultaneous Jacobi–Aberth sweeps.
/// Unresolved mutual nearest neighbors are merged and recentered by Newton
/// on the derivative of order one less than their combined population.
/// Both iterative searches use at most `max_iterations` steps per solve.
/// Only strict Pellet–Graeffe counts enter the result. Inspect
/// [`RootClusterIsolation::unresolved`] for incomplete searches.
///
/// # Errors
///
/// Returns an error for a zero or nonfinite polynomial, degree above 256,
/// a zero iteration budget, a nonfinite or nonpositive tolerance, or
/// cancellation.
pub fn isolate_root_clusters_verified(
    coefficients: &[Complex64],
    max_iterations: usize,
    tolerance: f64,
) -> Result<RootClusterIsolation, String> {
    super::validate_iteration(max_iterations, tolerance)?;
    let coefficients = trim_leading_zeros(coefficients);
    let polynomial = Polynomial::new(coefficients)?;
    let degree = polynomial.degree();
    let zeros = coefficients
        .iter()
        .take_while(|&&c| c == Complex64::ZERO)
        .count();
    let mut groups = Vec::with_capacity(degree);
    if zeros > 0 {
        groups.push(Group {
            center: Complex64::ZERO,
            mass: zeros,
            examined: false,
        });
    }
    let rest = &coefficients[zeros..];
    if rest.len() > 1 {
        let seeds = jacobi_seeds(rest, max_iterations)?;
        groups.extend(seeds.into_iter().map(|center| {
            Group {
                center,
                mass: 1,
                examined: false,
            }
        }));
    }

    let mut report = RootClusterIsolation {
        clusters: Vec::new(),
        unresolved: degree,
    };
    while !groups.is_empty() {
        checkpoint()?;
        let candidates = candidate_counts(
            &polynomial,
            &groups,
            &report.clusters,
            max_iterations,
            tolerance,
        )?;
        let mut pending = Vec::new();
        // Keep this reduction ordered even when proof workers finish out
        // of order. An overlapping disk can never contribute another count.
        for (mut group, candidate) in groups.into_iter().zip(candidates) {
            if let Some(cluster) = candidate
                && cluster.count <= report.unresolved
                && report
                    .clusters
                    .iter()
                    .all(|other| !other.disk.overlaps(&cluster.disk))
            {
                report.unresolved -= cluster.count;
                report.clusters.push(cluster);
            } else {
                group.examined = true;
                pending.push(group);
            }
        }
        if pending.len() <= 1 {
            break;
        }
        groups = merge_neighbors(&pending);
    }
    checkpoint()?;
    Ok(report)
}

#[derive(Clone, Copy)]
struct Group {
    center: Complex64,
    mass: usize,
    examined: bool,
}

// A hull segment joining i to j gives j-i initial roots of a_i + a_j*z^(j-i).
// Work in log scale so even very widely separated radii can coexist.
fn polygon_seeds(coefficients: &[Complex64]) -> Vec<Complex64> {
    let mut hull: Vec<(usize, f64)> = Vec::new();
    for (j, &coefficient) in coefficients.iter().enumerate() {
        if coefficient == Complex64::ZERO {
            continue;
        }
        let y = log2_magnitude(coefficient);
        while let [.., (i, a), (k, b)] = *hull.as_slice() {
            if (b - a) * (j - k) as f64 > (y - b) * (k - i) as f64 {
                break;
            }
            hull.pop();
        }
        hull.push((j, y));
    }
    let mut roots = Vec::with_capacity(coefficients.len() - 1);
    for edge in hull.windows(2) {
        let (i, a) = edge[0];
        let (j, b) = edge[1];
        let length = (j - i) as f64;
        let radius = ((a - b) / length).exp2().clamp(f64::from_bits(1), f64::MAX);
        // Break symmetric cycles in the Jacobi map deterministically.
        let phase = (-coefficients[i]).arg() - coefficients[j].arg() + 0.137;
        for k in 0..j - i {
            roots.push(Complex64::from_polar(
                radius,
                (phase + TAU * k as f64) / length,
            ));
        }
    }
    roots
}

// For |z|>1 use q(u)=u^n p(1/u). Then p/p' = z q/(n q - u q').
// No growing powers of z are formed in either Horner pass.
fn newton_ratio(
    forward: &[Complex64],
    reverse: &[Complex64],
    z: Complex64,
) -> Complex64 {
    if z.norm() > 1.0 {
        let inverse = divide(Complex64::ONE, z);
        let (q, dq, _) = eval_poly_and_deriv::<1>(reverse, inverse);
        z * divide(q, q * (forward.len() - 1) as f64 - inverse * dq)
    } else {
        let (p, dp, _) = eval_poly_and_deriv::<1>(forward, z);
        divide(p, dp)
    }
}

fn jacobi_seeds(
    coefficients: &[Complex64],
    max_iterations: usize,
) -> Result<Vec<Complex64>, String> {
    let mut roots = polygon_seeds(coefficients);
    let scaled = exact_enclosure_coefficients(coefficients);
    let forward = scaled.as_deref().map_or(coefficients, Vec::as_slice);
    let reverse: Vec<_> = forward.iter().copied().rev().collect();
    let mut next = Vec::with_capacity(roots.len());
    for _ in 0..max_iterations {
        checkpoint()?;
        par::map_indexed_into(roots.len(), 64, &mut next, |i| {
            let z = roots[i];
            let w = newton_ratio(forward, &reverse, z);
            if !w.is_finite() || w == Complex64::ZERO {
                return z;
            }
            let mut interaction = Complex64::ZERO;
            for (j, &other) in roots.iter().enumerate() {
                if i != j && z != other {
                    interaction += divide(Complex64::ONE, z - other);
                }
            }
            let candidate = z - divide(w, Complex64::ONE - w * interaction);
            if candidate.is_finite() {
                candidate
            } else {
                z
            }
        });
        let converged = next
            .iter()
            .zip(&roots)
            .all(|(&a, &b)| (a - b).norm() <= 8.0 * f64::EPSILON * a.re.abs().max(a.im.abs()));
        std::mem::swap(&mut roots, &mut next);
        if converged {
            break;
        }
    }
    Ok(roots)
}

fn nearest(
    groups: &[Group],
    i: usize,
) -> Option<(usize, f64)> {
    let center = groups[i].center;
    groups
        .iter()
        .enumerate()
        .filter(|(j, _)| i != *j)
        .map(|(j, group)| (j, (center - group.center).norm()))
        .min_by(|a, b| a.1.total_cmp(&b.1).then(a.0.cmp(&b.0)))
}

fn merge_neighbors(groups: &[Group]) -> Vec<Group> {
    // With symmetric distances and lowest-index ties a globally closest
    // lexicographically first pair is always mutual, so each pass shrinks.
    let neighbors: Vec<_> = (0..groups.len())
        .map(|i| nearest(groups, i).map(|p| p.0))
        .collect();
    let mut next = Vec::with_capacity(groups.len());
    for (i, &left) in groups.iter().enumerate() {
        if let Some(j) = neighbors[i]
            && neighbors[j] == Some(i)
        {
            if i < j {
                let right = groups[j];
                let mass = left.mass + right.mass;
                let weight = right.mass as f64 / mass as f64;
                let average = left.center * (1.0 - weight) + right.center * weight;
                // With extreme same-sign coordinates even a convex sum can
                // round up to infinity. A midpoint still gives a finite seed.
                let center = if average.is_finite() {
                    average
                } else {
                    Complex64::new(
                        f64::midpoint(left.center.re, right.center.re),
                        f64::midpoint(left.center.im, right.center.im),
                    )
                };
                next.push(Group {
                    center,
                    mass,
                    examined: false,
                });
            }
        } else {
            next.push(left);
        }
    }
    next
}

fn candidate_counts(
    polynomial: &Polynomial,
    groups: &[Group],
    accepted: &[RootCountCertificate],
    max_iterations: usize,
    tolerance: f64,
) -> Result<Vec<Option<RootCountCertificate>>, String> {
    // Refinement only needs two Taylor coefficients per proposed center.
    // Once centers are fixed, account for the actual denominator exponents
    // when scheduling dense shifts. The batches bound simultaneous live
    // coefficient payloads even when the host has a large worker pool.
    let proposals = par::try_map_indexed(groups.len(), 8, |index| {
        let group = groups[index];
        if group.examined {
            return Ok(None);
        }
        let mut spacing = nearest(groups, index).map_or(f64::INFINITY, |p| p.1);
        for known in accepted {
            spacing = spacing.min((group.center - known.disk.mid).norm() - known.disk.rad);
        }
        if spacing <= 0.0 {
            return Ok(None);
        }
        propose(polynomial, group, spacing, max_iterations, tolerance).map(Some)
    })?;
    let mut results = Vec::with_capacity(groups.len());
    while results.len() < proposals.len() {
        let start = results.len();
        let mut end = start;
        let mut bytes = 0;
        for proposal in &proposals[start..] {
            bytes += proposal.map_or(0, |disk| polynomial.shift_bytes(disk));
            if bytes > 64 * 1024 * 1024 && end > start {
                break;
            }
            end += 1;
        }
        let proofs = par::try_map_indexed(end - start, 4, |i| -> Result<_, String> {
            let Some(disk) = proposals[start + i] else {
                return Ok(None);
            };
            // Squaring 16 times raises a root's modulus to the power 65536.
            // Standalone counting exposes the budget to the caller.
            let proof = polynomial.count(disk, 16)?;
            Ok(proof.filter(|certificate| certificate.count == groups[start + i].mass))
        })?;
        results.extend(proofs);
    }
    Ok(results)
}

fn propose(
    polynomial: &Polynomial,
    group: Group,
    spacing: f64,
    max_iterations: usize,
    tolerance: f64,
) -> Result<ComplexBall, String> {
    let radius = tolerance.min((0.375 * spacing).max(f64::from_bits(1)));
    let mut center = group.center;
    let mut previous = None;
    let derivative = polynomial.derivative(group.mass - 1);
    for _ in 0..max_iterations {
        let Some(next) = derivative.refine(center)? else {
            break;
        };
        // Keep a Newton step from switching to a neighboring population.
        if (next - group.center).norm() > 0.5 * spacing || previous == Some(next) {
            break;
        }
        let step = (next - center).norm();
        previous = Some(center);
        center = next;
        // For clusters continue until the last representable step. This
        // lets the exact Taylor shift detect coincident dyadic roots.
        if group.mass == 1 && step <= radius * 0.0625 {
            break;
        }
    }
    Ok(ComplexBall {
        mid: center,
        rad: radius,
    })
}
