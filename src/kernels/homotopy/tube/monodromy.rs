//! A full permutation of the start fiber after a closed parameter loop.
//!
//! Every lift can be computed without knowing the other lifts. A proposed
//! image is checked by one strict inclusion in an already proved uniqueness
//! slice. No comparison of every pair of endpoints is needed.

use super::Cx;
use super::PolyTerm;
use super::Problem;
use super::System;
use super::TubeEndpoint;
use super::TubeError;
use super::TubePath;
use super::contains;
use super::initial_box;
use super::lift;
use super::prepare_problem;
use super::replay;
use super::validate;
use crate::kernels::ball::Cball;
use crate::kernels::par;
use std::f64::consts::TAU;

/// Reason a global monodromy proof failed.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum MonodromyError {
    /// Invalid system, nonclosed polygon, or wrong number of paths.
    Invalid,
    /// Failed to generate or replay the lift from one start.
    Lift {
        /// Mixed-radix start index.
        start: usize,
        /// Local proof failure.
        cause: TubeError,
    },
    /// The proposed image of this start has no proved link.
    Unmatched(usize),
    /// The image of this start is out of range or already used.
    NotPermutation(usize),
}

/// A proposed monodromy permutation, indexed by total-degree starts.
///
/// Pass the original polygon and system to [`replay_permutation`] to check
/// the lifts, the links back to the start fiber, and bijectivity.
#[derive(Clone, Debug, PartialEq)]
pub struct Monodromy {
    /// `images[i]` is the proposed start index at the end of lift `i`.
    pub images: Vec<usize>,
    /// One proof per start, in start order.
    pub paths: Vec<TubePath>,
}

fn check_bijection(images: &[usize]) -> Result<(), MonodromyError> {
    let mut seen = vec![false; images.len()];
    for (i, &j) in images.iter().enumerate() {
        if j >= images.len() || seen[j] {
            return Err(MonodromyError::NotPermutation(i));
        }
        seen[j] = true;
    }
    Ok(())
}

impl Monodromy {
    /// Canonical cycle decomposition of the candidate permutation. Each
    /// cycle begins with its least index, and cycles follow increasing
    /// minima. This checks only the combinatorics. Use [`replay_permutation`]
    /// to establish that these cycles belong to the requested homotopy.
    ///
    /// # Errors
    /// Returns [`MonodromyError`] for empty or malformed permutations.
    pub fn cycles(&self) -> Result<Vec<Vec<usize>>, MonodromyError> {
        if self.images.is_empty() || self.images.len() != self.paths.len() {
            return Err(MonodromyError::Invalid);
        }
        check_bijection(&self.images)?;
        let mut visited = vec![false; self.images.len()];
        let mut cycles = Vec::new();
        for start in 0..self.images.len() {
            if visited[start] {
                continue;
            }
            let mut cycle = Vec::new();
            let mut j = start;
            while !visited[j] {
                visited[j] = true;
                cycle.push(j);
                j = self.images[j];
            }
            cycles.push(cycle);
        }
        Ok(cycles)
    }
}

/// A phase estimate proposes a digit. In particular, libm atan2 never
/// decides equality of two algebraic roots.
fn guess(
    pb: &Problem<Cx>,
    endpoint: &TubeEndpoint,
) -> usize {
    let base = endpoint.homogeneous[0].centre().arg();
    let mut stride = 1;
    let mut index = 0;
    for (&d, z) in pb.deg.iter().zip(endpoint.homogeneous.iter().skip(1)) {
        let phase = (z.centre().arg() - base).rem_euclid(TAU);
        let digit = (phase / TAU * f64::from(d)).round() as usize % d as usize;
        index += stride * digit;
        stride *= d as usize;
    }
    index
}

fn verify_image(
    pb: &Problem<Cx>,
    proof: &Monodromy,
    i: usize,
    exit: &TubeEndpoint,
) -> Result<(), MonodromyError> {
    let target = proof.images[i];
    let start = initial_box(pb, target).ok_or(MonodromyError::Unmatched(i))?;
    let last = proof.paths[i].steps.last().ok_or(MonodromyError::Invalid)?;
    // Both endpoints are at exactly t=0. Either inclusion proves that
    // both zeros are in one slice with a unique solution.
    if contains(&last.end, &last.radii, &start) {
        return Ok(());
    }
    let first = proof.paths[target]
        .steps
        .first()
        .ok_or(MonodromyError::Invalid)?;
    let center: Vec<_> = start.iter().map(Cball::centre).collect();
    if contains(&center, &first.radii, &exit.homogeneous) {
        return Ok(());
    }
    Err(MonodromyError::Unmatched(i))
}

fn setup(
    system: &[Vec<PolyTerm>],
    seed: u64,
    vertices: &[Cx],
) -> Result<(Problem<Cx>, usize), MonodromyError> {
    validate(vertices).map_err(|_| MonodromyError::Invalid)?;
    if vertices.last() != Some(&Cx::ZERO) {
        return Err(MonodromyError::Invalid);
    }
    prepare_problem(system, seed).map_err(|_| MonodromyError::Invalid)
}

/// Proves the complete permutation induced by a polygonal loop based at
/// zero.
///
/// Include the final zero in `vertices`. For example, traverse the
/// real approach to a square, the square itself, then the reverse approach.
/// The lifts run in parallel with `attempts` allowed per start. Retaining
/// all proofs costs space proportional to the total number of accepted
/// steps times the number of homogeneous coordinates.
///
/// # Errors
/// Returns [`MonodromyError`] if any lift, image link or permutation check
/// fails. The entire start fiber must be regular along the loop.
pub fn certify_permutation(
    system: &[Vec<PolyTerm>],
    seed: u64,
    vertices: &[Cx],
    attempts: usize,
) -> Result<Monodromy, MonodromyError> {
    let (pb, count) = setup(system, seed, vertices)?;
    let prepared = System::new(&pb);
    let results = par::try_map_indexed(count, super::super::PATH_GRAIN, |start| {
        lift(&prepared, start, vertices, attempts)
            .map_err(|cause| MonodromyError::Lift { start, cause })
    })?;
    let (paths, ends): (Vec<_>, Vec<_>) = results.into_iter().unzip();
    let images: Vec<_> = ends.iter().map(|end| guess(&pb, end)).collect();
    check_bijection(&images)?;
    let proof = Monodromy { images, paths };
    for (i, exit) in ends.iter().enumerate() {
        verify_image(&pb, &proof, i, exit)?;
    }
    Ok(proof)
}

/// Replays all continuous lifts and checks that every image belongs to
/// the stated start. No phase estimates or Newton corrections are used.
///
/// # Errors
/// Returns [`MonodromyError`] for invalid inputs or any failed proof.
pub fn replay_permutation(
    system: &[Vec<PolyTerm>],
    seed: u64,
    vertices: &[Cx],
    proof: &Monodromy,
) -> Result<(), MonodromyError> {
    let (pb, count) = setup(system, seed, vertices)?;
    if proof.images.len() != count || proof.paths.len() != count {
        return Err(MonodromyError::Invalid);
    }
    check_bijection(&proof.images)?;
    let prepared = System::new(&pb);
    // Verify every path's shape and both slices before reading another
    // path's radii for the cross-links.
    let exits = par::try_map_indexed(
        count,
        super::super::PATH_GRAIN,
        |start| -> Result<TubeEndpoint, MonodromyError> {
            let homogeneous = replay(&prepared, start, vertices, &proof.paths[start], usize::MAX)
                .map_err(|cause| MonodromyError::Lift { start, cause })?
                .pop()
                .ok_or(MonodromyError::Invalid)?;
            Ok(TubeEndpoint { homogeneous })
        },
    )?;
    for (i, exit) in exits.iter().enumerate() {
        verify_image(&pb, proof, i, exit)?;
    }
    Ok(())
}
