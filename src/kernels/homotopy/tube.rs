//! Certified continuous lifting and monodromy of projective homotopies.
//!
//! [`certify_path`] lifts a polygon beginning at zero in the complex parameter
//! plane. The homotopy, random patch, and order of start solutions are the
//! ones used by [`super::homotopy_solve`]. Each step is an interval proof
//! for *every* parameter in a closed subinterval. Neighboring steps must
//! contain the same zero at their common parameter. A failed proof never
//! advances the tracker.
//!
//! [`certify_cycle`] proves a first return of one branch around a specified
//! square surrounding the target. It makes no assumption that the interior
//! of the square has just one critical value. It is not a multiplicity test.
//!
//! [`certify_permutation`] lifts one closed loop from every start in
//! parallel to derive the entire monodromy permutation and its cycles.
//! [`action::LoopFamily`] combines checked loops, extracting symmetric and
//! alternating normal factors before an exact quotient computation.
//!
//! All homotopy coefficients (including the generated gamma and patch)
//! denote exact binary64 numbers. The proof uses outward-rounded arithmetic
//! on their products, including products with the parameter. Floating-point
//! prediction and matrix inversion are untrusted proposals. Replay checks
//! the proofs in parallel without running the predictor.

pub mod action;
mod model;
mod monodromy;
pub use monodromy::Monodromy;
pub use monodromy::MonodromyError;
pub use monodromy::certify_permutation;
pub use monodromy::replay_permutation;
mod operator;
#[cfg(test)]
mod tests;

use super::Cx;
use super::Evaluation;
use super::PolyTerm;
use super::Problem;
use super::csolve;
use super::inverse;
use super::max_norm;
use super::prepare_problem;
use crate::kernels::ball::Cball;
use crate::kernels::par;
use model::initial_box;
use operator::Slab;
use operator::System;
use operator::contains;

/// Failure of the continuation or proof checker. Failure to validate a tube
/// is inconclusive about the existence of the underlying mathematical path.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum TubeError {
    /// Invalid system, start index, polygon, radius or cycle limit.
    Invalid,
    /// The projective start could not be separated from the patch pole.
    Start,
    /// The user-specified step-attempt budget ran out.
    Budget {
        /// Zero-based index of the unfinished edge.
        edge: usize,
        /// Last proved fraction of that edge.
        fraction: f64,
    },
    /// Subdivision can no longer make progress in binary64.
    Resolution {
        /// Zero-based index of the unfinished edge.
        edge: usize,
        /// Last proved fraction of that edge.
        fraction: f64,
    },
    /// Malformed certificate or an unproved contraction or link, indexed
    /// by step. A missing final step is indexed by the length of the list.
    Rejected(usize),
    /// Return and non-return are both inconclusive on this turn.
    AmbiguousReturn(usize),
    /// No return within the specified number of turns.
    NoReturn(usize),
    /// Current execution scope requested cancellation.
    Cancelled,
}

/// An untrusted proposal for one closed section of the path.
///
/// The left
/// center is the previous step's `end`, or the center of the initial box.
/// The moving center is the componentwise interpolating quadratic at
/// normalized times -1, 0, 1. Its coefficients are interpreted exactly.
#[derive(Clone, Debug, PartialEq)]
pub struct TubeStep {
    /// Zero-based edge, starting with the edge from zero to the first vertex.
    pub edge: usize,
    /// Right endpoint in edge coordinates. Fractions increase to exactly 1.
    pub fraction: f64,
    /// Homogeneous center at the middle of the step.
    pub middle: Vec<Cx>,
    /// Homogeneous center at the end of the step.
    pub end: Vec<Cx>,
    /// Half-widths of the moving complex squares, one per coordinate.
    pub radii: Vec<f64>,
}

/// A proposed lift. Pass the original system, seed, index and polygon to
/// [`replay_path`] to check this independent of the search procedure.
#[derive(Clone, Debug, PartialEq)]
pub struct TubePath {
    /// Consecutive sections, in traversal order.
    pub steps: Vec<TubeStep>,
}

/// Result of a single attempted lift, including its replayable proof.
pub type LiftResult = Result<(TubePath, TubeEndpoint), TubeError>;

/// Certified endpoint in the random affine patch.
#[derive(Clone, Debug, PartialEq)]
pub struct TubeEndpoint {
    /// Complex rectangles around `(X₀,...,Xₙ)`.
    pub homogeneous: Vec<Cball>,
}

impl TubeEndpoint {
    /// Affine enclosures when the leading coordinate separates from zero
    /// and all divisions stay finite. `None` does not prove infinity.
    #[must_use]
    pub fn affine(&self) -> Option<Vec<Cball>> {
        let (den, coords) = self.homogeneous.split_first()?;
        if coords.is_empty()
            || self
                .homogeneous
                .iter()
                .any(|b| !b.is_finite() || b.re.lo > b.re.hi || b.im.lo > b.im.hi)
        {
            return None;
        }
        coords
            .iter()
            .map(|z| z.div(den).filter(Cball::is_finite))
            .collect()
    }
}

/// First-return certificate on the repeated square specified by the caller.
#[derive(Clone, Debug, PartialEq)]
pub struct TubeCycle {
    /// Number of complete traversals before first returning to the base zero.
    pub turns: usize,
    /// Approach from zero followed by all traversals of the square.
    pub path: TubePath,
}

const fn finite(z: Cx) -> bool {
    z.re.is_finite() && z.im.is_finite()
}

fn problem(
    system: &[Vec<PolyTerm>],
    seed: u64,
    index: usize,
) -> Result<Problem<Cx>, TubeError> {
    let (pb, count) = prepare_problem(system, seed).map_err(|_| TubeError::Invalid)?;
    if index >= count {
        return Err(TubeError::Invalid);
    }
    Ok(pb)
}

fn validate(vertices: &[Cx]) -> Result<(), TubeError> {
    if vertices.is_empty() || !vertices.iter().copied().all(finite) {
        return Err(TubeError::Invalid);
    }
    Ok(())
}

#[derive(Clone, Copy)]
struct Edge {
    start: Cx,
    end: Cx,
}

impl Edge {
    fn at(
        self,
        u: f64,
    ) -> Cball {
        if u == 0.0 {
            return Cball::of(self.start);
        }
        if u >= 1.0 {
            return Cball::of(self.end);
        }
        // Exact interpolation, including when a rounded midpoint would
        // change the polygon or move it across a branch value.
        let s = Cball::of(self.start);
        let weight = Cball::point(u, 0.0);
        let end = Cball::of(self.end);
        let value = s + weight * (end - s);
        if value.is_finite() {
            value
        } else {
            // Opposite finite endpoints can overflow in the subtraction.
            (Cball::one() - weight) * s + weight * end
        }
    }
}

/// An Euler predictor followed by Newton iteration at a single point.
/// No trust is placed in these iterations or their stopping criterion.
fn predict(
    pb: &Problem<Cx>,
    work: &mut Evaluation<Cx>,
    x: &[Cx],
    a: Cx,
    b: Cx,
) -> Option<Vec<Cx>> {
    let tangent = pb.tangent(x, a, work)?;
    let mut point: Vec<_> = x
        .iter()
        .zip(tangent)
        .map(|(&z, v)| z + (b - a) * v)
        .collect();
    for _ in 0..8 {
        pb.eval(&point, b, work);
        let correction = csolve(&mut work.hx, &mut work.h)?;
        for (z, &d) in point.iter_mut().zip(correction) {
            *z -= d;
        }
        if !point.iter().copied().all(finite) {
            return None;
        }
        if max_norm(correction) < 16.0 * f64::EPSILON * (1.0 + max_norm(&point)) {
            break;
        }
    }
    Some(point)
}

struct Walker<'a, 'p> {
    system: &'a System<'p>,
    work: Evaluation<Cx>,
    link: Vec<Cball>,
    point: Vec<Cx>,
    position: Cx,
    edge: usize,
    fuel: usize,
    steps: Vec<TubeStep>,
}

impl<'a, 'p> Walker<'a, 'p> {
    fn new(
        system: &'a System<'p>,
        index: usize,
        fuel: usize,
    ) -> Result<Self, TubeError> {
        let link = initial_box(system.pb, index).ok_or(TubeError::Start)?;
        let point = link.iter().map(Cball::centre).collect();
        Ok(Self {
            system,
            work: Evaluation::new(link.len()),
            link,
            point,
            position: Cx::ZERO,
            edge: 0,
            fuel,
            steps: Vec::new(),
        })
    }

    fn propose(
        &mut self,
        edge: Edge,
        start: f64,
        fraction: f64,
    ) -> Option<(TubeStep, Vec<Cball>)> {
        let times = [edge.at(start), edge.at(fraction)];
        if !times.iter().all(Cball::is_finite) {
            return None;
        }
        let a = times[0].centre();
        let b = times[1].centre();
        let m = Cx::new(a.re.midpoint(b.re), a.im.midpoint(b.im));
        let middle = predict(self.system.pb, &mut self.work, &self.point, a, m)?;
        let end = predict(self.system.pb, &mut self.work, &middle, m, b)?;
        let mut step = TubeStep {
            edge: self.edge,
            fraction,
            middle,
            end,
            radii: Vec::new(),
        };
        let slab = Slab::new(self.system.pb, &self.point, &step, times)?;
        let link = slab.inflate(self.system, &self.point, &self.link, &mut step)?;
        Some((step, link))
    }

    fn advance(
        &mut self,
        end: Cx,
    ) -> Result<(), TubeError> {
        let edge = Edge {
            start: self.position,
            end,
        };
        let mut fraction = 0.0_f64;
        let mut h = 1.0_f64;
        while fraction < 1.0 {
            if crate::cancellation::is_cancelled() {
                return Err(TubeError::Cancelled);
            }
            if self.fuel == 0 {
                return Err(TubeError::Budget {
                    edge: self.edge,
                    fraction,
                });
            }
            self.fuel -= 1;
            let next = (fraction + h).min(1.0);
            if next <= fraction {
                return Err(TubeError::Resolution {
                    edge: self.edge,
                    fraction,
                });
            }
            if let Some((step, link)) = self.propose(edge, fraction, next) {
                self.point.clone_from(&step.end);
                self.link = link;
                self.steps.push(step);
                fraction = next;
                h = (h * 1.5).min(1.0 - fraction);
            } else {
                h *= 0.5;
            }
        }
        self.edge += 1;
        self.position = end;
        Ok(())
    }

    fn finish(self) -> (TubePath, TubeEndpoint) {
        (
            TubePath { steps: self.steps },
            TubeEndpoint {
                homogeneous: self.link,
            },
        )
    }
}

fn lift(
    system: &System<'_>,
    index: usize,
    vertices: &[Cx],
    attempts: usize,
) -> LiftResult {
    let mut walker = Walker::new(system, index, attempts)?;
    for &vertex in vertices {
        walker.advance(vertex)?;
    }
    Ok(walker.finish())
}

/// Proves the lift of the polygon `0 → vertices[0] → ...` from the indicated
/// total-degree start.
///
/// A single vertex `1+0i` requests a proof all the way to
/// a regular target. The budget counts accepted and rejected steps together.
///
/// # Errors
/// Returns [`TubeError`] for invalid input, an unresolved start, cancellation,
/// exhausted budget or failed subdivision. Singular targets need not admit
/// a tube up to the final parameter.
pub fn certify_path(
    system: &[Vec<PolyTerm>],
    seed: u64,
    index: usize,
    vertices: &[Cx],
    attempts: usize,
) -> LiftResult {
    validate(vertices)?;
    let pb = problem(system, seed, index)?;
    lift(&System::new(&pb), index, vertices, attempts)
}

/// Certifies selected starts in parallel, in input order. Each path gets
/// the full attempt budget and can fail independently of the others.
///
/// # Errors
/// Invalid systems, polygons and indices are rejected before launching the
/// batch. Per-path errors are the same as for [`certify_path`].
pub fn certify_paths(
    system: &[Vec<PolyTerm>],
    seed: u64,
    indices: &[usize],
    vertices: &[Cx],
    attempts: usize,
) -> Result<Vec<LiftResult>, TubeError> {
    validate(vertices)?;
    let (pb, total) = prepare_problem(system, seed).map_err(|_| TubeError::Invalid)?;
    if indices.iter().any(|&i| i >= total) {
        return Err(TubeError::Invalid);
    }
    let prepared = System::new(&pb);
    Ok(par::map_slice(indices, super::PATH_GRAIN, |&i| {
        lift(&prepared, i, vertices, attempts)
    }))
}

/// Validate the entire topology before parallel local proofs can index any
/// untrusted vector. Each proof checks the *outgoing* link to its successor.
fn replay(
    system: &System<'_>,
    index: usize,
    vertices: &[Cx],
    path: &TubePath,
    grain: usize,
) -> Result<Vec<Vec<Cball>>, TubeError> {
    let link = initial_box(system.pb, index).ok_or(TubeError::Start)?;
    let start: Vec<_> = link.iter().map(Cball::centre).collect();
    let mut edge = 0;
    let mut fraction = 0.0;
    for (i, s) in path.steps.iter().enumerate() {
        if edge >= vertices.len()
            || s.edge != edge
            || !(s.fraction > fraction && s.fraction <= 1.0)
            || s.end.len() != link.len()
            || s.middle.len() != link.len()
            || s.radii.len() != link.len()
            || !s.middle.iter().chain(&s.end).copied().all(finite)
            || !s.radii.iter().all(|&r| r > 0.0 && r.is_finite())
        {
            return Err(TubeError::Rejected(i));
        }
        fraction = s.fraction;
        if fraction >= 1.0 {
            edge += 1;
            fraction = 0.0;
        }
    }
    if edge != vertices.len() {
        return Err(TubeError::Rejected(path.steps.len()));
    }
    let first = path.steps.first().ok_or(TubeError::Rejected(0))?;
    if !contains(&start, &first.radii, &link) {
        return Err(TubeError::Rejected(0));
    }
    let checked = par::try_map_indexed(path.steps.len(), grain, |i| {
        if crate::cancellation::is_cancelled() {
            return Err(TubeError::Cancelled);
        }
        let s = &path.steps[i];
        let (left, from) = if i == 0 {
            (&start, 0.0)
        } else {
            let prev = &path.steps[i - 1];
            (
                &prev.end,
                if prev.edge == s.edge {
                    prev.fraction
                } else {
                    0.0
                },
            )
        };
        let edge = Edge {
            start: if s.edge == 0 {
                Cx::ZERO
            } else {
                vertices[s.edge - 1]
            },
            end: vertices[s.edge],
        };
        let times = [edge.at(from), edge.at(s.fraction)];
        let exit = Slab::new(system.pb, left, s, times)
            .and_then(|slab| slab.verify(system, s))
            .ok_or(TubeError::Rejected(i))?;
        if let Some(next) = path.steps.get(i + 1)
            && !contains(&s.end, &next.radii, &exit)
        {
            return Err(TubeError::Rejected(i));
        }
        Ok((s.fraction >= 1.0).then_some(exit))
    })?;
    Ok(checked.into_iter().flatten().collect())
}

/// Verifies every slab and every joint in parallel against the given inputs.
/// The endpoint is recomputed from interval evidence.
///
/// # Errors
/// Returns [`TubeError`] for invalid inputs, cancellation, an unresolved
/// start, or a failed proof. No prefix is returned as a complete lift.
pub fn replay_path(
    system: &[Vec<PolyTerm>],
    seed: u64,
    index: usize,
    vertices: &[Cx],
    path: &TubePath,
) -> Result<TubeEndpoint, TubeError> {
    validate(vertices)?;
    let pb = problem(system, seed, index)?;
    let homogeneous = replay(&System::new(&pb), index, vertices, path, 8)?
        .pop()
        .ok_or(TubeError::Rejected(0))?;
    Ok(TubeEndpoint { homogeneous })
}

fn square(radius: f64) -> Result<[Cx; 5], TubeError> {
    let l = 1.0 - radius;
    let r = 1.0 + radius;
    if !(l > 0.0 && l < 1.0 && r > 1.0) {
        return Err(TubeError::Invalid);
    }
    Ok([
        Cx::new(l, -radius),
        Cx::new(r, -radius),
        Cx::new(r, radius),
        Cx::new(l, radius),
        Cx::new(l, 0.0),
    ])
}

fn returned(
    anchor: &TubeStep,
    first: &[Cball],
    last: &[Cball],
    turn: usize,
) -> Result<bool, TubeError> {
    if contains(&anchor.end, &anchor.radii, last) {
        return Ok(true);
    }
    if first
        .iter()
        .zip(last)
        .any(|(a, b)| a.intersect(b).is_none())
    {
        return Ok(false);
    }
    Err(TubeError::AmbiguousReturn(turn))
}

/// Proves the first return of a start branch around the counterclockwise
/// square with horizontal coordinates `fl(1 ± radius)` and imaginary parts
/// `±radius`.
///
/// The real approach ends at the left side's midpoint. The
/// attempt budget covers the approach and all traversals together.
///
/// # Errors
/// As for [`certify_path`]. The two sides must lie strictly on either side
/// of one and the left side must be positive. [`TubeError::NoReturn`] or
/// [`TubeError::AmbiguousReturn`] indicates insufficient cycle evidence.
pub fn certify_cycle(
    system: &[Vec<PolyTerm>],
    seed: u64,
    index: usize,
    radius: f64,
    max_turns: usize,
    attempts: usize,
) -> Result<TubeCycle, TubeError> {
    let polygon = square(radius)?;
    if max_turns == 0 {
        return Err(TubeError::Invalid);
    }
    let pb = problem(system, seed, index)?;
    let prepared = System::new(&pb);
    let mut walker = Walker::new(&prepared, index, attempts)?;
    walker.advance(polygon[4])?;
    let anchor = walker.steps.len() - 1;
    let first = walker.link.clone();
    for turn in 1..=max_turns {
        for z in polygon {
            walker.advance(z)?;
        }
        if returned(&walker.steps[anchor], &first, &walker.link, turn)? {
            return Ok(TubeCycle {
                turns: turn,
                path: walker.finish().0,
            });
        }
    }
    Err(TubeError::NoReturn(max_turns))
}

/// Checks an approach and a proposed first-return period. Every earlier
/// return must be excluded by disjoint enclosures. The last enclosure must
/// fit in the initial base slice, which has just one zero.
///
/// # Errors
/// As for [`replay_path`], or if the claimed traversal count is not proved.
pub fn replay_cycle(
    system: &[Vec<PolyTerm>],
    seed: u64,
    index: usize,
    radius: f64,
    cycle: &TubeCycle,
) -> Result<TubeEndpoint, TubeError> {
    let polygon = square(radius)?;
    let steps = &cycle.path.steps;
    if cycle.turns == 0 || cycle.turns > steps.len().saturating_sub(1) / polygon.len() {
        return Err(TubeError::Rejected(steps.len()));
    }
    let pb = problem(system, seed, index)?;
    let mut vertices = vec![polygon[4]];
    for _ in 0..cycle.turns {
        vertices.extend(polygon);
    }
    let mut exits = replay(&System::new(&pb), index, &vertices, &cycle.path, 8)?;
    let anchor = steps
        .iter()
        .find(|step| step.fraction >= 1.0)
        .ok_or(TubeError::Rejected(0))?;
    for turn in 1..=cycle.turns {
        let closed = returned(anchor, &exits[0], &exits[turn * polygon.len()], turn)?;
        if closed != (turn == cycle.turns) {
            return Err(TubeError::Rejected(steps.len()));
        }
    }
    let homogeneous = exits.pop().ok_or(TubeError::Rejected(0))?;
    Ok(TubeEndpoint { homogeneous })
}
