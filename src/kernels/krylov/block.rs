//! Recycled, flexible block minimum-residual iterations for multiple right-hand sides.
//!
//! The search directions `U` and orthonormal images `C = A U` grow together.
//! At a restart, pivoted QR selects independent residuals. After that, the
//! **latest image block** feeds the next right preconditioner, even if a
//! residual did not move. Every accepted image updates all active columns.
//! For nonsingular A and a fixed nonsingular linear right preconditioner,
//! an untruncated search from an empty space spans the block GMRES search
//! space. No normal equations or transpose products are needed.
//!
//! A small SVD chooses the retained subspace by the fraction of *normalized*
//! residual energy it explains across all active columns, with discounted
//! history. Only solution directions and weights survive a solve. A changed
//! operator always gets fresh images. See `docs/KRYLOV_RECYCLING.md`.
//!
//! ```
//! use rssn::kernels::krylov::Csr;
//! use rssn::kernels::krylov::block;
//! let a = Csr::from_triplets(2, 2, &[(0, 0, 2.), (0, 1, 1.), (1, 1, 3.)]);
//! let mut space = block::Space::default();
//! let b = vec![vec![3., 3.], vec![6., 6.], vec![0., 1.]];
//! let report = block::solve_csr(
//!     &a,
//!     block::identity,
//!     &b,
//!     None,
//!     block::Options::default(),
//!     &mut space,
//! )?;
//! assert!(report.columns.iter().all(|column| column.converged));
//! # Ok::<(), block::Error>(())
//! ```

#![allow(
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    clippy::single_call_fn,
    reason = "validated panel dimensions bound QR, projection and compression indices"
)]

use super::PreparedScale;
use super::Scaled;
use super::difference;
use super::dot;
use super::norm;
use super::normalize;
use super::relative_parts;
use crate::cancellation;
use crate::kernels::dense;
use crate::kernels::dense::Mat;
use crate::kernels::krylov::Csr;
use crate::kernels::krylov::IterResult;
use crate::kernels::krylov::ilut::valid_csr;
use crate::kernels::par;

/// Algorithm parameters. Block widths and dimensions are capped at the problem size.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Options {
    /// Maximum columns per callback, including refreshes and verification.
    pub width: usize,
    /// Maximum new image columns attempted in one cycle. Must be positive.
    pub restart: usize,
    /// Maximum retained solution directions. Zero disables recycling.
    pub recycle: usize,
    /// Budget of block preconditioner calls, across all cycles.
    /// Zero still permits one projection onto the incoming space.
    pub max_steps: usize,
    /// Finite, nonnegative tolerance on each original relative residual.
    pub tolerance: f64,
    /// Relative rank cutoff for equilibrated images and the snapshot SVD.
    /// Must lie in `[0, 1)`. The effective cutoff is at least 32 machine epsilons.
    pub rank_tolerance: f64,
    /// Fraction of historical energy retained at each compression, in `[0, 1]`.
    pub history: f64,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            width: 8,
            restart: 32,
            recycle: 8,
            max_steps: 128,
            tolerance: 1e-10,
            rank_tolerance: 1e-12,
            history: 0.75,
        }
    }
}

/// Portable solution directions and singular weights, in decreasing weight order.
/// No images of an earlier operator are reused.
#[derive(Clone, Default, Debug, PartialEq)]
pub struct Space {
    directions: Vec<Vec<f64>>,
    weights: Vec<f64>,
}

impl Space {
    /// Seed a solve with solution columns of equal weight. Shape and finiteness
    /// of the selected prefix are checked when the space is used.
    #[must_use]
    pub fn from_directions(directions: Vec<Vec<f64>>) -> Self {
        Self {
            weights: vec![1.0; directions.len()],
            directions,
        }
    }

    /// Retained columns, normalized after compression.
    #[must_use]
    pub const fn directions(&self) -> &[Vec<f64>] {
        self.directions.as_slice()
    }

    /// Singular weights of the retained image modes.
    #[must_use]
    pub const fn weights(&self) -> &[f64] {
        self.weights.as_slice()
    }
}

/// What the matrix-free callback is evaluating.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Product {
    /// Original-system product for an independent residual check.
    Verify,
    /// Recompute images of retained solution directions.
    Refresh,
    /// New preconditioned image block.
    Search,
}

/// How a solve with valid inputs ended.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stop {
    /// All original residuals passed their individual tests.
    Converged,
    /// No more preconditioner calls were allowed.
    StepLimit,
    /// Fresh cycles seeded from all remaining columns made no verified progress.
    Stagnation,
}

/// Work and truncation diagnostics. Counters span the entire call.
#[derive(Clone, Copy, Default, Debug, PartialEq)]
pub struct Stats {
    /// Cycles, including any initial projection-only cycle.
    pub cycles: usize,
    /// Block preconditioner calls.
    pub steps: usize,
    /// Maximum number of live orthogonal image columns.
    pub peak_rank: usize,
    /// Previously retained columns reused algebraically between restarts.
    pub carried_images: usize,
    /// Number of search columns, including dependent ones.
    pub search_columns: usize,
    /// Block operator calls across all three product kinds.
    pub products: usize,
    /// Number of individual vector products across all three kinds.
    pub product_columns: usize,
    /// Number of verification columns included in `product_columns`.
    pub verified_columns: usize,
    /// Number of loaded or searched images discarded as null or dependent.
    pub dropped_images: usize,
    /// Number of trial columns rejected because the true residual increased.
    pub rejected_updates: usize,
    /// Restarts without the previous space after a stalled or projection-only cycle.
    pub fresh_restarts: usize,
    /// Fraction of projected snapshot energy captured at the last nonzero compression.
    pub captured_energy: Option<f64>,
}

/// The solutions in input order and a shared work report.
#[derive(Clone, Debug, PartialEq)]
pub struct Report {
    /// Each iteration count is the global block step at the column's last check.
    pub columns: Vec<IterResult>,
    /// Global termination condition.
    pub stop: Stop,
    /// Work counts and last compression quality.
    pub stats: Stats,
}

/// Invalid inputs, callback failures or nonrepresentable arithmetic.
/// None of these errors commits a partial recycle space.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Error {
    /// Invalid width, restart, tolerance, rank threshold or history fraction.
    Options,
    /// Empty or inconsistent dimensions, invalid CSR, or workspace size overflow.
    Shape,
    /// Nonfinite input data, including selected seed directions.
    NonFinite,
    /// A callback returned an error, changed the shape or left a nonfinite value.
    Callback {
        /// `None` for preconditioning, otherwise the operator product kind.
        product: Option<Product>,
        /// Callback diagnostic or failed output invariant.
        message: String,
    },
    /// A solution update or paired direction could not be represented.
    Arithmetic,
    /// Snapshot compression failed.
    Compression(dense::DenseError),
    /// Cooperative cancellation was requested by the embedding host.
    Cancelled,
}

impl std::fmt::Display for Error {
    fn fmt(
        &self,
        formatter: &mut std::fmt::Formatter<'_>,
    ) -> std::fmt::Result {
        match self {
            | Self::Options => formatter.write_str("invalid block Krylov options"),
            | Self::Shape => formatter.write_str("invalid block Krylov dimensions or CSR storage"),
            | Self::NonFinite => formatter.write_str("nonfinite block Krylov input"),
            | Self::Callback { product, message } => {
                match product {
                    | Some(kind) => write!(formatter, "{kind:?} product failed: {message}"),
                    | None => write!(formatter, "block preconditioner failed: {message}"),
                }
            },
            | Self::Arithmetic => formatter.write_str("unrepresentable block Krylov update"),
            | Self::Compression(error) => write!(formatter, "snapshot compression failed: {error}"),
            | Self::Cancelled => formatter.write_str("block Krylov solve cancelled"),
        }
    }
}
impl std::error::Error for Error {}

fn checkpoint() -> Result<(), Error> {
    cancellation::checkpoint().map_err(|_| Error::Cancelled)
}

fn check_columns(
    columns: &[Vec<f64>],
    n: usize,
) -> Result<(), Error> {
    if columns.iter().any(|column| column.len() != n) {
        return Err(Error::Shape);
    }
    if columns.iter().flatten().any(|v| !v.is_finite()) {
        return Err(Error::NonFinite);
    }
    Ok(())
}

fn checked_output(
    product: Option<Product>,
    n: usize,
    width: usize,
    callback: impl FnOnce(&mut [Vec<f64>]) -> Result<(), String>,
) -> Result<Vec<Vec<f64>>, Error> {
    checkpoint()?;
    let mut output = vec![vec![f64::NAN; n]; width];
    callback(&mut output).map_err(|message| Error::Callback { product, message })?;
    checkpoint()?;
    check_columns(&output, n).map_err(|_| {
        Error::Callback {
            product,
            message: "each output column must have its original length and all finite entries"
                .into(),
        }
    })?;
    Ok(output)
}

/// Identity right preconditioner for [`solve`] and [`solve_csr`].
///
/// # Errors
/// Returns an error when the column counts or lengths differ.
pub fn identity(
    _: usize,
    input: &[Vec<f64>],
    output: &mut [Vec<f64>],
) -> Result<(), String> {
    if input.len() != output.len()
        || input
            .iter()
            .zip(output.iter())
            .any(|(x, y)| x.len() != y.len())
    {
        return Err("incompatible identity preconditioner panels".into());
    }
    for (x, y) in input.iter().zip(output) {
        y.copy_from_slice(x);
    }
    Ok(())
}

// The scale is never materialized when normalizing subnormal or huge inputs.
fn unit(values: &mut [f64]) -> Scaled {
    let factor = normalize(values);
    if factor.zero() {
        return factor;
    }
    let length = norm(values).value();
    for x in values {
        *x /= length;
    }
    factor.product(Scaled::from(length))
}

fn subtract(
    target: &mut [f64],
    source: &[f64],
    coefficient: Scaled,
) {
    let step = PreparedScale::new(coefficient.negated());
    for (value, &x) in target.iter_mut().zip(source) {
        *value = step.add(*value, x);
    }
}

// U_i = scale_i * vector_i. Exponent separation permits a normalized image
// even when its inverse norm is outside the range of a single binary64.
struct Direction {
    vector: Vec<f64>,
    scale: Scaled,
}

impl Direction {
    fn combine<'a>(terms: impl Iterator<Item = (Scaled, &'a [f64])>) -> Option<Self> {
        let terms: Vec<_> = terms
            .filter(|(coefficient, _)| !coefficient.zero())
            .collect();
        let &(factor, first) = terms.iter().max_by_key(|(weight, _)| weight.exponent)?;
        let factor = Scaled {
            fraction: 1.0,
            exponent: factor.exponent,
        };
        let scaled: Vec<_> = terms
            .iter()
            .map(|(weight, values)| (PreparedScale::new(weight.ratio(factor)), *values))
            .collect();
        let mut vector = vec![0.0; first.len()];
        par::for_chunks_mut(&mut vector, 4096, 8, |block, out| {
            let start = 4096 * block;
            for &(coefficient, input) in &scaled {
                for (value, &x) in out.iter_mut().zip(&input[start..]) {
                    *value = coefficient.add(*value, x);
                }
            }
        });
        let length = unit(&mut vector);
        (!length.zero()).then(|| {
            Self {
                vector,
                scale: factor.product(length),
            }
        })
    }

    fn weighted(
        &self,
        coefficient: Scaled,
    ) -> (Scaled, &[f64]) {
        (self.scale.product(coefficient), &self.vector)
    }
}

struct Pair {
    direction: Direction,
    image: Vec<f64>,
}

// Paired CGS2. A pass has one independent panel of dot products; a fixed
// column order for applying it makes the result independent of worker count.
fn project_pairs(
    basis: &[Pair],
    panel: &mut [Pair],
) -> Result<(), Error> {
    if basis.is_empty() || panel.is_empty() {
        return Ok(());
    }
    for _ in 0..2 {
        checkpoint()?;
        let count = panel.len().checked_mul(basis.len()).ok_or(Error::Shape)?;
        let grain = 65_536_usize.div_ceil(basis[0].image.len()).max(2);
        let weights = par::map_indexed(count, grain, |i| {
            dot(&basis[i % basis.len()].image, &panel[i / basis.len()].image)
        });
        for (pair, row) in panel.iter_mut().zip(weights.chunks(basis.len())) {
            for (p, &weight) in basis.iter().zip(row) {
                subtract(&mut pair.image, &p.image, weight);
            }
            let old = (pair.direction.scale, pair.direction.vector.as_slice());
            let corrections = basis
                .iter()
                .zip(row)
                .map(|(p, &value)| p.direction.weighted(value.negated()));
            let Some(direction) = Direction::combine(std::iter::once(old).chain(corrections))
            else {
                // A zero direction can only have a zero image in exact arithmetic.
                // Keep it out of the QR, even if cancellation left some image noise.
                pair.image.fill(0.0);
                continue;
            };
            pair.direction = direction;
        }
    }
    Ok(())
}

fn append_images(
    basis: &mut Vec<Pair>,
    inputs: Vec<Vec<f64>>,
    images: Vec<Vec<f64>>,
    cutoff: f64,
    stats: &mut Stats,
) -> Result<(), Error> {
    let before = basis.len();
    let count = inputs.len();
    let mut panel = Vec::new();
    for (vector, mut image) in inputs.into_iter().zip(images) {
        let length = unit(&mut image);
        if !length.zero() {
            panel.push(Pair {
                direction: Direction {
                    vector,
                    scale: Scaled::from(1.0).ratio(length),
                },
                image,
            });
        }
    }
    project_pairs(basis, &mut panel)?;
    while !panel.is_empty() {
        let (pivot, length) = largest(&panel, |pair| &pair.image);
        if length <= cutoff || basis.len() >= panel[pivot].image.len() {
            break;
        }
        let mut next = panel.swap_remove(pivot);
        let length = unit(&mut next.image);
        next.direction.scale = next.direction.scale.ratio(length);
        project_pairs(std::slice::from_ref(&next), &mut panel)?;
        basis.push(next);
    }
    stats.dropped_images = stats
        .dropped_images
        .saturating_add(count - (basis.len() - before));
    stats.peak_rank = stats.peak_rank.max(basis.len());
    Ok(())
}

fn largest<T>(
    panel: &[T],
    values: impl Fn(&T) -> &[f64],
) -> (usize, f64) {
    let mut best = (0, 0.0);
    for (i, item) in panel.iter().enumerate() {
        let length = norm(values(item)).value();
        if length > best.1 {
            best = (i, length);
        }
    }
    best
}

// One independently verified iterate. The physical residual is length * unit_r.
struct Column {
    result: IterResult,
    unit_r: Vec<f64>,
    length: Scaled,
    rhs_norm: Scaled,
}

impl Column {
    fn verified(
        x: Vec<f64>,
        b: &[f64],
        ax: &[f64],
        steps: usize,
        tolerance: f64,
    ) -> Self {
        let (mut unit_r, factor) = difference(b, ax);
        let length = factor.product(unit(&mut unit_r));
        let rhs_norm = norm(b);
        let residual = relative_parts(length, rhs_norm);
        Self {
            result: IterResult {
                x,
                iterations: steps,
                residual,
                converged: residual <= tolerance,
            },
            unit_r,
            length,
            rhs_norm,
        }
    }

    fn accept(
        &mut self,
        trial: Self,
        stats: &mut Stats,
    ) -> bool {
        // Compare absolute norms as scaled numbers. Relative norms can both
        // be infinite, for example when refining against an all-zero RHS.
        let ratio = trial.length.ratio(self.length).value();
        if trial.result.converged || ratio < 1.0 {
            *self = trial;
            true
        } else {
            self.result.iterations = trial.result.iterations;
            if ratio > 1.0 {
                stats.rejected_updates = stats.rejected_updates.saturating_add(1);
            }
            false
        }
    }
}

// One active RHS, scaled at cycle entry. Coefficients stay in wide-exponent
// form until the solution is assembled, even for an underflowing projection.
struct Lane {
    index: usize,
    remaining: Vec<f64>,
    coefficients: Vec<Scaled>,
}

impl Lane {
    fn new(
        index: usize,
        column: &Column,
    ) -> Self {
        Self {
            index,
            remaining: column.unit_r.clone(),
            coefficients: Vec::new(),
        }
    }

    fn meets(
        &self,
        columns: &[Column],
        tolerance: f64,
    ) -> bool {
        let column = &columns[self.index];
        relative_parts(
            column.length.product(norm(&self.remaining)),
            column.rhs_norm,
        ) <= tolerance
    }

    fn candidate(
        &self,
        basis: &[Pair],
        column: &Column,
    ) -> Result<Vec<f64>, Error> {
        let mut x = column.result.x.clone();
        let terms = basis
            .iter()
            .zip(&self.coefficients)
            .map(|(pair, &weight)| pair.direction.weighted(weight));
        if let Some(update) = Direction::combine(terms) {
            let gain = PreparedScale::new(column.length.product(update.scale));
            for (value, delta) in x.iter_mut().zip(update.vector) {
                *value = gain.add(*value, delta);
            }
            if x.iter().any(|v| !v.is_finite()) {
                return Err(Error::Arithmetic);
            }
        }
        Ok(x)
    }
}

fn project_lanes(
    lanes: &mut [Lane],
    added: &[Pair],
) -> Result<(), Error> {
    if added.is_empty() {
        return Ok(());
    }
    checkpoint()?;
    let count = lanes.len().checked_mul(added.len()).ok_or(Error::Shape)?;
    let grain = 65_536_usize.div_ceil(added[0].image.len()).max(2);
    let weights = par::map_indexed(count, grain, |i| {
        dot(
            &added[i % added.len()].image,
            &lanes[i / added.len()].remaining,
        )
    });
    par::for_chunks_mut(lanes, 1, grain, |i, chunk| {
        let lane = &mut chunk[0];
        let row = &weights[i * added.len()..(i + 1) * added.len()];
        for (pair, &weight) in added.iter().zip(row) {
            subtract(&mut lane.remaining, &pair.image, weight);
        }
        lane.coefficients.extend_from_slice(row);
    });
    Ok(())
}

// The first pivot rotates between eligible RHSs. Remaining pivots maximize
// independence, not RHS amplitude. Retrying a failed cycle without its bank
// cannot repeatedly select one stalled column at the expense of the others.
fn seeds(
    lanes: &[Lane],
    width: usize,
    cutoff: f64,
    tried: &mut [bool],
    cursor: &mut usize,
) -> Vec<Vec<f64>> {
    let mut pool = Vec::new();
    for lane in lanes {
        if tried[lane.index] {
            continue;
        }
        let mut v = lane.remaining.clone();
        if !unit(&mut v).zero() {
            pool.push((lane.index, v));
        }
    }
    let mut input: Vec<Vec<f64>> = Vec::new();
    while input.len() < width && !pool.is_empty() {
        let pivot = if input.is_empty() {
            pool.iter().position(|(id, _)| *id >= *cursor).unwrap_or(0)
        } else {
            let (pivot, length) = largest(&pool, |(_, vector)| vector);
            if length <= cutoff {
                break;
            }
            pivot
        };
        let (index, mut vector) = pool.swap_remove(pivot);
        if input.is_empty() {
            *cursor = (index + 1) % tried.len();
        }
        tried[index] = true;
        unit(&mut vector);
        for (_, remaining) in &mut pool {
            for _ in 0..2 {
                let weight = dot(remaining, &vector);
                subtract(remaining, &vector, weight);
            }
        }
        input.push(vector);
    }
    input
}

// Incoming directions may no longer be orthogonal under a changed operator.
// Within a solve the retained modes are already the first image coordinates.
enum History {
    Samples(Vec<Vec<f64>>),
    Diagonal(Vec<f64>),
}

impl History {
    const fn len(&self) -> usize {
        match self {
            | Self::Samples(samples) => samples.len(),
            | Self::Diagonal(weights) => weights.len(),
        }
    }

    fn write_row(
        &self,
        row: &mut [f64],
        i: usize,
        pair: &Pair,
    ) {
        match self {
            | Self::Samples(samples) => {
                for (value, image) in row.iter_mut().zip(samples) {
                    *value = dot(&pair.image, image).value();
                }
            },
            | Self::Diagonal(weights) => {
                if let Some(&weight) = weights.get(i) {
                    row[i] = weight;
                }
            },
        }
    }
}

// Apply the same singular vector to U and C. Reorthogonalize the few
// carried image columns to limit drift over many cycles. No A call.
fn carry_mode(
    basis: &[Pair],
    left: &Mat,
    j: usize,
    mut direction: Direction,
    carry: &mut Vec<Pair>,
) -> Result<(), Error> {
    let image = Direction::combine(
        basis
            .iter()
            .enumerate()
            .map(|(i, pair)| (Scaled::from(left.at(i, j)), pair.image.as_slice())),
    )
    .ok_or(Error::Arithmetic)?;
    direction.scale = direction.scale.ratio(image.scale);
    let mut next = Pair {
        direction,
        image: image.vector,
    };
    project_pairs(carry, std::slice::from_mut(&mut next))?;
    let length = unit(&mut next.image);
    if length.value() <= 32.0 * f64::EPSILON {
        return Err(Error::Arithmetic);
    }
    next.direction.scale = next.direction.scale.ratio(length);
    carry.push(next);
    Ok(())
}

// Orthogonal image coordinates of normalized residuals plus a discounted
// historical panel. Only the portable space survives a call.
fn compress(
    basis: &[Pair],
    lanes: &[Lane],
    history: History,
    options: Options,
    stats: &mut Stats,
    mut carry: Option<&mut Vec<Pair>>,
) -> Result<Space, Error> {
    checkpoint()?;
    if options.recycle == 0 || basis.is_empty() {
        return Ok(Space::default());
    }
    let cols = lanes.len().checked_add(history.len()).ok_or(Error::Shape)?;
    validate_size(basis.len(), cols)?;
    let mut snapshots = Mat::zeros(basis.len(), cols);
    let grain = 65_536_usize.div_ceil(basis[0].image.len()).max(2);
    par::for_chunks_mut(&mut snapshots.data, cols, grain, |i, row| {
        for (j, lane) in lanes.iter().enumerate() {
            row[j] = lane.coefficients[i].value();
        }
        history.write_row(&mut row[lanes.len()..], i, &basis[i]);
    });
    drop(history);
    let factor = dense::svd(&snapshots).map_err(Error::Compression)?;
    drop(snapshots);
    checkpoint()?;
    let Some(&top) = factor.s.first().filter(|&&s| s > 0.0) else {
        return Ok(Space::default());
    };
    let mut next = Space::default();
    for (j, &weight) in factor.s.iter().take(options.recycle).enumerate() {
        if weight <= options.rank_tolerance * top {
            break;
        }
        let terms = basis
            .iter()
            .enumerate()
            .map(|(i, pair)| pair.direction.weighted(Scaled::from(factor.u.at(i, j))));
        let direction = Direction::combine(terms).ok_or(Error::Arithmetic)?;
        if let Some(buffer) = carry.as_deref_mut() {
            carry_mode(basis, &factor.u, j, direction, buffer)?;
            next.directions.push(buffer[j].direction.vector.clone());
        } else {
            next.directions.push(direction.vector);
        }
        next.weights.push(weight);
    }
    let energy = |values: &[f64]| values.iter().map(|&x| (x / top).powi(2)).sum::<f64>();
    stats.captured_energy = Some(energy(&next.weights) / energy(&factor.s));
    Ok(next)
}

fn validate_size(
    rows: usize,
    cols: usize,
) -> Result<(), Error> {
    if rows
        .checked_mul(cols)
        .is_none_or(|entries| entries > isize::MAX as usize / size_of::<f64>())
    {
        Err(Error::Shape)
    } else {
        Ok(())
    }
}

struct Solver<'a, A, M> {
    apply: A,
    precondition: M,
    b: &'a [Vec<f64>],
    n: usize,
    options: Options,
    stats: Stats,
}

impl<A, M> Solver<'_, A, M>
where
    A: FnMut(Product, &[Vec<f64>], &mut [Vec<f64>]) -> Result<(), String>,
    M: FnMut(usize, &[Vec<f64>], &mut [Vec<f64>]) -> Result<(), String>,
{
    fn product(
        &mut self,
        kind: Product,
        input: &[Vec<f64>],
    ) -> Result<Vec<Vec<f64>>, Error> {
        let output = checked_output(Some(kind), self.n, input.len(), |out| {
            (self.apply)(kind, input, out)
        })?;
        self.stats.products = self.stats.products.saturating_add(1);
        self.stats.product_columns = self.stats.product_columns.saturating_add(input.len());
        if kind == Product::Verify {
            self.stats.verified_columns = self.stats.verified_columns.saturating_add(input.len());
        }
        Ok(output)
    }

    fn initial(
        &mut self,
        guesses: Option<&[Vec<f64>]>,
    ) -> Result<Vec<Column>, Error> {
        let mut columns = Vec::new();
        for start in (0..self.b.len()).step_by(self.options.width) {
            let end = (start + self.options.width).min(self.b.len());
            let mut x = guesses.map_or_else(
                || vec![vec![0.0; self.n]; end - start],
                |values| values[start..end].to_vec(),
            );
            // An exact homogeneous solution is known independently of rank.
            // Verify it through the same callback even when x0 was nonzero.
            for (value, rhs) in x.iter_mut().zip(&self.b[start..end]) {
                if rhs.iter().all(|&entry| entry == 0.0) {
                    value.fill(0.0);
                }
            }
            let ax = self.product(Product::Verify, &x)?;
            for (i, (value, product)) in x.into_iter().zip(&ax).enumerate() {
                columns.push(Column::verified(
                    value,
                    &self.b[start + i],
                    product,
                    0,
                    self.options.tolerance,
                ));
            }
        }
        Ok(columns)
    }

    fn verify(
        &mut self,
        basis: &[Pair],
        lanes: &[Lane],
        columns: &mut [Column],
    ) -> Result<bool, Error> {
        let mut progress = false;
        for chunk in lanes.chunks(self.options.width) {
            let x = chunk
                .iter()
                .map(|lane| lane.candidate(basis, &columns[lane.index]))
                .collect::<Result<Vec<_>, _>>()?;
            let ax = self.product(Product::Verify, &x)?;
            for ((value, product), lane) in x.into_iter().zip(&ax).zip(chunk) {
                let trial = Column::verified(
                    value,
                    &self.b[lane.index],
                    product,
                    self.stats.steps,
                    self.options.tolerance,
                );
                progress |= columns[lane.index].accept(trial, &mut self.stats);
            }
        }
        Ok(progress)
    }

    fn load(
        &mut self,
        space: &Space,
        basis: &mut Vec<Pair>,
    ) -> Result<Vec<Vec<f64>>, Error> {
        let mut history = Vec::new();
        let prefix = self.options.recycle.min(space.directions.len());
        for (block, directions) in space.directions[..prefix]
            .chunks(self.options.width)
            .enumerate()
        {
            let mut input = directions.to_vec();
            for vector in &mut input {
                unit(vector);
            }
            let images = self.product(Product::Refresh, &input)?;
            if self.options.history > 0.0 {
                for (j, image) in images.iter().enumerate() {
                    let mut sample = image.clone();
                    if !unit(&mut sample).zero() {
                        let gain = self.options.history.sqrt()
                            * space.weights[block * self.options.width + j];
                        for value in &mut sample {
                            *value *= gain;
                        }
                        history.push(sample);
                    }
                }
            }
            append_images(
                basis,
                input,
                images,
                self.options.rank_tolerance,
                &mut self.stats,
            )?;
        }
        Ok(history)
    }

    fn search(
        &mut self,
        mut input: Vec<Vec<f64>>,
        basis: &mut Vec<Pair>,
        lanes: &mut [Lane],
        columns: &[Column],
    ) -> Result<(), Error> {
        let mut remaining = self.options.restart;
        while !input.is_empty() && self.stats.steps < self.options.max_steps {
            let step = self.stats.steps;
            let mut directions = checked_output(None, self.n, input.len(), |out| {
                (self.precondition)(step, &input, out)
            })?;
            self.stats.steps += 1;
            self.stats.search_columns = self.stats.search_columns.saturating_add(input.len());
            remaining -= input.len();
            input.clear();
            for direction in &mut directions {
                unit(direction);
            }
            let images = self.product(Product::Search, &directions)?;
            let before = basis.len();
            append_images(
                basis,
                directions,
                images,
                self.options.rank_tolerance,
                &mut self.stats,
            )?;
            let added = &basis[before..];
            if added.is_empty() {
                break;
            }
            project_lanes(lanes, added)?;
            if remaining == 0
                || basis.len() == self.n
                || lanes
                    .iter()
                    .any(|lane| lane.meets(columns, self.options.tolerance))
            {
                break;
            }
            // Do not feed a stagnant residual back to the same preconditioner.
            // New images generate the next block Krylov power.
            input = added
                .iter()
                .take(remaining.min(self.n - basis.len()))
                .map(|pair| pair.image.clone())
                .collect();
        }
        Ok(())
    }

    fn run(
        &mut self,
        columns: &mut [Column],
        incoming: &Space,
        outgoing: &mut Option<Space>,
    ) -> Result<Stop, Error> {
        let options = self.options;
        let mut tried = vec![false; columns.len()];
        let mut cursor = 0;
        let mut fresh = false;
        let mut first = true;
        let mut carry: Vec<Pair> = Vec::new();
        loop {
            checkpoint()?;
            let mut lanes: Vec<_> = columns
                .iter()
                .enumerate()
                .filter(|(_, column)| !column.result.converged)
                .map(|(i, column)| Lane::new(i, column))
                .collect();
            if lanes.is_empty() {
                return Ok(Stop::Converged);
            }
            self.stats.cycles = self.stats.cycles.saturating_add(1);
            let mut basis = std::mem::take(&mut carry);
            let space = outgoing.as_ref().unwrap_or(incoming);
            let history = if first {
                History::Samples(self.load(space, &mut basis)?)
            } else if fresh || options.history == 0.0 {
                History::Diagonal(Vec::new())
            } else {
                History::Diagonal(
                    space
                        .weights
                        .iter()
                        .map(|&s| options.history.sqrt() * s)
                        .collect(),
                )
            };
            if !first {
                self.stats.carried_images = self.stats.carried_images.saturating_add(basis.len());
            }
            let loaded = !basis.is_empty();
            let before = self.stats.steps;
            project_lanes(&mut lanes, &basis)?;
            let project_only = first
                && loaded
                && lanes
                    .iter()
                    .any(|lane| lane.meets(columns, options.tolerance));
            if !project_only && self.stats.steps < options.max_steps {
                let width = options.width.min(options.restart).min(self.n - basis.len());
                let input = seeds(
                    &lanes,
                    width,
                    options.rank_tolerance,
                    &mut tried,
                    &mut cursor,
                );
                self.search(input, &mut basis, &mut lanes, columns)?;
            }
            let progress = !basis.is_empty() && self.verify(&basis, &lanes, columns)?;
            let converged = columns.iter().all(|column| column.result.converged);
            let limit = self.stats.steps == options.max_steps;
            // Only the first successful early lock can keep its projection
            // without a search. A full bank cannot bypass max_steps.
            let reset = loaded && (!progress || (!project_only && before == self.stats.steps));
            if progress || (first && options.recycle > 0 && !space.directions.is_empty()) {
                let keep = progress && !converged && !limit && !reset;
                // The caller's incoming state remains borrowed and intact. A
                // previous cycle's portable copy need not overlap the new one.
                *outgoing = None;
                for lane in &mut lanes {
                    lane.remaining = Vec::new();
                }
                *outgoing = Some(compress(
                    &basis,
                    &lanes,
                    history,
                    options,
                    &mut self.stats,
                    keep.then_some(&mut carry),
                )?);
            }
            first = false;
            if converged {
                return Ok(Stop::Converged);
            }
            if limit {
                return Ok(Stop::StepLimit);
            }
            if reset {
                self.stats.fresh_restarts = self.stats.fresh_restarts.saturating_add(1);
                tried.fill(false);
                fresh = true;
            } else if progress {
                tried.fill(false);
                fresh = false;
            } else if lanes.iter().all(|lane| tried[lane.index]) {
                return Ok(Stop::Stagnation);
            } else {
                fresh = true;
            }
        }
    }
}

fn validate(
    b: &[Vec<f64>],
    x0: Option<&[Vec<f64>]>,
    options: &mut Options,
    space: &Space,
) -> Result<usize, Error> {
    if options.width == 0
        || options.restart == 0
        || !options.tolerance.is_finite()
        || options.tolerance < 0.0
        || !(0.0..1.0).contains(&options.rank_tolerance)
        || !(0.0..=1.0).contains(&options.history)
    {
        return Err(Error::Options);
    }
    let n = b.first().ok_or(Error::Shape)?.len();
    if n == 0 || x0.is_some_and(|x| x.len() != b.len()) {
        return Err(Error::Shape);
    }
    check_columns(b, n)?;
    if let Some(x) = x0 {
        check_columns(x, n)?;
    }
    options.width = options.width.min(n);
    options.restart = options.restart.min(n);
    options.recycle = options.recycle.min(n);
    options.rank_tolerance = options.rank_tolerance.max(32.0 * f64::EPSILON);
    let prefix = options.recycle.min(space.directions.len());
    check_columns(&space.directions[..prefix], n)?;
    Ok(n)
}

/// Solve a block of square real systems with a shared linear operator.
///
/// Each outer slice is a list of columns. `apply(kind, input, output)` writes
/// the action of the *same* fixed operator on every column. `precondition`
/// receives a zero-based global block step instead of `kind` and may vary.
/// Outputs start as NaN. Callbacks must write every entry without resizing.
/// Both receive at most `options.width` columns. A restart can use fewer
/// than `width` if the projected residuals become dependent.
///
/// Committed solutions always have independently checked residuals, including
/// the initial guesses. For a zero RHS the verified starting point is zero,
/// regardless of the supplied guess. On success `space` contains at most `options.recycle`
/// columns. On error the caller's space is unchanged.
///
/// # Errors
/// Returns [`Error`] on invalid options, shape, nonfinite data, callback
/// failure, arithmetic overflow, SVD failure or cooperative cancellation.
pub fn solve<A, M>(
    apply: A,
    precondition: M,
    b: &[Vec<f64>],
    x0: Option<&[Vec<f64>]>,
    mut options: Options,
    space: &mut Space,
) -> Result<Report, Error>
where
    A: FnMut(Product, &[Vec<f64>], &mut [Vec<f64>]) -> Result<(), String>,
    M: FnMut(usize, &[Vec<f64>], &mut [Vec<f64>]) -> Result<(), String>,
{
    checkpoint()?;
    let n = validate(b, x0, &mut options, space)?;
    let mut next = None;
    let mut solver = Solver {
        apply,
        precondition,
        b,
        n,
        options,
        stats: Stats::default(),
    };
    let mut columns = solver.initial(x0)?;
    let stop = solver.run(&mut columns, space, &mut next)?;
    checkpoint()?;
    if let Some(replacement) = next {
        *space = replacement;
    } else {
        space.directions.truncate(options.recycle);
        space.weights.truncate(options.recycle);
    }
    Ok(Report {
        columns: columns.into_iter().map(|column| column.result).collect(),
        stop,
        stats: solver.stats,
    })
}

/// Block iteration for a sorted, unique, square CSR matrix. Multi-column
/// search and refresh products use [`Csr::spmm`]. All original residuals
/// use [`Csr::matvec`] with its accurately accumulated row products.
///
/// # Errors
/// As [`solve`], also rejecting invalid CSR storage and nonfinite entries.
pub fn solve_csr<M>(
    matrix: &Csr,
    precondition: M,
    b: &[Vec<f64>],
    x0: Option<&[Vec<f64>]>,
    options: Options,
    space: &mut Space,
) -> Result<Report, Error>
where
    M: FnMut(usize, &[Vec<f64>], &mut [Vec<f64>]) -> Result<(), String>,
{
    if !valid_csr(matrix) || b.first().is_none_or(|v| v.len() != matrix.rows) {
        return Err(Error::Shape);
    }
    if !matrix.values.iter().all(|x| x.is_finite()) {
        return Err(Error::NonFinite);
    }
    let apply = |kind, input: &[Vec<f64>], output: &mut [Vec<f64>]| {
        if kind == Product::Verify || input.len() == 1 {
            for (x, y) in input.iter().zip(output) {
                matrix.matvec(x, y);
            }
        } else {
            validate_size(matrix.rows, input.len()).map_err(|e| e.to_string())?;
            let mut dense = Mat::zeros(matrix.rows, input.len());
            let width = input.len();
            let tile = width.saturating_mul(512);
            par::for_chunks_mut(&mut dense.data, tile, 8, |block, data| {
                for (offset, row) in data.chunks_mut(width).enumerate() {
                    for (entry, column) in row.iter_mut().zip(input) {
                        *entry = column[block * 512 + offset];
                    }
                }
            });
            let images = matrix.spmm(&dense)?;
            let grain = 65_536_usize.div_ceil(matrix.rows).max(2);
            par::for_chunks_mut(output, 1, grain, |j, panel| {
                for (i, value) in panel[0].iter_mut().enumerate() {
                    *value = images.at(i, j);
                }
            });
        }
        Ok(())
    };
    solve(apply, precondition, b, x0, options, space)
}
