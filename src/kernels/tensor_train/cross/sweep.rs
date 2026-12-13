//! Each selected row encodes (parent, physical index) in a single word.
//! Only the two frontiers of a panel are expanded into coordinates.

use std::sync::atomic::AtomicBool;
use std::sync::atomic::Ordering;

use super::CrossError;
use super::Oracle;
use super::TrainCore;
use super::TrainError;
use super::allocate;
use super::checkpoint;
use super::panel::interpolate;
use super::par;
use super::size;
use super::workspace::Workspace;

pub(super) type Skeleton = Vec<Vec<usize>>;

#[derive(Default)]
pub(super) struct Pass {
    pub(super) links: Skeleton,
    pub(super) cores: Vec<TrainCore>,
    pub(super) capped: usize,
    pub(super) defect: f64,
    pub(super) envelope: Option<f64>,
    pub(super) witness: Option<Vec<usize>>,
    pub(super) exchanges: usize,
}

// Decode the opposite frontier and augment it with the projections of global
// anchors. The union is nested since each anchor contributes at every split.
fn frontier<const FORWARD: bool>(
    shape: &[usize],
    mode: usize,
    previous: &Skeleton,
    anchors: &[Vec<usize>],
) -> Vec<Vec<usize>> {
    let edge = if FORWARD {
        mode + 1
    } else {
        mode - 1
    };
    let mut points = Vec::new();
    if let Some(links) = previous.get(edge) {
        for mut parent in 0..links.len() {
            let mut point = Vec::new();
            if FORWARD {
                for j in edge..shape.len() {
                    let row = previous[j][parent];
                    point.push(row % shape[j]);
                    parent = row / shape[j];
                }
            } else {
                for j in (0..=edge).rev() {
                    let row = previous[j][parent];
                    point.push(row % shape[j]);
                    parent = row / shape[j];
                }
                point.reverse();
            }
            points.push(point);
        }
    }
    for anchor in anchors {
        points.push(if FORWARD {
            anchor[edge..].to_vec()
        } else {
            anchor[..mode].to_vec()
        });
    }
    points.sort_unstable();
    points.dedup();
    points
}

fn extend<const FORWARD: bool>(
    parents: &[Vec<usize>],
    n: usize,
    rows: &[usize],
) -> Vec<Vec<usize>> {
    rows.iter()
        .map(|&row| {
            let parent = &parents[row / n];
            let mut next = Vec::with_capacity(parent.len() + 1);
            if FORWARD {
                next.extend_from_slice(parent);
                next.push(row % n);
            } else {
                next.push(row % n);
                next.extend_from_slice(parent);
            }
            next
        })
        .collect()
}

// Nested suffixes let each sampled tail occur in the next panel. Thus one
// scalar per selected prefix suffices to propagate a componentwise envelope
// backwards in exact arithmetic. Include every forward panel in the maximum.
fn envelope(
    cores: &[TrainCore],
    errors: &[Vec<f64>],
) -> Option<f64> {
    let mut bounds = vec![0.0; cores.last()?.left];
    let mut worst = 0.0_f64;
    for (core, local) in cores.iter().zip(errors).rev() {
        let mut next = vec![0.0_f64; core.left];
        for (row, (&error, coefficients)) in local
            .iter()
            .zip(core.data.chunks_exact(core.right))
            .enumerate()
        {
            let propagated = coefficients
                .iter()
                .zip(&bounds)
                .fold(error, |sum, (c, bound)| sum + c.abs() * bound);
            if !propagated.is_finite() {
                return None;
            }
            let slot = &mut next[row / core.mode];
            *slot = slot.max(propagated);
            worst = worst.max(propagated);
        }
        bounds = next;
    }
    Some(worst)
}

const SAMPLE_BLOCK: usize = 64;

impl<F: Fn(&[usize]) -> f64 + Sync> Oracle<'_, F> {
    fn sample<const FORWARD: bool>(
        &mut self,
        mode: usize,
        parents: &[Vec<usize>],
        columns: &[Vec<usize>],
        workspace: Workspace,
    ) -> Result<Vec<f64>, CrossError> {
        let n = self.shape[mode];
        let count = size(&[parents.len(), n, columns.len()])?;
        workspace.panel(count, FORWARD && mode + 1 == self.shape.len())?;
        self.charge(count)?;
        let mut values = allocate(&[count])?;
        let write_point = |point: &mut [usize], offset: usize| {
            let row = offset / columns.len();
            let parent = &parents[row / n];
            let column = &columns[offset % columns.len()];
            let (left, right) = if FORWARD {
                (parent, column)
            } else {
                (column, parent)
            };
            point[..mode].copy_from_slice(left);
            point[mode] = row % n;
            point[mode + 1..].copy_from_slice(right);
        };
        // One coordinate buffer per block. No Cartesian grid of indices or
        // hash table of all previous samples is ever materialized.
        let f = self.f;
        let order = self.shape.len();
        let interrupted = AtomicBool::new(false);
        par::for_chunks_mut(&mut values, SAMPLE_BLOCK, 2, |block, out| {
            let mut point = vec![0; order];
            for (i, value) in out.iter_mut().enumerate() {
                if crate::cancellation::is_cancelled() {
                    // Preserve the interruption even if the host later
                    // clears its token before the last worker joins.
                    interrupted.store(true, Ordering::Relaxed);
                    return;
                }
                write_point(&mut point, block * SAMPLE_BLOCK + i);
                *value = f(&point);
            }
        });
        if interrupted.load(Ordering::Relaxed) {
            return Err(CrossError::Cancelled);
        }
        checkpoint()?;
        if let Some(bad) = values.iter().position(|v| !v.is_finite()) {
            let mut point = vec![0; order];
            write_point(&mut point, bad);
            return Err(CrossError::NonFinite(point));
        }
        Ok(values)
    }

    pub(super) fn sweep<const FORWARD: bool>(
        &mut self,
        previous: &Skeleton,
        anchors: &[Vec<usize>],
        tolerance: f64,
    ) -> Result<Pass, CrossError> {
        let order = self.shape.len();
        let mut workspace = self.workspace;
        let mut pass = Pass {
            links: vec![Vec::new(); order],
            ..Pass::default()
        };
        let mut parents = vec![Vec::new()];
        let mut errors = Vec::new();
        for offset in 0..order - 1 {
            checkpoint()?;
            let k = if FORWARD {
                offset
            } else {
                order - 1 - offset
            };
            let n = self.shape[k];
            let columns = frontier::<FORWARD>(self.shape, k, previous, anchors);
            let samples = self.sample::<FORWARD>(k, &parents, &columns, workspace)?;
            let id =
                interpolate::<FORWARD>(samples, columns.len(), self.options.max_rank, tolerance)?;
            pass.exchanges = pass
                .exchanges
                .checked_add(id.exchanges)
                .ok_or(TrainError::Overflow)?;
            if FORWARD && id.defect > pass.defect {
                // In addition to fresh validation, challenge the final train
                // where a normalized local residual was largest. A large
                // residual on a sparse feature is easy to miss at random.
                let row = id.witness / columns.len();
                let mut point = parents[row / n].clone();
                point.push(row % n);
                point.extend_from_slice(&columns[id.witness % columns.len()]);
                pass.witness = Some(point);
                pass.defect = id.defect;
            }
            pass.capped += usize::from(id.capped);
            if FORWARD {
                workspace.retain(id.weights.len(), id.row_errors.len())?;
                errors.push(id.row_errors);
                pass.cores.push(TrainCore::new(
                    [parents.len(), n, id.rows.len()],
                    id.weights,
                )?);
            }
            parents = extend::<FORWARD>(&parents, n, &id.rows);
            pass.links[k] = id.rows;
        }
        if FORWARD {
            let values = self.sample::<true>(order - 1, &parents, &[Vec::new()], workspace)?;
            workspace.retain(values.len(), 0)?;
            if order > 1 {
                workspace.orthogonalization()?;
            }
            pass.cores.push(TrainCore::new(
                [parents.len(), self.shape[order - 1], 1],
                values,
            )?);
            pass.envelope = envelope(&pass.cores, &errors);
        }
        Ok(pass)
    }
}
