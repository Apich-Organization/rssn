//! Logical bulk-storage budget. Charge index structures before building paths,
//! then use actual panel extents and actual adaptive ranks during the sweep.

use super::CrossError;
use super::CrossOptions;
use super::TrainError;

#[derive(Clone, Copy)]
pub(super) struct Workspace {
    slots: usize,
    largest_core: usize,
    limit: usize,
}

pub(super) fn batch_size(order: usize) -> usize {
    (16_384 / order).clamp(1, 256)
}

impl Workspace {
    pub(super) fn new(
        shape: &[usize],
        options: &CrossOptions,
        fixed: usize,
    ) -> Result<Self, CrossError> {
        let d = shape.len();
        // A retained witness need not be an independent basis element.
        // Bound both the distinct witness count and every bond rank by
        // min(max_rank, grid volume), even when the latter overflows.
        let rank = if d == 1 {
            1
        } else {
            shape
                .iter()
                .fold(1_usize, |p, &n| p.saturating_mul(n))
                .min(options.max_rank)
        };
        // d+8 covers coordinates plus vector descriptors, truth and excess.
        // Reserve paths and their decoded frontiers, three link tables,
        // both sets of witnesses, core descriptors and validation batches.
        let paths = if d == 1 {
            0
        } else {
            options.enrichment
        };
        let index_columns = paths
            .saturating_add(fixed)
            .saturating_mul(5)
            .saturating_add(rank.saturating_mul(20))
            .saturating_add(32);
        let validation = if d == 1 {
            0
        } else {
            batch_size(d)
                .min(options.validation_samples)
                .saturating_mul(d + 16)
        };
        let workspace = Self {
            slots: (d + 8)
                .saturating_mul(index_columns)
                .saturating_add(validation),
            largest_core: 0,
            limit: options.max_workspace_bytes,
        };
        workspace.require(0)?;
        Ok(workspace)
    }

    fn require(
        self,
        extra: usize,
    ) -> Result<(), CrossError> {
        let required = self
            .slots
            .checked_add(extra)
            .and_then(|n| n.checked_mul(size_of::<f64>()))
            .ok_or(TrainError::Overflow)?;
        if required > self.limit {
            return Err(CrossError::Workspace {
                required,
                limit: self.limit,
            });
        }
        Ok(())
    }

    pub(super) fn panel(
        self,
        count: usize,
        terminal: bool,
    ) -> Result<(), CrossError> {
        // Residual, interpolation, pivot rows, row defects, compaction.
        self.require(if terminal {
            count
        } else {
            count.saturating_mul(5)
        })
    }

    pub(super) fn retain(
        &mut self,
        core: usize,
        errors: usize,
    ) -> Result<(), CrossError> {
        self.slots = self.slots.saturating_add(core).saturating_add(errors);
        self.largest_core = self.largest_core.max(core);
        self.require(0)
    }

    pub(super) fn orthogonalization(self) -> Result<(), CrossError> {
        // Additional storage for the input copy, thin factors and adjacent
        // core update. The external decomposition backend owns its scratch.
        self.require(self.largest_core.saturating_mul(6))
    }
}
