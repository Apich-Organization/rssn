//! Safe row addresses for centered stencils on an x-fastest regular grid.

use super::DeviceError;
use super::KernelBuilder;
use super::KernelOp;
use crate::backend::tape::Cmp;
use crate::backend::tape::Reg;

/// End nodes on a regular-grid axis.
#[derive(Clone, Copy)]
pub enum Edges {
    /// Both end nodes keep their prescribed values.
    Fixed,
    /// The first and last nodes are neighbors.
    Periodic,
    /// The exterior cell copies the edge cell (zero normal gradient).
    Outflow,
    /// Reflect the adjacent interior node across each end.
    Reflected,
    /// Both end nodes are copies of opposite interior nodes in the new field.
    PeriodicGhosts,
}

pub struct Stencil {
    pub row: Reg,
    pub active: Reg,
    pub neighbors: Vec<[Reg; 2]>,
}

impl Stencil {
    /// Compiles grid geometry and valid addresses for each axial neighbor.
    /// A fixed face selects the center address; it never performs an out-of-range read.
    ///
    /// # Errors
    /// The grid shape and its neighbor offsets must fit 32-bit device indices.
    pub fn new(
        builder: &mut KernelBuilder,
        axes: &[(usize, Edges)],
    ) -> Result<Self, DeviceError> {
        let bad_shape =
            || DeviceError::Unsupported("stencil grid is outside device index limits".into());
        let rows = axes.iter().try_fold(1_usize, |rows, &(n, edge)| {
            let min = if matches!(edge, Edges::PeriodicGhosts) {
                3
            } else {
                2
            };
            (n >= min)
                .then(|| rows.checked_mul(n))
                .flatten()
                .ok_or_else(bad_shape)
        })?;
        if axes.is_empty() || rows > i32::MAX as usize / 2 {
            return Err(bad_shape());
        }

        let original = builder.push(KernelOp::Row);
        let zero = builder.idx(0);
        let one = builder.num(1.0);
        let mut row = original;
        let mut active = one;
        let mut sizes = Vec::with_capacity(axes.len());
        let mut stride = 1;
        for &(n, edge) in axes {
            let width = builder.idx(n as i64);
            let offset = builder.idx(stride);
            let last = builder.idx(n as i64 - 1);
            let wrapped_offset = builder.idx((n as i64 - 1) * stride);
            let coord = builder.push(KernelOp::IDiv(original, offset));
            let coord = builder.push(KernelOp::IMod(coord, width));
            let at_low = builder.push(KernelOp::ICmp(Cmp::Eq, coord, zero));
            let at_high = builder.push(KernelOp::ICmp(Cmp::Eq, coord, last));
            match edge {
                | Edges::Fixed => {
                    let boundary = builder.push(KernelOp::Add(at_low, at_high));
                    let interior = builder.push(KernelOp::Sub(one, boundary));
                    active = builder.push(KernelOp::Mul(active, interior));
                },
                | Edges::PeriodicGhosts => {
                    let wrap = builder.idx((n as i64 - 2) * stride);
                    let above = builder.push(KernelOp::IAdd(row, wrap));
                    let below = builder.push(KernelOp::ISub(row, wrap));
                    let when_low = builder.push(KernelOp::Select(at_low, above, row));
                    row = builder.push(KernelOp::Select(at_high, below, when_low));
                },
                | Edges::Periodic | Edges::Reflected | Edges::Outflow => {},
            }
            sizes.push((offset, wrapped_offset, at_low, at_high, edge));
            stride *= n as i64;
        }

        let mut neighbors = Vec::with_capacity(axes.len());
        for (offset, wrap, at_low, at_high, edge) in sizes {
            let before = builder.push(KernelOp::ISub(row, offset));
            let after = builder.push(KernelOp::IAdd(row, offset));
            let addresses = match edge {
                | Edges::Fixed => {
                    [
                        builder.push(KernelOp::Select(active, before, row)),
                        builder.push(KernelOp::Select(active, after, row)),
                    ]
                },
                | Edges::Periodic => {
                    let wrap_before = builder.push(KernelOp::IAdd(row, wrap));
                    let wrap_after = builder.push(KernelOp::ISub(row, wrap));
                    [
                        builder.push(KernelOp::Select(at_low, wrap_before, before)),
                        builder.push(KernelOp::Select(at_high, wrap_after, after)),
                    ]
                },
                | Edges::Outflow => {
                    [
                        builder.push(KernelOp::Select(at_low, row, before)),
                        builder.push(KernelOp::Select(at_high, row, after)),
                    ]
                },
                | Edges::Reflected => {
                    [
                        builder.push(KernelOp::Select(at_low, after, before)),
                        builder.push(KernelOp::Select(at_high, before, after)),
                    ]
                },
                | Edges::PeriodicGhosts => [before, after],
            };
            neighbors.push(addresses);
        }
        Ok(Self {
            row,
            active,
            neighbors,
        })
    }
}
