//! A frozen local Jacobian circuit, restricted to live derivative paths.
//!
//! Write the selected scalar register equations as dz = B dx + L dz,
//! with L strictly lower triangular. We store the rows of [B L] once.
//! A forward product is a triangular substitution. Its transpose runs
//! the rows in reverse, scattering each adjoint to the same predecessors.
//! Both use precisely the same rounded local partials. No Jacobian entries
//! of the composite function have to be materialized.

use super::Slope;
use super::Tape;
use super::TaylorError;
use super::TaylorFault;
use super::TaylorPlan;
use super::tick;

/// Reusable matrix-free derivative at a single point with fixed parameters
/// and branch choices.
///
/// The snapshot owns its data and does not borrow the tape. Construct a new snapshot when changing the point or the program.
#[derive(Clone, Debug)]
pub struct Linearization {
    inputs: usize,
    outputs: Vec<usize>,
    values: Vec<f64>,
    // Each row stores its original register and exclusive edge endpoint.
    rows: Vec<(usize, usize)>,
    edges: Vec<(usize, f64)>,
}

impl Tape {
    /// Freeze a smooth linearization for repeated direct and transpose
    /// products. Input and gather registers alias the corresponding input
    /// slot. Constants and unselected branches have no incoming edges.
    ///
    /// # Errors
    /// As for [`Tape::taylor_vjp`] at order zero. The same conservative
    /// branch checks apply. No host callback is executed.
    pub fn linearize_at(
        &self,
        inputs: &[f64],
        params: &[f64],
    ) -> Result<Linearization, TaylorError> {
        let plan = TaylorPlan::new(&[], 1)?;
        let pass = self.taylor_forward(&plan, inputs, params, true)?;
        let mut live = vec![false; self.insts.len()];
        let mut values = Vec::with_capacity(self.outputs.len());
        for &reg in &self.outputs {
            let record = pass
                .get(reg)
                .map_err(|(i, f)| TaylorError::Register(i, f))?;
            values.push(record.value[0]);
            live[reg as usize] = true;
        }
        // Prune unused branches and operands of locally constant guards
        // before assigning dense scratch indices.
        for (i, record) in pass.records.iter().enumerate().rev() {
            if live[i] {
                let r = record
                    .as_ref()
                    .map_err(|&(j, f)| TaylorError::Register(j, f))?;
                for &(reg, _) in &r.edges {
                    live[reg as usize] = true;
                }
            }
        }
        let mut slots = vec![0; live.len()];
        let mut rows = Vec::new();
        let mut edges = Vec::new();
        for (i, record) in pass.records.into_iter().enumerate() {
            tick(i)?;
            if !live[i] {
                continue;
            }
            let r = record.map_err(|(j, f)| TaylorError::Register(j, f))?;
            if let Some(slot) = r.input {
                slots[i] = slot;
                continue;
            }
            slots[i] = self.inputs + rows.len();
            for (reg, slope) in r.edges {
                let factor = match slope {
                    | Slope::Scalar(x) => x,
                    | Slope::Series(jet) => jet[0],
                };
                edges.push((slots[reg as usize], factor));
            }
            rows.push((i, edges.len()));
        }
        let outputs = self.outputs.iter().map(|&r| slots[r as usize]).collect();
        Ok(Linearization {
            inputs: self.inputs,
            outputs,
            values,
            rows,
            edges,
        })
    }
}

impl Linearization {
    /// Output values at the point where this circuit was frozen.
    #[must_use]
    pub fn values(&self) -> &[f64] {
        &self.values
    }

    /// Compute `J direction`. The workspace can be reused across both
    /// product directions. Once sized, no intermediate allocations are
    /// needed. The destination is changed only on success.
    ///
    /// # Errors
    /// Reports shape mismatch, nonfinite seeds or arithmetic, or cancellation.
    pub fn jvp(
        &self,
        direction: &[f64],
        out: &mut [f64],
        scratch: &mut Vec<f64>,
    ) -> Result<(), TaylorError> {
        if direction.len() != self.inputs || out.len() != self.outputs.len() {
            return Err(TaylorError::Shape);
        }
        if !direction.iter().all(|x| x.is_finite()) {
            return Err(TaylorError::NonFinite);
        }
        scratch.clear();
        scratch.reserve(self.inputs + self.rows.len());
        scratch.extend_from_slice(direction);
        let mut start = 0;
        for (row, &(reg, end)) in self.rows.iter().enumerate() {
            tick(row)?;
            let sum: f64 = self.edges[start..end]
                .iter()
                .map(|&(slot, m)| scratch[slot] * m)
                .sum();
            if !sum.is_finite() {
                return Err(TaylorError::Register(reg, TaylorFault::NonFinite));
            }
            scratch.push(sum);
            start = end;
        }
        for (dst, &slot) in out.iter_mut().zip(&self.outputs) {
            *dst = scratch[slot];
        }
        Ok(())
    }

    /// Compute `Jᵀ weights` with the same coefficients as [`Self::jvp`].
    /// Repeated outputs, repeated inputs and aliases through gather sum
    /// their contributions. The destination is changed only on success.
    ///
    /// # Errors
    /// Reports shape mismatch, nonfinite seeds or arithmetic, or cancellation.
    pub fn vjp(
        &self,
        weights: &[f64],
        out: &mut [f64],
        scratch: &mut Vec<f64>,
    ) -> Result<(), TaylorError> {
        if weights.len() != self.outputs.len() || out.len() != self.inputs {
            return Err(TaylorError::Shape);
        }
        scratch.clear();
        scratch.resize(self.inputs + self.rows.len(), 0.0);
        for (&slot, &weight) in self.outputs.iter().zip(weights) {
            scratch[slot] += weight;
            if !scratch[slot].is_finite() {
                return Err(TaylorError::NonFinite);
            }
        }
        for (row, &(reg, end)) in self.rows.iter().enumerate().rev() {
            tick(row)?;
            let start = if row == 0 {
                0
            } else {
                self.rows[row - 1].1
            };
            let bar = scratch[self.inputs + row];
            for &(slot, m) in &self.edges[start..end] {
                scratch[slot] += bar * m;
                if !scratch[slot].is_finite() {
                    return Err(TaylorError::Register(reg, TaylorFault::NonFinite));
                }
            }
        }
        out.copy_from_slice(&scratch[..self.inputs]);
        Ok(())
    }
}
