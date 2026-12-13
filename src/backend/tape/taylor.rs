//! High-order contractions by reverse accumulation over a Taylor algebra.
//!
//! Given a rectangular multi-index bound m, work in
//! `R = ℝ[t₁,...,tᵣ]/(t₁^(m₁+1),...,tᵣ^(mᵣ+1))`. The inputs X and
//! output cotangents W can be arbitrary elements of R. A forward sweep
//! evaluates the local partials in R and a reverse sweep returns
//! `J_F(X)^T W` in the same ring. This is the ordinary chain rule over a
//! commutative algebra, **not** the transpose of a flattened coefficient
//! map. In particular no reversal of coefficient order is needed.
//!
//! For affine X and constant W, multiplying the top coefficient of the
//! gradient by `∏ mᵢ!` gives an order `1 + Σ mᵢ` derivative with one free
//! index. Cost depends on the directions requested, not on the size of
//! the ambient derivative tensor. For L scalar instructions the sweeps take
//! `O(L r ∏ ((mᵢ+1)(mᵢ+2)/2))` arithmetic for r positive orders, and
//! `O((L + inputs + outputs) ∏ (mᵢ+1))` storage. There is no pair table.
//! As with other floating point AD, cancellation, underflow and rounding
//! can affect the result. Coefficients do not carry interval bounds.

#![allow(
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    reason = "SSA registers and block sizes are validated up front and every subindex is bounded by its mixed-radix target"
)]

mod algebra;
mod sweep;

use super::BackendError;
use super::Intrinsic;
use super::Tape;
use std::fmt;
pub use sweep::Linearization;

type Jet = Vec<f64>;

/// Reusable coefficient layout for a mixed Taylor expansion. Axis zero
/// varies fastest. The constant term is first and the full mixed term last.
#[derive(Clone, Debug)]
pub struct TaylorPlan {
    axes: Vec<(usize, usize)>,
    degrees: Vec<usize>,
}

/// Scalar SSA failure on a selected path.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum TaylorFault {
    /// An opaque host call has no analytic jet rule. No callback was invoked.
    Opaque,
    /// Outside a smooth real branch, or at a possible switching surface.
    Domain,
    /// Invalid offset into the input vector.
    Gather,
    /// A coefficient, local derivative or adjoint was not finite.
    NonFinite,
}

/// Failure to construct a plan or evaluate its jet and pullback.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum TaylorError {
    /// A zero order was supplied, or the declared width budget was exceeded.
    Width,
    /// Input, parameter, direction or output seed dimensions disagree.
    Shape,
    /// Malformed SSA dependency or register.
    InvalidTape(BackendError),
    /// The first failing register along the requested dependency.
    Register(usize, TaylorFault),
    /// The supplied seeds or accumulated input gradient are non-finite.
    NonFinite,
    /// Host cancellation was requested.
    Cancelled,
}

impl fmt::Display for TaylorError {
    fn fmt(
        &self,
        f: &mut fmt::Formatter<'_>,
    ) -> fmt::Result {
        match self {
            | Self::Width => {
                f.write_str("Taylor orders must be positive and fit the coefficient budget")
            },
            | Self::Shape => f.write_str("Taylor blocks do not match the tape arity or plan"),
            | Self::InvalidTape(error) => error.fmt(f),
            | Self::Register(index, fault) => {
                write!(f, "Taylor sweep at register {index} failed ({fault:?})")
            },
            | Self::NonFinite => f.write_str("non-finite Taylor seed or accumulated gradient"),
            | Self::Cancelled => f.write_str("Taylor sweep cancelled"),
        }
    }
}

impl std::error::Error for TaylorError {}

/// Coefficient blocks from a forward and reverse Taylor sweep.
#[derive(Clone, Debug, PartialEq)]
pub struct TaylorVjp {
    /// Values of F(X), one contiguous coefficient block per output.
    pub outputs: Vec<f64>,
    /// Values of J(X)ᵀ W, one contiguous coefficient block per input.
    pub gradient: Vec<f64>,
}

impl TaylorPlan {
    /// Construct a layout, checking the per-scalar coefficient budget
    /// before allocating the degree table. An empty list means order zero.
    ///
    /// # Errors
    /// Returns [`TaylorError::Width`] for a zero order, an unrepresentable
    /// width, or more than `max_coefficients` coefficients per register.
    pub fn new(
        orders: &[usize],
        max_coefficients: usize,
    ) -> Result<Self, TaylorError> {
        let mut width = 1usize;
        let mut axes = Vec::new();
        if max_coefficients == 0 {
            return Err(TaylorError::Width);
        }
        for &order in orders {
            let radix = order
                .checked_add(1)
                .filter(|&n| n > 1)
                .ok_or(TaylorError::Width)?;
            axes.push((width, radix));
            width = width
                .checked_mul(radix)
                .filter(|&n| n <= max_coefficients)
                .ok_or(TaylorError::Width)?;
        }
        let mut degrees = Vec::new();
        degrees
            .try_reserve_exact(width)
            .map_err(|_| TaylorError::Width)?;
        degrees.push(0);
        for &(stride, radix) in &axes {
            for k in 1..radix {
                for j in 0..stride {
                    degrees.push(degrees[j] + k);
                }
            }
        }
        Ok(Self { axes, degrees })
    }

    /// Coefficients per scalar, including the constant.
    #[must_use]
    pub const fn width(&self) -> usize {
        self.degrees.len()
    }

    /// Total order of a coefficient. Scanning by order groups the
    /// independent unknowns in a formal implicit-function solve.
    #[must_use]
    pub fn total_degree(
        &self,
        index: usize,
    ) -> Option<usize> {
        self.degrees.get(index).copied()
    }

    /// Flat index of a multi-index in one block, if representable.
    #[must_use]
    pub fn index(
        &self,
        powers: &[usize],
    ) -> Option<usize> {
        if powers.len() != self.axes.len() {
            return None;
        }
        powers
            .iter()
            .zip(&self.axes)
            .try_fold(0, |sum, (&k, &(stride, n))| {
                (k < n).then(|| sum + stride * k)
            })
    }

    /// Compute the mixed derivative of a weighted gradient at `inputs`.
    /// Each direction is repeated the number of times given by its order.
    /// No factorial normalization remains in the returned vector.
    ///
    /// For example, with orders `[1, 1]` and directions `u`, `v` this returns
    /// `D³(wᵀF)(x)[u,v,·]` in one forward and one reverse sweep.
    ///
    /// ```
    /// use rssn::backend::tape::Inst;
    /// use rssn::backend::tape::Tape;
    /// use rssn::backend::tape::TaylorPlan;
    /// let tape = Tape {
    ///     insts: vec![
    ///         Inst::Input(0),
    ///         Inst::Input(1),
    ///         Inst::PowI(0, 2),
    ///         Inst::Mul(2, 1),
    ///     ],
    ///     outputs: vec![3],
    ///     inputs: 2,
    ///     ..Tape::default()
    /// };
    /// let plan = TaylorPlan::new(&[1, 1], 4)?;
    /// let result =
    ///     plan.mixed_gradient(&tape, &[0.0, 0.0], &[], &[1.0], &[&[1.0, 0.0], &[0.0, 1.0]])?;
    /// assert_eq!(result, [2.0, 0.0]);
    /// # Ok::<(), rssn::backend::tape::TaylorError>(())
    /// ```
    ///
    /// # Errors
    /// Reports invalid dimensions or seeds, any [`Tape::taylor_vjp`] failure
    /// or overflow while converting normalized coefficients to derivatives.
    pub fn mixed_gradient(
        &self,
        tape: &Tape,
        inputs: &[f64],
        params: &[f64],
        weights: &[f64],
        directions: &[&[f64]],
    ) -> Result<Vec<f64>, TaylorError> {
        if inputs.len() != tape.inputs
            || weights.len() != tape.outputs.len()
            || directions.len() != self.axes.len()
            || directions.iter().any(|d| d.len() != inputs.len())
        {
            return Err(TaylorError::Shape);
        }
        let mut x = self.blocks(inputs.len())?;
        let mut w = self.blocks(weights.len())?;
        for (block, &value) in x.chunks_exact_mut(self.width()).zip(inputs) {
            block[0] = value;
        }
        for (block, &value) in w.chunks_exact_mut(self.width()).zip(weights) {
            block[0] = value;
        }
        for (&direction, &(stride, _)) in directions.iter().zip(&self.axes) {
            for (block, &value) in x.chunks_exact_mut(self.width()).zip(direction) {
                block[stride] = value;
            }
        }
        let result = tape.taylor_vjp(self, &x, params, &w)?;
        result
            .gradient
            .chunks_exact(self.width())
            .map(|block| {
                let mut value = block[self.width() - 1];
                for &(_, radix) in &self.axes {
                    for n in 2..radix {
                        value *= n as f64;
                    }
                }
                value
                    .is_finite()
                    .then_some(value)
                    .ok_or(TaylorError::NonFinite)
            })
            .collect()
    }

    fn blocks(
        &self,
        count: usize,
    ) -> Result<Jet, TaylorError> {
        let size = count.checked_mul(self.width()).ok_or(TaylorError::Width)?;
        let mut result = Vec::new();
        result
            .try_reserve_exact(size)
            .map_err(|_| TaylorError::Width)?;
        result.resize(size, 0.0);
        Ok(result)
    }
}
