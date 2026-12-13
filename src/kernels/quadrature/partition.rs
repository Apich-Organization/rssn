//! Shared pairwise quadrature totals and deterministic scheduling.

use std::cmp::Ordering;

use super::Integral;

#[derive(Clone, Copy, Default)]
pub(super) struct Estimate {
    pub(super) value: f64,
    pub(super) error: f64,
}

impl Estimate {
    fn merge(
        self,
        right: Self,
    ) -> Self {
        Self {
            value: self.value + right.value,
            error: self.error + right.error,
        }
    }

    pub(super) fn integral(
        self,
        evaluations: usize,
        tolerance: f64,
    ) -> Integral {
        Integral {
            value: self.value,
            error: self.error,
            evaluations,
            converged: self.error <= tolerance,
        }
    }
}

/// Keeps a pairwise reduction of the panel estimates in insertion order.
/// Revising a panel touches only its ancestors, without subtracting an old
/// contribution from a rounded total.
pub(super) struct Totals {
    nodes: Vec<Estimate>,
    pub(super) leaves: usize,
}

impl Totals {
    pub(super) fn new() -> Self {
        Self {
            nodes: vec![Estimate::default(); 2],
            leaves: 0,
        }
    }

    pub(super) fn combined(&self) -> Estimate {
        self.nodes[1]
    }

    pub(super) fn set(
        &mut self,
        leaf: usize,
        estimate: Estimate,
    ) {
        let mut index = self.nodes.len() / 2 + leaf;
        self.nodes[index] = estimate;
        while index > 1 {
            index /= 2;
            self.nodes[index] = self.nodes[2 * index].merge(self.nodes[2 * index + 1]);
        }
    }

    pub(super) fn push(
        &mut self,
        estimate: Estimate,
    ) {
        let capacity = self.nodes.len() / 2;
        if self.leaves == capacity {
            // The previous tree becomes the entire left subtree. Copying by
            // level preserves its rounded partial sums exactly.
            self.nodes.resize(self.nodes.len() * 2, Estimate::default());
            let mut width = capacity;
            while width > 0 {
                self.nodes.copy_within(width..2 * width, 2 * width);
                self.nodes[3 * width..4 * width].fill(Estimate::default());
                width /= 2;
            }
        }
        self.set(self.leaves, estimate);
        self.leaves += 1;
    }
}

/// Endpoints plus the lookup index and error that determine refinement order.
pub(super) struct Panel<T> {
    pub(super) data: T,
    pub(super) lo: f64,
    pub(super) hi: f64,
    pub(super) leaf: usize,
    pub(super) error: f64,
}

impl<T> PartialEq for Panel<T> {
    fn eq(
        &self,
        other: &Self,
    ) -> bool {
        self.cmp(other).is_eq()
    }
}

impl<T> Eq for Panel<T> {}

impl<T> PartialOrd for Panel<T> {
    fn partial_cmp(
        &self,
        other: &Self,
    ) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl<T> Ord for Panel<T> {
    fn cmp(
        &self,
        other: &Self,
    ) -> Ordering {
        self.error
            .total_cmp(&other.error)
            .then_with(|| other.leaf.cmp(&self.leaf))
    }
}
