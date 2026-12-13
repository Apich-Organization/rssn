//! Exact optimization of the small incidence cores. The state forgets
//! operand names: future savings depend only on the multiset of supports.
//! A contraction on *any subset* of an intersection permits crossing
//! rectangles, e.g. sharing a+b in two sums but a+c in the third.
//!
//! The cycle rank of the bipartite incidence graph bounds the remaining
//! saving. Contracting k shared uses removes k edges. If both old columns
//! survive it adds a vertex and splits a component into at most three.
//! Each disappearing column reduces both counts by one. The cycle rank
//! therefore drops by at least k-1, exactly the gain being charged.

use std::collections::HashMap;

type Support = u32;

#[derive(Clone, Copy)]
pub(super) struct Choice {
    pub(super) left: Support,
    pub(super) right: Support,
    pub(super) used: Support,
}

#[derive(Default, Clone, Copy)]
pub(super) struct Optimum {
    saving: u32,
    pub(super) choice: Option<Choice>,
}

fn rank(state: &[Support]) -> u32 {
    let mut components = Vec::<Support>::new();
    let mut edges = 0_u32;
    for &mask in state {
        edges = edges.saturating_add(mask.count_ones());
        let mut merged = mask;
        components.retain(|&part| {
            if part & mask == 0 {
                true
            } else {
                merged |= part;
                false
            }
        });
        components.push(merged);
    }
    for mask in components {
        edges = edges.saturating_sub(mask.count_ones().saturating_sub(1));
    }
    edges.saturating_sub(state.len() as u32)
}

fn contract(
    state: &[Support],
    i: usize,
    j: usize,
    used: Support,
) -> Vec<Support> {
    let mut next = Vec::with_capacity(state.len().saturating_add(1));
    for (index, &mask) in state.iter().enumerate() {
        let residual = if index == i || index == j {
            mask & !used
        } else {
            mask
        };
        if residual.count_ones() >= 2 {
            next.push(residual);
        }
    }
    next.push(used);
    next.sort_unstable();
    next
}

#[derive(Default)]
pub(super) struct Optimizer {
    table: HashMap<Vec<Support>, Optimum>,
}

impl Optimizer {
    fn solve(
        &mut self,
        state: Vec<Support>,
    ) -> Option<Optimum> {
        if let Some(&known) = self.table.get(&state) {
            return Some(known);
        }
        if crate::cancellation::is_cancelled() {
            return None;
        }
        let ceiling = rank(&state);
        let mut best = Optimum::default();
        let mut pairs = Vec::new();
        for (i, &left) in state.iter().enumerate() {
            if i > 0 && state.get(i.saturating_sub(1)) == Some(&left) {
                continue;
            }
            for (j, &right) in state.iter().enumerate().skip(i.saturating_add(1)) {
                if j > i.saturating_add(1) && state.get(j.saturating_sub(1)) == Some(&right) {
                    continue;
                }
                let shared = left & right;
                if shared.count_ones() >= 2 {
                    pairs.push((std::cmp::Reverse(shared.count_ones()), i, j, left, right));
                }
            }
        }
        pairs.sort_unstable();
        'pairs: for (_, i, j, left, right) in pairs {
            let intersection = left & right;
            let mut used = intersection;
            while used != 0 {
                let gain = used.count_ones().saturating_sub(1);
                if gain > 0 {
                    let child = contract(&state, i, j, used);
                    if gain.saturating_add(rank(&child)) > best.saving {
                        let found = self.solve(child)?.saving.saturating_add(gain);
                        if found > best.saving {
                            best = Optimum {
                                saving: found,
                                choice: Some(Choice { left, right, used }),
                            };
                            if found == ceiling {
                                break 'pairs;
                            }
                        }
                    }
                }
                used = used.saturating_sub(1) & intersection;
            }
        }
        self.table.insert(state, best);
        Some(best)
    }

    pub(super) fn choose(
        &mut self,
        mut state: Vec<Support>,
    ) -> Option<Optimum> {
        state.sort_unstable();
        self.solve(state)
    }
}
