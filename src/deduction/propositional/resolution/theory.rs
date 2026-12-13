//! A column separates components only if it is literally a different
//! linear atom (including the argument of a square). A partition is just
//! a search heuristic: every learned clause must have its own arithmetic
//! refutation on exactly the rows named by the clause.

use std::collections::BTreeMap;

use super::Certificate;
use super::Comparison;
use super::Step;
use super::linear;
use crate::kernels::par;

struct Component {
    rows: Vec<usize>,
    last_attempt: Vec<usize>,
}

pub(super) struct Oracle {
    components: Vec<Component>,
    pending: Vec<Step>,
    fuel: usize,
}

fn components(rows: &BTreeMap<usize, Comparison>) -> Vec<Component> {
    let mut incidence = BTreeMap::new();
    for (&id, row) in rows {
        for column in row.form.coefficients.keys() {
            incidence.entry(column).or_insert_with(Vec::new).push(id);
        }
    }
    let mut visited = std::collections::BTreeSet::new();
    let mut result = Vec::new();
    for &seed in rows.keys() {
        if !visited.insert(seed) {
            continue;
        }
        let mut pending = vec![seed];
        let mut group = Vec::new();
        while let Some(id) = pending.pop() {
            group.push(id);
            if let Some(row) = rows.get(&id) {
                for column in row.form.coefficients.keys() {
                    if let Some(neighbors) = incidence.remove(column) {
                        pending.extend(neighbors.into_iter().filter(|&v| visited.insert(v)));
                    }
                }
            }
        }
        group.sort_unstable();
        result.push(Component {
            rows: group,
            last_attempt: Vec::new(),
        });
    }
    result
}

fn minimize(
    demands: &[usize],
    rows: &[Comparison],
    proof: Certificate,
    fuel: &mut usize,
) -> Option<Step> {
    let mut used = vec![false; demands.len()];
    if !linear::check_with_usage(rows, None, &proof, |i| {
        if let Some(hit) = used.get_mut(i) {
            *hit = true;
        }
    }) {
        return None;
    }
    if used.contains(&false) {
        // Removing a row can renumber the implicit square axioms. Re-solve
        // on the core, rather than copying indices from a larger system.
        let core: Vec<_> = rows
            .iter()
            .zip(&used)
            .filter(|&(_, &keep)| keep)
            .map(|(row, _)| row.clone())
            .collect();
        if let Some(smaller) = linear::search_with_fuel(&core, None, fuel) {
            let demands = demands
                .iter()
                .zip(used)
                .filter(|&(_, keep)| keep)
                .map(|(&id, _)| id)
                .collect();
            return Some(Step::Theory {
                demands,
                proof: smaller,
            });
        }
    }
    Some(Step::Theory {
        demands: demands.to_vec(),
        proof,
    })
}

fn attempt(
    rows: &BTreeMap<usize, Comparison>,
    demands: &[usize],
    fuel: &mut usize,
) -> Option<Step> {
    let premises = demands
        .iter()
        .map(|id| rows.get(id).cloned())
        .collect::<Option<Vec<_>>>()?;
    let proof = linear::search_with_fuel(&premises, None, fuel)?;
    minimize(demands, &premises, proof, fuel)
}

impl Oracle {
    pub(super) fn new(rows: &BTreeMap<usize, Comparison>) -> Self {
        Self {
            components: components(rows),
            pending: Vec::new(),
            fuel: linear::MAX_COMBINATIONS,
        }
    }

    pub(super) fn conflict(
        &mut self,
        rows: &BTreeMap<usize, Comparison>,
        active: impl Fn(usize) -> bool,
    ) -> Option<Step> {
        // Several components may have closed at the same fixed point.
        // Consume any still-active explanations before scheduling more.
        if let Some(index) = self.pending.iter().rposition(|step| {
            matches!(step, Step::Theory { demands, .. } if demands.iter().copied().all(&active))
        }) {
            return Some(self.pending.remove(index));
        }
        // Every remaining explanation lost a demand. Its component must
        // change below, so the next activation will be reconsidered.
        self.pending.clear();
        let mut changed = Vec::new();
        for group in &mut self.components {
            let demands: Vec<_> = group.rows.iter().copied().filter(|&v| active(v)).collect();
            if demands != group.last_attempt {
                group.last_attempt = demands;
                if !group.last_attempt.is_empty() {
                    changed.push(group.last_attempt.as_slice());
                }
            }
        }
        // Split a single work budget deterministically. Idle components
        // return unspent fuel to the next decision level.
        let share = self.fuel.checked_div(changed.len())?;
        let results = par::map_slice(&changed, 8, |demands| {
            let mut fuel = share;
            let conflict = attempt(rows, demands, &mut fuel);
            (conflict, share.saturating_sub(fuel))
        });
        let mut limited = Vec::new();
        for (demands, (conflict, spent)) in changed.into_iter().zip(results) {
            self.fuel = self.fuel.saturating_sub(spent);
            if let Some(step) = conflict {
                self.pending.push(step);
            } else if spent == share {
                limited.push(demands);
            }
        }
        // Recycle unused shares for components that hit their allowance.
        // Retry in component order so the result is independent of Rayon.
        for demands in limited {
            if self.fuel <= share {
                break;
            }
            if let Some(step) = attempt(rows, demands, &mut self.fuel) {
                self.pending.push(step);
            }
        }
        self.pending.reverse();
        self.pending.pop()
    }
}
