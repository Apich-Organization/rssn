//! An ordered semijoin forest for repeated holes under rigid operators.
//!
//! Every edge points from an earlier row to a later one. At most one
//! incoming edge is chosen per row. In reverse order, a child's bucket
//! therefore already excludes all dead ends in its indexed descendants.
//! A multivalued projection abandons that edge, never a possible witness.
//! The full solver checks the remaining constraints, including injectivity.

use super::Bindings;
use super::ClassId;
use super::Graph;
use super::NONE;
use super::OpId;
use super::Pat;
use super::Plan;
use super::spend;
use crate::graph::op::OpFlags;
use std::cmp::Reverse;

#[derive(Debug, Clone, Copy, Default)]
pub(super) enum Route {
    #[default]
    Independent,
    Lookup {
        row: usize,
        offset: usize,
    },
}

#[derive(Debug, Clone, Copy)]
pub(super) struct Step {
    parent: usize,
    op: OpId,
    arity: usize,
    slot: usize,
}

#[derive(Debug, Clone, Copy)]
pub(super) struct Pair {
    var: u32,
    left: usize,
    right: usize,
    paths: [usize; 2],
}

enum Key {
    Impossible,
    Ambiguous,
    Unique(ClassId),
}

fn project(
    graph: &Graph,
    mut class: ClassId,
    path: &[Step],
    fuel: &mut usize,
) -> Key {
    for step in path.iter().rev() {
        let mut next = None;
        for node in graph.enodes(class) {
            if !spend(fuel, 1) {
                return Key::Ambiguous;
            }
            if graph.op(node) == step.op && graph.children(node).len() == step.arity {
                let key = graph.find(graph.children(node)[step.slot]);
                if next.is_some_and(|id| id != key) {
                    return Key::Ambiguous;
                }
                next = Some(key);
            }
        }
        let Some(child) = next else {
            return Key::Impossible;
        };
        class = child;
    }
    Key::Unique(class)
}

impl Plan {
    /// Share paths by parent pointer, even for a long pattern with a
    /// variable at every level. Count bare occurrences in the same pass.
    pub(super) fn index_holes(
        &mut self,
        graph: &Graph,
        pats: &[Pat],
        fuel: &mut usize,
    ) -> bool {
        self.paths.clear();
        self.pairs.clear();
        let joins = self.columns.len() >= 8
            && pats.len() >= 2
            && pats.iter().any(|pat| matches!(pat, Pat::Node(..)));
        let mut stack = Vec::new();
        for (row, pat) in pats.iter().enumerate() {
            let mut current = (pat, NONE, joins);
            loop {
                let (term, path, ordered) = current;
                match term {
                    | Pat::Var(var) => {
                        let item = self.occurrences.entry(*var).or_default();
                        if matches!(pat, Pat::Var(_)) {
                            item.count += 1;
                        } else {
                            item.nested = true;
                        }
                        if !ordered {
                            item.blocked = true;
                        } else if let Some((left, source)) = item.anchor {
                            if left != row && !item.blocked {
                                self.pairs.push(Pair {
                                    var: *var,
                                    left,
                                    right: row,
                                    paths: [path, source],
                                });
                            }
                        } else {
                            item.anchor = Some((row, path));
                        }
                    },
                    | Pat::Node(op, args) => {
                        if !spend(fuel, args.len().div_ceil(64)) {
                            return false;
                        }
                        let rigid =
                            ordered && !graph.ops().get(*op).flags.has(OpFlags::COMMUTATIVE);
                        for (slot, arg) in args.iter().enumerate().rev() {
                            let child = if rigid {
                                let index = self.paths.len();
                                self.paths.push(Step {
                                    parent: path,
                                    op: *op,
                                    arity: args.len(),
                                    slot,
                                });
                                index
                            } else {
                                NONE
                            };
                            stack.push((arg, child, rigid));
                        }
                    },
                    | _ => {},
                }
                let Some(next) = stack.pop() else { break };
                current = next;
            }
        }
        true
    }

    pub(super) fn index_joins(
        &mut self,
        graph: &Graph,
        bindings: &Bindings<'_>,
        fuel: &mut usize,
    ) -> bool {
        self.links.clear();
        self.pairs
            .sort_unstable_by_key(|p| (Reverse(p.right), p.left, p.var, p.paths));
        let n = self.columns.len();
        let mut path = Vec::new();
        for &Pair {
            left,
            right,
            var,
            paths,
        } in &self.pairs
        {
            if !matches!(self.rows[right].route, Route::Independent)
                || self.rows[right].echo != NONE
                || self
                    .occurrences
                    .get(&var)
                    .is_none_or(|item| item.blocked || !item.nested)
                || !bindings.plain(var)
            {
                continue;
            }
            if !spend(fuel, n) {
                return false;
            }
            let base = self.links.len();
            self.links.resize(base + 2 * n, NONE);
            self.last.clear();
            // Prepending right-hand occurrences in reverse order preserves
            // the lexicographic match prefix, including for nonadjacent twins.
            let mut unique = true;
            for (row, mut address) in [right, left].into_iter().zip(paths) {
                path.clear();
                while address != NONE {
                    let step = self.paths[address];
                    path.push(step);
                    address = step.parent;
                }
                for col in (0..n).rev() {
                    if !self.accepts(row, col) {
                        continue;
                    }
                    match project(graph, self.columns[col].class, &path, fuel) {
                        | Key::Impossible => {},
                        | Key::Ambiguous => {
                            unique = false;
                            break;
                        },
                        | Key::Unique(key) if row == right => {
                            self.links[base + n + col] = self.last.insert(key, col).unwrap_or(NONE);
                        },
                        | Key::Unique(key) => {
                            self.links[base + col] = self.last.get(&key).copied().unwrap_or(NONE);
                        },
                    }
                }
                if !unique {
                    break;
                }
            }
            if !unique {
                self.links.truncate(base);
                continue;
            }
            // Row zero's bitset is shared. Give each parent its own copy
            // before intersection. No earlier edge can yet point to left.
            let mut offset = self.rows[left].offset;
            let stride = n.div_ceil(64);
            if offset == 0 {
                offset = self.domains.len();
                self.domains.extend_from_within(..stride);
                self.rows[left].offset = offset;
            }
            for col in 0..n {
                if self.links[base + col] == NONE {
                    self.domains[offset + col / 64] &= !(1 << (col % 64));
                }
            }
            if self.domains[offset..offset + stride]
                .iter()
                .all(|&word| word == 0)
            {
                return false;
            }
            self.rows[right].route = Route::Lookup {
                row: left,
                offset: base,
            };
        }
        *fuel > 0
    }

    pub(super) fn next_candidate(
        &self,
        row: usize,
        cursor: usize,
    ) -> Option<usize> {
        match self.rows[row].route {
            | Route::Independent => self.next_in_domain(row, cursor),
            | Route::Lookup { row: anchor, offset } => {
                let col = if cursor == 0 {
                    self.links[offset + self.rows[anchor].choice]
                } else {
                    self.links[offset + self.columns.len() + cursor - 1]
                };
                (col != NONE).then_some(col)
            },
        }
    }
}
