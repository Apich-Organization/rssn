//! Congruence closure by differential use lists and frozen repair waves.
//!
//! The union forest stays fixed between removing obsolete keys and
//! publishing *all* replacements. This permits concurrent table probes
//! and gives proof recording a precise causal cut, including on cycles.

use super::ClassData;
use super::ClassId;
use super::Graph;
use super::NO_USE;
use super::NodeId;
use super::REDUNDANT;
use super::SymbolId;
use super::hash_key;
use crate::graph::id::FastSet;
use crate::kernels::par;

/// Inclusive endpoints. No use cell is mutated except to append to a tail.
#[derive(Clone, Copy, Debug)]
pub(super) struct UseSpan {
    head: u32,
    tail: u32,
}

impl UseSpan {
    pub(super) fn of(data: &ClassData) -> Option<Self> {
        (data.uses_head != NO_USE).then_some(Self {
            head: data.uses_head,
            tail: data.uses_tail,
        })
    }
}

/// A successful lookup against the clean part of the memo table stays
/// valid for the entire wave. A miss may collide with another insertion.
struct Probe {
    hash: u64,
    twin: Option<NodeId>,
}

const TILE: usize = 8192;
const PROBE_GRAIN: usize = 1024;
const ANALYSIS_GRAIN: usize = 512;

/// Number of entries strictly below `key`. Galloping over a gap of length
/// g costs O(log(1+g)) comparisons, including in highly skewed intersections.
fn below(
    sorted: &[SymbolId],
    key: SymbolId,
) -> usize {
    if sorted.first().is_none_or(|&s| s >= key) {
        return 0;
    }
    let mut end = 1_usize;
    while sorted.get(end).is_some_and(|&s| s < key) {
        end = end.saturating_mul(2);
    }
    sorted
        .split_at(end.min(sorted.len()))
        .0
        .partition_point(|&s| s < key)
}

/// Ordered intersection (keep) or difference (drop). The cursor only
/// advances, so dense runs cost linear time.
pub(super) fn filter_free(
    free: &mut Vec<SymbolId>,
    mut names: &[SymbolId],
    keep: bool,
) {
    if names.is_empty() {
        if keep {
            free.clear();
        }
        return;
    }
    free.retain(|&s| {
        names = names.split_at(below(names, s)).1;
        (names.first() == Some(&s)) == keep
    });
}

/// Projection of the child union onto a frozen class set S:
/// `S ∩ (⋃ F_i) = ⋃ (S ∩ F_i)`. Only these bits can survive a meet.
/// Most classes need no heap storage, even with very wide children.
struct Coverage<'a> {
    watched: &'a [SymbolId],
    first: u64,
    extra: Vec<u64>,
    missing: usize,
}

/// Keep whichever side is smaller. Deltas name symbols instead of positions:
/// an earlier update in this tile may already have removed some slots.
struct FreeDelta {
    keep: bool,
    names: Vec<SymbolId>,
}

#[allow(
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    clippy::single_call_fn,
    reason = "A watched slot is matched at most once per source and marked once overall. The bit vector spans exactly the watched indices."
)]
impl<'a> Coverage<'a> {
    fn new(watched: &'a [SymbolId]) -> Self {
        Self {
            watched,
            first: 0,
            extra: vec![0; watched.len().div_ceil(64).saturating_sub(1)],
            missing: watched.len(),
        }
    }

    fn observe(
        &mut self,
        mut source: &[SymbolId],
    ) -> bool {
        let mut wanted = self.watched;
        while let (Some(&s), Some(&t)) = (wanted.first(), source.first()) {
            match s.cmp(&t) {
                | std::cmp::Ordering::Less => wanted = &wanted[below(wanted, t)..],
                | std::cmp::Ordering::Greater => source = &source[below(source, s)..],
                | std::cmp::Ordering::Equal => {
                    let i = self.watched.len() - wanted.len();
                    let word = if i < 64 {
                        &mut self.first
                    } else {
                        &mut self.extra[i / 64 - 1]
                    };
                    let bit = 1_u64 << (i % 64);
                    if *word & bit == 0 {
                        *word |= bit;
                        self.missing -= 1;
                        if self.missing == 0 {
                            return true;
                        }
                    }
                    wanted = &wanted[1..];
                    source = &source[1..];
                },
            }
        }
        self.missing == 0
    }

    fn delta(&self) -> Option<FreeDelta> {
        if self.missing == 0 {
            return None;
        }
        let covered = self.watched.len() - self.missing;
        let keep = covered <= self.missing;
        let mut names = Vec::with_capacity(covered.min(self.missing));
        for (block, &word) in std::iter::once(&self.first).chain(&self.extra).enumerate() {
            let mut selected = if keep { word } else { !word };
            while selected != 0 {
                let i = block * 64 + selected.trailing_zeros() as usize;
                let Some(&symbol) = self.watched.get(i) else {
                    break;
                };
                names.push(symbol);
                selected &= selected - 1;
            }
        }
        Some(FreeDelta { keep, names })
    }
}

impl Graph {
    /// Restores congruence closure and re-propagates analysis data after a
    /// batch of unions. Returns the number of additional unions implied by
    /// congruence. An in-progress wave must finish even on cancellation.
    pub fn rebuild(&mut self) -> u64 {
        let before = self.unions;
        let mut users = Vec::new();
        let mut pairs = Vec::new();
        let mut key = std::mem::take(&mut self.scratch);
        let mut pending = std::mem::take(&mut self.pending);
        while !pending.is_empty() {
            self.frontier(&mut pending, &mut users);
            self.repair_wave(&users, &mut key, &mut pairs);
            std::mem::swap(&mut self.pending, &mut pending);
        }
        self.scratch = key;
        let mut analysis = std::mem::take(&mut self.analysis_pending);
        while !analysis.is_empty() {
            self.frontier(&mut analysis, &mut users);
            for tile in users.chunks(TILE) {
                let updates = par::map_slice(tile, ANALYSIS_GRAIN, |&user| {
                    let target = self.find(user);
                    let free = &self.c(target).free;
                    if free.is_empty() {
                        return None;
                    }
                    let mut coverage = Coverage::new(free);
                    self.visit_free_inputs(user, |run| coverage.observe(run));
                    coverage.delta().map(|delta| (target, delta))
                });
                for (target, delta) in updates.into_iter().flatten() {
                    self.restrict_free(target, &delta);
                }
            }
            std::mem::swap(&mut self.analysis_pending, &mut analysis);
        }
        self.unions.saturating_sub(before)
    }

    /// Lists can only grow by appending and splicing. Consequently older
    /// spans are disjoint from or contained in newer spans. Visit newest
    /// first and discard covered spans without scanning their interiors.
    fn frontier(
        &mut self,
        pending: &mut Vec<UseSpan>,
        users: &mut Vec<NodeId>,
    ) {
        users.clear();
        let stamp = self.next_stamp();
        let mut heads = FastSet::default();
        if pending.len() > 1 {
            heads.extend(pending.iter().map(|span| span.head));
        }
        let nested = !heads.is_empty();
        while let Some(span) = pending.pop() {
            if nested && !heads.contains(&span.head) {
                continue;
            }
            let mut cell = span.head;
            while let Some(&entry) = self.uses.get(cell as usize) {
                if nested && !heads.is_empty() {
                    heads.remove(&cell);
                }
                let node = self.n_mut(entry.node);
                if node.flags & REDUNDANT == 0 && node.stamp != stamp {
                    node.stamp = stamp;
                    users.push(entry.node);
                }
                if cell == span.tail {
                    break;
                }
                cell = entry.next;
            }
        }
    }

    fn probe_parent(
        &self,
        id: NodeId,
        key: &mut Vec<u32>,
    ) -> Probe {
        self.canonical_key(id, key);
        let n = self.n(id);
        let hash = hash_key(n.op, n.payload, key);
        let twin = self.memo_lookup(hash, n.op, n.payload, key);
        Probe { hash, twin }
    }

    fn repair_wave(
        &mut self,
        users: &[NodeId],
        key: &mut Vec<u32>,
        pairs: &mut Vec<(NodeId, NodeId)>,
    ) {
        for &user in users {
            self.memo_remove(user);
        }
        for tile in users.chunks(TILE) {
            if crate::execution::should_split(tile.len(), PROBE_GRAIN) {
                // One key buffer per block. No per-parent allocation or
                // copy of the operand pool, even for wide commutative sums.
                let blocks = tile.chunks(64).collect::<Vec<_>>();
                let probes = par::map_slice(&blocks, 2, |block| {
                    let mut scratch = Vec::new();
                    block
                        .iter()
                        .map(|&id| self.probe_parent(id, &mut scratch))
                        .collect::<Vec<_>>()
                });
                for (&user, probe) in tile.iter().zip(probes.into_iter().flatten()) {
                    let twin = probe.twin.or_else(|| {
                        // This hash may have entered the table since the
                        // read phase. Hash equality alone proves nothing.
                        self.memo
                            .contains_key(&probe.hash)
                            .then(|| self.probe_parent(user, key).twin)
                            .flatten()
                    });
                    if let Some(other) = twin {
                        pairs.push((user, other));
                    } else {
                        self.memo_insert(probe.hash, user);
                    }
                }
            } else {
                for &user in tile {
                    let probe = self.probe_parent(user, key);
                    if let Some(other) = probe.twin {
                        pairs.push((user, other));
                    } else {
                        self.memo_insert(probe.hash, user);
                    }
                }
            }
        }
        // In particular, commutative operand pairing must not observe
        // any unions just discovered by this wave.
        self.record_wave_siblings(pairs);
        for &(user, twin) in pairs.iter() {
            self.n_mut(user).flags |= REDUNDANT;
            self.record_congruence(user, twin);
        }
        for (user, twin) in pairs.drain(..) {
            self.union(user, twin);
        }
    }

    fn restrict_free(
        &mut self,
        target: ClassId,
        delta: &FreeDelta,
    ) {
        let data = self.c_mut(target);
        let before = data.free.len();
        filter_free(&mut data.free, &delta.names, delta.keep);
        if data.free.len() != before {
            let span = UseSpan::of(data);
            self.revision = self.revision.wrapping_add(1);
            self.touch(target);
            self.analysis_pending.extend(span);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::op::core;

    #[test]
    fn projections_apply_by_name_after_earlier_tile_updates() {
        let names = (0..131).map(SymbolId::from_raw).collect::<Vec<_>>();
        let mut first = Coverage::new(&names);
        let mut second = Coverage::new(&names);
        let remaining = names
            .iter()
            .copied()
            .filter(|s| !matches!(s.raw(), 0 | 64 | 130))
            .collect::<Vec<_>>();
        let sparse = [0, 5, 64, 127, 129, 130].map(SymbolId::from_raw);
        assert!(!first.observe(&remaining));
        assert!(!first.observe(&remaining));
        assert!(!second.observe(&sparse));
        let (Some(drop), Some(keep)) = (first.delta(), second.delta()) else {
            panic!("both inputs remove symbols");
        };
        assert!(!drop.keep && drop.names.len() == 3);
        assert!(keep.keep && keep.names == sparse);
        let mut current = names;
        filter_free(&mut current, &drop.names, drop.keep);
        filter_free(&mut current, &keep.names, keep.keep);
        assert_eq!(current, [5, 127, 129].map(SymbolId::from_raw));
    }

    #[test]
    fn projected_children_match_the_full_union_on_skewed_runs() {
        let all = (0..8192).map(SymbolId::from_raw).collect::<Vec<_>>();
        for stride in [1, 2, 17, 63, 128, 4096] {
            let watched = all.iter().step_by(stride).copied().collect::<Vec<_>>();
            let mut coverage = Coverage::new(&watched);
            let mut union = Vec::new();
            for step in [127, 17, 3, 1] {
                let run = all.iter().step_by(step).copied().collect::<Vec<_>>();
                union.extend_from_slice(&run);
                union.sort_unstable();
                union.dedup();
                let complete = coverage.observe(&run);
                let mut expected = watched.clone();
                expected.retain(|s| union.binary_search(s).is_ok());
                let mut actual = watched.clone();
                if let Some(delta) = coverage.delta() {
                    filter_free(&mut actual, &delta.names, delta.keep);
                }
                assert_eq!(expected, actual);
                assert_eq!(complete, watched == actual);
                if complete {
                    break;
                }
            }
        }
    }

    #[test]
    fn scope_projection_removes_bound_names_only_in_the_body() {
        use crate::graph::op::Arity;
        use crate::graph::op::OpDescriptor;

        let mut g = Graph::new();
        let op = g
            .ops_mut()
            .register(OpDescriptor::new("scope_projection", Arity::Fixed(3)).binder(1, 0b1))
            .unwrap_or(crate::graph::OpId::NONE);
        let [a, x, b] = ["a", "x", "b"].map(|s| g.sym(s));
        let body = g.node(core::ADD, &[a, x, b]);
        let zero = g.int(0);
        let scoped = g.node(op, &[body, x, zero]);
        let outside = g.node(op, &[body, x, x]);
        let reduced = g.node(core::MUL, &[x, b]);
        g.union(body, reduced);
        g.rebuild();
        assert_eq!(g.free_symbols(g.find(scoped)), g.free_symbols(g.find(b)));
        assert_eq!(
            g.free_symbols(g.find(outside)),
            g.free_symbols(g.find(reduced))
        );
        assert_eq!(g.validate(), Ok(()));
    }

    #[test]
    fn frozen_selectors_keep_their_raw_input_even_after_a_merge() {
        use crate::graph::Arity;
        use crate::graph::OpDescriptor;
        use crate::graph::OpFlags;
        let mut g = Graph::new();
        let select = g
            .ops_mut()
            .register(OpDescriptor::new("deferred", Arity::Fixed(3)).flags(OpFlags::DEFER_BRANCHES))
            .unwrap_or(crate::graph::OpId::NONE);
        let x = g.sym("x");
        let cond = g.node(core::EQ, &[x, x]);
        let one = g.int(1);
        let two = g.int(2);
        let node = g.node(select, &[cond, one, two]);
        g.union(cond, one);
        g.rebuild();
        assert_eq!(g.free_symbols(g.find(node)), g.free_symbols(g.find(x)));
    }

    #[test]
    fn dirty_spans_survive_overlapping_unions_and_late_parents() {
        let mut g = Graph::new();
        let [a, b, c, d] = ["a", "b", "c", "d"].map(|s| g.sym(s));
        let base = g.node(core::POW, &[a, b]);
        let other = g.node(core::POW, &[b, a]);
        let inner = g.node(core::POW, &[c, d]);
        let outer = g.node(core::POW, &[inner, inner]);
        let reference = g.node(core::POW, &[base, base]);
        g.union(c, d);
        g.union(a, b);
        let late = g.node(core::POW, &[c, a]);
        g.union(a, c);
        let cells = g.uses.len();
        g.rebuild();
        for id in [other, inner, late] {
            assert!(g.same(base, id));
        }
        assert!(g.same(outer, reference));
        assert_eq!(g.free_symbols(g.find(outer)), []);
        assert_eq!(g.uses.len(), cells);
        assert_eq!(g.validate(), Ok(()));
        assert_eq!(g.rebuild(), 0);
    }

    #[test]
    fn frozen_probes_handle_collisions_among_dirty_and_clean_nodes() {
        let mut g = Graph::new();
        let [x, y, z] = ["x", "y", "z"].map(|s| g.sym(s));
        let mut triples = Vec::new();
        for i in 0..1100 {
            let v = g.sym(&format!("u{i}"));
            let a = g.node(core::POW, &[x, v]);
            let b = g.node(core::POW, &[y, v]);
            let c = g.node(core::POW, &[z, v]);
            triples.push([a, b, c]);
        }
        g.union(x, y);
        g.union(x, z);
        let cells = g.uses.len();
        assert_eq!(g.rebuild(), 2200);
        for [a, b, c] in triples {
            assert!(g.same(a, b) && g.same(b, c));
            assert_eq!(g.free_symbols(g.find(a)).len(), 1);
        }
        assert_eq!(g.uses.len(), cells);
        assert_eq!(g.parents(g.find(x)).len(), 1100);
    }
}
