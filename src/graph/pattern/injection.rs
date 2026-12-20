//! Domain-consistent filtering of the all-different relaxation of AC matching.
//!
//! Match constrained pattern rows to operand *occurrences*. A displacement
//! arc i -> j means i can take j's matched operand. Rows reaching a spare
//! operand can always be displaced. Elsewhere only alternating cycles in
//! the tight subgraph preserve a full matching. Universally compatible rows
//! need no matching of their own: m <= n guarantees room for them afterwards.
//! Bindings and nested terms are still checked by the ordinary solver.
//!
//! The filtering pass walks only set domain bits. An iterative Tarjan stack
//! doubles as a certificate of reachability to a spare column. Tight SCCs
//! close in sink order, so the existing universal domain is also a mask of
//! columns still available outside completed components. No displacement
//! matrix, transposed arcs or per-component bitmaps are materialized.
#![allow(
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    reason = "row and column indices come from the same rectangular assignment and bitset bounds"
)]

mod join;

use super::Graph;
use super::NodeId;
use super::OpId;
use super::Pat;
use crate::graph::id::ClassId;
use crate::graph::id::FastMap;
use join::Route;

const NONE: usize = usize::MAX;
const TIGHT: usize = usize::MAX - 1;

/// Multi-operand captures, including the one being formed by this
/// assignment, must never be treated as plain class-valued variables.
pub(super) struct Bindings<'a> {
    pub(super) subst: &'a [NodeId],
    pub(super) multi: &'a [(u32, OpId, Vec<NodeId>)],
    pub(super) absorbing: Option<u32>,
}

impl Bindings<'_> {
    fn plain(
        &self,
        var: u32,
    ) -> bool {
        self.absorbing != Some(var)
            && !self.multi.iter().any(|(slot, _, _)| *slot == var)
            && self.subst.get(var as usize).is_some_and(|id| id.is_none())
    }
}

#[derive(Default, Debug)]
struct Occurrences {
    count: usize,
    last: Option<usize>,
    nested: bool,
    anchor: Option<(usize, usize)>,
    blocked: bool,
}

#[derive(Debug)]
struct Column {
    class: ClassId,
    previous: usize,
    next: usize,
    owner: usize,
}

#[derive(Debug)]
struct Row {
    /// Offset into the packed matrix. Row zero is the universal domain.
    offset: usize,
    /// Previous occurrence of this bare hole, if linked.
    echo: usize,
    /// Enumeration state, independent of the relaxation's matching.
    cursor: usize,
    choice: usize,
    route: Route,
}

/// One workspace per open AC assignment, recycled across candidate roots.
#[derive(Debug, Default)]
pub(super) struct Plan {
    columns: Vec<Column>,
    first_unused: usize,
    rows: Vec<Row>,
    domains: Vec<u64>,
    last: FastMap<ClassId, usize>,
    constrained: Vec<usize>,
    matched: Vec<usize>,
    queue: Vec<usize>,
    parent: Vec<usize>,
    visited: Vec<usize>,
    stack: Vec<(usize, usize)>,
    links: Vec<usize>,
    paths: Vec<join::Step>,
    pairs: Vec<join::Pair>,
    occurrences: FastMap<u32, Occurrences>,
}

fn next_bit(
    words: &[u64],
    start: usize,
) -> Option<usize> {
    let first = start / 64;
    let mut bits = words.get(first)? & (u64::MAX << (start % 64));
    let mut index = first;
    while bits == 0 {
        index += 1;
        bits = *words.get(index)?;
    }
    Some(64 * index + bits.trailing_zeros() as usize)
}

impl Plan {
    fn index_columns(
        &mut self,
        graph: &Graph,
        children: &[NodeId],
    ) {
        self.first_unused = 0;
        self.columns.clear();
        self.last.clear();
        for (i, &child) in children.iter().enumerate() {
            let class = graph.find(child);
            let previous = if children.len() <= 8 {
                self.columns.iter().rposition(|c| c.class == class)
            } else {
                self.last.insert(class, i)
            };
            if let Some(pos) = previous {
                self.columns[pos].next = i;
            }
            self.columns.push(Column {
                class,
                previous: previous.unwrap_or(NONE),
                next: NONE,
                owner: NONE,
            });
        }
    }

    /// The domain of a repeated hole can only use classes with enough
    /// occurrences. A hole that might also absorb a nested product must
    /// instead use the solver's multiset comparison.
    pub(super) fn prepare(
        &mut self,
        graph: &Graph,
        pats: &[Pat],
        children: &[NodeId],
        bindings: &Bindings<'_>,
        fuel: &mut usize,
    ) -> bool {
        let n = children.len();
        let stride = n.div_ceil(64);
        if pats.len() > n || !spend(fuel, stride) {
            return false;
        }
        self.index_columns(graph, children);
        self.rows.clear();
        self.domains.clear();
        self.domains.resize(stride, u64::MAX);
        if !n.is_multiple_of(64) {
            self.domains[stride - 1] = (1_u64 << (n % 64)) - 1;
        }
        self.constrained.clear();
        self.occurrences.clear();
        let indexed = pats.len() > 8 || pats.iter().any(|pat| matches!(pat, Pat::Node(..)));
        if indexed && !self.index_holes(graph, pats, fuel) {
            return false;
        }
        for (i, pat) in pats.iter().enumerate() {
            let mut echo = NONE;
            let mut multiplicity = 1;
            let mut bound = None;
            if let Pat::Var(v) = pat
                && let Some(&node) = bindings.subst.get(*v as usize)
            {
                if !node.is_none() {
                    bound = Some(graph.find(node));
                } else if bindings.plain(*v) {
                    if let Some(item) = self.occurrences.get_mut(v) {
                        if !item.nested {
                            echo = item.last.replace(i).unwrap_or(NONE);
                            multiplicity = item.count;
                        }
                    } else if !indexed {
                        echo = pats[..i].iter().rposition(|p| p == pat).unwrap_or(NONE);
                        multiplicity = pats.iter().filter(|&p| p == pat).count();
                    }
                }
            }
            let mut offset = 0;
            if (bound.is_some() || !matches!(pat, Pat::Var(_)) || multiplicity > 1)
                && (echo == NONE || self.rows[echo].offset != 0)
            {
                if !spend(fuel, stride) {
                    return false;
                }
                offset = self.domains.len();
                self.domains.resize(offset + stride, 0);
                if echo == NONE {
                    let mut count = 0;
                    for (j, col) in self.columns.iter().enumerate() {
                        if col.previous != NONE {
                            continue;
                        }
                        let compatible = match pat {
                            | Pat::Node(op, args) => {
                                let desc = graph.ops().get(*op);
                                let mut found = false;
                                for id in graph.enodes(col.class) {
                                    if !spend(fuel, 1) {
                                        return false;
                                    }
                                    if graph.op(id) != *op {
                                        continue;
                                    }
                                    let len = graph.children(id).len();
                                    if len == args.len()
                                        || (len > args.len()
                                            && args.len() >= 2
                                            && matches!(args.last(), Some(Pat::Var(_)))
                                            && desc.flags.has(super::OpFlags::COMMUTATIVE)
                                            && desc.flags.has(super::OpFlags::ASSOCIATIVE)
                                            && desc.arity.accepts(len - args.len() + 1))
                                    {
                                        found = true;
                                        break;
                                    }
                                }
                                found
                            },
                            | Pat::Num(value) => graph.class_number(col.class) == Some(value),
                            | Pat::Exact(id) => graph.find(*id) == col.class,
                            | Pat::Var(_) => bound.is_none_or(|class| class == col.class),
                        };
                        if *fuel == 0 {
                            return false;
                        }
                        if !compatible {
                            continue;
                        }
                        let mut k = j;
                        for _ in 1..multiplicity {
                            k = self.columns[k].next;
                            if k == NONE {
                                break;
                            }
                        }
                        if k == NONE {
                            continue;
                        }
                        k = j;
                        while k != NONE {
                            self.domains[offset + k / 64] |= 1 << (k % 64);
                            count += 1;
                            k = self.columns[k].next;
                        }
                    }
                    if count == 0 {
                        return false;
                    }
                    if count == n {
                        self.domains.truncate(offset);
                        offset = 0;
                    }
                } else {
                    let source = self.rows[echo].offset;
                    self.domains.copy_within(source..source + stride, offset);
                }
                if offset != 0 {
                    self.constrained.push(i);
                }
            }
            self.rows.push(Row {
                offset,
                echo,
                cursor: 0,
                choice: NONE,
                route: Route::Independent,
            });
        }
        if !self.filter(fuel) {
            return false;
        }
        !indexed || self.index_joins(graph, bindings, fuel)
    }

    fn accepts(
        &self,
        row: usize,
        column: usize,
    ) -> bool {
        let offset = self.rows[row].offset;
        self.domains[offset + column / 64] & (1 << (column % 64)) != 0
    }

    fn next_in_domain(
        &self,
        row: usize,
        start: usize,
    ) -> Option<usize> {
        let offset = self.rows[row].offset;
        next_bit(
            &self.domains[offset..offset + self.columns.len().div_ceil(64)],
            start,
        )
    }

    /// Augment through a breadth-first alternating forest. Rewire only
    /// after a free column was reached, in reverse order along the path.
    fn augment(
        &mut self,
        root: usize,
        fuel: &mut usize,
    ) -> bool {
        self.queue.clear();
        self.queue.push(root);
        self.visited[root] = root;
        let mut head = 0;
        while head < self.queue.len() {
            let row = self.queue[head];
            head += 1;
            if !spend(fuel, self.columns.len().div_ceil(64)) {
                return false;
            }
            let mut cursor = 0;
            while let Some(column) = self.next_in_domain(row, cursor) {
                cursor = column + 1;
                let owner = self.columns[column].owner;
                if owner == NONE {
                    let (mut r, mut c) = (row, column);
                    loop {
                        self.columns[c].owner = r;
                        c = std::mem::replace(&mut self.matched[r], c);
                        if r == root {
                            return true;
                        }
                        r = self.parent[r];
                    }
                }
                if self.visited[owner] != root {
                    self.visited[owner] = root;
                    self.parent[owner] = row;
                    self.queue.push(owner);
                }
            }
        }
        false
    }

    fn filter(
        &mut self,
        fuel: &mut usize,
    ) -> bool {
        if self.constrained.is_empty() || self.rows.len() < 2 {
            return true;
        }
        let m = self.rows.len();
        self.visited.clear();
        self.visited.resize(m, NONE);
        self.parent.resize(m, NONE);
        self.matched.resize(m, NONE);
        for i in 0..self.constrained.len() {
            if !self.augment(self.constrained[i], fuel) {
                return false;
            }
        }
        // Reuse the alternating-forest storage. A row is unseen (NONE),
        // releasable (0), on the active stack (one-based slot), or in a
        // closed tight component (TIGHT). A slot can be reused after a
        // pop: a finished vertex is never consulted for its old rank.
        self.visited.fill(NONE);
        self.queue.clear();
        self.stack.clear();
        let mut charged = false;
        for i in 0..self.constrained.len() {
            let root = self.constrained[i];
            if self.visited[root] != NONE {
                continue;
            }
            self.stack.push((root, 0));
            while let Some((row, cursor)) = self.stack.pop() {
                if cursor == 0 {
                    self.queue.push(row);
                    self.visited[row] = self.queue.len();
                    self.parent[row] = self.queue.len(); // Tarjan low link
                }
                if let Some(col) = self.next_in_domain(row, cursor) {
                    let owner = self.columns[col].owner;
                    if owner == NONE || self.visited[owner] == 0 {
                        // Every active vertex reaches this path: a returned
                        // subtree still on the stack has a low link to an
                        // earlier active vertex, ultimately a DFS ancestor.
                        // The whole stack therefore reaches a spare. Its
                        // unexamined outgoing edges cannot change that fact.
                        for active in self.queue.drain(..) {
                            self.visited[active] = 0;
                        }
                        self.stack.clear();
                    } else {
                        self.stack.push((row, col + 1));
                        if self.visited[owner] == NONE {
                            self.stack.push((owner, 0));
                        } else if self.visited[owner] != TIGHT {
                            self.parent[row] = self.parent[row].min(self.visited[owner]);
                        }
                    }
                    continue;
                }

                if self.parent[row] < self.visited[row] {
                    if let Some(&(caller, _)) = self.stack.last() {
                        self.parent[caller] = self.parent[caller].min(self.parent[row]);
                    }
                    continue;
                }
                // The first closed SCC proves that not every constrained
                // row reaches a spare. Charge exactly the previous tight
                // pass tariff once, before changing any domain.
                if !charged {
                    let count = self.constrained.len();
                    if !spend(fuel, count.saturating_mul(count).div_ceil(64)) {
                        return false;
                    }
                    charged = true;
                }
                // Every outgoing arc of this SCC stays inside it or leads
                // to an already closed SCC. Intersect *all* member rows
                // before reserving any of their own matched columns.
                let start = self.visited[row] - 1;
                for slot in start..self.queue.len() {
                    self.keep_unreserved(self.queue[slot]);
                }
                for member in self.queue.drain(start..) {
                    self.visited[member] = TIGHT;
                    let col = self.matched[member];
                    self.domains[col / 64] &= !(1_u64 << (col % 64));
                }
            }
        }
        // Releasable rows can precede tight components in DFS order.
        // Apply their common exclusion mask only when it is complete.
        if charged {
            for i in 0..self.constrained.len() {
                let row = self.constrained[i];
                if self.visited[row] == 0 {
                    self.keep_unreserved(row);
                }
            }
        }
        true
    }

    fn keep_unreserved(
        &mut self,
        row: usize,
    ) {
        let start = self.rows[row].offset;
        let stride = self.columns.len().div_ceil(64);
        let (mask, tail) = self.domains.split_at_mut(start);
        for (word, &allowed) in tail[..stride].iter_mut().zip(&mask[..stride]) {
            *word &= allowed;
        }
    }

    /// Enumerate a single row in operand order. A class always consumes
    /// the first unused entry of its occurrence chain. A linked row needs
    /// at most one candidate and never scans unrelated classes.
    pub(super) fn choose(
        &mut self,
        row: usize,
        used: &[bool],
    ) -> Option<usize> {
        let echo = self.rows[row].echo;
        let mut cursor = self.rows[row].cursor;
        if echo != NONE {
            if cursor != 0 {
                return None;
            }
            self.rows[row].cursor = 1;
            let mut col = self.columns[self.rows[echo].choice].next;
            while col != NONE && used[col] {
                col = self.columns[col].next;
            }
            if col == NONE || !self.accepts(row, col) {
                return None;
            }
            self.occupy(row, col, used);
            return Some(col);
        }
        // The linked index uses its previous hit as a continuation.
        // Ordinary rows can jump over the entire occupied prefix.
        if !matches!(self.rows[row].route, Route::Lookup { .. }) {
            cursor = cursor.max(self.first_unused);
        }
        while let Some(col) = self.next_candidate(row, cursor) {
            cursor = col + 1;
            let previous = self.columns[col].previous;
            if !used[col] && (previous == NONE || used[previous]) {
                self.rows[row].cursor = cursor;
                self.occupy(row, col, used);
                return Some(col);
            }
        }
        None
    }

    pub(super) fn reset(
        &mut self,
        row: usize,
    ) {
        self.rows[row].cursor = 0;
    }

    fn occupy(
        &mut self,
        row: usize,
        col: usize,
        used: &[bool],
    ) {
        self.rows[row].choice = col;
        if col == self.first_unused {
            self.first_unused += 1;
            while used.get(self.first_unused) == Some(&true) {
                self.first_unused += 1;
            }
        }
    }

    pub(super) fn release(
        &mut self,
        row: usize,
    ) -> usize {
        let chosen = self.rows[row].choice;
        self.first_unused = self.first_unused.min(chosen);
        chosen
    }
}

pub(super) const fn spend(
    fuel: &mut usize,
    amount: usize,
) -> bool {
    *fuel = fuel.saturating_sub(amount);
    *fuel > 0
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::op::core;

    #[test]
    fn supported_edges_agree_with_every_three_by_four_injection() {
        for encoded in 0..4096_u64 {
            let masks = [encoded & 15, (encoded >> 4) & 15, (encoded >> 8) & 15];
            // Enumerate the 24 injections directly, independent of the
            // augmenting forest and SCC traversal.
            let mut supported = [0_u64; 3];
            for a in 0..4 {
                for b in 0..4 {
                    for c in 0..4 {
                        if a == b || a == c || b == c {
                            continue;
                        }
                        let assignment: [u64; 3] = [1 << a, 1 << b, 1 << c];
                        if masks.iter().zip(assignment).all(|(&m, bit)| m & bit != 0) {
                            for (s, bit) in supported.iter_mut().zip(assignment) {
                                *s |= bit;
                            }
                        }
                    }
                }
            }
            let mut plan = Plan::default();
            for col in 0..4 {
                plan.columns.push(Column {
                    class: ClassId::from_raw(col),
                    previous: NONE,
                    next: NONE,
                    owner: NONE,
                });
            }
            plan.domains.push(15);
            for (row, mask) in masks.into_iter().enumerate() {
                let offset = if mask == 15 {
                    0
                } else {
                    plan.domains.push(mask);
                    plan.constrained.push(row);
                    plan.domains.len() - 1
                };
                plan.rows.push(Row {
                    offset,
                    echo: NONE,
                    choice: NONE,
                    cursor: 0,
                    route: Route::Independent,
                });
            }
            let mut fuel = usize::MAX;
            let feasible = plan.filter(&mut fuel);
            assert_eq!(feasible, supported[0] != 0, "{masks:?}");
            if feasible {
                for (row, mask) in supported.into_iter().enumerate() {
                    assert_eq!(plan.domains[plan.rows[row].offset], mask, "{masks:?}");
                }
            }
        }
    }

    #[test]
    fn released_stack_and_tight_masks_share_word_boundaries_and_budget() {
        // Rows 0 and 1 return along a back arc before 2..62 find spare
        // column 128. Rows 63,64 form a tight cycle across a word boundary,
        // followed by a chain of tight singletons. Row 128 is universal.
        let make = || {
            let mut plan = Plan::default();
            for col in 0..130 {
                plan.columns.push(Column {
                    class: ClassId::from_raw(col),
                    previous: NONE,
                    next: NONE,
                    owner: NONE,
                });
            }
            plan.domains.extend([u64::MAX, u64::MAX, 3]);
            for row in 0..=128 {
                let offset = if row == 128 {
                    0
                } else {
                    plan.constrained.push(row);
                    let start = plan.domains.len();
                    plan.domains.extend([0; 3]);
                    let mut mark = |col: usize| {
                        plan.domains[start + col / 64] |= 1_u64 << (col % 64);
                    };
                    mark(row);
                    match row {
                        | 0 => {
                            mark(1);
                            mark(2);
                        },
                        | 1 | 64..=127 => mark(row - 1),
                        | 62 => {
                            mark(63);
                            mark(128);
                        },
                        | _ => mark(row + 1),
                    }
                    start
                };
                plan.rows.push(Row {
                    offset,
                    echo: NONE,
                    choice: NONE,
                    cursor: 0,
                    route: Route::Independent,
                });
            }
            plan
        };
        let debit = 128 * 3 + 128 * 128 / 64;
        let mut exhausted = make();
        let initial = exhausted.domains.clone();
        let mut fuel = debit;
        assert!(!exhausted.filter(&mut fuel));
        assert_eq!(fuel, 0);
        assert_eq!(exhausted.domains, initial);
        let mut plan = make();
        let mut fuel = debit + 1;
        assert!(plan.filter(&mut fuel));
        assert_eq!(fuel, 1);
        assert!(plan.accepts(1, 0) && plan.accepts(0, 1));
        assert!(plan.accepts(62, 128) && !plan.accepts(62, 63));
        assert!(plan.accepts(63, 64) && plan.accepts(64, 63));
        for row in 65..128 {
            assert!(plan.accepts(row, row) && !plan.accepts(row, row - 1));
        }
        for col in 0..130 {
            assert_eq!(plan.accepts(128, col), !(63..128).contains(&col));
        }
    }

    #[test]
    fn nonadjacent_equivalent_operands_survive_wide_matching() {
        let mut graph = Graph::new();
        let children: Vec<_> = (0..259).map(|i| graph.sym(&format!("v{i}"))).collect();
        let root = graph.node(core::ADD, &children);
        let pat = Pat::Node(core::ADD, vec![Pat::Var(0), Pat::Var(0)]);
        assert_eq!(
            pat.matches(&graph, root, 1, 4),
            Vec::<crate::graph::pattern::Match>::new()
        );
        graph.union(children[0], children[258]);
        graph.rebuild();
        let matches = pat.matches(&graph, root, 1, 4);
        assert_eq!(matches.len(), 1);
        assert_eq!(matches[0].rest, &children[1..258]);
        assert!(graph.same(matches[0].subst[0], children[0]));
    }

    #[test]
    fn downstream_key_eliminates_dead_ends_before_enumeration() {
        let mut graph = Graph::new();
        let mut children = Vec::new();
        for i in 0..128 {
            let x = graph.sym(&format!("x{i}"));
            let y = graph.sym(&format!("y{i}"));
            children.push(x);
            children.push(graph.node(core::POW, &[x, y]));
        }
        let pat = Pat::Node(
            core::ADD,
            vec![
                Pat::Var(0),
                Pat::Node(core::POW, vec![Pat::Var(0), Pat::Var(1)]),
                Pat::Var(1),
            ],
        );
        let root = graph.node(core::ADD, &children);
        let mut fuel = 4096;
        assert_eq!(
            pat.matches_bounded(&graph, root, 2, 1, &mut fuel),
            Vec::<crate::graph::pattern::Match>::new()
        );
        assert!(fuel > 0);
        let x = graph.sym("x91");
        let y = graph.sym("y91");
        children.push(y);
        let root = graph.node(core::ADD, &children);
        let mut fuel = 4096;
        let found = pat.matches_bounded(&graph, root, 2, 2, &mut fuel);
        assert_eq!(found.len(), 1);
        assert_eq!(found[0].subst, [x, y]);
        assert_eq!(found[0].rest.len(), children.len() - 3);
        assert!(fuel > 0);
    }

    #[test]
    fn rigid_join_has_linear_search_on_disjoint_arguments() {
        let mut graph = Graph::new();
        let a = graph.sym("a");
        let b = graph.sym("b");
        let mut children = Vec::new();
        for i in 0..256 {
            let v = graph.sym(&format!("v{i}"));
            children.push(graph.node(core::POW, &[v, if i % 2 == 0 { a } else { b }]));
        }
        let root = graph.node(core::ADD, &children);
        let power = |e| Pat::Node(core::POW, vec![Pat::Var(0), Pat::Exact(e)]);
        let pat = Pat::Node(core::ADD, vec![power(a), power(b)]);
        let mut fuel = 8192;
        assert_eq!(
            pat.matches_bounded(&graph, root, 1, 3, &mut fuel),
            Vec::<crate::graph::pattern::Match>::new()
        );
        assert!(fuel > 0);
        // A second head in the same class makes the projection ambiguous.
        // The ordinary solver must still find its witness.
        let v = graph.sym("v1");
        let alternative = graph.node(core::POW, &[v, a]);
        graph.union(children[0], alternative);
        graph.rebuild();
        let matches = pat.matches(&graph, root, 1, 3);
        assert_eq!(matches.len(), 1);
        assert_eq!(matches[0].subst, [v]);
    }
}
