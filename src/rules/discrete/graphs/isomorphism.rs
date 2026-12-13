//! Joint colour refinement and exact individualisation on the disjoint
//! union. A colour class with unequal side counts certifies non-isomorphism.
//! A balanced stable partition is only the 1-WL heuristic. The exact test
//! branches on a failed edge of a proposed bijection and checks every arc.

use std::collections::BTreeMap;

use super::Gr;


type Arcs = Vec<Vec<(usize, usize)>>;

/// Sparse rows sorted by endpoint, with the same multiplicity labels as
/// the canonical-labelling kernel. Undirected loops contribute two arcs.
pub(super) fn rows(
    graph: &Gr,
    offset: usize,
) -> Arcs {
    graph
        .adj
        .iter()
        .map(|edges| {
            let mut endpoints: Vec<_> = edges.iter().map(|edge| offset + edge.to).collect();
            endpoints.sort_unstable();
            endpoints
                .chunk_by(|a, b| a == b)
                .map(|group| (group[0], group.len()))
                .collect()
        })
        .collect()
}

struct Pair {
    n: usize,
    out: Arcs,
    incoming: Arcs,
}

impl Pair {
    fn new(
        a: &Gr,
        b: &Gr,
    ) -> Self {
        let mut out = rows(a, 0);
        out.extend(rows(b, a.n));
        let mut incoming = Vec::new();
        if a.directed {
            incoming.resize_with(out.len(), Vec::new);
            for (u, arcs) in out.iter().enumerate() {
                for &(v, label) in arcs {
                    incoming[v].push((u, label));
                }
            }
        }
        Self {
            n: a.n,
            out,
            incoming,
        }
    }

    /// The two sides have equal total arc counts and the image is a
    /// bijection. Preserving every nonzero label thus also preserves zeros.
    fn mismatch(
        &self,
        image: &[usize],
    ) -> Option<(usize, usize)> {
        for (u, &target) in image.iter().enumerate() {
            for &(v, label) in &self.out[u] {
                if self.out[target].binary_search(&(image[v], label)).is_err() {
                    return Some((u, v));
                }
            }
        }
        None
    }
}

/// Each split appends a cell. Merging cells in reverse order restores
/// the parent partition without keeping a full copy for every DFS node.
struct Partition {
    cells: Vec<Vec<usize>>,
    colour: Vec<usize>,
    position: Vec<usize>,
    parent: Vec<usize>,
}

impl Partition {
    fn new(size: usize) -> Self {
        Self {
            cells: vec![(0..size).collect()],
            colour: vec![0; size],
            position: (0..size).collect(),
            parent: vec![0],
        }
    }

    fn split(
        &mut self,
        old: usize,
        group: Vec<usize>,
    ) {
        let new = self.cells.len();
        let row = &mut self.cells[old];
        for (i, &v) in group.iter().enumerate() {
            let at = self.position[v];
            row.swap_remove(at);
            if let Some(&moved) = row.get(at) {
                self.position[moved] = at;
            }
            self.colour[v] = new;
            self.position[v] = i;
        }
        self.parent.push(old);
        self.cells.push(group);
    }

    fn undo(
        &mut self,
        checkpoint: usize,
    ) {
        while self.cells.len() > checkpoint {
            let last = self.cells.len() - 1;
            let old = self.parent[last];
            let (retained, removed) = self.cells.split_at_mut(last);
            for &v in &removed[0] {
                self.colour[v] = old;
                self.position[v] = retained[old].len();
                retained[old].push(v);
            }
            self.parent.pop();
            self.cells.pop();
        }
    }

    /// Refine only cells incident to the splitter. Once an old cell has
    /// been processed, its largest fragment need not be queued: counts to
    /// that fragment follow by subtracting counts to all others.
    fn refine(
        &mut self,
        pair: &Pair,
        first: usize,
    ) -> Option<bool> {
        let mut pending = vec![first];
        let mut queued = vec![false; self.colour.len()];
        queued[first] = true;
        let mut profiles = vec![Vec::new(); self.colour.len()];
        while let Some(splitter) = pending.pop() {
            if crate::cancellation::is_cancelled() {
                return None;
            }
            queued[splitter] = false;
            let mut touched = Vec::new();
            for &v in &self.cells[splitter] {
                for (reverse, rows) in [(false, &pair.out), (true, &pair.incoming)] {
                    if let Some(arcs) = rows.get(v) {
                        for &(u, label) in arcs {
                            if profiles[u].is_empty() {
                                touched.push(u);
                            }
                            profiles[u].push((reverse, label));
                        }
                    }
                }
            }
            let mut affected = BTreeMap::<usize, BTreeMap<_, Vec<usize>>>::new();
            for v in touched {
                let mut key = std::mem::take(&mut profiles[v]);
                key.sort_unstable();
                affected
                    .entry(self.colour[v])
                    .or_default()
                    .entry(key)
                    .or_default()
                    .push(v);
            }
            for (old, groups) in affected {
                let start = self.cells.len();
                for group in groups.into_values() {
                    if group.len() == self.cells[old].len() {
                        break;
                    }
                    if group.iter().filter(|&&v| v < pair.n).count() * 2 != group.len() {
                        return Some(false);
                    }
                    self.split(old, group);
                }
                let mut largest = old;
                for new in start..self.cells.len() {
                    if self.cells[new].len() > self.cells[largest].len() {
                        largest = new;
                    }
                }
                let was_pending = queued[old];
                for cell in std::iter::once(old).chain(start..self.cells.len()) {
                    if !queued[cell] && (was_pending || cell != largest) {
                        pending.push(cell);
                        queued[cell] = true;
                    }
                }
            }
        }
        Some(true)
    }

    fn image(
        &self,
        n: usize,
    ) -> Vec<usize> {
        let mut image = vec![0; n];
        for cell in &self.cells {
            let left = cell.iter().filter(|&&v| v < n);
            let right = cell.iter().filter(|&&v| v >= n);
            for (&u, &v) in left.zip(right) {
                image[u] = v;
            }
        }
        image
    }
}

struct Branch {
    checkpoint: usize,
    vertex: usize,
    candidates: Vec<usize>,
}

/// Weak components are preserved by any directed or undirected
/// isomorphism. Compare them independently so that a late mismatch does
/// not force enumeration of permutations of identical earlier components.
fn components(graph: &Gr) -> Vec<Gr> {
    let mut local = vec![(usize::MAX, 0); graph.n];
    let mut parts = Vec::new();
    let mut todo = Vec::new();
    for start in 0..graph.n {
        if local[start].0 != usize::MAX {
            continue;
        }
        let index = parts.len();
        let mut size = 1;
        local[start] = (index, 0);
        todo.push(start);
        while let Some(u) = todo.pop() {
            for edge in graph.adj[u].iter().chain(&graph.radj[u]) {
                let v = edge.to;
                if local[v].0 == usize::MAX {
                    local[v] = (index, size);
                    size += 1;
                    todo.push(v);
                }
            }
        }
        if size == graph.n {
            return Vec::new();
        }
        parts.push(Gr::new(size, graph.directed));
    }
    for &(u, v, w) in &graph.edges {
        let (root, i) = local[u];
        parts[root].add_edge(i, local[v].1, w);
    }
    parts
}

pub(super) fn compare(
    a: &Gr,
    b: &Gr,
    exact: bool,
) -> Option<bool> {
    if a.n != b.n || a.directed != b.directed || a.edges.len() != b.edges.len() {
        return Some(false);
    }
    if a.edges.is_empty() {
        return Some(true);
    }
    if exact && a.n > super::CANONICAL_LIMIT {
        return None;
    }
    if !exact {
        let pair = Pair::new(a, b);
        return Partition::new(pair.out.len()).refine(&pair, 0);
    }
    let left = components(a);
    let mut right = components(b);
    if left.len() != right.len() {
        return Some(false);
    }
    if left.is_empty() {
        return match_connected(a, b);
    }
    for part in left {
        let mut found = None;
        for (i, candidate) in right.iter().enumerate() {
            if part.n == candidate.n
                && part.edges.len() == candidate.edges.len()
                && match_connected(&part, candidate)?
            {
                found = Some(i);
                break;
            }
        }
        let Some(i) = found else { return Some(false) };
        // Isomorphism is an equivalence relation, so any match suffices.
        right.swap_remove(i);
    }
    Some(true)
}

fn match_connected(
    a: &Gr,
    b: &Gr,
) -> Option<bool> {
    let pair = Pair::new(a, b);
    let mut partition = Partition::new(pair.out.len());
    if !partition.refine(&pair, 0)? {
        return Some(false);
    }
    let mut branches = Vec::new();
    loop {
        let Some((u, v)) = pair.mismatch(&partition.image(pair.n)) else {
            return Some(true);
        };
        // At least one endpoint must change image. A singleton on each
        // side is fixed. Otherwise all images in the smaller cell suffice.
        let cell = |vertex: usize| &partition.cells[partition.colour[vertex]];
        if let Some(vertex) = [u, v]
            .into_iter()
            .filter(|&x| cell(x).len() > 2)
            .min_by_key(|&x| cell(x).len())
        {
            branches.push(Branch {
                checkpoint: partition.cells.len(),
                vertex,
                candidates: cell(vertex)
                    .iter()
                    .copied()
                    .filter(|&x| x >= pair.n)
                    .collect(),
            });
        }
        loop {
            let Some(branch) = branches.last_mut() else {
                return Some(false);
            };
            partition.undo(branch.checkpoint);
            let Some(target) = branch.candidates.pop() else {
                branches.pop();
                continue;
            };
            partition.split(partition.colour[branch.vertex], vec![branch.vertex, target]);
            if partition.refine(&pair, branch.checkpoint)? {
                break;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::colour_graph;
    use super::*;
    use crate::graph::NodeId;
    use crate::kernels::graph::SearchBudget;
    use crate::kernels::graph::isomorphic;
    use crate::kernels::graph::wl_equivalent;

    fn make(
        n: usize,
        directed: bool,
        edges: &[(usize, usize)],
    ) -> Gr {
        let mut graph = Gr::new(n, directed);
        for &(u, v) in edges {
            graph.add_edge(u, v, NodeId::NONE);
        }
        graph
    }

    #[test]
    fn sparse_matching_agrees_with_canonical_codes_on_multigraphs() {
        // Directed arcs, parallel edges, loops, disconnected graphs and
        // repeated permutations compared with an independent dense kernel.
        let mut state = 17_u64;
        let mut next = |n: usize| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            (state >> 32) as usize % n
        };
        for directed in [false, true] {
            for n in 2..=8 {
                for _ in 0..20 {
                    let edges: Vec<_> = (0..n + 2).map(|_| (next(n), next(n))).collect();
                    let a = make(n, directed, &edges);
                    let mut perm: Vec<_> = (0..n).collect();
                    for i in 1..n {
                        perm.swap(i, next(i + 1));
                    }
                    let mut moved: Vec<_> =
                        edges.iter().map(|&(u, v)| (perm[u], perm[v])).collect();
                    for change in [false, true] {
                        if change {
                            moved[0] = (next(n), next(n));
                        }
                        let b = make(n, directed, &moved);
                        let left = colour_graph(&a).unwrap();
                        let right = colour_graph(&b).unwrap();
                        assert_eq!(compare(&a, &b, false), Some(wl_equivalent(&left, &right)));
                        let expected =
                            isomorphic(&left, &right, SearchBudget::for_size(n)).unwrap();
                        assert_eq!(
                            compare(&a, &b, true),
                            Some(expected),
                            "{edges:?} vs {moved:?}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn sparse_refinement_scales_and_respects_cancellation() {
        // Two dense matrices of this order would require over 18 GiB.
        let a = make(50_000, true, &[(0, 1), (0, 1), (1, 2)]);
        let b = make(50_000, true, &[(4, 9), (9, 17), (4, 9)]);
        assert_eq!(compare(&a, &b, false), Some(true));
        let star: Vec<_> = (1..1024).map(|v| (0, v)).collect();
        let moved: Vec<_> = (0..1023).map(|v| (1023, v)).collect();
        let a = make(1024, false, &star);
        let b = make(1024, false, &moved);
        assert_eq!(compare(&a, &b, true), Some(true));
        let _guard = crate::cancellation::install(std::sync::Arc::new(
            std::sync::atomic::AtomicBool::new(true),
        ));
        assert_eq!(compare(&a, &b, true), None);
    }
}
