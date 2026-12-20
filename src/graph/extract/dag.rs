//! Joint extraction as a nonnegative minimum-weight AND/OR subgraph.
//!
//! For required vertex v choose exactly one outgoing hyperedge e. Every
//! head of e becomes required. The selected graph must be acyclic. A
//! bottom-up derivation gives a feasible incumbent even with zero prices,
//! saturated tree costs and recursive classes. A mandatory vertex in a
//! different SCC can be detached from a parent: it is paid regardless of
//! that choice, and no cycle can traverse that arc. Weak components of the
//! remaining graph can therefore be solved and charged independently.
//!
//! Search is iterative. Its frontier pays the minimum own cost of each
//! distinct required, undecided vertex. Selecting an edge pays only its
//! premium and newly required vertices. These increments are nonnegative,
//! so cutting a branch at the incumbent is sound. A budget stop keeps the
//! feasible incumbent and a lower bound, never a partial assignment.

#![allow(
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    reason = "All indices are local dense vertex/edge IDs. At most two u32 arenas of u64 prices are summed in u128."
)]

use std::cmp::Reverse;
use std::collections::BinaryHeap;

use rayon::prelude::*;

use super::CostModel;
use super::Extractor;
use super::Graph;
use super::NodeId;
use super::OpFlags;
use super::ReverseUses;

use crate::graph::id::FastMap;
use crate::graph::id::FastSet;

/// Certified interval for the minimum joint DAG price on an extraction
/// snapshot. Equality means the returned choices attain the minimum.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct DagBounds {
    /// Sum of independent component lower bounds.
    pub lower: u128,
    /// Cost of the returned feasible representatives.
    pub upper: u128,
    /// Number of candidate decisions examined after grounding.
    pub visits: usize,
    /// Number of independent search regions with a remaining gap.
    pub unresolved: usize,
}

fn deferred(
    graph: &Graph,
    node: NodeId,
) -> bool {
    graph
        .ops()
        .get(graph.op(node))
        .flags
        .has(OpFlags::DEFER_BRANCHES)
}

pub(super) fn price(
    ext: &Extractor,
    graph: &Graph,
    root: NodeId,
    model: &dyn CostModel,
) -> Option<u64> {
    let mut total = 0_u64;
    let mut state = vec![0_u8; ext.best.len()];
    let mut stack = vec![(root, false)];
    let mut frozen = Vec::new();
    let mut seen = FastSet::default();
    while let Some((node, exit)) = stack.pop() {
        let class = graph.find(node);
        let id = *ext.local.get(&class.raw())? as usize;
        if exit {
            state[id] = 2;
            continue;
        }
        match state[id] {
            | 1 => return None,
            | 2 => continue,
            | _ => {},
        }
        let (_, chosen) = ext.best[id]?;
        if graph.pinned(class) == Some(chosen) {
            total = total.saturating_add(1);
            state[id] = 2;
            continue;
        }
        total = total.saturating_add(model.cost(graph, chosen)?);
        state[id] = 1;
        stack.push((node, true));
        let mut kids = graph.children(chosen).iter().copied();
        if deferred(graph, chosen) {
            frozen.extend(kids.next());
        }
        stack.extend(kids.map(|child| (child, false)));
    }
    while let Some(node) = frozen.pop() {
        if seen.insert(node) {
            total = total.saturating_add(model.cost(graph, node)?);
            frozen.extend_from_slice(graph.children(node));
        }
    }
    Some(total)
}

struct Edge {
    node: NodeId,
    own: u64,
    scale: u64,
    kids: Vec<usize>,
}

type Catalog = Vec<Vec<Edge>>;

fn catalog(
    graph: &Graph,
    classes: &[crate::graph::ClassId],
    local: &FastMap<u32, u32>,
    model: &dyn CostModel,
) -> Catalog {
    let mut edges = Vec::with_capacity(classes.len());
    let mut selectors = FastMap::default();
    let mut queue = Vec::new();
    let mut fixed = |node: NodeId, queue: &mut Vec<NodeId>| {
        *selectors.entry(node).or_insert_with(|| {
            let id = classes.len() + queue.len();
            queue.push(node);
            id
        })
    };
    for (id, &class) in classes.iter().enumerate() {
        if let Some(node) = graph.pinned(class) {
            edges.push(vec![Edge {
                node,
                own: 1,
                scale: 1,
                kids: vec![],
            }]);
            continue;
        }
        let mut choices = Vec::new();
        for node in graph.ring_enodes(class) {
            let Some(own) = model.cost(graph, node) else {
                continue;
            };
            let frozen = deferred(graph, node);
            let kids = graph
                .children(node)
                .iter()
                .enumerate()
                .map(|(i, &child)| {
                    if frozen && i == 0 {
                        Some(fixed(child, &mut queue))
                    } else {
                        local.get(&graph.find(child).raw()).map(|&v| v as usize)
                    }
                })
                .collect::<Option<Vec<_>>>();
            if let Some(kids) = kids
                && !kids.contains(&id)
            {
                choices.push(Edge {
                    node,
                    own,
                    scale: model.scale(graph, node),
                    kids,
                });
            }
        }
        edges.push(choices);
    }
    let mut cursor = 0;
    while let Some(&node) = queue.get(cursor) {
        let mut choices = Vec::new();
        if let Some(own) = model.cost(graph, node) {
            let kids = graph
                .children(node)
                .iter()
                .map(|&n| fixed(n, &mut queue))
                .collect();
            choices.push(Edge {
                node,
                own,
                scale: model.scale(graph, node),
                kids,
            });
        }
        edges.push(choices);
        cursor += 1;
    }
    edges
}

// An edge becomes eligible only after *all* its arguments have settled.
// This gives a strict topological rank even when a price tie would cycle.
fn ground(edges: &mut Catalog) -> Vec<Option<usize>> {
    // Flat occurrence lists and per-edge counters avoid two heap
    // allocations per vertex. Repeated children still discharge one
    // counter per argument and contribute their full tree price.
    let uses = ReverseUses::new(
        edges.len(),
        edges.iter().enumerate().flat_map(|(v, choices)| {
            choices
                .iter()
                .enumerate()
                .flat_map(move |(i, edge)| edge.kids.iter().map(move |&kid| (kid, (v, i))))
        }),
    );
    let mut ready = BinaryHeap::new();
    let mut starts = Vec::with_capacity(edges.len());
    let mut pending = Vec::with_capacity(edges.iter().map(Vec::len).sum());
    for (v, choices) in edges.iter().enumerate() {
        starts.push(pending.len());
        for (i, edge) in choices.iter().enumerate() {
            if edge.kids.is_empty() {
                ready.push((Reverse(edge.own), edge.node, v, i));
            }
            pending.push((edge.kids.len(), 0_u64));
        }
    }
    let mut chosen = vec![None; edges.len()];
    while let Some((Reverse(cost), _, v, i)) = ready.pop() {
        if chosen[v].is_some() {
            continue;
        }
        chosen[v] = Some(i);
        for &(parent, k) in uses.of(v) {
            let (remaining, sum) = &mut pending[starts[parent] + k];
            *remaining -= 1;
            *sum = sum.saturating_add(cost);
            if *remaining == 0 {
                let edge = &edges[parent][k];
                let price = edge.own.saturating_add(sum.saturating_mul(edge.scale));
                ready.push((Reverse(price), edge.node, parent, k));
            }
        }
    }
    // Move the seed to position zero and discard alternatives requiring
    // impossible subterms. All remaining classes have a grounded seed.
    for (v, choices) in edges.iter_mut().enumerate() {
        if let Some(i) = chosen[v] {
            choices.swap(0, i);
            choices.retain(|e| e.kids.iter().all(|&kid| chosen[kid].is_some()));
        } else {
            choices.clear();
        }
    }
    chosen.into_iter().map(|i| i.map(|_| 0)).collect()
}

// Iterative first pass of Kosaraju. If choices are supplied, follow only
// the selected DAG, giving the child-first order for tree repricing.
fn postorder(
    edges: &Catalog,
    starts: impl Iterator<Item = usize>,
    chosen: Option<&[Option<usize>]>,
) -> Vec<usize> {
    let mut order = Vec::new();
    let mut stack = Vec::new();
    let mut seen = vec![false; edges.len()];
    for start in starts {
        stack.push((start, false));
        while let Some((v, exit)) = stack.pop() {
            if exit {
                order.push(v);
            } else if !seen[v] {
                seen[v] = true;
                stack.push((v, true));
                let options = match chosen {
                    | None => edges[v].as_slice(),
                    | Some(picks) => {
                        picks[v].map_or(&[][..], |i| std::slice::from_ref(&edges[v][i]))
                    },
                };
                for edge in options {
                    stack.extend(edge.kids.iter().map(|&child| (child, false)));
                }
            }
        }
    }
    order
}

struct OptionEdge {
    own: u64,
    kids: Vec<usize>,
}

struct Region {
    global: Vec<usize>,
    choices: Vec<Vec<OptionEdge>>,
    roots: Vec<usize>,
    scc: Vec<usize>,
}

fn regions(
    edges: &Catalog,
    roots: &[usize],
) -> (Vec<Region>, u128) {
    // Intersect direct dependencies to a fixed point. Each vertex is
    // enqueued only once, even when identical arguments are repeated.
    let mut required = vec![false; edges.len()];
    let mut pending = roots.to_vec();
    let mut marks = vec![0_usize; edges.len()];
    while let Some(v) = pending.pop() {
        if std::mem::replace(&mut required[v], true) {
            continue;
        }
        let options = &edges[v];
        for (i, edge) in options.iter().enumerate() {
            for &kid in &edge.kids {
                if marks[kid] == i {
                    marks[kid] += 1;
                }
            }
        }
        for &kid in &options[0].kids {
            if marks[kid] == options.len() {
                pending.push(kid);
            }
            marks[kid] = 0;
        }
    }
    let order = postorder(edges, roots.iter().copied(), None);
    let reverse = ReverseUses::new(
        edges.len(),
        order.iter().flat_map(|&v| {
            edges[v]
                .iter()
                .flat_map(move |edge| edge.kids.iter().map(move |&kid| (kid, v)))
        }),
    );
    let mut scc = vec![usize::MAX; edges.len()];
    for &start in order.iter().rev() {
        pending.push(start);
        while let Some(v) = pending.pop() {
            if scc[v] == usize::MAX {
                scc[v] = start;
                pending.extend_from_slice(reverse.of(v));
            }
        }
    }
    let linked = |v: usize, kid: usize| !required[kid] || scc[v] == scc[kid];
    let mut local = vec![usize::MAX; edges.len()];
    let mut problems = Vec::new();
    let mut fixed = 0_u128;
    for start in order {
        if local[start] != usize::MAX {
            continue;
        }
        let mut global = Vec::new();
        pending.push(start);
        while let Some(v) = pending.pop() {
            if local[v] != usize::MAX {
                continue;
            }
            local[v] = global.len();
            global.push(v);
            pending.extend(reverse.of(v).iter().copied().filter(|&p| linked(p, v)));
            for edge in &edges[v] {
                pending.extend(edge.kids.iter().copied().filter(|&kid| linked(v, kid)));
            }
        }
        // Every component contains a required vertex. If all its
        // choices are forced then the entire component is mandatory.
        if global.iter().all(|&v| edges[v].len() == 1) {
            fixed += global
                .iter()
                .map(|&v| u128::from(edges[v][0].own))
                .sum::<u128>();
            continue;
        }
        let choices = global
            .iter()
            .map(|&v| {
                edges[v]
                    .iter()
                    .map(|edge| {
                        OptionEdge {
                            own: edge.own,
                            kids: edge
                                .kids
                                .iter()
                                .copied()
                                .filter(|&kid| linked(v, kid))
                                .map(|kid| local[kid])
                                .collect(),
                        }
                    })
                    .collect()
            })
            .collect();
        problems.push(Region {
            choices,
            roots: global
                .iter()
                .filter(|&&v| required[v])
                .map(|&v| local[v])
                .collect(),
            scc: global.iter().map(|&v| scc[v]).collect(),
            global,
        });
    }
    (problems, fixed)
}

struct Solution {
    picks: Vec<(usize, usize)>,
    bounds: DagBounds,
}

#[derive(Default)]
struct CycleCheck {
    marks: Vec<bool>,
    touched: Vec<usize>,
}

impl CycleCheck {
    // The existing partial assignment is acyclic. Only a path from
    // the new edge back to its tail can create a cycle.
    fn cycles(
        &mut self,
        region: &Region,
        picks: &[Option<usize>],
        v: usize,
        edge: &OptionEdge,
    ) -> bool {
        for kid in self.touched.drain(..) {
            self.marks[kid] = false;
        }
        let mut cursor = 0;
        let mut children = &edge.kids;
        loop {
            for &kid in children {
                if region.scc[kid] != region.scc[v] {
                    continue;
                }
                if kid == v {
                    return true;
                }
                if picks[kid].is_some() && !self.marks[kid] {
                    self.marks[kid] = true;
                    self.touched.push(kid);
                }
            }
            let Some(&next) = self.touched.get(cursor) else {
                return false;
            };
            cursor += 1;
            let Some(i) = picks[next] else { return false };
            children = &region.choices[next][i].kids;
        }
    }
}

impl Region {
    fn seed(&self) -> (u128, Vec<(usize, usize)>) {
        let mut stack = self.roots.clone();
        let mut seen = vec![false; self.global.len()];
        let mut selected = Vec::new();
        let mut total = 0_u128;
        while let Some(v) = stack.pop() {
            if std::mem::replace(&mut seen[v], true) {
                continue;
            }
            let edge = &self.choices[v][0];
            selected.push((self.global[v], 0));
            total += u128::from(edge.own);
            stack.extend_from_slice(&edge.kids);
        }
        (total, selected)
    }

    // Dual feasible prices for the constraints x_edge <= y_child.
    // Split each optional vertex's minimum cost across all incoming
    // occurrences, including repeats. For edge e of v, charge
    // c'_e = c_e - incoming(v) + sum_{u in e} toll(u).
    // Charges are nonnegative. Every selected arc pays its toll to a
    // selected child, so sum c'_e <= sum c_e on every feasible assignment.
    // This prices latent sharing *before* committing either parent.
    fn dual_prices(
        &self,
        minimum: &[u128],
        mandatory: &[bool],
    ) -> (Vec<u128>, Vec<u128>) {
        let mut degree = vec![0_u128; minimum.len()];
        for edge in self.choices.iter().flatten() {
            for &kid in &edge.kids {
                degree[kid] += 1;
            }
        }
        let toll: Vec<_> = minimum
            .iter()
            .enumerate()
            .map(|(i, &cost)| {
                if mandatory[i] {
                    0
                } else {
                    cost.checked_div(degree[i]).unwrap_or_default()
                }
            })
            .collect();
        let discounts = degree.iter().zip(&toll).map(|(n, t)| n * t).collect();
        (toll, discounts)
    }

    fn solve(
        &self,
        budget: usize,
    ) -> Solution {
        let (mut upper, mut best) = self.seed();
        let prices: Vec<u128> = self
            .choices
            .iter()
            .map(|options| {
                u128::from(
                    options
                        .iter()
                        .map(|edge| edge.own)
                        .min()
                        .unwrap_or_default(),
                )
            })
            .collect();
        let mut queue = self.roots.clone();
        let mut active = vec![false; self.global.len()];
        for &v in &queue {
            active[v] = true;
        }
        let (toll, discounts) = self.dual_prices(&prices, &active);
        let adjusted = |v: usize, edge: &OptionEdge| {
            u128::from(edge.own) - discounts[v]
                + edge.kids.iter().map(|&kid| toll[kid]).sum::<u128>()
        };
        let dual: Vec<u128> = self
            .choices
            .iter()
            .enumerate()
            .map(|(v, options)| {
                options
                    .iter()
                    .map(|e| adjusted(v, e))
                    .min()
                    .unwrap_or_default()
            })
            .collect();
        let mut bound: u128 = queue.iter().map(|&v| prices[v]).sum();
        let mut packed: u128 = queue.iter().map(|&v| dual[v]).sum();
        let lower = bound.max(packed);
        let mut picks = vec![None; self.global.len()];
        let mut cycles = CycleCheck {
            marks: vec![false; self.global.len()],
            ..CycleCheck::default()
        };
        // At depth d the queue prefix [0,d) has choices. Appending a
        // child records its first demand. Undoing a choice truncates all
        // its new demands together; no refcounts or graph copies needed.
        let mut undo = Vec::new();
        let mut next = 0;
        let mut visits = 0_usize;
        let mut complete = true;
        loop {
            let depth = undo.len();
            if bound < upper && depth == queue.len() {
                upper = bound;
                best = queue
                    .iter()
                    .filter_map(|&v| picks[v].map(|i| (self.global[v], i)))
                    .collect();
            }
            if bound.max(packed) < upper
                && depth < queue.len()
                && next < self.choices[queue[depth]].len()
            {
                if visits == budget
                    || (visits.is_multiple_of(256) && crate::cancellation::is_cancelled())
                {
                    complete = false;
                    break;
                }
                visits += 1;
                let v = queue[depth];
                let edge = &self.choices[v][next];
                let premium = adjusted(v, edge) - dual[v];
                if bound + u128::from(edge.own) - prices[v] >= upper
                    || packed + premium >= upper
                    || cycles.cycles(self, &picks, v, edge)
                {
                    next += 1;
                    continue;
                }
                undo.push((queue.len(), bound, packed, next + 1));
                packed += premium;
                picks[v] = Some(next);
                bound += u128::from(edge.own) - prices[v];
                for &kid in &edge.kids {
                    if !std::mem::replace(&mut active[kid], true) {
                        bound += prices[kid];
                        packed += dual[kid];
                        queue.push(kid);
                    }
                }
                next = 0;
            } else if let Some((len, previous, old_packed, sibling)) = undo.pop() {
                picks[queue[undo.len()]] = None;
                for child in queue.drain(len..) {
                    active[child] = false;
                }
                bound = previous;
                packed = old_packed;
                next = sibling;
            } else {
                break;
            }
        }
        Solution {
            picks: best,
            bounds: DagBounds {
                lower: if complete { upper } else { lower },
                upper,
                visits,
                unresolved: usize::from(!complete && upper != lower),
            },
        }
    }
}

pub(super) fn optimise(
    graph: &Graph,
    roots: &[NodeId],
    model: &dyn CostModel,
    budget: usize,
) -> (Extractor, Option<DagBounds>) {
    // Scheduler reachability collapses a class to its leaf. For an arbitrary
    // cost model that leaf can be forbidden or more expensive than a shared
    // derivation. Discover exactly the classes the choice catalog can use.
    let mut classes = Vec::new();
    let mut seen = FastSet::default();
    let mut pending = roots.to_vec();
    while let Some(node) = pending.pop() {
        let class = graph.find(node);
        if !seen.insert(class) {
            continue;
        }
        classes.push(class);
        if graph.pinned(class).is_none() {
            for member in graph.ring_enodes(class) {
                // A frozen selector has its own concrete catalog, independent
                // of the other representatives of its equivalence class.
                let skip = usize::from(deferred(graph, member));
                pending.extend(graph.children(member).iter().skip(skip).copied());
            }
        }
    }
    let local: FastMap<_, _> = classes
        .iter()
        .enumerate()
        .map(|(i, class)| (class.raw(), crate::graph::id::to_u32(i)))
        .collect();
    let mut edges = catalog(graph, &classes, &local, model);
    let mut picks = ground(&mut edges);
    let starts = roots
        .iter()
        .map(|&node| {
            let v = *local.get(&graph.find(node).raw())? as usize;
            picks[v].map(|_| v)
        })
        .collect::<Option<Vec<_>>>();
    let bounds = starts.map(|starts| {
        if edges.iter().all(|options| options.len() <= 1) {
            let total = postorder(&edges, starts.into_iter(), None)
                .into_iter()
                .map(|v| u128::from(edges[v][0].own))
                .sum();
            return DagBounds {
                lower: total,
                upper: total,
                ..DagBounds::default()
            };
        }
        let (parts, fixed) = regions(&edges, &starts);
        let work = parts.iter().map(|p| p.choices.len()).sum::<usize>();
        let token = crate::cancellation::current();
        let solve = |part: &Region| {
            let _guard = crate::cancellation::install_optional(token.clone());
            part.solve(budget)
        };
        let results: Vec<_> = if crate::execution::should_split_work(
            parts.len(),
            work.checked_div(parts.len())
                .unwrap_or_default()
                .saturating_mul(64),
        ) {
            parts.par_iter().map(solve).collect()
        } else {
            parts.iter().map(solve).collect()
        };
        let mut bounds = DagBounds {
            lower: fixed,
            upper: fixed,
            ..DagBounds::default()
        };
        for result in results {
            bounds.lower += result.bounds.lower;
            bounds.upper += result.bounds.upper;
            bounds.visits = bounds.visits.saturating_add(result.bounds.visits);
            bounds.unresolved += result.bounds.unresolved;
            for (v, i) in result.picks {
                picks[v] = Some(i);
            }
        }
        bounds
    });
    // Selected edges are closed on their active set. Unselected vertices
    // retain the initial acyclic seed. Reprice both to keep cost() and
    // build() consistent after a coordinated exchange.
    let mut best = vec![None; edges.len()];
    for v in postorder(&edges, 0..edges.len(), Some(&picks)) {
        let Some(i) = picks[v] else { continue };
        let edge = &edges[v][i];
        let subtotal = edge.kids.iter().try_fold(0_u64, |sum, &kid| {
            best[kid].map(|(cost, _)| sum.saturating_add(cost))
        });
        best[v] = subtotal.map(|below| {
            (
                edge.own.saturating_add(edge.scale.saturating_mul(below)),
                edge.node,
            )
        });
    }
    best.truncate(classes.len());
    (Extractor { local, best }, bounds)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::op::Arity;
    use crate::graph::op::OpDescriptor;

    struct Weights(Vec<(NodeId, u64)>);

    impl CostModel for Weights {
        fn cost(
            &self,
            _: &Graph,
            node: NodeId,
        ) -> Option<u64> {
            self.0
                .iter()
                .find_map(|&(id, weight)| (id == node).then_some(weight))
        }
    }

    #[test]
    fn simultaneous_exchange_escapes_a_strict_local_minimum() {
        let mut graph = Graph::new();
        let Ok(left) = graph
            .ops_mut()
            .register(OpDescriptor::new("left", Arity::Fixed(1)))
        else {
            panic!("fresh operator")
        };
        let Ok(right) = graph
            .ops_mut()
            .register(OpDescriptor::new("right", Arity::Fixed(1)))
        else {
            panic!("fresh operator")
        };
        let a = graph.sym("a");
        let b = graph.sym("b");
        let c = graph.sym("c");
        let shared_a = graph.node(left, &[c]);
        let shared_b = graph.node(right, &[c]);
        graph.union(a, shared_a);
        graph.union(b, shared_b);
        graph.rebuild();
        // One exchange costs 5+1+6=12, both cost 1+1+6=8.
        let weights = Weights(vec![(a, 5), (b, 5), (shared_a, 1), (shared_b, 1), (c, 6)]);
        let (_, initial) = Extractor::new_dag_with_budget(&graph, &[a, b, a], &weights, 0);
        assert!(initial.is_some_and(|r| r.lower == 8 && r.upper == 10 && r.unresolved == 1));
        let (joint, bounds) =
            Extractor::new_dag_with_budget(&graph, &[a, b, a], &weights, usize::MAX);
        assert!(bounds.is_some_and(|r| r.lower == 8 && r.upper == 8 && r.unresolved == 0));
        assert_eq!(joint.cost(&graph, a), Some(7));
        assert_eq!(joint.dag_cost(&graph, b, &weights), Some(7));
        assert_eq!(joint.build(&mut graph, a), Some(shared_a));
        assert_eq!(joint.build(&mut graph, b), Some(shared_b));
    }

    #[test]
    fn recursive_roots_cannot_pay_for_one_another_without_a_leaf() {
        let mut graph = Graph::new();
        let Ok(op) = graph
            .ops_mut()
            .register(OpDescriptor::new("link", Arity::Fixed(1)))
        else {
            panic!("fresh operator")
        };
        let x = graph.sym("x");
        let y = graph.sym("y");
        let fx = graph.node(op, &[x]);
        let fy = graph.node(op, &[y]);
        graph.union(x, fy);
        graph.union(y, fx);
        graph.rebuild();
        let mut weights = Weights(vec![(fx, 0), (fy, 0)]);
        let (empty, bounds) = Extractor::new_dag_with_budget(&graph, &[x, y], &weights, 128);
        assert_eq!(bounds, None);
        assert_eq!(empty.build(&mut graph, x), None);
        weights.0.extend([(x, 9), (y, 8)]);
        let (joint, bounds) = Extractor::new_dag_with_budget(&graph, &[x, y], &weights, 128);
        assert!(bounds.is_some_and(|r| r.lower == 8 && r.upper == 8));
        assert_eq!(joint.build(&mut graph, x), Some(fy));
        assert_eq!(joint.build(&mut graph, y), Some(y));
    }
}
