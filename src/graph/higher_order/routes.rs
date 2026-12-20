//! Geodesics inside the input components of a congruence explanation.
//!
//! Contract *all* input edges before considering any congruence link.
//! The remaining forest is a tree per final class, so every path has
//! a fixed sequence of congruence bridges. Each intervening input run
//! can be optimized independently. Even an input that failed to change
//! the union-find may be the cheapest evidence. No new dependency on a
//! later congruence is introduced by this substitution.

use std::collections::HashMap;
use std::collections::VecDeque;

use super::Link;
use super::Reason;

#[derive(Default)]
pub(super) struct Routes {
    adjacency: HashMap<u32, Vec<(Link, bool)>>,
    // Keep the first evidence in each direction, including a redundant
    // forward edge when the spanning forest selected its reverse.
    direct: HashMap<(u32, u32), usize>,
    arcs: usize,
}

#[derive(Clone, Copy)]
struct Visit {
    distance: usize,
    reversals: usize,
    via: Option<Link>,
}

impl Routes {
    pub(super) fn build(
        nodes: &[u32],
        edges: &[(usize, usize)],
    ) -> Self {
        let mut routes = Self::default();
        for (index, &(a, b)) in edges.iter().enumerate() {
            let from = nodes[a];
            let to = nodes[b];
            if from == to {
                continue;
            }
            let std::collections::hash_map::Entry::Vacant(slot) = routes.direct.entry((from, to))
            else {
                continue;
            };
            slot.insert(index);
            let link = Link {
                from,
                to,
                reason: Reason::Input(index),
            };
            routes
                .adjacency
                .entry(from)
                .or_default()
                .push((link, false));
            routes
                .adjacency
                .entry(to)
                .or_default()
                .push((link.reverse(), true));
            routes.arcs += 2;
        }
        routes
    }

    pub(super) fn shorten(
        &self,
        path: &mut Vec<Link>,
        steps: &mut usize,
    ) {
        if self.adjacency.is_empty() || *steps == 0 {
            return;
        }
        let mut start = 0;
        let mut written = 0;
        while start < path.len() {
            let mut end = start;
            while end < path.len() && matches!(path[end].reason, Reason::Input(_)) {
                end += 1;
            }
            if end == start {
                path[written] = path[start];
                written += 1;
                start += 1;
                continue;
            }
            let count = end - start;
            // Even a single link can improve when its forest orientation
            // needs Symmetry. Probe direct inputs before considering BFS:
            // a large unrelated component must not block a cheap shortcut.
            let from = path[start].from;
            let to = path[end - 1].to;
            let direct = self
                .direct
                .get(&(from, to))
                .or_else(|| self.direct.get(&(to, from)));
            let used = if *steps > 0
                && let Some(&index) = direct
            {
                if count > 1 || !matches!(path[start].reason, Reason::Input(old) if old == index) {
                    *steps -= 1;
                    path[start] = Link {
                        from,
                        to,
                        reason: Reason::Input(index),
                    };
                }
                1
            } else if count >= 2 && *steps >= self.arcs {
                self.shortest(&mut path[start..end], steps)
            } else {
                count
            };
            path.copy_within(start..start + used, written);
            written += used;
            start = end;
        }
        path.truncate(written);
    }

    // BFS layers minimize link count (and hence balanced transitivity
    // depth). Within one layer minimize Symmetry nodes. A vertex is only
    // popped after every possible shortest predecessor has been visited.
    fn shortest(
        &self,
        run: &mut [Link],
        steps: &mut usize,
    ) -> usize {
        let source = run[0].from;
        let target = run[run.len() - 1].to;
        let mut visits = HashMap::from([(
            source,
            Visit {
                distance: 0,
                reversals: 0,
                via: None,
            },
        )]);
        let mut queue = VecDeque::from([source]);
        while let Some(node) = queue.pop_front() {
            let current = visits[&node];
            if node == target {
                let mut cursor = target;
                for slot in run[..current.distance].iter_mut().rev() {
                    let Some(link) = visits[&cursor].via else {
                        unreachable!("only the BFS source has no predecessor");
                    };
                    *slot = link;
                    cursor = link.from;
                }
                return current.distance;
            }
            for &(edge, reversed) in &self.adjacency[&node] {
                *steps -= 1;
                let candidate = Visit {
                    distance: current.distance + 1,
                    reversals: current.reversals + usize::from(reversed),
                    via: Some(edge),
                };
                if let Some(old) = visits.get_mut(&edge.to) {
                    if candidate.distance == old.distance && candidate.reversals < old.reversals {
                        *old = candidate;
                    }
                } else {
                    visits.insert(edge.to, candidate);
                    queue.push_back(edge.to);
                }
            }
        }
        run.len()
    }
}
