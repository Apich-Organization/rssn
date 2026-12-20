//! Numeric propagation with one watched operand per blocked spelling.
//!
//! During this pass the graph structure is fixed and a class can only go
//! from missing to known. Thus a ready spelling stays ready and its pure
//! evaluator need only run once, even if the result is nonfinite.

use std::cmp::Reverse;
use std::collections::BinaryHeap;

use super::Ball;
use super::ClassId;
use super::Graph;
use super::NodeId;
use super::core;
use crate::graph::id::FastMap;
use crate::graph::id::to_u32;

struct Watch {
    node: NodeId,
    /// Everything before this offset is known once the watch fires.
    resume: u32,
    /// Intrusive list of spellings waiting for the same class.
    next: usize,
}

#[derive(Default)]
struct Wakeups {
    heads: FastMap<ClassId, usize>,
    // Allocated in the original reverse-discovery and enode iteration
    // order. Indices therefore also serve as stable scheduling ranks.
    watches: Vec<Watch>,
    current: BinaryHeap<Reverse<usize>>,
    later: BinaryHeap<Reverse<usize>>,
}

#[allow(
    clippy::indexing_slicing,
    reason = "heads and heap entries are ranks allocated by this append-only watch arena"
)]
impl Wakeups {
    const END: usize = usize::MAX;

    #[allow(
        clippy::single_call_fn,
        reason = "encapsulates the intrusive watch list invariant"
    )]
    fn block(
        &mut self,
        node: NodeId,
        child: ClassId,
        resume: usize,
    ) {
        let rank = self.watches.len();
        let next = self.heads.insert(child, rank).unwrap_or(Self::END);
        self.watches.push(Watch {
            node,
            resume: to_u32(resume),
            next,
        });
    }

    fn wake(
        &mut self,
        graph: &Graph,
        class: ClassId,
        cursor: usize,
    ) {
        let Some(mut rank) = self.heads.remove(&class) else {
            return;
        };
        while rank != Self::END && !crate::cancellation::is_cancelled() {
            let watch = &mut self.watches[rank];
            let next = watch.next;
            if graph.approx(graph.find(watch.node)).is_none() {
                let mut suffix = graph
                    .children(watch.node)
                    .iter()
                    .enumerate()
                    .skip(watch.resume as usize);
                if let Some((index, missing)) = suffix.find_map(|(index, &child)| {
                    let child = graph.find(child);
                    graph.approx(child).is_none().then_some((index, child))
                }) {
                    watch.resume = to_u32(index.saturating_add(1));
                    watch.next = self.heads.insert(missing, rank).unwrap_or(Self::END);
                } else if rank > cursor {
                    self.current.push(Reverse(rank));
                } else {
                    self.later.push(Reverse(rank));
                }
            }
            rank = next;
        }
    }

    #[allow(
        clippy::single_call_fn,
        reason = "keeps sweep transitions internal to the priority queues"
    )]
    fn pop(&mut self) -> Option<(usize, NodeId)> {
        if self.current.is_empty() {
            std::mem::swap(&mut self.current, &mut self.later);
        }
        let Reverse(rank) = self.current.pop()?;
        Some((rank, self.watches[rank].node))
    }
}

/// A missing argument gives its class and the offset just after it.
/// The initial pass folds available arguments directly, without building
/// a dependency index for the usual children-first case.
fn evaluate(
    graph: &Graph,
    node: NodeId,
    args: &mut Vec<f64>,
) -> Result<Option<Ball>, (ClassId, usize)> {
    let op = graph.op(node);
    let Some(eval) = graph.ops().get(op).eval else {
        return Ok(None);
    };
    args.clear();
    let mut rad = 0.0_f64;
    let mut sum = Ball::exact(0.0);
    let mut product = Ball::exact(1.0);
    for (index, &child) in graph.children(node).iter().enumerate() {
        let class = graph.find(child);
        let Some(ball) = graph.approx(class) else {
            return Err((class, index.saturating_add(1)));
        };
        args.push(ball.mid);
        rad = rad.max(ball.rad);
        match op {
            | core::ADD => sum = sum.add(ball),
            | core::MUL => product = product.mul(ball),
            | _ => {},
        }
    }
    let mid = eval(args);
    if !mid.is_finite() {
        return Ok(None);
    }
    // Preserve exact witnesses and the original outward rounding for
    // arithmetic. Other operators inherit the largest child radius.
    if rad > 0.0 {
        let amplified = match op {
            | core::ADD => sum.rad,
            | core::MUL => product.rad,
            | _ => rad,
        };
        if amplified.is_finite() {
            rad = rad.max(amplified);
        }
    }
    Ok(Some(Ball { mid, rad }))
}

/// Reproduce the first finite witness of ordered full sweeps. Waking a
/// spelling whose turn has passed defers it to the next sweep. Even if
/// several alternatives become ready in reverse order, the first one
/// visited by the original scan still wins.
pub(super) fn propagate_witnesses(
    graph: &mut Graph,
    classes: &[ClassId],
) -> bool {
    let mut changed = false;
    let mut args = Vec::new();
    let mut queue = Wakeups::default();
    for &class in classes.iter().rev() {
        if crate::cancellation::is_cancelled() {
            return changed;
        }
        if graph.approx(class).is_some() {
            continue;
        }
        let found = graph.enodes(class).find_map(|node| {
            match evaluate(graph, node, &mut args) {
                | Ok(ball) => ball,
                | Err((missing, resume)) => {
                    queue.block(node, missing, resume);
                    None
                },
            }
        });
        if let Some(ball) = found
            && graph.set_approx(class, ball)
        {
            changed = true;
            // All recorded watches are behind the initial scan.
            queue.wake(graph, graph.find(NodeId(class.0)), Wakeups::END);
        }
    }
    while let Some((rank, node)) = queue.pop() {
        if crate::cancellation::is_cancelled() {
            break;
        }
        let class = graph.find(node);
        if graph.approx(class).is_some() {
            continue;
        }
        let Ok(found) = evaluate(graph, node, &mut args) else {
            unreachable!("all watched operands are known and witnesses cannot disappear");
        };
        if let Some(ball) = found
            && graph.set_approx(class, ball)
        {
            changed = true;
            queue.wake(graph, class, rank);
        }
    }
    changed
}

#[cfg(test)]
mod tests {
    use std::sync::atomic::AtomicUsize;
    use std::sync::atomic::Ordering;

    use super::*;
    use crate::graph::op::Arity;
    use crate::graph::op::OpDescriptor;

    #[test]
    fn watched_chain_skips_nonfinite_retries_and_resumes_wide_nodes() {
        static ATTEMPTS: AtomicUsize = AtomicUsize::new(0);
        let mut g = Graph::new();
        let reject = g
            .ops_mut()
            .register(OpDescriptor::new("reject", Arity::Fixed(1)).eval(|_| {
                ATTEMPTS.fetch_add(1, Ordering::Relaxed);
                f64::NAN
            }))
            .unwrap_or_else(|err| panic!("{err:?}"));
        let one = g.int(1);
        let invalid = g.node(reject, &[one]);
        let mut chain = Vec::new();
        let mut last = one;
        for _ in 0..256 {
            last = g.node(core::POW, &[last, one]);
            chain.push(last);
        }
        chain.push(last);
        let sum = g.node(core::ADD, &chain);
        let mut classes: Vec<_> = chain.iter().take(256).map(|&n| g.find(n)).collect();
        classes.extend([g.find(sum), g.find(invalid)]);
        assert!(propagate_witnesses(&mut g, &classes));
        assert_eq!(g.approx(g.find(sum)).map(|b| b.mid), Some(257.0));
        assert!(g.approx(g.find(invalid)).is_none());
        assert_eq!(ATTEMPTS.load(Ordering::Relaxed), 1);
    }

    #[test]
    fn watched_cycle_needs_a_grounded_spelling() {
        let mut g = Graph::new();
        let x = g.sym("x");
        let one = g.int(1);
        let source = g.node(core::POW, &[x, one]);
        let middle = g.node(core::ADD, &[source, source]);
        let half = g.float(0.5);
        let feedback = g.node(core::MUL, &[middle, half]);
        assert!(g.union(feedback, source));
        g.rebuild();
        let classes = [g.find(source), g.find(middle)];
        assert!(!propagate_witnesses(&mut g, &classes));
        assert!(g.set_approx(g.find(x), Ball::exact(3.0)));
        assert!(propagate_witnesses(&mut g, &classes));
        assert_eq!(g.approx(g.find(middle)).map(|b| b.mid), Some(6.0));
    }

    #[test]
    fn watched_alternatives_preserve_sweep_priority() {
        let mut g = Graph::new();
        let one = g.int(1);
        let two = g.int(2);
        let seed = g.node(core::POW, &[two, one]);
        let a = g.node(core::ADD, &[seed, one]);
        let b = g.node(core::MUL, &[seed, two]);
        let left = g.node(core::POW, &[a, one]);
        let right = g.node(core::POW, &[b, one]);
        // Distinguishable outputs make the winning spelling observable.
        assert!(g.union(left, right));
        g.rebuild();
        let root = g.find(left);
        let first = g.enodes(root).next().unwrap_or(NodeId::NONE);
        let (early, late, expected) = if first == left {
            (a, b, 3.0)
        } else {
            (b, a, 4.0)
        };
        let early = g.find(early);
        let late = g.find(late);
        let seed = g.find(seed);
        // Both children become known after the parent's turn. The earlier
        // spelling wins the next sweep despite waking second.
        assert!(propagate_witnesses(&mut g, &[seed, early, late, root]));
        assert_eq!(g.approx(root).map(|b| b.mid), Some(expected));
        g.clear_witnesses();
        // Now only the later spelling is ready at the parent's turn.
        assert!(propagate_witnesses(&mut g, &[seed, early, root, late]));
        assert_eq!(g.approx(root).map(|b| b.mid), Some(7.0 - expected));
    }
}
