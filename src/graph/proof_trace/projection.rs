//! A second, finer partition for recording congruence *candidates*.
//!
//! The ordinary graph might know a=b=c while only b=c is certified.
//! A star centred on f(a) then hides the valid proof f(b)=f(c). Maintain
//! an incremental partition of endpoints linked at the certified level,
//! and add one supplementary star per projected key in a repair wave.
//! The partition is never evidence. In particular it ignores premise
//! restrictions, which replay must still check on the concrete operands.

use super::FastMap;
use super::Graph;
use super::Justification;
use super::Level;
use super::NodeId;
use super::OpFlags;
use super::ProofTrace;
use super::VaryingArguments;

#[derive(Clone, Debug, Default)]
pub(super) struct Projection {
    /// Historical prefix already scanned in edge order.
    through: usize,
    forest: FastMap<NodeId, (NodeId, usize)>,
}

impl Projection {
    pub(super) fn root(
        &self,
        mut node: NodeId,
    ) -> NodeId {
        while let Some(&(parent, _)) = self.forest.get(&node) {
            if parent == node {
                break;
            }
            node = parent;
        }
        node
    }

    fn link(
        &mut self,
        a: NodeId,
        b: NodeId,
    ) {
        let (x, y) = (self.root(a), self.root(b));
        if x == y {
            return;
        }
        let sx = self.forest.get(&x).map_or(1, |entry| entry.1);
        let sy = self.forest.get(&y).map_or(1, |entry| entry.1);
        let (big, small) = if sx >= sy { (x, y) } else { (y, x) };
        self.forest.insert(small, (big, 0));
        self.forest.insert(big, (big, sx.saturating_add(sy)));
    }
}

impl ProofTrace {
    fn advance_projection(&mut self) {
        // Do not revisit an old congruence when a later proof arrives.
        // Its operand obligations belong to its own historical prefix.
        for edge in self.edges.iter().skip(self.projection.through) {
            let justified = match self.justifications.get(edge.reason as usize) {
                | Some(Justification::Checked(step)) => step.level == Level::Certified,
                | Some(Justification::Congruence {
                    operands,
                    permutable,
                    level: Level::Certified,
                }) => {
                    if operands
                        .iter()
                        .all(|&(a, b)| self.projection.root(a) == self.projection.root(b))
                    {
                        true
                    } else if *permutable {
                        let (mut lhs, mut rhs): (Vec<_>, Vec<_>) = operands
                            .iter()
                            .map(|&(a, b)| (self.projection.root(a), self.projection.root(b)))
                            .unzip();
                        lhs.sort_unstable();
                        rhs.sort_unstable();
                        lhs == rhs
                    } else {
                        false
                    }
                },
                | _ => false,
            };
            if justified {
                self.projection.link(edge.left, edge.right);
            }
        }
        self.projection.through = self.edges.len();
    }
}

impl Graph {
    /// Freeze the projection before logging any parent equalities. The
    /// ordinary twin identifies a bucket with common operator, payload and
    /// arity. Treat a lazy selector as concrete even inside that bucket.
    pub(in crate::graph) fn record_wave_siblings(
        &mut self,
        pairs: &[(NodeId, NodeId)],
    ) {
        let Some(trace) = self.proof_trace.as_mut() else {
            return;
        };
        trace.advance_projection();
        if pairs.len() < 2 {
            return;
        }
        let mut anchors = FastMap::default();
        let mut known = crate::graph::id::FastSet::default();
        let mut extra = Vec::new();
        let Some(trace) = self.proof_trace.as_ref() else {
            return;
        };
        for &(user, twin) in pairs {
            let op = self.op(twin);
            let descriptor = self.ops().get(op);
            if descriptor.binder.is_some() || self.ops().attr::<VaryingArguments>(op).is_some() {
                continue;
            }
            let flags = descriptor.flags;
            let signature = |node| {
                let mut key = self.children(node).to_vec();
                let start = usize::from(flags.has(OpFlags::DEFER_BRANCHES)).min(key.len());
                let suffix = key.get_mut(start..).unwrap_or_default();
                for child in &mut *suffix {
                    *child = trace.projection.root(*child);
                }
                if flags.has(OpFlags::COMMUTATIVE) {
                    suffix.sort_unstable();
                }
                (twin, key)
            };
            if known.insert(twin) {
                anchors.insert(signature(twin), twin);
            }
            let anchor = *anchors.entry(signature(user)).or_insert(user);
            if anchor != twin && anchor != user {
                extra.push((user, anchor));
            }
        }
        for (left, right) in extra {
            self.record_congruence(left, right);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::EqualitySupport;

    #[test]
    fn legacy_center_cannot_hide_a_certified_sibling_path() {
        let mut g = Graph::new();
        let [a, b, c] = ["a", "b", "c"].map(|s| g.sym(s));
        let [fa, fb, fc] = ["f(a)", "f(b)", "f(c)"].map(|s| g.parse(s).unwrap_or(NodeId::NONE));
        g.begin_proof_trace();
        g.union_proven(a, b, EqualitySupport::default());
        g.union_certified(b, c, EqualitySupport::default());
        g.rebuild();
        assert!(g.certified_proof_support(fb, fc).is_some());
        assert!(g.certified_proof_support(fa, fc).is_none());
    }
}
