//! Necessary condition for binary nonlinear patterns on wide commutative
//! roots. Look for a common binding on two distinct operands before trying
//! all ordered placements. A hash collision merely admits the usual search.

use super::CellId;
use super::Graph;
use super::NIL;
use super::OpId;
use super::Pat;
use super::TreeWindow;
use crate::graph::id::FastMap;

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum Key {
    Tree(u64),
    Bag(OpId, usize, u64),
}

impl TreeWindow {
    // A group absorbed by the last variable of an AC pattern can also
    // match a concrete subtree. Use the same key for both representations.
    fn binding_key(
        &self,
        graph: &Graph,
        cell: CellId,
    ) -> Key {
        if self.atom(cell).is_some() {
            return Key::Tree(self.fingerprint(graph, cell));
        }
        let sum = self.children(cell).fold(0_u64, |sum, child| {
            sum.wrapping_add(self.fingerprint(graph, child))
        });
        Key::Bag(self.op(cell), self.arity(cell), sum)
    }

    fn binding_keys(
        &self,
        graph: &Graph,
        cell: CellId,
        pattern: &Pat,
        variable: u32,
        out: &mut Vec<Key>,
    ) {
        out.clear();
        let Pat::Node(op, args) = pattern else {
            out.push(self.binding_key(graph, cell));
            return;
        };
        if !self.may_match(graph, pattern, cell) {
            return;
        }
        let n = self.arity(cell);
        if n == args.len() || !matches!(args.last(), Some(Pat::Var(v)) if *v == variable) {
            out.extend(
                self.children(cell)
                    .map(|child| self.binding_key(graph, child)),
            );
        } else {
            // The other pattern consumes exactly one child. Subtract its
            // contribution instead of rebuilding each possible remainder.
            let sum = self.children(cell).fold(0_u64, |sum, child| {
                sum.wrapping_add(self.fingerprint(graph, child))
            });
            out.extend(self.children(cell).map(|child| {
                Key::Bag(*op, n - 1, sum.wrapping_sub(self.fingerprint(graph, child)))
            }));
        }
    }

    #[allow(
        clippy::single_call_fn,
        reason = "The placement precheck is independent of the exact backtracking matcher"
    )]
    pub(super) fn possible_pair(
        &self,
        graph: &Graph,
        root: CellId,
        patterns: &[Pat],
    ) -> bool {
        fn variables(pat: &Pat) -> &[Pat] {
            match pat {
                | Pat::Var(_) => std::slice::from_ref(pat),
                | Pat::Node(_, args) if args.len() == 2 => args,
                | _ => &[],
            }
        }
        let [left, right] = patterns else { return true };
        let Some(variable) = variables(left).iter().find_map(|pat| {
            match pat {
                | Pat::Var(v)
                    if variables(right)
                        .iter()
                        .any(|other| matches!(other, Pat::Var(w) if w == v)) =>
                {
                    Some(*v)
                },
                | _ => None,
            }
        }) else {
            return true;
        };
        let mut keys = Vec::new();
        let mut owners = FastMap::default();
        for cell in self.children(root) {
            self.binding_keys(graph, cell, left, variable, &mut keys);
            for &key in &keys {
                let owner = owners.entry(key).or_insert(cell);
                if *owner != cell {
                    *owner = NIL;
                }
            }
        }
        self.children(root).any(|cell| {
            self.binding_keys(graph, cell, right, variable, &mut keys);
            keys.iter()
                .any(|key| owners.get(key).is_some_and(|&owner| owner != cell))
        })
    }
}
