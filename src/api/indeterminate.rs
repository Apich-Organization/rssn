//! Domain findings for unreduced extended-real arithmetic.

use std::collections::HashSet;

use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::OpId;
use crate::graph::op::core;
use crate::kernel::diag::Diag;
use crate::kernel::diag::DiagKind;

/// Return the sign of a literal infinity, including a nonzero numeric
/// multiple. A symbolic multiplier could be zero and gives no conclusion.
fn infinity_sign(
    graph: &Graph,
    node: NodeId,
    infinity: OpId,
) -> Option<bool> {
    if graph.op(node) == infinity {
        return Some(false);
    }
    if graph.op(node) != core::MUL {
        return None;
    }
    let mut negative = false;
    let mut found = false;
    for &factor in graph.children(node) {
        if graph.op(factor) == infinity {
            found = true;
        } else {
            let coefficient = graph.as_number(factor)?;
            if coefficient.is_zero() {
                return None;
            }
            negative ^= coefficient.is_negative();
        }
    }
    found.then_some(negative)
}

fn form(
    graph: &Graph,
    node: NodeId,
    infinity: OpId,
) -> Option<&'static str> {
    let children = graph.children(node);
    match (graph.op(node), children) {
        | (core::POW, &[base, exponent]) => {
            if graph.as_number(exponent).is_some_and(Number::is_zero)
                && infinity_sign(graph, base, infinity).is_some()
            {
                return Some("infinity raised to zero");
            }
            if graph
                .as_number(base)
                .is_some_and(|x| x.is_one() || x.to_i64() == Some(-1))
                && infinity_sign(graph, exponent, infinity).is_some()
            {
                return Some("unit base raised to an infinite exponent");
            }
        },
        | (core::MUL, factors) => {
            let mut has_zero = false;
            let mut has_infinity = false;
            for &factor in factors {
                has_zero |= graph.as_number(factor).is_some_and(Number::is_zero);
                if graph.op(factor) == core::POW
                    && let &[base, exp] = graph.children(factor)
                    && graph.as_number(exp).is_some_and(Number::is_negative)
                    && graph.op(base) == infinity
                {
                    has_zero = true;
                }
                has_infinity |= infinity_sign(graph, factor, infinity).is_some();
                if has_zero && has_infinity {
                    return Some("zero times infinity");
                }
            }
        },
        | (core::ADD, terms) => {
            let mut sign = None;
            for &term in terms {
                if let Some(negative) = infinity_sign(graph, term, infinity)
                    && sign
                        .replace(negative)
                        .is_some_and(|previous| previous != negative)
                {
                    return Some("sum of opposite infinities");
                }
            }
        },
        | _ => {},
    }
    None
}

/// Inspect the chosen answer only. Singular trial terms from an unsuccessful
/// rewrite, or a discarded branch, must never taint a regular answer.
pub(super) fn finding(
    graph: &Graph,
    answer: NodeId,
    infinity: OpId,
) -> Option<Diag> {
    let mut stack = vec![answer];
    let mut seen = HashSet::new();
    while let Some(node) = stack.pop() {
        if !seen.insert(node) {
            continue;
        }
        if let Some(reason) = form(graph, node, infinity) {
            let op = graph.ops().get(graph.op(node)).name.as_ref();
            return Some(
                Diag::new(DiagKind::Domain, format!("indeterminate form: {reason}")).in_op(op),
            );
        }
        stack.extend_from_slice(graph.children(node));
    }
    None
}
