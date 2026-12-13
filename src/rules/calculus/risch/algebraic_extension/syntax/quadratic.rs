//! Transport a quadratic algebraic differential to the radical
//! presentation required by the residue-divisor integrator.
//! The selected `RootOf` branch is restored after the computation.

use std::collections::HashMap;

use super::Coeff;
use super::DefiningGenerator;
use super::Domain;
use super::Elem;
use super::Q;
use super::term_of;
use crate::graph::Cx;
use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::op::core;
use crate::rules::calculus::integrate::Functions;
use crate::rules::calculus::trager;
use crate::rules::calculus::trager::TragerDecision;

pub(in crate::rules::calculus) fn analyze(
    cx: &mut Cx<'_>,
    functions: Functions,
    input: NodeId,
    x: NodeId,
) -> Option<TragerDecision> {
    let domain = Domain::from_explicit(cx.graph, functions.sqrt, input, x)?;
    let DefiningGenerator::Explicit {
        node,
        aliases,
        polynomial,
        constant: false,
        ..
    } = &domain.generator
    else {
        return None;
    };
    let [b, a, one] = polynomial.as_slice() else {
        return None;
    };
    if !one.is_one() {
        return None;
    }
    let extension = domain.extension()?;
    // Check that the input really is in the declared algebra and has
    // no binders before performing expression transport.
    domain.lower(cx.graph, &extension, input, x)?;

    let four = Elem::from_q(&Q::from_integer(4.into()));
    let discriminant = a.mul(a).sub(&four.mul(b));
    let two = Elem::from_q(&Q::from_integer(2.into()));
    let z = extension.add(
        &extension.scalar(a.clone()),
        &extension.mul(&extension.scalar(two), &extension.generator())?,
    );
    let relation = extension.sub(
        &extension.mul(&z, &z)?,
        &extension.scalar(discriminant.clone()),
    );
    if !relation.is_zero() {
        return None;
    }

    let a = term_of(cx.graph, a, x, &[])?;
    let discriminant = term_of(cx.graph, &discriminant, x, &[])?;
    let half = cx.graph.num(Number::fraction(1, 2)?);
    let negative_one = cx.graph.int(-1);
    let marker = cx.graph.node(core::POW, &[discriminant, half]);
    let minus_a = cx.graph.node(core::MUL, &[negative_one, a]);
    let shifted = cx.graph.node(core::ADD, &[marker, minus_a]);
    let surrogate = cx.graph.node(core::MUL, &[half, shifted]);
    let sources = aliases.iter().copied().collect::<Vec<_>>();
    let transferred = replace(cx.graph, input, &sources, surrogate)?;
    let two = cx.graph.int(2);
    let doubled = cx.graph.node(core::MUL, &[two, *node]);
    let root = cx.graph.node(core::ADD, &[doubled, a]);

    match trager::analyze(cx, transferred, x)? {
        | TragerDecision::Solved {
            primitive,
            elementary: true,
        } => {
            let primitive = replace(cx.graph, primitive, &[marker], root)?;
            Some(TragerDecision::Solved {
                primitive,
                elementary: true,
            })
        },
        | TragerDecision::Partial { primitive, residual } => {
            let primitive = replace(cx.graph, primitive, &[marker], root)?;
            let residual = replace(cx.graph, residual, &[marker], root)?;
            Some(TragerDecision::Partial { primitive, residual })
        },
        | TragerDecision::ProvenObstruction(proof) => {
            Some(TragerDecision::ProvenObstruction(proof))
        },
        | TragerDecision::Solved {
            elementary: false, ..
        } => None,
    }
}

fn replace(
    graph: &mut Graph,
    root: NodeId,
    from: &[NodeId],
    to: NodeId,
) -> Option<NodeId> {
    let mut done = HashMap::new();
    let mut stack = vec![(root, false)];
    while let Some((node, read)) = stack.pop() {
        crate::cancellation::checkpoint().ok()?;
        if done.contains_key(&node) {
            continue;
        }
        if done.len() > super::MAX_NODES {
            return None;
        }
        if from.contains(&node) {
            done.insert(node, to);
            continue;
        }
        let op = graph.op(node);
        let children = graph.children(node);
        if graph.ops().get(op).binder.is_some() {
            return None;
        }
        if children.is_empty() {
            done.insert(node, node);
        } else if read {
            let mapped = children
                .iter()
                .map(|child| done.get(child).copied())
                .collect::<Option<Vec<_>>>()?;
            let result = if mapped == children {
                node
            } else {
                graph.try_node(op, &mapped)?
            };
            done.insert(node, result);
        } else {
            stack.push((node, true));
            stack.extend(children.iter().map(|&child| (child, false)));
        }
    }
    done.get(&root).copied()
}
