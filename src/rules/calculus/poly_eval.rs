//! Compact evaluation of a polynomial in a possibly composite argument.
//! Keeping this operation in the graph avoids distributing algebraic
//! constants and conic substitutions before evaluation or differentiation.

use crate::graph::Arity;
use crate::graph::ComplexEval;
use crate::graph::DimRule;
use crate::graph::Graph;
use crate::graph::Installer;
use crate::graph::NodeId;
use crate::graph::OpDescriptor;
use crate::graph::RuleError;
use crate::graph::op::core;

pub(super) const NAME: &str = "poly_eval";

pub(super) fn install(i: &mut Installer<'_>) -> Result<(), RuleError> {
    let op = i.op(OpDescriptor::new(NAME, Arity::Variadic)
        .eval(|values| {
            let Some((&at, coefficients)) = values.split_first() else {
                return f64::NAN;
            };
            coefficients
                .iter()
                .rev()
                .fold(0.0, |acc, &value| acc.mul_add(at, value))
        })
        .doc(
            "`poly_eval(x, c0, …, cn)`: evaluates the polynomial with ascending coefficients at x.",
        ))?;
    i.dim(op, DimRule::NonMetric);
    i.graph().ops_mut().set_attr(
        op,
        ComplexEval(|values| {
            let (&at, coefficients) = values.split_first()?;
            Some(
                coefficients
                    .iter()
                    .rev()
                    .fold(num_complex::Complex64::new(0.0, 0.0), |acc, &value| {
                        acc * at + value
                    }),
            )
        }),
    );
    Ok(())
}

pub(super) fn node(
    graph: &mut Graph,
    at: NodeId,
    coefficients: &[NodeId],
) -> NodeId {
    let zero = graph.int(0);
    let end = coefficients
        .iter()
        .rposition(|&coefficient| coefficient != zero)
        .map_or(0, |index| index + 1);
    let coefficients = &coefficients[..end];
    match coefficients {
        | [] => zero,
        | [constant] => *constant,
        | [constant, linear]
            if *constant == zero
                && graph
                    .number_of(*linear)
                    .is_some_and(crate::graph::Number::is_one) =>
        {
            at
        },
        | _ => {
            if let Some(op) = graph.ops().lookup(NAME) {
                let mut arguments = vec![at];
                arguments.extend_from_slice(coefficients);
                graph.node(op, &arguments)
            } else {
                coefficients.iter().rev().fold(zero, |sum, &coefficient| {
                    let product = graph.node(core::MUL, &[sum, at]);
                    graph.node(core::ADD, &[coefficient, product])
                })
            }
        },
    }
}

pub(super) fn derivative(
    graph: &mut Graph,
    arguments: &[NodeId],
    derivatives: &[NodeId],
    zero: NodeId,
) -> Option<NodeId> {
    let (&at, coefficients) = arguments.split_first()?;
    let (&d_at, d_coefficients) = derivatives.split_first()?;
    let direct = node(graph, at, d_coefficients);
    if d_at == zero || coefficients.len() <= 1 {
        return Some(direct);
    }
    let through_at = formal_derivative(graph, coefficients)?;
    let through_at = node(graph, at, &through_at);
    let through_at = graph.node(core::MUL, &[d_at, through_at]);
    Some(graph.node(core::ADD, &[direct, through_at]))
}


pub(super) fn formal_derivative(
    graph: &mut Graph,
    coefficients: &[NodeId],
) -> Option<Vec<NodeId>> {
    coefficients
        .iter()
        .copied()
        .enumerate()
        .skip(1)
        .map(|(index, coefficient)| {
            let index = graph.int(i64::try_from(index).ok()?);
            Some(graph.node(core::MUL, &[index, coefficient]))
        })
        .collect()
}
