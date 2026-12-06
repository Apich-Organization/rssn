//! Separated hyperexponential modules over the monomial tower.
//!
//! An elementary factor may be left in its original representation when
//! only its logarithmic derivative is needed. This makes powers of an
//! element of a logarithmic or exponential tower usable even though that
//! power itself is not a rational function in the tower's generators.

use std::collections::BTreeMap;
use std::collections::HashMap;

use num_traits::One;
use num_traits::Zero;

use super::Q;
use super::tower_rde;
use crate::graph::Cx;
use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::SymbolId;
use crate::graph::op::core;
use crate::rules::calculus::diff::Differentiate;
use crate::rules::calculus::integrate::Functions;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Generator {
    Exponential(NodeId),
    Radical(NodeId),
}

type Basis = Vec<(Generator, Q)>;

pub(in crate::rules::calculus) fn integrate(
    cx: &mut Cx<'_>,
    functions: Functions,
    input: NodeId,
    x: NodeId,
) -> Option<NodeId> {
    if !super::hyper::has_generator(cx.graph, functions, input, true) {
        return None;
    }
    let symbol = cx.graph.symbol_of(x)?;
    let terms = factors(cx.graph, input, core::ADD);
    if terms.len() > 64 {
        return None;
    }
    let mut groups: BTreeMap<Basis, Vec<NodeId>> = BTreeMap::new();
    for term in terms {
        let (basis, coefficient) = separate(cx.graph, functions, term, symbol)?;
        groups.entry(basis).or_default().push(coefficient);
    }
    if groups.keys().all(|basis| {
        basis
            .iter()
            .all(|(factor, _)| matches!(factor, Generator::Exponential(_)))
    }) {
        return None;
    }

    let different = Differentiate { diff: functions.diff };
    let mut derivatives = BTreeMap::new();
    let mut pieces = Vec::new();
    for (basis, coefficients) in groups {
        crate::cancellation::checkpoint().ok()?;
        let coefficient = super::sum(cx.graph, &coefficients);
        let mut slopes = Vec::new();
        for &(generator, ref exponent) in &basis {
            let slope = match derivatives.entry(generator) {
                | std::collections::btree_map::Entry::Occupied(slot) => *slot.get(),
                | std::collections::btree_map::Entry::Vacant(slot) => {
                    let value = match generator {
                        | Generator::Exponential(node) => {
                            let argument =
                                super::exponential_phase(cx.graph, functions, node, symbol)?;
                            different.derive(cx.graph, argument, symbol, x)
                        },
                        | Generator::Radical(argument) => {
                            let derivative = different.derive(cx.graph, argument, symbol, x);
                            let inverse = power(cx.graph, argument, &(-Q::one()));
                            super::product(cx.graph, &[derivative, inverse])
                        },
                    };
                    *slot.insert(value)
                },
            };
            let weight = cx.graph.num(Number::rat(exponent.clone()));
            slopes.push(super::product(cx.graph, &[weight, slope]));
        }
        let a = super::sum(cx.graph, &slopes);
        // A list preserves both inputs to the solver, even if a+b would
        // cancel a generator before collection.
        let generators_input = cx.graph.node(core::LIST, &[a, coefficient]);
        let mut generators = Vec::new();
        super::collect(
            cx.graph,
            generators_input,
            symbol,
            functions,
            &mut generators,
        );
        if generators.len() > super::MAX_LEVELS {
            return None;
        }
        let (tower, index) = super::build_tower(cx, functions, &generators, x, symbol)?;
        let mut memo = HashMap::new();
        let a = super::elem_of(cx.graph, a, tower.depth(), x, &index, &mut memo)?;
        let b = super::elem_of(cx.graph, coefficient, tower.depth(), x, &index, &mut memo)?;
        let solution = tower_rde::solve(&a, &b, tower.depth(), &tower)?;
        let nodes: Vec<NodeId> = generators.iter().map(|g| g.node).collect();
        let mut product = vec![super::term_of(cx.graph, &solution, x, &nodes)?];
        for (generator, exponent) in basis {
            let base = match generator {
                | Generator::Exponential(node) | Generator::Radical(node) => node,
            };
            product.push(power(cx.graph, base, &exponent));
        }
        pieces.push(super::product(cx.graph, &product));
    }
    Some(super::sum(cx.graph, &pieces))
}

fn separate(
    graph: &mut Graph,
    functions: Functions,
    term: NodeId,
    symbol: SymbolId,
) -> Option<(Basis, NodeId)> {
    let mut basis = BTreeMap::<Generator, Q>::new();
    let mut coefficient = Vec::new();
    for factor in factors(graph, term, core::MUL) {
        let mut base = factor;
        let mut exponent = Q::one();
        if graph.op(base) == core::POW {
            let &[arg, degree] = graph.children(base) else {
                return None;
            };
            if let Some(value) = graph.number_of(degree).and_then(Number::to_rational) {
                exponent = value;
                base = arg;
            }
        }
        if exponent.is_integer() && graph.op(base) == functions.sqrt {
            let &[radicand] = graph.children(base) else {
                return None;
            };
            *basis.entry(Generator::Radical(radicand)).or_default() +=
                exponent / Q::from_integer(2.into());
        } else if !exponent.is_integer() {
            *basis.entry(Generator::Radical(base)).or_default() += exponent;
        } else if graph.op(base) == functions.exp || super::is_variable_power(graph, base, symbol) {
            *basis.entry(Generator::Exponential(base)).or_default() += exponent;
        } else {
            coefficient.push(factor);
        }
    }
    for (generator, exponent) in &mut basis {
        if let Generator::Radical(base) = generator {
            let integer = exponent.floor();
            if !integer.is_zero() {
                coefficient.push(power(graph, *base, &integer));
                *exponent -= integer;
            }
        }
    }
    basis.retain(|_, exponent| !exponent.is_zero());
    Some((
        basis.into_iter().collect(),
        super::product(graph, &coefficient),
    ))
}

fn factors(
    graph: &Graph,
    node: NodeId,
    op: crate::graph::OpId,
) -> Vec<NodeId> {
    if graph.op(node) == op {
        graph.children(node).to_vec()
    } else {
        vec![node]
    }
}

fn power(
    graph: &mut Graph,
    base: NodeId,
    exponent: &Q,
) -> NodeId {
    if exponent.is_one() {
        base
    } else {
        let exponent = graph.num(Number::rat(exponent.clone()));
        graph.node(core::POW, &[base, exponent])
    }
}
