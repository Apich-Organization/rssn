//! Term adapter for the exact curve calculation.

use num_rational::BigRational;
use num_traits::ToPrimitive;
use num_traits::Zero;

use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::op::core;

use super::Curve;
use super::Element;
use super::Failure;
use super::Frac;
use super::Polynomial;
use super::check;
use super::checkpoint;
use super::field;
use super::integer;
use crate::rules::calculus::algebraic_term as term;

const Z_DEGREE: usize = 32;
const MAX_DEPTH: usize = 160;
const MAX_NODES: usize = 4096;
const MAX_POWER: u64 = 256;

struct Parser<'g, 'q> {
    graph: &'g Graph,
    variables: [NodeId; 3],
    curve: &'g Curve<'q>,
    budget: usize,
}

pub(super) fn parse(
    graph: &Graph,
    source: NodeId,
    variables: [NodeId; 3],
    curve: &Curve<'_>,
) -> Result<Polynomial, Failure> {
    Parser {
        graph,
        variables,
        curve,
        budget: MAX_NODES,
    }
    .read(source, 0)
}

fn trim(poly: &mut Polynomial) {
    while poly.last().is_some_and(|e| e.a.is_zero() && e.b.is_zero()) {
        poly.pop();
    }
}

fn constant(n: BigRational) -> Polynomial {
    if n.is_zero() {
        Vec::new()
    } else {
        vec![Element::constant(n)]
    }
}

fn add(
    mut lhs: Polynomial,
    rhs: Polynomial,
) -> Result<Polynomial, Failure> {
    lhs.resize(lhs.len().max(rhs.len()), Element::zero());
    for (a, b) in lhs.iter_mut().zip(rhs) {
        *a = a.add(&b).ok_or(Failure::Inconsistent)?;
        check(a)?;
    }
    trim(&mut lhs);
    Ok(lhs)
}

impl Parser<'_, '_> {
    fn read(
        &mut self,
        node: NodeId,
        depth: usize,
    ) -> Result<Polynomial, Failure> {
        if depth >= MAX_DEPTH || self.budget == 0 {
            return Err(Failure::Budget);
        }
        self.budget -= 1;
        if self.budget.is_multiple_of(64) {
            checkpoint()?;
        }
        let [z, t, y] = self.variables;
        let one = field::one();
        if node == z {
            return Ok(vec![Element::zero(), Element::constant(one)]);
        }
        if node == t {
            return Ok(vec![Element {
                a: Frac::polynomial(&[BigRational::zero(), one]),
                b: Frac::zero(),
            }]);
        }
        if node == y {
            return Ok(vec![Element {
                a: Frac::zero(),
                b: Frac::constant(one),
            }]);
        }
        if let Some(number) = self.graph.number_of(node) {
            let n = number.to_rational().ok_or(Failure::UnsupportedExpression)?;
            let value = constant(n);
            if let Some(c) = value.first() {
                check(c)?;
            }
            return Ok(value);
        }

        let graph = self.graph;
        let children = graph.children(node);
        match graph.op(node) {
            | core::ADD => {
                children.iter().try_fold(Vec::new(), |acc, &child| {
                    add(acc, self.read(child, depth + 1)?)
                })
            },
            | core::MUL => {
                children.iter().try_fold(constant(one), |acc, &child| {
                    let factor = self.read(child, depth + 1)?;
                    self.multiply(&acc, &factor)
                })
            },
            | core::POW => {
                let &[base, power] = children else {
                    return Err(Failure::UnsupportedExpression);
                };
                let power = self
                    .graph
                    .number_of(power)
                    .and_then(Number::to_rational)
                    .filter(BigRational::is_integer)
                    .ok_or(Failure::UnsupportedExpression)?
                    .to_integer()
                    .to_i64()
                    .ok_or(Failure::Budget)?;
                let base = self.read(base, depth + 1)?;
                self.power(base, power)
            },
            | _ => Err(Failure::UnsupportedExpression),
        }
    }

    fn multiply(
        &self,
        a: &[Element],
        b: &[Element],
    ) -> Result<Polynomial, Failure> {
        if a.is_empty() || b.is_empty() {
            return Ok(Vec::new());
        }
        let len = a.len() + b.len() - 1;
        if len > Z_DEGREE + 1 {
            return Err(Failure::Budget);
        }
        let mut out = vec![Element::zero(); len];
        for (i, lhs) in a.iter().enumerate() {
            if lhs.a.is_zero() && lhs.b.is_zero() {
                continue;
            }
            for (j, rhs) in b.iter().enumerate() {
                if rhs.a.is_zero() && rhs.b.is_zero() {
                    continue;
                }
                let prod = lhs.mul(rhs, self.curve.q).ok_or(Failure::Inconsistent)?;
                let slot = &mut out[i + j];
                *slot = slot.add(&prod).ok_or(Failure::Inconsistent)?;
                check(slot)?;
            }
        }
        trim(&mut out);
        Ok(out)
    }

    fn power(
        &self,
        mut base: Polynomial,
        exponent: i64,
    ) -> Result<Polynomial, Failure> {
        let mut n = exponent.unsigned_abs();
        if n > MAX_POWER {
            return Err(Failure::Budget);
        }
        if exponent < 0 {
            let [coefficient] = base.as_mut_slice() else {
                return Err(Failure::UnsupportedExpression);
            };
            *coefficient = coefficient
                .inverse(self.curve.q)
                .ok_or(Failure::UnsupportedExpression)?;
            check(coefficient)?;
        }
        let mut out = constant(integer(1));
        while n != 0 {
            if n & 1 == 1 {
                out = self.multiply(&out, &base)?;
            }
            n >>= 1;
            if n != 0 {
                base = self.multiply(&base, &base)?;
            }
        }
        Ok(out)
    }
}

pub(super) fn emit(
    graph: &mut Graph,
    [z, t, y]: [NodeId; 3],
    polynomial: &[Element],
) -> NodeId {
    let terms = polynomial
        .iter()
        .enumerate()
        .filter_map(|(i, e)| {
            let mut sum = Vec::new();
            if !e.a.is_zero() {
                sum.push(term::frac_node(graph, t, &e.a));
            }
            if !e.b.is_zero() {
                let coefficient = term::frac_node(graph, t, &e.b);
                sum.push(graph.node(core::MUL, &[coefficient, y]));
            }
            if sum.is_empty() {
                return None;
            }
            let node = term::add_all(graph, &sum);
            if i == 0 {
                return Some(node);
            }
            let exponent = graph.num(Number::Int(i.into()));
            let power = if i == 1 {
                z
            } else {
                graph.node(core::POW, &[z, exponent])
            };
            Some(graph.node(core::MUL, &[node, power]))
        })
        .collect::<Vec<_>>();
    term::add_all(graph, &terms)
}
