//! Bronstein's normal-residue criterion in one transcendental monomial
//! extension of Q(x), after proving the analytic generator transcendental.
//!
//! An elementary primitive of a normal squarefree differential has constant
//! residues. The coefficients of the residue minimal polynomial are all
//! constants if and only if its roots are constants, since the derivation
//! extends uniquely to algebraic elements in characteristic zero. A nonzero
//! derivative of one coefficient is thus an elementary obstruction.
//! Computation failures, special places which cannot be split, and towers
//! whose transcendence has not been established all yield no certificate.
//!
//! [Bronstein, Symbolic Integration Tutorial §3.4][bronstein]
//!
//! [bronstein]: https://www-sop.inria.fr/cafe/Manuel.Bronstein/publications/issac98.pdf

use std::collections::HashMap;

use super::alg;
use super::elem::Coeff;
use super::elem::Elem;
use super::poly;
use super::rational_rde;
use super::tower::Kind;
use super::tower::Tower;
use super::tower_rde;
use crate::graph::Cx;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::op::core;
use crate::rules::calculus::algebraic_field::Frac;
use crate::rules::calculus::integrate::Functions;

const MAX_RDE_DEGREE: usize = 192;

pub(in crate::rules::calculus) fn nonconstant_residue(
    cx: &mut Cx<'_>,
    functions: Functions,
    input: NodeId,
    x: NodeId,
) -> Option<bool> {
    let symbol = cx.graph.symbol_of(x)?;
    let mut generators = Vec::new();
    super::collect(cx.graph, input, symbol, functions, &mut generators);
    if generators.len() != 1 {
        return None;
    }
    let (tower, index) = super::build_tower(cx, functions, &generators, x, symbol)?;
    if !transcendental(&tower)? {
        return None;
    }
    let element = super::elem_of(cx.graph, input, 2, x, &index, &mut HashMap::new())?;
    let normal = normal_fraction(&element, tower.kind(2))?;
    let (numerator, denominator) = normal.parts()?;
    let (_, numerator, denominator) = alg::hermite(numerator, denominator, 2, &tower)?;
    if poly::degree(&denominator)? == 0 {
        return Some(false);
    }
    let normal = Elem::ratio(2, numerator, denominator)?;
    Some(alg::NormalResidues::new(&normal, 2, &tower)?.has_nonconstant(&tower))
}

/// A trace of an algebraic primitive would yield a rational primitive of
/// its derivative, contrary to the checked rational RDE obstruction. For
/// exponentials the norm would yield a rational logarithmic derivative
/// equal to a nonzero integer multiple of the slope. For a tangent the
/// Cayley transform obeys an exponential equation over Q(i)(x). The
/// absence of constants beyond C is understood in the field of analytic
/// germs on the defined branch. The rational RDE bound and ranks remain
/// valid after extending the constants to C.
fn transcendental(tower: &Tower) -> Option<bool> {
    let zero = Frac::zero();
    let (linear, constant) = tower.monomial(2);
    match tower.kind(2) {
        | Kind::Exp => {
            let slope = tower_rde::as_fraction(&linear)?;
            rational_rde::logarithmic_resonance(&zero, &slope, MAX_RDE_DEGREE)
                .ok()
                .map(|candidate| candidate == Some(0))
        },
        | Kind::Tangent => {
            let rate = tower_rde::as_fraction(&constant)?;
            rational_rde::phase_is_transcendental(&rate, MAX_RDE_DEGREE).ok()
        },
        | Kind::Log | Kind::Primitive => {
            let rate = tower_rde::as_fraction(&constant)?;
            rational_rde::solve(&zero, &rate, MAX_RDE_DEGREE)
                .ok()
                .map(|solution| solution.is_none())
        },
    }
}

/// Isolate the normal proper fraction by CRT. The polynomial part and
/// the pure special part have no poles at the remaining normal places.
fn normal_fraction(
    element: &Elem,
    kind: Kind,
) -> Option<Elem> {
    let (numerator, denominator) = element.parts()?;
    let special = match kind {
        | Kind::Exp => vec![Elem::zero(), Elem::one()],
        | Kind::Tangent => vec![Elem::one(), Elem::zero(), Elem::one()],
        | Kind::Log | Kind::Primitive => {
            let numerator = poly::divrem(numerator, denominator)?.1;
            return Elem::ratio(2, numerator, denominator.to_vec());
        },
    };
    let mut normal = denominator.to_vec();
    while let Some(quotient) = poly::exact_div(&normal, &special) {
        normal = quotient;
    }
    if poly::degree(&normal)? == 0 {
        return Some(Elem::zero_at(2));
    }
    let other = poly::exact_div(denominator, &normal)?;
    let inverse = poly::inverse_mod(&other, &normal)?;
    let numerator = poly::divrem(&poly::mul(numerator, &inverse), &normal)?.1;
    Elem::ratio(2, numerator, normal)
}

/// Recognizes c*Dg/ln(g) for rational g and exact rational c. The analytic
/// identity D(li(g))=Dg/ln(g) provides a named primitive independently of
/// the elementary obstruction for the same input.
pub(in crate::rules::calculus) fn logarithmic_integral(
    cx: &mut Cx<'_>,
    functions: Functions,
    input: NodeId,
    x: NodeId,
) -> Option<NodeId> {
    let li = cx.graph.ops().lookup("li")?;
    let factors = if cx.graph.op(input) == core::MUL {
        cx.graph.children(input).to_vec()
    } else {
        vec![input]
    };
    let mut numerator = Vec::new();
    let mut argument = None;
    for factor in factors {
        if cx.graph.op(factor) == core::POW
            && let [base, power] = cx.graph.children(factor)
            && cx.graph.op(*base) == functions.ln
            && cx.graph.number_of(*power).and_then(Number::to_i64) == Some(-1)
        {
            let child = cx.graph.children(*base).first().copied()?;
            if argument.replace(child).is_some() {
                return None;
            }
        } else {
            numerator.push(factor);
        }
    }
    let argument = argument?;
    let numerator = super::product(cx.graph, &numerator);
    let index = HashMap::new();
    let mut memo = HashMap::new();
    let g = super::elem_of(cx.graph, argument, 1, x, &index, &mut memo)?;
    let derivative = g.deriv(&Tower::with_variable());
    let factor = super::elem_of(cx.graph, numerator, 1, x, &index, &mut memo)?;
    let coefficient = factor.mul(&derivative.inv()?).as_q()?;
    let coefficient = cx.graph.num(Number::rat(coefficient));
    let value = cx.graph.node(li, &[argument]);
    Some(super::product(cx.graph, &[coefficient, value]))
}
