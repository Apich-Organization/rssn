//! Realification of conjugate Rothstein–Trager logarithms.
//!
//! For a residue a+iβ, write G=A+iβB with β²=w>0 and A,B in the
//! real parameter field. The sum of both logarithms is
//! `a ln(A²+w B²) − 2β arg(A+iβB)`. In the rational base layer we
//! rectify the argument using Rioboo's Bézout recursion. After removing
//! the common polynomial factor, choose U,V with UA+VB=1. The factor
//! U−iV/β makes the real part one. Hence, up to a local constant,
//! `arg(A+iβB) = atan(β(UB−VA/w)) + arg(U+iβ(V/w))`.
//! Each recurrence decreases degree. Its arctangents have polynomial
//! arguments over a real number field, so the real primitive acquires
//! no extra discontinuities at finite points of the input's domain.
//!
//! For coefficients varying in lower generators a Bézout step may
//! introduce a pole on specialization. Such a logarithm uses the local
//! atan2 chart, unless a constant component already sets a safe axis.
//!
//! [Symbolic–numeric integration of rational functions, §3][paper]
//!
//! [paper]: https://www.csd.uwo.ca/~mmorenom/Publications/Symbolic-Numeric-Integration-of-Rational-Functions.pdf

use super::Extension;
use super::complex_roots::Embeddings;
use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::OpId;
use crate::graph::op::core;
use crate::rules::calculus::risch::Q;
use crate::rules::calculus::risch::elem::Coeff;
use crate::rules::calculus::risch::elem::Elem;
use crate::rules::calculus::risch::poly;
use crate::rules::poly::rootof;

type Coefficients<'a, F> = Vec<Extension<'a, F>>;

pub(super) fn render(
    chart: Embeddings,
    argument: &[Elem],
    level: usize,
    graph: &mut Graph,
    logarithm: OpId,
    render_elem: &mut impl FnMut(&mut Graph, &Elem) -> Option<NodeId>,
) -> Option<Vec<NodeId>> {
    let generator = render_elem(graph, &Elem::gen_at(level))?;
    let argument = argument
        .iter()
        .map(|value| Some(value.embed(level).polynomial_parts()?.to_vec()))
        .collect::<Option<Vec<_>>>()?;
    render_polynomial(
        chart,
        &argument,
        generator,
        graph,
        logarithm,
        true,
        render_elem,
    )
}

pub(super) fn render_polynomial<F: Coeff>(
    chart: Embeddings,
    argument: &[Vec<F>],
    generator: NodeId,
    graph: &mut Graph,
    logarithm: OpId,
    allow_local_chart: bool,
    render_coeff: &mut impl FnMut(&mut Graph, &F) -> Option<NodeId>,
) -> Option<Vec<NodeId>> {
    let modulus = poly::monic(
        &chart
            .parameter
            .iter()
            .cloned()
            .map(Q::from_integer)
            .collect::<Vec<_>>(),
    )
    .into_iter()
    .map(|value| F::from_q(&value))
    .collect::<Vec<_>>();
    let real_part = Extension::new(
        chart
            .real
            .into_iter()
            .map(|value| F::from_q(&value))
            .collect(),
        Some(&modulus),
    );
    let imaginary_square = Extension::new(
        chart
            .imaginary_square
            .into_iter()
            .map(|value| F::from_q(&value))
            .collect(),
        Some(&modulus),
    );
    let (a, b) = substitute(argument, &real_part, &imaginary_square);
    let norm = !real_part.is_zero();
    let constant_field =
        |value: &Extension<'_, F>| value.coefficients.iter().all(|c| c.as_q().is_some());
    let constant_axis = |p: &[Extension<'_, F>]| matches!(p, [c] if constant_field(c));
    let angles = if a.iter().chain(&b).all(constant_field) || constant_axis(&a) || constant_axis(&b)
    {
        Some(rectify(&a, &b, &imaginary_square)?)
    } else if allow_local_chart {
        None
    } else {
        return None;
    };
    let sqrt = graph.ops().lookup("sqrt")?;
    let atan = graph.ops().lookup("atan")?;
    let atan2 = graph.ops().lookup("atan2")?;
    let two = graph.int(2);
    let minus_two = graph.int(-2);
    let mut terms = Vec::new();
    for index in chart.indices {
        crate::cancellation::checkpoint().ok()?;
        let root = match chart.parameter.as_slice() {
            | [offset, scale] => graph.num(Number::rat(Q::new(-offset.clone(), scale.clone()))),
            | _ => rootof::make(graph, &chart.parameter, index)?,
        };
        let u = coordinate(
            graph,
            generator,
            root,
            std::slice::from_ref(&real_part),
            render_coeff,
        )?;
        let w = coordinate(
            graph,
            generator,
            root,
            std::slice::from_ref(&imaginary_square),
            render_coeff,
        )?;
        let beta = graph.node(sqrt, &[w]);
        let scale = graph.node(core::MUL, &[minus_two, beta]);
        let real = if norm || angles.is_none() {
            let re = coordinate(graph, generator, root, &a, render_coeff)?;
            let im = coordinate(graph, generator, root, &b, render_coeff)?;
            let im = graph.node(core::MUL, &[beta, im]);
            if norm {
                let a_square = graph.node(core::POW, &[re, two]);
                let b_square = graph.node(core::POW, &[im, two]);
                let norm_square = graph.node(core::ADD, &[a_square, b_square]);
                let log = graph.node(logarithm, &[norm_square]);
                terms.push(graph.node(core::MUL, &[u, log]));
            }
            Some((re, im))
        } else {
            None
        };
        if let Some(angles) = &angles {
            for polynomial in angles {
                let angle = coordinate(graph, generator, root, polynomial, render_coeff)?;
                let angle = graph.node(core::MUL, &[beta, angle]);
                let angle = graph.node(atan, &[angle]);
                terms.push(graph.node(core::MUL, &[scale, angle]));
            }
        } else if let Some((re, im)) = real {
            let angle = graph.node(atan2, &[im, re]);
            terms.push(graph.node(core::MUL, &[scale, angle]));
        }
    }
    Some(terms)
}

/// Returns Re G and Im G/β as polynomials in the current generator.
fn substitute<'a, F: Coeff>(
    argument: &[Vec<F>],
    u: &Extension<'a, F>,
    w: &Extension<'a, F>,
) -> (Coefficients<'a, F>, Coefficients<'a, F>) {
    let mut a = Vec::new();
    let mut b = Vec::new();
    for polynomial in argument.iter().rev() {
        let next_b = poly::add(&a, &poly::scale(&b, u));
        a = poly::sub(&poly::scale(&a, u), &poly::scale(&b, w));
        let coefficient = polynomial
            .iter()
            .cloned()
            .map(Extension::from_base)
            .collect::<Vec<_>>();
        a = poly::add(&a, &coefficient);
        b = next_b;
    }
    (a, b)
}

/// All angular terms have the form atan(β*polynomial).
fn rectify<F: Coeff>(
    a: &[F],
    b: &[F],
    w: &F,
) -> Option<Vec<Vec<F>>> {
    let mut output = Vec::new();
    if a.is_empty() || b.is_empty() {
        return Some(output);
    }
    let gcd = poly::checked_gcd(a, b)?;
    let mut a = poly::exact_div(a, &gcd)?;
    let mut b = poly::exact_div(b, &gcd)?;
    let inverse_w = w.inv()?;
    while !a.is_empty() && !b.is_empty() {
        crate::cancellation::checkpoint().ok()?;
        if let [constant] = a.as_slice() {
            output.push(poly::scale(&b, &constant.inv()?));
            break;
        }
        if let [constant] = b.as_slice() {
            output.push(poly::scale(&a, &constant.inv()?.mul(&inverse_w).neg()));
            break;
        }
        let degree = a.len().max(b.len());
        let u = poly::inverse_mod(&a, &b)?;
        let v = poly::exact_div(&poly::sub(&[F::one()], &poly::mul(&u, &a)), &b)?;
        let v = poly::scale(&v, &inverse_w);
        output.push(poly::sub(&poly::mul(&u, &b), &poly::mul(&v, &a)));
        if u.len().max(v.len()) >= degree {
            return None;
        }
        (a, b) = (u, v);
    }
    Some(output)
}

/// Keep evaluations in both the constant field and the generator
/// compact when a later conic substitution inserts a rational chart.
fn coordinate<F: Coeff>(
    graph: &mut Graph,
    generator: NodeId,
    root: NodeId,
    coefficients: &[Extension<'_, F>],
    render_coeff: &mut impl FnMut(&mut Graph, &F) -> Option<NodeId>,
) -> Option<NodeId> {
    let coefficients = coefficients
        .iter()
        .map(|value| {
            let coefficients = value
                .coefficients
                .iter()
                .map(|coefficient| render_coeff(graph, coefficient))
                .collect::<Option<Vec<_>>>()?;
            Some(crate::rules::calculus::poly_eval::node(
                graph,
                root,
                &coefficients,
            ))
        })
        .collect::<Option<Vec<_>>>()?;
    if let [constant] = coefficients.as_slice() {
        return Some(*constant);
    }
    Some(crate::rules::calculus::poly_eval::node(
        graph,
        generator,
        &coefficients,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rules::calculus::algebraic_field::Frac;
    use crate::rules::poly::univariate::derivative;

    #[test]
    fn rectified_angles_verify_as_an_exact_rational_differential() {
        let as_q = |polynomial: &[i32]| {
            polynomial
                .iter()
                .map(|&c| Q::from_integer(c.into()))
                .collect::<Vec<_>>()
        };
        for (a, b) in [
            (&[-1, 0, 1][..], &[0, 1][..]),
            (&[1, 0, 0, 1][..], &[0, 1, 1][..]),
            (&[-2][..], &[0, 1][..]),
            (&[0, 1][..], &[-2][..]),
        ] {
            let (a, b) = (as_q(a), as_q(b));
            let w = Q::from_integer(5.into());
            let original = Frac::new(
                &poly::sub(
                    &poly::mul(&a, &derivative(&b)),
                    &poly::mul(&b, &derivative(&a)),
                ),
                &poly::add(&poly::mul(&a, &a), &poly::scale(&poly::mul(&b, &b), &w)),
            )
            .unwrap();
            let angles = rectify(&a, &b, &w).unwrap();
            let result = angles
                .into_iter()
                .try_fold(Frac::zero(), |sum, term| {
                    let derivative = Frac::new(
                        &derivative(&term),
                        &poly::add(&[Q::one()], &poly::scale(&poly::mul(&term, &term), &w)),
                    )?;
                    sum.add(&derivative)
                })
                .unwrap();
            assert_eq!(original, result);
        }
    }
}
