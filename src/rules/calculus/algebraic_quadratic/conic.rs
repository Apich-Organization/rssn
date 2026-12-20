//! Elementary conic differentials without a rational base point.
//!
//! For y²=D, scalar Hermite reduction leaves simple rational poles in the
//! even part and (constant + proper simple fractions) dx/y in the odd part.
//! Each odd real pole has its own reciprocal chart. Nonreal quadratic
//! poles are treated in conjugate pairs using two real affine functions.
//! All changes of basis are local identities on the original sheet.
//! No compositum of the quadratic residue fields is necessary.

#![allow(
    clippy::arithmetic_side_effects,
    clippy::single_call_fn,
    reason = "exact rational partial fractions and distinct elementary charts with nonzero pivots"
)]

use num_rational::BigRational as Q;
use num_traits::Signed;
use num_traits::Zero;

use super::field;
use super::field::Element;
use super::field::Frac;
use super::rat;
use super::term;
use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::op::core;
use crate::rules::calculus::abelian;
use crate::rules::elementary::builtin;
use crate::rules::poly::univariate as poly;
use crate::rules::poly::univariate::QPoly;

struct Part {
    numerator: QPoly,
    factor: QPoly,
}

/// Use the square-free factorization only after scalar reduction.
/// Reconstruct both rational differentials before creating any graph nodes.
fn decompose(value: &Frac) -> Option<(Q, Vec<Part>)> {
    let (constant, proper) = field::divrem(&value.num, &value.den)?;
    if constant.len() > 1 {
        return None;
    }
    let constant = constant.first().cloned().unwrap_or_default();
    let mut check = Frac::constant(constant.clone());
    let mut parts = Vec::new();
    for (factor, order) in poly::factor_checked(&value.den)?.1 {
        crate::cancellation::checkpoint().ok()?;
        if order != 1 || !(2..=3).contains(&factor.len()) {
            return None;
        }
        let factor = field::monic(&factor.into_iter().map(Q::from_integer).collect::<Vec<_>>());
        let cofactor = field::div_exact(&value.den, &factor)?;
        let inverse = field::inverse_mod(&cofactor, &factor)?;
        let numerator = field::rem(&field::mul(&proper, &inverse), &factor)?;
        check = check.add(&Frac::new(&numerator, &factor)?)?;
        parts.push(Part { numerator, factor });
    }
    (check == *value).then_some((constant, parts))
}

/// A denominator created by rationalizing 1/(A+B y) can vanish on
/// the other sheet only. At a real unramified zero of C in the reduced
/// form (A+B y)/C, at least one of the conjugate numerators is a unit.
/// One sheet is regular iff ord(A²-D B²) >= ord(C). In that case leave
/// rendering to the branch-aware solver with the original inverse bases.
fn sheet_safe(
    input: &Element,
    d: &[Q],
) -> Option<bool> {
    let common = field::gcd(&input.a.den, &input.b.den);
    if common.len() <= 1 {
        return Some(true);
    }
    let (a, b, c) = input.to_quotient()?;
    let norm = field::sub(&field::mul(&a, &a), &field::mul(d, &field::mul(&b, &b)));
    let cancelled = field::gcd(&c, &norm);
    let mut candidates = field::gcd(&common, &cancelled);
    // Saturate away factors with insufficient cancellation, as well
    // as branch points where the two sheets do not separate.
    let exclude = field::mul(d, &field::div_exact(&c, &cancelled)?);
    while candidates.len() > 1 {
        crate::cancellation::checkpoint().ok()?;
        let unwanted = field::gcd(&candidates, &exclude);
        if unwanted.len() <= 1 {
            break;
        }
        candidates = field::div_exact(&candidates, &unwanted)?;
    }
    if candidates.len() <= 1 {
        return Some(true);
    }
    for (factor, _) in poly::factor_checked(&candidates)?.1 {
        match factor.as_slice() {
            | [c, b, a] if b * b < (a * c) * 4 => {},
            | _ => return Some(false),
        }
    }
    Some(true)
}

pub(in crate::rules::calculus) fn integrate(
    graph: &mut Graph,
    x: NodeId,
    d: &[Q],
    input: &Element,
) -> Option<NodeId> {
    let [c, b, a] = d else { return None };
    if a.is_zero() || a.is_negative() && b * b <= rat(4, 1) * a * c {
        return None;
    }
    let (exact, tail) = abelian::reduce_algebraic(d, input)?;
    if !sheet_safe(input, d)? {
        return None;
    }
    let (even, rational) = decompose(&tail.a)?;
    let (odd, algebraic) = decompose(&tail.b.scale_poly(d)?)?;
    let radicand = term::poly_node(graph, x, d);
    let y = term::sqrt_node(graph, radicand);
    let mut chart = Chart { graph, x, y, a, b, c };
    let mut sum = Vec::new();
    if !exact.a.is_zero() {
        sum.push(term::frac_node(chart.graph, x, &exact.a));
    }
    if !exact.b.is_zero() {
        let factor = term::frac_node(chart.graph, x, &exact.b);
        sum.push(chart.mul(factor, y));
    }
    if !even.is_zero() {
        let scale = chart.q(&even);
        sum.push(chart.mul(scale, x));
    }
    if !odd.is_zero() {
        let scale = chart.q(&odd);
        let leading = chart.q(a);
        let linear = term::poly_node(chart.graph, x, &[b.clone(), rat(2, 1) * a]);
        let gap = rat(4, 1) * a * c - b * b;
        // For a positive definite quadratic, L + 2√a y can round to
        // zero on the negative tail. On the principal sheet
        // 4a y² = L² + gap, so D asinh(L/√gap) = √a / y.
        if a.is_positive()
            && gap.is_positive()
            && let Some(op) = builtin(chart.graph, "asinh")
        {
            let gap = chart.q(&gap);
            let denominator = term::sqrt_node(chart.graph, gap);
            let argument = term::div_node(chart.graph, linear, denominator);
            let arc = chart.graph.try_node(op, &[argument])?;
            let root = term::sqrt_node(chart.graph, leading);
            let weight = term::div_node(chart.graph, scale, root);
            sum.push(chart.mul(weight, arc));
        } else {
            sum.push(chart.euler(leading, a.is_positive(), linear, y, scale)?);
        }
    }
    for (parts, twisted) in [(rational, false), (algebraic, true)] {
        for part in parts {
            crate::cancellation::checkpoint().ok()?;
            chart.simple(&part, twisted, &mut sum)?;
        }
    }
    Some(term::add_all(chart.graph, &sum))
}

struct Chart<'a> {
    graph: &'a mut Graph,
    x: NodeId,
    y: NodeId,
    a: &'a Q,
    b: &'a Q,
    c: &'a Q,
}

impl Chart<'_> {
    fn q(
        &mut self,
        value: &Q,
    ) -> NodeId {
        term::rat_node(self.graph, value)
    }

    fn mul(
        &mut self,
        a: NodeId,
        b: NodeId,
    ) -> NodeId {
        self.graph.node(core::MUL, &[a, b])
    }

    fn add(
        &mut self,
        a: NodeId,
        b: NodeId,
    ) -> NodeId {
        self.graph.node(core::ADD, &[a, b])
    }

    fn square(
        &mut self,
        arg: NodeId,
    ) -> NodeId {
        let two = self.graph.int(2);
        self.graph.node(core::POW, &[arg, two])
    }

    fn log(
        &mut self,
        arg: NodeId,
    ) -> Option<NodeId> {
        let op = builtin(self.graph, "ln")?;
        self.graph.try_node(op, &[arg])
    }

    fn atan(
        &mut self,
        arg: NodeId,
    ) -> Option<NodeId> {
        let op = builtin(self.graph, "atan")?;
        self.graph.try_node(op, &[arg])
    }

    /// w²=A z²+B z+C, L=2Az+B. The identity L²−4Aw²=Δ≠0
    /// proves the log argument is nonzero and the atan derivative
    /// has the correct orientation even when w is negative.
    fn euler(
        &mut self,
        a: NodeId,
        positive: bool,
        linear: NodeId,
        w: NodeId,
        weight: NodeId,
    ) -> Option<NodeId> {
        let magnitude = if positive {
            a
        } else {
            term::neg_node(self.graph, a)
        };
        let root = term::sqrt_node(self.graph, magnitude);
        let sw = self.mul(root, w);
        let twice = self.add(sw, sw);
        let scale = term::div_node(self.graph, weight, root);
        if positive {
            let argument = self.add(linear, twice);
            let square = self.square(argument);
            let log = self.log(square)?;
            let two = self.graph.int(2);
            let half = term::div_node(self.graph, scale, two);
            Some(self.mul(half, log))
        } else {
            let negative = term::neg_node(self.graph, linear);
            let argument = term::div_node(self.graph, negative, twice);
            let arc = self.atan(argument)?;
            Some(self.mul(scale, arc))
        }
    }

    fn simple(
        &mut self,
        part: &Part,
        twisted: bool,
        sum: &mut Vec<NodeId>,
    ) -> Option<()> {
        let n = part.numerator.first().cloned().unwrap_or_default();
        let m = part.numerator.get(1).cloned().unwrap_or_default();
        match part.factor.as_slice() {
            | [offset, _] => {
                let r = -offset;
                let coefficient = self.q(&n);
                let root = self.q(&r);
                let value = self.a * &r * &r + self.b * &r + self.c;
                if twisted && value.is_zero() {
                    return None;
                }
                let leading = self.q(&value);
                sum.push(self.real(root, coefficient, twisted, leading, value.is_positive())?);
            },
            | [constant, linear, _] => {
                let u = -linear / rat(2, 1);
                let delta = &u * &u - constant;
                let shifted = n + &m * &u;
                if delta.is_negative() {
                    self.conjugate(&u, &(-delta), &m, &shifted, part, twisted, sum)?;
                } else if delta.is_positive() {
                    self.pair(&u, &delta, &m, &shifted, twisted, sum)?;
                } else {
                    return None;
                }
            },
            | _ => return None,
        }
        Some(())
    }

    /// For an odd pole r substitute z=1/(x-r), w=y/(x-r).
    /// Then w²=D(r)z²+D'(r)z+a and dz/w=−dx/((x-r)y).
    fn real(
        &mut self,
        r: NodeId,
        coefficient: NodeId,
        twisted: bool,
        leading: NodeId,
        positive: bool,
    ) -> Option<NodeId> {
        let shift = term::sub_node(self.graph, self.x, r);
        if !twisted {
            let square = self.square(shift);
            let log = self.log(square)?;
            let two = self.graph.int(2);
            let half = term::div_node(self.graph, coefficient, two);
            return Some(self.mul(half, log));
        }
        // Hermite reduction has already removed all ramified odd poles.
        let w = term::div_node(self.graph, self.y, shift);
        let twice = self.add(leading, leading);
        let first = term::div_node(self.graph, twice, shift);
        let second = term::poly_node(self.graph, r, &[self.b.clone(), rat(2, 1) * self.a]);
        let linear = self.add(first, second);
        let weight = term::neg_node(self.graph, coefficient);
        self.euler(leading, positive, linear, w, weight)
    }

    /// Solve both real embeddings of (x-u)²−δ without approximate signs.
    fn pair(
        &mut self,
        u: &Q,
        delta: &Q,
        m: &Q,
        shifted: &Q,
        twisted: bool,
        sum: &mut Vec<NodeId>,
    ) -> Option<()> {
        let rational = self.a * (u * u + delta) + self.b * u + self.c;
        let radical = rat(2, 1) * self.a * u + self.b;
        let norm = &rational * &rational - delta * &radical * &radical;
        if twisted && norm.is_zero() {
            return None;
        }
        let square = self.q(delta);
        let v = term::sqrt_node(self.graph, square);
        let midpoint = self.q(u);
        let slope = self.q(&(m / rat(2, 1)));
        let rest = self.q(&(shifted / rat(2, 1)));
        let offset = term::div_node(self.graph, rest, v);
        let center = self.q(&rational);
        let scale = self.q(&radical);
        let spread = self.mul(scale, v);
        for plus in [true, false] {
            let combine = |g: &mut Graph, a, b| {
                if plus {
                    g.node(core::ADD, &[a, b])
                } else {
                    term::sub_node(g, a, b)
                }
            };
            let r = combine(self.graph, midpoint, v);
            let weight = combine(self.graph, slope, offset);
            let leading = combine(self.graph, center, spread);
            let positive = if norm.is_positive() {
                rational.is_positive()
            } else {
                plus == radical.is_positive()
            };
            sum.push(self.real(r, weight, twisted, leading, positive)?);
        }
        Some(())
    }

    /// Let ρ=u+iv, s²=D(ρ). Choose real affine M,N with M(ρ)=s and
    /// N(ρ)=is. Then D−M² and D+N² are nonzero multiples of q=(x-u)²+v².
    /// In the dx/y basis the slopes of log((y+M)²/q) and atan(N/y)
    /// have numerators of degree ≤1 over q and residues −s and −is/2
    /// at ρ. Matching the conjugate residues determines them exactly.
    #[allow(
        clippy::too_many_arguments,
        reason = "local coordinates and numerator of one conjugate pole pair"
    )]
    fn conjugate(
        &mut self,
        u: &Q,
        v2: &Q,
        m: &Q,
        shifted: &Q,
        part: &Part,
        twisted: bool,
        sum: &mut Vec<NodeId>,
    ) -> Option<()> {
        let q = term::poly_node(self.graph, self.x, &part.factor);
        let midpoint = self.q(u);
        let x_minus_u = term::sub_node(self.graph, self.x, midpoint);
        let square = self.q(v2);
        let v = term::sqrt_node(self.graph, square);
        let z = term::div_node(self.graph, x_minus_u, v);
        let real = self.q(&(m / rat(2, 1)));
        let rest = self.q(shifted);
        let ratio = term::div_node(self.graph, rest, v);
        if !twisted {
            let log = self.log(q)?;
            let arc = self.atan(z)?;
            sum.push(self.mul(real, log));
            sum.push(self.mul(ratio, arc));
            return Some(());
        }
        let alpha = self.a * (u * u - v2) + self.b * u + self.c;
        let beta = rat(2, 1) * self.a * u + self.b;
        // D(ρ) = α+iβv. A zero value would be a ramified pole.
        let norm = &alpha * &alpha + &beta * &beta * v2;
        if norm.is_zero() {
            return None;
        }
        let norm_node = self.q(&norm);
        let modulus = term::sqrt_node(self.graph, norm_node);
        let two = self.graph.int(2);
        let a = self.q(&alpha);
        let (sr, si) = if beta.is_zero() {
            let zero = self.graph.int(0);
            if alpha.is_positive() {
                (term::sqrt_node(self.graph, a), zero)
            } else {
                let negative = term::neg_node(self.graph, a);
                (zero, term::sqrt_node(self.graph, negative))
            }
        } else {
            // Form the larger component by a sum; recover the other
            // from 2 Re(s) Im(s)=βv, avoiding subtractive cancellation.
            let beta_node = self.q(&beta);
            let imaginary = self.mul(beta_node, v);
            let abs = self.q(&alpha.abs());
            let total = self.add(modulus, abs);
            let half = term::div_node(self.graph, total, two);
            let large = term::sqrt_node(self.graph, half);
            let twice = self.add(large, large);
            let small = term::div_node(self.graph, imaginary, twice);
            if alpha.is_negative() {
                (small, large)
            } else {
                (large, small)
            }
        };
        let direction = self.mul(si, z);
        let first = self.add(sr, direction);
        let direction = self.mul(sr, z);
        let second = term::sub_node(self.graph, direction, si);
        let argument = self.add(self.y, first);
        let squared = self.square(argument);
        let norm_ratio = term::div_node(self.graph, squared, q);
        let log = self.log(norm_ratio)?;
        let tangent = term::div_node(self.graph, second, self.y);
        let arc = self.atan(tangent)?;
        // c = m/2 − i n(u)/(2v); use −Re(c/s) and −2 Im(c/s).
        let imag = term::div_node(self.graph, ratio, two);
        let i_si = self.mul(imag, si);
        let r_sr = self.mul(real, sr);
        let numerator = term::sub_node(self.graph, i_si, r_sr);
        let weight = term::div_node(self.graph, numerator, modulus);
        sum.push(self.mul(weight, log));
        let i_sr = self.mul(imag, sr);
        let r_si = self.mul(real, si);
        let numerator = self.add(i_sr, r_si);
        let twice = self.add(numerator, numerator);
        let weight = term::div_node(self.graph, twice, modulus);
        sum.push(self.mul(weight, arc));
        Some(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rationalization_does_not_expose_a_pole_of_the_other_sheet() {
        let d = [rat(1, 1), rat(0, 1), rat(1, 1)];
        // (y-1)/x² = 1/(y+1) is regular at x=0 on the positive sheet.
        let x2 = [rat(0, 1), rat(0, 1), rat(1, 1)];
        let f = Element::quotient(&[rat(-1, 1)], &[rat(1, 1)], &x2).unwrap();
        assert_eq!(sheet_safe(&f, &d), Some(false));
        // With a fourth-order denominator the second-order cancellation
        // does not suffice, so both sheets really are singular.
        let x4 = field::mul(&x2, &x2);
        let g = Element::quotient(&[rat(-1, 1)], &[rat(1, 1)], &x4).unwrap();
        assert_eq!(sheet_safe(&g, &d), Some(true));
        // The same cancellation at two nonreal roots is harmless here.
        let den = [rat(1, 1), rat(0, 1), rat(1, 1)];
        let radicand = [rat(2, 1), rat(0, 1), rat(1, 1)];
        let h = Element::quotient(&[rat(-1, 1)], &[rat(1, 1)], &den).unwrap();
        assert_eq!(sheet_safe(&h, &radicand), Some(true));
    }
}
