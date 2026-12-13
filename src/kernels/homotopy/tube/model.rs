//! Interval Taylor models on the real parameter u in [-1,1].

use std::f64::consts::PI;
use std::ops::Add;
use std::ops::Mul;
use std::ops::Sub;

use super::Cball;
use super::Cx;
use super::Problem;
use crate::backend::tape::Interval;
use crate::backend::tape::Scalar;

const UNIT: Cball = Cball::rectangle((-1.0, 1.0), (0.0, 0.0));
const SQUARE: Cball = Cball::rectangle((0.0, 1.0), (0.0, 0.0));

/// (x+y)/2, componentwise. Sum before scaling near cancellation. When
/// that sum overflows, scale each operand first; the extra rounding also
/// encloses the case in which a half falls below the subnormal range.
fn half_sum(
    x: Cball,
    y: Cball,
) -> Cball {
    let mean = |a: Interval, b: Interval| {
        let half = Interval::point(0.5);
        let sum = a.add(b);
        if sum.lo.is_finite() && sum.hi.is_finite() {
            sum.mul(half)
        } else {
            a.mul(half).add(b.mul(half))
        }
    };
    Cball {
        re: mean(x.re, y.re),
        im: mean(x.im, y.im),
    }
}

/// Exact root of unity enclosed without trusting libm trigonometry.
/// Work within pi/4 of the nearest quadrant, then restore its rotation.
fn unity(
    k: u32,
    d: u32,
) -> Cball {
    // Degrees are bounded by MAX_START_PATHS (100000).
    let quadrant = (4 * k + d / 2) / d;
    let rotate = |c: Interval, s: Interval| {
        let (re, im) = match quadrant % 4 {
            | 0 => (c, s),
            | 1 => (s.neg(), c),
            | 2 => (c.neg(), s.neg()),
            | _ => (s, c.neg()),
        };
        Cball { re, im }
    };
    // These roots are exactly representable. Artificial Taylor widths
    // can otherwise hide a small but nonzero patch value.
    if 4 * k == quadrant * d {
        return rotate(Interval::point(1.0), Interval::point(0.0));
    }
    let delta = f64::from(4 * k) - f64::from(quadrant * d);
    let angle = Interval {
        lo: PI.next_down(),
        hi: PI.next_up(),
    }
    .mul(Interval::point(delta))
    .div(Interval::point(2.0 * f64::from(d)));
    let zz = angle.mul(angle).neg();
    let mut cosine = Interval::point(1.0);
    let mut sine = angle;
    let mut even = cosine;
    let mut odd = sine;
    for m in 1..=10 {
        let j = f64::from(2 * m);
        even = even.mul(zz).div(Interval::point(j * (j - 1.0)));
        odd = odd.mul(zz).div(Interval::point(j * (j + 1.0)));
        cosine = cosine.add(even);
        sine = sine.add(odd);
    }
    // Degree 21 Taylor polynomials, with |angle| < 1 and 1/22! < 1e-21.
    let remainder = Interval {
        lo: -1e-21,
        hi: 1e-21,
    };
    rotate(cosine.add(remainder), sine.add(remainder))
}

pub(super) fn initial_box(
    pb: &Problem<Cx>,
    mut index: usize,
) -> Option<Vec<Cball>> {
    let mut x = Vec::with_capacity(pb.n + 1);
    x.push(Cball::one());
    for &d in &pb.deg {
        let digit = index % d as usize;
        index /= d as usize;
        x.push(unity(u32::try_from(digit).ok()?, d));
    }
    if index != 0 || x.len() != pb.patch.len() {
        return None;
    }
    let scale = x
        .iter()
        .zip(&pb.patch)
        .fold(Cball::zero(), |sum, (&z, &a)| sum + z * Cball::of(a));
    if !scale.is_finite() || scale.contains(Cx::ZERO) {
        return None;
    }
    x.into_iter()
        .map(|z| z.div(&scale).filter(Cball::is_finite))
        .collect()
}

/// a + b u + c u² + u³ R(u), with R([-1,1]) contained in r.
#[derive(Clone, Copy)]
pub(super) struct Jet {
    a: Cball,
    b: Cball,
    c: Cball,
    r: Cball,
}

impl Jet {
    const fn constant(a: Cball) -> Self {
        Self {
            a,
            b: Cball::zero(),
            c: Cball::zero(),
            r: Cball::zero(),
        }
    }

    pub(super) fn interpolate(
        left: Cx,
        middle: Cx,
        right: Cx,
    ) -> Self {
        let l = Cball::of(left);
        let m = Cball::of(middle);
        let h = Cball::of(right);
        Self {
            a: m,
            b: half_sum(h, -l),
            c: half_sum(h, l) - m,
            r: Cball::zero(),
        }
    }

    pub(super) fn time(
        left: Cball,
        right: Cball,
    ) -> Self {
        Self {
            a: half_sum(right, left),
            b: half_sum(right, -left),
            ..Self::constant(Cball::zero())
        }
    }

    fn polynomial(self) -> Cball {
        self.a + UNIT * self.b + SQUARE * self.c
    }

    pub(super) fn range(self) -> Cball {
        self.polynomial() + UNIT * self.r
    }

    fn pow(
        self,
        mut exp: u32,
    ) -> Self {
        let mut power = self;
        let mut result = Self::constant(Cball::one());
        while exp > 0 {
            if exp & 1 != 0 {
                result = result * power;
            }
            exp >>= 1;
            if exp > 0 {
                power = power * power;
            }
        }
        result
    }
}

impl Add for Jet {
    type Output = Self;

    fn add(
        self,
        rhs: Self,
    ) -> Self {
        Self {
            a: self.a + rhs.a,
            b: self.b + rhs.b,
            c: self.c + rhs.c,
            r: self.r + rhs.r,
        }
    }
}
impl Sub for Jet {
    type Output = Self;

    fn sub(
        self,
        rhs: Self,
    ) -> Self {
        Self {
            a: self.a - rhs.a,
            b: self.b - rhs.b,
            c: self.c - rhs.c,
            r: self.r - rhs.r,
        }
    }
}
#[allow(
    clippy::suspicious_arithmetic_impl,
    clippy::suspicious_operation_groupings,
    reason = "The coefficient of a product is the convolution of the factors."
)]
impl Mul for Jet {
    type Output = Self;

    fn mul(
        self,
        rhs: Self,
    ) -> Self {
        Self {
            a: self.a * rhs.a,
            b: self.a * rhs.b + self.b * rhs.a,
            c: self.a * rhs.c + self.b * rhs.b + self.c * rhs.a,
            // (P+u³R)(Q+u³S): RS enters exactly once via R * rhs.
            r: self.b * rhs.c
                + self.c * rhs.b
                + UNIT * self.c * rhs.c
                + self.r * rhs.range()
                + self.polynomial() * rhs.r,
        }
    }
}

/// Preserve correlations until *after* applying the preconditioner.
pub(super) fn defect(
    pb: &Problem<Cx>,
    x: &[Jet],
    t: Jet,
    y: &[Vec<Cx>],
) -> Vec<Cball> {
    let constant = |z| Jet::constant(Cball::of(z));
    let zero = Jet::constant(Cball::zero());
    let one = Jet::constant(Cball::one());
    let gamma = constant(pb.gamma) * (one - t);
    let mut h = Vec::with_capacity(x.len());
    for (i, eq) in pb.homog.iter().enumerate() {
        let mut value = zero;
        for term in eq {
            let mut monomial = Jet::constant(Cball::point(term.coef, 0.0));
            for (&z, &e) in x.iter().zip(&term.exps) {
                if e > 0 {
                    monomial = monomial * z.pow(e);
                }
            }
            value = value + monomial;
        }
        let g = x[i + 1].pow(pb.deg[i]) - x[0].pow(pb.deg[i]);
        h.push(gamma * g + t * value);
    }
    h.push(
        pb.patch
            .iter()
            .zip(x)
            .fold(zero - one, |sum, (&a, &z)| sum + constant(a) * z),
    );
    y.iter()
        .map(|row| {
            row.iter()
                .zip(&h)
                .fold(zero, |sum, (&v, &f)| sum + constant(v) * f)
                .range()
        })
        .collect()
}
