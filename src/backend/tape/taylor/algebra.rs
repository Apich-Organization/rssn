//! Arithmetic in a rectangular multivariate Taylor algebra. Index order
//! is a topological order for divisibility, even across degree decreases.

use super::Intrinsic;
use super::Jet;
use super::TaylorPlan;

// Evaluate c*u*v/d without shrinking the product to zero or
// overflowing before the division. Normal intermediates stay cheap.
fn ratio_product(
    c: f64,
    u: f64,
    v: f64,
    d: f64,
) -> f64 {
    let a = u / d;
    let b = a * c;
    if a.is_normal() && b.is_normal() {
        return b * v;
    }
    if c == 0.0 || u == 0.0 || v == 0.0 {
        return 0.0;
    }
    crate::kernels::numeric_common::scale_product(
        c * u.signum() * v.signum() * d.signum(),
        &[u.abs(), v.abs()],
        &[d.abs()],
    )
    .unwrap_or(f64::NAN)
}

impl TaylorPlan {
    pub(super) fn constant(
        &self,
        x: f64,
    ) -> Jet {
        let mut y = vec![0.0; self.width()];
        y[0] = x;
        y
    }

    // Enumerate all beta <= alpha in mixed radix order. When a digit
    // saturates, its contribution is cleared before incrementing the
    // next one. No table of pairs (exponential even for multilinear jets).
    fn parts(
        &self,
        alpha: usize,
    ) -> impl Iterator<Item = usize> + '_ {
        std::iter::successors(Some(0), move |&i| {
            if i == alpha {
                return None;
            }
            if self.axes.len() == 1 {
                return Some(i + 1);
            }
            let mut j = i;
            for &(stride, radix) in &self.axes {
                let digit = (i / stride) % radix;
                if digit < (alpha / stride) % radix {
                    return Some(j + stride);
                }
                j -= stride * digit;
            }
            None
        })
    }

    fn product_term(
        &self,
        a: &[f64],
        b: &[f64],
        i: usize,
    ) -> f64 {
        self.parts(i).map(|k| a[k] * b[i - k]).sum()
    }

    pub(super) fn mul(
        &self,
        a: &[f64],
        b: &[f64],
    ) -> Jet {
        (0..self.width())
            .map(|i| self.product_term(a, b, i))
            .collect()
    }

    pub(super) fn div(
        &self,
        a: &[f64],
        b: &[f64],
    ) -> Jet {
        let mut q = self.constant(a[0] / b[0]);
        for i in 1..self.width() {
            let tail: f64 = self.parts(i).skip(1).map(|k| b[k] * q[i - k]).sum();
            q[i] = (a[i] - tail) / b[0];
        }
        q
    }

    pub(super) fn reciprocal(
        &self,
        x: &[f64],
    ) -> Jet {
        self.div(&self.constant(1.0), x)
    }

    // E = sum t_j d/dt_j. For y = f(x), E y = f'(x) E x.
    fn chain(
        &self,
        i: usize,
        derivative: &[f64],
        x: &[f64],
    ) -> f64 {
        self.parts(i)
            .skip(1)
            .map(|k| (self.degrees[k] as f64 / self.degrees[i] as f64) * x[k] * derivative[i - k])
            .sum()
    }

    pub(super) fn primitive(
        &self,
        seed: f64,
        derivative: &[f64],
        x: &[f64],
    ) -> Jet {
        let mut y = self.constant(seed);
        for i in 1..self.width() {
            y[i] = self.chain(i, derivative, x);
        }
        y
    }

    pub(super) fn exponential(
        &self,
        seed: f64,
        x: &[f64],
    ) -> Jet {
        let mut y = self.constant(seed);
        for i in 1..self.width() {
            y[i] = self.chain(i, &y, x);
        }
        y
    }

    // x E y = p y E x; also valid for the real cube root at x < 0.
    fn power(
        &self,
        x: &[f64],
        p: f64,
        seed: f64,
    ) -> Jet {
        let mut y = self.constant(seed);
        for i in 1..self.width() {
            y[i] = self
                .parts(i)
                .skip(1)
                .map(|k| {
                    let weight = (p * self.degrees[k] as f64 - self.degrees[i - k] as f64)
                        / self.degrees[i] as f64;
                    ratio_product(weight, x[k], y[i - k], x[0])
                })
                .sum();
        }
        y
    }

    pub(super) fn integer(
        &self,
        x: &[f64],
        n: i64,
    ) -> Jet {
        let mut power = n.unsigned_abs();
        let mut base = if n < 0 {
            self.reciprocal(x)
        } else {
            x.to_vec()
        };
        let mut acc = self.constant(1.0);
        while power != 0 {
            if power & 1 == 1 {
                acc = self.mul(&acc, &base);
            }
            power >>= 1;
            if power != 0 {
                base = self.mul(&base, &base);
            }
        }
        acc
    }

    fn circular(
        &self,
        x: &[f64],
        hyperbolic: bool,
    ) -> (Jet, Jet) {
        let (a, b) = if hyperbolic {
            (x[0].sinh(), x[0].cosh())
        } else {
            x[0].sin_cos()
        };
        let mut s = self.constant(a);
        let mut c = self.constant(b);
        for i in 1..self.width() {
            s[i] = self.chain(i, &c, x);
            c[i] = self.chain(i, &s, x) * if hyperbolic { 1.0 } else { -1.0 };
        }
        (s, c)
    }

    fn tangent(
        &self,
        x: &[f64],
        hyperbolic: bool,
    ) -> (Jet, Jet) {
        let mut y = self.constant(if hyperbolic {
            x[0].tanh()
        } else {
            x[0].tan()
        });
        let mut dy = self.constant(if hyperbolic {
            // 1 - tanh(x)^2 loses all digits in the saturated tails.
            let r = (-2.0 * x[0].abs()).exp();
            4.0 * r / ((1.0 + r) * (1.0 + r))
        } else {
            1.0 + y[0] * y[0]
        });
        let sign = if hyperbolic { -1.0 } else { 1.0 };
        for i in 1..self.width() {
            y[i] = self.chain(i, &dy, x);
            dy[i] = sign * self.product_term(&y, &y, i);
        }
        (y, dy)
    }

    fn inverse_slope(
        &self,
        f: Intrinsic,
        x: &[f64],
    ) -> Jet {
        let a = x[0];
        let scale = a.abs().max(1.0);
        let u = scaled(x.to_vec(), 1.0 / scale);
        let mut d = self.mul(&u, &u);
        let h = 1.0 / scale;
        match f {
            | Intrinsic::Atan | Intrinsic::Asinh => d[0] += h * h,
            | Intrinsic::Acosh => d[0] = ((a - 1.0) / scale) * ((a + 1.0) / scale),
            | _ => {
                d = scaled(d, -1.0);
                d[0] = (1.0 - a) * (1.0 + a);
            },
        }
        if matches!(f, Intrinsic::Atan | Intrinsic::Atanh) {
            scaled(self.reciprocal(&d), h * h)
        } else {
            let factor = if matches!(f, Intrinsic::Acos) {
                -h
            } else {
                h
            };
            scaled(self.power(&d, -0.5, 1.0 / d[0].sqrt()), factor)
        }
    }

    pub(super) fn unary(
        &self,
        f: Intrinsic,
        x: &[f64],
    ) -> Option<(Jet, Jet)> {
        let a = x[0];
        let seed = f.apply(a);
        Some(match f {
            | Intrinsic::Exp => {
                let y = self.exponential(seed, x);
                (y.clone(), y)
            },
            | Intrinsic::Ln if a > 0.0 => {
                let dy = self.reciprocal(x);
                (self.primitive(seed, &dy, x), dy)
            },
            | Intrinsic::Sin | Intrinsic::Sinh => self.circular(x, matches!(f, Intrinsic::Sinh)),
            | Intrinsic::Cos => {
                let (s, c) = self.circular(x, false);
                (c, scaled(s, -1.0))
            },
            | Intrinsic::Cosh => {
                let (s, c) = self.circular(x, true);
                (c, s)
            },
            | Intrinsic::Tan | Intrinsic::Tanh => self.tangent(x, matches!(f, Intrinsic::Tanh)),
            | Intrinsic::Atan
            | Intrinsic::Asinh
            | Intrinsic::Atanh
            | Intrinsic::Acosh
            | Intrinsic::Asin
            | Intrinsic::Acos => {
                if !seed.is_finite()
                    || (a.abs() >= 1.0
                        && matches!(f, Intrinsic::Asin | Intrinsic::Acos | Intrinsic::Atanh))
                    || (a <= 1.0 && matches!(f, Intrinsic::Acosh))
                {
                    return None;
                }
                let dy = self.inverse_slope(f, x);
                (self.primitive(seed, &dy, x), dy)
            },
            | Intrinsic::Sqrt | Intrinsic::Cbrt if a != 0.0 && seed.is_finite() => {
                let p = if matches!(f, Intrinsic::Sqrt) {
                    0.5
                } else {
                    1.0 / 3.0
                };
                let y = self.power(x, p, seed);
                let dy = self.power(x, p - 1.0, p * (seed / a));
                (y, dy)
            },
            | Intrinsic::Abs if a != 0.0 => {
                (scaled(x.to_vec(), a.signum()), self.constant(a.signum()))
            },
            | Intrinsic::Floor | Intrinsic::Ceil if a.fract() != 0.0 => {
                (self.constant(seed), self.constant(0.0))
            },
            | Intrinsic::Ln
            | Intrinsic::Sqrt
            | Intrinsic::Cbrt
            | Intrinsic::Abs
            | Intrinsic::Floor
            | Intrinsic::Ceil => return None,
        })
    }
}

pub(super) fn scaled(
    mut x: Jet,
    factor: f64,
) -> Jet {
    for value in &mut x {
        *value *= factor;
    }
    x
}

pub(super) fn add_to(
    x: &mut [f64],
    y: &[f64],
    sign: f64,
) {
    for (a, b) in x.iter_mut().zip(y) {
        *a += sign * b;
    }
}
