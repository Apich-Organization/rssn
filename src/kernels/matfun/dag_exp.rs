//! Pathwise scaling and squaring for highly nonnormal triangular generators.
//!
//! Ignore self-loops and topologically sort the remaining graph. A path
//! through d edges contributes the product of those entries times a
//! positive exponential divided difference at its d+1 diagonal values.
//! Terrible norm estimates for the product need not affect how accurately
//! we approximate this scalar coefficient.
//!
//! Subtract the smallest diagonal b. The shifted diagonal lies in [0,R].
//! Expand exp(A-bI) as a series. For a fixed path, group monomials by the
//! number k of diagonal holds. After removing the edge product, their
//! coefficient is
//!
//! ```text
//!   h_k(x_0,...,x_d)/(k+d)! = E[(x·U)^k/k!] / d!
//! ```
//!
//! where `h_k` is the complete homogeneous polynomial, x the shifted path
//! diagonal and U uniform on the d-simplex (expand using simplex moments).
//! Normalizing over k gives a Poisson mixture with rates x·U <= R, tilted
//! by exp(x·U). Conditional on K = k+d events, splitting the series into
//! q equal factors assigns counts to the factors as Multinomial(K,1/q),
//! since each composition has weight proportional to `1/prod(count_i!)`.
//! Degree m truncation omits the event that some count exceeds m. With
//! p=m+1 and falling factorial (K)_p, its probability is bounded by
//!
//! ```text
//!   q E[(K)_p] / (p! q^p) <= (d+R)^p / (p! q^m).
//! ```
//!
//! This controls relative truncation *per path*, hence absolute truncation
//! weighted by the sum of absolute path contributions. It cannot remove
//! ill-conditioning due to cancellation between paths. Binary exponents
//! are carried separately to prevent an intermediate path from underflowing
//! before later amplification, or overflowing before diagonal attenuation.

use super::DenseError;
use super::Mat;
use crate::cancellation::checkpoint;
use crate::kernels::par::for_chunks_mut;

/// Kahn order and longest strict path. None means a genuine cycle.
fn order(a: &Mat) -> Result<Option<(Vec<usize>, usize)>, DenseError> {
    let n = a.rows;
    let mut incoming = vec![0_usize; n];
    for i in 0..n {
        checkpoint()?;
        for j in 0..n {
            if i != j && a.at(i, j) != 0.0 {
                if j < i && a.at(j, i) != 0.0 {
                    return Ok(None);
                }
                incoming[j] += 1;
            }
        }
    }
    let mut sequence: Vec<_> = (0..n).filter(|&j| incoming[j] == 0).collect();
    let mut depth = vec![0_usize; n];
    for k in 0..n {
        checkpoint()?;
        let Some(&i) = sequence.get(k) else {
            return Ok(None);
        };
        for j in 0..n {
            if i != j && a.at(i, j) != 0.0 {
                depth[j] = depth[j].max(depth[i] + 1);
                incoming[j] -= 1;
                if incoming[j] == 0 {
                    sequence.push(j);
                }
            }
        }
    }
    Ok(Some((sequence, depth.into_iter().max().unwrap_or(0))))
}

/// Minimize products subject to the path bound <= 2^-56 and a normal
/// exp(b/q). The finite degree search limits cost only, never accuracy.
fn plan(
    depth: usize,
    shift: f64,
    spread: f64,
) -> (i32, i32) {
    let min_s = ((shift.abs() / 512.0).log2().ceil() as i32).max(0);
    let mut best = (0, i32::MAX);
    let log_rate = (depth as f64 + spread).log2();
    let mut log_factorial = 0.0;
    for m in 1..=28 {
        let p = f64::from(m + 1);
        log_factorial += p.log2();
        let s = if spread == 0.0 && depth <= m as usize {
            // The shifted generator is nilpotent of index <= depth+1.
            min_s
        } else {
            let bound = (56.0 + p * log_rate - log_factorial) / f64::from(m);
            min_s.max(bound.ceil() as i32)
        };
        if s + m < best.0 + best.1 {
            best = (m, s);
        }
    }
    best
}

#[derive(Clone, Copy, Default)]
struct Wide {
    mantissa: f64,
    exponent: i64,
}

impl Wide {
    const ONE: Self = Self {
        mantissa: 1.0,
        exponent: 0,
    };

    // Normalize finite inputs to [1,2) in magnitude. The caller only
    // multiplies normalized mantissas and never passes infinities.
    fn new(
        mut value: f64,
        mut exponent: i64,
    ) -> Self {
        if value == 0.0 {
            return Self::default();
        }
        if value.abs() < f64::MIN_POSITIVE {
            value *= 2.0_f64.powi(54);
            exponent -= 54;
        }
        let bits = value.to_bits();
        let power = ((bits >> 52) & 2047) as i64 - 1023;
        let mantissa = f64::from_bits((bits & !(2047 << 52)) | (1023 << 52));
        Self {
            mantissa,
            exponent: exponent.saturating_add(power),
        }
    }

    fn product(
        self,
        y: Self,
    ) -> Self {
        // Only very negative exponents can saturate. No representable
        // matrix size allows enough subsequent edges to recover this loss.
        Self::new(
            self.mantissa * y.mantissa,
            self.exponent.saturating_add(y.exponent),
        )
    }

    fn plus(
        self,
        y: Self,
    ) -> Self {
        if self.mantissa == 0.0 {
            return y;
        }
        if y.mantissa == 0.0 {
            return self;
        }
        let (hi, lo) = if self.exponent >= y.exponent {
            (self, y)
        } else {
            (y, self)
        };
        let gap = hi.exponent.saturating_sub(lo.exponent);
        if gap > 54 {
            return hi;
        }
        let scale = f64::from_bits(((1023 - gap) as u64) << 52);
        Self::new(hi.mantissa + lo.mantissa * scale, hi.exponent)
    }

    fn value(self) -> f64 {
        match self.exponent {
            | ..=-1076 => 0.0,
            | -1075..=-1023 => {
                (self.mantissa * f64::MIN_POSITIVE) * 2.0_f64.powi((self.exponent + 1022) as i32)
            },
            | 1024.. => self.mantissa.signum() * f64::INFINITY,
            | _ => self.mantissa * f64::from_bits(((1023 + self.exponent) as u64) << 52),
        }
    }
}

/// Accumulate one scaled upper row. Keeping k in ascending order makes
/// the result independent of partitioning across worker threads.
fn add_row(
    row: &mut [Wide],
    k: usize,
    factor: Wide,
    src: &[Wide],
) {
    if factor.mantissa != 0.0 {
        let n = row.len();
        for j in k..n {
            let y = src[k * n + j];
            if y.mantissa != 0.0 {
                row[j] = row[j].plus(factor.product(y));
            }
        }
    }
}

// One jump gives the exponential divided difference directly. Factor out
// the larger exponential to avoid cancellation at coalescing endpoints.
// If both endpoints lie below -2048, even multiplication by f64::MAX
// leaves the entire contribution below half a subnormal.
fn one_jump(
    edge: f64,
    x: f64,
    y: f64,
) -> f64 {
    let high = x.max(y);
    if high < -2048.0 {
        return 0.0;
    }
    let gap = high - x.min(y);
    let ratio = if gap == 0.0 {
        1.0
    } else {
        -(-gap).exp_m1() / gap
    };
    let weight = if high < -700.0 {
        let quarter = Wide::new((0.25 * high).exp(), 0);
        let half = quarter.product(quarter);
        half.product(half)
    } else {
        Wide::new(high.exp(), 0)
    };
    Wide::new(edge, 0)
        .product(weight)
        .product(Wide::new(ratio, 0))
        .value()
}

/// Evaluate a nonempty finite square matrix. A cycle delegates to Padé.
pub(super) fn evaluate(a: &Mat) -> Result<Option<Mat>, DenseError> {
    let Some((perm, depth)) = order(a)? else {
        return Ok(None);
    };
    let n = a.rows;
    let diag: Vec<_> = perm.iter().map(|&i| a.at(i, i)).collect();
    let high = diag.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if !high.exp().is_finite() {
        return Err(DenseError::NoConvergence);
    }
    if depth <= 1 {
        let mut out = Mat::zeros(n, n);
        for_chunks_mut(&mut out.data, n, 32, |i, row| {
            let x = a.at(i, i);
            row[i] = x.exp();
            if depth == 1 {
                for j in 0..n {
                    let edge = a.at(i, j);
                    if j != i && edge != 0.0 {
                        row[j] = one_jump(edge, x, a.at(j, j));
                    }
                }
            }
        });
        return Ok(Some(out));
    }
    let shift = diag.iter().copied().fold(f64::INFINITY, f64::min);
    let (degree, squarings) = plan(depth, shift, high - shift);
    let mut r = vec![Wide::default(); n * n];
    let mut tmp = vec![Wide::default(); n * n];
    for i in 0..n {
        r[i * n + i] = Wide::ONE;
    }
    // Horner: P <- I + (A-bI) P / (j q).
    for j in (1..=degree).rev() {
        checkpoint()?;
        let scale = Wide::new(1.0 / f64::from(j), -i64::from(squarings));
        for_chunks_mut(&mut tmp, n, 32, |i, row| {
            row[i..].fill(Wide::default());
            row[i] = Wide::ONE;
            for k in i..n {
                let x = if i == k {
                    diag[i] - shift
                } else {
                    a.at(perm[i], perm[k])
                };
                if x != 0.0 {
                    add_row(row, k, Wide::new(x, 0).product(scale), &r);
                }
            }
        });
        std::mem::swap(&mut r, &mut tmp);
    }
    let weight = Wide::new(Wide::new(shift, -i64::from(squarings)).value().exp(), 0);
    for_chunks_mut(&mut r, n, 32, |i, row| {
        for entry in &mut row[i..] {
            *entry = entry.product(weight);
        }
    });
    for s in (0..=squarings).rev() {
        checkpoint()?;
        // Reseed the diagonal at each scale. Beyond the normal range,
        // retain the wide square, which may feed a later large edge.
        for i in 0..n {
            let x = Wide::new(diag[i], -i64::from(s)).value().exp();
            if x.is_normal() {
                r[i * n + i] = Wide::new(x, 0);
            }
        }
        if s == 0 {
            break;
        }
        for_chunks_mut(&mut tmp, n, 32, |i, row| {
            row[i..].fill(Wide::default());
            for k in i..n {
                add_row(row, k, r[i * n + k], &r);
            }
        });
        std::mem::swap(&mut r, &mut tmp);
    }
    drop(tmp);
    let mut out = Mat::zeros(n, n);
    for i in 0..n {
        out.set(perm[i], perm[i], diag[i].exp());
        for j in i + 1..n {
            out.set(perm[i], perm[j], r[i * n + j].value());
        }
    }
    Ok(Some(out))
}

#[cfg(test)]
mod tests {
    use super::DenseError;
    use super::Mat;
    use super::evaluate;

    fn close(
        got: f64,
        expected: f64,
    ) {
        assert!(
            (got / expected - 1.0).abs() <= 3e-14,
            "{got:e} vs {expected:e}"
        );
    }

    #[test]
    fn permuted_jordan_keeps_extreme_intermediate_powers() -> Result<(), DenseError> {
        // exp(-1000) underflows, and squaring 1e300 overflows. Both
        // off-diagonals of the resulting exponential are representable.
        let mut a = Mat::zeros(3, 3);
        for i in 0..3 {
            a.set(i, i, -1000.0);
        }
        a.set(2, 0, 1e300);
        a.set(0, 1, -1e300);
        let x = evaluate(&a)?.ok_or(DenseError::Shape)?;
        let edge = (-500.0_f64).exp() * 1e300;
        close(x.at(2, 0), edge * (-500.0_f64).exp());
        close(x.at(0, 1), -edge * (-500.0_f64).exp());
        close(x.at(2, 1), -0.5 * edge * edge);
        assert_eq!(x.at(1, 2), 0.0);
        Ok(())
    }

    #[test]
    fn tiny_prefix_feeds_a_large_edge() -> Result<(), DenseError> {
        let mut a = Mat::zeros(4, 4);
        a.set(0, 1, 1e-200);
        a.set(1, 2, 1e-200);
        a.set(2, 3, 1e300);
        let x = evaluate(&a)?.ok_or(DenseError::Shape)?;
        assert_eq!(x.at(0, 2), 0.0);
        close(x.at(0, 3), 1e-100 / 6.0);
        Ok(())
    }

    #[test]
    fn confluent_divided_differences_and_branching() -> Result<(), DenseError> {
        let mut a = Mat::zeros(4, 4);
        a.set(0, 1, 1e150);
        a.set(1, 3, 1e120);
        a.set(0, 2, -1e145);
        a.set(2, 3, 1e125);
        a.set(1, 1, 1.0);
        a.set(2, 2, -2.0);
        let x = evaluate(&a)?.ok_or(DenseError::Shape)?;
        let f = |z: f64| (z.exp_m1() - z) / (z * z);
        close(x.at(0, 3), 1e270 * (f(1.0) - f(-2.0)));
        close(x.at(0, 1), 1e150 * 1.0_f64.exp_m1());
        Ok(())
    }

    #[test]
    fn coalescing_one_jump_with_underflowed_diagonal() -> Result<(), DenseError> {
        let mut a = Mat::zeros(3, 3);
        a.set(0, 0, -1000.0);
        a.set(1, 1, -1000.0);
        a.set(2, 2, -1000.0_f64.next_up());
        a.set(1, 0, f64::MAX);
        a.set(2, 0, -f64::MAX);
        let x = evaluate(&a)?.ok_or(DenseError::Shape)?;
        let d = a.at(2, 2) - a.at(0, 0);
        let exact = f64::MAX * (-500.0_f64).exp() * (-500.0_f64).exp();
        close(x.at(1, 0), exact);
        close(x.at(2, 0), -exact * (1.0 + 0.5 * d));
        Ok(())
    }

    #[test]
    fn extreme_stiffness_and_cycle_detection() -> Result<(), DenseError> {
        let mut a = Mat::zeros(3, 3);
        a.set(1, 1, -f64::MAX);
        a.set(0, 1, f64::MAX);
        a.set(1, 2, 1.0);
        let x = evaluate(&a)?.ok_or(DenseError::Shape)?;
        close(x.at(0, 1), 1.0);
        close(x.at(0, 2), 1.0);
        a.set(2, 0, f64::from_bits(1));
        assert!(evaluate(&a)?.is_none());
        Ok(())
    }
}
