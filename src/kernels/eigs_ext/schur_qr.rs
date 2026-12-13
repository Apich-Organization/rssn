//! Implicit complex QR with a rank-one trailing-window deflation test.
//!
//! The Hessenberg iterate stays in the original coordinates except for
//! unitary similarities. In particular no non-unitary balancing must leak
//! into the Schur vectors used by Krylov-Schur.

#![allow(
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    reason = "The square shape is checked at entry and every rotation operates on adjacent indices inside the active interval"
)]

use super::C;
use super::Schur;
use super::givens;
use super::rot_cols;
use super::rot_rows;
use super::swap_schur;
use crate::cancellation;
use crate::kernels::par;

const WINDOW: usize = 16;
const ZERO: C = C::new(0.0, 0.0);
const ONE: C = C::new(1.0, 0.0);

fn identity(n: usize) -> Vec<Vec<C>> {
    let mut q = vec![vec![ZERO; n]; n];
    for (i, row) in q.iter_mut().enumerate() {
        row[i] = ONE;
    }
    q
}

fn finite(a: &[Vec<C>]) -> bool {
    a.iter()
        .flatten()
        .all(|z| z.re.is_finite() && z.im.is_finite())
}

#[allow(
    clippy::single_call_fn,
    reason = "The public Schur entry delegates to this private implementation"
)]
pub(super) fn reduce(a: &[Vec<C>]) -> Option<Schur> {
    let n = a.len();
    cancellation::checkpoint().ok()?;
    if a.iter().any(|row| row.len() != n) || !finite(a) {
        return None;
    }
    let mut h = a.to_vec();
    let mut q = identity(n);
    if h.iter()
        .enumerate()
        .all(|(i, row)| row[..i].iter().all(|z| *z == ZERO))
    {
        return Some((h, q));
    }
    // Leave room for dot products and rotations. Exact binary scalings
    // preserve a wide dynamic range, unlike scaling every input to norm 1.
    let peak = a
        .iter()
        .flatten()
        .fold(0.0_f64, |x, z| x.max(z.re.abs()).max(z.im.abs()));
    let limit = f64::MAX / (64.0 * (n as f64).powi(2));
    let mut scale = 1.0;
    while peak * scale > limit {
        scale *= 0.5;
    }
    if peak < f64::MIN_POSITIVE.sqrt() {
        scale = f64::from_bits((1023 + 512) << 52);
    }
    if scale.to_bits() != 1.0_f64.to_bits() {
        for z in h.iter_mut().flatten() {
            let scaled = *z * scale;
            if scaled / scale != *z {
                return None;
            }
            *z = scaled;
        }
    }
    hessenberg(&mut h, &mut q)?;
    iterate(&mut h, &mut q)?;
    if scale.to_bits() != 1.0_f64.to_bits() {
        for z in h.iter_mut().flatten() {
            *z /= scale;
        }
    }
    (finite(&h) && finite(&q)).then_some((h, q))
}

pub(super) fn phase(z: C) -> C {
    let scale = z.re.abs().max(z.im.abs());
    if scale == 0.0 {
        return ONE;
    }
    let x = z / scale;
    x / x.norm()
}

// Every column and row update has a fixed order independent of the worker
// count. Skip columns already in Hessenberg form, common in Arnoldi.
fn hessenberg(
    h: &mut [Vec<C>],
    q: &mut [Vec<C>],
) -> Option<()> {
    let n = h.len();
    let mut v = Vec::with_capacity(n);
    let mut projection = vec![ZERO; n];
    for k in 0..n.saturating_sub(2) {
        cancellation::checkpoint().ok()?;
        let p = k + 1;
        if h[p + 1..].iter().all(|row| row[k] == ZERO) {
            continue;
        }
        let peak = h[p..].iter().fold(0.0_f64, |s, row| {
            s.max(row[k].re.abs()).max(row[k].im.abs())
        });
        v.clear();
        v.extend(h[p..].iter().map(|row| row[k] / peak));
        let norm = v.iter().map(C::norm_sqr).sum::<f64>().sqrt();
        let direction = phase(v[0]);
        v[0] += direction * norm;
        let length = v.iter().map(C::norm_sqr).sum::<f64>().sqrt();
        for z in &mut v {
            *z /= length;
        }
        // H <- (I - 2 v v^H) H. Accumulate v^H H in row-major order.
        projection[p..].fill(ZERO);
        for (row, z) in h[p..].iter().zip(&v) {
            for (dst, x) in projection[p..].iter_mut().zip(&row[p..]) {
                *dst += z.conj() * x;
            }
        }
        for (row, z) in h[p..].iter_mut().zip(&v) {
            row[k] = ZERO;
            for (x, dot) in row[p..].iter_mut().zip(&projection[p..]) {
                *x -= 2.0 * z * dot;
            }
        }
        h[p][k] = -direction * (norm * peak);
        // H <- H P and Q <- Q P, with P Hermitian.
        let right = |_: usize, row: &mut Vec<C>| {
            let dot: C = row[p..].iter().zip(&v).map(|(x, z)| x * z).sum();
            for (x, z) in row[p..].iter_mut().zip(&v) {
                *x -= 2.0 * dot * z.conj();
            }
        };
        let grain = row_grain(v.len());
        par::for_each_mut(h, grain, right);
        par::for_each_mut(q, grain, right);
    }
    Some(())
}

fn row_grain(width: usize) -> usize {
    crate::execution::host_environment()
        .parallel_min_work()
        .div_ceil(width.max(1))
        .max(2)
}

// Ahues-Tisseur's second test prevents dropping a tiny subdiagonal when
// the opposite off-diagonal amplifies it in the local characteristic polynomial.
#[allow(
    clippy::single_call_fn,
    reason = "The deflation criterion is independent of the QR sweep"
)]
fn negligible(
    h: &[Vec<C>],
    i: usize,
) -> bool {
    let sub = h[i][i - 1].norm();
    if sub == 0.0 {
        return true;
    }
    let a = h[i - 1][i - 1];
    let d = h[i][i];
    if sub > f64::EPSILON * (a.norm() + d.norm()) {
        return false;
    }
    let sup = h[i - 1][i].norm();
    let gap = (a - d).norm();
    let (ab, ba) = (sub.max(sup), sub.min(sup));
    let (aa, bb) = (d.norm().max(gap), d.norm().min(gap));
    let scale = aa.max(ab);
    ba * (ab / scale) <= (f64::EPSILON * bb) * (aa / scale)
}

// With delta=(a-d)/2 the nearer root is d-bc/(delta +/- sqrt(delta²+bc)).
// Factor bc through sqrt(|b|) sqrt(|c|) so that highly unbalanced entries
// can have a meaningful product even outside the range of direct squaring.
#[allow(
    clippy::single_call_fn,
    reason = "Keep the scaled quadratic solve separate from the bulge chase"
)]
fn shift(
    h: &[Vec<C>],
    hi: usize,
    since_split: usize,
) -> C {
    let (a, b) = (h[hi - 1][hi - 1], h[hi - 1][hi]);
    let (c, d) = (h[hi][hi - 1], h[hi][hi]);
    if since_split.is_multiple_of(10) {
        return d + C::new(c.norm(), 0.0);
    }
    let delta = (a - d) * 0.5;
    let radius = b.norm().sqrt() * c.norm().sqrt();
    if radius == 0.0 {
        return d;
    }
    let scale = delta.norm().max(radius);
    let x = delta / scale;
    let y = phase(b) * phase(c) * (radius / scale);
    let disc = (x * x + y * (radius / scale)).sqrt();
    let plus = x + disc;
    let minus = x - disc;
    let denominator = if plus.norm_sqr() >= minus.norm_sqr() {
        plus
    } else {
        minus
    };
    d - (y / denominator) * radius
}

#[allow(
    clippy::single_call_fn,
    reason = "One implicit QR similarity with batched updates outside the active block"
)]
fn sweep(
    h: &mut [Vec<C>],
    q: &mut [Vec<C>],
    lo: usize,
    hi: usize,
    mu: C,
    rotations: &mut Vec<(f64, C)>,
) {
    rotations.clear();
    for k in lo..hi {
        let (c, s) = if k == lo {
            givens(h[lo][lo] - mu, h[lo + 1][lo])
        } else {
            givens(h[k][k - 1], h[k + 1][k - 1])
        };
        // Include all trailing columns, even already converged ones.
        rot_rows(h, k, c, s, if k == lo { k } else { k - 1 });
        if k != lo {
            h[k + 1][k - 1] = ZERO;
        }
        // G H G^H creates at most the next bulge at (k+2,k).
        rot_cols(&mut h[lo..=hi], k, c, s, k + 3 - lo);
        rotations.push((c, s));
    }
    // Rows above the split and Q are outside the bulge dependencies.
    // Apply the very same product G_0^H ... G_last^H to each such row.
    let right = |_: usize, row: &mut Vec<C>| {
        for (k, &(c, s)) in (lo..hi).zip(rotations.iter()) {
            let (x, y) = (row[k], row[k + 1]);
            row[k] = x * c + y * s.conj();
            row[k + 1] = -x * s + y * c;
        }
    };
    let grain = row_grain(hi - lo);
    par::for_each_mut(&mut h[..lo], grain, right);
    par::for_each_mut(q, grain, right);
}

fn iterate(
    h: &mut [Vec<C>],
    q: &mut [Vec<C>],
) -> Option<()> {
    let n = h.len();
    let mut hi = n.saturating_sub(1);
    let mut rotations = Vec::with_capacity(n);
    let mut remaining = 100 * n.max(10);
    let mut since_split = 0usize;
    while hi > 0 {
        cancellation::checkpoint().ok()?;
        let mut lo = hi;
        while lo > 0 {
            if negligible(h, lo) {
                h[lo][lo - 1] = ZERO;
                break;
            }
            lo -= 1;
        }
        if lo == hi {
            hi -= 1;
            since_split = 0;
            continue;
        }
        // An auxiliary WINDOW-sized Schur solve cannot recurse here.
        if hi + 1 - lo >= 2 * WINDOW && since_split % 5 == 4 {
            let removed = early_deflation(h, q, hi)?;
            if removed != 0 {
                hi -= removed;
                since_split = 0;
                continue;
            }
        }
        remaining = remaining.checked_sub(1)?;
        since_split += 1;
        let mu = shift(h, hi, since_split);
        if !mu.re.is_finite() || !mu.im.is_finite() {
            return None;
        }
        sweep(h, q, lo, hi, mu, &mut rotations);
    }
    Some(())
}

// For W=U T U^H the only incoming coupling from the lower-left strip
// becomes spike * U^H e_1. Deflate isolated components and compress the
// rest back to one entry before committing the window similarity.
#[allow(
    clippy::single_call_fn,
    reason = "The trailing-window Schur reduction is independent of the main bulge chase"
)]
fn early_deflation(
    h: &mut [Vec<C>],
    q: &mut [Vec<C>],
    hi: usize,
) -> Option<usize> {
    let end = hi + 1;
    let start = end - WINDOW;
    let spike = h[start][start - 1];
    let mut t: Vec<Vec<C>> = h[start..end]
        .iter()
        .map(|row| row[start..end].to_vec())
        .collect();
    let mut u = identity(WINDOW);
    if iterate(&mut t, &mut u).is_none() || !finite(&t) || !finite(&u) {
        // The global iterate has not been touched. A difficult local solve
        // does not imply failure of the full QR iteration.
        cancellation::checkpoint().ok()?;
        return Some(0);
    }
    let coupling = h[..start]
        .iter()
        .map(|row| row[start..end].iter().map(|z| z.norm()).sum::<f64>())
        .fold(0.0_f64, f64::max);
    let mut active = WINDOW;
    let mut kept = 0;
    while kept < active {
        let j = active - 1;
        let size = t[j][j].norm();
        let leak = spike.norm() * u[0][j].norm();
        let guard = t[..j]
            .iter()
            .fold(coupling.max(size), |s, row| s.max(row[j].norm()));
        if leak == 0.0 || (guard > 0.0 && leak <= f64::EPSILON * size * (size / guard)) {
            active -= 1;
        } else {
            // Moving a surviving eigenvalue to the front exposes another
            // candidate. Later swaps never touch a deflated column of U.
            for k in (kept..j).rev() {
                swap_schur(&mut t, &mut u, k);
            }
            kept += 1;
        }
    }
    if active == WINDOW {
        return Some(0);
    }
    for k in (0..active.saturating_sub(1)).rev() {
        let (c, s) = givens(u[0][k].conj(), u[0][k + 1].conj());
        rot_rows(&mut t, k, c, s, 0);
        rot_cols(&mut t, k, c, s, WINDOW);
        rot_cols(&mut u, k, c, s, WINDOW);
    }
    // Subsequent reflectors fix e_1 and act only within the active prefix
    // because the trailing rows have exact zeros below their diagonal.
    hessenberg(&mut t, &mut u)?;
    cancellation::checkpoint().ok()?;
    let right = |_: usize, row: &mut Vec<C>| {
        let mut result = [ZERO; WINDOW];
        for (x, basis_row) in row[start..end].iter().zip(&u) {
            for (y, z) in result.iter_mut().zip(basis_row) {
                *y += x * z;
            }
        }
        row[start..end].copy_from_slice(&result);
    };
    let grain = row_grain(WINDOW * WINDOW);
    par::for_each_mut(&mut h[..start], grain, right);
    par::for_each_mut(q, grain, right);
    // U^H H[window, end..n] must include previously converged columns.
    for j in end..h.len() {
        let mut result = [ZERO; WINDOW];
        for (row, basis_row) in h[start..end].iter().zip(&u) {
            for (y, z) in result.iter_mut().zip(basis_row) {
                *y += z.conj() * row[j];
            }
        }
        for (row, value) in h[start..end].iter_mut().zip(result) {
            row[j] = value;
        }
    }
    for (row, reduced) in h[start..end].iter_mut().zip(t) {
        row[start - 1] = ZERO;
        row[start..end].copy_from_slice(&reduced);
    }
    if active != 0 {
        h[start][start - 1] = spike * u[0][0].conj();
    }
    Some(WINDOW - active)
}
