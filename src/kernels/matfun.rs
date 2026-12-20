//! # Matrix functions
//!
//! Exponentials, square roots, logarithms, powers, and exponential integrators.
//!
//! * [`expm`]: matrix exponential by a path expansion for permuted triangular
//!   matrices with large entries, otherwise scaling and squaring with diagonal
//!   Pade approximants of degree 3, 5, 7, 9 or 13 chosen from the 1-norm
//!   (Higham 2005 / Al-Mohy and Higham 2009 thresholds);
//! * [`sqrtm`]: principal square root by the Denman-Beavers iteration with
//!   determinantal scaling;
//! * [`logm`]: principal logarithm by inverse scaling and squaring with a
//!   Gauss-Legendre (Pade) partial-fraction evaluation of `log(I + X)`;
//! * [`powm_psd`]: real powers of a symmetric positive semidefinite matrix;
//! * [`stieltjes`]: shifted powers and logarithms of matrix-free symmetric
//!   operators, sharing a projection across a batch of actions or forms;
//! * [`phi_matrices`]: the exponential-integrator functions
//!   `phi_k(A)` (`phi_0 = exp`, `phi_{k+1}(z) = (phi_k(z) - 1/k!) / z`)
//!   by shared matrix powers and normalized doubling identities;
//! * [`expm_multiply`]: the action `exp(t A) v` for a sparse [`Csr`]
//!   matrix by scaled truncated Taylor series, never forming `exp(t A)`;
//!   [`expm_krylov`] does the same for a matrix-free operator with an
//!   Arnoldi/Krylov projection and adaptive sub-stepping;
//! * [`phi_krylov`]: arbitrary linear combinations of exponential-integrator
//!   actions, with a matrix-free nilpotent extension and an optional
//!   logarithmic norm bound for propagation of the projection error.
//!
//! The general real `sqrtm` and `logm` algorithms require a spectrum off
//! the closed negative real axis. The symmetric path also admits singular
//! positive semidefinite matrices for `sqrtm` and positive powers.

use crate::kernels::dense::DenseError;
use crate::kernels::dense::Mat;
use crate::kernels::dense::{
    self,
};
use crate::kernels::krylov::Csr;

mod action;
mod dag_exp;
pub mod stieltjes;
pub use action::PhiAction;
pub use action::phi_krylov;

fn mm(
    a: &Mat,
    b: &Mat,
) -> Result<Mat, DenseError> {
    a.matmul(b)
}

fn lin(
    a: &Mat,
    ca: f64,
    b: &Mat,
    cb: f64,
) -> Mat {
    let mut r = a.clone();
    for (x, y) in r.data.iter_mut().zip(&b.data) {
        *x = ca * *x + cb * y;
    }
    r
}

/// Matrix 1-norm (maximum absolute column sum).
#[must_use]
pub fn norm1(a: &Mat) -> f64 {
    if a.rows == 0 || a.cols == 0 {
        return 0.0;
    }
    let mut col_sums = super::reuse::f64_scratch(a.cols);
    col_sums.resize(a.cols, 0.0);
    for row in a.data.chunks_exact(a.cols) {
        for (sum, &val) in col_sums.iter_mut().zip(row) {
            *sum += val.abs();
        }
    }
    col_sums.iter().copied().fold(0.0, f64::max)
}

fn axpy_mat(
    dst: &mut Mat,
    alpha: f64,
    src: &Mat,
) {
    super::simd::axpy_f64(alpha, &src.data, &mut dst.data);
}

fn add_diag_in_place(
    dst: &mut Mat,
    c: f64,
) {
    for i in 0..dst.rows {
        let idx = i * dst.cols + i;
        dst.data[idx] += c;
    }
}

const PADE3: [f64; 4] = [120.0, 60.0, 12.0, 1.0];
const PADE5: [f64; 6] = [30240.0, 15120.0, 3360.0, 420.0, 30.0, 1.0];
const PADE7: [f64; 8] = [
    17297280.0, 8648640.0, 1995840.0, 277200.0, 25200.0, 1512.0, 56.0, 1.0,
];
const PADE9: [f64; 10] = [
    17643225600.0,
    8821612800.0,
    2075673600.0,
    302702400.0,
    30270240.0,
    2162160.0,
    110880.0,
    3960.0,
    90.0,
    1.0,
];
const PADE13: [f64; 14] = [
    64764752532480000.0,
    32382376266240000.0,
    7771770303897600.0,
    1187353796428800.0,
    129060195264000.0,
    10559470521600.0,
    670442572800.0,
    33522128640.0,
    1323241920.0,
    40840800.0,
    960960.0,
    16380.0,
    182.0,
    1.0,
];
const THETA: [f64; 5] = [
    1.495585217958292e-2,
    2.539398330063230e-1,
    9.504178996162932e-1,
    2.097847961257068,
    5.371920351148152,
];

/// Matrix exponential `exp(A)` of a square matrix.
///
/// # Errors
/// [`DenseError::Shape`] for non-square input or malformed storage,
/// [`DenseError::NonFinite`] for non-finite entries, [`DenseError::Singular`]
/// for a singular Pade denominator, [`DenseError::NoConvergence`] for overflow
/// and [`DenseError::Cancelled`] when interrupted.
pub fn expm(a: &Mat) -> Result<Mat, DenseError> {
    let r = expm_inner(a)?;
    if r.is_finite() {
        Ok(r)
    } else {
        // exp(A) overflows (or loses all digits): an error, not Inf/NaN entries
        Err(DenseError::NoConvergence)
    }
}

fn expm_inner(a: &Mat) -> Result<Mat, DenseError> {
    if a.rows != a.cols || a.rows.checked_mul(a.cols) != Some(a.data.len()) {
        return Err(DenseError::Shape);
    }
    if !a.is_finite() {
        return Err(DenseError::NonFinite);
    }
    crate::cancellation::checkpoint()?;
    let n = a.rows;
    if n == 0 {
        return Ok(Mat::zeros(0, 0));
    }
    let nrm = norm1(a);
    // Eight or more doublings can amplify even one ulp in the seed
    // diagonal by hundreds. Detect DAGs before rejecting an overflowing
    // column sum, which need not imply overflow of any exponential entry.
    if nrm > THETA[4] * 128.0
        && let Some(result) = dag_exp::evaluate(a)?
    {
        return Ok(result);
    }
    if !nrm.is_finite() {
        return Err(DenseError::NoConvergence);
    }
    let id = Mat::identity(n);
    let pade_low = |a: &Mat, c: &[f64]| -> Result<(Mat, Mat), DenseError> {
        // U = A * (sum odd), V = sum even
        let a2 = mm(a, a)?;
        let deg = c.len() - 1;
        let mut powers: Vec<Mat> = vec![id.clone(), a2.clone()];
        for k in 2..=deg / 2 {
            let nx = mm(&powers[k - 1], &a2)?;
            powers.push(nx);
        }
        let mut u_in = Mat::zeros(n, n);
        let mut v = Mat::zeros(n, n);
        for k in 0..=deg / 2 {
            if 2 * k < deg {
                axpy_mat(&mut u_in, c[2 * k + 1], &powers[k]);
            }
            axpy_mat(&mut v, c[2 * k], &powers[k]);
        }
        Ok((mm(a, &u_in)?, v))
    };
    let degrees = [3usize, 5, 7, 9];
    let coefs: [&[f64]; 4] = [&PADE3, &PADE5, &PADE7, &PADE9];
    for (idx, &d) in degrees.iter().enumerate() {
        let _ = d;
        if nrm <= THETA[idx] {
            let (u, v) = pade_low(a, coefs[idx])?;
            return pade_solve(&u, &v);
        }
    }
    // degree 13 with scaling and squaring
    let s = if nrm > THETA[4] {
        (nrm / THETA[4]).log2().ceil().max(0.0) as i32
    } else {
        0
    };
    let mut a_s = a.clone();
    super::simd::scale_f64(1.0 / 2f64.powi(s), &mut a_s.data);
    let a2 = mm(&a_s, &a_s)?;
    let a4 = mm(&a2, &a2)?;
    let a6 = mm(&a4, &a2)?;
    let b = &PADE13;
    // U = A [ A6 (b13 A6 + b11 A4 + b9 A2) + b7 A6 + b5 A4 + b3 A2 + b1 I ]
    let mut t1 = lin(&a6, b[13], &a4, b[11]);
    axpy_mat(&mut t1, b[9], &a2);
    let mut inner = mm(&a6, &t1)?;
    axpy_mat(&mut inner, b[7], &a6);
    axpy_mat(&mut inner, b[5], &a4);
    axpy_mat(&mut inner, b[3], &a2);
    add_diag_in_place(&mut inner, b[1]);
    let u = mm(&a_s, &inner)?;
    let mut t2 = lin(&a6, b[12], &a4, b[10]);
    axpy_mat(&mut t2, b[8], &a2);
    let mut v = mm(&a6, &t2)?;
    axpy_mat(&mut v, b[6], &a6);
    axpy_mat(&mut v, b[4], &a4);
    axpy_mat(&mut v, b[2], &a2);
    add_diag_in_place(&mut v, b[0]);
    let mut r = pade_solve(&u, &v)?;
    for _ in 0..s {
        r = mm(&r, &r)?;
    }
    Ok(r)
}

fn pade_solve(
    u: &Mat,
    v: &Mat,
) -> Result<Mat, DenseError> {
    // (V - U)^{-1} (V + U)
    let den = lin(v, 1.0, u, -1.0);
    let num = lin(v, 1.0, u, 1.0);
    let lu = dense::lu_factor(&den)?;
    let n = num.rows;
    let cols = super::par::map_indexed(n, 32, |j| {
        let mut col = super::reuse::f64_scratch(n);
        col.clear();
        col.extend((0..n).map(|i| num.at(i, j)));
        lu.solve(&col)
    });
    let mut out = Mat::zeros(n, n);
    for (j, x) in cols.into_iter().enumerate() {
        for (i, &val) in x.iter().enumerate() {
            out.set(i, j, val);
        }
    }
    Ok(out)
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum MatrixStructure {
    Diagonal,
    Symmetric,
    General,
}

fn matrix_structure(a: &Mat) -> Result<MatrixStructure, DenseError> {
    if a.rows != a.cols || a.rows.checked_mul(a.cols) != Some(a.data.len()) {
        return Err(DenseError::Shape);
    }
    if !a.is_finite() {
        return Err(DenseError::NonFinite);
    }
    crate::cancellation::checkpoint()?;
    let mut structure = MatrixStructure::Diagonal;
    for i in 0..a.rows {
        for j in 0..i {
            let (lower, upper) = (a.at(i, j), a.at(j, i));
            let scale = lower.abs().max(upper.abs());
            if (lower - upper).abs() > (4.0 * f64::EPSILON) * scale {
                return Ok(MatrixStructure::General);
            }
            if scale > 0.0 {
                structure = MatrixStructure::Symmetric;
            }
        }
    }
    Ok(structure)
}

fn psd_eigenvalue(
    lambda: f64,
    scale: f64,
    slack: f64,
) -> Option<f64> {
    (lambda >= -slack * scale).then_some(lambda.max(0.0))
}

/// `V f(L) V^T` for a symmetric `a = V L V^T`; `f` returns `None` outside its
/// domain, which becomes [`DenseError::Singular`].
fn spectral_function(
    a: &Mat,
    structure: MatrixStructure,
    f: impl Fn(f64, f64) -> Option<f64>,
) -> Result<Mat, DenseError> {
    let n = a.rows;
    if structure == MatrixStructure::Diagonal {
        // Work entrywise to avoid scaling small diagonal entries to zero when
        // another diagonal entry is many orders of magnitude larger.
        let mut out = Mat::zeros(n, n);
        for i in 0..n {
            let diagonal = a.at(i, i);
            let value = f(diagonal, diagonal.abs()).ok_or(DenseError::Singular)?;
            if !value.is_finite() {
                return Err(DenseError::NoConvergence);
            }
            out.set(i, i, value);
        }
        return Ok(out);
    }
    let (mut values, vectors) = dense::eigen_symmetric(a)?;
    if values.iter().any(|value| !value.is_finite()) {
        return Err(DenseError::NoConvergence);
    }
    let scale = values.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    for value in &mut values {
        *value = f(*value, scale).ok_or(DenseError::Singular)?;
        if !value.is_finite() {
            return Err(DenseError::NoConvergence);
        }
    }
    if values
        .iter()
        .all(|&value| crate::kernels::exact_eq(value, 1.0))
    {
        return Ok(Mat::identity(n));
    }
    let out = reconstruct_symmetric(n, &vectors, &values)?;
    if !out.is_finite() {
        return Err(DenseError::NoConvergence);
    }
    Ok(out)
}

#[expect(
    clippy::single_call_fn,
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    reason = "spectral output and eigenvectors are validated n-by-n matrices"
)]
fn reconstruct_symmetric(
    n: usize,
    eigenvectors: &Mat,
    weights: &[f64],
) -> Result<Mat, DenseError> {
    let vectors = &eigenvectors.data;
    let mut out = Mat::zeros(n, n);
    let grain = if n >= 192 { 2 } else { usize::MAX };
    super::par::for_chunks_mut(&mut out.data, n, grain, |i, row| {
        if crate::cancellation::is_cancelled() {
            return;
        }
        let vi = &vectors[i * n..(i + 1) * n];
        for (item, vj) in row[..=i].iter_mut().zip(vectors.chunks_exact(n)) {
            *item = vi
                .iter()
                .zip(weights)
                .zip(vj)
                .fold(0.0, |sum, ((left, weight), right)| {
                    sum + (left * weight) * right
                });
        }
    });
    crate::cancellation::checkpoint()?;
    for j in 0..n {
        for i in 0..j {
            out.set(i, j, out.at(j, i));
        }
    }
    Ok(out)
}

/// Principal square root of `A` (Denman-Beavers iteration with
/// determinantal scaling, quadratically convergent).
///
/// # Errors
/// [`DenseError::Shape`] for malformed or nonsquare matrices and
/// [`DenseError::NonFinite`] for non-finite inputs. Returns
/// [`DenseError::Singular`] for a detected spectral domain failure or
/// [`DenseError::NoConvergence`] when the algorithm cannot produce a finite
/// result. Symmetric positive semidefinite matrices can be singular.
pub fn sqrtm(a: &Mat) -> Result<Mat, DenseError> {
    let structure = matrix_structure(a)?;
    let n = a.rows;
    if structure != MatrixStructure::General {
        let slack = 4.0 * n as f64 * f64::EPSILON;
        return spectral_function(a, structure, |lambda, scale| {
            psd_eigenvalue(lambda, scale, slack).map(f64::sqrt)
        });
    }
    let mut y = a.clone();
    let mut z = Mat::identity(n);
    for _ in 0..100 {
        let ly = dense::lu_factor(&y)?;
        let lz = dense::lu_factor(&z)?;
        let (dy, dz) = (ly.det(), lz.det());
        let mu = (dy * dz).abs().powf(-1.0 / (2.0 * n as f64));
        let mu = if mu.is_finite() && mu > 0.0 {
            mu
        } else {
            1.0
        };
        let yi = ly.inverse();
        let zi = lz.inverse();
        let yn = lin(&y, 0.5 * mu, &zi, 0.5 / mu);
        let zn = lin(&z, 0.5 * mu, &yi, 0.5 / mu);
        let diff = norm1(&lin(&yn, 1.0, &y, -1.0));
        y = yn;
        z = zn;
        if !diff.is_finite() {
            return Err(DenseError::NoConvergence);
        }
        if diff <= 1e-15 * norm1(&y).max(1.0) {
            return Ok(y);
        }
    }
    Err(DenseError::NoConvergence)
}

fn gauss_legendre_01(m: usize) -> (Vec<f64>, Vec<f64>) {
    let rule = super::reuse::global_pool().gauss_legendre_rule(m);
    let x = rule.0.iter().map(|&t| f64::midpoint(t, 1.0)).collect();
    let w = rule.1.iter().map(|&wt| 0.5 * wt).collect();
    (x, w)
}

/// Principal logarithm of a matrix without eigenvalues on the closed
/// negative real axis, by inverse scaling and squaring.
///
/// # Errors
/// [`DenseError::Shape`] or the errors of [`sqrtm`].
pub fn logm(a: &Mat) -> Result<Mat, DenseError> {
    let structure = matrix_structure(a)?;
    let n = a.rows;
    if structure != MatrixStructure::General {
        return spectral_function(a, structure, |lambda, _| {
            (lambda > 0.0).then(|| lambda.ln())
        });
    }
    let id = Mat::identity(n);
    let mut t = a.clone();
    let mut k = 0;
    while norm1(&lin(&t, 1.0, &id, -1.0)) > 0.2 {
        t = sqrtm(&t)?;
        k += 1;
        if k > 60 {
            return Err(DenseError::NoConvergence);
        }
    }
    let x = lin(&t, 1.0, &id, -1.0);
    // log(I + X) = sum_j w_j X (I + x_j X)^{-1}
    let (nodes, weights) = gauss_legendre_01(9);
    let mut r = Mat::zeros(n, n);
    for (xj, wj) in nodes.iter().zip(&weights) {
        let m = lin(&id, 1.0, &x, *xj);
        let lu = dense::lu_factor(&m)?;
        for c in 0..n {
            let col: Vec<f64> = (0..n).map(|i| x.at(i, c)).collect();
            let sol = lu.solve(&col);
            for i in 0..n {
                r.set(i, c, r.at(i, c) + wj * sol[i]);
            }
        }
    }
    // X (I + x X)^{-1} = (I + x X)^{-1} X, columns above are (I + xX)^{-1} X
    Ok(lin(&r, 2f64.powi(k), &r, 0.0))
}

/// Real power `A^exponent` of a symmetric positive semidefinite matrix.
///
/// Positive powers keep zero eigenvalues, and a zero exponent gives the
/// identity, including for singular matrices. Negative powers require a
/// positive definite matrix. Tiny negative eigenvalues from rounding the
/// symmetric eigendecomposition are treated as zero for nonnegative powers.
///
/// # Errors
/// Returns [`DenseError::Shape`] for malformed, nonsquare or nonsymmetric
/// matrices, [`DenseError::NonFinite`] for non-finite entries or exponent,
/// [`DenseError::Singular`] outside the spectral domain, and
/// [`DenseError::NoConvergence`] if the algorithm cannot compute a finite result.
pub fn powm_psd(
    a: &Mat,
    exponent: f64,
) -> Result<Mat, DenseError> {
    let structure = matrix_structure(a)?;
    if structure == MatrixStructure::General {
        return Err(DenseError::Shape);
    }
    if !exponent.is_finite() {
        return Err(DenseError::NonFinite);
    }
    let slack = 4.0 * a.rows as f64 * f64::EPSILON;
    spectral_function(a, structure, |lambda, scale| {
        if exponent < 0.0 {
            (lambda > 0.0).then(|| lambda.powf(exponent))
        } else {
            psd_eigenvalue(lambda, scale, slack).map(|value| value.powf(exponent))
        }
    })
}

/// The exponential-integrator matrices `phi_k(A)` for `k = 0..=p`.
///
/// The entire functions `phi_k(z) = sum_{j>=0} z^j/(j+k)!` include
/// `phi_0 = exp` and `phi_1(z) = (exp(z) - 1)/z`, continued at zero.
/// A shared Taylor expansion of `k! phi_k` is followed by structured
/// doubling with independent matrix products across orders. All matrices
/// are at most `n x n`. Storage is `O((p+1) n²)` even for singular inputs.
///
/// # Errors
/// Returns [`DenseError::Shape`] for invalid sizes, [`DenseError::NonFinite`]
/// for non-finite inputs, [`DenseError::NoConvergence`] for arithmetic
/// failure, or [`DenseError::Cancelled`] on cancellation. For `p = 0`,
/// errors from [`expm`] also propagate.
pub fn phi_matrices(
    a: &Mat,
    p: usize,
) -> Result<Vec<Mat>, DenseError> {
    let structure = matrix_structure(a)?;
    let count = p.checked_add(1).ok_or(DenseError::Shape)?;
    let n = a.rows;
    let mut out = Vec::new();
    out.try_reserve_exact(count)
        .map_err(|_| DenseError::Shape)?;
    if n > 1 && structure == MatrixStructure::Diagonal {
        // Independent scales prevent a large entry from rounding a small
        // diagonal generator to zero before the first doubling.
        out.resize(count, Mat::zeros(n, n));
        let mut scalar = Mat::zeros(1, 1);
        for i in 0..n {
            scalar.set(0, 0, a.at(i, i));
            let values = phi_matrices(&scalar, p)?;
            for (matrix, value) in out.iter_mut().zip(values) {
                matrix.set(i, i, value.at(0, 0));
            }
        }
        return Ok(out);
    }
    if p == 0 {
        return expm(a).map(|e| vec![e]);
    }

    let mut radius = norm1(a);
    if !radius.is_finite() {
        return Err(DenseError::NoConvergence);
    }
    let mut scale = 1.0;
    let mut doublings = 0;
    while radius > 0.5 {
        scale *= 0.5;
        radius *= 0.5;
        doublings += 1;
    }
    let mut small = a.clone();
    super::simd::scale_f64(scale, &mut small.data);
    out.resize(count, Mat::identity(n));
    let mut term = small.clone();
    let mut bound = radius;
    let mut degree = 1.0;
    while bound > 0.0 {
        crate::cancellation::checkpoint()?;
        // term = X^j/j!, weight = j! k!/(j+k)! <= 1 for every order k.
        let mut weight = 1.0;
        for (k, result) in out.iter_mut().enumerate() {
            if k != 0 {
                weight *= k as f64 / (degree + k as f64);
            }
            axpy_mat(result, weight, &term);
        }
        degree += 1.0;
        bound *= radius / degree;
        // The entire omitted tail is at most twice its first term bound.
        if bound <= f64::EPSILON / 8.0 {
            break;
        }
        term = mm(&term, &small)?;
        super::simd::scale_f64(1.0 / degree, &mut term.data);
    }
    let work = a.data.len().saturating_mul(n).saturating_mul(count);
    let grain = if work >= 500_000 {
        2
    } else {
        usize::MAX
    };
    for _ in 0..doublings {
        crate::cancellation::checkpoint()?;
        // With F_k(X) = k! phi_k(X), the exponential addition law gives
        // F_k(2X) = 2^-k [F_0 F_k + sum_{j=1..k} binom(k,j) F_j].
        let products = super::par::try_map_indexed(count, grain, |k| mm(&out[0], &out[k]))?;
        // In-place binomial transform. Each pass averages adjacent orders
        // backwards, excluding F_0. No large factorials or binomials form.
        out[0].data.fill(0.0);
        for start in 1..count {
            for k in (start..count).rev() {
                let (left, right) = out.split_at_mut(k);
                super::simd::axpby_f64(0.5, &left[k - 1].data, 0.5, &mut right[0].data);
            }
        }
        let mut weight = 1.0;
        for (result, product) in out.iter_mut().zip(products) {
            axpy_mat(result, weight, &product);
            if !result.is_finite() {
                return Err(DenseError::NoConvergence);
            }
            weight *= 0.5;
        }
    }
    for (k, result) in out.iter_mut().enumerate().skip(2) {
        // Divide by k! in chunks. At large k, 1/k! alone may underflow
        // even though the final phi_k is representable.
        let mut reciprocal = 1.0;
        for j in 2..=k {
            reciprocal /= j as f64;
            if reciprocal < 1e-200 {
                super::simd::scale_f64(reciprocal, &mut result.data);
                reciprocal = 1.0;
            }
        }
        super::simd::scale_f64(reciprocal, &mut result.data);
    }
    Ok(out)
}

/// Maximum absolute column sum of a sparse matrix.
#[must_use]
pub fn csr_norm1(a: &Csr) -> f64 {
    let mut cols = vec![0.0; a.cols];
    for (k, &c) in a.indices.iter().enumerate() {
        cols[c] += a.values[k].abs();
    }
    cols.into_iter().fold(0.0, f64::max)
}

/// Action `exp(t A) v` for a sparse matrix by a stepped Taylor series.
///
/// The action `exp(t A) v` for a sparse matrix, by splitting `[0, t]` into
/// `s` steps with `|t A|_1 / s <= 1` and summing the Taylor series of each
/// step until the terms are below `1e-16` of the partial sum.
#[must_use]
pub fn expm_multiply(
    a: &Csr,
    v: &[f64],
    t: f64,
) -> Vec<f64> {
    let n = v.len();
    let nrm = csr_norm1(a) * t.abs();
    let s = nrm.ceil().max(1.0) as usize;
    let h = t / s as f64;
    let mut w = v.to_vec();
    let mut term = vec![0.0; n];
    let mut tmp = vec![0.0; n];
    for _ in 0..s {
        term.clone_from(&w);
        let mut sum = w.clone();
        let mut small = 0;
        for j in 1..200 {
            a.matvec(&term, &mut tmp);
            for i in 0..n {
                term[i] = tmp[i] * h / f64::from(j);
                sum[i] += term[i];
            }
            let tn = term.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
            let sn = sum.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
            if tn <= 1e-17 * sn.max(f64::MIN_POSITIVE) {
                small += 1;
                if small >= 2 {
                    break;
                }
            } else {
                small = 0;
            }
        }
        w = sum;
    }
    w
}

/// Action `exp(t A) v` for a matrix-free operator by adaptive Arnoldi projection.
///
/// Controls the accumulated integral of the residual in 2-norm with absolute
/// tolerance `tol`. For an expanding semigroup use [`phi_krylov`] with a
/// logarithmic norm bound to account for error amplification. As before,
/// `m` is promoted to at least two directions when the dimension permits.
///
/// Returns `None` on invalid input, cancellation, non-finite arithmetic,
/// or failure to meet the tolerance within the step limits.
pub fn expm_krylov<A: Fn(&[f64], &mut [f64])>(
    apply: A,
    v: &[f64],
    t: f64,
    m: usize,
    tol: f64,
) -> Option<Vec<f64>> {
    phi_krylov(apply, &[v], t, m.max(2), tol, None)
        .ok()
        .map(|report| report.value)
}
