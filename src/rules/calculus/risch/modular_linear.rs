//! Multi-modular / p-adic Dixon lifting + rational reconstruction linear
//! solver for rectangular rational systems and nullspaces.
//!
//! Avoids intermediate rational coefficient swell in `linear_rde` and
//! `trager::riemann_roch` by:
//! 1. Reducing the sparse rational matrix modulo word-sized primes `p`.
//! 2. Computing a sparsity-preserving echelon form over `GF(p)` to identify
//!    a nonsingular `r x r` pivot submatrix `A_{P, C}`.
//! 3. Solving `A_{P, C} x_C = b_P` (or `-A_{P, free}`) via Dixon `p`-adic
//!    lifting on independent strongly connected blocks of the pivot minor.
//! 4. Verifying `A x == b` (or `A x == 0`) over `Q` exactly, with fallback to
//!    exact rational sparse elimination only when needed.

#![allow(
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    reason = "matrix and column indices are bounded by validated dimensions"
)]

use num_traits::One;
use num_traits::Zero;

use super::Q;
use crate::kernels::sparse_exact;
use crate::kernels::sparse_exact::Gfp;
use crate::kernels::sparse_exact::Rationals;
use crate::kernels::sparse_exact::SparseMat;

/// Converts a dense `Q` matrix into a [`SparseMat<Q>`].
pub(in crate::rules::calculus) fn dense_to_sparse(
    rows: &[Vec<Q>],
    cols: usize,
) -> SparseMat<Q> {
    let mut data = Vec::with_capacity(rows.len());
    for row in rows {
        let mut entries = Vec::new();
        for (col, val) in row.iter().take(cols).enumerate() {
            if !val.is_zero() {
                entries.push((col, val.clone()));
            }
        }
        data.push(entries);
    }
    SparseMat {
        rows: rows.len(),
        cols,
        data,
    }
}

/// Checks `matrix * x == rhs` exactly over `Q`.
pub(in crate::rules::calculus) fn verify_sparse_system(
    matrix: &SparseMat<Q>,
    x: &[Q],
    rhs: &[Q],
) -> bool {
    if x.len() != matrix.cols || rhs.len() != matrix.rows {
        return false;
    }
    for (row, target) in matrix.data.iter().zip(rhs) {
        let mut acc = Q::zero();
        for (col, coeff) in row {
            if !x[*col].is_zero() {
                acc += coeff * &x[*col];
            }
        }
        if &acc != target {
            return false;
        }
    }
    true
}

/// Extracts the `r x r` submatrix `A_{P, C}` for pivot `(row, col)` pairs.
fn extract_pivot_submatrix(
    matrix: &SparseMat<Q>,
    pivots: &[(usize, usize)],
) -> SparseMat<Q> {
    let r = pivots.len();
    let mut col_remap = vec![usize::MAX; matrix.cols];
    for (new_col, &(_, old_col)) in pivots.iter().enumerate() {
        col_remap[old_col] = new_col;
    }
    let mut data = Vec::with_capacity(r);
    for &(old_row, _) in pivots {
        let mut entries = Vec::new();
        for (old_col, val) in &matrix.data[old_row] {
            let new_col = col_remap[*old_col];
            if new_col != usize::MAX && !val.is_zero() {
                entries.push((new_col, val.clone()));
            }
        }
        entries.sort_unstable_by_key(|(col, _)| *col);
        data.push(entries);
    }
    SparseMat {
        rows: r,
        cols: r,
        data,
    }
}

type ReducedSystem = (Vec<(usize, usize)>, Vec<Vec<Q>>, Vec<Q>);

/// Exact Gauss-Jordan RREF over `Q` for tiny systems (`rows <= 4 && cols <= 4`).
/// Returns `(pivot_cols, rref_a, rref_b)`.
fn rref_small(
    mut a: Vec<Vec<Q>>,
    mut b: Vec<Q>,
    cols: usize,
) -> ReducedSystem {
    let rows = a.len();
    let mut pivot_cols = Vec::with_capacity(rows.min(cols));
    let mut pivot_row = 0usize;
    for col in 0..cols {
        if pivot_row >= rows {
            break;
        }
        let Some(found) = (pivot_row..rows).find(|&r| !a[r][col].is_zero()) else {
            continue;
        };
        if found != pivot_row {
            a.swap(found, pivot_row);
            b.swap(found, pivot_row);
        }
        let inv = a[pivot_row][col].recip();
        for c in col..cols {
            a[pivot_row][c] = &a[pivot_row][c] * &inv;
        }
        b[pivot_row] = &b[pivot_row] * &inv;
        for r in 0..rows {
            if r == pivot_row || a[r][col].is_zero() {
                continue;
            }
            let factor = a[r][col].clone();
            for c in col..cols {
                let sub = &factor * &a[pivot_row][c];
                a[r][c] = &a[r][c] - &sub;
            }
            let sub_b = &factor * &b[pivot_row];
            b[r] = &b[r] - &sub_b;
        }
        pivot_cols.push((pivot_row, col));
        pivot_row += 1;
    }
    (pivot_cols, a, b)
}

fn sparse_to_dense(matrix: &SparseMat<Q>) -> Vec<Vec<Q>> {
    let mut dense = vec![vec![Q::zero(); matrix.cols]; matrix.rows];
    for (r, entries) in matrix.data.iter().enumerate() {
        for (c, val) in entries {
            dense[r][*c] = val.clone();
        }
    }
    dense
}

/// Block triangular form of a nonsingular pivot minor. Edges i -> j
/// indicate that equation i reads unknown j. SCC labels increase along
/// strict dependencies, so components at the same reverse height can run
/// independently. Simultaneous row/column permutation gives
/// `det(M) = product det(M_CC)`. Thus every diagonal block is invertible,
/// even if a pivot selected after elimination was zero in the original row.
///
/// The graph view borrows the sparse rows. Only the current wave of
/// diagonal blocks needs coefficient copies or lifting workspaces.
fn solve_minor(
    matrix: &SparseMat<Q>,
    rhs: &[Q],
) -> Option<Vec<Q>> {
    crate::cancellation::checkpoint().ok()?;
    let n = matrix.rows;
    let labels = crate::kernels::graph::strongly_connected_by(&matrix.data, |edge| edge.0)?;
    let count = labels.iter().copied().max()? + 1;
    if count == 1 {
        return sparse_exact::solve_dixon(matrix, rhs);
    }
    let mut members = vec![Vec::new(); count];
    let mut local = vec![0; n];
    for (i, &component) in labels.iter().enumerate() {
        local[i] = members[component].len();
        members[component].push(i);
    }
    let mut heights = vec![0; count];
    let mut waves = Vec::<Vec<usize>>::new();
    for c in (0..count).rev() {
        let mut height = 0;
        for &i in &members[c] {
            for &(j, _) in &matrix.data[i] {
                if labels[j] != c {
                    height = height.max(heights[labels[j]] + 1);
                }
            }
        }
        heights[c] = height;
        if height == waves.len() {
            waves.push(Vec::new());
        }
        waves[height].push(c);
    }
    let mut solution = vec![Q::zero(); n];
    for wave in waves {
        let grain = if crate::execution::nested_thread_limit(wave.len()) > 1 {
            2
        } else {
            usize::MAX
        };
        let values = crate::kernels::par::try_map_indexed(wave.len(), grain, |w| {
            crate::cancellation::checkpoint().map_err(|_| ())?;
            let c = wave[w];
            let size = members[c].len();
            if size == 1 {
                let i = members[c][0];
                let mut b = rhs[i].clone();
                let mut pivot = None;
                for (j, value) in &matrix.data[i] {
                    if *j == i {
                        pivot = Some(value);
                    } else if !solution[*j].is_zero() {
                        b -= value * &solution[*j];
                    }
                }
                return Ok(vec![b / pivot.filter(|x| !x.is_zero()).ok_or(())?]);
            }
            let mut diagonal = SparseMat::zeros(size, size);
            let mut reduced = Vec::with_capacity(size);
            for &i in &members[c] {
                let mut b = rhs[i].clone();
                for (j, value) in &matrix.data[i] {
                    if labels[*j] == c {
                        diagonal.data[local[i]].push((local[*j], value.clone()));
                    } else if !solution[*j].is_zero() {
                        b -= value * &solution[*j];
                    }
                }
                reduced.push(b);
            }
            if reduced.iter().all(Q::is_zero) {
                return Ok(reduced);
            }
            sparse_exact::solve_dixon(&diagonal, &reduced).ok_or(())
        })
        .ok()?;
        // Results are published in deterministic component order only
        // after every worker has finished reading the previous levels.
        for (c, x) in wave.into_iter().zip(values) {
            for (&i, value) in members[c].iter().zip(x) {
                solution[i] = value;
            }
        }
    }
    Some(solution)
}

/// Single-vector exact fallback. A solve needs a particular solution, a
/// kernel query only the first free column. Avoid building a full basis
/// (quadratic storage for a wide, low-rank system) in either case.
/// An inner None denotes inconsistency or full column rank, respectively.
fn exact_candidate(
    matrix: &SparseMat<Q>,
    rhs: Option<&[Q]>,
) -> super::CheckedSearch<Vec<Q>> {
    crate::cancellation::checkpoint().ok()?;
    let n = matrix.cols;
    let form = if let Some(b) = rhs {
        let mut augmented = matrix.clone();
        augmented.cols = n.checked_add(1)?;
        for (row, value) in augmented.data.iter_mut().zip(b) {
            if !value.is_zero() {
                row.push((n, value.clone()));
            }
        }
        sparse_exact::echelon(&mut Rationals, &augmented, n, false)
    } else {
        sparse_exact::echelon(&mut Rationals, matrix, n, false)
    };
    crate::cancellation::checkpoint().ok()?;
    if form.rest.iter().any(|(_, row)| !row.is_empty()) {
        return if rhs.is_some() {
            Some(None)
        } else {
            None
        };
    }
    let mut x = vec![Q::zero(); n];
    if rhs.is_none() {
        if form.pivots.len() == n {
            return Some(None);
        }
        let mut pivot = vec![false; n];
        for &(_, col) in &form.pivots {
            pivot[col] = true;
        }
        x[pivot.iter().position(|&p| !p)?] = Q::one();
    }
    for ((_, col), row) in form.pivots.iter().zip(&form.rows).rev() {
        crate::cancellation::checkpoint().ok()?;
        let mut pivot = None;
        let mut value = Q::zero();
        for (j, coeff) in row {
            if j == col {
                pivot = Some(coeff);
            } else if *j == n {
                value += coeff;
            } else if !x[*j].is_zero() {
                value -= coeff * &x[*j];
            }
        }
        x[*col] = value / pivot.filter(|v| !v.is_zero())?;
    }
    let zeros;
    let target = if let Some(b) = rhs {
        b
    } else {
        zeros = vec![Q::zero(); matrix.rows];
        &zeros
    };
    verify_sparse_system(matrix, &x, target).then_some(Some(x))
}

/// Solves a rectangular rational system `A x = b` using modular rank + Dixon
/// `p`-adic lifting on a pivot submatrix, verified exactly over `Q`.
/// Returns `None` if the system is inconsistent.
pub(in crate::rules::calculus) fn solve_sparse_system(
    matrix: &SparseMat<Q>,
    rhs: &[Q],
) -> Option<Vec<Q>> {
    if rhs.len() != matrix.rows {
        return None;
    }
    if matrix.cols == 0 {
        return rhs.iter().all(Q::is_zero).then(Vec::new);
    }
    if rhs.iter().all(Q::is_zero) {
        return Some(vec![Q::zero(); matrix.cols]);
    }
    if matrix.rows <= 4 && matrix.cols <= 4 {
        let dense = sparse_to_dense(matrix);
        let (pivots, _, rref_b) = rref_small(dense, rhs.to_vec(), matrix.cols);
        if rref_b.iter().skip(pivots.len()).any(|v| !v.is_zero()) {
            return None;
        }
        let mut sol = vec![Q::zero(); matrix.cols];
        for (row, col) in pivots {
            sol[col] = rref_b[row].clone();
        }
        return Some(sol);
    }
    // Try modular pivot selection + Dixon lifting over word-sized primes.
    for prime in sparse_exact::word_primes().take(2) {
        if crate::cancellation::checkpoint().is_err() {
            return None;
        }
        let mut field = Gfp::new(prime);
        let Some(reduced) = sparse_exact::reduce_rational_matrix_mod_p(matrix, field) else {
            continue;
        };
        let profile = sparse_exact::echelon(&mut field, &reduced, matrix.cols, false).pivots;
        drop(reduced);
        let pivots = profile.as_slice();
        if pivots.is_empty() {
            continue;
        }
        let submatrix = extract_pivot_submatrix(matrix, pivots);
        let sub_rhs: Vec<Q> = pivots.iter().map(|&(r, _)| rhs[r].clone()).collect();
        if let Some(sub_sol) = solve_minor(&submatrix, &sub_rhs) {
            let mut full_sol = vec![Q::zero(); matrix.cols];
            for ((_, old_col), val) in pivots.iter().zip(sub_sol) {
                full_sol[*old_col] = val;
            }
            if verify_sparse_system(matrix, &full_sol, rhs) {
                return Some(full_sol);
            }
        }
    }
    // Exact fallback for rank-deficient / inconsistent / unlucky-prime systems.
    exact_candidate(matrix, Some(rhs))?
}

/// Dense convenience wrapper for `linear_rde`.
pub(in crate::rules::calculus) fn solve_rational_system(
    rows: &[Vec<Q>],
    rhs: &[Q],
    cols: usize,
) -> Option<Vec<Q>> {
    let matrix = dense_to_sparse(rows, cols);
    solve_sparse_system(&matrix, rhs)
}

/// Finds a single nonzero kernel vector of `matrix`, or proves the matrix has
/// full column rank.
///
/// Returns:
/// - `Some((Some(vec), None))`: an exact nonzero vector `v` with `A v = 0`.
/// - `Some((None, Some(prime)))`: `matrix` has full column rank, witnessed mod `prime`.
/// - `Some((None, None))`: `matrix` has full column rank, proved over `Q`.
/// - `None`: cancelled or internal arithmetic failure.
pub(in crate::rules::calculus) fn solve_sparse_nullspace(
    matrix: &SparseMat<Q>
) -> Option<(Option<Vec<Q>>, Option<u64>)> {
    let cols = matrix.cols;
    if cols == 0 {
        return Some((None, None));
    }
    if matrix.rows <= 4 && cols <= 4 {
        let dense = sparse_to_dense(matrix);
        let zeros = vec![Q::zero(); matrix.rows];
        let (pivots, rref_a, _) = rref_small(dense, zeros, cols);
        if pivots.len() == cols {
            return Some((None, None));
        }
        let mut is_pivot_col = vec![false; cols];
        for &(_, c) in &pivots {
            is_pivot_col[c] = true;
        }
        let free_col = is_pivot_col.iter().position(|&p| !p)?;
        let mut vec = vec![Q::zero(); cols];
        vec[free_col] = Q::one();
        for (row, col) in pivots {
            vec[col] = -rref_a[row][free_col].clone();
        }
        return Some((Some(vec), None));
    }
    for prime in sparse_exact::word_primes().take(2) {
        if crate::cancellation::checkpoint().is_err() {
            return None;
        }
        let mut field = Gfp::new(prime);
        let Some(reduced) = sparse_exact::reduce_rational_matrix_mod_p(matrix, field) else {
            continue;
        };
        let profile = sparse_exact::echelon(&mut field, &reduced, cols, false).pivots;
        drop(reduced);
        let pivots = profile.as_slice();
        if pivots.len() == cols {
            return Some((None, Some(prime)));
        }
        // Pick the first free column and solve A_{P, C} x_C = -A_{P, f}.
        let mut is_pivot_col = vec![false; cols];
        for &(_, c) in pivots {
            is_pivot_col[c] = true;
        }
        let Some(free_col) = is_pivot_col.iter().position(|&p| !p) else {
            continue;
        };
        if pivots.is_empty() {
            // A whole nonzero matrix can vanish modulo an unlucky prime.
            // A coordinate vector is valid iff its exact column is zero.
            if matrix
                .data
                .iter()
                .all(|row| row.iter().all(|(c, val)| *c != free_col || val.is_zero()))
            {
                let mut vec = vec![Q::zero(); cols];
                vec[free_col] = Q::one();
                return Some((Some(vec), None));
            }
            continue;
        }
        let submatrix = extract_pivot_submatrix(matrix, pivots);
        let mut neg_free_col = vec![Q::zero(); pivots.len()];
        for (i, &(old_row, _)) in pivots.iter().enumerate() {
            if let Some((_, val)) = matrix.data[old_row].iter().find(|(c, _)| *c == free_col) {
                neg_free_col[i] = -val;
            }
        }
        if let Some(sub_sol) = solve_minor(&submatrix, &neg_free_col) {
            let mut full_vec = vec![Q::zero(); cols];
            full_vec[free_col] = Q::one();
            for ((_, old_col), val) in pivots.iter().zip(sub_sol) {
                full_vec[*old_col] = val;
            }
            let zeros = vec![Q::zero(); matrix.rows];
            if verify_sparse_system(matrix, &full_vec, &zeros) {
                return Some((Some(full_vec), None));
            }
        }
    }
    Some((exact_candidate(matrix, None)?, None))
}

/// Dense convenience wrapper for `linear_rde::nonzero`.
pub(in crate::rules::calculus) fn null_vector_rational(
    rows: &[Vec<Q>],
    cols: usize,
) -> super::CheckedSearch<Vec<Q>> {
    let matrix = dense_to_sparse(rows, cols);
    let (vec, _) = solve_sparse_nullspace(&matrix)?;
    Some(vec)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(n: i64) -> Q {
        Q::from_integer(n.into())
    }

    #[test]
    fn zero_mod_prime_is_not_a_rational_kernel_witness() {
        let prime = sparse_exact::word_primes().next().unwrap();
        let value = Q::from_integer(prime.into());
        let mut a = SparseMat::zeros(5, 5);
        for (i, row) in a.data.iter_mut().enumerate() {
            row.push((i, value.clone()));
        }
        let (candidate, certificate) = solve_sparse_nullspace(&a).unwrap();
        assert!(candidate.is_none());
        assert!(certificate.is_some_and(|p| p != prime));
    }

    #[test]
    fn pivot_minor_has_independent_blocks_and_off_diagonal_pivots() {
        // Dependencies {0,1} -> {2} -> {3,4} and {0,1} -> {5}.
        // No original diagonal pivot exists in either two-row block.
        let a = SparseMat {
            rows: 6,
            cols: 6,
            data: vec![
                vec![(1, q(2)), (2, q(1)), (5, q(1))],
                vec![(0, q(3))],
                vec![(2, q(2)), (4, q(1))],
                vec![(4, q(1))],
                vec![(3, q(1))],
                vec![(5, q(2))],
            ],
        };
        let rhs = [13, 3, 11, 5, 4, 12].map(q);
        let x = solve_minor(&a, &rhs).unwrap();
        assert_eq!(x, [1, 2, 3, 4, 5, 6].map(q));
        assert_eq!(solve_sparse_system(&a, &rhs), Some(x));
    }

    #[test]
    fn exact_fallback_uses_just_one_free_coordinate() {
        let a = SparseMat {
            rows: 2,
            cols: 4096,
            data: vec![vec![(0, q(2)), (1, q(3))], vec![(0, q(4)), (1, q(6))]],
        };
        let v = exact_candidate(&a, None).unwrap().unwrap();
        assert!(v.iter().any(|entry| !entry.is_zero()));
        assert!(verify_sparse_system(&a, &v, &[q(0), q(0)]));
        let b = [q(1), q(2)];
        let x = exact_candidate(&a, Some(&b)).unwrap().unwrap();
        assert!(verify_sparse_system(&a, &x, &b));
        assert_eq!(exact_candidate(&a, Some(&[q(1), q(3)])), Some(None));
    }

    #[test]
    fn dixon_rectangular_solve_and_nullspace() {
        let rows = vec![
            vec![q(2), q(1), q(-1), q(0)],
            vec![q(-3), q(-1), q(2), q(1)],
            vec![q(-2), q(1), q(2), q(-1)],
        ];
        let rhs = vec![q(8), q(-11), q(-3)];
        let sol = solve_rational_system(&rows, &rhs, 4).unwrap();
        let sparse = dense_to_sparse(&rows, 4);
        assert!(verify_sparse_system(&sparse, &sol, &rhs));

        let ker = null_vector_rational(&rows, 4).unwrap().unwrap();
        assert!(ker.iter().any(|v| !v.is_zero()));
        assert!(verify_sparse_system(&sparse, &ker, &[q(0), q(0), q(0)]));
    }
}
