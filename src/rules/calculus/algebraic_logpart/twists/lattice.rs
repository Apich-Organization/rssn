//! Rank-two polynomial lattices for the principal-divisor search.
//!
//! On Z²=W(t) the branch ideal at a factor w with root r is
//! I=(w,Z-r). Multiplying by the two generators and reducing four rows
//! replaces a Hensel lift through all powers of w. For A=∏w^k and
//! J=∏I^k the numerator of the order-n log argument belongs to J^(2n).
//! The shift (0,m), m=ceil(deg(W)/2), encodes regularity at infinity.
//!
//! Distinct shifted leading positions give the predictable-degree
//! property. A row of shifted degree at most n deg(A) exists in the
//! module exactly when one of the two reduced basis rows has that bound.
//! Keeping the lattice over the polynomial ring avoids a dense linear
//! system in all the unknown coefficients.

use num_rational::BigRational as Q;

use crate::kernels::sparse_exact::Domain;
use crate::kernels::sparse_exact::Gfp;
use crate::kernels::sparse_exact::Rationals;

use super::Branch;
use super::MAX_DEGREE;
use super::bounded;

type Row<E> = [Vec<E>; 2];

/// A nonzero row is monic in its shifted leading position. Break ties in
/// favour of the second column, so each cancellation strictly decreases
/// the pair (shifted degree, position).
fn pivot<E>(
    row: &Row<E>,
    m: usize,
) -> Option<(usize, usize)> {
    let [p, q] = row;
    let a = p.len().checked_sub(1).map(|d| (d, 0));
    let b = q.len().checked_sub(1).map(|d| (d + m, 1));
    a.max(b)
}

fn trim<F: Domain>(
    field: &mut F,
    p: &mut Vec<F::E>,
) {
    while p.last().is_some_and(|c| field.is_zero(c)) {
        p.pop();
    }
}

/// Subtract c t^shift b in place.
fn eliminate<F: Domain>(
    field: &mut F,
    a: &mut Vec<F::E>,
    b: &[F::E],
    shift: usize,
    c: &F::E,
) {
    if b.is_empty() || field.is_zero(c) {
        return;
    }
    let size = b.len() + shift;
    if size > a.len() {
        a.resize(size, field.zero());
    }
    for (slot, value) in a.iter_mut().skip(shift).zip(b) {
        if !field.is_zero(value) {
            let term = field.mul(c, value);
            *slot = field.sub(slot, &term);
        }
    }
    trim(field, a);
}

fn multiply<F: Domain>(
    field: &mut F,
    a: &[F::E],
    b: &[F::E],
) -> Vec<F::E> {
    let mut result = Vec::new();
    for (i, c) in a.iter().enumerate() {
        let minus_c = field.neg(c);
        eliminate(field, &mut result, b, i, &minus_c);
    }
    result
}

/// Insert into a two-row weak Popov basis by elementary row operations.
/// A smaller pivot displaces the incumbent, which is reduced in its turn.
fn insert<F: Domain>(
    field: &mut F,
    basis: &mut [Row<F::E>; 2],
    mut row: Row<F::E>,
    m: usize,
) -> Option<()> {
    while let Some((degree, pos)) = pivot(&row, m) {
        let incumbent = &mut basis[pos];
        if pivot(incumbent, m).is_none_or(|(d, _)| d > degree) {
            let leading = row[pos].last()?;
            let one = field.one();
            let scale = field.div(&one, leading)?;
            for coefficient in row.iter_mut().flatten() {
                *coefficient = field.mul(coefficient, &scale);
            }
            std::mem::swap(incumbent, &mut row);
            continue;
        }
        let shift = degree.checked_sub(pivot(incumbent, m)?.0)?;
        let c = row[pos].last()?.clone();
        for (a, b) in row.iter_mut().zip(incumbent.iter()) {
            eliminate(field, a, b, shift, &c);
        }
        if pivot(&row, m).is_some_and(|next| next >= (degree, pos)) {
            return None;
        }
    }
    Some(())
}

/// (P+ZQ)(Z-r) = (WQ-rP) + Z(P-rQ).
fn times_branch<F: Domain>(
    field: &mut F,
    rows: [Row<F::E>; 2],
    w: &[F::E],
    root: &[F::E],
    square: &[F::E],
    m: usize,
) -> Option<[Row<F::E>; 2]> {
    let mut reduced = Default::default();
    for [p, q] in rows {
        let scaled = [multiply(field, w, &p), multiply(field, w, &q)];
        insert(field, &mut reduced, scaled, m)?;
        let mut a = multiply(field, square, &q);
        for (i, c) in root.iter().enumerate() {
            eliminate(field, &mut a, &p, i, c);
        }
        let mut b = p;
        for (i, c) in root.iter().enumerate() {
            eliminate(field, &mut b, &q, i, c);
        }
        insert(field, &mut reduced, [a, b], m)?;
    }
    Some(reduced)
}

/// At every order check the determinant degree. The ideal has colength
/// 2 n deg(A), since the branches are unramified and every base factor is
/// monic. This also guards against a change of rank in the modular image.
fn search<F: Domain>(
    field: &mut F,
    square: &[F::E],
    branches: &[Branch<F::E>],
    m: usize,
    degree: usize,
    limit: usize,
    within_budget: impl Fn(&[F::E]) -> bool,
) -> Option<(usize, Row<F::E>)> {
    let mut rows = [[vec![field.one()], vec![]], [vec![], vec![field.one()]]];
    for n in 1..=limit {
        for branch in branches {
            for _ in 0..2 * branch.order {
                crate::cancellation::checkpoint().ok()?;
                rows = times_branch(field, rows, &branch.factor, &branch.root, square, m)?;
                if rows.iter().flatten().any(|p| !within_budget(p)) {
                    return None;
                }
            }
        }
        let bound = n * degree;
        let [(a, 0), (b, 1)] = [pivot(&rows[0], m)?, pivot(&rows[1], m)?] else {
            return None;
        };
        if a + b != 2 * bound + m {
            return None;
        }
        if a.min(b) <= bound {
            let [first, second] = rows;
            return Some((n, if a < b { first } else { second }));
        }
    }
    // A completed negative search is distinct from a failed image.
    Some((0, Default::default()))
}

/// The generators have p-integral coefficients. Modulo the monic
/// A^(2n), the degree-of-determinant check gives the same dimension over
/// Q and `F_p`, so reduction preserves the span of every p-integral row in
/// the rational module. A short rational vector can always be scaled
/// p-primitive. Thus a modular miss excludes all orders through the limit.
/// A modular hit remains only a necessary condition.
fn sieve(
    square: &[Q],
    branches: &[Branch<Q>],
    m: usize,
    degree: usize,
    prime: u64,
) -> Option<usize> {
    let field = Gfp::new(prime);
    let convert = |poly: &[Q]| {
        let mut coefficients = poly
            .iter()
            .map(|value| {
                let numerator = field.reduce(value.numer());
                let denominator = field.reduce(value.denom());
                Some(field.mul_mod(numerator, field.inv(denominator)?))
            })
            .collect::<Option<Vec<_>>>()?;
        while coefficients.last() == Some(&0) {
            coefficients.pop();
        }
        Some(coefficients)
    };
    let image = convert(square)?;
    if image.len() != square.len() {
        return None;
    }
    let supports = branches
        .iter()
        .map(|branch| {
            Some(Branch {
                factor: convert(&branch.factor)?,
                root: convert(&branch.root)?,
                order: branch.order,
            })
        })
        .collect::<Option<Vec<_>>>()?;
    let mut modular = field;
    search(
        &mut modular,
        &image,
        &supports,
        m,
        degree,
        MAX_DEGREE / degree,
        |_| true,
    )
    .map(|(order, _)| order)
}

/// Return the first short rational numerator together with its order.
/// Failure is inconclusive; in particular this produces no non-elementarity
/// certificate at the search boundary.
pub(super) fn principal(
    square: &[Q],
    branches: &[Branch<Q>],
    degree: usize,
) -> Option<(usize, Row<Q>)> {
    if degree == 0 || degree > MAX_DEGREE {
        return None;
    }
    let m = square.len() / 2;
    let limit = MAX_DEGREE / degree;
    let possible = [1_000_000_007, 1_000_000_009, 998_244_353]
        .into_iter()
        .find_map(|prime| sieve(square, branches, m, degree, prime));
    if possible == Some(0) {
        return None;
    }
    // A spurious modular hit cannot certify a miss at larger multiples.
    search(&mut Rationals, square, branches, m, degree, limit, bounded)
        .filter(|(order, _)| *order > 0)
}
