//! Certified residual Wiedemann over a prime field.
//!
//! For a nonzero vector r write `μ_r` for its monic minimal annihilator.
//! A scalar projection of the Krylov orbit gives a factor f | `μ_r`. Thus
//! `μ_{f(A)r}` = `μ_r` / f, including multiplicities. This is the progress
//! invariant for both the solve and the matrix completion. Randomness only
//! determines how much progress one probe makes.

use super::Gfp;
use super::MontGfp;
use super::SparseMat;
use super::is_prime_u64;
use super::poly_lcm;
use super::poly_mul;
use crate::cancellation::checkpoint;
use crate::execution::effective_threads;
use crate::execution::should_split_work;
use crate::kernels::par;

const fn valid(field: Gfp) -> bool {
    field.reducer.modulus() == field.p && is_prime_u64(field.p)
}

/// For z leading zeroes, 2^z products of residues sum to less than p·2^64.
/// The same bound admits one REDC or Barrett reduction per chunk, including
/// near-word-size primes where even two products could overflow.
const fn chunk_size(field: Gfp) -> usize {
    let zeros = field.p.leading_zeros();
    if zeros >= 4 { 16 } else { 1 << zeros }
}

fn dot(
    field: Gfp,
    left: &[u64],
    right: &[u64],
) -> u64 {
    let chunk = chunk_size(field);
    let mut total = 0;
    for (a, b) in left.chunks(chunk).zip(right.chunks(chunk)) {
        let sum = a
            .iter()
            .zip(b)
            .map(|(&x, &y)| u128::from(x) * u128::from(y))
            .sum();
        total = field.add_mod(total, field.reducer.reduce_u128(sum));
    }
    total
}

/// Incremental connection polynomial in lag order (constant coefficient 1).
/// The backup and its discrepancy change only when the linear complexity
/// increases. Reuse the old allocations across those changes.
struct Connection {
    c: Vec<u64>,
    backup: Vec<u64>,
    saved: Vec<u64>,
    inverse: u64,
    shift: usize,
}

impl Connection {
    fn new() -> Self {
        Self {
            c: vec![1],
            backup: vec![1],
            saved: Vec::new(),
            inverse: 1,
            shift: 1,
        }
    }

    fn observe(
        &mut self,
        prefix: &[u64],
        field: Gfp,
    ) -> Option<()> {
        let i = prefix.len() - 1;
        let degree = self.c.len() - 1;
        let mut discrepancy = prefix[i];
        let chunk = chunk_size(field);
        for (coeffs, values) in self.c[1..].chunks(chunk).zip(prefix[..i].rchunks(chunk)) {
            let sum = coeffs
                .iter()
                .zip(values.iter().rev())
                .map(|(&x, &y)| u128::from(x) * u128::from(y))
                .sum();
            discrepancy = field.add_mod(discrepancy, field.reducer.reduce_u128(sum));
        }
        if discrepancy == 0 {
            self.shift += 1;
            return Some(());
        }
        let grows = degree <= i / 2;
        if grows {
            self.saved.clone_from(&self.c);
            self.c.resize(i + 2 - degree, 0);
        }
        let scale = field.mul_mod(discrepancy, self.inverse);
        // shift + deg(backup) = i + 1 - degree, exactly the new
        // degree on growth and at most the current degree otherwise.
        for (slot, &coefficient) in self.c[self.shift..].iter_mut().zip(&self.backup) {
            *slot = field.sub_mod(*slot, field.mul_mod(scale, coefficient));
        }
        if grows {
            std::mem::swap(&mut self.backup, &mut self.saved);
            self.inverse = field.inv(discrepancy)?;
            self.shift = 1;
        } else {
            self.shift += 1;
        }
        Some(())
    }

    fn polynomial(&self) -> Vec<u64> {
        self.c.iter().rev().copied().collect()
    }
}

pub(super) fn recurrence(
    sequence: &[u64],
    field: Gfp,
) -> Vec<u64> {
    if !valid(field) {
        return Vec::new();
    }
    let mut connection = Connection::new();
    let reduced: Vec<_> = sequence
        .iter()
        .map(|&x| field.reducer.reduce_u64(x))
        .collect();
    for i in 0..reduced.len() {
        if connection.observe(&reduced[..=i], field).is_none() {
            return Vec::new();
        }
    }
    connection.polynomial()
}

/// Values are Montgomery residues, except over GF(2). Krylov vectors are
/// ordinary u64 residues regardless of the host's pointer width.
struct Csr {
    ptr: Vec<usize>,
    cols: Vec<usize>,
    values: Vec<u64>,
    mont: Option<MontGfp>,
    field: Gfp,
    grain: usize,
}

impl Csr {
    fn new(
        matrix: &SparseMat<u64>,
        field: Gfp,
    ) -> Option<Self> {
        let n = matrix.rows;
        if matrix.cols != n || matrix.data.len() != n || !valid(field) {
            return None;
        }
        checkpoint().ok()?;
        let nnz = matrix.nnz();
        let mut ptr = Vec::with_capacity(n + 1);
        let mut cols = Vec::with_capacity(nnz);
        let mut values = Vec::with_capacity(nnz);
        let mont = MontGfp::new(field.p);
        ptr.push(0);
        for row in &matrix.data {
            for &(j, raw) in row {
                if j >= n {
                    return None;
                }
                let v = field.reducer.reduce_u64(raw);
                if v != 0 {
                    cols.push(j);
                    values.push(mont.map_or(v, |m| m.to_mont(v)));
                }
            }
            ptr.push(cols.len());
        }
        let grain = if should_split_work(n, (nnz / n.max(1)).max(4)) {
            128
        } else {
            usize::MAX
        };
        Some(Self {
            ptr,
            cols,
            values,
            mont,
            field,
            grain,
        })
    }

    fn row_dot(
        &self,
        row: usize,
        x: &[u64],
    ) -> u64 {
        let range = self.ptr[row]..self.ptr[row + 1];
        let cols = &self.cols[range.clone()];
        let Some(mont) = self.mont else {
            // Nonzero elements of GF(2) are all one.
            return cols.iter().fold(0, |acc, &j| acc ^ x[j]);
        };
        let chunk = chunk_size(self.field);
        let mut total = 0;
        for (indices, vals) in cols.chunks(chunk).zip(self.values[range].chunks(chunk)) {
            let sum = indices
                .iter()
                .zip(vals)
                .map(|(&j, &v)| u128::from(x[j]) * u128::from(v))
                .sum();
            total = mont.add_mont(total, mont.redc(sum));
        }
        total
    }

    fn multiply(
        &self,
        x: &[u64],
        y: &mut Vec<u64>,
        grain: usize,
    ) {
        if grain == usize::MAX {
            y.clear();
            y.extend((0..x.len()).map(|i| self.row_dot(i, x)));
        } else {
            par::map_indexed_into(x.len(), grain, y, |i| self.row_dot(i, x));
        }
    }

    /// One Horner pass returns both q(A)v and f(A)v for `f = f_0 + t q`.
    fn evaluate(
        &self,
        poly: &[u64],
        v: &[u64],
        grain: usize,
    ) -> Option<Evaluation> {
        let mut value = v.to_vec();
        let mut previous = Vec::with_capacity(v.len());
        for &c in poly[..poly.len() - 1].iter().rev() {
            checkpoint().ok()?;
            std::mem::swap(&mut previous, &mut value);
            self.multiply(&previous, &mut value, grain);
            if c != 0 {
                for (y, &x) in value.iter_mut().zip(v) {
                    *y = self.field.add_mod(*y, self.field.mul_mod(c, x));
                }
            }
        }
        Some(Evaluation {
            value,
            tail: previous,
        })
    }

    /// At 2D samples BM is exact for scalar complexity at most D.
    /// At earlier geometric checkpoints a short recurrence is accepted
    /// only after exact vector substitution. Then the infinite sequence
    /// has complexity at most d, while the observed prefix requires d.
    fn project(
        &self,
        u: &[u64],
        v: &[u64],
        bound: usize,
        grain: usize,
    ) -> Option<Projection> {
        let mut connection = Connection::new();
        let mut current = v.to_vec();
        let mut next = Vec::with_capacity(v.len());
        let mut sequence = Vec::new();
        let steps = 2 * bound;
        for count in 1..=steps {
            checkpoint().ok()?;
            sequence.push(dot(self.field, u, &current));
            connection.observe(&sequence, self.field)?;
            if count == steps {
                break;
            }
            let degree = connection.c.len() - 1;
            if count.is_power_of_two() && degree > 0 && 2 * degree + 4 <= count {
                let poly = connection.polynomial();
                let eval = self.evaluate(&poly, v, grain)?;
                if eval.value.iter().all(|&x| x == 0) {
                    return Some(Projection {
                        poly,
                        evaluation: Some(eval),
                    });
                }
            }
            self.multiply(&current, &mut next, grain);
            std::mem::swap(&mut current, &mut next);
        }
        Some(Projection {
            poly: connection.polynomial(),
            evaluation: None,
        })
    }
}

struct Evaluation {
    value: Vec<u64>,
    tail: Vec<u64>,
}

struct Projection {
    poly: Vec<u64>,
    evaluation: Option<Evaluation>,
}

/// Deterministic xorshift stream. Vector generation precedes parallel work.
struct Generator(u64);

impl Generator {
    fn vector(
        &mut self,
        n: usize,
        field: Gfp,
    ) -> Vec<u64> {
        (0..n)
            .map(|_| {
                self.0 ^= self.0 << 13;
                self.0 ^= self.0 >> 7;
                self.0 ^= self.0 << 17;
                self.0 % field.p
            })
            .collect()
    }
}

/// Ensure a nonzero first moment even over GF(2). This prevents a blind
/// projection from consuming all 2n moments on a scalar matrix.
fn expose(
    u: &mut [u64],
    v: &[u64],
    nonzero: usize,
    field: Gfp,
) {
    if dot(field, u, v) == 0 {
        u[nonzero] = field.add_mod(u[nonzero], 1);
    }
}

pub(super) fn solve(
    matrix: &SparseMat<u64>,
    b: &[u64],
    field: Gfp,
    trials: usize,
    seed: u64,
) -> Option<Vec<u64>> {
    let n = matrix.rows;
    if b.len() != n {
        return None;
    }
    let csr = Csr::new(matrix, field)?;
    let mut rng = Generator(seed | 1);
    let rhs: Vec<_> = b.iter().map(|&x| field.reducer.reduce_u64(x)).collect();
    let mut residual = rhs.clone();
    let mut solution = vec![0; n];
    let mut bound = n;
    let mut random_left = trials.max(1);

    while let Some(j) = residual.iter().position(|&x| x != 0) {
        let mut u = if random_left > 0 {
            random_left -= 1;
            rng.vector(n, field)
        } else {
            vec![0; n]
        };
        expose(&mut u, &residual, j, field);
        let Projection { poly, evaluation } = csr.project(&u, &residual, bound, csr.grain)?;
        let degree = poly.len() - 1;
        if degree == 0 {
            return None;
        }
        bound = bound.checked_sub(degree)?;
        let inv = field.inv(poly[0])?;
        let eval = match evaluation {
            | Some(value) => value,
            | None => csr.evaluate(&poly, &residual, csr.grain)?,
        };
        // r = b - A x. For f = c + t q, x' = x - q(A)r/c gives
        // r' = f(A)r/c, so the remaining degree drops by deg(f).
        for i in 0..n {
            solution[i] = field.sub_mod(solution[i], field.mul_mod(inv, eval.tail[i]));
            residual[i] = field.mul_mod(inv, eval.value[i]);
        }
    }
    checkpoint().ok()?;
    let mut direct = field;
    (matrix.matvec(&mut direct, &solution)? == rhs).then_some(solution)
}

/// Grow the set of proved zero rows of R = M(A). If row i vanishes, then
/// `0 = (R A)_i = (A R)_i`. A single remaining neighbor j with `a_ij != 0`
/// therefore also has `R_j = 0`. Counts and XOR of the unseen column indices
/// process every stored edge at most once over the entire completion.
struct ZeroRows {
    known: Vec<bool>,
    incoming: Vec<Vec<usize>>,
    unseen: Vec<usize>,
    last: Vec<usize>,
    stack: Vec<usize>,
}

impl ZeroRows {
    fn new(csr: &Csr) -> Self {
        let n = csr.ptr.len() - 1;
        let mut incoming = vec![Vec::new(); n];
        let mut unseen = vec![0; n];
        let mut last = vec![0; n];
        for i in 0..n {
            for &j in &csr.cols[csr.ptr[i]..csr.ptr[i + 1]] {
                incoming[j].push(i);
                unseen[i] += 1;
                last[i] ^= j;
            }
        }
        Self {
            known: vec![false; n],
            incoming,
            unseen,
            last,
            stack: Vec::new(),
        }
    }

    fn certify(
        &mut self,
        row: usize,
    ) {
        self.stack.push(row);
        while let Some(j) = self.stack.pop() {
            if self.known[j] {
                continue;
            }
            self.known[j] = true;
            for &i in &self.incoming[j] {
                self.unseen[i] -= 1;
                self.last[i] ^= j;
                if self.known[i] && self.unseen[i] == 1 {
                    self.stack.push(self.last[i]);
                }
            }
            if self.unseen[j] == 1 {
                self.stack.push(self.last[j]);
            }
        }
    }
}

/// A sparse row times a matrix polynomial, with a touched-column accumulator.
/// In particular a diagonal matrix takes O(n deg M) certification work,
/// rather than starting n dense Krylov chains. MAX is not a reduced residue.
struct Row {
    entries: Vec<(usize, u64)>,
    source: Vec<(usize, u64)>,
    sums: Vec<u64>,
    touched: Vec<usize>,
}

impl Row {
    fn new(n: usize) -> Self {
        Self {
            entries: Vec::new(),
            source: Vec::new(),
            sums: vec![u64::MAX; n],
            touched: Vec::new(),
        }
    }

    fn add(
        &mut self,
        j: usize,
        term: u64,
        field: Gfp,
    ) {
        if self.sums[j] == u64::MAX {
            self.touched.push(j);
            self.sums[j] = term;
        } else {
            self.sums[j] = field.add_mod(self.sums[j], term);
        }
    }

    fn apply(
        &mut self,
        csr: &Csr,
        poly: &[u64],
    ) -> Option<()> {
        self.source.clone_from(&self.entries);
        for &c in poly[..poly.len() - 1].iter().rev() {
            checkpoint().ok()?;
            for k in 0..self.entries.len() {
                let (i, x) = self.entries[k];
                for pos in csr.ptr[i]..csr.ptr[i + 1] {
                    let term = csr.mont.map_or(x, |m| m.mul_mont(x, csr.values[pos]));
                    self.add(csr.cols[pos], term, csr.field);
                }
            }
            if c != 0 {
                for k in 0..self.source.len() {
                    let (i, x) = self.source[k];
                    self.add(i, csr.field.mul_mod(c, x), csr.field);
                }
            }
            self.entries.clear();
            for j in self.touched.drain(..) {
                let x = std::mem::replace(&mut self.sums[j], u64::MAX);
                if x != 0 {
                    self.entries.push((j, x));
                }
            }
        }
        Some(())
    }
}

/// M divides `μ_A`. For a nonzero row `r = e_i^T M(A)` choose `r_j != 0`.
/// The sequence `r A^k e_j` has a nonzero first moment and is annihilated
/// by `μ_A` / M. Its minimal polynomial f therefore satisfies 1 <= deg f
/// <= n - deg M and M f divides `μ_A`. Previously verified rows remain
/// zero after every such multiplication. No rank or separability assumption.
fn complete(
    csr: &Csr,
    mut poly: Vec<u64>,
) -> Option<Vec<u64>> {
    let n = csr.ptr.len() - 1;
    let mut zeros = ZeroRows::new(csr);
    let mut row = Row::new(n);
    for i in 0..n {
        if zeros.known[i] {
            continue;
        }
        row.entries.push((i, 1));
        row.apply(csr, &poly)?;
        while let Some(&(j, _)) = row.entries.first() {
            let mut u = vec![0; n];
            for &(k, value) in &row.entries {
                u[k] = value;
            }
            let mut v = vec![0; n];
            v[j] = 1;
            let bound = n + 1 - poly.len();
            let factor = csr.project(&u, &v, bound, csr.grain)?.poly;
            if factor.len() <= 1 || factor.len() > bound + 1 {
                return None;
            }
            poly = poly_mul(&poly, &factor, csr.field);
            if poly.len() == n + 1 {
                return Some(poly);
            }
            row.apply(csr, &factor)?;
        }
        zeros.certify(i);
    }
    Some(poly)
}

pub(super) fn minpoly(
    matrix: &SparseMat<u64>,
    field: Gfp,
    trials: usize,
    seed: u64,
) -> Option<Vec<u64>> {
    let csr = Csr::new(matrix, field)?;
    let n = matrix.rows;
    if n == 0 {
        return Some(vec![1]);
    }
    let mut generator = Generator(seed | 1);
    let mut poly = vec![1];
    let mut remaining = trials.max(1);
    let work = n.saturating_mul(csr.cols.len().saturating_add(n));
    while remaining > 0 {
        // Keep only one pair of dense vectors per concurrent probe. Disable
        // nested row splits while the outer trial loop occupies the pool.
        let width = if should_split_work(remaining, work) {
            remaining.min(effective_threads())
        } else {
            1
        };
        let probes: Vec<_> = (0..width)
            .map(|_| {
                let mut u = generator.vector(n, field);
                let mut v = generator.vector(n, field);
                let j = v.iter().position(|&x| x != 0).unwrap_or_else(|| {
                    v[0] = 1;
                    0
                });
                expose(&mut u, &v, j, field);
                (u, v)
            })
            .collect();
        let grain = if width > 1 {
            usize::MAX
        } else {
            csr.grain
        };
        let factors = par::try_map_indexed(width, 2, |index| {
            let (u, v) = &probes[index];
            csr.project(u, v, n, grain)
                .map(|result| result.poly)
                .ok_or(())
        })
        .ok()?;
        let previous = poly.len();
        for factor in factors {
            poly = poly_lcm(&poly, &factor, field);
            if poly.len() == n + 1 {
                return Some(poly);
            }
        }
        // Once a wave adds nothing, target the missing factors directly.
        if poly.len() == previous {
            break;
        }
        remaining -= width;
    }
    complete(&csr, poly)
}
