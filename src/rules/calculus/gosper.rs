//! Gosper's algorithm: indefinite summation of hypergeometric terms.
//!
//! A term `t(k)` is hypergeometric when `t(k+1)/t(k)` is a rational
//! function of `k` — polynomials, powers `c^k`, factorials, binomial
//! coefficients and their products and quotients all are. Gosper's
//! algorithm decides whether such a term has a hypergeometric
//! antidifference `T(k)` with `T(k+1) - T(k) = t(k)` and finds it; then
//! `Σ_{k=a}^{b} t(k) = T(b+1) - T(a)` in closed form.
//!
//! The ratio is written `c A(k)/B(k)` with `A, B` over the rationals and a
//! constant `c` that may be symbolic. Gosper's normal form
//! `A/B = p(k+1)/p(k) · q(k)/r(k+1)` (with `q(k)` and `r(k+j)` coprime for
//! every `j ≥ 1`) reduces the problem to a polynomial solution `f` of
//! `c q(k) f(k+1) - r(k) f(k) = p(k)`; the linear system for its
//! coefficients is solved exactly over `Q(c)`. Comparing leading
//! coefficients gives at most two candidate degrees, including the case
//! where the first two leading coefficients cancel. The search keeps shifts
//! through 48 and polynomial degrees through `min(deg p + 24, 32)`. Probe
//! batches for larger polynomials can check independent shifts on the active
//! CPU pool. The result is checked numerically before it is returned.

use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::One;
use num_traits::Signed;
use num_traits::ToPrimitive;
use num_traits::Zero;

use super::SummationCertificate;
use super::SummationObstructionReason;

use crate::graph::Cx;
use crate::graph::Env;
use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::op::core;
use crate::rules::poly::best;
use crate::rules::poly::galois::taylor_shift;
use crate::rules::poly::ratio;
use crate::rules::poly::repr::Gens;
use crate::rules::poly::repr::Limits;
use crate::rules::poly::repr::Poly;
use crate::rules::poly::univariate;
use crate::rules::poly::univariate::QPoly;

/// Largest shift tried when bringing the ratio into Gosper form.
const MAX_SHIFT: i64 = 48;
/// Largest degree tried for the polynomial `f`.
const MAX_DEGREE: usize = 24;

fn q(v: i64) -> BigRational {
    BigRational::from_integer(BigInt::from(v))
}

fn trim(mut p: QPoly) -> QPoly {
    while p.last().is_some_and(Zero::is_zero) {
        p.pop();
    }
    p
}

/// The rational content `gcd(numerators) / lcm(denominators)` of a
/// polynomial with rational coefficients; zero for the zero polynomial.
fn content_of(p: &[BigRational]) -> BigRational {
    if p.is_empty() {
        return BigRational::zero();
    }
    let denominator = p.iter().fold(BigInt::one(), |acc, c| acc.lcm(c.denom()));
    let scale = BigRational::from_integer(denominator.clone());
    let numerator = p
        .iter()
        .fold(BigInt::zero(), |acc, c| acc.gcd(&(c * &scale).to_integer()));
    BigRational::new(numerator, denominator)
}

/// `P(k + s)`.
fn shift(
    p: &[BigRational],
    s: i64,
) -> QPoly {
    trim(taylor_shift(p, &q(s)))
}

/// A rational function of one parameter γ over `Q`: numerator and
/// denominator in `Q[γ]`.
#[derive(Clone, Debug, PartialEq)]
pub(super) struct Frac {
    pub(super) n: QPoly,
    pub(super) d: QPoly,
}

impl Frac {
    pub(super) fn zero() -> Self {
        Self {
            n: Vec::new(),
            d: vec![BigRational::one()],
        }
    }

    pub(super) fn poly(p: QPoly) -> Self {
        Self {
            n: trim(p),
            d: vec![BigRational::one()],
        }
    }

    pub(super) const fn is_zero(&self) -> bool {
        self.n.is_empty()
    }

    pub(super) fn reduce(self) -> Self {
        if self.n.is_empty() {
            return Self::zero();
        }
        let g = univariate::gcd(&self.n, &self.d);
        let (Some((n, _)), Some((d, _))) = (
            univariate::divrem(&self.n, &g),
            univariate::divrem(&self.d, &g),
        ) else {
            return self;
        };
        // Make the denominator monic.
        let lead = d.last().cloned().unwrap_or_else(BigRational::one);
        let mut n: QPoly = n.iter().map(|c| c / &lead).collect();
        let mut d: QPoly = d.iter().map(|c| c / &lead).collect();
        // Keep the scalar content of the denominator small: exact field
        // elimination otherwise multiplies the coefficient sizes by the
        // content of each denominator at every step.
        let content = content_of(&d);
        if !content.is_zero() {
            let inverse = content.recip();
            n = n.iter().map(|c| c * &inverse).collect();
            d = d.iter().map(|c| c * &inverse).collect();
        }
        Self { n, d }
    }

    pub(super) fn sub(
        &self,
        o: &Self,
    ) -> Self {
        let n = univariate::sub(
            &univariate::mul(&self.n, &o.d),
            &univariate::mul(&o.n, &self.d),
        );
        Self {
            n,
            d: univariate::mul(&self.d, &o.d),
        }
        .reduce()
    }

    pub(super) fn mul(
        &self,
        o: &Self,
    ) -> Self {
        Self {
            n: univariate::mul(&self.n, &o.n),
            d: univariate::mul(&self.d, &o.d),
        }
        .reduce()
    }

    pub(super) fn div(
        &self,
        o: &Self,
    ) -> Option<Self> {
        if o.is_zero() {
            return None;
        }
        Some(
            Self {
                n: univariate::mul(&self.n, &o.d),
                d: univariate::mul(&self.d, &o.n),
            }
            .reduce(),
        )
    }
}

/// A solution of `rows · x = rhs` over `Q(γ)` (free unknowns set to 0),
/// or `None` if the system is inconsistent.
pub(super) fn solve(
    mut rows: Vec<Vec<Frac>>,
    mut rhs: Vec<Frac>,
    n: usize,
) -> Option<Vec<Frac>> {
    let m = rows.len();
    let mut pivots = Vec::new();
    let mut row = 0;
    for col in 0..n {
        let Some(p) = (row..m).find(|&r| !rows[r][col].is_zero()) else {
            continue;
        };
        rows.swap(row, p);
        rhs.swap(row, p);
        for r in 0..m {
            if r == row || rows[r][col].is_zero() {
                continue;
            }
            let factor = rows[r][col].div(&rows[row][col])?;
            #[allow(clippy::needless_range_loop, reason = "intentional lint suppression")]
            // index is used for more than one array / arithmetic; iterator form would not be clearer
            for c in col..n {
                let delta = factor.mul(&rows[row][c]);
                rows[r][c] = rows[r][c].sub(&delta);
            }
            let delta = factor.mul(&rhs[row]);
            rhs[r] = rhs[r].sub(&delta);
        }
        pivots.push((row, col));
        row += 1;
        if row == m {
            break;
        }
    }
    if rhs[row..].iter().any(|v| !v.is_zero()) {
        return None;
    }
    let mut x = vec![Frac::zero(); n];
    for &(r, c) in &pivots {
        x[c] = rhs[r].div(&rows[r][c])?;
    }
    Some(x)
}

/// The ratio `t(k+1)/t(k)` as `(c, A, B)`: `c` free of `k`, `A`, `B` over
/// `Q` with `B` monic.
fn hypergeometric_ratio(
    cx: &mut Cx<'_>,
    t: NodeId,
    k: NodeId,
) -> Option<(NodeId, QPoly, QPoly)> {
    let symbol = cx.graph.symbol_of(k)?;
    let one = cx.graph.int(1);
    let next_index = cx.graph.node(core::ADD, &[k, one]);
    let next = cx.graph.substitute(t, k, next_index);
    let minus_one = cx.graph.int(-1);
    let inverse = cx.graph.node(core::POW, &[t, minus_one]);
    let quotient = cx.graph.node(core::MUL, &[next, inverse]);
    let rho = cx.simplify(quotient);
    let graph = &mut *cx.graph;
    let mut gens = Gens::default();
    let gk = gens.index(graph, k);
    let fraction = ratio(
        graph,
        &mut gens,
        rho,
        Limits {
            terms: 256,
            exponent: 32,
        },
    )?;
    for g in fraction
        .numer
        .support()
        .into_iter()
        .chain(fraction.denom.support())
    {
        if g != gk
            && gens
                .node(g)
                .is_some_and(|n| graph.depends_on(graph.find(n), symbol))
        {
            return None;
        }
    }
    // Each side: a parameter-only leading coefficient times a polynomial
    // over Q in k.
    let split = |p: &Poly| -> Option<(Poly, QPoly)> {
        let coefficients = p.coefficients_in(gk);
        let lead = coefficients.iter().rev().find(|c| !c.is_zero())?.clone();
        let mut out = Vec::with_capacity(coefficients.len());
        for c in &coefficients {
            if c.is_zero() {
                out.push(BigRational::zero());
                continue;
            }
            let quotient = c.div_exact(&lead, 64)?;
            out.push(quotient.as_constant()?.to_rational()?);
        }
        Some((lead, trim(out)))
    };
    let (lead_n, a) = split(&fraction.numer)?;
    let (lead_d, b) = split(&fraction.denom)?;
    let top = crate::rules::poly::repr::to_term(graph, &gens, &lead_n);
    let bottom = crate::rules::poly::repr::to_term(graph, &gens, &lead_d);
    let inverse = graph.node(core::POW, &[bottom, minus_one]);
    let c = graph.node(core::MUL, &[top, inverse]);
    let c = cx.simplify(c);
    Some((c, a, b))
}

/// A hypergeometric antidifference of `t` in `k`: `T` with
/// `T(k+1) - T(k) = t(k)`, if one exists.
///
/// The index is an integer; with `nonnegative` it is also known to be
/// at least zero (sums from a non-negative lower limit), which lets
/// factorial and binomial ratios simplify.
pub fn antidifference(
    cx: &mut Cx<'_>,
    t: NodeId,
    k: NodeId,
    nonnegative: bool,
) -> Option<NodeId> {
    let t = best(cx.graph, t)?;
    // Work with a fresh index that carries what is known about it.
    let fresh = cx.graph.interner_mut().fresh_symbol("k");
    let facts = if nonnegative {
        crate::graph::Facts::INTEGER | crate::graph::Facts::NONNEGATIVE
    } else {
        crate::graph::Facts::INTEGER
    };
    cx.graph.assume(fresh, facts);
    let index = cx.graph.symbol_node(fresh);
    let local = cx.graph.substitute(t, k, index);
    let found = gosper(cx, local, index)?;
    Some(cx.graph.substitute(found, index, k))
}

fn gosper(
    cx: &mut Cx<'_>,
    t: NodeId,
    k: NodeId,
) -> Option<NodeId> {
    let (c, a, b) = hypergeometric_ratio(cx, t, k)?;
    if a.is_empty() || b.is_empty() {
        return None;
    }
    // A rational c is absorbed into q; a symbolic one becomes γ.
    let c_rational = cx.graph.number_of(c).and_then(Number::to_rational);
    let (mut qk, mut rk, mut pk): (QPoly, QPoly, QPoly) =
        (a, shift(&b, -1), vec![BigRational::one()]);
    // Gosper form: remove common factors of q(k) and r(k + j), j ≥ 1.
    while let Some((j, g)) = shift_factor_exact(&qk, &rk) {
        qk = univariate::divrem(&qk, &g)?.0;
        rk = univariate::divrem(&rk, &shift(&g, -j))?.0;
        for i in 1..j {
            pk = univariate::mul(&pk, &shift(&g, -i));
        }
    }
    // c q(k) f(k+1) - r(k) f(k) = p(k), f of degree d over Q(γ).
    let gamma: QPoly = match &c_rational {
        | Some(value) => vec![value.clone()],
        | None => vec![BigRational::zero(), BigRational::one()],
    };
    let degree_p = pk.len().saturating_sub(1);
    let f = candidate_degrees(&qk, &rk, c_rational.as_ref(), degree_p)
        .into_iter()
        .find_map(|degree| solve_degree(&qk, &rk, &pk, &gamma, degree))?;
    // T(k) = r(k) f(k) / p(k) · t(k), with γ = c.
    let graph = &mut *cx.graph;
    let from_q = |graph: &mut Graph, p: &[BigRational], x: NodeId| -> NodeId {
        let terms: Vec<NodeId> = p
            .iter()
            .enumerate()
            .filter(|(_, c)| !c.is_zero())
            .map(|(i, c)| {
                let coefficient = graph.num(Number::rat(c.clone()));
                let e = graph.int(i64::try_from(i).unwrap_or(0));
                let power = graph.node(core::POW, &[x, e]);
                graph.node(core::MUL, &[coefficient, power])
            })
            .collect();
        match terms.as_slice() {
            | [] => graph.int(0),
            | [only] => *only,
            | _ => graph.node(core::ADD, &terms),
        }
    };
    let mut f_terms = Vec::with_capacity(f.len());
    for (i, coefficient) in f.iter().enumerate() {
        if coefficient.is_zero() {
            continue;
        }
        let numerator = from_q(graph, &coefficient.n, c);
        let denominator = from_q(graph, &coefficient.d, c);
        let minus = minus_one(graph);
        let inverse = graph.node(core::POW, &[denominator, minus]);
        let e = graph.int(i64::try_from(i).unwrap_or(0));
        let power = graph.node(core::POW, &[k, e]);
        f_terms.push(graph.node(core::MUL, &[numerator, inverse, power]));
    }
    let f_term = match f_terms.as_slice() {
        | [] => graph.int(0),
        | [only] => *only,
        | _ => graph.node(core::ADD, &f_terms),
    };
    let r_term = from_q(graph, &rk, k);
    let p_term = from_q(graph, &pk, k);
    let minus = minus_one(graph);
    let p_inverse = graph.node(core::POW, &[p_term, minus]);
    let big_t = graph.node(core::MUL, &[r_term, f_term, p_inverse, t]);
    let big_t = cx.simplify(big_t);
    verified(cx, big_t, t, k).then_some(big_t)
}

fn shift_factor(
    qk: &[BigRational],
    rk: &[BigRational],
) -> Option<(i64, QPoly)> {
    const BATCH: usize = 8;
    if qk.len() < 2 || rk.len() < 2 {
        return None;
    }
    let factor_at = |j| {
        let g = univariate::gcd(qk, &shift(rk, j));
        (g.len() > 1).then_some((j, g))
    };
    if qk.len().min(rk.len()) < 8 {
        return (1..=MAX_SHIFT).find_map(factor_at);
    }

    // Small shifts are common. Probe them in order before parallel batches.
    if let Some(found) = (1..=4).find_map(factor_at) {
        return Some(found);
    }
    if !crate::execution::should_split(BATCH, BATCH) {
        return (5..=MAX_SHIFT).find_map(factor_at);
    }
    for start in (5..=MAX_SHIFT).step_by(BATCH) {
        let batch_len = BATCH.min(usize::try_from(MAX_SHIFT + 1 - start).ok()?);
        let factors = crate::kernels::par::map_indexed(batch_len, 4, |index| {
            factor_at(start + i64::try_from(index).ok()?)
        });
        if let Some(found) = factors.into_iter().flatten().next() {
            return Some(found);
        }
    }
    None
}

fn interpolate_q(
    xs: &[BigRational],
    ys: &[BigRational],
) -> QPoly {
    let mut c = ys.to_vec();
    for j in 1..xs.len() {
        for i in (j..xs.len()).rev() {
            let step = &xs[i] - &xs[i - j];
            c[i] = (&c[i] - &c[i - 1]) / step;
        }
    }
    let Some(last) = c.last() else {
        return Vec::new();
    };
    let mut p = vec![last.clone()];
    for i in (0..xs.len().saturating_sub(1)).rev() {
        let factor = vec![-xs[i].clone(), BigRational::one()];
        p = univariate::add(&univariate::mul(&p, &factor), std::slice::from_ref(&c[i]));
    }
    trim(p)
}

/// Finds all non-negative integer shifts `h >= 0` where `gcd(a(k), b(k + h))`
/// is non-constant, using the resultant `Res_k(a(k), b(k + h))`.
fn shift_roots_ge(
    a: &[BigRational],
    b: &[BigRational],
    min_h: i64,
) -> Option<Vec<i64>> {
    let a = trim(a.to_vec());
    let b = trim(b.to_vec());
    if a.len() < 2 || b.len() < 2 {
        return Some(Vec::new());
    }
    let deg_a = a.len() - 1;
    let deg_b = b.len() - 1;
    let count = deg_a.checked_mul(deg_b)?.checked_add(1)?;
    let mut xs = Vec::with_capacity(count);
    let mut ys = Vec::with_capacity(count);
    let mut roots = Vec::new();
    for idx in 0..count {
        let h = min_h.checked_add(i64::try_from(idx).ok()?)?;
        let val = univariate::resultant(&a, &shift(&b, h))?;
        if val.is_zero() {
            roots.push(h);
        }
        xs.push(q(h));
        ys.push(val);
    }
    let res_poly = interpolate_q(&xs, &ys);
    if !res_poly.is_empty() {
        for root in univariate::rational_roots(&res_poly) {
            if root.is_integer()
                && let Some(h) = root.to_integer().to_i64()
                && h >= min_h
            {
                roots.push(h);
            }
        }
    }
    roots.sort_unstable();
    roots.dedup();
    Some(roots)
}

fn shift_factor_exact(
    qk: &[BigRational],
    rk: &[BigRational],
) -> Option<(i64, QPoly)> {
    if let Some(found) = shift_factor(qk, rk) {
        return Some(found);
    }
    let roots = shift_roots_ge(qk, rk, MAX_SHIFT + 1)?;
    for j in roots {
        let g = univariate::gcd(qk, &shift(rk, j));
        if g.len() > 1 {
            return Some((j, g));
        }
    }
    None
}

/// Normalizes a rational ratio `num(k) / den(k)` into a Gosper triple
/// `(a, b, c)` over `Q[k]` such that `num(k)/den(k) = (a(k)/b(k)) * (c(k+1)/c(k))`
/// and `gcd(a(k), b(k + h)) = 1` for all integers `h >= 0`.
#[must_use]
pub fn normalize_gosper_triple(
    num: &[BigRational],
    den: &[BigRational],
) -> Option<(QPoly, QPoly, QPoly)> {
    let mut a = trim(num.to_vec());
    let mut b = trim(den.to_vec());
    if a.is_empty() || b.is_empty() {
        return None;
    }
    let mut c = vec![BigRational::one()];
    let g0 = univariate::gcd(&a, &b);
    if g0.len() > 1 {
        a = univariate::divrem(&a, &g0)?.0;
        b = univariate::divrem(&b, &g0)?.0;
    }
    loop {
        let roots = shift_roots_ge(&a, &b, 1)?;
        let Some((h, g)) = roots.into_iter().find_map(|h| {
            let g = univariate::gcd(&a, &shift(&b, h));
            (g.len() > 1).then_some((h, g))
        }) else {
            break;
        };
        a = univariate::divrem(&a, &g)?.0;
        b = univariate::divrem(&b, &shift(&g, -h))?.0;
        for i in 1..=h {
            c = univariate::mul(&c, &shift(&g, -i));
        }
    }
    Some((trim(a), trim(b), trim(c)))
}

/// Exact upper bound on `deg(x)` for any polynomial solution `x(k)` of
/// `a(k) * x(k + 1) - b(k - 1) * x(k) = c(k)` with `a, b, c` nonzero.
/// Returns `None` when no non-negative degree is possible.
#[must_use]
pub fn exact_degree_bound(
    a: &[BigRational],
    b: &[BigRational],
    c: &[BigRational],
) -> Option<usize> {
    let a = trim(a.to_vec());
    let b = trim(b.to_vec());
    let c = trim(c.to_vec());
    if a.is_empty() || b.is_empty() || c.is_empty() {
        return None;
    }
    let deg_a = a.len() - 1;
    let deg_b = b.len() - 1;
    let deg_c = c.len() - 1;
    let l = deg_a.max(deg_b);
    let lead_a = &a[deg_a];
    let lead_b = &b[deg_b];
    if deg_a != deg_b || lead_a != lead_b {
        return deg_c.checked_sub(l);
    }
    if l == 0 {
        return Some(deg_c + 1);
    }
    let b_prev = shift(&b, -1);
    let alpha_prev = &a[l - 1];
    let beta_prev = b_prev.get(l - 1).cloned().unwrap_or_else(BigRational::zero);
    let mut best = deg_c.checked_add(1).and_then(|v| v.checked_sub(l));
    let resonance = (beta_prev - alpha_prev) / lead_a;
    if resonance.is_integer()
        && !resonance.is_negative()
        && let Some(r_deg) = resonance.to_integer().to_usize()
    {
        best = Some(best.map_or(r_deg, |d0| d0.max(r_deg)));
    }
    best
}

/// Builds the linear system `A * coeff(x) = rhs` for `a(k) x(k+1) - b(k-1) x(k) = c(k)`
/// with `deg(x) <= degree`.
fn gosper_linear_system(
    a: &[BigRational],
    b: &[BigRational],
    c: &[BigRational],
    degree: usize,
) -> (Vec<Vec<BigRational>>, Vec<BigRational>) {
    let b_prev = shift(b, -1);
    let unknowns = degree + 1;
    let num_rows = (a.len().max(b_prev.len()) + degree).max(c.len());
    let mut rows = vec![vec![BigRational::zero(); unknowns]; num_rows];
    let mut rhs = vec![BigRational::zero(); num_rows];
    for (m, val) in c.iter().enumerate() {
        rhs[m] = val.clone();
    }
    let mut shifted = vec![BigRational::one()];
    for i in 0..unknowns {
        if i > 0 {
            shifted.push(BigRational::zero());
            for m in (1..=i).rev() {
                shifted[m] = &shifted[m] + &shifted[m - 1];
            }
        }
        let left = univariate::mul(a, &shifted);
        for (m, coeff) in left.iter().enumerate() {
            rows[m][i] += coeff;
        }
        for (m, coeff) in b_prev.iter().enumerate() {
            rows[m + i][i] -= coeff;
        }
    }
    (rows, rhs)
}

/// Solves `A * x = rhs` over `Q`. Returns `Ok(x)` if consistent, or
/// `Err(dual_vector)` with `A^T * v = 0` and `rhs . v != 0` if inconsistent.
fn solve_q_with_dual(
    mut rows: Vec<Vec<BigRational>>,
    mut rhs: Vec<BigRational>,
    unknowns: usize,
) -> Result<QPoly, Vec<BigRational>> {
    let m = rows.len();
    let mut transform = vec![vec![BigRational::zero(); m]; m];
    for (i, row) in transform.iter_mut().enumerate() {
        row[i] = BigRational::one();
    }
    let mut pivots = Vec::new();
    let mut rank = 0;
    for col in 0..unknowns {
        let Some(p) = (rank..m).find(|&r| !rows[r][col].is_zero()) else {
            continue;
        };
        rows.swap(rank, p);
        rhs.swap(rank, p);
        transform.swap(rank, p);
        for r in 0..m {
            if r == rank || rows[r][col].is_zero() {
                continue;
            }
            let factor = &rows[r][col] / &rows[rank][col];
            #[allow(
                clippy::needless_range_loop,
                reason = "simultaneous column update across rows[r] and rows[rank]"
            )]
            for c in col..unknowns {
                let delta = &factor * &rows[rank][c];
                rows[r][c] -= delta;
            }
            let rhs_delta = &factor * &rhs[rank];
            rhs[r] -= rhs_delta;
            #[allow(
                clippy::needless_range_loop,
                reason = "simultaneous row-operation tracking in transform matrix"
            )]
            for k in 0..m {
                let t_delta = &factor * &transform[rank][k];
                transform[r][k] -= t_delta;
            }
        }
        pivots.push((rank, col));
        rank += 1;
        if rank == m {
            break;
        }
    }
    if let Some(inconsistent_row) = (rank..m).find(|&r| !rhs[r].is_zero()) {
        return Err(transform[inconsistent_row].clone());
    }
    let mut x = vec![BigRational::zero(); unknowns];
    for &(r, col) in &pivots {
        x[col] = &rhs[r] / &rows[r][col];
    }
    Ok(trim(x))
}

/// Certifies whether a hypergeometric term with rational shift ratio
/// `t(k + 1) / t(k) = num(k) / den(k)` over `Q(k)` is Gosper-summable,
/// returning either `GosperIdentity` or `GosperObstruction`.
///
/// # Errors
/// Returns an error if `num` or `den` is the zero polynomial or normalization fails.
pub fn gosper_certify_ratio(
    num: &[BigRational],
    den: &[BigRational],
) -> Result<SummationCertificate, String> {
    let (a, b, c) = normalize_gosper_triple(num, den)
        .ok_or_else(|| "cannot normalize zero or degenerate hypergeometric ratio".to_owned())?;
    let Some(degree_bound) = exact_degree_bound(&a, &b, &c) else {
        return Ok(SummationCertificate::GosperObstruction {
            a,
            b,
            c,
            degree_bound: None,
            dual_vector: Vec::new(),
            reason: SummationObstructionReason::NegativeDegreeBound,
        });
    };
    let (rows, rhs) = gosper_linear_system(&a, &b, &c, degree_bound);
    match solve_q_with_dual(rows, rhs, degree_bound + 1) {
        | Ok(x) => Ok(SummationCertificate::GosperIdentity { a, b, c, x }),
        | Err(dual_vector) => {
            Ok(SummationCertificate::GosperObstruction {
                a,
                b,
                c,
                degree_bound: Some(degree_bound),
                dual_vector,
                reason: SummationObstructionReason::InconsistentGosperSystem,
            })
        },
    }
}

/// Runs Gosper's decision procedure on a graph term `t(k)` whose shift ratio
/// `t(k + 1) / t(k)` lies in `Q(k)`, returning a verified [`SummationCertificate`].
pub fn certify_gosper(
    cx: &mut Cx<'_>,
    t: NodeId,
    k: NodeId,
    nonnegative: bool,
) -> Option<SummationCertificate> {
    let t = best(cx.graph, t)?;
    let fresh = cx.graph.interner_mut().fresh_symbol("k");
    let facts = if nonnegative {
        crate::graph::Facts::INTEGER | crate::graph::Facts::NONNEGATIVE
    } else {
        crate::graph::Facts::INTEGER
    };
    cx.graph.assume(fresh, facts);
    let index = cx.graph.symbol_node(fresh);
    let local = cx.graph.substitute(t, k, index);
    let (c_node, a_poly, b_poly) = hypergeometric_ratio(cx, local, index)?;
    let c_rat = cx.graph.number_of(c_node).and_then(Number::to_rational)?;
    let num: QPoly = a_poly.into_iter().map(|coeff| coeff * &c_rat).collect();
    let cert = gosper_certify_ratio(&num, &b_poly).ok()?;
    cert.verify().ok()?;
    Some(cert)
}

pub(super) fn verify_gosper_identity(
    a: &[BigRational],
    b: &[BigRational],
    c: &[BigRational],
    x: &[BigRational],
) -> Result<(), String> {
    let a_trim = trim(a.to_vec());
    let b_trim = trim(b.to_vec());
    let c_trim = trim(c.to_vec());
    if a_trim.is_empty() || b_trim.is_empty() || c_trim.is_empty() {
        return Err("Gosper triple polynomials must be nonzero".to_owned());
    }
    let lhs = univariate::sub(
        &univariate::mul(&a_trim, &shift(x, 1)),
        &univariate::mul(&shift(&b_trim, -1), x),
    );
    if trim(lhs) != c_trim {
        return Err("Gosper identity a(k)*x(k+1) - b(k-1)*x(k) == c(k) failed".to_owned());
    }
    Ok(())
}

pub(super) fn verify_gosper_obstruction(
    a: &[BigRational],
    b: &[BigRational],
    c: &[BigRational],
    degree_bound: Option<usize>,
    dual_vector: &[BigRational],
    reason: SummationObstructionReason,
) -> Result<(), String> {
    let a_trim = trim(a.to_vec());
    let b_trim = trim(b.to_vec());
    let c_trim = trim(c.to_vec());
    if a_trim.is_empty() || b_trim.is_empty() || c_trim.is_empty() {
        return Err("Gosper obstruction triple polynomials must be nonzero".to_owned());
    }
    let bad_shifts = shift_roots_ge(&a_trim, &b_trim, 0)
        .ok_or_else(|| "failed to compute resultant for Gosper normalization check".to_owned())?;
    if !bad_shifts.is_empty() {
        return Err(format!(
            "Gosper triple is not normalized: gcd(a(k), b(k+h)) != 1 at h = {:?}",
            bad_shifts
        ));
    }
    let expected_bound = exact_degree_bound(&a_trim, &b_trim, &c_trim);
    if degree_bound != expected_bound {
        return Err(format!(
            "Gosper degree bound mismatch: claimed {:?}, expected {:?}",
            degree_bound, expected_bound
        ));
    }
    match degree_bound {
        | None => {
            if reason != SummationObstructionReason::NegativeDegreeBound {
                return Err("expected NegativeDegreeBound reason for None degree bound".to_owned());
            }
            Ok(())
        },
        | Some(deg) => {
            if reason != SummationObstructionReason::InconsistentGosperSystem {
                return Err(
                    "expected InconsistentGosperSystem reason for non-negative degree bound"
                        .to_owned(),
                );
            }
            let (rows, rhs) = gosper_linear_system(&a_trim, &b_trim, &c_trim, deg);
            if dual_vector.len() != rows.len() {
                return Err(format!(
                    "dual vector length {} does not match system row count {}",
                    dual_vector.len(),
                    rows.len()
                ));
            }
            let unknowns = deg + 1;
            for col in 0..unknowns {
                let mut dot = BigRational::zero();
                for (r, row) in rows.iter().enumerate() {
                    dot += &row[col] * &dual_vector[r];
                }
                if !dot.is_zero() {
                    return Err(format!(
                        "dual vector fails A^T v == 0 at column {col}: {dot}"
                    ));
                }
            }
            let mut rhs_dot = BigRational::zero();
            for (r, rhs_val) in rhs.iter().enumerate() {
                rhs_dot += rhs_val * &dual_vector[r];
            }
            if rhs_dot.is_zero() {
                return Err("dual vector fails rhs . v != 0".to_owned());
            }
            Ok(())
        },
    }
}

fn candidate_degrees(
    qk: &[BigRational],
    rk: &[BigRational],
    c: Option<&BigRational>,
    degree_p: usize,
) -> Vec<usize> {
    let (Some((q_lead, q_lower)), Some((r_lead, r_lower))) = (qk.split_last(), rk.split_last())
    else {
        return Vec::new();
    };
    let operator_degree = if c.is_some_and(Zero::is_zero) {
        r_lower.len()
    } else {
        q_lower.len().max(r_lower.len())
    };
    // Leading terms that survive force deg p = operator_degree + d.
    // Matching leading terms lower this degree by one unless
    // r_lead*d + c*q_next - r_next also vanishes.
    let matched = c.filter(|&value| qk.len() == rk.len() && value * q_lead == *r_lead);
    let (nominal, resonance) = matched.map_or_else(
        || (degree_p.checked_sub(operator_degree), None),
        |value| {
            let q_next = q_lower.last().cloned().unwrap_or_else(BigRational::zero);
            let r_next = r_lower.last().cloned().unwrap_or_else(BigRational::zero);
            let d = (r_next - value * q_next) / r_lead;
            let resonance = d.is_integer().then(|| d.to_usize()).flatten();
            (
                degree_p.saturating_add(1).checked_sub(operator_degree),
                resonance,
            )
        },
    );
    let degree_limit = degree_p.saturating_add(MAX_DEGREE).min(MAX_DEGREE + 8);
    let mut degrees: Vec<_> = nominal
        .into_iter()
        .chain(resonance)
        .filter(|&d| d <= degree_limit)
        .collect();
    degrees.sort_unstable();
    degrees.dedup();
    degrees
}

fn solve_degree(
    qk: &[BigRational],
    rk: &[BigRational],
    pk: &[BigRational],
    gamma: &[BigRational],
    degree: usize,
) -> Option<Vec<Frac>> {
    let unknowns = degree + 1;
    let size = (qk.len().max(rk.len()) + degree).max(pk.len());
    let mut rows = vec![vec![Frac::zero(); unknowns]; size];
    let mut rhs = vec![Frac::zero(); size];
    for (m, value) in pk.iter().enumerate() {
        rhs[m] = Frac::poly(vec![value.clone()]);
    }
    let mut shifted = vec![BigRational::one()];
    for i in 0..unknowns {
        // Update (k + 1)^(i - 1) to (k + 1)^i in place.
        if i > 0 {
            shifted.push(BigRational::zero());
            for m in (1..=i).rev() {
                shifted[m] = &shifted[m] + &shifted[m - 1];
            }
        }
        let left = univariate::mul(qk, &shifted);
        for (m, coefficient) in left.iter().enumerate() {
            rows[m][i] = Frac::poly(univariate::mul(gamma, std::slice::from_ref(coefficient)));
        }
        for (m, coefficient) in rk.iter().enumerate() {
            let target = &mut rows[m + i][i];
            *target = Frac::poly(univariate::sub(
                &target.n,
                std::slice::from_ref(coefficient),
            ));
        }
    }
    solve(rows, rhs, unknowns)
}

fn minus_one(graph: &mut Graph) -> NodeId {
    graph.int(-1)
}

/// `T(k+1) - T(k) = t(k)` at a few integer points with generic parameters.
fn verified(
    cx: &mut Cx<'_>,
    big_t: NodeId,
    t: NodeId,
    k: NodeId,
) -> bool {
    let Some(symbol) = cx.graph.symbol_of(k) else {
        return false;
    };
    let graph = &mut *cx.graph;
    let one = graph.int(1);
    let next_index = graph.node(core::ADD, &[k, one]);
    let next = graph.substitute(big_t, k, next_index);
    let minus = graph.int(-1);
    let previous = graph.node(core::MUL, &[minus, big_t]);
    let negated_t = graph.node(core::MUL, &[minus, t]);
    let residual = graph.node(core::ADD, &[next, previous, negated_t]);
    let mut checked = 0;
    for point in 3..9_i32 {
        let mut env = Env::numeric(0.0);
        for &s in graph.free_symbols(graph.find(residual)) {
            env.bind(s, 0.31 + 0.07 * f64::from(s.raw() % 11));
        }
        env.bind(symbol, f64::from(point));
        let (Some(value), Some(scale)) = (graph.eval(residual, &env), graph.eval(t, &env)) else {
            continue;
        };
        if !value.is_finite() || !scale.is_finite() {
            continue;
        }
        if value.abs() > 1e-8 * scale.abs().max(1.0) {
            return false;
        }
        checked += 1;
    }
    checked >= 3
}

#[cfg(test)]
mod tests {
    use super::*;

    fn polynomial(coefficients: &[i64]) -> QPoly {
        coefficients.iter().copied().map(q).collect()
    }

    #[test]
    fn exceptional_degree_survives_two_leading_cancellations() {
        // (k² + 1)(k + 1) - (k² + k + 1)k = 1.
        let qk = polynomial(&[1, 0, 1]);
        let rk = polynomial(&[1, 1, 1]);
        let one = polynomial(&[1]);
        let candidates = candidate_degrees(&qk, &rk, one.first(), 0);
        assert_eq!(candidates, [1]);
        let result = solve_degree(&qk, &rk, &one, &one, candidates[0]).unwrap();
        assert_eq!(result, [Frac::zero(), Frac::poly(one)],);
    }

    #[test]
    fn candidate_degrees_cover_symbolic_and_constant_scales() {
        let qk = polynomial(&[3, 0, 1]);
        let rk = polynomial(&[1, 1, 2]);
        assert_eq!(candidate_degrees(&qk, &rk, None, 4), [2]);
        assert_eq!(candidate_degrees(&qk, &rk, Some(&q(3)), 4), [2]);
        // Matching leading coefficients, with a nonintegral resonance.
        assert_eq!(candidate_degrees(&qk, &rk, Some(&q(2)), 4), [3]);
        assert_eq!(candidate_degrees(&qk, &rk, None, 1), [] as [usize; 0]);
    }

    #[test]
    fn parallel_shift_search_keeps_the_first_common_factor() {
        let build = |roots: &[i64]| {
            roots.iter().fold(polynomial(&[1]), |value, &root| {
                univariate::mul(&value, &polynomial(&[-root, 1]))
            })
        };
        let qk = build(&[1, 100, 200, 300, 400, 500, 600, 700]);
        let rk = build(&[11, 116, 216, 316, 416, 516, 616, 716]);
        let expected = Some((10, polynomial(&[-1, 1])));
        for workers in [1, 4] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(workers)
                .build()
                .unwrap();
            assert_eq!(pool.install(|| shift_factor(&qk, &rk)), expected);
        }
    }

    #[test]
    fn gosper_certify_identities_including_large_shift_and_tamper() {
        // t(k) = k: ratio (k + 1) / k
        let cert_k = gosper_certify_ratio(&polynomial(&[1, 1]), &polynomial(&[0, 1]))
            .expect("gosper_certify_ratio");
        assert!(matches!(
            cert_k,
            SummationCertificate::GosperIdentity { .. }
        ));
        assert_eq!(cert_k.verify(), Ok(()));

        // Tamper x(k) -> verify() must fail (x[0] is in the kernel of Δ for a=b=1, so tamper x[1])
        if let SummationCertificate::GosperIdentity { a, b, c, mut x } = cert_k {
            x[1] += q(1);
            let tampered = SummationCertificate::GosperIdentity { a, b, c, x };
            assert!(tampered.verify().is_err());
        }

        // t(k) = k * k!: ratio (k + 1)^2 / k
        let cert_kkfact = gosper_certify_ratio(&polynomial(&[1, 2, 1]), &polynomial(&[0, 1]))
            .expect("gosper_certify_ratio");
        assert!(matches!(
            cert_kkfact,
            SummationCertificate::GosperIdentity { .. }
        ));
        assert_eq!(cert_kkfact.verify(), Ok(()));

        // t(k) = 1 / (k * (k + 100)): ratio k(k + 100) / ((k + 1)(k + 101))
        // Requires shift h = 99 > MAX_SHIFT (48).
        let num = univariate::mul(&polynomial(&[0, 1]), &polynomial(&[100, 1]));
        let den = univariate::mul(&polynomial(&[1, 1]), &polynomial(&[101, 1]));
        let cert_large_shift = gosper_certify_ratio(&num, &den).expect("gosper_certify_ratio");
        assert!(matches!(
            cert_large_shift,
            SummationCertificate::GosperIdentity { .. }
        ));
        assert_eq!(cert_large_shift.verify(), Ok(()));
    }

    #[test]
    fn gosper_certify_obstructions_and_tamper() {
        // t(k) = 1 / k: ratio k / (k + 1) -> non-summable with degree bound 0 and dual vector.
        let cert_harm = gosper_certify_ratio(&polynomial(&[0, 1]), &polynomial(&[1, 1]))
            .expect("gosper_certify_ratio");
        assert_eq!(cert_harm.verify(), Ok(()));
        let SummationCertificate::GosperObstruction {
            a,
            b,
            c,
            degree_bound,
            dual_vector,
            reason,
        } = cert_harm
        else {
            panic!("expected GosperObstruction for 1/k");
        };
        assert_eq!(degree_bound, Some(0));
        assert_eq!(reason, SummationObstructionReason::InconsistentGosperSystem);
        assert!(!dual_vector.is_empty());

        // Tamper dual_vector -> must fail
        let mut bad_v = dual_vector.clone();
        bad_v[0] = q(0);
        assert!(
            SummationCertificate::GosperObstruction {
                a: a.clone(),
                b: b.clone(),
                c: c.clone(),
                degree_bound,
                dual_vector: bad_v,
                reason,
            }
            .verify()
            .is_err()
        );

        // Tamper degree_bound -> must fail
        assert!(
            SummationCertificate::GosperObstruction {
                a: a.clone(),
                b: b.clone(),
                c: c.clone(),
                degree_bound: Some(1),
                dual_vector: dual_vector.clone(),
                reason,
            }
            .verify()
            .is_err()
        );

        // Tamper b to break normalization gcd(a(k), b(k)) != 1 -> must fail
        assert!(
            SummationCertificate::GosperObstruction {
                a: a.clone(),
                b: a.clone(),
                c,
                degree_bound,
                dual_vector,
                reason,
            }
            .verify()
            .is_err()
        );

        // t(k) = k!: ratio (k + 1) / 1 -> non-summable with negative degree bound.
        let cert_fact = gosper_certify_ratio(&polynomial(&[1, 1]), &polynomial(&[1]))
            .expect("gosper_certify_ratio");
        assert_eq!(cert_fact.verify(), Ok(()));
        let SummationCertificate::GosperObstruction {
            a,
            b,
            c,
            degree_bound,
            dual_vector,
            reason,
        } = cert_fact
        else {
            panic!("expected GosperObstruction for k!");
        };
        assert_eq!(degree_bound, None);
        assert_eq!(reason, SummationObstructionReason::NegativeDegreeBound);

        // Tamper degree_bound on k! -> must fail
        assert!(
            SummationCertificate::GosperObstruction {
                a,
                b,
                c,
                degree_bound: Some(0),
                dual_vector,
                reason: SummationObstructionReason::InconsistentGosperSystem,
            }
            .verify()
            .is_err()
        );
    }
}
