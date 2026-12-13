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
//! coefficients is solved exactly over `Q(c)`. Rational inputs use
//! a banded falling-factorial reduction with a single possible resonance
//! and a transposed replay to produce independent dual certificates.
//! Shift orbits are matched by integral translation of monic factors.
//! An unavailable modular factorisation triggers exact resultant isolation.
//! See `docs/GOSPER.md` for the algorithm and resource semantics.

mod banded;
mod basis;
mod dispersion;

use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::One;
use num_traits::Signed;
use num_traits::ToPrimitive;
use num_traits::Zero;

use super::SummationCertificate;
use super::SummationObstructionReason;
use banded::Reduction;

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

/// Short-shift fast path before the unbounded orbit computation.
const MAX_SHIFT: i64 = 48;

fn check() -> Result<(), String> {
    crate::cancellation::checkpoint().map_err(|e| e.to_string())
}

/// Degrees may be encoded by a single arbitrarily large integer. Charge
/// every materialised dense vector against the standard polynomial budget.
fn dense_length(degree: usize) -> Result<usize, String> {
    let limit = Limits::default().terms;
    if degree >= limit {
        Err(format!(
            "Gosper degree {degree} exceeds the dense polynomial budget ({limit} coefficients)"
        ))
    } else {
        Ok(degree + 1)
    }
}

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
    fn translate(
        p: &[BigRational],
        by: &BigRational,
        powers: &[QPoly],
    ) -> QPoly {
        let Some((power, lower)) = powers.split_last() else {
            return trim(taylor_shift(p, by));
        };
        let m = power.len() - 1;
        if p.len() <= m {
            return translate(p, by, lower);
        }
        let left = translate(&p[..m], by, lower);
        let right = translate(&p[m..], by, lower);
        univariate::add(&left, &univariate::mul(power, &right))
    }
    let by = q(s);
    if p.len() <= 32 {
        return trim(taylor_shift(p, &by));
    }
    // Share powers (k+s)^32, (k+s)^64, ... down a balanced split.
    let mut powers = Vec::new();
    let mut power = vec![by.clone(), BigRational::one()];
    while 2 * (power.len() - 1) < p.len() {
        power = univariate::mul(&power, &power);
        if power.len() > 32 {
            powers.push(power.clone());
        }
    }
    translate(p, &by, &powers)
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
    let fraction = ratio(graph, &mut gens, rho, Limits::default())?;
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
        dense_length(usize::try_from(p.degree_in(gk)).ok()?).ok()?;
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

fn from_q(
    graph: &mut Graph,
    p: &[BigRational],
    x: NodeId,
) -> Option<NodeId> {
    let mut terms = Vec::new();
    for (i, c) in p.iter().enumerate() {
        if c.is_zero() {
            continue;
        }
        let coefficient = graph.num(Number::rat(c.clone()));
        if i == 0 {
            terms.push(coefficient);
            continue;
        }
        let e = graph.int(i64::try_from(i).ok()?);
        let power = graph.node(core::POW, &[x, e]);
        terms.push(graph.node(core::MUL, &[coefficient, power]));
    }
    Some(match terms.as_slice() {
        | [] => graph.int(0),
        | [only] => *only,
        | _ => graph.node(core::ADD, &terms),
    })
}

/// Keep the graph conversion sparse until both degrees have been
/// checked. A product of nested powers can have just one stored term
/// even though its univariate coefficient vector would not fit in RAM.
fn rational_input(
    graph: &mut Graph,
    t: NodeId,
    k: NodeId,
) -> Result<Option<(QPoly, QPoly)>, String> {
    let mut gens = Gens::default();
    let gk = gens.index(graph, k);
    let Some(fraction) = ratio(graph, &mut gens, t, Limits::default()) else {
        return Ok(None);
    };
    if gens.len() != 1 {
        return Ok(None);
    }
    let degrees = [fraction.numer.degree_in(gk), fraction.denom.degree_in(gk)];
    let combined = degrees[0]
        .checked_add(degrees[1])
        .and_then(|d| usize::try_from(d).ok())
        .ok_or("Gosper rational degree overflow")?;
    dense_length(combined)?;
    let coefficients = |p: &Poly| -> Option<QPoly> {
        Some(trim(
            p.univariate_in(gk)?
                .iter()
                .map(Number::to_rational)
                .collect::<Option<QPoly>>()?,
        ))
    };
    Ok(coefficients(&fraction.numer).zip(coefficients(&fraction.denom)))
}

/// For rational summands form the quotient directly in Q(k), eliminate
/// removable poles before graph emission and replay the actual difference
/// against the input. This avoids rejecting large-degree sums on the
/// basis of a catastrophically cancelled floating-point residual.
fn rational_antidifference(
    cx: &mut Cx<'_>,
    n: &[BigRational],
    d: &[BigRational],
    k: NodeId,
) -> Option<NodeId> {
    if n.is_empty() || d.is_empty() {
        return None;
    }
    let (top, bottom) = if d.len() == 1 {
        let one = [BigRational::one()];
        let Reduction::Solution(x) = banded::reduce(&one, &one, n, n.len()).ok()? else {
            return None;
        };
        (x, d.to_vec())
    } else {
        let num = univariate::mul(&shift(n, 1), d);
        let den = univariate::mul(n, &shift(d, 1));
        let SummationCertificate::GosperIdentity { b, c, x, .. } =
            gosper_certify_ratio(&num, &den).ok()?
        else {
            return None;
        };
        let top = univariate::mul(&univariate::mul(&shift(&b, -1), &x), n);
        let bottom = univariate::mul(&c, d);
        let common = univariate::gcd(&top, &bottom);
        let (top, rt) = univariate::divrem(&top, &common)?;
        let (bottom, rb) = univariate::divrem(&bottom, &common)?;
        if !rt.is_empty() || !rb.is_empty() {
            return None;
        }
        (top, bottom)
    };
    let next = shift(&bottom, 1);
    let diff = univariate::sub(
        &univariate::mul(&shift(&top, 1), &bottom),
        &univariate::mul(&top, &next),
    );
    if bottom.is_empty()
        || univariate::mul(&diff, d) != univariate::mul(&univariate::mul(&bottom, &next), n)
    {
        return None;
    }
    let graph = &mut *cx.graph;
    let numerator = from_q(graph, &top, k)?;
    let denominator = from_q(graph, &bottom, k)?;
    let minus = minus_one(graph);
    let inverse = graph.node(core::POW, &[denominator, minus]);
    let result = graph.node(core::MUL, &[numerator, inverse]);
    Some(cx.simplify(result))
}

fn gosper(
    cx: &mut Cx<'_>,
    t: NodeId,
    k: NodeId,
) -> Option<NodeId> {
    check().ok()?;
    if let Some((n, d)) = rational_input(cx.graph, t, k).ok()? {
        return rational_antidifference(cx, &n, &d, k);
    }
    let (c, a, b) = hypergeometric_ratio(cx, t, k)?;
    let (qk, b, pk) = normalize_gosper_triple(&a, &b)?;
    let rk = shift(&b, -1);
    // Rational scales are absorbed into q. A parameter remains formal.
    let c_rational = cx.graph.number_of(c).and_then(Number::to_rational);
    let gamma: QPoly = match &c_rational {
        | Some(value) => vec![value.clone()],
        | None => vec![BigRational::zero(), BigRational::one()],
    };
    let degree_p = pk.len().checked_sub(1)?;
    let f = candidate_degrees(&qk, &rk, c_rational.as_ref(), degree_p)
        .into_iter()
        .find_map(|degree| solve_degree(&qk, &rk, &pk, &gamma, degree))?;
    let graph = &mut *cx.graph;
    let mut f_terms = Vec::with_capacity(f.len());
    for (i, coefficient) in f.iter().enumerate() {
        if coefficient.is_zero() {
            continue;
        }
        let numerator = from_q(graph, &coefficient.n, c)?;
        let denominator = from_q(graph, &coefficient.d, c)?;
        let minus = minus_one(graph);
        let inverse = graph.node(core::POW, &[denominator, minus]);
        let e = graph.int(i64::try_from(i).ok()?);
        let power = graph.node(core::POW, &[k, e]);
        f_terms.push(graph.node(core::MUL, &[numerator, inverse, power]));
    }
    let f_term = match f_terms.as_slice() {
        | [] => graph.int(0),
        | [only] => *only,
        | _ => graph.node(core::ADD, &f_terms),
    };
    let r_term = from_q(graph, &rk, k)?;
    let p_term = from_q(graph, &pk, k)?;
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
        return (1..=4).find_map(factor_at);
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
) -> Result<QPoly, String> {
    let mut c = ys.to_vec();
    for j in 1..xs.len() {
        check()?;
        for i in (j..xs.len()).rev() {
            let step = &xs[i] - &xs[i - j];
            c[i] = (&c[i] - &c[i - 1]) / step;
        }
    }
    let mut p = Vec::new();
    for i in (0..xs.len()).rev() {
        check()?;
        let factor = vec![-xs[i].clone(), BigRational::one()];
        p = univariate::add(&univariate::mul(&p, &factor), std::slice::from_ref(&c[i]));
    }
    Ok(trim(p))
}

/// Normalizes a rational ratio `num(k) / den(k)` into a Gosper triple
/// `(a, b, c)` over `Q[k]` such that `num(k)/den(k) = (a(k)/b(k)) * (c(k+1)/c(k))`
/// and `gcd(a(k), b(k + h)) = 1` for all integers `h >= 0`.
///
/// Returns `None` on invalid input, cancellation or exhausted polynomial
/// workspace. This result carries no non-summability claim.
#[must_use]
pub fn normalize_gosper_triple(
    num: &[BigRational],
    den: &[BigRational],
) -> Option<(QPoly, QPoly, QPoly)> {
    dispersion::normalize(num, den).ok()
}

/// Candidate degrees before narrowing to addressable vector indices.
/// The leading coefficient of L(k^d) in the cancellation case is
/// d * lc(r) + [k^(m-1)](scale * a - r), with r(k) = b(k-1).
fn degrees(
    a: &[BigRational],
    r: &[BigRational],
    scale: Option<&BigRational>,
    degree_c: usize,
) -> Vec<BigInt> {
    let (Some((lead_a, lower_a)), Some((lead_r, lower_r))) = (a.split_last(), r.split_last())
    else {
        return Vec::new();
    };
    let m = lower_a.len().max(lower_r.len());
    let matched = scale.filter(|&s| a.len() == r.len() && s * lead_a == *lead_r);
    let mut result = Vec::new();
    if let Some(d) = (degree_c + usize::from(matched.is_some())).checked_sub(m) {
        result.push(BigInt::from(d));
    }
    if let Some(s) = matched
        && let (Some(aa), Some(rr)) = (lower_a.last(), lower_r.last())
    {
        let resonance = (rr - s * aa) / lead_r;
        if resonance.is_integer() && !resonance.is_negative() {
            result.push(resonance.to_integer());
        }
    }
    result.sort_unstable();
    result.dedup();
    result
}

/// Exact upper bound on `deg(x)` for a polynomial solution of
/// `a(k) * x(k + 1) - b(k - 1) * x(k) = c(k)` with nonzero inputs.
///
/// Returns `None` if no non-negative degree is possible, an input is
/// zero, or the bound does not fit `usize`. Use [`gosper_certify_ratio`]
/// for an explicit distinction between non-summability and resource errors.
#[must_use]
pub fn exact_degree_bound(
    a: &[BigRational],
    b: &[BigRational],
    c: &[BigRational],
) -> Option<usize> {
    let degree_c = trim(c.to_vec()).len().checked_sub(1)?;
    degrees(
        &trim(a.to_vec()),
        &shift(b, -1),
        Some(&BigRational::one()),
        degree_c,
    )
    .last()?
    .to_usize()
}

/// Certifies whether a hypergeometric term with rational shift ratio
/// `t(k + 1) / t(k) = num(k) / den(k)` over `Q(k)` is Gosper-summable,
/// returning either `GosperIdentity` or `GosperObstruction`.
///
/// # Errors
/// Returns an error for invalid input, cancellation, an unavailable
/// workspace, failed normalization or an unsuccessful certificate replay.
pub fn gosper_certify_ratio(
    num: &[BigRational],
    den: &[BigRational],
) -> Result<SummationCertificate, String> {
    let (a, b, c) = dispersion::normalize(num, den)?;
    let r = shift(&b, -1);
    let candidates = degrees(&a, &r, Some(&BigRational::one()), c.len() - 1);
    let mut obstruction = None;
    for bound in candidates {
        let degree = bound
            .to_usize()
            .ok_or("Gosper resonance exceeds the addressable polynomial degree")?;
        match banded::reduce(&a, &r, &c, degree)? {
            | Reduction::Solution(x) => {
                verify_gosper_identity(&a, &b, &c, &x)?;
                return Ok(SummationCertificate::GosperIdentity { a, b, c, x });
            },
            | Reduction::Obstruction(dual) => obstruction = Some((degree, dual)),
        }
    }
    // A witness for a lower trial degree cannot exclude the exceptional
    // degree. Reach this point only after processing all BigInt candidates.
    let (degree_bound, dual_vector, reason) = match obstruction {
        | Some((degree, dual)) => {
            (
                Some(degree),
                dual,
                SummationObstructionReason::InconsistentGosperSystem,
            )
        },
        | None => {
            (
                None,
                Vec::new(),
                SummationObstructionReason::NegativeDegreeBound,
            )
        },
    };
    verify_gosper_obstruction(&a, &b, &c, degree_bound, &dual_vector, reason)?;
    Ok(SummationCertificate::GosperObstruction {
        a,
        b,
        c,
        degree_bound,
        dual_vector,
        reason,
    })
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
    if let Some((n, d)) = rational_input(cx.graph, local, index).ok()? {
        let num = univariate::mul(&shift(&n, 1), &d);
        let den = univariate::mul(&n, &shift(&d, 1));
        return gosper_certify_ratio(&num, &den).ok();
    }
    let (c_node, a_poly, b_poly) = hypergeometric_ratio(cx, local, index)?;
    let c_rat = cx.graph.number_of(c_node).and_then(Number::to_rational)?;
    let num: QPoly = a_poly.into_iter().map(|coeff| coeff * &c_rat).collect();
    gosper_certify_ratio(&num, &b_poly).ok()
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
    dispersion::verify_normalized(&a_trim, &b_trim)?;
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
    dispersion::verify_normalized(&a_trim, &b_trim)?;
    let r = shift(&b_trim, -1);
    let expected_bound = degrees(&a_trim, &r, Some(&BigRational::one()), c_trim.len() - 1)
        .last()
        .map(|degree| {
            degree
                .to_usize()
                .ok_or("Gosper resonance cannot be represented by this certificate")
        })
        .transpose()?;
    if degree_bound != expected_bound {
        return Err(format!(
            "Gosper degree bound mismatch: claimed {degree_bound:?}, expected {expected_bound:?}"
        ));
    }
    match degree_bound {
        | None => {
            if reason != SummationObstructionReason::NegativeDegreeBound {
                return Err("expected NegativeDegreeBound reason for None degree bound".to_owned());
            }
            if !dual_vector.is_empty() {
                return Err("a negative degree bound cannot carry a dual vector".to_owned());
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
            banded::verify_dual(&a_trim, &r, &c_trim, deg, dual_vector)
        },
    }
}

// The graph only asks for positive identities. A degree too large to
// represent here must never be treated as evidence of non-summability.
fn candidate_degrees(
    qk: &[BigRational],
    rk: &[BigRational],
    c: Option<&BigRational>,
    degree_p: usize,
) -> Vec<usize> {
    degrees(qk, rk, c, degree_p)
        .into_iter()
        .filter_map(|d| d.to_usize())
        .collect()
}

fn solve_degree(
    qk: &[BigRational],
    rk: &[BigRational],
    pk: &[BigRational],
    gamma: &[BigRational],
    degree: usize,
) -> Option<Vec<Frac>> {
    if let [scale] = gamma {
        if scale.is_zero() {
            return None;
        }
        let a = univariate::mul(qk, gamma);
        let Reduction::Solution(x) = banded::reduce(&a, rk, pk, degree).ok()? else {
            return None;
        };
        if univariate::sub(
            &univariate::mul(&a, &shift(&x, 1)),
            &univariate::mul(rk, &x),
        ) != pk
        {
            return None;
        }
        return Some(x.into_iter().map(|value| Frac::poly(vec![value])).collect());
    }

    // Formal gamma: all pivots equal the same nonzero linear polynomial
    // lambda. Clear one additional power per step, avoiding field gcds
    // throughout the elimination.
    let width = qk.len().max(rk.len());
    let size = width.checked_add(degree)?;
    if size != pk.len() || size.checked_mul(degree.checked_add(2)?)? > Limits::default().terms {
        return None;
    }
    let mut residual: Vec<QPoly> = pk.iter().map(|v| vec![v.clone()]).collect();
    let mut denominator = vec![BigRational::one()];
    let mut result = vec![Frac::zero(); degree + 1];
    let mut power = vec![BigRational::zero(); degree + 1];
    power[degree] = BigRational::one();
    power = shift(&power, 1);
    for i in (0..=degree).rev() {
        check().ok()?;
        let end = width + i;
        let left = univariate::mul(qk, &power);
        let column = |j: usize| {
            let l = left.get(j).cloned().unwrap_or_default();
            let r = j
                .checked_sub(i)
                .and_then(|idx| rk.get(idx))
                .cloned()
                .unwrap_or_default();
            trim(vec![-r, l])
        };
        let pivot = column(end - 1);
        if pivot.is_empty() {
            return None;
        }
        denominator = univariate::mul(&denominator, &pivot);
        let numerator = std::mem::take(&mut residual[end - 1]);
        for (j, value) in residual[..end - 1].iter_mut().enumerate() {
            *value = univariate::sub(
                &univariate::mul(value, &pivot),
                &univariate::mul(&numerator, &column(j)),
            );
        }
        result[i] = Frac {
            n: trim(numerator),
            d: denominator.clone(),
        }
        .reduce();
        if i != 0 {
            let (quotient, remainder) =
                univariate::divrem(&power, &[BigRational::one(), BigRational::one()])?;
            if !remainder.is_empty() {
                return None;
            }
            power = quotient;
        }
    }
    residual.iter().all(Vec::is_empty).then_some(result)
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
        assert_ne!(dual_vector, []);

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
                b,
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
                b: a,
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
