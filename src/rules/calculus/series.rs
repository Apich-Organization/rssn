//! Series, sums and products.
//!
//! * `taylor(f, x, a, n)` and `laurent(f, x, a, n)`: expansions about `a`
//!   up to `(x - a)^n`, returned in that form (pinned). `laurent(f, x, oo,
//!   n)` (alias `asymptotic(f, x, n)`) expands in powers of `1/x`.
//! * `fourier_series(f, x, L, n)`: the first `n` harmonics of `f` on
//!   `[-L, L]`.
//! * `sum(f, k, a, b)` and `product(f, k, a, b)`: finite sums are written
//!   out; polynomial, geometric and a few classical infinite summands have
//!   closed forms; symbolic bounds fall back on the indefinite sum and
//!   product (`indefinite_sum`, `indefinite_product`, see the
//!   `indefinite` module); proper hypergeometric terms summed over every
//!   integer go through Zeilberger's creative telescoping
//!   (`zeilberger`, `definite_sum`, see the `zeilberger` module); anything
//!   else is summed numerically, with convergence acceleration, when a
//!   number is wanted.
//! * `converges(f, k)`: divergence, ratio, root, alternating, p-series and
//!   condensation tests for the series with general term `f`.

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

use crate::graph::Ball;
use crate::graph::Cx;
use crate::graph::Env;
use crate::graph::Graph;
use crate::graph::Kernel;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::OpFlags;
use crate::graph::OpId;
use crate::graph::Outcome;
use crate::graph::Payload;
use crate::graph::op::core;
use crate::kernels::series::sum_range;
use crate::kernels::series::sum_to_infinity;
use crate::rules::poly::best;
use crate::rules::poly::repr::Gens;
use crate::rules::poly::repr::Limits;
use crate::rules::poly::repr::from_term;
use crate::rules::poly::repr::to_term;

use super::diff::Differentiate;
use super::integrate::Functions;
use super::limits::Side;
use super::limits::limit_at;
use super::powerseries::laurent_expansion;

/// Operators shared by the kernels of this module.
#[derive(Copy, Clone)]
pub(super) struct SeriesOps {
    pub(super) functions: Functions,
    pub(super) infinity: OpId,
    pub(super) defint: OpId,
    pub(super) taylor: OpId,
    pub(super) laurent: OpId,
    pub(super) fourier: OpId,
    pub(super) sum: OpId,
    pub(super) product: OpId,
    pub(super) converges: OpId,
}

fn factorial(n: usize) -> BigInt {
    (1..=n).fold(BigInt::one(), |acc, k| acc * BigInt::from(k))
}

fn mul(
    graph: &mut Graph,
    factors: &[NodeId],
) -> NodeId {
    match factors {
        | [] => graph.int(1),
        | [only] => *only,
        | _ => graph.node(core::MUL, factors),
    }
}

fn add(
    graph: &mut Graph,
    terms: &[NodeId],
) -> NodeId {
    match terms {
        | [] => graph.int(0),
        | [only] => *only,
        | _ => graph.node(core::ADD, terms),
    }
}

fn sub(
    graph: &mut Graph,
    a: NodeId,
    b: NodeId,
) -> NodeId {
    let minus_one = graph.int(-1);
    let negated = graph.node(core::MUL, &[minus_one, b]);
    graph.node(core::ADD, &[a, negated])
}

fn is_zero(
    graph: &Graph,
    node: NodeId,
) -> bool {
    graph.number_of(node).is_some_and(Number::is_zero)
}

/// Coefficients `c_0..=c_n` of the Taylor expansion of `f` about `a`.
fn taylor_coefficients(
    cx: &mut Cx<'_>,
    ops: SeriesOps,
    f: NodeId,
    x: NodeId,
    a: NodeId,
    n: usize,
) -> Option<Vec<NodeId>> {
    let symbol = cx.graph.symbol_of(x)?;
    let mut derivative = cx.simplify(f);
    let mut out = Vec::with_capacity(n + 1);
    for k in 0..=n {
        // The value of the k-th derivative at the point, as a limit so
        // that removable singularities (sin(x)/x at 0) are handled.
        let value = limit_at(
            cx,
            ops.functions,
            ops.infinity,
            derivative,
            x,
            a,
            Side::Both,
        )?;
        if cx
            .graph
            .eval(value, &Env::numeric(0.0))
            .is_some_and(f64::is_infinite)
        {
            return None;
        }
        let scale = cx
            .graph
            .num(Number::rat(BigRational::new(BigInt::one(), factorial(k))));
        let coefficient = mul(cx.graph, &[scale, value]);
        out.push(cx.simplify(coefficient));
        if k < n {
            let raw = Differentiate {
                diff: ops.functions.diff,
            }
            .derive(cx.graph, derivative, symbol, x);
            derivative = cx.simplify(raw);
        }
    }
    Some(out)
}

/// `sum_k coefficients[k] * (x - a)^(k + shift)`.
fn power_series(
    graph: &mut Graph,
    coefficients: &[NodeId],
    x: NodeId,
    a: NodeId,
    shift: i64,
) -> NodeId {
    let offset = if is_zero(graph, a) {
        x
    } else {
        sub(graph, x, a)
    };
    let mut terms = Vec::new();
    for (k, &c) in coefficients.iter().enumerate() {
        if is_zero(graph, c) {
            continue;
        }
        let power = i64::try_from(k).unwrap_or(i64::MAX).saturating_add(shift);
        let unit = graph.number_of(c).is_some_and(Number::is_one);
        let raised = match power {
            | 0 => None,
            | 1 => Some(offset),
            | p => {
                let e = graph.int(p);
                Some(graph.node(core::POW, &[offset, e]))
            },
        };
        let term = match raised {
            | None => c,
            | Some(r) if unit => r,
            | Some(r) => mul(graph, &[c, r]),
        };
        terms.push(term);
    }
    let sum = add(graph, &terms);
    // A truncated series prints from its lowest power up.
    graph.mark_ascending(sum);
    sum
}

fn order(
    op: &str,
    graph: &Graph,
    n: NodeId,
) -> Option<usize> {
    // These three operators materialize all coefficients or harmonics.
    // Use the ordinary polynomial expansion bound before allocating arrays
    // or constructing integral requests. Sparse coefficient queries and
    // point evaluations do not go through this path.
    let requested = graph.number_of(n)?;
    let limit = Limits::default().exponent;
    if let Some(value) = requested.to_i64()
        && (0..=i64::from(limit)).contains(&value)
    {
        return usize::try_from(value).ok();
    }
    crate::kernel::diag::fail_in(
        op,
        crate::kernel::diag::DiagKind::Domain,
        Some(3),
        format_args!(
            "series expansion requires an exact integer order in 0..={limit}, got {requested}"
        ),
    )
}

fn taylor(
    cx: &mut Cx<'_>,
    ops: SeriesOps,
    args: &[NodeId],
) -> Option<NodeId> {
    let &[f, x, a, n] = args else {
        return None;
    };
    let n = order("taylor", cx.graph, n)?;
    let a = super::normalize_inf_bound(cx.graph, a, Some(x), ops.infinity);
    let a = best(cx.graph, a)?;
    if cx.graph.op(a) == ops.infinity {
        return at_infinity(cx, f, x, n);
    }
    if cx
        .graph
        .eval(a, &Env::numeric(0.0))
        .is_some_and(|v| v == f64::NEG_INFINITY)
    {
        let minus_one = cx.graph.int(-1);
        let neg_x = cx.graph.node(core::MUL, &[minus_one, x]);
        let flipped = cx.graph.substitute(f, x, neg_x);
        let res = at_infinity(cx, flipped, x, n)?;
        let back = cx.graph.substitute(res, x, neg_x);
        return Some(cx.simplify(back));
    }
    let order_i = i64::try_from(n).ok()?;
    if let Some((valuation, coefficients)) = laurent_expansion(cx, f, x, a, order_i) {
        // A Taylor series has no negative powers.
        if valuation < 0 {
            return None;
        }
        return Some(power_series(cx.graph, &coefficients, x, a, valuation));
    }
    let coefficients = taylor_coefficients(cx, ops, f, x, a, n)?;
    Some(power_series(cx.graph, &coefficients, x, a, 0))
}

/// Computes the Stirling asymptotic series for `gamma(x)` or `factorial(x)` as
/// `x -> oo` through `1/x^n`.
fn stirling_asymptotic(
    cx: &mut Cx<'_>,
    f: NodeId,
    x: NodeId,
    n: usize,
) -> Option<NodeId> {
    let gamma_op = cx.graph.ops().lookup("gamma");
    let factorial_op = cx.graph.ops().lookup("factorial");
    let op = cx.graph.op(f);
    let kids = cx.graph.children(f);
    let (is_gamma, is_factorial) = if kids == [x] {
        (Some(op) == gamma_op, Some(op) == factorial_op)
    } else if op == core::APPLY
        && let &[head, arg] = kids
        && arg == x
    {
        let name = cx
            .graph
            .symbol_of(head)
            .map(|s| cx.graph.interner().symbol_name(s));
        (name == Some("gamma"), name == Some("factorial"))
    } else {
        (false, false)
    };
    if !is_gamma && !is_factorial {
        return None;
    }
    let pi_op = cx.graph.ops().lookup("pi")?;
    let e_op = cx.graph.ops().lookup("E")?;
    // Even Bernoulli numbers B_{2k} for k = 1..=20 via Akiyama-Tanigawa or recurrence:
    // sum_{j=0}^{m} C(m+1, j) B_j = 0 for m >= 1.
    let max_m = n.max(1) + 1;
    let mut bern = vec![BigRational::zero(); max_m + 1];
    bern[0] = BigRational::one();
    for m in 1..=max_m {
        let mut s = BigRational::zero();
        let mut binom = BigInt::from(1);
        for j in 0..m {
            s += &bern[j] * BigRational::from_integer(binom.clone());
            binom = binom * BigInt::from(m + 1 - j) / BigInt::from(j + 1);
        }
        bern[m] = -s / BigRational::from_integer(BigInt::from(m + 1));
    }
    // Log-Stirling polynomial L(u) = sum_{k>=1} B_{2k} / (2k * (2k-1)) * u^{2k-1}
    let mut log_coeffs = vec![BigRational::zero(); n + 1];
    let mut k = 1_usize;
    while 2 * k - 1 <= n {
        let deg = 2 * k - 1;
        let denom = BigInt::from(2 * k) * BigInt::from(2 * k - 1);
        log_coeffs[deg] = &bern[2 * k] / BigRational::from_integer(denom);
        k += 1;
    }
    // Exponentiate L(u) up to degree n: S(u) = exp(L(u)), S_0 = 1,
    // m * S_m = sum_{j=1..=m} j * L_j * S_{m-j}.
    let mut s_coeffs = vec![BigRational::zero(); n + 1];
    s_coeffs[0] = BigRational::one();
    for m in 1..=n {
        let mut acc = BigRational::zero();
        for j in 1..=m {
            if !log_coeffs[j].is_zero() {
                acc +=
                    BigRational::from_integer(BigInt::from(j)) * &log_coeffs[j] * &s_coeffs[m - j];
            }
        }
        s_coeffs[m] = acc / BigRational::from_integer(BigInt::from(m));
    }

    let graph = &mut *cx.graph;
    let two = graph.int(2);
    let pi = graph.node(pi_op, &[]);
    let e_const = graph.node(e_op, &[]);
    let two_pi = graph.node(core::MUL, &[two, pi]);
    let minus_one = graph.int(-1);
    let rad_arg = if is_gamma {
        let inv_x = graph.node(core::POW, &[x, minus_one]);
        graph.node(core::MUL, &[two_pi, inv_x])
    } else {
        graph.node(core::MUL, &[two_pi, x])
    };
    let half = graph.num(Number::fraction(1, 2)?);
    let prefactor = graph.node(core::POW, &[rad_arg, half]);
    let inv_e = graph.node(core::POW, &[e_const, minus_one]);
    let x_over_e = graph.node(core::MUL, &[x, inv_e]);
    let pow_x = graph.node(core::POW, &[x_over_e, x]);

    let mut poly_terms = Vec::new();
    for (m, c) in s_coeffs.into_iter().enumerate() {
        if c.is_zero() {
            continue;
        }
        let c_node = graph.num(Number::rat(c));
        if m == 0 {
            poly_terms.push(c_node);
        } else {
            let exp = graph.int(-i64::try_from(m).ok()?);
            let x_neg = graph.node(core::POW, &[x, exp]);
            poly_terms.push(graph.node(core::MUL, &[c_node, x_neg]));
        }
    }
    let series_poly = graph.node(core::ADD, &poly_terms);
    let result = graph.node(core::MUL, &[prefactor, pow_x, series_poly]);
    Some(cx.simplify(result))
}

/// The expansion of `f` in powers of `1/x` as `x → ∞`, through
/// `x^(-n)`: `f(1/t)` is expanded about `t = 0` (a positive `t`, so
/// `sqrt(t^2) = t`) and `t = 1/x` substituted back.
fn at_infinity(
    cx: &mut Cx<'_>,
    f: NodeId,
    x: NodeId,
    n: usize,
) -> Option<NodeId> {
    if let Some(stirling) = stirling_asymptotic(cx, f, x, n) {
        return Some(stirling);
    }
    let fresh = cx.graph.interner_mut().fresh_symbol("t");
    cx.graph.assume(fresh, crate::graph::Facts::POSITIVE);
    let t = cx.graph.symbol_node(fresh);
    let minus_one = cx.graph.int(-1);
    let inverse_t = cx.graph.node(core::POW, &[t, minus_one]);
    let substituted = cx.graph.substitute(f, x, inverse_t);
    let g = cx.simplify(substituted);
    let zero = cx.graph.int(0);
    if let Some((valuation, coefficients)) =
        laurent_expansion(cx, g, t, zero, i64::try_from(n).ok()?)
    {
        let series = power_series(cx.graph, &coefficients, t, zero, valuation);
        let inverse_x = cx.graph.node(core::POW, &[x, minus_one]);
        let back = cx.graph.substitute(series, t, inverse_x);
        return Some(cx.simplify(back));
    }
    // Half-integer / Puiseux fallback (`x = t^(-2)`): handles `sqrt(x+1) - sqrt(x)` etc.
    let minus_two = cx.graph.int(-2);
    let inv_t2 = cx.graph.node(core::POW, &[t, minus_two]);
    let sub2 = cx.graph.substitute(f, x, inv_t2);
    let g2 = cx.simplify(sub2);
    let order2 = i64::try_from(n.saturating_mul(2)).ok()?;
    let (valuation2, coefficients2) = laurent_expansion(cx, g2, t, zero, order2)?;
    let series2 = power_series(cx.graph, &coefficients2, t, zero, valuation2);
    let minus_half = cx.graph.num(Number::fraction(-1, 2)?);
    let inv_sqrt_x = cx.graph.node(core::POW, &[x, minus_half]);
    let back2 = cx.graph.substitute(series2, t, inv_sqrt_x);
    Some(cx.simplify(back2))
}

fn laurent(
    cx: &mut Cx<'_>,
    ops: SeriesOps,
    args: &[NodeId],
) -> Option<NodeId> {
    let &[f, x, a, n] = args else {
        return None;
    };
    let n = order("laurent", cx.graph, n)?;
    let a = best(cx.graph, a)?;
    if cx.graph.op(a) == ops.infinity {
        return at_infinity(cx, f, x, n);
    }
    if let Some((valuation, coefficients)) = laurent_expansion(cx, f, x, a, i64::try_from(n).ok()?)
    {
        return Some(power_series(cx.graph, &coefficients, x, a, valuation));
    }
    // Fallback: the order of the pole by limits, then a Taylor series of
    // the regular part by differentiation.
    let offset = if is_zero(cx.graph, a) {
        x
    } else {
        sub(cx.graph, x, a)
    };
    for m in 0..=8_usize {
        let regular = if m == 0 {
            f
        } else {
            let e = cx.graph.int(i64::try_from(m).ok()?);
            let factor = cx.graph.node(core::POW, &[offset, e]);
            mul(cx.graph, &[factor, f])
        };
        let Some(value) = limit_at(cx, ops.functions, ops.infinity, regular, x, a, Side::Both)
        else {
            continue;
        };
        if cx
            .graph
            .eval(value, &Env::numeric(0.0))
            .is_some_and(f64::is_infinite)
        {
            continue;
        }
        let coefficients = taylor_coefficients(cx, ops, regular, x, a, n + m)?;
        let shift = -i64::try_from(m).ok()?;
        return Some(power_series(cx.graph, &coefficients, x, a, shift));
    }
    None
}

/// `a_0/2 + sum_{k=1}^{n} a_k cos(k pi x / L) + b_k sin(k pi x / L)` with
/// the coefficients left as definite-integral requests for the engine.
fn fourier(
    cx: &mut Cx<'_>,
    ops: SeriesOps,
    args: &[NodeId],
) -> Option<NodeId> {
    let &[f, x, half_period, n] = args else {
        return None;
    };
    let n = order("fourier_series", cx.graph, n)?;
    let graph = &mut *cx.graph;
    // A zero integrand needs no integral requests at any harmonic.
    if is_zero(graph, f)
        && graph
            .number_of(half_period)
            .and_then(Number::to_i64)
            .is_some_and(|l| l > 0)
    {
        return Some(graph.int(0));
    }
    let pi = graph.ops().lookup("pi")?;
    let pi = graph.node(pi, &[]);
    let minus_one = graph.int(-1);
    let lower = graph.node(core::MUL, &[minus_one, half_period]);
    let inverse_l = graph.node(core::POW, &[half_period, minus_one]);
    let mut terms = Vec::new();
    let mean = graph.node(ops.defint, &[f, x, lower, half_period]);
    let half = graph.num(Number::fraction(1, 2)?);
    terms.push(mul(graph, &[half, inverse_l, mean]));
    for k in 1..=n {
        let k_node = graph.int(i64::try_from(k).ok()?);
        let angle = mul(graph, &[k_node, pi, x, inverse_l]);
        for wave in [ops.functions.cos, ops.functions.sin] {
            let basis = graph.node(wave, &[angle]);
            let integrand = mul(graph, &[f, basis]);
            let coefficient = graph.node(ops.defint, &[integrand, x, lower, half_period]);
            terms.push(mul(graph, &[inverse_l, coefficient, basis]));
        }
    }
    Some(add(graph, &terms))
}

/// Stirling numbers of the second kind `S(p, 0..=p)`.
fn stirling2_row(p: usize) -> Vec<BigInt> {
    let mut row = vec![BigInt::one()];
    for n in 1..=p {
        let mut next = vec![BigInt::zero(); n + 1];
        for k in 1..=n {
            let stay = row.get(k).cloned().unwrap_or_else(BigInt::zero) * BigInt::from(k);
            next[k] = stay + row[k - 1].clone();
        }
        row = next;
    }
    row
}

/// `sum_{k=0}^{n} k^p` as a term in `n`, through falling factorials:
/// `k^p = sum_j S(p, j) k^(j)` and `sum_{k=0}^{n} k^(j) = (n+1)^(j+1)/(j+1)`.
fn power_sum(
    graph: &mut Graph,
    p: usize,
    n: NodeId,
) -> NodeId {
    let row = stirling2_row(p);
    let one = graph.int(1);
    let n_plus_one = graph.node(core::ADD, &[n, one]);
    let mut terms = Vec::new();
    for (j, s) in row.iter().enumerate() {
        if s.is_zero() {
            continue;
        }
        // (n + 1)(n)(n - 1)...(n - j + 1): j + 1 factors.
        let mut factors = Vec::with_capacity(j + 2);
        factors.push(graph.num(Number::rat(BigRational::new(
            s.clone(),
            BigInt::from(j + 1),
        ))));
        for i in 0..=j {
            let shift = graph.int(-i64::try_from(i).unwrap_or(0));
            factors.push(graph.node(core::ADD, &[n_plus_one, shift]));
        }
        terms.push(mul(graph, &factors));
    }
    add(graph, &terms)
}

/// Closed form of `sum_{k=lower}^{upper} f`, if `f` is a polynomial in `k`
/// or geometric.
fn symbolic_sum(
    cx: &mut Cx<'_>,
    f: NodeId,
    k: NodeId,
    lower: NodeId,
    upper: NodeId,
) -> Option<NodeId> {
    let symbol = cx.graph.symbol_of(k)?;
    let term = cx.simplify(f);
    let infinite_upper = cx
        .graph
        .eval(upper, &Env::numeric(0.0))
        .is_some_and(|v| v == f64::INFINITY);
    // A sum over every integer: Zeilberger's creative telescoping closes
    // proper hypergeometric terms, including the binomial identities that
    // have no Gosper antidifference.
    if infinite_upper
        && cx
            .graph
            .eval(lower, &Env::numeric(0.0))
            .is_some_and(|v| v == f64::NEG_INFINITY)
    {
        let free = cx.graph.free_symbols(cx.graph.find(term)).to_vec();
        let mut others = free.iter().filter(|&&s| s != symbol);
        if let (Some(&n_symbol), None) = (others.next(), others.next()) {
            let n = cx.graph.symbol_node(n_symbol);
            if let Some(found) = super::zeilberger::sum_over_integers(cx, term, k, n) {
                return Some(found);
            }
        }
    }
    let graph = &mut *cx.graph;
    let depends = |graph: &Graph, node: NodeId| graph.depends_on(graph.find(node), symbol);

    // Polynomial in k: Faulhaber.
    if !infinite_upper {
        let mut gens = Gens::default();
        let gk = gens.index(graph, k);
        if let Some(poly) = from_term(graph, &mut gens, term, Limits::default()) {
            let pure = poly
                .support()
                .iter()
                .all(|&g| g == gk || gens.node(g).is_some_and(|n| !depends(graph, n)));
            if pure {
                let one = graph.int(1);
                let before = sub(graph, lower, one);
                let mut pieces = Vec::new();
                for (p, coefficient) in poly.coefficients_in(gk).iter().enumerate() {
                    if coefficient.is_zero() {
                        continue;
                    }
                    let c = to_term(graph, &gens, coefficient);
                    let up_to_upper = power_sum(graph, p, upper);
                    let up_to_before = power_sum(graph, p, before);
                    let span = sub(graph, up_to_upper, up_to_before);
                    pieces.push(mul(graph, &[c, span]));
                }
                return Some(add(graph, &pieces));
            }
        }
    }

    // Trigonometric, logarithmic and power summands in closed form.
    if let Some(found) = special_sum(cx, term, k, lower, upper, infinite_upper) {
        return Some(found);
    }
    let graph = &mut *cx.graph;

    // c * r^k with c, r free of k.
    let factors: Vec<NodeId> = if graph.op(term) == core::MUL {
        graph.children(term).to_vec()
    } else {
        vec![term]
    };
    let (constant, varying): (Vec<NodeId>, Vec<NodeId>) =
        factors.iter().partition(|&&n| !depends(graph, n));
    if let &[power] = varying.as_slice()
        && let (true, &[base, exponent]) = (graph.op(power) == core::POW, graph.children(power))
    {
        // `r^(a*k + b)` with `a`, `b` free of `k` is geometric with ratio
        // `r^a` and a constant factor `r^b`: `2^(-k)` sums like `(1/2)^k`.
        let linear = if depends(graph, base) {
            None
        } else {
            linear_in_index(graph, exponent, k, symbol)
        };
        if let Some((scale, shift)) = linear {
            let mut constant = constant;
            if let Some(shift) = shift {
                constant.push(graph.node(core::POW, &[base, shift]));
            }
            let ratio = match scale {
                | Some(scale) => graph.node(core::POW, &[base, scale]),
                | None => base,
            };
            let one = graph.int(1);
            let start = graph.node(core::POW, &[ratio, lower]);
            let denominator = sub(graph, one, ratio);
            let minus_one = graph.int(-1);
            let inverse = graph.node(core::POW, &[denominator, minus_one]);
            let numerator = if infinite_upper {
                // Converges only for |r| < 1, which must be known.
                let r = graph.eval(ratio, &Env::numeric(0.0))?;
                if r.abs() >= 1.0 {
                    return None;
                }
                start
            } else {
                let next = graph.node(core::ADD, &[upper, one]);
                let end = graph.node(core::POW, &[ratio, next]);
                sub(graph, start, end)
            };
            let mut all = constant;
            all.push(numerator);
            all.push(inverse);
            return Some(mul(graph, &all));
        }
        // 1/k^s from 1 to infinity is zeta(s).
        let from_one = graph.number_of(lower).is_some_and(Number::is_one);
        if infinite_upper && from_one && graph.same(base, k) && !depends(graph, exponent) {
            let s = graph.number_of(exponent)?.neg();
            let coefficient = mul(graph, &constant);
            if s.to_f64() <= 1.0 {
                // Every term has the sign of its coefficient, so this
                // p-series diverges to a signed infinity when that sign is
                // known and nonzero.
                let c = graph.eval(coefficient, &Env::numeric(0.0))?;
                if !c.is_finite() || c == 0.0 {
                    return None;
                }
                return Some(mul(graph, &[coefficient, upper]));
            }
            let zeta = graph.ops().lookup("zeta")?;
            let s = graph.num(s);
            let value = graph.node(zeta, &[s]);
            return Some(mul(graph, &[coefficient, value]));
        }
    }
    // Hypergeometric terms: Gosper's antidifference; rational terms that
    // are not Gosper-summable: partial fractions and polygamma.
    if infinite_upper {
        if let Some(found) = infinite_series_sum(cx, term, k, lower) {
            return Some(found);
        }
        return rational_sum(cx, term, k, lower, None);
    }
    let from_nonnegative = cx.graph.number_of(lower).is_some_and(|n| !n.is_negative());
    let Some(big_t) = super::gosper::antidifference(cx, term, k, from_nonnegative) else {
        if let Some(found) = rational_sum(cx, term, k, lower, Some(upper)) {
            return Some(found);
        }
        // Definite sums such as Σ binomial(n, k) x^k: a fitted recurrence.
        return super::recurrence::sum_by_recurrence(cx, term, k, lower, upper);
    };
    let graph = &mut *cx.graph;
    let one = graph.int(1);
    let after = graph.node(core::ADD, &[upper, one]);
    let at_end = graph.substitute(big_t, k, after);
    let at_start = graph.substitute(big_t, k, lower);
    let difference = sub(graph, at_end, at_start);
    Some(cx.simplify(difference))
}

/// Writes `exponent` as `a*k + b` with `a`, `b` free of the index `k`.
///
/// Returns `(a, b)` with `None` standing for `a = 1` and `b = 0`, or `None`
/// when the exponent is not linear in `k`.
fn linear_in_index(
    graph: &mut Graph,
    exponent: NodeId,
    k: NodeId,
    symbol: crate::graph::SymbolId,
) -> Option<(Option<NodeId>, Option<NodeId>)> {
    let free = |graph: &Graph, node: NodeId| !graph.depends_on(graph.find(node), symbol);
    if graph.find(exponent) == graph.find(k) {
        return Some((None, None));
    }
    if free(graph, exponent) {
        return None;
    }
    let children = graph.children(exponent).to_vec();
    if graph.op(exponent) == core::MUL {
        let (index, rest): (Vec<NodeId>, Vec<NodeId>) = children
            .iter()
            .partition(|&&child| graph.find(child) == graph.find(k));
        if index.len() != 1 || !rest.iter().all(|&child| free(graph, child)) {
            return None;
        }
        return Some((Some(mul(graph, &rest)), None));
    }
    if graph.op(exponent) == core::ADD {
        let (varying, constant): (Vec<NodeId>, Vec<NodeId>) =
            children.iter().partition(|&&child| !free(graph, child));
        let &[varying] = varying.as_slice() else {
            return None;
        };
        let (scale, inner_shift) = linear_in_index(graph, varying, k, symbol)?;
        let mut shift = constant;
        shift.extend(inner_shift);
        let shift = (!shift.is_empty()).then(|| add(graph, &shift));
        return Some((scale, shift));
    }
    None
}

/// `r^e` for a rational `r` and a small integer `e`.
fn rational_power(
    r: &BigRational,
    e: i64,
) -> Option<BigRational> {
    if e.unsigned_abs() > 24 {
        return None;
    }
    let mut value = BigRational::one();
    for _ in 0..e.unsigned_abs() {
        value *= r;
    }
    if e < 0 {
        if value.is_zero() {
            return None;
        }
        value = value.recip();
    }
    Some(value)
}

/// `S(p) = sum_{k>=0} k^p r^k` for a rational `|r| < 1`, through the Stirling
/// numbers of the second kind: `sum_j S2(p, j) j! r^j / (1 - r)^(j + 1)`.
fn power_geometric_sum(
    p: usize,
    r: &BigRational,
) -> BigRational {
    // Rows of the triangle S2(n, j), n = 0..=p.
    let mut row: Vec<BigInt> = vec![BigInt::one()];
    for n in 1..=p {
        let mut next = vec![BigInt::zero(); n.saturating_add(1)];
        for (j, slot) in next.iter_mut().enumerate() {
            let above = row.get(j).cloned().unwrap_or_default();
            let left = j
                .checked_sub(1)
                .and_then(|i| row.get(i))
                .cloned()
                .unwrap_or_default();
            *slot = above * BigInt::from(j) + left;
        }
        row = next;
    }
    let one_minus = BigRational::one() - r;
    let mut total = BigRational::zero();
    let mut j_factorial = BigInt::one();
    let mut r_power = BigRational::one();
    let mut denominator = one_minus.clone();
    for (j, stirling) in row.iter().enumerate() {
        if j > 0 {
            j_factorial *= BigInt::from(j);
            r_power *= r;
            denominator *= &one_minus;
        }
        total += BigRational::from_integer(stirling * &j_factorial) * &r_power / &denominator;
    }
    total
}

/// Sums to infinity that the geometric and p-series cases above do not see:
///
/// * a polynomial in `k` times a rational geometric factor
///   (`sum k / 2^k = 2`), through `sum k^p r^k`;
/// * `z^k / k!` (and `(-1)^k z^(a k) / k!`), the exponential series;
/// * the alternating p-series `sum (-1)^(k+b) / k^s`, which is the Dirichlet
///   eta function: `ln 2` for `s = 1`, `(1 - 2^(1-s)) zeta(s)` otherwise;
/// * geometric factors times inverse powers of affine functions of `k`,
///   through polylogarithms and the Lerch transcendent.
#[allow(
    clippy::too_many_lines,
    reason = "cohesive algorithm kept together for clarity"
)]
fn infinite_series_sum(
    cx: &mut Cx<'_>,
    term: NodeId,
    k: NodeId,
    lower: NodeId,
) -> Option<NodeId> {
    let symbol = cx.graph.symbol_of(k)?;
    let low = cx
        .graph
        .number_of(lower)
        .and_then(Number::to_i64)
        .filter(|l| (0..=60).contains(l))?;
    // The extractor can keep a reciprocal product packed as
    // `(k 2^k)^(-1)`. Split it locally to expose the geometric factor.
    let mut factors = Vec::new();
    let mut pending = vec![(term, false)];
    while let Some((factor, reciprocal)) = pending.pop() {
        let op = cx.graph.op(factor);
        if op == core::MUL {
            pending.extend(
                cx.graph
                    .children(factor)
                    .iter()
                    .rev()
                    .map(|&n| (n, reciprocal)),
            );
            continue;
        }
        if op == core::POW
            && let &[base, exponent] = cx.graph.children(factor)
            && cx.graph.number_of(exponent).and_then(Number::to_i64) == Some(-1)
            && (reciprocal || cx.graph.op(base) == core::MUL)
        {
            pending.push((base, !reciprocal));
            continue;
        }
        if reciprocal {
            let minus_one = cx.graph.int(-1);
            let (base, exponent) = if op == core::POW
                && let &[base, exponent] = cx.graph.children(factor)
            {
                // Keep the exponent linear in k. The extractor can prefer
                // a nested reciprocal to the equivalent negative exponent.
                (base, mul(cx.graph, &[minus_one, exponent]))
            } else {
                (factor, minus_one)
            };
            factors.push(cx.graph.node(core::POW, &[base, exponent]));
        } else {
            factors.push(factor);
        }
    }
    let factorial = cx.graph.ops().lookup("factorial");
    let mut constant: Vec<NodeId> = Vec::new();
    let mut polynomial: Vec<NodeId> = Vec::new();
    let mut geometric: Vec<(NodeId, NodeId)> = Vec::new();
    let mut inverse_factorial = false;
    for &factor in &factors {
        if !cx.graph.depends_on(cx.graph.find(factor), symbol) {
            constant.push(factor);
            continue;
        }
        if cx.graph.op(factor) == core::POW
            && let &[base, exponent] = cx.graph.children(factor)
        {
            if !cx.graph.depends_on(cx.graph.find(base), symbol) {
                geometric.push((base, exponent));
                continue;
            }
            let minus_one = cx
                .graph
                .number_of(exponent)
                .is_some_and(|n| *n == Number::from(-1));
            if minus_one
                && factorial.is_some_and(|op| cx.graph.op(base) == op)
                && cx.graph.children(base).first().copied() == Some(k)
            {
                inverse_factorial = true;
                continue;
            }
        }
        polynomial.push(factor);
    }
    let &[(base, exponent)] = geometric.as_slice() else {
        // `z^k / k!` with several geometric factors multiplies their bases.
        return exponential_series(
            cx,
            &constant,
            &geometric,
            inverse_factorial,
            &polynomial,
            k,
            low,
        );
    };
    if inverse_factorial {
        return exponential_series(
            cx,
            &constant,
            &geometric,
            inverse_factorial,
            &polynomial,
            k,
            low,
        );
    }
    let (scale, shift) = linear_in_index(cx.graph, exponent, k, symbol)?;
    let slope = match scale {
        | None => 1_i64,
        | Some(s) => cx.graph.number_of(s).and_then(Number::to_i64)?,
    };
    if slope == 0 {
        return None;
    }
    let base_value = cx.graph.number_of(base).and_then(Number::to_rational)?;
    let ratio = rational_power(&base_value, slope)?;
    // Alternating p-series: ratio -1 and a single `k^-s`.
    if ratio == -BigRational::one()
        && low == 1
        && let &[power] = polynomial.as_slice()
        && cx.graph.op(power) == core::POW
        && let &[p_base, p_exponent] = cx.graph.children(power)
        && p_base == k
        && let Some(s) = cx
            .graph
            .number_of(p_exponent)
            .and_then(Number::to_i64)
            .filter(|s| *s < 0 && *s >= -40)
    {
        let s = s.saturating_neg();
        // sum_{k>=1} (-1)^k k^-s = -eta(s)
        let eta = if s == 1 {
            let ln = cx.graph.ops().lookup("ln")?;
            let two = cx.graph.int(2);
            cx.graph.node(ln, &[two])
        } else {
            let zeta = cx.graph.ops().lookup("zeta")?;
            let s_node = cx.graph.int(s);
            let value = cx.graph.node(zeta, &[s_node]);
            let two = BigRational::from_integer(BigInt::from(2));
            let factor = BigRational::one() - rational_power(&two, 1_i64.saturating_sub(s))?;
            let factor = cx.graph.num(Number::rat(factor));
            cx.graph.node(core::MUL, &[factor, value])
        };
        let minus_one = cx.graph.int(-1);
        let mut all = constant;
        all.push(minus_one);
        all.push(eta);
        if let Some(shift) = shift {
            all.push(cx.graph.node(core::POW, &[base, shift]));
        }
        return Some(mul(cx.graph, &all));
    }
    if polynomial.is_empty() || ratio.is_zero() {
        return None;
    }
    let body = mul(cx.graph, &polynomial);
    if let Some(value) = reciprocal_geometric_sum(cx, body, k, low, &ratio) {
        if let Some(shift) = shift {
            constant.push(cx.graph.node(core::POW, &[base, shift]));
        }
        constant.push(value);
        return Some(mul(cx.graph, &constant));
    }
    if ratio.abs() >= BigRational::one() {
        return None;
    }
    // A polynomial in k times r^k.
    let mut gens = Gens::default();
    let gk = gens.index(cx.graph, k);
    let poly = from_term(cx.graph, &mut gens, body, Limits::default())?;
    let pure = poly.support().iter().all(|&g| {
        g == gk
            || gens
                .node(g)
                .is_some_and(|n| !cx.graph.depends_on(cx.graph.find(n), symbol))
    });
    if !pure {
        return None;
    }
    let coefficients = poly.coefficients_in(gk);
    if coefficients.len() > 13 {
        return None;
    }
    let mut pieces = Vec::new();
    for (p, coefficient) in coefficients.iter().enumerate() {
        if coefficient.is_zero() {
            continue;
        }
        let mut value = power_geometric_sum(p, &ratio);
        // Remove the terms below the lower bound.
        let mut r_power = BigRational::one();
        for j in 0..low {
            let j_power = BigRational::from_integer(BigInt::from(j).pow(u32::try_from(p).ok()?));
            let j_power = if p == 0 {
                BigRational::one()
            } else {
                j_power
            };
            value -= j_power * &r_power;
            r_power *= &ratio;
        }
        let c = to_term(cx.graph, &gens, coefficient);
        let v = cx.graph.num(Number::rat(value));
        pieces.push(mul(cx.graph, &[c, v]));
    }
    let mut all = constant;
    if let Some(shift) = shift {
        all.push(cx.graph.node(core::POW, &[base, shift]));
    }
    all.push(add(cx.graph, &pieces));
    Some(mul(cx.graph, &all))
}

/// A geometric factor times a rational term whose poles are linear.
fn reciprocal_geometric_sum(
    cx: &mut Cx<'_>,
    fraction: NodeId,
    k: NodeId,
    lower: i64,
    ratio: &BigRational,
) -> Option<NodeId> {
    // At ratio -1, each inverse power is conditionally or absolutely
    // convergent. At +1, the ordinary rational-sum kernel handles the case.
    if ratio.abs() > BigRational::one() || ratio.is_one() {
        return None;
    }
    let graph = &mut *cx.graph;
    let (numerator, denominator) = crate::rules::poly::rational_function_in(graph, fraction, k)?;
    if denominator.len() < 2 {
        return None;
    }
    let partial = crate::rules::poly::apart::apart(&numerator, &denominator)?;
    if !partial.quotient.is_empty() {
        return None;
    }
    let start = BigRational::from_integer(BigInt::from(lower));
    let prefix = ratio.pow(i32::try_from(lower).ok()?);
    let z = graph.num(Number::rat(ratio.clone()));
    let mut pieces = Vec::with_capacity(partial.pieces.len());
    for piece in partial.pieces {
        let ([offset, slope], [c]) = (piece.factor.as_slice(), piece.numerator.as_slice()) else {
            return None;
        };
        let a = &start + offset / slope;
        if !a.is_positive() {
            // A pole at or above the lower bound needs a different analysis.
            return None;
        }
        let power = graph.int(i64::from(piece.power));
        let coefficient = c / slope.pow(i32::try_from(piece.power).ok()?);
        let value = if lower == 1 && a.is_one() {
            let polylog = graph.ops().lookup("polylog")?;
            let factor = graph.num(Number::rat(coefficient));
            let tail = graph.node(polylog, &[power, z]);
            mul(graph, &[factor, tail])
        } else {
            let lerch = graph.ops().lookup("lerch")?;
            let factor = graph.num(Number::rat(coefficient * &prefix));
            let a = graph.num(Number::rat(a));
            let tail = graph.node(lerch, &[z, power, a]);
            mul(graph, &[factor, tail])
        };
        pieces.push(value);
    }
    Some(add(graph, &pieces))
}

/// `sum_{k>=low} c z^k / k!` with `z` the product of the geometric bases
/// (each raised to its positive integer slope): `exp(z)` less the terms
/// below `low`.
fn exponential_series(
    cx: &mut Cx<'_>,
    constant: &[NodeId],
    geometric: &[(NodeId, NodeId)],
    inverse_factorial: bool,
    polynomial: &[NodeId],
    k: NodeId,
    low: i64,
) -> Option<NodeId> {
    if !inverse_factorial || !polynomial.is_empty() {
        return None;
    }
    let symbol = cx.graph.symbol_of(k)?;
    let exp = cx.graph.ops().lookup("exp")?;
    let mut constants: Vec<NodeId> = constant.to_vec();
    let mut z_parts: Vec<NodeId> = Vec::new();
    for &(base, exponent) in geometric {
        let (scale, shift) = linear_in_index(cx.graph, exponent, k, symbol)?;
        let slope = match scale {
            | None => 1_i64,
            | Some(s) => cx.graph.number_of(s).and_then(Number::to_i64)?,
        };
        if !(1..=8).contains(&slope) {
            return None;
        }
        if let Some(shift) = shift {
            constants.push(cx.graph.node(core::POW, &[base, shift]));
        }
        z_parts.push(if slope == 1 {
            base
        } else {
            let e = cx.graph.int(slope);
            cx.graph.node(core::POW, &[base, e])
        });
    }
    let z = mul(cx.graph, &z_parts);
    let total = cx.graph.node(exp, &[z]);
    let mut pieces = vec![total];
    let mut factorial = BigInt::one();
    for j in 0..low {
        if j > 0 {
            factorial *= BigInt::from(j);
        }
        let weight = cx.graph.num(Number::rat(-BigRational::new(
            BigInt::one(),
            factorial.clone(),
        )));
        let exponent = cx.graph.int(j);
        let power = cx.graph.node(core::POW, &[z, exponent]);
        pieces.push(mul(cx.graph, &[weight, power]));
    }
    constants.push(add(cx.graph, &pieces));
    Some(mul(cx.graph, &constants))
}

/// `Σ c·sin(a k + b)`, `Σ c·cos(a k + b)` (finite), `Σ c·ln k` and
/// `Σ c·k^s` for `s` free of `k` (Hurwitz zeta).
fn special_sum(
    cx: &mut Cx<'_>,
    term: NodeId,
    k: NodeId,
    lower: NodeId,
    upper: NodeId,
    infinite_upper: bool,
) -> Option<NodeId> {
    let symbol = cx.graph.symbol_of(k)?;
    let depends = |cx: &Cx<'_>, n: NodeId| cx.graph.depends_on(cx.graph.find(n), symbol);
    let factors: Vec<NodeId> = if cx.graph.op(term) == core::MUL {
        cx.graph.children(term).to_vec()
    } else {
        vec![term]
    };
    let (constant, varying): (Vec<NodeId>, Vec<NodeId>) =
        factors.iter().partition(|&&n| !depends(cx, n));
    let &[core_term] = varying.as_slice() else {
        return None;
    };
    let (sin, cos, ln) = (
        cx.graph.ops().lookup("sin")?,
        cx.graph.ops().lookup("cos")?,
        cx.graph.ops().lookup("ln")?,
    );
    let op = cx.graph.op(core_term);
    let children = cx.graph.children(core_term).to_vec();
    let one = cx.graph.int(1);
    let two = cx.graph.int(2);
    let minus_one = cx.graph.int(-1);
    let value = if (op == sin || op == cos) && !infinite_upper {
        // u = a k + b
        let &[u] = children.as_slice() else {
            return None;
        };
        let parts = crate::rules::ode::coefficients_of(cx.graph, u, k)?;
        let [b, a] = parts.as_slice() else {
            return None;
        };
        let (a, b) = (*a, *b);
        // Σ_{L}^{U} = sin(a N/2) / sin(a/2) · f(b + a (L + U)/2), N = U - L + 1
        let neg_l = cx.graph.node(core::MUL, &[minus_one, lower]);
        let count = cx.graph.node(core::ADD, &[upper, neg_l, one]);
        let half = cx.graph.num(Number::fraction(1, 2)?);
        let half_an = cx.graph.node(core::MUL, &[half, a, count]);
        let top = cx.graph.node(sin, &[half_an]);
        let half_a = cx.graph.node(core::MUL, &[half, a]);
        let bottom = cx.graph.node(sin, &[half_a]);
        let inv = cx.graph.node(core::POW, &[bottom, minus_one]);
        let mid = cx.graph.node(core::ADD, &[lower, upper]);
        let shift = cx.graph.node(core::MUL, &[half, a, mid]);
        let phase = cx.graph.node(core::ADD, &[b, shift]);
        let wave = cx.graph.node(op, &[phase]);
        cx.graph.node(core::MUL, &[top, inv, wave])
    } else if op == ln && children == [k] && !infinite_upper {
        // Σ_{L}^{U} ln k = lgamma(U + 1) - lgamma(L)
        let lgamma = cx.graph.ops().lookup("lgamma")?;
        let up = cx.graph.node(core::ADD, &[upper, one]);
        let a = cx.graph.node(lgamma, &[up]);
        let b = cx.graph.node(lgamma, &[lower]);
        let neg_b = cx.graph.node(core::MUL, &[minus_one, b]);
        cx.graph.node(core::ADD, &[a, neg_b])
    } else if let (true, &[base, exponent]) = (op == core::POW, children.as_slice()) {
        // k^s with s free of k and not a natural number (Faulhaber's case).
        if base != k
            || depends(cx, exponent)
            || cx.graph.number_of(exponent).is_some_and(Number::is_integer)
        {
            return None;
        }
        let hurwitz = cx.graph.ops().lookup("hurwitz_zeta")?;
        let neg_s = cx.graph.node(core::MUL, &[minus_one, exponent]);
        let head = cx.graph.node(hurwitz, &[neg_s, lower]);
        if infinite_upper {
            // Converges for -s > 1, known numerically.
            let v = cx.graph.eval(neg_s, &Env::numeric(0.0))?;
            if v <= 1.0 {
                return None;
            }
            head
        } else {
            let up = cx.graph.node(core::ADD, &[upper, one]);
            let tail = cx.graph.node(hurwitz, &[neg_s, up]);
            let neg_tail = cx.graph.node(core::MUL, &[minus_one, tail]);
            cx.graph.node(core::ADD, &[head, neg_tail])
        }
    } else {
        return None;
    };
    let _ = two;
    let mut all = constant;
    all.push(value);
    let product = cx.graph.node(core::MUL, &all);
    Some(cx.simplify(product))
}

/// `sum_{k=lower}^{upper} r(k)` for a rational function `r` over `Q` whose
/// denominator splits into linear factors, by partial fractions:
/// `sum 1/(k + a)^m` is a difference of polygamma values (harmonic numbers
/// for `m = 1` and integer `a`). `upper = None` sums to infinity, which
/// requires the residues of the simple poles to cancel.
fn rational_sum(
    cx: &mut Cx<'_>,
    term: NodeId,
    k: NodeId,
    lower: NodeId,
    upper: Option<NodeId>,
) -> Option<NodeId> {
    let graph = &mut *cx.graph;
    let (numer, denom) = crate::rules::poly::rational_function_in(graph, term, k)?;
    if denom.len() < 2 {
        return None;
    }
    let parts = crate::rules::poly::apart::apart(&numer, &denom)?;
    if !parts.quotient.is_empty() && upper.is_none() {
        return None;
    }
    let polygamma = graph.ops().lookup("polygamma")?;
    let digamma = graph.ops().lookup("digamma")?;
    let harmonic = graph.ops().lookup("harmonic");
    let one = graph.int(1);
    // Simple poles must have residues summing to zero for convergence.
    let mut residue_sum = BigRational::zero();
    let mut pieces = Vec::new();
    for piece in &parts.pieces {
        // factor = p1 k + p0 = p1 (k + alpha); numerator c' constant.
        let ([p0, p1], [c]) = (piece.factor.as_slice(), piece.numerator.as_slice()) else {
            return None;
        };
        let alpha = p0 / p1;
        let mut scale = BigRational::one();
        for _ in 0..piece.power {
            scale /= p1;
        }
        let c = c * scale;
        let m = i64::from(piece.power);
        if m == 1 {
            residue_sum += &c;
        }
        let alpha_term = graph.num(Number::rat(alpha.clone()));
        let start = graph.node(core::ADD, &[lower, alpha_term]);
        let integer_shift = alpha.is_integer();
        // S(z) = sum_{j >= 0} 1/(z + j)^m, up to a constant for m = 1.
        let tail = |graph: &mut Graph, z: NodeId| -> NodeId {
            if m == 1 {
                // -digamma(z), or -harmonic(z - 1) for an integer shift.
                let value = match harmonic {
                    | Some(h) if integer_shift => {
                        let minus_one = graph.int(-1);
                        let before = graph.node(core::ADD, &[z, minus_one]);
                        graph.node(h, &[before])
                    },
                    | _ => graph.node(digamma, &[z]),
                };
                let minus_one = graph.int(-1);
                graph.node(core::MUL, &[minus_one, value])
            } else {
                let order = graph.int(m - 1);
                let value = graph.node(polygamma, &[order, z]);
                let mut factorial = BigInt::one();
                for j in 2..m {
                    factorial *= BigInt::from(j);
                }
                let sign = if m % 2 == 0 {
                    BigInt::one()
                } else {
                    -BigInt::one()
                };
                let coefficient = graph.num(Number::rat(BigRational::new(sign, factorial)));
                graph.node(core::MUL, &[coefficient, value])
            }
        };
        let from = tail(graph, start);
        let span = match upper {
            | Some(b) => {
                let after = graph.node(core::ADD, &[b, alpha_term, one]);
                let to = tail(graph, after);
                sub(graph, from, to)
            },
            | None => from,
        };
        let c = graph.num(Number::rat(c));
        pieces.push(graph.node(core::MUL, &[c, span]));
    }
    if upper.is_none() && !residue_sum.is_zero() {
        return None;
    }
    if let Some(b) = upper
        && !parts.quotient.is_empty()
    {
        let before = sub(graph, lower, one);
        for (p, coefficient) in parts.quotient.iter().enumerate() {
            if coefficient.is_zero() {
                continue;
            }
            let c = graph.num(Number::rat(coefficient.clone()));
            let up_to_upper = power_sum(graph, p, b);
            let up_to_before = power_sum(graph, p, before);
            let span = sub(graph, up_to_upper, up_to_before);
            pieces.push(graph.node(core::MUL, &[c, span]));
        }
    }
    let total = add(graph, &pieces);
    Some(cx.simplify(total))
}

/// The integer bounds of a sum or product if both are literal and the
/// range is small enough to write out.
fn literal_range(
    graph: &Graph,
    lower: NodeId,
    upper: NodeId,
) -> Option<(i64, i64)> {
    let (a, b) = (
        graph.number_of(lower)?.to_i64()?,
        graph.number_of(upper)?.to_i64()?,
    );
    (b.saturating_sub(a) <= 10_000).then_some((a, b))
}

/// Whether `bound` is a finite non-integer constant/literal (invalid as a
/// discrete sum or product bound).
fn is_non_integer_bound(
    graph: &Graph,
    bound: NodeId,
    infinity: Option<OpId>,
) -> bool {
    if infinity.is_some_and(|oo| graph.op(bound) == oo) {
        return false;
    }
    if let Some(n) = graph.number_of(bound) {
        return match n {
            | Number::Int(_) => false,
            | Number::Rat(r) => !r.is_integer(),
            | Number::Float(v) => v.is_finite() && (v - v.round()).abs() > 1e-12,
        };
    }
    if graph.free_symbols(graph.find(bound)).is_empty()
        && let Some(v) = graph.eval(bound, &Env::numeric(0.0))
        && v.is_finite()
        && (v - v.round()).abs() > 1e-12
    {
        return true;
    }
    false
}

fn sum(
    cx: &mut Cx<'_>,
    args: &[NodeId],
) -> Option<NodeId> {
    let &[f, k, raw_lower, raw_upper] = args else {
        return None;
    };
    let infinity = cx.graph.ops().lookup("oo");
    let (lower, upper) = if let Some(oo) = infinity {
        (
            super::normalize_inf_bound(cx.graph, raw_lower, Some(k), oo),
            super::normalize_inf_bound(cx.graph, raw_upper, Some(k), oo),
        )
    } else {
        (raw_lower, raw_upper)
    };
    let (lower, upper) = (best(cx.graph, lower)?, best(cx.graph, upper)?);
    if is_non_integer_bound(cx.graph, lower, infinity)
        || is_non_integer_bound(cx.graph, upper, infinity)
    {
        return None;
    }
    if let Some((a, b)) = literal_range(cx.graph, lower, upper) {
        let body = best(cx.graph, f)?;
        let terms: Vec<NodeId> = (a..=b)
            .map(|value| {
                let v = cx.graph.int(value);
                cx.graph.substitute(body, k, v)
            })
            .collect();
        return Some(add(cx.graph, &terms));
    }
    if let Some(found) = symbolic_sum(cx, f, k, lower, upper) {
        return Some(found);
    }
    let infinity = cx.graph.ops().lookup("oo");
    if infinity.is_some_and(|oo| cx.graph.op(upper) == oo) {
        return None;
    }
    let body = best(cx.graph, f)?;
    super::indefinite::definite_sum(cx, body, k, lower, upper)
}

fn telescoping_rational_product_oo(
    cx: &mut Cx<'_>,
    body: NodeId,
    k: NodeId,
    lower: NodeId,
) -> Option<NodeId> {
    use num_bigint::BigInt;
    use num_rational::BigRational;
    use num_traits::One;
    use num_traits::ToPrimitive;
    use num_traits::Zero;

    let lo_int = cx.graph.number_of(lower)?.to_i64()?;
    let (numer_q, denom_q) = crate::rules::poly::rational_function_in(cx.graph, body, k)?;
    let (mut num_lead, num_facs) = crate::rules::poly::univariate::factor(&numer_q);
    let (mut den_lead, den_facs) = crate::rules::poly::univariate::factor(&denom_q);

    let mut a_shifts: Vec<BigRational> = Vec::new();
    let mut b_shifts: Vec<BigRational> = Vec::new();
    for (z, m) in num_facs {
        if z.len() != 2 {
            return None;
        }
        let c0 = BigRational::from_integer(z[0].clone());
        let c1 = BigRational::from_integer(z[1].clone());
        let shift = c0 / &c1;
        for _ in 0..m {
            num_lead *= &c1;
            a_shifts.push(shift.clone());
        }
    }
    for (z, m) in den_facs {
        if z.len() != 2 {
            return None;
        }
        let c0 = BigRational::from_integer(z[0].clone());
        let c1 = BigRational::from_integer(z[1].clone());
        let shift = c0 / &c1;
        for _ in 0..m {
            den_lead *= &c1;
            b_shifts.push(shift.clone());
        }
    }
    if a_shifts.len() != b_shifts.len() || num_lead != den_lead {
        return None;
    }
    let sum_a: BigRational = a_shifts.iter().sum();
    let sum_b: BigRational = b_shifts.iter().sum();
    if sum_a != sum_b {
        return None;
    }
    // Check all lo + shift > 0 and are integers for exact factorial evaluation
    let lo_rat = BigRational::from_integer(BigInt::from(lo_int));
    let mut result = BigRational::one();
    let factorial_rat = |n: i64| -> Option<BigRational> {
        if n <= 0 {
            return None;
        }
        let mut acc = BigInt::one();
        for i in 2..n {
            acc *= i;
        }
        Some(BigRational::from_integer(acc))
    };
    for b in &b_shifts {
        let arg = &lo_rat + b;
        if !arg.is_integer() || arg <= BigRational::zero() {
            return None;
        }
        result *= factorial_rat(arg.to_integer().to_i64()?)?;
    }
    for a in &a_shifts {
        let arg = &lo_rat + a;
        if !arg.is_integer() || arg <= BigRational::zero() {
            return None;
        }
        result /= factorial_rat(arg.to_integer().to_i64()?)?;
    }
    Some(cx.graph.num(Number::rat(result)))
}

fn product(
    cx: &mut Cx<'_>,
    args: &[NodeId],
) -> Option<NodeId> {
    let &[f, k, raw_lower, raw_upper] = args else {
        return None;
    };
    let infinity = cx.graph.ops().lookup("oo");
    let (lower, upper) = if let Some(oo) = infinity {
        (
            super::normalize_inf_bound(cx.graph, raw_lower, Some(k), oo),
            super::normalize_inf_bound(cx.graph, raw_upper, Some(k), oo),
        )
    } else {
        (raw_lower, raw_upper)
    };
    let (lower, upper) = (best(cx.graph, lower)?, best(cx.graph, upper)?);
    if is_non_integer_bound(cx.graph, lower, infinity)
        || is_non_integer_bound(cx.graph, upper, infinity)
    {
        return None;
    }
    let body = best(cx.graph, f)?;
    let graph = &mut *cx.graph;
    if let Some((a, b)) = literal_range(graph, lower, upper) {
        let factors: Vec<NodeId> = (a..=b)
            .map(|value| {
                let v = graph.int(value);
                graph.substitute(body, k, v)
            })
            .collect();
        return Some(mul(graph, &factors));
    }
    let symbol = graph.symbol_of(k)?;
    let one = graph.int(1);
    if !graph.depends_on(graph.find(body), symbol) {
        // c^(upper - lower + 1)
        let span = sub(graph, upper, lower);
        let count = graph.node(core::ADD, &[span, one]);
        return Some(graph.node(core::POW, &[body, count]));
    }
    if body == k {
        // upper! / (lower - 1)!
        let factorial = graph.ops().lookup("factorial")?;
        let top = graph.node(factorial, &[upper]);
        let before = sub(graph, lower, one);
        let bottom = graph.node(factorial, &[before]);
        let minus_one = graph.int(-1);
        let inverse = graph.node(core::POW, &[bottom, minus_one]);
        return Some(mul(graph, &[top, inverse]));
    }
    let infinity = graph.ops().lookup("oo");
    if infinity.is_some_and(|oo| graph.op(upper) == oo) {
        if let Some(exact) = telescoping_rational_product_oo(cx, body, k, lower) {
            return Some(exact);
        }
        let n_sym = cx.graph.interner_mut().fresh_symbol("N");
        cx.graph.assume(
            n_sym,
            crate::graph::Facts::POSITIVE | crate::graph::Facts::INTEGER,
        );
        let n_node = cx.graph.symbol_node(n_sym);
        let finite_prod = super::indefinite::definite_product(cx, body, k, lower, n_node)?;
        let limit_op = cx.graph.ops().lookup("limit")?;
        let lim_req = cx.graph.node(limit_op, &[finite_prod, n_node, upper]);
        return Some(cx.simplify(lim_req));
    }
    super::indefinite::definite_product(cx, body, k, lower, upper)
}

/// The numeric value of `lim_{k→∞} e`, if the limit engine finds one.
fn limit_value(
    cx: &mut Cx<'_>,
    ops: SeriesOps,
    e: NodeId,
    k: NodeId,
) -> Option<f64> {
    let infinity = cx.graph.node(ops.infinity, &[]);
    let limit = limit_at(cx, ops.functions, ops.infinity, e, k, infinity, Side::Both)?;
    cx.graph.eval(limit, &Env::numeric(0.0))
}

/// Whether `sum_k a_k` converges, by a battery of tests in order of cost:
///
/// 1. divergence test: `a_k ↛ 0` diverges;
/// 2. ratio test and 3. root test (decisive away from 1);
/// 4. alternating series (Leibniz): `(-1)^k b_k` with `b_k ↓ 0`;
/// 5. limit comparison with `k^-p`, `p = lim -ln|a_k| / ln k`;
/// 6. Cauchy condensation for terms with logarithms
///    (`sum a_k` ~ `sum 2^k a_{2^k}` for decreasing positive terms),
///    which decides the borderline `p = 1` cases such as `1/(k ln(k)^2)`.
fn converges(
    cx: &mut Cx<'_>,
    ops: SeriesOps,
    args: &[NodeId],
) -> Option<NodeId> {
    let &[f, k] = args else {
        return None;
    };
    // The index is a positive integer, which lets `abs` and `ln` simplify.
    let fresh = cx.graph.interner_mut().fresh_symbol("k");
    cx.graph.assume(
        fresh,
        crate::graph::Facts::POSITIVE | crate::graph::Facts::INTEGER,
    );
    let index = cx.graph.symbol_node(fresh);
    let f = cx.graph.substitute(f, k, index);
    let verdict = convergence(cx, ops, f, index, 0)?;
    Some(cx.graph.lit(Payload::Bool(verdict)))
}

fn convergence(
    cx: &mut Cx<'_>,
    ops: SeriesOps,
    f: NodeId,
    k: NodeId,
    depth: u32,
) -> Option<bool> {
    let term = cx.simplify(f);
    let abs = cx.graph.ops().lookup("abs")?;
    let ln = cx.graph.ops().lookup("ln")?;
    // |a_k|: the term itself (or its negative) when its sign is eventually
    // fixed, which keeps it simplifiable; `abs` otherwise.
    let same_sign = eventually_one_sign(cx, term, k);
    let magnitude = match sample_sign(cx, term, k) {
        | Some(true) if same_sign => term,
        | Some(false) if same_sign => {
            let minus_one = cx.graph.int(-1);
            let negated = cx.graph.node(core::MUL, &[minus_one, term]);
            cx.simplify(negated)
        },
        | _ => cx.graph.node(abs, &[term]),
    };

    // 1. Divergence test.
    if let Some(v) = limit_value(cx, ops, magnitude, k)
        && (v.is_nan() || v > 1e-12)
    {
        return (!v.is_nan()).then_some(false);
    }

    // 2./3. Ratio and root tests. Both quantities are first estimated
    // numerically far out, which decides clear cases cheaply; the symbolic
    // limit is taken only when that is inconclusive. A term whose base and
    // exponent both vary with k (`(k/(2k+1))^k`) goes to the root test
    // first, where it simplifies.
    let graph = &mut *cx.graph;
    let one = graph.int(1);
    let minus_one = graph.int(-1);
    let next_index = graph.node(core::ADD, &[k, one]);
    let next = graph.substitute(magnitude, k, next_index);
    let inverse = graph.node(core::POW, &[magnitude, minus_one]);
    let quotient = graph.node(core::MUL, &[next, inverse]);
    let ratio = cx.simplify(quotient);
    let graph = &mut *cx.graph;
    let reciprocal = graph.node(core::POW, &[k, minus_one]);
    let raw_root = graph.node(core::POW, &[magnitude, reciprocal]);
    let root = cx.simplify(raw_root);
    for test in [ratio, root] {
        if let Some(v) = settled_value(cx, test, k)
            && (v - 1.0).abs() > 0.05
        {
            return Some(v < 1.0);
        }
    }
    let tests = if varying_power(cx.graph, term, k) {
        [root, ratio]
    } else {
        [ratio, root]
    };
    for test in tests {
        if let Some(v) = limit_value(cx, ops, test, k)
            && (v - 1.0).abs() > 1e-9
        {
            return Some(v < 1.0);
        }
    }

    // 4. Alternating series test: the sign alternates and |a_k| decreases
    // to zero (checked on a long stretch of indices).
    if alternates_and_decreases(cx, term, k) {
        return Some(true);
    }

    // 5. Limit comparison with a p-series.
    let graph = &mut *cx.graph;
    let minus_one = graph.int(-1);
    let log_magnitude = graph.node(ln, &[magnitude]);
    let log_k = graph.node(ln, &[k]);
    let inverse_log_k = graph.node(core::POW, &[log_k, minus_one]);
    let neg = graph.node(core::MUL, &[minus_one, log_magnitude, inverse_log_k]);
    let exponent = limit_value(cx, ops, neg, k);
    if let Some(p) = exponent.filter(|p| p.is_finite()) {
        if p > 1.0 + 1e-9 {
            return Some(true);
        }
        if p < 1.0 - 1e-9 && same_sign {
            return Some(false);
        }
    }

    // p = 1 exactly: compare with 1/k directly, then condense.
    if same_sign {
        let weighted = cx.graph.node(core::MUL, &[k, magnitude]);
        if let Some(v) = limit_value(cx, ops, weighted, k)
            && v.is_finite()
            && v > 1e-12
        {
            return Some(false);
        }
        if depth < 4 {
            let graph = &mut *cx.graph;
            let two = graph.int(2);
            let power = graph.node(core::POW, &[two, k]);
            let at_power = graph.substitute(magnitude, k, power);
            let ln_power = graph.node(ln, &[power]);
            let ln_two = graph.node(ln, &[two]);
            let k_ln_two = graph.node(core::MUL, &[k, ln_two]);
            let at_power = graph.replace_subterm(at_power, ln_power, k_ln_two);
            let condensed = graph.node(core::MUL, &[power, at_power]);
            return convergence(cx, ops, condensed, k, depth.saturating_add(1));
        }
    }
    None
}

/// Samples of `e` at integer `k` from `from` on.
fn samples(
    cx: &Cx<'_>,
    e: NodeId,
    k: NodeId,
    from: i32,
    count: i32,
) -> Option<Vec<f64>> {
    let symbol = cx.graph.symbol_of(k)?;
    (from..from.saturating_add(count))
        .map(|i| {
            let mut env = Env::numeric(0.0);
            env.bind(symbol, f64::from(i));
            cx.graph.eval(e, &env).filter(|v| v.is_finite())
        })
        .collect()
}

/// The value `e` settles to at large `k`, judged from samples at
/// `k = 10^3 .. 10^6`: `None` unless they agree to within 1%.
fn settled_value(
    cx: &Cx<'_>,
    e: NodeId,
    k: NodeId,
) -> Option<f64> {
    let symbol = cx.graph.symbol_of(k)?;
    let values: Option<Vec<f64>> = [1e3, 1e4, 1e5, 1e6]
        .iter()
        .map(|&at| {
            let mut env = Env::numeric(0.0);
            env.bind(symbol, at);
            cx.graph.eval(e, &env).filter(|v| v.is_finite())
        })
        .collect();
    let values = values?;
    let last = *values.last()?;
    let spread = values.iter().map(|v| (v - last).abs()).fold(0.0, f64::max);
    (spread <= 0.01 * last.abs().max(1e-3)).then_some(last)
}

/// Whether `e` contains a power whose base and exponent both depend on `k`.
fn varying_power(
    graph: &Graph,
    e: NodeId,
    k: NodeId,
) -> bool {
    let Some(symbol) = graph.symbol_of(k) else {
        return false;
    };
    let depends = |n: NodeId| graph.depends_on(graph.find(n), symbol);
    let mut stack = vec![e];
    let mut seen = std::collections::HashSet::new();
    while let Some(n) = stack.pop() {
        if !seen.insert(n) {
            continue;
        }
        if let (true, &[base, exponent]) = (graph.op(n) == core::POW, graph.children(n))
            && depends(base)
            && depends(exponent)
        {
            return true;
        }
        stack.extend_from_slice(graph.children(n));
    }
    false
}

/// Whether `e` is positive at a large index.
fn sample_sign(
    cx: &Cx<'_>,
    e: NodeId,
    k: NodeId,
) -> Option<bool> {
    samples(cx, e, k, 100, 1).and_then(|v| v.first().map(|x| *x > 0.0))
}

fn eventually_one_sign(
    cx: &Cx<'_>,
    term: NodeId,
    k: NodeId,
) -> bool {
    samples(cx, term, k, 50, 200)
        .is_some_and(|v| v.iter().all(|x| *x > 0.0) || v.iter().all(|x| *x < 0.0))
}

fn alternates_and_decreases(
    cx: &Cx<'_>,
    term: NodeId,
    k: NodeId,
) -> bool {
    let Some(values) = samples(cx, term, k, 20, 400) else {
        return false;
    };
    values.windows(2).all(|w| {
        let (a, b) = (w[0], w[1]);
        a * b < 0.0 && b.abs() <= a.abs()
    }) && values.last().is_some_and(|v| v.abs() < values[0].abs())
}

/// Symbolic kernel for every request of this module.
pub(super) struct SeriesKernel {
    pub(super) ops: SeriesOps,
}

impl Kernel for SeriesKernel {
    fn ops(&self) -> Vec<OpId> {
        let o = self.ops;
        vec![
            o.taylor,
            o.laurent,
            o.fourier,
            o.sum,
            o.product,
            o.converges,
        ]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let op = cx.graph.op(node);
        let args = cx.graph.children(node).to_vec();
        let o = self.ops;
        if op == o.taylor {
            taylor(cx, o, &args).map_or(Outcome::Pass, Outcome::Pinned)
        } else if op == o.laurent {
            laurent(cx, o, &args).map_or(Outcome::Pass, Outcome::Pinned)
        } else if op == o.fourier {
            fourier(cx, o, &args).map_or(Outcome::Pass, Outcome::Equal)
        } else if op == o.sum {
            sum(cx, &args).map_or(Outcome::Pass, Outcome::Equal)
        } else if op == o.product {
            product(cx, &args).map_or(Outcome::Pass, Outcome::Equal)
        } else {
            converges(cx, o, &args).map_or(Outcome::Pass, Outcome::Equal)
        }
    }
}

/// Numeric kernel for `sum` and `product`.
pub(super) struct NumericSum {
    pub(super) sum: OpId,
    pub(super) product: OpId,
}

impl Kernel for NumericSum {
    fn ops(&self) -> Vec<OpId> {
        vec![self.sum, self.product]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        if !cx.env.numeric {
            return Outcome::Pass;
        }
        // Already evaluated in this run.
        if cx.graph.approx(cx.graph.find(node)).is_some() {
            return Outcome::Pass;
        }
        let graph = &mut *cx.graph;
        let heavy = |g: &Graph, n: NodeId| g.ops().get(g.op(n)).flags.has(OpFlags::HEAVY);
        if graph.enodes(graph.find(node)).any(|n| !heavy(graph, n)) {
            return Outcome::Pass;
        }
        let &[f, k, lower, upper] = graph.children(node) else {
            return Outcome::Pass;
        };
        let is_sum = graph.op(node) == self.sum;
        let (Some(symbol), Some(term)) = (graph.symbol_of(k), best(graph, f)) else {
            return Outcome::Pass;
        };
        let bound =
            |graph: &mut Graph, n: NodeId| best(graph, n).and_then(|t| graph.eval(t, cx.env));
        let (Some(a), Some(b)) = (bound(graph, lower), bound(graph, upper)) else {
            return Outcome::Pass;
        };
        if (a.is_finite() && (a - a.round()).abs() > 1e-12)
            || (b.is_finite() && (b - b.round()).abs() > 1e-12)
        {
            return Outcome::Pass;
        }
        let mut inputs = vec![symbol];
        let mut values = vec![0.0];
        for &(s, v) in cx.env.bindings() {
            if s != symbol {
                inputs.push(s);
                values.push(v);
            }
        }
        let Ok(compiled) = crate::backend::compile(graph, term, &inputs) else {
            return Outcome::Pass;
        };
        let at = |index: f64| {
            let mut args = values.clone();
            if let Some(slot) = args.first_mut() {
                *slot = index;
            }
            compiled.call(&args)
        };
        if a.fract() != 0.0 || !a.is_finite() {
            return Outcome::Pass;
        }
        #[allow(
            clippy::cast_possible_truncation,
            reason = "precision/range checked by caller invariants"
        )]
        let from = a as i64;
        let tolerance = cx.env.tolerance.max(1e-14);
        if b == f64::INFINITY && is_sum {
            let result = sum_to_infinity(at, from, tolerance, 300_000);
            return if result.value.is_finite() && result.error.is_finite() {
                Outcome::Approx(Ball {
                    mid: result.value,
                    rad: result.error,
                })
            } else {
                Outcome::Pass
            };
        }
        if !b.is_finite() || b.fract() != 0.0 || b - a > 5e7 {
            return Outcome::Pass;
        }
        #[allow(
            clippy::cast_possible_truncation,
            reason = "precision/range checked by caller invariants"
        )]
        let to = b as i64;
        let value = if is_sum {
            sum_range(at, from, to)
        } else {
            #[allow(
                clippy::cast_precision_loss,
                reason = "precision/range checked by caller invariants"
            )]
            (from..=to).fold(1.0, |acc, index| acc * at(index as f64))
        };
        if value.is_finite() {
            Outcome::Approx(Ball {
                mid: value,
                rad: f64::EPSILON * value.abs() * (b - a + 1.0),
            })
        } else {
            Outcome::Pass
        }
    }

    fn revisit(&self) -> bool {
        true
    }
}
