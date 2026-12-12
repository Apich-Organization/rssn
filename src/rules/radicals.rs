//! Radicals: denesting and rationalising denominators.
//!
//! * `√(a + b√c)` with rational `a, b, c` denests when `d = a² - b²c` is
//!   the square of a rational: `√(a + b√c) = √((a + √d)/2) + sign(b)
//!   √((a - √d)/2)` (a kernel, so it happens automatically; also the
//!   operator `denest_sqrt(e)`).
//! * `simplify_radicals(e)`: denesting everywhere, and denominators
//!   `p + q√c` multiplied by their conjugate.

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

use crate::graph::Arity;
use crate::graph::Cx;
use crate::graph::DimRule;
use crate::graph::Graph;
use crate::graph::Kernel;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::OpDescriptor;
use crate::graph::OpFlags;
use crate::graph::OpId;
use crate::graph::Outcome;
use crate::graph::RuleError;
use crate::graph::RuleSet;
use crate::graph::Tier;
use crate::graph::id::FastMap;
use crate::graph::op::core;
use crate::graph::rule::Installer;

/// The radicals rule set.
#[must_use]
pub fn radicals() -> RuleSet {
    RuleSet::new("radicals", install)
}

fn install(i: &mut Installer<'_>) -> Result<(), RuleError> {
    let identity = |a: &[f64]| a.first().copied().unwrap_or(f64::NAN);
    let denest = i.op(OpDescriptor::new("denest_sqrt", Arity::Fixed(1))
        .flags(OpFlags::HEAVY)
        .cost(100)
        .eval(identity)
        .doc("`denest_sqrt(expr)`: denests nested square roots in `expr` (e.g. `sqrt(a + b*sqrt(c))`) into simpler radical sums when possible."))?;
    let simplify = i.op(OpDescriptor::new("simplify_radicals", Arity::Fixed(1))
        .flags(OpFlags::HEAVY)
        .cost(100)
        .eval(identity)
        .doc("`simplify_radicals(expr)`: simplifies radical expressions in `expr` by denesting nested roots and combining or rationalizing surds."))?;
    // Both requests rewrite the expression into an equal one.
    i.dim(denest, DimRule::Same(0));
    i.dim(simplify, DimRule::Same(0));
    i.kernel(
        "radicals/requests",
        Tier::Reduce,
        Requests { denest, simplify },
    );
    i.kernel("radicals/denest", Tier::Normalize, Denest);
    Ok(())
}

fn rational_sqrt(r: &BigRational) -> Option<BigRational> {
    if r.is_negative() {
        return None;
    }
    let (n, d) = (r.numer().sqrt(), r.denom().sqrt());
    (&n * &n == *r.numer() && &d * &d == *r.denom()).then(|| BigRational::new(n, d))
}

/// `(p, q, c)` with `e = p + q √c`, all rational, `c` positive and not a
/// rational square.
fn split_quadratic(
    graph: &Graph,
    e: NodeId,
) -> Option<(BigRational, BigRational, BigRational)> {
    let half = BigRational::new(BigInt::from(1), BigInt::from(2));
    let two_int = BigInt::from(2);
    let surd = |n: NodeId| -> Option<(BigRational, BigRational)> {
        // q √c, √c, or b^(k/2) with odd k (e.g. 2^(3/2) = 2*√2).
        let factors: Vec<NodeId> = if graph.op(n) == core::MUL {
            graph.children(n).to_vec()
        } else {
            vec![n]
        };
        let mut q = BigRational::from_integer(BigInt::from(1));
        let mut c = None;
        for f in factors {
            if let Some(v) = graph.number_of(f).and_then(Number::to_rational) {
                q *= v;
            } else if let Some(base) = as_sqrt(graph, f) {
                if c.is_some() {
                    return None;
                }
                c = Some(graph.number_of(base)?.to_rational()?);
            } else if let (true, &[base, exp]) = (graph.op(f) == core::POW, graph.children(f)) {
                let e = graph.number_of(exp)?.to_rational()?;
                if *e.denom() != two_int || c.is_some() {
                    return None;
                }
                let b = graph.number_of(base)?.to_rational()?;
                if e != half {
                    // e = (2k + 1)/2 -> b^e = b^k * b^(1/2)
                    let k = (e.numer() - BigInt::from(1)) / &two_int;
                    let k_i32 = i32::try_from(&k).ok()?;
                    if k_i32 < 0 && b.is_zero() {
                        return None;
                    }
                    q *= b.pow(k_i32);
                }
                c = Some(b);
            } else {
                return None;
            }
        }
        Some((q, c?))
    };
    let terms: Vec<NodeId> = if graph.op(e) == core::ADD {
        graph.children(e).to_vec()
    } else {
        vec![e]
    };
    let mut p = BigRational::zero();
    let mut found = None;
    for t in terms {
        if let Some(v) = graph.number_of(t).and_then(Number::to_rational) {
            p += v;
        } else {
            let (q, c) = surd(t)?;
            match &mut found {
                | None => found = Some((q, c)),
                | Some((q0, c0)) if *c0 == c => *q0 += q,
                | Some(_) => return None,
            }
        }
    }
    let (q, c) = found?;
    (c.is_positive() && rational_sqrt(&c).is_none()).then_some((p, q, c))
}

fn rat(
    graph: &mut Graph,
    r: BigRational,
) -> NodeId {
    graph.num(Number::rat(r))
}

fn sqrt_of(
    graph: &mut Graph,
    r: BigRational,
) -> Option<NodeId> {
    if let Some(s) = rational_sqrt(&r) {
        return Some(rat(graph, s));
    }
    let base = rat(graph, r);
    let half = graph.num(Number::fraction(1, 2)?);
    Some(graph.node(core::POW, &[base, half]))
}

/// `√(p + q √c)` denested, if possible.
fn denest(
    graph: &mut Graph,
    radicand: NodeId,
) -> Option<NodeId> {
    let (p, q, c) = split_quadratic(graph, radicand)?;
    let d = &p * &p - &q * &q * &c;
    let root_d = rational_sqrt(&d)?;
    let two = BigRational::from_integer(BigInt::from(2));
    let (u, v) = ((&p + &root_d) / &two, (&p - &root_d) / &two);
    if u.is_negative() || v.is_negative() {
        return None;
    }
    let (su, sv) = (sqrt_of(graph, u)?, sqrt_of(graph, v)?);
    let sv = if q.is_negative() {
        let minus = graph.int(-1);
        graph.node(core::MUL, &[minus, sv])
    } else {
        sv
    };
    Some(graph.node(core::ADD, &[su, sv]))
}

/// Checks whether the expanded tree fits in the direct traversal's work bound.
fn fits_tree(
    graph: &Graph,
    node: NodeId,
    remaining: &mut usize,
) -> bool {
    let Some(left) = remaining.checked_sub(1) else {
        return false;
    };
    *remaining = left;
    graph
        .children(node)
        .iter()
        .all(|&child| fits_tree(graph, child, remaining))
}

/// Rewrites a small tree whose expanded size is already bounded.
fn rewrite_small(
    graph: &mut Graph,
    node: NodeId,
    f: &dyn Fn(&mut Graph, NodeId) -> Option<NodeId>,
) -> NodeId {
    let children = graph.children(node).to_vec();
    let op = graph.op(node);
    let new: Vec<NodeId> = children
        .iter()
        .map(|&child| rewrite_small(graph, child, f))
        .collect();
    let rebuilt = if new == children {
        node
    } else {
        graph.try_node(op, &new).unwrap_or(node)
    };
    f(graph, rebuilt).unwrap_or(rebuilt)
}

/// Applies `f` bottom-up, reusing results whenever expanded traversal is large.
fn rewrite(
    graph: &mut Graph,
    e: NodeId,
    f: &dyn Fn(&mut Graph, NodeId) -> Option<NodeId>,
) -> NodeId {
    // Bound visits, not distinct nodes: a small shared graph can expand to a
    // large tree. The read-only probe also limits the recursive descent depth.
    const SMALL_TREE_VISITS: usize = 64;
    let mut remaining = SMALL_TREE_VISITS;
    if fits_tree(graph, e, &mut remaining) {
        return rewrite_small(graph, e, f);
    }
    let mut rewritten = FastMap::<NodeId, NodeId>::default();
    let mut stack = vec![(e, false)];
    while let Some((node, expanded)) = stack.pop() {
        if rewritten.contains_key(&node) {
            continue;
        }
        let children = graph.children(node);
        if !expanded && !children.is_empty() {
            stack.push((node, true));
            stack.extend(
                children
                    .iter()
                    .rev()
                    .filter(|c| !rewritten.contains_key(c))
                    .map(|&c| (c, false)),
            );
            continue;
        }
        let rewritten_child = |&child: &NodeId| rewritten.get(&child).copied().unwrap_or(child);
        let rebuilt = if children
            .iter()
            .any(|child| rewritten_child(child) != *child)
        {
            let new: Vec<NodeId> = children.iter().map(rewritten_child).collect();
            graph.try_node(graph.op(node), &new).unwrap_or(node)
        } else {
            node
        };
        let result = f(graph, rebuilt).unwrap_or(rebuilt);
        rewritten.insert(node, result);
    }
    rewritten.get(&e).copied().unwrap_or(e)
}

fn as_sqrt(
    graph: &Graph,
    n: NodeId,
) -> Option<NodeId> {
    let sqrt = graph.ops().lookup("sqrt");
    match graph.children(n) {
        | &[base] if Some(graph.op(n)) == sqrt => Some(base),
        | &[base, exp]
            if graph.op(n) == core::POW
                && graph.number_of(exp).and_then(Number::to_rational)
                    == Some(BigRational::new(BigInt::from(1), BigInt::from(2))) =>
        {
            Some(base)
        },
        | _ => None,
    }
}

fn denest_node(
    graph: &mut Graph,
    n: NodeId,
) -> Option<NodeId> {
    let base = as_sqrt(graph, n)?;
    denest(graph, base)
}

/// Factors a positive integer `m` into `(s, k)` such that `m = s^2 * k`
/// with `k` square-free (up to trial-division bound `1_000_000`).
fn split_square_free(m: &BigInt) -> Option<(BigInt, BigInt)> {
    if !m.is_positive() {
        return None;
    }
    let root = m.sqrt();
    if &root * &root == *m {
        return Some((root, BigInt::one()));
    }
    let mut rem = u128::try_from(m).ok()?;
    let mut square = 1u128;
    let mut d = 2u128;
    const MAX_TRIAL_DIVISOR: u128 = 1_000_000;
    while d <= MAX_TRIAL_DIVISOR && d.saturating_mul(d) <= rem {
        let sq = d * d;
        while rem.is_multiple_of(sq) {
            rem /= sq;
            square *= d;
        }
        d += if d == 2 { 1 } else { 2 };
    }
    let rem_big = BigInt::from(rem);
    let rem_root = rem_big.sqrt();
    if &rem_root * &rem_root == rem_big {
        return Some((BigInt::from(square) * rem_root, BigInt::one()));
    }
    Some((BigInt::from(square), rem_big))
}

/// Extracts square factors from `sqrt(r)` / `r^(1/2)` for positive rational `r`:
/// `sqrt(num / den) = (s / den) * sqrt(k)`.
fn extract_square_node(
    graph: &mut Graph,
    n: NodeId,
) -> Option<NodeId> {
    let base = as_sqrt(graph, n)?;
    let r = graph.number_of(base)?.to_rational()?;
    if !r.is_positive() {
        return None;
    }
    let m = r.numer() * r.denom();
    let (square, rem) = split_square_free(&m)?;
    let coeff = BigRational::new(square, r.denom().clone());
    if coeff.is_one() && rem == *r.numer() && r.denom().is_one() {
        return None;
    }
    if rem.is_one() {
        return Some(rat(graph, coeff));
    }
    let root = sqrt_of(graph, BigRational::from_integer(rem))?;
    if coeff.is_one() {
        Some(root)
    } else {
        let c_node = rat(graph, coeff);
        Some(graph.node(core::MUL, &[c_node, root]))
    }
}

/// `1/(p + q√c) = (p - q√c)/(p² - q²c)`.
fn rationalise(
    graph: &mut Graph,
    n: NodeId,
) -> Option<NodeId> {
    let &[base, exp] = graph.children(n) else {
        return None;
    };
    if graph.op(n) != core::POW || graph.number_of(exp).and_then(Number::to_i64) != Some(-1) {
        return None;
    }
    let (p, q, c) = split_quadratic(graph, base)?;
    let norm = &p * &p - &q * &q * &c;
    if norm.is_zero() {
        return None;
    }
    let p_n = rat(graph, &p / &norm);
    let q_n = rat(graph, -(&q / &norm));
    let root = sqrt_of(graph, c)?;
    let surd = graph.node(core::MUL, &[q_n, root]);
    Some(graph.node(core::ADD, &[p_n, surd]))
}

struct Requests {
    denest: OpId,
    simplify: OpId,
}

impl Kernel for Requests {
    fn ops(&self) -> Vec<OpId> {
        vec![self.denest, self.simplify]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let &[e] = cx.graph.children(node) else {
            return Outcome::Pass;
        };
        let Some(e) = crate::rules::poly::best(cx.graph, e) else {
            return Outcome::Pass;
        };
        let op = cx.graph.op(node);
        let rewritten = if op == self.denest {
            rewrite(cx.graph, e, &denest_node)
        } else {
            let step1 = rewrite(cx.graph, e, &extract_square_node);
            let step2 = rewrite(cx.graph, step1, &denest_node);
            let step3 = rewrite(cx.graph, step2, &rationalise);
            rewrite(cx.graph, step3, &extract_square_node)
        };
        let simplified = cx.simplify(rewritten);
        Outcome::Pinned(simplified)
    }
}

/// Automatic denesting of `√(a + b√c)`.
struct Denest;

impl Kernel for Denest {
    fn ops(&self) -> Vec<OpId> {
        vec![core::POW]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        denest_node(cx.graph, node).map_or(Outcome::Pass, Outcome::Equal)
    }
}

#[cfg(test)]
mod tests {
    use crate::rules::testing::eval;
    use crate::rules::testing::simplify;

    #[test]
    fn denesting_and_rationalising() {
        let rules = crate::rules::standard();
        let run = |src: &str| simplify(&rules, src);
        // The results are free of nested radicals and equal in value.
        let nested = |text: &str| {
            text.matches("^(1/2)").count() > 0
                && text.contains(")^(1/2)")
                && text.contains(" + ")
                && text.starts_with('(')
        };
        for (src, want) in [
            ("denest_sqrt((3 + 2*2^(1/2))^(1/2))", 2.0_f64.sqrt() + 1.0),
            (
                "denest_sqrt((5 - 2*6^(1/2))^(1/2))",
                3.0_f64.sqrt() - 2.0_f64.sqrt(),
            ),
        ] {
            let got = run(src);
            assert!(!nested(&got), "{got}");
            assert!(
                (eval(&rules, &got, &[]) - want).abs() < 1e-12,
                "{src} = {got}"
            );
        }
        // No denesting possible: unchanged value.
        let stay = run("denest_sqrt((2 + 3^(1/2)*5)^(1/2))");
        assert!((eval(&rules, &stay, &[]) - (2.0 + 5.0 * 3.0_f64.sqrt()).sqrt()).abs() < 1e-12);
        let rational = run("simplify_radicals(1/(1 + 2^(1/2)))");
        assert!(
            !rational.contains("/(")
                && (eval(&rules, &rational, &[]) - (2.0_f64.sqrt() - 1.0)).abs() < 1e-12,
            "{rational}"
        );
        let both = run("simplify_radicals(1/(3 + 2*2^(1/2))^(1/2))");
        assert!(
            (eval(&rules, &both, &[]) - (2.0_f64.sqrt() - 1.0)).abs() < 1e-12
                && !both.contains("(3 +"),
            "{both}"
        );
    }

    #[test]
    fn extracts_square_factors_and_denests_fractional_power_surds() {
        let rules = crate::rules::standard();
        let run = |src: &str| simplify(&rules, src);

        // Single radicals with square factors.
        assert_eq!(run("simplify_radicals(sqrt(12))"), "2*3^(1/2)");
        assert_eq!(run("simplify_radicals(sqrt(18))"), "3*2^(1/2)");
        assert_eq!(run("simplify_radicals(sqrt(45))"), "3*5^(1/2)");
        assert_eq!(run("simplify_radicals(sqrt(75))"), "5*3^(1/2)");
        assert_eq!(run("simplify_radicals(sqrt(200))"), "10*2^(1/2)");

        // Fractional-power surds (b == c -> b^(3/2)) denest cleanly.
        for (src, want) in [
            ("denest_sqrt(sqrt(3 + 2*sqrt(2)))", 1.0 + 2.0_f64.sqrt()),
            (
                "denest_sqrt(sqrt(5 + 2*sqrt(6)))",
                2.0_f64.sqrt() + 3.0_f64.sqrt(),
            ),
            (
                "denest_sqrt(sqrt(8 + 4*sqrt(3)))",
                2.0_f64.sqrt() + 6.0_f64.sqrt(),
            ),
            (
                "denest_sqrt(sqrt(9 + 6*sqrt(2)))",
                3.0_f64.sqrt() + 6.0_f64.sqrt(),
            ),
            (
                "denest_sqrt(sqrt(11 + 4*sqrt(6)))",
                3.0_f64.sqrt() + 8.0_f64.sqrt(),
            ),
            (
                "denest_sqrt(sqrt(12 + 4*sqrt(5)))",
                2.0_f64.sqrt() + 10.0_f64.sqrt(),
            ),
            (
                "denest_sqrt(sqrt(14 + 4*sqrt(6)))",
                2.0_f64.sqrt() + 12.0_f64.sqrt(),
            ),
            ("denest_sqrt(sqrt(15 + 6*sqrt(6)))", 3.0 + 6.0_f64.sqrt()),
        ] {
            let got = run(src);
            assert!(
                !got.contains(" + ") || !got.contains(")^(1/2)"),
                "{src} stayed nested: {got}"
            );
            assert!(
                (eval(&rules, &got, &[]) - want).abs() < 1e-12,
                "{src} = {got}"
            );
        }
    }
}
