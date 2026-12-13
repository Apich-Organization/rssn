//! D-finite functions: differential equations, recurrences and a decision
//! procedure for identities.
//!
//! The rewriting engine proves an identity by finding a chain of rules from
//! one side to the other. For the large class of *D-finite* expressions
//! (rational functions, `exp`, `ln`, `sqrt` and rational powers, the circular
//! and hyperbolic functions and their inverses, closed under `+`, `*`, powers
//! and derivatives) there is something better than a search: an algorithm
//! that always terminates with a proof of "equal" or "different"
//! ([`crate::kernels::holonomic`]). This rule set exposes it.
//!
//! | operator | value |
//! |---|---|
//! | `holonomic_ode(f, x)` | `list(p0, p1, ..., pr)`: polynomials with `p0 f + p1 f' + ... + pr f^(r) = 0` |
//! | `holonomic_recurrence(f, x, n)` | `list(list(s, c), ...)`: the Taylor coefficients `a_n` of `f` satisfy `sum c(n) a_(n+s) = 0` |
//! | `holonomic_series(f, x, k)` | the Taylor polynomial of `f` at `0` with the terms below `x^k` |
//! | `holonomic_zero(f, x)` | `true` or `false`: whether `f` is identically zero, decided |
//! | `holonomic_equal(f, g, x)` | whether `f` and `g` are the same function, decided |
//!
//! The expression must be univariate in `x` with rational constants, and each
//! function must be analytic at `0` with rational Taylor coefficients there:
//! the argument of `exp`, `sin`, `cos`, `sinh`, `cosh`, `atan`, `atanh` and
//! `asin` vanishes at `0` (and is a polynomial for the four circular and
//! hyperbolic functions), the argument of `ln` and the base of a fractional
//! power equal `1` at `0`. Anything else is left unreduced, as is a
//! computation that exceeds [`crate::kernels::holonomic::Limits`]. The graph
//! adapter bounds tree expansion and dense powers during worker execution.
//!
//! [`periods`] also reads two-variable graph integrands and returns
//! Picard–Fuchs equations with local differential certificates. Its Rust
//! interface keeps the choice of contour explicit.

pub mod periods;
mod work;

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::Zero;

use crate::graph::Arity;
use crate::graph::Cx;
use crate::graph::Graph;
use crate::graph::Kernel;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::OpDescriptor;
use crate::graph::OpFlags;
use crate::graph::OpId;
use crate::graph::Outcome;
use crate::graph::Prepared;
use crate::graph::RuleError;
use crate::graph::RuleSet;
use crate::graph::Tier;
use crate::graph::dim::DimRule;
use crate::graph::op::core;
use crate::graph::rule::Installer;
use crate::rules::linalg;

use self::work::Answer;
use self::work::Job;
use super::elementary::elementary;
use super::logic::logic;

/// The D-finite rule set.
#[must_use]
pub fn holonomic() -> RuleSet {
    RuleSet::new("holonomic", install)
        .needs(elementary())
        .needs(logic())
}

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
enum Kind {
    Ode,
    Recurrence,
    Series,
    Zero,
    Equal,
}

struct Holonomic {
    op: OpId,
    kind: Kind,
}

/// `sum c_k v^k` as a term in the variable node `v`.
fn poly_term(
    graph: &mut Graph,
    p: &[BigRational],
    v: NodeId,
) -> NodeId {
    let mut terms = Vec::new();
    for (k, c) in p.iter().enumerate() {
        if c.is_zero() {
            continue;
        }
        let c = linalg::rational_node(graph, c);
        if k == 0 {
            terms.push(c);
            continue;
        }
        let e = graph.num(Number::Int(BigInt::from(k)));
        let power = graph.node(core::POW, &[v, e]);
        terms.push(linalg::mul(graph, &[c, power]));
    }
    linalg::add(graph, &terms)
}

impl Kernel for Holonomic {
    fn ops(&self) -> Vec<OpId> {
        vec![self.op]
    }

    fn two_phase(&self) -> bool {
        true
    }

    fn prepare(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Prepared {
        Job::read(cx.graph, node, self.kind).map_or(Prepared::Done(Outcome::Pass), |job| {
            Prepared::Work(Box::new(job))
        })
    }

    fn commit(
        &self,
        cx: &mut Cx<'_>,
        _node: NodeId,
        result: Box<dyn std::any::Any + Send>,
    ) -> Outcome {
        result
            .downcast::<Option<Answer>>()
            .ok()
            .and_then(|answer| *answer)
            .map_or(Outcome::Pass, |answer| answer.commit(cx.graph))
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        Job::read(cx.graph, node, self.kind)
            .and_then(Job::compute)
            .map_or(Outcome::Pass, |answer| answer.commit(cx.graph))
    }
}

fn install(i: &mut Installer<'_>) -> Result<(), RuleError> {
    for (name, arity, kind, rule, doc) in [
        (
            "holonomic_ode",
            2,
            Kind::Ode,
            DimRule::Container,
            "`holonomic_ode(f, x)`: finds a linear homogeneous ODE annihilator for holonomic expression `f` in `x`, returned as a list of polynomial coefficients.",
        ),
        (
            "holonomic_recurrence",
            3,
            Kind::Recurrence,
            DimRule::Container,
            "`holonomic_recurrence(f, x, n)`: finds a linear recurrence relation for the Taylor coefficients of `f(x)` in index `n`, returned as `[shift, poly]` pairs.",
        ),
        (
            "holonomic_series",
            3,
            Kind::Series,
            DimRule::Same(0),
            "`holonomic_series(f, x, k)` computes the Taylor terms of `f` at zero in `x` with degree below `k`.",
        ),
        (
            "holonomic_zero",
            2,
            Kind::Zero,
            DimRule::NonMetric,
            "`holonomic_zero(f, x)`: decides whether holonomic expression `f(x)` is identically zero (`true` or `false`).",
        ),
        (
            "holonomic_equal",
            3,
            Kind::Equal,
            DimRule::NonMetric,
            "`holonomic_equal(f, g, x)`: decides whether holonomic expressions `f(x)` and `g(x)` are identically equal (`true` or `false`).",
        ),
    ] {
        let op = i.op(OpDescriptor::new(name, Arity::Fixed(arity))
            .flags(OpFlags::HEAVY)
            .cost(100)
            .doc(doc))?;
        i.dim(op, rule);
        i.kernel(
            &format!("holonomic/{name}"),
            Tier::Reduce,
            Holonomic { op, kind },
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::holonomic;
    use crate::rules::testing::reduce_with;
    use crate::rules::testing::simplify;

    fn run(src: &str) -> String {
        simplify(&[holonomic()], src)
    }

    #[test]
    fn identities_are_decided_not_searched_for() {
        for (src, want) in [
            ("holonomic_zero(sin(x)^2 + cos(x)^2 - 1, x)", "true"),
            ("holonomic_zero(sin(x)^2 + cos(x)^2 - 2, x)", "false"),
            ("holonomic_equal(sin(2*x), 2*sin(x)*cos(x), x)", "true"),
            ("holonomic_equal(cosh(x)^2 - sinh(x)^2, 1, x)", "true"),
            ("holonomic_equal(exp(x)*exp(-x), 1, x)", "true"),
            ("holonomic_equal(sqrt(1 + x)^2, 1 + x, x)", "true"),
            (
                "holonomic_equal((1 - x)^(-1/2)*(1 - x)^(-1/2), 1/(1 - x), x)",
                "true",
            ),
            (
                "holonomic_equal(cos(x)^3, (3*cos(x) + cos(3*x))/4, x)",
                "true",
            ),
            ("holonomic_equal(atan(x), x - x^3/3, x)", "false"),
            (
                "holonomic_equal(ln(1 + x) + ln(1 - x), ln(1 - x^2), x)",
                "true",
            ),
            (
                "holonomic_equal(2*atanh(x), ln(1 + x) - ln(1 - x), x)",
                "true",
            ),
            (
                "holonomic_equal(sin(x + x^2), sin(x)*cos(x^2) + cos(x)*sin(x^2), x)",
                "true",
            ),
        ] {
            assert_eq!(run(src), want, "{src}");
        }
    }

    #[test]
    fn equations_series_and_recurrences() {
        assert_eq!(run("holonomic_ode(sin(x), x)"), "list(1, 0, 1)");
        // The equation every product of two solutions of f'' + f = 0 satisfies.
        assert_eq!(run("holonomic_ode(sin(x)*cos(x), x)"), "list(0, 4, 0, 1)");
        assert_eq!(
            run("holonomic_series(exp(x), x, 4)"),
            run("1 + x + x^2/2 + x^3/6")
        );
        assert_eq!(
            run("holonomic_series(1/(1 - x - x^2), x, 6)"),
            run("1 + x + 2*x^2 + 3*x^3 + 5*x^4 + 8*x^5")
        );
        assert_eq!(
            run("holonomic_series(asin(x), x, 6)"),
            run("x + x^3/6 + 3*x^5/40")
        );
        assert_eq!(
            run("holonomic_recurrence(exp(x), x, n)"),
            run("list(list(0, -1), list(1, n + 1))")
        );
    }

    #[test]
    fn expressions_outside_the_class_are_left_alone() {
        for src in [
            // A pole at the origin.
            "holonomic_zero(1/x, x)",
            "holonomic_series(1/x, x, 3)",
            // Irrational Taylor coefficients.
            "holonomic_zero(exp(x + 1), x)",
            "holonomic_zero(ln(2 + x), x)",
            // A second symbol.
            "holonomic_zero(sin(a*x), x)",
            // Not D-finite.
            "holonomic_zero(tan(x), x)",
            // The variable must be a symbol.
            "holonomic_zero(sin(x), 2)",
        ] {
            let (_, reduced) = reduce_with(&[holonomic()], src, &[]);
            assert!(!reduced, "{src}");
        }
    }
}
