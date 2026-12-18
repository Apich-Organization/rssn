//! Polynomials: expansion, collection, division, greatest common divisors
//! and factorisation.
//!
//! The operators here are *form requests*. `expand(e)`, `factor(e)` and
//! `collect(e, x)` are all equal to `e`; what they ask for is a particular
//! way of writing it. Their kernels therefore return
//! [`Outcome::Pinned`]: the class of the request is pinned to the computed
//! form, so that extraction returns it verbatim instead of whatever
//! spelling happens to be cheapest.

pub mod algebra;
pub mod apart;
pub mod f4;
pub mod f5;
pub mod field;
pub mod galois;
pub mod galois_high;
pub mod groebner;
pub mod groebner_cert;
pub mod multifactor;
pub mod repr;
pub mod rootof;
pub mod rur;
pub mod transitive;
pub mod univariate;

use std::collections::HashSet;

use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::One;
use num_traits::Signed;

use crate::graph::Arity;
use crate::graph::Cx;
use crate::graph::DimRule;
use crate::graph::Extractor;
use crate::graph::Graph;
use crate::graph::Kernel;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::OpDescriptor;
use crate::graph::OpFlags;
use crate::graph::OpId;
use crate::graph::Outcome;
use crate::graph::Prepared;
use crate::graph::PreparedWork;
use crate::graph::RuleError;
use crate::graph::RuleSet;
use crate::graph::SizeCost;
use crate::graph::Tier;
use crate::graph::dim::DimCtx;
use crate::graph::dim::DimError;
use crate::graph::dim::DimTerm;
use crate::graph::op::core;
use crate::graph::rule::Installer;
use crate::kernel::diag;
use crate::kernel::diag::Diag;
use crate::kernel::diag::DiagKind;

use self::groebner::GPoly;
use self::groebner::GroebnerLimits;
use self::groebner::Order;
use self::repr::Gens;
use self::repr::Limits;
use self::repr::Poly;
use self::repr::from_term;
use self::repr::to_term;
use self::univariate::QPoly;
use super::arith::arith;

/// The polynomial rule set.
#[must_use]
pub fn poly() -> RuleSet {
    RuleSet::new("poly", install).needs(arith())
}

/// Which polynomial request a [`PolyKernel`] serves.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
enum Request {
    Expand,
    Collect,
    Factor,
    CFactor,
    TrigSimp,
    Degree,
    Coeff,
    Quo,
    Rem,
    Gcd,
    Together,
    Cancel,
    Apart,
    Groebner,
    Rur,
}

/// A count-like request (`degree`, `count_real_roots`) returns a pure number.
/// Unlike [`DimRule::Dimensionless`], the arguments stay unconstrained: they
/// are free to have any dimension.
#[allow(
    clippy::missing_const_for_fn,
    clippy::unnecessary_wraps,
    reason = "intentional lint suppression"
)] // `DimRule::Custom` signature
fn dimensionless_value(
    _ctx: &DimCtx<'_>,
    _args: &[DimTerm],
) -> Result<DimTerm, DimError> {
    Ok(DimTerm::dimensionless())
}

fn install(i: &mut Installer<'_>) -> Result<(), RuleError> {
    // A form request has the value of its first argument.
    let identity = |a: &[f64]| a.first().copied().unwrap_or(f64::NAN);
    let requests = [
        (
            "expand",
            1,
            Request::Expand,
            true,
            "`expand(expr)`: expands products and integer powers in `expr` into a sum of terms.",
        ),
        (
            "collect",
            2,
            Request::Collect,
            true,
            "`collect(expr, var)`: groups terms of `expr` by powers of `var`.",
        ),
        (
            "factor",
            1,
            Request::Factor,
            true,
            "`factor(expr)`: factors a polynomial or rational expression into irreducible factors over the rationals.",
        ),
        (
            "cfactor",
            1,
            Request::CFactor,
            true,
            "`cfactor(expr)`: factors a polynomial over the complex numbers / Gaussian rationals.",
        ),
        (
            "trigsimp",
            1,
            Request::TrigSimp,
            true,
            "`trigsimp(expr)`: simplifies trigonometric expressions using Pythagorean and rational identities.",
        ),
        (
            "together",
            1,
            Request::Together,
            true,
            "`together(expr)`: combines sums of rational expressions over a common denominator.",
        ),
        (
            "cancel",
            1,
            Request::Cancel,
            true,
            "`cancel(expr)`: cancels common polynomial factors between numerator and denominator of `expr`.",
        ),
        (
            "apart",
            2,
            Request::Apart,
            true,
            "`apart(expr, var)`: computes the partial fraction decomposition of rational `expr` with respect to `var`.",
        ),
        (
            "degree",
            2,
            Request::Degree,
            false,
            "`degree(poly, var)`: returns the polynomial degree of `poly` in `var`, or remains unevaluated for the zero polynomial.",
        ),
        (
            "coeff",
            3,
            Request::Coeff,
            false,
            "`coeff(poly, var, n)`: returns the coefficient of `var^n` in polynomial `poly`.",
        ),
        (
            "quo",
            3,
            Request::Quo,
            false,
            "`quo(p, q, var)`: returns the polynomial quotient of `p` divided by `q` in `var`.",
        ),
        (
            "rem",
            3,
            Request::Rem,
            false,
            "`rem(p, q, var)`: returns the polynomial remainder of `p` divided by `q` in `var`.",
        ),
        (
            "pgcd",
            3,
            Request::Gcd,
            false,
            "`pgcd(p, q, var)`: computes the polynomial greatest common divisor of `p` and `q` in `var`.",
        ),
    ];
    for (name, arity, request, is_form, doc) in requests {
        let mut desc = OpDescriptor::new(name, Arity::Fixed(arity))
            .flags(OpFlags::HEAVY)
            .cost(100)
            .doc(doc);
        if is_form {
            desc = desc.eval(identity);
        }
        let op = i.op(desc)?;
        // Form requests are equal to their argument; the division requests
        // divide the values of their polynomial arguments; the count is a
        // pure number and the coefficient of `x^n` carries
        // `dim(p) / dim(x)^n`.
        let rule = match request {
            // Form requests are equal to their argument; `rem` and `gcd` keep
            // the first polynomial's dimension (`gcd` is normalised and only
            // reduces over rational, dimensionless coefficients). A Gröbner
            // basis (registered below) is a combination of the generators and
            // keeps their common dimension.
            | Request::Expand
            | Request::Collect
            | Request::Factor
            | Request::CFactor
            | Request::TrigSimp
            | Request::Together
            | Request::Cancel
            | Request::Apart
            | Request::Rem
            | Request::Gcd
            | Request::Groebner
            | Request::Rur => DimRule::Same(0),
            | Request::Degree => DimRule::Custom(dimensionless_value),
            | Request::Coeff => DimRule::DiffN { f: 0, x: 1, n: 2 },
            | Request::Quo => DimRule::Quotient,
        };
        i.dim(op, rule);
        i.kernel(
            &format!("poly/{name}"),
            Tier::Reduce,
            PolyKernel { op, request },
        );
    }
    // groebner(list(p1, ...), list(x1, ...)) or with a third argument, one
    // of the symbols `lex`, `grlex`, `grevlex`.
    let op = i.op(OpDescriptor::new("groebner", Arity::Variadic)
        .flags(OpFlags::HEAVY)
        .cost(100)
        .doc("`groebner(polys, vars)` computes the reduced Gröbner basis of the rational ideal generated by `polys` in lexicographic order.\n\nAn optional third argument selects `lex`, `grlex`, or `grevlex`.\n\nThe basis is returned as a list of polynomials over the listed `vars`."))?;
    // A basis is a list of polynomials; every element is a combination of the
    // generators, so it has the common dimension of the generator list (the
    // first argument). This also matches the reduced `list(...)` answer.
    i.dim(op, DimRule::Same(0));
    i.kernel(
        "poly/groebner",
        Tier::Reduce,
        PolyKernel {
            op,
            request: Request::Groebner,
        },
    );
    let rur_op = i.op(OpDescriptor::new("rur", Arity::Fixed(2))
        .flags(OpFlags::HEAVY)
        .cost(100)
        .doc("`rur(polys, vars)`: computes Rouillier's Rational Univariate Representation `list(f(t), df(t), list(g1(t), ..., gn(t)), t_form)` for a 0-dimensional polynomial ideal."))?;
    i.dim(rur_op, DimRule::Same(0));
    i.kernel(
        "poly/rur",
        Tier::Reduce,
        PolyKernel {
            op: rur_op,
            request: Request::Rur,
        },
    );
    i.kernel("poly/collapse", Tier::Normalize, Collapse);
    algebra::install(i)?;
    rootof::install(i)?;
    f4::install(i)?;
    f5::install(i)?;
    Ok(())
}

struct PolyKernel {
    op: OpId,
    request: Request,
}

/// Expands a sum whose terms hide a cancellation behind a common factor —
/// `I*h*(x*f' + f) - I*h*x*f'` — and keeps the expansion when it is
/// smaller. Distribution is not a rewrite rule because it usually makes
/// terms larger; here it is tried once per sum and only kept when it pays.
struct Collapse;

/// Number of nodes of a term, counted as a tree, up to `cap`.
fn tree_size(
    graph: &Graph,
    node: NodeId,
    cap: usize,
) -> usize {
    let mut count = 0_usize;
    let mut stack = vec![node];
    while let Some(n) = stack.pop() {
        count += 1;
        if count > cap {
            break;
        }
        stack.extend_from_slice(graph.children(n));
    }
    count
}

impl Kernel for Collapse {
    fn ops(&self) -> Vec<OpId> {
        vec![core::ADD, core::MUL]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        const CAP: usize = 512;
        if cx.graph.op(node) == core::MUL {
            return Self::quotient(cx, node);
        }
        let graph = &mut *cx.graph;
        // This sum with each term in its closed form: the class as a whole
        // may still be best spelled by a request that produced it.
        let mut terms = Vec::new();
        for &child in &graph.children(node).to_vec() {
            let closed =
                Extractor::new(graph, &[child], &crate::graph::ClosedForm).build(graph, child);
            let Some(t) = closed.or_else(|| best(graph, child)) else {
                return Outcome::Pass;
            };
            terms.push(t);
        }
        let term = graph.node(core::ADD, &terms);
        if graph.op(term) != core::ADD {
            return Outcome::Pass;
        }
        // Only sums with a product of a sum somewhere in them can gain.
        let power_of_sum = |graph: &Graph, t: NodeId| {
            graph.op(t) == core::POW
                && matches!(*graph.children(t), [base, exponent]
                    if graph.op(base) == core::ADD
                        && graph
                            .number_of(exponent)
                            .and_then(Number::to_i64)
                            .is_some_and(|n| (2..=8).contains(&n)))
        };
        let neg_power = |graph: &Graph, t: NodeId| {
            let is_neg = |n: NodeId| {
                graph.op(n) == core::POW
                    && matches!(*graph.children(n), [_, exponent]
                        if graph.number_of(exponent).is_some_and(Number::is_negative))
            };
            is_neg(t) || (graph.op(t) == core::MUL && graph.children(t).iter().any(|&f| is_neg(f)))
        };
        let hides_a_sum = graph.children(term).iter().any(|&t| {
            power_of_sum(graph, t)
                || neg_power(graph, t)
                || (graph.op(t) == core::MUL
                    && graph
                        .children(t)
                        .iter()
                        .any(|&f| graph.op(f) == core::ADD || power_of_sum(graph, f)))
        });
        let before = tree_size(graph, term, CAP);
        if !hides_a_sum || before > CAP {
            return Outcome::Pass;
        }
        let Some(expanded) = Self::canonical(graph, term) else {
            return Outcome::Pass;
        };
        Self::accept(cx, expanded, before)
    }
}

impl Collapse {
    /// Keeps `candidate` when it is smaller than `before` nodes, or — in a
    /// top-level run only, to keep nested simplifications from recursing
    /// into each other — when the other rules make it smaller
    /// (`exp(a)·exp(-a) = 1` after multiplying out).
    fn accept(
        cx: &mut Cx<'_>,
        candidate: NodeId,
        before: usize,
    ) -> Outcome {
        const CAP: usize = 512;
        if tree_size(cx.graph, candidate, CAP) < before {
            return Outcome::Equal(candidate);
        }
        if cx.env.depth > 0 {
            return Outcome::Pass;
        }
        let simplified = cx.simplify(candidate);
        if tree_size(cx.graph, simplified, CAP) < before {
            Outcome::Equal(simplified)
        } else {
            Outcome::Pass
        }
    }

    /// The rational normal form of `term`: one numerator over one
    /// denominator, common monomials and exact polynomial factors
    /// cancelled.
    fn canonical(
        graph: &mut Graph,
        term: NodeId,
    ) -> Option<NodeId> {
        let limits = Limits {
            terms: 64,
            exponent: 8,
        };
        let mut gens = Gens::default();
        let r = ratio(graph, &mut gens, term, limits)?;
        if r.denom.is_zero() {
            return None;
        }
        if r.numer.is_zero() {
            return Some(graph.int(0));
        }
        let (mut numer, mut denom) = (r.numer, r.denom);
        // Common monomial factor.
        let (cn, cd) = (numer.monomial_content(), denom.monomial_content());
        let common: crate::rules::poly::repr::Mono = cn
            .iter()
            .filter_map(|&(g, e)| {
                cd.iter()
                    .find(|&&(h, _)| h == g)
                    .map(|&(_, f)| (g, e.min(f)))
            })
            .collect();
        if !common.is_empty() {
            numer = numer.div_monomial(&common);
            denom = denom.div_monomial(&common);
        }
        // One side dividing the other.
        if denom.len() > 1 || numer.len() > 1 {
            if let Some(q) = numer.div_exact(&denom, 64) {
                numer = q;
                denom = Poly::constant(Number::from(1));
            } else if numer.as_constant().is_none()
                && let Some(q) = denom.div_exact(&numer, 64)
            {
                denom = q;
                numer = Poly::constant(Number::from(1));
            }
        }
        if denom.as_constant().is_none() && numer.is_exact() && denom.is_exact() {
            let mut lcm = BigInt::one();
            for (_, c) in denom.terms() {
                if let Some(r) = c.to_rational() {
                    lcm = lcm.lcm(r.denom());
                }
            }
            if !lcm.is_one() {
                let scale = Number::Int(lcm);
                numer = numer.scale(&scale);
                denom = denom.scale(&scale);
            }
        }
        let top = to_term(graph, &gens, &numer);
        if let Some(c) = denom.as_constant() {
            let inverse = graph.num(c.recip()?);
            return Some(if c.is_one() {
                top
            } else {
                graph.node(core::MUL, &[inverse, top])
            });
        }
        let bottom = to_term(graph, &gens, &denom);
        let minus_one = graph.int(-1);
        let inverse = graph.node(core::POW, &[bottom, minus_one]);
        Some(if graph.number_of(top).is_some_and(Number::is_one) {
            inverse
        } else {
            graph.node(core::MUL, &[top, inverse])
        })
    }

    /// A product with a sum in a denominator: cancel what can be
    /// cancelled, keep the result when it is smaller.
    fn quotient(
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        const CAP: usize = 384;
        let graph = &mut *cx.graph;
        let Some(term) = best(graph, node) else {
            return Outcome::Pass;
        };
        if graph.op(term) != core::MUL {
            return Outcome::Pass;
        }
        let divides_by_sum = graph.children(term).iter().any(|&f| {
            graph.op(f) == core::POW
                && graph
                    .children(f)
                    .first()
                    .is_some_and(|&b| graph.op(b) == core::ADD)
                && graph
                    .children(f)
                    .get(1)
                    .and_then(|&e| graph.number_of(e))
                    .is_some_and(Number::is_negative)
        });
        let has_sum = graph
            .children(term)
            .iter()
            .any(|&f| graph.op(f) == core::ADD);
        let before = tree_size(graph, term, CAP);
        if !(divides_by_sum || has_sum) || before > CAP {
            return Outcome::Pass;
        }
        let Some(result) = Self::canonical(graph, term) else {
            return Outcome::Pass;
        };
        Self::accept(cx, result, before)
    }
}

/// The best known concrete form of `node`.
pub(crate) fn best(
    graph: &mut Graph,
    node: NodeId,
) -> Option<NodeId> {
    Extractor::new(graph, &[node], &SizeCost).build(graph, node)
}

/// A Gröbner basis computation detached from the graph (see [`Kernel::two_phase`]).
struct GroebnerWork {
    generators: Vec<GPoly>,
    order: Order,
    gens: Gens,
}

impl PreparedWork for GroebnerWork {
    fn run(self: Box<Self>) -> Box<dyn std::any::Any + Send> {
        let basis = f4::f4_via_in(
            &field::Domain::Rational,
            &self.generators,
            self.order,
            f4::F4Limits::default(),
        )
        .or_else(|| {
            groebner::groebner_via(&self.generators, self.order, GroebnerLimits::default())
        });
        Box::new((basis, self.gens))
    }
}

/// The monomial order named by the optional third argument of `groebner(polys, vars[, order])`.
fn groebner_order(
    graph: &Graph,
    args: &[NodeId],
) -> Option<Order> {
    match args {
        | [_, _] => Some(Order::Lex),
        | [_, _, order] => {
            match graph.interner().symbol_name(graph.symbol_of(*order)?) {
                | "lex" => Some(Order::Lex),
                | "grlex" => Some(Order::GradedLex),
                | "grevlex" => Some(Order::GradedRevLex),
                | _ => None,
            }
        },
        | _ => None,
    }
}

impl Kernel for PolyKernel {
    fn ops(&self) -> Vec<OpId> {
        vec![self.op]
    }

    /// Gröbner requests are two-phase: the graph is only read to extract the polynomials and
    /// written to build the basis, the elimination itself runs on plain data, so several
    /// requests in one expression are computed concurrently.
    fn two_phase(&self) -> bool {
        self.request == Request::Groebner
    }

    fn prepare(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Prepared {
        let args = cx.graph.children(node).to_vec();
        let pass = Prepared::Done(Outcome::Pass);
        if self.request != Request::Groebner {
            return Prepared::Done(self.reduce(cx, node));
        }
        let Some(order) = groebner_order(cx.graph, &args) else {
            return pass;
        };
        let (Some(&polys), Some(&vars)) = (args.first(), args.get(1)) else {
            return pass;
        };
        match to_groebner(cx.graph, polys, vars, order) {
            | Some((generators, gens)) => {
                Prepared::Work(Box::new(GroebnerWork {
                    generators,
                    order,
                    gens,
                }))
            },
            | None => pass,
        }
    }

    fn commit(
        &self,
        cx: &mut Cx<'_>,
        _node: NodeId,
        result: Box<dyn std::any::Any + Send>,
    ) -> Outcome {
        let Ok(result) = result.downcast::<(Option<Vec<GPoly>>, Gens)>() else {
            return Outcome::Pass;
        };
        let (basis, gens) = *result;
        let Some(basis) = basis else {
            return Outcome::Pass;
        };
        let terms: Vec<NodeId> = basis
            .iter()
            .map(|g| from_groebner(cx.graph, &gens, g))
            .collect();
        Outcome::Pinned(cx.graph.node(core::LIST, &terms))
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let args = cx.graph.children(node).to_vec();
        // Form requests pin their answer, so an inner request (definition,
        // sum, other kernel) would be frozen unreduced inside it. When the
        // raw argument gives nothing new, retry on its simplified form; the
        // raw form is tried first because simplification may hide structure
        // (exp(t)^2 - 1 becomes exp(2*t) - 1).
        if let Some((&first, rest)) = args.split_first() {
            let form = |graph: &mut Graph, e: NodeId| {
                match (self.request, rest) {
                    | (Request::Expand, &[]) => expand(graph, e),
                    | (Request::Collect, &[x]) => collect(graph, e, x),
                    | (Request::Factor, &[]) => factor(graph, e),
                    | (Request::CFactor, &[]) => cfactor(graph, e),
                    | (Request::TrigSimp, &[]) => trigsimp(graph, e),
                    | (Request::Together, &[]) => together(graph, e, false),
                    | (Request::Cancel, &[]) => together(graph, e, true),
                    | (Request::Apart, &[x]) => apart_term(graph, e, x),
                    | _ => None,
                }
            };
            if matches!(
                self.request,
                Request::Expand
                    | Request::Collect
                    | Request::Factor
                    | Request::CFactor
                    | Request::TrigSimp
                    | Request::Together
                    | Request::Cancel
                    | Request::Apart
            ) {
                // A form can rewrite the body of an inner request (for
                // example expand(diff(...))) before the request runs. A
                // pin is verbatim, so always evaluate such children first.
                if crate::graph::extract::contains_heavy_operator(cx.graph, first) {
                    let evaluated = cx.simplify(first);
                    return form(cx.graph, evaluated).map_or(Outcome::Pass, Outcome::Pinned);
                }
                let raw =
                    form(cx.graph, first).filter(|&r| cx.graph.find(r) != cx.graph.find(first));
                if let Some(r) = raw {
                    return Outcome::Pinned(r);
                }
                let simplified = cx.simplify(first);
                if cx.graph.find(simplified) == cx.graph.find(first) {
                    return form(cx.graph, first).map_or(Outcome::Pass, Outcome::Pinned);
                }
                return form(cx.graph, simplified).map_or(Outcome::Pass, Outcome::Pinned);
            }
        }
        let graph = &mut *cx.graph;
        let result = match (self.request, args.as_slice()) {
            | (Request::Degree, &[p, x]) => degree(graph, p, x).map(Outcome::Equal),
            | (Request::Coeff, &[p, x, n]) => coeff(graph, p, x, n).map(Outcome::Equal),
            | (Request::Quo, &[p, q, x]) => {
                divide(graph, p, q, x).map(|(quo, _)| Outcome::Equal(quo))
            },
            | (Request::Rem, &[p, q, x]) => {
                divide(graph, p, q, x).map(|(_, rem)| Outcome::Equal(rem))
            },
            | (Request::Gcd, &[p, q, x]) => gcd(graph, p, q, x).map(Outcome::Equal),
            | (Request::Groebner, &[polys, vars]) => {
                groebner_basis(graph, polys, vars, Order::Lex).map(Outcome::Pinned)
            },
            | (Request::Rur, &[polys, vars]) => rur_basis(graph, polys, vars).map(Outcome::Pinned),
            | (Request::Groebner, &[polys, vars, order]) => {
                graph
                    .symbol_of(order)
                    .and_then(|s| {
                        match graph.interner().symbol_name(s) {
                            | "lex" => Some(Order::Lex),
                            | "grlex" => Some(Order::GradedLex),
                            | "grevlex" => Some(Order::GradedRevLex),
                            | _ => None,
                        }
                    })
                    .and_then(|order| groebner_basis(graph, polys, vars, order))
                    .map(Outcome::Pinned)
            },
            | _ => None,
        };
        result.unwrap_or(Outcome::Pass)
    }

    fn revisit(&self) -> bool {
        // The argument may itself contain a request that is reduced later.
        true
    }
}

/// `e` as a quotient of univariate polynomials in `x` with rational
/// coefficients (lowest degree first), or `None` when it is not a rational
/// function of `x` alone.
pub(crate) fn rational_function_in(
    graph: &mut Graph,
    e: NodeId,
    x: NodeId,
) -> Option<(QPoly, QPoly)> {
    let term = best(graph, e)?;
    let mut gens = Gens::default();
    let gx = gens.index(graph, x);
    let r = ratio(graph, &mut gens, term, Limits::default())?;
    if gens.len() != 1 {
        return None;
    }
    let as_q = |p: &Poly| -> Option<QPoly> {
        p.univariate_in(gx)?
            .iter()
            .map(Number::to_rational)
            .collect()
    };
    Some((as_q(&r.numer)?, as_q(&r.denom)?))
}

/// Partial fractions of a rational function of `x` over `Q` (and exact
/// rational functions with independent symbolic parameters):
/// `polynomial + sum numerator / factor^power`.
fn apart_term(
    graph: &mut Graph,
    e: NodeId,
    x: NodeId,
) -> Option<NodeId> {
    let term = best(graph, e)?;
    let mut gens = Gens::default();
    let gx = gens.index(graph, x);
    let r = ratio(graph, &mut gens, term, Limits::default())?;
    if gens.len() != 1 {
        let symbol = graph.symbol_of(x)?;
        for other in r
            .numer
            .support()
            .into_iter()
            .chain(r.denom.support())
            .filter(|&g| g != gx)
        {
            if graph.depends_on(graph.find(gens.node(other)?), symbol) {
                return None;
            }
        }
        let parts = apart::apart_poly(&r.numer, &r.denom, gx)?;
        let scaled_ratio = |graph: &mut Graph, num: &Poly, den: &Poly| -> Option<NodeId> {
            if let Some(c) = den.as_constant() {
                let inv = c.recip()?;
                return Some(to_term(graph, &gens, &num.scale(&inv)));
            }
            let top = to_term(graph, &gens, num);
            let bottom = to_term(graph, &gens, den);
            let minus_one = graph.int(-1);
            let inv = graph.node(core::POW, &[bottom, minus_one]);
            Some(if graph.number_of(top).is_some_and(Number::is_one) {
                inv
            } else {
                graph.node(core::MUL, &[top, inv])
            })
        };
        let mut terms = Vec::new();
        if !parts.quotient_numer.is_zero() {
            terms.push(scaled_ratio(
                graph,
                &parts.quotient_numer,
                &parts.quotient_denom,
            )?);
        }
        for piece in &parts.pieces {
            let base = to_term(graph, &gens, &piece.factor);
            let exponent = graph.int(-i64::from(piece.power));
            let factor_inv = graph.node(core::POW, &[base, exponent]);
            let coeff = scaled_ratio(graph, &piece.numer, &piece.denom)?;
            terms.push(if graph.number_of(coeff).is_some_and(Number::is_one) {
                factor_inv
            } else {
                graph.node(core::MUL, &[coeff, factor_inv])
            });
        }
        return Some(match terms.as_slice() {
            | [] => graph.int(0),
            | [only] => *only,
            | _ => graph.node(core::ADD, &terms),
        });
    }
    let as_q = |p: &Poly| -> Option<QPoly> {
        p.univariate_in(gx)?
            .iter()
            .map(Number::to_rational)
            .collect()
    };
    let parts = apart::apart(&as_q(&r.numer)?, &as_q(&r.denom)?)?;
    let poly_term = |graph: &mut Graph, q: &[BigRational]| {
        let numbers: Vec<Number> = q.iter().cloned().map(Number::rat).collect();
        to_term(graph, &gens, &Poly::from_univariate(gx, &numbers))
    };
    let mut terms = Vec::new();
    if !parts.quotient.is_empty() {
        terms.push(poly_term(graph, &parts.quotient));
    }
    for piece in &parts.pieces {
        let numerator = poly_term(graph, &piece.numerator);
        let base = poly_term(graph, &piece.factor);
        let exponent = graph.int(-i64::from(piece.power));
        let denominator = graph.node(core::POW, &[base, exponent]);
        terms.push(graph.node(core::MUL, &[numerator, denominator]));
    }
    Some(match terms.as_slice() {
        | [] => graph.int(0),
        | [only] => *only,
        | _ => graph.node(core::ADD, &terms),
    })
}

/// The expanded polynomial form of `e`, for other modules.
pub(crate) fn expand_form(
    graph: &mut Graph,
    e: NodeId,
) -> Option<NodeId> {
    expand(graph, e)
}

fn has_negative_power(
    graph: &Graph,
    node: NodeId,
) -> bool {
    let mut stack = vec![node];
    while let Some(cur) = stack.pop() {
        if graph.op(cur) == core::POW
            && let &[_, exp] = graph.children(cur)
            && graph.number_of(exp).is_some_and(Number::is_negative)
        {
            return true;
        }
        stack.extend_from_slice(graph.children(cur));
    }
    false
}

fn expand_single(
    graph: &mut Graph,
    term: NodeId,
    limits: Limits,
) -> Option<NodeId> {
    if has_negative_power(graph, term) {
        return together_with_limits(graph, term, true, limits);
    }
    let mut gens = Gens::default();
    let poly = from_term(graph, &mut gens, term, limits)?;
    Some(to_term(graph, &gens, &poly))
}

fn expand(
    graph: &mut Graph,
    e: NodeId,
) -> Option<NodeId> {
    let limits = Limits {
        terms: 200_000,
        exponent: 256,
    };
    let term = best(graph, e)?;
    if graph.op(term) == core::ADD && has_negative_power(graph, term) {
        let children = graph.children(term).to_vec();
        let mut expanded = Vec::with_capacity(children.len());
        for child in children {
            expanded.push(expand_single(graph, child, limits)?);
        }
        return Some(match expanded.as_slice() {
            | [] => graph.int(0),
            | [only] => *only,
            | _ => graph.node(core::ADD, &expanded),
        });
    }
    expand_single(graph, term, limits)
}

/// A polynomial in the main variable `x` together with the generator table
/// it was built against.
struct InVariable {
    gens: Gens,
    poly: Poly,
    x: u32,
}

fn in_variable(
    graph: &mut Graph,
    e: NodeId,
    x: NodeId,
) -> Option<InVariable> {
    let term = best(graph, e)?;
    let mut gens = Gens::default();
    let x = gens.index(graph, x);
    let poly = from_term(graph, &mut gens, term, Limits::default())?;
    Some(InVariable { gens, poly, x })
}

fn power(
    graph: &mut Graph,
    base: NodeId,
    exponent: usize,
) -> Option<NodeId> {
    match exponent {
        | 0 => None,
        | 1 => Some(base),
        | n => {
            let e = graph.int(i64::try_from(n).ok()?);
            Some(graph.node(core::POW, &[base, e]))
        },
    }
}

fn collect_poly(
    graph: &mut Graph,
    gens: &Gens,
    poly: &Poly,
    x: NodeId,
    gx: u32,
) -> NodeId {
    let mut terms = Vec::new();
    for (k, coefficient) in poly.coefficients_in(gx).iter().enumerate() {
        if coefficient.is_zero() {
            continue;
        }
        let c = to_term(graph, gens, coefficient);
        let term = match power(graph, x, k) {
            | None => c,
            | Some(xk) if graph.number_of(c).is_some_and(Number::is_one) => xk,
            | Some(xk) => graph.node(core::MUL, &[c, xk]),
        };
        terms.push(term);
    }
    match terms.as_slice() {
        | [] => graph.int(0),
        | [only] => *only,
        | _ => graph.node(core::ADD, &terms),
    }
}

fn collect(
    graph: &mut Graph,
    e: NodeId,
    x: NodeId,
) -> Option<NodeId> {
    let term = best(graph, e)?;
    let mut gens = Gens::default();
    let gx = gens.index(graph, x);
    let mut r = ratio(graph, &mut gens, term, Limits::default())?;
    if r.denom.is_zero() {
        return None;
    }
    cancel_ratio(graph, &gens, &mut r);
    if let Some(c) = r.denom.as_constant() {
        let scaled = r.numer.scale(&c.recip()?);
        return Some(collect_poly(graph, &gens, &scaled, x, gx));
    }
    let numer = collect_poly(graph, &gens, &r.numer, x, gx);
    let denom = collect_poly(graph, &gens, &r.denom, x, gx);
    let minus_one = graph.int(-1);
    let inv = graph.node(core::POW, &[denom, minus_one]);
    Some(if graph.number_of(numer).is_some_and(Number::is_one) {
        inv
    } else {
        graph.node(core::MUL, &[numer, inv])
    })
}

fn degree(
    graph: &mut Graph,
    p: NodeId,
    x: NodeId,
) -> Option<NodeId> {
    let view = in_variable(graph, p, x)?;
    // The coefficients must not hide the variable inside a generator.
    independent(graph, &view)?;
    if view.poly.is_zero() {
        diag::report(
            Diag::new(
                DiagKind::Domain,
                "degree of the zero polynomial is undefined",
            )
            .in_op("degree")
            .at(0),
        );
        return None;
    }
    Some(graph.int(i64::from(view.poly.degree_in(view.x))))
}

/// Checks that `x` occurs in `view` only as the generator itself, so that
/// degree and coefficients in `x` are meaningful.
fn independent(
    graph: &Graph,
    view: &InVariable,
) -> Option<()> {
    let x_node = view.gens.node(view.x)?;
    let symbol = graph.symbol_of(x_node)?;
    for generator in view.poly.support() {
        if generator == view.x {
            continue;
        }
        let node = view.gens.node(generator)?;
        if graph.depends_on(graph.find(node), symbol) {
            return None;
        }
    }
    Some(())
}

/// Extract bounded polynomial coefficients only after proving that every
/// other generator is independent of the unknown. Sampling cannot establish
/// polynomiality, even if a truncated series has a small residual.
pub(crate) fn complex_coefficients(
    graph: &mut Graph,
    expr: NodeId,
    x: NodeId,
    max_degree: u32,
) -> Option<Vec<num_complex::Complex64>> {
    let view = in_variable(graph, expr, x)?;
    independent(graph, &view)?;
    if !(1..=max_degree).contains(&view.poly.degree_in(view.x)) {
        return None;
    }
    view.poly
        .coefficients_in(view.x)
        .iter()
        .map(|coefficient| {
            let term = to_term(graph, &view.gens, coefficient);
            let value = graph.eval_complex(term, &std::collections::HashMap::new())?;
            value.is_finite().then_some(value)
        })
        .collect()
}

fn coeff(
    graph: &mut Graph,
    p: NodeId,
    x: NodeId,
    n: NodeId,
) -> Option<NodeId> {
    let power = u64::try_from(graph.number_of(n)?.to_i64()?).ok()?;
    let view = in_variable(graph, p, x)?;
    let symbol = graph.symbol_of(x)?;
    // Above the expansion budget from_term preserves x^k as an opaque
    // generator. For coefficient extraction we only need its weight k.
    // Reject other dependencies on x, including fractional and negative
    // powers, even when they occur outside the requested degree.
    let mut weights = vec![None; view.gens.len()];
    for generator in view.poly.support() {
        let node = view.gens.node(generator)?;
        let weight = if generator == view.x {
            1
        } else if !graph.depends_on(graph.find(node), symbol) {
            continue;
        } else if graph.op(node) == core::POW
            && let &[base, exponent] = graph.children(node)
            && graph.same(base, x)
        {
            u64::try_from(graph.number_of(exponent)?.to_i64()?).ok()?
        } else {
            return None;
        };
        *weights.get_mut(generator as usize)? = Some(weight);
    }
    let coefficient = view.poly.weighted_coefficient(&weights, power);
    Some(to_term(graph, &view.gens, &coefficient))
}

/// The exact rational coefficients of `e` as a univariate polynomial in
/// `x`; `None` if `e` involves anything else or inexact numbers.
fn rational_in(
    graph: &mut Graph,
    e: NodeId,
    x: NodeId,
) -> Option<QPoly> {
    let view = in_variable(graph, e, x)?;
    let mut coefficients: QPoly = view
        .poly
        .univariate_in(view.x)?
        .iter()
        .map(Number::to_rational)
        .collect::<Option<_>>()?;
    while coefficients.last().is_some_and(num_traits::Zero::is_zero) {
        coefficients.pop();
    }
    Some(coefficients)
}

pub(crate) fn from_rational(
    graph: &mut Graph,
    coefficients: &[BigRational],
    x: NodeId,
) -> NodeId {
    let mut gens = Gens::default();
    let index = gens.index(graph, x);
    let numbers: Vec<Number> = coefficients.iter().cloned().map(Number::rat).collect();
    to_term(graph, &gens, &Poly::from_univariate(index, &numbers))
}

fn reduce_poly_ratio(r: &mut PolyRatio) {
    if r.numer.is_zero() {
        r.denom = Poly::constant(Number::from(1));
        return;
    }
    if let Some(c) = r.denom.as_constant()
        && let Some(inv) = c.recip()
    {
        r.numer = r.numer.scale(&inv);
        r.denom = Poly::constant(Number::from(1));
        return;
    }
    if r.numer.is_exact()
        && r.denom.is_exact()
        && let Some(g) = multifactor::poly_gcd(&r.numer, &r.denom)
        && g.as_constant().is_none()
        && let (Some(nq), Some(dq)) = (
            r.numer.div_exact(&g, Limits::default().terms),
            r.denom.div_exact(&g, Limits::default().terms),
        )
    {
        r.numer = nq;
        r.denom = dq;
    }
}

fn poly_ratio_sub_mul(
    target: &mut PolyRatio,
    factor: &PolyRatio,
    rhs: &Poly,
    limit: usize,
) -> Option<()> {
    if factor.numer.is_zero() || rhs.is_zero() {
        return Some(());
    }
    let prod_num = factor.numer.mul(rhs, limit)?;
    if target.denom == factor.denom {
        target.numer = target.numer.sub(&prod_num);
    } else {
        let lhs = target.numer.mul(&factor.denom, limit)?;
        let rhs_scaled = prod_num.mul(&target.denom, limit)?;
        target.numer = lhs.sub(&rhs_scaled);
        target.denom = target.denom.mul(&factor.denom, limit)?;
    }
    reduce_poly_ratio(target);
    Some(())
}

fn poly_ratio_vec_to_term(
    graph: &mut Graph,
    gens: &Gens,
    coeffs: &[PolyRatio],
    x: NodeId,
) -> Option<NodeId> {
    let mut terms = Vec::new();
    for (k, c) in coeffs.iter().enumerate() {
        if c.numer.is_zero() {
            continue;
        }
        let coeff_node = if let Some(d) = c.denom.as_constant() {
            let scaled = c.numer.scale(&d.recip()?);
            to_term(graph, gens, &scaled)
        } else {
            let top = to_term(graph, gens, &c.numer);
            let bottom = to_term(graph, gens, &c.denom);
            let minus_one = graph.int(-1);
            let inv = graph.node(core::POW, &[bottom, minus_one]);
            if graph.number_of(top).is_some_and(Number::is_one) {
                inv
            } else {
                graph.node(core::MUL, &[top, inv])
            }
        };
        let term = match power(graph, x, k) {
            | None => coeff_node,
            | Some(xk) if graph.number_of(coeff_node).is_some_and(Number::is_one) => xk,
            | Some(xk) => graph.node(core::MUL, &[coeff_node, xk]),
        };
        terms.push(term);
    }
    Some(match terms.as_slice() {
        | [] => graph.int(0),
        | [only] => *only,
        | _ => graph.node(core::ADD, &terms),
    })
}

fn divide(
    graph: &mut Graph,
    p: NodeId,
    q: NodeId,
    x: NodeId,
) -> Option<(NodeId, NodeId)> {
    if let (Some(a), Some(b)) = (rational_in(graph, p, x), rational_in(graph, q, x)) {
        let (quo, rem) = univariate::divrem(&a, &b)?;
        return Some((from_rational(graph, &quo, x), from_rational(graph, &rem, x)));
    }
    let (term_p, term_q) = (best(graph, p)?, best(graph, q)?);
    let mut gens = Gens::default();
    let gx = gens.index(graph, x);
    let poly_p = from_term(graph, &mut gens, term_p, Limits::default())?
        .normalize_exact_floats()
        .ok()?;
    let poly_q = from_term(graph, &mut gens, term_q, Limits::default())?
        .normalize_exact_floats()
        .ok()?;
    if let Some(symbol) = graph.symbol_of(x) {
        for other in poly_p
            .support()
            .into_iter()
            .chain(poly_q.support())
            .filter(|&g| g != gx)
        {
            if graph.depends_on(graph.find(gens.node(other)?), symbol) {
                return None;
            }
        }
    }
    if poly_q.is_zero() {
        diag::report(
            Diag::new(DiagKind::Domain, "division by zero polynomial")
                .in_op("quo")
                .at(1),
        );
        return None;
    }
    let q_coeffs = poly_q.coefficients_in(gx);
    let deg_q = q_coeffs.len().checked_sub(1)?;
    let p_coeffs = poly_p.coefficients_in(gx);
    let one = || Poly::constant(Number::from(1));
    let mut rem: Vec<PolyRatio> = p_coeffs
        .into_iter()
        .map(|numer| PolyRatio { numer, denom: one() })
        .collect();
    if rem.len() <= deg_q {
        let quo_term = graph.int(0);
        let rem_term = poly_ratio_vec_to_term(graph, &gens, &rem, x)?;
        return Some((quo_term, rem_term));
    }
    let limit = Limits::default().terms;
    let lc_q = &q_coeffs[deg_q];
    let mut quo = vec![
        PolyRatio {
            numer: Poly::zero(),
            denom: one()
        };
        rem.len() - deg_q
    ];
    for k in (deg_q..rem.len()).rev() {
        let c = rem[k].clone();
        if c.numer.is_zero() {
            continue;
        }
        let mut factor = PolyRatio {
            numer: c.numer,
            denom: c.denom.mul(lc_q, limit)?,
        };
        reduce_poly_ratio(&mut factor);
        quo[k - deg_q] = factor.clone();
        for j in 0..=deg_q {
            poly_ratio_sub_mul(&mut rem[k - deg_q + j], &factor, &q_coeffs[j], limit)?;
        }
    }
    let quo_term = poly_ratio_vec_to_term(graph, &gens, &quo, x)?;
    let rem_term = poly_ratio_vec_to_term(graph, &gens, &rem, x)?;
    Some((quo_term, rem_term))
}

fn gcd(
    graph: &mut Graph,
    p: NodeId,
    q: NodeId,
    x: NodeId,
) -> Option<NodeId> {
    if let (Some(a), Some(b)) = (rational_in(graph, p, x), rational_in(graph, q, x)) {
        return Some(from_rational(graph, &multifactor::gcd_q(&a, &b), x));
    }
    let (term_p, term_q) = (best(graph, p)?, best(graph, q)?);
    let mut gens = Gens::default();
    let gx = gens.index(graph, x);
    let poly_p = from_term(graph, &mut gens, term_p, Limits::default())?;
    let poly_q = from_term(graph, &mut gens, term_q, Limits::default())?;
    if let Some(symbol) = graph.symbol_of(x) {
        for other in poly_p
            .support()
            .into_iter()
            .chain(poly_q.support())
            .filter(|&g| g != gx)
        {
            if graph.depends_on(graph.find(gens.node(other)?), symbol) {
                return None;
            }
        }
    }
    let g = multifactor::poly_gcd(&poly_p, &poly_q)?;
    Some(to_term(graph, &gens, &g))
}

fn normalize_poly_floats(
    poly: &Poly,
    op: &str,
) -> Option<Poly> {
    match poly.normalize_exact_floats() {
        | Ok(p) => Some(p),
        | Err(v) => {
            diag::report(
                Diag::new(
                    DiagKind::Domain,
                    format!("cannot factor polynomial with non-rational float coefficient {v}"),
                )
                .in_op(op)
                .at(0),
            );
            None
        },
    }
}

/// Factors a non-zero exact polynomial into `(unit, Vec<(base_node, multiplicity)>)`.
fn factor_poly_parts(
    graph: &mut Graph,
    gens: &Gens,
    poly: &Poly,
) -> Option<(BigRational, Vec<(NodeId, u32)>)> {
    let support = poly.support();
    if support.is_empty() {
        let c = poly.as_constant()?.to_rational()?;
        return Some((c, Vec::new()));
    }
    if let &[only] = support.as_slice() {
        let coefficients: QPoly = poly
            .univariate_in(only)?
            .iter()
            .map(Number::to_rational)
            .collect::<Option<_>>()?;
        let x = gens.node(only)?;
        let (unit, factors) = univariate::factor(&coefficients);
        let mut out = Vec::with_capacity(factors.len());
        for (f, mult) in factors {
            let coeffs: Vec<BigRational> = f.into_iter().map(BigRational::from_integer).collect();
            out.push((from_rational(graph, &coeffs, x), mult));
        }
        return Some((unit, out));
    }
    // Several generators: pull out the numeric content and the monomial
    // common to all terms, then split the rest into irreducible factors
    // (Kronecker reduction to the univariate factoriser).
    let mut content = BigRational::from_integer(BigInt::from(0));
    let mut common: Option<Vec<(u32, u32)>> = None;
    for (mono, c) in poly.terms() {
        let c = c.to_rational()?;
        content = rational_gcd(&content, &c);
        common = Some(match common {
            | None => mono.clone(),
            | Some(old) => {
                old.iter()
                    .filter_map(|&(g, e)| {
                        mono.iter()
                            .find(|&&(h, _)| h == g)
                            .map(|&(_, f)| (g, e.min(f)))
                    })
                    .collect()
            },
        });
    }
    let common = common.unwrap_or_default();
    let mut reduced = Poly::zero();
    for (mono, c) in poly.terms() {
        let lowered: Vec<(u32, u32)> = mono
            .iter()
            .filter_map(|&(g, e)| {
                let shared = common.iter().find(|&&(h, _)| h == g).map_or(0, |&(_, f)| f);
                (e > shared).then_some((g, e - shared))
            })
            .collect();
        let scaled = Number::rat(c.to_rational()? / &content);
        reduced = reduced.add(&Poly::monomial(lowered, scaled));
    }
    let (unit, pieces) = multifactor::factor(&reduced, &support)
        .unwrap_or_else(|| (Number::from(1), vec![(reduced.clone(), 1)]));
    let total_unit = content * unit.to_rational()?;
    let mut out = Vec::with_capacity(common.len() + pieces.len());
    for (g, exp) in common {
        out.push((gens.node(g)?, exp));
    }
    for (g, m) in pieces {
        out.push((to_term(graph, gens, &g), m));
    }
    Some((total_unit, out))
}

fn factor(
    graph: &mut Graph,
    e: NodeId,
) -> Option<NodeId> {
    let term = best(graph, e)?;
    let mut gens = Gens::default();
    let mut r = ratio(graph, &mut gens, term, Limits::default())?;
    if r.denom.is_zero() {
        diag::report(
            Diag::new(DiagKind::Domain, "division by zero in factor")
                .in_op("factor")
                .at(0),
        );
        return None;
    }
    r.numer = normalize_poly_floats(&r.numer, "factor")?;
    r.denom = normalize_poly_floats(&r.denom, "factor")?;
    if r.numer.is_zero() {
        return Some(graph.int(0));
    }
    if r.denom.as_constant().is_none() {
        cancel_ratio(graph, &gens, &mut r);
    }
    if let Some(c) = r.denom.as_constant() {
        let scaled = r.numer.scale(&c.recip()?);
        let (unit, parts) = factor_poly_parts(graph, &gens, &scaled)?;
        let mut factors = Vec::with_capacity(parts.len() + 1);
        if !unit.is_one() || parts.is_empty() {
            factors.push(graph.num(Number::rat(unit)));
        }
        for (base, m) in parts {
            factors.push(power(graph, base, m as usize).unwrap_or(base));
        }
        return Some(match factors.as_slice() {
            | [only] => *only,
            | _ => graph.node(core::MUL, &factors),
        });
    }
    let (unit_n, n_parts) = factor_poly_parts(graph, &gens, &r.numer)?;
    let (unit_d, d_parts) = factor_poly_parts(graph, &gens, &r.denom)?;
    let unit = unit_n / unit_d;
    let mut factors = Vec::with_capacity(n_parts.len() + d_parts.len() + 1);
    if !unit.is_one() || (n_parts.is_empty() && d_parts.is_empty()) {
        factors.push(graph.num(Number::rat(unit)));
    }
    for (base, m) in n_parts {
        factors.push(power(graph, base, m as usize).unwrap_or(base));
    }
    for (base, m) in d_parts {
        let exp = graph.int(-i64::from(m));
        factors.push(graph.node(core::POW, &[base, exp]));
    }
    Some(match factors.as_slice() {
        | [only] => *only,
        | _ => graph.node(core::MUL, &factors),
    })
}

/// Complex factorization of `e` (splits over Q, Q(i) via Trager's algorithm,
/// and quadratic radicals with `I`).
fn cfactor(
    graph: &mut Graph,
    e: NodeId,
) -> Option<NodeId> {
    let term = best(graph, e)?;
    let mut gens = Gens::default();
    let poly = from_term(graph, &mut gens, term, Limits::default())?;
    let poly = normalize_poly_floats(&poly, "cfactor")?;
    let support = poly.support();
    if let &[only] = support.as_slice() {
        let coefficients: QPoly = poly
            .univariate_in(only)?
            .iter()
            .map(Number::to_rational)
            .collect::<Option<_>>()?;
        let x = gens.node(only)?;
        return Some(cfactor_univariate(graph, &coefficients, x));
    }
    // Multivariate: factor over Q first, then split simple sum-of-squares quadratics.
    let q_factored = factor(graph, e)?;
    let Some(i_op) = graph.ops().lookup("I") else {
        return Some(q_factored);
    };
    let i_node = graph.node(i_op, &[]);
    if graph.op(q_factored) == core::MUL {
        let parts: Vec<NodeId> = graph.children(q_factored).to_vec();
        let mut out = Vec::with_capacity(parts.len());
        for part in parts {
            out.push(split_quadratic_complex_mv(graph, part, i_node).unwrap_or(part));
        }
        return Some(graph.node(core::MUL, &out));
    }
    Some(split_quadratic_complex_mv(graph, q_factored, i_node).unwrap_or(q_factored))
}

fn split_quadratic_complex_mv(
    graph: &mut Graph,
    node: NodeId,
    i_node: NodeId,
) -> Option<NodeId> {
    let mut gens = Gens::default();
    let poly = from_term(graph, &mut gens, node, Limits::default())?;
    let supp = poly.support();
    if supp.len() != 2 {
        return None;
    }
    let (v0, v1) = (supp[0], supp[1]);
    // Handle c0 * v0^2 + c1 * v1^2 where c0, c1 > 0 and sqrt(c1/c0) is rational.
    if poly.len() == 2 && poly.degree_in(v0) == 2 && poly.degree_in(v1) == 2 {
        let c0 = poly
            .coefficients_in(v0)
            .get(2)?
            .as_constant()?
            .to_rational()?;
        let c1 = poly
            .coefficients_in(v1)
            .get(2)?
            .as_constant()?
            .to_rational()?;
        if c0.is_positive() && c1.is_positive() {
            let ratio = c1 / c0.clone();
            let num_sqrt = integer_sqrt_exact(ratio.numer())?;
            let den_sqrt = integer_sqrt_exact(ratio.denom())?;
            let k = BigRational::new(num_sqrt, den_sqrt);
            let x = gens.node(v0)?;
            let y = gens.node(v1)?;
            let k_node = graph.num(Number::rat(k));
            let ky_i = graph.node(core::MUL, &[k_node, i_node, y]);
            let minus_one = graph.int(-1);
            let neg_ky_i = graph.node(core::MUL, &[minus_one, ky_i]);
            let f1 = graph.node(core::ADD, &[x, neg_ky_i]);
            let f2 = graph.node(core::ADD, &[x, ky_i]);
            let c0_node = graph.num(Number::rat(c0.clone()));
            return Some(if c0.is_one() {
                graph.node(core::MUL, &[f1, f2])
            } else {
                graph.node(core::MUL, &[c0_node, f1, f2])
            });
        }
    }
    None
}

fn integer_sqrt_exact(n: &BigInt) -> Option<BigInt> {
    if n.sign() == num_bigint::Sign::Minus {
        return None;
    }
    let s = n.sqrt();
    (&s * &s == *n).then_some(s)
}

fn cfactor_univariate(
    graph: &mut Graph,
    coefficients: &QPoly,
    x: NodeId,
) -> NodeId {
    let (unit, factors) = univariate::factor(coefficients);
    let mut parts: Vec<NodeId> = Vec::new();
    let unit_node = graph.num(Number::rat(unit.clone()));
    if !unit.is_one() {
        parts.push(unit_node);
    }
    for (zpoly, mult) in factors {
        let qpoly: QPoly = zpoly.into_iter().map(BigRational::from_integer).collect();
        let split_factors = split_factor_over_c(graph, &qpoly, x);
        for f in split_factors {
            parts.push(power(graph, f, mult as usize).unwrap_or(f));
        }
    }
    match parts.as_slice() {
        | [] => graph.int(1),
        | [only] => *only,
        | _ => graph.node(core::MUL, &parts),
    }
}

fn split_factor_over_c(
    graph: &mut Graph,
    qpoly: &QPoly,
    x: NodeId,
) -> Vec<NodeId> {
    let deg = qpoly.len().saturating_sub(1);
    if deg == 1 {
        let numbers: Vec<Number> = qpoly.iter().cloned().map(Number::rat).collect();
        let p = Poly::from_univariate(0, &numbers);
        let mut gens = Gens::default();
        gens.index(graph, x);
        return vec![to_term(graph, &gens, &p)];
    }
    if deg == 2
        && let Some(linear_pair) = split_quadratic_over_c(graph, qpoly, x)
    {
        return linear_pair;
    }
    // For deg >= 3, try Trager's algorithm over Q(i) via resultant(t^2 + 1, qpoly(x - s*t))
    if deg >= 3
        && let Some(qi_factors) = trager_split_qi(graph, qpoly, x)
    {
        return qi_factors;
    }
    let numbers: Vec<Number> = qpoly.iter().cloned().map(Number::rat).collect();
    let p = Poly::from_univariate(0, &numbers);
    let mut gens = Gens::default();
    gens.index(graph, x);
    vec![to_term(graph, &gens, &p)]
}

fn split_quadratic_over_c(
    graph: &mut Graph,
    qpoly: &QPoly,
    x: NodeId,
) -> Option<Vec<NodeId>> {
    use num_traits::Signed;
    use num_traits::Zero;
    let c = &qpoly[0];
    let b = &qpoly[1];
    let a = &qpoly[2];
    let two_a = a * BigRational::from_integer(BigInt::from(2));
    let disc = b * b - BigRational::from_integer(BigInt::from(4)) * a * c;
    let centre = -b / &two_a;
    let i_op = graph.ops().lookup("I")?;
    let i_node = graph.node(i_op, &[]);

    let sqrt_abs_disc = if let (Some(ns), Some(ds)) = (
        integer_sqrt_exact(disc.abs().numer()),
        integer_sqrt_exact(disc.abs().denom()),
    ) {
        let val = BigRational::new(ns, ds) / two_a.abs();
        graph.num(Number::rat(val))
    } else {
        let half = graph.num(Number::fraction(1, 2)?);
        let disc_abs_node = graph.num(Number::rat(disc.abs()));
        let rad = graph.node(core::POW, &[disc_abs_node, half]);
        let inv_2a = graph.num(Number::rat(two_a.abs().recip()));
        graph.node(core::MUL, &[inv_2a, rad])
    };

    let offset = if disc.is_negative() {
        graph.node(core::MUL, &[sqrt_abs_disc, i_node])
    } else {
        sqrt_abs_disc
    };

    let minus_one = graph.int(-1);
    let mut linear = Vec::with_capacity(2);
    if !a.is_one() {
        linear.push(graph.num(Number::rat(a.clone())));
    }
    for sign in [-1_i64, 1] {
        let signed_off = if sign < 0 {
            graph.node(core::MUL, &[minus_one, offset])
        } else {
            offset
        };
        let root = if centre.is_zero() {
            signed_off
        } else {
            let c_node = graph.num(Number::rat(centre.clone()));
            graph.node(core::ADD, &[c_node, signed_off])
        };
        let neg_root = graph.node(core::MUL, &[minus_one, root]);
        linear.push(graph.node(core::ADD, &[x, neg_root]));
    }
    Some(linear)
}

/// Complex polynomial in Q(i)[x], represented as `(re, im)` pairs per degree.
type QiPoly = Vec<(BigRational, BigRational)>;

fn qi_trim(p: &mut QiPoly) {
    use num_traits::Zero;
    while p.last().is_some_and(|(r, i)| r.is_zero() && i.is_zero()) {
        p.pop();
    }
}

fn qi_mul_scalar(
    (ar, ai): &(BigRational, BigRational),
    (br, bi): &(BigRational, BigRational),
) -> (BigRational, BigRational) {
    (ar * br - ai * bi, ar * bi + ai * br)
}

fn qi_inv((r, i): &(BigRational, BigRational)) -> Option<(BigRational, BigRational)> {
    use num_traits::Zero;
    let norm = r * r + i * i;
    if norm.is_zero() {
        return None;
    }
    Some((r / &norm, -i / &norm))
}

fn qi_gcd(
    mut a: QiPoly,
    mut b: QiPoly,
) -> Option<QiPoly> {
    qi_trim(&mut a);
    qi_trim(&mut b);
    while !b.is_empty() {
        // Compute a mod b
        let mut rem = a;
        let b_deg = b.len() - 1;
        let b_lc_inv = qi_inv(b.last()?)?;
        while rem.len() >= b.len() {
            let shift = rem.len() - b.len();
            let factor = qi_mul_scalar(rem.last()?, &b_lc_inv);
            for j in 0..=b_deg {
                let prod = qi_mul_scalar(&factor, &b[j]);
                rem[shift + j].0 -= prod.0;
                rem[shift + j].1 -= prod.1;
            }
            qi_trim(&mut rem);
        }
        a = b;
        b = rem;
    }
    if let Some(lc) = a.last().cloned()
        && let Some(inv) = qi_inv(&lc)
    {
        for c in &mut a {
            *c = qi_mul_scalar(c, &inv);
        }
    }
    Some(a)
}

fn trager_split_qi(
    graph: &mut Graph,
    qpoly: &QPoly,
    x: NodeId,
) -> Option<Vec<NodeId>> {
    use num_traits::Zero;
    let i_op = graph.ops().lookup("I")?;
    let i_node = graph.node(i_op, &[]);
    // Try s = 0, 1, 2: Norm(qpoly(x - s*I)) = qpoly(x - s*I) * qpoly(x + s*I)
    for s in 0_i64..=2 {
        // Evaluate qpoly(x - s*I) as QiPoly
        let s_rat = BigRational::from_integer(BigInt::from(s));
        let mut f_re = vec![BigRational::zero(); qpoly.len()];
        let mut f_im = vec![BigRational::zero(); qpoly.len()];
        // Binomial expansion of (x - s*I)^k
        let mut binom_re = vec![BigRational::one()];
        let mut binom_im = vec![BigRational::zero()];
        for (k, ck) in qpoly.iter().enumerate() {
            for j in 0..=k {
                f_re[j] += ck * &binom_re[j];
                f_im[j] += ck * &binom_im[j];
            }
            // Multiply (binom_re + I*binom_im) by (x - s*I)
            let mut next_re = vec![BigRational::zero(); k + 2];
            let mut next_im = vec![BigRational::zero(); k + 2];
            for j in 0..=k {
                next_re[j + 1] += &binom_re[j];
                next_im[j + 1] += &binom_im[j];
                // * (-s*I)
                next_re[j] += &binom_im[j] * &s_rat;
                next_im[j] -= &binom_re[j] * &s_rat;
            }
            binom_re = next_re;
            binom_im = next_im;
        }
        // Norm N(x) = f_re(x)^2 + f_im(x)^2
        let mut norm = vec![BigRational::zero(); 2 * qpoly.len() - 1];
        for (i, ri) in f_re.iter().enumerate() {
            for (j, rj) in f_re.iter().enumerate() {
                norm[i + j] += ri * rj;
            }
        }
        for (i, ii) in f_im.iter().enumerate() {
            for (j, ij) in f_im.iter().enumerate() {
                norm[i + j] += ii * ij;
            }
        }
        while norm.last().is_some_and(BigRational::is_zero) {
            norm.pop();
        }
        let (_, norm_factors) = univariate::factor(&norm);
        if norm_factors.len() <= 1 && norm_factors.first().is_none_or(|(_, m)| *m == 1) {
            // Irreducible over Q(i)
            if norm_factors.len() == 1 {
                return None;
            }
        }
        // Check square-free (all multiplicities == 1)
        if norm_factors.iter().any(|(_, m)| *m > 1) {
            continue;
        }
        if norm_factors.len() <= 1 {
            return None;
        }
        let orig_qi: QiPoly = qpoly
            .iter()
            .map(|c| (c.clone(), BigRational::zero()))
            .collect();
        let mut out = Vec::new();
        for (zf, _) in norm_factors {
            // Shift zf(x + s*I)
            let mut shifted: QiPoly = vec![(BigRational::zero(), BigRational::zero()); zf.len()];
            let mut b_re = vec![BigRational::one()];
            let mut b_im = vec![BigRational::zero()];
            for (k, ck_z) in zf.iter().enumerate() {
                let ck = BigRational::from_integer(ck_z.clone());
                for j in 0..=k {
                    shifted[j].0 += &ck * &b_re[j];
                    shifted[j].1 += &ck * &b_im[j];
                }
                let mut next_re = vec![BigRational::zero(); k + 2];
                let mut next_im = vec![BigRational::zero(); k + 2];
                for j in 0..=k {
                    next_re[j + 1] += &b_re[j];
                    next_im[j + 1] += &b_im[j];
                    // * (+s*I)
                    next_re[j] -= &b_im[j] * &s_rat;
                    next_im[j] += &b_re[j] * &s_rat;
                }
                b_re = next_re;
                b_im = next_im;
            }
            let g = qi_gcd(orig_qi.clone(), shifted)?;
            if g.len() > 1 {
                out.push(qi_poly_to_term(graph, &g, x, i_node));
            }
        }
        if !out.is_empty() {
            return Some(out);
        }
    }
    None
}

fn qi_poly_to_term(
    graph: &mut Graph,
    p: &QiPoly,
    x: NodeId,
    i_node: NodeId,
) -> NodeId {
    use num_traits::Zero;
    let mut sum_terms = Vec::new();
    for (deg, (re, im)) in p.iter().enumerate() {
        if re.is_zero() && im.is_zero() {
            continue;
        }
        let coeff_node = match (re.is_zero(), im.is_zero()) {
            | (false, true) => graph.num(Number::rat(re.clone())),
            | (true, false) => {
                let im_n = graph.num(Number::rat(im.clone()));
                graph.node(core::MUL, &[im_n, i_node])
            },
            | (false, false) => {
                let re_n = graph.num(Number::rat(re.clone()));
                let im_n = graph.num(Number::rat(im.clone()));
                let im_term = graph.node(core::MUL, &[im_n, i_node]);
                graph.node(core::ADD, &[re_n, im_term])
            },
            | (true, true) => continue,
        };
        let term = if deg == 0 {
            coeff_node
        } else {
            let x_pow = power(graph, x, deg).unwrap_or(x);
            if re == &BigRational::one() && im.is_zero() {
                x_pow
            } else {
                graph.node(core::MUL, &[coeff_node, x_pow])
            }
        };
        sum_terms.push(term);
    }
    match sum_terms.as_slice() {
        | [] => graph.int(0),
        | [only] => *only,
        | _ => graph.node(core::ADD, &sum_terms),
    }
}

/// Converts the polynomials of `list(p1, ...)` to the Gröbner
/// representation over the variables of `list(x1, ...)`. `None` when a
/// polynomial involves anything but those variables, or inexact numbers.
pub(crate) fn to_groebner(
    graph: &mut Graph,
    polys: NodeId,
    vars: NodeId,
    order: Order,
) -> Option<(Vec<GPoly>, Gens)> {
    if graph.op(polys) != core::LIST || graph.op(vars) != core::LIST {
        return None;
    }
    let variables = graph.children(vars).to_vec();
    let mut gens = Gens::default();
    for &v in &variables {
        graph.symbol_of(v)?;
        gens.index(graph, v);
    }
    if gens.len() != variables.len() {
        return None;
    }
    let mut out = Vec::new();
    for p in graph.children(polys).to_vec() {
        // An equation `l = r` stands for `l - r`.
        let term = match *graph.children(p) {
            | [lhs, rhs] if graph.op(p) == core::EQ => {
                let minus_one = graph.int(-1);
                let negated = graph.node(core::MUL, &[minus_one, rhs]);
                graph.node(core::ADD, &[lhs, negated])
            },
            | _ => p,
        };
        let term = best(graph, term)?;
        let poly = from_term(graph, &mut gens, term, Limits::default())?;
        if gens.len() != variables.len() {
            return None;
        }
        let mut terms = Vec::with_capacity(poly.len());
        for (mono, coeff) in poly.terms() {
            let mut exponents = vec![0_u32; variables.len()];
            for &(generator, e) in mono {
                *exponents.get_mut(generator as usize)? = e;
            }
            terms.push((exponents, coeff.to_rational()?));
        }
        out.push(GPoly::new(terms, order));
    }
    Some((out, gens))
}

/// Converts a Gröbner-representation polynomial back to a term.
pub(crate) fn from_groebner(
    graph: &mut Graph,
    gens: &Gens,
    poly: &GPoly,
) -> NodeId {
    let mut out = Poly::zero();
    for (exponents, coeff) in poly.terms() {
        let mono: Vec<(u32, u32)> = exponents
            .iter()
            .enumerate()
            .filter(|&(_, &e)| e > 0)
            .filter_map(|(g, &e)| u32::try_from(g).ok().map(|g| (g, e)))
            .collect();
        out = out.add(&Poly::monomial(mono, Number::rat(coeff.clone())));
    }
    to_term(graph, gens, &out)
}

fn groebner_basis(
    graph: &mut Graph,
    polys: NodeId,
    vars: NodeId,
    order: Order,
) -> Option<NodeId> {
    let (generators, gens) = to_groebner(graph, polys, vars, order)?;
    let basis = f4::f4_via_in(
        &field::Domain::Rational,
        &generators,
        order,
        f4::F4Limits::default(),
    )
    .or_else(|| groebner::groebner_via(&generators, order, GroebnerLimits::default()))?;
    let terms: Vec<NodeId> = basis
        .iter()
        .map(|g| from_groebner(graph, &gens, g))
        .collect();
    Some(graph.node(core::LIST, &terms))
}

fn rur_basis(
    graph: &mut Graph,
    polys: NodeId,
    vars: NodeId,
) -> Option<NodeId> {
    let (generators, gens) = to_groebner(graph, polys, vars, Order::GradedRevLex)?;
    let n_vars = gens.len();
    let res = rur::compute_rur(&generators, n_vars)?;
    let t_sym = graph.interner_mut().fresh_symbol("t");
    let t_node = graph.symbol_node(t_sym);
    let qpoly_to_term = |graph: &mut Graph, qp: &[BigRational]| -> NodeId {
        let numbers: Vec<Number> = qp.iter().cloned().map(Number::rat).collect();
        let p = Poly::from_univariate(0, &numbers);
        let mut t_gens = Gens::default();
        t_gens.index(graph, t_node);
        to_term(graph, &t_gens, &p)
    };
    let f_term = qpoly_to_term(graph, &res.f);
    let df_term = qpoly_to_term(graph, &res.df);
    let g_terms: Vec<NodeId> = res.g.iter().map(|gp| qpoly_to_term(graph, gp)).collect();
    let g_list = graph.node(core::LIST, &g_terms);
    let mut sep_terms = Vec::new();
    for (idx, &c) in res.sep.iter().enumerate() {
        if c == 0 {
            continue;
        }
        let var_node = gens.node(u32::try_from(idx).ok()?)?;
        if c == 1 {
            sep_terms.push(var_node);
        } else {
            let c_node = graph.int(c);
            sep_terms.push(graph.node(core::MUL, &[c_node, var_node]));
        }
    }
    let sep_node = match sep_terms.as_slice() {
        | [] => graph.int(0),
        | [only] => *only,
        | _ => graph.node(core::ADD, &sep_terms),
    };
    Some(graph.node(core::LIST, &[f_term, df_term, g_list, sep_node]))
}

/// Greatest common divisor of two rationals: the largest rational dividing
/// both with integer quotients. Positive; `gcd(0, x) = |x|`.
fn rational_gcd(
    a: &BigRational,
    b: &BigRational,
) -> BigRational {
    use num_integer::Integer;
    use num_traits::Signed;
    use num_traits::Zero;
    if a.is_zero() {
        return b.abs();
    }
    if b.is_zero() {
        return a.abs();
    }
    BigRational::new(a.numer().gcd(b.numer()), a.denom().lcm(b.denom()))
}

/// A quotient of two polynomials over a shared generator table.
#[derive(Clone)]
pub(crate) struct PolyRatio {
    /// Numerator.
    pub(crate) numer: Poly,
    /// Denominator; never the zero polynomial for a well-formed term.
    pub(crate) denom: Poly,
}

/// Rewrites the term `node` as a single quotient of polynomials, treating
/// negative integer powers as denominators.
pub(crate) fn ratio(
    graph: &mut Graph,
    gens: &mut Gens,
    node: NodeId,
    limits: Limits,
) -> Option<PolyRatio> {
    let one = || Poly::constant(Number::from(1));
    let children = graph.children(node).to_vec();
    if graph.op(node) == core::ADD {
        let mut acc = PolyRatio {
            numer: Poly::zero(),
            denom: one(),
        };
        for child in children {
            let r = ratio(graph, gens, child, limits)?;
            acc = if acc.denom == r.denom {
                PolyRatio {
                    numer: acc.numer.add(&r.numer),
                    denom: acc.denom,
                }
            } else {
                PolyRatio {
                    numer: acc
                        .numer
                        .mul(&r.denom, limits.terms)?
                        .add(&r.numer.mul(&acc.denom, limits.terms)?),
                    denom: acc.denom.mul(&r.denom, limits.terms)?,
                }
            };
        }
        return Some(acc);
    }
    if graph.op(node) == core::MUL {
        let mut acc = PolyRatio {
            numer: one(),
            denom: one(),
        };
        for child in children {
            let r = ratio(graph, gens, child, limits)?;
            acc = PolyRatio {
                numer: acc.numer.mul(&r.numer, limits.terms)?,
                denom: acc.denom.mul(&r.denom, limits.terms)?,
            };
        }
        return Some(acc);
    }
    if let (true, &[base, exp]) = (graph.op(node) == core::POW, children.as_slice())
        && let Some(e) = graph.number_of(exp).and_then(Number::to_i64)
    {
        let magnitude = u32::try_from(e.unsigned_abs())
            .ok()
            .filter(|&m| m <= limits.exponent)?;
        let r = ratio(graph, gens, base, limits)?;
        let (numer, denom) = (
            r.numer.pow(magnitude, limits.terms)?,
            r.denom.pow(magnitude, limits.terms)?,
        );
        return Some(if e < 0 {
            PolyRatio {
                numer: denom,
                denom: numer,
            }
        } else {
            PolyRatio { numer, denom }
        });
    }
    Some(PolyRatio {
        numer: from_term_shared(graph, gens, node, limits)?,
        denom: one(),
    })
}

/// [`from_term`] against an existing generator table.
fn from_term_shared(
    graph: &mut Graph,
    gens: &mut Gens,
    node: NodeId,
    limits: Limits,
) -> Option<Poly> {
    from_term(graph, gens, node, limits)
}

fn cancel_ratio(
    graph: &Graph,
    gens: &Gens,
    r: &mut PolyRatio,
) {
    // Cancel a common factor when the quotient is univariate or multivariate over Q.
    let mut support = r.numer.support();
    support.extend(r.denom.support());
    support.sort_unstable();
    support.dedup();
    if let &[only] = support.as_slice() {
        let as_q = |p: &Poly| -> Option<QPoly> {
            p.univariate_in(only)?
                .iter()
                .map(Number::to_rational)
                .collect()
        };
        if let (Some(n), Some(d)) = (as_q(&r.numer), as_q(&r.denom)) {
            let g = multifactor::gcd_q(&n, &d);
            let lead = d.last().cloned().unwrap_or_else(BigRational::one);
            // Normalise so that the denominator is monic.
            let scaled: QPoly = g.iter().map(|c| c * &lead).collect();
            if let (Some((nq, _)), Some((dq, _))) = (
                univariate::divrem(&n, &scaled),
                univariate::divrem(&d, &scaled),
            ) {
                let back = |q: &QPoly| {
                    let numbers: Vec<Number> = q.iter().cloned().map(Number::rat).collect();
                    Poly::from_univariate(only, &numbers)
                };
                *r = PolyRatio {
                    numer: back(&nq),
                    denom: back(&dq),
                };
            }
        }
    } else if !support.is_empty()
        && r.numer.is_exact()
        && r.denom.is_exact()
        && let Some(g) = multifactor::poly_gcd(&r.numer, &r.denom)
        && g.as_constant().is_none()
        && let (Some(nq), Some(dq)) = (
            r.numer.div_exact(&g, Limits::default().terms),
            r.denom.div_exact(&g, Limits::default().terms),
        )
    {
        *r = PolyRatio { numer: nq, denom: dq };
    }
    // If algebraic generators (radicals a^(p/q) or I) are present, rationalize
    // the denominator modulo alpha^d = c and cancel common Q[vars] factors.
    cancel_algebraic_generators(graph, gens, r);
}

fn together(
    graph: &mut Graph,
    e: NodeId,
    cancel: bool,
) -> Option<NodeId> {
    let term = best(graph, e)?;
    together_with_limits(graph, term, cancel, Limits::default())
}

fn together_with_limits(
    graph: &mut Graph,
    term: NodeId,
    cancel: bool,
    limits: Limits,
) -> Option<NodeId> {
    let mut gens = Gens::default();
    let mut r = ratio(graph, &mut gens, term, limits)?;
    if r.denom.is_zero() {
        return None;
    }
    if cancel {
        cancel_ratio(graph, &gens, &mut r);
    }
    let numer = to_term(graph, &gens, &r.numer);
    if let Some(c) = r.denom.as_constant() {
        let inverse = graph.num(c.recip()?);
        return Some(if c.is_one() {
            numer
        } else {
            graph.node(core::MUL, &[inverse, numer])
        });
    }
    let denom = to_term(graph, &gens, &r.denom);
    let minus_one = graph.int(-1);
    let inverse = graph.node(core::POW, &[denom, minus_one]);
    let (numer, _denom) = (numer, denom);
    Some(if graph.number_of(numer).is_some_and(Number::is_one) {
        inverse
    } else {
        graph.node(core::MUL, &[numer, inverse])
    })
}

/// Simplifies trigonometric expressions by rewriting `tan`/`cot`/`sec`/`csc`
/// to `sin`/`cos`, cancelling rational factors, and reducing modulo
/// `sin(u)^2 + cos(u)^2 = 1`.
fn trigsimp(
    graph: &mut Graph,
    e: NodeId,
) -> Option<NodeId> {
    fn expand_trig(
        graph: &mut Graph,
        node: NodeId,
        operators: &[Option<OpId>; 6],
        common_angles: &HashSet<NodeId>,
    ) -> NodeId {
        let [sin_op, cos_op, tan_op, cot_op, sec_op, csc_op] = *operators;
        let op = graph.op(node);
        let raw_children = graph.children(node);
        if raw_children.is_empty() {
            return node;
        }
        // Rewriting children interns new nodes and can move the graph's
        // backing storage. Reuse this owned copy as the output vector.
        let mut children = raw_children.to_vec();
        for child in &mut children {
            *child = expand_trig(graph, *child, operators, common_angles);
        }
        if let &[u] = children.as_slice()
            && let (Some(s), Some(c)) = (sin_op, cos_op)
        {
            if op == s
                && graph.op(u) == core::MUL
                && let &[a, b] = graph.children(u)
                && let Some(angle) = [(a, b), (b, a)].into_iter().find_map(|(factor, angle)| {
                    (common_angles.contains(&angle)
                        && graph
                            .number_of(factor)
                            .is_some_and(|n| *n == Number::from(2)))
                    .then_some(angle)
                })
            {
                let two = graph.int(2);
                let sine = graph.node(s, &[angle]);
                let cosine = graph.node(c, &[angle]);
                return graph.node(core::MUL, &[two, sine, cosine]);
            }
            let minus_one = graph.int(-1);
            if Some(op) == tan_op {
                let su = graph.node(s, &[u]);
                let cu = graph.node(c, &[u]);
                let inv = graph.node(core::POW, &[cu, minus_one]);
                return graph.node(core::MUL, &[su, inv]);
            }
            if Some(op) == cot_op {
                let su = graph.node(s, &[u]);
                let cu = graph.node(c, &[u]);
                let inv = graph.node(core::POW, &[su, minus_one]);
                return graph.node(core::MUL, &[cu, inv]);
            }
            if Some(op) == sec_op {
                let cu = graph.node(c, &[u]);
                return graph.node(core::POW, &[cu, minus_one]);
            }
            if Some(op) == csc_op {
                let su = graph.node(s, &[u]);
                return graph.node(core::POW, &[su, minus_one]);
            }
        }
        graph.node(op, &children)
    }

    let term = best(graph, e)?;
    let sin_op = graph.ops().lookup("sin");
    let cos_op = graph.ops().lookup("cos");
    let tan_op = graph.ops().lookup("tan");
    let cot_op = graph.ops().lookup("cot");
    let sec_op = graph.ops().lookup("sec");
    let csc_op = graph.ops().lookup("csc");

    // Rewrite sin(2u) only when the corresponding sin(u) and cos(u)
    // already occur. A lone double angle is already the shorter form.
    let mut sines = HashSet::new();
    let mut cosines = HashSet::new();
    let mut seen = HashSet::new();
    let mut pending = vec![term];
    while let Some(node) = pending.pop() {
        if seen.insert(node) {
            let children = graph.children(node);
            if let &[angle] = children {
                let op = Some(graph.op(node));
                if op == sin_op {
                    sines.insert(angle);
                } else if op == cos_op {
                    cosines.insert(angle);
                }
            }
            pending.extend(children.iter().copied());
        }
    }
    sines.retain(|angle| cosines.contains(angle));
    let expanded = expand_trig(
        graph,
        term,
        &[sin_op, cos_op, tan_op, cot_op, sec_op, csc_op],
        &sines,
    );
    let mut gens = Gens::default();
    let mut r = ratio(graph, &mut gens, expanded, Limits::default())?;
    let cancel_ratio = |mut ratio: PolyRatio| -> PolyRatio {
        if !ratio.denom.is_zero()
            && ratio.numer.is_exact()
            && ratio.denom.is_exact()
            && let Some(g) = multifactor::poly_gcd(&ratio.numer, &ratio.denom)
            && g.as_constant().is_none()
            && let (Some(nq), Some(dq)) = (
                ratio.numer.div_exact(&g, Limits::default().terms),
                ratio.denom.div_exact(&g, Limits::default().terms),
            )
        {
            ratio = PolyRatio { numer: nq, denom: dq };
        }
        ratio
    };
    let reduce_pyth = |p: &Poly, eliminate: u32, keep: u32| -> Poly {
        let coeffs = p.coefficients_in(eliminate);
        if coeffs.len() <= 2 {
            return p.clone();
        }
        let one_minus_k2 =
            Poly::constant(Number::from(1)).sub(&Poly::monomial(vec![(keep, 2)], Number::from(1)));
        let mut acc = Poly::zero();
        let mut pow_e2 = Poly::constant(Number::from(1));
        for (deg, cp) in coeffs.iter().enumerate() {
            if !cp.is_zero() {
                let mut term = cp.clone();
                if deg % 2 == 1 {
                    term = term
                        .mul(&Poly::generator(eliminate), Limits::default().terms)
                        .unwrap_or(term);
                }
                if let Some(prod) = term.mul(&pow_e2, Limits::default().terms) {
                    acc = acc.add(&prod);
                }
            }
            if deg % 2 == 1 {
                pow_e2 = pow_e2
                    .mul(&one_minus_k2, Limits::default().terms)
                    .unwrap_or(pow_e2);
            }
        }
        acc
    };
    // Reduce sin(u)^2 -> 1 - cos(u)^2 and cos(u)^2 -> 1 - sin(u)^2, keeping the simpler form.
    if let (Some(s_op), Some(c_op)) = (sin_op, cos_op) {
        let mut pairs: Vec<(u32, u32)> = Vec::new();
        for g in 0..u32::try_from(gens.len()).unwrap_or(0) {
            if let Some(node) = gens.node(g)
                && graph.op(node) == s_op
                && let &[arg] = graph.children(node)
            {
                let c_node = graph.node(c_op, &[arg]);
                let cg = gens.index(graph, c_node);
                pairs.push((g, cg));
            }
        }
        let mut r_cos = PolyRatio {
            numer: r.numer.clone(),
            denom: r.denom.clone(),
        };
        for &(sg, cg) in &pairs {
            r_cos.numer = reduce_pyth(&r_cos.numer, sg, cg);
            r_cos.denom = reduce_pyth(&r_cos.denom, sg, cg);
        }
        r_cos = cancel_ratio(r_cos);

        let mut r_sin = r;
        for &(sg, cg) in &pairs {
            r_sin.numer = reduce_pyth(&r_sin.numer, cg, sg);
            r_sin.denom = reduce_pyth(&r_sin.denom, cg, sg);
        }
        r_sin = cancel_ratio(r_sin);

        let cost = |pr: &PolyRatio| -> (usize, u32) {
            (
                pr.numer.len() + pr.denom.len(),
                pr.numer
                    .total_degree()
                    .saturating_add(pr.denom.total_degree()),
            )
        };
        r = if cost(&r_sin) < cost(&r_cos) {
            r_sin
        } else {
            r_cos
        };
    } else {
        r = cancel_ratio(r);
    }
    let numer = to_term(graph, &gens, &r.numer);
    if let Some(c) = r.denom.as_constant() {
        let inverse = graph.num(c.recip()?);
        return Some(if c.is_one() {
            numer
        } else {
            graph.node(core::MUL, &[inverse, numer])
        });
    }
    let denom = to_term(graph, &gens, &r.denom);
    let minus_one = graph.int(-1);
    let inverse = graph.node(core::POW, &[denom, minus_one]);
    Some(if graph.number_of(numer).is_some_and(Number::is_one) {
        inverse
    } else {
        graph.node(core::MUL, &[numer, inverse])
    })
}

/// Detects an algebraic generator `alpha` with `alpha^2 = c` (such as `sqrt(2)`
/// or `I`), rationalizes `r.denom` via its conjugate, reduces `r.numer` modulo
/// `alpha^2 - c`, and cancels any common polynomial GCD in the remaining variables.
fn cancel_algebraic_generators(
    graph: &Graph,
    gens: &Gens,
    r: &mut PolyRatio,
) {
    if !r.numer.is_exact() || !r.denom.is_exact() {
        return;
    }
    let i_op = graph.ops().lookup("I");
    let sqrt_op = graph.ops().lookup("sqrt");
    let mut alg_gens: Vec<(u32, BigRational)> = Vec::new();
    for g in 0..u32::try_from(gens.len()).unwrap_or(0) {
        let Some(node) = gens.node(g) else {
            continue;
        };
        if Some(graph.op(node)) == i_op {
            alg_gens.push((g, BigRational::from_integer(BigInt::from(-1))));
            continue;
        }
        if Some(graph.op(node)) == sqrt_op
            && let &[base] = graph.children(node)
            && let Some(base_r) = graph.number_of(base).and_then(Number::to_rational)
        {
            alg_gens.push((g, base_r));
            continue;
        }
        if graph.op(node) == core::POW
            && let &[base, exp] = graph.children(node)
            && let (Some(base_r), Some(exp_r)) = (
                graph.number_of(base).and_then(Number::to_rational),
                graph.number_of(exp).and_then(Number::to_rational),
            )
            && *exp_r.denom() == BigInt::from(2)
            && *exp_r.numer() == BigInt::from(1)
        {
            alg_gens.push((g, base_r));
        }
    }
    for (alpha, c_val) in alg_gens {
        if r.denom.degree_in(alpha) == 0 && r.numer.degree_in(alpha) < 2 {
            continue;
        }
        let reduce_mod2 = |p: &Poly| -> Poly {
            let mut out = Poly::zero();
            let c_num = Number::rat(c_val.clone());
            for (m, coeff) in p.terms() {
                let mut e_alpha = 0_u32;
                let mut rest = Vec::with_capacity(m.len());
                for &(g, e) in m {
                    if g == alpha {
                        e_alpha = e;
                    } else {
                        rest.push((g, e));
                    }
                }
                let q = e_alpha / 2;
                let rem = e_alpha % 2;
                if rem == 1 {
                    rest.push((alpha, 1));
                    rest.sort_unstable();
                }
                let mut scale = Number::from(1);
                for _ in 0..q {
                    scale = scale.mul(&c_num);
                }
                out = out.add(&Poly::monomial(rest, coeff.mul(&scale)));
            }
            out
        };
        let numer_red = reduce_mod2(&r.numer);
        let denom_red = reduce_mod2(&r.denom);
        let d_coeffs = denom_red.coefficients_in(alpha);
        let d0 = d_coeffs.first().cloned().unwrap_or_else(Poly::zero);
        let d1 = d_coeffs.get(1).cloned().unwrap_or_else(Poly::zero);
        if d1.is_zero() {
            // Denominator is already free of alpha; cancel common factor in other vars.
            let n_coeffs = numer_red.coefficients_in(alpha);
            let mut g = d0.clone();
            for nc in &n_coeffs {
                if !nc.is_zero() {
                    let Some(next_g) = multifactor::poly_gcd(&g, nc) else {
                        return;
                    };
                    g = next_g;
                }
            }
            if g.as_constant().is_none()
                && let (Some(nq), Some(dq)) = (
                    numer_red.div_exact(&g, Limits::default().terms),
                    d0.div_exact(&g, Limits::default().terms),
                )
            {
                r.numer = nq;
                r.denom = dq;
            }
            continue;
        }
        // Conjugate of d0 + d1 * alpha is d0 - d1 * alpha.
        let conj = d0.sub(
            &d1.mul(&Poly::generator(alpha), Limits::default().terms)
                .unwrap_or_else(Poly::zero),
        );
        let Some(num_prod) = numer_red.mul(&conj, Limits::default().terms) else {
            continue;
        };
        let new_numer = reduce_mod2(&num_prod);
        let c_num = Number::rat(c_val.clone());
        let Some(d0_sq) = d0.mul(&d0, Limits::default().terms) else {
            continue;
        };
        let Some(d1_sq) = d1.mul(&d1, Limits::default().terms) else {
            continue;
        };
        let new_denom = d0_sq.sub(&d1_sq.scale(&c_num));
        if new_denom.is_zero() {
            continue;
        }
        let n_coeffs = new_numer.coefficients_in(alpha);
        let mut g = new_denom.clone();
        for nc in &n_coeffs {
            if !nc.is_zero() {
                let Some(next_g) = multifactor::poly_gcd(&g, nc) else {
                    return;
                };
                g = next_g;
            }
        }
        if g.as_constant().is_none()
            && let (Some(nq), Some(dq)) = (
                new_numer.div_exact(&g, Limits::default().terms),
                new_denom.div_exact(&g, Limits::default().terms),
            )
        {
            r.numer = nq;
            r.denom = dq;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rules::testing::eval;
    use crate::rules::testing::reduce_with;
    use crate::rules::testing::simplify;

    fn run(src: &str) -> String {
        simplify(&[poly()], src)
    }

    #[test]
    fn expand_is_pinned_against_cheaper_spellings() {
        assert_eq!(run("expand((x + 1)^2)"), "x^2 + 2*x + 1");
        assert_eq!(run("expand((x + y)*(x - y))"), "x^2 - y^2");
        assert_eq!(run("expand((a + b)^3)"), "a^3 + 3*a^2*b + 3*a*b^2 + b^3");
        // Nested inside something else, the expanded form survives too.
        assert_eq!(run("f(expand((x + 1)^2))"), "f(x^2 + 2*x + 1)");
        assert_eq!(run("expand(x*(x + 1)) - x^2"), "x");
    }

    #[test]
    fn collect_groups_by_powers() {
        assert_eq!(
            run("collect(a*x^2 + b*x + c*x^2 + d, x)"),
            "x^2*(a + c) + b*x + d"
        );
        assert_eq!(run("collect((x + y)^2, x)"), "x^2 + 2*x*y + y^2");
        assert_eq!(run("collect(x*y + x*z + x, x)"), "x*(y + z + 1)");
    }

    #[test]
    fn factor_univariate() {
        assert_eq!(run("factor(x^2 - 1)"), "(x - 1)*(x + 1)");
        assert_eq!(run("factor(x^2 + 2*x + 1)"), "(x + 1)^2");
        assert_eq!(run("factor(6*x^2 + 5*x + 1)"), "(2*x + 1)*(3*x + 1)");
        assert_eq!(run("factor(x^4 - 1)"), "(x - 1)*(x + 1)*(x^2 + 1)");
        assert_eq!(run("factor(x^2 + 1)"), "x^2 + 1");
        assert_eq!(run("factor(2*x^2 - 2)"), "2*(x - 1)*(x + 1)");
        assert_eq!(run("factor(x^3/2 - x/2)"), "1/2*x*(x - 1)*(x + 1)");
        assert_eq!(
            simplify(
                &[poly(), crate::rules::elementary()],
                "factor(exp(t)^2 - 1)"
            ),
            "(exp(t) - 1)*(exp(t) + 1)",
            "any generator will do"
        );
    }

    #[test]
    fn factor_multivariate_pulls_out_content() {
        assert_eq!(run("factor(2*x*y + 4*x*z)"), "2*x*(y + 2*z)");
        assert_eq!(run("factor(x*y + z)"), "x*y + z");
    }

    #[test]
    fn factor_multivariate_into_irreducibles() {
        assert_eq!(run("factor(x^2 - y^2)"), "(x + y)*(x - y)");
        assert_eq!(run("factor(x^2 + 2*x*y + y^2)"), "(x + y)^2");
        assert_eq!(run("factor(x^2 + y^2)"), "x^2 + y^2");
        for src in [
            "x^3 - y^3",
            "x^4 - y^4",
            "x^2*y + x*y^2 - x - y",
            "6*x^2*y - 3*x*y^2 + 4*x*z - 2*y*z",
            "(x + y + z)*(x - 2*y + 3)^2*(x*y*z - 1)",
            "a^2*b^2 - a^2 - b^2 + 1",
            "x^3*z + x^2*y*z - x*z^2 - y*z^2",
        ] {
            let expanded = run(&format!("expand({src})"));
            let factored = run(&format!("factor({expanded})"));
            assert!(
                factored.contains(")*(") || factored.contains(")^"),
                "{src}: {factored}"
            );
            for (a, b, c) in [(0.3, -1.1, 0.7), (2.2, 0.4, -1.9), (-0.8, 1.5, 2.6)] {
                let at = [("x", a), ("y", b), ("z", c), ("a", b), ("b", c)];
                let (want, got) = (
                    eval(&[poly()], &expanded, &at),
                    eval(&[poly()], &factored, &at),
                );
                assert!(
                    (want - got).abs() < 1e-9 * (1.0 + want.abs()),
                    "{src} = {factored}: {want} vs {got}"
                );
            }
        }
        // Irreducible inputs stay as they are.
        assert_eq!(run("factor(x^2 + y^2 + 1)"), "x^2 + y^2 + 1");
        assert!(!run("factor(x^3 + y^2*x + y^5)").contains(")*("));
    }

    #[test]
    fn factoring_preserves_value() {
        for src in [
            "x^6 - 1",
            "x^5 - 3*x^4 + x - 3",
            "12*x^3 - 8*x^2 - 3*x + 2",
            "x^8 + x^4 + 1",
        ] {
            let factored = run(&format!("factor({src})"));
            for at in [-1.7, 0.3, 2.2] {
                let want = eval(&[poly()], src, &[("x", at)]);
                let got = eval(&[poly()], &factored, &[("x", at)]);
                assert!(
                    (want - got).abs() < 1e-9 * (1.0 + want.abs()),
                    "{src} = {factored}? at {at}: {want} vs {got}"
                );
            }
            assert!(factored.contains('('), "{src} should split: {factored}");
        }
    }

    #[test]
    fn degree_and_coefficients() {
        assert_eq!(run("degree(3*x^4 + x, x)"), "4");
        assert_eq!(run("degree((x + 1)^3 * y, x)"), "3");
        assert_eq!(run("degree(7, x)"), "0");
        assert_eq!(run("coeff((x + y)^3, x, 2)"), "3*y");
        assert_eq!(run("coeff(x^2 + 1, x, 5)"), "0");
        // x hidden inside a generator: no polynomial degree.
        assert!(!reduce_with(&[poly()], "degree(f(x) + x, x)", &[]).1);
    }

    #[test]
    fn sparse_coefficients_do_not_materialize_missing_degrees() {
        assert_eq!(run("coeff(x^1000, x, 1000)"), "1");
        assert_eq!(run("coeff(3*y*x^1000 + x + 7, x, 1000)"), "3*y");
        assert_eq!(run("coeff(x^1000000000 + x, x, 999999999)"), "0");
        assert_eq!(run("coeff(x^1000000000 + x, x, 1)"), "1");
        assert_eq!(run("coeff(x^1000*(x + 2), x, 1001)"), "1");
        assert!(!reduce_with(&[poly()], "coeff(x^1000 + f(x), x, 1000)", &[]).1);
        assert!(!reduce_with(&[poly()], "coeff(x^1000 + 1/x, x, 1000)", &[]).1);
    }

    #[test]
    fn division_and_gcd() {
        assert_eq!(run("quo(x^3 - 1, x - 1, x)"), "x^2 + x + 1");
        assert_eq!(run("rem(x^3 - 1, x - 1, x)"), "0");
        assert_eq!(run("rem(x^2 + 1, x - 1, x)"), "2");
        assert_eq!(run("pgcd(x^2 - 1, x^2 - 2*x + 1, x)"), "x - 1");
        assert_eq!(run("pgcd(x^2 + 1, x + 1, x)"), "1");
        assert!(
            !reduce_with(&[poly()], "quo(x, 0, x)", &[]).1,
            "division by zero is not reduced"
        );
    }

    #[test]
    fn groebner_bases() {
        assert_eq!(
            run("groebner(list(x + y - 3, x - y - 1), list(x, y))"),
            "list(y - 1, x - 2)"
        );
        assert_eq!(
            run("groebner(list(x^2 + y^2 = 1, x = y), list(x, y))"),
            "list(y^2 - 1/2, x - y)"
        );
        assert_eq!(run("groebner(list(x, x + 1), list(x))"), "list(1)");
        assert_eq!(
            run("groebner(list(x^3 - 2*x*y, x^2*y - 2*y^2 + x), list(x, y), grlex)"),
            "list(y^2 - 1/2*x, x*y, x^2)"
        );
        // Zero-dimensional ideals in lex go through the graded reverse-lex
        // basis and FGLM; the result is the same reduced basis. The cyclic-3
        // system (elementary symmetric functions 0, 0, 1) is the triangular
        // system z^3 = 1, y^2 + y z + z^2 = 0, x = -y - z.
        assert_eq!(
            run("groebner(list(x + y + z, x*y + y*z + z*x, x*y*z - 1), list(x, y, z))"),
            "list(z^3 - 1, y^2 + y*z + z^2, x + y + z)"
        );
        // A positive-dimensional ideal falls back to Buchberger in lex.
        assert_eq!(run("groebner(list(x*y - 1), list(x, y))"), "list(x*y - 1)");
        // A parameter that is not among the variables is refused.
        assert!(!reduce_with(&[poly()], "groebner(list(a*x + 1), list(x))", &[]).1);
    }

    #[test]
    fn rational_functions() {
        assert_eq!(run("together(1/x + 1/y)"), "(x + y)/(x*y)");
        assert_eq!(run("together(1/(x + 1) + 1/(x - 1))"), "2*x/(x^2 - 1)");
        assert_eq!(run("cancel((x^2 - 1)/(x - 1))"), "x + 1");
        assert_eq!(run("cancel((x^2 + 2*x + 1)/(x^2 - 1))"), "(x + 1)/(x - 1)");
        assert_eq!(run("cancel(x/x^3)"), "1/x^2");
        assert_eq!(run("cancel((x^2 - y^2)/(x - y))"), "x + y");
        assert_eq!(run("pgcd(x^2*y - y^3, x^2 - 2*x*y + y^2, x)"), "x - y");
        assert_eq!(run("apart(1/(x^2 - 1), x)"), "1/2/(x - 1) - 1/2/(x + 1)");
        assert_eq!(
            run("apart((x^3 + 1)/(x^2 + 1), x)"),
            "x + (1 - x)/(x^2 + 1)"
        );
        let sym_param = run("apart((a*x + b)/(x^2 - 1), x)");
        assert!(
            sym_param.contains("x - 1") && sym_param.contains("x + 1"),
            "{sym_param}"
        );
        let diff_sq = run("apart(1/(x^2 - a^2), x)");
        // The sum is printed in the engine's canonical order, so the pole
        // may read `x + a` or `a + x`; the numeric check below is the real one.
        assert!(
            diff_sq.contains("x - a") || diff_sq.contains("-a + x"),
            "{diff_sq}"
        );
        for (xv, av, bv) in [(2.3, 0.7, -1.1), (-1.4, 1.9, 0.5)] {
            let at = [("x", xv), ("a", av), ("b", bv)];
            let w1 = eval(&[poly()], "(a*x + b)/(x^2 - 1)", &at);
            let g1 = eval(&[poly()], &sym_param, &at);
            assert!((w1 - g1).abs() < 1e-10, "{sym_param}: {w1} vs {g1}");
            let w2 = eval(&[poly()], "1/(x^2 - a^2)", &at);
            let g2 = eval(&[poly()], &diff_sq, &at);
            assert!((w2 - g2).abs() < 1e-10, "{diff_sq}: {w2} vs {g2}");
        }
    }

    #[test]
    fn regression_poly_issues() {
        // #381: exact float coefficients factor cleanly, non-exact floats emit a domain diagnostic.
        assert_eq!(run("factor(x^2 - 2.0*x + 1.0)"), "(x - 1)^2");
        assert_eq!(run("factor(2.0*x^2 - 2.0)"), "2*(x - 1)*(x + 1)");
        let ((non_exact_out, non_exact_reduced), non_exact_diags) =
            diag::capture_all(|| reduce_with(&[poly()], "factor(0.1*x^2 - 0.1)", &[]));
        assert!(!non_exact_reduced, "{non_exact_out}");
        assert!(non_exact_out.starts_with("factor("));
        assert!(
            non_exact_diags
                .iter()
                .any(|d| d.kind == DiagKind::Domain && d.op == "factor")
        );

        // #284: factor() factors both numerator and denominator of rational expressions.
        assert_eq!(
            run("factor((x^2 - 1)/(x^2 - 4))"),
            "(x - 1)*(x + 1)/((x - 2)*(x + 2))"
        );
        assert_eq!(run("factor((x^2 - 1)/(x - 1))"), "x + 1");

        // #285: quo/rem accept polynomials with symbolic coefficients.
        assert_eq!(run("quo(x^2 + a*x + 1, x + 1, x)"), "a + x - 1");
        assert_eq!(run("rem(x^2 + a*x + 1, x + 1, x)"), "2 - a");

        // #293: degree(0, x) is undefined (unevaluated with Domain diagnostic), distinct from degree(5, x) = 0.
        assert_eq!(run("degree(5, x)"), "0");
        let (_, deg0_reduced) = reduce_with(&[poly()], "degree(0, x)", &[]);
        assert!(!deg0_reduced);
        let (_, deg_xx_reduced) = reduce_with(&[poly()], "degree(x - x, x)", &[]);
        assert!(!deg_xx_reduced);

        // #332: Collapse keeps integer-coefficient denominators instead of 1/(1/3*x^3 + 1/3).
        assert_eq!(run("(2 - x)/(x^2 - x + 1) + 1/(x + 1)"), "3/(x^3 + 1)");
        assert_eq!(run("1/(1/3*x^3 + 1/3) - 3/(x^3 + 1)"), "0");

        // #333: expand() does not split a numerator over its denominator.
        assert_eq!(run("expand((x + 1)^2/(x + 1))"), "x + 1");
        assert_eq!(run("expand((x + 1)^(-2)*(x + 1)^2)"), "1");
        assert_eq!(run("expand((x + y)/(x + y))"), "1");
        assert_eq!(run("expand((x + 1)^2/(x + 2))"), "(x^2 + 2*x + 1)/(x + 2)");

        // #336: collect() does not split a quotient into uncancelled sums of quotients.
        assert_eq!(run("collect((x^2 + 1)/x, x)"), "(x^2 + 1)/x");
        assert_eq!(run("collect((x^2 + 1)/x^2, x)"), "(x^2 + 1)/x^2");
        assert_eq!(run("collect((x^2 + x)/x, x)"), "x + 1");
    }
}
