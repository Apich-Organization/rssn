//! Calculus: the operators of continuous analysis and their reduction
//! kernels.
//!
//! `diff(f, x)` is an *identity transformation request*: a heavy node equal
//! to the derivative of `f`. Kernels compete to reduce it — structurally
//! when every operator in `f` has known partial derivatives, numerically by
//! finite differences when a numeric answer is wanted and the structural
//! route is blocked.
//!
//! | operator | value |
//! |---|---|
//! | `diff(f, x)`, `diffn(f, x, n)` | the derivative, and the `n`-th derivative for a literal `n` |
//! | `integral(f, x)` | an antiderivative (table, substitution, parts, the Risch–Bronstein tower in `risch`, Risch–Norman) |
//! | `defint(f, x, a, b)`, `real_integral(f, x)` | the definite integral (closed form, residues or quadrature) and the real antiderivative with `ln\|u\|` |
//! | `limit(f, x, a)`, `limit(f, x, a, plus\|minus)` | the limit by continuity, l'Hôpital, Gruntz growth comparison and the numeric probe |
//! | `taylor(f, x, a, n)`, `laurent(f, x, a, n)`, `fourier_series(f, x, L, n)` | expansions about `a` (also `asymptotic(f, x, n)`, the expansion in `1/x`) |
//! | `sum(f, k, a, b)`, `product(f, k, a, b)`, `converges(f, k)` | finite and closed-form sums and products, and convergence tests |
//! | `sum(t)`, `sum(t, axis)` | the sum of every element of a tensor, and the sum along one axis (see `tensor`) |
//! | `antidifference(t, k)`, `indefinite_sum(f, k)`, `indefinite_product(f, k)` | Gosper's indefinite sum and the indefinite product |
//! | `zeilberger(F, k, n)` | `list(list(p_0, …, p_J), G/F)` with `Σ_j p_j(n) F(n+j, k) = G(n, k+1) - G(n, k)`. Summing gives a homogeneous recurrence when the boundary terms cancel. |
//! | `definite_sum(F, k, n)` | seeks a closed form of `Σ_{k=-oo}^{oo} F(n, k)` and checks it against direct sums on known finite support |

pub(crate) mod abelian;
mod algebraic;
mod algebraic_field;
pub(crate) use algebraic_field::hermite_fraction;
mod algebraic_hermite;
mod algebraic_logpart;
mod algebraic_quadratic;
mod algebraic_term;
mod diff;
mod evaluate_at;
mod general_measure;
mod gosper;
pub mod indefinite;
mod integrate;
mod integration_result;
mod interchange;
mod joint_measure;
mod limits;
mod measure_interchange;
mod multiseries;
mod poly_eval;
mod powerseries;
mod rectangle_interchange;
mod recurrence;
mod risch;
pub(crate) use powerseries::laurent_expansion;
mod gruntz;
mod series;
mod series_interchange;
mod special_registry;
mod tensor;
#[cfg(test)]
mod tests;
mod trager;
mod zeilberger;

use crate::graph::Arity;
use crate::graph::Cx;
use crate::graph::DimRule;
use crate::graph::Facts;
use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::OnReals;
use crate::graph::OpDescriptor;
use crate::graph::OpFlags;
use crate::graph::Pat;
use crate::graph::RuleError;
use crate::graph::RuleSet;
use crate::graph::Tier;
use crate::graph::VarNames;
use crate::graph::VaryingArguments;
use crate::graph::dim::DimCtx;
use crate::graph::dim::DimError;
use crate::graph::dim::DimTerm;
use crate::graph::rule::Installer;
use crate::kernel::infer::term;
use crate::kernel::signature::Signature;
use crate::kernel::signature::TypeExpr;

use super::elementary::elementary;
use super::poly::poly;

pub use diff::Partials;
pub(crate) use general_measure::check as check_measure_integral;
pub(crate) use general_measure::explain as explain_measure_integral;
pub use gosper::certify_gosper;
pub use gosper::exact_degree_bound;
pub use gosper::gosper_certify_ratio;
pub use gosper::normalize_gosper_triple;
pub use integrate::IntegralTable;
pub use integrate::NormalizedSpecialTable;
pub use integrate::TableFn;
pub use integration_result::IntegrationCertificate;
pub use integration_result::IntegrationDecision;
pub use integration_result::IntegrationMethod;
pub use integration_result::IntegrationObstructionScope;
pub use integration_result::IntegrationUnknown;
pub use integration_result::analyze_elementary_integral;
pub use integration_result::analyze_integral;
pub use zeilberger::BiPoly;
pub use zeilberger::certify_zeilberger;
pub use zeilberger::zeilberger_certify_ratios;

/// The algorithm that produced a verified summation certificate.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum SummationMethod {
    /// Gosper's hypergeometric antidifference algorithm.
    Gosper,
    /// Zeilberger's creative telescoping algorithm.
    Zeilberger,
}

/// The mathematical reason a hypergeometric term is proven non-summable
/// in the class of hypergeometric terms over `Q(k)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum SummationObstructionReason {
    /// The exact Gosper degree bound on `x(k)` is strictly negative while `c(k) != 0`.
    NegativeDegreeBound,
    /// The Gosper linear system `A x = c` up to the exact degree bound is
    /// inconsistent, witnessed by a dual vector `v` with `A^T v = 0` and
    /// `c . v != 0`.
    InconsistentGosperSystem,
}

/// A graph-independent, independently verifiable certificate for symbolic
/// hypergeometric summation (Gosper antidifference, Gosper non-summability
/// obstruction, or Zeilberger creative telescoping).
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum SummationCertificate {
    /// Verified Gosper antidifference identity:
    /// `a(k) * x(k + 1) - b(k - 1) * x(k) == c(k)`
    /// for normalized `(a, b, c)` with `gcd(a(k), b(k + h)) = 1` (`h >= 0`).
    GosperIdentity {
        /// Normalized numerator polynomial `a(k)` in `Q[k]`.
        a: crate::rules::poly::univariate::QPoly,
        /// Normalized denominator polynomial `b(k)` in `Q[k]`.
        b: crate::rules::poly::univariate::QPoly,
        /// Normalized cofactor polynomial `c(k)` in `Q[k]`.
        c: crate::rules::poly::univariate::QPoly,
        /// Polynomial solution `x(k)` in `Q[k]`.
        x: crate::rules::poly::univariate::QPoly,
    },
    /// Verified Gosper non-summability obstruction for normalized `(a, b, c)`
    /// with `gcd(a(k), b(k + h)) = 1` for all integers `h >= 0`.
    GosperObstruction {
        /// Normalized numerator polynomial `a(k)` in `Q[k]`.
        a: crate::rules::poly::univariate::QPoly,
        /// Normalized denominator polynomial `b(k)` in `Q[k]`.
        b: crate::rules::poly::univariate::QPoly,
        /// Normalized cofactor polynomial `c(k)` in `Q[k]`.
        c: crate::rules::poly::univariate::QPoly,
        /// Exact upper bound on `deg(x)` if a polynomial solution existed,
        /// or `None` when the degree bound is strictly negative.
        degree_bound: Option<usize>,
        /// Dual vector `v` witnessing inconsistency of `A x = rhs` when
        /// `degree_bound` is `Some(d)`: `A^T v = 0` and `rhs . v != 0`.
        dual_vector: Vec<num_rational::BigRational>,
        /// Classification of the obstruction.
        reason: SummationObstructionReason,
    },
    /// Verified Zeilberger creative telescoping identity:
    /// `sum_{j=0}^J c_j(n) F(n + j, k) = Delta_k(R(n, k) F(n, k))`.
    ZeilbergerTelescoping {
        /// Numerator `A(n, k)` of `F(n, k + 1) / F(n, k)`.
        k_ratio_num: BiPoly,
        /// Denominator `B(n, k)` of `F(n, k + 1) / F(n, k)`.
        k_ratio_den: BiPoly,
        /// Shift ratios `(N_j(n, k), D_j(n, k))` for `F(n + j, k) / F(n, k)`,
        /// `j = 0, ..., J` (with `j = 0` being `(1, 1)`).
        n_ratios: Vec<(BiPoly, BiPoly)>,
        /// Recurrence coefficients `c_0(n), ..., c_J(n)` in `Q[n]`.
        recurrence: Vec<crate::rules::poly::univariate::QPoly>,
        /// Numerator `R_num(n, k)` of the rational certificate `R(n, k)`.
        certificate_num: BiPoly,
        /// Denominator `R_den(n, k)` of the rational certificate `R(n, k)`.
        certificate_den: BiPoly,
    },
}

impl SummationCertificate {
    /// Returns the summation algorithm that produced this certificate.
    #[must_use]
    pub const fn method(&self) -> SummationMethod {
        match self {
            | Self::GosperIdentity { .. } | Self::GosperObstruction { .. } => {
                SummationMethod::Gosper
            },
            | Self::ZeilbergerTelescoping { .. } => SummationMethod::Zeilberger,
        }
    }

    /// Independently verifies this summation certificate using exact rational
    /// and polynomial arithmetic, with zero `Graph` dependency.
    ///
    /// # Errors
    /// Returns a descriptive error string if the certificate fails verification.
    pub fn verify(&self) -> Result<(), String> {
        match self {
            | Self::GosperIdentity { a, b, c, x } => gosper::verify_gosper_identity(a, b, c, x),
            | Self::GosperObstruction {
                a,
                b,
                c,
                degree_bound,
                dual_vector,
                reason,
            } => gosper::verify_gosper_obstruction(a, b, c, *degree_bound, dual_vector, *reason),
            | Self::ZeilbergerTelescoping {
                k_ratio_num,
                k_ratio_den,
                n_ratios,
                recurrence,
                certificate_num,
                certificate_den,
            } => {
                zeilberger::verify_zeilberger_telescoping(
                    k_ratio_num,
                    k_ratio_den,
                    n_ratios,
                    recurrence,
                    certificate_num,
                    certificate_den,
                )
            },
        }
    }
}
pub(crate) use interchange::explain_composed_interchange;
pub(crate) use interchange::explain_integral_interchange;
pub(crate) use joint_measure::check as check_disintegrated_integral;
pub(crate) use joint_measure::explain as explain_disintegrated_integral;
pub(crate) use measure_interchange::explain_convergence;
pub(crate) use measure_interchange::explain_product_interchange;
pub(crate) use rectangle_interchange::explain_rectangular_interchange;
pub(crate) use series_interchange::explain_geometric_series_interchange;
pub(crate) use series_interchange::explain_series_interchange;

/// Operator attribute: the limits of a one-argument function as its
/// argument tends to `+∞` and `-∞`, as nullary patterns. The limit kernel
/// consults it for functions it has no built-in knowledge of.
#[derive(Clone, Debug)]
pub struct AtInfinity {
    /// Limit at `+∞`.
    pub plus: Option<Pat>,
    /// Limit at `-∞`.
    pub minus: Option<Pat>,
}

/// Teaches the limit kernel the values of `name` at `±∞` (`None` where
/// there is no finite limit or it is not known).
///
/// # Errors
/// Fails when the operator is unknown or a value does not parse.
pub(crate) fn at_infinity(
    i: &mut Installer<'_>,
    name: &str,
    plus: Option<&str>,
    minus: Option<&str>,
) -> Result<(), RuleError> {
    let op = i.graph().ops().lookup(name).ok_or_else(|| {
        RuleError::Invalid {
            rule: format!("limits of {name}"),
            reason: "unknown operator",
        }
    })?;
    let mut parse = |text: Option<&str>| -> Result<Option<Pat>, RuleError> {
        text.map(|t| {
            Pat::parse(t, i.graph(), &mut VarNames::default()).map_err(|error| {
                RuleError::Parse {
                    rule: format!("limits of {name}: {t}"),
                    error,
                }
            })
        })
        .transpose()
    };
    let plus = parse(plus)?;
    let minus = parse(minus)?;
    i.graph().ops_mut().set_attr(op, AtInfinity { plus, minus });
    Ok(())
}

/// Teaches the integrator an antiderivative rule.
pub(crate) fn integral_rule(
    i: &mut Installer<'_>,
    rule: TableFn,
) {
    if let Some(op) = i.graph().ops().lookup("integral") {
        let mut table = i
            .graph()
            .ops()
            .attr::<IntegralTable>(op)
            .cloned()
            .unwrap_or_default();
        table.0.push(rule);
        i.graph().ops_mut().set_attr(op, table);
    }
}

/// The calculus rule set.
#[must_use]
pub fn calculus() -> RuleSet {
    RuleSet::new("calculus", install)
        .needs(elementary())
        .needs(poly())
}

/// Computes a claimed limit using the registered calculus reducer.
pub(super) fn limit_for_claim(
    cx: &mut Cx<'_>,
    f: NodeId,
    x: NodeId,
    a: NodeId,
    direction: Option<NodeId>,
) -> Option<NodeId> {
    let ops = cx.graph.ops();
    let limit = *ops.attr::<limits::SymbolicLimit>(ops.lookup("limit")?)?;
    let side = limits::side(cx.graph, direction)?;
    limits::limit_at(cx, limit.functions, limit.infinity, f, x, a, side)
}

/// Normalizes bare `inf` symbols in a limit, integration, or series bound to
/// `oo`, unless the bound variable itself is named `inf`.
pub(super) fn normalize_inf_bound(
    graph: &mut Graph,
    bound: NodeId,
    var: Option<NodeId>,
    infinity: crate::graph::OpId,
) -> NodeId {
    let Some(inf_sym) = graph.interner().find_symbol("inf") else {
        return bound;
    };
    if var.and_then(|v| graph.symbol_of(v)) == Some(inf_sym) {
        return bound;
    }
    let inf_node = graph.symbol_node(inf_sym);
    let oo_node = graph.node(infinity, &[]);
    graph.replace_subterm(bound, inf_node, oo_node)
}

/// Returns `true` if `integrand` has a non-integrable interior singularity on `(lo, hi)`.
pub(super) fn has_interior_singularity(
    graph: &Graph,
    integrand: NodeId,
    symbol: crate::graph::SymbolId,
    lo: f64,
    hi: f64,
) -> bool {
    integrate::has_interior_singularity(graph, integrand, symbol, lo, hi).is_some()
}

/// Attaches the partial derivatives of operator `name`, one pattern per
/// argument, written over the variables `?a`, `?b`, `?c`, `?d`.
///
/// Other rule sets call this to teach differentiation about their own
/// operators.
///
/// # Errors
/// Fails when the operator is unknown or a pattern does not parse.
pub(crate) fn partials(
    i: &mut Installer<'_>,
    name: &str,
    texts: &[&str],
) -> Result<(), RuleError> {
    let invalid = |reason: &'static str| {
        RuleError::Invalid {
            rule: format!("d/{name}"),
            reason,
        }
    };
    let op = i
        .graph()
        .ops()
        .lookup(name)
        .ok_or_else(|| invalid("unknown operator"))?;
    let mut patterns = Vec::with_capacity(texts.len());
    for text in texts {
        if text.is_empty() {
            patterns.push(None);
            continue;
        }
        let mut vars = VarNames::default();
        for v in ["a", "b", "c", "d"] {
            vars.index(v);
        }
        let pat = Pat::parse(text, i.graph(), &mut vars).map_err(|error| {
            RuleError::Parse {
                rule: format!("d/{name}: {text}"),
                error,
            }
        })?;
        if vars.len() > 4 {
            return Err(invalid("partial derivatives may only use ?a, ?b, ?c, ?d"));
        }
        patterns.push(Some(pat));
    }
    i.graph().ops_mut().set_attr(op, Partials(patterns));
    Ok(())
}

/// The recurrence produced by `zeilberger` has dimensionless coefficients and
/// certificate; its arguments (the summand) are deliberately unconstrained.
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

// A compatible host registration may already implement an operator.
// Only a fresh built-in gets authority to instantiate an analytic theorem.
fn install_calculus_role(
    i: &mut Installer<'_>,
    role: crate::graph::CalculusRole,
    descriptor: OpDescriptor,
) -> Result<crate::graph::OpId, RuleError> {
    let fresh = i.graph().ops().lookup_exact(&descriptor).is_none();
    let op = i.op(descriptor)?;
    if fresh {
        i.graph().ops_mut().set_attr(op, role);
    }
    Ok(op)
}

fn install(i: &mut Installer<'_>) -> Result<(), RuleError> {
    evaluate_at::install(i)?;
    poly_eval::install(i)?;
    let diff_op = install_calculus_role(
        i,
        crate::graph::CalculusRole::Derivative,
        OpDescriptor::new("diff", Arity::Fixed(2))
            .flags(OpFlags::HEAVY.with(OpFlags::OPAQUE_ON_APPLY))
            .cost(100)
            .doc("`diff(f, x)`: symbolic derivative of `f` with respect to `x`."),
    )?;

    partials(i, "pow", &["?b * ?a^(?b - 1)", "?a^?b * ln(?a)"])?;
    partials(i, "exp", &["exp(?a)"])?;
    partials(i, "ln", &["1/?a"])?;
    partials(i, "sin", &["cos(?a)"])?;
    partials(i, "cos", &["-sin(?a)"])?;
    partials(i, "tan", &["1 + tan(?a)^2"])?;
    partials(i, "asin", &["(1 - ?a^2)^(-1/2)"])?;
    partials(i, "acos", &["-(1 - ?a^2)^(-1/2)"])?;
    partials(i, "atan", &["1/(1 + ?a^2)"])?;
    partials(i, "sinh", &["cosh(?a)"])?;
    partials(i, "cosh", &["sinh(?a)"])?;
    partials(i, "tanh", &["1 - tanh(?a)^2"])?;
    partials(i, "sqrt", &["1/(2*sqrt(?a))"])?;
    partials(i, "abs", &["?a/abs(?a)"])?;
    partials(i, "cot", &["-(1 + cot(?a)^2)"])?;
    partials(i, "sec", &["sec(?a) * tan(?a)"])?;
    partials(i, "csc", &["-csc(?a) * cot(?a)"])?;
    partials(i, "acot", &["-1/(1 + ?a^2)"])?;
    partials(i, "asec", &["1/(?a^2 * (1 - ?a^(-2))^(1/2))"])?;
    partials(i, "acsc", &["-1/(?a^2 * (1 - ?a^(-2))^(1/2))"])?;
    partials(i, "coth", &["1 - coth(?a)^2"])?;
    partials(i, "sech", &["-sech(?a) * tanh(?a)"])?;
    partials(i, "csch", &["-csch(?a) * coth(?a)"])?;
    partials(i, "asinh", &["(?a^2 + 1)^(-1/2)"])?;
    partials(i, "acosh", &["(?a^2 - 1)^(-1/2)"])?;
    partials(i, "atanh", &["1/(1 - ?a^2)"])?;
    partials(i, "acoth", &["1/(1 - ?a^2)"])?;
    partials(i, "asech", &["-1/(?a * (1 - ?a^2)^(1/2))"])?;
    partials(i, "acsch", &["-1/(?a^2 * (1 + ?a^(-2))^(1/2))"])?;
    partials(i, "atan2", &["?b/(?a^2 + ?b^2)", "-?a/(?a^2 + ?b^2)"])?;
    partials(i, "log", &["-ln(?b)/(?a * ln(?a)^2)", "1/(?b * ln(?a))"])?;

    i.kernel(
        "calculus/diff",
        Tier::Reduce,
        diff::Differentiate { diff: diff_op },
    );
    // diffn(f, x, n): the n-th derivative for a literal n.
    let diffn = i.op(OpDescriptor::new("diffn", Arity::Fixed(3))
        .flags(OpFlags::HEAVY)
        .cost(100)
        .doc("`diffn(f, x, n)`: `n`-th order symbolic derivative of `f` with respect to `x` for non-negative integer `n`."))?;
    i.kernel(
        "calculus/diffn",
        Tier::Reduce,
        diff::Repeated { diffn, diff: diff_op },
    );
    i.kernel(
        "calculus/diff-numeric",
        Tier::Reduce,
        diff::FiniteDifference { diff: diff_op },
    );

    // Integration. `integral(f, x)` is an antiderivative (x stays free);
    // `defint(f, x, a, b)` binds x inside f.
    let integral = i.op(OpDescriptor::new("integral", Arity::Fixed(2))
        .flags(OpFlags::HEAVY)
        .cost(100)
        .doc("`integral(f, x)`: symbolic indefinite integral (antiderivative) of `f` with respect to `x`."))?;
    let defint = install_calculus_role(i, crate::graph::CalculusRole::Integral, OpDescriptor::new("defint", Arity::Fixed(4))
        .flags(OpFlags::HEAVY)
        .cost(100)
        .binder(1, 0b1)
        .doc("`defint(f, x, a, b)`: definite integral of `f` with respect to bound variable `x` from `a` to `b`."))?;
    i.kernel(
        "calculus/diff-under-fixed-integral",
        Tier::Reduce,
        interchange::DifferentiateIntegral {
            derivative: diff_op,
            integral: defint,
        },
    );
    i.certified_kernel(
        Tier::Reduce,
        vec![diff_op],
        interchange::SchwarzSymmetry { derivative: diff_op },
    );
    let infinity = install_calculus_role(
        i,
        crate::graph::CalculusRole::Infinity,
        OpDescriptor::new("oo", Arity::Fixed(0))
            .eval(|_| f64::INFINITY)
            .doc("`oo`: positive real infinity (`+infinity`)."),
    )?;
    i.graph()
        .ops_mut()
        .set_attr(infinity, OnReals(Facts::POSITIVE));
    let interval_integral =
        |dim| Signature::new(vec![term(), TypeExpr::Symbol, term(), term()], term()).with_dim(dim);
    let lebesgue = i.op(OpDescriptor::new("lebesgue_integral", Arity::Fixed(4))
        .flags(OpFlags::HEAVY)
        .cost(100)
        .binder(1, 0b1)
        .signature(interval_integral(DimRule::Integral { f: 0, x: 1 }))
        .doc("Extended-real Lebesgue integral over a possibly unbounded closed interval."))?;
    let counting = i.op(OpDescriptor::new("counting_integral", Arity::Fixed(4))
        .flags(OpFlags::HEAVY)
        .cost(100)
        .binder(1, 0b1)
        .signature(interval_integral(DimRule::SumOver { f: 0, index: 1 }))
        .doc("Extended-real integral with counting measure on the integers in an interval."))?;
    i.dim(counting, DimRule::SumOver { f: 0, index: 1 });
    general_measure::install(i, infinity)?;
    let measures = measure_interchange::MeasureIntegrals {
        lebesgue,
        counting,
        infinity,
    };
    i.kernel("calculus/product-measure", Tier::Reduce, measures);
    i.kernel(
        "calculus/measure-constant",
        Tier::Reduce,
        measure_interchange::MeasureConstants(measures),
    );
    let lookup = |i: &mut Installer<'_>, name: &'static str| {
        i.graph().ops().lookup(name).ok_or_else(|| {
            RuleError::Invalid {
                rule: format!("calculus needs `{name}`"),
                reason: "operator of the elementary rule set is missing",
            }
        })
    };
    let functions = integrate::Functions {
        diff: diff_op,
        exp: lookup(i, "exp")?,
        ln: lookup(i, "ln")?,
        sin: lookup(i, "sin")?,
        cos: lookup(i, "cos")?,
        tan: lookup(i, "tan")?,
        asin: lookup(i, "asin")?,
        acos: lookup(i, "acos")?,
        atan: lookup(i, "atan")?,
        sinh: lookup(i, "sinh")?,
        cosh: lookup(i, "cosh")?,
        tanh: lookup(i, "tanh")?,
        sqrt: lookup(i, "sqrt")?,
    };
    i.graph().ops_mut().set_attr(integral, functions);
    i.kernel(
        "calculus/integral",
        Tier::Reduce,
        integrate::Antiderivative { integral, functions },
    );
    i.kernel(
        "calculus/defint",
        Tier::Reduce,
        integrate::Definite { defint, functions },
    );
    i.kernel(
        "calculus/integrate-rectangle",
        Tier::Reduce,
        rectangle_interchange::IntegrateRectangle { integral: defint },
    );
    i.kernel(
        "calculus/quadrature",
        Tier::Reduce,
        integrate::Quadrature { defint },
    );
    // limit(f, x, a) and limit(f, x, a, plus|minus); x is bound in f.
    let limit = install_calculus_role(i, crate::graph::CalculusRole::Limit, OpDescriptor::new("limit", Arity::Variadic)
        .flags(OpFlags::HEAVY)
        .cost(100)
        .binder(1, 0b1)
        .doc("`limit(f, x, a, [dir])`: limit of `f` as bound variable `x` approaches `a` (optional direction `plus` or `minus`)."))?;
    let symbolic_limit = limits::SymbolicLimit {
        limit,
        infinity,
        functions,
    };
    i.graph().ops_mut().set_attr(limit, symbolic_limit);
    i.kernel("calculus/limit", Tier::Reduce, symbolic_limit);
    i.certified_kernel(
        Tier::Reduce,
        vec![limit],
        interchange::LimitIntegralInterchange { limit, defint },
    );
    i.kernel(
        "calculus/limit-numeric",
        Tier::Reduce,
        limits::NumericLimit { limit },
    );
    // Series, sums and products. The index of a sum or product is bound.
    let request = |name: &str, arity: u8, doc: &str| {
        OpDescriptor::new(name, Arity::Fixed(arity))
            .flags(OpFlags::HEAVY)
            .cost(100)
            .doc(doc)
    };
    // `sum` also has a tensor overload — `sum(t)` and `sum(t, axis)` — which
    // the manifest cannot express as a second registration (one name, one
    // declaration), so the registration is variadic and the two meanings are
    // told apart by arity. The tensor branch is `tensor::SumTensor`.
    let sum = i.op(OpDescriptor::new("sum", Arity::Variadic)
        .flags(OpFlags::HEAVY)
        .cost(100)
        .binder(1, 0b1)
        .doc("`sum(expr, k, lo, hi)` or `sum(tensor, [axis])`: symbolic/numeric summation over bound index `k` from `lo` to `hi`, or tensor reduction along `axis`."))?;
    i.kernel(
        "calculus/integrate-uniform-series",
        Tier::Reduce,
        series_interchange::IntegrateSeries {
            integral: defint,
            sum,
            infinity,
        },
    );
    let ops = series::SeriesOps {
        functions,
        infinity,
        defint,
        taylor: i.op(request(
            "taylor",
            4,
            "`taylor(f, x, a, n)`: Taylor polynomial of `f` about `x = a` up to degree `n`. The expansion order must be an exact integer in `0..=512`.",
        ))?,
        laurent: i.op(request(
            "laurent",
            4,
            "`laurent(f, x, a, n)`: Laurent/Puiseux series expansion of `f` about `x = a` up to order `n`. The expansion order must be an exact integer in `0..=512`.",
        ))?,
        fourier: i.op(request(
            "fourier_series",
            4,
            "`fourier_series(f, x, L, n)`: trigonometric Fourier series of `f(x)` on `[-L, L]` up to `n` harmonics. The expansion order must be an exact integer in `0..=512`.",
        ))?,
        sum,
        product: i.op(request(
            "product",
            4,
            "`product(expr, k, lo, hi)` multiplies the values of `expr` over a bound index `k` from `lo` through `hi`, inclusive.\n\nSmall literal integer ranges substitute each index value. A factor independent of `k` can be raised to the number of terms.\n\nSymbolic bounds can reduce through factorials or a known finite-product formula. An unsupported request remains unevaluated.",
        )
        .binder(1, 0b1))?,
        converges: i.op(request(
            "converges",
            2,
            "`converges(term, k)`: tests convergence of infinite series `sum_{k} term(k)`.",
        )
        .binder(1, 0b1))?,
    };
    i.kernel(
        "calculus/series",
        Tier::Reduce,
        series::SeriesKernel { ops },
    );
    i.kernel(
        "calculus/tensor-sum",
        Tier::Reduce,
        tensor::SumTensor { sum },
    );
    // antidifference(t, k): T with T(k+1) - T(k) = t(k).
    let antidifference = i.op(request(
        "antidifference",
        2,
        "`antidifference(t, k)`: computes a closed-form antidifference `T(k)` satisfying `T(k+1) - T(k) = t(k)` (Gosper's algorithm).",
    ))?;
    // Sums and differences leave the dimension of the summand unchanged.
    i.dim(antidifference, DimRule::Same(0));
    i.kernel(
        "calculus/antidifference",
        Tier::Reduce,
        Antidifference { op: antidifference },
    );
    // real_integral(f, x): the antiderivative with ln|u|.
    let real_integral = i.op(request(
        "real_integral",
        2,
        "`real_integral(f, x)`: real-valued antiderivative of `f` with respect to `x` using `ln(abs(...))` where appropriate.",
    ))?;
    i.kernel(
        "calculus/real-integral",
        Tier::Reduce,
        RealIntegral { op: real_integral },
    );
    // indefinite_sum(f, k), indefinite_product(f, k).
    let indefinite_sum = i.op(request(
        "indefinite_sum",
        2,
        "`indefinite_sum(f, k)`: symbolic indefinite sum `T(k)` satisfying `T(k+1) - T(k) = f(k)`.",
    ))?;
    let indefinite_product = i.op(request(
        "indefinite_product",
        2,
        "`indefinite_product(f, k)`: symbolic indefinite product `P(k)` satisfying `P(k+1)/P(k) = f(k)`.",
    ))?;
    for op in [
        diff_op,
        diffn,
        integral,
        real_integral,
        ops.taylor,
        ops.laurent,
        ops.fourier,
        antidifference,
        indefinite_sum,
        indefinite_product,
    ] {
        i.graph().ops_mut().set_attr(op, VaryingArguments(&[1]));
    }
    // T(k+1) - T(k) = f(k) fixes dim(T) = dim(f). A product P(k+1)/P(k) = f(k)
    // only has a constant dimension when dim(f) = 1; the layer reports the
    // factor's dimension (`ProductOver` with an unbounded count), which is the
    // value at one step of the recurrence.
    i.dim(indefinite_sum, DimRule::Same(0));
    i.dim(indefinite_product, DimRule::ProductOver { f: 0, index: 1 });
    i.kernel(
        "calculus/indefinite",
        Tier::Reduce,
        indefinite::Indefinite {
            sum: indefinite_sum,
            product: indefinite_product,
        },
    );
    // Zeilberger's creative telescoping and definite hypergeometric sums:
    // the index `k` is bound in the summand, the recurrence variable `n`
    // stays free.
    let zeilberger = i.op(request(
        "zeilberger",
        3,
        "`zeilberger(F, k, n)`: applies Zeilberger's creative telescoping to hypergeometric term `F(n, k)` over bound `k`, returning recurrence and certificate.",
    )
    .binder(1, 0b1))?;
    let definite_sum = i.op(request(
        "definite_sum",
        3,
        "`definite_sum(F, k, n)` seeks a closed form in `n` for the sum of `F(n, k)` over all integer `k`.\n\nThe names `k` and `n` are symbols. Creative telescoping obtains a recurrence and the solver checks its proposed closed form against direct values where the support is known.\n\nFor example, `definite_sum(binomial(n, k), k, n)` returns `2^n`. The request remains unevaluated when the solver cannot establish a closed form.",
    )
    .binder(1, 0b1))?;
    // The recurrence and its certificate are a list of equations, not a
    // scalar. The closed form of a definite sum is a sum of summands, so it
    // keeps the summand's dimension. The recurrence coefficients and the
    // certificate are dimensionless, matching the reduced `list(...)`.
    i.dim(zeilberger, DimRule::Custom(dimensionless_value));
    i.dim(definite_sum, DimRule::SumOver { f: 0, index: 1 });
    i.kernel(
        "calculus/zeilberger",
        Tier::Reduce,
        zeilberger::Zeilberger { op: zeilberger },
    );
    i.kernel(
        "calculus/definite-sum",
        Tier::Reduce,
        zeilberger::DefiniteSum { op: definite_sum },
    );
    i.kernel(
        "calculus/sum-numeric",
        Tier::Reduce,
        series::NumericSum {
            sum: ops.sum,
            product: ops.product,
        },
    );
    i.rewrites(
        Tier::Reduce,
        &[
            // The fundamental theorem, in the direction that removes both
            // requests at once.
            "calculus/ftc: diff(integral(?f, ?x), ?x) => ?f",
            "calculus/defint-empty: defint(?f, ?x, ?a, ?a) => 0",
        ],
    )?;
    algebraic::install(i)?;
    multiseries::install(i)?;
    i.define(&["asymptotic(f, x, n) := laurent(f, x, oo, n)"])?;
    i.op(request(
        "asymptotic",
        3,
        "`asymptotic(f, x, n)`: asymptotic expansion of `f(x)` as `x -> oo` up to order `n`.",
    ))?;
    // `asymptotic` is the `laurent` request at infinity, so it expands `f`
    // and keeps its dimension.
    if let Some(op) = i.graph().ops().lookup("asymptotic") {
        i.dim(op, DimRule::Same(0));
        i.graph().ops_mut().set_attr(op, VaryingArguments(&[1]));
    }
    Ok(())
}

/// A verified antiderivative of `f` with respect to `x`, for other rule
/// sets (differential equations, transforms). `None` if none is found or
/// the calculus rule set is not installed in this graph.
pub fn antiderivative(
    cx: &mut Cx<'_>,
    f: NodeId,
    x: NodeId,
) -> Option<NodeId> {
    let integral = cx.graph.ops().lookup("integral")?;
    let functions = *cx.graph.ops().attr::<integrate::Functions>(integral)?;
    integrate::antiderivative(cx, functions, f, x)
}

/// The derivative of the concrete term `f` with respect to the symbol
/// `x`, unsimplified. Parts that cannot be differentiated stay as `diff`
/// requests.
pub fn derivative(
    graph: &mut Graph,
    f: NodeId,
    x: NodeId,
) -> Option<NodeId> {
    let diff = graph.ops().lookup("diff")?;
    let symbol = graph.symbol_of(x)?;
    Some(diff::Differentiate { diff }.derive(graph, f, symbol, x))
}

/// Kernel for `real_integral(f, x)`: an antiderivative valid on every real
/// interval where `f` is defined, with `ln(u)` written `ln(abs(u))`
/// wherever `u` is not known to be positive (so `∫ dx/x = ln|x|` and
/// `∫ sec x dx` is real on every branch).
struct RealIntegral {
    op: crate::graph::OpId,
}

impl crate::graph::Kernel for RealIntegral {
    fn ops(&self) -> Vec<crate::graph::OpId> {
        vec![self.op]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> crate::graph::Outcome {
        let &[f, x] = cx.graph.children(node) else {
            return crate::graph::Outcome::Pass;
        };
        let Some(primitive) = antiderivative(cx, f, x) else {
            return crate::graph::Outcome::Pass;
        };
        let (Some(ln), Some(abs)) = (cx.graph.ops().lookup("ln"), cx.graph.ops().lookup("abs"))
        else {
            return crate::graph::Outcome::Pass;
        };
        let Some(term) = crate::rules::poly::best(cx.graph, primitive) else {
            return crate::graph::Outcome::Pass;
        };
        if !risch::has_continuous_real_arguments(cx.graph, term, x) {
            return crate::graph::Outcome::Pass;
        }
        let mut logs = Vec::new();
        let mut stack = vec![term];
        while let Some(n) = stack.pop() {
            let op = cx.graph.op(n);
            if op == ln
                && let Some(&u) = cx.graph.children(n).first()
                && !cx.graph.facts(u).has(crate::graph::Facts::POSITIVE)
                && cx.graph.op(u) != abs
            {
                logs.push((n, u));
            }
            stack.extend_from_slice(cx.graph.children(n));
        }
        let mut out = term;
        for (n, u) in logs {
            let a = cx.graph.node(abs, &[u]);
            let replacement = cx.graph.node(ln, &[a]);
            out = cx.graph.replace_subterm(out, n, replacement);
        }
        // Check d/dx = f where both are real, on both signs of x.
        let Some(d) = derivative(cx.graph, out, x) else {
            return crate::graph::Outcome::Pass;
        };
        let minus = cx.graph.int(-1);
        let neg_f = cx.graph.node(crate::graph::op::core::MUL, &[minus, f]);
        let residual = cx.graph.node(crate::graph::op::core::ADD, &[d, neg_f]);
        let residual = cx.simplify(residual);
        let Some(symbol) = cx.graph.symbol_of(x) else {
            return crate::graph::Outcome::Pass;
        };
        let others: Vec<crate::graph::SymbolId> = cx
            .graph
            .free_symbols(cx.graph.find(residual))
            .iter()
            .copied()
            .filter(|&s| s != symbol)
            .collect();
        for point in [-2.3, -0.7, 0.45, 1.9, 3.3] {
            let mut env = crate::graph::Env::numeric(0.0);
            env.bind(symbol, point);
            for (j, &s) in others.iter().enumerate() {
                env.bind(s, 0.6 + 0.2 * f64::from(u32::try_from(j % 5).unwrap_or(0)));
            }
            if let Some(v) = cx.graph.eval(residual, &env)
                && v.is_finite()
                && v.abs() > 1e-7
            {
                return crate::graph::Outcome::Pass;
            }
        }
        crate::graph::Outcome::Equal(out)
    }
}

/// Kernel for `antidifference(t, k)`, by Gosper's algorithm.
struct Antidifference {
    op: crate::graph::OpId,
}

impl crate::graph::Kernel for Antidifference {
    fn ops(&self) -> Vec<crate::graph::OpId> {
        vec![self.op]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> crate::graph::Outcome {
        let &[t, k] = cx.graph.children(node) else {
            return crate::graph::Outcome::Pass;
        };
        gosper::antidifference(cx, t, k, true)
            .map_or(crate::graph::Outcome::Pass, crate::graph::Outcome::Equal)
    }
}
