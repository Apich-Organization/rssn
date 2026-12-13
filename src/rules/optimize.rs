//! Symbolic optimisation: critical points and their classification.
//!
//! | operator | value |
//! |---|---|
//! | `find_extrema(f, list(x, y, ...))` | `list(list(point, kind, value), ...)`: representatives of real stationary points, their kinds — `local_min`, `local_max`, `saddle` or `degenerate` — and `f` there |
//! | `find_constrained_extrema(f, list(g1, ...), list(x, ...))` | `list(list(point, multipliers, kind, value), ...)` for the extrema of `f` subject to `g_i = 0`, by Lagrange multipliers |
//!
//! A point is `list(x0, y0, ...)` in the order of the variables. With one
//! variable the kind comes from the first non-vanishing higher
//! derivative. With several variables the Hessian eigenvalues give the
//! classification. At a degenerate origin a polynomial sign test may
//! decide it. Constrained problems use the bordered Hessian (two variables, one
//! constraint) when it is nondegenerate. Otherwise they use the Hessian of the
//! Lagrangian projected onto the tangent space of the constraints (any
//! number of variables and constraints; `isolated` when the constraints
//! determine the point, `critical` when the projection is degenerate).
//!
//! The module also provides exact linear programming (`linprog`,
//! `linprog_max`, `linprog_eq`), KKT points for inequality constraints
//! (`kkt_points`, `kkt_minimum`), convexity and definiteness checks
//! (`is_convex`, `is_concave`, `hessian_definiteness`), equality
//! constrained quadratic programs (`qp_eq`) and `legendre_transform`; see
//! its table. The module also provides compiled local and global
//! numeric optimisation (`nminimize`, `nmaximize`, `nminimize_global`,
//! `nmaximize_global`).

use std::collections::HashSet;

use crate::graph::Arity;
use crate::graph::Cx;
use crate::graph::Env;
use crate::graph::Graph;
use crate::graph::Kernel;
use crate::graph::NodeId;
use crate::graph::OpDescriptor;
use crate::graph::OpFlags;
use crate::graph::OpId;
use crate::graph::Outcome;
use crate::graph::RuleError;
use crate::graph::RuleSet;
use crate::graph::SymbolId;
use crate::graph::Tier;
use crate::graph::dim::DimCtx;
use crate::graph::dim::DimError;
use crate::graph::dim::DimRule;
use crate::graph::dim::DimTerm;
use crate::graph::op::core;
use crate::graph::rule::Installer;
use crate::rules::complex::build::mul;
use crate::rules::complex::build::sub;
use crate::rules::poly::best;

use super::calculus::derivative;
use super::linalg::linalg;
use super::logic::logic;

/// The dimension of argument `index`, or `Any` when it is missing.
fn dim_arg(
    args: &[DimTerm],
    index: usize,
) -> DimTerm {
    args.get(index).cloned().unwrap_or_else(DimTerm::any)
}

/// Attaches dimension rules to operators registered earlier by this rule set.
fn attach_dim_rules(
    i: &mut Installer<'_>,
    rules: &[(&str, DimRule)],
) {
    for &(name, rule) in rules {
        let op = i.graph().ops().lookup(name);
        if let Some(op) = op {
            i.dim(op, rule);
        }
    }
}

/// `p * x - f`: the Legendre transform scales like `p * x` (which equals
/// `f` along the transform).
#[allow(clippy::unnecessary_wraps, reason = "intentional lint suppression")] // DimRule::Custom signature
fn dim_legendre_transform(
    _ctx: &DimCtx<'_>,
    args: &[DimTerm],
) -> Result<DimTerm, DimError> {
    Ok(dim_arg(args, 1).mul(&dim_arg(args, 2)))
}

/// The optimisation rule set.
#[must_use]
pub fn optimize() -> RuleSet {
    RuleSet::new("optimize", install)
        .needs(linalg())
        .needs(logic())
}

fn install(i: &mut Installer<'_>) -> Result<(), RuleError> {
    let heavy = |name: &str, arity: u8, doc: &str| {
        OpDescriptor::new(name, Arity::Fixed(arity))
            .flags(OpFlags::HEAVY)
            .cost(100)
            .doc(doc)
    };
    let op = i.op(heavy(
        "find_extrema",
        2,
        "`find_extrema(f, vars)`: returns concrete stationary representatives as `list(point, kind, value)` rows. Continuous families are sampled at free coordinates ±1. For a periodic derivative, consecutive integer parameters give representatives. Use `solve` on the gradient or `solve_general` on a periodic derivative for parameterised solutions.",
    ))?;
    i.kernel(
        "optimize/find_extrema",
        Tier::Reduce,
        Extrema {
            op,
            constrained: false,
        },
    );
    let op = i.op(heavy(
        "find_constrained_extrema",
        3,
        "`find_constrained_extrema(f, constraints, vars)`: finds extrema of `f` subject to equality `constraints` over `vars` using Lagrange multipliers.",
    ))?;
    i.kernel(
        "optimize/find_constrained_extrema",
        Tier::Reduce,
        Extrema {
            op,
            constrained: true,
        },
    );
    install_ext(i)?;
    install_numeric(i)?;
    attach_dim_rules(
        i,
        &[
            // A minimum (respectively maximum) is reported together with
            // the point where it is attained; its dimension is the
            // dimension of the objective, argument 0.
            ("find_extrema", DimRule::Same(0)),
            ("find_constrained_extrema", DimRule::Same(0)),
            ("nminimize", DimRule::Same(0)),
            ("nmaximize", DimRule::Same(0)),
            ("nminimize_global", DimRule::Same(0)),
            ("nmaximize_global", DimRule::Same(0)),
            ("kkt_minimum", DimRule::Same(0)),
            // Tables of points, multipliers and values, or labels, are
            // structured results rather than scalar quantities.
            ("linprog", DimRule::Container),
            ("linprog_max", DimRule::Container),
            ("linprog_eq", DimRule::Container),
            ("kkt_points", DimRule::Container),
            ("qp_eq", DimRule::Container),
            // Predicates and classification labels. A predicate that
            // reduces to `true`/`false` is `NonMetric`; a *label* symbol
            // (`positive_definite`, ...) carries no dimension at all, and
            // `NonMetric` would conflict with the label's unknown
            // dimension, so the label result is an explicit `Any`.
            ("is_convex", DimRule::NonMetric),
            ("is_concave", DimRule::NonMetric),
            ("hessian_definiteness", DimRule::Any),
            // `legendre_transform(f, x, p) = p x - f`.
            (
                "legendre_transform",
                DimRule::Custom(dim_legendre_transform),
            ),
        ],
    );
    Ok(())
}

struct Extrema {
    op: OpId,
    constrained: bool,
}

impl Kernel for Extrema {
    fn ops(&self) -> Vec<OpId> {
        vec![self.op]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let args = cx.graph.children(node).to_vec();
        let result = if self.constrained {
            constrained(cx, &args)
        } else {
            unconstrained(cx, &args)
        };
        result.map_or(Outcome::Pass, Outcome::Equal)
    }
}

pub(super) fn list_items(
    graph: &mut Graph,
    node: NodeId,
) -> Option<Vec<NodeId>> {
    let node = best(graph, node)?;
    Some(if graph.op(node) == core::LIST {
        graph.children(node).to_vec()
    } else {
        vec![node]
    })
}

/// Drops multiplicative factors that are provably non-zero everywhere
/// (non-zero constants, `exp(...)`, and `a^b` with positive constant `a`).
fn strip_nonzero_factors(
    cx: &mut Cx<'_>,
    eq: NodeId,
) -> NodeId {
    let eq = best(cx.graph, eq).unwrap_or(eq);
    if cx.graph.op(eq) != core::MUL {
        return eq;
    }
    let exp_op = cx.graph.ops().lookup("exp");
    let is_nonzero = |g: &Graph, f: NodeId| -> bool {
        if let Some(n) = g.number_of(f) {
            return !n.is_zero();
        }
        if exp_op.is_some() && Some(g.op(f)) == exp_op {
            return true;
        }
        if g.op(f) == core::POW
            && let &[base, _] = g.children(f)
            && let Some(n) = g.number_of(base)
        {
            return n.to_f64() > 0.0;
        }
        false
    };
    let kept: Vec<NodeId> = cx
        .graph
        .children(eq)
        .iter()
        .copied()
        .filter(|&f| !is_nonzero(cx.graph, f))
        .collect();
    match kept.as_slice() {
        | [] => cx.graph.int(1),
        | &[single] => single,
        | many => cx.graph.node(core::MUL, many),
    }
}

/// Splits an equation `eq = 0` into `>= 2` factor equations `f_i = 0` when
/// `eq` is a product or has a common variable factor `v` in `unknowns`.
fn split_equation_factors(
    cx: &mut Cx<'_>,
    eq: NodeId,
    unknowns: &[NodeId],
) -> Option<Vec<NodeId>> {
    let eq = strip_nonzero_factors(cx, eq);
    if cx.graph.op(eq) == core::MUL {
        let mut factors = Vec::new();
        for f in cx.graph.children(eq).to_vec() {
            let base = if cx.graph.op(f) == core::POW
                && let &[b, e] = cx.graph.children(f)
                && cx.graph.number_of(e).is_some_and(|n| n.to_f64() > 0.0)
            {
                b
            } else {
                f
            };
            if cx.graph.number_of(base).is_none() && !factors.contains(&base) {
                factors.push(base);
            }
        }
        if factors.len() >= 2 {
            return Some(factors);
        }
    }
    if cx.graph.op(eq) == core::ADD {
        let zero = cx.graph.int(0);
        let minus_one = cx.graph.int(-1);
        for &v in unknowns {
            let at_zero = cx.graph.substitute(eq, v, zero);
            let at_zero = cx.simplify(at_zero);
            if cx.graph.number_of(at_zero).is_some_and(Number::is_zero) {
                let inv_v = cx.graph.node(core::POW, &[v, minus_one]);
                let quot = cx.graph.node(core::MUL, &[eq, inv_v]);
                let quot = cx.simplify(quot);
                if quot != eq && cx.graph.number_of(quot).is_none() {
                    return Some(vec![v, quot]);
                }
            }
        }
    }
    None
}

/// Deduplicates solution tuples numerically (within `1e-7`) or structurally.
fn dedup_solutions(
    cx: &mut Cx<'_>,
    solutions: Vec<Vec<NodeId>>,
) -> Vec<Vec<NodeId>> {
    let mut unique: Vec<(Vec<NodeId>, Option<Vec<f64>>)> = Vec::new();
    for sol in solutions {
        let nums: Option<Vec<f64>> = sol
            .iter()
            .map(|&s| {
                let has_free = !cx.graph.free_symbols(cx.graph.find(s)).is_empty();
                if has_free {
                    None
                } else {
                    number(cx, s)
                }
            })
            .collect();
        let dup = unique.iter().any(|(existing, existing_nums)| {
            if *existing == sol {
                return true;
            }
            if let (Some(a), Some(b)) = (&nums, existing_nums) {
                return a.len() == b.len() && a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-7);
            }
            false
        });
        if !dup {
            unique.push((sol, nums));
        }
    }
    unique.into_iter().map(|(sol, _)| sol).collect()
}

/// Multi-start damped Newton fallback for closed square systems where
/// symbolic `solve` passes.
fn newton_solve_system(
    cx: &mut Cx<'_>,
    equations: &[NodeId],
    unknowns: &[NodeId],
) -> Option<Vec<Vec<NodeId>>> {
    let n = unknowns.len();
    if equations.len() != n || n == 0 || n > 6 {
        return None;
    }
    let unknown_syms: Vec<SymbolId> = unknowns
        .iter()
        .map(|&v| cx.graph.symbol_of(v))
        .collect::<Option<Vec<_>>>()?;
    let allowed: HashSet<SymbolId> = unknown_syms.iter().copied().collect();
    for &eq in equations {
        if cx
            .graph
            .free_symbols(cx.graph.find(eq))
            .iter()
            .any(|s| !allowed.contains(s))
        {
            return None;
        }
    }
    let mut jac = vec![vec![NodeId::NONE; n]; n];
    for (i, &eq) in equations.iter().enumerate() {
        for (j, &v) in unknowns.iter().enumerate() {
            let d = derivative(cx.graph, eq, v)?;
            jac[i][j] = cx.simplify(d);
        }
    }
    let eval_f = |graph: &Graph, x: &[f64]| -> Option<Vec<f64>> {
        let mut env = Env::numeric(0.0);
        for (&sym, &val) in unknown_syms.iter().zip(x) {
            env.bind(sym, val);
        }
        equations
            .iter()
            .map(|&eq| graph.eval(eq, &env).filter(|v| v.is_finite()))
            .collect()
    };
    let eval_j = |graph: &Graph, x: &[f64]| -> Option<Vec<Vec<f64>>> {
        let mut env = Env::numeric(0.0);
        for (&sym, &val) in unknown_syms.iter().zip(x) {
            env.bind(sym, val);
        }
        jac.iter()
            .map(|row| {
                row.iter()
                    .map(|&entry| graph.eval(entry, &env).filter(|v| v.is_finite()))
                    .collect()
            })
            .collect()
    };

    let coords = [-1.0_f64, 0.0, 1.0, 0.5, -0.5];
    let mut seeds: Vec<Vec<f64>> = Vec::new();
    let total = coords
        .len()
        .saturating_pow(u32::try_from(n).unwrap_or(4))
        .min(125);
    for idx in 0..total {
        let mut v = Vec::with_capacity(n);
        let mut rem = idx;
        for _ in 0..n {
            v.push(coords[rem % coords.len()]);
            rem /= coords.len();
        }
        seeds.push(v);
    }

    let mut roots: Vec<Vec<f64>> = Vec::new();
    for seed in seeds {
        let mut x = seed;
        let mut converged = false;
        for _ in 0..40 {
            let Some(f) = eval_f(cx.graph, &x) else {
                break;
            };
            let norm = f.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
            if norm < 1e-10 {
                converged = true;
                break;
            }
            let Some(j) = eval_j(cx.graph, &x) else {
                break;
            };
            let Ok(mat) = crate::kernels::dense::Mat::from_rows(&j) else {
                break;
            };
            let Ok(lu) = crate::kernels::dense::lu_factor(&mat) else {
                break;
            };
            let rhs: Vec<f64> = f.iter().map(|v| -v).collect();
            let dx = lu.solve(&rhs);
            let mut alpha = 1.0;
            let mut accepted = false;
            for _ in 0..10 {
                let cand: Vec<f64> = x.iter().zip(&dx).map(|(xi, d)| xi + alpha * d).collect();
                if let Some(fc) = eval_f(cx.graph, &cand) {
                    let c_norm = fc.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
                    if c_norm < norm || c_norm < 1e-10 {
                        x = cand;
                        accepted = true;
                        break;
                    }
                }
                alpha *= 0.5;
            }
            if !accepted {
                break;
            }
        }
        if converged
            && !roots
                .iter()
                .any(|r| r.iter().zip(&x).all(|(a, b)| (a - b).abs() < 1e-6))
        {
            roots.push(x);
        }
    }
    if roots.is_empty() {
        return None;
    }
    let out = roots
        .into_iter()
        .map(|r| {
            r.into_iter()
                .map(|v| {
                    let rounded = v.round();
                    if (v - rounded).abs() < 1e-11 && rounded.abs() < 1e12 {
                        #[allow(clippy::cast_possible_truncation, reason = "bounded by 1e12")]
                        cx.graph.int(rounded as i64)
                    } else {
                        cx.graph.float(v)
                    }
                })
                .collect()
        })
        .collect();
    Some(out)
}

/// The solutions of `equations = 0` for `unknowns`, each a tuple in the
/// order of the unknowns.
fn solve_system(
    cx: &mut Cx<'_>,
    equations: &[NodeId],
    unknowns: &[NodeId],
) -> Option<Vec<Vec<NodeId>>> {
    let sols = solve_system_inner(cx, equations, unknowns, 0)?;
    Some(dedup_solutions(cx, sols))
}

fn solve_system_inner(
    cx: &mut Cx<'_>,
    equations: &[NodeId],
    unknowns: &[NodeId],
    depth: usize,
) -> Option<Vec<Vec<NodeId>>> {
    let equations: Vec<NodeId> = equations
        .iter()
        .map(|&e| strip_nonzero_factors(cx, e))
        .collect();
    if depth < 6 {
        for (i, &eq) in equations.iter().enumerate() {
            if let Some(factors) = split_equation_factors(cx, eq, unknowns) {
                let mut combined = Vec::new();
                let mut any_solved = false;
                for fac in factors {
                    let mut branch = equations.clone();
                    branch[i] = fac;
                    if let Some(sols) = solve_system_inner(cx, &branch, unknowns, depth + 1) {
                        any_solved = true;
                        combined.extend(sols);
                    }
                }
                return any_solved.then_some(combined);
            }
        }
    }
    let solve = cx.graph.ops().lookup("solve")?;
    let zero = cx.graph.int(0);
    let eqs: Vec<NodeId> = equations
        .iter()
        .map(|&e| cx.graph.node(core::EQ, &[e, zero]))
        .collect();
    let eqs = cx.graph.node(core::LIST, &eqs);
    let vars = cx.graph.node(core::LIST, unknowns);
    let request = cx.graph.node(solve, &[eqs, vars]);
    let solved = cx.simplify(request);
    if cx.graph.op(solved) != core::LIST {
        return newton_solve_system(cx, &equations, unknowns);
    }
    let mut out = Vec::new();
    for tuple in cx.graph.children(solved).to_vec() {
        let values = if cx.graph.op(tuple) == core::LIST {
            cx.graph.children(tuple).to_vec()
        } else {
            vec![tuple]
        };
        if values.len() != unknowns.len() {
            return None;
        }
        out.push(values);
    }
    Some(out)
}

fn substitute_point(
    graph: &mut Graph,
    term: NodeId,
    vars: &[NodeId],
    point: &[NodeId],
) -> NodeId {
    vars.iter()
        .zip(point)
        .fold(term, |acc, (&v, &p)| graph.substitute(acc, v, p))
}

/// The value of a closed numeric term (parameters get generic values).
fn number(
    cx: &mut Cx<'_>,
    term: NodeId,
) -> Option<f64> {
    let term = cx.simplify(term);
    let mut env = Env::numeric(0.0);
    for &s in cx.graph.free_symbols(cx.graph.find(term)) {
        env.bind(s, 1.0 + 0.1 * f64::from(s.raw() % 7));
    }
    cx.graph.eval(term, &env).filter(|v| v.is_finite())
}

fn symbol(
    graph: &mut Graph,
    name: &str,
) -> NodeId {
    graph.sym(name)
}

/// Classifies a symmetric Hessian / reduced Hessian matrix via its real
/// eigenvalues, which is invariant under variable permutations and
/// orthogonal changes of basis.
fn classify_symmetric_matrix(
    m: &[Vec<f64>],
    allow_semidefinite: bool,
) -> Option<&'static str> {
    let mat = crate::kernels::dense::Mat::from_rows(m).ok()?;
    let (evals, _) = crate::kernels::dense::eigen_symmetric(&mat).ok()?;
    let eps = 1e-9;
    let has_pos = evals.iter().any(|&v| v > eps);
    let has_neg = evals.iter().any(|&v| v < -eps);
    let has_zero = evals.iter().any(|&v| v.abs() <= eps);
    match (has_pos, has_neg, has_zero) {
        | (true, false, false) => Some("local_min"),
        | (false, true, false) => Some("local_max"),
        | (true, true, _) => Some("saddle"),
        | (true, false, true) if allow_semidefinite => Some("local_min"),
        | (false, true, true) if allow_semidefinite => Some("local_max"),
        | _ => None,
    }
}

/// Determinant via [`crate::kernels::dense::lu_factor`].
fn determinant(m: &[Vec<f64>]) -> f64 {
    let Ok(mat) = crate::kernels::dense::Mat::from_rows(m) else {
        return 0.0;
    };
    crate::kernels::dense::lu_factor(&mat).map_or(0.0, |lu| lu.det())
}

fn contains_trig(
    graph: &Graph,
    root: NodeId,
) -> bool {
    let trig: Vec<OpId> = ["sin", "cos", "tan"]
        .iter()
        .filter_map(|name| graph.ops().lookup(name))
        .collect();
    if trig.is_empty() {
        return false;
    }
    let mut stack = vec![root];
    let mut seen = HashSet::new();
    while let Some(n) = stack.pop() {
        if !seen.insert(n) {
            continue;
        }
        if trig.contains(&graph.op(n)) {
            return true;
        }
        stack.extend_from_slice(graph.children(n));
    }
    false
}

/// At a stationary origin the Hessian may vanish on intersecting critical
/// manifolds. Even monomials with a common coefficient sign give a global
/// bound. An odd lowest homogeneous part changes sign along some line
/// through the origin. Mixed even terms need a stronger certificate.
#[allow(
    clippy::single_call_fn,
    reason = "separate the exact polynomial sign test from numeric Hessian classification"
)]
fn polynomial_origin_kind(
    graph: &mut Graph,
    f: NodeId,
    vars: &[NodeId],
    point: &[NodeId],
) -> Option<&'static str> {
    use crate::rules::poly::repr::Gens;
    use crate::rules::poly::repr::Limits;
    use crate::rules::poly::repr::from_term;
    if !point
        .iter()
        .all(|&x| graph.number_of(x).is_some_and(Number::is_zero))
    {
        return None;
    }
    let mut gens = Gens::default();
    let poly = from_term(graph, &mut gens, f, Limits::default())?;
    if poly
        .support()
        .iter()
        .any(|&i| gens.node(i).is_none_or(|v| !vars.contains(&v)))
    {
        return None;
    }
    let mut minimum_degree = u64::MAX;
    let mut nonnegative = true;
    let mut nonpositive = true;
    for (mono, coefficient) in poly.terms().filter(|(m, _)| !m.is_empty()) {
        let coeff = coefficient.to_rational()?;
        let degree = mono.iter().map(|&(_, n)| u64::from(n)).sum::<u64>();
        minimum_degree = minimum_degree.min(degree);
        let even = mono.iter().all(|&(_, n)| n.is_multiple_of(2));
        nonnegative &= even && coeff.is_positive();
        nonpositive &= even && coeff.is_negative();
    }
    match (nonnegative, nonpositive) {
        | (true, false) => Some("local_min"),
        | (false, true) => Some("local_max"),
        | (false, false) if minimum_degree % 2 == 1 => Some("saddle"),
        | _ => None,
    }
}

fn unconstrained(
    cx: &mut Cx<'_>,
    args: &[NodeId],
) -> Option<NodeId> {
    let &[f, vars] = args else {
        return None;
    };
    let f = best(cx.graph, f)?;
    let vars = list_items(cx.graph, vars)?;
    if vars.iter().any(|&v| cx.graph.symbol_of(v).is_none()) {
        return None;
    }
    let mut gradient = Vec::with_capacity(vars.len());
    for &v in &vars {
        let d = derivative(cx.graph, f, v)?;
        gradient.push(cx.simplify(d));
    }
    let mut points = solve_system(cx, &gradient, &vars)?;
    // A fixed shift by pi misses every minimum of sin(2*x), for
    // example. Obtain the actual period of the derivative's solution
    // families, preserving the public contract of numeric point tuples.
    if let ([x], [d]) = (vars.as_slice(), gradient.as_slice())
        && contains_trig(cx.graph, f)
        && let Some(families) = super::solve::solve_general_for(cx.graph, *d, *x)
    {
        let inputs = cx.graph.free_symbols(cx.graph.find(f)).to_vec();
        for family in families {
            let parameters: Vec<_> = cx
                .graph
                .free_symbols(cx.graph.find(family))
                .iter()
                .copied()
                .filter(|s| !inputs.contains(s))
                .collect();
            let [symbol] = parameters.as_slice() else {
                continue;
            };
            let parameter = cx.graph.symbol_node(*symbol);
            for k in [0, 1] {
                let index = cx.graph.int(k);
                let candidate = cx.graph.substitute(family, parameter, index);
                let candidate = cx.simplify(candidate);
                let residual = cx.graph.substitute(*d, *x, candidate);
                if number(cx, residual).is_some_and(|v| v.abs() < 1e-9) {
                    points.push(vec![candidate]);
                }
            }
        }
        points = dedup_solutions(cx, points);
    }
    // Instantiate any free optimization variables in critical manifolds
    // (e.g. `(0, y)` or `(-y, y)`) at concrete sample values.
    let var_syms: Vec<(NodeId, SymbolId)> = vars
        .iter()
        .filter_map(|&v| cx.graph.symbol_of(v).map(|s| (v, s)))
        .collect();
    let mut concrete_points: Vec<(Vec<NodeId>, bool)> = Vec::new();
    for point in points {
        let free_in_point: Vec<NodeId> = var_syms
            .iter()
            .filter_map(|&(v, s)| {
                point
                    .iter()
                    .any(|&coord| cx.graph.depends_on(cx.graph.find(coord), s))
                    .then_some(v)
            })
            .collect();
        if free_in_point.is_empty() {
            concrete_points.push((point, false));
        } else {
            for sample in [1_i64, -1_i64] {
                let val = cx.graph.int(sample);
                let inst: Vec<NodeId> = point
                    .iter()
                    .map(|&coord| {
                        let sub = free_in_point
                            .iter()
                            .fold(coord, |acc, &fv| cx.graph.substitute(acc, fv, val));
                        cx.simplify(sub)
                    })
                    .collect();
                if !concrete_points.iter().any(|(p, _)| *p == inst) {
                    concrete_points.push((inst, true));
                }
            }
        }
    }

    // Second derivatives.
    let mut hessian = vec![vec![NodeId::NONE; vars.len()]; vars.len()];
    for (i, &gi) in gradient.iter().enumerate() {
        for (j, &v) in vars.iter().enumerate() {
            let d = derivative(cx.graph, gi, v)?;
            hessian[i][j] = cx.simplify(d);
        }
    }
    let mut out = Vec::with_capacity(concrete_points.len());
    for (point, is_manifold) in concrete_points {
        let kind = if vars.len() == 1 {
            one_variable_kind(cx, f, vars[0], point[0])
        } else {
            let mut h = Vec::with_capacity(vars.len());
            for row in &hessian {
                let mut values = Vec::with_capacity(vars.len());
                for &entry in row {
                    let at = substitute_point(cx.graph, entry, &vars, &point);
                    values.push(number(cx, at)?);
                }
                h.push(values);
            }
            classify_symmetric_matrix(&h, is_manifold)
                .or_else(|| polynomial_origin_kind(cx.graph, f, &vars, &point))
                .unwrap_or("degenerate")
        };
        let tuple = cx.graph.node(core::LIST, &point);
        let value = substitute_point(cx.graph, f, &vars, &point);
        let value = cx.simplify(value);
        let kind = symbol(cx.graph, kind);
        out.push(cx.graph.node(core::LIST, &[tuple, kind, value]));
    }
    Some(cx.graph.node(core::LIST, &out))
}

/// The kind of a critical point of `f(x)` from the first non-vanishing
/// derivative of order two or more.
fn one_variable_kind(
    cx: &mut Cx<'_>,
    f: NodeId,
    x: NodeId,
    point: NodeId,
) -> &'static str {
    let Some(mut d) = derivative(cx.graph, f, x) else {
        return "degenerate";
    };
    for order in 2..=8 {
        let Some(next) = derivative(cx.graph, d, x) else {
            return "degenerate";
        };
        d = cx.simplify(next);
        let at = cx.graph.substitute(d, x, point);
        let Some(value) = number(cx, at) else {
            return "degenerate";
        };
        if value.abs() > 1e-12 {
            return match (order % 2 == 0, value > 0.0) {
                | (true, true) => "local_min",
                | (true, false) => "local_max",
                | (false, _) => "saddle",
            };
        }
    }
    "degenerate"
}

fn constrained(
    cx: &mut Cx<'_>,
    args: &[NodeId],
) -> Option<NodeId> {
    let &[f, constraints, vars] = args else {
        return None;
    };
    let f = best(cx.graph, f)?;
    let vars = list_items(cx.graph, vars)?;
    let constraints: Vec<NodeId> = list_items(cx.graph, constraints)?
        .into_iter()
        .map(|g| {
            match *cx.graph.children(g) {
                | [lhs, rhs] if cx.graph.op(g) == core::EQ => sub(cx.graph, lhs, rhs),
                | _ => g,
            }
        })
        .collect();
    if vars.iter().any(|&v| cx.graph.symbol_of(v).is_none()) || constraints.is_empty() {
        return None;
    }
    let multipliers: Vec<NodeId> = (0..constraints.len())
        .map(|k| {
            let s = cx
                .graph
                .interner_mut()
                .fresh_symbol(&format!("lambda{}", k + 1));
            cx.graph.symbol_node(s)
        })
        .collect();
    // L = f - Σ λ_i g_i
    let mut terms = vec![f];
    for (&l, &g) in multipliers.iter().zip(&constraints) {
        let lg = mul(cx.graph, &[l, g]);
        let minus_one = cx.graph.int(-1);
        terms.push(mul(cx.graph, &[minus_one, lg]));
    }
    let lagrangian = cx.graph.node(core::ADD, &terms);
    let mut all = vars.clone();
    all.extend(&multipliers);
    let mut equations = Vec::with_capacity(all.len());
    for &v in &vars {
        let d = derivative(cx.graph, lagrangian, v)?;
        equations.push(cx.simplify(d));
    }
    equations.extend(constraints.iter().copied());
    let solutions = solve_system(cx, &equations, &all)?;
    let mut out = Vec::with_capacity(solutions.len());
    for solution in solutions {
        let (point, lambdas) = solution.split_at(vars.len());
        let kind = bordered_kind(cx, lagrangian, &constraints, &all, &solution)
            .or_else(|| projected_kind(cx, lagrangian, &constraints, &all, &solution))
            .unwrap_or("critical");
        let value = substitute_point(cx.graph, f, &vars, point);
        let value = cx.simplify(value);
        let tuple = cx.graph.node(core::LIST, point);
        let lambdas = cx.graph.node(core::LIST, lambdas);
        let kind = symbol(cx.graph, kind);
        out.push(cx.graph.node(core::LIST, &[tuple, lambdas, kind, value]));
    }
    Some(cx.graph.node(core::LIST, &out))
}

/// Two variables, one constraint: the sign of the bordered Hessian.
fn bordered_kind(
    cx: &mut Cx<'_>,
    lagrangian: NodeId,
    constraints: &[NodeId],
    all: &[NodeId],
    solution: &[NodeId],
) -> Option<&'static str> {
    let &[g] = constraints else {
        return None;
    };
    let &[x, y, _] = all else {
        return None;
    };
    let at = |cx: &mut Cx<'_>, term: NodeId| -> Option<f64> {
        let point = substitute_point(cx.graph, term, all, solution);
        number(cx, point)
    };
    let gx = derivative(cx.graph, g, x)?;
    let gy = derivative(cx.graph, g, y)?;
    let lx = derivative(cx.graph, lagrangian, x)?;
    let ly = derivative(cx.graph, lagrangian, y)?;
    let lxx = derivative(cx.graph, lx, x)?;
    let lxy = derivative(cx.graph, lx, y)?;
    let lyy = derivative(cx.graph, ly, y)?;
    let m = vec![
        vec![0.0, at(cx, gx)?, at(cx, gy)?],
        vec![at(cx, gx)?, at(cx, lxx)?, at(cx, lxy)?],
        vec![at(cx, gy)?, at(cx, lxy)?, at(cx, lyy)?],
    ];
    let det = determinant(&m);
    if det.abs() < 1e-12 {
        return None;
    }
    Some(if det > 0.0 {
        "local_max"
    } else {
        "local_min"
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rules::testing::simplify;

    fn run(src: &str) -> String {
        simplify(&[optimize()], src)
    }

    #[test]
    fn critical_points() {
        assert_eq!(
            run("find_extrema(x^2 - 4*x + 1, list(x))"),
            "list(list(list(2), local_min, -3))"
        );
        assert_eq!(
            run("find_extrema(x^3, list(x))"),
            "list(list(list(0), saddle, 0))"
        );
        assert_eq!(
            run("find_extrema(-x^4, list(x))"),
            "list(list(list(0), local_max, 0))"
        );
        assert_eq!(
            run("find_extrema(x^2 + y^2 - 2*x, list(x, y))"),
            "list(list(list(1, 0), local_min, -1))"
        );
        assert_eq!(
            run("find_extrema(x^2 - y^2, list(x, y))"),
            "list(list(list(0, 0), saddle, 0))"
        );
        let two = run("find_extrema(x^3 - 3*x, list(x))");
        assert!(
            two.contains("list(list(1), local_min, -2)")
                && two.contains("list(list(-1), local_max, 2)"),
            "{two}"
        );
    }

    #[test]
    fn lagrange_multipliers() {
        // Extremes of x + y on the unit circle.
        let text = run("find_constrained_extrema(x + y, list(x^2 + y^2 - 1), list(x, y))");
        assert!(
            text.contains("local_max, 2^(1/2)") && text.contains("local_min, -2^(1/2)"),
            "{text}"
        );
        // The closest point of the line x + y = 2 to the origin.
        let text = run("find_constrained_extrema(x^2 + y^2, list(x + y = 2), list(x, y))");
        assert_eq!(text, "list(list(list(1, 1), list(2), local_min, 2))");
    }

    #[test]
    fn optimization_tuples_unify_with_their_literal_results() {
        let session = crate::api::Session::new();
        let config = crate::api::Config::new().dimensions(crate::graph::DimensionMode::Strict);
        for src in [
            "qp_eq(list(list(0,0),list(0,0)),list(1,1),list(list(1,1)),list(1))",
            "linprog_max(list(3, 2), list(list(1, 1), list(1, 3)), list(4, 6))",
            "linprog(list(-1, -1), list(list(1, 1), list(1, 3)), list(4, 6))",
            "linprog_eq(list(1, 2), list(list(1, 1)), list(3))",
            "kkt_points(x^2 + y^2, list(ge(2, x + y)), list(x, y))",
        ] {
            let ans = session
                .compute(session.parse(src).unwrap(), &config)
                .unwrap();
            assert!(ans.reduced && ans.diagnostics.is_empty(), "{src}: {ans:?}");
        }
    }

    #[test]
    fn extrema_manifolds_trig_branches_and_symmetry() {
        // #226: critical manifolds instantiate concrete points & classify non-isolated minima.
        let m1 = run("find_extrema(x^2*y^2, list(x, y))");
        assert!(!m1.contains('y'), "{m1}");
        assert!(m1.contains("list(0, 0), local_min, 0"), "{m1}");
        assert!(!m1.contains("degenerate"), "{m1}");

        let negative = run("find_extrema(-x^2*y^2, list(x, y))");
        assert!(negative.contains("list(0, 0), local_max, 0"), "{negative}");

        let m2 = run("find_extrema(x^2 + y^2 + 2*x*y, list(x, y))");
        assert!(!m2.contains('y'), "{m2}");
        assert!(m2.contains("local_min, 0"), "{m2}");

        let m3 = run("find_extrema(x*y*z, list(x, y, z))");
        assert!(!m3.contains('z'), "{m3}");
        assert!(m3.contains("list(0, 0, 0), saddle, 0"), "{m3}");
        assert!(!m3.contains("degenerate"), "{m3}");

        // #231: x^2*exp(y) strips positive exp(y) factor; sin(x)/cos(x) include min & max.
        let exp_res = run("find_extrema(x^2*exp(y), list(x, y))");
        assert!(exp_res.contains("local_min, 0"), "{exp_res}");

        let sin_res = run("find_extrema(sin(x), list(x))");
        assert!(
            sin_res.contains("local_max, 1") && sin_res.contains("local_min, -1"),
            "{sin_res}"
        );
        let cos_res = run("find_extrema(cos(x), list(x))");
        assert!(
            cos_res.contains("local_max, 1") && cos_res.contains("local_min, -1"),
            "{cos_res}"
        );

        // #230: all stationary branches for symmetric & quartic constrained problems.
        let c1 = run("find_constrained_extrema(x^4 + y^4, list(x^2 + y^2 - 1), list(x, y))");
        assert_eq!(c1.matches("local_max, 1)").count(), 4, "{c1}");
        assert_eq!(c1.matches("local_min, 1/2)").count(), 4, "{c1}");
        let c2 = run("find_constrained_extrema(x^2*y, list(x^2 + y^2 - 1), list(x, y))");
        assert_eq!(c2.matches("local_max").count(), 3, "{c2}");
        assert_eq!(c2.matches("local_min").count(), 3, "{c2}");
        let c3 =
            run("find_constrained_extrema(2*y^2 - 2*x + 2*y, list(x^2 + y^2 - 1), list(x, y))");
        assert_eq!(c3.matches("local_max").count(), 1, "{c3}");
        assert_eq!(c3.matches("local_min").count(), 1, "{c3}");

        // #225: both factors of x*(y+2*x²) must contribute critical points.
        let factored = run("find_extrema(y+2*x^2*y+2*x^4-y^3, list(x, y))");
        assert_eq!(factored.matches("saddle").count(), 2, "{factored}");
        assert_eq!(factored.matches("local_min").count(), 2, "{factored}");

        // #290: permutation-invariant classification of (1,0,0), (0,1,0), (0,0,1) as saddle.
        let sym = run("find_constrained_extrema(x*y*z, list(x + y + z - 1), list(x, y, z))");
        assert!(!sym.contains("critical"), "{sym}");
        assert_eq!(sym.matches("saddle").count(), 3, "{sym}");
        assert!(sym.contains("local_max, 1/27"), "{sym}");

        // #226: qp_eq must not leak internal solver symbol t1.
        let qp = run("qp_eq(list(list(0,0),list(0,0)), list(1,1), list(list(1,1)), list(1))");
        assert!(!qp.contains("t1"), "{qp}");
        assert_eq!(qp, "list(list(1, 0), list(-1))");
    }
}

// Linear and quadratic programming, KKT points for inequality
// constraints, convexity and Legendre transforms.
//
// | operator | value |
// |---|---|
// | `linprog(c, A, b)` | the exact minimum of `c·x` subject to `A x <= b`, `x >= 0` as `list(value, list(x1, ...))` (two-phase simplex over the rationals with Bland's rule); the symbols `infeasible` or `unbounded` otherwise |
// | `linprog_max(c, A, b)` | the same for the maximum |
// | `linprog_eq(c, A, b)` | the minimum of `c·x` subject to `A x = b`, `x >= 0` |
// | `kkt_points(f, list(g1, ...), list(x, ...))` | `list(list(point, multipliers, value), ...)`: the Karush–Kuhn–Tucker points of `min f` subject to `g_i <= 0` (each `g_i` may also be written `le(a, b)` or `ge(a, b)`), found by solving the stationarity system for every active set; multipliers are `>= 0` and listed for every constraint, zero for inactive ones; sorted by value |
// | `kkt_minimum(f, list(g1, ...), list(x, ...))` | `list(point, value)`, the KKT point of least value (the constrained minimum whenever one exists, e.g. on a compact feasible set) |
// | `is_convex(f, list(x, ...))`, `is_concave(f, ...)` | `true` when every principal minor of the Hessian (of `-f` for concave) is provably non-negative; `false` when an exact sample point of the Hessian is not positive semidefinite; unreduced otherwise |
// | `hessian_definiteness(f, list(x, ...), list(p, ...))` | one of `positive_definite`, `positive_semidefinite`, `negative_definite`, `negative_semidefinite`, `indefinite` for the Hessian at the point (exact when its entries are rational) |
// | `qp_eq(Q, c, A, b)` | the minimiser and multipliers `list(x, lambda)` of `1/2 x'Qx + c'x` subject to `A x = b`, from the KKT linear system |
// | `legendre_transform(f, x, p)` | `f*(p) = p x* - f(x*)` where `f'(x*) = p` |

use num_rational::BigRational;
use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

use crate::graph::Number;
use crate::rules::solve::solve_for;

type Q = BigRational;

/// Largest number of inequality constraints `kkt_points` enumerates over.
const MAX_CONSTRAINTS: usize = 10;

// ----------------------------------------------------------------------
// Exact simplex
// ----------------------------------------------------------------------

/// Outcome of a linear program.
#[derive(Debug, PartialEq, Eq)]
enum Lp {
    Optimal(Q, Vec<Q>),
    Infeasible,
    Unbounded,
}

#[derive(Copy, Clone, PartialEq, Eq)]
enum Relation {
    AtMost,
    Equal,
}

struct Tableau {
    rows: Vec<Vec<Q>>,
    basis: Vec<usize>,
    objective: Vec<Q>,
}

impl Tableau {
    const fn columns(&self) -> usize {
        self.objective.len() - 1
    }

    fn pivot(
        &mut self,
        row: usize,
        col: usize,
    ) {
        let pivot = self.rows[row][col].clone();
        for value in &mut self.rows[row] {
            *value = &*value / &pivot;
        }
        let pivot_row = self.rows[row].clone();
        for (r, other) in self.rows.iter_mut().enumerate() {
            if r != row && !other[col].is_zero() {
                let factor = other[col].clone();
                for (value, p) in other.iter_mut().zip(&pivot_row) {
                    *value -= &factor * p;
                }
            }
        }
        let factor = self.objective[col].clone();
        if !factor.is_zero() {
            for (value, p) in self.objective.iter_mut().zip(&pivot_row) {
                *value -= &factor * p;
            }
        }
        self.basis[row] = col;
    }

    /// Simplex iterations (Bland's rule) over the first `allowed` columns;
    /// `false` when unbounded.
    fn optimise(
        &mut self,
        allowed: usize,
    ) -> bool {
        loop {
            let Some(col) = (0..allowed).find(|&j| self.objective[j].is_negative()) else {
                return true;
            };
            let rhs = self.columns();
            let mut best: Option<(usize, Q)> = None;
            for (r, row) in self.rows.iter().enumerate() {
                if row[col].is_positive() {
                    let ratio = &row[rhs] / &row[col];
                    let better = match &best {
                        | None => true,
                        | Some((at, current)) => {
                            ratio < *current
                                || (ratio == *current && self.basis[r] < self.basis[*at])
                        },
                    };
                    if better {
                        best = Some((r, ratio));
                    }
                }
            }
            let Some((row, _)) = best else {
                return false;
            };
            self.pivot(row, col);
        }
    }

    /// Resets the objective row to the costs `c` (zero beyond them),
    /// expressed in the current basis.
    fn price(
        &mut self,
        costs: &[Q],
    ) {
        let width = self.objective.len();
        let mut objective: Vec<Q> = (0..width)
            .map(|j| costs.get(j).cloned().unwrap_or_else(Q::zero))
            .collect();
        objective[width - 1] = Q::zero();
        for (r, &b) in self.basis.iter().enumerate() {
            let cost = costs.get(b).cloned().unwrap_or_else(Q::zero);
            if !cost.is_zero() {
                for (value, entry) in objective.iter_mut().zip(&self.rows[r]) {
                    *value -= &cost * entry;
                }
            }
        }
        self.objective = objective;
    }
}

/// Minimises `c·x` over `x >= 0` subject to the rows `a x (<=|=) b`.
fn simplex(
    c: &[Q],
    a: &[Vec<Q>],
    b: &[Q],
    relations: &[Relation],
) -> Lp {
    let (n, m) = (c.len(), a.len());
    // Columns: variables, slacks, artificials.
    let slack_rows: Vec<usize> = (0..m)
        .filter(|&i| relations[i] == Relation::AtMost)
        .collect();
    let slack_start = n;
    let artificial_start = n + slack_rows.len();
    let mut rows: Vec<Vec<Q>> = Vec::with_capacity(m);
    let mut basis = Vec::with_capacity(m);
    let mut artificial_rows = Vec::new();
    for i in 0..m {
        let flip = b[i].is_negative();
        let sign = if flip { -Q::one() } else { Q::one() };
        let mut row: Vec<Q> = a[i].iter().map(|v| v * &sign).collect();
        row.resize(artificial_start, Q::zero());
        if let Some(k) = slack_rows.iter().position(|&r| r == i) {
            row[slack_start + k] = sign.clone();
        }
        let needs_artificial = relations[i] == Relation::Equal || flip;
        if needs_artificial {
            artificial_rows.push(i);
        } else if let Some(k) = slack_rows.iter().position(|&r| r == i) {
            basis.push(slack_start + k);
        }
        row.push(&b[i] * &sign);
        rows.push(row);
    }
    let total = artificial_start + artificial_rows.len();
    for row in &mut rows {
        let rhs = row.pop().unwrap_or_else(Q::zero);
        row.resize(total, Q::zero());
        row.push(rhs);
    }
    let mut basis_full = vec![0; m];
    let mut next_basic = basis.into_iter();
    for (i, slot) in basis_full.iter_mut().enumerate() {
        if let Some(k) = artificial_rows.iter().position(|&r| r == i) {
            rows[i][artificial_start + k] = Q::one();
            *slot = artificial_start + k;
        } else {
            *slot = next_basic.next().unwrap_or(0);
        }
    }
    let mut tableau = Tableau {
        rows,
        basis: basis_full,
        objective: vec![Q::zero(); total + 1],
    };
    if !artificial_rows.is_empty() {
        let mut costs = vec![Q::zero(); total];
        for cost in costs.iter_mut().skip(artificial_start) {
            *cost = Q::one();
        }
        tableau.price(&costs);
        tableau.optimise(total);
        if !tableau.objective[total].is_zero() {
            return Lp::Infeasible;
        }
        // Drive remaining artificial variables out of the basis.
        let mut r = 0;
        while r < tableau.rows.len() {
            if tableau.basis[r] >= artificial_start {
                if let Some(col) = (0..artificial_start).find(|&j| !tableau.rows[r][j].is_zero()) {
                    tableau.pivot(r, col);
                } else {
                    tableau.rows.remove(r);
                    tableau.basis.remove(r);
                    continue;
                }
            }
            r += 1;
        }
        for row in &mut tableau.rows {
            let rhs = row.pop().unwrap_or_else(Q::zero);
            row.truncate(artificial_start);
            row.push(rhs);
        }
        tableau.objective.truncate(artificial_start);
        tableau.objective.push(Q::zero());
    }
    let width = tableau.objective.len() - 1;
    tableau.price(c);
    if !tableau.optimise(width) {
        return Lp::Unbounded;
    }
    let mut point = vec![Q::zero(); n];
    for (r, &b) in tableau.basis.iter().enumerate() {
        if b < n {
            point[b] = tableau.rows[r][width].clone();
        }
    }
    let value = c
        .iter()
        .zip(&point)
        .map(|(ci, xi)| ci * xi)
        .fold(Q::zero(), |acc, v| acc + v);
    Lp::Optimal(value, point)
}

fn rational(
    graph: &mut Graph,
    node: NodeId,
) -> Option<Q> {
    let node = best(graph, node)?;
    graph.number_of(node).and_then(Number::to_rational)
}

fn rational_vector(
    graph: &mut Graph,
    node: NodeId,
) -> Option<Vec<Q>> {
    let node = best(graph, node)?;
    if graph.op(node) != core::LIST {
        return None;
    }
    graph
        .children(node)
        .to_vec()
        .into_iter()
        .map(|c| rational(graph, c))
        .collect()
}

fn rational_matrix(
    graph: &mut Graph,
    node: NodeId,
) -> Option<Vec<Vec<Q>>> {
    let node = best(graph, node)?;
    if graph.op(node) != core::LIST {
        return None;
    }
    let rows: Option<Vec<Vec<Q>>> = graph
        .children(node)
        .to_vec()
        .into_iter()
        .map(|r| rational_vector(graph, r))
        .collect();
    let rows = rows?;
    let width = rows.first().map_or(0, Vec::len);
    rows.iter().all(|r| r.len() == width).then_some(rows)
}

fn rational_node(
    graph: &mut Graph,
    value: &Q,
) -> NodeId {
    graph.num(Number::rat(value.clone()))
}

fn linprog(
    cx: &mut Cx<'_>,
    args: &[NodeId],
    maximise: bool,
    equality: bool,
) -> Option<NodeId> {
    let &[c, a, b] = args else { return None };
    let mut c = rational_vector(cx.graph, c)?;
    let a = rational_matrix(cx.graph, a)?;
    let b = rational_vector(cx.graph, b)?;
    if a.len() != b.len() || a.iter().any(|row| row.len() != c.len()) {
        return None;
    }
    if maximise {
        for v in &mut c {
            *v = -v.clone();
        }
    }
    let relation = if equality {
        Relation::Equal
    } else {
        Relation::AtMost
    };
    let relations = vec![relation; a.len()];
    Some(match simplex(&c, &a, &b, &relations) {
        | Lp::Optimal(value, point) => {
            let value = if maximise { -value } else { value };
            let value = rational_node(cx.graph, &value);
            let items: Vec<NodeId> = point.iter().map(|p| rational_node(cx.graph, p)).collect();
            let point = cx.graph.node(core::LIST, &items);
            cx.graph.node(core::LIST, &[value, point])
        },
        | Lp::Infeasible => cx.graph.sym("infeasible"),
        | Lp::Unbounded => cx.graph.sym("unbounded"),
    })
}

// ----------------------------------------------------------------------
// Definiteness of rational symmetric matrices
// ----------------------------------------------------------------------

fn rational_determinant(m: &[Vec<Q>]) -> Q {
    let n = m.len();
    let mut work: Vec<Vec<Q>> = m.to_vec();
    let mut det = Q::one();
    for col in 0..n {
        let Some(pivot) = (col..n).find(|&r| !work[r][col].is_zero()) else {
            return Q::zero();
        };
        if pivot != col {
            work.swap(pivot, col);
            det = -det;
        }
        det *= work[col][col].clone();
        let pivot_row = work[col].clone();
        for row in work.iter_mut().skip(col + 1) {
            let factor = &row[col] / &pivot_row[col];
            for (value, p) in row.iter_mut().zip(&pivot_row).skip(col) {
                *value -= &factor * p;
            }
        }
    }
    det
}

fn principal_minors_nonnegative(m: &[Vec<Q>]) -> bool {
    let n = m.len();
    (1_u32..1 << n).all(|mask| {
        let picked: Vec<usize> = (0..n).filter(|&k| mask >> k & 1 == 1).collect();
        let sub: Vec<Vec<Q>> = picked
            .iter()
            .map(|&r| picked.iter().map(|&c| m[r][c].clone()).collect())
            .collect();
        !rational_determinant(&sub).is_negative()
    })
}

fn definiteness(m: &[Vec<Q>]) -> &'static str {
    let n = m.len();
    let negated: Vec<Vec<Q>> = m
        .iter()
        .map(|r| r.iter().map(|v| -v.clone()).collect())
        .collect();
    let positive_leading = (1..=n).all(|k| {
        rational_determinant(&m[..k].iter().map(|r| r[..k].to_vec()).collect::<Vec<_>>())
            .is_positive()
    });
    let negative_leading = (1..=n).all(|k| {
        rational_determinant(
            &negated[..k]
                .iter()
                .map(|r| r[..k].to_vec())
                .collect::<Vec<_>>(),
        )
        .is_positive()
    });
    if positive_leading {
        "positive_definite"
    } else if negative_leading {
        "negative_definite"
    } else if principal_minors_nonnegative(m) {
        "positive_semidefinite"
    } else if principal_minors_nonnegative(&negated) {
        "negative_semidefinite"
    } else {
        "indefinite"
    }
}

/// The Hessian of `f` with respect to `vars`, simplified.
fn hessian(
    cx: &mut Cx<'_>,
    f: NodeId,
    vars: &[NodeId],
) -> Option<Vec<Vec<NodeId>>> {
    let mut gradient = Vec::with_capacity(vars.len());
    for &v in vars {
        let d = derivative(cx.graph, f, v)?;
        gradient.push(cx.simplify(d));
    }
    let mut h = Vec::with_capacity(vars.len());
    for &g in &gradient {
        let mut row = Vec::with_capacity(vars.len());
        for &v in vars {
            let d = derivative(cx.graph, g, v)?;
            row.push(cx.simplify(d));
        }
        h.push(row);
    }
    Some(h)
}

fn rational_hessian_at(
    cx: &mut Cx<'_>,
    h: &[Vec<NodeId>],
    vars: &[NodeId],
    point: &[NodeId],
) -> Option<Vec<Vec<Q>>> {
    let mut out = Vec::with_capacity(h.len());
    for row in h {
        let mut values = Vec::with_capacity(row.len());
        for &entry in row {
            let at = substitute_point(cx.graph, entry, vars, point);
            let at = cx.simplify(at);
            values.push(cx.graph.number_of(at).and_then(Number::to_rational)?);
        }
        out.push(values);
    }
    Some(out)
}

/// Whether `ge(expression, 0)` is decided true by the engine.
fn provably_nonnegative(
    cx: &mut Cx<'_>,
    expression: NodeId,
) -> bool {
    if let Some(q) = cx.graph.number_of(expression).and_then(Number::to_rational) {
        return !q.is_negative();
    }
    let Some(ge) = cx.graph.ops().lookup("ge") else {
        return false;
    };
    let zero = cx.graph.int(0);
    let Some(request) = cx.graph.try_node(ge, &[expression, zero]) else {
        return false;
    };
    let decided = cx.simplify(request);
    matches!(
        cx.graph.payload(decided),
        Some(crate::graph::Payload::Bool(true))
    )
}

fn truth(
    graph: &mut Graph,
    value: bool,
) -> NodeId {
    graph.lit(crate::graph::Payload::Bool(value))
}

fn convexity(
    cx: &mut Cx<'_>,
    args: &[NodeId],
    concave: bool,
) -> Option<NodeId> {
    let &[f, vars] = args else { return None };
    let f = best(cx.graph, f)?;
    let vars = list_items(cx.graph, vars)?;
    if vars.iter().any(|&v| cx.graph.symbol_of(v).is_none()) || vars.len() > 6 {
        return None;
    }
    let mut h = hessian(cx, f, &vars)?;
    if concave {
        for row in &mut h {
            for entry in row.iter_mut() {
                let minus_one = cx.graph.int(-1);
                let negated = cx.graph.node(core::MUL, &[minus_one, *entry]);
                *entry = cx.simplify(negated);
            }
        }
    }
    // Exact literal entries certify a constant Hessian. Its principal minors
    // decide the sign everywhere, without sampling the same matrix repeatedly.
    let constant = h
        .iter()
        .map(|row| {
            row.iter()
                .map(|&entry| {
                    match cx.graph.payload(entry) {
                        | Some(crate::graph::Payload::Num(number)) => number.to_rational(),
                        | _ => None,
                    }
                })
                .collect::<Option<Vec<Q>>>()
        })
        .collect::<Option<Vec<_>>>();
    if let Some(constant) = constant {
        return Some(truth(cx.graph, principal_minors_nonnegative(&constant)));
    }

    let n = vars.len();
    // Exact witnesses against convexity at rational sample points.
    let samples = [-2_i64, -1, 0, 1, 2, 3];
    for code in 0..samples.len().pow(u32::try_from(n).ok()?).min(400) {
        let mut rest = code;
        let point: Vec<NodeId> = (0..n)
            .map(|_| {
                let v = samples[rest % samples.len()];
                rest /= samples.len();
                cx.graph.int(v)
            })
            .collect();
        if let Some(values) = rational_hessian_at(cx, &h, &vars, &point)
            && !principal_minors_nonnegative(&values)
        {
            return Some(truth(cx.graph, false));
        }
    }
    // Proof: every principal minor provably non-negative.
    for mask in 1_u32..1 << n {
        let picked: Vec<usize> = (0..n).filter(|&k| mask >> k & 1 == 1).collect();
        let sub: Vec<Vec<NodeId>> = picked
            .iter()
            .map(|&r| picked.iter().map(|&c| h[r][c]).collect())
            .collect();
        let minor = symbolic_determinant(cx, &sub)?;
        if !provably_nonnegative(cx, minor) {
            return None;
        }
    }
    Some(truth(cx.graph, true))
}

/// Determinant of a small symbolic matrix by cofactor expansion.
fn symbolic_determinant(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
) -> Option<NodeId> {
    let rows = crate::rules::linalg::matrix_term(cx.graph, m);
    let det = cx.graph.ops().lookup("det")?;
    let request = cx.graph.try_node(det, &[rows])?;
    Some(cx.simplify(request))
}

fn hessian_definiteness(
    cx: &mut Cx<'_>,
    args: &[NodeId],
) -> Option<NodeId> {
    let &[f, vars, point] = args else { return None };
    let f = best(cx.graph, f)?;
    let vars = list_items(cx.graph, vars)?;
    let point = list_items(cx.graph, point)?;
    if vars.len() != point.len() || vars.is_empty() || vars.len() > 8 {
        return None;
    }
    let h = hessian(cx, f, &vars)?;
    let values = rational_hessian_at(cx, &h, &vars, &point)?;
    Some(cx.graph.sym(definiteness(&values)))
}

// ----------------------------------------------------------------------
// KKT
// ----------------------------------------------------------------------

/// `g <= 0` normal form of an inequality.
fn inequality(
    cx: &mut Cx<'_>,
    node: NodeId,
) -> Option<NodeId> {
    let node = best(cx.graph, node)?;
    let mut negated = false;
    let mut current = node;
    let mut name = cx.graph.ops().get(cx.graph.op(current)).name.to_string();
    while name == "not" {
        let &[inner] = cx.graph.children(current) else {
            return None;
        };
        current = inner;
        negated = !negated;
        name = cx.graph.ops().get(cx.graph.op(current)).name.to_string();
    }
    let kids = cx.graph.children(current).to_vec();
    let minus = |cx: &mut Cx<'_>, a: NodeId, b: NodeId| {
        let minus_one = cx.graph.int(-1);
        let negated = cx.graph.node(core::MUL, &[minus_one, b]);
        let sum = cx.graph.node(core::ADD, &[a, negated]);
        cx.simplify(sum)
    };
    // `lower` means `a <= b` (so `a - b <= 0`); `not` swaps the sides.
    let (lower, a, b) = match (name.as_str(), kids.as_slice()) {
        | ("le" | "lt", &[a, b]) => (true, a, b),
        | ("ge" | "gt", &[a, b]) => (false, a, b),
        | _ if negated => return None,
        | _ => return Some(node),
    };
    let lower = lower != negated;
    Some(if lower {
        minus(cx, a, b)
    } else {
        minus(cx, b, a)
    })
}

fn subsets(
    m: usize,
    max_size: usize,
) -> Vec<Vec<usize>> {
    let mut out: Vec<Vec<usize>> = (0_u32..1 << m)
        .map(|mask| (0..m).filter(|&k| mask >> k & 1 == 1).collect::<Vec<_>>())
        .filter(|s| s.len() <= max_size)
        .collect();
    out.sort_by_key(Vec::len);
    out
}

struct KktPoint {
    point: Vec<NodeId>,
    multipliers: Vec<NodeId>,
    value: NodeId,
    numeric: Option<f64>,
}

fn kkt(
    cx: &mut Cx<'_>,
    args: &[NodeId],
) -> Option<Vec<KktPoint>> {
    let &[f, constraints, vars] = args else {
        return None;
    };
    let f = best(cx.graph, f)?;
    let vars = list_items(cx.graph, vars)?;
    let mut gs = Vec::new();
    for g in list_items(cx.graph, constraints)? {
        gs.push(inequality(cx, g)?);
    }
    if vars.iter().any(|&v| cx.graph.symbol_of(v).is_none()) || gs.len() > MAX_CONSTRAINTS {
        return None;
    }
    let mut grad_f = Vec::new();
    for &v in &vars {
        let d = derivative(cx.graph, f, v)?;
        grad_f.push(cx.simplify(d));
    }
    let mut grad_g = Vec::new();
    for &g in &gs {
        let mut row = Vec::new();
        for &v in &vars {
            let d = derivative(cx.graph, g, v)?;
            row.push(cx.simplify(d));
        }
        grad_g.push(row);
    }
    let mut found: Vec<KktPoint> = Vec::new();
    let mut seen: Vec<String> = Vec::new();
    for active in subsets(gs.len(), vars.len()) {
        let mus: Vec<NodeId> = active
            .iter()
            .map(|&k| {
                let s = cx
                    .graph
                    .interner_mut()
                    .fresh_symbol(&format!("mu{}", k + 1));
                cx.graph.symbol_node(s)
            })
            .collect();
        let mut equations = Vec::new();
        for (j, &gf) in grad_f.iter().enumerate() {
            let mut terms = vec![gf];
            for (&mu, &k) in mus.iter().zip(&active) {
                terms.push(cx.graph.node(core::MUL, &[mu, grad_g[k][j]]));
            }
            let sum = cx.graph.node(core::ADD, &terms);
            equations.push(cx.simplify(sum));
        }
        for &k in &active {
            equations.push(gs[k]);
        }
        let mut unknowns = vars.clone();
        unknowns.extend(&mus);
        let Some(solutions) = solve_system(cx, &equations, &unknowns) else {
            continue;
        };
        for solution in solutions {
            let (point, active_mus) = solution.split_at(vars.len());
            // Multipliers must be non-negative.
            let mut ok = true;
            for &mu in active_mus {
                match number(cx, mu) {
                    | Some(v) if v >= -1e-9 => {},
                    | _ => ok = false,
                }
            }
            if !ok {
                continue;
            }
            // Feasibility of the inactive constraints.
            for (k, &g) in gs.iter().enumerate() {
                if active.contains(&k) {
                    continue;
                }
                let at = substitute_point(cx.graph, g, &vars, point);
                match number(cx, at) {
                    | Some(v) if v <= 1e-9 => {},
                    | _ => ok = false,
                }
            }
            if !ok {
                continue;
            }
            let key = point
                .iter()
                .map(|&p| cx.graph.display(p))
                .collect::<Vec<_>>()
                .join(",");
            if seen.contains(&key) {
                continue;
            }
            seen.push(key);
            let zero = cx.graph.int(0);
            let mut multipliers = vec![zero; gs.len()];
            for (&k, &mu) in active.iter().zip(active_mus) {
                multipliers[k] = mu;
            }
            let value = substitute_point(cx.graph, f, &vars, point);
            let value = cx.simplify(value);
            let numeric = number(cx, value);
            found.push(KktPoint {
                point: point.to_vec(),
                multipliers,
                value,
                numeric,
            });
        }
    }
    found.sort_by(|a, b| {
        match (a.numeric, b.numeric) {
            | (Some(x), Some(y)) => x.total_cmp(&y),
            | _ => std::cmp::Ordering::Equal,
        }
    });
    Some(found)
}

fn kkt_list(
    cx: &mut Cx<'_>,
    args: &[NodeId],
) -> Option<NodeId> {
    let points = kkt(cx, args)?;
    let mut items = Vec::with_capacity(points.len());
    for p in points {
        let point = cx.graph.node(core::LIST, &p.point);
        let mus = cx.graph.node(core::LIST, &p.multipliers);
        items.push(cx.graph.node(core::LIST, &[point, mus, p.value]));
    }
    Some(cx.graph.node(core::LIST, &items))
}

fn kkt_minimum(
    cx: &mut Cx<'_>,
    args: &[NodeId],
) -> Option<NodeId> {
    let points = kkt(cx, args)?;
    if points.iter().any(|p| p.numeric.is_none()) {
        return None;
    }
    let first = points.into_iter().next()?;
    let point = cx.graph.node(core::LIST, &first.point);
    Some(cx.graph.node(core::LIST, &[point, first.value]))
}

// ----------------------------------------------------------------------
// Quadratic programming and Legendre transform
// ----------------------------------------------------------------------

fn request(
    graph: &mut Graph,
    name: &str,
    args: &[NodeId],
) -> Option<NodeId> {
    let op = graph.ops().lookup(name)?;
    graph.try_node(op, args)
}

fn qp_eq(
    cx: &mut Cx<'_>,
    args: &[NodeId],
) -> Option<NodeId> {
    let &[q, c, a, b] = args else { return None };
    let (q, c, a, b) = (
        matrix_of(cx.graph, q)?,
        vector_of(cx.graph, c)?,
        matrix_of(cx.graph, a)?,
        vector_of(cx.graph, b)?,
    );
    let (n, m) = (c.len(), b.len());
    if q.len() != n
        || q.iter().any(|r| r.len() != n)
        || a.len() != m
        || a.iter().any(|r| r.len() != n)
    {
        return None;
    }
    let mut input_syms = HashSet::new();
    for &node in q
        .iter()
        .flatten()
        .chain(&c)
        .chain(a.iter().flatten())
        .chain(&b)
    {
        input_syms.extend(cx.graph.free_symbols(cx.graph.find(node)).iter().copied());
    }
    let zero = cx.graph.int(0);
    let mut kkt_rows = Vec::with_capacity(n + m);
    for (i, row) in q.iter().enumerate() {
        let mut full = row.clone();
        full.extend(a.iter().map(|ar| ar[i]));
        kkt_rows.push(full);
    }
    for row in &a {
        let mut full = row.clone();
        full.extend(std::iter::repeat_n(zero, m));
        kkt_rows.push(full);
    }
    let mut rhs = Vec::with_capacity(n + m);
    for &ci in &c {
        let minus_one = cx.graph.int(-1);
        rhs.push(cx.graph.node(core::MUL, &[minus_one, ci]));
    }
    rhs.extend(&b);
    let matrix = crate::rules::linalg::matrix_term(cx.graph, &kkt_rows);
    let rhs = cx.graph.node(core::LIST, &rhs);
    let system = request(cx.graph, "linsolve", &[matrix, rhs])?;
    let solved = cx.simplify(system);
    if cx.graph.op(solved) != core::LIST {
        return None;
    }
    let mut items = cx.graph.children(solved).to_vec();
    if items.len() != n + m {
        return None;
    }
    // Instantiate any internal free parameters introduced by `linsolve` (e.g. `t1`)
    // to 0 so a concrete KKT solution is returned without leaking gensyms.
    for item in &mut items {
        let extra: Vec<SymbolId> = cx
            .graph
            .free_symbols(cx.graph.find(*item))
            .iter()
            .copied()
            .filter(|s| !input_syms.contains(s))
            .collect();
        if !extra.is_empty() {
            let mut cur = *item;
            for sym in extra {
                let sym_node = cx.graph.symbol_node(sym);
                cur = cx.graph.substitute(cur, sym_node, zero);
            }
            *item = cx.simplify(cur);
        }
    }
    let (x, lambda) = items.split_at(n);
    let (x, lambda) = (
        cx.graph.node(core::LIST, x),
        cx.graph.node(core::LIST, lambda),
    );
    Some(cx.graph.node(core::LIST, &[x, lambda]))
}

fn vector_of(
    graph: &mut Graph,
    node: NodeId,
) -> Option<Vec<NodeId>> {
    let node = best(graph, node)?;
    (graph.op(node) == core::LIST).then(|| graph.children(node).to_vec())
}

fn matrix_of(
    graph: &mut Graph,
    node: NodeId,
) -> Option<Vec<Vec<NodeId>>> {
    let rows = vector_of(graph, node)?;
    rows.into_iter().map(|r| vector_of(graph, r)).collect()
}

fn legendre_transform(
    cx: &mut Cx<'_>,
    args: &[NodeId],
) -> Option<NodeId> {
    let &[f, x, p] = args else { return None };
    let f = best(cx.graph, f)?;
    let derivative_of_f = derivative(cx.graph, f, x)?;
    let equation = {
        let minus_one = cx.graph.int(-1);
        let negated = cx.graph.node(core::MUL, &[minus_one, p]);
        let sum = cx.graph.node(core::ADD, &[derivative_of_f, negated]);
        cx.simplify(sum)
    };
    let roots = solve_for(cx.graph, equation, x, 0)?;
    let &[root] = roots.as_slice() else {
        return None;
    };
    let at = cx.graph.substitute(f, x, root);
    let minus_one = cx.graph.int(-1);
    let negated = cx.graph.node(core::MUL, &[minus_one, at]);
    let px = cx.graph.node(core::MUL, &[p, root]);
    let sum = cx.graph.node(core::ADD, &[px, negated]);
    Some(cx.simplify(sum))
}

// ----------------------------------------------------------------------
// Kernel
// ----------------------------------------------------------------------

#[derive(Copy, Clone)]
enum Kind {
    Linprog { maximise: bool, equality: bool },
    KktPoints,
    KktMinimum,
    Convex { concave: bool },
    Definiteness,
    QpEq,
    Legendre,
}

struct Extension {
    op: OpId,
    kind: Kind,
}

impl Kernel for Extension {
    fn ops(&self) -> Vec<OpId> {
        vec![self.op]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let args = cx.graph.children(node).to_vec();
        let result = match self.kind {
            | Kind::Linprog { maximise, equality } => linprog(cx, &args, maximise, equality),
            | Kind::KktPoints => kkt_list(cx, &args),
            | Kind::KktMinimum => kkt_minimum(cx, &args),
            | Kind::Convex { concave } => convexity(cx, &args, concave),
            | Kind::Definiteness => hessian_definiteness(cx, &args),
            | Kind::QpEq => qp_eq(cx, &args),
            | Kind::Legendre => legendre_transform(cx, &args),
        };
        result.map_or(Outcome::Pass, Outcome::Equal)
    }
}

fn install_ext(i: &mut Installer<'_>) -> Result<(), RuleError> {
    for (name, arity, kind, doc) in [
        (
            "linprog",
            3,
            Kind::Linprog {
                maximise: false,
                equality: false,
            },
            "`linprog(c, A, b)`: minimizes `c^T x` subject to `A x <= b, x >= 0` using the simplex method.",
        ),
        (
            "linprog_max",
            3,
            Kind::Linprog {
                maximise: true,
                equality: false,
            },
            "`linprog_max(c, A, b)`: maximizes `c^T x` subject to `A x <= b, x >= 0` using the simplex method.",
        ),
        (
            "linprog_eq",
            3,
            Kind::Linprog {
                maximise: false,
                equality: true,
            },
            "`linprog_eq(c, A, b)`: minimizes `c^T x` subject to `A x = b, x >= 0` using the two-phase simplex method.",
        ),
        (
            "kkt_points",
            3,
            Kind::KktPoints,
            "`kkt_points(f, constraints, vars)`: enumerates Karush-Kuhn-Tucker candidate points and multipliers for inequality-constrained optimization.",
        ),
        (
            "kkt_minimum",
            3,
            Kind::KktMinimum,
            "`kkt_minimum(f, constraints, vars)`: returns the KKT candidate point minimizing `f` subject to `constraints`.",
        ),
        (
            "is_convex",
            2,
            Kind::Convex { concave: false },
            "`is_convex(f, vars)`: tests whether `f` is convex in `vars` via Hessian positive semidefiniteness.",
        ),
        (
            "is_concave",
            2,
            Kind::Convex { concave: true },
            "`is_concave(f, vars)`: tests whether `f` is concave in `vars` via Hessian negative semidefiniteness.",
        ),
        (
            "hessian_definiteness",
            3,
            Kind::Definiteness,
            "`hessian_definiteness(f, vars, point)`: classifies the Hessian of `f` with respect to `vars` at `point` (e.g. `positive_definite`, `negative_definite`, `indefinite`).",
        ),
        (
            "qp_eq",
            4,
            Kind::QpEq,
            "`qp_eq(Q, c, A, b)`: solves the equality-constrained quadratic program `min 1/2 x^T Q x + c^T x` subject to `A x = b`.",
        ),
        (
            "legendre_transform",
            3,
            Kind::Legendre,
            "`legendre_transform(f, x, p)`: computes the Legendre-Fenchel transform `sup_x (p * x - f(x))`.",
        ),
    ] {
        let op = i.op(OpDescriptor::new(name, Arity::Fixed(arity))
            .flags(OpFlags::HEAVY)
            .cost(100)
            .doc(doc))?;
        i.kernel(
            &format!("optimize/{name}"),
            Tier::Reduce,
            Extension { op, kind },
        );
    }
    Ok(())
}

/// Sign of the constrained second variation on the tangent space of the
/// constraints: Hessian of the Lagrangian projected onto the null space of
/// the constraint Jacobian, classified by its leading minors.
pub(super) fn projected_kind(
    cx: &mut Cx<'_>,
    lagrangian: NodeId,
    constraints: &[NodeId],
    all: &[NodeId],
    solution: &[NodeId],
) -> Option<&'static str> {
    let n = all.len().checked_sub(constraints.len())?;
    let vars = all.get(..n)?;
    let at = |cx: &mut Cx<'_>, term: NodeId| -> Option<f64> {
        let point = substitute_point(cx.graph, term, all, solution);
        number(cx, point)
    };
    let mut jacobian = Vec::with_capacity(constraints.len());
    for &g in constraints {
        let mut row = Vec::with_capacity(n);
        for &v in vars {
            let d = derivative(cx.graph, g, v)?;
            row.push(at(cx, d)?);
        }
        jacobian.push(row);
    }
    let mut h = Vec::with_capacity(n);
    for &vi in vars {
        let li = derivative(cx.graph, lagrangian, vi)?;
        let mut row = Vec::with_capacity(n);
        for &vj in vars {
            let d = derivative(cx.graph, li, vj)?;
            row.push(at(cx, d)?);
        }
        h.push(row);
    }
    let basis = null_basis(&jacobian, n);
    if basis.is_empty() {
        return Some("isolated");
    }
    let d = basis.len();
    let mut reduced = vec![vec![0.0; d]; d];
    for (a, za) in basis.iter().enumerate() {
        for (b, zb) in basis.iter().enumerate() {
            let mut total = 0.0;
            for (i, hi) in h.iter().enumerate() {
                for (j, &hij) in hi.iter().enumerate() {
                    total += za[i] * hij * zb[j];
                }
            }
            reduced[a][b] = total;
        }
    }
    classify_symmetric_matrix(&reduced, false)
}

/// An orthonormal basis of the null space of the rows of `jacobian`.
fn null_basis(
    jacobian: &[Vec<f64>],
    n: usize,
) -> Vec<Vec<f64>> {
    // Row reduce, then read off the free columns.
    let mut m: Vec<Vec<f64>> = jacobian.to_vec();
    let mut pivots = Vec::new();
    let mut row = 0;
    for col in 0..n {
        if row >= m.len() {
            break;
        }
        let Some(p) = (row..m.len()).max_by(|&a, &b| m[a][col].abs().total_cmp(&m[b][col].abs()))
        else {
            break;
        };
        if m[p][col].abs() < 1e-10 {
            continue;
        }
        m.swap(p, row);
        let pivot = m[row][col];
        for value in &mut m[row] {
            *value /= pivot;
        }
        let pivot_row = m[row].clone();
        for (r, other) in m.iter_mut().enumerate() {
            if r != row {
                let factor = other[col];
                for (value, p) in other.iter_mut().zip(&pivot_row) {
                    *value -= factor * p;
                }
            }
        }
        pivots.push(col);
        row += 1;
    }
    let mut basis: Vec<Vec<f64>> = Vec::new();
    for free in (0..n).filter(|c| !pivots.contains(c)) {
        let mut v = vec![0.0; n];
        v[free] = 1.0;
        for (r, &p) in pivots.iter().enumerate() {
            v[p] = -m[r][free];
        }
        // Gram–Schmidt against the previous basis vectors.
        for b in &basis {
            let dot: f64 = v.iter().zip(b).map(|(x, y)| x * y).sum();
            for (x, y) in v.iter_mut().zip(b) {
                *x -= dot * y;
            }
        }
        let length = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if length > 1e-12 {
            basis.push(v.into_iter().map(|x| x / length).collect());
        }
    }
    basis
}

#[cfg(test)]
mod ext_tests {
    use crate::rules::optimize::optimize;
    use crate::rules::testing::simplify;

    fn run(src: &str) -> String {
        simplify(&[optimize()], src)
    }

    #[test]
    fn exact_linear_programs() {
        // max 3x + 2y, x + y <= 4, x + 3y <= 6, x, y >= 0: optimum 12 at (4, 0).
        assert_eq!(
            run("linprog_max(list(3, 2), list(list(1, 1), list(1, 3)), list(4, 6))"),
            "list(12, list(4, 0))"
        );
        // min -x - y with the same constraints: -4.
        assert_eq!(
            run("linprog(list(-1, -1), list(list(1, 1), list(1, 3)), list(4, 6))"),
            "list(-4, list(4, 0))"
        );
        // Fractional optimum.
        assert_eq!(
            run("linprog_max(list(1, 1), list(list(2, 1), list(1, 3)), list(4, 5))"),
            "list(13/5, list(7/5, 6/5))"
        );
        assert_eq!(
            run("linprog_eq(list(1, 2), list(list(1, 1)), list(3))"),
            "list(3, list(3, 0))"
        );
        // x >= 2 and x <= 1 is infeasible; -x is unbounded.
        assert_eq!(
            run("linprog(list(1), list(list(-1), list(1)), list(-2, 1))"),
            "infeasible"
        );
        assert_eq!(
            run("linprog(list(-1), list(list(-1)), list(0))"),
            "unbounded"
        );
    }

    #[test]
    fn kkt_conditions() {
        // min x^2 + y^2 subject to x + y >= 2: the point (1, 1) with multiplier 2.
        assert_eq!(
            run("kkt_points(x^2 + y^2, list(ge(2, x + y)), list(x, y))"),
            "list(list(list(0, 0), list(0), 0))"
        );
        assert_eq!(
            run("kkt_points(x^2 + y^2, list(le(2, x + y)), list(x, y))"),
            "list(list(list(1, 1), list(2), 2))"
        );
        assert_eq!(
            run("kkt_minimum(x^2 + y^2, list(le(2, x + y)), list(x, y))"),
            "list(list(1, 1), 2)"
        );
        // min (x - 2)^2 subject to x <= 1: boundary point.
        assert_eq!(
            run("kkt_minimum((x - 2)^2, list(x - 1), list(x))"),
            "list(list(1), 1)"
        );
        // Inactive constraint: the unconstrained minimum survives.
        assert_eq!(
            run("kkt_minimum((x - 2)^2, list(x - 5), list(x))"),
            "list(list(2), 0)"
        );
    }

    #[test]
    fn convexity_and_definiteness() {
        assert_eq!(run("is_convex(x^2 + y^2 + x*y, list(x, y))"), "true");
        assert_eq!(run("is_convex(x^2 - y^2, list(x, y))"), "false");
        assert_eq!(run("is_concave(-x^2 - y^2, list(x, y))"), "true");
        assert_eq!(run("is_convex(x^3, list(x))"), "false");
        assert_eq!(
            run("hessian_definiteness(x^2 + y^2, list(x, y), list(0, 0))"),
            "positive_definite"
        );
        assert_eq!(
            run("hessian_definiteness(x*y, list(x, y), list(0, 0))"),
            "indefinite"
        );
        assert_eq!(
            run("hessian_definiteness(x^2, list(x, y), list(1, 1))"),
            "positive_semidefinite"
        );
        assert_eq!(
            run("hessian_definiteness(-x^2 - y^2, list(x, y), list(1, 1))"),
            "negative_definite"
        );
    }

    #[test]
    fn quadratic_programs_and_transforms() {
        // min 1/2 (x^2 + y^2) subject to x + y = 2: (1, 1) with multiplier -1.
        assert_eq!(
            run("qp_eq(list(list(1, 0), list(0, 1)), list(0, 0), list(list(1, 1)), list(2))"),
            "list(list(1, 1), list(-1))"
        );
        assert_eq!(run("legendre_transform(x^2/2, x, p)"), "1/2*p^2");
        assert_eq!(run("legendre_transform(x^2, x, p)"), "1/4*p^2");
    }

    #[test]
    fn constrained_extrema_in_three_variables() {
        // Extremes of x + y + z on the unit sphere: +-sqrt(3), classified by the projected Hessian.
        let text =
            run("find_constrained_extrema(x + y + z, list(x^2 + y^2 + z^2 - 1), list(x, y, z))");
        assert!(
            text.contains("local_max") && text.contains("local_min"),
            "{text}"
        );
    }
}

// Numeric optimisation on the graph.
//
// | operator | value |
// |---|---|
// | `nminimize(f, list(x, ...), list(x0, ...))` | `list(list(x*, ...), f(x*))`: a local minimum by BFGS from the start point |
// | `nmaximize(f, list(x, ...), list(x0, ...))` | the same for a local maximum |
// | `nminimize_global(f, list(x, ...), list(list(lo, hi), ...))` | a global minimum over the box by differential evolution, polished by BFGS |
// | `nmaximize_global(f, list(x, ...), list(list(lo, hi), ...))` | the same for the maximum |
//
// The objective and its symbolic gradient are compiled together with the
// [current](crate::backend::current) backend (machine code under the JIT),
// so the minimiser never evaluates finite differences. Symbols other than
// the variables take their values from the bindings of the run.

use crate::kernels::optim;

/// Gradient norm at which BFGS stops.
const TOLERANCE: f64 = 1e-12;
const MAX_ITERATIONS: usize = 2_000;

fn install_numeric(i: &mut Installer<'_>) -> Result<(), RuleError> {
    let heavy = |name: &str, doc: &str| {
        OpDescriptor::new(name, Arity::Fixed(3))
            .flags(OpFlags::HEAVY)
            .cost(100)
            .doc(doc)
    };
    for (name, sign, global, doc) in [
        (
            "nminimize",
            1.0,
            false,
            "`nminimize(f, vars, start)`: numerically minimizes `f(vars)` from initial point `start` using BFGS with compiled gradient.",
        ),
        (
            "nmaximize",
            -1.0,
            false,
            "`nmaximize(f, vars, start)`: numerically maximizes `f(vars)` from initial point `start` using BFGS with compiled gradient.",
        ),
        (
            "nminimize_global",
            1.0,
            true,
            "`nminimize_global(f, vars, bounds)`: numerically finds the global minimum of `f(vars)` over box `bounds`.",
        ),
        (
            "nmaximize_global",
            -1.0,
            true,
            "`nmaximize_global(f, vars, bounds)`: numerically finds the global maximum of `f(vars)` over box `bounds`.",
        ),
    ] {
        let op = i.op(heavy(name, doc))?;
        i.kernel(
            &format!("optimize/{name}"),
            Tier::Reduce,
            Minimize { op, sign, global },
        );
    }
    Ok(())
}

struct Minimize {
    op: OpId,
    /// `1` to minimise, `-1` to maximise.
    sign: f64,
    global: bool,
}

impl Kernel for Minimize {
    fn ops(&self) -> Vec<OpId> {
        vec![self.op]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let &[f, vars, start] = cx.graph.children(node) else {
            return Outcome::Pass;
        };
        match self.minimize(cx, f, vars, start) {
            | Ok(Some(reduced)) => {
                cx.graph.clear_domain_error(node);
                Outcome::Equal(reduced)
            },
            | Ok(None) => {
                cx.graph.clear_domain_error(node);
                Outcome::Pass
            },
            | Err(message) => {
                cx.graph.record_domain_error(node, message);
                Outcome::Pass
            },
        }
    }

    fn revisit(&self) -> bool {
        // The objective or the start point may simplify to something
        // evaluable later.
        true
    }
}

/// Bounds of a box `list(list(lo, hi), ...)`.
#[allow(clippy::single_call_fn, reason = "factored helper for readability")]
fn bounds(
    cx: &mut Cx<'_>,
    node: NodeId,
    dimension: usize,
) -> Result<Option<Vec<(f64, f64)>>, String> {
    let Some(items) = list_items(cx.graph, node) else {
        return Ok(None);
    };
    if items.len() != dimension {
        return Ok(None);
    }
    let mut out = Vec::with_capacity(items.len());
    for item in items {
        let Some(pair) = list_items(cx.graph, item) else {
            return Ok(None);
        };
        let &[lo, hi] = pair.as_slice() else {
            return Ok(None);
        };
        let (Some(lo), Some(hi)) = (value(cx, lo)?, value(cx, hi)?) else {
            return Ok(None);
        };
        if lo >= hi {
            return Err(format!(
                "lower bound ({lo}) must be strictly less than upper bound ({hi})"
            ));
        }
        out.push((lo, hi));
    }
    Ok(Some(out))
}

fn value(
    cx: &mut Cx<'_>,
    node: NodeId,
) -> Result<Option<f64>, String> {
    let Some(term) = best(cx.graph, node) else {
        return Ok(None);
    };
    let Some(v) = cx.graph.eval(term, cx.env) else {
        return Ok(None);
    };
    if !v.is_finite() {
        return Err(format!("non-finite numeric value `{v}`"));
    }
    Ok(Some(v))
}

impl Minimize {
    fn minimize(
        &self,
        cx: &mut Cx<'_>,
        f: NodeId,
        vars: NodeId,
        start: NodeId,
    ) -> Result<Option<NodeId>, String> {
        let Some(vars) = list_items(cx.graph, vars) else {
            return Ok(None);
        };
        let Some(symbols) = vars
            .iter()
            .map(|&v| cx.graph.symbol_of(v))
            .collect::<Option<Vec<SymbolId>>>()
        else {
            return Ok(None);
        };
        if symbols.is_empty() {
            return Ok(None);
        }
        let Some(objective) = best(cx.graph, f) else {
            return Ok(None);
        };
        // Every other free symbol must be bound.
        let bindings: Vec<(SymbolId, f64)> = cx
            .env
            .bindings()
            .iter()
            .copied()
            .filter(|(s, _)| !symbols.contains(s))
            .collect();
        let free = cx.graph.free_symbols(cx.graph.find(objective)).to_vec();
        if free
            .iter()
            .any(|s| !symbols.contains(s) && !bindings.iter().any(|(b, _)| b == s))
        {
            return Ok(None);
        }
        let mut roots = vec![objective];
        for &x in &vars {
            let Some(partial) = derivative(cx.graph, objective, x) else {
                return Ok(None);
            };
            let partial = cx.simplify(partial);
            let Some(simplified) = best(cx.graph, partial) else {
                return Ok(None);
            };
            roots.push(simplified);
        }
        let params: Vec<SymbolId> = bindings.iter().map(|(s, _)| *s).collect();
        let values: Vec<f64> = bindings.iter().map(|(_, v)| *v).collect();
        let Ok(compiled) =
            crate::backend::current().compile_multi(cx.graph, &roots, &symbols, &params)
        else {
            return Ok(None);
        };
        let n = symbols.len();
        let sign = self.sign;
        let run = |x: &[f64]| {
            let mut out = vec![0.0; n.saturating_add(1)];
            compiled.eval(x, &values, &mut out);
            out
        };
        let objective = |x: &[f64]| run(x).first().map_or(f64::NAN, |v| sign * v);
        let gradient = |x: &[f64]| {
            run(x)
                .iter()
                .skip(1)
                .map(|g| sign * g)
                .collect::<Vec<f64>>()
        };
        let mut box_bounds: Option<Vec<(f64, f64)>> = None;
        let x0 = if self.global {
            let Some(b) = bounds(cx, start, n)? else {
                return Ok(None);
            };
            let guarded = |x: &[f64]| {
                let v = objective(x);
                if v.is_finite() {
                    v
                } else {
                    f64::INFINITY
                }
            };
            let population = 15_usize.saturating_mul(n).max(20);
            let de = optim::differential_evolution(guarded, &b, population, 300, 0x5eed).x;
            box_bounds = Some(b);
            de
        } else {
            let Some(items) = list_items(cx.graph, start) else {
                return Ok(None);
            };
            if items.len() != n {
                return Ok(None);
            }
            let mut x0 = Vec::with_capacity(items.len());
            let mut missing = false;
            for item in items {
                match value(cx, item)? {
                    | Some(v) => x0.push(v),
                    | None => missing = true,
                }
            }
            if missing {
                return Ok(None);
            }
            x0
        };
        let at_start = run(&x0);
        let raw_f0 = at_start.first().copied().unwrap_or(f64::NAN);
        if !raw_f0.is_finite() {
            let location = if self.global {
                "across bounds"
            } else {
                "at start point"
            };
            return Err(format!("objective is not finite {location} ({raw_f0})"));
        }
        if !self.global
            && at_start
                .get(1..)
                .is_some_and(|grad| grad.iter().any(|g| !g.is_finite()))
        {
            return Err("gradient is not finite at start point".to_owned());
        }
        let result = box_bounds.as_ref().map_or_else(
            || optim::bfgs(objective, Some(&gradient), &x0, TOLERANCE, MAX_ITERATIONS),
            |b| {
                let (lower, upper): (Vec<f64>, Vec<f64>) = b.iter().copied().unzip();
                optim::lbfgs_b(
                    objective,
                    Some(&gradient),
                    &x0,
                    &lower,
                    &upper,
                    10,
                    TOLERANCE,
                    MAX_ITERATIONS,
                )
            },
        );
        let fx = sign * result.fx;
        if !fx.is_finite() || result.x.iter().any(|v| !v.is_finite()) {
            return Err("optimization did not converge to a finite point and value".to_owned());
        }
        if box_bounds.is_none() && (fx.abs() > 1e60 || result.x.iter().any(|v| v.abs() > 1e30)) {
            return Err("optimization diverged: objective appears unbounded".to_owned());
        }
        let point: Vec<NodeId> = result.x.iter().map(|&v| cx.graph.float(v)).collect();
        let point = cx.graph.node(core::LIST, &point);
        let fx = cx.graph.float(fx);
        Ok(Some(cx.graph.node(core::LIST, &[point, fx])))
    }
}

#[cfg(test)]
mod numeric_tests {
    use crate::rules::optimize::optimize;
    use crate::rules::standard;
    use crate::rules::testing::reduce_with;
    use crate::rules::testing::simplify;

    /// The numbers in a result string.
    fn numbers(s: &str) -> Vec<f64> {
        s.split(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e'))
            .filter_map(|t| t.parse().ok())
            .collect()
    }

    #[test]
    fn local_minimum_of_rosenbrock() {
        let out = simplify(
            &[optimize()],
            "nminimize((1 - x)^2 + 100*(y - x^2)^2, list(x, y), list(-1.2, 1))",
        );
        let v = numbers(&out);
        assert!(v.len() == 3, "{out}");
        assert!(
            (v[0] - 1.0).abs() < 1e-6 && (v[1] - 1.0).abs() < 1e-6 && v[2].abs() < 1e-10,
            "{out}"
        );
    }

    #[test]
    fn maximum_and_special_functions() {
        // x*exp(-x^2) peaks at 1/sqrt(2).
        let out = simplify(&standard(), "nmaximize(x*exp(-x^2), list(x), list(0.3))");
        let v = numbers(&out);
        assert!(
            (v[0] - std::f64::consts::FRAC_1_SQRT_2).abs() < 1e-8,
            "{out}"
        );
        // lgamma has its minimum at x = 1.4616321449683623.
        let out = simplify(&standard(), "nminimize(lgamma(x), list(x), list(2))");
        let v = numbers(&out);
        assert!((v[0] - 1.461_632_144_968_362_3).abs() < 1e-7, "{out}");
    }

    #[test]
    fn global_minimum_of_a_multimodal_function() {
        // Rastrigin in two dimensions: global minimum 0 at the origin among
        // many local minima.
        let out = simplify(
            &standard(),
            "nminimize_global(20 + x^2 + y^2 - 10*cos(2*pi*x) - 10*cos(2*pi*y), list(x, y), list(list(-5, 5), list(-5, 5)))",
        );
        let v = numbers(&out);
        assert!(
            v.len() == 3 && v[0].abs() < 1e-6 && v[1].abs() < 1e-6 && v[2].abs() < 1e-9,
            "{out}"
        );
    }

    #[test]
    fn unbound_parameters_leave_the_request() {
        let (out, reduced) =
            reduce_with(&[optimize()], "nminimize((x - a)^2, list(x), list(0))", &[]);
        assert!(!reduced && out.starts_with("nminimize("), "{out}");
    }

    #[test]
    fn non_finite_initial_objective_errors_in_compute() {
        use crate::api::ComputeError;
        use crate::api::Config;
        use crate::api::Session;

        let s = Session::new();
        let cfg = Config::new();
        for bad in [
            "nminimize(ln(x), list(x), list(-1))",
            "nminimize(sqrt(x), list(x), list(-1))",
            "nminimize(asin(x), list(x), list(2))",
            "nmaximize(ln(x), list(x), list(-1))",
            "nminimize(ln(x), list(x), list(0))",
            "nminimize(1/x, list(x), list(0))",
            "nminimize(abs(x - 1) + (x - 2)^2, list(x), list(1))",
            "nminimize(ln(x), list(x), list(ln(-1)))",
        ] {
            let term = s
                .parse(bad)
                .unwrap_or_else(|e| panic!("parse `{bad}`: {e}"));
            let err = match s.compute(term, &cfg) {
                | Err(err) => err,
                | Ok(ans) => panic!("expected domain error for `{bad}`, got {}", ans.term),
            };
            assert!(
                matches!(&err, ComputeError::Domain(_)),
                "expected Domain error for `{bad}`, got {err:?}"
            );
            assert!(
                err.to_string()
                    .contains("outside the domain of the operator"),
                "unexpected message for `{bad}`: {err}"
            );
        }

        let valid = s
            .parse("nminimize(ln(x), list(x), list(1))")
            .unwrap_or_else(|e| panic!("parse valid: {e}"));
        let ans = s
            .compute(valid, &cfg)
            .unwrap_or_else(|e| panic!("valid run failed: {e}"));
        assert!(ans.reduced, "expected valid log(x) from 1 to reduce");

        let symbolic = s
            .parse("nminimize((x - a)^2, list(x), list(0))")
            .unwrap_or_else(|e| panic!("parse symbolic: {e}"));
        let sym_ans = s
            .compute(symbolic, &cfg)
            .unwrap_or_else(|e| panic!("symbolic run failed: {e}"));
        assert!(!sym_ans.reduced);
    }

    #[test]
    fn global_optimization_respects_box_bounds() {
        let out = simplify(
            &standard(),
            "nminimize_global(x^2, list(x), list(list(2, 3)))",
        );
        let n = numbers(&out);
        assert_eq!(n.len(), 2, "{out}");
        assert!(
            (n[0] - 2.0).abs() < 1e-6 && (n[1] - 4.0).abs() < 1e-6,
            "{out}"
        );

        let out = simplify(
            &standard(),
            "nminimize_global((x - 5)^2, list(x), list(list(0, 1)))",
        );
        let n = numbers(&out);
        assert_eq!(n.len(), 2, "{out}");
        assert!(
            (n[0] - 1.0).abs() < 1e-6 && (n[1] - 16.0).abs() < 1e-6,
            "{out}"
        );

        let out = simplify(
            &standard(),
            "nmaximize_global(-(x - 5)^2, list(x), list(list(0, 1)))",
        );
        let n = numbers(&out);
        assert_eq!(n.len(), 2, "{out}");
        assert!(
            (n[0] - 1.0).abs() < 1e-6 && (n[1] + 16.0).abs() < 1e-6,
            "{out}"
        );

        let out = simplify(
            &standard(),
            "nminimize_global(x, list(x), list(list(2, 3)))",
        );
        let n = numbers(&out);
        assert_eq!(n.len(), 2, "{out}");
        assert!(
            (n[0] - 2.0).abs() < 1e-6 && (n[1] - 2.0).abs() < 1e-6,
            "{out}"
        );
    }

    #[test]
    fn unbounded_local_optimization_errors() {
        use crate::api::ComputeError;
        use crate::api::Config;
        use crate::api::Session;

        let s = Session::new();
        let cfg = Config::new();
        for unbounded in [
            "nminimize(-x^2, list(x), list(1))",
            "nminimize(x^3, list(x), list(1))",
            "nmaximize(x^2, list(x), list(1))",
        ] {
            let term = s
                .parse(unbounded)
                .unwrap_or_else(|e| panic!("parse `{unbounded}`: {e}"));
            let err = match s.compute(term, &cfg) {
                | Err(err) => err,
                | Ok(ans) => panic!("expected error for `{unbounded}`, got {}", ans.term),
            };
            assert!(
                matches!(&err, ComputeError::Domain(_)),
                "expected Domain error for `{unbounded}`, got {err:?}"
            );
        }
    }

    #[test]
    fn global_optimization_invalid_or_out_of_domain_bounds_errors() {
        use crate::api::ComputeError;
        use crate::api::Config;
        use crate::api::Session;

        let s = Session::new();
        let cfg = Config::new();
        for bad in [
            "nminimize_global(ln(x), list(x), list(list(-5, -1)))",
            "nmaximize_global(ln(x), list(x), list(list(-5, -1)))",
            "nminimize_global(x^2, list(x), list(list(5, 1)))",
        ] {
            let term = s
                .parse(bad)
                .unwrap_or_else(|e| panic!("parse `{bad}`: {e}"));
            let err = match s.compute(term, &cfg) {
                | Err(err) => err,
                | Ok(ans) => panic!("expected domain error for `{bad}`, got {}", ans.term),
            };
            assert!(
                matches!(err, ComputeError::Domain(_)),
                "expected Domain error for `{bad}`, got {err:?}"
            );
        }

        let boundary = s
            .parse("nminimize_global(sqrt(x), list(x), list(list(0, 4)))")
            .unwrap_or_else(|e| panic!("parse boundary global: {e}"));
        let ans = s
            .compute(boundary, &cfg)
            .unwrap_or_else(|e| panic!("valid boundary global failed: {e}"));
        assert!(ans.reduced, "expected boundary global sqrt(x) to reduce");
    }

    #[test]
    fn egraph_revisit_and_dead_branch_domain_error_handling() {
        use crate::api::ComputeError;
        use crate::api::Config;
        use crate::api::Session;

        let s = Session::new();
        let cfg = Config::new();

        // Surviving domain error inside a larger unreduced expression still fails.
        let nested = s
            .parse("1 + nminimize(ln(x), list(x), list(-1))")
            .unwrap_or_else(|e| panic!("parse nested: {e}"));
        assert!(matches!(
            s.compute(nested, &cfg),
            Err(ComputeError::Domain(_))
        ));

        // Dead branch eliminated by Normalize (`0 * ?a => 0`) must not fail.
        let dead = s
            .parse("0 * nminimize(ln(x), list(x), list(-1))")
            .unwrap_or_else(|e| panic!("parse dead branch: {e}"));
        let dead_ans = s
            .compute(dead, &cfg)
            .unwrap_or_else(|e| panic!("dead branch failed: {e}"));
        assert!(dead_ans.reduced);
        assert_eq!(dead_ans.value, Some(0.0));

        // Objective / start terms that fail iter 0 Reduce before Normalize folds `0 * ln(-1)`
        // must succeed on iter 1 revisit rather than aborting prematurely.
        for deferred in [
            "nminimize(ln(x + 0 * ln(-1)), list(x), list(1))",
            "nminimize(ln(x), list(x), list(1 + 0 * ln(-1)))",
        ] {
            let term = s
                .parse(deferred)
                .unwrap_or_else(|e| panic!("parse `{deferred}`: {e}"));
            let ans = s
                .compute(term, &cfg)
                .unwrap_or_else(|e| panic!("deferred `{deferred}` failed: {e}"));
            assert!(ans.reduced, "expected `{deferred}` to reduce");
        }
    }
}
