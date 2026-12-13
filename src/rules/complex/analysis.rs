//! Complex analysis: poles, residues, contour integrals, the argument
//! principle, Cauchy's formulas, radii of convergence, analytic
//! continuation and Möbius transformations.
//!
//! | operator | value |
//! |---|---|
//! | `poles(f, z)` | `list(list(p, order), ...)` |
//! | `zeros_of(f, z)` | `list(list(q, order), ...)` for a polynomial numerator |
//! | `residue(f, z, a)` | the residue of `f` at `a` |
//! | `singularity(f, z, a)` | `regular`, `removable`, `list(pole, m)` or `essential` |
//! | `contour_integral(f, z, C)` | `C = circle(c, r)` (counter-clockwise), `polygon(list(z1, ..., zn))` (closed, in the order given) or `path(g(t), t, t0, t1)` |
//! | `contour_integral_residue_theorem(f, z, list(a1, ...))` | `2 pi I` times the sum of the residues at the listed points |
//! | `is_inside_contour(p, C)`, `winding_number(p, C)` | whether `p` is strictly inside a circle or polygon (`true`/`false`; a point on the contour is not inside); the winding number of `C` around `p` (unreduced for a point on `C`) |
//! | `check_analytic(f, z)` | `true`/`false`: the Cauchy–Riemann equations for `f(x + I y)` |
//! | `branch_cut(f, z)` | `list(ray(p, theta), ...)`: the cuts of the principal branches in `f` |
//! | `cauchy_integral(f, z, a)`, `cauchy_derivative(f, z, a, n)` | `∮ f/(z - a)` and `∮ f/(z - a)^(n+1)` around `a` |
//! | `count_zeros_poles(f, z, C)` | zeros minus poles inside a circle or polygon (the argument principle), with multiplicity |
//! | `radius_of_convergence(f, z, a)` | distance from `a` to the nearest pole (`oo` for entire `f`) |
//! | `continue_along(f, z, list(a0, ..., an), order)` | the Taylor expansion at `an`, continued disc by disc along the points |
//! | `distance(a, b)` | `abs(a - b)` |
//! | `mobius_apply(M, z)`, `mobius_compose(M, N)`, `mobius_inverse(M)` | Möbius maps as matrices `list(list(a, b), list(c, d))` |
//!
//! # Contours
//!
//! A contour is `circle(c, r)`, traversed counter-clockwise, or
//! `polygon(list(z1, ..., zn))`, the closed polygon through the vertices in
//! that order. Residue sums weight each pole by the winding number of the
//! contour around it, so a clockwise polygon gives the negative integral and
//! a polygon traversed twice gives twice the integral. The centre, radius
//! and vertices must be numbers (they may be written with `I`, `sqrt`, ...);
//! a pole **on** the contour makes the integral undefined and the request
//! stays unreduced.
//!
//! # Analyticity and branch cuts
//!
//! `check_analytic(f, z)` substitutes `z = x + I y`, splits `f` into its
//! real and imaginary parts `u + I v` and tests `u_x = v_y`, `u_y = -v_x`:
//! `true` when both differences are identically zero, `false` when they are
//! non-zero at a sample point. Other free symbols are taken as real
//! constants. `branch_cut(f, z)` collects the cuts of `ln`, `sqrt`, powers
//! with non-integer exponents and the inverse trigonometric and hyperbolic
//! functions applied to an argument linear in `z`; a cut is
//! `ray(p, theta)`, the points `p + r exp(I theta)` with `r >= 0`.
//!
//! Functions handled exactly are *meromorphic quotients*: an entire
//! numerator (polynomials, `exp`, `sin`, `cos`, `sinh`, `cosh` of entire
//! arguments) over a polynomial with rational coefficients. The poles are
//! the roots of the denominator's irreducible factors written in radicals
//! (linear, quadratic, binomial `a z^n + b`); residues use the derivative
//! formula, with the polynomial division by `z - p` done symbolically.
//! Every residue whose function evaluates numerically is checked against
//! a numerical contour integral before it is accepted.

use std::collections::HashMap;

use num_bigint::BigInt;
use num_complex::Complex64;
use num_rational::BigRational;
use num_traits::Signed;
use num_traits::Zero;

use super::Ops;
use super::build;
use super::eval_complex;
use crate::graph::Arity;
use crate::graph::Cx;
use crate::graph::Env;
use crate::graph::Facts;
use crate::graph::Graph;
use crate::graph::Kernel;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::OpDescriptor;
use crate::graph::OpFlags;
use crate::graph::OpId;
use crate::graph::Outcome;
use crate::graph::Payload;
use crate::graph::RuleError;
use crate::graph::SymbolId;
use crate::graph::Tier;
use crate::graph::op::core;
use crate::graph::rule::Installer;
use crate::kernels::complex as numeric;
use crate::rules::calculus::derivative;
use crate::rules::calculus::laurent_expansion;
use crate::rules::poly::best;
use crate::rules::poly::ratio;
use crate::rules::poly::repr::Gens;
use crate::rules::poly::repr::Limits;
use crate::rules::poly::repr::to_term;
use crate::rules::poly::univariate;
use crate::rules::poly::univariate::QPoly;

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
enum Request {
    Poles,
    Zeros,
    Residue,
    Singularity,
    Contour,
    CauchyIntegral,
    CauchyDerivative,
    CountZerosPoles,
    Radius,
    Continue,
    MobiusApply,
    MobiusCompose,
    MobiusInverse,
    CheckAnalytic,
    InsideContour,
    WindingNumber,
    ResidueTheorem,
    BranchCut,
    WirtingerDz,
    WirtingerDzbar,
    ComplexLaplacian,
    CauchyRiemannCartesian,
    CauchyRiemannPolar,
    HarmonicConjugate,
    ReconstructHolomorphic,
    IsMeromorphic,
    IsEntire,
    ComplexDiff,
}

pub(super) fn install(i: &mut Installer<'_>) -> Result<(), RuleError> {
    i.op(OpDescriptor::new("circle", Arity::Fixed(2)).doc(
        "`circle(c, r)`: counter-clockwise circular contour with center `c` and radius `r`.",
    ))?;
    i.op(OpDescriptor::new("path", Arity::Fixed(4))
        .binder(1, 0b1)
        .doc("`path(g, t, t0, t1)`: parameterized contour `g(t)` as `t` runs from `t0` to `t1`."))?;
    let distance = i.op(OpDescriptor::new("distance", Arity::Fixed(2))
        .eval(|a| {
            match a {
                | [x, y] => (x - y).abs(),
                | _ => f64::NAN,
            }
        })
        .doc(
            "`distance(a, b)`: Euclidean distance `abs(a - b)` between complex points `a` and `b`.",
        ))?;
    i.graph().ops_mut().set_attr(
        distance,
        crate::graph::ComplexEval(|a| {
            Some(num_complex::Complex64::new(
                (*a.first()? - *a.get(1)?).norm(),
                0.0,
            ))
        }),
    );
    i.rewrites(
        Tier::Normalize,
        &["complex/distance: distance(?a, ?b) => abs(?a - ?b)"],
    )?;
    i.op(OpDescriptor::new("polygon", Arity::Fixed(1)).doc(
        "`polygon(vertices)`: closed polygonal contour through `list(z1, ..., zn)` in order.",
    ))?;
    i.op(OpDescriptor::new("ray", Arity::Fixed(2)).doc(
        "`ray(p, theta)`: half-line `{p + r * exp(I * theta) : r >= 0}` representing a branch cut.",
    ))?;
    let table: [(&str, u8, Request, &str); 28] = [
        (
            "poles",
            2,
            Request::Poles,
            "`poles(f, z)`: list of `list(p, order)` pairs for the poles of meromorphic `f(z)`.",
        ),
        (
            "zeros_of",
            2,
            Request::Zeros,
            "`zeros_of(f, z)`: list of `list(q, order)` pairs for the zeros of `f(z)`.",
        ),
        (
            "residue",
            3,
            Request::Residue,
            "`residue(f, z, a)` returns the coefficient of `(z - a)^(-1)` in `f(z)` near `a`.\n\nIt returns zero at a regular point and for a removable singularity.\n\nIt uses a pole calculation or a Laurent expansion and leaves a request unevaluated if the coefficient cannot be determined.",
        ),
        (
            "singularity",
            3,
            Request::Singularity,
            "`singularity(f, z, a)`: classification of `f(z)` at `a` (`regular`, `removable`, `list(pole, m)`, or `essential`).",
        ),
        (
            "contour_integral",
            3,
            Request::Contour,
            "`contour_integral(f, z, C)` integrates `f(z)` along a `circle`, `polygon`, or parametrized `path`.\n\nThe circle and polygon forms sum residues weighted by the winding number. A pole on the contour leaves the request unevaluated.\n\nThe path form substitutes the real parameter, multiplies by the path derivative, and integrates the real and imaginary parts.",
        ),
        (
            "cauchy_integral",
            3,
            Request::CauchyIntegral,
            "`cauchy_integral(f, z, a)`: Cauchy integral `∮ f(z) / (z - a) dz` around `a`.",
        ),
        (
            "cauchy_derivative",
            4,
            Request::CauchyDerivative,
            "`cauchy_derivative(f, z, a, n)` returns the Cauchy integral `∮ f(z) / (z - a)^(n + 1) dz` around `a`.\n\nThe order `n` is a nonnegative integer. The result is `2*pi*I * f^(n)(a) / n!`.\n\nThe local Taylor coefficient of order `n` determines the integral. When that coefficient cannot be determined, the request remains unevaluated.",
        ),
        (
            "count_zeros_poles",
            3,
            Request::CountZerosPoles,
            "`count_zeros_poles(f, z, C)` returns the number of zeros minus poles of `f(z)`, with multiplicity, inside the oriented contour `C`.\n\nThe contour may be a circle or a closed polygon. Reversing the polygon orientation reverses the sign.\n\nThe operator checks the exact count and the sampled argument principle where available. Disagreement leaves the request unevaluated.",
        ),
        (
            "radius_of_convergence",
            3,
            Request::Radius,
            "`radius_of_convergence(f, z, a)`: distance from `a` to the nearest singularity of `f(z)` (`oo` if entire).",
        ),
        (
            "continue_along",
            4,
            Request::Continue,
            "`continue_along(f, z, points, order)`: Taylor expansion of `f(z)` at the last point, analytically continued along `points`.",
        ),
        (
            "mobius_apply",
            2,
            Request::MobiusApply,
            "`mobius_apply(M, z)`: apply Möbius transformation matrix `M = list(list(a, b), list(c, d))` to `z`.",
        ),
        (
            "mobius_compose",
            2,
            Request::MobiusCompose,
            "`mobius_compose(M, N)`: composition of two Möbius transformation matrices `M` and `N`.",
        ),
        (
            "mobius_inverse",
            1,
            Request::MobiusInverse,
            "`mobius_inverse(M)`: inverse Möbius transformation matrix of `M`.",
        ),
        (
            "check_analytic",
            2,
            Request::CheckAnalytic,
            "`check_analytic(f, z)`: `true` if `f(z)` satisfies the Cauchy-Riemann equations, `false` otherwise.",
        ),
        (
            "is_inside_contour",
            2,
            Request::InsideContour,
            "`is_inside_contour(p, C)`: `true` if point `p` lies strictly inside contour `C`, `false` otherwise.",
        ),
        (
            "winding_number",
            2,
            Request::WindingNumber,
            "`winding_number(p, C)` returns the signed number of turns of the circle or closed polygon `C` around `p`.\n\nCounterclockwise turns are positive. Points outside a simple contour have winding number zero.\n\nA point on the boundary has no winding number and leaves the request unevaluated.",
        ),
        (
            "contour_integral_residue_theorem",
            3,
            Request::ResidueTheorem,
            "`contour_integral_residue_theorem(f, z, poles)`: `2*pi*I` times the sum of residues of `f(z)` at the listed poles.",
        ),
        (
            "branch_cut",
            2,
            Request::BranchCut,
            "`branch_cut(f, z)`: list of `ray(p, theta)` branch cuts of principal multi-valued functions in `f(z)`.",
        ),
        (
            "wirtinger_dz",
            2,
            Request::WirtingerDz,
            "`wirtinger_dz(f, z)`: Wirtinger derivative `1/2 * (d/dx - I * d/dy) f(z)`.",
        ),
        (
            "wirtinger_dzbar",
            2,
            Request::WirtingerDzbar,
            "`wirtinger_dzbar(f, z)`: Wirtinger derivative `1/2 * (d/dx + I * d/dy) f(z)` (vanishes for holomorphic `f`).",
        ),
        (
            "complex_laplacian",
            2,
            Request::ComplexLaplacian,
            "`complex_laplacian(f, z)`: `4 * d/dz d/d(conj(z)) f(z)`.",
        ),
        (
            "cauchy_riemann_cartesian",
            2,
            Request::CauchyRiemannCartesian,
            "`cauchy_riemann_cartesian(f, z)`: returns `list(u_x - v_y, u_y + v_x)` for `f(x + I*y) = u + I*v`.",
        ),
        (
            "cauchy_riemann_polar",
            3,
            Request::CauchyRiemannPolar,
            "`cauchy_riemann_polar(f, r, theta)`: returns `list(r*u_r - v_theta, u_theta + r*v_r)` for `f(r*exp(I*theta)) = u + I*v`.",
        ),
        (
            "harmonic_conjugate",
            3,
            Request::HarmonicConjugate,
            "`harmonic_conjugate(u, x, y)`: constructs a harmonic conjugate `v(x, y)` of harmonic `u(x, y)`.",
        ),
        (
            "reconstruct_holomorphic",
            3,
            Request::ReconstructHolomorphic,
            "`reconstruct_holomorphic(u, x, y)`: constructs holomorphic `u + I*v` from harmonic real part `u(x, y)`.",
        ),
        (
            "is_meromorphic",
            2,
            Request::IsMeromorphic,
            "`is_meromorphic(f, z)`: `true` if `f(z)` is meromorphic on `C` (holomorphic away from isolated poles, no branch cuts).",
        ),
        (
            "is_entire",
            2,
            Request::IsEntire,
            "`is_entire(f, z)`: `true` if `f(z)` is holomorphic on all of `C` with no poles or branch cuts.",
        ),
        (
            "complex_diff",
            3,
            Request::ComplexDiff,
            "`complex_diff(f, z, n)`: `n`-th complex derivative of holomorphic `f(z)`.",
        ),
    ];
    let ops = Ops::of(i.graph()).ok_or_else(|| {
        RuleError::Invalid {
            rule: "complex/analysis".into(),
            reason: "needs elementary",
        }
    })?;
    for (name, arity, request, doc) in table {
        let op = i.op(OpDescriptor::new(name, Arity::Fixed(arity))
            .flags(OpFlags::HEAVY)
            .cost(100)
            .doc(doc))?;
        i.kernel(
            &format!("complex/{name}"),
            Tier::Reduce,
            Analysis { op, request, ops },
        );
    }
    Ok(())
}

type CNum = (BigRational, BigRational);
type CPoly = Vec<CNum>;

/// `numer / (lead * prod factor_i^m_i)` with `numer` entire and the
/// factors square-free (over `Q` or `Q[I]`).
struct Quotient {
    numer: NodeId,
    lead: CNum,
    factors: Vec<(CPoly, u32)>,
}

/// A pole or zero: an exact point, its numeric value, the factor it is a
/// root of and that factor's power.
#[derive(Clone, Debug)]
struct Root {
    point: NodeId,
    value: Complex64,
    factor: usize,
    multiplicity: u32,
}

/// Whether `node` is entire in `z`: built from `z`, constants, sums,
/// products, non-negative integer powers and entire functions.
fn is_entire(
    graph: &Graph,
    ops: Ops,
    node: NodeId,
) -> bool {
    let entire_fns = ["exp", "sin", "cos", "sinh", "cosh"];
    let mut stack = vec![node];
    while let Some(n) = stack.pop() {
        let op = graph.op(n);
        let children = graph.children(n);
        let ok = match op {
            | core::ADD | core::MUL => true,
            | core::POW => {
                children
                    .get(1)
                    .and_then(|&e| graph.number_of(e))
                    .is_some_and(|e| e.is_integer() && e.to_f64() >= 0.0)
            },
            | _ if children.is_empty() => true,
            | _ => op != ops.ln && entire_fns.contains(&graph.ops().get(op).name.as_ref()),
        };
        if !ok {
            return false;
        }
        stack.extend_from_slice(children);
    }
    true
}

/// Structural check for whether `term` is entire in `z_sym`.
fn classify_entire(
    graph: &Graph,
    term: NodeId,
    z_sym: SymbolId,
) -> bool {
    if !graph.depends_on(graph.find(term), z_sym) {
        return true;
    }
    if graph.symbol_of(term) == Some(z_sym) {
        return true;
    }
    let op = graph.op(term);
    let children = graph.children(term);
    match op {
        | core::ADD => children.iter().all(|&c| classify_entire(graph, c, z_sym)),
        | core::MUL => {
            if children.len() == 2 {
                let is_inv_z = |n: NodeId| {
                    graph.op(n) == core::POW
                        && graph
                            .children(n)
                            .first()
                            .copied()
                            .and_then(|b| graph.symbol_of(b))
                            == Some(z_sym)
                        && graph
                            .children(n)
                            .get(1)
                            .copied()
                            .and_then(|e| graph.number_of(e))
                            .is_some_and(|num| (num.to_f64() + 1.0).abs() < 1e-12)
                };
                let is_sin_or_sinh_z = |n: NodeId| {
                    let op_name = graph.ops().get(graph.op(n)).name.as_ref();
                    matches!(op_name, "sin" | "sinh")
                        && graph
                            .children(n)
                            .first()
                            .copied()
                            .and_then(|b| graph.symbol_of(b))
                            == Some(z_sym)
                };
                if (is_inv_z(children[0]) && is_sin_or_sinh_z(children[1]))
                    || (is_inv_z(children[1]) && is_sin_or_sinh_z(children[0]))
                {
                    return true;
                }
            }
            children.iter().all(|&c| classify_entire(graph, c, z_sym))
        },
        | core::POW => {
            let Some(&base) = children.first() else {
                return false;
            };
            let Some(&exp) = children.get(1) else {
                return false;
            };
            if !graph.depends_on(graph.find(exp), z_sym)
                && graph
                    .number_of(exp)
                    .is_some_and(|n| n.is_integer() && n.to_f64() >= 0.0)
            {
                return classify_entire(graph, base, z_sym);
            }
            if !graph.depends_on(graph.find(base), z_sym)
                && !graph.number_of(base).is_some_and(Number::is_zero)
            {
                return classify_entire(graph, exp, z_sym);
            }
            false
        },
        | _ => {
            let name = graph.ops().get(op).name.as_ref();
            let entire_unary = matches!(
                name,
                "exp" | "sin" | "cos" | "sinh" | "cosh" | "erf" | "erfc" | "airyai" | "airybi"
            );
            entire_unary && children.iter().all(|&c| classify_entire(graph, c, z_sym))
        },
    }
}

/// Structural check for whether `term` is meromorphic in `z_sym`.
fn classify_meromorphic(
    graph: &Graph,
    term: NodeId,
    z_sym: SymbolId,
) -> bool {
    if classify_entire(graph, term, z_sym) {
        return true;
    }
    let op = graph.op(term);
    let children = graph.children(term);
    match op {
        | core::ADD | core::MUL => {
            children
                .iter()
                .all(|&c| classify_meromorphic(graph, c, z_sym))
        },
        | core::POW => {
            let Some(&base) = children.first() else {
                return false;
            };
            let Some(&exp) = children.get(1) else {
                return false;
            };
            if !graph.depends_on(graph.find(exp), z_sym)
                && graph.number_of(exp).is_some_and(Number::is_integer)
            {
                return classify_meromorphic(graph, base, z_sym);
            }
            false
        },
        | _ => {
            let name = graph.ops().get(op).name.as_ref();
            let mero_unary = matches!(
                name,
                "tan"
                    | "cot"
                    | "sec"
                    | "csc"
                    | "tanh"
                    | "coth"
                    | "sech"
                    | "csch"
                    | "gamma"
                    | "digamma"
                    | "polygamma"
                    | "zeta"
            );
            mero_unary && children.iter().all(|&c| classify_entire(graph, c, z_sym))
        },
    }
}

/// `f` as a meromorphic quotient in `z`.
fn quotient(
    graph: &mut Graph,
    ops: Ops,
    f: NodeId,
    z: NodeId,
) -> Option<Quotient> {
    let best_f = best(graph, f)?;
    let term = super::canonicalize_arith(graph, best_f);
    let mut gens = Gens::default();
    let gz = gens.index(graph, z);
    let r = ratio(graph, &mut gens, term, Limits::default())?;
    let unit_node = graph.node(ops.unit, &[]);
    let g_unit = gens.index(graph, unit_node);
    if r.denom.support().iter().any(|&g| g != gz && g != g_unit) {
        return None;
    }
    let numer = to_term(graph, &gens, &r.numer);
    if !is_entire(graph, ops, numer) {
        return None;
    }
    if !r.denom.support().contains(&g_unit) {
        // Purely rational denominator over Q.
        let denom: QPoly = r
            .denom
            .univariate_in(gz)?
            .iter()
            .map(Number::to_rational)
            .collect::<Option<_>>()?;
        let (lead, factors) = univariate::factor(&denom);
        let factors = factors
            .into_iter()
            .map(|(f, m)| {
                (
                    f.into_iter()
                        .map(|c| (BigRational::from_integer(c), BigRational::zero()))
                        .collect(),
                    m,
                )
            })
            .collect();
        return Some(Quotient {
            numer,
            lead: (lead, BigRational::zero()),
            factors,
        });
    }
    // Denominator over Q[I].
    let denom = cpoly_from_poly(&r.denom, gz, g_unit)?;
    let (lead, factors) = factor_cpoly(&denom)?;
    Some(Quotient { numer, lead, factors })
}

fn cnum_sub(
    a: &CNum,
    b: &CNum,
) -> CNum {
    (&a.0 - &b.0, &a.1 - &b.1)
}

fn cnum_mul(
    a: &CNum,
    b: &CNum,
) -> CNum {
    (&a.0 * &b.0 - &a.1 * &b.1, &a.0 * &b.1 + &a.1 * &b.0)
}

fn cnum_div(
    a: &CNum,
    b: &CNum,
) -> Option<CNum> {
    let norm2 = &b.0 * &b.0 + &b.1 * &b.1;
    if norm2.is_zero() {
        return None;
    }
    Some((
        (&a.0 * &b.0 + &a.1 * &b.1) / &norm2,
        (&a.1 * &b.0 - &a.0 * &b.1) / norm2,
    ))
}

fn cnum_is_zero(a: &CNum) -> bool {
    a.0.is_zero() && a.1.is_zero()
}

fn cpoly_from_poly(
    poly: &crate::rules::poly::repr::Poly,
    gz: u32,
    g_unit: u32,
) -> Option<CPoly> {
    let coeffs = poly.coefficients_in(gz);
    let mut out = Vec::with_capacity(coeffs.len());
    for c in coeffs {
        let mut re = BigRational::zero();
        let mut im = BigRational::zero();
        for (k, part) in c.coefficients_in(g_unit).iter().enumerate() {
            let val = part.as_constant().and_then(|n| n.to_rational())?;
            match k % 4 {
                | 0 => re += val,
                | 1 => im += val,
                | 2 => re -= val,
                | _ => im -= val,
            }
        }
        out.push((re, im));
    }
    while out.len() > 1 && out.last().is_some_and(cnum_is_zero) {
        out.pop();
    }
    Some(out)
}

fn cpoly_trim(p: &mut CPoly) {
    while p.len() > 1 && p.last().is_some_and(cnum_is_zero) {
        p.pop();
    }
}

fn cpoly_deriv(p: &[CNum]) -> CPoly {
    if p.len() <= 1 {
        return vec![(BigRational::zero(), BigRational::zero())];
    }
    (1..p.len())
        .map(|k| {
            let kf = BigRational::from_integer(BigInt::from(k));
            (&p[k].0 * &kf, &p[k].1 * &kf)
        })
        .collect()
}

fn cpoly_div_rem(
    a: &[CNum],
    b: &[CNum],
) -> Option<(CPoly, CPoly)> {
    let mut rem = a.to_vec();
    cpoly_trim(&mut rem);
    let mut div = b.to_vec();
    cpoly_trim(&mut div);
    let b_lead = div.last()?.clone();
    if cnum_is_zero(&b_lead) {
        return None;
    }
    if rem.len() < div.len() {
        return Some((vec![(BigRational::zero(), BigRational::zero())], rem));
    }
    let deg_q = rem.len() - div.len();
    let mut quot = vec![(BigRational::zero(), BigRational::zero()); deg_q + 1];
    for k in (0..=deg_q).rev() {
        let idx = k + div.len() - 1;
        if idx >= rem.len() || cnum_is_zero(&rem[idx]) {
            continue;
        }
        let qk = cnum_div(&rem[idx], &b_lead)?;
        quot[k] = qk.clone();
        for (j, dj) in div.iter().enumerate() {
            let sub = cnum_mul(&qk, dj);
            rem[k + j] = cnum_sub(&rem[k + j], &sub);
        }
    }
    cpoly_trim(&mut quot);
    cpoly_trim(&mut rem);
    Some((quot, rem))
}

fn cpoly_gcd(
    a: &[CNum],
    b: &[CNum],
) -> Option<CPoly> {
    let mut u = a.to_vec();
    let mut v = b.to_vec();
    cpoly_trim(&mut u);
    cpoly_trim(&mut v);
    while !(v.len() == 1 && cnum_is_zero(&v[0])) {
        let (_, r) = cpoly_div_rem(&u, &v)?;
        u = v;
        v = r;
    }
    if let Some(lead) = u.last().cloned()
        && !cnum_is_zero(&lead)
    {
        for c in &mut u {
            *c = cnum_div(c, &lead)?;
        }
    }
    Some(u)
}

/// Square-free factorization over `Q[I]`, keeping factors of degree <= 2
/// (or splitting higher-degree square-free factors via `P * conj(P)`).
fn factor_cpoly(denom: &[CNum]) -> Option<(CNum, Vec<(CPoly, u32)>)> {
    let mut p = denom.to_vec();
    cpoly_trim(&mut p);
    let lead = p.last()?.clone();
    if cnum_is_zero(&lead) {
        return None;
    }
    for c in &mut p {
        *c = cnum_div(c, &lead)?;
    }
    let mut out = Vec::new();
    let dp = cpoly_deriv(&p);
    let mut g = cpoly_gcd(&p, &dp)?;
    let (mut w, _) = cpoly_div_rem(&p, &g)?;
    let mut m = 1_u32;
    while w.len() > 1 {
        let y = cpoly_gcd(&w, &g)?;
        let (z, _) = cpoly_div_rem(&w, &y)?;
        if z.len() > 1 {
            out.push((z, m));
        }
        w = y;
        let (next_g, _) = cpoly_div_rem(&g, &w)?;
        g = next_g;
        m += 1;
    }
    Some((lead, out))
}

fn cnum_node(
    graph: &mut Graph,
    unit: OpId,
    (re, im): &CNum,
) -> NodeId {
    if im.is_zero() {
        return rational(graph, re);
    }
    let re_node = rational(graph, re);
    let im_node = rational(graph, im);
    build::complex(graph, unit, re_node, im_node)
}

fn cnum_to_c64((re, im): &CNum) -> Complex64 {
    Complex64::new(
        Number::rat(re.clone()).to_f64(),
        Number::rat(im.clone()).to_f64(),
    )
}

fn integer_sqrt(n: &BigInt) -> Option<BigInt> {
    if n.is_negative() {
        return None;
    }
    let s = n.sqrt();
    (&s * &s == *n).then_some(s)
}

fn rational_sqrt(q: &BigRational) -> Option<BigRational> {
    Some(BigRational::new(
        integer_sqrt(q.numer())?,
        integer_sqrt(q.denom())?,
    ))
}

fn sqrt_cnum(
    graph: &mut Graph,
    ops: Ops,
    (u, v): &CNum,
) -> (NodeId, Complex64) {
    let val = cnum_to_c64(&(u.clone(), v.clone())).sqrt();
    if v.is_zero() {
        if u.is_zero() {
            return (graph.int(0), Complex64::new(0.0, 0.0));
        }
        if !u.is_negative() {
            if let Some(r) = rational_sqrt(u) {
                return (rational(graph, &r), val);
            }
            let half = graph.num(Number::fraction(1, 2).unwrap_or_else(|| Number::from(0.5)));
            let mag = rational(graph, u);
            return (build::pow(graph, mag, half), val);
        }
        let abs_u = -u;
        let unit = graph.node(ops.unit, &[]);
        if let Some(r) = rational_sqrt(&abs_u) {
            let r_node = rational(graph, &r);
            return (build::mul(graph, &[r_node, unit]), val);
        }
        let half = graph.num(Number::fraction(1, 2).unwrap_or_else(|| Number::from(0.5)));
        let mag = rational(graph, &abs_u);
        let rad = build::pow(graph, mag, half);
        return (build::mul(graph, &[rad, unit]), val);
    }
    let norm2 = u * u + v * v;
    let two = BigRational::from_integer(BigInt::from(2));
    if let Some(r) = rational_sqrt(&norm2)
        && let Some(re) = rational_sqrt(&((&r + u) / &two))
        && let Some(im_abs) = rational_sqrt(&((&r - u) / &two))
    {
        let im = if v.is_negative() {
            -im_abs
        } else {
            im_abs
        };
        return (cnum_node(graph, ops.unit, &(re, im)), val);
    }
    let d_node = cnum_node(graph, ops.unit, &(u.clone(), v.clone()));
    let half = graph.num(Number::fraction(1, 2).unwrap_or_else(|| Number::from(0.5)));
    (build::pow(graph, d_node, half), val)
}

fn rational(
    graph: &mut Graph,
    value: &BigRational,
) -> NodeId {
    graph.num(Number::rat(value.clone()))
}

/// The roots of a polynomial factor over `Q` or `Q[I]`.
fn roots_of(
    graph: &mut Graph,
    ops: Ops,
    factor: &[CNum],
) -> Option<Vec<(NodeId, Complex64)>> {
    if factor.iter().all(|(_, im)| im.is_zero()) {
        let qfactor: QPoly = factor.iter().map(|(re, _)| re.clone()).collect();
        return q_roots_of(graph, ops, &qfactor);
    }
    match factor {
        | [c0, c1] => {
            let neg_c0 = (-c0.0.clone(), -c0.1.clone());
            let value = cnum_div(&neg_c0, c1)?;
            Some(vec![(
                cnum_node(graph, ops.unit, &value),
                cnum_to_c64(&value),
            )])
        },
        | [c, b, a] => {
            let four = (
                BigRational::from_integer(BigInt::from(4)),
                BigRational::zero(),
            );
            let two_a = (
                &a.0 * BigRational::from_integer(BigInt::from(2)),
                &a.1 * BigRational::from_integer(BigInt::from(2)),
            );
            let four_ac = cnum_mul(&four, &cnum_mul(a, c));
            let b2 = cnum_mul(b, b);
            let disc = cnum_sub(&b2, &four_ac);
            let (sqrt_d_node, sqrt_d_val) = sqrt_cnum(graph, ops, &disc);
            let neg_b = (-b.0.clone(), -b.1.clone());
            let neg_b_node = cnum_node(graph, ops.unit, &neg_b);
            let two_a_node = cnum_node(graph, ops.unit, &two_a);
            let two_a_inv = build::powi(graph, two_a_node, -1);
            let b_val = cnum_to_c64(&neg_b);
            let two_a_val = cnum_to_c64(&two_a);
            let mut out = Vec::with_capacity(2);
            for sign in [1_i64, -1] {
                let s = graph.int(sign);
                let signed = build::mul(graph, &[s, sqrt_d_node]);
                let num = build::add(graph, &[neg_b_node, signed]);
                let point = build::mul(graph, &[num, two_a_inv]);
                #[allow(clippy::cast_precision_loss, reason = "sign is ±1")]
                let val = (b_val + (sign as f64) * sqrt_d_val) / two_a_val;
                out.push((point, val));
            }
            Some(out)
        },
        | _ => None,
    }
}

/// The roots of an irreducible polynomial over `Q` in radicals, with
/// their numeric values. `None` beyond linear, quadratic and binomial.
fn q_roots_of(
    graph: &mut Graph,
    ops: Ops,
    factor: &[BigRational],
) -> Option<Vec<(NodeId, Complex64)>> {
    let to_f = |q: &BigRational| Number::rat(q.clone()).to_f64();
    match factor {
        | [c0, c1] => {
            let value = -c0 / c1;
            Some(vec![(
                rational(graph, &value),
                Complex64::new(to_f(&value), 0.0),
            )])
        },
        | [c, b, a] => {
            // (-b ± sqrt(D)) / 2a; D < 0 for an irreducible quadratic with
            // complex roots, D > 0 (not a square) for real ones.
            let discriminant = b * b - BigRational::from_integer(BigInt::from(4)) * a * c;
            let two_a = BigRational::from_integer(BigInt::from(2)) * a;
            let centre = -b / &two_a;
            let half = graph.num(Number::fraction(1, 2)?);
            let magnitude = rational(graph, &discriminant.abs());
            let radical = build::pow(graph, magnitude, half);
            let scale = rational(
                graph,
                &(BigRational::from_integer(BigInt::from(1)) / &two_a),
            );
            let offset = if discriminant.is_negative() {
                let unit = graph.node(ops.unit, &[]);
                build::mul(graph, &[scale, radical, unit])
            } else {
                build::mul(graph, &[scale, radical])
            };
            let centre_node = rational(graph, &centre);
            let root_d = to_f(&discriminant.abs()).sqrt() / to_f(&two_a);
            let mut out = Vec::new();
            for sign in [1_i64, -1] {
                let s = graph.int(sign);
                let signed = build::mul(graph, &[s, offset]);
                let point = build::add(graph, &[centre_node, signed]);
                #[allow(
                    clippy::cast_precision_loss,
                    reason = "precision/range checked by caller invariants"
                )]
                let value = if discriminant.is_negative() {
                    Complex64::new(to_f(&centre), sign as f64 * root_d)
                } else {
                    Complex64::new(to_f(&centre) + sign as f64 * root_d, 0.0)
                };
                out.push((point, value));
            }
            Some(out)
        },
        | higher => {
            // a z^n + b: |b/a|^(1/n) exp(I (theta + 2 pi k) / n)
            let n = higher.len() - 1;
            let (c0, cn) = (higher.first()?, higher.last()?);
            if higher.get(1..n)?.iter().any(|c| !c.is_zero()) || n > 64 {
                return None;
            }
            let value = -c0 / cn;
            let n_i = i64::try_from(n).ok()?;
            let modulus = rational(graph, &value.abs());
            let exponent = graph.num(Number::fraction(1, n_i)?);
            let radius = build::pow(graph, modulus, exponent);
            let base_angle = i64::from(value.is_negative());
            let mut out = Vec::with_capacity(n);
            #[allow(
                clippy::cast_precision_loss,
                reason = "precision/range checked by caller invariants"
            )]
            let r = to_f(&value.abs()).powf(1.0 / n as f64);
            for k in 0..n_i {
                // angle = pi (base + 2k) / n
                let numerator = base_angle + 2 * k;
                let fraction = graph.num(Number::fraction(numerator, n_i)?);
                let pi = graph.ops().lookup("pi").map(|p| graph.node(p, &[]))?;
                let unit = graph.node(ops.unit, &[]);
                let angle = build::mul(graph, &[fraction, pi, unit]);
                let rotation = build::call(graph, ops.exp, &[angle]);
                let point = build::mul(graph, &[radius, rotation]);
                #[allow(
                    clippy::cast_precision_loss,
                    reason = "precision/range checked by caller invariants"
                )]
                let theta = std::f64::consts::PI * numerator as f64 / n as f64;
                out.push((point, Complex64::from_polar(r, theta)));
            }
            Some(out)
        },
    }
}

fn poles_of(
    cx: &mut Cx<'_>,
    ops: Ops,
    q: &Quotient,
) -> Option<Vec<Root>> {
    let mut out = Vec::new();
    for (index, (factor, multiplicity)) in q.factors.iter().enumerate() {
        for (point, value) in roots_of(cx.graph, ops, factor)? {
            let point = cx.simplify(point);
            out.push(Root {
                point,
                value,
                factor: index,
                multiplicity: *multiplicity,
            });
        }
    }
    Some(out)
}

/// `p(z) / (z - a)` by synthetic division with symbolic `a`; `p(a)` must
/// be zero.
fn deflate(
    cx: &mut Cx<'_>,
    unit: OpId,
    p: &[CNum],
    a: NodeId,
    z: NodeId,
) -> NodeId {
    // b_{n-1} = c_n, b_{k-1} = c_k + a b_k
    let n = p.len() - 1;
    let mut coefficients = vec![cx.graph.int(0); n];
    let mut carry = cnum_node(cx.graph, unit, &p[n]);
    for k in (0..n).rev() {
        coefficients[k] = carry;
        let ck = cnum_node(cx.graph, unit, &p[k]);
        let product = build::mul(cx.graph, &[a, carry]);
        let next = build::add(cx.graph, &[ck, product]);
        carry = cx.simplify(next);
    }
    let mut terms = Vec::with_capacity(n);
    for (k, &c) in coefficients.iter().enumerate() {
        let power = build::powi(cx.graph, z, i64::try_from(k).unwrap_or(0));
        terms.push(build::mul(cx.graph, &[c, power]));
    }
    let sum = build::add(cx.graph, &terms);
    cx.simplify(sum)
}

fn qpoly_term(
    graph: &mut Graph,
    unit: OpId,
    p: &[CNum],
    z: NodeId,
) -> NodeId {
    let mut terms = Vec::with_capacity(p.len());
    for (k, c) in p.iter().enumerate() {
        if cnum_is_zero(c) {
            continue;
        }
        let c = cnum_node(graph, unit, c);
        let power = build::powi(graph, z, i64::try_from(k).unwrap_or(0));
        terms.push(build::mul(graph, &[c, power]));
    }
    build::add(graph, &terms)
}

/// `(z - a)^m f(z)` with the factor cancelled: analytic at `a`.
fn regular_part(
    cx: &mut Cx<'_>,
    q: &Quotient,
    root: &Root,
    z: NodeId,
) -> Option<NodeId> {
    let unit = cx.graph.ops().lookup("I")?;
    let mut denominator = vec![cnum_node(cx.graph, unit, &q.lead)];
    for (index, (factor, m)) in q.factors.iter().enumerate() {
        let base = if index == root.factor {
            deflate(cx, unit, factor, root.point, z)
        } else {
            qpoly_term(cx.graph, unit, factor, z)
        };
        denominator.push(build::powi(cx.graph, base, i64::from(*m)));
    }
    let denominator = build::mul(cx.graph, &denominator);
    let inverse = build::powi(cx.graph, denominator, -1);
    Some(build::mul(cx.graph, &[q.numer, inverse]))
}

/// `g^(n)(a) / n!`, simplified.
fn taylor_coefficient(
    cx: &mut Cx<'_>,
    g: NodeId,
    z: NodeId,
    a: NodeId,
    n: u32,
) -> Option<NodeId> {
    let mut current = cx.simplify(g);
    let mut factorial = BigInt::from(1);
    for k in 1..=n {
        current = derivative(cx.graph, current, z)?;
        current = cx.simplify(current);
        factorial *= BigInt::from(k);
    }
    let at = cx.graph.substitute(current, z, a);
    let scale = cx
        .graph
        .num(Number::rat(BigRational::new(BigInt::from(1), factorial)));
    let value = build::mul(cx.graph, &[scale, at]);
    Some(cx.simplify(value))
}

/// The numeric function `z -> f(z)` when `f` has no other free symbols.
fn numeric_function(
    graph: &mut Graph,
    f: NodeId,
    z: SymbolId,
) -> Option<impl Fn(Complex64) -> Complex64 + use<>> {
    let term = best(graph, f)?;
    if graph.free_symbols(graph.find(term)).iter().any(|&s| s != z) {
        return None;
    }
    let snapshot = graph.clone();
    Some(move |at: Complex64| {
        let bindings: HashMap<SymbolId, Complex64> = std::iter::once((z, at)).collect();
        eval_complex(&snapshot, term, &bindings).unwrap_or(Complex64::new(f64::NAN, f64::NAN))
    })
}

fn value_of(
    graph: &mut Graph,
    node: NodeId,
) -> Option<Complex64> {
    let term = best(graph, node)?;
    eval_complex(graph, term, &HashMap::new())
}

/// Order of vanishing of the entire numerator at a root (bounded).
fn vanishing_order(
    cx: &mut Cx<'_>,
    numer: NodeId,
    z: NodeId,
    a: NodeId,
    bound: u32,
) -> u32 {
    let mut current = numer;
    for k in 0..bound {
        let at = cx.graph.substitute(current, z, a);
        let at = cx.simplify(at);
        let zero = cx.graph.number_of(at).is_some_and(Number::is_zero);
        if !zero {
            return k;
        }
        match derivative(cx.graph, current, z) {
            | Some(d) => current = cx.simplify(d),
            | None => return k,
        }
    }
    bound
}

struct Analysis {
    op: OpId,
    request: Request,
    ops: Ops,
}

impl Kernel for Analysis {
    fn ops(&self) -> Vec<OpId> {
        vec![self.op]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let args = cx.graph.children(node).to_vec();
        self.compute(cx, &args)
            .map_or(Outcome::Pass, Outcome::Equal)
    }
}

/// Where a cut starts in the plane of a function's argument.
#[derive(Copy, Clone)]
enum Start {
    Zero,
    One,
    MinusOne,
    I,
    MinusI,
}

/// A closed contour.
#[derive(Clone, Debug)]
enum Contour {
    /// Counter-clockwise circle.
    Circle { centre: Complex64, radius: f64 },
    /// Closed polygon through the vertices in order.
    Polygon(Vec<Complex64>),
}

/// Reads `circle(c, r)` or `polygon(list(...))` with numeric data.
fn contour_of(
    graph: &mut Graph,
    node: NodeId,
) -> Option<Contour> {
    let term = best(graph, node)?;
    let name = graph.ops().get(graph.op(term)).name.to_string();
    match name.as_str() {
        | "circle" => {
            let &[c, r] = graph.children(term) else {
                return None;
            };
            let centre = value_of(graph, c)?;
            let radius = value_of(graph, r)?;
            (centre.is_finite() && radius.is_finite() && radius.im == 0.0 && radius.re > 0.0)
                .then_some(Contour::Circle {
                    centre,
                    radius: radius.re,
                })
        },
        | "polygon" => {
            let &[list] = graph.children(term) else {
                return None;
            };
            let list = best(graph, list)?;
            if graph.op(list) != core::LIST {
                return None;
            }
            let vertices: Vec<Complex64> = graph
                .children(list)
                .to_vec()
                .into_iter()
                .map(|v| value_of(graph, v).filter(|c| c.is_finite()))
                .collect::<Option<_>>()?;
            (vertices.len() >= 3).then_some(Contour::Polygon(vertices))
        },
        | _ => None,
    }
}

impl Contour {
    /// The winding number around `z`; `None` for a point on the contour.
    fn winding(
        &self,
        z: Complex64,
    ) -> Option<i64> {
        match self {
            | Self::Circle { centre, radius } => {
                let d = (z - centre).norm();
                ((d - radius).abs() > 1e-9 * radius).then_some(i64::from(d < *radius))
            },
            | Self::Polygon(v) => polygon_winding(v, z),
        }
    }
}

/// Winding number of the closed polygon `v` around `z` (crossing numbers).
fn polygon_winding(
    v: &[Complex64],
    z: Complex64,
) -> Option<i64> {
    const PARALLEL_EDGES: usize = 32_768;
    const EDGES_PER_BLOCK: usize = 2_048;
    if !crate::execution::should_split(v.len(), PARALLEL_EDGES) {
        return polygon_edge_winding(v, z, 0..v.len());
    }
    let blocks = v.len().div_ceil(EDGES_PER_BLOCK);
    let partials = crate::kernels::par::try_map_indexed(blocks, 2, |block| {
        let start = block * EDGES_PER_BLOCK;
        let end = start.saturating_add(EDGES_PER_BLOCK).min(v.len());
        polygon_edge_winding(v, z, start..end).ok_or(())
    })
    .ok()?;
    Some(partials.into_iter().sum())
}

fn polygon_edge_winding(
    v: &[Complex64],
    z: Complex64,
    edges: std::ops::Range<usize>,
) -> Option<i64> {
    const BOUNDARY_TOLERANCE_SQUARED: f64 = 1e-18;
    let mut winding = 0;
    for k in edges {
        let (a, b) = (v[k], v[(k + 1) % v.len()]);
        let mut edge = b - a;
        let mut offset = z - a;
        if !edge.is_finite() || !offset.is_finite() {
            // Opposite-sign finite coordinates can overflow on subtraction.
            edge = b / 2.0 - a / 2.0;
            offset = z / 2.0 - a / 2.0;
        }
        let edge_scale = edge.re.abs().max(edge.im.abs());
        if edge_scale == 0.0 {
            if a == z {
                return None;
            }
            continue;
        }
        // Measure boundary distance in edge-local coordinates, with neither
        // the tolerance nor the projection depending on the polygon's origin.
        let direction = edge / edge_scale;
        let relative = offset / edge_scale;
        if relative.re.abs().max(relative.im.abs()) <= 2.0 {
            let projection =
                (relative.re * direction.re + relative.im * direction.im) / direction.norm_sqr();
            let nearest = direction * projection.clamp(0.0, 1.0);
            if (relative - nearest).norm_sqr() <= BOUNDARY_TOLERANCE_SQUARED {
                return None;
            }
        }
        let crosses_up = a.im <= z.im && b.im > z.im;
        let crosses_down = b.im <= z.im && a.im > z.im;
        if crosses_up || crosses_down {
            let offset = offset / offset.re.abs().max(offset.im.abs());
            let side = direction.re * offset.im - direction.im * offset.re;
            winding += i64::from(crosses_up && side > 0.0);
            winding -= i64::from(crosses_down && side < 0.0);
        }
    }
    Some(winding)
}

/// The winding number of `f` along the polygon around the origin: zeros
/// minus poles inside it. `None` if `f` vanishes or blows up on the
/// polygon, or the sampling cannot follow its argument.
fn polygon_count<F>(
    f: F,
    v: &[Complex64],
    per_edge: usize,
) -> Option<i64>
where
    F: Fn(Complex64) -> Complex64,
{
    let ok = |w: Complex64| w.is_finite() && w.norm() > 0.0;
    let mut previous = f(v[0]);
    if !ok(previous) {
        return None;
    }
    let mut winding = 0.0;
    for k in 0..v.len() {
        let (a, b) = (v[k], v[(k + 1) % v.len()]);
        for j in 1..=per_edge {
            #[allow(
                clippy::cast_precision_loss,
                reason = "precision/range checked by caller invariants"
            )]
            let t = j as f64 / per_edge as f64;
            let value = f(a + (b - a) * t);
            if !ok(value) {
                return None;
            }
            let step = (value / previous).arg();
            if step.abs() > std::f64::consts::FRAC_PI_2 {
                return None;
            }
            winding += step;
            previous = value;
        }
    }
    #[allow(
        clippy::cast_possible_truncation,
        reason = "precision/range checked by caller invariants"
    )]
    Some((winding / std::f64::consts::TAU).round() as i64)
}

impl Analysis {
    /// The residue of `f` at the pole `root`, checked numerically.
    fn residue_at(
        cx: &mut Cx<'_>,
        f: NodeId,
        q: &Quotient,
        root: &Root,
        all: &[Root],
        z: NodeId,
    ) -> Option<NodeId> {
        let g = regular_part(cx, q, root, z)?;
        let residue = taylor_coefficient(cx, g, z, root.point, root.multiplicity - 1)?;
        let symbol = cx.graph.symbol_of(z)?;
        if let Some(function) = numeric_function(cx.graph, f, symbol) {
            let nearest = all
                .iter()
                .map(|other| (other.value - root.value).norm())
                .filter(|&d| d > 1e-12)
                .fold(f64::INFINITY, f64::min);
            let radius = (nearest / 2.0).min(0.5);
            let want = numeric::residue(&function, root.value, radius, 256);
            if let Some(got) = value_of(cx.graph, residue)
                && (got - want).norm() > 1e-6 * (1.0 + want.norm())
            {
                return None;
            }
        }
        Some(residue)
    }

    /// `2 pi I * sum of w(p) Res(p)` over the poles `p`, `w` the winding
    /// number of the contour.
    fn region_integral(
        &self,
        cx: &mut Cx<'_>,
        f: NodeId,
        z: NodeId,
        contour: &Contour,
    ) -> Option<NodeId> {
        let q = quotient(cx.graph, self.ops, f, z)?;
        let poles = poles_of(cx, self.ops, &q)?;
        let mut residues = Vec::new();
        for root in &poles {
            // A pole on the contour: the integral does not exist.
            let weight = contour.winding(root.value)?;
            if weight != 0 {
                let residue = Self::residue_at(cx, f, &q, root, &poles, z)?;
                let weight = cx.graph.int(weight);
                residues.push(build::mul(cx.graph, &[weight, residue]));
            }
        }
        let sum = build::add(cx.graph, &residues);
        let two = cx.graph.int(2);
        let pi = cx.graph.ops().lookup("pi").map(|p| cx.graph.node(p, &[]))?;
        let unit = cx.graph.node(self.ops.unit, &[]);
        let value = build::mul(cx.graph, &[two, pi, unit, sum]);
        Some(cx.simplify(value))
    }

    #[allow(
        clippy::too_many_lines,
        reason = "cohesive algorithm kept together for clarity"
    )]
    #[allow(
        clippy::tuple_array_conversions,
        reason = "intentional lint suppression"
    )] // false positive: the tuple is a destructuring of separate values, not a conversion
    fn compute(
        &self,
        cx: &mut Cx<'_>,
        args: &[NodeId],
    ) -> Option<NodeId> {
        let arg = |k: usize| args.get(k).copied();
        match self.request {
            | Request::Poles | Request::Zeros => {
                let (f, z) = (arg(0)?, arg(1)?);
                let q = quotient(cx.graph, self.ops, f, z)?;
                let mut entries = Vec::new();
                if self.request == Request::Poles {
                    let poles = poles_of(cx, self.ops, &q)?;
                    for root in poles {
                        let cancelled =
                            vanishing_order(cx, q.numer, z, root.point, root.multiplicity);
                        let order = root.multiplicity - cancelled;
                        if order > 0 {
                            let m = cx.graph.int(i64::from(order));
                            entries.push(build::call(cx.graph, core::LIST, &[root.point, m]));
                        }
                    }
                } else {
                    // Zeros of a polynomial numerator.
                    let numer = Quotient {
                        numer: cx.graph.int(1),
                        ..polynomial_quotient(cx.graph, q.numer, z)?
                    };
                    for root in poles_of(cx, self.ops, &numer)? {
                        let m = cx.graph.int(i64::from(root.multiplicity));
                        entries.push(build::call(cx.graph, core::LIST, &[root.point, m]));
                    }
                }
                Some(build::call(cx.graph, core::LIST, &entries))
            },
            | Request::Residue => {
                let (f, z, a) = (arg(0)?, arg(1)?, arg(2)?);
                let at = value_of(cx.graph, a);
                if let Some(q) = quotient(cx.graph, self.ops, f, z) {
                    let poles = poles_of(cx, self.ops, &q)?;
                    let at = at?;
                    return match poles
                        .iter()
                        .find(|r| (r.value - at).norm() < 1e-9 * (1.0 + at.norm()))
                    {
                        | Some(root) => Self::residue_at(cx, f, &q, &root.clone(), &poles, z),
                        | None => Some(cx.graph.int(0)),
                    };
                }
                // Otherwise: the Laurent expansion, if it exists.
                let (valuation, coefficients) = laurent_expansion(cx, f, z, a, -1)?;
                Some(if valuation > -1 {
                    cx.graph.int(0)
                } else {
                    *coefficients.get(usize::try_from(-1 - valuation).ok()?)?
                })
            },
            | Request::Singularity => {
                let (f, z, a) = (arg(0)?, arg(1)?, arg(2)?);
                if self.essential_at(cx, f, z, a) {
                    return Some(cx.graph.sym("essential"));
                }
                let (valuation, _) = laurent_expansion(cx, f, z, a, 0)?;
                if valuation < 0 {
                    let pole = cx.graph.sym("pole");
                    let m = cx.graph.int(-valuation);
                    return Some(build::call(cx.graph, core::LIST, &[pole, m]));
                }
                // Analytic in a punctured disc: regular if f is defined at
                // a, removable otherwise.
                let at = cx.graph.substitute(f, z, a);
                let at = best(cx.graph, at)?;
                let defined = value_of(cx.graph, at).is_some_and(num_complex::Complex::is_finite);
                Some(cx.graph.sym(if defined {
                    "regular"
                } else {
                    "removable"
                }))
            },
            | Request::Contour => {
                let (f, z, contour) = (arg(0)?, arg(1)?, arg(2)?);
                if let Some(c) = contour_of(cx.graph, contour) {
                    return self.region_integral(cx, f, z, &c);
                }
                self.path_integral(cx, f, z, contour)
            },
            | Request::CauchyIntegral | Request::CauchyDerivative => {
                // ∮ f(z)/(z - a)^(n+1) dz = 2 pi I f^(n)(a) / n!
                let (f, z, a) = (arg(0)?, arg(1)?, arg(2)?);
                let n = if self.request == Request::CauchyDerivative {
                    u32::try_from(cx.graph.number_of(arg(3)?)?.to_i64()?).ok()?
                } else {
                    0
                };
                let best_f = best(cx.graph, f)?;
                let term = super::canonicalize_arith(cx.graph, best_f);
                let coefficient = taylor_coefficient(cx, term, z, a, n)?;
                let two = cx.graph.int(2);
                let pi = cx.graph.ops().lookup("pi").map(|p| cx.graph.node(p, &[]))?;
                let unit = cx.graph.node(self.ops.unit, &[]);
                Some(build::mul(cx.graph, &[two, pi, unit, coefficient]))
            },
            | Request::CountZerosPoles => {
                let (f, z, contour) = (arg(0)?, arg(1)?, arg(2)?);
                let contour = contour_of(cx.graph, contour)?;
                // The argument principle, numerically: robust, and an
                // integer.
                let symbol = cx.graph.symbol_of(z)?;
                let winding = numeric_function(cx.graph, f, symbol).and_then(|function| {
                    match &contour {
                        | Contour::Circle { centre, radius } => {
                            numeric::count_zeros_poles(function, *centre, *radius, 4096)
                        },
                        | Contour::Polygon(vertices) => polygon_count(function, vertices, 2048),
                    }
                });
                let exact = self.count_exactly(cx, f, z, &contour);
                match (exact, winding) {
                    | (Some(a), Some(b)) if a != b => None,
                    | (Some(count), _) | (None, Some(count)) => Some(cx.graph.int(count)),
                    | (None, None) => None,
                }
            },
            | Request::Radius => {
                let (f, z, a) = (arg(0)?, arg(1)?, arg(2)?);
                let centre = value_of(cx.graph, a)?;
                let q = quotient(cx.graph, self.ops, f, z)?;
                let mut nearest: Option<(f64, NodeId)> = None;
                for root in poles_of(cx, self.ops, &q)? {
                    let cancelled = vanishing_order(cx, q.numer, z, root.point, root.multiplicity);
                    if cancelled >= root.multiplicity {
                        continue;
                    }
                    let d = (root.value - centre).norm();
                    if nearest.is_none_or(|(best, _)| d < best) {
                        nearest = Some((d, root.point));
                    }
                }
                match nearest {
                    | None => cx.graph.ops().lookup("oo").map(|oo| cx.graph.node(oo, &[])),
                    | Some((_, pole)) => {
                        let difference = build::sub(cx.graph, pole, a);
                        let modulus = build::call(cx.graph, self.ops.abs, &[difference]);
                        Some(cx.simplify(modulus))
                    },
                }
            },
            | Request::Continue => {
                // Each point must lie inside the disc of convergence at the
                // previous one; the continuation of a closed form is then
                // its expansion at the last point.
                let (f, z, points, order) = (arg(0)?, arg(1)?, arg(2)?, arg(3)?);
                let points = best(cx.graph, points)?;
                if cx.graph.op(points) != core::LIST {
                    return None;
                }
                let points = cx.graph.children(points).to_vec();
                let radius_op = cx.graph.ops().lookup("radius_of_convergence")?;
                for pair in points.windows(2) {
                    let radius = build::call(cx.graph, radius_op, &[f, z, pair[0]]);
                    let radius = cx.simplify(radius);
                    let step = value_of(cx.graph, pair[1])? - value_of(cx.graph, pair[0])?;
                    let r = if cx.graph.ops().get(cx.graph.op(radius)).name.as_ref() == "oo" {
                        f64::INFINITY
                    } else {
                        value_of(cx.graph, radius)?.re
                    };
                    if step.norm() >= r {
                        return None;
                    }
                }
                let last = *points.last()?;
                let taylor = cx.graph.ops().lookup("taylor")?;
                Some(build::call(cx.graph, taylor, &[f, z, last, order]))
            },
            | Request::InsideContour | Request::WindingNumber => {
                let (point, contour) = (arg(0)?, arg(1)?);
                let point = value_of(cx.graph, point).filter(|p| p.is_finite())?;
                let contour = contour_of(cx.graph, contour)?;
                let winding = contour.winding(point);
                if self.request == Request::WindingNumber {
                    return Some(cx.graph.int(winding?));
                }
                // Strictly inside: a point on the contour is not.
                Some(cx.graph.lit(Payload::Bool(winding.is_some_and(|w| w != 0))))
            },
            | Request::ResidueTheorem => {
                let (f, z, points) = (arg(0)?, arg(1)?, arg(2)?);
                let points = best(cx.graph, points)?;
                if cx.graph.op(points) != core::LIST {
                    return None;
                }
                let residue = cx.graph.ops().lookup("residue")?;
                let mut terms = Vec::new();
                for a in cx.graph.children(points).to_vec() {
                    let request = build::call(cx.graph, residue, &[f, z, a]);
                    let value = cx.simplify(request);
                    if cx.graph.op(value) == residue {
                        return None;
                    }
                    terms.push(value);
                }
                let sum = build::add(cx.graph, &terms);
                let two = cx.graph.int(2);
                let pi = cx.graph.ops().lookup("pi").map(|p| cx.graph.node(p, &[]))?;
                let unit = cx.graph.node(self.ops.unit, &[]);
                let value = build::mul(cx.graph, &[two, pi, unit, sum]);
                Some(cx.simplify(value))
            },
            | Request::CheckAnalytic => self.check_analytic(cx, arg(0)?, arg(1)?),
            | Request::BranchCut => self.branch_cut(cx, arg(0)?, arg(1)?),
            | Request::MobiusApply => {
                let m = mobius(cx.graph, arg(0)?)?;
                let z = arg(1)?;
                let az = build::mul(cx.graph, &[m[0], z]);
                let numerator = build::add(cx.graph, &[az, m[1]]);
                let cz = build::mul(cx.graph, &[m[2], z]);
                let denominator = build::add(cx.graph, &[cz, m[3]]);
                let inverse = build::powi(cx.graph, denominator, -1);
                Some(build::mul(cx.graph, &[numerator, inverse]))
            },
            | Request::MobiusCompose => {
                let (m, n) = (mobius(cx.graph, arg(0)?)?, mobius(cx.graph, arg(1)?)?);
                let g = &mut *cx.graph;
                let mut entry = |i: usize, j: usize| {
                    let first = build::mul(g, &[m[2 * i], n[j]]);
                    let second = build::mul(g, &[m[2 * i + 1], n[2 + j]]);
                    build::add(g, &[first, second])
                };
                let (a, b, c, d) = (entry(0, 0), entry(0, 1), entry(1, 0), entry(1, 1));
                Some(mobius_term(cx.graph, [a, b, c, d]))
            },
            | Request::MobiusInverse => {
                let m = mobius(cx.graph, arg(0)?)?;
                let (minus_b, minus_c) = (build::neg(cx.graph, m[1]), build::neg(cx.graph, m[2]));
                Some(mobius_term(cx.graph, [m[3], minus_b, minus_c, m[0]]))
            },
            | Request::WirtingerDz => self.wirtinger(cx, arg(0)?, arg(1)?, false),
            | Request::WirtingerDzbar => self.wirtinger(cx, arg(0)?, arg(1)?, true),
            | Request::ComplexLaplacian => {
                let f = arg(0)?;
                let z = arg(1)?;
                let zs = cx.graph.symbol_of(z)?;
                let best_f = best(cx.graph, f)?;
                let term = super::canonicalize_arith(cx.graph, best_f);
                let fresh = |graph: &mut Graph, name: &str| {
                    let symbol = graph.interner_mut().fresh_symbol(name);
                    graph.assume(symbol, Facts::REAL);
                    symbol
                };
                let (xs, ys) = (fresh(cx.graph, "lx"), fresh(cx.graph, "ly"));
                let (x, y) = (cx.graph.symbol_node(xs), cx.graph.symbol_node(ys));
                let unit = cx.graph.node(self.ops.unit, &[]);
                let iy = build::mul(cx.graph, &[unit, y]);
                let w_plus = build::add(cx.graph, &[x, iy]);
                let w_minus = build::sub(cx.graph, x, iy);
                let conj_z = build::call(cx.graph, self.ops.conj, &[z]);
                let g = cx.graph.substitute(term, conj_z, w_minus);
                let g = cx.graph.substitute(g, z, w_plus);
                let g = desugar(cx.graph, self.ops, g, &mut HashMap::new())?;
                let g = cx.simplify(g);
                let gx = derivative(cx.graph, g, x)?;
                let gxx = derivative(cx.graph, gx, x)?;
                let gy = derivative(cx.graph, g, y)?;
                let gyy = derivative(cx.graph, gy, y)?;
                let lap = build::add(cx.graph, &[gxx, gyy]);
                let half = cx.graph.num(Number::fraction(1, 2)?);
                let two = cx.graph.int(2);
                let two_i = build::mul(cx.graph, &[two, unit]);
                let sum_z = build::add(cx.graph, &[z, conj_z]);
                let x_expr = build::mul(cx.graph, &[half, sum_z]);
                let diff_z = build::sub(cx.graph, z, conj_z);
                let two_i_inv = build::powi(cx.graph, two_i, -1);
                let y_expr = build::mul(cx.graph, &[diff_z, two_i_inv]);
                let back = cx.graph.substitute(lap, x, x_expr);
                let back = cx.graph.substitute(back, y, y_expr);
                let _ = zs;
                Some(cx.simplify(back))
            },
            | Request::CauchyRiemannCartesian => self.cr_cartesian(cx, arg(0)?, arg(1)?),
            | Request::CauchyRiemannPolar => self.cr_polar(cx, arg(0)?, arg(1)?, arg(2)?),
            | Request::HarmonicConjugate => Self::harmonic_conjugate(cx, arg(0)?, arg(1)?, arg(2)?),
            | Request::ReconstructHolomorphic => {
                let u = arg(0)?;
                let x = arg(1)?;
                let y = arg(2)?;
                let v = Self::harmonic_conjugate(cx, u, x, y)?;
                let unit = cx.graph.node(self.ops.unit, &[]);
                let iv = build::mul(cx.graph, &[unit, v]);
                let sum = build::add(cx.graph, &[u, iv]);
                Some(cx.simplify(sum))
            },
            | Request::IsMeromorphic => self.check_meromorphic(cx, arg(0)?, arg(1)?, false),
            | Request::IsEntire => self.check_meromorphic(cx, arg(0)?, arg(1)?, true),
            | Request::ComplexDiff => {
                let f = arg(0)?;
                let z = arg(1)?;
                let n = cx.graph.number_of(arg(2)?).and_then(Number::to_i64)?;
                if !(0..=64).contains(&n) {
                    return None;
                }
                let analytic = self.check_analytic(cx, f, z)?;
                if cx.graph.payload(analytic) != Some(&Payload::Bool(true)) {
                    return None;
                }
                let mut cur = best(cx.graph, f)?;
                for _ in 0..n {
                    cur = derivative(cx.graph, cur, z)?;
                    cur = cx.simplify(cur);
                }
                Some(cur)
            },
        }
    }

    /// Wirtinger derivative `d/dz` (`bar = false`) or `d/d(conj(z))` (`bar = true`).
    fn wirtinger(
        &self,
        cx: &mut Cx<'_>,
        f: NodeId,
        z: NodeId,
        bar: bool,
    ) -> Option<NodeId> {
        let zs = cx.graph.symbol_of(z)?;
        let best_f = best(cx.graph, f)?;
        let term = super::canonicalize_arith(cx.graph, best_f);
        let fresh = |graph: &mut Graph, name: &str| {
            let symbol = graph.interner_mut().fresh_symbol(name);
            graph.assume(symbol, Facts::REAL);
            symbol
        };
        let (xs, ys) = (fresh(cx.graph, "wx"), fresh(cx.graph, "wy"));
        let free = cx.graph.free_symbols(cx.graph.find(term)).to_vec();
        for s in free {
            if s != zs {
                cx.graph.assume(s, Facts::REAL);
            }
        }
        let (x, y) = (cx.graph.symbol_node(xs), cx.graph.symbol_node(ys));
        let unit = cx.graph.node(self.ops.unit, &[]);
        let iy = build::mul(cx.graph, &[unit, y]);
        let w_plus = build::add(cx.graph, &[x, iy]);
        let w_minus = build::sub(cx.graph, x, iy);
        let conj_z = build::call(cx.graph, self.ops.conj, &[z]);
        let g = cx.graph.substitute(term, conj_z, w_minus);
        let g = cx.graph.substitute(g, z, w_plus);
        let g = desugar(cx.graph, self.ops, g, &mut HashMap::new())?;
        let g = cx.simplify(g);
        let gx = derivative(cx.graph, g, x)?;
        let gy = derivative(cx.graph, g, y)?;
        let i_gy = build::mul(cx.graph, &[unit, gy]);
        let comb = if bar {
            build::add(cx.graph, &[gx, i_gy])
        } else {
            build::sub(cx.graph, gx, i_gy)
        };
        let half = cx.graph.num(Number::fraction(1, 2)?);
        let raw = build::mul(cx.graph, &[half, comb]);
        let two = cx.graph.int(2);
        let two_i = build::mul(cx.graph, &[two, unit]);
        let sum_z = build::add(cx.graph, &[z, conj_z]);
        let x_expr = build::mul(cx.graph, &[half, sum_z]);
        let diff_z = build::sub(cx.graph, z, conj_z);
        let two_i_inv = build::powi(cx.graph, two_i, -1);
        let y_expr = build::mul(cx.graph, &[diff_z, two_i_inv]);
        let back = cx.graph.substitute(raw, x, x_expr);
        let back = cx.graph.substitute(back, y, y_expr);
        Some(cx.simplify(back))
    }

    fn cr_cartesian(
        &self,
        cx: &mut Cx<'_>,
        f: NodeId,
        z: NodeId,
    ) -> Option<NodeId> {
        let _ = cx.graph.symbol_of(z)?;
        let best_f = best(cx.graph, f)?;
        let term = super::canonicalize_arith(cx.graph, best_f);
        let xs = cx.graph.interner_mut().fresh_symbol("cr_x");
        let ys = cx.graph.interner_mut().fresh_symbol("cr_y");
        cx.graph.assume(xs, Facts::REAL);
        cx.graph.assume(ys, Facts::REAL);
        let (x, y) = (cx.graph.symbol_node(xs), cx.graph.symbol_node(ys));
        let unit = cx.graph.node(self.ops.unit, &[]);
        let iy = build::mul(cx.graph, &[unit, y]);
        let w = build::add(cx.graph, &[x, iy]);
        let g = cx.graph.substitute(term, z, w);
        let g = desugar(cx.graph, self.ops, g, &mut HashMap::new())?;
        let (u, v) = super::split(cx.graph, self.ops, g)?;
        let (u, v) = (cx.simplify(u), cx.simplify(v));
        let (ux, uy) = (derivative(cx.graph, u, x)?, derivative(cx.graph, u, y)?);
        let (vx, vy) = (derivative(cx.graph, v, x)?, derivative(cx.graph, v, y)?);
        let d1 = build::sub(cx.graph, ux, vy);
        let d2 = build::add(cx.graph, &[uy, vx]);
        let eq1 = cx.simplify(d1);
        let eq2 = cx.simplify(d2);
        let out_x_sym = cx.graph.interner_mut().symbol("x");
        let out_y_sym = cx.graph.interner_mut().symbol("y");
        let (eq1, eq2) = if !cx.graph.depends_on(cx.graph.find(term), out_x_sym)
            && !cx.graph.depends_on(cx.graph.find(term), out_y_sym)
        {
            let out_x = cx.graph.symbol_node(out_x_sym);
            let out_y = cx.graph.symbol_node(out_y_sym);
            let e1 = cx.graph.substitute(eq1, x, out_x);
            let e1 = cx.graph.substitute(e1, y, out_y);
            let e2 = cx.graph.substitute(eq2, x, out_x);
            let e2 = cx.graph.substitute(e2, y, out_y);
            (e1, e2)
        } else {
            (eq1, eq2)
        };
        Some(build::call(cx.graph, core::LIST, &[eq1, eq2]))
    }

    fn cr_polar(
        &self,
        cx: &mut Cx<'_>,
        f: NodeId,
        r: NodeId,
        theta: NodeId,
    ) -> Option<NodeId> {
        let best_f = best(cx.graph, f)?;
        let term = super::canonicalize_arith(cx.graph, best_f);
        let rs = cx.graph.symbol_of(r)?;
        let ts = cx.graph.symbol_of(theta)?;
        cx.graph.assume(rs, Facts::REAL);
        cx.graph.assume(ts, Facts::REAL);
        let z_sym = cx.graph.interner_mut().symbol("z");
        let z_node = cx.graph.symbol_node(z_sym);
        let g = if cx.graph.depends_on(cx.graph.find(term), z_sym) {
            let unit = cx.graph.node(self.ops.unit, &[]);
            let cos_t = build::call(cx.graph, self.ops.cos, &[theta]);
            let sin_t = build::call(cx.graph, self.ops.sin, &[theta]);
            let i_sin = build::mul(cx.graph, &[unit, sin_t]);
            let cis_t = build::add(cx.graph, &[cos_t, i_sin]);
            let polar_z = build::mul(cx.graph, &[r, cis_t]);
            cx.graph.substitute(term, z_node, polar_z)
        } else if cx.graph.depends_on(cx.graph.find(term), rs)
            || cx.graph.depends_on(cx.graph.find(term), ts)
        {
            term
        } else {
            // Substitute the first free symbol in `term` (e.g. `w^2` -> `(r*cis(theta))^2`).
            let free = cx.graph.free_symbols(cx.graph.find(term)).to_vec();
            if let Some(&var_sym) = free.first() {
                let var_node = cx.graph.symbol_node(var_sym);
                let unit = cx.graph.node(self.ops.unit, &[]);
                let cos_t = build::call(cx.graph, self.ops.cos, &[theta]);
                let sin_t = build::call(cx.graph, self.ops.sin, &[theta]);
                let i_sin = build::mul(cx.graph, &[unit, sin_t]);
                let cis_t = build::add(cx.graph, &[cos_t, i_sin]);
                let polar_z = build::mul(cx.graph, &[r, cis_t]);
                cx.graph.substitute(term, var_node, polar_z)
            } else {
                term
            }
        };
        let g = desugar(cx.graph, self.ops, g, &mut HashMap::new())?;
        let (u, v) = super::split(cx.graph, self.ops, g)?;
        let (u, v) = (cx.simplify(u), cx.simplify(v));
        let (ur, ut) = (derivative(cx.graph, u, r)?, derivative(cx.graph, u, theta)?);
        let (vr, vt) = (derivative(cx.graph, v, r)?, derivative(cx.graph, v, theta)?);
        let r_ur = build::mul(cx.graph, &[r, ur]);
        let d1 = build::sub(cx.graph, r_ur, vt);
        let eq1 = cx.simplify(d1);
        let r_vr = build::mul(cx.graph, &[r, vr]);
        let d2 = build::add(cx.graph, &[ut, r_vr]);
        let eq2 = cx.simplify(d2);
        Some(build::call(cx.graph, core::LIST, &[eq1, eq2]))
    }

    fn harmonic_conjugate(
        cx: &mut Cx<'_>,
        u: NodeId,
        x: NodeId,
        y: NodeId,
    ) -> Option<NodeId> {
        let xs = cx.graph.symbol_of(x)?;
        let ys = cx.graph.symbol_of(y)?;
        cx.graph.assume(xs, Facts::REAL);
        cx.graph.assume(ys, Facts::REAL);
        let u_best = best(cx.graph, u)?;
        let ux_raw = derivative(cx.graph, u_best, x)?;
        let ux = cx.simplify(ux_raw);
        let uy_raw = derivative(cx.graph, u_best, y)?;
        let uy = cx.simplify(uy_raw);
        let uxx_raw = derivative(cx.graph, ux, x)?;
        let uxx = cx.simplify(uxx_raw);
        let uyy_raw = derivative(cx.graph, uy, y)?;
        let uyy = cx.simplify(uyy_raw);
        let lap_raw = build::add(cx.graph, &[uxx, uyy]);
        let lap = cx.simplify(lap_raw);
        if !cx.graph.number_of(lap).is_some_and(Number::is_zero) {
            return None;
        }
        let int_op = cx.graph.ops().lookup("integral")?;
        let v1_req = build::call(cx.graph, int_op, &[ux, y]);
        let v1 = cx.simplify(v1_req);
        if cx.graph.op(v1) == int_op {
            return None;
        }
        let v1_x_raw = derivative(cx.graph, v1, x)?;
        let v1_x = cx.simplify(v1_x_raw);
        let neg_uy = build::neg(cx.graph, uy);
        let rem_raw = build::sub(cx.graph, neg_uy, v1_x);
        let rem = cx.simplify(rem_raw);
        if cx.graph.depends_on(cx.graph.find(rem), ys) {
            return None;
        }
        let v2_req = build::call(cx.graph, int_op, &[rem, x]);
        let v2 = cx.simplify(v2_req);
        if cx.graph.op(v2) == int_op {
            return None;
        }
        let sum = build::add(cx.graph, &[v1, v2]);
        Some(cx.simplify(sum))
    }

    fn check_meromorphic(
        &self,
        cx: &mut Cx<'_>,
        f: NodeId,
        z: NodeId,
        entire_only: bool,
    ) -> Option<NodeId> {
        let z_sym = cx.graph.symbol_of(z)?;
        let best_f = best(cx.graph, f)?;
        let term = super::canonicalize_arith(cx.graph, best_f);
        let analytic = self.check_analytic(cx, f, z)?;
        if cx.graph.payload(analytic) != Some(&Payload::Bool(true)) {
            return Some(cx.graph.lit(Payload::Bool(false)));
        }
        if let Some(cuts) = self.branch_cut(cx, f, z)
            && cx.graph.op(cuts) == core::LIST
            && !cx.graph.children(cuts).is_empty()
        {
            return Some(cx.graph.lit(Payload::Bool(false)));
        }
        let is_ent = classify_entire(cx.graph, term, z_sym);
        if entire_only {
            if is_ent {
                return Some(cx.graph.lit(Payload::Bool(true)));
            }
            if let Some(q) = quotient(cx.graph, self.ops, f, z)
                && let Some(poles) = poles_of(cx, self.ops, &q)
            {
                let has_pole = poles.iter().any(|root| {
                    vanishing_order(cx, q.numer, z, root.point, root.multiplicity)
                        < root.multiplicity
                });
                return Some(cx.graph.lit(Payload::Bool(!has_pole)));
            }
            return Some(cx.graph.lit(Payload::Bool(false)));
        }
        let is_mero = is_ent || classify_meromorphic(cx.graph, term, z_sym);
        Some(cx.graph.lit(Payload::Bool(is_mero)))
    }

    /// Cauchy–Riemann for `f(x + I y)`.
    fn check_analytic(
        &self,
        cx: &mut Cx<'_>,
        f: NodeId,
        z: NodeId,
    ) -> Option<NodeId> {
        let zs = cx.graph.symbol_of(z)?;
        let best_f = best(cx.graph, f)?;
        let term = super::canonicalize_arith(cx.graph, best_f);
        // Fresh real symbols for x, y and for every other free symbol.
        let fresh = |graph: &mut Graph, name: &str| {
            let symbol = graph.interner_mut().fresh_symbol(name);
            graph.assume(symbol, Facts::REAL);
            symbol
        };
        let (xs, ys) = (fresh(cx.graph, "x"), fresh(cx.graph, "y"));
        let (x, y) = (cx.graph.symbol_node(xs), cx.graph.symbol_node(ys));
        let mut term = term;
        let others: Vec<SymbolId> = cx
            .graph
            .free_symbols(cx.graph.find(term))
            .iter()
            .copied()
            .filter(|&s| s != zs)
            .collect();
        let mut constants = Vec::new();
        for other in others {
            let replacement = fresh(cx.graph, "c");
            let (from, to) = (
                cx.graph.symbol_node(other),
                cx.graph.symbol_node(replacement),
            );
            term = cx.graph.substitute(term, from, to);
            constants.push(replacement);
        }
        let unit = cx.graph.node(self.ops.unit, &[]);
        let iy = build::mul(cx.graph, &[unit, y]);
        let w = build::add(cx.graph, &[x, iy]);
        let g = cx.graph.substitute(term, z, w);
        let g = desugar(cx.graph, self.ops, g, &mut HashMap::new())?;
        let (u, v) = super::split(cx.graph, self.ops, g)?;
        let (u, v) = (cx.simplify(u), cx.simplify(v));
        let (ux, uy) = (derivative(cx.graph, u, x)?, derivative(cx.graph, u, y)?);
        let (vx, vy) = (derivative(cx.graph, v, x)?, derivative(cx.graph, v, y)?);
        let first = build::sub(cx.graph, ux, vy);
        let second = build::add(cx.graph, &[uy, vx]);
        let (first, second) = (cx.simplify(first), cx.simplify(second));
        let is_zero = |graph: &Graph, n: NodeId| graph.number_of(n).is_some_and(Number::is_zero);
        if is_zero(cx.graph, first) && is_zero(cx.graph, second) {
            return Some(cx.graph.lit(Payload::Bool(true)));
        }
        // Sample points: the differences must vanish everywhere.
        let mut valid = 0;
        for k in 0..6_u32 {
            let mut env = Env::numeric(0.0);
            env.bind(
                xs,
                0.31 + 0.53 * f64::from(k) * if k % 2 == 0 { 1.0 } else { -1.0 },
            );
            env.bind(ys, 0.47 - 0.29 * f64::from(k));
            for (j, &c) in constants.iter().enumerate() {
                #[allow(
                    clippy::cast_precision_loss,
                    reason = "precision/range checked by caller invariants"
                )]
                env.bind(c, 0.45 + 0.17 * j as f64);
            }
            let (Some(a), Some(b)) = (cx.graph.eval(first, &env), cx.graph.eval(second, &env))
            else {
                continue;
            };
            if !a.is_finite() || !b.is_finite() {
                continue;
            }
            valid += 1;
            if a.abs() > 1e-7 || b.abs() > 1e-7 {
                return Some(cx.graph.lit(Payload::Bool(false)));
            }
        }
        (valid >= 2).then(|| cx.graph.lit(Payload::Bool(true)))
    }

    /// Cuts of the principal branches occurring in `f`.
    #[allow(
        clippy::too_many_lines,
        reason = "cohesive algorithm kept together for clarity"
    )]
    fn branch_cut(
        &self,
        cx: &mut Cx<'_>,
        f: NodeId,
        z: NodeId,
    ) -> Option<NodeId> {
        let best_f = best(cx.graph, f)?;
        let term = super::canonicalize_arith(cx.graph, best_f);
        let named = |graph: &Graph, name: &str| graph.ops().lookup(name);
        let (asin, acos, atan) = (
            named(cx.graph, "asin"),
            named(cx.graph, "acos"),
            named(cx.graph, "atan"),
        );
        let (asinh, acosh, atanh) = (
            named(cx.graph, "asinh"),
            named(cx.graph, "acosh"),
            named(cx.graph, "atanh"),
        );
        let (sqrt, pi) = (named(cx.graph, "sqrt"), named(cx.graph, "pi")?);
        let arg_op = named(cx.graph, "arg")?;
        // Cuts in the plane of the argument: (start, angle in units of
        // pi/2), the start as a multiple of 1 or I.
        let ln = self.ops.ln;
        let mut found: Vec<(NodeId, Vec<(Start, i64)>)> = Vec::new();
        let mut stack = vec![term];
        let mut seen = std::collections::HashSet::new();
        while let Some(n) = stack.pop() {
            if !seen.insert(n) {
                continue;
            }
            let op = cx.graph.op(n);
            let children = cx.graph.children(n).to_vec();
            stack.extend_from_slice(&children);
            let cuts: Option<(NodeId, Vec<(Start, i64)>)> = if op == ln || Some(op) == sqrt {
                children.first().map(|&g| (g, vec![(Start::Zero, 2)]))
            } else if op == core::POW {
                let (&base, &exponent) = (children.first()?, children.get(1)?);
                let non_integer = cx
                    .graph
                    .number_of(exponent)
                    .is_some_and(|e| !e.is_integer());
                non_integer.then_some((base, vec![(Start::Zero, 2)]))
            } else if Some(op) == asin || Some(op) == acos || Some(op) == atanh {
                children
                    .first()
                    .map(|&g| (g, vec![(Start::MinusOne, 2), (Start::One, 0)]))
            } else if Some(op) == atan || Some(op) == asinh {
                children
                    .first()
                    .map(|&g| (g, vec![(Start::I, 1), (Start::MinusI, -1)]))
            } else if Some(op) == acosh {
                children.first().map(|&g| (g, vec![(Start::One, 2)]))
            } else {
                None
            };
            if let Some(entry) = cuts {
                found.push(entry);
            }
        }
        // Each argument must be a z + b.
        let mut rays: Vec<NodeId> = Vec::new();
        let ray = cx.graph.ops().lookup("ray")?;
        for (g, cuts) in found {
            let mut gens = Gens::default();
            let gz = gens.index(cx.graph, z);
            let poly =
                crate::rules::poly::repr::from_term(cx.graph, &mut gens, g, Limits::default())?;
            if poly.degree_in(gz) != 1 {
                return None;
            }
            let parts = poly.coefficients_in(gz);
            let b = to_term(cx.graph, &gens, parts.first()?);
            let a = to_term(cx.graph, &gens, parts.get(1)?);
            let depends = |graph: &Graph, n: NodeId| {
                graph
                    .symbol_of(z)
                    .is_some_and(|s| graph.depends_on(graph.find(n), s))
            };
            if depends(cx.graph, a) || depends(cx.graph, b) {
                return None;
            }
            let arg_a = build::call(cx.graph, arg_op, &[a]);
            let arg_a = cx.simplify(arg_a);
            if cx.graph.op(arg_a) == arg_op {
                return None;
            }
            for (start, quarter_turns) in cuts {
                let unit = cx.graph.node(self.ops.unit, &[]);
                let s_g = match start {
                    | Start::Zero => cx.graph.int(0),
                    | Start::One => cx.graph.int(1),
                    | Start::MinusOne => cx.graph.int(-1),
                    | Start::I => unit,
                    | Start::MinusI => build::neg(cx.graph, unit),
                };
                // z = (s - b) / a, angle = theta - arg a
                let shifted = build::sub(cx.graph, s_g, b);
                let inverse = build::powi(cx.graph, a, -1);
                let start_z = build::mul(cx.graph, &[shifted, inverse]);
                let start_z = cx.simplify(start_z);
                let pi_node = cx.graph.node(pi, &[]);
                let fraction = cx.graph.num(Number::fraction(quarter_turns, 2)?);
                let theta = build::mul(cx.graph, &[fraction, pi_node]);
                let angle = build::sub(cx.graph, theta, arg_a);
                let angle = cx.simplify(angle);
                let node = build::call(cx.graph, ray, &[start_z, angle]);
                if !rays.iter().any(|&r| cx.graph.same(r, node)) {
                    rays.push(node);
                }
            }
        }
        // A deterministic order: by start point, then angle.
        let mut keyed: Vec<(NodeId, (f64, f64, f64))> = rays
            .into_iter()
            .map(|r| {
                let children = cx.graph.children(r).to_vec();
                let start = value_of(cx.graph, children[0]).unwrap_or_default();
                let angle = value_of(cx.graph, children[1]).map_or(0.0, |a| a.re);
                (r, (start.re, start.im, angle))
            })
            .collect();
        keyed.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap_or(std::cmp::Ordering::Equal));
        let rays: Vec<NodeId> = keyed.into_iter().map(|(r, _)| r).collect();
        Some(build::call(cx.graph, core::LIST, &rays))
    }

    /// Zeros minus poles inside a circle from the exact roots.
    fn count_exactly(
        &self,
        cx: &mut Cx<'_>,
        f: NodeId,
        z: NodeId,
        contour: &Contour,
    ) -> Option<i64> {
        let q = quotient(cx.graph, self.ops, f, z)?;
        let numer = polynomial_quotient(cx.graph, q.numer, z)?;
        let mut count: i64 = 0;
        for (set, sign) in [(&numer, 1_i64), (&q, -1)] {
            for root in poles_of(cx, self.ops, set)? {
                count += sign * i64::from(root.multiplicity) * contour.winding(root.value)?;
            }
        }
        Some(count)
    }

    /// Whether `f` has an essential singularity at `a`: an entire
    /// transcendental function of an argument with a pole at `a`.
    fn essential_at(
        &self,
        cx: &mut Cx<'_>,
        f: NodeId,
        z: NodeId,
        a: NodeId,
    ) -> bool {
        let Some(term) = best(cx.graph, f) else {
            return false;
        };
        let transcendental = [
            self.ops.exp,
            self.ops.sin,
            self.ops.cos,
            self.ops.sinh,
            self.ops.cosh,
        ];
        let mut stack = vec![term];
        while let Some(n) = stack.pop() {
            let children = cx.graph.children(n).to_vec();
            if transcendental.contains(&cx.graph.op(n))
                && let Some(&inner) = children.first()
                && laurent_expansion(cx, inner, z, a, 0).is_some_and(|(v, _)| v < 0)
            {
                return true;
            }
            stack.extend(children);
        }
        false
    }

    /// `∫ f(g(t)) g'(t) dt` along `path(g, t, t0, t1)` with real `t`, as
    /// definite integrals of the real and imaginary parts.
    fn path_integral(
        &self,
        cx: &mut Cx<'_>,
        f: NodeId,
        z: NodeId,
        contour: NodeId,
    ) -> Option<NodeId> {
        let term = best(cx.graph, contour)?;
        if cx.graph.ops().get(cx.graph.op(term)).name.as_ref() != "path" {
            return None;
        }
        let &[gamma, t, t0, t1] = cx.graph.children(term) else {
            return None;
        };
        // The parameter is real: integrate over a fresh real symbol.
        let fresh = cx.graph.interner_mut().fresh_symbol("t");
        cx.graph.assume(fresh, crate::graph::Facts::REAL);
        let s = cx.graph.symbol_node(fresh);
        let gamma = cx.graph.substitute(gamma, t, s);
        let f_term = best(cx.graph, f)?;
        let along = cx.graph.substitute(f_term, z, gamma);
        let velocity = derivative(cx.graph, gamma, s)?;
        let integrand = build::mul(cx.graph, &[along, velocity]);
        let (re, im) = super::split(cx.graph, self.ops, integrand)?;
        let (re, im) = (cx.simplify(re), cx.simplify(im));
        let defint = cx.graph.ops().lookup("defint")?;
        let re_integral = build::call(cx.graph, defint, &[re, s, t0, t1]);
        let im_integral = build::call(cx.graph, defint, &[im, s, t0, t1]);
        Some(build::complex(
            cx.graph,
            self.ops.unit,
            re_integral,
            im_integral,
        ))
    }
}

/// Prepares a term for splitting into real and imaginary parts: powers
/// with non-integer exponents become `exp(e ln b)` (the principal value)
/// and `re`, `im`, `conj`, `abs`, `arg` are replaced by their definitions.
fn desugar(
    graph: &mut Graph,
    ops: Ops,
    node: NodeId,
    memo: &mut HashMap<NodeId, Option<NodeId>>,
) -> Option<NodeId> {
    if let Some(known) = memo.get(&node) {
        return *known;
    }
    let children = graph.children(node).to_vec();
    let result = if children.is_empty() {
        Some(node)
    } else {
        let mut rebuilt = Vec::with_capacity(children.len());
        for c in &children {
            rebuilt.push(desugar(graph, ops, *c, memo)?);
        }
        let op = graph.op(node);
        if let (true, &[w]) = (
            [ops.re, ops.im, ops.conj, ops.abs, ops.arg].contains(&op),
            rebuilt.as_slice(),
        ) {
            let (a, b) = super::split(graph, ops, w)?;
            let minus_b = build::neg(graph, b);
            Some(match op {
                | _ if op == ops.re => a,
                | _ if op == ops.im => b,
                | _ if op == ops.conj => build::complex(graph, ops.unit, a, minus_b),
                | _ if op == ops.abs => {
                    let a2 = build::powi(graph, a, 2);
                    let b2 = build::powi(graph, b, 2);
                    let sum = build::add(graph, &[a2, b2]);
                    // sqrt(a^2 + b^2) as exp(ln(.)/2): the splitter reads the
                    // principal value of that.
                    let half = graph.num(Number::fraction(1, 2)?);
                    let ln = build::call(graph, ops.ln, &[sum]);
                    let product = build::mul(graph, &[half, ln]);
                    build::call(graph, ops.exp, &[product])
                },
                | _ => build::call(graph, ops.atan2, &[b, a]),
            })
        } else if graph.ops().lookup("sqrt") == Some(op) {
            let &[base] = rebuilt.as_slice() else {
                return None;
            };
            let half = graph.num(Number::fraction(1, 2)?);
            let ln = build::call(graph, ops.ln, &[base]);
            let product = build::mul(graph, &[half, ln]);
            Some(build::call(graph, ops.exp, &[product]))
        } else if op == core::POW {
            let &[base, exponent] = rebuilt.as_slice() else {
                return None;
            };
            if graph.number_of(exponent).is_some_and(Number::is_integer) {
                graph.try_node(op, &rebuilt)
            } else {
                let ln = build::call(graph, ops.ln, &[base]);
                let product = build::mul(graph, &[exponent, ln]);
                Some(build::call(graph, ops.exp, &[product]))
            }
        } else {
            graph.try_node(op, &rebuilt)
        }
    };
    memo.insert(node, result);
    result
}

/// A polynomial in `z` with rational coefficients, as a quotient with
/// numerator one (its roots are then its "poles").
fn polynomial_quotient(
    graph: &mut Graph,
    p: NodeId,
    z: NodeId,
) -> Option<Quotient> {
    let mut gens = Gens::default();
    let gz = gens.index(graph, z);
    let r = ratio(graph, &mut gens, p, Limits::default())?;
    if r.numer.support().iter().any(|&g| g != gz) || r.denom.as_constant().is_none() {
        return None;
    }
    let numer: QPoly = r
        .numer
        .univariate_in(gz)?
        .iter()
        .map(Number::to_rational)
        .collect::<Option<_>>()?;
    let (lead, factors) = univariate::factor(&numer);
    let factors = factors
        .into_iter()
        .map(|(f, m)| {
            (
                f.into_iter()
                    .map(|c| (BigRational::from_integer(c), BigRational::zero()))
                    .collect(),
                m,
            )
        })
        .collect();
    Some(Quotient {
        numer: graph.int(1),
        lead: (lead, BigRational::zero()),
        factors,
    })
}

fn mobius(
    graph: &mut Graph,
    node: NodeId,
) -> Option<[NodeId; 4]> {
    let term = best(graph, node)?;
    let rows = graph.children(term).to_vec();
    if graph.op(term) != core::LIST || rows.len() != 2 {
        return None;
    }
    let (r0, r1) = (rows[0], rows[1]);
    if graph.op(r0) != core::LIST || graph.op(r1) != core::LIST {
        return None;
    }
    let (&[a, b], &[c, d]) = (graph.children(r0), graph.children(r1)) else {
        return None;
    };
    Some([a, b, c, d])
}

fn mobius_term(
    graph: &mut Graph,
    [a, b, c, d]: [NodeId; 4],
) -> NodeId {
    let top = build::call(graph, core::LIST, &[a, b]);
    let bottom = build::call(graph, core::LIST, &[c, d]);
    build::call(graph, core::LIST, &[top, bottom])
}

#[cfg(test)]
mod tests {
    use num_complex::Complex64;

    use super::super::complex;
    use super::polygon_winding;
    use crate::rules::testing::simplify;

    fn run(src: &str) -> String {
        simplify(&[complex()], src)
    }

    #[test]
    fn large_polygon_winding_matches_across_worker_counts() {
        let vertices: Vec<_> = (0..65_536)
            .map(|index| {
                let angle = std::f64::consts::TAU * f64::from(index) / 65_536.0;
                Complex64::new(angle.cos(), angle.sin())
            })
            .collect();
        for threads in [1, 2, 4] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            pool.install(|| {
                assert_eq!(
                    polygon_winding(&vertices, Complex64::new(0.0, 0.0)),
                    Some(1)
                );
                assert_eq!(
                    polygon_winding(&vertices, Complex64::new(2.0, 1.0)),
                    Some(0)
                );
                assert_eq!(polygon_winding(&vertices, vertices[51_001]), None);
            });
        }
    }

    #[test]
    fn symbolic_contour_docs_use_the_registered_contract() {
        use crate::kernel::manifest::DocSource;

        let session = crate::api::Session::with_rules(&[complex()]).unwrap();
        let manifest = session.manifest();
        for name in [
            "residue",
            "contour_integral",
            "cauchy_derivative",
            "count_zeros_poles",
            "winding_number",
        ] {
            let info = manifest.ops.iter().find(|op| op.name == name).unwrap();
            assert_eq!(info.doc_source, DocSource::Declared, "{name}");
            assert!(info.doc_path.is_none(), "{name}: {:?}", info.doc_path);
            assert!(info.doc.starts_with(&format!("`{name}(")), "{name}");
        }
    }

    #[test]
    fn poles_and_zeros() {
        assert_eq!(
            run("poles(1/(z^2 + 1), z)"),
            "list(list(I, 1), list(-I, 1))"
        );
        assert_eq!(
            run("poles(z/(z^3 - z^2), z)"),
            "list(list(1, 1), list(0, 1))"
        );
        assert_eq!(run("poles(sin(z)/(z - 1)^2, z)"), "list(list(1, 2))");
        assert_eq!(run("zeros_of(z^2 - 4, z)"), "list(list(2, 1), list(-2, 1))");
    }

    #[test]
    fn residues() {
        assert_eq!(run("residue(1/(z^2 + 1), z, I)"), "-1/2*I");
        assert_eq!(run("residue(exp(z)/z^3, z, 0)"), "1/2");
        assert_eq!(run("residue(1/(z - 1)^2, z, 1)"), "0");
        assert_eq!(run("residue(z^2/(z - 2), z, 2)"), "4");
        assert_eq!(run("residue(1/(z^2 + 1), z, 5)"), "0");
        assert_eq!(run("residue(cos(z)/z, z, 0)"), "1");
    }

    #[test]
    fn contour_integrals() {
        assert_eq!(run("contour_integral(1/z, z, circle(0, 1))"), "2*I*pi");
        assert_eq!(run("contour_integral(1/(z^2 + 1), z, circle(I, 1))"), "pi");
        assert_eq!(run("contour_integral(1/(z^2 + 1), z, circle(0, 2))"), "0");
        assert_eq!(
            run("contour_integral(exp(z)/z^2, z, circle(0, 1))"),
            "2*I*pi"
        );
        assert_eq!(run("contour_integral(z^2, z, circle(0, 1))"), "0");
        // A parametrised path: the unit circle, explicitly.
        assert_eq!(
            run("contour_integral(1/z, z, path(cos(t) + I*sin(t), t, 0, 2*pi))"),
            "2*I*pi"
        );
    }

    #[test]
    fn cauchy_formulas() {
        assert_eq!(run("cauchy_integral(exp(z), z, 0)"), "2*I*pi");
        assert_eq!(run("cauchy_derivative(z^3, z, 1, 2)"), "6*I*pi");
    }

    #[test]
    fn counting_and_radius() {
        assert_eq!(
            run("count_zeros_poles((z - 1/2)*(z - 3)/(z^2 + 1/4), z, circle(0, 1))"),
            "-1"
        );
        assert_eq!(run("count_zeros_poles(z^5 - 1, z, circle(0, 2))"), "5");
        assert_eq!(run("radius_of_convergence(1/(z^2 + 1), z, 0)"), "1");
        assert_eq!(run("radius_of_convergence(1/(1 - z), z, 3)"), "2");
        assert_eq!(run("radius_of_convergence(exp(z), z, 0)"), "oo");
        assert_eq!(run("distance(3*I, 4)"), "5");
    }

    #[test]
    fn singularities() {
        assert_eq!(run("singularity(1/z^2, z, 0)"), "list(pole, 2)");
        assert_eq!(run("singularity(sin(z)/z, z, 0)"), "removable");
        assert_eq!(run("singularity(exp(1/z), z, 0)"), "essential");
        assert_eq!(run("singularity(exp(z), z, 0)"), "regular");
    }

    #[test]
    fn mobius_maps() {
        assert_eq!(
            run("mobius_apply(list(list(1, 1), list(0, 1)), z)"),
            "z + 1"
        );
        assert_eq!(
            run(
                "mobius_apply(mobius_inverse(list(list(2, 1), list(1, 1))), mobius_apply(list(list(2, 1), list(1, 1)), 3))"
            ),
            "3"
        );
        assert_eq!(
            run("mobius_compose(list(list(1, 1), list(0, 1)), list(list(1, 2), list(0, 1)))"),
            "list(list(1, 3), list(0, 1))"
        );
    }

    #[test]
    fn continuation() {
        let text = run("continue_along(1/(1 - z), z, list(0, 1/2*I, I, 3/2*I), 2)");
        assert!(text.contains('I'), "{text}");
    }

    #[test]
    fn analyticity_by_cauchy_riemann() {
        for f in [
            "z^2",
            "exp(z)",
            "z*sin(z)",
            "1/z",
            "(z^2 + 1)/(z - 1)",
            "cos(z)^2 + 3",
            "a*z^2 + b",
            "sqrt(z)",
            "ln(z)",
            "z^(1/3)",
            "5",
            "z",
        ] {
            assert_eq!(run(&format!("check_analytic({f}, z)")), "true", "{f}");
        }
        for f in [
            "conj(z)",
            "abs(z)",
            "re(z)",
            "im(z)",
            "z*conj(z)",
            "abs(z)^2",
            "z + conj(z)",
            "exp(conj(z))",
            "arg(z)",
            "z/conj(z)",
        ] {
            assert_eq!(run(&format!("check_analytic({f}, z)")), "false", "{f}");
        }
        // other variable names
        assert_eq!(run("check_analytic(w^2, w)"), "true");
        assert_eq!(run("check_analytic(conj(w), w)"), "false");
        // Unknown functions cannot be decided.
        let (text, reduced) =
            crate::rules::testing::reduce_with(&[complex()], "check_analytic(g(z), z)", &[]);
        assert!(!reduced, "{text}");
    }

    #[test]
    fn points_inside_contours() {
        assert_eq!(run("is_inside_contour(1/2, circle(0, 1))"), "true");
        assert_eq!(run("is_inside_contour(2, circle(0, 1))"), "false");
        assert_eq!(run("is_inside_contour(1, circle(0, 1))"), "false");
        assert_eq!(run("is_inside_contour(1 + I, circle(1 + I, 1/2))"), "true");
        assert_eq!(run("is_inside_contour(I/2 + 1/2, circle(0, 1))"), "true");
        assert_eq!(
            run("is_inside_contour(sqrt(2)/2 + sqrt(2)/2*I, circle(0, 1))"),
            "false"
        );
        let square = "polygon(list(0, 1, 1 + I, I))";
        let clockwise = "polygon(list(0, I, 1 + I, 1))";
        for contour in [square, clockwise] {
            assert_eq!(
                run(&format!("is_inside_contour(1/2 + I/2, {contour})")),
                "true"
            );
            assert_eq!(run(&format!("is_inside_contour(2, {contour})")), "false");
            assert_eq!(
                run(&format!("is_inside_contour(-1/2 + I/2, {contour})")),
                "false"
            );
            assert_eq!(
                run(&format!("is_inside_contour(1/2 + 2*I, {contour})")),
                "false"
            );
            // vertices and edges are not strictly inside
            assert_eq!(run(&format!("is_inside_contour(0, {contour})")), "false");
            assert_eq!(run(&format!("is_inside_contour(1/2, {contour})")), "false");
            assert_eq!(
                run(&format!("is_inside_contour(1 + I/2, {contour})")),
                "false"
            );
        }
        // A non-convex L: the notch x > 2, y > 2 is outside.
        let ell = "polygon(list(0, 4, 4 + 2*I, 2 + 2*I, 2 + 4*I, 4*I))";
        assert_eq!(run(&format!("is_inside_contour(1 + I, {ell})")), "true");
        assert_eq!(run(&format!("is_inside_contour(3 + 3*I, {ell})")), "false");
        assert_eq!(run(&format!("is_inside_contour(1 + 3*I, {ell})")), "true");
        assert_eq!(run(&format!("is_inside_contour(3 + I, {ell})")), "true");
        assert_eq!(run(&format!("is_inside_contour(5 + I, {ell})")), "false");
        // a triangle
        assert_eq!(
            run("is_inside_contour(1 + I/2, polygon(list(0, 3, 3*I)))"),
            "true"
        );
        assert_eq!(
            run("is_inside_contour(2 + 2*I, polygon(list(0, 3, 3*I)))"),
            "false"
        );
        // a symbolic point is undecided
        let (text, reduced) = crate::rules::testing::reduce_with(
            &[complex()],
            "is_inside_contour(a, circle(0, 1))",
            &[],
        );
        assert!(!reduced, "{text}");
    }

    #[test]
    fn polygon_winding_is_translation_and_scale_invariant() {
        for (origin, span) in [
            (Complex64::new(1e12, -1e12), 1.0),
            (Complex64::new(0.0, 0.0), 1e-200),
            (Complex64::new(0.0, 0.0), 1e200),
            (Complex64::new(-1e308, -1e308), 1e308),
        ] {
            let delta = Complex64::new(span, span);
            let mut vertices = [
                origin,
                origin + Complex64::new(span, 0.0),
                origin + delta,
                origin + delta,
                origin + Complex64::new(0.0, span),
            ];
            let inside = origin + delta / 2.0;
            let outside = origin - delta / 2.0;
            assert_eq!(polygon_winding(&vertices, inside), Some(1));
            assert_eq!(polygon_winding(&vertices, outside), Some(0));
            assert_eq!(polygon_winding(&vertices, origin), None);
            assert_eq!(
                polygon_winding(&vertices, origin + Complex64::new(span / 2.0, 0.0)),
                None
            );
            vertices.reverse();
            assert_eq!(polygon_winding(&vertices, inside), Some(-1));
        }
        let huge = [
            Complex64::new(-1e308, -1e308),
            Complex64::new(1e308, -1e308),
            Complex64::new(1e308, 1e308),
            Complex64::new(-1e308, 1e308),
        ];
        assert_eq!(polygon_winding(&huge, Complex64::new(0.0, 0.0)), Some(1));
    }

    #[test]
    fn winding_resolves_small_circles_and_translated_polygons_in_the_graph() {
        assert_eq!(run("winding_number(0, circle(0, 1/10000000000))"), "1");
        assert_eq!(
            run("winding_number(1/5000000000, circle(0, 1/10000000000))"),
            "0"
        );
        let translated =
            "polygon(list(1000000000000, 1000000000001, 1000000000001+I, 1000000000000+I))";
        assert_eq!(
            run(&format!(
                "winding_number(2000000000001/2+I/2, {translated})"
            )),
            "1"
        );
    }

    #[test]
    fn winding_numbers() {
        assert_eq!(run("winding_number(0, circle(0, 1))"), "1");
        assert_eq!(run("winding_number(3, circle(0, 1))"), "0");
        assert_eq!(
            run("winding_number(1/2 + I/2, polygon(list(0, 1, 1 + I, I)))"),
            "1"
        );
        assert_eq!(
            run("winding_number(1/2 + I/2, polygon(list(0, I, 1 + I, 1)))"),
            "-1"
        );
        assert_eq!(run("winding_number(5, polygon(list(0, 1, 1 + I, I)))"), "0");
        // traversed twice
        assert_eq!(
            run("winding_number(1/2 + I/2, polygon(list(0, 1, 1 + I, I, 0, 1, 1 + I, I)))"),
            "2"
        );
        // a point on the contour has no winding number
        let (text, reduced) = crate::rules::testing::reduce_with(
            &[complex()],
            "winding_number(1/2, polygon(list(0, 1, 1 + I, I)))",
            &[],
        );
        assert!(!reduced, "{text}");
    }

    #[test]
    fn residue_theorem_over_polygons() {
        let square = "polygon(list(-1 - I, 1 - I, 1 + I, -1 + I))";
        let clockwise = "polygon(list(-1 - I, -1 + I, 1 + I, 1 - I))";
        assert_eq!(
            run(&format!("contour_integral(1/z, z, {square})")),
            "2*I*pi"
        );
        assert_eq!(
            run(&format!("contour_integral(1/z, z, {clockwise})")),
            "-2*I*pi"
        );
        assert_eq!(
            run(&format!("contour_integral(exp(z)/z^2, z, {square})")),
            "2*I*pi"
        );
        assert_eq!(
            run(&format!("contour_integral(z^3 + 2*z, z, {square})")),
            "0"
        );
        // 1/(z^2 + 1) has poles at ±I; a rectangle around the upper one
        assert_eq!(
            run("contour_integral(1/(z^2 + 1), z, polygon(list(-1, 1, 1 + 2*I, -1 + 2*I)))"),
            "pi"
        );
        assert_eq!(
            run(
                "contour_integral(1/(z^2 + 1), z, polygon(list(-2 - 2*I, 2 - 2*I, 2 + 2*I, -2 + 2*I)))"
            ),
            "0"
        );
        // a triangle around 1 and 2 but not 0
        assert_eq!(
            run(
                "contour_integral(1/(z*(z - 1)*(z - 2)), z, polygon(list(1/2 - I, 3 - I, 1 + 3*I)))"
            ),
            "-I*pi"
        );
        // twice around
        assert_eq!(
            run(
                "contour_integral(1/z, z, polygon(list(-1 - I, 1 - I, 1 + I, -1 + I, -1 - I, 1 - I, 1 + I, -1 + I)))"
            ),
            "4*I*pi"
        );
        // the circle agrees with the polygon
        assert_eq!(
            run("contour_integral(1/(z - 1/2), z, circle(0, 1))"),
            run("contour_integral(1/(z - 1/2), z, polygon(list(-1 - I, 1 - I, 1 + I, -1 + I)))")
        );
        // a pole on the contour: undefined
        let (text, reduced) = crate::rules::testing::reduce_with(
            &[complex()],
            "contour_integral(1/z, z, polygon(list(0, 1, 1 + I)))",
            &[],
        );
        assert!(!reduced, "{text}");
        let (text, reduced) = crate::rules::testing::reduce_with(
            &[complex()],
            "contour_integral(1/(z - 1), z, polygon(list(0, 2, 2*I)))",
            &[],
        );
        assert!(!reduced, "{text}");
        // explicit residue sums
        assert_eq!(
            run("contour_integral_residue_theorem(1/(z^2 + 1), z, list(I))"),
            "pi"
        );
        assert_eq!(
            run("contour_integral_residue_theorem(1/(z^2 + 1), z, list(I, -I))"),
            "0"
        );
        assert_eq!(
            run("contour_integral_residue_theorem(exp(z)/z^2, z, list(0))"),
            "2*I*pi"
        );
        assert_eq!(
            run("contour_integral_residue_theorem(z/(z - 1)/(z - 2), z, list(1, 2))"),
            "2*I*pi"
        );
        assert_eq!(run("contour_integral_residue_theorem(1/z, z, list())"), "0");
    }

    #[test]
    fn argument_principle_over_polygons() {
        let square = "polygon(list(-2 - 2*I, 2 - 2*I, 2 + 2*I, -2 + 2*I))";
        assert_eq!(
            run(&format!("count_zeros_poles(z^5 - 1, z, {square})")),
            "5"
        );
        assert_eq!(
            run(
                "count_zeros_poles(z^5 - 1, z, polygon(list(-1/2 - I/2, 1/2 - I/2, 1/2 + I/2, -1/2 + I/2)))"
            ),
            "0"
        );
        assert_eq!(
            run(
                "count_zeros_poles((z - 1/2)*(z - 3)/(z^2 + 1/4), z, polygon(list(-1 - I, 1 - I, 1 + I, -1 + I)))"
            ),
            "-1"
        );
        assert_eq!(
            run(
                "count_zeros_poles((z - 1/2)*(z - 3)/(z^2 + 1/4), z, polygon(list(-1 - I, -1 + I, 1 + I, 1 - I)))"
            ),
            "1"
        );
        assert_eq!(
            run("count_zeros_poles(1/z^3, z, polygon(list(-1 - I, 1 - I, 1 + I, -1 + I)))"),
            "-3"
        );
        // transcendental numerator: exp has no zeros
        assert_eq!(
            run(
                "count_zeros_poles(exp(z)/(z - 1/2)^2, z, polygon(list(-1 - I, 1 - I, 1 + I, -1 + I)))"
            ),
            "-2"
        );
        // a zero on the contour is undefined
        let (text, reduced) = crate::rules::testing::reduce_with(
            &[complex()],
            "count_zeros_poles(z - 1, z, polygon(list(-1 - I, 1 - I, 1 + I, -1 + I)))",
            &[],
        );
        assert!(!reduced, "{text}");
    }

    #[test]
    fn branch_cuts() {
        assert_eq!(run("branch_cut(ln(z), z)"), "list(ray(0, pi))");
        assert_eq!(run("branch_cut(sqrt(z - 1), z)"), "list(ray(1, pi))");
        assert_eq!(run("branch_cut(z^(1/3) + 1, z)"), "list(ray(0, pi))");
        assert_eq!(run("branch_cut(ln(2*z + 4), z)"), "list(ray(-2, pi))");
        assert_eq!(run("branch_cut(ln(I*z), z)"), "list(ray(0, 1/2*pi))");
        assert_eq!(run("branch_cut(ln(-z), z)"), "list(ray(0, 0))");
        assert_eq!(run("branch_cut(z^2 + exp(z) + 1/z, z)"), "list()");
        assert_eq!(run("branch_cut(z^(-2), z)"), "list()");
        assert_eq!(run("branch_cut(acosh(z), z)"), "list(ray(1, pi))");
        assert_eq!(
            run("branch_cut(asin(z), z)"),
            "list(ray(-1, pi), ray(1, 0))"
        );
        assert_eq!(
            run("branch_cut(atan(z), z)"),
            "list(ray(-I, -1/2*pi), ray(I, 1/2*pi))"
        );
        // a sum collects the cuts of both terms
        assert_eq!(
            run("branch_cut(sqrt(z) + ln(z - 2), z)"),
            "list(ray(0, pi), ray(2, pi))"
        );
        assert_eq!(
            run("branch_cut(ln(z - 2) + sqrt(z), z)"),
            "list(ray(0, pi), ray(2, pi))"
        );
        // a non-linear argument is not handled
        let (text, reduced) =
            crate::rules::testing::reduce_with(&[complex()], "branch_cut(ln(z^2 + 1), z)", &[]);
        assert!(!reduced, "{text}");
    }

    /// The principal value really jumps across the reported cut and is
    /// continuous across the plane elsewhere.
    #[test]
    fn reported_cuts_are_where_the_function_jumps() {
        use std::collections::HashMap;

        use num_complex::Complex64;

        use crate::graph::Engine;
        use crate::graph::Graph;
        let mut g = Graph::new();
        let engine = Engine::install(&mut g, &[complex()]).unwrap_or_else(|e| panic!("{e}"));
        let _ = engine;
        let z = g.interner_mut().symbol("z");
        for (f, start, angle) in [
            ("ln(z)", Complex64::new(0.0, 0.0), std::f64::consts::PI),
            (
                "sqrt(z - 1)",
                Complex64::new(1.0, 0.0),
                std::f64::consts::PI,
            ),
            (
                "ln(2*z + 4)",
                Complex64::new(-2.0, 0.0),
                std::f64::consts::PI,
            ),
            ("ln(-z)", Complex64::new(0.0, 0.0), 0.0),
        ] {
            let node = g.parse(f).unwrap_or_else(|e| panic!("{e}"));
            let at = |g: &Graph, p: Complex64| {
                g.eval_complex(node, &HashMap::from([(z, p)]))
                    .unwrap_or(Complex64::new(f64::NAN, f64::NAN))
            };
            let direction = Complex64::from_polar(1.0, angle);
            let normal = direction * Complex64::new(0.0, 1.0);
            let on_cut = start + direction * 1.7;
            let jump = (at(&g, on_cut + normal * 1e-9) - at(&g, on_cut - normal * 1e-9)).norm();
            assert!(jump > 1.0, "{f}: jump {jump} across the cut");
            // across the opposite ray the function is continuous
            let off_cut = start - direction * 1.7;
            let smooth = (at(&g, off_cut + normal * 1e-9) - at(&g, off_cut - normal * 1e-9)).norm();
            assert!(smooth < 1e-6, "{f}: jump {smooth} off the cut");
        }
    }

    #[test]
    fn cauchy_riemann_cartesian_uses_xy_and_removable_entire_and_complex_poles() {
        // #219: cauchy_riemann_cartesian uses x, y without gensym # suffix
        assert_eq!(
            run("cauchy_riemann_cartesian(z*conj(z), z)"),
            "list(2*x, 2*y)"
        );
        assert!(!run("cauchy_riemann_cartesian(z^2*conj(z), z)").contains('#'));

        // #234: is_entire returns true for removable singularities
        for f in [
            "z^2/z",
            "(z^2 - 1)/(z - 1)",
            "(exp(z) - 1)/z",
            "(cos(z) - 1)/z",
        ] {
            assert_eq!(run(&format!("is_entire({f}, z)")), "true", "{f}");
        }

        // #429: poles and residue_trig_integral with complex denominator coefficients
        assert_eq!(run("poles(1/(z - I), z)"), "list(list(I, 1))");
        let two_poles = run("poles(1/((z - I)*(z - 2)), z)");
        assert!(
            two_poles.contains('I') && two_poles.contains('2'),
            "{two_poles}"
        );
        let trig = run("residue_trig_integral(1/(2 + sin(theta)), theta)");
        assert!(!trig.contains("residue_trig_integral("), "{trig}");
    }

    #[test]
    fn surface_arithmetic_preserves_poles_and_zeros() {
        // #229: surface arithmetic operators (`divide`, `sub`, `neg`) work identically
        use crate::graph::Budget;
        use crate::graph::Engine;
        use crate::graph::Env;
        use crate::graph::Graph;
        use crate::graph::NodeId;
        use crate::graph::Saturate;
        use crate::rules::complex::best;
        use crate::rules::complex::build;
        let mut g = Graph::new();
        let engine = Engine::install(&mut g, &[complex()]).unwrap();
        let z = g.sym("z");
        let one = g.int(1);
        let div = g.ops().lookup("divide").unwrap();
        let sub = g.ops().lookup("sub").unwrap();
        let poles_op = g.ops().lookup("poles").unwrap();
        let entire_op = g.ops().lookup("is_entire").unwrap();
        let zeros_op = g.ops().lookup("zeros_of").unwrap();
        let z_minus_1 = g.node(sub, &[z, one]);
        let inv_zm1 = g.node(div, &[one, z_minus_1]);
        let p_req = g.node(poles_op, &[inv_zm1, z]);
        let inv_z = g.node(div, &[one, z]);
        let e_req = g.node(entire_op, &[inv_z, z]);
        let z2 = build::powi(&mut g, z, 2);
        let z2_minus_1 = g.node(sub, &[z2, one]);
        let z_req = g.node(zeros_op, &[z2_minus_1, z]);
        engine.run(
            &mut g,
            &[p_req, e_req, z_req],
            &Env::symbolic(),
            &Saturate,
            &Budget::default(),
        );
        let get = |g: &mut Graph, r: NodeId| {
            let node = best(g, r).unwrap_or(r);
            g.display(node)
        };
        assert_eq!(get(&mut g, p_req), "list(list(1, 1))");
        assert_eq!(get(&mut g, e_req), "false");
        assert_eq!(get(&mut g, z_req), "list(list(1, 1), list(-1, 1))");
    }
}
