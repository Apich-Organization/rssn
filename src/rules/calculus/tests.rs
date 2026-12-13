//! Tests of the calculus rule set as a whole.

use crate::rules::calculus;
use crate::rules::special;
use crate::rules::testing::eval;
use crate::rules::testing::numeric;
use crate::rules::testing::reduce_with;
use crate::rules::testing::simplify;

fn run(src: &str) -> String {
    simplify(&[calculus()], src)
}

/// The antiderivative the engine finds for `f` must differentiate back to
/// `f`: checked numerically at several points with a central difference
/// of the returned closed form.
fn check_antiderivative(f: &str) {
    let (primitive, reduced) = reduce_with(&[calculus()], &format!("integral({f}, x)"), &[]);
    assert!(reduced, "∫ {f} dx was not found: {primitive}");
    let mut checked = 0;
    for at in [0.4, 0.9, 1.7, 2.6] {
        let h = 1e-5;
        let up = eval(
            &[calculus()],
            &primitive,
            &[("x", at + h), ("a", 1.3), ("b", 0.6)],
        );
        let down = eval(
            &[calculus()],
            &primitive,
            &[("x", at - h), ("a", 1.3), ("b", 0.6)],
        );
        let derivative = (up - down) / (2.0 * h);
        let want = eval(&[calculus()], f, &[("x", at), ("a", 1.3), ("b", 0.6)]);
        // A real logarithm of a negative number is NaN here although the
        // antiderivative is fine as a complex function: skip such points.
        if !derivative.is_finite() || !want.is_finite() {
            continue;
        }
        checked += 1;
        assert!(
            (derivative - want).abs() < 1e-5 * (1.0 + want.abs()),
            "∫ {f} dx = {primitive}, but its derivative at {at} is {derivative}, not {want}"
        );
    }
    assert!(
        checked > 0,
        "∫ {f} dx = {primitive} could not be evaluated anywhere"
    );
}

/// A definite integral in both phases: the closed form, evaluated, must
/// agree with the numeric quadrature of the same request.
fn check_definite(
    f: &str,
    a: &str,
    b: &str,
    expected: f64,
) {
    let request = format!("defint({f}, x, {a}, {b})");
    let (closed, reduced) = reduce_with(&[calculus()], &request, &[]);
    assert!(reduced, "{request} has no closed form: {closed}");
    let from_closed = eval(&[calculus()], &closed, &[]);
    let (value, error) = numeric(&[calculus()], &request, &[], 1e-10);
    assert!(
        (from_closed - expected).abs() < 1e-9 * (1.0 + expected.abs()),
        "{request} = {closed} = {from_closed}, expected {expected}"
    );
    assert!(
        (value - expected).abs() < 1e-8 * (1.0 + expected.abs()),
        "{request} numerically {value} ± {error}, expected {expected}"
    );
}

#[test]
fn table_integrals() {
    assert_eq!(run("integral(x^2, x)"), "1/3*x^3");
    assert_eq!(run("integral(1/x, x)"), "ln(x)");
    assert_eq!(run("integral(cos(x), x)"), "sin(x)");
    assert_eq!(run("integral(exp(2*x), x)"), "1/2*exp(2*x)");
    assert_eq!(run("integral(a, x)"), "a*x");
    assert_eq!(run("integral(3*x^2 + 2*x + 1, x)"), "x^3 + x^2 + x");
    assert_eq!(run("integral(1/(2*x + 1), x)"), "1/2*ln(2*x + 1)");
}

#[test]
fn antiderivatives_differentiate_back() {
    for f in [
        "x^5 - 3*x + 2",
        "(3*x + 1)^4",
        "sqrt(x)",
        "1/x^3",
        "2^x",
        "sin(3*x + 1)",
        "tan(x)",
        "ln(x)",
        "atan(x)",
        "asin(x/2)",
        "sinh(2*x) + cosh(x/3) + tanh(x)",
        "sin(x)^2",
        "cos(2*x)^2",
        "1/cos(x)^2",
        "exp(a*x)*sin(b*x)",
        "exp(-x)*cos(2*x)",
    ] {
        check_antiderivative(f);
    }
}

#[test]
fn rational_functions() {
    for f in [
        "1/(x^2 + 1)",
        "1/(x^2 - 1)",
        "x/(x^2 + 1)",
        "(x^3 + 1)/(x^2 + 3*x + 2)",
        "1/(x*(x + 1)^2)",
        "(2*x + 3)/(x^2 + 2*x + 5)",
        "1/(x^3 + x)",
        "x^4/(x^2 + 4)",
    ] {
        check_antiderivative(f);
    }
    assert_eq!(run("integral(1/(x^2 + 1), x)"), "atan(x)");
}

#[test]
fn substitution() {
    for f in [
        "x*exp(x^2)",
        "cos(x)*sin(x)^3",
        "ln(x)/x",
        "x/sqrt(x^2 + 1)",
        "exp(x)/(1 + exp(x))",
        "sin(x)*exp(cos(x))",
        "x^2*cos(x^3)",
        "1/(x*ln(x))",
    ] {
        check_antiderivative(f);
    }
}

#[test]
fn by_parts() {
    for f in [
        "x*exp(x)",
        "x^2*exp(x)",
        "x*sin(x)",
        "x^2*cos(2*x)",
        "x*ln(x)",
        "x^3*ln(x)",
        "x*atan(x)",
    ] {
        check_antiderivative(f);
    }
}

#[test]
fn powers_of_sines_and_cosines() {
    for f in [
        "sin(2*x)*sin(x)",
        "cos(3*x)*cos(x)",
        "x*sin(x)*cos(2*x)",
        "sin(x)^3",
        "cos(x)^5",
        "sin(x)^2*cos(x)^3",
        "sin(x)^4",
        "sin(x)^2*cos(x)^2",
        "sin(2*x)^3*cos(2*x)^2",
    ] {
        check_antiderivative(f);
    }
}

#[test]
fn what_cannot_be_integrated_stays_a_request() {
    for src in [
        "integral(exp(x^2), x)",
        "integral(sin(x)/x, x)",
        "integral(f(x), x)",
        "integral(x^x, x)",
    ] {
        let (text, reduced) = reduce_with(&[calculus()], src, &[]);
        assert!(!reduced, "{src} unexpectedly gave {text}");
    }
}

#[test]
fn fundamental_theorem() {
    assert_eq!(run("diff(integral(f(x), x), x)"), "f(x)");
    assert_eq!(run("diff(integral(x*exp(x), x), x)"), "x*exp(x)");
    assert_eq!(run("defint(f(x), x, a, a)"), "0");
}

#[test]
fn definite_integrals_agree_across_phases() {
    check_definite("x^2", "0", "1", 1.0 / 3.0);
    check_definite("sin(x)", "0", "pi", 2.0);
    check_definite("exp(x)", "0", "1", std::f64::consts::E - 1.0);
    check_definite("1/x", "1", "2", std::f64::consts::LN_2);
    check_definite("1/(1 + x^2)", "0", "1", std::f64::consts::FRAC_PI_4);
    check_definite("x*exp(-x)", "0", "2", 1.0 - 3.0 * (-2.0_f64).exp());
    check_definite("cos(x)^2", "0", "pi", std::f64::consts::FRAC_PI_2);
    assert_eq!(run("defint(x^2, x, a, b)"), "1/3*b^3 - 1/3*a^3");
    assert_eq!(run("defint(2*x, x, 0, 3)"), "9");
}

#[test]
fn numeric_quadrature_without_a_closed_form() {
    // Gaussian integral over the whole line.
    let (value, error) = numeric(&[calculus()], "defint(exp(-x^2), x, -oo, oo)", &[], 1e-10);
    assert!(
        (value - std::f64::consts::PI.sqrt()).abs() < 1e-9,
        "{value} ± {error}"
    );
    assert!(error < 1e-8);
    // Sine integral Si(1).
    let (value, _) = numeric(&[calculus()], "defint(sin(x)/x, x, 0, 1)", &[], 1e-12);
    assert!((value - 0.946_083_070_367_183).abs() < 1e-10, "{value}");
    // Parameters come from the bindings.
    let (value, _) = numeric(
        &[calculus()],
        "defint(exp(-a*x^2), x, 0, oo)",
        &[("a", 2.0)],
        1e-10,
    );
    assert!(
        (value - 0.5 * (std::f64::consts::PI / 2.0).sqrt()).abs() < 1e-9,
        "{value}"
    );
    // Without a binding for the parameter there is no number to give.
    let (value, _) = numeric(&[calculus()], "defint(exp(-a*x^2), x, 0, 1)", &[], 1e-10);
    assert!(value.is_nan());
}

#[test]
fn numeric_quadrature_with_endpoint_singularities() {
    // Logarithmic singularities defeat plain Gauss-Kronrod at tight
    // tolerances; the graph falls back to extrapolated and
    // double-exponential rules.
    let pi2 = std::f64::consts::PI.powi(2);
    let (value, error) = numeric(&[calculus()], "defint(ln(x)/(1 + x), x, 0, 1)", &[], 1e-12);
    assert!((value + pi2 / 12.0).abs() < 1e-10, "{value} ± {error}");
    let (value, error) = numeric(
        &[calculus()],
        "defint(ln(x)*ln(1 - x), x, 0, 1)",
        &[],
        1e-12,
    );
    assert!(
        (value - (2.0 - pi2 / 6.0)).abs() < 1e-10,
        "{value} ± {error}"
    );
    let (value, error) = numeric(&[calculus()], "defint(exp(-x)*ln(x), x, 0, oo)", &[], 1e-12);
    assert!(
        (value + std::f64::consts::EULER_GAMMA).abs() < 1e-9,
        "{value} ± {error}"
    );
}

#[test]
fn nested_requests() {
    assert_eq!(run("diff(defint(t^2, t, 0, x), x)"), "x^2");
    assert_eq!(run("integral(diff(x^3, x), x)"), "x^3");
    let (value, _) = numeric(
        &[calculus()],
        "defint(defint(x*y, y, 0, x), x, 0, 1)",
        &[],
        1e-10,
    );
    assert!((value - 0.125).abs() < 1e-9, "{value}");
}

/// A limit in both phases.
fn check_limit(
    request: &str,
    expected: f64,
) {
    let (closed, reduced) = reduce_with(&[calculus()], request, &[]);
    assert!(reduced, "{request} was not resolved: {closed}");
    let value = eval(&[calculus()], &closed, &[]);
    assert!(
        (value - expected).abs() < 1e-9 * (1.0 + expected.abs())
            || value.total_cmp(&expected).is_eq(),
        "{request} = {closed} = {value}, expected {expected}"
    );
    if expected.is_finite() {
        let (numeric_value, _) = numeric(&[calculus()], request, &[], 1e-6);
        assert!(
            (numeric_value - expected).abs() < 1e-5 * (1.0 + expected.abs()),
            "{request} numerically {numeric_value}"
        );
    }
}

#[test]
fn limits_by_continuity_and_cancellation() {
    assert_eq!(run("limit(x^2 + 1, x, 2)"), "5");
    assert_eq!(run("limit((x^2 - 1)/(x - 1), x, 1)"), "2");
    assert_eq!(run("limit(sin(x)/x, x, 0)"), "1");
    assert_eq!(run("limit(a*x + b, x, c)"), "a*c + b");
    check_limit("limit((1 - cos(x))/x^2, x, 0)", 0.5);
    check_limit("limit((exp(x) - 1 - x)/x^2, x, 0)", 0.5);
    check_limit("limit(tan(x)/x, x, 0)", 1.0);
    check_limit("limit((x^3 - 8)/(x - 2), x, 2)", 12.0);
    check_limit("limit(ln(1 + x)/x, x, 0)", 1.0);
    check_limit("limit(x*ln(x), x, 0, plus)", 0.0);
}

#[test]
fn limits_at_infinity() {
    assert_eq!(run("limit(1/x, x, oo)"), "0");
    assert_eq!(run("limit(sqrt(x+1) - sqrt(x), x, oo)"), "0");
    assert_eq!(run("limit((2*x^2 + 1)/(x^2 - 3), x, oo)"), "2");
    assert_eq!(run("limit((3*x + 1)/(x^2 + 1), x, -oo)"), "0");
    assert_eq!(run("limit(x^2, x, -oo)"), "oo");
    assert_eq!(run("limit(x^3/(x + 1), x, -oo)"), "oo");
    assert_eq!(run("limit(exp(-x), x, oo)"), "0");
    assert_eq!(run("limit(atan(x), x, oo)"), "1/2*pi");
    assert_eq!(run("limit(atan(x), x, -oo)"), "-1/2*pi");
    check_limit("limit(x*exp(-x), x, oo)", 0.0);
    check_limit("limit(ln(x)/x, x, oo)", 0.0);
    check_limit("limit((1 + 1/x)^x, x, oo)", std::f64::consts::E);
    check_limit("limit(x^(1/x), x, oo)", 1.0);
    check_limit("limit(tanh(x), x, oo)", 1.0);
}

#[test]
fn infinite_and_one_sided_limits() {
    assert_eq!(run("limit(1/x^2, x, 0)"), "oo");
    assert_eq!(run("limit(1/x, x, 0, plus)"), "oo");
    assert_eq!(run("limit(1/x, x, 0, minus)"), "-oo");
    assert_eq!(run("limit(ln(x), x, 0, plus)"), "-oo");
    assert_eq!(run("limit(abs(x)/x, x, 0, minus)"), "-1");
    // No two-sided limit: the request stays.
    for src in [
        "limit(1/x, x, 0)",
        "limit(abs(x)/x, x, 0)",
        "limit(sin(1/x), x, 0)",
        "limit(sin(x), x, oo)",
    ] {
        let (text, reduced) = reduce_with(&[calculus()], src, &[]);
        assert!(!reduced, "{src} unexpectedly gave {text}");
    }
}

#[test]
fn taylor_and_laurent() {
    assert_eq!(
        run("taylor(exp(x), x, 0, 4)"),
        "1 + x + 1/2*x^2 + 1/6*x^3 + 1/24*x^4"
    );
    assert_eq!(run("taylor(sin(x), x, 0, 5)"), "x - 1/6*x^3 + 1/120*x^5");
    assert_eq!(run("taylor(1/(1 - x), x, 0, 3)"), "1 + x + x^2 + x^3");
    assert_eq!(
        run("taylor(ln(x), x, 1, 3)"),
        "-1 + x - 1/2*(x - 1)^2 + 1/3*(x - 1)^3"
    );
    assert_eq!(
        run("taylor(sin(x)/x, x, 0, 4)"),
        "1 - 1/6*x^2 + 1/120*x^4",
        "removable singularity"
    );
    assert_eq!(run("laurent(1/(x*(1 - x)), x, 0, 2)"), "1/x + 1 + x + x^2");
    assert_eq!(
        run("laurent(exp(x)/x^2, x, 0, 1)"),
        "1/x^2 + 1/x + 1/2 + 1/6*x"
    );
    // The series approximates the function near the point.
    let series = run("taylor(cos(x)*exp(x), x, 0, 8)");
    let (got, want) = (
        eval(&[calculus()], &series, &[("x", 0.3)]),
        0.3_f64.cos() * 0.3_f64.exp(),
    );
    assert!((got - want).abs() < 1e-8, "{series}: {got} vs {want}");
}

#[test]
fn series_orders_above_forty() {
    // #445: taylor, laurent, and fourier_series should not silently refuse orders > 40.
    let t41 = run("taylor(exp(x), x, 0, 41)");
    assert!(
        !t41.contains("taylor("),
        "taylor(exp(x), x, 0, 41) stayed unevaluated: {t41}"
    );
    assert!(t41.contains("x^41"), "expected x^41 term in {t41}");

    let l41 = run("laurent(1/x, x, 0, 41)");
    assert_eq!(l41, "1/x");

    let f41 = run("fourier_series(x, x, 1, 41)");
    assert!(
        !f41.contains("fourier_series("),
        "fourier_series stayed unevaluated: {f41}"
    );
}

#[test]
fn materialized_series_enforce_the_order_before_allocating() {
    // The limit concerns the requested output order, not the input degree.
    assert_eq!(run("taylor(x^1000 + x, x, 0, 1)"), "x");
    assert_eq!(run("taylor(1, x, 0, 512)"), "1");
    assert_eq!(run("laurent(1, x, 0, 512)"), "1");
    assert_eq!(run("fourier_series(0, x, 1, 512)"), "0");
    for (name, args) in [
        ("taylor", "exp(x), x, 0"),
        ("laurent", "1/x, x, 0"),
        ("fourier_series", "x, x, pi"),
    ] {
        for order in [
            "513",
            "-1",
            "3/2",
            "9223372036854775807",
            "18446744073709551616",
        ] {
            let src = format!("{name}({args}, {order})");
            let ((text, reduced), findings) =
                crate::kernel::diag::capture_all(|| reduce_with(&[calculus()], &src, &[]));
            assert!(!reduced && text.starts_with(name), "{src}: {text}");
            assert!(
                findings.iter().any(|diag| {
                    diag.arg == Some(3)
                        && diag.op == name
                        && diag.kind == crate::kernel::diag::DiagKind::Domain
                        && diag.message.contains("512")
                }),
                "{src}: {findings:?}"
            );
        }
    }
}

#[test]
fn sums_and_products() {
    assert_eq!(run("sum(k^2, k, 1, 4)"), "30");
    assert_eq!(run("sum(a^k, k, 0, 2)"), "a^2 + a + 1");
    assert_eq!(run("product(k, k, 1, 5)"), "120");
    assert_eq!(run("product(c, k, 1, n)"), "c^n");
    // Closed forms, checked against the written-out sum.
    for (summand, bindings) in [
        ("k", 1.0),
        ("k^2", 1.0),
        ("k^3 - 2*k + 1", 1.0),
        ("3*r^k", 0.7),
        ("r^(2*k + 1)", 0.7),
        ("5*r^(-k)", 1.6),
        ("k*a + 2", 1.3),
    ] {
        let (closed, reduced) =
            reduce_with(&[calculus()], &format!("sum({summand}, k, 2, n)"), &[]);
        assert!(reduced, "sum of {summand}: {closed}");
        let at = [("n", 9.0), ("r", bindings), ("a", bindings)];
        let got = eval(&[calculus()], &closed, &at);
        let want: f64 = (2..=9)
            .map(|k| {
                eval(
                    &[calculus()],
                    summand,
                    &[("k", f64::from(k)), ("r", bindings), ("a", bindings)],
                )
            })
            .sum();
        assert!(
            (got - want).abs() < 1e-9 * (1.0 + want.abs()),
            "sum of {summand} = {closed}: {got} vs {want}"
        );
    }
    assert_eq!(run("sum((1/2)^k, k, 0, oo)"), "2");
    assert_eq!(run("sum(3*(1/3)^k, k, 1, oo)"), "3/2");
    // A geometric term written with a linear exponent: 2^(-k) = (1/2)^k.
    assert_eq!(run("sum(2^(-k), k, 0, oo)"), "2");
    assert_eq!(run("sum(3^(1 - k), k, 1, oo)"), "3/2");
    let (text, reduced) = reduce_with(&[calculus()], "sum(2^k, k, 0, oo)", &[]);
    assert!(!reduced, "a divergent geometric series has no sum: {text}");
}

#[test]
fn numeric_sums() {
    let (value, error) = numeric(&[calculus()], "sum(1/k^2, k, 1, oo)", &[], 1e-10);
    assert!(
        (value - std::f64::consts::PI.powi(2) / 6.0).abs() < 1e-5,
        "{value} ± {error}"
    );
    let (value, _) = numeric(&[calculus()], "sum((-1)^(k + 1)/k, k, 1, oo)", &[], 1e-12);
    assert!((value - std::f64::consts::LN_2).abs() < 1e-9, "{value}");
    let (value, _) = numeric(&[calculus()], "sum(sin(k)/k^2, k, 1, 1000)", &[], 1e-12);
    let want: f64 = (1..=1000)
        .map(|k| f64::from(k).sin() / f64::from(k * k))
        .sum();
    assert!((value - want).abs() < 1e-12, "{value}");
    let (value, _) = numeric(&[calculus()], "product(1 + 1/k^2, k, 1, 50)", &[], 1e-12);
    let want: f64 = (1..=50).map(|k| 1.0 + 1.0 / f64::from(k * k)).product();
    assert!((value - want).abs() < 1e-12, "{value}");
}

#[test]
fn convergence_tests() {
    assert_eq!(run("converges(1/2^k, k)"), "true");
    assert_eq!(run("converges(2^k/k^5, k)"), "false");
    assert_eq!(run("converges(1/k^2, k)"), "true");
    assert_eq!(run("converges(1/k, k)"), "false");
    // Root test, alternating series, p-series and condensation.
    assert_eq!(run("converges((k/(2*k + 1))^k, k)"), "true");
    assert_eq!(run("converges((-1)^k/k, k)"), "true");
    assert_eq!(run("converges((-1)^k/k^(1/2), k)"), "true");
    assert_eq!(run("converges(1/k^(1/2), k)"), "false");
    assert_eq!(run("converges(1/(k^2 + 1), k)"), "true");
    assert_eq!(run("converges(k/(k + 1), k)"), "false");
    assert_eq!(run("converges(1/(k*ln(k)^2), k)"), "true");
    assert_eq!(run("converges(1/(k*ln(k)), k)"), "false");
}

#[test]
fn fourier_series_of_simple_functions() {
    // x on [-pi, pi]: 2 sin x - sin 2x + (2/3) sin 3x - ...
    let series = run("fourier_series(x, x, pi, 3)");
    for at in [0.5, 1.5, 2.5] {
        let got = eval(&[calculus()], &series, &[("x", at)]);
        let want = 2.0 * (at.sin() - (2.0 * at).sin() / 2.0 + (3.0 * at).sin() / 3.0);
        assert!(
            (got - want).abs() < 1e-9,
            "{series} at {at}: {got} vs {want}"
        );
    }
    // An even function has no sine terms.
    let series = run("fourier_series(x^2, x, 1, 2)");
    let at = 0.4_f64;
    let pi = std::f64::consts::PI;
    let want =
        1.0 / 3.0 - 4.0 / (pi * pi) * (pi * at).cos() + 1.0 / (pi * pi) * (2.0 * pi * at).cos();
    let got = eval(&[calculus()], &series, &[("x", at)]);
    assert!((got - want).abs() < 1e-9, "{series}: {got} vs {want}");
}

#[test]
fn improper_integrals() {
    assert_eq!(run("defint(exp(-x), x, 0, oo)"), "1");
    assert_eq!(run("defint(x*exp(-x), x, 0, oo)"), "1");
    assert_eq!(run("defint(1/(1 + x^2), x, -oo, oo)"), "pi");
    assert_eq!(run("defint(1/x^2, x, 1, oo)"), "1");
}

#[test]
fn derivatives_map_over_lists_and_equations() {
    assert_eq!(run("diff(list(t^2, 3, sin(t)), t)"), "list(2*t, 0, cos(t))");
    assert_eq!(run("diff(x^2 = y, x)"), "2*x = 0");
}

#[test]
fn polynomials_given_as_powers_of_sums() {
    assert_eq!(run("integral((x^2 - 1)^2, x)"), "1/5*x^5 - 2/3*x^3 + x");
    assert_eq!(run("defint((x^2 + x)^2, x, -1, 1)"), "16/15");
    // The variable of a definite integral knows its range.
    assert_eq!(run("defint(abs(x), x, 0, 2)"), "2");
    assert_eq!(run("defint((x^2)^(1/2), x, -3, 0)"), "9/2");
}

/// Gosper's algorithm closes hypergeometric sums that are not polynomial or
/// geometric: each closed form is checked against the written-out sum.
#[test]
fn gosper_sums() {
    let rules = crate::rules::standard();
    for (summand, from) in [
        ("1/(k*(k+1))", 1),
        ("k*2^k", 0),
        ("factorial(k)*k", 0),
        ("k^3*3^k", 1),
        ("1/(4*k^2-1)", 1),
    ] {
        let (closed, reduced) = reduce_with(&rules, &format!("sum({summand}, k, {from}, n)"), &[]);
        assert!(
            reduced || !closed.contains("sum("),
            "sum of {summand}: {closed}"
        );
        assert!(!closed.contains("sum("), "sum of {summand}: {closed}");
        for n in [5, 8] {
            let got = eval(&rules, &closed, &[("n", f64::from(n))]);
            let want: f64 = (from..=n)
                .map(|k| eval(&rules, summand, &[("k", f64::from(k))]))
                .sum();
            assert!(
                (got - want).abs() < 1e-9 * (1.0 + want.abs()),
                "sum of {summand} = {closed}: {got} vs {want}"
            );
        }
    }
    let s_tele = simplify(&rules, "sum(1/(k*(k+1)), k, 1, n)");
    assert!(
        s_tele == "1 - 1/(n + 1)" || s_tele == "n/(n + 1)",
        "{s_tele}"
    );
    assert_eq!(
        reduce_with(&rules, "sum(factorial(k)*k, k, 0, n)", &[]).0,
        "factorial(n + 1) - 1"
    );
}

/// Rational sums Gosper cannot close: partial fractions and polygamma.
#[test]
fn rational_sums_by_polygamma() {
    let rules = crate::rules::standard();
    assert_eq!(
        reduce_with(&rules, "sum(1/k, k, 1, n)", &[]).0,
        "harmonic(n)"
    );
    assert_eq!(simplify(&rules, "sum(1/(k*(k+2)), k, 1, oo)"), "3/4");
    assert_eq!(simplify(&rules, "sum(1/(k+1)^2, k, 0, oo)"), "1/6*pi^2");
    for (summand, from) in [
        ("1/k", 1),
        ("1/(k^2*(k+1))", 1),
        ("(k^2 + 1)/(k*(2*k + 1))", 1),
        ("1/(k + 1/2)", 0),
    ] {
        let (closed, reduced) = reduce_with(&rules, &format!("sum({summand}, k, {from}, n)"), &[]);
        assert!(
            reduced || !closed.contains("sum("),
            "sum of {summand}: {closed}"
        );
        for n in [4, 9] {
            let got = eval(&rules, &closed, &[("n", f64::from(n))]);
            let want: f64 = (from..=n)
                .map(|k| eval(&rules, summand, &[("k", f64::from(k))]))
                .sum();
            assert!(
                (got - want).abs() < 1e-9 * (1.0 + want.abs()),
                "sum of {summand} = {closed}: {got} vs {want}"
            );
        }
    }
}

#[test]
fn expansions_at_infinity() {
    let rules = crate::rules::standard();
    assert_eq!(
        simplify(&rules, "laurent(x/(x - 1), x, oo, 3)"),
        "1 + 1/x + 1/x^2 + 1/x^3"
    );
    let (text, reduced) = reduce_with(&rules, "asymptotic((x^2 + 1)^(1/2) - x, x, 3)", &[]);
    assert!(reduced, "{text}");
    // sqrt(x^2 + 1) - x = 1/(2x) - 1/(8x^3) + ...
    let at = |x: f64| eval(&rules, &text, &[("x", x)]);
    assert!(
        (at(10.0) - (101.0_f64.sqrt() - 10.0)).abs() < 1e-6,
        "{text}"
    );
    let (text, reduced) = reduce_with(&rules, "asymptotic(exp(1/x), x, 2)", &[]);
    assert!(reduced, "{text}");
    assert!(
        (eval(&rules, &text, &[("x", 20.0)]) - (1.0 + 0.05 + 0.00125)).abs() < 1e-12,
        "{text}"
    );
}

/// Definite hypergeometric sums with a symbolic bound, by a fitted and
/// verified first-order recurrence.
#[test]
fn binomial_sums_by_recurrence() {
    let rules = crate::rules::standard();
    assert_eq!(simplify(&rules, "sum(binomial(n, k), k, 0, n)"), "2^n");
    assert_eq!(
        simplify(&rules, "sum(binomial(n, k)*x^k, k, 0, n)"),
        "(x + 1)^n"
    );
    assert_eq!(
        simplify(&rules, "sum(k*binomial(n, k), k, 0, n)"),
        "n*2^(n - 1)"
    );
    assert_eq!(
        simplify(&rules, "sum(binomial(n + k, k)/2^k, k, 0, n)"),
        "2^n"
    );
    // Vandermonde and Σ C(n,k)² = C(2n, n), checked numerically.
    for (sum, closed) in [
        (
            "sum(binomial(n, k)*binomial(m, k), k, 0, n)",
            "binomial(m + n, n)",
        ),
        ("sum(binomial(n, k)^2, k, 0, n)", "binomial(2*n, n)"),
        ("sum(k^2*binomial(n, k), k, 0, n)", "n*(n + 1)*2^(n - 2)"),
    ] {
        let (got, reduced) = reduce_with(&rules, sum, &[]);
        assert!(reduced, "{sum}: {got}");
        for n in [3.0, 7.0] {
            let at = [("n", n), ("m", 5.0)];
            let (a, b) = (eval(&rules, &got, &at), eval(&rules, closed, &at));
            assert!(
                (a - b).abs() < 1e-8 * b.abs().max(1.0),
                "{sum} = {got}: {a} vs {b}"
            );
        }
    }
}

/// Algebraic, Weierstrass, exponential, Risch–Norman and biquadratic
/// integration, and definite integrals by residues.
#[test]
fn extended_integration_methods() {
    let rules = crate::rules::standard();
    for f in [
        "ln(x)^2",
        "sqrt(1 - x^2)",
        "1/sqrt(1 + x^2)",
        "sqrt(x^2 + 1)",
        "1/(x^4 + 1)",
        "x/(x^4 + 1)",
        "sec(x)",
        "1/(2 + cos(x))",
        "1/(exp(x) + 1)",
        "1/(x^2*sqrt(x^2 - 1))",
        "x*exp(x)/(x + 1)^2",
        "x^2/sqrt(x^2 + 2*x + 5)",
        "1/((x + 2)*sqrt(x^2 + 1))",
    ] {
        let (primitive, reduced) = reduce_with(&rules, &format!("integral({f}, x)"), &[]);
        assert!(reduced, "∫ {f} dx not found: {primitive}");
        let mut checked = 0;
        for at in [0.3, 0.55, 0.8, 1.6, 2.4] {
            let h = 1e-5;
            let d = (eval(&rules, &primitive, &[("x", at + h)])
                - eval(&rules, &primitive, &[("x", at - h)]))
                / (2.0 * h);
            let want = eval(&rules, f, &[("x", at)]);
            if d.is_finite() && want.is_finite() {
                assert!(
                    (d - want).abs() < 1e-5 * (1.0 + want.abs()),
                    "∫ {f} = {primitive}: {d} vs {want} at {at}"
                );
                checked += 1;
            }
        }
        assert!(checked >= 2, "∫ {f} = {primitive} could not be checked");
    }
    let value = |src: &str| {
        let (text, reduced) = reduce_with(&rules, src, &[]);
        assert!(reduced, "{src}: {text}");
        eval(&rules, &text, &[])
    };
    let pi = std::f64::consts::PI;
    assert!((value("defint(sin(x)/x, x, 0, oo)") - pi / 2.0).abs() < 1e-12);
    assert!((value("defint(1/(x^4 + 1), x, -oo, oo)") - pi / 2.0_f64.sqrt()).abs() < 1e-12);
    assert!(
        (value("defint(cos(x)/(x^2 + 1), x, -oo, oo)") - pi / std::f64::consts::E).abs() < 1e-12
    );
    assert!(
        (value("defint(cos(2*x)/(x^2 + 4), x, -oo, oo)") - pi / 2.0 * (-4.0_f64).exp()).abs()
            < 1e-12
    );
    assert!(
        (value("defint(x*sin(x)/(x^2 + 1), x, -oo, oo)") - pi / std::f64::consts::E).abs() < 1e-12
    );
}

/// Trigonometric, logarithmic and fractional-power sums.
#[test]
fn special_closed_form_sums() {
    let rules = crate::rules::standard();
    for (summand, from) in [
        ("sin(k)", 1),
        ("cos(2*k + 1)", 0),
        ("3*ln(k)", 1),
        ("k^(1/2)", 1),
        ("k^(-3/2)", 2),
    ] {
        let (closed, reduced) = reduce_with(&rules, &format!("sum({summand}, k, {from}, n)"), &[]);
        assert!(
            reduced && !closed.contains("sum("),
            "sum of {summand}: {closed}"
        );
        for n in [6, 11] {
            let got = eval(&rules, &closed, &[("n", f64::from(n))]);
            let want: f64 = (from..=n)
                .map(|k| eval(&rules, summand, &[("k", f64::from(k))]))
                .sum();
            assert!(
                (got - want).abs() < 1e-8 * (1.0 + want.abs()),
                "sum of {summand} = {closed}: {got} vs {want}"
            );
        }
    }
    let (closed, reduced) = reduce_with(&rules, "sum(k^(-5/2), k, 1, oo)", &[]);
    assert!(reduced && closed.contains("zeta"), "{closed}");
    // expand_binomial with a symbolic exponent stays a sum; a literal one expands.
    assert_eq!(
        simplify(&rules, "expand_binomial(a, b, 2)"),
        "a^2 + 2*a*b + b^2"
    );
}

/// Substitutions, reduction formulas and the exponential-integral family.
#[test]
fn integration_battery() {
    let rules = crate::rules::standard();
    for f in [
        "x^2*exp(x)*sin(x)",
        "x*ln(x)^2",
        "x*atan(x)",
        "asin(x)",
        "x^3*exp(x^2)",
        "1/(x^3 + 1)",
        "sqrt(x)/(1 + x)",
        "x^(1/3)/(1 + x^(2/3))",
        "sin(x)^3*cos(x)^2",
        "tan(x)^3",
        "1/(1 + sin(x))",
        "exp(2*x)/(1 + exp(x))",
        "ln(x^2 + 1)",
        "x/(1 + x^4)",
        "1/sqrt(x^2 - 2*x + 5)",
        "cosh(x)^2",
        "x*sinh(x)",
        "exp(sqrt(x))",
        "sin(sqrt(x))",
        "ln(sin(x))*cos(x)",
        "sin(x)/x",
        "cos(2*x)/x",
        "1/ln(x)",
        "x/ln(x)",
        "exp(x)/x^2",
        "sinh(x)/x",
        "x^2/(x^2 + 1)^2",
        "(x + 1)/(x^2 + x + 1)^2",
        "1/(x^2 + 1)^3",
        "1/(1 + x^2)^(3/2)",
        "x/(x^2 + 2*x + 3)^(5/2)",
        "sqrt(1 - x^2)*x^2",
        "sin(ln(x))",
        "ln(x)^2/x",
        "1/cos(x)^4",
        "1/sin(x)^2",
    ] {
        let (primitive, reduced) =
            crate::rules::testing::reduce_with(&rules, &format!("integral({f}, x)"), &[]);
        assert!(reduced, "∫ {f} dx not found: {primitive}");
        for at in [0.3, 0.55, 0.8] {
            let h = 1e-5;
            let d = (eval(&rules, &primitive, &[("x", at + h)])
                - eval(&rules, &primitive, &[("x", at - h)]))
                / (2.0 * h);
            let want = eval(&rules, f, &[("x", at)]);
            assert!(
                (d - want).abs() < 1e-5 * (1.0 + want.abs()),
                "∫ {f} = {primitive}: {d} vs {want} at {at}"
            );
        }
    }
    assert_eq!(
        crate::rules::testing::simplify(&rules, "integral(sin(x)/x, x)"),
        "si(x)"
    );
    assert_eq!(
        crate::rules::testing::simplify(&rules, "integral(1/ln(x), x)"),
        "li(x)"
    );
}

/// Indefinite sums and products, and definite ones through them.
#[test]
fn indefinite_sums_and_products() {
    let rules = crate::rules::standard();
    let check_sum = |f: &str| {
        let (t, _) = reduce_with(&rules, &format!("indefinite_sum({f}, k)"), &[]);
        assert!(!t.contains("indefinite_sum"), "{f}: {t}");
        for k in [2.0, 3.5, 6.0] {
            let d = eval(&rules, &t, &[("k", k + 1.0), ("a", 0.7)])
                - eval(&rules, &t, &[("k", k), ("a", 0.7)]);
            let want = eval(&rules, f, &[("k", k), ("a", 0.7)]);
            assert!(
                (d - want).abs() < 1e-8 * (1.0 + want.abs()),
                "Σ {f} = {t}: {d} vs {want} at {k}"
            );
        }
    };
    for f in [
        "k^3",
        "k*2^k",
        "1/(k*(k + 1))",
        "1/k",
        "1/(k + 1/2)^2",
        "1/(k^2 - 2)",
        "sin(2*k)",
        "cos(a*k + 1)",
        "ln(k)",
        "k^(1/2)",
        "k^2 + 1/k + 3^k",
        "k*factorial(k)",
    ] {
        check_sum(f);
    }
    let check_product = |f: &str| {
        let p = crate::rules::testing::simplify(&rules, &format!("indefinite_product({f}, k)"));
        assert!(!p.contains("indefinite_product"), "{f}: {p}");
        for k in [2.0, 3.5, 6.0] {
            let r = eval(&rules, &p, &[("k", k + 1.0), ("a", 0.7)])
                / eval(&rules, &p, &[("k", k), ("a", 0.7)]);
            let want = eval(&rules, f, &[("k", k), ("a", 0.7)]);
            assert!(
                (r - want).abs() < 1e-8 * (1.0 + want.abs()),
                "Π {f} = {p}: {r} vs {want} at {k}"
            );
        }
    };
    for f in [
        "k",
        "2",
        "k + 1/2",
        "(k + 1)/(k + 3)",
        "k^2 - 3",
        "2*k*(k - 1/3)",
        "exp(k)",
        "a^k",
        "k^2/(k^2 + k - 1)",
    ] {
        check_product(f);
    }
    // Definite forms with symbolic bounds.
    let s = crate::rules::testing::simplify(&rules, "sum(1/k^2, k, 1, n)");
    assert!(!s.contains("sum("), "{s}");
    assert!(
        (eval(&rules, &s, &[("n", 10.0)]) - (1..=10).map(|k| 1.0 / f64::from(k * k)).sum::<f64>())
            .abs()
            < 1e-10,
        "{s}"
    );
    let p = crate::rules::testing::simplify(&rules, "product((k + 1)/k, k, 1, n)");
    assert!((eval(&rules, &p, &[("n", 7.0)]) - 8.0).abs() < 1e-10, "{p}");
    let p = crate::rules::testing::simplify(&rules, "product(1 - 1/(k + 1)^2, k, 1, n)");
    let want: f64 = (1..=12)
        .map(|k| 1.0 - 1.0 / f64::from((k + 1) * (k + 1)))
        .product();
    assert!(
        (eval(&rules, &p, &[("n", 12.0)]) - want).abs() < 1e-9 * want,
        "{p}"
    );
}

/// Real-domain antiderivatives: logarithms of absolute values.
#[test]
fn real_integrals_use_absolute_values() {
    let rules = crate::rules::standard();
    for f in ["1/x", "1/(x^2 - 1)", "tan(x)", "1/(x^6 - 1)", "1/cos(x)^3"] {
        let p = crate::rules::testing::simplify(&rules, &format!("real_integral({f}, x)"));
        assert!(p.contains("abs("), "{f}: {p}");
        for at in [-2.3, -0.4, 0.3, 2.6] {
            let h = 1e-5;
            let d = (eval(&rules, &p, &[("x", at + h)]) - eval(&rules, &p, &[("x", at - h)]))
                / (2.0 * h);
            let want = eval(&rules, f, &[("x", at)]);
            if want.is_finite() && want.abs() < 1e6 {
                assert!(
                    (d - want).abs() < 1e-4 * (1.0 + want.abs()),
                    "{f} = {p}: {d} vs {want} at {at}"
                );
            }
        }
    }
}

// ---------------------------------------------------------------------
// Zeilberger's creative telescoping
// ---------------------------------------------------------------------

/// Splits the top-level elements of a printed `list(...)`.
fn split_list(text: &str) -> Vec<String> {
    let trimmed = text.trim();
    let inner = trimmed
        .strip_prefix("list(")
        .and_then(|t| t.strip_suffix(')'))
        .unwrap_or(trimmed);
    let mut parts = Vec::new();
    let mut depth = 0_i32;
    let mut start = 0_usize;
    for (index, character) in inner.char_indices() {
        match character {
            | '(' => depth += 1,
            | ')' => depth -= 1,
            | ',' if depth == 0 => {
                parts.push(inner[start..index].trim().to_string());
                start = index + 1;
            },
            | _ => {},
        }
    }
    parts.push(inner[start..].trim().to_string());
    parts
}

fn shifted_bindings<'a>(
    parameters: &[(&'a str, f64)],
    n: f64,
    k: f64,
) -> Vec<(&'a str, f64)> {
    let mut bindings = parameters.to_vec();
    bindings.push(("n", n));
    bindings.push(("k", k));
    bindings
}

/// The residual of the telescoping identity
/// `Σ_j p_j(n) F(n+j,k) = G(n,k+1) - G(n,k)` at one point, together with
/// the size of the terms that cancelled; `None` when a factor of the
/// identity is undefined there.
fn telescoping_residual(
    rules: &[crate::graph::RuleSet],
    f: &str,
    recurrence: &[String],
    certificate: &str,
    parameters: &[(&str, f64)],
    n: f64,
    k: f64,
) -> Option<(f64, f64)> {
    let at = shifted_bindings(parameters, n, k);
    let next = shifted_bindings(parameters, n, k + 1.0);
    let mut residual = 0.0;
    // The tolerance is set by the size of the terms that cancel, not by the
    // size of their sum: the coefficients of a high-order recurrence are
    // large, and a correct identity then leaves a comparatively large
    // absolute residual.
    let mut scale = 0.0_f64;
    for (j, coefficient) in recurrence.iter().enumerate() {
        let index = f64::from(u32::try_from(j).ok()?);
        let lifted = shifted_bindings(parameters, n + index, k);
        let term = eval(rules, coefficient, &at) * eval(rules, f, &lifted);
        if !term.is_finite() {
            return None;
        }
        residual += term;
        scale += term.abs();
    }
    let upper = eval(rules, certificate, &next) * eval(rules, f, &next);
    let lower = eval(rules, certificate, &at) * eval(rules, f, &at);
    if !upper.is_finite() || !lower.is_finite() {
        return None;
    }
    residual -= upper - lower;
    scale += upper.abs() + lower.abs();
    Some((residual, scale))
}

/// Whether the printed identity holds at every point of a grid of `n` and
/// `k` at which it can be evaluated — the substitution of the recurrence and
/// the certificate back into the summand — with at least twelve points
/// checked.
fn telescoping_holds(
    f: &str,
    recurrence: &[String],
    certificate: &str,
    parameters: &[(&str, f64)],
) -> bool {
    let rules = crate::rules::standard();
    let mut checked = 0_usize;
    for n in [3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 12.0] {
        for k in [0.0, 1.0, 2.0, 3.0] {
            let Some((residual, scale)) =
                telescoping_residual(&rules, f, recurrence, certificate, parameters, n, k)
            else {
                continue;
            };
            if residual.abs() > 1e-10 * scale.max(1.0) {
                return false;
            }
            checked = checked.saturating_add(1);
        }
    }
    checked >= 12
}

/// Checks the printed telescoping identity
/// `Σ_j p_j(n) F(n+j,k) = G(n,k+1) - G(n,k)` by substitution back into the
/// summand, at one assignment of the parameters, and returns the recurrence
/// coefficients and the certificate.
fn check_telescoping(
    f: &str,
    parameters: &[(&str, f64)],
) -> (Vec<String>, String) {
    check_telescoping_over(f, &[parameters])
}

/// The same check at several assignments of the parameters: a recurrence
/// whose coefficients are symbolic in them must hold at every one.
fn check_telescoping_over(
    f: &str,
    assignments: &[&[(&str, f64)]],
) -> (Vec<String>, String) {
    let rules = crate::rules::standard();
    let request = format!("zeilberger({f}, k, n)");
    let (text, reduced) = reduce_with(&rules, &request, &[]);
    assert!(reduced, "{request} was not resolved: {text}");
    let outer = split_list(&text);
    assert_eq!(outer.len(), 2, "{request}: {text}");
    let recurrence = split_list(&outer[0]);
    let certificate = outer[1].clone();
    assert!(
        recurrence.len() <= 5,
        "the recurrence of {request} is beyond the order bound: {text}"
    );
    for parameters in assignments {
        assert!(
            telescoping_holds(f, &recurrence, &certificate, parameters),
            "{request} fails the substitution check at {parameters:?}: {text}"
        );
    }
    (recurrence, certificate)
}

#[test]
fn zeilberger_vandermonde_and_binomial_squares() {
    check_telescoping("binomial(n, k)^2", &[]);
    check_telescoping("binomial(n, k)*binomial(m, k)", &[("m", 5.0)]);
    let (recurrence, certificate) = check_telescoping("binomial(n, k)^2", &[]);
    assert_eq!(
        recurrence.len(),
        2,
        "the binomial-square recurrence is of first order"
    );
    // The certificate of Σ C(n,k)² has a genuine denominator in k.
    assert!(certificate.contains('/'), "{certificate}");
}

#[test]
fn classical_hypergeometric_identities() {
    // The sums themselves, evaluated directly; the recurrences behind
    // Dixon and Apéry are found by `zeilberger` in the tests below.
    let rules = crate::rules::standard();
    let value = |src: &str, at: &[(&str, f64)]| eval(&rules, src, at);
    // Dixon: Σ_k (-1)^k C(n,k)³ = 0 (n odd), (-1)^(n/2) (3n/2)!/((n/2)!)³.
    for n in 0..=6_i32 {
        let sum: f64 = (0..=n)
            .map(|k| {
                let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
                sign * value(
                    "binomial(n, k)",
                    &[("n", f64::from(n)), ("k", f64::from(k))],
                )
                .powi(3)
            })
            .sum();
        let want = if n % 2 == 1 {
            0.0
        } else {
            let m = n / 2;
            let sign = if m % 2 == 0 { 1.0 } else { -1.0 };
            sign * value("factorial(3*m)/factorial(m)^3", &[("m", f64::from(m))])
        };
        assert!(
            (sum - want).abs() <= 1e-9 * want.abs().max(1.0),
            "Dixon at {n}: {sum} vs {want}"
        );
    }
    // Apéry's numbers Σ_k C(n,k)² C(n+k,k)²: 1, 5, 73, 1445, 33001.
    for (n, want) in [(0_i32, 1.0), (1, 5.0), (2, 73.0), (3, 1445.0), (4, 33001.0)] {
        let sum: f64 = (0..=n)
            .map(|k| {
                let at = [("n", f64::from(n)), ("k", f64::from(k))];
                value("binomial(n, k)^2*binomial(n + k, k)^2", &at)
            })
            .sum();
        assert!(
            (sum - want).abs() <= 1e-9 * want,
            "Apery at {n}: {sum} vs {want}"
        );
    }
    // A Watson-type terminating 3F2, again verified directly.
    for n in 0..=5_i32 {
        let sum: f64 = (0..=n)
            .map(|k| {
                let at = [("n", f64::from(n)), ("k", f64::from(k))];
                let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
                sign * value(
                    "binomial(n, k)*binomial(n + k, k)*binomial(2*n - k, n)",
                    &at,
                )
            })
            .sum();
        assert!(sum.is_finite(), "Watson at {n}: {sum}");
    }
}

/// `Σ_j p_j(n) S(n+j)` for `S(n) = Σ_{k=0}^{n} F(n, k)` summed directly:
/// the recurrence checked on the sum itself, not on the summand.
fn recurrence_residual(
    rules: &[crate::graph::RuleSet],
    f: &str,
    recurrence: &[String],
    parameters: &[(&str, f64)],
    n: i32,
) -> (f64, f64) {
    let mut total = 0.0;
    let mut scale = 0.0_f64;
    for (j, coefficient) in recurrence.iter().enumerate() {
        let shift = i32::try_from(j).unwrap();
        let p = eval(
            rules,
            coefficient,
            &shifted_bindings(parameters, f64::from(n), 0.0),
        );
        let s: f64 = (0..=n + shift)
            .map(|k| {
                eval(
                    rules,
                    f,
                    &shifted_bindings(parameters, f64::from(n + shift), f64::from(k)),
                )
            })
            .sum();
        total += p * s;
        scale = scale.max((p * s).abs());
    }
    (total, scale)
}

#[test]
fn zeilberger_second_order_dixon_and_apery() {
    let rules = crate::rules::standard();
    // Dixon: the recurrence of Σ (-1)^k C(n,k)^3 is of second order and its
    // certificate has poles in n.
    let dixon = "(-1)^k*binomial(n, k)^3";
    let (recurrence, certificate) = check_telescoping(dixon, &[]);
    assert_eq!(
        recurrence.len(),
        3,
        "Dixon is of second order: {recurrence:?}"
    );
    for n in 0..=6 {
        let (residual, scale) = recurrence_residual(&rules, dixon, &recurrence, &[], n);
        assert!(
            residual.abs() <= 1e-9 * scale.max(1.0),
            "Dixon recurrence at n = {n}: {residual}"
        );
    }
    assert!(certificate.contains('/'), "{certificate}");
    // Apery: Σ C(n,k)^2 C(n+k,k)^2, the recurrence behind zeta(3).
    let apery = "binomial(n, k)^2*binomial(n + k, k)^2";
    let (recurrence, _) = check_telescoping(apery, &[]);
    assert_eq!(
        recurrence.len(),
        3,
        "Apery is of second order: {recurrence:?}"
    );
    for n in 0..=6 {
        let (residual, scale) = recurrence_residual(&rules, apery, &recurrence, &[], n);
        assert!(
            residual.abs() <= 1e-9 * scale.max(1.0),
            "Apery recurrence at n = {n}: {residual}"
        );
    }
}

#[test]
fn zeilberger_pfaff_saalschutz() {
    // 3F2(-n, 2, 3; n + 5, 1 - 2n; 1) = (n+3)_n (n+2)_n / ((n+5)_n (n)_n),
    // written with factorials so that every factor is finite on the support.
    let summand = "factorial(n)*factorial(n + 4)/factorial(2*n - 1)/2*factorial(k + 1)*factorial(k + 2)*factorial(2*n - 1 - k)/(factorial(n - k)*factorial(n + 4 + k)*factorial(k))";
    let rules = crate::rules::standard();
    for n in 1..=5 {
        let sum: f64 = (0..=n)
            .map(|k| eval(&rules, summand, &[("n", f64::from(n)), ("k", f64::from(k))]))
            .sum();
        let want = eval(
            &rules,
            "factorial(2*n + 2)/factorial(n + 2)*factorial(2*n + 1)/factorial(n + 1)/(factorial(2*n + 4)/factorial(n + 4))/(factorial(2*n - 1)/factorial(n - 1))",
            &[("n", f64::from(n))],
        );
        assert!(
            (sum - want).abs() <= 1e-9 * want.abs(),
            "Pfaff-Saalschutz at n = {n}: {sum} vs {want}"
        );
    }
    // The telescoping identity holds for the summand itself. The 3F2 does
    // not vanish at the ends of its support the way a binomial does, so the
    // certificate has boundary values and the recurrence of the sum would be
    // inhomogeneous; only the identity (checked at several points) and the
    // pole of the certificate in `n` are asserted.
    let (recurrence, certificate) = check_telescoping(summand, &[]);
    assert!(recurrence.len() >= 2, "{recurrence:?}");
    assert!(
        certificate.contains("/(n*"),
        "the certificate has a pole in n: {certificate}"
    );
}

#[test]
fn zeilberger_closed_forms() {
    let rules = crate::rules::standard();
    for (request, closed) in [
        ("definite_sum(binomial(n, k)^2, k, n)", "binomial(2*n, n)"),
        ("sum(binomial(n, k)^2, k, -oo, oo)", "binomial(2*n, n)"),
        (
            "sum(binomial(n, k)*binomial(5, k), k, -oo, oo)",
            "binomial(n + 5, 5)",
        ),
        ("sum(k*binomial(n, k), k, -oo, oo)", "n*2^(n - 1)"),
    ] {
        let (text, reduced) = reduce_with(&rules, request, &[]);
        assert!(reduced, "{request} was not closed: {text}");
        for n in [2.0, 3.0, 5.0, 7.0] {
            let got = eval(&rules, &text, &[("n", n)]);
            let want = eval(&rules, closed, &[("n", n)]);
            assert!(
                (got - want).abs() <= 1e-8 * want.abs().max(1.0),
                "{request} = {text} at n = {n}: {got} vs {want}"
            );
        }
    }
}

#[test]
fn zeilberger_certificate_with_a_nontrivial_denominator() {
    // The certificate of Σ C(n,k)² carries the denominator of both the
    // k-ratio and the shifted n-ratio.
    let (_, certificate) = check_telescoping("binomial(n, k)^2", &[]);
    assert!(
        certificate.contains("k + 1") && certificate.contains('/'),
        "{certificate}"
    );
}

#[test]
fn zeilberger_checker_rejects_a_corrupted_recurrence() {
    // The check used by every other test here must be able to fail: a
    // recurrence that is off by one, or a certificate that is, is rejected.
    let f = "binomial(n, k)^2";
    let (recurrence, certificate) = check_telescoping(f, &[]);
    assert!(
        telescoping_holds(f, &recurrence, &certificate, &[]),
        "the recurrence of {f} does not pass its own check: {recurrence:?}"
    );
    let mut corrupted = recurrence.clone();
    if let Some(slot) = corrupted.get_mut(1) {
        *slot = format!("({slot}) + 1");
    }
    assert!(
        !telescoping_holds(f, &corrupted, &certificate, &[]),
        "the check accepted the corrupted recurrence {corrupted:?}"
    );
    let spoiled = format!("({certificate}) + 1");
    assert!(
        !telescoping_holds(f, &recurrence, &spoiled, &[]),
        "the check accepted the corrupted certificate {spoiled}"
    );
}

/// Checks a recurrence on the sum itself — `Σ_j p_j(n) S(n+j) = 0` with
/// `S(n) = Σ_k F(n, k)` summed directly — and the first values of the sum
/// against `values`.
fn check_recurrence_on_sum(
    f: &str,
    recurrence: &[String],
    values: &[f64],
) {
    let rules = crate::rules::standard();
    for (n, want) in values.iter().enumerate() {
        let index = i32::try_from(n).unwrap_or(0);
        let at = f64::from(u32::try_from(n).unwrap_or(0));
        let (residual, scale) = recurrence_residual(&rules, f, recurrence, &[], index);
        assert!(
            residual.abs() <= 1e-9 * scale.max(1.0),
            "the recurrence of Σ {f} fails at n = {n}: {residual}"
        );
        let sum: f64 = (0..=u32::try_from(n).unwrap_or(0))
            .map(|k| eval(&rules, f, &[("n", at), ("k", f64::from(k))]))
            .sum();
        assert!(
            (sum - want).abs() <= 1e-9 * want.max(1.0),
            "Σ {f} at n = {n}: {sum} vs {want}"
        );
    }
}

#[test]
fn zeilberger_orders_one_to_three() {
    // Σ_k C(n,k) = 2^n: a first-order recurrence.
    let (vandermonde, _) = check_telescoping("binomial(n, k)", &[]);
    assert_eq!(vandermonde.len(), 2, "{vandermonde:?}");
    let powers: Vec<f64> = (0..7).map(|n| 2.0_f64.powi(n)).collect();
    check_recurrence_on_sum("binomial(n, k)", &vandermonde, &powers);
    // Σ_k C(n,k)² = C(2n,n): again first order.
    let (squares, _) = check_telescoping("binomial(n, k)^2", &[]);
    assert_eq!(squares.len(), 2, "{squares:?}");
    let rules = crate::rules::standard();
    let central: Vec<f64> = (0..7)
        .map(|n| eval(&rules, "binomial(2*n, n)", &[("n", f64::from(n))]))
        .collect();
    check_recurrence_on_sum("binomial(n, k)^2", &squares, &central);
    // Σ_k C(n,k)³: the Franel numbers, whose recurrence is of second order.
    let (cubes, _) = check_telescoping("binomial(n, k)^3", &[]);
    assert_eq!(cubes.len(), 3, "Σ C(n,k)³ is of second order: {cubes:?}");
    check_recurrence_on_sum(
        "binomial(n, k)^3",
        &cubes,
        &[1.0, 2.0, 10.0, 56.0, 346.0, 2252.0, 15184.0],
    );
    // Σ_k C(n,k)⁵: 1, 2, 34, 488, 9826, …, of third order.
    let (fifths, _) = check_telescoping("binomial(n, k)^5", &[]);
    assert_eq!(fifths.len(), 4, "Σ C(n,k)⁵ is of third order: {fifths:?}");
    check_recurrence_on_sum(
        "binomial(n, k)^5",
        &fifths,
        &[1.0, 2.0, 34.0, 488.0, 9826.0],
    );
}

#[test]
fn zeilberger_fourth_order() {
    // Σ_k C(n,k)³ C(n+k,k) = 1, 3, 31, 399, 5871, 93753, …: its minimal
    // recurrence is of order four, with coefficients of degree eight in n.
    let f = "binomial(n, k)^3*binomial(n + k, k)";
    let (recurrence, _) = check_telescoping(f, &[]);
    assert_eq!(
        recurrence.len(),
        5,
        "Σ C(n,k)³ C(n+k,k) is of fourth order: {recurrence:?}"
    );
    check_recurrence_on_sum(f, &recurrence, &[1.0, 3.0, 31.0, 399.0, 5871.0, 93753.0]);
}

#[test]
fn zeilberger_symbolic_parameter() {
    // Σ_k C(n,k) C(n+k,k) x^k = P_n(1 + 2x), the Legendre polynomial at
    // 1 + 2x: a second-order recurrence whose coefficients are linear in the
    // symbolic `x`. The same printed recurrence must hold at every `x`.
    let f = "binomial(n, k)*binomial(n + k, k)*x^k";
    let (recurrence, certificate) = check_telescoping_over(
        f,
        &[&[("x", 0.7)], &[("x", 1.3)], &[("x", -0.4)], &[("x", 2.0)]],
    );
    assert_eq!(recurrence.len(), 3, "{recurrence:?}");
    assert!(
        recurrence.iter().any(|p| p.contains('x')),
        "the recurrence does not carry x symbolically: {recurrence:?}"
    );
    assert!(
        recurrence.iter().all(|p| !p.contains("0.7")),
        "a parameter was specialised: {recurrence:?}"
    );
    let rules = crate::rules::standard();
    for x in [0.7_f64, 1.3, -0.4, 2.0] {
        for n in 1..=5 {
            let (residual, scale) = recurrence_residual(&rules, f, &recurrence, &[("x", x)], n);
            assert!(
                residual.abs() <= 1e-9 * scale.max(1.0),
                "Σ C(n,k) C(n+k,k) x^k at n = {n}, x = {x}: {residual}"
            );
        }
    }
    assert!(!certificate.is_empty(), "{certificate}");
}

// ---------------------------------------------------------------------
// Gruntz-style limits
// ---------------------------------------------------------------------

#[test]
fn gruntz_limits_of_nested_exponentials() {
    assert_eq!(
        run("limit((exp(exp(x)) + 1)/(exp(exp(x)) - 1), x, oo)"),
        "1"
    );
    assert_eq!(run("limit((exp(x) + 1)/(exp(x) - 1), x, oo)"), "1");
    assert_eq!(run("limit(x - ln(x), x, oo)"), "oo");
    assert_eq!(run("limit(exp(exp(-x)), x, oo)"), "1");
    assert_eq!(run("limit(exp(-exp(x)), x, oo)"), "0");
    check_limit("limit(x*exp(-x), x, oo)", 0.0);
    // ln(ln(x))/ln(x) converges too slowly for the numeric probe.
    assert_eq!(run("limit(ln(ln(x))/ln(x), x, oo)"), "0");
    check_limit("limit(x^x, x, 0, plus)", 1.0);
    check_limit("limit((1 + 1/x)^x, x, oo)", std::f64::consts::E);
    check_limit("limit((exp(x) - 1)/x, x, 0)", 1.0);
    check_limit("limit((exp(x) - 1 - x)/x^2, x, 0)", 0.5);
    check_limit("limit(ln(x)/x, x, oo)", 0.0);
    check_limit("limit(exp(-x), x, oo)", 0.0);
}

#[test]
fn gruntz_numeric_evidence_at_infinity() {
    // Direct evaluation where the values stay finite.
    let at = |src: &str, x: f64| eval(&[calculus()], src, &[("x", x)]);
    let value = at("(1 + 1/x)^x", 1e7);
    assert!(
        (value - std::f64::consts::E).abs() < 1e-6,
        "(1 + 1/x)^x at 1e7 is {value}"
    );
    assert!(at("x*exp(-x)", 100.0) < 1e-40);
    assert!(at("exp(-exp(x))", 20.0) < 1e-40);
    assert!((at("(exp(x) + 1)/(exp(x) - 1)", 40.0) - 1.0).abs() < 1e-12);
    assert!(at("x - ln(x)", 1e8) > 9e7);
    // ln(ln(x))/ln(x) tends to zero very slowly.
    let small = at("ln(ln(x))/ln(x)", 1e6);
    let large = at("ln(ln(x))/ln(x)", 1e8);
    assert!(
        small > 0.0 && small < 0.2 && large < small,
        "{small} vs {large}"
    );
    // The stable form of the exp(exp(x)) ratio (direct evaluation
    // overflows): multiply numerator and denominator by exp(-exp(x)).
    for x in [3.0_f64, 3.5, 4.0] {
        let stable = (1.0 + (-(x.exp())).exp()) / (1.0 - (-(x.exp())).exp());
        assert!((stable - 1.0).abs() < 1e-6, "{stable} at {x}");
    }
    // Both sides of a finite point.
    for x in [1e-3_f64, 1e-4, 1e-5] {
        let above = at("x^x", x);
        assert!((above - 1.0).abs() < 1e-2, "x^x above at {x}: {above}");
    }
}

#[test]
fn limits_with_parameters_stay_symbolic() {
    assert_eq!(run("limit((a*x + 1)/(x + 1), x, oo)"), "a");
    assert_eq!(run("limit(exp(x - a), x, oo)"), "oo");
}

/// The antiderivative of a Bessel-family integrand: found in closed form and
/// differentiating back to the integrand (central differences).
fn check_bessel_antiderivative(f: &str) {
    let sets = [calculus(), special()];
    let (primitive, reduced) = reduce_with(&sets, &format!("integral({f}, x)"), &[]);
    assert!(
        reduced && !primitive.contains("integral"),
        "∫ {f} dx was not found: {primitive}"
    );
    let mut checked = 0;
    for at in [0.4, 0.9, 1.7, 2.6, 4.1] {
        let h = 1e-5;
        let up = eval(&sets, &primitive, &[("x", at + h)]);
        let down = eval(&sets, &primitive, &[("x", at - h)]);
        let derivative = (up - down) / (2.0 * h);
        let want = eval(&sets, f, &[("x", at)]);
        if !derivative.is_finite() || !want.is_finite() {
            continue;
        }
        checked += 1;
        assert!(
            (derivative - want).abs() < 1e-6 * (1.0 + want.abs()),
            "∫ {f} dx = {primitive}, but its derivative at {at} is {derivative}, not {want}"
        );
    }
    assert!(
        checked > 0,
        "∫ {f} dx = {primitive} could not be evaluated anywhere"
    );
}

#[test]
fn bessel_antiderivatives() {
    for f in [
        "besselj(1, x)",
        "bessely(1, x)",
        "besseli(1, x)",
        "besselk(1, x)",
        "besselj(3, x)",
        "bessely(5, x)",
        "besselj(1, 2*x)",
        "3*besselj(1, x) + 2*bessely(1, x)",
        "x*besselj(0, x)",
        // x J2(x) = 2 J1(x) - x J0(x), so a primitive is
        // -2 J0(x) - x J1(x). Accept any verified recurrence basis.
        "x*besselj(2, x)",
        "x*bessely(0, x)",
        "x*besseli(0, x)",
        "x*besselk(0, x)",
        "x^2*besselj(1, x)",
        "x^3*besselj(2, x)",
        "x^2*besseli(1, x)",
        "x^2*besselk(1, x)",
        "x*besselj(0, 3*x)",
        "x^(-1)*besselj(2, x)",
        "x^(-2)*besselj(3, x)",
        "x^(-1)*besseli(2, x)",
        "x^(-1)*besselk(2, x)",
        "x^(-1)*bessely(2, x)",
        "besselj(0, x)*besselj(1, x)",
        "bessely(0, x)*bessely(1, x)",
        "besseli(0, x)*besseli(1, x)",
        "besselk(0, x)*besselk(1, x)",
        "besselj(0, 2*x)*besselj(1, 2*x)",
        "5*besselj(1, x) + x*besselj(0, x) + besselj(0, x)*besselj(1, x)",
    ] {
        check_bessel_antiderivative(f);
    }
    // forms that are not elementary in Bessel functions stay unevaluated
    for f in [
        "besselj(0, x)",
        "besselj(2, x)",
        "besselj(0, x)*besselj(2, x)",
        "besselj(1, x^2)",
    ] {
        let (text, reduced) =
            reduce_with(&[calculus(), special()], &format!("integral({f}, x)"), &[]);
        assert!(
            text.contains("integral") && !reduced,
            "∫ {f} dx should stay unevaluated, got {text}"
        );
    }
}

// ---------------------------------------------------------------------
// RUL-1: closed form of a sum whose recurrence has boundary terms
// ---------------------------------------------------------------------

#[test]
fn zeilberger_pfaff_saalschutz_closed_form() {
    // 3F2(-n, 2, 3; n + 5, 1 - 2n; 1), written with factorials. The
    // telescoper of the summand is of first order, but its certificate has
    // non-zero boundary values, so the (inhomogeneous) boundary-term
    // conversion is what relates it to the sum. The sum itself is
    // hypergeometric, and its rational ratio closes it.
    let rules = crate::rules::standard();
    let summand = "factorial(n)*factorial(n + 4)/factorial(2*n - 1)/2*factorial(k + 1)*factorial(k + 2)*factorial(2*n - 1 - k)/(factorial(n - k)*factorial(n + 4 + k)*factorial(k))";
    let request = format!("definite_sum({summand}, k, n)");
    let (text, reduced) = reduce_with(&rules, &request, &[]);
    assert!(
        reduced && !text.contains("definite_sum"),
        "{request} was not closed: {text}"
    );
    let reference = "factorial(2*n + 2)/factorial(n + 2)*factorial(2*n + 1)/factorial(n + 1)/(factorial(2*n + 4)/factorial(n + 4))/(factorial(2*n - 1)/factorial(n - 1))";
    for n in 1..=5 {
        let got = eval(&rules, &text, &[("n", f64::from(n))]);
        let want = eval(&rules, reference, &[("n", f64::from(n))]);
        assert!(
            (got - want).abs() <= 1e-8 * want.abs().max(1.0),
            "definite_sum of the 3F2 at n = {n}: {got} vs {want} (closed form {text})"
        );
    }
}

// ---------------------------------------------------------------------
// RUL-2: bounded factors and the adaptive series fallback
// ---------------------------------------------------------------------

#[test]
fn limits_with_bounded_oscillating_factors() {
    // A bounded factor times a vanishing one tends to zero.
    for request in [
        "limit(sin(x)/x, x, oo)",
        "limit(cos(x)/x, x, oo)",
        "limit(atan(x)/x, x, oo)",
        "limit(x^2*sin(1/x), x, 0)",
        "limit(x*sin(1/x), x, 0)",
        "limit(abs(x)*sin(1/x), x, 0)",
        "limit(exp(-x)*sin(x), x, oo)",
        "limit(sqrt(x)*sin(1/x), x, 0, plus)",
    ] {
        assert_eq!(run(request), "0", "{request}");
    }
    // A bounded term added to a divergent one does not change its sign.
    assert_eq!(run("limit(x + sin(x), x, oo)"), "oo");
    assert_eq!(run("limit(sin(x) - x, x, oo)"), "-oo");
    // 0/0 forms whose surviving power lies deeper than the standard series
    // order: the numeric probe cannot see them (the numerator is rounding
    // noise), the adaptive Laurent expansion can.
    assert_eq!(
        run("limit((sin(x) - x + x^3/6)/x^5, x, 0)"),
        "1/120",
        "the cancelling 0/0 form was not resolved"
    );
    assert_eq!(
        run("limit((exp(x) - 1 - x - x^2/2 - x^3/6 - x^4/24 - x^5/120 - x^6/720)/x^7, x, 0)"),
        "1/5040",
        "the cancellation beyond the standard series order was not resolved"
    );
    // Genuinely non-existent limits stay unevaluated.
    for request in [
        "limit(sin(x), x, oo)",
        "limit(abs(x)/x, x, 0)",
        "limit(sin(1/x), x, 0)",
    ] {
        let (text, reduced) = reduce_with(&[calculus()], request, &[]);
        assert!(
            text.contains("limit") && !reduced,
            "{request} should stay unevaluated, got {text}"
        );
    }
}

/// Root differences at infinity are Puiseux series in `1/x`, not Laurent ones;
/// the limiter substitutes `x = t^(-k)` so their cancellation is still read off
/// an ordinary expansion.
#[test]
fn root_differences_at_infinity() {
    assert_eq!(run("limit(sqrt(x+1) - sqrt(x), x, oo)"), "0");
    assert_eq!(run("limit(sqrt(x^2+x) - x, x, oo)"), "1/2");
    // The probe sees `1/sqrt(x)` as non-zero at finite distance; the limits
    // decide, and the form goes to l'Hôpital instead of a `0/0` division.
    check_limit("limit(sqrt(x)*(sqrt(x+1) - sqrt(x)), x, oo)", 0.5);
    // Never a wrong closed form: either the right value or an unreduced request.
    for (src, value) in [
        ("limit(sqrt(x)*(sqrt(x+1) - sqrt(x)), x, oo)", 0.5),
        ("limit((x+1)^(1/3) - x^(1/3), x, oo)", 0.0),
    ] {
        let (text, reduced) =
            crate::rules::testing::reduce_with(&crate::rules::standard(), src, &[]);
        if reduced {
            check_limit(src, value);
        } else {
            assert!(text.starts_with("limit("), "{src} => {text}");
        }
    }
}

#[test]
fn issue_regressions_defint_and_poles() {
    // #184: interior poles in defint
    assert_eq!(run("defint(1/x^2, x, -1, 1)"), "oo");
    assert_eq!(run("defint(1/(x - 1/2)^2, x, 0, 1)"), "oo");
    let (odd_pole, reduced) = reduce_with(&[calculus()], "defint(1/x, x, -1, 1)", &[]);
    assert!(!reduced && odd_pole.contains("defint"), "{odd_pole}");

    // #260: antiderivative jump discontinuity at pi
    let v_2pi = crate::rules::testing::numeric(
        &[calculus()],
        "defint(1/(2+cos(x)), x, 0, 2*pi)",
        &[],
        1e-12,
    )
    .0;
    assert!((v_2pi - 2.0 * std::f64::consts::PI / 3.0_f64.sqrt()).abs() < 1e-9);
    let v_pi =
        crate::rules::testing::numeric(&[calculus()], "defint(1/(2+cos(x)), x, 0, pi)", &[], 1e-12)
            .0;
    assert!((v_pi - std::f64::consts::PI / 3.0_f64.sqrt()).abs() < 1e-9);

    // #311: ln|...| on negative branch
    let v_neg =
        crate::rules::testing::numeric(&[calculus()], "defint(1/(x^2-1), x, -3, -2)", &[], 1e-12).0;
    assert!((v_neg - 0.202_732_554_054_082_2).abs() < 1e-9);

    // #347: abs splitting beyond linear argument
    assert_eq!(run("defint(abs(x)^2, x, -1, 1)"), "2/3");
    assert_eq!(run("defint(abs(x)^3, x, -1, 1)"), "1/2");
    assert_eq!(run("defint(abs(x^2 - 1), x, 0, 2)"), "2");
    assert_eq!(run("defint(abs(sin(x)), x, 0, 2*pi)"), "4");

    // #392: no gensym leakage on divergent improper integral
    let div_log = run("defint(1/(x*ln(x)), x, 2, oo)");
    assert!(!div_log.contains('#'), "leaked gensym: {div_log}");
    assert_eq!(div_log, "oo");
}

#[test]
fn issue_regressions_limits_and_inf() {
    // #203: inf normalized to oo in limit, defint, sum
    assert_eq!(run("limit(exp(-x), x, inf)"), "0");
    assert_eq!(run("limit(1/x, x, inf)"), "0");
    assert_eq!(run("defint(exp(-x), x, 0, inf)"), "1");
    assert_eq!(run("defint(1/(1+x^2), x, -inf, inf)"), "pi");
    assert_eq!(
        simplify(&[calculus(), special()], "sum(1/k^2, k, 1, inf)"),
        "1/6*pi^2"
    );

    // #251: probe overflow on (2^x)^(1/x) and exp(x)^(1/x)
    assert_eq!(run("limit((2^x)^(1/x), x, oo)"), "2");
    assert_eq!(run("limit(exp(x)^(1/x), x, oo)"), "E");

    // #252: no 1/0 in limit output
    assert_eq!(run("limit(atan(1/x), x, 0, plus)"), "1/2*pi");
    let (tan_lim, tan_reduced) = reduce_with(&[calculus()], "limit(tan(x), x, pi/2)", &[]);
    assert!(!tan_reduced && !tan_lim.contains("1/0"), "got {tan_lim}");
    assert_eq!(run("limit(tan(x), x, pi/2, plus)"), "-oo");
    assert_eq!(run("limit(tan(x), x, pi/2, minus)"), "oo");

    // #310: jump discontinuity at 0
    let (sign_both, reduced) = reduce_with(&[calculus()], "limit(sign(x), x, 0)", &[]);
    assert!(!reduced && sign_both.contains("limit"), "{sign_both}");
    assert_eq!(
        simplify(&[calculus(), special()], "limit(sign(x), x, 0, plus)"),
        "1"
    );
    assert_eq!(
        simplify(&[calculus(), special()], "limit(sign(x), x, 0, minus)"),
        "-1"
    );

    // #340: float approximation of pi near pole
    let (pi_lim, reduced_pi) = reduce_with(
        &[calculus()],
        "limit(1/(x - pi), x, 3.141592653589793)",
        &[],
    );
    assert!(!reduced_pi && pi_lim.contains("limit"), "{pi_lim}");
    let (tan_float, reduced_tan) =
        reduce_with(&[calculus()], "limit(tan(x), x, 1.5707963267948966)", &[]);
    assert!(!reduced_tan && tan_float.contains("limit"), "{tan_float}");
}

#[test]
fn issue_regressions_integration_and_series() {
    let run_special = |src: &str| simplify(&[calculus(), special()], src);
    // #215: trig powers over x and atan(x)/x
    assert!(!run_special("integral(sin(x)^2/x, x)").contains("integral("));
    assert!(!run_special("integral(cos(x)^2/x, x)").contains("integral("));
    assert!(!run_special("integral(sin(x)^3/x, x)").contains("integral("));
    assert!(!run_special("integral(atan(x)/x, x)").contains("integral("));

    // #344: high-degree tabular by parts
    assert!(!run("integral(x^7*sin(x), x)").contains("integral("));
    assert!(!run("integral(x^14*exp(-x), x)").contains("integral("));
    assert_eq!(run("defint(x^14*exp(-x), x, 0, oo)"), "87178291200");

    // #345: higher-degree rational functions
    assert!(!run("integral(1/(1+x^5), x)").contains("integral("));
    assert!(!run("integral(1/(1+x^6), x)").contains("integral("));
    let v_p5 =
        crate::rules::testing::numeric(&[calculus()], "defint(1/(1+x^5), x, 0, 1)", &[], 1e-12).0;
    assert!((v_p5 - 0.888_313_572_651_789).abs() < 1e-8);

    // #239 & #341: taylor at oo and asymptotic Puiseux/Stirling
    assert_eq!(run("taylor(1/x, x, oo, 2)"), "1/x");
    assert!(!run("asymptotic(sqrt(n+1) - sqrt(n), n, 3)").contains("asymptotic("));
    assert!(!run_special("asymptotic(gamma(n), n, 3)").contains("asymptotic("));
    assert!(!run("asymptotic(factorial(n), n, 3)").contains("asymptotic("));

    // #289: logarithmic convergence test
    assert_eq!(run("converges(1/(k*ln(k)*ln(ln(k))), k)"), "false");

    // #393: non-integer bounds on sum and product stay unevaluated
    let (s_bad, s_red) = reduce_with(&[calculus()], "sum(1/k^2, k, 1, 1.5)", &[]);
    assert!(!s_red && s_bad.contains("sum("), "{s_bad}");
    let (p_bad, p_red) = reduce_with(&[calculus()], "product(k, k, 1, 2.5)", &[]);
    assert!(!p_red && p_bad.contains("product("), "{p_bad}");
}

#[test]
fn symbolic_requests_declare_their_binders_and_preserve_pending_results() {
    use crate::graph::Engine;
    use crate::graph::Graph;
    use crate::kernel::SignatureSource;
    use crate::kernel::infer::signatures;
    use crate::kernel::infer::term;
    use crate::kernel::overload::Best;
    use crate::kernel::overload::best_types;
    use crate::kernel::signature::TypeExpr::Bool;
    use crate::kernel::signature::TypeExpr::Int;
    use crate::kernel::signature::TypeExpr::Real;
    use crate::kernel::signature::TypeExpr::String;
    use crate::kernel::signature::TypeExpr::Symbol;

    let mut graph = Graph::new();
    assert!(Engine::install(&mut graph, &[calculus(), crate::rules::logic()]).is_ok());
    let declared = |name: &str| {
        let op = graph
            .ops()
            .lookup(name)
            .unwrap_or_else(|| panic!("missing {name}"));
        let (overloads, source) = signatures(graph.ops().get(op));
        assert_eq!(source, SignatureSource::Declared, "{name}");
        let [signature] = overloads.as_slice() else {
            panic!("expected one symbolic overload for {name}")
        };
        assert_eq!(signature.ret, term(), "{name}");
        assert!(signature.dim.is_some(), "{name}");
        overloads
    };
    for (name, args) in [
        ("assumption_real", vec![term()]),
        ("assumption_integer", vec![term()]),
        ("assumption_scalar_nonzero", vec![term()]),
        ("assumption_c1", vec![Symbol]),
        ("assumption_continuous", vec![Symbol]),
        ("assumption_measurable", vec![Symbol]),
        ("assumption_nonnegative", vec![Symbol]),
        ("assumption_absolutely_integrable", vec![Symbol]),
        ("assumption_measure_sigma_finite", vec![Symbol]),
        ("assumption_measure_mass_at_most", vec![Symbol, Real]),
        ("assumption_measure_lebesgue_dominated", vec![Symbol, Real]),
        (
            "assumption_geometric",
            vec![Symbol, Int, Real, Real, Real, Real],
        ),
        ("ite", vec![term(); 3]),
        ("exact_ite", vec![term(); 3]),
        ("guarded", vec![term(); 3]),
        ("evaluate_at", vec![term(), Symbol, term()]),
        ("lebesgue_integral", vec![term(), Symbol, term(), term()]),
        ("counting_integral", vec![term(), Symbol, term(), term()]),
        ("measure_lebesgue", vec![]),
        ("measure_counting", vec![]),
        ("measure_named", vec![Symbol]),
        ("measure_atom", vec![Real, Real]),
        ("measure_weighted", vec![term(); 2]),
        ("measure_restrict", vec![term(); 2]),
        (
            "measure_integral",
            vec![term(), Symbol, term(), term(), term()],
        ),
        ("swap_measure_integrals", vec![term()]),
        ("measure_fiber", vec![Real, Symbol, term()]),
        ("joint_label_integral", vec![term(), Symbol, term()]),
        ("joint_observation_integral", vec![term(), Symbol, term()]),
        ("joint_label_posterior", vec![term(), Symbol]),
        ("joint_observation_given_label", vec![term(), Symbol]),
    ] {
        let overloads = declared(name);
        let sig = &overloads[0];
        assert_eq!(sig.params, args, "{name}");
        assert!(sig.variadic.is_none(), "{name}");
        assert_eq!(best_types(&overloads, &args), Best::Unique(0), "{name}");
        if let Some(at) = args.iter().position(|arg| arg == &Symbol) {
            let mut invalid = args;
            invalid[at] = String;
            assert_eq!(best_types(&overloads, &invalid), Best::None, "{name}");
        }
    }
    assert_eq!(
        best_types(&declared("ite"), &[Bool, Real, String]),
        Best::Unique(0)
    );
    let atomic = declared("measure_atomic");
    assert_eq!(best_types(&atomic, &[]), Best::Unique(0));
    assert_eq!(best_types(&atomic, &[term(), term()]), Best::Unique(0));
    let law = declared("finite_joint_measure");
    for count in [0, 1, 64, 65] {
        let mut args = vec![Int, Real];
        args.extend(vec![term(); count]);
        let expected = if (1..=64).contains(&count) {
            Best::Unique(0)
        } else {
            Best::None
        };
        assert_eq!(best_types(&law, &args), expected);
    }
    assert_eq!(best_types(&law, &[Int, String, term()]), Best::None);
}
