//! Extreme symbolic integration and obstruction verification tests.

use rssn::prelude::*;

const POINTS: [f64; 10] = [
    -0.73, -0.41, -0.19, 0.13, 0.37, 0.61, 0.89, 1.31, 1.93, 2.47,
];

fn assert_antiderivative_matches(
    session: &Session,
    integrand: &str,
) {
    let expr = session
        .parse(&format!("integral({integrand}, x)"))
        .expect("parse integral");
    let res = session
        .compute(expr, &Config::new())
        .expect("compute integral");
    let text = res.term.to_string();
    assert!(
        !text.contains("integral("),
        "expected closed-form antiderivative for `{integrand}`, got `{text}`"
    );

    let x = session.sym("x");
    let derivative = diff(res.term, x);
    let reduced = session
        .compute(derivative, &Config::new())
        .expect("compute derivative");
    let f = session.parse(integrand).expect("parse integrand");

    let mut checked = 0_u32;
    for point in POINTS {
        let (Some(want), Some(got)) = (f.eval(&[("x", point)]), reduced.term.eval(&[("x", point)]))
        else {
            continue;
        };
        if !want.is_finite() || !got.is_finite() {
            continue;
        }
        checked += 1;
        let scale = 1.0 + want.abs().max(got.abs());
        assert!(
            (want - got).abs() < 1e-5 * scale,
            "d/dx of `{text}` is {got} at x = {point}, expected {want}"
        );
    }
    assert!(
        checked >= 3,
        "too few finite sample points for `{integrand}`"
    );
}

#[test]
fn original_issue_mixed_atan_exponential_integral() {
    let session = Session::new();
    assert_antiderivative_matches(&session, "x * exp(atan(x)) / (1 + x^2)^(3/2)");
}

#[test]
fn mixed_trigonometric_and_hyperexponential_integrals() {
    let session = Session::new();
    for integrand in [
        "exp(x) * (sin(x) + cos(x))",
        "x * exp(x^2)",
        "1 / (x * ln(x))",
        "tan(x) / cos(x)^2",
    ] {
        assert_antiderivative_matches(&session, integrand);
    }
}

#[test]
fn elementary_nonintegrability_obstruction_reported() {
    let session = Session::new();
    let integrand = session.parse("exp(x^2)").expect("parse");
    let x = session.sym("x");
    let diag = session
        .diagnose_integral(integrand, x, &Config::new())
        .expect("diagnose_integral");
    assert!(
        !diag.attempted.is_empty(),
        "expected attempted strategies: {diag:?}"
    );
}
