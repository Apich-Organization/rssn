//! Comprehensive regression and performance suite for all SymJ.jl Benchmark
//! and casbench gaps.

use std::time::Instant;

use num_complex::Complex64;
use rssn::api::Config;
use rssn::api::Session;
use rssn::graph::Facts;

fn compute_text(
    session: &Session,
    expr: &str,
) -> String {
    let term = session.parse(expr).expect("parse failed");
    session
        .compute(term, &Config::new())
        .expect("compute failed")
        .term
        .to_string()
}

fn check_limit(
    session: &Session,
    expr: &str,
    var: &str,
    point: &str,
    expected: f64,
    case_id: usize,
) {
    if let Err(msg) = try_check_limit(session, expr, var, point, expected, case_id) {
        panic!("{msg}");
    }
}

fn try_check_limit(
    session: &Session,
    expr: &str,
    var: &str,
    point: &str,
    expected: f64,
    case_id: usize,
) -> Result<(), String> {
    let query = format!("limit({expr}, {var}, {point})");
    let term = session.parse(&query).expect("parse limit");
    let ans = session
        .compute(term, &Config::new())
        .expect("compute limit");
    let text = ans.term.to_string();
    if text.contains("limit(") {
        return Err(format!("Limit Case {case_id} unsolved: {query} -> {text}"));
    }
    let val = ans.term.eval(&[]);
    match val {
        | Some(v) if expected.is_infinite() => {
            if !(v.is_infinite() && v.signum() == expected.signum()) {
                return Err(format!(
                    "Limit Case {case_id} mismatch: {query} -> {text} (eval={v:?}, expected={expected})"
                ));
            }
        },
        | Some(v) => {
            if (v - expected).abs() > 1e-9 * (1.0 + expected.abs()) {
                return Err(format!(
                    "Limit Case {case_id} mismatch: {query} -> {text} (eval={v}, expected={expected})"
                ));
            }
        },
        | None => {
            return Err(format!(
                "Limit Case {case_id} not numeric: {query} -> {text}"
            ));
        },
    }
    Ok(())
}

fn check_integral(
    session: &Session,
    integrand: &str,
    var: &str,
    pts: &[f64],
    case_id: usize,
) {
    let query = format!("integral({integrand}, {var})");
    let term = session.parse(&query).expect("parse integral");
    let ans = session
        .compute(term, &Config::new())
        .expect("compute integral");
    let text = ans.term.to_string();
    assert!(
        !text.contains("integral("),
        "Integral Case {case_id} unsolved: {query} -> {text}"
    );

    // Numerically verify d/d(var) F == f via symbolic diff + complex eval
    let f_term = session.parse(integrand).expect("parse integrand");
    let diff_term = session
        .parse(&format!("diff({text}, {var})"))
        .expect("parse diff");
    let deriv_term = session
        .compute(diff_term, &Config::new())
        .expect("compute diff")
        .term;

    let mut checked = 0;
    for &x in pts {
        let bindings = [
            (var, Complex64::new(x, 0.0)),
            ("a", Complex64::new(2.3, 0.0)),
            ("b", Complex64::new(3.7, 0.0)),
            ("c", Complex64::new(1.5, 0.0)),
            ("d", Complex64::new(0.9, 0.0)),
            ("n", Complex64::new(2.0, 0.0)),
        ];
        if let (Some(df), Some(f)) = (
            deriv_term.eval_complex(&bindings),
            f_term.eval_complex(&bindings),
        ) && df.is_finite()
            && f.is_finite()
        {
            let err = (df - f).norm();
            let tol = 1e-6 * (1.0 + f.norm());
            assert!(
                err <= tol,
                "Integral Case {case_id} derivative mismatch at {var}={x}: F={text}, dF={df}, f={f}, err={err}"
            );
            checked += 1;
        }
    }
    assert!(
        checked > 0,
        "Integral Case {case_id} could not be evaluated at any test point: F={text}"
    );
}

#[test]
fn symj_basic_gaps() {
    let s = Session::new();

    // Case 23: factor((x + y)^5 * (x - y)^3)
    let f23 = compute_text(&s, "factor(expand((x + y)^5 * (x - y)^3))");
    assert!(
        f23.contains("^5") && f23.contains("^3"),
        "Case 23 not factored: {f23}"
    );

    // Case 31: 4-variable high-degree dense GCD
    let t0 = Instant::now();
    let g31 = compute_text(
        &s,
        "pgcd(expand((3486784401*x + 30517578125*y*z - 282475249*w + 1)^3 * ((x - y + z)^3 + 2)), expand((3486784401*x + 30517578125*y*z - 282475249*w + 1)^3 * ((x + y - z)^2 + 3)), x)",
    );
    let elapsed = t0.elapsed();
    assert!(elapsed.as_secs_f64() < 2.0, "Case 31 too slow: {elapsed:?}");
    let expected31 = s
        .parse("(3486784401*x + 30517578125*y*z - 282475249*w + 1)^3")
        .unwrap();
    let got31 = s.parse(&g31).unwrap();
    let pt = [("x", 1.1), ("y", 0.7), ("z", -0.3), ("w", 0.5)];
    let diff31 = (got31.eval(&pt).unwrap() - expected31.eval(&pt).unwrap()).abs();
    assert!(
        diff31 <= 1e-6 * expected31.eval(&pt).unwrap().abs(),
        "Case 31 wrong GCD: {g31}"
    );

    // Case 41: cancel((x^2 + 2*sqrt(2)*x + 2)/(x + sqrt(2)))
    let c41 = compute_text(&s, "cancel((x^2 + 2*sqrt(2)*x + 2)/(x + sqrt(2)))");
    let got41 = s.parse(&c41).unwrap();
    let exp41 = s.parse("x + sqrt(2)").unwrap();
    let v41 = (got41.eval(&[("x", 1.7)]).unwrap() - exp41.eval(&[("x", 1.7)]).unwrap()).abs();
    assert!(v41 < 1e-10 && !c41.contains('/'), "Case 41 failed: {c41}");

    // Cases 61 & 65: solve quintic & Lambert W
    let s61 = compute_text(&s, "solve(x^5 - x + 1, x)");
    assert!(s61.contains("root_of"), "Case 61: {s61}");
    let s65 = compute_text(&s, "solve(x * exp(x) - 1, x)");
    assert!(s65.contains("lambertw"), "Case 65: {s65}");
    let lw = s.parse("lambertw(1)").unwrap().eval(&[]).unwrap();
    assert!((lw * lw.exp() - 1.0).abs() < 1e-12);

    // Extensive algebra / poly / trigsimp checks
    assert_eq!(
        compute_text(&s, "together(1/(x - 1) + 1/(x + 1))"),
        "2*x/(x^2 - 1)"
    );
    assert_eq!(compute_text(&s, "cancel((x^4 - 1)/(x^2 - 1))"), "x^2 + 1");
    let ap = compute_text(&s, "apart((2*x + 3)/(x^2 - 1), x)");
    let ap_t = s.parse(&ap).unwrap().eval(&[("x", 2.5)]).unwrap();
    assert!(
        (ap_t - (2.0 * 2.5 + 3.0) / (2.5 * 2.5 - 1.0)).abs() < 1e-10,
        "apart: {ap}"
    );
    let ts = compute_text(&s, "trigsimp(sin(x)^4 - cos(x)^4 + cos(x)^2)");
    let ts_v = s.parse(&ts).unwrap().eval(&[("x", 0.73)]).unwrap();
    assert!(
        (ts_v - 0.73_f64.sin().powi(2)).abs() < 1e-10,
        "trigsimp: {ts}"
    );
    let cf = compute_text(&s, "cfactor(x^4 - 1)");
    assert!(
        cf.contains("I") && !cf.contains("cfactor("),
        "cfactor: {cf}"
    );
}

#[test]
fn symj_limit_gaps() {
    let s = Session::new();
    let cases: &[(&str, &str, &str, f64, usize)] = &[
        // 3 previously wrong cases (returned oo)
        (
            "ln(x)^2 * exp(sqrt(ln(x))*ln(ln(x))^2*exp(sqrt(ln(ln(x)))*ln(ln(ln(x)))^3)) / sqrt(x)",
            "x",
            "oo",
            0.0,
            79,
        ),
        ("(3^x + 5^x)^(1/x)", "x", "oo", 5.0, 82),
        ("ln(1 + exp(x)) / x", "x", "oo", 1.0, 102),
        // 5 common indeterminate & finite-point limits
        (
            "x*((1 + 1/x)^x - E)",
            "x",
            "oo",
            -std::f64::consts::E / 2.0,
            95,
        ),
        (
            "(ln(x + 1)/ln(x))^(x*ln(x))",
            "x",
            "oo",
            std::f64::consts::E,
            96,
        ),
        ("(x^(1/x) - 1)*x/ln(x)", "x", "oo", 1.0, 101),
        ("x^sin(1/x)", "x", "oo", 1.0, 103),
        ("tan(x)^tan(2*x)", "x", "pi/4", (-1.0_f64).exp(), 126),
        // 19 Gruntz 8.x cases
        (
            "exp(x)*(exp(1/x - exp(-x)) - exp(1/x))",
            "x",
            "oo",
            -1.0,
            71,
        ),
        (
            "exp(x)*(exp(1/x + exp(-x) + exp(-x^2)) - exp(1/x - exp(-exp(x))))",
            "x",
            "oo",
            1.0,
            72,
        ),
        (
            "exp(exp(x - exp(-x))/(1 - 1/x)) - exp(exp(x))",
            "x",
            "oo",
            f64::INFINITY,
            73,
        ),
        (
            "exp(exp(exp(x)/(1 - 1/x))) - exp(exp(exp(x)/(1 - 1/x - ln(x)^(-ln(x)))))",
            "x",
            "oo",
            f64::NEG_INFINITY,
            74,
        ),
        (
            "exp(exp(exp(x + exp(-x)))) / exp(exp(exp(x)))",
            "x",
            "oo",
            f64::INFINITY,
            75,
        ),
        (
            "exp(exp(exp(x))) / exp(exp(exp(x - exp(-exp(x)))))",
            "x",
            "oo",
            f64::INFINITY,
            76,
        ),
        (
            "exp(exp(exp(x))) / exp(exp(exp(x - exp(-exp(exp(x))))))",
            "x",
            "oo",
            1.0,
            77,
        ),
        (
            "exp(exp(x)) / exp(exp(x - exp(-exp(exp(x)))))",
            "x",
            "oo",
            1.0,
            78,
        ),
        (
            "(x*ln(x)*ln(x*exp(x) - x^2)^2) / ln(ln(x^2 + 2*exp(exp(3*x^3*ln(x)))))",
            "x",
            "oo",
            1.0 / 3.0,
            80,
        ),
        (
            "(exp(x*exp(-x)/(exp(-x) + exp(-2*x^2/(x + 1)))) - exp(x))/x",
            "x",
            "oo",
            -2.0_f64.exp(),
            81,
        ),
        (
            "exp(exp(2*ln(x^5 + x)*ln(ln(x)))) / exp(exp(10*ln(x)*ln(ln(x))))",
            "x",
            "oo",
            f64::INFINITY,
            84,
        ),
        (
            "(exp(4*x*exp(-x)/(1/exp(x) + 1/exp(2*x^2/(x + 1)))) - exp(x)) / exp(x)^4",
            "x",
            "oo",
            1.0,
            86,
        ),
        (
            "exp(x*exp(-x)/(exp(-x) + exp(-2*x^2/(x + 1))))/exp(x)",
            "x",
            "oo",
            1.0,
            87,
        ),
        (
            "(exp(exp(-x/(1 + exp(-x))))*exp(-x/(1 + exp(-x/(1 + exp(-x)))))*exp(exp(-x + exp(-x/(1 + exp(-x))))))/exp(-x/(1 + exp(-x)))^2 - exp(x) + x",
            "x",
            "oo",
            2.0,
            88,
        ),
        (
            "ln(x)*(ln(ln(x) + ln(ln(x))) - ln(ln(x)))/ln(ln(x) + ln(ln(ln(x))))",
            "x",
            "oo",
            1.0,
            89,
        ),
        (
            "exp(ln(ln(x + exp(ln(x)*ln(ln(x))))) / ln(ln(ln(exp(x) + x + ln(x)))))",
            "x",
            "oo",
            std::f64::consts::E,
            90,
        ),
        (
            "exp(x)*(sin(1/x + exp(-x)) - sin(1/x + exp(-x^2)))",
            "x",
            "oo",
            1.0,
            91,
        ),
        (
            "exp(exp(x))*(exp(sin(1/x + exp(-exp(x)))) - exp(sin(1/x)))",
            "x",
            "oo",
            1.0,
            92,
        ),
        (
            "ln(ln(x*exp(x*exp(x)) + 1)) - exp(exp(ln(ln(x)) + 1/x))",
            "x",
            "oo",
            0.0,
            93,
        ),
    ];
    let mut failures = Vec::new();
    for &(expr, var, point, expected, case_id) in cases {
        if let Err(e) = try_check_limit(&s, expr, var, point, expected, case_id) {
            failures.push(e);
        }
    }
    assert!(
        failures.is_empty(),
        "symj_limit_gaps failures:\n{}",
        failures.join("\n")
    );

    // Additional extensive limit coverage: one-sided, -oo, indeterminate forms, finite points
    check_limit(&s, "sin(3*x)/x", "x", "0", 3.0, 1001);
    check_limit(&s, "(1 - cos(x))/x^2", "x", "0", 0.5, 1002);
    check_limit(&s, "x^x", "x", "0, plus", 1.0, 1003);
    check_limit(&s, "(1 + 2/x)^x", "x", "oo", 2.0_f64.exp(), 1004);
    check_limit(&s, "x*exp(x)", "x", "-oo", 0.0, 1005);
    check_limit(&s, "(exp(x) - 1 - x)/x^2", "x", "0", 0.5, 1006);
    check_limit(&s, "exp(1/x)", "x", "0, minus", 0.0, 1007);
    check_limit(&s, "exp(1/x)", "x", "0, plus", f64::INFINITY, 1010);
    check_limit(&s, "(sqrt(x^2 + x) - x)", "x", "oo", 0.5, 1008);
    check_limit(&s, "ln(x)/x^2", "x", "oo", 0.0, 1009);
}

#[test]
fn symj_integral_gaps() {
    let s = Session::new();

    // Group 1: Radicals / algebraic (11 cases)
    check_integral(&s, "sin(x) / sqrt(cos(x)^3)", "x", &[0.4, 0.7], 147);
    check_integral(
        &s,
        "x / sqrt(1 + x^2 + (1 + x^2)^(3/2))",
        "x",
        &[0.5, 1.2],
        155,
    );
    check_integral(&s, "(x^2 - 2*x + 1)^(1/5) / (1 - x)", "x", &[1.5, 2.3], 157);
    check_integral(&s, "(a^2 - x^2)^(5/2)", "x", &[0.5, 1.1], 175);
    check_integral(&s, "t^3 / (t^3 + 4)^(1/2)", "t", &[0.6, 1.4], 177);
    check_integral(&s, "sin(2*x) * sqrt(3*cos(x)^2 + 1)", "x", &[0.4, 0.8], 191);
    check_integral(&s, "1 / (a^2 - x^2)^(1/2)", "x", &[0.5, 1.1], 223);
    check_integral(&s, "((a + x) / (a - x))^(1/2)", "x", &[0.5, 1.1], 239);
    check_integral(&s, "sqrt((b - x)*(x - a))", "x", &[2.6, 3.1], 240);
    check_integral(&s, "1 / ((b - x)*(x - a))^(1/2)", "x", &[2.6, 3.1], 241);
    check_integral(&s, "1 / (t^3 + 1)^(1/2)", "t", &[0.6, 1.4], 311);

    // Group 2: Inverse trig & combos (8 cases)
    check_integral(&s, "acot(x)", "x", &[0.5, 1.5], 218);
    check_integral(&s, "asec(x)", "x", &[1.5, 2.5], 219);
    check_integral(&s, "acsc(x)", "x", &[1.5, 2.5], 220);
    check_integral(&s, "asin(x)^2", "x", &[0.3, 0.6], 221);
    check_integral(&s, "x * atan(x)^2", "x", &[0.5, 1.3], 230);
    check_integral(
        &s,
        "x * exp(atan(x)) / (x^2 + 1)^(3/2)",
        "x",
        &[0.4, 1.1],
        234,
    );
    check_integral(&s, "exp(atan(x)) / (x^2 + 1)^(3/2)", "x", &[0.4, 1.1], 235);
    check_integral(&s, "acot(exp(x)) * exp(-x)", "x", &[0.4, 1.1], 238);

    // Group 3: Parametric rational trig (5 cases)
    check_integral(&s, "1 / (a*cos(x) + 1)", "x", &[0.4, 0.9], 277);
    check_integral(&s, "sin(x)^2 / (sin(x)^2 + 1)", "x", &[0.4, 0.9], 280);
    check_integral(
        &s,
        "1 / (a^2*sin(x)^2 + b^2*cos(x)^2)",
        "x",
        &[0.4, 0.9],
        281,
    );
    check_integral(&s, "1 / (a*sin(x) + b*cos(x))^2", "x", &[0.4, 0.9], 282);
    check_integral(
        &s,
        "(c*sin(x) + d*cos(x)) / (a*sin(x) + b*cos(x))",
        "x",
        &[0.4, 0.9],
        305,
    );

    // Group 4: Exp/Log & special functions (14 cases)
    check_integral(&s, "ln(t) / (t + 1)", "t", &[0.5, 1.4], 292);
    check_integral(&s, "exp(t) / t", "t", &[0.7, 1.5], 294);
    check_integral(&s, "exp(a * t) / t", "t", &[0.7, 1.5], 295);
    check_integral(&s, "exp(t) / t^2", "t", &[0.7, 1.5], 296);
    check_integral(&s, "exp(1/t)", "t", &[0.7, 1.5], 297);
    check_integral(&s, "1 / ((t - a - 1)*exp(t))", "t", &[0.7, 1.5], 298);
    check_integral(&s, "t*exp(t^2) / (t^2 + 1)", "t", &[0.7, 1.5], 299);
    check_integral(&s, "exp(t) / (t + 1)^2", "t", &[0.7, 1.5], 300);
    check_integral(&s, "exp(t) * ln(t + 1)", "t", &[0.7, 1.5], 301);
    check_integral(&s, "1 / ln(t)", "t", &[1.5, 2.3], 306);
    check_integral(&s, "1 / ln(t)^2", "t", &[1.5, 2.3], 307);
    check_integral(&s, "ln(t)^(-(n + 1))", "t", &[0.3, 0.7], 308);
    check_integral(&s, "exp(2*t) / (t - 1)", "t", &[1.5, 2.3], 309);
    check_integral(&s, "exp(2*x) / (x^2 - 3*x + 2)", "x", &[2.5, 3.3], 310);

    // Additional extensive integral coverage (hyperbolic, rational, trig, special)
    check_integral(&s, "sinh(x)^2", "x", &[0.4, 0.9], 1010);
    check_integral(&s, "1/(x^2 + 4)", "x", &[0.5, 1.3], 1011);
    check_integral(&s, "x*ln(x)", "x", &[0.7, 1.5], 1012);
    check_integral(&s, "sec(x)^3", "x", &[0.3, 0.8], 1013);
    check_integral(&s, "exp(-x^2)", "x", &[0.3, 0.9], 1014);
}

#[test]
fn trigsimp_cancels_a_sine_double_angle() {
    let s = Session::new();
    assert_eq!(
        compute_text(&s, "trigsimp(sin(2*x) - 2*sin(x)*cos(x))"),
        "0"
    );
    assert_eq!(compute_text(&s, "trigsimp(sin(2*x))"), "sin(2*x)");
}

#[test]
fn casbench_capabilities_and_performance() {
    let s = Session::new();

    // cfactor
    let cf2 = compute_text(&s, "cfactor(x^2 + 1)");
    assert!(
        cf2 == "(x - I)*(x + I)" || cf2 == "(x + I)*(x - I)",
        "cf2: {cf2}"
    );
    let cf4 = compute_text(&s, "cfactor(x^4 - 1)");
    assert!(
        cf4.contains("I") && cf4.contains("x - 1") && cf4.contains("x + 1"),
        "cf4: {cf4}"
    );
    let cf_xy = compute_text(&s, "cfactor(x^2 + y^2)");
    assert!(cf_xy.contains("I"), "cf_xy: {cf_xy}");

    // trigsimp
    assert_eq!(compute_text(&s, "trigsimp(sin(x)^2 + cos(x)^2)"), "1");
    assert_eq!(compute_text(&s, "trigsimp(tan(x)*cos(x))"), "sin(x)");
    assert_eq!(
        compute_text(&s, "trigsimp((1 - cos(x)^2)/sin(x))"),
        "sin(x)"
    );

    // dsolve IVP & Config::assume
    let ode = compute_text(&s, "dsolve(diff(y(x), x) = y(x), y(x), list(y(0) = 2))");
    assert!(!ode.contains("dsolve("), "dsolve IVP: {ode}");
    let cfg = Config::new().assume("x", Facts::POSITIVE);
    let sqrt_x2 = s.parse("sqrt(x^2)").unwrap();
    let simp_pos = s.compute(sqrt_x2, &cfg).unwrap();
    assert_eq!(simp_pos.term.to_string(), "x");

    // substitute_many on 10k-node DAG
    let mut big = s.parse("x + 1").unwrap();
    for _ in 0..14 {
        big = s.call("add", &[big, big]).unwrap();
    }
    let x_t = s.sym("x");
    let y_t = s.parse("y + 2").unwrap();
    let t0 = Instant::now();
    let subbed = big.substitute_many(&[(x_t, y_t)]);
    assert!(t0.elapsed().as_millis() < 50, "substitute_many too slow");
    assert!((subbed.eval(&[("y", 1.0)]).unwrap() - 4.0 * 16384.0).abs() < 1e-6);

    // eval_complex on special functions
    let z = Complex64::new(0.7, 0.4);
    for fn_name in ["si", "ci", "ei", "li", "fresnels", "fresnelc", "lambertw"] {
        let t = s.parse(&format!("{fn_name}(z)")).unwrap();
        let val = t.eval_complex(&[("z", z)]).expect(fn_name);
        assert!(val.is_finite(), "{fn_name} non-finite");
    }
    for fn2 in [
        "polylog(2, z)",
        "polylog(-1, z)",
        "polylog(-2, z)",
        "elliptic_f(z, 0.3)",
        "elliptic_e(z, 0.3)",
        "gamma_inc(1.5, z)",
        "gamma_inc(0, z)",
        "gamma_inc(-1, z)",
        "hurwitz_zeta(-1, z)",
    ] {
        let t = s.parse(fn2).unwrap();
        let val = t.eval_complex(&[("z", z)]).expect(fn2);
        assert!(val.is_finite(), "{fn2} non-finite");
    }

    // Performance: expand((x+y+z+w)^20), diff on 1140-term sum, 15th-order taylor, batch compile
    let cfg = Config::new();
    let t1 = Instant::now();
    let _exp20 = s
        .compute(s.parse("expand((x + y + z + w)^20)").unwrap(), &cfg)
        .unwrap();
    assert!(
        t1.elapsed().as_millis() < 250,
        "expand^20 took {:?}",
        t1.elapsed()
    );

    let exp17 = s
        .compute(s.parse("expand((x + y + z + w)^17)").unwrap(), &cfg)
        .unwrap()
        .term;
    let t2 = Instant::now();
    let d17 = s
        .compute(s.call("diff", &[exp17, s.sym("x")]).unwrap(), &cfg)
        .unwrap();
    assert!(
        t2.elapsed().as_millis() < 1000,
        "diff 1140-term took {:?}",
        t2.elapsed()
    );
    assert!(!d17.term.to_string().contains("diff("));

    let t3 = Instant::now();
    let tay15 = compute_text(&s, "taylor(atan(x + 1) * sin(x), x, 0, 15)");
    assert!(
        t3.elapsed().as_millis() < 250,
        "taylor 15 took {:?}",
        t3.elapsed()
    );
    assert!(!tay15.contains("taylor("));

    let prog_term = s.parse("sin(x)^2 + cos(x)*y").unwrap();
    let compiled = prog_term.compile(&["x", "y"]).unwrap();
    let xs: Vec<f64> = (0..1000).map(|i| f64::from(i) * 0.001).collect();
    let ys: Vec<f64> = (0..1000).map(|i| f64::from(i) * 0.002).collect();
    let mut out = vec![0.0; 1000];
    compiled.call_batch(&[&xs, &ys], &mut out);
    assert!((out[10] - (xs[10].sin().powi(2) + xs[10].cos() * ys[10])).abs() < 1e-12);
}
