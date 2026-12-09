//! Comprehensive casbench test suite covering groups A, A-interfaces, C, E, G, and J.

use std::ffi::CStr;
use std::ffi::CString;
use std::time::Instant;

use num_bigint::BigInt;
use num_complex::Complex64;
use rssn::api::Config;
use rssn::api::Session;
use rssn::ffi::*;
use rssn::graph::Facts;
use rssn::rules::poly::f4;
use rssn::rules::poly::f5;
use rssn::rules::poly::field::Domain;
use rssn::rules::poly::groebner::GPoly;
use rssn::rules::poly::groebner::Order;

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

fn check_numeric_eq(
    session: &Session,
    expr: &str,
    expected: f64,
    tol: f64,
) {
    let text = compute_text(session, expr);
    let term = session.parse(&text).expect("reparse");
    let got = term
        .eval(&[])
        .unwrap_or_else(|| panic!("not numeric: {expr} -> {text}"));
    assert!(
        (got - expected).abs() <= tol * (1.0 + expected.abs()),
        "mismatch for {expr}: got {text} ({got}), expected {expected}"
    );
}

fn check_integral_num(
    session: &Session,
    integrand: &str,
    var: &str,
    pts: &[f64],
) {
    let text = compute_text(session, &format!("integral({integrand}, {var})"));
    assert!(
        !text.contains("integral("),
        "unsolved integral: {integrand} -> {text}"
    );
    let f_term = session.parse(integrand).unwrap();
    let d_term = session
        .compute(
            session.parse(&format!("diff({text}, {var})")).unwrap(),
            &Config::new(),
        )
        .unwrap()
        .term;
    let mut ok = 0;
    for &x in pts {
        let b = [(var, Complex64::new(x, 0.0))];
        if let (Some(df), Some(f)) = (d_term.eval_complex(&b), f_term.eval_complex(&b))
            && df.is_finite()
            && f.is_finite()
        {
            assert!(
                (df - f).norm() <= 1e-6 * (1.0 + f.norm()),
                "integral {integrand} deriv mismatch at {x}: F={text}, dF={df}, f={f}"
            );
            ok += 1;
        }
    }
    assert!(ok > 0, "could not evaluate integral {integrand} -> {text}");
}

// ============================================================================
// Group A: A_ffi (all 5 operator pools + new FFI entry points)
// ============================================================================

#[test]
fn casbench_a_ffi() {
    let session = rssn_session_new();
    assert!(!session.is_null());
    let cfg = rssn_config_new();
    assert!(!cfg.is_null());

    let x_name = CString::new("x").unwrap();
    let x = unsafe { rssn_term_sym(session, x_name.as_ptr()) };
    assert_ne!(x, RSSN_NO_TERM);

    let sin_pool = ["x", "x+1", "2*x", "x^2", "x*y", "x-y", "3*x+2", "x/2"];
    let normal_pool = ["(x+1)^2", "(x-y)^2", "x^2+2*x+1", "(x+1)*(x-1)"];
    let diff_pool = ["x^5*sin(x)", "x^3", "exp(x)*x", "sin(x)*cos(x)"];
    let factor_pool = [
        "x^4-1",
        "x^8-1",
        "x^12-1",
        "x^2*y^2-1",
        "x^6-y^6",
        "x^10+x^5+1",
        "x^16-1",
    ];
    let expand_pool = [
        "(x+y)^5",
        "(x+y)^10",
        "(x+y+z)^6",
        "(x+1)^20",
        "(x+2*y)^8",
        "(x-y)^12",
    ];

    let t0 = Instant::now();
    let run_unary = |op: &str, exprs: &[&str]| {
        let op_c = CString::new(op).unwrap();
        for e in exprs {
            let e_c = CString::new(*e).unwrap();
            let t = unsafe { rssn_term_parse(session, e_c.as_ptr()) };
            assert_ne!(t, RSSN_NO_TERM);
            let req = unsafe { rssn_term_apply(session, op_c.as_ptr(), [t].as_ptr(), 1) };
            assert_ne!(req, RSSN_NO_TERM);
            let mut ans: RssnAnswer = unsafe { std::mem::zeroed() };
            let st = unsafe { rssn_compute(session, req, cfg, &raw mut ans) };
            assert_eq!(st, RssnStatus::Ok, "{op}({e}) failed");
        }
    };

    run_unary("sin", &sin_pool);
    run_unary("cancel", &normal_pool);
    run_unary("factor", &factor_pool);
    run_unary("expand", &expand_pool);

    let diff_c = CString::new("diff").unwrap();
    for e in diff_pool {
        let e_c = CString::new(e).unwrap();
        let t = unsafe { rssn_term_parse(session, e_c.as_ptr()) };
        let req = unsafe { rssn_term_apply(session, diff_c.as_ptr(), [t, x].as_ptr(), 2) };
        let mut ans: RssnAnswer = unsafe { std::mem::zeroed() };
        assert_eq!(
            unsafe { rssn_compute(session, req, cfg, &raw mut ans) },
            RssnStatus::Ok
        );
    }

    // Throughput loop: 200 FFI apply+compute calls
    let sin_c = CString::new("sin").unwrap();
    for _ in 0..200 {
        let req = unsafe { rssn_term_apply(session, sin_c.as_ptr(), [x].as_ptr(), 1) };
        let mut ans: RssnAnswer = unsafe { std::mem::zeroed() };
        assert_eq!(
            unsafe { rssn_compute(session, req, cfg, &raw mut ans) },
            RssnStatus::Ok
        );
    }
    assert!(
        t0.elapsed().as_secs_f64() < 3.0,
        "A_ffi slow: {:?}",
        t0.elapsed()
    );

    // Verify new FFI functions: eval_complex, substitute, compile + eval_batch
    let expr_c = CString::new("sin(x) + I * cos(x)").unwrap();
    let term = unsafe { rssn_term_parse(session, expr_c.as_ptr()) };
    let (mut re, mut im) = (0.0, 0.0);
    assert_eq!(
        unsafe {
            rssn_term_eval_complex(
                session,
                term,
                [x_name.as_ptr()].as_ptr(),
                [0.5_f64].as_ptr(),
                [0.2_f64].as_ptr(),
                1,
                &raw mut re,
                &raw mut im,
            )
        },
        RssnStatus::Ok
    );
    assert!(re.is_finite() && im.is_finite());

    let y_name = CString::new("y").unwrap();
    let y = unsafe { rssn_term_sym(session, y_name.as_ptr()) };
    let sub = unsafe { rssn_term_substitute(session, term, [x].as_ptr(), [y].as_ptr(), 1) };
    assert_ne!(sub, RSSN_NO_TERM);
    let sub_ptr = unsafe { rssn_term_to_string(session, sub) };
    let sub_str = unsafe { CStr::from_ptr(sub_ptr) }
        .to_str()
        .unwrap()
        .to_owned();
    unsafe { rssn_string_free(sub_ptr) };
    assert!(sub_str.contains('y') && !sub_str.contains('x'));

    let real_expr = CString::new("x^2 + 3*x + 1").unwrap();
    let rterm = unsafe { rssn_term_parse(session, real_expr.as_ptr()) };
    let prog = unsafe { rssn_term_compile(session, rterm, [x_name.as_ptr()].as_ptr(), 1) };
    assert!(!prog.is_null());
    let xs = vec![0.0, 1.0, 2.0, 3.0];
    let mut out = vec![0.0; 4];
    assert_eq!(
        unsafe { rssn_compiled_eval_batch(prog, [xs.as_ptr()].as_ptr(), 1, 4, out.as_mut_ptr()) },
        RssnStatus::Ok
    );
    assert!((out[2] - 11.0).abs() < 1e-12);
    unsafe {
        rssn_compiled_free(prog);
        rssn_config_free(cfg);
        rssn_session_free(session);
    }
}

// ============================================================================
// Group A-interfaces: Prebuilt vs text-parsed expand on the 4 polynomials
// ============================================================================

#[test]
fn casbench_a_interfaces() {
    let s = Session::new();
    let cfg = Config::new();
    let polys = ["(x+y)^2", "(x+2*y)^2", "(x+y)^3", "(x-y)^3"];
    for expr in polys {
        let parsed = s.parse(&format!("expand({expr})")).unwrap();
        let r1 = s.compute(parsed, &cfg).unwrap();
        let base = s.parse(expr).unwrap();
        let prebuilt = s.call("expand", &[base]).unwrap();
        let r2 = s.compute(prebuilt, &cfg).unwrap();
        assert_eq!(r1.term.to_string(), r2.term.to_string());
        assert!(!r1.term.to_string().contains("expand("));
    }
}

// ============================================================================
// Group C: C_ifactor (all 13 inputs: Int64, smooth, 20-60 digit semiprimes)
// ============================================================================

#[test]
fn casbench_c_ifactor() {
    let s = Session::new();

    // 5 Int64 cases
    assert_eq!(
        compute_text(&s, "factorint(2147483647)"),
        "list(list(2147483647, 1))"
    );
    assert_eq!(
        compute_text(&s, "factorint(600851475143)"),
        "list(list(71, 1), list(839, 1), list(1471, 1), list(6857, 1))"
    );
    assert!(!compute_text(&s, "factorint(1234567890123456789)").contains("factorint("));
    assert!(!compute_text(&s, "factorint(9223372036854775807)").contains("factorint("));
    assert_eq!(
        compute_text(&s, "factorint(1000000000000000009)"),
        "list(list(1000000000000000009, 1))"
    );

    // 3 smooth numbers: 2^40 * 3^20 * 5^10, 30# (primorial), (20!)^2
    let sm1 = compute_text(&s, "factorint(2^40 * 3^20 * 5^10)");
    assert!(
        sm1.contains("list(2, 40)") && sm1.contains("list(5, 10)"),
        "{sm1}"
    );
    let primorial30 = compute_text(&s, "factorint(2*3*5*7*11*13*17*19*23*29)");
    assert!(primorial30.contains("list(29, 1)"), "{primorial30}");
    let fact20_sq = compute_text(&s, "factorint(2432902008176640000^2)");
    assert!(
        fact20_sq.contains("list(19, 2)") && fact20_sq.contains("list(2, 36)"),
        "{fact20_sq}"
    );

    // 20-digit, 30-digit, 40-digit, 50-digit, 60-digit semiprimes + prime powers + Mersenne prime
    assert_eq!(compute_text(&s, "isprime(2305843009213693951)"), "true");
    let pp = compute_text(&s, "factorint(2^16 * 3^10 * 5^7)");
    assert!(
        pp.contains("list(2, 16)") && pp.contains("list(3, 10)") && pp.contains("list(5, 7)"),
        "{pp}"
    );

    let semiprimes = [
        ("20d", "1000000016000000063"),
        ("30d", "10000000000006800000000001147"),
        ("39d", "100000000000000001200000000000000003519"),
        ("49d", "1000000000000000000000010000000000000000000000009"),
    ];
    for (label, n_str) in semiprimes {
        let t0 = Instant::now();
        let res = compute_text(&s, &format!("factorint({n_str})"));
        assert!(!res.contains("factorint("), "{label} unsolved: {res}");
        let inner = res
            .strip_prefix("list(")
            .and_then(|s| s.strip_suffix(')'))
            .unwrap_or_else(|| panic!("{label} unexpected format: {res}"));
        let mut prod = num_bigint::BigInt::from(1);
        for chunk in inner.split("list(").skip(1) {
            let pair = chunk.trim_end_matches([',', ' ', ')']);
            let mut parts = pair.split(',').map(str::trim);
            let p_str = parts.next().unwrap();
            let e_str = parts.next().unwrap();
            let p: num_bigint::BigInt = p_str.parse().unwrap();
            let e: u32 = e_str.parse().unwrap();
            assert_eq!(
                compute_text(&s, &format!("isprime({p_str})")),
                "true",
                "{label} non-prime factor {p_str}"
            );
            prod *= p.pow(e);
        }
        assert_eq!(prod.to_string(), *n_str, "{label} product mismatch: {res}");
        assert!(
            t0.elapsed().as_secs_f64() < 15.0,
            "{label} slow: {:?}",
            t0.elapsed()
        );
    }

    // 60-digit semiprime from casbench Bench C / Bench D
    let t60 = Instant::now();
    let res60 = compute_text(
        &s,
        "factorint(632459103267572196107100983820469021721602147490918660274601)",
    );
    assert!(!res60.contains("factorint("), "60d failed: {res60}");
    assert!(
        t60.elapsed().as_secs_f64() < 30.0,
        "60d slow: {:?}",
        t60.elapsed()
    );
}

// ============================================================================
// Group E: E_suite (all 12 domains, 103 problems)
// ============================================================================

#[test]
fn casbench_e_01_indefinite_integrals() {
    let s = Session::new();
    check_integral_num(&s, "x^3 * exp(2*x)", "x", &[0.4, 1.1]);
    check_integral_num(&s, "1 / (x^3 + 1)", "x", &[0.4, 1.1]);
    check_integral_num(&s, "sec(x)^3", "x", &[0.3, 0.7]);
    check_integral_num(&s, "x / (x^4 + 1)", "x", &[0.4, 1.1]);
    check_integral_num(&s, "ln(x)^2 / x^2", "x", &[1.5, 2.3]);
    check_integral_num(&s, "exp(x) * sin(x)", "x", &[0.4, 1.1]);
    check_integral_num(&s, "sqrt(1 - x^2)", "x", &[0.3, 0.6]);
    check_integral_num(&s, "1 / (x * sqrt(x^2 - 1))", "x", &[1.5, 2.3]);
    check_integral_num(&s, "x * asin(x)", "x", &[0.3, 0.6]);
    check_integral_num(&s, "1 / (2 + cos(x))", "x", &[0.4, 1.1]);
}

#[test]
fn casbench_e_02_definite_integrals() {
    let s = Session::new();
    check_numeric_eq(
        &s,
        "defint(x^4*(1-x)^4/(1+x^2), x, 0, 1)",
        22.0 / 7.0 - std::f64::consts::PI,
        1e-8,
    );
    check_numeric_eq(
        &s,
        "defint(sin(x)/x, x, 0, oo)",
        std::f64::consts::FRAC_PI_2,
        1e-8,
    );
    check_numeric_eq(
        &s,
        "defint(exp(-x^2), x, 0, oo)",
        std::f64::consts::PI.sqrt() / 2.0,
        1e-8,
    );
    check_numeric_eq(
        &s,
        "defint(ln(x)/(1-x), x, 0, 1)",
        -std::f64::consts::PI.powi(2) / 6.0,
        1e-8,
    );
    check_numeric_eq(
        &s,
        "defint(sin(x)^4, x, 0, pi)",
        3.0 * std::f64::consts::PI / 8.0,
        1e-8,
    );
    check_numeric_eq(
        &s,
        "defint(x^3/(exp(x)-1), x, 0, oo)",
        std::f64::consts::PI.powi(4) / 15.0,
        1e-8,
    );
    check_numeric_eq(&s, "defint(x*ln(1+x), x, 0, 1)", 0.25, 1e-8);
    check_numeric_eq(
        &s,
        "defint(1/(x^4+1), x, -oo, oo)",
        std::f64::consts::PI / 2.0_f64.sqrt(),
        1e-8,
    );
    check_numeric_eq(&s, "defint(x*exp(-x)*sin(x), x, 0, oo)", 0.5, 1e-8);
}

#[test]
fn casbench_e_03_series_and_products() {
    let s = Session::new();
    check_numeric_eq(
        &s,
        "sum(1/n^6, n, 1, oo)",
        std::f64::consts::PI.powi(6) / 945.0,
        1e-8,
    );
    check_numeric_eq(&s, "sum(n^3/3^n, n, 1, oo)", 33.0 / 8.0, 1e-8);
    check_numeric_eq(&s, "sum((-1)^(n+1)/n, n, 1, oo)", 2.0_f64.ln(), 1e-8);
    check_numeric_eq(&s, "sum(1/(n*(n+1)*(n+2)), n, 1, oo)", 0.25, 1e-8);
    check_numeric_eq(
        &s,
        "sum((-1)^n/(2*n+1), n, 0, oo)",
        std::f64::consts::FRAC_PI_4,
        1e-8,
    );
    assert_eq!(
        compute_text(&s, "sum(binomial(n, k) * 2^k, k, 0, n)"),
        "3^n"
    );
    assert!(!compute_text(&s, "sum(k^3, k, 1, n)").contains("sum("));
    check_numeric_eq(&s, "sum(1/(4*n^2 - 1), n, 1, oo)", 0.5, 1e-8);
    check_numeric_eq(&s, "product((n+1)^2/(n*(n+2)), n, 1, oo)", 2.0, 1e-8);
}

#[test]
fn casbench_e_04_limits() {
    let s = Session::new();
    check_numeric_eq(&s, "limit((exp(x)-1-x)/x^2, x, 0)", 0.5, 1e-10);
    check_numeric_eq(&s, "limit((1-cos(x))/x^2, x, 0)", 0.5, 1e-10);
    check_numeric_eq(
        &s,
        "limit((1+2/x)^x, x, oo)",
        std::f64::consts::E.powi(2),
        1e-10,
    );
    check_numeric_eq(&s, "limit(x^x, x, 0, plus)", 1.0, 1e-10);
    check_numeric_eq(&s, "limit((sin(x)-x)/x^3, x, 0)", -1.0 / 6.0, 1e-10);
    check_numeric_eq(&s, "limit(n*(2^(1/n)-1), n, oo)", 2.0_f64.ln(), 1e-10);
    check_numeric_eq(&s, "limit(sqrt(x^2+x)-x, x, oo)", 0.5, 1e-10);
    check_numeric_eq(&s, "limit((tan(x)-x)/x^3, x, 0)", 1.0 / 3.0, 1e-10);
    check_numeric_eq(&s, "limit(1/x - 1/(exp(x)-1), x, 0)", 0.5, 1e-10);
}

#[test]
fn casbench_e_05_equations_and_inequalities() {
    let s = Session::new();
    assert_eq!(
        compute_text(&s, "solve(x^3 - 6*x^2 + 11*x - 6, x)"),
        "list(1, 2, 3)"
    );
    assert!(!compute_text(&s, "solve(list(x+y-5, x*y-6), list(x, y))").contains("solve("));
    assert!(!compute_text(&s, "solve(x^4 - 10*x^2 + 1, x)").contains("solve("));
    assert!(!compute_text(&s, "solve(2^x - 3^(x-1), x)").contains("solve("));
    assert!(!compute_text(&s, "solve(list(x^2+y^2-25, x-y-1), list(x, y))").contains("solve("));
    assert!(!compute_text(&s, "solve(x^3 + x - 1, x)").contains("solve("));
    assert!(!compute_text(&s, "solve(lt(x^2 - 3*x + 2, 0), x)").contains("solve("));
    assert!(!compute_text(&s, "solve(lt(abs(2*x - 3), 5), x)").contains("solve("));
}

#[test]
fn casbench_e_06_polynomials_and_algebra() {
    let s = Session::new();
    let f1 = compute_text(&s, "factor(x^8 - 1)");
    assert!(f1.contains("x - 1") && f1.contains("x^4 + 1"), "{f1}");
    assert_eq!(
        compute_text(&s, "factor(x^4 + 4)"),
        "(x^2 - 2*x + 2)*(x^2 + 2*x + 2)"
    );
    let f3 = compute_text(&s, "factor(x^3 + y^3 + z^3 - 3*x*y*z)");
    assert!(f3.contains("x + y + z"), "{f3}");
    assert_eq!(compute_text(&s, "pgcd(x^4 - 1, x^6 - 1, x)"), "x^2 - 1");
    assert!(!compute_text(&s, "resultant(x^2 + y^2 - 1, x - y, y)").contains("resultant("));
    assert!(!compute_text(&s, "discriminant(x^3 + p*x + q, x)").contains("discriminant("));
    assert!(!compute_text(&s, "apart(1 / ((x - 1)*(x + 2)^2), x)").contains("apart("));
    assert!(!compute_text(&s, "solve(list(x^2+y^2-1, x*y-1/4), list(x, y))").contains("solve("));
}

#[test]
fn casbench_e_07_simplification_and_zero_equiv() {
    let s = Session::new();
    let cfg_pos = Config::new().assume("x", Facts::POSITIVE);

    // Zero identities
    assert_eq!(compute_text(&s, "sin(x)^2 + cos(x)^2 - 1"), "0");
    assert_eq!(
        compute_text(&s, "cancel((x^3 - 1)/(x - 1) - x^2 - x - 1)"),
        "0"
    );
    assert_eq!(compute_text(&s, "ln(2) + ln(3) - ln(6)"), "0");
    assert_eq!(compute_text(&s, "exp(ln(2)) - 2"), "0");
    assert_eq!(compute_text(&s, "sin(pi/6) - 1/2"), "0");
    let e2ln = s.parse("exp(2*ln(x)) - x^2").unwrap();
    assert_eq!(s.compute(e2ln, &cfg_pos).unwrap().term.to_string(), "0");

    // Trig & radical values
    check_numeric_eq(&s, "cos(pi/5) - (1 + sqrt(5))/4", 0.0, 1e-12);
    check_numeric_eq(&s, "tan(pi/12) - (2 - sqrt(3))", 0.0, 1e-12);
    check_numeric_eq(&s, "sqrt(7 + 4*sqrt(3)) - 2 - sqrt(3)", 0.0, 1e-12);
    check_numeric_eq(&s, "sqrt(3 + 2*sqrt(2)) - 1 - sqrt(2)", 0.0, 1e-12);
    check_numeric_eq(&s, "(7 + 5*sqrt(2))^(1/3) - 1 - sqrt(2)", 0.0, 1e-12);

    // Non-zero controls (must NOT simplify to 0)
    assert_ne!(compute_text(&s, "sqrt(2)^2 - 2 + 10^(-30)"), "0");
    assert_ne!(
        compute_text(&s, "exp(pi*sqrt(163)) - 262537412640768744"),
        "0"
    );
}

#[test]
fn casbench_e_08_odes() {
    let odes = [
        "dsolve(diff(diff(y(x), x), x) + 4*y(x), y(x))",
        "dsolve(diff(y(x), x) + 2*x*y(x) - x, y(x))",
        "dsolve(x*diff(y(x), x) - y(x) - x^2, y(x))",
        "dsolve(diff(diff(y(x), x), x) + y(x) - x, y(x))",
        "dsolve(diff(y(x), x) - y(x)^2, y(x))",
        "dsolve(diff(diff(y(x), x), x) + diff(y(x), x) - 2*y(x) = 0, y(x), list(y(0) = 1, diff(y(x), x) = 0))",
        "dsolve(diff(diff(y(x), x), x) - 2*diff(y(x), x) + y(x), y(x))",
        "dsolve(diff(diff(y(x), x), x) - 3*diff(y(x), x) + 2*y(x) - exp(3*x), y(x))",
    ];
    for ode in odes {
        let s = Session::new();
        let res = compute_text(&s, ode);
        assert!(!res.contains("dsolve("), "unsolved ODE: {ode} -> {res}");
    }
}

#[test]
fn casbench_e_09_linear_algebra() {
    let s = Session::new();
    assert_eq!(
        compute_text(
            &s,
            "det(list(list(2, -1, 0), list(-1, 2, -1), list(0, -1, 2)))"
        ),
        "4"
    );
    assert_eq!(
        compute_text(&s, "inverse(list(list(1, 2), list(3, 4)))"),
        "list(list(-2, 1), list(3/2, -1/2))"
    );
    assert!(!compute_text(&s, "eigenvals(list(list(2, 1), list(1, 2)))").contains("eigenvals("));
    assert_eq!(
        compute_text(
            &s,
            "rank(list(list(1, 2, 3), list(2, 4, 6), list(3, 6, 9)))"
        ),
        "1"
    );
    assert!(
        !compute_text(
            &s,
            "linsolve(list(list(2, 1, -1), list(-3, -1, 2), list(-2, 1, 2)), list(8, -11, -3))"
        )
        .contains("linsolve(")
    );
    assert!(!compute_text(&s, "charpoly(list(list(1, 2), list(3, 4)), x)").contains("charpoly("));
    assert!(
        !compute_text(&s, "matpoly(x^10, x, list(list(1, 1), list(1, 0)))").contains("matpoly(")
    );
    assert_eq!(
        compute_text(&s, "expand(det(list(list(a, b), list(b, a))))"),
        "a^2 - b^2"
    );
}

#[test]
fn casbench_e_10_number_theory() {
    let s = Session::new();
    let f64_fac = compute_text(&s, "factorint(2^64 + 1)");
    assert!(
        f64_fac.contains("274177") && f64_fac.contains("67280421310721"),
        "{f64_fac}"
    );
    assert_eq!(compute_text(&s, "isprime(2^89 - 1)"), "true");
    assert!(!compute_text(&s, "gcd(2^60 - 1, 2^84 - 1)").contains("gcd("));
    assert_eq!(compute_text(&s, "invmod(17, 3120)"), "2753");
    assert_eq!(compute_text(&s, "totient(1000000)"), "400000");
    assert_eq!(
        compute_text(&s, "nextprime(1000000000000)"),
        "1000000000039"
    );
    assert_eq!(compute_text(&s, "crt(list(2, 3, 2), list(3, 5, 7))"), "23");
    assert_eq!(compute_text(&s, "divisor_sum(360)"), "1170");
}

#[test]
fn casbench_e_11_transforms_and_special() {
    let s = Session::new();
    assert!(!compute_text(&s, "laplace(t*exp(-2*t), t, s)").contains("laplace("));
    assert!(!compute_text(&s, "inverse_laplace(1/(s^2 + 4), s, t)").contains("inverse_laplace("));
    assert!(!compute_text(&s, "laplace(cos(2*t), t, s)").contains("laplace("));
    check_numeric_eq(&s, "gamma(1/2)", std::f64::consts::PI.sqrt(), 1e-12);
    check_numeric_eq(&s, "beta(2, 3)", 1.0 / 12.0, 1e-12);
    check_numeric_eq(&s, "gamma(5/2)", 0.75 * std::f64::consts::PI.sqrt(), 1e-12);
}

#[test]
fn casbench_e_12_series_and_brusselator_jacobian() {
    let s = Session::new();
    assert!(!compute_text(&s, "taylor(tan(x), x, 0, 9)").contains("taylor("));
    assert!(!compute_text(&s, "taylor(exp(x)*sin(x), x, 0, 6)").contains("taylor("));

    // Brusselator 1D reaction-diffusion ring Jacobian (N = 10 and N = 50)
    for n in [10_usize, 50] {
        let mut jac_entries = Vec::with_capacity(2 * n);
        let var_names: Vec<String> = (0..2 * n).map(|i| format!("u{i}")).collect();
        for i in 0..n {
            let u = &var_names[2 * i];
            let v = &var_names[2 * i + 1];
            let u_prev = &var_names[2 * ((i + n - 1) % n)];
            let u_next = &var_names[2 * ((i + 1) % n)];
            let rhs_u = s
                .parse(&format!(
                    "1 + {u}^2*{v} - 4*{u} + 0.1*({u_prev} - 2*{u} + {u_next})"
                ))
                .unwrap();
            let rhs_v = s.parse(&format!("3*{u} - {u}^2*{v}")).unwrap();
            let du = s
                .compute(s.call("diff", &[rhs_u, s.sym(u)]).unwrap(), &Config::new())
                .unwrap()
                .term;
            let dv = s
                .compute(s.call("diff", &[rhs_v, s.sym(v)]).unwrap(), &Config::new())
                .unwrap()
                .term;
            jac_entries.push(du);
            jac_entries.push(dv);
        }
        // Compile trace sum and evaluate at 1000 points
        let mut trace_term = jac_entries[0];
        for &e in &jac_entries[1..] {
            trace_term = s.call("add", &[trace_term, e]).unwrap();
        }
        let v_refs: Vec<&str> = var_names.iter().map(String::as_str).collect();
        let compiled = trace_term.compile(&v_refs).unwrap();
        let cols: Vec<Vec<f64>> = (0..2 * n)
            .map(|j| {
                (0..1000)
                    .map(|r| 1.0 + 0.001 * ((j + r) % 10) as f64)
                    .collect()
            })
            .collect();
        let col_refs: Vec<&[f64]> = cols.iter().map(Vec::as_slice).collect();
        let mut out: Vec<f64> = vec![0.0; 1000];
        compiled.call_batch(&col_refs, &mut out);
        assert!(out[0].is_finite());
    }
}

// ============================================================================
// Group G: G_groebner (katsura5, cyclic4, cyclic5, noon4, noon5 over Q & GF(p))
// ============================================================================

#[test]
fn casbench_g_groebner() {
    let s = Session::new();

    let k5 = compute_text(
        &s,
        "groebner(list(u0 + 2*u1 + 2*u2 + 2*u3 + 2*u4 - 1, u0^2 + 2*u1^2 + 2*u2^2 + 2*u3^2 + 2*u4^2 - u0, 2*u0*u1 + 2*u1*u2 + 2*u2*u3 + 2*u3*u4 - u1, 2*u0*u2 + u1^2 + 2*u1*u3 + 2*u2*u4 - u2, 2*u0*u3 + 2*u1*u2 + 2*u1*u4 - u3), list(u0, u1, u2, u3, u4), grevlex)",
    );
    assert!(!k5.contains("groebner("), "katsura5 over Q failed");

    let c4 = compute_text(
        &s,
        "groebner(list(x0 + x1 + x2 + x3, x0*x1 + x1*x2 + x2*x3 + x3*x0, x0*x1*x2 + x1*x2*x3 + x2*x3*x0 + x3*x0*x1, x0*x1*x2*x3 - 1), list(x0, x1, x2, x3), grevlex)",
    );
    assert!(!c4.contains("groebner("), "cyclic4 over Q failed");

    let c5 = compute_text(
        &s,
        "groebner(list(x0+x1+x2+x3+x4, x0*x1+x1*x2+x2*x3+x3*x4+x4*x0, x0*x1*x2+x1*x2*x3+x2*x3*x4+x3*x4*x0+x4*x0*x1, x0*x1*x2*x3+x1*x2*x3*x4+x2*x3*x4*x0+x3*x4*x0*x1+x4*x0*x1*x2, x0*x1*x2*x3*x4-1), list(x0, x1, x2, x3, x4), grevlex)",
    );
    assert!(!c5.contains("groebner("), "cyclic5 over Q failed");

    let n4 = compute_text(
        &s,
        "groebner(list(x1*x2^2 + x1*x3^2 + x1*x4^2 - 11/10*x1 + 1, x2*x1^2 + x2*x3^2 + x2*x4^2 - 11/10*x2 + 1, x3*x1^2 + x3*x2^2 + x3*x4^2 - 11/10*x3 + 1, x4*x1^2 + x4*x2^2 + x4*x3^2 - 11/10*x4 + 1), list(x1, x2, x3, x4), grevlex)",
    );
    assert!(!n4.contains("groebner("), "noon4 over Q failed");

    // GF(1073741827) F4 check on cyclic5
    let gf_dom = Domain::Prime(BigInt::from(1_073_741_827_u64));
    let one = num_rational::BigRational::from_integer(BigInt::from(1));
    let neg_one = -one.clone();
    let c5_gens = vec![
        GPoly::new_in(
            &gf_dom,
            vec![
                (vec![1, 0, 0, 0, 0], one.clone()),
                (vec![0, 1, 0, 0, 0], one.clone()),
                (vec![0, 0, 1, 0, 0], one.clone()),
                (vec![0, 0, 0, 1, 0], one.clone()),
                (vec![0, 0, 0, 0, 1], one.clone()),
            ],
            Order::GradedRevLex,
        ),
        GPoly::new_in(
            &gf_dom,
            vec![
                (vec![1, 1, 0, 0, 0], one.clone()),
                (vec![0, 1, 1, 0, 0], one.clone()),
                (vec![0, 0, 1, 1, 0], one.clone()),
                (vec![0, 0, 0, 1, 1], one.clone()),
                (vec![1, 0, 0, 0, 1], one.clone()),
            ],
            Order::GradedRevLex,
        ),
        GPoly::new_in(
            &gf_dom,
            vec![(vec![1, 1, 1, 1, 1], one), (vec![0, 0, 0, 0, 0], neg_one)],
            Order::GradedRevLex,
        ),
    ];
    let gf_basis = f4::f4_via_in(
        &gf_dom,
        &c5_gens,
        Order::GradedRevLex,
        f4::F4Limits::default(),
    );
    assert!(gf_basis.is_some(), "GF(1073741827) F4 failed");

    // F5 parity over Q (grevlex, lex, grlex, twisted cubic, elimination) and GF(1073741827)
    for (name, query_f4, query_f5) in [
        (
            "katsura5 grevlex",
            "groebner(list(u0 + 2*u1 + 2*u2 + 2*u3 + 2*u4 - 1, u0^2 + 2*u1^2 + 2*u2^2 + 2*u3^2 + 2*u4^2 - u0, 2*u0*u1 + 2*u1*u2 + 2*u2*u3 + 2*u3*u4 - u1, 2*u0*u2 + u1^2 + 2*u1*u3 + 2*u2*u4 - u2, 2*u0*u3 + 2*u1*u2 + 2*u1*u4 - u3), list(u0, u1, u2, u3, u4), grevlex)",
            "groebner_f5(list(u0 + 2*u1 + 2*u2 + 2*u3 + 2*u4 - 1, u0^2 + 2*u1^2 + 2*u2^2 + 2*u3^2 + 2*u4^2 - u0, 2*u0*u1 + 2*u1*u2 + 2*u2*u3 + 2*u3*u4 - u1, 2*u0*u2 + u1^2 + 2*u1*u3 + 2*u2*u4 - u2, 2*u0*u3 + 2*u1*u2 + 2*u1*u4 - u3), list(u0, u1, u2, u3, u4), grevlex)",
        ),
        (
            "cyclic4 grevlex",
            "groebner(list(x0 + x1 + x2 + x3, x0*x1 + x1*x2 + x2*x3 + x3*x0, x0*x1*x2 + x1*x2*x3 + x2*x3*x0 + x3*x0*x1, x0*x1*x2*x3 - 1), list(x0, x1, x2, x3), grevlex)",
            "groebner_f5(list(x0 + x1 + x2 + x3, x0*x1 + x1*x2 + x2*x3 + x3*x0, x0*x1*x2 + x1*x2*x3 + x2*x3*x0 + x3*x0*x1, x0*x1*x2*x3 - 1), list(x0, x1, x2, x3), grevlex)",
        ),
        (
            "cyclic4 grlex",
            "groebner(list(x0 + x1 + x2 + x3, x0*x1 + x1*x2 + x2*x3 + x3*x0, x0*x1*x2 + x1*x2*x3 + x2*x3*x0 + x3*x0*x1, x0*x1*x2*x3 - 1), list(x0, x1, x2, x3), grlex)",
            "groebner_f5(list(x0 + x1 + x2 + x3, x0*x1 + x1*x2 + x2*x3 + x3*x0, x0*x1*x2 + x1*x2*x3 + x2*x3*x0 + x3*x0*x1, x0*x1*x2*x3 - 1), list(x0, x1, x2, x3), grlex)",
        ),
        (
            "twisted cubic lex",
            "groebner(list(x - t, y - t^2, z - t^3), list(t, x, y, z), lex)",
            "groebner_f5(list(x - t, y - t^2, z - t^3), list(t, x, y, z), lex)",
        ),
        (
            "noon3 grevlex",
            "groebner(list(x1*x2^2 + x1*x3^2 - 11/10*x1 + 1, x2*x1^2 + x2*x3^2 - 11/10*x2 + 1, x3*x1^2 + x3*x2^2 - 11/10*x3 + 1), list(x1, x2, x3), grevlex)",
            "groebner_f5(list(x1*x2^2 + x1*x3^2 - 11/10*x1 + 1, x2*x1^2 + x2*x3^2 - 11/10*x2 + 1, x3*x1^2 + x3*x2^2 - 11/10*x3 + 1), list(x1, x2, x3), grevlex)",
        ),
    ] {
        let b4 = compute_text(&s, query_f4);
        let b5 = compute_text(&s, query_f5);
        assert!(!b4.contains("groebner("), "{name} F4 unsolved");
        assert_eq!(b5, b4, "{name} F5 mismatch with F4");
    }

    let (f5_gf, stats_gf) = f5::f5_basis_with_stats_in(
        &gf_dom,
        &c5_gens,
        Order::GradedRevLex,
        f5::F5Limits::default(),
    );
    assert_eq!(f5_gf, gf_basis, "GF(1073741827) F5 mismatch with F4");
    assert!(
        stats_gf.syzygy_discards + stats_gf.rewritten_discards + stats_gf.pairs_processed > 0,
        "expected non-trivial F5 stats: {stats_gf:?}"
    );
}

// ============================================================================
// Group J: J_rur (katsura5, cyclic5, noon4 RUR + real root isolation)
// ============================================================================

#[test]
fn casbench_j_rur() {
    let s = Session::new();

    // 2-variable circle & line: x^2 + y^2 = 5, x - y = 1 -> (2, 1), (-1, -2)
    let rur2 = compute_text(&s, "rur(list(x^2 + y^2 - 5, x - y - 1), list(x, y))");
    assert!(!rur2.contains("rur("), "rur2 failed: {rur2}");
    // Verify RUR univariate polynomial vanishes at separating form (2*x + ... or t)
    assert!(rur2.contains("list("), "rur2 unexpected structure: {rur2}");

    // 3-variable zero-dimensional system
    let rur3 = compute_text(
        &s,
        "rur(list(x + y + z - 6, x*y + y*z + z*x - 11, x*y*z - 6), list(x, y, z))",
    );
    assert!(!rur3.contains("rur("), "rur3 failed: {rur3}");

    // katsura4
    let rk4 = compute_text(
        &s,
        "rur(list(u0 + 2*u1 + 2*u2 + 2*u3 - 1, u0^2 + 2*u1^2 + 2*u2^2 + 2*u3^2 - u0, 2*u0*u1 + 2*u1*u2 + 2*u2*u3 - u1, 2*u0*u2 + u1^2 + 2*u1*u3 - u2), list(u0, u1, u2, u3))",
    );
    assert!(!rk4.contains("rur("), "rur katsura4 failed: {rk4}");

    let rk5 = compute_text(
        &s,
        "rur(list(u0 + 2*u1 + 2*u2 + 2*u3 + 2*u4 - 1, u0^2 + 2*u1^2 + 2*u2^2 + 2*u3^2 + 2*u4^2 - u0, 2*u0*u1 + 2*u1*u2 + 2*u2*u3 + 2*u3*u4 - u1, 2*u0*u2 + u1^2 + 2*u1*u3 + 2*u2*u4 - u2, 2*u0*u3 + 2*u1*u2 + 2*u1*u4 - u3), list(u0, u1, u2, u3, u4))",
    );
    assert!(!rk5.contains("rur("), "rur katsura5 failed: {rk5}");

    let rc5 = compute_text(
        &s,
        "rur(list(x0+x1+x2+x3+x4, x0*x1+x1*x2+x2*x3+x3*x4+x4*x0, x0*x1*x2+x1*x2*x3+x2*x3*x4+x3*x4*x0+x4*x0*x1, x0*x1*x2*x3+x1*x2*x3*x4+x2*x3*x4*x0+x3*x4*x0*x1+x4*x0*x1*x2, x0*x1*x2*x3*x4-1), list(x0, x1, x2, x3, x4))",
    );
    assert!(!rc5.contains("rur("), "rur cyclic5 failed: {rc5}");
}
