//! Release regressions exercised through the public parse and compute API.

use std::f64::consts::FRAC_PI_2;
use std::f64::consts::LN_2;
use std::f64::consts::PI;
use std::f64::consts::SQRT_2;

use rssn::api::Config;
use rssn::api::Session;
use rssn::api::Term;

fn reduced<'s>(
    session: &'s Session,
    source: &str,
) -> Term<'s> {
    let answer = session
        .compute(session.parse(source).unwrap(), &Config::new())
        .unwrap_or_else(|err| panic!("{source}: {err}"));
    assert!(answer.reduced, "{source} => {}", answer.term);
    answer.term
}

#[test]
fn congruences_distinguish_incompatible_residues_from_shared_factors() {
    // #267. The conflicting pair (1 mod 4, 2 mod 6) has opposite parity.
    let session = Session::new();
    for (source, expected) in [
        ("crt(list(2,3),list(3,5))", "8"),
        ("crt_general(list(2,3),list(3,5))", "list(8, 15)"),
        ("crt_general(list(1,3),list(4,6))", "list(9, 12)"),
        ("crt_general(list(-2,4),list(6,9))", "list(4, 18)"),
    ] {
        assert_eq!(reduced(&session, source).to_string(), expected, "{source}");
    }
    for source in [
        "crt(list(1,3),list(4,6))",
        "crt_general(list(1,2),list(4,6))",
        "crt_general(list(1),list(0))",
    ] {
        let answer = session
            .compute(session.parse(source).unwrap(), &Config::new())
            .unwrap();
        assert!(
            !answer.reduced && answer.value.is_none(),
            "{source} => {}",
            answer.term
        );
    }
}

#[test]
fn periodic_extrema_represent_both_branches_and_manifold_samples_are_stationary() {
    // #231. Re-evaluate the function and derivative at every representative.
    let session = Session::new();
    for (expr, scale, phase, cosine) in [
        ("sin(x)", 1.0, 0.0, false),
        ("cos(x)", 1.0, 0.0, true),
        ("sin(2*x)", 2.0, 0.0, false),
        ("cos(2*x+1)", 2.0, 1.0, true),
    ] {
        let extrema = reduced(&session, &format!("find_extrema({expr},list(x))"));
        let mut kinds = [false; 2];
        for row in extrema.children() {
            let parts = row.children();
            assert_eq!(parts.len(), 3);
            let x = parts[0].children()[0].eval(&[]).unwrap();
            let theta = scale * x + phase;
            let (f, df) = if cosine {
                (theta.cos(), -scale * theta.sin())
            } else {
                (theta.sin(), scale * theta.cos())
            };
            assert!(df.abs() < 1e-10, "{expr} at {x}");
            assert!((parts[2].eval(&[]).unwrap() - f).abs() < 1e-10);
            assert_eq!(
                parts[1].to_string(),
                if f > 0.0 {
                    "local_max"
                } else {
                    "local_min"
                }
            );
            kinds[usize::from(f > 0.0)] = true;
        }
        assert_eq!(kinds, [true, true], "{expr} => {extrema}");
    }
    let family = reduced(&session, "solve_general(2*cos(2*x),x)");
    assert_eq!(family.children().len(), 1);
    let point = family.children()[0];
    for n in -5..=5 {
        let n = f64::from(n);
        let x = point.eval(&[("n", n)]).unwrap();
        assert!((x - (n + 0.5) * FRAC_PI_2).abs() < 1e-12, "{family}");
    }
    let extrema = reduced(&session, "find_extrema(x^2*exp(y),list(x,y))");
    assert_eq!(extrema.children().len(), 2);
    for row in extrema.children() {
        let parts = row.children();
        let coords = parts[0].children();
        assert_eq!(coords[0].eval(&[]), Some(0.0));
        assert_eq!(coords[1].eval(&[]).unwrap().abs(), 1.0);
        assert_eq!(parts[1].to_string(), "local_min");
        assert_eq!(parts[2].eval(&[]), Some(0.0));
    }
    let axis = reduced(&session, "solve(list(2*x*exp(y),x^2*exp(y)),list(x,y))");
    assert_eq!(axis.to_string(), "list(list(0, y))");
    assert_eq!(
        reduced(&session, "find_extrema(exp(x),list(x))").to_string(),
        "list()"
    );
}

#[test]
fn finite_complex_float_results_survive_extraction() {
    // #207. Merely evaluating the source as complex could mask a pending
    // elementary call, so require a concrete rectangular expression too.
    let session = Session::new();
    for (source, re, im) in [
        ("sqrt(-2.0)", 0.0, SQRT_2),
        ("sqrt(-4.0)", 0.0, 2.0),
        ("(-2)^0.5", 0.0, SQRT_2),
        ("ln(-1.0)", 0.0, PI),
        ("ln(-2.5)", 2.5_f64.ln(), PI),
        ("asin(2.0)", FRAC_PI_2, -2.0_f64.acosh()),
        ("acos(2.0)", 0.0, 2.0_f64.acosh()),
        ("atanh(2.0)", 3.0_f64.ln() / 2.0, -FRAC_PI_2),
        ("log(2,-1.0)", 0.0, PI / LN_2),
        ("log(-1.0,2)", 0.0, -LN_2 / PI),
    ] {
        let term = reduced(&session, source);
        assert!(term.to_string().contains('I'), "{source} => {term}");
        let z = term.eval_complex(&[]).unwrap();
        assert!(
            (z.re - re).abs() < 1e-12 && (z.im - im).abs() < 1e-12,
            "{source} => {term}"
        );
    }
}

#[test]
fn float_poles_have_signed_infinite_values() {
    let session = Session::new();
    for (source, expected) in [
        ("gamma(0.0)", f64::INFINITY),
        ("zeta(1.0)", f64::INFINITY),
        ("besselk(0,0.0)", f64::INFINITY),
        ("bessely(0,0.0)", f64::NEG_INFINITY),
        ("digamma(0.0)", f64::NEG_INFINITY),
        ("ln(0.0)", f64::NEG_INFINITY),
    ] {
        let answer = session
            .compute(session.parse(source).unwrap(), &Config::new())
            .unwrap();
        assert!(
            answer.reduced && answer.diagnostics.is_empty(),
            "{source} => {answer:?}"
        );
        assert_eq!(answer.value, Some(expected), "{source}");
    }
}

#[test]
fn polynomial_forms_do_not_pin_pending_derivatives() {
    // #202. A fresh session excludes accidental reuse of the first graph.
    let session = Session::new();
    let result = reduced(&session, "expand(diff((x+1)^5,x))").to_string();
    assert_eq!(result, "5*x^4 + 20*x^3 + 30*x^2 + 20*x + 5");
    assert_eq!(reduced(&Session::new(), &result).to_string(), result);
    let unknown = session.parse("expand(factorint(0))").unwrap();
    let answer = session.compute(unknown, &Config::new()).unwrap();
    assert!(!answer.reduced && answer.term.to_string().contains("factorint("));
}

#[test]
fn schwarzschild_ricci_is_zero_on_the_first_compute() {
    let session = Session::new();
    let tensor = reduced(
        &session,
        concat!(
            "ricci(list(list(-(1-2*M/r),0,0,0), list(0,1/(1-2*M/r),0,0),",
            "list(0,0,r^2,0), list(0,0,0,r^2*sin(th)^2)), list(t,r,th,ph))"
        ),
    );
    assert!(!tensor.to_string().contains("diff("));
    assert_eq!(tensor.as_tensor(), Some((vec![4, 4], vec![0.0; 16])));
}

#[test]
fn mixed_radical_primitive_keeps_only_the_source_variable() {
    let session = Session::new();
    for expr in [
        "x*exp(atan(x))/(1+x^2)^(3/2)",
        "x*exp(atan(x))*(1+x^2)^(-3/2)",
    ] {
        let term = reduced(&session, &format!("integral({expr},x)"));
        assert_eq!(term.free_symbols(), ["x"]);
        for x in [-2.0_f64, 0.0, 3.0] {
            let expected = (x - 1.0) * x.atan().exp() / (2.0 * (1.0 + x * x).sqrt());
            let actual = term.eval(&[("x", x)]).unwrap();
            assert!((actual - expected).abs() < 1e-12, "{term} at {x}");
        }
    }
}

#[test]
fn no_unique_numeric_mode_is_an_absent_value_not_a_free_symbol() {
    let session = Session::new();
    for input in ["mode(list(1,2,3))", "mode(list(1,2,1,2))"] {
        let term = reduced(&session, input);
        let value = term.to_value().unwrap();
        assert!(
            matches!(&value, rssn::kernel::value::Value::Variant(v) if v.tag == "None" && v.payload.is_empty())
        );
        assert_eq!(session.term_of(&value).unwrap().to_string(), "None");
        assert_eq!(session.parse("None").unwrap().to_string(), "None");
    }
}
