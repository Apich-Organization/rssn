//! The public symbolic API, the paper example and high-genus certificates.

use rssn::api::AbelianIntegrability;
use rssn::api::AbelianReduction;
use rssn::api::AbelianReductionError;
use rssn::api::Session;

const CURVE: &str = "(t^2+1)*(t^9+t+1)";
const CURVE_DERIVATIVE: &str = "(2*t*(t^9+t+1)+(t^2+1)*(9*t^8+1))";
const GENUS_FIVE_PRIMITIVE: &str =
    "z^3*y/((t^2+1)^4*(t^2+t+3)^3)+z^2*(1+y)/(t^2+t+3)^4+z*t^27*y/(t^2+1)+z^5/5";

fn reduce<'s>(
    s: &'s Session,
    f: &str,
    curve: &str,
) -> Result<AbelianReduction<'s>, AbelianReductionError> {
    s.reduce_abelian(
        s.parse(f).unwrap(),
        s.sym("z"),
        s.sym("t"),
        s.sym("y"),
        s.parse(curve).unwrap(),
    )
}

#[test]
fn first_reducible_polynomial_degree_recovers_the_slope() {
    let s = Session::new();
    for (curve, derivative_half) in [("t^3+1", "3*t^2/2"), ("t^4+t+1", "2*t^3+1/2")] {
        let result = reduce(&s, derivative_half, curve).unwrap();
        assert_eq!(result.integrability, AbelianIntegrability::Exact);
        assert_eq!(result.remainder.to_string(), "0");
        assert_eq!(result.primitive.to_string(), "y");
    }
}

#[test]
fn paper_example_cancels_normal_and_ramified_contributions() {
    // Chen et al., ISSAC 2026, Examples 15 and 21.
    let s = Session::new();
    let f = "((t^2-t-1)*y-4+(2*z+2)*t^4+(4*z+2)*t^3-4*z*t^2-4*t)/((t+1)*t^2)";
    let result = reduce(&s, f, "4*(t^3+1)").unwrap();
    assert_eq!(result.integrability, AbelianIntegrability::Exact);
    assert_eq!(result.remainder.to_string(), "0");
    let expected = s.parse("(1+y)/t+z*y/(t+1)").unwrap();
    for (z, t) in [(0.125, 0.5_f64), (-2.0, 3.25), (10.0, 1.0)] {
        let y = (4.0 * (t.powi(3) + 1.0)).sqrt();
        let bindings = [("z", z), ("t", t), ("y", y)];
        assert!(
            (result.primitive.eval(&bindings).unwrap() - expected.eval(&bindings).unwrap()).abs()
                < 5e-13
        );
    }
    println!("PAPER_PRIMITIVE {}", result.primitive);
}

fn genus_five_input() -> String {
    curve_input(CURVE, CURVE_DERIVATIVE)
}

fn curve_input(
    curve: &str,
    derivative: &str,
) -> String {
    let r = "(t^2+1)";
    let s = "(t^2+t+3)";
    let q = format!("({curve})");
    let dq = format!("({derivative})");
    format!(
        "3*z^2*y/({r}^4*{s}^3)+z^3*({dq}/(2*{r}^4*{s}^3)-{q}*(8*t/({r}^5*{s}^3)+3*(2*t+1)/({r}^4*{s}^4)))\
        +2*z*(1+y)/{s}^4+z^2*({dq}/(2*{s}^4)-4*(2*t+1)*(y+{q})/{s}^5)\
        +t^27*y/{r}+z*(27*t^26*{q}/{r}+t^27*{dq}/(2*{r})-2*t^28*{q}/{r}^2)+z^4"
    )
}

#[test]
fn genus_twenty_recovers_the_same_primitive_and_certifies_a_new_obstruction() {
    let s = Session::new();
    let curve = "(t^2+1)*(t^39+t+1)";
    let f = curve_input(curve, "2*t*(t^39+t+1)+(t^2+1)*(39*t^38+1)");
    let exact = reduce(&s, &f, curve).unwrap();
    let altered = reduce(&s, &format!("({f})+(z-1)*t^38"), curve).unwrap();
    assert_eq!(exact.integrability, AbelianIntegrability::Exact);
    assert_eq!(exact.remainder.to_string(), "0");
    assert_eq!(altered.primitive.to_string(), exact.primitive.to_string());
    assert_eq!(
        altered.integrability,
        AbelianIntegrability::NonElementary {
            polynomial_degree: 38,
            curve_degree: 41,
        }
    );
    println!("GENUS_TWENTY_INPUT {f}");
    println!("GENUS_TWENTY_PRIMITIVE {}", exact.primitive);
    println!("GENUS_TWENTY_OBSTRUCTION {}", altered.remainder);
}

#[test]
fn genus_five_hidden_primitive_and_nonelementarity_certificate() {
    let s = Session::new();
    let f = genus_five_input();
    let exact = reduce(&s, &f, CURVE).unwrap();
    let obstruction = reduce(&s, &format!("({f}) + (z^2-3*z)*t^8"), CURVE).unwrap();
    assert_eq!(exact.integrability, AbelianIntegrability::Exact);
    assert_eq!(exact.remainder.to_string(), "0");
    assert_eq!(
        obstruction.integrability,
        AbelianIntegrability::NonElementary {
            polynomial_degree: 8,
            curve_degree: 11
        }
    );
    assert_eq!(
        obstruction.primitive.to_string(),
        exact.primitive.to_string()
    );
    let expected = s.parse(GENUS_FIVE_PRIMITIVE).unwrap();
    let polynomial = s.parse(CURVE).unwrap();
    let expected_remainder = s.parse("(z^2-3*z)*t^8").unwrap();
    for (z, t) in [(0.125, 0.5_f64), (-2.0, 1.25), (2.0, 0.75)] {
        let y = polynomial.eval(&[("t", t)]).unwrap().sqrt();
        let bindings = [("z", z), ("t", t), ("y", y)];
        let g = expected.eval(&bindings).unwrap();
        assert!((exact.primitive.eval(&bindings).unwrap() - g).abs() < 2e-12 * g.abs().max(1.0));
        let r = expected_remainder.eval(&bindings).unwrap();
        assert!((obstruction.remainder.eval(&bindings).unwrap() - r).abs() < 2e-12);
    }
    println!("GENUS_FIVE_INPUT {f}");
    println!("GENUS_FIVE_PRIMITIVE {}", exact.primitive);
    println!("GENUS_FIVE_OBSTRUCTION {}", obstruction.remainder);
}

#[test]
fn ramified_logarithmic_residue_only_rules_out_a_rational_primitive() {
    let s = Session::new();
    let result = reduce(&s, "2*t*y/(t^2+1)", CURVE).unwrap();
    assert_eq!(result.primitive.to_string(), "0");
    assert_eq!(
        result.integrability,
        AbelianIntegrability::NoRationalPrimitive
    );
    assert_eq!(result.remainder.eval(&[("t", 1.0), ("y", 2.0)]), Some(2.0));
}

#[test]
fn simple_nonramified_poles_and_polynomial_constant_are_reduced() {
    let s = Session::new();
    let result = reduce(&s, "z^3+(3+t*y)/(t-2)", CURVE).unwrap();
    assert_eq!(
        result.integrability,
        AbelianIntegrability::NoRationalPrimitive
    );
    let bindings = [("z", 2.0), ("t", 1.0), ("y", 3.0)];
    assert_eq!(result.primitive.eval(&bindings), Some(5.0));
    assert_eq!(result.remainder.eval(&bindings), Some(-9.0));
}

#[test]
fn rational_slope_denominators_reduce_on_varied_curves() {
    let s = Session::new();
    let expected = s.parse("z^2*y/(t+y)").unwrap();
    for (q, dq) in [
        ("4*t^3+1", "12*t^2"),
        ("t^4+2*t+2", "4*t^3+2"),
        ("(t^7+5*t+5)/3", "(7*t^6+5)/3"),
    ] {
        let f = format!("2*z*y/(t+y) + z^2*(t*({dq})/2-({q}))/(t+y)^2");
        let result = reduce(&s, &f, q).unwrap();
        assert_eq!(result.integrability, AbelianIntegrability::Exact, "{q}");
        assert_eq!(result.remainder.to_string(), "0");
        let polynomial = s.parse(q).unwrap();
        for t in [0.25, 0.75, 1.5] {
            let y = polynomial.eval(&[("t", t)]).unwrap().sqrt();
            let bindings = [("t", t), ("y", y), ("z", 1.25)];
            let actual = result.primitive.eval(&bindings).unwrap();
            assert!((actual - expected.eval(&bindings).unwrap()).abs() < 5e-13);
        }
    }
}

#[test]
fn invalid_curves_and_unsupported_inputs_do_not_return_a_verdict() {
    let s = Session::new();
    assert_eq!(
        reduce(&s, "t", "(t^2+1)^2*(t^3+1)").unwrap_err(),
        AbelianReductionError::InvalidCurve
    );
    assert_eq!(
        reduce(&s, "1/(1+z)", CURVE).unwrap_err(),
        AbelianReductionError::UnsupportedExpression
    );
    assert_eq!(
        reduce(&s, "0.125*t", CURVE).unwrap_err(),
        AbelianReductionError::UnsupportedExpression
    );
    assert_eq!(
        reduce(&s, "z^33", CURVE).unwrap_err(),
        AbelianReductionError::Budget
    );
    let another = Session::new();
    assert_eq!(
        s.reduce_abelian(
            another.sym("t"),
            s.sym("z"),
            s.sym("t"),
            s.sym("y"),
            s.parse(CURVE).unwrap()
        )
        .unwrap_err(),
        AbelianReductionError::ForeignTerm
    );
}

#[test]
#[ignore = "manual timing for comparison with the SymPy coefficient ansatz"]
fn benchmark_genus_five() {
    let s = Session::new();
    let f = s.parse(&genus_five_input()).unwrap();
    let (z, t, y) = (s.sym("z"), s.sym("t"), s.sym("y"));
    let curve = s.parse(CURVE).unwrap();
    let run = || s.reduce_abelian(f, z, t, y, curve).unwrap();
    assert_eq!(run().integrability, AbelianIntegrability::Exact);
    let mut times = [0.0_f64; 3];
    for sample in &mut times {
        let start = std::time::Instant::now();
        std::hint::black_box(run());
        *sample = start.elapsed().as_secs_f64() * 1000.0;
    }
    times.sort_by(f64::total_cmp);
    println!("RSSN Abelian reduction median {:.3} ms", times[1]);
}
