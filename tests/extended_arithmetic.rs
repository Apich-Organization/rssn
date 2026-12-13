//! Arithmetic reductions through the public parse and compute boundary.

use rssn::api::Config;
use rssn::api::Session;

#[test]
fn indeterminate_forms_cannot_become_finite_scalars() {
    let session = Session::new();
    for expr in [
        "oo - oo",
        "oo / oo",
        "0 * oo",
        "1 ^ oo",
        "oo ^ 0",
        "oo + (-oo)",
        "(oo - oo) + 1",
        "2 * (oo / oo)",
    ] {
        let term = session.parse(expr).expect("extended arithmetic");
        let answer = session.compute(term, &Config::new()).expect("compute");
        assert!(
            !answer.value.is_some_and(f64::is_finite),
            "{expr} became {} with value {:?}",
            answer.term,
            answer.value
        );
    }
}

#[test]
fn explicit_divide_and_infix_division_agree_for_irrational_powers() {
    let compute = |expr: &str| {
        let session = Session::new();
        let term = session.parse(expr).expect("quotient");
        let config = Config::new().time_limit(Some(std::time::Duration::from_secs(30)));
        let answer = session.compute(term, &config).expect("quotient reduction");
        answer.term.to_string()
    };
    let explicit = compute("divide(sqrt(pow(2,x)), pow(sqrt(1/2), exp(x)))");
    let infix = compute("sqrt(pow(2,x)) / pow(sqrt(1/2), exp(x))");
    assert_eq!(explicit, infix);
}

#[test]
fn calculus_consumes_named_arithmetic_like_infix_forms() {
    for (named, infix) in [
        ("diff(sub(x,y),x)", "diff(x-y,x)"),
        ("diff(neg(sin(x)),x)", "diff(-sin(x),x)"),
        ("integral(neg(x),x)", "integral(-x,x)"),
        ("diff(divide(x^2+1,1+x),x)", "diff((x^2+1)/(1+x),x)"),
        ("apart(divide(x^2+1,1+x),x)", "apart((x^2+1)/(1+x),x)"),
        ("limit(divide(x^2+1,1+x),x,0)", "limit((x^2+1)/(1+x),x,0)"),
    ] {
        let run = |source: &str| {
            let session = Session::new();
            let input = session.parse(source).unwrap();
            let answer = session.compute(input, &Config::new()).unwrap();
            assert!(answer.reduced, "{source} => {}", answer.term);
            answer.term.to_string()
        };
        assert_eq!(run(named), run(infix), "{named}");
    }
}

#[test]
fn singular_bounds_do_not_produce_spurious_finite_answers() {
    for (request, expected) in [
        ("limit(1/(x-pi),x,pi)", None),
        ("limit(1/(x-pi),x,3.141592653589793)", None),
        ("defint(1/(x-pi),x,0,pi)", Some("-oo")),
        ("defint(1/(x-pi),x,0,3.141592653589793)", None),
    ] {
        let session = Session::new();
        let term = session.parse(request).unwrap();
        let answer = session.compute(term, &Config::new()).unwrap();
        assert_eq!(
            answer.reduced,
            expected.is_some(),
            "{request} => {}",
            answer.term
        );
        assert!(!answer.value.is_some_and(f64::is_finite), "{request}");
        if let Some(text) = expected {
            assert_eq!(answer.term.to_string(), text);
        }
    }
}
