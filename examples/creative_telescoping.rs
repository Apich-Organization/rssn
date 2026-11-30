//! Derive a recurrence for the Franel numbers and check it with exact integers.
//!
//! Run with `bazel run //:example -- creative_telescoping`.

use rssn::api::Config;
use rssn::api::Session;
use rssn::kernel::Value;

fn direct_sum(n: i64) -> i128 {
    let mut binomial = 1_i128;
    let mut sum = 1_i128;
    for k in 1..=n {
        binomial = binomial * i128::from(n - k + 1) / i128::from(k);
        sum += binomial.pow(3);
    }
    sum
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let session = Session::new();
    let config = Config::new();
    let n = session.sym("n");
    let request = session.parse("zeilberger(binomial(n,k)^3,k,n)")?;
    let result = session.compute(request, &config)?.term;
    if result.op_name().as_ref() != "list" {
        return Err(format!("no telescoper returned: {result}").into());
    }
    let [coefficients, certificate] = result
        .children()
        .try_into()
        .map_err(|_| "expected recurrence coefficients and a certificate")?;
    let [p0, p1, p2] = coefficients
        .children()
        .try_into()
        .map_err(|_| "expected an order-two recurrence")?;
    println!("{coefficients}");
    println!("Certificate: {certificate}");

    let mut previous = 1_i128;
    let mut current = 2_i128;
    for step in 0..=18 {
        let coefficient =
            |polynomial: rssn::api::Term<'_>| -> Result<i128, Box<dyn std::error::Error>> {
                let evaluated =
                    session.compute(polynomial.substitute(&[(n, session.int(step))]), &config)?;
                match evaluated.term.to_value()? {
                    | Value::Int(value) => Ok(i128::try_from(value)?),
                    | value => {
                        Err(format!("expected an exact integer coefficient, got {value:?}").into())
                    },
                }
            };
        let (a, b, c) = (coefficient(p0)?, coefficient(p1)?, coefficient(p2)?);
        let numerator = -(a * previous + b * current);
        assert_ne!(c, 0);
        assert_eq!(numerator % c, 0);
        (previous, current) = (current, numerator / c);
        assert_eq!(current, direct_sum(step + 2));
    }
    println!("F(20) = {current}; 19 exact checks against direct summation");
    Ok(())
}
