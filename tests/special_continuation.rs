//! Analytic continuation, large shifts and the public numeric dispatch paths.
//! Reference values rounded from mpmath at 50 decimal digits.

use num_complex::Complex64;
use rssn::api::Config;
use rssn::api::Session;
use rssn::kernel::CallCtx;
use rssn::kernel::Value;
use rssn::kernels::special::bessel_i;
use rssn::kernels::special::hurwitz_zeta;
use rssn::kernels::special::polygamma_numerical;
use rssn::kernels::special::riemann_zeta;
use rssn::kernels::special_complex_ext::hurwitz_zeta_complex;

fn relative(
    actual: f64,
    expected: f64,
) {
    assert!(
        (actual / expected - 1.0).abs() < 1e-12,
        "{actual:e} vs {expected:e}"
    );
}

#[test]
fn negative_orders_share_real_and_complex_continuation() {
    // At q=1/8 the Fourier series can have a zero term followed by a
    // significant nonzero term. One small summand gives no tail estimate.
    for (s, q, expected) in [
        (-0.5, 0.125, 0.049_446_530_587_747_31),
        (-3.5, 0.125, 0.006_127_728_009_816_682),
        (-4.5, 0.125, 0.000_077_973_953_014_909_88),
        (-6.5, 0.125, -0.000_016_182_809_331_723_75),
        (-12.5, 0.125, 3.523_074_093_695_697e-6),
        (-12.5, 0.5, 0.040_567_962_882_890_77),
        (-12.5, 1.0, -0.040_574_967_481_194_58),
    ] {
        relative(hurwitz_zeta(s, q), expected);
        let z = hurwitz_zeta_complex(Complex64::new(s, 0.0), Complex64::new(q, 0.0));
        relative(z.re, expected);
        assert_eq!(z.im, 0.0);
    }
    let z = hurwitz_zeta_complex(Complex64::new(-12.5, 1.0), Complex64::new(0.25, 0.0));
    relative(z.re, 0.132_924_321_251_463_02);
    relative(z.im, 0.001_840_829_385_846_881_2);
}

#[test]
fn large_shifts_reflect_in_constant_stack_space() {
    let q = -999_999.5;
    let tail = hurwitz_zeta(2.0, 1.0 - q);
    relative(hurwitz_zeta(2.0, q), std::f64::consts::PI.powi(2) - tail);
    relative(hurwitz_zeta(3.0, q), hurwitz_zeta(3.0, 1.0 - q));
    relative(polygamma_numerical(2, q), -2.0 * hurwitz_zeta(3.0, 1.0 - q));
    relative(hurwitz_zeta(-1.0, q), -(q * q - q + 1.0 / 6.0) / 2.0);
    assert!(hurwitz_zeta(-12.5, q).is_nan());
    assert!(hurwitz_zeta(2.0, -1e20).is_nan());
    relative(hurwitz_zeta(-12.5, 1e20), -1e270 / 13.5);
    // Negative real part beyond 2^53: adding one would leave it unchanged.
    let z = hurwitz_zeta_complex(Complex64::new(2.0, 0.0), Complex64::new(-1e20, 1.0));
    relative(
        z.re,
        -(std::f64::consts::PI / std::f64::consts::PI.sinh()).powi(2),
    );
    assert!(z.im.abs() < 1e-13);
}

#[test]
fn negative_arguments_preserve_both_sides_of_the_cut() {
    for sign in [1.0, -1.0] {
        let q = Complex64::new(-1.25, sign * 0.0);
        let z = hurwitz_zeta_complex(Complex64::new(-12.5, 0.0), q);
        relative(z.re, -0.040_567_934_103_006_58);
        relative(z.im, sign * 16.269_535_856_523_65);
    }
    let z = hurwitz_zeta_complex(Complex64::new(2.5, 0.25), Complex64::new(-5.75, 0.5));
    relative(z.re, -1.718_576_911_095_900_5);
    relative(z.im, -4.306_471_620_641_534);
}

#[test]
fn normal_scale_and_pole_neighbors_are_not_infinite() {
    let s = 1.0_f64.next_down();
    relative(riemann_zeta(s), (s - 1.0).recip());
    relative(riemann_zeta(-200.5), -2.320_000_663_352_899e215);
    assert_eq!(riemann_zeta(-200.0), 0.0);
    assert_eq!(bessel_i(2_147_483_649.0, 0.5), 0.0);
    assert_eq!(
        bessel_i(-2_147_483_649.0, -0.5).to_bits(),
        (-0.0_f64).to_bits()
    );
    assert_eq!(bessel_i(2_147_483_648.0, 3e9), f64::INFINITY);
    assert!(bessel_i(f64::INFINITY, 0.5).is_nan());
}

#[test]
fn special_functions_reach_stable_kernels_through_both_session_paths() {
    let session = Session::new();
    for (name, n, x, expected) in [
        ("legendre", 50, 0.9, -0.170_037_659_943_836_8),
        ("chebyshevt", 50, 0.9, -0.847_153_099_844_808),
        ("chebyshevu", 50, 0.9, -1.944_251_225_746_664_6),
        ("besseli", 50, 0.5, 2.596_915_260_602_652e-95),
        ("besseli", 50, 50.0, 17_650_802_430.016_712),
    ] {
        let value = session
            .call_value(
                name,
                &[Value::int(n), Value::Float(x)],
                &CallCtx::new().numeric(1e-15),
            )
            .expect("numeric call");
        relative(value.as_f64().expect("numeric result"), expected);
        let expr = session.parse(&format!("{name}({n},x)")).expect("parse");
        let answer = session
            .compute(expr, &Config::new().numeric(1e-15).bind("x", x))
            .expect("evaluate");
        relative(answer.value.expect("numeric answer"), expected);
    }
    for (expr, x, expected) in [
        ("zeta(x)", -30.5, 149_774_871.277_934_76),
        ("hurwitz_zeta(x, 0.5)", -12.5, 0.040_567_962_882_890_77),
    ] {
        let answer = session
            .compute(
                session.parse(expr).expect("parse"),
                &Config::new().numeric(1e-15).bind("x", x),
            )
            .expect("evaluate");
        relative(answer.value.expect("numeric answer"), expected);
    }
}
