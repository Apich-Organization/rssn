//! The Risch–Bronstein tower integrator, exercised through the public API.
//!
//! Each antiderivative must come back reduced and differentiate back to the
//! integrand. The nested towers here are the ones the heuristic search does
//! not reach.

use rssn::api::Config;
use rssn::api::Session;
use rssn::api::diff;

/// `∫ f dx` is reduced and differentiates back to `f`.
fn check(
    session: &Session,
    src: &str,
) {
    let integrand = session
        .parse(src)
        .unwrap_or_else(|e| panic!("cannot parse `{src}`: {e}"));
    let request = session
        .parse(&format!("integral({src}, x)"))
        .unwrap_or_else(|e| panic!("cannot parse the request for `{src}`: {e}"));
    let answer = session
        .compute(request, &Config::new())
        .unwrap_or_else(|e| panic!("`{src}` failed: {e}"));
    assert!(answer.reduced, "`{src}` stayed a request: {}", answer.term);
    let back = session
        .compute(diff(answer.term, session.sym("x")), &Config::new())
        .unwrap_or_else(|e| panic!("cannot differentiate the answer for `{src}`: {e}"));
    let mut checked = 0;
    for point in [0.37, 0.91, 1.63, 2.3] {
        let (Some(want), Some(got)) = (
            integrand.eval(&[("x", point)]),
            back.term.eval(&[("x", point)]),
        ) else {
            continue;
        };
        if want.is_finite() && got.is_finite() {
            assert!(
                (want - got).abs() <= 1e-6 * (1.0 + want.abs().max(got.abs())),
                "`{src}` at {point}: the answer differentiates to {got}, not {want}"
            );
            checked += 1;
        }
    }
    assert!(checked > 0, "`{src}`: no sample point was usable");
}

#[test]
fn rational_functions() {
    let session = Session::new();
    check(&session, "x^3");
    check(&session, "1/(x + 1)");
    check(&session, "(2*x + 1)/(x^2 + x + 1)");
    check(&session, "x/(x^2 + 1)^2");
    check(&session, "1/(x^2 - 1)");
}

#[test]
fn exponential_extensions() {
    let session = Session::new();
    check(&session, "exp(x)");
    check(&session, "1/exp(x)");
    check(&session, "x^2*exp(x)");
    check(&session, "1/(exp(x) + 1)");
    check(&session, "1/(exp(x) + 1)^2");
    check(&session, "exp(-2*x)");
}

#[test]
fn logarithmic_extensions() {
    let session = Session::new();
    check(&session, "ln(x)");
    check(&session, "ln(x)^3");
    check(&session, "ln(x)/x");
    check(&session, "1/(x*ln(x))");
    check(&session, "ln(x) + 1 + 1/x");
}

#[test]
fn nested_towers() {
    let session = Session::new();
    // Q(x) < Q(x)(ln x) < Q(x)(ln x)(ln ln x)
    check(&session, "ln(ln(x))/(x*ln(x))");
    check(&session, "1/(x*ln(x)*ln(ln(x)))");
    // Q(x) < Q(x)(exp x) < Q(x)(exp x)(ln(exp x + 1))
    check(&session, "exp(x)*ln(exp(x) + 1)");
}

#[test]
fn mixed_algebraic_and_exponential_towers() {
    let session = Session::new();
    let input = "x * exp(atan(x)) / (1 + x^2)^(3/2)";
    check(&session, input);
    let request = session.parse(&format!("integral({input}, x)")).unwrap();
    let answer = session.compute(request, &Config::new()).unwrap();
    for x in [-4.0, -0.5, 0.0, 1.0, 3.0_f64] {
        let expected = (x - 1.0) * x.atan().exp() / (2.0 * (1.0 + x * x).sqrt());
        let actual = answer.term.eval(&[("x", x)]).unwrap();
        assert!(
            (actual - expected).abs() < 1e-10,
            "at {x}: {actual} instead of {expected}"
        );
    }
    // d(exp(x) * (1+x^2)^(1/3)/x) expressed in separated terms.
    check(
        &session,
        "exp(x) * ((1+x^2)^(1/3)*(x-1)/x^2 + 2/(3*(1+x^2)^(2/3)))",
    );
}

#[test]
fn mixed_trigonometric_tower() {
    let session = Session::new();
    // d(exp(x) * sin(x^2)/(x+1)) couples the two phase coefficients.
    check(
        &session,
        "exp(x) * (x*sin(x^2)/(x+1)^2 + 2*x*cos(x^2)/(x+1))",
    );
}

#[test]
fn affine_special_residues() {
    let session = Session::new();
    check(&session, "exp(2*x+1)*(x+2)/((x-1)^2*(x+3))");
}

#[test]
fn non_affine_rational_exponential_ei_reductions() {
    let session = Session::new();
    // d(-exp(-1) Ei(1/x+1)) and d(Ei(1/x)). The second rational fiber
    // is supported entirely at infinity.
    check(&session, "exp(1/x)/(x*(x+1))");
    check(&session, "-exp(1/x)/x");
}

#[test]
fn rational_change_of_argument_uses_the_logarithmic_integral() {
    let session = Session::new();
    check(&session, "2*x/ln(x^2+2)");
    let request = session.parse("integral(2*x/ln(x^2+2),x)").unwrap();
    let answer = session.compute(request, &Config::new()).unwrap();
    assert_eq!(answer.term.op_name().as_ref(), "li");
}

#[test]
fn centered_exponential_moments_use_kummer() {
    let session = Session::new();
    for input in [
        "(3*x^4+1)*exp((x-1)^3/10)",
        "exp(x^3)/x^2",
        "exp(1/(x+1)^3)/(x+1)^2",
        "exp(1/(x+1)^3)*(x+1)^3",
        // exp(7+u³) du with u=(x+1)/(x²+2), after expansion hides u.
        "exp((7*x^6+42*x^4+x^3+87*x^2+3*x+57)/(x^6+6*x^4+12*x^2+8))*(2-2*x-x^2)/(x^2+2)^2",
        "exp(1/(x+1/x)^3)*(1-1/x^2)/(x+1/x)^2",
    ] {
        check(&session, input);
    }
}

#[test]
fn exponential_over_a_primitive_tower() {
    let session = Session::new();
    // d(exp(x ln x) * ln(x)^4/(1+x)). The logarithmic derivative of the
    // exponential depends on the lower primitive generator.
    check(
        &session,
        "exp(x*ln(x))*((ln(x)+1)*ln(x)^4/(1+x) + 4*ln(x)^3/(x*(1+x)) - ln(x)^4/(1+x)^2)",
    );
}

#[test]
fn exponential_with_a_rational_multiplier_in_a_primitive_tower() {
    let session = Session::new();
    // d(exp(1/(x+ln(x)+3))*ln(x)^2/x). A normal pole in the logarithmic
    // generator must be handled without a dominant multiplier at infinity.
    check(
        &session,
        "exp(1/(x+ln(x)+3))*((2*ln(x)-ln(x)^2)/x^2 - ln(x)^2*(1+1/x)/(x*(x+ln(x)+3)^2))",
    );
}

#[test]
fn logarithmic_radicand_in_exponential_module() {
    let session = Session::new();
    // d(exp(x ln x) * sqrt(ln x + 3)/(1+x)). The multiplier has both a
    // polynomial part and a normal pole in the logarithmic generator.
    check(
        &session,
        "exp(x*ln(x))*sqrt(ln(x)+3)*((ln(x)+1)/(1+x) - 1/(1+x)^2 + 1/(2*x*(1+x)*(ln(x)+3)))",
    );
}

#[test]
fn tangent_normal_and_special_places() {
    let session = Session::new();
    check(&session, "(x-tan(x))/tan(x)^2");
    // d(x/(1+tan(x^2)^2)) uses the special quadratic factor.
    check(&session, "(1-4*x^2*tan(x^2))/(1+tan(x^2)^2)");
    check(&session, "(1-2*tan(ln(x)))/(1+tan(ln(x))^2)");
}

#[test]
fn trigonometric_modes_with_a_rational_phase_derivative() {
    let session = Session::new();
    // d(x*sin(ln(x))/(x+1)) couples the coefficients through i/x.
    check(&session, "sin(ln(x))/(x+1)^2 + cos(ln(x))/(x+1)");
}

#[test]
fn compact_polynomial_evaluation_differentiates_both_inputs_and_coefficients() {
    let session = Session::new();
    let x = session.sym("x");
    let expression = session.parse("poly_eval(x^2, x, x^2, 1)").unwrap();
    let result = session
        .compute(diff(expression, x), &Config::new())
        .unwrap();
    for value in [-2.0_f64, -0.5, 0.0, 0.75, 2.3] {
        let evaluated = result.term.eval(&[("x", value)]).unwrap();
        assert!((evaluated - (1.0 + 8.0 * value.powi(3))).abs() < 1e-10);
    }
}

#[test]
fn nonreal_residues_render_real_primitives_without_a_spurious_jump() {
    use rssn::api::IntegrationDecision;

    let session = Session::new();
    let config = Config::new();
    let x = session.sym("x");
    for input in ["1/(x^3-2)", "1/(x^4+x+1)", "exp(x)/(1+exp(x)^2)"] {
        let expression = session.parse(input).unwrap();
        let request = session.parse(&format!("integral({input}, x)")).unwrap();
        assert!(session.compute(request, &config).unwrap().reduced);
        let decision = session
            .analyze_elementary_integral(expression, x, &config)
            .unwrap();
        let IntegrationDecision::Solved { primitive, .. } = decision else {
            panic!("expected a real primitive for {input}, got {decision:?}");
        };
        let derivative = session.compute(diff(primitive, x), &config).unwrap().term;
        for point in [-0.75, -0.01, 0.0, 0.01, 0.75, 2.0] {
            let want = expression.eval(&[("x", point)]).unwrap();
            let got = derivative.eval(&[("x", point)]).unwrap();
            assert!(
                got.is_finite() && (got - want).abs() <= 1e-8 * (1.0 + want.abs()),
                "{input} at {point}: {got} vs {want}"
            );
        }
    }

    // G=(x²−1)+i*x crosses the negative real ray at a regular point.
    let input = session.parse("2*(x^2+1)/(x^4-x^2+1)").unwrap();
    let decision = session
        .analyze_elementary_integral(input, x, &config)
        .unwrap();
    let IntegrationDecision::Solved { primitive, .. } = decision else {
        panic!("expected a rectified argument, got {decision:?}");
    };
    let h = 1e-5;
    let left = primitive.eval(&[("x", -h)]).unwrap();
    let right = primitive.eval(&[("x", h)]).unwrap();
    assert!(((right - left) / (2.0 * h) - 2.0).abs() < 1e-8);

    // G=exp(x)-2+i*x has coefficients varying in the lower field.
    // Its current argument chart alone cannot justify a global real primitive.
    let request = session
        .parse("real_integral(2*(x*exp(x)-exp(x)+2)/((exp(x)-2)^2+x^2),x)")
        .unwrap();
    let answer = session.compute(request, &config).unwrap();
    if answer.reduced {
        let left = answer.term.eval(&[("x", -h)]).unwrap();
        let right = answer.term.eval(&[("x", h)]).unwrap();
        assert!(((right - left) / (2.0 * h) - 2.0).abs() < 1e-8);
    }

    let definite = session
        .parse("defint(2*(x*exp(x)-exp(x)+2)/((exp(x)-2)^2+x^2),x,-0.1,0.1)")
        .unwrap();
    let result = session
        .compute(definite, &Config::new().numeric(1e-11))
        .unwrap();
    let got = result.term.eval(&[]).unwrap();
    let angle = |point: f64| (point / (point.exp() - 2.0)).atan();
    let wanted = -2.0 * (angle(0.1) - angle(-0.1));
    assert!((got - wanted).abs() < 1e-8, "{got} vs {wanted}");
}

#[test]
fn independent_rational_towers_construct_and_certify() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationObstructionScope;

    let session = Session::new();
    check(
        &session,
        "exp(x^2)*(2*x*ln(x)*ln(x+1)+ln(x+1)/x+ln(x)/(x+1)) + exp(x)*(ln(x+1)^2+ln(x)+2*ln(x+1)/(x+1)+1/x)",
    );
    let x = session.sym("x");
    let config = Config::new();
    for input in ["ln(x+1)/x", "exp(x)/(ln(x)+x)", "1/(exp(x^2)+ln(x))"] {
        let expression = session.parse(input).unwrap();
        let decision = session
            .analyze_elementary_integral(expression, x, &config)
            .unwrap();
        let IntegrationDecision::ProvenObstruction { scope, certificate } = decision else {
            panic!("expected a qualified obstruction for {input}, got {decision:?}");
        };
        assert_eq!(scope, IntegrationObstructionScope::IndependentRationalTower);
        assert!(
            session
                .check_integration_obstruction(expression, x, &config, &certificate)
                .unwrap()
        );
    }
}

#[test]
fn a_kummer_coefficient_field_preserves_an_exponential_obstruction() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationObstructionScope;

    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    let input = session.parse("sqrt(x+2)*exp(x)/(ln(x)+x)").unwrap();
    let decision = session
        .analyze_elementary_integral(input, x, &config)
        .unwrap();
    let IntegrationDecision::ProvenObstruction { scope, certificate } = decision else {
        panic!("expected a Kummer exponential obstruction, got {decision:?}");
    };
    assert_eq!(scope, IntegrationObstructionScope::KummerExponentialMode);
    assert!(
        session
            .check_integration_obstruction(input, x, &config, &certificate)
            .unwrap()
    );
    let reducible = session.parse("sqrt((x+2)^2)*exp(x)/(ln(x)+x)").unwrap();
    assert!(
        !session
            .check_integration_obstruction(reducible, x, &config, &certificate)
            .unwrap()
    );
}

#[test]
fn nested_exponential_rates_use_certified_rational_multiplier_equations() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationObstructionScope;

    let session = Session::new();
    // d(exp(1/(x+exp(x)))/(x+exp(x))). The lower multiplier
    // is proper and has a normal double pole in the generator.
    check(
        &session,
        "-exp(1/(x+exp(x)))*(1+exp(x))*(1/(x+exp(x))^2+1/(x+exp(x))^3)",
    );
    let x = session.sym("x");
    let config = Config::new();
    for input in ["exp(1/(x+exp(x)))/(x+exp(x))", "exp(1/(x+ln(x)))/(x+ln(x))"] {
        let expression = session.parse(input).unwrap();
        let decision = session
            .analyze_elementary_integral(expression, x, &config)
            .unwrap();
        let IntegrationDecision::ProvenObstruction { scope, certificate } = decision else {
            panic!("expected a nested exponential obstruction for {input}, got {decision:?}");
        };
        assert_eq!(scope, IntegrationObstructionScope::IndependentRationalTower);
        assert!(
            session
                .check_integration_obstruction(expression, x, &config, &certificate)
                .unwrap()
        );
        let dependent = session.parse("1/(x+exp(ln(x)))").unwrap();
        assert!(
            !session
                .check_integration_obstruction(dependent, x, &config, &certificate)
                .unwrap()
        );
    }
}

#[test]
fn nested_exponentials_over_tangents_use_certified_special_places() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationObstructionScope;

    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    for input in ["x*tan(x)", "1/(x*(1+tan(x)^2))"] {
        let expression = session.parse(input).unwrap();
        let decision = session
            .analyze_elementary_integral(expression, x, &config)
            .unwrap();
        let IntegrationDecision::ProvenObstruction { certificate, .. } = decision else {
            panic!("expected an exact tangent obstruction for {input}, got {decision:?}");
        };
        assert!(
            session
                .check_integration_obstruction(expression, x, &config, &certificate)
                .unwrap()
        );
    }
    for (tangent, speed) in [
        ("tan(x)", "(2+tan(x)^2)"),
        ("tan(ln(x))", "(1+(1+tan(ln(x))^2)/x)"),
    ] {
        let q = format!("(x+{tangent})");
        let exp = format!("exp(1/{q})");
        // d(exp(1/q)/q). q' depends on the tangent as well as x.
        check(&session, &format!("-{exp}*{speed}*(1/{q}^2+1/{q}^3)"));
        let expression = session.parse(&format!("{exp}/{q}")).unwrap();
        let decision = session
            .analyze_elementary_integral(expression, x, &config)
            .unwrap();
        let IntegrationDecision::ProvenObstruction { scope, certificate } = decision else {
            panic!("expected a nested tangent obstruction for {tangent}, got {decision:?}");
        };
        assert_eq!(scope, IntegrationObstructionScope::IndependentRationalTower);
        assert!(
            session
                .check_integration_obstruction(expression, x, &config, &certificate)
                .unwrap()
        );
    }
}

#[test]
fn nested_primitives_use_limited_integration_over_the_lower_field() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationObstructionScope;

    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    for (generator, derivative) in [("exp(x)", "exp(x)"), ("tan(x)", "(1+tan(x)^2)")] {
        let q = format!("(x+{generator})");
        let u = format!("ln({q})");
        // The coefficient of u determines the constant of x in
        // d((x+1)*u²). Picking a primitive of 1 in isolation loses it.
        check(&session, &format!("{u}^2+2*(x+1)*(1+{derivative})*{u}/{q}"));
        let expression = session.parse(&format!("{u}/{q}")).unwrap();
        let decision = session
            .analyze_elementary_integral(expression, x, &config)
            .unwrap();
        let IntegrationDecision::ProvenObstruction { scope, certificate } = decision else {
            panic!("expected a limited-integration obstruction, got {decision:?}");
        };
        assert_eq!(scope, IntegrationObstructionScope::IndependentRationalTower);
        assert!(
            session
                .check_integration_obstruction(expression, x, &config, &certificate)
                .unwrap()
        );
    }
}

#[test]
fn rational_wave_phases_reduce_to_sine_and_cosine_integrals() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationMethod;

    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    for input in [
        "cos(1/x)/x",
        "cos(1/x)/(x*(x+1))-cos(1/x)/(x^2*(x+1))-sin(1/x)/(x+1)^2",
        "2*x*sin(x^2)/(x^2-1)-2*x*sin(x^2)/(x-1)-cos(x^2)/(x-1)^2",
    ] {
        check(&session, input);
        let expression = session.parse(input).unwrap();
        let decision = session.analyze_integral(expression, x, &config).unwrap();
        assert!(
            matches!(
                decision,
                IntegrationDecision::Solved {
                    kind: IntegrationMethod::SpecialFunctionIdentity,
                    ..
                }
            ),
            "{input}: {decision:?}"
        );
        let elementary = session
            .analyze_elementary_integral(expression, x, &config)
            .unwrap();
        assert!(matches!(
            elementary,
            IntegrationDecision::ProvenObstruction { .. }
        ));
    }
}

#[test]
fn algebraic_constants_use_the_same_certified_differential_connection() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationObstructionScope;

    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    for a in ["sqrt(2)", "root_of(0,-2,-1,0,1)"] {
        // d((x+a) e^(a*x²)/(x+1)); a is kept exact throughout
        // the connection matrix and remains an algebraic object.
        let positive = format!("exp({a}*x^2)*((1-{a})/(x+1)^2+2*{a}*x*(x+{a})/(x+1))");
        check(&session, &positive);
        let expression = session.parse(&format!("exp({a}*x^2)")).unwrap();
        let decision = session
            .analyze_elementary_integral(expression, x, &config)
            .unwrap();
        let IntegrationDecision::ProvenObstruction { scope, certificate } = decision else {
            panic!("expected an exact constant field obstruction for {a}, got {decision:?}");
        };
        assert_eq!(
            scope,
            IntegrationObstructionScope::AlgebraicExponentialLaurent
        );
        assert!(
            session
                .check_integration_obstruction(expression, x, &config, &certificate)
                .unwrap()
        );
    }
}

#[test]
fn explicit_algebraic_roots_integrate_on_regular_branches() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationMethod;
    use rssn::api::IntegrationObstructionScope;

    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    // y³+y=x. The ordered real root is simple for every real x.
    let y = "root_of(0,-x,1,0,1)";
    let dy = format!("1/(1+3*{y}^2)");
    check(&session, &format!("({y}+x*{dy})"));
    // This pure differential has a nonzero residue in the rational
    // coordinate y, so a connection solve for exactness cannot finish it.
    check(&session, &format!("1/{y}"));
    let mapped = "root_of(1,-x-1,0,x-1)";
    check(&session, &format!("1/({mapped}^2-1)^2"));
    check(
        &session,
        &format!("exp({y})*((1+(1+x+{y})*{dy})/(x+1)-(x+{y})/(x+1)^2)"),
    );
    for f in [
        format!("exp({y}^2)"),
        "exp(root_of(0,-x^3-x-1,0,1))".to_owned(),
    ] {
        let term = session.parse(&f).unwrap();
        let decision = session
            .analyze_elementary_integral(term, x, &config)
            .unwrap();
        let IntegrationDecision::ProvenObstruction { scope, certificate } = decision else {
            panic!(
                "expected an exact obstruction over the algebraic branch for {f}, got {decision:?}"
            );
        };
        assert_eq!(
            scope,
            IntegrationObstructionScope::AlgebraicExponentialLaurent
        );
        assert!(
            session
                .check_integration_obstruction(term, x, &config, &certificate)
                .unwrap()
        );
    }
    for input in [format!("exp({y}^2)"), format!("exp({y})/{y}")] {
        check(&session, &input);
        let expression = session.parse(&input).unwrap();
        let decision = session.analyze_integral(expression, x, &config).unwrap();
        assert!(
            matches!(
                decision,
                IntegrationDecision::Solved {
                    kind: IntegrationMethod::SpecialFunctionIdentity,
                    ..
                }
            ),
            "{input}: {decision:?}"
        );
    }
    let reducible = session.parse("exp(root_of(1,0,-x,0,1)^2)").unwrap();
    let decision = session
        .analyze_elementary_integral(reducible, x, &config)
        .unwrap();
    assert!(!matches!(
        decision,
        IntegrationDecision::ProvenObstruction { .. }
    ));
}

#[test]
fn logarithmic_arguments_are_verified_over_an_algebraic_curve() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationMethod;

    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    let y = "root_of(0,-x^2-1,0,0,1)";
    let logarithmic = format!("3*(1+2*x/(3*{y}^2))/(2*(x+{y}))");
    let inputs = [
        logarithmic.clone(),
        format!("{logarithmic}+2*x/(3*{y}^2*(x+1))-{y}/(x+1)^2+3*x^2"),
    ];
    for input in inputs {
        check(&session, &input);
        let term = session.parse(&input).unwrap();
        let decision = session
            .analyze_elementary_integral(term, x, &config)
            .unwrap();
        assert!(
            matches!(
                decision,
                IntegrationDecision::Solved {
                    kind: IntegrationMethod::DifferentialTower,
                    ..
                }
            ),
            "{decision:?}"
        );
    }
}

#[test]
fn norm_one_logarithms_use_residues_in_the_algebraic_fiber() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationMethod;

    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    let input = "1/(x*root_of(1,x^3-1,0,1))";
    check(&session, input);
    let term = session.parse(input).unwrap();
    let decision = session
        .analyze_elementary_integral(term, x, &config)
        .unwrap();
    assert!(
        matches!(
            decision,
            IntegrationDecision::Solved {
                kind: IntegrationMethod::DifferentialTower,
                ..
            }
        ),
        "{decision:?}"
    );
}

#[test]
fn lazy_hermite_reduction_handles_a_singular_algebraic_model() {
    use rssn::api::IntegrationDecision;

    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    let y = "root_of(0,-x^3*(x+1),0,0,1)";
    let expanded = "root_of(0,-x^4-x^3,0,0,1)";
    let dy = format!("((4*x^3+3*x^2)/(3*{expanded}^2))");
    let input = format!("2*{y}*{dy}/x^3-3*{y}^2/x^4+(1+{dy}/x-{y}/x^2)/(x+{y}/x)");
    check(&session, &input);
    let term = session.parse(&input).unwrap();
    let decision = session
        .analyze_elementary_integral(term, x, &config)
        .unwrap();
    assert!(
        matches!(decision, IntegrationDecision::Solved { .. }),
        "{decision:?}"
    );
}

#[test]
fn explicit_algebraic_partial_reduction_replays_both_terms() {
    use rssn::api::IntegrationDecision;

    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    let y = "root_of(1,-x^3-x-1,0,1)";
    // Five independent square classes are outside the current automatic
    // common-field construction, while the D(y/(x+1)) part is exact.
    let input = format!(
        "(3*x^2+1)/(2*{y}*(x+1))-{y}/(x+1)^2+1/((x-1)*{y})+1/((x-2)*{y})+1/((x-3)*{y})+1/((x-4)*{y})+1/((x-5)*{y})"
    );
    let expression = session.parse(&input).unwrap();
    let decision = session
        .analyze_elementary_integral(expression, x, &config)
        .unwrap();
    let IntegrationDecision::Partial { primitive, residual } = decision else {
        panic!("expected an exact partial reduction, got {decision:?}");
    };
    let derivative = session.compute(diff(primitive, x), &config).unwrap().term;
    for point in [0.37, 0.91, 1.63] {
        let at = &[("x", point)];
        let actual = derivative.eval(at).unwrap() + residual.eval(at).unwrap();
        let expected = session.parse(&input).unwrap().eval(at).unwrap();
        assert!((actual - expected).abs() < 1e-10);
    }
}

#[test]
fn power_traces_certify_a_nonzero_holomorphic_differential() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationObstructionScope;

    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    let y = "root_of(1,-x^3-x-1,0,1)";
    let inputs = [
        format!("1/{y}"),
        format!("(3*x^2+1)/(2*{y}*(x+1))-{y}/(x+1)^2+1/{y}"),
    ];
    let mut last = None;
    for input in inputs {
        let input = session.parse(&input).unwrap();
        let decision = session
            .analyze_elementary_integral(input, x, &config)
            .unwrap();
        let IntegrationDecision::ProvenObstruction { scope, certificate } = decision else {
            panic!("expected a holomorphic obstruction, got {decision:?}");
        };
        assert_eq!(scope, IntegrationObstructionScope::AlgebraicDifferential);
        assert!(
            session
                .check_integration_obstruction(input, x, &config, &certificate)
                .unwrap()
        );
        last = Some(certificate);
    }
    let certificate = last.unwrap();
    let exact = session.parse(&format!("(3*x^2+1)/(2*{y})")).unwrap();
    assert!(
        !session
            .check_integration_obstruction(exact, x, &config, &certificate)
            .unwrap()
    );
}

#[test]
fn explicit_quadratics_reuse_the_elliptic_divisor_obstruction() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationObstructionScope;

    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    let y = "root_of(1,(x^2-x^3+2)/4,x,1)";
    let input = session.parse(&format!("5/((x-3)*(2*{y}+x))")).unwrap();
    let decision = session
        .analyze_elementary_integral(input, x, &config)
        .unwrap();
    let IntegrationDecision::ProvenObstruction { scope, certificate } = decision else {
        panic!("expected an elliptic divisor obstruction, got {decision:?}");
    };
    assert_eq!(scope, IntegrationObstructionScope::AlgebraicDifferential);
    assert!(
        session
            .check_integration_obstruction(input, x, &config, &certificate)
            .unwrap()
    );
}

#[test]
fn algebraic_fields_preserve_constants_in_the_upper_primitive() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationObstructionScope;

    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    let y = "root_of(1,-x^3-x-1,0,1)";
    let q = format!("(x+{y})");
    let u = format!("ln({q})");
    let dq = format!("(1+(3*x^2+1)/(2*{y}))");
    // d((x+y+1) ln(x+y)^2).
    check(&session, &format!("{dq}*{u}^2+2*({q}+1)*{dq}*{u}/{q}"));
    let input = session.parse(&format!("{u}/{y}")).unwrap();
    let result = session
        .analyze_elementary_integral(input, x, &config)
        .unwrap();
    let IntegrationDecision::ProvenObstruction { scope, certificate } = result else {
        panic!("expected an exact limited-integration obstruction, got {result:?}");
    };
    assert_eq!(
        scope,
        IntegrationObstructionScope::AlgebraicPrimitivePolynomial
    );
    assert!(
        session
            .check_integration_obstruction(input, x, &config, &certificate)
            .unwrap()
    );
}

#[test]
fn algebraic_phases_use_coupled_risch_equations_over_the_curve() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationObstructionScope;

    let session = Session::new();
    // d((x+y)exp(y)) and d(y exp(xy)) on y²=x³+x+1.
    let y = "sqrt(x^3+x+1)";
    let dy = format!("((3*x^2+1)/(2*{y}))");
    let positive = format!("exp({y})*(1+(1+x+{y})*{dy}) + exp(x*{y})*({dy}+{y}*({y}+x*{dy}))");
    check(&session, &positive);

    let x = session.sym("x");
    let config = Config::new();
    let input = session.parse(&format!("exp({y})")).unwrap();
    let decision = session
        .analyze_elementary_integral(input, x, &config)
        .unwrap();
    let IntegrationDecision::ProvenObstruction { scope, certificate } = decision else {
        panic!("expected a coupled algebraic obstruction, got {decision:?}");
    };
    assert_eq!(
        scope,
        IntegrationObstructionScope::AlgebraicExponentialLaurent
    );
    assert!(
        session
            .check_integration_obstruction(input, x, &config, &certificate)
            .unwrap()
    );
    let positive = session.parse(&positive).unwrap();
    assert!(
        !session
            .check_integration_obstruction(positive, x, &config, &certificate)
            .unwrap()
    );
    let reducible = session.parse("exp(sqrt((x^2+2)^2))").unwrap();
    assert!(
        !session
            .check_integration_obstruction(reducible, x, &config, &certificate)
            .unwrap()
    );
}

#[test]
fn integration_decisions_export_handles_and_replay_obstructions() {
    use rssn::api::IntegrationDecision;

    let session = Session::new();
    let config = Config::new();
    let x = session.parse("x").expect("valid variable");
    let mixed = session
        .parse("x * exp(atan(x)) / (1 + x^2)^(3/2)")
        .expect("mixed integrand");
    let solved = session
        .analyze_integral(mixed, x, &config)
        .expect("closed request");
    let IntegrationDecision::Solved { primitive, .. } = solved else {
        panic!("expected a verified mixed primitive, got {solved:?}");
    };
    assert_ne!(primitive.op_name().as_ref(), "integral");

    let gaussian = session.parse("exp(x^2)").expect("exponential integrand");
    let negative = session
        .analyze_elementary_integral(gaussian, x, &config)
        .expect("elementary request");
    let IntegrationDecision::ProvenObstruction { certificate, .. } = negative else {
        panic!("expected an elementary obstruction, got {negative:?}");
    };
    assert!(
        session
            .check_integration_obstruction(gaussian, x, &config, &certificate)
            .expect("replay")
    );
    assert!(
        !session
            .check_integration_obstruction(x, x, &config, &certificate)
            .expect("different statement")
    );
}

#[test]
fn normal_places_over_an_algebraic_primitive_are_reduced_and_classified() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationObstructionScope;

    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    let y = "root_of(1,-x^3-x-1,0,1)";
    let dy = format!("((3*x^2+1)/(2*{y}))");
    let q = format!("(x+{y})");
    let u = format!("ln({q})");
    let du = format!("((1+{dy})/{q})");
    let v = format!("(x+{u})");
    let dv = format!("(1+{du})");
    // A genuine normal pole of order three and a second simple pole.
    check(
        &session,
        &format!("{dy}/{v}^2-2*{y}*{dv}/{v}^3+{dv}/({v}+2)"),
    );

    let obstructed = session.parse(&format!("1/({u}+{y})")).unwrap();
    let decision = session
        .analyze_elementary_integral(obstructed, x, &config)
        .unwrap();
    let IntegrationDecision::ProvenObstruction { scope, certificate } = decision else {
        panic!("expected a nonconstant normal residue, got {decision:?}");
    };
    assert_eq!(
        scope,
        IntegrationObstructionScope::AlgebraicPrimitiveNormalResidue
    );
    assert!(
        session
            .check_integration_obstruction(obstructed, x, &config, &certificate)
            .unwrap()
    );

    for sign in ["+", "-"] {
        // The quadratic constant residues are real in one case and
        // conjugate imaginary in the other. The latter uses an
        // arctangent whose argument can cross zero continuously.
        let source = format!("{dv}/(({v}-1)^2{sign}2)");
        let algebraic_constant = session.parse(&source).unwrap();
        let decision = session
            .analyze_elementary_integral(algebraic_constant, x, &config)
            .unwrap();
        assert!(
            matches!(decision, IntegrationDecision::Solved { .. }),
            "{source}: {decision:?}"
        );
        check(&session, &source);
    }
}

#[test]
fn upper_primitive_retains_constants_from_a_number_field() {
    use rssn::api::IntegrationDecision;

    let session = Session::new();
    let x = session.sym("x");
    let source = "ln(x)^2+2*(x+sqrt(2))*ln(x)/x";
    let input = session.parse(source).unwrap();
    let decision = session
        .analyze_elementary_integral(input, x, &Config::new())
        .unwrap();
    assert!(
        matches!(decision, IntegrationDecision::Solved { .. }),
        "{decision:?}"
    );
    check(&session, source);
}

#[test]
fn hyperelliptic_residue_divisors_use_good_reduction_and_exact_principality() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationObstructionScope;

    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    // Rational and nonlinear closed fibers, the points over infinity, and
    // a principal logarithmic divisor with a nonzero holomorphic remainder.
    for source in [
        "1/(x*sqrt(1+x+x^5))",
        "2*x/((x^2+1)*sqrt(1+(x^2+1)*(x^3-4*x-2)))",
        "x^2/sqrt(2-2*x-4*x^5+x^6)",
        "(5*x^4+1)/((1+x+x^5)*sqrt(2+x+x^5))+1/sqrt(2+x+x^5)",
    ] {
        let input = session.parse(source).unwrap();
        let decision = session
            .analyze_elementary_integral(input, x, &config)
            .unwrap();
        let IntegrationDecision::ProvenObstruction { scope, certificate } = decision else {
            panic!("{source}: expected an algebraic obstruction, got {decision:?}");
        };
        assert_eq!(scope, IntegrationObstructionScope::AlgebraicDifferential);
        assert!(
            session
                .check_integration_obstruction(input, x, &config, &certificate)
                .unwrap()
        );
    }
}

#[test]
fn hyperelliptic_divisors_include_ramification_and_infinity() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationObstructionScope;

    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    // d log(x*(y-1)/(y+1)) on y²=x^5+x. The x term has a residue
    // at a finite ramification point and at the single point at infinity.
    let source = "1/x+(5*x^4+1)/((x^5+x-1)*sqrt(x^5+x))";
    let input = session.parse(source).unwrap();
    let decision = session
        .analyze_elementary_integral(input, x, &config)
        .unwrap();
    assert!(
        matches!(decision, IntegrationDecision::Solved { .. }),
        "{decision:?}"
    );
    check(&session, source);

    let input = session.parse("(1+1/sqrt(1+x+x^5))/x").unwrap();
    let decision = session
        .analyze_elementary_integral(input, x, &config)
        .unwrap();
    let IntegrationDecision::ProvenObstruction { scope, certificate } = decision else {
        panic!(
            "expected an obstruction with nonzero residue at ramified infinity, got {decision:?}"
        );
    };
    assert_eq!(scope, IntegrationObstructionScope::AlgebraicDifferential);
    assert!(
        session
            .check_integration_obstruction(input, x, &config, &certificate)
            .unwrap()
    );
}

#[test]
fn residue_free_second_kind_is_proved_non_elementary_after_partial_reduction() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationObstructionScope;
    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    let y = "root_of(1,-x^3-x-1,0,1)";
    let input = session
        .parse(&format!("(3*x^2+1)/(2*{y}*(x+1))-{y}/(x+1)^2+x/{y}"))
        .unwrap();
    let result = session
        .analyze_elementary_integral(input, x, &config)
        .unwrap();
    let IntegrationDecision::ProvenObstruction { scope, certificate } = result else {
        panic!("expected an exact second-kind obstruction, got {result:?}");
    };
    assert_eq!(scope, IntegrationObstructionScope::AlgebraicDifferential);
    assert!(
        session
            .check_integration_obstruction(input, x, &config, &certificate)
            .unwrap()
    );
}

#[test]
fn real_quadratic_constant_fields_supply_independent_residue_directions() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationObstructionScope;
    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    // Includes both rational and quadratic residue directions, plus
    // d(x*y) with a higher pole at infinity.
    let source = "1/x+1/(x*sqrt(2+x^3))+sqrt(2+x^3)+3*x^3/(2*sqrt(2+x^3))";
    let input = session.parse(source).unwrap();
    let result = session
        .analyze_elementary_integral(input, x, &config)
        .unwrap();
    assert!(
        matches!(result, IntegrationDecision::Solved { .. }),
        "{result:?}"
    );
    check(&session, source);
    for source in ["(1+1/x)/sqrt(2+x^3)", "1/(x*sqrt(2+x+x^5))"] {
        let input = session.parse(source).unwrap();
        let decision = session
            .analyze_elementary_integral(input, x, &config)
            .unwrap();
        let IntegrationDecision::ProvenObstruction { scope, certificate } = decision else {
            panic!("{source}: expected an exact obstruction, got {decision:?}");
        };
        assert_eq!(scope, IntegrationObstructionScope::AlgebraicDifferential);
        assert!(
            session
                .check_integration_obstruction(input, x, &config, &certificate)
                .unwrap()
        );
    }
}

#[test]
fn cubic_kummer_residue_divisors_have_a_tame_good_reduction_obstruction() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationObstructionScope;
    let session = Session::new();
    let y = "((x^2+x+1)^(1/3))";
    // d(x*y + log((y-1)/(y+1))). The exact part has a higher pole
    // at infinity in a nontrivial inertia eigenspace.
    let primitive = format!("{y}+x*(2*x+1)/(3*{y}^2)+2*(2*x+1)/(3*{y}^2*({y}^2-1))");
    check(&session, &primitive);
    let x = session.sym("x");
    let config = Config::new();
    let input = session
        .parse("((x^2+x+1)^(1/3)+(x^2+x+1)^(2/3))/(x*(x+1))")
        .unwrap();
    let decision = session
        .analyze_elementary_integral(input, x, &config)
        .unwrap();
    let IntegrationDecision::ProvenObstruction { scope, certificate } = decision else {
        panic!("expected an exact obstruction in a cubic cover, got {decision:?}");
    };
    assert_eq!(scope, IntegrationObstructionScope::AlgebraicDifferential);
    assert!(
        session
            .check_integration_obstruction(input, x, &config, &certificate)
            .unwrap()
    );
}

#[test]
fn exponential_modes_over_an_algebraic_primitive_use_complete_polynomial_connections() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationObstructionScope;
    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    let y = "sqrt(1+x+x^3)";
    let dy = format!("((1+3*x^2)/(2*{y}))");
    let u = format!("ln(x+{y})");
    let du = format!("((1+{dy})/(x+{y}))");
    let t = format!("exp({u}^2)");
    let v = format!("({u}+x)");
    let dv = format!("({du}+1)");
    // d(t*y/v^2), where v=0 is a normal place of the primitive.
    let source = format!("{t}*({dy}/{v}^2-2*{y}*{dv}/{v}^3+2*{u}*{du}*{y}/{v}^2)");
    check(&session, &source);
    for source in [t.clone(), format!("{t}/{v}")] {
        let input = session.parse(&source).unwrap();
        let decision = session
            .analyze_elementary_integral(input, x, &config)
            .unwrap();
        let IntegrationDecision::ProvenObstruction { scope, certificate } = decision else {
            panic!("{source}: expected an exact outer-mode obstruction, got {decision:?}");
        };
        assert_eq!(
            scope,
            IntegrationObstructionScope::AlgebraicExponentialLaurent
        );
        assert!(
            session
                .check_integration_obstruction(input, x, &config, &certificate)
                .unwrap()
        );
    }
}

#[test]
fn explicit_smooth_plane_curves_replay_the_stored_principal_divisor_obstruction() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationObstructionScope;
    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    let y = "root_of(1,3*x,-(1+x^2),0,1)";
    let input = session.parse(&format!("{y}/x")).unwrap();
    let result = session
        .analyze_elementary_integral(input, x, &config)
        .unwrap();
    let IntegrationDecision::ProvenObstruction { scope, certificate } = result else {
        panic!(
            "expected an exact principal-divisor obstruction on the smooth cubic, got {result:?}"
        );
    };
    assert_eq!(scope, IntegrationObstructionScope::AlgebraicDifferential);
    assert!(
        session
            .check_integration_obstruction(input, x, &config, &certificate)
            .unwrap()
    );
    let other = session.parse(&format!("{y}+1")).unwrap();
    assert!(
        !session
            .check_integration_obstruction(other, x, &config, &certificate)
            .unwrap()
    );
}

#[test]
fn explicit_curve_obstructions_replay_exact_high_pole_conflicts() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationObstructionScope;
    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    let y = "root_of(1,3*x,-(1+x^2),0,1)";
    let input = session.parse(&format!("x^2/(3*{y}^2-x^2-1)")).unwrap();
    let result = session
        .analyze_elementary_integral(input, x, &config)
        .unwrap();
    let IntegrationDecision::ProvenObstruction { scope, certificate } = result else {
        panic!("expected a checked high-pole conflict, got {result:?}");
    };
    assert_eq!(scope, IntegrationObstructionScope::AlgebraicDifferential);
    assert!(
        session
            .check_integration_obstruction(input, x, &config, &certificate)
            .unwrap()
    );
    let other = session.parse(&format!("{y}/x")).unwrap();
    assert!(
        !session
            .check_integration_obstruction(other, x, &config, &certificate)
            .unwrap()
    );
}

#[test]
fn rational_phases_over_algebraic_primitives_solve_normalized_coupled_equations() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationObstructionScope;
    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    let y = "sqrt(1+x+x^3)";
    let dy = format!("((1+3*x^2)/(2*{y}))");
    let u = format!("ln(x+{y})");
    let du = format!("((1+{dy})/(x+{y}))");
    let v = format!("({u}+x)");
    let dv = format!("({du}+1)");
    let t = format!("exp(1/{v})");
    // d(t*y/v) forces a pole of the unknown at a pole of the phase.
    let source = format!("{t}*({dy}/{v}-{y}*{dv}/{v}^2-{y}*{dv}/{v}^3)");
    check(&session, &source);
    let joined = format!("exp({u}^2+1/{v})");
    let source = format!("{joined}*({dy}/{v}-{y}*{dv}/{v}^2-{y}*{dv}/{v}^3+2*{u}*{du}*{y}/{v})");
    check(&session, &source);
    for source in [t.clone(), format!("{t}/{v}")] {
        let input = session.parse(&source).unwrap();
        let decision = session
            .analyze_elementary_integral(input, x, &config)
            .unwrap();
        let IntegrationDecision::ProvenObstruction { scope, certificate } = decision else {
            panic!("{source}: expected an exact rational-phase obstruction, got {decision:?}");
        };
        assert_eq!(
            scope,
            IntegrationObstructionScope::AlgebraicExponentialLaurent
        );
        assert!(
            session
                .check_integration_obstruction(input, x, &config, &certificate)
                .unwrap()
        );
    }
}

#[test]
fn explicit_plane_curves_lift_multiple_independent_algebraic_residues() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationObstructionScope;
    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    let y = "root_of(0,x,-(x^2+2),0,1)";
    let dy = format!("((2*x*{y}-1)/(3*{y}^2-x^2-2))");
    let source = format!("{dy}*(4/({y}^2-2)+6/({y}^2-3))");
    check(&session, &source);
    let input = session.parse(&source).unwrap();
    let decision = session
        .analyze_elementary_integral(input, x, &config)
        .unwrap();
    assert!(
        matches!(decision, IntegrationDecision::Solved { .. }),
        "{decision:?}"
    );

    let obstructed = session.parse(&format!("{y}/x")).unwrap();
    let result = session
        .analyze_elementary_integral(obstructed, x, &config)
        .unwrap();
    let IntegrationDecision::ProvenObstruction { scope, certificate } = result else {
        panic!("expected proof after extending the constant field, got {result:?}");
    };
    assert_eq!(scope, IntegrationObstructionScope::AlgebraicDifferential);
    assert!(
        session
            .check_integration_obstruction(obstructed, x, &config, &certificate)
            .unwrap()
    );
    assert!(
        !session
            .check_integration_obstruction(input, x, &config, &certificate)
            .unwrap()
    );
}

#[test]
fn rational_exponential_combines_ei_and_two_kummer_pullbacks() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationMethod;
    let session = Session::new();
    let phase = "(x^2+2+1/x^2)";
    let slope = "(2*x-2/x^3)";
    // The two power coordinates are x+1/x and x-1/x. A rational
    // exact part and the Ei fiber intersect neither Laurent subfield.
    let input = format!("exp({phase})*({slope}/(x+3)-1/(x+3)^2+3+1/x^2+3*{slope}/({phase}-25/4))");
    check(&session, &input);
    let x = session.sym("x");
    let source = session.parse(&input).unwrap();
    let answer = session.analyze_integral(source, x, &Config::new()).unwrap();
    assert!(
        matches!(
            answer,
            IntegrationDecision::Solved {
                kind: IntegrationMethod::SpecialFunctionIdentity,
                ..
            }
        ),
        "{answer:?}"
    );
    assert!(matches!(
        session
            .analyze_elementary_integral(source, x, &Config::new())
            .unwrap(),
        IntegrationDecision::ProvenObstruction { .. }
    ));
}

#[test]
fn independent_explicit_branches_share_one_differential_field() {
    use rssn::api::IntegrationDecision;
    let session = Session::new();
    let a = "root_of(1,-(x^3+x+1),0,1)";
    let b = "root_of(0,-(x^2+2),0,1)";
    let da = format!("((3*x^2+1)/(2*{a}))");
    let db = format!("(x/{b})");
    let den = format!("({a}+2*{b}+x)");
    let input = format!("-({da}+2*{db}+1)/{den}^2");
    check(&session, &input);
    let request = session.parse(&input).unwrap();
    let x = session.sym("x");
    let config = Config::new();
    let answer = session
        .analyze_elementary_integral(request, x, &config)
        .unwrap();
    let IntegrationDecision::Solved { primitive, .. } = answer else {
        panic!("expected a primitive over the joint field, got {answer:?}");
    };
    // At x=1 the selected roots sum to zero. The opposite pair of
    // conjugates has the same primitive coordinate there, while the
    // source branches and the integrand are both regular.
    let at = &[("x", 1.0)];
    let value = primitive.eval(at).unwrap();
    let actual = session
        .compute(diff(primitive, x), &config)
        .unwrap()
        .term
        .eval(at)
        .unwrap();
    let expected = request.eval(at).unwrap();
    assert!(value.is_finite() && (actual - expected).abs() <= 1e-8);
    let input = format!("exp({a}+{b})*(({da}+{db})/{den}-({da}+2*{db}+1)/{den}^2)");
    check(&session, &input);
}

#[test]
fn successive_roots_normalize_a_nonintegral_generator_without_changing_branches() {
    let session = Session::new();
    let a = "root_of(0,-(x^2+x+1)/(x+2),0,1)";
    let b = format!("root_of(1,-({a}+x+3),0,1)");
    let da = format!("((x^2+4*x+1)/(2*{a}*(x+2)^2))");
    let db = format!("(({da}+1)/(2*{b}))");
    let input = format!("{db}/(x+{a})-{b}*(1+{da})/(x+{a})^2");
    check(&session, &input);
}

#[test]
fn a_composite_field_supports_upper_primitive_and_exponential_connections() {
    let session = Session::new();
    let a = "root_of(1,-(x^3+x+1),0,1)";
    let b = "root_of(0,-(x^2+2),0,1)";
    let value = format!("({a}+2*{b})");
    let slope = format!("((3*x^2+1)/(2*{a})+2*x/{b})");
    let density = format!("x*ln(x)^2*{slope}+(ln(x)^2+2*ln(x))*{value}");
    check(&session, &density);
    let density = format!("x^x*(ln(x)*{slope}+(1/x+ln(x)+ln(x)^2)*{value})");
    check(&session, &density);
}

#[test]
fn a_nonnormal_cubic_residue_field_is_completed_before_logarithmic_integration() {
    use rssn::api::IntegrationDecision;
    let session = Session::new();
    let y = "root_of(0,1-x^2,-4,0,1)";
    // The residues lie in distinct embeddings of the cubic field
    // T^3-4*T+1 at x=0. Its degree-six splitting field is needed to
    // construct the independent divisor logands over one field.
    let source = format!("2/(x*(3*{y}^2-4))");
    check(&session, &source);
    let input = session.parse(&source).unwrap();
    let decision = session
        .analyze_elementary_integral(input, session.sym("x"), &Config::new())
        .unwrap();
    assert!(
        matches!(decision, IntegrationDecision::Solved { .. }),
        "{decision:?}"
    );
}

#[test]
fn mixed_tower_normal_places_share_positive_and_negative_public_paths() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationObstructionScope;

    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    let chart = "sqrt(1+exp(x^2))+ln(1+exp(x^2))";
    let derivative = "x*exp(x^2)/sqrt(1+exp(x^2))+2*x*exp(x^2)/(1+exp(x^2))";
    let exact_source = format!("-({derivative})/({chart})^2");
    check(&session, &exact_source);
    let exact = session.parse(&exact_source).unwrap();
    assert!(matches!(
        session
            .analyze_elementary_integral(exact, x, &config)
            .unwrap(),
        IntegrationDecision::Solved { .. }
    ));
    let source = session
        .parse(&format!("x*({derivative})/({chart})"))
        .unwrap();
    let decision = session
        .analyze_elementary_integral(source, x, &config)
        .unwrap();
    let IntegrationDecision::ProvenObstruction { scope, certificate } = decision else {
        panic!("expected a qualified varying-residue obstruction, got {decision:?}");
    };
    assert_eq!(scope, IntegrationObstructionScope::RecursiveNormalResidue);
    assert!(
        session
            .check_integration_obstruction(source, x, &config, &certificate)
            .unwrap()
    );
    assert!(
        !session
            .check_integration_obstruction(exact, x, &config, &certificate)
            .unwrap()
    );
}

#[test]
fn mixed_tower_normal_residue_logs_extend_the_effective_constants() {
    let session = Session::new();
    check(&session, "(1/x+1/(2*sqrt(x+2)))/((ln(x)+sqrt(x+2))^2-3)");
}

#[test]
fn mixed_tower_residual_can_use_a_registered_special_primitive() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationMethod;

    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    let src = "-(x*exp(x^2)/sqrt(1+exp(x^2))+2*x*exp(x^2)/(1+exp(x^2)))/(sqrt(1+exp(x^2))+ln(1+exp(x^2)))^2+exp(x)/x";
    check(&session, src);
    let input = session.parse(src).unwrap();
    let elementary = session
        .analyze_elementary_integral(input, x, &config)
        .unwrap();
    assert!(matches!(elementary, IntegrationDecision::Partial { .. }));
    let special = session.analyze_integral(input, x, &config).unwrap();
    assert!(matches!(
        special,
        IntegrationDecision::Solved {
            kind: IntegrationMethod::SpecialFunctionIdentity,
            ..
        }
    ));
}

#[test]
fn mixed_tower_residue_splitting_preserves_an_existing_real_constant_embedding() {
    let session = Session::new();
    check(
        &session,
        "(1/x+1/(2*sqrt(x+2)))/((ln(x)+sqrt(x+2))^2-sqrt(2))",
    );
}

#[test]
fn relative_algebraic_covers_replay_finite_normal_residue_obstructions() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationObstructionScope;

    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    let examples = [
        "root_of(0,-((ln(x)+1)^2*(ln(x)+2)),0,0,0,1)^2/(ln(x)+1)^2",
        "root_of(0,ln(x)+1,ln(x)+1,0,1)/ln(x)",
    ];
    for input in examples {
        let source = session.parse(input).unwrap();
        let different = session.parse(&format!("({input})/x")).unwrap();
        let decision = session
            .analyze_elementary_integral(source, x, &config)
            .unwrap();
        let IntegrationDecision::ProvenObstruction { scope, certificate } = decision else {
            panic!("expected a qualified finite residue obstruction for {input}, got {decision:?}");
        };
        assert_eq!(scope, IntegrationObstructionScope::RecursiveNormalResidue);
        assert!(
            session
                .check_integration_obstruction(source, x, &config, &certificate)
                .unwrap()
        );
        assert!(
            !session
                .check_integration_obstruction(different, x, &config, &certificate)
                .unwrap()
        );
    }
}

#[test]
fn a_relative_kummer_principal_function_reaches_the_normal_entry() {
    let session = Session::new();
    let y = "sqrt(ln(x)^3+x*ln(x)+1)";
    check(&session, &format!("(3*ln(x)^2/x+ln(x)+1)/(2*{y}*({y}-1))"));
}

#[test]
fn relative_kummer_principal_divisor_witnesses_replay_on_varying_curves() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationObstructionScope;

    let session = Session::new();
    let x = session.sym("x");
    let config = Config::new();
    let cubic = "(exp(x^2)*(exp(x^2)+x)/(x+1))^(1/3)";
    let inputs = [
        "5/(x*(ln(x)-3)*sqrt(ln(x)^3+x*(ln(x)-3)-2))".to_owned(),
        format!("2*x*exp(x^2)*(1+{cubic}+({cubic})^2)/(3*(exp(x^2)-1))"),
    ];
    for input in inputs {
        let source = session.parse(&input).unwrap();
        let different = session.parse(&format!("({input})+1")).unwrap();
        let decision = session
            .analyze_elementary_integral(source, x, &config)
            .unwrap();
        let IntegrationDecision::ProvenObstruction { scope, certificate } = decision else {
            panic!(
                "expected a relative principal-divisor obstruction for {input}, got {decision:?}"
            );
        };
        assert_eq!(scope, IntegrationObstructionScope::RelativePrincipalDivisor);
        assert!(
            session
                .check_integration_obstruction(source, x, &config, &certificate)
                .unwrap()
        );
        assert!(
            !session
                .check_integration_obstruction(different, x, &config, &certificate)
                .unwrap()
        );
    }
}

#[test]
fn a_relative_kummer_model_keeps_two_independent_constant_residue_directions() {
    let session = Session::new();
    let y = "sqrt(ln(x)^3+x*ln(x)+1)";
    let rate = format!("(3*ln(x)^2/x+ln(x)+1)/(2*{y})");
    check(
        &session,
        &format!("({rate})/({y}-1)+sqrt(2)*({rate})/({y}-2)"),
    );
}

#[test]
fn relative_kummer_evidence_binds_a_direction_in_a_new_constant_field() {
    use rssn::api::IntegrationDecision;
    use rssn::api::IntegrationObstructionScope;

    let session = Session::new();
    let config = Config::new();
    let x = session.sym("x");
    let expression = "1/(x*(ln(x)-3)*sqrt(ln(x)^3+x*(ln(x)-3)-25))";
    let input = session.parse(expression).unwrap();
    let other = session.parse(&format!("{expression}+1")).unwrap();
    let decision = session
        .analyze_elementary_integral(input, x, &config)
        .unwrap();
    let IntegrationDecision::ProvenObstruction { scope, certificate } = decision else {
        panic!("expected a relative obstruction after extending the constants, got {decision:?}");
    };
    assert_eq!(scope, IntegrationObstructionScope::RelativePrincipalDivisor);
    assert!(
        session
            .check_integration_obstruction(input, x, &config, &certificate)
            .unwrap()
    );
    assert!(
        !session
            .check_integration_obstruction(other, x, &config, &certificate)
            .unwrap()
    );
}
