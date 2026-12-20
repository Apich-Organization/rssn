use super::*;
use crate::graph::Arity;
use crate::graph::Engine;
use crate::graph::Env;
use crate::graph::OpDescriptor;
use crate::rules::calculus::IntegrationDecision;
use crate::rules::calculus::IntegrationMethod;
use crate::rules::calculus::analyze_integral;
use crate::rules::calculus::diff::Differentiate;
use crate::rules::calculus::integrate::antiderivative;
use crate::rules::special::special;

fn with_graph(test: impl FnOnce(&mut Cx<'_>, Functions, NodeId)) {
    let mut graph = Graph::new();
    let engine = Engine::install(&mut graph, &[special()]).unwrap();
    let x = graph.parse("x").unwrap();
    let op = graph.ops().lookup("integral").unwrap();
    let f = *graph.ops().attr::<Functions>(op).unwrap();
    let env = Env::symbolic();
    let mut cx = Cx {
        graph: &mut graph,
        engine: &engine,
        env: &env,
    };
    test(&mut cx, f, x);
}

/// Check the emitted graph via the independent operator partials.
fn check(cases: &[&str]) {
    with_graph(|cx, f, x| {
        let symbol = cx.graph.symbol_of(x).unwrap();
        for &src in cases {
            let input = cx.graph.parse(src).unwrap();
            let answer = integrate(cx, f, input, x)
                .unwrap_or_else(|| panic!("no verified primitive for {src}"));
            let derivative = Differentiate { diff: f.diff }.derive(cx.graph, answer, symbol, x);
            for point in [0.7, 1.15, 1.6] {
                let mut values = Env::numeric(0.0);
                values.bind(symbol, point);
                let want = cx.graph.eval(input, &values).unwrap();
                let got = cx.graph.eval(derivative, &values).unwrap();
                assert!(
                    (got - want).abs() <= 1e-6 * (1.0 + want.abs()),
                    "{src} at {point}: expected {want}, got {got}"
                );
            }
        }
    });
}

#[test]
fn preinstalled_names_do_not_certify_an_ode_or_its_companions() {
    for (name, arity, src) in [
        ("airyai", 1, "airyai(x)^2"),
        ("airyaiprime", 1, "airyai(x)^2"),
        ("besselj", 2, "x*besselj(2,x)^2"),
        ("pi", 0, "erf(x)"),
        ("cos", 1, "si(x)"),
        ("exp", 1, "gamma_inc(3/2,x)"),
    ] {
        let mut graph = Graph::new();
        graph
            .ops_mut()
            .register(OpDescriptor::new(name, Arity::Fixed(arity)).eval(|_| 73.0))
            .unwrap();
        let engine = Engine::install(&mut graph, &[special()]).unwrap();
        assert!(builtin(&graph, name).is_none());
        let x = graph.parse("x").unwrap();
        let input = graph.parse(src).unwrap();
        let op = graph.ops().lookup("integral").unwrap();
        let f = *graph.ops().attr::<Functions>(op).unwrap();
        let env = Env::symbolic();
        let mut cx = Cx {
            graph: &mut graph,
            engine: &engine,
            env: &env,
        };
        assert!(integrate(&mut cx, f, input, x).is_none(), "{name} in {src}");
    }
}

#[test]
fn symmetric_powers_pullbacks_and_tensor_products() {
    check(&[
        "airyai(x)^2",
        "airyai(x)*airybi(x)",
        "2*x*airyai(x^2)^2",
        "-airybi(1/(x+1))^2/(x+1)^2",
        "exp(x)*(airyai(x)+airyaiprime(x))",
        "sqrt(x)*(airyaiprime(x)+airyai(x)/(2*x))",
        "x^(1/3)*(airybiprime(x)+airybi(x)/(3*x))",
        "cos(x)*airybi(x)+sin(x)*airybiprime(x)",
        "6*airyai(x)^5*airyaiprime(x)",
        "airyaiprime(x)/(x+1)-airyai(x)/(x+1)^2",
    ]);
}

#[test]
fn bessel_weights_and_contiguous_orders() {
    check(&[
        "x*besselj(2,x)^2",
        "x*bessely(1,x)^2",
        "x*besseli(2,x)^2",
        "x*besselk(1,x)^2",
        "besselj(1/3,x)-besselj(7/3,x)",
        "x*besselj(1,x)*besselj(1,2*x)",
        "airyaiprime(x)*besselj(0,x)-airyai(x)*besselj(1,x)",
    ]);
}

#[test]
fn declines_outside_module_and_rejects_bad_certificates() {
    with_graph(|cx, f, x| {
        for src in [
            "airyai(x)",
            "1/airyai(x)",
            "besselj(x,x)",
            "airyai(x)^12",
            "airyai(sin(x))",
        ] {
            let input = cx.graph.parse(src).unwrap();
            assert!(integrate(cx, f, input, x).is_none(), "{src}");
        }
        let ai = cx.graph.parse("airyai(x)").unwrap();
        let mut module = Module::default();
        module.unary(cx.graph, f, ai, x, x).unwrap();
        let value = Sparse::from([(Word::from([(ai, 2)]), Frac::constant(Q::one()))]);
        let mut primitive = module.solve(&value).unwrap();
        primitive.insert(Word::from([(ai, 1)]), Frac::constant(Q::one()));
        assert!(module.verify(&primitive, &value).is_none());
    });
}

#[test]
fn exact_registry_and_standard_dispatch_obey_branch_boundary() {
    with_graph(|cx, f, x| {
        let zero = cx.graph.int(0);
        let one = cx.graph.int(1);
        let two = cx.graph.int(2);
        for src in ["airyai(x)^2", "x*besselj(2,x)^2"] {
            let input = cx.graph.parse(src).unwrap();
            assert!(
                matches!(
                    analyze_integral(cx, input, x),
                    IntegrationDecision::Solved {
                        kind: IntegrationMethod::SpecialFunctionIdentity,
                        ..
                    }
                ),
                "{src}"
            );
            let answer = antiderivative(cx, f, input, x).unwrap();
            assert!(regular_on_interval(
                cx.graph,
                f,
                &[input, answer],
                x,
                [zero, two]
            ));
        }
        for src in [
            "besselk(0,x)",
            "besselj(1/3,x)",
            "airyai(1/x)",
            "airybi(x)/(1-x)",
            "airyai(1/(x^2-2))",
            "airyai((x-1)/(x-1))",
            "besselj(1/3,x-1)-besselj(7/3,x-1)",
            "bessely(1,1/(x-1))",
            "gamma_inc(3/2,(x-1)^2)",
            "polylog(3,x/2)",
        ] {
            let input = cx.graph.parse(src).unwrap();
            assert!(
                !regular_on_interval(cx.graph, f, &[input], x, [zero, two]),
                "{src}"
            );
        }
        for src in [
            "besselk(0,x)",
            "besselj(1/3,x)",
            "airyai(1/x)",
            "airybi(x)/(1+x^2)",
            "besselj(2,x-1)-besselj(4,x-1)",
            "besseli(0,x-1)+besseli(2,x-1)",
            "polylog(3,x/3)",
        ] {
            let input = cx.graph.parse(src).unwrap();
            assert!(
                regular_on_interval(cx.graph, f, &[input], x, [two, one]),
                "{src}"
            );
        }
        // Integer-order J and I continue through zero, but an explicit
        // inverse argument in the emitted expression still needs a limit.
        let shifted = cx.graph.parse("besselj(2,x-1)/(x-1)").unwrap();
        assert!(!regular_on_interval(
            cx.graph,
            f,
            &[shifted],
            x,
            [zero, two]
        ));
        let pole = cx.graph.parse("1/(x^2-2)^2").unwrap();
        assert!(!regular_on_interval(cx.graph, f, &[pole], x, [one, two]));
    });
}

#[test]
fn coupled_chains_and_polylog_prolongation() {
    check(&[
        "erf(x)",
        "erfc(x)",
        "erfi(x)",
        "ei(x)",
        "si(x)+ci(x)",
        "shi(x)+chi(x)",
        "polylog(3,x/2)",
        "polylog(15,x/2)",
        "airyaiprime(x)*polylog(6,x/2)+airyai(x)*polylog(5,x/2)/x",
        "polylog(2,x/2)/x",
        "gamma_inc(3/2,x)",
        "si(x)+sin(x)",
        "airyaiprime(x)*si(x)+airyai(x)*sin(x)/x",
    ]);
}

#[test]
fn independent_orbits_have_identical_serial_and_parallel_results() {
    with_graph(|cx, f, x| {
        let input = cx
            .graph
            .parse("airyai(x)^2 + airybi(x)^2 + x*besselj(2,x)^2 + erf(x) + si(x) + ci(x) + ei(x)")
            .unwrap();
        let mut gens = Gens::default();
        let variable = gens.index(cx.graph, x);
        let r = ratio(cx.graph, &mut gens, input, Limits::default()).unwrap();
        let den = rational_polynomial(&r.denom, variable).unwrap();
        let module = Module::build(cx.graph, f, &gens, x, &r.numer).unwrap();
        let value = module.lower(&r.numer, &den, &gens, variable).unwrap();
        let serial = crate::execution::with_scoped_pool(Some(1), || module.solve(&value)).unwrap();
        let parallel =
            crate::execution::with_scoped_pool(Some(3), || module.solve(&value)).unwrap();
        assert_eq!(serial, parallel);
        module.verify(&serial, &value).unwrap();
    });
}

#[test]
fn hyperexponential_modes_commit_in_canonical_order() {
    fn render_batch(workers: usize) -> String {
        crate::execution::with_scoped_pool(Some(workers), || {
            let mut answer = String::new();
            with_graph(|cx, f, x| {
                let input = cx
                    .graph
                    .parse("x*exp(x)+exp(2*x)+sin(x)+x*cos(2*x)+exp(x)*sin(3*x)")
                    .unwrap();
                let result = super::super::hyper::integrate(cx, f, input, x).unwrap();
                answer = cx.graph.display(result);
                let symbol = cx.graph.symbol_of(x).unwrap();
                let derivative = Differentiate { diff: f.diff }.derive(cx.graph, result, symbol, x);
                for point in [-0.31, 0.53, 1.28] {
                    let mut values = Env::numeric(0.0);
                    values.bind(symbol, point);
                    let want = cx.graph.eval(input, &values).unwrap();
                    let got = cx.graph.eval(derivative, &values).unwrap();
                    assert!((got - want).abs() <= 1e-8 * (1.0 + want.abs()));
                }
            });
            answer
        })
    }
    assert_eq!(render_batch(1), render_batch(3));
}

#[test]
fn hypergeometric_contiguous_jets_and_polynomial_termination() {
    let mut graph = Graph::new();
    let engine = Engine::install(&mut graph, &[crate::rules::ode::ode()]).unwrap();
    let x = graph.parse("x").unwrap();
    let symbol = graph.symbol_of(x).unwrap();
    let op = graph.ops().lookup("integral").unwrap();
    let f = *graph.ops().attr::<Functions>(op).unwrap();
    let env = Env::symbolic();
    let mut cx = Cx {
        graph: &mut graph,
        engine: &engine,
        env: &env,
    };
    for src in [
        // The last term requires the second shift of a rank-two module.
        "hyper1f1(1,2,x)+x/2*hyper1f1(2,3,x)+2/3*hyper1f1(3,4,x)",
        // Permuted numerator parameters and a stationary pullback at x=0.
        "2*x*hyper2f1(1/2,1/3,2,x^2/4)+x^3/24*hyper2f1(4/3,3/2,3,x^2/4)",
        "hyperpfq(0,2,3,x)+x/6*hyperpfq(0,3,4,x)",
        // Integral of -log(1-x)/x requires one primitive beyond the jet.
        "hyper2f1(1,1,2,x)",
        "hyper1f1(-4,3,x)^2",
        "hyperpfq(0,x^2)*2*x",
        "hyper1f1(1,2,x)*hyper1f1(2,3,x)",
    ] {
        let input = cx.graph.parse(src).unwrap();
        let answer = integrate(&mut cx, f, input, x)
            .unwrap_or_else(|| panic!("no verified primitive for {src}"));
        let derivative = Differentiate { diff: f.diff }.derive(cx.graph, answer, symbol, x);
        for point in [0.2, 0.53, 0.87] {
            let mut values = Env::numeric(0.0);
            values.bind(symbol, point);
            let want = cx.graph.eval(input, &values).unwrap();
            let got = cx.graph.eval(derivative, &values).unwrap();
            assert!(
                (got - want).abs() <= 1e-8 * (1.0 + want.abs()),
                "{src}: {got} vs {want}"
            );
        }
    }

    let zero = cx.graph.int(0);
    let one = cx.graph.int(1);
    let two = cx.graph.int(2);
    for src in [
        "hyper1f1(1,0,x)",
        "hyper2f1(1,2,-1,x)",
        "hyperpfq(2,1,1,x)",
        "hyperpfq(1/2,2,x)",
        "hyperpfq(4,2,x)",
        "hyperpfq(0,x,x)",
    ] {
        let input = cx.graph.parse(src).unwrap();
        assert!(integrate(&mut cx, f, input, x).is_none(), "{src}");
        assert!(
            !regular_on_interval(cx.graph, f, &[input], x, [zero, one]),
            "{src}"
        );
    }
    for src in ["hyper2f1(1,2,3,x^2/2)", "hyperpfq(1,1,x^2/2)"] {
        let input = cx.graph.parse(src).unwrap();
        assert!(regular_on_interval(cx.graph, f, &[input], x, [one, zero]));
        assert!(!regular_on_interval(cx.graph, f, &[input], x, [zero, two]));
    }
}

#[test]
fn preinstalled_hypergeometric_names_keep_their_own_semantics() {
    let mut graph = Graph::new();
    let calls = [
        ("hyperpfq", Arity::Variadic, "hyperpfq(0,x)"),
        ("hyper1f1", Arity::Fixed(3), "hyper1f1(1,2,x)"),
        ("hyper2f1", Arity::Fixed(4), "hyper2f1(1,2,3,x)"),
    ];
    for &(name, arity, _) in &calls {
        graph
            .ops_mut()
            .register(OpDescriptor::new(name, arity).eval(|_| 73.0))
            .unwrap();
    }
    let engine = Engine::install(&mut graph, &[crate::rules::ode::ode()]).unwrap();
    let x = graph.sym("x");
    let symbol = graph.as_symbol(x).unwrap();
    let integral = graph.ops().lookup("integral").unwrap();
    let f = *graph.ops().attr::<Functions>(integral).unwrap();
    let mut cx = Cx {
        graph: &mut graph,
        engine: &engine,
        env: &Env::symbolic(),
    };
    for (name, _, src) in calls {
        let input = cx.graph.parse(src).unwrap();
        let op = cx.graph.op(input);
        assert!(builtin(cx.graph, name).is_none());
        assert!(
            cx.graph
                .ops()
                .attr::<crate::graph::ComplexEval>(op)
                .is_none()
        );
        let derivative = Differentiate { diff: f.diff }.derive(cx.graph, input, symbol, x);
        assert_eq!(cx.graph.op(derivative), f.diff);
        assert!(integrate(&mut cx, f, input, x).is_none());
    }
}
