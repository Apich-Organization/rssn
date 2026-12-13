//! Public API regressions for rational integration, poles and matrix operations.

use rssn::api::Config;
use rssn::api::Session;
use rssn::api::Term;
use rssn::kernel::CallCtx;
use rssn::kernel::TensorValue;
use rssn::kernel::TypeExpr;
use rssn::kernel::Value;

fn reduced<'s>(
    session: &'s Session,
    source: &str,
) -> Term<'s> {
    let answer = session
        .compute(session.parse(source).unwrap(), &Config::new())
        .unwrap();
    assert!(answer.reduced, "{source} => {}", answer.term);
    answer.term
}

fn unresolved(
    session: &Session,
    source: &str,
) {
    let answer = session
        .compute(session.parse(source).unwrap(), &Config::new())
        .unwrap();
    assert!(
        !answer.reduced && answer.value.is_none(),
        "{source} => {}",
        answer.term
    );
}

#[test]
fn cyclotomic_denominators_have_real_primitives_and_correct_endpoint_values() {
    // #345. Composite orders exercise several irreducible factors.
    let session = Session::new();
    for degree in 5..=12 {
        let f = |x: f64| 1.0 / (1.0 + x.powi(degree));
        let primitive = reduced(&session, &format!("integral(1/(1+x^{degree}),x)"));
        for x in [0.2, 0.7, 1.3] {
            let eval = |t| primitive.eval(&[("x", t)]).unwrap();
            let h = 1e-5;
            let slope = (eval(x + h) - eval(x - h)) / (2.0 * h);
            assert!(
                (slope - f(x)).abs() < 1e-8,
                "d={degree}, x={x}, slope={slope}"
            );
        }
        let integral = reduced(&session, &format!("defint(1/(1+x^{degree}),x,0,1)"));
        // Independent composite Simpson rule over [0,1].
        let panels = 1024;
        let width = 1.0 / f64::from(panels);
        let interior = (1..panels)
            .map(|i| {
                let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
                weight * f(f64::from(i) * width)
            })
            .sum::<f64>();
        let reference = (f(0.0) + interior + f(1.0)) * width / 3.0;
        let actual = integral.eval(&[]).unwrap();
        assert!(
            (actual - reference).abs() < 1e-10,
            "d={degree}: {actual} vs {reference}"
        );
    }
}

#[test]
fn repeated_cyclotomic_factors_use_hermite_reduction() {
    let session = Session::new();
    let primitive = reduced(&session, "integral((x+1)/(x^4-x^2+1)^2,x)");
    let eval = |t| primitive.eval(&[("x", t)]).unwrap();
    for x in [-0.5_f64, 0.1, 0.8, 1.5] {
        let h = 1e-5;
        let slope = (eval(x + h) - eval(x - h)) / (2.0 * h);
        let expected = (1.0 + x) / (x.powi(4) - x * x + 1.0).powi(2);
        assert!(
            (slope - expected).abs() < 1e-8,
            "{x}: {slope} vs {expected}"
        );
    }
}

#[test]
fn exact_pi_poles_distinguish_sides_and_float_endpoints_are_not_exact() {
    // #340
    let session = Session::new();
    for (source, expected) in [
        ("limit(1/(x-pi),x,pi,plus)", "oo"),
        ("limit(sin(x)/x,x,0.0)", "1"),
        ("limit(1/x,x,0.0,plus)", "oo"),
        ("limit((x^2-0.25)/(x-0.5),x,0.5)", "1"),
        ("limit(1/(x-pi),x,pi,minus)", "-oo"),
        ("limit((exp(x)-exp(pi))/(x-pi),x,pi)", "exp(pi)"),
        ("defint(1/(x-pi),x,pi,2*pi)", "oo"),
    ] {
        assert_eq!(reduced(&session, source).to_string(), expected, "{source}");
    }
    for source in [
        "limit(1/(x-pi),x,pi)",
        "limit(1/(x-pi),x,3.141592653589793)",
        "limit((exp(x)-exp(pi))/(x-pi),x,3.141592653589793)",
        "limit(tan(x),x,1.5707963267948966)",
        "limit(1/cos(x),x,1.5707963267948966)",
        "defint(1/(x-pi),x,3.141592653589793,6.283185307179586)",
    ] {
        unresolved(&session, source);
    }
}

#[test]
fn cubic_trigonometric_eigenvectors_have_small_residuals() {
    // #312
    let session = Session::new();
    let matrix = [[4., 1., 2.], [1., 5., 3.], [2., 3., 6.]];
    let output = reduced(
        &session,
        "eigenvects(list(list(4,1,2),list(1,5,3),list(2,3,6)))",
    );
    let rows = output.children();
    assert_eq!(rows.len(), 3);
    let mut eigenvalues = Vec::<f64>::new();
    for row in rows {
        let parts = row.children();
        assert_eq!(parts.len(), 3);
        let eigenvalue = parts[0].eval(&[]).unwrap();
        assert!(
            eigenvalues
                .iter()
                .all(|other| (eigenvalue - other).abs() > 1e-8)
        );
        eigenvalues.push(eigenvalue);
        assert_eq!(parts[1].to_string(), "1");
        let vectors = parts[2].children();
        assert_eq!(vectors.len(), 1);
        let v: Vec<_> = vectors[0]
            .children()
            .into_iter()
            .map(|t| t.eval(&[]).unwrap())
            .collect();
        assert_eq!(v.len(), 3);
        let norm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        assert!(norm.is_finite() && norm > 0.0);
        for (coeffs, entry) in matrix.iter().zip(&v) {
            let product = coeffs.iter().zip(&v).map(|(a, b)| a * b).sum::<f64>();
            assert!(
                (product - eigenvalue * entry).abs() < 1e-10 * norm,
                "{eigenvalue} {v:?}"
            );
        }
    }
}

#[test]
fn tensor_axis_bases_and_matrix_only_products_are_unambiguous() {
    // #324, #326
    let session = Session::new();
    let t = "list(list(list(1,2),list(3,4)),list(list(5,6),list(7,8)))";
    for (axes, offset, expected) in [("1,2", "0,1", "list(8, 10)"), ("2,3", "1,2", "list(5, 13)")] {
        assert_eq!(
            reduced(&session, &format!("contract({t},{axes})")).to_string(),
            expected
        );
        assert_eq!(
            reduced(&session, &format!("tensor_contract({t},{offset})")).to_string(),
            expected
        );
    }
    unresolved(&session, &format!("matmul({t},{t})"));
    unresolved(&session, &format!("matmul({t},list(list(2,0),list(0,3)))"));
}

#[test]
fn rectangular_smith_order_is_u_s_v() {
    // #325. The shapes of the three outputs are all different.
    let session = Session::new();
    let matrix = "list(list(2,4,6),list(1,3,5))";
    let forms = reduced(&session, &format!("smith({matrix})")).children();
    let [u, s, v] = forms.as_slice() else {
        panic!("expected U, S and V")
    };
    assert_eq!(s.to_string(), "list(list(1, 0, 0), list(0, 2, 0))");
    assert_eq!(
        reduced(&session, &format!("matmul(matmul({u},{matrix}),{v})")).to_string(),
        s.to_string()
    );
}

#[test]
fn sparse_arithmetic_preserves_entries_and_large_logical_shapes() {
    // #296
    let session = Session::new();
    let s = "sparse(3,3,list(list(1,1,5),list(2,2,7),list(3,3,9)))";
    for (source, expected) in [
        (
            format!("sp_to_dense({s}+{s})"),
            "list(list(10, 0, 0), list(0, 14, 0), list(0, 0, 18))",
        ),
        (format!("nnz(2*{s})"), "3"),
        (format!("dims({s})"), "list(3, 3)"),
        (format!("det({s})"), "315"),
        (format!("rank({s})"), "3"),
        (format!("nnz({s})"), "3"),
        (
            format!("{s}+{s}"),
            "sparse(3, 3, list(list(1, 1, 10), list(2, 2, 14), list(3, 3, 18)))",
        ),
        (
            format!("matmul({s},{s})"),
            "sparse(3, 3, list(list(1, 1, 25), list(2, 2, 49), list(3, 3, 81)))",
        ),
    ] {
        assert_eq!(reduced(&session, &source).to_string(), expected, "{source}");
    }
    let n = usize::MAX;
    let a = format!("sparse({n},{n},list(list({n},2,3)))");
    let b = format!("sparse({n},{n},list(list(2,{n},7)))");
    for (source, expected) in [
        (
            format!("sp_transpose({a})"),
            format!("sparse({n}, {n}, list(list(2, {n}, 3)))"),
        ),
        (
            format!("sp_matmul({a},{b})"),
            format!("sparse({n}, {n}, list(list({n}, {n}, 21)))"),
        ),
        (
            format!("sp_add({a},{a})"),
            format!("sparse({n}, {n}, list(list({n}, 2, 6)))"),
        ),
        (
            format!("sp_scale(4,{a})"),
            format!("sparse({n}, {n}, list(list({n}, 2, 12)))"),
        ),
        (format!("sp_rank({a})"), "1".to_owned()),
        (format!("sp_det({a})"), "0".to_owned()),
    ] {
        assert_eq!(reduced(&session, &source).to_string(), expected, "{source}");
    }
}

#[test]
fn csr_record_is_shared_by_all_sparse_factor_builders() {
    // #297
    let session = Session::new();
    let ctx = CallCtx::new();
    let indices = Value::Tensor(TensorValue {
        shape: vec![3],
        elem: TypeExpr::Int,
        data: (0..3).map(Value::int).collect(),
    });
    let vector = |values: [f64; 3]| {
        Value::Tensor(TensorValue {
            shape: vec![3],
            elem: TypeExpr::Float,
            data: values.into_iter().map(Value::Float).collect(),
        })
    };
    let csr = session
        .call_value(
            "num_csr_model_from_triplets",
            &[
                Value::int(3),
                Value::int(3),
                indices.clone(),
                indices,
                vector([2., 3., 4.]),
            ],
            &ctx,
        )
        .unwrap();
    for (kind, operation) in [
        ("lu", "solve"),
        ("ic", "apply"),
        ("ilu", "apply"),
        ("auto", "apply"),
        ("auto", "borrow_apply"),
    ] {
        let factor = session
            .call_value(
                &format!("num_sparse_{kind}_model_build"),
                std::slice::from_ref(&csr),
                &ctx,
            )
            .unwrap();
        let solution = session
            .call_value(
                &format!("num_sparse_{kind}_model_{operation}"),
                &[factor, vector([4., 9., 16.])],
                &ctx,
            )
            .unwrap();
        let Value::Tensor(tensor) = solution else {
            panic!("expected a vector")
        };
        assert_eq!(tensor.shape, [3]);
        assert_eq!(tensor.data.len(), 3);
        for (v, expected) in tensor.data.iter().zip([2., 3., 4.]) {
            assert!((v.as_f64().unwrap() - expected).abs() < 1e-12, "{kind}");
        }
    }
}

#[test]
fn matrix_predicates_return_boolean_literals() {
    // #329. Orthogonal columns alone do not make a rectangular matrix orthogonal.
    let session = Session::new();
    for (source, expected) in [
        ("is_symmetric(list(list(1,2),list(2,1)))", "true"),
        ("is_symmetric(list(list(1),list(0)))", "false"),
        ("is_orthogonal(list(list(1,0),list(0,1)))", "true"),
        ("is_orthogonal(list(list(1),list(0)))", "false"),
        ("is_positive_definite(list(list(1,2),list(2,1)))", "false"),
        ("is_positive_definite(list(list(1,0),list(0,1)))", "true"),
    ] {
        assert_eq!(reduced(&session, source).to_string(), expected, "{source}");
    }
}
