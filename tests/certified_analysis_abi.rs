//! Exercise the session ABI used by the Aevia bridge, including proof replay.
use rssn::api::Session;
use rssn::kernel::CallCtx;
use rssn::kernel::Value;
use rssn::kernel::signature::TypeExpr;
use rssn::kernel::value::ComplexValue;
use rssn::kernel::value::TensorValue;

fn call(
    s: &Session,
    name: &str,
    args: &[Value],
) -> Value {
    s.call_value(name, args, &CallCtx::new())
        .unwrap_or_else(|e| panic!("{name}: {e:?}"))
}
fn vector(
    data: Vec<Value>,
    elem: TypeExpr,
) -> Value {
    Value::Tensor(TensorValue::of(vec![data.len()], data, elem))
}
fn ints(values: &[i32]) -> Value {
    vector(
        values.iter().copied().map(Value::int).collect(),
        TypeExpr::Int,
    )
}
fn floats(values: &[f64]) -> Value {
    vector(
        values.iter().copied().map(Value::Float).collect(),
        TypeExpr::Float,
    )
}
fn complex(values: &[f64]) -> Value {
    vector(
        values
            .iter()
            .map(|&re| Value::Complex(ComplexValue::Float { re, im: 0.0 }))
            .collect(),
        TypeExpr::Complex,
    )
}
fn field(
    v: &Value,
    key: &str,
) -> Value {
    let Value::Record(r) = v else {
        panic!("missing record for {key}")
    };
    r.get(key).unwrap().clone()
}
fn rows(values: &[&[i32]]) -> Value {
    let data: Vec<_> = values.iter().map(|row| ints(row)).collect();
    vector(data, ints(&[]).type_expr())
}
#[test]
fn disk_and_cluster_replay_distinguish_partial_and_forged_claims() {
    let s = Session::new();
    let coefficients = complex(&[0., 0., 1.]);
    let Value::Variant(count) = call(
        &s,
        "num_complex_polynomial_count_verified",
        &[coefficients.clone(), floats(&[0., 0., 0.25]), Value::int(0)],
    ) else {
        panic!("expected optional count")
    };
    assert_eq!(count.tag, "Some");
    let report = &count.payload[0];
    assert_eq!(field(report, "evidence"), ints(&[2, 2, 0]));
    for (claim, valid) in [(field(report, "evidence"), true), (ints(&[1, 2, 0]), false)] {
        assert_eq!(
            call(
                &s,
                "num_complex_polynomial_verify_count",
                &[coefficients.clone(), field(report, "disk"), claim]
            ),
            Value::Bool(valid)
        );
    }
    let Value::Variant(boundary) = call(
        &s,
        "num_complex_polynomial_count_verified",
        &[complex(&[-1., 1.]), floats(&[0., 0., 1.]), Value::int(3)],
    ) else {
        panic!("missing inconclusive result")
    };
    assert_eq!(boundary.tag, "None");
    let clusters = call(
        &s,
        "num_complex_polynomial_isolate_clusters_verified",
        &[coefficients.clone(), Value::int(64), Value::Float(1e-8)],
    );
    assert_eq!(field(&clusters, "unresolved"), Value::int(0));
    for n in [0, 1] {
        assert_eq!(
            call(
                &s,
                "num_complex_polynomial_verify_clusters",
                &[
                    coefficients.clone(),
                    field(&clusters, "disks"),
                    field(&clusters, "evidence"),
                    Value::int(n)
                ]
            ),
            Value::Bool(n == 0)
        );
    }
}

#[test]
fn catalan_germ_and_exact_section_share_an_operator() {
    let s = Session::new();
    let h = |name: &str, args: &[Value]| call(&s, &format!("num_analysis_holonomic_{name}"), args);
    let curve = h(
        "curve_new",
        &[rows(&[&[1], &[-1], &[0, 1]]), ints(&[8, 64, 64])],
    );
    assert_eq!(
        h("curve_degree", std::slice::from_ref(&curve)),
        Value::int(2)
    );
    let branch = h("curve_branch", &[curve.clone(), Value::int(1)]);
    let Value::Tensor(coefficients) = h("branch_series", &[branch.clone(), Value::int(5)]) else {
        panic!("missing series")
    };
    assert_eq!(coefficients.data, [1, 1, 2, 5, 14].map(Value::int));
    let section = h("curve_root", &[curve]);
    for op in [
        h("branch_operator", &[branch]),
        h("section_annihilator", std::slice::from_ref(&section)),
    ] {
        assert_eq!(
            h("section_verify", &[section.clone(), op]),
            Value::Bool(true)
        );
    }
}
#[test]
fn newton_chart_refinement_and_local_primitive_replay() {
    let s = Session::new();
    let h = |name: &str, args: &[Value]| call(&s, &format!("num_analysis_holonomic_{name}"), args);
    let curve = h(
        "curve_new",
        &[rows(&[&[0, -1], &[0], &[1]]), ints(&[8, 64, 64])],
    );
    let chart = h("curve_newton_chart", std::slice::from_ref(&curve));
    let Value::Tensor(roots) = h("newton_rational_roots", &[chart.clone(), Value::int(0)]) else {
        panic!("missing characteristic roots")
    };
    assert_eq!(roots.data.len(), 2);
    let next = h(
        "newton_refine",
        &[chart.clone(), Value::int(0), Value::int(1)],
    );
    assert_eq!(h("newton_has_zero_tail", &[chart]), Value::Bool(false));
    assert_eq!(
        h("newton_has_zero_tail", std::slice::from_ref(&next)),
        Value::Bool(true)
    );
    let series = h(
        "newton_series",
        &[next.clone(), Value::int(5), Value::Bool(true)],
    );
    assert_eq!(field(&series, "ramification"), Value::int(2));
    assert_eq!(
        h(
            "newton_verify_puiseux",
            &[next.clone(), Value::Bool(true), series]
        ),
        Value::Bool(true)
    );
    let mut args = vec![
        h("curve_root", &[curve]),
        next,
        Value::Bool(true),
        Value::int(4),
    ];
    let primitive = h("section_local_primitive", &args);
    assert_eq!(field(&primitive, "residue"), Value::int(0));
    args.push(primitive);
    assert_eq!(
        h("section_verify_local_primitive", &args),
        Value::Bool(true)
    );
    let Value::Record(record) = args.last_mut().unwrap() else {
        panic!("missing primitive")
    };
    record
        .fields
        .iter_mut()
        .find(|(k, _)| k == "residue")
        .unwrap()
        .1 = Value::int(1);
    assert_eq!(
        h("section_verify_local_primitive", &args),
        Value::Bool(false)
    );
}
#[test]
fn closed_backtrack_replays_paths_and_exact_identity_group() {
    let s = Session::new();
    let t = |name: &str, args: &[Value]| call(&s, &format!("num_native_tube_{name}"), args);
    let system = call(
        &s,
        "num_native_polynomial_system_new",
        &[
            floats(&[1., -1.]),
            Value::Tensor(TensorValue::of(
                vec![2, 1],
                vec![Value::int(2), Value::int(0)],
                TypeExpr::Int,
            )),
            ints(&[0, 2]),
            Value::Float(2.),
            Value::Float(1.),
        ],
    );
    let seed = Value::int(0x9e37);
    let vertices = complex(&[0.125, 0.]);
    let start = Value::int(0);
    let attempts = Value::int(1024);
    let path = t(
        "certify_path",
        &[
            system.clone(),
            seed.clone(),
            start.clone(),
            vertices.clone(),
            attempts.clone(),
        ],
    );
    let batch = t(
        "certify_paths",
        &[
            system.clone(),
            seed.clone(),
            ints(&[0, 1]),
            vertices.clone(),
            attempts.clone(),
        ],
    );
    for p in [path, t("batch_path", &[batch, start.clone()])] {
        let endpoint = t(
            "replay_path",
            &[
                system.clone(),
                seed.clone(),
                start.clone(),
                vertices.clone(),
                p,
            ],
        );
        let Value::Variant(result) = t("affine", &[endpoint]) else {
            panic!("missing affine enclosure")
        };
        assert_eq!(result.tag, "Some");
    }
    let proof = t(
        "certify_permutation",
        &[system.clone(), seed.clone(), vertices.clone(), attempts],
    );
    assert_eq!(
        t(
            "replay_permutation",
            &[system.clone(), seed.clone(), vertices, proof.clone()]
        ),
        ints(&[0, 1])
    );
    let Value::Tensor(cycles) = t("cycles", std::slice::from_ref(&proof)) else {
        panic!("missing cycles")
    };
    assert_eq!(cycles.data, [ints(&[0]), ints(&[1])]);
    let family = t("family_new", &[system, seed]);
    let extended = t("family_insert", &[family, proof]);
    let action = t("family_decompose", &[extended]);
    let group = t("group", &[action, Value::int(2)]);
    assert_eq!(
        t("group_order", std::slice::from_ref(&group)),
        Value::int(1)
    );
    assert_eq!(
        t("group_contains", &[group.clone(), ints(&[0, 1])]),
        Value::Bool(true)
    );
    assert_eq!(
        t("group_contains", &[group, ints(&[1, 0])]),
        Value::Bool(false)
    );
}
