//! Checked host callbacks expose scalar roots and dimensioned vector IVPs.
use rssn::Session;
use rssn::kernel::CallCtx;
use rssn::kernel::NativeCallback;
use rssn::kernel::OpError;
use rssn::kernel::signature::DimExpr;
use rssn::kernel::signature::Exp;
use rssn::kernel::signature::NatExpr;
use rssn::kernel::signature::Rational;
use rssn::kernel::signature::Signature;
use rssn::kernel::signature::TypeExpr;
use rssn::kernel::value::DynValue;
use rssn::kernel::value::TensorValue;
use rssn::kernel::value::Value;
use std::sync::Arc;
use std::sync::atomic::AtomicUsize;
use std::sync::atomic::Ordering;

fn number(value: &Value) -> f64 {
    match value {
        | Value::Dyn(value) => number(&value.value),
        | Value::Quantity(value) => number(&value.value),
        | _ => value.as_f64().unwrap(),
    }
}
fn field<'a>(
    value: &'a Value,
    name: &str,
) -> &'a Value {
    let Value::Record(record) = value else {
        panic!("expected record")
    };
    &record.fields.iter().find(|(key, _)| key == name).unwrap().1
}
fn dimensional(
    value: f64,
    dim: DimExpr,
) -> Value {
    Value::Dyn(DynValue {
        value: Box::new(Value::Float(value)),
        dim,
    })
}
fn scalar(dim: DimExpr) -> TypeExpr {
    TypeExpr::Dim(Box::new(TypeExpr::Float), dim)
}
fn vector_type(dim: DimExpr) -> TypeExpr {
    TypeExpr::Tensor {
        rank: NatExpr::Lit(1),
        shape: None,
        elem: Box::new(scalar(dim)),
    }
}
fn vector(
    values: &[f64],
    dim: DimExpr,
) -> Value {
    Value::Tensor(TensorValue {
        shape: vec![values.len()],
        data: values.iter().copied().map(Value::Float).collect(),
        elem: scalar(dim),
    })
}
fn time() -> DimExpr {
    DimExpr::Base("Time".into())
}
fn length() -> DimExpr {
    DimExpr::Base("Length".into())
}
fn rate() -> DimExpr {
    DimExpr::Mul(vec![length(), DimExpr::Inverse(Box::new(time()))])
}
fn methods() -> [&'static str; 4] {
    [
        "num_ode_dopri5",
        "num_ode_rosenbrock23",
        "num_ode_radau5",
        "num_ode_bdf",
    ]
}
fn ode_arguments() -> Vec<Value> {
    vec![
        dimensional(0.0, time()),
        dimensional(0.5, time()),
        vector(&[1.0, 2.0], length()),
        dimensional(1e-10, length()),
        Value::Float(1e-8),
        dimensional(0.1, time()),
        Value::int(10000),
    ]
}
fn ode_signature() -> Signature {
    Signature::new(
        vec![scalar(time()), vector_type(length())],
        vector_type(rate()),
    )
}

#[test]
fn second_diagonal_callbacks_keep_units_and_use_one_sample_pair_per_axis() {
    let session = Session::new();
    let evaluated = Arc::new(AtomicUsize::new(0));
    let observed = Arc::clone(&evaluated);
    let mut ctx = CallCtx::new();
    let callback = ctx
        .add_callback(Arc::new(NativeCallback::new(
            move |arguments: &[Value]| {
                observed.fetch_add(1, Ordering::Relaxed);
                let Value::Tensor(point) = &arguments[0] else {
                    panic!("expected the measured point");
                };
                let x = number(&point.data[0]);
                let y = number(&point.data[1]);
                Ok(dimensional(3.0 * x * x + 5.0 * y * y, time()))
            },
            Signature::new(vec![vector_type(length())], scalar(time())),
        )))
        .unwrap();
    let dimensions = DimExpr::Mul(vec![length().pow(Exp::Rat(Rational::new(-2, 1))), time()]);
    let arguments = vec![
        vector(&[1.0, 2.0], length()),
        dimensional(2.0, length()),
        dimensional(4.0, time()),
        Value::int(5),
    ];
    let default = "num_native_hessian_diagonal_scaled";
    let custom = "num_native_hessian_diagonal_with_steps_scaled";
    let mut explicit = arguments.clone();
    explicit.push(vector(&[0.125, 0.25], length()));
    for (name, inputs) in [(default, &arguments), (custom, &explicit)] {
        evaluated.store(0, Ordering::Relaxed);
        let output = session.call_ho(name, inputs, &[callback], &ctx).unwrap();
        let Value::Tensor(result) = output else {
            panic!("expected a Hessian diagonal");
        };
        assert_eq!(result.elem, scalar(dimensions.clone()));
        assert_eq!(result.shape, [2]);
        assert!((number(&result.data[0]) - 6.0).abs() < 1e-6);
        assert!((number(&result.data[1]) - 10.0).abs() < 1e-6);
        assert_eq!(evaluated.load(Ordering::Relaxed), 5);
    }
    evaluated.store(0, Ordering::Relaxed);
    let output = session
        .call_ho("num_native_laplacian_scaled", &arguments, &[callback], &ctx)
        .unwrap();
    assert!((number(&output) - 16.0).abs() < 1e-6);
    assert_eq!(evaluated.load(Ordering::Relaxed), 5);

    let mut wrong = arguments;
    wrong.push(vector(&[0.125, 0.25], time()));
    evaluated.store(0, Ordering::Relaxed);
    assert!(session.call_ho(custom, &wrong, &[callback], &ctx).is_err());
    assert_eq!(evaluated.load(Ordering::Relaxed), 0);
}

#[test]
fn every_vector_ivp_exposes_units_shapes_counters_and_pinned_dispatch() {
    let session = Session::new();
    for name in methods() {
        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let mut ctx = CallCtx::new();
        let handle = ctx
            .add_callback(Arc::new(NativeCallback::new(
                move |arguments: &[Value]| {
                    observed.fetch_add(1, Ordering::Relaxed);
                    assert!((0.0..=0.5).contains(&number(&arguments[0])));
                    let Value::Tensor(state) = &arguments[1] else {
                        panic!("state tensor")
                    };
                    assert_eq!(state.shape, vec![2]);
                    Ok(vector(&[3.0, 4.0], rate()))
                },
                ode_signature(),
            )))
            .unwrap();
        let args = ode_arguments();
        let mut combined = args.clone();
        combined.push(Value::Function(handle));
        let key = session
            .resolve_overload_with_context(name, &combined, &ctx)
            .unwrap();
        for pinned in [false, true] {
            calls.store(0, Ordering::Relaxed);
            let value = if pinned {
                session.call_key(&key, &combined, &ctx)
            } else {
                session.call_ho(name, &args, &[handle], &ctx)
            }
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
            let Value::Tensor(times) = field(&value, "times") else {
                panic!("times")
            };
            let Value::Tensor(states) = field(&value, "states") else {
                panic!("states")
            };
            assert_eq!(times.shape, vec![times.data.len()]);
            assert_eq!(number(times.data.last().unwrap()), 0.5);
            assert_eq!(states.shape, vec![times.data.len(), 2]);
            assert!(
                (number(&states.data[states.data.len() - 2]) - 2.5).abs() < 1e-8,
                "{name}"
            );
            assert!(
                (number(states.data.last().unwrap()) - 4.0).abs() < 1e-8,
                "{name}"
            );
            assert_eq!(times.elem, scalar(time()));
            assert_eq!(states.elem, scalar(length()));
            assert_eq!(
                number(field(&value, "evaluations")) as usize,
                calls.load(Ordering::Relaxed),
                "{name}"
            );
        }
    }
}

#[test]
fn adaptive_systems_follow_both_state_components() {
    // A constant RHS cannot detect a scalar broadcast or a stale callback state.
    let session = Session::new();
    let mut ctx = CallCtx::new();
    let callback = ctx
        .add_callback(Arc::new(NativeCallback::new(
            |arguments: &[Value]| {
                let Value::Tensor(state) = &arguments[1] else {
                    panic!("expected state vector")
                };
                assert_eq!(state.shape, [2]);
                Ok(vector(
                    &[-number(&state.data[0]), -2.0 * number(&state.data[1])],
                    rate(),
                ))
            },
            ode_signature(),
        )))
        .unwrap();
    let args = [
        dimensional(0.0, time()),
        dimensional(1.0, time()),
        vector(&[1.0, 1.0], length()),
        dimensional(1e-8, length()),
        Value::Float(1e-8),
        dimensional(1.0, time()),
        Value::int(100_000),
    ];
    for name in methods() {
        let out = session
            .call_ho(name, &args, &[callback], &ctx)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let Value::Tensor(states) = field(&out, "states") else {
            panic!("expected state matrix")
        };
        assert_eq!(states.shape, [states.data.len() / 2, 2]);
        let last = &states.data[states.data.len() - 2..];
        // The second-order Rosenbrock pair controls local truncation error.
        let tolerance = if name == "num_ode_rosenbrock23" {
            2e-6
        } else {
            1e-7
        };
        for (value, rate) in last.iter().zip([1.0_f64, 2.0]) {
            assert!(
                (number(value) - (-rate).exp()).abs() < tolerance,
                "{name}: {last:?}"
            );
        }
    }
}

#[test]
fn geometric_rhs_checks_dynamic_width_and_measured_relative_control() {
    let session = Session::new();
    let mut ctx = CallCtx::new();
    let calls = Arc::new(AtomicUsize::new(0));
    let observed = Arc::clone(&calls);
    let callback = ctx
        .add_callback(Arc::new(NativeCallback::new(
            move |_: &[Value]| {
                observed.fetch_add(1, Ordering::Relaxed);
                Ok(vector(&[1.0, -1.0], rate()))
            },
            ode_signature(),
        )))
        .unwrap();
    let name = "num_ode_rk4_adaptive";
    let mut args = [
        dimensional(0.0, time()),
        dimensional(0.5, time()),
        vector(&[1.0, 2.0], length()),
        Value::Float(0.0),
        Value::Float(1e-8),
        dimensional(0.05, time()),
        dimensional(1e-8, time()),
        dimensional(0.25, time()),
        Value::int(100),
        Value::int(1000),
    ];
    let out = session.call_ho(name, &args, &[callback], &ctx).unwrap();
    let Value::Tensor(states) = field(&out, "states") else {
        panic!("expected state matrix")
    };
    assert_eq!(states.elem, scalar(length()));
    assert_eq!(states.shape[1], 2);
    for value in &states.data[states.data.len() - 2..] {
        assert!((number(value) - 1.5).abs() < 1e-12);
    }

    calls.store(0, Ordering::Relaxed);
    args[3] = dimensional(0.0, time());
    assert!(session.call_ho(name, &args, &[callback], &ctx).is_err());
    assert_eq!(calls.load(Ordering::Relaxed), 0);

    // Inferred returns have no static width. The first call still checks
    // the actual result against this shorter state and stops on mismatch.
    args[3] = dimensional(1e-8, length());
    args[2] = vector(&[1.0], length());
    assert!(session.call_ho(name, &args, &[callback], &ctx).is_err());
    assert_eq!(calls.load(Ordering::Relaxed), 1);
}

#[test]
fn fixed_width_callbacks_instantiate_the_operator_state_extent() {
    let session = Session::new();
    for name in methods() {
        let mut signature = ode_signature();
        signature.params[1] = scalar(length()).vector(2u64);
        signature.ret = scalar(rate()).vector(2u64);
        let mut ctx = CallCtx::new();
        let callback = ctx
            .add_callback(Arc::new(NativeCallback::new(
                |_: &[Value]| Ok(vector(&[0.0, 0.0], rate())),
                signature,
            )))
            .unwrap();
        let result = session
            .call_ho(name, &ode_arguments(), &[callback], &ctx)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let Value::Tensor(states) = field(&result, "states") else {
            panic!("state tensor")
        };
        assert_eq!(states.shape[1], 2);
    }
}

#[test]
fn vector_derivative_dimensions_and_fixed_extents_are_checked_before_host_calls() {
    let session = Session::new();
    for name in methods() {
        for wrong_extent in [false, true] {
            let calls = Arc::new(AtomicUsize::new(0));
            let observed = Arc::clone(&calls);
            let mut signature = ode_signature();
            if wrong_extent {
                signature.ret = scalar(rate()).vector(3u64);
            } else {
                signature.ret = vector_type(length());
            }
            let mut ctx = CallCtx::new();
            let callback = ctx
                .add_callback(Arc::new(NativeCallback::new(
                    move |_: &[Value]| {
                        observed.fetch_add(1, Ordering::Relaxed);
                        Ok(vector(&[0.0, 0.0, 0.0], rate()))
                    },
                    signature,
                )))
                .unwrap();
            assert!(
                session
                    .call_ho(name, &ode_arguments(), &[callback], &ctx)
                    .is_err(),
                "{name}"
            );
            assert_eq!(calls.load(Ordering::Relaxed), 0, "{name}");
        }
    }
}

#[test]
fn malformed_vector_results_are_errors_and_original_host_failures_win() {
    let session = Session::new();
    for name in methods() {
        for malformed in [false, true] {
            let failures = Arc::new(AtomicUsize::new(0));
            let observed = Arc::clone(&failures);
            let mut ctx = CallCtx::new();
            let handle = ctx
                .add_callback(Arc::new(NativeCallback::new(
                    move |arguments: &[Value]| {
                        if number(&arguments[0]) > 0.1 {
                            observed.fetch_add(1, Ordering::Relaxed);
                            if malformed {
                                Ok(vector(&[1.0, 2.0, 3.0], rate()))
                            } else {
                                Err(OpError::HostDiagnostic {
                                    code: "E0802",
                                    message: "RHS fixture".into(),
                                })
                            }
                        } else {
                            Ok(vector(&[0.0, 0.0], rate()))
                        }
                    },
                    ode_signature(),
                )))
                .unwrap();
            let error = session
                .call_ho(name, &ode_arguments(), &[handle], &ctx)
                .unwrap_err();
            assert_eq!(
                failures.load(Ordering::Relaxed),
                1,
                "{name}: repeated a failed host callback"
            );
            if !malformed {
                assert!(
                    matches!(error, OpError::HostDiagnostic { code: "E0802", .. }),
                    "{name}: {error:?}"
                );
            }
        }
    }
}

#[test]
fn invalid_vector_problem_options_do_not_call_the_host() {
    let session = Session::new();
    for name in methods() {
        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let mut ctx = CallCtx::new();
        let callback = ctx
            .add_callback(Arc::new(NativeCallback::new(
                move |_: &[Value]| {
                    observed.fetch_add(1, Ordering::Relaxed);
                    Ok(vector(&[0.0, 0.0], rate()))
                },
                ode_signature(),
            )))
            .unwrap();
        for index in [3usize, 4, 5, 6] {
            let mut args = ode_arguments();
            args[index] = match index {
                | 3 => dimensional(-1.0, length()),
                | 4 => Value::Float(-1.0),
                | 5 => dimensional(0.0, time()),
                | _ => Value::int(0),
            };
            assert!(
                session.call_ho(name, &args, &[callback], &ctx).is_err(),
                "{name}"
            );
        }
        assert_eq!(calls.load(Ordering::Relaxed), 0, "{name}");
    }
}

#[test]
fn brent_root_has_independent_residual_units_and_no_extra_callback_evaluation() {
    let session = Session::new();
    let mut ctx = CallCtx::new();
    let calls = Arc::new(AtomicUsize::new(0));
    let observed = Arc::clone(&calls);
    let callback = ctx
        .add_callback(Arc::new(NativeCallback::new(
            move |arguments: &[Value]| {
                observed.fetch_add(1, Ordering::Relaxed);
                Ok(dimensional(number(&arguments[0]) - 2.0, time()))
            },
            Signature::new(vec![scalar(length())], scalar(time())),
        )))
        .unwrap();
    let arguments = vec![
        dimensional(0.0, length()),
        dimensional(4.0, length()),
        dimensional(1e-12, length()),
        Value::int(100),
    ];
    let mut all = arguments.clone();
    all.push(Value::Function(callback));
    let key = session
        .resolve_overload_with_context("num_brent", &all, &ctx)
        .unwrap();
    for pinned in [false, true] {
        calls.store(0, Ordering::Relaxed);
        let result = if pinned {
            session.call_key(&key, &all, &ctx)
        } else {
            session.call_ho("num_brent", &arguments, &[callback], &ctx)
        }
        .unwrap();
        assert!((number(field(&result, "root")) - 2.0).abs() < 1e-12);
        assert_eq!(
            ctx.value_type(field(&result, "root")).unwrap(),
            scalar(length())
        );
        assert_eq!(
            number(field(&result, "evaluations")) as usize,
            calls.load(Ordering::Relaxed)
        );
    }
}

#[test]
fn root_budget_bracket_and_first_error_contracts_are_explicit() {
    let session = Session::new();
    let mut ctx = CallCtx::new();
    let calls = Arc::new(AtomicUsize::new(0));
    let observed = Arc::clone(&calls);
    let callback = ctx
        .add_callback(Arc::new(NativeCallback::new(
            move |_: &[Value]| {
                observed.fetch_add(1, Ordering::Relaxed);
                Err(OpError::HostDiagnostic {
                    code: "E0802",
                    message: "root fixture".into(),
                })
            },
            Signature::new(vec![TypeExpr::Float], TypeExpr::Float),
        )))
        .unwrap();
    let mut args = vec![
        Value::Float(0.0),
        Value::Float(1.0),
        Value::Float(1e-8),
        Value::int(0),
    ];
    assert!(
        session
            .call_ho("num_brent", &args, &[callback], &ctx)
            .is_err()
    );
    assert_eq!(calls.load(Ordering::Relaxed), 0);
    args[3] = Value::int(10);
    assert!(matches!(
        session.call_ho("num_brent", &args, &[callback], &ctx),
        Err(OpError::HostDiagnostic { code: "E0802", .. })
    ));
    assert_eq!(calls.load(Ordering::Relaxed), 1);
    let constant = ctx
        .add_callback(Arc::new(NativeCallback::new(
            |_: &[Value]| Ok(Value::Float(1.0)),
            Signature::new(vec![TypeExpr::Float], TypeExpr::Float),
        )))
        .unwrap();
    assert!(matches!(
        session.call_ho("num_brent", &args, &[constant], &ctx),
        Err(OpError::Domain(_))
    ));
}

#[test]
fn least_squares_exposes_independent_vector_dimensions_counts_and_status() {
    let session = Session::new();
    let calls = Arc::new(AtomicUsize::new(0));
    let seen = Arc::clone(&calls);
    let mut ctx = CallCtx::new();
    let callback = ctx
        .add_callback(Arc::new(NativeCallback::new(
            move |args: &[Value]| {
                seen.fetch_add(1, Ordering::Relaxed);
                let Value::Tensor(x) = &args[0] else {
                    panic!("expected parameter vector")
                };
                let x = number(&x.data[0]);
                Ok(vector(&[x - 2.0, 2.0 * x - 4.0], time()))
            },
            Signature::new(vec![vector_type(length())], vector_type(time())),
        )))
        .unwrap();
    let mut args = vec![
        vector(&[0.0], length()),
        dimensional(1e-9, time()),
        Value::Float(1e-9),
        Value::Float(1e-9),
        Value::Float(0.001),
        Value::int(100),
        Value::int(1000),
    ];
    let result = session
        .call_ho("num_least_squares", &args, &[callback], &ctx)
        .unwrap();
    let Value::Tensor(x) = field(&result, "x") else {
        panic!("expected fit vector")
    };
    assert!((number(&x.data[0]) - 2.0).abs() < 1e-5);
    assert_eq!(field(&result, "converged"), &Value::Bool(true));
    assert_eq!(
        number(field(&result, "evaluations")) as usize,
        calls.load(Ordering::Relaxed)
    );
    args[6] = Value::int(1);
    let limited = session
        .call_ho("num_least_squares", &args, &[callback], &ctx)
        .unwrap();
    assert_eq!(
        field(&limited, "status"),
        &Value::String("evaluation_limit".into())
    );
    assert_eq!(number(field(&limited, "evaluations")), 1.0);
}

#[test]
fn least_squares_preserves_callback_error_and_rejects_residual_extent_mismatch() {
    let session = Session::new();
    let args = vec![
        vector(&[0.0], length()),
        dimensional(1e-9, time()),
        Value::Float(1e-9),
        Value::Float(1e-9),
        Value::Float(0.001),
        Value::int(100),
        Value::int(1000),
    ];
    let mut ctx = CallCtx::new();
    let fail = ctx
        .add_callback(Arc::new(NativeCallback::new(
            |_: &[Value]| Err(OpError::Domain("host residual error".into())),
            Signature::new(vec![vector_type(length())], vector_type(time())),
        )))
        .unwrap();
    assert!(
        matches!(session.call_ho("num_least_squares", &args, &[fail], &ctx), Err(OpError::Domain(message)) if message == "host residual error")
    );
    let mut fixed = vector_type(time());
    if let TypeExpr::Tensor { shape, .. } = &mut fixed {
        *shape = Some(vec![NatExpr::Lit(2)]);
    }
    let bad = ctx
        .add_callback(Arc::new(NativeCallback::new(
            |_: &[Value]| Ok(vector(&[1.0], time())),
            Signature::new(vec![vector_type(length())], fixed),
        )))
        .unwrap();
    assert!(
        session
            .call_ho("num_least_squares", &args, &[bad], &ctx)
            .is_err()
    );
}

#[test]
fn brent_final_bracket_preserves_measured_coordinates_and_callback_count() {
    let session = Session::new();
    let mut ctx = CallCtx::new();
    let observed = Arc::new(AtomicUsize::new(0));
    let calls = Arc::clone(&observed);
    let callback = ctx
        .add_callback(Arc::new(NativeCallback::new(
            move |arguments: &[Value]| {
                calls.fetch_add(1, Ordering::Relaxed);
                let x = number(&arguments[0]);
                Ok(dimensional(
                    (x * x - 2.0) * f64::from_bits(1923_u64 << 52),
                    time(),
                ))
            },
            Signature::new(vec![scalar(length())], scalar(time())),
        )))
        .unwrap();
    let arguments = [
        dimensional(3.0, length()),
        dimensional(0.0, length()),
        dimensional(1e-12, length()),
        Value::int(32),
    ];
    let values = session
        .call_ho("num_brent_with_bracket", &arguments, &[callback], &ctx)
        .unwrap();
    let root = number(field(&values, "root"));
    let Value::Tensor(bracket) = field(&values, "bracket") else {
        panic!("expected a typed final bracket")
    };
    assert_eq!(bracket.shape, [2]);
    assert_eq!(bracket.elem, scalar(length()));
    let lo = number(&bracket.data[0]);
    let hi = number(&bracket.data[1]);
    assert!(lo <= root && root <= hi && hi - lo <= 1e-12);
    assert!((root - 2.0_f64.sqrt()).abs() < 1e-12);
    assert_eq!(
        number(field(&values, "evaluations")) as usize,
        observed.load(Ordering::Relaxed)
    );
}
