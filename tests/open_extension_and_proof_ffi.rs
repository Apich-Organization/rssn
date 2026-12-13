//! End-to-end tests for Phase 1 & Phase 2: open operator/axiom registration
//! in Rust + CERG-TPK fusion + complete proof & extension C ABI.

use std::ffi::CStr;
use std::ffi::CString;
use std::sync::Arc;

use rssn::Session;
use rssn::api::OperatorSpec;
use rssn::deduction::AnalyticPredicate;
use rssn::deduction::Context;
use rssn::deduction::CustomCommutativityAxiom;
use rssn::deduction::CustomPredicateImplication;
use rssn::deduction::Decision;
use rssn::deduction::Predicate;
use rssn::ffi::*;
use rssn::graph::Facts;
use rssn::graph::Tier;
use rssn::prelude::Config;

#[test]
fn custom_predicate_implication_and_commutativity_fire_in_compute() {
    let s = Session::new();

    // Register two open operators: `op_outer(arg)` and `op_inner(arg)`.
    s.register_operator_spec(
        &OperatorSpec {
            name: "op_outer".to_owned(),
            arity: Some(1),
            on_reals_facts: Facts::REAL.bits(),
            ..OperatorSpec::default()
        },
        None,
    )
    .expect("register op_outer");

    s.register_operator_spec(
        &OperatorSpec {
            name: "op_inner".to_owned(),
            arity: Some(1),
            on_reals_facts: Facts::REAL.bits(),
            ..OperatorSpec::default()
        },
        None,
    )
    .expect("register op_inner");

    // Register a custom commutativity axiom: op_outer(op_inner(x)) = op_inner(op_outer(x))
    // guarded by a custom predicate `Commutes("op_outer", "op_inner")`, and prove it via
    // an implication `SmoothPair("op_outer", "op_inner") => Commutes("op_outer", "op_inner")`.
    let commutes = Predicate::Custom {
        name: Arc::from("Commutes"),
        args: vec![Arc::from("op_outer"), Arc::from("op_inner")],
    };
    let smooth_pair = Predicate::Custom {
        name: Arc::from("SmoothPair"),
        args: vec![Arc::from("op_outer"), Arc::from("op_inner")],
    };
    let axiom = CustomCommutativityAxiom {
        name: Arc::from("outer_inner_comm"),
        outer_op: Arc::from("op_outer"),
        inner_op: Arc::from("op_inner"),
        required_predicates: vec![commutes.clone()],
    };
    s.register_commutativity_axiom(axiom.clone())
        .expect("register commutativity axiom");

    // Without the premise, `op_outer(op_inner(x)) - op_inner(op_outer(x))` stays uncancelled.
    let diff_term = s
        .parse("op_outer(op_inner(x)) - op_inner(op_outer(x))")
        .expect("parse");
    let unswapped = s.compute(diff_term, &Config::new()).expect("compute");
    assert_ne!(unswapped.term.to_string().trim(), "0");

    // With `SmoothPair` + implication => `Commutes` + `axiom`, CERG unifies
    // `op_outer(op_inner(x)) == op_inner(op_outer(x))` via TPK, cancelling the difference to `0`!
    let ctx = Context::default()
        .with_real("x")
        .with_implication(CustomPredicateImplication {
            rule_name: Arc::from("smooth_implies_commutes"),
            premise: smooth_pair.clone(),
            conclusion: commutes.clone(),
        })
        .with_commutativity_axiom(axiom)
        .assuming_predicate(smooth_pair);
    assert!(matches!(
        ctx.decide_predicate(&commutes),
        Decision::Proven(_)
    ));

    let swapped = s
        .compute(diff_term, &Config::new().with_deduction(ctx))
        .expect("compute with deduction");
    assert_eq!(swapped.term.to_string().trim(), "0");

    // Custom implication can also entail built-in AnalyticPredicate::C1Binary!
    let custom_smooth = Predicate::Custom {
        name: Arc::from("UserSmooth"),
        args: vec![Arc::from("K")],
    };
    let c1_k = Predicate::Analytic(AnalyticPredicate::C1Binary(Arc::from("K")));
    let ctx2 = Context::default()
        .with_implication(CustomPredicateImplication {
            rule_name: Arc::from("user_smooth_c1"),
            premise: custom_smooth.clone(),
            conclusion: c1_k.clone(),
        })
        .assuming_predicate(custom_smooth);
    assert!(matches!(ctx2.decide_predicate(&c1_k), Decision::Proven(_)));

    // Register a custom rewrite rule in Tier::Normalize.
    s.register_rewrites_in_tier(
        Tier::Normalize,
        &["custom/id: op_outer(op_outer(?u)) => ?u"],
    )
    .expect("register rewrites");
    let double = s.parse("op_outer(op_outer(x))").expect("parse");
    let collapsed = s.compute(double, &Config::new()).expect("compute");
    assert_eq!(collapsed.term.to_string(), "x");
}

#[test]
fn ffi_proof_and_extension_roundtrip() {
    unsafe {
        let session = rssn_session_new();
        assert!(!session.is_null());

        let ctx = rssn_context_new();
        assert!(!ctx.is_null());

        let x = CString::new("x").unwrap();
        let zero = CString::new("0").unwrap();
        let gt = CString::new(">").unwrap();
        assert_eq!(rssn_context_assume_real(ctx, x.as_ptr()), RssnStatus::Ok);
        assert_eq!(
            rssn_context_assume_comparison(ctx, x.as_ptr(), gt.as_ptr(), zero.as_ptr()),
            RssnStatus::Ok
        );

        let kind_c1 = CString::new("c1").unwrap();
        let fn_k = CString::new("K").unwrap();
        assert_eq!(
            rssn_context_assume_analytic(ctx, kind_c1.as_ptr(), fn_k.as_ptr()),
            RssnStatus::Ok
        );

        // PolySign SOS over FFI: x^4 + 1 > 0
        let poly_req = CString::new(
            r#"{"terms":[{"exponents":[[0,4]],"num":1,"den":1},{"exponents":[],"num":1,"den":1}],"num_vars":1,"relation":">"}"#,
        )
        .unwrap();
        let mut out: *mut std::os::raw::c_char = std::ptr::null_mut();
        assert_eq!(
            rssn_prove_poly_sign_json(poly_req.as_ptr(), &raw mut out),
            RssnStatus::Ok
        );
        let poly_json = CStr::from_ptr(out).to_str().unwrap().to_owned();
        rssn_string_free(out);
        assert!(poly_json.contains("\"proven\":true"), "{poly_json}");
        assert!(poly_json.contains("\"SOS\""), "{poly_json}");

        // C¹ alone does not justify mixed partial symmetry.
        let c2 = CString::new("C2Binary").unwrap();
        let subject = CString::new(r#"["K"]"#).unwrap();
        assert_eq!(
            rssn_context_assume_predicate(ctx, c2.as_ptr(), subject.as_ptr()),
            RssnStatus::Ok
        );
        // Interchange check (Schwarz) over FFI
        let schwarz_req =
            CString::new(r#"{"kind":"schwarz","function":"K","var_a":"x","var_b":"y"}"#).unwrap();
        let mut out2: *mut std::os::raw::c_char = std::ptr::null_mut();
        assert_eq!(
            rssn_check_interchange_json(ctx, schwarz_req.as_ptr(), &raw mut out2),
            RssnStatus::Ok
        );
        let schwarz_json = CStr::from_ptr(out2).to_str().unwrap().to_owned();
        rssn_string_free(out2);
        assert!(schwarz_json.contains("\"verified\":true"), "{schwarz_json}");

        // Branch decision over FFI
        let branch_req =
            CString::new(r#"{"kind":"comparison","lhs":"x","rel":">","rhs":"0"}"#).unwrap();
        let mut out3: *mut std::os::raw::c_char = std::ptr::null_mut();
        assert_eq!(
            rssn_decide_branch_json(ctx, branch_req.as_ptr(), &raw mut out3),
            RssnStatus::Ok
        );
        let branch_json = CStr::from_ptr(out3).to_str().unwrap().to_owned();
        rssn_string_free(out3);
        assert!(branch_json.contains("ProvenTrue"), "{branch_json}");

        // Register operator + rewrite over FFI and compute
        let op_spec = CString::new(
            r#"{"name":"ffi_bump","arity":1,"rewrites":["ffi/bump: ffi_bump(?u) => ?u + 1"]}"#,
        )
        .unwrap();
        assert_eq!(
            rssn_session_register_operator_json(session, op_spec.as_ptr(), 0),
            RssnStatus::Ok
        );
        let src = CString::new("ffi_bump(x)").unwrap();
        let term = rssn_term_parse(session, src.as_ptr());
        assert_ne!(term, RSSN_NO_TERM);

        let cfg = rssn_config_new();
        assert_eq!(rssn_config_set_context(cfg, ctx), RssnStatus::Ok);
        let mut ans = RssnAnswer {
            term: RSSN_NO_TERM,
            has_value: false,
            value: 0.0,
            error: 0.0,
            reduced: false,
            iterations: 0,
        };
        assert_eq!(
            rssn_compute(session, term, cfg, &raw mut ans),
            RssnStatus::Ok
        );
        let text_ptr = rssn_term_to_string(session, ans.term);
        let text = CStr::from_ptr(text_ptr).to_str().unwrap().to_owned();
        rssn_string_free(text_ptr);
        assert!(text.contains("x + 1") || text.contains("1 + x"), "{text}");

        rssn_config_free(cfg);
        rssn_context_free(ctx);
        rssn_session_free(session);
    }
}
