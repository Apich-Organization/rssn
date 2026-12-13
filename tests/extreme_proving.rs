//! Extreme automated proving, interchange, branch reasoning, and PolySign tests.

use std::sync::Arc;

use rssn::Session;
use rssn::deduction::AnalyticPredicate;
use rssn::deduction::BranchDecision;
use rssn::deduction::CaseMergeResult;
use rssn::deduction::Comparison;
use rssn::deduction::Context;
use rssn::deduction::Decision;
use rssn::deduction::DominatedConvergenceCertificate;
use rssn::deduction::ImproperLeibnizCertificate;
use rssn::deduction::Judgment;
use rssn::deduction::JudgmentClaim;
use rssn::deduction::MonotoneConvergenceCertificate;
use rssn::deduction::OperatorCommutativityCertificate;
use rssn::deduction::PolySignWitness;
use rssn::deduction::Predicate;
use rssn::deduction::ProofSupport;
use rssn::deduction::Rational;
use rssn::deduction::RealForm;
use rssn::deduction::Relation;
use rssn::deduction::SchwarzSymmetryCertificate;
use rssn::deduction::decide_branch;
use rssn::deduction::lift_piecewise_unary;
use rssn::deduction::prove_sparse_poly_sign;
use rssn::deduction::refine_for_branch;
use rssn::deduction::try_case_merge;
use rssn::graph::Graph;
use rssn::graph::op::core;
use rssn::prelude::Config;

fn q(n: i64) -> Rational {
    Rational::from_integer(n.into())
}

#[test]
fn poly_sign_sos_constant_cad_and_counterexample() {
    // 1. Diagonal SOS: x^4 + 2*y^2 + 1 > 0 for all real (x, y).
    let sos_terms = vec![(vec![(0, 4)], q(1)), (vec![(1, 2)], q(2)), (vec![], q(1))];
    let w = prove_sparse_poly_sign(&sos_terms, 2, &[], Relation::Gt).expect("SOS > 0");
    assert!(matches!(w, PolySignWitness::Sos { .. }));

    // 2. O(1) constant fast path: -5 < 0.
    let const_neg = vec![(vec![], q(-5))];
    let w_const =
        prove_sparse_poly_sign(&const_neg, 1, &[], Relation::Lt).expect("constant -5 < 0");
    assert!(matches!(w_const, PolySignWitness::CadCells { .. }));

    // 3. CAD non-negativity: (x - 1)^2 = x^2 - 2x + 1 >= 0.
    let sq_terms = vec![(vec![(0, 2)], q(1)), (vec![(0, 1)], q(-2)), (vec![], q(1))];
    prove_sparse_poly_sign(&sq_terms, 1, &[], Relation::Ge).expect("(x - 1)^2 >= 0");

    // 4. Conditional CAD: assuming x > 0, x^2 + x > 0.
    let cond_poly = vec![(vec![(0, 2)], q(1)), (vec![(0, 1)], q(1))];
    let x_pos = vec![(vec![(0, 1)], q(1))];
    prove_sparse_poly_sign(&cond_poly, 1, &[(x_pos, Relation::Gt)], Relation::Gt)
        .expect("x > 0 => x^2 + x > 0");

    // 5. Refuted inequality: x^2 - 1 > 0 produces structured counterexample.
    let false_poly = vec![(vec![(0, 2)], q(1)), (vec![], q(-1))];
    let err = prove_sparse_poly_sign(&false_poly, 1, &[], Relation::Gt)
        .expect_err("x^2 - 1 > 0 must fail");
    assert!(err.counterexample.is_some());
}

#[test]
fn operator_commutativity_certificates_and_tpk_verification() {
    let f_name: Arc<str> = Arc::from("K");
    let ctx = Context::default()
        .with_real("t")
        .with_real("x")
        .assuming_predicate(Predicate::Analytic(AnalyticPredicate::C1Binary(
            Arc::clone(&f_name),
        )))
        .assuming_predicate(Predicate::Custom {
            name: Arc::from("LinearOperator"),
            args: vec![Arc::from("integral"), Arc::from("c")],
        })
        .assuming_predicate(Predicate::Custom {
            name: Arc::from("DominatedLimitFirst"),
            args: vec![Arc::from("f_n"), Arc::from("g_dom"), Arc::from("mu")],
        })
        .assuming_predicate(Predicate::Custom {
            name: Arc::from("MonotoneIntegrableLimitFirst"),
            args: vec![Arc::from("f_n"), Arc::from("mu")],
        })
        .assuming_predicate(Predicate::Custom {
            name: Arc::from("UniformLeibnizFirst"),
            args: vec![Arc::from("K")],
        })
        .assuming_predicate(Predicate::Analytic(AnalyticPredicate::MeasurableBinary(
            Arc::from("f_n"),
        )))
        .assuming_predicate(Predicate::Analytic(
            AnalyticPredicate::AbsolutelyIntegrableBinary(Arc::from("g_dom")),
        ))
        .assuming_predicate(Predicate::Analytic(AnalyticPredicate::NonnegativeBinary(
            Arc::from("f_n"),
        )));

    assert!(SchwarzSymmetryCertificate::check(&ctx, "K", "t", "x").is_err());
    let ctx = ctx.assuming_predicate(Predicate::Custom {
        name: Arc::from("C2Binary"),
        args: vec![Arc::clone(&f_name)],
    });
    let schwarz = SchwarzSymmetryCertificate::check(&ctx, "K", "t", "x").expect("Schwarz");
    let dct = DominatedConvergenceCertificate::check(&ctx, "f_n", "g_dom", "mu", true, true)
        .expect("DCT");
    let mct = MonotoneConvergenceCertificate::check(&ctx, "f_n", "mu", true).expect("MCT");
    let leibniz =
        ImproperLeibnizCertificate::check(&ctx, "K", "t", "x", true, true).expect("Leibniz");

    for cert in [
        OperatorCommutativityCertificate::Schwarz(schwarz),
        OperatorCommutativityCertificate::DominatedConvergence(dct),
        OperatorCommutativityCertificate::MonotoneConvergence(mct),
        OperatorCommutativityCertificate::ImproperLeibniz(leibniz),
        OperatorCommutativityCertificate::Linearity {
            operator: "integral".to_owned(),
            scalar: "c".to_owned(),
        },
    ] {
        let j = Judgment::from_operator_commutativity(cert, ProofSupport::default());
        assert!(matches!(j.claim, JudgmentClaim::OperatorCommutativity(_)));
        j.verify(&ctx).expect("TPK verification");
    }

    // Missing premise yields actionable diagnostic.
    let diag = SchwarzSymmetryCertificate::check(&Context::default(), "K", "t", "x")
        .expect_err("missing C2Binary should fail");
    assert!(!diag.minimal_missing_premises.is_empty());

    // Same-variable Schwarz fails.
    let same_var = SchwarzSymmetryCertificate::check(&ctx, "K", "t", "t")
        .expect_err("same variable must fail");
    assert!(same_var.counterexample.is_some());
}

#[test]
fn branch_refinement_case_merge_and_decision_cache() {
    let x_gt_0 = Predicate::Comparison(Comparison::new(
        RealForm::symbol("x"),
        Relation::Gt,
        &RealForm::constant(q(0)),
    ));
    let x_gt_1 = Predicate::Comparison(Comparison::new(
        RealForm::symbol("x"),
        Relation::Gt,
        &RealForm::constant(q(1)),
    ));

    let base = Context::default().with_real("x");
    assert!(matches!(
        decide_branch(&base, &x_gt_0),
        BranchDecision::Undecided(_)
    ));

    let then_ctx = refine_for_branch(&base, &x_gt_0, true);
    assert!(matches!(
        decide_branch(&then_ctx, &x_gt_0),
        BranchDecision::ProvenTrue(_)
    ));
    // Repeated query exercises Context DecisionCache.
    assert!(matches!(
        then_ctx.decide_predicate(&x_gt_0),
        Decision::Proven(_)
    ));
    assert!(matches!(
        then_ctx.decide_predicate(&x_gt_0),
        Decision::Proven(_)
    ));

    // Cache invalidates on child scope refinement.
    let deeper = refine_for_branch(&then_ctx, &x_gt_1, true);
    assert!(matches!(
        deeper.decide_predicate(&x_gt_1),
        Decision::Proven(_)
    ));

    // E-graph case-merge & piecewise unary lifting.
    let mut graph = Graph::default();
    let x = graph.sym("x");
    let zero = graph.int(0);
    let one = graph.int(1);
    let cond = graph.node(core::EQ, &[x, zero]);
    assert_eq!(
        try_case_merge(&graph, cond, one, one),
        CaseMergeResult::Collapsed(one)
    );
    graph.assert_prop_true(cond);
    assert_eq!(
        try_case_merge(&graph, cond, x, zero),
        CaseMergeResult::Collapsed(x)
    );

    // Piecewise lifting when `ite` & unary op are registered.
    let _ = lift_piecewise_unary(&mut graph, "neg", cond, x, zero);
}

#[test]
fn conditional_elementary_simplification_sanity() {
    let s = Session::new();
    let e = s.parse("atan(1) + atan(1/1)").expect("parse");
    let out = s.compute(e, &Config::new()).expect("compute");
    let text = out.term.to_string();
    assert!(
        text.contains("pi") || text.contains("1.5707"),
        "unexpected atan(1) + atan(1) output: {text}"
    );
}

#[test]
fn default_compute_sos_unlocks_conditional_rewrites() {
    let s = Session::new();
    let cfg = Config::new().assume("x", rssn::graph::Facts::REAL);
    let e = s.parse("abs(x^2 + 1)").expect("parse");
    let out = s.compute(e, &cfg).expect("compute");
    let text = out.term.to_string();
    assert!(
        !text.contains("abs("),
        "expected SOS POSITIVE fact to simplify abs(x^2 + 1) automatically, got `{text}`"
    );
}

#[test]
fn default_compute_schwarz_symmetry_cancels_mixed_partials() {
    let ctx = Context::default()
        .with_real("x")
        .with_real("y")
        .assuming_predicate(Predicate::Custom {
            name: Arc::from("C2Binary"),
            args: vec![Arc::from("K")],
        });
    let s = Session::new();
    let cfg = Config::new().with_deduction(ctx);
    let e = s
        .parse("diff(diff(K(x, y), y), x) - diff(diff(K(x, y), x), y)")
        .expect("parse");
    let out = s.compute(e, &cfg).expect("compute");
    assert_eq!(
        out.term.to_string().trim(),
        "0",
        "expected SchwarzSymmetry kernel to cancel mixed partials automatically"
    );
}

#[test]
fn default_compute_exact_ite_collapses_on_equal_arms() {
    let s = Session::new();
    let e = s.parse("exact_ite(gt(x, 0), y + 1, 1 + y)").expect("parse");
    let out = s.compute(e, &Config::new()).expect("compute");
    let text = out.term.to_string();
    assert!(
        !text.contains("exact_ite"),
        "expected Conditional + try_case_merge to collapse equal arms, got `{text}`"
    );
}
