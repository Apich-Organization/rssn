//! Automated proving, PolySign SOS/CAD, branch refinement, and TPK-certified
//! operator interchange integrated into RSSN's default compute pipeline.
//!
//! Run with `cargo run --example automated_proving_and_interchange` or
//! `bazel run //:example -- automated_proving_and_interchange`.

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
use rssn::deduction::prove_sparse_poly_sign;
use rssn::deduction::refine_for_branch;
use rssn::deduction::try_case_merge;
use rssn::graph::Facts;
use rssn::graph::Graph;
use rssn::graph::op::core;
use rssn::prelude::Config;

fn q(n: i64) -> Rational {
    Rational::from_integer(n.into())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let s = Session::new();

    // 1. Default CERG-TPK fusion in Session::compute:
    //    (a) Automatic SOS positivity unlocks abs(x^2 + 1) -> x^2 + 1.
    let real_x = Config::new().assume("x", Facts::REAL);
    let abs_out = s.compute(s.parse("abs(x^2 + 1)")?, &real_x)?;
    println!("abs(x^2 + 1) with x: Real      = {}", abs_out.term);
    assert!(!abs_out.term.to_string().contains("abs("));

    //    (b) Automatic Schwarz symmetry cancels mixed partials when K is C2.
    let smooth_ctx = Context::default()
        .with_real("x")
        .with_real("y")
        .assuming_predicate(Predicate::Custom {
            name: Arc::from("C2Binary"),
            args: vec![Arc::from("K")],
        });
    let mixed = s.parse("diff(diff(K(x, y), y), x) - diff(diff(K(x, y), x), y)")?;
    let schwarz_out = s.compute(mixed, &Config::new().with_deduction(smooth_ctx.clone()))?;
    println!("mixed partial diff under C2(K) = {}", schwarz_out.term);
    assert_eq!(schwarz_out.term.to_string().trim(), "0");

    //    (c) Equal-arm conditional collapses automatically.
    let ite_out = s.compute(
        s.parse("exact_ite(gt(x, 0), y + 1, 1 + y)")?,
        &Config::new(),
    )?;
    println!("exact_ite(x > 0, y+1, 1+y)     = {}", ite_out.term);
    assert!(!ite_out.term.to_string().contains("exact_ite"));

    // 2. Nonlinear polynomial proving via PolySign (SOS + CAD + counterexamples).
    let sos_terms = vec![(vec![(0, 4)], q(1)), (vec![(1, 2)], q(2)), (vec![], q(1))];
    let witness =
        prove_sparse_poly_sign(&sos_terms, 2, &[], Relation::Gt).map_err(|d| format!("{d:?}"))?;
    println!("SOS witness for x^4 + 2*y^2 + 1 > 0: {witness:?}");
    assert!(matches!(witness, PolySignWitness::Sos { .. }));

    let false_poly = vec![(vec![(0, 2)], q(1)), (vec![], q(-1))];
    let refuted = prove_sparse_poly_sign(&false_poly, 1, &[], Relation::Gt)
        .expect_err("x^2 - 1 > 0 must be refuted");
    println!(
        "Refuted x^2 - 1 > 0 counterexample: {:?}",
        refuted.counterexample
    );
    assert!(refuted.counterexample.is_some());

    // 3. Operator commutativity certificates verified by the Trusted Proof Kernel (TPK).
    let analytic_ctx = Context::default()
        .with_real("t")
        .with_real("x")
        .assuming_predicate(Predicate::Analytic(AnalyticPredicate::C1Binary(Arc::from(
            "K",
        ))))
        .assuming_predicate(Predicate::Custom {
            name: Arc::from("C2Binary"),
            args: vec![Arc::from("K")],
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

    let certs = [
        OperatorCommutativityCertificate::Schwarz(
            SchwarzSymmetryCertificate::check(&analytic_ctx, "K", "t", "x")
                .map_err(|d| format!("{d:?}"))?,
        ),
        OperatorCommutativityCertificate::DominatedConvergence(
            DominatedConvergenceCertificate::check(&analytic_ctx, "f_n", "g_dom", "mu", true, true)
                .map_err(|d| format!("{d:?}"))?,
        ),
        OperatorCommutativityCertificate::MonotoneConvergence(
            MonotoneConvergenceCertificate::check(&analytic_ctx, "f_n", "mu", true)
                .map_err(|d| format!("{d:?}"))?,
        ),
        OperatorCommutativityCertificate::ImproperLeibniz(
            ImproperLeibnizCertificate::check(&analytic_ctx, "K", "t", "x", true, true)
                .map_err(|d| format!("{d:?}"))?,
        ),
    ];
    for cert in certs {
        let judgment = Judgment::from_operator_commutativity(cert, ProofSupport::default());
        assert!(matches!(
            judgment.claim,
            JudgmentClaim::OperatorCommutativity(_)
        ));
        judgment
            .verify(&analytic_ctx)
            .map_err(|d| format!("{d:?}"))?;
    }
    println!("All 4 analytic operator-commutativity certificates verified by TPK.");

    let missing = SchwarzSymmetryCertificate::check(&Context::default(), "K", "t", "x")
        .expect_err("missing C2Binary should fail");
    println!(
        "Unverified Schwarz missing premises: {:?}",
        missing.minimal_missing_premises
    );

    // 4. Scoped branch refinement, DecisionCache, and e-graph case merge.
    let x_gt_0 = Predicate::Comparison(Comparison::new(
        RealForm::symbol("x"),
        Relation::Gt,
        &RealForm::constant(q(0)),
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
    assert!(matches!(
        then_ctx.decide_predicate(&x_gt_0),
        Decision::Proven(_)
    ));

    let mut graph = Graph::default();
    let gx = graph.sym("x");
    let zero = graph.int(0);
    let cond = graph.node(core::EQ, &[gx, zero]);
    graph.assert_prop_true(cond);
    assert_eq!(
        try_case_merge(&graph, cond, gx, zero),
        CaseMergeResult::Collapsed(gx)
    );
    println!("Branch refinement, DecisionCache, and e-graph case merge succeeded.");

    Ok(())
}
