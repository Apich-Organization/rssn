//! Unit tests for CERG Graph Kernel & Unified Micro-Formal TPK.

use std::sync::Arc;

use num_rational::BigRational;

use super::Arity;
use super::EqualitySupport;
use super::Extractor;
use super::Facts;
use super::Graph;
use super::OpDescriptor;
use super::SizeCost;
use super::scoped_pattern::ScopedPattern;
use crate::backend::tape::Interval;
use crate::deduction::Comparison;
use crate::deduction::Context;
use crate::deduction::FloatClasses;
use crate::deduction::FloatTransferWitness;
use crate::deduction::Judgment;
use crate::deduction::JudgmentClaim;
use crate::deduction::PolySignChecker;
use crate::deduction::ProofDiagnostic;
use crate::deduction::ProofSupport;
use crate::deduction::RealForm;
use crate::deduction::Relation;
use crate::deduction::prove_poly_sign;
use crate::graph::facts::IntervalEncloseChecker;
use crate::graph::schedule::Budget;
use crate::graph::schedule::Engine;
use crate::graph::schedule::Saturate;
use crate::rules::solve::qe_poly::MPoly;

#[test]
fn slotted_binder_native_eclasses_merge_alpha_equivalent_terms() {
    let mut g = Graph::new();
    let lambda = g
        .ops_mut()
        .register(OpDescriptor::new("lambda", Arity::Fixed(2)).binder(0, 0b10))
        .expect("register lambda");

    let lx = g.parse("lambda(x, x + 1)").expect("lx");
    let ly = g.parse("lambda(y, y + 1)").expect("ly");
    // Structural alpha-equivalence merges lambda(x, x + 1) and lambda(y, y + 1)
    // directly in the e-graph!
    assert!(g.same(lx, ly));
    assert_eq!(
        g.slot_signature(g.find(lx)).free,
        Vec::<crate::graph::SymbolId>::new()
    );

    let z = g.sym("z");
    let lz = g.parse("lambda(x, x + z)").expect("lz");
    let z_sym = g.as_symbol(z).expect("z sym");
    assert_eq!(g.free_slots(g.find(lz)), &[z_sym]);

    // E-class-native ScopedPattern matching across e-graph unions inside a binder.
    let _f = g
        .ops_mut()
        .register(OpDescriptor::new("f", Arity::Fixed(1)))
        .expect("f");
    let h = g
        .ops_mut()
        .register(OpDescriptor::new("h", Arity::Fixed(1)))
        .expect("h");
    let fx = g.parse("f(x)").expect("fx");
    let hx = g.parse("h(x)").expect("hx");
    g.union(fx, hx);
    g.rebuild();

    let lam_fx = g.parse("lambda(x, f(x))").expect("lam_fx");
    let pattern = ScopedPattern::Node(
        lambda,
        vec![
            ScopedPattern::Declaration,
            ScopedPattern::Node(h, vec![ScopedPattern::Bound(0)]),
        ],
    );
    assert!(pattern.search(&g, g.find(lam_fx), 128).is_some());
}

#[test]
fn prop_cograph_unlocks_conditional_rewrites() {
    let mut g = Graph::new();
    let abs_op = g
        .ops_mut()
        .register(OpDescriptor::new("my_abs", Arity::Fixed(1)))
        .expect("my_abs");
    let gt_op = g
        .ops_mut()
        .register(OpDescriptor::new("gt", Arity::Fixed(2)))
        .expect("gt");

    let rs = super::rule::RuleSet::new("test_cograph", |inst| {
        inst.rewrites(
            super::rule::Tier::Normalize,
            &["my_abs_pos: my_abs(?a) => ?a if positive(?a)"],
        )
    });
    let engine = Engine::install(&mut g, &[rs]).expect("install");

    let x = g.sym("x");
    let zero = g.num(0.into());
    let prop = g.node(gt_op, &[x, zero]);
    let abs_x = g.node(abs_op, &[x]);
    let env = super::rule::Env::default();

    // Before gt(x, 0) merges into True, the rewrite must NOT fire.
    let _ = engine.run(&mut g, &[abs_x, prop], &env, &Saturate, &Budget::default());
    assert!(!g.same(abs_x, x));

    // Merge gt(x, 0) into the canonical True e-class; rewrite unlocks automatically!
    g.assert_prop_true(prop);
    g.rebuild();
    let _ = engine.run(&mut g, &[abs_x, prop], &env, &Saturate, &Budget::default());
    assert!(g.same(abs_x, x));
}

#[test]
fn persistent_justification_dag_deduplicates_and_preserves_judgment_support() {
    let mut g = Graph::new();
    let a = g.sym("a");
    let b = g.sym("b");
    let fa = g.parse("f(a)").unwrap();
    let fb = g.parse("f(b)").unwrap();

    g.begin_proof_trace();
    let eq = Comparison::new(RealForm::symbol("a"), Relation::Eq, &RealForm::symbol("b"));
    let ctx = Context::default().assuming(eq.clone());
    let cert = ctx.prove(&eq).expect("prove");
    let support = ctx.check_with_support(&eq, &cert).expect("support");

    let eq_support = EqualitySupport::from(support);
    assert!(g.union_certified_judgment(a, b, 77, eq_support.clone()));
    let count_after_first = g.justification_count();
    // Re-recording the same JudgmentId deduplicates in the justification DAG.
    g.union_certified_judgment(a, b, 77, eq_support);
    assert_eq!(g.justification_count(), count_after_first);

    g.record_congruence(fa, fb);
    let extracted = g
        .certified_proof_support(fa, fb)
        .expect("certified support");
    assert_eq!(extracted.premises.uses().len(), 1);
}

#[test]
fn dag_aware_cse_extraction_prefers_shared_subexpressions() {
    let mut g = Graph::new();
    let pair = g
        .ops_mut()
        .register(OpDescriptor::new("pair", Arity::Fixed(2)))
        .expect("pair");
    let heavy = g
        .ops_mut()
        .register(OpDescriptor::new("heavy_op", Arity::Fixed(1)).cost(4))
        .expect("heavy_op");
    let alt = g
        .ops_mut()
        .register(OpDescriptor::new("alt_op", Arity::Fixed(1)).cost(7))
        .expect("alt_op");

    let x = g.sym("x");
    let s = g.node(heavy, &[x]);
    let t = g.node(alt, &[x]);
    g.union(s, t);
    g.rebuild();

    let shared_pair = g.node(pair, &[s, s]);
    let dag_ext = Extractor::new_dag(&g, &[shared_pair], &SizeCost);
    let dag_cost = dag_ext
        .dag_cost(&g, shared_pair, &SizeCost)
        .expect("dag cost");
    let tree_ext = Extractor::new(&g, &[shared_pair], &SizeCost);
    let tree_cost = tree_ext.cost(&g, shared_pair).expect("tree cost");
    // DAG-aware CSE cost strictly beats tree-additive cost when a subterm is shared.
    assert!(
        dag_cost < tree_cost,
        "dag_cost={dag_cost} vs tree_cost={tree_cost}"
    );
}

#[test]
fn poly_sign_checker_verifies_nonlinear_inequalities() {
    // x^2 + y^2 >= 0 via SOS witness.
    let x = MPoly::variable(0);
    let y = MPoly::variable(1);
    let x2 = x.mul(&x, usize::MAX).unwrap();
    let y2 = y.mul(&y, usize::MAX).unwrap();
    let x2_plus_y2 = x2.add(&y2);
    let sos = prove_poly_sign(&x2_plus_y2, 2, &[], Relation::Ge).expect("x^2 + y^2 >= 0");
    assert!(PolySignChecker::verify(&sos, &x2_plus_y2, &[], Relation::Ge).is_ok());

    // x^2 + y^2 > 0 under x > 0 via CAD sample-cell witness.
    let cad = prove_poly_sign(&x2_plus_y2, 2, &[(x.clone(), Relation::Gt)], Relation::Gt)
        .expect("x^2 + y^2 > 0 when x > 0");
    assert!(
        PolySignChecker::verify(
            &cad,
            &x2_plus_y2,
            &[(x.clone(), Relation::Gt)],
            Relation::Gt
        )
        .is_ok()
    );

    // x^2 - 1 > 0 fails with a structured counterexample!
    let one = MPoly::constant(BigRational::from_integer(1.into()));
    let x2_minus_1 = x.mul(&x, usize::MAX).unwrap().sub(&one);
    let diag: ProofDiagnostic =
        prove_poly_sign(&x2_minus_1, 1, &[], Relation::Gt).expect_err("must fail");
    assert!(diag.counterexample.is_some());
}

#[test]
fn tan_and_atan2_interval_facts_and_periodic_trig_reduction() {
    let mut g = Graph::new();
    assert!(Engine::install(&mut g, &crate::rules::standard()).is_ok());

    // tan(1/4) > 0
    let tan_pos = g.parse("tan(1/4)").expect("tan(1/4)");
    assert!(g.facts(tan_pos).has(Facts::POSITIVE));

    // Periodic range reduction beyond 2*pi: tan(100*pi + 1/4) > 0
    let tan_large = g.parse("tan(100 * pi + 1/4)").expect("tan large");
    assert!(g.facts(tan_large).has(Facts::POSITIVE));

    // atan2(1, x) over x in [-1, 1] is strictly positive even though x straddles 0!
    let x = g.sym("x");
    let x_sym = g.as_symbol(x).expect("x sym");
    let one = g.num(1.into());
    let atan2_op = g.ops().lookup("atan2").expect("atan2 op");
    let atan2_pos = g.node(atan2_op, &[one, x]);
    let facts =
        IntervalEncloseChecker::sign(&g, atan2_pos, &[(x_sym, Interval { lo: -1.0, hi: 1.0 })]);
    assert!(facts.has(Facts::POSITIVE));

    // atan2(-1, x) over x in [-1, 1] is strictly negative!
    let neg_one = g.num((-1).into());
    let atan2_neg = g.node(atan2_op, &[neg_one, x]);
    let neg_facts =
        IntervalEncloseChecker::sign(&g, atan2_neg, &[(x_sym, Interval { lo: -1.0, hi: 1.0 })]);
    assert!(neg_facts.has(Facts::NEGATIVE));
}

#[test]
fn unified_judgment_composition() {
    let eq = Comparison::new(RealForm::symbol("a"), Relation::Eq, &RealForm::symbol("a"));
    let ctx = Context::default().with_real("a");
    let cert = ctx.prove(&eq).expect("prove");
    let j1 = Arc::new(Judgment::from_scalar(
        eq.into(),
        cert,
        ProofSupport::default(),
    ));
    let j2 = Arc::new(Judgment::from_float_transfer(
        FloatTransferWitness::new("a", FloatClasses::FINITE),
        ProofSupport::default(),
    ));
    let composed = Judgment::compose(
        "scalar_and_float",
        vec![j1, j2],
        JudgmentClaim::Compound("a is real and finite".to_owned()),
    );
    assert!(composed.verify(&ctx).is_ok());
}

#[test]
fn tpk_groebner_cad_and_summation_certificates_verify_and_reject_tampering() {
    use crate::deduction::CadQuantifier;
    use crate::deduction::GroebnerCertificate;
    use crate::deduction::MonomialOrder;
    use crate::rules::calculus::gosper_certify_ratio;
    use crate::rules::poly::groebner::GroebnerLimits;
    use crate::rules::solve::qe_cad::certify_decide;
    use num_traits::One;
    use num_traits::Zero;

    let ctx = Context::default();

    // 1. Groebner basis certificate inside TPK.
    let x = MPoly::variable(0);
    let y = MPoly::variable(1);
    let f1 = x.mul(&x, 64).expect("x^2").sub(&y);
    let f2 = x.sub(&y);
    let gb_cert = GroebnerCertificate::from_generators(
        2,
        MonomialOrder::GradedRevLex,
        vec![f1, f2],
        GroebnerLimits::default(),
    )
    .expect("groebner cert");
    let mut bad_gb = gb_cert.clone();
    if let Some(ref mut m) = bad_gb.cofactor_matrix {
        m.clear();
    }
    let j_gb = Judgment::from_groebner(gb_cert, ProofSupport::default());
    assert!(j_gb.verify(&ctx).is_ok());
    let j_gb_bad = Judgment::from_groebner(bad_gb, ProofSupport::default());
    assert!(j_gb_bad.verify(&ctx).is_err());

    // 2. CAD decision certificate inside TPK.
    let one_poly = MPoly::constant(BigRational::one());
    let circle_plus_one = x
        .mul(&x, 64)
        .expect("x^2")
        .add(&y.mul(&y, 64).expect("y^2"))
        .add(&one_poly);
    let cad_cert = certify_decide(&[circle_plus_one], 2, CadQuantifier::Forall, &|signs| {
        signs == [1]
    })
    .expect("cad cert");
    let mut bad_cad = cad_cert.clone();
    bad_cad.cells.clear();
    let j_cad = Judgment::from_cad(cad_cert, ProofSupport::default());
    assert!(j_cad.verify(&ctx).is_ok());
    let j_cad_bad = Judgment::from_cad(bad_cad, ProofSupport::default());
    assert!(j_cad_bad.verify(&ctx).is_err());

    // 3. Summation (Gosper identity) certificate inside TPK.
    // Ratio r(k) = (k + 1) / k corresponds to t_k = k, which is summable.
    let k_poly = vec![BigRational::zero(), BigRational::one()];
    let kp1_poly = vec![BigRational::one(), BigRational::one()];
    let sum_cert = gosper_certify_ratio(&kp1_poly, &k_poly).expect("gosper cert");
    let mut bad_sum = sum_cert.clone();
    if let crate::deduction::SummationCertificate::GosperIdentity { ref mut x, .. } = bad_sum {
        x.push(BigRational::one());
    }
    let j_sum = Judgment::from_summation("sum k", sum_cert, ProofSupport::default());
    assert!(j_sum.verify(&ctx).is_ok());
    let j_sum_bad = Judgment::from_summation("tampered", bad_sum, ProofSupport::default());
    assert!(j_sum_bad.verify(&ctx).is_err());
}
