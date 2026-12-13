//! Diagnostics and numeric witnesses at the symbolic compute boundary.

use rssn::api::ComputeError;
use rssn::api::Config;
use rssn::api::Session;
use rssn::graph::DimensionMode;
use rssn::kernel::diag::DiagKind;

#[test]
fn negative_edges_charge_only_the_final_net_flow() {
    // #270. With both source and sink arcs saturated, conservation
    // forces zero net flow across 1--2. The first path uses the edge
    // and the second must refund its cost, not earn another discount.
    let network = "list(list(0,1,list(1,0)),list(0,2,list(1,0)),list(1,2,list(1,-2)),list(1,3,list(1,1)),list(2,3,list(1,0)))";
    let session = Session::new();
    let config = Config::new().dimensions(DimensionMode::Strict);
    for kind in ["graph", "digraph"] {
        for (request, expected) in [
            (
                format!("graph_min_cost_flow({kind}(2,list(list(0,1,list(5,-1)))),0,1)"),
                "list(5, -5)",
            ),
            (
                format!("graph_min_cost_flow({kind}(4,{network}),0,3)"),
                "list(2, 1)",
            ),
            (
                format!(
                    "graph_min_cost_flow({kind}(2,list(list(0,1,list(1,-2)),list(0,1,list(2,1)))),0,1)"
                ),
                "list(3, 0)",
            ),
        ] {
            let result = session
                .compute(session.parse(&request).unwrap(), &config)
                .unwrap();
            assert!(result.reduced, "{request}");
            assert_eq!(result.term.to_string(), expected, "{request}");
            assert!(
                result.diagnostics.is_empty(),
                "{request}: {:?}",
                result.diagnostics
            );
            assert!(
                result.operator_diagnostics.is_empty(),
                "{request}: {:?}",
                result.operator_diagnostics
            );
        }
    }
}

#[test]
fn zero_degree_is_distinct_from_undefined_degree_on_batches_and_repeats() {
    // #293. The request must survive along with its domain finding.
    let session = Session::new();
    let config = Config::new();
    let cases = [
        ("degree(0,x)", None),
        ("degree(x-x,x)", None),
        ("degree(5,x)", Some(0.0)),
        ("degree(x^2,x)", Some(2.0)),
    ];
    let terms: Vec<_> = cases
        .iter()
        .map(|(src, _)| session.parse(src).unwrap())
        .collect();
    for (((src, value), term), result) in cases
        .into_iter()
        .zip(&terms)
        .zip(session.compute_all(&terms, &config))
    {
        for answer in [result.unwrap(), session.compute(*term, &config).unwrap()] {
            assert_eq!(answer.reduced, value.is_some(), "{src}");
            assert_eq!(answer.value, value, "{src}");
            if value.is_none() {
                let [finding] = answer.operator_diagnostics.as_slice() else {
                    panic!("{src}: {answer:?}")
                };
                assert_eq!(finding.op, "degree");
                assert_eq!(finding.arg, Some(0));
                assert_eq!(finding.kind, DiagKind::Domain);
                assert!(finding.message.contains("zero polynomial"));
            } else {
                assert!(answer.operator_diagnostics.is_empty(), "{src}");
            }
        }
    }
}

#[test]
fn extended_real_indeterminacies_stay_open_with_a_domain_finding() {
    // #300. Inspect both direct and embedded forms, including after
    // normalization into 0*oo and oo^0.
    let session = Session::new();
    let config = Config::new();
    for source in [
        "oo-oo",
        "oo/oo",
        "0*oo",
        "1^oo",
        "oo^0",
        "oo+(-oo)",
        "(oo-oo)+1",
        "2*(oo/oo)",
        "list(1,0*oo)",
        "limit(oo-oo,x,0)",
    ] {
        let term = session.parse(source).unwrap();
        for _ in 0..2 {
            let answer = session.compute(term, &config).unwrap();
            assert!(
                !answer.reduced && answer.value.is_none(),
                "{source}: {answer:?}"
            );
            assert!(
                answer
                    .operator_diagnostics
                    .iter()
                    .any(|d| d.kind == DiagKind::Domain && d.message.contains("indeterminate")),
                "{source}: {answer:?}"
            );
        }
    }
    for source in ["oo", "2*oo", "oo-1", "oo^2", "oo^(-1)", "1^5", "x^0"] {
        let answer = session
            .compute(session.parse(source).unwrap(), &config)
            .unwrap();
        assert!(
            answer.reduced && answer.operator_diagnostics.is_empty(),
            "{source}: {answer:?}"
        );
    }
}

#[test]
fn numeric_power_cannot_turn_an_indeterminate_infinity_into_one() {
    let session = Session::new();
    for source in ["1^oo", "oo^0"] {
        let term = session.parse(source).unwrap();
        assert!(term.eval(&[]).is_none_or(|value| !value.is_finite()));
        let answer = session.compute(term, &Config::new().numeric(1e-10));
        assert!(
            matches!(answer, Err(ComputeError::Domain(_))),
            "{source}: {answer:?}"
        );
    }
}
