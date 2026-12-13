//! Source signatures and replay evidence must survive embedding in the manifest.
use std::collections::BTreeMap;

use rssn::kernel::Signature;
use rssn::kernel::SignatureSource;
use serde::Deserialize;

#[derive(Deserialize)]
struct Overlay {
    ops: BTreeMap<String, Vec<Signature>>,
}

#[test]
fn shipped_evidence_matches_the_manifest_in_both_directions() {
    let source: rssn::kernel::sort::WitnessedTable =
        serde_json::from_str(include_str!("../signatures.witnessed.json"))
            .expect("source witnesses");
    assert_eq!(&source, rssn::kernel::sort::shipped());
    let session = rssn::Session::new();
    let manifest = session.manifest();
    let mut remaining = source.ops;
    for op in manifest
        .ops
        .iter()
        .filter(|op| op.signature_source == SignatureSource::Witnessed)
    {
        let entries = remaining
            .remove(&op.name)
            .unwrap_or_else(|| panic!("missing evidence for {}", op.name));
        assert!(!entries.is_empty(), "empty evidence for {}", op.name);
        for entry in &entries {
            assert!(
                !entry.witnesses.is_empty(),
                "unreplayed signature for {}",
                op.name
            );
            let exported = if entry.refines {
                &op.refinements
            } else {
                &op.overloads
            };
            assert!(
                exported.contains(&entry.signature),
                "discarded signature for {}",
                op.name
            );
        }
        let expected = entries
            .iter()
            .flat_map(|entry| &entry.witnesses)
            .map(|w| (&w.input, &w.output));
        let actual = op.witnesses.iter().map(|w| (&w.input, &w.output));
        assert!(actual.eq(expected), "witness drift for {}", op.name);
    }
    assert!(
        remaining.is_empty(),
        "obsolete witness entries: {:?}",
        remaining.keys()
    );
}

#[test]
fn source_overlay_matches_the_embedded_manifest() {
    let source: Overlay = serde_json::from_str(include_str!("../signatures.overlay.json"))
        .expect("source overlay must contain valid signatures");
    assert!(
        !source.ops.is_empty(),
        "the reviewed overlay must not disappear"
    );
    let session = rssn::Session::new();
    let manifest = session.manifest();
    for (name, signatures) in source.ops {
        assert!(!signatures.is_empty(), "empty overlay for {name}");
        let op = manifest
            .ops
            .iter()
            .find(|op| op.name == name)
            .unwrap_or_else(|| panic!("overlay operator {name} is not registered"));
        assert_eq!(op.signature_source, SignatureSource::Overlay, "{name}");
        assert_eq!(op.overloads, signatures, "{name}");
        assert!(
            op.witnesses.is_empty() && op.refinements.is_empty(),
            "superseded evidence for {name}"
        );
    }
}

#[test]
fn reviewed_shapes_cover_sparse_graph_and_symbolic_results() {
    use rssn::kernel::TypeExpr;
    use rssn::kernel::infer::term;
    use rssn::kernel::sort::coherent;

    let source: Overlay = serde_json::from_str(include_str!("../signatures.overlay.json"))
        .expect("reviewed signatures must decode");
    let ops = source.ops;
    for (name, signatures) in &ops {
        // A nullary constant can have both a scalar and a symbolic
        // interpretation. The caller selects the result representation.
        if signatures
            .iter()
            .all(|sig| sig.params.is_empty() && sig.variadic.is_none())
        {
            continue;
        }
        for (index, signature) in signatures.iter().enumerate() {
            assert!(
                coherent(&signatures[..index], signature),
                "{name} overload {index}"
            );
        }
    }
    for (name, minimum) in [
        ("hyperpfq", 2),
        ("root_of", 3),
        ("chebyshev_series", 2),
        ("hill_eigen", 11),
        ("hill_mode", 12),
        ("sl_eigen", 17),
        ("sl_mode", 18),
        ("sl_weight", 17),
        ("sl_density", 18),
        ("sl_mfun_re", 18),
        ("sl_mfun_im", 18),
    ] {
        let signatures = &ops[name];
        assert!(
            !signatures.iter().any(|sig| sig.accepts_arity(minimum - 1)),
            "{name}"
        );
        assert!(
            signatures.iter().any(|sig| sig.accepts_arity(minimum)),
            "{name}"
        );
    }
    for name in ["matmul", "madd", "dsolve"] {
        for signature in &ops[name] {
            assert!(!signature.accepts_arity(0));
            assert!(!signature.accepts_arity(1));
            assert!(signature.accepts_arity(2));
            assert!(signature.accepts_arity(5));
        }
    }
    for name in [
        "pdsolve",
        "solve_pde",
        "solve_pde_by_characteristics",
        "solve_pde_by_separation_of_variables",
        "solve_pde_by_greens_function",
        "solve_with_fourier_transform",
        "solve_heat_equation",
        "solve_wave_equation",
        "solve_laplace_equation",
        "solve_poisson_equation",
        "solve_helmholtz_equation",
        "solve_schrodinger_equation",
        "solve_klein_gordon_equation",
        "solve_burgers_equation",
        "solve_second_order_pde",
    ] {
        assert_eq!(ops[name], ops["pdsolve"]);
        for n in 0..=4 {
            assert_eq!(
                ops[name].iter().any(|sig| sig.accepts_arity(n)),
                (2..=3).contains(&n)
            );
        }
    }
    assert!(ops["mv_add"].iter().all(|sig| !sig.accepts_arity(0)));
    let matrix = term().tensor(2_u64);
    assert_eq!(ops["exp_map"][1].params, [matrix.clone(), TypeExpr::Int]);
    assert_eq!(ops["exp_map"][1].ret, matrix);
    assert_eq!(ops["eigenvals"][0].ret, term().tensor(1_u64));
    for (name, allowed) in [
        ("exp_map", [1, 2]),
        ("lie_bracket", [2, 3]),
        ("groebner", [2, 3]),
        ("knuth_bendix", [2, 3]),
        ("sc_wedge", [2, 4]),
        ("lorenz", [0, 3]),
        ("crystallographic_restriction", [1, 2]),
        ("cubical_betti", [1, 2]),
        ("cubical_euler_characteristic", [1, 2]),
        ("molecule_decomposition", [1, 2]),
        ("molecule_spectroscopy", [1, 2]),
        ("molecule_symmetry_operations", [1, 2]),
        ("molecule_vibrations", [1, 2]),
        ("molecule_vibrations_table", [1, 2]),
        ("molecule_point_group", [1, 2]),
    ] {
        let signatures = &ops[name];
        assert!(
            signatures
                .iter()
                .all(|sig| { sig.variadic.is_none() && allowed.contains(&sig.params.len()) }),
            "{name}"
        );
        for arity in allowed {
            assert!(
                signatures.iter().any(|sig| sig.params.len() == arity),
                "{name}"
            );
        }
    }
    let numeric_pair = TypeExpr::Float.tensor(1_u64);
    assert_eq!(
        ops["pooled_t_test"][0].params,
        [numeric_pair.clone(), numeric_pair.clone()]
    );
    assert_eq!(ops["pooled_t_test"][0].ret, numeric_pair);
    for name in ["cnf", "dnf"] {
        assert_eq!(ops[name], ops["nnf"]);
    }
    assert!(
        ops["gamma"]
            .iter()
            .any(|sig| { sig.params == [TypeExpr::Float] && sig.ret == TypeExpr::Float })
    );
    assert_eq!(ops["adjoint_group"][0].ret, TypeExpr::Real.tensor(2_u64));
    assert_eq!(ops["nnz"], ops["sp_nnz"]);
    assert_eq!(ops["nnz"][0].ret, TypeExpr::Int);
    assert_eq!(ops["graph_canonical_form"], ops["graph_canonical_labeling"]);
    for kind in ["graph", "digraph"] {
        let graph = ops["graph_canonical_form"]
            .iter()
            .find(|sig| sig.params == [TypeExpr::Opaque(kind.into())])
            .expect("both directed and undirected graphs");
        assert_eq!(
            graph.ret,
            TypeExpr::Record(vec![
                ("_0".into(), TypeExpr::Int.tensor(1_u64)),
                ("_1".into(), TypeExpr::Int.tensor(2_u64))
            ])
        );
    }
    assert!(
        ops["mode"].iter().all(|sig| sig.ret == term()),
        "ties can return None"
    );
    assert!(ops["poly_eval"].iter().all(|sig| {
        sig.params.len() == 1
            && sig
                .variadic
                .as_ref()
                .is_some_and(|v| v.elem == sig.params[0] && v.min == 0)
    }));
}

#[test]
fn sparse_replays_have_reviewed_domain_signatures() {
    use rssn::kernel::TypeExpr::Bool;
    use rssn::kernel::TypeExpr::Float;
    use rssn::kernel::TypeExpr::Int;
    use rssn::kernel::TypeExpr::Opaque;
    use rssn::kernel::TypeExpr::Real;
    use rssn::kernel::infer::term;

    let source: Overlay = serde_json::from_str(include_str!("../signatures.overlay.json"))
        .expect("reviewed signatures must decode");
    let ops = source.ops;
    let vector = || Int.tensor(1_u64);
    for name in ["ln", "lgamma"] {
        assert!(ops["exp"].iter().all(|sig| ops[name].contains(sig)));
        assert!(
            ops[name]
                .iter()
                .any(|sig| sig.params == [Float] && sig.ret == Float)
        );
    }
    for name in ["gfx_add", "gfx_sub", "gfx_mul"] {
        assert_eq!(ops[name], ops["gfx_div"]);
    }
    let power = &ops["gfx_pow"][0];
    assert_eq!(power.params, [vector(), Int, vector(), Int]);
    assert_eq!(power.ret, vector());
    for (name, ret) in [("rs_check", Bool), ("rs_error_count", Int)] {
        assert_eq!(ops[name][0].params, [vector(), Int]);
        assert_eq!(ops[name][0].ret, ret);
    }
    for kind in ["graph", "digraph"] {
        assert!(ops["graph_shortest_path_unweighted"].iter().any(|sig| {
            sig.params == [Opaque(kind.into()), Int] && sig.ret == Int.tensor(2_u64)
        }));
    }
    let moran = &ops["moran_dimension"][0];
    assert_eq!(moran.params, [Real.tensor(1_u64)]);
    assert_eq!(moran.ret, Float);
    let presentation = &ops["fp_group"][0];
    assert_eq!(
        presentation.params,
        [term().tensor(1_u64), term().tensor(1_u64)]
    );
    assert_eq!(presentation.ret, Opaque("group".into()));
    assert!(ops["fp_group"].iter().any(|sig| {
        sig.params
            == [
                rssn::kernel::TypeExpr::Symbol.tensor(1_u64),
                term().tensor(1_u64).tensor(1_u64),
            ]
            && sig.ret == Opaque("group".into())
    }));
}
