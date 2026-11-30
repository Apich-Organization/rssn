//! Standard sessions share immutable setup while their units can diverge.

use std::sync::Arc;

use rssn::api::ComputeError;
use rssn::api::Config;
use rssn::api::Session;
use rssn::dim::Scale;
use rssn::dim::UnitDef;
use rssn::dim::units;
use rssn::kernel::OpError;
use rssn::kernel::signature::DimExpr;

#[test]
fn a_foreign_term_never_aliases_a_local_node_or_cached_answer() {
    let local = Session::new();
    let remote = Session::new();
    let x = local.sym("local_x");
    let y = remote.sym("remote_y");
    assert_eq!(x.id(), y.id());
    let config = Config::new();
    local.compute(x, &config).unwrap();
    let misses = local.cache_stats().answer_misses;

    assert!(matches!(
        local.call("sin", &[y]),
        Err(ComputeError::ForeignTerm { .. })
    ));
    assert!(matches!(
        local.compute(y, &config),
        Err(ComputeError::ForeignTerm { expected, got }) if expected == remote.id() && got == local.id()
    ));
    let batch = local.compute_all(&[y, x, y], &config);
    let [
        Err(ComputeError::ForeignTerm { .. }),
        Ok(answer),
        Err(ComputeError::ForeignTerm { .. }),
    ] = batch.as_slice()
    else {
        panic!("unexpected mixed-session batch: {batch:?}");
    };
    assert_eq!(answer.term, x);
    assert_eq!(local.cache_stats().answer_misses, misses);
    assert_eq!(local.cache_stats().answer_hits, 1);

    assert!(matches!(
        local.value_of(y),
        Err(OpError::ForeignTerm { .. })
    ));
    assert!(local.explain(y).is_none());
    let handle = local.handle(y);
    assert!(matches!(
        local.term_ref(handle),
        Err(OpError::ForeignTerm { .. })
    ));
    assert_eq!(remote.term_ref(handle).unwrap(), y);
}

#[test]
#[should_panic(expected = "terms belong to different sessions")]
fn infallible_arithmetic_rejects_terms_from_two_sessions() {
    let left = Session::new();
    let right = Session::new();
    let _ = left.sym("x") + right.sym("y");
}

#[test]
fn standard_templates_refresh_for_global_units_and_keep_forks_local() {
    let session = Session::new();
    let initial = session.manifest();
    let threaded = std::thread::spawn(|| Session::new().manifest())
        .join()
        .unwrap();
    assert!(Arc::ptr_eq(&initial, &threaded));

    let local_name = "rssn_test_fork_local_unit";
    let mut fork = session.fork();
    assert_ne!(session.id(), fork.id());
    assert!(Arc::ptr_eq(&initial, &fork.manifest()));
    fork.register_unit(UnitDef::linear(local_name, DimExpr::Dimless, Scale::one()))
        .unwrap();
    assert!(
        fork.manifest()
            .units
            .iter()
            .any(|unit| unit.name == local_name)
    );
    assert!(!initial.units.iter().any(|unit| unit.name == local_name));
    assert!(Arc::ptr_eq(&initial, &Session::new().manifest()));

    let global_name = "rssn_test_process_wide_unit";
    units::register(UnitDef::linear(global_name, DimExpr::Dimless, Scale::one())).unwrap();
    let after_registration = Session::new().manifest();
    assert!(
        after_registration
            .units
            .iter()
            .any(|unit| unit.name == global_name)
    );
    assert!(
        !after_registration
            .units
            .iter()
            .any(|unit| unit.name == local_name)
    );
    assert!(
        !session
            .manifest()
            .units
            .iter()
            .any(|unit| unit.name == global_name)
    );
    assert!(Arc::ptr_eq(&after_registration, &Session::new().manifest()));
}
