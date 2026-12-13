use super::CrossError;
use super::CrossOptions;
use super::CrossStop;
use super::panel::interpolate;
use super::tt_cross;
use super::tt_cross_with_anchors;

#[test]
fn exchange_moves_the_unresolved_residual() -> Result<(), CrossError> {
    let a = vec![1.0, 0.0, 0.0, -0.9, 1.0, 0.0, 0.9, 0.9, 0.2];
    let id = interpolate::<true>(a, 3, 2, 0.0)?;
    assert_eq!(id.exchanges, 1);
    assert_eq!(id.rows, [2, 1]);
    assert_eq!(id.witness, 2);
    assert!((id.defect - 0.2 / 1.71).abs() < 1e-14);
    Ok(())
}

#[test]
fn exhaustive_failure_reveals_disconnected_support() -> Result<(), CrossError> {
    let options = CrossOptions {
        enrichment: 1,
        ..CrossOptions::default()
    };
    let report = tt_cross(
        &[3; 3],
        &options,
        |index| {
            if index == [1; 3] { 1.0 } else { 0.0 }
        },
    )?;
    assert_eq!(report.sweeps, 2);
    assert_eq!(report.stop, CrossStop::Exhaustive);
    assert_eq!(report.checked, 27);
    assert_eq!(report.violations, 0);
    Ok(())
}

#[test]
fn anchored_grid_larger_than_machine_word() -> Result<(), CrossError> {
    let anchor = [2; 32];
    let report = tt_cross_with_anchors(&[4; 32], &CrossOptions::default(), &[&anchor], |index| {
        if index == anchor { 1.0 } else { 0.0 }
    })?;
    assert_eq!(report.stop, CrossStop::Sampled);
    assert_eq!(report.anchor_checks, 1);
    assert!(
        report
            .violation_fraction_bound(0.01)
            .is_some_and(|p| p > 0.0 && p < 0.03)
    );
    let weights = [0.0, 0.0, 1.0, 0.0];
    assert!((report.train.contract_product(&[weights.as_slice(); 32])? - 1.0).abs() < 1e-12);
    Ok(())
}

#[test]
fn cap_reports_failed_validation_and_panel_envelope() -> Result<(), CrossError> {
    let options = CrossOptions {
        max_rank: 1,
        max_sweeps: 1,
        ..CrossOptions::default()
    };
    let report = tt_cross(&[2, 2], &options, |i| if i[0] == i[1] { 1.0 } else { 0.0 })?;
    assert_eq!(report.stop, CrossStop::SweepLimit);
    assert_eq!(report.capped_bonds, 1);
    assert_eq!(report.violations, 1);
    assert!(
        report
            .forward_error_estimate
            .is_some_and(|e| (e - 1.0).abs() < 1e-14)
    );
    assert!(report.violation_fraction_bound(0.05).is_none());
    Ok(())
}

#[test]
fn bad_inputs_and_budgets_are_distinct() {
    let mut options = CrossOptions::default();
    assert!(matches!(
        tt_cross_with_anchors(&[2, 2], &options, &[&[0, 2]], |_| 1.0),
        Err(CrossError::InvalidAnchor(0))
    ));
    assert!(matches!(
        tt_cross(&[3], &options, |_| f64::INFINITY),
        Err(CrossError::NonFinite(point)) if point == [0]
    ));
    options.max_evaluations = 2;
    assert!(matches!(
        tt_cross(&[3], &options, |_| 1.0),
        Err(CrossError::Budget {
            used: 0,
            needed: 3,
            ..
        })
    ));
    options.max_workspace_bytes = 16;
    assert!(matches!(
        tt_cross(&[100_000; 32], &options, |_| 1.0),
        Err(CrossError::Workspace { .. })
    ));
}
