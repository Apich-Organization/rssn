//! Replay must reject forged sections before unchecked indexing or linking.

use super::Cx;
use super::MonodromyError;
use super::PolyTerm;
use super::TubeCycle;
use super::TubeError;
use super::TubeStep;
use super::certify_path;
use super::certify_permutation;
use super::replay_cycle;
use super::replay_path;
use super::replay_permutation;

fn roots_of_unity(degree: u32) -> Vec<Vec<PolyTerm>> {
    vec![vec![
        PolyTerm {
            coef: 1.0,
            exps: vec![degree],
        },
        PolyTerm {
            coef: -1.0,
            exps: vec![0],
        },
    ]]
}

#[test]
fn continuous_lift_rejects_malformed_steps() -> Result<(), TubeError> {
    let system = roots_of_unity(1);
    let vertices = [Cx::new(0.125, 0.0), Cx::ZERO];
    let (path, endpoint) = certify_path(&system, 0x9e37, 0, &vertices, 1024)?;
    assert_eq!(replay_path(&system, 0x9e37, 0, &vertices, &path)?, endpoint);
    let mutations: [fn(&mut TubeStep); 8] = [
        |s| s.middle.clear(),
        |s| s.end.push(Cx::ZERO),
        |s| s.radii.truncate(1),
        |s| s.radii[0] = f64::INFINITY,
        |s| s.radii[0] = 0.0,
        |s| s.end[0] = Cx::new(f64::MAX, f64::MAX),
        |s| s.edge = usize::MAX,
        |s| s.fraction = f64::NAN,
    ];
    for mutate in mutations {
        let mut forged = path.clone();
        mutate(&mut forged.steps[0]);
        assert!(replay_path(&system, 0x9e37, 0, &vertices, &forged).is_err());
    }
    let mut truncated = path.clone();
    truncated.steps.pop();
    assert!(replay_path(&system, 0x9e37, 0, &vertices, &truncated).is_err());
    let oversized = TubeCycle {
        turns: usize::MAX,
        path,
    };
    assert!(replay_cycle(&system, 0x9e37, 0, 0.125, &oversized).is_err());
    Ok(())
}

#[test]
fn closed_backtrack_proves_identity_and_rejects_swapped_labels() -> Result<(), MonodromyError> {
    let system = roots_of_unity(2);
    let vertices = [Cx::new(0.125, 0.0), Cx::ZERO];
    let mut proof = certify_permutation(&system, 0x9e37, &vertices, 1024)?;
    replay_permutation(&system, 0x9e37, &vertices, &proof)?;
    assert_eq!(proof.cycles()?, vec![vec![0], vec![1]]);
    proof.images.swap(0, 1);
    assert!(matches!(
        replay_permutation(&system, 0x9e37, &vertices, &proof),
        Err(MonodromyError::Unmatched(_))
    ));
    proof.images[0] = usize::MAX;
    assert_eq!(proof.cycles(), Err(MonodromyError::NotPermutation(0)));
    Ok(())
}
