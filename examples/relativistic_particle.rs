//! Recover a known worldline in a null crossed electromagnetic field.

use rssn::sim::relativistic_particle::ConstantLorentzField;
use rssn::sim::relativistic_particle::OrbitError;

fn main() -> Result<(), OrbitError> {
    let field = ConstantLorentzField::new([1.0, 0.0, 0.0], [0.0, 0.0, 1.0])?;
    let proper_time = 8.0_f64;
    let observer_time = proper_time + proper_time.powi(3) / 6.0;
    let step = field.observer_step([0.0; 3], observer_time)?;

    let exact = [proper_time.powi(2) / 2.0, -proper_time.powi(3) / 6.0, 0.0];
    let error = step
        .displacement
        .into_iter()
        .zip(exact)
        .map(|(computed, reference)| (computed - reference).abs())
        .fold(0.0, f64::max);
    println!(
        "observer time {:.6} s, proper time {:.6} s",
        step.observer_time, step.proper_time
    );
    println!(
        "displacement / c {:?} s, maximum absolute error {error:.3e} s",
        step.displacement
    );
    assert!(error < 1e-10);
    Ok(())
}
