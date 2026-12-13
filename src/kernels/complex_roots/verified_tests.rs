use std::sync::Arc;
use std::sync::atomic::AtomicBool;

use num_complex::Complex64 as C;

use super::count_roots_verified;
use super::isolate_root_clusters_verified;
use super::isolate_roots_verified;
use crate::execution::with_scoped_pool;
use crate::kernels::complex_ball::ComplexBall;

#[test]
fn graeffe_resolves_a_disk_without_initial_dominance() -> Result<(), String> {
    // (z - 1/2)(z + 2). After squaring the middle coefficient is -17/4.
    let p = [C::new(-1.0, 0.0), C::new(1.5, 0.0), C::ONE];
    let disk = ComplexBall {
        mid: C::ZERO,
        rad: 1.0,
    };
    assert_eq!(count_roots_verified(&p, disk, 0)?, None);
    let mut proof = count_roots_verified(&p, disk, 1)?.ok_or("missing Graeffe proof")?;
    assert_eq!((proof.count, proof.graeffe_steps), (1, 1));
    assert!(proof.verify(&p)?);
    proof.count = 2;
    assert!(!proof.verify(&p)?);
    Ok(())
}

#[test]
fn boundary_is_inconclusive_even_between_adjacent_decidable_radii() -> Result<(), String> {
    let count = |rad| {
        let disk = ComplexBall { mid: C::ZERO, rad };
        count_roots_verified(&[C::new(-1.0, 0.0), C::ONE], disk, 32).map(|p| p.map(|c| c.count))
    };
    assert_eq!(count(1.0_f64.next_down())?, Some(0));
    assert_eq!(count(1.0)?, None);
    assert_eq!(count(1.0_f64.next_up())?, Some(1));
    Ok(())
}

#[test]
fn triple_root_at_complex_center_with_subnormal_radius_and_coefficients() -> Result<(), String> {
    // (z - 1 - i)^3, scaled by the smallest binary64 subnormal.
    let r = f64::from_bits(1);
    let p = [
        C::new(f64::from_bits(2), -f64::from_bits(2)),
        C::new(0.0, f64::from_bits(6)),
        C::new(-f64::from_bits(3), -f64::from_bits(3)),
        C::new(r, 0.0),
    ];
    let disk = ComplexBall {
        mid: C::new(1.0, 1.0),
        rad: r,
    };
    let proof = count_roots_verified(&p, disk, 0)?.ok_or("missing exact Taylor proof")?;
    assert_eq!((proof.count, proof.center_multiplicity), (3, 3));
    assert!(proof.verify(&p)?);
    Ok(())
}

#[test]
fn merged_double_root_is_counted_but_never_reported_as_simple() -> Result<(), String> {
    // (z - 1)^2 (z + 2)
    let p = [C::new(2.0, 0.0), C::new(-3.0, 0.0), C::ZERO, C::ONE];
    let mut cover = isolate_root_clusters_verified(&p, 128, 1e-8)?;
    assert_eq!(cover.unresolved, 0);
    assert!(cover.verify(&p)?);
    let repeated = *cover
        .clusters
        .iter()
        .find(|c| c.count == 2)
        .ok_or("double root missing")?;
    assert_eq!(repeated.center_multiplicity, 2);
    assert_eq!(repeated.disk.mid, C::ONE);
    let simple = isolate_roots_verified(&p, 1e-8);
    assert_eq!(simple.len(), 1);
    assert!(simple.iter().all(|disk| disk.contains(C::new(-2.0, 0.0))));
    cover.clusters.push(repeated);
    assert!(!cover.verify(&p)?);
    Ok(())
}

#[test]
fn cluster_order_is_reproducible_across_worker_budgets() -> Result<(), String> {
    let mut p = vec![C::new(-1.0, 0.0)];
    p.resize(64, C::ZERO);
    p.push(C::ONE);
    let solve = |threads| {
        with_scoped_pool(Some(threads), || {
            isolate_root_clusters_verified(&p, 16, 1e-9)
        })
    };
    let serial = solve(1)?;
    assert_eq!(serial.unresolved, 0);
    assert_eq!(serial.clusters.len(), 64);
    assert_eq!(serial, solve(4)?);
    let _guard = crate::cancellation::install(Arc::new(AtomicBool::new(true)));
    assert!(isolate_root_clusters_verified(&p, 16, 1e-9).is_err());
    Ok(())
}
