//! A selected GPU and the public 1D solver must use the same update and frame cadence.
use super::ExplicitGrid;
use super::Stencil;
use crate::sim::fdm_nd::Boundary1D;
use crate::sim::fdm_nd::Grid1D;
use crate::sim::fdm_nd::solve_advection_1d;

#[test]
#[allow(
    clippy::unwrap_used,
    clippy::expect_used,
    reason = "test setup requires a valid fixture"
)]
fn selected_gpu_advects_a_periodic_line_through_the_public_solver() {
    let Some(device) = crate::backend::device::gpu::probe().into_iter().next() else {
        return;
    };
    let grid = Grid1D { nx: 16_385, h: 0.5 };
    let initial: Vec<_> = (0..grid.nx)
        .map(|i| (i as f64 * 0.071).sin() + 1.1)
        .collect();
    let boundary = Boundary1D::periodic();
    let reference = {
        let _host = crate::backend::restrict_to_source(false);
        solve_advection_1d(grid, -0.83, 0.23, 5, &initial, &boundary).unwrap()
    };
    let shape = ExplicitGrid {
        dims: &[grid.nx],
        periodic: &[true],
        stencil: Stencil::Upwind,
        params: &[-0.83 * 0.23 / grid.h],
    };
    let dispatched = shape
        .run(&*device, &initial, 5, |v| v)
        .expect("adapter supports periodic upwind");
    let backend = std::sync::Arc::new(crate::backend::device::DeviceBackend::new(device));
    let actual = crate::backend::with_backend(backend, || {
        solve_advection_1d(grid, -0.83, 0.23, 5, &initial, &boundary)
    })
    .unwrap();
    assert_eq!(actual.len(), 6);
    for ((frame, expected), on_device) in actual.iter().zip(reference).zip(dispatched) {
        assert_eq!(frame.values, on_device);
        assert!(
            frame
                .values
                .iter()
                .zip(&expected.values)
                .all(|(x, y)| (x - y).abs() < 2e-11)
        );
    }
}
