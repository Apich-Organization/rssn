//! Resident regular-grid advection, diffusion and Burgers steps.

use super::Lay;
use super::Transport;
use crate::backend::device::Device;
use crate::backend::device::DeviceError;
use crate::backend::device::KernelBuilder;
use crate::backend::device::KernelIr;
use crate::backend::device::KernelOp;
use crate::backend::device::field::ResidentFields;
use crate::backend::device::field::{
    self,
};
use crate::backend::device::stencil::Edges;
use crate::backend::device::stencil::Stencil;
use crate::backend::tape::Cmp;

fn transport_ir(
    shape: &[(usize, Edges)],
    equation: &Transport,
) -> Result<KernelIr, DeviceError> {
    let mut b = KernelBuilder::new(1, 2 * shape.len());
    let grid = Stencil::new(&mut b, shape)?;
    let center = b.push(KernelOp::Load(0, grid.row));
    let zero = b.num(0.0);
    let two = b.num(2.0);
    let twice = b.push(KernelOp::Mul(two, center));
    let advances_convection = !matches!(equation, Transport::Diffusion { .. });
    let advances_diffusion = !matches!(equation, Transport::Advection { .. });
    let nonlinear = matches!(
        equation,
        Transport::Burgers { .. } | Transport::BurgersCentral { .. }
    );
    let central = matches!(equation, Transport::BurgersCentral { .. });
    let mut diffusion = zero;
    let mut convection = zero;
    for (axis, [before, after]) in grid.neighbors.iter().copied().enumerate() {
        let lo = b.push(KernelOp::Load(0, before));
        let hi = b.push(KernelOp::Load(0, after));
        if advances_diffusion {
            let diff = b.push(KernelOp::Sub(hi, twice));
            let diff = b.push(KernelOp::Add(diff, lo));
            let coefficient = b.push(KernelOp::Param(2 * axis as u32));
            let term = b.push(KernelOp::Mul(coefficient, diff));
            diffusion = b.push(KernelOp::Add(diffusion, term));
        }
        if advances_convection {
            let coefficient = b.push(KernelOp::Param(2 * axis as u32 + 1));
            let speed = if nonlinear {
                b.push(KernelOp::Mul(coefficient, center))
            } else {
                coefficient
            };
            let derivative = if central {
                b.push(KernelOp::Sub(hi, lo))
            } else {
                let left = b.push(KernelOp::Sub(center, lo));
                let right = b.push(KernelOp::Sub(hi, center));
                let positive = b.push(KernelOp::Cmp(Cmp::Gt, speed, zero));
                b.push(KernelOp::Select(positive, left, right))
            };
            let term = b.push(KernelOp::Mul(speed, derivative));
            convection = b.push(KernelOp::Add(convection, term));
        }
    }
    let delta = b.push(KernelOp::Sub(diffusion, convection));
    let next = b.push(KernelOp::Add(center, delta));
    let value = b.push(KernelOp::Select(grid.active, next, center));
    b.finish(vec![value])
}

fn transport_weights(
    equation: &Transport,
    h: &[f64],
    dt: f64,
    max_value: f64,
) -> Option<Vec<f64>> {
    let mut weights = Vec::with_capacity(2 * h.len());
    let mut courant = 0.0;
    for (axis, &spacing) in h.iter().enumerate() {
        if !(spacing * spacing).is_normal() {
            return None;
        }
        let rate = dt / spacing;
        let diff = |coefficient: f64| coefficient * rate / spacing;
        let (diffusion, convection, upwind) = match equation {
            | Transport::Advection { velocity } => {
                (0.0, rate * velocity[axis], rate * velocity[axis].abs())
            },
            | Transport::Diffusion { alpha } => (diff(*alpha), 0.0, 0.0),
            | Transport::AdvectionDiffusion { velocity, alpha } => {
                (
                    diff(*alpha),
                    rate * velocity[axis],
                    rate * velocity[axis].abs(),
                )
            },
            | Transport::Burgers { nu } => (diff(*nu), rate, rate * max_value),
            | Transport::BurgersCentral { nu } => {
                let diffusion = diff(*nu);
                // Each off-diagonal coefficient must stay nonnegative, so the
                // initial maximum bounds the speed used by all later steps.
                if diffusion < 0.5 * rate * max_value {
                    return None;
                }
                (diffusion, 0.5 * rate, 0.0)
            },
        };
        if diffusion < 0.0 {
            return None;
        }
        courant += 2.0 * diffusion + upwind;
        weights.extend([diffusion, convection]);
    }
    (courant <= 1.0).then_some(weights)
}

#[allow(
    clippy::too_many_arguments,
    reason = "mirrors the host solver inputs and writes its requested history"
)]
pub(super) fn transport(
    l: &Lay,
    h: &[f64],
    equation: &Transport,
    initial: &[f64],
    dt: f64,
    steps: usize,
    cadence: Option<usize>,
    history: &mut Vec<Vec<f64>>,
) -> Result<bool, String> {
    let backend = crate::backend::current();
    let Some(device) = backend.compute_device() else {
        return Ok(false);
    };
    if !field::eligible(device, l.len, 1, steps) || !field::representable(device, initial) {
        return Ok(false);
    }
    let max_value = initial.iter().map(|x| x.abs()).fold(0.0, f64::max);
    let Some(weights) = transport_weights(equation, h, dt, max_value) else {
        return Ok(false);
    };
    if !field::representable(device, &weights) {
        return Ok(false);
    }
    let periodic = matches!(equation, Transport::Advection { .. });
    let edge = if periodic {
        Edges::PeriodicGhosts
    } else {
        Edges::Fixed
    };
    let shape: Vec<_> = l.n[..l.dim].iter().map(|&n| (n, edge)).collect();
    let Ok(ir) = transport_ir(&shape, equation) else {
        return Ok(false);
    };
    let Ok(mut fields) = ResidentFields::new(device, &ir, initial) else {
        return Ok(false);
    };
    if cadence.is_some() {
        history.push(initial.to_vec());
    }
    let every = cadence.unwrap_or(steps);
    let mut remaining = steps;
    while remaining != 0 {
        let count = every.min(remaining);
        // A long final-state call still gives the embedding host checkpoints.
        for start in (0..count).step_by(256) {
            crate::cancellation::checkpoint().map_err(|error| error.to_string())?;
            if fields
                .advance(&ir, &weights, (count - start).min(256))
                .is_err()
            {
                return Ok(false);
            }
        }
        let Ok(mut values) = fields.read() else {
            return Ok(false);
        };
        if !values.iter().all(|x| x.is_finite()) {
            return Ok(false);
        }
        if !periodic {
            for (row, (solved, prescribed)) in values
                .chunks_mut(l.n[0])
                .zip(initial.chunks(l.n[0]))
                .enumerate()
            {
                if l.is_interior(l.ijk(row * l.n[0] + 1)) {
                    solved[0] = prescribed[0];
                    solved[l.n[0] - 1] = prescribed[l.n[0] - 1];
                } else {
                    solved.copy_from_slice(prescribed);
                }
            }
        }
        history.push(values);
        remaining -= count;
    }
    crate::cancellation::checkpoint().map_err(|error| error.to_string())?;
    Ok(true)
}

fn wave_ir(shape: &[(usize, Edges)]) -> Result<KernelIr, DeviceError> {
    let mut b = KernelBuilder::new(2, shape.len());
    let grid = Stencil::new(&mut b, shape)?;
    let prior = b.push(KernelOp::Input(0));
    let present = b.push(KernelOp::Input(1));
    let two = b.num(2.0);
    let twice = b.push(KernelOp::Mul(two, present));
    let zero = b.num(0.0);
    let mut laplacian = zero;
    for (axis, [before, after]) in grid.neighbors.iter().copied().enumerate() {
        let lo = b.push(KernelOp::Load(1, before));
        let hi = b.push(KernelOp::Load(1, after));
        let lap = b.push(KernelOp::Sub(hi, twice));
        let lap = b.push(KernelOp::Add(lap, lo));
        let weight = b.push(KernelOp::Param(axis as u32));
        let term = b.push(KernelOp::Mul(weight, lap));
        laplacian = b.push(KernelOp::Add(laplacian, term));
    }
    let next = b.push(KernelOp::Sub(twice, prior));
    let next = b.push(KernelOp::Add(next, laplacian));
    let next = b.push(KernelOp::Select(grid.active, next, present));
    b.finish(vec![present, next])
}

pub fn wave_fields<'a>(
    device: &'a dyn Device,
    shape: &[(usize, Edges)],
    initial: [&[f64]; 2],
    weights: &[f64],
    steps: usize,
) -> Option<(KernelIr, ResidentFields<'a>)> {
    let [prior, present] = initial;
    if !field::eligible(device, present.len(), 2, steps)
        || !field::representable(device, prior)
        || !field::representable(device, present)
        || !field::representable(device, weights)
        || weights.iter().sum::<f64>() > 1.0
    {
        return None;
    }
    let ir = wave_ir(shape).ok()?;
    let mut seed = Vec::with_capacity(prior.len() + present.len());
    seed.extend_from_slice(prior);
    seed.extend_from_slice(present);
    let fields = ResidentFields::new(device, &ir, &seed).ok()?;
    Some((ir, fields))
}

pub(in crate::sim) fn wave_snapshots(
    shape: &[(usize, Edges)],
    weights: &[f64],
    steps: usize,
    history: &mut Vec<Vec<f64>>,
) -> Result<bool, String> {
    let backend = crate::backend::current();
    let Some(device) = backend.compute_device() else {
        return Ok(false);
    };
    let Some((ir, mut fields)) =
        wave_fields(device, shape, [&history[0], &history[1]], weights, steps)
    else {
        return Ok(false);
    };
    let rows = history[0].len();
    let mut output = vec![0.0; rows * 2];
    for _ in 0..steps {
        crate::cancellation::checkpoint().map_err(|error| error.to_string())?;
        if fields
            .advance(&ir, weights, 1)
            .and_then(|()| fields.read_into(&mut output))
            .is_err()
            || !output[rows..].iter().all(|x| x.is_finite())
        {
            return Ok(false);
        }
        history.push(output[rows..].to_vec());
    }
    crate::cancellation::checkpoint().map_err(|error| error.to_string())?;
    Ok(true)
}

#[cfg(all(test, feature = "gpu-wgpu"))]
#[allow(
    clippy::unwrap_used,
    clippy::expect_used,
    reason = "test setup requires a valid fixture"
)]
mod tests {
    use super::*;
    use crate::backend::device::DeviceBackend;
    use crate::backend::{
        self,
    };
    use crate::sim::dimensional::advance_transport_nd;
    use crate::sim::dimensional::solve_transport_sampled_nd;
    use std::sync::Arc;

    #[test]
    fn gpu_dimensional_transport_matches_snapshots_and_frozen_or_periodic_edges() {
        let devices = crate::backend::device::gpu::probe();
        let Some(device) = devices.first() else {
            eprintln!("no wgpu adapter; skipping dimensional transport test");
            return;
        };
        let gpu = Arc::new(DeviceBackend::new(device.clone()));
        let dims = [193, 97];
        let h = [0.25, 0.5];
        let dt = 0.05;
        let steps = 7;
        let l = super::super::lay(&dims, &h).unwrap();
        let initial = (0..l.len)
            .map(|p| (p as f64 * 0.07).sin())
            .collect::<Vec<_>>();
        let equations = [
            Transport::Advection {
                velocity: vec![0.7, -0.4],
            },
            Transport::Diffusion { alpha: 0.15 },
            Transport::AdvectionDiffusion {
                velocity: vec![0.7, -0.4],
                alpha: 0.08,
            },
            Transport::Burgers { nu: 0.03 },
            Transport::BurgersCentral { nu: 0.3 },
        ];
        for equation in equations {
            let expected = backend::with_backend(backend::named("cpu").unwrap(), || {
                solve_transport_sampled_nd(&initial, &dims, &h, &equation, dt, steps, 3).unwrap()
            });
            let mut actual = Vec::new();
            backend::with_backend(gpu.clone(), || {
                assert!(
                    transport(&l, &h, &equation, &initial, dt, steps, Some(3), &mut actual)
                        .unwrap()
                );
                let final_only =
                    advance_transport_nd(&initial, &dims, &h, &equation, dt, steps).unwrap();
                assert_eq!(final_only, actual[3]);
            });
            assert_eq!(actual.len(), expected.len());
            for (step, (output, reference)) in actual.iter().zip(expected).enumerate() {
                assert!(
                    output
                        .iter()
                        .zip(&reference)
                        .all(|(x, y)| (x - y).abs() < 2e-11)
                );
                if step > 0 && !matches!(equation, Transport::Advection { .. }) {
                    for (index, &x) in output.iter().enumerate() {
                        if !l.is_interior(l.ijk(index)) {
                            assert_eq!(x.to_bits(), initial[index].to_bits());
                        }
                    }
                }
            }
        }

        // The legacy 1D entry keeps the user's initial face values for the
        // first Taylor step, then applies homogeneous Dirichlet boundaries.
        let mut displacement = initial[..16_385].to_vec();
        displacement[0] = -0.25;
        displacement[16_384] = 0.5;
        let velocity = vec![0.0; displacement.len()];
        let solve = || {
            crate::sim::classical::solve_wave_equation_1d(
                &displacement,
                &velocity,
                1.0,
                0.25,
                dt,
                steps,
            )
            .unwrap()
        };
        let host = backend::with_backend(backend::named("cpu").unwrap(), solve);
        backend::with_backend(gpu, || {
            let shape = [(displacement.len(), Edges::Fixed)];
            let mut resident = host[..2].to_vec();
            assert!(
                wave_snapshots(&shape, &[(dt * dt) / 0.0625], steps - 1, &mut resident).unwrap()
            );
            let actual = solve();
            assert_eq!(actual, resident);
            assert_eq!(actual[0], displacement);
            for (step, (actual, expected)) in actual.iter().zip(&host).enumerate() {
                assert!(
                    actual
                        .iter()
                        .zip(expected)
                        .all(|(x, y)| (x - y).abs() < 2e-11)
                );
                if step > 0 {
                    assert_eq!(actual[0].to_bits(), 0);
                    assert_eq!(actual[16_384].to_bits(), 0);
                }
            }
        });
        println!(
            "gpu dimensional transport test device: {}",
            device.info().name
        );
    }
}
