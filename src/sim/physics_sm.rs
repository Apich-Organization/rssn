//! Spectral methods.
//!
//! # Spectral methods (Fourier advection–diffusion)
//!
//! | Equation | 1D | 2D | 3D | Boundary conditions | Time stepping |
//! |---|---|---|---|---|---|
//! | advection–diffusion | yes | yes | yes | periodic | explicit Euler in the spectral domain |
//!
//! The Forward Euler FFT paths accept odd and even sizes. Higher-order integrators (ETDRK4),
//! dealiasing, spectral Helmholtz solves and Chebyshev collocation for
//! bounded domains with Dirichlet/Neumann/Robin faces are in
//! [`crate::sim::spectral`]; split-step Fourier Schrödinger/GPE solvers are in
//! [`crate::sim::split_step`].

use num_complex::Complex;
use rayon::prelude::*;
use serde::Deserialize;
use serde::Serialize;

use crate::kernels::par::for_each_mut;
use crate::kernels::reuse::fft_scratch_for;
use crate::kernels::transforms::fft;
use crate::kernels::transforms::ifft;

/// Performs a 2D FFT by applying 1D FFT along rows and then columns.
#[expect(
    clippy::ptr_arg,
    reason = "The established Rust API is callable through a function pointer taking a mutable vector"
)]
pub fn fft2d(
    data: &mut Vec<Complex<f64>>,
    width: usize,
    height: usize,
) {
    if data.len() == width.saturating_mul(height) {
        crate::kernels::fft::transform_axes_in_place(
            data,
            &[height, width],
            &[0, 1],
            false,
            crate::kernels::fft::Norm::Backward,
        );
    }
}

/// Performs a 2D IFFT.
#[expect(
    clippy::ptr_arg,
    reason = "The established Rust API is callable through a function pointer taking a mutable vector"
)]
pub fn ifft2d(
    data: &mut Vec<Complex<f64>>,
    width: usize,
    height: usize,
) {
    if data.len() == width.saturating_mul(height) {
        crate::kernels::fft::transform_axes_in_place(
            data,
            &[height, width],
            &[0, 1],
            true,
            crate::kernels::fft::Norm::Backward,
        );
    }
}

/// Creates a 1D wavenumber grid for FFT.
pub(crate) fn create_k_grid(
    n: usize,
    dx: f64,
) -> Vec<f64> {
    let dk = 2.0 * std::f64::consts::PI / (n as f64 * dx);

    // Odd transforms have one more nonnegative bin; in particular n=1
    // contains only the zero mode. Every transform coefficient needs a bin.
    let nonnegative = n.div_ceil(2);
    (0..n)
        .map(|i| {
            if i < nonnegative {
                i as f64 * dk
            } else {
                -(n as f64 - i as f64) * dk
            }
        })
        .collect()
}

/// Solves the 1D advection-diffusion equation (`u_t` + c*`u_x` = D*`u_xx`) using a Fourier spectral method.
#[must_use]
pub fn solve_advection_diffusion_1d(
    initial_condition: &[f64],
    dx: f64,
    c: f64,
    d: f64,
    dt: f64,
    steps: usize,
) -> Vec<f64> {
    let n = initial_condition.len();

    let k = create_k_grid(n, dx);

    let mut u_hat: Vec<Complex<f64>> = initial_condition
        .iter()
        .map(|&v| Complex::new(v, 0.0))
        .collect();

    fft(&mut u_hat);

    let parallel = crate::execution::should_split(n, 4096);
    for _ in 0..steps {
        let update = |(i, val): (usize, &mut Complex<f64>)| {
            let ki = k[i];

            let advection_term = Complex::new(0.0, -c * ki);

            let diffusion_term = Complex::new(-d * ki * ki, 0.0);

            let rhs = (advection_term + diffusion_term) * *val;

            *val += rhs * dt;
        };
        if parallel {
            u_hat.par_iter_mut().enumerate().for_each(update);
        } else {
            u_hat.iter_mut().enumerate().for_each(update);
        }
    }

    ifft(&mut u_hat);

    u_hat.into_iter().map(|v| v.re).collect()
}

/// Example scenario for the 1D spectral solver.
#[must_use]
pub fn simulate_1d_advection_diffusion_scenario() -> Vec<f64> {
    const N: usize = 128;

    const L: f64 = 2.0 * std::f64::consts::PI;

    let dx = L / N as f64;

    let x: Vec<f64> = (0..N).map(|i| i as f64 * dx).collect();

    let initial_condition: Vec<f64> = x
        .iter()
        .map(|&v| (-(v - L / 2.0).powi(2) / 0.5).exp())
        .collect();

    solve_advection_diffusion_1d(&initial_condition, dx, 1.0, 0.01, 0.01, 200)
}

/// Configuration for 2D advection-diffusion simulation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AdvectionDiffusionConfig {
    /// Number of grid points along the x-axis.
    pub width: usize,
    /// Number of grid points along the y-axis.
    pub height: usize,
    /// Grid spacing along the x-axis.
    pub dx: f64,
    /// Grid spacing along the y-axis.
    pub dy: f64,
    /// Advection velocity vector (u, v).
    pub c: (f64, f64),
    /// Diffusion coefficient.
    pub d: f64,
    /// Time step size.
    pub dt: f64,
    /// Number of simulation steps.
    pub steps: usize,
}

/// Solves the 2D advection-diffusion equation using a Fourier spectral method.
#[must_use]
pub fn solve_advection_diffusion_2d(
    initial_condition: &[f64],
    config: &AdvectionDiffusionConfig,
) -> Vec<f64> {
    let kx = create_k_grid(config.width, config.dx);

    let ky = create_k_grid(config.height, config.dy);

    let mut u_hat: Vec<Complex<f64>> = initial_condition
        .iter()
        .map(|&v| Complex::new(v, 0.0))
        .collect();

    fft2d(&mut u_hat, config.width, config.height);

    let parallel = crate::execution::should_split(u_hat.len(), 4096);
    for _ in 0..config.steps {
        let update = |(idx, val): (usize, &mut Complex<f64>)| {
            let i = idx % config.width;

            let j = idx / config.width;

            let kxi = kx[i];

            let kyj = ky[j];

            let advection_term = Complex::new(0.0, (-config.c.0).mul_add(kxi, -(config.c.1 * kyj)));

            let diffusion_term = Complex::new(-config.d * kxi.mul_add(kxi, kyj * kyj), 0.0);

            let rhs = (advection_term + diffusion_term) * *val;

            *val += rhs * config.dt;
        };
        if parallel {
            u_hat.par_iter_mut().enumerate().for_each(update);
        } else {
            u_hat.iter_mut().enumerate().for_each(update);
        }
    }

    ifft2d(&mut u_hat, config.width, config.height);

    u_hat.into_iter().map(|v| v.re).collect()
}

/// Example scenario for the 2D spectrclsal solver.
#[must_use]
pub fn simulate_2d_advection_diffusion_scenario() -> Vec<f64> {
    const WIDTH: usize = 64;

    const HEIGHT: usize = 64;

    const L: f64 = 2.0 * std::f64::consts::PI;

    const NU: f64 = 0.01;

    const U: f64 = 0.5;

    const V: f64 = 0.5;

    const DT: f64 = 0.001;

    const STEPS: usize = 100;

    let dx = L / WIDTH as f64;

    let dy = L / HEIGHT as f64;

    let config = AdvectionDiffusionConfig {
        width: WIDTH,
        height: HEIGHT,
        dx,
        dy,
        c: (U, V),
        d: NU,
        dt: DT,
        steps: STEPS,
    };

    let mut initial_condition = vec![0.0; WIDTH * HEIGHT];

    for j in 0..HEIGHT {
        for i in 0..WIDTH {
            let x = i as f64 * dx;

            let y = j as f64 * dy;

            let val = (-(y - L / 2.0).mul_add(y - L / 2.0, (x - L / 2.0).powi(2)) / 0.5).exp();

            initial_condition[j * WIDTH + i] = val;
        }
    }

    solve_advection_diffusion_2d(&initial_condition, &config)
}

/// Performs a 3D FFT.
#[expect(
    clippy::ptr_arg,
    reason = "The established Rust API is callable through a function pointer taking a mutable vector"
)]
pub fn fft3d(
    data: &mut Vec<Complex<f64>>,
    width: usize,
    height: usize,
    depth: usize,
) {
    if data.len() == depth.saturating_mul(height).saturating_mul(width) {
        crate::kernels::fft::transform_axes_in_place(
            data,
            &[depth, height, width],
            &[0, 1, 2],
            false,
            crate::kernels::fft::Norm::Backward,
        );
    }
}

/// Performs a 3D IFFT.
#[expect(
    clippy::ptr_arg,
    reason = "The established Rust API is callable through a function pointer taking a mutable vector"
)]
pub fn ifft3d(
    data: &mut Vec<Complex<f64>>,
    width: usize,
    height: usize,
    depth: usize,
) {
    if data.len() == depth.saturating_mul(height).saturating_mul(width) {
        crate::kernels::fft::transform_axes_in_place(
            data,
            &[depth, height, width],
            &[0, 1, 2],
            true,
            crate::kernels::fft::Norm::Backward,
        );
    }
}

/// Configuration for 3D advection-diffusion simulation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AdvectionDiffusionConfig3d {
    /// Number of grid points along the x-axis.
    pub width: usize,
    /// Number of grid points along the y-axis.
    pub height: usize,
    /// Number of grid points along the z-axis.
    pub depth: usize,
    /// Grid spacing along the x-axis.
    pub dx: f64,
    /// Grid spacing along the y-axis.
    pub dy: f64,
    /// Grid spacing along the z-axis.
    pub dz: f64,
    /// Advection velocity vector (u, v, w).
    pub c: (f64, f64, f64),
    /// Diffusion coefficient.
    pub d: f64,
    /// Time step size.
    pub dt: f64,
    /// Number of simulation steps.
    pub steps: usize,
}

/// Solves the 3D advection-diffusion equation.
#[must_use]
pub fn solve_advection_diffusion_3d(
    initial_condition: &[f64],
    config: &AdvectionDiffusionConfig3d,
) -> Vec<f64> {
    let mut u_hat: Vec<Complex<f64>> = initial_condition
        .iter()
        .map(|&v| Complex::new(v, 0.0))
        .collect();

    fft3d(&mut u_hat, config.width, config.height, config.depth);
    advance_modes_3d(&mut u_hat, config);
    ifft3d(&mut u_hat, config.width, config.height, config.depth);

    u_hat.into_iter().map(|v| v.re).collect()
}

/// Advances an existing complex Fourier spectrum by the configured Euler steps.
///
/// The spectrum uses the unnormalized forward transform of [`fft3d`] and the
/// same axis order, with x varying fastest, then y, then z. [`ifft3d`]
/// divides by the grid size on returning to physical space. A zero-step
/// or zero-time-step call keeps all validated coefficients unchanged.
///
/// # Errors
/// Rejects zero or overflowing extents, mismatched shape, nonfinite data,
/// invalid spacing or periods, invalid diffusivity or time step, and
/// nonfinite computed output.
/// When a call fails, the spectrum stays unchanged.
pub fn advance_advection_diffusion_3d_modes(
    spectrum: &mut [Complex<f64>],
    config: &AdvectionDiffusionConfig3d,
) -> Result<(), String> {
    let size = config
        .width
        .checked_mul(config.height)
        .and_then(|plane| plane.checked_mul(config.depth));
    if size != Some(spectrum.len()) || spectrum.is_empty() {
        return Err("3D spectrum needs positive extents matching its length".into());
    }
    let geometry = [
        (config.width, config.dx),
        (config.height, config.dy),
        (config.depth, config.dz),
    ];
    if geometry
        .iter()
        .any(|&(n, spacing)| spacing <= 0.0 || !(n as f64 * spacing).is_finite())
        || [config.c.0, config.c.1, config.c.2, config.d, config.dt]
            .iter()
            .any(|value| !value.is_finite())
        || config.d < 0.0
        || config.dt < 0.0
        || spectrum.iter().any(|value| !value.is_finite())
    {
        return Err("invalid 3D advection-diffusion data or parameters".into());
    }
    if config.steps == 0 || config.dt == 0.0 {
        return Ok(());
    }

    let mut work = fft_scratch_for(spectrum.len());
    work.extend_from_slice(spectrum);
    advance_modes_3d(&mut work, config);
    if work.iter().any(|value| !value.is_finite()) {
        return Err("3D spectral update exceeds the finite range".into());
    }
    spectrum.copy_from_slice(&work);
    Ok(())
}

fn advance_modes_3d(
    u_hat: &mut [Complex<f64>],
    config: &AdvectionDiffusionConfig3d,
) {
    if config.steps == 0 {
        return;
    }
    let kx = create_k_grid(config.width, config.dx);
    let ky = create_k_grid(config.height, config.dy);
    let kz = create_k_grid(config.depth, config.dz);
    let plane_size = config.width * config.height;
    let grain = 4096usize.div_ceil(config.steps).max(16);
    for_each_mut(u_hat, grain, |idx, value| {
        let kxi = kx[idx % config.width];
        let kyj = ky[(idx / config.width) % config.height];
        let kzk = kz[idx / plane_size];
        let advection = Complex::new(
            0.0,
            config
                .c
                .2
                .mul_add(-kzk, (-config.c.0).mul_add(kxi, -(config.c.1 * kyj))),
        );
        let diffusion = Complex::new(
            -config.d * kzk.mul_add(kzk, kyj.mul_add(kyj, kxi.powi(2))),
            0.0,
        );
        let symbol = advection + diffusion;
        let mut mode = *value;
        for _ in 0..config.steps {
            mode += (symbol * mode) * config.dt;
        }
        *value = mode;
    });
}

/// Example scenario for the 3D spectral solver.
#[must_use]
pub fn simulate_3d_advection_diffusion_scenario() -> Vec<f64> {
    const N: usize = 16;

    const L: f64 = 2.0 * std::f64::consts::PI;

    let d = L / N as f64;

    let config = AdvectionDiffusionConfig3d {
        width: N,
        height: N,
        depth: N,
        dx: d,
        dy: d,
        dz: d,
        c: (1.0, 0.5, 0.2),
        d: 0.01,
        dt: 0.005,
        steps: 200,
    };

    let mut initial_condition = vec![0.0; N * N * N];

    for k in 0..N {
        for j in 0..N {
            for i in 0..N {
                let x = i as f64 * d;

                let y = j as f64 * d;

                let z = k as f64 * d;

                let val = (-(z - L / 2.0).mul_add(
                    z - L / 2.0,
                    (y - L / 2.0).mul_add(y - L / 2.0, (x - L / 2.0).powi(2)),
                ) / 0.5)
                    .exp();

                initial_condition[(k * N + j) * N + i] = val;
            }
        }
    }

    solve_advection_diffusion_3d(&initial_condition, &config)
}

/// Exact-in-time Fourier solution of `u_t + c·∇u = D Δu` on a periodic box of
/// 1D, 2D or 3D (power-of-two points per axis, data with `x` fastest):
/// every mode is multiplied by `exp((-i c·k - D |k|²) t)`.
///
/// # Errors
/// For sizes that are not powers of two or inconsistent data.
pub fn advection_diffusion_exact_nd(
    dims: &[usize],
    lengths: &[f64],
    initial: &[f64],
    velocity: &[f64],
    diffusivity: f64,
    t: f64,
) -> Result<Vec<f64>, String> {
    let grid = crate::sim::spectral::SpectralGrid::new(dims, lengths)?;
    let expected = grid.size();
    if initial.len() != expected || velocity.len() != dims.len() {
        return Err("inconsistent data".into());
    }
    let mut uh = grid.to_spec(initial);
    for (p, v) in uh.iter_mut().enumerate() {
        let k = grid.kvec(p);
        let ck: f64 = (0..dims.len()).map(|a| velocity[a] * k[a]).sum();
        *v *= Complex::new(-diffusivity * grid.k2(p) * t, -ck * t).exp();
    }
    Ok(grid.to_phys(&uh))
}
