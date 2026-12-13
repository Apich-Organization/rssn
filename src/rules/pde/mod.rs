//! Partial differential equations.
//!
//! `pdsolve(equation, u(x, t))` asks for the solution of a PDE for the
//! undetermined function `u`; derivatives are written as for ordinary
//! equations, `diff(u(x, t), t)`, `diff(diff(u(x, t), x), x)`. A third
//! argument is a list of conditions:
//!
//! * `u(x, 0) = f`, `u(0, t) = 0`, `u(L, t) = g(t)` — values on a coordinate
//!   line (initial or Dirichlet boundary conditions);
//! * `at(diff(u(x, t), t), t, 0) = g`, `at(diff(u(x, t), x), x, 0) = 0` —
//!   values of a derivative there (initial velocity, Neumann conditions);
//! * `at(diff(u(x, t), x), x, L) + h*u(L, t) = 0` (or `... = -h*u(L, t)`) —
//!   Robin conditions, `u(0, t) = u(L, t)` — periodicity;
//! * `at(diff(diff(u(x, t), x), x), x, 0) = 0` next to `u(0, t) = 0` (and
//!   `u_xxx = 0` next to `u_x = 0`) — the extra conditions of simply
//!   supported (sliding) edges when the equation has fourth derivatives.
//!
//! The answer is `u(x, t) = ...`: a closed form when one exists (checked by
//! substitution where it contains no arbitrary functions), an integral
//! representation (Green's functions, heat kernels, Kirchhoff's formula)
//! that the integration kernels evaluate further when they can, or a
//! series `sum(..., n, 1, oo)` (one nested `sum` per dimension) whose
//! coefficients are computed in closed form. When the data is a finite
//! combination of eigenfunctions the series is replaced by the finite sum.
//! For a *system* `pdsolve(list(eq1, eq2), list(u(x, t), v(x, t))[,
//! conditions])` the answer is `list(u(x, t) = ..., v(x, t) = ...)`.
//!
//! The time variable of an evolution equation is `t` if it is an argument
//! of `u`, otherwise the last argument.
//!
//! # Coverage
//!
//! Every cell is a standard closed form or series and is tested (see
//! `dimension_tests`). `D`, `N`, `R`, `P` stand for Dirichlet, Neumann,
//! Robin and periodic conditions; "images" is the method of images, "series"
//! an eigenfunction expansion (`expansion` below), "Duhamel" the time
//! integral of the solution for impulsive forcing.
//!
//! | equation | domain | dimensions | method |
//! |---|---|---|---|
//! | heat / diffusion, drift, reaction, source | whole space | 1, 2, 3 | heat kernel (gauge `exp(αx + βt)` for drift and reaction), Duhamel |
//! | | half-space, quadrant, octant (`x_j > 0`, any subset) | 1, 2, 3 | images (`K(x - s) ∓ K(x + s)` per axis); D or N data on one face (Dirichlet kernel `x_n/(t-τ) K`, Neumann `-2D K`); constant data: similarity solution `erfc(x/2√(Dt))` |
//! | | box `[a, b]^d`, D/N/R/P in every combination per axis; drift on D, N and R axes | 1, 2, 3 | expansion (the gauge `e^{αx}` turns N/R ends into R ends with shifted coefficients; Robin conditions of the wrong sign contribute a zero or a negative mode `sl_neg_root`); sources by Duhamel; boundary data as boundary forcing (Green's second identity) |
//! | | disk, ball (also without axial symmetry: `P_l^m(cos θ) cos/sin mφ`), cylinder; D/N/R at `r = R` | 1, 2, 3 | expansion in `J_n(j_{n,m} r/R)` (cylinder times axial modes), `sin(κr)/r` and `r^{-1/2} J_{l+1/2}` for balls; Fourier–Bessel and Fourier–Legendre coefficients of polynomial data in closed form |
//! | | annulus, spherical shell; D/N/R on both circles | 2, 3 | expansion in the cross-products `F = A J_ν(kr) - B Y_ν(kr)` with `k = annulus_root(..)`; shells with `l = 0` as intervals for `r u` |
//! | | outside a ball, radial data; `u(oo, t) = 0` | 3 | `v = r u` on the half-line `r > R` (images, similarity solution) |
//! | | `a x² u_xx + b x u_x + …` on `[x₀, x₁]` (Euler–Cauchy), `(1 - x²) u_xx - 2 x u_x` on `[-1, 1]` (Legendre), `u_xx + u_x/x` in any variable name | 1 | `x = e^s` to constant coefficients; Legendre modes `P_n`; the radial solver by structure |
//! | wave `u_tt = c² Δu` | whole space | 1, 2, 3 | d'Alembert; Poisson's formula (Hadamard descent from 3D); Kirchhoff; sources by Duhamel |
//! | | half-space (`x_j > 0`, D or N, any subset) | 1, 2, 3 | odd/even extension of data and source |
//! | | box, disk, annulus, cylinder, ball, shell | 1, 2, 3 | expansion (`cos(ωt)`, `sin(ωt)/ω`, Duhamel for time-dependent sources, zero modes) |
//! | Klein–Gordon, telegraph (`a u_tt + b u_t + e u`) | whole line | 1 | Riemann's formula with `J_0`, `J_1` (`I_0`, `I_1` for the telegraph equation) after `u = e^{-γt} w`; plane-wave integral without data |
//! | | whole plane, whole space | 2, 3 | descent from three dimensions: `t M[h](ct) ∓ m t² ∫_0^1 τ² M[h](cτt) Z_1(m t √(1-τ²))/√(1-τ²) dτ` (space), `t M_w[h](ct)` with the weight `cos (cosh)(m t √(1-ρ²))` (plane), `∂_t` for displacement data, after `u = e^{-γt} w`; homogeneous equations |
//! | | box, disk, annulus, cylinder, ball | 1, 2, 3 | expansion (`T'' + 2γ T' + (ω² ) T`, closed form for under- and over-damped modes) |
//! | Schrödinger `i u_t = -Δ u + V₀ u` | whole space, half-space | 1, 2, 3 | propagator (complex diffusivity in the heat formulas), images |
//! | | box, disk, ball | 1, 2, 3 | expansion with `exp(-i s t)` |
//! | Laplace, Poisson, Helmholtz | whole space | 1, 2, 3 | free-space Green's function |
//! | | half-space, quadrant, octant | 1, 2, 3 | images; Poisson kernel `Γ(d/2)/π^{d/2} x_n/\|x - y\|^d` for D data (Laplace); single layer `2G` for N data |
//! | | rectangle, box | 2, 3 | one data face (Dirichlet, Neumann or Robin data, any homogeneous opposite face): `sinh`/`cosh` profile closed form; any faces, sources, N/R/mixed: expansion with boundary forcing |
//! | | disk, ball (also without axial symmetry), ring | 2, 3 | harmonic series `Σ (r/R)^n(...)`, `Σ A_l (r/R)^l P_l^m(cos θ) cos mφ`, D/N/R data (profile `r^n` normalised by `p ρ(R) + q ρ'(R)`), finite data on rings; polynomial sources by a particular solution; Bessel expansion otherwise |
//! | | outside a disk or ball; `u(oo, ·) = c` | 2, 3 | decaying harmonics `r^{-n}`, `r^{-(l+1)}`; Helmholtz with `k² > 0`: outgoing Hankel functions (Sommerfeld condition, elementary `e^{ikr}/r Σ …` for balls), `k² < 0`: `K_ν` |
//! | | cylinder | 3 | expansion in `J_0(j_{0,m} r) × sin(kz)` |
//! | biharmonic, beam `u_tt + k u_xxxx` | box | 1, 2 | expansion (the symbol `Σ c_α Π (-λ_j)^{α_j/2}` is generic in the even operator), simply supported / sliding edges |
//! | advection `a·∇u + c u = f` | whole space | any | characteristics, invariants `a_j x_l - a_l x_j` |
//! | hyperbolic and parabolic *systems* with constant matrices | any domain of the scalar solvers | 1, 2, 3 | simultaneous diagonalisation `P^{-1} A_α P = diag`, scalar solution, `U = P W` |
//! | first-order systems without distinct eigenvalues (Jordan chains) | whole space with sources; bounded domains for derivative-free couplings and homogeneous boundary values | 1, 2, 3 | common Jordan basis, `w_a = Σ_j q_j(t, ∂) S_{a+j}` with polynomial `q_j` in `t`; sources by Duhamel with `(t - τ)^k` expanded into scalar solves with sources `τ^l s` |
//! | `a(x) u_xx + b(x) u_x + c(x) u` with smooth `a, b, c` | interval, Dirichlet / Neumann / Robin with zero values | 1 | numeric Sturm–Liouville operators `sl_eigen`, `sl_mode`, `sl_weight` (Prüfer shooting on Chebyshev samples of `p = exp ∫ b/a`, `w = p/a`, `q = -p c/a`), expansion with integral coefficients |
//! | | `x < 0` Euler–Cauchy, several Euler variables | 1, 2 | `x = ± e^s` per variable, recursively |
//! | heat on the half-line with Robin condition; Neumann with drift | half-line | 1 | heat kernel with the Robin image `-κ e^{κ(x+s)+κ²Dτ} erfc(…)` |
//! | | outside a ball, Robin / Neumann / Dirichlet, radial | 3 | `v = r u` on the half-line with Robin number `p/q - 1/R` |
//! | | outside a disk, radial, homogeneous D / N / R | 2 | Weber's transform: `∫ k e^{-Dk²t} Φ_k(r) ∫ ρ f Φ_k dρ /(A²+B²) dk` with cylinder functions `Φ_k` |
//! | massive and damped waves | whole space with sources | 1, 2, 3 | Duhamel with the velocity-data kernels (Riemann `J_0`/`I_0`, descent) |
//! | | disk, ball: Robin conditions with `h + ν < 0` | 2, 3 | extra mode `I_ν(κ r)` (`bessel_neg_root`), `r^ν` for `h + ν = 0`; Robin intervals with two negative modes (`sl_neg_root_n`) |
//! | | odd powers in Fourier–Bessel moments | 2 | closed by Struve functions `struve_h` (`struve_l` is provided for completeness) |
//!
//! Further coverage added with the completion layer:
//!
//! | equation | domain | dimensions | method |
//! |---|---|---|---|
//! | `κ (a u_xx + b u_x) + c u` with `a` of degree ≤ 2, `b` of degree ≤ 1 | line, half-line, interval between the roots of `a` (Hermite, Laguerre, Jacobi type; no boundary conditions, regularity) | 1 | monic eigenpolynomials from the downward recurrence (`λ_n = a₂n(n-1) + b₁n`, degree ≤ 10), weight `p/a`, polynomial data |
//! | annulus, Robin ends of the wrong sign | disk annulus, shell | 2, 3 | extra modes `C_K I_ν(κr) - C_I K_ν(κr)` (`annulus_neg_root`, counted by sign changes) |
//! | wave equation, Neumann / Robin condition | half-line, outside a ball (radial) | 1, 3 | `w = v_x + ρ v` solves the Dirichlet problem (odd d'Alembert), `v = -∫_x^∞ e^{ρ(s-x)} w ds` (data vanishing at infinity) |
//! | any constant-coefficient evolution `a₂ u_tt + a₁ u_t + Σ c_α ∂^α u = 0` | whole space, homogeneous | 1, 2, 3 | Fourier transform, `û = û₀ e^{-Pt/a₁}` or `e^{-at}[û₀(cosh βt + (a/β) sinh βt) + û₁ sinh(βt)/β]`, answer as the inverse-transform integral (tested in 1D: beam, linearised `KdV`) |
//! | Laplace's equation | inside / outside a ball, arbitrary Dirichlet data `g(θ, φ)` | 3 | spherical-harmonic coefficients by Gauss–Legendre × trapezoid quadrature at solve time (degree 20), numeric coefficients, closed `P_l^m(cos θ) cos/sin mφ` |
//! | `pde_greens_function(eq, u(...)[, conditions])` | boxes with D/N/R conditions (elliptic, first-order and undamped second-order evolution); free space and orthants for `c Δ` | 1, 2, 3 | eigenfunction expansion with zero modes written out; fundamental solutions with images |
//!
//! Nonlinear and transform additions:
//!
//! | equation | domain | dimensions | method |
//! |---|---|---|---|
//! | viscous Burgers `A u_t + A (a u + b) u_x = A ν u_xx` | whole line | 1 | Hopf–Cole: `U = a u + b = -2ν φ_x/φ`, `φ_t = ν φ_xx`; `U = ∫ ((x-s)/t) e^{-G/2ν} ds / ∫ e^{-G/2ν} ds` (answer with `defint`s; checked against the stationary shock) |
//! | scalar conservation law `u_t + f'(u) u_x = 0`, step data `u_l + (u_r - u_l) H(x - x₀)` | line | 1 | Rankine–Hugoniot speed `(f(u_r) - f(u_l))/(u_r - u_l)` when the Oleinik condition holds (convex `f`: `u_l > u_r`; concave: `u_l < u_r`), rarefaction fan `f'(u) = (x - x₀)/t` otherwise; convex or concave flux only |
//! | `pde_kdv_soliton(list(κ…), list(x₀…))` | line | 1 | reflectionless N-soliton (inverse scattering, `N ≤ 4`) of `u_t - 6 u u_x + u_xxx = 0`, `u = -2 ∂²_x ln det(I + A)` |
//! | `pde_sine_gordon_soliton(list(a…), list(c…))` | light-cone coordinates | 1 | N-kink solutions (`N ≤ 3`) of `u_xt = sin u` from the Bäcklund transformation and Bianchi permutability |
//! | radial heat / wave `u_t = D Δ u`, `u_tt = D Δ u` | whole plane, whole space | 2, 3 | Hankel transform `∫ k J_0(kr) M(k) ∫ ρ f J_0(kρ) dρ dk` (space: spherical Bessel `sin z / z`) with `e^{-D k² t}`, `cos`, `sin(ck t)/(ck)` multipliers |
//! | any homogeneous or sourced constant-coefficient evolution | whole space | 1, 2 | Fourier transform; data and sources go through the table of `src/rules/transforms.rs` (`fourier`, `inverse_fourier`), nested `defint`s otherwise; Duhamel in `τ` for sources |
//! | annulus with a zero eigenvalue (`A r^ν + B r^{-ν}`, `A + B ln r`) | annulus, shell | 2, 3 | extra mode written out first, then negative modes, then the positive roots |
//! | `pde_greens_function` | periodic axes (`u(a) = u(b)`), damped second order `a₂ u_tt + a₁ u_t + L u`, heat kernels on whole space and orthants | 1, 2, 3 | cos/sin families, `e^{-αt} sinh(βt)/(a₂β)`, Gaussians with images |
//! | heat / wave on disks, balls, cylinders with general (non-polynomial) radial or angular data | disk, ball | 2, 3 | numeric modal route (`modal.rs`): Fourier–Bessel and spherical-harmonic coefficients by Gauss–Legendre quadrature, numeric coefficients in the closed series |
//! | heat / wave outside a disk or ball with angular dependence | exterior of a disk, ball (axisymmetric in 3D) | 2, 3 | Weber transform per angular harmonic (heat), per-mode Weber integrals with `cos`, `sin(ckt)/(ck)` multipliers (plane waves) |
//! | wave kernels, Mellin | whole space | 1, 2, 3 | Green's function of the damped / massive wave operator, Mellin by `x = e^s` |
//! | `A u_xx + c(x) u` periodic (Mathieu, Hill) | periodic interval | 1 | Hill's method (`hill_eigen`, `hill_mode`: Fourier-Galerkin matrix, Jacobi eigen solver, 24 harmonics) |
//! | `Σ_j [a_j(x_j) u_jj + b_j(x_j) u_j] + (C + Σ_j g_j(x_j)) u` | box | 2, 3 | one numeric Sturm–Liouville axis per variable (`Shape::General`), eigenvalues added |
//! | non-convex scalar conservation laws | line | 1 | convex-hull construction (rarefaction, shock and contact segments) for step data |
//! | NLS `i u_t + u_xx + 2 abs(u)² u = 0` | line | 1 | bright soliton family (`pde_nls_soliton`) |
//! | autonomous scalar evolution equations with polynomial nonlinearity (`KdV`, mKdV, Burgers, Allen–Cahn, Fisher) | line | 1 | tanh method `Σ a_j tanh^j(μ(x - ct))`, residual solved by Levenberg–Marquardt, fractions recovered |
//! | `pde_kdv_reflectionless(N, κ)` | line | 1 | `KdV` with the datum `-N(N+1)κ² sech²(κx)` (`N ≤ 4`): eigenvalues `nκ`, Pöschl–Teller norming constants in the determinant formula |
//! | `pde_darboux_kdv(u, ψ)` | line | 1 | one Darboux step `ũ = u - 2 ∂²_x ln ψ` of a `KdV` solution with a Lax eigenfunction |
//! | sech ansatz | line | 1 | `Σ a_j sech^j(μ(x - ct))` (focusing mKdV, …) in the same solver as the tanh method, tanh degrees up to 5, sech up to 4 |
//! | `a₂ u_tt + a₁ u_t + a₀ u + b u_xx = 0`, boundary signal `u(0, t) = g(t)` or `u_x(0, t) = g(t)`, quiet start | half-line | 1 | Laplace transform in `t`: `e^{-x√(s²+m²)/c}` inverted by the shift theorem and the Bessel kernels (`J₁`, `I₁`, `J₀`, `I₀`) as a retarded integral over `g` (wave, Klein–Gordon, telegraph) |
//! | `pde_poisson_integral(g, R, d)` | disk, ball | 2, 3 | harmonic extension of `g(phi)` / `g(theta, phi)` (uses `defint` for general data) |
//! | `pde_greens_ball(R, d)` | disk, ball and their exteriors | 2, 3 | Dirichlet Green's function by Kelvin images, `ln(ρ²/\|x-s\|²)/4π`, `1/(4π\|x-s\|) - 1/(4πρ)` |
//! | `a u_t = b [u_rr + (e₀ + 2Z/r - ℓ(ℓ+1)/r²) u]` (also `u_tt`) | half-line, bound states | 1 | Coulomb/Whittaker eigenfunctions `r^{ℓ+1} e^{-Zr/n} L_{n-ℓ-1}^{2ℓ+1}(2Zr/n)`, `E_n = -Z²/n²` (`coulomb_eigen`, `coulomb_mode`); data are projected on the bound states and refused unless the projection reproduces them |
//! | `spheroidal_eigen(m, n, γ)`, `spheroidal_mode(m, n, γ, x)` | `[-1, 1]` | 1 | prolate (`γ > 0`) and oblate (`γ < 0`) angular functions in the orthonormal associated Legendre basis |
//! | Jordan systems, second order in time; bounded domains with derivative couplings, non-homogeneous boundary data | any domain of the scalar solvers | 1, 2, 3 | scalar solves with shifted coefficients `λ_α + ε_α`, `w_a = Σ_j [exp(Σ ν_α ∂_{ε_α})]_j S_{a+j}` at `ε = 0` (derivatives under `defint`/`sum`) |
//! | heat / wave outside a ball without axial symmetry | exterior of a ball | 3 | Weber transforms per real spherical harmonic `P_l^m cos/sin mφ` (`l ≤ 5`) |
//! | `pde_kdv_scattering(u0(x), x, t)` | line | 1 | numeric Gelfand–Levitan–Marchenko: Jost solutions, bound states, reflection coefficient, Nyström solution of the Marchenko equation (any decaying `u0`, `abs(t)` moderate) |
//! | `pde_hodograph(λ(r, s), μ(r, s))` | `r_t + λ r_x = 0`, `s_t + μ s_x = 0` | 1 | the linear hodograph equation `(λ-μ) t_rs + λ_r t_s - μ_s t_r = 0` |
//! | Coulomb scattering states, `coulomb_wave(Z, ℓ, k, r)` | half-line | 1 | data outside the bound-state span: bound states (`n ≤ 14`, `Z > 0`) plus `∫_0^{k_max} c(k) u_k(r) e^{D(e₀-k²)t} dk` with `c(k) = ∫ f u_k dr` and `u_k = √(2/π) F_ℓ(-Z/k, k r)` from the analytic Coulomb functions (confluent-hypergeometric series below `ρ = 24`, large-`ρ` asymptotic expansion above, repulsive `Z < 0` included); `k_max` is extended over `16, 32, 64` until the last `k`-panels contribute below `5e-4`, and the expansion is accepted when it reproduces the data to `5e-3` (about `2.5e-3` achieved) and the Wronskian `F'G - FG' = 1` holds to `1e-8` |
//! | Helmholtz / Laplace in prolate and oblate spheroidal coordinates `(xi\|zeta, eta[, phi])` | inside a spheroid, Dirichlet data | 2, 3 | angular `S_mn` (`spheroidal_mode`), regular radial `R_mn` (`spheroidal_radial`, ODE in `cosh τ` / `sinh σ`), finite expansion verified against the data |
//! | parabolic equation with a Robin signal `u_x + h u = g(t)`; hyperbolic signals with non-quiet initial data | half-line | 1 | Laplace route with the `erfc` kernel and `τ = t - σ²`; initial data by superposition with the homogeneous-boundary solution |
//! | `pde_greens_robin(d, h)`, `pde_greens_ball_robin(R, h)`, `pde_greens_ball_neumann(R, d)`, `pde_greens_exterior_robin(R, h, d)` | half-space (Neumann for `h = 0`), interior of a ball, generalised Neumann disk/ball, exterior Robin disk/ball | 2, 3 | images plus `-2h ∫ e^{-hw} G₀ dw`; Legendre series with `A_l = -(h-(l+1)/R) R^{-(2l+1)}/(4π(h+l/R))`; symmetric zero-mean Neumann function (`-ΔG = δ - 1/\|B\|`, `∂_r G = 0`) as closed forms of the Legendre/cosine series (the auxiliary solution with `∂_r = -1/\|∂B\|` differs by a zero-mean quadratic); exterior Robin series with `(l+hR)/(4π((l+1)-hR))` in 3D and the Fourier series in 2D |
//! | `pde_hodograph_riemann(N)` | hodograph plane, any `N` | 1 | Riemann function `((ρ-σ)/(r-s))^N 2F1(N, 1-N; 1; z)` of `(r-s) t_rs + N (t_s - t_r) = 0` in hypergeometric form (`hyperpfq`), `z = (ρ-r)(σ-s)/((r-s)(ρ-σ))`; the Goursat problem is solved by [`riemann::epd_goursat`] (non-integer `N`, e.g. `3/2` for shallow water) |
//! | `pde_crum_kdv(u, list(ψ…))`, `pde_hodograph_solution(F, G[, λ(r), μ(s)])` | line | 1 | Crum determinant `u - 2 ∂² ln W`; `x = λ(r) t + F(r) = μ(s) t + G(s)` for the decoupled pair (`λ = r`, `μ = s` by default), `t = (G - F)/(λ - μ)` |
//! | heat / waves outside a disk or ball with sources | exterior | 2, 3 | Duhamel integral of the Weber solution (velocity kernel for waves); real spherical harmonics up to `l ≤ 8` |
//!
//! Limitations (what is still not covered):
//!
//! * Systems: the Jordan solver needs scalar solutions that can be
//!   differentiated in the shifted coefficients (closed forms, `defint` and
//!   `sum` bodies); other cases are refused.
//! * Exterior domains: non-axisymmetric problems are restricted to balls
//!   (`l <= 8`) with homogeneous data on the sphere; non-homogeneous sphere
//!   data only in the radial case.
//! * Numeric modal route: disks and balls only (cylinders with non-polynomial
//!   data stay as `defint`s of numeric integrands).
//! * Sturm-Liouville: smooth regular coefficients (numeric operators),
//!   polynomial families, Legendre, Euler-Cauchy, Bessel, periodic Hill
//!   problems, separable products and the Coulomb problem (bound states for
//!   `Z > 0`, scattering states for any real `Z` — attractive or repulsive,
//!   `η = -Z/k` of either sign — with integer `l`, analytic continuum and an
//!   error-controlled cut-off `k_max ≤ 64`). The regular finite-interval
//!   Weyl–Titchmarsh m-function and spectral density are numeric
//!   (`sl_mfun_re`/`sl_mfun_im`/`sl_density`; poles and atom weights
//!   documented in `sl`). Not covered: spheroidal exterior (radiation)
//!   problems and Neumann/Robin data on spheroids, half-line continuous
//!   spectra and their Weyl–Titchmarsh measures beyond the Hankel, Weber and
//!   Coulomb instances, zero order terms that are not a sum of
//!   single-variable functions.
//! * Transform methods: Fourier (with sources) is general; Hankel only for
//!   radial whole-space evolution and Weber on the exterior disk; the Laplace
//!   route covers boundary signals on half-lines (hyperbolic Dirichlet and
//!   Neumann, parabolic Robin) with arbitrary initial data by superposition.
//!   Table inversion of the Fourier solution succeeds only when
//!   `inverse_fourier` closes the product.
//! * Green's functions: Dirichlet on disks, balls and exteriors; Neumann and
//!   Robin on half-spaces; Robin (`h > 0`) and the generalised zero-mean
//!   Neumann function on the interior of a ball (and disk); exterior Robin on
//!   disks and balls (`h > 0`, `h R` not a positive integer; the 2D kernel is
//!   bounded rather than decaying). No curvilinear boxes.
//! * Nonlinear equations: Hopf-Cole for constant-coefficient Burgers; Riemann
//!   problems for a single step, and the exact two-wave Riemann solution of
//!   the flat-bed shallow-water system (`pde_riemann_shallow_water`:
//!   star state, wave types and speeds, `x/t` evaluation); the soliton
//!   operators cover `KdV`
//!   (`N <= 4`), sine-Gordon (`N <= 3`) and bright NLS; the tanh/sech
//!   ansatz needs a travelling wave; Darboux/Crum determinants for `KdV`
//!   (given the eigenfunctions); the GLM route is numeric point evaluation
//!   for `KdV`; the hodograph equation is solved only for `lambda = r`,
//!   `mu = s`; two interacting Riemann waves (three-state data: shock and
//!   rarefaction collisions, `riemann_two_steps`). Not covered: more than
//!   two interacting waves. Not covered for systems: the Euler equations,
//!   non-flat beds, and the vacuum/dry-front case of the shallow-water
//!   Riemann problem (refused cleanly). (Riemann's method for the hodograph equation of
//!   non-integer order `N` is `pde_hodograph_riemann` and
//!   [`riemann::epd_goursat`]; `pde_hodograph_solution` stays symbolic for
//!   them.)
//! * Annuli: the Neumann constant is treated separately; modes with a
//!   negative eigenvalue are found by a numeric scan (at most four); a
//!   symbolic angular order that could hide a zero or negative mode is
//!   refused.
//!
//! | operator | value |
//! |---|---|
//! | `pdsolve(eq, u(...)[, conditions])`, `solve_pde(...)` | the solution, by whichever method applies |
//! | `pdsolve(list(eqs), list(u(...), v(...))[, conditions])` | a linear system, by decoupling |
//! | `pde_classify(eq, u(...))` | `list(type, order, dimension, linear, homogeneous, character, list(methods...))` |
//! | `pde_order(eq, u(...))` | the order |
//! | `solve_pde_by_characteristics(eq, u(x, y))` | first-order linear and quasi-linear equations |
//! | `solve_pde_by_separation_of_variables(eq, u(x, t), conditions)` | eigenfunction expansion on boxes, disks, annuli, cylinders, balls and shells |
//! | `solve_pde_by_greens_function(eq, u(...))` | Poisson and Helmholtz equations in free space and half-spaces |
//! | `solve_with_fourier_transform(eq, u(x, t), conditions)` | heat and Schrödinger equations on the line |
//! | `solve_wave_equation_1d_dalembert`, `solve_heat_equation_1d`, `solve_heat_equation_3d`, `solve_wave_equation_3d`, `solve_laplace_equation_2d`, `solve_laplace_equation_3d`, `solve_poisson_equation_2d`, `solve_poisson_equation_3d`, `solve_helmholtz_equation`, `solve_schrodinger_equation`, `solve_klein_gordon_equation`, `solve_burgers_equation`, `solve_second_order_pde` | one method each, same arguments as `pdsolve` |
//! | `at(f, x, a)` | `f` with `x = a`, once `f` is concrete in `x` |
//! | `pde_symmetries(eq, u(x, t))` | Lie point symmetries `list(list(ξ, τ, φ), …)` with polynomial infinitesimals |
//! | `pde_traveling_wave(eq, u(x, t), c)` | `u = F(x - c t)`: the solution, or `list(ansatz, ODE)` |
//! | `pde_similarity(eq, u(x, t), list(ξ, τ, φ))` | similarity reduction by a scaling/translation symmetry |
//! | `noether_current(L, u(x, t), list(ξ, τ, φ))` | the conserved current `list(J^x, J^t)` of a variational symmetry |
//! | `conservation_laws(eq, u(x, t))` | `list(list(Λ, T, X), …)`: multipliers with density and flux (`D_t T + D_x X = 0`) |
//! | `laplace_disk(f(θ), R, r, θ)`, `laplace_ball(f(θ), R, r, θ)` | harmonic functions in a disk / ball (axisymmetric) with boundary values `f` |
//! | `pde_complete_integral(eq, u(x, y))` | a complete integral of a first-order equation (Lagrange–Charpit classes) |
//! | `pde_separate(eq, u(x, t))` | separated solutions `X(x) T(t)` or `X(x) + T(t)` with separation constant `lambda` |
//! | `bessel_zero(ν, m)` | the `m`-th positive zero of `J_ν` (numeric) |
//! | `bessel_root(ν, h, m)` | the `m`-th positive root of `z J_ν'(z) + h J_ν(z) = 0` (Neumann: `h = 0`; Robin; the ball: `h → h - 1/2`) |
//! | `sl_root(p₀, q₀, p₁, q₁, L, m)` | the `m`-th `k > 0` with `X'' = -k² X`, `p₀ X(0) + q₀ X'(0) = 0`, `p₁ X(L) + q₁ X'(L) = 0` |
//! | `sl_neg_root(p₀, q₀, p₁, q₁, L)` | the `κ > 0` with `X'' = κ² X` and the same conditions (a negative eigenvalue `-κ²`); NaN if none |
//! | `sl_neg_root_n(p₀, q₀, p₁, q₁, L, m)` | the `m`-th `κ > 0` (ascending) of the negative-eigenvalue condition (two for Robin ends of the wrong sign) |
//! | `bessel_neg_root(ν, h)` | the `κ > 0` with `z I_ν'(z) + h I_ν(z) = 0` (NaN unless `h < -ν`) |
//! | `struve_h(ν, x)`, `struve_l(ν, x)` | Struve functions |
//! | `sl_eigen(m, a, b, α₀, β₀, α₁, β₁, N, p…, q…, w…)`, `sl_mode(m, x, …)`, `sl_weight(x, …)` | the `m`-th eigenvalue, normalised eigenfunction and weight of `-(p y')' + q y = μ w y` (coefficients as values at the `N + 1` Chebyshev points of `[a, b]`) |
//! | `sl_mfun_re(re, im, …)`, `sl_mfun_im(…)`, `sl_density(λ, ε, …)` | the two components of the regular Weyl–Titchmarsh m-function `m(λ) = p(a) u'(a)/u(a)` at `λ = re + i·im` (right boundary condition `α₁ u + β₁ u' = 0` at `b`, `u` integrated outwards by Runge–Kutta, NaNs for invalid data), and the spectral density `(1/π) Im m(λ + i ε)` |
//! | `pde_kdv_soliton(list(κ…), list(x₀…))`, `pde_sine_gordon_soliton(list(a…), list(c…))` | the soliton solutions above |
//! | `pde_riemann_shallow_water(h_l, u_l, h_r, u_r, g)`, `pde_riemann_shallow_water_at(xi, …)`, `pde_riemann_shallow_water_velocity(xi, …)` | the exact two-wave Riemann solution of the flat-bed shallow-water system: `list(h*, u*, list(kind_l, head_l, tail_l), list(kind_r, head_r, tail_r))` (kind `shock`/`rarefaction`/`none`), and the depth / velocity at `x/t = xi` |
//! | `annulus_neg_root(ν, pₐ, qₐ, a, p_b, q_b, b, m)` | the `m`-th `κ > 0` of the annulus with `I_ν`/`K_ν` modes (eigenvalue `-κ²`) |
//! | `pde_greens_function(eq, u(...)[, conditions])` | the Green's function `G(x…; s_x…)` of the operator part of the equation |
//! | `pde_greens_ball_neumann(R, d)` | the generalised zero-mean Neumann Green's function of the disk (`d = 2`) or ball (`d = 3`) |
//! | `pde_greens_exterior_robin(R, h, d)` | the exterior Robin Green's function of the disk or ball (`∂_r + h` with the outward normal) |
//! | `annulus_root(ν, pₐ, qₐ, a, p_b, q_b, b, m)` | the `m`-th `k > 0` for which `A J_ν(kr) - B Y_ν(kr)` meets `p F + q F' = 0` at `r = a` (by construction) and at `r = b` (zeros of the cross-product `J_ν(ka) Y_ν(kb) - J_ν(kb) Y_ν(ka)` for Dirichlet data) |
//!
//! # The expansion engine
//!
//! The solvers on bounded domains share one engine (`spectral`, with the
//! mode families and closed-form projection integrals in `modes`): the domain
//! is a list of axes (interval, periodic angle, polar angle, Legendre
//! interval, radius or annulus), each
//! with eigenfunctions, a weight and a norm; the operator acts on a mode by
//! its symbol; the time dependence of a mode (`a₂ T'' + a₁ T' + s T = -f`),
//! initial data, sources and boundary data are projected on the modes, and
//! indices at which the symbolic projection differs from the projection with
//! a literal index (zero modes, resonances) are written out.

use std::collections::HashMap;

mod bochner;
mod classical;
#[cfg(test)]
mod completion_tests;
mod conservation;
mod coulomb;
mod curvilinear;
mod diffusion;
#[cfg(test)]
mod dimension_tests;
mod elliptic;
#[cfg(test)]
mod extension_tests;
mod frameworks;
mod green;
mod hill;
mod laplace;
mod modal;
mod modes;
mod nonlinear;
mod numeric;
mod poisson;
pub mod riemann;
mod scattering;
mod sl;
mod spectral;
mod spheroidal;
mod sturm;
mod symmetry;
mod systems;
mod util;
mod waves;

use crate::graph::Arity;
use crate::graph::Cx;
use crate::graph::DimRule;
use crate::graph::Env;
use crate::graph::Facts;
use crate::graph::Graph;
use crate::graph::Kernel;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::OpDescriptor;
use crate::graph::OpFlags;
use crate::graph::OpId;
use crate::graph::Outcome;
use crate::graph::RuleError;
use crate::graph::RuleSet;
use crate::graph::SymbolId;
use crate::graph::Tier;
use crate::graph::op::core;
use crate::graph::rule::Installer;
use crate::rules::complex::build::add;
use crate::rules::complex::build::mul;
use crate::rules::complex::build::neg;
use crate::rules::complex::build::pow;
use crate::rules::complex::build::powi;
use crate::rules::complex::build::sub;
use crate::rules::poly::best;
use crate::rules::poly::repr::Gens;
use crate::rules::poly::repr::Limits;
use crate::rules::poly::repr::Poly;
use crate::rules::poly::repr::from_term;
use crate::rules::poly::repr::to_term;

use super::calculus::antiderivative;
use super::calculus::derivative;
use super::complex::complex;
use super::logic::logic;
use super::ode::dim;
use super::ode::ode;
use super::solve::as_expression;
use super::solve::solve_for;
use super::special::special;

/// The partial differential equation rule set.
#[must_use]
pub fn pde() -> RuleSet {
    RuleSet::new("pde", install)
        .needs(ode())
        .needs(special())
        .needs(complex())
        .needs(logic())
}

/// Which solver a request asks for.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
enum Method {
    Any,
    Characteristics,
    Separation,
    Green,
    Fourier,
    Dalembert,
    /// Heat equation in any number of space dimensions.
    Heat,
    /// Wave equation in any number of space dimensions.
    Wave,
    /// Laplace equation in any number of space dimensions.
    Laplace,
    /// Poisson equation in any number of space dimensions.
    Poisson,
    Helmholtz,
    Schrodinger,
    KleinGordon,
    Burgers,
    SecondOrder,
}

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
enum Request {
    Solve(Method),
    Classify,
    Order,
    At,
    Green,
    KdvSoliton,
    SineGordonSoliton,
    NlsSoliton,
    PoissonIntegral,
    KdvScattering,
    GreensBall,
    Hodograph,
    CrumKdv,
    HodographSolution,
    HodographRiemann,
    GreensRobin,
    GreensBallRobin,
    GreensBallNeumann,
    GreensExteriorRobin,
    KdvReflectionless,
    DarbouxKdv,
    ShallowWaterRiemann,
}

fn heavy(
    name: &str,
    arity: Arity,
    doc: &str,
) -> OpDescriptor {
    OpDescriptor::new(name, arity)
        .flags(OpFlags::HEAVY)
        .cost(100)
        .doc(doc)
}

fn install(i: &mut Installer<'_>) -> Result<(), RuleError> {
    numeric::install(i)?;
    sl::install(i)?;
    hill::install(i)?;
    coulomb::install(i)?;
    spheroidal::install(i)?;
    let at = i.op(
        heavy(
            "at",
            Arity::Fixed(3),
            "`at(f, x, a)`: boundary or point evaluation `f|_{x = a}` used in PDE initial/boundary conditions.",
        )
        .flags(OpFlags::OPAQUE_ON_APPLY),
    )?;
    // `at(f, x, a)` is the value of `f` at `x = a`: same dimension as `f`.
    i.dim(at, DimRule::Same(0));
    let symmetries = i.op(heavy(
        "pde_symmetries",
        Arity::Fixed(2),
        "`pde_symmetries(pde, u)`: Lie point symmetry infinitesimal generators of `pde` for unknown `u`.",
    ))?;
    // A list of infinitesimal generators.
    i.dim(symmetries, DimRule::NonMetric);
    let traveling = i.op(heavy(
        "pde_traveling_wave",
        Arity::Fixed(3),
        "`pde_traveling_wave(pde, u, c)`: traveling-wave ansatz `u = F(x - c t)` and reduced ODE for speed `c`.",
    ))?;
    // `u = F(x - c t)` or `list(ansatz, ODE)`: an equation object.
    i.dim(traveling, DimRule::NonMetric);
    let similarity = i.op(heavy(
        "pde_similarity",
        Arity::Fixed(3),
        "`pde_similarity(pde, u, generator)`: similarity reduction `list(u = g F(z), ODE)` along a scaling/symmetry `generator`.",
    ))?;
    // `list(u = g F(z), ODE)` or the closed-form equation.
    i.dim(similarity, DimRule::NonMetric);
    let noether = i.op(heavy(
        "noether_current",
        Arity::Fixed(3),
        "`noether_current(L, u, generator)`: conserved Noether current `list(J^x, J^t)` for Lagrangian `L` and symmetry `generator`.",
    ))?;
    // The current density `list(J^x, J^t)` carries the Lagrangian's
    // dimension.
    i.dim(noether, DimRule::Custom(dim::rule));
    let laws = i.op(heavy(
        "conservation_laws",
        Arity::Fixed(2),
        "`conservation_laws(pde, u)`: conserved densities and fluxes of `pde` for unknown `u`.",
    ))?;
    // Conservation-law densities are functions of the field `u`.
    i.dim(laws, DimRule::Custom(dim::rule));
    let complete = i.op(heavy(
        "pde_complete_integral",
        Arity::Fixed(2),
        "`pde_complete_integral(pde, u)`: complete integral `u(x, y) = ...` of a first-order PDE via Charpit's method.",
    ))?;
    // `u(x, y) = ...`: an equation object.
    i.dim(complete, DimRule::NonMetric);
    let separate = i.op(heavy(
        "pde_separate",
        Arity::Fixed(2),
        "`pde_separate(pde, u)`: separated-variables ansatz and decoupled ODEs for `pde` and unknown `u`.",
    ))?;
    // `X(x) T(t)` (or the additive split) is an expression in `u`.
    i.dim(separate, DimRule::Custom(dim::rule));
    i.kernel(
        "pde/frameworks",
        Tier::Reduce,
        Frameworks { complete, separate },
    );
    let disk = i.op(heavy(
        "laplace_disk",
        Arity::Fixed(4),
        "`laplace_disk(g, r, theta, R)`: harmonic solution of the Dirichlet Laplace equation on a disk of radius `R` with boundary data `g(theta)`.",
    ))?;
    let ball = i.op(heavy(
        "laplace_ball",
        Arity::Fixed(4),
        "`laplace_ball(g, r, theta, R)`: harmonic solution of the Dirichlet Laplace equation on a 3D ball of radius `R` with boundary data `g`.",
    ))?;
    // The harmonic function inherits the boundary data's dimension.
    i.dim(disk, DimRule::Same(0));
    i.dim(ball, DimRule::Same(0));
    i.kernel("pde/harmonic", Tier::Reduce, Harmonic { disk, ball });
    i.kernel(
        "pde/symmetry",
        Tier::Reduce,
        Symmetry {
            symmetries,
            traveling,
            similarity,
            noether,
            laws,
        },
    );
    i.kernel(
        "pde/at",
        Tier::Reduce,
        Pde {
            op: at,
            request: Request::At,
        },
    );
    install_solvers_and_greens(i)?;
    let op = i.op(heavy(
        "pde_classify",
        Arity::Fixed(2),
        "`pde_classify(pde, u)`: classifies `pde` for unknown `u` by type (elliptic, parabolic, hyperbolic), order, dimension, and linearity.",
    ))?;
    // The classification record combines labels with dimensionless counts.
    // Its reduced list must unify with the request in strict mode.
    i.dim(op, DimRule::Container);
    i.kernel(
        "pde/pde_classify",
        Tier::Reduce,
        Pde {
            op,
            request: Request::Classify,
        },
    );
    let op = i.op(heavy(
        "pde_order",
        Arity::Fixed(2),
        "`pde_order(pde, u)`: highest partial-derivative order of `u` appearing in `pde`.",
    ))?;
    // The derivative order is a count.
    i.dim(op, DimRule::Custom(dim::rule));
    i.kernel(
        "pde/pde_order",
        Tier::Reduce,
        Pde {
            op,
            request: Request::Order,
        },
    );
    let op = i.op(heavy(
        "pde_kdv_soliton",
        Arity::Fixed(2),
        "`pde_kdv_soliton(kappas, x_t)`: N-soliton Hirota tau-function solution `-2 d^2/dx^2 ln det(I + A)` of the KdV equation.",
    ))?;
    // `u = -2 ∂² ln det(I + A)` of a soliton: `u` scales as `κ²`.
    i.dim(op, DimRule::Custom(dim::rule));
    i.kernel(
        "pde/pde_kdv_soliton",
        Tier::Reduce,
        Pde {
            op,
            request: Request::KdvSoliton,
        },
    );
    let op = i.op(heavy(
        "pde_kdv_reflectionless",
        Arity::Fixed(2),
        "`pde_kdv_reflectionless(params, x_t)`: KdV time evolution of the reflectionless potential `-N(N+1) kappa^2 sech^2(kappa x)`.",
    ))?;
    // The reflectionless datum `-N(N + 1) κ² sech²(κ x)` and its evolution:
    // `u` scales as `κ²`.
    i.dim(op, DimRule::Custom(dim::rule));
    i.kernel(
        "pde/pde_kdv_reflectionless",
        Tier::Reduce,
        Pde {
            op,
            request: Request::KdvReflectionless,
        },
    );
    let op = i.op(heavy(
        "pde_darboux_kdv",
        Arity::Fixed(2),
        "`pde_darboux_kdv(u, psi)`: single Darboux-Bäcklund transformation `u - 2 d^2/dx^2 ln(psi)` for KdV.",
    ))?;
    // `ũ = u - 2 ∂² ln ψ` has the dimension of the seed solution `u`.
    i.dim(op, DimRule::Same(0));
    i.kernel(
        "pde/pde_darboux_kdv",
        Tier::Reduce,
        Pde {
            op,
            request: Request::DarbouxKdv,
        },
    );
    // Crum's determinant is the seed solution minus a second derivative of
    // a logarithm: same dimension as `u`.
    let op = i.op(heavy(
        "pde_crum_kdv",
        Arity::Fixed(2),
        "`pde_crum_kdv(u, psis)`: iterated Crum-Darboux transformation of KdV seed `u` using eigenfunctions `psis`.",
    ))?;
    // Crum's determinant is the seed solution minus a second derivative of
    // a logarithm: same dimension as `u`.
    i.dim(op, DimRule::Same(0));
    i.kernel(
        "pde/pde_crum_kdv",
        Tier::Reduce,
        Pde {
            op,
            request: Request::CrumKdv,
        },
    );
    // pde_hodograph_solution(F, G) or pde_hodograph_solution(F, G, lambda, mu).
    let op = i.op(heavy(
        "pde_hodograph_solution",
        Arity::Variadic,
        "`pde_hodograph_solution(F, G, ...)`: hodograph-transformed parametric solution `list(x(r, s), t(r, s))` in Riemann invariants.",
    ))?;
    // `list(x(r, s), t(r, s))`; the first component has the dimension of
    // `F(r)` (mixed lists collapse to an unknown dimension).
    i.dim(op, DimRule::Custom(dim::rule));
    i.kernel(
        "pde/pde_hodograph_solution",
        Tier::Reduce,
        Pde {
            op,
            request: Request::HodographSolution,
        },
    );
    let op = i.op(heavy(
        "pde_hodograph_riemann",
        Arity::Fixed(1),
        "`pde_hodograph_riemann(gamma)`: Riemann function for the Euler-Poisson-Darboux hodograph equation.",
    ))?;
    // A Riemann function of dimensionless characteristic coordinates.
    i.dim(op, DimRule::Dimensionless);
    i.kernel(
        "pde/pde_hodograph_riemann",
        Tier::Reduce,
        Pde {
            op,
            request: Request::HodographRiemann,
        },
    );
    let op = i.op(heavy(
        "pde_hodograph",
        Arity::Fixed(2),
        "`pde_hodograph(sys, vars)`: derives the linear hodograph PDE `(lambda - mu) t_rs + lambda_r t_s - mu_s t_r = 0` for a 2x2 hyperbolic system.",
    ))?;
    // The hodograph equation `(λ - μ) t_rs + λ_r t_s - μ_s t_r = 0`.
    i.dim(op, DimRule::NonMetric);
    i.kernel(
        "pde/pde_hodograph",
        Tier::Reduce,
        Pde {
            op,
            request: Request::Hodograph,
        },
    );
    let op = i.op(heavy(
        "pde_kdv_scattering",
        Arity::Fixed(3),
        "`pde_kdv_scattering(data, x, t)`: numeric KdV inverse-scattering (Gelfand-Levitan-Marchenko) evaluation at `(x, t)`.",
    ))?;
    // A numeric point value of the Gelfand-Levitan-Marchenko solver.
    i.dim(op, DimRule::Custom(dim::rule));
    i.kernel(
        "pde/pde_kdv_scattering",
        Tier::Reduce,
        Pde {
            op,
            request: Request::KdvScattering,
        },
    );
    let op = i.op(heavy(
        "pde_nls_soliton",
        Arity::Fixed(1),
        "`pde_nls_soliton(params)`: bright soliton solution of the focusing nonlinear Schrodinger equation.",
    ))?;
    // `ψ = η sech(...) exp(...)`: the amplitude `η` carries the dimension.
    i.dim(op, DimRule::Custom(dim::rule));
    i.kernel(
        "pde/pde_nls_soliton",
        Tier::Reduce,
        Pde {
            op,
            request: Request::NlsSoliton,
        },
    );
    let op = i.op(heavy(
        "pde_sine_gordon_soliton",
        Arity::Fixed(2),
        "`pde_sine_gordon_soliton(params, x_t)`: kink/antikink or breather soliton solution of the sine-Gordon equation.",
    ))?;
    // The kink is a phase: dimensionless.
    i.dim(op, DimRule::Custom(dim::rule));
    i.kernel(
        "pde/pde_sine_gordon_soliton",
        Tier::Reduce,
        Pde {
            op,
            request: Request::SineGordonSoliton,
        },
    );
    let shallow_water = i.op(heavy(
        "pde_riemann_shallow_water",
        Arity::Fixed(5),
        "`pde_riemann_shallow_water(hL, uL, hR, uR, g)`: exact Riemann problem solution `list(h*, u*, left_wave, right_wave)` for 1D shallow-water equations.",
    ))?;
    // `list(h*, u*, list(kind, head, tail), list(kind, head, tail))`: mixed
    // physical quantities, analysed by the rule directly.
    i.dim(shallow_water, DimRule::NonMetric);
    i.kernel(
        "pde/pde_riemann_shallow_water",
        Tier::Reduce,
        Pde {
            op: shallow_water,
            request: Request::ShallowWaterRiemann,
        },
    );
    for (name, eval, doc) in [
        (
            "pde_riemann_shallow_water_at",
            nonlinear::shallow_water_at_depth as fn(&[f64]) -> f64,
            "`pde_riemann_shallow_water_at(hL, uL, hR, uR, g, xi)`: self-similar shallow-water depth `h(x/t = xi)` from the Riemann solver.",
        ),
        (
            "pde_riemann_shallow_water_velocity",
            nonlinear::shallow_water_at_velocity,
            "`pde_riemann_shallow_water_velocity(hL, uL, hR, uR, g, xi)`: self-similar shallow-water velocity `u(x/t = xi)` from the Riemann solver.",
        ),
    ] {
        let op = i.op(OpDescriptor::new(name, Arity::Fixed(6)).eval(eval).doc(doc))?;
        i.dim(op, DimRule::Dimensionless);
    }
    Ok(())
}

fn install_solvers_and_greens(i: &mut Installer<'_>) -> Result<(), RuleError> {
    let table = [
        (
            "pdsolve",
            Method::Any,
            "`pdsolve(pde, u, ...)`: general symbolic/numeric PDE solver for unknown `u` with optional boundary/initial conditions. For homogeneous heat or undamped wave equations on disks and balls, the numerical modal fallback accepts general initial data with homogeneous Neumann boundaries.",
        ),
        (
            "solve_pde",
            Method::Any,
            "`solve_pde(pde, u, ...)`: alias for `pdsolve`; solves `pde` for unknown `u`.",
        ),
        (
            "solve_pde_by_characteristics",
            Method::Characteristics,
            "`solve_pde_by_characteristics(pde, u, ...)`: solves first-order or quasilinear PDEs via the method of characteristics.",
        ),
        (
            "solve_pde_by_separation_of_variables",
            Method::Separation,
            "`solve_pde_by_separation_of_variables(pde, u, ...)`: solves linear boundary-value PDEs by separation of variables.",
        ),
        (
            "solve_pde_by_greens_function",
            Method::Green,
            "`solve_pde_by_greens_function(pde, u, ...)`: solves linear inhomogeneous PDEs via Green's function integration.",
        ),
        (
            "solve_with_fourier_transform",
            Method::Fourier,
            "`solve_with_fourier_transform(pde, u, ...)`: solves linear constant-coefficient PDEs using the Fourier transform.",
        ),
        (
            "solve_wave_equation_1d_dalembert",
            Method::Dalembert,
            "`solve_wave_equation_1d_dalembert(pde, u, ...)`: solves the 1D wave equation via d'Alembert's traveling-wave formula.",
        ),
        // One solver per equation, whatever the number of space dimensions
        // (the problem itself says how many there are); the `_Nd` spellings
        // are kept for every dimension as aliases of the same solver.
        (
            "solve_heat_equation",
            Method::Heat,
            "`solve_heat_equation(pde, u, ...)`: solves the heat/diffusion equation `u_t = alpha laplacian(u) + f`.",
        ),
        (
            "solve_heat_equation_1d",
            Method::Heat,
            "`solve_heat_equation_1d(pde, u, ...)`: solves the 1D heat equation.",
        ),
        (
            "solve_heat_equation_2d",
            Method::Heat,
            "`solve_heat_equation_2d(pde, u, ...)`: solves the 2D heat equation.",
        ),
        (
            "solve_heat_equation_3d",
            Method::Heat,
            "`solve_heat_equation_3d(pde, u, ...)`: solves the 3D heat equation.",
        ),
        (
            "solve_wave_equation",
            Method::Wave,
            "`solve_wave_equation(pde, u, ...)`: solves the wave equation `u_tt = c^2 laplacian(u) + f`.",
        ),
        (
            "solve_wave_equation_1d",
            Method::Wave,
            "`solve_wave_equation_1d(pde, u, conditions)` solves a symbolic wave equation and returns an equation for the unknown function.\n\nSupply the unknown as an application such as `u(x, t)`. The optional list of conditions gives initial values, initial velocity, or boundary data.\n\nThis spelling uses the same solver as `solve_wave_equation`. The arguments of the unknown function determine the spatial dimension.",
        ),
        (
            "solve_wave_equation_2d",
            Method::Wave,
            "`solve_wave_equation_2d(pde, u, ...)`: solves the 2D wave equation.",
        ),
        (
            "solve_wave_equation_3d",
            Method::Wave,
            "`solve_wave_equation_3d(pde, u, ...)`: solves the 3D wave equation.",
        ),
        (
            "solve_laplace_equation",
            Method::Laplace,
            "`solve_laplace_equation(pde, u, ...)`: solves Laplace's equation `laplacian(u) = 0`.",
        ),
        (
            "solve_laplace_equation_1d",
            Method::Laplace,
            "`solve_laplace_equation_1d(pde, u, ...)`: solves the 1D Laplace equation.",
        ),
        (
            "solve_laplace_equation_2d",
            Method::Laplace,
            "`solve_laplace_equation_2d(pde, u, ...)`: solves the 2D Laplace equation.",
        ),
        (
            "solve_laplace_equation_3d",
            Method::Laplace,
            "`solve_laplace_equation_3d(pde, u, ...)`: solves the 3D Laplace equation.",
        ),
        (
            "solve_poisson_equation",
            Method::Poisson,
            "`solve_poisson_equation(pde, u, ...)`: solves Poisson's equation `laplacian(u) = f`.",
        ),
        (
            "solve_poisson_equation_1d",
            Method::Poisson,
            "`solve_poisson_equation_1d(pde, u, ...)`: solves the 1D Poisson equation.",
        ),
        (
            "solve_poisson_equation_2d",
            Method::Poisson,
            "`solve_poisson_equation_2d(pde, u, ...)`: solves the 2D Poisson equation.",
        ),
        (
            "solve_poisson_equation_3d",
            Method::Poisson,
            "`solve_poisson_equation_3d(pde, u, ...)`: solves the 3D Poisson equation.",
        ),
        (
            "solve_helmholtz_equation",
            Method::Helmholtz,
            "`solve_helmholtz_equation(pde, u, ...)`: solves the Helmholtz equation `laplacian(u) + k^2 u = f`.",
        ),
        (
            "solve_schrodinger_equation",
            Method::Schrodinger,
            "`solve_schrodinger_equation(pde, u, ...)`: solves the time-dependent or stationary Schrodinger PDE.",
        ),
        (
            "solve_klein_gordon_equation",
            Method::KleinGordon,
            "`solve_klein_gordon_equation(pde, u, ...)`: solves the Klein-Gordon wave equation.",
        ),
        (
            "solve_burgers_equation",
            Method::Burgers,
            "`solve_burgers_equation(pde, u, ...)`: solves Burgers' inviscid or viscous nonlinear PDE.",
        ),
        (
            "solve_second_order_pde",
            Method::SecondOrder,
            "`solve_second_order_pde(pde, u, ...)`: general solver for linear second-order PDEs.",
        ),
    ];
    for (name, method, doc) in table {
        let op = i.op(heavy(name, Arity::Variadic, doc))?;
        // Every solver in the table returns the equation `u(...) = ...` (or a
        // list of them for a system).
        i.dim(op, DimRule::NonMetric);
        i.kernel(
            &format!("pde/{name}"),
            Tier::Reduce,
            Pde {
                op,
                request: Request::Solve(method),
            },
        );
    }
    let op = i.op(heavy(
        "pde_poisson_integral",
        Arity::Fixed(3),
        "`pde_poisson_integral(g, radius, dimension)`: harmonic extension of `g(phi)` on a disk (`dimension = 2`) or `g(theta, phi)` on a ball (`dimension = 3`). The positive `radius` is measured in the same units as `r`.",
    ))?;
    // The Poisson integral of boundary data `g` has the dimension of `g`.
    i.dim(op, DimRule::Same(0));
    i.kernel(
        "pde/pde_poisson_integral",
        Tier::Reduce,
        Pde {
            op,
            request: Request::PoissonIntegral,
        },
    );
    let op = i.op(heavy(
        "pde_greens_ball",
        Arity::Fixed(2),
        "`pde_greens_ball(radius, dimension)`: Dirichlet Green's function for the negative Laplacian on a disk (`dimension = 2`) or ball (`dimension = 3`).",
    ))?;
    // `1/(4π|x - s|)` in 3D (`1/R`), a logarithm in 2D.
    i.dim(op, DimRule::Custom(dim::rule));
    i.kernel(
        "pde/pde_greens_ball",
        Tier::Reduce,
        Pde {
            op,
            request: Request::GreensBall,
        },
    );
    for (name, request, rule, doc) in [
        // Half-space Robin: `G` carries the dimension of `h` in 3D.
        (
            "pde_greens_robin",
            Request::GreensRobin,
            DimRule::Custom(dim::rule),
            "`pde_greens_robin(dimension, h)`: Green's function for the negative Laplacian on a half-space with Robin coefficient `h` (`dimension = 2` or `3`).",
        ),
        // Interior ball Robin: every term scales as `1/R`.
        (
            "pde_greens_ball_robin",
            Request::GreensBallRobin,
            DimRule::Custom(dim::rule),
            "`pde_greens_ball_robin(radius, h)`: Green's function for the negative Laplacian inside a three-dimensional ball with Robin coefficient `h`.",
        ),
        // Zero-mean Neumann Green's function: `1/R` in 3D, a logarithm in 2D.
        (
            "pde_greens_ball_neumann",
            Request::GreensBallNeumann,
            DimRule::Custom(dim::rule),
            "`pde_greens_ball_neumann(radius, dimension)`: zero-mean Neumann Green's function for the negative Laplacian on a disk (`dimension = 2`) or ball (`dimension = 3`).",
        ),
    ] {
        let op = i.op(heavy(name, Arity::Fixed(2), doc))?;
        i.dim(op, rule);
        i.kernel(&format!("pde/{name}"), Tier::Reduce, Pde { op, request });
    }
    let op = i.op(heavy(
        "pde_greens_exterior_robin",
        Arity::Fixed(3),
        "`pde_greens_exterior_robin(radius, h, dimension)`: Green's function for the negative Laplacian outside a disk (`dimension = 2`) or ball (`dimension = 3`) with Robin coefficient `h`.",
    ))?;
    // Exterior Robin: a logarithm in 2D and `1/R` in 3D.
    i.dim(op, DimRule::Custom(dim::rule));
    i.kernel(
        "pde/pde_greens_exterior_robin",
        Tier::Reduce,
        Pde {
            op,
            request: Request::GreensExteriorRobin,
        },
    );
    let op = i.op(heavy(
        "pde_greens_function",
        Arity::Variadic,
        "`pde_greens_function(equation, u(x, …)[, conditions])`: Green's function of a linear constant-coefficient PDE. Homogeneous conditions on a box use eigenfunction series. Supported free-space and orthant cases use fundamental solutions or heat and wave kernels, with reflected sources for homogeneous Dirichlet or Neumann walls. The source coordinate for `x` is `s_x`.",
    ))?;
    // The Green's function's dimension is fixed by the operator and the
    // domain; its expression is analysed directly, so the rule only has to
    // stay consistent with the dependent variable.
    i.dim(op, DimRule::Custom(dim::rule));
    i.kernel(
        "pde/pde_greens_function",
        Tier::Reduce,
        Pde {
            op,
            request: Request::Green,
        },
    );
    Ok(())
}

struct Pde {
    op: OpId,
    request: Request,
}

impl Kernel for Pde {
    fn ops(&self) -> Vec<OpId> {
        vec![self.op]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let args = cx.graph.children(node).to_vec();
        match self.request {
            | Request::At => at(cx, &args).map_or(Outcome::Pass, Outcome::Equal),
            | Request::Order => {
                let Some(problem) = args.get(..2).and_then(|a| Problem::parse(cx, a[0], a[1]))
                else {
                    return Outcome::Pass;
                };
                Outcome::Equal(cx.graph.int(i64::from(problem.order())))
            },
            | Request::KdvReflectionless | Request::DarbouxKdv => {
                let &[first, second] = args.as_slice() else {
                    return Outcome::Pass;
                };
                let found = if self.request == Request::KdvReflectionless {
                    nonlinear::kdv_reflectionless(cx, first, second)
                } else {
                    nonlinear::darboux_kdv(cx, first, second)
                };
                found.map_or(Outcome::Pass, Outcome::Pinned)
            },
            | Request::HodographSolution => {
                match args.as_slice() {
                    | &[f, g] => Outcome::Pinned(nonlinear::hodograph_solution(cx, f, g)),
                    | &[f, g, lambda, mu] => {
                        nonlinear::hodograph_decoupled(cx, f, g, lambda, mu)
                            .map_or(Outcome::Pass, Outcome::Pinned)
                    },
                    | _ => Outcome::Pass,
                }
            },
            | Request::HodographRiemann => {
                match args.as_slice() {
                    | &[n] => {
                        nonlinear::hodograph_riemann(cx, n).map_or(Outcome::Pass, Outcome::Pinned)
                    },
                    | _ => Outcome::Pass,
                }
            },
            | Request::CrumKdv | Request::GreensRobin | Request::GreensBallRobin => {
                let &[first, second] = args.as_slice() else {
                    return Outcome::Pass;
                };
                let found = match self.request {
                    | Request::CrumKdv => {
                        let Some(list) =
                            best(cx.graph, second).filter(|&l| cx.graph.op(l) == core::LIST)
                        else {
                            return Outcome::Pass;
                        };
                        let psis = cx.graph.children(list).to_vec();
                        nonlinear::crum_kdv(cx, first, &psis)
                    },
                    | Request::GreensRobin => {
                        match modes::exact_value(cx, first) {
                            #[allow(
                                clippy::cast_possible_truncation,
                                reason = "precision/range checked by caller invariants"
                            )]
                            | Some(d) => poisson::greens_robin(cx, d.round() as i64, second),
                            | None => None,
                        }
                    },
                    | _ => poisson::greens_ball_robin(cx, first, second),
                };
                found.map_or(Outcome::Pass, Outcome::Pinned)
            },
            | Request::Hodograph => {
                let &[lambda, mu] = args.as_slice() else {
                    return Outcome::Pass;
                };
                nonlinear::hodograph(cx, lambda, mu).map_or(Outcome::Pass, Outcome::Pinned)
            },
            | Request::GreensBall => {
                let &[radius, dimension] = args.as_slice() else {
                    return Outcome::Pass;
                };
                let Some(d) = modes::exact_value(cx, dimension) else {
                    return Outcome::Pass;
                };
                #[allow(
                    clippy::cast_possible_truncation,
                    reason = "precision/range checked by caller invariants"
                )]
                poisson::greens_ball(cx, radius, d.round() as i64)
                    .map_or(Outcome::Pass, Outcome::Pinned)
            },
            | Request::GreensBallNeumann => {
                let &[radius, dimension] = args.as_slice() else {
                    return Outcome::Pass;
                };
                let Some(d) = modes::exact_value(cx, dimension) else {
                    return Outcome::Pass;
                };
                #[allow(
                    clippy::cast_possible_truncation,
                    reason = "precision/range checked by caller invariants"
                )]
                poisson::greens_ball_neumann(cx, radius, d.round() as i64)
                    .map_or(Outcome::Pass, Outcome::Pinned)
            },
            | Request::GreensExteriorRobin => {
                let &[radius, h, dimension] = args.as_slice() else {
                    return Outcome::Pass;
                };
                let Some(d) = modes::exact_value(cx, dimension) else {
                    return Outcome::Pass;
                };
                #[allow(
                    clippy::cast_possible_truncation,
                    reason = "precision/range checked by caller invariants"
                )]
                poisson::greens_exterior_robin(cx, radius, h, d.round() as i64)
                    .map_or(Outcome::Pass, Outcome::Pinned)
            },
            | Request::KdvScattering => {
                let &[u0, x, t] = args.as_slice() else {
                    return Outcome::Pass;
                };
                scattering::kdv_scattering(cx, u0, x, t).map_or(Outcome::Pass, Outcome::Pinned)
            },
            | Request::PoissonIntegral => {
                let &[g, radius, dimension] = args.as_slice() else {
                    return Outcome::Pass;
                };
                let dimension = match modes::exact_value(cx, dimension) {
                    | Some(2.0) => 2,
                    | Some(3.0) => 3,
                    | _ => return Outcome::Pass,
                };
                poisson::poisson_integral(cx, g, radius, dimension)
                    .map_or(Outcome::Pass, Outcome::Pinned)
            },
            | Request::NlsSoliton => {
                let &[list] = args.as_slice() else {
                    return Outcome::Pass;
                };
                let Some(list) = best(cx.graph, list) else {
                    return Outcome::Pass;
                };
                if cx.graph.op(list) != core::LIST {
                    return Outcome::Pass;
                }
                let parameters = cx.graph.children(list).to_vec();
                nonlinear::nls_soliton(cx, &parameters).map_or(Outcome::Pass, Outcome::Pinned)
            },
            | Request::KdvSoliton | Request::SineGordonSoliton => {
                let &[first, second] = args.as_slice() else {
                    return Outcome::Pass;
                };
                let (Some(a), Some(b)) = (best(cx.graph, first), best(cx.graph, second)) else {
                    return Outcome::Pass;
                };
                if cx.graph.op(a) != core::LIST || cx.graph.op(b) != core::LIST {
                    return Outcome::Pass;
                }
                let (a, b) = (cx.graph.children(a).to_vec(), cx.graph.children(b).to_vec());
                let found = if self.request == Request::KdvSoliton {
                    nonlinear::kdv_soliton(cx, &a, &b)
                } else {
                    nonlinear::sine_gordon_soliton(cx, &a, &b)
                };
                found.map_or(Outcome::Pass, Outcome::Pinned)
            },
            | Request::ShallowWaterRiemann => {
                let &[h_l, u_l, h_r, u_r, gravity] = args.as_slice() else {
                    return Outcome::Pass;
                };
                nonlinear::riemann_shallow_water(cx, &[h_l, u_l, h_r, u_r, gravity])
                    .map_or(Outcome::Pass, Outcome::Pinned)
            },
            | Request::Green => {
                let (equation, unknown, conditions) = match *args.as_slice() {
                    | [e, u] => (e, u, None),
                    | [e, u, c] => (e, u, Some(c)),
                    | _ => return Outcome::Pass,
                };
                let Some(problem) = Problem::parse(cx, equation, unknown) else {
                    return Outcome::Pass;
                };
                let conditions = match conditions {
                    | Some(c) => {
                        match Conditions::parse(cx, &problem, c) {
                            | Some(c) => c,
                            | None => return Outcome::Pass,
                        }
                    },
                    | None => Conditions::default(),
                };
                green::greens_function(cx, &problem, &conditions)
                    .map_or(Outcome::Pass, Outcome::Pinned)
            },
            | Request::Classify => {
                let Some(problem) = args.get(..2).and_then(|a| Problem::parse(cx, a[0], a[1]))
                else {
                    return Outcome::Pass;
                };
                classify_term(cx, &problem).map_or(Outcome::Pass, Outcome::Equal)
            },
            | Request::Solve(method) => {
                let (equation, unknown, conditions) = match *args.as_slice() {
                    | [e, u] => (e, u, None),
                    | [e, u, c] => (e, u, Some(c)),
                    | _ => return Outcome::Pass,
                };
                let is_list = |cx: &mut Cx<'_>, n: NodeId| {
                    best(cx.graph, n).is_some_and(|b| cx.graph.op(b) == core::LIST)
                };
                if is_list(cx, equation) && is_list(cx, unknown) {
                    return systems::solve_system(cx, equation, unknown, conditions)
                        .map_or(Outcome::Pass, Outcome::Pinned);
                }
                let Some(problem) = Problem::parse(cx, equation, unknown) else {
                    return Outcome::Pass;
                };
                let conditions = match conditions {
                    | Some(c) => {
                        match Conditions::parse(cx, &problem, c) {
                            | Some(c) => c,
                            | None => return Outcome::Pass,
                        }
                    },
                    | None => Conditions::default(),
                };
                solve(cx, &problem, &conditions, method).map_or(Outcome::Pass, Outcome::Pinned)
            },
        }
    }
}

/// `at(f, x, a)`: substitution once `f` is free of requests involving `x`.
/// `pde_complete_integral` and `pde_separate`.
struct Frameworks {
    complete: OpId,
    separate: OpId,
}

impl Kernel for Frameworks {
    fn ops(&self) -> Vec<OpId> {
        vec![self.complete, self.separate]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let &[equation, unknown] = cx.graph.children(node) else {
            return Outcome::Pass;
        };
        let Some(p) = Problem::parse(cx, equation, unknown) else {
            return Outcome::Pass;
        };
        let found = if cx.graph.op(node) == self.complete {
            frameworks::complete_integral(cx, &p)
        } else {
            frameworks::separate(cx, &p)
        };
        found.map_or(Outcome::Pass, |rhs| {
            Outcome::Pinned(cx.graph.node(core::EQ, &[p.unknown, rhs]))
        })
    }
}

/// `laplace_disk` and `laplace_ball`.
struct Harmonic {
    disk: OpId,
    ball: OpId,
}

impl Kernel for Harmonic {
    fn ops(&self) -> Vec<OpId> {
        vec![self.disk, self.ball]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let &[f, radius, r, theta] = cx.graph.children(node) else {
            return Outcome::Pass;
        };
        let found = if cx.graph.op(node) == self.disk {
            classical::laplace_disk(cx, f, radius, r, theta)
        } else {
            classical::laplace_ball(cx, f, radius, r, theta)
        };
        found.map_or(Outcome::Pass, Outcome::Pinned)
    }
}

/// `pde_symmetries`, `pde_traveling_wave`, `pde_similarity` and
/// `noether_current`.
struct Symmetry {
    symmetries: OpId,
    traveling: OpId,
    similarity: OpId,
    noether: OpId,
    laws: OpId,
}

impl Kernel for Symmetry {
    fn ops(&self) -> Vec<OpId> {
        vec![
            self.symmetries,
            self.traveling,
            self.similarity,
            self.noether,
            self.laws,
        ]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let op = cx.graph.op(node);
        let args = cx.graph.children(node).to_vec();
        let found = (|| {
            if op == self.noether {
                let &[l, u, g] = args.as_slice() else {
                    return None;
                };
                return symmetry::noether_current(cx, l, u, g);
            }
            let (&equation, rest) = args.split_first()?;
            let (&unknown, extra) = rest.split_first()?;
            let p = Problem::parse(cx, equation, unknown)?;
            if op == self.laws {
                return conservation::conservation_laws(cx, &p);
            }
            if op == self.symmetries {
                let generators = symmetry::symmetries(cx, &p)?;
                let items: Vec<NodeId> = generators
                    .iter()
                    .map(|g| cx.graph.node(core::LIST, g))
                    .collect();
                Some(cx.graph.node(core::LIST, &items))
            } else if op == self.traveling {
                symmetry::traveling_wave(cx, &p, *extra.first()?)
            } else {
                symmetry::similarity(cx, &p, *extra.first()?)
            }
        })();
        found.map_or(Outcome::Pass, Outcome::Pinned)
    }
}

fn at(
    cx: &mut Cx<'_>,
    args: &[NodeId],
) -> Option<NodeId> {
    let &[f, x, a] = args else {
        return None;
    };
    let symbol = cx.graph.symbol_of(x)?;
    let term = best(cx.graph, f)?;
    let mut stack = vec![term];
    while let Some(n) = stack.pop() {
        let heavy = cx.graph.ops().get(cx.graph.op(n)).flags.has(OpFlags::HEAVY);
        if heavy && cx.graph.depends_on(cx.graph.find(n), symbol) {
            return None;
        }
        stack.extend_from_slice(cx.graph.children(n));
    }
    let substituted = cx.graph.substitute(term, x, a);
    Some(cx.simplify(substituted))
}

// ----------------------------------------------------------------------
// The problem: a linear decomposition of the equation
// ----------------------------------------------------------------------

/// A derivative `∂^α u`, as the count of differentiations per variable.
type Index = Vec<u32>;

struct Problem {
    /// `u(x, t, ...)`.
    unknown: NodeId,
    /// The function symbol `u`.
    function: NodeId,
    /// Independent variables, in the order of the arguments of `u`.
    vars: Vec<NodeId>,
    /// `lhs - rhs`, best form.
    residual: NodeId,
    /// Coefficient of each derivative occurring linearly.
    linear: Vec<(Index, NodeId)>,
    /// Terms free of `u`: the equation reads `Σ c_α ∂^α u + source = 0`.
    source: NodeId,
    /// Whether some term is not linear in `u` and its derivatives.
    nonlinear: bool,
    /// The derivative jets of `u` occurring, with their nodes.
    jets: Vec<(Index, NodeId)>,
}

impl Problem {
    fn parse(
        cx: &mut Cx<'_>,
        equation: NodeId,
        unknown: NodeId,
    ) -> Option<Self> {
        let unknown = best(cx.graph, unknown)?;
        if cx.graph.op(unknown) != core::APPLY {
            return None;
        }
        let children = cx.graph.children(unknown).to_vec();
        let (&function, vars) = children.split_first()?;
        if vars.is_empty() || vars.iter().any(|&v| cx.graph.symbol_of(v).is_none()) {
            return None;
        }
        let vars = vars.to_vec();
        let equation = best(cx.graph, equation)?;
        let residual = as_expression(cx.graph, equation);
        let residual = cx.simplify(residual);
        let diff = cx.graph.ops().lookup("diff")?;
        let mut problem = Self {
            unknown,
            function,
            vars,
            residual,
            linear: Vec::new(),
            source: NodeId::NONE,
            nonlinear: false,
            jets: Vec::new(),
        };
        problem.decompose(cx, diff)?;
        Some(problem)
    }

    /// If `node` is a derivative of `u`, its multi-index.
    fn index_of(
        &self,
        graph: &Graph,
        diff: OpId,
        node: NodeId,
    ) -> Option<Index> {
        if node == self.unknown {
            return Some(vec![0; self.vars.len()]);
        }
        if graph.op(node) != diff {
            return None;
        }
        let &[inner, x] = graph.children(node) else {
            return None;
        };
        let mut index = self.index_of(graph, diff, inner)?;
        let k = self.vars.iter().position(|&v| graph.same(v, x))?;
        index[k] = index[k].checked_add(1)?;
        Some(index)
    }

    fn decompose(
        &mut self,
        cx: &mut Cx<'_>,
        diff: OpId,
    ) -> Option<()> {
        let graph = &mut *cx.graph;
        let mut gens = Gens::default();
        let poly = from_term(
            graph,
            &mut gens,
            self.residual,
            Limits {
                terms: 512,
                exponent: 8,
            },
        )?;
        // Generators that are jets of u.
        let mut jet_of: HashMap<u32, Index> = HashMap::new();
        for g in 0..u32::try_from(gens.len()).ok()? {
            let Some(node) = gens.node(g) else {
                continue;
            };
            if let Some(index) = self.index_of(graph, diff, node) {
                jet_of.insert(g, index.clone());
                if !self.jets.iter().any(|(i, _)| *i == index) {
                    self.jets.push((index, node));
                }
            } else if graph.depends_on(graph.find(node), graph.symbol_of(self.function)?) {
                // u hidden inside a function: sin(u), exp(u_x), ...
                self.nonlinear = true;
            }
        }
        let mut linear: Vec<(Index, Poly)> = Vec::new();
        let mut source = Poly::zero();
        for (mono, coeff) in poly.terms() {
            let mut jet = None;
            let mut rest = Vec::new();
            let mut degree = 0_u32;
            for &(g, e) in mono {
                if let Some(index) = jet_of.get(&g) {
                    degree = degree.saturating_add(e);
                    jet = Some(index.clone());
                } else {
                    rest.push((g, e));
                }
            }
            let term = Poly::monomial(rest, coeff.clone());
            match (jet, degree) {
                | (None, _) => source = source.add(&term),
                | (Some(index), 1) => {
                    match linear.iter_mut().find(|(i, _)| *i == index) {
                        | Some((_, c)) => *c = c.add(&term),
                        | None => linear.push((index, term)),
                    }
                },
                | _ => self.nonlinear = true,
            }
        }
        for (index, coeff) in linear {
            let c = to_term(cx.graph, &gens, &coeff);
            let c = cx.simplify(c);
            self.linear.push((index, c));
        }
        self.source = to_term(cx.graph, &gens, &source);
        self.source = cx.simplify(self.source);
        Some(())
    }

    fn order(&self) -> u32 {
        self.jets
            .iter()
            .map(|(i, _)| i.iter().sum::<u32>())
            .max()
            .unwrap_or(0)
    }

    const fn dimension(&self) -> usize {
        self.vars.len()
    }

    /// Coefficient of `∂^α u` (zero when absent).
    fn coefficient(
        &self,
        graph: &mut Graph,
        index: &[u32],
    ) -> NodeId {
        self.linear
            .iter()
            .find(|(i, _)| i == index)
            .map_or_else(|| graph.int(0), |&(_, c)| c)
    }

    fn unit(
        &self,
        k: usize,
        order: u32,
    ) -> Index {
        let mut index = vec![0; self.vars.len()];
        index[k] = order;
        index
    }

    /// Index of the time variable: `t` if present, else the last one.
    fn time(
        &self,
        graph: &Graph,
    ) -> usize {
        self.vars
            .iter()
            .position(|&v| {
                graph
                    .symbol_of(v)
                    .is_some_and(|s| graph.interner().symbol_name(s) == "t")
            })
            .unwrap_or_else(|| self.vars.len().saturating_sub(1))
    }

    fn homogeneous(
        &self,
        graph: &Graph,
    ) -> bool {
        graph.number_of(self.source).is_some_and(Number::is_zero)
    }

    /// Whether only the given derivatives occur (others have no term).
    fn only(
        &self,
        graph: &Graph,
        allowed: &[Index],
    ) -> bool {
        self.linear
            .iter()
            .all(|(i, c)| allowed.contains(i) || graph.number_of(*c).is_some_and(Number::is_zero))
    }

    /// Whether `node` is free of every independent variable.
    fn constant(
        &self,
        graph: &Graph,
        node: NodeId,
    ) -> bool {
        self.vars.iter().all(|&v| {
            graph
                .symbol_of(v)
                .is_none_or(|s| !graph.depends_on(graph.find(node), s))
        })
    }
}

/// The time derivative order and spatial Laplacian structure of an
/// evolution equation `a ∂_t^k u = b Δu + c u + source`.
struct Evolution {
    time: usize,
    /// Order of the time derivative (1 or 2).
    order: u32,
    /// `b / a`: diffusivity or squared wave speed (per spatial variable,
    /// all equal).
    speed: NodeId,
    /// `c / a`: coefficient of `u` itself.
    potential: NodeId,
}

/// Sign of a real-nonzero-definite symbolic expression when `Facts` has no
/// assumptions: e.g. `c^2` or `4*c^2` is positive, `-4*c^2` is negative.
/// Returns `None` if `I` appears or the sign depends on parameter signs.
fn definite_sign(
    graph: &Graph,
    node: NodeId,
) -> Option<i8> {
    if graph.number_of(node).is_some_and(Number::is_zero) {
        return Some(0);
    }
    let facts = graph.facts(node);
    if facts.has(Facts::POSITIVE) {
        return Some(1);
    }
    if facts.has(Facts::NEGATIVE) {
        return Some(-1);
    }
    if let Some(n) = graph.number_of(node) {
        let v = n.to_f64();
        return if v > 0.0 {
            Some(1)
        } else if v < 0.0 {
            Some(-1)
        } else {
            Some(0)
        };
    }
    if let Some(i_op) = graph.ops().lookup("I") {
        let mut stack = vec![node];
        while let Some(m) = stack.pop() {
            if graph.op(m) == i_op {
                return None;
            }
            stack.extend_from_slice(graph.children(m));
        }
    }
    match graph.op(node) {
        | op if op == core::POW => {
            let &[base, exp] = graph.children(node) else {
                return None;
            };
            let exp_val = graph.number_of(exp).and_then(Number::to_rational)?;
            if exp_val.is_integer() && !num_traits::Zero::is_zero(&exp_val) {
                if num_integer::Integer::is_even(exp_val.numer())
                    && !graph.number_of(base).is_some_and(Number::is_zero)
                {
                    return Some(1);
                }
                if !num_integer::Integer::is_even(exp_val.numer()) {
                    return definite_sign(graph, base);
                }
            }
            None
        },
        | op if op == core::MUL => {
            let mut sign = 1i8;
            for &child in graph.children(node) {
                let s = definite_sign(graph, child)?;
                if s == 0 {
                    return Some(0);
                }
                sign *= s;
            }
            Some(sign)
        },
        | op if op == core::ADD => {
            let mut common: Option<i8> = None;
            for &child in graph.children(node) {
                let s = definite_sign(graph, child)?;
                if s == 0 {
                    continue;
                }
                match common {
                    | None => common = Some(s),
                    | Some(prev) if prev == s => {},
                    | _ => return None,
                }
            }
            common.or(Some(0))
        },
        | _ => None,
    }
}

fn evolution(
    cx: &mut Cx<'_>,
    p: &Problem,
) -> Option<Evolution> {
    let time = p.time(cx.graph);
    let (mut order, mut a) = (0, NodeId::NONE);
    for k in [1, 2] {
        let index = p.unit(time, k);
        let c = p.coefficient(cx.graph, &index);
        if !cx.graph.number_of(c).is_some_and(Number::is_zero) {
            if order != 0 {
                return None;
            }
            order = k;
            a = c;
        }
    }
    if order == 0 || p.dimension() < 2 {
        return None;
    }
    let mut allowed = vec![p.unit(time, order), vec![0; p.dimension()]];
    let mut speed = None;
    for k in (0..p.dimension()).filter(|&k| k != time) {
        let index = p.unit(k, 2);
        let b = p.coefficient(cx.graph, &index);
        // a u_t + b' u_xx = 0  =>  u_t = (-b'/a) u_xx
        let a_inv = powi(cx.graph, a, -1);
        let ratio = mul(cx.graph, &[b, a_inv]);
        let ratio = neg(cx.graph, ratio);
        let ratio = cx.simplify(ratio);
        if cx.graph.number_of(ratio).is_some_and(Number::is_zero) {
            return None;
        }
        match speed {
            | None => speed = Some(ratio),
            | Some(s) => {
                let difference = sub(cx.graph, s, ratio);
                if !cx.is_zero(difference) {
                    return None;
                }
            },
        }
        allowed.push(index);
    }
    if !p.only(cx.graph, &allowed) || p.nonlinear {
        return None;
    }
    let speed = speed?;
    if order == 2 && definite_sign(cx.graph, speed) != Some(1) {
        // u_tt = -u_xx is Laplace's equation, and a*u_xx + b*u_yy with
        // unknown-sign parameters is not unconditionally a wave.
        return None;
    }
    let c = p.coefficient(cx.graph, &vec![0; p.dimension()]);
    let a_inv = powi(cx.graph, a, -1);
    let potential = mul(cx.graph, &[c, a_inv]);
    let potential = neg(cx.graph, potential);
    let potential = cx.simplify(potential);
    Some(Evolution {
        time,
        order,
        speed,
        potential,
    })
}

// ----------------------------------------------------------------------
// Conditions
// ----------------------------------------------------------------------

/// `∂^α u = value` on the hyperplane `vars[on] = point`.
#[derive(Clone, Debug)]
struct Condition {
    on: usize,
    point: NodeId,
    derivative: Index,
    value: NodeId,
    /// `Some(h)` for a Robin condition `∂u/∂x + h u = value` (the
    /// derivative is then the first one in the variable `on`).
    robin: Option<NodeId>,
}

#[derive(Clone, Debug, Default)]
struct Conditions(Vec<Condition>);

impl Conditions {
    fn parse(
        cx: &mut Cx<'_>,
        p: &Problem,
        list: NodeId,
    ) -> Option<Self> {
        let list = best(cx.graph, list)?;
        if cx.graph.op(list) != core::LIST {
            return None;
        }
        let mut out = Vec::new();
        for condition in cx.graph.children(list).to_vec() {
            out.push(Self::parse_one(cx, p, condition)?);
        }
        Some(Self(out))
    }

    /// If `node` is a value `u(.., a, ..)` or a derivative `at(∂u, x, a)` on
    /// a coordinate hyperplane: `(variable, point, derivative)`.
    fn atom_of(
        cx: &Cx<'_>,
        p: &Problem,
        node: NodeId,
    ) -> Option<(usize, NodeId, Index)> {
        let diff = cx.graph.ops().lookup("diff")?;
        let at = cx.graph.ops().lookup("at")?;
        if cx.graph.op(node) == core::APPLY {
            let args = cx.graph.children(node).to_vec();
            if args.first() != Some(&p.function) || args.len() != p.vars.len() + 1 {
                return None;
            }
            let differing: Vec<usize> = (0..p.vars.len())
                .filter(|&k| !cx.graph.same(args[k + 1], p.vars[k]))
                .collect();
            let &[on] = differing.as_slice() else {
                return None;
            };
            Some((on, args[on + 1], vec![0; p.vars.len()]))
        } else if cx.graph.op(node) == at {
            let &[inner, x, point] = cx.graph.children(node) else {
                return None;
            };
            let derivative = p.index_of(cx.graph, diff, inner)?;
            let on = p.vars.iter().position(|&v| cx.graph.same(v, x))?;
            Some((on, point, derivative))
        } else {
            None
        }
    }

    /// One condition: `atom = value`, or a linear relation between the
    /// value and the first derivative on one hyperplane (Robin).
    fn parse_one(
        cx: &mut Cx<'_>,
        p: &Problem,
        condition: NodeId,
    ) -> Option<Condition> {
        let &[target, value] = cx.graph.children(condition) else {
            return None;
        };
        if cx.graph.op(condition) != core::EQ {
            return None;
        }
        let u_symbol = cx.graph.symbol_of(p.function)?;
        if let Some((on, point, derivative)) = Self::atom_of(cx, p, target) {
            let mut c = Condition {
                on,
                point,
                derivative,
                value,
                robin: None,
            };
            // ∂u/∂x = rest - h u(a): a Robin condition.
            if c.derivative == p.unit(on, 1) && cx.graph.depends_on(cx.graph.find(value), u_symbol)
            {
                let atom = cx.graph.substitute(p.unknown, p.vars[on], point);
                let k = derivative_by_node(cx, value, atom)?;
                let ka = mul(cx.graph, &[k, atom]);
                let rest = sub(cx.graph, value, ka);
                let rest = cx.simplify(rest);
                if !cx.graph.depends_on(cx.graph.find(rest), u_symbol) {
                    c.robin = Some(neg(cx.graph, k));
                    c.value = rest;
                }
            }
            return Some(c);
        }
        // A sum of atoms: α ∂u/∂x + β u = value.
        let expression = as_expression(cx.graph, condition);
        let expression = cx.simplify(expression);
        let mut atoms: Vec<(NodeId, usize, NodeId, Index)> = Vec::new();
        let mut stack = vec![expression];
        while let Some(n) = stack.pop() {
            if let Some((on, point, derivative)) = Self::atom_of(cx, p, n) {
                if !atoms.iter().any(|a| a.0 == n) {
                    atoms.push((n, on, point, derivative));
                }
                continue;
            }
            stack.extend_from_slice(cx.graph.children(n));
        }
        let split = |cx: &mut Cx<'_>, e: NodeId, atom: NodeId| -> Option<(NodeId, NodeId)> {
            let k = derivative_by_node(cx, e, atom)?;
            let ka = mul(cx.graph, &[k, atom]);
            let rest = sub(cx.graph, e, ka);
            Some((k, cx.simplify(rest)))
        };
        match atoms.as_slice() {
            | [(a, on, point, derivative)] => {
                let (k, rest) = split(cx, expression, *a)?;
                let minus = neg(cx.graph, rest);
                let v = util::div(cx, minus, k);
                let v = cx.simplify(v);
                Some(Condition {
                    on: *on,
                    point: *point,
                    derivative: derivative.clone(),
                    value: v,
                    robin: None,
                })
            },
            | [(a, on, point, da), (b, on_b, point_b, db)] => {
                if on != on_b || !cx.graph.same(*point, *point_b) {
                    return None;
                }
                let zero = vec![0; p.vars.len()];
                let first = p.unit(*on, 1);
                let (d_atom, u_atom) = if *da == first && *db == zero {
                    (*a, *b)
                } else if *db == first && *da == zero {
                    (*b, *a)
                } else {
                    return None;
                };
                let (k_d, rest) = split(cx, expression, d_atom)?;
                let (k_u, rest) = split(cx, rest, u_atom)?;
                let h = util::div(cx, k_u, k_d);
                let h = cx.simplify(h);
                let minus = neg(cx.graph, rest);
                let v = util::div(cx, minus, k_d);
                let v = cx.simplify(v);
                Some(Condition {
                    on: *on,
                    point: *point,
                    derivative: first,
                    value: v,
                    robin: Some(h),
                })
            },
            | _ => None,
        }
    }

    /// Whether some condition is of Robin type.
    fn has_robin(&self) -> bool {
        self.0.iter().any(|c| c.robin.is_some())
    }

    fn find(
        &self,
        graph: &Graph,
        on: usize,
        derivative: &[u32],
        point: Option<NodeId>,
    ) -> Option<&Condition> {
        self.0.iter().find(|c| {
            c.on == on && c.derivative == derivative && point.is_none_or(|p| graph.same(p, c.point))
        })
    }

    const fn is_empty(&self) -> bool {
        self.0.is_empty()
    }
}

// ----------------------------------------------------------------------
// Classification
// ----------------------------------------------------------------------

fn symbol_term(
    graph: &mut Graph,
    name: &str,
) -> NodeId {
    graph.sym(name)
}

fn boolean(
    graph: &mut Graph,
    value: bool,
) -> NodeId {
    let op = graph.ops().lookup(if value { "true" } else { "false" });
    match op {
        | Some(op) => graph.node(op, &[]),
        | None => graph.int(i64::from(value)),
    }
}

/// The type of the equation, by the usual names.
fn kind(
    cx: &mut Cx<'_>,
    p: &Problem,
) -> &'static str {
    let order = p.order();
    let has_i = |graph: &Graph, n: NodeId| {
        let i = graph.ops().lookup("I");
        let mut stack = vec![n];
        while let Some(m) = stack.pop() {
            if Some(graph.op(m)) == i {
                return true;
            }
            stack.extend_from_slice(graph.children(m));
        }
        false
    };
    if order == 1 {
        return if p.nonlinear {
            "burgers"
        } else {
            "transport"
        };
    }
    if order == 4 && !p.nonlinear {
        return if spectral::evolution_time(cx, p).is_some() {
            "beam"
        } else {
            "biharmonic"
        };
    }
    if order != 2 {
        return "unknown";
    }
    if p.nonlinear {
        return "nonlinear";
    }
    let zero_index = vec![0; p.dimension()];
    let has_u = !{
        let c = p.coefficient(cx.graph, &zero_index);
        cx.graph.number_of(c).is_some_and(Number::is_zero)
    };
    if let Some(e) = evolution(cx, p) {
        let time = p.time(cx.graph);
        let a = p.coefficient(cx.graph, &p.unit(time, e.order));
        return match (e.order, has_i(cx.graph, a) || has_i(cx.graph, e.speed)) {
            | (1, true) => "schrodinger",
            | (1, false) => "heat",
            | (_, _) if has_u => "klein_gordon",
            | _ => "wave",
        };
    }
    if let Some(t) = spectral::evolution_time(cx, p) {
        let second = p.coefficient(cx.graph, &p.unit(t, 2));
        let first = p.coefficient(cx.graph, &p.unit(t, 1));
        let drift = (0..p.dimension()).filter(|&j| j != t).any(|j| {
            let c = p.coefficient(cx.graph, &p.unit(j, 1));
            !cx.graph.number_of(c).is_some_and(Number::is_zero)
        });
        let nonzero = |graph: &Graph, n: NodeId| !graph.number_of(n).is_some_and(Number::is_zero);
        if nonzero(cx.graph, second) && nonzero(cx.graph, first) {
            return "telegraph";
        }
        if nonzero(cx.graph, first) && !nonzero(cx.graph, second) && drift {
            return "advection_diffusion";
        }
    }
    // All pure second derivatives with one sign (or identical nonzero
    // coefficients), no mixed or first ones.
    let mut signs = Vec::new();
    let mut coeffs = Vec::new();
    let mut allowed = vec![zero_index];
    for k in 0..p.dimension() {
        let index = p.unit(k, 2);
        let c = p.coefficient(cx.graph, &index);
        coeffs.push(c);
        signs.push(definite_sign(cx.graph, c).unwrap_or(0));
        allowed.push(index);
    }
    let same_sign = signs.iter().all(|&s| s != 0 && s == signs[0]);
    let all_equal_nonzero = coeffs.first().is_some_and(|&first| {
        !cx.graph.number_of(first).is_some_and(Number::is_zero)
            && coeffs[1..].iter().all(|&c| {
                let diff = sub(cx.graph, c, first);
                cx.is_zero(diff)
            })
    });
    if p.only(cx.graph, &allowed) && (same_sign || all_equal_nonzero) {
        return match (has_u, p.homogeneous(cx.graph)) {
            | (true, _) => "helmholtz",
            | (false, true) => "laplace",
            | (false, false) => "poisson",
        };
    }
    "unknown"
}

/// Hyperbolic, parabolic or elliptic by the discriminant of the principal
/// part (two variables), or by the signs of the pure second derivatives.
fn character(
    cx: &mut Cx<'_>,
    p: &Problem,
) -> &'static str {
    match p.order() {
        | 1 => return "first_order",
        | 2 => {},
        | _ => return "higher_order",
    }
    let n = p.dimension();
    if n == 2 {
        // B² - 4AC with A, B, C the coefficients of u_xx, u_xy, u_yy.
        let a = p.coefficient(cx.graph, &[2, 0]);
        let b = p.coefficient(cx.graph, &[1, 1]);
        let c = p.coefficient(cx.graph, &[0, 2]);
        let b2 = powi(cx.graph, b, 2);
        let four = cx.graph.int(-4);
        let ac = mul(cx.graph, &[four, a, c]);
        let d = add(cx.graph, &[b2, ac]);
        let d = cx.simplify(d);
        return match definite_sign(cx.graph, d) {
            | Some(0) => "parabolic",
            | Some(1) => "hyperbolic",
            | Some(-1) => "elliptic",
            | _ => "mixed",
        };
    }
    let mut mixed = false;
    let mut signs = Vec::with_capacity(n);
    for k in 0..n {
        let c = p.coefficient(cx.graph, &p.unit(k, 2));
        signs.push(definite_sign(cx.graph, c).unwrap_or(2));
        for j in k + 1..n {
            let mut index = vec![0; n];
            index[k] = 1;
            index[j] = 1;
            let c = p.coefficient(cx.graph, &index);
            mixed |= !cx.graph.number_of(c).is_some_and(Number::is_zero);
        }
    }
    if mixed || signs.contains(&2) {
        return "mixed";
    }
    let positive = signs.iter().filter(|&&s| s == 1).count();
    let negative = signs.iter().filter(|&&s| s == -1).count();
    let zero = signs.iter().filter(|&&s| s == 0).count();
    match (positive, negative, zero) {
        | (_, 0, 0) | (0, _, 0) => "elliptic",
        | (1, _, 0) | (_, 1, 0) => "hyperbolic",
        | (_, _, 1) => "parabolic",
        | _ => "mixed",
    }
}

fn classify_term(
    cx: &mut Cx<'_>,
    p: &Problem,
) -> Option<NodeId> {
    let kind = kind(cx, p);
    let character = character(cx, p);
    let methods: &[&str] = match kind {
        | "transport" => &["characteristics"],
        | "burgers" => &["characteristics", "hopf_cole"],
        | "heat" => {
            &[
                "separation_of_variables",
                "fourier_transform",
                "heat_kernel",
                "images",
            ]
        },
        | "wave" => {
            &[
                "dalembert",
                "separation_of_variables",
                "kirchhoff",
                "descent",
                "images",
            ]
        },
        | "laplace" => &["separation_of_variables", "greens_function", "images"],
        | "poisson" | "helmholtz" => &["greens_function", "separation_of_variables", "images"],
        | "schrodinger" => &["fourier_transform", "separation_of_variables"],
        | "klein_gordon" => &["plane_waves", "separation_of_variables", "riemann"],
        | "telegraph" => &["separation_of_variables", "riemann"],
        | "advection_diffusion" => {
            &[
                "gauge_transformation",
                "heat_kernel",
                "separation_of_variables",
            ]
        },
        | "beam" | "biharmonic" => &["separation_of_variables"],
        | _ => &[],
    };
    let graph = &mut *cx.graph;
    let kind_node = symbol_term(graph, kind);
    let order = graph.int(i64::from(p.order()));
    let dimension = graph.int(i64::try_from(p.dimension()).ok()?);
    let linear = boolean(graph, !p.nonlinear);
    let homogeneous = boolean(graph, p.homogeneous(graph));
    let character = symbol_term(graph, character);
    let methods: Vec<NodeId> = methods.iter().map(|m| symbol_term(graph, m)).collect();
    let methods = graph.node(core::LIST, &methods);
    Some(graph.node(
        core::LIST,
        &[
            kind_node,
            order,
            dimension,
            linear,
            homogeneous,
            character,
            methods,
        ],
    ))
}

// ----------------------------------------------------------------------
// Solving
// ----------------------------------------------------------------------

fn solve(
    cx: &mut Cx<'_>,
    p: &Problem,
    conditions: &Conditions,
    method: Method,
) -> Option<NodeId> {
    let classical = if conditions.has_robin() {
        // Robin conditions on a half-line (heat kernels with the Robin image).
        if matches!(method, Method::Any | Method::Heat | Method::Fourier) && kind(cx, p) == "heat" {
            let found = diffusion::parabolic(cx, p, conditions);
            let found = if found.is_none() && method == Method::Any {
                laplace::signalling(cx, p, conditions)
            } else {
                found
            };
            found.map(|solution| cx.graph.node(core::EQ, &[p.unknown, solution]))
        } else if matches!(
            method,
            Method::Any | Method::Dalembert | Method::Wave | Method::SecondOrder
        ) && kind(cx, p) == "wave"
        {
            classical::wave_half_line_robin(cx, p, conditions)
                .map(|solution| cx.graph.node(core::EQ, &[p.unknown, solution]))
        } else {
            None
        }
    } else {
        solve_classical(cx, p, conditions, method)
    };
    if classical.is_some() {
        return classical;
    }
    let general = matches!(
        method,
        Method::Any
            | Method::Separation
            | Method::Heat
            | Method::Wave
            | Method::Laplace
            | Method::Poisson
            | Method::Helmholtz
            | Method::Schrodinger
            | Method::KleinGordon
            | Method::SecondOrder
    );
    if !general {
        return None;
    }
    let solution = spectral::solve_box(cx, p, conditions)
        .or_else(|| curvilinear::solve(cx, p, conditions))
        .or_else(|| sturm::solve(cx, p, conditions))?;
    Some(cx.graph.node(core::EQ, &[p.unknown, solution]))
}

fn solve_classical(
    cx: &mut Cx<'_>,
    p: &Problem,
    conditions: &Conditions,
    method: Method,
) -> Option<NodeId> {
    use Method::Any;
    use Method::Burgers;
    use Method::Characteristics;
    use Method::Dalembert;
    use Method::Fourier;
    use Method::Green;
    use Method::Heat;
    use Method::Helmholtz;
    use Method::KleinGordon;
    use Method::Laplace;
    use Method::Poisson;
    use Method::Schrodinger;
    use Method::SecondOrder;
    use Method::Separation;
    use Method::Wave;
    let kind = kind(cx, p);
    // The dimension-free names stand for every method of their family.
    let try_method = |m: Method| {
        method == Any || method == m || (method == Wave && matches!(m, Dalembert | SecondOrder))
    };
    let mut solution = if p.nonlinear && (try_method(Characteristics) || try_method(Burgers)) {
        // Hopf–Cole for the viscous Burgers equation, Riemann problems.
        nonlinear::solve(cx, p, conditions)
    } else {
        None
    };
    if solution.is_none() && p.order() == 1 && (try_method(Characteristics) || try_method(Burgers))
    {
        solution = characteristics(cx, p, conditions);
    }
    if solution.is_none() && kind == "wave" {
        if solution.is_none()
            && p.dimension() == 2
            && (try_method(Dalembert) || try_method(SecondOrder))
        {
            solution = dalembert(cx, p, conditions);
        }
        if solution.is_none() && p.dimension() == 4 && try_method(Wave) {
            solution = kirchhoff(cx, p, conditions);
        }
    }
    if solution.is_none()
        && kind == "heat"
        && solution.is_none()
        && (try_method(Fourier) || try_method(Heat))
    {
        solution = heat_kernel(cx, p, conditions);
    }
    if solution.is_none()
        && kind == "schrodinger"
        && (try_method(Fourier) || try_method(Schrodinger))
    {
        solution = schrodinger(cx, p, conditions);
    }
    if solution.is_none()
        && kind == "klein_gordon"
        && try_method(KleinGordon)
        && conditions.is_empty()
    {
        solution = klein_gordon(cx, p);
    }
    if solution.is_none() && kind == "laplace" && (try_method(Separation) || try_method(Laplace)) {
        solution = laplace_box(cx, p, conditions);
    }
    if solution.is_none() && method == Any && conditions.is_empty() && !p.nonlinear {
        solution = direct_integration(cx, p).or_else(|| polynomial_particular(cx, p));
    }
    if solution.is_none()
        && matches!(kind, "poisson" | "laplace" | "helmholtz")
        && (try_method(Green) || try_method(Poisson) || try_method(Helmholtz))
    {
        solution = if conditions.is_empty() {
            green(cx, p)
        } else {
            elliptic::half_space(cx, p, conditions)
        };
    }
    if solution.is_none() && matches!(method, Any | Heat | Fourier | Schrodinger) {
        solution = diffusion::similarity(cx, p, conditions)
            .or_else(|| diffusion::parabolic(cx, p, conditions));
    }
    if solution.is_none() && method == Any {
        solution = classical::wave_half_line(cx, p, conditions);
    }
    if solution.is_none() && matches!(method, Any | Dalembert | Wave | SecondOrder | KleinGordon) {
        solution = waves::wave(cx, p, conditions);
    }
    if solution.is_none() && matches!(method, Any | Dalembert | KleinGordon | SecondOrder) {
        // Laplace transform in time: boundary-driven signalling on a half-line.
        solution = laplace::signalling(cx, p, conditions);
    }
    if solution.is_none() && method == Any {
        // The Fourier-symbol fallback: last resort on whole space.
        solution = frameworks::fourier_evolution(cx, p, conditions);
    }
    if solution.is_none() && method == Any && conditions.is_empty() && p.order() == 1 && p.nonlinear
    {
        solution = frameworks::complete_integral(cx, p);
    }
    let solution = solution?;
    Some(cx.graph.node(core::EQ, &[p.unknown, solution]))
}

/// A fresh symbol named `stem` if that name is free in `term`, else a
/// numbered variant.
fn dummy(
    cx: &mut Cx<'_>,
    p: &Problem,
    stem: &str,
) -> (NodeId, SymbolId) {
    let graph = &mut *cx.graph;
    let candidate = graph.interner_mut().symbol(stem);
    let used = graph.depends_on(graph.find(p.residual), candidate)
        || p.vars
            .iter()
            .any(|&v| graph.symbol_of(v) == Some(candidate));
    let symbol = if used {
        graph.interner_mut().fresh_symbol(stem)
    } else {
        candidate
    };
    (graph.symbol_node(symbol), symbol)
}

fn apply_function(
    graph: &mut Graph,
    name: &str,
    argument: NodeId,
) -> NodeId {
    let f = graph.sym(name);
    graph.node(core::APPLY, &[f, argument])
}

/// First-order equations: `a u_x + b u_y + c u = f` with constant `a`, `b`,
/// `c`; `a(x, y) u_x + b(x, y) u_y = 0` through the characteristic ODE;
/// and quasi-linear `u_t + a(u) u_x = 0` (Burgers) by its implicit
/// solution.
fn characteristics(
    cx: &mut Cx<'_>,
    p: &Problem,
    conditions: &Conditions,
) -> Option<NodeId> {
    if p.dimension() < 2 {
        return None;
    }
    if p.dimension() > 2 {
        return if p.nonlinear {
            None
        } else {
            transport_n(cx, p, conditions)
        };
    }
    if p.nonlinear {
        return quasilinear(cx, p, conditions);
    }
    let (x, y) = (p.vars[0], p.vars[1]);
    let a = p.coefficient(cx.graph, &[1, 0]);
    let b = p.coefficient(cx.graph, &[0, 1]);
    let c = p.coefficient(cx.graph, &[0, 0]);
    if !p.only(cx.graph, &[vec![1, 0], vec![0, 1], vec![0, 0]]) {
        return None;
    }
    let f = neg(cx.graph, p.source);
    let f = cx.simplify(f);
    let zero = |graph: &Graph, n: NodeId| graph.number_of(n).is_some_and(Number::is_zero);
    if p.constant(cx.graph, a) && p.constant(cx.graph, b) && p.constant(cx.graph, c) {
        // Swap the roles of x and y if u_x is absent.
        let (a, b, x, y) = if zero(cx.graph, a) {
            (b, a, y, x)
        } else {
            (a, b, x, y)
        };
        if zero(cx.graph, a) {
            return None;
        }
        let (xi, xi_symbol) = dummy(cx, p, "xi");
        let _ = xi_symbol;
        // Along y = (b x - ξ)/a, du/dx + (c/a) u = f/a.
        let inverse_a = powi(cx.graph, a, -1);
        let bx = mul(cx.graph, &[b, x]);
        let numerator = sub(cx.graph, bx, xi);
        let y_on = mul(cx.graph, &[numerator, inverse_a]);
        let f_on = cx.graph.substitute(f, y, y_on);
        let rate = mul(cx.graph, &[c, inverse_a]);
        let rate = cx.simplify(rate);
        let exp = cx.graph.ops().lookup("exp")?;
        let rate_x = mul(cx.graph, &[rate, x]);
        let growth = cx.graph.node(exp, &[rate_x]);
        let decay = {
            let minus = neg(cx.graph, rate_x);
            cx.graph.node(exp, &[minus])
        };
        let integrand = mul(cx.graph, &[f_on, inverse_a, growth]);
        let integrand = cx.simplify(integrand);
        let particular = if zero(cx.graph, integrand) {
            cx.graph.int(0)
        } else {
            antiderivative(cx, integrand, x)?
        };
        // ξ = b x - a y
        let ay = mul(cx.graph, &[a, y]);
        let invariant = sub(cx.graph, bx, ay);
        let invariant = cx.simplify(invariant);
        let particular = cx.graph.substitute(particular, xi, invariant);
        let arbitrary = apply_function(cx.graph, "F", invariant);
        let inside = add(cx.graph, &[particular, arbitrary]);
        let solution = mul(cx.graph, &[decay, inside]);
        let solution = cx.simplify(solution);
        if !verified(cx, p, solution) {
            return None;
        }
        return apply_initial_data(cx, p, conditions, solution, invariant);
    }
    // Variable coefficients: dy/dx = b/a.
    if zero(cx.graph, a) {
        return None;
    }
    if !zero(cx.graph, c) || !zero(cx.graph, f) {
        return lagrange_charpit_linear(cx, p, conditions, a, b, c, f);
    }
    let a_inv = powi(cx.graph, a, -1);
    let slope = mul(cx.graph, &[b, a_inv]);
    let slope = cx.simplify(slope);
    let y_symbol = cx.graph.symbol_of(y)?;
    let big_y = {
        let name = format!("{}_char", cx.graph.interner().symbol_name(y_symbol));
        let function = cx.graph.sym(&name);
        cx.graph.node(core::APPLY, &[function, x])
    };
    let slope_in_y = cx.graph.substitute(slope, y, big_y);
    let diff = cx.graph.ops().lookup("diff")?;
    let dsolve = cx.graph.ops().lookup("dsolve")?;
    let dy = cx.graph.node(diff, &[big_y, x]);
    let ode = cx.graph.node(core::EQ, &[dy, slope_in_y]);
    let request = cx.graph.node(dsolve, &[ode, big_y]);
    // The ODE is solved by its own kernel in a nested run.
    let solved = cx.simplify(request);
    if cx.graph.op(solved) != core::EQ {
        return None;
    }
    let relation = as_expression(cx.graph, solved);
    let relation = cx.graph.replace_subterm(relation, big_y, y);
    let constant = cx.graph.sym("C1");
    let invariant = *solve_for(cx.graph, relation, constant, 0)?.first()?;
    let invariant = cx.simplify(invariant);
    if !p.constant(cx.graph, invariant) {
        let solution = apply_function(cx.graph, "F", invariant);
        return apply_initial_data(cx, p, conditions, solution, invariant);
    }
    None
}

/// `∂^α u = f` (a single derivative, constant coefficient): `f`
/// integrated `α_k` times in each variable, plus `x_k^j F_kj(other
/// variables)` for every `j < α_k`.
fn direct_integration(
    cx: &mut Cx<'_>,
    p: &Problem,
) -> Option<NodeId> {
    let terms: Vec<(Index, NodeId)> = p
        .linear
        .iter()
        .filter(|(_, c)| cx.graph.number_of(*c).is_none_or(|v| !v.is_zero()))
        .cloned()
        .collect();
    let [(index, coefficient)] = terms.as_slice() else {
        return None;
    };
    if index.iter().all(|&k| k == 0) || !p.constant(cx.graph, *coefficient) {
        return None;
    }
    let minus = neg(cx.graph, p.source);
    let inverse = powi(cx.graph, *coefficient, -1);
    let mut value = mul(cx.graph, &[minus, inverse]);
    value = cx.simplify(value);
    for (k, &order) in index.iter().enumerate() {
        for _ in 0..order {
            value = if cx.graph.number_of(value).is_some_and(Number::is_zero) {
                value
            } else {
                antiderivative(cx, value, p.vars[k])?
            };
        }
    }
    let mut pieces = vec![value];
    let mut count = 0;
    for (k, &order) in index.iter().enumerate() {
        let others: Vec<NodeId> = p
            .vars
            .iter()
            .enumerate()
            .filter(|&(j, _)| j != k)
            .map(|(_, &v)| v)
            .collect();
        for j in 0..order {
            count += 1;
            let name = cx.graph.sym(&format!("F{count}"));
            let mut args = vec![name];
            args.extend(&others);
            let arbitrary = cx.graph.node(core::APPLY, &args);
            let e = cx.graph.int(i64::from(j));
            let power = cx.graph.node(core::POW, &[p.vars[k], e]);
            pieces.push(mul(cx.graph, &[power, arbitrary]));
        }
    }
    let solution = add(cx.graph, &pieces);
    let solution = cx.simplify(solution);
    let sample = with_sample_function(cx, solution)?;
    verified(cx, p, sample).then_some(solution)
}

/// A polynomial particular solution of a constant-coefficient linear
/// equation with a polynomial source (`Δu = x² + y²`, say): the ansatz of
/// total degree `deg f + order` with undetermined rational coefficients.
fn polynomial_particular(
    cx: &mut Cx<'_>,
    p: &Problem,
) -> Option<NodeId> {
    if p.homogeneous(cx.graph)
        || p.linear.iter().any(|(_, c)| {
            cx.graph
                .number_of(*c)
                .and_then(Number::to_rational)
                .is_none()
        })
    {
        return None;
    }
    let mut gens = crate::rules::poly::repr::Gens::default();
    let indices: Vec<u32> = p.vars.iter().map(|&v| gens.index(cx.graph, v)).collect();
    let source = crate::rules::poly::best(cx.graph, p.source)?;
    let poly = crate::rules::poly::repr::from_term(
        cx.graph,
        &mut gens,
        source,
        crate::rules::poly::repr::Limits::default(),
    )?;
    if gens.len() != indices.len() || !poly.is_exact() {
        return None;
    }
    let degree = poly.total_degree() + p.order();
    // Exponent tuples of total degree <= degree.
    let n = p.dimension();
    let mut exponents: Vec<Vec<u32>> = vec![vec![]];
    for _ in 0..n {
        let mut next = Vec::new();
        for e in &exponents {
            let used: u32 = e.iter().sum();
            for k in 0..=degree - used {
                let mut f = e.clone();
                f.push(k);
                next.push(f);
            }
        }
        exponents = next;
    }
    if exponents.len() > 150 {
        return None;
    }
    let mut unknowns = Vec::with_capacity(exponents.len() + 1);
    let mut ansatz = Vec::with_capacity(exponents.len());
    for (m, e) in exponents.iter().enumerate() {
        let a = fresh_symbol(cx, &format!("a{m}"));
        unknowns.push(a);
        let mut factors = vec![a];
        for (k, &power) in e.iter().enumerate() {
            if power > 0 {
                let pw = cx.graph.int(i64::from(power));
                factors.push(cx.graph.node(core::POW, &[p.vars[k], pw]));
            }
        }
        ansatz.push(mul(cx.graph, &factors));
    }
    let ansatz = add(cx.graph, &ansatz);
    let scale = fresh_symbol(cx, "s");
    unknowns.push(scale);
    // L(P) + s * source = 0 for all x.
    let mut terms = Vec::new();
    for (index, c) in &p.linear {
        let mut d = ansatz;
        for (k, &order) in index.iter().enumerate() {
            for _ in 0..order {
                d = derivative(cx.graph, d, p.vars[k])?;
            }
        }
        terms.push(mul(cx.graph, &[*c, d]));
    }
    terms.push(mul(cx.graph, &[scale, p.source]));
    let identity = add(cx.graph, &terms);
    let identity = cx.simplify(identity);
    let basis = crate::rules::ode::solve_linear_identity(cx.graph, identity, &unknowns)?;
    let vector = basis
        .into_iter()
        .find(|v| v.last().is_some_and(|s| !num_traits::Zero::is_zero(s)))?;
    let s_value = vector.last()?.clone();
    let mut solution = ansatz;
    for (k, &a) in unknowns.iter().enumerate().take(exponents.len()) {
        let value = cx.graph.num(Number::rat(&vector[k] / &s_value));
        solution = cx.graph.substitute(solution, a, value);
    }
    let solution = cx.simplify(solution);
    verified(cx, p, solution).then_some(solution)
}

fn fresh_symbol(
    cx: &mut Cx<'_>,
    stem: &str,
) -> NodeId {
    let s = cx.graph.interner_mut().fresh_symbol(stem);
    cx.graph.symbol_node(s)
}

/// `F(args)` replaced by a concrete function, so that a solution with an
/// arbitrary function can still be checked by substitution.
fn with_sample_function(
    cx: &mut Cx<'_>,
    solution: NodeId,
) -> Option<NodeId> {
    let sin = cx.graph.ops().lookup("sin")?;
    let mut applications = Vec::new();
    let mut stack = vec![solution];
    while let Some(n) = stack.pop() {
        if cx.graph.op(n) == core::APPLY {
            let head = *cx.graph.children(n).first()?;
            let name = cx
                .graph
                .symbol_of(head)
                .map(|s| cx.graph.interner().symbol_name(s).to_owned());
            if name.is_some_and(|n| n.len() <= 2 && n.starts_with(|c: char| c.is_ascii_uppercase()))
            {
                applications.push(n);
                continue;
            }
        }
        stack.extend_from_slice(cx.graph.children(n));
    }
    let mut out = solution;
    for n in applications {
        let args = cx.graph.children(n)[1..].to_vec();
        let weighted: Vec<NodeId> = args
            .iter()
            .enumerate()
            .map(|(k, &a)| {
                let w = cx.graph.int(i64::try_from(k).unwrap_or(0) + 1);
                mul(cx.graph, &[w, a])
            })
            .collect();
        let sum = add(cx.graph, &weighted);
        let wave = cx.graph.node(sin, &[sum]);
        let one = cx.graph.int(1);
        let sample = add(cx.graph, &[wave, one]);
        out = cx.graph.replace_subterm(out, n, sample);
    }
    Some(out)
}

/// `Σ a_i ∂_i u + c u = f` with constant `a_i`, `c` in any number of
/// variables: the invariants `ξ_j = a_j x_l - a_l x_j` of the
/// characteristic lines (`x_l` the first variable with `a_l ≠ 0`), and
/// along them `a_l du/dx_l + c u = f`.
fn transport_n(
    cx: &mut Cx<'_>,
    p: &Problem,
    conditions: &Conditions,
) -> Option<NodeId> {
    if conditions.0.len() > 1 {
        return None;
    }
    let n = p.dimension();
    let mut allowed: Vec<Index> = (0..n).map(|k| p.unit(k, 1)).collect();
    allowed.push(vec![0; n]);
    if !p.only(cx.graph, &allowed) {
        return None;
    }
    let coefficients: Vec<NodeId> = (0..n)
        .map(|k| p.coefficient(cx.graph, &p.unit(k, 1)))
        .collect();
    let c = p.coefficient(cx.graph, &vec![0; n]);
    if !coefficients
        .iter()
        .chain([&c])
        .all(|&k| p.constant(cx.graph, k))
    {
        return None;
    }
    if let Some(data) = conditions.0.first() {
        return transport_with_data(cx, p, data, &coefficients, c);
    }
    let lead = coefficients
        .iter()
        .position(|&k| cx.graph.number_of(k).is_none_or(|v| !v.is_zero()))?;
    let (a_l, x_l) = (coefficients[lead], p.vars[lead]);
    let f = neg(cx.graph, p.source);
    let f = cx.simplify(f);
    let inverse_a = powi(cx.graph, a_l, -1);
    let mut invariants = Vec::new();
    let mut f_on = f;
    for (j, (&a_j, &x_j)) in coefficients.iter().zip(&p.vars).enumerate() {
        if j == lead {
            continue;
        }
        let (xi, _) = dummy(cx, p, &format!("xi{j}"));
        // ξ_j = a_j x_l - a_l x_j  ⇒  x_j = (a_j x_l - ξ_j)/a_l
        let ajxl = mul(cx.graph, &[a_j, x_l]);
        let on = sub(cx.graph, ajxl, xi);
        let on = mul(cx.graph, &[on, inverse_a]);
        f_on = cx.graph.substitute(f_on, x_j, on);
        let alxj = mul(cx.graph, &[a_l, x_j]);
        let invariant = sub(cx.graph, ajxl, alxj);
        let invariant = cx.simplify(invariant);
        invariants.push((xi, invariant));
    }
    let exp = cx.graph.ops().lookup("exp")?;
    let rate = mul(cx.graph, &[c, inverse_a]);
    let rate = cx.simplify(rate);
    let rate_x = mul(cx.graph, &[rate, x_l]);
    let growth = cx.graph.node(exp, &[rate_x]);
    let minus = neg(cx.graph, rate_x);
    let decay = cx.graph.node(exp, &[minus]);
    let integrand = mul(cx.graph, &[f_on, inverse_a, growth]);
    let integrand = cx.simplify(integrand);
    let mut particular = if cx.graph.number_of(integrand).is_some_and(Number::is_zero) {
        cx.graph.int(0)
    } else {
        antiderivative(cx, integrand, x_l)?
    };
    let f_symbol = cx.graph.sym("F");
    let mut args = vec![f_symbol];
    for &(xi, invariant) in &invariants {
        particular = cx.graph.substitute(particular, xi, invariant);
        args.push(invariant);
    }
    let arbitrary = cx.graph.node(core::APPLY, &args);
    let inside = add(cx.graph, &[particular, arbitrary]);
    let solution = mul(cx.graph, &[decay, inside]);
    let solution = cx.simplify(solution);
    let sample = with_sample_function(cx, solution)?;
    verified(cx, p, sample).then_some(solution)
}

/// `Σ a_j ∂_j u + c u = f` with `u = g` on the hyperplane `x_k = x_0`: along
/// the characteristic through `x`, which meets the hyperplane at
/// `x - a λ` with `λ = (x_k - x_0)/a_k`,
/// `u(x) = e^{-cλ} g(x - aλ) + ∫_0^λ e^{-cσ} f(x - aσ) dσ`.
fn transport_with_data(
    cx: &mut Cx<'_>,
    p: &Problem,
    data: &Condition,
    coefficients: &[NodeId],
    c: NodeId,
) -> Option<NodeId> {
    if data.derivative.iter().any(|&d| d != 0) || data.robin.is_some() {
        return None;
    }
    let k = data.on;
    let a_k = coefficients[k];
    if cx.is_zero(a_k) {
        return None;
    }
    let exp = cx.graph.ops().lookup("exp")?;
    // λ = (x_k - x_0) / a_k.
    let lambda = {
        let gap = sub(cx.graph, p.vars[k], data.point);
        let inverse = powi(cx.graph, a_k, -1);
        let q = mul(cx.graph, &[gap, inverse]);
        cx.simplify(q)
    };
    // The data at the foot of the characteristic (all variables at once).
    let shifted =
        |cx: &mut Cx<'_>, node: NodeId, distance: NodeId, skip: Option<usize>| -> NodeId {
            let fresh: Vec<NodeId> = p.vars.iter().map(|_| fresh_symbol(cx, "w")).collect();
            let mut out = node;
            for (j, &v) in p.vars.iter().enumerate() {
                if Some(j) != skip {
                    out = cx.graph.substitute(out, v, fresh[j]);
                }
            }
            for (j, &w) in fresh.iter().enumerate() {
                if Some(j) != skip {
                    let step = mul(cx.graph, &[coefficients[j], distance]);
                    let foot = sub(cx.graph, p.vars[j], step);
                    out = cx.graph.substitute(out, w, foot);
                }
            }
            out
        };
    let decay = {
        let cl = mul(cx.graph, &[c, lambda]);
        let minus = neg(cx.graph, cl);
        cx.graph.node(exp, &[minus])
    };
    let g = shifted(cx, data.value, lambda, Some(k));
    let mut terms = vec![mul(cx.graph, &[decay, g])];
    if !p.homogeneous(cx.graph) {
        let (s, _) = dummy(cx, p, "s");
        let f = neg(cx.graph, p.source);
        let f = shifted(cx, f, s, None);
        let cs = mul(cx.graph, &[c, s]);
        let minus = neg(cx.graph, cs);
        let weight = cx.graph.node(exp, &[minus]);
        let body = mul(cx.graph, &[weight, f]);
        let zero = cx.graph.int(0);
        let defint = cx.graph.ops().lookup("defint")?;
        terms.push(cx.graph.node(defint, &[body, s, zero, lambda]));
    }
    let solution = add(cx.graph, &terms);
    let solution = cx.simplify(solution);
    let has_integral = util::contains_op(cx.graph, solution, "defint");
    (has_integral || verified(cx, p, solution)).then_some(solution)
}

/// `a u_x + b u_y + c u = f` with variable coefficients (Lagrange): the
/// characteristic curves `y = Y(x, C)` from `dy/dx = b/a`, and along them
/// the linear ODE `du/dx + (c/a) u = f/a`, whose solution carries the
/// arbitrary function `F(C)`; then `C` is replaced by its expression in
/// `x` and `y`.
#[allow(
    clippy::too_many_arguments,
    reason = "solver/kernel signature matches mathematical parameterization"
)]
fn lagrange_charpit_linear(
    cx: &mut Cx<'_>,
    p: &Problem,
    conditions: &Conditions,
    a: NodeId,
    b: NodeId,
    c: NodeId,
    f: NodeId,
) -> Option<NodeId> {
    let (x, y) = (p.vars[0], p.vars[1]);
    let a_inv = powi(cx.graph, a, -1);
    let slope = mul(cx.graph, &[b, a_inv]);
    let slope = cx.simplify(slope);
    let y_symbol = cx.graph.symbol_of(y)?;
    let big_y = {
        let name = format!("{}_char", cx.graph.interner().symbol_name(y_symbol));
        let function = cx.graph.sym(&name);
        cx.graph.node(core::APPLY, &[function, x])
    };
    let slope_in_y = cx.graph.substitute(slope, y, big_y);
    let (diff, dsolve) = (
        cx.graph.ops().lookup("diff")?,
        cx.graph.ops().lookup("dsolve")?,
    );
    let dy = cx.graph.node(diff, &[big_y, x]);
    let ode = cx.graph.node(core::EQ, &[dy, slope_in_y]);
    let request = cx.graph.node(dsolve, &[ode, big_y]);
    let solved = cx.simplify(request);
    let &[lhs, curve] = cx.graph.children(solved) else {
        return None;
    };
    if cx.graph.op(solved) != core::EQ || lhs != big_y {
        return None;
    }
    // y = Y(x, C1): the constant and its expression in (x, y).
    let constant = cx.graph.sym("C1");
    let (k, _) = dummy(cx, p, "k");
    let curve = cx.graph.substitute(curve, constant, k);
    let relation = sub(cx.graph, y, curve);
    let invariant = *solve_for(cx.graph, relation, k, 0)?.first()?;
    let invariant = cx.simplify(invariant);
    // Along the curve: du/dx + (c/a) u = f/a.
    let rate = mul(cx.graph, &[c, a_inv]);
    let rate = cx.graph.substitute(rate, y, curve);
    let rate = cx.simplify(rate);
    let source = mul(cx.graph, &[f, a_inv]);
    let source = cx.graph.substitute(source, y, curve);
    let source = cx.simplify(source);
    let exp = cx.graph.ops().lookup("exp")?;
    let integral_rate = if cx.graph.number_of(rate).is_some_and(Number::is_zero) {
        cx.graph.int(0)
    } else {
        antiderivative(cx, rate, x)?
    };
    let mu = cx.graph.node(exp, &[integral_rate]);
    let mu = cx.simplify(mu);
    let weighted = mul(cx.graph, &[source, mu]);
    let weighted = cx.simplify(weighted);
    let particular = if cx.graph.number_of(weighted).is_some_and(Number::is_zero) {
        cx.graph.int(0)
    } else {
        antiderivative(cx, weighted, x)?
    };
    let arbitrary = apply_function(cx.graph, "F", k);
    let inside = add(cx.graph, &[particular, arbitrary]);
    let mu_inv = powi(cx.graph, mu, -1);
    let along = mul(cx.graph, &[inside, mu_inv]);
    let solution = cx.graph.substitute(along, k, invariant);
    let solution = cx.simplify(solution);
    let sample = with_sample_function(cx, solution)?;
    if !verified(cx, p, sample) {
        return None;
    }
    if conditions.0.is_empty() {
        return Some(solution);
    }
    apply_initial_data(cx, p, conditions, solution, invariant)
}

/// With a condition `u(x, y0) = g(x)` on a line, replace the arbitrary
/// function `F(ξ)` by the value that matches it.
fn apply_initial_data(
    cx: &mut Cx<'_>,
    p: &Problem,
    conditions: &Conditions,
    solution: NodeId,
    invariant: NodeId,
) -> Option<NodeId> {
    let Some(condition) = conditions.0.first() else {
        return Some(solution);
    };
    if conditions.0.len() != 1 || condition.derivative.iter().any(|&d| d != 0) {
        return None;
    }
    // On the line vars[on] = point, the solution with F(ξ) unknown must
    // equal the data. Write F(s) = data at the point of the line where
    // ξ = s, found by solving ξ(.., point, ..) = s for the free variable.
    let free = 1 - condition.on;
    let (s, _) = dummy(cx, p, "s");
    let on_line = cx
        .graph
        .substitute(invariant, p.vars[condition.on], condition.point);
    let equation = sub(cx.graph, on_line, s);
    let where_ = *solve_for(cx.graph, equation, p.vars[free], 0)?.first()?;
    let f_symbol = cx.graph.sym("F");
    // u on the line, with F(s) as an unknown: solve for F(s).
    let marker = cx.graph.sym("F_value");
    let arbitrary = cx.graph.node(core::APPLY, &[f_symbol, invariant]);
    let with_marker = cx.graph.replace_subterm(solution, arbitrary, marker);
    let line = cx
        .graph
        .substitute(with_marker, p.vars[condition.on], condition.point);
    let line = cx.graph.substitute(line, p.vars[free], where_);
    let value = cx.graph.substitute(condition.value, p.vars[free], where_);
    let matched = sub(cx.graph, line, value);
    let f_of_s = *solve_for(cx.graph, matched, marker, 0)?.first()?;
    let f_of_invariant = cx.graph.substitute(f_of_s, s, invariant);
    let result = cx.graph.substitute(with_marker, marker, f_of_invariant);
    let result = cx.simplify(result);
    verified(cx, p, result).then_some(result)
}

/// `u_t + a(u) u_x = 0` (with any constant factor on `u_t`): the implicit
/// solution `u = f(x - a(u) t)`.
fn quasilinear(
    cx: &mut Cx<'_>,
    p: &Problem,
    conditions: &Conditions,
) -> Option<NodeId> {
    let time = p.time(cx.graph);
    let space = 1 - time;
    let (u_t, u_x) = (p.unit(time, 1), p.unit(space, 1));
    let t_node = p.jets.iter().find(|(i, _)| *i == u_t)?.1;
    let x_node = p.jets.iter().find(|(i, _)| *i == u_x)?.1;
    // residual = A u_t + B(u) u_x with A free of u and both derivatives
    // occurring to the first power.
    let d_t = derivative_by_node(cx, p.residual, t_node)?;
    let d_x = derivative_by_node(cx, p.residual, x_node)?;
    let u_symbol = cx.graph.symbol_of(p.function)?;
    let depends_u = |graph: &Graph, n: NodeId| graph.depends_on(graph.find(n), u_symbol);
    if depends_u(cx.graph, d_t) || !p.homogeneous(cx.graph) {
        return None;
    }
    let d_t_inv = powi(cx.graph, d_t, -1);
    let speed = mul(cx.graph, &[d_x, d_t_inv]);
    let speed = cx.simplify(speed);
    // The speed may depend on u only (not on its derivatives).
    let (x, t) = (p.vars[space], p.vars[time]);
    let rebuilt = {
        let a = mul(cx.graph, &[d_t, t_node]);
        let b = mul(cx.graph, &[d_x, x_node]);
        add(cx.graph, &[a, b])
    };
    let check = sub(cx.graph, rebuilt, p.residual);
    if !cx.is_zero(check) {
        return None;
    }
    if p.jets
        .iter()
        .any(|(i, n)| *i != u_t && *i != u_x && *n != p.unknown && depends_u(cx.graph, speed))
    {
        return None;
    }
    let st = mul(cx.graph, &[speed, t]);
    let characteristic = sub(cx.graph, x, st);
    let data = match conditions.0.as_slice() {
        | [] => None,
        | [c] if c.on == time && c.derivative.iter().all(|&d| d == 0) => Some(c),
        | _ => return None,
    };
    let rhs = match data {
        | Some(c) => {
            if !cx.graph.number_of(c.point).is_some_and(Number::is_zero) {
                return None;
            }
            cx.graph.substitute(c.value, x, characteristic)
        },
        | None => apply_function(cx.graph, "F", characteristic),
    };
    Some(cx.simplify(rhs))
}

/// `∂ term / ∂ node` for a compound `node`, by freezing it as a symbol.
fn derivative_by_node(
    cx: &mut Cx<'_>,
    term: NodeId,
    node: NodeId,
) -> Option<NodeId> {
    let fresh = cx.graph.interner_mut().fresh_symbol("jet");
    let s = cx.graph.symbol_node(fresh);
    let frozen = cx.graph.replace_subterm(term, node, s);
    let d = derivative(cx.graph, frozen, s)?;
    let d = cx.simplify(d);
    Some(cx.graph.substitute(d, s, node))
}

/// The time and space variables of a two-variable evolution equation.
fn time_space(
    p: &Problem,
    e: &Evolution,
) -> Option<(NodeId, NodeId, usize, usize)> {
    if p.dimension() != 2 {
        return None;
    }
    let space = 1 - e.time;
    Some((p.vars[e.time], p.vars[space], e.time, space))
}

/// `u_tt = c² u_xx` on the line: `F(x - ct) + G(x + ct)`, or d'Alembert's
/// formula with `u(x, 0) = f`, `u_t(x, 0) = g`.
fn dalembert(
    cx: &mut Cx<'_>,
    p: &Problem,
    conditions: &Conditions,
) -> Option<NodeId> {
    let e = evolution(cx, p)?;
    if e.order != 2
        || !p.homogeneous(cx.graph)
        || !cx.graph.number_of(e.potential).is_some_and(Number::is_zero)
    {
        return None;
    }
    let (t, x, time, _) = time_space(p, &e)?;
    // Boundary conditions in space are not the free-space problem.
    if conditions.0.iter().any(|c| c.on != time) {
        return None;
    }
    let half = cx.graph.num(Number::fraction(1, 2)?);
    let c = pow(cx.graph, e.speed, half);
    let c = cx.simplify(c);
    let ct = mul(cx.graph, &[c, t]);
    let left = sub(cx.graph, x, ct);
    let right = add(cx.graph, &[x, ct]);
    if conditions.is_empty() {
        let f = apply_function(cx.graph, "F", left);
        let g = apply_function(cx.graph, "G", right);
        return Some(add(cx.graph, &[f, g]));
    }
    let zero_index = vec![0; p.dimension()];
    let position = conditions.find(cx.graph, time, &zero_index, None)?;
    let velocity = conditions.find(cx.graph, time, &p.unit(time, 1), None);
    if !cx
        .graph
        .number_of(position.point)
        .is_some_and(Number::is_zero)
    {
        return None;
    }
    let f = position.value;
    let at_left = cx.graph.substitute(f, x, left);
    let at_right = cx.graph.substitute(f, x, right);
    let sum = add(cx.graph, &[at_left, at_right]);
    let mut terms = vec![mul(cx.graph, &[half, sum])];
    if let Some(v) = velocity {
        let (s, _) = dummy(cx, p, "s");
        let g = cx.graph.substitute(v.value, x, s);
        let defint = cx.graph.ops().lookup("defint")?;
        let integral = cx.graph.node(defint, &[g, s, left, right]);
        let two = cx.graph.int(2);
        let two_c = mul(cx.graph, &[two, c]);
        let scale = powi(cx.graph, two_c, -1);
        terms.push(mul(cx.graph, &[scale, integral]));
    }
    let solution = add(cx.graph, &terms);
    Some(cx.simplify(solution))
}

/// The heat equation `u_t = k Δu` in all of space with `u(·, 0) = f`: the
/// convolution with the heat kernel. One, two or three space dimensions.
fn heat_kernel(
    cx: &mut Cx<'_>,
    p: &Problem,
    conditions: &Conditions,
) -> Option<NodeId> {
    let e = evolution(cx, p)?;
    if e.order != 1
        || !p.homogeneous(cx.graph)
        || !cx.graph.number_of(e.potential).is_some_and(Number::is_zero)
    {
        return None;
    }
    let zero_index = vec![0; p.dimension()];
    let initial = conditions.find(cx.graph, e.time, &zero_index, None)?;
    if !cx
        .graph
        .number_of(initial.point)
        .is_some_and(Number::is_zero)
        || conditions.0.len() != 1
    {
        return None;
    }
    convolve_gaussian(cx, p, e.time, e.speed, initial.value, false)
}

/// `∫ f(s) K(x - s, t) ds` over all space for the Gaussian kernel
/// `K = (4π k t)^(-d/2) exp(-|x - s|² / (4 k t))`. With `quantum`, the
/// free Schrödinger propagator, whose `k` is imaginary.
fn convolve_gaussian(
    cx: &mut Cx<'_>,
    p: &Problem,
    time: usize,
    k: NodeId,
    f: NodeId,
    quantum: bool,
) -> Option<NodeId> {
    let t = p.vars[time];
    let space: Vec<usize> = (0..p.dimension()).filter(|&j| j != time).collect();
    let d = i64::try_from(space.len()).ok()?;
    let graph_pi = {
        let pi = cx.graph.ops().lookup("pi")?;
        cx.graph.node(pi, &[])
    };
    let exp = cx.graph.ops().lookup("exp")?;
    let defint = cx.graph.ops().lookup("defint")?;
    let infinity = cx.graph.ops().lookup("oo")?;
    let four = cx.graph.int(4);
    let four_kt = mul(cx.graph, &[four, k, t]);
    let mut integrand = f;
    let mut squares = Vec::new();
    let mut dummies = Vec::new();
    for (n, &j) in space.iter().enumerate() {
        let stem = ["s", "r", "q"][n.min(2)];
        let (s, _) = dummy(cx, p, stem);
        integrand = cx.graph.substitute(integrand, p.vars[j], s);
        let difference = sub(cx.graph, p.vars[j], s);
        squares.push(powi(cx.graph, difference, 2));
        dummies.push(s);
    }
    let r2 = add(cx.graph, &squares);
    let exponent = {
        let four_kt_inv = powi(cx.graph, four_kt, -1);
        let ratio = mul(cx.graph, &[r2, four_kt_inv]);
        neg(cx.graph, ratio)
    };
    let gaussian = cx.graph.node(exp, &[exponent]);
    let normalisation = {
        let base = mul(cx.graph, &[graph_pi, four_kt]);
        let e = cx.graph.num(Number::fraction(-d, 2)?);
        pow(cx.graph, base, e)
    };
    let _ = quantum;
    let mut body = mul(cx.graph, &[normalisation, gaussian, integrand]);
    let oo = cx.graph.node(infinity, &[]);
    let minus_oo = neg(cx.graph, oo);
    for &s in dummies.iter().rev() {
        body = cx.graph.node(defint, &[body, s, minus_oo, oo]);
        // Evaluated in closed form when the integration kernels can (a
        // Gaussian datum, for instance); otherwise it stays a request.
        body = cx.simplify(body);
    }
    Some(body)
}

/// `i ħ ψ_t = -ħ²/(2m) ψ_xx` (any constant in place of `ħ²/2m`) with
/// `ψ(x, 0) = f`: the free propagator; without data, the separated
/// stationary states `exp(i (k x - ω t))`.
fn schrodinger(
    cx: &mut Cx<'_>,
    p: &Problem,
    conditions: &Conditions,
) -> Option<NodeId> {
    let e = evolution(cx, p)?;
    if e.order != 1
        || !p.homogeneous(cx.graph)
        || !cx.graph.number_of(e.potential).is_some_and(Number::is_zero)
    {
        return None;
    }
    let zero_index = vec![0; p.dimension()];
    match conditions.find(cx.graph, e.time, &zero_index, None) {
        | Some(initial) if conditions.0.len() == 1 => {
            if !cx
                .graph
                .number_of(initial.point)
                .is_some_and(Number::is_zero)
            {
                return None;
            }
            convolve_gaussian(cx, p, e.time, e.speed, initial.value, true)
        },
        | Some(_) => None,
        | None => {
            // Plane wave: ψ_t = κ ψ_xx with ψ = exp(i k x + κ (i k)² t)
            if p.dimension() != 2 {
                return None;
            }
            let (t, x, _, _) = time_space(p, &e)?;
            let i = cx.graph.ops().lookup("I")?;
            let i = cx.graph.node(i, &[]);
            let (k, _) = dummy(cx, p, "k");
            let ik = mul(cx.graph, &[i, k]);
            let ikx = mul(cx.graph, &[ik, x]);
            let k2 = powi(cx.graph, k, 2);
            let minus_one = cx.graph.int(-1);
            let rate = mul(cx.graph, &[minus_one, e.speed, k2, t]);
            let exponent = add(cx.graph, &[ikx, rate]);
            let exp = cx.graph.ops().lookup("exp")?;
            let wave = cx.graph.node(exp, &[exponent]);
            let amplitude = apply_function(cx.graph, "A", k);
            let body = mul(cx.graph, &[amplitude, wave]);
            let defint = cx.graph.ops().lookup("defint")?;
            let infinity = cx.graph.ops().lookup("oo")?;
            let oo = cx.graph.node(infinity, &[]);
            let minus_oo = neg(cx.graph, oo);
            Some(cx.graph.node(defint, &[body, k, minus_oo, oo]))
        },
    }
}

/// `φ_tt = c² Δφ - μ² φ` (Klein–Gordon): the superposition of plane waves
/// with `ω² = c² k² + μ²`.
fn klein_gordon(
    cx: &mut Cx<'_>,
    p: &Problem,
) -> Option<NodeId> {
    let e = evolution(cx, p)?;
    if e.order != 2 || !p.homogeneous(cx.graph) || p.dimension() != 2 {
        return None;
    }
    let (t, x, _, _) = time_space(p, &e)?;
    let (k, _) = dummy(cx, p, "k");
    let k2 = powi(cx.graph, k, 2);
    let c2k2 = mul(cx.graph, &[e.speed, k2]);
    let mass = neg(cx.graph, e.potential);
    let omega2 = add(cx.graph, &[c2k2, mass]);
    let half = cx.graph.num(Number::fraction(1, 2)?);
    let omega = pow(cx.graph, omega2, half);
    let omega = cx.simplify(omega);
    let i = cx.graph.ops().lookup("I")?;
    let i = cx.graph.node(i, &[]);
    let exp = cx.graph.ops().lookup("exp")?;
    let kx = mul(cx.graph, &[k, x]);
    let wt = mul(cx.graph, &[omega, t]);
    let wave = |cx: &mut Cx<'_>, sign: i64, amplitude: &str| {
        let s = cx.graph.int(sign);
        let phase_t = mul(cx.graph, &[s, wt]);
        let phase = add(cx.graph, &[kx, phase_t]);
        let exponent = mul(cx.graph, &[i, phase]);
        let e = cx.graph.node(exp, &[exponent]);
        let a = apply_function(cx.graph, amplitude, k);
        mul(cx.graph, &[a, e])
    };
    let outgoing = wave(cx, -1, "A");
    let incoming = wave(cx, 1, "B");
    let body = add(cx.graph, &[outgoing, incoming]);
    let defint = cx.graph.ops().lookup("defint")?;
    let infinity = cx.graph.ops().lookup("oo")?;
    let oo = cx.graph.node(infinity, &[]);
    let minus_oo = neg(cx.graph, oo);
    Some(cx.graph.node(defint, &[body, k, minus_oo, oo]))
}

/// Kirchhoff's formula for `u_tt = c² Δu` in three dimensions with
/// `u(x, 0) = f`, `u_t(x, 0) = g`:
/// `u = ∂_t (t M[f](ct)) + t M[g](ct)` with the spherical mean
/// `M[h](r) = (1/4π) ∫∫ h(x + r ω) sin θ dφ dθ`.
fn kirchhoff(
    cx: &mut Cx<'_>,
    p: &Problem,
    conditions: &Conditions,
) -> Option<NodeId> {
    let e = evolution(cx, p)?;
    if e.order != 2 || p.dimension() != 4 || !p.homogeneous(cx.graph) {
        return None;
    }
    let zero_index = vec![0; p.dimension()];
    let f = conditions
        .find(cx.graph, e.time, &zero_index, None)
        .map(|c| c.value);
    let g = conditions
        .find(cx.graph, e.time, &p.unit(e.time, 1), None)
        .map(|c| c.value);
    if f.is_none() && g.is_none() {
        return None;
    }
    let t = p.vars[e.time];
    let space: Vec<NodeId> = (0..4).filter(|&j| j != e.time).map(|j| p.vars[j]).collect();
    let half = cx.graph.num(Number::fraction(1, 2)?);
    let c = pow(cx.graph, e.speed, half);
    let r = mul(cx.graph, &[c, t]);
    let (theta, _) = dummy(cx, p, "theta");
    let (phi, _) = dummy(cx, p, "phi");
    let (sin, cos) = (cx.graph.ops().lookup("sin")?, cx.graph.ops().lookup("cos")?);
    let pi = cx.graph.ops().lookup("pi")?;
    let pi = cx.graph.node(pi, &[]);
    let defint = cx.graph.ops().lookup("defint")?;
    let st = cx.graph.node(sin, &[theta]);
    let ct = cx.graph.node(cos, &[theta]);
    let sp = cx.graph.node(sin, &[phi]);
    let cp = cx.graph.node(cos, &[phi]);
    let directions = [mul(cx.graph, &[st, cp]), mul(cx.graph, &[st, sp]), ct];
    let mean = |cx: &mut Cx<'_>, h: NodeId| -> Option<NodeId> {
        let mut shifted = h;
        // Substitute all three coordinates at once through fresh symbols.
        let fresh: Vec<NodeId> = (0..3)
            .map(|_| {
                let s = cx.graph.interner_mut().fresh_symbol("w");
                cx.graph.symbol_node(s)
            })
            .collect();
        for (k, &x) in space.iter().enumerate() {
            shifted = cx.graph.substitute(shifted, x, fresh[k]);
        }
        for (k, &x) in space.iter().enumerate() {
            let step = mul(cx.graph, &[r, directions[k]]);
            let moved = add(cx.graph, &[x, step]);
            shifted = cx.graph.substitute(shifted, fresh[k], moved);
        }
        // Expanded, the integrand is a sum of trigonometric monomials.
        let mut gens = Gens::default();
        if let Some(poly) = from_term(
            cx.graph,
            &mut gens,
            shifted,
            Limits {
                terms: 4096,
                exponent: 16,
            },
        ) {
            shifted = to_term(cx.graph, &gens, &poly);
        }
        let body = mul(cx.graph, &[shifted, st]);
        let two = cx.graph.int(2);
        let two_pi = mul(cx.graph, &[two, pi]);
        let zero = cx.graph.int(0);
        let inner = cx.graph.node(defint, &[body, phi, zero, two_pi]);
        let outer = cx.graph.node(defint, &[inner, theta, zero, pi]);
        let four = cx.graph.int(4);
        let four_pi = mul(cx.graph, &[four, pi]);
        let scale = powi(cx.graph, four_pi, -1);
        let value = mul(cx.graph, &[scale, outer]);
        Some(cx.simplify(value))
    };
    let mut terms = Vec::new();
    if let Some(f) = f {
        let m = mean(cx, f)?;
        let tm = mul(cx.graph, &[t, m]);
        let tm = cx.simplify(tm);
        terms.push(derivative(cx.graph, tm, t)?);
    }
    if let Some(g) = g {
        let m = mean(cx, g)?;
        terms.push(mul(cx.graph, &[t, m]));
    }
    let sum = add(cx.graph, &terms);
    Some(cx.simplify(sum))
}

// ----------------------------------------------------------------------
// Separation of variables
// ----------------------------------------------------------------------

/// `Σ_{n ≥ first} term(n)` from the general term with a symbolic mode
/// number. Integrating with a symbolic `n` silently assumes `n` differs
/// from the mode numbers where a denominator such as `n - 1` vanishes;
/// the first few terms are therefore also computed with `n` substituted
/// *before* integrating, and wherever the two disagree the exact terms
/// are written out and the series starts after them.
fn assemble(
    cx: &mut Cx<'_>,
    n: NodeId,
    first: i64,
    general: NodeId,
    exact: &dyn Fn(&mut Cx<'_>, i64) -> Option<NodeId>,
) -> Option<NodeId> {
    const CHECK: i64 = 8;
    let mut explicit = Vec::new();
    let mut last_exceptional = None;
    for m in first..first + CHECK {
        let exact_m = exact(cx, m)?;
        let number = cx.graph.int(m);
        let general_m = cx.graph.substitute(general, n, number);
        let general_m = cx.simplify(general_m);
        if !agree(cx, general_m, exact_m) {
            last_exceptional = Some(m);
        }
        explicit.push(exact_m);
    }
    let sum = cx.graph.ops().lookup("sum")?;
    let infinity = cx.graph.ops().lookup("oo")?;
    let oo = cx.graph.node(infinity, &[]);
    let general_vanishes = cx.graph.number_of(general).is_some_and(Number::is_zero);
    let (mut terms, start) = match last_exceptional {
        | None => (Vec::new(), first),
        | Some(m) => {
            (
                explicit[..=usize::try_from(m - first).ok()?].to_vec(),
                m + 1,
            )
        },
    };
    if !general_vanishes {
        let start = cx.graph.int(start);
        terms.push(cx.graph.node(sum, &[general, n, start, oo]));
    }
    let total = add(cx.graph, &terms);
    Some(cx.simplify(total))
}

/// Whether two terms agree at generic values of their symbols (integers
/// for symbols declared integer).
fn agree(
    cx: &mut Cx<'_>,
    a: NodeId,
    b: NodeId,
) -> bool {
    let difference = sub(cx.graph, a, b);
    let difference = cx.simplify(difference);
    if cx.graph.number_of(difference).is_some_and(Number::is_zero) {
        return true;
    }
    (0..2_u32).all(|k| {
        let env = util::sample_env(cx.graph, difference, k);
        let scale = cx.graph.eval(b, &env).map_or(1.0, |v| v.abs().max(1.0));
        cx.graph
            .eval(difference, &env)
            .is_some_and(|v| v.is_finite() && v.abs() <= 1e-9 * scale)
    })
}

/// Laplace's equation on a rectangle `[0, a] × [0, b]` (or a box) with
/// homogeneous Dirichlet data on every face but the one at the far end of
/// the last variable, where `u = h`.
fn laplace_box(
    cx: &mut Cx<'_>,
    p: &Problem,
    conditions: &Conditions,
) -> Option<NodeId> {
    let d = p.dimension();
    if !(2..=3).contains(&d) || !p.homogeneous(cx.graph) {
        return None;
    }
    let zero_index = vec![0; d];
    if conditions.0.iter().any(|c| c.derivative != zero_index) {
        return None;
    }
    // For every variable, the two ends; the last variable carries the data.
    let mut lengths = Vec::with_capacity(d);
    let mut data = None;
    for k in 0..d {
        let on: Vec<&Condition> = conditions.0.iter().filter(|c| c.on == k).collect();
        let [first, second] = on.as_slice() else {
            return None;
        };
        let zero_end =
            |graph: &Graph, c: &Condition| graph.number_of(c.point).is_some_and(Number::is_zero);
        let (start, end) = if zero_end(cx.graph, first) {
            (*first, *second)
        } else {
            (*second, *first)
        };
        if !zero_end(cx.graph, start)
            || !cx.graph.number_of(start.value).is_some_and(Number::is_zero)
        {
            return None;
        }
        lengths.push(end.point);
        if k + 1 == d {
            data = Some(end.value);
        } else if !cx.graph.number_of(end.value).is_some_and(Number::is_zero) {
            return None;
        }
    }
    let h = data?;
    let (sin, sinh) = (
        cx.graph.ops().lookup("sin")?,
        cx.graph.ops().lookup("sinh")?,
    );
    let pi = cx.graph.ops().lookup("pi")?;
    let pi = cx.graph.node(pi, &[]);
    let defint = cx.graph.ops().lookup("defint")?;
    let sum = cx.graph.ops().lookup("sum")?;
    let infinity = cx.graph.ops().lookup("oo")?;
    let oo = cx.graph.node(infinity, &[]);
    let one = cx.graph.int(1);
    let zero = cx.graph.int(0);
    let last = p.vars[d - 1];
    let mut indices = Vec::new();
    let mut modes = Vec::new();
    let mut k2 = Vec::new();
    for (j, stem) in ["n", "m"].iter().enumerate().take(d - 1) {
        let (n, symbol) = dummy(cx, p, stem);
        cx.graph.assume(symbol, Facts::INTEGER | Facts::POSITIVE);
        let lengths_inv = powi(cx.graph, lengths[j], -1);
        let k = mul(cx.graph, &[n, pi, lengths_inv]);
        let kx = mul(cx.graph, &[k, p.vars[j]]);
        modes.push(cx.graph.node(sin, &[kx]));
        k2.push(powi(cx.graph, k, 2));
        indices.push(n);
    }
    // The term for given mode numbers: (2/a)(2/b) ∫∫ h modes · sinh(κ y)/sinh(κ c) · modes.
    let term_for = |cx: &mut Cx<'_>, values: &[NodeId]| -> Option<NodeId> {
        let modes: Vec<NodeId> = modes
            .iter()
            .map(|&m| substitute_all(cx.graph, m, &indices, values))
            .collect();
        let k2: Vec<NodeId> = k2
            .iter()
            .map(|&k| substitute_all(cx.graph, k, &indices, values))
            .collect();
        let total = add(cx.graph, &k2);
        let half = cx.graph.num(Number::fraction(1, 2)?);
        let kappa = pow(cx.graph, total, half);
        let mut projection = mul(cx.graph, &[h]);
        for &m in &modes {
            projection = mul(cx.graph, &[projection, m]);
        }
        let mut factors = Vec::new();
        #[allow(clippy::needless_range_loop, reason = "intentional lint suppression")]
        // index is used for more than one array / arithmetic; iterator form would not be clearer
        for j in 0..d - 1 {
            projection = cx
                .graph
                .node(defint, &[projection, p.vars[j], zero, lengths[j]]);
            let two = cx.graph.int(2);
            let lengths_inv = powi(cx.graph, lengths[j], -1);
            factors.push(mul(cx.graph, &[two, lengths_inv]));
        }
        let kc = mul(cx.graph, &[kappa, lengths[d - 1]]);
        let ky = mul(cx.graph, &[kappa, last]);
        let numerator = cx.graph.node(sinh, &[ky]);
        let denominator = cx.graph.node(sinh, &[kc]);
        factors.push(projection);
        factors.push(numerator);
        factors.push(powi(cx.graph, denominator, -1));
        factors.extend(modes);
        let term = mul(cx.graph, &factors);
        Some(cx.simplify(term))
    };
    let general = term_for(cx, &indices)?;
    if d == 2 {
        let exact = |cx: &mut Cx<'_>, m: i64| -> Option<NodeId> {
            let number = cx.graph.int(m);
            term_for(cx, &[number])
        };
        return assemble(cx, indices[0], 1, general, &exact);
    }
    // A double series: only when the generic coefficient does not vanish
    // (a vanishing one means the data are special modes, which this
    // general formula cannot represent).
    if cx.graph.number_of(general).is_some_and(Number::is_zero) {
        // Data made of finitely many modes: the exact terms for small
        // mode numbers, kept when they reproduce the data on the face.
        let mut terms = Vec::new();
        for a in 1..=8_i64 {
            for b in 1..=8_i64 {
                let values = [cx.graph.int(a), cx.graph.int(b)];
                let term = term_for(cx, &values)?;
                if !cx.graph.number_of(term).is_some_and(Number::is_zero) {
                    terms.push(term);
                }
            }
        }
        if terms.is_empty() {
            return None;
        }
        let finite = add(cx.graph, &terms);
        let finite = cx.simplify(finite);
        let on_face = cx.graph.substitute(finite, last, lengths[d - 1]);
        let difference = sub(cx.graph, on_face, h);
        let symbols: Vec<SymbolId> = p.vars[..d - 1]
            .iter()
            .filter_map(|&v| cx.graph.symbol_of(v))
            .collect();
        for (k, point) in [0.23, 0.61, 0.87].into_iter().enumerate() {
            let mut env = Env::numeric(0.0);
            for (j, &sym) in symbols.iter().enumerate() {
                env.bind(
                    sym,
                    point * (1.0 + 0.17 * j as f64) * (1.0 + 0.05 * k as f64),
                );
            }
            if cx
                .graph
                .eval(difference, &env)
                .is_none_or(|v| v.abs() > 1e-9)
            {
                return None;
            }
        }
        return Some(finite);
    }
    let mut series = general;
    for &n in indices.iter().rev() {
        series = cx.graph.node(sum, &[series, n, one, oo]);
    }
    Some(series)
}

/// `term` with each of `from` replaced by the matching `to`.
fn substitute_all(
    graph: &mut Graph,
    term: NodeId,
    from: &[NodeId],
    to: &[NodeId],
) -> NodeId {
    from.iter()
        .zip(to)
        .fold(term, |acc, (&f, &t)| graph.substitute(acc, f, t))
}

// ----------------------------------------------------------------------
// Green's functions
// ----------------------------------------------------------------------

/// `Δu + k² u = f` (Poisson for `k = 0`) in all of space, `d = 1, 2, 3`:
/// the convolution of the source with the free-space Green's function.
fn green(
    cx: &mut Cx<'_>,
    p: &Problem,
) -> Option<NodeId> {
    let d = p.dimension();
    // a (u_xx + u_yy + ...) + c u + source = 0, all a equal.
    let a = p.coefficient(cx.graph, &p.unit(0, 2));
    let mut allowed = vec![vec![0; d]];
    for k in 0..d {
        let index = p.unit(k, 2);
        let ak = p.coefficient(cx.graph, &index);
        let difference = sub(cx.graph, ak, a);
        if !cx.is_zero(difference) {
            return None;
        }
        allowed.push(index);
    }
    if !p.only(cx.graph, &allowed) || p.nonlinear || !p.constant(cx.graph, a) {
        return None;
    }
    let inverse_a = powi(cx.graph, a, -1);
    let c = p.coefficient(cx.graph, &vec![0; d]);
    let k2 = mul(cx.graph, &[c, inverse_a]);
    let k2 = cx.simplify(k2);
    if !p.constant(cx.graph, k2) {
        return None;
    }
    // Δu + k² u = f with f = -source/a.
    let minus_one = cx.graph.int(-1);
    let f = mul(cx.graph, &[minus_one, p.source, inverse_a]);
    let f = cx.simplify(f);
    let helmholtz = !cx.graph.number_of(k2).is_some_and(Number::is_zero);
    if !helmholtz && cx.graph.number_of(f).is_some_and(Number::is_zero) {
        return None;
    }
    let pi = cx.graph.ops().lookup("pi")?;
    let pi = cx.graph.node(pi, &[]);
    let (ln, exp) = (cx.graph.ops().lookup("ln")?, cx.graph.ops().lookup("exp")?);
    let i = cx.graph.ops().lookup("I")?;
    let i = cx.graph.node(i, &[]);
    let mut source = f;
    let mut squares = Vec::new();
    let mut dummies = Vec::new();
    for (j, stem) in ["s", "r", "q"].iter().enumerate().take(d) {
        let (s, _) = dummy(cx, p, stem);
        source = cx.graph.substitute(source, p.vars[j], s);
        let difference = sub(cx.graph, p.vars[j], s);
        squares.push(powi(cx.graph, difference, 2));
        dummies.push(s);
    }
    let r2 = add(cx.graph, &squares);
    let half = cx.graph.num(Number::fraction(1, 2)?);
    let r = pow(cx.graph, r2, half);
    let kernel = match (d, helmholtz) {
        // Δ G = δ
        | (1, false) => mul(cx.graph, &[half, r]),
        | (2, false) => {
            let log = cx.graph.node(ln, &[r]);
            let two = cx.graph.int(2);
            let two_pi = mul(cx.graph, &[two, pi]);
            let two_pi_inv = powi(cx.graph, two_pi, -1);
            mul(cx.graph, &[log, two_pi_inv])
        },
        | (3, false) => {
            let four = cx.graph.int(4);
            let four_pi_r = mul(cx.graph, &[four, pi, r]);
            let minus_one = cx.graph.int(-1);
            let four_pi_r_inv = powi(cx.graph, four_pi_r, -1);
            mul(cx.graph, &[minus_one, four_pi_r_inv])
        },
        // (Δ + k²) G = δ, outgoing
        | (1, true) => {
            let k = pow(cx.graph, k2, half);
            let ikr = mul(cx.graph, &[i, k, r]);
            let wave = cx.graph.node(exp, &[ikr]);
            let two = cx.graph.int(2);
            let two_ik = mul(cx.graph, &[two, i, k]);
            let two_ik_inv = powi(cx.graph, two_ik, -1);
            mul(cx.graph, &[wave, two_ik_inv])
        },
        | (3, true) => {
            let k = pow(cx.graph, k2, half);
            let ikr = mul(cx.graph, &[i, k, r]);
            let wave = cx.graph.node(exp, &[ikr]);
            let four = cx.graph.int(4);
            let four_pi_r = mul(cx.graph, &[four, pi, r]);
            let minus_one = cx.graph.int(-1);
            let four_pi_r_inv = powi(cx.graph, four_pi_r, -1);
            mul(cx.graph, &[minus_one, wave, four_pi_r_inv])
        },
        | _ => return None,
    };
    let defint = cx.graph.ops().lookup("defint")?;
    let infinity = cx.graph.ops().lookup("oo")?;
    let oo = cx.graph.node(infinity, &[]);
    let minus_oo = neg(cx.graph, oo);
    let mut body = mul(cx.graph, &[kernel, source]);
    for &s in dummies.iter().rev() {
        body = cx.graph.node(defint, &[body, s, minus_oo, oo]);
    }
    if helmholtz && cx.graph.number_of(f).is_some_and(Number::is_zero) {
        // Homogeneous Helmholtz: the separated plane waves.
        let mut phase = Vec::new();
        let mut directions = Vec::new();
        for (j, stem) in ["kx", "ky", "kz"].iter().enumerate().take(d) {
            let (kj, _) = dummy(cx, p, stem);
            phase.push(mul(cx.graph, &[kj, p.vars[j]]));
            directions.push(kj);
        }
        let _ = directions;
        let total = add(cx.graph, &phase);
        let exponent = mul(cx.graph, &[i, total]);
        let wave = cx.graph.node(exp, &[exponent]);
        return Some(wave);
    }
    Some(body)
}

// ----------------------------------------------------------------------
// Checks
// ----------------------------------------------------------------------

/// Whether `solution` satisfies the equation: the residual with `u`
/// replaced must simplify to zero, or vanish numerically at sample
/// points. Solutions with arbitrary functions are accepted unchecked.
fn verified(
    cx: &mut Cx<'_>,
    p: &Problem,
    solution: NodeId,
) -> bool {
    // Arbitrary functions (F, G, A, ...) cannot be evaluated.
    let mut stack = vec![solution];
    while let Some(n) = stack.pop() {
        if cx.graph.op(n) == core::APPLY {
            return true;
        }
        stack.extend_from_slice(cx.graph.children(n));
    }
    let substituted = cx.graph.replace_subterm(p.residual, p.unknown, solution);
    let residual = cx.simplify(substituted);
    if cx.graph.number_of(residual).is_some_and(Number::is_zero) {
        return true;
    }
    let symbols = cx.graph.free_symbols(cx.graph.find(residual)).to_vec();
    let mut evaluated = 0;
    for sample in 0..4_u32 {
        let mut env = Env::numeric(0.0);
        for &s in &symbols {
            env.bind(
                s,
                0.3 + 0.23 * f64::from(sample) + 0.11 * f64::from(s.raw() % 7),
            );
        }
        match cx.graph.eval(residual, &env) {
            | Some(v) if v.is_finite() => {
                if v.abs() > 1e-7 {
                    return false;
                }
                evaluated += 1;
            },
            | _ => {
                // Complex-valued solutions (Hankel functions, propagators).
                let bindings: HashMap<SymbolId, num_complex::Complex64> = symbols
                    .iter()
                    .map(|&s| {
                        (
                            s,
                            num_complex::Complex64::new(
                                0.3 + 0.23 * f64::from(sample) + 0.11 * f64::from(s.raw() % 7),
                                0.0,
                            ),
                        )
                    })
                    .collect();
                if let Some(v) = cx
                    .graph
                    .eval_complex(residual, &bindings)
                    .filter(|v| v.re.is_finite() && v.im.is_finite())
                {
                    if v.norm() > 1e-7 {
                        return false;
                    }
                    evaluated += 1;
                }
            },
        }
    }
    evaluated > 0
}

/// `expr` with every `u(args)` replaced by the solution at `args`.
fn evaluate_unknown(
    cx: &mut Cx<'_>,
    p: &Problem,
    solution: NodeId,
    expr: NodeId,
) -> NodeId {
    let mut applications = Vec::new();
    let mut stack = vec![expr];
    while let Some(n) = stack.pop() {
        if cx.graph.op(n) == core::APPLY && cx.graph.children(n).first() == Some(&p.function) {
            applications.push(n);
            continue;
        }
        stack.extend_from_slice(cx.graph.children(n));
    }
    let mut out = expr;
    for node in applications {
        let args = cx.graph.children(node)[1..].to_vec();
        let fresh: Vec<NodeId> = p.vars.iter().map(|_| fresh_symbol(cx, "w")).collect();
        let mut value = solution;
        for (&v, &f) in p.vars.iter().zip(&fresh) {
            value = cx.graph.substitute(value, v, f);
        }
        for (&f, &a) in fresh.iter().zip(&args) {
            value = cx.graph.substitute(value, f, a);
        }
        out = cx.graph.replace_subterm(out, node, value);
    }
    out
}

/// Whether `solution` meets every condition.
fn satisfies(
    cx: &mut Cx<'_>,
    p: &Problem,
    conditions: &Conditions,
    solution: NodeId,
) -> bool {
    for c in &conditions.0 {
        let mut value = solution;
        for (k, &count) in c.derivative.iter().enumerate() {
            for _ in 0..count {
                match derivative(cx.graph, value, p.vars[k]) {
                    | Some(d) => value = d,
                    | None => return false,
                }
            }
        }
        let mut on = cx.graph.substitute(value, p.vars[c.on], c.point);
        if let Some(h) = c.robin {
            let u_on = cx.graph.substitute(solution, p.vars[c.on], c.point);
            let hu = mul(cx.graph, &[h, u_on]);
            on = add(cx.graph, &[on, hu]);
        }
        let target = evaluate_unknown(cx, p, solution, c.value);
        let difference = sub(cx.graph, on, target);
        // Identities of special functions (a zero of J_0, a periodic
        // value) are checked numerically when the simplifier cannot.
        let numerically_zero = |cx: &Cx<'_>| {
            (0..3_u32).all(|k| util::sample_abs(cx.graph, difference, k).is_some_and(|v| v < 1e-8))
        };
        if !cx.is_zero(difference) && !numerically_zero(cx) {
            return false;
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rules::testing::numeric;
    use crate::rules::testing::reduce_with;

    const ASSUME: [(&str, Facts); 4] = [
        ("c", Facts::POSITIVE),
        ("k", Facts::POSITIVE),
        ("L", Facts::POSITIVE),
        ("a", Facts::POSITIVE),
    ];

    fn run(src: &str) -> String {
        let (text, reduced) = reduce_with(&[pde()], src, &ASSUME);
        assert!(reduced, "`{src}` was not fully reduced: {text}");
        text
    }

    fn any(src: &str) -> String {
        reduce_with(&[pde()], src, &ASSUME).0
    }

    #[test]
    fn transport_direct_integration_and_polynomial_sources() {
        let rules = crate::rules::standard();
        let run = |src: &str| crate::rules::testing::simplify(&rules, src);
        assert_eq!(
            run("pdsolve(x*diff(u(x, y), x) + y*diff(u(x, y), y) = u(x, y), u(x, y))"),
            "u(x, y) = x*F(y/x)"
        );
        assert_eq!(
            run(
                "pdsolve(diff(u(x, y, z), x) + diff(u(x, y, z), y) + diff(u(x, y, z), z) = 0, u(x, y, z))"
            ),
            "u(x, y, z) = F(x - y, x - z)"
        );
        assert_eq!(
            run("pdsolve(diff(diff(u(x, y), x), y) = x*y, u(x, y))"),
            "u(x, y) = 1/4*x^2*y^2 + F1(y) + F2(x)"
        );
        assert_eq!(
            run(
                "pdsolve(diff(diff(u(x, y), x), x) + diff(diff(u(x, y), y), y) = x^2 + y^2, u(x, y))"
            ),
            "u(x, y) = 1/2*x^2*y^2"
        );
        let heat = run(
            "pdsolve(diff(u(x, t), t) = diff(diff(u(x, t), x), x), u(x, t), list(u(x, 0) = exp(-x^2)))",
        );
        assert!(!heat.contains("defint"), "{heat}");
        let lap = "diff(diff(u(x, y, z), x), x) + diff(diff(u(x, y, z), y), y) + diff(diff(u(x, y, z), z), z) = 0";
        let modes = run(&format!(
            "pdsolve({lap}, u(x, y, z), list(u(x, y, 0) = 0, u(x, y, 1) = sin(pi*x)*sin(pi*y), u(0, y, z) = 0, u(1, y, z) = 0, u(x, 0, z) = 0, u(x, 1, z) = 0))"
        ));
        assert!(modes.contains("sinh") && !modes.contains("sum"), "{modes}");
    }

    #[test]
    fn general_frameworks() {
        let rules = crate::rules::standard();
        let run = |src: &str| crate::rules::testing::simplify(&rules, src);
        // Complete integrals: F(p, q), Clairaut, separable, F(u, p, q).
        let eikonal =
            run("pde_complete_integral(diff(u(x, y), x)^2 + diff(u(x, y), y)^2 = 1, u(x, y))");
        assert!(
            eikonal.contains("A*x") && eikonal.contains('C'),
            "{eikonal}"
        );
        let clairaut = run(
            "pde_complete_integral(u(x, y) = x*diff(u(x, y), x) + y*diff(u(x, y), y) + diff(u(x, y), x)*diff(u(x, y), y), u(x, y))",
        );
        assert_eq!(clairaut, "u(x, y) = A*B + A*x + B*y");
        let separable =
            run("pde_complete_integral(diff(u(x, y), x)^2 - x = diff(u(x, y), y), u(x, y))");
        assert!(
            separable.contains('B') && separable.contains('A'),
            "{separable}"
        );
        // Separation: the heat equation (multiplicative) and u_t = u_x^2
        // (additive, Hamilton–Jacobi type).
        let heat = run("pde_separate(diff(u(x, t), t) = diff(diff(u(x, t), x), x), u(x, t))");
        assert!(heat.contains("lambda") && heat.contains("exp"), "{heat}");
        let hj = run("pde_separate(diff(u(x, t), t) = diff(u(x, t), x)^2, u(x, t))");
        assert!(hj.contains("lambda"), "{hj}");
        // Fourier framework: the Airy-type dispersive equation u_t = -u_xxx.
        let airy = run(
            "pdsolve(diff(u(x, t), t) + diff(diff(diff(u(x, t), x), x), x) = 0, u(x, t), list(u(x, 0) = exp(-x^2)))",
        );
        assert!(airy.contains("defint") || airy.contains("airy"), "{airy}");
    }

    #[test]
    fn classical_extensions() {
        let rules = crate::rules::standard();
        let run = |src: &str| crate::rules::testing::simplify(&rules, src);
        let value = |src: &str, at: &[(&str, f64)]| crate::rules::testing::eval(&rules, src, at);
        // Advection–diffusion of a Gaussian: the peak drifts with speed 2.
        let drift = run(
            "pdsolve(diff(u(x, t), t) + 2*diff(u(x, t), x) = diff(diff(u(x, t), x), x), u(x, t), list(u(x, 0) = exp(-x^2)))",
        );
        let rhs = drift.trim_start_matches("u(x, t) = ");
        let exact = "exp(-(x - 2*t)^2/(1 + 4*t))/(1 + 4*t)^(1/2)";
        for (x, t) in [(0.3, 0.2), (1.5, 0.7)] {
            let (a, b) = (
                value(rhs, &[("x", x), ("t", t)]),
                value(exact, &[("x", x), ("t", t)]),
            );
            assert!((a - b).abs() < 1e-6, "{drift}: {a} vs {b}");
        }
        // Heat on the half-line with u(0, t) = 0 by an odd image.
        let half = run(
            "pdsolve(diff(u(x, t), t) = diff(diff(u(x, t), x), x), u(x, t), list(u(x, 0) = x*exp(-x^2), u(0, t) = 0))",
        );
        let rhs = half.trim_start_matches("u(x, t) = ");
        let exact = "x*exp(-x^2/(1 + 4*t))/(1 + 4*t)^(3/2)";
        for (x, t) in [(0.4, 0.3), (1.1, 1.0)] {
            let (a, _) = crate::rules::testing::numeric(&rules, rhs, &[("x", x), ("t", t)], 1e-9);
            let b = value(exact, &[("x", x), ("t", t)]);
            assert!((a - b).abs() < 1e-6, "{half}: {a} vs {b}");
        }
        // Wave on the half-line with a fixed end: the reflected pulse.
        let wave = run(
            "pdsolve(diff(diff(u(x, t), t), t) = diff(diff(u(x, t), x), x), u(x, t), list(u(x, 0) = exp(-(x - 3)^2), at(diff(u(x, t), t), t, 0) = 0, u(0, t) = 0))",
        );
        let rhs = wave.trim_start_matches("u(x, t) = ");
        assert!(
            (value(rhs, &[("x", 2.0), ("t", 5.0)]) + 0.5).abs() < 1e-6,
            "{wave}"
        );
        // Harmonic functions in a disk and a ball.
        assert_eq!(run("laplace_disk(cos(2*q), 2, r, q)"), "1/4*r^2*cos(2*q)");
        let ball = run("laplace_ball(cos(q)^2, 1, r, q)");
        let at = value(&ball, &[("r", 0.5), ("q", 0.7)]);
        // f = 1/3 + 2/3 P2(cos θ): u = 1/3 + 2/3 r² P2(cos θ)
        let c = 0.7_f64.cos();
        let want = 1.0 / 3.0 + 2.0 / 3.0 * 0.25 * (1.5 * c * c - 0.5);
        assert!((at - want).abs() < 1e-12, "{ball}");
    }

    #[test]
    fn lie_symmetries_and_reductions() {
        let rules = crate::rules::standard();
        let run = |src: &str| crate::rules::testing::simplify(&rules, src);
        // Heat equation: translations, scalings, Galilean boost, projective
        // map and superposition of polynomial solutions.
        let heat = run("pde_symmetries(diff(u(x, t), t) = diff(diff(u(x, t), x), x), u(x, t))");
        for generator in [
            "list(1, 0, 0)",
            "list(0, 1, 0)",
            "list(1/2*x, t, 0)",
            "list(0, 0, u(x, t))",
            "list(-2*t, 0, x*u(x, t))",
            "list(-4*t*x, -4*t^2, x^2*u(x, t) + 2*t*u(x, t))",
            "list(0, 0, x^2 + 2*t)",
        ] {
            assert!(heat.contains(generator), "{generator} missing from {heat}");
        }
        // Burgers: the scaling has weight -1 on u.
        let burgers = run(
            "pde_symmetries(diff(u(x, t), t) + u(x, t)*diff(u(x, t), x) = diff(diff(u(x, t), x), x), u(x, t))",
        );
        assert!(
            burgers.contains("list(-x, -2*t, u(x, t))")
                && burgers.contains("list(t, 0, 1)")
                && burgers.contains("list(-t*x, -t^2, t*u(x, t) - x)"),
            "{burgers}"
        );
        // Traveling waves of the advection-diffusion-reaction type.
        let wave = run("pde_traveling_wave(diff(u(x, t), t) + 2*diff(u(x, t), x) = 0, u(x, t), 2)");
        assert!(wave.contains("x - 2*t"), "{wave}");
        // Heat equation similarity solution z = x/√t: error-function profile.
        let similar = run(
            "pde_similarity(diff(u(x, t), t) = diff(diff(u(x, t), x), x), u(x, t), list(x, 2*t, 0))",
        );
        assert!(similar.contains("erf"), "{similar}");
        // Conservation laws: KdV has mass, momentum, energy and the
        // Galilean law; Burgers its mass.
        let kdv = run(
            "conservation_laws(diff(u(x, t), t) + u(x, t)*diff(u(x, t), x) + diff(diff(diff(u(x, t), x), x), x) = 0, u(x, t))",
        );
        assert!(
            kdv.contains("list(1, u(x, t), 1/2*u(x, t)^2 + diff(diff(u(x, t), x), x))"),
            "{kdv}"
        );
        assert!(kdv.matches("list(").count() >= 5, "{kdv}");
        let burgers_laws = run(
            "conservation_laws(diff(u(x, t), t) + u(x, t)*diff(u(x, t), x) = diff(diff(u(x, t), x), x), u(x, t))",
        );
        assert!(burgers_laws.contains("list(1, u(x, t),"), "{burgers_laws}");
        // Noether: time translation of the wave Lagrangian gives the energy.
        let current = run(
            "noether_current(diff(u(x, t), t)^2/2 - diff(u(x, t), x)^2/2, u(x, t), list(0, 1, 0))",
        );
        assert!(
            current.contains("diff(u(x, t), t)*diff(u(x, t), x)"),
            "{current}"
        );
    }

    #[test]
    fn classification() {
        assert_eq!(
            run("pde_classify(diff(u(x, t), t) - k*diff(diff(u(x, t), x), x), u(x, t))"),
            "list(heat, 2, 2, true, true, parabolic, list(separation_of_variables, fourier_transform, heat_kernel, images))"
        );
        assert!(
            run("pde_classify(diff(diff(u(x, t), t), t) - c^2*diff(diff(u(x, t), x), x), u(x, t))")
                .starts_with("list(wave, 2, 2, true, true, hyperbolic")
        );
        assert!(
            run("pde_classify(diff(diff(u(x, y), x), x) + diff(diff(u(x, y), y), y), u(x, y))")
                .starts_with("list(laplace, 2, 2, true, true, elliptic")
        );
        assert!(
            run(
                "pde_classify(diff(diff(u(x, y), x), x) + diff(diff(u(x, y), y), y) - x*y, u(x, y))"
            )
            .starts_with("list(poisson, 2, 2, true, false, elliptic")
        );
        assert!(
            run("pde_classify(diff(u(x, t), t) + u(x, t)*diff(u(x, t), x), u(x, t))")
                .starts_with("list(burgers, 1, 2, false")
        );
        assert!(
            run("pde_classify(diff(u(x, y), x) + 2*diff(u(x, y), y), u(x, y))")
                .starts_with("list(transport, 1, 2, true, true, first_order")
        );
        assert!(
            run("pde_classify(I*diff(u(x, t), t) + diff(diff(u(x, t), x), x), u(x, t))")
                .starts_with("list(schrodinger")
        );
        // Mixed derivatives: u_xx + 3 u_xy + u_yy has discriminant 5.
        assert!(run("pde_classify(diff(diff(u(x, y), x), x) + 3*diff(diff(u(x, y), x), y) + diff(diff(u(x, y), y), y), u(x, y))").contains("hyperbolic"));
        assert_eq!(
            run("pde_order(diff(diff(diff(u(x, t), x), x), x) + diff(u(x, t), t), u(x, t))"),
            "3"
        );
        // Telegraph, advection-diffusion, beam and biharmonic equations.
        assert!(run("pde_classify(diff(diff(u(x, t), t), t) + 2*diff(u(x, t), t) - diff(diff(u(x, t), x), x), u(x, t))").starts_with("list(telegraph, 2, 2, true, true, hyperbolic"));
        assert!(run("pde_classify(diff(u(x, t), t) + 2*diff(u(x, t), x) - diff(diff(u(x, t), x), x), u(x, t))").starts_with("list(advection_diffusion, 2, 2, true, true, parabolic"));
        assert!(run("pde_classify(diff(diff(u(x, t), t), t) + diff(diff(diff(diff(u(x, t), x), x), x), x), u(x, t))").starts_with("list(beam, 4, 2, true, true"));
        assert!(run("pde_classify(diff(diff(diff(diff(u(x, y), x), x), x), x) + 2*diff(diff(diff(diff(u(x, y), x), x), y), y) + diff(diff(diff(diff(u(x, y), y), y), y), y), u(x, y))").starts_with("list(biharmonic, 4, 2, true, true"));
    }

    #[test]
    fn classification_record_has_no_scalar_dimension_conflict() {
        let session = crate::api::Session::new();
        let config = crate::api::Config::new().dimensions(crate::graph::DimensionMode::Strict);
        for src in [
            "pde_classify(a*diff(diff(u(x,y),x),x)+a*diff(diff(u(x,y),y),y),u(x,y))",
            "pde_classify(diff(diff(u(x,t),t),t)-c^2*diff(diff(u(x,t),x),x),u(x,t))",
        ] {
            let ans = session
                .compute(session.parse(src).unwrap(), &config)
                .unwrap();
            assert!(ans.reduced && ans.diagnostics.is_empty(), "{src}: {ans:?}");
        }
    }

    #[test]
    fn classification_symbolic_without_assumptions() {
        let run_plain = |src: &str| {
            let (text, reduced) = reduce_with(&[pde()], src, &[]);
            assert!(reduced, "`{src}` was not reduced: {text}");
            text
        };
        assert_eq!(
            run_plain("pde_classify(diff(u(x, t), t) - k*diff(diff(u(x, t), x), x), u(x, t))"),
            "list(heat, 2, 2, true, true, parabolic, list(separation_of_variables, fourier_transform, heat_kernel, images))"
        );
        assert!(
            run_plain(
                "pde_classify(diff(diff(u(x, t), t), t) - c^2*diff(diff(u(x, t), x), x), u(x, t))"
            )
            .starts_with("list(wave, 2, 2, true, true, hyperbolic")
        );
        let ab = run_plain(
            "pde_classify(a*diff(diff(u(x, y), x), x) + b*diff(diff(u(x, y), y), y), u(x, y))",
        );
        assert!(
            ab.starts_with("list(unknown, 2, 2, true, true, mixed"),
            "unexpected classification for a*u_xx + b*u_yy: {ab}"
        );
        let aa = run_plain(
            "pde_classify(a*diff(diff(u(x, y), x), x) + a*diff(diff(u(x, y), y), y), u(x, y))",
        );
        assert!(
            aa.starts_with("list(laplace, 2, 2, true, true, elliptic"),
            "unexpected classification for a*u_xx + a*u_yy: {aa}"
        );
    }

    #[test]
    fn first_order_equations() {
        // u_x + 2 u_y = 0: u = F(2x - y).
        assert_eq!(
            any("pdsolve(diff(u(x, y), x) + 2*diff(u(x, y), y) = 0, u(x, y))"),
            "u(x, y) = F(2*x - y)"
        );
        // With a source and a decay term, checked by substitution.
        let solution = any("pdsolve(diff(u(x, y), x) + diff(u(x, y), y) + u(x, y) = x, u(x, y))");
        assert!(solution.contains("F(x - y)"), "{solution}");
        // Initial data along y = 0.
        assert_eq!(
            run(
                "solve_pde_by_characteristics(diff(u(x, y), y) + 3*diff(u(x, y), x) = 0, u(x, y), list(u(x, 0) = sin(x)))"
            ),
            "u(x, y) = sin(x - 3*y)"
        );
        // Variable coefficients: x u_x + y u_y = 0 is constant along rays.
        let rays = any("pdsolve(x*diff(u(x, y), x) + y*diff(u(x, y), y) = 0, u(x, y))");
        assert!(rays.contains("F(") && rays.contains("y/x"), "{rays}");
        // Burgers' equation: the implicit solution.
        assert_eq!(
            run(
                "solve_burgers_equation(diff(u(x, t), t) + u(x, t)*diff(u(x, t), x) = 0, u(x, t), list(u(x, 0) = x))"
            ),
            "u(x, t) = x - t*u(x, t)"
        );
    }

    #[test]
    fn wave_equation_on_the_line() {
        assert_eq!(
            any("pdsolve(diff(diff(u(x, t), t), t) = c^2*diff(diff(u(x, t), x), x), u(x, t))"),
            any("u(x, t) = F(x - c*t) + G(x + c*t)")
        );
        assert_eq!(
            run(
                "solve_wave_equation_1d_dalembert(diff(diff(u(x, t), t), t) = 4*diff(diff(u(x, t), x), x), u(x, t), list(u(x, 0) = x^2, at(diff(u(x, t), t), t, 0) = 0))"
            ),
            "u(x, t) = 4*t^2 + x^2"
        );
        assert_eq!(
            run(
                "pdsolve(diff(diff(u(x, t), t), t) = diff(diff(u(x, t), x), x), u(x, t), list(u(x, 0) = 0, at(diff(u(x, t), t), t, 0) = cos(x)))"
            ),
            any("u(x, t) = 1/2*(sin(t + x) + sin(t - x))")
        );
    }

    #[test]
    fn heat_equation() {
        // A single mode on [0, pi] decays with rate k.
        assert_eq!(
            run(
                "pdsolve(diff(u(x, t), t) = k*diff(diff(u(x, t), x), x), u(x, t), list(u(0, t) = 0, u(pi, t) = 0, u(x, 0) = 3*sin(2*x)))"
            ),
            "u(x, t) = 3*exp(-4*k*t)*sin(2*x)"
        );
        // Neumann ends: cos modes, the mean is conserved.
        assert_eq!(
            run(
                "solve_heat_equation_1d(diff(u(x, t), t) = diff(diff(u(x, t), x), x), u(x, t), list(at(diff(u(x, t), x), x, 0) = 0, at(diff(u(x, t), x), x, pi) = 0, u(x, 0) = 1 + cos(x)))"
            ),
            any("u(x, t) = 1 + exp(-t)*cos(x)")
        );
        // General data: a Fourier series with closed-form coefficients.
        let series = any(
            "pdsolve(diff(u(x, t), t) = diff(diff(u(x, t), x), x), u(x, t), list(u(0, t) = 0, u(1, t) = 0, u(x, 0) = x*(1 - x)))",
        );
        assert!(
            series.starts_with("u(x, t) = sum(")
                && series.contains("exp(")
                && !series.contains("defint"),
            "{series}"
        );
        // On the line: a Gaussian stays Gaussian.
        let line = run(
            "solve_heat_equation_1d(diff(u(x, t), t) = diff(diff(u(x, t), x), x), u(x, t), list(u(x, 0) = exp(-x^2)))",
        );
        let (v, _) = numeric(
            &[pde()],
            &format!(
                "at(at({}, x, 0.5), t, 0.25)",
                line.trim_start_matches("u(x, t) = ")
            ),
            &[],
            1e-10,
        );
        let expected = (-(0.25_f64) / 2.0).exp() / 2.0_f64.sqrt();
        assert!((v - expected).abs() < 1e-9, "{line}: {v} vs {expected}");
    }

    #[test]
    fn laplace_and_poisson() {
        // Data sin(pi x) on the top of the unit square.
        assert_eq!(
            run("pdsolve(diff(diff(u(x, y), x), x) + diff(diff(u(x, y), y), y) = 0, u(x, y), list(u(0, y) = 0, u(1, y) = 0, u(x, 0) = 0, u(x, 1) = sin(pi*x)))")
                .replace(' ', ""),
            any("u(x, y) = sinh(pi*y)*sin(pi*x)/sinh(pi)").replace(' ', "")
        );
        // Poisson in 3D: the Newtonian potential.
        let potential = any(
            "solve_poisson_equation_3d(diff(diff(u(x, y, z), x), x) + diff(diff(u(x, y, z), y), y) + diff(diff(u(x, y, z), z), z) = f(x, y, z), u(x, y, z))",
        );
        assert!(
            potential.contains("defint(") && potential.contains("pi"),
            "{potential}"
        );
        let two = any(
            "solve_poisson_equation_2d(diff(diff(u(x, y), x), x) + diff(diff(u(x, y), y), y) = rho(x, y), u(x, y))",
        );
        assert!(two.contains("ln("), "{two}");
    }

    #[test]
    fn evolution_in_three_dimensions() {
        // Kirchhoff: data f = x^2 + y^2 + z^2, g = 0 gives r² + 3c²t².
        assert_eq!(
            run(
                "solve_wave_equation_3d(diff(diff(u(x, y, z, t), t), t) = c^2*(diff(diff(u(x, y, z, t), x), x) + diff(diff(u(x, y, z, t), y), y) + diff(diff(u(x, y, z, t), z), z)), u(x, y, z, t), list(u(x, y, z, 0) = x^2 + y^2 + z^2, at(diff(u(x, y, z, t), t), t, 0) = 0))"
            ),
            run("u(x, y, z, t) = x^2 + y^2 + z^2 + 3*c^2*t^2")
        );
        let heat = any(
            "solve_heat_equation_3d(diff(u(x, y, z, t), t) = diff(diff(u(x, y, z, t), x), x) + diff(diff(u(x, y, z, t), y), y) + diff(diff(u(x, y, z, t), z), z), u(x, y, z, t), list(u(x, y, z, 0) = f(x, y, z)))",
        );
        assert!(heat.matches("defint(").count() == 3, "{heat}");
    }

    #[test]
    fn quantum_and_relativistic_waves() {
        let free = any(
            "solve_schrodinger_equation(I*diff(u(x, t), t) = -diff(diff(u(x, t), x), x), u(x, t))",
        );
        assert!(free.contains("A(k)") && free.contains("exp("), "{free}");
        let kg = any(
            "solve_klein_gordon_equation(diff(diff(u(x, t), t), t) - diff(diff(u(x, t), x), x) + a^2*u(x, t) = 0, u(x, t))",
        );
        assert!(
            kg.contains("(a^2 + k^2)^(1/2)") || kg.contains("(k^2 + a^2)^(1/2)"),
            "{kg}"
        );
        let helmholtz = any(
            "solve_helmholtz_equation(diff(diff(u(x, y, z), x), x) + diff(diff(u(x, y, z), y), y) + diff(diff(u(x, y, z), z), z) + 4*u(x, y, z) = f(x, y, z), u(x, y, z))",
        );
        assert!(
            helmholtz.contains("exp(") && helmholtz.contains("defint("),
            "{helmholtz}"
        );
    }
}
