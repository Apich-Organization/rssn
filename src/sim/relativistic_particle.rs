//! Analytic Lorentz flow for charged test particles in prescribed fields.
//!
//! The momentum and displacement come from the same four-dimensional
//! exponential. The two field invariants split it into a boost and a
//! rotation. A reduced Taylor series evaluates the divided differences at
//! small spectral arguments, including their coincident limit in null fields.
//! Observer-time steps invert the integrated time component in a bracket.
//!
//! Electric and magnetic inputs are the signed rates `q E / (m c)` and
//! `q B / m` in inverse seconds. Momentum is `p / (m c)`. Spatial coordinates
//! and displacements are divided by `c` and therefore use seconds.
//!
//! See [Pétri's analytic pusher](https://arxiv.org/abs/1910.04591) and the
//! [open comparison suite](https://github.com/holgerschmitz/particle-integrators).

// The arrays have fixed sizes, and indices and series powers have small, local bounds.
#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    reason = "indices and arithmetic are bounded by validated dimensions"
)]

use std::cell::OnceCell;
use std::fmt;

type FourVector = [f64; 4];

/// A particle state at an observer time.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OrbitSample {
    /// Observer time in seconds.
    pub time: f64,
    /// Spatial position divided by the speed of light.
    pub position: [f64; 3],
    /// Momentum divided by the product of rest mass and the speed of light.
    pub momentum: [f64; 3],
}

/// Momentum and displacement over a constant-field step.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LorentzStep {
    /// Signed proper time in seconds.
    pub proper_time: f64,
    /// Signed observer time in seconds.
    pub observer_time: f64,
    /// Spatial displacement divided by the speed of light.
    pub displacement: [f64; 3],
    /// Final momentum divided by the product of rest mass and the speed of light.
    pub momentum: [f64; 3],
}

/// A failed particle advance.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OrbitError {
    /// A state, field component or time was nonfinite.
    NonFiniteInput,
    /// A required intermediate or result could not be represented.
    OutOfRange,
    /// The observer-time target could not be resolved in the proper-time bracket.
    TimeInversion,
    /// The host cancelled the calculation.
    Cancelled,
}

impl fmt::Display for OrbitError {
    fn fmt(
        &self,
        f: &mut fmt::Formatter<'_>,
    ) -> fmt::Result {
        let message = match self {
            | Self::NonFiniteInput => "particle state, rate and time must be finite",
            | Self::OutOfRange => "particle advance is outside the representable range",
            | Self::TimeInversion => {
                "could not resolve observer time within the proper-time bracket"
            },
            | Self::Cancelled => "particle advance cancelled",
        };
        f.write_str(message)
    }
}

impl std::error::Error for OrbitError {}

/// A reusable constant electromagnetic field for the analytic Lorentz advance.
#[derive(Clone, Copy, Debug)]
pub struct ConstantLorentzField {
    electric: [f64; 3],
    magnetic: [f64; 3],
    scale: f64,
    boost: f64,
    rotation: f64,
}

impl ConstantLorentzField {
    /// Prepares the field invariants from the rates `q E / (m c)` and `q B / m`.
    ///
    /// # Errors
    /// Returns an error for nonfinite rates.
    pub fn new(
        electric: [f64; 3],
        magnetic: [f64; 3],
    ) -> Result<Self, OrbitError> {
        if !electric
            .iter()
            .chain(&magnetic)
            .all(|value| value.is_finite())
        {
            return Err(OrbitError::NonFiniteInput);
        }
        let scale = electric
            .iter()
            .chain(&magnetic)
            .map(|value| value.abs())
            .fold(0.0, f64::max);
        if scale == 0.0 {
            return Ok(Self {
                electric,
                magnetic,
                scale,
                boost: 0.0,
                rotation: 0.0,
            });
        }
        let electric = electric.map(|value| value / scale);
        let magnetic = magnetic.map(|value| value / scale);
        let difference = dot(electric, electric) - dot(magnetic, magnetic);
        let coupling = dot(electric, magnetic).abs();
        let gap = difference.hypot(2.0 * coupling);
        let dominant = gap.midpoint(difference.abs()).sqrt();
        let secondary = if dominant == 0.0 {
            0.0
        } else {
            coupling / dominant
        };
        let (boost, rotation) = if difference >= 0.0 {
            (dominant, secondary)
        } else {
            (secondary, dominant)
        };
        Ok(Self {
            electric,
            magnetic,
            scale,
            boost,
            rotation,
        })
    }

    /// Advances through a prescribed signed proper time.
    ///
    /// # Errors
    /// Returns an error for nonfinite input, cancellation or an unrepresentable step.
    pub fn proper_step(
        &self,
        momentum: [f64; 3],
        proper_time: f64,
    ) -> Result<LorentzStep, OrbitError> {
        let orbit = self.prepare(momentum, proper_time)?;
        orbit
            .evaluate(proper_time)
            .map(|point| point.step(proper_time))
            .ok_or(OrbitError::OutOfRange)
    }

    /// Advances through a prescribed signed observer time.
    ///
    /// # Errors
    /// Returns an error for nonfinite input, cancellation or an unrepresentable step.
    /// The time inversion can also fail if floating-point resolution is insufficient.
    pub fn observer_step(
        &self,
        momentum: [f64; 3],
        observer_time: f64,
    ) -> Result<LorentzStep, OrbitError> {
        let orbit = self.prepare(momentum, observer_time)?;
        if self.electric.iter().all(|&value| value == 0.0) || observer_time == 0.0 {
            let proper = observer_time / orbit.powers[0][0];
            if proper == 0.0 && observer_time != 0.0 {
                return Err(OrbitError::OutOfRange);
            }
            return orbit
                .evaluate(proper)
                .map(|point| point.step(proper))
                .ok_or(OrbitError::OutOfRange);
        }
        orbit.invert_time(observer_time)
    }

    fn prepare(
        &self,
        momentum: [f64; 3],
        time: f64,
    ) -> Result<PreparedOrbit<'_>, OrbitError> {
        checkpoint()?;
        if !time.is_finite() || !momentum.iter().all(|value| value.is_finite()) {
            return Err(OrbitError::NonFiniteInput);
        }
        let u = [gamma(momentum), momentum[0], momentum[1], momentum[2]];
        let first = self.generator(u);
        let second = self.generator(first);
        // For a null field the minimal polynomial has degree three. Avoid
        // amplifying a residual caused by rounding the third generator product.
        let third = if self.boost == 0.0 && self.rotation == 0.0 {
            [0.0; 4]
        } else {
            self.generator(second)
        };
        let powers = [u, first, second, third];
        if powers.iter().flatten().any(|value| !value.is_finite()) {
            return Err(OrbitError::OutOfRange);
        }
        Ok(PreparedOrbit {
            field: self,
            powers,
            modes: OnceCell::new(),
        })
    }

    fn generator(
        &self,
        u: FourVector,
    ) -> FourVector {
        let spatial = [u[1], u[2], u[3]];
        let [bx, by, bz] = self.magnetic;
        [
            dot(self.electric, spatial),
            self.electric[0].mul_add(u[0], u[2].mul_add(bz, -u[3] * by)),
            self.electric[1].mul_add(u[0], u[3].mul_add(bx, -u[1] * bz)),
            self.electric[2].mul_add(u[0], u[1].mul_add(by, -u[2] * bx)),
        ]
    }
}

/// Traces a test particle through prescribed, possibly nonuniform fields.
///
/// Each step samples the rates at a predicted midpoint and freezes them over
/// that step. This gives second-order accuracy for smooth varying fields and
/// the analytic flow for constant fields. The first sample is the initial
/// state. Positions are scaled by `c` as in [`OrbitSample`].
///
/// # Errors
/// Propagates sampler errors and reports invalid, unrepresentable or cancelled
/// advances, or a trajectory that cannot be allocated.
pub fn trace_frozen_fields(
    initial: OrbitSample,
    dt: f64,
    steps: u32,
    mut sample: impl FnMut(f64, [f64; 3]) -> Result<ConstantLorentzField, OrbitError>,
) -> Result<Vec<OrbitSample>, OrbitError> {
    if !dt.is_finite()
        || !initial.time.is_finite()
        || !initial
            .position
            .iter()
            .chain(&initial.momentum)
            .all(|value| value.is_finite())
    {
        return Err(OrbitError::NonFiniteInput);
    }
    let size = usize::try_from(steps)
        .ok()
        .and_then(|steps| steps.checked_add(1))
        .ok_or(OrbitError::OutOfRange)?;
    let mut samples = Vec::new();
    samples
        .try_reserve_exact(size)
        .map_err(|_| OrbitError::OutOfRange)?;
    let mut state = initial;
    samples.push(state);
    for i in 0..steps {
        checkpoint()?;
        let time = (f64::from(i) + 0.5).mul_add(dt, initial.time);
        let end = f64::from(i + 1).mul_add(dt, initial.time);
        let energy = gamma(state.momentum);
        let point = std::array::from_fn(|axis| {
            (0.5 * dt).mul_add(state.momentum[axis] / energy, state.position[axis])
        });
        if !energy.is_finite()
            || !time.is_finite()
            || !end.is_finite()
            || (dt > 0.0 && end <= state.time)
            || (dt < 0.0 && end >= state.time)
            || point.iter().any(|value| !value.is_finite())
        {
            return Err(OrbitError::OutOfRange);
        }
        let step = sample(time, point)?.observer_step(state.momentum, dt)?;
        state = OrbitSample {
            time: end,
            position: std::array::from_fn(|axis| state.position[axis] + step.displacement[axis]),
            momentum: step.momentum,
        };
        if !state.position.iter().all(|value| value.is_finite()) {
            return Err(OrbitError::OutOfRange);
        }
        samples.push(state);
    }
    Ok(samples)
}

struct RawStep {
    momentum: FourVector,
    shift: FourVector,
}

impl RawStep {
    const fn step(
        self,
        proper_time: f64,
    ) -> LorentzStep {
        LorentzStep {
            proper_time,
            observer_time: self.shift[0],
            displacement: [self.shift[1], self.shift[2], self.shift[3]],
            momentum: [self.momentum[1], self.momentum[2], self.momentum[3]],
        }
    }
}

struct PreparedOrbit<'a> {
    field: &'a ConstantLorentzField,
    powers: [FourVector; 4],
    modes: OnceCell<[FourVector; 4]>,
}

impl PreparedOrbit<'_> {
    fn evaluate(
        &self,
        tau: f64,
    ) -> Option<RawStep> {
        let scaled_time = self.field.scale * tau;
        let boost_phase = self.field.boost * scaled_time;
        let rotation_phase = self.field.rotation * scaled_time;
        if !scaled_time.is_finite() {
            return None;
        }
        let [initial, first, second, third] = self.powers;
        let (momentum, average) = if boost_phase.abs().max(rotation_phase.abs()) <= 0.5 {
            let positive = boost_phase * boost_phase;
            let negative = -(rotation_phase * rotation_phase);
            let zero = reduced_series(positive, negative, 0);
            let one = reduced_series(positive, negative, 1);
            let two = reduced_series(positive, negative, 2);
            let evaluate = |even: [f64; 2], odd: [f64; 2]| {
                std::array::from_fn(|i| {
                    let high = (odd[1] * third[i]).mul_add(scaled_time, even[1] * second[i]);
                    high.mul_add(scaled_time, odd[0] * first[i])
                        .mul_add(scaled_time, even[0] * initial[i])
                })
            };
            (evaluate(zero, one), evaluate(one, two))
        } else {
            let [ue, ve, um, vm] = self.modes.get_or_init(|| {
                let magnetic_squared = self.field.rotation * self.field.rotation;
                let gap = self.field.boost.mul_add(self.field.boost, magnetic_squared);
                let project = |base: FourVector, twice: FourVector| {
                    std::array::from_fn(|i| magnetic_squared.mul_add(base[i], twice[i]) / gap)
                };
                let electric = project(initial, second);
                let electric_rate = project(first, third);
                [
                    electric,
                    electric_rate,
                    std::array::from_fn(|i| initial[i] - electric[i]),
                    std::array::from_fn(|i| first[i] - electric_rate[i]),
                ]
            });
            let [ce, se, ie, je] = mode(boost_phase, scaled_time, true);
            let [cm, sm, im, jm] = mode(rotation_phase, scaled_time, false);
            let blend = |a: f64, b: f64, c: f64, d: f64| {
                std::array::from_fn(|i| {
                    a.mul_add(ue[i], b.mul_add(ve[i], c.mul_add(um[i], d * vm[i])))
                })
            };
            (blend(ce, se, cm, sm), blend(ie, je, im, jm))
        };
        let shift = average.map(|value| value * tau);
        (momentum[0] > 0.0 && momentum.iter().chain(&shift).all(|value| value.is_finite()))
            .then_some(RawStep { momentum, shift })
    }

    fn invert_time(
        &self,
        time: f64,
    ) -> Result<LorentzStep, OrbitError> {
        let direction = time.signum();
        let target = time.abs();
        // gamma >= 1 bounds |proper time| by |observer time|. Start at
        // the inertial guess and grow the upper bracket only as needed.
        let mut lo = 0.0;
        let mut hi = (target / self.powers[0][0]).max(f64::from_bits(1));
        if self.field.scale * hi > 32.0 {
            let frequency = self.field.scale * self.field.boost;
            if frequency.is_finite() && frequency > 0.0 {
                let product = target * frequency;
                let growth = if product.is_finite() {
                    product.ln_1p()
                } else {
                    target.ln() + frequency.ln()
                };
                hi = hi.min(growth / frequency).max(f64::from_bits(1));
            } else if self.powers[2][0] > 0.0 {
                let log_cubic = 2.0_f64.mul_add(
                    -self.field.scale.ln(),
                    6.0_f64.ln() + target.ln() - self.powers[2][0].ln(),
                );
                let cubic_guess = (log_cubic / 3.0).exp();
                hi = hi.min(cubic_guess).max(f64::from_bits(1));
            }
        }
        let arrival = |tau: f64| self.evaluate(direction * tau);
        let tolerance = target * (16.0 * f64::EPSILON);
        for _ in 0..=1_075 {
            checkpoint()?;
            match arrival(hi) {
                | Some(point) if (point.shift[0].abs() - target).abs() <= tolerance => {
                    return Ok(point.step(direction * hi));
                },
                | Some(point) if point.shift[0].abs() < target && hi < target => {
                    lo = hi;
                    hi = (2.0 * hi).min(target);
                },
                | _ => break,
            }
        }
        let mut trial = hi;
        for _ in 0..128 {
            checkpoint()?;
            let mut newton = None;
            if let Some(point) = arrival(trial) {
                let missing = target - point.shift[0].abs();
                if missing.abs() <= tolerance {
                    return Ok(point.step(direction * trial));
                }
                if missing > 0.0 {
                    lo = trial;
                } else {
                    hi = trial;
                }
                let candidate = trial + missing / point.momentum[0];
                let guard = if missing.abs() <= target * 0.125 {
                    0.0
                } else {
                    (hi - lo) * 0.125
                };
                if candidate > lo + guard && candidate < hi - guard {
                    newton = Some(candidate);
                }
            } else {
                hi = trial;
            }
            let next = newton.unwrap_or_else(|| lo.midpoint(hi));
            if next <= lo || next >= hi {
                break;
            }
            trial = next;
        }
        // In a strong boost the time component can change by more than the
        // usual relative tolerance between adjacent representable proper times.
        if lo.next_up() >= hi {
            let closest = [lo, hi]
                .into_iter()
                .filter_map(|tau| arrival(tau).map(|point| (tau, point)))
                .min_by(|(_, left), (_, right)| {
                    (left.shift[0].abs() - target)
                        .abs()
                        .total_cmp(&(right.shift[0].abs() - target).abs())
                });
            if let Some((tau, point)) = closest
                && (point.shift[0].abs() - target).abs()
                    <= ((hi - lo) * point.momentum[0]).mul_add(2.0, tolerance)
            {
                return Ok(point.step(direction * tau));
            }
        }
        Err(OrbitError::TimeInversion)
    }
}

// Sum z^n/(2n+k)! modulo (z-x)(z-y). This form avoids division by x-y
// and gives the limiting derivatives when the field invariants vanish.
fn reduced_series(
    x: f64,
    y: f64,
    k: u32,
) -> [f64; 2] {
    let mut term = [if k == 2 { 0.5 } else { 1.0 }, 0.0];
    if x == 0.0 && y == 0.0 {
        return [term[0], term[0] / f64::from((k + 1) * (k + 2))];
    }
    let mut sum = term;
    for n in 1..=9 {
        let denominator = f64::from((2 * n + k - 1) * (2 * n + k));
        term = [
            -x * y * term[1] / denominator,
            (x + y).mul_add(term[1], term[0]) / denominator,
        ];
        sum[0] += term[0];
        sum[1] += term[1];
    }
    sum
}

// Value and proper-time average of one real or imaginary spectral mode.
// Half-angle formulas retain the integral of the odd part near phase zero.
fn mode(
    phase: f64,
    scaled_time: f64,
    hyperbolic: bool,
) -> [f64; 4] {
    let (odd, even, half) = if hyperbolic {
        (phase.sinh(), phase.cosh(), (phase * 0.5).sinh())
    } else {
        let (sin, cos) = phase.sin_cos();
        (sin, cos, (phase * 0.5).sin())
    };
    let sinc = if phase == 0.0 {
        1.0
    } else {
        odd / phase
    };
    let half_sinc = if phase == 0.0 {
        1.0
    } else {
        half / (phase * 0.5)
    };
    [
        even,
        scaled_time * sinc,
        sinc,
        (0.5 * scaled_time) * half_sinc * half_sinc,
    ]
}

fn gamma(p: [f64; 3]) -> f64 {
    1.0_f64.hypot(p[0]).hypot(p[1]).hypot(p[2])
}

fn dot(
    a: [f64; 3],
    b: [f64; 3],
) -> f64 {
    a[0].mul_add(b[0], a[1].mul_add(b[1], a[2] * b[2]))
}

fn checkpoint() -> Result<(), OrbitError> {
    crate::cancellation::checkpoint().map_err(|_| OrbitError::Cancelled)
}
