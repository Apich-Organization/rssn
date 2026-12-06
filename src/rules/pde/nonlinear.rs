//! Nonlinear scalar equations in one space variable.
//!
//! * **Viscous Burgers by the Hopf–Cole transformation.** For
//!   `A u_t + (a u + b) A u_x = ν A u_xx` with constants (the Burgers
//!   equation in a Galilean frame, scaled), `U = a u + b` solves
//!   `U_t + U U_x = ν U_xx`; `U = -2ν φ_x/φ` turns it into the heat equation
//!   `φ_t = ν φ_xx` with `φ(x, 0) = exp(-(1/2ν) ∫_0^x U₀)`, so that
//!   `U = ∫ ((x - s)/t) e^{-G/2ν} ds / ∫ e^{-G/2ν} ds`,
//!   `G = (x - s)²/(2t) + ∫_0^s U₀`.
//! * **Riemann problems of scalar conservation laws.** For
//!   `u_t + f'(u) u_x = 0` with the step data `u(x, 0) = u_l + (u_r - u_l)
//!   H(x - x₀)` and a convex or concave flux: the Rankine–Hugoniot shock
//!   `s = (f(u_r) - f(u_l))/(u_r - u_l)` when the Oleinik entropy condition
//!   holds (`u_l > u_r` for convex `f`, `u_l < u_r` for concave `f`), the
//!   rarefaction fan `f'(u) = (x - x₀)/t` otherwise.
//! * **The shallow-water Riemann problem.** For the flat-bed Saint-Venant
//!   system `h_t + (h u)_x = 0`, `(h u)_t + (h u² + ½ g h²)_x = 0` with the
//!   step data `(h_l, u_l)` / `(h_r, u_r)` the exact two-wave solution is
//!   found by Newton/bisection on the star depth `h*` (started from the
//!   two-rarefaction approximation), with the wave type decided by whether
//!   `h*` exceeds the side's depth, shock speeds from Rankine–Hugoniot and
//!   rarefaction edges from the Riemann invariants. The operands and
//!   `x/t` evaluation are `pde_riemann_shallow_water` and
//!   `pde_riemann_shallow_water_at`/`_velocity`; a vacuum datum is refused.
//! * **Solitons.** `pde_kdv_soliton(list(κ…), list(x₀…))`: the
//!   reflectionless N-soliton solution of `u_t - 6 u u_x + u_xxx = 0` from
//!   the inverse scattering transform, `u = -2 ∂_x² ln det(I + A)`,
//!   `A_{mn} = 2 √(κ_m κ_n)/(κ_m + κ_n) e^{κ_m x₀_m + κ_n x₀_n -
//!   (κ_m + κ_n) x + 4 (κ_m³ + κ_n³) t}`;
//!   `pde_sine_gordon_soliton(list(a…), list(c…))`: the N-kink solution of
//!   `u_xt = sin u` from the Bäcklund transformation
//!   `u₁ = 4 arctan e^{a x + t/a + c}` of the vacuum and the Bianchi
//!   permutability `tan((u₁₂ - u₀)/4) = (a₁ + a₂)/(a₁ - a₂) tan((u₁ - u₂)/4)`.

#![allow(
    clippy::single_call_fn,
    clippy::too_many_lines,
    clippy::missing_const_for_fn,
    reason = "cohesive algorithm kept together for clarity"
)]

use super::Conditions;
use super::Problem;
use super::derivative_by_node;
use super::dummy;
use super::modes::exact_value;
use super::util::call;
use super::util::contains_op;
use super::util::defint;
use super::util::div;
use super::util::infinity;
use crate::graph::Cx;
use crate::graph::NodeId;
use crate::rules::calculus::antiderivative;
use crate::rules::calculus::derivative;
use crate::rules::complex::build::add;
use crate::rules::complex::build::mul;
use crate::rules::complex::build::neg;
use crate::rules::complex::build::pow;
use crate::rules::complex::build::powi;
use crate::rules::complex::build::sub;
use crate::rules::solve::solve_for;

/// `A u_t + B(u) u_x + C u_xx`, read off the residual.
struct Law {
    /// `B/A`, a function of the unknown.
    speed: NodeId,
    /// `-C/A` if the equation has a second derivative.
    viscosity: Option<NodeId>,
    x: NodeId,
    t: NodeId,
}

fn decompose(
    cx: &mut Cx<'_>,
    p: &Problem,
) -> Option<Law> {
    if p.dimension() != 2 || !p.homogeneous(cx.graph) {
        return None;
    }
    let time = p.time(cx.graph);
    let space = 1 - time;
    let (u_t, u_x, u_xx) = (p.unit(time, 1), p.unit(space, 1), p.unit(space, 2));
    let jet = |index: &Vec<u32>| p.jets.iter().find(|(i, _)| i == index).map(|(_, n)| *n);
    let (t_node, x_node) = (jet(&u_t)?, jet(&u_x)?);
    let xx_node = jet(&u_xx);
    if p.jets
        .iter()
        .any(|(i, _)| *i != u_t && *i != u_x && *i != u_xx && i.iter().any(|&d| d != 0))
    {
        return None;
    }
    let a = derivative_by_node(cx, p.residual, t_node)?;
    let b = derivative_by_node(cx, p.residual, x_node)?;
    let c = match xx_node {
        | Some(n) => derivative_by_node(cx, p.residual, n)?,
        | None => cx.graph.int(0),
    };
    let u_symbol = cx.graph.symbol_of(p.function)?;
    let free_of_u = |cx: &Cx<'_>, n: NodeId| !cx.graph.depends_on(cx.graph.find(n), u_symbol);
    if cx.is_zero(a)
        || !p.constant(cx.graph, a)
        || !free_of_u(cx, a)
        || !p.constant(cx.graph, c)
        || !free_of_u(cx, c)
    {
        return None;
    }
    // The residual is exactly A u_t + B u_x + C u_xx.
    let mut parts = vec![mul(cx.graph, &[a, t_node]), mul(cx.graph, &[b, x_node])];
    if let Some(n) = xx_node {
        parts.push(mul(cx.graph, &[c, n]));
    }
    let rebuilt = add(cx.graph, &parts);
    let gap = sub(cx.graph, rebuilt, p.residual);
    if !cx.is_zero(gap) {
        return None;
    }
    let speed = div(cx, b, a);
    let speed = cx.simplify(speed);
    let viscosity = if cx.is_zero(c) {
        None
    } else {
        let q = div(cx, c, a);
        let q = neg(cx.graph, q);
        Some(cx.simplify(q))
    };
    Some(Law {
        speed,
        viscosity,
        x: p.vars[space],
        t: p.vars[time],
    })
}

/// The nonlinear solvers of this module.
pub(super) fn solve(
    cx: &mut Cx<'_>,
    p: &Problem,
    conditions: &Conditions,
) -> Option<NodeId> {
    if conditions.0.is_empty() {
        return tanh_method(cx, p);
    }
    let law = decompose(cx, p)?;
    let time = p.time(cx.graph);
    let zero_index = vec![0; 2];
    let initial = conditions.find(cx.graph, time, &zero_index, None)?;
    if conditions.0.len() != 1 || !cx.is_zero(initial.point) {
        return None;
    }
    match law.viscosity {
        | Some(nu) => hopf_cole(cx, p, &law, nu, initial.value),
        | None => riemann(cx, p, &law, initial.value),
    }
}

fn hopf_cole(
    cx: &mut Cx<'_>,
    p: &Problem,
    law: &Law,
    nu: NodeId,
    u0: NodeId,
) -> Option<NodeId> {
    if !p.constant(cx.graph, nu) || super::util::sample(cx.graph, nu, 0)? <= 0.0 {
        return None;
    }
    let u_symbol = cx.graph.symbol_of(p.function)?;
    // speed = a u + b.
    let a = derivative_by_node(cx, law.speed, p.unknown)?;
    if cx.graph.depends_on(cx.graph.find(a), u_symbol) || cx.is_zero(a) || !p.constant(cx.graph, a)
    {
        return None;
    }
    let au = mul(cx.graph, &[a, p.unknown]);
    let b = sub(cx.graph, law.speed, au);
    let b = cx.simplify(b);
    if cx.graph.depends_on(cx.graph.find(b), u_symbol) || !p.constant(cx.graph, b) {
        return None;
    }
    let (x, t) = (law.x, law.t);
    let (s, _) = dummy(cx, p, "s");
    // U₀ = a u₀ + b and F₀(s) = ∫_0^s U₀.
    let au0 = mul(cx.graph, &[a, u0]);
    let big_u0 = add(cx.graph, &[au0, b]);
    let big_u0 = cx.simplify(big_u0);
    let primitive = antiderivative(cx, big_u0, x)?;
    let zero = cx.graph.int(0);
    let at_s = cx.graph.substitute(primitive, x, s);
    let at_0 = cx.graph.substitute(primitive, x, zero);
    let f0 = sub(cx.graph, at_s, at_0);
    // G = (x - s)²/(2 t) + F₀(s), weight exp(-G/(2ν)).
    let gap = sub(cx.graph, x, s);
    let two = cx.graph.int(2);
    let two_t = mul(cx.graph, &[two, t]);
    let square = powi(cx.graph, gap, 2);
    let kinetic = div(cx, square, two_t);
    let g = add(cx.graph, &[kinetic, f0]);
    let two_nu = mul(cx.graph, &[two, nu]);
    let exponent = {
        let q = div(cx, g, two_nu);
        neg(cx.graph, q)
    };
    let weight = call(cx, "exp", &[exponent])?;
    let oo = infinity(cx)?;
    let minus_oo = neg(cx.graph, oo);
    let drift = div(cx, gap, t);
    let numerator_body = mul(cx.graph, &[drift, weight]);
    let numerator = defint(cx, numerator_body, s, minus_oo, oo)?;
    let denominator = defint(cx, weight, s, minus_oo, oo)?;
    let big_u = div(cx, numerator, denominator);
    let shifted = sub(cx.graph, big_u, b);
    let u = div(cx, shifted, a);
    Some(cx.simplify(u))
}

/// The heaviside atoms of `value`.
fn heavisides(
    cx: &Cx<'_>,
    value: NodeId,
) -> Vec<NodeId> {
    let Some(op) = cx.graph.ops().lookup("heaviside") else {
        return Vec::new();
    };
    let mut out = Vec::new();
    let mut stack = vec![value];
    while let Some(n) = stack.pop() {
        if cx.graph.op(n) == op {
            if !out.contains(&n) {
                out.push(n);
            }
            continue;
        }
        stack.extend_from_slice(cx.graph.children(n));
    }
    out
}

#[allow(
    clippy::too_many_lines,
    reason = "cohesive algorithm kept together for clarity"
)]
fn riemann(
    cx: &mut Cx<'_>,
    p: &Problem,
    law: &Law,
    data: NodeId,
) -> Option<NodeId> {
    let (x, t) = (law.x, law.t);
    let steps = heavisides(cx, data);
    if steps.len() == 2 {
        return riemann_two_steps(cx, p, law, data, &steps);
    }
    let [step] = steps.as_slice() else {
        return None;
    };
    let argument = *cx.graph.children(*step).first()?;
    let slope = derivative(cx.graph, argument, x)?;
    let slope_value = exact_value(cx, slope)?;
    if slope_value == 0.0 {
        return None;
    }
    let zero = cx.graph.int(0);
    let at_zero = cx.graph.substitute(argument, x, zero);
    let x0 = {
        let q = div(cx, at_zero, slope);
        let q = neg(cx.graph, q);
        cx.simplify(q)
    };
    let (zero_value, one_value) = (cx.graph.int(0), cx.graph.int(1));
    let low = cx.graph.replace_subterm(data, *step, zero_value);
    let high = cx.graph.replace_subterm(data, *step, one_value);
    let (low, high) = (cx.simplify(low), cx.simplify(high));
    let (ul, ur) = if slope_value > 0.0 {
        (low, high)
    } else {
        (high, low)
    };
    let (vl, vr) = (exact_value(cx, ul)?, exact_value(cx, ur)?);
    if (vl - vr).abs() < 1e-14 {
        return Some(ul);
    }
    // The flux derivative as a function of a dummy w.
    let (w, _) = dummy(cx, p, "w");
    let speed_w = cx.graph.replace_subterm(law.speed, p.unknown, w);
    // Convexity of the flux between the states.
    let curvature = derivative(cx.graph, speed_w, w)?;
    let w_symbol = cx.graph.symbol_of(w)?;
    let mut convex: Option<bool> = None;
    let mut mixed = false;
    for k in 0..=8_u32 {
        let value = vl + (vr - vl) * f64::from(k) / 8.0;
        let mut env = crate::graph::Env::numeric(0.0);
        env.bind(w_symbol, value);
        let c = cx.graph.eval(curvature, &env).filter(|v| v.is_finite())?;
        if c.abs() < 1e-12 {
            mixed = true;
            continue;
        }
        match convex {
            | None => convex = Some(c > 0.0),
            | Some(known) if known != (c > 0.0) => mixed = true,
            | Some(_) => {},
        }
    }
    let shifted = sub(cx.graph, x, x0);
    if mixed {
        return hull_riemann(cx, (ul, ur), (vl, vr), speed_w, w, shifted, t);
    }
    let shock = convex? == (vl > vr);
    if shock {
        // s = (f(u_r) - f(u_l))/(u_r - u_l) with f' = speed.
        let flux = antiderivative(cx, speed_w, w)?;
        let at = |cx: &mut Cx<'_>, value: NodeId| cx.graph.substitute(flux, w, value);
        let (fl, fr) = (at(cx, ul), at(cx, ur));
        let jump_f = sub(cx.graph, fr, fl);
        let jump_u = sub(cx.graph, ur, ul);
        let s = div(cx, jump_f, jump_u);
        let st = mul(cx.graph, &[s, t]);
        let front = sub(cx.graph, shifted, st);
        let h = call(cx, "heaviside", &[front])?;
        let step_up = sub(cx.graph, ur, ul);
        let moved = mul(cx.graph, &[step_up, h]);
        let u = add(cx.graph, &[ul, moved]);
        return Some(cx.simplify(u));
    }
    // Rarefaction fan: f'(w) = (x - x₀)/t.
    let (a_speed, b_speed) = (
        cx.graph.substitute(speed_w, w, ul),
        cx.graph.substitute(speed_w, w, ur),
    );
    let xi = div(cx, shifted, t);
    let equation = sub(cx.graph, speed_w, xi);
    let roots = solve_for(cx.graph, equation, w, 0)?;
    let &[fan] = roots.as_slice() else {
        return None;
    };
    let edge = |cx: &mut Cx<'_>, c: NodeId| {
        let ct = mul(cx.graph, &[c, t]);
        sub(cx.graph, shifted, ct)
    };
    let (left_edge, right_edge) = (edge(cx, a_speed), edge(cx, b_speed));
    let (h_left, h_right) = (
        call(cx, "heaviside", &[left_edge])?,
        call(cx, "heaviside", &[right_edge])?,
    );
    let one = cx.graph.int(1);
    let not_left = sub(cx.graph, one, h_left);
    let not_right = sub(cx.graph, one, h_right);
    let t1 = mul(cx.graph, &[ul, not_left]);
    let t2 = mul(cx.graph, &[fan, h_left, not_right]);
    let t3 = mul(cx.graph, &[ur, h_right]);
    let u = add(cx.graph, &[t1, t2, t3]);
    Some(cx.simplify(u))
}

// ----------------------------------------------------------------------
// Shock interactions: three constant states
// ----------------------------------------------------------------------

/// One wave of a three-state Riemann problem, as an additive contribution
/// to the solution, with the characteristic speeds at its two edges.
struct ThreeWave {
    /// The added node (`0` left of the wave, the state jump across it).
    contribution: NodeId,
    /// Speed of the characteristic at the left edge.
    slow: f64,
    /// Speed of the characteristic at the right edge.
    fast: f64,
}

/// The additive contribution of the wave that connects `u` (nodes and values
/// for the left and right states) in the shifted variables `(x - x_j,
/// t - t_j)`.
///
/// A shock contributes `(u_r - u_l) H(x - x_j - s (t - t_j))`; a rarefaction
/// contributes its fan between the two edge characteristics
/// `f'(u_l) (t - t_j)` and `f'(u_r) (t - t_j)`.
fn wave_contribution(
    cx: &mut Cx<'_>,
    u: (NodeId, NodeId),
    v: (f64, f64),
    (shifted, time): (NodeId, NodeId),
    convex: bool,
    speed_w: NodeId,
    w: NodeId,
) -> Option<ThreeWave> {
    let (ul, ur) = u;
    let (vl, vr) = v;
    let speed_at = |cx: &mut Cx<'_>, at: NodeId| -> Option<f64> {
        let node = cx.graph.substitute(speed_w, w, at);
        exact_value(cx, node)
    };
    let (slow_speed, fast_speed) = (speed_at(cx, ul)?, speed_at(cx, ur)?);
    if (vl - vr).abs() < 1e-13 {
        return Some(ThreeWave {
            contribution: cx.graph.int(0),
            slow: slow_speed,
            fast: fast_speed,
        });
    }
    if convex == (vl > vr) {
        // Rankine-Hugoniot shock.
        let flux = antiderivative(cx, speed_w, w)?;
        let (fl, fr) = (
            cx.graph.substitute(flux, w, ul),
            cx.graph.substitute(flux, w, ur),
        );
        let jump_f = sub(cx.graph, fr, fl);
        let jump_u = sub(cx.graph, ur, ul);
        let speed = div(cx, jump_f, jump_u);
        let front = {
            let at = mul(cx.graph, &[speed, time]);
            sub(cx.graph, shifted, at)
        };
        let step = call(cx, "heaviside", &[front])?;
        let contribution = mul(cx.graph, &[jump_u, step]);
        let value = exact_value(cx, speed)?;
        return Some(ThreeWave {
            contribution,
            slow: value,
            fast: value,
        });
    }
    // Rarefaction fan f'(w) = (x - x_j)/(t - t_j).
    let left_speed = cx.graph.substitute(speed_w, w, ul);
    let right_speed = cx.graph.substitute(speed_w, w, ur);
    let xi = div(cx, shifted, time);
    let equation = sub(cx.graph, speed_w, xi);
    let roots = solve_for(cx.graph, equation, w, 0)?;
    let &[fan] = roots.as_slice() else {
        return None;
    };
    let edge = |cx: &mut Cx<'_>, c: NodeId| {
        let at = mul(cx.graph, &[c, time]);
        sub(cx.graph, shifted, at)
    };
    let (left_edge, right_edge) = (edge(cx, left_speed), edge(cx, right_speed));
    let (h_left, h_right) = (
        call(cx, "heaviside", &[left_edge])?,
        call(cx, "heaviside", &[right_edge])?,
    );
    let one = cx.graph.int(1);
    let interior = sub(cx.graph, one, h_right);
    let band = {
        let gap = sub(cx.graph, fan, ul);
        mul(cx.graph, &[gap, h_left, interior])
    };
    let jump = sub(cx.graph, ur, ul);
    let step = mul(cx.graph, &[jump, h_right]);
    let contribution = add(cx.graph, &[band, step]);
    Some(ThreeWave {
        contribution,
        slow: exact_value(cx, left_speed)?,
        fast: exact_value(cx, right_speed)?,
    })
}

/// The three-state Riemann problem: the initial datum is `u_l` for
/// `x < x₁`, `u_m` for `x₁ < x < x₂` and `u_r` for `x > x₂` (two
/// heavisides of positive slope). The two outgoing waves interact when the
/// right characteristic of the left wave is faster than the left
/// characteristic of the right one; they then merge at the collision point
/// and the solution after it is the single wave between `u_l` and `u_r`.
#[allow(
    clippy::too_many_lines,
    reason = "cohesive algorithm kept together for clarity"
)]
fn riemann_two_steps(
    cx: &mut Cx<'_>,
    p: &Problem,
    law: &Law,
    data: NodeId,
    steps: &[NodeId],
) -> Option<NodeId> {
    let x = law.x;
    let [first, second] = steps else {
        return None;
    };
    let mut parsed: Vec<(f64, NodeId)> = Vec::new();
    let zero_node = cx.graph.int(0);
    for &step in &[*first, *second] {
        let argument = *cx.graph.children(step).first()?;
        let slope = derivative(cx.graph, argument, x)?;
        let slope_value = exact_value(cx, slope)?;
        if slope_value <= 0.0 {
            // Only increasing jumps are supported (the data can always be
            // written with increasing heavisides).
            return None;
        }
        let at_zero = cx.graph.substitute(argument, x, zero_node);
        let position = {
            let q = div(cx, at_zero, slope);
            let q = neg(cx.graph, q);
            cx.simplify(q)
        };
        parsed.push((exact_value(cx, position)?, step));
    }
    parsed.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (first_position, first_step) = *parsed.first()?;
    let (second_position, second_step) = *parsed.get(1)?;
    if (second_position - first_position).abs() < 1e-14 {
        return None;
    }
    let states = |cx: &mut Cx<'_>, (left, right): (i64, i64)| -> NodeId {
        let low = cx.graph.int(left);
        let high = cx.graph.int(right);
        let a = cx.graph.replace_subterm(data, first_step, low);
        let b = cx.graph.replace_subterm(a, second_step, high);
        cx.simplify(b)
    };
    let (ul, um, ur) = (states(cx, (0, 0)), states(cx, (1, 0)), states(cx, (1, 1)));
    let (vl, vm, vr) = (
        exact_value(cx, ul)?,
        exact_value(cx, um)?,
        exact_value(cx, ur)?,
    );
    // Convexity of the flux over the three states.
    let (w, _) = dummy(cx, p, "w");
    let speed_w = cx.graph.replace_subterm(law.speed, p.unknown, w);
    let curvature = derivative(cx.graph, speed_w, w)?;
    let w_symbol = cx.graph.symbol_of(w)?;
    let (low, high) = (vl.min(vm).min(vr), vl.max(vm).max(vr));
    let mut convex: Option<bool> = None;
    let mut mixed = false;
    for k in 0..=8_u32 {
        let value = low + (high - low) * f64::from(k) / 8.0;
        let mut env = crate::graph::Env::numeric(0.0);
        env.bind(w_symbol, value);
        let c = cx.graph.eval(curvature, &env).filter(|v| v.is_finite())?;
        if c.abs() < 1e-12 {
            mixed = true;
            continue;
        }
        match convex {
            | None => convex = Some(c > 0.0),
            | Some(known) if known != (c > 0.0) => mixed = true,
            | Some(_) => {},
        }
    }
    if mixed {
        return None;
    }
    let convex = convex?;
    let shifted = |cx: &mut Cx<'_>, position: f64| {
        let node = snapped_value(cx, position);
        sub(cx.graph, x, node)
    };
    let (first_shifted, second_shifted) =
        (shifted(cx, first_position), shifted(cx, second_position));
    let left_wave = wave_contribution(
        cx,
        (ul, um),
        (vl, vm),
        (first_shifted, law.t),
        convex,
        speed_w,
        w,
    )?;
    let right_wave = wave_contribution(
        cx,
        (um, ur),
        (vm, vr),
        (second_shifted, law.t),
        convex,
        speed_w,
        w,
    )?;
    let base = add(
        cx.graph,
        &[ul, left_wave.contribution, right_wave.contribution],
    );
    if left_wave.fast <= right_wave.slow + 1e-12 {
        // The waves separate (rarefactions touch and leave a constant
        // state between them): the two-wave expression is valid for all t.
        return Some(cx.simplify(base));
    }
    // Collision at X = x₁ + v₁⁻ T, T = (x₂ - x₁)/(v₁⁻ - v₂⁺).
    let closing = left_wave.fast - right_wave.slow;
    let collision_time = (second_position - first_position) / closing;
    let collision_position = first_position + left_wave.fast * collision_time;
    let time_node = snapped_value(cx, collision_time);
    let position_node = snapped_value(cx, collision_position);
    let time_shift = sub(cx.graph, law.t, time_node);
    let position_shift = sub(cx.graph, x, position_node);
    let merged = wave_contribution(
        cx,
        (ul, ur),
        (vl, vr),
        (position_shift, time_shift),
        convex,
        speed_w,
        w,
    )?;
    let before_front = sub(cx.graph, time_node, law.t);
    let after_front = sub(cx.graph, law.t, time_node);
    let before = call(cx, "heaviside", &[before_front])?;
    let after = call(cx, "heaviside", &[after_front])?;
    let merged_solution = add(cx.graph, &[ul, merged.contribution]);
    let upper = mul(cx.graph, &[before, base]);
    let lower = mul(cx.graph, &[after, merged_solution]);
    let total = add(cx.graph, &[upper, lower]);
    Some(cx.simplify(total))
}

// ----------------------------------------------------------------------
// Solitons
// ----------------------------------------------------------------------

/// The determinant of a small matrix by cofactor expansion.
fn determinant(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
) -> NodeId {
    let n = m.len();
    if n == 1 {
        return m[0][0];
    }
    let mut terms = Vec::new();
    for j in 0..n {
        let minor: Vec<Vec<NodeId>> = m
            .iter()
            .skip(1)
            .map(|row| {
                row.iter()
                    .enumerate()
                    .filter(|(k, _)| *k != j)
                    .map(|(_, &e)| e)
                    .collect()
            })
            .collect();
        let d = determinant(cx, &minor);
        let term = mul(cx.graph, &[m[0][j], d]);
        terms.push(if j % 2 == 0 {
            term
        } else {
            neg(cx.graph, term)
        });
    }
    add(cx.graph, &terms)
}

/// `pde_kdv_soliton(list(κ…), list(x₀…))`.
pub(super) fn kdv_soliton(
    cx: &mut Cx<'_>,
    kappas: &[NodeId],
    shifts: &[NodeId],
) -> Option<NodeId> {
    let n = kappas.len();
    if n == 0 || n > 4 || shifts.len() != n {
        return None;
    }
    let (x, t) = (cx.graph.sym("x"), cx.graph.sym("t"));
    let (two, four) = (cx.graph.int(2), cx.graph.int(4));
    let mut matrix = Vec::new();
    for m in 0..n {
        let mut row = Vec::new();
        for k in 0..n {
            let (km, kn) = (kappas[m], kappas[k]);
            let sum = add(cx.graph, &[km, kn]);
            let product = mul(cx.graph, &[km, kn]);
            let root = super::util::sqrt(cx, product)?;
            let amplitude = {
                let numerator = mul(cx.graph, &[two, root]);
                div(cx, numerator, sum)
            };
            let shift_m = mul(cx.graph, &[km, shifts[m]]);
            let shift_n = mul(cx.graph, &[kn, shifts[k]]);
            let spatial = {
                let s = mul(cx.graph, &[sum, x]);
                neg(cx.graph, s)
            };
            let (km3, kn3) = (powi(cx.graph, km, 3), powi(cx.graph, kn, 3));
            let cubes = add(cx.graph, &[km3, kn3]);
            let temporal = mul(cx.graph, &[four, cubes, t]);
            let exponent = add(cx.graph, &[shift_m, shift_n, spatial, temporal]);
            let e = call(cx, "exp", &[exponent])?;
            let entry = mul(cx.graph, &[amplitude, e]);
            let one = cx.graph.int(1);
            row.push(if m == k {
                add(cx.graph, &[one, entry])
            } else {
                entry
            });
        }
        matrix.push(row);
    }
    let d = determinant(cx, &matrix);
    let log = call(cx, "ln", &[d])?;
    let first = derivative(cx.graph, log, x)?;
    let second = derivative(cx.graph, first, x)?;
    let minus_two = cx.graph.int(-2);
    let u = mul(cx.graph, &[minus_two, second]);
    Some(cx.simplify(u))
}

/// `4 arctan e^{a x + t/a + c}`.
fn kink(
    cx: &mut Cx<'_>,
    a: NodeId,
    c: NodeId,
) -> Option<NodeId> {
    let (x, t) = (cx.graph.sym("x"), cx.graph.sym("t"));
    let ax = mul(cx.graph, &[a, x]);
    let t_over_a = div(cx, t, a);
    let e = add(cx.graph, &[ax, t_over_a, c]);
    let exp = call(cx, "exp", &[e])?;
    let arctan = call(cx, "atan", &[exp])?;
    let four = cx.graph.int(4);
    Some(mul(cx.graph, &[four, arctan]))
}

/// The N-kink solution of `u_xt = sin u` by repeated Bianchi permutability.
fn bianchi(
    cx: &mut Cx<'_>,
    a: &[NodeId],
    c: &[NodeId],
) -> Option<NodeId> {
    match a.len() {
        | 0 => Some(cx.graph.int(0)),
        | 1 => kink(cx, a[0], c[0]),
        | n => {
            // Remove the last two parameters j, k.
            let (j, k) = (n - 2, n - 1);
            let rest_a: Vec<NodeId> = a.iter().take(j).copied().collect();
            let rest_c: Vec<NodeId> = c.iter().take(j).copied().collect();
            let with = |list: &[NodeId], extra: NodeId| {
                let mut v = list.to_vec();
                v.push(extra);
                v
            };
            let u_s = bianchi(cx, &rest_a, &rest_c)?;
            let u_j = bianchi(cx, &with(&rest_a, a[j]), &with(&rest_c, c[j]))?;
            let u_k = bianchi(cx, &with(&rest_a, a[k]), &with(&rest_c, c[k]))?;
            let (plus, minus) = (add(cx.graph, &[a[j], a[k]]), sub(cx.graph, a[j], a[k]));
            let ratio = div(cx, plus, minus);
            let diff = sub(cx.graph, u_j, u_k);
            let quarter = {
                let four = cx.graph.int(4);
                div(cx, diff, four)
            };
            let tan = call(cx, "tan", &[quarter])?;
            let inner = mul(cx.graph, &[ratio, tan]);
            let arctan = call(cx, "atan", &[inner])?;
            let four = cx.graph.int(4);
            let correction = mul(cx.graph, &[four, arctan]);
            Some(add(cx.graph, &[u_s, correction]))
        },
    }
}

/// `pde_sine_gordon_soliton(list(a…), list(c…))`.
pub(super) fn sine_gordon_soliton(
    cx: &mut Cx<'_>,
    a: &[NodeId],
    c: &[NodeId],
) -> Option<NodeId> {
    if a.is_empty() || a.len() > 3 || a.len() != c.len() {
        return None;
    }
    let u = bianchi(cx, a, c)?;
    if contains_op(cx.graph, u, "diff") {
        return None;
    }
    Some(cx.simplify(u))
}

/// `pde_nls_soliton(list(η, v, x₀, φ₀))`: the bright soliton
/// `ψ = η sech(η (x - v t - x₀)) exp(i (v x + (η² - v²) t / 2 + φ₀))` of
/// `i ψ_t + ψ_xx/2 + |ψ|² ψ = 0`.
pub(super) fn nls_soliton(
    cx: &mut Cx<'_>,
    parameters: &[NodeId],
) -> Option<NodeId> {
    let &[eta, v, x0, phase] = parameters else {
        return None;
    };
    let (x, t) = (cx.graph.sym("x"), cx.graph.sym("t"));
    let i_unit = call(cx, "I", &[])?;
    let vt = mul(cx.graph, &[v, t]);
    let moving = {
        let a = sub(cx.graph, x, vt);
        sub(cx.graph, a, x0)
    };
    let argument = mul(cx.graph, &[eta, moving]);
    let sech = call(cx, "sech", &[argument])?;
    let amplitude = mul(cx.graph, &[eta, sech]);
    let vx = mul(cx.graph, &[v, x]);
    let (eta2, v2) = (powi(cx.graph, eta, 2), powi(cx.graph, v, 2));
    let half = cx.graph.num(crate::graph::Number::fraction(1, 2)?);
    let frequency = {
        let gap = sub(cx.graph, eta2, v2);
        mul(cx.graph, &[half, gap, t])
    };
    let total = add(cx.graph, &[vx, frequency, phase]);
    let exponent = mul(cx.graph, &[i_unit, total]);
    let carrier = call(cx, "exp", &[exponent])?;
    let psi = mul(cx.graph, &[amplitude, carrier]);
    Some(cx.simplify(psi))
}

/// One wave of a Riemann solution.
enum Wave {
    Shock { from: f64, to: f64, speed: f64 },
    Fan { from: f64, to: f64 },
}

fn snapped_value(
    cx: &mut Cx<'_>,
    v: f64,
) -> NodeId {
    for q in 1..=24_i64 {
        #[allow(
            clippy::cast_precision_loss,
            reason = "precision/range checked by caller invariants"
        )]
        let scaled = (v * q as f64).round();
        #[allow(
            clippy::cast_precision_loss,
            reason = "precision/range checked by caller invariants"
        )]
        if (v * q as f64 - scaled).abs() < 1e-7 {
            #[allow(
                clippy::cast_possible_truncation,
                reason = "precision/range checked by caller invariants"
            )]
            if let Some(n) = crate::graph::Number::fraction(scaled as i64, q) {
                return cx.graph.num(n);
            }
        }
    }
    cx.graph.num(crate::graph::Number::from(v))
}

/// The Riemann problem for a flux that is neither convex nor concave
/// between the states: the waves follow the lower convex envelope of the
/// flux on `[u_l, u_r]` (for `u_l < u_r`) or the upper concave envelope (for
/// `u_l > u_r`) — chords of the envelope are shocks or contact
/// discontinuities (Oleinik), its curved parts rarefaction fans. The
/// envelope is found on a fine grid and the tangent points refined.
#[allow(
    clippy::too_many_lines,
    reason = "cohesive algorithm kept together for clarity"
)]
fn hull_riemann(
    cx: &mut Cx<'_>,
    (ul, ur): (NodeId, NodeId),
    (vl, vr): (f64, f64),
    speed_w: NodeId,
    w: NodeId,
    shifted: NodeId,
    t: NodeId,
) -> Option<NodeId> {
    const CELLS: usize = 4000;
    let flux = antiderivative(cx, speed_w, w)?;
    let w_symbol = cx.graph.symbol_of(w)?;
    let at = |cx: &Cx<'_>, node: NodeId, v: f64| -> Option<f64> {
        let mut env = crate::graph::Env::numeric(0.0);
        env.bind(w_symbol, v);
        cx.graph.eval(node, &env).filter(|x| x.is_finite())
    };
    let (lo, hi) = (vl.min(vr), vl.max(vr));
    let sign = if vl < vr { 1.0 } else { -1.0 };
    let us: Vec<f64> = (0..=CELLS)
        .map(|k| lo + (hi - lo) * k as f64 / CELLS as f64)
        .collect();
    let fs: Vec<f64> = us.iter().map(|&u| at(cx, flux, u)).collect::<Option<_>>()?;
    // The lower hull of (u, sign f).
    let g = |k: usize| sign * fs.get(k).copied().unwrap_or(0.0);
    let scale = fs.iter().fold(0.0_f64, |a, b| a.max(b.abs())).max(1e-300);
    let mut hull: Vec<usize> = Vec::new();
    for k in 0..=CELLS {
        while hull.len() >= 2 {
            let (a, b) = (hull[hull.len() - 2], hull[hull.len() - 1]);
            let cross = (us[b] - us[a]) * (g(k) - g(a)) - (g(b) - g(a)) * (us[k] - us[a]);
            if cross <= 1e-12 * scale * (hi - lo) {
                hull.pop();
            } else {
                break;
            }
        }
        hull.push(k);
    }
    // The waves in order from the left state.
    let mut edges: Vec<(usize, usize)> = hull.windows(2).map(|pair| (pair[0], pair[1])).collect();
    if vl > vr {
        edges.reverse();
    }
    let mut waves: Vec<Wave> = Vec::new();
    for &(a, b) in &edges {
        let (from_index, to_index) = if vl < vr { (a, b) } else { (b, a) };
        let (from, to) = (us[from_index], us[to_index]);
        if b - a >= 3 {
            let speed = (fs[b] - fs[a]) / (us[b] - us[a]);
            waves.push(Wave::Shock { from, to, speed });
        } else if let Some(Wave::Fan { to: end, .. }) = waves.last_mut() {
            *end = to;
        } else {
            waves.push(Wave::Fan { from, to });
        }
    }
    // Refine the tangent points of chords whose other end is a given state.
    let refine = |cx: &Cx<'_>, fixed: f64, near: f64| -> Option<f64> {
        let step = (hi - lo) * 6.0 / CELLS as f64;
        let (mut a, mut b) = ((near - step).max(lo), (near + step).min(hi));
        let slope = |cx: &Cx<'_>, v: f64| -> Option<f64> {
            let fv = at(cx, flux, v)?;
            let ff = at(cx, flux, fixed)?;
            Some(sign * (fv - ff) / (v - fixed))
        };
        for _ in 0..80 {
            let (m1, m2) = (a + (b - a) / 3.0, b - (b - a) / 3.0);
            if (slope(cx, m1)? < slope(cx, m2)?) == (near > fixed) {
                b = m2;
            } else {
                a = m1;
            }
        }
        Some(f64::midpoint(a, b))
    };
    // Chord ends: refine against a fixed outer state.
    for wave in &mut waves {
        if let Wave::Shock { from, to, speed } = wave {
            let from_fixed = (*from - vl).abs() < 1e-12;
            let to_fixed = (*to - vr).abs() < 1e-12;
            if from_fixed && !to_fixed {
                if let Some(r) = refine(cx, *from, *to) {
                    *to = r;
                }
            } else if to_fixed
                && !from_fixed
                && let Some(r) = refine(cx, *to, *from)
            {
                *from = r;
            }
            let (ff, ft) = (at(cx, flux, *from)?, at(cx, flux, *to)?);
            *speed = (ft - ff) / (*to - *from);
        }
    }
    // Make consecutive states agree after the refinement.
    for index in 1..waves.len() {
        let previous_end = match &waves[index - 1] {
            | Wave::Shock { to, .. } | Wave::Fan { to, .. } => *to,
        };
        match &mut waves[index] {
            | Wave::Shock { from, .. } | Wave::Fan { from, .. } => *from = previous_end,
        }
    }
    // Assemble the solution by the Heaviside functions of the fronts.
    let one = cx.graph.int(1);
    let mut terms = vec![ul];
    let front = |cx: &mut Cx<'_>, speed: NodeId| {
        let st = mul(cx.graph, &[speed, t]);
        let argument = sub(cx.graph, shifted, st);
        call(cx, "heaviside", &[argument])
    };
    let xi = {
        let q = div(cx, shifted, t);
        cx.simplify(q)
    };
    for wave in &waves {
        match *wave {
            | Wave::Shock { from, to, speed } => {
                let (n_speed, jump) = (snapped_value(cx, speed), snapped_value(cx, to - from));
                let h = front(cx, n_speed)?;
                terms.push(mul(cx.graph, &[jump, h]));
            },
            | Wave::Fan { from, to } => {
                let (s_left, s_right) = (at(cx, speed_w, from)?, at(cx, speed_w, to)?);
                let (n_left, n_right) = (snapped_value(cx, s_left), snapped_value(cx, s_right));
                let (n_from, n_to) = (snapped_value(cx, from), snapped_value(cx, to));
                // The inverse of the flux derivative on [from, to].
                let marker = cx.graph.sym("xi_fan");
                let equation = sub(cx.graph, speed_w, marker);
                let roots = solve_for(cx.graph, equation, w, 0)?;
                let middle = f64::midpoint(from, to);
                let speed_middle = at(cx, speed_w, middle)?;
                let marker_symbol = cx.graph.symbol_of(marker)?;
                let mut best: Option<(f64, NodeId)> = None;
                for root in roots {
                    let mut env = crate::graph::Env::numeric(0.0);
                    env.bind(marker_symbol, speed_middle);
                    if let Some(v) = cx.graph.eval(root, &env).filter(|v| v.is_finite()) {
                        let distance = (v - middle).abs();
                        if best.is_none_or(|(d, _)| distance < d) {
                            best = Some((distance, root));
                        }
                    }
                }
                let (_, root) = best?;
                let inverse = cx.graph.substitute(root, marker, xi);
                let h_left = front(cx, n_left)?;
                let h_right = front(cx, n_right)?;
                let inside = {
                    let rise = sub(cx.graph, inverse, n_from);
                    let not_right = sub(cx.graph, one, h_right);
                    mul(cx.graph, &[rise, h_left, not_right])
                };
                terms.push(inside);
                let jump = sub(cx.graph, n_to, n_from);
                terms.push(mul(cx.graph, &[jump, h_right]));
            },
        }
    }
    let u = add(cx.graph, &terms);
    let _ = ur;
    Some(cx.simplify(u))
}

// ----------------------------------------------------------------------
// The tanh method
// ----------------------------------------------------------------------

/// Polynomials in `T` as coefficient vectors.
fn poly_derivative(p: &[f64]) -> Vec<f64> {
    p.iter()
        .enumerate()
        .skip(1)
        .map(|(k, c)| c * k as f64)
        .collect()
}

fn poly_eval(
    p: &[f64],
    t: f64,
) -> f64 {
    p.iter().rev().fold(0.0, |acc, c| acc * t + c)
}

/// `μ (1 - T²) dP/dT`, the derivative of `P(tanh(μ ξ))` with respect to `ξ`.
fn poly_x_derivative(
    p: &[f64],
    mu: f64,
) -> Vec<f64> {
    let d = poly_derivative(p);
    let mut out = vec![0.0; d.len() + 2];
    for (k, c) in d.iter().enumerate() {
        out[k] += mu * c;
        out[k + 2] -= mu * c;
    }
    out
}

/// Solves `J δ = r` via [`crate::kernels::dense::solve_linear_rows`].
/// Polynomials `Σ c S^i T^j` (`j ∈ {0, 1}`, `S = sech`, `T = tanh`, `T² = 1 - S²`).
type SechPoly = std::collections::BTreeMap<(usize, usize), f64>;

/// `d/dξ` of `P(S, T)` for `ξ = μ (x - c t)`: `S' = -μ S T`, `T' = μ S²`.
fn sech_x_derivative(
    p: &SechPoly,
    mu: f64,
) -> SechPoly {
    let mut out = SechPoly::new();
    let mut add_term = |key: (usize, usize), v: f64| {
        *out.entry(key).or_insert(0.0) += v;
    };
    for (&(i, j), &c) in p {
        if i > 0 {
            let w = -(i as f64) * mu * c;
            if j == 0 {
                add_term((i, 1), w);
            } else {
                add_term((i, 0), w);
                add_term((i + 2, 0), -w);
            }
        }
        if j == 1 {
            add_term((i + 2, 0), mu * c);
        }
    }
    out
}

fn sech_eval(
    p: &SechPoly,
    t: f64,
) -> f64 {
    let s = (1.0 - t * t).max(0.0).sqrt();
    p.iter()
        .map(|(&(i, j), &c)| {
            c * s.powi(i32::try_from(i).unwrap_or(0)) * t.powi(i32::try_from(j).unwrap_or(0))
        })
        .sum()
}

/// Travelling-wave solutions `u = Σ_{j=0}^{m} a_j tanh^j(μ (x - c t))` of a
/// scalar evolution equation whose residual is a polynomial in the
/// derivatives of `u` (`KdV`, `mKdV`, Burgers, Allen–Cahn, Fisher, …). The
/// unknowns `a_j, μ, c` make the residual, a polynomial in `T = tanh`,
/// vanish; the polynomial system is solved by Levenberg–Marquardt from
/// several starts on the residual sampled at points of `(-1, 1)`, the
/// solution is rounded to small fractions when that keeps the residual
/// zero, and the first non-trivial solution (`a_m ≠ 0`, `μ ≠ 0`) of the
/// smallest degree `m ≤ 3` is returned. Equations that have a family of
/// solutions (`KdV`: any speed) yield one member.
#[allow(
    clippy::too_many_lines,
    reason = "cohesive algorithm kept together for clarity"
)]
fn tanh_method(
    cx: &mut Cx<'_>,
    p: &Problem,
) -> Option<NodeId> {
    if p.dimension() != 2 || !p.homogeneous(cx.graph) {
        return None;
    }
    let time = p.time(cx.graph);
    let space = 1 - time;
    let (x, t) = (p.vars[space], p.vars[time]);
    // Replace u and its jets by symbols so that the residual can be evaluated.
    let mut residual = p.residual;
    let mut bindings: Vec<(crate::graph::SymbolId, Vec<u32>)> = Vec::new();
    let mut jets: Vec<(Vec<u32>, NodeId)> = p.jets.clone();
    jets.sort_by_key(|(i, _)| std::cmp::Reverse(i.iter().sum::<u32>()));
    for (index, node) in &jets {
        let symbol = cx.graph.interner_mut().fresh_symbol("j");
        let marker = cx.graph.symbol_node(symbol);
        residual = cx.graph.replace_subterm(residual, *node, marker);
        bindings.push((symbol, index.clone()));
    }
    let u_symbol = cx.graph.interner_mut().fresh_symbol("j");
    let u_marker = cx.graph.symbol_node(u_symbol);
    residual = cx.graph.replace_subterm(residual, p.unknown, u_marker);
    let free = cx.graph.free_symbols(cx.graph.find(residual)).to_vec();
    let known: Vec<crate::graph::SymbolId> = bindings
        .iter()
        .map(|(s, _)| *s)
        .chain(std::iter::once(u_symbol))
        .collect();
    if free.iter().any(|s| !known.contains(s)) {
        return None;
    }
    let samples: Vec<f64> = (0..28)
        .map(|k| -0.93 + 1.86 * f64::from(k) / 27.0)
        .collect();
    let unknown_index = p.unit(space, 1);
    let _ = unknown_index;
    let evaluate = |cx: &Cx<'_>, z: &[f64], degree: usize, sech: bool| -> Option<Vec<f64>> {
        let (a, mu, c) = (&z[..=degree], z[degree + 1], z[degree + 2]);
        // Derivatives in x: P, D P, D² P, …
        let mut by_order: Vec<Vec<f64>> = vec![a.to_vec()];
        let mut by_order_sech: Vec<SechPoly> =
            vec![a.iter().enumerate().map(|(k, &v)| ((k, 0), v)).collect()];
        for _ in 0..4 {
            if sech {
                let last = by_order_sech.last()?;
                let next = sech_x_derivative(last, mu);
                by_order_sech.push(next);
            } else {
                let last = by_order.last()?.clone();
                by_order.push(poly_x_derivative(&last, mu));
            }
        }
        let mut out = Vec::new();
        for &tv in &samples {
            let mut env = crate::graph::Env::numeric(0.0);
            let evaluated = |order: usize| -> Option<f64> {
                if sech {
                    Some(sech_eval(by_order_sech.get(order)?, tv))
                } else {
                    Some(poly_eval(by_order.get(order)?, tv))
                }
            };
            env.bind(u_symbol, evaluated(0)?);
            for (symbol, index) in &bindings {
                let (nx, nt) = (index[space] as usize, index[time] as usize);
                let order = nx + nt;
                let value = (-c).powi(i32::try_from(nt).ok()?) * evaluated(order)?;
                env.bind(*symbol, value);
            }
            out.push(cx.graph.eval(residual, &env).filter(|v| v.is_finite())?);
        }
        Some(out)
    };
    let mut seed = 0x2545_f491_4f6c_dd1d_u64;
    let mut random = move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1_u64 << 53) as f64 * 4.0 - 2.0
    };
    for (sech, degree) in [
        (false, 1_usize),
        (true, 1),
        (false, 2),
        (true, 2),
        (false, 3),
        (true, 3),
        (false, 4),
        (true, 4),
        (false, 5),
    ] {
        let dimension = degree + 3;
        for _start in 0..80 {
            let mut z: Vec<f64> = (0..dimension).map(|_| random()).collect();
            let mut lambda = 1e-2;
            let mut current = evaluate(cx, &z, degree, sech);
            for _ in 0..120 {
                let Some(r) = current.clone() else {
                    break;
                };
                let norm: f64 = r.iter().map(|v| v * v).sum();
                if norm < 1e-24 {
                    break;
                }
                // Finite-difference Jacobian.
                let mut jacobian = vec![vec![0.0; dimension]; r.len()];
                let mut ok = true;
                for k in 0..dimension {
                    let mut zp = z.clone();
                    let h = 1e-7 * z[k].abs().max(1.0);
                    zp[k] += h;
                    match evaluate(cx, &zp, degree, sech) {
                        | Some(rp) => {
                            for (row, (a, b)) in jacobian.iter_mut().zip(rp.iter().zip(&r)) {
                                row[k] = (a - b) / h;
                            }
                        },
                        | None => ok = false,
                    }
                }
                if !ok {
                    break;
                }
                let mut normal = vec![vec![0.0; dimension]; dimension];
                let mut gradient = vec![0.0; dimension];
                for (row, rv) in jacobian.iter().zip(&r) {
                    for i in 0..dimension {
                        gradient[i] -= row[i] * rv;
                        for j in 0..dimension {
                            normal[i][j] += row[i] * row[j];
                        }
                    }
                }
                let mut improved = false;
                for _ in 0..12 {
                    let mut damped = normal.clone();
                    for (i, row) in damped.iter_mut().enumerate() {
                        row[i] += lambda * (1.0 + normal[i][i]);
                    }
                    if let Ok(step) = crate::kernels::dense::solve_linear_rows(&damped, &gradient) {
                        let candidate: Vec<f64> = z.iter().zip(&step).map(|(a, b)| a + b).collect();
                        if let Some(rc) = evaluate(cx, &candidate, degree, sech) {
                            let candidate_norm: f64 = rc.iter().map(|v| v * v).sum();
                            if candidate_norm < norm {
                                z = candidate;
                                current = Some(rc);
                                lambda = (lambda * 0.3).max(1e-12);
                                improved = true;
                                break;
                            }
                        }
                    }
                    lambda *= 4.0;
                }
                if !improved {
                    break;
                }
            }
            let Some(r) = current else {
                continue;
            };
            let worst = r.iter().fold(0.0_f64, |a, b| a.max(b.abs()));
            let (leading, mu) = (z[degree], z[degree + 1]);
            if worst > 1e-9 || leading.abs() < 2e-2 || mu.abs() < 5e-2 {
                continue;
            }
            // Round to small fractions when the residual stays zero.
            let snap = |v: f64| -> f64 {
                for q in 1..=48_i64 {
                    #[allow(
                        clippy::cast_precision_loss,
                        reason = "precision/range checked by caller invariants"
                    )]
                    let scaled = (v * q as f64).round();
                    #[allow(
                        clippy::cast_precision_loss,
                        reason = "precision/range checked by caller invariants"
                    )]
                    if (v * q as f64 - scaled).abs() < 1e-6 {
                        #[allow(
                            clippy::cast_precision_loss,
                            reason = "precision/range checked by caller invariants"
                        )]
                        return scaled / q as f64;
                    }
                }
                v
            };
            let rounded: Vec<f64> = z.iter().map(|&v| snap(v)).collect();
            let chosen = match evaluate(cx, &rounded, degree, sech) {
                | Some(rr) if rr.iter().all(|v| v.abs() < 1e-8) => rounded,
                | _ => z,
            };
            // Assemble Σ a_j tanh(μ (x - c t))^j.
            let number = |cx: &mut Cx<'_>, v: f64| -> Option<NodeId> {
                for q in 1..=48_i64 {
                    #[allow(
                        clippy::cast_precision_loss,
                        reason = "precision/range checked by caller invariants"
                    )]
                    let scaled = (v * q as f64).round();
                    #[allow(
                        clippy::cast_precision_loss,
                        reason = "precision/range checked by caller invariants"
                    )]
                    if (v * q as f64 - scaled).abs() < 1e-12 {
                        #[allow(
                            clippy::cast_possible_truncation,
                            reason = "precision/range checked by caller invariants"
                        )]
                        return Some(
                            cx.graph
                                .num(crate::graph::Number::fraction(scaled as i64, q)?),
                        );
                    }
                }
                Some(cx.graph.num(crate::graph::Number::from(v)))
            };
            let (mu_node, c_node) = (
                number(cx, chosen[degree + 1])?,
                number(cx, chosen[degree + 2])?,
            );
            let ct = mul(cx.graph, &[c_node, t]);
            let xi = sub(cx.graph, x, ct);
            let argument = mul(cx.graph, &[mu_node, xi]);
            let tanh = if sech {
                let cosh = call(cx, "cosh", &[argument])?;
                let one = cx.graph.int(1);
                div(cx, one, cosh)
            } else {
                call(cx, "tanh", &[argument])?
            };
            let mut terms = Vec::new();
            for (j, &a) in chosen.iter().take(degree + 1).enumerate() {
                if a.abs() < 1e-12 {
                    continue;
                }
                let a_node = number(cx, a)?;
                let power = powi(cx.graph, tanh, i64::try_from(j).ok()?);
                terms.push(mul(cx.graph, &[a_node, power]));
            }
            let u = add(cx.graph, &terms);
            return Some(cx.simplify(u));
        }
    }
    None
}

/// `pde_kdv_reflectionless(N, κ)`: the solution of `u_t - 6 u u_x + u_xxx = 0`
/// with the reflectionless datum `u(x, 0) = -N (N + 1) κ² sech²(κ x)`. The
/// scattering data of that potential are the eigenvalues `κ_n = n κ`
/// (`n = 1..N`) with the norming constants of the Pöschl–Teller well,
/// `c_n² = 2 κ_n Π_{m≠n} (n + m)/|n - m|`, i.e. the shifts below in the
/// determinant formula of [`kdv_soliton`].
pub(super) fn kdv_reflectionless(
    cx: &mut Cx<'_>,
    n: NodeId,
    kappa: NodeId,
) -> Option<NodeId> {
    let count = usize::try_from(exact_value(cx, n)?.round() as i64).ok()?;
    if count == 0 || count > 4 {
        return None;
    }
    let mut kappas = Vec::new();
    let mut shifts = Vec::new();
    for k in 1..=count {
        let order = cx.graph.int(i64::try_from(k).ok()?);
        kappas.push(mul(cx.graph, &[order, kappa]));
        let mut logs = Vec::new();
        for m in 1..=count {
            if m != k {
                let ratio = cx.graph.num(crate::graph::Number::fraction(
                    i64::try_from(k + m).ok()?,
                    i64::try_from(k.abs_diff(m)).ok()?,
                )?);
                logs.push(call(cx, "ln", &[ratio])?);
            }
        }
        let total = add(cx.graph, &logs);
        let denominator = cx.graph.num(crate::graph::Number::fraction(
            1,
            i64::try_from(2 * k).ok()?,
        )?);
        let scaled = mul(cx.graph, &[denominator, total]);
        let inverse = div(cx, scaled, kappa);
        shifts.push(inverse);
    }
    kdv_soliton(cx, &kappas, &shifts)
}

/// `pde_darboux_kdv(u, ψ)`: one Darboux transformation of a solution `u(x, t)`
/// of `u_t - 6 u u_x + u_xxx = 0` with an eigenfunction `ψ` of the Lax pair
/// (`-ψ_xx + u ψ = λ ψ`, `ψ_t = 4 ψ_xxx - 6 u ψ_x - 3 u_x ψ`):
/// `ũ = u - 2 ∂²_x ln ψ`.
pub(super) fn darboux_kdv(
    cx: &mut Cx<'_>,
    u: NodeId,
    psi: NodeId,
) -> Option<NodeId> {
    let x = cx.graph.sym("x");
    let log = call(cx, "ln", &[psi])?;
    let first = derivative(cx.graph, log, x)?;
    let second = derivative(cx.graph, first, x)?;
    let two = cx.graph.int(2);
    let correction = mul(cx.graph, &[two, second]);
    let result = sub(cx.graph, u, correction);
    Some(cx.simplify(result))
}

/// `pde_hodograph(λ(r, s), μ(r, s))`: the hodograph transformation of the
/// diagonal quasilinear system `r_t + λ r_x = 0`, `s_t + μ s_x = 0`.
/// Exchanging dependent and independent variables (`x(r, s)`, `t(r, s)`)
/// gives the *linear* system `x_s = λ t_s`, `x_r = μ t_r`; eliminating `x`
/// leaves the Euler–Poisson–Darboux type equation
/// `(λ - μ) t_rs + λ_r t_s - μ_s t_r = 0` for `t(r, s)`, returned as an
/// equation; `x` follows from `x_r = μ t_r`.
pub(super) fn hodograph(
    cx: &mut Cx<'_>,
    lambda: NodeId,
    mu: NodeId,
) -> Option<NodeId> {
    let (r, s) = (cx.graph.sym("r"), cx.graph.sym("s"));
    let head = cx.graph.sym("t");
    let unknown = cx.graph.node(crate::graph::op::core::APPLY, &[head, r, s]);
    let vars = [r, s];
    let t_rs = super::util::jet(cx, unknown, &vars, &[1, 1])?;
    let t_r = super::util::jet(cx, unknown, &vars, &[1, 0])?;
    let t_s = super::util::jet(cx, unknown, &vars, &[0, 1])?;
    let lambda_r = derivative(cx.graph, lambda, r)?;
    let mu_s = derivative(cx.graph, mu, s)?;
    let gap = sub(cx.graph, lambda, mu);
    let first = mul(cx.graph, &[gap, t_rs]);
    let second = mul(cx.graph, &[lambda_r, t_s]);
    let third = {
        let product = mul(cx.graph, &[mu_s, t_r]);
        neg(cx.graph, product)
    };
    let left = add(cx.graph, &[first, second, third]);
    let left = cx.simplify(left);
    let zero = cx.graph.int(0);
    Some(cx.graph.node(crate::graph::op::core::EQ, &[left, zero]))
}

/// `pde_hodograph_riemann(N)`: the Riemann function of the Euler-Poisson-Darboux
/// hodograph equation `(r - s) t_rs + N (t_s - t_r) = 0` for the field point
/// `(r, s)`, as a function of the integration point `(rho, sigma)`:
/// `((rho - sigma)/(r - s))^N 2F1(N, 1 - N; 1; z)` with
/// `z = (rho - r)(sigma - s)/((r - s)(rho - sigma))` (see [`super::riemann`]).
/// Valid for every `N`, in particular the non-integer values (`N = 3/2` for
/// shallow water) that have no elementary general solution.
pub(super) fn hodograph_riemann(
    cx: &mut Cx<'_>,
    n: NodeId,
) -> Option<NodeId> {
    let (r, s) = (cx.graph.sym("r"), cx.graph.sym("s"));
    let (rho, sigma) = (cx.graph.sym("rho"), cx.graph.sym("sigma"));
    let field_gap = sub(cx.graph, r, s);
    let point_gap = sub(cx.graph, rho, sigma);
    let ratio = div(cx, point_gap, field_gap);
    let scale = pow(cx.graph, ratio, n);
    let one = cx.graph.int(1);
    let two = cx.graph.int(2);
    let one_minus_n = sub(cx.graph, one, n);
    let left = sub(cx.graph, rho, r);
    let right = sub(cx.graph, sigma, s);
    let numerator = mul(cx.graph, &[left, right]);
    let denominator = mul(cx.graph, &[field_gap, point_gap]);
    let z = div(cx, numerator, denominator);
    let series = call(cx, "hyperpfq", &[two, n, one_minus_n, one, z])?;
    let value = mul(cx.graph, &[scale, series]);
    Some(cx.simplify(value))
}

/// `pde_crum_kdv(u, list(ψ₁, …, ψ_n))`: the `n`-fold Darboux (Crum)
/// transformation of a solution `u(x, t)` of `u_t - 6 u u_x + u_xxx = 0` by
/// Lax eigenfunctions `ψ_j` (`-ψ_xx + u ψ = λ_j ψ` with the time part of the
/// Lax pair): `ũ = u - 2 ∂²_x ln W(ψ₁, …, ψ_n)` with the Wronskian
/// `W = det(∂_x^{i-1} ψ_j)`.
pub(super) fn crum_kdv(
    cx: &mut Cx<'_>,
    u: NodeId,
    psis: &[NodeId],
) -> Option<NodeId> {
    let n = psis.len();
    if n == 0 || n > 5 {
        return None;
    }
    let x = cx.graph.sym("x");
    let mut matrix: Vec<Vec<NodeId>> = Vec::new();
    let mut row: Vec<NodeId> = psis.to_vec();
    for _ in 0..n {
        matrix.push(row.clone());
        let mut next = Vec::new();
        for &entry in &row {
            let d = derivative(cx.graph, entry, x)?;
            next.push(cx.simplify(d));
        }
        row = next;
    }
    let w = determinant(cx, &matrix);
    let w = cx.simplify(w);
    let log = call(cx, "ln", &[w])?;
    let first = derivative(cx.graph, log, x)?;
    let second = derivative(cx.graph, first, x)?;
    let two = cx.graph.int(2);
    let correction = mul(cx.graph, &[two, second]);
    let result = sub(cx.graph, u, correction);
    Some(cx.simplify(result))
}

/// `pde_hodograph_solution(F(r), G(s), λ, μ)`: the hodograph solution of
/// `r_t + λ r_x = 0`, `s_t + μ s_x = 0`.
///
/// * *Decoupled* `λ(r)`, `μ(s)` (for example the affine `λ = a r + c`,
///   `μ = e s + f`): each invariant is carried along its own characteristic,
///   `x = λ(r) t + F(r) = μ(s) t + G(s)`, so that
///   `t = (G(s) - F(r))/(λ(r) - μ(s))` and `x = λ t + F`.
/// * *Coupled affine* `λ = a r + b s + c`, `μ = b r + a s + c` with
///   `κ = a - b` and `N = a/κ` an integer `≥ 2` (the Riemann invariants of
///   a polytropic gas with `γ = (2N + 1)/(2N - 1)` give `N = 2` for
///   `γ = 5/3`; the hodograph equation is then of Euler–Poisson–Darboux type
///   `E(N, N)`): the hodograph equation
///   `(r - s) t_rs + N (t_s - t_r) = 0` has the general solution (Darboux)
///   `t = ∂_r^{N-1} ∂_s^{N-1} W`, `W = (F(r) + G(s))/(r - s)` with two
///   arbitrary functions, and `x = λ t - κ (N - 1) ∂_r^{N-1} ∂_s^{N-2} W`
///   follows from `x_s = λ t_s`, `x_r = μ t_r` (the integration constant in
///   `r` vanishes identically).
///
/// The result is `list(x(r, s), t(r, s))`, and `x`, `t` satisfy both linear
/// hodograph equations `x_s = λ t_s`, `x_r = μ t_r`. `None` for any other
/// coupled system (a non-integer `N`, as for shallow water with `N = 3/2`,
/// needs Riemann's method: `pde_hodograph_riemann(N)` gives the Riemann
/// function in hypergeometric form and
/// [`super::riemann::epd_goursat`] the solution of the Goursat problem).
pub(super) fn hodograph_decoupled(
    cx: &mut Cx<'_>,
    f: NodeId,
    g: NodeId,
    lambda: NodeId,
    mu: NodeId,
) -> Option<NodeId> {
    let (r, s) = (cx.graph.sym("r"), cx.graph.sym("s"));
    let (r_symbol, s_symbol) = (cx.graph.symbol_of(r)?, cx.graph.symbol_of(s)?);
    let depends =
        |cx: &Cx<'_>, node: NodeId, symbol| cx.graph.depends_on(cx.graph.find(node), symbol);
    if depends(cx, f, s_symbol) || depends(cx, g, r_symbol) {
        return None;
    }
    if depends(cx, lambda, s_symbol) || depends(cx, mu, r_symbol) {
        return hodograph_coupled(cx, f, g, lambda, mu);
    }
    let numerator = sub(cx.graph, g, f);
    let denominator = sub(cx.graph, lambda, mu);
    let t = div(cx, numerator, denominator);
    let speed_time = mul(cx.graph, &[lambda, t]);
    let x = add(cx.graph, &[speed_time, f]);
    let (x, t) = (cx.simplify(x), cx.simplify(t));
    Some(cx.graph.node(crate::graph::op::core::LIST, &[x, t]))
}

/// The coupled affine case of [`hodograph_decoupled`].
fn hodograph_coupled(
    cx: &mut Cx<'_>,
    f: NodeId,
    g: NodeId,
    lambda: NodeId,
    mu: NodeId,
) -> Option<NodeId> {
    let (r, s) = (cx.graph.sym("r"), cx.graph.sym("s"));
    let zero = cx.graph.int(0);
    let coefficient = |cx: &mut Cx<'_>, node: NodeId, wrt: NodeId| -> Option<NodeId> {
        let d = derivative(cx.graph, node, wrt)?;
        let d = cx.simplify(d);
        super::modes::exact_value(cx, d)?;
        Some(d)
    };
    let (a, b) = (coefficient(cx, lambda, r)?, coefficient(cx, lambda, s)?);
    let (d, e) = (coefficient(cx, mu, r)?, coefficient(cx, mu, s)?);
    // mu = b r + a s + c with the same constant as lambda.
    let same = |cx: &mut Cx<'_>, x: NodeId, y: NodeId| {
        let gap = sub(cx.graph, x, y);
        let gap = cx.simplify(gap);
        cx.is_zero(gap)
    };
    if !same(cx, a, e) || !same(cx, b, d) {
        return None;
    }
    let constant = |cx: &mut Cx<'_>, node: NodeId| {
        let at_r = cx.graph.substitute(node, r, zero);
        let at_s = cx.graph.substitute(at_r, s, zero);
        cx.simplify(at_s)
    };
    let (c_lambda, c_mu) = (constant(cx, lambda), constant(cx, mu));
    if !same(cx, c_lambda, c_mu) {
        return None;
    }
    let kappa = sub(cx.graph, a, b);
    let kappa = cx.simplify(kappa);
    if cx.is_zero(kappa) {
        return None;
    }
    let ratio = div(cx, a, kappa);
    let order = super::modes::exact_value(cx, ratio)?;
    if (order - order.round()).abs() > 1e-9 || !(2.0..=5.0).contains(&order.round()) {
        return None;
    }
    #[allow(
        clippy::cast_possible_truncation,
        reason = "precision/range checked by caller invariants"
    )]
    let order = order.round() as usize;
    // W = (F + G)/(r - s) and its mixed derivatives.
    let total = add(cx.graph, &[f, g]);
    let gap = sub(cx.graph, r, s);
    let w = div(cx, total, gap);
    let w = cx.simplify(w);
    let differentiate =
        |cx: &mut Cx<'_>, node: NodeId, wrt: NodeId, times: usize| -> Option<NodeId> {
            let mut current = node;
            for _ in 0..times {
                let next = derivative(cx.graph, current, wrt)?;
                current = cx.simplify(next);
            }
            Some(current)
        };
    let in_s = differentiate(cx, w, s, order - 2)?;
    let y_part = differentiate(cx, in_s, r, order - 1)?;
    let in_s_more = differentiate(cx, in_s, s, 1)?;
    let t = differentiate(cx, in_s_more, r, order - 1)?;
    let speed_time = mul(cx.graph, &[lambda, t]);
    let scale = {
        let n_minus_one = cx.graph.int(i64::try_from(order - 1).ok()?);
        mul(cx.graph, &[kappa, n_minus_one, y_part])
    };
    let x = sub(cx.graph, speed_time, scale);
    let (x, t) = (cx.simplify(x), cx.simplify(t));
    Some(cx.graph.node(crate::graph::op::core::LIST, &[x, t]))
}

/// `pde_hodograph_solution(F(r), G(s))`: the solution of the hodograph
/// equation for `λ = r`, `μ = s` (the decoupled Burgers pair
/// `r_t + r r_x = 0`, `s_t + s s_x = 0`) with `x = r t + F(r) = s t + G(s)`:
/// `list(x(r, s), t(r, s))`, `t = (G(s) - F(r))/(r - s)`.
pub(super) fn hodograph_solution(
    cx: &mut Cx<'_>,
    f: NodeId,
    g: NodeId,
) -> NodeId {
    let (r, s) = (cx.graph.sym("r"), cx.graph.sym("s"));
    let numerator = sub(cx.graph, g, f);
    let denominator = sub(cx.graph, r, s);
    let t = div(cx, numerator, denominator);
    let rt = mul(cx.graph, &[r, t]);
    let x = add(cx.graph, &[rt, f]);
    let (x, t) = (cx.simplify(x), cx.simplify(t));
    cx.graph.node(crate::graph::op::core::LIST, &[x, t])
}

// ----------------------------------------------------------------------
// The exact Riemann solver of the shallow-water equations
// ----------------------------------------------------------------------
//
// `h_t + (h u)_x = 0`, `(h u)_t + (h u² + ½ g h²)_x = 0` with the step data
// `(h_l, u_l)` / `(h_r, u_r)`. The solution has two waves around a constant
// star state `(h*, u*)`. On each side the wave is a shock when `h*` exceeds
// the side's depth and a rarefaction otherwise; the star depth solves
//
//     f_l(h*) + f_r(h*) = u_l - u_r,
//     f_K(h) = (h - h_K) sqrt(g (h + h_K) / (2 h_K h))   for h > h_K,
//     f_K(h) = 2 sqrt(g) (sqrt(h) - sqrt(h_K))           for h <= h_K,
//
// a strictly increasing function of `h` with `f_K(0+) = -2 sqrt(g h_K)`.
// The equation is solved by Newton steps safeguarded by the bracket
// `[0, h_upper]`, starting from the two-rarefaction approximation
//
//     h_TRR = ((u_l - u_r) / (4 sqrt g) + (sqrt(h_l) + sqrt(h_r)) / 2)².
//
// Data with `f_l(0+) + f_r(0+) >= u_l - u_r` produce a vacuum (dry bed) and
// are refused. Shock speeds come from the Rankine–Hugoniot conditions,
// rarefaction edges from the Riemann invariants `u ± 2 sqrt(g h)`. The exact
// solution is self-similar in `x/t`.

/// The kind of one wave of a two-wave Riemann solution.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub(super) enum ShallowWaveKind {
    /// Compressive shock.
    Shock,
    /// Expansion fan.
    Rarefaction,
    /// The two states coincide: a zero-strength wave.
    None,
}

/// One wave of the shallow-water Riemann solution.
#[derive(Copy, Clone, Debug)]
pub(super) struct ShallowWave {
    /// The wave type.
    pub(super) kind: ShallowWaveKind,
    /// Speed of the leading edge (the outer one).
    pub(super) head: f64,
    /// Speed of the trailing edge (equal to `head` for a shock).
    pub(super) tail: f64,
}

/// The exact solution of the shallow-water Riemann problem.
#[derive(Copy, Clone, Debug)]
pub(super) struct ShallowWaterRiemann {
    /// Left depth.
    pub(super) h_left: f64,
    /// Left velocity.
    pub(super) u_left: f64,
    /// Right depth.
    pub(super) h_right: f64,
    /// Right velocity.
    pub(super) u_right: f64,
    /// Gravity.
    pub(super) gravity: f64,
    /// Star depth.
    pub(super) h_star: f64,
    /// Star velocity.
    pub(super) u_star: f64,
    /// Left wave (from the left state to the star state).
    pub(super) left: ShallowWave,
    /// Right wave (from the star state to the right state).
    pub(super) right: ShallowWave,
}

impl ShallowWaterRiemann {
    /// The depth and velocity at `x/t = xi` (any real `xi`).
    pub(super) fn at(
        &self,
        xi: f64,
    ) -> (f64, f64) {
        let gravity = self.gravity;
        let left_c = (gravity * self.h_left).sqrt();
        let right_c = (gravity * self.h_right).sqrt();
        // Left of the left wave.
        match self.left.kind {
            | ShallowWaveKind::Shock => {
                if xi < self.left.head {
                    return (self.h_left, self.u_left);
                }
            },
            | ShallowWaveKind::Rarefaction => {
                if xi < self.left.head {
                    return (self.h_left, self.u_left);
                }
                if xi <= self.left.tail {
                    let c = (xi - self.u_left + 2.0 * left_c).max(0.0);
                    return (c * c / gravity, xi + c);
                }
            },
            | ShallowWaveKind::None => {},
        }
        // Right of the right wave.
        match self.right.kind {
            | ShallowWaveKind::Shock => {
                if xi > self.right.head {
                    return (self.h_right, self.u_right);
                }
            },
            | ShallowWaveKind::Rarefaction => {
                if xi > self.right.head {
                    return (self.h_right, self.u_right);
                }
                if xi >= self.right.tail {
                    let c = (self.u_right + 2.0 * right_c - xi).max(0.0);
                    return (c * c / gravity, xi - c);
                }
            },
            | ShallowWaveKind::None => {},
        }
        (self.h_star, self.u_star)
    }
}

/// The wave jump function of one side (left or right): `u_K - u*` for a
/// left wave and `u* - u_K` for a right one.
fn wave_jump(
    h: f64,
    h_side: f64,
    gravity: f64,
) -> f64 {
    if h > h_side {
        (h - h_side) * (gravity * (h + h_side) / (2.0 * h_side * h)).sqrt()
    } else {
        2.0 * gravity.sqrt() * (h.sqrt() - h_side.sqrt())
    }
}

/// The derivative of [`wave_jump`] with respect to `h`.
fn wave_jump_derivative(
    h: f64,
    h_side: f64,
    gravity: f64,
) -> f64 {
    if h <= 0.0 {
        return f64::INFINITY;
    }
    if h > h_side {
        let factor = (gravity * (h + h_side) / (2.0 * h_side * h)).sqrt();
        factor * (1.0 - (h - h_side) * h_side / (2.0 * h * (h + h_side)))
    } else {
        gravity.sqrt() / h.sqrt()
    }
}

/// The two-rarefaction approximation of the star depth.
fn two_rarefaction_depth(
    h_l: f64,
    u_l: f64,
    h_r: f64,
    u_r: f64,
    gravity: f64,
) -> f64 {
    let root = 0.25 * ((u_l - u_r) / gravity.sqrt() + 2.0 * (h_l.sqrt() + h_r.sqrt()));
    root * root
}

/// The star state `(h*, u*)` of the shallow-water Riemann problem.
///
/// `None` for invalid data (non-positive depths, non-positive gravity,
/// non-finite values) and for the vacuum case, which has no `h* > 0`.
fn star_state(
    h_l: f64,
    u_l: f64,
    h_r: f64,
    u_r: f64,
    gravity: f64,
) -> Option<(f64, f64)> {
    if !(gravity.is_finite()
        && gravity > 0.0
        && h_l.is_finite()
        && h_l > 0.0
        && h_r.is_finite()
        && h_r > 0.0
        && u_l.is_finite()
        && u_r.is_finite())
    {
        return None;
    }
    let target = u_l - u_r;
    let evaluate = |h: f64| wave_jump(h, h_l, gravity) + wave_jump(h, h_r, gravity) - target;
    // f(0+) must lie below the target, otherwise the two waves separate and
    // a dry region forms between them.
    let at_zero = -2.0 * gravity.sqrt() * (h_l.sqrt() + h_r.sqrt()) - target;
    if at_zero >= 0.0 {
        return None;
    }
    let guess = two_rarefaction_depth(h_l, u_l, h_r, u_r, gravity);
    let mut upper = guess.max(h_l).max(h_r).max(1.0);
    let mut expansions = 0_u32;
    while evaluate(upper) < 0.0 {
        upper *= 2.0;
        expansions = expansions.saturating_add(1);
        if expansions > 80 || !upper.is_finite() {
            return None;
        }
    }
    let mut lower = 0.0;
    let mut x = if guess.is_finite() && guess > 0.0 && guess < upper {
        guess
    } else {
        f64::midpoint(lower, upper)
    };
    for _ in 0..200 {
        let value = evaluate(x);
        if value > 0.0 {
            upper = x;
        } else {
            lower = x;
        }
        if upper - lower <= 1e-14 * (1.0 + upper) {
            break;
        }
        let derivative =
            wave_jump_derivative(x, h_l, gravity) + wave_jump_derivative(x, h_r, gravity);
        let step = x - value / derivative;
        x = if step.is_finite() && step > lower && step < upper {
            step
        } else {
            f64::midpoint(lower, upper)
        };
    }
    let h_star = f64::midpoint(lower, upper);
    let u_from_left = u_l - wave_jump(h_star, h_l, gravity);
    let u_from_right = u_r + wave_jump(h_star, h_r, gravity);
    Some((h_star, f64::midpoint(u_from_left, u_from_right)))
}

/// The type and edge speeds of one wave.
fn classify_wave(
    h_star: f64,
    h_side: f64,
    u_side: f64,
    u_star: f64,
    gravity: f64,
    left_side: bool,
) -> ShallowWave {
    let side_speed = (gravity * h_side).sqrt();
    let tolerance = 1e-12 * (1.0 + h_side);
    if h_star > h_side + tolerance {
        let jump = (gravity * h_star * (h_star + h_side) / (2.0 * h_side)).sqrt();
        let speed = if left_side {
            u_side - jump
        } else {
            u_side + jump
        };
        ShallowWave {
            kind: ShallowWaveKind::Shock,
            head: speed,
            tail: speed,
        }
    } else if h_star < h_side - tolerance {
        let star_speed = (gravity * h_star.max(0.0)).sqrt();
        let (head, tail) = if left_side {
            (u_side - side_speed, u_star - star_speed)
        } else {
            (u_side + side_speed, u_star + star_speed)
        };
        ShallowWave {
            kind: ShallowWaveKind::Rarefaction,
            head,
            tail,
        }
    } else {
        let speed = if left_side {
            u_side - side_speed
        } else {
            u_side + side_speed
        };
        ShallowWave {
            kind: ShallowWaveKind::None,
            head: speed,
            tail: speed,
        }
    }
}

/// The exact solution of the shallow-water Riemann problem with the flat-bed
/// Saint-Venant equations, or `None` for invalid data or a vacuum.
pub(super) fn shallow_water_riemann(
    h_l: f64,
    u_l: f64,
    h_r: f64,
    u_r: f64,
    gravity: f64,
) -> Option<ShallowWaterRiemann> {
    let (h_star, u_star) = star_state(h_l, u_l, h_r, u_r, gravity)?;
    Some(ShallowWaterRiemann {
        h_left: h_l,
        u_left: u_l,
        h_right: h_r,
        u_right: u_r,
        gravity,
        h_star,
        u_star,
        left: classify_wave(h_star, h_l, u_l, u_star, gravity, true),
        right: classify_wave(h_star, h_r, u_r, u_star, gravity, false),
    })
}

/// The type of a wave as the symbol of the report.
fn wave_kind_symbol(kind: ShallowWaveKind) -> &'static str {
    match kind {
        | ShallowWaveKind::Shock => "shock",
        | ShallowWaveKind::Rarefaction => "rarefaction",
        | ShallowWaveKind::None => "none",
    }
}

/// `pde_riemann_shallow_water(h_l, u_l, h_r, u_r, g)`:
/// `list(h*, u*, list(kind_l, head_l, tail_l), list(kind_r, head_r, tail_r))`.
pub(super) fn riemann_shallow_water(
    cx: &mut Cx<'_>,
    args: &[NodeId],
) -> Option<NodeId> {
    let &[h_l, u_l, h_r, u_r, gravity] = args else {
        return None;
    };
    let number = |node: NodeId| exact_value(cx, node);
    let solution = shallow_water_riemann(
        number(h_l)?,
        number(u_l)?,
        number(h_r)?,
        number(u_r)?,
        number(gravity)?,
    )?;
    let literal = |cx: &mut Cx<'_>, value: f64| cx.graph.num(crate::graph::Number::from(value));
    let wave = |cx: &mut Cx<'_>, wave: ShallowWave| {
        let kind = cx.graph.sym(wave_kind_symbol(wave.kind));
        let head = literal(cx, wave.head);
        let tail = literal(cx, wave.tail);
        cx.graph
            .node(crate::graph::op::core::LIST, &[kind, head, tail])
    };
    let h_star = literal(cx, solution.h_star);
    let u_star = literal(cx, solution.u_star);
    let left = wave(cx, solution.left);
    let right = wave(cx, solution.right);
    Some(
        cx.graph
            .node(crate::graph::op::core::LIST, &[h_star, u_star, left, right]),
    )
}

/// The first six arguments `(xi, h_l, u_l, h_r, u_r, g)` of the `_at`
/// operators, with the solution.
fn shallow_water_at_arguments(args: &[f64]) -> Option<(ShallowWaterRiemann, f64)> {
    let (Some(&xi), Some(&h_l), Some(&u_l), Some(&h_r), Some(&u_r), Some(&gravity)) = (
        args.first(),
        args.get(1),
        args.get(2),
        args.get(3),
        args.get(4),
        args.get(5),
    ) else {
        return None;
    };
    if !xi.is_finite() {
        return None;
    }
    Some((shallow_water_riemann(h_l, u_l, h_r, u_r, gravity)?, xi))
}

/// `pde_riemann_shallow_water_at(xi, h_l, u_l, h_r, u_r, g)`: the depth
/// `h(x/t = xi)` of the exact shallow-water Riemann solution (`NaN` for
/// invalid data or a vacuum).
pub(super) fn shallow_water_at_depth(args: &[f64]) -> f64 {
    shallow_water_at_arguments(args).map_or(f64::NAN, |(solution, xi)| solution.at(xi).0)
}

/// `pde_riemann_shallow_water_velocity(xi, h_l, u_l, h_r, u_r, g)`: the
/// velocity `u(x/t = xi)` of the exact shallow-water Riemann solution (`NaN`
/// for invalid data or a vacuum).
pub(super) fn shallow_water_at_velocity(args: &[f64]) -> f64 {
    shallow_water_at_arguments(args).map_or(f64::NAN, |(solution, xi)| solution.at(xi).1)
}
