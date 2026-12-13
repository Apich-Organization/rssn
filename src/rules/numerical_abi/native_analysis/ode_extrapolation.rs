//! Adaptive extrapolation and parallel-in-time integration on measured RHS tapes.
use super::Arg;
use super::Budget;
use super::Dynamic;
use super::Handle;
use super::Input;
use super::Installer;
use super::OdeFrame;
use super::OdeTape;
use super::OpError;
use super::Output;
use super::RuleError;
use super::Value;
use super::api;
use super::checked_options;
use super::object_binding;
use super::restored_times;
use crate::kernel::value::TensorValue;
use crate::kernels::ode::Trajectory;
use crate::kernels::ode::extrapolation as ex;
use crate::kernels::ode::parareal as par;
use crate::rules::numerical_abi::native_object_api::MeasuredVector;

fn control<T: Arg>(
    config: &Input,
    key: &str,
) -> Result<T, OpError> {
    let v = api::field(&config.0, key)?;
    api::normalized(v)?;
    T::decode(v, 0)
}

fn settings(
    config: &Input,
    frame: &OdeFrame,
    maxeval: usize,
    retain: bool,
) -> Result<ex::ExtrapolationOptions, OpError> {
    Ok(ex::ExtrapolationOptions {
        ode: checked_options(config, frame, retain)?,
        min_order: control(config, "min_order")?,
        max_order: control(config, "max_order")?,
        max_evaluations: maxeval,
    })
}

fn vector(data: Vec<Value>) -> Value {
    Value::Tensor(TensorValue {
        shape: vec![data.len()],
        elem: api::dynamic_type(),
        data,
    })
}

fn trajectory(
    frame: &OdeFrame,
    path: &Trajectory,
    mut fields: Vec<(&str, Value)>,
) -> Result<Dynamic, OpError> {
    fields.push(("times", restored_times(frame, &path.t)?));
    fields.push((
        "states",
        vector(
            path.y
                .iter()
                .map(|state| frame.restore(state))
                .collect::<Result<_, _>>()?,
        ),
    ));
    Ok(Dynamic(api::record(fields)))
}

object_binding!(
    solve, "num_analysis_ode_extrapolation", "crate::kernels::ode::extrapolation::solve",
    "Adaptive midpoint extrapolation on a measured RHS tape. Config contains normalized rtol, atol, physical h0, hmin, hmax, max_steps and even min_order, max_order in 4..=20. Returns measured times and states, accepted orders, error_ratios, rejected steps and RHS evaluations. maxeval includes rejected attempts.",
    false, (rhs: Handle<OdeTape>, initial: Input, start: Input, end: Input, config: Input, maxeval: usize) -> Dynamic,
    |ctx, rhs, initial, start, end, config, maxeval| {
        let model = rhs.with(ctx, |m| Ok(m.clone()))?;
        let frame = &model.frame;
        let budget = Budget::new(maxeval)?;
        let result = ex::solve(|t,y,out| model.rate(&budget,t,y,out), &frame.state(&initial)?,
            (frame.time(&start)?, frame.time(&end)?), &settings(&config,frame,maxeval,true)?);
        budget.finish()?;
        let solution = result.map_err(api::error)?;
        trajectory(frame, &solution.trajectory, vec![
            ("orders", Output::encode(solution.orders)?),
            ("error_ratios", Output::encode(solution.error_ratios)?),
            ("rejected", Output::encode(solution.rejected)?),
            ("evaluations", Output::encode(solution.nfev)?),
        ])
    }
);

object_binding!(
    solve_final, "num_analysis_ode_extrapolation_final", "crate::kernels::ode::extrapolation::solve_final",
    "Adaptive midpoint extrapolation retaining only the measured final state, accepted and rejected counts, max_error_ratio and evaluations. Config uses normalized rtol, atol, physical h0, hmin, hmax, max_steps and even min_order, max_order in 4..=20. Storage is independent of max_steps.",
    false, (rhs: Handle<OdeTape>, initial: Input, start: Input, end: Input, config: Input, maxeval: usize) -> Dynamic,
    |ctx, rhs, initial, start, end, config, maxeval| {
        let model = rhs.with(ctx, |m| Ok(m.clone()))?;
        let frame = &model.frame;
        let budget = Budget::new(maxeval)?;
        let result = ex::solve_final(|t,y,out| model.rate(&budget,t,y,out), &frame.state(&initial)?,
            (frame.time(&start)?, frame.time(&end)?), &settings(&config,frame,maxeval,false)?);
        budget.finish()?;
        let solution = result.map_err(api::error)?;
        Ok(Dynamic(api::record(vec![
            ("state", frame.restore(&solution.state)?),
            ("accepted", Output::encode(solution.accepted)?),
            ("rejected", Output::encode(solution.rejected)?),
            ("max_error_ratio", Output::encode(solution.max_error_ratio)?),
            ("evaluations", Output::encode(solution.nfev)?),
        ])))
    }
);

fn sweep(report: par::Sweep) -> Result<Value, OpError> {
    Ok(api::record(vec![
        ("locked", Output::encode(report.locked)?),
        ("fine_solves", Output::encode(report.fine_solves)?),
        ("fine_evaluations", Output::encode(report.fine_evaluations)?),
        (
            "longest_fine_solve",
            Output::encode(report.longest_fine_solve)?,
        ),
        ("exact_prefix", Output::encode(report.exact_prefix)?),
        ("max_defect", Output::encode(report.max_defect)?),
        // A zero transport allowance can legitimately give an infinite ratio.
        (
            "transport_ratio",
            Output::encode(report.transport_ratio.filter(|r| r.is_finite()))?,
        ),
        (
            "transport_unbounded",
            Output::encode(report.transport_ratio.is_some_and(f64::is_infinite))?,
        ),
    ]))
}

object_binding!(
    parallel, "num_analysis_ode_parareal", "crate::kernels::ode::parareal::solve",
    "Parallel-in-time Parareal on strictly monotone measured times. Config uses extrapolation fields rtol, atol, h0, hmin, hmax, max_steps, min_order, max_order and adds coarse_steps and max_iterations. Pass an empty transport vector for exact agreement or [gain, atol, rtol] in solver coordinates. Memory zero disables multisecant acceleration, otherwise max_gain bounds it. Returns measured times, states, sweeps and work counts. An infinite transport ratio sets transport_unbounded and omits the ratio.",
    false, (rhs: Handle<OdeTape>, initial: Input, times: MeasuredVector<48000>, config: Input, transport: Vec<f64>, memory: usize, max_gain: f64, maxeval: usize) -> Dynamic,
    |ctx, rhs, initial, times, config, transport, memory, max_gain, maxeval| {
        let model = rhs.with(ctx, |m| Ok(m.clone()))?;
        let frame = &model.frame;
        let budget = Budget::new(maxeval)?;
        let y = frame.state(&initial)?;
        api::same_dimension(&times.dimension, &frame.time_dimension)?;
        let times = times.values.iter().map(|&t| api::scale_product(t,&[],&[frame.time_scale])).collect::<Result<Vec<_>,_>>()?;
        let retained = times.len().saturating_mul(y.len());
        let max_iterations = control::<usize>(&config, "max_iterations")?;
        if retained > 48000 || retained.saturating_mul(memory) > api::VALUE_LIMIT
            || max_iterations.min(times.len()).saturating_mul(12).saturating_add(retained.saturating_mul(4)) > api::VALUE_LIMIT {
            return Err(api::error("Parareal trajectory, sweep or secant storage budget exceeded"));
        }
        let convergence = match transport.as_slice() {
            [] => par::Convergence::Exact,
            &[gain,atol,rtol] => par::Convergence::Transport { gain, atol, rtol },
            _ => return Err(api::error("transport requires zero or three controls")),
        };
        let settings = par::PararealOptions {
            fine: settings(&config,frame,maxeval,false)?,
            coarse_steps: control(&config, "coarse_steps")?,
            convergence,
            acceleration: (memory > 0).then_some(par::SecantOptions { memory, max_gain }),
            max_iterations,
            max_evaluations: maxeval,
        };
        let result = par::solve(|t,y,out| model.rate(&budget,t,y,out), &y, &times, &settings);
        budget.finish()?;
        let solution = result.map_err(api::error)?;
        trajectory(frame, &solution.trajectory, vec![
            ("sweeps", vector(solution.sweeps.into_iter().map(sweep).collect::<Result<_,_>>()?)),
            ("evaluations", Output::encode(solution.nfev)?),
            ("coarse_evaluations", Output::encode(solution.coarse_evaluations)?),
            ("fine_rejections", Output::encode(solution.fine_rejections)?),
            ("accelerated_corrections", Output::encode(solution.accelerated_corrections)?),
            ("discarded_directions", Output::encode(solution.discarded_directions)?),
        ])
    }
);

pub(super) fn install(i: &mut Installer<'_>) -> Result<(), RuleError> {
    api::install(
        i,
        &[&solve::BINDING, &solve_final::BINDING, &parallel::BINDING],
        "numerical_vector",
    )
}
