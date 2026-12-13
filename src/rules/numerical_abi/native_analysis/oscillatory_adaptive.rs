//! Reusable Fourier transforms and rank-revealing Levin systems.
use super::Arg;
use super::CompiledSnapshot;
use super::DimExpr;
use super::Dynamic;
use super::Handle;
use super::Input;
use super::Installer;
use super::NativeType;
use super::NewObject;
use super::OpError;
use super::Output;
use super::RuleError;
use super::TensorValue;
use super::Value;
use super::compiled_snapshot;
use super::complex;
use super::levin_coordinate;
use super::levin_program;
use super::object;
use super::object_binding;
use crate::kernel::CallCtx;
use crate::kernels::oscillatory::LevinReport;
use crate::kernels::oscillatory::LevinSystemOptions;
use crate::kernels::oscillatory::Oscillatory;
use crate::kernels::oscillatory::filon::FilonOptions;
use crate::kernels::oscillatory::filon::FilonPlan;
use crate::kernels::oscillatory::levin_bessel_j01;
use crate::kernels::oscillatory::levin_stationary;
use crate::rules::numerical_abi::native_object_api::Many;
use crate::rules::numerical_abi::native_object_api::MeasuredVector;
use crate::rules::numerical_abi::numeric;
use num_complex::Complex64;

struct Amplitude {
    real: CompiledSnapshot,
    imaginary: Option<CompiledSnapshot>,
}

impl Amplitude {
    fn new(
        ctx: &CallCtx<'_>,
        source: &Input,
        axis: &DimExpr,
        budget: usize,
    ) -> Result<Self, OpError> {
        let program = |v| {
            let f = compiled_snapshot(ctx, v, budget)?;
            levin_program(&f, axis)?;
            Ok::<_, OpError>(f)
        };
        let (real, imaginary) = if matches!(&source.0, Value::Record(_)) {
            let real = program(object::field(&source.0, "real")?)?;
            let imaginary = program(object::field(&source.0, "imaginary")?)?;
            object::same_dimension(&real.output_dimension, &imaginary.output_dimension)?;
            (real, Some(imaginary))
        } else {
            (program(&source.0)?, None)
        };
        Ok(Self { real, imaginary })
    }

    fn sample(
        &self,
        x: f64,
    ) -> Complex64 {
        Complex64::new(
            self.real.sample(&[x]),
            self.imaginary.as_ref().map_or(0.0, |f| f.sample(&[x])),
        )
    }

    fn finish(&self) -> Result<(), OpError> {
        self.real.finish()?;
        if let Some(im) = &self.imaginary {
            im.finish()?;
        }
        Ok(())
    }

    fn integral_unit(
        &self,
        axis: &DimExpr,
    ) -> DimExpr {
        DimExpr::Mul(vec![axis.clone(), self.real.output_dimension.clone()])
    }
}

fn control<T: Arg>(
    settings: &Input,
    key: &str,
) -> Result<T, OpError> {
    let value = object::field(&settings.0, key)?;
    object::normalized(value)?;
    T::decode(value, 0)
}

fn measured(
    settings: &Input,
    key: &str,
    dimension: &DimExpr,
) -> Result<f64, OpError> {
    let value = object::field(&settings.0, key)?;
    object::same_dimension(dimension, &object::dimension(value)?)?;
    numeric(value, 0)
}

fn levin_settings(
    settings: &Input,
    d: &DimExpr,
) -> Result<LevinSystemOptions, OpError> {
    let options = LevinSystemOptions {
        abs_tol: measured(settings, "abs_tol", d)?,
        rel_tol: control(settings, "rel_tol")?,
        modes: control(settings, "modes")?,
        rank_tolerance: control(settings, "rank_tolerance")?,
        max_panels: control(settings, "max_panels")?,
        max_matrix_entries: control(settings, "max_matrix_entries")?,
    };
    if options.max_panels > object::VALUE_LIMIT || options.max_matrix_entries > 1 << 20 {
        return Err(object::error(
            "Levin exceeds the 262144 panel or 1048576 matrix entry limit",
        ));
    }
    Ok(options)
}

fn estimate(
    r: Oscillatory,
    d: &DimExpr,
) -> Result<Vec<(&'static str, Value)>, OpError> {
    Ok(vec![
        ("value", complex(Complex64::new(r.re, r.im), d.clone())?),
        ("error", object::quantity(r.error, d.clone())?),
    ])
}

fn report(
    r: LevinReport<Oscillatory>,
    d: &DimExpr,
) -> Result<Dynamic, OpError> {
    let mut fields = estimate(r.estimate, d)?;
    fields.extend([
        ("joint_error", object::quantity(r.joint_error, d.clone())?),
        ("panels", Output::encode(r.panels)?),
        ("factorizations", Output::encode(r.factorizations)?),
        ("columns", Output::encode(r.columns)?),
        ("minimum_rank", Output::encode(r.minimum_rank)?),
        (
            "truncated_factorizations",
            Output::encode(r.truncated_factorizations)?,
        ),
    ]);
    Ok(Dynamic(object::record(fields)))
}

object_binding!(
    stationary, "num_analysis_levin_stationary_compiled", "crate::kernels::oscillatory::system::levin_stationary",
    "Integrates amplitude times exp(i angle) through stationary points. Amplitude is a compiled scalar or a record of real and imaginary programs. Angle includes frequency and is dimensionless, slope has inverse coordinate units. Config requires measured abs_tol, rel_tol, modes, rank_tolerance, max_panels and max_matrix_entries. Budget applies per program. Returns complex value, absolute errors and panel and rank diagnostics.",
    false, (lo:Input,hi:Input,amplitude:Input,angle:Input,slope:Input,config:Input,budget:usize)->Dynamic,
    |ctx,lo,hi,amplitude,angle,slope,config,budget| {
        let axis = levin_coordinate(&lo.0,&hi.0)?;
        let a = Amplitude::new(ctx,&amplitude,&axis,budget)?;
        let d = a.integral_unit(&axis);
        let angle = compiled_snapshot(ctx,&angle.0,budget)?;
        let slope = compiled_snapshot(ctx,&slope.0,budget)?;
        levin_program(&angle,&axis)?;
        levin_program(&slope,&axis)?;
        object::same_dimension(&DimExpr::Dimless,&angle.output_dimension)?;
        object::same_dimension(&axis.pow(-1),&slope.output_dimension)?;
        let result = levin_stationary(&|x| a.sample(x), &|x| [angle.sample(&[x]),slope.sample(&[x])],
            [numeric(&lo.0,0)?, numeric(&hi.0,1)?], levin_settings(&config,&d)?);
        a.finish()?;
        angle.finish()?;
        slope.finish()?;
        report(result.map_err(object::error)?,&d)
    }
);

object_binding!(
    bessel, "num_analysis_levin_bessel_j01_compiled", "crate::kernels::oscillatory::system::levin_bessel_j01",
    "Integrates a(x) J0(w x) + b(x) J1(w x) across zero with inverse-coordinate frequency. Amplitudes have matching units and each accepts a compiled scalar or a record of real and imaginary programs. Config requires measured abs_tol, rel_tol, modes, rank_tolerance, max_panels and max_matrix_entries. Budget applies per program. Returns complex value, errors and panel and rank diagnostics.",
    false, (lo:Input,hi:Input,frequency:Input,a:Input,b:Input,config:Input,budget:usize)->Dynamic,
    |ctx,lo,hi,frequency,a,b,config,budget| {
        let axis = levin_coordinate(&lo.0,&hi.0)?;
        let a = Amplitude::new(ctx,&a,&axis,budget)?;
        let b = Amplitude::new(ctx,&b,&axis,budget)?;
        let d = a.integral_unit(&axis);
        object::same_dimension(&a.real.output_dimension,&b.real.output_dimension)?;
        object::same_dimension(&axis.pow(-1),&object::dimension(&frequency.0)?)?;
        let result = levin_bessel_j01(&|x| [a.sample(x),b.sample(x)],numeric(&frequency.0,2)?,
            [numeric(&lo.0,0)?,numeric(&hi.0,1)?],levin_settings(&config,&d)?);
        a.finish()?;
        b.finish()?;
        report(result.map_err(object::error)?,&d)
    }
);

impl NativeType for FilonPlan {
    const KIND: &'static str = "rssn/native/analysis/filon-plan/v1";
    const MAX_BYTES: usize = 64 * 1024 * 1024;

    fn validate(&self) -> Result<(), OpError> {
        let r = self.report();
        if !r.estimated_error.is_finite() || !r.roundoff.is_finite() {
            return Err(object::error("nonfinite Filon plan diagnostics"));
        }
        Ok(())
    }

    fn retained_bytes(&self) -> usize {
        size_of::<Self>() + self.heap_bytes()
    }
}

fn filon_settings(
    config: &Input,
    frequency: &DimExpr,
    integral: &DimExpr,
) -> Result<FilonOptions, OpError> {
    let options = FilonOptions {
        abs_tol: measured(config, "abs_tol", integral)?,
        min_frequency: measured(config, "min_frequency", frequency)?,
        coarse_degree: control(config, "coarse_degree")?,
        max_panels: control(config, "max_panels")?,
    };
    // Two complex spectral vectors of length at most 2d+2 per panel.
    // Charge space for panel metadata and heap capacity growth as well.
    let bytes =
        1024usize.saturating_add(64usize.saturating_mul(options.coarse_degree.saturating_add(1)));
    if options.max_panels.saturating_mul(bytes) > FilonPlan::MAX_BYTES {
        return Err(object::error(
            "Filon panel and degree controls exceed the 64 MiB retained storage budget",
        ));
    }
    Ok(options)
}

object_binding!(
    new, "num_analysis_filon_plan_new", "crate::kernels::oscillatory::filon::FilonPlan::new",
    "Prepares a retained Fourier transform on oriented bounds. Supply a compiled amplitude or a record of real and imaginary programs, each with its own evaluation budget. Config requires abs_tol in integral units, min_frequency in inverse coordinate units, coarse_degree in 2..=128 and max_panels within 64 MiB. The plan retains no program handles.",
    false, (lo:Input,hi:Input,amplitude:Input,config:Input,budget:usize)->NewObject<FilonPlan>,
    |ctx,lo,hi,amplitude,config,budget| {
        let axis = levin_coordinate(&lo.0,&hi.0)?;
        let a = Amplitude::new(ctx,&amplitude,&axis,budget)?;
        let d = a.integral_unit(&axis);
        let frequency = axis.pow(-1);
        let plan = FilonPlan::new(&|x| a.sample(x),[numeric(&lo.0,0)?,numeric(&hi.0,1)?],filon_settings(&config,&frequency,&d)?);
        a.finish()?;
        Ok(NewObject::new(plan.map_err(object::error)?,vec![frequency,d]))
    }
);

object_binding!(
    piecewise, "num_analysis_filon_plan_piecewise", "crate::kernels::oscillatory::filon::FilonPlan::piecewise",
    "Prepares one compiled amplitude or real and imaginary program pair per segment in increasing coordinate order, even for reversed bounds. Breakpoints are strictly increasing and interior. Config requires measured abs_tol, inverse-coordinate min_frequency, coarse_degree and max_panels. The evaluation budget applies per segment and program.",
    false, (lo:Input,hi:Input,breakpoints:MeasuredVector<65536>,amplitudes:Many<Input>,config:Input,budget:usize)->NewObject<FilonPlan>,
    |ctx,lo,hi,breakpoints,amplitudes,config,budget| {
        let axis = levin_coordinate(&lo.0,&hi.0)?;
        object::same_dimension(&axis,&breakpoints.dimension)?;
        if amplitudes.0.len() != breakpoints.values.len()+1 {
            return Err(object::error("Filon requires one amplitude per segment"));
        }
        let first = amplitudes.0.first().ok_or_else(|| object::error("missing Filon amplitude"))?;
        let first = Amplitude::new(ctx,first,&axis,budget)?;
        let d = first.integral_unit(&axis);
        let frequency = axis.clone().pow(-1);
        let options = filon_settings(&config,&frequency,&d)?;
        if amplitudes.0.len() > options.max_panels {
            return Err(object::error("Filon initial partition exceeds panel limit"));
        }
        let mut programs = vec![first];
        for source in amplitudes.0.iter().skip(1) {
            let a = Amplitude::new(ctx,source,&axis,budget)?;
            object::same_dimension(&d,&a.integral_unit(&axis))?;
            programs.push(a);
        }
        let plan = FilonPlan::piecewise(&|i,x| programs[i].sample(x),[numeric(&lo.0,0)?,numeric(&hi.0,1)?],&breakpoints.values,options);
        for amplitude in programs { amplitude.finish()?; }
        Ok(NewObject::new(plan.map_err(object::error)?,vec![frequency,d]))
    }
);

fn units(
    plan: &Handle<FilonPlan>,
    ctx: &CallCtx<'_>,
) -> Result<[DimExpr; 2], OpError> {
    plan.dimensions(ctx)?
        .try_into()
        .map_err(|_| object::error("Filon plan lacks frequency and integral units"))
}

object_binding!(
    evaluate, "num_analysis_filon_plan_evaluate", "crate::kernels::oscillatory::filon::FilonPlan::evaluate",
    "Evaluates the retained transform at an angular frequency in the prepared band. Returns a record containing a complex value and its absolute error estimate, both in integral units.",
    false, (plan:Handle<FilonPlan>,frequency:Input)->Dynamic,
    |ctx,plan,frequency| {
        let [w,d] = units(&plan,ctx)?;
        object::same_dimension(&w,&object::dimension(&frequency.0)?)?;
        let result = plan.with(ctx,|p| p.evaluate(numeric(&frequency.0,1)?).map_err(object::error))?;
        Ok(Dynamic(object::record(estimate(result,&d)?)))
    }
);

object_binding!(
    evaluate_many, "num_analysis_filon_plan_evaluate_many", "crate::kernels::oscillatory::filon::FilonPlan::evaluate_many",
    "Evaluates a vector of angular frequencies with shared spectral data. Results are value and error records in input order, including repeated or negative frequencies. An invalid frequency fails the batch with its index.",
    false, (plan:Handle<FilonPlan>,frequencies:MeasuredVector<43690>)->Dynamic,
    |ctx,plan,frequencies| {
        let [w,d] = units(&plan,ctx)?;
        object::same_dimension(&w,&frequencies.dimension)?;
        let result = plan.with(ctx,|p| p.evaluate_many(&frequencies.values).map_err(object::error))?;
        let data = result.into_iter().map(|r| estimate(r,&d).map(object::record)).collect::<Result<Vec<_>,_>>()?;
        Ok(Dynamic(Value::Tensor(TensorValue { shape:vec![data.len()],elem:object::dynamic_type(),data })))
    }
);

object_binding!(
    diagnostics, "num_analysis_filon_plan_report", "crate::kernels::oscillatory::filon::FilonPlan::report",
    "Returns panel and evaluation counts from preparation plus the band-wide estimated_error and roundoff in integral units. Frequency queries leave these diagnostics unchanged.",
    false, (plan:Handle<FilonPlan>)->Dynamic,
    |ctx,plan| {
        let [_,d] = units(&plan,ctx)?;
        let r = plan.with(ctx,|p|Ok(p.report()))?;
        Ok(Dynamic(object::record(vec![
            ("panels",Output::encode(r.panels)?),
            ("evaluations",Output::encode(r.evaluations)?),
            ("estimated_error",object::quantity(r.estimated_error,d.clone())?),
            ("roundoff",object::quantity(r.roundoff,d)?),
        ])))
    }
);

pub(super) fn install(i: &mut Installer<'_>) -> Result<(), RuleError> {
    object::install(
        i,
        &[
            &new::BINDING,
            &piecewise::BINDING,
            &evaluate::BINDING,
            &evaluate_many::BINDING,
            &diagnostics::BINDING,
            &stationary::BINDING,
            &bessel::BINDING,
        ],
        "numerical_vector",
    )
}
