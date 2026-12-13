//! Algebraic curves use immutable, bounded descriptions. In particular no borrowed
//! Section or potentially large intermediate elimination matrix survives a call.
use super::Expr;
use super::Operator;
use super::api;
use super::limits;
use super::poly;
use super::terms;
use crate::graph::RuleError;
use crate::graph::rule::Installer;
use crate::kernel::OpError;
use crate::kernel::Value;
use crate::kernels::holonomic::Limits;
use crate::kernels::holonomic::algebraic as alg;
use crate::rules::numerical_abi::codecs::Arg;
use crate::rules::numerical_abi::codecs::Output;
use api::Dynamic;
use api::Handle;
use api::Input;
use api::Many;
use api::NativeType;
use api::NewObject;
use api::object_binding;
use num_rational::BigRational as Q;

fn checked<T>(value: Result<T, alg::Error>) -> Result<T, OpError> {
    value.map_err(api::error)
}
fn polynomials(rows: &[Vec<Q>]) -> Result<(), OpError> {
    if rows.len() > 9 {
        return Err(OpError::BudgetExceeded);
    }
    rows.iter().try_for_each(|row| poly(row))
}
#[derive(Clone)]
struct Curve {
    equation: Vec<Vec<Q>>,
    bounds: Limits,
}
impl Curve {
    fn build(&self) -> Result<alg::Curve, OpError> {
        checked(alg::Curve::new(&self.equation, &self.bounds))
    }
}
impl NativeType for Curve {
    const KIND: &'static str = "rssn/native/analysis/holonomic/curve/v1";
    const MAX_BYTES: usize = 1024 * 1024;

    fn validate(&self) -> Result<(), OpError> {
        polynomials(&self.equation)?;
        self.build().map(drop)
    }
}
struct Branch(Curve, Q);
impl NativeType for Branch {
    const KIND: &'static str = "rssn/native/analysis/holonomic/branch/v1";
    const MAX_BYTES: usize = 1024 * 1024;

    fn validate(&self) -> Result<(), OpError> {
        poly(std::slice::from_ref(&self.1))?;
        self.build().map(drop)
    }
}
impl Branch {
    fn build(&self) -> Result<alg::Branch, OpError> {
        checked(self.0.build()?.branch(&self.1))
    }
}
enum Observable {
    Root,
    Rational(Vec<Vec<Q>>, Vec<Vec<Q>>),
    Pullback(Vec<Vec<Q>>),
}
struct Section(Curve, Observable);
impl NativeType for Section {
    const KIND: &'static str = "rssn/native/analysis/holonomic/section/v1";
    const MAX_BYTES: usize = 3 * 1024 * 1024;

    fn validate(&self) -> Result<(), OpError> {
        self.apply(|_| Ok(()))
    }
}
impl Section {
    fn apply<T>(
        &self,
        f: impl FnOnce(alg::Section<'_>) -> Result<T, OpError>,
    ) -> Result<T, OpError> {
        let c = self.0.build()?;
        let section = match &self.1 {
            | Observable::Root => c.root(),
            | Observable::Rational(n, d) => {
                polynomials(n)?;
                polynomials(d)?;
                checked(c.rational(n, d))?
            },
            | Observable::Pullback(o) => checked(c.pullback(o))?,
        };
        f(section)
    }
}
#[derive(Clone)]
struct Chart(Curve, Vec<(usize, Q)>);
impl NativeType for Chart {
    const KIND: &'static str = "rssn/native/analysis/holonomic/newton-chart/v1";
    const MAX_BYTES: usize = 2 * 1024 * 1024;

    fn validate(&self) -> Result<(), OpError> {
        terms(self.1.len())?;
        self.build().map(drop)
    }
}
fn edge_at(
    chart: &alg::NewtonChart,
    index: usize,
) -> Result<alg::NewtonEdge, OpError> {
    checked(chart.edges())?
        .into_iter()
        .nth(index)
        .ok_or_else(|| api::error("Newton edge index out of range"))
}
impl Chart {
    fn build(&self) -> Result<alg::NewtonChart, OpError> {
        let mut chart = checked(self.0.build()?.newton_chart())?;
        for (index, q) in &self.1 {
            poly(std::slice::from_ref(q))?;
            let edge = edge_at(&chart, *index)?;
            checked(chart.refine(&edge, q))?;
        }
        Ok(chart)
    }
}
fn edge_data(
    e: &alg::NewtonEdge,
    root: Option<&Q>,
) -> Result<Dynamic, OpError> {
    let mut fields = vec![
        ("numerator", Output::encode(e.numerator)?),
        ("denominator", Output::encode(e.denominator)?),
        ("weight", Output::encode(e.weight)?),
        ("characteristic", Output::encode(e.characteristic.clone())?),
    ];
    if let Some(q) = root {
        fields.push(("coefficient", Output::encode(q.clone())?));
    }
    Ok(Dynamic(api::record(fields)))
}
const fn ending(zero_tail: bool) -> alg::PuiseuxEnd {
    if zero_tail {
        alg::PuiseuxEnd::ZeroTail
    } else {
        alg::PuiseuxEnd::SimpleRoot
    }
}
fn series_data(s: alg::PuiseuxSeries) -> Result<Dynamic, OpError> {
    Ok(Dynamic(api::record(vec![
        ("first", Output::encode(s.first)?),
        ("ramification", Output::encode(s.ramification)?),
        ("coefficients", Output::encode(s.coefficients)?),
    ])))
}
fn field<T: Arg>(
    record: &Value,
    name: &str,
) -> Result<T, OpError> {
    T::decode(api::field(record, name)?, 0)
}
fn claim(
    chart: &alg::NewtonChart,
    zero_tail: bool,
    record: &Value,
) -> Result<alg::PuiseuxSeries, OpError> {
    api::normalized(record)?;
    let coefficients: Vec<Q> = field(record, "coefficients")?;
    terms(coefficients.len())?;
    Ok(alg::PuiseuxSeries {
        path: chart.path().to_vec(),
        end: ending(zero_tail),
        ramification: field(record, "ramification")?,
        first: field(record, "first")?,
        coefficients,
    })
}

object_binding!(
    curve_new,
    "num_analysis_holonomic_curve_new",
    "crate::kernels::holonomic::algebraic::Curve::new",
    "Builds a reduced exact curve. Rows in ascending powers of y contain rational coefficients in ascending powers of x. Bounds are [order,degree,terms].",
    true,
    (equation:Many<Vec<Q>>,bounds:Vec<usize>)->NewObject<Curve>,
    |ctx, equation, bounds| {
        let _ = ctx;
        Ok(NewObject::normalized(Curve {
            equation: equation.0,
            bounds: limits(bounds)?,
        }))
    }
);

object_binding!(
    curve_degree,
    "num_analysis_holonomic_curve_degree",
    "crate::kernels::holonomic::algebraic::Curve::degree",
    "Counts distinct generic roots of the reduced curve.",
    true,
    (curve:Handle<Curve>)->usize,
    |ctx, curve| curve.with(ctx, |curve| Ok(curve.build()?.degree()))
);

object_binding!(
    curve_branch,
    "num_analysis_holonomic_curve_branch",
    "crate::kernels::holonomic::algebraic::Curve::branch",
    "Selects the simple exact branch with the supplied rational value at zero.",
    true,
    (curve:Handle<Curve>,origin:Q)->NewObject<Branch>,
    |ctx, curve, origin| {
        curve.with(ctx, |curve| {
            Ok(NewObject::normalized(Branch(curve.clone(), origin)))
        })
    }
);

object_binding!(
    curve_root,
    "num_analysis_holonomic_curve_root",
    "crate::kernels::holonomic::algebraic::Curve::root",
    "Selects the root coordinate section of the reduced curve.",
    true,
    (curve:Handle<Curve>)->NewObject<Section>,
    |ctx, curve| {
        curve.with(ctx, |curve| {
            Ok(NewObject::normalized(Section(
                curve.clone(),
                Observable::Root,
            )))
        })
    }
);

object_binding!(
    curve_rational,
    "num_analysis_holonomic_curve_rational",
    "crate::kernels::holonomic::algebraic::Curve::rational",
    "Selects a rational section from ascending bivariate polynomials. Rejects denominators vanishing on a component.",
    true,
    (curve:Handle<Curve>,numerator:Many<Vec<Q>>,denominator:Many<Vec<Q>>)->NewObject<Section>,
    |ctx, curve, numerator, denominator| {
        curve.with(ctx, |curve| {
            Ok(NewObject::normalized(Section(
                curve.clone(),
                Observable::Rational(numerator.0, denominator.0),
            )))
        })
    }
);

object_binding!(
    curve_pullback,
    "num_analysis_holonomic_curve_pullback",
    "crate::kernels::holonomic::algebraic::Curve::pullback",
    "Pulls back an existing exact differential operator along the algebraic curve.",
    true,
    (curve:Handle<Curve>,outer:Handle<Operator>)->NewObject<Section>,
    |ctx, curve, outer| {
        let outer = outer.with(ctx, |o| Ok(o.0.clone()))?;
        curve.with(ctx, |curve| {
            Ok(NewObject::normalized(Section(
                curve.clone(),
                Observable::Pullback(outer),
            )))
        })
    }
);

object_binding!(
    curve_newton_chart,
    "num_analysis_holonomic_curve_newton_chart",
    "crate::kernels::holonomic::algebraic::Curve::newton_chart",
    "Starts a Newton chart at zero for the reduced equation.",
    true,
    (curve:Handle<Curve>)->NewObject<Chart>,
    |ctx, curve| {
        curve.with(ctx, |curve| {
            Ok(NewObject::normalized(Chart(curve.clone(), Vec::new())))
        })
    }
);

object_binding!(
    branch_series,
    "num_analysis_holonomic_branch_series",
    "crate::kernels::holonomic::algebraic::Branch::series",
    "Returns exact Taylor coefficients of the selected branch.",
    true,
    (branch:Handle<Branch>,count:usize)->Vec<Q>,
    |ctx, branch, count| {
        terms(count)?;
        branch.with(ctx, |branch| checked(branch.build()?.series(count)))
    }
);

object_binding!(
    branch_operator,
    "num_analysis_holonomic_branch_operator",
    "crate::kernels::holonomic::algebraic::Branch::operator",
    "Returns the branch annihilator as a reusable differential operator.",
    true,
    (branch:Handle<Branch>)->NewObject<Operator>,
    |ctx, branch| {
        branch.with(ctx, |branch| {
            Ok(NewObject::normalized(Operator(
                branch.build()?.operator().clone(),
            )))
        })
    }
);

object_binding!(
    branch_equals,
    "num_analysis_holonomic_branch_equals",
    "crate::kernels::holonomic::algebraic::Branch::equals",
    "Decides equality of a branch germ and an exact holonomic expression.",
    true,
    (branch:Handle<Branch>,expression:Handle<Expr>)->bool,
    |ctx, branch, expression| {
        let expr = expression.with(ctx, |e| Ok(e.0.clone()))?;
        branch.with(ctx, |branch| checked(branch.build()?.equals(&expr)))
    }
);

object_binding!(
    newton_is_simple,
    "num_analysis_holonomic_newton_is_simple",
    "crate::kernels::holonomic::algebraic::NewtonChart::is_simple",
    "Tests simplicity of the residual germ at zero.",
    true,
    (chart:Handle<Chart>)->bool,
    |ctx, chart| chart.with(ctx, |chart| Ok(chart.build()?.is_simple()))
);

object_binding!(
    newton_has_zero_tail,
    "num_analysis_holonomic_newton_has_zero_tail",
    "crate::kernels::holonomic::algebraic::NewtonChart::has_zero_tail",
    "Tests whether the residual coordinate can vanish identically.",
    true,
    (chart:Handle<Chart>)->bool,
    |ctx, chart| chart.with(ctx, |chart| Ok(chart.build()?.has_zero_tail()))
);

object_binding!(
    newton_edges,
    "num_analysis_holonomic_newton_edges",
    "crate::kernels::holonomic::algebraic::NewtonChart::edges",
    "Returns Newton edge exponent fractions, weights and ascending characteristic polynomials.",
    true,
    (chart:Handle<Chart>)->Many<Dynamic>,
    |ctx, chart| {
        chart.with(ctx, |chart| {
            Ok(Many(
                checked(chart.build()?.edges())?
                    .iter()
                    .map(|edge| edge_data(edge, None))
                    .collect::<Result<_, _>>()?,
            ))
        })
    }
);

object_binding!(
    newton_path,
    "num_analysis_holonomic_newton_path",
    "crate::kernels::holonomic::algebraic::NewtonChart::path",
    "Returns the selected Newton edges and exact leading coefficients in path order.",
    true,
    (chart:Handle<Chart>)->Many<Dynamic>,
    |ctx, chart| {
        chart.with(ctx, |chart| {
            Ok(Many(
                chart
                    .build()?
                    .path()
                    .iter()
                    .map(|step| edge_data(&step.edge, Some(&step.coefficient)))
                    .collect::<Result<_, _>>()?,
            ))
        })
    }
);

object_binding!(
    newton_refine,
    "num_analysis_holonomic_newton_refine",
    "crate::kernels::holonomic::algebraic::NewtonChart::refine",
    "Returns a new chart using the zero-based edge position and a nonzero rational characteristic root.",
    true,
    (chart:Handle<Chart>,position:usize,coefficient:Q)->NewObject<Chart>,
    |ctx, chart, position, coefficient| {
        chart.with(ctx, |chart| {
            let mut next = chart.clone();
            next.1.push((position, coefficient));
            Ok(NewObject::normalized(next))
        })
    }
);

object_binding!(
    newton_rational_roots,
    "num_analysis_holonomic_newton_rational_roots",
    "crate::kernels::holonomic::algebraic::NewtonEdge::rational_roots",
    "Enumerates rational leading coefficients with multiplicities for a zero-based edge using native default root limits.",
    true,
    (chart:Handle<Chart>,position:usize)->Many<Dynamic>,
    |ctx, chart, position| {
        chart.with(ctx, |chart| {
            let edge = edge_at(&chart.build()?, position)?;
            Ok(Many(
                checked(edge.rational_roots(&alg::RootLimits::default()))?
                    .into_iter()
                    .map(|root| {
                        Ok(Dynamic(api::record(vec![
                            ("coefficient", Output::encode(root.coefficient)?),
                            ("multiplicity", Output::encode(root.multiplicity)?),
                        ])))
                    })
                    .collect::<Result<_, OpError>>()?,
            ))
        })
    }
);

object_binding!(
    newton_series,
    "num_analysis_holonomic_newton_series",
    "crate::kernels::holonomic::algebraic::NewtonChart::series",
    "Returns the first exponent, ramification and exact Laurent coefficients. Select zero tail or a simple residual root.",
    true,
    (chart:Handle<Chart>,count:usize,zero_tail:bool)->Dynamic,
    |ctx, chart, count, zero_tail| {
        chart.with(ctx, |chart| {
            series_data(checked(chart.build()?.series(count, ending(zero_tail)))?)
        })
    }
);

object_binding!(
    newton_verify_puiseux,
    "num_analysis_holonomic_newton_verify_puiseux",
    "crate::kernels::holonomic::algebraic::Curve::verify_puiseux",
    "Replays a Laurent report by substitution along this chart path and termination.",
    true,
    (chart:Handle<Chart>,zero_tail:bool,report:Input)->bool,
    |ctx, chart, zero_tail, report| {
        chart.with(ctx, |chart| {
            let s = claim(&chart.build()?, zero_tail, &report.0)?;
            checked(chart.0.build()?.verify_puiseux(&s))
        })
    }
);

object_binding!(
    section_annihilator,
    "num_analysis_holonomic_section_annihilator",
    "crate::kernels::holonomic::algebraic::Section<'_>::annihilator",
    "Constructs the exact differential annihilator of the chosen section.",
    true,
    (section:Handle<Section>)->NewObject<Operator>,
    |ctx, section| {
        section.with(ctx, |section| {
            section.apply(|s| Ok(NewObject::normalized(Operator(checked(s.annihilator())?))))
        })
    }
);

object_binding!(
    section_verify,
    "num_analysis_holonomic_section_verify",
    "crate::kernels::holonomic::algebraic::Section<'_>::verify",
    "Checks that an exact differential operator annihilates this section.",
    true,
    (section:Handle<Section>,operator:Handle<Operator>)->bool,
    |ctx, section, operator| {
        let op = operator.with(ctx, |o| Ok(o.0.clone()))?;
        section.with(ctx, |section| section.apply(|s| checked(s.verify(&op))))
    }
);

object_binding!(
    section_local_primitive,
    "num_analysis_holonomic_section_local_primitive",
    "crate::kernels::holonomic::algebraic::Section<'_>::local_primitive",
    "Computes a local primitive through the inclusive exponent in the uniformizing parameter with logarithmic residue.",
    true,
    (section:Handle<Section>,chart:Handle<Chart>,zero_tail:bool,through:usize)->Dynamic,
    |ctx, section, chart, zero_tail, through| {
        terms(through)?;
        let chart = chart.with(ctx, Chart::build)?;
        section.with(ctx, |section| {
            section.apply(|s| {
                let p = checked(s.local_primitive(chart.path(), ending(zero_tail), through))?;
                Ok(Dynamic(api::record(vec![
                    ("branch", series_data(p.branch)?.0),
                    ("first", Output::encode(p.first)?),
                    ("coefficients", Output::encode(p.coefficients)?),
                    ("residue", Output::encode(p.residue)?),
                ])))
            })
        })
    }
);

object_binding!(
    section_verify_local_primitive,
    "num_analysis_holonomic_section_verify_local_primitive",
    "crate::kernels::holonomic::algebraic::Section<'_>::verify_local_primitive",
    "Replays a primitive report against this section, Newton path, termination and inclusive exponent.",
    true,
    (section:Handle<Section>,chart:Handle<Chart>,zero_tail:bool,through:usize,report:Input)->bool,
    |ctx, section, chart, zero_tail, through, report| {
        terms(through)?;
        let chart = chart.with(ctx, Chart::build)?;
        api::normalized(&report.0)?;
        let p = alg::LocalPrimitive {
            branch: claim(&chart, zero_tail, api::field(&report.0, "branch")?)?,
            first: field(&report.0, "first")?,
            coefficients: field(&report.0, "coefficients")?,
            residue: field(&report.0, "residue")?,
        };
        section.with(ctx, |section| {
            section.apply(|s| {
                checked(s.verify_local_primitive(chart.path(), ending(zero_tail), through, &p))
            })
        })
    }
);
pub(super) fn install(i: &mut Installer<'_>) -> Result<(), RuleError> {
    api::install(
        i,
        &[
            &curve_new::BINDING,
            &curve_degree::BINDING,
            &curve_branch::BINDING,
            &curve_root::BINDING,
            &curve_rational::BINDING,
            &curve_pullback::BINDING,
            &curve_newton_chart::BINDING,
            &branch_series::BINDING,
            &branch_operator::BINDING,
            &branch_equals::BINDING,
            &newton_is_simple::BINDING,
            &newton_has_zero_tail::BINDING,
            &newton_edges::BINDING,
            &newton_path::BINDING,
            &newton_refine::BINDING,
            &newton_rational_roots::BINDING,
            &newton_series::BINDING,
            &newton_verify_puiseux::BINDING,
            &section_annihilator::BINDING,
            &section_verify::BINDING,
            &section_local_primitive::BINDING,
            &section_verify_local_primitive::BINDING,
        ],
        "numerical_vector",
    )
}
