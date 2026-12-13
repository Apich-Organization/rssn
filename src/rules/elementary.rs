//! Elementary functions: exponentials, logarithms, trigonometric and
//! hyperbolic functions.
//!
//! Also the identities that never enlarge a
//! term. Structure-changing identities (angle addition, double angles) are
//! in the exploring tier.

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::One;
use num_traits::Zero;

use crate::deduction::AnalyticOperator;
use crate::graph::AnalyticPrimitive;
use crate::graph::Arity;
use crate::graph::Cx;
use crate::graph::DimRule;
use crate::graph::Facts;
use crate::graph::Graph;
use crate::graph::Kernel;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::OnReals;
use crate::graph::OpDescriptor;
use crate::graph::OpId;
use crate::graph::Outcome;
use crate::graph::RuleError;
use crate::graph::RuleSet;
use crate::graph::Tier;
use crate::graph::op::EvalFn;
use crate::graph::op::core;
use crate::graph::rule::Installer;

use super::arith::arith;

/// Symmetry of a unary function under negation of its argument.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum Parity {
    /// `f(-x) = f(x)`.
    Even,
    /// `f(-x) = -f(x)`.
    Odd,
}

/// A descriptor's name and shape do not identify its semantics. In
/// particular, `register()` reuses a compatible host registration. Only
/// operators created by the built-in installers receive this private tag.
struct BuiltinFunction;

pub(super) fn register_builtin(
    installer: &mut Installer<'_>,
    descriptor: OpDescriptor,
) -> Result<OpId, RuleError> {
    let fresh = installer.graph().ops().lookup_exact(&descriptor).is_none();
    let op = installer.op(descriptor)?;
    if fresh {
        installer.graph().ops_mut().set_attr(op, BuiltinFunction);
    }
    Ok(op)
}

pub(super) fn builtin(
    graph: &Graph,
    name: &str,
) -> Option<OpId> {
    let ops = graph.ops();
    let op = ops.lookup(name)?;
    ops.attr::<BuiltinFunction>(op)?;
    (ops.get(op).name.as_ref() == name).then_some(op)
}

/// The elementary-function rule set.
#[must_use]
pub fn elementary() -> RuleSet {
    RuleSet::new("elementary", install).needs(arith())
}

/// Lifts a unary `f64` method into an operator's scalar semantics.
macro_rules! unary {
    ($name:ident) => {{
        let eval: EvalFn = |a| a.first().map_or(f64::NAN, |x| x.$name());
        eval
    }};
}

#[allow(
    clippy::too_many_lines,
    reason = "keeps scalar semantics and derivative registrations together"
)]
fn install(i: &mut Installer<'_>) -> Result<(), RuleError> {
    // name, scalar semantics, parity, what is known of the value for real
    // arguments
    /// A unary function given by a closure on `f64`.
    macro_rules! closure {
        ($f:expr) => {{
            let eval: EvalFn = |a| a.first().map_or(f64::NAN, $f);
            eval
        }};
    }
    let functions: [(&str, EvalFn, Option<Parity>, Facts, &str); 29] = [
        (
            "exp",
            unary!(exp),
            None,
            Facts::POSITIVE,
            "`exp(x)`: natural exponential function `e^x`.",
        ),
        (
            "ln",
            unary!(ln),
            None,
            Facts::NONE,
            "`ln(x)`: natural logarithm (base `e`) of `x`.",
        ),
        (
            "sin",
            unary!(sin),
            Some(Parity::Odd),
            Facts::REAL,
            "`sin(x)`: sine of angle `x` in radians.",
        ),
        (
            "cos",
            unary!(cos),
            Some(Parity::Even),
            Facts::REAL,
            "`cos(x)`: cosine of angle `x` in radians.",
        ),
        (
            "tan",
            unary!(tan),
            Some(Parity::Odd),
            Facts::REAL,
            "`tan(x)`: tangent `sin(x) / cos(x)` of angle `x` in radians.",
        ),
        (
            "asin",
            unary!(asin),
            Some(Parity::Odd),
            Facts::NONE,
            "`asin(x)`: principal inverse sine of `x`, in `[-pi/2, pi/2]` for real `x` in `[-1, 1]`.",
        ),
        (
            "acos",
            unary!(acos),
            None,
            Facts::NONE,
            "`acos(x)`: principal inverse cosine of `x`, in `[0, pi]` for real `x` in `[-1, 1]`.",
        ),
        (
            "atan",
            unary!(atan),
            Some(Parity::Odd),
            Facts::REAL,
            "`atan(x)`: principal inverse tangent of `x`, in `(-pi/2, pi/2)` for real `x`.",
        ),
        (
            "sinh",
            unary!(sinh),
            Some(Parity::Odd),
            Facts::REAL,
            "`sinh(x)`: hyperbolic sine `(e^x - e^-x) / 2`.",
        ),
        (
            "cosh",
            unary!(cosh),
            Some(Parity::Even),
            Facts::POSITIVE,
            "`cosh(x)`: hyperbolic cosine `(e^x + e^-x) / 2`.",
        ),
        (
            "tanh",
            unary!(tanh),
            Some(Parity::Odd),
            Facts::REAL,
            "`tanh(x)`: hyperbolic tangent `sinh(x) / cosh(x)`.",
        ),
        (
            "sqrt",
            unary!(sqrt),
            None,
            Facts::NONE,
            "`sqrt(x)`: principal square root of `x`.",
        ),
        (
            "cbrt",
            unary!(cbrt),
            Some(Parity::Odd),
            Facts::REAL,
            "`cbrt(x)`: real cube root of a real number `x`.",
        ),
        (
            "abs",
            unary!(abs),
            Some(Parity::Even),
            Facts::NONNEGATIVE,
            "`abs(x)`: absolute value (or complex modulus) `|x|`.",
        ),
        (
            "cot",
            closure!(|x: &f64| 1.0 / x.tan()),
            Some(Parity::Odd),
            Facts::REAL,
            "`cot(x)`: cotangent `cos(x) / sin(x)` of angle `x` in radians.",
        ),
        (
            "sec",
            closure!(|x: &f64| 1.0 / x.cos()),
            Some(Parity::Even),
            Facts::REAL,
            "`sec(x)`: secant `1 / cos(x)` of angle `x` in radians.",
        ),
        (
            "csc",
            closure!(|x: &f64| 1.0 / x.sin()),
            Some(Parity::Odd),
            Facts::REAL,
            "`csc(x)`: cosecant `1 / sin(x)` of angle `x` in radians.",
        ),
        (
            "acot",
            closure!(|x: &f64| (1.0 / x).atan()),
            Some(Parity::Odd),
            Facts::REAL,
            "`acot(x)`: principal inverse cotangent `atan(1 / x)`.",
        ),
        (
            "asec",
            closure!(|x: &f64| (1.0 / x).acos()),
            None,
            Facts::NONE,
            "`asec(x)`: principal inverse secant `acos(1 / x)`.",
        ),
        (
            "acsc",
            closure!(|x: &f64| (1.0 / x).asin()),
            Some(Parity::Odd),
            Facts::NONE,
            "`acsc(x)`: principal inverse cosecant `asin(1 / x)`.",
        ),
        (
            "coth",
            closure!(|x: &f64| 1.0 / x.tanh()),
            Some(Parity::Odd),
            Facts::REAL,
            "`coth(x)`: hyperbolic cotangent `cosh(x) / sinh(x)`.",
        ),
        (
            "sech",
            closure!(|x: &f64| 1.0 / x.cosh()),
            Some(Parity::Even),
            Facts::POSITIVE,
            "`sech(x)`: hyperbolic secant `1 / cosh(x)`.",
        ),
        (
            "csch",
            closure!(|x: &f64| 1.0 / x.sinh()),
            Some(Parity::Odd),
            Facts::REAL,
            "`csch(x)`: hyperbolic cosecant `1 / sinh(x)`.",
        ),
        (
            "asinh",
            unary!(asinh),
            Some(Parity::Odd),
            Facts::REAL,
            "`asinh(x)`: inverse hyperbolic sine `ln(x + sqrt(x^2 + 1))`.",
        ),
        (
            "acosh",
            unary!(acosh),
            None,
            Facts::NONE,
            "`acosh(x)`: principal inverse hyperbolic cosine `ln(x + sqrt(x^2 - 1))`.",
        ),
        (
            "atanh",
            unary!(atanh),
            Some(Parity::Odd),
            Facts::NONE,
            "`atanh(x)`: inverse hyperbolic tangent `ln((1 + x) / (1 - x)) / 2`.",
        ),
        (
            "acoth",
            closure!(|x: &f64| (1.0 / x).atanh()),
            Some(Parity::Odd),
            Facts::NONE,
            "`acoth(x)`: inverse hyperbolic cotangent `atanh(1 / x)`.",
        ),
        (
            "asech",
            closure!(|x: &f64| (1.0 / x).acosh()),
            None,
            Facts::NONE,
            "`asech(x)`: principal inverse hyperbolic secant `acosh(1 / x)`.",
        ),
        (
            "acsch",
            closure!(|x: &f64| (1.0 / x).asinh()),
            Some(Parity::Odd),
            Facts::REAL,
            "`acsch(x)`: inverse hyperbolic cosecant `asinh(1 / x)`.",
        ),
    ];
    let mut with_parity = Vec::new();
    for (name, f, parity, on_reals, doc) in functions {
        // `sqrt(x)` and `x^(1/2)` are the same thing; keep the shorter
        // spelling for display.
        // Inverse circular functions cost more than `pi` times a rational, so
        // special values like `acos(0) = pi/2` are preferred.
        let cost = match name {
            | "sqrt" => 1,
            | "asin" | "acos" | "atan" => 5,
            | _ => 3,
        };
        let op = register_builtin(
            i,
            OpDescriptor::new(name, Arity::Fixed(1))
                .cost(cost)
                .eval(f)
                .doc(doc),
        )?;
        let is_builtin = i
            .graph()
            .ops()
            .get(op)
            .eval
            .is_some_and(|installed| std::ptr::fn_addr_eq(installed, f));
        if is_builtin {
            register_real_contract(i, op, name)?;
        }
        let analytic = match name {
            | "sqrt" => Some(AnalyticOperator::Sqrt),
            | "cbrt" => Some(AnalyticOperator::Cbrt),
            | "ln" => Some(AnalyticOperator::Log),
            | "exp" => Some(AnalyticOperator::Exp),
            | "sin" => Some(AnalyticOperator::Sin),
            | "cos" => Some(AnalyticOperator::Cos),
            | "atan" => Some(AnalyticOperator::Atan),
            | "abs" => Some(AnalyticOperator::Abs),
            | _ => None,
        };
        if let Some(analytic) = analytic
            && is_builtin
        {
            i.graph()
                .ops_mut()
                .set_attr(op, AnalyticPrimitive(analytic));
        }
        if let Some(parity) = parity {
            i.graph().ops_mut().set_attr(op, parity);
            with_parity.push(op);
        }
        if on_reals != Facts::NONE {
            i.graph().ops_mut().set_attr(op, OnReals(on_reals));
        }
    }
    let pi = register_builtin(
        i,
        OpDescriptor::new("pi", Arity::Fixed(0))
            .eval(|_| std::f64::consts::PI)
            .doc(
                "`pi`: Archimedes' constant, the ratio of a circle's circumference to its diameter.",
            ),
    )?;
    i.graph().ops_mut().set_attr(pi, OnReals(Facts::POSITIVE));
    // Cost 3, not 1: `exp(x)` is the preferred spelling of `E^x`.
    let euler = i.op(OpDescriptor::new("E", Arity::Fixed(0))
        .cost(3)
        .eval(|_| std::f64::consts::E)
        .doc("`E`: Euler's number `exp(1)`, the base of the natural logarithm."))?;
    i.graph()
        .ops_mut()
        .set_attr(euler, OnReals(Facts::POSITIVE));
    // `E` is a pure number: no unit is attached to a transcendental constant.
    i.dim(euler, DimRule::Dimensionless);
    let atan2 = i.op(OpDescriptor::new("atan2", Arity::Fixed(2))
        .eval(|a| {
            match a {
                | [y, x] => y.atan2(*x),
                | _ => f64::NAN,
            }
        })
        .doc("`atan2(y, x)`: two-argument arctangent of `(y, x)`, giving the angle in `(-pi, pi]` from the positive x-axis."))?;
    i.kernel(
        "elementary/atan2-rescale",
        Tier::Normalize,
        Atan2Rescale { atan2 },
    );
    // log(b, x): the logarithm of x to base b.
    let log = i.op(OpDescriptor::new("log", Arity::Fixed(2))
        .eval(|a| {
            match a {
                | [b, x] => x.ln() / b.ln(),
                | _ => f64::NAN,
            }
        })
        .doc("`log(b, x)`: logarithm of `x` to base `b`, equal to `ln(x) / ln(b)`."))?;
    i.kernel("elementary/exact-log", Tier::Normalize, ExactLog { log });
    if let (Some(sin), Some(cos), Some(sinh), Some(cosh)) = (
        i.graph().ops().lookup("sin"),
        i.graph().ops().lookup("cos"),
        i.graph().ops().lookup("sinh"),
        i.graph().ops().lookup("cosh"),
    ) {
        i.kernel(
            "elementary/pythagoras-in-sums",
            Tier::Normalize,
            PythagorasInSums { sin, cos, sinh, cosh },
        );
    }
    i.kernel(
        "elementary/parity",
        Tier::Normalize,
        ParityKernel { ops: with_parity },
    );
    if let (Some(exp), Some(ln), Some(atan), Some(tanh), Some(abs), Some(pi)) = (
        i.graph().ops().lookup("exp"),
        i.graph().ops().lookup("ln"),
        i.graph().ops().lookup("atan"),
        i.graph().ops().lookup("tanh"),
        i.graph().ops().lookup("abs"),
        i.graph().ops().lookup("pi"),
    ) {
        i.kernel(
            "elementary/infinity",
            Tier::Normalize,
            InfinityElementary {
                exp,
                ln,
                atan,
                tanh,
                abs,
                pi,
            },
        );
    }

    i.rewrites(
        Tier::Normalize,
        &[
            "elementary/sqrt: sqrt(?x) => ?x^(1/2)",
            "elementary/exp-0: exp(0) => 1",
            "elementary/ln-1: ln(1) => 0",
            "elementary/exp-ln: exp(ln(?x)) => ?x",
            "elementary/ln-exp: ln(exp(?x)) => ?x",
            "elementary/exp-mul: exp(?a) * exp(?b) => exp(?a + ?b)",
            "elementary/exp-pow: exp(?a) ^ ?n => exp(?n * ?a) if integer(?n)",
            "elementary/exp-n-ln: exp(?n * ln(?x)) => ?x ^ ?n",
            "elementary/ln-pow: ln(?a ^ ?n) => ?n * ln(?a) if positive(?a)",
            "elementary/sin-0: sin(0) => 0",
            "elementary/cos-0: cos(0) => 1",
            "elementary/tan-0: tan(0) => 0",
            "elementary/sin-pi: sin(pi) => 0",
            "elementary/cos-pi: cos(pi) => -1",
            "elementary/tan-pi: tan(pi) => 0",
            "elementary/sin-pi/2: sin(pi/2) => 1",
            "elementary/cos-pi/2: cos(pi/2) => 0",
            "elementary/asin-0: asin(0) => 0",
            "elementary/acos-1: acos(1) => 0",
            "elementary/atan-0: atan(0) => 0",
            "elementary/asin-1: asin(1) => pi/2",
            "elementary/asin-half: asin(1/2) => pi/6",
            "elementary/asin-r2: asin(2^(1/2)/2) => pi/4",
            "elementary/asin-r2b: asin(2^(-1/2)) => pi/4",
            "elementary/asin-r3: asin(3^(1/2)/2) => pi/3",
            "elementary/acos-0: acos(0) => pi/2",
            "elementary/acos-neg: acos(-1) => pi",
            "elementary/acos-half: acos(1/2) => pi/3",
            "elementary/acos-r2: acos(2^(1/2)/2) => pi/4",
            "elementary/acos-r2b: acos(2^(-1/2)) => pi/4",
            "elementary/acos-r3: acos(3^(1/2)/2) => pi/6",
            "elementary/acos-reflect: acos(?x) => pi - acos(-?x) if negative(?x), number(?x)",
            "elementary/atan-1: atan(1) => pi/4",
            "elementary/atan-neg-1: atan(-1) => -pi/4",
            "elementary/atan-r3: atan(3^(1/2)) => pi/3",
            "elementary/atan-r3i: atan(3^(-1/2)) => pi/6",
            "elementary/sin-pi/6: sin(pi/6) => 1/2",
            "elementary/cos-pi/3: cos(pi/3) => 1/2",
            "elementary/sin-pi/3: sin(pi/3) => 3^(1/2)/2",
            "elementary/cos-pi/6: cos(pi/6) => 3^(1/2)/2",
            "elementary/sin-pi/4: sin(pi/4) => 2^(-1/2)",
            "elementary/cos-pi/4: cos(pi/4) => 2^(-1/2)",
            "elementary/tan-pi/4: tan(pi/4) => 1",
            "elementary/tan-pi/3: tan(pi/3) => 3^(1/2)",
            "elementary/tan-pi/6: tan(pi/6) => 3^(-1/2)",
            "elementary/sinh-0: sinh(0) => 0",
            "elementary/cosh-0: cosh(0) => 1",
            "elementary/tanh-0: tanh(0) => 0",
            "elementary/abs-abs: abs(abs(?x)) => abs(?x)",
            "elementary/abs-nonneg: abs(?x) => ?x if nonnegative(?x)",
            "elementary/abs-neg: abs(?x) => -?x if negative(?x)",
            "elementary/sqrt-square: (?x ^ 2) ^ (1/2) => abs(?x) if real(?x)",
            "elementary/sqrt-square-nonneg: (?x ^ 2) ^ (1/2) => ?x if nonnegative(?x)",
            "elementary/sqrt-square-neg: (?x ^ 2) ^ (1/2) => -?x if negative(?x)",
            "elementary/atan-recip-pos: atan(?x) + atan(1 / ?x) => pi / 2 if positive(?x)",
            "elementary/atan-recip-neg: atan(?x) + atan(1 / ?x) => -pi / 2 if negative(?x)",
            "elementary/ln-prod: ln(?a * ?b) => ln(?a) + ln(?b) if positive(?a), positive(?b)",
            "elementary/ln-quot: ln(?a / ?b) => ln(?a) - ln(?b) if positive(?a), positive(?b)",
            "elementary/pythagoras: sin(?x)^2 + cos(?x)^2 => 1",
            "elementary/pythagoras-scaled: ?c * sin(?x)^2 + ?c * cos(?x)^2 => ?c",
            "elementary/hyperbolic-scaled: ?c * cosh(?x)^2 - ?c * sinh(?x)^2 => ?c",
            "elementary/hyperbolic: cosh(?x)^2 - sinh(?x)^2 => 1",
            "elementary/tan: sin(?x) / cos(?x) => tan(?x)",
            "elementary/tanh: sinh(?x) / cosh(?x) => tanh(?x)",
        ],
    )?;
    i.rewrites(
        Tier::Explore,
        &[
            "elementary/sin-double: 2 * sin(?x) * cos(?x) => sin(2 * ?x)",
            "elementary/cos-double: cos(?x)^2 - sin(?x)^2 => cos(2 * ?x)",
            "elementary/one-minus-sin2: 1 - sin(?x)^2 => cos(?x)^2",
            "elementary/one-minus-cos2: 1 - cos(?x)^2 => sin(?x)^2",
            "elementary/ln-mul: ln(?a) + ln(?b) => ln(?a * ?b) if positive(?a), positive(?b)",
            // The reciprocal and inverse-reciprocal functions in terms of
            // the primary ones, so that everything known about those
            // applies; extraction keeps whichever spelling is shorter.
            "elementary/cot: cot(?x) <=> cos(?x) / sin(?x)",
            "elementary/sec: sec(?x) <=> 1 / cos(?x)",
            "elementary/csc: csc(?x) <=> 1 / sin(?x)",
            "elementary/coth: coth(?x) <=> cosh(?x) / sinh(?x)",
            "elementary/sech: sech(?x) <=> 1 / cosh(?x)",
            "elementary/csch: csch(?x) <=> 1 / sinh(?x)",
            "elementary/acot: acot(?x) => atan(1 / ?x)",
            "elementary/asec: asec(?x) => acos(1 / ?x)",
            "elementary/acsc: acsc(?x) => asin(1 / ?x)",
            "elementary/acoth: acoth(?x) => atanh(1 / ?x)",
            "elementary/asech: asech(?x) => acosh(1 / ?x)",
            "elementary/acsch: acsch(?x) => asinh(1 / ?x)",
            "elementary/asinh: asinh(?x) => ln(?x + (?x^2 + 1)^(1/2)) if real(?x)",
            "elementary/log: log(?b, ?x) => ln(?x) / ln(?b)",
            "elementary/tanh-def: tanh(?x) => sinh(?x) / cosh(?x)",
            "elementary/tan-def: tan(?x) => sin(?x) / cos(?x)",
        ],
    )?;
    i.rewrites(
        Tier::Normalize,
        &[
            "elementary/sin-n-pi: sin(?n * pi) => 0 if integer(?n)",
            "elementary/cos-n-pi: cos(?n * pi) => (-1) ^ ?n if integer(?n)",
            "elementary/tan-n-pi: tan(?n * pi) => 0 if integer(?n)",
            "elementary/sin-shift-n-pi: sin(?a + pi * ?n) => (-1) ^ ?n * sin(?a) if integer(?n)",
            "elementary/cos-shift-n-pi: cos(?a + pi * ?n) => (-1) ^ ?n * cos(?a) if integer(?n)",
            "elementary/tan-shift-n-pi: tan(?a + pi * ?n) => tan(?a) if integer(?n)",
            "elementary/sin-shift-pi: sin(?a + pi) => -sin(?a)",
            "elementary/cos-shift-pi: cos(?a + pi) => -cos(?a)",
            "elementary/tan-shift-pi: tan(?a + pi) => tan(?a)",
            "elementary/sin-shift-half-pi: sin(?a + pi/2) => cos(?a)",
            "elementary/cos-shift-half-pi: cos(?a + pi/2) => -sin(?a)",
            "elementary/sin-shift-minus-half-pi: sin(?a - pi/2) => -cos(?a)",
            "elementary/cos-shift-minus-half-pi: cos(?a - pi/2) => sin(?a)",
            "elementary/sin-pi-minus: sin(pi - ?a) => sin(?a)",
            "elementary/cos-pi-minus: cos(pi - ?a) => -cos(?a)",
            "elementary/sin-half-pi-minus: sin(pi/2 - ?a) => cos(?a)",
            "elementary/cos-half-pi-minus: cos(pi/2 - ?a) => sin(?a)",
            "elementary/sin-pi-n: sin(pi * ?n) => 0 if integer(?n)",
            "elementary/cos-pi-n: cos(pi * ?n) => (-1) ^ ?n if integer(?n)",
            "elementary/cot-tan: cot(?x) * tan(?x) => 1",
            "elementary/coth-tanh: coth(?x) * tanh(?x) => 1",
            "elementary/E-pow: E ^ ?x => exp(?x)",
            "elementary/exp-1: exp(1) => E",
            "elementary/ln-E: ln(E) => 1",
            "elementary/log-same: log(?b, ?b) => 1 if positive(?b)",
            "elementary/sinh-asinh: sinh(asinh(?x)) => ?x",
            "elementary/tanh-atanh: tanh(atanh(?x)) => ?x",
            "elementary/sin-asin: sin(asin(?x)) => ?x",
            "elementary/cos-acos: cos(acos(?x)) => ?x",
            "elementary/tan-atan: tan(atan(?x)) => ?x",
            "elementary/cosh-acosh: cosh(acosh(?x)) => ?x",
            "elementary/atan2-right: atan2(?y, ?x) => atan(?y / ?x) if positive(?x)",
            "elementary/atan2-up: atan2(?y, 0) => pi / 2 if positive(?y)",
            "elementary/atan2-down: atan2(?y, 0) => -pi / 2 if negative(?y)",
            "elementary/atan2-left-up: atan2(?y, ?x) => atan(?y / ?x) + pi if negative(?x), nonnegative(?y)",
            "elementary/atan2-left-down: atan2(?y, ?x) => atan(?y / ?x) - pi if negative(?x), negative(?y)",
        ],
    )
}

fn register_real_contract(
    installer: &mut Installer<'_>,
    op: OpId,
    name: &str,
) -> Result<(), RuleError> {
    use crate::deduction::Relation as R;
    use crate::deduction::ScalarDomain;
    use crate::kernel::contract::ContractGuarantee;
    use crate::kernel::contract::ContractPredicate as P;
    use crate::kernel::contract::ContractTerm as T;
    use crate::kernel::contract::OperatorContract;
    use crate::kernel::signature::Rational;
    use crate::kernel::signature::TypeExpr;

    let argument = T::Argument(0);
    let zero = T::Rational(Rational::int(0));
    let compare = |relation, endpoint| P::Compare(argument.clone(), relation, endpoint);
    let interval = |lower, upper| {
        vec![
            compare(lower, T::Rational(Rational::int(-1))),
            compare(upper, T::Rational(Rational::int(1))),
        ]
    };
    let mut requires = match name {
        | "sqrt" => vec![compare(R::Ge, zero)],
        | "ln" => vec![compare(R::Gt, zero)],
        | "asin" | "acos" => interval(R::Ge, R::Le),
        | "atanh" => interval(R::Gt, R::Lt),
        | _ => return Ok(()),
    };
    requires.insert(0, P::Domain(ScalarDomain::Real, argument));
    let contract = OperatorContract {
        requires: requires.clone(),
        ensures: vec![ContractGuarantee {
            when: requires,
            then: P::Domain(ScalarDomain::Real, T::Result),
        }],
    };
    let overloads: Vec<_> = crate::kernel::infer::signature_view(installer.graph().ops().get(op))
        .0
        .iter()
        .enumerate()
        .filter_map(|(index, sig)| {
            match (sig.params.as_slice(), &sig.ret) {
                | ([TypeExpr::Real | TypeExpr::Float], TypeExpr::Real | TypeExpr::Float) => {
                    Some(index)
                },
                | _ => None,
            }
        })
        .collect();
    for overload in overloads {
        installer.operator_contract(op, overload, contract.clone())?;
    }
    Ok(())
}

/// `log(b, x)` for literal integers where `x` is an exact power of `b`.
/// `c X sin(u)^2 + c X cos(u)^2 = c X` and `c X cosh(u)^2 - c X sinh(u)^2
/// = c X` between any two terms of a sum, whatever else the sum holds and
/// whatever common factor `X` the two terms share. (The rewrite rules see
/// only sums whose other terms they can absorb into a pattern variable.)
struct PythagorasInSums {
    sin: OpId,
    cos: OpId,
    sinh: OpId,
    cosh: OpId,
}

/// A term of a sum as `coefficient * factors`.
fn split_term(
    graph: &crate::graph::Graph,
    term: NodeId,
) -> (crate::graph::Number, Vec<NodeId>) {
    let factors = if graph.op(term) == core::MUL {
        graph.children(term).to_vec()
    } else {
        vec![term]
    };
    let mut coefficient = crate::graph::Number::from(1);
    let mut rest = Vec::with_capacity(factors.len());
    for f in factors {
        match graph.number_of(f) {
            | Some(n) => coefficient = coefficient.mul(n),
            | None => rest.push(f),
        }
    }
    (coefficient, rest)
}

impl PythagorasInSums {
    /// `(function, argument)` of `f(u)^2`.
    fn square_of(
        &self,
        graph: &crate::graph::Graph,
        factor: NodeId,
    ) -> Option<(OpId, NodeId)> {
        let &[base, exponent] = graph.children(factor) else {
            return None;
        };
        if graph.op(factor) != core::POW
            || graph
                .number_of(exponent)
                .and_then(crate::graph::Number::to_i64)
                != Some(2)
        {
            return None;
        }
        let op = graph.op(base);
        let &[u] = graph.children(base) else {
            return None;
        };
        [self.sin, self.cos, self.sinh, self.cosh]
            .contains(&op)
            .then_some((op, u))
    }
}

impl Kernel for PythagorasInSums {
    fn ops(&self) -> Vec<OpId> {
        vec![core::ADD]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let graph = &mut *cx.graph;
        let terms = graph.children(node).to_vec();
        if terms.len() < 2 || terms.len() > 64 {
            return Outcome::Pass;
        }
        // (term index, function, argument, coefficient, other factors)
        let mut squares = Vec::new();
        for (k, &term) in terms.iter().enumerate() {
            let (coefficient, factors) = split_term(graph, term);
            for (j, &f) in factors.iter().enumerate() {
                if let Some((op, u)) = self.square_of(graph, f) {
                    let mut others: Vec<NodeId> = factors
                        .iter()
                        .enumerate()
                        .filter(|&(i, _)| i != j)
                        .map(|(_, &g)| g)
                        .collect();
                    others.sort_unstable();
                    squares.push((k, op, u, coefficient.clone(), others));
                }
            }
        }
        for a in &squares {
            for b in &squares {
                if a.0 == b.0 || !graph.same(a.2, b.2) || a.4 != b.4 {
                    continue;
                }
                let matches = (a.1 == self.sin && b.1 == self.cos && a.3 == b.3)
                    || (a.1 == self.cosh && b.1 == self.sinh && a.3 == b.3.neg());
                if !matches {
                    continue;
                }
                let coefficient = graph.num(a.3.clone());
                let mut factors = vec![coefficient];
                factors.extend(&a.4);
                let replacement = if factors.len() == 1 {
                    factors[0]
                } else {
                    graph.node(core::MUL, &factors)
                };
                let mut rest: Vec<NodeId> = terms
                    .iter()
                    .enumerate()
                    .filter(|&(i, _)| i != a.0 && i != b.0)
                    .map(|(_, &t)| t)
                    .collect();
                rest.push(replacement);
                let sum = if rest.len() == 1 {
                    rest[0]
                } else {
                    graph.node(core::ADD, &rest)
                };
                return Outcome::Equal(sum);
            }
        }
        Outcome::Pass
    }

    fn revisit(&self) -> bool {
        true
    }
}

/// Evaluates elementary functions at `oo` and `-oo`.
struct InfinityElementary {
    exp: OpId,
    ln: OpId,
    atan: OpId,
    tanh: OpId,
    abs: OpId,
    pi: OpId,
}

impl InfinityElementary {
    fn signed_oo(
        graph: &Graph,
        oo: OpId,
        node: NodeId,
    ) -> Option<bool> {
        if graph.op(node) == oo {
            return Some(true);
        }
        if graph.op(node) == core::MUL
            && let [a, b] = graph.children(node)
        {
            let is_neg_one = |n| graph.number_of(n).is_some_and(|v| *v == Number::from(-1));
            if (is_neg_one(*a) && graph.op(*b) == oo) || (is_neg_one(*b) && graph.op(*a) == oo) {
                return Some(false);
            }
        }
        None
    }
}

impl Kernel for InfinityElementary {
    fn ops(&self) -> Vec<OpId> {
        vec![self.exp, self.ln, self.atan, self.tanh, self.abs]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let Some(oo) = cx.graph.ops().lookup("oo") else {
            return Outcome::Pass;
        };
        let &[arg] = cx.graph.children(node) else {
            return Outcome::Pass;
        };
        let Some(positive) = Self::signed_oo(cx.graph, oo, arg) else {
            return Outcome::Pass;
        };
        let op = cx.graph.op(node);
        let graph = &mut *cx.graph;
        let oo_node = graph.node(oo, &[]);
        if op == self.exp {
            return Outcome::Equal(if positive {
                oo_node
            } else {
                graph.int(0)
            });
        }
        if op == self.ln && positive {
            return Outcome::Equal(oo_node);
        }
        if op == self.abs {
            return Outcome::Equal(oo_node);
        }
        if op == self.tanh {
            return Outcome::Equal(graph.int(if positive { 1 } else { -1 }));
        }
        if op == self.atan {
            let pi_node = graph.node(self.pi, &[]);
            let half = graph.num(
                crate::graph::Number::fraction(if positive { 1 } else { -1 }, 2)
                    .unwrap_or_else(|| 0.into()),
            );
            return Outcome::Equal(graph.node(core::MUL, &[half, pi_node]));
        }
        Outcome::Pass
    }
}

/// Finds coprime positive integers `(m, n)` with `a^m = b^n` for `a, b > 1`.
fn integer_power_ratio(
    a: &BigInt,
    b: &BigInt,
) -> Option<(BigInt, BigInt)> {
    if a == b {
        return Some((BigInt::one(), BigInt::one()));
    }
    if a < b {
        if !(b % a).is_zero() {
            return None;
        }
        let (m, n) = integer_power_ratio(a, &(b / a))?;
        Some((m + &n, n))
    } else {
        if !(a % b).is_zero() {
            return None;
        }
        let (m, n) = integer_power_ratio(&(a / b), b)?;
        Some((m.clone(), m + n))
    }
}

/// Returns the exact rational `k` such that `base^k = arg`, if one exists.
fn exact_rational_log(
    base: &BigRational,
    arg: &BigRational,
) -> Option<BigRational> {
    if base <= &BigRational::zero() || base.is_one() || arg <= &BigRational::zero() {
        return None;
    }
    if arg.is_one() {
        return Some(BigRational::zero());
    }
    let mut sign = 1_i8;
    let b = if base < &BigRational::one() {
        sign = -sign;
        base.recip()
    } else {
        base.clone()
    };
    let x = if arg < &BigRational::one() {
        sign = -sign;
        arg.recip()
    } else {
        arg.clone()
    };
    let (pb, qb) = (b.numer(), b.denom());
    let (px, qx) = (x.numer(), x.denom());
    let ratio = if qb.is_one() && qx.is_one() {
        let (m, n) = integer_power_ratio(pb, px)?;
        BigRational::new(m, n)
    } else if !qb.is_one() && !qx.is_one() {
        let (m1, n1) = integer_power_ratio(pb, px)?;
        let (m2, n2) = integer_power_ratio(qb, qx)?;
        if m1 != m2 || n1 != n2 {
            return None;
        }
        BigRational::new(m1, n1)
    } else {
        return None;
    };
    Some(if sign < 0 { -ratio } else { ratio })
}

struct ExactLog {
    log: OpId,
}

impl Kernel for ExactLog {
    fn ops(&self) -> Vec<OpId> {
        vec![self.log]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let graph = &mut *cx.graph;
        let &[base, argument] = graph.children(node) else {
            return Outcome::Pass;
        };
        let Some(b_rat) = graph.number_of(base).and_then(Number::to_rational) else {
            return Outcome::Pass;
        };
        if b_rat <= BigRational::zero() || b_rat.is_one() {
            return Outcome::Pass;
        }
        if let Some(x_rat) = graph.number_of(argument).and_then(Number::to_rational) {
            return match exact_rational_log(&b_rat, &x_rat) {
                | Some(k) => Outcome::Equal(graph.num(Number::rat(k))),
                | None => Outcome::Pass,
            };
        }
        if graph.op(argument) == core::POW
            && let &[arg_base, arg_exp] = graph.children(argument)
            && let Some(a_rat) = graph.number_of(arg_base).and_then(Number::to_rational)
            && let Some(r) = exact_rational_log(&b_rat, &a_rat)
            && let Some(e_rat) = graph.number_of(arg_exp).and_then(Number::to_rational)
        {
            return Outcome::Equal(graph.num(Number::rat(r * e_rat)));
        }
        Outcome::Pass
    }
}

/// Moves a minus sign out of odd functions and drops it inside even ones.
/// `atan2(y, x) = atan2(y / m, x / m)` for exact `y`, `x` and `m > 0`.
///
/// Exact arguments far outside the binary64 range would overflow or
/// underflow to `inf`/`0` when the term is evaluated numerically, which
/// loses the angle. Dividing both by the larger magnitude is an exact
/// identity and brings the pair into `[-1, 1]`, so numeric evaluation stays
/// accurate.
struct Atan2Rescale {
    atan2: OpId,
}

impl Kernel for Atan2Rescale {
    fn ops(&self) -> Vec<OpId> {
        vec![self.atan2]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let graph = &mut *cx.graph;
        let &[y, x] = graph.children(node) else {
            return Outcome::Pass;
        };
        let (Some(y_exact), Some(x_exact)) = (
            graph.as_number(y).and_then(Number::to_rational),
            graph.as_number(x).and_then(Number::to_rational),
        ) else {
            return Outcome::Pass;
        };
        let magnitude = if y_exact.numer().magnitude() * x_exact.denom().magnitude()
            >= x_exact.numer().magnitude() * y_exact.denom().magnitude()
        {
            y_exact.clone()
        } else {
            x_exact.clone()
        };
        let magnitude = BigRational::new(
            BigInt::from(magnitude.numer().magnitude().clone()),
            BigInt::from(magnitude.denom().magnitude().clone()),
        );
        if magnitude.is_zero() {
            return Outcome::Pass;
        }
        let exponent = i64::try_from(magnitude.numer().bits()).unwrap_or(i64::MAX)
            - i64::try_from(magnitude.denom().bits()).unwrap_or(i64::MAX);
        if exponent.abs() <= 1_000 {
            return Outcome::Pass;
        }
        let scaled_y = graph.num(Number::rat(y_exact / &magnitude));
        let scaled_x = graph.num(Number::rat(x_exact / &magnitude));
        Outcome::Equal(graph.node(self.atan2, &[scaled_y, scaled_x]))
    }
}
struct ParityKernel {
    ops: Vec<OpId>,
}

impl Kernel for ParityKernel {
    fn ops(&self) -> Vec<OpId> {
        self.ops.clone()
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let graph = &mut *cx.graph;
        let op = graph.op(node);
        let (Some(&parity), Some(&arg)) =
            (graph.ops().attr::<Parity>(op), graph.children(node).first())
        else {
            return Outcome::Pass;
        };
        // The argument is negative if it is a negative number or a product
        // with a negative literal coefficient.
        let positive_arg =
            if let Some(n) = graph.as_number(arg).filter(|n| n.is_negative()).cloned() {
                graph.num(n.neg())
            } else if graph.op(arg) == core::MUL {
                let factors = graph.children(arg).to_vec();
                let Some(index) = factors.iter().position(|&f| {
                    graph
                        .as_number(f)
                        .is_some_and(super::super::graph::number::Number::is_negative)
                }) else {
                    return Outcome::Pass;
                };
                let mut flipped = factors.clone();
                let negated = graph
                    .as_number(factors[index])
                    .map_or_else(|| 0.into(), super::super::graph::number::Number::neg);
                if negated.is_one() && flipped.len() > 1 {
                    flipped.remove(index);
                } else {
                    flipped[index] = graph.num(negated);
                }
                if flipped.len() == 1 {
                    flipped[0]
                } else {
                    graph.node(core::MUL, &flipped)
                }
            } else {
                return Outcome::Pass;
            };
        let inner = graph.node(op, &[positive_arg]);
        match parity {
            | Parity::Even => Outcome::Equal(inner),
            | Parity::Odd => {
                let minus_one = graph.int(-1);
                Outcome::Equal(graph.node(core::MUL, &[minus_one, inner]))
            },
        }
    }

    fn revisit(&self) -> bool {
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::Budget;
    use crate::graph::ClosedForm;
    use crate::graph::Engine;
    use crate::graph::Env;
    use crate::graph::Evaluated;
    use crate::graph::Extractor;
    use crate::graph::Graph;
    use crate::graph::Saturate;

    fn simplify(src: &str) -> String {
        let mut g = Graph::new();
        let engine = Engine::install(&mut g, &[elementary()]).unwrap_or_else(|e| panic!("{e}"));
        let root = g.parse(src).unwrap_or_else(|e| panic!("{e}"));
        engine.run(
            &mut g,
            &[root],
            &Env::symbolic(),
            &Saturate,
            &Budget::default(),
        );
        assert!(g.conflicts().is_empty(), "{:?}", g.conflicts());
        let ex = Extractor::new(&g, &[root], &ClosedForm);
        ex.build(&mut g, root)
            .map_or_else(|| "<none>".to_owned(), |n| g.display(n))
    }

    fn evaluate(src: &str) -> f64 {
        let mut g = Graph::new();
        let engine = Engine::install(&mut g, &[elementary()]).unwrap_or_else(|e| panic!("{e}"));
        let root = g.parse(src).unwrap_or_else(|e| panic!("{e}"));
        engine.run(
            &mut g,
            &[root],
            &Env::numeric(1e-12),
            &Evaluated,
            &Budget::default(),
        );
        g.approx(g.find(root)).map_or(f64::NAN, |b| b.mid)
    }

    #[test]
    fn exact_special_values() {
        assert_eq!(simplify("sin(0) + cos(0)"), "1");
        assert_eq!(simplify("sin(pi) + cos(pi)"), "-1");
        assert_eq!(simplify("sin(pi/2)"), "1");
        assert_eq!(simplify("exp(0) * ln(1)"), "0");
        assert_eq!(
            simplify("sin(1)"),
            "sin(1)",
            "exact arguments stay symbolic"
        );
    }

    #[test]
    fn inverse_pairs_cancel() {
        assert_eq!(simplify("exp(ln(x))"), "x");
        assert_eq!(simplify("ln(exp(x + 1))"), "x + 1");
        assert_eq!(simplify("sqrt(x)^2"), "x");
        assert_eq!(simplify("sqrt(4)"), "2");
        assert_eq!(simplify("sqrt(2)"), "sqrt(2)");
    }

    #[test]
    fn pythagorean_identities() {
        assert_eq!(simplify("sin(x)^2 + cos(x)^2"), "1");
        assert_eq!(simplify("cos(a + b)^2 + 3 + sin(b + a)^2"), "4");
        assert_eq!(simplify("cosh(t)^2 - sinh(t)^2"), "1");
        assert_eq!(simplify("1 - sin(x)^2"), "cos(x)^2");
    }

    #[test]
    fn parity() {
        assert_eq!(simplify("sin(-x)"), "-sin(x)");
        assert_eq!(simplify("cos(-x)"), "cos(x)");
        assert_eq!(simplify("sin(-2*x) + sin(2*x)"), "0");
        assert_eq!(simplify("cos(-3*x*y) - cos(3*y*x)"), "0");
        assert_eq!(simplify("abs(-x)"), "abs(x)");
        assert_eq!(simplify("tan(-1) + tan(1)"), "0");
    }

    #[test]
    fn exponentials_combine() {
        assert_eq!(simplify("exp(x) * exp(y)"), "exp(x + y)");
        assert_eq!(simplify("exp(x) * exp(-x)"), "1");
        assert_eq!(simplify("exp(x)^2"), "exp(2*x)");
        assert_eq!(simplify("ln(2^x)"), "x*ln(2)");
        assert_eq!(
            simplify("ln(y^x)"),
            "ln(y^x)",
            "y is not known to be positive"
        );
    }

    #[test]
    fn assumptions_unlock_conditional_identities() {
        let run = |src: &str, assume: &[(&str, Facts)]| {
            let mut g = Graph::new();
            let engine = Engine::install(&mut g, &[elementary()]).unwrap_or_else(|e| panic!("{e}"));
            for (name, facts) in assume {
                let symbol = g.interner_mut().symbol(name);
                g.assume(symbol, *facts);
            }
            let root = g.parse(src).unwrap_or_else(|e| panic!("{e}"));
            engine.run(
                &mut g,
                &[root],
                &Env::symbolic(),
                &Saturate,
                &Budget::default(),
            );
            assert_eq!(g.conflicts(), []);
            let ex = Extractor::new(&g, &[root], &ClosedForm);
            ex.build(&mut g, root)
                .map_or_else(|| "<none>".to_owned(), |n| g.display(n))
        };
        assert_eq!(run("sqrt(x^2)", &[]), "sqrt(x^2)");
        assert_eq!(run("sqrt(x^2)", &[("x", Facts::REAL)]), "abs(x)");
        assert_eq!(run("sqrt(x^2)", &[("x", Facts::POSITIVE)]), "x");
        assert_eq!(run("sqrt(x^2)", &[("x", Facts::NEGATIVE)]), "-x");
        assert_eq!(run("abs(exp(t))", &[("t", Facts::REAL)]), "exp(t)");
        assert_eq!(run("abs(exp(t))", &[]), "abs(exp(t))");
        assert_eq!(run("ln(a^3)", &[("a", Facts::POSITIVE)]), "3*ln(a)");
        assert_eq!(run("abs(t^2 + 1)", &[("t", Facts::REAL)]), "t^2 + 1");
        assert_eq!(run("abs(pi)", &[]), "pi");
    }

    #[test]
    fn reciprocal_and_inverse_families() {
        assert_eq!(simplify("sec(x) * cos(x)"), "1");
        assert_eq!(simplify("csc(x) * sin(x)"), "1");
        assert_eq!(simplify("cot(x) * tan(x)"), "1");
        assert_eq!(simplify("sech(x) * cosh(x)"), "1");
        assert_eq!(simplify("sin(asin(x)) + tan(atan(y))"), "x + y");
        assert_eq!(simplify("ln(E)"), "1");
        assert_eq!(simplify("E^x"), "exp(x)");
        assert_eq!(simplify("log(2, 8)"), "3");
        assert_eq!(simplify("log(10, 1000) + log(3, 1)"), "3");
        assert_eq!(simplify("log(2, 10)"), "log(2, 10)");
        assert!((evaluate("log(2, 8)") - 3.0).abs() < 1e-14);
        assert!((evaluate("atan2(1, 1)") - std::f64::consts::FRAC_PI_4).abs() < 1e-15);
        for (src, want) in [
            ("cot(1)", 1.0 / 1.0_f64.tan()),
            ("sec(1)", 1.0 / 1.0_f64.cos()),
            ("csc(1)", 1.0 / 1.0_f64.sin()),
            ("acot(2)", 0.5_f64.atan()),
            ("asec(2)", 0.5_f64.acos()),
            ("acsc(2)", 0.5_f64.asin()),
            ("coth(1)", 1.0 / 1.0_f64.tanh()),
            ("sech(1)", 1.0 / 1.0_f64.cosh()),
            ("csch(1)", 1.0 / 1.0_f64.sinh()),
            ("asinh(1)", 1.0_f64.asinh()),
            ("acosh(2)", 2.0_f64.acosh()),
            ("atanh(1/2)", 0.5_f64.atanh()),
            ("acoth(2)", 0.5_f64.atanh()),
            ("asech(1/2)", 2.0_f64.acosh()),
            ("acsch(2)", 0.5_f64.asinh()),
            ("E", std::f64::consts::E),
        ] {
            assert!((evaluate(src) - want).abs() < 1e-14, "{src}");
        }
    }

    #[test]
    fn quotients_become_tangents() {
        assert_eq!(simplify("sin(x) / cos(x)"), "tan(x)");
        assert_eq!(simplify("2 * sin(x) * cos(x)"), "sin(2*x)");
    }

    #[test]
    fn numeric_phase() {
        assert!((evaluate("sin(pi/6)") - 0.5).abs() < 1e-15);
        assert!((evaluate("exp(1)") - std::f64::consts::E).abs() < 1e-15);
        assert!((evaluate("sqrt(2)^2") - 2.0).abs() < 1e-15);
        assert_eq!(simplify("sin(0.5)"), format!("{}", 0.5_f64.sin()));
    }

    #[test]
    fn abs_of_negative_zero_is_positive_zero() {
        let mut g = Graph::new();
        let engine = Engine::install(&mut g, &[elementary()]).unwrap_or_else(|e| panic!("{e}"));
        let abs_op = g.ops().lookup("abs").unwrap_or(OpId::NONE);
        let neg_zero = g.float(-0.0);
        let root = g.node(abs_op, &[neg_zero]);
        engine.run(
            &mut g,
            &[root],
            &Env::symbolic(),
            &Saturate,
            &Budget::default(),
        );
        let best = Extractor::new(&g, &[root], &ClosedForm)
            .build(&mut g, root)
            .unwrap_or(root);
        let val = g
            .as_number(best)
            .map_or(f64::NAN, crate::graph::Number::to_f64);
        assert!(val == 0.0 && val.is_sign_positive(), "got {val:?}");
    }

    #[test]
    fn exact_log_handles_rationals_reciprocals_and_powers() {
        // #442: log(b, x) must reduce whenever x = b^k for rational k.
        assert_eq!(simplify("log(2, 8)"), "3");
        assert_eq!(simplify("log(8, 2)"), "1/3");
        assert_eq!(simplify("log(4, 2)"), "1/2");
        assert_eq!(simplify("log(2, 1/8)"), "-3");
        assert_eq!(simplify("log(2, 1/2)"), "-1");
        assert_eq!(simplify("log(4, 8)"), "3/2");
        assert_eq!(simplify("log(3, 1/81)"), "-4");
        assert_eq!(simplify("log(2, 2^(1/2))"), "1/2");
        assert_eq!(simplify("log(4, 8^(1/2))"), "3/4");
        assert_eq!(simplify("log(4/9, 8/27)"), "3/2");
        assert_eq!(simplify("log(1/2, 8)"), "-3");
        assert_eq!(simplify("log(2, 1)"), "0");
        // Irrational logs stay unevaluated.
        assert_eq!(simplify("log(2, 6)"), "log(2, 6)");
    }
}
