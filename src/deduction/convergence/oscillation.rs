//! Quantitative one-dimensional Dirichlet and Abel comparisons. A real
//! rational power product has a provable eventual logarithmic derivative.

use num_traits::One;
use num_traits::Signed;
use num_traits::ToPrimitive;
use num_traits::Zero;

use super::AnalyticExpr;
use super::Arc;
use super::ConvergenceClaim;
use super::ConvergenceMeasure;
use super::Op;
use super::Part;
use super::Rational;
use super::estimate::affine;
use super::estimate::estimate;
use super::polynomial::Quotient;
use super::tails::power_upper;

#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct OscillatoryTail {
    power: Rational,
    remainder_coefficient: Rational,
    pub(super) not_absolute: bool,
}

impl OscillatoryTail {
    pub(super) fn remainder(
        &self,
        radius: &Rational,
    ) -> Option<Rational> {
        Some(&self.remainder_coefficient * power_upper(radius, &self.power)?)
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) enum OscillatoryComparison {
    Convergent(OscillatoryTail),
    Divergent,
}

/// The argument's slope bounds a primitive of sine or cosine. For counting
/// measure the geometric factor `(-1)^k` supplies the bounded partial sums.
pub(super) fn compare(
    claim: &ConvergenceClaim,
    part: &Part,
    ratio: &Rational,
) -> Option<OscillatoryComparison> {
    let Part::Tail { negative, start } = part else {
        return None;
    };
    let (amplitude, bounded_primitive) = match claim.measures.as_slice() {
        | [ConvergenceMeasure::Lebesgue] => {
            let (argument, amplitude) = extract_oscillator(&claim.expression)?;
            estimate(&argument, std::slice::from_ref(part))?;
            let slope = if let Some((_, slopes)) = affine(&argument, 1) {
                slopes.into_iter().next()?
            } else {
                Quotient::parse(&argument, 0, *negative)?.affine(start)?.0
            };
            let abs_slope = slope.abs();
            if abs_slope.is_zero() {
                return None;
            }
            (amplitude, q(2) / abs_slope)
        },
        | [ConvergenceMeasure::Counting] if ratio == &(-Rational::one()) => {
            (Arc::clone(&claim.expression), Rational::one())
        },
        | _ => return None,
    };
    let (power, coefficient, multiplier, bounded_away_from_zero) =
        amplitude_model(amplitude, part, *negative, start)?;
    if !power.is_negative() {
        // On each fixed-length subarc where the affine sine or cosine
        // exceeds 1/2 with fixed sign, the power lower bound keeps the
        // successive partial integrals away from zero. This violates
        // the Cauchy test. An alternating sum fails the term test.
        return bounded_away_from_zero.then_some(OscillatoryComparison::Divergent);
    }
    Some(OscillatoryComparison::Convergent(OscillatoryTail {
        not_absolute: power >= -Rational::one() && bounded_away_from_zero,
        power,
        remainder_coefficient: coefficient * bounded_primitive * multiplier,
    }))
}

fn q(value: i32) -> Rational {
    Rational::from_integer(value.into())
}

fn primitive(
    op: Op,
    args: Vec<Arc<AnalyticExpr>>,
) -> Arc<AnalyticExpr> {
    Arc::new(AnalyticExpr::Primitive(op, args))
}

/// Extract one multiplicative factor without changing the domain of the
/// rest. In particular no extraction takes place from below a denominator.
fn extract<T>(
    expression: &Arc<AnalyticExpr>,
    select: &impl Fn(&AnalyticExpr) -> Option<T>,
) -> Option<(T, Arc<AnalyticExpr>)> {
    if let Some(factor) = select(expression) {
        return Some((factor, Arc::new(AnalyticExpr::Rational(Rational::one()))));
    }
    let AnalyticExpr::Primitive(op, arguments) = expression.as_ref() else {
        return None;
    };
    match (op, arguments.as_slice()) {
        | (Op::Multiply, _) => {
            let (index, (factor, rest)) = arguments
                .iter()
                .enumerate()
                .find_map(|(i, argument)| Some((i, extract(argument, select)?)))?;
            let mut other = arguments.clone();
            *other.get_mut(index)? = rest;
            Some((factor, primitive(*op, other)))
        },
        | (Op::Divide, [numerator, denominator]) => {
            let (factor, rest) = extract(numerator, select)?;
            Some((factor, primitive(*op, vec![rest, Arc::clone(denominator)])))
        },
        | (Op::Negate, [argument]) => {
            let (factor, rest) = extract(argument, select)?;
            Some((factor, primitive(*op, vec![rest])))
        },
        | _ => None,
    }
}

fn extract_oscillator(
    expression: &Arc<AnalyticExpr>
) -> Option<(Arc<AnalyticExpr>, Arc<AnalyticExpr>)> {
    extract(expression, &|term| {
        match term {
            | AnalyticExpr::Primitive(Op::Sin | Op::Cos, args) if args.len() == 1 => {
                args.first().cloned()
            },
            | _ => None,
        }
    })
}

fn check_abel_multiplier(
    expression: &AnalyticExpr,
    reflected: bool,
    start: &Rational,
) -> Option<(Rational, bool)> {
    let AnalyticExpr::Primitive(op @ (Op::Atan | Op::Exp | Op::Log), arguments) = expression else {
        return None;
    };
    let [argument] = arguments.as_slice() else {
        return None;
    };
    let rational = Quotient::parse(argument, 0, reflected)?;
    // These scalar functions are increasing on their real domains, so a
    // certified monotone rational argument certifies the multiplier.
    rational.derivative_sign_on_tail(start)?;
    let magnitude = rational.tail(start)?;
    match op {
        | Op::Atan => Some((q(2), magnitude.sign != 0 && magnitude.power >= 0)),
        | Op::Exp if magnitude.sign <= 0 => Some((Rational::one(), magnitude.power <= 0)),
        | Op::Exp if magnitude.power <= 0 => {
            let exponent = magnitude.upper.ceil().to_integer().to_i32()?;
            (exponent <= 256).then(|| (q(3).pow(exponent), true))
        },
        | Op::Log if magnitude.sign > 0 && magnitude.power == 0 => {
            let nonzero = magnitude.lower > Rational::one() || magnitude.upper < Rational::one();
            // Every positive u has |ln(u)| <= u + 1/u.
            Some((&magnitude.upper + magnitude.lower.recip(), nonzero))
        },
        | _ => None,
    }
}

fn amplitude_model(
    mut amplitude: Arc<AnalyticExpr>,
    part: &Part,
    reflected: bool,
    start: &Rational,
) -> Option<(Rational, Rational, Rational, bool)> {
    let mut multiplier = Rational::one();
    let mut bounded_away_from_zero = true;
    for count in 0..=8 {
        if let Some((power, coefficient)) = power_model(&amplitude, part) {
            return Some((power, coefficient, multiplier, bounded_away_from_zero));
        }
        if count == 8 {
            return None;
        }
        let ((upper, nonzero), rest) = extract(&amplitude, &|term| {
            check_abel_multiplier(term, reflected, start)
        })?;
        // A bounded monotone multiplier has variation at most twice its
        // magnitude bound. Abel's inequality combines both contributions.
        multiplier *= q(3) * upper;
        bounded_away_from_zero &= nonzero;
        amplitude = rest;
    }
    None
}

fn power_model(
    amplitude: &AnalyticExpr,
    part: &Part,
) -> Option<(Rational, Rational)> {
    let Part::Tail { negative, start } = part else {
        return None;
    };
    // This traversal checks every operation on the concrete real syntax,
    // including square-root signs and original denominator guards.
    estimate(amplitude, std::slice::from_ref(part))?;
    let mut factors = Vec::new();
    factor(amplitude, *negative, Rational::one(), &mut factors)?;
    let mut power = Rational::zero();
    let mut coefficient = Rational::one();
    for (rational, exponent) in &factors {
        let leading = rational.tail(start)?;
        if leading.sign == 0 {
            return None;
        }
        power += exponent * q(leading.power);
        let leading_coefficient = if exponent.is_negative() {
            leading.lower.recip()
        } else {
            leading.upper
        };
        // If c>=1 and e=n/d>=0, c^e <= c^n. Else 1 is sufficient.
        let numerator = exponent.numer().abs().to_i32()?;
        if numerator > 128 {
            return None;
        }
        coefficient *= leading_coefficient.max(Rational::one()).pow(numerator);
    }
    if power.is_negative() {
        let mut slope = None::<Quotient>;
        for (rational, exponent) in factors {
            let derivative = rational.logarithmic_derivative()?.scaled(&exponent);
            slope = Some(match slope {
                | Some(current) => current.plus(derivative)?,
                | None => derivative,
            });
        }
        if slope?.tail(start)?.sign >= 0 {
            return None;
        }
    }
    // A lower envelope of the same power follows from the same rational
    // leading comparisons. On successive fixed-size intervals where sine
    // or cosine is >=1/2 in magnitude (or at each alternating term), it
    // gives divergence of the absolute integral whenever power >= -1.
    Some((power, coefficient))
}

fn factor(
    amplitude: &AnalyticExpr,
    reflected: bool,
    power: Rational,
    factors: &mut Vec<(Quotient, Rational)>,
) -> Option<()> {
    if factors.len() >= 32 {
        return None;
    }
    if let Some(rational) = Quotient::parse(amplitude, 0, reflected) {
        factors.push((rational, power));
        return Some(());
    }
    let AnalyticExpr::Primitive(op, arguments) = amplitude else {
        return None;
    };
    match (op, arguments.as_slice()) {
        | (Op::Multiply, _) => {
            arguments
                .iter()
                .try_for_each(|a| factor(a, reflected, power.clone(), factors))
        },
        | (Op::Divide, [a, b]) => {
            factor(a, reflected, power.clone(), factors)?;
            factor(b, reflected, -power, factors)
        },
        | (Op::Negate, [a]) => factor(a, reflected, power, factors),
        | (Op::IntegerPower(n), [a]) => factor(a, reflected, power * q(*n), factors),
        | (Op::Abs, [a]) => factor(a, reflected, power, factors),
        | (Op::Sqrt, [a]) => factor(a, reflected, power / q(2), factors),
        | (Op::Cbrt, [a]) => factor(a, reflected, power / q(3), factors),
        | _ => None,
    }
}
