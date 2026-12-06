//! Checked power and geometric comparisons, with rational upper bounds.

#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    reason = "the indices are bounded by the validated convergence claim"
)]

use num_bigint::BigInt;
use num_traits::One;
use num_traits::Signed;
use num_traits::ToPrimitive;
use num_traits::Zero;

use super::super::Rational;
use super::ConvergenceMeasure as Measure;
use super::Part;
use super::estimate::Term;

#[derive(Clone, Copy, Debug)]
pub(super) struct Divergence {
    pub(super) absolute: bool,
    pub(super) nonzero_term_limit: bool,
}

/// One exact rational upper bound on the integral/count of a monomial.
/// `cut` optionally replaces the start of one tail by a later radius.
pub(super) fn integrate(
    term: &Term,
    parts: &[Part],
    measures: &[Measure],
    geometric: &[Rational],
    cut: Option<(usize, &Rational)>,
) -> Option<Rational> {
    let mut result = term.coefficient.clone();
    for (index, part) in parts.iter().enumerate() {
        let measure = *measures.get(index)?;
        let base = geometric.get(index)?;
        let power = term.powers.get(index)?;
        let rate = term.rates.get(index)?;
        let amount = match part {
            | Part::Core { .. } => core_weight(part, measure, base)?,
            | Part::Tail { negative, start } => {
                let requested = cut
                    .filter(|(axis, _)| *axis == index)
                    .map_or(start, |(_, replacement)| replacement.max(start));
                match measure {
                    | Measure::Lebesgue => continuous_tail(power, rate, start, requested)?,
                    | Measure::Counting => {
                        let ratio = if *negative {
                            base.recip()
                        } else {
                            base.clone()
                        };
                        discrete_tail(power, rate, &ratio, start, requested)?
                    },
                }
            },
        };
        result *= amount;
    }
    Some(result)
}

fn integer(value: i32) -> Rational {
    Rational::from_integer(value.into())
}

fn continuous_tail(
    power: &Rational,
    rate: &Rational,
    start: &Rational,
    cut: &Rational,
) -> Option<Rational> {
    if rate.is_negative() {
        // t^p*exp(rate*t/2) is decreasing when rate/2+p/t<=0.
        let decay = -rate / integer(2);
        if power.is_positive() && power > &(&decay * start) {
            return None;
        }
        let amplitude = power_upper(start, power)?;
        // exp(-s)<=1/(1+s), so the verified rational bound decreases to 0.
        return Some(amplitude / (&decay * (Rational::one() + &decay * cut)));
    }
    if !rate.is_zero() || power >= &(-Rational::one()) {
        return None;
    }
    let exponent = power + Rational::one();
    Some(power_upper(cut, &exponent)? / (-exponent))
}

fn discrete_tail(
    power: &Rational,
    rate: &Rational,
    geometric: &Rational,
    start: &Rational,
    cut: &Rational,
) -> Option<Rational> {
    let ratio = geometric * exponential_step(rate, true)?;
    let first = start.ceil();
    let next = cut.ceil();
    if ratio.is_one() {
        if power >= &(-Rational::one()) {
            return None;
        }
        let exponent = power + Rational::one();
        return Some(power_upper(&next, power)? + power_upper(&next, &exponent)? / (-exponent));
    }
    if ratio >= Rational::one() || !ratio.is_positive() {
        return None;
    }
    let growth = power.ceil().to_integer().to_i32()?.max(0);
    if growth > 256 {
        return None;
    }
    let step = &ratio * (Rational::one() + first.recip()).pow(growth);
    if step >= Rational::one() {
        return None;
    }
    // r^first<=1. Consecutive terms from first have ratio <=step, so
    // use a geometric sum and step^(next-first)<=1/(1+m*(1/step-1)).
    let from = &next - &first;
    let delay = Rational::one() + from * (step.recip() - Rational::one());
    Some(power_upper(&first, power)? / ((Rational::one() - step) * delay))
}

fn exponential_step(
    rate: &Rational,
    upper: bool,
) -> Option<Rational> {
    if upper && rate.is_negative() {
        return Some((Rational::one() - rate).recip());
    }
    if !upper && !rate.is_negative() {
        return Some(Rational::one() + rate);
    }
    let exponent = rate.abs().ceil().to_integer().to_i32()?;
    if exponent > 256 {
        return None;
    }
    let upper_magnitude = integer(3).pow(exponent);
    Some(if upper {
        upper_magnitude
    } else {
        upper_magnitude.recip()
    })
}

/// Exact algebraic upper approximation using an integer root bracket.
/// For a negative exponent this still tends to zero as the start grows.
pub(super) fn power_upper(
    value: &Rational,
    exponent: &Rational,
) -> Option<Rational> {
    if value < &Rational::one() {
        return None;
    }
    let numerator = exponent.numer().to_i32()?;
    let denominator = exponent.denom().to_u32()?;
    if numerator.unsigned_abs() > 512 || denominator > 128 {
        return None;
    }
    if denominator == 1 {
        return Some(value.pow(numerator));
    }
    let floor = value.floor().to_integer().to_biguint()?;
    let lower = BigInt::from(floor.nth_root(denominator));
    let estimate = if numerator > 0 {
        lower + 1
    } else {
        lower
    };
    Some(Rational::from_integer(estimate).pow(numerator))
}

pub(super) fn core_measure(
    part: &Part,
    measure: Measure,
) -> Option<Rational> {
    let Part::Core { lower, upper, .. } = part else {
        return None;
    };
    Some(match measure {
        | Measure::Lebesgue => (upper - lower).max(Rational::zero()),
        | Measure::Counting => {
            let (lo, hi) = integer_range(part)?;
            Rational::from_integer((hi - lo + BigInt::one()).max(BigInt::zero()))
        },
    })
}

pub(super) fn integer_range(part: &Part) -> Option<(BigInt, BigInt)> {
    let Part::Core {
        lower,
        upper,
        lower_closed,
        upper_closed,
    } = part
    else {
        return None;
    };
    let mut first = lower.ceil().to_integer();
    let mut last = upper.floor().to_integer();
    if !lower_closed && lower.is_integer() {
        first += 1;
    }
    if !upper_closed && upper.is_integer() {
        last -= 1;
    }
    Some((first, last))
}

pub(super) fn core_weight(
    part: &Part,
    measure: Measure,
    base: &Rational,
) -> Option<Rational> {
    let volume = core_measure(part, measure)?;
    if measure == Measure::Lebesgue || volume.is_zero() || base.is_one() {
        return Some(volume);
    }
    let (lo, hi) = integer_range(part)?;
    let exponent = (if base < &Rational::one() {
        lo
    } else {
        hi
    })
    .to_i32()?;
    if exponent.unsigned_abs() > 1024 {
        return None;
    }
    Some(volume * base.pow(exponent))
}

/// Whether a strictly positive monomial lower bound is not integrable on
/// this product cell. For counting measure, also checks the independent
/// term test, which applies even to alternating signs.
pub(super) fn diverges(
    lower: &Term,
    parts: &[Part],
    measures: &[Measure],
    geometric: &[Rational],
) -> Divergence {
    let empty = Divergence {
        absolute: false,
        nonzero_term_limit: false,
    };
    if !lower.coefficient.is_positive() {
        return empty;
    }
    let mut result = empty;
    for (index, part) in parts.iter().enumerate() {
        let measure = measures[index];
        match part {
            | Part::Core { .. } => {
                if core_measure(part, measure).is_none_or(|value| value.is_zero()) {
                    return empty;
                }
            },
            | Part::Tail { negative, .. } => {
                let rate = &lower.rates[index];
                let power = &lower.powers[index];
                match measure {
                    | Measure::Lebesgue => {
                        result.absolute |=
                            rate.is_positive() || rate.is_zero() && power >= &(-Rational::one());
                    },
                    | Measure::Counting => {
                        let base = if *negative {
                            geometric[index].recip()
                        } else {
                            geometric[index].clone()
                        };
                        if let Some(exponent) = exponential_step(rate, false) {
                            let ratio = base * exponent;
                            result.absolute |= ratio > Rational::one()
                                || ratio.is_one() && power >= &(-Rational::one());
                            result.nonzero_term_limit |=
                                ratio > Rational::one() || ratio.is_one() && !power.is_negative();
                        }
                    },
                }
            },
        }
    }
    result
}
