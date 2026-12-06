//! Exact closed-fiber Laurent jets with explicit precision and lower bounds.

#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    reason = "the indices are bounded by checked Laurent intervals and truncation lengths"
)]

use num_traits::Zero;

use super::super::coefficients::Coefficients;
use super::super::rational;
use super::BasePlace;
use super::ClosedPlace;
use super::Curve;
use super::Element;
use super::LocalBudget;
use super::Number;
use super::Q;
use super::Stop;
use super::checkpoint;
use super::plane::divide_series;
use super::plane::evaluate_polynomial;
use super::plane::mul_series;
use super::plane::pow_series;

/// The exact coefficients for `[first, past_last)` in the branch uniformizer.
/// Zero coefficients are stored explicitly. Neither endpoint is inferred
/// from the number of supplied coefficients during replay.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super::super) struct LaurentJet {
    first: i64,
    past_last: i64,
    coefficients: Vec<Number>,
}

impl LaurentJet {
    /// Constructs a proposed certificate. The fiber checker verifies all
    /// coefficients and both endpoints before accepting it.
    pub(in super::super::super) const fn proposed(
        first: i64,
        past_last: i64,
        coefficients: Vec<Number>,
    ) -> Self {
        Self {
            first,
            past_last,
            coefficients,
        }
    }

    /// The order of the first supplied coefficient.
    pub(in super::super::super) const fn first(&self) -> i64 {
        self.first
    }

    /// The first order beyond the supplied interval.
    pub(in super::super::super) const fn past_last(&self) -> i64 {
        self.past_last
    }

    /// Explicit ascending Laurent coefficients, including zeros.
    pub(in super::super::super) fn coefficients(&self) -> &[Number] {
        &self.coefficients
    }
}

struct Term<'a> {
    numerator: &'a [Q],
    denominator: &'a [Q],
    generator_power: usize,
    numerator_base_power: usize,
    denominator_base_power: usize,
    denominator_order: i64,
}

fn terms<'a>(
    curve: &Curve,
    base: &BasePlace,
    place: &ClosedPlace,
    element: &'a Element,
) -> Result<Vec<Term<'a>>, Stop> {
    if element.coefficients().len() > curve.extension.degree() {
        return Err(Stop::Unsupported);
    }
    let mut terms = Vec::new();
    for (j, coefficient) in element.coefficients().iter().enumerate() {
        if coefficient.is_zero() {
            continue;
        }
        let num = &coefficient.num;
        let den = &coefficient.den;
        let (np, dp, vanishing) = match base {
            | BasePlace::Finite(p) => (0, 0, polynomial_order(den, p)?),
            | BasePlace::Infinity => {
                let a = num.len() - 1;
                let b = den.len() - 1;
                let shifted_a = curve
                    .extension
                    .infinity_scale()
                    .checked_mul(j)
                    .and_then(|n| n.checked_add(a))
                    .ok_or(Stop::Budget)?;
                if b >= shifted_a {
                    (b - shifted_a, 0, 0)
                } else {
                    (0, shifted_a - b, shifted_a - b)
                }
            },
        };
        let denominator_order = vanishing
            .checked_mul(place.ramification)
            .and_then(|n| i64::try_from(n).ok())
            .ok_or(Stop::Budget)?;
        terms.push(Term {
            numerator: num,
            denominator: den,
            generator_power: j,
            numerator_base_power: np,
            denominator_base_power: dp,
            denominator_order,
        });
    }
    Ok(terms)
}

fn polynomial_order(
    polynomial: &[Q],
    p: &[Q],
) -> Result<usize, Stop> {
    if p.len() < 2 {
        return Err(Stop::Arithmetic);
    }
    let mut polynomial = polynomial.to_vec();
    let mut order = 0;
    while polynomial.len() >= p.len() {
        checkpoint()?;
        let (quotient, remainder) = rational::divrem(&polynomial, p).ok_or(Stop::Arithmetic)?;
        if !remainder.is_empty() {
            break;
        }
        polynomial = quotient;
        order += 1;
    }
    Ok(order)
}

/// A structural lower bound for each column. It uses actual finite base
/// denominator multiplicity and the integral reciprocal generator at ∞.
/// Cancellation can raise this bound but cannot lower it.
pub(super) fn lower_bound(
    curve: &Curve,
    base: &BasePlace,
    place: &ClosedPlace,
    element: &Element,
) -> Result<Option<i64>, Stop> {
    Ok(terms(curve, base, place, element)?
        .iter()
        .map(|t| -t.denominator_order)
        .min())
}

struct ChartSeries {
    precision: usize,
    delta: Vec<Number>,
    parameter: Vec<Number>,
    generator: Vec<Number>,
}

/// Reuses a verified implicit Taylor prefix across the columns of one branch.
pub(super) struct BranchJets<'a> {
    curve: &'a Curve,
    base: &'a BasePlace,
    place: &'a ClosedPlace,
    budget: LocalBudget,
    series: Option<ChartSeries>,
}

impl<'a> BranchJets<'a> {
    pub(super) const fn new(
        curve: &'a Curve,
        base: &'a BasePlace,
        place: &'a ClosedPlace,
        budget: LocalBudget,
    ) -> Self {
        Self {
            curve,
            base,
            place,
            budget,
            series: None,
        }
    }

    fn chart(
        &mut self,
        required: usize,
    ) -> Result<&ChartSeries, Stop> {
        if required > self.budget.jet_terms {
            return Err(Stop::Budget);
        }
        let recorded = self.series.as_ref().map_or(0, |series| series.precision);
        if recorded < required {
            let precision = required
                .max(recorded.saturating_mul(2))
                .min(self.budget.jet_terms);
            let field = &self.place.center.field;
            let [u, v] = self
                .place
                .center
                .equation
                .regular_series(field, precision)?;
            let delta = self
                .place
                .center
                .base_delta
                .evaluate(field, &u, &v, precision);
            let generator = self
                .place
                .center
                .generator
                .evaluate(field, &u, &v, precision);
            let mut parameter = delta.clone();
            if matches!(self.base, BasePlace::Finite(_))
                && !field.is_zero(&self.place.center.base_origin)
            {
                if parameter.is_empty() {
                    parameter.push(self.place.center.base_origin.clone());
                } else {
                    parameter[0] = field.add(&parameter[0], &self.place.center.base_origin);
                }
            }
            self.series = Some(ChartSeries {
                precision,
                delta,
                parameter,
                generator,
            });
        }
        self.series.as_ref().ok_or(Stop::Arithmetic)
    }

    #[allow(
        dead_code,
        reason = "Laurent jet expansion helper for normalized places"
    )]
    pub(super) fn expand(
        &mut self,
        element: &Element,
        first: i64,
        past_last: i64,
    ) -> Result<LaurentJet, Stop> {
        let curve = self.curve;
        let base = self.base;
        let place = self.place;
        let budget = self.budget;
        checkpoint()?;
        let width = past_last
            .checked_sub(first)
            .and_then(|n| usize::try_from(n).ok())
            .ok_or(Stop::Unsupported)?;
        if width > budget.jet_terms {
            return Err(Stop::Budget);
        }
        let field = &place.center.field;
        let mut coefficients = vec![field.embed(Q::zero()); width];
        let mut required = 0usize;
        let mut requested = Vec::new();
        for term in terms(curve, base, place, element)? {
            let truncation = past_last
                .checked_add(term.denominator_order)
                .ok_or(Stop::Budget)?;
            if truncation <= 0 {
                continue;
            }
            let cut = usize::try_from(truncation).map_err(|_| Stop::Budget)?;
            let den_order = usize::try_from(term.denominator_order).map_err(|_| Stop::Budget)?;
            let precision = cut.checked_add(den_order).ok_or(Stop::Budget)?;
            if precision > budget.jet_terms {
                return Err(Stop::Budget);
            }
            required = required.max(precision);
            requested.push((term, cut, den_order, precision));
        }
        if width == 0 || required == 0 {
            return Ok(LaurentJet::proposed(first, past_last, coefficients));
        }
        let ChartSeries {
            parameter, generator, ..
        } = self.chart(required)?;
        for (term, cut, den_order, precision) in requested {
            checkpoint()?;
            let mut numerator_basis = term.numerator.to_vec();
            let mut denominator_basis = term.denominator.to_vec();
            if matches!(base, BasePlace::Infinity) {
                numerator_basis.reverse();
                denominator_basis.reverse();
            }
            let mut numerator = evaluate_polynomial(field, &numerator_basis, parameter, cut);
            numerator = mul_series(
                field,
                &numerator,
                &pow_series(field, generator, term.generator_power, cut),
                cut,
            );
            if term.numerator_base_power != 0 {
                numerator = mul_series(
                    field,
                    &numerator,
                    &pow_series(field, parameter, term.numerator_base_power, cut),
                    cut,
                );
            }
            let mut denominator =
                evaluate_polynomial(field, &denominator_basis, parameter, precision);
            if term.denominator_base_power != 0 {
                denominator = mul_series(
                    field,
                    &denominator,
                    &pow_series(field, parameter, term.denominator_base_power, precision),
                    precision,
                );
            }
            if denominator
                .get(..den_order)
                .is_none_or(|part| part.iter().any(|c| !field.is_zero(c)))
            {
                return Err(Stop::Arithmetic);
            }
            let unit = denominator.get(den_order..).ok_or(Stop::Arithmetic)?;
            let series = divide_series(field, &numerator, unit, cut)?;
            for (index, value) in series.into_iter().enumerate() {
                let exponent =
                    i64::try_from(index).map_err(|_| Stop::Budget)? - term.denominator_order;
                if exponent >= first {
                    let offset = usize::try_from(exponent - first).map_err(|_| Stop::Budget)?;
                    let target = coefficients.get_mut(offset).ok_or(Stop::Arithmetic)?;
                    *target = field.add(target, &value);
                }
            }
        }
        Ok(LaurentJet::proposed(first, past_last, coefficients))
    }
}

#[allow(
    dead_code,
    reason = "Laurent jet expansion helper for normalized places"
)]
pub(super) fn expand(
    curve: &Curve,
    base: &BasePlace,
    place: &ClosedPlace,
    element: &Element,
    first: i64,
    past_last: i64,
    budget: LocalBudget,
) -> Result<LaurentJet, Stop> {
    BranchJets::new(curve, base, place, budget).expand(element, first, past_last)
}

fn base_derivative_start(
    base: &BasePlace,
    place: &ClosedPlace,
) -> Result<i64, Stop> {
    let e = i64::try_from(place.ramification).map_err(|_| Stop::Budget)?;
    Ok(if base == &BasePlace::Infinity {
        -e - 1
    } else {
        e - 1
    })
}

pub(super) fn differential_lower_bound(
    curve: &Curve,
    base: &BasePlace,
    place: &ClosedPlace,
    integrand: &Element,
) -> Result<Option<i64>, Stop> {
    let derivative = base_derivative_start(base, place)?;
    lower_bound(curve, base, place, integrand)?
        .map(|value| value.checked_add(derivative).ok_or(Stop::Budget))
        .transpose()
}

pub(super) fn expand_differential(
    curve: &Curve,
    base: &BasePlace,
    place: &ClosedPlace,
    integrand: &Element,
    first: i64,
    past_last: i64,
    budget: LocalBudget,
) -> Result<LaurentJet, Stop> {
    checkpoint()?;
    let width = past_last
        .checked_sub(first)
        .and_then(|n| usize::try_from(n).ok())
        .ok_or(Stop::Unsupported)?;
    if width > budget.jet_terms {
        return Err(Stop::Budget);
    }
    let field = &place.center.field;
    let mut coefficients = vec![field.embed(Q::zero()); width];
    let Some(function_start) = lower_bound(curve, base, place, integrand)? else {
        return Ok(LaurentJet::proposed(first, past_last, coefficients));
    };
    let at_infinity = base == &BasePlace::Infinity;
    let derivative_start = base_derivative_start(base, place)?;
    let lower = function_start
        .checked_add(derivative_start)
        .ok_or(Stop::Budget)?;
    if lower >= past_last || width == 0 {
        return Ok(LaurentJet::proposed(first, past_last, coefficients));
    }
    let span = past_last
        .checked_sub(lower)
        .and_then(|n| usize::try_from(n).ok())
        .ok_or(Stop::Budget)?;
    let precision = span.checked_add(place.ramification).ok_or(Stop::Budget)?;
    if precision > budget.jet_terms {
        return Err(Stop::Budget);
    }
    let function_end = function_start
        .checked_add(i64::try_from(span).map_err(|_| Stop::Budget)?)
        .ok_or(Stop::Budget)?;
    let mut branch = BranchJets::new(curve, base, place, budget);
    let function = branch.expand(integrand, function_start, function_end)?;
    let base_series = &branch.chart(precision)?.delta;
    if base_series
        .get(..place.ramification)
        .is_none_or(|part| part.iter().any(|c| !field.is_zero(c)))
    {
        return Err(Stop::Arithmetic);
    }
    let unit = base_series
        .get(place.ramification..)
        .filter(|part| part.first().is_some_and(|c| !field.is_zero(c)))
        .ok_or(Stop::Arithmetic)?;
    // If t=pi^e U, then dt=pi^(e-1)(eU+pi U') d(pi).
    // Infinity uses dx=-dt/t² and reverses the valuation shift.
    let derivative: Vec<_> = unit
        .iter()
        .take(span)
        .enumerate()
        .map(|(i, c)| {
            let scale = field.embed(Q::from_integer((place.ramification + i).into()));
            let coefficient = field.mul(&scale, c);
            if at_infinity {
                field.sub(&field.embed(Q::zero()), &coefficient)
            } else {
                coefficient
            }
        })
        .collect();
    let derivative = if at_infinity {
        divide_series(
            field,
            &derivative,
            &mul_series(field, unit, unit, span),
            span,
        )?
    } else {
        derivative
    };
    let product = mul_series(field, function.coefficients(), &derivative, span);
    for (i, c) in product.into_iter().enumerate() {
        let exponent = lower
            .checked_add(i64::try_from(i).map_err(|_| Stop::Budget)?)
            .ok_or(Stop::Budget)?;
        if exponent >= first {
            coefficients[usize::try_from(exponent - first).map_err(|_| Stop::Budget)?] = c;
        }
    }
    Ok(LaurentJet::proposed(first, past_last, coefficients))
}
