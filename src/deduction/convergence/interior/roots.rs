//! Exact root isolation and local polynomial orders at an isolated event.

use std::cmp::Ordering;

use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

use super::super::AnalyticExpr;
use super::super::Rational;
use super::super::polynomial::Sturm;
use super::super::polynomial::derivative;
use super::super::polynomial::evaluate;
use super::super::polynomial::exact_divide;
use super::super::polynomial::gcd;
use super::super::polynomial::interval_evaluate;
use super::super::polynomial::multiply;
use super::super::polynomial::root_free;
use super::LocalExpr;

const MAX_ISOLATION_STEPS: usize = 1024;

#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct Isolation {
    pub(super) lower: Rational,
    pub(super) upper: Rational,
}

impl Isolation {
    pub(super) fn width(&self) -> Rational {
        &self.upper - &self.lower
    }

    /// Compares the isolated root to an exact rational, including when
    /// the rational itself is the root.
    pub(super) fn compare(
        &self,
        sturm: &Sturm,
        point: &Rational,
    ) -> Option<Ordering> {
        if point <= &self.lower {
            return Some(Ordering::Greater);
        }
        if point >= &self.upper {
            return Some(Ordering::Less);
        }
        if evaluate(sturm.polynomial(), point).is_zero() {
            return Some(Ordering::Equal);
        }
        match sturm.count(&self.lower, point)? {
            | 0 => Some(Ordering::Greater),
            | 1 => Some(Ordering::Less),
            | _ => None,
        }
    }

    pub(super) fn tighten(
        &mut self,
        sturm: &Sturm,
    ) -> Option<()> {
        let cut = self.cut(sturm)?;
        if sturm.count(&self.lower, &cut)? == 1 {
            self.upper = cut;
        } else {
            self.lower = cut;
        }
        Some(())
    }

    fn cut(
        &self,
        sturm: &Sturm,
    ) -> Option<Rational> {
        let mut point = (&self.lower + &self.upper) / q(2);
        for _ in 0..sturm.polynomial().len() {
            if !evaluate(sturm.polynomial(), &point).is_zero() {
                return Some(point);
            }
            point = (&point + &self.lower) / q(2);
        }
        None
    }

    /// On both sides of alpha, `polynomial` is the product of m simple
    /// factors vanishing at alpha and one nonvanishing factor. The mean
    /// value theorem bounds each simple factor divided by x-alpha.
    pub(super) fn polynomial_model(
        &self,
        sturm: &Sturm,
        polynomial: &[Rational],
    ) -> Option<Factor> {
        if polynomial.is_empty() {
            return None;
        }
        let mut remaining = polynomial.to_vec();
        let mut factor = Factor::unit();
        let mut common = gcd(&remaining, sturm.polynomial())?;
        while !root_free(&common, &self.lower, &self.upper) {
            let simple = derivative(&common);
            factor.multiply(self.nonzero_bounds(&simple, 1)?);
            remaining = exact_divide(&remaining, &common)?;
            common = gcd(&remaining, sturm.polynomial())?;
        }
        factor.multiply(self.nonzero_bounds(&remaining, 0)?);
        Some(factor)
    }

    fn nonzero_bounds(
        &self,
        p: &[Rational],
        order: i32,
    ) -> Option<Factor> {
        let (lo, hi) = interval_evaluate(p, &self.lower, &self.upper);
        if lo.is_positive() {
            Some(Factor {
                lower: lo,
                upper: hi,
                sign: 1,
                order,
            })
        } else if hi.is_negative() {
            Some(Factor {
                lower: -hi,
                upper: -lo,
                sign: -1,
                order,
            })
        } else {
            None
        }
    }
}

pub(super) struct Factor {
    pub(super) lower: Rational,
    pub(super) upper: Rational,
    pub(super) sign: i8,
    pub(super) order: i32,
}

impl Factor {
    fn unit() -> Self {
        Self {
            lower: Rational::one(),
            upper: Rational::one(),
            sign: 1,
            order: 0,
        }
    }

    fn multiply(
        &mut self,
        other: Self,
    ) {
        self.lower *= other.lower;
        self.upper *= other.upper;
        self.sign *= other.sign;
        self.order += other.order;
    }
}

pub(super) fn event_sequence(source: &AnalyticExpr) -> Option<(LocalExpr, Sturm)> {
    let expression = LocalExpr::parse(source)?;
    let mut support = vec![Rational::one()];
    expression.each_polynomial(&mut |polynomial| {
        if polynomial.len() > 1 {
            let square_free = exact_divide(polynomial, &gcd(polynomial, &derivative(polynomial))?)?;
            let common = gcd(&square_free, &support)?;
            support = multiply(&support, &exact_divide(&square_free, &common)?)?;
        }
        Some(())
    })?;
    (support.len() > 1).then_some((expression, Sturm::new(&support)?))
}

pub(super) fn isolate(sturm: &Sturm) -> Option<Vec<Isolation>> {
    let (lead, rest) = sturm.polynomial().split_last()?;
    let bound = rest
        .iter()
        .map(|value| (value / lead).abs())
        .max()
        .unwrap_or_else(Rational::zero)
        + q(2);
    // Strict Cauchy root bound. Every real root is in the initial interval.
    let mut pending = vec![Isolation {
        lower: -&bound,
        upper: bound,
    }];
    let mut intervals = Vec::new();
    let mut budget = MAX_ISOLATION_STEPS;
    while let Some(interval) = pending.pop() {
        budget = budget.checked_sub(1)?;
        match sturm.count(&interval.lower, &interval.upper)? {
            | 0 => {},
            | 1 => intervals.push(interval),
            | _ => {
                let cut = interval.cut(sturm)?;
                pending.push(Isolation {
                    lower: cut.clone(),
                    upper: interval.upper,
                });
                pending.push(Isolation {
                    lower: interval.lower,
                    upper: cut,
                });
            },
        }
    }
    Some(intervals)
}

fn q(n: i32) -> Rational {
    Rational::from_integer(n.into())
}
