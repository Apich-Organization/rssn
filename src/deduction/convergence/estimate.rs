//! Compositional interval and monomial estimates with exact rational data.

#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    reason = "coordinate vectors have the validated cell dimension"
)]

use std::collections::BTreeMap;
use std::collections::BTreeSet;

use num_traits::One;
use num_traits::Signed;
use num_traits::ToPrimitive;
use num_traits::Zero;

use super::super::AnalyticExpr;
use super::super::AnalyticOperator as Op;
use super::super::Rational;
use super::Part;
use super::polynomial::Quotient;
use super::polynomial::products;

const MAX_TERMS: usize = 64;
const MAX_POWER: u32 = 48;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(super) enum Sign {
    Zero,
    Nonnegative,
    Nonpositive,
    Unknown,
}

impl Sign {
    const fn negated(self) -> Self {
        match self {
            | Self::Nonnegative => Self::Nonpositive,
            | Self::Nonpositive => Self::Nonnegative,
            | other => other,
        }
    }

    const fn product(
        self,
        other: Self,
    ) -> Self {
        match (self, other) {
            | (Self::Zero, _) | (_, Self::Zero) => Self::Zero,
            | (Self::Unknown, _) | (_, Self::Unknown) => Self::Unknown,
            | (Self::Nonnegative, Self::Nonpositive) | (Self::Nonpositive, Self::Nonnegative) => {
                Self::Nonpositive
            },
            | _ => Self::Nonnegative,
        }
    }
}

/// `coefficient * product(t^power * exp(rate*t))`, with one component per
/// axis. Finite coordinates have zero power and rate.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct Term {
    pub(super) coefficient: Rational,
    pub(super) powers: Vec<Rational>,
    pub(super) rates: Vec<Rational>,
}

impl Term {
    fn constant(
        coefficient: Rational,
        n: usize,
    ) -> Self {
        Self {
            coefficient,
            powers: vec![Rational::zero(); n],
            rates: vec![Rational::zero(); n],
        }
    }

    fn multiplied(
        &self,
        other: &Self,
    ) -> Self {
        Self {
            coefficient: &self.coefficient * &other.coefficient,
            powers: self
                .powers
                .iter()
                .zip(&other.powers)
                .map(|(a, b)| a + b)
                .collect(),
            rates: self
                .rates
                .iter()
                .zip(&other.rates)
                .map(|(a, b)| a + b)
                .collect(),
        }
    }

    fn reciprocal(&self) -> Self {
        Self {
            coefficient: self.coefficient.recip(),
            powers: self.powers.iter().map(|p| -p).collect(),
            rates: self.rates.iter().map(|p| -p).collect(),
        }
    }

    fn rooted(
        &self,
        n: i32,
        upper: bool,
    ) -> Self {
        let one = Rational::one();
        let coefficient = if upper {
            self.coefficient.clone().max(one)
        } else {
            self.coefficient.clone().min(one)
        };
        let scale = Rational::from_integer(n.into());
        Self {
            coefficient,
            powers: self.powers.iter().map(|p| p / &scale).collect(),
            rates: self.rates.iter().map(|p| p / &scale).collect(),
        }
    }
}

/// `Some(Estimate)` also proves real definedness and continuity on the
/// closed hull of the cell. The upper and lower magnitude estimates may
/// be absent.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct Estimate {
    pub(super) upper: Option<Vec<Term>>,
    pub(super) lower: Option<Term>,
    pub(super) sign: Sign,
    finite: Option<(Rational, Rational)>,
}

impl Estimate {
    fn interval(
        a: Rational,
        b: Rational,
        n: usize,
    ) -> Self {
        let (sign, lower) = if a.is_zero() && b.is_zero() {
            (Sign::Zero, None)
        } else if !a.is_negative() {
            (
                Sign::Nonnegative,
                a.is_positive().then(|| Term::constant(a.clone(), n)),
            )
        } else if !b.is_positive() {
            (
                Sign::Nonpositive,
                b.is_negative().then(|| Term::constant(-&b, n)),
            )
        } else {
            (Sign::Unknown, None)
        };
        let magnitude = a.abs().max(b.abs());
        let upper = if magnitude.is_zero() {
            Vec::new()
        } else {
            vec![Term::constant(magnitude, n)]
        };
        Self {
            upper: Some(upper),
            lower,
            sign,
            finite: Some((a, b)),
        }
    }

    const fn unrestricted() -> Self {
        Self {
            upper: None,
            lower: None,
            sign: Sign::Unknown,
            finite: None,
        }
    }

    fn absolute(
        mut self,
        n: usize,
    ) -> Self {
        if let Some((a, b)) = &self.finite {
            let upper = a.abs().max(b.abs());
            let lower = if a.is_positive() || b.is_negative() {
                a.abs().min(b.abs())
            } else {
                Rational::zero()
            };
            return Self::interval(lower, upper, n);
        }
        if self.sign != Sign::Zero {
            self.sign = Sign::Nonnegative;
        }
        self
    }

    fn negated(mut self) -> Self {
        self.sign = self.sign.negated();
        self.finite = self.finite.map(|(a, b)| (-b, -a));
        self
    }

    fn add(
        self,
        other: Self,
        n: usize,
    ) -> Self {
        if let (Some((a, b)), Some((c, d))) = (&self.finite, &other.finite) {
            return Self::interval(a + c, b + d, n);
        }
        if self.sign == Sign::Zero {
            return other;
        }
        if other.sign == Sign::Zero {
            return self;
        }
        let agree = self.sign == other.sign && self.sign != Sign::Unknown;
        let sign = if agree {
            self.sign
        } else {
            Sign::Unknown
        };
        let lower = if agree {
            self.lower.or(other.lower)
        } else {
            None
        };
        let upper = self.upper.zip(other.upper).and_then(|(mut a, b)| {
            a.extend(b);
            combine(a)
        });
        Self {
            upper,
            lower,
            sign,
            finite: None,
        }
    }

    fn multiply(
        self,
        other: Self,
        n: usize,
    ) -> Self {
        if let (Some((a, b)), Some((c, d))) = (&self.finite, &other.finite) {
            let [lo, hi] = products(a, b, c, d);
            return Self::interval(lo, hi, n);
        }
        if self.sign == Sign::Zero || other.sign == Sign::Zero {
            return Self::interval(Rational::zero(), Rational::zero(), n);
        }
        let upper = self.upper.zip(other.upper).and_then(|(a, b)| {
            if a.len().checked_mul(b.len())? > MAX_TERMS * MAX_TERMS {
                return None;
            }
            combine(
                a.iter()
                    .flat_map(|x| b.iter().map(|y| x.multiplied(y)))
                    .collect(),
            )
        });
        let lower = self.lower.zip(other.lower).map(|(a, b)| a.multiplied(&b));
        Self {
            upper,
            lower,
            sign: self.sign.product(other.sign),
            finite: None,
        }
    }

    fn reciprocal(
        self,
        n: usize,
    ) -> Option<Self> {
        if let Some((a, b)) = &self.finite
            && (a.is_positive() || b.is_negative())
        {
            return Some(Self::interval(b.recip(), a.recip(), n));
        }

        let lower = self
            .lower
            .as_ref()
            .filter(|t| t.coefficient.is_positive())?;
        let upper = Some(vec![lower.reciprocal()]);
        let lower = self
            .upper
            .as_ref()
            .and_then(|bounds| coarse(bounds))
            .map(|t| t.reciprocal());
        Some(Self {
            upper,
            lower,
            sign: self.sign,
            finite: None,
        })
    }

    fn power(
        mut self,
        exponent: i32,
        n: usize,
    ) -> Option<Self> {
        let mut exponent_abs = exponent.unsigned_abs();
        if exponent_abs > MAX_POWER {
            return None;
        }
        if exponent < 0 {
            self = self.reciprocal(n)?;
        }
        if let Some((a, b)) = &self.finite {
            let e = i32::try_from(exponent_abs).ok()?;
            if e == 0 {
                return Some(Self::interval(Rational::one(), Rational::one(), n));
            }
            if e % 2 != 0 {
                return Some(Self::interval(a.pow(e), b.pow(e), n));
            }
            let upper = a.abs().max(b.abs()).pow(e);
            let lower = if a.is_positive() || b.is_negative() {
                a.abs().min(b.abs()).pow(e)
            } else {
                Rational::zero()
            };
            return Some(Self::interval(lower, upper, n));
        }
        let mut result = Self::interval(Rational::one(), Rational::one(), n);
        let positive = exponent_abs != 0 && exponent_abs.is_multiple_of(2);
        while exponent_abs != 0 {
            if exponent_abs & 1 != 0 {
                result = result.multiply(self.clone(), n);
            }
            exponent_abs >>= 1;
            if exponent_abs != 0 {
                self = self.clone().multiply(self, n);
            }
        }
        if positive && result.sign == Sign::Unknown {
            result.sign = Sign::Nonnegative;
        }
        Some(result)
    }

    fn root(
        self,
        degree: i32,
        n: usize,
    ) -> Option<Self> {
        if degree == 2 && self.sign != Sign::Nonnegative && self.sign != Sign::Zero {
            return None;
        }
        if let Some((a, b)) = &self.finite {
            let bound = |q: &Rational| q.abs().max(Rational::one());
            let low = if a.is_negative() {
                -bound(a)
            } else if a.is_zero() {
                Rational::zero()
            } else {
                a.clone().min(Rational::one())
            };
            let high = if b.is_positive() {
                bound(b)
            } else if b.is_zero() {
                Rational::zero()
            } else {
                -b.abs().min(Rational::one())
            };
            return Some(Self::interval(low, high, n));
        }
        let upper = self.upper.map(|bounds| {
            bounds
                .iter()
                .map(|term| term.rooted(degree, true))
                .collect()
        });
        let lower = self.lower.map(|term| term.rooted(degree, false));
        Some(Self {
            upper,
            lower,
            sign: self.sign,
            finite: None,
        })
    }

    fn log(
        self,
        n: usize,
    ) -> Option<Self> {
        if self.sign != Sign::Nonnegative {
            return None;
        }
        if let Some((a, b)) = &self.finite {
            if !a.is_positive() {
                return None;
            }
            return Some(Self::interval(-a.recip(), b.clone(), n));
        }
        let lower = self
            .lower
            .as_ref()
            .filter(|term| term.coefficient.is_positive())?;
        // For a>0, |ln(a)| <= a+1/a. This is intentionally a coarse bound.
        let upper = self.upper.and_then(|mut terms| {
            terms.push(lower.reciprocal());
            combine(terms)
        });
        Some(Self {
            upper,
            lower: None,
            sign: Sign::Unknown,
            finite: None,
        })
    }
}

fn combine(terms: Vec<Term>) -> Option<Vec<Term>> {
    let mut groups = BTreeMap::new();
    for term in terms {
        let key = (term.powers, term.rates);
        *groups.entry(key).or_insert_with(Rational::zero) += term.coefficient;
        if groups.len() > MAX_TERMS {
            return None;
        }
    }
    Some(
        groups
            .into_iter()
            .filter(|(_, coefficient)| !coefficient.is_zero())
            .map(|((powers, rates), coefficient)| {
                Term {
                    coefficient,
                    powers,
                    rates,
                }
            })
            .collect(),
    )
}

fn coarse(terms: &[Term]) -> Option<Term> {
    let mut result = terms.first()?.clone();
    for term in &terms[1..] {
        result.coefficient += &term.coefficient;
        for (p, q) in result.powers.iter_mut().zip(&term.powers) {
            if *p < *q {
                p.clone_from(q);
            }
        }
        for (p, q) in result.rates.iter_mut().zip(&term.rates) {
            if *p < *q {
                p.clone_from(q);
            }
        }
    }
    Some(result)
}

pub(super) fn slots(
    expression: &AnalyticExpr,
    used: &mut BTreeSet<usize>,
) {
    match expression {
        | AnalyticExpr::Coordinate(slot) => {
            used.insert(*slot);
        },
        | AnalyticExpr::Primitive(_, arguments) => {
            for arg in arguments {
                slots(arg, used);
            }
        },
        | AnalyticExpr::BinaryFunction(_, arguments) => {
            for arg in arguments {
                slots(arg, used);
            }
        },
        | _ => {},
    }
}

fn rational_shortcut(
    expression: &AnalyticExpr,
    parts: &[Part],
) -> Option<Estimate> {
    let mut used = BTreeSet::new();
    slots(expression, &mut used);
    if used.len() > 1 {
        return None;
    }
    let slot = used.first().copied().unwrap_or(0);
    let part = parts.get(slot)?;
    let n = parts.len();
    match part {
        | Part::Core { lower, upper, .. } => {
            let q = Quotient::parse(expression, slot, false)?;
            if !q.regular_on(lower, upper) {
                return None;
            }
            Some(
                q.interval(lower, upper)
                    .map_or_else(Estimate::unrestricted, |(a, b)| Estimate::interval(a, b, n)),
            )
        },
        | Part::Tail { negative, start } => {
            let q = Quotient::parse(expression, slot, *negative)?;
            let leading = q.tail(start)?;
            if leading.sign == 0 {
                return Some(Estimate::interval(Rational::zero(), Rational::zero(), n));
            }
            let mut lower = Term::constant(leading.lower, n);
            let mut upper = Term::constant(leading.upper, n);
            lower.powers[slot] = Rational::from_integer(leading.power.into());
            upper.powers[slot].clone_from(&lower.powers[slot]);
            Some(Estimate {
                upper: Some(vec![upper]),
                lower: Some(lower),
                sign: if leading.sign < 0 {
                    Sign::Nonpositive
                } else {
                    Sign::Nonnegative
                },
                finite: None,
            })
        },
    }
}

pub(super) fn estimate(
    expression: &AnalyticExpr,
    parts: &[Part],
) -> Option<Estimate> {
    estimate_using(expression, parts, false)
}

/// The numeric bound is pointwise on the closed finite box. The Borel
/// mode admits a bounded step even if it is discontinuous there.
pub(super) fn bounded_borel_on(
    expression: &AnalyticExpr,
    parts: &[Part],
) -> Option<Rational> {
    if !parts
        .iter()
        .all(|part| matches!(part, Part::Core { lower, upper, .. } if lower <= upper))
    {
        return None;
    }
    let estimate = estimate_using(expression, parts, true)?;
    let terms = estimate.upper?;
    terms
        .into_iter()
        .map(|term| {
            (term.powers.iter().all(Zero::is_zero) && term.rates.iter().all(Zero::is_zero))
                .then_some(term.coefficient)
        })
        .sum()
}

fn estimate_using(
    expression: &AnalyticExpr,
    parts: &[Part],
    borel: bool,
) -> Option<Estimate> {
    let rational = rational_shortcut(expression, parts);
    if rational.as_ref().is_some_and(|proof| proof.upper.is_some()) {
        return rational;
    }
    estimate_structural(expression, parts, borel).or(rational)
}

fn estimate_structural(
    expression: &AnalyticExpr,
    parts: &[Part],
    borel: bool,
) -> Option<Estimate> {
    let n = parts.len();
    let compare = |term: &AnalyticExpr| estimate_using(term, parts, borel);
    match expression {
        | AnalyticExpr::Coordinate(slot) => {
            match parts.get(*slot)? {
                | Part::Core { lower, upper, .. } => {
                    Some(Estimate::interval(lower.clone(), upper.clone(), n))
                },
                | Part::Tail { negative, .. } => {
                    let mut term = Term::constant(Rational::one(), n);
                    term.powers[*slot] = Rational::one();
                    Some(Estimate {
                        upper: Some(vec![term.clone()]),
                        lower: Some(term),
                        sign: if *negative {
                            Sign::Nonpositive
                        } else {
                            Sign::Nonnegative
                        },
                        finite: None,
                    })
                },
            }
        },
        | AnalyticExpr::Rational(q) => Some(Estimate::interval(q.clone(), q.clone(), n)),
        | AnalyticExpr::Primitive(op, args) => {
            match (op, args.as_slice()) {
                | (Op::Add, _) => {
                    args.iter().try_fold(
                        Estimate::interval(Rational::zero(), Rational::zero(), n),
                        |sum, arg| Some(sum.add(compare(arg)?, n)),
                    )
                },
                | (Op::Multiply, _) => {
                    args.iter().try_fold(
                        Estimate::interval(Rational::one(), Rational::one(), n),
                        |product, arg| Some(product.multiply(compare(arg)?, n)),
                    )
                },
                | (Op::Subtract, [left, right]) => {
                    Some(compare(left)?.add(compare(right)?.negated(), n))
                },
                | (Op::Negate, [arg]) => Some(compare(arg)?.negated()),
                | (Op::Divide, [left, right]) => {
                    Some(compare(left)?.multiply(compare(right)?.reciprocal(n)?, n))
                },
                | (Op::IntegerPower(p), [arg]) => compare(arg)?.power(*p, n),
                | (Op::Sqrt, [arg]) => compare(arg)?.root(2, n),
                | (Op::Cbrt, [arg]) => compare(arg)?.root(3, n),
                | (Op::Abs, [arg]) => Some(compare(arg)?.absolute(n)),
                | (Op::Log, [arg]) => compare(arg)?.log(n),
                | (Op::Exp, [arg]) => exponential(arg, compare(arg)?, parts),
                | (Op::Heaviside, [arg]) => {
                    let sign = compare(arg)?;
                    let definite = sign
                        .lower
                        .as_ref()
                        .is_some_and(|term| term.coefficient.is_positive());
                    let value = match (sign.sign, definite) {
                        | (Sign::Zero, _) => Rational::new(1.into(), 2.into()),
                        | (Sign::Nonnegative, true) => Rational::one(),
                        | (Sign::Nonpositive, true) => Rational::zero(),
                        | _ if borel => {
                            return Some(Estimate::interval(Rational::zero(), Rational::one(), n));
                        },
                        | _ => return None,
                    };
                    Some(Estimate::interval(value.clone(), value, n))
                },
                | (Op::Sin | Op::Cos | Op::Atan, [arg]) => {
                    compare(arg)?;
                    let bound = if *op == Op::Atan {
                        Rational::from_integer(2.into())
                    } else {
                        Rational::one()
                    };
                    Some(Estimate::interval(-&bound, bound, n))
                },
                | _ => None,
            }
        },
        | _ => None,
    }
}

fn exponential(
    argument: &AnalyticExpr,
    estimate: Estimate,
    parts: &[Part],
) -> Option<Estimate> {
    let n = parts.len();
    let constant_bound = |q: &Rational| {
        let exponent = q.abs().ceil().to_integer().to_i32()?;
        (exponent <= 256).then(|| Rational::from_integer(3.into()).pow(exponent))
    };
    if let Some((a, b)) = &estimate.finite {
        let upper = constant_bound(b)?;
        let lower = constant_bound(a)?.recip();
        return Some(Estimate::interval(lower, upper, n));
    }
    if let Some((constant, coefficients)) = affine(argument, n) {
        let mut upper = constant.clone();
        let mut lower = constant;
        let mut rates = vec![Rational::zero(); n];
        for (index, (coordinate, coeff)) in parts.iter().zip(coefficients).enumerate() {
            match coordinate {
                | Part::Tail { negative, .. } => {
                    rates[index] = if *negative { -coeff } else { coeff };
                },
                | Part::Core {
                    lower: lo, upper: hi, ..
                } => {
                    let a = &coeff * lo;
                    let b = coeff * hi;
                    lower += a.clone().min(b.clone());
                    upper += a.max(b);
                },
            }
        }
        let mut lo = Term::constant(constant_bound(&lower)?.recip(), n);
        let mut hi = Term::constant(constant_bound(&upper)?, n);
        lo.rates.clone_from(&rates);
        hi.rates = rates;
        return Some(Estimate {
            upper: Some(vec![hi]),
            lower: Some(lo),
            sign: Sign::Nonnegative,
            finite: None,
        });
    }
    let used = estimate.lower.as_ref().filter(|term| {
        term.powers.iter().all(|p| !p.is_negative()) && term.rates.iter().all(|r| !r.is_negative())
    });
    if let Some(term) = used {
        let growing: Vec<_> = term
            .powers
            .iter()
            .enumerate()
            .filter(|(_, p)| **p >= Rational::one())
            .map(|(i, _)| i)
            .collect();
        if !growing.is_empty() {
            // Every included t_i is bounded above by the lower product
            // divided by its coefficient, since all other factors >=1.
            let mut bound = Term::constant(Rational::one(), n);
            let rate = &term.coefficient / Rational::from_integer(growing.len().into());
            match estimate.sign {
                | Sign::Nonpositive => {
                    for i in growing {
                        bound.rates[i] = -&rate;
                    }
                    return Some(Estimate {
                        upper: Some(vec![bound]),
                        lower: None,
                        sign: Sign::Nonnegative,
                        finite: None,
                    });
                },
                | Sign::Nonnegative => {
                    for i in growing {
                        bound.rates[i] = rate.clone();
                    }
                    return Some(Estimate {
                        upper: None,
                        lower: Some(bound),
                        sign: Sign::Nonnegative,
                        finite: None,
                    });
                },
                | _ => {},
            }
        }
    }
    if let Some(bounds) = estimate.upper
        && bounds.iter().all(|term| {
            term.powers.iter().all(|p| !p.is_positive())
                && term.rates.iter().all(|r| !r.is_positive())
        })
    {
        let magnitude: Rational = bounds.iter().map(|t| &t.coefficient).sum();
        let c = constant_bound(&magnitude)?;
        return Some(Estimate::interval(c.recip(), c, n));
    }
    Some(Estimate {
        sign: Sign::Nonnegative,
        ..Estimate::unrestricted()
    })
}

pub(super) fn affine(
    expression: &AnalyticExpr,
    dimension: usize,
) -> Option<(Rational, Vec<Rational>)> {
    affine_using(expression, dimension, false)
}

/// A purely arithmetic affine expression whose source is defined on all
/// real coordinate values. Even bases of zeroth powers must be total.
pub(in super::super) fn total_affine(
    expression: &AnalyticExpr,
    dimension: usize,
) -> Option<(Rational, Vec<Rational>)> {
    affine_using(expression, dimension, true)
}

fn affine_using(
    expression: &AnalyticExpr,
    dimension: usize,
    total: bool,
) -> Option<(Rational, Vec<Rational>)> {
    let recurse = |argument: &AnalyticExpr| affine_using(argument, dimension, total);
    let zero = || vec![Rational::zero(); dimension];
    let sum = |(a, mut a_vars): (Rational, Vec<Rational>),
               (b, b_vars): (Rational, Vec<Rational>),
               subtract| {
        for (slot, value) in a_vars.iter_mut().zip(b_vars) {
            if subtract {
                *slot -= value;
            } else {
                *slot += value;
            }
        }
        (if subtract { a - b } else { a + b }, a_vars)
    };
    let scale = |(constant, mut variables): (Rational, Vec<Rational>), factor: Rational| {
        for coefficient in &mut variables {
            *coefficient *= &factor;
        }
        (constant * factor, variables)
    };
    match expression {
        | AnalyticExpr::Rational(value) => Some((value.clone(), zero())),
        | AnalyticExpr::Coordinate(slot) => {
            let mut variables = zero();
            *variables.get_mut(*slot)? = Rational::one();
            Some((Rational::zero(), variables))
        },
        | AnalyticExpr::Primitive(operation, args) => {
            match (operation, args.as_slice()) {
                | (Op::Add, _) => {
                    args.iter()
                        .try_fold((Rational::zero(), zero()), |acc, arg| {
                            Some(sum(acc, recurse(arg)?, false))
                        })
                },
                | (Op::Subtract, [a, b]) => Some(sum(recurse(a)?, recurse(b)?, true)),
                | (Op::Negate, [a]) => Some(scale(recurse(a)?, -Rational::one())),
                | (Op::IntegerPower(0), [arg]) => {
                    if total {
                        recurse(arg)?;
                    }
                    Some((Rational::one(), zero()))
                },
                | (Op::IntegerPower(1), [a]) => recurse(a),
                | (Op::Multiply, _) => {
                    args.iter().try_fold((Rational::one(), zero()), |acc, arg| {
                        let term = recurse(arg)?;
                        if acc.1.iter().all(Zero::is_zero) {
                            Some(scale(term, acc.0))
                        } else if term.1.iter().all(Zero::is_zero) {
                            Some(scale(acc, term.0))
                        } else {
                            None
                        }
                    })
                },
                | (Op::Divide, [a, b]) => {
                    let (denominator, vars) = recurse(b)?;
                    if !denominator.is_zero() && vars.iter().all(Zero::is_zero) {
                        Some(scale(recurse(a)?, denominator.recip()))
                    } else {
                        None
                    }
                },
                | _ => None,
            }
        },
        | _ => None,
    }
}
