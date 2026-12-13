//! Exact univariate rational expressions with their original pole guards.

#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    reason = "coefficient indices are bounded by the checked polynomial degree"
)]

use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

use super::super::AnalyticExpr;
use super::super::AnalyticOperator as Op;
use super::super::Rational;

const MAX_POLYNOMIAL_DEGREE: usize = 48;
const MAX_GUARDS: usize = 96;
pub(super) type Polynomial = Vec<Rational>;

pub(super) struct Quotient {
    numerator: Polynomial,
    denominator: Polynomial,
    guards: Vec<Polynomial>,
}

impl Quotient {
    pub(super) fn parse(
        expression: &AnalyticExpr,
        slot: usize,
        reflect: bool,
    ) -> Option<Self> {
        let constant = |value: Rational| {
            if value.is_zero() {
                Vec::new()
            } else {
                vec![value]
            }
        };
        match expression {
            | AnalyticExpr::Rational(value) => Some(Self::polynomial(constant(value.clone()))),
            | AnalyticExpr::Coordinate(i) if *i == slot => {
                let sign = if reflect {
                    -Rational::one()
                } else {
                    Rational::one()
                };
                Some(Self::polynomial(vec![Rational::zero(), sign]))
            },
            | AnalyticExpr::Primitive(operation, arguments) => {
                match (operation, arguments.as_slice()) {
                    | (Op::Add, _) => {
                        arguments
                            .iter()
                            .try_fold(Self::polynomial(Vec::new()), |sum, term| {
                                sum.add(Self::parse(term, slot, reflect)?)
                            })
                    },
                    | (Op::Multiply, _) => {
                        arguments
                            .iter()
                            .try_fold(Self::polynomial(vec![Rational::one()]), |product, term| {
                                product.multiply(Self::parse(term, slot, reflect)?)
                            })
                    },
                    | (Op::Subtract, [left, right]) => {
                        Self::parse(left, slot, reflect)?
                            .add(Self::parse(right, slot, reflect)?.negated())
                    },
                    | (Op::Negate, [argument]) => {
                        Some(Self::parse(argument, slot, reflect)?.negated())
                    },
                    | (Op::Divide, [left, right]) => {
                        Self::parse(left, slot, reflect)?
                            .multiply(Self::parse(right, slot, reflect)?.inverse()?)
                    },
                    | (Op::IntegerPower(exponent), [argument]) => {
                        Self::parse(argument, slot, reflect)?.power(*exponent)
                    },
                    | _ => None,
                }
            },
            | _ => None,
        }
    }

    fn polynomial(numerator: Polynomial) -> Self {
        Self {
            numerator,
            denominator: vec![Rational::one()],
            guards: Vec::new(),
        }
    }

    fn add(
        mut self,
        other: Self,
    ) -> Option<Self> {
        let mut numerator = multiply(&self.numerator, &other.denominator)?;
        let right = multiply(&other.numerator, &self.denominator)?;
        numerator.resize(numerator.len().max(right.len()), Rational::zero());
        for (slot, c) in numerator.iter_mut().zip(right) {
            *slot += c;
        }
        trim(&mut numerator);
        self.numerator = numerator;
        self.denominator = multiply(&self.denominator, &other.denominator)?;
        self.guards.extend(other.guards);
        (self.guards.len() <= MAX_GUARDS).then_some(self)
    }

    fn multiply(
        mut self,
        other: Self,
    ) -> Option<Self> {
        self.numerator = multiply(&self.numerator, &other.numerator)?;
        self.denominator = multiply(&self.denominator, &other.denominator)?;
        self.guards.extend(other.guards);
        (self.guards.len() <= MAX_GUARDS).then_some(self)
    }

    fn negated(mut self) -> Self {
        for value in &mut self.numerator {
            *value = -value.clone();
        }
        self
    }

    fn inverse(mut self) -> Option<Self> {
        if self.numerator.is_empty() || self.guards.len() >= MAX_GUARDS {
            return None;
        }
        self.guards.push(self.numerator.clone());
        std::mem::swap(&mut self.numerator, &mut self.denominator);
        Some(self)
    }

    fn power(
        mut self,
        exponent: i32,
    ) -> Option<Self> {
        let power = exponent.unsigned_abs();
        if power > MAX_POLYNOMIAL_DEGREE as u32 {
            return None;
        }
        if exponent < 0 {
            self = self.inverse()?;
        }
        self.numerator = pow(&self.numerator, power)?;
        self.denominator = pow(&self.denominator, power)?;
        Some(self)
    }

    pub(super) fn source_polynomials(&self) -> impl Iterator<Item = &[Rational]> {
        [&self.numerator, &self.denominator]
            .into_iter()
            .chain(&self.guards)
            .map(Vec::as_slice)
    }

    pub(super) fn numerator(&self) -> &[Rational] {
        &self.numerator
    }

    pub(super) fn denominator(&self) -> &[Rational] {
        &self.denominator
    }

    pub(super) fn guards(&self) -> impl Iterator<Item = &[Rational]> {
        self.guards.iter().map(Vec::as_slice)
    }

    /// Removable poles are still checked against the concrete syntax.
    pub(super) fn regular_on(
        &self,
        lower: &Rational,
        upper: &Rational,
    ) -> bool {
        root_free(&self.denominator, lower, upper)
            && self.guards.iter().all(|p| root_free(p, lower, upper))
    }

    /// A finite interval bracket after establishing all original guards.
    pub(super) fn interval(
        &self,
        lower: &Rational,
        upper: &Rational,
    ) -> Option<(Rational, Rational)> {
        if !self.regular_on(lower, upper) {
            return None;
        }
        let separate_numerator =
            !self.numerator.is_empty() && root_free(&self.numerator, lower, upper);
        let mut pending = vec![(lower.clone(), upper.clone())];
        let mut total: Option<(Rational, Rational)> = None;
        let mut fuel = 128usize;
        while let Some((lo, hi)) = pending.pop() {
            fuel = fuel.checked_sub(1)?;
            let (a, b) = interval_evaluate(&self.numerator, &lo, &hi);
            let (c, d) = interval_evaluate(&self.denominator, &lo, &hi);
            let numerator_separated = !separate_numerator || a.is_positive() || b.is_negative();
            if numerator_separated && (c.is_positive() || d.is_negative()) {
                let [min, max] = products(&a, &b, &d.recip(), &c.recip());
                total = Some(match total {
                    | None => (min, max),
                    | Some((lo, hi)) => (lo.min(min), hi.max(max)),
                });
            } else {
                if lo == hi {
                    return None;
                }
                let mid = (&lo + &hi) / Rational::from_integer(2.into());
                pending.push((lo, mid.clone()));
                pending.push((mid, hi));
            }
        }
        total
    }

    pub(super) fn tail(
        &self,
        start: &Rational,
    ) -> Option<Leading> {
        let denominator = leading(&self.denominator, start)?;
        for guard in &self.guards {
            leading(guard, start)?;
        }
        if self.numerator.is_empty() {
            return Some(Leading::zero());
        }
        let numerator = leading(&self.numerator, start)?;
        Some(Leading {
            lower: &numerator.lower / &denominator.upper,
            upper: &numerator.upper / &denominator.lower,
            power: numerator.power - denominator.power,
            sign: numerator.sign * denominator.sign,
        })
    }

    /// The derivative of the logarithm of the magnitude on a pole-free
    /// interval where this expression also has no zero.
    pub(super) fn logarithmic_derivative(&self) -> Option<Self> {
        if self.numerator.is_empty() {
            return None;
        }
        let ratio = |polynomial: &[Rational]| {
            Self {
                numerator: derivative(polynomial),
                denominator: polynomial.to_vec(),
                guards: Vec::new(),
            }
        };
        ratio(&self.numerator).add(ratio(&self.denominator).negated())
    }

    pub(super) fn scaled(
        mut self,
        scalar: &Rational,
    ) -> Self {
        for coefficient in &mut self.numerator {
            *coefficient *= scalar;
        }
        trim(&mut self.numerator);
        self
    }

    pub(super) fn plus(
        self,
        other: Self,
    ) -> Option<Self> {
        self.add(other)
    }

    pub(super) fn derivative_sign_on_tail(
        &self,
        start: &Rational,
    ) -> Option<i8> {
        let value = self.tail(start)?;
        if value.sign == 0 {
            return Some(0);
        }
        let slope = self.logarithmic_derivative()?.tail(start)?.sign;
        Some(value.sign * slope)
    }

    /// Exact affine polynomial in the oriented tail coordinate.
    pub(super) fn affine(
        &self,
        start: &Rational,
    ) -> Option<(Rational, Rational)> {
        self.tail(start)?;
        // Polynomial long division detects expressions such as x²/x
        // without dropping the original syntax's nonzero guards.
        let (p, r) = divide(&self.numerator, &self.denominator)?;
        if !r.is_empty() || p.len() > 2 {
            return None;
        }
        Some((
            p.get(1).cloned().unwrap_or_else(Rational::zero),
            p.first().cloned().unwrap_or_else(Rational::zero),
        ))
    }
}

pub(super) struct Leading {
    pub(super) lower: Rational,
    pub(super) upper: Rational,
    pub(super) power: i32,
    pub(super) sign: i8,
}

impl Leading {
    fn zero() -> Self {
        Self {
            lower: Rational::zero(),
            upper: Rational::zero(),
            power: 0,
            sign: 0,
        }
    }
}

fn leading(
    p: &[Rational],
    start: &Rational,
) -> Option<Leading> {
    let (a, rest) = p.split_last()?;
    if a.is_zero() || start < &Rational::one() {
        return None;
    }
    let a_abs = a.abs();
    let other: Rational = rest.iter().map(Signed::abs).sum();
    // For t>=start>=1, the sum of lower powers is <= other*t^(d-1).
    let lower = &a_abs - (&other / start);
    if !lower.is_positive() {
        return None;
    }
    Some(Leading {
        lower,
        upper: a_abs + other,
        power: i32::try_from(rest.len()).ok()?,
        sign: if a.is_negative() { -1 } else { 1 },
    })
}

pub(super) fn multiply(
    a: &[Rational],
    b: &[Rational],
) -> Option<Polynomial> {
    if a.is_empty() || b.is_empty() {
        return Some(Vec::new());
    }
    let degree = (a.len() - 1).checked_add(b.len() - 1)?;
    if degree > MAX_POLYNOMIAL_DEGREE {
        return None;
    }
    let mut result = vec![Rational::zero(); degree + 1];
    for (i, c) in a.iter().enumerate() {
        for (slot, d) in result[i..].iter_mut().zip(b) {
            *slot += c * d;
        }
    }
    trim(&mut result);
    Some(result)
}

fn pow(
    p: &[Rational],
    mut exponent: u32,
) -> Option<Polynomial> {
    let mut power = p.to_vec();
    let mut result = vec![Rational::one()];
    while exponent != 0 {
        if exponent & 1 != 0 {
            result = multiply(&result, &power)?;
        }
        exponent >>= 1;
        if exponent != 0 {
            power = multiply(&power, &power)?;
        }
    }
    Some(result)
}

fn divide(
    a: &[Rational],
    b: &[Rational],
) -> Option<(Polynomial, Polynomial)> {
    let leading = b.last().filter(|value| !value.is_zero())?;
    let mut remainder = a.to_vec();
    let mut quotient = vec![Rational::zero(); a.len().saturating_add(1).saturating_sub(b.len())];
    while remainder.len() >= b.len() {
        let shift = remainder.len() - b.len();
        let scale = remainder.last()? / leading;
        for (slot, value) in remainder[shift..].iter_mut().zip(b) {
            *slot -= &scale * value;
        }
        quotient[shift] = scale;
        trim(&mut remainder);
    }
    trim(&mut quotient);
    Some((quotient, remainder))
}

fn trim(p: &mut Polynomial) {
    while p.last().is_some_and(Zero::is_zero) {
        p.pop();
    }
}

pub(super) fn evaluate(
    p: &[Rational],
    x: &Rational,
) -> Rational {
    p.iter()
        .rev()
        .fold(Rational::zero(), |sum, value| sum * x + value)
}

pub(super) fn derivative(p: &[Rational]) -> Polynomial {
    p.iter()
        .enumerate()
        .skip(1)
        .map(|(i, c)| c * Rational::from_integer(i.into()))
        .collect()
}

/// Proves that a reduced univariate polynomial has no zero on the
/// closed interval, including repeated roots and both endpoints.
pub fn root_free(
    p: &[Rational],
    lower: &Rational,
    upper: &Rational,
) -> bool {
    if lower > upper {
        return true;
    }
    if p.len() <= 1 {
        return p.first().is_some_and(|c| !c.is_zero());
    }
    !evaluate(p, lower).is_zero()
        && !evaluate(p, upper).is_zero()
        && Sturm::new(p).and_then(|sequence| sequence.count(lower, upper)) == Some(0)
}

/// The exact sign-variation sequence, for rational endpoints away from
/// roots of the input polynomial. Zero intermediate terms are skipped.
pub(super) struct Sturm(Vec<Polynomial>);

impl Sturm {
    pub(super) fn new(p: &[Rational]) -> Option<Self> {
        if p.is_empty() {
            return None;
        }
        let mut chain = vec![p.to_vec()];
        let derivative = derivative(p);
        if !derivative.is_empty() {
            chain.push(derivative);
        }
        while chain.len() >= 2 {
            let n = chain.len();
            let (_, remainder) = divide(&chain[n - 2], &chain[n - 1])?;
            if remainder.is_empty() {
                break;
            }
            chain.push(remainder.into_iter().map(|q| -q).collect());
        }
        Some(Self(chain))
    }

    pub(super) fn count(
        &self,
        lower: &Rational,
        upper: &Rational,
    ) -> Option<usize> {
        let variation = |coordinate| {
            if evaluate(self.0.first()?, coordinate).is_zero() {
                return None;
            }
            let signs: Vec<_> = self
                .0
                .iter()
                .filter_map(|p| {
                    let sign = evaluate(p, coordinate);
                    (!sign.is_zero()).then(|| sign.is_positive())
                })
                .collect();
            Some(signs.windows(2).filter(|pair| pair[0] != pair[1]).count())
        };
        variation(lower)?.checked_sub(variation(upper)?)
    }

    pub(super) fn polynomial(&self) -> &[Rational] {
        &self.0[0]
    }
}

pub(super) fn gcd(
    left: &[Rational],
    right: &[Rational],
) -> Option<Polynomial> {
    let (mut a, mut b) = (left.to_vec(), right.to_vec());
    while !b.is_empty() {
        let (_, remainder) = divide(&a, &b)?;
        (a, b) = (b, remainder);
    }
    let leading = a.last()?.clone();
    for value in &mut a {
        *value /= &leading;
    }
    Some(a)
}

pub(super) fn exact_divide(
    left: &[Rational],
    right: &[Rational],
) -> Option<Polynomial> {
    let (quotient, remainder) = divide(left, right)?;
    remainder.is_empty().then_some(quotient)
}

pub(super) fn products(
    a: &Rational,
    b: &Rational,
    c: &Rational,
    d: &Rational,
) -> [Rational; 2] {
    let mut candidates = [a * c, a * d, b * c, b * d];
    candidates.sort_unstable();
    [candidates[0].clone(), candidates[3].clone()]
}

pub(super) fn interval_evaluate(
    p: &[Rational],
    lower: &Rational,
    upper: &Rational,
) -> (Rational, Rational) {
    p.iter()
        .rev()
        .fold((Rational::zero(), Rational::zero()), |(lo, hi), c| {
            let [a, b] = products(&lo, &hi, lower, upper);
            (a + c, b + c)
        })
}
