//! Rational functions of one primitive over a finite algebraic field.
//! The coefficient field uses reduced rational functions of x directly.
//! Incomplete arithmetic aborts the caller before a mathematical decision.

use std::cell::Cell;
use std::fmt;
use std::ptr;

use super::super::constant_residue::PolynomialLog;
use super::super::elem::Coeff;
use super::super::tower::Tower;
use super::super::tower_rde;
use super::Element;
use super::Extension;
use super::Q;
use super::poly;
use crate::rules::calculus::algebraic_field::Frac;

const MAX_GENERATOR_DEGREE: usize = 96;
const MAX_PRODUCTS: usize = 8192;
const MAX_RATIONAL_DEGREE: usize = 192;
const MAX_COEFFICIENT_BITS: u64 = 8192;

/// Bounded arithmetic directly in Q(x), omitting the flattening and
/// tower-conversion cost of Elem for every power-basis operation.
#[derive(Clone, Debug, PartialEq)]
struct Rational(Option<Frac>);

impl Rational {
    fn from_fraction(frac: Frac) -> Self {
        let bounded = frac.num.len().max(frac.den.len()) <= MAX_RATIONAL_DEGREE + 1
            && frac.num.iter().chain(&frac.den).all(|value| {
                value.numer().bits().max(value.denom().bits()) <= MAX_COEFFICIENT_BITS
            });
        Self(bounded.then_some(frac))
    }

    fn from_result(frac: Option<Frac>) -> Self {
        frac.map_or(Self(None), Self::from_fraction)
    }

    fn differential(&self) -> Self {
        Self::from_result(self.0.as_ref().and_then(Frac::derivative))
    }
}

impl Coeff for Rational {
    fn zero() -> Self {
        Self(Some(Frac::zero()))
    }

    fn one() -> Self {
        Self::from_q(&Q::one())
    }

    fn is_zero(&self) -> bool {
        self.0.as_ref().is_some_and(Frac::is_zero)
    }

    fn is_one(&self) -> bool {
        self.as_q().is_some_and(|q| q.is_one())
    }

    fn add(
        &self,
        rhs: &Self,
    ) -> Self {
        Self::from_result(
            self.0
                .as_ref()
                .zip(rhs.0.as_ref())
                .and_then(|(a, b)| a.add(b)),
        )
    }

    fn neg(&self) -> Self {
        Self(self.0.as_ref().map(Frac::neg))
    }

    fn mul(
        &self,
        rhs: &Self,
    ) -> Self {
        Self::from_result(
            self.0
                .as_ref()
                .zip(rhs.0.as_ref())
                .and_then(|(a, b)| a.mul(b)),
        )
    }

    fn inv(&self) -> Option<Self> {
        let frac = self.0.as_ref()?;
        let inverse = Self::from_fraction(Frac::new(&frac.den, &frac.num)?);
        inverse.0.is_some().then_some(inverse)
    }

    fn pow_i(
        &self,
        power: i64,
    ) -> Option<Self> {
        let base = if power < 0 {
            self.inv()?
        } else {
            self.clone()
        };
        let answer = power_coeff(&base, power.unsigned_abs());
        answer.0.is_some().then_some(answer)
    }

    fn from_q(value: &Q) -> Self {
        Self::from_fraction(Frac::constant(value.clone()))
    }

    fn as_q(&self) -> Option<Q> {
        match (
            self.0.as_ref()?.num.as_slice(),
            self.0.as_ref()?.den.as_slice(),
        ) {
            | ([], _) => Some(Q::zero()),
            | ([value], [_]) => Some(value.clone()),
            | _ => None,
        }
    }

    fn deriv(
        &self,
        _: &Tower,
    ) -> Self {
        self.differential()
    }
}

fn power_coeff<F: Coeff>(
    base: &F,
    mut remaining: u64,
) -> F {
    let mut result = F::one();
    let mut base = base.clone();
    while remaining != 0 {
        if remaining & 1 != 0 {
            result = result.mul(&base);
        }
        remaining >>= 1;
        if remaining != 0 {
            base = base.mul(&base);
        }
    }
    result
}

fn valid(coordinates: &[Rational]) -> bool {
    coordinates
        .iter()
        .all(|coefficient| coefficient.0.is_some())
}

fn coordinates(element: &[super::Elem]) -> Option<Vec<Rational>> {
    let converted = element
        .iter()
        .map(|coefficient| tower_rde::as_fraction(coefficient).map(Rational::from_fraction))
        .collect::<Option<Vec<_>>>()?;
    valid(&converted).then_some(converted)
}

pub(super) struct Field {
    modulus: Vec<Rational>,
    d_generator: Vec<Rational>,
    fuel: Cell<usize>,
    failed: Cell<bool>,
}

impl Field {
    pub(super) fn new(extension: &Extension<'_>) -> Option<Self> {
        Some(Self {
            modulus: coordinates(&extension.modulus)?,
            d_generator: coordinates(&extension.d_generator.0)?,
            fuel: Cell::new(MAX_PRODUCTS),
            failed: Cell::new(false),
        })
    }

    pub(super) fn constant(
        &self,
        element: &Element,
    ) -> Algebraic<'_> {
        Algebraic {
            field: Some(self),
            value: self.checked(coordinates(&element.0)),
        }
    }

    fn checked(
        &self,
        result: Option<Vec<Rational>>,
    ) -> Option<Vec<Rational>> {
        let result = result.filter(|value| valid(value));
        if result.is_none() {
            self.failed.set(true);
        }
        result
    }

    fn work(
        &self,
        compute: impl FnOnce() -> Option<Vec<Rational>>,
    ) -> Option<Vec<Rational>> {
        self.checked((|| {
            let next = self.fuel.get().checked_sub(1)?;
            self.fuel.set(next);
            if next % 32 == 0 {
                crate::cancellation::checkpoint().ok()?;
            }
            compute()
        })())
    }

    fn reduce(
        &self,
        polynomial: Vec<Rational>,
    ) -> Option<Vec<Rational>> {
        if !valid(&polynomial) {
            return None;
        }
        if polynomial.len() < self.modulus.len() {
            return Some(poly::trim(polynomial));
        }
        Some(poly::divrem(&polynomial, &self.modulus)?.1)
    }
}

#[derive(Clone)]
pub(super) struct Algebraic<'f> {
    field: Option<&'f Field>,
    value: Option<Vec<Rational>>,
}

impl fmt::Debug for Algebraic<'_> {
    fn fmt(
        &self,
        f: &mut fmt::Formatter<'_>,
    ) -> fmt::Result {
        self.value.fmt(f)
    }
}

impl PartialEq for Algebraic<'_> {
    fn eq(
        &self,
        other: &Self,
    ) -> bool {
        compatible(self.field, other.field).is_ok()
            && matches!((&self.value,&other.value),(Some(a),Some(b)) if a == b)
    }
}

struct IncompatibleFields;

fn compatible<'f>(
    a: Option<&'f Field>,
    b: Option<&'f Field>,
) -> Result<Option<&'f Field>, IncompatibleFields> {
    if let (Some(a), Some(b)) = (a, b)
        && !ptr::eq(a, b)
    {
        return Err(IncompatibleFields);
    }
    Ok(a.or(b))
}

impl Algebraic<'_> {
    pub(super) fn element(self) -> Option<Element> {
        let converted = self
            .value?
            .iter()
            .map(|coefficient| tower_rde::from_fraction(coefficient.0.clone()?))
            .collect::<Option<Vec<_>>>()?;
        Some(Element(poly::trim(converted)))
    }

    fn valid(&self) -> bool {
        self.value.as_ref().is_some_and(|value| valid(value))
    }

    pub(super) fn differential(&self) -> Self {
        let value = self.value.as_ref().and_then(|value| {
            self.field.map_or_else(
                || Some(Vec::new()),
                |field| {
                    field.work(|| {
                        let direct = value.iter().map(Rational::differential).collect();
                        let tail = poly::mul(&poly::formal_derivative(value), &field.d_generator);
                        Some(poly::add(&field.reduce(direct)?, &field.reduce(tail)?))
                    })
                },
            )
        });
        Self {
            field: self.field,
            value,
        }
    }
}

impl Coeff for Algebraic<'_> {
    fn zero() -> Self {
        Self {
            field: None,
            value: Some(Vec::new()),
        }
    }

    fn one() -> Self {
        Self::from_q(&Q::one())
    }

    fn is_zero(&self) -> bool {
        self.value.as_ref().is_some_and(Vec::is_empty)
    }

    fn is_one(&self) -> bool {
        self.as_q().is_some_and(|q| q.is_one())
    }

    fn add(
        &self,
        other: &Self,
    ) -> Self {
        let field = compatible(self.field, other.field).ok();
        let value = field.and_then(|field| {
            let result = Some(poly::add(self.value.as_ref()?, other.value.as_ref()?));
            if let Some(field) = field {
                field.checked(result)
            } else {
                result.filter(|result| valid(result))
            }
        });
        Self {
            field: field.flatten(),
            value,
        }
    }

    fn neg(&self) -> Self {
        Self {
            field: self.field,
            value: self.value.as_ref().map(|value| poly::neg(value)),
        }
    }

    fn mul(
        &self,
        other: &Self,
    ) -> Self {
        let field = compatible(self.field, other.field).ok();
        let value = field.and_then(|field| {
            let a = self.value.as_ref()?;
            let b = other.value.as_ref()?;
            field.map_or_else(
                || {
                    let value = poly::mul(a, b);
                    valid(&value).then_some(value)
                },
                |field| field.work(|| field.reduce(poly::mul(a, b))),
            )
        });
        Self {
            field: field.flatten(),
            value,
        }
    }

    fn inv(&self) -> Option<Self> {
        let value = self.value.as_ref()?;
        let inverse = if let [coefficient] = value.as_slice() {
            vec![coefficient.inv()?]
        } else {
            let field = self.field?;
            field.work(|| poly::inverse_mod(value, &field.modulus))?
        };
        Some(Self {
            field: self.field,
            value: Some(inverse),
        })
    }

    fn pow_i(
        &self,
        power: i64,
    ) -> Option<Self> {
        let base = if power < 0 {
            self.inv()?
        } else {
            self.clone()
        };
        let result = power_coeff(&base, power.unsigned_abs());
        result.valid().then_some(result)
    }

    fn from_q(value: &Q) -> Self {
        Self {
            field: None,
            value: Some(poly::trim(vec![Rational::from_q(value)])),
        }
    }

    fn as_q(&self) -> Option<Q> {
        match self.value.as_ref()?.as_slice() {
            | [] => Some(Q::zero()),
            | [value] => value.as_q(),
            | _ => None,
        }
    }

    fn deriv(
        &self,
        _: &Tower,
    ) -> Self {
        self.differential()
    }
}

type Polynomial<'f> = Vec<Algebraic<'f>>;

#[derive(Clone)]
pub(super) struct Fraction<'f> {
    pub numerator: Polynomial<'f>,
    pub denominator: Polynomial<'f>,
}

impl<'f> Fraction<'f> {
    pub(super) fn constant(value: Algebraic<'f>) -> Self {
        Self {
            numerator: poly::trim(vec![value]),
            denominator: vec![Algebraic::one()],
        }
    }

    pub(super) fn generator() -> Self {
        Self {
            numerator: vec![Algebraic::zero(), Algebraic::one()],
            denominator: vec![Algebraic::one()],
        }
    }

    pub(super) fn new(
        numerator: Polynomial<'f>,
        denominator: Polynomial<'f>,
    ) -> Option<Self> {
        let numerator = poly::trim(numerator);
        let denominator = poly::trim(denominator);
        if numerator.len().max(denominator.len()).saturating_sub(1) > MAX_GENERATOR_DEGREE
            || numerator.iter().chain(&denominator).any(|c| !c.valid())
        {
            return None;
        }
        if denominator.is_empty() {
            return None;
        }
        if numerator.is_empty() {
            return Some(Self::constant(Algebraic::zero()));
        }
        if denominator.as_slice() == [Algebraic::one()] {
            return Some(Self {
                numerator,
                denominator,
            });
        }
        let gcd = poly::checked_gcd(&numerator, &denominator)?;
        let numerator = poly::exact_div(&numerator, &gcd)?;
        let denominator = poly::exact_div(&denominator, &gcd)?;
        let inverse = denominator.last()?.inv()?;
        Self::from_coprime(
            poly::scale(&numerator, &inverse),
            poly::scale(&denominator, &inverse),
        )
    }

    fn from_coprime(
        numerator: Polynomial<'f>,
        denominator: Polynomial<'f>,
    ) -> Option<Self> {
        (numerator.len().max(denominator.len()) <= MAX_GENERATOR_DEGREE + 1
            && denominator.last().is_some_and(Coeff::is_one)
            && numerator.iter().chain(&denominator).all(Algebraic::valid))
        .then_some(Self {
            numerator,
            denominator,
        })
    }

    pub(super) fn add(
        &self,
        rhs: &Self,
    ) -> Option<Self> {
        self.combine(rhs, poly::add)
    }

    pub(super) fn sub(
        &self,
        rhs: &Self,
    ) -> Option<Self> {
        self.combine(rhs, poly::sub)
    }

    fn combine(
        &self,
        rhs: &Self,
        combined: impl FnOnce(&[Algebraic<'f>], &[Algebraic<'f>]) -> Polynomial<'f>,
    ) -> Option<Self> {
        if self.denominator == rhs.denominator {
            return Self::new(
                combined(&self.numerator, &rhs.numerator),
                self.denominator.clone(),
            );
        }
        let shared = poly::checked_gcd(&self.denominator, &rhs.denominator)?;
        let left = poly::exact_div(&self.denominator, &shared)?;
        let right = poly::exact_div(&rhs.denominator, &shared)?;
        let numerator = combined(
            &poly::mul(&self.numerator, &right),
            &poly::mul(&rhs.numerator, &left),
        );
        if numerator.is_empty() {
            return Some(Self::constant(Algebraic::zero()));
        }
        // Each exclusive factor of a denominator is coprime to the
        // merged numerator. Only the shared factor can still cancel.
        let cancellation = poly::checked_gcd(&numerator, &shared)?;
        Self::from_coprime(
            poly::exact_div(&numerator, &cancellation)?,
            poly::mul(&poly::exact_div(&self.denominator, &cancellation)?, &right),
        )
    }

    pub(super) fn mul(
        &self,
        rhs: &Self,
    ) -> Option<Self> {
        if self.numerator.is_empty() || rhs.numerator.is_empty() {
            return Some(Self::constant(Algebraic::zero()));
        }
        let left = poly::checked_gcd(&self.numerator, &rhs.denominator)?;
        let right = poly::checked_gcd(&rhs.numerator, &self.denominator)?;
        Self::from_coprime(
            poly::mul(
                &poly::exact_div(&self.numerator, &left)?,
                &poly::exact_div(&rhs.numerator, &right)?,
            ),
            poly::mul(
                &poly::exact_div(&self.denominator, &right)?,
                &poly::exact_div(&rhs.denominator, &left)?,
            ),
        )
    }

    pub(super) fn power(
        self,
        power: i64,
    ) -> Option<Self> {
        let mut base = if power < 0 {
            Self::new(self.denominator, self.numerator)?
        } else {
            self
        };
        let mut remaining = power.unsigned_abs();
        let mut result = Self::constant(Algebraic::one());
        while remaining != 0 {
            if remaining & 1 == 1 {
                result = result.mul(&base)?;
            }
            remaining >>= 1;
            if remaining != 0 {
                base = base.mul(&base)?;
            }
        }
        Some(result)
    }

    pub(super) fn differential(
        &self,
        rate: &Algebraic<'f>,
    ) -> Option<Self> {
        let n = derivative(&self.numerator, rate);
        if self.denominator.as_slice() == [Algebraic::one()] {
            return Self::new(n, self.denominator.clone());
        }
        let d = derivative(&self.denominator, rate);
        let repeated = poly::checked_gcd(
            &self.denominator,
            &poly::formal_derivative(&self.denominator),
        )?;
        let den_reduced = poly::exact_div(&self.denominator, &repeated)?;
        let d_reduced = poly::exact_div(&d, &repeated)?;
        Self::new(
            poly::sub(
                &poly::mul(&n, &den_reduced),
                &poly::mul(&self.numerator, &d_reduced),
            ),
            poly::mul(&self.denominator, &den_reduced),
        )
    }
}

pub(super) fn derivative<'f>(
    polynomial: &[Algebraic<'f>],
    rate: &Algebraic<'f>,
) -> Polynomial<'f> {
    let coefficients = polynomial
        .iter()
        .map(Algebraic::differential)
        .collect::<Vec<_>>();
    poly::add(
        &coefficients,
        &poly::scale(&poly::formal_derivative(polynomial), rate),
    )
}

pub(super) enum Reduction<'f> {
    Elementary {
        rational: Fraction<'f>,
        logarithms: Vec<(Algebraic<'f>, Polynomial<'f>)>,
        algebraic_logs: Vec<PolynomialLog<Algebraic<'f>>>,
        polynomial: Polynomial<'f>,
    },
    NonconstantResidue,
}

impl<'f> Fraction<'f> {
    /// For an independent primitive, finite places are all normal. At a
    /// factor V of maximal multiplicity m of d = U V^m, subtract the
    /// derivative of B/V^(m-1), with (1-m) U (DV) B = n modulo V.
    fn hermite(
        &self,
        rate: &Algebraic<'f>,
        multiplier: Option<&Self>,
    ) -> Option<(Self, Self)> {
        let mut current = Self {
            numerator: self.numerator.clone(),
            denominator: self.denominator.clone(),
        };
        let mut primitive = Self::constant(Algebraic::zero());
        loop {
            let degree = poly::degree(&current.denominator)?;
            if degree == 0 {
                return Some((primitive, current));
            }
            let mut factor = current.denominator.clone();
            let mut multiplicity = 1;
            loop {
                let smaller = poly::checked_gcd(&factor, &poly::formal_derivative(&factor))?;
                if poly::degree(&smaller)? == 0 {
                    break;
                }
                factor = smaller;
                multiplicity += 1;
            }
            if multiplicity == 1 {
                return Some((primitive, current));
            }
            let mut power = vec![Algebraic::one()];
            for _ in 1..multiplicity {
                power = poly::mul(&power, &factor);
            }
            let cofactor = poly::exact_div(&current.denominator, &poly::mul(&power, &factor))?;
            let weight = Algebraic::from_q(&Q::from_integer((1 - i64::from(multiplicity)).into()));
            let divisor = poly::scale(&poly::mul(&cofactor, &derivative(&factor, rate)), &weight);
            let inverse = poly::inverse_mod(&divisor, &factor)?;
            let numerator = poly::divrem(&poly::mul(&current.numerator, &inverse), &factor)?.1;
            let term = Self::new(numerator, power)?;
            let differential = term.connection(rate, multiplier)?;
            current = current.sub(&differential)?;
            primitive = primitive.add(&term)?;
            if poly::degree(&current.denominator)? >= degree {
                return None;
            }
        }
    }

    fn connection(
        &self,
        rate: &Algebraic<'f>,
        multiplier: Option<&Self>,
    ) -> Option<Self> {
        let derivative = self.differential(rate)?;
        if let Some(multiplier) = multiplier {
            derivative.add(&self.mul(multiplier)?)
        } else {
            Some(derivative)
        }
    }

    /// The nonzero Laurent modes of an upper exponential with a phase
    /// derivative of positive degree in the primitive. The multiplier is
    /// polynomial, so it cannot change the high Laurent term at a finite
    /// normal pole. At infinity its leading term dominates D.
    pub(super) fn solve_exponential_mode(
        &self,
        multiplier: &Self,
        rate: &Algebraic<'f>,
    ) -> super::super::CheckedSearch<Self> {
        let degree = poly::degree(&multiplier.numerator)?;
        if multiplier.denominator.as_slice() != [Algebraic::one()] || degree == 0 {
            return None;
        }
        let (rational, remainder) = self.hermite(rate, Some(multiplier))?;
        let verified = |primitive: &Self, residue: &Self| {
            let check = primitive.connection(rate, Some(multiplier))?.add(residue)?;
            Some(!rate.field?.failed.get() && self.sub(&check)?.numerator.is_empty())
        };
        if remainder.denominator.len() > 1 {
            // A reduced simple pole cannot come from an exact mode:
            // a pole of a rational primitive would differentiate to
            // order at least two at its normal place.
            let square_free = poly::checked_gcd(
                &remainder.denominator,
                &poly::formal_derivative(&remainder.denominator),
            )?;
            return (square_free == [Algebraic::one()] && verified(&rational, &remainder)?)
                .then_some(None);
        }
        let inverse = multiplier.numerator.last()?.inv()?;
        let mut remainder = remainder.numerator;
        let mut answer = Vec::new();
        loop {
            let Some(top) = poly::degree(&remainder) else {
                let candidate = rational.add(&Self::new(answer, vec![Algebraic::one()])?)?;
                let zero = Self::constant(Algebraic::zero());
                return verified(&candidate, &zero)?.then_some(Some(candidate));
            };
            let Some(power) = top.checked_sub(degree) else {
                let primitive = rational.add(&Self::new(answer, vec![Algebraic::one()])?)?;
                let residue = Self::new(remainder, vec![Algebraic::one()])?;
                return verified(&primitive, &residue)?.then_some(None);
            };
            let coefficient = remainder.last()?.mul(&inverse);
            let mut term = vec![Algebraic::zero(); power];
            term.push(coefficient);
            let next = poly::add(
                &derivative(&term, rate),
                &poly::mul(&term, &multiplier.numerator),
            );
            remainder = poly::sub(&remainder, &next);
            answer = poly::add(&answer, &term);
            if rate.field?.failed.get()
                || poly::degree(&remainder).is_some_and(|degree| degree >= top)
            {
                return None;
            }
        }
    }

    /// RDE for a rational phase with a finite pole. At a pole of phi
    /// of order k, D(phi) has order k+1, so a pole of the unknown can
    /// only have order m-k-1 if the right-hand side has order m.
    /// Elsewhere the usual normal derivative gives the bound m-1.
    pub(super) fn solve_rational_phase_mode(
        &self,
        phase: &Self,
        multiplier: &Self,
        rate: &Algebraic<'f>,
        extension: &Extension<'_>,
    ) -> super::super::CheckedSearch<Self> {
        if self.numerator.is_empty() {
            return Some(Some(self.clone()));
        }
        if phase.denominator.len() <= 1 {
            return None;
        }
        let repeated = poly::checked_gcd(
            &self.denominator,
            &poly::formal_derivative(&self.denominator),
        )?;
        let shared = poly::checked_gcd(&repeated, &phase.denominator)?;
        let denominator = poly::exact_div(&repeated, &shared)?;
        let h = Self::new(denominator.clone(), vec![Algebraic::one()])?;
        let logarithmic = Self::new(derivative(&denominator, rate), denominator.clone())?;
        let a = multiplier.sub(&logarithmic)?;
        let b = self.mul(&h)?;
        let degree = |value: &Self| {
            let numerator = i64::try_from(poly::degree(&value.numerator)?).ok()?;
            let denominator = i64::try_from(poly::degree(&value.denominator)?).ok()?;
            numerator.checked_sub(denominator)
        };
        let a_degree = degree(&a)?;
        let b_degree = degree(&b)?;
        let h_degree = i64::try_from(poly::degree(&denominator)?).ok()?;
        // If a's polynomial part is nonconstant it dominates Dv.
        // Otherwise a possible homogeneous leading coefficient can
        // be gauged out. The next coefficient of a is
        // D(phi[-1]-h[next]) - deg(h)*D(U); hence degree n>deg(b)+1
        // can only resonate when n=deg(h), by independence of U.
        let bound = if a_degree > 0 {
            b_degree.checked_sub(a_degree)?
        } else {
            b_degree.checked_add(1)?.max(h_degree)
        };
        if rate.field?.failed.get() {
            return None;
        }
        if bound < 0 {
            return Some(None);
        }
        let width = usize::try_from(bound).ok()?.checked_add(1)?;
        let rank = poly::degree(&extension.modulus)?;
        if width.checked_mul(rank)? > super::linear_rde::MAX_DIMENSION {
            return None;
        }
        let shared = poly::checked_gcd(&a.denominator, &b.denominator)?;
        let a_shift = poly::exact_div(&b.denominator, &shared)?;
        let b_shift = poly::exact_div(&a.denominator, &shared)?;
        let common = poly::mul(&a.denominator, &a_shift);
        let a_numerator = poly::mul(&a.numerator, &a_shift);
        let b_numerator = poly::mul(&b.numerator, &b_shift);
        let (b_quotient, b_remainder) = poly::divrem(&b_numerator, &common)?;
        let mut quotients = Vec::new();
        let mut remainders = Vec::new();
        for column in 0..width {
            let mut shifted = vec![Algebraic::zero(); column];
            shifted.extend_from_slice(&a_numerator);
            let (quotient, remainder) = poly::divrem(&shifted, &common)?;
            quotients.push(quotient);
            remainders.push(remainder);
        }
        let coefficient = |polynomial: &Polynomial<'f>, index| {
            polynomial
                .get(index)
                .cloned()
                .unwrap_or_else(Algebraic::zero)
        };
        let mut matrix = Vec::new();
        let mut target = Vec::new();
        for row in 0..width {
            let mut coefficients = quotients
                .iter()
                .map(|column| coefficient(column, row).neg())
                .collect::<Vec<_>>();
            if let Some(next) = coefficients.get_mut(row + 1) {
                let scale = Algebraic::from_q(&Q::from_integer((row + 1).into()));
                *next = next.sub(&rate.mul(&scale));
            }
            matrix.push(
                coefficients
                    .into_iter()
                    .map(Algebraic::element)
                    .collect::<Option<Vec<_>>>()?,
            );
            target.push(coefficient(&b_quotient, row).element()?);
        }
        // Polynomial division by the monic common denominator yields
        // differential rows and simultaneous algebraic remainder rows.
        // Quotient coefficients above the unknown's degree are purely
        // algebraic too, since the total derivative never reaches them.
        let mut constraints = Vec::new();
        let mut append_constraints = |columns: &[Polynomial<'f>], rhs: &Polynomial<'f>, start| {
            let end = columns
                .iter()
                .map(Vec::len)
                .max()
                .unwrap_or(0)
                .max(rhs.len());
            for index in start..end {
                let row = columns
                    .iter()
                    .map(|column| coefficient(column, index).element())
                    .collect::<Option<Vec<_>>>()?;
                constraints.push((row, coefficient(rhs, index).element()?));
            }
            Some(())
        };
        append_constraints(&quotients, &b_quotient, width)?;
        append_constraints(&remainders, &b_remainder, 0)?;
        if rate.field?.failed.get() {
            return None;
        }
        let Some(numerator) = extension
            .coupled_connection(&matrix, &target, &constraints)
            .ok()?
        else {
            return Some(None);
        };
        let field = rate.field?;
        let numerator = numerator
            .into_iter()
            .map(|coefficient| field.constant(&coefficient))
            .collect();
        let candidate = Self::new(numerator, denominator)?;
        let checked = candidate.connection(rate, Some(multiplier))?;
        (!field.failed.get() && self.sub(&checked)?.numerator.is_empty()).then_some(Some(candidate))
    }

    pub(super) fn reduce(
        &self,
        rate: &Algebraic<'f>,
    ) -> Option<Reduction<'f>> {
        let (rational, reduced) = self.hermite(rate, None)?;
        if !self
            .sub(&rational.differential(rate)?)?
            .sub(&reduced)?
            .numerator
            .is_empty()
        {
            return None;
        }
        let denominator = reduced.denominator.clone();
        if denominator.len() == 1 {
            return Some(Reduction::Elementary {
                rational,
                logarithms: Vec::new(),
                algebraic_logs: Vec::new(),
                polynomial: reduced.numerator,
            });
        }
        let dden = derivative(&denominator, rate);
        let one = [Algebraic::one()];
        if poly::checked_gcd(&denominator, &poly::formal_derivative(&denominator))? != one {
            return None;
        }
        let inverse = poly::inverse_mod(&dden, &denominator)?;
        if poly::divrem(&poly::mul(&inverse, &dden), &denominator)?.1 != one {
            return None;
        }
        let residues = poly::divrem(&poly::mul(&reduced.numerator, &inverse), &denominator)?.1;
        if residues.iter().any(|coefficient| !coefficient.valid()) {
            return None;
        }
        let minimal = poly::residue_minimal_polynomial(&residues, &denominator, 24)?;
        let slopes = minimal
            .iter()
            .map(Algebraic::differential)
            .collect::<Vec<_>>();
        if rate.field?.failed.get() || slopes.iter().any(|coefficient| !coefficient.valid()) {
            return None;
        }
        // The incremental power basis contradicts constancy exactly
        // when a coefficient of the monic minimal polynomial varies.
        if slopes.iter().any(|coefficient| !coefficient.is_zero()) {
            return Some(Reduction::NonconstantResidue);
        }
        let mut roots = Vec::new();
        let mut logs = Vec::new();
        let mut reduced = reduced;
        if let [negative, leading] = minimal.as_slice()
            && leading.is_one()
        {
            // The common value may belong to the declared number field.
            roots.push(negative.neg());
        } else {
            let rational = minimal
                .iter()
                .map(Coeff::as_q)
                .collect::<Option<Vec<_>>>()?;
            let factors = crate::rules::poly::univariate::factor_checked(&rational)?.1;
            for (factor, _) in factors {
                if let [constant, linear] = factor.as_slice() {
                    roots.push(Algebraic::from_q(&Q::new(-constant, linear.clone())));
                } else {
                    let (logarithm, numerator) =
                        PolynomialLog::from_normal(factor, &denominator, &residues, |p| {
                            derivative(p, rate)
                        })?;
                    reduced = reduced.sub(&Self::new(numerator, denominator.clone())?)?;
                    logs.push(logarithm);
                }
            }
        }
        let mut logarithms = Vec::new();
        let mut remaining = reduced;
        for weight in roots {
            let fiber = poly::sub(&residues, std::slice::from_ref(&weight));
            let argument = poly::checked_gcd(&denominator, &fiber)?;
            if argument.len() < 2 {
                return None;
            }
            let differential = Self::new(
                poly::scale(&derivative(&argument, rate), &weight),
                argument.clone(),
            )?;
            remaining = remaining.sub(&differential)?;
            if !weight.is_zero() {
                logarithms.push((weight, argument));
            }
        }
        if rate.field?.failed.get() || remaining.denominator.len() != 1 {
            return None;
        }
        Some(Reduction::Elementary {
            rational,
            logarithms,
            algebraic_logs: logs,
            polynomial: remaining.numerator,
        })
    }
}
