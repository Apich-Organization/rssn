//! Exact arithmetic in `Q(x)[Y]/P`, with `P` monic over `Q[x]` and separable.
//!
//! Separability permits differential arithmetic even when `P` is reducible.
//! A failed search in that case is an obstruction in the whole algebra, not
//! necessarily in any particular analytic branch.

use num_rational::BigRational;
use num_traits::One;

use crate::rules::poly::univariate as poly;
use crate::rules::poly::univariate::QPoly;

use super::super::algebraic_field as rational;
use super::super::algebraic_field::Frac;

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(super) struct Element(Vec<Frac>);

impl Element {
    pub(super) const fn coefficients(&self) -> &[Frac] {
        self.0.as_slice()
    }

    pub(super) const fn is_zero(&self) -> bool {
        self.0.is_empty()
    }

    /// The common polynomial denominator and its power-basis numerators.
    pub(super) fn over_common_denominator(&self) -> Option<(Vec<QPoly>, QPoly)> {
        let denominator = common_denominator(self.0.iter())?;
        let numerators = self
            .0
            .iter()
            .map(|coefficient| numerator_over(coefficient, &denominator))
            .collect::<Option<_>>()?;
        Some((numerators, denominator))
    }
}

pub(super) struct Extension {
    defining: Vec<QPoly>,
    defining_over_field: Vec<Frac>,
    inverse_separant: Element,
    derivative: Element,
    infinity_scale: usize,
}

impl Extension {
    /// Uses an integral generator. Inverting `P_Y` checks separability and
    /// lets us extend the derivation by `DY = -P_x/P_Y`.
    pub(super) fn new(defining: Vec<QPoly>) -> Option<Self> {
        let degree = defining.len().checked_sub(1)?;
        if degree < 2 || defining.last()?.as_slice() != [BigRational::one()] {
            return None;
        }
        let mut infinity_scale = 0;
        for (index, coefficient) in defining.iter().enumerate().take(degree) {
            let Some(coefficient_degree) = coefficient.len().checked_sub(1) else {
                continue;
            };
            infinity_scale = infinity_scale.max(coefficient_degree.div_ceil(degree - index));
        }
        let defining_over_field: Vec<_> = defining.iter().map(|p| Frac::polynomial(p)).collect();
        let separant = defining_over_field
            .iter()
            .enumerate()
            .skip(1)
            .map(|(index, coefficient)| {
                coefficient.scale_poly(&[BigRational::from_integer(index.into())])
            })
            .collect::<Option<Vec<_>>>()?;
        let inverse_separant = Element(invert_mod(&separant, &defining_over_field)?);
        let coefficient_derivatives = Element(trim(
            defining
                .iter()
                .take(degree)
                .map(|p| Frac::polynomial(&poly::derivative(p)).neg())
                .collect(),
        ));
        let mut field = Self {
            defining,
            defining_over_field,
            inverse_separant,
            derivative: Element::default(),
            infinity_scale,
        };
        field.derivative = field.mul(&coefficient_derivatives, &field.inverse_separant)?;
        Some(field)
    }

    pub(super) const fn degree(&self) -> usize {
        self.defining.len() - 1
    }

    /// `x^(-M) * Y` is integral at every place over infinity.
    pub(super) const fn infinity_scale(&self) -> usize {
        self.infinity_scale
    }

    pub(super) fn generator(&self) -> Element {
        self.basis(1, Frac::constant(BigRational::one()))
    }

    fn basis(
        &self,
        index: usize,
        coefficient: Frac,
    ) -> Element {
        debug_assert!(index < self.degree());
        if coefficient.is_zero() {
            return Element::default();
        }
        let mut coefficients = vec![Frac::zero(); index];
        coefficients.push(coefficient);
        Element(coefficients)
    }

    pub(super) fn element(
        &self,
        coefficients: Vec<Frac>,
    ) -> Option<Element> {
        let coefficients = trim(coefficients);
        if coefficients.len() <= self.degree() {
            return Some(Element(coefficients));
        }
        Some(Element(div_rem(coefficients, &self.defining_over_field)?.1))
    }

    pub(super) fn scalar(
        &self,
        coefficient: Frac,
    ) -> Element {
        self.basis(0, coefficient)
    }

    pub(super) fn add(
        &self,
        a: &Element,
        b: &Element,
    ) -> Option<Element> {
        let mut output = a.0.clone();
        output.resize(a.0.len().max(b.0.len()), Frac::zero());
        for (coefficient, other) in output.iter_mut().zip(&b.0) {
            *coefficient = coefficient.add(other)?;
        }
        self.element(output)
    }

    pub(super) fn sub(
        &self,
        a: &Element,
        b: &Element,
    ) -> Option<Element> {
        self.element(sub(a.0.clone(), &b.0)?)
    }

    pub(super) fn mul(
        &self,
        a: &Element,
        b: &Element,
    ) -> Option<Element> {
        if a.is_zero() || b.is_zero() {
            return Some(Element::default());
        }
        if let [scalar] = a.coefficients() {
            return self.scale(b, scalar);
        }
        if let [scalar] = b.coefficients() {
            return self.scale(a, scalar);
        }
        // Clear denominators before convolution. Since the model is monic
        // over Q[x], reduction does not introduce any coefficient fractions.
        // Each coordinate needs one rational normalization at the end.
        let (left, left_denominator) = a.over_common_denominator()?;
        let (right, right_denominator) = b.over_common_denominator()?;
        let denominator = poly::mul(&left_denominator, &right_denominator);
        let length = left.len().checked_add(right.len())?.checked_sub(1)?;
        let mut coefficients = vec![Vec::new(); length];
        for (i, left) in left.iter().enumerate().filter(|(_, term)| !term.is_empty()) {
            for (j, right) in right
                .iter()
                .enumerate()
                .filter(|(_, term)| !term.is_empty())
            {
                coefficients[i + j] = poly::add(&coefficients[i + j], &poly::mul(left, right));
            }
        }
        let degree = self.degree();
        for index in (degree..length).rev() {
            let leading = std::mem::take(&mut coefficients[index]);
            if leading.is_empty() {
                continue;
            }
            for (target, part) in coefficients[index - degree..index]
                .iter_mut()
                .zip(&self.defining)
            {
                *target = poly::sub(target, &poly::mul(&leading, part));
            }
        }
        coefficients.truncate(degree);
        let result = coefficients
            .into_iter()
            .map(|term| Frac::new(&term, &denominator))
            .collect::<Option<_>>()?;
        Some(Element(trim(result)))
    }

    pub(super) fn scale(
        &self,
        a: &Element,
        scalar: &Frac,
    ) -> Option<Element> {
        let scaled =
            a.0.iter()
                .map(|coefficient| coefficient.mul(scalar))
                .collect::<Option<_>>()?;
        self.element(scaled)
    }

    pub(super) fn pow(
        &self,
        base: &Element,
        exponent: i64,
    ) -> Option<Element> {
        let mut result = self.scalar(Frac::constant(BigRational::one()));
        let mut power = if exponent < 0 {
            self.inverse(base)?
        } else {
            base.clone()
        };
        let mut remaining = exponent.unsigned_abs();
        while remaining != 0 {
            if remaining & 1 == 1 {
                result = self.mul(&result, &power)?;
            }
            remaining >>= 1;
            if remaining != 0 {
                power = self.mul(&power, &power)?;
            }
        }
        Some(result)
    }

    pub(super) fn inverse(
        &self,
        element: &Element,
    ) -> Option<Element> {
        if let [coefficient] = element.coefficients() {
            return Some(self.scalar(Frac::constant(BigRational::one()).div(coefficient)?));
        }
        Some(Element(invert_mod(&element.0, &self.defining_over_field)?))
    }

    pub(super) fn derivative(
        &self,
        element: &Element,
    ) -> Option<Element> {
        let coefficient_derivatives = Element(trim(
            element
                .0
                .iter()
                .map(Frac::derivative)
                .collect::<Option<_>>()?,
        ));
        let formal = Element(trim(
            element
                .0
                .iter()
                .enumerate()
                .skip(1)
                .map(|(index, coefficient)| {
                    coefficient.scale_poly(&[BigRational::from_integer(index.into())])
                })
                .collect::<Option<_>>()?,
        ));
        self.add(
            &coefficient_derivatives,
            &self.mul(&formal, &self.derivative)?,
        )
    }

    pub(super) fn multiply_by_separant(
        &self,
        value: &Element,
    ) -> Option<Element> {
        let coefficients = self
            .defining
            .iter()
            .enumerate()
            .skip(1)
            .map(|(i, part)| {
                Frac::polynomial(part).scale_poly(&[BigRational::from_integer(i.into())])
            })
            .collect::<Option<Vec<_>>>()?;
        self.mul(value, &Element(coefficients))
    }

    /// Basis reciprocal to `1,Y,...` under the trace pairing. The numerator
    /// of its j-th element is the high part of `P`, shifted by `j+1` in Y.
    pub(super) fn trace_dual(
        &self,
        index: usize,
    ) -> Option<Element> {
        let high_part = Element(
            self.defining_over_field
                .get(index.checked_add(1)?..)?
                .to_vec(),
        );
        self.mul(&high_part, &self.inverse_separant)
    }
}

pub(super) fn common_denominator<'a>(
    coefficients: impl IntoIterator<Item = &'a Frac>
) -> Option<QPoly> {
    let mut denominator = vec![BigRational::one()];
    for coefficient in coefficients {
        let gcd = poly::gcd(&denominator, &coefficient.den);
        let missing = rational::div_exact(&coefficient.den, &gcd)?;
        denominator = poly::mul(&denominator, &missing);
    }
    Some(denominator)
}

pub(super) fn numerator_over(
    coefficient: &Frac,
    denominator: &[BigRational],
) -> Option<QPoly> {
    let multiplier = rational::div_exact(denominator, &coefficient.den)?;
    Some(poly::mul(&coefficient.num, &multiplier))
}

fn trim(mut coefficients: Vec<Frac>) -> Vec<Frac> {
    while coefficients.last().is_some_and(Frac::is_zero) {
        coefficients.pop();
    }
    coefficients
}

fn sub(
    mut a: Vec<Frac>,
    b: &[Frac],
) -> Option<Vec<Frac>> {
    a.resize(a.len().max(b.len()), Frac::zero());
    for (coefficient, other) in a.iter_mut().zip(b) {
        *coefficient = coefficient.sub(other)?;
    }
    Some(trim(a))
}

fn mul(
    a: &[Frac],
    b: &[Frac],
) -> Option<Vec<Frac>> {
    if a.is_empty() || b.is_empty() {
        return Some(Vec::new());
    }
    let count = a.len().checked_add(b.len())?.checked_sub(1)?;
    let mut output = vec![Frac::zero(); count];
    for (i, coefficient) in a.iter().enumerate() {
        if coefficient.is_zero() {
            continue;
        }
        for (slot, other) in output.get_mut(i..)?.iter_mut().zip(b) {
            if !other.is_zero() {
                *slot = slot.add(&coefficient.mul(other)?)?;
            }
        }
    }
    Some(trim(output))
}

fn div_rem(
    mut remainder: Vec<Frac>,
    divisor: &[Frac],
) -> Option<(Vec<Frac>, Vec<Frac>)> {
    let leading = divisor.last()?;
    let mut quotient = Vec::new();
    if remainder.len() >= divisor.len() {
        quotient.resize(
            remainder.len().checked_sub(divisor.len())?.checked_add(1)?,
            Frac::zero(),
        );
    }
    while let Some(shift) = remainder.len().checked_sub(divisor.len()) {
        let coefficient = remainder.last()?.div(leading)?;
        *quotient.get_mut(shift)? = coefficient.clone();
        for (slot, other) in remainder.get_mut(shift..)?.iter_mut().zip(divisor) {
            *slot = slot.sub(&coefficient.mul(other)?)?;
        }
        remainder = trim(remainder);
    }
    Some((trim(quotient), remainder))
}

fn invert_mod(
    value: &[Frac],
    modulus: &[Frac],
) -> Option<Vec<Frac>> {
    let mut left = modulus.to_vec();
    let mut right = value.to_vec();
    let mut previous = Vec::new();
    let mut current = vec![Frac::constant(BigRational::one())];
    while !right.is_empty() {
        crate::cancellation::checkpoint().ok()?;
        let (quotient, remainder) = div_rem(left, &right)?;
        (left, right) = (right, remainder);
        (previous, current) = (current.clone(), sub(previous, &mul(&quotient, &current)?)?);
    }
    let [constant] = left.as_slice() else {
        return None;
    };
    if constant.is_zero() {
        return None;
    }
    let scaled = previous
        .iter()
        .map(|c| c.div(constant))
        .collect::<Option<_>>()?;
    Some(div_rem(scaled, modulus)?.1)
}
