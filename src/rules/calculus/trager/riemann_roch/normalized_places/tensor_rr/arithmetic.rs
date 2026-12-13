//! Exact arithmetic for the constant extension of an admitted `Q(x)`
//! model. The denominator of a tensor element is a polynomial over `Q`.
//! Every element of `K(x)[Y]/P` has this representation after taking a
//! constant-field norm of its denominators.

#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    reason = "the indices are bounded by checked polynomial and extension dimensions"
)]

use num_traits::One;
use num_traits::Zero;

use crate::rules::poly::univariate as poly;

use super::super::super::super::field::common_denominator;
use super::super::super::super::field::numerator_over;
use super::super::super::coefficients::Coefficients;
use super::super::super::coefficients::Polynomials;
use super::super::super::coefficients::trim;
use super::super::super::rational;
use super::Curve;
use super::Element;
use super::Number;
use super::NumberField;
use super::Q;
use super::QPoly;
use super::Stop;
use super::checkpoint;

type KPoly = Vec<Number>;

/// `(sum_i numerator[i](x)*Y^i)/denominator(x)` with K coefficients and
/// a monic rational denominator. All polynomials are ascending in degree.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super::super::super) struct TensorFunction {
    numerator: Vec<KPoly>,
    denominator: QPoly,
}

impl TensorFunction {
    /// Numerator in the power basis of the original curve generator Y.
    pub(in super::super::super::super) fn numerator(&self) -> &[KPoly] {
        &self.numerator
    }

    /// The common rational denominator in the base variable x.
    pub(in super::super::super::super) fn denominator(&self) -> &[Q] {
        &self.denominator
    }

    /// Whether this tensor element vanishes in the whole algebra.
    pub(in super::super::super::super) const fn is_zero(&self) -> bool {
        self.numerator.is_empty()
    }
}

/// The exact algebra after extension by the named finite number field.
/// A separable algebra can split after the extension of constants.
pub(in super::super::super::super) struct Arithmetic<'a> {
    curve: &'a Curve,
    field: &'a NumberField,
    defining: Vec<KPoly>,
    limit: usize,
}

impl<'a> Arithmetic<'a> {
    /// Lifts the checked Q-model to K, under a size limit for intermediate
    /// polynomial and multiplication-matrix data.
    pub(in super::super::super::super) fn new(
        curve: &'a Curve,
        field: &'a NumberField,
        limit: usize,
    ) -> Result<Self, Stop> {
        checkpoint()?;
        let count = curve
            .defining
            .iter()
            .try_fold(0usize, |n, coefficient| n.checked_add(coefficient.len()))
            .ok_or(Stop::Budget)?;
        if count > limit {
            return Err(Stop::Budget);
        }
        let defining = curve
            .defining
            .iter()
            .map(|p| p.iter().cloned().map(|q| field.embed(q)).collect())
            .collect();
        Ok(Self {
            curve,
            field,
            defining,
            limit,
        })
    }

    /// Embeds an existing rational function-field element in the tensor algebra.
    pub(in super::super::super::super) fn lift(
        &self,
        value: &Element,
    ) -> Result<TensorFunction, Stop> {
        self.linear_combination(std::slice::from_ref(value), &[self.field.embed(Q::one())])
    }

    /// Exact addition in the same model and constant field.
    pub(in super::super::super::super) fn add(
        &self,
        left: &TensorFunction,
        right: &TensorFunction,
    ) -> Result<TensorFunction, Stop> {
        self.check_shape(left)?;
        self.check_shape(right)?;
        if left.is_zero() {
            return Ok(right.clone());
        }
        if right.is_zero() {
            return Ok(left.clone());
        }
        let common = poly::gcd(&left.denominator, &right.denominator);
        let with_left = rational::div_exact(&right.denominator, &common).ok_or(Stop::Arithmetic)?;
        let with_right = rational::div_exact(&left.denominator, &common).ok_or(Stop::Arithmetic)?;
        let denominator = self.multiply_rational(&left.denominator, &with_left)?;
        let with_left = self.embed_poly(&with_left);
        let with_right = self.embed_poly(&with_right);
        let length = left.numerator.len().max(right.numerator.len());
        let mut numerator = Vec::with_capacity(length);
        for index in 0..length {
            let mut coefficient = self.multiply(
                left.numerator.get(index).map_or(&[], Vec::as_slice),
                &with_left,
            )?;
            let term = self.multiply(
                right.numerator.get(index).map_or(&[], Vec::as_slice),
                &with_right,
            )?;
            self.add_polynomial(&mut coefficient, &term);
            numerator.push(coefficient);
        }
        self.normalize(numerator, denominator)
    }

    /// Exact multiplication in the tensor algebra.
    pub(in super::super::super::super) fn mul(
        &self,
        left: &TensorFunction,
        right: &TensorFunction,
    ) -> Result<TensorFunction, Stop> {
        self.check_shape(left)?;
        self.check_shape(right)?;
        if left.is_zero() || right.is_zero() {
            return Ok(Self::zero());
        }
        let denominator = self.multiply_rational(&left.denominator, &right.denominator)?;
        let length = left
            .numerator
            .len()
            .checked_add(right.numerator.len() - 1)
            .ok_or(Stop::Budget)?;
        if length > self.limit {
            return Err(Stop::Budget);
        }
        let mut numerator = vec![Vec::new(); length];
        for (i, p) in left.numerator.iter().enumerate() {
            checkpoint()?;
            for (slot, q) in numerator[i..].iter_mut().zip(&right.numerator) {
                let product = self.multiply(p, q)?;
                self.add_polynomial(slot, &product);
            }
        }
        let numerator = self.reduce(numerator)?;
        self.normalize(numerator, denominator)
    }

    /// Applies `D(x)=1`, `D(k)=0` for K, and the admitted derivation of Y.
    pub(in super::super::super::super) fn derivative(
        &self,
        value: &TensorFunction,
    ) -> Result<TensorFunction, Stop> {
        self.check_shape(value)?;
        if value.is_zero() {
            return Ok(Self::zero());
        }
        let polynomials = Polynomials(self.field);
        let b = self.embed_poly(&value.denominator);
        let db = polynomials.derivative(&b);
        let mut numerator = Vec::with_capacity(value.numerator.len());
        for coefficient in &value.numerator {
            checkpoint()?;
            let from_numerator = self.multiply(&polynomials.derivative(coefficient), &b)?;
            let from_denominator = self.multiply(coefficient, &db)?;
            numerator.push(polynomials.sub(&from_numerator, &from_denominator));
        }
        let first = self.normalize(
            numerator,
            self.multiply_rational(&value.denominator, &value.denominator)?,
        )?;
        let partial_y = value
            .numerator
            .iter()
            .enumerate()
            .skip(1)
            .map(|(i, p)| {
                let scale = self.field.embed(Q::from_integer(i.into()));
                p.iter()
                    .map(|coefficient| self.field.mul(coefficient, &scale))
                    .collect()
            })
            .collect();
        let partial = self.normalize(partial_y, value.denominator.clone())?;
        if partial.is_zero() {
            return Ok(first);
        }
        let extension = self.curve.extension();
        let dy = self.lift(
            &extension
                .derivative(&extension.generator())
                .ok_or(Stop::Arithmetic)?,
        )?;
        self.add(&first, &self.mul(&partial, &dy)?)
    }

    /// Checks that multiplication by this element has nonzero determinant.
    /// A nonzero vector supported on only some factors is rejected.
    pub(in super::super::super::super) fn is_unit(
        &self,
        value: &TensorFunction,
    ) -> Result<bool, Stop> {
        self.check_shape(value)?;
        if value.is_zero() {
            return Ok(false);
        }
        let n = self.curve.extension().degree();
        if n.checked_mul(n).ok_or(Stop::Budget)? > self.limit {
            return Err(Stop::Budget);
        }
        let mut matrix = vec![vec![Vec::<Number>::new(); n]; n];
        let mut stored = 0usize;
        let mut column = value.numerator.clone();
        for index in 0..n {
            checkpoint()?;
            for (row, coefficient) in column.iter().enumerate() {
                stored = stored.checked_add(coefficient.len()).ok_or(Stop::Budget)?;
                if stored > self.limit {
                    return Err(Stop::Budget);
                }
                matrix[row][index].clone_from(coefficient);
            }
            if index + 1 < n {
                column.insert(0, Vec::new());
                column = self.reduce(column)?;
            }
        }
        // Bareiss elimination over K[x]. Q-denominators can be dropped
        // for the nonzero determinant test over the rational function field.
        let mut previous = vec![self.field.embed(Q::one())];
        let polynomials = Polynomials(self.field);
        for diagonal in 0..n - 1 {
            checkpoint()?;
            let Some(pivot_row) = (diagonal..n).find(|&row| !matrix[row][diagonal].is_empty())
            else {
                return Ok(false);
            };
            matrix.swap(diagonal, pivot_row);
            let pivot = matrix[diagonal][diagonal].clone();
            let leading_row = matrix[diagonal].clone();
            for row in &mut matrix[diagonal + 1..] {
                let multiplier = std::mem::take(&mut row[diagonal]);
                for (slot, reference) in row[diagonal + 1..]
                    .iter_mut()
                    .zip(&leading_row[diagonal + 1..])
                {
                    let left = self.multiply(&pivot, slot)?;
                    let right = self.multiply(&multiplier, reference)?;
                    let value = polynomials.sub(&left, &right);
                    *slot = polynomials
                        .div_exact(&value, &previous)
                        .ok_or(Stop::Arithmetic)?;
                }
            }
            previous = pivot;
        }
        Ok(!matrix[n - 1][n - 1].is_empty())
    }

    /// Checks `f = sum_i weight_i * D(u_i)/u_i` exactly without introducing
    /// rational-function inverses. Every supplied argument must be a unit.
    pub(in super::super::super::super) fn verifies_logarithmic_derivative(
        &self,
        input: &Element,
        terms: &[(Number, &TensorFunction)],
    ) -> Result<bool, Stop> {
        let mut numerator = Self::zero();
        let mut denominator = self.constant(Q::one());
        for (weight, argument) in terms {
            checkpoint()?;
            if !self.field.admits(weight) || !self.is_unit(argument)? {
                return Ok(false);
            }
            let derivative = self.derivative(argument)?;
            let scaled = self.scale(&derivative, weight)?;
            let previous = self.mul(&numerator, argument)?;
            let term = self.mul(&scaled, &denominator)?;
            numerator = self.add(&previous, &term)?;
            denominator = self.mul(&denominator, argument)?;
        }
        Ok(self.mul(&self.lift(input)?, &denominator)? == numerator)
    }

    pub(super) fn linear_combination(
        &self,
        elements: &[Element],
        coefficients: &[Number],
    ) -> Result<TensorFunction, Stop> {
        if elements.len() != coefficients.len() {
            return Err(Stop::Unsupported);
        }
        let selected = || {
            elements
                .iter()
                .zip(coefficients)
                .filter(|(_, c)| !self.field.is_zero(c))
        };
        let denominator =
            common_denominator(selected().flat_map(|(element, _)| element.coefficients()))
                .ok_or(Stop::Arithmetic)?;
        if denominator.len() > self.limit {
            return Err(Stop::Budget);
        }
        let mut numerator = vec![Vec::new(); self.curve.extension().degree()];
        for (element, scalar) in selected() {
            checkpoint()?;
            if !self.field.admits(scalar) || element.coefficients().len() > numerator.len() {
                return Err(Stop::Unsupported);
            }
            for (slot, term) in numerator.iter_mut().zip(element.coefficients()) {
                let coefficients = numerator_over(term, &denominator).ok_or(Stop::Arithmetic)?;
                let length = slot.len().max(coefficients.len());
                if length > self.limit {
                    return Err(Stop::Budget);
                }
                slot.resize(length, self.field.embed(Q::zero()));
                for (present, coef) in slot.iter_mut().zip(coefficients) {
                    let contribution = self.field.mul(scalar, &self.field.embed(coef));
                    *present = self.field.add(present, &contribution);
                }
            }
        }
        self.normalize(numerator, denominator)
    }

    fn constant(
        &self,
        value: Q,
    ) -> TensorFunction {
        if value.is_zero() {
            return Self::zero();
        }
        TensorFunction {
            numerator: vec![vec![self.field.embed(value)]],
            denominator: vec![Q::one()],
        }
    }

    fn zero() -> TensorFunction {
        TensorFunction {
            numerator: Vec::new(),
            denominator: vec![Q::one()],
        }
    }

    fn scale(
        &self,
        value: &TensorFunction,
        factor: &Number,
    ) -> Result<TensorFunction, Stop> {
        if !self.field.admits(factor) {
            return Err(Stop::Unsupported);
        }
        if self.field.is_zero(factor) {
            return Ok(Self::zero());
        }
        let numerator = value
            .numerator
            .iter()
            .map(|p| p.iter().map(|c| self.field.mul(factor, c)).collect())
            .collect();
        Ok(TensorFunction {
            numerator,
            denominator: value.denominator.clone(),
        })
    }

    fn check_shape(
        &self,
        value: &TensorFunction,
    ) -> Result<(), Stop> {
        if !value.denominator.last().is_some_and(One::is_one)
            || value.numerator.len() > self.curve.extension().degree()
            || value
                .numerator
                .iter()
                .flatten()
                .any(|coefficient| !self.field.admits(coefficient))
        {
            return Err(Stop::Unsupported);
        }
        let count = value
            .numerator
            .iter()
            .try_fold(value.denominator.len(), |n, p| n.checked_add(p.len()))
            .ok_or(Stop::Budget)?;
        if count > self.limit {
            return Err(Stop::Budget);
        }
        Ok(())
    }

    fn embed_poly(
        &self,
        polynomial: &[Q],
    ) -> KPoly {
        polynomial
            .iter()
            .cloned()
            .map(|q| self.field.embed(q))
            .collect()
    }

    fn multiply_rational(
        &self,
        a: &[Q],
        b: &[Q],
    ) -> Result<QPoly, Stop> {
        if a.is_empty() || b.is_empty() {
            return Ok(Vec::new());
        }
        let length = a.len().checked_add(b.len() - 1).ok_or(Stop::Budget)?;
        if length > self.limit {
            return Err(Stop::Budget);
        }
        Ok(poly::mul(a, b))
    }

    fn multiply(
        &self,
        a: &[Number],
        b: &[Number],
    ) -> Result<KPoly, Stop> {
        if a.is_empty() || b.is_empty() {
            return Ok(Vec::new());
        }
        let length = a.len().checked_add(b.len() - 1).ok_or(Stop::Budget)?;
        if length > self.limit {
            return Err(Stop::Budget);
        }
        Ok(Polynomials(self.field).mul(a, b))
    }

    fn add_polynomial(
        &self,
        present: &mut KPoly,
        term: &[Number],
    ) {
        present.resize(present.len().max(term.len()), self.field.embed(Q::zero()));
        for (slot, c) in present.iter_mut().zip(term) {
            *slot = self.field.add(slot, c);
        }
        trim(self.field, present);
    }

    fn reduce(
        &self,
        mut numerator: Vec<KPoly>,
    ) -> Result<Vec<KPoly>, Stop> {
        let n = self.curve.extension().degree();
        let polynomials = Polynomials(self.field);
        while numerator.len() > n {
            checkpoint()?;
            let leading = numerator.pop().ok_or(Stop::Arithmetic)?;
            let shift = numerator.len() - n;
            for (slot, coefficient) in numerator[shift..].iter_mut().zip(&self.defining) {
                let correction = self.multiply(&leading, coefficient)?;
                *slot = polynomials.sub(slot, &correction);
            }
        }
        while numerator.last().is_some_and(Vec::is_empty) {
            numerator.pop();
        }
        Ok(numerator)
    }

    fn normalize(
        &self,
        mut numerator: Vec<KPoly>,
        mut denominator: QPoly,
    ) -> Result<TensorFunction, Stop> {
        if !denominator.last().is_some_and(One::is_one) {
            return Err(Stop::Arithmetic);
        }
        for coefficient in &mut numerator {
            trim(self.field, coefficient);
        }
        while numerator.last().is_some_and(Vec::is_empty) {
            numerator.pop();
        }
        if numerator.is_empty() {
            return Ok(Self::zero());
        }
        if denominator.len() > 1 {
            let mut common = denominator.clone();
            let field_degree = self.field.generator().len() - 1;
            'numerators: for coefficient in &numerator {
                // The rational common factor must divide every rational
                // coordinate of every numerator polynomial in K[x].
                for index in 0..field_degree {
                    let mut coordinate: QPoly = coefficient
                        .iter()
                        .map(|c| c.coordinates().get(index).cloned().unwrap_or_else(Q::zero))
                        .collect();
                    while coordinate.last().is_some_and(Zero::is_zero) {
                        coordinate.pop();
                    }
                    if !coordinate.is_empty() {
                        common = poly::gcd(&common, &coordinate);
                    }
                    if common.len() == 1 {
                        break 'numerators;
                    }
                }
            }
            if common.len() > 1 {
                denominator = rational::div_exact(&denominator, &common).ok_or(Stop::Arithmetic)?;
                let divisor = self.embed_poly(&common);
                let polynomials = Polynomials(self.field);
                for coefficient in &mut numerator {
                    *coefficient = polynomials
                        .div_exact(coefficient, &divisor)
                        .ok_or(Stop::Arithmetic)?;
                }
            }
        }
        let value = TensorFunction {
            numerator,
            denominator,
        };
        self.check_shape(&value)?;
        Ok(value)
    }
}
