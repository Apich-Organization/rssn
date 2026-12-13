//! Arithmetic in the étale algebra of normalized places, in its tensor power basis.

use num_rational::BigRational;
use num_traits::One;
use num_traits::Zero;

use crate::rules::poly::univariate as poly;
use crate::rules::poly::univariate::QPoly;

use super::super::super::algebraic_field as rational;

pub(super) type FiberElement = Vec<QPoly>;

pub(super) struct FiberAlgebra {
    modulus: QPoly,
    radicand: QPoly,
    alpha: QPoly,
    base_degree: usize,
    rank: usize,
}

impl FiberAlgebra {
    pub(super) fn new(
        modulus: QPoly,
        radicand: &[BigRational],
        rank: usize,
    ) -> Option<Self> {
        let base_degree = modulus.len().checked_sub(1)?;
        if rank == 0
            || base_degree == 0
            || !modulus.last()?.is_one()
            || poly::gcd(&modulus, &poly::derivative(&modulus)).len() != 1
            || poly::gcd(&modulus, radicand).len() != 1
        {
            return None;
        }
        let radicand = rational::rem(radicand, &modulus)?;
        let alpha = rational::rem(&[BigRational::zero(), BigRational::one()], &modulus)?;
        Some(Self {
            modulus,
            radicand,
            alpha,
            base_degree,
            rank,
        })
    }

    pub(super) const fn modulus(&self) -> &[BigRational] {
        self.modulus.as_slice()
    }

    pub(super) const fn base_degree(&self) -> usize {
        self.base_degree
    }

    pub(super) const fn dimension(&self) -> Option<usize> {
        self.base_degree.checked_mul(self.rank)
    }

    pub(super) fn zero(&self) -> FiberElement {
        vec![QPoly::new(); self.rank]
    }

    pub(super) fn one(&self) -> FiberElement {
        let mut output = self.zero();
        output[0] = vec![BigRational::one()];
        output
    }

    pub(super) fn generator_power(
        &self,
        index: usize,
    ) -> Option<FiberElement> {
        let mut output = self.zero();
        *output.get_mut(index)? = vec![BigRational::one()];
        Some(output)
    }

    pub(super) fn mul_scalar(
        &self,
        left: &[BigRational],
        right: &[BigRational],
    ) -> Option<QPoly> {
        let product = poly::mul(left, right);
        if product.len() < self.modulus.len() {
            return Some(product);
        }
        rational::rem(&product, &self.modulus)
    }

    pub(super) fn inverse_scalar(
        &self,
        value: &[BigRational],
    ) -> Option<QPoly> {
        rational::inverse_mod(value, &self.modulus)
    }

    pub(super) fn mul(
        &self,
        left: &FiberElement,
        right: &FiberElement,
    ) -> Option<FiberElement> {
        let mut result = self.zero();
        for (i, a) in left.iter().enumerate().filter(|(_, a)| !a.is_empty()) {
            for (j, b) in right.iter().enumerate().filter(|(_, b)| !b.is_empty()) {
                let mut value = self.mul_scalar(a, b)?;
                if i + j >= self.rank {
                    value = self.mul_scalar(&value, &self.radicand)?;
                }
                let slot = result.get_mut((i + j) % self.rank)?;
                *slot = poly::add(slot, &value);
            }
        }
        Some(result)
    }

    /// The trace over Q of multiplication by this element. Multiplication
    /// by Y^j for 0<j<n cyclically permutes the Y degrees with no fixed
    /// coordinate. The coefficient of Y^0 contributes all diagonal terms.
    pub(super) fn trace(
        &self,
        value: &FiberElement,
    ) -> Option<BigRational> {
        let mut shifted = value.first()?.clone();
        let mut trace = BigRational::zero();
        for k in 0..self.base_degree {
            if let Some(coefficient) = shifted.get(k) {
                trace += coefficient;
            }
            if k + 1 < self.base_degree {
                shifted = self.mul_scalar(&shifted, &self.alpha)?;
            }
        }
        Some(trace * BigRational::from_integer(self.rank.into()))
    }

    /// Pick exactly rank(P) scalar coordinates that detect vanishing on
    /// im(P). Each column P*A^i*W^j is reduced against previous columns.
    /// On the chosen coordinates the resulting columns form a triangular
    /// nonsingular minor. Since the trace of the checked idempotent equals
    /// its rank, reaching that rank proves the restriction injective.
    pub(super) fn detecting_coordinates(
        &self,
        projection: &FiberElement,
        degree: usize,
        workspace: usize,
    ) -> Option<Vec<Option<usize>>> {
        let dimension = self.dimension()?;
        if dimension == degree {
            return Some((0..dimension).map(Some).collect());
        }
        if degree.checked_mul(dimension)? > workspace {
            return None;
        }
        let mut selected = vec![None; dimension];
        let mut pivots = Vec::<(usize, Vec<BigRational>)>::with_capacity(degree);
        for j in 0..self.rank {
            let mut column = self.mul(projection, &self.generator_power(j)?)?;
            for i in 0..self.base_degree {
                crate::cancellation::checkpoint().ok()?;
                if i != 0 {
                    for coefficient in &mut column {
                        *coefficient = self.mul_scalar(coefficient, &self.alpha)?;
                    }
                }
                let mut vector = self.coordinates(&column)?;
                for (pivot, basis) in &pivots {
                    let multiplier = vector.get(*pivot)?.clone();
                    if !multiplier.is_zero() {
                        for (slot, q) in vector.iter_mut().zip(basis) {
                            *slot -= &multiplier * q;
                        }
                    }
                }
                if let Some(index) = vector.iter().position(|q| !q.is_zero()) {
                    let scale = vector.get(index)?.recip();
                    for entry in &mut vector {
                        *entry *= &scale;
                    }
                    *selected.get_mut(index)? = Some(pivots.len());
                    pivots.push((index, vector));
                    if pivots.len() == degree {
                        return Some(selected);
                    }
                }
            }
        }
        None
    }

    /// One Horner step with multiplication by `A+s` on a truncated jet.
    pub(super) fn jet_step(
        &self,
        coefficients: &mut [QPoly],
    ) -> Option<()> {
        for index in (0..coefficients.len()).rev() {
            let mut coefficient = self.mul_scalar(coefficients.get(index)?, &self.alpha)?;
            if let Some(previous) = index.checked_sub(1) {
                coefficient = poly::add(&coefficient, coefficients.get(previous)?);
            }
            *coefficients.get_mut(index)? = coefficient;
        }
        Some(())
    }

    pub(super) fn taylor(
        &self,
        polynomial: &[BigRational],
        order: usize,
    ) -> Option<Vec<QPoly>> {
        let mut output = vec![QPoly::new(); order];
        for term in polynomial.iter().rev() {
            self.jet_step(&mut output)?;
            let constant = output.first_mut()?;
            *constant = poly::add(constant, std::slice::from_ref(term));
        }
        Some(output)
    }

    /// First scalar dependence among 1,r,r²,... . Track the row operations
    /// on the power coefficients so the dependent row yields the polynomial.
    pub(super) fn minimal_polynomial(
        &self,
        value: &FiberElement,
        workspace: usize,
    ) -> Option<QPoly> {
        let dimension = self.dimension()?;
        let (constant, higher) = value.split_first()?;
        if constant.len() <= 1 && higher.iter().all(Vec::is_empty) {
            let scalar = constant.first().cloned().unwrap_or_else(BigRational::zero);
            return Some(vec![-scalar, BigRational::one()]);
        }
        // Each stored row has a coordinate vector and a polynomial in r.
        if dimension.checked_mul(dimension)?.checked_mul(2)? > workspace {
            return None;
        }
        let mut vectors = Vec::<Pivot>::new();
        let mut power = self.one();
        for exponent in 0..=dimension {
            crate::cancellation::checkpoint().ok()?;
            let mut vector = self.coordinates(&power)?;
            let mut relation = vec![BigRational::zero(); exponent];
            relation.push(BigRational::one());
            for row in &vectors {
                let multiplier = vector.get(row.index)?.clone();
                if multiplier.is_zero() {
                    continue;
                }
                for (slot, q) in vector.iter_mut().zip(&row.coordinates) {
                    *slot -= &multiplier * q;
                }
                for (slot, q) in relation.iter_mut().zip(&row.relation) {
                    *slot -= &multiplier * q;
                }
            }
            let Some(index) = vector.iter().position(|q| !q.is_zero()) else {
                return Some(relation);
            };
            let scale = vector.get(index)?.recip();
            for entry in vector.iter_mut().chain(&mut relation) {
                *entry *= &scale;
            }
            vectors.push(Pivot {
                index,
                coordinates: vector,
                relation,
            });
            power = self.mul(&power, value)?;
        }
        None
    }

    fn coordinates(
        &self,
        element: &FiberElement,
    ) -> Option<Vec<BigRational>> {
        let mut result = Vec::with_capacity(self.dimension()?);
        for polynomial in element {
            let start = result.len();
            result.extend(polynomial.iter().cloned());
            result.resize(start.checked_add(self.base_degree)?, BigRational::zero());
        }
        Some(result)
    }
}

struct Pivot {
    index: usize,
    coordinates: Vec<BigRational>,
    relation: QPoly,
}
