//! Normalized local coordinates without extending the constant field.
//!
//! Write m for the multiplicity of H at a finite base point A or its
//! degree at infinity. Set g=gcd(n,m), e=n/g, r=m/g and use s=t^e,
//! s=x-A or s=1/x respectively. If h(s) is the unit part of H, then
//!
//!   Y = t^(±r) w (h(s)/h(0))^(1/n),   w^n=h(0).
//!
//! Changing the local parameter by an e-th root of unity changes w but
//! fixes W=w^e. Thus only W^g=h(0) labels the normalized places. At any
//! fixed t-degree the contributing j all agree modulo e, since gcd(r,e)=1.
//! We can drop the common w^(j mod e) in a vanishing equation and work
//! entirely in the degree-g étale algebra, including at a singular fiber.

use num_integer::Integer;
use num_rational::BigRational;
use num_traits::One;
use num_traits::Zero;

use crate::rules::poly::univariate as poly;
use crate::rules::poly::univariate::QPoly;

use super::super::hyperelliptic::at_infinity_power;
use super::super::radical::RadicalBasis;
use super::Frac;
use super::algebra::FiberAlgebra;
use super::algebra::FiberElement;
use super::rational;

#[derive(Clone, Copy)]
enum Chart {
    Finite { multiplicity: usize },
    Infinity,
}

pub(super) struct Local {
    pub algebra: FiberAlgebra,
    pub ramification: usize,
    slope: usize,
    chart: Chart,
}

impl Local {
    pub(super) fn finite(
        basis: &RadicalBasis,
        p: QPoly,
        multiplicity: u32,
    ) -> Option<Self> {
        let rank = basis.divisors().len();
        let m = usize::try_from(multiplicity).ok()?;
        let g = rank.gcd(&m);
        // H(A+s)/s^m at zero equals p'(A)^m * (H/p^m)(A).
        let cofactor = rational::div_exact(basis.radicand(), &rational::pow(&p, multiplicity))?;
        let unit = poly::mul(
            &cofactor,
            &rational::pow(&poly::derivative(&p), multiplicity),
        );
        Some(Self {
            algebra: FiberAlgebra::new(p, &unit, g)?,
            ramification: rank.checked_div(g)?,
            slope: m.checked_div(g)?,
            chart: Chart::Finite { multiplicity: m },
        })
    }

    pub(super) fn infinity(basis: &RadicalBasis) -> Option<Self> {
        let rank = basis.divisors().len();
        let m = basis.radicand().len().checked_sub(1)?;
        let g = rank.gcd(&m);
        // A=0 in this auxiliary algebra, so the scalar part is just Q.
        let modulus = vec![BigRational::zero(), BigRational::one()];
        let leading = std::slice::from_ref(basis.radicand().last()?);
        Some(Self {
            algebra: FiberAlgebra::new(modulus, leading, g)?,
            ramification: rank.checked_div(g)?,
            slope: m.checked_div(g)?,
            chart: Chart::Infinity,
        })
    }

    pub(super) const fn is_infinity(&self) -> bool {
        matches!(self.chart, Chart::Infinity)
    }

    /// The unit series of H or `D_j`. At infinity reverse the polynomial.
    /// At a finite point both orders are known from the integral basis.
    pub(super) fn unit_jet(
        &self,
        polynomial: &[BigRational],
        basis_index: Option<usize>,
        digits: usize,
    ) -> Option<Vec<QPoly>> {
        match self.chart {
            | Chart::Finite { multiplicity } => {
                let order = match basis_index {
                    | Some(j) => self.slope.checked_mul(j)? / self.ramification,
                    | None => multiplicity,
                };
                let mut jet = self
                    .algebra
                    .taylor(polynomial, digits.checked_add(order)?)?;
                if jet.get(..order)?.iter().any(|c| !c.is_empty()) {
                    return None;
                }
                Some(jet.split_off(order))
            },
            | Chart::Infinity => {
                let mut jet = vec![QPoly::new(); digits];
                for (value, coefficient) in jet.iter_mut().zip(polynomial.iter().rev()) {
                    if !coefficient.is_zero() {
                        value.push(coefficient.clone());
                    }
                }
                Some(jet)
            },
        }
    }

    /// Pole order of `Y^j/D_j` at infinity. Projection to a single
    /// eigenspace preserves any uniform bound over the infinity fiber.
    pub(super) fn pole(
        &self,
        basis: &RadicalBasis,
        j: usize,
    ) -> Option<usize> {
        if !self.is_infinity() {
            return None;
        }
        let degree = basis.divisors().get(j)?.len().checked_sub(1)?;
        self.slope
            .checked_mul(j)?
            .checked_sub(self.ramification.checked_mul(degree)?)
    }

    /// Initial t-degree in a numerator column x^k `Y^j/D_j` after applying
    /// the uniform pole bound at infinity. In the finite chart x^k is
    /// expanded separately, including when A=0.
    pub(super) fn shift(
        &self,
        basis: &RadicalBasis,
        j: usize,
        k: usize,
        bound: usize,
    ) -> Option<usize> {
        match self.chart {
            | Chart::Finite { .. } => Some(self.slope.checked_mul(j)? % self.ramification),
            | Chart::Infinity => {
                bound
                    .checked_sub(self.pole(basis, j)?)?
                    .checked_sub(self.ramification.checked_mul(k)?)
            },
        }
    }

    pub(super) fn residue(
        &self,
        basis: &RadicalBasis,
        coefficients: &[Frac],
    ) -> Option<FiberElement> {
        let mut residue = self.algebra.zero();
        let e = self.ramification;
        let scale = BigRational::from_integer(e.into());
        // A residue is invariant under t -> zeta_e t. Coordinates not
        // divisible by e cannot contribute, even for higher poles.
        for (j, coefficient) in coefficients.iter().enumerate().step_by(e) {
            if coefficient.is_zero() {
                continue;
            }
            let divisor = basis.divisors().get(j)?;
            let value = match self.chart {
                | Chart::Finite { .. } => {
                    let p = self.algebra.modulus();
                    let shared = poly::gcd(&coefficient.den, p);
                    if shared.len() <= 1 {
                        continue;
                    }
                    if shared.as_slice() != p {
                        return None;
                    }
                    // dx/(x-A)=e dt/t. The reduced coordinate has at most
                    // a simple pole, and D_j's leading unit is invertible.
                    let unit = self.unit_jet(divisor, Some(j), 1)?.pop()?;
                    let den = poly::mul(&unit, &poly::derivative(&coefficient.den));
                    self.algebra
                        .mul_scalar(&coefficient.num, &self.algebra.inverse_scalar(&den)?)?
                },
                | Chart::Infinity => {
                    let function = coefficient.div(&Frac::polynomial(divisor))?;
                    let reverse = basis.radicand().iter().rev().cloned().collect::<QPoly>();
                    let exponent = BigRational::new(j.into(), basis.divisors().len().into());
                    let power = (j != 0).then_some((reverse.as_slice(), &exponent));
                    let weight = self.slope.checked_mul(j / e)?.checked_add(1)?;
                    // dx = -e t^(-e-1) dt.
                    vec![-at_infinity_power(&function, weight, power)?]
                },
            };
            *residue.get_mut(j / e)? = rational::scale(&value, &scale);
        }
        Some(residue)
    }
}
