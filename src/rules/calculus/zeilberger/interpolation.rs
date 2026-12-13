//! Simultaneous projective interpolation of a polynomial recurrence.
//!
//! A sample v at x imposes J linear conditions on a polynomial row p:
//! `p_j(x)` - `v_j` `p_J(x)` = 0 for 0 <= j < J. Starting with the standard
//! basis of Q[n]^(J+1), impose each condition on the whole module. Among
//! rows with nonzero discrepancy, select the least leading term ordered by
//! (degree, position), use it to eliminate all other discrepancies, then
//! multiply the pivot by n-x. These operations generate the entire kernel:
//! after elimination, the coefficient of the pivot in any solution must be
//! divisible by n-x. Distinct leading positions persist, even for dependent
//! constraints, so a row of least degree gives a minimal interpolant.
//!
//! Each row is stored over Z up to a nonzero rational scale. Three points
//! are held out and the complete telescoping certificate is checked later.
//! A scalar Cauchy reconstruction is also available for asymmetric degrees.

use std::time::Instant;

use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::One;
use num_traits::Zero;

use super::QPoly;
use super::expired;
use super::univariate;
use crate::rules::poly::univariate::ZPoly;

struct Row {
    coefficients: Vec<ZPoly>,
    degree: usize,
}

fn evaluate(
    poly: &ZPoly,
    x: &BigInt,
) -> BigInt {
    poly.iter().rev().fold(BigInt::zero(), |acc, c| acc * x + c)
}

impl Row {
    fn discrepancy(
        &self,
        j: usize,
        x: &BigInt,
        y: &BigRational,
    ) -> Option<BigInt> {
        let left = evaluate(self.coefficients.get(j)?, x);
        let right = evaluate(self.coefficients.last()?, x);
        Some(y.denom() * left - y.numer() * right)
    }

    /// Fraction-free row replacement; divide only by exact scalar content.
    fn eliminate(
        &mut self,
        pivot: &Self,
        pivot_error: &BigInt,
        error: &BigInt,
    ) {
        let common = pivot_error.gcd(error);
        let a = pivot_error / &common;
        let b = error / common;
        let mut content = BigInt::zero();
        for (poly, reference) in self.coefficients.iter_mut().zip(&pivot.coefficients) {
            poly.resize(poly.len().max(reference.len()), BigInt::zero());
            for (i, c) in poly.iter_mut().enumerate() {
                *c *= &a;
                if let Some(value) = reference.get(i) {
                    *c -= &b * value;
                }
                if !content.is_one() && !c.is_zero() {
                    content = content.gcd(c);
                }
            }
            while poly.last().is_some_and(Zero::is_zero) {
                poly.pop();
            }
        }
        if !content.is_zero() && !content.is_one() {
            for c in self.coefficients.iter_mut().flatten() {
                *c /= &content;
            }
        }
    }

    fn vanish_at(
        &mut self,
        x: &BigInt,
    ) {
        let factor = [-x, BigInt::one()];
        for poly in &mut self.coefficients {
            *poly = univariate::z_mul(poly, &factor);
        }
        self.degree = self.degree.saturating_add(1);
    }
}

pub(super) fn simultaneous(
    xs: &[BigRational],
    vectors: &[Vec<BigRational>],
    order: usize,
    deadline: Option<Instant>,
) -> Option<Vec<QPoly>> {
    let fit = xs.len().checked_sub(3)?;
    let mut basis = Vec::new();
    for j in 0..=order {
        let mut coefficients = vec![Vec::new(); order.checked_add(1)?];
        coefficients.get_mut(j)?.push(BigInt::one());
        basis.push(Row {
            coefficients,
            degree: 0,
        });
    }
    for (x, sample) in xs.iter().zip(vectors).take(fit) {
        if expired(deadline) || !x.is_integer() {
            return None;
        }
        let x = x.numer();
        for (j, value) in sample.iter().take(order).enumerate() {
            let errors = basis
                .iter()
                .map(|row| row.discrepancy(j, x, value))
                .collect::<Option<Vec<_>>>()?;
            let Some((index, (_, pivot_error))) = basis
                .iter()
                .zip(&errors)
                .enumerate()
                .filter(|(_, (_, e))| !e.is_zero())
                .min_by_key(|(i, (row, _))| (row.degree, *i))
            else {
                continue;
            };
            let (before, tail) = basis.split_at_mut(index);
            let (pivot, after) = tail.split_first_mut()?;
            for (row, error) in before.iter_mut().chain(after).zip(
                errors
                    .iter()
                    .take(index)
                    .chain(errors.iter().skip(index.checked_add(1)?)),
            ) {
                if !error.is_zero() {
                    row.eliminate(pivot, pivot_error, error);
                }
            }
            pivot.vanish_at(x);
        }
    }
    basis.sort_by_key(|row| row.degree);
    for row in basis {
        if row.degree >= fit {
            continue;
        }
        let holds = xs.iter().zip(vectors).all(|(x, sample)| {
            x.is_integer()
                && row
                    .coefficients
                    .last()
                    .is_some_and(|p| !evaluate(p, x.numer()).is_zero())
                && sample.iter().take(order).enumerate().all(|(j, y)| {
                    row.discrepancy(j, x.numer(), y)
                        .is_some_and(|d| d.is_zero())
                })
        });
        if holds {
            return Some(
                row.coefficients
                    .into_iter()
                    .map(|poly| poly.into_iter().map(BigRational::from_integer).collect())
                    .collect(),
            );
        }
    }
    None
}

/// Newton basis and diagonal reused across all certificate coordinates.
/// Stop when the degree would consume a held-out point.
pub(super) struct Newton<'a> {
    xs: &'a [BigRational],
    basis: Vec<(QPoly, BigRational)>,
}

impl<'a> Newton<'a> {
    pub(super) fn new(xs: &'a [BigRational]) -> Option<Self> {
        let mut poly = vec![BigRational::one()];
        let mut basis = Vec::new();
        for x in xs.iter().take(xs.len().checked_sub(3)?) {
            let diagonal = univariate::eval(&poly, x);
            if diagonal.is_zero() {
                return None;
            }
            let next = univariate::mul(&poly, &[-x, BigRational::one()]);
            basis.push((poly, diagonal));
            poly = next;
        }
        Some(Self { xs, basis })
    }

    pub(super) fn polynomial(
        &self,
        ys: &[BigRational],
    ) -> Option<QPoly> {
        let mut result = Vec::new();
        for (i, (x, y)) in self.xs.iter().zip(ys).enumerate() {
            let delta = y - univariate::eval(&result, x);
            if delta.is_zero() {
                continue;
            }
            let (basis, diagonal) = self.basis.get(i)?;
            result = univariate::add(&result, &univariate::mul(basis, &[delta / diagonal]));
        }
        Some(result)
    }
}

#[cfg(test)]
mod tests {
    use crate::rules::calculus::zeilberger::assemble;
    use crate::rules::calculus::zeilberger::rat;

    #[test]
    fn joint_reconstruction_recovers_a_shared_cubic_pole() {
        // Five interpolation points pin down p_{j+1}=n p_j for j=0,1,2
        // at degree <=3. Three more samples are held out.
        let xs: Vec<_> = (1..=8).map(rat).collect();
        let vectors: Vec<Vec<_>> = xs
            .iter()
            .map(|x| {
                let square = x * x;
                vec![rat(1) / (&square * x), rat(1) / square, rat(1) / x, rat(1)]
            })
            .collect();
        let Some(found) = assemble(&xs, &vectors, 3, &[], None) else {
            panic!("expected a projective interpolant");
        };
        let expected: Vec<_> = (0..=3)
            .map(|degree| {
                let mut poly = vec![rat(0); degree];
                poly.push(rat(1));
                poly
            })
            .collect();
        assert_eq!(found.p, expected);
    }
}
