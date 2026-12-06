//! Direct local bounds for a rational differential system.
//!
//! For a solution with largest pole order m, the top coefficients of all
//! coordinates form a nonzero vector. At a regular place, differentiation
//! dominates the matrix term. At a simple pole, the vector satisfies the
//! indicial matrix equation unless the right-hand side already bounds m.
//! At a multiple pole an invertible leading matrix dominates the derivative.
//! A singular leading matrix there requires the slower scalar annihilator.

use super::Bound;
use super::Checked;
use super::MAX_DEGREE;
use super::RdeError;
use super::check;
use super::checkpoint;
use super::largest_positive_root;
use super::split_off;
use crate::rules::calculus::algebraic_field::Frac;
use crate::rules::calculus::algebraic_field::{
    self as x,
};
use crate::rules::calculus::risch::Q;
use crate::rules::calculus::risch::elem::Coeff;
use crate::rules::calculus::risch::rational_rde;
use crate::rules::poly::univariate::QPoly;

pub(super) fn bounds(
    a: &[Vec<Frac>],
    b: &[Frac],
    factors: &[QPoly],
) -> Checked<Option<Vec<Bound>>> {
    let mut denominator = vec![Q::one()];
    for p in factors {
        checkpoint()?;
        let Some(order) = finite(a, b, p)? else {
            return Ok(None);
        };
        let degrees = p.len().saturating_sub(1).saturating_mul(order);
        if denominator.len().saturating_sub(1).saturating_add(degrees) > MAX_DEGREE {
            return Err(RdeError::Budget);
        }
        denominator = x::mul(
            &denominator,
            &x::pow(p, u32::try_from(order).map_err(|_| RdeError::Budget)?),
        );
    }
    let Some(order) = infinity(a, b)? else {
        return Ok(None);
    };
    let numerator_degree = denominator.len().saturating_sub(1).saturating_add(order);
    if numerator_degree > MAX_DEGREE {
        return Err(RdeError::Budget);
    }
    Ok(Some(
        (0..b.len())
            .map(|_| {
                Bound {
                    denominator: denominator.clone(),
                    numerator_degree,
                }
            })
            .collect(),
    ))
}

fn finite(
    a: &[Vec<Frac>],
    b: &[Frac],
    p: &[Q],
) -> Checked<Option<usize>> {
    // Reduced rational functions are used throughout. A denominator p
    // thus has exactly its own multiplicity as the pole order.
    let orders = a
        .iter()
        .map(|row| {
            row.iter()
                .map(|entry| split_off(&entry.den, p))
                .collect::<Checked<Vec<_>>>()
        })
        .collect::<Checked<Vec<_>>>()?;
    let order = orders
        .iter()
        .flatten()
        .map(|(order, _)| *order)
        .max()
        .unwrap_or(0);
    let density = b
        .iter()
        .map(|entry| split_off(&entry.den, p).map(|(order, _)| order))
        .collect::<Checked<Vec<_>>>()?
        .into_iter()
        .max()
        .unwrap_or(0);
    if order == 0 {
        return Ok(Some(
            usize::try_from(density.saturating_sub(1).max(0)).map_err(|_| RdeError::Budget)?,
        ));
    }
    let field = ResidueField(p);
    // The local derivative is p'(x)d/dp at this geometric place.
    let scale = if order == 1 {
        x::neg(&check(x::inverse_mod(&x::derivative(p), p))?)
    } else {
        vec![Q::one()]
    };
    let leading = a
        .iter()
        .zip(orders)
        .map(|(row, orders)| {
            row.iter()
                .zip(orders)
                .map(|(entry, (pole, unit))| {
                    if pole == order {
                        let divisor = check(x::inverse_mod(&unit, p))?;
                        field.mul(&field.mul(&entry.num, &divisor)?, &scale)
                    } else {
                        Ok(Vec::new())
                    }
                })
                .collect::<Checked<Vec<_>>>()
        })
        .collect::<Checked<Vec<_>>>()?;
    pole_bound(order, density, leading, field)
}

fn infinity(
    a: &[Vec<Frac>],
    b: &[Frac],
) -> Checked<Option<usize>> {
    let degree = |value: &Frac| {
        rational_rde::degree_at_infinity(value)
            .map(|n| n + 2)
            .unwrap_or(0)
    };
    let order = a.iter().flatten().map(degree).max().unwrap_or(0).max(0);
    let density = b.iter().map(degree).max().unwrap_or(0).max(0);
    if order == 0 {
        return Ok(Some(
            usize::try_from(density.saturating_sub(1).max(0)).map_err(|_| RdeError::Budget)?,
        ));
    }
    // In z=1/x both sides of the differential equation gain -1/z^2.
    // The additional negative in a simple-pole indicial matrix cancels it.
    let leading = a
        .iter()
        .map(|row| {
            row.iter()
                .map(|entry| {
                    if degree(entry) != order || entry.is_zero() {
                        return Ok(Vec::new());
                    }
                    let coefficient = check(entry.num.last())? / check(entry.den.last())?;
                    Ok(vec![if order == 1 {
                        coefficient
                    } else {
                        -coefficient
                    }])
                })
                .collect::<Checked<Vec<_>>>()
        })
        .collect::<Checked<Vec<_>>>()?;
    let z = [Q::zero(), Q::one()];
    pole_bound(order, density, leading, ResidueField(&z))
}

fn pole_bound(
    order: i64,
    density: i64,
    mut leading: Vec<Vec<QPoly>>,
    field: ResidueField<'_>,
) -> Checked<Option<usize>> {
    let forced =
        usize::try_from(density.saturating_sub(order).max(0)).map_err(|_| RdeError::Budget)?;
    if order == 1 {
        let resonance = field.largest_resonance(&leading)?;
        return Ok(Some(forced.max(resonance)));
    }
    Ok(field.invertible(&mut leading)?.then_some(forced))
}

#[derive(Clone, Copy)]
struct ResidueField<'a>(&'a [Q]);

impl ResidueField<'_> {
    fn mul(
        &self,
        a: &[Q],
        b: &[Q],
    ) -> Checked<QPoly> {
        if a.is_empty() || b.is_empty() {
            return Ok(Vec::new());
        }
        check(x::rem(&x::mul(a, b), self.0))
    }

    fn invertible(
        &self,
        matrix: &mut [Vec<QPoly>],
    ) -> Checked<bool> {
        for column in 0..matrix.len() {
            checkpoint()?;
            let Some(pivot) = (column..matrix.len()).find(|&row| !matrix[row][column].is_empty())
            else {
                return Ok(false);
            };
            matrix.swap(pivot, column);
            let (done, rest) = matrix.split_at_mut(column + 1);
            let pivot = done.last().ok_or(RdeError::Arithmetic)?;
            let inverse = check(x::inverse_mod(&pivot[column], self.0))?;
            for row in rest {
                let scale = self.mul(&row[column], &inverse)?;
                for (value, lead) in row.iter_mut().zip(pivot).skip(column) {
                    *value = x::sub(value, &self.mul(&scale, lead)?);
                }
            }
        }
        Ok(true)
    }

    fn largest_resonance(
        &self,
        matrix: &[Vec<QPoly>],
    ) -> Checked<usize> {
        let mut power = matrix.to_vec();
        let mut traces = Vec::new();
        let mut coefficients = vec![vec![Q::one()]];
        for k in 1..=matrix.len() {
            checkpoint()?;
            let trace = power
                .iter()
                .enumerate()
                .fold(Vec::new(), |sum, (row, entries)| {
                    x::add(&sum, &entries[row])
                });
            traces.push(trace);
            let sum = coefficients
                .iter()
                .zip(traces.iter().rev())
                .try_fold(Vec::new(), |sum, (c, t)| {
                    Ok::<_, RdeError>(x::add(&sum, &self.mul(c, t)?))
                })?;
            coefficients.push(x::scale(&sum, &(-Q::one() / Q::from_integer(k.into()))));
            if k < matrix.len() {
                power = self.product(&power, matrix)?;
            }
        }
        let common = (0..self.0.len().saturating_sub(1)).fold(Vec::new(), |common, i| {
            let coordinate = coefficients
                .iter()
                .rev()
                .map(|p| p.get(i).cloned().unwrap_or_else(Q::zero))
                .collect::<QPoly>();
            x::gcd(&common, &coordinate)
        });
        largest_positive_root(&common)
    }

    fn product(
        &self,
        a: &[Vec<QPoly>],
        b: &[Vec<QPoly>],
    ) -> Checked<Vec<Vec<QPoly>>> {
        let mut result = vec![vec![Vec::new(); a.len()]; a.len()];
        for (row, output) in a.iter().zip(&mut result) {
            for (value, next) in row.iter().zip(b).filter(|(value, _)| !value.is_empty()) {
                for (out, coefficient) in output.iter_mut().zip(next) {
                    *out = x::add(out, &self.mul(value, coefficient)?);
                }
            }
        }
        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(values: &[i64]) -> QPoly {
        values.iter().map(|&v| Q::from_integer(v.into())).collect()
    }

    #[test]
    fn simple_poles_use_joint_indicial_eigenvalues() {
        let factor = p(&[1, 0, 1]);
        let rate = |scale: i64| Frac::new(&p(&[0, 2 * scale]), &factor).unwrap();
        let zero = Frac::zero();
        let a = vec![vec![rate(-1), rate(2)], vec![zero.clone(), rate(-3)]];
        let rhs = vec![zero; 2];
        let bounds = bounds(&a, &rhs, std::slice::from_ref(&factor))
            .unwrap()
            .unwrap();
        assert_eq!(bounds[0].denominator, x::pow(&factor, 3));
        assert_eq!(bounds[0].numerator_degree, 6);
        assert!(super::super::solve_homogeneous(&a).unwrap().is_some());
    }

    #[test]
    fn infinity_retains_the_joint_resonant_polynomial_modes() {
        let denominator = p(&[0, 1]);
        let rate = |scale: i64| Frac::new(&p(&[scale]), &denominator).unwrap();
        let zero = Frac::zero();
        let a = vec![vec![rate(2), rate(1)], vec![zero.clone(), rate(1)]];
        let rhs = vec![zero; 2];
        let bounds = bounds(&a, &rhs, &[denominator]).unwrap().unwrap();
        assert_eq!(bounds[0].denominator, p(&[1]));
        assert_eq!(bounds[0].numerator_degree, 2);
    }

    #[test]
    fn irregular_poles_need_an_invertible_leading_matrix() {
        let factor = p(&[-1, 1]);
        let square = x::pow(&factor, 2);
        let zero = Frac::zero();
        let pole = Frac::new(&p(&[1]), &square).unwrap();
        let a = vec![
            vec![zero.clone(), pole.clone()],
            vec![pole.clone(), pole.clone()],
        ];
        let density = Frac::new(&p(&[1]), &x::pow(&factor, 3)).unwrap();
        let bounds = bounds(
            &a,
            &[density.clone(), zero.clone()],
            std::slice::from_ref(&factor),
        )
        .unwrap()
        .unwrap();
        assert_eq!(bounds[0].denominator, factor);
        let singular = vec![vec![zero.clone(), pole], vec![zero.clone(), zero.clone()]];
        assert!(
            super::bounds(&singular, &[density, zero], &[factor])
                .unwrap()
                .is_none()
        );
    }
}
