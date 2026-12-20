//! Direct local bounds for a rational differential system.
//!
//! For a solution with largest pole order m, the top coefficients of all
//! coordinates form a nonzero vector. At a regular place, differentiation
//! dominates the matrix term. At a simple pole, the vector satisfies the
//! indicial matrix equation unless the right-hand side already bounds m.
//! At a multiple pole an invertible leading matrix dominates the derivative.
//! For singular leading matrices, an assignment-based shear produces a
//! generalized indicial pencil. A singular pencil leaves the scalar
//! annihilator route available.

mod shear;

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
    let mut denominators = vec![vec![Q::one()]; b.len()];
    for p in factors {
        checkpoint()?;
        let orders = match finite(a, b, p)? {
            | Some(order) => vec![order; b.len()],
            | None => {
                let Some(orders) = shear::orders(a, b, Some(p))? else {
                    return Ok(None);
                };
                orders
            },
        };
        // Most coordinates share an order. Cache each exact power once.
        let mut powers = std::collections::BTreeMap::new();
        for (denominator, order) in denominators.iter_mut().zip(orders) {
            if order == 0 {
                continue;
            }
            let degrees = p.len().saturating_sub(1).saturating_mul(order);
            if denominator.len().saturating_sub(1).saturating_add(degrees) > MAX_DEGREE {
                return Err(RdeError::Budget);
            }
            let exponent = u32::try_from(order).map_err(|_| RdeError::Budget)?;
            let power = powers
                .entry(exponent)
                .or_insert_with(|| x::pow(p, exponent));
            *denominator = x::mul(denominator, power);
        }
    }
    let growth = match infinity(a, b)? {
        | Some(order) => vec![order; b.len()],
        | None => {
            let Some(orders) = shear::orders(a, b, None)? else {
                return Ok(None);
            };
            orders
        },
    };
    denominators
        .into_iter()
        .zip(growth)
        .map(|(denominator, order)| {
            let numerator_degree = denominator.len().saturating_sub(1).saturating_add(order);
            if numerator_degree > MAX_DEGREE {
                return Err(RdeError::Budget);
            }
            Ok(Bound {
                denominator,
                numerator_degree,
            })
        })
        .collect::<Checked<Vec<_>>>()
        .map(Some)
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
    let degree = |value: &Frac| rational_rde::degree_at_infinity(value).map_or(0, |n| n + 2);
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
    Ok((!field.determinant(&mut leading)?.is_empty()).then_some(forced))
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

    fn determinant(
        &self,
        matrix: &mut [Vec<QPoly>],
    ) -> Checked<QPoly> {
        let mut determinant = vec![Q::one()];
        for column in 0..matrix.len() {
            checkpoint()?;
            let Some(pivot) = (column..matrix.len()).find(|&row| !matrix[row][column].is_empty())
            else {
                return Ok(Vec::new());
            };
            if pivot != column {
                determinant = x::neg(&determinant);
                matrix.swap(pivot, column);
            }
            let (done, rest) = matrix.split_at_mut(column + 1);
            let pivot = done.last().ok_or(RdeError::Arithmetic)?;
            determinant = self.mul(&determinant, &pivot[column])?;
            if rest.is_empty() {
                break;
            }
            let inverse = check(x::inverse_mod(&pivot[column], self.0))?;
            for row in rest {
                let scale = self.mul(&row[column], &inverse)?;
                for (value, lead) in row.iter_mut().zip(pivot).skip(column) {
                    *value = x::sub(value, &self.mul(&scale, lead)?);
                }
            }
        }
        Ok(determinant)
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
    fn irregular_poles_with_invertible_and_sheared_leading_matrices() {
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
        let sheared = super::bounds(&singular, &[density, zero], std::slice::from_ref(&factor))
            .unwrap()
            .unwrap();
        assert_eq!(sheared[0].denominator, square);
        assert_eq!(sheared[1].denominator, factor);
    }

    #[test]
    fn coupled_shear_at_algebraic_place_and_infinity() {
        // In the coordinate p, the modes are (p^-3,-3p^-2) and
        // (p^2,2p^3). Both original leading matrices are singular.
        let factor = p(&[1, 0, 1]);
        let a = vec![
            vec![
                Frac::zero(),
                Frac::new(&p(&[0, 2]), &x::pow(&factor, 2)).unwrap(),
            ],
            vec![Frac::polynomial(&p(&[0, 12])), Frac::zero()],
        ];
        let b = vec![Frac::zero(); 2];
        let section = bounds(&a, &b, std::slice::from_ref(&factor))
            .unwrap()
            .unwrap();
        assert_eq!(section[0].denominator, x::pow(&factor, 3));
        assert_eq!(section[1].denominator, x::pow(&factor, 2));
        assert_eq!(section[0].numerator_degree, 10);
        assert_eq!(section[1].numerator_degree, 10);
        let solution = super::super::solve_homogeneous(&a).unwrap().unwrap();
        assert!(solution.iter().any(|v| !v.is_zero()));
        super::super::verify_solution(&a, &b, &[], &solution).unwrap();
    }

    #[test]
    fn irregular_cycle_has_a_regular_constant_determinant() {
        // The optimal matching is off-diagonal. One row still has
        // positive excess after shifting, but det L(m) = -1.
        let t = p(&[0, 1]);
        let cube = x::pow(&t, 3);
        let a = vec![
            vec![Frac::zero(), Frac::new(&p(&[1]), &cube).unwrap()],
            vec![Frac::constant(Q::one()), Frac::zero()],
        ];
        let b = vec![
            Frac::new(&p(&[-2]), &cube).unwrap(),
            Frac::new(&p(&[-1]), &x::pow(&t, 2)).unwrap(),
        ];
        let section = bounds(&a, &b, std::slice::from_ref(&t)).unwrap().unwrap();
        assert_eq!(section[0].denominator, x::pow(&t, 2));
        assert_eq!(section[1].denominator, t);
        let solution = super::super::solve(&a, &b).unwrap().unwrap();
        super::super::verify_solution(&a, &b, &[], &solution).unwrap();
    }

    #[test]
    fn incompatible_resonant_forcing_replays_the_direct_certificate() {
        let t = p(&[0, 1]);
        let a = vec![
            vec![Frac::zero(), Frac::new(&p(&[1]), &x::pow(&t, 2)).unwrap()],
            vec![Frac::polynomial(&p(&[6])), Frac::zero()],
        ];
        // (x^-4,0) would require a vector mapping to (-1,0)
        // under the singular [[3,1],[6,2]] indicial matrix.
        let b = vec![Frac::new(&p(&[1]), &x::pow(&t, 4)).unwrap(), Frac::zero()];
        let proof = super::super::SystemInconsistency::prove(&a, &b, &[])
            .unwrap()
            .unwrap();
        assert!(matches!(proof.bounds, super::super::BoundMethod::Direct));
        assert!(proof.check(&a, &b, &[]).unwrap());
        assert!(!proof.check(&a, &[Frac::zero(), Frac::zero()], &[]).unwrap());
    }

    #[test]
    fn identically_singular_pencil_is_inconclusive() {
        let t = p(&[0, 1]);
        let entry = Frac::new(&p(&[1]), &x::pow(&t, 2)).unwrap();
        let a = vec![vec![entry; 2]; 2];
        assert!(
            bounds(&a, &[Frac::zero(), Frac::zero()], &[t])
                .unwrap()
                .is_none()
        );
    }
}
