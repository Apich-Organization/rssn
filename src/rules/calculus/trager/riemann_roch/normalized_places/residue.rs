//! Exact closed residue points of an étale polynomial over an admitted
//! number field. The general decomposition uses a primitive element of the
//! finite étale rational algebra and checked factorization over `Q`.

#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    reason = "the indices are bounded by checked algebra and polynomial dimensions"
)]

use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::One;
use num_traits::Zero;

use crate::kernels::sparse_exact::Rationals;
use crate::kernels::sparse_exact::Solution;
use crate::kernels::sparse_exact::SparseMat;
use crate::kernels::sparse_exact::{
    self,
};
use crate::rules::poly::univariate as poly;

use super::super::coefficients::Coefficients;
use super::super::coefficients::Polynomials;
use super::super::coefficients::trim;
use super::LocalBudget;
use super::Number;
use super::NumberField;
use super::Q;
use super::Stop;
use super::checkpoint;

pub(super) struct Embedding {
    pub(super) field: NumberField,
    pub(super) previous_generator: Number,
    pub(super) root: Number,
}

impl Embedding {
    pub(super) fn lift(
        &self,
        value: &Number,
    ) -> Number {
        evaluate_rationals(&self.field, value.coordinates(), &self.previous_generator)
    }
}

pub(super) fn monic_root(
    polynomial: &[Q],
    budget: LocalBudget,
) -> Result<(NumberField, Number), Stop> {
    let n = polynomial.len().checked_sub(1).ok_or(Stop::Unsupported)?;
    if n == 0
        || !polynomial.last().is_some_and(One::is_one)
        || polynomial.iter().any(|q| q.denom() <= &BigInt::zero())
    {
        return Err(Stop::Unsupported);
    }
    if n > budget.residue_degree {
        return Err(Stop::Budget);
    }
    let common = polynomial
        .iter()
        .fold(BigInt::one(), |d, q| d.lcm(q.denom()));
    let mut power = BigInt::one();
    let mut generator = Vec::with_capacity(n + 1);
    for coefficient in polynomial.iter().rev() {
        let scaled = coefficient * &power;
        if !scaled.is_integer() {
            return Err(Stop::Arithmetic);
        }
        generator.push(scaled.to_integer());
        power *= &common;
    }
    generator.reverse();
    let field = NumberField::new(generator)?;
    let root = field.constant(&[Q::zero(), Q::new(BigInt::one(), common)])?;
    Ok((field, root))
}

/// The `e`-th square-free factor contains exactly the roots of multiplicity `e`.
pub(super) fn square_free(
    field: &NumberField,
    polynomial: &[Number],
) -> Result<Vec<(Vec<Number>, usize)>, Stop> {
    let p = Polynomials(field);
    let mut repeated = p
        .gcd(polynomial, &p.derivative(polynomial))
        .ok_or(Stop::Arithmetic)?;
    let mut rest = p.div_exact(polynomial, &repeated).ok_or(Stop::Arithmetic)?;
    let mut result = Vec::new();
    let mut order = 1;
    while rest.len() > 1 {
        checkpoint()?;
        let overlap = p.gcd(&rest, &repeated).ok_or(Stop::Arithmetic)?;
        let square_free = p.div_exact(&rest, &overlap).ok_or(Stop::Arithmetic)?;
        if square_free.len() > 1 {
            result.push((square_free, order));
        }
        rest = overlap;
        repeated = p.div_exact(&repeated, &rest).ok_or(Stop::Arithmetic)?;
        order += 1;
    }
    Ok(result)
}

pub(super) fn closed_points(
    field: &NumberField,
    square_free: &[Number],
    budget: LocalBudget,
) -> Result<Vec<Embedding>, Stop> {
    let old_degree = field.generator().len() - 1;
    let polynomial_degree = square_free.len().checked_sub(1).ok_or(Stop::Unsupported)?;
    if polynomial_degree == 0 {
        return Ok(Vec::new());
    }
    let one = field.embed(Q::one());
    if square_free.last() != Some(&one) {
        return Err(Stop::Arithmetic);
    }
    let old_generator = field.constant(&[Q::zero(), Q::one()])?;
    let zero = field.embed(Q::zero());
    if let [constant, _] = square_free {
        return Ok(vec![Embedding {
            field: field.clone(),
            previous_generator: old_generator,
            root: field.sub(&zero, constant),
        }]);
    }
    let dimension = old_degree
        .checked_mul(polynomial_degree)
        .ok_or(Stop::Budget)?;
    if dimension > budget.residue_degree {
        return Err(Stop::Budget);
    }
    if old_degree == 1 {
        let rational: Vec<_> = square_free
            .iter()
            .map(|x| x.coordinates().first().cloned().unwrap_or_else(Q::zero))
            .collect();
        let roots = factor_square_free(&rational, budget)?;
        let previous_generator = old_generator
            .coordinates()
            .first()
            .cloned()
            .unwrap_or_else(Q::zero);
        return Ok(roots
            .into_iter()
            .map(|(field, root)| {
                Embedding {
                    previous_generator: field.embed(previous_generator.clone()),
                    field,
                    root,
                }
            })
            .collect());
    }
    if dimension.checked_mul(dimension).ok_or(Stop::Budget)? > budget.matrix_entries {
        return Err(Stop::Budget);
    }
    // Distinct embeddings of the étale algebra disagree on at least one of
    // (old_generator, Y). Each pair forbids at most one integer multiplier.
    let search_end = dimension.checked_mul(dimension - 1).ok_or(Stop::Budget)? / 2;
    for multiplier in 0..=search_end {
        checkpoint()?;
        let scalar = Q::from_integer(multiplier.into());
        let shift = field.mul(&old_generator, &field.embed(scalar.clone()));
        let mut current = vec![zero.clone(); polynomial_degree];
        current[0] = one.clone();
        let mut rows = vec![Vec::new(); dimension];
        for column in 0..dimension {
            for (row, value) in flatten(&current, old_degree).into_iter().enumerate() {
                if !value.is_zero() {
                    rows[row].push((column, value));
                }
            }
            current = times_generator(field, square_free, &shift, &current);
        }
        let matrix = SparseMat {
            rows: dimension,
            cols: dimension,
            data: rows,
        };
        let target = flatten(&current, old_degree);
        let Some(relation) = unique_solution(&matrix, &target) else {
            continue;
        };
        let mut old_target = vec![zero.clone(); polynomial_degree];
        old_target[0] = old_generator.clone();
        let prior =
            unique_solution(&matrix, &flatten(&old_target, old_degree)).ok_or(Stop::Arithmetic)?;
        let mut primitive: Vec<_> = relation.into_iter().map(|q| -q).collect();
        primitive.push(Q::one());
        let factors = factor_square_free(&primitive, budget)?;
        let points: Vec<_> = factors
            .into_iter()
            .map(|(new_field, generator)| {
                let previous_generator = evaluate_rationals(&new_field, &prior, &generator);
                let root = new_field.sub(
                    &generator,
                    &new_field.mul(&new_field.embed(scalar.clone()), &previous_generator),
                );
                Embedding {
                    field: new_field,
                    previous_generator,
                    root,
                }
            })
            .collect();
        let old_polynomial: Vec<_> = field
            .generator()
            .iter()
            .cloned()
            .map(Q::from_integer)
            .collect();
        let mut covered = 0usize;
        for branch in &points {
            let mapped: Vec<_> = square_free.iter().map(|value| branch.lift(value)).collect();
            if !branch.field.is_zero(&evaluate_rationals(
                &branch.field,
                &old_polynomial,
                &branch.previous_generator,
            )) || !branch
                .field
                .is_zero(&evaluate(&branch.field, &mapped, &branch.root))
            {
                return Err(Stop::Arithmetic);
            }
            covered = covered
                .checked_add(branch.field.generator().len() - 1)
                .ok_or(Stop::Budget)?;
        }
        if covered != dimension {
            return Err(Stop::Arithmetic);
        }
        return Ok(points);
    }
    Err(Stop::Arithmetic)
}

fn factor_square_free(
    polynomial: &[Q],
    budget: LocalBudget,
) -> Result<Vec<(NumberField, Number)>, Stop> {
    let factorization = poly::factor_checked(polynomial);
    checkpoint()?;
    let (_, factors) = factorization.ok_or(Stop::Unsupported)?;
    let mut result = Vec::new();
    let mut degree = 0;
    for (factor, order) in factors {
        if order != 1 || factor.len() < 2 {
            return Err(Stop::Arithmetic);
        }
        degree += factor.len() - 1;
        let rational: Vec<_> = factor.into_iter().map(Q::from_integer).collect();
        result.push(monic_root(&poly::monic(&rational), budget)?);
    }
    if degree + 1 != polynomial.len() {
        return Err(Stop::Arithmetic);
    }
    Ok(result)
}

fn times_generator(
    field: &NumberField,
    modulus: &[Number],
    shift: &Number,
    current: &[Number],
) -> Vec<Number> {
    let last = &current[current.len() - 1];
    current
        .iter()
        .enumerate()
        .map(|(index, value)| {
            let scaled = field.mul(shift, value);
            let shifted = if index == 0 {
                scaled
            } else {
                field.add(&scaled, &current[index - 1])
            };
            field.sub(&shifted, &field.mul(last, &modulus[index]))
        })
        .collect()
}

fn flatten(
    value: &[Number],
    residue_degree: usize,
) -> Vec<Q> {
    value
        .iter()
        .flat_map(|coefficient| {
            coefficient
                .coordinates()
                .iter()
                .cloned()
                .chain(std::iter::repeat_n(
                    Q::zero(),
                    residue_degree - coefficient.coordinates().len(),
                ))
        })
        .collect()
}

fn unique_solution(
    matrix: &SparseMat<Q>,
    target: &[Q],
) -> Option<Vec<Q>> {
    match sparse_exact::solve(&mut Rationals, matrix, target)? {
        | Solution::Family {
            particular,
            nullspace,
        } if nullspace.is_empty() => Some(particular),
        | _ => None,
    }
}

fn evaluate_rationals(
    field: &NumberField,
    coefficients: &[Q],
    value: &Number,
) -> Number {
    coefficients
        .iter()
        .rev()
        .fold(field.embed(Q::zero()), |acc, coef| {
            field.add(&field.mul(&acc, value), &field.embed(coef.clone()))
        })
}

pub(super) fn evaluate(
    field: &NumberField,
    coefficients: &[Number],
    value: &Number,
) -> Number {
    coefficients
        .iter()
        .rev()
        .fold(field.embed(Q::zero()), |acc, coef| {
            field.add(&field.mul(&acc, value), coef)
        })
}

pub(super) fn monic(
    field: &NumberField,
    mut polynomial: Vec<Number>,
) -> Result<Vec<Number>, Stop> {
    trim(field, &mut polynomial);
    let leading = polynomial.last().ok_or(Stop::Arithmetic)?;
    let inverse = field.inverse(leading).ok_or(Stop::Arithmetic)?;
    Ok(polynomial
        .into_iter()
        .map(|q| field.mul(&q, &inverse))
        .collect())
}
