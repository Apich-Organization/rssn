//! A streaming primal/dual reduction of Lx = a(k)x(k+1) - r(k)x(k).
//! Write `E_i` = k(k-1)…(k-i+1). For i > 0,
//! L `E_i` = [(k+1)(a-r)+i r] E_{i-1}. Thus column i needs at
//! most max(deg a,deg r)+2 slots. At most one leading pivot vanishes.
//! Track this free coefficient affinely until all constraints are known.

use num_rational::BigRational;
use num_traits::One;
use num_traits::Zero;

use super::basis;
use super::basis::integer;
use super::check;
use super::dense_length;
use super::trim;
use crate::rules::poly::univariate;
use crate::rules::poly::univariate::QPoly;

pub(super) enum Reduction {
    Solution(QPoly),
    Obstruction(QPoly),
}

struct Column {
    first: usize,
    pivot: Option<usize>,
    values: QPoly,
}

struct Operator<'a> {
    r: &'a [BigRational],
    difference: QPoly,
    shifted_difference: QPoly,
    width: usize,
    matched: bool,
}

impl<'a> Operator<'a> {
    fn new(
        a: &[BigRational],
        r: &'a [BigRational],
    ) -> Self {
        let difference = univariate::sub(a, r);
        let width = a.len().max(r.len());
        let shifted_difference =
            univariate::mul(&difference, &[BigRational::one(), BigRational::one()]);
        Self {
            r,
            matched: difference.len() < width,
            difference,
            shifted_difference,
            width,
        }
    }

    fn column(
        &self,
        i: usize,
    ) -> Result<Column, String> {
        let first = i.saturating_sub(1);
        let local = if i == 0 {
            self.difference.clone()
        } else {
            univariate::add(
                &self.shifted_difference,
                &univariate::mul(self.r, &[integer(i)]),
            )
        };
        let nominal_end = i + self.width - usize::from(self.matched);
        // For constant a == r, column zero is identically zero and
        // nominal_end is zero. It never needs a pivot.
        let pivot = if local.is_empty() || first + local.len() != nominal_end {
            None
        } else {
            Some(nominal_end - 1)
        };
        Ok(Column {
            first,
            pivot,
            values: basis::falling(&local, first)?,
        })
    }
}

/// Solve residual + parameter * direction = 0. If two rows prescribe
/// incompatible values, their two-by-two minor is a separating functional.
fn close(
    residual: &[BigRational],
    direction: &[BigRational],
) -> Result<BigRational, QPoly> {
    if let Some(i) = direction.iter().position(|v| !v.is_zero()) {
        let parameter = -&residual[i] / &direction[i];
        if let Some(j) = residual
            .iter()
            .zip(direction)
            .position(|(r, h)| !(r + h * &parameter).is_zero())
        {
            let mut witness = vec![BigRational::zero(); residual.len()];
            witness[j] = direction[i].clone();
            witness[i] = -&direction[j];
            return Err(witness);
        }
        Ok(parameter)
    } else if let Some(j) = residual.iter().position(|v| !v.is_zero()) {
        let mut witness = vec![BigRational::zero(); residual.len()];
        witness[j] = BigRational::one();
        Err(witness)
    } else {
        Ok(BigRational::zero())
    }
}

/// Reverse the eliminations using their transposes. The free column
/// is annihilated because the witness from close annihilates direction.
/// Translate back to the public monomial dual by applying multiplication
/// by k in the transposed falling basis repeatedly, starting at `E_0`.
fn lift_dual(
    operator: &Operator<'_>,
    degree: usize,
    mut witness: QPoly,
) -> Result<QPoly, String> {
    for i in 0..=degree {
        check()?;
        let col = operator.column(i)?;
        if let Some(j) = col.pivot {
            let mut dot = BigRational::zero();
            for (value, dual) in col.values.iter().zip(&witness[col.first..j]) {
                dot += value * dual;
            }
            witness[j] = -dot / &col.values[j - col.first];
        }
    }
    basis::dual(witness)
}

pub(super) fn reduce(
    a: &[BigRational],
    r: &[BigRational],
    c: &[BigRational],
    degree: usize,
) -> Result<Reduction, String> {
    check()?;
    let width = a.len().max(r.len());
    let last = (width - 1)
        .checked_add(degree)
        .ok_or("Gosper row index overflow")?
        .max(c.len() - 1);
    let rows = dense_length(last)?;
    let op = Operator::new(a, r);
    let mut residual = basis::falling(c, 0)?;
    residual.resize(rows, BigRational::zero());
    let mut direction = vec![BigRational::zero(); rows];
    let mut constant = vec![BigRational::zero(); degree + 1];
    let mut slope = vec![BigRational::zero(); degree + 1];
    let mut resonance = false;
    for i in (0..=degree).rev() {
        check()?;
        let col = op.column(i)?;
        if let Some(j) = col.pivot {
            let lead = &col.values[j - col.first];
            constant[i] = &residual[j] / lead;
            slope[i] = &direction[j] / lead;
        } else {
            if resonance {
                return Err("Gosper operator has more than one exceptional degree".to_owned());
            }
            resonance = true;
            slope[i] = BigRational::one();
        }
        for (offset, value) in col.values.iter().enumerate() {
            residual[col.first + offset] -= value * &constant[i];
            direction[col.first + offset] -= value * &slope[i];
        }
    }
    match close(&residual, &direction) {
        | Ok(parameter) => {
            if !parameter.is_zero() {
                for (u, v) in constant.iter_mut().zip(slope) {
                    *u += v * &parameter;
                }
            }
            Ok(Reduction::Solution(basis::monomial(&trim(constant))?))
        },
        | Err(witness) => Ok(Reduction::Obstruction(lift_dual(&op, degree, witness)?)),
    }
}

/// Independent monomial replay. `A_i` = L(k^i) satisfies
/// A_{i+1} = (k+1) `A_i` + k^i r. No solver basis or stored matrix
/// participates in this check.
pub(super) fn verify_dual(
    a: &[BigRational],
    r: &[BigRational],
    c: &[BigRational],
    degree: usize,
    dual: &[BigRational],
) -> Result<(), String> {
    let width = a.len().max(r.len());
    let rows = width
        .checked_add(degree)
        .ok_or("Gosper row count overflow")?
        .max(c.len());
    if dual.len() != rows {
        return Err(format!(
            "dual vector length {} does not match system row count {rows}",
            dual.len()
        ));
    }
    let rhs_dot = c
        .iter()
        .zip(dual)
        .fold(BigRational::zero(), |sum, (c, v)| sum + c * v);
    if rhs_dot.is_zero() {
        return Err("dual vector fails rhs . v != 0".to_owned());
    }
    if degree >= 32 {
        // For long vectors replay the monomial pairings directly via
        // correlating the dual with a and r, then translating by one.
        let left = basis::moments(a, dual, degree, true)?;
        let right = basis::moments(r, dual, degree, false)?;
        if let Some(col) = left.iter().zip(&right).position(|(l, r)| l != r) {
            return Err(format!("dual vector fails A^T v == 0 at column {col}"));
        }
        return Ok(());
    }
    let mut column = univariate::sub(a, r);
    column.resize(rows, BigRational::zero());
    for i in 0..=degree {
        check()?;
        let end = width + i;
        let dot = column[..end]
            .iter()
            .zip(dual)
            .fold(BigRational::zero(), |sum, (a, v)| sum + a * v);
        if !dot.is_zero() {
            return Err(format!("dual vector fails A^T v == 0 at column {i}: {dot}"));
        }
        if i < degree {
            for j in (1..=end).rev() {
                let (prior, next) = column.split_at_mut(j);
                next[0] += &prior[j - 1];
            }
            for (value, coefficient) in column[i..].iter_mut().zip(r) {
                *value += coefficient;
            }
        }
    }
    Ok(())
}
