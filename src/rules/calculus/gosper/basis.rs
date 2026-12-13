//! Balanced changes of basis on the integer lattice. Internal products
//! are discarded after each merge, so no complete tree is held in RAM.

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::One;
use num_traits::Zero;

use super::check;
use crate::rules::poly::univariate;
use crate::rules::poly::univariate::QPoly;

const LEAF: usize = 32;

pub(super) fn integer(i: usize) -> BigRational {
    BigRational::from_integer(BigInt::from(i))
}

fn product(
    start: usize,
    n: usize,
) -> Result<QPoly, String> {
    check()?;
    if n == 1 {
        return Ok(vec![-integer(start), BigRational::one()]);
    }
    let m = n / 2;
    Ok(univariate::mul(
        &product(start, m)?,
        &product(start + m, n - m)?,
    ))
}

/// Polynomial division at a split gives the Newton coefficients of
/// the lower block as a remainder. The quotient uses the next grid.
pub(super) fn falling(
    p: &[BigRational],
    start: usize,
) -> Result<QPoly, String> {
    check()?;
    if p.len() <= LEAF {
        return Ok(horner(p, start, true));
    }
    let m = p.len() / 2;
    let (q, r) =
        univariate::divrem(p, &product(start, m)?).ok_or("Gosper Newton conversion failed")?;
    if r.len() > m || q.len() > p.len() - m {
        return Err("Gosper Newton conversion degree mismatch".to_owned());
    }
    let mut out = falling(&r, start)?;
    out.resize(m, BigRational::zero());
    out.extend(falling(&q, start + m)?);
    out.resize(p.len(), BigRational::zero());
    Ok(out)
}

fn expand(
    p: &[BigRational],
    start: usize,
) -> Result<QPoly, String> {
    check()?;
    if p.len() <= LEAF {
        return Ok(horner(p, start, false));
    }
    let m = p.len() / 2;
    let low = expand(&p[..m], start)?;
    let high = expand(&p[m..], start + m)?;
    Ok(univariate::add(
        &low,
        &univariate::mul(&product(start, m)?, &high),
    ))
}

pub(super) fn monomial(p: &[BigRational]) -> Result<QPoly, String> {
    expand(p, 0)
}

/// Horner transitions k `E_j` = E_{j+1} + (start+j) `E_j` on the
/// local grid, or (k-start-i)k^j = k^{j+1}-(start+i)k^j in reverse.
fn horner(
    p: &[BigRational],
    start: usize,
    forward: bool,
) -> QPoly {
    let mut out = vec![BigRational::zero(); p.len()];
    for (i, c) in p.iter().enumerate().rev() {
        for j in (0..p.len() - 1 - i).rev() {
            let old = std::mem::take(&mut out[j]);
            if !old.is_zero() {
                let factor = if forward {
                    integer(start + j)
                } else {
                    -integer(start + i)
                };
                out[j] = &old * factor;
                out[j + 1] += old;
            }
        }
        out[0] += c;
    }
    out
}

#[derive(Clone, Copy)]
enum Transform {
    Stirling,
    Pascal,
}

/// Binary splitting of the generating series with one factor `D_i` per
/// coefficient. Stirling: sum `w_i` z^i / prod_{j=1}^i (1-jz).
/// Pascal: sum `w_i` z^i / (1-z)^(i+1). Both use D(0) = 1.
fn split(
    values: &[BigRational],
    start: usize,
    transform: Transform,
) -> Result<(QPoly, QPoly), String> {
    check()?;
    if let [v] = values {
        let factor = match transform {
            | Transform::Stirling => integer(start + 1),
            | Transform::Pascal => BigRational::one(),
        };
        let d = vec![BigRational::one(), -factor];
        let n = match transform {
            | Transform::Stirling => univariate::mul(&d, std::slice::from_ref(v)),
            | Transform::Pascal => vec![v.clone()],
        };
        return Ok((n, d));
    }
    let m = values.len() / 2;
    let (nl, dl) = split(&values[..m], start, transform)?;
    let (nr, dr) = split(&values[m..], start + m, transform)?;
    let mut numerator = univariate::mul(&nl, &dr);
    numerator.resize(numerator.len().max(m + nr.len()), BigRational::zero());
    for (slot, value) in numerator[m..].iter_mut().zip(nr) {
        *slot += value;
    }
    Ok((numerator, univariate::mul(&dl, &dr)))
}

/// x^(2n-1) N(1/x) divided by x^n D(1/x) has as its quotient
/// the reversal of the first n Taylor coefficients of N/D.
fn prefix(
    values: &[BigRational],
    transform: Transform,
) -> Result<QPoly, String> {
    let n = values.len();
    let (mut numerator, mut denominator) = split(values, 0, transform)?;
    numerator.resize(2 * n, BigRational::zero());
    numerator.reverse();
    denominator.reverse();
    let (mut quotient, rem) = univariate::divrem(&numerator, &denominator)
        .ok_or("Gosper transposed basis conversion failed")?;
    if quotient.len() > n || rem.len() > n {
        return Err("Gosper transposed basis conversion degree mismatch".to_owned());
    }
    quotient.resize(n, BigRational::zero());
    quotient.reverse();
    Ok(quotient)
}

pub(super) fn dual(mut witness: QPoly) -> Result<QPoly, String> {
    if witness.len() > LEAF {
        return prefix(&witness, Transform::Stirling);
    }
    let mut monomial = Vec::with_capacity(witness.len());
    for end in (1..=witness.len()).rev() {
        monomial.push(witness[0].clone());
        for i in 0..end - 1 {
            witness[i] = &witness[i + 1] + &witness[i] * integer(i);
        }
    }
    Ok(monomial)
}

/// Return the pairings of v with a(k) (k+1)^i for i=0..=degree.
/// Reverse multiplication gives the moments against a(k) k^i.
/// The binomial theorem gives the shifted moments in one Pascal transform.
pub(super) fn moments(
    a: &[BigRational],
    v: &[BigRational],
    degree: usize,
    shifted: bool,
) -> Result<QPoly, String> {
    let reversed: QPoly = a.iter().rev().cloned().collect();
    let mut product = univariate::mul(&reversed, v);
    product.resize(a.len() + degree, BigRational::zero());
    let values = product.split_off(a.len() - 1);
    if shifted {
        prefix(&values, Transform::Pascal)
    } else {
        Ok(values)
    }
}
