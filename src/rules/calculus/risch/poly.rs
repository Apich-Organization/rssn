//! Generic dense polynomials over a coefficient field.
#![allow(
    // The tower arithmetic indexes coefficient vectors and shifts degrees by
    // hand; every index comes from a length that the surrounding loop just
    // checked, and a tower of two or three levels keeps the vectors short.
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    clippy::pedantic,
    clippy::nursery
)]

use super::elem::Coeff;

pub fn trim<F: Coeff>(mut p: Vec<F>) -> Vec<F> {
    while p.last().is_some_and(Coeff::is_zero) {
        p.pop();
    }
    p
}

pub fn trim_ref<F: Coeff>(p: &[F]) -> &[F] {
    let mut n = p.len();
    while n > 0 && p[n - 1].is_zero() {
        n -= 1;
    }
    &p[..n]
}

pub fn is_zero<F: Coeff>(p: &[F]) -> bool {
    trim_ref(p).is_empty()
}

pub fn degree<F: Coeff>(p: &[F]) -> Option<usize> {
    trim_ref(p).len().checked_sub(1)
}

pub fn add<F: Coeff>(
    a: &[F],
    b: &[F],
) -> Vec<F> {
    let mut out: Vec<F> = a.to_vec();
    out.resize(a.len().max(b.len()), F::zero());
    for (slot, x) in out.iter_mut().zip(b) {
        *slot = slot.add(x);
    }
    trim(out)
}

pub fn neg<F: Coeff>(a: &[F]) -> Vec<F> {
    a.iter().map(Coeff::neg).collect()
}

pub fn sub<F: Coeff>(
    a: &[F],
    b: &[F],
) -> Vec<F> {
    add(a, &neg(b))
}

pub fn scale<F: Coeff>(
    a: &[F],
    c: &F,
) -> Vec<F> {
    if c.is_zero() {
        return Vec::new();
    }
    if c.is_one() {
        return trim_ref(a).to_vec();
    }
    trim(a.iter().map(|x| x.mul(c)).collect())
}

pub fn mul<F: Coeff>(
    a: &[F],
    b: &[F],
) -> Vec<F> {
    let a = trim_ref(a);
    let b = trim_ref(b);
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    if a.len() == 1 {
        return scale(b, &a[0]);
    }
    if b.len() == 1 {
        return scale(a, &b[0]);
    }
    let mut out = vec![F::zero(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        if x.is_zero() {
            continue;
        }
        for (j, y) in b.iter().enumerate() {
            out[i + j] = out[i + j].add(&x.mul(y));
        }
    }
    trim(out)
}

pub fn divrem<F: Coeff>(
    a: &[F],
    b: &[F],
) -> Option<(Vec<F>, Vec<F>)> {
    let b = trim_ref(b);
    if b.is_empty() {
        return None;
    }
    let mut r = trim_ref(a).to_vec();
    if r.len() < b.len() {
        return Some((Vec::new(), r));
    }
    let lead = b.last()?.clone();
    let inv = lead.inv()?;
    let mut quo = vec![F::zero(); r.len() - b.len() + 1];
    while r.len() >= b.len() {
        let d = r.len() - b.len();
        let c = r.last()?.mul(&inv);
        quo[d] = c.clone();
        for (i, bc) in b.iter().enumerate() {
            r[d + i] = r[d + i].sub(&c.mul(bc));
        }
        while r.last().is_some_and(Coeff::is_zero) {
            r.pop();
        }
        // Exact division must cancel its leading term. In particular,
        // bounded coefficient fields may signal unfinished arithmetic.
        if r.len() >= d + b.len() || r.iter().any(Coeff::exceeds_size_limit) {
            return None;
        }
        if d == 0 {
            break;
        }
    }
    Some((trim(quo), trim(r)))
}

pub fn exact_div<F: Coeff>(
    a: &[F],
    b: &[F],
) -> Option<Vec<F>> {
    let (quo, rem) = divrem(a, b)?;
    if rem.is_empty() {
        Some(quo)
    } else {
        None
    }
}

/// Inverse of `a` in the quotient by `modulus`, certified by the extended
/// Euclidean identity. A nonunit has no inverse in that quotient.
pub fn inverse_mod<F: Coeff>(
    a: &[F],
    modulus: &[F],
) -> Option<Vec<F>> {
    let mut left = trim_ref(modulus).to_vec();
    let mut right = divrem(a, &left)?.1;
    let mut lcoef = Vec::new();
    let mut rcoef = vec![F::one()];
    while !right.is_empty() {
        crate::cancellation::checkpoint().ok()?;
        if right.iter().any(Coeff::exceeds_size_limit)
            || rcoef.iter().any(Coeff::exceeds_size_limit)
        {
            return None;
        }
        if let [unit] = right.as_slice() {
            let inverse = scale(&rcoef, &unit.inv()?);
            return Some(divrem(&inverse, modulus)?.1);
        }
        let (quotient, remainder) = divrem(&left, &right)?;
        let coefficient = sub(&lcoef, &mul(&quotient, &rcoef));
        (left, right) = (right, remainder);
        (lcoef, rcoef) = (rcoef, coefficient);
    }
    let [lead] = left.as_slice() else { return None };
    Some(divrem(&scale(&lcoef, &lead.inv()?), modulus)?.1)
}

/// Minimal polynomial of an element in the finite residue algebra F[x]/p.
/// Incremental elimination of powers avoids repeated resultant evaluation
/// or factorization over the coefficient field.
pub fn residue_minimal_polynomial<F: Coeff>(
    residue: &[F],
    modulus: &[F],
    max_degree: usize,
) -> Option<Vec<F>> {
    let one = F::one();
    if residue.len() <= 1 {
        return Some(vec![residue.first().map_or_else(F::zero, Coeff::neg), one]);
    }
    let dimension = degree(modulus)?;
    if dimension > max_degree {
        return None;
    }
    let mut basis: Vec<(usize, Vec<F>, Vec<F>)> = Vec::new();
    let mut power = vec![one.clone()];
    for index in 0..=dimension {
        crate::cancellation::checkpoint().ok()?;
        let mut row = power.clone();
        let mut relation = vec![F::zero(); index];
        relation.push(one.clone());
        for (pivot, values, coefficients) in &basis {
            if let Some(coefficient) = row.get(*pivot).filter(|c| !c.is_zero()) {
                relation = sub(&relation, &scale(coefficients, coefficient));
                row = sub(&row, &scale(values, coefficient));
            }
        }
        let Some(pivot) = degree(&row) else {
            return Some(relation);
        };
        let inverse = row.get(pivot)?.inv()?;
        basis.push((pivot, scale(&row, &inverse), scale(&relation, &inverse)));
        power = divrem(&mul(&power, residue), modulus)?.1;
    }
    None
}

pub fn monic<F: Coeff>(p: &[F]) -> Vec<F> {
    let p = trim_ref(p);
    match p.last() {
        | Some(lead) => {
            if lead.is_one() {
                return p.to_vec();
            }
            match lead.inv() {
                | Some(inv) => p.iter().map(|c| c.mul(&inv)).collect(),
                | None => p.to_vec(),
            }
        },
        | None => Vec::new(),
    }
}

/// Monic gcd over the coefficient field.
pub fn gcd<F: Coeff>(
    a: &[F],
    b: &[F],
) -> Vec<F> {
    checked_gcd(a, b).unwrap_or_else(|| vec![F::one()])
}

/// A GCD suitable for reasoning about coprimeness. If polynomial division
/// fails or reaches its limit, report failure instead of assuming coprime.
pub(super) fn checked_gcd<F: Coeff>(
    a: &[F],
    b: &[F],
) -> Option<Vec<F>> {
    let (mut x, mut y) = (trim_ref(a).to_vec(), trim_ref(b).to_vec());
    if x.is_empty() {
        return checked_monic(&y);
    }
    if y.is_empty() {
        return checked_monic(&x);
    }
    if x.len() == 1 || y.len() == 1 {
        return Some(vec![F::one()]);
    }
    let mut guard = 0;
    while !y.is_empty() {
        if x.iter().any(Coeff::exceeds_size_limit) || y.iter().any(Coeff::exceeds_size_limit) {
            return None;
        }
        guard += 1;
        if guard > 2048 {
            return None;
        }
        let (_, r) = divrem(&x, &y)?;
        if r.len() == 1 {
            return Some(vec![F::one()]);
        }
        if r.len() >= y.len() {
            return None;
        }
        x = y;
        y = r;
    }
    checked_monic(&x)
}

fn checked_monic<F: Coeff>(p: &[F]) -> Option<Vec<F>> {
    let p = monic(p);
    if p.last().is_none_or(Coeff::is_one) {
        Some(p)
    } else {
        None
    }
}

/// Formal derivative with respect to the polynomial variable.
pub fn formal_derivative<F: Coeff>(p: &[F]) -> Vec<F> {
    p.iter()
        .enumerate()
        .skip(1)
        .map(|(i, c)| {
            let k = F::from_q(&num_rational::BigRational::from_integer(
                num_bigint::BigInt::from(i),
            ));
            c.mul(&k)
        })
        .collect()
}

/// Total derivative of a polynomial in the generator at this level.
pub fn derivative_x(
    p: &[super::elem::Elem],
    level: usize,
    tower: &super::tower::Tower,
) -> Vec<super::elem::Elem> {
    let coefficients: Vec<_> = p.iter().map(|value| value.deriv(tower)).collect();
    let (a, b) = tower.monomial(level);
    let generator = if tower.kind(level) == super::tower::Kind::Tangent {
        vec![b.clone(), a, b]
    } else {
        vec![b, a]
    };
    add(&coefficients, &mul(&formal_derivative(p), &generator))
}
