//! Sparse homogeneous Hensel lift in the ideal of auxiliary variables.
//!
//! At layer k, `R = F_k - sum_{0 < i < k} A_i B_{k-i}` is known.
//! For every auxiliary monomial separately solve `B_0 a + A_0 b = R`
//! with `deg_X a < deg A_0` and `deg_X b < deg B_0`. One inverse is
//! shared by all layers. Reject a partition if the unique corrections
//! violate total-degree bounds, including the final zero-tail equations.

use std::collections::BTreeMap;

use num_rational::BigRational;
use num_traits::One;
use num_traits::Zero;

use super::CAP;
use super::Mono;
use super::Number;
use super::Poly;
use super::QPoly;
use super::Split;
use super::checkpoint;
use super::poly_from_terms;
use super::univariate;
use crate::kernels::par;

fn inverse(
    b: &[BigRational],
    a: &[BigRational],
) -> Option<QPoly> {
    let (mut r, mut s) = (a.to_vec(), univariate::divrem(b, a)?.1);
    let (mut u, mut v) = (Vec::new(), vec![BigRational::one()]);
    while !s.is_empty() {
        let (q, rem) = univariate::divrem(&r, &s)?;
        (r, s) = (s, rem);
        let next = univariate::sub(&u, &univariate::mul(&q, &v));
        (u, v) = (v, next);
    }
    let [gcd] = r.as_slice() else {
        return None;
    };
    if gcd.is_zero() {
        return None;
    }
    let candidate: QPoly = u.into_iter().map(|value| value / gcd).collect();
    let check = univariate::divrem(&univariate::mul(&candidate, b), a)?.1;
    (check == [BigRational::one()]).then_some(candidate)
}

fn layers(
    polynomial: &Poly,
    main: u32,
) -> Vec<Poly> {
    let mut groups = vec![Vec::new(); polynomial.total_degree() as usize + 1];
    for (mono, coefficient) in polynomial.terms() {
        let layer: usize = mono
            .iter()
            .filter(|&&(v, _)| v != main)
            .map(|&(_, e)| e as usize)
            .sum();
        groups[layer].push((mono.clone(), coefficient.clone()));
    }
    groups.into_iter().map(poly_from_terms).collect()
}

fn fibres(
    error: &Poly,
    main: u32,
) -> Option<Vec<(Mono, QPoly)>> {
    let mut columns = BTreeMap::<Mono, QPoly>::new();
    let mut allocated = 0usize;
    for (mono, coeff) in error.terms() {
        let mut auxiliary = mono.clone();
        let k = auxiliary
            .binary_search_by_key(&main, |&(v, _)| v)
            .map_or(0, |index| auxiliary.remove(index).1 as usize);
        let column = columns.entry(auxiliary).or_default();
        if column.len() <= k {
            allocated += k + 1 - column.len();
            if allocated > CAP {
                return None;
            }
            column.resize(k + 1, BigRational::zero());
        }
        column[k] = coeff.to_rational()?;
    }
    Some(columns.into_iter().collect())
}

fn append(
    terms: &mut Vec<(Mono, Number)>,
    auxiliary: &Mono,
    main: u32,
    column: QPoly,
) -> Option<()> {
    for (k, coefficient) in column.into_iter().enumerate() {
        if coefficient.is_zero() {
            continue;
        }
        let mut mono = auxiliary.clone();
        if k != 0 {
            let position = mono.partition_point(|&(v, _)| v < main);
            mono.insert(position, (main, u32::try_from(k).ok()?));
        }
        if terms.len() == CAP {
            return None;
        }
        terms.push((mono, Number::rat(coefficient)));
    }
    Some(())
}

struct Corrector {
    a: QPoly,
    b: QPoly,
    inverse: QPoly,
}

impl Corrector {
    fn column(
        &self,
        residual: &[BigRational],
    ) -> Option<(QPoly, QPoly)> {
        let a = univariate::divrem(&univariate::mul(residual, &self.inverse), &self.a)?.1;
        let remaining = univariate::sub(residual, &univariate::mul(&a, &self.b));
        let (b, remainder) = univariate::divrem(&remaining, &self.a)?;
        remainder.is_empty().then_some((a, b))
    }

    fn layer(
        &self,
        error: &Poly,
        main: u32,
        k: usize,
    ) -> Option<Split<Poly>> {
        if error.is_zero() {
            return Some(Split::Found(Poly::zero(), Poly::zero()));
        }
        if k >= self.a.len().max(self.b.len()) {
            return Some(Split::Absent);
        }
        let groups = fibres(error, main)?;
        let mut left = Vec::new();
        let mut right = Vec::new();
        // Keep only one batch of dense corrections alive at a time.
        for batch in groups.chunks(super::super::FACTOR_BATCH_SIZE) {
            checkpoint().ok()?;
            let updates = par::map_slice(batch, 16, |(_, residual)| self.column(residual));
            for ((auxiliary, _), update) in batch.iter().zip(updates) {
                let (a, b) = update?;
                if a.len() > self.a.len().saturating_sub(k)
                    || b.len() > self.b.len().saturating_sub(k)
                {
                    return Some(Split::Absent);
                }
                append(&mut left, auxiliary, main, a)?;
                append(&mut right, auxiliary, main, b)?;
            }
        }
        Some(Split::Found(poly_from_terms(left), poly_from_terms(right)))
    }
}

/// Return `Some(Split::Absent)` only for a proved impossible partition.
pub(super) fn lift(
    polynomial: &Poly,
    main: u32,
    a: QPoly,
    b: QPoly,
) -> Option<Split<Poly>> {
    let inverse = inverse(&b, &a)?;
    let corrector = Corrector { a, b, inverse };
    let base = |seed: &QPoly| {
        let numbers = seed.iter().cloned().map(Number::rat).collect::<Vec<_>>();
        Poly::from_univariate(main, &numbers)
    };
    let mut left = vec![base(&corrector.a)];
    let mut right = vec![base(&corrector.b)];
    let mut input = layers(polynomial, main).into_iter();
    if left[0].mul(&right[0], CAP)? != input.next()? {
        return None;
    }
    let mut allocated = left[0].len() + right[0].len();
    for (order, mut error) in input.enumerate() {
        checkpoint().ok()?;
        let k = order + 1;
        for i in 1..k {
            if left[i].is_zero() || right[k - i].is_zero() {
                continue;
            }
            error = error.sub(&left[i].mul(&right[k - i], CAP)?);
            if error.len() > CAP {
                return None;
            }
        }
        let Split::Found(a, b) = corrector.layer(&error, main, k)? else {
            return Some(Split::Absent);
        };
        allocated += a.len() + b.len();
        if allocated > CAP {
            return None;
        }
        left.push(a);
        right.push(b);
    }
    let join = |parts: &[Poly]| {
        poly_from_terms(parts.iter().flat_map(|part| {
            part.terms()
                .map(|(mono, coeff)| (mono.clone(), coeff.clone()))
        }))
    };
    let a = join(&left);
    let b = join(&right);
    if a.mul(&b, CAP)? != *polynomial {
        return None;
    }
    Some(Split::Found(a, b))
}
