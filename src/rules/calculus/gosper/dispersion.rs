//! Exact shift dispersion. Inside one translation orbit the denominator
//! centres form a stack. Matching the nearest eligible centre avoids
//! quadratic lists of pairwise distances, including for repeated factors.

use std::collections::BTreeMap;

use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::One;
use num_traits::Signed;
use num_traits::ToPrimitive;
use num_traits::Zero;

use super::check;
use super::dense_length;
use super::interpolate_q;
use super::shift;
use super::shift_factor;
use super::trim;
use crate::rules::poly::galois::taylor_shift;
use crate::rules::poly::univariate;
use crate::rules::poly::univariate::QPoly;

type Triple = (QPoly, QPoly, QPoly);

#[derive(Default)]
struct Orbit {
    numerator: Vec<(BigInt, QPoly)>,
    denominator: Vec<BigInt>,
}

/// The monic translate with penultimate coefficient in [0,d) is
/// canonical: translating the argument by h adds d*h to that coefficient.
fn orbit_pairs(
    a: &[BigRational],
    b: &[BigRational],
) -> Option<Vec<(BigInt, QPoly)>> {
    let mut orbits = BTreeMap::<QPoly, Orbit>::new();
    for (p, numerator) in [(a, true), (b, false)] {
        for (f, multiplicity) in univariate::factor_checked(p)?.1 {
            crate::cancellation::checkpoint().ok()?;
            let (lead, rest) = f.split_last()?;
            let centre = rest.last()?.div_floor(&(lead * BigInt::from(rest.len())));
            let p = univariate::monic(
                &f.into_iter()
                    .map(BigRational::from_integer)
                    .collect::<QPoly>(),
            );
            let key = taylor_shift(&p, &BigRational::from_integer(-&centre));
            let orbit = orbits.entry(key).or_default();
            for _ in 0..multiplicity {
                if numerator {
                    orbit.numerator.push((centre.clone(), p.clone()));
                } else {
                    orbit.denominator.push(centre.clone());
                }
            }
        }
    }
    let mut pairs = Vec::new();
    for mut orbit in orbits.into_values() {
        orbit.numerator.sort_unstable_by(|x, y| x.0.cmp(&y.0));
        orbit.denominator.sort_unstable();
        let mut pending = orbit.denominator.into_iter().peekable();
        let mut eligible = Vec::new();
        for (centre, p) in orbit.numerator {
            while pending.peek().is_some_and(|b| b <= &centre) {
                eligible.push(pending.next()?);
            }
            if let Some(other) = eligible.pop() {
                pairs.push((centre - other, p));
            }
        }
    }
    Some(pairs)
}

/// Exhaustive integer-root isolation on [0, Cauchy bound]. On [l, r],
/// evaluate p(l+x) by interval Horner for 0 <= x <= r-l. A discarded
/// interval cannot contain a root. Singleton boxes are exact even at
/// repeated roots. No rational factorisation or machine-sized root bound.
fn integer_roots(p: &[BigRational]) -> Result<Vec<BigInt>, String> {
    let (lead, rest) = p.split_last().ok_or("identically zero shift resultant")?;
    let bound = rest
        .iter()
        .map(|c| (c / lead).abs().to_integer())
        .max()
        .unwrap_or_default()
        + BigInt::one();
    let mut boxes = vec![(BigInt::zero(), bound)];
    let mut roots = Vec::new();
    while let Some((lo, hi)) = boxes.pop() {
        check()?;
        let width = BigRational::from_integer(&hi - &lo);
        let translated = taylor_shift(p, &BigRational::from_integer(lo.clone()));
        let mut lower = BigRational::zero();
        let mut upper = BigRational::zero();
        for coefficient in translated.iter().rev() {
            lower = coefficient + lower.min(BigRational::zero()) * &width;
            upper = coefficient + upper.max(BigRational::zero()) * &width;
        }
        if lower.is_positive() || upper.is_negative() {
            continue;
        }
        if lo == hi {
            roots.push(lo);
        } else {
            let mid: BigInt = (&lo + &hi) >> 1;
            boxes.push((&mid + 1, hi));
            boxes.push((lo, mid));
        }
    }
    Ok(roots)
}

/// A failed modular lift is inconclusive. In this case evaluate the
/// resultant on its complete interpolation grid in deterministic order.
fn resultant_shifts(
    a: &[BigRational],
    b: &[BigRational],
) -> Result<Vec<BigInt>, String> {
    check()?;
    let degree = (a.len() - 1)
        .checked_mul(b.len() - 1)
        .ok_or("shift resultant degree overflow")?;
    let count = dense_length(degree)?;
    let xs: QPoly = (0..count)
        .map(|i| BigRational::from_integer(BigInt::from(i)))
        .collect();
    let ys = crate::kernels::par::try_map_indexed(count, 8, |i| {
        check()?;
        univariate::resultant(a, &taylor_shift(b, &xs[i]))
            .ok_or_else(|| "Gosper shift resultant unavailable".to_owned())
    })?;
    let resultant = interpolate_q(&xs, &ys)?;
    if resultant.len() != count {
        return Err("Gosper shift resultant lost its leading term".to_owned());
    }
    integer_roots(&resultant)
}

pub(super) fn verify_normalized(
    a: &[BigRational],
    b: &[BigRational],
) -> Result<(), String> {
    check()?;
    if a.len().min(b.len()) < 2 {
        return Ok(());
    }
    let obstruction = match orbit_pairs(a, b) {
        | Some(pairs) => pairs.into_iter().next().map(|(h, _)| h),
        | None => resultant_shifts(a, b)?.into_iter().next(),
    };
    if let Some(h) = obstruction {
        return Err(format!(
            "Gosper triple is not normalized: gcd(a(k), b(k+h)) != 1 at h = {h}"
        ));
    }
    Ok(())
}

fn divide(
    p: &[BigRational],
    g: &[BigRational],
) -> Result<QPoly, String> {
    let (quotient, remainder) = univariate::divrem(p, g).ok_or("zero Gosper shift factor")?;
    if !remainder.is_empty() {
        return Err("inexact Gosper shift-factor division".to_owned());
    }
    Ok(quotient)
}

/// Balanced product over i in [start, end), independent of scheduling.
fn shift_product(
    g: &[BigRational],
    start: usize,
    end: usize,
) -> Result<QPoly, String> {
    check()?;
    if end - start == 1 {
        return Ok(taylor_shift(
            g,
            &BigRational::from_integer(-BigInt::from(start)),
        ));
    }
    let mid = start + (end - start) / 2;
    let left = shift_product(g, start, mid)?;
    let right = shift_product(g, mid, end)?;
    Ok(univariate::mul(&left, &right))
}

fn cancel(
    triple: &mut Triple,
    h: &BigInt,
    g: &[BigRational],
) -> Result<(), String> {
    check()?;
    let (a, b, c) = triple;
    let distance = h
        .to_usize()
        .ok_or("Gosper shift exceeds the addressable polynomial degree")?;
    let degree = distance
        .checked_mul(g.len() - 1)
        .and_then(|d| d.checked_add(c.len() - 1))
        .ok_or("Gosper cofactor degree overflow")?;
    dense_length(degree)?;
    *a = divide(a, g)?;
    *b = divide(b, &taylor_shift(g, &BigRational::from_integer(-h)))?;
    if distance > 0 {
        *c = univariate::mul(c, &shift_product(g, 1, distance + 1)?);
    }
    Ok(())
}

pub(super) fn normalize(
    num: &[BigRational],
    den: &[BigRational],
) -> Result<Triple, String> {
    check()?;
    let mut triple = (
        trim(num.to_vec()),
        trim(den.to_vec()),
        vec![BigRational::one()],
    );
    if triple.0.is_empty() || triple.1.is_empty() {
        return Err("cannot normalize zero or degenerate hypergeometric ratio".to_owned());
    }
    let common = univariate::gcd(&triple.0, &triple.1);
    if common.len() > 1 {
        cancel(&mut triple, &BigInt::zero(), &common)?;
    }
    // Ratios of polynomial terms usually disappear at shift one. Probe
    // short shifts before attempting any irreducible decomposition.
    if let Some((h, g)) = shift_factor(&triple.0, &triple.1) {
        cancel(&mut triple, &BigInt::from(h), &g)?;
    }
    if triple.0.len().min(triple.1.len()) >= 2 {
        if let Some(pairs) = orbit_pairs(&triple.0, &triple.1) {
            for (h, g) in pairs {
                cancel(&mut triple, &h, &g)?;
            }
        } else {
            // Removing factors cannot introduce new distances.
            for h in resultant_shifts(&triple.0, &triple.1)? {
                let translated = taylor_shift(&triple.1, &BigRational::from_integer(h.clone()));
                let g = univariate::gcd(&triple.0, &translated);
                if g.len() > 1 {
                    cancel(&mut triple, &h, &g)?;
                }
            }
        }
    }

    // Bind the triple to the caller's particular ratio, independently of
    // the factor matching and multi-shift product implementations.
    let (a, b, c) = &triple;
    let left = univariate::mul(&univariate::mul(num, b), c);
    let right = univariate::mul(&univariate::mul(den, a), &shift(c, 1));
    if left != right {
        return Err("Gosper normalization failed cross multiplication".to_owned());
    }
    Ok(triple)
}
