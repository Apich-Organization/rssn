//! The Risch–Bronstein integration algorithm over a tower of monomial
//! extensions.
#![allow(
    // The tower arithmetic indexes coefficient vectors and shifts degrees by
    // hand; every index comes from a length that the surrounding loop just
    // checked, and a tower of two or three levels keeps the vectors short.
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    clippy::pedantic,
    clippy::nursery
)]

use std::collections::BTreeMap;

use num_bigint::BigInt;

use super::Q;
use super::constant_residue::AlgebraicLog;
use super::elem::Coeff;
use super::elem::Elem;
use super::flat;
use super::flat::Flat;
use super::flat::Mono;
use super::poly;
use super::tower::Kind;
use super::tower::Tower;
use super::tower_rde;
use crate::rules::poly::univariate;

/// Widest residue polynomial whose rational roots are looked for.
const MAX_RESIDUE_DEGREE: usize = 32;

/// A checked logarithmic term over either the base field or an algebraic
/// constant extension of it.
#[derive(Clone, Debug)]
pub(super) enum LogTerm {
    Rational(Q, Elem),
    Algebraic(AlgebraicLog),
}

impl LogTerm {
    pub(super) fn derivative(
        &self,
        tower: &Tower,
    ) -> Option<Elem> {
        match self {
            | Self::Rational(coefficient, argument) => {
                Some(Elem::from_q(coefficient).mul(&argument.deriv(tower).mul(&argument.inv()?)))
            },
            | Self::Algebraic(term) => term.derivative(tower),
        }
    }
}

/// The integral of an element: a rational part plus a sum of logarithms.
#[derive(Clone, Debug)]
pub(super) struct Integral {
    pub rational: Elem,
    pub logs: Vec<LogTerm>,
}
/// `∫ f dx`, or `None` when the tower algorithm does not decide it.
pub(super) fn integrate(
    f: &Elem,
    tower: &Tower,
) -> Option<Integral> {
    if f.depth() != tower.depth() || tower.depth() == 0 {
        return None;
    }
    integrate_level(f, tower.depth(), tower)
}

pub(super) fn integrate_level(
    f: &Elem,
    level: usize,
    tower: &Tower,
) -> Option<Integral> {
    if tower.kind(level) == Kind::Tangent {
        return super::tangent::integrate(f, level, tower)
            .filter(|answer| verifies(f, answer, tower));
    }
    let mut current = f.clone();
    let mut extra: Vec<(i64, Elem)> = Vec::new();
    if tower.kind(level) == Kind::Exp
        && let Some((principal, rest)) = split_principal(&current, level)?
    {
        extra.extend(principal);
        current = rest;
    }
    let (a, d) = current.parts()?;
    let (q, r) = poly::divrem(a, d)?;
    let (g, r, d) = hermite(&r, d, level, tower)?;
    current = Elem::ratio(level, r, d)?;
    let mut logs = Vec::new();
    if !current.is_zero() {
        let (found, rest) = log_part(&current, level, tower)?;
        logs.extend(found);
        current = rest;
    }
    if !current.is_polynomial() {
        return None;
    }
    let mut coefficients: BTreeMap<i64, Elem> = BTreeMap::new();
    let mut push = |index: i64, value: &Elem| {
        let slot = coefficients
            .entry(index)
            .or_insert_with(|| Elem::zero_at(level - 1));
        *slot = slot.add(value);
    };
    for (i, c) in q.iter().enumerate() {
        push(i64::try_from(i).ok()?, c);
    }
    if let Some(parts) = current.polynomial_parts() {
        for (i, c) in parts.iter().enumerate() {
            push(i64::try_from(i).ok()?, c);
        }
    }
    for (index, c) in &extra {
        push(*index, c);
    }
    coefficients.retain(|_, c| !c.is_zero());
    let polynomial = exponential_modes(&coefficients, level, tower).or_else(|| {
        let target = from_coefficients(&coefficients, level)?;
        tower_rde::solve(&Elem::zero(), &target, level, tower)
            .or_else(|| poly_part(&coefficients, level, tower))
            .map(|p| {
                Integral {
                    rational: p,
                    logs: Vec::new(),
                }
            })
    })?;
    logs.extend(polynomial.logs);
    let rational = g.add(&polynomial.rational);
    let answer = Integral { rational, logs };
    verifies(f, &answer, tower).then_some(answer)
}

pub(super) fn verifies(
    f: &Elem,
    answer: &Integral,
    tower: &Tower,
) -> bool {
    let mut derivative = answer.rational.deriv(tower);
    for logarithm in &answer.logs {
        let Some(log_derivative) = logarithm.derivative(tower) else {
            return false;
        };
        derivative = derivative.add(&log_derivative);
    }
    derivative.sub(f).is_zero()
}

/// Positive and negative powers solve independent Risch differential
/// equations. This is cheaper than constructing a multivariate support
/// ansatz for a whole exponential layer.
fn exponential_modes(
    coefficients: &BTreeMap<i64, Elem>,
    level: usize,
    tower: &Tower,
) -> Option<Integral> {
    if level < 2 || tower.kind(level) != Kind::Exp {
        return None;
    }
    let (a, _) = tower.monomial(level);
    let mut rational = Elem::zero_at(level);
    let mut logs = Vec::new();
    for (&degree, coefficient) in coefficients {
        if degree == 0 {
            let answer = integrate_level(&coefficient.embed(level - 1), level - 1, tower)?;
            rational = rational.add(&answer.rational);
            logs.extend(answer.logs);
        } else {
            let slope = a.mul(&Elem::from_q(&Q::from_integer(degree.into())));
            let value = tower_rde::solve(&slope, coefficient, level - 1, tower)?;
            rational = rational.add(&value.mul(&Elem::gen_at(level).pow_i(degree)?));
        }
    }
    Some(Integral { rational, logs })
}

/// Builds `sum c_i theta^i` for a (possibly negative) exponent map.
fn from_coefficients(
    coefficients: &BTreeMap<i64, Elem>,
    level: usize,
) -> Option<Elem> {
    let theta = Elem::gen_at(level);
    let mut out = Elem::zero_at(level);
    for (&index, c) in coefficients {
        if c.is_zero() {
            continue;
        }
        out = out.add(&c.mul(&theta.pow_i(index)?));
    }
    Some(out)
}

/// `r/d = Dg + R/D` with `D` squarefree. The highest-pole congruence
/// determines the numerator of each exact term. Differentiating that term
/// afterwards accounts for derivatives of its lower-field coefficients,
/// as well as a possible polynomial contribution in a tangent extension.
pub(super) fn hermite(
    a: &[Elem],
    d: &[Elem],
    level: usize,
    tower: &Tower,
) -> Option<(Elem, Vec<Elem>, Vec<Elem>)> {
    let input = Elem::ratio(level, a.to_vec(), d.to_vec())?;
    let (primitive, remainder) = tower_rde::hermite_normal(input, level, tower)?;
    let (numerator, denominator) = remainder.parts()?;
    Some((primitive, numerator.to_vec(), denominator.to_vec()))
}

type PrincipalPart = (Vec<(i64, Elem)>, Elem);

/// Splits the principal part at `theta = 0` off an element of an
/// exponential extension: `f = sum c_k theta^{-k} + rest` with the
/// denominator of `rest` coprime to `theta`.
pub(super) fn split_principal(
    f: &Elem,
    level: usize,
) -> Option<Option<PrincipalPart>> {
    let (a, d) = f.parts()?;
    let m = d.iter().take_while(|c| c.is_zero()).count();
    if m == 0 {
        return Some(None);
    }
    let d0 = d.get(m..)?;
    let inverse_constant = d0.first()?.inv()?;
    let zero = Elem::zero_at(level - 1);
    // P = a/d0 mod theta^m. Compute it by one triangular series solve,
    // then remove the entire principal part in a single fraction.
    let mut series = Vec::with_capacity(m);
    for power in 0..m {
        let mut coefficient = a.get(power).cloned().unwrap_or_else(|| zero.clone());
        for (lower_power, previous) in series.iter().enumerate().rev().take(d0.len() - 1) {
            coefficient = coefficient.sub(&d0[power - lower_power].mul(previous));
        }
        series.push(coefficient.mul(&inverse_constant));
    }
    let numerator = poly::sub(a, &poly::mul(&series, d0));
    debug_assert!(numerator.iter().take(m).all(Coeff::is_zero));
    let rest = Elem::ratio(
        level,
        numerator.get(m..).unwrap_or_default().to_vec(),
        d0.to_vec(),
    )?;
    let mut principal = Vec::with_capacity(m);
    for (power, coefficient) in series.into_iter().enumerate() {
        if !coefficient.is_zero() {
            let exponent = -i64::try_from(m - power).ok()?;
            principal.push((exponent, coefficient));
        }
    }
    Some(Some((principal, rest)))
}

/// The logarithmic part of `f = a/d` with `d` squarefree.
pub(super) fn log_part(
    f: &Elem,
    level: usize,
    tower: &Tower,
) -> Option<(Vec<LogTerm>, Elem)> {
    if f.is_polynomial() {
        return Some((Vec::new(), f.clone()));
    }
    let normal = NormalResidues::new(f, level, tower)?;
    normal.log_part(f, level, tower)
}

/// The exact residues in the squarefree normal quotient algebra.
pub(super) struct NormalResidues {
    modulus: Vec<Elem>,
    residues: Vec<Elem>,
    minimal: Vec<Elem>,
}

impl NormalResidues {
    pub(super) fn new(
        f: &Elem,
        level: usize,
        tower: &Tower,
    ) -> Option<Self> {
        let (numerator, denominator) = f.parts()?;
        let derivative = poly::derivative_x(denominator, level, tower);
        let inverse = poly::inverse_mod(&derivative, denominator)?;
        let residues = poly::divrem(&poly::mul(numerator, &inverse), denominator)?.1;
        let minimal = residue_polynomial(&residues, denominator)?;
        Some(Self {
            modulus: denominator.to_vec(),
            residues,
            minimal,
        })
    }

    pub(super) fn has_nonconstant(
        &self,
        tower: &Tower,
    ) -> bool {
        self.minimal
            .iter()
            .any(|coefficient| !coefficient.deriv(tower).is_zero())
    }

    pub(super) fn log_part(
        self,
        f: &Elem,
        level: usize,
        tower: &Tower,
    ) -> Option<(Vec<LogTerm>, Elem)> {
        let Self {
            modulus: d,
            residues: residue,
            minimal,
        } = self;
        let (roots, algebraic) = if let Some(constant_polynomial) =
            minimal.iter().map(Coeff::as_q).collect::<Option<Vec<_>>>()
        {
            let mut roots = Vec::new();
            let mut extensions = Vec::new();
            for (factor, _) in univariate::factor_checked(&constant_polynomial)?.1 {
                if let [constant, linear] = factor.as_slice() {
                    roots.push(Q::new(-constant, linear.clone()));
                } else {
                    extensions.push(factor);
                }
            }
            (roots, extensions)
        } else {
            (rational_roots_of(&minimal)?, Vec::new())
        };
        let mut logs = Vec::new();
        let mut out = f.clone();
        for c in roots {
            let shifted = poly::sub(&residue, &[Elem::from_q(&c)]);
            let factor = poly::gcd(&d, &shifted);
            if poly::degree(&factor).is_none_or(|degree| degree == 0) {
                continue;
            }
            let factor = poly::monic(&factor);
            let argument = Elem::ratio(level, factor, vec![Elem::one_at(level - 1)])?;
            let term = LogTerm::Rational(c, argument);
            out = out.sub(&term.derivative(tower)?);
            logs.push(term);
        }
        for factor in algebraic {
            crate::cancellation::checkpoint().ok()?;
            if let Some(extension) = AlgebraicLog::from_residue(factor, &d, &residue, level) {
                let term = LogTerm::Algebraic(extension);
                out = out.sub(&term.derivative(tower)?);
                logs.push(term);
            }
        }
        Some((logs, out))
    }
}

/// Minimal polynomial of multiplication by the residue element in the
/// normal squarefree residue algebra. Incremental elimination of its
/// powers avoids one potentially large resultant per interpolation point.
pub(super) fn residue_polynomial(
    residue: &[Elem],
    modulus: &[Elem],
) -> Option<Vec<Elem>> {
    poly::residue_minimal_polynomial(residue, modulus, MAX_RESIDUE_DEGREE)
}

/// Rational roots of a polynomial over the coefficient field, found after
/// clearing the denominators of its coefficients.
pub(super) fn rational_roots_of(coefficients: &[Elem]) -> Option<Vec<Q>> {
    // The rational root finder factors the polynomial; a wide resultant is
    // left to the partial-fraction paths instead.
    if coefficients.len() > MAX_RESIDUE_DEGREE {
        return None;
    }
    if let Some(rational) = coefficients
        .iter()
        .map(Coeff::as_q)
        .collect::<Option<Vec<Q>>>()
    {
        return univariate::rational_roots_checked(&rational);
    }
    let mut denominators: Vec<Flat> = Vec::new();
    let mut fractions: Vec<(Flat, usize)> = Vec::with_capacity(coefficients.len());
    for c in coefficients {
        let (num, den) = c.flatten();
        let index = match denominators.iter().position(|d| d == &den) {
            | Some(i) => i,
            | None => {
                denominators.push(den);
                denominators.len() - 1
            },
        };
        fractions.push((num, index));
    }
    if denominators.len() > 8 {
        return None;
    }
    let mut complement: Vec<Flat> = Vec::with_capacity(denominators.len());
    for skip in 0..denominators.len() {
        let mut product = Flat::one();
        for (j, d) in denominators.iter().enumerate() {
            if j != skip {
                product = product.mul(d);
            }
        }
        complement.push(product);
    }
    let mut by_monomial: BTreeMap<Mono, Vec<Q>> = BTreeMap::new();
    for (i, (num, index)) in fractions.iter().enumerate() {
        let scaled = num.mul(&complement[*index]);
        for (mono, c) in scaled.terms() {
            let row = by_monomial
                .entry(mono.clone())
                .or_insert_with(|| vec![Q::from_integer(BigInt::from(0)); coefficients.len()]);
            row[i] += c;
        }
    }
    if by_monomial.len() > MAX_RESIDUE_DEGREE {
        return None;
    }
    let mut common: Vec<Q> = Vec::new();
    for (_, poly) in by_monomial {
        common = if common.is_empty() {
            poly
        } else {
            univariate::gcd(&common, &poly)
        };
        if common.len() <= 1 {
            return Some(Vec::new());
        }
    }
    univariate::rational_roots_checked(&common)
}

/// Builds the monomial `prod theta_v^{e_v}`.
fn monomial_elem(
    exponents: &[i64],
    tower: &Tower,
) -> Option<Elem> {
    let mut out = Elem::one_at(tower.depth());
    for (v, &e) in exponents.iter().enumerate() {
        if e == 0 {
            continue;
        }
        out = out.mul(&Elem::gen_at(v + 1).pow_i(e)?);
    }
    Some(out)
}

fn rows_estimate(columns: &[Flat]) -> usize {
    columns.iter().map(Flat::len).sum()
}

/// Solves `p' = h` for a polynomial `p` in the top generator, by a bounded
/// ansatz over the monomials of the tower and one linear system over `Q`.
fn poly_part(
    coefficients: &BTreeMap<i64, Elem>,
    level: usize,
    tower: &Tower,
) -> Option<Elem> {
    poly_part_with(coefficients, level, tower, false)
        .or_else(|| poly_part_with(coefficients, level, tower, true))
}

fn poly_part_with(
    coefficients: &BTreeMap<i64, Elem>,
    level: usize,
    tower: &Tower,
    signed: bool,
) -> Option<Elem> {
    if coefficients.is_empty() {
        return Some(Elem::zero_at(level));
    }
    let h = from_coefficients(coefficients, level)?;
    let (h_num, h_den) = h.flatten();
    let vars = level;
    let mut max_exp = vec![0u32; vars];
    for mono in h_num
        .terms()
        .map(|(m, _)| m)
        .chain(h_den.terms().map(|(m, _)| m))
    {
        for &(v, e) in mono {
            if let Some(slot) = max_exp.get_mut(usize::from(v)) {
                *slot = (*slot).max(e);
            }
        }
    }
    let lowest = coefficients.keys().copied().min().unwrap_or(0);
    let highest = coefficients.keys().copied().max().unwrap_or(0);
    let mut ranges: Vec<(i64, i64)> = Vec::with_capacity(vars);
    for v in 0..vars {
        let margin = i64::from(max_exp[v]) + 1;
        if v == 0 {
            if signed {
                ranges.push((-margin, margin));
            } else {
                ranges.push((0, margin));
            }
        } else if v + 1 == level && tower.kind(level) == Kind::Exp {
            ranges.push((lowest.min(0), highest.max(0)));
        } else if v + 1 == level {
            ranges.push((0, highest.max(0) + 1));
        } else {
            ranges.push((0, margin));
        }
    }
    let mut total: usize = 1;
    for &(lo, hi) in &ranges {
        total = total.checked_mul(usize::try_from(hi - lo + 1).ok()?)?;
    }
    if total == 0 || total > 160 {
        return None;
    }
    let mut exponents: Vec<Vec<i64>> = vec![Vec::new()];
    for &(lo, hi) in &ranges {
        let mut next = Vec::with_capacity(exponents.len() * usize::try_from(hi - lo + 1).ok()?);
        for prefix in &exponents {
            for e in lo..=hi {
                let mut v = prefix.clone();
                v.push(e);
                next.push(v);
            }
        }
        exponents = next;
    }
    let mut denominators: Vec<Flat> = Vec::new();
    let index_of = |denominators: &mut Vec<Flat>, value: &Flat| -> usize {
        match denominators.iter().position(|d| d == value) {
            | Some(i) => i,
            | None => {
                denominators.push(value.clone());
                denominators.len() - 1
            },
        }
    };
    let mut columns: Vec<Flat> = Vec::with_capacity(exponents.len());
    let mut monomials: Vec<Elem> = Vec::with_capacity(exponents.len());
    let mut column_den: Vec<usize> = Vec::with_capacity(exponents.len());
    for exps in &exponents {
        let m = monomial_elem(exps, tower)?;
        let (num, den) = m.deriv(tower).flatten();
        let idx = index_of(&mut denominators, &den);
        columns.push(num);
        column_den.push(idx);
        monomials.push(m);
    }
    let h_idx = index_of(&mut denominators, &h_den);
    if denominators.len() > 8 {
        return None;
    }
    let mut complement: Vec<Flat> = Vec::with_capacity(denominators.len());
    for skip in 0..denominators.len() {
        let mut product = Flat::one();
        for (j, d) in denominators.iter().enumerate() {
            if j != skip {
                product = product.mul(d);
            }
        }
        complement.push(product);
    }
    let scaled: Vec<Flat> = columns
        .iter()
        .zip(&column_den)
        .map(|(c, &i)| c.mul(&complement[i]))
        .collect();
    let target = h_num.mul(&complement[h_idx]);
    if rows_estimate(&scaled) + target.len() > 4000 {
        return None;
    }
    let mut rows: BTreeMap<Mono, usize> = BTreeMap::new();
    for column in &scaled {
        for (mono, _) in column.terms() {
            let next = rows.len();
            rows.entry(mono.clone()).or_insert(next);
        }
    }
    for (mono, _) in target.terms() {
        let next = rows.len();
        rows.entry(mono.clone()).or_insert(next);
    }
    let mut matrix = vec![vec![Q::from_integer(BigInt::from(0)); scaled.len()]; rows.len()];
    for (j, column) in scaled.iter().enumerate() {
        for (mono, c) in column.terms() {
            let i = *rows.get(mono)?;
            matrix[i][j] = c.clone();
        }
    }
    let mut rhs = vec![Q::from_integer(BigInt::from(0)); rows.len()];
    for (mono, c) in target.terms() {
        let i = *rows.get(mono)?;
        rhs[i] = c.clone();
    }
    let solution = flat::solve_q(&mut matrix, &mut rhs, scaled.len())?;
    let mut out = Elem::zero_at(level);
    for (c, m) in solution.iter().zip(&monomials) {
        if num_traits::Zero::is_zero(c) {
            continue;
        }
        out = out.add(&m.mul(&Elem::from_q(c)));
    }
    Some(out)
}
