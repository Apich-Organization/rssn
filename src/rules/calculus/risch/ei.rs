//! The rational-shift Ei fragment of rational-exponential integration.
//! For a rational phase g, the identity
//! `D(exp(alpha)*Ei(g-alpha)) = exp(g)*Dg/(g-alpha)`
//! makes an Ei coefficient detectable at every regular zero of g-alpha.
//! This uses the Ei family from [Cherry (1989)][cherry], and checks the
//! resulting reduction with a rational Risch equation.
//!
//! [cherry]: https://doi.org/10.1137/0218061

use std::collections::BTreeMap;

use super::Q;
use super::elem::Coeff;
use super::rational_rde;
use crate::rules::calculus::algebraic_field as x;
use crate::rules::calculus::algebraic_field::Frac;
use crate::rules::poly::univariate;
use crate::rules::poly::univariate::QPoly;

const MAX_RESIDUES: usize = 32;

type Shifts<const N: usize> = BTreeMap<Q, [Q; N]>;

/// Risch reduction over the rational base, with one Ei term per
/// compatible regular phase fiber.
pub(super) fn reduce(
    phase: &Frac,
    input: &Frac,
    max_degree: usize,
) -> Option<(Frac, BTreeMap<Q, Q>)> {
    let (slope, residual, shifts) = split_rational_shifts(phase, input, max_degree)?;
    if shifts.is_empty() {
        return None;
    }
    let solution = rational_rde::solve(&slope, &residual, max_degree).ok()??;
    Some((solution, shifts))
}

/// Determine the residual coefficients at regular phase fibers. Any
/// nonzero Ei contribution is forced there, even when other additive
/// templates are present that can have poles only at poles of the phase.
pub(super) fn split_rational_shifts(
    phase: &Frac,
    input: &Frac,
    max_degree: usize,
) -> Option<(Frac, Frac, BTreeMap<Q, Q>)> {
    let (slope, [residual], shifts) = fit_shifts(
        phase,
        std::array::from_ref(input),
        max_degree,
        |[p], slope| Some([p.derivative()?.add(&slope.mul(p)?)?]),
    )?;
    Some((
        slope,
        residual,
        shifts
            .into_iter()
            .map(|(shift, [weight])| (shift, weight))
            .collect(),
    ))
}

/// The conjugate-wave analogue of the Ei reduction. For real g and
/// alpha, D[Ci(g-alpha) + i Si(g-alpha)] is
/// exp(i*(g-alpha))*Dg/(g-alpha). Exact reduction removes the residual
/// with the same Gaussian Risch equation used by elementary Fourier modes.
pub(super) fn reduce_wave(
    phase: &Frac,
    input: &[Frac; 2],
    max_degree: usize,
) -> Option<((Frac, Frac), Shifts<2>)> {
    let (slope, [re, im], shifts) = fit_shifts(phase, input, max_degree, |[p, q], slope| {
        Some([
            p.derivative()?.sub(&slope.mul(q)?)?,
            q.derivative()?.add(&slope.mul(p)?)?,
        ])
    })?;
    if shifts.is_empty() {
        return None;
    }
    let solution =
        rational_rde::solve_rational_phase(&Frac::zero(), &slope, &re, &im, max_degree).ok()??;
    Some((solution, shifts))
}

fn fit_shifts<const N: usize>(
    phase: &Frac,
    input: &[Frac; N],
    max_degree: usize,
    apply: fn(&[Frac; N], &Frac) -> Option<[Frac; N]>,
) -> Option<(Frac, [Frac; N], Shifts<N>)> {
    let slope = phase.derivative()?;
    if slope.is_zero()
        || [phase, &slope]
            .into_iter()
            .chain(input)
            .any(|p| !bounded(p, max_degree))
    {
        return None;
    }
    let denominator = input.iter().try_fold(vec![Q::one()], |common, part| {
        let next = rational_rde::lcm(&common, &part.den).ok()?;
        (next.len().saturating_sub(1) <= max_degree).then_some(next)
    })?;
    let mut residues = BTreeMap::new();
    for (factor, _) in univariate::factor_checked(&denominator)?.1 {
        crate::cancellation::checkpoint().ok()?;
        let factor = factor.into_iter().map(Q::from_integer).collect::<QPoly>();
        let Some(den) = x::inverse_mod(&phase.den, &factor) else {
            // A pole of the phase is a special place of the RDE.
            continue;
        };
        let Some(residue) = normal_residue(input, &factor, |p| apply(p, &slope))? else {
            continue;
        };
        let alpha = x::rem(&x::mul(&phase.num, &den), &factor)?;
        add_residue(&mut residues, constant(&alpha)?, residue, phase, &factor)?;
    }
    if phase.num.len() <= phase.den.len() {
        // A regular fiber may consist solely of infinity, e.g. g=1/x
        // at alpha=0. Inspect the differential in the chart z=1/x.
        let z = [Q::zero(), Q::one()];
        let phase_at_z = reciprocal_chart(phase, 0)?;
        let slope_at_z = phase_at_z.derivative()?;
        let input_at_z = try_array(|i| Some(reciprocal_chart(&input[i], -2)?.neg()))?;
        if let Some(residue) = normal_residue(&input_at_z, &z, |p| apply(p, &slope_at_z))? {
            let alpha =
                phase_at_z.num.first().cloned().unwrap_or_else(Q::zero) / phase_at_z.den.first()?;
            add_residue(&mut residues, alpha, residue, &phase_at_z, &z)?;
        }
    }
    let mut residual = input.clone();
    for (alpha, coefficient) in &residues {
        let argument = phase.sub(&Frac::constant(alpha.clone()))?;
        let logarithmic = slope.div(&argument)?;
        residual = try_array(|i| {
            let next = residual[i].sub(&logarithmic.scale_poly(&[coefficient[i].clone()])?)?;
            bounded(&next, max_degree).then_some(next)
        })?;
    }
    Some((slope, residual, residues))
}

fn bounded(
    value: &Frac,
    max_degree: usize,
) -> bool {
    value.den.len().max(value.num.len()).saturating_sub(1) <= max_degree
}

fn add_residue<const N: usize>(
    residues: &mut Shifts<N>,
    alpha: Q,
    residue: [Q; N],
    phase: &Frac,
    factor: &[Q],
) -> Option<()> {
    let argument = phase.sub(&Frac::constant(alpha.clone()))?;
    let (order, _) = split_off(&argument.num, factor)?;
    if order == 0 {
        return None;
    }
    let order = Q::from_integer(order.into());
    let weight = residue.map(|value| value / &order);
    if let Some(previous) = residues.insert(alpha, weight.clone())
        && previous != weight
    {
        return None;
    }
    (residues.len() <= MAX_RESIDUES).then_some(())
}

/// The ordinary residue after removing the uniquely forced principal
/// part of a prospective solution. Since a is regular at p, a term
/// C/p^(m-1) has highest coefficient (1-m)*C*D(p) mod p. Terms from
/// the multiplier affect only later steps. A simple residue cannot then
/// be removed by any pole of a rational solution.
fn normal_residue<const N: usize>(
    input: &[Frac; N],
    factor: &[Q],
    apply: impl Fn(&[Frac; N]) -> Option<[Frac; N]>,
) -> super::CheckedSearch<[Q; N]> {
    let derivative_inverse = x::inverse_mod(&x::derivative(factor), factor)?;
    let mut residual = input.clone();
    let mut previous = None;
    loop {
        crate::cancellation::checkpoint().ok()?;
        let places = try_array::<_, N>(|i| split_off(&residual[i].den, factor))?;
        let order = places.iter().map(|(order, _)| *order).max()?;
        if order == 0 {
            return Some(None);
        }
        if previous.is_some_and(|last| order >= last) {
            return None;
        }
        let leading = try_array::<_, N>(|i| {
            let (at_place, cofactor) = &places[i];
            if *at_place < order {
                return Some(Vec::new());
            }
            let inverse = x::inverse_mod(cofactor, factor)?;
            let scale = x::mul(&inverse, &derivative_inverse);
            x::rem(&x::mul(&residual[i].num, &scale), factor)
        })?;
        if order == 1 {
            return try_array(|i| constant(&leading[i])).map(Some);
        }
        let power = order - 1;
        let weight = -Q::one() / Q::from_integer(power.into());
        let denominator = x::pow(factor, power);
        let term = try_array(|i| Frac::new(&x::scale(&leading[i], &weight), &denominator))?;
        let change = apply(&term)?;
        residual = try_array(|i| residual[i].sub(&change[i]))?;
        previous = Some(order);
    }
}

fn try_array<T, const N: usize>(mut generate: impl FnMut(usize) -> Option<T>) -> Option<[T; N]> {
    (0..N)
        .map(&mut generate)
        .collect::<Option<Vec<_>>>()?
        .try_into()
        .ok()
}

fn split_off(
    polynomial: &[Q],
    factor: &[Q],
) -> Option<(u32, QPoly)> {
    if polynomial.is_empty() {
        return None;
    }
    let mut polynomial = polynomial.to_vec();
    let mut order = 0u32;
    while let Some(quotient) = x::div_exact(&polynomial, factor) {
        polynomial = quotient;
        order = order.checked_add(1)?;
    }
    Some((order, polynomial))
}

fn constant(polynomial: &[Q]) -> Option<Q> {
    match polynomial {
        | [] => Some(Q::zero()),
        | [value] => Some(value.clone()),
        | _ => None,
    }
}

fn reciprocal_chart(
    f: &Frac,
    power: i64,
) -> Option<Frac> {
    if f.is_zero() {
        return Some(Frac::zero());
    }
    let exponent = i64::try_from(f.den.len()).ok()? - i64::try_from(f.num.len()).ok()? + power;
    let flip = |p: &[Q], n: i64| {
        let mut out = vec![Q::zero(); usize::try_from(n.max(0)).ok()?];
        out.extend(p.iter().rev().cloned());
        Some(super::poly::trim(out))
    };
    Frac::new(&flip(&f.num, exponent)?, &flip(&f.den, -exponent)?)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gaussian_reduction_combines_coupled_high_poles_and_shared_fibers() {
        let x = Frac::polynomial(&[Q::zero(), Q::one()]);
        let one = Frac::constant(Q::one());
        let phase = x.mul(&x).unwrap();
        let rate = phase.derivative().unwrap();
        let fiber = phase.sub(&one).unwrap();
        let elementary = one.div(&x.sub(&one).unwrap()).unwrap();
        let three = Q::from_integer(3.into());
        let projection = rate
            .div(&fiber)
            .unwrap()
            .scale_poly(std::slice::from_ref(&three))
            .unwrap();
        let input = [
            elementary.derivative().unwrap().add(&projection).unwrap(),
            rate.mul(&elementary).unwrap(),
        ];
        let (solution, shifts) = reduce_wave(&phase, &input, 24).unwrap();
        assert_eq!(shifts, BTreeMap::from([(Q::one(), [three, Q::zero()])]));
        assert_eq!(solution, (elementary.clone(), Frac::zero()));
        // A remaining pole in one branch of this fiber cannot be removed
        // by a single special-function identity.
        assert!(reduce_wave(&phase, &[elementary, Frac::zero()], 24).is_none());
    }

    #[test]
    fn rational_shifts_check_ordinary_critical_and_infinite_fibers() {
        let t = Frac::polynomial(&[Q::zero(), Q::one()]);
        let one = Frac::constant(Q::one());
        let square = t.mul(&t).unwrap();
        let slope = square.derivative().unwrap();
        let elementary = one.div(&t.sub(&one).unwrap()).unwrap();
        let zero = Q::zero();
        let three = Q::from_integer(3.into());
        let input = elementary
            .derivative()
            .unwrap()
            .add(&slope.mul(&elementary).unwrap())
            .unwrap()
            .add(
                &slope
                    .div(&square.sub(&one).unwrap())
                    .unwrap()
                    .scale_poly(std::slice::from_ref(&three))
                    .unwrap(),
            )
            .unwrap()
            .add(&slope.div(&square).unwrap())
            .unwrap();
        let (rational, shifts) = reduce(&square, &input, 32).unwrap();
        assert_eq!(rational, elementary);
        assert_eq!(
            shifts,
            BTreeMap::from([(zero.clone(), Q::one()), (Q::one(), three)])
        );
        assert!(reduce(&square, &elementary, 32).is_none());
        let reciprocal = one.div(&t).unwrap();
        let (rational, shifts) = reduce(&reciprocal, &reciprocal.neg(), 32).unwrap();
        assert!(rational.is_zero());
        assert_eq!(shifts, BTreeMap::from([(zero, Q::one())]));
    }
}
