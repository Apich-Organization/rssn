//! Good prime reductions of coefficient-field specializations.

use super::Barrett;
use super::BigRational;
use super::BigUint;
use super::Budget;
use super::Field;
use super::JacobianOrder;
use super::KummerModel;
use super::PrimePlace;
use super::finite;
use super::is_prime_miller_rabin;
use super::torsion_multiple;

pub(in crate::rules::calculus) type RelativeKummerOrder = JacobianOrder;

/// The lift of a square-free tame Fp model is used only to invoke the
/// shared finite counter. Generic good reduction also requires the
/// specialization and its disjoint divisor support, checked by the
/// relative integration caller.
pub(in crate::rules::calculus) fn relative_kummer_order(
    rank: usize,
    prime: u64,
    radicand: &[u64],
    support: &[Vec<u64>],
    remaining: &mut u64,
) -> Option<RelativeKummerOrder> {
    if !(2..=16).contains(&rank)
        || !is_prime_miller_rabin(prime)
        || prime.is_multiple_of(rank as u64)
        || radicand.last() == Some(&0)
        || radicand.iter().any(|&value| value >= prime)
    {
        return None;
    }
    let field = Field::prime(Barrett::new(prime)?);
    if !finite::coprime(&field, radicand, &finite::derivative(&field, radicand)).ok()? {
        return None;
    }
    for (index, factor) in support.iter().enumerate() {
        if factor.len() < 2
            || factor.last() != Some(&1)
            || factor.iter().any(|&value| value >= prime)
            || !finite::coprime(&field, factor, &finite::derivative(&field, factor)).ok()?
            || !finite::coprime(&field, factor, radicand).ok()?
        {
            return None;
        }
        for previous in &support[..index] {
            if !finite::coprime(&field, factor, previous).ok()? {
                return None;
            }
        }
    }
    let lifted = radicand
        .iter()
        .map(|&coefficient| BigRational::from_integer(coefficient.into()))
        .collect::<Vec<_>>();
    let model = if rank == 2 {
        KummerModel::rational(&lifted).ok()?
    } else {
        KummerModel::over_rationals(&lifted, rank as u64).ok()?
    };
    let mut budget = Budget::new(*remaining);
    let result = JacobianOrder::prove(&model, PrimePlace::rational(prime), &mut budget).ok();
    *remaining = budget.remaining;
    result
}

pub(in crate::rules::calculus) fn relative_kummer_multiple(
    first: &RelativeKummerOrder,
    second: &RelativeKummerOrder,
) -> BigUint {
    torsion_multiple(first, second)
}
