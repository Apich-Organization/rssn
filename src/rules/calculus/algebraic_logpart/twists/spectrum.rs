//! Extract squared-residue fibers without having to factor the pole support.
//!
//! In Q[x]/S write U=H²/(S'²D). If S is monic, square-free, of degree s,
//! the coefficient of x^(s−1) in U^j S' mod S is Tr(U^j) by interpolation.
//! Every distinct value u contributes a nonzero multiplicity times u^j.
//! The shortest recurrence of these moments therefore has polynomial
//! ∏(z−u), with no random choice of a projection and no power matrix.

use num_rational::BigRational as Q;
use num_traits::One;
use num_traits::Zero;

use crate::rules::poly::univariate;
use crate::rules::poly::univariate::QPoly;

use super::bounded;
use super::field;

fn vanishes(
    connection: &[Q],
    value: &[Q],
    modulus: &[Q],
) -> Option<bool> {
    let mut image = Vec::new();
    for coefficient in connection {
        image = field::rem(&field::mul(&image, value), modulus)?;
        image = field::add(&image, std::slice::from_ref(coefficient));
        if !bounded(&image) {
            return None;
        }
    }
    Some(image.is_empty())
}

/// Streaming Berlekamp–Massey over Q. Use geometric checkpoints to exit
/// early when a few distinct residues occur above a large support.
fn minimal(
    value: &[Q],
    modulus: &[Q],
) -> Option<QPoly> {
    let s = field::degree(modulus)?;
    let mut power = field::derivative(modulus);
    let mut moments = Vec::with_capacity(2 * s);
    let mut connection = vec![Q::one()];
    let mut previous = connection.clone();
    let mut pivot = Q::one();
    let mut lag = 1;
    let mut order = 0;
    for n in 0..2 * s {
        crate::cancellation::checkpoint().ok()?;
        if !bounded(&power) {
            return None;
        }
        let trace = power.get(s - 1).cloned().unwrap_or_else(Q::zero);
        moments.push(trace.clone());
        let mut discrepancy = trace;
        for (i, c) in connection.iter().enumerate().skip(1) {
            discrepancy += c * &moments[n - i];
        }
        if discrepancy.is_zero() {
            lag += 1;
        } else {
            let update = &discrepancy / &pivot;
            let old = connection.clone();
            connection.resize(connection.len().max(previous.len() + lag), Q::zero());
            for (slot, c) in connection.iter_mut().skip(lag).zip(&previous) {
                *slot -= &update * c;
            }
            if 2 * order <= n {
                order = n + 1 - order;
                previous = old;
                pivot = discrepancy;
                lag = 1;
            } else {
                lag += 1;
            }
            if !bounded(&connection) {
                return None;
            }
        }
        let length = n + 1;
        if length >= 2 * order
            && (length.is_power_of_two() || length == 2 * s)
            && vanishes(&connection, value, modulus)?
        {
            connection.reverse();
            return Some(connection);
        }
        power = field::rem(&field::mul(&power, value), modulus)?;
    }
    None
}

/// Return the rational support blocks. Rational splitting of the minimal
/// polynomial is required by the square-class solver. If computing the
/// moments exceeds its coefficient budget, split S directly instead.
pub(super) fn blocks(
    value: &[Q],
    modulus: &[Q],
) -> Option<Vec<(QPoly, Q)>> {
    if let [constant] = value {
        return Some(vec![(modulus.to_vec(), constant.clone())]);
    }
    let mut blocks = Vec::new();
    if let Some(polynomial) = minimal(value, modulus) {
        let roots = univariate::rational_roots_checked(&polynomial)?;
        if roots.len() != field::degree(&polynomial)? {
            return None;
        }
        let mut product = vec![Q::one()];
        for root in roots {
            let difference = field::sub(value, std::slice::from_ref(&root));
            let w = field::gcd(modulus, &difference);
            if w.len() <= 1 {
                return None;
            }
            product = field::mul(&product, &w);
            blocks.push((w, root));
        }
        if product != modulus {
            return None;
        }
    } else {
        crate::cancellation::checkpoint().ok()?;
        for (factor, exponent) in univariate::factor_checked(modulus)?.1 {
            if exponent != 1 {
                return None;
            }
            let w = super::super::monic_factor(&factor);
            let remainder = field::rem(value, &w)?;
            let [root] = remainder.as_slice() else {
                return None;
            };
            blocks.push((w, root.clone()));
        }
    }
    Some(blocks)
}
