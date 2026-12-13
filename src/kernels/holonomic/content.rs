//! Polynomial content reduction for rational-function arithmetic.
//!
//! Implicit differentiation produces long chains of cancellations. Ordinary
//! Euclidean division in `Q[x]` lets denominators grow from step to step even
//! for coprime inputs. Here a degree-preserving modular image can *prove*
//! coprimality. Every inconclusive image goes through a primitive integer
//! pseudo-remainder sequence, where the gcd is unchanged up to units in Q.

use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::One;
use num_traits::ToPrimitive;
use num_traits::Zero;

use super::Poly;
use super::Q;

fn remove_content(p: &mut [BigInt]) {
    let mut gcd = BigInt::zero();
    for c in p.iter() {
        gcd = gcd.gcd(c);
        if gcd.is_one() {
            return;
        }
    }
    if !gcd.is_zero() {
        for c in p {
            *c /= &gcd;
        }
    }
}

fn primitive_integer(p: &[Q]) -> Vec<BigInt> {
    let scale = p.iter().fold(BigInt::one(), |d, c| d.lcm(c.denom()));
    let mut out: Vec<_> = p
        .iter()
        .map(|c| {
            if c.denom().is_one() {
                c.numer() * &scale
            } else {
                c.numer() * (&scale / c.denom())
            }
        })
        .collect();
    remove_content(&mut out);
    out
}

/// The prime 2^31 - 1 keeps even the difference of two signed residue
/// products within i64. Each pseudo-division step rescales the current
/// dividend by a nonzero field element. A common primitive factor over Z
/// would survive reduction since neither leading coefficient vanished.
fn coprime_image(
    a: &[BigInt],
    b: &[BigInt],
) -> bool {
    const PRIME: i64 = 2_147_483_647;
    let image =
        |p: &[BigInt]| -> Option<Vec<i64>> { p.iter().map(|c| (c % PRIME).to_i64()).collect() };
    let (Some(mut x), Some(mut y)) = (image(a), image(b)) else {
        return false;
    };
    if x.last() == Some(&0) || y.last() == Some(&0) {
        return false;
    }
    while let Some(&lead) = y.last() {
        if y.len() == 1 {
            return true;
        }
        while x.len() >= y.len() {
            let at = x.len() - y.len();
            let Some(top) = x.pop() else {
                return false;
            };
            let (low, high) = x.split_at_mut(at);
            for c in low {
                *c = (*c * lead) % PRIME;
            }
            for (c, divisor) in high.iter_mut().zip(&y) {
                *c = (*c * lead - top * divisor) % PRIME;
            }
            while x.last() == Some(&0) {
                x.pop();
            }
        }
        std::mem::swap(&mut x, &mut y);
    }
    false
}

fn remainder(
    mut x: Vec<BigInt>,
    y: &[BigInt],
) -> Vec<BigInt> {
    let Some(lead) = y.last() else {
        return x;
    };
    while x.len() >= y.len() {
        let at = x.len() - y.len();
        let Some(top) = x.pop() else {
            break;
        };
        // Divide the two leading coefficients by their common factor
        // before multiplying the rest of each polynomial.
        let common = lead.gcd(&top);
        let scale = lead / &common;
        let quotient = top / common;
        if !scale.is_one() {
            for c in &mut x {
                *c *= &scale;
            }
        }
        for (c, divisor) in x[at..].iter_mut().zip(y) {
            if !divisor.is_zero() {
                *c -= &quotient * divisor;
            }
        }
        while x.last().is_some_and(Zero::is_zero) {
            x.pop();
        }
    }
    remove_content(&mut x);
    x
}

/// Monic gcd of trimmed inputs. The gcd of two zeros is zero.
pub(super) fn gcd(
    a: &[Q],
    b: &[Q],
) -> Poly {
    if a.len() == 1 || b.len() == 1 {
        return vec![Q::one()];
    }
    if a.is_empty() || b.is_empty() || a == b {
        let p = if a.is_empty() { b } else { a };
        return p
            .last()
            .map_or_else(Vec::new, |lead| p.iter().map(|c| c / lead).collect());
    }
    let mut x = primitive_integer(a);
    let mut y = primitive_integer(b);
    if coprime_image(&x, &y) {
        return vec![Q::one()];
    }
    if x.len() < y.len() {
        std::mem::swap(&mut x, &mut y);
    }
    while !y.is_empty() {
        if y.len() == 1 {
            return vec![Q::one()];
        }
        let r = remainder(x, &y);
        x = y;
        y = r;
    }
    let Some(lead) = x.last().cloned() else {
        return vec![];
    };
    x.into_iter().map(|c| Q::new(c, lead.clone())).collect()
}
