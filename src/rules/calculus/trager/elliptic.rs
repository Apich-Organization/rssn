//! Torsion bounds via good reduction of a cubic model.
//!
//! Prime-to-characteristic torsion injects under good reduction. If an
//! original class is torsion and the orders in two reductions are `m,n`,
//! its order is `lcm(m,n)`. Disagreement after removing powers of both
//! characteristics proves infinite order.

use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::ToPrimitive;

/// A rational point on `y^2 = H(x)` and its coefficient in a degree-zero divisor.
pub(super) type WeightedPoint = (BigRational, BigRational, i64);

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Reduction {
    pub prime: i64,
    pub order: i64,
}

pub(super) enum Torsion {
    Incompatible([Reduction; 2]),
    RequiredOrder {
        order: i64,
        reductions: [Reduction; 2],
    },
}

pub(super) fn torsion_bound(
    radicand: &[BigRational],
    points: &[WeightedPoint],
) -> Option<Torsion> {
    let mut previous = Vec::new();
    let mut bound = None;
    for prime in [11, 13, 5, 7, 17, 19, 23, 29, 31] {
        crate::cancellation::checkpoint().ok()?;
        let Some(order) = order_mod_prime(radicand, points, prime) else {
            continue;
        };
        let reduction = Reduction { prime, order };
        for &earlier in &previous {
            let pair: [Reduction; 2] = [earlier, reduction];
            let remove_primes = |mut value: i64| {
                for bad_prime in pair.map(|r| r.prime) {
                    while value % bad_prime == 0 {
                        value /= bad_prime;
                    }
                }
                value
            };
            if remove_primes(earlier.order) != remove_primes(order) {
                return Some(Torsion::Incompatible(pair));
            }
            let required_order = earlier.order.lcm(&order);
            if bound
                .as_ref()
                .is_none_or(|(best, _)| required_order < *best)
            {
                bound = Some((required_order, pair));
            }
        }
        previous.push(reduction);
    }
    let (order, reductions) = bound?;
    Some(Torsion::RequiredOrder { order, reductions })
}

/// Exact order of the class in the reduced elliptic curve over `F_prime`.
/// The caller supplies one of the fixed primes used by `torsion_bound`.
pub(super) fn order_mod_prime(
    radicand: &[BigRational],
    points: &[WeightedPoint],
    prime: i64,
) -> Option<i64> {
    let [a0, a1, a2, a3] = radicand else {
        return None;
    };
    let leading = rational_mod(a3, prime)?;
    if leading == 0 {
        return None;
    }
    // X = a3*x, Y = a3*y gives the monic Weierstrass equation.
    let a = rational_mod(a2, prime)?;
    let b = (rational_mod(a1, prime)? * leading).rem_euclid(prime);
    let c = (rational_mod(a0, prime)? * leading * leading).rem_euclid(prime);
    // Any repeated factor of a cubic over a finite field has a root in
    // that field. Checking all possible X proves smooth reduction here.
    if (0..prime).any(|x| {
        (((x + a) * x + b) * x + c).rem_euclid(prime) == 0
            && ((3 * x + 2 * a) * x + b).rem_euclid(prime) == 0
    }) {
        return None;
    }
    let curve = Curve { prime, a, b };
    let mut class = None;
    for (x, y, coefficient) in points {
        let x = (rational_mod(x, prime)? * leading).rem_euclid(prime);
        let y = (rational_mod(y, prime)? * leading).rem_euclid(prime);
        if (y * y - (((x + a) * x + b) * x + c)).rem_euclid(prime) != 0 {
            return None;
        }
        class = curve.add(class, curve.multiply(x, y, *coefficient)?)?;
    }
    let mut power = class;
    // There are at most two Y coordinates for each X, plus infinity.
    for order in 1..=2 * prime + 1 {
        if power.is_none() {
            return Some(order);
        }
        power = curve.add(power, class)?;
    }
    None
}

type Point = Option<(i64, i64)>;

struct Curve {
    prime: i64,
    a: i64,
    b: i64,
}

impl Curve {
    fn add(
        &self,
        left: Point,
        right: Point,
    ) -> Option<Point> {
        let (Some((x, y)), Some((u, v))) = (left, right) else {
            return Some(left.or(right));
        };
        if x == u && (y + v).rem_euclid(self.prime) == 0 {
            return Some(None);
        }
        let (numerator, denominator) = if x == u {
            ((3 * x + 2 * self.a) * x + self.b, 2 * y)
        } else {
            (v - y, u - x)
        };
        let slope = (numerator * inverse_mod(denominator, self.prime)?).rem_euclid(self.prime);
        let target_x = (slope * slope - self.a - x - u).rem_euclid(self.prime);
        let target_y = (slope * (x - target_x) - y).rem_euclid(self.prime);
        Some(Some((target_x, target_y)))
    }

    fn multiply(
        &self,
        x: i64,
        y: i64,
        coefficient: i64,
    ) -> Option<Point> {
        let y = if coefficient < 0 {
            (-y).rem_euclid(self.prime)
        } else {
            y
        };
        let mut power = Some((x, y));
        let mut count = coefficient.unsigned_abs();
        let mut result = None;
        while count > 0 {
            if count & 1 == 1 {
                result = self.add(result, power)?;
            }
            count >>= 1;
            if count > 0 {
                power = self.add(power, power)?;
            }
        }
        Some(result)
    }
}

fn inverse_mod(
    value: i64,
    prime: i64,
) -> Option<i64> {
    let value = value.rem_euclid(prime);
    (1..prime).find(|inverse| (value * inverse).rem_euclid(prime) == 1)
}

fn rational_mod(
    value: &BigRational,
    prime: i64,
) -> Option<i64> {
    let modulus = BigInt::from(prime);
    let numerator = (value.numer() % &modulus).to_i64()?;
    let denominator = (value.denom() % &modulus).to_i64()?;
    Some((numerator * inverse_mod(denominator, prime)?).rem_euclid(prime))
}
