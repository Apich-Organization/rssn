//! Exact real partial fractions over cyclotomic fields.

use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::One;
use num_traits::Zero;

use super::super::algebraic_field as poly;
use super::Integrator;
use crate::graph::NodeId;
use crate::kernels::number_ext::mobius;
use crate::kernels::number_ext::totient_sieve;

/// Determine the order by exact coefficient comparison. For d = φ(n),
/// n ≤ 2d² follows by multiplying p^a / φ(p^a)² over the prime powers:
/// only the factor for 2 can exceed one.
fn order_of(factor: &[BigRational]) -> Option<usize> {
    let degree = factor.len().checked_sub(1)?;
    if degree < 4
        || !degree.is_multiple_of(2)
        || !factor.first()?.is_one()
        || !factor.last()?.is_one()
        || !factor.iter().all(BigRational::is_integer)
    {
        return None;
    }
    let limit = degree.checked_mul(degree)?.checked_mul(2)?;
    if limit > super::FUEL.saturating_mul(16) {
        return None;
    }
    let sieve = totient_sieve(limit).ok()?;
    for (order, &phi) in sieve.iter().enumerate().skip(3) {
        if phi != degree as u64 {
            continue;
        }
        // Φ_n = product (1-x^k)^μ(n/k) for k|n, truncated after x^d.
        // Multiply backwards or divide forwards in the same coefficient array.
        let mut coeff = vec![BigInt::zero(); factor.len()];
        *coeff.first_mut()? = BigInt::one();
        for k in (1..=degree).filter(|k| order.is_multiple_of(*k)) {
            match mobius(i64::try_from(order.checked_div(k)?).ok()?) {
                | 1 => {
                    for j in (k..=degree).rev() {
                        let shift = coeff.get(j.checked_sub(k)?)?.clone();
                        *coeff.get_mut(j)? -= shift;
                    }
                },
                | -1 => {
                    for j in k..=degree {
                        let shift = coeff.get(j.checked_sub(k)?)?.clone();
                        *coeff.get_mut(j)? += shift;
                    }
                },
                | _ => {},
            }
        }
        if coeff.iter().eq(factor.iter().map(BigRational::numer)) {
            return Some(order);
        }
    }
    None
}

impl Integrator<'_, '_> {
    /// Integrate N/F^m when F is a cyclotomic factor from exact partial fractions.
    pub(super) fn partial_fraction_higher_degree(
        &mut self,
        factor: &[BigRational],
        base: NodeId,
        power: u32,
        numerator: &[BigRational],
    ) -> Option<NodeId> {
        let order = order_of(&poly::monic(factor))?;
        let mut pieces = Vec::new();
        let residue = poly::hermite_fraction(factor, power, numerator, |u, k| {
            if !self.spend() {
                return None;
            }
            let term = self.polynomial(u);
            let exponent = self.int(-i64::from(k));
            let reciprocal = self.pow(base, exponent);
            pieces.push(self.mul(&[term, reciprocal]));
            Some(())
        })?;
        let pi_op = self.cx.graph.ops().lookup("pi")?;
        let pi = self.cx.graph.node(pi_op, &[]);
        let x = self.x;
        let two = self.int(2);
        let minus_two = self.int(-2);
        let one = self.int(1);
        let square = self.pow(x, two);
        for j in (1..order.div_ceil(2)).filter(|j| j.gcd(&order) == 1) {
            if !self.spend() {
                return None;
            }
            let (alpha, beta) = self.unit_root(pi, j, order);
            let mut real = Vec::new();
            let mut imag = Vec::new();
            for (p, c) in residue.iter().enumerate().filter(|(_, c)| !c.is_zero()) {
                let coeff = self.rat(c.clone());
                if p == 0 {
                    real.push(coeff);
                    continue;
                }
                let phase = p.checked_mul(j)?.checked_rem(order)?;
                let (re, im) = self.unit_root(pi, phase, order);
                real.push(self.mul(&[coeff, re]));
                imag.push(self.mul(&[coeff, im]));
            }
            // Pair conjugates: Re(R) log((x-α)^2+β²) - 2 Im(R) atan((x-α)/β).
            let linear = self.mul(&[minus_two, alpha, x]);
            let quadratic = self.add(&[square, linear, one]);
            let log = self.call(self.f.ln, quadratic);
            let re = self.add(&real);
            pieces.push(self.mul(&[re, log]));
            if !imag.is_empty() {
                let neg = self.neg(alpha);
                let shifted = self.add(&[x, neg]);
                let arg = self.div(shifted, beta);
                let arc = self.call(self.f.atan, arg);
                let im = self.add(&imag);
                pieces.push(self.mul(&[minus_two, im, arc]));
            }
        }
        Some(self.add(&pieces))
    }

    fn unit_root(
        &mut self,
        pi: NodeId,
        j: usize,
        order: usize,
    ) -> (NodeId, NodeId) {
        let scale = self.rat(BigRational::new(
            BigInt::from(j) << 1usize,
            BigInt::from(order),
        ));
        let theta = self.mul(&[scale, pi]);
        (self.call(self.f.cos, theta), self.call(self.f.sin, theta))
    }
}

#[cfg(test)]
mod tests {
    use num_bigint::BigInt;
    use num_rational::BigRational;
    use num_traits::One;
    use num_traits::Zero;

    use super::order_of;

    #[test]
    fn coefficient_identity_determines_order_even_beyond_small_binomial_tables() {
        // Φ_25(x) = 1 + x^5 + x^10 + x^15 + x^20.
        let mut polynomial: Vec<_> = (0..=20)
            .map(|k| {
                if k % 5 == 0 {
                    BigRational::one()
                } else {
                    BigRational::zero()
                }
            })
            .collect();
        assert_eq!(order_of(&polynomial), Some(25));
        // Perturbation too small for a double-precision root test.
        let epsilon = BigRational::new(BigInt::one(), BigInt::one() << 128usize);
        if let Some(value) = polynomial.get_mut(10) {
            *value += epsilon;
        }
        assert_eq!(order_of(&polynomial), None);
    }
}
