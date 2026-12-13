//! Recombination constraints from modular logarithmic derivatives.
//!
//! On a ray Y = t v, write `F = A_i B_i` for the formal monic lift of
//! section factor i and its complement. For a global factor G with
//! indicator u, `sum_i u_i B_i (A_i)_X = (F/G) G_X` has total degree
//! at most D-1. Thus every coefficient of X^j t^k with j+k >= D yields
//! one homogeneous equation on u. Bad rays may give fewer equations.
//! No completeness assumption on the span of the rays is needed.
//!
//! Work over a prime at which F and its monic labels are integral and
//! the labels remain pairwise coprime. Global monic factors are then
//! integral too by Gauss's lemma. Each rational indicator remains a
//! binary vector in the modular nullspace, so pruning is exact.

use std::collections::BTreeMap;

use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::ToPrimitive;

use super::super::WORD_PRIMES;
use super::super::ext_gcd_fp;
use super::super::fp_add;
use super::super::fp_inv;
use super::super::fp_mul;
use super::super::fp_poly_add;
use super::super::fp_poly_divrem;
use super::super::fp_poly_mul;
use super::super::fp_poly_rem;
use super::super::fp_poly_sub;
use super::super::fp_pow;
use super::super::fp_sub;
use super::super::trim_fp;
use super::CAP;
use super::Poly;
use super::QPoly;
use super::checkpoint;
use crate::kernels::par;

type Series = Vec<Vec<u64>>;

/// Incremental RREF. A missing row marks a free coordinate.
/// Rows stay in the original order of the rational section labels.
pub(super) struct Kernel {
    rows: Vec<Option<Vec<u64>>>,
    prime: u64,
    rank: usize,
}

impl Kernel {
    pub(super) fn is_free(
        &self,
        index: usize,
    ) -> bool {
        self.rows[index].is_none()
    }

    pub(super) fn indicator(
        &self,
        ones: &[usize],
    ) -> Option<Vec<bool>> {
        let mut bits = vec![false; self.rows.len()];
        for &i in ones {
            bits[i] = true;
        }
        for (i, row) in self.rows.iter().enumerate() {
            if let Some(coeffs) = row {
                let value = ones
                    .iter()
                    .fold(0, |sum, &j| fp_sub(sum, coeffs[j], self.prime));
                if value > 1 {
                    return None;
                }
                bits[i] = value == 1;
            }
        }
        Some(bits)
    }

    fn insert(
        &mut self,
        mut row: Vec<u64>,
    ) -> Option<()> {
        let p = self.prime;
        // The whole product always belongs to the kernel.
        if row.iter().fold(0, |sum, &value| fp_add(sum, value, p)) != 0 {
            return None;
        }
        let subtract = |target: &mut Vec<u64>, source: &[u64], i: usize| {
            let coefficient = target[i];
            if coefficient != 0 {
                for (value, &x) in target.iter_mut().zip(source) {
                    *value = fp_sub(*value, fp_mul(coefficient, x, p), p);
                }
            }
        };
        for (i, basis) in self.rows.iter().enumerate() {
            if let Some(source) = basis {
                subtract(&mut row, source, i);
            }
        }
        let Some(pivot) = row.iter().position(|&x| x != 0) else {
            return Some(());
        };
        let inverse = fp_inv(row[pivot], p);
        for value in &mut row {
            *value = fp_mul(*value, inverse, p);
        }
        for existing in self.rows.iter_mut().flatten() {
            subtract(existing, &row, pivot);
        }
        self.rows[pivot] = Some(row);
        self.rank += 1;
        Some(())
    }
}

fn residue(
    value: &BigRational,
    prime: u64,
) -> Option<u64> {
    let modulus = BigInt::from(prime);
    let numerator = value.numer().mod_floor(&modulus).to_u64()?;
    let denominator = value.denom().mod_floor(&modulus).to_u64()?;
    (denominator != 0).then(|| fp_mul(numerator, fp_inv(denominator, prime), prime))
}

fn ray(
    polynomial: &Poly,
    main: u32,
    precision: usize,
    p: u64,
    seed: u64,
) -> Option<Series> {
    let d = polynomial.total_degree() as usize;
    let mut image = vec![vec![0; d + 1]; precision + 1];
    let mut state = seed;
    let mut direction = BTreeMap::new();
    for (mono, coefficient) in polynomial.terms() {
        let mut x = 0;
        let mut k = 0;
        let mut value = residue(&coefficient.to_rational()?, p)?;
        for &(variable, exponent) in mono {
            if variable == main {
                x = exponent as usize;
            } else {
                k += exponent as usize;
                let scale = direction.entry(variable).or_insert_with(|| {
                    state ^= state << 13;
                    state ^= state >> 7;
                    state ^= state << 17;
                    1 + state % (p - 1)
                });
                value = fp_mul(value, fp_pow(*scale, u64::from(exponent), p), p);
            }
        }
        if k <= precision {
            image[k][x] = fp_add(image[k][x], value, p);
        }
    }
    for layer in &mut image {
        trim_fp(layer);
    }
    Some(image)
}

struct Seed {
    a: Vec<u64>,
    b: Vec<u64>,
    inverse: Vec<u64>,
}

impl Seed {
    fn new(
        section: &[u64],
        label: &[BigRational],
        p: u64,
    ) -> Option<Self> {
        let a = label
            .iter()
            .map(|c| residue(c, p))
            .collect::<Option<Vec<_>>>()?;
        let (b, remainder) = fp_poly_divrem(section, &a, p);
        if !remainder.is_empty() || b.len() < 2 {
            return None;
        }
        let (gcd, inverse, _) = ext_gcd_fp(&b, &a, p);
        if gcd != [1] || fp_poly_rem(&fp_poly_mul(&b, &inverse, p), &a, p) != [1] {
            return None;
        }
        Some(Self { a, b, inverse })
    }
}

/// Extend all formal pairs in lockstep. Only the current logarithmic
/// coefficient slab survives until the next elimination barrier.
struct Jet<'a> {
    seed: &'a Seed,
    left: Series,
    right: Series,
    derivative: Series,
}

struct Layer {
    left: Vec<u64>,
    right: Vec<u64>,
    derivative: Vec<u64>,
    constraints: Vec<u64>,
}

impl<'a> Jet<'a> {
    fn new(
        seed: &'a Seed,
        p: u64,
    ) -> Self {
        Self {
            seed,
            left: vec![seed.a.clone()],
            right: vec![seed.b.clone()],
            derivative: vec![differentiate(&seed.a, p)],
        }
    }

    fn extend(
        &self,
        image: &[u64],
        p: u64,
    ) -> Option<Layer> {
        checkpoint().ok()?;
        let k = self.left.len();
        let d = self.seed.a.len() + self.seed.b.len() - 2;
        let mut residual = image.to_vec();
        let mut log = Vec::new();
        for j in 1..k {
            let other = &self.right[k - j];
            if self.left[j].is_empty() || other.is_empty() {
                continue;
            }
            residual = fp_poly_sub(&residual, &fp_poly_mul(&self.left[j], other, p), p);
            log = fp_poly_add(&log, &fp_poly_mul(&self.derivative[j], other, p), p);
        }
        let left = fp_poly_rem(
            &fp_poly_mul(&residual, &self.seed.inverse, p),
            &self.seed.a,
            p,
        );
        let remaining = fp_poly_sub(&residual, &fp_poly_mul(&left, &self.seed.b, p), p);
        let (right, rem) = fp_poly_divrem(&remaining, &self.seed.a, p);
        if !rem.is_empty() || right.len() >= self.seed.b.len() {
            return None;
        }
        let derivative = differentiate(&left, p);
        log = fp_poly_add(&log, &fp_poly_mul(&derivative, &self.seed.b, p), p);
        log = fp_poly_add(&log, &fp_poly_mul(&self.derivative[0], &right, p), p);
        // The leading X^{D-1} term is constant in t by monicity.
        let constraints = (d.saturating_sub(k)..d - 1)
            .map(|j| log.get(j).copied().unwrap_or(0))
            .collect();
        Some(Layer {
            left,
            right,
            derivative,
            constraints,
        })
    }
}

fn differentiate(
    poly: &[u64],
    p: u64,
) -> Vec<u64> {
    poly.iter()
        .enumerate()
        .skip(1)
        .map(|(i, &c)| fp_mul(c, i as u64, p))
        .collect()
}

pub(super) fn constraints(
    polynomial: &Poly,
    main: u32,
    sections: &[QPoly],
) -> Option<Kernel> {
    let n = sections.len();
    let degree = polynomial.total_degree() as usize;
    if n < 2 || n > degree || polynomial.degree_in(main) != polynomial.total_degree() {
        return None;
    }
    let empty = |prime| {
        Kernel {
            rows: vec![None; n],
            prime,
            rank: 0,
        }
    };
    // O(n D precision) field elements across all workers. Lower precision
    // simply leaves more free coordinates for the exact search.
    let precision = (2 * degree).min(CAP / n.checked_mul(degree)?);
    if precision < 2 {
        return Some(empty(WORD_PRIMES[0]));
    }
    let directions = if polynomial.support().len() == 2 {
        1
    } else {
        2
    };
    for &prime in WORD_PRIMES.iter().take(8) {
        checkpoint().ok()?;
        let Some(first) = ray(polynomial, main, precision, prime, 0x243f6a8885a308d3) else {
            continue;
        };
        let Some(seeds) = sections
            .iter()
            .map(|label| Seed::new(&first[0], label, prime))
            .collect::<Option<Vec<_>>>()
        else {
            continue;
        };
        let mut kernel = empty(prime);
        for index in 0..directions {
            let second;
            let image = if index == 0 {
                &first
            } else {
                second = ray(polynomial, main, precision, prime, 0x13198a2e03707344)?;
                &second
            };
            let mut jets: Vec<_> = seeds.iter().map(|seed| Jet::new(seed, prime)).collect();
            for (k, layer) in image.iter().enumerate().skip(1) {
                let updates = par::map_slice(&jets, 3, |jet| jet.extend(layer, prime))
                    .into_iter()
                    .collect::<Option<Vec<_>>>()?;
                for row in 0..updates[0].constraints.len() {
                    checkpoint().ok()?;
                    kernel.insert(
                        updates
                            .iter()
                            .map(|update| update.constraints[row])
                            .collect(),
                    )?;
                }
                // With <= 3 free bits there are <= 3 nontrivial
                // complementary pairs left. Hand those to the exact
                // solver instead of lifting a large fibre to order 2D.
                if k >= 2 && kernel.rank + 3 >= n {
                    return Some(kernel);
                }
                for (jet, update) in jets.iter_mut().zip(updates) {
                    jet.left.push(update.left);
                    jet.right.push(update.right);
                    jet.derivative.push(update.derivative);
                }
            }
        }
        return Some(kernel);
    }
    // Even when every modular image collides, all binary choices are
    // still searchable over Q. No row, hence no pruning in this case.
    Some(empty(WORD_PRIMES[0]))
}
