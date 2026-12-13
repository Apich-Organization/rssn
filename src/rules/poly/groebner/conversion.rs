//! Demand-driven FGLM over Q and prime fields.
//!
//! In every supported target order `x_0 > ... > x_(n-1)`. The greatest
//! immediate divisor of m is therefore `m/x_i` for the *last* i in its
//! support. Enqueue m just once, when this divisor enters the staircase,
//! and only if all its other immediate divisors have already entered.
//! A missing divisor means m is a strict multiple of a leading monomial.
//! The queue thus processes exactly D independent monomials (including
//! 1) and the minimal generators of the target leading ideal.
//!
//! Each edge can use the sparsest available parent because multiplication
//! in the quotient commutes. Only the source columns touched by that
//! parent's support are materialized. They are interned by monomial, so
//! `x_i b = x_j c` pays for just one normal form, even across matrices.
//! Missing nontrivial columns are reduced in deterministic parallel batches.
//!
//! A pivot row stores `R = sum h_j NF(s_j)`. For a candidate t start with
//! R = d NF(t), d nonzero. Eliminate on both sides of the identity.
//! A zero R yields the monic relation by dividing h by its last entry.
//! Over Q the whole row lives over Z, including this last entry. Only the
//! final emitted relation needs rational division.

#![allow(
    clippy::arithmetic_side_effects,
    reason = "integer content and denominators are nonzero, BigInt is unbounded, and residue products plus one residue fit u128"
)]

use std::cmp::Ordering;
use std::collections::BinaryHeap;
use std::collections::HashMap;

use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::One;
use num_traits::Zero;

use super::BarrettMod;
use super::Domain;
use super::GPoly;
use super::Order;
use super::Staircase;
use super::Term;
use super::coeff_to_u64;
use super::reduce_batch_in;
use super::u64_to_rat;

/// Nonzero coordinates in the source or target staircase.
type Sparse<C> = Vec<(usize, C)>;

struct Image<C> {
    entries: Sparse<C>,
    denominator: C,
}

impl<C: One> Image<C> {
    fn unit(position: usize) -> Self {
        Self {
            entries: vec![(position, C::one())],
            denominator: C::one(),
        }
    }
}

struct Row<C> {
    residual: Sparse<C>,
    combination: Sparse<C>,
}

fn compress<C: Zero>(values: Vec<C>) -> Sparse<C> {
    values
        .into_iter()
        .enumerate()
        .filter(|(_, c)| !c.is_zero())
        .collect()
}

trait Arithmetic {
    type Coeff: Clone + Zero + One;

    fn column(
        &self,
        entries: Sparse<&BigRational>,
        negate: bool,
    ) -> Option<Image<Self::Coeff>>;

    fn product(
        &self,
        parent: &Image<Self::Coeff>,
        columns: &[&Image<Self::Coeff>],
        dimension: usize,
    ) -> Option<Image<Self::Coeff>>;

    fn cancel(
        &self,
        row: &Row<Self::Coeff>,
        residual: &mut [Self::Coeff],
        combination: &mut [Self::Coeff],
    ) -> Option<()>;

    fn normalize(
        &self,
        pivot: usize,
        residual: &mut [Self::Coeff],
        combination: &mut [Self::Coeff],
    ) -> Option<()>;

    fn coefficient(
        &self,
        numerator: &Self::Coeff,
        denominator: &Self::Coeff,
    ) -> Option<BigRational>;
}

impl Arithmetic for BarrettMod {
    type Coeff = u64;

    fn column(
        &self,
        entries: Sparse<&BigRational>,
        negate: bool,
    ) -> Option<Image<u64>> {
        let entries = entries
            .into_iter()
            .map(|(i, c)| {
                let value = coeff_to_u64(c, self.modulus())?;
                Some((
                    i,
                    if negate {
                        self.neg(value)
                    } else {
                        value
                    },
                ))
            })
            .collect::<Option<_>>()?;
        Some(Image {
            entries,
            denominator: 1,
        })
    }

    fn product(
        &self,
        parent: &Image<u64>,
        columns: &[&Image<u64>],
        dimension: usize,
    ) -> Option<Image<u64>> {
        let mut sums = vec![0_u128; dimension];
        for ((_, scale), column) in parent.entries.iter().zip(columns) {
            for &(i, value) in &column.entries {
                let slot = sums.get_mut(i)?;
                let product = u128::from(*scale) * u128::from(value);
                // Even for p near 2^64, (p-1)^2 + (p-1) fits in u128.
                *slot = slot
                    .checked_add(product)
                    .unwrap_or_else(|| u128::from(self.reduce_u128(*slot)) + product);
            }
        }
        let entries = sums
            .into_iter()
            .enumerate()
            .filter_map(|(i, sum)| {
                let residue = self.reduce_u128(sum);
                (residue != 0).then_some((i, residue))
            })
            .collect();
        Some(Image {
            entries,
            denominator: 1,
        })
    }

    fn cancel(
        &self,
        row: &Row<u64>,
        residual: &mut [u64],
        combination: &mut [u64],
    ) -> Option<()> {
        let &(pivot, _) = row.residual.first()?;
        let c = *residual.get(pivot)?;
        if c != 0 {
            let scale = u128::from(self.neg(c));
            for (dst, src) in [(residual, &row.residual), (combination, &row.combination)] {
                for &(i, value) in src {
                    let slot = dst.get_mut(i)?;
                    *slot = self.reduce_u128(u128::from(*slot) + scale * u128::from(value));
                }
            }
        }
        Some(())
    }

    fn normalize(
        &self,
        pivot: usize,
        residual: &mut [u64],
        combination: &mut [u64],
    ) -> Option<()> {
        let inverse = self.inv(*residual.get(pivot)?)?;
        if inverse != 1 {
            for value in residual.iter_mut().chain(combination) {
                if *value != 0 {
                    *value = self.mul(*value, inverse);
                }
            }
        }
        Some(())
    }

    fn coefficient(
        &self,
        numerator: &u64,
        denominator: &u64,
    ) -> Option<BigRational> {
        self.div(*numerator, *denominator).map(u64_to_rat)
    }
}

/// Clear the common content of both sides of an integer identity.
/// The first value is a nonzero denominator or the newest coefficient.
fn primitive(
    head: &mut BigInt,
    residual: &mut [BigInt],
    combination: &mut [BigInt],
) {
    if head.is_one() {
        return;
    }
    let mut gcd = head.clone();
    for x in residual.iter().chain(combination.iter()) {
        gcd = gcd.gcd(x);
        if gcd.is_one() {
            return;
        }
    }
    *head /= &gcd;
    for x in residual.iter_mut().chain(combination) {
        *x /= &gcd;
    }
}

impl Arithmetic for Domain {
    type Coeff = BigInt;

    fn column(
        &self,
        entries: Sparse<&BigRational>,
        negate: bool,
    ) -> Option<Image<BigInt>> {
        // Prime-field coefficients are already canonical integers.
        let denominator = entries
            .iter()
            .fold(BigInt::one(), |d, (_, c)| d.lcm(c.denom()));
        let mut values = Vec::with_capacity(entries.len());
        for (i, c) in entries {
            let value = match self {
                | Self::Rational => c.numer() * (&denominator / c.denom()),
                | Self::Prime(_) if c.denom().is_one() => c.numer().clone(),
                | Self::Prime(_) => return None,
            };
            let signed = if negate { -value } else { value };
            values.push((i, signed));
        }
        Some(Image {
            entries: values,
            denominator,
        })
    }

    fn product(
        &self,
        parent: &Image<BigInt>,
        columns: &[&Image<BigInt>],
        dimension: usize,
    ) -> Option<Image<BigInt>> {
        let mut sums = vec![BigInt::zero(); dimension];
        let common = columns.iter().fold(BigInt::one(), |d, col| {
            if col.denominator.is_one() {
                d
            } else {
                d.lcm(&col.denominator)
            }
        });
        for ((_, c), col) in parent.entries.iter().zip(columns) {
            let scaled;
            let scale = if col.denominator == common {
                c
            } else {
                scaled = c * (&common / &col.denominator);
                &scaled
            };
            for (i, value) in &col.entries {
                let slot = sums.get_mut(*i)?;
                *slot += scale * value;
            }
        }
        let mut denominator = &parent.denominator * common;
        if let Some(p) = self.modulus() {
            for value in &mut sums {
                *value = value.mod_floor(p);
            }
        } else {
            primitive(&mut denominator, &mut sums, &mut []);
        }
        Some(Image {
            entries: compress(sums),
            denominator,
        })
    }

    fn cancel(
        &self,
        row: &Row<BigInt>,
        residual: &mut [BigInt],
        combination: &mut [BigInt],
    ) -> Option<()> {
        let (pivot, leading) = row.residual.first()?;
        let c = residual.get(*pivot)?;
        if c.is_zero() {
            return Some(());
        }
        // Over Q cancel with coprime multipliers. GF(p) rows have pivot 1.
        let (left, right) = if leading.is_one() {
            (BigInt::one(), c.clone())
        } else {
            let gcd = leading.gcd(c);
            (leading / &gcd, c / &gcd)
        };
        if !left.is_one() {
            for x in residual.iter_mut().chain(combination.iter_mut()) {
                if !x.is_zero() {
                    *x *= &left;
                }
            }
        }
        for (dst, src) in [
            (&mut *residual, &row.residual),
            (&mut *combination, &row.combination),
        ] {
            for (i, value) in src {
                let slot = dst.get_mut(*i)?;
                *slot -= &right * value;
                if let Some(p) = self.modulus() {
                    *slot = slot.mod_floor(p);
                }
            }
        }
        if self.is_rational() {
            let (last, others) = combination.split_last_mut()?;
            primitive(last, residual, others);
        }
        Some(())
    }

    fn normalize(
        &self,
        pivot: usize,
        residual: &mut [BigInt],
        combination: &mut [BigInt],
    ) -> Option<()> {
        if let Some(p) = self.modulus() {
            let inverse = residual.get(pivot)?.modinv(p)?;
            for x in residual.iter_mut().chain(combination) {
                if !x.is_zero() {
                    *x = (&*x * &inverse).mod_floor(p);
                }
            }
        }
        Some(())
    }

    fn coefficient(
        &self,
        numerator: &BigInt,
        denominator: &BigInt,
    ) -> Option<BigRational> {
        match self {
            | Self::Rational => Some(BigRational::new(numerator.clone(), denominator.clone())),
            | Self::Prime(p) => {
                Some(BigRational::from_integer(
                    (numerator * denominator.modinv(p)?).mod_floor(p),
                ))
            },
        }
    }
}

/// Only materialize columns of the source multiplication operators that
/// are needed by a nonzero coordinate of the chosen target parent.
struct Quotient<'a, A: Arithmetic> {
    arithmetic: &'a A,
    domain: &'a Domain,
    basis: &'a [GPoly],
    from: Order,
    source: &'a Staircase,
    corners: HashMap<&'a [u32], &'a [Term]>,
    border: HashMap<Vec<u32>, usize>,
    slots: Vec<Vec<Option<usize>>>,
    columns: Vec<Image<A::Coeff>>,
}

impl<'a, A: Arithmetic> Quotient<'a, A> {
    fn new(
        arithmetic: &'a A,
        domain: &'a Domain,
        basis: &'a [GPoly],
        from: Order,
        source: &'a Staircase,
    ) -> Self {
        // A monic reduced generator m + r gives NF(m) = -r directly.
        // Leave non-reduced inputs to the full normal-form routine.
        let corners = basis
            .iter()
            .filter_map(|g| {
                let ((lead, c), tail) = g.terms().split_first()?;
                (c.is_one() && tail.iter().all(|(m, _)| source.1.contains_key(m)))
                    .then_some((lead.as_slice(), tail))
            })
            .collect();
        let n = source.0.first().map_or(0, Vec::len);
        let dimension = source.0.len();
        Self {
            arithmetic,
            domain,
            basis,
            from,
            source,
            corners,
            border: HashMap::new(),
            slots: vec![vec![None; dimension]; n],
            columns: (0..dimension).map(Image::unit).collect(),
        }
    }

    fn coordinates(
        &self,
        terms: &[Term],
        negate: bool,
    ) -> Option<Image<A::Coeff>> {
        let entries = terms
            .iter()
            .map(|(m, c)| Some((*self.source.1.get(m)?, c)))
            .collect::<Option<_>>()?;
        self.arithmetic.column(entries, negate)
    }

    #[allow(
        clippy::single_call_fn,
        reason = "keep lazy multiplication and cache ownership separate from the target walk"
    )]
    fn apply(
        &mut self,
        variable: usize,
        parent: &Image<A::Coeff>,
    ) -> Option<Image<A::Coeff>> {
        let mut missing = Vec::new();
        let mut positions = Vec::new();
        for &(j, _) in &parent.entries {
            if self.slots.get(variable)?.get(j)?.is_some() {
                continue;
            }
            let mut m = self.source.0.get(j)?.clone();
            let e = m.get_mut(variable)?;
            *e = e.checked_add(1)?;
            let id = if let Some(&known) = self.source.1.get(&m).or_else(|| self.border.get(&m)) {
                known
            } else if let Some(tail) = self.corners.get(m.as_slice()) {
                let col = self.coordinates(tail, true)?;
                let id = self.columns.len();
                self.columns.push(col);
                self.border.insert(m, id);
                id
            } else {
                // For fixed i, b -> x_i b is injective within this batch.
                missing.push(GPoly {
                    terms: vec![(m, self.domain.one())],
                });
                positions.push(j);
                continue;
            };
            *self.slots.get_mut(variable)?.get_mut(j)? = Some(id);
        }
        if !missing.is_empty() {
            let reduced = reduce_batch_in(self.domain, &missing, self.basis, self.from);
            for ((g, j), normal) in missing.into_iter().zip(positions).zip(reduced) {
                let (m, _) = g.terms.into_iter().next()?;
                let id = self.columns.len();
                self.columns.push(self.coordinates(normal.terms(), false)?);
                self.border.insert(m, id);
                *self.slots.get_mut(variable)?.get_mut(j)? = Some(id);
            }
        }
        let slots = self.slots.get(variable)?;
        let columns = parent
            .entries
            .iter()
            .map(|(j, _)| self.columns.get((*slots.get(*j)?)?))
            .collect::<Option<Vec<_>>>()?;
        self.arithmetic
            .product(parent, &columns, self.source.0.len())
    }
}

/// Candidate order in a min-heap. Every heap belongs to a single order.
/// Compare orders first to keep the total-order law valid across heaps.
#[derive(PartialEq, Eq)]
struct Pending {
    to: Order,
    monomial: Vec<u32>,
    variable: usize,
    parent: usize,
}

impl PartialOrd for Pending {
    fn partial_cmp(
        &self,
        other: &Self,
    ) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Pending {
    fn cmp(
        &self,
        other: &Self,
    ) -> Ordering {
        let key = |order| {
            match order {
                | Order::Lex => (0, 0),
                | Order::GradedLex => (1, 0),
                | Order::GradedRevLex => (2, 0),
                | Order::Block(n) => (3, n),
            }
        };
        key(self.to)
            .cmp(&key(other.to))
            .then_with(|| self.monomial.len().cmp(&other.monomial.len()))
            .then_with(|| self.to.cmp(&other.monomial, &self.monomial))
            .then_with(|| self.variable.cmp(&other.variable))
            .then_with(|| self.parent.cmp(&other.parent))
    }
}

struct Target<C> {
    to: Order,
    accepted: HashMap<Vec<u32>, usize>,
    monomials: Vec<Vec<u32>>,
    images: Vec<Image<C>>,
    queue: BinaryHeap<Pending>,
}

impl<C> Target<C> {
    #[allow(
        clippy::single_call_fn,
        reason = "the immediate-divisor invariant belongs to the target staircase"
    )]
    fn accept(
        &mut self,
        m: Vec<u32>,
        image: Image<C>,
    ) -> Option<()> {
        let current = self.images.len();
        self.images.push(image);
        let last = m.iter().rposition(|&e| e != 0).unwrap_or(0);
        'child: for i in last..m.len() {
            let mut child = m.clone();
            let e = child.get_mut(i)?;
            *e = e.checked_add(1)?;
            let mut best = current;
            let mut variable = i;
            for (j, &power) in m.iter().take(i).enumerate() {
                if power == 0 {
                    continue;
                }
                *child.get_mut(j)? = power.checked_sub(1)?;
                let Some(&earlier) = self.accepted.get(&child) else {
                    continue 'child;
                };
                *child.get_mut(j)? = power;
                if self.images.get(earlier)?.entries.len() < self.images.get(best)?.entries.len() {
                    best = earlier;
                    variable = j;
                }
            }
            self.queue.push(Pending {
                to: self.to,
                monomial: child,
                variable,
                parent: best,
            });
        }
        self.accepted.insert(m.clone(), current);
        self.monomials.push(m);
        Some(())
    }
}

fn run<A: Arithmetic>(
    arithmetic: &A,
    domain: &Domain,
    basis: &[GPoly],
    source: &Staircase,
    from: Order,
    to: Order,
) -> Option<Vec<GPoly>> {
    let n = source.0.first()?.len();
    let dimension = source.0.len();
    let mut quotient = Quotient::new(arithmetic, domain, basis, from, source);
    let mut target = Target {
        to,
        accepted: HashMap::with_capacity(dimension),
        monomials: Vec::with_capacity(dimension),
        images: Vec::with_capacity(dimension),
        queue: BinaryHeap::new(),
    };
    let mut rows = Vec::with_capacity(dimension);
    let mut result = Vec::new();
    let mut candidate = Some(Pending {
        to,
        monomial: vec![0; n],
        variable: 0,
        parent: 0,
    });
    while let Some(Pending {
        monomial,
        variable,
        parent,
        ..
    }) = candidate
    {
        let image = if let Some(&position) = source.1.get(&monomial) {
            Image::unit(position)
        } else {
            quotient.apply(variable, target.images.get(parent)?)?
        };
        let mut residual = vec![A::Coeff::zero(); dimension];
        for (i, c) in &image.entries {
            residual.get_mut(*i)?.clone_from(c);
        }
        let mut combination = vec![A::Coeff::zero(); rows.len()];
        combination.push(image.denominator.clone());
        for row in &rows {
            arithmetic.cancel(row, &mut residual, &mut combination)?;
        }
        if let Some(pivot) = residual.iter().position(|c| !c.is_zero()) {
            arithmetic.normalize(pivot, &mut residual, &mut combination)?;
            rows.push(Row {
                residual: compress(residual),
                combination: compress(combination),
            });
            target.accept(monomial, image)?;
        } else {
            let leading = combination.pop()?;
            if leading.is_zero() {
                return None;
            }
            // All tails are accepted target monomials, hence smaller
            // than this lead. Reverse their insertion order for GPoly.
            let mut terms = vec![(monomial, domain.one())];
            for (m, c) in target.monomials.iter().zip(combination).rev() {
                if !c.is_zero() {
                    terms.push((m.clone(), arithmetic.coefficient(&c, &leading)?));
                }
            }
            result.push(GPoly { terms });
        }
        candidate = target.queue.pop();
    }
    (rows.len() == dimension).then_some(result)
}

#[allow(
    clippy::single_call_fn,
    reason = "dispatch the common walk to the chosen exact coefficient representation"
)]
pub(super) fn convert(
    domain: &Domain,
    word: Option<BarrettMod>,
    basis: &[GPoly],
    source: &Staircase,
    from: Order,
    to: Order,
) -> Option<Vec<GPoly>> {
    match word {
        | Some(field) => run(&field, domain, basis, source, from, to),
        | None => run(domain, domain, basis, source, from, to),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rules::poly::groebner::staircase;

    #[test]
    fn fglm_cross_variable_column_is_interned_even_when_zero() {
        let check = || -> Option<()> {
            // Q[x,y]/(x^2, xy, y^2) has staircase 1, x, y. Both actions
            // x[y] and y[x] touch the same zero column, and nothing else.
            let field = Domain::Rational;
            let from = Order::GradedRevLex;
            let basis = [vec![2, 0], vec![1, 1], vec![0, 2]]
                .map(|m| GPoly::new(vec![(m, field.one())], from));
            let leads = basis
                .iter()
                .filter_map(|g| g.leading().map(|(m, _)| m))
                .collect::<Vec<_>>();
            let source = staircase(&leads, 2)?;
            let mut quotient = Quotient::new(&field, &field, &basis, from, &source);
            let x = *source.1.get([1, 0].as_slice())?;
            let y = *source.1.get([0, 1].as_slice())?;
            assert_eq!(
                quotient.apply(0, &Image::unit(y))?.entries,
                [] as [(usize, num_bigint::BigInt); 0]
            );
            assert_eq!(
                quotient.apply(1, &Image::unit(x))?.entries,
                [] as [(usize, num_bigint::BigInt); 0]
            );
            assert_eq!(quotient.columns.len(), 4);
            assert_eq!(quotient.border.len(), 1);
            Some(())
        };
        assert_eq!(check(), Some(()));
    }
}
