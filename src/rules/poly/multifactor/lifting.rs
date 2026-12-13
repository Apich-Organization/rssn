//! Rational factorisation in an affine chart with full X-degree.
//!
//! The square-free section F(X,0) labels all possible factors: because
//! `deg_X F = deg F`, every factor (including one originally independent
//! of X) retains its total degree on this line. Distinct section factors
//! need not correspond to distinct global factors. We project the
//! incidence search onto *free* coordinates of modular log-derivative
//! constraints, then recover both sides of each split over Q.
//!
//! A section, resource or arithmetic failure is always inconclusive.
//! Exhaustion of the binary search space is a proof only because each
//! rejected split violates a necessary constraint or an exact coefficient
//! identity, never because a trial division ran out of resources.

#![allow(
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    reason = "section degrees and indices are bounded by the checked quadratic workspace, field operations use exact rationals or word primes"
)]

mod exact;
mod incidence;

use std::collections::BTreeMap;

use num_rational::BigRational;
use num_traits::One;

use super::CAP;
use super::MAX_SUBSETS;
use super::Mono;
use super::Number;
use super::Poly;
use super::QPoly;
use super::next_combination;
use super::poly_from_terms;
use super::poly_primitive_z;
use super::univariate;
use crate::cancellation::checkpoint;

struct Chart {
    main: u32,
    // y_i -> y_i + slope_i X + shift_i. X is unchanged.
    offsets: BTreeMap<u32, (i64, i64)>,
}

#[derive(Clone, Copy)]
enum Change {
    Section,
    Forward,
    Inverse,
}

impl Chart {
    fn new(
        input: &Poly,
        vars: &[u32],
        trial: usize,
    ) -> Option<Self> {
        // Prefer a sparse direction hitting one leading homogeneous term.
        // On later trials move off its coordinate subspace as well.
        let degree = input.total_degree();
        let top = input
            .terms()
            .map(|(mono, _)| mono)
            .filter(|mono| mono.iter().map(|&(_, e)| e).sum::<u32>() == degree)
            .min_by_key(|mono| mono.len())?;
        let main = top.iter().max_by_key(|&&(_, e)| e)?.0;
        let mut state = (trial as u64 + 1).wrapping_mul(0x9e3779b97f4a7c15);
        let mut sample = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state % 7) as i64 - 3
        };
        let offsets = vars
            .iter()
            .copied()
            .filter(|&v| v != main)
            .map(|v| {
                let slope = if trial < 2 {
                    i64::from(top.iter().any(|&(var, _)| var == v))
                } else {
                    sample()
                };
                let shift = if trial == 0 { 0 } else { sample() };
                (v, (slope, shift))
            })
            .collect();
        Some(Self { main, offsets })
    }

    fn substitute(
        &self,
        input: &Poly,
        change: Change,
    ) -> Option<Poly> {
        let mut powers = BTreeMap::<(u32, u32), Poly>::new();
        let mut terms = BTreeMap::<Mono, Number>::new();
        let mut cached = 0usize;
        for (mono, coefficient) in input.terms() {
            checkpoint().ok()?;
            let mut product = Poly::constant(coefficient.clone());
            for &(v, exponent) in mono {
                let key = (v, exponent);
                let power = match powers.entry(key) {
                    | std::collections::btree_map::Entry::Occupied(entry) => entry.into_mut(),
                    | std::collections::btree_map::Entry::Vacant(entry) => {
                        let base = if v == self.main {
                            Poly::generator(v)
                        } else {
                            let &(slope, shift) = self.offsets.get(&v)?;
                            let offset = Poly::generator(self.main)
                                .scale(&Number::from(slope))
                                .add(&Poly::constant(Number::from(shift)));
                            match change {
                                | Change::Section => offset,
                                | Change::Forward => Poly::generator(v).add(&offset),
                                | Change::Inverse => Poly::generator(v).sub(&offset),
                            }
                        };
                        let value = base.pow(exponent, CAP)?;
                        cached += value.len();
                        if cached > CAP {
                            return None;
                        }
                        entry.insert(value)
                    },
                };
                if power.is_zero() {
                    product = Poly::zero();
                    break;
                }
                product = product.mul(power, CAP)?;
            }
            for (monomial, value) in product.terms() {
                let slot = terms
                    .entry(monomial.clone())
                    .or_insert_with(|| Number::from(0));
                *slot = slot.add(value);
                if terms.len() > CAP {
                    return None;
                }
            }
        }
        Some(poly_from_terms(terms))
    }

    fn section(
        &self,
        input: &Poly,
    ) -> Option<(Number, Vec<QPoly>)> {
        let section = self.substitute(input, Change::Section)?;
        if section.degree_in(self.main) != input.total_degree() {
            return None;
        }
        let dense: QPoly = section
            .univariate_in(self.main)?
            .iter()
            .map(Number::to_rational)
            .collect::<Option<_>>()?;
        if univariate::gcd(&dense, &univariate::derivative(&dense)).len() != 1 {
            return None;
        }
        let (_, pieces) = univariate::factor_checked(&dense)?;
        let mut product = vec![BigRational::one()];
        let mut labels = Vec::with_capacity(pieces.len());
        for (piece, power) in pieces {
            if power != 1 || piece.len() < 2 {
                return None;
            }
            let rational: QPoly = piece.into_iter().map(BigRational::from_integer).collect();
            let monic = univariate::monic(&rational);
            product = univariate::mul(&product, &monic);
            labels.push(monic);
        }
        if labels.is_empty() || product != univariate::monic(&dense) {
            return None;
        }
        Some((Number::rat(dense.last()?.clone()).recip()?, labels))
    }
}

/// Only an algebraically impossible partition is rejected. Resource
/// and arithmetic failures propagate through the outer Option.
enum Split<T> {
    Absent,
    Found(T, T),
}

/// A subproblem is labelled by the original section factors it contains.
/// Keeping the labels makes one elimination reusable for every descendant.
struct Node {
    polynomial: Poly,
    labels: Vec<usize>,
}

struct Search<'a> {
    main: u32,
    sections: &'a [QPoly],
    kernel: incidence::Kernel,
    work: &'a mut usize,
}

impl Search<'_> {
    fn trial(
        &mut self,
        node: &Node,
        free: &[usize],
    ) -> Option<Split<Node>> {
        checkpoint().ok()?;
        *self.work = self.work.checked_add(1)?;
        if *self.work > MAX_SUBSETS {
            return None;
        }
        let Some(chosen) = self.kernel.indicator(free) else {
            return Some(Split::Absent);
        };
        let (left, right): (Vec<_>, Vec<_>) = node.labels.iter().copied().partition(|&i| chosen[i]);
        if left.len() != chosen.iter().filter(|&&b| b).count() {
            return Some(Split::Absent); // A descendant cannot use a sibling's label.
        }
        if left.is_empty() || right.is_empty() {
            return None; // A proper subset of free coordinates must give a proper split.
        }
        let seed = |indices: &[usize]| {
            indices.iter().fold(vec![BigRational::one()], |p, &i| {
                univariate::mul(&p, &self.sections[i])
            })
        };
        let Split::Found(a, b) =
            exact::lift(&node.polynomial, self.main, seed(&left), seed(&right))?
        else {
            return Some(Split::Absent);
        };
        Some(Split::Found(
            Node {
                polynomial: a,
                labels: left,
            },
            Node {
                polynomial: b,
                labels: right,
            },
        ))
    }

    fn split(
        &mut self,
        node: &Node,
    ) -> Option<Split<Node>> {
        let free: Vec<_> = node
            .labels
            .iter()
            .copied()
            .filter(|&i| self.kernel.is_free(i))
            .collect();
        let n = free.len();
        if n == 0 {
            return None;
        }
        // In the usual case the solution space is already spanned by
        // disjoint true blocks. Try a balanced split to avoid peeling off
        // one small factor after another from a large product.
        if n >= 4
            && let split @ Split::Found(..) = self.trial(node, &free[..n / 2])?
        {
            return Some(split);
        }
        for size in 1..=n / 2 {
            let mut subset: Vec<_> = (0..size).collect();
            loop {
                // Complements are equivalent, so break the tie at index zero.
                if 2 * size == n && subset[0] != 0 {
                    break;
                }
                if !(n >= 4 && size == n / 2 && subset[size - 1] == size - 1) {
                    let keys: Vec<_> = subset.iter().map(|&i| free[i]).collect();
                    if let split @ Split::Found(..) = self.trial(node, &keys)? {
                        return Some(split);
                    }
                }
                if !next_combination(&mut subset, n) {
                    break;
                }
            }
        }
        Some(Split::Absent)
    }
}

/// Complete decomposition into primitive integer factors, or no decision.
/// This route handles square-free input; a repeated global factor would
/// force a repeated section and cause all full-degree charts to be rejected.
pub(super) fn factor(
    input: &Poly,
    work: &mut usize,
) -> Option<Vec<Poly>> {
    let degree = input.total_degree() as usize;
    if degree == 0 || degree.checked_mul(degree)? > CAP || !input.is_exact() {
        return None;
    }
    let vars = input.support();
    if vars.len() < 2 {
        return None;
    }
    if degree == 1 {
        return Some(vec![poly_primitive_z(input)?.1]);
    }
    let (chart, scale, sections) = (0..8).find_map(|trial| {
        let chart = Chart::new(input, &vars, trial)?;
        let (scale, pieces) = chart.section(input)?;
        Some((chart, scale, pieces))
    })?;
    if sections.len() == 1 {
        return Some(vec![poly_primitive_z(input)?.1]);
    }
    let polynomial = chart.substitute(input, Change::Forward)?.scale(&scale);
    let kernel = incidence::constraints(&polynomial, chart.main, &sections)?;
    let mut search = Search {
        main: chart.main,
        sections: &sections,
        kernel,
        work,
    };
    let mut pending = vec![Node {
        polynomial,
        labels: (0..sections.len()).collect(),
    }];
    let mut output = Vec::new();
    while let Some(node) = pending.pop() {
        checkpoint().ok()?;
        if let Split::Found(a, b) = search.split(&node)? {
            pending.push(b);
            pending.push(a);
        } else {
            let original = chart.substitute(&node.polynomial, Change::Inverse)?;
            output.push(poly_primitive_z(&original)?.1);
        }
    }
    let reconstructed = output
        .iter()
        .try_fold(Poly::constant(Number::from(1)), |product, g| {
            product.mul(g, CAP)
        })?;
    (reconstructed == poly_primitive_z(input)?.1).then_some(output)
}

#[cfg(test)]
mod tests;
