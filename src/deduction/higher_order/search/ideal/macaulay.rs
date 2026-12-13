//! Sparse target-connected Macaulay elimination, with reverse provenance.
//!
//! Vertices are monomials. Each row `m f_i` joins the monomials in its
//! support. Rows outside the target's connected components cannot affect
//! membership. A column t is incident to precisely the rows `(t/s) f_i`
//! where s divides t and s occurs in `f_i`. Enumerate these on demand, in
//! increasing maximum row degree. At each finite degree this gives the same
//! span test as constructing the full truncated Macaulay matrix.
//!
//! Pivots store sparse reduction traces, not a dense vector of polynomial
//! cofactors. Only after reaching zero do we back-propagate the weights.

use std::collections::BTreeMap;
use std::collections::BTreeSet;

use num_traits::One;
use num_traits::Zero;

use super::Check;
use super::CheckError;
use super::Monomial;
use super::Polynomial;
use super::Rational;
use super::Work;
use super::charge;
use super::coefficient;

#[derive(Default)]
struct Row {
    polynomial: Polynomial,
    // original row - sum of these multiples of earlier pivot rows
    removed: Vec<(usize, Rational)>,
}

struct Pivot {
    source: usize,
    shift: Monomial,
    row: Row,
}

#[derive(Default)]
struct Basis {
    rows: Vec<Pivot>,
    columns: BTreeMap<Monomial, usize>,
}

impl Basis {
    fn reduce(
        &self,
        row: &mut Row,
        work: &mut Work,
    ) -> Check<()> {
        while let Some((head, scalar)) = row.polynomial.0.last_key_value() {
            work.spend(1)?;
            let Some(&index) = self.columns.get(head) else {
                break;
            };
            let pivot = &self.rows[index].row.polynomial;
            let lead = pivot.0.get(head).ok_or(CheckError::Rule)?;
            let factor = scalar / lead;
            coefficient(work, &factor)?;
            row.polynomial
                .add_multiple(&(-&factor), &Monomial::default(), pivot, work)?;
            row.removed.push((index, factor));
        }
        Ok(())
    }

    fn recover(
        &self,
        target: &Row,
        count: usize,
        work: &mut Work,
    ) -> Check<Vec<Polynomial>> {
        let mut weights = vec![Rational::zero(); self.rows.len()];
        for (index, value) in &target.removed {
            weights[*index] += value;
        }
        let mut cofactors = vec![Polynomial::default(); count];
        for (index, pivot) in self.rows.iter().enumerate().rev() {
            let weight = std::mem::take(&mut weights[index]);
            if weight.is_zero() {
                continue;
            }
            for (prior, factor) in &pivot.row.removed {
                weights[*prior] -= &weight * factor;
                coefficient(work, &weights[*prior])?;
            }
            cofactors[pivot.source].accumulate(pivot.shift.clone(), weight, work)?;
        }
        Ok(cofactors)
    }
}

#[derive(Default)]
struct Frontier {
    seen: BTreeSet<Monomial>,
    generated: BTreeSet<(usize, Monomial)>,
    pending: BTreeSet<(usize, usize, Monomial)>,
}

impl Frontier {
    fn connect(
        &mut self,
        poly: &Polynomial,
        generators: &[Polynomial],
        work: &mut Work,
    ) -> Check<()> {
        for column in poly.0.keys() {
            if !self.seen.insert(column.clone()) {
                continue;
            }
            for (source, generator) in generators.iter().enumerate() {
                let Some((head, _)) = generator.0.last_key_value() else {
                    continue;
                };
                for term in generator.0.keys() {
                    charge(work, column.degree().saturating_add(1))?;
                    if let Some(shift) = column.quotient(term)
                        && self.generated.insert((source, shift.clone()))
                    {
                        let degree = shift
                            .degree()
                            .checked_add(head.degree())
                            .ok_or(CheckError::Budget)?;
                        self.pending.insert((degree, source, shift));
                    }
                }
            }
        }
        Ok(())
    }
}

pub(super) struct Space {
    frontier: Frontier,
    basis: Basis,
    residual: Row,
}

impl Space {
    pub(super) fn new(
        target: Polynomial,
        generators: &[Polynomial],
        work: &mut Work,
    ) -> Check<Self> {
        let mut frontier = Frontier::default();
        frontier.connect(&target, generators, work)?;
        Ok(Self {
            frontier,
            basis: Basis::default(),
            residual: Row {
                polynomial: target,
                removed: Vec::new(),
            },
        })
    }

    pub(super) fn next_degree(&self) -> Option<usize> {
        self.frontier.pending.first().map(|(degree, _, _)| *degree)
    }

    /// Include the full reachable component at this degree. A newly
    /// discovered lower-degree row is processed before raising the bound.
    pub(super) fn advance(
        &mut self,
        degree: usize,
        generators: &[Polynomial],
        work: &mut Work,
    ) -> Check<Option<Vec<Polynomial>>> {
        while self.next_degree().is_some_and(|next| next <= degree) {
            work.spend(1)?;
            let (_, source, shift) = self.frontier.pending.pop_first().ok_or(CheckError::Rule)?;
            let mut row = Row::default();
            row.polynomial
                .add_multiple(&Rational::one(), &shift, &generators[source], work)?;
            // Connect before eliminating, including for a dependent row.
            self.frontier.connect(&row.polynomial, generators, work)?;
            self.basis.reduce(&mut row, work)?;
            let Some((head, _)) = row.polynomial.0.last_key_value() else {
                continue;
            };
            self.basis
                .columns
                .insert(head.clone(), self.basis.rows.len());
            self.basis.rows.push(Pivot { source, shift, row });
            self.basis.reduce(&mut self.residual, work)?;
            if self.residual.polynomial.0.is_empty() {
                return self
                    .basis
                    .recover(&self.residual, generators.len(), work)
                    .map(Some);
            }
        }
        Ok(None)
    }
}
