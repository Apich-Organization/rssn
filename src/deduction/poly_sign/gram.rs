//! Exact sparse Gram lifting over Q. Search is incomplete for higher degrees.
//! Keep the constant coordinate last: the last Schur complement gives a
//! certified global lower bound, including for singular quadratic forms.

use crate::kernels::par;
use std::collections::BTreeMap;
use std::collections::BTreeSet;

use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

use super::MPoly;
use super::PolySignWitness;
use super::Rational;
use crate::rules::solve::qe_poly::Mono;

fn half(mono: &Mono) -> Option<Mono> {
    mono.iter()
        .map(|&(i, e)| e.is_multiple_of(2).then_some((i, e / 2)))
        .collect()
}

// Sparse exact quotient, preserving canonical variable order.
fn quotient(
    mono: &Mono,
    divisor: &Mono,
) -> Option<Mono> {
    let mut out = mono.clone();
    for &(i, e) in divisor {
        let p = out.binary_search_by_key(&i, |&(v, _)| v).ok()?;
        let (_, exponent) = out.get_mut(p)?;
        *exponent = exponent.checked_sub(e)?;
    }
    out.retain(|&(_, e)| e != 0);
    Some(out)
}

type Row = BTreeMap<Mono, Rational>;
type Matrix = BTreeMap<Mono, Row>;

// For a mixed coefficient c, all representations m = u*v are possible
// Gram entries. Minimise Σ G_uv²/(G_uu G_vv) subject to Σ 2G_uv = c.
// The resulting split is rational and invariant under diagonal rescaling.
fn lift(poly: &MPoly) -> Option<Matrix> {
    let mut diagonals = Row::new();
    let mut mixed = Vec::new();
    for (mono, coeff) in poly.terms() {
        if coeff.is_positive()
            && let Some(base) = half(mono)
        {
            diagonals.insert(base, coeff.clone());
        } else {
            mixed.push((mono, coeff));
        }
    }
    // Bound the lift before scanning all diagonal/cross-term pairs.
    // The limit counts possible incidence probes, independently of
    // coefficient magnitude. The diagonal path bypasses this search.
    if diagonals.len().checked_mul(mixed.len())? > 2_000_000 {
        return None;
    }
    let mut gram = Matrix::new();
    for (base, coeff) in &diagonals {
        gram.entry(base.clone())
            .or_default()
            .insert(base.clone(), coeff.clone());
    }
    for (mono, coeff) in mixed {
        if crate::cancellation::is_cancelled() {
            return None;
        }
        let mut pairs = Vec::new();
        let mut total = Rational::zero();
        for (u, a) in &diagonals {
            if let Some(v) = quotient(mono, u)
                && u < &v
                && let Some(b) = diagonals.get(&v)
            {
                let weight = a * b;
                total += &weight;
                pairs.push((u, v, weight));
            }
        }
        if total.is_zero() {
            return None;
        }
        let scale = coeff / (&total + &total);
        for (u, v, weight) in pairs {
            let value = weight * &scale;
            gram.get_mut(u)?.insert(v.clone(), value.clone());
            gram.get_mut(&v)?.insert(u.clone(), value);
        }
    }
    Some(gram)
}

// A maximal independent set in the active sparsity graph gives a
// diagonal pivot block D. On putting its columns first, all remaining
// rows of C - B D^-1 B^T can be updated independently. Freeze the block
// rather than dispatching overlapping rank-one writes.
struct Pivot {
    diagonal: Rational,
    row: Row,
}

fn select(gram: &Matrix) -> Vec<Mono> {
    let mut keys: Vec<_> = gram.iter().filter(|(m, _)| !m.is_empty()).collect();
    keys.sort_unstable_by_key(|(m, row)| (row.len(), *m));
    let mut blocked = BTreeSet::<&Mono>::new();
    let mut pivots = Vec::new();
    for (m, row) in keys {
        if !blocked.contains(m) {
            pivots.push(m.clone());
            blocked.extend(row.keys());
        }
    }
    pivots
}

impl Pivot {
    fn square(
        &self,
        name: &Mono,
    ) -> (Rational, MPoly) {
        let mut form = MPoly::monomial(name.clone(), Rational::one());
        for (v, c) in &self.row {
            form = form.add(&MPoly::monomial(v.clone(), c / &self.diagonal));
        }
        (self.diagonal.clone(), form)
    }

    fn subtract(
        &self,
        row: &mut Row,
        coefficient: &Rational,
    ) {
        let factor = coefficient / &self.diagonal;
        for (w, b) in &self.row {
            let value = row.entry(w.clone()).or_default();
            *value -= &factor * b;
            if value.is_zero() {
                row.remove(w);
            }
        }
    }
}

pub(super) fn decompose(poly: &MPoly) -> Option<PolySignWitness> {
    let mut gram = lift(poly)?;
    let mut terms = Vec::new();
    loop {
        if crate::cancellation::is_cancelled() {
            return None;
        }
        let pivots = select(&gram);
        if pivots.is_empty() {
            break;
        }
        let mut block = BTreeMap::new();
        for name in pivots {
            let mut row = gram.remove(&name)?;
            let diagonal = row.remove(&name).unwrap_or_default();
            if diagonal.is_negative() || (diagonal.is_zero() && !row.is_empty()) {
                return None;
            }
            if !diagonal.is_zero() {
                block.insert(name, Pivot { diagonal, row });
            }
        }
        let ordered = block.iter().collect::<Vec<_>>();
        terms.extend(par::map_slice(&ordered, 16, |&(m, p)| p.square(m)));
        let mut rows = gram.values_mut().collect::<Vec<_>>();
        par::for_chunks_mut(&mut rows, 1, 16, |_, chunk| {
            for row in chunk {
                let neighbours = row
                    .keys()
                    .filter(|k| block.contains_key(*k))
                    .cloned()
                    .collect::<Vec<_>>();
                for key in neighbours {
                    if let (Some(pivot), Some(value)) = (block.get(&key), row.remove(&key)) {
                        pivot.subtract(row, &value);
                    }
                }
            }
        });
    }
    let constant = gram
        .get(&Mono::new())
        .and_then(|row| row.get(&Mono::new()))
        .cloned()
        .unwrap_or_default();
    (!constant.is_negative()).then_some(PolySignWitness::Sos { constant, terms })
}
