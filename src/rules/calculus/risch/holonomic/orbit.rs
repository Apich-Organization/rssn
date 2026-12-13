//! Sparse Leibniz closure and deterministic block solves.

use std::collections::BTreeMap;
use std::collections::BTreeSet;

use super::Frac;
use super::Module;
use super::Q;
use super::Sparse;
use super::Word;
use super::add;
use super::linear_rde;
use crate::kernels::par;
use crate::rules::poly::repr::Limits;

type Block = BTreeMap<Word, Sparse>;

impl Module {
    /// Distribute differentiation over a product. Equal successors (in
    /// particular the diagonal terms) must be summed before transposition.
    fn differentiate_word(
        &self,
        word: &Word,
    ) -> Option<Sparse> {
        let mut out = Sparse::new();
        for (&node, &power) in word {
            for (next, rate) in self.action.get(&node)? {
                if rate.is_zero() {
                    continue;
                }
                let mut target = word.clone();
                if power == 1 {
                    target.remove(&node);
                } else {
                    target.insert(node, power.checked_sub(1)?);
                }
                if let Some(atom) = next {
                    let exponent = target.entry(*atom).or_default();
                    *exponent = exponent.checked_add(1)?;
                }
                add(
                    &mut out,
                    target,
                    &rate.scale_poly(&[Q::from_integer(power.into())])?,
                )?;
            }
        }
        out.retain(|_, value| !value.is_zero());
        Some(out)
    }

    pub(super) fn verify(
        &self,
        primitive: &Sparse,
        input: &Sparse,
    ) -> Option<()> {
        let mut derivative = Sparse::new();
        for (word, value) in primitive {
            crate::cancellation::checkpoint().ok()?;
            add(&mut derivative, word.clone(), &value.derivative()?)?;
            for (target, rate) in self.differentiate_word(word)? {
                add(&mut derivative, target, &value.mul(&rate)?)?;
            }
        }
        derivative.retain(|_, value| !value.is_zero());
        (derivative == *input).then_some(())
    }

    /// Form all reachable columns before scheduling jobs. For instance
    /// Si and Ci have different derivatives but both reach the same
    /// sine/cosine pair. Splitting at their input names would lose
    /// cancellation of a common non-integrable remainder.
    fn blocks(
        &self,
        seeds: BTreeSet<Word>,
    ) -> Option<Vec<Block>> {
        let mut columns = Block::new();
        let mut incoming = BTreeMap::<Word, BTreeSet<Word>>::new();
        for seed in seeds {
            let mut pending = BTreeSet::from([seed]);
            let initial = columns.len();
            while let Some(word) = pending.pop_first() {
                if columns.contains_key(&word) {
                    continue;
                }
                crate::cancellation::checkpoint().ok()?;
                if columns.len().saturating_sub(initial) >= linear_rde::MAX_ORBIT_DIMENSION
                    || columns.len() >= Limits::default().terms
                {
                    return None;
                }
                let derivative = self.differentiate_word(&word)?;
                for target in derivative.keys().filter(|target| **target != word) {
                    incoming
                        .entry(target.clone())
                        .or_default()
                        .insert(word.clone());
                    pending.insert(target.clone());
                }
                columns.insert(word, derivative);
            }
        }
        let mut jobs = Vec::new();
        while let Some((seed, _)) = columns.first_key_value() {
            let mut pending = BTreeSet::from([seed.clone()]);
            let mut block = Block::new();
            while let Some(word) = pending.pop_first() {
                let Some(column) = columns.remove(&word) else {
                    continue;
                };
                if block.len() >= linear_rde::MAX_ORBIT_DIMENSION {
                    return None;
                }
                if let Some(predecessors) = incoming.remove(&word) {
                    pending.extend(predecessors);
                }
                pending.extend(column.keys().cloned());
                block.insert(word, column);
            }
            jobs.push(block);
        }
        Some(jobs)
    }

    fn solve_block(
        &self,
        columns: &Block,
        input: &Sparse,
    ) -> Option<Sparse> {
        crate::cancellation::checkpoint().ok()?;
        let n = columns.len();
        let indices: BTreeMap<_, _> = columns.keys().zip(0..).collect();
        let mut edges = Vec::with_capacity(n);
        for rates in columns.values() {
            let mut successors = Vec::with_capacity(rates.len());
            for (target, rate) in rates {
                successors.push((*indices.get(target)?, rate));
            }
            edges.push(successors);
        }
        // Reject an oversized irreducible block while still sparse. This
        // avoids allocating a quadratic table of BigRational denominators
        // in each worker just to discover that the rank budget was exceeded.
        if n > linear_rde::MAX_DIMENSION {
            let labels = crate::kernels::graph::strongly_connected_by(&edges, |edge| edge.0)?;
            let mut sizes = vec![0usize; n];
            for label in labels {
                let size = sizes.get_mut(label)?;
                *size = size.checked_add(1)?;
                if *size > linear_rde::MAX_DIMENSION {
                    return None;
                }
            }
        }
        let mut matrix = vec![vec![Frac::zero(); n]; n];
        let mut rhs = Vec::with_capacity(n);
        let mut requested = Sparse::new();
        for (column, (word, rates)) in columns.keys().zip(edges).enumerate() {
            if let Some(value) = input.get(word) {
                requested.insert(word.clone(), value.clone());
                rhs.push(value.clone());
            } else {
                rhs.push(Frac::zero());
            }
            for (row, rate) in rates {
                *matrix.get_mut(row)?.get_mut(column)? = rate.neg();
            }
        }
        let solution = linear_rde::solve_primitive(&matrix, &rhs).ok()??;
        let mut primitive = Sparse::new();
        for (word, value) in columns.keys().zip(solution) {
            add(&mut primitive, word.clone(), &value)?;
        }
        self.verify(&primitive, &requested)?;
        Some(primitive)
    }

    fn solve_orbit(
        &self,
        input: &Sparse,
        seeds: BTreeSet<Word>,
    ) -> Option<Sparse> {
        let blocks = self.blocks(seeds)?;
        // No worker sees a mutable Graph. Errors and successful primitives
        // commit in the order of the least word of each connected component.
        let results = par::try_map_indexed(blocks.len(), 2, |i| {
            let block = blocks.get(i).ok_or(())?;
            self.solve_block(block, input).ok_or(())
        })
        .ok()?;
        crate::cancellation::checkpoint().ok()?;
        Some(results.into_iter().flatten().collect())
    }

    pub(super) fn solve(
        &self,
        input: &Sparse,
    ) -> Option<Sparse> {
        let seeds = || input.keys().cloned().collect::<BTreeSet<_>>();
        self.solve_orbit(input, seeds()).or_else(|| {
            crate::cancellation::checkpoint().ok()?;
            if self.higher.is_empty() {
                return None;
            }
            // One prolongation of the basis allows primitives containing
            // Li_(n+1), even though differentiation only reaches lower orders.
            let mut augmented = seeds();
            for word in input.keys() {
                for (node, power) in word {
                    let Some(&next) = self.higher.get(node) else {
                        continue;
                    };
                    let mut promoted = word.clone();
                    if *power == 1 {
                        promoted.remove(node);
                    } else {
                        promoted.insert(*node, power.checked_sub(1)?);
                    }
                    let n = promoted.entry(next).or_default();
                    *n = n.checked_add(1)?;
                    augmented.insert(promoted);
                }
            }
            (augmented.len() > input.len()).then(|| self.solve_orbit(input, augmented))?
        })
    }
}
