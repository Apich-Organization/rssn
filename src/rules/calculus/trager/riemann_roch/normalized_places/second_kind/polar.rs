//! The complete high-pole matching problem. A Laurent coefficient of
//! `omega` at degree `n-1` requires the coefficient at degree `n` of its
//! primitive to equal `omega[n-1]/n` for each `n < 0`.

#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    reason = "the indices are bounded by checked Laurent and sparse matrix dimensions"
)]

use std::collections::BTreeMap;
use std::collections::BTreeSet;

use num_traits::One;
use num_traits::Zero;

use crate::kernels::sparse_exact::Rationals;
use crate::kernels::sparse_exact::Solution;
use crate::kernels::sparse_exact::SparseMat;
use crate::kernels::sparse_exact::{
    self,
};
use crate::rules::poly::univariate as poly;

use super::super::super::trace_envelope::TraceEnvelope;
use super::super::BasePlace;
use super::super::Fiber;
use super::super::LaurentJet;
use super::super::LocalBudget;
use super::super::jets;
use super::Budget;
use super::Curve;
use super::Element;
use super::Q;
use super::Stop;
use super::checkpoint;
use super::rational;

struct FiberParts {
    fiber: Fiber,
    parts: Vec<LaurentJet>,
}

/// The exact negative Laurent parts of `f dx` on all possible pole fibers.
pub(super) struct PoleTable {
    fibers: Vec<FiberParts>,
    pub(super) higher_poles: bool,
    pub(super) residues: bool,
}

impl PoleTable {
    pub(super) fn collect(
        curve: &Curve,
        input: &Element,
        local: LocalBudget,
    ) -> Result<Self, Stop> {
        checkpoint()?;
        let mut fibers = Vec::new();
        let mut higher_poles = false;
        let mut residues = false;
        for fiber in curve.possible_pole_fibers(input, local)? {
            let mut parts = Vec::new();
            for index in 0..fiber.branches().len() {
                let part = fiber.differential_principal_part(curve, index, input, local)?;
                if let Some((residue, higher)) = part.coefficients().split_last() {
                    residues |= !residue.coordinates().is_empty();
                    higher_poles |= higher.iter().any(|c| !c.coordinates().is_empty());
                }
                parts.push(part);
            }
            fibers.push(FiberParts { fiber, parts });
        }
        Ok(Self {
            fibers,
            higher_poles,
            residues,
        })
    }
}

/// A sparse rational left-nullspace vector with a nonzero RHS product.
/// Replay rebuilds the exact Laurent constraint system and checks both
/// linear identities without rerunning the elimination.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super::super::super) struct Conflict {
    weights: Vec<(usize, Q)>,
}

impl Conflict {
    /// Replays all pole and support data, then verifies `lambda*A=0` and
    /// `lambda*b != 0` in the reconstructed inhomogeneous system.
    pub(in super::super::super::super) fn check(
        &self,
        curve: &Curve,
        input: &Element,
        algebra: Budget,
        local: LocalBudget,
    ) -> Result<bool, Stop> {
        let table = PoleTable::collect(curve, input, local)?;
        if !table.higher_poles {
            return Ok(false);
        }
        let system = Problem::new(curve, table, algebra, local)?;
        system.verifies_conflict(self)
    }
}

pub(super) enum Candidate {
    Particular(Element),
    Impossible(Conflict),
}

pub(super) struct Problem<'a> {
    envelope: TraceEnvelope<'a>,
    matrix: SparseMat<Q>,
    rhs: Vec<Q>,
}

impl<'a> Problem<'a> {
    pub(super) fn new(
        curve: &'a Curve,
        table: PoleTable,
        algebra: Budget,
        local: LocalBudget,
    ) -> Result<Self, Stop> {
        checkpoint()?;
        let mut finite = vec![Q::one()];
        let mut infinity = 0usize;
        let mut present = BTreeSet::new();
        let mut fibers = table.fibers;
        for record in &fibers {
            let base = record.fiber.base();
            present.insert(base.clone());
            let mut clearance = 0usize;
            for (place, part) in record.fiber.branches().iter().zip(&record.parts) {
                if let Some(pole) = primitive_pole(part)? {
                    clearance = clearance.max(pole.div_ceil(place.ramification()));
                }
            }
            match base {
                | BasePlace::Finite(p) if clearance != 0 => {
                    let degree = clearance
                        .checked_mul(p.len() - 1)
                        .and_then(|n| n.checked_add(finite.len() - 1))
                        .ok_or(Stop::Budget)?;
                    if degree >= algebra.columns {
                        return Err(Stop::Budget);
                    }
                    let power =
                        rational::pow(p, u32::try_from(clearance).map_err(|_| Stop::Budget)?);
                    finite = poly::mul(&finite, &power);
                },
                | BasePlace::Infinity => infinity = clearance,
                | BasePlace::Finite(_) => {},
            }
        }
        let envelope = curve.envelope(&finite, infinity, algebra)?;
        let factored = poly::factor_checked(envelope.potential_finite_poles());
        checkpoint()?;
        let (_, extras) = factored.ok_or(Stop::Unsupported)?;
        for (factor, exponent) in extras {
            if exponent != 1 {
                return Err(Stop::Arithmetic);
            }
            let rational: Vec<_> = factor.into_iter().map(Q::from_integer).collect();
            let base = BasePlace::Finite(poly::monic(&rational));
            if present.insert(base.clone()) {
                let fiber = curve.fiber(base, local)?;
                let parts = vec![LaurentJet::proposed(0, 0, vec![]); fiber.branches().len()];
                fibers.push(FiberParts { fiber, parts });
            }
        }
        let mut elements = Vec::with_capacity(envelope.columns());
        for (j, &length) in envelope.lengths().iter().enumerate() {
            for power in 0..length {
                elements.push(envelope.column(j, power)?);
            }
        }
        let mut rows = Vec::new();
        let mut rhs = Vec::new();
        let mut capacity = algebra.entries.min(local.matrix_entries);
        for record in fibers {
            for (branch, part) in record.parts.iter().enumerate() {
                let projected = project(
                    curve,
                    &record.fiber,
                    branch,
                    part,
                    &elements,
                    local,
                    &mut capacity,
                )?;
                for equation in projected.into_values() {
                    rows.push(equation.columns);
                    rhs.push(equation.rhs);
                }
            }
        }
        let matrix = SparseMat {
            rows: rows.len(),
            cols: envelope.columns(),
            data: rows,
        };
        Ok(Self {
            envelope,
            matrix,
            rhs,
        })
    }

    pub(super) fn solve(&self) -> Result<Candidate, Stop> {
        checkpoint()?;
        let solved = sparse_exact::solve(&mut Rationals, &self.matrix, &self.rhs);
        checkpoint()?;
        match solved.ok_or(Stop::Arithmetic)? {
            | Solution::Inconsistent => Ok(Candidate::Impossible(self.conflict()?)),
            | Solution::Family { particular, .. } => {
                if !self.matches(&particular) {
                    return Err(Stop::Arithmetic);
                }
                Ok(Candidate::Particular(
                    self.envelope.reconstruct(&particular)?,
                ))
            },
        }
    }

    fn matches(
        &self,
        coordinates: &[Q],
    ) -> bool {
        coordinates.len() == self.matrix.cols
            && self.matrix.data.iter().zip(&self.rhs).all(|(row, target)| {
                row.iter()
                    .map(|(index, c)| c * &coordinates[*index])
                    .sum::<Q>()
                    == *target
            })
    }

    fn conflict(&self) -> Result<Conflict, Stop> {
        let mut augmented = self.matrix.clone();
        let rhs_column = augmented.cols;
        augmented.cols = rhs_column.checked_add(1).ok_or(Stop::Budget)?;
        for (row, rhs) in augmented.data.iter_mut().zip(&self.rhs) {
            if !rhs.is_zero() {
                row.push((rhs_column, rhs.clone()));
            }
        }
        let echelon = sparse_exact::echelon(&mut Rationals, &augmented, rhs_column, true);
        checkpoint()?;
        let (row,_) = echelon.rest.iter().find(|(_,row)| {
            matches!(row.as_slice(),[(column,value)] if *column == rhs_column && !value.is_zero())
        }).ok_or(Stop::Arithmetic)?;
        // Propagate the selected final row backwards through each row
        // operation. A -= c*B moves weight w on A into -c*w on B.
        let mut weights = vec![Q::zero(); self.matrix.rows];
        *weights.get_mut(*row).ok_or(Stop::Arithmetic)? = Q::one();
        for &(target, pivot, ref scale) in echelon.ops.iter().rev() {
            checkpoint()?;
            let (source, _) = *echelon.pivots.get(pivot).ok_or(Stop::Arithmetic)?;
            let product = weights.get(target).ok_or(Stop::Arithmetic)? * scale;
            *weights.get_mut(source).ok_or(Stop::Arithmetic)? -= product;
        }
        let weights = weights
            .into_iter()
            .enumerate()
            .filter(|(_, value)| !value.is_zero())
            .collect();
        let conflict = Conflict { weights };
        if !self.verifies_conflict(&conflict)? {
            return Err(Stop::Arithmetic);
        }
        Ok(conflict)
    }

    fn verifies_conflict(
        &self,
        proof: &Conflict,
    ) -> Result<bool, Stop> {
        let mut left = vec![Q::zero(); self.matrix.cols];
        let mut right = Q::zero();
        let mut previous = None;
        for (row, weight) in &proof.weights {
            checkpoint()?;
            if weight.is_zero()
                || weight.denom() <= &0.into()
                || previous.is_some_and(|p| p >= *row)
            {
                return Ok(false);
            }
            let Some(entries) = self.matrix.data.get(*row) else {
                return Ok(false);
            };
            for (column, value) in entries {
                left[*column] += weight * value;
            }
            right += weight * &self.rhs[*row];
            previous = Some(*row);
        }
        Ok(!right.is_zero() && left.iter().all(Zero::is_zero))
    }
}

fn primitive_pole(part: &LaurentJet) -> Result<Option<usize>, Stop> {
    let Some((_, higher)) = part.coefficients().split_last() else {
        return Ok(None);
    };
    higher
        .iter()
        .position(|num| !num.coordinates().is_empty())
        .map(|index| {
            let exponent = part
                .first()
                .checked_add(i64::try_from(index).map_err(|_| Stop::Budget)?)
                .ok_or(Stop::Budget)?;
            let pole = exponent
                .checked_neg()
                .and_then(|n| n.checked_sub(1))
                .ok_or(Stop::Budget)?;
            usize::try_from(pole).map_err(|_| Stop::Budget)
        })
        .transpose()
}

#[derive(Default)]
struct Equation {
    columns: Vec<(usize, Q)>,
    rhs: Q,
}

type LocalMatrix = BTreeMap<(i64, usize), Equation>;

fn project(
    curve: &Curve,
    fiber: &Fiber,
    branch: usize,
    target: &LaurentJet,
    elements: &[Element],
    local: LocalBudget,
    remaining: &mut usize,
) -> Result<LocalMatrix, Stop> {
    let place = fiber.branches().get(branch).ok_or(Stop::Arithmetic)?;
    let mut equations = BTreeMap::new();
    if let Some((_, higher)) = target.coefficients().split_last() {
        for (index, coefficient) in higher.iter().enumerate() {
            let degree = target
                .first()
                .checked_add(i64::try_from(index).map_err(|_| Stop::Budget)?)
                .and_then(|n| n.checked_add(1))
                .ok_or(Stop::Budget)?;
            if degree >= 0 {
                return Err(Stop::Arithmetic);
            }
            let scale = Q::from_integer(degree.into());
            for (coordinate, scalar) in coefficient
                .coordinates()
                .iter()
                .enumerate()
                .filter(|(_, c)| !c.is_zero())
            {
                // Keep equations that currently have only a RHS. An absent
                // coordinate of every candidate is a genuine obstruction.
                *remaining = remaining.checked_sub(2).ok_or(Stop::Budget)?;
                equations.insert(
                    (degree, coordinate),
                    Equation {
                        columns: vec![],
                        rhs: scalar / &scale,
                    },
                );
            }
        }
    }
    let mut expansion = jets::BranchJets::new(curve, fiber.base(), place, local);
    for (column, element) in elements.iter().enumerate() {
        checkpoint()?;
        let Some(first) = jets::lower_bound(curve, fiber.base(), place, element)? else {
            continue;
        };
        if first >= 0 {
            continue;
        }
        let jet = expansion.expand(element, first, 0)?;
        let expected = first
            .checked_neg()
            .and_then(|n| usize::try_from(n).ok())
            .ok_or(Stop::Budget)?;
        if jet.first() != first || jet.past_last() != 0 || jet.coefficients().len() != expected {
            return Err(Stop::Arithmetic);
        }
        for (index, coefficient) in jet.coefficients().iter().enumerate() {
            let degree = first
                .checked_add(i64::try_from(index).map_err(|_| Stop::Budget)?)
                .ok_or(Stop::Budget)?;
            for (coordinate, scalar) in coefficient
                .coordinates()
                .iter()
                .enumerate()
                .filter(|(_, c)| !c.is_zero())
            {
                let fresh = !equations.contains_key(&(degree, coordinate));
                *remaining = remaining
                    .checked_sub(1 + usize::from(fresh))
                    .ok_or(Stop::Budget)?;
                equations
                    .entry((degree, coordinate))
                    .or_default()
                    .columns
                    .push((column, scalar.clone()));
            }
        }
    }
    Ok(equations)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rules::calculus::algebraic_field::Frac;

    fn q(values: &[i32]) -> Vec<Q> {
        values.iter().map(|&x| Q::from_integer(x.into())).collect()
    }

    #[test]
    fn the_conflict_requires_an_actual_left_witness_and_rejects_tampering() {
        // W=x*sqrt(x^3+1) gives a nonnormal affine presentation. The
        // generic trace envelope has to impose finite regularity as well
        // as the prescribed high pole at infinity.
        let curve = Curve::new(vec![q(&[0, 0, -1, 0, 0, -1]), vec![], q(&[1])]).unwrap();
        let extension = curve.extension();
        let x_squared = extension.scalar(Frac::polynomial(&q(&[0, 0, 1])));
        let inverse = extension.inverse(&extension.generator()).unwrap();
        let input = extension.mul(&x_squared, &inverse).unwrap();
        let algebra = Budget::default();
        let local = LocalBudget::default();
        let system = Problem::new(
            &curve,
            PoleTable::collect(&curve, &input, local).unwrap(),
            algebra,
            local,
        )
        .unwrap();
        let Candidate::Impossible(mut witness) = system.solve().unwrap() else {
            panic!("expected an incompatible system");
        };
        assert!(witness.weights.len() > 1); // Infinity must be combined with finite regularity.
        assert_eq!(witness.check(&curve, &input, algebra, local), Ok(true));
        witness.weights.clear();
        assert_eq!(witness.check(&curve, &input, algebra, local), Ok(false));
    }
}
