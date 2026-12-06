//! Riemann–Roch in the constant extension of an admitted `Q(x)` model.
//!
//! A rational trace-coordinate envelope spans every candidate after
//! extending scalars to K. At each original branch its Laurent columns
//! are projected into each verified residue stratum over K. The exact
//! homogeneous matrix then imposes the full signed divisor.

#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    reason = "the indices are bounded by checked Laurent and sparse matrix dimensions"
)]

mod arithmetic;
#[cfg(test)]
mod tests;

use std::collections::BTreeMap;
use std::collections::BTreeSet;

use num_bigint::BigInt;
use num_bigint::BigUint;
use num_traits::One;
use num_traits::ToPrimitive;
use num_traits::Zero;

use crate::kernels::sparse_exact::Echelon;
use crate::kernels::sparse_exact::SparseMat;
use crate::kernels::sparse_exact::{
    self,
};
use crate::rules::poly::univariate as poly;

use super::super::super::reduction::Budget;
use super::super::coefficients::Coefficients;
use super::super::coefficients::Linear;
use super::super::rational;
use super::BasePlace;
use super::Curve;
use super::Element;
use super::Fiber;
use super::LocalBudget;
use super::Number;
use super::NumberField;
use super::Q;
use super::QPoly;
use super::Stop;
use super::checkpoint;
use super::jets;
use super::residue_directions::Failure as ProjectionFailure;
use super::residue_directions::Projection;
use super::residue_directions::Stratum;

pub(in super::super::super) use arithmetic::Arithmetic;
pub(in super::super::super) use arithmetic::TensorFunction;

/// The exact scope in which a tensor test could not proceed.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super::super) enum Failure {
    /// A replay of the residue-direction proof did not match the statement.
    InvalidProjection,
    /// The requested direction does not exist in this projection.
    InvalidDirection,
    /// The complete kernel is nonzero but contains no unit in the whole
    /// separable algebra. This is not a verdict about an individual component.
    NoUnit,
    /// The residue coverage or its field could not be established.
    Projection(ProjectionFailure),
    /// Arithmetic, a resource ceiling, or cancellation left the proof open.
    Stopped(Stop),
}

impl From<Stop> for Failure {
    fn from(value: Stop) -> Self {
        Self::Stopped(value)
    }
}

impl From<ProjectionFailure> for Failure {
    fn from(value: ProjectionFailure) -> Self {
        Self::Projection(value)
    }
}

/// A nonzero log argument with its exact K-linear trace coordinates.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super::super) struct Logand {
    argument: TensorFunction,
    coordinates: Vec<Number>,
}

impl Logand {
    /// The K coefficients and monic rational common denominator.
    pub(in super::super::super) const fn argument(&self) -> &TensorFunction {
        &self.argument
    }
}

/// Full column rank of the complete Laurent matrix over K.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super::super) struct ZeroSpace {
    columns: usize,
    rows: Vec<usize>,
}

/// The exact tensor Riemann–Roch result for the specified direction and M.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super::super) enum Principal {
    /// A unit with the specified divisor.
    Found(Logand),
    /// No nonzero element satisfies the divisor in the whole algebra.
    Empty(ZeroSpace),
}

impl Principal {
    /// Rebuilds the residue projection and the Laurent matrix, then checks
    /// the argument or the full-rank minor independently over the named K.
    #[cfg(test)]
    pub(in super::super::super) fn check(
        &self,
        curve: &Curve,
        differential: &Element,
        projection: &Projection,
        index: usize,
        multiple: &BigUint,
        algebra: Budget,
        local: LocalBudget,
    ) -> Result<bool, Failure> {
        match Prepared::new(curve, differential, projection, local) {
            | Ok(prepared) => prepared.check(self, index, multiple, algebra),
            | Err(Failure::InvalidProjection) => Ok(false),
            | Err(error) => Err(error),
        }
    }
}

/// One replayed residue table, shared by every direction and trial multiple.
/// The bound curve and projection cannot change during these solves.
pub(in super::super::super) struct Prepared<'a> {
    curve: &'a Curve,
    projection: &'a Projection,
    local: LocalBudget,
}

impl<'a> Prepared<'a> {
    /// Independently checks the source differential and the entire projection.
    pub(in super::super::super) fn new(
        curve: &'a Curve,
        differential: &Element,
        projection: &'a Projection,
        local: LocalBudget,
    ) -> Result<Self, Failure> {
        if !projection.check(curve, differential, projection.field(), local)? {
            return Err(Failure::InvalidProjection);
        }
        Ok(Self {
            curve,
            projection,
            local,
        })
    }

    /// Solves one direction using the already checked pole and residue data.
    pub(in super::super::super) fn solve(
        &self,
        index: usize,
        multiple: &BigUint,
        algebra: Budget,
    ) -> Result<Principal, Failure> {
        Problem::new(
            self.curve,
            self.projection,
            index,
            multiple,
            algebra,
            self.local,
        )?
        .solve()
    }

    /// Rebuilds the exact Laurent matrix and replays its witness. The pole
    /// coverage and residue data were already independently checked by `new`.
    pub(in super::super::super) fn check(
        &self,
        proof: &Principal,
        index: usize,
        multiple: &BigUint,
        algebra: Budget,
    ) -> Result<bool, Failure> {
        let system = Problem::new(
            self.curve,
            self.projection,
            index,
            multiple,
            algebra,
            self.local,
        )?;
        let valid = match proof {
            | Principal::Found(proof) => {
                system.satisfies(&proof.coordinates)
                    && system
                        .arithmetic
                        .linear_combination(&system.columns, &proof.coordinates)?
                        == proof.argument
                    && system.arithmetic.is_unit(&proof.argument)?
            },
            | Principal::Empty(proof) => system.check_empty(proof)?,
        };
        checkpoint()?;
        Ok(valid)
    }
}

/// Determines principality of the positive multiple of one exact residue
/// direction. A zero-space result certifies that multiple only. Torsion
/// admission and the final logarithmic identity are separate statements.
#[cfg(test)]
pub(in super::super::super) fn principal_function(
    curve: &Curve,
    differential: &Element,
    projection: &Projection,
    index: usize,
    multiple: &BigUint,
    algebra: Budget,
    local: LocalBudget,
) -> Result<Principal, Failure> {
    Prepared::new(curve, differential, projection, local)?.solve(index, multiple, algebra)
}

struct Order<'a> {
    stratum: Stratum<'a>,
    target: i64,
}

struct Problem<'a> {
    arithmetic: Arithmetic<'a>,
    field: &'a NumberField,
    columns: Vec<Element>,
    matrix: SparseMat<Number>,
    degree: usize,
    limit: usize,
}

impl<'a> Problem<'a> {
    fn new(
        curve: &'a Curve,
        projection: &'a Projection,
        index: usize,
        multiple: &BigUint,
        algebra: Budget,
        local: LocalBudget,
    ) -> Result<Self, Failure> {
        checkpoint()?;
        if multiple.is_zero() {
            return Err(Stop::Unsupported.into());
        }
        let direction = projection
            .directions()
            .get(index)
            .ok_or(Failure::InvalidDirection)?;
        let field = projection.field();
        let degree = curve.extension().degree();
        let limit = algebra.entries.min(local.matrix_entries);
        let arithmetic = Arithmetic::new(curve, field, limit)?;
        let multiple = BigInt::from(multiple.clone());
        let mut signed = BTreeMap::<(BasePlace, usize), Vec<Order<'_>>>::new();
        let mut clearances = BTreeMap::<BasePlace, usize>::new();
        for (stratum, weight) in projection.strata().zip(direction.orders()) {
            checkpoint()?;
            let target = (weight * &multiple).to_i64().ok_or(Stop::Budget)?;
            let base = stratum.fiber.base();
            if target < 0 {
                let branch = stratum
                    .fiber
                    .branches()
                    .get(stratum.branch)
                    .ok_or(Stop::Arithmetic)?;
                let pole = target
                    .checked_neg()
                    .and_then(|n| usize::try_from(n).ok())
                    .ok_or(Stop::Budget)?;
                let required = pole.div_ceil(branch.ramification());
                let current = clearances.entry(base.clone()).or_default();
                *current = (*current).max(required);
            }
            signed
                .entry((base.clone(), stratum.branch))
                .or_default()
                .push(Order { stratum, target });
        }
        let infinity = clearances.remove(&BasePlace::Infinity).unwrap_or(0);
        let mut denominator = vec![Q::one()];
        for (base, clearance) in clearances {
            let BasePlace::Finite(p) = base else {
                return Err(Stop::Arithmetic.into());
            };
            let degree = clearance
                .checked_mul(p.len() - 1)
                .and_then(|n| n.checked_add(denominator.len() - 1))
                .ok_or(Stop::Budget)?;
            if degree >= algebra.columns {
                return Err(Stop::Budget.into());
            }
            let power = rational::pow(&p, u32::try_from(clearance).map_err(|_| Stop::Budget)?);
            denominator = poly::mul(&denominator, &power);
        }
        let envelope = curve.envelope(&denominator, infinity, algebra)?;
        let mut fibers: Vec<_> = projection.original_fibers().to_vec();
        let mut covered: BTreeSet<_> = fibers.iter().map(|fiber| fiber.base().clone()).collect();
        if !covered.contains(&BasePlace::Infinity) {
            return Err(Stop::Arithmetic.into());
        }
        let factored = poly::factor_checked(envelope.potential_finite_poles());
        checkpoint()?;
        let (_, extras) = factored.ok_or(Stop::Unsupported)?;
        for (factor, exponent) in extras {
            if exponent != 1 {
                return Err(Stop::Arithmetic.into());
            }
            let rational: Vec<_> = factor.into_iter().map(Q::from_integer).collect();
            let base = BasePlace::Finite(poly::monic(&rational));
            if covered.insert(base.clone()) {
                fibers.push(curve.fiber(base, local)?);
            }
        }
        let mut columns = Vec::with_capacity(envelope.columns());
        for (j, &length) in envelope.lengths().iter().enumerate() {
            for k in 0..length {
                columns.push(envelope.column(j, k)?);
            }
        }
        let mut rows = Vec::new();
        let mut remaining = limit;
        for fiber in fibers {
            for branch in 0..fiber.branches().len() {
                let orders = signed
                    .remove(&(fiber.base().clone(), branch))
                    .unwrap_or_default();
                append_rows(
                    curve,
                    &fiber,
                    branch,
                    &orders,
                    &columns,
                    field,
                    local,
                    &mut remaining,
                    &mut rows,
                )?;
            }
        }
        if !signed.is_empty() {
            return Err(Stop::Arithmetic.into());
        }
        let matrix = SparseMat {
            rows: rows.len(),
            cols: columns.len(),
            data: rows,
        };
        Ok(Self {
            arithmetic,
            field,
            columns,
            matrix,
            degree,
            limit,
        })
    }

    fn solve(&self) -> Result<Principal, Failure> {
        checkpoint()?;
        let echelon = sparse_exact::echelon(
            &mut Linear(self.field),
            &self.matrix,
            self.matrix.cols,
            false,
        );
        checkpoint()?;
        if echelon.rank() == self.matrix.cols {
            let mut rows: Vec<_> = echelon.pivots.iter().map(|&(row, _)| row).collect();
            rows.sort_unstable();
            return Ok(Principal::Empty(ZeroSpace {
                columns: self.matrix.cols,
                rows,
            }));
        }
        let basis = self.null_basis(&echelon)?;
        let last = self
            .degree
            .checked_mul(basis.len() - 1)
            .ok_or(Stop::Budget)?;
        if last >= self.limit {
            return Err(Stop::Budget.into());
        }
        // On each factor a nonzero combination gives a nonzero polynomial
        // in t. The determinant for sum_i t^i*u_i has degree <= n*(r-1).
        // If that many distinct specializations all vanish, there is no unit.
        for t in 0..=last {
            checkpoint()?;
            let coordinate = self.field.embed(Q::from_integer(t.into()));
            let mut coefficients = vec![self.field.embed(Q::zero()); self.matrix.cols];
            for vector in basis.iter().rev() {
                for (slot, value) in coefficients.iter_mut().zip(vector) {
                    *slot = self.field.add(&self.field.mul(slot, &coordinate), value);
                }
            }
            if !self.satisfies(&coefficients) {
                return Err(Stop::Arithmetic.into());
            }
            let argument = self
                .arithmetic
                .linear_combination(&self.columns, &coefficients)?;
            if self.arithmetic.is_unit(&argument)? {
                return Ok(Principal::Found(Logand {
                    argument,
                    coordinates: coefficients,
                }));
            }
        }
        Err(Failure::NoUnit)
    }

    fn null_basis(
        &self,
        echelon: &Echelon<Number>,
    ) -> Result<Vec<Vec<Number>>, Stop> {
        let mut used = vec![false; self.matrix.cols];
        for &(_, index) in &echelon.pivots {
            used[index] = true;
        }
        let dimension = self.matrix.cols - echelon.rank();
        if dimension
            .checked_mul(self.matrix.cols)
            .ok_or(Stop::Budget)?
            > self.limit
        {
            return Err(Stop::Budget);
        }
        let mut result = Vec::with_capacity(dimension);
        for (free, &is_pivot) in used.iter().enumerate() {
            if is_pivot {
                continue;
            }
            checkpoint()?;
            let mut coordinates = vec![self.field.embed(Q::zero()); self.matrix.cols];
            coordinates[free] = self.field.embed(Q::one());
            for (row, &(_, pivot)) in echelon.pivots.iter().enumerate().rev() {
                let mut right = self.field.embed(Q::zero());
                let mut leading = None;
                for (index, coefficient) in &echelon.rows[row] {
                    if *index == pivot {
                        leading = Some(coefficient);
                    } else {
                        right = self
                            .field
                            .sub(&right, &self.field.mul(coefficient, &coordinates[*index]));
                    }
                }
                coordinates[pivot] = self.field.mul(
                    &right,
                    &self
                        .field
                        .inverse(leading.ok_or(Stop::Arithmetic)?)
                        .ok_or(Stop::Arithmetic)?,
                );
            }
            result.push(coordinates);
        }
        Ok(result)
    }

    fn satisfies(
        &self,
        coordinates: &[Number],
    ) -> bool {
        if coordinates.len() != self.matrix.cols
            || coordinates.iter().any(|a| !self.field.admits(a))
        {
            return false;
        }
        self.matrix.data.iter().all(|row| {
            let sum = row.iter().fold(self.field.embed(Q::zero()), |acc, (j, c)| {
                self.field.add(&acc, &self.field.mul(c, &coordinates[*j]))
            });
            self.field.is_zero(&sum)
        })
    }

    fn check_empty(
        &self,
        proof: &ZeroSpace,
    ) -> Result<bool, Stop> {
        if proof.columns != self.matrix.cols
            || proof.rows.len() != proof.columns
            || proof.rows.windows(2).any(|pair| pair[0] >= pair[1])
        {
            return Ok(false);
        }
        let rows = proof
            .rows
            .iter()
            .map(|&row| self.matrix.data.get(row).cloned())
            .collect::<Option<Vec<_>>>();
        let Some(data) = rows else {
            return Ok(false);
        };
        let minor = SparseMat {
            rows: data.len(),
            cols: self.matrix.cols,
            data,
        };
        checkpoint()?;
        Ok(sparse_exact::rank(&mut Linear(self.field), &minor) == proof.columns)
    }
}

fn append_rows(
    curve: &Curve,
    fiber: &Fiber,
    branch: usize,
    orders: &[Order<'_>],
    columns: &[Element],
    field: &NumberField,
    local: LocalBudget,
    remaining: &mut usize,
    output: &mut Vec<Vec<(usize, Number)>>,
) -> Result<(), Failure> {
    let place = fiber.branches().get(branch).ok_or(Stop::Arithmetic)?;
    let farthest = orders.iter().map(|order| order.target).max().unwrap_or(0);
    let mut expansion = jets::BranchJets::new(curve, fiber.base(), place, local);
    let mut rows = BTreeMap::<(usize, i64, usize), Vec<(usize, Number)>>::new();
    for (column, element) in columns.iter().enumerate() {
        checkpoint()?;
        let Some(first) = jets::lower_bound(curve, fiber.base(), place, element)? else {
            continue;
        };
        if first >= farthest {
            continue;
        }
        let complete = expansion.expand(element, first, farthest)?;
        let width = farthest
            .checked_sub(first)
            .and_then(|n| usize::try_from(n).ok())
            .ok_or(Stop::Budget)?;
        if complete.first() != first
            || complete.past_last() != farthest
            || complete.coefficients().len() != width
        {
            return Err(Stop::Arithmetic.into());
        }
        for (index, value) in complete.coefficients().iter().enumerate() {
            if value.coordinates().is_empty() {
                continue;
            }
            let exponent = first
                .checked_add(i64::try_from(index).map_err(|_| Stop::Budget)?)
                .ok_or(Stop::Budget)?;
            if orders.is_empty() {
                // No residue split here. K ⊗ L_P has the original minimal
                // polynomial of the closed residue field as its modulus.
                let whole: Vec<_> = value
                    .coordinates()
                    .iter()
                    .cloned()
                    .map(|q| field.embed(q))
                    .collect();
                add_equations((0, exponent), &whole, column, field, remaining, &mut rows)?;
            } else {
                for (group, order) in orders.iter().enumerate() {
                    if exponent >= order.target {
                        continue;
                    }
                    let projected = order.stratum.restrict(value)?;
                    add_equations(
                        (group, exponent),
                        &projected,
                        column,
                        field,
                        remaining,
                        &mut rows,
                    )?;
                }
            }
        }
    }
    output.extend(rows.into_values());
    Ok(())
}

fn add_equations(
    (group, exponent): (usize, i64),
    projection: &[Number],
    column: usize,
    field: &NumberField,
    remaining: &mut usize,
    rows: &mut BTreeMap<(usize, i64, usize), Vec<(usize, Number)>>,
) -> Result<(), Stop> {
    for (index, value) in projection
        .iter()
        .enumerate()
        .filter(|(_, a)| !field.is_zero(a))
    {
        let key = (group, exponent, index);
        let fresh = !rows.contains_key(&key);
        *remaining = remaining
            .checked_sub(1 + usize::from(fresh))
            .ok_or(Stop::Budget)?;
        rows.entry(key).or_default().push((column, value.clone()));
    }
    Ok(())
}
