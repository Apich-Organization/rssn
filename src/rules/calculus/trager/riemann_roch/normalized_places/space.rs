//! Complete finite candidate spaces filtered by checked normalized Laurent
//! constraints on every relevant fiber.

#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    reason = "the indices are bounded by checked matrix and jet dimensions"
)]

use std::collections::BTreeMap;
use std::collections::BTreeSet;

use num_bigint::BigInt;
use num_bigint::BigUint;
use num_integer::Integer;
use num_traits::One;
use num_traits::Signed;
use num_traits::ToPrimitive;
use num_traits::Zero;

use crate::kernels::sparse_exact::Rationals;
use crate::kernels::sparse_exact::Solution;
use crate::kernels::sparse_exact::SparseMat;
use crate::kernels::sparse_exact::{
    self,
};
use crate::rules::poly::univariate as poly;

use super::super::super::reduction::Budget;
use super::super::rank_mod;
use super::super::rational;
use super::super::trace_envelope::TraceEnvelope;
use super::BasePlace;
use super::Curve;
use super::Element;
use super::Fiber;
use super::LocalBudget;
use super::Q;
use super::Stop;
use super::checkpoint;
use super::jets;

/// The exact multiplicity of each branch in a complete normalized fiber.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super::super) struct DivisorFiber {
    /// A complete fiber as certified by the curve.
    pub(in super::super::super) fiber: Fiber,
    /// Signed orders in the deterministic order of the certified branches.
    pub(in super::super::super) orders: Vec<BigInt>,
}

/// A degree-zero divisor with an explicit infinity record. Finite base
/// places absent from this list have target zero at every branch.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super::super) struct Divisor {
    /// Distinct nonempty complete fiber records, including infinity.
    pub(in super::super::super) fibers: Vec<DivisorFiber>,
}

/// An exact decision on `L(-MD)` in the normalized projective algebra.
/// A caller interpreting a single analytic branch must admit the field it
/// denotes before using a negative result on that branch.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super::super) enum Principal {
    /// A unit with the specified divisor.
    Found(Logand),
    /// A full-column-rank certificate for the exact assembled space.
    Empty(ZeroSpace),
}

/// An explicit unit and its exact trace coordinates.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super::super) struct Logand {
    argument: Element,
    coordinates: Vec<Q>,
}

impl Logand {
    /// The field element reconstructed from the proof coordinates.
    pub(in super::super::super) const fn argument(&self) -> &Element {
        &self.argument
    }
}

/// A certified full rank for the exact rational matrix.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super::super) struct ZeroSpace {
    columns: usize,
    rank_prime: Option<u64>,
}

impl Principal {
    /// Rebuilds the fiber coverage, Laurent intervals and whole exact
    /// constraint matrix. Missing branch data cannot shrink the matrix.
    pub(in super::super::super) fn check(
        &self,
        curve: &Curve,
        divisor: &Divisor,
        multiple: &BigUint,
        algebra: Budget,
        local: LocalBudget,
    ) -> Result<bool, Stop> {
        let system = Problem::new(curve, divisor, multiple, algebra, local)?;
        let valid = match self {
            | Self::Found(proof) => {
                system.satisfies(&proof.coordinates)
                    && system.envelope.reconstruct(&proof.coordinates)? == proof.argument
                    && curve.extension().inverse(&proof.argument).is_some()
            },
            | Self::Empty(proof) => {
                proof.columns == system.matrix.cols
                    && match proof.rank_prime {
                        | Some(prime) => rank_mod(&system.matrix, prime) == Some(proof.columns),
                        | None => {
                            sparse_exact::rank(&mut Rationals, &system.matrix) == proof.columns
                        },
                    }
            },
        };
        checkpoint()?;
        Ok(valid)
    }
}

/// Decides the exact normalized space for the given positive multiple.
/// Budget/unsupported cases have no negative mathematical consequence.
pub(in super::super::super) fn principal_function(
    curve: &Curve,
    divisor: &Divisor,
    multiple: &BigUint,
    algebra: Budget,
    local: LocalBudget,
) -> Result<Principal, Stop> {
    let system = Problem::new(curve, divisor, multiple, algebra, local)?;
    checkpoint()?;
    let columns = system.matrix.cols;
    if system.matrix.rows >= columns {
        for prime in sparse_exact::word_primes().take(2) {
            if rank_mod(&system.matrix, prime) == Some(columns) {
                checkpoint()?;
                return Ok(Principal::Empty(ZeroSpace {
                    columns,
                    rank_prime: Some(prime),
                }));
            }
            checkpoint()?;
        }
    }
    let zeros = vec![Q::zero(); system.matrix.rows];
    let solved = sparse_exact::solve(&mut Rationals, &system.matrix, &zeros);
    checkpoint()?;
    let Some(Solution::Family { nullspace, .. }) = solved else {
        return Err(Stop::Arithmetic);
    };
    let Some(coordinates) = nullspace.into_iter().next() else {
        return Ok(Principal::Empty(ZeroSpace {
            columns,
            rank_prime: None,
        }));
    };
    if !system.satisfies(&coordinates) {
        return Err(Stop::Arithmetic);
    }
    let argument = system.envelope.reconstruct(&coordinates)?;
    if curve.extension().inverse(&argument).is_none() {
        // In a reducible algebra this vector may vanish on an entire
        // component. Its nonzero coordinates alone would not prove a divisor.
        return Err(Stop::Unsupported);
    }
    Ok(Principal::Found(Logand {
        coordinates,
        argument,
    }))
}

struct Problem<'a> {
    envelope: TraceEnvelope<'a>,
    matrix: SparseMat<Q>,
}

impl<'a> Problem<'a> {
    fn new(
        curve: &'a Curve,
        divisor: &Divisor,
        multiple: &BigUint,
        algebra: Budget,
        local: LocalBudget,
    ) -> Result<Self, Stop> {
        checkpoint()?;
        if multiple.is_zero() {
            return Err(Stop::Unsupported);
        }
        let multiple = BigInt::from(multiple.clone());
        let mut present = BTreeSet::new();
        let mut total_degree = BigInt::zero();
        let mut infinity = None;
        let mut pole_clearer = vec![Q::one()];
        let mut fibers = Vec::new();
        for record in &divisor.fibers {
            let base = record.fiber.base();
            if !present.insert(base.clone())
                || record.orders.len() != record.fiber.branches().len()
                || !curve.check_fiber(&record.fiber, local)?
            {
                return Err(Stop::Unsupported);
            }
            let mut clearance = 0usize;
            for (place, order) in record.fiber.branches().iter().zip(&record.orders) {
                total_degree += order * BigInt::from(place.absolute_degree());
                if order.is_negative() {
                    let shift =
                        (-(order * &multiple)).div_ceil(&BigInt::from(place.ramification()));
                    clearance = clearance.max(shift.to_usize().ok_or(Stop::Budget)?);
                }
            }
            match base {
                | BasePlace::Finite(p) if clearance != 0 => {
                    let degree = clearance
                        .checked_mul(p.len() - 1)
                        .and_then(|n| n.checked_add(pole_clearer.len() - 1))
                        .ok_or(Stop::Budget)?;
                    if degree >= algebra.columns {
                        return Err(Stop::Budget);
                    }
                    let power =
                        rational::pow(p, u32::try_from(clearance).map_err(|_| Stop::Budget)?);
                    pole_clearer = poly::mul(&pole_clearer, &power);
                },
                | BasePlace::Infinity => infinity = Some(clearance),
                | BasePlace::Finite(_) => {},
            }
            fibers.push(record.clone());
        }
        let infinity = infinity.ok_or(Stop::Unsupported)?;
        if !total_degree.is_zero() {
            return Err(Stop::NonzeroDegree);
        }
        let envelope = curve.envelope(&pole_clearer, infinity, algebra)?;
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
                let orders = vec![BigInt::zero(); fiber.branches().len()];
                fibers.push(DivisorFiber { fiber, orders });
            }
        }
        let mut elements = Vec::with_capacity(envelope.columns());
        for (j, &length) in envelope.lengths().iter().enumerate() {
            for power in 0..length {
                elements.push(envelope.column(j, power)?);
            }
        }
        let mut rows = Vec::new();
        let mut capacity = algebra.entries.min(local.matrix_entries);
        for record in fibers {
            for (branch, order) in record.orders.iter().enumerate() {
                let target = (order * &multiple).to_i64().ok_or(Stop::Budget)?;
                append_rows(
                    curve,
                    &record.fiber,
                    branch,
                    target,
                    &elements,
                    local,
                    &mut capacity,
                    &mut rows,
                )?;
            }
        }
        let matrix = SparseMat {
            rows: rows.len(),
            cols: envelope.columns(),
            data: rows,
        };
        Ok(Self { envelope, matrix })
    }

    fn satisfies(
        &self,
        coordinates: &[Q],
    ) -> bool {
        if coordinates.len() != self.matrix.cols || coordinates.iter().all(Zero::is_zero) {
            return false;
        }
        self.matrix.data.iter().all(|row| {
            row.iter()
                .map(|(index, coef)| coef * &coordinates[*index])
                .sum::<Q>()
                .is_zero()
        })
    }
}

fn append_rows(
    curve: &Curve,
    fiber: &Fiber,
    branch: usize,
    order: i64,
    elements: &[Element],
    local: LocalBudget,
    capacity: &mut usize,
    output: &mut Vec<Vec<(usize, Q)>>,
) -> Result<(), Stop> {
    let place = fiber.branches().get(branch).ok_or(Stop::Unsupported)?;
    // Distinct Laurent powers and independent power basis coordinates give
    // independent rational equations. Every column is expanded from its
    // structural lower bound up to the exact target order.
    let mut rows = BTreeMap::<(i64, usize), Vec<(usize, Q)>>::new();
    let mut expansion = jets::BranchJets::new(curve, fiber.base(), place, local);
    for (column, element) in elements.iter().enumerate() {
        checkpoint()?;
        let Some(first) = jets::lower_bound(curve, fiber.base(), place, element)? else {
            continue;
        };
        if first >= order {
            continue;
        }
        let jet = expansion.expand(element, first, order)?;
        let expected = order
            .checked_sub(first)
            .and_then(|n| usize::try_from(n).ok())
            .ok_or(Stop::Budget)?;
        if jet.first() != first || jet.past_last() != order || jet.coefficients().len() != expected
        {
            return Err(Stop::Arithmetic);
        }
        for (i, coefficient) in jet.coefficients().iter().enumerate() {
            let exponent = first + i64::try_from(i).map_err(|_| Stop::Budget)?;
            for (coordinate, scalar) in coefficient
                .coordinates()
                .iter()
                .enumerate()
                .filter(|(_, c)| !c.is_zero())
            {
                let is_new = !rows.contains_key(&(exponent, coordinate));
                *capacity = capacity
                    .checked_sub(1 + usize::from(is_new))
                    .ok_or(Stop::Budget)?;
                rows.entry((exponent, coordinate))
                    .or_default()
                    .push((column, scalar.clone()));
            }
        }
    }
    output.extend(rows.into_values());
    Ok(())
}
