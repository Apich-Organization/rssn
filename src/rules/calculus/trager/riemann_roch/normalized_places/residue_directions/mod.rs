//! Checked rational directions for the logarithmic residues of a reduced
//! algebraic differential. The common constant field is only required to
//! split the residue values. Each closed point's residue strata are
//! represented by exact factors after the constant base change.

#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    reason = "the indices are bounded by checked residue, divisor, and matrix dimensions"
)]

mod linear;
mod splitting;
#[cfg(test)]
mod tests;

use std::collections::BTreeMap;
use std::collections::BTreeSet;

use num_bigint::BigInt;
use num_bigint::BigUint;
use num_integer::Integer;
use num_traits::One;
use num_traits::Zero;

use super::super::coefficients::Coefficients;
use super::super::coefficients::Polynomials;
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

#[cfg(test)]
use super::Divisor;
#[cfg(test)]
use super::DivisorFiber;

pub(in super::super::super) use splitting::Group;

/// The exact scope in which residue projection could not proceed.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super::super) enum Failure {
    /// A higher polar term remains. Reduce it before forming log divisors.
    HigherPoles,
    /// Exact decomposition proves some residue value is outside the named K.
    MissingConstantExtension {
        /// The monic rational minimal polynomial that did not split.
        polynomial: QPoly,
    },
    /// The caller supplied an explicit root table and omitted this entry.
    IncompleteRootTable {
        /// The monic required minimal polynomial.
        polynomial: QPoly,
    },
    /// An explicit root entry is inconsistent with the minimal polynomial.
    InvalidRootTable {
        /// The monic polynomial for the mismatching roots.
        polynomial: QPoly,
    },
    /// The named Q-basis does not form an independent basis of the exact span.
    InvalidBasis,
    /// A requested projection index has no direction in this proof.
    InvalidDirection,
    /// Arithmetic, a resource ceiling, or cancellation left the proof open.
    Stopped(Stop),
}

impl From<Stop> for Failure {
    fn from(error: Stop) -> Self {
        Self::Stopped(error)
    }
}

/// Optional complete lists of exact roots in the explicitly supplied K.
/// Keys are monic rational minimal polynomials in ascending degree.
pub(in super::super::super) type RootTable = BTreeMap<QPoly, Vec<Number>>;

/// Optional caller choice of equivalent residue basis and exact root data.
#[derive(Clone, Copy, Default)]
pub(in super::super::super) struct Options<'a> {
    /// An ordered basis over Q. Absence selects a deterministic basis.
    pub(in super::super::super) basis: Option<&'a [Number]>,
    /// A complete common-field root table. Absence discovers roots in K.
    pub(in super::super::super) roots: Option<&'a RootTable>,
}

/// An integral degree-zero divisor with one signed order per stratum,
/// together with its coefficient direction and clearing denominator.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super::super) struct Direction {
    basis: Number,
    denominator: BigUint,
    orders: Vec<BigInt>,
}

impl Direction {
    /// Exact basis value in the projection's common field K.
    #[cfg(test)]
    pub(in super::super::super) const fn basis_value(&self) -> &Number {
        &self.basis
    }

    /// Minimal common denominator of all original coefficients along this direction.
    #[cfg(test)]
    pub(in super::super::super) const fn denominator(&self) -> &BigUint {
        &self.denominator
    }

    /// Orders of the integral direction divisor in `Projection::strata()` order.
    pub(in super::super::super) fn orders(&self) -> &[BigInt] {
        &self.orders
    }
}

/// A stratum of a normalized place after extending constants to K.
pub(in super::super::super) struct Stratum<'a> {
    field: &'a NumberField,
    /// Complete original normalized fiber over Q.
    pub(in super::super::super) fiber: &'a Fiber,
    /// Index of the original closed point in that fiber.
    pub(in super::super::super) branch: usize,
    /// Exact value and closed-point factor over K of this stratum.
    pub(in super::super::super) group: &'a Group,
}

impl Stratum<'_> {
    /// Interprets an element of the original closed residue field on this
    /// exact `K`-stratum, modulo its factor in the original generator.
    pub(in super::super::super) fn restrict(
        &self,
        value: &Number,
    ) -> Result<Vec<Number>, Failure> {
        let source = self
            .fiber
            .branches()
            .get(self.branch)
            .ok_or(Stop::Arithmetic)?
            .residue_field();
        if !source.admits(value) {
            return Err(Stop::Unsupported.into());
        }
        let polynomial: Vec<_> = value
            .coordinates()
            .iter()
            .cloned()
            .map(|q| self.field.embed(q))
            .collect();
        Polynomials(self.field)
            .rem(&polynomial, self.group.factor())
            .ok_or_else(|| Failure::from(Stop::Arithmetic))
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct PlaceProjection {
    fiber: usize,
    branch: usize,
    minimal: QPoly,
    groups: Vec<Group>,
}

/// Replayable full residue reconstruction and all independent divisor
/// directions for an at-most-simple-pole differential.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super::super) struct Projection {
    field: NumberField,
    fibers: Vec<Fiber>,
    points: Vec<PlaceProjection>,
    directions: Vec<Direction>,
}

impl Projection {
    /// The admitted common field used for every basis value and factor.
    pub(in super::super::super) const fn field(&self) -> &NumberField {
        &self.field
    }

    /// Complete original pole-support cover, including all zero-residue
    /// branches and infinity. Additional envelope poles may be appended by RR.
    pub(in super::super::super) fn original_fibers(&self) -> &[Fiber] {
        &self.fibers
    }

    /// Independent directions in the requested or canonical basis order.
    pub(in super::super::super) fn directions(&self) -> &[Direction] {
        &self.directions
    }

    /// Every nonzero-residue stratum in the exact divisor coordinate order.
    /// Omitted zero-residue branches carry order zero in every direction.
    pub(in super::super::super) fn strata(&self) -> impl Iterator<Item = Stratum<'_>> {
        self.points.iter().flat_map(move |point| {
            let fiber = &self.fibers[point.fiber];
            point.groups.iter().map(move |group| {
                Stratum {
                    field: &self.field,
                    fiber,
                    branch: point.branch,
                    group,
                }
            })
        })
    }

    /// Coefficient of `ln(u)` when `div(u)` is the supplied positive
    /// multiple of this direction divisor. The principal-function proof
    /// is checked by the solver that produced `u`.
    pub(in super::super::super) fn logarithm_coefficient(
        &self,
        index: usize,
        multiple: &BigUint,
    ) -> Result<Number, Failure> {
        let direction = self
            .directions
            .get(index)
            .ok_or(Failure::InvalidDirection)?;
        if multiple.is_zero() {
            return Err(Stop::Unsupported.into());
        }
        let denominator = BigInt::from(&direction.denominator * multiple);
        let scale = self.field.embed(Q::new(BigInt::one(), denominator));
        Ok(self.field.mul(&direction.basis, &scale))
    }

    /// Supplies a rational divisor only if this direction has equal order
    /// on all the strata of each original closed point.
    #[cfg(test)]
    pub(in super::super::super) fn descend_to_rational_curve(
        &self,
        index: usize,
    ) -> Result<Option<Divisor>, Failure> {
        let direction = self
            .directions
            .get(index)
            .ok_or(Failure::InvalidDirection)?;
        let mut fibers: Vec<_> = self
            .fibers
            .iter()
            .cloned()
            .map(|fiber| {
                let orders = vec![BigInt::zero(); fiber.branches().len()];
                DivisorFiber { fiber, orders }
            })
            .collect();
        let mut offset = 0usize;
        for point in &self.points {
            let length = point.groups.len();
            let end = offset.checked_add(length).ok_or(Stop::Arithmetic)?;
            let orders = direction.orders.get(offset..end).ok_or(Stop::Arithmetic)?;
            let (order, rest) = orders.split_first().ok_or(Stop::Arithmetic)?;
            if rest.iter().any(|other| other != order) {
                return Ok(None);
            }
            *fibers
                .get_mut(point.fiber)
                .and_then(|fiber| fiber.orders.get_mut(point.branch))
                .ok_or(Stop::Arithmetic)? = order.clone();
            offset = end;
        }
        if offset != direction.orders.len() {
            return Err(Stop::Arithmetic.into());
        }
        Ok(Some(Divisor { fibers }))
    }

    /// Rebuilds the original normalized fibers and checks the exact roots,
    /// base-change factors, basis span, integer directions and recovery.
    /// Root discovery and the coordinate solve need not be repeated.
    pub(in super::super::super) fn check(
        &self,
        curve: &Curve,
        input: &Element,
        field: &NumberField,
        budget: LocalBudget,
    ) -> Result<bool, Failure> {
        checkpoint()?;
        if self.field != *field {
            return Ok(false);
        }
        let dimension = linear::degree(field, budget)?;
        let actual = collect(curve, input, budget)?;
        if actual.fibers != self.fibers || actual.points.len() != self.points.len() {
            return Ok(false);
        }
        for (residue, point) in actual.points.iter().zip(&self.points) {
            checkpoint()?;
            if residue.fiber != point.fiber || residue.branch != point.branch {
                return Ok(false);
            }
            let original = actual.fibers[residue.fiber].branches()[residue.branch].residue_field();
            let minimal = linear::minimal_polynomial(original, &residue.value, budget)?;
            let roots: Vec<_> = point
                .groups
                .iter()
                .map(|group| group.value().clone())
                .collect();
            if minimal != point.minimal || !splitting::verify_roots(field, &minimal, &roots) {
                return Ok(false);
            }
            if splitting::groups(field, original, &residue.value, &roots)? != point.groups {
                return Ok(false);
            }
        }
        self.check_coordinates(dimension, budget)
    }

    fn check_coordinates(
        &self,
        dimension: usize,
        budget: LocalBudget,
    ) -> Result<bool, Failure> {
        if self.directions.len() > dimension {
            return Ok(false);
        }
        let basis: Vec<_> = self
            .directions
            .iter()
            .map(|direction| direction.basis.clone())
            .collect();
        if basis.iter().any(|value| !self.field.admits(value))
            || linear::independent(&basis, dimension, budget)?.len() != basis.len()
        {
            return Ok(false);
        }
        let mut values = Vec::new();
        let mut degrees = Vec::new();
        for stratum in self.strata() {
            let count = values.len().checked_add(1).ok_or(Stop::Budget)?;
            if dimension.checked_mul(count).ok_or(Stop::Budget)? > budget.matrix_entries {
                return Err(Stop::Budget.into());
            }
            values.push(stratum.group.value().clone());
            degrees.push(stratum.group.degree());
        }
        if linear::independent(&values, dimension, budget)?.len() != basis.len()
            || self.directions.iter().any(|direction| {
                direction.denominator.is_zero() || direction.orders.len() != values.len()
            })
        {
            return Ok(false);
        }
        for (index, value) in values.iter().enumerate() {
            checkpoint()?;
            let mut reconstructed = self.field.embed(Q::zero());
            for direction in &self.directions {
                let a = Q::new(
                    direction.orders[index].clone(),
                    BigInt::from(direction.denominator.clone()),
                );
                reconstructed = self.field.add(
                    &reconstructed,
                    &self.field.mul(&direction.basis, &self.field.embed(a)),
                );
            }
            if reconstructed != *value {
                return Ok(false);
            }
        }
        for direction in &self.directions {
            let degree: BigInt = direction
                .orders
                .iter()
                .zip(&degrees)
                .map(|(order, &n)| order * BigInt::from(n))
                .sum();
            let claimed = BigInt::from(direction.denominator.clone());
            let minimal = direction
                .orders
                .iter()
                .fold(BigInt::one(), |denominator, order| {
                    let coordinate = Q::new(order.clone(), claimed.clone());
                    denominator.lcm(coordinate.denom())
                });
            if !degree.is_zero() || claimed != minimal {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

/// Complete normalized principal parts and minimal polynomials over Q.
/// Preparing them once avoids recomputing local jets for each candidate
/// common constant field.
pub(in super::super::super) struct PreparedResidues {
    original: Original,
    minimal: Vec<QPoly>,
}

impl PreparedResidues {
    pub(in super::super::super) fn new(
        curve: &Curve,
        input: &Element,
        budget: LocalBudget,
    ) -> Result<Self, Failure> {
        let original = collect(curve, input, budget)?;
        let minimal = original
            .points
            .iter()
            .map(|residue| {
                let branch = &original.fibers[residue.fiber].branches()[residue.branch];
                linear::minimal_polynomial(branch.residue_field(), &residue.value, budget)
            })
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Self { original, minimal })
    }

    pub(in super::super::super) fn minimal_polynomials(
        &self
    ) -> impl Iterator<Item = &QPoly> + Clone {
        self.minimal.iter()
    }

    pub(in super::super::super) fn point_fields(&self) -> impl Iterator<Item = &NumberField> {
        self.original.points.iter().map(|residue| {
            self.original.fibers[residue.fiber].branches()[residue.branch].residue_field()
        })
    }

    /// Every residue value must split in this same field. The checked
    /// rational directions still need a separate principal-multiple decision.
    pub(in super::super::super) fn project(
        &self,
        field: &NumberField,
        options: Options<'_>,
        budget: LocalBudget,
    ) -> Result<Projection, Failure> {
        let dimension = linear::degree(field, budget)?;
        let mut root_cache = BTreeMap::<QPoly, Vec<Number>>::new();
        let mut points = Vec::new();
        let mut values = Vec::new();
        for (residue, minimal) in self.original.points.iter().zip(&self.minimal) {
            checkpoint()?;
            let original =
                self.original.fibers[residue.fiber].branches()[residue.branch].residue_field();
            let roots = match root_cache.entry(minimal.clone()) {
                | std::collections::btree_map::Entry::Occupied(entry) => entry.into_mut(),
                | std::collections::btree_map::Entry::Vacant(entry) => {
                    let roots = if let Some(table) = options.roots {
                        let mut roots = table.get(minimal).cloned().ok_or_else(|| {
                            Failure::IncompleteRootTable {
                                polynomial: minimal.clone(),
                            }
                        })?;
                        splitting::sort_roots(&mut roots);
                        if !splitting::verify_roots(field, minimal, &roots) {
                            return Err(Failure::InvalidRootTable {
                                polynomial: minimal.clone(),
                            });
                        }
                        roots
                    } else {
                        splitting::discover_roots(field, minimal, budget)?
                    };
                    entry.insert(roots)
                },
            };
            let count = values.len().checked_add(roots.len()).ok_or(Stop::Budget)?;
            if count.checked_mul(dimension).ok_or(Stop::Budget)? > budget.matrix_entries {
                return Err(Stop::Budget.into());
            }
            let groups = splitting::groups(field, original, &residue.value, roots)?;
            values.extend(groups.iter().map(|group| group.value().clone()));
            points.push(PlaceProjection {
                fiber: residue.fiber,
                branch: residue.branch,
                minimal: minimal.clone(),
                groups,
            });
        }
        let independent = linear::independent(&values, dimension, budget)?;
        let basis = if let Some(basis) = options.basis {
            if basis.len() != independent.len() || basis.iter().any(|number| !field.admits(number))
            {
                return Err(Failure::InvalidBasis);
            }
            basis.to_vec()
        } else {
            independent.into_iter().map(|i| values[i].clone()).collect()
        };
        let coordinates = linear::coordinates(&basis, &values, dimension, budget)?
            .ok_or(Failure::InvalidBasis)?;
        let directions = basis
            .into_iter()
            .enumerate()
            .map(|(column, basis)| {
                let denominator = coordinates
                    .iter()
                    .fold(BigInt::one(), |lcm, row| lcm.lcm(row[column].denom()));
                let orders: Vec<_> = coordinates
                    .iter()
                    .map(|row| row[column].numer() * (&denominator / row[column].denom()))
                    .collect();
                let denominator = denominator.to_biguint().ok_or(Stop::Arithmetic)?;
                Ok(Direction {
                    basis,
                    denominator,
                    orders,
                })
            })
            .collect::<Result<Vec<_>, Stop>>()?;
        let projection = Projection {
            field: field.clone(),
            fibers: self.original.fibers.clone(),
            points,
            directions,
        };
        if !projection.check_coordinates(dimension, budget)? {
            return Err(Stop::Arithmetic.into());
        }
        Ok(projection)
    }
}

#[cfg(test)]
pub(in super::super::super) fn project(
    curve: &Curve,
    input: &Element,
    field: &NumberField,
    options: Options<'_>,
    budget: LocalBudget,
) -> Result<Projection, Failure> {
    PreparedResidues::new(curve, input, budget)?.project(field, options, budget)
}

impl PreparedResidues {
    /// Construct a single field containing the complete residue root
    /// table. Transport the previously found roots through each exact
    /// embedding and divide them out before splitting the next factor.
    /// In particular the last missing root is recovered by the linear
    /// quotient, even in a nonnormal starting field.
    pub(in super::super::super) fn project_over_splitting_field(
        &self,
        max_degree: usize,
        budget: LocalBudget,
    ) -> Result<Projection, Failure> {
        let field = NumberField::new(vec![BigInt::zero(), BigInt::one()])?;
        let initial = field.embed(Q::zero());
        let polynomials: BTreeSet<_> = self.minimal_polynomials().cloned().collect();
        let equations = polynomials
            .iter()
            .map(|polynomial| {
                polynomial
                    .iter()
                    .cloned()
                    .map(|value| field.embed(value))
                    .collect::<Vec<_>>()
            })
            .collect();
        let (field, _, roots) = super::constant_field::split_number_field(
            field, initial, equations, max_degree, budget,
        )?;
        let table = polynomials.into_iter().zip(roots).collect();
        self.project(
            &field,
            Options {
                basis: None,
                roots: Some(&table),
            },
            budget,
        )
    }
}

struct Residue {
    fiber: usize,
    branch: usize,
    value: Number,
}

struct Original {
    fibers: Vec<Fiber>,
    points: Vec<Residue>,
}

fn collect(
    curve: &Curve,
    input: &Element,
    budget: LocalBudget,
) -> Result<Original, Failure> {
    let fibers = curve.possible_pole_fibers(input, budget)?;
    let mut points = Vec::new();
    for (fiber_index, fiber) in fibers.iter().enumerate() {
        for branch in 0..fiber.branches().len() {
            let full = fiber.differential_principal_part(curve, branch, input, budget)?;
            let Some((residue, higher)) = full.coefficients().split_last() else {
                continue;
            };
            if higher.iter().any(|value| !value.coordinates().is_empty()) {
                return Err(Failure::HigherPoles);
            }
            if !residue.coordinates().is_empty() {
                points.push(Residue {
                    fiber: fiber_index,
                    branch,
                    value: residue.clone(),
                });
            }
        }
    }
    Ok(Original { fibers, points })
}
