//! Finite label mixtures with exact continuous and atomic observation fibers.

mod integral;
mod partition;
#[cfg(test)]
mod tests;

use std::sync::Arc;

use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

use super::AtomicMass;
use super::BoxAxis;
use super::Context;
use super::MeasureExpr;
use super::Rational;
pub use integral::DisintegratedIntegralCertificate;
pub use integral::DisintegratedIntegralClaim;
pub use integral::DisintegratedIntegralDecision;
pub use integral::DisintegratedIntegralUnknown;
use partition::Table;

/// One component of a joint measure at an exact label. Components with
/// equal labels add, including when their measured observation regions overlap.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct LabeledMeasure {
    /// Value of the label coordinate.
    pub label: Rational,
    /// Finite observation measure on the common observation axis.
    pub measure: MeasureExpr,
}

/// A joint measure formed by summing the products of one label atom and
/// its observation measure. The labels are finite and may repeat.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct FiniteJointMeasure {
    /// Common restriction on the observation coordinate, with exact finite bounds.
    pub observation: BoxAxis,
    /// Joint components before label and observation normalization.
    pub fibers: Vec<LabeledMeasure>,
}

/// An elementary observation carrier. Open intervals are measured with
/// Lebesgue measure and points with a unit Dirac measure.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum ObservationCell {
    /// One atom, including the case of a boundary point.
    Point(Rational),
    /// A bounded open interval between checked rational cuts.
    Interval {
        /// Left endpoint, excluded.
        lower: Rational,
        /// Right endpoint, excluded.
        upper: Rational,
    },
}

impl ObservationCell {
    /// Whether this carrier contains the supplied exact observation.
    #[must_use]
    pub fn contains(
        &self,
        value: &Rational,
    ) -> bool {
        match self {
            | Self::Point(point) => point == value,
            | Self::Interval { lower, upper } => lower < value && value < upper,
        }
    }

    fn reference_mass(&self) -> Rational {
        match self {
            | Self::Point(_) => Rational::one(),
            | Self::Interval { lower, upper } => upper - lower,
        }
    }

    fn representative(&self) -> Rational {
        match self {
            | Self::Point(point) => point.clone(),
            | Self::Interval { lower, upper } => (lower + upper) / Rational::from_integer(2.into()),
        }
    }
}

/// A measure with constant weight on one observation carrier.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct CellWeight {
    /// Observation carrier.
    pub cell: ObservationCell,
    /// Density relative to the carrier's reference measure.
    pub weight: Rational,
}

impl CellWeight {
    /// Exact total mass on this carrier.
    #[must_use]
    pub fn mass(&self) -> Rational {
        &self.weight * self.cell.reference_mass()
    }
}

/// Disintegration on a label of positive or zero marginal mass.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct LabelFiber {
    label: Rational,
    marginal_mass: Rational,
    conditional: Vec<CellWeight>,
}

impl LabelFiber {
    /// Exact label value.
    #[must_use]
    pub const fn label(&self) -> &Rational {
        &self.label
    }

    /// Unnormalized mass of this label in the joint measure.
    #[must_use]
    pub const fn marginal_mass(&self) -> &Rational {
        &self.marginal_mass
    }

    /// Conditional observation law. A zero-marginal label uses the
    /// canonical null version at the observation zero.
    #[must_use]
    pub fn observation_kernel(&self) -> KernelVersion<'_, CellWeight> {
        version(&self.marginal_mass, &self.conditional)
    }
}

/// Observation marginal on one carrier together with its posterior kernel.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ObservationFiber {
    marginal: CellWeight,
    posterior: Vec<AtomicMass>,
}

impl ObservationFiber {
    /// Constant marginal density on this carrier.
    #[must_use]
    pub const fn marginal(&self) -> &CellWeight {
        &self.marginal
    }

    /// Conditional labels, with a distinguished convention on null cells.
    #[must_use]
    pub fn label_kernel(&self) -> KernelVersion<'_, AtomicMass> {
        version(&self.marginal.weight, &self.posterior)
    }
}

/// A conditional law and whether it is determined almost everywhere on
/// this cell by the joint measure.
///
/// On measured intervals the model chooses a constant representative.
/// Zero-marginal versions are conventional.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum KernelVersion<'a, T> {
    /// The kernel on a positive-marginal cell or label.
    OnSupport(&'a [T]),
    /// A fixed probability version on a zero-marginal cell or label.
    NullMarginal(&'a [T]),
}

fn version<'a, T>(
    mass: &Rational,
    weights: &'a [T],
) -> KernelVersion<'a, T> {
    if mass.is_zero() {
        KernelVersion::NullMarginal(weights)
    } else {
        KernelVersion::OnSupport(weights)
    }
}

/// Why the finite joint model did not admit a disintegration.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum DisintegrationUnknown {
    /// The observation bounds or the label set is outside the finite model.
    UnsupportedDomain,
    /// A material bound, label, atom or weight is not a valid exact rational.
    InvalidRational,
    /// A positivity requirement on an atom or a density failed.
    NegativeMass,
    /// A fiber is not a one-observation measure.
    IncompatibleFiber,
    /// The available measure terms have no supported exact reference masses.
    UnsupportedReference(Arc<str>),
    /// A declared base lacks the checked sigma-finite Borel premise.
    SigmaFinite(Arc<str>),
    /// A fiber restriction or density lacks a finite Borel proof.
    FiberMeasurability,
    /// Measurable terms whose boundaries or weights cannot be normalized by
    /// the exact affine partition and constant density model.
    UnsupportedPartition,
    /// A finite partition, atom enumeration or syntax bound was exhausted.
    Budget,
}

/// Result of constructing both checked disintegrations of a finite joint measure.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum DisintegrationDecision {
    /// Exact marginals, two probability kernels and a recombination proof.
    Proven(Box<DisintegrationCertificate>),
    /// The supported finite model could not establish the disintegration.
    Unknown(DisintegrationUnknown),
}

/// Checked disintegrations with respect to the label and observation
/// projections. Replay verifies both pointwise density factorizations.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct DisintegrationCertificate {
    claim: FiniteJointMeasure,
    labels: Vec<LabelFiber>,
    observations: Vec<ObservationFiber>,
    null_observation: Vec<CellWeight>,
    null_label: Vec<AtomicMass>,
}

impl DisintegrationCertificate {
    /// Concrete joint measure bound to this view.
    #[must_use]
    pub const fn claim(&self) -> &FiniteJointMeasure {
        &self.claim
    }

    /// Label marginal and forward observation kernels, sorted by label.
    #[must_use]
    pub fn label_fibers(&self) -> &[LabelFiber] {
        &self.labels
    }

    /// Partitioned observation marginal and posterior label kernels.
    #[must_use]
    pub fn observation_fibers(&self) -> &[ObservationFiber] {
        &self.observations
    }

    /// Observation kernel at a specified label. Unmeasured labels use
    /// the same fixed null version as labels of zero mass.
    #[must_use]
    pub fn conditional_at(
        &self,
        label: &Rational,
    ) -> KernelVersion<'_, CellWeight> {
        self.labels
            .binary_search_by(|fiber| fiber.label.cmp(label))
            .ok()
            .map_or(
                KernelVersion::NullMarginal(&self.null_observation),
                |index| self.labels[index].observation_kernel(),
            )
    }

    /// Posterior on a specified observation. The least source label is
    /// the canonical null version outside the positive-marginal carriers.
    #[must_use]
    pub fn posterior_at(
        &self,
        observation: &Rational,
    ) -> KernelVersion<'_, AtomicMass> {
        self.observations
            .iter()
            .find(|fiber| fiber.marginal.cell.contains(observation))
            .map_or(
                KernelVersion::NullMarginal(&self.null_label),
                ObservationFiber::label_kernel,
            )
    }

    /// Joint mass, which equals the mass of either marginal.
    #[must_use]
    pub fn total_mass(&self) -> Rational {
        self.labels.iter().map(|fiber| &fiber.marginal_mass).sum()
    }

    fn derive(
        claim: FiniteJointMeasure,
        table: &Table,
    ) -> Option<Self> {
        let (null_observation, null_label) = defaults(table)?;
        let labels = table
            .labels
            .iter()
            .zip(&table.coefficients)
            .map(|(label, row)| {
                let marginal_mass = row_mass(row, &table.cells);
                let conditional = if marginal_mass.is_zero() {
                    null_observation.clone()
                } else {
                    table
                        .cells
                        .iter()
                        .zip(row)
                        .map(|(cell, value)| {
                            CellWeight {
                                cell: cell.clone(),
                                weight: value / &marginal_mass,
                            }
                        })
                        .collect()
                };
                LabelFiber {
                    label: label.clone(),
                    marginal_mass,
                    conditional,
                }
            })
            .collect();
        let observations = table
            .cells
            .iter()
            .enumerate()
            .map(|(j, cell)| {
                let marginal = table
                    .coefficients
                    .iter()
                    .map(|row| &row[j])
                    .sum::<Rational>();
                let posterior = if marginal.is_zero() {
                    null_label.clone()
                } else {
                    table
                        .labels
                        .iter()
                        .zip(&table.coefficients)
                        .map(|(label, row)| {
                            AtomicMass {
                                point: label.clone(),
                                weight: &row[j] / &marginal,
                            }
                        })
                        .collect()
                };
                ObservationFiber {
                    marginal: CellWeight {
                        cell: cell.clone(),
                        weight: marginal,
                    },
                    posterior,
                }
            })
            .collect();
        Some(Self {
            claim,
            labels,
            observations,
            null_observation,
            null_label,
        })
    }

    fn check(
        &self,
        table: &Table,
    ) -> bool {
        let Some((null_observation, null_label)) = defaults(table) else {
            return false;
        };
        if self.null_observation != null_observation
            || self.null_label != null_label
            || self.labels.len() != table.labels.len()
            || self.observations.len() != table.cells.len()
        {
            return false;
        }
        self.labels
            .iter()
            .zip(&table.labels)
            .zip(&table.coefficients)
            .all(|((fiber, label), row)| {
                fiber.label == *label
                    && fiber.marginal_mass == row_mass(row, &table.cells)
                    && if fiber.marginal_mass.is_zero() {
                        fiber.conditional == null_observation
                    } else {
                        fiber.conditional.len() == table.cells.len()
                            && fiber.conditional.iter().zip(&table.cells).zip(row).all(
                                |((weight, cell), joint)| {
                                    weight.cell == *cell
                                        && nonnegative(&weight.weight)
                                        && &fiber.marginal_mass * &weight.weight == *joint
                                },
                            )
                            && fiber
                                .conditional
                                .iter()
                                .map(CellWeight::mass)
                                .sum::<Rational>()
                                .is_one()
                    }
            })
            && self
                .observations
                .iter()
                .zip(&table.cells)
                .enumerate()
                .all(|(j, (fiber, cell))| {
                    fiber.marginal.cell == *cell
                        && fiber.marginal.weight
                            == table
                                .coefficients
                                .iter()
                                .map(|row| &row[j])
                                .sum::<Rational>()
                        && if fiber.marginal.weight.is_zero() {
                            fiber.posterior == null_label
                        } else {
                            fiber.posterior.len() == table.labels.len()
                                && fiber
                                    .posterior
                                    .iter()
                                    .zip(&table.labels)
                                    .zip(&table.coefficients)
                                    .all(|((atom, label), row)| {
                                        atom.point == *label
                                            && nonnegative(&atom.weight)
                                            && &fiber.marginal.weight * &atom.weight == row[j]
                                    })
                                && fiber
                                    .posterior
                                    .iter()
                                    .map(|atom| &atom.weight)
                                    .sum::<Rational>()
                                    .is_one()
                        }
                })
    }
}

fn defaults(table: &Table) -> Option<(Vec<CellWeight>, Vec<AtomicMass>)> {
    let observation = vec![CellWeight {
        cell: ObservationCell::Point(Rational::zero()),
        weight: Rational::one(),
    }];
    let label = vec![AtomicMass {
        point: table.labels.first()?.clone(),
        weight: Rational::one(),
    }];
    Some((observation, label))
}

fn row_mass(
    row: &[Rational],
    cells: &[ObservationCell],
) -> Rational {
    row.iter()
        .zip(cells)
        .map(|(value, cell)| value * cell.reference_mass())
        .sum()
}

fn exact(value: &Rational) -> bool {
    value.denom() > &0.into()
}

fn nonnegative(value: &Rational) -> bool {
    exact(value) && !value.is_negative()
}

impl Context {
    /// Construct both finite kernels and the common joint-density certificate.
    #[must_use]
    pub fn decide_disintegration(
        &self,
        claim: FiniteJointMeasure,
    ) -> DisintegrationDecision {
        match Table::derive(self, &claim) {
            | Ok(table) => {
                DisintegrationCertificate::derive(claim, &table).map_or(
                    DisintegrationDecision::Unknown(DisintegrationUnknown::UnsupportedDomain),
                    |proof| DisintegrationDecision::Proven(Box::new(proof)),
                )
            },
            | Err(reason) => DisintegrationDecision::Unknown(reason),
        }
    }

    /// Replay the measured partition and check both pointwise recombinations.
    #[must_use]
    pub fn check_disintegration(
        &self,
        claim: &FiniteJointMeasure,
        proof: &DisintegrationCertificate,
    ) -> bool {
        claim == &proof.claim && Table::derive(self, claim).is_ok_and(|table| proof.check(&table))
    }
}
