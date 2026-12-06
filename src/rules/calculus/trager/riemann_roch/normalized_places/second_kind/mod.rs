//! Certified reduction and elementary decisions for algebraic differentials.
//!
//! High poles of an exact term have order one above its primitive's pole.
//! Logarithmic differentials have only simple poles. Thus all possible
//! high-pole cancellation is a complete finite Riemann–Roch linear problem.
//! After cancellation the remaining differential has at most simple poles.
//! If it is nonzero and has zero residues, it is holomorphic and cannot
//! have an elementary primitive by Liouville's theorem.

mod field;
mod polar;
#[cfg(test)]
mod tests;

use super::super::super::reduction::Budget;
use super::super::rational;
use super::Curve;
use super::Element;
use super::LocalBudget;
use super::Q;
use super::Stop;
use super::checkpoint;

pub(in super::super::super) use field::FieldProof;
use polar::Candidate;
pub(in super::super::super) use polar::Conflict;
use polar::PoleTable;
use polar::Problem;

/// The exact split `f = D(g) + h` with `h dx` having at most simple poles.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super::super) struct Reduction {
    primitive: Element,
    residual: Element,
    residues: bool,
}

impl Reduction {
    /// A primitive of the exact part, up to a constant in the function field.
    pub(in super::super::super) const fn primitive(&self) -> &Element {
        &self.primitive
    }

    /// The remaining `d x` coefficient.
    pub(in super::super::super) const fn residual(&self) -> &Element {
        &self.residual
    }

    /// Whether the remainder has any nonzero residue.
    pub(in super::super::super) const fn has_residues(&self) -> bool {
        self.residues
    }

    /// Independently checks the derivative identity, no higher poles, and
    /// the residue flag across all normalized finite and infinity places.
    pub(in super::super::super) fn check(
        &self,
        curve: &Curve,
        input: &Element,
        local: LocalBudget,
    ) -> Result<bool, Stop> {
        checkpoint()?;
        let extension = curve.extension();
        let derivative = extension
            .derivative(&self.primitive)
            .ok_or(Stop::Arithmetic)?;
        let reconstructed = extension
            .add(&derivative, &self.residual)
            .ok_or(Stop::Arithmetic)?;
        if reconstructed != *input {
            return Ok(false);
        }
        if self.residual.is_zero() {
            return Ok(!self.residues);
        }
        let actual = PoleTable::collect(curve, &self.residual, local)?;
        Ok(!actual.higher_poles && actual.residues == self.residues)
    }
}

/// Reduction to at most simple poles, or a proof that such reduction is
/// impossible in the supplied separable algebra.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super::super) enum PolarReduction {
    /// An exact part and the uniquely determined residual differential.
    Reduced(Reduction),
    /// The complete linear problem for the high poles has no solution.
    Inconsistent(Conflict),
}

/// Computes the high-pole reduction over the whole supplied algebra. Any
/// failure of exact arithmetic or local budgets is `Err`, without a verdict.
pub(in super::super::super) fn hermite_reduce(
    curve: &Curve,
    input: &Element,
    algebra: Budget,
    local: LocalBudget,
) -> Result<PolarReduction, Stop> {
    checkpoint()?;
    if input.is_zero() {
        return Ok(PolarReduction::Reduced(Reduction {
            primitive: Element::default(),
            residual: Element::default(),
            residues: false,
        }));
    }
    let table = PoleTable::collect(curve, input, local)?;
    let residues = table.residues;
    if !table.higher_poles {
        return Ok(PolarReduction::Reduced(Reduction {
            primitive: Element::default(),
            residual: input.clone(),
            residues,
        }));
    }
    let system = Problem::new(curve, table, algebra, local)?;
    match system.solve()? {
        | Candidate::Impossible(conflict) => Ok(PolarReduction::Inconsistent(conflict)),
        | Candidate::Particular(primitive) => {
            let extension = curve.extension();
            let derivative = extension.derivative(&primitive).ok_or(Stop::Arithmetic)?;
            let residual = extension.sub(input, &derivative).ok_or(Stop::Arithmetic)?;
            if residual.is_zero() && residues {
                return Err(Stop::Arithmetic);
            }
            Ok(PolarReduction::Reduced(Reduction {
                primitive,
                residual,
                residues,
            }))
        },
    }
}

/// A checked obstruction over the supplied whole algebra. A conclusion
/// about one analytic branch requires a separate field admission proof.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super::super) enum Obstruction {
    /// No in-field primitive cancels the higher poles.
    HigherPoles(Conflict),
    /// Removing the exact part leaves a nonzero holomorphic differential.
    Holomorphic(Reduction),
}

impl Obstruction {
    /// Checks the obstruction on the whole exact separable algebra.
    pub(in super::super::super) fn check(
        &self,
        curve: &Curve,
        input: &Element,
        algebra: Budget,
        local: LocalBudget,
    ) -> Result<bool, Stop> {
        match self {
            | Self::HigherPoles(proof) => proof.check(curve, input, algebra, local),
            | Self::Holomorphic(reduction) => {
                Ok(!reduction.residual().is_zero()
                    && !reduction.has_residues()
                    && reduction.check(curve, input, local)?)
            },
        }
    }
}

/// A negative elementary decision tied to an irreducible `Q(x)` model.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super::super) struct NonElementary {
    field: FieldProof,
    obstruction: Obstruction,
}

impl NonElementary {
    /// The checked reason for non-elementarity.
    #[allow(dead_code, reason = "obstruction certificate inspection getter")]
    pub(in super::super::super) const fn obstruction(&self) -> &Obstruction {
        &self.obstruction
    }

    /// Confirms field admission and the analytic-independent obstruction.
    pub(in super::super::super) fn check(
        &self,
        curve: &Curve,
        input: &Element,
        algebra: Budget,
        local: LocalBudget,
    ) -> Result<bool, Stop> {
        Ok(self.field.check(curve, algebra.entries)?
            && self.obstruction.check(curve, input, algebra, local)?)
    }
}

/// Why a whole-algebra obstruction did not justify a branch-level verdict.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(in super::super::super) enum ScopeUnknown {
    /// The input presents multiple components.
    Reducible,
    /// The field could not be established in the current budget or scope.
    Admission(Stop),
}

/// Complete elementary decision for zero residues in an admitted field.
/// Nonzero residues require separate logarithm processing. A separable
/// product with a whole-algebra obstruction has no branch-level verdict.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super::super) enum ElementaryDecision {
    /// Exact derivative identity. The reduction has zero remainder.
    Exact(Reduction),
    /// A checked reduction with nonzero residues remaining.
    Logarithmic(Reduction),
    /// An independently replayable non-elementarity proof in a field.
    NonElementary(NonElementary),
    /// Exact whole-algebra data without a suitable branch-level field proof.
    Unqualified {
        /// The obstruction proved for the supplied entire algebra.
        obstruction: Obstruction,
        /// Why field admission did not qualify the verdict.
        reason: ScopeUnknown,
    },
}

/// Reduces an algebraic differential and, when there are no logarithmic
/// residue directions, decides its elementary integrability in the field.
pub(in super::super::super) fn analyze(
    curve: &Curve,
    input: &Element,
    algebra: Budget,
    local: LocalBudget,
) -> Result<ElementaryDecision, Stop> {
    let obstruction = match hermite_reduce(curve, input, algebra, local)? {
        | PolarReduction::Inconsistent(proof) => Obstruction::HigherPoles(proof),
        | PolarReduction::Reduced(reduction) => {
            if reduction.residual().is_zero() {
                return Ok(ElementaryDecision::Exact(reduction));
            }
            if reduction.has_residues() {
                return Ok(ElementaryDecision::Logarithmic(reduction));
            }
            Obstruction::Holomorphic(reduction)
        },
    };
    match FieldProof::prove(curve, algebra.entries) {
        | Ok(Some(field)) => {
            Ok(ElementaryDecision::NonElementary(NonElementary {
                field,
                obstruction,
            }))
        },
        | Ok(None) => {
            Ok(ElementaryDecision::Unqualified {
                obstruction,
                reason: ScopeUnknown::Reducible,
            })
        },
        | Err(Stop::Cancelled) => Err(Stop::Cancelled),
        | Err(cause) => {
            Ok(ElementaryDecision::Unqualified {
                obstruction,
                reason: ScopeUnknown::Admission(cause),
            })
        },
    }
}
