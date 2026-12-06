//! Lexically scoped measure assumptions. Every variant specifies a positive
//! Borel measure on the real coordinate space under its name.

use std::sync::Arc;

use num_traits::Signed;

use super::super::Rational;

/// A premise authorizing use of a named real Borel measure.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum MeasureContract {
    /// A positive Borel measure admitting a countable finite-measure cover.
    SigmaFiniteBorel(Arc<str>),
    /// A positive Borel measure with total mass at most `bound`.
    MassAtMost {
        /// The lexical measure identity.
        name: Arc<str>,
        /// A nonnegative exact mass bound.
        bound: Rational,
    },
    /// A positive Borel measure satisfying `mu(E)<=density*Lebesgue(E)`
    /// for every Borel set. Such a measure is sigma-finite and non-atomic.
    LebesgueDominated {
        /// The lexical measure identity.
        name: Arc<str>,
        /// A nonnegative exact domination constant.
        density: Rational,
    },
}

impl MeasureContract {
    /// Exact lexical name of the measure being constrained.
    #[must_use]
    pub fn name(&self) -> &str {
        match self {
            | Self::SigmaFiniteBorel(name)
            | Self::MassAtMost { name, .. }
            | Self::LebesgueDominated { name, .. } => name,
        }
    }

    pub(in super::super) fn valid(&self) -> bool {
        match self {
            | Self::SigmaFiniteBorel(_) => true,
            | Self::MassAtMost { bound, .. } | Self::LebesgueDominated { density: bound, .. } => {
                bound.denom() > &0.into() && !bound.is_negative()
            },
        }
    }

    pub(in super::super) fn implies(
        &self,
        other: &Self,
    ) -> bool {
        if self.name() != other.name() || !self.valid() || !other.valid() {
            return false;
        }
        match (self, other) {
            | (_, Self::SigmaFiniteBorel(_)) => true,
            | (Self::MassAtMost { bound: lhs, .. }, Self::MassAtMost { bound: rhs, .. })
            | (
                Self::LebesgueDominated { density: lhs, .. },
                Self::LebesgueDominated { density: rhs, .. },
            ) => lhs <= rhs,
            | _ => false,
        }
    }
}
