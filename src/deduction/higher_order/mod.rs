//! A typed natural-deduction kernel with bounded proof search.

mod pattern;
mod real;
mod search;
mod syntax;
mod terms;
mod verifier;

pub use search::SearchResult;
pub use search::UnknownReason;
pub(crate) use syntax::Binary;
pub(crate) use syntax::Binder;
pub use syntax::CheckError;
pub use syntax::Goal;
pub use syntax::Limits;
pub use syntax::Sort;
pub(crate) use syntax::Structure;
pub use syntax::Term;
pub use syntax::Theory;
pub use verifier::Certificate;
pub use verifier::Support;
pub use verifier::check;
pub use verifier::check_with_support;

/// Search for a certificate using the engine's equality graph as a guide.
///
/// # Errors
/// Reports an ill-typed goal. Exhaustion produces an `Unknown` result.
pub fn prove(
    theory: &Theory,
    goal: &Goal,
    limits: Limits,
) -> Result<SearchResult, CheckError> {
    search::discover(
        theory,
        goal,
        limits,
        crate::graph::higher_order::equivalence_classes,
    )
}
