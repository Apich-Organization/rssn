//! A typed natural-deduction kernel with bounded proof search.

mod pattern;
mod polynomial;
mod quadratic;
mod real;
mod search;
mod syntax;
mod terms;
mod verifier;

pub use polynomial::PolynomialIdentity;
pub(crate) use quadratic::quadratic_comparison;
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
pub(crate) use terms::checked_normal_form;
pub(crate) use terms::scoped_sort;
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
    Ok(
        match search::discover(
            theory,
            goal,
            limits,
            crate::graph::higher_order::explain_classes,
            check,
        )? {
            | Ok((proof, ())) => SearchResult::Proven(proof),
            | Err(reason) => SearchResult::Unknown(reason),
        },
    )
}

/// Produce source dependencies during the mandatory independent replay.
pub(crate) fn prove_with_support(
    theory: &Theory,
    goal: &Goal,
    limits: Limits,
) -> Result<search::CheckedSearch<Support>, CheckError> {
    search::discover(
        theory,
        goal,
        limits,
        crate::graph::higher_order::explain_classes,
        check_with_support,
    )
}
