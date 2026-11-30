use super::Session;
use super::Term;

pub use crate::rules::calculus::abelian::AbelianIntegrability;
pub use crate::rules::calculus::abelian::AbelianReductionError;

/// The exact identity F = D(G) + R returned by Abelian reduction.
#[derive(Clone, Debug)]
pub struct AbelianReduction<'s> {
    /// The rational expression G in the same differential field.
    pub primitive: Term<'s>,
    /// The reduced remainder R.
    pub remainder: Term<'s>,
    /// The integrability conclusion certified by R.
    pub integrability: AbelianIntegrability,
}

impl Session {
    /// Reduces a symbolic integrand for the derivation defined by
    /// `D(z) = 1`, `D(t) = y`, `D(y) = q'(t)/2` and `y^2 = q(t)`.
    ///
    /// Supply three distinct symbols and a square-free rational polynomial
    /// `q(t)` of degree at least three. The integrand can be polynomial in
    /// `z` with rational expressions in `t` and `y` as coefficients.
    ///
    /// The returned terms satisfy `F = D(G) + R` exactly. A zero remainder
    /// decides in-field integrability. Some nonzero remainders also certify
    /// that any antiderivative needs a non-elementary extension.
    ///
    /// # Errors
    /// Returns [`AbelianReductionError`] for unsupported input, an exceeded
    /// resource budget, cancellation, or a failed exact consistency check.
    pub fn reduce_abelian<'s>(
        &'s self,
        integrand: Term<'s>,
        z: Term<'s>,
        t: Term<'s>,
        y: Term<'s>,
        q: Term<'s>,
    ) -> Result<AbelianReduction<'s>, AbelianReductionError> {
        if [integrand, z, t, y, q]
            .iter()
            .any(|term| !std::ptr::eq(term.session, self))
        {
            return Err(AbelianReductionError::ForeignTerm);
        }
        let mut inner = self.inner.borrow_mut();
        let (primitive, remainder, integrability) = crate::rules::calculus::abelian::reduce_term(
            &mut inner.graph,
            integrand.node,
            z.node,
            t.node,
            y.node,
            q.node,
        )?;
        Ok(AbelianReduction {
            primitive: self.term(primitive),
            remainder: self.term(remainder),
            integrability,
        })
    }
}
