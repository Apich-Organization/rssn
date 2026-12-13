//! Convert a proposed Gram decomposition into checked generator equations.
//!
//! Suppose `F ≤ 0` or `F = 0` and `F = Σ w_i h_i²` with positive rational
//! weights. For each i, `h_i² + Σ_{j≠i} (w_j/w_i) h_j² = F/w_i` proves
//! `h_i = 0`. For an equality we may also decompose -F. The matrix solver
//! stays outside the verifier. All it supplies is candidate coefficients.

use std::sync::Arc;

use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

use super::Certificate;
use super::Check;
use super::CheckError;
use super::Polynomial;
use super::PolynomialIdentity;
use super::Problem;
use super::Proof;
use super::Rational;
use super::Term;
use super::Work;
use super::charge;
use super::coefficient;
use super::combine;
use crate::deduction::MPoly;
use crate::deduction::PolySignWitness;
use crate::deduction::poly_sign::try_sparse_sos;

fn lift(
    poly: &Polynomial,
    work: &mut Work,
) -> Check<Option<(Rational, MPoly)>> {
    let Some((head, scalar)) = poly.0.last_key_value() else {
        return Ok(None);
    };
    if head.degree() < 2 || !head.degree().is_multiple_of(2) {
        return Ok(None);
    }
    // A square's leading monomial must itself be a square, since positive
    // weighted leading coefficients cannot cancel in a graded order.
    if !head
        .variables()
        .chunk_by(|a, b| a == b)
        .all(|run| run.len().is_multiple_of(2))
    {
        return Ok(None);
    }
    let sign = scalar.signum();
    let width = poly.0.len();
    let estimate = width.saturating_pow(3);
    if estimate > work.steps {
        // Preserve the alternative ideal search in this branch.
        return Ok(None);
    }
    charge(work, estimate)?;
    let mut lifted = MPoly::zero();
    for (m, value) in &poly.0 {
        charge(work, m.degree())?;
        let mut powers = Vec::new();
        for group in m.variables().chunk_by(|x, y| x == y) {
            let var = u32::try_from(group[0]).map_err(|_| CheckError::Budget)?;
            let exponent = u32::try_from(group.len()).map_err(|_| CheckError::Budget)?;
            powers.push((var, exponent));
        }
        lifted = lifted.add(&MPoly::monomial(powers, &sign * value));
    }
    Ok(Some((sign, lifted)))
}

fn render(
    poly: &MPoly,
    atoms: &[Term],
    work: &mut Work,
) -> Check<Term> {
    let mut terms = Vec::new();
    for (monomial, scalar) in poly.terms() {
        let mut factors = Vec::new();
        for &(var, exponent) in monomial {
            charge(work, exponent as usize)?;
            let atom = atoms.get(var as usize).ok_or(CheckError::Rule)?;
            factors.extend(std::iter::repeat_n(atom.clone(), exponent as usize));
        }
        coefficient(work, scalar)?;
        if !scalar.is_one() || factors.is_empty() {
            factors.push(Term::Real(scalar.clone()));
        }
        terms.push(combine(&factors, Term::multiply_real)?);
    }
    combine(&terms, Term::add_real)
}

impl Problem {
    pub(super) fn extract_squares(
        &mut self,
        inequalities: &[(Polynomial, &Proof)],
        work: &mut Work,
        depth: usize,
    ) -> Check<()> {
        let equations = self
            .generators
            .iter()
            .zip(&self.equations)
            .map(|(p, proof)| (p, proof, true));
        let ordered = inequalities.iter().map(|(p, proof)| (p, *proof, false));
        let mut derived = Vec::new();
        for (poly, proof, equation) in equations.chain(ordered) {
            let Some((sign, lifted)) = lift(poly, work)? else {
                continue;
            };
            if !equation && sign.is_negative() {
                continue;
            }
            let Some(PolySignWitness::Sos { constant, terms }) = try_sparse_sos(&lifted) else {
                continue;
            };
            if constant.is_negative() || terms.iter().any(|(w, _)| !w.is_positive()) {
                continue;
            }
            let mut components = Vec::new();
            if constant.is_positive() {
                components.push((constant, Term::Real(Rational::one())));
            }
            for (weight, basis) in terms {
                components.push((weight, render(&basis, &self.ring.atoms, work)?));
            }
            for (index, (weight, basis)) in components.iter().enumerate() {
                let mut squares = Vec::new();
                for (other, (value, term)) in components.iter().enumerate() {
                    if index != other {
                        let ratio = value / weight;
                        coefficient(work, &ratio)?;
                        squares.push((ratio, term.clone()));
                    }
                }
                let zero = Term::Real(Rational::zero());
                let generator = self.ring.difference(basis, &zero, work, depth)?;
                if generator.0.is_empty() {
                    continue;
                }
                let identity = PolynomialIdentity {
                    conclusion: basis.clone().equal(zero),
                    power: 2,
                    guards: Vec::new(),
                    squares,
                    cofactors: vec![(Term::Real(&sign / weight), Arc::clone(proof))],
                };
                derived.push((
                    generator,
                    Arc::new(Certificate::Polynomial(Arc::new(identity))),
                ));
            }
        }
        for (poly, proof) in derived {
            self.generators.push(poly);
            self.equations.push(proof);
        }
        Ok(())
    }
}
