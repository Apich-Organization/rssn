//! Search for a localized radical identity. Interleave ordinary ideal
//! membership for p and a Rabinowitsch refutation for the constant 1 in
//! `<f_i, 1-y_0 p, 1-y_j g_j>`. The latter can discharge multiplicities and
//! strict guards. Substituting formal reciprocals and clearing denominators
//! produces a certificate entirely in the original terms.

mod macaulay;
mod squares;

use std::sync::Arc;

use num_traits::One;

use super::super::polynomial::Monomial;
use super::super::polynomial::Polynomial;
use super::super::polynomial::PolynomialIdentity;
use super::super::polynomial::Ring;
use super::super::polynomial::charge;
use super::super::polynomial::coefficient;
use super::super::terms::Work;
use super::Attempt;
use super::Certificate;
use super::Check;
use super::CheckError;
use super::Fact;
use super::Proof;
use super::Search;
use super::Sort;
use super::Term;
use crate::deduction::Rational;
use macaulay::Space;

struct Problem {
    ring: Ring,
    generators: Vec<Polynomial>,
    equations: Vec<Proof>,
    // Index zero denotes the target, followed by the strict guards.
    differences: Vec<Term>,
    guards: Vec<Proof>,
}

fn difference(
    a: &Term,
    b: &Term,
) -> Term {
    a.clone()
        .add_real(Term::Real(-Rational::one()).multiply_real(b.clone()))
}

impl Search<'_> {
    pub(super) fn ideal(
        &mut self,
        goal: &Term,
        facts: &[Fact],
        depth: usize,
    ) -> Attempt {
        let Term::Equal(left, right) = goal else {
            return Ok(None);
        };
        let kernel = &mut self.kernel;
        if kernel.types.of(left, &mut kernel.work, depth)? != Sort::Real {
            return Ok(None);
        }
        let work = &mut kernel.work;
        let mut ring = Ring::default();
        let target = ring.difference(left, right, work, depth)?;
        if target.0.is_empty() {
            return Ok(Some(Arc::new(Certificate::Polynomial(Arc::new(
                PolynomialIdentity {
                    conclusion: goal.clone(),
                    power: 1,
                    guards: Vec::new(),
                    squares: Vec::new(),
                    cofactors: Vec::new(),
                },
            )))));
        }
        let mut problem = Problem {
            ring,
            generators: Vec::new(),
            equations: Vec::new(),
            differences: vec![difference(left, right)],
            guards: Vec::new(),
        };
        let mut denominators = vec![target];
        let mut nonlinear = false;
        let mut inequalities = Vec::new();
        for fact in facts {
            match &fact.term {
                | Term::Equal(a, b) if kernel.types.of(a, work, depth)? == Sort::Real => {
                    let poly = problem.ring.difference(a, b, work, depth)?;
                    if let Some((head, _)) = poly.0.last_key_value() {
                        nonlinear |= head.degree() > 1;
                        problem.generators.push(poly);
                        problem.equations.push(Arc::clone(&fact.evidence));
                    }
                },
                | Term::LessEqual(a, b) => {
                    let poly = problem.ring.difference(a, b, work, depth)?;
                    inequalities.push((poly, &fact.evidence));
                },
                | Term::Less(a, b) => {
                    let poly = problem.ring.difference(a, b, work, depth)?;
                    if poly.0.is_empty() {
                        return Ok(Some(Arc::new(Certificate::Polynomial(Arc::new(
                            PolynomialIdentity {
                                conclusion: goal.clone(),
                                power: 1,
                                guards: vec![(1, Arc::clone(&fact.evidence))],
                                squares: Vec::new(),
                                cofactors: Vec::new(),
                            },
                        )))));
                    }
                    if poly.0.len() == 1 && poly.0.contains_key(&Monomial::default()) {
                        continue;
                    }
                    denominators.push(poly);
                    problem.differences.push(difference(a, b));
                    problem.guards.push(Arc::clone(&fact.evidence));
                },
                | _ => {},
            }
        }
        problem.solve(goal, &denominators, &inequalities, nonlinear, work, depth)
    }
}

impl Problem {
    fn solve(
        &mut self,
        goal: &Term,
        denominators: &[Polynomial],
        inequalities: &[(Polynomial, &Proof)],
        mut nonlinear: bool,
        work: &mut Work,
        depth: usize,
    ) -> Attempt {
        let target = &denominators[0];
        let degree = target
            .0
            .last_key_value()
            .ok_or(CheckError::Rule)?
            .0
            .degree()
            .max(1);
        let mut direct = Space::new(target.clone(), &self.generators, work)?;
        if let Some(solution) = direct.advance(degree, &self.generators, work)? {
            return self.certificate(goal, solution, false, work).map(Some);
        }
        if nonlinear && let Some(proof) = self.cancel_guard(goal, denominators, work)? {
            return Ok(Some(proof));
        }
        let original = self.equations.len();
        if nonlinear || !inequalities.is_empty() {
            self.extract_squares(inequalities, work, depth)?;
        }
        let count = self.equations.len();
        if count == 0 {
            return Ok(None);
        }
        if count != original {
            // A new component equation can touch columns visited before
            // it was known. Rebuild the incident-row index for this system.
            direct = Space::new(target.clone(), &self.generators, work)?;
            if let Some(solution) = direct.advance(degree, &self.generators, work)? {
                return self.certificate(goal, solution, false, work).map(Some);
            }
            nonlinear |= self.generators[original..]
                .iter()
                .any(|poly| poly.0.last_key_value().is_some_and(|(m, _)| m.degree() > 1));
        }
        // An affine ideal has a linear echelon basis. In a consistent
        // affine system a polynomial of degree D in the ideal has a
        // representation in degree D. No unbounded prolongation is needed.
        if !nonlinear && self.guards.is_empty() {
            return Ok(None);
        }
        if self.has_free_face(denominators, work)? {
            return Ok(None);
        }
        for (index, denominator) in denominators.iter().enumerate() {
            let inverse = Monomial::variable(
                self.ring
                    .atoms
                    .len()
                    .checked_add(index)
                    .ok_or(CheckError::Budget)?,
            );
            let mut constraint = Polynomial::one();
            constraint.add_multiple(&-Rational::one(), &inverse, denominator, work)?;
            self.generators.push(constraint);
        }
        let mut localized = Space::new(Polynomial::one(), &self.generators, work)?;
        loop {
            let next = direct
                .next_degree()
                .into_iter()
                .chain(localized.next_degree())
                .min();
            let Some(degree) = next else {
                return Ok(None);
            };
            if let Some(solution) = direct.advance(degree, &self.generators[..count], work)? {
                return self.certificate(goal, solution, false, work).map(Some);
            }
            if let Some(solution) = localized.advance(degree, &self.generators, work)? {
                return self.certificate(goal, solution, true, work).map(Some);
            }
        }
    }
}

impl Problem {
    // A coordinate subspace on which all equation rows vanish but every
    // denominator survives disproves localized membership. The product of
    // the surviving polynomials is nonzero over Q. This only rules out this
    // search strategy, since atoms may have additional logical constraints.
    fn has_free_face(
        &self,
        denominators: &[Polynomial],
        work: &mut Work,
    ) -> Check<bool> {
        let mut live = vec![false; self.ring.atoms.len()];
        for poly in denominators {
            let Some((term, _)) = poly.0.first_key_value() else {
                return Ok(false);
            };
            charge(work, term.degree())?;
            for &variable in term.variables() {
                live[variable] = true;
            }
        }
        for poly in &self.generators {
            for term in poly.0.keys() {
                charge(work, term.degree().saturating_add(1))?;
                if term.variables().iter().all(|&id| live[id]) {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    // Test a one-row localization before constructing inverse variables.
    // The full identity (including its constant multiplier) is replayed.
    fn cancel_guard(
        &self,
        goal: &Term,
        denominators: &[Polynomial],
        work: &mut Work,
    ) -> Attempt {
        let target = &denominators[0];
        let (lead, value) = target.0.last_key_value().ok_or(CheckError::Rule)?;
        for (guard, proof) in denominators.iter().skip(1).zip(&self.guards) {
            let (factor, scale) = guard.0.last_key_value().ok_or(CheckError::Rule)?;
            let mut product = None;
            for (generator, equation) in self.generators.iter().zip(&self.equations) {
                let (head, scalar) = generator.0.last_key_value().ok_or(CheckError::Rule)?;
                charge(work, head.degree().saturating_add(1))?;
                if head.quotient(lead).as_ref() != Some(factor) {
                    continue;
                }
                if product.is_none() {
                    product = Some(target.multiply(guard, work)?);
                }
                let multiplier = value * scale / scalar;
                let mut expected = Polynomial::default();
                expected.add_multiple(&multiplier, &Monomial::default(), generator, work)?;
                if product.as_ref().is_some_and(|p| p.0 == expected.0) {
                    return Ok(Some(Arc::new(Certificate::Polynomial(Arc::new(
                        PolynomialIdentity {
                            conclusion: goal.clone(),
                            power: 1,
                            guards: vec![(1, Arc::clone(proof))],
                            squares: Vec::new(),
                            cofactors: vec![(Term::Real(multiplier), Arc::clone(equation))],
                        },
                    )))));
                }
            }
        }
        Ok(None)
    }

    fn certificate(
        &self,
        goal: &Term,
        mut solution: Vec<Polynomial>,
        localized: bool,
        work: &mut Work,
    ) -> Check<Proof> {
        solution.truncate(self.equations.len());
        let mut powers = vec![0_u32; self.differences.len()];
        powers[0] = 1;
        if localized {
            // q_i may contain inverse variables. Find one common denominator
            // over just the original equation rows. Inverse rows vanish
            // identically after the reciprocal substitution.
            for poly in &solution {
                for mono in poly.0.keys() {
                    let (_, exponents) = self.split(mono, work)?;
                    for (max, exponent) in powers.iter_mut().zip(exponents) {
                        *max = (*max).max(exponent);
                    }
                }
            }
        }
        let guards = self
            .guards
            .iter()
            .zip(powers.iter().skip(1))
            .filter(|(_, exponent)| **exponent != 0)
            .map(|(proof, exponent)| (*exponent, Arc::clone(proof)))
            .collect();
        let mut cofactors = Vec::new();
        for (poly, proof) in solution.into_iter().zip(&self.equations) {
            if poly.0.is_empty() {
                continue;
            }
            let mut terms = Vec::new();
            for (mono, scalar) in poly.0 {
                let (mut factors, exponents) = self.split(&mono, work)?;
                if localized {
                    for ((difference, total), used) in
                        self.differences.iter().zip(&powers).zip(exponents)
                    {
                        let count = total.checked_sub(used).ok_or(CheckError::Rule)? as usize;
                        charge(work, count)?;
                        factors.extend(std::iter::repeat_n(difference.clone(), count));
                    }
                }
                if !scalar.is_one() || factors.is_empty() {
                    factors.push(Term::Real(scalar));
                }
                terms.push(combine(&factors, Term::multiply_real)?);
            }
            cofactors.push((combine(&terms, Term::add_real)?, Arc::clone(proof)));
        }
        Ok(Arc::new(Certificate::Polynomial(Arc::new(
            PolynomialIdentity {
                conclusion: goal.clone(),
                power: powers[0],
                guards,
                squares: Vec::new(),
                cofactors,
            },
        ))))
    }

    fn split(
        &self,
        mono: &Monomial,
        work: &mut Work,
    ) -> Check<(Vec<Term>, Vec<u32>)> {
        charge(work, mono.degree().saturating_add(self.differences.len()))?;
        let mut factors = Vec::new();
        let mut exponents = vec![0_u32; self.differences.len()];
        for &variable in mono.variables() {
            if let Some(atom) = self.ring.atoms.get(variable) {
                factors.push(atom.clone());
            } else {
                let index = variable
                    .checked_sub(self.ring.atoms.len())
                    .ok_or(CheckError::Rule)?;
                let exponent = exponents.get_mut(index).ok_or(CheckError::Rule)?;
                *exponent = exponent.checked_add(1).ok_or(CheckError::Budget)?;
            }
        }
        Ok((factors, exponents))
    }
}

fn combine(
    terms: &[Term],
    op: fn(Term, Term) -> Term,
) -> Check<Term> {
    match terms {
        | [] => Err(CheckError::Rule),
        | [term] => Ok(term.clone()),
        | _ => {
            let (left, right) = terms.split_at(terms.len() / 2);
            Ok(op(combine(left, op)?, combine(right, op)?))
        },
    }
}
