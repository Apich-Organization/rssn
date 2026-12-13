//! Replay localized ideal membership over typed exact reals.
//!
//! For an equality with difference p, checked equalities `f_i` = 0 and
//! strictly ordered differences `g_j`, the only proof obligation is
//!
//! ```text
//! p^k product_j g_j^e_j + sum_l w_l h_l^2 = sum_i q_i f_i,     k > 0.
//! ```
//!
//! Without squares or inequalities the left vanishes only if p does.
//! With squares or non-strict inequalities, k and every `e_j` must be even,
//! each `w_l` positive, and each inequality `f_i` <= 0 must have a nonnegative
//! constant multiplier. Both sides then vanish by order. Search may introduce inverse
//! variables, but none enter this module's certificate language. Any real
//! application is an opaque indeterminate indexed by its normalized syntax.
//! A substitution of its actual value preserves every ring identity.

use std::collections::BTreeMap;
use std::collections::HashMap;
use std::collections::btree_map::Entry;
use std::sync::Arc;

use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

use super::syntax::Check;
use super::syntax::CheckError;
use super::syntax::Sort;
use super::syntax::Term;
use super::terms::Work;
use super::terms::normalize;
use super::verifier::Certificate;
use super::verifier::Kernel;
use crate::deduction::Rational;

/// An exact certificate for an equality of real terms, localized only at
/// differences whose nonvanishing is proved in the same scope.
#[derive(Clone, Debug)]
pub struct PolynomialIdentity {
    /// Real equality, with left minus right denoted by p.
    pub conclusion: Term,
    /// Positive exponent k in the identity.
    pub power: u32,
    /// Pairs (e, proof of a < b) contributing (a - b)^e to the left.
    pub guards: Vec<(u32, Arc<Certificate>)>,
    /// Positive rational weights and real terms contributing w h² to the
    /// left. Requires all exponents on the left to be even.
    pub squares: Vec<(Rational, Term)>,
    /// Pairs (q, proof of a = b) contributing q (a - b) to the right.
    /// For even exponents, a proof of a ≤ b is also accepted when q is
    /// a nonnegative constant polynomial.
    pub cofactors: Vec<(Term, Arc<Certificate>)>,
}

// Keep the degree first for a multiplicative graded order. Variable numbers
// are repeated in sorted order. The work bound pays for every occurrence.
#[derive(Clone, Debug, Default, PartialEq, Eq, PartialOrd, Ord)]
pub(super) struct Monomial(usize, Vec<usize>);

impl Monomial {
    pub(super) fn variables(&self) -> &[usize] {
        &self.1
    }

    pub(super) const fn degree(&self) -> usize {
        self.0
    }

    pub(super) fn variable(index: usize) -> Self {
        Self(1, vec![index])
    }

    pub(super) fn quotient(
        &self,
        divisor: &Self,
    ) -> Option<Self> {
        let degree = self.0.checked_sub(divisor.0)?;
        let mut factors = Vec::with_capacity(degree);
        let mut remaining = divisor.1.iter().peekable();
        for x in &self.1 {
            if remaining.peek().copied() == Some(x) {
                remaining.next();
            } else if factors.len() == degree {
                return None;
            } else {
                factors.push(*x);
            }
        }
        remaining.next().is_none().then_some(Self(degree, factors))
    }

    fn product(
        &self,
        other: &Self,
        work: &mut Work,
    ) -> Check<Self> {
        let degree = self.0.checked_add(other.0).ok_or(CheckError::Budget)?;
        charge(work, degree)?;
        let mut factors = Vec::with_capacity(degree);
        let mut right = other.1.iter().copied().peekable();
        for &x in &self.1 {
            while let Some(y) = right.next_if(|&y| y < x) {
                factors.push(y);
            }
            factors.push(x);
        }
        factors.extend(right);
        Ok(Self(degree, factors))
    }
}

pub(super) fn charge(
    work: &mut Work,
    amount: usize,
) -> Check<()> {
    work.steps = work.steps.checked_sub(amount).ok_or(CheckError::Budget)?;
    Ok(())
}

pub(super) fn coefficient(
    work: &mut Work,
    value: &Rational,
) -> Check<()> {
    let bits = value.numer().bits().max(value.denom().bits());
    charge(
        work,
        usize::try_from(bits.div_ceil(64).max(1)).map_err(|_| CheckError::Budget)?,
    )
}

#[derive(Clone, Default)]
pub(super) struct Polynomial(pub(super) BTreeMap<Monomial, Rational>);

impl Polynomial {
    pub(super) fn one() -> Self {
        Self(BTreeMap::from([(Monomial::default(), Rational::one())]))
    }

    pub(super) fn accumulate(
        &mut self,
        monomial: Monomial,
        value: Rational,
        work: &mut Work,
    ) -> Check<()> {
        coefficient(work, &value)?;
        if value.is_zero() {
            return Ok(());
        }

        match self.0.entry(monomial) {
            | Entry::Occupied(mut entry) => {
                let total = entry.get() + value;
                coefficient(work, &total)?;
                if total.is_zero() {
                    entry.remove();
                } else {
                    entry.insert(total);
                }
            },
            | Entry::Vacant(slot) => {
                slot.insert(value);
            },
        }
        Ok(())
    }

    /// Accumulate c m P. No exponent or coefficient is truncated.
    pub(super) fn add_multiple(
        &mut self,
        scalar: &Rational,
        shift: &Monomial,
        poly: &Self,
        work: &mut Work,
    ) -> Check<()> {
        for (mono, value) in &poly.0 {
            let product = shift.product(mono, work)?;
            self.accumulate(product, scalar * value, work)?;
        }
        Ok(())
    }

    pub(super) fn multiply(
        &self,
        other: &Self,
        work: &mut Work,
    ) -> Check<Self> {
        let mut out = Self::default();
        for (mono, value) in &self.0 {
            out.add_multiple(value, mono, other, work)?;
        }
        Ok(out)
    }

    fn power(
        mut self,
        mut exponent: u32,
        work: &mut Work,
    ) -> Check<Self> {
        if exponent == 0 {
            return Err(CheckError::Rule);
        }
        let mut out = Self::one();
        while exponent > 0 {
            work.spend(1)?;
            if exponent & 1 == 1 {
                out = out.multiply(&self, work)?;
            }
            exponent >>= 1;
            if exponent > 0 {
                self = self.multiply(&self, work)?;
            }
        }
        Ok(out)
    }
}

/// Variables are local to one proof obligation. Syntactically distinct terms
/// remain independent even if a candidate-producing e-graph equates them.
#[derive(Default)]
pub(super) struct Ring {
    ids: HashMap<Term, usize>,
    pub(super) atoms: Vec<Term>,
}

impl Ring {
    /// Only called on type-checked, normalized real expressions.
    fn lower(
        &mut self,
        term: &Term,
        work: &mut Work,
        depth: usize,
    ) -> Check<Polynomial> {
        let depth = work.spend(depth)?;
        let mut out = Polynomial::default();
        match term {
            | Term::AddReal(a, b) | Term::MultiplyReal(a, b) => {
                let mut first = self.lower(a, work, depth)?;
                let second = self.lower(b, work, depth)?;
                if matches!(term, Term::MultiplyReal(..)) {
                    return first.multiply(&second, work);
                }
                for (mono, value) in second.0 {
                    first.accumulate(mono, value, work)?;
                }
                Ok(first)
            },
            | Term::Real(value) => {
                coefficient(work, value)?;
                if value.denom().is_zero() {
                    return Err(CheckError::Rule);
                }
                let normalized = Rational::new(value.numer().clone(), value.denom().clone());
                out.accumulate(Monomial::default(), normalized, work)?;
                Ok(out)
            },
            | Term::Parameter(_) | Term::Constant(_) | Term::Eigen(_) | Term::Apply(..) => {
                let id = self.ids.entry(term.clone()).or_insert_with(|| {
                    let id = self.atoms.len();
                    self.atoms.push(term.clone());
                    id
                });
                out.accumulate(Monomial::variable(*id), Rational::one(), work)?;
                Ok(out)
            },
            | _ => Err(CheckError::Type),
        }
    }

    pub(super) fn difference(
        &mut self,
        a: &Term,
        b: &Term,
        work: &mut Work,
        depth: usize,
    ) -> Check<Polynomial> {
        let mut left = self.lower(a, work, depth)?;
        let right = self.lower(b, work, depth)?;
        for (m, value) in right.0 {
            left.accumulate(m, -value, work)?;
        }
        Ok(left)
    }
}

impl Kernel<'_> {
    fn real_polynomial(
        &mut self,
        term: &Term,
        ring: &mut Ring,
        depth: usize,
    ) -> Check<Polynomial> {
        if self.types.of(term, &mut self.work, depth)? != Sort::Real {
            return Err(CheckError::Type);
        }
        let term = normalize(term, &mut self.work, depth)?;
        ring.lower(&term, &mut self.work, depth)
    }

    fn polynomial_equation(
        &mut self,
        statement: &Term,
        ring: &mut Ring,
        depth: usize,
    ) -> Check<Polynomial> {
        let Term::Equal(a, b) = statement else {
            return Err(CheckError::Rule);
        };
        // Equality is polymorphic. A syntactically valid equation at a
        // different base sort must never enter the real ideal.
        if self.types.of(a, &mut self.work, depth)? != Sort::Real {
            return Err(CheckError::Type);
        }
        ring.difference(a, b, &mut self.work, depth)
    }

    pub(super) fn check_polynomial(
        &mut self,
        proof: &PolynomialIdentity,
        depth: usize,
    ) -> Check<Term> {
        self.types
            .proposition(&proof.conclusion, &mut self.work, depth)?;
        let mut ring = Ring::default();
        let conclusion = normalize(&proof.conclusion, &mut self.work, depth)?;
        let target = self.polynomial_equation(&conclusion, &mut ring, depth)?;
        let mut residual = target.power(proof.power, &mut self.work)?;
        let mut even = proof.power.is_multiple_of(2);
        for (exponent, evidence) in &proof.guards {
            even &= exponent.is_multiple_of(2);
            let statement = self.infer(evidence, depth)?;
            let Term::Less(a, b) = normalize(&statement, &mut self.work, depth)? else {
                return Err(CheckError::Rule);
            };
            let guard = ring.difference(&a, &b, &mut self.work, depth)?;
            let factor = guard.power(*exponent, &mut self.work)?;
            residual = residual.multiply(&factor, &mut self.work)?;
        }
        for (weight, term) in &proof.squares {
            coefficient(&mut self.work, weight)?;
            if !even || !weight.numer().is_positive() || !weight.denom().is_positive() {
                return Err(CheckError::Rule);
            }
            let value = self.real_polynomial(term, &mut ring, depth)?;
            let square = value.multiply(&value, &mut self.work)?;
            let weight = Rational::new(weight.numer().clone(), weight.denom().clone());
            residual.add_multiple(&weight, &Monomial::default(), &square, &mut self.work)?;
        }
        for (multiplier, evidence) in &proof.cofactors {
            let inferred = self.infer(evidence, depth)?;
            let equation = normalize(&inferred, &mut self.work, depth)?;
            let multiplier = self.real_polynomial(multiplier, &mut ring, depth)?;
            let generator = match &equation {
                | Term::LessEqual(a, b)
                    if even
                        && multiplier
                            .0
                            .iter()
                            .all(|(m, c)| m.degree() == 0 && c.is_positive()) =>
                {
                    ring.difference(a, b, &mut self.work, depth)?
                },
                | _ => self.polynomial_equation(&equation, &mut ring, depth)?,
            };
            for (monomial, scalar) in multiplier.0 {
                residual.add_multiple(&-scalar, &monomial, &generator, &mut self.work)?;
            }
        }
        if !residual.0.is_empty() {
            return Err(CheckError::Rule);
        }
        Ok(proof.conclusion.clone())
    }
}
