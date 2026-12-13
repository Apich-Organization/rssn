//! Reduction modulo the image of the summand's shifted difference.
//!
//! Write `Q` for a common denominator of the n-ratios, `P_j = Q N_j/D_j`,
//! `A/B` for the k-ratio, and `+` for a forward shift in k. The desired
//! certificate `U/(BQ)` satisfies exactly
//!
//! ```text
//!   L(U) = a U⁺ − b U = Σ p_j B b P_j,
//!   a = AQ/g,  b = (BQ)⁺/g,  g = gcd(AQ, (BQ)⁺).
//! ```
//!
//! Except at one possible resonance, the leading degrees of `L(k^m)` are
//! consecutive. Stream these images in descending degree, subtracting their
//! pivot multiples from *all* right-hand sides. Carry the preimages along
//! to recover U. The single exceptional image becomes an additional column
//! in the residual system. Thus only J+1 (or J+2) columns are ever stored,
//! even in the presence of a kernel. The width is independent of deg U.
//!
//! The indicial equation is computed over Q(n) before specialization. In
//! particular a degree depending on n cannot turn into a spurious resonance
//! just because we substituted a positive integer for n.

use std::collections::BTreeMap;
use std::time::Instant;

use num_rational::BigRational;
use num_traits::One;
use num_traits::ToPrimitive;
use num_traits::Zero;

use super::BiPoly;
use super::Exact;
use super::FIRST_SAMPLE;
use super::MAX_CERTIFICATE_DEGREE;
use super::Problem;
use super::QPoly;
use super::SAMPLE_STAGES;
use super::SummationCertificate;
use super::assemble;
use super::exact_to_certificate;
use super::expired;
use super::product;
use super::quotient_of;
use super::rat;
use super::solve_system;
use super::univariate;
use crate::rules::poly::galois::taylor_shift;

/// Exact multivariate long division with lex order (n, k). A negative
/// answer just retains the denominator. No evaluation at finitely many n
/// can by itself justify dropping a factor.
fn divides(
    divisor: &BiPoly,
    dividend: &BiPoly,
) -> Option<bool> {
    let (dn, dk, dc) = divisor.terms.last()?;
    let mut rest: BTreeMap<_, _> = dividend
        .terms
        .iter()
        .map(|(n, k, c)| ((*n, *k), c.clone()))
        .collect();
    while let Some(((n, k), lead)) = rest.pop_last() {
        if lead.is_zero() {
            continue;
        }
        let (Some(sn), Some(sk)) = (n.checked_sub(*dn), k.checked_sub(*dk)) else {
            return Some(false);
        };
        let scale = lead / dc;
        for (i, j, c) in divisor.terms.iter().rev().skip(1) {
            let key = (i.checked_add(sn)?, j.checked_add(sk)?);
            *rest.entry(key).or_default() -= c * &scale;
        }
    }
    Some(true)
}

/// Nested factorial denominators usually form a divisibility chain.
/// Use one maximal representative per chain. Scalars in Q(n) are units.
fn denominator_set(
    problem: &Problem,
    order: usize,
) -> Option<Vec<usize>> {
    let mut kept = Vec::new();
    for (i, denominator) in problem.dens.get(..order)?.iter().enumerate().rev() {
        if denominator.is_zero() {
            return None;
        }
        if denominator.k_degree() != 0
            && !kept.iter().any(|&j: &usize| {
                problem
                    .dens
                    .get(j.saturating_sub(1))
                    .is_some_and(|other| divides(denominator, other) == Some(true))
            })
        {
            kept.push(i.checked_add(1)?);
        }
    }
    kept.reverse();
    Some(kept)
}

fn coefficient(
    polynomial: &BiPoly,
    k_degree: usize,
) -> Option<QPoly> {
    let mut result = Vec::new();
    for (n, k, c) in &polynomial.terms {
        if usize::try_from(*k).ok()? == k_degree {
            result.resize(usize::try_from(*n).ok()?, BigRational::zero());
            result.push(c.clone());
        }
    }
    Some(result)
}

struct Plan {
    order: usize,
    q_set: Vec<usize>,
    degree: usize,
    leading_cancel: bool,
    resonance: Option<usize>,
}

impl Plan {
    fn new(
        problem: &Problem,
        order: usize,
    ) -> Option<Self> {
        if problem.a.is_zero() || problem.b.is_zero() {
            return None;
        }
        let q_set = denominator_set(problem, order)?;
        let q_degree = q_set.iter().try_fold(0_usize, |acc, &i| {
            acc.checked_add(problem.dens.get(i.checked_sub(1)?)?.k_degree())
        })?;
        let mut max_p = q_degree;
        for (num, den) in problem.nums.get(..order)?.iter().zip(&problem.dens) {
            if num.is_zero() {
                return None;
            }
            max_p = max_p.max(
                q_degree
                    .checked_sub(den.k_degree())?
                    .checked_add(num.k_degree())?,
            );
        }
        let da = problem.a.k_degree();
        let db = problem.b.k_degree();
        let lead = coefficient(&problem.a, da)?;
        let leading_cancel = da == db && lead == coefficient(&problem.b, db)?;
        // Before gcd cancellation, the largest possible RHS degree is
        // max_p + 2 db + deg Q; subtract max(da,db) + deg Q on the left.
        // A negative bound still allows a relation with U = 0.
        let regular = max_p
            .checked_add(db.checked_mul(2)?)?
            .checked_add(usize::from(leading_cancel))?
            .saturating_sub(da.max(db));
        // At equal leading coefficients l, the next coefficient divided
        // by lc(Q) is (m - db - deg Q) l + A_{d-1} - B_{d-1}.
        let resonance = if leading_cancel {
            let correction = if let Some(sub) = db.checked_sub(1) {
                univariate::sub(
                    &coefficient(&problem.b, sub)?,
                    &coefficient(&problem.a, sub)?,
                )
            } else {
                Vec::new()
            };
            let (quotient, rest) = univariate::divrem(&correction, &lead)?;
            if rest.is_empty() && quotient.len() <= 1 {
                let value = rat(i64::try_from(db.checked_add(q_degree)?).ok()?)
                    + quotient.first().cloned().unwrap_or_default();
                value
                    .is_integer()
                    .then(|| value.to_integer().to_usize())
                    .flatten()
            } else {
                None
            }
        } else {
            None
        };
        let degree = regular
            .max(resonance.unwrap_or(0))
            .min(MAX_CERTIFICATE_DEGREE);
        Some(Self {
            order,
            q_set,
            degree,
            leading_cancel,
            resonance,
        })
    }
}

/// Evaluation must preserve the degree of every shift and denominator.
fn specialize(
    polynomial: &BiPoly,
    n: &BigRational,
) -> Option<QPoly> {
    let result = polynomial.at_n(n);
    (result.len().checked_sub(1)? == polynomial.k_degree()).then_some(result)
}

/// One column invariant: `remainder = initial - L(preimage)`.
struct Column {
    remainder: QPoly,
    preimage: QPoly,
}

impl Column {
    fn cancel(
        &mut self,
        image: &QPoly,
        m: usize,
    ) -> Option<()> {
        let pivot = image.len().checked_sub(1)?;
        let Some(entry) = self.remainder.get(pivot).filter(|v| !v.is_zero()) else {
            return Some(());
        };
        let scale = entry / image.last()?;
        for (value, coefficient) in self.remainder.iter_mut().zip(image) {
            if !coefficient.is_zero() {
                *value -= coefficient * &scale;
            }
        }
        *self.preimage.get_mut(m)? += scale;
        Some(())
    }
}

/// Divide an exact multiple of k+1 in place, by synthetic division at -1.
fn descend(poly: &mut QPoly) -> Option<()> {
    let mut carry = poly.pop()?;
    for value in poly.iter_mut().rev() {
        *value -= &carry;
        std::mem::swap(&mut carry, value);
    }
    carry.is_zero().then_some(())
}

/// Discard an unlucky rank drop. Full column rank at even one regular
/// specialization rules out a relation of this order and shape over Q(n).
enum Sample {
    FullRank,
    Solution {
        free: Vec<usize>,
        vector: Vec<BigRational>,
    },
}

fn residual_relation(
    mut columns: Vec<Column>,
    order: usize,
) -> Option<Sample> {
    // Put P_J last so it is free whenever normalization p_J=1 is possible.
    let last = columns.len().checked_sub(1)?;
    columns.swap(order, last);
    let height = columns.iter().map(|column| column.remainder.len()).max()?;
    let mut rows = Vec::new();
    for i in 0..height {
        let mut row: Vec<_> = columns
            .iter()
            .map(|column| column.remainder.get(i).cloned().unwrap_or_default())
            .collect();
        if row.iter().any(|v| !v.is_zero()) {
            row.push(BigRational::zero());
            rows.push(row);
        }
    }
    let system = solve_system(rows, columns.len())?;
    if system.free.is_empty() {
        return Some(Sample::FullRank);
    }
    if system.free.last() != Some(&last) {
        return None;
    }
    let mut vector = system.solution(Some((last, BigRational::one())));
    let mut certificate = vec![BigRational::zero(); columns.first()?.preimage.len()];
    for (weight, column) in vector.iter().zip(columns) {
        if !weight.is_zero() {
            for (slot, value) in certificate.iter_mut().zip(&column.preimage) {
                if !value.is_zero() {
                    *slot += weight * value;
                }
            }
        }
    }
    vector.swap(order, last);
    vector.truncate(order.checked_add(1)?);
    vector.extend(certificate);
    Some(Sample::Solution {
        free: system.free,
        vector,
    })
}

fn sample(
    plan: &Plan,
    problem: &Problem,
    n: &BigRational,
    deadline: Option<Instant>,
) -> Option<Sample> {
    if expired(deadline) {
        return None;
    }
    let a = specialize(&problem.a, n)?;
    let b = specialize(&problem.b, n)?;
    let dens = problem
        .dens
        .get(..plan.order)?
        .iter()
        .map(|d| specialize(d, n))
        .collect::<Option<Vec<_>>>()?;
    let q = product(
        plan.q_set
            .iter()
            .map(|&i| dens.get(i.checked_sub(1)?).cloned())
            .collect::<Option<Vec<_>>>()?,
    );
    let upper = univariate::mul(&a, &q);
    let lower = taylor_shift(&univariate::mul(&b, &q), &BigRational::one());
    let g = univariate::gcd(&upper, &lower);
    let mut upper = quotient_of(&upper, &g)?;
    let lower = quotient_of(&lower, &g)?;
    let common = univariate::mul(&b, &lower);
    let new_column = |p: QPoly| {
        Column {
            remainder: univariate::mul(&common, &p),
            preimage: vec![BigRational::zero(); plan.degree.saturating_add(1)],
        }
    };
    let mut columns = vec![new_column(q.clone())];
    for (numerator, denominator) in problem.nums.get(..plan.order)?.iter().zip(&dens) {
        let num = specialize(numerator, n)?;
        columns.push(new_column(univariate::mul(
            &num,
            &quotient_of(&q, denominator)?,
        )));
    }

    let base_len = upper
        .len()
        .max(lower.len())
        .checked_sub(usize::from(plan.leading_cancel))?;
    // Grow a(k)(k+1)^M once. Subsequent images need only a synthetic
    // division and a shifted subtraction, with no dense basis retained.
    for _ in 0..plan.degree {
        let mut carry = BigRational::zero();
        for coefficient in &mut upper {
            let next = coefficient.clone();
            *coefficient += carry;
            carry = next;
        }
        upper.push(carry);
    }
    for m in (0..=plan.degree).rev() {
        if expired(deadline) {
            return None;
        }
        let mut image = upper.clone();
        image.resize(
            image.len().max(lower.len().checked_add(m)?),
            BigRational::zero(),
        );
        for (value, coefficient) in image.iter_mut().skip(m).zip(&lower) {
            *value -= coefficient;
        }
        while image.last().is_some_and(Zero::is_zero) {
            image.pop();
        }
        if plan.resonance == Some(m) {
            let mut preimage = vec![BigRational::zero(); plan.degree.checked_add(1)?];
            *preimage.get_mut(m)? = BigRational::one();
            columns.push(Column {
                remainder: image.into_iter().map(|v| -v).collect(),
                preimage,
            });
        } else {
            if image.len() != base_len.checked_add(m)? || image.is_empty() {
                return None;
            }
            for column in &mut columns {
                column.cancel(&image, m)?;
            }
        }
        if m > 0 {
            descend(&mut upper)?;
        }
    }
    residual_relation(columns, plan.order)
}

/// Keep the generic pivot profile: the shortest free list, and among ties
/// the lexicographically latest free columns. Specialization cannot increase
/// the rank of any column prefix.
fn reconstruct(
    problem: &Problem,
    plan: &Plan,
    deadline: Option<Instant>,
) -> Option<(Exact, SummationCertificate)> {
    let mut xs = Vec::new();
    let mut vectors = Vec::new();
    let mut profile: Option<Vec<usize>> = None;
    let mut next = 0_i64;
    for stage in SAMPLE_STAGES {
        if expired(deadline) {
            return None;
        }
        let count = usize::try_from(stage.checked_sub(next)?).ok()?;
        let evaluate = |index: usize| {
            let n = rat(FIRST_SAMPLE
                .checked_add(next)?
                .checked_add(i64::try_from(index).ok()?)?);
            Some((n.clone(), sample(plan, problem, &n, deadline)?))
        };
        // Most unsuccessful orders require one specialization only.
        let samples = if next == 0 {
            let probe = evaluate(0_usize);
            if matches!(probe, Some((_, Sample::FullRank))) {
                return None;
            }
            let rest = crate::kernels::par::map_indexed(count.checked_sub(1)?, 4, |index| {
                evaluate(index.checked_add(1)?)
            });
            std::iter::once(probe).chain(rest).collect()
        } else {
            crate::kernels::par::map_indexed(count, 4, evaluate)
        };
        for (n, result) in samples.into_iter().flatten() {
            let Sample::Solution { free, vector } = result else {
                return None;
            };
            if let Some(previous) = &profile {
                if previous.len() < free.len() || (previous.len() == free.len() && previous > &free)
                {
                    continue;
                }
                if previous != &free {
                    xs.clear();
                    vectors.clear();
                }
            }
            profile = Some(free);
            xs.push(n);
            vectors.push(vector);
        }
        next = stage;
        if expired(deadline) {
            return None;
        }
        if let Some(found) = assemble(&xs, &vectors, plan.order, &plan.q_set, deadline)
            && let Some(certificate) = exact_to_certificate(&found, problem, deadline)
        {
            return Some((found, certificate));
        }
    }
    None
}

pub(super) fn exact_search(
    problem: &Problem,
    first: usize,
    last: usize,
    deadline: Option<Instant>,
) -> Option<(Exact, SummationCertificate)> {
    for order in first..=last.min(problem.nums.len()) {
        if expired(deadline) {
            return None;
        }
        if let Some(plan) = Plan::new(problem, order)
            && let Some(found) = reconstruct(problem, &plan, deadline)
        {
            return Some(found);
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rules::calculus::zeilberger::zeilberger_certify_ratios;

    #[test]
    fn specialization_does_not_create_an_indicial_root() {
        // For binomial(n,k)^2, r = 2n+6, not an integer constant.
        let a = BiPoly::from_terms([(1, 0, rat(1)), (0, 1, rat(-1))]);
        let b = BiPoly::from_terms([(0, 1, rat(1)), (0, 0, rat(1))]);
        let num = BiPoly::from_terms([(1, 0, rat(1)), (0, 0, rat(1))]);
        let den = a.add(&BiPoly::one());
        let problem = Problem {
            a: a.mul(&a),
            b: b.mul(&b),
            nums: vec![num.mul(&num)],
            dens: vec![den.mul(&den)],
        };
        let Some(plan) = Plan::new(&problem, 1) else {
            panic!("expected a regular shift plan");
        };
        assert_eq!(plan.resonance, None);
        assert_eq!(plan.degree, 5);
        assert!(sample(&plan, &problem, &rat(-1), None).is_none());
        assert!(sample(&plan, &problem, &rat(23), Some(Instant::now())).is_none());
    }

    #[test]
    fn high_degree_polynomial_summand_has_a_nonunique_certificate() {
        // F = k^50+1, A = F(k+1), B = F(k), Q = 1. The reduced
        // difference operator is Delta, with resonance m=0. Free p0=0,
        // p1=1 forces Delta(U)=F so U has degree 51.
        let f = BiPoly::from_terms([(0, 50, rat(1)), (0, 0, rat(1))]);
        let Some(certificate) =
            zeilberger_certify_ratios(f.shift_k(1), f, vec![BiPoly::one()], vec![BiPoly::one()], 1)
        else {
            panic!("expected a polynomial antidifference");
        };
        assert_eq!(certificate.verify(), Ok(()));
        let SummationCertificate::ZeilbergerTelescoping { certificate_num, .. } = certificate
        else {
            panic!("wrong certificate kind");
        };
        assert_eq!(certificate_num.k_degree(), 51);
    }

    #[test]
    fn specialize_around_a_vanishing_denominator() {
        // A common content factor in the n-ratio kills the first sample.
        let content = BiPoly::from_terms([(1, 0, rat(1)), (0, 0, rat(-FIRST_SAMPLE))]);
        let a = BiPoly::from_terms([(1, 0, rat(1)), (0, 1, rat(-1))]);
        let b = BiPoly::from_terms([(0, 1, rat(1)), (0, 0, rat(1))]);
        let num = BiPoly::from_terms([(1, 0, rat(1)), (0, 0, rat(1))]);
        let den = a.add(&BiPoly::one());
        let Some(certificate) =
            zeilberger_certify_ratios(a, b, vec![num.mul(&content)], vec![den.mul(&content)], 1)
        else {
            panic!("a bad first specialization must not exclude Pascal's recurrence");
        };
        assert_eq!(certificate.verify(), Ok(()));
    }
}
