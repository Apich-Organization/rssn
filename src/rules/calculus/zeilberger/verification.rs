//! Exact verification by deterministic projection into Q[k].
//!
//! Cross multiplication gives polynomials in n with coefficients in Q[k].
//! If their n-degrees are at most d, agreement at d+1 distinct integers
//! is a proof over Q[n,k]. No divisions are performed after evaluation:
//! a zero of a denominator at one specialization is just another point of
//! the polynomial identity. This avoids forming large bivariate products
//! or relying on exponent saturation in intermediate multiplications.
//!
//! The shift data must also describe a single summand: `R_0=1`,
//! R_{`j+1}(n,k)=R_j(n,k)R_1(n+j,k)`, and the elementary shifts commute.

use std::time::Instant;

use num_rational::BigRational;
use num_traits::One;
use num_traits::Zero;

use super::BiPoly;
use super::QPoly;
use super::expired;
use super::rat;
use super::univariate;
use crate::rules::poly::galois::taylor_shift;

pub(super) struct Identity<'a> {
    pub(super) a: &'a BiPoly,
    pub(super) b: &'a BiPoly,
    pub(super) ratios: &'a [(BiPoly, BiPoly)],
    pub(super) p: &'a [QPoly],
    pub(super) num: &'a BiPoly,
    pub(super) den: &'a BiPoly,
}

fn degree(polynomial: &BiPoly) -> usize {
    polynomial.terms.last().map_or(0, |term| term.0 as usize)
}

fn shift(poly: &QPoly) -> QPoly {
    taylor_shift(poly, &BigRational::one())
}

fn triple(
    left: &QPoly,
    middle: &QPoly,
    right: &QPoly,
) -> QPoly {
    univariate::mul(&univariate::mul(left, middle), right)
}

impl Identity<'_> {
    /// Upper bound for all three types of identities after clearing denominators.
    fn degree_bound(&self) -> Option<usize> {
        let q = self
            .ratios
            .iter()
            .try_fold(0_usize, |sum, (_, d)| sum.checked_add(degree(d)))?;
        let mut lhs = 0;
        for (c, (n, d)) in self.p.iter().zip(self.ratios) {
            let term = q
                .checked_sub(degree(d))?
                .checked_add(degree(n))?
                .checked_add(c.len().saturating_sub(1))?;
            lhs = lhs.max(term);
        }
        let left = lhs
            .checked_add(degree(self.b))?
            .checked_add(degree(self.den).checked_mul(2)?)?;
        let right = q
            .checked_add(degree(self.a).max(degree(self.b)))?
            .checked_add(degree(self.num))?
            .checked_add(degree(self.den))?;
        let mut bound = left.max(right);
        if let Some((n1, d1)) = self.ratios.get(1) {
            bound = bound.max(
                degree(n1)
                    .checked_add(degree(d1))?
                    .checked_add(degree(self.a))?
                    .checked_add(degree(self.b))?,
            );
            for ((nj, dj), (next_n, next_d)) in
                self.ratios.iter().skip(1).zip(self.ratios.iter().skip(2))
            {
                let left = degree(nj)
                    .checked_add(degree(n1))?
                    .checked_add(degree(next_d))?;
                let right = degree(dj)
                    .checked_add(degree(d1))?
                    .checked_add(degree(next_n))?;
                bound = bound.max(left).max(right);
            }
        }
        Some(bound)
    }

    fn verify_at(
        &self,
        n: &BigRational,
    ) -> Result<(), &'static str> {
        let a = self.a.at_n(n);
        let b = self.b.at_n(n);
        let ratios: Vec<_> = self
            .ratios
            .iter()
            .map(|(num, den)| (num.at_n(n), den.at_n(n)))
            .collect();
        if let Some((n1, d1)) = ratios.get(1) {
            let next_n = n + BigRational::one();
            let lhs = univariate::mul(
                &univariate::mul(&shift(n1), &a),
                &univariate::mul(d1, &self.b.at_n(&next_n)),
            );
            let rhs = univariate::mul(
                &univariate::mul(&shift(d1), &b),
                &univariate::mul(n1, &self.a.at_n(&next_n)),
            );
            if lhs != rhs {
                return Err("Zeilberger n- and k-shift ratios do not commute");
            }
            let (base_n, base_d) = self.ratios.get(1).ok_or("missing first n-ratio")?;
            for (j, ((nj, dj), (next_n, next_d))) in
                ratios.iter().zip(ratios.iter().skip(1)).enumerate().skip(1)
            {
                let index = i64::try_from(j).map_err(|_| "Zeilberger shift exceeds i64")?;
                let at = n + rat(index);
                if triple(nj, &base_n.at_n(&at), next_d) != triple(dj, &base_d.at_n(&at), next_n) {
                    return Err("Zeilberger n-ratios are inconsistent across shifts");
                }
            }
        }

        let mut lhs_num = Vec::new();
        let mut lhs_den = vec![BigRational::one()];
        for (c, (num, den)) in self.p.iter().zip(ratios) {
            let term = univariate::mul(&num, &[univariate::eval(c, n)]);
            lhs_num = univariate::add(
                &univariate::mul(&lhs_num, &den),
                &univariate::mul(&term, &lhs_den),
            );
            lhs_den = univariate::mul(&lhs_den, &den);
        }
        let num = self.num.at_n(n);
        let den = self.den.at_n(n);
        let shifted_den = shift(&den);
        let rhs_num = univariate::sub(
            &triple(&shift(&num), &a, &den),
            &triple(&num, &b, &shifted_den),
        );
        let rhs_den = triple(&shifted_den, &b, &den);
        if univariate::mul(&lhs_num, &rhs_den) != univariate::mul(&rhs_num, &lhs_den) {
            return Err("Zeilberger exact rational telescoping identity failed");
        }
        Ok(())
    }

    pub(super) fn verify(
        &self,
        deadline: Option<Instant>,
    ) -> Result<(), String> {
        if self.p.is_empty() || self.ratios.len() != self.p.len() {
            return Err(
                "Zeilberger recurrence and n_ratios lengths must match and be non-empty".to_owned(),
            );
        }
        if self.p.last().is_none_or(|c| c.iter().all(Zero::is_zero)) {
            return Err(
                "Zeilberger leading recurrence coefficient c_J(n) cannot be zero".to_owned(),
            );
        }
        if self.b.is_zero() || self.den.is_zero() || self.ratios.iter().any(|(_, d)| d.is_zero()) {
            return Err("Zeilberger shift and certificate denominators must be nonzero".to_owned());
        }
        if self.a.is_zero() || self.ratios.iter().any(|(n, _)| n.is_zero()) {
            return Err("Zeilberger shift ratios must be nonzero".to_owned());
        }
        if self.ratios.first().is_none_or(|(n, d)| n != d) {
            return Err("Zeilberger zero shift must equal one".to_owned());
        }
        let count = self
            .degree_bound()
            .and_then(|d| d.checked_add(1))
            .ok_or("Zeilberger verification degree overflow")?;
        // Schedule bounded batches, preserving order of any failure. The
        // points 0,1,-1,2,-2,... keep integer coefficients small.
        for start in (0..count).step_by(32) {
            let len = count.saturating_sub(start).min(32);
            crate::kernels::par::try_map_indexed(len, 8, |index| {
                if expired(deadline) {
                    return Err("Zeilberger verification interrupted");
                }
                let point = start.saturating_add(index);
                let magnitude = i64::try_from(point.div_ceil(2))
                    .map_err(|_| "Zeilberger verification point exceeds i64")?;
                let n = if point.is_multiple_of(2) {
                    -magnitude
                } else {
                    magnitude
                };
                self.verify_at(&rat(n))
            })?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rules::calculus::zeilberger::verify_zeilberger_telescoping;

    #[test]
    fn ratios_must_be_realizable_by_one_summand() {
        // The linear identity is zero on both sides, but n and k
        // shifts cannot commute for K=n and R_1=1.
        let unit = BiPoly::one();
        let n = BiPoly::from_terms([(1, 0, rat(1))]);
        let two = unit.add(&unit);
        let ratio = (unit.clone(), unit.clone());
        assert!(
            verify_zeilberger_telescoping(
                &n,
                &unit,
                &[ratio.clone(), ratio.clone()],
                &[vec![rat(-1)], vec![rat(1)]],
                &BiPoly::zero(),
                &unit
            )
            .is_err()
        );
        assert!(
            verify_zeilberger_telescoping(
                &unit,
                &unit,
                &[ratio.clone(), ratio, (two, unit.clone())],
                &[vec![rat(-2)], vec![], vec![rat(1)]],
                &BiPoly::zero(),
                &unit
            )
            .is_err()
        );
    }

    #[test]
    fn verification_needs_one_more_point_than_the_degree() {
        // Residual n^3 - n vanishes at 0,1,-1. The fourth point is decisive.
        let unit = BiPoly::one();
        let ratio = (unit.clone(), unit.clone());
        assert!(
            verify_zeilberger_telescoping(
                &unit,
                &unit,
                &[ratio.clone(), ratio],
                &[vec![rat(-1), rat(-1), rat(0), rat(1)], vec![rat(1)]],
                &BiPoly::zero(),
                &unit
            )
            .is_err()
        );
    }
}
