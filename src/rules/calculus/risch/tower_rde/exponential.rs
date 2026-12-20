//! Rational RDEs in an exponential t over a differential tower.
//!
//! First constrain the two Laurent edges by projecting an affine family
//! onto necessary conditions for logarithmic derivatives. Then solve for
//! the polynomial numerator from both ends, deferring resonant modes. This avoids
//! building a coupled differential system with one unknown per mode.
//! Failure here never proves nonintegrability. The outer solver checks
//! every candidate against the original equation.

use std::collections::BTreeMap;

use num_traits::ToPrimitive;

use super::super::CheckedSearch;
use super::Coeff;
use super::Elem;
use super::Kind;
use super::MAX_DEGREE;
use super::Q;
use super::Tower;
use super::as_fraction;
use super::normal_denominator;
use super::poly;
use super::rational_rde;
use super::solve_level;
use super::spend;

type Polynomial = Vec<Elem>;

pub(super) fn rational(
    a: &Elem,
    b: &Elem,
    level: usize,
    tower: &Tower,
    budget: &mut usize,
) -> Option<Elem> {
    // The sparse recurrence already covers a pair of Laurent
    // polynomials. Avoid repeating its edge analysis on a failed solve.
    let ordinary_poles = |v: &Elem| {
        let (_, den) = v.parts()?;
        Some(!poly::is_zero(den.split_last()?.1))
    };
    if !ordinary_poles(a)? && !ordinary_poles(b)? {
        return None;
    }
    let (rate, offset) = tower.monomial(level);
    if !offset.is_zero() {
        return None;
    }
    let low = edge_bound(a, b, &rate.neg(), false, level, tower, budget)?;
    let origin = low.bound.max(0);
    let high = edge_bound(a, b, &rate, true, level, tower, budget)?;
    let special = [Elem::zero(), Elem::one()];
    let normal = normal_denominator(a, b, level, tower, budget, &special)?;
    let degree = poly::degree(&normal)?.checked_add(usize::try_from(origin).ok()?)?;
    let limit = usize::try_from(i64::try_from(degree).ok()?.checked_add(high.bound)?).ok()?;
    if degree > MAX_DEGREE || limit > MAX_DEGREE {
        return None;
    }
    // y=P/q, so DP + (a - Dq/q)P = q*b.
    let q = Elem::ratio(level, normal, vec![Elem::one()])?.mul(&Elem::gen_at(level).pow_i(origin)?);
    let inverse = q.inv()?;
    let slope = a.sub(&q.deriv(tower).mul(&inverse)).embed(level);
    let rhs = b.mul(&q).embed(level);
    let (g, h) = slope.parts()?;
    let (num, den) = rhs.parts()?;
    // In reduced form g/h, any polynomial solution requires den | h.
    let target = poly::mul(num, &poly::exact_div(h, den)?);
    let equation = Equation {
        g,
        h,
        rate,
        level,
        tower,
    };
    let low_barrier = low.resonance.and_then(|v| origin.checked_sub(v));
    let high_barrier = high
        .resonance
        .and_then(|v| i64::try_from(degree).ok()?.checked_add(v));
    let numerator = equation.peel(target, limit, low_barrier, high_barrier, budget)?;
    Some(numerator.mul(&inverse))
}

struct Equation<'a> {
    g: &'a [Elem],
    h: &'a [Elem],
    rate: Elem,
    level: usize,
    tower: &'a Tower,
}

impl Equation<'_> {
    /// For H DP + G P = T consider the outermost coefficient at
    /// either end. Putting c at index j changes T at j+k by
    ///
    /// `H_k (Dc + j*rate*c) + G_k c`.
    ///
    /// If `H_k` vanishes this is purely algebraic. Otherwise it gives a
    /// lower-field RDE. Defer a possible homogeneous resonance, since
    /// choosing an arbitrary particular solution may lose a needed
    /// constant. The opposite edge often determines the remaining modes.
    fn peel(
        &self,
        mut target: Polynomial,
        mut upper: usize,
        low_barrier: Option<i64>,
        high_barrier: Option<i64>,
        budget: &mut usize,
    ) -> Option<Elem> {
        let first = 0;
        let last = self.g.len().max(self.h.len()).checked_sub(1)?;
        let mut lower = 0;
        let mut answer = vec![Elem::zero(); upper.checked_add(1)?];
        while !target.is_empty() {
            spend(budget)?;
            if target.iter().any(Coeff::exceeds_size_limit)
                || poly::degree(&target)? > upper.checked_add(last)?
                || target.iter().take(lower).any(|v| !v.is_zero())
            {
                return None;
            }
            let low_open = low_barrier != Some(i64::try_from(lower).ok()?);
            let high_open = high_barrier != Some(i64::try_from(upper).ok()?);
            let cheap_low = self.h.first()?.is_zero();
            let final_mode = lower == upper;
            if self.h.len() > 1 && (final_mode || (!low_open && !high_open)) {
                let block = self.resonant_block(target.get(lower..)?, lower, upper)?;
                for (slot, c) in answer.get_mut(lower..)?.iter_mut().zip(block) {
                    *slot = c;
                }
                break;
            }
            let (index, edge) = if final_mode {
                (lower, last)
            } else if high_open && (!low_open || !cheap_low) {
                let j = upper;
                upper = upper.checked_sub(1)?;
                (j, last)
            } else if low_open {
                let j = lower;
                lower = lower.checked_add(1)?;
                (j, first)
            } else {
                return None;
            };
            let weight = self.rate.mul(&Elem::from_q(&Q::from_integer(index.into())));
            let row = index.checked_add(edge)?;
            let value = target.get(row).cloned().unwrap_or_else(Elem::zero);
            let c = self.mode(edge, &value, &weight, budget)?;
            let derivative = c.deriv(self.tower).add(&weight.mul(&c));
            let correction = poly::add(&poly::scale(self.h, &derivative), &poly::scale(self.g, &c));
            target.resize(
                target.len().max(index.checked_add(correction.len())?),
                Elem::zero(),
            );
            for (slot, delta) in target.get_mut(index..)?.iter_mut().zip(correction) {
                *slot = slot.sub(&delta);
            }
            target = poly::trim(target);
            *answer.get_mut(index)? = c;
            if final_mode && !target.is_empty() {
                return None;
            }
        }
        Elem::ratio(self.level, answer, vec![Elem::one()])
    }

    fn mode(
        &self,
        edge: usize,
        value: &Elem,
        weight: &Elem,
        budget: &mut usize,
    ) -> Option<Elem> {
        if value.is_zero() {
            return Some(Elem::zero());
        }
        let g = self.g.get(edge).cloned().unwrap_or_else(Elem::zero);
        let Some(h) = self.h.get(edge).filter(|c| !c.is_zero()) else {
            return Some(value.mul(&g.inv()?));
        };
        let inverse = h.inv()?;
        solve_level(
            &weight.add(&g.mul(&inverse)),
            &value.mul(&inverse),
            self.level.checked_sub(1)?,
            self.tower,
            budget,
        )
    }

    /// Two resonant edges can trap a whole block t^lower * U.
    /// After shifting by t^lower, the terms with DU and lower*rate*U
    /// vanish modulo H. If deg U < deg H, the unique residue determines
    /// every trapped coefficient at once, without any local series.
    fn resonant_block(
        &self,
        shifted: &[Elem],
        lower: usize,
        upper: usize,
    ) -> Option<Polynomial> {
        let width = upper.checked_sub(lower)?;
        if width >= poly::degree(self.h)? {
            return None;
        }
        let residue = poly::divrem(shifted, self.h)?.1;
        let inverse = poly::inverse_mod(self.g, self.h)?;
        let block = poly::divrem(&poly::mul(&residue, &inverse), self.h)?.1;
        if poly::degree(&block).is_some_and(|d| d > width) {
            return None;
        }
        let shift = self.rate.mul(&Elem::from_q(&Q::from_integer(lower.into())));
        let derivative = poly::add(
            &poly::derivative_x(&block, self.level, self.tower),
            &poly::scale(&block, &shift),
        );
        let applied = poly::add(&poly::mul(self.h, &derivative), &poly::mul(self.g, &block));
        poly::is_zero(&poly::sub(&applied, shifted)).then_some(block)
    }
}

struct EdgeBound {
    bound: i64,
    resonance: Option<i64>,
}

/// Pole coordinate t at infinity and 1/t at the origin. If a has a
/// pole, a*y dominates. Otherwise a solution extending past b must
/// have a leading coefficient c with `-Dc/c = a_edge + n*rate`.
fn edge_bound(
    a: &Elem,
    b: &Elem,
    rate: &Elem,
    infinity: bool,
    level: usize,
    tower: &Tower,
    budget: &mut usize,
) -> Option<EdgeBound> {
    let index = |p: &[Elem]| {
        if infinity {
            poly::degree(p)
        } else {
            p.iter().position(|v| !v.is_zero())
        }
    };
    let edge = |value: &Elem| {
        let (num, den) = value.parts()?;
        let i = index(num)?;
        let j = index(den)?;
        let degree = i64::try_from(i).ok()?.checked_sub(i64::try_from(j).ok()?)?;
        let leading = num.get(i)?.mul(&den.get(j)?.inv()?);
        Some((
            if infinity {
                degree
            } else {
                degree.checked_neg()?
            },
            leading,
        ))
    };
    let (degree, leading) = edge(a)?;
    let bound = edge(b)?.0;
    if degree > 0 {
        return Some(EdgeBound {
            bound: bound.checked_sub(degree)?,
            resonance: None,
        });
    }
    let constant = if degree == 0 {
        leading
    } else {
        Elem::zero()
    };
    let extra = resonance(&constant, rate, level, tower, budget)?;
    Some(EdgeBound {
        bound: extra.map_or(bound, |n| n.max(bound)),
        resonance: extra,
    })
}

/// Rows are homogeneous in `[1, n, d_1, ...]`, where `d_i` are unknown
/// degrees in lower exponential generators. Pivot from the right so
/// column 1 becomes a pivot precisely when n is fixed. Missing trailing
/// columns are zero, including degrees introduced on later descent.
#[derive(Default)]
struct Constraints(BTreeMap<usize, Vec<Q>>);

impl Constraints {
    fn insert(
        &mut self,
        mut row: Vec<Q>,
    ) -> Option<()> {
        while let Some(pivot) = row.iter().rposition(|v| !v.is_zero()) {
            let coefficient = row.get(pivot)?.clone();
            if let Some(basis) = self.0.get(&pivot) {
                row = poly::sub(&row, &poly::scale(basis, &coefficient));
            } else {
                self.0.insert(pivot, poly::scale(&row, &coefficient.inv()?));
                break;
            }
        }
        Some(())
    }

    /// Enforce equality over Q, not over the lower function field.
    fn vanish(
        &mut self,
        row: &[Elem],
        budget: &mut usize,
    ) -> Option<()> {
        let level = row.iter().map(Elem::depth).max()?;
        if level == 0 {
            return self.insert(row.iter().map(Coeff::as_q).collect::<Option<_>>()?);
        }
        let (_, columns) = clear(row, level)?;
        self.coefficients(&columns, 0, budget)
    }

    fn coefficients(
        &mut self,
        columns: &[Polynomial],
        skip: usize,
        budget: &mut usize,
    ) -> Option<()> {
        for index in skip..columns.iter().map(Vec::len).max()? {
            spend(budget)?;
            self.vanish(&coefficient(columns, index), budget)?;
            if self.0.contains_key(&0) || self.0.contains_key(&1) {
                break;
            }
        }
        Some(())
    }
}

fn coefficient(
    columns: &[Polynomial],
    index: usize,
) -> Vec<Elem> {
    columns
        .iter()
        .map(|p| p.get(index).cloned().unwrap_or_else(Elem::zero))
        .collect()
}

fn clear(
    row: &[Elem],
    level: usize,
) -> Option<(Polynomial, Vec<Polynomial>)> {
    let values: Vec<_> = row.iter().map(|v| v.embed(level)).collect();
    let mut h = vec![Elem::one()];
    for value in &values {
        let (_, den) = value.parts()?;
        let common = poly::checked_gcd(&h, den)?;
        h = poly::mul(&h, &poly::exact_div(den, &common)?);
        if poly::degree(&h)? > MAX_DEGREE {
            return None;
        }
    }
    let mut columns = Vec::with_capacity(row.len());
    for value in &values {
        let (num, den) = value.parts()?;
        columns.push(poly::mul(num, &poly::exact_div(&h, den)?));
    }
    Some((h, columns))
}

/// Outer None is undetermined. Some(None) excludes integer resonances.
/// Some(Some(n)) is an upper-bound candidate, not an existence proof.
pub(super) fn resonance(
    a: &Elem,
    rate: &Elem,
    level: usize,
    tower: &Tower,
    budget: &mut usize,
) -> CheckedSearch<i64> {
    if level == 2 {
        return rational_rde::logarithmic_resonance(
            &as_fraction(a)?,
            &as_fraction(rate)?,
            MAX_DEGREE,
        )
        .ok();
    }
    let mut family = vec![a.clone(), rate.clone()];
    let mut constraints = Constraints::default();
    for depth in (1..level).rev() {
        spend(budget)?;
        let (h, columns) = clear(&family, depth)?;
        let tangent = tower.kind(depth) == Kind::Tangent;
        // A logarithmic derivative has at most simple normal poles
        // and no special poles. Hence H*Dlog is divisible by gcd(H,DH).
        let divisor = poly::checked_gcd(&h, &poly::derivative_x(&h, depth, tower))?;
        if divisor.len() > 1 {
            let remainders = columns
                .iter()
                .map(|p| Some(poly::divrem(p, &divisor)?.1))
                .collect::<Option<Vec<_>>>()?;
            constraints.coefficients(&remainders, 0, budget)?;
        }
        // At infinity Dlog is proper in x, bounded for primitive
        // and exponential layers, and at most linear for a tangent.
        let skip = if depth == 1 {
            0
        } else if tangent {
            2
        } else {
            1
        };
        let quotients = columns
            .iter()
            .map(|p| Some(poly::divrem(p, &h)?.0))
            .collect::<Option<Vec<_>>>()?;
        constraints.coefficients(&quotients, skip, budget)?;
        if constraints.0.contains_key(&0) {
            return Some(None);
        }
        if let Some(row) = constraints.0.get(&1) {
            let n = row.first()?.neg();
            return if n.is_integer() {
                Some(Some(n.to_integer().to_i64()?))
            } else {
                Some(None)
            };
        }
        if tangent {
            // The constant term can also depend on the subleading
            // coefficient of the logarithm's argument.
            return None;
        }
        family = coefficient(&quotients, 0);
        if tower.kind(depth) == Kind::Exp {
            // Dlog(c*u^d + ...) = Dlog(c) + d*Du/u + O(1/u).
            family.push(tower.monomial(depth).0.neg());
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::super::MAX_STEPS;
    use super::super::solve;
    use super::*;
    use crate::rules::calculus::risch::alg;

    #[test]
    fn nested_exponential_modes_meet_at_a_hidden_constant() {
        let mut tower = Tower::with_variable();
        tower.push(Kind::Exp, Elem::one(), Elem::zero());
        let u = Elem::gen_at(2);
        tower.push(Kind::Exp, u, Elem::zero());
        let t = Elem::gen_at(3);
        let one = Elem::one();
        // u=exp(x), t=exp(u), s=exp(1/(1+t)).
        // The middle coefficient of y is invisible at both edges of
        // Dy + (Ds/s)y. Its value is fixed by the internal rows.
        let rate = t.add(&one).inv().unwrap().deriv(&tower);
        let y = t.inv().unwrap().add(&one).add(&t.pow_i(3).unwrap());
        for primitive in [y.clone(), y.mul(&t.add(&one).add(&one).inv().unwrap())] {
            let b = primitive.deriv(&tower).add(&rate.mul(&primitive));
            let mut budget = MAX_STEPS;
            let found = rational(&rate, &b, 3, &tower, &mut budget).unwrap();
            assert!(found.sub(&primitive).is_zero());
        }
        // T=H also has residue zero. Its nonzero quotient must fail
        // the full shifted differential identity for the zero block.
        let mut budget = MAX_STEPS;
        assert!(rational(&rate, &one.embed(3), 3, &tower, &mut budget).is_none());
        let b = y.deriv(&tower).add(&rate.mul(&y));
        tower.push(Kind::Exp, rate, Elem::zero());
        let s = Elem::gen_at(4);
        let answer = alg::integrate(&s.mul(&b), &tower).unwrap();
        assert!(answer.logs.is_empty());
        assert!(answer.rational.sub(&s.mul(&y)).is_zero());
    }

    #[test]
    fn edge_projection_tracks_lower_exponential_degrees() {
        let mut tower = Tower::with_variable();
        tower.push(Kind::Exp, Elem::one(), Elem::zero());
        let x = Elem::gen_at(1);
        let u = Elem::gen_at(2);
        let rate = x.add(&x);
        tower.push(Kind::Exp, rate.clone(), Elem::zero());
        let t = Elem::gen_at(3);
        // t=exp(x^2). The homogeneous solution u/t contributes a
        // lower-field degree invisible to a single rational-base check.
        let a = rate.sub(&Elem::one()).add(&t);
        let found = solve(&a, &u.embed(3), 3, &tower).unwrap();
        assert!(found.sub(&u.mul(&t.inv().unwrap())).is_zero());
    }

    #[test]
    fn projection_distinguishes_multiple_and_special_poles() {
        let mut tower = Tower::with_variable();
        tower.push(Kind::Exp, Elem::one(), Elem::zero());
        let u = Elem::gen_at(2);
        let one = Elem::one();
        let mut budget = MAX_STEPS;
        for rate in [u.inv().unwrap(), u.add(&one).inv().unwrap().deriv(&tower)] {
            let slope = one.sub(&rate.add(&rate));
            assert_eq!(
                resonance(&slope, &rate, 3, &tower, &mut budget),
                Some(Some(2))
            );
            assert_eq!(
                resonance(&rate, &rate.add(&rate), 3, &tower, &mut budget),
                Some(None)
            );
        }
        // The lower exponential already has rate 1, so it can absorb
        // arbitrary integral shifts of an identical upper rate.
        assert_eq!(resonance(&one, &one, 3, &tower, &mut budget), None);
    }
}
