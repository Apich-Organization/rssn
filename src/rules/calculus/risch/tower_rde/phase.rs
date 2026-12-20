//! Coupled Risch descent for a tangent special place over a tower.
//!
//! Write the equation as (D + a) z = b in K(i). A Laurent multiplier
//! is regular at every normal place. Hermite reduction therefore removes
//! repeated normal poles without factoring over K(i). The remaining
//! equation is sparse in the generator. A nonconstant edge of a forces
//! coefficients, while a constant multiplier descends one field at a time.
//! This is constructive only. Failure never proves an obstruction.

use std::collections::BTreeMap;

use super::Coeff;
use super::Elem;
use super::Kind;
use super::MAX_DEGREE;
use super::MAX_STEPS;
use super::Q;
use super::Tower;
use super::rational_rde;

#[derive(Clone)]
struct Gaussian {
    re: Elem,
    im: Elem,
}

type Modes = BTreeMap<i64, Gaussian>;

impl Gaussian {
    fn zero() -> Self {
        Self {
            re: Elem::zero(),
            im: Elem::zero(),
        }
    }

    fn is_zero(&self) -> bool {
        self.re.is_zero() && self.im.is_zero()
    }

    fn within_budget(&self) -> bool {
        !self.re.exceeds_size_limit() && !self.im.exceeds_size_limit()
    }

    fn add(
        &self,
        rhs: &Self,
    ) -> Self {
        Self {
            re: self.re.add(&rhs.re),
            im: self.im.add(&rhs.im),
        }
    }

    fn sub(
        &self,
        rhs: &Self,
    ) -> Self {
        Self {
            re: self.re.sub(&rhs.re),
            im: self.im.sub(&rhs.im),
        }
    }

    fn mul(
        &self,
        rhs: &Self,
    ) -> Self {
        Self {
            re: self.re.mul(&rhs.re).sub(&self.im.mul(&rhs.im)),
            im: self.im.mul(&rhs.re).add(&self.re.mul(&rhs.im)),
        }
    }

    fn scale(
        &self,
        value: &Elem,
    ) -> Self {
        Self {
            re: self.re.mul(value),
            im: self.im.mul(value),
        }
    }

    fn inverse(&self) -> Option<Self> {
        let norm_inverse = self.re.mul(&self.re).add(&self.im.mul(&self.im)).inv()?;
        Some(Self {
            re: self.re.mul(&norm_inverse),
            im: self.im.neg().mul(&norm_inverse),
        })
    }

    fn deriv(
        &self,
        tower: &Tower,
    ) -> Self {
        Self {
            re: self.re.deriv(tower),
            im: self.im.deriv(tower),
        }
    }

    fn modes(
        &self,
        level: usize,
        exponential: bool,
    ) -> Option<Modes> {
        let mut result = Modes::new();
        for (k, value) in super::laurent(&self.re.embed(level))? {
            result.entry(k).or_insert_with(Self::zero).re = value;
        }
        for (k, value) in super::laurent(&self.im.embed(level))? {
            result.entry(k).or_insert_with(Self::zero).im = value;
        }
        if !exponential && result.first_key_value().is_some_and(|(&k, _)| k < 0) {
            return None;
        }
        Some(result)
    }
}

pub(in crate::rules::calculus::risch) fn solve_phase(
    phase: &Elem,
    re: &Elem,
    im: &Elem,
    level: usize,
    tower: &Tower,
) -> Option<(Elem, Elem)> {
    if phase.is_zero() {
        return Some((
            super::solve(phase, re, level, tower)?,
            super::solve(phase, im, level, tower)?,
        ));
    }
    // Constant solutions can exist even for a phase with normal poles.
    let inverse = phase.inv()?;
    if let (Some(u), Some(v)) = (im.mul(&inverse).as_q(), re.neg().mul(&inverse).as_q()) {
        let u = Elem::from_q(&u);
        let v = Elem::from_q(&v);
        if phase.mul(&v).add(re).is_zero() && phase.mul(&u).sub(im).is_zero() {
            return Some((u, v));
        }
    }
    let a = Gaussian {
        re: Elem::zero(),
        im: phase.clone(),
    };
    let b = Gaussian {
        re: re.clone(),
        im: im.clone(),
    };
    let mut budget = MAX_STEPS;
    let z = descend(&a, b, level, tower, &mut budget)?;
    let lhs = z.deriv(tower).add(&a.mul(&z));
    (lhs.re.sub(re).is_zero() && lhs.im.sub(im).is_zero()).then_some((z.re, z.im))
}

fn descend(
    a: &Gaussian,
    mut b: Gaussian,
    level: usize,
    tower: &Tower,
    budget: &mut usize,
) -> Option<Gaussian> {
    super::spend(budget)?;
    if b.is_zero() {
        return Some(Gaussian::zero());
    }
    if !a.within_budget() || !b.within_budget() {
        return None;
    }
    if level == 1 {
        let (re, im) = rational_rde::solve_rational_phase(
            &super::as_fraction(&a.re)?,
            &super::as_fraction(&a.im)?,
            &super::as_fraction(&b.re)?,
            &super::as_fraction(&b.im)?,
            MAX_DEGREE,
        )
        .ok()??;
        return Some(Gaussian {
            re: super::from_fraction(re)?,
            im: super::from_fraction(im)?,
        });
    }
    if level == 0 || tower.kind(level) == Kind::Tangent {
        return None;
    }
    let exponential = tower.kind(level) == Kind::Exp;
    let slope = a.modes(level, exponential)?;
    let mut answer = Gaussian::zero();
    let mut target = loop {
        if let Some(modes) = b.modes(level, exponential) {
            break modes;
        }
        // At each normal place, a pole of order m > 1 in b determines
        // order m-1 in z by D alone. Reduce both components together:
        // the omitted a*z can reintroduce poles, but of order at most
        // m-1. Thus the largest repeated normal order strictly falls.
        let mut reduce = |value: &Elem| -> Option<(Elem, Elem)> {
            let value = value.embed(level);
            let (normal, special) =
                if exponential && let Some((_, rest)) = super::split_principal(&value, level)? {
                    let special = value.sub(&rest);
                    (rest, special)
                } else {
                    (value, Elem::zero())
                };
            let (principal, rest) =
                super::normal_reduce(&Elem::zero(), normal, level, tower, budget)?;
            Some((principal, special.add(&rest)))
        };
        let (re, rest_re) = reduce(&b.re)?;
        let (im, rest_im) = reduce(&b.im)?;
        let term = Gaussian { re, im };
        if term.is_zero() {
            return None;
        }
        b = Gaussian {
            re: rest_re,
            im: rest_im,
        }
        .sub(&a.mul(&term));
        answer = answer.add(&term);
        if !b.within_budget() || !answer.within_budget() {
            return None;
        }
    };
    if target.is_empty() {
        return Some(answer);
    }

    let (growth, drift) = tower.monomial(level);
    let lo = slope.first_key_value().map_or(0, |(&k, _)| k);
    let hi = slope.last_key_value().map_or(0, |(&k, _)| k);
    let edge = if hi > 0 { hi } else { lo.min(0) };
    let constant = slope.get(&0).cloned().unwrap_or_else(Gaussian::zero);
    let inverse = if edge == 0 {
        None
    } else {
        Some(slope.get(&edge)?.inverse()?)
    };
    let mut minimum = 0;
    let mut maximum = *target.last_key_value()?.0;
    if exponential {
        minimum = *target.first_key_value()?.0;
        if lo < 0 {
            minimum = minimum.checked_sub(lo)?;
        }
        if hi > 0 {
            maximum = maximum.checked_sub(hi)?;
        }
        // On an unforced side, support beyond b requires a homogeneous
        // mode c. Then D(c*conj(c))/(c*conj(c)) = -2(Re a_0 + k*growth).
        // Apply the real tower's logarithmic-derivative constraints to
        // the norm. No factorization over K(i) is required. If the
        // index is undetermined, still try the forced support and verify.
        if constant.re.is_zero() && lo >= 0 {
            minimum = minimum.min(0);
        }
        if constant.re.is_zero() && hi <= 0 {
            maximum = maximum.max(0);
        }
        if !constant.re.is_zero() && edge != 0 && (lo >= 0 || hi <= 0) {
            let two = Elem::from_q(&Q::from_integer(2.into()));
            if let Some(Some(k)) = super::exponential::resonance(
                &constant.re.mul(&two),
                &growth.mul(&two),
                level,
                tower,
                budget,
            ) {
                if lo >= 0 {
                    minimum = minimum.min(k);
                } else {
                    maximum = maximum.max(k);
                }
            }
        }
    }

    let mut solved = Modes::new();
    while !target.is_empty() {
        super::spend(budget)?;
        let (degree, rhs) = if edge < 0 {
            target.pop_first()?
        } else {
            target.pop_last()?
        };
        let k = degree.checked_sub(edge)?;
        if k < minimum
            || k > maximum
            || k.unsigned_abs() > MAX_DEGREE as u64
            || !rhs.within_budget()
        {
            return None;
        }
        let weight = Elem::from_q(&Q::from_integer(k.into()));
        let shift = growth.mul(&weight);
        let c = if let Some(inverse) = &inverse {
            // D cannot shift a Laurent mode on exponential layers. On
            // primitive layers it can only send k to k-1. Thus the edge
            // coefficient is forced and every update lies strictly inward.
            let c = rhs.mul(inverse);
            subtract(&mut target, k, &c.deriv(tower).add(&c.scale(&shift)));
            for (&j, factor) in &slope {
                if j != edge {
                    subtract(&mut target, k.checked_add(j)?, &c.mul(factor));
                }
            }
            c
        } else {
            let shifted = Gaussian {
                re: constant.re.add(&shift),
                im: constant.im.clone(),
            };
            descend(&shifted, rhs, level.checked_sub(1)?, tower, budget)?
        };
        if k != 0 && !drift.is_zero() {
            subtract(
                &mut target,
                k.checked_sub(1)?,
                &c.scale(&drift.mul(&weight)),
            );
        }
        if !c.within_budget() {
            return None;
        }
        solved.insert(k, c);
    }

    // Build both fractions once, with a shared power of t as denominator.
    let low = (*solved.first_key_value()?.0).min(0);
    let offset = usize::try_from(low.unsigned_abs()).ok()?;
    let mut den = vec![Elem::zero(); offset];
    den.push(Elem::one());
    let mut re = Vec::new();
    let mut im = Vec::new();
    for (k, c) in solved {
        let index = usize::try_from(k.checked_sub(low)?).ok()?;
        re.resize(index, Elem::zero());
        im.resize(index, Elem::zero());
        re.push(c.re);
        im.push(c.im);
    }
    let tail = Gaussian {
        re: Elem::ratio(level, re, den.clone())?,
        im: Elem::ratio(level, im, den)?,
    };
    let result = answer.add(&tail);
    result.within_budget().then_some(result)
}

fn subtract(
    target: &mut Modes,
    k: i64,
    delta: &Gaussian,
) {
    if !delta.is_zero() {
        let value = target.remove(&k).unwrap_or_else(Gaussian::zero).sub(delta);
        if !value.is_zero() {
            target.insert(k, value);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tangent_phase_norm_resonance_extends_both_laurent_edges() {
        let mut tower = Tower::with_variable();
        tower.push(Kind::Exp, Elem::one_at(1), Elem::zero_at(1));
        let t = Elem::gen_at(2);
        for phase in [t.clone(), t.inv().unwrap()] {
            // z = 1 + i*phase. The constant mode is absent from the RHS,
            // so that a support bound taken from the RHS alone would fail.
            let re = phase.mul(&phase).neg();
            let im = phase.deriv(&tower).add(&phase);
            let (u, v) = solve_phase(&phase, &re, &im, 2, &tower).unwrap();
            assert!(u.is_one());
            assert!(v.sub(&phase).is_zero());
        }
    }

    #[test]
    fn tangent_phase_norm_descends_through_a_lower_exponential() {
        let mut tower = Tower::with_variable();
        tower.push(Kind::Exp, Elem::one(), Elem::zero());
        let u = Elem::gen_at(2);
        tower.push(Kind::Exp, u.clone(), Elem::zero());
        let t = Elem::gen_at(3);
        // u=exp(x), t=exp(u). In (D - 2u + i*t) z = i*t^3 the
        // derivative of z=t^2 cancels the real term entirely. The
        // missing index is forced by the coefficient of u in Dlog(norm).
        let slope = Gaussian {
            re: u.add(&u).neg(),
            im: t.clone(),
        };
        let rhs = Gaussian {
            re: Elem::zero(),
            im: t.mul(&t).mul(&t),
        };
        let mut budget = MAX_STEPS;
        let Some(z) = descend(&slope, rhs, 3, &tower, &mut budget) else {
            panic!("the norm constraint should locate mode two")
        };
        assert!(z.re.sub(&t.mul(&t)).is_zero() && z.im.is_zero());
    }

    #[test]
    fn tangent_phase_preserves_simple_pole_obstructions() {
        let mut tower = Tower::with_variable();
        tower.push(Kind::Log, Elem::zero(), Elem::gen_at(1).inv().unwrap());
        let pole = Elem::gen_at(2).inv().unwrap();
        assert!(solve_phase(&Elem::one(), &pole, &Elem::zero(), 2, &tower).is_none());
    }
}
