//! Relative residues on normal finite fibers of a separable cover.
//! Étale and Kummer fibers use the unramified residue algebra. At a
//! singular model the power traces of the projected logarithmic slope
//! test all branches simultaneously, without choosing a normalization.

pub(super) mod divisor;
mod projected;

use num_integer::Integer as _;

use super::Exact;
use super::Field;
use super::FieldError;
use super::Layer;
use super::Polynomial;
use super::Q;
use super::Value;
use super::arithmetic::coordinates;
use super::arithmetic::fraction_coordinates;
use super::checkpoint;
use super::normal;
use super::poly;
use crate::rules::calculus::risch::elem::Coeff;

const MAX_FIBER_DIMENSION: usize = 48;

#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct Witness {
    exact: Value,
    remainder: Value,
    factor: Polynomial,
    test: ResidueTest,
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum ResidueTest {
    Characteristic { index: usize, coefficient: Value },
    Projected(projected::Proof),
}

impl Witness {
    pub(super) fn prove_reduced(
        source: &Value,
        reduced: Option<&super::polar_rde::Reduction>,
    ) -> Exact<Option<Self>> {
        let (exact, remainder) = reduced.map_or_else(
            || (Value::zero(), source.clone()),
            |local| (local.exact.clone(), local.remainder.clone()),
        );
        let Some(curve) = Cover::new(&remainder) else {
            return Ok(None);
        };
        let support = curve.support_with_model_poles(true)?;
        for factor in support {
            checkpoint()?;
            let Some(algebra) = curve.residue(&factor)? else {
                if curve.radicand.is_none()
                    && let Some(proof) = projected::Proof::derive(&curve, &remainder, &factor)?
                {
                    return Ok(Some(Self {
                        exact,
                        remainder,
                        factor,
                        test: ResidueTest::Projected(proof),
                    }));
                }
                continue;
            };
            let mut selected = None;
            algebra.characteristic_prefix(algebra.dimension(), |index, coefficient| {
                if coefficient.differential()?.is_zero() {
                    return Ok(true);
                }
                selected = Some((index, coefficient.clone()));
                Ok(false)
            })?;
            if let Some((coefficient_index, coefficient)) = selected {
                return Ok(Some(Self {
                    exact,
                    remainder,
                    factor,
                    test: ResidueTest::Characteristic {
                        index: coefficient_index,
                        coefficient,
                    },
                }));
            }
        }
        Ok(None)
    }

    pub(super) fn check(
        &self,
        source: &Value,
    ) -> Exact<bool> {
        if self.exact.differential()?.sum(&self.remainder)? != *source {
            return Ok(false);
        }
        let Some(curve) = Cover::new(&self.remainder) else {
            return Ok(false);
        };
        let (order, expected) = match &self.test {
            | ResidueTest::Projected(proof) => {
                return proof.check(&curve, &self.remainder, &self.factor);
            },
            | ResidueTest::Characteristic { index, coefficient } => (*index, coefficient),
        };
        let Some(algebra) = curve.residue(&self.factor)? else {
            return Ok(false);
        };
        if order == 0 || order > algebra.dimension() {
            return Ok(false);
        }
        let mut matched = false;
        algebra.characteristic_prefix(order, |index, coefficient| {
            if index == order {
                matched = coefficient == expected && !coefficient.differential()?.is_zero();
            }
            Ok(true)
        })?;
        Ok(matched)
    }
}

struct Cover<'a> {
    base: &'a Field,
    defining: &'a [Value],
    coefficients: Polynomial,
    radicand: Option<Value>,
}

impl<'a> Cover<'a> {
    fn new(source: &'a Value) -> Option<Self> {
        let field = source.field()?;
        let Layer::Algebraic { base, defining, .. } = field.0.as_ref() else {
            return None;
        };
        let (constant, end) = defining.split_first()?;
        let (lead, middle) = end.split_last()?;
        if !lead.is_one() || !matches!(base.0.as_ref(), Layer::RationalFunction { .. }) {
            return None;
        }
        let radicand = middle.iter().all(Coeff::is_zero).then(|| constant.neg());
        Some(Self {
            base,
            defining,
            coefficients: coordinates(source, field),
            radicand,
        })
    }

    fn support(&self) -> Exact<Vec<Polynomial>> {
        self.support_with_model_poles(false)
    }

    fn support_with_model_poles(
        &self,
        include_model: bool,
    ) -> Exact<Vec<Polynomial>> {
        let mut support = Vec::new();
        let values = self
            .coefficients
            .iter()
            .chain(self.radicand.iter())
            // A nonintegral generator can itself have poles, even if
            // all coefficients of the differential are polynomial.
            .chain(
                self.defining
                    .iter()
                    .filter(|_| include_model && self.radicand.is_none()),
            )
            .filter(|value| !value.is_zero());
        let fractions = values
            .map(|value| fraction_coordinates(value, self.base))
            .collect::<Vec<_>>();
        for (_, denominator) in &fractions {
            for (factor, _) in normal::square_free(denominator)? {
                refine(&mut support, factor)?;
            }
        }
        for (numerator, _) in &fractions {
            refine_orders(&mut support, numerator)?;
        }
        let mut separated = Vec::new();
        let Some(coefficient_field) = self.base.base() else {
            return Ok(support);
        };
        for factor in support {
            let rate = self.base.alpha_derivative()?;
            let slope = super::arithmetic::differential_polynomial(&factor, &rate)?;
            let special = normal::gcd(&factor, &slope)?;
            let factor = normal::divide(&factor, &special)?;
            if factor.len() <= 1 {
                continue;
            }
            // A whole étale or tame block can be used without factoring.
            // Split a mixed block only when this exposes additional étale
            // places of a general model.
            if self.radicand.is_none()
                && factor.len() > 2
                && self.etale_fiber(&factor)?.is_none()
                && let Ok(Some(factors)) =
                    super::factor::over_effective_field(coefficient_field, &factor)
            {
                separated.extend(factors.into_iter().map(|(factor, _)| factor));
            } else {
                separated.push(factor);
            }
        }
        Ok(separated)
    }

    fn residue(
        &self,
        factor: &[Value],
    ) -> Exact<Option<ResidueAlgebra>> {
        if factor.len() < 2
            || !factor.last().is_some_and(Coeff::is_one)
            || normal::gcd(factor, &poly::formal_derivative(factor))?.len() != 1
        {
            return Ok(None);
        }
        let p = self.base.fraction(factor.to_vec(), vec![Value::one()])?;
        // p must be normal. The inverse of its derivative on this entire
        // square-free block establishes this on every geometric factor.
        let Some(dp) = finite_unit(self.base, &p.differential()?, factor)? else {
            return Ok(None);
        };
        let Some(inv_dp) = poly::inverse_mod(&dp, factor) else {
            return Ok(None);
        };
        if normal::remainder_mod(&poly::mul(&dp, &inv_dp), factor)? != [Value::one()] {
            return Err(FieldError::Arithmetic);
        }
        let Some(radicand) = &self.radicand else {
            return self.unramified_residue(factor, &p, &inv_dp);
        };
        let Some((valuation, unit)) = local_unit(self.base, radicand, &p, factor)? else {
            return Ok(None);
        };
        let rank = i64::try_from(self.defining.len() - 1).map_err(|_| FieldError::Arithmetic)?;
        let unramified = rank.gcd(&valuation);
        let ramification = rank / unramified;
        let unramified = usize::try_from(unramified).map_err(|_| FieldError::Arithmetic)?;
        if unramified.saturating_mul(factor.len() - 1) > MAX_FIBER_DIMENSION {
            return Ok(None);
        }
        let mut residue = vec![Vec::new(); unramified];
        for (index, coefficient) in self.coefficients.iter().enumerate() {
            if coefficient.is_zero() {
                continue;
            }
            let Some((order, coefficient)) = local_unit(self.base, coefficient, &p, factor)? else {
                return Ok(None);
            };
            let i = i64::try_from(index).map_err(|_| FieldError::Arithmetic)?;
            let relative = rank
                .checked_mul(order)
                .and_then(|order| {
                    i.checked_mul(valuation)
                        .and_then(|raw| order.checked_add(raw))
                })
                .ok_or(FieldError::Arithmetic)?;
            if relative < -rank {
                // A higher pole here requires relative Hermite reduction
                // before making any conclusion from the simple coefficient.
                return Ok(None);
            }
            if relative == -rank {
                let index =
                    usize::try_from(i / ramification).map_err(|_| FieldError::Arithmetic)?;
                let product =
                    super::arithmetic::multiply_with_common_denominator(&coefficient, &inv_dp)?;
                let coefficient = poly::scale(
                    &product,
                    &Value::from_q(&Q::from_integer(ramification.into())),
                );
                residue[index] = normal::remainder_mod(&coefficient, factor)?;
            }
        }
        if residue.iter().all(Vec::is_empty) {
            return Ok(None);
        }
        let mut defining = vec![Vec::new(); unramified];
        defining[0] = poly::neg(&unit);
        Ok(Some(ResidueAlgebra {
            factor: factor.to_vec(),
            defining,
            residue,
        }))
    }

    fn unramified_residue(
        &self,
        factor: &[Value],
        p: &Value,
        inv_dp: &[Value],
    ) -> Exact<Option<ResidueAlgebra>> {
        let rank = self.defining.len() - 1;
        if rank.saturating_mul(factor.len() - 1) > MAX_FIBER_DIMENSION {
            return Ok(None);
        }
        let Some(defining) = self.etale_fiber(factor)? else {
            return Ok(None);
        };
        let mut residue = Vec::new();
        for coefficient in &self.coefficients {
            let Some(regular) = finite_unit(self.base, &coefficient.product(p)?, factor)? else {
                return Ok(None);
            };
            residue.push(normal::remainder_mod(&poly::mul(&regular, inv_dp), factor)?);
        }
        residue.resize(rank, Vec::new());
        if residue.iter().all(Vec::is_empty) {
            return Ok(None);
        }
        Ok(Some(ResidueAlgebra {
            factor: factor.to_vec(),
            defining,
            residue,
        }))
    }

    fn etale_fiber(
        &self,
        factor: &[Value],
    ) -> Exact<Option<Vec<Polynomial>>> {
        let rank = self.defining.len() - 1;
        let Some(defining) = self.defining[..rank]
            .iter()
            .map(|value| finite_unit(self.base, value, factor))
            .collect::<Exact<Option<Vec<_>>>>()?
        else {
            return Ok(None);
        };
        let separant = poly::formal_derivative(self.defining);
        let Some(inverse) = poly::inverse_mod(&separant, self.defining) else {
            return Ok(None);
        };
        if normal::remainder_mod(&poly::mul(&separant, &inverse), self.defining)? != [Value::one()]
        {
            return Err(FieldError::Arithmetic);
        }
        // A regular inverse of the separant verifies that the power
        // order is étale, so it is already normalized at this fiber.
        for coefficient in inverse {
            if finite_unit(self.base, &coefficient, factor)?.is_none() {
                return Ok(None);
            }
        }
        Ok(Some(defining))
    }
}

/// Reduce high finite poles on all étale normal charts of a general
/// affine model. Ramified simple radicals use their integral lattice.
/// Singular fibers outside these charts remain in the exact residual.
pub(super) fn reduce(source: &Value) -> Exact<Option<super::polar_rde::Reduction>> {
    let Some(cover) = Cover::new(source) else {
        return Ok(None);
    };
    let field = source.field().ok_or(FieldError::PresentationMismatch)?;
    if cover.radicand.is_some() {
        return super::relative_kummer::reduce(field, cover.base, cover.defining, source);
    }
    let mut exact = Value::zero();
    let mut remainder = source.clone();
    for factor in cover.support()? {
        checkpoint()?;
        let p = cover.base.fraction(factor.clone(), vec![Value::one()])?;
        let degree = checked_order(&cover, &p, &factor)?;
        if degree <= 1 || cover.etale_fiber(&factor)?.is_none() {
            continue;
        }
        let Some(dp) = finite_unit(cover.base, &p.differential()?, &factor)? else {
            continue;
        };
        let Some(inverse) = poly::inverse_mod(&dp, &factor) else {
            continue;
        };
        if normal::remainder_mod(&poly::mul(&dp, &inverse), &factor)? != [Value::one()] {
            return Err(FieldError::Arithmetic);
        }
        for order in (2..=degree).rev() {
            checkpoint()?;
            let power = p.power(order)?;
            let denominator = p.power(order - 1)?;
            let weight = Value::from_q(&Q::from_integer((1 - order).into()));
            let weight = weight.reciprocal()?;
            let mut lifts = Vec::new();
            for coefficient in coordinates(&remainder, field) {
                let Some(leading) =
                    finite_unit(cover.base, &coefficient.product(&power)?, &factor)?
                else {
                    return Err(FieldError::Arithmetic);
                };
                let candidate = poly::scale(&poly::mul(&leading, &inverse), &weight);
                let numerator = normal::remainder_mod(&candidate, &factor)?;
                lifts.push(
                    cover
                        .base
                        .fraction(numerator, vec![Value::one()])?
                        .quotient(&denominator)?,
                );
            }
            let principal = field.coefficients(lifts)?;
            remainder = remainder.difference(&principal.differential()?)?;
            exact = exact.sum(&principal)?;
        }
    }
    if exact.is_zero() {
        return Ok(None);
    }
    if exact.differential()?.sum(&remainder)? != *source {
        return Err(FieldError::Arithmetic);
    }
    Ok(Some(super::polar_rde::Reduction { exact, remainder }))
}

fn checked_order(
    cover: &Cover<'_>,
    p: &Value,
    factor: &[Value],
) -> Exact<i64> {
    let mut degree = 0;
    for coefficient in &cover.coefficients {
        if coefficient.is_zero() {
            continue;
        }
        let Some((valuation, _)) = local_unit(cover.base, coefficient, p, factor)? else {
            return Ok(0);
        };
        degree = degree.max(-valuation);
    }
    Ok(degree)
}

/// The exact order of a nonzero value and the image of its unit part.
/// A gcd with the residual numerator or denominator is checked even when
/// the factor represents several places over the base field.
fn local_unit(
    base: &Field,
    value: &Value,
    _p: &Value,
    factor: &[Value],
) -> Exact<Option<(i64, Polynomial)>> {
    let (numerator, denominator) = fraction_coordinates(value, base);
    let strip = |mut polynomial: Polynomial| {
        let mut order = 0i64;
        while !polynomial.is_empty() {
            let Some(quotient) = poly::exact_div(&polynomial, factor) else {
                break;
            };
            checkpoint()?;
            polynomial = quotient;
            order = order.checked_add(1).ok_or(FieldError::Arithmetic)?;
        }
        Ok::<_, FieldError>((order, polynomial))
    };
    let (a, numerator) = strip(numerator)?;
    let (b, denominator) = strip(denominator)?;
    let order = a.checked_sub(b).ok_or(FieldError::Arithmetic)?;
    let Some(unit) = residue_coordinates(&numerator, &denominator, factor)? else {
        return Ok(None);
    };
    Ok((!unit.is_empty() && normal::gcd(&unit, factor)?.len() == 1).then_some((order, unit)))
}

fn finite_unit(
    base: &Field,
    value: &Value,
    factor: &[Value],
) -> Exact<Option<Polynomial>> {
    let (n, d) = fraction_coordinates(value, base);
    residue_coordinates(&n, &d, factor)
}

fn residue_coordinates(
    numerator: &[Value],
    denominator: &[Value],
    factor: &[Value],
) -> Exact<Option<Polynomial>> {
    let Some(inverse) = poly::inverse_mod(denominator, factor) else {
        return Ok(None);
    };
    let numerator = normal::remainder_mod(numerator, factor)?;
    let product = super::arithmetic::multiply_with_common_denominator(&numerator, &inverse)?;
    normal::remainder_mod(&product, factor).map(Some)
}

/// Refine existing places by the orders of a numerator without factoring
/// it or computing its square-free decomposition away from those places.
fn refine_orders(
    parts: &mut Vec<Polynomial>,
    polynomial: &[Value],
) -> Exact<()> {
    let mut rebuilt = Vec::new();
    for mut factor in std::mem::take(parts) {
        let mut work = polynomial.to_vec();
        loop {
            checkpoint()?;
            let remainder = normal::remainder_mod(&work, &factor)?;
            let overlap = normal::gcd(&factor, &remainder)?;
            let disjoint = normal::divide(&factor, &overlap)?;
            if disjoint.len() > 1 {
                rebuilt.push(disjoint);
            }
            if overlap.len() <= 1 {
                break;
            }
            work = normal::divide(&work, &overlap)?;
            factor = overlap;
        }
    }
    if rebuilt.len() > 128 {
        return Err(FieldError::Arithmetic);
    }
    *parts = rebuilt;
    Ok(())
}

/// Check finitely many square-free block supports with exact splitting.
/// This does not depend on having an irreducible factorization algorithm
/// for the coefficient field.
fn refine(
    parts: &mut Vec<Polynomial>,
    mut incoming: Polynomial,
) -> Exact<()> {
    let mut rebuilt = Vec::new();
    for previous in std::mem::take(parts) {
        let overlap = normal::gcd(&previous, &incoming)?;
        if overlap.len() <= 1 {
            rebuilt.push(previous);
            continue;
        }
        incoming = normal::divide(&incoming, &overlap)?;
        let previous = normal::divide(&previous, &overlap)?;
        if previous.len() > 1 {
            rebuilt.push(previous);
        }
        rebuilt.push(overlap);
    }
    if incoming.len() > 1 {
        rebuilt.push(incoming);
    }
    if rebuilt.len() > 128 {
        return Err(FieldError::Arithmetic);
    }
    *parts = rebuilt;
    Ok(())
}

/// The entire unramified part of a residue algebra over K[t]/p. At a
/// Kummer branch it has Z=y^e/p^(v/g) and Z^g equal to the unit part of
/// the radicand. The residue then includes a factor e from D(s).
struct ResidueAlgebra {
    factor: Polynomial,
    defining: Vec<Polynomial>,
    residue: Vec<Polynomial>,
}

impl ResidueAlgebra {
    pub(super) fn from_factor(
        field: &Field,
        factor: &[Value],
    ) -> Exact<Self> {
        let Layer::Algebraic { defining, .. } = field.0.as_ref() else {
            return Err(FieldError::PresentationMismatch);
        };
        let base = field.base().ok_or(FieldError::PresentationMismatch)?;
        let defining = defining
            .iter()
            .map(|c| {
                let (num, _) = fraction_coordinates(c, base);
                normal::remainder_mod(&num, factor)
            })
            .collect::<Exact<Vec<_>>>()?;
        let residue = vec![Vec::new(); defining.len().saturating_sub(1)];
        Ok(Self {
            factor: factor.to_vec(),
            defining,
            residue,
        })
    }

    const fn dimension(&self) -> usize {
        self.residue.len() * (self.factor.len() - 1)
    }

    /// The characteristic polynomial of multiplication contains every
    /// geometric residue, with its multiplicity. Newton's identities
    /// derive the coefficient from exact traces without factoring.
    fn characteristic_prefix(
        &self,
        limit: usize,
        mut visit: impl FnMut(usize, &Value) -> Exact<bool>,
    ) -> Exact<()> {
        let mut power = self.residue.clone();
        let mut traces = Vec::new();
        let mut coefficients = vec![Value::one()];
        for index in 1..=limit {
            checkpoint()?;
            traces.push(self.trace(&power)?);
            let sum = coefficients
                .iter()
                .rev()
                .zip(&traces)
                .try_fold(Value::zero(), |sum, (a, b)| sum.sum(&a.product(b)?))?;
            let coefficient = sum
                .neg()
                .quotient(&Value::from_q(&Q::from_integer(index.into())))?;
            if !visit(index, &coefficient)? {
                break;
            }
            coefficients.push(coefficient);
            if index < limit {
                power = self.product(&power, &self.residue)?;
            }
        }
        Ok(())
    }

    fn trace(
        &self,
        value: &[Polynomial],
    ) -> Exact<Value> {
        let rank = self.residue.len();
        let mut relative = Vec::new();
        let mut power = value.to_vec();
        for diagonal in 0..rank {
            relative = poly::add(&relative, &power[diagonal]);
            if diagonal + 1 < rank {
                let mut next = vec![Vec::new(); rank];
                next[1] = vec![Value::one()];
                power = self.product(&power, &next)?;
            }
        }
        let mut trace = Value::zero();
        let mut power = relative;
        let t = [Value::zero(), Value::one()];
        for diagonal in 0..self.factor.len() - 1 {
            if let Some(coefficient) = power.get(diagonal) {
                trace = trace.sum(coefficient)?;
            }
            power = normal::remainder_mod(&poly::mul(&power, &t), &self.factor)?;
        }
        Ok(trace)
    }

    fn product(
        &self,
        lhs: &[Polynomial],
        rhs: &[Polynomial],
    ) -> Exact<Vec<Polynomial>> {
        let rank = self.residue.len();
        let mut product = vec![Vec::new(); 2 * rank - 1];
        for (i, left) in lhs.iter().enumerate() {
            for (j, right) in rhs.iter().enumerate() {
                let contribution = poly::mul(left, right);
                product[i + j] = normal::remainder_mod(
                    &poly::add(&product[i + j], &contribution),
                    &self.factor,
                )?;
            }
        }
        for power in (rank..product.len()).rev() {
            let lead = product.pop().ok_or(FieldError::Arithmetic)?;
            for (index, coefficient) in self.defining.iter().enumerate() {
                if coefficient.is_empty() {
                    continue;
                }
                let index = power - rank + index;
                let subtract = poly::mul(&lead, coefficient);
                product[index] =
                    normal::remainder_mod(&poly::sub(&product[index], &subtract), &self.factor)?;
            }
        }
        Ok(product)
    }
}
