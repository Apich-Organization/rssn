//! Laurent reduction for exponential moments in direct and reciprocal
//! affine charts. The verified remainder has one possible Ei term and
//! a finite family of Kummer moments.

use std::collections::BTreeMap;

use num_traits::One;
use num_traits::Zero;

use super::Q;
use crate::rules::calculus::algebraic_field as x;
use crate::rules::calculus::algebraic_field::Frac;
use crate::rules::poly::univariate as poly;
use crate::rules::poly::univariate::QPoly;

pub(super) struct Phase {
    pub(super) center: Q,
    pub(super) rate: Q,
    pub(super) offset: Q,
    pub(super) degree: i64,
    pub(super) reciprocal: bool,
}

/// g(x) = offset + rate*(x-center)^(±degree). In the
/// reciprocal family the denominator has one geometric root.
pub(super) fn centered_phase(phase: &Frac) -> Option<Phase> {
    let reciprocal = phase.den.len() > 1;
    let dominant = if reciprocal {
        &phase.den
    } else {
        &phase.num
    };
    let degree = poly::degree(dominant)?;
    if degree == 0 || (degree == 1 && !reciprocal) {
        return None;
    }
    let center = -dominant.get(degree - 1)? / (dominant.last()? * Q::from_integer(degree.into()));
    let invariant = translate(&phase.num, &center);
    let (rate, offset) = if reciprocal {
        let denominator = translate(&phase.den, &center);
        if denominator
            .get(..degree)?
            .iter()
            .any(|value| !value.is_zero())
            || invariant.len() > degree.checked_add(1)?
            || invariant
                .iter()
                .skip(1)
                .take(degree - 1)
                .any(|value| !value.is_zero())
        {
            return None;
        }
        let leading = denominator.last()?;
        let rate = invariant.first()?.clone() / leading;
        let offset = invariant.get(degree).cloned().unwrap_or_else(Q::zero) / leading;
        (rate, offset)
    } else {
        if invariant
            .get(1..degree)?
            .iter()
            .any(|value| !value.is_zero())
        {
            return None;
        }
        (invariant.last()?.clone(), invariant.first()?.clone())
    };
    (!rate.is_zero()).then_some(Phase {
        center,
        rate,
        offset,
        degree: i64::try_from(degree).ok()?,
        reciprocal,
    })
}

pub(super) type Laurent = BTreeMap<i64, Q>;

/// Tests membership in Q[u, u^-1] for a specified nonconstant rational
/// map u. If h is Laurent in u with support in [-q,p], its poles lie above
/// 0 and infinity, with total degrees q*deg(u) and p*deg(u). This gives
/// the exact search interval before any linear algebra. The last solve is
/// the complete polynomial identity after clearing both denominators.
pub(super) fn pullback(
    h: &Frac,
    u: &Frac,
) -> Option<Laurent> {
    let degree = |value: &Frac| value.num.len().max(value.den.len()).saturating_sub(1);
    let u_degree = degree(u);
    if u_degree == 0 {
        return None;
    }
    let h_degree = degree(h);
    if h_degree == 0 {
        return Some(h.num.first().map_or_else(Laurent::new, |value| {
            BTreeMap::from([(0, value.clone() / &h.den[0])])
        }));
    }
    if h_degree % u_degree != 0 {
        return None;
    }
    let width = h_degree / u_degree;
    let exponent = u32::try_from(width).ok()?;
    let infinity_poles = h.num.len().saturating_sub(h.den.len());
    let polar_degree = |fiber: &[Q], at_infinity: bool| {
        let power = x::pow(fiber, exponent);
        let finite = poly::degree(&poly::gcd(&power, &h.den))?;
        let total = if at_infinity {
            finite.checked_add(infinity_poles)?
        } else {
            finite
        };
        (total % u_degree == 0).then_some((total, total / u_degree))
    };
    let (at_zero, negative) = polar_degree(&u.num, u.num.len() < u.den.len())?;
    let (at_infinity, positive) = polar_degree(&u.den, u.num.len() > u.den.len())?;
    if at_zero.checked_add(at_infinity)? != h_degree {
        return None;
    }

    let powers = |value: &[Q]| {
        let mut powers = vec![vec![Q::one()]];
        for i in 0..width {
            powers.push(poly::mul(powers.get(i)?, value));
        }
        Some(powers)
    };
    let p = powers(&u.num)?;
    let q = powers(&u.den)?;
    let rhs = poly::mul(&h.num, &poly::mul(p.get(negative)?, q.get(positive)?));
    let columns = (0..=width)
        .map(|j| Some(poly::mul(&h.den, &poly::mul(p.get(j)?, q.get(width - j)?))))
        .collect::<Option<Vec<_>>>()?;
    let rows = columns.iter().map(Vec::len).max()?.max(rhs.len());
    if rows.checked_mul(columns.len())? > 262_144 {
        return None;
    }
    crate::cancellation::checkpoint().ok()?;
    let mut system = (0..rows)
        .map(|row| {
            columns
                .iter()
                .map(|column| column.get(row).cloned().unwrap_or_else(Q::zero))
                .collect()
        })
        .collect::<Vec<_>>();
    let mut target = rhs.clone();
    target.resize(rows, Q::zero());
    let solution = super::solve::solve_field(&mut system, &mut target, columns.len())?;
    let replay = columns
        .iter()
        .zip(&solution)
        .fold(Vec::new(), |sum, (column, factor)| {
            poly::add(&sum, &x::scale(column, factor))
        });
    if replay != rhs {
        return None;
    }
    let negative = i64::try_from(negative).ok()?;
    solution
        .into_iter()
        .enumerate()
        .filter(|(_, c)| !c.is_zero())
        .map(|(index, c)| Some((i64::try_from(index).ok()?.checked_sub(negative)?, c)))
        .collect()
}


/// Discover rational power coordinates independently of their spelling.
/// A finite zero of u in g=a*u^n+d is a critical point of g for n>1.
/// The other possible value of d comes from u=0 at infinity. For
/// each rational candidate d, integral exponents of every irreducible
/// factor of g-d characterize its rational power decompositions.
pub(super) fn root_coordinates(phase: &Frac) -> Option<Vec<Frac>> {
    Some(
        power_phases(phase)?
            .into_iter()
            .map(|family| family.coordinate)
            .collect(),
    )
}

fn power_phases(phase: &Frac) -> Option<Vec<PowerPhase>> {
    use std::collections::BTreeSet;

    const MAX_CRITICAL_DEGREE: usize = 96;
    let critical = phase.derivative()?;
    if critical.num.len().saturating_sub(1) > MAX_CRITICAL_DEGREE {
        return None;
    }
    let mut offsets = BTreeSet::new();
    if phase.num.len() <= phase.den.len() {
        let limit = if phase.num.len() < phase.den.len() {
            Q::zero()
        } else {
            phase.num.last()? / phase.den.last()?
        };
        offsets.insert(limit);
    }
    for (p, _) in poly::factor_checked(&critical.num)?.1 {
        crate::cancellation::checkpoint().ok()?;
        let p = p.into_iter().map(Q::from_integer).collect::<QPoly>();
        if let Some(inverse) = x::inverse_mod(&phase.den, &p)
            && let Some(value) = x::rem(&poly::mul(&phase.num, &inverse), &p)
        {
            match value.as_slice() {
                | [] => {
                    offsets.insert(Q::zero());
                },
                | [constant] => {
                    offsets.insert(constant.clone());
                },
                | _ => (),
            }
        }
    }

    if offsets.is_empty() {
        return Some(Vec::new());
    }
    let denominator = poly::factor_checked(&phase.den)?.1;
    let mut families = Vec::new();
    for offset in offsets {
        crate::cancellation::checkpoint().ok()?;
        let shifted = phase.sub(&Frac::constant(offset.clone()))?;
        let (_, numerator) = poly::factor_checked(&shifted.num)?;
        let order = numerator
            .iter()
            .chain(&denominator)
            .map(|(_, m)| *m)
            .reduce(|a, b| num_integer::Integer::gcd(&a, &b))
            .unwrap_or(1);
        if order <= 1 {
            continue;
        }
        // Every smaller power with this offset is a power of this
        // maximal rational coordinate, up to a nonzero constant. Its
        // Laurent differentials are already included in this family.
        let root = |parts: &[(poly::ZPoly, u32)]| {
            parts.iter().fold(vec![Q::one()], |product, (factor, m)| {
                let p = factor
                    .iter()
                    .cloned()
                    .map(Q::from_integer)
                    .collect::<QPoly>();
                poly::mul(&product, &x::pow(&p, m / order))
            })
        };
        let coordinate = Frac::new(&root(&numerator), &root(&denominator))?;
        let top = x::pow(&coordinate.num, order);
        let bottom = x::pow(&coordinate.den, order);
        let rate = shifted.num.last()? * bottom.last()? / (shifted.den.last()? * top.last()?);
        if Frac::new(&x::scale(&top, &rate), &bottom)? != shifted {
            return None;
        }
        families.push(PowerPhase {
            coordinate,
            rate,
            offset,
            degree: i64::from(order),
        });
    }
    Some(families)
}

/// The identity `g = offset + rate*u^degree` with positive integer degree.
pub(super) struct PowerPhase {
    pub(super) coordinate: Frac,
    pub(super) rate: Q,
    pub(super) offset: Q,
    pub(super) degree: i64,
}

pub(super) struct CombinedReduction {
    pub(super) exact: Frac,
    pub(super) shifts: BTreeMap<Q, Q>,
    pub(super) families: Vec<(PowerPhase, Laurent)>,
}

/// Constructive Cherry reduction for the rational-power pullback families:
/// rational v, rational-shift Ei, and Kummer functions with rational power
/// coordinate u and g=offset+rate*u^n. They can occur together. Their
/// coefficients need not make the original density Laurent in any u.
///
/// Reduction in each u leaves types `u^m du`, 0 <= m <= n-2. These
/// differentials are regular everywhere g is regular, so ordinary local
/// residues first force all Ei coefficients. The bounded Risch equation
/// then decides the linear combination of all remaining types. Failure
/// to produce this decomposition says nothing about other gamma classes.
/// See [Cherry (1989)](https://doi.org/10.1137/0218061).
pub(super) fn reduce_combined(
    phase: &Frac,
    input: &Frac,
    max_degree: usize,
) -> Option<CombinedReduction> {
    const MAX_MOMENTS: usize = 96;
    let families = power_phases(phase)?;
    if families.is_empty() {
        return None;
    }
    let (slope, residue, shifts) = super::ei::split_rational_shifts(phase, input, max_degree)?;
    let mut span: Vec<Frac> = Vec::new();
    for family in &families {
        crate::cancellation::checkpoint().ok()?;
        let mut differential = family.coordinate.derivative()?;
        let length = usize::try_from(family.degree - 1).ok()?;
        if span.len().checked_add(length)? > MAX_MOMENTS {
            return None;
        }
        span.push(differential.clone());
        for _ in 1..length {
            differential = differential.mul(&family.coordinate)?;
            if differential.num.len().max(differential.den.len()) > max_degree.saturating_add(1) {
                return None;
            }
            span.push(differential.clone());
        }
    }
    let (exact, weights) =
        super::rational_rde::solve_span(&slope, &residue, &span, max_degree).ok()??;
    let mut terms = Vec::new();
    let mut weights = weights.into_iter();
    for family in families {
        let coefficients = (0..family.degree - 1)
            .zip(weights.by_ref())
            .filter(|(_, c)| !c.is_zero())
            .collect::<Laurent>();
        if !coefficients.is_empty() {
            terms.push((family, coefficients));
        }
    }
    Some(CombinedReduction {
        exact,
        shifts,
        families: terms,
    })
}

/// Domain extension of the polynomial Kummer reduction to Laurent
/// coefficients. The low edge cancels using D(y^k), the high edge
/// using n*c*y^(n-1)*y^k. They leave precisely -1..n-2.
pub(super) fn laurent_reduction(
    input: &Laurent,
    divisor: &Q,
    n: i64,
) -> Option<(Laurent, Laurent)> {
    let mut residual = input.clone();
    let mut exact = Laurent::new();
    while let Some((&power, _)) = residual.first_key_value().filter(|item| *item.0 < -1) {
        crate::cancellation::checkpoint().ok()?;
        let k = power.checked_add(1)?;
        let term = residual.remove(&power)? / Q::from_integer(k.into());
        exact.insert(k, term.clone());
        add_moment(&mut residual, power.checked_add(n)?, -(divisor * term));
    }
    while let Some((&power, _)) = residual.last_key_value().filter(|item| *item.0 >= n - 1) {
        crate::cancellation::checkpoint().ok()?;
        let k = power.checked_sub(n)?.checked_add(1)?;
        let term = residual.remove(&power)? / divisor;
        exact.insert(k, term.clone());
        if k != 0 {
            add_moment(&mut residual, k - 1, -(Q::from_integer(k.into()) * term));
        }
    }
    let mut check = residual.clone();
    for (&power, coefficient) in &exact {
        if power != 0 {
            add_moment(
                &mut check,
                power - 1,
                Q::from_integer(power.into()) * coefficient,
            );
        }
        let rate_power = power.checked_add(n)?.checked_sub(1)?;
        add_moment(&mut check, rate_power, divisor * coefficient);
    }
    (&check == input).then_some((exact, residual))
}

fn add_moment(
    moments: &mut Laurent,
    power: i64,
    term: Q,
) {
    use std::collections::btree_map::Entry;
    match moments.entry(power) {
        | Entry::Occupied(mut entry) => {
            *entry.get_mut() += term;
            if entry.get().is_zero() {
                entry.remove();
            }
        },
        | Entry::Vacant(entry) if !term.is_zero() => {
            entry.insert(term);
        },
        | Entry::Vacant(_) => (),
    }
}

pub(super) fn translate(
    polynomial: &[Q],
    center: &Q,
) -> QPoly {
    let linear = [center.clone(), Q::one()];
    polynomial
        .iter()
        .rev()
        .fold(Vec::new(), |value, coefficient| {
            poly::add(
                &poly::mul(&value, &linear),
                std::slice::from_ref(coefficient),
            )
        })
}


#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn combines_ordinary_residues_and_two_different_power_coordinates() {
        let q = |value: i64| Q::from_integer(value.into());
        let variable = Frac::polynomial(&[q(0), q(1)]);
        let reciprocal = Frac::constant(q(1)).div(&variable).unwrap();
        let plus = variable.add(&reciprocal).unwrap();
        let minus = variable.sub(&reciprocal).unwrap();
        let phase = plus.mul(&plus).unwrap();
        let shift = Q::new(25.into(), 4.into());
        let slope = phase.derivative().unwrap();
        let exact = Frac::new(&[q(1)], &[q(3), q(1)]).unwrap();
        let ei = slope
            .div(&phase.sub(&Frac::constant(shift.clone())).unwrap())
            .unwrap();
        let source = exact
            .derivative()
            .unwrap()
            .add(&slope.mul(&exact).unwrap())
            .unwrap()
            .add(&plus.derivative().unwrap())
            .unwrap()
            .add(&minus.derivative().unwrap().scale_poly(&[q(2)]).unwrap())
            .unwrap()
            .add(&ei.scale_poly(&[q(3)]).unwrap())
            .unwrap();
        let answer = reduce_combined(&phase, &source, 96).unwrap();
        assert_eq!(answer.exact, exact);
        assert_eq!(answer.shifts, BTreeMap::from([(shift, q(3))]));
        assert_eq!(answer.families.len(), 2);
    }

    #[test]
    fn a_local_ei_residue_also_requires_the_other_points_in_its_fiber() {
        let q = |value: i64| Q::from_integer(value.into());
        let phase = Frac::polynomial(&[q(0), q(0), q(1)]);
        let source = Frac::new(&[q(1)], &[q(-1), q(1)]).unwrap();
        assert!(reduce_combined(&phase, &source, 96).is_none());
    }

    #[test]
    fn both_edges_reduce_to_the_same_finite_moment_family() {
        let q = |value: i64| Q::from_integer(value.into());
        let input = BTreeMap::from([(-4, q(2)), (-1, q(3)), (0, q(1)), (7, q(8))]);
        let (exact, remainder) = laurent_reduction(&input, &q(2), 3).unwrap();
        assert!(exact.first_key_value().is_some_and(|(key, _)| *key < 0));
        assert!(exact.last_key_value().is_some_and(|(key, _)| *key > 0));
        assert!(remainder.keys().all(|&key| (-1..=1).contains(&key)));
    }

    #[test]
    fn rational_pullback_recovers_only_the_laurent_subfield() {
        let q = |value: i64| Q::from_integer(value.into());
        let u = Frac::new(&[q(1), q(1)], &[q(2), q(0), q(1)]).unwrap();
        let reciprocal = Frac::constant(q(1)).div(&u).unwrap();
        let h = u
            .mul(&u)
            .unwrap()
            .add(&reciprocal.scale_poly(&[q(-3)]).unwrap())
            .unwrap()
            .add(&Frac::constant(q(2)))
            .unwrap();
        assert_eq!(
            pullback(&h, &u),
            Some(BTreeMap::from([(-1, q(-3)), (0, q(2)), (2, q(1))]))
        );
        let x = Frac::polynomial(&[q(0), q(1)]);
        assert!(pullback(&x, &u).is_none());
        let unrelated = Frac::new(&[q(1)], &[q(1), q(0), q(1)]).unwrap();
        assert!(pullback(&unrelated, &u).is_none());
    }

    #[test]
    fn finds_rational_power_coordinates_after_expansion() {
        let q = |value: i64| Q::from_integer(value.into());
        let u = Frac::new(&[q(1), q(1)], &[q(2), q(0), q(1)]).unwrap();
        let phase = u
            .mul(&u)
            .unwrap()
            .mul(&u)
            .unwrap()
            .add(&Frac::constant(q(7)))
            .unwrap();
        let roots = root_coordinates(&phase).unwrap();
        assert!(roots.iter().any(|root| pullback(&u, root).is_some()));
        assert!(roots.iter().any(|root| {
            let powers = pullback(&phase, root).unwrap();
            powers.get(&0) == Some(&q(7)) && powers.contains_key(&3)
        }));
    }

    #[test]
    fn accepts_the_reciprocal_affine_chart_with_an_offset() {
        let q = |value: i64| Q::from_integer(value.into());
        // 5 + 2/(x+1)^3
        let phase = Frac::new(&[q(7), q(15), q(15), q(5)], &[q(1), q(3), q(3), q(1)]).unwrap();
        let phase = centered_phase(&phase).unwrap();
        assert!(phase.reciprocal);
        assert_eq!(
            (phase.center, phase.rate, phase.offset, phase.degree),
            (q(-1), q(2), q(5), 3)
        );
    }
}
