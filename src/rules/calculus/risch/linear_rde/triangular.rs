//! Pole envelopes for rational systems block triangular after permutation.
//!
//! Moving the diagonal to the left in row i gives `y_i' - A_ii y_i = f_i`.
//! Given `y_j = P_j/D_j` with `deg(P_j) <= p_j` at every predecessor,
//!
//! ```text
//! den(f_i) | lcm(den(b_i), {den(A_ij) D_j}_j),
//! deg∞(f_i) <= max(deg∞(b_i), {deg∞(A_ij) + p_j - deg(D_j)}_j).
//! ```
//!
//! At coincident poles the orders of a coefficient and its argument ADD.
//! Using their lcm instead of the product there would lose solutions.
//! The scalar pole and resonance bounds are monotone in these envelopes.
//! Induction along any topological order covers *every* solution. We pass
//! only bounds between rows, so downstream requirements can still determine
//! the homogeneous constants of earlier rows in the joint finite section.

use super::Bound;
use super::Checked;
use super::Frac;
use super::MAX_DEGREE;
use super::MAX_DIMENSION;
use super::Q;
use super::QPoly;
use super::RdeError;
use super::annihilator_rows;
use super::check;
use super::check_fraction;
use super::checkpoint;
use super::coordinate_with_forcing;
use super::denominator_factors;
use super::include_denominator;
use super::rational_rde;
use super::split_off;
use super::x;
use crate::kernels::par;

type Edge<'a> = (usize, &'a Frac);

struct Envelope {
    denominator: QPoly,
    growth: i64,
}

fn forcing_bound(
    forcing: &Frac,
    edges: &[Edge<'_>],
    bounds: &[Option<Bound>],
) -> Checked<Envelope> {
    checkpoint()?;
    check_fraction(forcing)?;
    let mut denominator = forcing.den.clone();
    // At zero forcing all homogeneous growth is covered by the resonance
    // case of infinity_for_degree; degree -1 permits bounded solutions.
    let mut growth = rational_rde::degree_at_infinity(forcing).unwrap_or(-1);
    for &(j, entry) in edges {
        check_fraction(entry)?;
        let previous = check(bounds.get(j).and_then(Option::as_ref))?;
        let product = x::mul(&entry.den, &previous.denominator);
        denominator = include_denominator(&denominator, &product)?;
        let order = previous
            .numerator_degree
            .checked_sub(check(x::degree(&previous.denominator))?)
            .and_then(|n| i64::try_from(n).ok())
            .ok_or(RdeError::Arithmetic)?;
        let degree = check(rational_rde::degree_at_infinity(entry))?;
        growth = growth.max(degree.checked_add(order).ok_or(RdeError::Budget)?);
    }
    Ok(Envelope { denominator, growth })
}

fn scalar(
    diagonal: &Frac,
    Envelope { denominator, growth }: Envelope,
) -> Checked<Bound> {
    check_fraction(diagonal)?;
    let slope = diagonal.neg();
    let denominator = rational_rde::denominator(&slope, &denominator, MAX_DEGREE)?;
    let order = rational_rde::infinity_for_degree(&slope, growth, MAX_DEGREE)?;
    let numerator_degree = check(x::degree(&denominator))?
        .checked_add(order)
        .filter(|&degree| degree <= MAX_DEGREE)
        .ok_or(RdeError::Budget)?;
    Ok(Bound {
        denominator,
        numerator_degree,
    })
}

/// Maximum order of a pole at p, or degree in x when p is infinity.
/// Negative orders carry useful information when a factor vanishes.
fn order(
    value: &Frac,
    p: Option<&[Q]>,
) -> Checked<Option<i64>> {
    if value.is_zero() {
        return Ok(None);
    }
    let Some(p) = p else {
        return Ok(rational_rde::degree_at_infinity(value));
    };
    let numerator = split_off(&value.num, p)?.0;
    let denominator = split_off(&value.den, p)?.0;
    Ok(Some(
        denominator.checked_sub(numerator).ok_or(RdeError::Budget)?,
    ))
}

/// For y'=A y+f and v₀=eᵢ, let vₖ₊₁=vₖ'+vₖ A. Then
/// Dᵏ yᵢ = vₖ y + wₖ with w₀=0, wₖ₊₁=wₖ'+vₖ f.
/// If Σ αₖ vₖ = 0, the scalar forcing is Σ αₖ wₖ. Bound its
/// pole order without fixing any of the unknown upstream coefficients.
/// Differentiation adds at most one finite pole order and reduces
/// degree at infinity by at least one.
fn forcing_order(
    rows: &[Vec<Frac>],
    operator: &[Frac],
    forcing: &[Envelope],
    p: Option<&[Q]>,
) -> Checked<Option<i64>> {
    if rows.len().checked_add(1) != Some(operator.len()) {
        return Err(RdeError::Arithmetic);
    }
    let forcing = forcing
        .iter()
        .map(|value| {
            p.map_or(Ok(value.growth), |factor| {
                Ok(split_off(&value.denominator, factor)?.0)
            })
        })
        .collect::<Checked<Vec<_>>>()?;
    let shift = if p.is_some() { 1 } else { -1 };
    let mut previous: Option<i64> = None;
    let mut bound = None;
    for (row, alpha) in rows.iter().zip(operator.iter().skip(1)) {
        let mut current = previous
            .map(|k| k.checked_add(shift).ok_or(RdeError::Budget))
            .transpose()?;
        for (entry, &degree) in row.iter().zip(&forcing) {
            if let Some(k) = order(entry, p)? {
                current = current.max(Some(k.checked_add(degree).ok_or(RdeError::Budget)?));
            }
        }
        if let (Some(k), Some(a)) = (current, order(alpha, p)?) {
            bound = bound.max(Some(k.checked_add(a).ok_or(RdeError::Budget)?));
        }
        previous = current;
    }
    Ok(bound)
}

/// A strongly connected block uses a homogeneous scalar annihilator per
/// coordinate, independent of the as-yet unknown external forcing.
fn coupled(
    matrix: &[Vec<Frac>],
    forcing: &[Envelope],
) -> Checked<Vec<Bound>> {
    let mut denominator = vec![x::one()];
    for entry in matrix.iter().flatten() {
        check_fraction(entry)?;
        denominator = include_denominator(&denominator, &entry.den)?;
    }
    for value in forcing {
        denominator = include_denominator(&denominator, &value.denominator)?;
    }
    let factors = denominator_factors(&denominator)?;
    par::try_map_indexed(matrix.len(), grain(matrix.len()), |i| {
        let mut rows = Vec::new();
        let operator = annihilator_rows(matrix, i, |row| rows.push(row.to_vec()))?;
        coordinate_with_forcing(&operator, &factors, |place| {
            forcing_order(&rows, &operator, forcing, place)
        })
    })
}

fn grain(n: usize) -> usize {
    if crate::execution::nested_thread_limit(n) > 1 {
        3
    } else {
        usize::MAX
    }
}

fn section(
    indices: &[usize],
    a: &[Vec<Frac>],
    b: &[Frac],
    incoming: &[Vec<Edge<'_>>],
    known: &[Option<Bound>],
) -> Checked<Vec<Bound>> {
    let envelope = |i: usize| -> Checked<Envelope> {
        forcing_bound(
            check(b.get(i))?,
            check(incoming.get(i).map(Vec::as_slice))?,
            known,
        )
    };
    if let &[i] = indices {
        let diagonal = check(a.get(i).and_then(|row| row.get(i)))?;
        return Ok(vec![scalar(diagonal, envelope(i)?)?]);
    }
    let matrix = indices
        .iter()
        .map(|&i| {
            let row = check(a.get(i))?;
            indices
                .iter()
                .map(|&j| check(row.get(j)).cloned())
                .collect::<Checked<Vec<_>>>()
        })
        .collect::<Checked<Vec<_>>>()?;
    let forcing = indices
        .iter()
        .copied()
        .map(envelope)
        .collect::<Checked<Vec<_>>>()?;
    coupled(&matrix, &forcing)
}

/// Scalar triangular reduction for a general RDE. Cyclic systems proceed
/// through the existing local-matrix and scalar annihilator routes.
pub(super) fn bounds(
    a: &[Vec<Frac>],
    b: &[Frac],
) -> Checked<Option<Vec<Bound>>> {
    propagate(a, b, false)
}

/// A wide tensor orbit can be reduced when each strongly connected block
/// individually satisfies the annihilator dimension budget.
pub(super) fn blocks(
    a: &[Vec<Frac>],
    b: &[Frac],
) -> Checked<Vec<Bound>> {
    check(propagate(a, b, true)?)
}

fn propagate(
    a: &[Vec<Frac>],
    b: &[Frac],
    allow_blocks: bool,
) -> Checked<Option<Vec<Bound>>> {
    let n = b.len();
    let mut incoming = a
        .iter()
        .enumerate()
        .map(|(i, row)| {
            row.iter()
                .enumerate()
                .filter(|(j, entry)| *j != i && !entry.is_zero())
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    // The dependency graph here is transposed. Its SCC partition is unchanged.
    let labels = check(crate::kernels::graph::strongly_connected_by(
        &incoming,
        |edge| edge.0,
    ))?;
    let mut groups = std::collections::BTreeMap::<usize, Vec<usize>>::new();
    for (i, (&label, row)) in labels.iter().zip(&mut incoming).enumerate() {
        row.retain(|(j, _)| labels.get(*j) != Some(&label));
        let group = groups.entry(label).or_default();
        if !group.is_empty() && !allow_blocks {
            return Ok(None);
        }
        if group.len() >= MAX_DIMENSION {
            return Err(RdeError::Budget);
        }
        group.push(i);
    }
    let mut pending = groups.into_values().collect::<Vec<_>>();
    let mut known = (0..n).map(|_| None).collect::<Vec<_>>();
    while !pending.is_empty() {
        checkpoint()?;
        let (ready, waiting): (Vec<_>, Vec<_>) = pending.into_iter().partition(|group| {
            group.iter().all(|&i| {
                incoming.get(i).is_some_and(|edges| {
                    edges
                        .iter()
                        .all(|&(j, _)| known.get(j).is_some_and(Option::is_some))
                })
            })
        });
        if ready.is_empty() {
            return Err(RdeError::Arithmetic);
        }
        let next = par::try_map_indexed(ready.len(), grain(ready.len()), |slot| {
            section(check(ready.get(slot))?, a, b, &incoming, &known)
        })?;
        for (indices, bounds) in ready.into_iter().zip(next) {
            for (i, bound) in indices.into_iter().zip(bounds) {
                *check(known.get_mut(i))? = Some(bound);
            }
        }
        pending = waiting;
    }
    Ok(known.into_iter().collect())
}

#[cfg(test)]
mod tests {
    use super::super::Constraint;
    use super::super::SystemInconsistency;
    use super::super::solve_constrained;
    use super::super::solve_primitive;
    use super::*;

    fn q(n: i64) -> Q {
        Q::from_integer(n.into())
    }

    #[test]
    fn propagates_coincident_poles_and_retains_homogeneous_freedom() {
        // y1' = -2 y1/x, y0' = y1/x^2. The constraint chooses
        // y1=3/x², hence y0=-1/x³ up to an additive constant.
        let x = Frac::polynomial(&[q(0), q(1)]);
        let inv = Frac::constant(q(1)).div(&x).unwrap();
        let inv2 = inv.mul(&inv).unwrap();
        let a = vec![
            vec![Frac::zero(), inv2.clone()],
            vec![Frac::zero(), inv.scale_poly(&[q(-2)]).unwrap()],
        ];
        let b = vec![Frac::zero(); 2];
        let section = bounds(&a, &b).unwrap().unwrap();
        assert_eq!(
            section.first().unwrap().denominator,
            vec![q(0), q(0), q(0), q(1)]
        );
        let selected = inv2.scale_poly(&[q(3)]).unwrap();
        let constraint = Constraint {
            coefficients: vec![Frac::zero(), Frac::constant(q(1))],
            value: selected.clone(),
        };
        let solution = solve_constrained(&a, &b, &[constraint]).unwrap().unwrap();
        assert_eq!(solution.last(), Some(&selected));
        assert_eq!(
            solution.first().unwrap().derivative().unwrap(),
            inv2.mul(&selected).unwrap()
        );
    }

    #[test]
    fn triangular_inconsistency_replays_and_cycles_decline() {
        let inv = Frac::new(&[q(1)], &[q(0), q(1)]).unwrap();
        let mut a = vec![vec![Frac::zero(); 3]; 3];
        a[1][0] = Frac::constant(q(1));
        a[2][1] = Frac::constant(q(1));
        let b = vec![inv, Frac::zero(), Frac::zero()];
        let proof = SystemInconsistency::prove(&a, &b, &[]).unwrap().unwrap();
        assert!(proof.check(&a, &b, &[]).unwrap());
        assert!(!proof.check(&a, &vec![Frac::zero(); 3], &[]).unwrap());
        a[0][2] = Frac::constant(q(1));
        assert!(bounds(&a, &b).unwrap().is_none());
    }

    #[test]
    fn coupled_block_inherits_unknown_upstream_poles() {
        // y₂=x^-2 can force poles at orders three and two inside
        // y₀'=y₁+y₂/x²-1/(6x²), y₁'=y₀. The visible forcing alone
        // has order two and cannot justify the correct finite section.
        let inv = Frac::new(&[q(1)], &[q(0), q(1)]).unwrap();
        let inv2 = inv.mul(&inv).unwrap();
        let inv3 = inv.mul(&inv2).unwrap();
        let a = vec![
            vec![Frac::zero(), Frac::constant(q(1)), inv2.clone()],
            vec![Frac::constant(q(1)), Frac::zero(), Frac::zero()],
            vec![
                Frac::zero(),
                Frac::zero(),
                inv.scale_poly(&[q(-2)]).unwrap(),
            ],
        ];
        let b = vec![
            inv2.scale_poly(&[q(-1) / q(6)]).unwrap(),
            Frac::zero(),
            Frac::zero(),
        ];
        let section = blocks(&a, &b).unwrap();
        assert!(x::div_exact(&section[0].denominator, &inv3.den).is_some());
        assert!(x::div_exact(&section[1].denominator, &inv2.den).is_some());
        let chosen = Constraint {
            coefficients: vec![Frac::zero(), Frac::zero(), Frac::constant(q(1))],
            value: inv2,
        };
        let solution = super::super::solve_bounded(&a, &b, &[chosen], &section)
            .unwrap()
            .unwrap();
        assert_eq!(
            solution.first(),
            Some(&inv3.scale_poly(&[q(-1) / q(3)]).unwrap())
        );
    }

    #[test]
    fn wide_wavefront_matches_single_worker() {
        let n = super::super::MAX_DIMENSION + 3;
        let mut a = vec![vec![Frac::zero(); n]; n];
        let mut b = vec![Frac::constant(q(1)); n];
        for entry in a.last_mut().unwrap().iter_mut().take(n - 1) {
            *entry = Frac::constant(q(1));
        }
        *b.last_mut().unwrap() = Frac::zero();
        let serial = crate::execution::with_scoped_pool(Some(1), || solve_primitive(&a, &b))
            .unwrap()
            .unwrap();
        let parallel = crate::execution::with_scoped_pool(Some(3), || solve_primitive(&a, &b))
            .unwrap()
            .unwrap();
        assert_eq!(serial, parallel);
        assert_eq!(
            serial
                .last()
                .unwrap()
                .derivative()
                .unwrap()
                .derivative()
                .unwrap(),
            Frac::constant(q(i64::try_from(n - 1).unwrap()))
        );
    }
}
