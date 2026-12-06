//! An exact sufficient obstruction on a compact algebraic curve.
//!
//! At a finite place over p, the differential is regular precisely when
//! p*f has positive valuation there. At infinity use -x*f. Newton's
//! identities say an algebraic element has positive valuation at every
//! place above a base place when all its power traces vanish modulo
//! that place. Thus a trace of f^j must have finite poles of order < j
//! and decay faster than x^(-j) at infinity.

use super::Element;
use super::Extension;
use super::poly;
use super::tower_rde;
use crate::rules::poly::univariate;

const MAX_DEGREE: usize = 192;

/// A nonzero holomorphic differential admits no elementary primitive.
/// In Liouville's decomposition the exact term would have to be
/// everywhere regular, hence constant. A sum of logarithmic derivatives
/// with zero residues vanishes after resolving its Q-linearly independent
/// constant weights and combining the principal divisors for each weight.
pub(super) fn certifies(
    extension: &Extension<'_>,
    f: &Element,
) -> Option<bool> {
    if f.is_zero() {
        return Some(false);
    }
    power_traces(extension, f, |trace, order| {
        if trace.is_zero() {
            return Some(true);
        }
        let regular_at_infinity = trace.num.len().checked_add(order)? < trace.den.len();
        let regular_at_finite_places = univariate::square_free(&trace.den)
            .iter()
            .all(|(_, pole)| (*pole as usize) < order);
        Some(regular_at_infinity && regular_at_finite_places)
    })
}

/// Applies a valuation test to the first n power traces. Newton's
/// identities over a characteristic-zero residue field turn these
/// into the corresponding coefficient tests for the characteristic
/// polynomial, without constructing its multiplication matrix.
pub(super) fn power_traces(
    extension: &Extension<'_>,
    f: &Element,
    mut test: impl FnMut(&crate::rules::calculus::algebraic_field::Frac, usize) -> Option<bool>,
) -> Option<bool> {
    let degree = poly::degree(&extension.modulus)?;
    let mut power = f.clone();
    for order in 1..=degree {
        crate::cancellation::checkpoint().ok()?;
        for component in &power.0 {
            let frac = tower_rde::as_fraction(component)?;
            if frac.num.len().max(frac.den.len()).saturating_sub(1) > MAX_DEGREE {
                return None;
            }
        }
        let trace = tower_rde::as_fraction(&extension.trace(&power)?)?;
        if !test(&trace, order)? {
            return Some(false);
        }
        if order < degree {
            power = extension.mul(&power, f)?;
        }
    }
    Some(true)
}
