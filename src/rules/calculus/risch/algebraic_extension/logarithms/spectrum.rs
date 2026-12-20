//! Projected logarithmic residues without a choice of integral basis.
//!
//! Suppose f dx = c dlog(v) with c rational. Above a finite prime p,
//! let e be the ramification index and m = ord(v). In a local parameter
//! t, p = t^e u and v = t^m w with u,w units. Consequently
//!
//! ```text
//!     (p/p') f = c (dlog v)/(dlog p)  →  c m/e.
//! ```
//!
//! At infinity the corresponding element is -x f. Its characteristic
//! polynomial specializes even at a singularity of the power basis:
//! its roots are the projected residues repeated with local degrees.
//! Recover it by Newton identities from specialized power traces.
//!
//! For a rational logarithmic weight, every nonzero projected residue
//! contributes a strictly positive square to the second moment. Thus
//! double poles of Tr(f²) locate *all* candidate finite fibers, including
//! pairs of opposite residues invisible to Tr(f). This implication is
//! used only to propose scales. The caller still proves Dv/v = f/c.

#![allow(
    clippy::single_call_fn,
    clippy::arithmetic_side_effects,
    reason = "exact Newton sums and local coefficient arithmetic with checked nonzero divisors"
)]

use super::super::holomorphic;
use super::Coeff;
use super::Element;
use super::Extension;
use super::Frac;
use super::MAX_DEGREE;
use super::Q;
use super::rational;
use super::univariate;

/// Recover the rational spectrum from Tr(h), ..., Tr(h^n). With
/// `char_h(T) = T^n + c_1 T^(n-1) + ...` the recursion is
/// `k c_k = -∑_{i=1}^k c_{k-i} Tr(h^i)`.
fn roots(moments: &[Q]) -> Option<Vec<Q>> {
    let mut coefficients = vec![Q::one()];
    for k in 1..=moments.len() {
        let sum = coefficients
            .iter()
            .rev()
            .zip(moments)
            .fold(Q::zero(), |sum, (c, power)| sum + c * power);
        coefficients.push(-sum / Q::from_integer(k.into()));
    }
    coefficients.reverse();
    let mut roots = Vec::new();
    for (factor, _) in univariate::factor_checked(&coefficients)?.1 {
        let [constant, linear] = factor.as_slice() else {
            // A nonsplit characteristic polynomial cannot supply a
            // complete rational spectrum. Never infer a negative result.
            return None;
        };
        let root = Q::new(-constant, linear.clone());
        if !root.is_zero() {
            roots.push(root);
        }
    }
    Some(roots)
}

/// Specialize Tr(f^j) p^j / (p')^j modulo p. Strip the denominator one
/// p at a time to avoid constructing p^j. A remaining factor p makes
/// inversion fail, as required for a pole of order greater than j.
fn finite(
    traces: &[Frac],
    prime: &[Q],
) -> Option<Vec<Q>> {
    let derivative = univariate::derivative(prime);
    let inverse = rational::inverse_mod(&derivative, prime)?;
    let mut scale = vec![Q::one()];
    let mut moments = Vec::with_capacity(traces.len());
    for (index, trace) in traces.iter().enumerate() {
        crate::cancellation::checkpoint().ok()?;
        scale = rational::rem(&univariate::mul(&scale, &inverse), prime)?;
        let mut denominator = trace.den.clone();
        let mut lower_order = false;
        for _ in 0..=index {
            let (quotient, remainder) = univariate::divrem(&denominator, prime)?;
            if !remainder.is_empty() {
                lower_order = true;
                break;
            }
            denominator = quotient;
        }
        if lower_order {
            moments.push(Q::zero());
            continue;
        }
        let unit = rational::inverse_mod(&denominator, prime)?;
        let numerator = rational::rem(&trace.num, prime)?;
        let value = rational::rem(&univariate::mul(&numerator, &unit), prime)?;
        let value = rational::rem(&univariate::mul(&value, &scale), prime)?;
        match value.as_slice() {
            | [] => moments.push(Q::zero()),
            | [c] => moments.push(c.clone()),
            | _ => return None,
        }
    }
    roots(&moments)
}

/// Specialize Tr(f^j)(-x)^j at infinity via leading coefficients.
fn infinity(traces: &[Frac]) -> Option<Vec<Q>> {
    let mut moments = Vec::with_capacity(traces.len());
    for (index, trace) in traces.iter().enumerate() {
        let order = index.checked_add(1)?;
        if trace.is_zero() || trace.num.len().checked_add(order)? < trace.den.len() {
            moments.push(Q::zero());
        } else if trace.num.len().checked_add(order)? == trace.den.len() {
            let value = trace.num.last()? / trace.den.last()?;
            moments.push(if order.is_multiple_of(2) {
                value
            } else {
                -value
            });
        } else {
            return None;
        }
    }
    roots(&moments)
}

pub(super) fn projected_residues(
    extension: &Extension<'_>,
    f: &Element,
) -> Option<Vec<Q>> {
    let mut traces = Vec::new();
    if !holomorphic::power_traces(extension, f, |trace, order| {
        if !trace.is_zero() && trace.num.len().checked_add(order)? > trace.den.len() {
            return Some(false);
        }
        traces.push(trace.clone());
        Some(true)
    })? {
        return None;
    }
    let second = traces.get(1)?;
    let mut residues = infinity(&traces)?;
    for (support, multiplicity) in univariate::square_free(&second.den) {
        if multiplicity > 2 {
            return None;
        }
        if multiplicity != 2 {
            continue;
        }
        if support.len().saturating_sub(1) > MAX_DEGREE {
            return None;
        }
        for (factor, _) in univariate::factor_checked(&support)?.1 {
            crate::cancellation::checkpoint().ok()?;
            let prime =
                univariate::monic(&factor.into_iter().map(Q::from_integer).collect::<Vec<_>>());
            residues.extend(finite(&traces, &prime)?);
        }
    }
    Some(residues)
}
