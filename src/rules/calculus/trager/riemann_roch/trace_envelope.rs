//! Candidate envelope for a monic integral generator in an arbitrary finite
//! separable extension of `Q(x)`. Local constraints are supplied by the
//! normalized place layer that uses the envelope.

#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    reason = "coordinate polynomial lengths and support degrees are verified on construction"
)]

use num_traits::One;
use num_traits::Zero;

use crate::rules::poly::univariate as poly;
use crate::rules::poly::univariate::QPoly;

use super::super::field::Element;
use super::super::field::Extension;
use super::super::field::common_denominator;
use super::super::reduction::Budget;
use super::Frac;
use super::Q;
use super::Stop;
use super::checkpoint;
use super::coefficients::Coefficients;
use super::coefficients::Rational;
use super::rational;

/// The exact trace-coordinate candidate space for the given polar bounds.
/// Its columns can have extraneous poles before the caller applies the
/// normalized local constraints.
pub(in super::super) struct TraceEnvelope<'a> {
    extension: &'a Extension,
    pole_clearer: QPoly,
    lengths: Vec<usize>,
    basis: Vec<Element>,
    potential_finite_poles: QPoly,
    columns: usize,
}

impl<'a> TraceEnvelope<'a> {
    /// `pole_clearer` is a monic polynomial `B` such that `B*f` is integral
    /// at every finite place for every sought function. `infinity_clearance`
    /// is an exponent `k` such that `t^k*f` is integral at every infinity
    /// place, where `t=1/x`. These are supplied by the verified pole table.
    /// The envelope includes every function that meets those premises.
    pub(in super::super) fn new(
        extension: &'a Extension,
        pole_clearer: &[Q],
        infinity_clearance: usize,
        budget: Budget,
    ) -> Result<Self, Stop> {
        checkpoint()?;
        if !pole_clearer.last().is_some_and(One::is_one)
            || pole_clearer.iter().any(|q| !Rational.admits(q))
        {
            return Err(Stop::Unsupported);
        }
        let base_degree = pole_clearer.len() - 1;
        if base_degree > budget.entries || extension.degree() > budget.columns {
            return Err(Stop::Budget);
        }
        let infinity_scale = extension.infinity_scale();
        // Since t^s*Y and t^k*f are integral across the reciprocal chart,
        // Tr(B*f*Y^j) has a pole at infinity of order at most deg B+k+j*s.
        let lengths = (0..extension.degree())
            .map(|j| {
                j.checked_mul(infinity_scale)
                    .and_then(|d| d.checked_add(infinity_clearance))
                    .and_then(|d| d.checked_add(base_degree))
                    .and_then(|d| d.checked_add(1))
                    .ok_or(Stop::Budget)
            })
            .collect::<Result<Vec<_>, _>>()?;
        let dual = (0..extension.degree())
            .map(|j| {
                checkpoint()?;
                extension.trace_dual(j).ok_or(Stop::Arithmetic)
            })
            .collect::<Result<Vec<_>, _>>()?;
        Self::with_basis(extension, pole_clearer, lengths, dual, budget)
    }

    /// At finite places the power basis is integral, so B*f has polynomial
    /// coefficients in Y. In the reciprocal chart, t^s*Y is integral and
    /// its trace dual is made integral by multiplying by the discriminant
    /// of that chart. Tracing against this scaled dual gives individual
    /// polynomial degree bounds even when there is ramification at infinity.
    pub(super) fn integral_power_basis(
        extension: &'a Extension,
        pole_clearer: &[Q],
        infinity_clearance: usize,
        infinity_discriminant_order: usize,
        budget: Budget,
    ) -> Result<Self, Stop> {
        if !pole_clearer.last().is_some_and(One::is_one) {
            return Err(Stop::Unsupported);
        }
        let width = pole_clearer
            .len()
            .checked_add(infinity_clearance)
            .and_then(|width| width.checked_add(infinity_discriminant_order))
            .ok_or(Stop::Budget)?;
        let scale = extension.infinity_scale();
        let lengths = (0..extension.degree())
            .map(|j| width.saturating_sub(j.saturating_mul(scale)))
            .collect();
        let basis = (0..extension.degree())
            .map(|j| {
                let mut element = vec![Frac::zero(); j];
                element.push(Frac::constant(Q::one()));
                extension.element(element).ok_or(Stop::Arithmetic)
            })
            .collect::<Result<Vec<_>, _>>()?;
        Self::with_basis(extension, pole_clearer, lengths, basis, budget)
    }

    fn with_basis(
        extension: &'a Extension,
        pole_clearer: &[Q],
        lengths: Vec<usize>,
        basis: Vec<Element>,
        budget: Budget,
    ) -> Result<Self, Stop> {
        let base_degree = pole_clearer.len() - 1;
        let columns = lengths
            .iter()
            .try_fold(0usize, |total, &count| total.checked_add(count))
            .ok_or(Stop::Budget)?;
        if columns > budget.columns {
            return Err(Stop::Budget);
        }
        let common = common_denominator(basis.iter().flat_map(Element::coefficients))
            .ok_or(Stop::Arithmetic)?;
        if base_degree
            .checked_add(common.len() - 1)
            .ok_or(Stop::Budget)?
            > budget.entries
        {
            return Err(Stop::Budget);
        }
        let finite_denominator = poly::mul(pole_clearer, &common);
        let square = poly::gcd(&finite_denominator, &poly::derivative(&finite_denominator));
        let potential_finite_poles =
            rational::div_exact(&finite_denominator, &square).ok_or(Stop::Arithmetic)?;
        Ok(Self {
            extension,
            pole_clearer: pole_clearer.to_vec(),
            lengths,
            basis,
            potential_finite_poles,
            columns,
        })
    }

    /// Coefficient counts for the successive trace-coordinate polynomials.
    pub(in super::super) fn lengths(&self) -> &[usize] {
        &self.lengths
    }

    /// Total number of candidate columns.
    pub(in super::super) const fn columns(&self) -> usize {
        self.columns
    }

    /// A square-free polynomial covering finite poles of every candidate
    /// column. The caller also checks every place in the target divisor and
    /// every place over infinity.
    pub(in super::super) fn potential_finite_poles(&self) -> &[Q] {
        &self.potential_finite_poles
    }

    /// One exact column, for constructing normalized local Laurent rows.
    pub(in super::super) fn column(
        &self,
        coordinate: usize,
        power: usize,
    ) -> Result<Element, Stop> {
        if self
            .lengths
            .get(coordinate)
            .is_none_or(|&length| power >= length)
        {
            return Err(Stop::Unsupported);
        }
        let mut polynomial = vec![Q::zero(); power + 1];
        polynomial[power] = Q::one();
        self.term(coordinate, &polynomial)
    }

    /// Reconstructs `sum_j T_j * dual_j / B` over the supplied extension.
    /// Coefficients are ordered first by `j` and then by ascending power.
    pub(in super::super) fn reconstruct(
        &self,
        mut coordinates: &[Q],
    ) -> Result<Element, Stop> {
        if coordinates.len() != self.columns || coordinates.iter().any(|q| !Rational.admits(q)) {
            return Err(Stop::Unsupported);
        }
        let mut output = Element::default();
        for (index, &length) in self.lengths.iter().enumerate() {
            checkpoint()?;
            let (mut current, rest) = coordinates.split_at(length);
            while current.last().is_some_and(Zero::is_zero) {
                current = &current[..current.len() - 1];
            }
            if !current.is_empty() {
                output = self
                    .extension
                    .add(&output, &self.term(index, current)?)
                    .ok_or(Stop::Arithmetic)?;
            }
            coordinates = rest;
        }
        Ok(output)
    }

    fn term(
        &self,
        index: usize,
        polynomial: &[Q],
    ) -> Result<Element, Stop> {
        let coefficient = Frac::new(polynomial, &self.pole_clearer).ok_or(Stop::Arithmetic)?;
        self.extension
            .scale(&self.basis[index], &coefficient)
            .ok_or(Stop::Arithmetic)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(values: &[i32]) -> Vec<Q> {
        values
            .iter()
            .map(|&value| Q::from_integer(value.into()))
            .collect()
    }

    #[test]
    fn integral_charts_have_no_apparent_finite_poles_and_drop_inverse_powers_at_infinity() {
        let extension =
            Extension::new(vec![q(&[0, 3]), q(&[-1, 0, -1]), Vec::new(), q(&[1])]).unwrap();
        let envelope = TraceEnvelope::integral_power_basis(
            &extension,
            &q(&[0, 0, 0, 0, 1]),
            0,
            0,
            Budget::default(),
        )
        .unwrap();
        assert_eq!(envelope.lengths(), &[5, 4, 3]);
        assert_eq!(envelope.potential_finite_poles(), &q(&[0, 1]));
        assert!(envelope.column(2, 3).is_err());
    }

    #[test]
    fn trace_dual_recovers_a_general_cubic_with_finite_and_infinite_pole_bounds() {
        // Y^3+xY+1=0 gives Tr(Y)=0, Tr(Y²)=-2x, Tr(Y³)=-3.
        let extension = Extension::new(vec![q(&[1]), q(&[0, 1]), Vec::new(), q(&[1])]).unwrap();
        let b = q(&[-1, 0, 1]);
        let envelope = TraceEnvelope::new(&extension, &b, 0, Budget::default()).unwrap();
        assert_eq!(envelope.lengths(), &[3, 4, 5]);
        let traces = q(&[0, 0, 0, 0, -2, 0, 0, -3, 0, 0, 0, 0]);
        let expected = extension
            .scale(&extension.generator(), &Frac::new(&q(&[1]), &b).unwrap())
            .unwrap();
        assert_eq!(envelope.reconstruct(&traces), Ok(expected));
        assert_eq!(envelope.columns(), 12);
    }

    #[test]
    fn candidate_pole_set_covers_the_separant_even_if_the_base_clearer_is_one() {
        let extension = Extension::new(vec![q(&[1]), q(&[0, 1]), Vec::new(), q(&[1])]).unwrap();
        let envelope = TraceEnvelope::new(&extension, &q(&[1]), 1, Budget::default()).unwrap();
        assert_eq!(envelope.lengths(), &[2, 3, 4]);
        let support = envelope.potential_finite_poles();
        assert_eq!(support, &poly::monic(&q(&[27, 0, 0, 4])));
        let top_dual = envelope.column(2, 0).unwrap();
        assert_eq!(top_dual, extension.trace_dual(2).unwrap());
        let (num, den) = top_dual.over_common_denominator().unwrap();
        assert_ne!(num, Vec::<QPoly>::new());
        assert_eq!(den, support);
    }
}
