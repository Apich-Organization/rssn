//! Field admission for a scoped non-elementarity claim. A checked
//! irreducible specialization is a fast witness. The finite fallback uses
//! Kronecker substitution plus exhaustive reconstruction of possible
//! monic factors in `Q[x,Y]`.

#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    reason = "the indices are bounded by checked polynomial degrees and exact subset limits"
)]

use num_traits::One;
use num_traits::Zero;

use crate::rules::poly::univariate::QPoly;
use crate::rules::poly::univariate::{
    self as poly,
};

use super::Curve;
use super::Q;
use super::Stop;
use super::checkpoint;

#[derive(Clone, Debug, Eq, PartialEq)]
enum Proof {
    SmoothPlane,
    Specialization(i64),
    Kronecker,
}

/// The supplied monic polynomial is irreducible in `Q(x)[Y]`.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super::super::super) struct FieldProof(Proof);

impl FieldProof {
    /// A finite checked search when the coefficient arithmetic and budget
    /// suffice. `None` means reducibility was demonstrated.
    pub(in super::super::super::super) fn prove(
        curve: &Curve,
        limit: usize,
    ) -> Result<Option<Self>, Stop> {
        checkpoint()?;
        if curve.plane_model().is_some() {
            return Ok(Some(Self(Proof::SmoothPlane)));
        }
        let defining = &curve.defining;
        if defining.first().is_none_or(Vec::is_empty) {
            return Ok(None);
        }
        if defining
            .iter()
            .try_fold(0usize, |n, poly| n.checked_add(poly.len()))
            .ok_or(Stop::Budget)?
            > limit
        {
            return Err(Stop::Budget);
        }
        for x in [0, 1, -1, 2, -2, 3, -3] {
            if specializes_irreducibly(defining, x)? == Some(true) {
                return Ok(Some(Self(Proof::Specialization(x))));
            }
        }
        if reducible_by_kronecker(defining, limit)? {
            Ok(None)
        } else {
            Ok(Some(Self(Proof::Kronecker)))
        }
    }

    /// Rechecks field admission for the concrete curve model.
    pub(in super::super::super::super) fn check(
        &self,
        curve: &Curve,
        limit: usize,
    ) -> Result<bool, Stop> {
        let defining = &curve.defining;
        if defining
            .iter()
            .try_fold(0usize, |n, poly| n.checked_add(poly.len()))
            .ok_or(Stop::Budget)?
            > limit
        {
            return Err(Stop::Budget);
        }
        match self.0 {
            | Proof::SmoothPlane => Ok(curve.plane_model().is_some()),
            | Proof::Specialization(x) => Ok(specializes_irreducibly(defining, x)? == Some(true)),
            | Proof::Kronecker => Ok(!reducible_by_kronecker(defining, limit)?),
        }
    }
}

fn specializes_irreducibly(
    defining: &[QPoly],
    x: i64,
) -> Result<Option<bool>, Stop> {
    checkpoint()?;
    let x = Q::from_integer(x.into());
    let specialized: Vec<_> = defining
        .iter()
        .map(|coef| coef.iter().rev().fold(Q::zero(), |sum, c| sum * &x + c))
        .collect();
    let factored = poly::factor_checked(&specialized);
    checkpoint()?;
    Ok(factored
        .map(|(_, factors)| matches!(factors.as_slice(),[(only,1)] if only.len()==defining.len())))
}

fn reducible_by_kronecker(
    defining: &[QPoly],
    limit: usize,
) -> Result<bool, Stop> {
    checkpoint()?;
    let degree_y = defining.len().checked_sub(1).ok_or(Stop::Unsupported)?;
    let stride = defining
        .iter()
        .map(Vec::len)
        .max()
        .ok_or(Stop::Unsupported)?;
    let degree = degree_y.checked_mul(stride).ok_or(Stop::Budget)?;
    let length = degree.checked_add(1).ok_or(Stop::Budget)?;
    if length > limit {
        return Err(Stop::Budget);
    }
    let mut encoded = vec![Q::zero(); length];
    for (j, coefficient) in defining.iter().enumerate() {
        let offset = j * stride;
        for (i, c) in coefficient.iter().enumerate() {
            *encoded.get_mut(offset + i).ok_or(Stop::Arithmetic)? = c.clone();
        }
    }
    if !encoded.last().is_some_and(One::is_one) {
        return Err(Stop::Arithmetic);
    }
    let factored = poly::factor_checked(&encoded);
    checkpoint()?;
    let (_, factors) = factored.ok_or(Stop::Unsupported)?;
    let factors: Vec<_> = factors
        .into_iter()
        .map(|(factor, count)| {
            let q: Vec<_> = factor.into_iter().map(Q::from_integer).collect();
            (poly::monic(&q), count)
        })
        .collect();
    let mut total_degree = 0usize;
    let mut product = vec![Q::one()];
    for (factor, exponent) in &factors {
        let contribution = (factor.len() - 1)
            .checked_mul(*exponent as usize)
            .ok_or(Stop::Budget)?;
        total_degree = total_degree.checked_add(contribution).ok_or(Stop::Budget)?;
        product = poly::mul(&product, &super::rational::pow(factor, *exponent));
    }
    if total_degree != degree || product != encoded {
        return Err(Stop::Arithmetic);
    }
    let search = Subsets {
        encoded: &encoded,
        stride,
        degree,
        factors: &factors,
    };
    let mut remaining = limit;
    search.visit(0, vec![Q::one()], &mut remaining)
}

struct Subsets<'a> {
    encoded: &'a [Q],
    stride: usize,
    degree: usize,
    factors: &'a [(QPoly, u32)],
}

impl Subsets<'_> {
    fn visit(
        &self,
        index: usize,
        mut candidate: QPoly,
        remaining: &mut usize,
    ) -> Result<bool, Stop> {
        checkpoint()?;
        *remaining = remaining.checked_sub(1).ok_or(Stop::Budget)?;
        let degree = candidate.len() - 1;
        if degree >= self.degree {
            return Ok(false);
        }
        let Some((factor, exponent)) = self.factors.get(index) else {
            if degree == 0 || !degree.is_multiple_of(self.stride) {
                return Ok(false);
            }
            let (complement, remainder) =
                poly::divrem(self.encoded, &candidate).ok_or(Stop::Arithmetic)?;
            if !remainder.is_empty() || complement.len() < 2 {
                return Err(Stop::Arithmetic);
            }
            // Both pieces are monic in Y. Actual bivariate factors cannot
            // have their X degrees sum beyond deg_X(P). Below that bound
            // this substitution is injective on their product.
            let x_degree = |q: &[Q]| {
                q.iter()
                    .enumerate()
                    .filter(|(_, c)| !c.is_zero())
                    .map(|(i, _)| i % self.stride)
                    .max()
                    .unwrap_or(0)
            };
            return Ok(x_degree(&candidate) + x_degree(&complement) < self.stride);
        };
        for power in 0..=*exponent {
            if self.visit(index + 1, candidate.clone(), remaining)? {
                return Ok(true);
            }
            if power != *exponent {
                candidate = poly::mul(&candidate, factor);
            }
        }
        Ok(false)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(values: &[i32]) -> QPoly {
        values.iter().map(|&x| Q::from_integer(x.into())).collect()
    }

    #[test]
    fn complete_kronecker_reconstruction_distinguishes_a_separable_product() {
        let irreducible = vec![q(&[1]), q(&[0, 1]), vec![], q(&[1])];
        assert_eq!(reducible_by_kronecker(&irreducible, 500), Ok(false));
        // (Y+1)*(Y²+x) has factors whose X degrees add to 1 without a carry.
        let reducible = vec![q(&[0, 1]), q(&[0, 1]), q(&[1]), q(&[1])];
        assert_eq!(reducible_by_kronecker(&reducible, 500), Ok(true));
        assert_eq!(reducible_by_kronecker(&irreducible, 4), Err(Stop::Budget));
    }
}
