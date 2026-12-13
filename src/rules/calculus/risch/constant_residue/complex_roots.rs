//! Real univariate representations of conjugate algebraic roots.
//!
//! Write r = u + i√w and divide Im p(r) by √w. For squarefree p,
//! the equations for these two components are in bijection with unordered
//! pairs of distinct geometric roots. Their coordinates are
//! u=(r+s)/2 and w=−(r−s)²/4, so w=0 never occurs. The change of
//! coordinates has nonzero Jacobian at every solution, and the original
//! roots are simple. A separating projection T=u+c*w therefore has
//! resultant of degree n(n−1)/2 with simple roots. Both eliminated W
//! polynomials have constant nonzero leading coefficient for c≠0, so
//! there are no roots introduced by degree drops at finite T.
//!
//! We factor this one resultant. Over each factor, the gcd in W recovers
//! w as a polynomial of T. Certified real root isolation then keeps the
//! exactly real embeddings with w>0. This represents both coordinates in
//! a single real number field for the subsequent logarithm rectification.
//! For a different resultant approach through the Cartesian product of
//! the two coordinate projections, see [Thiemann and Yamada, §6][paper].
//!
//! [paper]: https://isafor-ceta.uibk.ac.at/papers/algebraic.pdf

use num_bigint::BigInt;
use num_traits::Signed;

use super::Extension;
use crate::rules::calculus::risch::Q;
use crate::rules::calculus::risch::elem::Coeff;
use crate::rules::calculus::risch::elem::Elem;
use crate::rules::calculus::risch::poly;
use crate::rules::poly::algebra::isolate;
use crate::rules::poly::algebra::refine_interval;
use crate::rules::poly::univariate::QPoly;
use crate::rules::poly::univariate::{
    self,
};

const MAX_PROJECTION_DEGREE: usize = 28;
const MAX_SEPARATING_SLOPES: usize = 12;
const MAX_SIGN_BITS: usize = 512;

/// The two coordinates `(u,w)` of an upper half plane root `u+i√w`.
/// Each selected real root of `parameter` supplies the two coordinates.
#[derive(Clone, Debug)]
pub(super) struct Embeddings {
    pub parameter: Vec<BigInt>,
    pub real: QPoly,
    pub imaginary_square: QPoly,
    pub indices: Vec<usize>,
}

pub(super) fn upper_half_plane(
    p: &[Q],
    real_count: usize,
) -> Option<Vec<Embeddings>> {
    let n = poly::degree(p)?;
    if n.checked_sub(real_count)? % 2 != 0 {
        return None;
    }
    let wanted = (n - real_count) / 2;
    if wanted == 0 {
        return Some(Vec::new());
    }
    if let [constant, linear, leading] = p {
        let center = -linear / (leading * Q::from_integer(2.into()));
        let center_squared = &center * &center;
        let height = constant / leading - center_squared;
        return height.is_positive().then_some(vec![Embeddings {
            parameter: vec![0.into(), 1.into()],
            real: poly::trim(vec![center]),
            imaginary_square: vec![height],
            indices: vec![0],
        }]);
    }
    let projection_degree = n.checked_mul(n - 1)? / 2;
    if projection_degree > MAX_PROJECTION_DEGREE {
        return None;
    }
    for c in 1..=MAX_SEPARATING_SLOPES {
        crate::cancellation::checkpoint().ok()?;
        let slope = Q::from_integer(c.into());
        let projection = interpolate(projection_degree, |t| {
            crate::cancellation::checkpoint().ok()?;
            let (real, imaginary) = components(p, t, &slope);
            univariate::resultant(&real, &imaginary)
        })?;
        if poly::degree(&projection) != Some(projection_degree)
            || poly::degree(&univariate::gcd(
                &projection,
                &univariate::derivative(&projection),
            )) != Some(0)
        {
            continue;
        }
        let mut output = Vec::new();
        let mut visited_degree = 0;
        for (factor, order) in univariate::factor(&projection).1 {
            crate::cancellation::checkpoint().ok()?;
            if order != 1 {
                return None;
            }
            visited_degree += poly::degree(
                &factor
                    .iter()
                    .cloned()
                    .map(Q::from_integer)
                    .collect::<QPoly>(),
            )?;
            if let Some(chart) = selected_embeddings(p, &slope, factor)? {
                output.push(chart);
            }
        }
        let count = output
            .iter()
            .map(|chart| chart.indices.len())
            .sum::<usize>();
        return (count == wanted && visited_degree == projection_degree).then_some(output);
    }
    None
}

fn selected_embeddings(
    p: &[Q],
    slope: &Q,
    parameter: Vec<BigInt>,
) -> super::super::CheckedSearch<Embeddings> {
    let polynomial: QPoly = parameter.iter().cloned().map(Q::from_integer).collect();
    let intervals = isolate(&polynomial);
    if intervals.is_empty() {
        return Some(None);
    }
    let modulus: Vec<_> = poly::monic(&polynomial)
        .into_iter()
        .map(Elem::Const)
        .collect();
    let t = Extension::new(vec![Elem::zero(), Elem::one()], Some(&modulus));
    let (real, imaginary) = components(p, &t, slope);
    let common = poly::checked_gcd(&real, &imaginary)?;
    let [constant, leading] = common.as_slice() else {
        return None;
    };
    let height = constant.neg().mul(&leading.inv()?);
    let center = t.sub(&height.mul(&Extension::from_q(slope)));
    let coefficients = |a: Extension<'_>| {
        a.coefficients
            .iter()
            .map(Coeff::as_q)
            .collect::<Option<QPoly>>()
    };
    let real = coefficients(center)?;
    let imaginary_square = coefficients(height)?;
    let mut indices = Vec::new();
    for (index, interval) in intervals.into_iter().enumerate() {
        if is_positive_at(&imaginary_square, &polynomial, interval)? {
            indices.push(index);
        }
    }
    Some((!indices.is_empty()).then_some(Embeddings {
        parameter,
        real,
        imaginary_square,
        indices,
    }))
}

/// `Re p(T-cW+i√W)` and `Im p(T-cW+i√W)/√W`, as polynomials in W.
fn components<F: Coeff>(
    p: &[Q],
    t: &F,
    slope: &Q,
) -> (Vec<F>, Vec<F>) {
    let coordinate = [t.clone(), F::from_q(&(-slope))];
    let w = [F::zero(), F::one()];
    let mut real = Vec::new();
    let mut imaginary = Vec::new();
    for coefficient in p.iter().rev() {
        let next_imaginary = poly::add(&real, &poly::mul(&imaginary, &coordinate));
        real = poly::sub(&poly::mul(&real, &coordinate), &poly::mul(&imaginary, &w));
        real = poly::add(&real, &[F::from_q(coefficient)]);
        imaginary = next_imaginary;
    }
    (real, imaginary)
}

fn interpolate(
    degree: usize,
    mut sample: impl FnMut(&Q) -> Option<Q>,
) -> Option<QPoly> {
    let mut values: Vec<_> = (0..=degree)
        .map(|t| sample(&Q::from_integer(t.into())))
        .collect::<Option<_>>()?;
    let mut polynomial = Vec::new();
    let mut binomial = vec![Q::one()];
    for order in 0..=degree {
        crate::cancellation::checkpoint().ok()?;
        polynomial = poly::add(&polynomial, &poly::scale(&binomial, values.first()?));
        for i in 0..values.len().saturating_sub(1) {
            values[i] = &values[i + 1] - &values[i];
        }
        values.pop();
        let weight = Q::new(1.into(), order.checked_add(1)?.into());
        let factor = [-Q::from_integer(order.into()) * &weight, weight];
        binomial = poly::mul(&binomial, &factor);
    }
    Some(polynomial)
}

fn is_positive_at(
    value: &[Q],
    parameter: &[Q],
    mut interval: (Q, Q),
) -> Option<bool> {
    if let [constant] = value {
        return Some(constant.is_positive());
    }
    let mut bits = 8;
    while bits <= MAX_SIGN_BITS {
        crate::cancellation::checkpoint().ok()?;
        let width = Q::new(1.into(), BigInt::from(1) << bits);
        interval = refine_interval(parameter, interval, &width);
        let (low, high) = value
            .iter()
            .rev()
            .fold((Q::zero(), Q::zero()), |(a, b), coefficient| {
                let mut candidates = [
                    &a * &interval.0,
                    &a * &interval.1,
                    &b * &interval.0,
                    &b * &interval.1,
                ];
                candidates.sort();
                (&candidates[0] + coefficient, &candidates[3] + coefficient)
            });
        if low.is_positive() {
            return Some(true);
        }
        if high.is_negative() {
            return Some(false);
        }
        bits *= 2;
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn isolates_cubic_and_two_quartic_conjugate_pairs_without_approximations() {
        for (coefficients, real, count) in [
            (&[-2, 0, 0, 1][..], 1, 1),
            (&[1, 1, 0, 0, 1][..], 0, 2),
            (&[1, 0, 0, 0, 1][..], 0, 2),
            // (z²+1)((z+3)²+4) has two different pairs with T=1 at c=1.
            (&[13, 6, 14, 6, 1][..], 0, 2),
        ] {
            let p = coefficients
                .iter()
                .map(|&c| Q::from_integer(c.into()))
                .collect::<QPoly>();
            let charts = upper_half_plane(&p, real).unwrap();
            assert_eq!(
                charts
                    .iter()
                    .map(|chart| chart.indices.len())
                    .sum::<usize>(),
                count
            );
            for chart in charts {
                let m = chart
                    .parameter
                    .into_iter()
                    .map(Q::from_integer)
                    .collect::<QPoly>();
                let modulus = poly::monic(&m)
                    .into_iter()
                    .map(Elem::Const)
                    .collect::<Vec<_>>();
                let real = Extension::new(
                    chart.real.into_iter().map(Elem::Const).collect(),
                    Some(&modulus),
                );
                let w = Extension::new(
                    chart
                        .imaginary_square
                        .into_iter()
                        .map(Elem::Const)
                        .collect(),
                    Some(&modulus),
                );
                let mut a = Extension::zero();
                let mut b = Extension::zero();
                for coefficient in p.iter().rev() {
                    let next_b = a.add(&real.mul(&b));
                    a = real
                        .mul(&a)
                        .sub(&w.mul(&b))
                        .add(&Extension::from_q(coefficient));
                    b = next_b;
                }
                assert!(a.is_zero() && b.is_zero());
            }
        }
    }
}
