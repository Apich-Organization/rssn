//! Local lazy Hermite reduction in a separable algebraic function field.
//! A working basis consists of integral elements. If the leading-pole
//! system is singular, its kernel produces a new integral element after
//! dividing by the prime. A pole in the basis coordinates of p*D(w)
//! gives another valid enlargement. This is the local form of Bronstein's
//! lazy reduction, ISSAC tutorial §2.1, Theorems 1–3.
//!
//! The basis at each place is used only there. Because the initial
//! generator is integral globally and every enlargement introduces only
//! the current prime in the denominator, subtracting its exact part
//! preserves reductions at all other finite places.

use super::super::elem::Coeff;
use super::super::elem::Elem;
use super::super::solve::solve_field;
use super::Element;
use super::Extension;
use super::Q;
use super::holomorphic::power_traces;
use super::poly;
use super::rational_rde;
use super::tower_rde;
use crate::rules::calculus::algebraic_field as x;
use crate::rules::calculus::algebraic_field::Frac;
use crate::rules::poly::univariate;
use crate::rules::poly::univariate::QPoly;

const MAX_DEGREE: usize = 96;
const MAX_STEPS: usize = 96;

pub(super) fn reduce(
    extension: &Extension<'_>,
    f: &Element,
) -> Option<(Element, Element)> {
    let poles = common_denominator(&f.0)?;
    let generator_den = common_denominator(&extension.modulus)?;
    let derivative_den = common_denominator(&extension.d_generator.0)?;
    let unsafe_places = rational_rde::lcm(&generator_den, &derivative_den).ok()?;
    let support = univariate::gcd(
        &rational_rde::lcm(&poles, &generator_den).ok()?,
        &unsafe_places,
    );
    let mut exact = Element::default();
    let mut residual = f.clone();
    if support.len() <= 1 {
        return Some((exact, residual));
    }
    let y = extension.generator();
    let y = extension.mul(
        &y,
        &extension.scalar(tower_rde::from_fraction(Frac::polynomial(&generator_den))?),
    )?;
    let rank = poly::degree(&extension.modulus)?;
    let mut integral_basis = Vec::with_capacity(rank);
    let mut power = extension.scalar(Elem::one());
    for _ in 0..rank {
        integral_basis.push(power.clone());
        power = extension.mul(&power, &y)?;
    }
    let mut fuel = MAX_STEPS;
    for (p, _) in univariate::factor_checked(&support)?.1 {
        let p = univariate::monic(&p.into_iter().map(Q::from_integer).collect::<QPoly>());
        let field = ResidueField(&p);
        let mut basis = integral_basis.clone();
        let (g, r) = reduce_at(extension, &field, &mut basis, &residual, &mut fuel)?;
        exact = extension.add(&exact, &g);
        residual = r;
    }
    Some((exact, residual))
}

fn common_denominator(values: &[Elem]) -> Option<QPoly> {
    values.iter().try_fold(vec![Q::one()], |common, value| {
        let denominator = tower_rde::as_fraction(value)?.den;
        let lcm = rational_rde::lcm(&common, &denominator).ok()?;
        (lcm.len().saturating_sub(1) <= MAX_DEGREE).then_some(lcm)
    })
}

fn coordinates(
    basis: &[Element],
    value: &Element,
) -> Option<Vec<Frac>> {
    let rank = basis.len();
    let coefficient = |value: &Element, i| value.0.get(i).cloned().unwrap_or_else(Elem::zero);
    let mut rows = (0..rank)
        .map(|i| basis.iter().map(|w| coefficient(w, i)).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    let mut rhs = (0..rank).map(|i| coefficient(value, i)).collect::<Vec<_>>();
    solve_field(&mut rows, &mut rhs, rank)?
        .iter()
        .map(tower_rde::as_fraction)
        .collect()
}

fn lift(
    extension: &Extension<'_>,
    basis: &[Element],
    coefficients: &[QPoly],
    divisor: &[Q],
) -> Option<Element> {
    basis
        .iter()
        .zip(coefficients)
        .try_fold(Element::default(), |sum, (w, c)| {
            let scalar = tower_rde::from_fraction(Frac::new(c, divisor)?)?;
            Some(extension.add(&sum, &Element(poly::scale(&w.0, &scalar))))
        })
}

fn reduce_at(
    extension: &Extension<'_>,
    field: &ResidueField<'_>,
    basis: &mut [Element],
    f: &Element,
    fuel: &mut usize,
) -> Option<(Element, Element)> {
    let p = field.0;
    let dp = univariate::derivative(p);
    let mut exact = Element::default();
    let mut residual = f.clone();
    'reduce: loop {
        *fuel = fuel.checked_sub(1)?;
        crate::cancellation::checkpoint().ok()?;
        let current = coordinates(basis, &residual)?;
        let order = field.pole_bound(&current)?;
        // A nonmaximal order can make an already logarithmic
        // differential look as though it has a higher pole. Test
        // integrality of p*f before subtracting any principal part.
        // Otherwise the reduction can remove a regular derivative
        // and leave a new exact term in the logarithmic remainder.
        if order <= 1
            || power_traces(extension, &residual, |trace, j| {
                Some(usize::try_from(field.pole_bound(std::slice::from_ref(trace))?).ok()? <= j)
            }) == Some(true)
        {
            return Some((exact, residual));
        }
        let rank = basis.len();
        let mut matrix = vec![vec![QPoly::new(); rank]; rank];
        let derivative_factor = x::scale(&dp, &Q::from_integer((order - 1).into()));
        for (j, w) in basis.iter().enumerate() {
            let derivative = extension.derivative(w)?;
            let scaled = coordinates(basis, &derivative)?
                .into_iter()
                .map(|value| value.scale_poly(p))
                .collect::<Option<Vec<_>>>()?;
            let pole = field.pole_bound(&scaled)?;
            if pole > 0 {
                // p*D(w) is integral at p. Its leading coordinate class
                // divided by p therefore gives an integral enlargement.
                let leading = field.leading(&scaled, pole)?;
                enlarge(extension, field, basis, leading)?;
                continue 'reduce;
            }
            for (i, column) in field.leading(&scaled, 0)?.into_iter().enumerate() {
                matrix[i][j] = if i == j {
                    x::add(&column, &x::neg(&derivative_factor))
                } else {
                    column
                };
            }
        }
        let rhs = field.leading(&current, order)?;
        match field.solve(matrix, rhs)? {
            | LeadingSystem::Kernel(direction) => {
                enlarge(extension, field, basis, direction)?;
            },
            | LeadingSystem::Unique(coefficients) => {
                let divisor = x::pow(p, order - 1);
                let term = lift(extension, basis, &coefficients, &divisor)?;
                residual = extension.sub(&residual, &extension.derivative(&term)?);
                if field.pole_bound(&coordinates(basis, &residual)?)? >= order {
                    return None;
                }
                exact = extension.add(&exact, &term);
            },
        }
    }
}

fn enlarge(
    extension: &Extension<'_>,
    field: &ResidueField<'_>,
    basis: &mut [Element],
    mut direction: Vec<QPoly>,
) -> Option<()> {
    let pivot = direction.iter().position(|v| !v.is_empty())?;
    let inverse = x::inverse_mod(&direction[pivot], field.0)?;
    for coefficient in &mut direction {
        *coefficient = field.multiply(coefficient, &inverse)?;
    }
    basis[pivot] = lift(extension, basis, &direction, field.0)?;
    Some(())
}

struct ResidueField<'a>(&'a [Q]);

enum LeadingSystem {
    Unique(Vec<QPoly>),
    Kernel(Vec<QPoly>),
}

impl ResidueField<'_> {
    fn multiply(
        &self,
        a: &[Q],
        b: &[Q],
    ) -> Option<QPoly> {
        x::rem(&univariate::mul(a, b), self.0)
    }

    fn pole_bound(
        &self,
        v: &[Frac],
    ) -> Option<u32> {
        let mut order = 0u32;
        for value in v {
            if value.den.len().max(value.num.len()).saturating_sub(1) > MAX_DEGREE {
                return None;
            }
            let mut den = value.den.clone();
            let mut pole = 0u32;
            while let Some(quotient) = x::div_exact(&den, self.0) {
                pole = pole.checked_add(1)?;
                den = quotient;
            }
            order = order.max(pole);
        }
        Some(order)
    }

    fn leading(
        &self,
        values: &[Frac],
        order: u32,
    ) -> Option<Vec<QPoly>> {
        let scale = x::pow(self.0, order);
        values
            .iter()
            .map(|value| {
                let raised = value.scale_poly(&scale)?;
                let inverse = x::inverse_mod(&raised.den, self.0)?;
                self.multiply(&raised.num, &inverse)
            })
            .collect()
    }

    fn solve(
        &self,
        mut matrix: Vec<Vec<QPoly>>,
        mut rhs: Vec<QPoly>,
    ) -> Option<LeadingSystem> {
        let rank = matrix.len();
        let mut pivots = Vec::new();
        for column in 0..rank {
            let row = pivots.len();
            let Some(pivot) = (row..rank).find(|&i| !matrix[i][column].is_empty()) else {
                continue;
            };
            matrix.swap(row, pivot);
            rhs.swap(row, pivot);
            let inverse = x::inverse_mod(&matrix[row][column], self.0)?;
            rhs[row] = self.multiply(&rhs[row], &inverse)?;
            for coefficient in &mut matrix[row][column..] {
                *coefficient = self.multiply(coefficient, &inverse)?;
            }
            for i in 0..rank {
                if i == row || matrix[i][column].is_empty() {
                    continue;
                }
                let factor = matrix[i][column].clone();
                for j in column..rank {
                    matrix[i][j] = x::add(
                        &matrix[i][j],
                        &x::neg(&self.multiply(&factor, &matrix[row][j])?),
                    );
                }
                rhs[i] = x::add(&rhs[i], &x::neg(&self.multiply(&factor, &rhs[row])?));
            }
            pivots.push(column);
        }
        let Some(free) = (0..rank).find(|column| pivots.binary_search(column).is_err()) else {
            return Some(LeadingSystem::Unique(rhs));
        };
        let mut direction = vec![Vec::new(); rank];
        direction[free] = vec![Q::one()];
        for (i, column) in pivots.into_iter().enumerate() {
            direction[column] = x::neg(&matrix[i][free]);
        }
        Some(LeadingSystem::Kernel(direction))
    }
}
