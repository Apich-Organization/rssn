//! Rational residue divisors at arbitrary unramified closed fibers.
//!
//! At a squarefree base denominator factor `p`, the finite étale algebra
//! `B = Q[A,Y]/(p(A), Y^n-H(A))` describes the whole fiber. The usual
//! Trager residue is an element of `B`. Its minimal polynomial identifies
//! the residue values, and its spectral projectors describe the groups of
//! places that share a rational residue. This avoids splitting the fiber
//! or selecting algebraic coordinates for individual places.
//!
//! The starting residue and divisor construction is the one in
//! [Bronstein, §2.5][bronstein]. We enforce the divisor inequalities by
//! evaluating truncated jets at `x=A+s` in `B[[s]]`. The jet method gives
//! exact constraints for a specified principal multiple. Work limits on
//! searching those multiples never establish non-elementarity.
//!
//! [bronstein]: https://www-sop.inria.fr/cafe/Manuel.Bronstein/publications/issac98.pdf

mod algebra;

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::One;
use num_traits::ToPrimitive;
use num_traits::Zero;

use crate::rules::poly::univariate as poly;
use crate::rules::poly::univariate::QPoly;

use super::super::algebraic_field as rational;
use super::super::algebraic_field::Frac;
use super::field::Element;
use super::field::Extension;
use super::logarithms::LogSearch;
use super::logarithms::MAX_SERIES;
use super::logarithms::find_principal_function;
use super::logarithms::numerator_coordinates;
use super::logarithms::residue_denominator;
use super::logarithms::residue_unit;
use super::logarithms::search_multiples;
use super::radical::RadicalBasis;
use super::reduction::Budget;

use algebra::FiberAlgebra;
use algebra::FiberElement;

struct Fiber {
    algebra: FiberAlgebra,
    groups: Vec<ResidueGroup>,
}

struct ResidueGroup {
    projection: FiberElement,
    residue: BigRational,
    degree: usize,
    order: i64,
}

pub(super) fn find_logarithm(
    extension: &Extension,
    basis: &RadicalBasis,
    coefficients: &[Frac],
    budget: Budget,
) -> Option<LogSearch> {
    let supports = support_partition(basis, coefficients)?;
    let mut fibers = supports
        .into_iter()
        .map(|p| {
            crate::cancellation::checkpoint().ok()?;
            let algebra = FiberAlgebra::new(p, basis.radicand(), extension.degree())?;
            let residue = residue_element(&algebra, basis, coefficients)?;
            let groups = residue_groups(&algebra, &residue, budget)?;
            Some(Fiber { algebra, groups })
        })
        .collect::<Option<Vec<_>>>()?;
    let unit = residue_unit(fibers.iter().flat_map(|f| &f.groups).map(|g| &g.residue));
    if unit.is_zero() {
        return Some(LogSearch::NoResidues);
    }
    let mut degree = BigInt::zero();
    for group in fibers.iter_mut().flat_map(|f| &mut f.groups) {
        let order = &group.residue / &unit;
        if !order.is_integer() {
            return None;
        }
        group.order = order.to_integer().to_i64()?;
        degree += BigInt::from(group.degree) * group.order;
    }
    if !degree.is_zero() {
        return None;
    }
    search_multiples(basis, unit, |multiple| {
        principal_multiple(extension, basis, &fibers, multiple, budget)
    })
}

/// A coprime partition of the possible residue support. Over each block
/// every coordinate denominator either vanishes everywhere or nowhere.
fn support_partition(
    basis: &RadicalBasis,
    coefficients: &[Frac],
) -> Option<Vec<QPoly>> {
    let mut supports = Vec::<QPoly>::new();
    for (index, coefficient) in coefficients.iter().enumerate() {
        if coefficient.is_zero() {
            continue;
        }
        let mut incoming = residue_denominator(basis, coefficient, index)?;
        if incoming.len() <= 1 {
            continue;
        }
        let mut intersections = Vec::new();
        for existing in &mut supports {
            let common = poly::gcd(existing, &incoming);
            if common.len() <= 1 {
                continue;
            }
            incoming = rational::div_exact(&incoming, &common)?;
            if *existing != common {
                *existing = rational::div_exact(existing, &common)?;
                intersections.push(common);
            }
        }
        supports.extend(intersections);
        if incoming.len() > 1 {
            supports.push(incoming);
        }
    }
    Some(supports)
}

fn residue_element(
    algebra: &FiberAlgebra,
    basis: &RadicalBasis,
    coefficients: &[Frac],
) -> Option<FiberElement> {
    let mut residue = algebra.zero();
    for (index, (coefficient, divisor)) in coefficients.iter().zip(basis.divisors()).enumerate() {
        let shared = poly::gcd(&coefficient.den, algebra.modulus());
        if shared.len() <= 1 {
            continue;
        }
        if shared.as_slice() != algebra.modulus() {
            return None;
        }
        // `x-A` is a uniformizer on each unramified component. The residue
        // of this coordinate is `numerator / (denominator' * divisor)`
        // times Y^index, with x replaced by A.
        let scale = poly::mul(divisor, &poly::derivative(&coefficient.den));
        *residue.get_mut(index)? =
            algebra.mul_scalar(&coefficient.num, &algebra.inverse_scalar(&scale)?)?;
    }
    Some(residue)
}

fn residue_groups(
    algebra: &FiberAlgebra,
    residue: &FiberElement,
    budget: Budget,
) -> Option<Vec<ResidueGroup>> {
    let polynomial = algebra.minimal_polynomial(residue, budget.entries)?;
    let roots = poly::rational_roots(&polynomial);
    if roots.len() != polynomial.len().checked_sub(1)? {
        return None;
    }
    let mut groups = Vec::with_capacity(roots.len());
    let mut degree_sum = 0_usize;
    for root in &roots {
        let mut projection = algebra.one();
        for other in roots.iter().filter(|other| *other != root) {
            let mut factor = residue.clone();
            let constant = factor.first_mut()?;
            *constant = poly::sub(constant, std::slice::from_ref(other));
            projection = algebra.mul(&projection, &factor)?;
            let inverse = (root - other).recip();
            for coordinate in &mut projection {
                *coordinate = rational::scale(coordinate, &inverse);
            }
        }
        // In the geometric fiber each diagonal entry is zero or one.
        // The trace is the actual degree of the selected closed divisor.
        let degree = algebra.trace(&projection)?;
        if !degree.is_integer() {
            return None;
        }
        let degree = degree.to_integer().to_usize()?;
        if degree == 0 {
            return None;
        }
        degree_sum = degree_sum.checked_add(degree)?;
        groups.push(ResidueGroup {
            projection,
            residue: root.clone(),
            degree,
            order: 0,
        });
    }
    (degree_sum == algebra.dimension()?).then_some(groups)
}

fn principal_multiple(
    extension: &Extension,
    basis: &RadicalBasis,
    fibers: &[Fiber],
    multiple: i64,
    budget: Budget,
) -> Option<Option<Element>> {
    let denominator_orders = fibers
        .iter()
        .map(|fiber| {
            let minimum = fiber.groups.iter().map(|group| group.order).min()?.min(0);
            minimum.checked_neg()?.checked_mul(multiple)
        })
        .collect::<Option<Vec<_>>>()?;
    let total_degree =
        fibers
            .iter()
            .zip(&denominator_orders)
            .try_fold(0_usize, |n, (fiber, &order)| {
                let degree = fiber.algebra.modulus().len().checked_sub(1)?;
                n.checked_add(usize::try_from(order).ok()?.checked_mul(degree)?)
            })?;
    let variables = numerator_coordinates(basis, total_degree, budget.columns)?;
    let mut denominator = vec![BigRational::one()];
    let mut equations = Equations::default();
    for (fiber, pole_order) in fibers.iter().zip(denominator_orders) {
        crate::cancellation::checkpoint().ok()?;
        let orders = fiber
            .groups
            .iter()
            .map(|group| {
                usize::try_from(pole_order.checked_add(group.order.checked_mul(multiple)?)?).ok()
            })
            .collect::<Option<Vec<_>>>()?;
        equations.add_fiber(fiber, basis, &variables, &orders, budget.entries)?;
        denominator = poly::mul(
            &denominator,
            &rational::pow(fiber.algebra.modulus(), u32::try_from(pole_order).ok()?),
        );
    }
    find_principal_function(extension, basis, &variables, &denominator, equations.rows)
}

#[derive(Default)]
struct Equations {
    rows: Vec<Vec<(usize, BigRational)>>,
    entries: usize,
}

impl Equations {
    fn add_fiber(
        &mut self,
        fiber: &Fiber,
        basis: &RadicalBasis,
        variables: &[(usize, usize)],
        orders: &[usize],
        budget: usize,
    ) -> Option<()> {
        let digits = orders.iter().copied().max()?;
        if digits == 0 {
            return Some(());
        }
        if digits > MAX_SERIES {
            return None;
        }
        let algebra = &fiber.algebra;
        let dimension = algebra.dimension()?;
        let jets = basis_jets(algebra, basis, digits)?;
        let mut offsets = Vec::new();
        let mut projected = Vec::new();
        for (group, &order) in fiber.groups.iter().zip(orders) {
            let offset = self.rows.len();
            let end = offset.checked_add(order.checked_mul(dimension)?)?;
            if end > budget {
                return None;
            }
            offsets.push(offset);
            self.rows.resize_with(end, Vec::new);
            projected.push(
                (0..basis.divisors().len())
                    .map(|j| algebra.mul(&group.projection, &algebra.generator_power(j)?))
                    .collect::<Option<Vec<_>>>()?,
            );
        }
        let mut x_power = vec![QPoly::new(); digits];
        for (column, &(j, k)) in variables.iter().enumerate() {
            if k == 0 {
                x_power.fill(QPoly::new());
                *x_power.first_mut()? = vec![BigRational::one()];
            } else {
                algebra.jet_step(&mut x_power)?;
            }
            let expansion = mult_jet(algebra, jets.get(j)?, &x_power)?;
            for ((&order, &offset), projection) in orders.iter().zip(&offsets).zip(&projected) {
                let y = projection.get(j)?;
                for (i, coefficient) in expansion.iter().take(order).enumerate() {
                    for (coordinate, polynomial) in y.iter().enumerate() {
                        if polynomial.is_empty() || coefficient.is_empty() {
                            continue;
                        }
                        let term = algebra.mul_scalar(coefficient, polynomial)?;
                        let row = offset + i * dimension + coordinate * algebra.base_degree();
                        for (n, value) in term.into_iter().enumerate().filter(|(_, c)| !c.is_zero())
                        {
                            if self.entries >= budget {
                                return None;
                            }
                            self.rows.get_mut(row + n)?.push((column, value));
                            self.entries += 1;
                        }
                    }
                }
            }
        }
        Some(())
    }
}

/// Series of the coefficient of Y(0)^j in the j-th integral-basis
/// element. Since `H(A)` is invertible, `Y(s)=Y(0)*(H(A+s)/H(A))^(1/n)`.
fn basis_jets(
    algebra: &FiberAlgebra,
    basis: &RadicalBasis,
    digits: usize,
) -> Option<Vec<Vec<QPoly>>> {
    let mut h = algebra.taylor(basis.radicand(), digits)?;
    let scale = algebra.inverse_scalar(h.first()?)?;
    for coefficient in &mut h {
        *coefficient = algebra.mul_scalar(coefficient, &scale)?;
    }
    let rank = basis.divisors().len();
    basis
        .divisors()
        .iter()
        .enumerate()
        .map(|(j, divisor)| {
            let exponent = BigRational::new(j.into(), rank.into());
            let numerator = power_jet(algebra, &h, &exponent)?;
            let denominator = algebra.taylor(divisor, digits)?;
            divide_jet(algebra, numerator, &denominator)
        })
        .collect()
}

fn mult_jet(
    algebra: &FiberAlgebra,
    a: &[QPoly],
    b: &[QPoly],
) -> Option<Vec<QPoly>> {
    let mut result = Vec::with_capacity(a.len());
    for k in 0..a.len() {
        let mut term = QPoly::new();
        for (j, lhs) in a.iter().take(k + 1).enumerate() {
            let rhs = b.get(k - j)?;
            term = poly::add(&term, &algebra.mul_scalar(lhs, rhs)?);
        }
        result.push(term);
    }
    Some(result)
}

/// Coefficients from the identity `H*S' = exponent*H'*S` with H(0)=1.
fn power_jet(
    algebra: &FiberAlgebra,
    h: &[QPoly],
    exponent: &BigRational,
) -> Option<Vec<QPoly>> {
    let mut result = vec![vec![BigRational::one()]];
    for k in 1..h.len() {
        let mut coefficient = QPoly::new();
        for (j, term) in h.iter().enumerate().take(k + 1).skip(1) {
            let weight = exponent * BigRational::from_integer(j.into())
                - BigRational::from_integer((k - j).into());
            let product = algebra.mul_scalar(term, result.get(k - j)?)?;
            coefficient = poly::add(&coefficient, &rational::scale(&product, &weight));
        }
        result.push(rational::scale(
            &coefficient,
            &BigRational::new(1.into(), k.into()),
        ));
    }
    Some(result)
}

fn divide_jet(
    algebra: &FiberAlgebra,
    numerator: Vec<QPoly>,
    denominator: &[QPoly],
) -> Option<Vec<QPoly>> {
    let inverse = algebra.inverse_scalar(denominator.first()?)?;
    let mut result: Vec<QPoly> = Vec::with_capacity(numerator.len());
    for (k, mut term) in numerator.into_iter().enumerate() {
        for (j, coefficient) in denominator.iter().enumerate().take(k + 1).skip(1) {
            term = poly::sub(&term, &algebra.mul_scalar(coefficient, result.get(k - j)?)?);
        }
        result.push(algebra.mul_scalar(&term, &inverse)?);
    }
    Some(result)
}
