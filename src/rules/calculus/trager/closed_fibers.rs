//! Spectral projectors for rational residues on normalized Kummer fibers.
//!
//! The finite étale algebra in [`local`] describes all places over a
//! squarefree block of base points, or over infinity. The minimal
//! polynomial of the residue identifies its values. Spectral projectors
//! collect the places with the same rational residue without choosing
//! algebraic coordinates or splitting the base block.
//!
//! Following [Bronstein, §2.5][bronstein], the residues prescribe a
//! divisor. Local jets enforce the divisor inequalities for each candidate
//! principal multiple. Work limits never establish non-elementarity.
//!
//! [bronstein]: https://www-sop.inria.fr/cafe/Manuel.Bronstein/publications/issac98.pdf

mod algebra;
mod local;
mod twist;

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::One;
use num_traits::ToPrimitive;
use num_traits::Zero;

use crate::rules::poly::univariate as poly;
use crate::rules::poly::univariate::QPoly;

use super::super::algebraic_field as rational;
use super::super::algebraic_field::Frac;
use super::field::Extension;
use super::logarithms::LogSearch;
use super::logarithms::MAX_SERIES;
use super::logarithms::PrincipalSpace;
use super::logarithms::find_principal_function;
use super::logarithms::residue_unit;
use super::logarithms::search_multiples;
use super::radical::RadicalBasis;
use super::reduction::Budget;

use algebra::FiberAlgebra;
use algebra::FiberElement;
use local::Local;
pub(super) use twist::find_directions;

struct Fiber {
    local: Local,
    groups: Vec<ResidueGroup>,
}

struct ResidueGroup {
    projection: FiberElement,
    coordinates: Vec<Option<usize>>,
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
    let mut fibers = Vec::new();
    for (p, multiplicity) in support_partition(basis, coefficients)? {
        crate::cancellation::checkpoint().ok()?;
        let local = Local::finite(basis, p, multiplicity)?;
        let residue = local.residue(basis, coefficients)?;
        if residue.iter().all(Vec::is_empty) {
            continue;
        }
        let groups = residue_groups(&local.algebra, &residue, budget)?;
        fibers.push(Fiber { local, groups });
    }
    let local = Local::infinity(basis)?;
    let residue = local.residue(basis, coefficients)?;
    let groups = residue_groups(&local.algebra, &residue, budget)?;
    fibers.push(Fiber { local, groups });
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
    search_multiples(basis, &unit, |multiple| {
        let (infinity, finite) = fibers.split_last()?;
        principal_multiple(extension, basis, finite, infinity, multiple, budget)
    })
}

/// A coprime partition of the possible residue support. Over each block
/// every coordinate denominator either vanishes everywhere or nowhere,
/// and H has the same order at every geometric point of that block.
fn support_partition(
    basis: &RadicalBasis,
    coefficients: &[Frac],
) -> Option<Vec<(QPoly, u32)>> {
    let mut supports = Vec::<QPoly>::new();
    for coefficient in coefficients {
        if coefficient.is_zero() {
            continue;
        }
        let mut incoming = coefficient.den.clone();
        if poly::gcd(&incoming, &poly::derivative(&incoming)).len() != 1 {
            return None;
        }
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
    let mut blocks = Vec::new();
    for mut p in supports {
        for (factor, order) in basis.factors() {
            let shared = poly::gcd(&p, factor);
            if shared.len() > 1 {
                p = rational::div_exact(&p, &shared)?;
                blocks.push((shared, *order));
                if p.len() == 1 {
                    break;
                }
            }
        }
        if p.len() > 1 {
            blocks.push((p, 0));
        }
    }
    Some(blocks)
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
    // The numerator of a spectral projector is the product of all
    // (R-mu) except its own. Prefix and suffix scans share these products
    // across the entire fiber, avoiding a quadratic number of products.
    let factor = |root: &BigRational| -> Option<FiberElement> {
        let mut value = residue.clone();
        let constant = value.first_mut()?;
        *constant = poly::sub(constant, std::slice::from_ref(root));
        Some(value)
    };
    let mut prefixes = Vec::with_capacity(roots.len());
    let mut prefix = algebra.one();
    for root in &roots {
        let next = algebra.mul(&prefix, &factor(root)?)?;
        prefixes.push(prefix);
        prefix = next;
    }
    if prefix.iter().any(|q| !q.is_empty()) {
        return None;
    }
    let derivative = poly::derivative(&polynomial);
    let mut suffix = algebra.one();
    for root in roots.iter().rev() {
        crate::cancellation::checkpoint().ok()?;
        let mut projection = algebra.mul(&prefixes.pop()?, &suffix)?;
        suffix = algebra.mul(&suffix, &factor(root)?)?;
        let slope = poly::eval(&derivative, root);
        if slope.is_zero() {
            return None;
        }
        let inverse = slope.recip();
        for coordinate in &mut projection {
            *coordinate = rational::scale(coordinate, &inverse);
        }
        if algebra.mul(&projection, &projection)? != projection
            || algebra.mul(&projection, residue)?
                != projection
                    .iter()
                    .map(|q| rational::scale(q, root))
                    .collect::<FiberElement>()
        {
            return None;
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
        let coordinates = algebra.detecting_coordinates(&projection, degree, budget.entries)?;
        groups.push(ResidueGroup {
            projection,
            coordinates,
            residue: root.clone(),
            degree,
            order: 0,
        });
    }
    (degree_sum == algebra.dimension()?).then_some(groups)
}

impl Fiber {
    /// Largest allowed pole at any individual place in this fiber.
    fn pole_allowance(
        &self,
        multiple: i64,
    ) -> Option<usize> {
        let minimum = self.groups.iter().map(|group| group.order).min()?.min(0);
        usize::try_from(minimum.checked_neg()?.checked_mul(multiple)?).ok()
    }

    /// After clearing the common pole, a place of signed order v needs
    /// v*multiple + cleared vanishing coefficients in its uniformizer.
    fn orders(
        &self,
        multiple: i64,
        cleared: usize,
    ) -> Option<Vec<usize>> {
        self.groups
            .iter()
            .map(|group| {
                let order = i64::try_from(cleared)
                    .ok()?
                    .checked_add(group.order.checked_mul(multiple)?)?;
                usize::try_from(order).ok()
            })
            .collect()
    }
}

fn principal_multiple(
    extension: &Extension,
    basis: &RadicalBasis,
    finite: &[Fiber],
    infinity: &Fiber,
    multiple: i64,
    budget: Budget,
) -> Option<PrincipalSpace> {
    let mut degree = 0_usize;
    let mut powers = Vec::new();
    for fiber in finite {
        let power = fiber
            .pole_allowance(multiple)?
            .div_ceil(fiber.local.ramification);
        degree = degree.checked_add(power.checked_mul(fiber.local.algebra.base_degree())?)?;
        powers.push(power);
    }
    // With denominator of degree d, the numerator can have pole order
    // at most ed+P at infinity. Unlike the degree in x, P need not be
    // a multiple of e. Bounding before division keeps all such terms.
    let pole = infinity.pole_allowance(multiple)?;
    let e = infinity.local.ramification;
    let bound = e.checked_mul(degree)?.checked_add(pole)?;
    let mut variables = Vec::new();
    for j in 0..basis.divisors().len() {
        if let Some(room) = bound.checked_sub(infinity.local.pole(basis, j)?) {
            let highest = room / e;
            if variables.len().checked_add(highest.checked_add(1)?)? > budget.columns {
                return None;
            }
            variables.extend((0..=highest).map(|k| (j, k)));
        }
    }
    let mut denominator = vec![BigRational::one()];
    let mut equations = Equations::default();
    for (fiber, power) in finite.iter().zip(powers) {
        crate::cancellation::checkpoint().ok()?;
        let cleared = power.checked_mul(fiber.local.ramification)?;
        let orders = fiber.orders(multiple, cleared)?;
        equations.add_fiber(fiber, basis, &variables, &orders, bound, budget.entries)?;
        denominator = poly::mul(
            &denominator,
            &rational::pow(fiber.local.algebra.modulus(), u32::try_from(power).ok()?),
        );
    }
    let orders = infinity.orders(multiple, pole)?;
    equations.add_fiber(infinity, basis, &variables, &orders, bound, budget.entries)?;
    // All nonprescribed places are regular. With total divisor degree
    // zero the inequalities already force equality at every place.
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
        bound: usize,
        budget: usize,
    ) -> Option<()> {
        let local = &fiber.local;
        let e = local.ramification;
        let digits = orders.iter().copied().max()?.div_ceil(e);
        if digits == 0 {
            return Some(());
        }
        if digits > MAX_SERIES {
            return None;
        }
        let algebra = &local.algebra;
        if digits
            .checked_mul(basis.divisors().len())?
            .checked_mul(algebra.base_degree())?
            > budget
        {
            return None;
        }
        let mut jets = basis_jets(local, basis, digits)?;
        let mut offsets = Vec::with_capacity(fiber.groups.len());
        for (group, &order) in fiber.groups.iter().zip(orders) {
            let offset = self.rows.len();
            let end = offset.checked_add(order.checked_mul(group.degree)?)?;
            if end > budget {
                return None;
            }
            offsets.push(offset);
            self.rows.resize_with(end, Vec::new);
        }
        // The variables are sorted by j then k. Cache just one W-power
        // per group, so even a fully split fiber needs at most dim(B)^2
        // scalar slots, independent of the number of powers in W.
        let mut projected = Vec::new();
        let mut current = None;
        for (column, &(j, k)) in variables.iter().enumerate() {
            crate::cancellation::checkpoint().ok()?;
            if current != Some(j / e) {
                let monomial = algebra.generator_power(j / e)?;
                projected.clear();
                for group in &fiber.groups {
                    projected.push(algebra.mul(&group.projection, &monomial)?);
                }
                current = Some(j / e);
            }
            let shift = local.shift(basis, j, k, bound)?;
            let expansion = jets.get_mut(j)?;
            // Each j has contiguous powers k=0,1,... . Advance the
            // entire product jet by one Horner step per column, avoiding
            // a new truncated convolution for each monomial.
            if k != 0 && !local.is_infinity() {
                algebra.jet_step(expansion)?;
            }
            for (((&order, &offset), y), group) in orders
                .iter()
                .zip(&offsets)
                .zip(&projected)
                .zip(&fiber.groups)
            {
                for (i, coefficient) in expansion.iter().enumerate() {
                    let t_power = shift.checked_add(i.checked_mul(e)?)?;
                    if t_power >= order {
                        break;
                    }
                    if coefficient.is_empty() {
                        continue;
                    }
                    for (coordinate, polynomial) in y.iter().enumerate() {
                        if polynomial.is_empty() {
                            continue;
                        }
                        let term = algebra.mul_scalar(coefficient, polynomial)?;
                        let start = coordinate.checked_mul(algebra.base_degree())?;
                        for (n, value) in term.into_iter().enumerate().filter(|(_, c)| !c.is_zero())
                        {
                            let Some(&row) = group.coordinates.get(start.checked_add(n)?)?.as_ref()
                            else {
                                continue;
                            };
                            if self.entries >= budget {
                                return None;
                            }
                            let block = offset.checked_add(t_power.checked_mul(group.degree)?)?;
                            self.rows
                                .get_mut(block.checked_add(row)?)?
                                .push((column, value));
                            self.entries += 1;
                        }
                    }
                }
            }
        }
        Some(())
    }
}

/// Unit series of the j-th integral-basis element, after stripping
/// its t-power and w^j. Only powers of s=t^e remain.
fn basis_jets(
    local: &Local,
    basis: &RadicalBasis,
    digits: usize,
) -> Option<Vec<Vec<QPoly>>> {
    let algebra = &local.algebra;
    let mut h = local.unit_jet(basis.radicand(), None, digits)?;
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
            crate::cancellation::checkpoint().ok()?;
            let exponent = BigRational::new(j.into(), rank.into());
            let numerator = power_jet(algebra, &h, &exponent)?;
            let denominator = local.unit_jet(divisor, Some(j), digits)?;
            divide_jet(algebra, numerator, &denominator)
        })
        .collect()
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
