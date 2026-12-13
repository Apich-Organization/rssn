//! Residue divisors and principal-function search on a radical curve.
//!
//! Rational unramified finite fibers have a direct solver. The normalized
//! closed-fiber solver also admits ramification and infinity. For a fixed
//! multiple of the divisor the principal-function test is exact. A bounded
//! search for a torsion multiple alone can only establish existence.

use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::One;
use num_traits::ToPrimitive;
use num_traits::Zero;

use crate::kernels::sparse_exact;
use crate::kernels::sparse_exact::Gfp;
use crate::kernels::sparse_exact::Rationals;
use crate::kernels::sparse_exact::Solution;
use crate::kernels::sparse_exact::SparseMat;
use crate::rules::poly::univariate as poly;
use crate::rules::poly::univariate::QPoly;

use super::super::algebraic_field as rational;
use super::super::algebraic_field::Frac;
use super::closed_fibers;
use super::elliptic::Reduction;
use super::elliptic::Torsion;
use super::elliptic::WeightedPoint;
use super::elliptic::torsion_bound;
use super::field::Element;
use super::field::Extension;
use super::jacobian::HyperellipticModel;
use super::jacobian::KummerModel;
use super::jacobian::TorsionBound;
use super::jacobian::{
    self,
};
use super::radical::RadicalBasis;
use super::radical::Reduced;
use super::reduction::Budget;

pub(super) const MAX_MULTIPLE: i64 = 12;
pub(super) const MAX_SERIES: usize = 96;

struct Place {
    factor: QPoly,
    residue: BigRational,
    order: i64,
}

struct Fiber {
    point: BigRational,
    places: Vec<Place>,
}

#[derive(Debug, PartialEq, Eq)]
pub(super) enum Logarithm {
    Rational(BigRational, Element),
    Quadratic {
        square: BigRational,
        weight: BigRational,
        argument: [Element; 2],
    },
}

impl Logarithm {
    pub(super) fn map_argument(
        self,
        mut map: impl FnMut(&Element) -> Option<Element>,
    ) -> Option<Self> {
        match self {
            | Self::Rational(weight, argument) => Some(Self::Rational(weight, map(&argument)?)),
            | Self::Quadratic {
                square,
                weight,
                argument: [even, odd],
            } => {
                Some(Self::Quadratic {
                    square,
                    weight,
                    argument: [map(&even)?, map(&odd)?],
                })
            },
        }
    }

    /// The irrational residue direction is anti-invariant under conjugation
    /// of the constant field. Its logarithmic derivative is therefore
    /// purely odd; multiplication by sqrt(square) produces a rational
    /// function-field element. Check that identity in the exact quotient.
    pub(super) fn slope(
        &self,
        extension: &Extension,
    ) -> Option<Element> {
        match self {
            | Self::Rational(weight, argument) => {
                let slope = extension.mul(
                    &extension.derivative(argument)?,
                    &extension.inverse(argument)?,
                )?;
                extension.scale(&slope, &Frac::constant(weight.clone()))
            },
            | Self::Quadratic {
                square,
                weight,
                argument: [a, b],
            } => {
                let da = extension.derivative(a)?;
                let db = extension.derivative(b)?;
                let d = Frac::constant(square.clone());
                let norm = extension.sub(
                    &extension.mul(a, a)?,
                    &extension.scale(&extension.mul(b, b)?, &d)?,
                )?;
                let even = extension.sub(
                    &extension.mul(&da, a)?,
                    &extension.scale(&extension.mul(&db, b)?, &d)?,
                )?;
                if !even.is_zero() {
                    return None;
                }
                let odd = extension.sub(&extension.mul(&db, a)?, &extension.mul(&da, b)?)?;
                let slope = extension.mul(&odd, &extension.inverse(&norm)?)?;
                extension.scale(&slope, &Frac::constant(square * weight))
            },
        }
    }
}

/// A checked argument and weight, or an exact obstruction in the covered
/// case. Absence of a result means an unsupported configuration or budget.
#[derive(Debug, PartialEq, Eq)]
pub(super) enum LogSearch {
    Found(BigRational, Element),
    NoResidues,
    InfiniteOrder([Reduction; 2]),
    NoPrincipalMultiple {
        order: i64,
        reductions: [Reduction; 2],
    },
    NonprincipalAfterGoodReduction(TorsionBound),
    NonprincipalHyperelliptic(Box<super::hyperelliptic::Nonprincipal>),
    NumberFieldFound(Vec<Logarithm>),
    QuadraticNonprincipal(Box<super::hyperelliptic::quadratic::Obstruction>),
}

pub(super) fn find_logarithm(
    extension: &Extension,
    basis: &RadicalBasis,
    reduced: &Reduced,
    budget: Budget,
) -> Option<LogSearch> {
    let hyperelliptic = || super::hyperelliptic::find_logarithm(extension, basis, reduced, budget);
    let normalized =
        || closed_fibers::find_logarithm(extension, basis, &reduced.coefficients, budget);
    // Keep the dedicated degree-two nonprincipal witness on branch
    // fibers and at infinity. Its empty-space certificate can be replayed
    // independently of the general Kummer computation.
    let rational = if extension.degree() == 2
        && reduced
            .coefficients
            .iter()
            .enumerate()
            .any(|(j, coefficient)| {
                !coefficient.is_zero() && residue_denominator(basis, coefficient, j).is_none()
            }) {
        hyperelliptic().or_else(normalized)
    } else {
        finite_logarithm(extension, basis, reduced, budget).or_else(hyperelliptic)
    };
    rational
        .or_else(|| {
            super::hyperelliptic::quadratic::find_logarithm(extension, basis, reduced, budget)
        })
        .or_else(|| closed_fibers::find_directions(extension, basis, &reduced.coefficients, budget))
}

fn finite_logarithm(
    extension: &Extension,
    basis: &RadicalBasis,
    reduced: &Reduced,
    budget: Budget,
) -> Option<LogSearch> {
    // Explicit reduction hypotheses are tested before reading the divisor.
    let Some(mut fibers) = residue_fibers(basis, &reduced.coefficients) else {
        return closed_fibers::find_logarithm(extension, basis, &reduced.coefficients, budget);
    };
    let unit = residue_unit(fibers.iter().flat_map(|f| &f.places).map(|p| &p.residue));
    if unit.is_zero() {
        return Some(LogSearch::NoResidues);
    }
    let mut degree = BigInt::zero();
    for place in fibers.iter_mut().flat_map(|f| &mut f.places) {
        let order = &place.residue / &unit;
        place.order = order.to_integer().to_i64()?;
        degree += BigInt::from(place.factor.len().checked_sub(1)?) * place.order;
    }
    if !degree.is_zero() {
        return None;
    }
    if extension.degree() == 2 && basis.radicand().len() == 4 {
        let points = elliptic_points(&fibers)?;
        match torsion_bound(basis.radicand(), &points) {
            | Some(Torsion::Incompatible(reductions)) => {
                return Some(LogSearch::InfiniteOrder(reductions));
            },
            | Some(Torsion::RequiredOrder { order, reductions }) => {
                let argument = principal_function(extension, basis, &fibers, order, budget)?;
                return Some(match argument {
                    | PrincipalSpace::Generator(argument) => {
                        LogSearch::Found(unit / BigRational::from_integer(order.into()), argument)
                    },
                    | PrincipalSpace::Empty => LogSearch::NoPrincipalMultiple { order, reductions },
                });
            },
            | None => {},
        }
    }
    search_multiples(basis, &unit, |multiple| {
        principal_function(extension, basis, &fibers, multiple, budget)
    })
}

/// The place table is already complete and all nonzero residues are one
/// rational direction. The degree-zero divisor is defined over Q even when
/// its support is not split. Good reduction bounds the order of its class,
/// and the exact fixed-multiple search decides whether that class is torsion.
pub(super) fn search_multiples(
    basis: &RadicalBasis,
    unit: &BigRational,
    mut principal: impl FnMut(i64) -> Option<PrincipalSpace>,
) -> Option<LogSearch> {
    let found = |multiple: i64, argument| {
        LogSearch::Found(unit / BigRational::from_integer(multiple.into()), argument)
    };
    if let PrincipalSpace::Generator(argument) = principal(1)? {
        return Some(found(1_i64, argument));
    }
    let bound = good_reduction(basis);
    let known = bound.as_ref().and_then(|bound| bound.multiplier().to_i64());
    for multiple in 2..=MAX_MULTIPLE {
        crate::cancellation::checkpoint().ok()?;
        if known.is_some_and(|order| order % multiple != 0 || order == multiple) {
            continue;
        }
        if let Some(PrincipalSpace::Generator(argument)) = principal(multiple) {
            return Some(found(multiple, argument));
        }
    }
    let (Some(bound), Some(order)) = (bound, known) else {
        return None;
    };
    if order != 1
        && let PrincipalSpace::Generator(argument) = principal(order)?
    {
        return Some(found(order, argument));
    }
    Some(LogSearch::NonprincipalAfterGoodReduction(bound))
}

fn good_reduction(basis: &RadicalBasis) -> Option<TorsionBound> {
    if !basis.geometrically_irreducible() {
        return None;
    }
    let model = if let [_, denominator] = basis.divisors() {
        let h = rational::div_exact(basis.radicand(), &poly::mul(denominator, denominator))?;
        HyperellipticModel::rational(&h).ok()?
    } else {
        KummerModel::over_rationals(
            basis.radicand(),
            u64::try_from(basis.divisors().len()).ok()?,
        )
        .ok()?
    };
    let mut budget = jacobian::Budget::new(65_536);
    TorsionBound::over_rationals(&model, &mut budget).ok()
}

pub(super) fn residue_unit<'a>(
    residues: impl Iterator<Item = &'a BigRational> + Clone
) -> BigRational {
    let common = residues
        .clone()
        .fold(BigInt::one(), |n, residue| n.lcm(residue.denom()));
    let gcd = residues.fold(BigInt::zero(), |gcd, residue| {
        gcd.gcd(&(residue.numer() * (&common / residue.denom())))
    });
    BigRational::new(gcd, common)
}

fn elliptic_points(fibers: &[Fiber]) -> Option<Vec<WeightedPoint>> {
    let mut points = Vec::new();
    for fiber in fibers {
        for place in &fiber.places {
            if place.order == 0 {
                continue;
            }
            match place.factor.as_slice() {
                | [constant, _] => points.push((fiber.point.clone(), -constant, place.order)),
                // In a nonsplit fiber the two conjugate points are P,-P.
                // With a common order they contribute zero to the class.
                | [_, _, _] => {},
                | _ => return None,
            }
        }
    }
    Some(points)
}

fn residue_fibers(
    basis: &RadicalBasis,
    coefficients: &[Frac],
) -> Option<Vec<Fiber>> {
    let rank = basis.divisors().len();
    let mut points = Vec::new();
    for (index, coefficient) in coefficients.iter().enumerate() {
        if coefficient.is_zero() {
            continue;
        }
        let residue_denominator = residue_denominator(basis, coefficient, index)?;
        let roots = poly::rational_roots(&residue_denominator);
        if roots.len() != residue_denominator.len().checked_sub(1)? {
            return None;
        }
        points.extend(roots);
    }
    points.sort_unstable();
    points.dedup();
    let mut fibers = Vec::with_capacity(points.len());
    for point in points {
        let value = poly::eval(basis.radicand(), &point);
        if value.is_zero() {
            return None;
        }
        let fiber_poly = radical_polynomial(rank, value);
        let residue_poly = coefficients
            .iter()
            .zip(basis.divisors())
            .map(|(coefficient, divisor)| {
                if !poly::eval(&coefficient.den, &point).is_zero() {
                    return Some(BigRational::zero());
                }
                // x-a is a uniformizer at every place of this fiber. Compute
                // residues before selecting a root of the fiber polynomial.
                let slope = poly::eval(&poly::derivative(&coefficient.den), &point);
                let scale = poly::eval(divisor, &point) * slope;
                (!scale.is_zero()).then(|| poly::eval(&coefficient.num, &point) / scale)
            })
            .collect::<Option<QPoly>>()?;
        let mut places = Vec::new();
        for (factor, multiplicity) in poly::factor(&fiber_poly).1 {
            if multiplicity != 1 {
                return None;
            }
            let q: QPoly = factor.into_iter().map(BigRational::from_integer).collect();
            let factor = poly::monic(&q);
            let (_, residue) = poly::divrem(&residue_poly, &factor)?;
            let residue = match residue.as_slice() {
                | [] => BigRational::zero(),
                | [constant] => constant.clone(),
                | _ => return None,
            };
            places.push(Place {
                factor,
                residue,
                order: 0,
            });
        }
        if places.iter().map(|p| p.factor.len() - 1).sum::<usize>() != rank {
            return None;
        }
        fibers.push(Fiber { point, places });
    }
    Some(fibers)
}

/// Check a proposed residue-free remainder independently of the divisor
/// equations. The deck action permutes places, so zero residues imply
/// zero residues of every character projection. With squarefree affine
/// denominators this leaves only non-invariant branch poles. The infinity
/// coefficient is checked by the reversed series in `residue_denominator`.
pub(super) fn check_residue_free(
    basis: &RadicalBasis,
    remainder: &Element,
) -> Option<()> {
    for (j, value) in remainder.coefficients().iter().enumerate() {
        crate::cancellation::checkpoint().ok()?;
        if value.is_zero() {
            continue;
        }
        let coordinate = value.scale_poly(basis.divisors().get(j)?)?;
        if poly::gcd(&coordinate.den, &poly::derivative(&coordinate.den)).len() != 1
            || residue_denominator(basis, &coordinate, j)?.len() != 1
        {
            return None;
        }
    }
    Some(())
}

/// Removes fibers where this coordinate cannot contribute a residue.
/// A nonzero unhandled residue at a ramified place or infinity stops the
/// finite-support procedure.
pub(super) fn residue_denominator(
    basis: &RadicalBasis,
    coefficient: &Frac,
    index: usize,
) -> Option<QPoly> {
    let rank = basis.divisors().len();
    let degree = basis.radicand().len().checked_sub(1)?;
    let divisor = basis.divisors().get(index)?;
    let weight = index.checked_mul(degree)?;
    // The local inertia group at infinity acts nontrivially on Y^i
    // unless n divides i*deg(H). Since residues are invariant under a
    // change of uniformizer, the nontrivial eigenspaces have zero residue.
    if weight.is_multiple_of(rank) {
        let function = coefficient.div(&Frac::polynomial(divisor))?;
        let reversed = basis.radicand().iter().rev().cloned().collect::<QPoly>();
        let exponent = BigRational::new(index.into(), rank.into());
        let series = (index != 0).then_some((reversed.as_slice(), &exponent));
        let residue =
            super::hyperelliptic::at_infinity_power(&function, weight / rank + 1, series)?;
        if !residue.is_zero() {
            return None;
        }
    }
    let mut denominator = coefficient.den.clone();
    for (factor, multiplicity) in basis.factors() {
        let common = poly::gcd(&denominator, factor);
        if common.len() < 2 {
            continue;
        }
        // A simple coefficient pole contributes a residue only if this
        // basis element has order zero at the ramified place.
        if index.checked_mul(usize::try_from(*multiplicity).ok()?)? % rank == 0 {
            return None;
        }
        denominator = rational::div_exact(&denominator, &common)?;
    }
    Some(denominator)
}

fn radical_polynomial(
    rank: usize,
    radicand: BigRational,
) -> QPoly {
    let mut polynomial = vec![BigRational::zero(); rank + 1];
    polynomial[0] = -radicand;
    polynomial[rank] = BigRational::one();
    polynomial
}

/// A full-rank vanishing system proves the space has no nonzero function.
/// Unsupported input or exhaustion of the search budget produces no decision.
pub(super) enum PrincipalSpace {
    Empty,
    Generator(Element),
}
fn principal_function(
    extension: &Extension,
    basis: &RadicalBasis,
    fibers: &[Fiber],
    multiple: i64,
    budget: Budget,
) -> Option<PrincipalSpace> {
    let denominator_orders = fibers
        .iter()
        .map(|fiber| {
            fiber
                .places
                .iter()
                .map(|p| p.order.min(0).checked_neg())
                .collect::<Option<Vec<_>>>()?
                .into_iter()
                .max()?
                .checked_mul(multiple)
        })
        .collect::<Option<Vec<_>>>()?;
    let total_degree = denominator_orders.iter().try_fold(0_usize, |n, &order| {
        n.checked_add(usize::try_from(order).ok()?)
    })?;
    let variables = numerator_coordinates(basis, total_degree, budget.columns)?;
    let mut rows = Vec::new();
    let mut entries = 0;
    for (fiber, &pole_order) in fibers.iter().zip(&denominator_orders) {
        for place in &fiber.places {
            let zero_order =
                usize::try_from(pole_order.checked_add(place.order.checked_mul(multiple)?)?)
                    .ok()?;
            if zero_order == 0 {
                continue;
            }
            if zero_order > MAX_SERIES {
                return None;
            }
            add_place_equations(
                basis,
                &variables,
                (&fiber.point, &place.factor),
                zero_order,
                &mut rows,
                &mut entries,
                budget.entries,
            )?;
        }
    }
    let mut common = vec![BigRational::one()];
    for (fiber, order) in fibers.iter().zip(denominator_orders) {
        let factor = [-fiber.point.clone(), BigRational::one()];
        common = poly::mul(&common, &rational::pow(&factor, u32::try_from(order).ok()?));
    }
    find_principal_function(extension, basis, &variables, &common, rows)
}

/// Basis coordinates compatible with having no pole over infinity.
/// The full divisor has coefficient zero over infinity. Projection onto
/// the Kummer eigenspaces preserves regularity at all places over infinity
/// because the geometric deck transformations permute these places.
pub(super) fn numerator_coordinates(
    basis: &RadicalBasis,
    denominator_degree: usize,
    budget: usize,
) -> Option<Vec<(usize, usize)>> {
    let rank = basis.divisors().len();
    let h = basis.radicand().len().checked_sub(1)?;
    let mut variables = Vec::new();
    for (j, divisor) in basis.divisors().iter().enumerate() {
        let weight = j
            .checked_mul(h)?
            .div_ceil(rank)
            .checked_sub(divisor.len().checked_sub(1)?)?;
        if let Some(degree) = denominator_degree.checked_sub(weight) {
            let columns = variables.len().checked_add(degree.checked_add(1)?)?;
            if columns > budget {
                return None;
            }
            variables.extend((0..=degree).map(|k| (j, k)));
        }
    }
    Some(variables)
}

/// Solve the exact local vanishing constraints in the given affine basis.
pub(super) fn find_principal_function(
    extension: &Extension,
    basis: &RadicalBasis,
    variables: &[(usize, usize)],
    denominator: &[BigRational],
    rows: Vec<Vec<(usize, BigRational)>>,
) -> Option<PrincipalSpace> {
    let rank = extension.degree();
    let matrix = SparseMat {
        rows: rows.len(),
        cols: variables.len(),
        data: rows,
    };
    for prime in sparse_exact::word_primes().take(2) {
        crate::cancellation::checkpoint().ok()?;
        let mut field = Gfp::new(prime);
        if let Some(reduced) = sparse_exact::reduce_rational_matrix_mod_p(&matrix, field)
            && sparse_exact::rank(&mut field, &reduced) == matrix.cols
        {
            // A nonzero full-column minor modulo a prime certifies rank
            // over Q. A rank drop here gives no information in that direction.
            return Some(PrincipalSpace::Empty);
        }
    }
    let zeros = vec![BigRational::zero(); matrix.rows];
    let Solution::Family { nullspace, .. } = sparse_exact::solve(&mut Rationals, &matrix, &zeros)?
    else {
        return None;
    };
    if nullspace.is_empty() {
        return Some(PrincipalSpace::Empty);
    }
    for solution in nullspace {
        if solution.len() != matrix.cols
            || !matrix.data.iter().all(|row| {
                row.iter()
                    .map(|(column, value)| value * &solution[*column])
                    .sum::<BigRational>()
                    .is_zero()
            })
        {
            return None;
        }
        let mut numerators = vec![Vec::new(); rank];
        for (&(j, k), value) in variables.iter().zip(solution) {
            let numerator: &mut QPoly = numerators.get_mut(j)?;
            if !value.is_zero() {
                numerator.resize(k + 1, BigRational::zero());
                *numerator.get_mut(k)? = value;
            }
        }
        let coefficients = numerators
            .iter()
            .zip(basis.divisors())
            .map(|(n, d)| Frac::new(n, &poly::mul(d, denominator)))
            .collect::<Option<_>>()?;
        let function = extension.element(coefficients)?;
        if extension.inverse(&function).is_some() {
            return Some(PrincipalSpace::Generator(function));
        }
    }
    None
}

fn add_place_equations(
    basis: &RadicalBasis,
    variables: &[(usize, usize)],
    (point, place): (&BigRational, &[BigRational]),
    order: usize,
    rows: &mut Vec<Vec<(usize, BigRational)>>,
    entries: &mut usize,
    budget: usize,
) -> Option<()> {
    let place_degree = place.len().checked_sub(1)?;
    let rank = basis.divisors().len();
    let offset = rows.len();
    let new_len = offset.checked_add(order.checked_mul(place_degree)?)?;
    if new_len > budget {
        return None;
    }
    rows.resize_with(new_len, Vec::new);
    let h = taylor(basis.radicand(), point, order);
    let h0 = h.first()?.clone();
    if h0.is_zero() {
        return None;
    }
    let h: QPoly = h.into_iter().map(|q| q / &h0).collect();
    let mut series_by_basis = Vec::with_capacity(rank);
    let mut powers_by_basis = Vec::with_capacity(rank);
    for (j, divisor) in basis.divisors().iter().enumerate() {
        let power = BigRational::new(j.into(), rank.into());
        let coefficients = series_power(&h, &power)?;
        let denominator = taylor(divisor, point, order);
        series_by_basis.push(series_divide(coefficients, &denominator)?);
        let mut y = vec![BigRational::zero(); j];
        y.push(BigRational::one());
        powers_by_basis.push(poly::divrem(&y, place)?.1);
    }
    let mut x_power = vec![BigRational::zero(); order];
    for (column, &(j, k)) in variables.iter().enumerate() {
        if k == 0 {
            x_power.fill(BigRational::zero());
            *x_power.first_mut()? = BigRational::one();
        } else {
            multiply_by_x(&mut x_power, point);
        }
        let expansion = poly::mul(series_by_basis.get(j)?, &x_power);
        for (n, term) in expansion.into_iter().take(order).enumerate() {
            for (d, coefficient) in powers_by_basis.get(j)?.iter().enumerate() {
                if term.is_zero() || coefficient.is_zero() {
                    continue;
                }
                if *entries >= budget {
                    return None;
                }
                *entries += 1;
                rows.get_mut(offset + n * place_degree + d)?
                    .push((column, &term * coefficient));
            }
        }
    }
    Some(())
}

fn multiply_by_x(
    coefficients: &mut [BigRational],
    point: &BigRational,
) {
    for i in (0..coefficients.len()).rev() {
        coefficients[i] = &coefficients[i] * point;
        if i > 0 {
            let previous = coefficients[i - 1].clone();
            coefficients[i] += previous;
        }
    }
}

fn taylor(
    polynomial: &[BigRational],
    point: &BigRational,
    count: usize,
) -> QPoly {
    let mut output = vec![BigRational::zero(); count];
    for term in polynomial.iter().rev() {
        multiply_by_x(&mut output, point);
        if let Some(constant) = output.first_mut() {
            *constant += term;
        }
    }
    output
}

/// For H(0)=1, use H * (H^e)' = e * H' * H^e to avoid series roots.
pub(super) fn series_power(
    h: &[BigRational],
    exponent: &BigRational,
) -> Option<QPoly> {
    let mut output = vec![BigRational::one()];
    for k in 1..h.len() {
        let mut value = BigRational::zero();
        for (l, term) in h.iter().enumerate().take(k + 1).skip(1) {
            let factor = exponent * BigRational::from_integer(l.into())
                - BigRational::from_integer((k - l).into());
            value += factor * term * output.get(k - l)?;
        }
        output.push(value / BigRational::from_integer(k.into()));
    }
    Some(output)
}

pub(super) fn series_divide(
    numerator: QPoly,
    denominator: &[BigRational],
) -> Option<QPoly> {
    let constant = denominator.first()?;
    if constant.is_zero() {
        return None;
    }
    let mut output = Vec::with_capacity(numerator.len());
    for (k, mut term) in numerator.into_iter().enumerate() {
        for (i, coefficient) in denominator.iter().enumerate().take(k + 1).skip(1) {
            term -= coefficient * output.get(k - i)?;
        }
        output.push(term / constant);
    }
    Some(output)
}
