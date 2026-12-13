//! Descend logarithms through the involutions of an even Kummer cover.
//!
//! In a subcover V=Y^s of degree r=n/s, take the odd V-coordinates
//! together. If the squares of all their nonzero residues are in a
//! single positive rational square class d, set Z=sqrt(d)*V. The form
//! divided by sqrt(d) now has rational coefficients in Z, rational
//! residues, and Z^r=d^(r/2)*H. The rational divisor solver therefore
//! applies without constructing matrices over a number field.
//!
//! The even coordinates descend to the next subcover V^2. The terminal
//! odd-degree subcover (or the scalar coordinate) uses rational residues.
//! Only positive constructions are transferred. An obstruction on a
//! different model is never attached to the original curve.

use num_rational::BigRational;
use num_traits::One;
use num_traits::Zero;

use super::super::logarithms::Logarithm;
use super::Budget;
use super::Extension;
use super::Frac;
use super::Local;
use super::LogSearch;
use super::RadicalBasis;
use super::poly;
use super::rational;

pub(in super::super) fn find_directions(
    extension: &Extension,
    basis: &RadicalBasis,
    coefficients: &[Frac],
    budget: Budget,
) -> Option<LogSearch> {
    let n = extension.degree();
    if n < 4 || !n.is_multiple_of(2) || !basis.geometrically_irreducible() {
        return None;
    }
    let mut logarithms = Vec::new();
    let mut stride = 1_usize;
    loop {
        crate::cancellation::checkpoint().ok()?;
        let rank = n / stride;
        let terminal = !rank.is_multiple_of(2);
        // floor((s*j)*m/n) = floor(j*m/r), so the affine integral
        // coefficients transfer without a change of denominator.
        let sector = coefficients
            .iter()
            .step_by(stride)
            .enumerate()
            .map(|(j, value)| {
                if terminal || j % 2 == 1 {
                    value.clone()
                } else {
                    Frac::zero()
                }
            })
            .collect::<Vec<_>>();
        if let Spectrum::Nonzero(logarithm) =
            solve_sector(extension, basis, stride, sector, budget)?
        {
            logarithms.push(logarithm);
        }
        if terminal {
            break;
        }
        if rank == 2 {
            // Keep the last scalar in the quadratic model to use the
            // same checked principal-function and rendering machinery.
            let scalar = vec![coefficients.first()?.clone()];
            if let Spectrum::Nonzero(logarithm) =
                solve_sector(extension, basis, stride, scalar, budget)?
            {
                logarithms.push(logarithm);
            }
            break;
        }
        stride = stride.checked_mul(2)?;
    }
    (!logarithms.is_empty()).then_some(LogSearch::NumberFieldFound(logarithms))
}

/// A zero residue spectrum is a successful decision. The outer `Option`
/// remains reserved for unsupported sectors or exhausted work.
enum Spectrum<T> {
    Zero,
    Nonzero(T),
}

fn solve_sector(
    extension: &Extension,
    basis: &RadicalBasis,
    stride: usize,
    mut sector: Vec<Frac>,
    budget: Budget,
) -> Option<Spectrum<Logarithm>> {
    if sector.iter().all(Frac::is_zero) {
        return Some(Spectrum::Zero);
    }
    let rank = extension.degree().checked_div(stride)?;
    let mut model = RadicalBasis::new(basis.radicand().to_vec(), rank)?;
    let Spectrum::Nonzero(square) = square_class(&model, &sector, budget)? else {
        return Some(Spectrum::Zero);
    };
    if !square.is_one() {
        if !rank.is_multiple_of(2) || sector.iter().step_by(2).any(|f| !f.is_zero()) {
            return None;
        }
        let factor = square.pow(i32::try_from(rank / 2).ok()?);
        let twisted = RadicalBasis::new(rational::scale(model.radicand(), &factor), rank)?;
        if twisted.divisors() != model.divisors() {
            return None;
        }
        model = twisted;
        for (j, value) in sector.iter_mut().enumerate().skip(1).step_by(2) {
            let divisor = square.pow(i32::try_from(j.div_ceil(2)).ok()?);
            *value = value.scale_poly(&[divisor.recip()])?;
        }
    }
    let mut defining = vec![Vec::new(); rank.checked_add(1)?];
    *defining.first_mut()? = rational::neg(model.radicand());
    *defining.last_mut()? = vec![BigRational::one()];
    let cover = Extension::new(defining)?;
    let LogSearch::Found(weight, argument) =
        super::find_logarithm(&cover, &model, &sector, budget)?
    else {
        return None;
    };
    // Undo Z=sqrt(d)*Y^s in the argument. Its norm must have zero
    // derivative for the logarithmic slope to descend to Q(x,Y).
    let mut even = vec![Frac::zero(); extension.degree()];
    let mut odd = vec![Frac::zero(); extension.degree()];
    for (j, value) in argument.coefficients().iter().enumerate() {
        let factor = square.pow(i32::try_from(j / 2).ok()?);
        let target = if square.is_one() || j.is_multiple_of(2) {
            &mut even
        } else {
            &mut odd
        };
        *target.get_mut(j.checked_mul(stride)?)? = value.scale_poly(&[factor])?;
    }
    let even = extension.element(even)?;
    let log = if square.is_one() {
        Logarithm::Rational(weight, even)
    } else {
        Logarithm::Quadratic {
            square,
            weight,
            argument: [even, extension.element(odd)?],
        }
    };
    // resolve_logarithm checks each slope and the full residual in the
    // source extension, after all sectors have been recombined.
    Some(Spectrum::Nonzero(log))
}

/// Classify all geometric residues using the minimal polynomial of R².
/// A zero spectrum needs no logarithm. A non-split spectrum, incompatible
/// classes, or a negative square leaves this construction undecided.
fn square_class(
    basis: &RadicalBasis,
    sector: &[Frac],
    budget: Budget,
) -> Option<Spectrum<BigRational>> {
    let mut class = None;
    let mut visit = |local: Local| -> Option<()> {
        crate::cancellation::checkpoint().ok()?;
        let residue = local.residue(basis, sector)?;
        if residue.iter().all(Vec::is_empty) {
            return Some(());
        }
        let squared = local.algebra.mul(&residue, &residue)?;
        let polynomial = local.algebra.minimal_polynomial(&squared, budget.entries)?;
        let roots = poly::rational_roots(&polynomial);
        if roots.len() != polynomial.len().checked_sub(1)? {
            return None;
        }
        for value in roots.into_iter().filter(|v| !v.is_zero()) {
            if value < BigRational::zero() {
                return None;
            }
            let d = class.get_or_insert_with(|| {
                if rational::rational_sqrt(&value).is_some() {
                    BigRational::one()
                } else {
                    value.clone()
                }
            });
            rational::rational_sqrt(&(value / &*d))?;
        }
        Some(())
    };
    for (p, order) in super::support_partition(basis, sector)? {
        visit(Local::finite(basis, p, order)?)?;
    }
    visit(Local::infinity(basis)?)?;
    Some(class.map_or(Spectrum::Zero, Spectrum::Nonzero))
}
