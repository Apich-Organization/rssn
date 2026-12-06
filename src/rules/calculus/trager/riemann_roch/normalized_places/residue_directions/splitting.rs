//! The common field needs to split residue values only. A divisor stratum
//! is the factor of the original closed residue field cut out by one value.

#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    reason = "the indices are bounded by checked polynomial degrees and field-coordinate sizes"
)]

use num_traits::One;
use num_traits::Zero;

use super::super::super::coefficients::Coefficients;
use super::super::super::coefficients::Polynomials;
use super::super::super::coefficients::trim;
use super::super::residue;
use super::Failure;
use super::LocalBudget;
use super::Number;
use super::NumberField;
use super::Q;
use super::Stop;
use super::checkpoint;
use super::linear;

/// The exact value and the monic factor describing its points after base
/// change. The factor is in the old closed place generator, over `K`.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super::super::super) struct Group {
    value: Number,
    factor: Vec<Number>,
}

impl Group {
    /// A conjugate residue value in the admitted common field.
    pub(in super::super::super::super) const fn value(&self) -> &Number {
        &self.value
    }

    /// The closed-fiber block after base change to the common K. Its
    /// variable is the generator of the original place's residue field.
    pub(in super::super::super::super) fn factor(&self) -> &[Number] {
        &self.factor
    }

    /// The total closed-point degree of this stratum over K.
    pub(in super::super::super::super) const fn degree(&self) -> usize {
        self.factor.len() - 1
    }
}

pub(super) fn sort_roots(roots: &mut [Number]) {
    roots.sort_by(|a, b| a.coordinates().cmp(b.coordinates()));
}

pub(super) fn verify_roots(
    field: &NumberField,
    polynomial: &[Q],
    roots: &[Number],
) -> bool {
    polynomial.len() >= 2
        && polynomial.last().is_some_and(One::is_one)
        && roots.len() == polynomial.len() - 1
        && roots
            .windows(2)
            .all(|pair| pair[0].coordinates() < pair[1].coordinates())
        && roots
            .iter()
            .all(|root| field.admits(root) && field.is_zero(&evaluate(field, polynomial, root)))
}

/// Decomposes the residue polynomial over K by the already verified finite
/// étale algebra mechanism. When all factors are linear over K, their
/// roots are mapped back through the isomorphism into the original basis.
pub(super) fn discover_roots(
    field: &NumberField,
    polynomial: &[Q],
    budget: LocalBudget,
) -> Result<Vec<Number>, Failure> {
    if let [constant, leading] = polynomial {
        if !leading.is_one() {
            return Err(Stop::Arithmetic.into());
        }
        return Ok(vec![field.embed(-constant)]);
    }
    let dimension = linear::degree(field, budget)?;
    if dimension == 1 {
        return Err(Failure::MissingConstantExtension {
            polynomial: polynomial.to_vec(),
        });
    }
    let lifted: Vec<_> = polynomial.iter().cloned().map(|q| field.embed(q)).collect();
    let decomposition = residue::closed_points(field, &lifted, budget)?;
    let mut roots = Vec::new();
    for component in decomposition {
        checkpoint()?;
        let component_dimension = component.field.generator().len() - 1;
        if component_dimension != dimension {
            return Err(Failure::MissingConstantExtension {
                polynomial: polynomial.to_vec(),
            });
        }
        let mut powers = Vec::with_capacity(dimension);
        let mut power = component.field.embed(Q::one());
        for _ in 0..dimension {
            powers.push(power.clone());
            power = component.field.mul(&power, &component.previous_generator);
        }
        let mut coordinates = linear::coordinates(
            &powers,
            std::slice::from_ref(&component.root),
            dimension,
            budget,
        )?
        .ok_or(Stop::Arithmetic)?;
        let coordinate = coordinates.pop().ok_or(Stop::Arithmetic)?;
        roots.push(field.constant(&coordinate)?);
    }
    sort_roots(&mut roots);
    if !verify_roots(field, polynomial, &roots) {
        return Err(Stop::Arithmetic.into());
    }
    Ok(roots)
}

pub(super) fn groups(
    common: &NumberField,
    original: &NumberField,
    residue: &Number,
    roots: &[Number],
) -> Result<Vec<Group>, Stop> {
    if roots.is_empty() {
        return Err(Stop::Arithmetic);
    }
    let polynomials = Polynomials(common);
    let original_polynomial: Vec<_> = original
        .generator()
        .iter()
        .cloned()
        .map(|a| common.embed(Q::from_integer(a)))
        .collect();
    let degree = original_polynomial.len() - 1;
    if !degree.is_multiple_of(roots.len()) {
        return Err(Stop::Arithmetic);
    }
    let relative_degree = degree / roots.len();
    let mut result = Vec::new();
    let mut product = vec![common.embed(Q::one())];
    for value in roots {
        checkpoint()?;
        let mut expression: Vec<_> = residue
            .coordinates()
            .iter()
            .cloned()
            .map(|q| common.embed(q))
            .collect();
        if expression.is_empty() {
            expression.push(common.embed(Q::zero()));
        }
        expression[0] = common.sub(&expression[0], value);
        trim(common, &mut expression);
        let factor = polynomials
            .gcd(&original_polynomial, &expression)
            .ok_or(Stop::Arithmetic)?;
        if factor.len() != relative_degree + 1
            || polynomials
                .gcd(&product, &factor)
                .ok_or(Stop::Arithmetic)?
                .len()
                != 1
        {
            return Err(Stop::Arithmetic);
        }
        product = polynomials.mul(&product, &factor);
        result.push(Group {
            value: value.clone(),
            factor,
        });
    }
    if product != original_polynomial {
        return Err(Stop::Arithmetic);
    }
    Ok(result)
}

fn evaluate(
    field: &NumberField,
    polynomial: &[Q],
    at: &Number,
) -> Number {
    polynomial
        .iter()
        .rev()
        .fold(field.embed(Q::zero()), |acc, c| {
            field.add(&field.mul(&acc, at), &field.embed(c.clone()))
        })
}
