//! A finite separable layer over an existing monomial tower.
//!
//! The power basis in `K[Y]/P` carries exact coefficient-field arithmetic.
//! The extended derivation is forced by `DP(Y)=0`, so that
//! `DY = -(D_K P)(Y)/P_Y(Y)`. Here `D_K` differentiates only coefficients.
//! See Bronstein's [elementary integration tutorial, §§3.8–3.9][bronstein].
//!
//! A Kummer relation `Y^n = B` makes the derivative diagonal in this
//! basis. In that case the in-field primitive equations are ordinary
//! Risch equations over the existing tower. Over Q(x), a general
//! separable relation yields a coupled rational differential system
//! whose bounded solutions are solved and checked exactly.
//!
//! [bronstein]: https://www-sop.inria.fr/cafe/Manuel.Bronstein/publications/issac98.pdf

mod holomorphic;
mod lazy_hermite;
mod logarithms;
mod primitive_fraction;
mod rational_curve;
mod syntax;

use super::Q;
use super::elem::Coeff;
use super::elem::Elem;
use super::linear_rde;
use super::poly;
use super::rational_rde;
use super::tower::Tower;
use super::tower_rde;
use crate::rules::calculus::algebraic_field::Frac;

pub(in crate::rules::calculus) use syntax::ExplicitAnalysis;
pub(in crate::rules::calculus) use syntax::PrimitiveObstruction;
pub(in crate::rules::calculus) use syntax::analyze_algebraic_exponential;
pub(in crate::rules::calculus) use syntax::analyze_algebraic_primitive;
pub(in crate::rules::calculus) use syntax::analyze_explicit;
pub(in crate::rules::calculus) use syntax::analyze_quadratic_curve;
pub(in crate::rules::calculus) use syntax::check_explicit_plane_obstruction;
pub(super) use syntax::integrate;
pub(in crate::rules::calculus) use syntax::integrate_curve_special;
pub(in crate::rules::calculus) use syntax::obstruction;
pub(super) use syntax::real_constant_at;

/// A reduced element of the quotient, in ascending powers of Y. Element
/// values on one extension must be consumed by that same extension.
#[derive(Clone, Debug, Default)]
struct Element(Vec<Elem>);

impl Element {
    const fn is_zero(&self) -> bool {
        self.0.is_empty()
    }
}

struct Extension<'a> {
    tower: &'a Tower,
    modulus: Vec<Elem>,
    d_generator: Element,
}

impl<'a> Extension<'a> {
    /// Validates a monic separable defining polynomial. A reducible but
    /// separable input is a product of fields. Its units and derivative are
    /// still well-defined, and positive identities hold on each branch.
    fn new(
        tower: &'a Tower,
        modulus: Vec<Elem>,
    ) -> Option<Self> {
        let modulus = poly::trim(modulus);
        if modulus.len() < 3
            || !modulus.last()?.is_one()
            || modulus
                .iter()
                .any(|coefficient| coefficient.depth() > tower.depth())
        {
            return None;
        }
        let inverse_separant = poly::inverse_mod(&poly::formal_derivative(&modulus), &modulus)?;
        let derivatives = modulus
            .iter()
            .map(|coefficient| coefficient.deriv(tower).neg())
            .collect::<Vec<_>>();
        let d_generator =
            Element(poly::divrem(&poly::mul(&derivatives, &inverse_separant), &modulus)?.1);
        let extension = Self {
            tower,
            modulus,
            d_generator,
        };
        // Check the coefficient differential and the separant product in
        // the exact quotient before making the new derivation available.
        let relation = extension.derivative_polynomial(&extension.modulus)?;
        relation.is_zero().then_some(extension)
    }
}

// Elements do not carry a runtime modulus. Keep the four operations that
// already preserve reduced degree on the same receiver as multiplication.
#[allow(
    clippy::unused_self,
    reason = "Generator, scalar injection, addition and subtraction stay tied to the chosen quotient field even when no modular reduction is required."
)]
impl Extension<'_> {
    fn generator(&self) -> Element {
        Element(vec![Elem::zero(), Elem::one()])
    }

    fn scalar(
        &self,
        coefficient: Elem,
    ) -> Element {
        Element(poly::trim(vec![coefficient]))
    }

    fn add(
        &self,
        a: &Element,
        b: &Element,
    ) -> Element {
        Element(poly::add(&a.0, &b.0))
    }

    fn sub(
        &self,
        a: &Element,
        b: &Element,
    ) -> Element {
        Element(poly::sub(&a.0, &b.0))
    }
}
impl Extension<'_> {
    fn mul(
        &self,
        a: &Element,
        b: &Element,
    ) -> Option<Element> {
        self.reduce(poly::mul(&a.0, &b.0))
    }

    fn reduce(
        &self,
        coefficients: Vec<Elem>,
    ) -> Option<Element> {
        if coefficients.len() < self.modulus.len() {
            return Some(Element(poly::trim(coefficients)));
        }
        Some(Element(poly::divrem(&coefficients, &self.modulus)?.1))
    }

    fn inverse(
        &self,
        element: &Element,
    ) -> Option<Element> {
        if let [coefficient] = element.0.as_slice() {
            return Some(self.scalar(coefficient.inv()?));
        }
        Some(Element(poly::inverse_mod(&element.0, &self.modulus)?))
    }

    fn power(
        &self,
        element: &Element,
        exponent: i64,
    ) -> Option<Element> {
        let mut power = if exponent < 0 {
            self.inverse(element)?
        } else {
            element.clone()
        };
        let mut result = self.scalar(Elem::one());
        let mut count = exponent.unsigned_abs();
        while count > 0 {
            if count & 1 == 1 {
                result = self.mul(&result, &power)?;
            }
            count >>= 1;
            if count > 0 {
                power = self.mul(&power, &power)?;
            }
        }
        Some(result)
    }

    fn derivative(
        &self,
        element: &Element,
    ) -> Option<Element> {
        self.derivative_polynomial(&element.0)
    }

    fn derivative_polynomial(
        &self,
        coefficients: &[Elem],
    ) -> Option<Element> {
        let direct = coefficients
            .iter()
            .map(|coefficient| coefficient.deriv(self.tower))
            .collect::<Vec<_>>();
        let tail = poly::mul(&poly::formal_derivative(coefficients), &self.d_generator.0);
        // Reduce the two terms before adding rational coordinates. The
        // eliminations in the power basis can cancel denominators in the
        // tail before the larger coefficient denominators are combined.
        Some(self.add(&self.reduce(direct)?, &self.reduce(tail)?))
    }

    /// Attempts an in-field primitive of `input`. The coordinate solve is
    /// only enabled when D(Y) is a scalar times Y, which implies that each
    /// basis coordinate solves `Dv_j + j*(DY/Y)*v_j = input_j`.
    fn primitive(
        &self,
        input: &Element,
    ) -> Option<Element> {
        let slope = match self.d_generator.0.as_slice() {
            | [] => Elem::zero(),
            | [zero, slope] if zero.is_zero() => slope.clone(),
            | _ => return None,
        };
        let mut coefficients = Vec::with_capacity(input.0.len());
        for (index, coefficient) in input.0.iter().enumerate() {
            crate::cancellation::checkpoint().ok()?;
            if coefficient.is_zero() {
                coefficients.push(Elem::zero());
                continue;
            }
            let weight = Elem::from_q(&Q::from_integer(index.into()));
            let connection = slope.mul(&weight);
            let solution = self
                .solve_in_generator(&connection, coefficient)
                .or_else(|| {
                    tower_rde::solve(&connection, coefficient, self.tower.depth(), self.tower)
                })?;
            coefficients.push(solution);
        }
        let candidate = Element(poly::trim(coefficients));
        self.sub(&self.derivative(&candidate)?, input)
            .is_zero()
            .then_some(candidate)
    }

    /// Solves Dv + a*v = b over a finite separable extension of Q(x).
    /// A column of the connection is `D(e_j) + a * e_j` in the power basis.
    /// The exact rational system supplies both the positive identity and
    /// a qualified inconsistency when all local bounds were established.
    fn rational_connection(
        &self,
        multiplier: &Element,
        target: &Element,
    ) -> Result<Option<Element>, rational_rde::RdeError> {
        use rational_rde::RdeError;

        let matrix = self.rational_connection_matrix(multiplier)?;
        let degree = matrix.len();
        let mut rhs = vec![Frac::zero(); degree];
        for (out, coefficient) in rhs.iter_mut().zip(&target.0) {
            *out = tower_rde::as_fraction(coefficient).ok_or(RdeError::Arithmetic)?;
        }
        let Some(solution) = linear_rde::solve(&matrix, &rhs)? else {
            return Ok(None);
        };
        let candidate = rational_coordinates(solution)?;
        let derivative = self.derivative(&candidate).ok_or(RdeError::Arithmetic)?;
        let term = self
            .mul(multiplier, &candidate)
            .ok_or(RdeError::Arithmetic)?;
        if !self.sub(&self.add(&derivative, &term), target).is_zero() {
            return Err(RdeError::Arithmetic);
        }
        Ok(Some(candidate))
    }

    /// Limited integration over a finite algebraic field, Dv = b + c*r.
    /// A geometric function field has constants Q, whereas an admitted
    /// constant number field needs the entire power basis for c. Each
    /// basis coefficient of c gets a coordinate with derivative zero.
    fn limited_connection(
        &self,
        b: &Element,
        r: &Element,
    ) -> Result<Option<(Element, Element)>, rational_rde::RdeError> {
        use rational_rde::RdeError;

        let mut matrix = self.rational_connection_matrix(&Element::default())?;
        let dimension = matrix.len();
        let constants = if self.d_generator.is_zero() {
            dimension
        } else {
            1
        };
        let row_count = dimension.checked_add(constants).ok_or(RdeError::Budget)?;
        let coefficient = |value: &Element, i: usize| {
            value.0.get(i).map_or_else(
                || Ok(Frac::zero()),
                |value| tower_rde::as_fraction(value).ok_or(RdeError::Arithmetic),
            )
        };
        let generator = self.generator();
        let mut column = r.clone();
        for index in 0..constants {
            for (i, row) in matrix.iter_mut().enumerate() {
                row.push(coefficient(&column, i)?);
            }
            if index + 1 < constants {
                column = self.mul(&column, &generator).ok_or(RdeError::Arithmetic)?;
            }
        }
        let mut target = (0..dimension)
            .map(|i| coefficient(b, i))
            .collect::<Result<Vec<_>, _>>()?;
        matrix.resize_with(row_count, || vec![Frac::zero(); row_count]);
        target.resize(row_count, Frac::zero());
        let Some(mut solution) = linear_rde::solve(&matrix, &target)? else {
            return Ok(None);
        };
        let constant = rational_coordinates(solution.split_off(dimension))?;
        let d_constant = self.derivative(&constant).ok_or(RdeError::Arithmetic)?;
        let primitive = rational_coordinates(solution)?;
        let scaled = self.mul(r, &constant).ok_or(RdeError::Arithmetic)?;
        let expected = self.add(b, &scaled);
        let derivative = self.derivative(&primitive).ok_or(RdeError::Arithmetic)?;
        (d_constant.is_zero() && self.sub(&derivative, &expected).is_zero())
            .then_some(Some((primitive, constant)))
            .ok_or(RdeError::Arithmetic)
    }

    /// Projects a first-order system over the algebraic field onto
    /// rational coordinates. Algebraic coefficient constraints remain
    /// simultaneous rows of the exact rational solve.
    fn coupled_connection(
        &self,
        matrix: &[Vec<Element>],
        target: &[Element],
        constraints: &[(Vec<Element>, Element)],
    ) -> Result<Option<Vec<Element>>, rational_rde::RdeError> {
        use rational_rde::RdeError;
        let width = target.len();
        let rank = poly::degree(&self.modulus).ok_or(RdeError::Arithmetic)?;
        let dimension = width.checked_mul(rank).ok_or(RdeError::Budget)?;
        if dimension > linear_rde::MAX_DIMENSION {
            return Err(RdeError::Budget);
        }
        if width == 0
            || matrix.len() != width
            || matrix.iter().any(|row| row.len() != width)
            || constraints.iter().any(|(row, _)| row.len() != width)
        {
            return Err(RdeError::Arithmetic);
        }
        let base = self.rational_connection_matrix(&Element::default())?;
        let generator = self.generator();
        let mut basis = vec![self.scalar(Elem::one())];
        for index in 1..rank {
            basis.push(
                self.mul(&basis[index - 1], &generator)
                    .ok_or(RdeError::Arithmetic)?,
            );
        }
        let coefficient = |value: &Element, k: usize| {
            value.0.get(k).map_or_else(
                || Ok(Frac::zero()),
                |value| tower_rde::as_fraction(value).ok_or(RdeError::Arithmetic),
            )
        };
        let lift = |row: &[Element]| {
            let mut out = vec![vec![Frac::zero(); dimension]; rank];
            for (j, multiplier) in row.iter().enumerate() {
                if multiplier.is_zero() {
                    continue;
                }
                for (column, basis) in basis.iter().enumerate() {
                    let image = self.mul(multiplier, basis).ok_or(RdeError::Arithmetic)?;
                    for (i, row) in out.iter_mut().enumerate() {
                        row[j * rank + column] = coefficient(&image, i)?;
                    }
                }
            }
            Ok(out)
        };
        let mut a = Vec::with_capacity(dimension);
        let mut b = Vec::with_capacity(dimension);
        for (index, (row, target)) in matrix.iter().zip(target).enumerate() {
            let mut lifted = lift(row)?;
            for (i, row) in lifted.iter_mut().enumerate() {
                for (j, coefficient) in base[i].iter().enumerate() {
                    let cell = &mut row[index * rank + j];
                    *cell = cell.add(coefficient).ok_or(RdeError::Arithmetic)?;
                }
                b.push(coefficient(target, i)?);
            }
            a.extend(lifted);
        }
        let mut equations = Vec::new();
        for (row, target) in constraints {
            for (i, coefficients) in lift(row)?.into_iter().enumerate() {
                equations.push(linear_rde::Constraint {
                    coefficients,
                    value: coefficient(target, i)?,
                });
            }
        }
        let solution = linear_rde::solve_constrained(&a, &b, &equations)?;
        solution
            .map(|solution| {
                solution
                    .chunks(rank)
                    .map(|row| rational_coordinates(row.to_vec()))
                    .collect()
            })
            .transpose()
    }

    fn rational_connection_matrix(
        &self,
        multiplier: &Element,
    ) -> Result<Vec<Vec<Frac>>, rational_rde::RdeError> {
        use rational_rde::RdeError;
        if self.tower.depth() != 1 {
            return Err(RdeError::Arithmetic);
        }
        let degree = poly::degree(&self.modulus).ok_or(RdeError::Arithmetic)?;
        let mut matrix = vec![vec![Frac::zero(); degree]; degree];
        let mut basis = self.scalar(Elem::one());
        let generator = self.generator();
        for column in 0..degree {
            crate::cancellation::checkpoint().map_err(|_| RdeError::Budget)?;
            let derivative = self.derivative(&basis).ok_or(RdeError::Arithmetic)?;
            let product = self.mul(multiplier, &basis).ok_or(RdeError::Arithmetic)?;
            let connection = self.add(&derivative, &product);
            for (row, value) in connection.0.iter().enumerate() {
                matrix[row][column] = tower_rde::as_fraction(value)
                    .ok_or(RdeError::Arithmetic)?
                    .neg();
            }
            basis = self.mul(&basis, &generator).ok_or(RdeError::Arithmetic)?;
        }
        Ok(matrix)
    }

    /// A logarithmic derivative is witnessed by a unit satisfying Dv = a*v.
    /// A null vector from a single component of a reducible algebra is
    /// insufficient: its inverse must exist in the declared algebra.
    fn logarithm_argument(
        &self,
        slope: &Element,
    ) -> Result<Option<Element>, rational_rde::RdeError> {
        use rational_rde::RdeError;

        let matrix = self.rational_connection_matrix(&Element(poly::scale(
            &slope.0,
            &Elem::from_q(&-Q::one()),
        )))?;
        let Some(solution) = linear_rde::solve_homogeneous(&matrix)? else {
            return Ok(None);
        };
        let argument = rational_coordinates(solution)?;
        if self.inverse(&argument).is_none() {
            return Err(RdeError::Arithmetic);
        }
        let derivative = self.derivative(&argument).ok_or(RdeError::Arithmetic)?;
        let expected = self.mul(slope, &argument).ok_or(RdeError::Arithmetic)?;
        self.sub(&derivative, &expected)
            .is_zero()
            .then_some(Some(argument))
            .ok_or(RdeError::Arithmetic)
    }

    fn trace(
        &self,
        value: &Element,
    ) -> Option<Elem> {
        let degree = poly::degree(&self.modulus)?;
        let y = self.generator();
        let mut image = value.0.clone();
        let mut trace = Elem::zero();
        for column in 0..degree {
            if let Some(coefficient) = image.get(column) {
                trace = trace.add(coefficient);
            }
            image = self.mul(&Element(image), &y)?.0;
        }
        Some(trace)
    }

    /// If dividing by Dt puts both coefficients in Q(t), ordinary rational
    /// RDE over the coordinate t applies. This can find primitives at a
    /// normal pole even when the general tower's local recurrence stops.
    fn solve_in_generator(
        &self,
        a: &Elem,
        b: &Elem,
    ) -> Option<Elem> {
        let level = self.tower.depth();
        if level <= 1 {
            return None;
        }
        let speed_inverse = Elem::gen_at(level).deriv(self.tower).inv()?;
        let a = in_generator(&a.mul(&speed_inverse), level)?;
        let b = in_generator(&b.mul(&speed_inverse), level)?;
        let solution = rational_rde::solve(&a, &b, 192).ok()??;
        let numerator = solution.num.iter().map(Elem::from_q).collect();
        let denominator = solution.den.iter().map(Elem::from_q).collect();
        Elem::ratio(level, numerator, denominator)
    }
}

fn rational_coordinates(solution: Vec<Frac>) -> Result<Element, rational_rde::RdeError> {
    use rational_rde::RdeError;
    let coefficients = solution
        .into_iter()
        .map(tower_rde::from_fraction)
        .collect::<Option<Vec<_>>>()
        .ok_or(RdeError::Arithmetic)?;
    Ok(Element(poly::trim(coefficients)))
}

fn in_generator(
    element: &Elem,
    level: usize,
) -> Option<Frac> {
    if let Some(constant) = element.as_q() {
        return Some(Frac::constant(constant));
    }
    if element.depth() != level {
        return None;
    }
    let (numerator, denominator) = element.parts()?;
    let numerator = numerator
        .iter()
        .map(Elem::as_q)
        .collect::<Option<Vec<_>>>()?;
    let denominator = denominator
        .iter()
        .map(Elem::as_q)
        .collect::<Option<Vec<_>>>()?;
    Frac::new(&numerator, &denominator)
}

#[cfg(test)]
mod tests;
