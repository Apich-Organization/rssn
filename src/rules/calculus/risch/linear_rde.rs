//! Rational solutions of a linear differential system over Q(x).
//!
//! For `Dy = A y + b`, adjoin a last coordinate 1 with derivative zero.
//! Successive rows `v, Dv+vA, ...` then give the derivatives of a selected
//! coordinate of the augmented system. Their first dependence over Q(x)
//! is a scalar annihilator for that coordinate. The finite and infinite
//! indicial polynomials bound poles of every rational solution. This is
//! the scalar local bound of [Abramov][abramov] applied to the coordinate
//! annihilators; [Barkatou][barkatou] develops a direct system reduction.
//!
//! Only irreducible factors of the input denominators are needed. At any
//! other finite point a rational solution with a pole of maximal order in
//! one coordinate would have a higher pole after differentiation than
//! the right-hand side. Ignoring apparent singularities of the scalar
//! annihilators avoids factoring their leading coefficients.
//!
//! [abramov]: https://www.mathnet.ru/eng/zvmmf/v29/i11/p1611
//! [barkatou]: https://algo.inria.fr/seminars/sem96-97/barkatou.html

mod local;

use num_traits::Signed;
use num_traits::ToPrimitive;

use super::Q;
use super::elem::Coeff;
use super::modular_linear;
use super::poly;
use super::rational_rde::RdeError;
use super::rational_rde::{
    self,
};
use crate::rules::calculus::algebraic_field as x;
use crate::rules::calculus::algebraic_field::Frac;
use crate::rules::poly::univariate::QPoly;
use crate::rules::poly::univariate::{
    self,
};

pub(super) const MAX_DIMENSION: usize = 12;
const MAX_DEGREE: usize = 192;
const MAX_CELLS: usize = 262_144;

type Checked<T> = Result<T, RdeError>;

/// Returns a particular rational solution or an exact inconsistency
/// after all coordinate pole bounds have been established. A resource
/// ceiling or incomplete arithmetic returns an error.
pub(super) fn solve(
    a: &[Vec<Frac>],
    b: &[Frac],
) -> Checked<Option<Vec<Frac>>> {
    solve_constrained(a, b, &[])
}

/// An additional algebraic equality between coordinates of a solution.
pub(super) struct Constraint {
    pub coefficients: Vec<Frac>,
    pub value: Frac,
}

/// Solves an explicit differential system with simultaneous algebraic
/// constraints. The differential system alone bounds all solutions.
/// The final coefficient matrix enforces the algebraic rows as well,
/// preserving freedom in the homogeneous solutions.
pub(super) fn solve_constrained(
    a: &[Vec<Frac>],
    b: &[Frac],
    constraints: &[Constraint],
) -> Checked<Option<Vec<Frac>>> {
    let dimension = b.len();
    if dimension == 0
        || a.len() != dimension
        || a.iter().any(|row| row.len() != dimension)
        || constraints
            .iter()
            .any(|row| row.coefficients.len() != dimension)
    {
        return Err(RdeError::Arithmetic);
    }
    if b.iter().all(Frac::is_zero) && constraints.iter().all(|row| row.value.is_zero()) {
        return Ok(Some(vec![Frac::zero(); dimension]));
    }
    if dimension > MAX_DIMENSION {
        return Err(RdeError::Budget);
    }
    if constraints.is_empty()
        && let ([row], [rhs]) = (a, b)
    {
        return Ok(rational_rde::solve(&row[0].neg(), rhs, MAX_DEGREE)?.map(|value| vec![value]));
    }
    let factors = pole_factors(a, b)?;
    let direct = local::bounds(a, b, &factors)
        .ok()
        .flatten()
        .and_then(|bounds| solve_bounded(a, b, constraints, &bounds).ok());
    let decision = match direct {
        | Some(decision) => decision,
        | None => solve_bounded(a, b, constraints, &system_bounds(a, b, &factors)?)?,
    };
    let Some(solution) = decision else {
        return Ok(None);
    };
    verify_solution(a, b, constraints, &solution)?;
    Ok(Some(solution))
}

/// A contradiction in an exact finite section containing every rational
/// solution. The replay derives the same pole bounds and verifies the row
/// functional; it does not rerun either linear solve.
#[derive(Clone, Debug)]
pub(super) struct SystemInconsistency {
    bounds: BoundMethod,
    functional: Vec<Q>,
}

#[derive(Clone, Copy, Debug)]
enum BoundMethod {
    Direct,
    Annihilator,
}

impl BoundMethod {
    fn bounds(
        self,
        a: &[Vec<Frac>],
        b: &[Frac],
        factors: &[QPoly],
    ) -> Checked<Option<Vec<Bound>>> {
        match self {
            | Self::Direct => local::bounds(a, b, factors),
            | Self::Annihilator => system_bounds(a, b, factors).map(Some),
        }
    }
}

fn proof_input(
    a: &[Vec<Frac>],
    b: &[Frac],
    constraints: &[Constraint],
) -> Checked<()> {
    let n = b.len();
    if n == 0
        || a.len() != n
        || a.iter().any(|row| row.len() != n)
        || constraints.iter().any(|row| row.coefficients.len() != n)
    {
        return Err(RdeError::Arithmetic);
    }
    if n > MAX_DIMENSION {
        return Err(RdeError::Budget);
    }
    Ok(())
}

impl SystemInconsistency {
    pub(super) fn prove(
        a: &[Vec<Frac>],
        b: &[Frac],
        constraints: &[Constraint],
    ) -> Checked<Option<Self>> {
        proof_input(a, b, constraints)?;
        let factors = pole_factors(a, b)?;
        for bounds in [BoundMethod::Direct, BoundMethod::Annihilator] {
            let Ok(Some(section)) = bounds.bounds(a, b, &factors) else {
                continue;
            };
            let Ok(system) = bounded_system(a, b, constraints, &section) else {
                continue;
            };
            return Ok(system
                .contradiction()?
                .map(|functional| Self { bounds, functional }));
        }
        Err(RdeError::Budget)
    }

    pub(super) fn check(
        &self,
        a: &[Vec<Frac>],
        b: &[Frac],
        constraints: &[Constraint],
    ) -> Checked<bool> {
        proof_input(a, b, constraints)?;
        let factors = pole_factors(a, b)?;
        let Some(section) = self.bounds.bounds(a, b, &factors)? else {
            return Ok(false);
        };
        let system = bounded_system(a, b, constraints, &section)?;
        system.check_functional(&self.functional)
    }
}

/// Returns a nonzero rational solution of Dv=A*v, with the same exact
/// coordinate bounds used by the inhomogeneous solver.
pub(super) fn solve_homogeneous(a: &[Vec<Frac>]) -> Checked<Option<Vec<Frac>>> {
    let dimension = a.len();
    if dimension == 0 || a.iter().any(|row| row.len() != dimension) {
        return Err(RdeError::Arithmetic);
    }
    if dimension > MAX_DIMENSION {
        return Err(RdeError::Budget);
    }
    let b = vec![Frac::zero(); dimension];
    let factors = pole_factors(a, &b)?;
    let direct = local::bounds(a, &b, &factors)
        .ok()
        .flatten()
        .and_then(|bounds| nonzero_homogeneous(a, &b, &bounds).ok());
    let decision = match direct {
        | Some(decision) => decision,
        | None => nonzero_homogeneous(a, &b, &system_bounds(a, &b, &factors)?)?,
    };
    if let Some(solution) = &decision {
        verify_solution(a, &b, &[], solution)?;
    }
    Ok(decision)
}

fn nonzero_homogeneous(
    a: &[Vec<Frac>],
    b: &[Frac],
    bounds: &[Bound],
) -> Checked<Option<Vec<Frac>>> {
    let mut system = BoundedSystem::new(bounds)?;
    for (index, row) in a.iter().enumerate() {
        let row: Vec<Frac> = row.iter().map(Frac::neg).collect();
        system.add_row(&row, &b[index], Some(index))?;
    }
    system.nonzero()
}

fn pole_factors(
    a: &[Vec<Frac>],
    b: &[Frac],
) -> Checked<Vec<QPoly>> {
    let mut common = vec![Q::one()];
    for entry in a.iter().flatten().chain(b) {
        check_fraction(entry)?;
        common = include_denominator(&common, &entry.den)?;
    }
    Ok(univariate::factor_checked(&common)
        .ok_or(RdeError::Arithmetic)?
        .1
        .into_iter()
        .map(|(p, _)| poly::monic(&p.into_iter().map(Q::from_integer).collect::<QPoly>()))
        .collect())
}

fn system_bounds(
    a: &[Vec<Frac>],
    b: &[Frac],
    factors: &[QPoly],
) -> Checked<Vec<Bound>> {
    let dimension = b.len();
    let mut system = a
        .iter()
        .zip(b)
        .map(|(row, rhs)| {
            let mut augmented = row.clone();
            augmented.push(rhs.clone());
            augmented
        })
        .collect::<Vec<_>>();
    system.push(vec![Frac::zero(); dimension + 1]);
    (0..dimension)
        .map(|index| {
            let operator = annihilator(&system, index)?;
            coordinate_bound(&operator, factors)
        })
        .collect::<Checked<Vec<_>>>()
}

fn verify_solution(
    a: &[Vec<Frac>],
    b: &[Frac],
    constraints: &[Constraint],
    solution: &[Frac],
) -> Checked<()> {
    for ((value, rhs), row) in solution.iter().zip(b).zip(a) {
        let expected = row
            .iter()
            .zip(solution)
            .try_fold(rhs.clone(), |sum, (coefficient, value)| {
                check(sum.add(&check(coefficient.mul(value))?))
            })?;
        if check(value.derivative())? != expected {
            return Err(RdeError::Arithmetic);
        }
    }
    for constraint in constraints {
        let evaluated = constraint
            .coefficients
            .iter()
            .zip(solution)
            .try_fold(Frac::zero(), |sum, (coefficient, value)| {
                check(sum.add(&check(coefficient.mul(value))?))
            })?;
        if evaluated != constraint.value {
            return Err(RdeError::Arithmetic);
        }
    }
    Ok(())
}

/// Incremental row reduction over Q(x), with a companion row recording
/// the exact combination of earlier derivatives. No cyclic coordinate
/// assumption is needed.
fn annihilator(
    system: &[Vec<Frac>],
    coordinate: usize,
) -> Checked<Vec<Frac>> {
    struct Row {
        pivot: usize,
        entries: Vec<Frac>,
        combination: Vec<Frac>,
    }
    let n = system.len();
    let mut derivative = vec![Frac::zero(); n];
    derivative[coordinate] = Frac::constant(Q::one());
    let mut basis: Vec<Row> = Vec::with_capacity(n);
    for order in 0..=n {
        checkpoint()?;
        let mut entries = derivative.clone();
        let mut combination = vec![Frac::zero(); order + 1];
        combination[order] = Frac::constant(Q::one());
        for row in &basis {
            let multiplier = entries[row.pivot].clone();
            if multiplier.is_zero() {
                continue;
            }
            for (entry, other) in entries.iter_mut().zip(&row.entries) {
                *entry = check(entry.sub(&check(multiplier.mul(other))?))?;
                check_fraction(entry)?;
            }
            for (entry, other) in combination.iter_mut().zip(&row.combination) {
                *entry = check(entry.sub(&check(multiplier.mul(other))?))?;
                check_fraction(entry)?;
            }
        }
        let Some(pivot) = entries.iter().position(|entry| !entry.is_zero()) else {
            return Ok(combination);
        };
        let inverse = check(Frac::constant(Q::one()).div(&entries[pivot]))?;
        for entry in entries.iter_mut().chain(&mut combination) {
            *entry = check(entry.mul(&inverse))?;
            check_fraction(entry)?;
        }
        basis.push(Row {
            pivot,
            entries,
            combination,
        });
        let mut next = derivative
            .iter()
            .map(|entry| check(entry.derivative()))
            .collect::<Checked<Vec<_>>>()?;
        for (entry, row) in derivative
            .iter()
            .zip(system)
            .filter(|(entry, _)| !entry.is_zero())
        {
            for (destination, coefficient) in next.iter_mut().zip(row) {
                *destination = check(destination.add(&check(entry.mul(coefficient))?))?;
                check_fraction(destination)?;
            }
        }
        derivative = next;
    }
    Err(RdeError::Arithmetic)
}

struct Bound {
    denominator: QPoly,
    numerator_degree: usize,
}

fn coordinate_bound(
    operator: &[Frac],
    factors: &[QPoly],
) -> Checked<Bound> {
    let mut denominator = vec![Q::one()];
    for p in factors {
        checkpoint()?;
        let polynomial = finite_indicial(operator, p)?;
        let order = largest_positive_root(&polynomial)?;
        if order == 0 {
            continue;
        }
        if p.len()
            .saturating_sub(1)
            .saturating_mul(order)
            .saturating_add(denominator.len().saturating_sub(1))
            > MAX_DEGREE
        {
            return Err(RdeError::Budget);
        }
        denominator = x::mul(
            &denominator,
            &x::pow(p, u32::try_from(order).map_err(|_| RdeError::Budget)?),
        );
    }
    let infinity = largest_positive_root(&infinity_indicial(operator)?)?;
    let numerator_degree = denominator.len().saturating_sub(1).saturating_add(infinity);
    if numerator_degree > MAX_DEGREE {
        return Err(RdeError::Budget);
    }
    Ok(Bound {
        denominator,
        numerator_degree,
    })
}

/// At a finite place p, the coefficient of the highest pole in D^k y
/// is `(-p')^k * m(m+1)...(m+k-1)` times the leading coefficient of y.
/// The order m must be a root of the common polynomial over Q of the
/// residue-field coordinates of this indicial relation.
fn finite_indicial(
    operator: &[Frac],
    p: &[Q],
) -> Checked<QPoly> {
    let mut initial = Vec::new();
    for (k, coefficient) in operator.iter().enumerate().filter(|(_, c)| !c.is_zero()) {
        let (num_order, numerator) = split_off(&coefficient.num, p)?;
        let (den_order, denominator) = split_off(&coefficient.den, p)?;
        initial.push((num_order - den_order - k as i64, k, numerator, denominator));
    }
    let minimum = initial
        .iter()
        .map(|(valuation, _, _, _)| *valuation)
        .min()
        .ok_or(RdeError::Arithmetic)?;
    let derivative = x::neg(&x::derivative(p));
    let mut residue_rows = vec![Vec::new(); p.len().saturating_sub(1)];
    for (_, order, numerator, denominator) in
        initial.into_iter().filter(|(v, _, _, _)| *v == minimum)
    {
        let inverse = check(x::inverse_mod(&denominator, p))?;
        let coefficient = x::mul(
            &x::mul(&numerator, &inverse),
            &x::pow(&derivative, order as u32),
        );
        let coefficient = check(x::rem(&coefficient, p))?;
        let rising = factorial_polynomial(order, true);
        for (row, c) in residue_rows.iter_mut().zip(coefficient) {
            *row = x::add(row, &x::scale(&rising, &c));
        }
    }
    let common = residue_rows.iter().fold(Vec::new(), |a, b| x::gcd(&a, b));
    if common.is_empty() {
        return Err(RdeError::Arithmetic);
    }
    Ok(common)
}

fn infinity_indicial(operator: &[Frac]) -> Checked<QPoly> {
    let degree = |k: usize, value: &Frac| {
        rational_rde::degree_at_infinity(value).map(|degree| degree - k as i64)
    };
    let maximum = operator
        .iter()
        .enumerate()
        .filter_map(|(k, value)| degree(k, value))
        .max()
        .ok_or(RdeError::Arithmetic)?;
    let mut polynomial = Vec::new();
    for (order, coefficient) in operator
        .iter()
        .enumerate()
        .filter(|(k, value)| degree(*k, value) == Some(maximum))
    {
        let leading = check(coefficient.num.last())? / check(coefficient.den.last())?;
        polynomial = x::add(
            &polynomial,
            &x::scale(&factorial_polynomial(order, false), &leading),
        );
    }
    if polynomial.is_empty() {
        return Err(RdeError::Arithmetic);
    }
    Ok(polynomial)
}

fn factorial_polynomial(
    order: usize,
    rising: bool,
) -> QPoly {
    (0..order).fold(vec![Q::one()], |p, j| {
        let constant = Q::from_integer(j.into());
        let constant = if rising {
            constant
        } else {
            -constant
        };
        x::mul(&p, &[constant, Q::one()])
    })
}

fn largest_positive_root(polynomial: &[Q]) -> Checked<usize> {
    let mut largest = 0;
    for value in univariate::rational_roots_checked(polynomial).ok_or(RdeError::Arithmetic)? {
        if value.is_integer() && value.is_positive() {
            largest = largest.max(value.to_integer().to_usize().ok_or(RdeError::Budget)?);
        }
    }
    Ok(largest)
}

fn split_off(
    polynomial: &[Q],
    p: &[Q],
) -> Checked<(i64, QPoly)> {
    if polynomial.is_empty() || p.len() < 2 {
        return Err(RdeError::Arithmetic);
    }
    let mut unit = polynomial.to_vec();
    let mut order = 0i64;
    while let Some(quotient) = x::div_exact(&unit, p) {
        unit = quotient;
        order += 1;
    }
    Ok((order, unit))
}

/// Solves after substituting one bounded polynomial numerator per
/// coordinate. The denominators of each equation are cleared separately.
fn solve_bounded(
    a: &[Vec<Frac>],
    b: &[Frac],
    constraints: &[Constraint],
    bounds: &[Bound],
) -> Checked<Option<Vec<Frac>>> {
    bounded_system(a, b, constraints, bounds)?.solve()
}

fn bounded_system<'a>(
    a: &[Vec<Frac>],
    b: &[Frac],
    constraints: &[Constraint],
    bounds: &'a [Bound],
) -> Checked<BoundedSystem<'a>> {
    let mut system = BoundedSystem::new(bounds)?;
    for (index, (coefficients, value)) in a.iter().zip(b).enumerate() {
        let weights = coefficients.iter().map(Frac::neg).collect::<Vec<_>>();
        system.add_row(&weights, value, Some(index))?;
    }
    for row in constraints {
        system.add_row(&row.coefficients, &row.value, None)?;
    }
    Ok(system)
}

struct BoundedSystem<'a> {
    bounds: &'a [Bound],
    starts: Vec<usize>,
    columns: usize,
    matrix: Vec<Vec<Q>>,
    rhs: Vec<Q>,
}

impl<'a> BoundedSystem<'a> {
    fn new(bounds: &'a [Bound]) -> Checked<Self> {
        let mut starts = Vec::with_capacity(bounds.len() + 1);
        starts.push(0usize);
        for bound in bounds {
            let start = check(starts.last().copied())?;
            starts.push(
                start
                    .checked_add(bound.numerator_degree + 1)
                    .ok_or(RdeError::Budget)?,
            );
        }
        Ok(Self {
            columns: check(starts.last().copied())?,
            bounds,
            starts,
            matrix: Vec::new(),
            rhs: Vec::new(),
        })
    }

    fn add_row(
        &mut self,
        coefficients: &[Frac],
        value: &Frac,
        differentiated: Option<usize>,
    ) -> Checked<()> {
        checkpoint()?;
        let mut weights = coefficients
            .iter()
            .zip(self.bounds)
            .map(|(coefficient, bound)| {
                check(coefficient.div(&Frac::polynomial(&bound.denominator)))
            })
            .collect::<Checked<Vec<_>>>()?;
        let mut derivative = Frac::zero();
        if let Some(index) = differentiated {
            let q = &self.bounds[index].denominator;
            derivative = check(Frac::new(&[Q::one()], q))?;
            let log_derivative = check(Frac::new(&x::derivative(q), q))?;
            weights[index] = check(weights[index].sub(&check(log_derivative.mul(&derivative))?))?;
        }
        let mut common = include_denominator(&derivative.den, &value.den)?;
        for coefficient in &weights {
            common = include_denominator(&common, &coefficient.den)?;
        }
        let clear = |coefficient: &Frac| {
            Ok(x::mul(
                &coefficient.num,
                &check(x::div_exact(&common, &coefficient.den))?,
            ))
        };
        let derivative = clear(&derivative)?;
        let weights = weights.iter().map(clear).collect::<Checked<Vec<_>>>()?;
        let value = clear(value)?;
        let derivative_rows = differentiated.map_or(0, |index| {
            derivative
                .len()
                .saturating_add(self.bounds[index].numerator_degree.saturating_sub(1))
        });
        let rows = weights
            .iter()
            .zip(self.bounds)
            .map(|(p, bound)| p.len().saturating_add(bound.numerator_degree))
            .max()
            .unwrap_or(0)
            .max(value.len())
            .max(derivative_rows);
        if rows
            .saturating_add(self.matrix.len())
            .saturating_mul(self.columns)
            > MAX_CELLS
        {
            return Err(RdeError::Budget);
        }
        let mut block = vec![vec![Q::zero(); self.columns]; rows];
        for (index, weight) in weights.iter().enumerate() {
            for power in 0..=self.bounds[index].numerator_degree {
                let column = self.starts[index] + power;
                for (shift, coefficient) in weight.iter().enumerate() {
                    block[power + shift][column] += coefficient;
                }
                if differentiated == Some(index) && power > 0 {
                    let weight = Q::from_integer(power.into());
                    for (shift, coefficient) in derivative.iter().enumerate() {
                        block[power - 1 + shift][column] += &weight * coefficient;
                    }
                }
            }
        }
        self.matrix.extend(block);
        self.rhs.extend(value);
        self.rhs.resize(self.matrix.len(), Q::zero());
        Ok(())
    }

    fn solve(self) -> Checked<Option<Vec<Frac>>> {
        let solution = modular_linear::solve_rational_system(&self.matrix, &self.rhs, self.columns);
        self.render(solution)
    }

    fn contradiction(&self) -> Checked<Option<Vec<Q>>> {
        checkpoint()?;
        let rows = self.rhs.len();
        if self.rhs.iter().all(num_traits::Zero::is_zero) {
            return Ok(None);
        }
        let mut transpose = vec![vec![Q::zero(); rows]; self.columns + 1];
        for (i, row) in self.matrix.iter().enumerate() {
            for (j, value) in row.iter().enumerate() {
                transpose[j][i] = value.clone();
            }
            transpose[self.columns][i] = self.rhs[i].clone();
        }
        let mut rhs = vec![Q::zero(); self.columns + 1];
        rhs[self.columns] = Q::one();
        let solution = modular_linear::solve_rational_system(&transpose, &rhs, rows);
        if let Some(functional) = &solution
            && !self.check_functional(functional)?
        {
            return Err(RdeError::Arithmetic);
        }
        Ok(solution)
    }

    fn check_functional(
        &self,
        functional: &[Q],
    ) -> Checked<bool> {
        checkpoint()?;
        if functional.len() != self.rhs.len() {
            return Ok(false);
        }
        let mut lhs = vec![Q::zero(); self.columns];
        let mut rhs = Q::zero();
        for ((weight, row), value) in functional.iter().zip(&self.matrix).zip(&self.rhs) {
            if num_traits::Zero::is_zero(weight) {
                continue;
            }
            rhs += weight * value;
            for (sum, entry) in lhs.iter_mut().zip(row) {
                *sum += weight * entry;
            }
        }
        Ok(rhs == Q::one() && lhs.iter().all(num_traits::Zero::is_zero))
    }

    fn nonzero(self) -> Checked<Option<Vec<Frac>>> {
        let solution = check(modular_linear::null_vector_rational(
            &self.matrix,
            self.columns,
        ))?;
        self.render(solution)
    }

    fn render(
        self,
        solution: Option<Vec<Q>>,
    ) -> Checked<Option<Vec<Frac>>> {
        checkpoint()?;
        solution
            .map(|solution| {
                self.bounds
                    .iter()
                    .zip(self.starts.windows(2))
                    .map(|(bound, interval)| {
                        check(Frac::new(
                            poly::trim_ref(&solution[interval[0]..interval[1]]),
                            &bound.denominator,
                        ))
                    })
                    .collect::<Checked<Vec<_>>>()
            })
            .transpose()
    }
}

fn include_denominator(
    a: &[Q],
    b: &[Q],
) -> Checked<QPoly> {
    let common = rational_rde::lcm(a, b)?;
    if common.len().saturating_sub(1) > MAX_DEGREE {
        return Err(RdeError::Budget);
    }
    Ok(common)
}

fn check_fraction(value: &Frac) -> Checked<()> {
    if value.num.len().max(value.den.len()).saturating_sub(1) > MAX_DEGREE {
        Err(RdeError::Budget)
    } else {
        Ok(())
    }
}

fn check<T>(value: Option<T>) -> Checked<T> {
    value.ok_or(RdeError::Arithmetic)
}

fn checkpoint() -> Checked<()> {
    crate::cancellation::checkpoint().map_err(|_| RdeError::Budget)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(values: &[i32]) -> QPoly {
        values
            .iter()
            .map(|&value| Q::from_integer(value.into()))
            .collect()
    }

    #[test]
    fn uncoupled_bounds_retain_algebraic_finite_poles_and_growth() {
        let p = q(&[1, 0, 1]);
        let v = Frac::new(&q(&[1]), &x::pow(&p, 2)).unwrap();
        let w = Frac::new(&q(&[0, 0, 0, 1]), &p).unwrap();
        let a = vec![
            vec![
                v.derivative().unwrap().div(&v).unwrap(),
                Frac::constant(Q::one()),
            ],
            vec![
                Frac::constant(Q::one()),
                w.derivative().unwrap().div(&w).unwrap(),
            ],
        ];
        let b = vec![w.neg(), v.neg()];
        let initial_system = vec![
            vec![a[0][0].clone(), a[0][1].clone(), b[0].clone()],
            vec![a[1][0].clone(), a[1][1].clone(), b[1].clone()],
            vec![Frac::zero(); 3],
        ];
        let first = coordinate_bound(
            &annihilator(&initial_system, 0).unwrap(),
            &[p.clone(), q(&[0, 1])],
        )
        .unwrap();
        let second =
            coordinate_bound(&annihilator(&initial_system, 1).unwrap(), &[p, q(&[0, 1])]).unwrap();
        assert!(x::div_exact(&first.denominator, &v.den).is_some());
        assert!(x::div_exact(&second.denominator, &w.den).is_some());
        assert!(second.numerator_degree >= second.denominator.len());
        assert!(solve(&a, &b).unwrap().is_some());
    }

    #[test]
    fn incompatibility_and_budget_limits_remain_distinct() {
        let a = vec![
            vec![Frac::zero(), Frac::constant(Q::one())],
            vec![Frac::zero(); 2],
        ];
        let b = vec![Frac::new(&q(&[1]), &q(&[0, 1])).unwrap(), Frac::zero()];
        assert!(solve(&a, &b).unwrap().is_none());
        let size = MAX_DIMENSION + 1;
        let a = vec![vec![Frac::zero(); size]; size];
        let b = vec![Frac::constant(Q::one()); size];
        assert!(matches!(solve(&a, &b), Err(RdeError::Budget)));
    }
}
