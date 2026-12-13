//! Elementary integration in independent towers of rational primitives and
//! exponentials of rational functions. Every layer is certified before a
//! failure of Hermite/Liouville reduction can be used as an obstruction.
//!
//! Rational primitive rates are proper with squarefree denominator. Their
//! independence as rational functions is also independence modulo rational
//! derivatives. A rational primitive in earlier layers with derivative in
//! C(x) is a C-linear combination of their generators plus a rational
//! function, by normal pole reduction and comparison of polynomial degrees.
//! The trace condition therefore ensures each new primitive is transcendental.
//!
//! An element with logarithmic derivative in C(x) has no normal poles or
//! zeros. In primitive layers it lies in the lower field. In earlier
//! exponential layers it is a rational function times an integer monomial.
//! Every new exponential rate is an exact rational differential and the
//! rates are independent. The norm condition would yield a nonzero exact
//! rational differential which is a rational logarithmic derivative, which
//! is impossible. These rank checks remain valid after base change to C.
//!
//! We use the normal reduction, residue test and separation of exponential
//! modes in [Bronstein, §§3.2–3.6][bronstein]. The polynomial part for a block
//! of primitives is solved simultaneously; this preserves every constant
//! of the coupled recurrences.
//!
//! [bronstein]: https://www-sop.inria.fr/cafe/Manuel.Bronstein/publications/issac98.pdf

mod nested_exponential;
mod nested_primitive;

mod system;

use std::collections::BTreeMap;
use std::collections::HashMap;

use super::Generator;
use super::MAX_LEVELS;
use super::Q;
use super::alg::Integral;
use super::alg::LogTerm;
use super::alg::NormalResidues;
use super::alg::{
    self,
};
use super::elem::Coeff;
use super::elem::Elem;
use super::poly;
use super::rational_rde;
use super::tower::Kind;
use super::tower::Tower;
use super::tower_rde;
use crate::graph::Cx;
use crate::graph::NodeId;
use crate::rules::calculus::algebraic_field as x;
use crate::rules::calculus::algebraic_field::Frac;
use crate::rules::calculus::integrate::Functions;

const MAX_WORK: usize = 2048;
const MAX_DEGREE: usize = 192;

type Coefficients = BTreeMap<Vec<usize>, Elem>;
type Modes = BTreeMap<i64, Elem>;
type Checked<T> = Option<Result<T, Obstruction>>;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(in crate::rules::calculus) enum Obstruction {
    NonconstantResidue,
    RischEquation,
    PrimitivePolynomial,
}

/// Renders only after exact replay of all rational and logarithmic terms.
pub(super) fn analyze(
    cx: &mut Cx<'_>,
    functions: Functions,
    input: NodeId,
    variable: NodeId,
    mut generators: Vec<Generator>,
    lowered: Option<(&Tower, &Elem)>,
) -> Checked<NodeId> {
    if generators.is_empty() || generators.len() >= MAX_LEVELS {
        return None;
    }
    let symbol = cx.graph.symbol_of(variable)?;
    let lower = |cx: &mut Cx<'_>, generators: &[Generator]| {
        let (tower, index) = super::build_tower(cx, functions, generators, variable, symbol)?;
        let element = super::elem_of(
            cx.graph,
            input,
            tower.depth(),
            variable,
            &index,
            &mut HashMap::new(),
        )?;
        analyze_lowered(cx, functions, variable, generators, &tower, &element)
    };
    let answer = match lowered {
        | Some((tower, element)) => {
            analyze_lowered(cx, functions, variable, &generators, tower, element)
        },
        | None => lower(cx, &generators),
    };
    if answer.is_some() || generators.is_sorted_by_key(|generator| generator.kind == Kind::Exp) {
        return answer;
    }
    // A block of independent primitives can commute past exponentials
    // whose rates do not use them. Native order is tried first because
    // an actual dependency cannot be rearranged.
    generators.sort_by_key(|generator| generator.kind == Kind::Exp);
    lower(cx, &generators)
}

/// Reuse the fraction already built by the ordinary tower solver when its
/// dependency order also groups the primitives before the exponentials.
pub(super) fn analyze_lowered(
    cx: &mut Cx<'_>,
    functions: Functions,
    variable: NodeId,
    generators: &[Generator],
    tower: &Tower,
    element: &Elem,
) -> Checked<NodeId> {
    if generators.is_empty() {
        return None;
    }
    if let Some((levels, projected, value)) = tower.without_unused(element) {
        let retained = levels
            .into_iter()
            .map(|level| generators.get(level.checked_sub(2)?).copied())
            .collect::<Option<Vec<_>>>()?;
        return analyze_lowered(cx, functions, variable, &retained, &projected, &value);
    }
    let result = Scheme::new(tower, tower.depth())
        .and_then(|scheme| {
            let mut fuel = MAX_WORK;
            scheme.integrate(element, tower.depth(), &mut fuel)
        })
        .or_else(|| {
            let mut fuel = MAX_WORK;
            nested_exponential::integrate(element, tower, &mut fuel)
        })
        .or_else(|| {
            let mut fuel = MAX_WORK;
            nested_primitive::integrate(element, tower, &mut fuel)
        })
        .or_else(|| super::tangent::analyze(element, tower.depth(), tower))?;
    match result {
        | Ok(integral) => {
            if !alg::verifies(element, &integral, tower) {
                return None;
            }
            Some(Ok(super::render_integral(
                cx, functions, variable, generators, &integral,
            )?))
        },
        | Err(reason) => Some(Err(reason)),
    }
}

/// Feeds the same certified rational-slope solver to in-field equations,
/// including the coordinate connections of Kummer extensions.
pub(super) fn solve_rational_slope(
    a: &Elem,
    b: &Elem,
    level: usize,
    tower: &Tower,
) -> Checked<Elem> {
    if level <= 1 {
        return None;
    }
    let slope = tower_rde::as_fraction(a)?;
    let scheme = Scheme::new(tower, level)?;
    let mut fuel = MAX_WORK;
    scheme.solve(&slope, b, level, &mut fuel)
}

/// Given a geometrically irreducible Kummer layer over C(x), each
/// coefficient of a nonzero exponential mode must possess an in-field
/// primitive. Its Kummer coordinates solve separate scalar Risch
/// equations, since the connection acts diagonally on powers of the root.
pub(super) fn obstructs_kummer_modes(
    connection: &Frac,
    coordinates: &[Elem],
    tower: &Tower,
) -> Option<bool> {
    let level = tower.depth();
    if tower.kind(level) != Kind::Exp {
        return None;
    }
    let scheme = Scheme::new(tower, level)?;
    let rate = scheme.exponential_rates.last()?;
    let mut decomposed = Vec::new();
    let mut fuel = MAX_WORK;
    for value in coordinates {
        let (normal, principal) = split_exponential(&value.embed(level), level)?;
        decomposed.push(modes(principal, &normal)?);
    }
    for (index, coordinate) in decomposed.into_iter().enumerate() {
        let connection = connection.scale_poly(&[Q::from_integer(index.into())])?;
        for (power, coefficient) in coordinate {
            if power == 0 {
                continue;
            }
            spend(&mut fuel)?;
            let slope = connection.add(&rate.scale_poly(&[Q::from_integer(power.into())])?)?;
            if matches!(
                scheme.solve(&slope, &coefficient, level - 1, &mut fuel),
                Some(Err(_))
            ) {
                return Some(true);
            }
        }
    }
    Some(false)
}

struct Scheme<'a> {
    tower: &'a Tower,
    primitive_depth: usize,
    /// Primitive rates in decreasing tower level (matching exponent keys).
    primitive_rates: Vec<Frac>,
    /// Exponential rates in increasing tower level.
    exponential_rates: Vec<Frac>,
}

impl<'a> Scheme<'a> {
    fn new(
        tower: &'a Tower,
        depth: usize,
    ) -> Option<Self> {
        let mut primitive_rates = Vec::new();
        let mut exponential_rates = Vec::new();
        for level in 2..=depth {
            let (linear, constant) = tower.monomial(level);
            let kind = tower.kind(level);
            let rate = match kind {
                | Kind::Exp if constant.is_zero() => tower_rde::as_fraction(&linear)?,
                | Kind::Log | Kind::Primitive if linear.is_zero() && exponential_rates.is_empty() => {
                    tower_rde::as_fraction(&constant)?
                },
                | _ => return None,
            };
            if rate.is_zero() || rate.num.len().max(rate.den.len()).saturating_sub(1) > MAX_DEGREE {
                return None;
            }
            if kind == Kind::Exp {
                if !is_rational_derivative(&rate)? {
                    return None;
                }
                exponential_rates.push(rate);
            } else {
                if rate.num.len() >= rate.den.len()
                    || poly::degree(&x::gcd(&rate.den, &x::derivative(&rate.den)))? > 0
                {
                    return None;
                }
                primitive_rates.push(rate);
            }
        }
        if !independent(&primitive_rates)? || !independent(&exponential_rates)? {
            return None;
        }
        let primitive_depth = primitive_rates.len() + 1;
        primitive_rates.reverse();
        Some(Self {
            tower,
            primitive_depth,
            primitive_rates,
            exponential_rates,
        })
    }

    fn integrate(
        &self,
        input: &Elem,
        level: usize,
        fuel: &mut usize,
    ) -> Checked<Integral> {
        if level <= self.primitive_depth {
            return self.integrate_primitives(input, level, fuel);
        }
        let input = input.embed(level);
        let (normal, principal) = split_exponential(&input, level)?;
        let (mut rational, remaining) =
            tower_rde::normal_reduce(&Elem::zero(), normal, level, self.tower, fuel)?;
        let (mut logs, remaining) = match normal_logarithms(remaining, level, self.tower)? {
            | Ok(reduced) => reduced,
            | Err(reject) => return Some(Err(reject)),
        };
        let rate = self
            .exponential_rates
            .get(level.checked_sub(self.primitive_depth + 1)?)?;
        let theta = Elem::gen_at(level);
        for (power, coefficient) in modes(principal, &remaining)? {
            spend(fuel)?;
            if power == 0 {
                match self.integrate(&coefficient, level - 1, fuel)? {
                    | Ok(result) => {
                        rational = rational.add(&result.rational);
                        logs.extend(result.logs);
                    },
                    | Err(reject) => return Some(Err(reject)),
                }
            } else {
                let a = rate.scale_poly(&[Q::from_integer(power.into())])?;
                match self.solve(&a, &coefficient, level - 1, fuel)? {
                    | Ok(solution) => rational = rational.add(&solution.mul(&theta.pow_i(power)?)),
                    | Err(reject) => return Some(Err(reject)),
                }
            }
        }
        Some(Ok(Integral { rational, logs }))
    }

    fn solve(
        &self,
        a: &Frac,
        b: &Elem,
        level: usize,
        fuel: &mut usize,
    ) -> Checked<Elem> {
        spend(fuel)?;
        if b.is_zero() {
            return Some(Ok(Elem::zero_at(level)));
        }
        if level == 1 {
            let result = rational_rde::solve(a, &tower_rde::as_fraction(b)?, MAX_DEGREE).ok()?;
            return Some(match result {
                | Some(solution) => Ok(tower_rde::from_fraction(solution)?),
                | None => Err(Obstruction::RischEquation),
            });
        }
        if level <= self.primitive_depth {
            let (exact, rhs, _) = match self.reduce_primitives(a, b, level, false, fuel)? {
                | Ok(reduced) => reduced,
                | Err(reject) => return Some(Err(reject)),
            };
            let rates = self.rates(level)?;
            let Some(answer) = system::solve(a, rates, &rhs, false)? else {
                return Some(Err(Obstruction::RischEquation));
            };
            let answer = exact.add(&element_of(answer.polynomial, level)?);
            let identity = answer
                .deriv(self.tower)
                .add(&tower_rde::from_fraction(a.clone())?.mul(&answer));
            return identity.sub(b).is_zero().then_some(Ok(answer));
        }
        let b = b.embed(level);
        let (normal, principal) = split_exponential(&b, level)?;
        let (mut rational, remaining) = tower_rde::normal_reduce(
            &tower_rde::from_fraction(a.clone())?,
            normal,
            level,
            self.tower,
            fuel,
        )?;
        if !remaining.is_polynomial() {
            return Some(Err(Obstruction::RischEquation));
        }
        let rate = self
            .exponential_rates
            .get(level.checked_sub(self.primitive_depth + 1)?)?;
        let theta = Elem::gen_at(level);
        for (power, coefficient) in modes(principal, &remaining)? {
            let slope = a.add(&rate.scale_poly(&[Q::from_integer(power.into())])?)?;
            match self.solve(&slope, &coefficient, level - 1, fuel)? {
                | Ok(solution) => rational = rational.add(&solution.mul(&theta.pow_i(power)?)),
                | Err(reject) => return Some(Err(reject)),
            }
        }
        Some(Ok(rational))
    }

    fn integrate_primitives(
        &self,
        input: &Elem,
        level: usize,
        fuel: &mut usize,
    ) -> Checked<Integral> {
        if level == 1 {
            return Some(Ok(alg::integrate_level(&input.embed(1), 1, self.tower)?));
        }
        let (exact, rhs, mut logs) =
            match self.reduce_primitives(&Frac::zero(), input, level, true, fuel)? {
                | Ok(reduced) => reduced,
                | Err(reject) => return Some(Err(reject)),
            };
        let Some(answer) = system::solve(&Frac::zero(), self.rates(level)?, &rhs, true)? else {
            return Some(Err(Obstruction::PrimitivePolynomial));
        };
        let base = tower_rde::from_fraction(answer.base_log_derivative)?;
        let base_primitive = alg::integrate_level(&base, 1, self.tower)?;
        logs.extend(base_primitive.logs);
        let rational = exact
            .add(&element_of(answer.polynomial, level)?)
            .add(&base_primitive.rational);
        Some(Ok(Integral { rational, logs }))
    }

    /// Reduce one primitive place at a time in decreasing monomial order
    /// of the already processed variables. Differentiating a higher
    /// monomial feeds only lower monomials, and each higher-variable rate
    /// is regular at the current place. Thus ordinary repeated-pole
    /// congruences determine the principal parts without coupled solves.
    fn reduce_primitives(
        &self,
        a: &Frac,
        input: &Elem,
        depth: usize,
        allow_logs: bool,
        fuel: &mut usize,
    ) -> Checked<(Elem, system::Polynomial, Vec<LogTerm>)> {
        let rate = self.rates(depth)?;
        let slope = tower_rde::from_fraction(a.clone())?;
        let mut terms = Coefficients::from([(Vec::new(), input.clone())]);
        let mut exact = Elem::zero_at(depth);
        let mut logs = Vec::new();
        for level in (2..=depth).rev() {
            let mut next = Coefficients::new();
            while let Some((powers, coefficient)) = terms.pop_last() {
                spend(fuel)?;
                let (principal, mut polynomial) = tower_rde::normal_reduce(
                    &slope,
                    coefficient.embed(level),
                    level,
                    self.tower,
                    fuel,
                )?;
                if !principal.is_zero() {
                    exact = exact.add(&times_monomial(principal.clone(), &powers, depth)?);
                    for (variable, &power) in powers.iter().enumerate() {
                        if power > 0 {
                            let mut lower = powers.clone();
                            lower[variable] -= 1;
                            let derivative = tower_rde::from_fraction(rate[variable].clone())?
                                .mul(&Elem::from_q(&Q::from_integer(power.into())));
                            add_coefficient(&mut terms, lower, principal.mul(&derivative).neg());
                        }
                    }
                }
                if !polynomial.is_polynomial() {
                    if !allow_logs || powers.iter().any(|&power| power > 0) {
                        return Some(Err(Obstruction::RischEquation));
                    }
                    match normal_logarithms(polynomial, level, self.tower)? {
                        | Ok((found, rest)) => {
                            logs.extend(found);
                            polynomial = rest;
                        },
                        | Err(reject) => return Some(Err(reject)),
                    }
                }
                for (power, coefficient) in polynomial.polynomial_parts()?.iter().enumerate() {
                    if !coefficient.is_zero() {
                        let mut key = powers.clone();
                        key.push(power);
                        next.insert(key, coefficient.clone());
                    }
                }
            }
            terms = next;
        }
        let mut rhs = system::Polynomial::new();
        for (powers, value) in terms {
            let value = tower_rde::as_fraction(&value)?;
            if !value.is_zero() {
                rhs.insert(powers, value);
            }
        }
        Some(Ok((exact, rhs, logs)))
    }

    fn rates(
        &self,
        depth: usize,
    ) -> Option<&[Frac]> {
        self.primitive_rates
            .get(self.primitive_depth.checked_sub(depth)?..)
    }
}

pub(super) fn normal_logarithms(
    input: Elem,
    level: usize,
    tower: &Tower,
) -> Checked<(Vec<LogTerm>, Elem)> {
    if input.is_polynomial() {
        return Some(Ok((Vec::new(), input)));
    }
    let residues = NormalResidues::new(&input, level, tower)?;
    if residues.has_nonconstant(tower) {
        return Some(Err(Obstruction::NonconstantResidue));
    }
    let (logs, remainder) = residues.log_part(&input, level, tower)?;
    // Constant residues may be representable only in a constant field
    // whose embeddings cannot yet be rendered. That is an unknown, not
    // a differential obstruction.
    remainder.is_polynomial().then_some(Ok((logs, remainder)))
}

fn split_exponential(
    input: &Elem,
    level: usize,
) -> Option<(Elem, Modes)> {
    match alg::split_principal(input, level)? {
        | Some((principal, normal)) => Some((normal, principal.into_iter().collect())),
        | None => Some((input.clone(), Modes::new())),
    }
}

fn modes(
    mut principal: Modes,
    polynomial: &Elem,
) -> Option<Modes> {
    for (power, coefficient) in polynomial.polynomial_parts()?.iter().enumerate() {
        if !coefficient.is_zero() {
            principal.insert(i64::try_from(power).ok()?, coefficient.clone());
        }
    }
    Some(principal)
}

fn times_monomial(
    mut value: Elem,
    powers: &[usize],
    depth: usize,
) -> Option<Elem> {
    for (index, &power) in powers.iter().enumerate() {
        if power > 0 {
            let power = i64::try_from(power).ok()?;
            value = value.mul(&Elem::gen_at(depth.checked_sub(index)?).pow_i(power)?);
        }
    }
    Some(value)
}

fn element_of(
    polynomial: system::Polynomial,
    depth: usize,
) -> Option<Elem> {
    polynomial
        .into_iter()
        .try_fold(Elem::zero_at(depth), |sum, (powers, coefficient)| {
            let term = times_monomial(tower_rde::from_fraction(coefficient)?, &powers, depth)?;
            Some(sum.add(&term))
        })
}

fn add_coefficient(
    terms: &mut Coefficients,
    powers: Vec<usize>,
    value: Elem,
) {
    let value = match terms.remove(&powers) {
        | Some(old) => old.add(&value),
        | None => value,
    };
    if !value.is_zero() {
        terms.insert(powers, value);
    }
}

fn spend(fuel: &mut usize) -> Option<()> {
    *fuel = fuel.checked_sub(1)?;
    if (*fuel).is_multiple_of(16) {
        crate::cancellation::checkpoint().ok()?;
    }
    Some(())
}

fn is_rational_derivative(rate: &Frac) -> Option<bool> {
    if rate.den.len() == 1 {
        return Some(true);
    }
    let input = tower_rde::from_fraction(rate.clone())?;
    let mut fuel = MAX_WORK;
    let (_, reduced) =
        tower_rde::normal_reduce(&Elem::zero(), input, 1, &Tower::with_variable(), &mut fuel)?;
    Some(reduced.is_polynomial())
}

fn independent(rates: &[Frac]) -> Option<bool> {
    let rows = rates
        .iter()
        .cloned()
        .map(|rate| vec![rate])
        .collect::<Vec<_>>();
    rational_rde::independent_rational_vectors(&rows, MAX_DEGREE)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture() -> Tower {
        let mut tower = Tower::with_variable();
        let x = Elem::gen_at(1);
        tower.push(Kind::Log, Elem::zero(), x.inv().unwrap());
        tower.push(Kind::Log, Elem::zero(), x.add(&Elem::one()).inv().unwrap());
        tower.push(Kind::Exp, Elem::one_at(1), Elem::zero());
        tower.push(Kind::Exp, x, Elem::zero());
        tower
    }

    #[test]
    fn logarithmic_domains_preserve_the_constants_of_coupled_equations() {
        let tower = fixture();
        let scheme = Scheme::new(&tower, tower.depth()).unwrap();
        let x = Elem::gen_at(1);
        let t = Elem::gen_at(2);
        let s = Elem::gen_at(3);
        let y = t.mul(&s).add(&Elem::one()).mul(&x.add(&t).inv().unwrap());
        let z = t.pow_i(2).unwrap().mul(&s.pow_i(3).unwrap());
        let v = y.add(&z);
        let mut fuel = MAX_WORK;
        let answer = scheme
            .solve(&Frac::zero(), &v.deriv(&tower), 3, &mut fuel)
            .unwrap()
            .unwrap();
        assert!(answer.deriv(&tower).sub(&v.deriv(&tower)).is_zero());

        let b = s.mul(&x.inv().unwrap());
        let mut fuel = MAX_WORK;
        assert!(matches!(
            scheme.integrate(&b, 3, &mut fuel),
            Some(Err(Obstruction::PrimitivePolynomial))
        ));
    }

    #[test]
    fn exponentials_descend_through_other_modes_and_the_primitive_system() {
        let tower = fixture();
        let scheme = Scheme::new(&tower, tower.depth()).unwrap();
        let x = Elem::gen_at(1);
        let t = Elem::gen_at(2);
        let s = Elem::gen_at(3);
        let u = Elem::gen_at(4);
        let v = Elem::gen_at(5);
        let known = t.mul(&s).mul(&u).mul(&v.inv().unwrap());
        let input = known.deriv(&tower);
        let mut fuel = MAX_WORK;
        let answer = scheme
            .integrate(&input, tower.depth(), &mut fuel)
            .unwrap()
            .unwrap();
        assert!(alg::verifies(&input, &answer, &tower));
        let bad_mode = u.mul(&t.add(&x).inv().unwrap());
        let mut fuel = MAX_WORK;
        assert!(matches!(
            scheme.integrate(&bad_mode, 4, &mut fuel),
            Some(Err(Obstruction::RischEquation))
        ));
        let bad_residue = t.add(&v).inv().unwrap();
        let mut fuel = MAX_WORK;
        assert!(matches!(
            scheme.integrate(&bad_residue, 5, &mut fuel),
            Some(Err(Obstruction::NonconstantResidue))
        ));
    }

    #[test]
    fn a_kummer_connection_uses_the_same_primitive_equations() {
        let tower = fixture();
        let x = Elem::gen_at(1);
        let primitive = Elem::gen_at(2);
        let exponential = Elem::gen_at(5);
        let connection = tower_rde::as_fraction(
            &x.add(&Elem::from_q(&Q::from_integer(2.into())))
                .mul(&Elem::from_q(&Q::from_integer(2.into())))
                .inv()
                .unwrap(),
        )
        .unwrap();
        let bad = exponential.mul(&primitive.add(&x).inv().unwrap());
        assert_eq!(
            obstructs_kummer_modes(&connection, &[Elem::zero(), bad], &tower),
            Some(true)
        );
        let candidate = exponential.mul(&primitive);
        let dobserved = candidate.deriv(&tower).add(
            &tower_rde::from_fraction(connection.clone())
                .unwrap()
                .mul(&candidate),
        );
        assert_eq!(
            obstructs_kummer_modes(&connection, &[Elem::zero(), dobserved], &tower),
            Some(false)
        );
    }

    #[test]
    fn dependence_and_exhaustion_cannot_produce_a_negative_result() {
        let mut tower = fixture();
        let x = Elem::gen_at(1);
        let multiple = x.mul(&Elem::from_q(&Q::from_integer(2.into())));
        tower.push(Kind::Exp, multiple, Elem::zero());
        assert!(Scheme::new(&tower, tower.depth()).is_none());
        let scheme = Scheme::new(&tower, 5).unwrap();
        let input = Elem::gen_at(2).add(&Elem::gen_at(5)).inv().unwrap();
        assert!(scheme.integrate(&input, 5, &mut 0).is_none());
    }
}
