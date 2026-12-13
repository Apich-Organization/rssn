//! Exact degree-zero Riemann–Roch computation on smooth hyperelliptic
//! curves `y²=h(x)` over `Q` and explicit number fields. In the standard
//! charts the integral bases are `(1,y)` and `(1,w)` for `t=1/x`,
//! `w=y*t^(g+1)`.
//!
//! For a target divisor `A=M*D`, this constructs all functions in `L(-A)`.
//! A witness means `A` is principal. A zero space applies to that specified
//! multiple. A torsion conclusion requires an independent annihilator.

#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    reason = "polynomial coordinates are checked before allocation and row mapping"
)]

mod coefficients;
mod local;
pub(super) mod normalized_places;
#[cfg(test)]
mod number_tests;
#[cfg(test)]
mod tests;
pub(super) mod trace_envelope;

use num_bigint::BigInt;
use num_bigint::BigUint;
use num_traits::One;
use num_traits::Zero;

use crate::kernels::sparse_exact;
use crate::kernels::sparse_exact::Gfp;
use crate::kernels::sparse_exact::Solution;
use crate::kernels::sparse_exact::SparseMat;

use super::super::algebraic_field as rational;
use super::super::algebraic_field::Frac;
use super::field::Element;
use super::field::Extension;
use super::reduction::Budget;

use coefficients::Coefficients;
use coefficients::Linear;
use coefficients::Polynomials;
use coefficients::Rational;
use coefficients::trim;
use local::NormalizedFiber;
use local::Rows;

pub(super) use coefficients::Number;
pub(super) use coefficients::NumberField;

type Q = num_rational::BigRational;

/// Proof generation or replay remained undecided.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(super) enum Stop {
    /// A model or proposed normalized support required unavailable exact data.
    Unsupported,
    /// The signed multiplicities do not define a degree-zero divisor.
    NonzeroDegree,
    /// The requested integer multiple or matrix exceeds its resource ceiling.
    Budget,
    /// The enclosing computation was cancelled.
    Cancelled,
    /// An exact arithmetic operation did not succeed.
    Arithmetic,
}

/// Specifies a multiplicity on all places in one base fiber, or names its
/// two unramified branches by an exact residue root and its negative.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) enum FiberOrders<C = Q> {
    /// A common multiplicity. Ramified, split and inert fibers are allowed.
    Uniform(BigInt),
    /// Requires the supplied root to be a unit and to square to `h` in
    /// the quotient by the base fiber polynomial.
    Split {
        /// The root in `K[X]/p` at finite places and in `K` at infinity.
        root: Vec<C>,
        /// Order on the branch that evaluates the local generator to `root`.
        positive: BigInt,
        /// Order on the branch that evaluates the local generator to `-root`.
        negative: BigInt,
    },
}

/// Finite fiber by its monic polynomial and signed targets.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct FiniteFiber<C = Q> {
    /// A monic irreducible polynomial over `Q`, or a monic square-free block
    /// over a number field. Number field blocks need not be split into their
    /// irreducible factors when all selected orders agree within a block.
    pub(super) polynomial: Vec<C>,
    /// Multiplicities over the supplied base fiber or fiber block.
    pub(super) orders: FiberOrders<C>,
}

/// An explicit divisor over the coefficient field. Unlisted finite places
/// have multiplicity zero. Infinity is always supplied.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct Divisor<C = Q> {
    /// Each finite base place occurs in at most one supplied block.
    pub(super) finite: Vec<FiniteFiber<C>>,
    /// In the reciprocal chart `t=1/x`. Split roots refer to `w`.
    pub(super) infinity: FiberOrders<C>,
}

/// A nonzero log argument and the coefficient-field coordinates replaying
/// its divisor.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct Logand<T = Element, C = Q> {
    function: T,
    coordinates: Vec<C>,
}

impl<T, C> Logand<T, C> {
    /// The exact function in the power basis `(1,y)` of `y²=h(x)`.
    pub(super) const fn argument(&self) -> &T {
        &self.function
    }
}

/// A full-column-rank certificate for the exact characteristic-zero space.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct ZeroSpace {
    columns: usize,
    /// A prime for a full-rank modular image of the rational matrix.
    /// Absence indicates exact elimination in the coefficient field.
    witness_prime: Option<u64>,
}

/// Decision for the specified degree-zero divisor multiple.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) enum Principal<T = Element, C = Q> {
    /// The full divisor of this log argument equals the target.
    Found(Logand<T, C>),
    /// `L(-M*D)` equals zero.
    Empty(ZeroSpace),
}

/// Coordinates `(A(x)+C(x)*y)/B(x)` in a number field function field.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct NumberFieldArgument {
    /// The two ascending polynomials `[A,C]`.
    pub(super) numerator: [Vec<Number>; 2],
    /// The ascending monic polynomial `B`.
    pub(super) denominator: Vec<Number>,
}

/// The exact decision over one of the admitted number fields.
pub(super) type NumberFieldPrincipal = Principal<NumberFieldArgument, Number>;

impl Principal {
    /// Rebuilds the entire coordinate space and local constraints on the
    /// concrete rational model and divisor.
    pub(super) fn check(
        &self,
        h: &[Q],
        divisor: &Divisor,
        multiple: &BigUint,
        budget: Budget,
    ) -> Result<bool, Stop> {
        let system = Problem::new(&Rational, h, divisor, multiple, budget)?;
        let valid = match self {
            | Self::Found(logand) => {
                system.satisfies(&Rational, &logand.coordinates)
                    && rational_argument(
                        h,
                        &system.numerators(&Rational, &logand.coordinates),
                        &system.denominator,
                    )? == logand.function
            },
            | Self::Empty(proof) => system.check_empty(&Rational, proof, Some(rank_mod)),
        };
        checkpoint()?;
        Ok(valid)
    }
}

impl NumberFieldPrincipal {
    /// Rebuilds the normalized support and the complete matrix over the
    /// supplied number field. Branch roots are independently replayed.
    pub(super) fn check(
        &self,
        field: &NumberField,
        h: &[Number],
        divisor: &Divisor<Number>,
        multiple: &BigUint,
        budget: Budget,
    ) -> Result<bool, Stop> {
        let system = Problem::new(field, h, divisor, multiple, budget)?;
        let valid = match self {
            | Self::Found(logand) => {
                system.satisfies(field, &logand.coordinates)
                    && system.numerators(field, &logand.coordinates) == logand.function.numerator
                    && system.denominator == logand.function.denominator
            },
            | Self::Empty(proof) => system.check_empty(field, proof, None),
        };
        checkpoint()?;
        Ok(valid)
    }
}

type ModularRank<C> = fn(&SparseMat<C>, u64) -> Option<usize>;

/// Determines principality of the exact multiple over the rational model.
/// A checked full-rank image modulo an auxiliary prime is enough for the
/// zero-space case. Exact rational elimination supplies the fallback.
pub(super) fn principal_function(
    h: &[Q],
    divisor: &Divisor,
    multiple: &BigUint,
    budget: Budget,
) -> Result<Principal, Stop> {
    let system = Problem::new(&Rational, h, divisor, multiple, budget)?;
    match system.decide(&Rational, Some(rank_mod))? {
        | LinearDecision::Empty(proof) => Ok(Principal::Empty(proof)),
        | LinearDecision::Found(coordinates) => {
            let numerators = system.numerators(&Rational, &coordinates);
            let function = rational_argument(h, &numerators, &system.denominator)?;
            Ok(Principal::Found(Logand {
                function,
                coordinates,
            }))
        },
    }
}

/// Determines principality over the named number field using exact sparse
/// elimination over that field's checked power-basis model.
pub(super) fn number_field_principal_function(
    field: &NumberField,
    h: &[Number],
    divisor: &Divisor<Number>,
    multiple: &BigUint,
    budget: Budget,
) -> Result<NumberFieldPrincipal, Stop> {
    let system = Problem::new(field, h, divisor, multiple, budget)?;
    match system.decide(field, None)? {
        | LinearDecision::Empty(proof) => Ok(Principal::Empty(proof)),
        | LinearDecision::Found(coordinates) => {
            let numerator = system.numerators(field, &coordinates);
            let function = NumberFieldArgument {
                numerator,
                denominator: system.denominator,
            };
            Ok(Principal::Found(Logand {
                function,
                coordinates,
            }))
        },
    }
}

fn rational_argument(
    h: &[Q],
    numerator: &[Vec<Q>; 2],
    denominator: &[Q],
) -> Result<Element, Stop> {
    let [a, c] = numerator;
    let a = Frac::new(a, denominator).ok_or(Stop::Arithmetic)?;
    let c = Frac::new(c, denominator).ok_or(Stop::Arithmetic)?;
    let defining = vec![rational::neg(h), Vec::new(), vec![Q::one()]];
    let extension = Extension::new(defining).ok_or(Stop::Arithmetic)?;
    extension.element(vec![a, c]).ok_or(Stop::Arithmetic)
}

fn rank_mod(
    matrix: &SparseMat<Q>,
    prime: u64,
) -> Option<usize> {
    if !sparse_exact::is_prime_u64(prime) {
        return None;
    }
    let mut field = Gfp::new(prime);
    let reduced = sparse_exact::reduce_rational_matrix_mod_p(matrix, field)?;
    Some(sparse_exact::rank(&mut field, &reduced))
}

fn checkpoint() -> Result<(), Stop> {
    crate::cancellation::checkpoint().map_err(|_| Stop::Cancelled)
}

enum LinearDecision<C> {
    Found(Vec<C>),
    Empty(ZeroSpace),
}

struct Problem<C> {
    lengths: [usize; 2],
    denominator: Vec<C>,
    matrix: SparseMat<C>,
}

impl<C: Clone + std::fmt::Debug + Eq + 'static> Problem<C> {
    fn new<F: Coefficients<Value = C>>(
        field: &F,
        h: &[C],
        divisor: &Divisor<C>,
        multiple: &BigUint,
        budget: Budget,
    ) -> Result<Self, Stop> {
        checkpoint()?;
        let polynomials = Polynomials(field);
        let zero = field.embed(Q::zero());
        let one = field.embed(Q::one());
        if h.len() < 4
            || h.last().is_none_or(|v| field.is_zero(v))
            || h.iter().any(|v| !field.admits(v))
            || polynomials
                .gcd(h, &polynomials.derivative(h))
                .ok_or(Stop::Arithmetic)?
                .len()
                != 1
            || multiple.is_zero()
        {
            return Err(Stop::Unsupported);
        }
        let weight = (h.len() - 1).div_ceil(2);
        let infinity_polynomial = vec![zero.clone(), one.clone()];
        let mut reciprocal = vec![zero; 2 * weight + 1];
        for (slot, coefficient) in reciprocal.iter_mut().rev().zip(h) {
            slot.clone_from(coefficient);
        }
        trim(field, &mut reciprocal);
        let multiple = BigInt::from(multiple.clone());
        let mut support = vec![one.clone()];
        let mut target_degree = BigInt::zero();
        let mut finite = Vec::with_capacity(divisor.finite.len());
        let mut denominator_degree = 0usize;
        for fiber in &divisor.finite {
            let p = &fiber.polynomial;
            checkpoint()?;
            if p.len() < 2
                || p.last() != Some(&one)
                || p.iter().any(|v| !field.admits(v))
                || polynomials.gcd(&support, p).ok_or(Stop::Arithmetic)?.len() != 1
                || !field.support_polynomial(p)?
            {
                return Err(Stop::Unsupported);
            }
            if support.len().checked_add(p.len() - 1).ok_or(Stop::Budget)? > budget.entries {
                return Err(Stop::Budget);
            }
            support = polynomials.mul(&support, p);
            let ramified = polynomials.gcd(h, p).ok_or(Stop::Arithmetic)?;
            let blocks = if ramified.len() > 1 && ramified.len() < p.len() {
                if matches!(fiber.orders, FiberOrders::Split { .. }) {
                    return Err(Stop::Unsupported);
                }
                let other = polynomials
                    .div_exact(p, &ramified)
                    .ok_or(Stop::Arithmetic)?;
                vec![ramified, other]
            } else {
                vec![p.clone()]
            };
            for block in blocks {
                let normalized = NormalizedFiber::new(field, h, &block, &fiber.orders)?;
                let base_degree = block.len() - 1;
                target_degree += normalized.degree(base_degree);
                let shift = normalized.pole_shift(&multiple)?;
                denominator_degree = denominator_degree
                    .checked_add(shift.checked_mul(base_degree).ok_or(Stop::Budget)?)
                    .ok_or(Stop::Budget)?;
                finite.push((block, normalized, shift));
            }
        }
        let infinity =
            NormalizedFiber::new(field, &reciprocal, &infinity_polynomial, &divisor.infinity)?;
        if !(target_degree + infinity.degree(1)).is_zero() {
            return Err(Stop::NonzeroDegree);
        }
        let infinity_shift = infinity.pole_shift(&multiple)?;
        let max_degree = denominator_degree
            .checked_add(infinity_shift)
            .ok_or(Stop::Budget)?;
        // B clears every possible finite pole. At infinity t^k*f is
        // integral. The reciprocal basis then gives deg A <= deg B+k and
        // deg C <= deg B+k-(g+1) for f=(A+C*y)/B.
        let lengths = [
            max_degree.checked_add(1).ok_or(Stop::Budget)?,
            max_degree
                .checked_sub(weight)
                .map_or(0, |degree| degree + 1),
        ];
        let columns = lengths[0].checked_add(lengths[1]).ok_or(Stop::Budget)?;
        if columns > budget.columns {
            return Err(Stop::Budget);
        }
        let mut denominator = vec![one];
        let mut rows = Rows::new(field, lengths, budget.entries);
        for (p, normalized, shift) in finite {
            checkpoint()?;
            normalized.constrain(h, &p, &multiple, shift, false, &mut rows)?;
            if shift != 0 {
                denominator = polynomials.mul(&denominator, &polynomials.pow(&p, shift));
            }
        }
        infinity.constrain(
            &reciprocal,
            &infinity_polynomial,
            &multiple,
            infinity_shift,
            true,
            &mut rows,
        )?;
        let matrix = rows.finish(columns);
        Ok(Self {
            lengths,
            denominator,
            matrix,
        })
    }

    fn satisfies<F: Coefficients<Value = C>>(
        &self,
        field: &F,
        coordinates: &[C],
    ) -> bool {
        let zero = field.embed(Q::zero());
        coordinates.len() == self.matrix.cols
            && coordinates.iter().all(|c| field.admits(c))
            && coordinates.iter().any(|c| !field.is_zero(c))
            && self.matrix.data.iter().all(|row| {
                let sum = row.iter().fold(zero.clone(), |sum, (index, a)| {
                    field.add(&sum, &field.mul(a, &coordinates[*index]))
                });
                field.is_zero(&sum)
            })
    }

    fn numerators<F: Coefficients<Value = C>>(
        &self,
        field: &F,
        coordinates: &[C],
    ) -> [Vec<C>; 2] {
        let (a, c) = coordinates.split_at(self.lengths[0]);
        let mut numerator = [a.to_vec(), c.to_vec()];
        for component in &mut numerator {
            trim(field, component);
        }
        numerator
    }

    fn decide<F: Coefficients<Value = C>>(
        &self,
        field: &F,
        modular_rank: Option<ModularRank<C>>,
    ) -> Result<LinearDecision<C>, Stop> {
        checkpoint()?;
        let columns = self.matrix.cols;
        if self.matrix.rows >= columns
            && let Some(modular_rank) = modular_rank
        {
            // When C = Q (indicated by modular_rank being provided), use our
            // modular rank + Dixon lifting solver for the full nullspace.
            let any_q_matrix: Option<&SparseMat<Q>> =
                (&self.matrix as &dyn std::any::Any).downcast_ref();
            if let Some(q_matrix) = any_q_matrix {
                let (maybe_vec, witness_prime) =
                    crate::rules::calculus::risch::modular_linear::solve_sparse_nullspace(q_matrix)
                        .ok_or(Stop::Arithmetic)?;
                checkpoint()?;
                return match maybe_vec {
                    | Some(vec) => {
                        let any_vec: Box<dyn std::any::Any> = Box::new(vec);
                        let coords = *any_vec.downcast::<Vec<C>>().map_err(|_| Stop::Arithmetic)?;
                        if !self.satisfies(field, &coords) {
                            return Err(Stop::Arithmetic);
                        }
                        Ok(LinearDecision::Found(coords))
                    },
                    | None => {
                        let witness_prime = witness_prime.or_else(|| {
                            sparse_exact::word_primes()
                                .take(2)
                                .find(|&prime| modular_rank(&self.matrix, prime) == Some(columns))
                        });
                        Ok(LinearDecision::Empty(ZeroSpace {
                            columns,
                            witness_prime,
                        }))
                    },
                };
            }
            for prime in sparse_exact::word_primes().take(2) {
                if modular_rank(&self.matrix, prime) == Some(columns) {
                    checkpoint()?;
                    return Ok(LinearDecision::Empty(ZeroSpace {
                        columns,
                        witness_prime: Some(prime),
                    }));
                }
                checkpoint()?;
            }
        }
        let zeros = vec![field.embed(Q::zero()); self.matrix.rows];
        let solution = sparse_exact::solve(&mut Linear(field), &self.matrix, &zeros);
        checkpoint()?;
        let Some(Solution::Family { nullspace, .. }) = solution else {
            return Err(Stop::Arithmetic);
        };
        let Some(coordinates) = nullspace.into_iter().next() else {
            return Ok(LinearDecision::Empty(ZeroSpace {
                columns,
                witness_prime: None,
            }));
        };
        if !self.satisfies(field, &coordinates) {
            return Err(Stop::Arithmetic);
        }
        Ok(LinearDecision::Found(coordinates))
    }

    fn check_empty<F: Coefficients<Value = C>>(
        &self,
        field: &F,
        proof: &ZeroSpace,
        modular_rank: Option<ModularRank<C>>,
    ) -> bool {
        self.matrix.cols == proof.columns
            && match proof.witness_prime {
                | Some(prime) => {
                    modular_rank.and_then(|rank| rank(&self.matrix, prime)) == Some(proof.columns)
                },
                | None => sparse_exact::rank(&mut Linear(field), &self.matrix) == proof.columns,
            }
    }
}
