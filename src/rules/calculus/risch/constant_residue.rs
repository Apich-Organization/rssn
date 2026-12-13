//! Algebraic constant residues of a normal denominator.
//!
//! An irreducible residue factor p defines the constant field Q[z]/p.
//! Writing G = gcd(d, R-z) there, the Rothstein–Trager logarithmic term is
//! the sum of z*ln(G) over embeddings of that constant field. Its derivative
//! is Trace(z*D(G)/G), computed exactly in the quotient. No numeric root or
//! evaluation is used to establish the derivative identity.
//!
//! Real embeddings render as ordinary logarithms. Nonreal conjugate
//! embeddings share a certified real number field for the norm logarithm
//! and angular terms, so graph rendering need not choose approximate
//! complex root indices.

mod complex_log;
mod complex_roots;

use num_bigint::BigInt;

use super::Q;
use super::elem::Coeff;
use super::elem::Elem;
use super::poly;
use super::tower::Tower;
use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::OpId;
use crate::graph::op::core;
use crate::rules::poly::algebra::isolate;
use crate::rules::poly::rootof;
use crate::rules::poly::univariate;

#[derive(Clone, Debug)]
pub(super) struct AlgebraicLog {
    /// Primitive integer polynomial of the residue value, used by `RootOf`.
    factor: Vec<BigInt>,
    level: usize,
    /// Coefficients of G(theta,z) as a polynomial of degree < deg(p) in z.
    argument: Vec<Elem>,
}

impl AlgebraicLog {
    /// Computes G in one irreducible algebraic constant extension.
    pub(super) fn from_residue(
        factor: Vec<BigInt>,
        denominator: &[Elem],
        residue: &[Elem],
        level: usize,
    ) -> Option<Self> {
        let rational: Vec<Q> = factor.iter().cloned().map(Q::from_integer).collect();
        let degree = poly::degree(&rational)?;
        if degree < 2 {
            return None;
        }
        let modulus: Vec<Elem> = univariate::monic(&rational)
            .into_iter()
            .map(Elem::Const)
            .collect();
        let root = Extension::new(vec![Elem::zero(), Elem::one()], Some(&modulus));
        let denominator: Vec<_> = denominator
            .iter()
            .cloned()
            .map(Extension::from_base)
            .collect();
        let residue: Vec<_> = residue.iter().cloned().map(Extension::from_base).collect();
        let shifted = poly::sub(&residue, &[root]);
        let gcd = poly::checked_gcd(&denominator, &shifted)?;
        if poly::degree(&gcd)? == 0 {
            return None;
        }
        let mut argument = Vec::with_capacity(degree);
        for power in 0..degree {
            let coefficients = gcd
                .iter()
                .map(|value| {
                    value
                        .coefficients
                        .get(power)
                        .cloned()
                        .unwrap_or_else(Elem::zero)
                })
                .collect();
            argument.push(Elem::ratio(level, coefficients, vec![Elem::one()])?);
        }
        Some(Self {
            factor,
            level,
            argument,
        })
    }

    /// Reconstructs Trace(z*D(G)/G) in the original differential tower.
    pub(super) fn derivative(
        &self,
        tower: &Tower,
    ) -> Option<Elem> {
        let rational: Vec<Q> = self.factor.iter().cloned().map(Q::from_integer).collect();
        let monic = univariate::monic(&rational);
        let traces = power_traces(&monic)?;
        let modulus: Vec<_> = monic.into_iter().map(Elem::Const).collect();
        let inverse = poly::inverse_mod(&self.argument, &modulus)?;
        let derivative: Vec<_> = self.argument.iter().map(|e| e.deriv(tower)).collect();
        let times_root = poly::mul(
            &poly::mul(&derivative, &inverse),
            &[Elem::zero(), Elem::one()],
        );
        let residue = poly::divrem(&times_root, &modulus)?.1;
        Some(
            residue
                .iter()
                .zip(traces)
                .fold(Elem::zero(), |sum, (coefficient, trace)| {
                    sum.add(&coefficient.mul(&Elem::Const(trace)))
                }),
        )
    }

    /// Renders the trace on real branches, with nonreal conjugate
    /// pairs combined before rendering.
    pub(super) fn render(
        &self,
        graph: &mut Graph,
        log: OpId,
        real: bool,
        mut render_elem: impl FnMut(&mut Graph, &Elem) -> Option<NodeId>,
    ) -> Option<Vec<NodeId>> {
        let rational: Vec<Q> = self.factor.iter().cloned().map(Q::from_integer).collect();
        let real_count = isolate(&rational).len();
        let conjugates = complex_roots::upper_half_plane(&rational, real_count)?;
        let mut terms = Vec::new();
        if real_count != 0 {
            let coefficients = self
                .argument
                .iter()
                .map(|e| render_elem(graph, e))
                .collect::<Option<Vec<_>>>()?;
            // A declared real chart avoids the narrower numeric range
            // caused by squaring. Else ln(G²)/2 permits both real signs
            // and retains the local complex logarithmic identity.
            let abs = if real {
                graph.ops().lookup("abs")
            } else {
                None
            };
            let half = graph.num(Number::fraction(1, 2)?);
            let two = graph.int(2);
            for index in 0..real_count {
                let root = rootof::make(graph, &self.factor, index)?;
                let argument =
                    coefficients
                        .iter()
                        .rev()
                        .fold(graph.int(0), |value, &coefficient| {
                            let product = graph.node(core::MUL, &[root, value]);
                            graph.node(core::ADD, &[coefficient, product])
                        });
                if let Some(abs) = abs {
                    let argument = graph.node(abs, &[argument]);
                    let logarithm = graph.node(log, &[argument]);
                    terms.push(graph.node(core::MUL, &[root, logarithm]));
                } else {
                    let square = graph.node(core::POW, &[argument, two]);
                    let logarithm = graph.node(log, &[square]);
                    terms.push(graph.node(core::MUL, &[root, half, logarithm]));
                }
            }
        }
        for chart in conjugates {
            terms.extend(complex_log::render(
                chart,
                &self.argument,
                self.level,
                graph,
                log,
                &mut render_elem,
            )?);
        }
        Some(terms)
    }
}

/// A Rothstein–Trager logarithm over an arbitrary coefficient field F.
/// Row k contains the coefficients of z^k in G(u,z), ordered by degree in u.
pub(super) struct PolynomialLog<F> {
    factor: Vec<BigInt>,
    argument: Vec<Vec<F>>,
}

impl<F: Coeff> PolynomialLog<F> {
    /// Returns the logarithm and the numerator of its derivative over the
    /// original normal denominator. Since G divides d in F[z]/(m)[u],
    /// Tr(z DG/G) = Tr(z DG (d/G))/d needs no fraction-field inversion.
    pub(super) fn from_normal(
        factor: Vec<BigInt>,
        denominator: &[F],
        residue: &[F],
        differentiate: impl Fn(&[F]) -> Vec<F>,
    ) -> Option<(Self, Vec<F>)> {
        let q = factor
            .iter()
            .cloned()
            .map(Q::from_integer)
            .collect::<Vec<_>>();
        let q = univariate::monic(&q);
        let degree = poly::degree(&q)?;
        if degree < 2 {
            return None;
        }
        let traces = power_traces(&q)?;
        let modulus = q.iter().map(F::from_q).collect::<Vec<_>>();
        let root = Extension::new(vec![F::zero(), F::one()], Some(&modulus));
        let lift = |p: &[F]| {
            p.iter()
                .cloned()
                .map(Extension::from_base)
                .collect::<Vec<_>>()
        };
        let den = lift(denominator);
        let shifted = poly::sub(&lift(residue), std::slice::from_ref(&root));
        let gcd = poly::checked_gcd(&den, &shifted)?;
        if gcd.len() < 2 {
            return None;
        }
        let complement = poly::exact_div(&den, &gcd)?;
        if poly::mul(&gcd, &complement) != den {
            return None;
        }
        let rows = |p: &[Extension<'_, F>]| {
            (0..degree)
                .map(|column| {
                    poly::trim(
                        p.iter()
                            .map(|value| {
                                value
                                    .coefficients
                                    .get(column)
                                    .cloned()
                                    .unwrap_or_else(F::zero)
                            })
                            .collect(),
                    )
                })
                .collect::<Vec<_>>()
        };
        let argument = rows(&gcd);
        let derived = argument
            .iter()
            .map(|row| differentiate(row))
            .collect::<Vec<_>>();
        let dimension = derived.iter().map(Vec::len).max().unwrap_or(0);
        let derived = (0..dimension)
            .map(|column| {
                let coefficients = derived
                    .iter()
                    .map(|row| row.get(column).cloned().unwrap_or_else(F::zero))
                    .collect();
                Extension::new(coefficients, Some(&modulus))
            })
            .collect::<Vec<_>>();
        let weighted = poly::scale(&poly::mul(&derived, &complement), &root);
        let numerator = weighted
            .into_iter()
            .map(|coefficient| {
                coefficient
                    .coefficients
                    .iter()
                    .zip(&traces)
                    .fold(F::zero(), |sum, (value, trace)| {
                        sum.add(&value.mul(&F::from_q(trace)))
                    })
            })
            .collect();
        Some((Self { factor, argument }, poly::trim(numerator)))
    }

    pub(super) fn render(
        &self,
        graph: &mut Graph,
        generator: NodeId,
        log: OpId,
        mut render_coeff: impl FnMut(&mut Graph, &F) -> Option<NodeId>,
    ) -> Option<Vec<NodeId>> {
        let rational = self
            .factor
            .iter()
            .cloned()
            .map(Q::from_integer)
            .collect::<Vec<_>>();
        let real_count = isolate(&rational).len();
        let complex = complex_roots::upper_half_plane(&rational, real_count)?;
        let mut terms = Vec::new();
        let width = self.argument.iter().map(Vec::len).max().unwrap_or(0);
        let half = graph.num(Number::fraction(1, 2)?);
        let two = graph.int(2);
        for index in 0..real_count {
            let root = rootof::make(graph, &self.factor, index)?;
            let coefficients = (0..width)
                .map(|degree| {
                    let row = self
                        .argument
                        .iter()
                        .map(|column| {
                            match column.get(degree) {
                                | Some(coefficient) => render_coeff(graph, coefficient),
                                | None => Some(graph.int(0)),
                            }
                        })
                        .collect::<Option<Vec<_>>>()?;
                    Some(crate::rules::calculus::poly_eval::node(graph, root, &row))
                })
                .collect::<Option<Vec<_>>>()?;
            let argument = crate::rules::calculus::poly_eval::node(graph, generator, &coefficients);
            let square = graph.node(core::POW, &[argument, two]);
            let logarithm = graph.node(log, &[square]);
            terms.push(graph.node(core::MUL, &[root, half, logarithm]));
        }
        for chart in complex {
            // Moving lower-field coefficients do not certify a continuous
            // atan2 chart. Safe constant axes and rectified polynomial
            // arguments can still be emitted.
            terms.extend(complex_log::render_polynomial(
                chart,
                &self.argument,
                generator,
                graph,
                log,
                false,
                &mut render_coeff,
            )?);
        }
        Some(terms)
    }
}

/// Traces of 1,z,...,z^(n-1) by Newton's identities for a monic polynomial.
fn power_traces(monic: &[Q]) -> Option<Vec<Q>> {
    let degree = poly::degree(monic)?;
    let mut traces = vec![Q::from_integer(degree.into())];
    for k in 1..degree {
        let mut sum = Q::from_integer(k.into()) * monic.get(degree - k)?;
        for j in 1..k {
            sum += monic.get(degree - j)? * traces.get(k - j)?;
        }
        traces.push(-sum);
    }
    Some(traces)
}

/// Coefficients in a fixed algebraic constant extension of a coefficient field.
/// Constants store no modulus, so generic polynomial zero/one extend
/// without manufacturing a field. Nonconstants in a calculation share the
/// same borrowed monic modulus.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Extension<'field, F = Elem> {
    coefficients: Vec<F>,
    modulus: Option<&'field [F]>,
}

impl<'field, F: Coeff> Extension<'field, F> {
    fn new(
        mut coefficients: Vec<F>,
        modulus: Option<&'field [F]>,
    ) -> Self {
        if let Some(p) = modulus
            && let Some((_, tail)) = p.split_last()
        {
            while coefficients.len() >= p.len() {
                let offset = coefficients.len() - p.len();
                let Some(leading) = coefficients.pop() else {
                    break;
                };
                for (slot, value) in coefficients.iter_mut().skip(offset).zip(tail) {
                    *slot = slot.sub(&leading.mul(value));
                }
            }
        }
        let coefficients = poly::trim(coefficients);
        let modulus = if coefficients.len() <= 1 {
            None
        } else {
            modulus
        };
        Self {
            coefficients,
            modulus,
        }
    }

    fn from_base(value: F) -> Self {
        Self::new(vec![value], None)
    }

    fn common_modulus(
        &self,
        other: &Self,
    ) -> Option<&'field [F]> {
        debug_assert!(
            self.modulus.is_none() || other.modulus.is_none() || self.modulus == other.modulus
        );
        self.modulus.or(other.modulus)
    }
}

impl<F: Coeff> Coeff for Extension<'_, F> {
    fn zero() -> Self {
        Self {
            coefficients: Vec::new(),
            modulus: None,
        }
    }

    fn one() -> Self {
        Self::from_base(F::one())
    }

    fn is_zero(&self) -> bool {
        self.coefficients.is_empty()
    }

    fn is_one(&self) -> bool {
        matches!(self.coefficients.as_slice(), [coefficient] if coefficient.is_one())
    }

    fn add(
        &self,
        other: &Self,
    ) -> Self {
        Self::new(
            poly::add(&self.coefficients, &other.coefficients),
            self.common_modulus(other),
        )
    }

    fn neg(&self) -> Self {
        Self::new(poly::neg(&self.coefficients), self.modulus)
    }

    fn mul(
        &self,
        other: &Self,
    ) -> Self {
        Self::new(
            poly::mul(&self.coefficients, &other.coefficients),
            self.common_modulus(other),
        )
    }

    fn inv(&self) -> Option<Self> {
        if let Some(modulus) = self.modulus {
            return Some(Self::new(
                poly::inverse_mod(&self.coefficients, modulus)?,
                Some(modulus),
            ));
        }
        Some(Self::from_base(self.coefficients.first()?.inv()?))
    }

    fn pow_i(
        &self,
        exponent: i64,
    ) -> Option<Self> {
        let mut value = if exponent < 0 {
            self.inv()?
        } else {
            self.clone()
        };
        let mut remainder = exponent.unsigned_abs();
        let mut answer = Self::one();
        while remainder > 0 {
            if remainder & 1 == 1 {
                answer = answer.mul(&value);
            }
            remainder >>= 1;
            if remainder > 0 {
                value = value.mul(&value);
            }
        }
        Some(answer)
    }

    fn from_q(value: &Q) -> Self {
        Self::from_base(F::from_q(value))
    }

    fn as_q(&self) -> Option<Q> {
        match self.coefficients.as_slice() {
            | [] => Some(Q::zero()),
            | [coefficient] => coefficient.as_q(),
            | _ => None,
        }
    }

    fn deriv(
        &self,
        tower: &Tower,
    ) -> Self {
        Self::new(
            self.coefficients.iter().map(|c| c.deriv(tower)).collect(),
            self.modulus,
        )
    }
}
