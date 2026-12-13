//! Read a concrete two-variable CERG term into a differential module.
//! Only the syntax of that node and builtin identities are used. No unions,
//! best-term substitution or analytic claims about the path occur here.

use num_traits::One;
use num_traits::ToPrimitive;
use num_traits::Zero;

use super::super::work::Instruction;
use super::super::work::Snapshot;
use super::BigRational as Q;
use super::Error;
use super::Limits;
use super::Plan;
use super::Polynomial;
use super::RatFn;
use super::Ring;
use super::Weight;
use super::algebra::scalar;
use super::checkpoint;
use crate::graph::Graph;
use crate::graph::NodeId;

/// A graph integral factored as `amplitude * W`, with W specified by its
/// logarithmic derivatives.
///
/// This representation forgets any constant
/// multiplier of W. It preserves homogeneous annihilators on regular branches.
#[derive(Clone, Debug)]
pub struct Integrand {
    /// Polynomial prefactor in x.
    pub amplitude: Polynomial,
    /// Differential data of the remaining factors.
    pub weight: Weight,
}

#[derive(Clone)]
struct Factor {
    numerator: Polynomial,
    denominator: Polynomial,
    weight: Option<Weight>,
}

fn unity() -> Weight {
    Weight {
        denominator: vec![scalar(1)],
        dx: Vec::new(),
        dt: Vec::new(),
    }
}

fn power(
    ring: Ring,
    mut p: Polynomial,
    mut n: u32,
) -> Result<Polynomial, Error> {
    let mut result = vec![scalar(1)];
    while n != 0 {
        checkpoint()?;
        if n & 1 != 0 {
            result = ring.mul(&result, &p)?;
        }
        n >>= 1;
        if n != 0 {
            p = ring.mul(&p, &p)?;
        }
    }
    Ok(result)
}

impl Factor {
    fn polynomial(numerator: Polynomial) -> Self {
        Self {
            numerator,
            denominator: vec![scalar(1)],
            weight: None,
        }
    }

    fn attach(
        &mut self,
        w: Weight,
        ring: Ring,
    ) -> Result<(), Error> {
        self.weight = Some(if let Some(prev) = self.weight.take() {
            prev.product(&w, ring.0)?
        } else {
            w
        });
        Ok(())
    }

    fn raise(
        mut self,
        exponent: &Q,
        ring: Ring,
    ) -> Result<Self, Error> {
        ring.check_scalars(std::slice::from_ref(exponent))?;
        let exponent = exponent.reduced();
        if self.numerator.is_empty() && exponent < Q::zero() {
            return Err(Error::ZeroDenominator);
        }
        if exponent.is_zero() {
            return Ok(Self::polynomial(vec![scalar(1)]));
        }
        if let Some(weight) = &mut self.weight {
            let e = RatFn::constant(exponent.clone());
            weight.dx = ring.mul(std::slice::from_ref(&e), &weight.dx)?;
            weight.dt = ring.mul(&[e], &weight.dt)?;
        }
        if exponent.is_integer()
            && let Some(n) = exponent.to_integer().to_i32()
        {
            if n < 0 {
                std::mem::swap(&mut self.numerator, &mut self.denominator);
            }
            self.numerator = power(ring, self.numerator, n.unsigned_abs())?;
            self.denominator = power(ring, self.denominator, n.unsigned_abs())?;
        } else {
            if self.numerator.is_empty() {
                return Ok(Self::polynomial(Vec::new()));
            }
            let top = Weight::power(&self.numerator, &exponent, ring.0)?;
            let bottom = Weight::power(&self.denominator, &-exponent, ring.0)?;
            self.attach(top.product(&bottom, ring.0)?, ring)?;
            self.numerator = vec![scalar(1)];
            self.denominator = vec![scalar(1)];
        }
        Ok(self)
    }

    fn apply(
        ring: Ring,
        op: Instruction,
        mut args: Vec<Self>,
    ) -> Result<Self, Error> {
        match op {
            | Instruction::Variable => Ok(Self::polynomial(vec![scalar(0), scalar(1)])),
            | Instruction::Parameter => {
                Ok(Self::polynomial(vec![RatFn::poly(vec![
                    Q::zero(),
                    Q::one(),
                ])]))
            },
            | Instruction::Literal(c) => {
                ring.check_scalars(std::slice::from_ref(&c))?;
                let q = RatFn::constant(c.reduced());
                Ok(Self::polynomial(if q.is_zero() {
                    Vec::new()
                } else {
                    vec![q]
                }))
            },
            | Instruction::Power(e) => args.pop().ok_or(Error::Syntax)?.raise(&e, ring),
            | Instruction::Function(name) => {
                let v = args.pop().ok_or(Error::Syntax)?;
                match name.as_str() {
                    | "sqrt" => v.raise(&Q::new(1.into(), 2.into()), ring),
                    | "exp" if v.weight.is_none() => {
                        let mut result = Self::polynomial(vec![scalar(1)]);
                        result.attach(
                            Weight::exponential(&v.numerator, &v.denominator, ring.0)?,
                            ring,
                        )?;
                        Ok(result)
                    },
                    | _ => Err(Error::Syntax),
                }
            },
            | Instruction::Sum => {
                // Equality of logarithmic derivatives loses constant
                // multipliers. Never infer W1+W2 from equal connections.
                let mut sum = Self::polynomial(Vec::new());
                for term in args {
                    if term.weight.is_some() {
                        return Err(Error::Syntax);
                    }
                    let mut top = ring.mul(&sum.numerator, &term.denominator)?;
                    ring.axpy(
                        &mut top,
                        &scalar(1),
                        0,
                        &ring.mul(&term.numerator, &sum.denominator)?,
                    )?;
                    sum.numerator = top;
                    sum.denominator = ring.mul(&sum.denominator, &term.denominator)?;
                }
                Ok(sum)
            },
            | Instruction::Product => {
                let mut result = Self::polynomial(vec![scalar(1)]);
                for term in args {
                    result.numerator = ring.mul(&result.numerator, &term.numerator)?;
                    result.denominator = ring.mul(&result.denominator, &term.denominator)?;
                    if let Some(w) = term.weight {
                        result.attach(w, ring)?;
                    }
                }
                Ok(result)
            },
        }
    }
}

impl Integrand {
    /// Capture `f(x,t)` from the expression graph. Supported inputs are
    /// products of rational functions, rational powers, square roots and
    /// exponentials of rational functions. Additions must be rational.
    /// Use the original expression's poles and branch restrictions when
    /// choosing a contour, even if a common factor disappears here.
    ///
    /// # Errors
    /// Use handles from this graph. Rejects out-of-range handles,
    /// non-symbol or coincident variables, other
    /// symbols, inexact literals, unsupported forms, zero denominators,
    /// cancellation and exhausted arithmetic limits.
    pub fn from_term(
        graph: &Graph,
        f: NodeId,
        x: NodeId,
        t: NodeId,
        limits: Limits,
    ) -> Result<Self, Error> {
        checkpoint()?;
        if ![f, x, t].into_iter().all(|id| graph.contains(id)) || graph.same(x, t) {
            return Err(Error::Syntax);
        }
        let x = graph.as_symbol(x).ok_or(Error::Syntax)?;
        let t = graph.as_symbol(t).ok_or(Error::Syntax)?;
        let snapshot = Snapshot::capture(graph, &[f], x, Some(t));
        checkpoint()?;
        let ring = Ring(limits);
        let mut factor = snapshot
            .ok_or(Error::Syntax)?
            .fold(Error::Syntax, Error::Cancelled, |op, args| {
                Factor::apply(ring, op, args)
            })?
            .pop()
            .ok_or(Error::Syntax)?;
        if let [constant] = factor.denominator.as_slice() {
            for c in &mut factor.numerator {
                *c = ring.quotient(c, constant)?;
            }
        } else {
            let reciprocal = Weight::power(&factor.denominator, &-Q::one(), limits)?;
            factor.attach(reciprocal, ring)?;
        }
        Ok(Self {
            amplitude: ring.input(&factor.numerator)?,
            weight: factor.weight.unwrap_or_else(unity),
        })
    }

    /// Build a reusable plan for this integrand's weight.
    ///
    /// # Errors
    /// As for [`Plan::new`].
    pub fn plan(
        &self,
        limits: Limits,
    ) -> Result<Plan, Error> {
        Plan::new(&self.weight, limits)
    }
}
