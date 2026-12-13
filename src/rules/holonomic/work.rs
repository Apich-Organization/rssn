//! A postorder snapshot of concrete graph nodes. Workers own only the
//! reachable instructions, their exact literals and the output variable.
//! Each shared rational subtree is expanded once. A value is moved into
//! its last consumer, so a long chain does not retain every intermediate.

#![allow(
    clippy::single_call_fn,
    reason = "separate graph capture, instruction evaluation and commit to keep worker data graph independent"
)]

use std::collections::HashMap;

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::One;
use num_traits::ToPrimitive;
use num_traits::Zero;

use super::Kind;
use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::Outcome;
use crate::graph::Payload;
use crate::graph::PreparedWork;
use crate::graph::SymbolId;
use crate::graph::op::core;
use crate::kernels::holonomic as hol;
use crate::kernels::holonomic::Atom;
use crate::kernels::holonomic::Expr;
use crate::kernels::holonomic::Limits;
use crate::kernels::holonomic::Poly;
use crate::kernels::holonomic::RatFn;
use crate::rules::elementary::builtin;
use crate::rules::linalg;
use crate::rules::poly::best;

pub(super) enum Instruction {
    Literal(BigRational),
    Variable,
    Parameter,
    Sum,
    Product,
    Power(BigRational),
    Function(String),
}

struct Entry {
    instruction: Instruction,
    inputs: Vec<usize>,
    uses: usize,
}

#[derive(Default)]
pub(super) struct Snapshot {
    entries: Vec<Entry>,
    roots: Vec<usize>,
}

fn exact_literal(
    graph: &Graph,
    node: NodeId,
) -> Option<BigRational> {
    let c = graph.as_number(node)?.to_rational()?;
    (!c.denom().is_zero()).then(|| c.reduced())
}

impl Snapshot {
    pub(super) fn capture(
        graph: &Graph,
        roots: &[NodeId],
        x: SymbolId,
        parameter: Option<SymbolId>,
    ) -> Option<Self> {
        let mut result = Self::default();
        let mut indices = HashMap::new();
        let mut pending = Vec::new();
        for &root in roots {
            pending.push((root, false));
            while let Some((id, visited)) = pending.pop() {
                if indices.contains_key(&id) {
                    continue;
                }
                crate::cancellation::checkpoint().ok()?;
                let op = graph.op(id);
                let children = graph.children(id);
                let inputs = if op == core::POW {
                    children.get(..1)?
                } else {
                    children
                };
                if !visited && !inputs.is_empty() {
                    pending.push((id, true));
                    pending.extend(inputs.iter().rev().map(|&child| (child, false)));
                    continue;
                }
                let instruction = if graph.as_number(id).is_some() {
                    Instruction::Literal(exact_literal(graph, id)?)
                } else if let Some(symbol) = graph.as_symbol(id) {
                    if symbol == x {
                        Instruction::Variable
                    } else if Some(symbol) == parameter {
                        Instruction::Parameter
                    } else {
                        return None;
                    }
                } else if op == core::ADD {
                    Instruction::Sum
                } else if op == core::MUL {
                    Instruction::Product
                } else if op == core::POW {
                    let [_, e] = children else {
                        return None;
                    };
                    Instruction::Power(exact_literal(graph, *e)?)
                } else {
                    let name = &graph.ops().get(op).name;
                    if inputs.len() != 1 || builtin(graph, name) != Some(op) {
                        return None;
                    }
                    Instruction::Function(name.to_string())
                };
                let slots = inputs
                    .iter()
                    .map(|child| indices.get(child).copied())
                    .collect::<Option<Vec<usize>>>()?;
                for &slot in &slots {
                    let entry = result.entries.get_mut(slot)?;
                    entry.uses = entry.uses.checked_add(1)?;
                }
                indices.insert(id, result.entries.len());
                result.entries.push(Entry {
                    instruction,
                    inputs: slots,
                    uses: 0,
                });
            }
            let slot = *indices.get(&root)?;
            let entry = result.entries.get_mut(slot)?;
            entry.uses = entry.uses.checked_add(1)?;
            result.roots.push(slot);
        }
        Some(result)
    }

    pub(super) fn fold<T: Clone, E: Copy>(
        self,
        invalid: E,
        cancelled: E,
        evaluate: impl Fn(Instruction, Vec<T>) -> Result<T, E>,
    ) -> Result<Vec<T>, E> {
        let mut values = Vec::with_capacity(self.entries.len());
        for entry in self.entries {
            crate::cancellation::checkpoint().map_err(|_| cancelled)?;
            let args = entry
                .inputs
                .into_iter()
                .map(|slot| take(&mut values, slot).ok_or(invalid))
                .collect::<Result<Vec<_>, E>>()?;
            values.push((entry.uses, Some(evaluate(entry.instruction, args)?)));
        }
        self.roots
            .into_iter()
            .map(|slot| take(&mut values, slot).ok_or(invalid))
            .collect()
    }

    fn evaluate(self) -> Option<Expr> {
        // Expr owns child boxes. Preflight unfolding on the compact DAG,
        // before any shared subtree can cause exponentially many clones.
        let mut costs = Vec::<usize>::with_capacity(self.entries.len());
        let limits = Limits::default();
        for entry in &self.entries {
            let cost = entry
                .inputs
                .iter()
                .try_fold(1usize, |sum, &i| sum.checked_add(*costs.get(i)?))?;
            if cost > limits.max_terms {
                return None;
            }
            costs.push(cost);
        }
        let mut roots = self
            .fold((), (), |op, args| op.evaluate(args).ok_or(()))
            .ok()?
            .into_iter();
        let first = roots.next()?;
        match roots.next() {
            | Some(other) => {
                Some(Expr::Add(
                    Box::new(first),
                    Box::new(Expr::Scale(-BigRational::one(), Box::new(other))),
                ))
            },
            | None => Some(first),
        }
    }
}

fn take<T: Clone>(
    values: &mut [(usize, Option<T>)],
    slot: usize,
) -> Option<T> {
    let (uses, value) = values.get_mut(slot)?;
    *uses = uses.checked_sub(1)?;
    if *uses == 0 {
        value.take()
    } else {
        value.clone()
    }
}

const fn rational(r: RatFn) -> Expr {
    Expr::Atom(Atom::Rational(r))
}

/// Bound a nonunit leading coefficient before allocating its exact power.
/// A unit or zero leading term imposes no exponent bound on a short jet.
fn fits_power(
    c: &BigRational,
    exponent: u64,
) -> bool {
    let bits = c.numer().bits().max(c.denom().bits());
    bits <= 1
        || bits.saturating_mul(exponent)
            <= (Limits::default().max_terms as u64).saturating_mul(u64::from(u64::BITS))
}

#[allow(
    clippy::arithmetic_side_effects,
    reason = "exponents multiply as arbitrary-precision rationals with nonzero denominators"
)]
fn power(
    base: Expr,
    exponent: BigRational,
) -> Option<Expr> {
    if let Expr::Atom(Atom::Rational(r)) = &base
        && exponent.is_integer()
        && let Some(n) = exponent.to_integer().to_i64()
        && n.unsigned_abs() <= 4000
    {
        let mut m = n.unsigned_abs();
        let degree = r.num.len().max(r.den.len()).saturating_sub(1);
        if degree.checked_mul(usize::try_from(m).ok()?)? > Limits::default().max_terms
            || !r.num.iter().chain(&r.den).all(|c| fits_power(c, m))
        {
            return None;
        }
        let one = RatFn::constant(BigRational::one());
        let mut value = one.clone();
        let mut square = r.clone();
        while m != 0 {
            crate::cancellation::checkpoint().ok()?;
            if m & 1 != 0 {
                value = value.mul(&square);
            }
            m >>= 1;
            if m != 0 {
                square = square.mul(&square);
            }
        }
        return Some(rational(if n < 0 {
            one.div(&value)?
        } else {
            value
        }));
    }
    if exponent.is_integer()
        && let Some(n) = exponent.to_integer().to_u32()
    {
        // Avoid n successive product closures for powers that remain
        // rank one. The analytic normalization of each atom is preserved.
        match &base {
            | Expr::Atom(Atom::Exp(g)) => {
                return Some(Expr::Atom(Atom::Exp(g.mul(&RatFn::constant(exponent)))));
            },
            | Expr::Atom(Atom::Power(g, q)) if g.series(1)?.first().is_some_and(One::is_one) => {
                return Some(Expr::Atom(Atom::Power(g.clone(), q * exponent)));
            },
            | Expr::Atom(Atom::Rational(r)) if r.series(1)?.first().is_some_and(One::is_one) => {
                return Some(Expr::Atom(Atom::Power(r.clone(), exponent)));
            },
            | _ => {},
        }
        if usize::try_from(n).ok()? > Limits::default().max_terms
            || !fits_power(base.series(1)?.first()?, u64::from(n))
        {
            return None;
        }
        return Some(Expr::Pow(Box::new(base), n));
    }
    let Expr::Atom(Atom::Rational(r)) = base else {
        return None;
    };
    Some(Expr::Atom(Atom::Power(r, exponent)))
}

fn function(
    name: &str,
    g: RatFn,
) -> Option<Expr> {
    let polynomial = |f: RatFn| (f.den.len() == 1).then_some(f.num);
    let atom = match name {
        | "exp" => Atom::Exp(g),
        | "ln" => Atom::Log(g),
        | "sqrt" => Atom::Power(g, BigRational::new(BigInt::one(), BigInt::from(2))),
        | "sin" => Atom::Sin(polynomial(g)?),
        | "cos" => Atom::Cos(polynomial(g)?),
        | "sinh" => Atom::Sinh(polynomial(g)?),
        | "cosh" => Atom::Cosh(polynomial(g)?),
        | "atan" => Atom::Atan(g),
        | "atanh" => Atom::Atanh(g),
        | "asin" => Atom::Asin(g),
        | _ => return None,
    };
    atom.is_valid().then_some(Expr::Atom(atom))
}

impl Instruction {
    fn evaluate(
        self,
        mut args: Vec<Expr>,
    ) -> Option<Expr> {
        match self {
            | Self::Parameter => None,
            | Self::Literal(q) => Some(rational(RatFn::constant(q))),
            | Self::Variable => {
                Some(rational(RatFn::poly(vec![
                    BigRational::zero(),
                    BigRational::one(),
                ])))
            },
            | Self::Power(e) => power(args.pop()?, e),
            | Self::Function(name) => {
                let Expr::Atom(Atom::Rational(r)) = args.pop()? else {
                    return None;
                };
                function(&name, r)
            },
            | Self::Sum | Self::Product => {
                let sum = matches!(self, Self::Sum);
                if args
                    .iter()
                    .all(|arg| matches!(arg, Expr::Atom(Atom::Rational(_))))
                {
                    let start = if sum {
                        RatFn::zero()
                    } else {
                        RatFn::constant(BigRational::one())
                    };
                    let value = args.into_iter().try_fold(start, |acc, arg| {
                        let Expr::Atom(Atom::Rational(r)) = arg else {
                            return None;
                        };
                        Some(if sum {
                            acc.add(&r)
                        } else {
                            acc.mul(&r)
                        })
                    })?;
                    return Some(rational(value));
                }
                args.into_iter().reduce(|a, b| {
                    if sum {
                        Expr::Add(Box::new(a), Box::new(b))
                    } else {
                        Expr::Mul(Box::new(a), Box::new(b))
                    }
                })
            },
        }
    }
}

pub(super) struct Job {
    data: Snapshot,
    request: Request,
}

enum Request {
    Ode(NodeId),
    Recurrence(NodeId),
    Series(NodeId, usize, Vec<u32>),
    Zero,
}

pub(super) enum Answer {
    Ode(NodeId, hol::Operator),
    Recurrence(NodeId, Vec<(i64, Poly)>),
    Series(NodeId, Poly),
    Truth(bool),
}

impl Job {
    pub(super) fn read(
        graph: &mut Graph,
        node: NodeId,
        kind: Kind,
    ) -> Option<Self> {
        let args = graph.children(node).to_vec();
        let (f, x) = match (kind, args.as_slice()) {
            | (Kind::Ode | Kind::Zero, [f, x])
            | (Kind::Series | Kind::Recurrence, [f, x, _])
            | (Kind::Equal, [f, _, x]) => (*f, *x),
            | _ => return None,
        };
        let x = best(graph, x)?;
        let symbol = graph.as_symbol(x)?;
        let mut f = best(graph, f)?;
        let mut roots = vec![f];
        let request = match kind {
            | Kind::Ode => Request::Ode(x),
            | Kind::Recurrence => {
                let n = best(graph, *args.get(2)?)?;
                graph.as_symbol(n)?;
                Request::Recurrence(n)
            },
            | Kind::Series => {
                let k = best(graph, *args.get(2)?)?;
                let terms = usize::try_from(integer(graph, k)?).ok()?;
                if terms > Limits::default().max_terms.min(4_000) {
                    return None;
                }
                // Preserve the factored outer powers for truncated series.
                let mut powers = Vec::new();
                while graph.op(f) == core::POW
                    && let [base, exponent] = graph.children(f)
                    && let Some(n) = integer(graph, *exponent).and_then(|e| u32::try_from(e).ok())
                    && u64::from(n) > terms.max(16) as u64
                {
                    powers.push(n);
                    f = *base;
                }
                roots = vec![f];
                Request::Series(x, terms, powers)
            },
            | Kind::Zero => Request::Zero,
            | Kind::Equal => {
                roots.push(best(graph, *args.get(1)?)?);
                Request::Zero
            },
        };
        Some(Self {
            data: Snapshot::capture(graph, &roots, symbol, None)?,
            request,
        })
    }

    pub(super) fn compute(self) -> Option<Answer> {
        let mut expr = self.data.evaluate()?;
        let limits = Limits::default();
        match self.request {
            | Request::Ode(x) => Some(Answer::Ode(x, hol::annihilator(&expr, &limits)?)),
            | Request::Recurrence(n) => {
                Some(Answer::Recurrence(
                    n,
                    hol::recurrence(&hol::annihilator(&expr, &limits)?),
                ))
            },
            | Request::Series(x, k, powers) => {
                if k > 0 && !powers.is_empty() {
                    let combined = powers
                        .iter()
                        .fold(1_u64, |a, &n| a.saturating_mul(u64::from(n)));
                    if !fits_power(expr.series(1)?.first()?, combined) {
                        return None;
                    }
                }
                for exponent in powers.into_iter().rev() {
                    expr = Expr::Pow(Box::new(expr), exponent);
                }
                Some(Answer::Series(x, expr.series(k)?))
            },
            | Request::Zero => Some(Answer::Truth(hol::is_zero(&expr, &limits)?)),
        }
    }
}

fn integer(
    graph: &Graph,
    node: NodeId,
) -> Option<i64> {
    let r = exact_literal(graph, node)?;
    r.is_integer().then(|| r.to_integer().to_i64()).flatten()
}

impl PreparedWork for Job {
    fn run(self: Box<Self>) -> Box<dyn std::any::Any + Send> {
        Box::new(self.compute())
    }
}

impl Answer {
    pub(super) fn commit(
        self,
        graph: &mut Graph,
    ) -> Outcome {
        let result = match self {
            | Self::Ode(x, op) => {
                let items: Vec<_> = op.iter().map(|p| super::poly_term(graph, p, x)).collect();
                linalg::list(graph, &items)
            },
            | Self::Recurrence(n, op) => {
                let items: Vec<_> = op
                    .into_iter()
                    .map(|(shift, c)| {
                        let s = graph.num(Number::Int(BigInt::from(shift)));
                        let c = super::poly_term(graph, &c, n);
                        linalg::list(graph, &[s, c])
                    })
                    .collect();
                linalg::list(graph, &items)
            },
            | Self::Series(x, p) => super::poly_term(graph, &p, x),
            | Self::Truth(value) => graph.lit(Payload::Bool(value)),
        };
        Outcome::Equal(result)
    }
}
