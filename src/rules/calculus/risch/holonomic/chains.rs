//! Nonhomogeneous differential chains over rational pullbacks.
//!
//! The derivative of each non-polynomial atom is a rational combination
//! of the retained atoms and the constant monomial. Normalizing the
//! companion, e.g. 2 exp(-z²)/sqrt(pi), keeps the connection over Q(x).

use num_traits::One;

use super::Frac;
use super::Functions;
use super::Graph;
use super::Module;
use super::NodeId;
use super::Number;
use super::Q;
use super::builtin;
use super::core;
use super::linear_rde;
use super::product;

pub(super) const NAMES: [&str; 10] = [
    "ei",
    "si",
    "ci",
    "shi",
    "chi",
    "erf",
    "erfc",
    "erfi",
    "gamma_inc",
    "polylog",
];

impl Module {
    pub(super) fn chain(
        &mut self,
        graph: &mut Graph,
        f: Functions,
        node: NodeId,
        z: NodeId,
        argument: &Frac,
    ) -> Option<()> {
        let op = graph.op(node);
        let dz = argument.derivative()?;
        if op == f.ln {
            self.action.insert(node, vec![(None, dz.div(argument)?)]);
            return Some(());
        }
        let name = NAMES
            .into_iter()
            .find(|name| builtin(graph, name) == Some(op))?;
        let (target, coefficient) = match name {
            | "erf" | "erfi" | "erfc" => {
                let pi = graph.node(builtin(graph, "pi")?, &[]);
                let exponent = graph.num(Number::fraction(-1, 2)?);
                let scale = graph.node(core::POW, &[pi, exponent]);
                let two = graph.int(2);
                let square = graph.node(core::POW, &[z, two]);
                let slope = argument
                    .mul(&dz)?
                    .scale_poly(&[Q::from_integer(2.into())])?;
                let (phase, slope) = if name == "erfi" {
                    (square, slope)
                } else {
                    let minus = graph.int(-1);
                    (product(graph, &[minus, square]), slope.neg())
                };
                let gaussian = graph.node(builtin(graph, "exp")?, &[phase]);
                let companion = product(graph, &[two, scale, gaussian]);
                self.scalar(companion, slope);
                (
                    companion,
                    if name == "erfc" {
                        dz.neg()
                    } else {
                        dz
                    },
                )
            },
            | _ => {
                let function = builtin(
                    graph,
                    match name {
                        | "ei" => "exp",
                        | "si" => "sin",
                        | "ci" => "cos",
                        | "shi" => "sinh",
                        | "chi" => "cosh",
                        | _ => return None,
                    },
                )?;
                let companion = graph.node(function, &[z]);
                let coefficient = dz.div(argument)?;
                if function == f.exp {
                    self.scalar(companion, dz);
                } else {
                    let (u, v, rate) = if function == f.sin || function == f.cos {
                        (builtin(graph, "sin")?, builtin(graph, "cos")?, dz.neg())
                    } else {
                        (builtin(graph, "sinh")?, builtin(graph, "cosh")?, dz.clone())
                    };
                    let u = graph.node(u, &[z]);
                    let v = graph.node(v, &[z]);
                    self.pair(u, v, [[Frac::zero(), dz], [rate, Frac::zero()]]);
                }
                (companion, coefficient)
            },
        };
        self.action.insert(node, vec![(Some(target), coefficient)]);
        Some(())
    }

    /// Γ(s,z)' = -z' H, with H = z^(s-1) exp(-z). Keep this factor
    /// together; distributing fractional powers over products could
    /// change the branch.
    pub(super) fn upper_gamma(
        &mut self,
        graph: &mut Graph,
        node: NodeId,
        z: NodeId,
        argument: &Frac,
        shape: Q,
    ) -> Option<()> {
        let dz = argument.derivative()?;
        let power = shape - Q::one();
        let slope = dz
            .div(argument)?
            .scale_poly(std::slice::from_ref(&power))?
            .sub(&dz)?;
        let exponent = graph.num(Number::rat(power));
        let amplitude = graph.node(core::POW, &[z, exponent]);
        let minus = graph.int(-1);
        let phase = product(graph, &[minus, z]);
        let exponential = graph.node(builtin(graph, "exp")?, &[phase]);
        let h = product(graph, &[amplitude, exponential]);
        self.scalar(h, slope);
        self.action.insert(node, vec![(Some(h), dz.neg())]);
        Some(())
    }

    /// Li₁(z) = -log(1-z). Keep it as a polylogarithm in the basis so
    /// that all appearances with the same argument share the lower chain.
    pub(super) fn polylog(
        &mut self,
        graph: &mut Graph,
        node: NodeId,
        z: NodeId,
        argument: &Frac,
        depth: usize,
    ) -> Option<()> {
        if depth == 0 || depth >= linear_rde::MAX_ORBIT_DIMENSION {
            return None;
        }
        let op = graph.op(node);
        let dz = argument.derivative()?;
        let rate = dz.div(argument)?;
        let first = dz.div(&Frac::constant(Q::one()).sub(argument)?)?;
        let mut previous = None;
        for i in 1..=depth.checked_add(1)? {
            let order = graph.int(i64::try_from(i).ok()?);
            let atom = graph.node(op, &[order, z]);
            let coefficient = if i == 1 {
                first.clone()
            } else {
                rate.clone()
            };
            self.action.insert(atom, vec![(previous, coefficient)]);
            if let Some(lower) = previous {
                self.higher.insert(lower, atom);
            }
            if i == depth && node != atom {
                self.expansion
                    .insert(node, vec![(atom, Frac::constant(Q::one()))]);
            }
            previous = Some(atom);
        }
        Some(())
    }
}
