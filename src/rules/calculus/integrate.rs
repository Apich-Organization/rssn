//! Integration kernels.
//!
//! `integral(f, x)` asks for an antiderivative, `defint(f, x, a, b)` for a
//! definite integral. Three kernels answer them:
//!
//! * [`Antiderivative`] is a staged heuristic integrator: linearity, a table
//!   of standard forms with linear arguments, exact partial fractions for
//!   rational functions, powers of sines and cosines, substitution by
//!   "derivative divides", and integration by parts. The exact routes
//!   check their differential identities. The compatibility heuristic
//!   differentiates its candidate and rejects it if numerical samples
//!   disagree. For a result requiring exact evidence, use
//!   [`crate::api::Session::analyze_integral`].
//! * [`Definite`] evaluates antiderivatives at the bounds and recognizes
//!   classical definite integrals through exact formulas.
//! * [`Quadrature`] answers a definite integral numerically, with an error
//!   estimate, when a numeric result is wanted and no closed form was
//!   found — including over infinite intervals.

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::Signed;
use num_traits::Zero;

use crate::graph::Ball;
use crate::graph::Cx;
use crate::graph::Env;
use crate::graph::Graph;
use crate::graph::Kernel;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::OpFlags;
use crate::graph::OpId;
use crate::graph::Outcome;
use crate::graph::SymbolId;
use crate::graph::op::core;
use crate::kernels::integrate::gauss_kronrod_any;
use crate::rules::poly::apart::apart;
use crate::rules::poly::best;
use crate::rules::poly::ratio;
use crate::rules::poly::rational_function_in;
use crate::rules::poly::repr::Gens;
use crate::rules::poly::repr::Limits;
use crate::rules::poly::repr::Poly;
use crate::rules::poly::repr::from_term;
use crate::rules::poly::repr::to_term;
use crate::rules::poly::univariate::QPoly;

use super::diff::Differentiate;

#[path = "integrate_ext.rs"]
mod integrate_ext;

/// Operators the integrator builds results from.
#[derive(Copy, Clone, Debug)]
pub struct Functions {
    pub(crate) diff: OpId,
    pub(crate) exp: OpId,
    pub(crate) ln: OpId,
    pub(crate) sin: OpId,
    pub(crate) cos: OpId,
    pub(crate) tan: OpId,
    pub(crate) asin: OpId,
    pub(crate) acos: OpId,
    pub(crate) atan: OpId,
    pub(crate) sinh: OpId,
    pub(crate) cosh: OpId,
    pub(crate) tanh: OpId,
    pub(crate) sqrt: OpId,
}

const MAX_DEPTH: usize = 8;
/// How deeply substitutions may nest new integration variables.
const MAX_NESTING: usize = 4;

/// An antiderivative rule contributed by another rule set: given the
/// integrand and the variable, a candidate antiderivative (which the
/// integrator verifies like its own).
pub type TableFn = fn(&mut Cx<'_>, NodeId, NodeId) -> Option<NodeId>;

/// Operator attribute on `integral`: the antiderivative rules other rule
/// sets have taught the integrator (Gaussians and the error function,
/// for instance, belong to the special functions).
#[derive(Clone, Debug, Default)]
pub struct IntegralTable(pub Vec<TableFn>);

/// Additional rules for the exact residual after a differential tower
/// reduction. A contributed candidate is used only when its symbolic
/// derivative is established by the current graph context.
#[derive(Clone, Debug, Default)]
pub struct NormalizedSpecialTable(pub Vec<TableFn>);

pub(super) fn integrate_normalized_special(
    cx: &mut Cx<'_>,
    functions: Functions,
    residual: NodeId,
    x: NodeId,
) -> Option<NodeId> {
    super::special_registry::SpecialResidualRegistry::standard().resolve(cx, functions, residual, x)
}

/// The square root of a polynomial that is a perfect square with a
/// positive leading coefficient, by the schoolbook algorithm on the
/// polynomial's term order.
fn poly_sqrt(p: &Poly) -> Option<Poly> {
    let rational_sqrt = |c: &BigRational| -> Option<BigRational> {
        if c.numer().sign() == num_bigint::Sign::Minus {
            return None;
        }
        let (n, d) = (c.numer().sqrt(), c.denom().sqrt());
        (&n * &n == *c.numer() && &d * &d == *c.denom()).then(|| BigRational::new(n, d))
    };
    let (mono, coeff) = p.leading()?;
    if mono.iter().any(|&(_, e)| e % 2 != 0) {
        return None;
    }
    let half: Vec<(u32, u32)> = mono.iter().map(|&(g, e)| (g, e / 2)).collect();
    let lead_root = Poly::monomial(half, Number::rat(rational_sqrt(&coeff.to_rational()?)?));
    let twice_lead = lead_root.scale(&Number::from(2));
    let mut root = lead_root;
    for _ in 0..64 {
        let rest = p.sub(&root.mul(&root, 4096)?);
        let Some((m, c)) = rest.leading() else {
            return Some(root);
        };
        let (tm, tc) = twice_lead.leading()?;
        let mut exponents = Vec::new();
        for &(g, e) in m {
            let lower = tm.iter().find(|&&(h, _)| h == g).map_or(0, |&(_, f)| f);
            if e < lower {
                return None;
            }
            if e > lower {
                exponents.push((g, e - lower));
            }
        }
        if tm.iter().any(|&(g, _)| !m.iter().any(|&(h, _)| h == g)) {
            return None;
        }
        let term = Poly::monomial(exponents, c.mul(&tc.recip()?));
        root = root.add(&term);
    }
    None
}

/// One integration problem: the variable and the tools.
struct Integrator<'c, 'a> {
    cx: &'c mut Cx<'a>,
    f: Functions,
    x: NodeId,
    symbol: SymbolId,
    /// Remaining work: every attempt and every nested simplification
    /// spends one unit. The heuristic search is exponential in the worst
    /// case; a failed search must give up in bounded time and leave the
    /// integral to the numeric kernels.
    fuel: usize,
}

/// Work units an antiderivative search may spend.
const FUEL: usize = 1_200;

impl Integrator<'_, '_> {
    /// Spends one unit of work; `false` once the search is out of fuel.
    const fn spend(&mut self) -> bool {
        match self.fuel.checked_sub(1) {
            | Some(rest) => {
                self.fuel = rest;
                true
            },
            | None => false,
        }
    }

    fn depends(
        &self,
        node: NodeId,
    ) -> bool {
        self.cx
            .graph
            .depends_on(self.cx.graph.find(node), self.symbol)
    }

    fn int(
        &mut self,
        n: i64,
    ) -> NodeId {
        self.cx.graph.int(n)
    }

    fn frac(
        &mut self,
        p: i64,
        q: i64,
    ) -> NodeId {
        let value = Number::fraction(p, q).unwrap_or_else(|| Number::from(0));
        self.cx.graph.num(value)
    }

    fn add(
        &mut self,
        terms: &[NodeId],
    ) -> NodeId {
        match terms {
            | [] => self.int(0),
            | [only] => *only,
            | _ => self.cx.graph.node(core::ADD, terms),
        }
    }

    fn mul(
        &mut self,
        factors: &[NodeId],
    ) -> NodeId {
        match factors {
            | [] => self.int(1),
            | [only] => *only,
            | _ => self.cx.graph.node(core::MUL, factors),
        }
    }

    fn pow(
        &mut self,
        base: NodeId,
        exp: NodeId,
    ) -> NodeId {
        self.cx.graph.node(core::POW, &[base, exp])
    }

    fn inv(
        &mut self,
        node: NodeId,
    ) -> NodeId {
        let minus_one = self.int(-1);
        self.pow(node, minus_one)
    }

    fn div(
        &mut self,
        a: NodeId,
        b: NodeId,
    ) -> NodeId {
        let inverse = self.inv(b);
        self.mul(&[a, inverse])
    }

    fn neg(
        &mut self,
        node: NodeId,
    ) -> NodeId {
        let minus_one = self.int(-1);
        self.mul(&[minus_one, node])
    }

    fn call(
        &mut self,
        op: OpId,
        arg: NodeId,
    ) -> NodeId {
        self.cx.graph.node(op, &[arg])
    }

    fn number(
        &self,
        node: NodeId,
    ) -> Option<Number> {
        self.cx.graph.number_of(node).cloned()
    }

    fn derivative(
        &mut self,
        term: NodeId,
    ) -> NodeId {
        Differentiate { diff: self.f.diff }.derive(self.cx.graph, term, self.symbol, self.x)
    }

    /// If `u = a*x + b` with `a`, `b` free of `x` and `a` non-zero,
    /// returns `a`.
    fn linear(
        &mut self,
        u: NodeId,
    ) -> Option<NodeId> {
        if u == self.x {
            return Some(self.int(1));
        }
        let mut gens = Gens::default();
        let x = self.x;
        let gx = gens.index(self.cx.graph, x);
        let poly = from_term(self.cx.graph, &mut gens, u, Limits::default())?;
        if poly.degree_in(gx) != 1 {
            return None;
        }
        for g in poly.support() {
            if g != gx && gens.node(g).is_some_and(|n| self.depends(n)) {
                return None;
            }
        }
        let slope = poly.coefficients_in(gx).get(1)?.clone();
        Some(to_term(self.cx.graph, &gens, &slope))
    }

    /// An antiderivative of `f` with respect to the integrator's variable.
    fn integrate(
        &mut self,
        f: NodeId,
        depth: usize,
    ) -> Option<NodeId> {
        if depth > MAX_DEPTH || !self.spend() {
            return None;
        }
        if !self.depends(f) {
            let x = self.x;
            return Some(self.mul(&[f, x]));
        }
        let children = self.cx.graph.children(f).to_vec();
        let op = self.cx.graph.op(f);
        if op == core::ADD {
            let mut parts = Vec::with_capacity(children.len());
            for child in children {
                let Some(primitive) = self.integrate(child, depth) else {
                    // Integrating terms separately can lose cancellations
                    // in the differential tower, including the constants
                    // fixed by limited integration in a primitive layer.
                    return super::risch::integrate(self.cx, self.f, f, self.x);
                };
                parts.push(primitive);
            }
            return Some(self.add(&parts));
        }
        if op == core::MUL {
            let (constant, dependent): (Vec<NodeId>, Vec<NodeId>) =
                children.iter().partition(|&&c| !self.depends(c));
            if !constant.is_empty() {
                let rest = self.mul(&dependent);
                let inner = self.integrate(rest, depth)?;
                let mut factors = constant;
                factors.push(inner);
                return Some(self.mul(&factors));
            }
        }
        if let Some(found) = self.table(f) {
            return Some(found);
        }
        if let Some(found) = self.reciprocal_trig(f) {
            return Some(found);
        }
        let extensions = self
            .cx
            .graph
            .ops()
            .lookup("integral")
            .and_then(|op| self.cx.graph.ops().attr::<IntegralTable>(op))
            .map_or_default(|t| t.0.clone());
        for rule in extensions {
            if let Some(found) = rule(self.cx, f, self.x) {
                return Some(found);
            }
        }
        if let Some(found) = self.exponential_times_trig(f) {
            return Some(found);
        }
        if let Some(found) = self.rational(f) {
            return Some(found);
        }
        if let Some(found) = self.rational_parametric(f) {
            return Some(found);
        }
        if let Some(found) = self.biquadratic(f) {
            return Some(found);
        }
        if let Some(found) = self.distribute(f, depth) {
            return Some(found);
        }
        if let Some(found) = self.trig_powers(f, depth) {
            return Some(found);
        }
        if let Some(found) = self.trig_product(f, depth) {
            return Some(found);
        }
        if let Some(found) = self.substitution(f, depth) {
            return Some(found);
        }
        if let Some(found) = self.radicand_monomial_denominator(f, depth) {
            return Some(found);
        }
        if let Some(found) = self.perfect_power_radicand(f, depth) {
            return Some(found);
        }
        if let Some(found) = self.linear_trig_quotient(f) {
            return Some(found);
        }
        if let Some(found) = self.atan_inverse_substitution(f) {
            return Some(found);
        }
        if let Some(found) = self.quadratic_radical_power(f) {
            return Some(found);
        }
        if let Some(found) = self.quadratic_radical(f) {
            return Some(found);
        }
        if let Some(found) = self.parametric_quadratic_radical(f) {
            return Some(found);
        }
        if let Some(found) = self.cubic_elliptic_integral(f) {
            return Some(found);
        }
        if let Some(found) = self.secant_power(f, depth) {
            return Some(found);
        }
        if let Some(found) = self.fractional_power_substitution(f) {
            return Some(found);
        }
        if let Some(found) = self.hyperbolic_as_exponentials(f, depth) {
            return Some(found);
        }
        if let Some(found) = self.exp_substitution(f) {
            return Some(found);
        }
        if let Some(found) = super::risch::integrate(self.cx, self.f, f, self.x) {
            return Some(found);
        }
        if let Some(found) = self.risch_norman(f) {
            return Some(found);
        }
        if let Some(found) = self.even_trig_tangent(f) {
            return Some(found);
        }
        if let Some(found) = self.weierstrass(f) {
            return Some(found);
        }
        if let Some(found) = self.by_parts(f, depth) {
            return Some(found);
        }
        self.log_substitution(f)
    }

    fn inv_trig_square(
        &mut self,
        base: NodeId,
        exp: NodeId,
    ) -> Option<NodeId> {
        let two_n = self.number(exp).and_then(|n| n.to_i64())?;
        if two_n != 2 {
            return None;
        }
        let op = self.cx.graph.op(base);
        let &[u] = self.cx.graph.children(base) else {
            return None;
        };
        let a = self.linear(u)?;
        let fs = self.f;
        let (is_asin, is_acos) = (op == fs.asin, op == fs.acos);
        if !is_asin && !is_acos {
            return None;
        }
        let one = self.int(1);
        let two = self.int(2);
        let minus_two = self.int(-2);
        let half = self.frac(1, 2);
        let u2 = self.pow(u, two);
        let neg_u2 = self.neg(u2);
        let one_minus_u2 = self.add(&[one, neg_u2]);
        let rad = self.pow(one_minus_u2, half);
        let f_sq = self.pow(base, two);
        let t1 = self.mul(&[u, f_sq]);
        let sign_rad = if is_asin { two } else { minus_two };
        let t2 = self.mul(&[sign_rad, rad, base]);
        let t3 = self.mul(&[minus_two, u]);
        let sum = self.add(&[t1, t2, t3]);
        Some(self.div(sum, a))
    }

    /// Standard forms whose argument is linear in the variable.
    fn table(
        &mut self,
        f: NodeId,
    ) -> Option<NodeId> {
        let x = self.x;
        if f == x {
            let two = self.int(2);
            let half = self.frac(1, 2);
            let square = self.pow(x, two);
            return Some(self.mul(&[half, square]));
        }
        let op = self.cx.graph.op(f);
        let children = self.cx.graph.children(f).to_vec();
        if let (true, &[base, exp]) = (op == core::POW, children.as_slice()) {
            if !self.depends(exp) {
                if let Some(a) = self.linear(base) {
                    // (a*x + b)^n
                    if self.number(exp).is_some_and(|n| n == Number::from(-1)) {
                        let log = self.call(self.f.ln, base);
                        return Some(self.div(log, a));
                    }
                    let one = self.int(1);
                    let next = self.add(&[exp, one]);
                    let raised = self.pow(base, next);
                    let scale = self.mul(&[next, a]);
                    return Some(self.div(raised, scale));
                }
                return self
                    .trig_square(base, exp)
                    .or_else(|| self.inv_trig_square(base, exp));
            }
            if !self.depends(base) {
                // c^(a*x + b) = c^u / (a * ln c)
                let a = self.linear(exp)?;
                let log = self.call(self.f.ln, base);
                let scale = self.mul(&[a, log]);
                return Some(self.div(f, scale));
            }
            return None;
        }
        let &[u] = children.as_slice() else {
            return None;
        };
        let a = self.linear(u)?;
        let fs = self.f;
        let antiderivative = if op == fs.exp {
            f
        } else if op == fs.sin {
            let c = self.call(fs.cos, u);
            self.neg(c)
        } else if op == fs.cos {
            self.call(fs.sin, u)
        } else if op == fs.tan {
            let c = self.call(fs.cos, u);
            let log = self.call(fs.ln, c);
            self.neg(log)
        } else if op == fs.sinh {
            self.call(fs.cosh, u)
        } else if op == fs.cosh {
            self.call(fs.sinh, u)
        } else if op == fs.tanh {
            let c = self.call(fs.cosh, u);
            self.call(fs.ln, c)
        } else if op == fs.ln {
            // u*ln(u) - u
            let product = self.mul(&[u, f]);
            let minus_u = self.neg(u);
            self.add(&[product, minus_u])
        } else if op == fs.atan {
            // u*atan(u) - ln(1 + u^2)/2
            let two = self.int(2);
            let one = self.int(1);
            let square = self.pow(u, two);
            let sum = self.add(&[one, square]);
            let log = self.call(fs.ln, sum);
            let minus_half = self.frac(-1, 2);
            let tail = self.mul(&[minus_half, log]);
            let head = self.mul(&[u, f]);
            self.add(&[head, tail])
        } else if op == fs.asin || op == fs.acos {
            // u*asin(u) + sqrt(1 - u^2),  u*acos(u) - sqrt(1 - u^2)
            let two = self.int(2);
            let one = self.int(1);
            let square = self.pow(u, two);
            let minus_square = self.neg(square);
            let radicand = self.add(&[one, minus_square]);
            let half = self.frac(1, 2);
            let root = self.pow(radicand, half);
            let tail = if op == fs.asin {
                root
            } else {
                self.neg(root)
            };
            let head = self.mul(&[u, f]);
            self.add(&[head, tail])
        } else if Some(op) == self.cx.graph.ops().lookup("acot") {
            // u*acot(u) + ln(1 + u^2)/2
            let two = self.int(2);
            let one = self.int(1);
            let square = self.pow(u, two);
            let sum = self.add(&[one, square]);
            let log = self.call(fs.ln, sum);
            let half = self.frac(1, 2);
            let tail = self.mul(&[half, log]);
            let head = self.mul(&[u, f]);
            self.add(&[head, tail])
        } else if Some(op) == self.cx.graph.ops().lookup("asec") {
            // u*asec(u) - ln(u + sqrt(u^2 - 1))
            let two = self.int(2);
            let minus_one = self.int(-1);
            let square = self.pow(u, two);
            let inner = self.add(&[square, minus_one]);
            let root = self.call(fs.sqrt, inner);
            let sum = self.add(&[u, root]);
            let log = self.call(fs.ln, sum);
            let neg_log = self.neg(log);
            let head = self.mul(&[u, f]);
            self.add(&[head, neg_log])
        } else if Some(op) == self.cx.graph.ops().lookup("acsc") {
            // u*acsc(u) + ln(u + sqrt(u^2 - 1))
            let two = self.int(2);
            let minus_one = self.int(-1);
            let square = self.pow(u, two);
            let inner = self.add(&[square, minus_one]);
            let root = self.call(fs.sqrt, inner);
            let sum = self.add(&[u, root]);
            let log = self.call(fs.ln, sum);
            let head = self.mul(&[u, f]);
            self.add(&[head, log])
        } else if Some(op) == self.cx.graph.ops().lookup("abs") {
            // u |u| / 2
            let product = self.mul(&[u, f]);
            let half = self.frac(1, 2);
            self.mul(&[half, product])
        } else if op == fs.sqrt {
            // (2/3) u^(3/2)
            let exponent = self.frac(3, 2);
            let raised = self.pow(u, exponent);
            let scale = self.frac(2, 3);
            self.mul(&[scale, raised])
        } else {
            return None;
        };
        Some(self.div(antiderivative, a))
    }

    /// `sin(u)^±2`, `cos(u)^±2`, `tan(u)^2` with linear `u`.
    fn trig_square(
        &mut self,
        base: NodeId,
        exp: NodeId,
    ) -> Option<NodeId> {
        let power = self.number(exp)?.to_i64()?;
        let &[u] = self.cx.graph.children(base) else {
            return None;
        };
        let op = self.cx.graph.op(base);
        let a = self.linear(u)?;
        let fs = self.f;
        let result = match power {
            | 2 if op == fs.sin || op == fs.cos => {
                // u/2 ∓ sin(2u)/4
                let two = self.int(2);
                let double = self.mul(&[two, u]);
                let s = self.call(fs.sin, double);
                let quarter = self.frac(if op == fs.sin { -1 } else { 1 }, 4);
                let tail = self.mul(&[quarter, s]);
                let half = self.frac(1, 2);
                let head = self.mul(&[half, u]);
                self.add(&[head, tail])
            },
            | 2 if op == fs.tan => {
                let minus_u = self.neg(u);
                self.add(&[base, minus_u])
            },
            | -2 if op == fs.cos => self.call(fs.tan, u),
            | -2 if op == fs.sin => {
                // -cos(u)/sin(u)
                let c = self.call(fs.cos, u);
                let quotient = self.div(c, base);
                self.neg(quotient)
            },
            | _ => return None,
        };
        Some(self.div(result, a))
    }

    /// `exp(u) * sin(v)` and `exp(u) * cos(v)` with linear `u`, `v`.
    #[allow(
        clippy::tuple_array_conversions,
        reason = "intentional lint suppression"
    )] // false positive: the tuple is a destructuring of separate values, not a conversion
    fn exponential_times_trig(
        &mut self,
        f: NodeId,
    ) -> Option<NodeId> {
        if self.cx.graph.op(f) != core::MUL {
            return None;
        }
        let &[p, q] = self.cx.graph.children(f) else {
            return None;
        };
        let fs = self.f;
        let op_of = |graph: &Graph, n: NodeId| graph.op(n);
        let (e, t) = if op_of(self.cx.graph, p) == fs.exp {
            (p, q)
        } else {
            (q, p)
        };
        let trig = op_of(self.cx.graph, t);
        if op_of(self.cx.graph, e) != fs.exp || (trig != fs.sin && trig != fs.cos) {
            return None;
        }
        let (&[u], &[v]) = (self.cx.graph.children(e), self.cx.graph.children(t)) else {
            return None;
        };
        let (a, b) = (self.linear(u)?, self.linear(v)?);
        let (s, c) = (self.call(fs.sin, v), self.call(fs.cos, v));
        // e^u (a sin v - b cos v)/(a^2 + b^2),  e^u (a cos v + b sin v)/(a^2 + b^2)
        let bracket = if trig == fs.sin {
            let first = self.mul(&[a, s]);
            let second = self.mul(&[b, c]);
            let second = self.neg(second);
            self.add(&[first, second])
        } else {
            let first = self.mul(&[a, c]);
            let second = self.mul(&[b, s]);
            self.add(&[first, second])
        };
        let two = self.int(2);
        let (a2, b2) = (self.pow(a, two), self.pow(b, two));
        let norm = self.add(&[a2, b2]);
        let numerator = self.mul(&[e, bracket]);
        Some(self.div(numerator, norm))
    }

    /// The term for a polynomial in `x` with rational coefficients.
    fn polynomial(
        &mut self,
        coefficients: &[BigRational],
    ) -> NodeId {
        let mut gens = Gens::default();
        let x = self.x;
        let gx = gens.index(self.cx.graph, x);
        let numbers: Vec<Number> = coefficients.iter().cloned().map(Number::rat).collect();
        to_term(self.cx.graph, &gens, &Poly::from_univariate(gx, &numbers))
    }

    fn rat(
        &mut self,
        value: BigRational,
    ) -> NodeId {
        self.cx.graph.num(Number::rat(value))
    }

    /// Rational functions of `x` over the rationals, by partial fractions.
    fn rational(
        &mut self,
        f: NodeId,
    ) -> Option<NodeId> {
        let mut gens = Gens::default();
        let x = self.x;
        let gx = gens.index(self.cx.graph, x);
        let fraction = ratio(self.cx.graph, &mut gens, f, Limits::default())?;
        if gens.len() != 1 {
            return None;
        }
        let as_q = |p: &Poly| -> Option<QPoly> {
            let mut q: QPoly = p
                .univariate_in(gx)?
                .iter()
                .map(Number::to_rational)
                .collect::<Option<_>>()?;
            while q.last().is_some_and(Zero::is_zero) {
                q.pop();
            }
            Some(q)
        };
        let (numer, denom) = (as_q(&fraction.numer)?, as_q(&fraction.denom)?);
        if denom.len() < 2 {
            // A polynomial, (x^2 - 1)^2 say: integrate its coefficients.
            let scale = denom.first()?.clone();
            if scale.is_zero() || numer.len() < 2 {
                return None;
            }
            let integrated: QPoly =
                std::iter::once(BigRational::zero())
                    .chain(numer.iter().enumerate().map(|(k, c)| {
                        c / (&scale * BigRational::from_integer(BigInt::from(k + 1)))
                    }))
                    .collect();
            return Some(self.polynomial(&integrated));
        }
        let parts = apart(&numer, &denom)?;
        let mut pieces = Vec::new();
        if !parts.quotient.is_empty() {
            let integrated: QPoly = std::iter::once(BigRational::zero())
                .chain(
                    parts
                        .quotient
                        .iter()
                        .enumerate()
                        .map(|(k, c)| c / BigRational::from_integer(BigInt::from(k + 1))),
                )
                .collect();
            pieces.push(self.polynomial(&integrated));
        }
        for piece in &parts.pieces {
            let base = self.polynomial(&piece.factor);
            pieces.push(self.partial_fraction(
                &piece.factor,
                base,
                piece.power,
                &piece.numerator,
            )?);
        }
        Some(self.add(&pieces))
    }

    /// `(N / (c x^m))^q` rewritten as `N^q c^(-q) x^(-m q)` (for `x > 0`;
    /// the result is verified like every other): radicands such as
    /// `a - 1/x²` hide a substitution behind a monomial denominator.
    fn radicand_monomial_denominator(
        &mut self,
        f: NodeId,
        depth: usize,
    ) -> Option<NodeId> {
        let x = self.x;
        let mut changed = false;
        let mut rewritten = f;
        let mut stack = vec![f];
        let mut seen = Vec::new();
        while let Some(node) = stack.pop() {
            if seen.contains(&node) {
                continue;
            }
            seen.push(node);
            stack.extend_from_slice(self.cx.graph.children(node));
            let (true, &[base, exponent]) = (
                self.cx.graph.op(node) == core::POW,
                self.cx.graph.children(node),
            ) else {
                continue;
            };
            let Some(q) = self.number(exponent).and_then(|n| n.to_rational()) else {
                continue;
            };
            if q.is_integer() || self.cx.graph.op(base) != core::ADD || !self.depends(base) {
                continue;
            }
            let mut gens = Gens::default();
            let gx = gens.index(self.cx.graph, x);
            let Some(fraction) = ratio(self.cx.graph, &mut gens, base, Limits::default()) else {
                continue;
            };
            let Some((mono, coeff)) = fraction
                .denom
                .leading()
                .map(|(m, c)| (m.clone(), c.clone()))
            else {
                continue;
            };
            if fraction.denom.len() != 1 || mono.iter().any(|&(g, _)| g != gx) {
                continue;
            }
            let m = mono.iter().find(|&&(g, _)| g == gx).map_or(0, |&(_, e)| e);
            if m == 0 {
                continue;
            }
            let numer = to_term(self.cx.graph, &gens, &fraction.numer);
            let c = self.cx.graph.num(coeff);
            let minus_q = self.cx.graph.num(Number::rat(-&q));
            let x_power = self.cx.graph.num(Number::rat(
                -(q * BigRational::from_integer(BigInt::from(m))),
            ));
            let n_q = self.pow(numer, exponent);
            let c_q = self.pow(c, minus_q);
            let x_q = self.pow(x, x_power);
            let replacement = self.mul(&[n_q, c_q, x_q]);
            rewritten = self.cx.graph.replace_subterm(rewritten, node, replacement);
            changed = true;
        }
        if !changed {
            return None;
        }
        let rewritten = self.cx.simplify(rewritten);
        self.integrate(rewritten, depth + 1)
    }

    /// Rational functions whose coefficients involve parameters, with a
    /// denominator of degree one or two in `x`: long division, then a
    /// logarithm for a linear denominator, and completing the square for
    /// a quadratic one (`atan` or a logarithm by the sign of the
    /// discriminant, decided exactly when it is a number and at generic
    /// parameter values otherwise).
    fn rational_parametric(
        &mut self,
        f: NodeId,
    ) -> Option<NodeId> {
        let mut gens = Gens::default();
        let x = self.x;
        let gx = gens.index(self.cx.graph, x);
        let fraction = ratio(self.cx.graph, &mut gens, f, Limits::default())?;
        for g in fraction
            .numer
            .support()
            .into_iter()
            .chain(fraction.denom.support())
        {
            if g != gx && gens.node(g).is_some_and(|n| self.depends(n)) {
                return None;
            }
        }
        let terms_of = |this: &mut Self, p: &Poly| -> Vec<NodeId> {
            let mut c = p.coefficients_in(gx);
            while c.last().is_some_and(Poly::is_zero) {
                c.pop();
            }
            c.iter().map(|q| to_term(this.cx.graph, &gens, q)).collect()
        };
        let mut numer = terms_of(self, &fraction.numer);
        let denom = terms_of(self, &fraction.denom);
        // √Δ as a polynomial when the discriminant is a perfect square (the
        // forms below are invariant under the sign of the root).
        let exact_root = {
            let mut c = fraction.denom.coefficients_in(gx);
            while c.last().is_some_and(Poly::is_zero) {
                c.pop();
            }
            match c.as_slice() {
                | [c0, b, a] => {
                    (|| {
                        let four_ac = a.mul(c0, 4096)?.scale(&Number::from(4));
                        let delta = four_ac.sub(&b.mul(b, 4096)?);
                        if let Some(r) = poly_sqrt(&delta) {
                            return Some((1, to_term(self.cx.graph, &gens, &r)));
                        }
                        if let Some(r) = poly_sqrt(&delta.neg()) {
                            return Some((-1, to_term(self.cx.graph, &gens, &r)));
                        }
                        let (_, lead_coeff) = delta.leading()?;
                        let lc = lead_coeff.to_rational()?;
                        if lc.is_zero() {
                            return None;
                        }
                        let normalized = delta.scale(&Number::rat(lc.recip()));
                        let r = poly_sqrt(&normalized)?;
                        let sign = if lc.numer().sign() == num_bigint::Sign::Minus {
                            -1
                        } else {
                            1
                        };
                        let abs_lc = if sign < 0 { -lc } else { lc };
                        let c_node = self.cx.graph.num(Number::rat(abs_lc));
                        let sqrt_c = self.call(self.f.sqrt, c_node);
                        let r_term = to_term(self.cx.graph, &gens, &r);
                        Some((sign, self.mul(&[sqrt_c, r_term])))
                    })()
                },
                | _ => None,
            }
        };
        if !(2..=3).contains(&denom.len()) || numer.is_empty() {
            return None;
        }
        // Long division by the denominator over the field of expressions.
        let lead = *denom.last()?;
        let mut quotient = vec![self.int(0); numer.len().saturating_sub(denom.len() - 1).max(1)];
        while numer.len() >= denom.len() {
            let shift = numer.len() - denom.len();
            let top = *numer.last()?;
            let c = self.div(top, lead);
            let c = self.cx.simplify(c);
            quotient[shift] = c;
            for (i, &d) in denom.iter().enumerate() {
                let product = self.mul(&[c, d]);
                let difference = {
                    let negated = self.neg(product);
                    self.add(&[numer[shift + i], negated])
                };
                numer[shift + i] = self.cx.simplify(difference);
            }
            numer.pop();
        }
        while numer.last().is_some_and(|&c| self.cx.is_zero(c)) {
            numer.pop();
        }
        let mut pieces = Vec::new();
        for (k, &c) in quotient.iter().enumerate() {
            if self.cx.is_zero(c) {
                continue;
            }
            let e = self.int(i64::try_from(k + 1).ok()?);
            let power = self.pow(x, e);
            let scale = self.frac(1, i64::try_from(k + 1).ok()?);
            pieces.push(self.mul(&[scale, c, power]));
        }
        let ln = self.f.ln;
        let denominator = {
            let mut terms = Vec::new();
            for (k, &c) in denom.iter().enumerate() {
                let e = self.int(i64::try_from(k).ok()?);
                let power = self.pow(x, e);
                terms.push(self.mul(&[c, power]));
            }
            self.add(&terms)
        };
        match (denom.as_slice(), numer.as_slice()) {
            | (_, []) => {},
            | (&[_, a], &[r]) => {
                // ∫ r / (a x + b) = r/a ln(a x + b)
                let log = self.call(ln, denominator);
                let scale = self.div(r, a);
                pieces.push(self.mul(&[scale, log]));
            },
            | (&[c, b, a], numer) => {
                let q = *numer.first()?;
                let p = numer.get(1).copied().unwrap_or_else(|| self.int(0));
                // (p x + q)/(a x² + b x + c) = p/(2a) D'/D + (q - p b/(2a))/D
                let two = self.int(2);
                let two_a = self.mul(&[two, a]);
                let half_slope = self.div(p, two_a);
                let log = self.call(ln, denominator);
                pieces.push(self.mul(&[half_slope, log]));
                let pb = self.mul(&[half_slope, b]);
                let neg_pb = self.neg(pb);
                let rest = self.add(&[q, neg_pb]);
                let rest = self.cx.simplify(rest);
                if !self.cx.is_zero(rest) {
                    let four = self.int(4);
                    let four_ac = self.mul(&[four, a, c]);
                    let b_sq = self.pow(b, two);
                    let neg_b_sq = self.neg(b_sq);
                    let delta = self.add(&[four_ac, neg_b_sq]);
                    let delta = self.cx.simplify(delta);
                    let sign = match exact_root {
                        | Some((sign, _)) => sign,
                        | None => self.sign_of(delta).unwrap_or(1),
                    };
                    let slope = self.mul(&[two_a, x]);
                    let linear = self.add(&[slope, b]);
                    let half = self.frac(1, 2);
                    let piece = match sign {
                        | 1 => {
                            // 2/√Δ atan((2ax + b)/√Δ)
                            let root = match exact_root {
                                | Some((_, r)) => r,
                                | None => self.pow(delta, half),
                            };
                            let argument = self.div(linear, root);
                            let atan = self.call(self.f.atan, argument);
                            let factor = self.div(two, root);
                            self.mul(&[factor, atan])
                        },
                        | -1 => {
                            // 1/√(-Δ) ln((2ax + b - √(-Δ))/(2ax + b + √(-Δ)))
                            let minus_delta = self.neg(delta);
                            let root = match exact_root {
                                | Some((_, r)) => r,
                                | None => self.pow(minus_delta, half),
                            };
                            let neg_root = self.neg(root);
                            let low = self.add(&[linear, neg_root]);
                            let high = self.add(&[linear, root]);
                            let quotient = self.div(low, high);
                            let log = self.call(ln, quotient);
                            self.div(log, root)
                        },
                        | _ => {
                            // A perfect square: -2/(2ax + b)
                            let minus_two = self.int(-2);
                            self.div(minus_two, linear)
                        },
                    };
                    pieces.push(self.mul(&[rest, piece]));
                }
            },
            | _ => return None,
        }
        Some(self.add(&pieces))
    }

    /// The sign of a term free of `x`: exact for a number, otherwise at a
    /// few generic parameter values (which must agree).
    fn sign_of(
        &self,
        t: NodeId,
    ) -> Option<i32> {
        if let Some(n) = self.number(t) {
            return Some(if n.is_zero() {
                0
            } else if n.is_negative() {
                -1
            } else {
                1
            });
        }
        let symbols = self.cx.graph.free_symbols(self.cx.graph.find(t)).to_vec();
        let mut seen = None;
        for shift in [0.0, 0.37, 1.9] {
            let mut env = crate::graph::Env::numeric(0.0);
            for (i, &s) in symbols.iter().enumerate() {
                let facts = self.cx.graph.assumption(s);
                let base = 0.7 + 0.31 * f64::from(u32::try_from(i).unwrap_or(0)) + shift;
                let value = if facts.has(crate::graph::Facts::NONPOSITIVE) {
                    -base
                } else {
                    base
                };
                env.bind(s, value);
            }
            let v = self.cx.graph.eval(t, &env)?;
            let sign = if v.abs() < 1e-12 {
                0
            } else if v < 0.0 {
                -1
            } else {
                1
            };
            if seen.is_some_and(|s| s != sign) {
                return None;
            }
            seen = Some(sign);
        }
        seen
    }

    /// `∫ numerator / factor^power dx` for a linear or irreducible
    /// quadratic `factor`.
    fn partial_fraction(
        &mut self,
        factor: &[BigRational],
        base: NodeId,
        power: u32,
        numerator: &[BigRational],
    ) -> Option<NodeId> {
        let fs = self.f;
        match (factor, numerator) {
            | ([_, c1], [a]) => {
                if power == 1 {
                    let log = self.call(fs.ln, base);
                    let scale = self.rat(a / c1);
                    Some(self.mul(&[scale, log]))
                } else {
                    let exponent = 1 - i64::from(power);
                    let e = self.int(exponent);
                    let raised = self.pow(base, e);
                    let scale =
                        self.rat(a / (c1 * BigRational::from_integer(BigInt::from(exponent))));
                    Some(self.mul(&[scale, raised]))
                }
            },
            | ([c, b, a], _) if power == 1 => {
                // (B x + C)/(a x^2 + b x + c)
                let big_c = numerator.first().cloned().unwrap_or_else(BigRational::zero);
                let big_b = numerator.get(1).cloned().unwrap_or_else(BigRational::zero);
                let two = BigRational::from_integer(BigInt::from(2));
                let four = BigRational::from_integer(BigInt::from(4));
                let mut pieces = Vec::new();
                let log_scale = &big_b / (&two * a);
                if !log_scale.is_zero() {
                    let log = self.call(fs.ln, base);
                    let scale = self.rat(log_scale.clone());
                    pieces.push(self.mul(&[scale, log]));
                }
                let rest = &big_c - &log_scale * b;
                if !rest.is_zero() {
                    let discriminant = &four * a * c - b * b;
                    if !discriminant.is_positive() {
                        return None;
                    }
                    let d = self.rat(discriminant);
                    let half = self.frac(1, 2);
                    let root = self.pow(d, half);
                    let linear = self.polynomial(&[b.clone(), &two * a]);
                    let argument = self.div(linear, root);
                    let arc = self.call(fs.atan, argument);
                    let scale = self.rat(&rest * &two);
                    let scaled = self.mul(&[scale, arc]);
                    pieces.push(self.div(scaled, root));
                }
                Some(self.add(&pieces))
            },
            | ([c, b, a], _) => {
                // (B x + C)/q^n, n >= 2: B/(2a) q'/q^n plus the rest times
                // I_n = ∫ dx/q^n, reduced to I_1 by
                // I_n = (2a x + b)/((n-1) Δ q^(n-1)) + 2(2n-3) a/((n-1) Δ) I_(n-1).
                let big_c = numerator.first().cloned().unwrap_or_else(BigRational::zero);
                let big_b = numerator.get(1).cloned().unwrap_or_else(BigRational::zero);
                let two = BigRational::from_integer(BigInt::from(2));
                let four = BigRational::from_integer(BigInt::from(4));
                let discriminant = &four * a * c - b * b;
                if !discriminant.is_positive() {
                    return None;
                }
                let mut pieces = Vec::new();
                let derivative_scale = &big_b / (&two * a);
                if !derivative_scale.is_zero() {
                    let exponent = 1 - i64::from(power);
                    let e = self.int(exponent);
                    let raised = self.pow(base, e);
                    let scale = self
                        .rat(&derivative_scale / BigRational::from_integer(BigInt::from(exponent)));
                    pieces.push(self.mul(&[scale, raised]));
                }
                let rest = &big_c - &derivative_scale * b;
                if !rest.is_zero() {
                    // Coefficients of I_n as (rational term, multiple of I_1).
                    let linear = self.polynomial(&[b.clone(), &two * a]);
                    let mut weight = rest;
                    let mut n = power;
                    while n >= 2 {
                        let n_minus_1 = BigRational::from_integer(BigInt::from(n - 1));
                        let e = self.int(-i64::from(n - 1));
                        let raised = self.pow(base, e);
                        let scale = self.rat(&weight / (&n_minus_1 * &discriminant));
                        pieces.push(self.mul(&[scale, linear, raised]));
                        let factor = &two
                            * BigRational::from_integer(BigInt::from(2 * i64::from(n) - 3))
                            * a
                            / (&n_minus_1 * &discriminant);
                        weight *= factor;
                        n -= 1;
                    }
                    let d = self.rat(discriminant);
                    let half = self.frac(1, 2);
                    let root = self.pow(d, half);
                    let argument = self.div(linear, root);
                    let arc = self.call(fs.atan, argument);
                    let scale = self.rat(&weight * &two);
                    let scaled = self.mul(&[scale, arc]);
                    pieces.push(self.div(scaled, root));
                }
                Some(self.add(&pieces))
            },
            | _ => None,
        }
    }

    /// `sin(u)^m * cos(u)^n` with non-negative integers `m`, `n` and
    /// linear `u`.
    fn trig_powers(
        &mut self,
        f: NodeId,
        depth: usize,
    ) -> Option<NodeId> {
        let fs = self.f;
        let factors: Vec<NodeId> = if self.cx.graph.op(f) == core::MUL {
            self.cx.graph.children(f).to_vec()
        } else {
            vec![f]
        };
        let (mut m, mut n, mut argument) = (0_u32, 0_u32, None);
        for factor in factors {
            let (base, power) = match *self.cx.graph.children(factor) {
                | [base, exp] if self.cx.graph.op(factor) == core::POW => {
                    (base, u32::try_from(self.number(exp)?.to_i64()?).ok()?)
                },
                | _ => (factor, 1),
            };
            let op = self.cx.graph.op(base);
            let &[u] = self.cx.graph.children(base) else {
                return None;
            };
            if argument.is_some_and(|a| a != u) {
                return None;
            }
            argument = Some(u);
            if op == fs.sin {
                m += power;
            } else if op == fs.cos {
                n += power;
            } else {
                return None;
            }
        }
        let u = argument?;
        let a = self.linear(u)?;
        if m + n < 2 {
            return None;
        }
        let (s, c) = (self.call(fs.sin, u), self.call(fs.cos, u));
        let fresh = self.cx.graph.interner_mut().fresh_symbol("t");
        let t = self.cx.graph.symbol_node(fresh);
        let (one, two) = (self.int(1), self.int(2));
        if m % 2 == 1 || n % 2 == 1 {
            // An odd power: substitute the other function.
            //   m odd: t = cos u, integrand -(1 - t^2)^((m-1)/2) t^n / a
            //   n odd: t = sin u, integrand  (1 - t^2)^((n-1)/2) t^m / a
            let (odd, other, target, sign) = if m % 2 == 1 {
                (m, n, c, -1)
            } else {
                (n, m, s, 1)
            };
            let t2 = self.pow(t, two);
            let minus_t2 = self.neg(t2);
            let bracket = self.add(&[one, minus_t2]);
            let half_power = self.int(i64::from((odd - 1) / 2));
            let other_power = self.int(i64::from(other));
            let first = self.pow(bracket, half_power);
            let second = self.pow(t, other_power);
            let integrand = self.mul(&[first, second]);
            let expanded = self.expand(integrand)?;
            let inner = self.in_variable(t, fresh, expanded, depth + 1)?;
            let back = self.cx.graph.substitute(inner, t, target);
            let sign = self.int(sign);
            let scaled = self.mul(&[sign, back]);
            return Some(self.div(scaled, a));
        }
        // Both even: halve the angle with
        //   sin^2 = (1 - cos 2u)/2,  cos^2 = (1 + cos 2u)/2.
        let double = self.mul(&[two, u]);
        let cos_double = self.call(fs.cos, double);
        let half = self.frac(1, 2);
        let minus_cos = self.neg(cos_double);
        let sin_square = {
            let sum = self.add(&[one, minus_cos]);
            self.mul(&[half, sum])
        };
        let cos_square = {
            let sum = self.add(&[one, cos_double]);
            self.mul(&[half, sum])
        };
        let (mp, np) = (self.int(i64::from(m / 2)), self.int(i64::from(n / 2)));
        let first = self.pow(sin_square, mp);
        let second = self.pow(cos_square, np);
        let product = self.mul(&[first, second]);
        let expanded = self.expand(product)?;
        self.integrate(expanded, depth + 1)
    }

    /// Products of two sines/cosines with different linear arguments, by
    /// the product-to-sum formulas:
    /// `sin a sin b = (cos(a-b) - cos(a+b))/2`,
    /// `cos a cos b = (cos(a-b) + cos(a+b))/2`,
    /// `sin a cos b = (sin(a+b) + sin(a-b))/2`.
    /// Any other factors must be free of the variable or polynomial (they
    /// are kept and the result handed back to the integrator).
    fn trig_product(
        &mut self,
        f: NodeId,
        depth: usize,
    ) -> Option<NodeId> {
        if self.cx.graph.op(f) != core::MUL {
            return None;
        }
        let fs = self.f;
        let factors = self.cx.graph.children(f).to_vec();
        let trig: Vec<usize> = factors
            .iter()
            .enumerate()
            .filter(|&(_, &n)| {
                let op = self.cx.graph.op(n);
                (op == fs.sin || op == fs.cos) && self.depends(n)
            })
            .map(|(i, _)| i)
            .collect();
        let &[i, j] = trig.as_slice() else {
            return None;
        };
        let (p, q) = (*factors.get(i)?, *factors.get(j)?);
        let (&[a], &[b]) = (self.cx.graph.children(p), self.cx.graph.children(q)) else {
            return None;
        };
        // `sin(u) cos(u)` alone is left to the other methods; with further
        // factors (`exp(x) sin(x) cos(x)`) the double angle is what lets the
        // exponential-times-trig rule apply.
        if a == b && factors.len() == 2 {
            return None;
        }
        let (op_p, op_q) = (self.cx.graph.op(p), self.cx.graph.op(q));
        let minus_b = self.neg(b);
        let difference = self.add(&[a, minus_b]);
        let sum = self.add(&[a, b]);
        let half = self.frac(1, 2);
        let combined = if op_p == fs.sin && op_q == fs.sin {
            let first = self.call(fs.cos, difference);
            let second = self.call(fs.cos, sum);
            let second = self.neg(second);
            self.add(&[first, second])
        } else if op_p == fs.cos && op_q == fs.cos {
            let first = self.call(fs.cos, difference);
            let second = self.call(fs.cos, sum);
            self.add(&[first, second])
        } else {
            // sin(s) cos(c) with s the sine's argument.
            let (s, c) = if op_p == fs.sin {
                (a, b)
            } else {
                (b, a)
            };
            let minus_c = self.neg(c);
            let d = self.add(&[s, minus_c]);
            let t = self.add(&[s, c]);
            let first = self.call(fs.sin, t);
            let second = self.call(fs.sin, d);
            self.add(&[first, second])
        };
        let rest: Vec<NodeId> = factors
            .iter()
            .enumerate()
            .filter(|&(k, _)| k != i && k != j)
            .map(|(_, &n)| n)
            .collect();
        let mut all = rest;
        all.push(half);
        all.push(combined);
        let product = self.mul(&all);
        let expanded = self.cx.simplify(product);
        let expanded = self.expand(expanded)?;
        if expanded == f {
            return None;
        }
        self.integrate(expanded, depth + 1)
    }

    /// A product with a sum among its factors, `x (1 - x) sin(a x)`:
    /// multiplied out and integrated term by term.
    fn distribute(
        &mut self,
        f: NodeId,
        depth: usize,
    ) -> Option<NodeId> {
        let graph = &*self.cx.graph;
        let has_sum = |n: NodeId| {
            graph.op(n) == core::ADD
                || (graph.op(n) == core::POW
                    && graph
                        .children(n)
                        .first()
                        .is_some_and(|&b| graph.op(b) == core::ADD)
                    && graph
                        .children(n)
                        .get(1)
                        .and_then(|&e| graph.number_of(e))
                        .is_some_and(|e| e.is_integer() && !e.is_negative()))
        };
        if graph.op(f) != core::MUL || !graph.children(f).iter().any(|&c| has_sum(c)) {
            return None;
        }
        let mut gens = Gens::default();
        let poly = from_term(
            self.cx.graph,
            &mut gens,
            f,
            Limits {
                terms: 64,
                exponent: 12,
            },
        )?;
        if poly.len() < 2 {
            return None;
        }
        let expanded = to_term(self.cx.graph, &gens, &poly);
        if self.cx.graph.op(expanded) != core::ADD {
            return None;
        }
        self.integrate(expanded, depth + 1)
    }

    fn expand(
        &mut self,
        term: NodeId,
    ) -> Option<NodeId> {
        let mut gens = Gens::default();
        let poly = from_term(self.cx.graph, &mut gens, term, Limits::default())?;
        Some(to_term(self.cx.graph, &gens, &poly))
    }

    /// Integrates `integrand` with respect to another variable.
    fn in_variable(
        &mut self,
        variable: NodeId,
        symbol: SymbolId,
        integrand: NodeId,
        depth: usize,
    ) -> Option<NodeId> {
        let mut inner = Integrator {
            cx: &mut *self.cx,
            f: self.f,
            x: variable,
            symbol,
            fuel: self.fuel,
        };
        let mut result = inner.integrate(integrand, depth);
        if result.is_none() && depth <= 1 {
            result =
                super::risch::integrate_hyperexponential(inner.cx, inner.f, integrand, variable)
                    .or_else(|| {
                        super::risch::logarithmic_integral(inner.cx, inner.f, integrand, variable)
                    })
                    .or_else(|| {
                        super::algebraic::integrate_algebraic(inner.cx, integrand, variable)
                    });
        }
        self.fuel = inner.fuel;
        result
    }

    /// Candidate inner functions for a substitution: arguments of
    /// functions, bases and exponents of powers, and function applications
    /// themselves, largest first.
    fn candidates(
        &self,
        f: NodeId,
    ) -> Vec<NodeId> {
        let graph = &*self.cx.graph;
        let mut out: Vec<NodeId> = Vec::new();
        let mut seen: Vec<NodeId> = Vec::new();
        let mut stack = vec![f];
        while let Some(node) = stack.pop() {
            if seen.contains(&node) {
                continue;
            }
            seen.push(node);
            let op = graph.op(node);
            let children = graph.children(node);
            let arithmetic = op == core::ADD || op == core::MUL;
            for &child in children {
                stack.push(child);
                let interesting = !arithmetic && child != self.x && self.depends(child);
                if interesting && !out.contains(&child) {
                    out.push(child);
                }
            }
            let variable_power = op == core::POW
                && children
                    .get(1)
                    .is_some_and(|&exponent| self.depends(exponent));
            if !arithmetic
                && (op != core::POW || variable_power)
                && node != f
                && !children.is_empty()
                && self.depends(node)
                && !out.contains(&node)
            {
                out.push(node);
            }
        }
        out.truncate(12);
        out
    }

    /// Substitution `t = u(x)` when `f / u'` is a function of `u` alone.
    fn substitution(
        &mut self,
        f: NodeId,
        depth: usize,
    ) -> Option<NodeId> {
        let f_expanded = self.expand_double_angle(f);
        let candidates_f: &[NodeId] = if f_expanded == f {
            &[f]
        } else {
            &[f, f_expanded]
        };
        for &candidate_f in candidates_f {
            for u in self.candidates(candidate_f) {
                if !self.spend() {
                    return None;
                }
                let du = self.derivative(u);
                let du = self.cx.simplify(du);
                if self.number(du).is_some_and(|n| n.is_zero())
                    || self.cx.graph.op(du) == self.f.diff
                {
                    continue;
                }
                let quotient = self.div(candidate_f, du);
                let quotient = self.cx.simplify(quotient);
                let fresh = self.cx.graph.interner_mut().fresh_symbol("t");
                let t = self.cx.graph.symbol_node(fresh);
                let in_t = self.cx.graph.replace_subterm(quotient, u, t);
                if self.depends(in_t) {
                    continue;
                }
                let in_t = self.normalize_var_powers(in_t, t);
                if let Some(inner) = self.in_variable(t, fresh, in_t, depth + 1) {
                    return Some(self.cx.graph.substitute(inner, t, u));
                }
            }
        }
        None
    }

    fn expand_double_angle(
        &mut self,
        node: NodeId,
    ) -> NodeId {
        let op = self.cx.graph.op(node);
        let children = self.cx.graph.children(node).to_vec();
        if children.is_empty() {
            return node;
        }
        let new_children: Vec<NodeId> = children
            .iter()
            .map(|&c| self.expand_double_angle(c))
            .collect();
        if op == self.f.sin
            && let &[arg] = new_children.as_slice()
            && self.cx.graph.op(arg) == core::MUL
        {
            let mc = self.cx.graph.children(arg).to_vec();
            if mc.len() == 2
                && (self.number(mc[0]).is_some_and(|n| n == Number::from(2))
                    || self.number(mc[1]).is_some_and(|n| n == Number::from(2)))
            {
                let v = if self.number(mc[0]).is_some_and(|n| n == Number::from(2)) {
                    mc[1]
                } else {
                    mc[0]
                };
                let two = self.int(2);
                let sv = self.call(self.f.sin, v);
                let cv = self.call(self.f.cos, v);
                return self.mul(&[two, sv, cv]);
            }
        }
        self.cx.graph.node(op, &new_children)
    }

    fn normalize_var_powers(
        &mut self,
        node: NodeId,
        t: NodeId,
    ) -> NodeId {
        let op = self.cx.graph.op(node);
        let children = self.cx.graph.children(node).to_vec();
        if children.is_empty() {
            return node;
        }
        let new_children: Vec<NodeId> = children
            .iter()
            .map(|&c| self.normalize_var_powers(c, t))
            .collect();
        if op == core::POW
            && let &[base, exp] = new_children.as_slice()
            && self.cx.graph.op(base) == core::POW
            && let &[inner_base, inner_exp] = self.cx.graph.children(base)
            && inner_base == t
            && let (Some(k), Some(r)) = (
                self.number(inner_exp).and_then(|n| n.to_i64()),
                self.number(exp).and_then(|n| n.to_rational()),
            )
            && k > 0
        {
            let new_exp = self.cx.graph.num(Number::rat(r * BigInt::from(k)));
            return self.cx.graph.node(core::POW, &[t, new_exp]);
        }
        if op == self.f.sqrt
            && let &[base] = new_children.as_slice()
            && self.cx.graph.op(base) == core::POW
            && let &[inner_base, inner_exp] = self.cx.graph.children(base)
            && inner_base == t
            && let Some(k) = self.number(inner_exp).and_then(|n| n.to_i64())
            && k > 0
        {
            let new_exp = self.frac(k, 2);
            return self.cx.graph.node(core::POW, &[t, new_exp]);
        }
        self.cx.graph.node(op, &new_children)
    }

    /// Detects `(x^2 - 2*x + 1)^(1/5)` style perfect-power polynomial radicands.
    fn perfect_power_radicand(
        &mut self,
        f: NodeId,
        depth: usize,
    ) -> Option<NodeId> {
        let mut stack = vec![f];
        let mut found_pow: Option<(NodeId, NodeId, Number)> = None;
        while let Some(n) = stack.pop() {
            if self.cx.graph.op(n) == core::POW
                && let &[base, exp] = self.cx.graph.children(n)
                && self.depends(base)
                && let Some(r) = self.number(exp).and_then(|v| v.to_rational())
                && !r.is_integer()
                && let Some((num, den)) = rational_function_in(self.cx.graph, base, self.x)
                && den.len() == 1
                && den[0] == BigRational::from(BigInt::from(1))
                && num.len() >= 3
            {
                let (unit, factors) = crate::rules::poly::univariate::factor(&num);
                if factors.len() == 1 && factors[0].1 >= 2 {
                    let mult = factors[0].1;
                    let nums: Vec<Number> = factors[0]
                        .0
                        .iter()
                        .cloned()
                        .map(|c| Number::rat(BigRational::from_integer(c)))
                        .collect();
                    let mut gens = Gens::default();
                    gens.index(self.cx.graph, self.x);
                    let poly = Poly::from_univariate(0, &nums);
                    let base_term = to_term(self.cx.graph, &gens, &poly);
                    let unit_node = self.cx.graph.num(Number::rat(unit));
                    let inner_term = if self.number(unit_node).is_some_and(|v| v.is_one()) {
                        base_term
                    } else {
                        self.mul(&[unit_node, base_term])
                    };
                    let new_exp = Number::rat(r * BigInt::from(mult));
                    found_pow = Some((n, inner_term, new_exp));
                    break;
                }
            }
            stack.extend_from_slice(self.cx.graph.children(n));
        }
        let (target_node, inner_term, new_exp) = found_pow?;
        let exp_node = self.cx.graph.num(new_exp);
        let replacement = self.pow(inner_term, exp_node);
        let rewritten = self.cx.graph.replace_subterm(f, target_node, replacement);
        let rewritten = self.cx.simplify(rewritten);
        if self.cx.graph.same(rewritten, f) {
            return None;
        }
        self.integrate(rewritten, depth + 1)
    }

    /// `t = atan(x)` inverse substitution for `atan(x)` with `(1 + x^2)^(k/2)`.
    fn atan_inverse_substitution(
        &mut self,
        f: NodeId,
    ) -> Option<NodeId> {
        let atan_x = self.call(self.f.atan, self.x);
        // Check if atan(x) actually occurs in f.
        let mut has_atan = false;
        let mut stack = vec![f];
        while let Some(n) = stack.pop() {
            if self.cx.graph.op(n) == self.f.atan && self.cx.graph.children(n) == [self.x] {
                has_atan = true;
                break;
            }
            stack.extend_from_slice(self.cx.graph.children(n));
        }
        if !has_atan {
            return None;
        }
        let fresh = self.cx.graph.interner_mut().fresh_symbol("t");
        let t = self.cx.graph.symbol_node(fresh);
        let sin_t = self.call(self.f.sin, t);
        let cos_t = self.call(self.f.cos, t);
        let tan_t = self.div(sin_t, cos_t);
        let two = self.int(2);
        let one = self.int(1);
        let x2 = self.pow(self.x, two);
        let one_plus_x2 = self.add(&[one, x2]);
        let cos_sq = self.pow(cos_t, two);
        let minus_two = self.int(-2);
        let sec_sq = self.pow(cos_t, minus_two);
        let minus_one = self.int(-1);
        let sec_t = self.pow(cos_t, minus_one);

        // Replace atan(x) -> t, sqrt(1+x^2) -> 1/cos(t), (1+x^2) -> 1/cos(t)^2, x -> sin(t)/cos(t)
        let mut g = self.cx.graph.replace_subterm(f, atan_x, t);
        let sqrt_1x2 = self.call(self.f.sqrt, one_plus_x2);
        g = self.cx.graph.replace_subterm(g, sqrt_1x2, sec_t);
        let half = self.frac(1, 2);
        let pow_1x2_half = self.pow(one_plus_x2, half);
        g = self.cx.graph.replace_subterm(g, pow_1x2_half, sec_t);
        g = self.cx.graph.replace_subterm(g, one_plus_x2, sec_sq);
        g = self.cx.graph.replace_subterm(g, self.x, tan_t);
        if self.depends(g) {
            return None;
        }
        let integrand = self.mul(&[g, sec_sq]);
        let integrand = self.cx.simplify(integrand);
        let prim = antiderivative(self.cx, self.f, integrand, t)?;
        let _ = cos_sq;
        Some(self.cx.graph.substitute(prim, t, atan_x))
    }

    /// `∫ (c*sin(u) + d*cos(u)) / (a*sin(u) + b*cos(u)) dx` with `u = k*x + m`.
    fn linear_trig_quotient(
        &mut self,
        f: NodeId,
    ) -> Option<NodeId> {
        let fs = self.f;
        let u = self.single_argument(f, &[fs.sin, fs.cos])?;
        let k = self.linear(u)?;
        let sin_u = self.call(fs.sin, u);
        let cos_u = self.call(fs.cos, u);
        let mut gens = Gens::default();
        let gs = gens.index(self.cx.graph, sin_u);
        let gc = gens.index(self.cx.graph, cos_u);
        let r = ratio(self.cx.graph, &mut gens, f, Limits::default())?;
        // Check that no x-dependent generator other than gs and gc appears,
        // and that numer/denom have total degree <= 1 (and == 1 for denom) in (gs, gc).
        for g in r.numer.support().into_iter().chain(r.denom.support()) {
            if g != gs && g != gc {
                let node = gens.node(g)?;
                if self.depends(node) {
                    return None;
                }
            }
        }
        let trig_deg = |p: &Poly| -> u32 {
            p.terms()
                .map(|(m, _)| {
                    m.iter()
                        .filter(|&&(g, _)| g == gs || g == gc)
                        .map(|&(_, e)| e)
                        .sum::<u32>()
                })
                .max()
                .unwrap_or(0)
        };
        if trig_deg(&r.numer) > 1 || trig_deg(&r.denom) != 1 {
            return None;
        }
        let mut coeff_of = |p: &Poly, g: u32| -> NodeId {
            let cs = p.coefficients_in(g);
            match cs.get(1) {
                | Some(c) => to_term(self.cx.graph, &gens, c),
                | None => self.int(0),
            }
        };
        let a = coeff_of(&r.denom, gs);
        let b = coeff_of(&r.denom, gc);
        let c = coeff_of(&r.numer, gs);
        let d = coeff_of(&r.numer, gc);
        // Constant part of numer and denom must be 0.
        let numer_const = r
            .numer
            .coefficients_in(gs)
            .first()
            .and_then(|p| p.coefficients_in(gc).first().cloned())
            .unwrap_or_else(Poly::zero);
        let denom_const = r
            .denom
            .coefficients_in(gs)
            .first()
            .and_then(|p| p.coefficients_in(gc).first().cloned())
            .unwrap_or_else(Poly::zero);
        if !numer_const.is_zero() || !denom_const.is_zero() {
            return None;
        }
        let two = self.int(2);
        let a2 = self.pow(a, two);
        let b2 = self.pow(b, two);
        let a2_b2 = self.add(&[a2, b2]);
        let ac = self.mul(&[a, c]);
        let bd = self.mul(&[b, d]);
        let ac_bd = self.add(&[ac, bd]);
        let ad = self.mul(&[a, d]);
        let bc = self.mul(&[b, c]);
        let neg_bc = self.neg(bc);
        let ad_bc = self.add(&[ad, neg_bc]);
        let a_sin = self.mul(&[a, sin_u]);
        let b_cos = self.mul(&[b, cos_u]);
        let denom_expr = self.add(&[a_sin, b_cos]);
        let ln_d = self.call(fs.ln, denom_expr);
        let t1 = self.mul(&[ac_bd, u]);
        let t2 = self.mul(&[ad_bc, ln_d]);
        let num = self.add(&[t1, t2]);
        let den = self.mul(&[k, a2_b2]);
        Some(self.div(num, den))
    }

    /// How early a factor should be chosen as the part to differentiate
    /// (logarithms and inverse trigonometric functions first, then powers
    /// of `x`). `None` for factors that are better integrated.
    fn parts_priority(
        &self,
        factor: NodeId,
    ) -> Option<u8> {
        let graph = &*self.cx.graph;
        let op = graph.op(factor);
        let fs = self.f;
        let is_inv_or_log = |op: OpId| {
            [fs.ln, fs.atan, fs.asin, fs.acos].contains(&op)
                || Some(op) == graph.ops().lookup("acot")
                || Some(op) == graph.ops().lookup("asec")
                || Some(op) == graph.ops().lookup("acsc")
        };
        if is_inv_or_log(op) {
            return Some(0);
        }
        if factor == self.x {
            return Some(1);
        }
        match *graph.children(factor) {
            | [base, exp] if op == core::POW && is_inv_or_log(graph.op(base)) => {
                graph
                    .number_of(exp)
                    .and_then(Number::to_i64)
                    .filter(|&n| n > 0)
                    .map(|_| 0)
            },
            | [base, exp] if op == core::POW && base == self.x => {
                graph
                    .number_of(exp)
                    .and_then(Number::to_i64)
                    .filter(|&n| n > 0)
                    .map(|_| 1)
            },
            | _ => None,
        }
    }

    /// Integration by parts: `∫ u dv = u v - ∫ v du`.
    fn by_parts(
        &mut self,
        f: NodeId,
        depth: usize,
    ) -> Option<NodeId> {
        if self.cx.graph.op(f) != core::MUL {
            // A lone ln, atan, asin or acos: u = f, dv = dx.
            if self.parts_priority(f) != Some(0) {
                return None;
            }
            let x = self.x;
            let du = self.derivative(f);
            let remaining = self.mul(&[x, du]);
            let remaining = self.cx.simplify(remaining);
            let tail = self
                .integrate(remaining, depth + 1)
                .or_else(|| antiderivative(self.cx, self.f, remaining, self.x))?;
            let head = self.mul(&[f, x]);
            let minus_tail = self.neg(tail);
            return Some(self.add(&[head, minus_tail]));
        }
        let factors = self.cx.graph.children(f).to_vec();
        let (index, _) = factors
            .iter()
            .enumerate()
            .filter_map(|(i, &factor)| self.parts_priority(factor).map(|p| (i, p)))
            .min_by_key(|&(_, p)| p)?;
        let u = *factors.get(index)?;
        let rest: Vec<NodeId> = factors
            .iter()
            .enumerate()
            .filter(|&(i, _)| i != index)
            .map(|(_, &n)| n)
            .collect();
        let dv = self.mul(&rest);
        let v = self.integrate(dv, depth + 1)?;
        let du = self.derivative(u);
        let remaining = self.mul(&[v, du]);
        let remaining = self.cx.simplify(remaining);
        let tail = self
            .integrate(remaining, depth + 1)
            .or_else(|| antiderivative(self.cx, self.f, remaining, self.x))?;
        let head = self.mul(&[u, v]);
        let minus_tail = self.neg(tail);
        Some(self.add(&[head, minus_tail]))
    }

    /// Differentiates `candidate` and compares it with `integrand` at
    /// sample points. `false` only on a definite disagreement.
    fn verified(
        &mut self,
        integrand: NodeId,
        candidate: NodeId,
    ) -> bool {
        let derivative = self.derivative(candidate);
        let graph = &*self.cx.graph;
        let mut symbols: Vec<SymbolId> = graph.free_symbols(graph.find(integrand)).to_vec();
        symbols.extend_from_slice(graph.free_symbols(graph.find(derivative)));
        symbols.sort_unstable();
        symbols.dedup();
        for point in [0.37, 0.91, 1.63, 2.3] {
            let mut env = Env::numeric(0.0);
            for (k, &symbol) in symbols.iter().enumerate() {
                #[allow(
                    clippy::cast_precision_loss,
                    reason = "precision/range checked by caller invariants"
                )]
                let value = if symbol == self.symbol {
                    point
                } else {
                    0.7 + 0.13 * k as f64
                };
                env.bind(symbol, value);
            }
            // Points where either side cannot be evaluated (undetermined
            // functions, a pole, outside the domain) say nothing.
            let (Some(want), Some(got)) =
                (graph.eval(integrand, &env), graph.eval(derivative, &env))
            else {
                continue;
            };
            if want.is_finite()
                && got.is_finite()
                && (want - got).abs() > 1e-6 * (1.0 + want.abs().max(got.abs()))
            {
                return false;
            }
        }
        true
    }
}

/// `sec`, `csc`, `cot` written through `cos` and `sin` when they occur
/// mixed with `cos` or `sin`, so that one form is integrated.
fn reciprocal_trig_as_cos_sin(
    cx: &mut Cx<'_>,
    functions: Functions,
    term: NodeId,
    force: bool,
) -> NodeId {
    let graph = &*cx.graph;
    let names: Vec<Option<OpId>> = ["sec", "csc", "cot", "sech", "csch", "coth"]
        .iter()
        .map(|n| graph.ops().lookup(n))
        .collect();
    let mut found = Vec::new();
    let mut plain = false;
    let mut stack = vec![term];
    while let Some(n) = stack.pop() {
        let op = graph.op(n);
        if names.contains(&Some(op)) {
            found.push(n);
        } else if op == functions.cos
            || op == functions.sin
            || op == functions.cosh
            || op == functions.sinh
        {
            plain = true;
        }
        stack.extend_from_slice(graph.children(n));
    }
    if found.is_empty() || !(plain || force) {
        return term;
    }
    let mut out = term;
    for n in found {
        let op = cx.graph.op(n);
        let &[u] = cx.graph.children(n) else {
            continue;
        };
        let minus_one = cx.graph.int(-1);
        let replacement = if Some(op) == names[0] {
            let c = cx.graph.node(functions.cos, &[u]);
            cx.graph.node(core::POW, &[c, minus_one])
        } else if Some(op) == names[1] {
            let s = cx.graph.node(functions.sin, &[u]);
            cx.graph.node(core::POW, &[s, minus_one])
        } else if Some(op) == names[2] {
            let c = cx.graph.node(functions.cos, &[u]);
            let s = cx.graph.node(functions.sin, &[u]);
            let inv = cx.graph.node(core::POW, &[s, minus_one]);
            cx.graph.node(core::MUL, &[c, inv])
        } else if Some(op) == names[3] {
            let c = cx.graph.node(functions.cosh, &[u]);
            cx.graph.node(core::POW, &[c, minus_one])
        } else if Some(op) == names[4] {
            let s = cx.graph.node(functions.sinh, &[u]);
            cx.graph.node(core::POW, &[s, minus_one])
        } else {
            let c = cx.graph.node(functions.cosh, &[u]);
            let s = cx.graph.node(functions.sinh, &[u]);
            let inv = cx.graph.node(core::POW, &[s, minus_one]);
            cx.graph.node(core::MUL, &[c, inv])
        };
        out = cx.graph.replace_subterm(out, n, replacement);
    }
    cx.simplify(out)
}

/// The Bessel family an antiderivative table entry is about.
#[derive(Copy, Clone, PartialEq, Eq)]
enum BesselKind {
    J,
    Y,
    I,
    K,
}

impl BesselKind {
    const fn name(self) -> &'static str {
        match self {
            | Self::J => "besselj",
            | Self::Y => "bessely",
            | Self::I => "besseli",
            | Self::K => "besselk",
        }
    }

    /// `+1` when `d/dx [x^nu Z_nu(x)] = +x^nu Z_(nu-1)(x)` (J, Y, I) and `-1`
    /// for K (`d/dx [x^nu K_nu] = -x^nu K_(nu-1)`).
    const fn up_sign(self) -> i64 {
        match self {
            | Self::K => -1,
            | _ => 1,
        }
    }

    /// `+1` when `d/dx [x^-nu Z_nu(x)] = +x^-nu Z_(nu+1)(x)` (only I) and `-1`
    /// for J, Y, K (`d/dx [x^-nu J_nu] = -x^-nu J_(nu+1)`).
    const fn down_sign(self) -> i64 {
        match self {
            | Self::I => 1,
            | _ => -1,
        }
    }
}

/// A Bessel factor `Z_m(c x)` of an integrand: kind, integer order, the
/// argument `c x` and the slope `c` (free of `x`).
struct BesselFactor {
    kind: BesselKind,
    order: i64,
    argument: NodeId,
    slope: NodeId,
}

impl Integrator<'_, '_> {
    /// Antiderivatives of the standard Bessel forms, by linearity: `∫ Z_1 = ∓Z_0`
    /// (and the odd orders of `J`, `Y` by `Z_(n+2) = Z_n - 2 Z_(n+1)'`),
    /// `∫ x^(m+1) Z_m = x^(m+1) Z_(m+1)`, `∫ x^(1-m) Z_m = ∓ x^(1-m) Z_(m-1)`
    /// and `∫ Z_0 Z_1 = ∓ Z_0^2 / 2`, all with the argument `c x`.
    fn bessel_integrate(
        &mut self,
        f: NodeId,
        depth: usize,
    ) -> Option<NodeId> {
        if depth > MAX_DEPTH || !self.spend() {
            return None;
        }
        if !self.depends(f) {
            let x = self.x;
            return Some(self.mul(&[f, x]));
        }
        let children = self.cx.graph.children(f).to_vec();
        let op = self.cx.graph.op(f);
        if op == core::ADD {
            let mut parts = Vec::with_capacity(children.len());
            for child in children {
                parts.push(self.bessel_integrate(child, depth + 1)?);
            }
            return Some(self.add(&parts));
        }
        if op == core::MUL {
            let (constant, dependent): (Vec<NodeId>, Vec<NodeId>) =
                children.iter().partition(|&&c| !self.depends(c));
            if !constant.is_empty() {
                let rest = self.mul(&dependent);
                let inner = self.bessel_integrate(rest, depth + 1)?;
                let mut factors = constant;
                factors.push(inner);
                return Some(self.mul(&factors));
            }
        }
        self.bessel_table(f)
    }

    /// Reads `Z_m(c x)` (a Bessel function of integer order whose argument is
    /// a constant multiple of `x`).
    fn bessel_factor(
        &mut self,
        node: NodeId,
    ) -> Option<BesselFactor> {
        let op = self.cx.graph.op(node);
        let kind = [BesselKind::J, BesselKind::Y, BesselKind::I, BesselKind::K]
            .into_iter()
            .find(|k| self.cx.graph.ops().lookup(k.name()) == Some(op))?;
        let children = self.cx.graph.children(node).to_vec();
        let [order, argument] = children.as_slice() else {
            return None;
        };
        let order = self.number(*order)?.to_i64()?;
        let x = self.x;
        let slope = if *argument == x {
            self.int(1)
        } else if self.cx.graph.op(*argument) == core::MUL {
            let parts = self.cx.graph.children(*argument).to_vec();
            if parts.iter().filter(|&&p| p == x).count() != 1 {
                return None;
            }
            let constants: Vec<NodeId> = parts.iter().copied().filter(|&p| p != x).collect();
            if constants.iter().any(|&c| self.depends(c)) {
                return None;
            }
            self.mul(&constants)
        } else {
            return None;
        };
        Some(BesselFactor {
            kind,
            order,
            argument: *argument,
            slope,
        })
    }

    fn bessel_node(
        &mut self,
        kind: BesselKind,
        order: i64,
        argument: NodeId,
    ) -> Option<NodeId> {
        let op = self.cx.graph.ops().lookup(kind.name())?;
        let order = self.int(order);
        Some(self.cx.graph.node(op, &[order, argument]))
    }

    /// `x^p` as a node (`p = 0` gives `1`).
    fn x_power(
        &mut self,
        p: i64,
    ) -> NodeId {
        let x = self.x;
        match p {
            | 0 => self.int(1),
            | 1 => x,
            | _ => {
                let e = self.int(p);
                self.pow(x, e)
            },
        }
    }

    fn bessel_table(
        &mut self,
        f: NodeId,
    ) -> Option<NodeId> {
        let x = self.x;
        // split into x^p and Bessel factors
        let mut power = 0_i64;
        let mut factors: Vec<BesselFactor> = Vec::new();
        let parts: Vec<NodeId> = if self.cx.graph.op(f) == core::MUL {
            self.cx.graph.children(f).to_vec()
        } else {
            vec![f]
        };
        for part in parts {
            if part == x {
                power += 1;
            } else if self.cx.graph.op(part) == core::POW {
                let kids = self.cx.graph.children(part).to_vec();
                let [base, exponent] = kids.as_slice() else {
                    return None;
                };
                if *base == x {
                    power += self.number(*exponent)?.to_i64()?;
                } else {
                    return None;
                }
            } else {
                factors.push(self.bessel_factor(part)?);
            }
        }
        match factors.as_slice() {
            | [z] => {
                let (kind, m) = (z.kind, z.order);
                let (slope, argument) = (z.slope, z.argument);
                if power == 0 {
                    // ∫ Z_m(c x): odd positive orders of J, Y, and order 1 of I, K
                    if m >= 1 && m % 2 == 1 && matches!(kind, BesselKind::J | BesselKind::Y) {
                        let mut terms = vec![self.bessel_node(kind, 0, argument)?];
                        let mut k = 2;
                        while k < m {
                            let z_k = self.bessel_node(kind, k, argument)?;
                            let two = self.int(2);
                            terms.push(self.mul(&[two, z_k]));
                            k += 2;
                        }
                        let sum = self.add(&terms);
                        let minus = self.int(-1);
                        let value = self.mul(&[minus, sum]);
                        return Some(self.div(value, slope));
                    }
                    if m == 1 && matches!(kind, BesselKind::I | BesselKind::K) {
                        // ∫ I_1 = I_0 and ∫ K_1 = -K_0
                        let z0 = self.bessel_node(kind, 0, argument)?;
                        let value = if kind == BesselKind::I {
                            z0
                        } else {
                            let minus = self.int(-1);
                            self.mul(&[minus, z0])
                        };
                        return Some(self.div(value, slope));
                    }
                    return None;
                }
                if m >= 0 && power == m + 1 {
                    // ∫ x^(m+1) Z_m(c x) = ± x^(m+1) Z_(m+1)(c x) / c
                    let next = self.bessel_node(kind, m + 1, argument)?;
                    let xp = self.x_power(power);
                    let sign = self.int(kind.up_sign());
                    let value = self.mul(&[sign, xp, next]);
                    return Some(self.div(value, slope));
                }
                if m >= 1 && power == 1 - m {
                    // ∫ x^(1-m) Z_m(c x) = ± x^(1-m) Z_(m-1)(c x) / c
                    let prev = self.bessel_node(kind, m - 1, argument)?;
                    let xp = self.x_power(power);
                    let sign = self.int(kind.down_sign());
                    let value = self.mul(&[sign, xp, prev]);
                    return Some(self.div(value, slope));
                }
                None
            },
            | [a, b] if power == 0 && a.kind == b.kind && a.argument == b.argument => {
                // ∫ Z_0 Z_1 = ∓ Z_0^2 / (2 c)
                let ((lo, hi), kind) = (
                    if a.order <= b.order {
                        (a, b)
                    } else {
                        (b, a)
                    },
                    a.kind,
                );
                if (lo.order, hi.order) != (0, 1) {
                    return None;
                }
                let z0 = self.bessel_node(kind, 0, a.argument)?;
                let two = self.int(2);
                let square = self.pow(z0, two);
                let sign = self.int(if kind == BesselKind::I {
                    1
                } else {
                    -1
                });
                let denominator = self.mul(&[two, a.slope]);
                let value = self.mul(&[sign, square]);
                Some(self.div(value, denominator))
            },
            | _ => None,
        }
    }
}

/// Finds an antiderivative using the exact routes and legacy heuristic tables.
pub(super) fn antiderivative(
    cx: &mut Cx<'_>,
    functions: Functions,
    integrand: NodeId,
    variable: NodeId,
) -> Option<NodeId> {
    thread_local! {
        /// Nesting of substitutions that integrate in a new variable.
        static NESTING: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    }
    /// Restores the nesting level when the attempt ends.
    struct Level;
    impl Drop for Level {
        fn drop(&mut self) {
            NESTING.with(|n| n.set(n.get().saturating_sub(1)));
        }
    }
    if NESTING.with(|n| {
        let level = n.get();
        n.set(level + 1);
        level >= MAX_NESTING
    }) {
        NESTING.with(|n| n.set(n.get().saturating_sub(1)));
        return None;
    }
    let _level = Level;
    let symbol = cx.graph.symbol_of(variable)?;
    if let Some(answer) =
        super::risch::integrate_hyperexponential(cx, functions, integrand, variable)
    {
        return Some(answer);
    }
    // The tables and the by-parts / substitution search know no
    // antiderivative of a Bessel or Hankel function of the variable, and
    // the search for one is expensive on the nested Weber integrands of
    // the exterior PDE solutions (seconds per attempt): decline at once.
    if special_in(cx.graph, integrand, symbol) {
        // ... except the table forms (∫ J_1 = -J_0, ∫ x J_0 = x J_1, ...),
        // which are found by a direct pattern match and checked like every
        // other antiderivative.
        let term = cx.simplify(integrand);
        let mut integrator = Integrator {
            cx,
            f: functions,
            x: variable,
            symbol,
            fuel: FUEL,
        };
        let candidate = integrator.bessel_integrate(term, 0)?;
        return integrator.verified(term, candidate).then_some(candidate);
    }
    let term = cx.simplify(integrand);
    if term != integrand
        && let Some(answer) =
            super::risch::integrate_hyperexponential(cx, functions, term, variable)
    {
        return Some(answer);
    }
    if let Some(Ok(answer)) =
        super::risch::analyze_algebraic_exponential(cx, functions, term, variable)
    {
        return Some(answer);
    }
    if let Some(answer) = super::risch::integrate_curve_special(cx, functions, term, variable) {
        return Some(answer);
    }
    if let Some(answer) = super::risch::logarithmic_integral(cx, functions, term, variable) {
        return Some(answer);
    }
    if let Some(answer) =
        super::risch::integrate_mixed_hyperexponential(cx, functions, term, variable)
    {
        return Some(answer);
    }
    let term = reciprocal_trig_as_cos_sin(cx, functions, term, false);
    if opaque_in(cx.graph, term, symbol, functions.diff) {
        return None;
    }
    // Canonical recursive_field::Field lowering & exact differential tower pass
    // before heuristic table/by-parts fallback.
    if let Some((primitive, residual)) =
        super::risch::reduce_expression(cx, functions, term, variable)
    {
        if cx.graph.number_of(residual).is_some_and(Number::is_zero) {
            return Some(cx.simplify(primitive));
        }
        if let Some(special) = integrate_normalized_special(cx, functions, residual, variable) {
            let combined = cx.graph.node(core::ADD, &[primitive, special]);
            return Some(cx.simplify(combined));
        }
    }
    let mut integrator = Integrator {
        cx,
        f: functions,
        x: variable,
        symbol,
        fuel: FUEL,
    };
    let mut term = term;
    let mut found = integrator.integrate(term, 0);
    if found.is_none() {
        // The reciprocal functions (`sech(x)^2`) have no entry of their own;
        // retried in terms of `cosh` and `sinh`.
        let alternative = reciprocal_trig_as_cos_sin(integrator.cx, functions, term, true);
        if alternative != term {
            integrator.fuel = FUEL;
            found = integrator.integrate(alternative, 0);
            term = alternative;
        }
    }
    let Some(candidate) = found.filter(|&answer| integrator.verified(term, answer)) else {
        return super::trager::integrate(integrator.cx, term, variable)
            .or_else(|| {
                match super::risch::analyze_quadratic_curve(
                    integrator.cx,
                    functions,
                    term,
                    variable,
                )? {
                    | super::trager::TragerDecision::Solved {
                        primitive,
                        elementary: true,
                    } => Some(primitive),
                    | _ => None,
                }
            })
            .or_else(|| super::risch::integrate_kummer(integrator.cx, functions, term, variable))
            .or_else(|| {
                let (primitive, residual) =
                    super::risch::reduce_expression(integrator.cx, functions, term, variable)?;
                if integrator
                    .cx
                    .graph
                    .number_of(residual)
                    .is_some_and(Number::is_zero)
                {
                    return Some(primitive);
                }
                let special =
                    integrate_normalized_special(integrator.cx, functions, residual, variable)?;
                Some(integrator.add(&[primitive, special]))
            });
    };
    // The constructions above leave exact numeric radicals (`4^(1/2)`,
    // `1^(1/2)`) and odd arguments (`asin(-t)`) unsimplified; the answer is
    // handed on in normal form so that parity and constant folding apply to
    // it before it is compared with other spellings.
    Some(integrator.cx.simplify(candidate))
}

/// Whether `term` contains an undetermined function of `x` (`A(x)`) but
/// no derivative of one: such an integrand has no antiderivative the
/// heuristics could find, and searching for one is expensive. (With a
/// derivative present, `∫ f(x) f'(x) dx`, substitution may succeed.)
fn opaque_in(
    graph: &Graph,
    term: NodeId,
    x: SymbolId,
    diff: OpId,
) -> bool {
    let mut stack = vec![term];
    let mut seen = std::collections::HashSet::new();
    let mut found = false;
    while let Some(n) = stack.pop() {
        if !seen.insert(n) {
            continue;
        }
        let op = graph.op(n);
        if op == diff {
            return false;
        }
        if op == core::APPLY && graph.depends_on(graph.find(n), x) {
            found = true;
        }
        stack.extend_from_slice(graph.children(n));
    }
    found
}

/// Whether `term` contains a Bessel or Hankel function whose argument or
/// order depends on `x`.
fn special_in(
    graph: &Graph,
    term: NodeId,
    x: SymbolId,
) -> bool {
    let specials: Vec<OpId> = [
        "besselj", "bessely", "besseli", "besselk", "hankel1", "hankel2",
    ]
    .iter()
    .filter_map(|name| graph.ops().lookup(name))
    .collect();
    let mut stack = vec![term];
    let mut seen = std::collections::HashSet::new();
    while let Some(n) = stack.pop() {
        if !seen.insert(n) {
            continue;
        }
        if specials.contains(&graph.op(n)) && graph.depends_on(graph.find(n), x) {
            return true;
        }
        stack.extend_from_slice(graph.children(n));
    }
    false
}

/// Symbolic kernel for `integral(f, x)`.
pub(super) struct Antiderivative {
    pub(super) integral: OpId,
    pub(super) functions: Functions,
}

impl Kernel for Antiderivative {
    fn ops(&self) -> Vec<OpId> {
        vec![self.integral]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let &[integrand, variable] = cx.graph.children(node) else {
            return Outcome::Pass;
        };
        // The calculus request chooses one representative. A second
        // independent kernel for the same request could merge primitives
        // which differ by an integration constant.
        antiderivative(cx, self.functions, integrand, variable)
            .or_else(|| super::algebraic::integrate_algebraic(cx, integrand, variable))
            .filter(|&answer| answer != node)
            .map_or(Outcome::Pass, Outcome::Equal)
    }
}

/// Symbolic kernel for `defint(f, x, a, b)`: the antiderivative at the
/// limits, or its limits at infinite ends.
pub(super) struct Definite {
    pub(super) defint: OpId,
    pub(super) functions: Functions,
}

impl Kernel for Definite {
    fn ops(&self) -> Vec<OpId> {
        vec![self.defint]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let &[integrand, variable, lower, upper] = cx.graph.children(node) else {
            return Outcome::Pass;
        };
        // An infinite limit needs a limit, not a substitution.
        let infinite = |graph: &Graph, n: NodeId| {
            graph
                .eval(n, &Env::numeric(0.0))
                .is_some_and(f64::is_infinite)
        };
        let (lower_infinite, upper_infinite) =
            (infinite(cx.graph, lower), infinite(cx.graph, upper));
        // Inside the integral the variable ranges over the interval: a
        // fresh symbol carries what is known about it (real, and its sign
        // when the interval lies on one side of zero), so that |x| or
        // sqrt(x^2) can be resolved.
        let (variable, integrand) = match (
            cx.graph.eval(lower, &Env::numeric(0.0)),
            cx.graph.eval(upper, &Env::numeric(0.0)),
        ) {
            | (Some(lo), Some(hi)) if lo <= hi && cx.graph.symbol_of(variable).is_some() => {
                // The end points are a null set: the open interval is
                // what matters to the value of the integral.
                let mut facts = crate::graph::Facts::REAL;
                if lo >= 0.0 && hi > lo {
                    facts = facts | crate::graph::Facts::POSITIVE;
                }
                if hi <= 0.0 && hi > lo {
                    facts = facts | crate::graph::Facts::NEGATIVE;
                }
                let fresh = cx.graph.interner_mut().fresh_symbol("x");
                cx.graph.assume(fresh, facts);
                let local = cx.graph.symbol_node(fresh);
                let body = best(cx.graph, integrand).unwrap_or(integrand);
                (local, cx.graph.substitute(body, variable, local))
            },
            | _ => (variable, integrand),
        };
        if let Some(value) =
            integrate_ext::classical_definite(cx, integrand, variable, lower, upper)
        {
            return Outcome::Equal(value);
        }
        // Rational and Fourier-type integrals over the whole line: residues.
        if lower_infinite
            && upper_infinite
            && let Some(value) = integrate_ext::by_residues(cx, integrand, variable, lower, upper)
        {
            return Outcome::Equal(value);
        }
        let Some(primitive) = antiderivative(cx, self.functions, integrand, variable) else {
            // No antiderivative: residues and classical tables.
            return integrate_ext::by_residues(cx, integrand, variable, lower, upper)
                .map_or(Outcome::Pass, Outcome::Equal);
        };
        if !super::risch::has_continuous_real_arguments(cx.graph, primitive, variable) {
            return Outcome::Pass;
        }
        let graph = &mut *cx.graph;
        // An improper integral is the difference of the antiderivative's
        // limits at the infinite ends.
        let limit = graph.ops().lookup("limit");
        let at = |graph: &mut Graph, bound: NodeId, is_infinite: bool| {
            match (is_infinite, limit) {
                | (true, Some(limit)) => Some(graph.node(limit, &[primitive, variable, bound])),
                | (true, None) => None,
                | (false, _) => Some(graph.substitute(primitive, variable, bound)),
            }
        };
        let (Some(at_upper), Some(at_lower)) = (
            at(graph, upper, upper_infinite),
            at(graph, lower, lower_infinite),
        ) else {
            return Outcome::Pass;
        };
        let minus_one = graph.int(-1);
        let negated = graph.node(core::MUL, &[minus_one, at_lower]);
        Outcome::Equal(graph.node(core::ADD, &[at_upper, negated]))
    }
}

/// Numeric kernel for `defint`: adaptive Gauss–Kronrod quadrature.
/// A numeric function of `inputs`.
type Numeric = Box<dyn Fn(&[f64]) -> f64>;

/// Compiles `term` as a function of `inputs`. An iterated integral
/// (`defint` whose integrand or limits are themselves evaluable this way)
/// becomes nested quadrature: the inner integral is evaluated afresh at
/// every outer sample point, with a smaller panel budget.
fn compile_nested(
    graph: &mut Graph,
    defint: OpId,
    term: NodeId,
    inputs: &[SymbolId],
    tolerance: f64,
    depth: usize,
) -> Option<Numeric> {
    if graph.op(term) == defint && depth < 3 {
        let &[integrand, variable, lower, upper] = graph.children(term) else {
            return None;
        };
        let y = graph.symbol_of(variable)?;
        let mut inner_inputs = vec![y];
        inner_inputs.extend_from_slice(inputs);
        let body = best(graph, integrand)?;
        let body = compile_nested(graph, defint, body, &inner_inputs, tolerance, depth + 1)?;
        let lower = best(graph, lower)?;
        let lower = compile_nested(graph, defint, lower, inputs, tolerance, depth + 1)?;
        let upper = best(graph, upper)?;
        let upper = compile_nested(graph, defint, upper, inputs, tolerance, depth + 1)?;
        return Some(Box::new(move |args: &[f64]| {
            let (a, b) = (lower(args), upper(args));
            let mut point = Vec::with_capacity(args.len() + 1);
            point.push(0.0);
            point.extend_from_slice(args);
            let f = |t: f64| {
                let mut point = point.clone();
                if let Some(slot) = point.first_mut() {
                    *slot = t;
                }
                body(&point)
            };
            robust_quadrature(f, a, b, tolerance, 200).0
        }));
    }
    let compiled = crate::backend::compile(graph, term, inputs).ok()?;
    Some(Box::new(move |args: &[f64]| compiled.call(args)))
}

/// Numeric integral over `[a, b]` (either end may be infinite) with an
/// error estimate.
///
/// Plain adaptive Gauss-Kronrod is tried first; when it does not reach the
/// tolerance (endpoint singularities, slow algebraic decay) the integral is
/// redone with Wynn-extrapolated Gauss-Kronrod (QAGS) and the
/// double-exponential rule matching the range, and the estimate with the
/// smallest error is kept.
fn robust_quadrature(
    f: impl Fn(f64) -> f64,
    a: f64,
    b: f64,
    tolerance: f64,
    max_panels: usize,
) -> (f64, f64) {
    use crate::kernels::quadrature as q;
    if a > b {
        let (value, error) = robust_quadrature(f, b, a, tolerance, max_panels);
        return (-value, error);
    }
    let first = gauss_kronrod_any(&f, a, b, tolerance, max_panels);
    let target = |value: f64| tolerance * value.abs().max(1e-3);
    if first.value.is_finite() && first.error <= target(first.value) {
        return (first.value, first.error);
    }
    let mut candidates = vec![(first.value, first.error)];
    let mut push = |r: q::Integral| candidates.push((r.value, r.error));
    match (a.is_finite(), b.is_finite()) {
        | (true, true) => {
            push(q::integrate_gk(
                &f,
                a,
                b,
                q::GkRule::G10K21,
                tolerance * 1e-3,
                tolerance,
                max_panels,
            ));
            push(q::tanh_sinh(&f, a, b, tolerance));
        },
        | (true, false) => {
            push(q::integrate_semi_infinite(&f, a, tolerance));
            push(q::exp_sinh(&f, a, tolerance));
        },
        | (false, true) => {
            push(q::integrate_semi_infinite(|t| f(-t), -b, tolerance));
            push(q::exp_sinh(|t| f(-t), -b, tolerance));
        },
        | (false, false) => {
            push(q::integrate_infinite(&f, tolerance));
            push(q::sinh_sinh(&f, tolerance));
        },
    }
    let best = candidates
        .into_iter()
        .filter(|(v, e)| v.is_finite() && e.is_finite())
        .min_by(|x, y| x.1.total_cmp(&y.1));
    if let Some(best) = best {
        return best;
    }
    truncated_tail(&f, a, b, tolerance, max_panels).unwrap_or((first.value, first.error))
}

/// Last resort for an infinite range on which every rule produced a
/// non-finite value: the integrand is finite and negligible far out but its
/// floating-point evaluation is not (`gaussian(s) * exp(2 s)` is
/// `0 * inf = NaN` once `exp(2 s)` overflows, although the product tends to
/// zero). Walk out from the finite end by doubling steps to the last point
/// where the integrand is finite; if it is negligible there against the
/// largest value seen, integrate up to that point and charge the omitted
/// tail to the error estimate. `None` when that cannot be established.
fn truncated_tail(
    // `dyn`: this calls `robust_quadrature`, which calls back here; a generic
    // parameter would instantiate the pair for `&F`, `&&F`, ... forever.
    f: &dyn Fn(f64) -> f64,
    a: f64,
    b: f64,
    tolerance: f64,
    max_panels: usize,
) -> Option<(f64, f64)> {
    // Walk from `start` in direction `sign` by doubling steps while the
    // integrand is finite. The tail beyond the last point is only trusted when
    // the final three samples are all negligible against the largest value seen
    // and shrink steadily; the omitted integral is then charged from the last
    // samples, scaled up when the decay per doubling is slow (a power-law tail
    // `x^-p` leaves about `y * x / (p - 1)` behind). Returns the last point and
    // that charge, or `None` when the tail cannot be established.
    let walk = |start: f64, sign: f64| -> Option<(f64, f64)> {
        let mut samples: Vec<(f64, f64)> = Vec::new();
        let mut peak = 0.0_f64;
        let mut step = 1.0_f64;
        while step <= 1e12 {
            let x = sign.mul_add(step, start);
            let y = f(x);
            if !y.is_finite() {
                break;
            }
            peak = peak.max(y.abs());
            samples.push((x, y.abs()));
            step *= 2.0;
        }
        let [.., (_, y1), (_, y2), (x, y3)] = samples[..] else {
            return None;
        };
        let negligible = |at: f64| at <= f64::EPSILON * peak.max(f64::MIN_POSITIVE);
        if !(negligible(y1) && negligible(y2) && negligible(y3)) {
            return None;
        }
        // The slowest decay ratio per doubling among the last samples.
        let ratio = |earlier: f64, later: f64| {
            if earlier > 0.0 {
                later / earlier
            } else {
                0.0
            }
        };
        let r = ratio(y1, y2).max(ratio(y2, y3));
        if r > 0.9 {
            return None;
        }
        let slowness = if r > 0.0 {
            (-r.log2()).recip()
        } else {
            0.0
        };
        let recent = y1.max(y2).max(y3);
        let width = (x - start).abs().max(1.0);
        Some((x, recent * width * slowness.max(1.0)))
    };
    let (lo, hi, tail) = match (a.is_finite(), b.is_finite()) {
        | (true, false) => {
            let (x, charge) = walk(a, 1.0)?;
            (a, x, charge)
        },
        | (false, true) => {
            let (x, charge) = walk(b, -1.0)?;
            (x, b, charge)
        },
        | (false, false) => {
            let (left, charge_left) = walk(0.0, -1.0)?;
            let (right, charge_right) = walk(0.0, 1.0)?;
            (left, right, charge_left + charge_right)
        },
        | (true, true) => return None,
    };
    let (value, error) = robust_quadrature(f, lo, hi, tolerance, max_panels);
    value.is_finite().then_some((value, error + tail))
}

pub(super) struct Quadrature {
    pub(super) defint: OpId,
}

impl Kernel for Quadrature {
    fn ops(&self) -> Vec<OpId> {
        vec![self.defint]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        if !cx.env.numeric {
            return Outcome::Pass;
        }
        // Already evaluated in this run.
        if cx.graph.approx(cx.graph.find(node)).is_some() {
            return Outcome::Pass;
        }
        let graph = &mut *cx.graph;
        let &[integrand, variable, lower, upper] = graph.children(node) else {
            return Outcome::Pass;
        };
        let heavy = |g: &Graph, n: NodeId| g.ops().get(g.op(n)).flags.has(OpFlags::HEAVY);
        if graph.enodes(graph.find(node)).any(|n| !heavy(graph, n)) {
            // A closed form exists; evaluating it is cheaper and exact.
            return Outcome::Pass;
        }
        let Some(x) = graph.symbol_of(variable) else {
            return Outcome::Pass;
        };
        let limit =
            |graph: &mut Graph, n: NodeId| best(graph, n).and_then(|t| graph.eval(t, cx.env));
        let (Some(a), Some(b)) = (limit(graph, lower), limit(graph, upper)) else {
            return Outcome::Pass;
        };
        let Some(term) = best(graph, integrand) else {
            return Outcome::Pass;
        };
        // Compile once: the integrand is evaluated thousands of times.
        let mut inputs = vec![x];
        let mut values = vec![0.0];
        for &(symbol, value) in cx.env.bindings() {
            if symbol != x {
                inputs.push(symbol);
                values.push(value);
            }
        }
        let tolerance = cx.env.tolerance.max(1e-13);
        let Some(compiled) = compile_nested(graph, self.defint, term, &inputs, tolerance, 0) else {
            return Outcome::Pass;
        };
        let f = |t: f64| {
            let mut args = values.clone();
            if let Some(slot) = args.first_mut() {
                *slot = t;
            }
            compiled(&args)
        };
        let (value, error) = robust_quadrature(f, a, b, tolerance, 4_000);
        if value.is_finite() && error.is_finite() {
            Outcome::Approx(Ball {
                mid: value,
                rad: error,
            })
        } else {
            Outcome::Pass
        }
    }

    fn revisit(&self) -> bool {
        // The limits or the integrand may become evaluable later.
        true
    }
}
