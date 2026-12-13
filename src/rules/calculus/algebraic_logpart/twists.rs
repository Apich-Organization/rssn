//! Logarithmic integration by rational quadratic twists of a hyperelliptic
//! curve. Each square class of odd residues gets its own rank-two ideal.
//! The compositum of the quadratic constant fields is never formed.
//!
//! The input H/S dx/y has only simple poles. At a finite pole w dividing S
//! the residues are ±H/(S' y). Let δ be the square of a common unit of the
//! residues in one class, and k their positive integral multiplicities.
//! On Z²=δD, the residue +k sqrt(δ) selects Z=H/(k S') mod w. A principal
//! multiple n of the signed divisor yields a log argument (P+ZQ)/T, where
//! T=∏ w^(nk) and P²−δDQ² is a nonzero constant times T². The final
//! differential is checked as a rational function, including any component
//! holomorphic everywhere, before expressions enter the graph.

#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    clippy::single_call_fn,
    reason = "bounded degrees and rank-two polynomial coordinates in exact field arithmetic"
)]

mod lattice;
mod spectrum;

use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational as Q;
use num_traits::One;
use num_traits::Signed;
use num_traits::ToPrimitive;
use num_traits::Zero;

use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::op::core;
use crate::rules::poly::univariate;
use crate::rules::poly::univariate::QPoly;

use super::Frac;
use super::field;
use super::term;

/// Bound the degree of the *whole* denominator, including all
/// multiplicities. This allows high torsion orders on small supports.
const MAX_DEGREE: usize = 96;
const MAX_BITS: u64 = 8192;

fn bounded(poly: &[Q]) -> bool {
    poly.iter()
        .all(|c| c.numer().bits().max(c.denom().bits()) <= MAX_BITS)
}

fn integer(n: usize) -> Q {
    Q::from_integer(BigInt::from(n))
}

struct Branch<E> {
    factor: Vec<E>,
    root: Vec<E>,
    order: usize,
}

/// t^width p(1/t), retaining the vanishing order at t=0.
fn reverse(
    p: &[Q],
    width: usize,
) -> Option<QPoly> {
    if p.len() > width + 1 {
        return None;
    }
    let mut result = p.to_vec();
    result.resize(width + 1, Q::zero());
    result.reverse();
    Some(super::trim(result))
}

/// p(x+a).
fn shift(
    p: &[Q],
    a: &Q,
) -> QPoly {
    let mut result = Vec::new();
    let linear = [a.clone(), Q::one()];
    for c in p.iter().rev() {
        result = field::add(&field::mul(&result, &linear), std::slice::from_ref(c));
    }
    result
}

struct Chart {
    curve: QPoly,
    form: Frac,
    center: Option<Q>,
}

impl Chart {
    /// An even-degree infinity with a pole becomes t=0 by x=a+1/t,
    /// Y=t^m y. The sign in the numerator comes from dx=−dt/t².
    /// The new infinity is regular by the choice of a.
    fn new(
        d: &[Q],
        form: &Frac,
    ) -> Option<Self> {
        let n = field::degree(d)?;
        let s = field::degree(&form.den)?;
        let h = field::degree(&form.num)?;
        let m = n.div_ceil(2);
        if n < 3
            || m > MAX_DEGREE
            || s > MAX_DEGREE
            || h >= s + m
            || [d, &form.num, &form.den].into_iter().any(|p| !bounded(p))
            || field::gcd(d, &field::derivative(d)).len() != 1
            || field::gcd(&form.den, d).len() != 1
        {
            return None;
        }
        if h < s + m - 1 {
            return Some(Self {
                curve: d.to_vec(),
                form: form.clone(),
                center: None,
            });
        }
        // At an odd-degree infinity all odd differential pole orders
        // are even, hence the leading term here is of the second kind.
        if n % 2 == 1 || s == MAX_DEGREE {
            return None;
        }
        let center = (0..=s + n).map(integer).find(|a| {
            !univariate::eval(d, a).is_zero() && !univariate::eval(&form.den, a).is_zero()
        })?;
        let transform = |p: &[Q], width| reverse(&shift(p, &center), width);
        let curve = transform(d, 2 * m)?;
        let num = field::neg(&transform(&form.num, s + m - 1)?);
        let den = transform(&form.den, s + 1)?;
        Some(Self {
            curve,
            form: Frac::new(&num, &den)?,
            center: Some(center),
        })
    }

    /// Clear the chart denominator symbolically. The returned expressions
    /// contain no spurious 1/(x−a) at the regular center.
    fn restore(
        &self,
        polynomial: &[Q],
        width: usize,
    ) -> Option<QPoly> {
        if let Some(center) = &self.center {
            Some(shift(&reverse(polynomial, width)?, &(-center)))
        } else {
            Some(polynomial.to_vec())
        }
    }

    fn classes(&self) -> Option<Vec<Class>> {
        let Frac { num, den } = &self.form;
        if den.len() <= 1 {
            return None;
        }
        let inverse = field::inverse_mod(&field::derivative(den), den)?;
        let scaled = field::rem(&field::mul(num, &inverse), den)?;
        let square = field::rem(&field::mul(&scaled, &scaled), den)?;
        let variance = field::rem(
            &field::mul(&square, &field::inverse_mod(&self.curve, den)?),
            den,
        )?;
        let mut classes: Vec<Class> = Vec::new();
        for (w, value) in spectrum::blocks(&variance, den)? {
            crate::cancellation::checkpoint().ok()?;
            if value.is_zero() {
                return None;
            }
            let scaled_residue = field::rem(&scaled, &w)?;
            let selected = classes.iter().enumerate().find_map(|(i, class)| {
                let ratio = field::rational_sqrt(&(&value / &class.square))?;
                Some((i, ratio))
            });
            let (class, ratio) = if let Some((i, ratio)) = selected {
                (classes.get_mut(i)?, ratio)
            } else {
                classes.push(Class {
                    square: value,
                    sites: Vec::new(),
                });
                (classes.last_mut()?, Q::one())
            };
            class.sites.push(Site {
                factor: w,
                scaled_residue,
                ratio,
            });
        }
        Some(classes)
    }
}

struct Site {
    factor: QPoly,
    /// H/S' in the residue field, including the orientation.
    scaled_residue: QPoly,
    /// Positive rational magnitude relative to the first site.
    ratio: Q,
}

struct Class {
    square: Q,
    sites: Vec<Site>,
}

impl Class {
    fn solve(
        self,
        chart: &Chart,
    ) -> Option<Witness> {
        let mut numerator = BigInt::zero();
        let mut denominator = BigInt::one();
        for site in &self.sites {
            numerator = numerator.gcd(site.ratio.numer());
            denominator = denominator.lcm(site.ratio.denom());
        }
        let unit = Q::new(numerator, denominator);
        if unit.is_zero() {
            return None;
        }
        let delta = self.square * &unit * &unit;
        let square = field::scale(&chart.curve, &delta);
        let mut branches = Vec::new();
        let mut degree = 0usize;
        for site in self.sites {
            let ratio = site.ratio / &unit;
            if !ratio.is_integer() {
                return None;
            }
            let order = ratio.to_integer().to_usize()?;
            degree = degree.checked_add(field::degree(&site.factor)?.checked_mul(order)?)?;
            if degree > MAX_DEGREE || order == 0 {
                return None;
            }
            let root = field::scale(&site.scaled_residue, &ratio.recip());
            let defect = field::sub(&field::mul(&root, &root), &square);
            if !field::rem(&defect, &site.factor)?.is_empty() {
                return None;
            }
            branches.push(Branch {
                factor: site.factor,
                root,
                order,
            });
        }
        let (multiple, [p, q]) = lattice::principal(&square, &branches, degree)?;
        let width = multiple * degree;
        let mut t = vec![Q::one()];
        for branch in branches {
            let e = u32::try_from(multiple * branch.order).ok()?;
            t = field::mul(&t, &field::pow(&branch.factor, e));
        }
        Some(Witness {
            p: chart.restore(&p, width)?,
            q: chart.restore(&q, width.checked_sub(square.len() / 2)?)?,
            t: chart.restore(&t, width)?,
            delta,
            multiple: integer(multiple),
        })
    }
}

/// A constant-norm log argument and its multiplier.
pub(super) struct Witness {
    p: QPoly,
    q: QPoly,
    t: QPoly,
    delta: Q,
    multiple: Q,
}

impl Witness {
    /// sqrt(δ)/n d log((P+sqrt(δ)y Q)/T), in units of dx/y.
    /// The norm relation annihilates the even part exactly.
    fn slope(
        &self,
        d: &[Q],
    ) -> Option<Frac> {
        let Self {
            p,
            q,
            t,
            delta,
            multiple,
        } = self;
        let norm = field::sub(
            &field::mul(p, p),
            &field::scale(&field::mul(d, &field::mul(q, q)), delta),
        );
        let ratio = field::div_exact(&norm, &field::mul(t, t))?;
        if ratio.len() != 1 || ratio.first()?.is_zero() {
            return None;
        }
        let wronskian = field::sub(
            &field::mul(p, &field::derivative(q)),
            &field::mul(q, &field::derivative(p)),
        );
        let tail = field::scale(
            &field::mul(&field::derivative(d), &field::mul(p, q)),
            &integer(2).recip(),
        );
        let numerator = field::add(&field::mul(d, &wronskian), &tail);
        Frac::new(&field::scale(&numerator, &(delta / multiple)), &norm)
    }

    /// Render the selected real branch of the exact primitive.
    pub(super) fn render(
        &self,
        graph: &mut Graph,
        x: NodeId,
        y: NodeId,
        d: &[Q],
    ) -> Option<NodeId> {
        let p = term::poly_node(graph, x, &self.p);
        let q = term::poly_node(graph, x, &self.q);
        let square = self.delta.abs();
        let beta = if let Some(root) = field::rational_sqrt(&square) {
            term::rat_node(graph, &root)
        } else {
            let literal = term::rat_node(graph, &square);
            term::sqrt_node(graph, literal)
        };
        let product = graph.node(core::MUL, &[beta, y, q]);
        let (function, sign) = if self.delta.is_positive() {
            let sum = graph.node(core::ADD, &[p, product]);
            let t = term::poly_node(graph, x, &self.t);
            let argument = term::div_node(graph, sum, t);
            (term::log_node(graph, argument)?, Q::one())
        } else if chart_safe(&self.p, d)? {
            // iβ d log(P+iβyQ) contributes −β d atan(βyQ/P).
            let argument = term::div_node(graph, product, p);
            (term::atan_node(graph, argument)?, -Q::one())
        } else if chart_safe(&self.q, d)? {
            let argument = term::div_node(graph, p, product);
            (term::atan_node(graph, argument)?, Q::one())
        } else {
            // No single real arctangent chart is regular on y²>0.
            return None;
        };
        let scale = term::rat_node(graph, &(sign / &self.multiple));
        Some(graph.node(core::MUL, &[scale, beta, function]))
    }
}

/// Signed remainder chain at ±infinity for the Tarski query
/// Σ_{f(a)=0} sign(g(a)), with f square-free. The chain is streamed.
fn query(
    f: &[Q],
    g: &[Q],
) -> Option<i64> {
    let mut a = f.to_vec();
    let mut b = field::rem(&field::mul(&field::derivative(f), g), f)?;
    let mut result = 0;
    while !b.is_empty() {
        crate::cancellation::checkpoint().ok()?;
        if !bounded(&b) {
            return None;
        }
        let opposite = a.last()?.is_negative() != b.last()?.is_negative();
        let odd = (a.len() % 2) != (b.len() % 2);
        result += i64::from(opposite ^ odd) - i64::from(opposite);
        let remainder = field::neg(&field::rem(&a, &b)?);
        a = b;
        b = remainder;
    }
    Some(result)
}

/// Decide whether the removed factor s is negative everywhere on
/// {D > 0, s != 0}. Return None if a single choice of sheet cannot be
/// justified. Between consecutive real roots of rad(sD), Rolle gives
/// a root of its derivative. No such root can be a root of sD.
/// Consequently four Tarski queries on the square-free derivative
/// sample every bounded sign cell, and leading terms cover the two tails.
pub(in crate::rules::calculus) fn negative_sheet(
    s: &[Q],
    d: &[Q],
) -> Option<bool> {
    let product = field::mul(s, d);
    let distinct = field::div_exact(
        &product,
        &field::gcd(&product, &field::derivative(&product)),
    )?;
    let stationary = field::derivative(&distinct);
    let sample = field::div_exact(
        &stationary,
        &field::gcd(&stationary, &field::derivative(&stationary)),
    )?;
    let (mut positive, mut negative) = if sample.len() > 1 {
        // At a sample, (1+sgn D)(1±sgn s) is either 0 or 4.
        let total = query(&sample, &[Q::one()])? + query(&sample, d)?;
        let signed = query(&sample, s)? + query(&sample, &product)?;
        (total + signed > 0, total - signed > 0)
    } else {
        (false, false)
    };
    for left in [false, true] {
        let below =
            |poly: &[Q]| Some(poly.last()?.is_negative() ^ (left && field::degree(poly)? % 2 == 1));
        if !below(d)? {
            if below(s)? {
                negative = true;
            } else {
                positive = true;
            }
        }
    }
    (positive != negative).then_some(negative)
}

/// Number of real roots on D>0 equals (TaQ(1)+TaQ(D))/2 after removing
/// the branch points. A zero denominator there would introduce a jump
/// into a definite integral computed by endpoint subtraction.
fn chart_safe(
    p: &[Q],
    d: &[Q],
) -> Option<bool> {
    if p.is_empty() {
        return Some(false);
    }
    let distinct = field::div_exact(p, &field::gcd(p, &field::derivative(p)))?;
    let f = field::div_exact(&distinct, &field::gcd(&distinct, d))?;
    Some(query(&f, &[Q::one()])? + query(&f, d)? == 0)
}

/// Recover and differentiate every independent residue direction.
pub(super) fn recover(
    d: &[Q],
    form: &Frac,
) -> Option<Vec<Witness>> {
    let chart = Chart::new(d, form)?;
    let mut sum = Frac::zero();
    let mut witnesses = Vec::new();
    for class in chart.classes()? {
        let witness = class.solve(&chart)?;
        sum = sum.add(&witness.slope(d)?)?;
        witnesses.push(witness);
    }
    (sum == *form).then_some(witnesses)
}
