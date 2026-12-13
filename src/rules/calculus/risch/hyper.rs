//! Hyperexponential terms over `Q(x)`.
//!
//! An exponential or a rational power need only supply its logarithmic
//! derivative. A product `H` with `H'/H = a` can remain in its original
//! analytic representation while `(D+a)v = b` is solved over `Q(x)`. In
//! particular this is a basis-component solve for a radical extension: `D`
//! preserves each power of a Kummer generator up to a rational multiplier.
//! Additive inputs use the same method for each component, whose answers are
//! then added by linearity. Such a decomposition establishes primitives by
//! differentiation even when some components are algebraically dependent.

use std::collections::BTreeMap;
use std::collections::HashMap;
use std::collections::HashSet;

use num_traits::One;
use num_traits::Signed;
use num_traits::ToPrimitive;
use num_traits::Zero;

use super::Q;
use super::moments;
use super::rational_rde;
use crate::graph::Cx;
use crate::graph::Facts;
use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::SymbolId;
use crate::graph::op::core;
use crate::rules::calculus::algebraic_field::Frac;
use crate::rules::calculus::algebraic_term;
use crate::rules::calculus::diff::Differentiate;
use crate::rules::calculus::integrate::Functions;
use crate::rules::poly::univariate as poly;

const MAX_DEGREE: usize = 192;
const MAX_COMPONENTS: usize = 64;
const MAX_WORK: usize = 4096;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
enum Generator {
    Exp(NodeId),
    Power(NodeId),
    /// The Laurent generator exp(i*u), stored as its real angle `u`.
    Phase(NodeId),
}

/// A product in which each radical's power is in `[0, 1)`. This keeps
/// conjugate components comparable and makes their denominators explicit.
type Powers = Vec<(Generator, Q)>;
type Expansion = BTreeMap<Powers, GaussianFrac>;

#[derive(Clone, Debug, PartialEq, Eq)]
struct GaussianFrac {
    re: Frac,
    im: Frac,
}

impl GaussianFrac {
    fn real(re: Frac) -> Self {
        Self { re, im: Frac::zero() }
    }

    fn conjugate(&self) -> Self {
        Self {
            re: self.re.clone(),
            im: self.im.neg(),
        }
    }

    const fn is_zero(&self) -> bool {
        self.re.is_zero() && self.im.is_zero()
    }

    fn is_bounded(&self) -> bool {
        is_bounded(&self.re) && is_bounded(&self.im)
    }

    fn add(
        &self,
        rhs: &Self,
    ) -> Option<Self> {
        let add = |a: &Frac, b: &Frac| {
            if a.is_zero() {
                Some(b.clone())
            } else if b.is_zero() {
                Some(a.clone())
            } else {
                a.add(b)
            }
        };
        Some(Self {
            re: add(&self.re, &rhs.re)?,
            im: add(&self.im, &rhs.im)?,
        })
    }

    fn mul(
        &self,
        rhs: &Self,
    ) -> Option<Self> {
        if self.im.is_zero() {
            return rhs.scale(&self.re);
        }
        if rhs.im.is_zero() {
            return self.scale(&rhs.re);
        }
        Some(Self {
            re: checked_mul(&self.re, &rhs.re)?.sub(&checked_mul(&self.im, &rhs.im)?)?,
            im: checked_mul(&self.re, &rhs.im)?.add(&checked_mul(&self.im, &rhs.re)?)?,
        })
    }

    fn scale(
        &self,
        factor: &Frac,
    ) -> Option<Self> {
        Some(Self {
            re: checked_mul(&self.re, factor)?,
            im: checked_mul(&self.im, factor)?,
        })
    }

    fn power(
        &self,
        exponent: i64,
    ) -> Option<Self> {
        if self.im.is_zero() {
            return fraction_power(&self.re, exponent).map(Self::real);
        }
        let one = Frac::constant(Q::one());
        let mut base = if exponent < 0 {
            let norm = checked_mul(&self.re, &self.re)?.add(&checked_mul(&self.im, &self.im)?)?;
            self.conjugate().scale(&one.div(&norm)?)?
        } else {
            self.clone()
        };
        let mut result = Self::real(one);
        let mut n = exponent.unsigned_abs();
        while n > 0 {
            if n & 1 == 1 {
                result = result.mul(&base)?;
            }
            n >>= 1;
            if n > 0 {
                base = base.mul(&base)?;
            }
        }
        Some(result)
    }
}

struct Lower<'g> {
    graph: &'g Graph,
    functions: Functions,
    x: NodeId,
    memo: HashMap<NodeId, Expansion>,
    fuel: usize,
}

/// Returns a primitive assembled from exact Risch differential equations.
/// Unrecognized input, resource exhaustion or failure in any coefficient
/// equation leaves the request available to other integration algorithms.
pub(in crate::rules::calculus) fn integrate(
    cx: &mut Cx<'_>,
    functions: Functions,
    input: NodeId,
    x: NodeId,
) -> Option<NodeId> {
    solve(cx, functions, input, x, true)
}

pub(in crate::rules::calculus) fn integrate_elementary(
    cx: &mut Cx<'_>,
    functions: Functions,
    input: NodeId,
    x: NodeId,
) -> Option<NodeId> {
    solve(cx, functions, input, x, false)
}

/// A mode is independent of every other coefficient once conjugate
/// partners have been validated and the common log derivatives cached.
/// Only exact rational data are needed by the linear solver.
struct Mode {
    amplitude: Powers,
    phase: Vec<(NodeId, Q)>,
    slope: Frac,
    phase_slope: Frac,
    coefficient: GaussianFrac,
}

impl Mode {
    fn solve(
        &self,
        allow_special: bool,
    ) -> Result<Option<GaussianFrac>, ()> {
        crate::cancellation::checkpoint().map_err(|_| ())?;
        let answer = if self.phase.is_empty() {
            rational_rde::solve(&self.slope, &self.coefficient.re, MAX_DEGREE)
                .map_err(|_| ())?
                .map(GaussianFrac::real)
        } else {
            rational_rde::solve_rational_phase(
                &self.slope,
                &self.phase_slope,
                &self.coefficient.re,
                &self.coefficient.im,
                MAX_DEGREE,
            )
            .map_err(|_| ())?
            .map(|(re, im)| GaussianFrac { re, im })
        };
        // A missing rational solution can still admit an Ei, Si or Ci
        // reduction. Arithmetic and resource errors never enter that path.
        if answer.is_none()
            && !(allow_special && (self.phase.is_empty() || self.amplitude.is_empty()))
        {
            return Err(());
        }
        Ok(answer)
    }
}

fn solve(
    cx: &mut Cx<'_>,
    functions: Functions,
    input: NodeId,
    x: NodeId,
    allow_special: bool,
) -> Option<NodeId> {
    if !has_generator(cx.graph, functions, input, false) {
        return None;
    }
    let symbol = cx.graph.symbol_of(x)?;
    let mut lower = Lower::new(cx.graph, functions, x);
    let mut expansion = lower.lower(input)?;
    if expansion.keys().all(Vec::is_empty) {
        return None;
    }
    let mut logarithmic_derivatives = HashMap::new();
    let mut modes = Vec::with_capacity(expansion.len());
    while let Some((basis, coefficient)) = expansion.pop_first() {
        crate::cancellation::checkpoint().ok()?;
        let mut slope = Frac::zero();
        let mut phase_slope = Frac::zero();
        let mut phase = Vec::new();
        let mut amplitude = Vec::new();
        for &(generator, ref exponent) in &basis {
            if let std::collections::hash_map::Entry::Vacant(slot) =
                logarithmic_derivatives.entry(generator)
            {
                let value = logarithmic_derivative(cx.graph, functions, generator, x, symbol)?;
                slot.insert(value);
            }
            let term = logarithmic_derivatives
                .get(&generator)?
                .scale_poly(std::slice::from_ref(exponent))?;
            if let Generator::Phase(argument) = generator {
                phase.push((argument, exponent.clone()));
                phase_slope = phase_slope.add(&term)?;
            } else {
                amplitude.push((generator, exponent.clone()));
                slope = slope.add(&term)?;
            }
        }
        if phase.is_empty() {
            if !coefficient.im.is_zero() {
                return None;
            }
        } else {
            // Validate paired Laurent coefficients before dispatch. One
            // Gaussian solve recovers both signs of the phase.
            let conjugate = conjugate_basis(basis);
            if expansion.remove(&conjugate)? != coefficient.conjugate() {
                return None;
            }
        }
        modes.push(Mode {
            amplitude,
            phase,
            slope,
            phase_slope,
            coefficient,
        });
    }
    // Workers inherit cancellation and never construct graph nodes.
    // The ordered commit preserves the basis order and the canonical
    // orientation of each paired sine/cosine contribution.
    let answers = crate::kernels::par::try_map_indexed(modes.len(), 3, |i| {
        modes.get(i).ok_or(())?.solve(allow_special)
    })
    .ok()?;
    let mut pieces = Vec::new();
    for (mode, solution) in modes.into_iter().zip(answers) {
        crate::cancellation::checkpoint().ok()?;
        let Mode {
            amplitude,
            phase,
            coefficient,
            ..
        } = mode;
        if phase.is_empty() {
            if let Some(value) = solution {
                if !value.re.is_zero() {
                    pieces.push(render(cx.graph, amplitude, &value.re, x));
                }
            } else {
                pieces.extend(special_exp(
                    cx.graph,
                    functions,
                    amplitude,
                    &coefficient.re,
                    x,
                )?);
            }
        } else {
            let mut summands = Vec::new();
            for (argument, factor) in phase {
                if factor.is_one() {
                    summands.push(argument);
                } else {
                    let factor = algebraic_term::rat_node(cx.graph, &factor);
                    summands.push(cx.graph.node(core::MUL, &[factor, argument]));
                }
            }
            let angle = algebraic_term::add_all(cx.graph, &summands);
            let (re, im) = match solution {
                | Some(GaussianFrac { re, im }) => (re, im),
                | None => {
                    let rational_angle = Lower::new(cx.graph, functions, x).rational(angle)?;
                    let (solution, shifts) = super::ei::reduce_wave(
                        &rational_angle,
                        &[coefficient.re, coefficient.im],
                        MAX_DEGREE,
                    )?;
                    pieces.extend(render_wave_shifts(
                        cx.graph,
                        functions,
                        x,
                        &rational_angle,
                        shifts,
                    )?);
                    solution
                },
            };
            for (coefficient, operation, sign) in [(re, functions.cos, 2), (im, functions.sin, -2)]
            {
                if coefficient.is_zero() {
                    continue;
                }
                let scaled = coefficient.scale_poly(&[Q::from_integer(sign.into())])?;
                let product = render(cx.graph, amplitude.clone(), &scaled, x);
                let wave = cx.graph.node(operation, &[angle]);
                pieces.push(cx.graph.node(core::MUL, &[product, wave]));
            }
        }
    }
    Some(algebraic_term::add_all(cx.graph, &pieces))
}

fn render_wave_shifts(
    graph: &mut Graph,
    functions: Functions,
    x: NodeId,
    phase: &Frac,
    shifts: BTreeMap<Q, [Q; 2]>,
) -> Option<Vec<NodeId>> {
    let ci = graph.ops().lookup("ci")?;
    let si = graph.ops().lookup("si")?;
    let mut out = Vec::new();
    for (shift, [real, imaginary]) in shifts {
        let shifted = phase.sub(&Frac::constant(shift.clone()))?;
        let argument = algebraic_term::frac_node(graph, x, &shifted);
        // Either conjugate can be the first Laurent term. Give their
        // shifted arguments one orientation. For a definite integral
        // the open interval can already determine the argument's sign.
        let facts = graph.facts(argument);
        let reversed = facts.has(Facts::NEGATIVE)
            || (!facts.has(Facts::POSITIVE) && shifted.num.last().is_some_and(Signed::is_negative));
        let argument = if reversed {
            algebraic_term::frac_node(graph, x, &shifted.neg())
        } else {
            argument
        };
        let twice_real = &real * Q::from_integer(2.into());
        let twice_imaginary = -&imaginary * Q::from_integer(2.into());
        let a = algebraic_term::rat_node(graph, &twice_real);
        let b = algebraic_term::rat_node(graph, &twice_imaginary);
        let sine_b = if reversed {
            algebraic_term::rat_node(graph, &(-twice_imaginary))
        } else {
            b
        };
        let (cosine, sine) = if shift.is_zero() {
            (a, sine_b)
        } else {
            let at = algebraic_term::rat_node(graph, &shift);
            let cos = graph.node(functions.cos, &[at]);
            let sin = graph.node(functions.sin, &[at]);
            let sine_a = if reversed {
                a
            } else {
                algebraic_term::rat_node(graph, &(-twice_real))
            };
            let rc = super::product(graph, &[a, cos]);
            let rs = super::product(graph, &[sine_a, sin]);
            let is = super::product(graph, &[b, sin]);
            let ic = super::product(graph, &[sine_b, cos]);
            (super::sum(graph, &[rc, is]), super::sum(graph, &[rs, ic]))
        };
        if !shift.is_zero() || !real.is_zero() {
            // Ci is evaluated on the positive real argument in the
            // real model. On a regular complex chart sqrt(v²)=±v, and
            // the evenness of cosine gives the same local derivative.
            let two = graph.int(2);
            let square = graph.node(core::POW, &[argument, two]);
            let half = graph.num(Number::fraction(1, 2)?);
            let absolute = graph.node(core::POW, &[square, half]);
            let primitive = graph.node(ci, &[absolute]);
            out.push(super::product(graph, &[cosine, primitive]));
        }
        if !shift.is_zero() || !imaginary.is_zero() {
            let primitive = graph.node(si, &[argument]);
            out.push(super::product(graph, &[sine, primitive]));
        }
    }
    Some(out)
}

pub(in crate::rules::calculus) fn elementary_obstruction(
    graph: &mut Graph,
    functions: Functions,
    input: NodeId,
    x: NodeId,
) -> Option<rational_rde::RationalInconsistency> {
    let (slope, rhs) = elementary_equation(graph, functions, input, x)?;
    rational_rde::RationalInconsistency::prove(slope, rhs, MAX_DEGREE)
}

pub(in crate::rules::calculus) fn check_elementary_obstruction(
    graph: &mut Graph,
    functions: Functions,
    input: NodeId,
    x: NodeId,
    proof: &rational_rde::RationalInconsistency,
) -> bool {
    elementary_equation(graph, functions, input, x)
        .is_some_and(|(slope, rhs)| proof.check(&slope, &rhs, MAX_DEGREE))
}

/// A hyperexponential with a pole of order greater than one in H'/H dx
/// cannot be algebraic. Liouville's theorem for this exponential monomial
/// makes rational solvability of `Dv + (DH/H)v = b` necessary for an
/// elementary integral of bH. Over Q(x), failure of the finite pole and
/// degree bounded linear system also proves failure over C(x), because the
/// same equations and possible integer resonances are defined over Q.
fn elementary_equation(
    graph: &mut Graph,
    functions: Functions,
    input: NodeId,
    x: NodeId,
) -> Option<(Frac, Frac)> {
    let symbol = graph.symbol_of(x)?;
    let mut lower = Lower::new(graph, functions, x);
    let mut expansion = lower.lower(input)?;
    if expansion.len() != 1 {
        return None;
    }
    let (basis, coefficient) = expansion.pop_first()?;
    if basis.is_empty()
        || !coefficient.im.is_zero()
        || basis
            .iter()
            .any(|(generator, _)| matches!(generator, Generator::Phase(_)))
    {
        return None;
    }
    let mut slope = Frac::zero();
    for (generator, exponent) in basis {
        let term = logarithmic_derivative(graph, functions, generator, x, symbol)?;
        slope = slope.add(&term.scale_poly(&[exponent])?)?;
    }
    // At infinity a dx has order at least 2 when deg(a)>=0. At an
    // affine place the reduced denominator records the pole multiplicity.
    let at_infinity = slope.num.len() >= slope.den.len();
    let finite = poly::degree(&poly::gcd(&slope.den, &poly::derivative(&slope.den)))? > 0;
    // When every pole is simple, the absence of a nonzero admissible
    // integer multiple of H'/H is the same norm obstruction. An algebraic
    // H over C(x) would give D(Norm H)/Norm H = [C(x,H):C(x)]*DH/H.
    let nonrational_residue = !at_infinity
        && !finite
        && rational_rde::logarithmic_resonance(&Frac::zero(), &slope, MAX_DEGREE).ok()
            == Some(Some(0));
    if !at_infinity && !finite && !nonrational_residue {
        return None;
    }
    Some((slope, coefficient.re))
}

pub(in crate::rules::calculus) fn fourier_obstruction(
    graph: &mut Graph,
    functions: Functions,
    input: NodeId,
    x: NodeId,
) -> Option<rational_rde::FourierInconsistency> {
    let (phase, real, imag) = fourier_equation(graph, functions, input, x)?;
    rational_rde::FourierInconsistency::prove(phase, real, imag, MAX_DEGREE)
}

pub(in crate::rules::calculus) fn check_fourier_obstruction(
    graph: &mut Graph,
    functions: Functions,
    input: NodeId,
    x: NodeId,
    proof: &rational_rde::FourierInconsistency,
) -> bool {
    fourier_equation(graph, functions, input, x)
        .is_some_and(|(phase, real, imag)| proof.check(&phase, &real, &imag, MAX_DEGREE))
}

/// A checked elementary obstruction for a single pair of conjugate
/// Fourier components b*z + conjugate(b)/z. Once z is known transcendental,
/// a logarithmic derivative in C(x,z) is regular at z=infinity: both Dg
/// and g have at most the same degree there. Liouville's decomposition
/// consequently forces the coefficient of z in a primitive's rational
/// part to solve y'+(Dz/z)*y=b. The exact Gaussian rational solver decides
/// that equation over C(x) as well, since the finite system is defined over
/// Q(i) and extending the constants preserves its rank.
fn fourier_equation(
    graph: &mut Graph,
    functions: Functions,
    input: NodeId,
    x: NodeId,
) -> Option<(Frac, Frac, Frac)> {
    let symbol = graph.symbol_of(x)?;
    let mut lower = Lower::new(graph, functions, x);
    let mut expansion = lower.lower(input)?;
    if expansion.len() != 2 {
        return None;
    }
    let (basis, coefficient) = expansion.pop_first()?;
    if basis.is_empty()
        || expansion.remove(&conjugate_basis(basis.clone()))? != coefficient.conjugate()
    {
        return None;
    }
    let mut phase = Frac::zero();
    for (generator, exponent) in basis {
        if !matches!(generator, Generator::Phase(_)) {
            return None;
        }
        let rate = logarithmic_derivative(graph, functions, generator, x, symbol)?;
        phase = phase.add(&rate.scale_poly(&[exponent])?)?;
    }
    if !rational_rde::phase_is_transcendental(&phase, MAX_DEGREE).ok()? {
        return None;
    }
    // Choosing the conjugate mode represents the same real integrand.
    // Keep replay independent of which mode the graph happened to intern first.
    if phase.num.last().is_some_and(Signed::is_negative) {
        Some((phase.neg(), coefficient.re, coefficient.im.neg()))
    } else {
        Some((phase, coefficient.re, coefficient.im))
    }
}

fn conjugate_basis(basis: Powers) -> Powers {
    basis
        .into_iter()
        .map(|(generator, exponent)| {
            if matches!(generator, Generator::Phase(_)) {
                (generator, -exponent)
            } else {
                (generator, exponent)
            }
        })
        .collect()
}

/// Skip expensive coefficient lowering for an expression without any
/// supported generators. Each shared subterm is visited only once.
pub(in crate::rules::calculus) fn has_generator(
    graph: &Graph,
    functions: Functions,
    root: NodeId,
    radicals_only: bool,
) -> bool {
    let mut pending = vec![root];
    let mut visited = HashSet::new();
    while let Some(node) = pending.pop() {
        if !visited.insert(node) {
            continue;
        }
        let op = graph.op(node);
        if op == functions.sqrt
            || (!radicals_only && [functions.exp, functions.sin, functions.cos].contains(&op))
        {
            return true;
        }
        let children = graph.children(node);
        if op == core::POW
            && let [_, exponent] = children
            && graph
                .number_of(*exponent)
                .and_then(Number::to_rational)
                .map_or_else(
                    || graph.free_symbols(graph.find(*exponent)).is_empty(),
                    |value| !value.is_integer(),
                )
        {
            return true;
        }
        pending.extend(children);
    }
    false
}

/// Reduces a single rational exponential to an exact part and rational
/// shifts of Ei. Affine phases keep the cheaper coefficient recurrence.
fn special_exp(
    graph: &mut Graph,
    functions: Functions,
    basis: Powers,
    coefficient: &Frac,
    x: NodeId,
) -> Option<Vec<NodeId>> {
    let [(Generator::Exp(node), exponent)] = basis.as_slice() else {
        return None;
    };
    let &[argument] = graph.children(*node) else {
        return None;
    };
    let phase = Lower::new(graph, functions, x)
        .rational(argument)?
        .scale_poly(std::slice::from_ref(exponent))?;
    let (rational, residues) = ei_reduction(&phase, coefficient)?;
    let mut pieces = Vec::new();
    if !rational.is_zero() {
        pieces.push(render(graph, basis, &rational, x));
    }
    pieces.extend(render_ei(graph, functions, x, &phase, residues)?);
    Some(pieces)
}

fn ei_reduction(
    phase: &Frac,
    coefficient: &Frac,
) -> Option<(Frac, BTreeMap<Q, Q>)> {
    if let [offset, slope] = phase.num.as_slice()
        && phase.den.as_slice() == [Q::one()]
    {
        let (rational, residues) =
            rational_rde::affine_exponential(slope, coefficient, MAX_DEGREE)?;
        let shifts = residues
            .into_iter()
            .map(|(pole, residue)| (offset + slope * pole, residue));
        Some((rational, shifts.collect()))
    } else {
        super::ei::reduce(phase, coefficient, MAX_DEGREE)
    }
}

fn render_ei(
    graph: &mut Graph,
    functions: Functions,
    x: NodeId,
    phase: &Frac,
    residues: BTreeMap<Q, Q>,
) -> Option<Vec<NodeId>> {
    let ei = graph.ops().lookup("ei")?;
    let mut pieces = Vec::new();
    for (shift, residue) in residues {
        let shift_node = algebraic_term::rat_node(graph, &shift);
        let constant = graph.node(functions.exp, &[shift_node]);
        let argument = phase.sub(&Frac::constant(shift))?;
        let argument = algebraic_term::frac_node(graph, x, &argument);
        let value = graph.node(ei, &[argument]);
        let residue = algebraic_term::rat_node(graph, &residue);
        pieces.push(graph.node(core::MUL, &[residue, constant, value]));
    }
    Some(pieces)
}

/// The rational exponential special-function reducer can be evaluated
/// in a supplied algebraic coordinate as well as a graph symbol.
pub(super) fn special_rational_exponential(
    graph: &mut Graph,
    functions: Functions,
    coordinate: NodeId,
    phase: &Frac,
    density: &Frac,
) -> Option<NodeId> {
    if let Some((rational, residues)) = ei_reduction(phase, density) {
        let mut pieces = render_ei(graph, functions, coordinate, phase, residues)?;
        if !rational.is_zero() {
            let coefficient = algebraic_term::frac_node(graph, coordinate, &rational);
            let exponent = algebraic_term::frac_node(graph, coordinate, phase);
            let exp = graph.node(functions.exp, &[exponent]);
            pieces.push(super::product(graph, &[coefficient, exp]));
        }
        return Some(super::sum(graph, &pieces));
    }
    if let Some(input) = centered_moments(phase, density).or_else(|| {
        moments::root_coordinates(phase)?
            .into_iter()
            .find_map(|candidate| moment_pullback(phase, density, candidate))
    }) {
        return render_moments(graph, functions, coordinate, input);
    }
    render_combined_moments(graph, functions, coordinate, phase, density)
}

/// Laurent moments of a power phase in a rational coordinate, with
/// a reciprocal chart for negative phase powers. The exact part is
/// removed before rendering the simple pole with Ei and the regular
/// moments with entire Kummer functions.
pub(in crate::rules::calculus) fn integrate_kummer(
    cx: &mut Cx<'_>,
    functions: Functions,
    input: NodeId,
    x: NodeId,
) -> Option<NodeId> {
    let mut lower = Lower::new(cx.graph, functions, x);
    let mut expansion = lower.lower(input)?;
    if expansion.len() != 1 {
        return None;
    }
    let (basis, coefficient) = expansion.pop_first()?;
    let [(Generator::Exp(node), exponent)] = basis.as_slice() else {
        return None;
    };
    if !coefficient.im.is_zero() {
        return None;
    }
    let &[parameter] = cx.graph.children(*node) else {
        return None;
    };
    let phase = lower
        .rational(parameter)?
        .scale_poly(std::slice::from_ref(exponent))?;
    if let Some(input) = centered_moments(&phase, &coefficient.re)
        .or_else(|| pulled_moments(&mut lower, parameter, &phase, &coefficient.re))
    {
        return render_moments(cx.graph, functions, x, input);
    }
    render_combined_moments(cx.graph, functions, x, &phase, &coefficient.re)
}

fn render_combined_moments(
    graph: &mut Graph,
    functions: Functions,
    x: NodeId,
    phase: &Frac,
    density: &Frac,
) -> Option<NodeId> {
    let reduction = moments::reduce_combined(phase, density, MAX_DEGREE)?;
    let mut pieces = render_ei(graph, functions, x, phase, reduction.shifts)?;
    if !reduction.exact.is_zero() {
        let coefficient = algebraic_term::frac_node(graph, x, &reduction.exact);
        let exponent = algebraic_term::frac_node(graph, x, phase);
        let exp = graph.node(functions.exp, &[exponent]);
        pieces.push(super::product(graph, &[coefficient, exp]));
    }
    for (family, coefficients) in reduction.families {
        pieces.push(render_moments(
            graph,
            functions,
            x,
            MomentInput {
                coordinate: family.coordinate,
                rate: family.rate,
                offset: family.offset,
                degree: family.degree,
                coefficients,
            },
        )?);
    }
    Some(super::sum(graph, &pieces))
}

fn render_moments(
    graph: &mut Graph,
    functions: Functions,
    x: NodeId,
    input: MomentInput,
) -> Option<NodeId> {
    let operator = graph.ops().lookup("hyper1f1")?;
    let MomentInput {
        coordinate,
        rate,
        offset,
        degree,
        coefficients,
    } = input;
    let n = Q::from_integer(degree.into());
    let divisor = &n * &rate;
    let (elementary, residual) = moments::laurent_reduction(&coefficients, &divisor, degree)?;

    let variable = algebraic_term::frac_node(graph, x, &coordinate);
    let variable_to_n = signed_power(graph, variable, degree);
    let rate = algebraic_term::rat_node(graph, &rate);
    let argument = super::product(graph, &[rate, variable_to_n]);
    let constant_exponent = algebraic_term::rat_node(graph, &offset);
    let amplitude = graph.node(functions.exp, &[constant_exponent]);
    let mut pieces = Vec::new();
    if !elementary.is_empty() {
        let terms: Vec<NodeId> = elementary
            .iter()
            .map(|(&power, coefficient)| {
                let term = signed_power(graph, variable, power);
                let scale = algebraic_term::rat_node(graph, coefficient);
                super::product(graph, &[scale, term])
            })
            .collect();
        let polynomial = super::sum(graph, &terms);
        let exp = graph.node(functions.exp, &[argument]);
        pieces.push(super::product(graph, &[polynomial, exp]));
    }
    for (m, coefficient) in residual {
        if m == -1 {
            let ei = graph.ops().lookup("ei")?;
            let value = graph.node(ei, &[argument]);
            let scale = algebraic_term::rat_node(graph, &(coefficient / &n));
            pieces.push(super::product(graph, &[scale, value]));
        } else {
            let power = m.checked_add(1)?;
            let a = Q::new(power.into(), degree.into());
            let b = &a + Q::one();
            let a = algebraic_term::rat_node(graph, &a);
            let b = algebraic_term::rat_node(graph, &b);
            let value = graph.node(operator, &[a, b, argument]);
            let moment = signed_power(graph, variable, power);
            let scale =
                algebraic_term::rat_node(graph, &(coefficient / Q::from_integer(power.into())));
            pieces.push(super::product(graph, &[scale, moment, value]));
        }
    }
    let primitive = super::sum(graph, &pieces);
    Some(super::product(graph, &[amplitude, primitive]))
}

struct MomentInput {
    coordinate: Frac,
    rate: Q,
    offset: Q,
    degree: i64,
    coefficients: moments::Laurent,
}

fn centered_moments(
    phase: &Frac,
    input: &Frac,
) -> Option<MomentInput> {
    let moments::Phase {
        center,
        rate,
        offset,
        degree,
        reciprocal,
    } = moments::centered_phase(phase)?;
    let relative = moments::translate(&input.num, &center);
    let denominator = moments::translate(&input.den, &center);
    let shift = i64::try_from(poly::degree(&denominator)?).ok()?;
    if denominator.iter().filter(|value| !value.is_zero()).count() != 1 {
        return None;
    }
    let div = denominator.last()?;
    let coefficients = relative
        .iter()
        .enumerate()
        .filter(|(_, c)| !c.is_zero())
        .map(|(power, coefficient)| {
            Some((
                i64::try_from(power).ok()?.checked_sub(shift)?,
                coefficient / div,
            ))
        })
        .collect::<Option<moments::Laurent>>()?;
    let coordinate = Frac::polynomial(&[-center, Q::one()]);
    let degree = if reciprocal {
        -degree
    } else {
        degree
    };
    make_moment_input(coordinate, rate, offset, degree, coefficients)
}

fn pulled_moments(
    lower: &mut Lower<'_>,
    root: NodeId,
    phase: &Frac,
    input: &Frac,
) -> Option<MomentInput> {
    const MAX_CANDIDATES: usize = 12;
    let mut candidates = Vec::new();
    let mut pending = vec![root];
    let mut seen = HashSet::new();
    while let Some(node) = pending.pop() {
        if !seen.insert(node) {
            continue;
        }
        let children = lower.graph.children(node);
        if lower.graph.op(node) == core::POW
            && let [base, exponent] = children
            && lower
                .graph
                .number_of(*exponent)
                .and_then(Number::to_i64)
                .is_some_and(|degree| degree.unsigned_abs() > 1)
            && !candidates.contains(base)
        {
            candidates.push(*base);
            if candidates.len() == MAX_CANDIDATES {
                break;
            }
        }
        pending.extend(children);
    }
    candidates.push(root);
    for candidate in candidates {
        crate::cancellation::checkpoint().ok()?;
        let Some(coordinate) = lower.rational(candidate) else {
            continue;
        };
        if let Some(result) = moment_pullback(phase, input, coordinate) {
            return Some(result);
        }
    }
    for coordinate in moments::root_coordinates(phase)? {
        crate::cancellation::checkpoint().ok()?;
        if let Some(result) = moment_pullback(phase, input, coordinate) {
            return Some(result);
        }
    }
    None
}

fn moment_pullback(
    phase: &Frac,
    input: &Frac,
    coordinate: Frac,
) -> Option<MomentInput> {
    let mut phase = moments::pullback(phase, &coordinate)?;
    let offset = phase.remove(&0).unwrap_or_else(Q::zero);
    let (degree, rate) = phase.pop_first()?;
    if !phase.is_empty() {
        return None;
    }
    let ratio = input.div(&coordinate.derivative()?)?;
    let coefficients = moments::pullback(&ratio, &coordinate)?;
    make_moment_input(coordinate, rate, offset, degree, coefficients)
}

fn make_moment_input(
    coordinate: Frac,
    rate: Q,
    offset: Q,
    degree: i64,
    coefficients: moments::Laurent,
) -> Option<MomentInput> {
    if degree > 0 {
        return Some(MomentInput {
            coordinate,
            rate,
            offset,
            degree,
            coefficients,
        });
    }
    // z=1/u, so u^m du = -z^(-m-2) dz.
    let coordinate = Frac::constant(Q::one()).div(&coordinate)?;
    let coefficients = coefficients
        .into_iter()
        .map(|(m, c)| Some((m.checked_neg()?.checked_sub(2)?, -c)))
        .collect::<Option<_>>()?;
    Some(MomentInput {
        coordinate,
        rate,
        offset,
        degree: degree.checked_neg()?,
        coefficients,
    })
}

fn signed_power(
    graph: &mut Graph,
    root: NodeId,
    exponent: i64,
) -> NodeId {
    let index = graph.int(exponent);
    graph.node(core::POW, &[root, index])
}

fn logarithmic_derivative(
    graph: &mut Graph,
    functions: Functions,
    generator: Generator,
    x: NodeId,
    symbol: SymbolId,
) -> Option<Frac> {
    match generator {
        | Generator::Exp(node) => {
            let &[arg] = graph.children(node) else {
                return None;
            };
            let derivative = Differentiate { diff: functions.diff }.derive(graph, arg, symbol, x);
            Lower::new(graph, functions, x).rational(derivative)
        },
        | Generator::Power(base) => {
            let a = Lower::new(graph, functions, x).rational(base)?;
            a.derivative()?.div(&a)
        },
        | Generator::Phase(argument) => {
            let derivative =
                Differentiate { diff: functions.diff }.derive(graph, argument, symbol, x);
            Lower::new(graph, functions, x).rational(derivative)
        },
    }
}

impl<'g> Lower<'g> {
    fn new(
        graph: &'g Graph,
        functions: Functions,
        x: NodeId,
    ) -> Self {
        Self {
            graph,
            functions,
            x,
            memo: HashMap::new(),
            fuel: MAX_WORK,
        }
    }

    fn spend(
        &mut self,
        work: usize,
    ) -> Option<()> {
        self.fuel = self.fuel.checked_sub(work)?;
        if self.fuel.is_multiple_of(64) {
            crate::cancellation::checkpoint().ok()?;
        }
        Some(())
    }

    fn rational(
        &mut self,
        node: NodeId,
    ) -> Option<Frac> {
        let expansion = self.lower(node)?;
        if expansion.is_empty() {
            Some(Frac::zero())
        } else if expansion.len() == 1 {
            let value = expansion.get(&Powers::new())?;
            value.im.is_zero().then(|| value.re.clone())
        } else {
            None
        }
    }

    fn lower(
        &mut self,
        node: NodeId,
    ) -> Option<Expansion> {
        if let Some(expansion) = self.memo.get(&node) {
            return Some(expansion.clone());
        }
        self.spend(1)?;
        let expansion = if let Some(value) = self.graph.number_of(node) {
            constant(Frac::constant(value.to_rational()?))
        } else if node == self.x {
            constant(Frac::polynomial(&[Q::zero(), Q::one()]))
        } else {
            let op = self.graph.op(node);
            // The input graph remains immutable during lowering. Copy only
            // these handles to keep recursive arithmetic independent of it.
            let children = self.graph.children(node).to_vec();
            match op {
                | core::ADD => {
                    let mut sum = Expansion::new();
                    for child in children {
                        for (basis, value) in self.lower(child)? {
                            add(&mut sum, basis, value)?;
                        }
                    }
                    sum
                },
                | core::MUL => {
                    let mut product = constant(Frac::constant(Q::one()));
                    for child in children {
                        let term = self.lower(child)?;
                        product = self.multiply(&product, &term)?;
                    }
                    product
                },
                | core::POW => {
                    let [base, exponent] = children[..] else {
                        return None;
                    };
                    let exponent = if let Some(value) = self.graph.number_of(exponent) {
                        value.to_rational()?
                    } else {
                        let value = self.rational(exponent)?;
                        match (value.num.as_slice(), value.den.as_slice()) {
                            | ([], _) => Q::zero(),
                            | ([a], [b]) => a / b,
                            | _ => return None,
                        }
                    };
                    if exponent.is_integer() {
                        let argument = self.lower(base)?;
                        self.power(argument, exponent.to_integer().to_i64()?)?
                    } else {
                        self.radical(base, exponent)?
                    }
                },
                | op if op == self.functions.sqrt => {
                    let [base] = children[..] else { return None };
                    self.radical(base, Q::new(1.into(), 2.into()))?
                },
                | op if op == self.functions.exp => {
                    Expansion::from([(
                        vec![(Generator::Exp(node), Q::one())],
                        GaussianFrac::real(Frac::constant(Q::one())),
                    )])
                },
                | op if op == self.functions.cos || op == self.functions.sin => {
                    let [argument] = children[..] else {
                        return None;
                    };
                    let half = Frac::constant(Q::new(1.into(), 2.into()));
                    let positive = if op == self.functions.cos {
                        GaussianFrac::real(half)
                    } else {
                        GaussianFrac {
                            re: Frac::zero(),
                            im: half.neg(),
                        }
                    };
                    let phase = Generator::Phase(argument);
                    Expansion::from([
                        (vec![(phase, Q::one())], positive.clone()),
                        (vec![(phase, -Q::one())], positive.conjugate()),
                    ])
                },
                | _ => return None,
            }
        };
        self.memo.insert(node, expansion.clone());
        Some(expansion)
    }

    fn radical(
        &mut self,
        base: NodeId,
        exponent: Q,
    ) -> Option<Expansion> {
        let radicand = self.rational(base)?;
        if radicand.is_zero() {
            return None;
        }
        let basis = vec![(Generator::Power(base), exponent)];
        self.normalized(basis, GaussianFrac::real(Frac::constant(Q::one())))
            .map(|(basis, value)| Expansion::from([(basis, value)]))
    }

    fn power(
        &mut self,
        mut base: Expansion,
        exponent: i64,
    ) -> Option<Expansion> {
        if base.len() == 1 {
            let (mut basis, value) = base.pop_first()?;
            let scale = Q::from_integer(exponent.into());
            for (_, power) in &mut basis {
                *power *= &scale;
            }
            let (basis, value) = self.normalized(basis, value.power(exponent)?)?;
            return Some(Expansion::from([(basis, value)]));
        }
        let mut exponent = u64::try_from(exponent).ok()?;
        let mut result = constant(Frac::constant(Q::one()));
        while exponent > 0 {
            if exponent & 1 == 1 {
                result = self.multiply(&result, &base)?;
            }
            exponent >>= 1;
            if exponent > 0 {
                base = self.multiply(&base, &base)?;
            }
        }
        Some(result)
    }

    fn multiply(
        &mut self,
        a: &Expansion,
        b: &Expansion,
    ) -> Option<Expansion> {
        self.spend(a.len().checked_mul(b.len())?)?;
        let mut result = Expansion::new();
        for (lhs, a) in a {
            for (rhs, b) in b {
                let value = a.mul(b)?;
                let mut powers: BTreeMap<_, _> = lhs.iter().cloned().collect();
                for (generator, exponent) in rhs {
                    *powers.entry(*generator).or_default() += exponent;
                }
                let (basis, value) = self.normalized(powers.into_iter().collect(), value)?;
                add(&mut result, basis, value)?;
            }
        }
        Some(result)
    }

    fn normalized(
        &mut self,
        mut basis: Powers,
        mut value: GaussianFrac,
    ) -> Option<(Powers, GaussianFrac)> {
        for (generator, exponent) in &mut basis {
            if let Generator::Power(base) = generator {
                let integer = exponent.floor();
                if !integer.is_zero() {
                    let rational = self.rational(*base)?;
                    value =
                        value.scale(&fraction_power(&rational, integer.to_integer().to_i64()?)?)?;
                    *exponent -= integer;
                }
            }
        }
        basis.retain(|(_, e)| !e.is_zero());
        Some((basis, value))
    }
}

fn constant(value: Frac) -> Expansion {
    if value.is_zero() {
        Expansion::new()
    } else {
        Expansion::from([(Powers::new(), GaussianFrac::real(value))])
    }
}

fn add(
    result: &mut Expansion,
    basis: Powers,
    value: GaussianFrac,
) -> Option<()> {
    if !value.is_bounded() {
        return None;
    }
    if let Some(old) = result.get(&basis) {
        let sum = old.add(&value)?;
        if sum.is_zero() {
            result.remove(&basis);
        } else if sum.is_bounded() {
            result.insert(basis, sum);
        } else {
            return None;
        }
    } else if !value.is_zero() {
        if result.len() >= MAX_COMPONENTS {
            return None;
        }
        result.insert(basis, value);
    }
    Some(())
}

fn fraction_power(
    value: &Frac,
    exponent: i64,
) -> Option<Frac> {
    let one = Frac::constant(Q::one());
    let mut n = exponent.unsigned_abs();
    let mut result = one.clone();
    let mut base = if exponent < 0 {
        one.div(value)?
    } else {
        value.clone()
    };
    while n > 0 {
        if n & 1 == 1 {
            result = checked_mul(&result, &base)?;
        }
        n >>= 1;
        if n > 0 {
            base = checked_mul(&base, &base)?;
        }
    }
    Some(result)
}

fn checked_mul(
    a: &Frac,
    b: &Frac,
) -> Option<Frac> {
    if a.is_zero() || b.is_zero() {
        return Some(Frac::zero());
    }
    let out = a.mul(b)?;
    is_bounded(&out).then_some(out)
}

fn is_bounded(value: &Frac) -> bool {
    value.num.len().max(value.den.len()).saturating_sub(1) <= MAX_DEGREE
}

fn render(
    graph: &mut Graph,
    basis: Powers,
    solution: &Frac,
    x: NodeId,
) -> NodeId {
    let mut nodes = Vec::with_capacity(basis.len().saturating_add(1));
    if solution.num.as_slice() != [Q::one()] || solution.den.as_slice() != [Q::one()] {
        nodes.push(algebraic_term::frac_node(graph, x, solution));
    }
    for (generator, exponent) in basis {
        let (base, power) = match generator {
            | Generator::Exp(node) if exponent.is_one() => {
                nodes.push(node);
                continue;
            },
            | Generator::Exp(node) | Generator::Power(node) => (node, exponent),
            | Generator::Phase(_) => unreachable!("only amplitude generators reach rendering"),
        };
        let power = graph.num(Number::rat(power));
        nodes.push(graph.node(core::POW, &[base, power]));
    }
    super::product(graph, &nodes)
}
