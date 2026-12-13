//! Cylindrical algebraic decomposition by exact projection and lifting.
//!
//! The decomposition is built over the variables in the order given (the
//! last variable is eliminated first and lifted last). Its
//! initial projection for sampling and quantifier elimination uses all
//! coefficients of each polynomial in the eliminated variable, the
//! resultant with its derivative (the discriminant up to
//! a factor of the leading coefficient), and the pairwise resultants. The
//! set is projected recursively down to one variable. If lifting detects a
//! degree drop or nullification, the entire tower is rebuilt with Collins
//! reducta, charging both passes to the same step budget.
//!
//! Lifting evaluates the projection polynomials at an exact algebraic
//! sample point of the lower-dimensional cell, isolates the real roots of
//! the resulting one-variable polynomial over the sample point's number
//! field (see [`super::qe_field`]), and builds one section cell on every root
//! and one sector cell between consecutive roots (and outside the first and
//! last one). Sectors are sampled at rational points, which keeps the field
//! degree as small as possible. Every sample point is exact: its coordinates
//! live in a single number field `Q(theta)` and are represented as
//! polynomials in `theta`.
//!
//! Nullification is handled by skipping a projection polynomial whose value
//! at the sample point is identically zero: by sign invariance of the
//! projection, it then vanishes on the whole cylinder over the cell, so it
//! imposes no section there.
//!
//! All growth is bounded ([`CadLimits`]): the number of projection
//! polynomials per level and over the whole tower, the number of cells, the
//! degree of a fibre polynomial, the size of a number field and the number of
//! projection/lifting steps. There is no fixed variable limit; a decomposition
//! has one level per variable and is truncated only when a resource budget is
//! exhausted. Exhausting a bound returns `None`, which the callers turn into
//! an unevaluated request, never into a wrong answer.

#![allow(
    clippy::missing_const_for_fn,
    clippy::must_use_candidate,
    clippy::option_if_let_else,
    clippy::redundant_pub_crate,
    clippy::single_call_fn,
    reason = "factored helper for readability"
)]

use std::cell::Cell as Counter;

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

use crate::graph::Number;
use crate::rules::poly::multifactor;
use crate::rules::poly::repr::Poly as ReprPoly;

use super::qe_alg as alg;
use super::qe_alg::RealAlg;
use super::qe_field::Elem;
use super::qe_field::Field;
use super::qe_field::f_degree;
use super::qe_field::f_divrem;
use super::qe_field::f_eval;
use super::qe_field::f_eval_rational;
use super::qe_field::f_gcd;
use super::qe_field::f_isolate;
use super::qe_field::f_mul;
use super::qe_field::f_square_free;
use super::qe_poly::MPoly;

/// Resource limits of a decomposition.
///
/// The number of variables is not limited: a decomposition has one level per
/// variable, and its size is controlled by the projection, cell and step
/// budgets instead. Every budget counts work or objects, so a formula with
/// many variables but a genuinely small decomposition is decided, while a
/// large one exhausts a budget and leaves the request unevaluated.
#[derive(Clone, Debug)]
pub(crate) struct CadLimits {
    /// Largest number of projection polynomials per level.
    pub projection: usize,
    /// Largest number of projection polynomials over the whole tower.
    pub projection_total: usize,
    /// Largest number of cells (leaves plus intermediate cells).
    pub cells: usize,
    /// Largest degree of a one-variable fibre polynomial.
    pub degree: u32,
    /// Largest number of terms of a projection polynomial.
    pub terms: usize,
    /// Largest degree of a number field.
    pub field_degree: usize,
    /// Largest number of projection and lifting steps in one request.
    pub steps: usize,
    /// The steps already spent. Reset only by constructing a new value, so
    /// the budget is shared by every block of one request.
    spent: Counter<usize>,
}

impl Default for CadLimits {
    fn default() -> Self {
        Self {
            projection: 512,
            projection_total: 8_192,
            cells: 50_000,
            degree: 64,
            terms: 50_000,
            field_degree: 96,
            steps: 2_000_000,
            spent: Counter::new(0),
        }
    }
}

impl CadLimits {
    /// Charges one projection or lifting step, returning `None` when the
    /// step budget is exhausted.
    fn spend(&self) -> Option<()> {
        let spent = self.spent.get().saturating_add(1);
        self.spent.set(spent);
        (spent <= self.steps).then_some(())
    }
}

/// Projection operator used to construct a CAD tower.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CadProjectionKind {
    /// `McCallum`'s reduced projection (leading coefficients, discriminants, pairwise resultants).
    McCallum,
    /// Hong's projection (all coefficients, discriminants, pairwise resultants).
    Hong,
    /// Full Collins projection (all coefficients, reducta discriminants, reducta pairwise resultants).
    Collins,
}

/// One coordinate of an exact algebraic sample point.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CadCoordinate {
    /// Squarefree minimal polynomial over Q (ascending powers, positive leading coefficient).
    pub minpoly: Vec<BigRational>,
    /// Exact rational isolating interval `[lo, hi]` (`lo == hi` iff rational).
    pub interval: (BigRational, BigRational),
    /// Representation of this coordinate in the cell's primitive number field `Q(theta)`.
    pub in_field: Vec<BigRational>,
    /// Whether this coordinate is a sector (`true`) or a section (`false`).
    pub open: bool,
}

/// An exact algebraic sample point in `R^n`, living in a single number field `Q(theta)`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CadSamplePoint {
    /// Squarefree minimal polynomial of the primitive element `theta` over Q
    /// (ascending powers, positive leading coefficient).
    pub field_minpoly: Vec<BigRational>,
    /// Exact rational isolating interval `[lo, hi]` for `theta` (`lo == hi` iff `Q`).
    pub field_interval: (BigRational, BigRational),
    /// Exact coordinates `(x_0, ..., x_{n-1})`.
    pub coords: Vec<CadCoordinate>,
}

/// A sign-invariant cell witness in a CAD.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CadCellWitness {
    /// Exact algebraic sample point of this cell.
    pub sample: CadSamplePoint,
    /// Signs of `input_polys` at `sample` (`-1`, `0`, `1`).
    pub signs: Vec<i32>,
    /// Whether the formula holds on this cell.
    pub satisfies_formula: bool,
}

/// Quantifier mode for a CAD decision problem.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CadQuantifier {
    /// Unquantified cell table (all cells collected).
    CellTable,
    /// Existential query: `exists x_0 ... x_{n-1}. phi(x)`.
    Exists,
    /// Universal query: `forall x_0 ... x_{n-1}. phi(x)`.
    Forall,
}

/// Decision outcome certified by a CAD.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CadDecision {
    /// At least one cell satisfies the existential formula.
    Exists,
    /// Every cell satisfies the universal formula.
    Forall,
    /// No cell satisfies the formula (or a counterexample exists for `Forall`).
    Unsat,
    /// The formula holds on every cell (valid).
    Valid,
}

/// A self-contained, graph-independent certificate for a Cylindrical Algebraic
/// Decomposition and its semi-algebraic decision.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CadCertificate {
    /// Number of variables `n` (`0..n`).
    pub variables: usize,
    /// Input polynomials in variables `0..variables`.
    pub input_polys: Vec<MPoly>,
    /// Projection tower: `projection[k]` holds polynomials in variables `0..k`.
    pub projection: Vec<Vec<MPoly>>,
    /// Projection operator used (`McCallum`, `Hong`, or `Collins` after fallback).
    pub projection_kind: CadProjectionKind,
    /// Complete sign-invariant cell table (sections & sectors).
    pub cells: Vec<CadCellWitness>,
    /// Quantifier mode for the decision.
    pub quantifier: CadQuantifier,
    /// Certified decision.
    pub decision: CadDecision,
}

/// The projection of `polys` onto the variables below `variable`.
///
/// `polys` are polynomials in variables `0..=variable`; the result is a set
/// of polynomials in the remaining variables. Constants and zero
/// polynomials are dropped, signs are normalised, and duplicates are
/// removed.
#[cfg(test)]
#[must_use]
pub(crate) fn project(
    polys: &[MPoly],
    variable: u32,
    limits: &CadLimits,
) -> Option<Vec<MPoly>> {
    project_with_kind(polys, variable, CadProjectionKind::Hong, limits)
}

/// Constructs all positive-degree reducta in descending order of degree.
fn reducta_in(
    coefficients: &[MPoly],
    variable: u32,
    limits: &CadLimits,
) -> Option<Vec<MPoly>> {
    // Each nonzero coefficient gives one new reductum. Reuse its prefix
    // and avoid building discarded powers for gaps in a sparse polynomial.
    let mut red = coefficients.first()?.clone();
    let mut out = Vec::new();
    for (power, coeff) in coefficients.iter().enumerate().skip(1) {
        if coeff.is_zero() {
            continue;
        }
        limits.spend()?;
        let var_pow = MPoly::monomial(
            vec![(variable, u32::try_from(power).ok()?)],
            BigRational::one(),
        );
        red = red.add(&coeff.mul(&var_pow, limits.terms)?);
        if red.len() > limits.terms {
            return None;
        }
        out.push(red.clone());
    }
    out.reverse();
    Some(out)
}

/// The projection of `polys` onto the variables below `variable` using `kind`.
#[must_use]
pub(crate) fn project_with_kind(
    polys: &[MPoly],
    variable: u32,
    kind: CadProjectionKind,
    limits: &CadLimits,
) -> Option<Vec<MPoly>> {
    let mut out: Vec<MPoly> = Vec::new();
    let mut coefficient_lists: Vec<Vec<MPoly>> = Vec::with_capacity(polys.len());
    for p in polys {
        limits.spend()?;
        let mut coefficients = p.coefficients_in(variable);
        while coefficients.last().is_some_and(MPoly::is_zero) {
            coefficients.pop();
        }
        coefficient_lists.push(coefficients);
    }
    for (i, p) in polys.iter().enumerate() {
        let Some(coefficients) = coefficient_lists.get(i) else {
            continue;
        };
        let Some(degree) = coefficients.len().checked_sub(1) else {
            continue;
        };
        if degree == 0 {
            if let Some(only) = coefficients.first() {
                push_projection(&mut out, only, limits)?;
            }
            continue;
        }
        match kind {
            | CadProjectionKind::McCallum => {
                if let Some(lc) = coefficients.last() {
                    push_projection(&mut out, lc, limits)?;
                }
                if degree >= 2 {
                    let derivative = p.derivative(variable);
                    let with_derivative = resultant(p, &derivative, variable, limits)?;
                    push_projection(&mut out, &with_derivative, limits)?;
                }
                for j in i.saturating_add(1)..polys.len() {
                    if coefficient_lists.get(j).is_none_or(|c| c.len() < 2) {
                        continue;
                    }
                    limits.spend()?;
                    let Some(q) = polys.get(j) else {
                        continue;
                    };
                    let value = resultant(p, q, variable, limits)?;
                    push_projection(&mut out, &value, limits)?;
                }
            },
            | CadProjectionKind::Hong => {
                for c in coefficients {
                    push_projection(&mut out, c, limits)?;
                }
                let derivative = p.derivative(variable);
                let with_derivative = resultant(p, &derivative, variable, limits)?;
                push_projection(&mut out, &with_derivative, limits)?;
                for j in i.saturating_add(1)..polys.len() {
                    if coefficient_lists.get(j).is_none_or(|c| c.len() < 2) {
                        continue;
                    }
                    limits.spend()?;
                    let Some(q) = polys.get(j) else {
                        continue;
                    };
                    let value = resultant(p, q, variable, limits)?;
                    push_projection(&mut out, &value, limits)?;
                }
            },
            | CadProjectionKind::Collins => {
                for c in coefficients {
                    push_projection(&mut out, c, limits)?;
                }
                let red_p = reducta_in(coefficients, variable, limits)?;
                for rp in &red_p {
                    if rp.degree_in(variable) >= 2 {
                        let derivative = rp.derivative(variable);
                        let with_derivative = resultant(rp, &derivative, variable, limits)?;
                        push_projection(&mut out, &with_derivative, limits)?;
                    }
                }
                for j in i.saturating_add(1)..polys.len() {
                    if coefficient_lists.get(j).is_none_or(|c| c.len() < 2) {
                        continue;
                    }
                    let red_q = reducta_in(coefficient_lists.get(j)?, variable, limits)?;
                    for rp in &red_p {
                        for rq in &red_q {
                            limits.spend()?;
                            let value = resultant(rp, rq, variable, limits)?;
                            push_projection(&mut out, &value, limits)?;
                        }
                    }
                }
            },
        }
    }
    // The projection theorem is stated for square-free polynomials, so the
    // whole set is replaced by its irreducible factors (multiplicities
    // dropped). This is what makes repeated factors in the input, and
    // coefficients or resultants with repeated factors, safe.
    let mut factored: Vec<MPoly> = Vec::new();
    for p in out {
        for q in squarefree_factors(&p)? {
            let q = q.positive_leading();
            if !factored.contains(&q) {
                factored.push(q);
            }
            if factored.len() > limits.projection {
                return None;
            }
        }
    }
    Some(factored)
}

/// The distinct irreducible factors of `p` over `Q`, with multiplicity
/// dropped. `None` when the factorisation is beyond its own limits (the
/// caller then leaves the request unevaluated instead of using a projection
/// that is not known to be square-free).
#[must_use]
fn squarefree_factors(p: &MPoly) -> Option<Vec<MPoly>> {
    let mut repr = ReprPoly::zero();
    for (mono, coeff) in p.terms() {
        repr = repr.add(&ReprPoly::monomial(
            mono.clone(),
            Number::rat(coeff.clone()),
        ));
    }
    let support = repr.support();
    let (_, factors) = multifactor::factor(&repr, &support)?;
    let mut out: Vec<MPoly> = Vec::new();
    for (factor, _) in factors {
        let mut q = MPoly::zero();
        for (mono, coeff) in factor.terms() {
            q = q.add(&MPoly::monomial(mono.clone(), coeff.to_rational()?));
        }
        if q.as_constant().is_some() || q.is_zero() {
            continue;
        }
        let q = q.positive_leading();
        if !out.contains(&q) {
            out.push(q);
        }
    }
    Some(if out.is_empty() {
        vec![p.clone()]
    } else {
        out
    })
}

/// Adds one polynomial to a projection set: drops constants and zero,
/// normalises the sign, removes duplicates and enforces the size limit.
fn push_projection(
    out: &mut Vec<MPoly>,
    p: &MPoly,
    limits: &CadLimits,
) -> Option<()> {
    limits.spend()?;
    if p.as_constant().is_some() {
        return Some(());
    }
    let p = p.positive_leading();
    if !out.contains(&p) {
        out.push(p);
    }
    (out.len() <= limits.projection).then_some(())
}

/// The resultant of `p` and `q` with respect to `variable`, by the
/// fraction-free Bareiss determinant of the Sylvester matrix.
#[must_use]
fn resultant(
    p: &MPoly,
    q: &MPoly,
    variable: u32,
    limits: &CadLimits,
) -> Option<MPoly> {
    let mut p_coeffs = p.coefficients_in(variable);
    let mut q_coeffs = q.coefficients_in(variable);
    while p_coeffs.last().is_some_and(MPoly::is_zero) {
        p_coeffs.pop();
    }
    while q_coeffs.last().is_some_and(MPoly::is_zero) {
        q_coeffs.pop();
    }
    let m = p_coeffs.len().checked_sub(1)?;
    let n = q_coeffs.len().checked_sub(1)?;
    if m == 0 && n == 0 {
        return Some(MPoly::constant(BigRational::one()));
    }
    let size = m.checked_add(n)?;
    let mut rows: Vec<Vec<MPoly>> = Vec::with_capacity(size);
    for shift in 0..n {
        let mut row = vec![MPoly::zero(); size];
        for (k, c) in p_coeffs.iter().rev().enumerate() {
            if let Some(slot) = row.get_mut(shift.checked_add(k)?) {
                *slot = c.clone();
            }
        }
        rows.push(row);
    }
    for shift in 0..m {
        let mut row = vec![MPoly::zero(); size];
        for (k, c) in q_coeffs.iter().rev().enumerate() {
            if let Some(slot) = row.get_mut(shift.checked_add(k)?) {
                *slot = c.clone();
            }
        }
        rows.push(row);
    }
    bareiss(rows, limits)
}

/// Determinant of a square matrix of polynomials by Bareiss' fraction-free
/// elimination.
fn bareiss(
    mut matrix: Vec<Vec<MPoly>>,
    limits: &CadLimits,
) -> Option<MPoly> {
    let n = matrix.len();
    if n == 0 {
        return Some(MPoly::constant(BigRational::one()));
    }
    let mut sign = false;
    let mut previous = MPoly::constant(BigRational::one());
    for k in 0..n.saturating_sub(1) {
        let pivot_zero = matrix.get(k)?.get(k)?.is_zero();
        if pivot_zero {
            let swap = (k.saturating_add(1)..n).find(|&r| {
                matrix
                    .get(r)
                    .and_then(|row| row.get(k))
                    .is_some_and(|v| !v.is_zero())
            });
            match swap {
                | Some(r) => {
                    matrix.swap(k, r);
                    sign = !sign;
                },
                | None => return Some(MPoly::zero()),
            }
        }
        let pivot = matrix.get(k)?.get(k)?.clone();
        for i in k.saturating_add(1)..n {
            for j in k.saturating_add(1)..n {
                let a = matrix.get(i)?.get(j)?.mul(&pivot, limits.terms)?;
                let b = matrix
                    .get(i)?
                    .get(k)?
                    .mul(&matrix.get(k)?.get(j)?.clone(), limits.terms)?;
                let value = a.sub(&b).div_exact(&previous, limits.terms)?;
                let row = matrix.get_mut(i)?;
                *row.get_mut(j)? = value;
            }
            if let Some(slot) = matrix.get_mut(i).and_then(|row| row.get_mut(k)) {
                *slot = MPoly::zero();
            }
        }
        previous = matrix.get(k)?.get(k)?.clone();
        if previous.is_zero() {
            return Some(MPoly::zero());
        }
    }
    let det = matrix
        .get(n.saturating_sub(1))?
        .get(n.saturating_sub(1))?
        .clone();
    Some(if sign { det.neg() } else { det })
}

/// Applies a polynomial at an exact sample point.
#[must_use]
pub(crate) fn evaluate(
    p: &MPoly,
    coords: &[Elem],
    field: &Field,
) -> Option<Elem> {
    let mut total = Elem::zero();
    for (mono, coeff) in p.terms() {
        let mut term = Elem::rational(coeff.clone());
        for &(variable, exponent) in mono {
            let value = coords.get(usize::try_from(variable).ok()?)?;
            let power = field.pow(value, exponent);
            term = field.mul(&term, &power);
        }
        total = total.add(&term);
    }
    Some(total)
}

/// The signs of `polys` at a sample point.
#[must_use]
pub(crate) fn signs_at(
    polys: &[MPoly],
    coords: &[Elem],
    field: &mut Field,
) -> Option<Vec<i32>> {
    let mut out = Vec::with_capacity(polys.len());
    for p in polys {
        let value = evaluate(p, coords, field)?;
        out.push(field.sign(&value)?);
    }
    Some(out)
}

/// The sample point and cell structure of one cell.
#[derive(Clone, Debug)]
pub(crate) struct Cell {
    /// Coordinates, each an element of `field`.
    pub sample: Vec<Elem>,
    /// `open[i]` is true when the cell is a sector in coordinate `i`.
    pub open: Vec<bool>,
    /// Signs of the input polynomials at the sample point.
    pub signs: Vec<i32>,
    /// The number field the coordinates live in.
    pub field: Field,
}

impl Cell {
    /// Converts this exact algebraic sample point into graph [`Number`]s
    /// (exact rationals where possible, 15-digit refined floats for irrationals).
    #[must_use]
    pub(crate) fn to_numbers(&self) -> Vec<Number> {
        let width = BigRational::new(BigInt::one(), BigInt::from(10_u64.pow(15)));
        let two = BigRational::from_integer(BigInt::from(2));
        let mut field = self.field.clone();
        let mut out = Vec::with_capacity(self.sample.len());
        for elem in &self.sample {
            if let Some(q) = elem.constant() {
                out.push(Number::rat(q));
            } else {
                field.refine(&width);
                let (lo, hi) = field.enclosure(elem);
                out.push(Number::Float(Number::rat((lo + hi) / &two).to_f64()));
            }
        }
        out
    }
}

/// A parameter-space cell with the aggregated truth of the quantified
/// block and the signs of the parameter projection polynomials.
#[derive(Clone, Debug)]
pub(crate) struct ParamCell {
    /// Aggregated truth of the quantified block over the fibre.
    pub truth: bool,
    /// Signs of the parameter projection polynomials at the sample.
    pub signs: Vec<i32>,
}

/// A context carried down the lifting recursion.
#[derive(Clone)]
struct Ctx {
    field: Field,
    coords: Vec<Elem>,
    open: Vec<bool>,
}

/// A decomposition together with its parameter information.
pub(crate) struct Lift<'a> {
    /// The input polynomials (used for the cell signs).
    pub polys: &'a [MPoly],
    /// `projection[k]` holds polynomials in variables `0..k`.
    pub projection: &'a [Vec<MPoly>],
    /// The projection polynomials in parameter variables only, which
    /// describe the parameter cells.
    pub parameter_polys: &'a [MPoly],
    /// Number of variables.
    pub variables: usize,
    /// Number of leading variables treated as parameters.
    pub params: usize,
    /// Whether the quantified block is existential.
    pub exists: bool,
    /// Truth of the formula for a vector of atom signs.
    pub truth: &'a dyn Fn(&[i32]) -> bool,
    /// Limits.
    pub limits: &'a CadLimits,
    /// Collect every leaf cell (for `cad_cells`).
    pub collect: bool,
    /// The leaf cells, when collecting.
    pub leaves: Vec<Cell>,
    /// The parameter cells.
    pub params_out: Vec<ParamCell>,
    /// Cell counter.
    work: usize,
    /// Set if any positive-degree projection polynomial is nullified at a sample point.
    nullified: Counter<bool>,
    /// Set if any positive-degree projection polynomial has its leading coefficient vanish.
    lc_dropped: Counter<bool>,
}

impl Lift<'_> {
    /// Builds the whole decomposition, returning the parameter cells with
    /// their aggregated truth.
    fn build(&mut self) -> Option<()> {
        let field = Field::rational_field()?;
        let ctx = Ctx {
            field,
            coords: Vec::new(),
            open: Vec::new(),
        };
        self.run(0, &ctx)?;
        Some(())
    }

    /// One level of the recursion. Levels below `params` build parameter
    /// cells; the level equal to `params` aggregates the quantified levels.
    fn run(
        &mut self,
        level: usize,
        ctx: &Ctx,
    ) -> Option<bool> {
        if level == self.params {
            let mut accumulator = !self.exists;
            self.fibre(level, ctx.clone(), &mut accumulator)?;
            let mut field = ctx.field.clone();
            let signs = if self.params == 0 {
                Vec::new()
            } else {
                signs_at(self.parameter_polys, &ctx.coords, &mut field)?
            };
            self.params_out.push(ParamCell {
                truth: accumulator,
                signs,
            });
            return Some(accumulator);
        }
        let children = self.fibre_contexts(level, ctx)?;
        for child in children {
            self.run(level.saturating_add(1), &child)?;
            if self.work > self.limits.cells {
                return None;
            }
        }
        Some(true)
    }

    /// The levels at and above `params`: aggregates the truth of the leaves.
    fn fibre(
        &mut self,
        level: usize,
        ctx: Ctx,
        accumulator: &mut bool,
    ) -> Option<()> {
        if level == self.variables {
            self.limits.spend()?;
            self.work = self.work.saturating_add(1);
            if self.work > self.limits.cells {
                return None;
            }
            let mut field = ctx.field.clone();
            let signs = signs_at(self.polys, &ctx.coords, &mut field)?;
            let value = (self.truth)(&signs);
            if self.collect {
                self.leaves.push(Cell {
                    sample: ctx.coords,
                    open: ctx.open,
                    signs,
                    field: ctx.field,
                });
            } else {
                *accumulator = if self.exists {
                    *accumulator || value
                } else {
                    *accumulator && value
                };
            }
            return Some(());
        }
        let children = self.fibre_contexts(level, &ctx)?;
        for child in children {
            self.fibre(level.saturating_add(1), child, accumulator)?;
        }
        Some(())
    }

    /// The section and sector cells one level above `ctx`.
    fn fibre_contexts(
        &self,
        level: usize,
        ctx: &Ctx,
    ) -> Option<Vec<Ctx>> {
        let projection = self.projection.get(level.checked_add(1)?)?;
        let mut work = ctx.field.clone();
        let mut fibres: Vec<Vec<Elem>> = Vec::new();
        for p in projection {
            self.limits.spend()?;
            let var_idx = u32::try_from(level).ok()?;
            let deg_in_var = p.degree_in(var_idx);
            let coefficients = p.coefficients_in(var_idx);
            let mut fibre = Vec::with_capacity(coefficients.len());
            for c in &coefficients {
                fibre.push(evaluate(c, &ctx.coords, &work)?);
            }
            while fibre.last().is_some_and(Elem::is_zero) {
                fibre.pop();
            }
            let Some(degree) = f_degree(&fibre) else {
                if deg_in_var >= 1 {
                    self.nullified.set(true);
                }
                continue;
            };
            if deg_in_var >= 1 && degree < usize::try_from(deg_in_var).ok()? {
                self.lc_dropped.set(true);
            }
            if degree > usize::try_from(self.limits.degree).ok()? {
                return None;
            }
            let square_free = f_square_free(&fibre, &work);
            if f_degree(&square_free).is_some() {
                fibres.push(square_free);
            }
        }
        let mut parts: Vec<Vec<Elem>> = Vec::new();
        let mut product = vec![Elem::one()];
        for f in &fibres {
            let common = f_gcd(&product, f, &work);
            let (part, _) = f_divrem(f, &common, &work)?;
            if f_degree(&part).is_none() {
                continue;
            }
            product = f_mul(&product, &part, &work);
            let degree = f_degree(&product)?;
            if degree > usize::try_from(self.limits.degree).ok()? {
                return None;
            }
            parts.push(part);
        }
        let roots = f_isolate(&product, &mut work)?;
        if roots.len() > self.limits.cells {
            return None;
        }
        let mut out: Vec<Ctx> = Vec::with_capacity(roots.len().saturating_mul(2).saturating_add(1));
        let first = roots.first();
        let initial = match first {
            | Some((lo, _)) => lo - BigRational::one(),
            | None => BigRational::zero(),
        };
        out.push(sector_context(ctx, &work, initial));
        for (index, (lo, hi)) in roots.iter().enumerate() {
            self.limits.spend()?;
            // A point interval is a rational root: use it directly.
            if lo == hi {
                let mut coords = ctx.coords.clone();
                coords.push(Elem::rational(lo.clone()));
                let mut open = ctx.open.clone();
                open.push(false);
                out.push(Ctx {
                    field: work.clone(),
                    coords,
                    open,
                });
            } else {
                // Adjoin the root through the single coprime factor that
                // contains it, not through the product of every factor. The
                // product is generally reducible over the current field, and
                // extending by a reducible polynomial loses the field property
                // the primitive-element construction relies on.
                let mut selected = None;
                for part in &parts {
                    if interval_contains_root(part, lo, hi, &mut work)? {
                        selected = Some(part);
                        break;
                    }
                }
                let factor = selected?;
                // A linear factor already has its root in the current field;
                // use it directly instead of adjoining an isomorphic copy.
                let linear = if f_degree(factor) == Some(1) {
                    let constant = factor.first()?.neg();
                    let leading = factor.get(1)?.clone();
                    Some(work.div(&constant, &leading)?)
                } else {
                    None
                };
                if let Some(root) = linear {
                    let mut coords = ctx.coords.clone();
                    coords.push(root);
                    let mut open = ctx.open.clone();
                    open.push(false);
                    out.push(Ctx {
                        field: work.clone(),
                        coords,
                        open,
                    });
                } else {
                    let extension =
                        super::qe_field::extend(&mut work, factor, &(lo.clone(), hi.clone()))?;
                    if extension.field.degree() > self.limits.field_degree {
                        return None;
                    }
                    let mut coords: Vec<Elem> =
                        Vec::with_capacity(ctx.coords.len().saturating_add(1));
                    for coordinate in &ctx.coords {
                        coords.push(Field::substitute(
                            coordinate,
                            &extension.theta,
                            &extension.field,
                        ));
                    }
                    coords.push(extension.root);
                    let mut open = ctx.open.clone();
                    open.push(false);
                    out.push(Ctx {
                        field: extension.field,
                        coords,
                        open,
                    });
                }
            }
            let next_lo = roots.get(index.saturating_add(1)).map(|(a, _)| a.clone());
            let sample = match next_lo {
                | Some(a) => {
                    let two = BigRational::from_integer(BigInt::from(2));
                    (hi + a) / &two
                },
                | None => hi + BigRational::one(),
            };
            out.push(sector_context(ctx, &work, sample));
        }
        Some(out)
    }
}

/// Whether the square-free `g` has the root isolated by `[lo, hi]` (its sign
/// changes across the interval). Endpoint roots are excluded: such an endpoint
/// belongs to a different root that is reported as its own point interval.
fn interval_contains_root(
    g: &[Elem],
    lo: &BigRational,
    hi: &BigRational,
    field: &mut Field,
) -> Option<bool> {
    let at_lo = f_eval_rational(g, lo, field);
    let at_hi = f_eval_rational(g, hi, field);
    let lo_sign = field.sign(&at_lo)?;
    let hi_sign = field.sign(&at_hi)?;
    Some(lo_sign != 0 && hi_sign != 0 && lo_sign != hi_sign)
}

/// The context of a sector cell: the lower coordinates plus one rational
/// sample.
fn sector_context(
    ctx: &Ctx,
    field: &Field,
    value: BigRational,
) -> Ctx {
    let mut coords = ctx.coords.clone();
    coords.push(Elem::rational(value));
    let mut open = ctx.open.clone();
    open.push(true);
    Ctx {
        field: field.clone(),
        coords,
        open,
    }
}

/// The projection sets `P[k]` using the specified projection operator.
#[must_use]
pub(crate) fn projections_with_kind(
    polys: &[MPoly],
    variables: usize,
    kind: CadProjectionKind,
    limits: &CadLimits,
) -> Option<Vec<Vec<MPoly>>> {
    if variables == 0 {
        return None;
    }
    let mut projection = vec![Vec::new(); variables.saturating_add(1)];
    let mut total = 0_usize;
    if let Some(slot) = projection.get_mut(variables) {
        let mut factored: Vec<MPoly> = Vec::new();
        for p in polys {
            limits.spend()?;
            if p.as_constant().is_some() || p.is_zero() {
                continue;
            }
            for q in squarefree_factors(p)? {
                let q = q.positive_leading();
                if !factored.contains(&q) {
                    factored.push(q);
                }
                if factored.len() > limits.projection {
                    return None;
                }
            }
        }
        total = total.saturating_add(factored.len());
        if total > limits.projection_total {
            return None;
        }
        *slot = factored;
    }
    for k in (1..variables).rev() {
        limits.spend()?;
        let higher = projection.get(k.checked_add(1)?)?.clone();
        let projected = project_with_kind(&higher, u32::try_from(k).ok()?, kind, limits)?;
        total = total.saturating_add(projected.len());
        if total > limits.projection_total {
            return None;
        }
        if let Some(slot) = projection.get_mut(k) {
            *slot = projected;
        }
    }
    Some(projection)
}

/// The cells of a sign-invariant decomposition of `R^n` for `polys`.
#[must_use]
pub(crate) fn cells(
    polys: &[MPoly],
    variables: usize,
    limits: &CadLimits,
) -> Option<Vec<Cell>> {
    cells_with_fallback(polys, variables, CadProjectionKind::Hong, limits).map(|(c, _, _)| c)
}

/// The cells of a sign-invariant decomposition of `R^n` for `polys` using
/// `kind`, with automatic fallback to [`CadProjectionKind::Collins`] on
/// nullification or leading-coefficient drop.
#[must_use]
pub(crate) fn cells_with_fallback(
    polys: &[MPoly],
    variables: usize,
    preferred: CadProjectionKind,
    limits: &CadLimits,
) -> Option<(Vec<Cell>, Vec<Vec<MPoly>>, CadProjectionKind)> {
    let (cells, proj, nullified, lc_dropped) =
        cells_with_kind_status(polys, variables, preferred, limits)?;
    if preferred != CadProjectionKind::Collins && (nullified || lc_dropped) {
        // Release the provisional fields and samples before building a
        // potentially larger decomposition.
        drop((cells, proj));
        let (collins_cells, collins_proj, _, _) =
            cells_with_kind_status(polys, variables, CadProjectionKind::Collins, limits)?;
        return Some((collins_cells, collins_proj, CadProjectionKind::Collins));
    }
    Some((cells, proj, preferred))
}

type LiftStatus = (Vec<Cell>, Vec<Vec<MPoly>>, bool, bool);

fn cells_with_kind_status(
    polys: &[MPoly],
    variables: usize,
    kind: CadProjectionKind,
    limits: &CadLimits,
) -> Option<LiftStatus> {
    let projection = projections_with_kind(polys, variables, kind, limits)?;
    let truth = |_: &[i32]| true;
    let mut lift = Lift {
        polys,
        projection: &projection,
        parameter_polys: &[],
        variables,
        params: variables,
        exists: true,
        truth: &truth,
        limits,
        collect: true,
        leaves: Vec::new(),
        params_out: Vec::new(),
        work: 0,
        nullified: Counter::new(false),
        lc_dropped: Counter::new(false),
    };
    let field = Field::rational_field()?;
    let ctx = Ctx {
        field,
        coords: Vec::new(),
        open: Vec::new(),
    };
    lift.fibre(0, ctx, &mut false)?;
    let nullified = lift.nullified.get();
    let lc_dropped = lift.lc_dropped.get();
    Some((lift.leaves, projection, nullified, lc_dropped))
}

/// QE: aggregate the truth of the block over each parameter cell, together
/// with the parameter projection polynomials used to describe the cells.
#[must_use]
pub(crate) fn quantify(
    polys: &[MPoly],
    variables: usize,
    params: usize,
    exists: bool,
    truth: &dyn Fn(&[i32]) -> bool,
    limits: &CadLimits,
) -> Option<(Vec<ParamCell>, Vec<MPoly>)> {
    // A changed tower also changes the parameter basis. Recompute the
    // truth table and its defining polynomials together on the second pass.
    for kind in [CadProjectionKind::Hong, CadProjectionKind::Collins] {
        let projection = projections_with_kind(polys, variables, kind, limits)?;
        // The cells of the parameter space are determined by the whole
        // projection tower below `params`, not only by the top level: every
        // polynomial there involves parameter variables only.
        let mut parameter_polys: Vec<MPoly> = Vec::new();
        for level in 1..=params {
            let Some(set) = projection.get(level) else {
                continue;
            };
            for p in set {
                if p.as_constant().is_none() && !p.is_zero() {
                    let p = p.positive_leading();
                    if !parameter_polys.contains(&p) {
                        parameter_polys.push(p);
                    }
                }
            }
        }
        if parameter_polys.len() > limits.projection {
            return None;
        }
        let mut lift = Lift {
            polys,
            projection: &projection,
            parameter_polys: &parameter_polys,
            variables,
            params,
            exists,
            truth,
            limits,
            collect: false,
            leaves: Vec::new(),
            params_out: Vec::new(),
            work: 0,
            nullified: Counter::new(false),
            lc_dropped: Counter::new(false),
        };
        lift.build()?;
        if kind == CadProjectionKind::Collins || !(lift.nullified.get() || lift.lc_dropped.get()) {
            return Some((lift.params_out, parameter_polys));
        }
    }
    None
}

// ---------------------------------------------------------------------------
// Graph-independent CAD certificate & independent verifier

/// Solves `sum_{j=0}^{k-1} c_j cols[j] = rhs` over `Q` (with `cols[j].len() == rows`).
fn solve_linear_q(
    cols: &[Vec<BigRational>],
    rhs: &[BigRational],
    rows: usize,
) -> Option<Vec<BigRational>> {
    let k = cols.len();
    let mut mat = vec![vec![BigRational::zero(); k + 1]; rows];
    for r in 0..rows {
        for c in 0..k {
            mat[r][c] = cols[c].get(r).cloned().unwrap_or_else(BigRational::zero);
        }
        mat[r][k] = rhs.get(r).cloned().unwrap_or_else(BigRational::zero);
    }
    let mut pivot_row = 0_usize;
    for col in 0..k {
        let found = (pivot_row..rows).find(|&r| !mat[r][col].is_zero())?;
        mat.swap(pivot_row, found);
        let inv = mat[pivot_row][col].recip();
        for c in col..=k {
            let val = &mat[pivot_row][c] * &inv;
            mat[pivot_row][c] = val;
        }
        for r in 0..rows {
            if r == pivot_row || mat[r][col].is_zero() {
                continue;
            }
            let factor = mat[r][col].clone();
            for c in col..=k {
                let sub_val = &factor * &mat[pivot_row][c];
                mat[r][c] = &mat[r][c] - &sub_val;
            }
        }
        pivot_row += 1;
    }
    for row in mat.iter().skip(k) {
        if !row[k].is_zero() {
            return None;
        }
    }
    Some((0..k).map(|j| mat[j][k].clone()).collect())
}

/// Computes the monic irreducible minimal polynomial over `Q` of `elem` in `field`.
fn minimal_poly_of_elem(
    elem: &Elem,
    field: &Field,
) -> Option<Vec<BigRational>> {
    if let Some(q) = elem.constant() {
        return Some(vec![-q, BigRational::one()]);
    }
    let d = field.degree();
    let mut pows = Vec::with_capacity(d + 1);
    pows.push(Elem::one());
    for _ in 0..d {
        let next = field.mul(pows.last()?, elem);
        pows.push(next);
    }
    let cols: Vec<Vec<BigRational>> = pows
        .iter()
        .map(|e| {
            let mut v = e.coeffs().to_vec();
            v.resize(d, BigRational::zero());
            v
        })
        .collect();
    for k in 1..=d {
        let neg_rhs: Vec<BigRational> = cols[k].iter().map(|c| -c.clone()).collect();
        if let Some(mut coeffs) = solve_linear_q(&cols[..k], &neg_rhs, d) {
            coeffs.push(BigRational::one());
            alg::trim(&mut coeffs);
            return Some(coeffs);
        }
    }
    None
}

/// Computes an exact rational isolating interval `[lo, hi]` for `elem` as a root
/// of `minpoly` over `Q`.
fn isolate_elem_interval(
    elem: &Elem,
    minpoly: &[BigRational],
    field: &Field,
) -> Option<(BigRational, BigRational)> {
    if minpoly.len() == 2 {
        let q = -minpoly.first()? / minpoly.get(1)?;
        return Some((q.clone(), q));
    }
    let chain = alg::sturm_chain(minpoly);
    let mut work = field.clone();
    for _ in 0..512 {
        let (lo, hi) = work.enclosure(elem);
        if lo < hi {
            let s_lo = alg::eval(minpoly, &lo);
            let s_hi = alg::eval(minpoly, &hi);
            if !s_lo.is_zero()
                && !s_hi.is_zero()
                && s_lo.is_positive() != s_hi.is_positive()
                && alg::sturm_count(&chain, Some(&lo), Some(&hi)) == 1
            {
                return Some((lo, hi));
            }
        }
        work.root_mut_refine_once();
    }
    None
}

fn build_sample_point(cell: &Cell) -> Option<CadSamplePoint> {
    let field_minpoly = cell.field.minpoly().to_vec();
    let (flo, fhi) = cell.field.root().interval();
    let field_interval = (flo.clone(), fhi.clone());
    let mut coords = Vec::with_capacity(cell.sample.len());
    for (elem, &open) in cell.sample.iter().zip(&cell.open) {
        let minpoly = minimal_poly_of_elem(elem, &cell.field)?;
        let interval = isolate_elem_interval(elem, &minpoly, &cell.field)?;
        let mut in_field = elem.coeffs().to_vec();
        alg::trim(&mut in_field);
        coords.push(CadCoordinate {
            minpoly,
            interval,
            in_field,
            open,
        });
    }
    Some(CadSamplePoint {
        field_minpoly,
        field_interval,
        coords,
    })
}

/// Builds a graph-independent [`CadCertificate`] for a complete sign-invariant
/// cell table of `polys` in `0..variables`.
///
/// Uses `McCallum` projection with automatic Collins fallback on nullification or
/// leading-coefficient drop.
#[cfg(test)]
#[must_use]
pub fn certify_cells(
    polys: &[MPoly],
    variables: usize,
) -> Option<CadCertificate> {
    let truth = |_: &[i32]| true;
    certify_decide(polys, variables, CadQuantifier::CellTable, &truth)
}

/// Builds a graph-independent [`CadCertificate`] for a quantified
/// semi-algebraic decision (`Exists`, `Forall`, or `CellTable`) over `polys`
/// in `0..variables`.
///
/// Uses `McCallum` projection with automatic Collins fallback on nullification or
/// leading-coefficient drop.
#[must_use]
pub fn certify_decide(
    polys: &[MPoly],
    variables: usize,
    quantifier: CadQuantifier,
    truth: &dyn Fn(&[i32]) -> bool,
) -> Option<CadCertificate> {
    let limits = CadLimits::default();
    let (raw_cells, projection, projection_kind) =
        cells_with_fallback(polys, variables, CadProjectionKind::McCallum, &limits)?;
    let mut cells = Vec::with_capacity(raw_cells.len());
    for cell in &raw_cells {
        let sample = build_sample_point(cell)?;
        let satisfies_formula = truth(&cell.signs);
        cells.push(CadCellWitness {
            sample,
            signs: cell.signs.clone(),
            satisfies_formula,
        });
    }
    let any_true = cells.iter().any(|c| c.satisfies_formula);
    let all_true = cells.iter().all(|c| c.satisfies_formula);
    let decision = match quantifier {
        | CadQuantifier::Exists => {
            if any_true {
                CadDecision::Exists
            } else {
                CadDecision::Unsat
            }
        },
        | CadQuantifier::Forall => {
            if all_true {
                CadDecision::Forall
            } else {
                CadDecision::Unsat
            }
        },
        | CadQuantifier::CellTable => {
            if all_true {
                CadDecision::Valid
            } else if any_true {
                CadDecision::Exists
            } else {
                CadDecision::Unsat
            }
        },
    };
    Some(CadCertificate {
        variables,
        input_polys: polys.to_vec(),
        projection,
        projection_kind,
        cells,
        quantifier,
        decision,
    })
}

fn monic_lex(p: &MPoly) -> Option<MPoly> {
    let lc = p.leading_coefficient()?;
    if lc.is_zero() {
        return None;
    }
    Some(p.scale(&lc.recip()))
}

fn verify_isolated_root(
    minpoly: &[BigRational],
    lo: &BigRational,
    hi: &BigRational,
    label: &str,
) -> Result<(), String> {
    let Some(deg) = alg::degree(minpoly) else {
        return Err(format!("{label}: minimal polynomial is zero"));
    };
    if deg == 0 {
        return Err(format!("{label}: minimal polynomial is constant"));
    }
    let deriv = alg::derivative(minpoly);
    let g = alg::gcd(minpoly, &deriv);
    if alg::degree(&g) != Some(0) {
        return Err(format!("{label}: minimal polynomial is not squarefree"));
    }
    if lo > hi {
        return Err(format!("{label}: inverted isolating interval"));
    }
    if deg == 1 {
        if lo != hi {
            return Err(format!("{label}: degree-1 root must have point interval"));
        }
        if !alg::eval(minpoly, lo).is_zero() {
            return Err(format!("{label}: rational root does not satisfy minpoly"));
        }
        return Ok(());
    }
    if lo == hi {
        return Err(format!(
            "{label}: irrational root cannot have point interval"
        ));
    }
    let v_lo = alg::eval(minpoly, lo);
    let v_hi = alg::eval(minpoly, hi);
    if v_lo.is_zero() || v_hi.is_zero() {
        return Err(format!(
            "{label}: isolating interval endpoint is a root of minpoly"
        ));
    }
    if v_lo.is_positive() == v_hi.is_positive() {
        return Err(format!(
            "{label}: isolating interval endpoints do not have opposite signs"
        ));
    }
    let chain = alg::sturm_chain(minpoly);
    if alg::sturm_count(&chain, Some(lo), Some(hi)) != 1 {
        return Err(format!(
            "{label}: interval does not isolate a unique root of minpoly"
        ));
    }
    Ok(())
}

fn verify_cell_tree(
    projection: &[Vec<MPoly>],
    level: usize,
    variables: usize,
    cell_indices: &[usize],
    cells: &[CadCellWitness],
) -> Result<(), String> {
    if cell_indices.is_empty() {
        return Err(format!("empty cell group at level {level}"));
    }
    if level == variables {
        return Ok(());
    }
    let first_cell = &cells[cell_indices[0]];
    let mut field = Field::from_root(
        &first_cell.sample.field_minpoly,
        first_cell.sample.field_interval.0.clone(),
        first_cell.sample.field_interval.1.clone(),
    )
    .ok_or_else(|| format!("failed to reconstruct field at level {level}"))?;
    let prefix_coords: Vec<Elem> = first_cell.sample.coords[..level]
        .iter()
        .map(|c| Elem::from_coeffs(c.in_field.clone()))
        .collect();
    let proj_level = projection
        .get(level + 1)
        .ok_or_else(|| format!("missing projection level {}", level + 1))?;
    let var_u32 = u32::try_from(level).map_err(|_| "variable index overflow".to_string())?;
    let mut product = vec![Elem::one()];
    for p in proj_level {
        let coeffs = p.coefficients_in(var_u32);
        let mut fibre = Vec::with_capacity(coeffs.len());
        for c in &coeffs {
            fibre.push(
                evaluate(c, &prefix_coords, &field)
                    .ok_or_else(|| format!("fibre evaluation failed at level {level}"))?,
            );
        }
        while fibre.last().is_some_and(Elem::is_zero) {
            fibre.pop();
        }
        if f_degree(&fibre).is_none() {
            continue;
        }
        let sqf = f_square_free(&fibre, &field);
        if f_degree(&sqf).is_some() {
            let common = f_gcd(&product, &sqf, &field);
            let (part, _) = f_divrem(&sqf, &common, &field)
                .ok_or_else(|| format!("fibre division failed at level {level}"))?;
            if f_degree(&part).is_some() {
                product = f_mul(&product, &part, &field);
            }
        }
    }
    let roots = f_isolate(&product, &mut field)
        .ok_or_else(|| format!("root isolation failed at level {level}"))?;
    let expected_children = roots.len().saturating_mul(2).saturating_add(1);

    // Group cell_indices by their level-th coordinate (using RealAlg::compare).
    let mut groups: Vec<(RealAlg, bool, Vec<usize>)> = Vec::new();
    for &idx in cell_indices {
        let coord = &cells[idx].sample.coords[level];
        let alg_num = RealAlg::from_root(
            &coord.minpoly,
            coord.interval.0.clone(),
            coord.interval.1.clone(),
        )
        .ok_or_else(|| format!("invalid RealAlg at cell {idx} level {level}"))?;
        let mut placed = false;
        for (rep, rep_open, bucket) in &mut groups {
            if rep.compare(&alg_num) == Some(std::cmp::Ordering::Equal) {
                if *rep_open != coord.open {
                    return Err(format!(
                        "inconsistent open/section flag at level {level} for equal coordinate"
                    ));
                }
                bucket.push(idx);
                placed = true;
                break;
            }
        }
        if !placed {
            groups.push((alg_num, coord.open, vec![idx]));
        }
    }
    groups.sort_by(|(a, _, _), (b, _, _)| a.compare(b).unwrap_or(std::cmp::Ordering::Equal));

    if groups.len() != expected_children {
        return Err(format!(
            "cell table incomplete at level {level}: expected {expected_children} children (from {} roots), found {}",
            roots.len(),
            groups.len()
        ));
    }
    for (pos, (_, is_open, bucket)) in groups.iter().enumerate() {
        let expected_open = pos % 2 == 0;
        if *is_open != expected_open {
            return Err(format!(
                "cell at level {level} position {pos} has open={is_open}, expected {expected_open}"
            ));
        }
        verify_cell_tree(projection, level + 1, variables, bucket, cells)?;
    }
    Ok(())
}

impl CadCertificate {
    /// Independently verifies the entire CAD certificate:
    /// 1. Input polynomials appear (via their squarefree factors) in the top projection level.
    /// 2. Each projection level `1..variables` is complete for `self.projection_kind`.
    /// 3. Every sample point's primitive generator and coordinates are strictly isolated
    ///    with squarefree minimal polynomials and consistent `Q(theta)` representations.
    /// 4. Every cell's recorded signs match exact evaluation at its sample point, and no
    ///    nullification / lc-drop invalidates a reduced projection.
    /// 5. The cell table is complete (all `2*r + 1` sections/sectors at every level).
    /// 6. `self.decision` is logically consistent with `self.quantifier` and `self.cells`.
    ///
    /// # Errors
    /// Returns a descriptive error string if any check fails.
    pub fn verify(&self) -> Result<(), String> {
        if self.variables == 0 {
            return Err("variables must be >= 1".to_string());
        }
        if self.projection.len() != self.variables + 1 {
            return Err(format!(
                "projection tower length {} does not match variables + 1 ({})",
                self.projection.len(),
                self.variables + 1
            ));
        }
        if !self.projection[0].is_empty() {
            return Err("projection[0] must be empty".to_string());
        }
        if self.cells.is_empty() {
            return Err("cell table is empty".to_string());
        }
        for (i, p) in self.input_polys.iter().enumerate() {
            if p.support()
                .iter()
                .any(|&v| usize::try_from(v).unwrap_or(usize::MAX) >= self.variables)
            {
                return Err(format!(
                    "input_polys[{i}] references variable >= {}",
                    self.variables
                ));
            }
        }
        for (k, level_polys) in self.projection.iter().enumerate() {
            for p in level_polys {
                if p.support()
                    .iter()
                    .any(|&v| usize::try_from(v).unwrap_or(usize::MAX) >= k)
                {
                    return Err(format!(
                        "projection[{k}] contains polynomial with variable >= {k}"
                    ));
                }
            }
        }

        // 1. Input polynomials appear in top projection level.
        let top = &self.projection[self.variables];
        let top_monic: Vec<MPoly> = top.iter().filter_map(monic_lex).collect();
        for (i, p) in self.input_polys.iter().enumerate() {
            if p.as_constant().is_some() || p.is_zero() {
                continue;
            }
            let factors = squarefree_factors(p)
                .ok_or_else(|| format!("failed to factor input_polys[{i}]"))?;
            for f in &factors {
                if let Some(mf) = monic_lex(f)
                    && !top_monic.contains(&mf)
                {
                    return Err(format!(
                        "input_polys[{i}] factor missing from top projection level"
                    ));
                }
            }
        }

        // 2. Projection tower completeness at each level.
        let limits = CadLimits::default();
        for k in (1..self.variables).rev() {
            let var_k = u32::try_from(k).map_err(|_| "level overflow".to_string())?;
            let expected = project_with_kind(
                &self.projection[k + 1],
                var_k,
                self.projection_kind,
                &limits,
            )
            .ok_or_else(|| format!("failed to compute expected projection at level {k}"))?;
            let actual_monic: Vec<MPoly> =
                self.projection[k].iter().filter_map(monic_lex).collect();
            for e in &expected {
                if let Some(me) = monic_lex(e)
                    && !actual_monic.contains(&me)
                {
                    return Err(format!("missing projection polynomial at level {k}"));
                }
            }
        }

        // 3 & 4. Sample point isolation, Q(theta) consistency, and exact sign evaluation.
        for (cell_idx, cell) in self.cells.iter().enumerate() {
            if cell.sample.coords.len() != self.variables {
                return Err(format!("cell {cell_idx} coordinate count mismatch"));
            }
            if cell.signs.len() != self.input_polys.len() {
                return Err(format!("cell {cell_idx} sign vector length mismatch"));
            }
            verify_isolated_root(
                &cell.sample.field_minpoly,
                &cell.sample.field_interval.0,
                &cell.sample.field_interval.1,
                &format!("cell {cell_idx} field generator"),
            )?;
            let mut field = Field::from_root(
                &cell.sample.field_minpoly,
                cell.sample.field_interval.0.clone(),
                cell.sample.field_interval.1.clone(),
            )
            .ok_or_else(|| format!("cell {cell_idx}: invalid field root"))?;

            let mut coords_elem = Vec::with_capacity(self.variables);
            for (var_idx, coord) in cell.sample.coords.iter().enumerate() {
                verify_isolated_root(
                    &coord.minpoly,
                    &coord.interval.0,
                    &coord.interval.1,
                    &format!("cell {cell_idx} coord {var_idx}"),
                )?;
                let elem = Elem::from_coeffs(coord.in_field.clone());
                let minpoly_in_field: Vec<Elem> = coord
                    .minpoly
                    .iter()
                    .map(|c| Elem::rational(c.clone()))
                    .collect();
                let eval_minpoly = f_eval(&minpoly_in_field, &elem, &field);
                if !eval_minpoly.is_zero() {
                    return Err(format!(
                        "cell {cell_idx} coord {var_idx}: Q(theta) value is not a root of minpoly"
                    ));
                }
                if coord.interval.0 == coord.interval.1 {
                    let diff = elem.sub(&Elem::rational(coord.interval.0.clone()));
                    if field.sign(&diff) != Some(0) {
                        return Err(format!(
                            "cell {cell_idx} coord {var_idx}: Q(theta) value != rational point"
                        ));
                    }
                } else {
                    let above_lo = elem.sub(&Elem::rational(coord.interval.0.clone()));
                    let below_hi = Elem::rational(coord.interval.1.clone()).sub(&elem);
                    if field.sign(&above_lo) != Some(1) || field.sign(&below_hi) != Some(1) {
                        return Err(format!(
                            "cell {cell_idx} coord {var_idx}: Q(theta) value outside isolating interval"
                        ));
                    }
                }
                coords_elem.push(elem);
            }

            // Verify recorded signs of input_polys.
            let actual_signs = signs_at(&self.input_polys, &coords_elem, &mut field)
                .ok_or_else(|| format!("cell {cell_idx}: failed to evaluate input_polys"))?;
            if actual_signs != cell.signs {
                return Err(format!(
                    "cell {cell_idx} sign mismatch: expected {actual_signs:?}, got {:?}",
                    cell.signs
                ));
            }

            // Verify section/sector consistency & no invalidation of McCallum/Hong.
            for level in 0..self.variables {
                let var_u32 = u32::try_from(level).map_err(|_| "level overflow".to_string())?;
                let mut any_root = false;
                for p in &self.projection[level + 1] {
                    let deg_in_var = p.degree_in(var_u32);
                    let coeffs = p.coefficients_in(var_u32);
                    let mut fibre = Vec::with_capacity(coeffs.len());
                    for c in &coeffs {
                        fibre.push(
                            evaluate(c, &coords_elem[..level], &field)
                                .ok_or_else(|| "fibre eval failed".to_string())?,
                        );
                    }
                    while fibre.last().is_some_and(Elem::is_zero) {
                        fibre.pop();
                    }
                    if deg_in_var >= 1 {
                        let fdeg = f_degree(&fibre);
                        if self.projection_kind != CadProjectionKind::Collins
                            && fdeg.is_none_or(|d| {
                                d < usize::try_from(deg_in_var).unwrap_or(usize::MAX)
                            })
                        {
                            return Err(format!(
                                "cell {cell_idx} level {level}: nullification or lc-drop requires Collins projection"
                            ));
                        }
                    }
                    if f_degree(&fibre).is_some() {
                        let val = evaluate(p, &coords_elem[..=level], &field)
                            .ok_or_else(|| "section eval failed".to_string())?;
                        if field.sign(&val) == Some(0) {
                            any_root = true;
                        }
                    }
                }
                let is_open = cell.sample.coords[level].open;
                if is_open && any_root {
                    return Err(format!(
                        "cell {cell_idx} level {level}: sector sample vanishes on a projection polynomial"
                    ));
                }
                if !is_open && !any_root {
                    return Err(format!(
                        "cell {cell_idx} level {level}: section sample does not vanish on any projection polynomial"
                    ));
                }
            }
        }

        // 5. Complete cell tree check (no missing cells).
        let all_indices: Vec<usize> = (0..self.cells.len()).collect();
        verify_cell_tree(
            &self.projection,
            0,
            self.variables,
            &all_indices,
            &self.cells,
        )?;

        // 6. Decision consistency.
        let any_true = self.cells.iter().any(|c| c.satisfies_formula);
        let all_true = self.cells.iter().all(|c| c.satisfies_formula);
        let consistent = match (self.quantifier, self.decision) {
            | (CadQuantifier::Exists | CadQuantifier::CellTable, CadDecision::Exists) => any_true,
            | (CadQuantifier::Exists | CadQuantifier::CellTable, CadDecision::Unsat) => !any_true,
            | (
                CadQuantifier::Forall | CadQuantifier::CellTable,
                CadDecision::Forall | CadDecision::Valid,
            ) => all_true,
            | (CadQuantifier::Forall, CadDecision::Unsat) => !all_true,
            | _ => false,
        };
        if !consistent {
            return Err(format!(
                "decision {:?} is inconsistent with quantifier {:?} and cell table",
                self.decision, self.quantifier
            ));
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use num_traits::Signed;

    use super::*;

    fn integer(n: i64) -> BigRational {
        BigRational::from_integer(BigInt::from(n))
    }

    fn x() -> MPoly {
        MPoly::variable(0)
    }

    fn y() -> MPoly {
        MPoly::variable(1)
    }

    fn x_squared_minus_one() -> MPoly {
        x().pow(2, 100)
            .unwrap_or_default()
            .sub(&MPoly::constant(integer(1)))
    }

    fn unit_circle() -> MPoly {
        x().pow(2, 100)
            .unwrap_or_default()
            .add(&y().pow(2, 100).unwrap_or_default())
            .sub(&MPoly::constant(integer(1)))
    }

    /// `x1^2 + ... + x5^2 - 1`.
    fn unit_sphere_five() -> MPoly {
        let mut sum = MPoly::zero();
        for variable in 0..5 {
            sum = sum.add(&MPoly::variable(variable).pow(2, 100).unwrap_or_default());
        }
        sum.sub(&MPoly::constant(integer(1)))
    }

    #[test]
    fn projection_of_the_unit_circle() {
        let polys = vec![unit_circle()];
        let limits = CadLimits::default();
        let projected = project(&polys, 1, &limits).unwrap_or_default();
        assert_ne!(projected, [] as [MPoly; 0]);
        assert!(projected.iter().any(|p| p.as_constant().is_none()));
        // The sections of the circle occur at x = +/-1 (the projection is
        // split into the two linear factors x - 1 and x + 1).
        let mut has_negative = false;
        let mut has_positive = false;
        for q in projected.iter().filter_map(|p| p.univariate_in(0)) {
            for (lo, hi) in crate::rules::solve::qe_alg::isolate_roots(&q) {
                let middle = (lo + hi) / BigRational::from_integer(BigInt::from(2));
                if middle.is_negative() {
                    has_negative = true;
                } else if middle.is_positive() {
                    has_positive = true;
                }
            }
        }
        assert!(has_negative && has_positive);
    }

    #[test]
    fn line_cells() {
        let polys = vec![x_squared_minus_one()];
        let limits = CadLimits::default();
        let cells = cells(&polys, 1, &limits).unwrap_or_default();
        assert_eq!(cells.len(), 5);
        let signs: Vec<i32> = cells
            .iter()
            .filter_map(|c| c.signs.first().copied())
            .collect();
        assert_eq!(signs, vec![1, 0, -1, 0, 1]);
        for cell in &cells {
            let open = cell.open.first().copied().unwrap_or(false);
            assert_eq!(open, cell.signs.first().copied().unwrap_or(0) != 0);
        }
    }

    #[test]
    fn circle_cells_are_open_or_sections() {
        let polys = vec![unit_circle()];
        let limits = CadLimits::default();
        let cells = cells(&polys, 2, &limits).unwrap_or_default();
        assert!(cells.len() > 9, "{}", cells.len());
        assert!(
            cells
                .iter()
                .all(|c| c.sample.len() == 2 && c.open.len() == 2)
        );
        let signs: Vec<i32> = cells
            .iter()
            .filter_map(|c| c.signs.first().copied())
            .collect();
        assert!(signs.contains(&-1) && signs.contains(&0) && signs.contains(&1));
    }

    #[test]
    fn degree_drop_rebuilds_both_sampling_and_quantifier_towers() {
        // p = x*y^2 + y + x drops degree at x = 0. Its linear reductum
        // y + x and q = y + 1 meet at x = 1. The original resultant
        // 2*x - 1 and discriminant 1 - 4*x^2 do not give that section.
        let p = x()
            .mul(&y().pow(2, 100).unwrap(), 100)
            .unwrap()
            .add(&y())
            .add(&x());
        let q = y().add(&MPoly::constant(integer(1)));
        let polys = [p, q];
        let samples = cells(&polys, 2, &CadLimits::default()).expect("degree-drop CAD");
        assert!(samples.iter().any(|cell| {
            cell.open.first() == Some(&false)
                && cell.sample.first().and_then(Elem::constant) == Some(integer(1))
        }));

        let (table, basis) = quantify(
            &polys,
            2,
            1,
            true,
            &|signs| signs.first() == Some(&0),
            &CadLimits::default(),
        )
        .expect("degree-drop quantification");
        let at_one = signs_at(
            &basis,
            &[Elem::one()],
            &mut Field::rational_field().unwrap(),
        )
        .unwrap();
        assert!(at_one.contains(&0));
        let section = table
            .iter()
            .find(|row| row.signs == at_one)
            .expect("x = 1 section");
        assert!(!section.truth, "y^2 + y + 1 has no real roots");
    }

    #[test]
    fn tesseract_limits() {
        let polys = vec![unit_circle()];
        let limits = CadLimits {
            cells: 2,
            ..CadLimits::default()
        };
        assert!(cells(&polys, 2, &limits).is_none());
    }

    #[test]
    fn coprime_fibre_factors_are_extended_separately() {
        // At the parameter sections p0 = +/-sqrt(2) the two fibre factors
        // p1^2 - 3 and p1^2 - 5 are coprime and irreducible over Q(sqrt(2)).
        // Extending by their product gives a reducible algebra, which the
        // primitive-element construction cannot invert; each factor has to be
        // extended on its own.
        let p0 = x()
            .pow(2, 100)
            .unwrap_or_default()
            .sub(&MPoly::constant(integer(2)));
        let p1_three = y()
            .pow(2, 100)
            .unwrap_or_default()
            .sub(&MPoly::constant(integer(3)));
        let p1_five = y()
            .pow(2, 100)
            .unwrap_or_default()
            .sub(&MPoly::constant(integer(5)));
        let projection = vec![
            Vec::new(),
            vec![p0],
            vec![p1_three.clone(), p1_five.clone()],
        ];
        let polys = vec![p1_three, p1_five];
        let truth = |_: &[i32]| true;
        let limits = CadLimits::default();
        let mut lift = Lift {
            polys: &polys,
            projection: &projection,
            parameter_polys: &[],
            variables: 2,
            params: 2,
            exists: true,
            truth: &truth,
            limits: &limits,
            collect: true,
            leaves: Vec::new(),
            params_out: Vec::new(),
            work: 0,
            nullified: Counter::new(false),
            lc_dropped: Counter::new(false),
        };
        let ctx = Ctx {
            field: Field::rational_field().unwrap_or_else(|| panic!()),
            coords: Vec::new(),
            open: Vec::new(),
        };
        lift.fibre(0, ctx, &mut false).expect("lifting");
        // Five p0 cells and nine p1 cells over each of them.
        assert_eq!(lift.leaves.len(), 45);
        for cell in &lift.leaves {
            assert_eq!(cell.sample.len(), 2);
            assert_eq!(cell.signs.len(), 2);
            let mut field = cell.field.clone();
            let signs = signs_at(&polys, &cell.sample, &mut field).expect("signs");
            assert_eq!(signs, cell.signs);
        }
    }

    #[test]
    fn five_variable_sphere_cells() {
        let polys = vec![unit_sphere_five()];
        let limits = CadLimits::default();
        let cells = cells(&polys, 5, &limits).expect("five-variable decomposition");
        assert!(cells.len() > 30, "{}", cells.len());
        let mut sections = 0_usize;
        for cell in &cells {
            assert_eq!(cell.sample.len(), 5);
            assert_eq!(cell.open.len(), 5);
            assert_eq!(cell.signs.len(), 1);
            // The stored sign vector is reproduced from the exact sample.
            let mut field = cell.field.clone();
            let signs = signs_at(&polys, &cell.sample, &mut field).expect("signs");
            assert_eq!(signs, cell.signs);
            if cell.open.iter().any(|&open| !open) {
                sections = sections.saturating_add(1);
            }
        }
        assert!(sections > 0, "the sphere must have section cells");
        assert!(
            cells.iter().any(|cell| cell.signs.first() == Some(&0)),
            "the sphere itself must occur as a cell"
        );
    }

    fn z() -> MPoly {
        MPoly::variable(2)
    }

    #[test]
    fn certificate_1d_irrational_roots_verifies() {
        let p = x()
            .pow(2, 100)
            .unwrap_or_default()
            .sub(&MPoly::constant(integer(2)));
        let cert = certify_cells(&[p], 1).expect("1D certificate");
        assert_eq!(cert.cells.len(), 5);
        assert_eq!(cert.decision, CadDecision::Valid);
        assert!(cert.verify().is_ok(), "{:?}", cert.verify());
        // Verify irrational section coordinates have degree-2 minpoly and non-point isolating intervals.
        let sections: Vec<&CadCellWitness> = cert
            .cells
            .iter()
            .filter(|c| !c.sample.coords[0].open)
            .collect();
        assert_eq!(sections.len(), 2);
        for s in sections {
            assert_eq!(s.sample.coords[0].minpoly.len(), 3);
            assert!(s.sample.coords[0].interval.0 < s.sample.coords[0].interval.1);
        }
    }

    #[test]
    fn certificate_2d_circle_and_line_verifies() {
        let line = x().sub(&y());
        let cert = certify_cells(&[unit_circle(), line], 2).expect("2D certificate");
        assert!(cert.cells.len() >= 13);
        assert!(cert.verify().is_ok(), "{:?}", cert.verify());
    }

    #[test]
    fn certificate_3d_unit_sphere_verifies() {
        let sphere = x()
            .pow(2, 100)
            .unwrap_or_default()
            .add(&y().pow(2, 100).unwrap_or_default())
            .add(&z().pow(2, 100).unwrap_or_default())
            .sub(&MPoly::constant(integer(1)));
        let cert = certify_cells(&[sphere], 3).expect("3D certificate");
        assert!(cert.cells.len() >= 25);
        assert!(cert.verify().is_ok(), "{:?}", cert.verify());
    }

    #[test]
    fn certificate_mccallum_falls_back_to_collins_on_nullification() {
        // p = x*z + y is nullified in z at (x, y) = (0, 0), and x*y - 1 has lc drop at x = 0.
        let p1 = x().mul(&z(), 100).unwrap_or_default().add(&y());
        let p2 = x()
            .mul(&y(), 100)
            .unwrap_or_default()
            .sub(&MPoly::constant(integer(1)));
        let cert = certify_cells(&[p1, p2], 3).expect("fallback certificate");
        assert_eq!(cert.projection_kind, CadProjectionKind::Collins);
        assert!(cert.verify().is_ok(), "{:?}", cert.verify());
    }

    #[test]
    fn certificate_quantified_decisions_verify() {
        // Exists (x, y): x^2 + y^2 - 1 < 0 -> Exists
        let exists_cert = certify_decide(&[unit_circle()], 2, CadQuantifier::Exists, &|signs| {
            signs[0] < 0
        })
        .expect("exists cert");
        assert_eq!(exists_cert.decision, CadDecision::Exists);
        assert!(exists_cert.verify().is_ok(), "{:?}", exists_cert.verify());

        // Exists (x, y): x^2 + y^2 + 1 <= 0 -> Unsat
        let pos = x()
            .pow(2, 100)
            .unwrap_or_default()
            .add(&y().pow(2, 100).unwrap_or_default())
            .add(&MPoly::constant(integer(1)));
        let unsat_cert = certify_decide(
            std::slice::from_ref(&pos),
            2,
            CadQuantifier::Exists,
            &|signs| signs[0] <= 0,
        )
        .expect("unsat cert");
        assert_eq!(unsat_cert.decision, CadDecision::Unsat);
        assert!(unsat_cert.verify().is_ok(), "{:?}", unsat_cert.verify());

        // Forall (x, y): x^2 + y^2 + 1 > 0 -> Forall
        let forall_cert = certify_decide(&[pos], 2, CadQuantifier::Forall, &|signs| signs[0] > 0)
            .expect("forall cert");
        assert_eq!(forall_cert.decision, CadDecision::Forall);
        assert!(forall_cert.verify().is_ok(), "{:?}", forall_cert.verify());
    }

    #[test]
    fn certificate_tampering_fails_verify() {
        let p = x()
            .pow(2, 100)
            .unwrap_or_default()
            .sub(&MPoly::constant(integer(2)));
        let base = certify_cells(&[p], 1).expect("base cert");
        assert!(base.verify().is_ok());

        // 1. Corrupted cell sign.
        let mut bad_sign = base.clone();
        bad_sign.cells[0].signs[0] = -bad_sign.cells[0].signs[0];
        assert!(bad_sign.verify().is_err());

        // 2. Missing cell.
        let mut missing_cell = base.clone();
        missing_cell.cells.pop();
        assert!(missing_cell.verify().is_err());

        // 3. Bad isolating interval (both endpoints positive -> no root sign change).
        let mut bad_interval = base.clone();
        let sec_idx = bad_interval
            .cells
            .iter()
            .position(|c| !c.sample.coords[0].open)
            .expect("section cell");
        bad_interval.cells[sec_idx].sample.coords[0].interval = (integer(10), integer(11));
        assert!(bad_interval.verify().is_err());

        // 4. Inconsistent decision.
        let mut bad_decision = base.clone();
        bad_decision.decision = CadDecision::Unsat;
        assert!(bad_decision.verify().is_err());

        // 5. Missing input polynomial in top projection level.
        let mut missing_top = base;
        missing_top.projection[1].clear();
        assert!(missing_top.verify().is_err());

        // 6. Missing projection polynomial at lower level in 2D.
        let mut bad_proj_2d = certify_cells(&[unit_circle()], 2).expect("2D circle cert");
        bad_proj_2d.projection[1].pop();
        assert!(bad_proj_2d.verify().is_err());
    }
}
