//! Closed normalized fibers of separable monic plane models over `Q(x)`.
//!
//! Closed points are split exactly over number fields. At singular centers,
//! the strict transform is followed in the finite-slope chart and separately
//! at the vertical direction. The two sets of exceptional points are
//! disjoint. A regular leaf fixes a uniformizer by the implicit function
//! theorem. Every reported fiber independently satisfies `sum(e_P*f_P)=n`.

#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    reason = "the indices are bounded by checked chart, degree and series dimensions"
)]

pub(in super::super) mod constant_field;
mod jets;
mod plane;
mod residue;
pub(in super::super) mod residue_directions;
pub(in super::super) mod second_kind;
mod space;
pub(in super::super) mod tensor_rr;
#[cfg(test)]
mod tests;

use std::sync::Arc;

use num_traits::One;
use num_traits::Zero;

use crate::rules::poly::univariate as poly;
use crate::rules::poly::univariate::QPoly;

use super::super::field::Element;
use super::super::field::Extension;
use super::super::jacobian::plane::PlaneModel;
use super::super::jacobian::plane::trace_discriminant;
use super::super::reduction::Budget;
use super::Number;
use super::NumberField;
use super::Q;
use super::Stop;
use super::checkpoint;
use super::coefficients::Coefficients;
use super::trace_envelope::TraceEnvelope;
use plane::Plane;
use residue::Embedding;

pub(in super::super) use jets::LaurentJet;
pub(in super::super) use space::Divisor;
pub(in super::super) use space::DivisorFiber;
pub(in super::super) use space::Principal;
pub(in super::super) use space::principal_function;

/// Separate bounds for closed residue arithmetic, strict transform trees,
/// analytic precision and the global linear problem.
#[derive(Clone, Copy, Debug)]
pub(in super::super) struct LocalBudget {
    /// Maximum absolute residue degree or primitive étale algebra dimension.
    pub(in super::super) residue_degree: usize,
    /// Maximum total degree of a chart equation or coordinate map.
    pub(in super::super) chart_degree: usize,
    /// Maximum number of terms in one chart equation or coordinate map.
    pub(in super::super) chart_terms: usize,
    /// Maximum number of chart vertices processed for one fiber.
    pub(in super::super) chart_nodes: usize,
    /// Maximum working Taylor precision or explicit jet width.
    pub(in super::super) jet_terms: usize,
    /// Maximum entries in a primitive-element or Riemann–Roch matrix.
    pub(in super::super) matrix_entries: usize,
}

impl Default for LocalBudget {
    fn default() -> Self {
        Self {
            residue_degree: 64,
            chart_degree: 96,
            chart_terms: 4_096,
            chart_nodes: 256,
            jet_terms: 160,
            matrix_entries: 131_072,
        }
    }
}

/// A closed point of the base projective line.
#[derive(Clone, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub(in super::super) enum BasePlace {
    /// Monic irreducible polynomial in the `x` chart, in ascending degree.
    Finite(QPoly),
    /// The point `t=1/x=0` of the reciprocal chart.
    Infinity,
}

impl BasePlace {
    const fn degree(&self) -> usize {
        match self {
            | Self::Finite(p) => p.len().saturating_sub(1),
            | Self::Infinity => 1,
        }
    }
}

/// An admitted separable integral plane presentation. If the caller needs
/// claims for one connected analytic branch, it must separately establish
/// the field/component interpreted by that branch.
pub(in super::super) struct Curve {
    defining: Arc<[QPoly]>,
    extension: Extension,
    plane: Option<PlaneModel>,
    infinity_discriminant_order: Option<usize>,
}

impl Curve {
    /// Creates the exact finite separable algebra defined by a monic
    /// polynomial with coefficients in `Q[x]`.
    pub(in super::super) fn new(defining: Vec<QPoly>) -> Result<Self, Stop> {
        checkpoint()?;
        if defining.iter().any(|coefficient| {
            coefficient.last().is_some_and(Zero::is_zero)
                || coefficient.iter().any(|q| q.denom() <= &0.into())
        }) {
            return Err(Stop::Unsupported);
        }
        let extension = Extension::new(defining.clone()).ok_or(Stop::Unsupported)?;
        let plane = PlaneModel::new(defining.clone()).ok();
        let infinity_discriminant_order = plane
            .as_ref()
            .map(|_| 0)
            .or_else(|| integral_affine(&defining, &extension));
        Ok(Self {
            defining: defining.into(),
            extension,
            plane,
            infinity_discriminant_order,
        })
    }

    pub(in super::super) fn defining(&self) -> &[QPoly] {
        &self.defining
    }

    /// Exact arithmetic of the admitted finite separable presentation.
    pub(in super::super) const fn extension(&self) -> &Extension {
        &self.extension
    }

    pub(in super::super) const fn plane_model(&self) -> Option<&PlaneModel> {
        self.plane.as_ref()
    }

    fn envelope(
        &self,
        denominator: &[Q],
        infinity: usize,
        budget: Budget,
    ) -> Result<TraceEnvelope<'_>, Stop> {
        if let Some(discriminant_order) = self.infinity_discriminant_order
            && let Ok(envelope) = TraceEnvelope::integral_power_basis(
                &self.extension,
                denominator,
                infinity,
                discriminant_order,
                budget,
            )
        {
            return Ok(envelope);
        }
        TraceEnvelope::new(&self.extension, denominator, infinity, budget)
    }

    /// Resolves every closed point over the supplied base place and checks
    /// completeness in that fiber. The boundary includes infinity.
    pub(in super::super) fn fiber(
        &self,
        base: BasePlace,
        budget: LocalBudget,
    ) -> Result<Fiber, Stop> {
        checkpoint()?;
        let is_infinity = base == BasePlace::Infinity;
        let (field, alpha) = match &base {
            | BasePlace::Finite(p) => residue::monic_root(p, budget)?,
            | BasePlace::Infinity => residue::monic_root(&[Q::zero(), Q::one()], budget)?,
        };
        let degree = self.extension.degree();
        let scale = self.extension.infinity_scale();
        let mut equation = Plane::default();
        for (y_power, coefficients) in self.defining.iter().enumerate() {
            for (x_power, coefficient) in coefficients.iter().enumerate() {
                if coefficient.is_zero() {
                    continue;
                }
                let power = if is_infinity {
                    scale
                        .checked_mul(degree - y_power)
                        .and_then(|n| n.checked_sub(x_power))
                        .ok_or(Stop::Arithmetic)?
                } else {
                    x_power
                };
                equation.add_term(
                    &field,
                    (power, y_power),
                    field.embed(coefficient.clone()),
                    budget,
                )?;
            }
        }
        // Shift the base first. The exceptional polynomial is then the
        // complete affine fiber in the (integral) second coordinate.
        let zero = field.embed(Q::zero());
        let equation = equation.translated(&field, &alpha, &zero, budget)?;
        let specialized = equation.exceptional(&field);
        if specialized.len() != degree + 1 {
            return Err(Stop::Arithmetic);
        }
        let mut closed = Vec::new();
        let mut remaining = budget.chart_nodes;
        for (factor, _) in residue::square_free(&field, &specialized)? {
            for embedding in residue::closed_points(&field, &factor, budget)? {
                let base_origin = embedding.lift(&alpha);
                let chart = Center {
                    equation: translate_lift(&equation, &embedding, budget)?,
                    base_delta: Plane::monomial((1, 0), embedding.field.embed(Q::one())),
                    generator: Plane::monomial((0, 1), embedding.field.embed(Q::one()))
                        .translated(
                            &embedding.field,
                            &embedding.field.embed(Q::zero()),
                            &embedding.root,
                            budget,
                        )?,
                    field: embedding.field,
                    base_origin,
                };
                normalize(chart, degree, budget, &mut remaining, &mut closed)?;
            }
        }
        let mut covered = 0usize;
        let base_degree = base.degree();
        for branch in &closed {
            let (f, remainder) = (
                branch.absolute_degree() / base_degree,
                branch.absolute_degree() % base_degree,
            );
            if remainder != 0 {
                return Err(Stop::Arithmetic);
            }
            covered = covered
                .checked_add(branch.ramification.checked_mul(f).ok_or(Stop::Budget)?)
                .ok_or(Stop::Budget)?;
        }
        if covered != degree {
            return Err(Stop::Arithmetic);
        }
        Ok(Fiber {
            defining: Arc::clone(&self.defining),
            base,
            branches: closed,
        })
    }

    /// Covers all possible finite poles of `f dx` and always includes
    /// infinity. The finite generator is integral, so a pole at finite
    /// distance must lie over a denominator factor of the element.
    pub(in super::super) fn possible_pole_fibers(
        &self,
        integrand: &Element,
        budget: LocalBudget,
    ) -> Result<Vec<Fiber>, Stop> {
        checkpoint()?;
        if integrand.coefficients().len() > self.extension.degree() {
            return Err(Stop::Unsupported);
        }
        // A verified smooth affine plane curve has the regular differential
        // dx/P_Y = -dY/P_x. The reduced coefficients of P_Y*f therefore
        // give a complete set of finite pole fibers of f dx without the
        // apparent singularities of the inverse separant.
        let weighted;
        let integrand = if self.infinity_discriminant_order.is_some() {
            weighted = self
                .extension
                .multiply_by_separant(integrand)
                .ok_or(Stop::Arithmetic)?;
            &weighted
        } else {
            integrand
        };
        let (_, denominator) = integrand
            .over_common_denominator()
            .ok_or(Stop::Arithmetic)?;
        if denominator.len() > budget.matrix_entries {
            return Err(Stop::Budget);
        }
        let factored = poly::factor_checked(&denominator);
        checkpoint()?;
        let (_, factors) = factored.ok_or(Stop::Unsupported)?;
        let mut result = Vec::new();
        for (factor, _) in factors {
            let rational: Vec<_> = factor.into_iter().map(Q::from_integer).collect();
            result.push(self.fiber(BasePlace::Finite(poly::monic(&rational)), budget)?);
        }
        result.push(self.fiber(BasePlace::Infinity, budget)?);
        Ok(result)
    }

    /// Rebuilds the whole fiber. An incomplete list of branches is rejected.
    pub(in super::super) fn check_fiber(
        &self,
        fiber: &Fiber,
        budget: LocalBudget,
    ) -> Result<bool, Stop> {
        Ok(self.fiber(fiber.base.clone(), budget)? == *fiber)
    }
}

/// Square-free discriminant implies a maximal affine order by the index
/// formula. This certifies the finite power basis even if the given plane
/// closure has singularities, or the branches over infinity are ramified.
fn integral_affine(
    defining: &[QPoly],
    extension: &Extension,
) -> Option<usize> {
    let degree = extension.degree();
    let maximum_degree = degree
        .checked_mul(degree - 1)?
        .checked_mul(extension.infinity_scale())?;
    if maximum_degree > Budget::default().columns {
        return None;
    }
    let discriminant = trace_discriminant(defining).ok()?;
    let discriminant_degree = discriminant.len().checked_sub(1)?;
    if poly::gcd(&discriminant, &poly::derivative(&discriminant)).len() != 1 {
        return None;
    }
    maximum_degree.checked_sub(discriminant_degree)
}

/// A complete deterministic list of closed normalized points over one
/// base place. Indices used in order assertions refer to this list.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super) struct Fiber {
    defining: Arc<[QPoly]>,
    base: BasePlace,
    branches: Vec<ClosedPlace>,
}

impl Fiber {
    /// The exact base place of the fiber.
    pub(in super::super) const fn base(&self) -> &BasePlace {
        &self.base
    }

    /// Disjoint normalized branches in deterministic order.
    pub(in super::super) fn branches(&self) -> &[ClosedPlace] {
        &self.branches
    }

    fn place_for(
        &self,
        curve: &Curve,
        branch: usize,
    ) -> Result<&ClosedPlace, Stop> {
        if self.defining != curve.defining {
            return Err(Stop::Unsupported);
        }
        self.branches.get(branch).ok_or(Stop::Unsupported)
    }

    /// Exact interval of a Laurent expansion in the chosen uniformizer.
    #[allow(
        dead_code,
        reason = "Laurent jet inspection helper for normalized places"
    )]
    pub(in super::super) fn jet(
        &self,
        curve: &Curve,
        branch: usize,
        element: &Element,
        first: i64,
        past_last: i64,
        budget: LocalBudget,
    ) -> Result<LaurentJet, Stop> {
        let place = self.place_for(curve, branch)?;
        jets::expand(curve, &self.base, place, element, first, past_last, budget)
    }

    /// Laurent coefficients of `f dx` with respect to the branch
    /// uniformizer. The chain rule accounts for both finite ramification
    /// and `dx=-dt/t²` at infinity.
    pub(in super::super) fn differential_jet(
        &self,
        curve: &Curve,
        branch: usize,
        integrand: &Element,
        first: i64,
        past_last: i64,
        budget: LocalBudget,
    ) -> Result<LaurentJet, Stop> {
        let place = self.place_for(curve, branch)?;
        jets::expand_differential(
            curve, &self.base, place, integrand, first, past_last, budget,
        )
    }

    /// Every possible negative Laurent coefficient of `f dx`. Its start
    /// is the structural lower bound, so a consumer can distinguish an
    /// empty principal part from a prematurely truncated residue-only jet.
    pub(in super::super) fn differential_principal_part(
        &self,
        curve: &Curve,
        branch: usize,
        integrand: &Element,
        budget: LocalBudget,
    ) -> Result<LaurentJet, Stop> {
        let place = self.place_for(curve, branch)?;
        let first = jets::differential_lower_bound(curve, &self.base, place, integrand)?
            .unwrap_or(0)
            .min(0);
        self.differential_jet(curve, branch, integrand, first, 0, budget)
    }

    /// Replays fiber coverage and all requested Laurent coefficients of
    /// `f dx`. For a residue, request `[-1, 0)`.
    #[allow(dead_code, reason = "differential jet replay helper")]
    pub(in super::super) fn check_differential_jet(
        &self,
        curve: &Curve,
        branch: usize,
        integrand: &Element,
        interval: std::ops::Range<i64>,
        evidence: &LaurentJet,
        budget: LocalBudget,
    ) -> Result<bool, Stop> {
        Ok(curve.check_fiber(self, budget)?
            && self.differential_jet(
                curve,
                branch,
                integrand,
                interval.start,
                interval.end,
                budget,
            )? == *evidence)
    }

    /// Checks the entire fiber, then checks the exact requested interval.
    /// A shorter vector or a shifted interval never proves missing zeros.
    #[allow(dead_code, reason = "Laurent jet replay helper")]
    pub(in super::super) fn check_jet(
        &self,
        curve: &Curve,
        branch: usize,
        element: &Element,
        interval: std::ops::Range<i64>,
        evidence: &LaurentJet,
        budget: LocalBudget,
    ) -> Result<bool, Stop> {
        Ok(curve.check_fiber(self, budget)?
            && self.jet(curve, branch, element, interval.start, interval.end, budget)? == *evidence)
    }
}

/// A normal local branch with an explicit coefficient field and regular
/// plane chart. One chart coordinate is the exact uniformizer.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super) struct ClosedPlace {
    center: Center,
    ramification: usize,
}

impl ClosedPlace {
    /// Ramification index over the base parameter.
    pub(in super::super) const fn ramification(&self) -> usize {
        self.ramification
    }

    /// Absolute residue degree over `Q`.
    pub(in super::super) fn absolute_degree(&self) -> usize {
        self.center.field.generator().len() - 1
    }

    /// Exact closed residue field for the Laurent coefficients.
    pub(in super::super) const fn residue_field(&self) -> &NumberField {
        &self.center.field
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct Center {
    field: NumberField,
    equation: Plane,
    base_delta: Plane,
    generator: Plane,
    base_origin: Number,
}

fn translate_lift(
    plane: &Plane,
    embedding: &Embedding,
    budget: LocalBudget,
) -> Result<Plane, Stop> {
    plane.lift(embedding).translated(
        &embedding.field,
        &embedding.field.embed(Q::zero()),
        &embedding.root,
        budget,
    )
}

fn normalize(
    center: Center,
    degree: usize,
    budget: LocalBudget,
    remaining: &mut usize,
    output: &mut Vec<ClosedPlace>,
) -> Result<(), Stop> {
    checkpoint()?;
    *remaining = remaining.checked_sub(1).ok_or(Stop::Budget)?;
    if center.equation.coefficient((0, 0)).is_some() {
        return Err(Stop::Arithmetic);
    }
    if center.equation.coefficient((0, 1)).is_some()
        || center.equation.coefficient((1, 0)).is_some()
    {
        let length = degree.checked_add(1).ok_or(Stop::Budget)?;
        if length > budget.jet_terms {
            return Err(Stop::Budget);
        }
        let [u, v] = center.equation.regular_series(&center.field, length)?;
        let base_series = center.base_delta.evaluate(&center.field, &u, &v, length);
        let ramification = base_series
            .iter()
            .position(|c| !center.field.is_zero(c))
            .ok_or(Stop::Arithmetic)?;
        if ramification == 0 {
            return Err(Stop::Arithmetic);
        }
        output.push(ClosedPlace { center, ramification });
        return Ok(());
    }
    // Finite slopes [1:v] are exhausted in this chart, and only the
    // complementary slope [0:1] is considered in the other chart.
    let horizontal = center
        .equation
        .strict_transform(&center.field, false, budget)?;
    let horizontal_base = center
        .base_delta
        .total_transform(&center.field, false, budget)?;
    let horizontal_generator = center
        .generator
        .total_transform(&center.field, false, budget)?;
    let finite_slopes = residue::monic(&center.field, horizontal.exceptional(&center.field))?;
    for (factor, _) in residue::square_free(&center.field, &finite_slopes)? {
        for embedding in residue::closed_points(&center.field, &factor, budget)? {
            let branch = Center {
                equation: translate_lift(&horizontal, &embedding, budget)?,
                base_delta: translate_lift(&horizontal_base, &embedding, budget)?,
                generator: translate_lift(&horizontal_generator, &embedding, budget)?,
                base_origin: embedding.lift(&center.base_origin),
                field: embedding.field,
            };
            normalize(branch, degree, budget, remaining, output)?;
        }
    }
    let vertical = center
        .equation
        .strict_transform(&center.field, true, budget)?;
    if vertical.coefficient((0, 0)).is_none() {
        let branch = Center {
            equation: vertical,
            base_delta: center
                .base_delta
                .total_transform(&center.field, true, budget)?,
            generator: center
                .generator
                .total_transform(&center.field, true, budget)?,
            ..center
        };
        normalize(branch, degree, budget, remaining, output)?;
    }
    Ok(())
}
