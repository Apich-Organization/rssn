//! Unified registry of special-function residual integrators.
//!
//! Invoked on the canonical minimal reduced residual after Hermite,
//! Rothstein-Trager, and polynomial reduction. Every candidate returned by a
//! registered handler is symbolically differentiated and verified against the
//! residual before acceptance.

use crate::graph::Cx;
use crate::graph::NodeId;

use super::integrate::Functions;
use super::integrate::NormalizedSpecialTable;
use super::integrate::TableFn;

/// Named special-function family in the residual algebra.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum SpecialResidualKind {
    /// Exponential, error, trigonometric, hyperbolic, Fresnel, and incomplete
    /// gamma integrals (`Ei`, `erf`, `erfi`, `Si`, `Ci`, `Shi`, `Chi`, `S`, `C`,
    /// `Gamma(a, x)`).
    HyperexponentialAndMoments,
    /// Logarithmic integral `li` and dilogarithm `Li_2`.
    LogarithmicAndPolylog,
    /// Kummer / algebraic-exponential special residuals.
    Kummer,
    /// Genus-1 Legendre elliptic integrals (`F`, `E`, `Pi`) and abelian reductions.
    EllipticAndAbelian,
    /// Finite differential modules on Airy/Bessel products and special-function chains.
    HolonomicProduct,
    /// External rule registered via `NormalizedSpecialTable` (e.g. Meijer-G).
    ExternalTable,
}

type BuiltinHandler = fn(&mut Cx<'_>, Functions, NodeId, NodeId) -> Option<NodeId>;

/// Registry of residual special-function handlers ordered from most specific
/// structural matches to general table rules.
pub(super) struct SpecialResidualRegistry {
    builtins: &'static [(SpecialResidualKind, BuiltinHandler)],
}

impl SpecialResidualRegistry {
    /// Returns the default built-in registry covering `Ei`, `li`, `erf`/`erfi`,
    /// `Si`/`Ci`/`Shi`/`Chi`, Fresnel `S`/`C`, `Li_2`, `Gamma(a, x)`, and
    /// genus-1 Legendre elliptic integrals `F, E, Pi` and holonomic products.
    pub(super) const fn standard() -> Self {
        Self {
            builtins: &[
                (
                    SpecialResidualKind::HolonomicProduct,
                    super::risch::holonomic::integrate,
                ),
                (
                    SpecialResidualKind::HyperexponentialAndMoments,
                    super::risch::integrate_hyperexponential,
                ),
                (
                    SpecialResidualKind::LogarithmicAndPolylog,
                    super::risch::logarithmic_integral,
                ),
                (SpecialResidualKind::Kummer, super::risch::integrate_kummer),
                (
                    SpecialResidualKind::EllipticAndAbelian,
                    super::risch::integrate_curve_special,
                ),
            ],
        }
    }

    /// Attempts to resolve `residual` using the built-in handlers and any
    /// `NormalizedSpecialTable` rules attached to the `integral` operator.
    pub(super) fn resolve(
        &self,
        cx: &mut Cx<'_>,
        functions: Functions,
        residual: NodeId,
        x: NodeId,
    ) -> Option<NodeId> {
        self.resolve_with_kind(cx, functions, residual, x)
            .map(|(_, node)| node)
    }

    /// Resolves `residual` and returns the matching [`SpecialResidualKind`].
    pub(super) fn resolve_with_kind(
        &self,
        cx: &mut Cx<'_>,
        functions: Functions,
        residual: NodeId,
        x: NodeId,
    ) -> Option<(SpecialResidualKind, NodeId)> {
        for &(kind, handler) in self.builtins {
            crate::cancellation::checkpoint().ok()?;
            if let Some(answer) = handler(cx, functions, residual, x) {
                return Some((kind, answer));
            }
        }
        let integral = cx.graph.ops().lookup("integral")?;
        let additional: Vec<TableFn> = cx
            .graph
            .ops()
            .attr::<NormalizedSpecialTable>(integral)?
            .0
            .clone();
        let target = cx.simplify(residual);
        for rule in additional {
            crate::cancellation::checkpoint().ok()?;
            if let Some(candidate) = rule(cx, residual, x) {
                let derivative = cx.graph.node(functions.diff, &[candidate, x]);
                let derivative = cx.simplify(derivative);
                if cx.graph.same(derivative, target) {
                    return Some((SpecialResidualKind::ExternalTable, candidate));
                }
            }
        }
        None
    }
}
