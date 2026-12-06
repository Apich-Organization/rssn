//! Algebraic integration over a finite separable extension of `Q(x)`.
//!
//! The power basis is sufficient for differential arithmetic. To bound
//! primitives at every place without first normalizing the affine order, use
//! traces against that integral power basis. The traces have polynomial
//! coordinates after the finite poles of the primitive have been cleared.
//!
//! The radical path follows [Bronstein, §§2.1–2.5][bronstein] for the
//! integral basis, Hermite reduction, and the residue divisor. Its
//! principal-function constraints are imposed at each finite place and at
//! infinity. Positive results are differentiated in the exact algebra
//! before rendering the selected analytic branch. [Trager][trager]
//! gives the general divisor-class algorithm over algebraic function
//! fields.
//!
//! [bronstein]: https://www-sop.inria.fr/cafe/Manuel.Bronstein/publications/issac98.pdf
//! [trager]: https://hdl.handle.net/1721.1/15391

mod chart;
mod closed_fibers;
mod elliptic;
mod field;
mod general;
mod hyperelliptic;
mod jacobian;
mod logarithms;
mod radical;
mod reduction;
mod riemann_roch;
mod syntax;
#[cfg(test)]
mod tests;

pub(super) use jacobian::RelativeKummerOrder;
pub(super) use jacobian::relative_kummer_multiple;
pub(super) use jacobian::relative_kummer_order;
pub(super) use riemann_roch::normalized_places::constant_field::constant_components;
pub(super) use riemann_roch::normalized_places::constant_field::split_constant_polynomials;

pub(super) use syntax::Root;
pub(super) use syntax::TragerDecision;
pub(super) use syntax::TragerObstruction;
pub(super) use syntax::analyze;
pub(super) use syntax::find_root;
pub(super) use syntax::fractional_power;
pub(super) use syntax::integrate;

pub(super) use general::PlaneIntegration;
pub(super) use general::PlaneObstruction;
pub(super) use general::analyze_plane;
pub(super) use general::analyze_plane_residues;
pub(super) use general::check_plane_obstruction;
pub(super) use general::explicit_plane_obstruction;
