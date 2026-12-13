//! Checked symbolic products of independent measures restricted by exact
//! indicator domains. The surface binder can retain dependent bounds.

use std::collections::BTreeSet;
use std::sync::Arc;

use num_traits::Signed;

use crate::deduction::AnalyticExpr;
use crate::deduction::AtomicMass;
use crate::deduction::BoxAxis;
use crate::deduction::BoxEndpoint;
use crate::deduction::Context;
use crate::deduction::DependentEndpoint;
use crate::deduction::DependentInterval;
use crate::deduction::MeasureExpr;
use crate::deduction::MeasureIntegralCertificate;
use crate::deduction::MeasureIntegralClaim;
use crate::deduction::MeasureIntegralDecision;
use crate::deduction::MeasureIntegralUnknown;
use crate::deduction::MeasureRegion;
use crate::deduction::Rational;
use crate::deduction::RealForm;
use crate::deduction::Relation;
use crate::deduction::bounded_measure_coordinate;
use crate::graph::Arity;
use crate::graph::Cx;
use crate::graph::DimRule;
use crate::graph::Graph;
use crate::graph::Kernel;
use crate::graph::LogicalForm;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::OpDescriptor;
use crate::graph::OpFlags;
use crate::graph::OpId;
use crate::graph::Outcome;
use crate::graph::RuleError;
use crate::graph::SymbolId;
use crate::graph::Tier;
use crate::graph::VaryingArguments;
use crate::graph::op::core;
use crate::graph::rule::Installer;
use crate::kernel::infer::term;
use crate::kernel::signature::Signature;
use crate::kernel::signature::TypeExpr;
use crate::kernel::signature::Variadic;

use super::interchange::lower_analytic;
use super::interchange::lower_analytic_from as lower_scoped;

const MAX_SLOTS: usize = 4;
const MAX_SYNTAX: usize = 512;
const MAX_DEPTH: usize = 96;

/// These tags are issued by registration, never inferred from op spelling.
#[derive(Clone, Copy, PartialEq, Eq)]
enum MeasureSyntax {
    Integral,
    Lebesgue,
    Counting,
    Named,
    FiniteAtomic,
    Atom,
    Restrict,
    Weighted,
}

#[derive(Clone, Copy)]
struct SwapMeasure {
    op: OpId,
    integral: OpId,
    restrict: OpId,
    weighted: OpId,
    infinity: OpId,
    joint: super::joint_measure::JointSwap,
}

pub(super) fn install(
    i: &mut Installer<'_>,
    infinity: OpId,
) -> Result<(), RuleError> {
    let tag = |i: &mut Installer<'_>, descriptor: OpDescriptor, syntax, dimension| {
        let signature = match syntax {
            | MeasureSyntax::Lebesgue | MeasureSyntax::Counting => {
                Signature::new(Vec::new(), term())
            },
            | MeasureSyntax::Named => Signature::new(vec![TypeExpr::Symbol], term()),
            | MeasureSyntax::FiniteAtomic => {
                Signature::new(Vec::new(), term()).variadic(Variadic {
                    min: 0,
                    max: None,
                    elem: term(),
                })
            },
            | MeasureSyntax::Atom => Signature::new(vec![TypeExpr::Real, TypeExpr::Real], term()),
            | MeasureSyntax::Restrict | MeasureSyntax::Weighted => {
                Signature::new(vec![term(); 2], term())
            },
            | MeasureSyntax::Integral => {
                Signature::new(
                    vec![term(), TypeExpr::Symbol, term(), term(), term()],
                    term(),
                )
            },
        };
        let op = i.op(descriptor.signature(signature.with_dim(dimension)))?;
        i.graph().ops_mut().set_attr(op, syntax);
        i.dim(op, dimension);
        Ok::<OpId, RuleError>(op)
    };
    for (name, arity, syntax, doc) in [
        (
            "measure_lebesgue",
            Arity::Fixed(0),
            MeasureSyntax::Lebesgue,
            "Lebesgue measure on one real coordinate.",
        ),
        (
            "measure_counting",
            Arity::Fixed(0),
            MeasureSyntax::Counting,
            "Counting measure supported on the integers.",
        ),
        (
            "measure_named",
            Arity::Fixed(1),
            MeasureSyntax::Named,
            "A lexical measure with explicitly checked contracts.",
        ),
        (
            "measure_atomic",
            Arity::Variadic,
            MeasureSyntax::FiniteAtomic,
            "Finite positive atomic measure from `measure_atom` entries.",
        ),
        (
            "measure_atom",
            Arity::Fixed(2),
            MeasureSyntax::Atom,
            "An exact real point and a nonnegative rational mass.",
        ),
    ] {
        tag(
            i,
            OpDescriptor::new(name, arity).doc(doc),
            syntax,
            DimRule::NonMetric,
        )?;
    }
    let restrict = tag(
        i,
        OpDescriptor::new("measure_restrict", Arity::Fixed(2))
            .doc("Restrict a measure to its indicator region, with zero contribution outside it."),
        MeasureSyntax::Restrict,
        DimRule::NonMetric,
    )?;
    let weighted = tag(
        i,
        OpDescriptor::new("measure_weighted", Arity::Fixed(2)).doc(
            "Weight a measure by a finite nonnegative Borel density in the scope of its integral.",
        ),
        MeasureSyntax::Weighted,
        DimRule::NonMetric,
    )?;
    let integral = tag(i, OpDescriptor::new("measure_integral", Arity::Fixed(5))
        .binder(1, 0b00101).flags(OpFlags::HEAVY).cost(100)
        .doc("`measure_integral(body, x, measure, lower, upper)` binds `x` in the integrand and in measure restrictions and densities. Ends are inclusive and may depend on outer coordinates."),
        MeasureSyntax::Integral, DimRule::SumOver { f: 0, index: 1 })?;
    i.graph()
        .ops_mut()
        .set_attr(integral, VaryingArguments(&[1]));
    let joint = super::joint_measure::install(i)?;
    let op = i.op(OpDescriptor::new("swap_measure_integrals", Arity::Fixed(1))
        .flags(OpFlags::HEAVY).cost(1000).signature(Signature::new(vec![term()],term()).with_dim(DimRule::Same(0)))
        .doc("Reverse the nested measure integrals after checking Tonelli or Fubini, keeping the original indicator domain."))?;
    i.dim(op, DimRule::Same(0));
    i.kernel(
        "calculus/checked-measure-swap",
        Tier::Reduce,
        SwapMeasure {
            op,
            integral,
            restrict,
            weighted,
            infinity,
            joint,
        },
    );
    Ok(())
}

#[derive(Clone, Copy)]
struct RawFactor {
    variable: NodeId,
    symbol: SymbolId,
    measure: NodeId,
    lower: NodeId,
    upper: NodeId,
}

#[derive(Clone)]
enum AmbientEnd {
    Original(NodeId),
    Exact(Rational),
    Unbounded,
}

/// Original region operands with their lexical source scope, so a free
/// occurrence of an inner binder's name in an outer expression stays free.
struct GuardSource {
    at: usize,
    guard: Guard,
}

enum Guard {
    Region(NodeId),
    Lower(NodeId),
    Upper(NodeId),
}

struct DensitySource {
    at: usize,
    node: NodeId,
    expression: Arc<AnalyticExpr>,
}

#[derive(Default)]
struct MeasureOperands {
    guards: Vec<GuardSource>,
    regions: Vec<MeasureRegion>,
    densities: Vec<DensitySource>,
}

struct MeasurePlan {
    body: NodeId,
    factors: Vec<RawFactor>,
    bases: Vec<NodeId>,
    ambient_ends: Vec<[AmbientEnd; 2]>,
    guards: Vec<GuardSource>,
    densities: Vec<DensitySource>,
    claim: MeasureIntegralClaim,
}

fn syntax(
    graph: &Graph,
    node: NodeId,
) -> Option<MeasureSyntax> {
    graph.ops().attr(graph.op(node)).copied()
}

fn parts(
    graph: &Graph,
    root: NodeId,
) -> Option<(NodeId, Vec<RawFactor>)> {
    let mut pending = root;
    let mut factors = Vec::<RawFactor>::new();
    while syntax(graph, pending) == Some(MeasureSyntax::Integral) {
        let &[body, variable, measure, lower, upper] = graph.children(pending) else {
            return None;
        };
        let symbol = graph.as_symbol(variable)?;
        if factors.len() >= MAX_SLOTS || factors.iter().any(|factor| factor.symbol == symbol) {
            return None;
        }
        factors.push(RawFactor {
            variable,
            symbol,
            measure,
            lower,
            upper,
        });
        pending = body;
    }
    if factors.is_empty() {
        return None;
    }
    factors.reverse();
    Some((pending, factors))
}

pub(super) fn node_rational(
    graph: &Graph,
    node: NodeId,
) -> Option<Rational> {
    graph
        .exact_real_form(node, |_| false)?
        .constant_value()
        .cloned()
}

fn lower_measure(
    graph: &Graph,
    node: NodeId,
    at: usize,
    coordinates: &[NodeId],
    operands: &mut MeasureOperands,
    fuel: &mut usize,
) -> Option<(NodeId, MeasureExpr)> {
    let mut base = node;
    loop {
        *fuel = fuel.checked_sub(1)?;
        match (syntax(graph, base)?, graph.children(base)) {
            | (MeasureSyntax::Restrict, &[inner, predicate]) => {
                operands.regions.push(lower_region(
                    graph,
                    predicate,
                    coordinates,
                    at,
                    fuel,
                    MAX_DEPTH,
                )?);
                operands.guards.push(GuardSource {
                    at,
                    guard: Guard::Region(predicate),
                });
                base = inner;
            },
            | (MeasureSyntax::Weighted, &[inner, density]) => {
                operands.densities.push(DensitySource {
                    at,
                    node: density,
                    expression: lower_scoped(graph, density, coordinates, at, fuel, MAX_DEPTH)?,
                });
                base = inner;
            },
            | (MeasureSyntax::Lebesgue, []) => return Some((base, MeasureExpr::Lebesgue)),
            | (MeasureSyntax::Counting, []) => return Some((base, MeasureExpr::CountingIntegers)),
            | (MeasureSyntax::Named, &[subject]) if !coordinates[at..].contains(&subject) => {
                let name = graph.interner().symbol_name(graph.as_symbol(subject)?);
                return Some((base, MeasureExpr::Declared(name.into())));
            },
            | (MeasureSyntax::FiniteAtomic, entries) => {
                let atoms = entries
                    .iter()
                    .map(|&entry| {
                        *fuel = fuel.checked_sub(1)?;
                        if syntax(graph, entry) != Some(MeasureSyntax::Atom) {
                            return None;
                        }
                        let &[point, weight] = graph.children(entry) else {
                            return None;
                        };
                        let point = node_rational(graph, point)?;
                        let weight = node_rational(graph, weight)?;
                        (!weight.is_negative()).then_some(AtomicMass { point, weight })
                    })
                    .collect::<Option<_>>()?;
                return Some((base, MeasureExpr::FiniteAtomic(atoms)));
            },
            | _ => return None,
        }
    }
}

/// Lower a fiber whose observation slot is declared by its own binder.
pub(super) fn lower_fiber_measure(
    graph: &Graph,
    source: NodeId,
    observation: NodeId,
    fuel: &mut usize,
) -> Option<MeasureExpr> {
    let mut operands = MeasureOperands::default();
    let (_, mut measure) = lower_measure(graph, source, 0, &[observation], &mut operands, fuel)?;
    for density in operands.densities {
        measure = MeasureExpr::Weighted {
            base: Box::new(measure),
            density: density.expression,
        };
    }
    if !operands.regions.is_empty() {
        measure = MeasureExpr::Restrict {
            base: Box::new(measure),
            region: MeasureRegion::And(operands.regions),
        };
    }
    Some(measure)
}

fn lower_region(
    graph: &Graph,
    node: NodeId,
    coordinates: &[NodeId],
    first: usize,
    fuel: &mut usize,
    depth: usize,
) -> Option<MeasureRegion> {
    *fuel = fuel.checked_sub(1)?;
    let depth = depth.checked_sub(1)?;
    let form = graph.ops().attr(graph.op(node))?;
    let args = graph.children(node);
    let lower = |node, fuel: &mut usize| lower_region(graph, node, coordinates, first, fuel, depth);
    Some(match (form, args) {
        | (LogicalForm::Truth(true), []) => MeasureRegion::All,
        | (LogicalForm::Truth(false), []) => MeasureRegion::Empty,
        | (LogicalForm::Comparison(relation), &[left, right]) => {
            MeasureRegion::Comparison {
                left: lower_scoped(graph, left, coordinates, first, fuel, depth)?,
                relation: *relation,
                right: lower_scoped(graph, right, coordinates, first, fuel, depth)?,
            }
        },
        | (LogicalForm::And | LogicalForm::Or, args) => {
            let children = args
                .iter()
                .map(|&child| lower(child, fuel))
                .collect::<Option<_>>()?;
            if matches!(form, LogicalForm::And) {
                MeasureRegion::And(children)
            } else {
                MeasureRegion::Or(children)
            }
        },
        | (LogicalForm::Not, &[arg]) => MeasureRegion::Not(Box::new(lower(arg, fuel)?)),
        | _ => return None,
    })
}

pub(super) fn infinity_sign(
    graph: &Graph,
    node: NodeId,
    infinity: OpId,
) -> Option<bool> {
    if graph.op(node) == infinity && graph.children(node).is_empty() {
        return Some(true);
    }
    if graph.op(node) == core::MUL
        && let &[a, b] = graph.children(node)
        && [(a, b), (b, a)].into_iter().any(|(coefficient, other)| {
            graph
                .as_number(coefficient)
                .is_some_and(|number| number == &Number::from(-1))
                && graph.op(other) == infinity
                && graph.children(other).is_empty()
        })
    {
        return Some(false);
    }
    None
}

struct EndpointInput<'a> {
    coordinates: &'a [NodeId],
    infinity: OpId,
}

impl EndpointInput<'_> {
    #[allow(
        clippy::too_many_arguments,
        reason = "Endpoint lowering needs the axis orientation, ambient domain, symbol scope and remaining budget together"
    )]
    fn endpoint(
        &self,
        graph: &Graph,
        node: NodeId,
        at: usize,
        lower: bool,
        ambient: &[BoxAxis],
        outer_symbols: &mut BTreeSet<Arc<str>>,
        fuel: &mut usize,
    ) -> Option<(AmbientEnd, Option<BoxEndpoint>, Option<DependentEndpoint>)> {
        if let Some(positive) = infinity_sign(graph, node, self.infinity) {
            return (positive != lower).then_some((AmbientEnd::Unbounded, None, None));
        }
        let outer = &self.coordinates[at + 1..];
        let dependent = outer.iter().any(|&axis| {
            graph
                .as_symbol(axis)
                .is_some_and(|s| graph.contains_free(node, s))
        });
        if !dependent
            && let Some(form) = graph.exact_real_form(node, |name| {
                outer_symbols.insert(name.into());
                true
            })
        {
            return Some((
                AmbientEnd::Original(node),
                Some(BoxEndpoint::Closed(form)),
                None,
            ));
        }
        let expression = lower_scoped(graph, node, self.coordinates, at + 1, fuel, MAX_DEPTH)?;
        let known = bounded_measure_coordinate(&expression, ambient)
            .map(|bound| if lower { -bound } else { bound });
        let (end, axis) = known.map_or((AmbientEnd::Unbounded, None), |bound| {
            let axis = BoxEndpoint::Closed(RealForm::constant(bound.clone()));
            (AmbientEnd::Exact(bound), Some(axis))
        });
        Some((
            end,
            axis,
            Some(DependentEndpoint {
                expression,
                closed: true,
            }),
        ))
    }
}

fn request(
    graph: &Graph,
    root: NodeId,
) -> Option<MeasurePlan> {
    let (body, factors) = parts(graph, root)?;
    let infinity = graph.ops().lookup("oo")?;
    let coordinates: Vec<_> = factors.iter().map(|factor| factor.variable).collect();
    let n = factors.len();
    let mut fuel = MAX_SYNTAX;
    let integrand = lower_analytic(graph, body, &coordinates, &mut fuel, MAX_DEPTH)?;
    let mut operands = MeasureOperands::default();
    let (bases, measures): (Vec<_>, Vec<_>) = factors
        .iter()
        .enumerate()
        .map(|(slot, factor)| {
            lower_measure(
                graph,
                factor.measure,
                slot,
                &coordinates,
                &mut operands,
                &mut fuel,
            )
        })
        .collect::<Option<Vec<_>>>()?
        .into_iter()
        .unzip();
    let endpoints = EndpointInput {
        coordinates: &coordinates,
        infinity,
    };
    let mut outer_symbols = BTreeSet::new();
    let mut ambient = vec![
        BoxAxis {
            lower: None,
            upper: None
        };
        n
    ];
    let mut ambient_ends = vec![[AmbientEnd::Unbounded, AmbientEnd::Unbounded]; n];
    let mut dependent = vec![
        DependentInterval {
            lower: None,
            upper: None
        };
        n
    ];
    for (at, factor) in factors.iter().enumerate().rev() {
        let (lower, lo_axis, lo_dep) = endpoints.endpoint(
            graph,
            factor.lower,
            at,
            true,
            &ambient,
            &mut outer_symbols,
            &mut fuel,
        )?;
        let (upper, hi_axis, hi_dep) = endpoints.endpoint(
            graph,
            factor.upper,
            at,
            false,
            &ambient,
            &mut outer_symbols,
            &mut fuel,
        )?;
        if lo_dep.is_some() {
            operands.guards.push(GuardSource {
                at,
                guard: Guard::Lower(factor.lower),
            });
        }
        if hi_dep.is_some() {
            operands.guards.push(GuardSource {
                at,
                guard: Guard::Upper(factor.upper),
            });
        }
        ambient[at] = BoxAxis {
            lower: lo_axis,
            upper: hi_axis,
        };
        ambient_ends[at] = [lower, upper];
        dependent[at] = DependentInterval {
            lower: lo_dep,
            upper: hi_dep,
        };
    }
    operands
        .regions
        .push(MeasureRegion::from_dependent_bounds(&dependent)?);
    // Each density lives in its original binder's scope, which can include
    // outer coordinates. Attach it to the full product to retain that scope.
    let mut product = MeasureExpr::Product(measures);
    for density in &operands.densities {
        product = MeasureExpr::Weighted {
            base: Box::new(product),
            density: Arc::clone(&density.expression),
        };
    }
    let measure = MeasureExpr::Restrict {
        base: Box::new(product),
        region: MeasureRegion::And(operands.regions),
    };
    let claim = MeasureIntegralClaim {
        measure,
        ambient,
        integrand,
        outer_symbols,
    };
    Some(MeasurePlan {
        body,
        factors,
        bases,
        ambient_ends,
        guards: operands.guards,
        densities: operands.densities,
        claim,
    })
}

pub fn explain(
    graph: &Graph,
    root: NodeId,
    context: &Context,
) -> MeasureIntegralDecision {
    let Some(plan) = request(graph, root) else {
        return MeasureIntegralDecision::Unknown(MeasureIntegralUnknown::UnsupportedForm);
    };
    context.decide_measure_integral(plan.claim)
}

pub fn check(
    graph: &Graph,
    root: NodeId,
    context: &Context,
    proof: &MeasureIntegralCertificate,
) -> bool {
    request(graph, root).is_some_and(|plan| context.check_measure_integral(&plan.claim, proof))
}

impl SwapMeasure {
    fn reverse(
        &self,
        graph: &mut Graph,
        plan: &MeasurePlan,
    ) -> Option<NodeId> {
        let n = plan.factors.len();
        if n < 2 {
            return None;
        }
        let mut variables = Vec::with_capacity(n);
        let captures = |graph: &Graph, factor: &RawFactor, slot: usize| {
            plan.ambient_ends.iter().flatten().any(|bound| {
                matches!(bound, AmbientEnd::Original(node)
                if graph.contains_free(*node, factor.symbol))
            }) || plan
                .bases
                .iter()
                .any(|&node| graph.contains_free(node, factor.symbol))
                || plan.densities.iter().any(|density| {
                    slot < density.at && graph.contains_free(density.node, factor.symbol)
                })
                || plan.guards.iter().any(|guard| {
                    match guard.guard {
                        | Guard::Region(node) => {
                            slot < guard.at && graph.contains_free(node, factor.symbol)
                        },
                        | Guard::Lower(node) | Guard::Upper(node) => {
                            slot <= guard.at && graph.contains_free(node, factor.symbol)
                        },
                    }
                })
        };
        for (slot, factor) in plan.factors.iter().enumerate() {
            let variable = if captures(graph, factor, slot) {
                let fresh = graph.interner_mut().fresh_symbol("measure");
                graph.symbol_node(fresh)
            } else {
                factor.variable
            };
            variables.push(variable);
        }
        let rebind = |graph: &mut Graph, mut subtree: NodeId, first: usize| {
            for (factor, &variable) in plan.factors[first..].iter().zip(&variables[first..]) {
                if variable != factor.variable {
                    subtree = graph.substitute(subtree, factor.variable, variable);
                }
            }
            subtree
        };
        let mut guard_terms = Vec::new();
        let le = graph.ops().lookup("le")?;
        if !matches!(
            graph.ops().attr::<LogicalForm>(le),
            Some(LogicalForm::Comparison(Relation::Le))
        ) {
            return None;
        }
        for source in &plan.guards {
            let coordinate = *variables.get(source.at)?;
            let condition = match source.guard {
                | Guard::Region(node) => rebind(graph, node, source.at),
                | Guard::Lower(node) => {
                    let node = rebind(graph, node, source.at + 1);
                    graph.try_node(le, &[node, coordinate])?
                },
                | Guard::Upper(node) => {
                    let node = rebind(graph, node, source.at + 1);
                    graph.try_node(le, &[coordinate, node])?
                },
            };
            guard_terms.push(condition);
        }
        let region = match guard_terms.as_slice() {
            | [] => None,
            | &[region] => Some(region),
            | _ => {
                let and = graph.ops().lookup("and")?;
                if !matches!(graph.ops().attr::<LogicalForm>(and), Some(LogicalForm::And)) {
                    return None;
                }
                Some(graph.try_node(and, &guard_terms)?)
            },
        };
        let mut body = rebind(graph, plan.body, 0);
        for (at, (&base, ends)) in plan.bases.iter().zip(&plan.ambient_ends).enumerate().rev() {
            let mut measure = base;
            if at == n - 1 {
                // The new innermost measure can see all bound coordinates.
                // Keep the density as a measure operand and retain the body
                // and indicator as separate guarded source expressions.
                for density in plan.densities.iter().rev() {
                    let weight = rebind(graph, density.node, density.at);
                    measure = graph.try_node(self.weighted, &[measure, weight])?;
                }
                if let Some(region) = region {
                    measure = graph.try_node(self.restrict, &[measure, region])?;
                }
            }
            let lower = self.ambient_node(graph, &ends[0], true)?;
            let upper = self.ambient_node(graph, &ends[1], false)?;
            body = graph.try_node(
                self.integral,
                &[body, *variables.get(at)?, measure, lower, upper],
            )?;
        }
        Some(body)
    }

    fn ambient_node(
        &self,
        graph: &mut Graph,
        end: &AmbientEnd,
        lower: bool,
    ) -> Option<NodeId> {
        match end {
            | AmbientEnd::Original(node) => Some(*node),
            | AmbientEnd::Exact(value) => Some(graph.num(Number::rat(value.clone()))),
            | AmbientEnd::Unbounded => {
                let infinity = graph.try_node(self.infinity, &[])?;
                if lower {
                    let minus_one = graph.int(-1);
                    graph.try_node(core::MUL, &[minus_one, infinity])
                } else {
                    Some(infinity)
                }
            },
        }
    }

    fn verified(
        &self,
        graph: &mut Graph,
        root: NodeId,
    ) -> Option<NodeId> {
        let &[request_node] = graph.children(root) else {
            return None;
        };
        if super::joint_measure::JointSwap::accepts(graph, request_node) {
            return self.joint.verified(graph, root, request_node);
        }
        let plan = request(graph, request_node)?;
        let empty = Context::default();
        let context = graph.deduction_context().unwrap_or(&empty);
        let MeasureIntegralDecision::Proven(proof) =
            context.decide_measure_integral(plan.claim.clone())
        else {
            return None;
        };
        let support = if graph.traces_proofs() {
            Some(context.check_measure_integral_with_support(&plan.claim, &proof)?)
        } else {
            if !context.check_measure_integral(&plan.claim, &proof) {
                return None;
            }
            None
        };
        let answer = self.reverse(graph, &plan)?;
        if let Some(support) = support {
            graph.propose_certified_equality(root, answer, support.into());
        }
        graph.retain_proof_source(answer);
        Some(answer)
    }
}

impl Kernel for SwapMeasure {
    fn ops(&self) -> Vec<OpId> {
        vec![self.op]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        root: NodeId,
    ) -> Outcome {
        if cx.env.numeric || !cx.graph.is_proof_source(root) {
            return Outcome::Pass;
        }
        self.verified(cx.graph, root)
            .map_or(Outcome::Pass, Outcome::Equal)
    }
}
