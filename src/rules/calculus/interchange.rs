//! Analytic operator interchange with checked hypotheses.

use std::collections::BTreeSet;
use std::sync::Arc;

use num_traits::ToPrimitive;

use crate::deduction::AnalyticExpr;
use crate::deduction::AnalyticOperator;
use crate::deduction::AnalyticPredicate;
use crate::deduction::ComposedIntegral;
use crate::deduction::ComposedInterchangeDecision;
use crate::deduction::Context;
use crate::deduction::DominatedConvergenceCertificate;
use crate::deduction::FixedIntervalDerivative;
use crate::deduction::ImproperLeibnizCertificate;
use crate::deduction::IntegralInterchangeDecision;
use crate::deduction::Judgment;
use crate::deduction::MonotoneConvergenceCertificate;
use crate::deduction::OperatorCommutativityCertificate;
use crate::deduction::Predicate;
use crate::deduction::ProofSupport;
use crate::deduction::RealForm;
use crate::deduction::SchwarzSymmetryCertificate;
use crate::graph::AnalyticPrimitive;
use crate::graph::CertifiedDelta;
use crate::graph::CertifiedKernel;
use crate::graph::Cx;
use crate::graph::EqualitySupport;
use crate::graph::Graph;
use crate::graph::Kernel;
use crate::graph::NodeId;
use crate::graph::OpId;
use crate::graph::Outcome;
use crate::graph::ScopedPattern;
use crate::graph::checked_requirements;
use crate::graph::op::core;
use crate::graph::rule::Env;

/// Differentiate inside a fixed compact integral when the function is C1.
pub(super) struct DifferentiateIntegral {
    pub(super) derivative: OpId,
    pub(super) integral: OpId,
}

struct IntegralRequest {
    function: Arc<str>,
    parameter: Arc<str>,
    variable: Arc<str>,
    lower: NodeId,
    upper: NodeId,
}

pub(super) struct ExactEndpoints {
    pub(super) lower: RealForm,
    pub(super) upper: RealForm,
    pub(super) symbols: BTreeSet<Arc<str>>,
}

pub(super) fn exact_endpoints(
    graph: &Graph,
    lower: NodeId,
    upper: NodeId,
) -> Option<ExactEndpoints> {
    // Collect declarations before cancellation removes a symbol from
    // the normalized endpoints. The theorem checks their real domains.
    let mut symbols = BTreeSet::new();
    let mut lower_endpoint = |node| {
        graph.exact_real_form(node, |symbol| {
            symbols.insert(Arc::from(symbol));
            true
        })
    };
    let lower = lower_endpoint(lower)?;
    let upper = lower_endpoint(upper)?;
    Some(ExactEndpoints {
        lower,
        upper,
        symbols,
    })
}

impl Kernel for DifferentiateIntegral {
    fn ops(&self) -> Vec<OpId> {
        vec![self.derivative]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        self.propose(cx, node)
            .map_or(Outcome::Pass, Outcome::Pinned)
    }
}

impl DifferentiateIntegral {
    fn propose(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Option<NodeId> {
        let graph = &mut *cx.graph;
        if graph
            .ops()
            .attr::<crate::graph::CalculusRole>(self.derivative)
            != Some(&crate::graph::CalculusRole::Derivative)
            || graph
                .ops()
                .attr::<crate::graph::CalculusRole>(self.integral)
                != Some(&crate::graph::CalculusRole::Integral)
            || !graph.is_proof_source(node)
        {
            return None;
        }
        let context = graph.deduction_context()?;
        let trace = graph.traces_proofs();
        let declared = match self.decide(graph, node, context) {
            | IntegralInterchangeDecision::Proven(proof) => {
                if trace {
                    context.check_integral_interchange_with_support(proof.claim(), &proof)
                } else {
                    context
                        .check_integral_interchange(proof.claim(), &proof)
                        .then(Default::default)
                }
            },
            | _ => None,
        };
        let support = if let Some(support) = declared {
            support
        } else {
            let context = if cx.env.numeric {
                context
            } else {
                graph.point_context(node)?
            };
            let ComposedInterchangeDecision::Proven(proof) =
                self.decide_composed(graph, node, context)
            else {
                let &[integral, parameter] = graph.children(node) else {
                    return None;
                };
                if graph.op(integral) != self.integral {
                    return None;
                }
                let &[body, variable, lower, upper] = graph.children(integral) else {
                    return None;
                };
                let oo = graph.ops().lookup("oo")?;
                if graph.ops().attr::<crate::graph::CalculusRole>(oo)
                    != Some(&crate::graph::CalculusRole::Infinity)
                {
                    return None;
                }
                let infinite = |n| super::general_measure::infinity_sign(graph, n, oo).is_some();
                if !infinite(lower) && !infinite(upper) {
                    return None;
                }
                let param_name = graph.interner().symbol_name(graph.as_symbol(parameter)?);
                let var_name = graph.interner().symbol_name(graph.as_symbol(variable)?);
                let fn_name = binary_name(graph, body, parameter, variable)?;
                // This global premise covers every fixed half-line and
                // the full line, with local uniformity in the parameter.
                let requirements = [
                    Predicate::Analytic(AnalyticPredicate::C1Binary(Arc::clone(&fn_name))),
                    Predicate::Custom {
                        name: Arc::from("UniformLeibnizFirst"),
                        args: vec![Arc::clone(&fn_name)],
                    },
                ];
                let mut support =
                    EqualitySupport::from(checked_requirements(context, &requirements)?);
                for bound in [lower, upper] {
                    if !infinite(bound) {
                        graph.exact_real_form(bound, |name| {
                            support.real_inputs.insert(Arc::from(name));
                            name != param_name && name != var_name && context.declares_real(name)
                        })?;
                    }
                }
                let cert = ImproperLeibnizCertificate::check(
                    context, &fn_name, param_name, var_name, true, true,
                )
                .ok()?;
                let derivative = graph.try_node(self.derivative, &[body, parameter])?;
                let answer =
                    graph.try_node(self.integral, &[derivative, variable, lower, upper])?;
                graph.retain_proof_source(answer);
                if trace {
                    let judgment = Judgment::from_operator_commutativity(
                        OperatorCommutativityCertificate::ImproperLeibniz(cert),
                        ProofSupport::default(),
                    );
                    graph.propose_judgment(node, answer, judgment.id, support);
                }
                return Some(answer);
            };
            if trace {
                context.check_composed_interchange_with_support(proof.claim(), &proof)?
            } else {
                context
                    .check_composed_interchange(proof.claim(), &proof)
                    .then(Default::default)?
            }
        };
        let &[integral, parameter] = graph.children(node) else {
            return None;
        };
        let &[body, variable, lower, upper] = graph.children(integral) else {
            return None;
        };
        let derivative = graph.try_node(self.derivative, &[body, parameter])?;
        let answer = graph.try_node(self.integral, &[derivative, variable, lower, upper])?;
        graph.retain_proof_source(answer);
        if trace {
            graph.propose_certified_equality(node, answer, support.into());
        }
        Some(answer)
    }

    fn decide_composed(
        &self,
        graph: &Graph,
        node: NodeId,
        context: &Context,
    ) -> ComposedInterchangeDecision {
        fn claim(
            rule: &DifferentiateIntegral,
            graph: &Graph,
            node: NodeId,
        ) -> Option<ComposedIntegral> {
            if graph.op(node) != rule.derivative {
                return None;
            }
            let &[integral, parameter] = graph.children(node) else {
                return None;
            };
            let &[_, variable, lower, upper] = graph.children(integral) else {
                return None;
            };
            let parameter_name: Arc<str> = graph
                .interner()
                .symbol_name(graph.as_symbol(parameter)?)
                .into();
            let _ = graph.as_symbol(variable)?;
            if parameter == variable {
                return None;
            }
            let free = |id| {
                ScopedPattern::Capture {
                    id,
                    arguments: Vec::new(),
                }
            };
            let pattern = ScopedPattern::Node(
                rule.integral,
                vec![
                    ScopedPattern::Capture {
                        id: 0,
                        arguments: vec![0],
                    },
                    ScopedPattern::Declaration,
                    free(1),
                    free(2),
                ],
            );
            let matched = pattern.match_term(graph, integral, 1024)?;
            let integrand = matched.captures.get(&0)?.body();
            let endpoints = exact_endpoints(graph, lower, upper)?;
            let integrand = lower_analytic(graph, integrand, &[parameter, variable], &mut 512, 96)?;
            Some(ComposedIntegral {
                integrand,
                parameter: parameter_name,
                lower: endpoints.lower,
                upper: endpoints.upper,
                endpoint_symbols: endpoints.symbols,
            })
        }

        claim(self, graph, node).map_or(ComposedInterchangeDecision::UnsupportedForm, |claim| {
            context.decide_composed_interchange(claim)
        })
    }

    fn decide(
        &self,
        graph: &Graph,
        node: NodeId,
        context: &Context,
    ) -> IntegralInterchangeDecision {
        let Some(request) = self.match_request(graph, node) else {
            return IntegralInterchangeDecision::UnsupportedForm;
        };
        let Some(endpoints) = exact_endpoints(graph, request.lower, request.upper) else {
            return IntegralInterchangeDecision::UnsupportedBounds;
        };
        context.decide_integral_interchange(FixedIntervalDerivative {
            function: request.function,
            parameter: request.parameter,
            integration_variable: request.variable,
            lower: endpoints.lower,
            upper: endpoints.upper,
            endpoint_symbols: endpoints.symbols,
        })
    }

    fn match_request(
        &self,
        graph: &Graph,
        node: NodeId,
    ) -> Option<IntegralRequest> {
        if graph.op(node) != self.derivative {
            return None;
        }
        let &[integral, parameter] = graph.children(node) else {
            return None;
        };
        let &[_, variable, lower, upper] = graph.children(integral) else {
            return None;
        };
        let free = |id| {
            ScopedPattern::Capture {
                id,
                arguments: Vec::new(),
            }
        };
        let pattern = ScopedPattern::Node(
            self.integral,
            vec![
                ScopedPattern::Node(
                    core::APPLY,
                    vec![
                        free(0),
                        ScopedPattern::Exact(parameter),
                        ScopedPattern::Bound(0),
                    ],
                ),
                ScopedPattern::Declaration,
                free(1),
                free(2),
            ],
        );
        let matched = pattern.match_term(graph, integral, 128)?;
        let head = matched.captures.get(&0)?.body();
        let symbol = |node| {
            Some(Arc::from(
                graph.interner().symbol_name(graph.as_symbol(node)?),
            ))
        };
        Some(IntegralRequest {
            function: symbol(head)?,
            parameter: symbol(parameter)?,
            variable: symbol(variable)?,
            lower,
            upper,
        })
    }
}

pub(super) fn lower_analytic(
    graph: &Graph,
    node: NodeId,
    coordinates: &[NodeId],
    fuel: &mut usize,
    depth: usize,
) -> Option<Arc<AnalyticExpr>> {
    lower_analytic_from(graph, node, coordinates, 0, fuel, depth)
}

/// Lower a lexical subexpression whose slots before `first` are outside
/// the scope of the expression and therefore remain free names.
pub(super) fn lower_analytic_from(
    graph: &Graph,
    node: NodeId,
    coordinates: &[NodeId],
    first: usize,
    fuel: &mut usize,
    depth: usize,
) -> Option<Arc<AnalyticExpr>> {
    use AnalyticOperator as Op;
    *fuel = fuel.checked_sub(1)?;
    let depth = depth.checked_sub(1)?;
    let visible = coordinates.get(first..)?;
    if let Some(offset) = visible.iter().position(|coordinate| *coordinate == node) {
        return Some(Arc::new(AnalyticExpr::Coordinate(first + offset)));
    }
    if let Some(symbol) = graph.as_symbol(node) {
        return Some(Arc::new(AnalyticExpr::Free(
            graph.interner().symbol_name(symbol).into(),
        )));
    }
    if let Some(number) = graph.as_number(node).filter(|number| number.is_exact()) {
        return Some(Arc::new(AnalyticExpr::Rational(number.to_rational()?)));
    }
    let op = graph.op(node);
    let children = graph.children(node);
    let lower =
        |node, fuel: &mut usize| lower_analytic_from(graph, node, coordinates, first, fuel, depth);
    if op == core::APPLY {
        let &[function, left, right] = children else {
            return None;
        };
        if visible.contains(&function) {
            return None;
        }
        let function = graph
            .interner()
            .symbol_name(graph.as_symbol(function)?)
            .into();
        return Some(Arc::new(AnalyticExpr::BinaryFunction(
            function,
            [lower(left, fuel)?, lower(right, fuel)?],
        )));
    }
    let (operator, children) = match op {
        | core::ADD => (Op::Add, children),
        | core::MUL => (Op::Multiply, children),
        | core::POW => {
            let &[base, exponent] = children else {
                return None;
            };
            let exponent = graph
                .as_number(exponent)
                .filter(|number| number.is_exact())?
                .to_rational()?;
            let power = exponent.numer().to_i32()?;
            let base = lower(base, fuel)?;
            let base = match exponent.denom().to_u8()? {
                | 1 => base,
                | 2 => {
                    // Extraction may combine a reciprocal with a square root.
                    // Keep the square root and the reciprocal's separate guards.
                    let root = Arc::new(AnalyticExpr::Primitive(Op::Sqrt, vec![base]));
                    if power == 1 {
                        return Some(root);
                    }
                    root
                },
                | _ => return None,
            };
            return Some(Arc::new(AnalyticExpr::Primitive(
                Op::IntegerPower(power),
                vec![base],
            )));
        },
        | _ => (graph.ops().attr::<AnalyticPrimitive>(op)?.0, children),
    };
    let arguments = children
        .iter()
        .map(|&child| lower(child, fuel))
        .collect::<Option<Vec<_>>>()?;
    Some(Arc::new(AnalyticExpr::Primitive(operator, arguments)))
}

pub fn explain_integral_interchange(
    graph: &Graph,
    node: NodeId,
    context: &Context,
) -> IntegralInterchangeDecision {
    let (Some(derivative), Some(integral)) =
        (graph.ops().lookup("diff"), graph.ops().lookup("defint"))
    else {
        return IntegralInterchangeDecision::UnsupportedForm;
    };
    DifferentiateIntegral { derivative, integral }.decide(graph, node, context)
}

pub fn explain_composed_interchange(
    graph: &Graph,
    node: NodeId,
    context: &Context,
) -> ComposedInterchangeDecision {
    let (Some(derivative), Some(integral)) =
        (graph.ops().lookup("diff"), graph.ops().lookup("defint"))
    else {
        return ComposedInterchangeDecision::UnsupportedForm;
    };
    DifferentiateIntegral { derivative, integral }.decide_composed(graph, node, context)
}

fn binary_name(
    graph: &Graph,
    node: NodeId,
    first: NodeId,
    second: NodeId,
) -> Option<Arc<str>> {
    let &[head, a, b] = graph.children(node) else {
        return None;
    };
    if graph.op(node) != core::APPLY
        || (a, b) != (first, second)
        || head == a
        || head == b
        || a == b
    {
        return None;
    }
    Some(Arc::from(
        graph.interner().symbol_name(graph.as_symbol(head)?),
    ))
}

/// Canonicalizes mixed partial derivatives `diff(diff(f(x, y), b), a)` into
/// lexical variable order `a < b` when `SchwarzSymmetryCertificate` holds.
pub(super) struct SchwarzSymmetry {
    pub(super) derivative: OpId,
}

impl CertifiedKernel for SchwarzSymmetry {
    fn name(&self) -> &'static str {
        "calculus/schwarz-mixed-partial"
    }

    fn certify(
        &self,
        graph: &mut Graph,
        node: NodeId,
        _env: &Env,
    ) -> Option<CertifiedDelta> {
        let &[inner, var_a] = graph.children(node) else {
            return None;
        };
        if graph.op(inner) != self.derivative {
            return None;
        }
        let &[call, var_b] = graph.children(inner) else {
            return None;
        };
        let (Some(sym_a), Some(sym_b)) = (graph.as_symbol(var_a), graph.as_symbol(var_b)) else {
            return None;
        };
        let a_name = graph.interner().symbol_name(sym_a).to_owned();
        let b_name = graph.interner().symbol_name(sym_b).to_owned();
        // Strict lexical order prevents infinite swapping in the e-graph.
        if a_name >= b_name {
            return None;
        }
        let context = graph.deduction_context()?;
        let fn_name = binary_name(graph, call, var_a, var_b)
            .or_else(|| binary_name(graph, call, var_b, var_a))?;
        let cert = SchwarzSymmetryCertificate::check(context, &fn_name, &a_name, &b_name).ok()?;
        let inner_swapped = graph.node(self.derivative, &[call, var_a]);
        let swapped = graph.node(self.derivative, &[inner_swapped, var_b]);
        let judgment = Judgment::from_operator_commutativity(
            OperatorCommutativityCertificate::Schwarz(cert),
            ProofSupport::default(),
        );
        Some(CertifiedDelta::Proven {
            judgment,
            target: Some(swapped),
        })
    }
}

/// Interchanges `limit(defint(f(n, x), x, lo, hi), n, target)` when
/// Monotone or Dominated Convergence is certified in the deduction context.
pub(super) struct LimitIntegralInterchange {
    pub(super) limit: OpId,
    pub(super) defint: OpId,
}

impl CertifiedKernel for LimitIntegralInterchange {
    fn name(&self) -> &'static str {
        "calculus/limit-integral-interchange"
    }

    fn certify(
        &self,
        graph: &mut Graph,
        node: NodeId,
        _env: &Env,
    ) -> Option<CertifiedDelta> {
        let &[inner, param, target] = graph.children(node) else {
            return None;
        };
        if graph.op(inner) != self.defint {
            return None;
        }
        let &[body, x, lo, hi] = graph.children(inner) else {
            return None;
        };
        let (Some(sym_p), Some(sym_x)) = (graph.as_symbol(param), graph.as_symbol(x)) else {
            return None;
        };
        if sym_p == sym_x
            || graph.free_symbols(graph.find(lo)).contains(&sym_p)
            || graph.free_symbols(graph.find(hi)).contains(&sym_p)
        {
            return None;
        }
        let context = graph.deduction_context()?;
        let fn_name = binary_name(graph, body, param, x)?;
        if graph.op(target) != graph.ops().lookup("oo")? || !graph.children(target).is_empty() {
            return None;
        }
        let established = |name: &str| {
            checked_requirements(
                context,
                &[Predicate::Custom {
                    name: Arc::from(name),
                    args: vec![Arc::clone(&fn_name), Arc::from("lebesgue")],
                }],
            )
            .is_some()
        };
        let comm_cert = if established("MonotoneIntegrableLimitFirst")
            && let Ok(mct) =
                MonotoneConvergenceCertificate::check(context, &fn_name, "lebesgue", true)
        {
            OperatorCommutativityCertificate::MonotoneConvergence(mct)
        } else {
            // The supplied domination relation names its witness. Do not
            // infer a uniform envelope from pointwise integrability of f.
            let dct = context.predicates().iter().find_map(|predicate| {
                let Predicate::Custom { name, args } = predicate else {
                    return None;
                };
                let [f, g, measure] = args.as_slice() else {
                    return None;
                };
                if name.as_ref() != "DominatedLimitFirst"
                    || f != &fn_name
                    || measure.as_ref() != "lebesgue"
                {
                    return None;
                }
                DominatedConvergenceCertificate::check(context, f, g, measure, true, true).ok()
            })?;
            OperatorCommutativityCertificate::DominatedConvergence(dct)
        };
        let lim_body = graph.node(self.limit, &[body, param, target]);
        let interchanged = graph.node(self.defint, &[lim_body, x, lo, hi]);
        let judgment = Judgment::from_operator_commutativity(comm_cert, ProofSupport::default());
        Some(CertifiedDelta::Proven {
            judgment,
            target: Some(interchanged),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::Arity;
    use crate::graph::Engine;
    use crate::graph::OpDescriptor;
    use crate::graph::RuleError;
    use crate::graph::RuleSet;
    use crate::graph::rule::Installer;

    #[test]
    fn an_overridden_builtin_spelling_does_not_grant_an_analytic_law() {
        fn register(i: &mut Installer<'_>) -> Result<(), RuleError> {
            i.op(OpDescriptor::new("sin", Arity::Fixed(1))
                .eval(|args| args.first().map_or(f64::NAN, |x| (x - 0.5).recip())))?;
            Ok(())
        }
        let mut graph = Graph::new();
        let sets = [
            RuleSet::new("counterfeit", register),
            crate::rules::calculus::calculus(),
        ];
        Engine::install(&mut graph, &sets).unwrap();
        let request = graph.parse("diff(defint(sin(t)+x,t,0,1),x)").unwrap();
        assert_eq!(
            explain_composed_interchange(&graph, request, &Context::default().with_real("x")),
            ComposedInterchangeDecision::UnsupportedForm
        );
    }
}
