//! Replay ordinary graph equality candidates in a nominal typed model.

use std::collections::BTreeSet;
use std::collections::HashMap;
use std::sync::Arc;

use crate::deduction::Certificate as RealCertificate;
use crate::deduction::Comparison;
use crate::deduction::Context;
use crate::deduction::Rational;
use crate::deduction::RealForm;
use crate::deduction::Relation;
use crate::deduction::higher_order::Certificate;
use crate::deduction::higher_order::CheckError;
use crate::deduction::higher_order::Goal;
use crate::deduction::higher_order::Limits;
use crate::deduction::higher_order::Sort;
use crate::deduction::higher_order::Structure;
use crate::deduction::higher_order::Support;
use crate::deduction::higher_order::Term;
use crate::deduction::higher_order::Theory;
use crate::deduction::higher_order::UnknownReason;
use crate::deduction::higher_order::checked_normal_form;
use crate::deduction::higher_order::prove_with_support;
use crate::deduction::higher_order::quadratic_comparison;
use crate::deduction::higher_order::scoped_sort;

use super::EqualitySupport;
use super::Graph;
use super::LogicalForm;
use super::NodeId;
use super::Payload;
use super::SymbolId;
use super::op::core;
use super::theorem::point_parts;

const MAX_PREMISES: usize = 64;

type Check<T> = Result<T, CheckError>;

/// One equality proposed by a normal symbolic graph in an explicit typed model.
pub struct TypedGraphQuery<'a> {
    /// A concrete node from the graph, before any choice of class representative.
    pub left: NodeId,
    /// The other candidate node from the same graph.
    pub right: NodeId,
    /// Distinct nominal symbol leaves and their types, in typed parameter order.
    pub bindings: &'a [(NodeId, Sort)],
    /// Concrete equality or order predicates to check in the current real context.
    pub premises: &'a [NodeId],
}

/// The ordinary context evidence for a premise used by a typed certificate.
#[derive(Clone, Debug)]
pub struct TypedGraphPremise {
    /// The admitted premise's position in the typed goal.
    pub index: usize,
    /// The concrete graph predicate provided in the query.
    pub node: NodeId,
    /// The comparison over the original nominal symbols.
    pub comparison: Comparison,
    /// Ordinary exact-real evidence replayable in the supplied context.
    pub certificate: RealCertificate,
    /// Checked real-domain requirements and source premise origins.
    pub support: EqualitySupport,
}

/// The translated equality and its reusable checked typed proof.
#[derive(Clone, Debug)]
pub struct TypedGraphProof {
    /// The typed statement with only independently established graph premises.
    pub goal: Goal,
    /// Evidence replayable against `goal` and the supplied typed theory.
    pub certificate: Arc<Certificate>,
    /// The typed premises and named theorems actually used in that replay.
    pub typed_support: Support,
    /// Ordinary context evidence for precisely the imported premises used.
    pub premises: Vec<TypedGraphPremise>,
}

/// Result of replaying a normal graph proposal in the typed kernel.
#[derive(Clone, Debug)]
pub enum TypedGraphResult {
    /// A checked typed equality with its normal-context provenance.
    Proven(TypedGraphProof),
    /// The proposal was absent or the bounded typed search did not establish it.
    Unknown(UnknownReason),
}

/// Build and independently check a typed equality from an ordinary e-class.
///
/// Symbols are mapped by concrete identity. The two sides support exact
/// literals, sums, products, positive integer powers and function applications.
/// The built-in `evaluate_at(body, x, point)` becomes a typed lambda applied
/// to the point. Only free symbols require bindings. Other graph binders
/// and operator-specific computation are outside this model. Only
/// equality and order premises proved in `context` enter the typed goal.
/// Mixed quadratic comparisons can be recast as exact signed squares
/// before replay. The graph supplies a candidate and remains unchanged.
///
/// # Errors
/// Invalid graph handles, duplicate or missing bindings, unsupported syntax,
/// or ill-typed translated terms are reported as checker errors.
pub fn prove_typed_graph_candidate(
    graph: &Graph,
    context: &Context,
    theory: &Theory,
    query: &TypedGraphQuery<'_>,
    limits: Limits,
) -> Check<TypedGraphResult> {
    match prove_candidate(graph, context, theory, query, limits) {
        | Err(CheckError::Budget) => Ok(TypedGraphResult::Unknown(UnknownReason::Budget)),
        | outcome => outcome,
    }
}

fn prove_candidate(
    graph: &Graph,
    context: &Context,
    theory: &Theory,
    query: &TypedGraphQuery<'_>,
    limits: Limits,
) -> Check<TypedGraphResult> {
    if query.premises.len() > MAX_PREMISES {
        return Err(CheckError::Budget);
    }
    let mut lower = Lowering::new(graph, theory, query.bindings, limits.steps)?;
    let depth = limits.depth.min(128);
    let left = lower.term(query.left, depth)?;
    let right = lower.term(query.right, depth)?;
    if !graph.same(query.left, query.right) {
        return Ok(TypedGraphResult::Unknown(UnknownReason::Unresolved));
    }
    let mut premises = Vec::new();
    let mut sources = Vec::new();
    for &node in query.premises {
        if let Some((predicate, source)) =
            lower.check_premise(context, node, premises.len(), depth)?
        {
            sources.push(source);
            premises.push(predicate);
        }
    }
    let goal = Goal {
        parameters: lower.sorts,
        premises,
        conclusion: left.equal(right),
    };
    let limits = Limits {
        steps: lower.steps,
        ..limits
    };
    let (certificate, typed_support) = match prove_with_support(theory, &goal, limits)? {
        | Ok(checked) => checked,
        | Err(reason) => return Ok(TypedGraphResult::Unknown(reason)),
    };
    sources.retain(|source| typed_support.premises().contains(&source.index));
    Ok(TypedGraphResult::Proven(TypedGraphProof {
        goal,
        certificate,
        typed_support,
        premises: sources,
    }))
}

struct Lowering<'a> {
    graph: &'a Graph,
    theory: &'a Theory,
    bindings: &'a [(NodeId, Sort)],
    parameters: HashMap<SymbolId, u32>,
    sorts: Vec<Sort>,
    bound: Vec<(SymbolId, Sort)>,
    // Each frame is interned under its parent. A shared node can be free,
    // bound, or bound at different indices under two equally deep frames.
    scope: usize,
    frames: HashMap<(usize, SymbolId, NodeId), (usize, Sort)>,
    terms: HashMap<(usize, NodeId), Term>,
    steps: usize,
}

impl<'a> Lowering<'a> {
    fn new(
        graph: &'a Graph,
        theory: &'a Theory,
        bindings: &'a [(NodeId, Sort)],
        steps: usize,
    ) -> Check<Self> {
        let mut lower = Self {
            graph,
            theory,
            bindings,
            parameters: HashMap::new(),
            sorts: Vec::new(),
            bound: Vec::new(),
            scope: 0,
            frames: HashMap::new(),
            terms: HashMap::new(),
            steps,
        };
        for (index, &(node, ref sort)) in bindings.iter().enumerate() {
            lower.spend(1)?;
            if !graph.contains(node) {
                return Err(CheckError::Unbound);
            }
            let symbol = graph.as_symbol(node).ok_or(CheckError::Type)?;
            let index = u32::try_from(index).map_err(|_| CheckError::Budget)?;
            if lower.parameters.insert(symbol, index).is_some() {
                return Err(CheckError::Duplicate);
            }
            lower.sorts.push(sort.clone());
        }
        Ok(lower)
    }

    fn spend(
        &mut self,
        depth: usize,
    ) -> Check<usize> {
        self.steps = self.steps.checked_sub(1).ok_or(CheckError::Budget)?;
        depth.checked_sub(1).ok_or(CheckError::Budget)
    }

    fn term(
        &mut self,
        node: NodeId,
        depth: usize,
    ) -> Check<Term> {
        let depth = self.spend(depth)?;
        if let Some(term) = self.terms.get(&(self.scope, node)) {
            return Ok(term.clone());
        }
        let graph = self.graph;
        if !graph.contains(node) {
            return Err(CheckError::Unbound);
        }
        let children = graph.children(node);
        let term = match (graph.op(node), children) {
            | (core::SYM, []) => {
                let symbol = graph.as_symbol(node).ok_or(CheckError::Rule)?;
                if let Some(index) = self.bound.iter().rev().position(|(id, _)| *id == symbol) {
                    Term::Bound(u32::try_from(index).map_err(|_| CheckError::Budget)?)
                } else {
                    Term::Parameter(*self.parameters.get(&symbol).ok_or(CheckError::Unbound)?)
                }
            },
            | (core::LIT, []) => {
                match graph.payload(node) {
                    | Some(Payload::Bool(true)) => Term::Truth,
                    | Some(Payload::Bool(false)) => Term::Falsehood,
                    | Some(Payload::Num(number)) if number.is_exact() => {
                        Term::Real(number.to_rational().ok_or(CheckError::Type)?)
                    },
                    | _ => return Err(CheckError::Type),
                }
            },
            | (core::ADD | core::MUL, children) => {
                let add = graph.op(node) == core::ADD;
                let combine = if add {
                    Term::add_real
                } else {
                    Term::multiply_real
                };
                let identity = || Term::Real(Rational::from_integer(i32::from(!add).into()));
                match children {
                    | [] => identity(),
                    | [only] => combine(self.term(*only, depth)?, identity()),
                    | _ => self.associative(children, combine, depth)?,
                }
            },
            | (core::POW, [base, exponent]) => {
                // A class alias of an integer is insufficient. Neither
                // negative powers nor 0^0 have total real semantics here.
                if !graph.contains(*exponent) {
                    return Err(CheckError::Unbound);
                }
                let exponent = graph
                    .as_number(*exponent)
                    .and_then(super::Number::to_i64)
                    .filter(|&n| n > 0)
                    .ok_or(CheckError::Rule)?;
                let exponent = usize::try_from(exponent).map_err(|_| CheckError::Budget)?;
                if exponent > self.steps {
                    return Err(CheckError::Budget);
                }
                let value = self.term(*base, depth)?;
                if exponent == 1 {
                    // Enforce the real sort even for an identity power.
                    value.multiply_real(Term::Real(Rational::from_integer(1.into())))
                } else {
                    self.power(&value, exponent, depth)?
                }
            },
            | (core::APPLY, [head, args @ ..]) if !args.is_empty() => {
                if args.len() > depth {
                    return Err(CheckError::Budget);
                }
                let function = self.term(*head, depth)?;
                args.iter().try_fold(function, |function, &arg| {
                    Ok(function.apply(self.term(arg, depth)?))
                })?
            },
            | (core::EQ, [left, right]) => {
                self.term(*left, depth)?.equal(self.term(*right, depth)?)
            },
            | (_, [_, _, _]) => {
                let [body, variable, point] = point_parts(graph, node).ok_or(CheckError::Rule)?;
                self.at_point(body, variable, point, depth)?
            },
            | (op, [a, b]) => {
                let Some(LogicalForm::Comparison(relation)) = graph.ops().attr::<LogicalForm>(op)
                else {
                    return Err(CheckError::Rule);
                };
                let a = self.term(*a, depth)?;
                let b = self.term(*b, depth)?;
                match relation {
                    | Relation::Eq => a.equal(b),
                    | Relation::Lt => a.less(b),
                    | Relation::Le => a.less_equal(b),
                    | Relation::Gt => b.less(a),
                    | Relation::Ge => b.less_equal(a),
                    | Relation::Ne => return Err(CheckError::Rule),
                }
            },
            | _ => return Err(CheckError::Rule),
        };
        self.terms.insert((self.scope, node), term.clone());
        Ok(term)
    }

    fn at_point(
        &mut self,
        body: NodeId,
        variable: NodeId,
        point: NodeId,
        depth: usize,
    ) -> Check<Term> {
        if !self.graph.contains(variable) {
            return Err(CheckError::Unbound);
        }
        let symbol = self.graph.as_symbol(variable).ok_or(CheckError::Type)?;
        // The declaration scopes only over the body. In particular the
        // point may refer to a shadowed declaration with a different sort.
        let argument = self.term(point, depth)?;
        let parent = self.scope;
        let key = (parent, symbol, point);
        let (scope, domain) = if let Some(frame) = self.frames.get(&key) {
            frame.clone()
        } else {
            let domain = scoped_sort(
                self.theory,
                &self.sorts,
                self.bound.iter().map(|(_, sort)| sort.clone()).collect(),
                &argument,
                &mut self.steps,
                depth,
            )?;
            let scope = self.frames.len().checked_add(1).ok_or(CheckError::Budget)?;
            self.frames.insert(key, (scope, domain.clone()));
            (scope, domain)
        };
        self.scope = scope;
        self.bound.push((symbol, domain.clone()));
        let body = self.term(body, depth);
        self.bound.pop();
        self.scope = parent;
        Ok(Term::lambda(domain, body?).apply(argument))
    }

    // A flat variadic operator must not turn into a linear-depth proof
    // tree. Associativity is exact for both of these real operations.
    fn associative(
        &mut self,
        children: &[NodeId],
        combine: fn(Term, Term) -> Term,
        depth: usize,
    ) -> Check<Term> {
        if let [only] = children {
            return self.term(*only, depth);
        }
        let depth = self.spend(depth)?;
        let (left, right) = children.split_at(children.len() / 2);
        Ok(combine(
            self.associative(left, combine, depth)?,
            self.associative(right, combine, depth)?,
        ))
    }

    fn power(
        &mut self,
        base: &Term,
        exponent: usize,
        depth: usize,
    ) -> Check<Term> {
        let depth = self.spend(depth)?;
        if exponent == 1 {
            return Ok(base.clone());
        }
        let half = self.power(base, exponent / 2, depth)?;
        let half = Arc::new(half);
        let square = Term::MultiplyReal(Arc::clone(&half), half);
        Ok(if exponent.is_multiple_of(2) {
            square
        } else {
            square.multiply_real(base.clone())
        })
    }

    fn check_premise(
        &mut self,
        context: &Context,
        node: NodeId,
        index: usize,
        depth: usize,
    ) -> Check<Option<(Term, TypedGraphPremise)>> {
        let predicate = self.term(node, depth)?;
        let mut inputs = BTreeSet::new();
        let normal;
        let comparison_term = if self.frames.is_empty() {
            &predicate
        } else {
            // Conversion can erase a point. Require all original free real
            // inputs in this context, even when the body ignores its slot.
            let mut pending = vec![(&predicate, depth)];
            let mut beta = false;
            while let Some((term, remaining)) = pending.pop() {
                let remaining = self.spend(remaining)?;
                match term.structure() {
                    | Structure::Binary(_, a, b) => {
                        pending.push((a, remaining));
                        pending.push((b, remaining));
                    },
                    | Structure::Binder(_, _, body) => {
                        beta = true;
                        pending.push((body, remaining));
                    },
                    | Structure::Atom => {
                        if let Term::Parameter(index) = term
                            && self.real_input(context, *index, &mut inputs)?.is_none()
                        {
                            return Ok(None);
                        }
                    },
                }
            }
            if beta {
                normal = checked_normal_form(
                    self.theory,
                    &self.sorts,
                    &predicate,
                    &mut self.steps,
                    depth,
                )?;
                &normal
            } else {
                &predicate
            }
        };
        let (left, relation, right) = match comparison_term {
            | Term::Equal(left, right) => (left, Relation::Eq, right),
            | Term::Less(left, right) => (left, Relation::Lt, right),
            | Term::LessEqual(left, right) => (left, Relation::Le, right),
            | _ => return Ok(None),
        };
        let comparison = if let Some(a) = self.real_form(context, left, &mut inputs, depth)?
            && let Some(b) = self.real_form(context, right, &mut inputs, depth)?
        {
            Comparison::new(a, relation, &b)
        } else {
            let mut steps = self.steps;
            let projected =
                quadratic_comparison(left, relation, right, &mut steps, depth, |term| {
                    let Term::Parameter(index) = term else {
                        return Ok(None);
                    };
                    self.real_input(context, *index, &mut inputs)
                });
            self.steps = steps;
            let Some(comparison) = projected? else {
                return Ok(None);
            };
            comparison
        };
        let Some(certificate) = context.prove(&comparison) else {
            return Ok(None);
        };
        Ok(context
            .check_with_support(&comparison, &certificate)
            .map(|premises| {
                inputs.extend(premises.required_real_inputs().iter().cloned());
                let support = EqualitySupport {
                    premises,
                    real_inputs: inputs,
                };
                (
                    predicate,
                    TypedGraphPremise {
                        index,
                        node,
                        comparison,
                        certificate,
                        support,
                    },
                )
            }))
    }

    fn real_input(
        &self,
        context: &Context,
        index: u32,
        inputs: &mut BTreeSet<Arc<str>>,
    ) -> Check<Option<Arc<str>>> {
        let Some(&(node, Sort::Real)) = self.bindings.get(index as usize) else {
            return Ok(None);
        };
        let symbol = self.graph.as_symbol(node).ok_or(CheckError::Unbound)?;
        let name = self.graph.interner().symbol_name(symbol);
        if !context.declares_real(name) {
            return Ok(None);
        }
        let name: Arc<str> = Arc::from(name);
        inputs.insert(Arc::clone(&name));
        Ok(Some(name))
    }

    fn real_form(
        &mut self,
        context: &Context,
        term: &Term,
        inputs: &mut BTreeSet<Arc<str>>,
        depth: usize,
    ) -> Check<Option<RealForm>> {
        let depth = self.spend(depth)?;
        Ok(match term {
            | Term::Parameter(index) => {
                self.real_input(context, *index, inputs)?
                    .map(RealForm::symbol)
            },
            | Term::Real(value) => Some(RealForm::constant(value.clone())),
            | Term::AddReal(a, b) | Term::MultiplyReal(a, b) => {
                let Some(a) = self.real_form(context, a, inputs, depth)? else {
                    return Ok(None);
                };
                let Some(b) = self.real_form(context, b, inputs, depth)? else {
                    return Ok(None);
                };
                if matches!(term, Term::AddReal(..)) {
                    Some(a.add(&b))
                } else {
                    a.multiply(b)
                }
            },
            | _ => None,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::deduction::PremiseOrigin;
    use crate::deduction::higher_order::check;
    use crate::graph::Arity;
    use crate::graph::OpDescriptor;
    use crate::graph::OpId;

    fn point_operator(graph: &mut Graph) -> OpId {
        graph
            .ops_mut()
            .register(OpDescriptor::new("evaluate_at", Arity::Fixed(3)).binder(1, 0b1))
            .unwrap()
    }

    #[test]
    fn point_shadowing_infers_a_function_then_a_real_from_the_outer_slot() {
        let mut graph = Graph::new();
        let point = point_operator(&mut graph);
        graph.mark_point_substitution(point);
        let x = graph.sym("x");
        let a = graph.sym("a");
        let f = graph.sym("f");
        let xa = graph.node(core::APPLY, &[x, a]);
        let inner = graph.node(point, &[x, x, xa]);
        let left = graph.node(point, &[inner, x, f]);
        let right = graph.node(core::APPLY, &[f, a]);
        graph.union(left, right);
        let unary = Sort::arrow(Sort::Real, Sort::Real);
        let query = TypedGraphQuery {
            left,
            right,
            bindings: &[(f, unary.clone()), (a, Sort::Real)],
            premises: &[],
        };
        let theory = Theory::default();
        let context = Context::default();
        let TypedGraphResult::Proven(proof) =
            prove_typed_graph_candidate(&graph, &context, &theory, &query, Limits::default())
                .unwrap()
        else {
            panic!("nested point substitution must replay")
        };
        let body = Term::lambda(Sort::Real, Term::Bound(0))
            .apply(Term::Bound(0).apply(Term::Parameter(1)));
        assert_eq!(
            proof.goal.conclusion,
            Term::lambda(unary, body)
                .apply(Term::Parameter(0))
                .equal(Term::Parameter(0).apply(Term::Parameter(1)))
        );
        check(&theory, &proof.goal, &proof.certificate, Limits::default()).unwrap();
        assert!(matches!(
            prove_typed_graph_candidate(
                &graph,
                &context,
                &theory,
                &query,
                Limits { steps: 6, depth: 32 }
            ),
            Ok(TypedGraphResult::Unknown(UnknownReason::Budget))
        ));
    }

    #[test]
    fn point_replay_avoids_capture_and_never_reuses_a_sibling_slot() {
        let mut graph = Graph::new();
        let point = point_operator(&mut graph);
        graph.mark_point_substitution(point);
        let x = graph.sym("x");
        let y = graph.sym("y");
        let z = graph.sym("z");
        let inner = graph.node(point, &[x, y, z]);
        let nested = graph.node(point, &[inner, x, y]);
        let sibling = graph.node(point, &[x, x, z]);
        graph.union(nested, y);
        graph.union(sibling, inner);
        let context = Context::default();
        let theory = Theory::default();
        let query = TypedGraphQuery {
            left: nested,
            right: y,
            bindings: &[(x, Sort::Real), (y, Sort::Real), (z, Sort::Real)],
            premises: &[],
        };
        assert!(matches!(
            prove_typed_graph_candidate(&graph, &context, &theory, &query, Limits::default()),
            Ok(TypedGraphResult::Proven(_))
        ));
        let wrong = TypedGraphQuery {
            left: sibling,
            right: inner,
            ..query
        };
        assert!(matches!(
            prove_typed_graph_candidate(&graph, &context, &theory, &wrong, Limits::default()),
            Ok(TypedGraphResult::Unknown(UnknownReason::Unresolved))
        ));
    }

    #[test]
    fn point_guard_preserves_erased_real_inputs_and_lexical_evidence() {
        let mut graph = Graph::new();
        let point = point_operator(&mut graph);
        graph.mark_point_substitution(point);
        let a = graph.sym("a");
        let b = graph.sym("b");
        let x = graph.sym("x");
        let z = graph.sym("z");
        let guard = graph.node(core::EQ, &[a, b]);
        let predicate = graph.node(point, &[guard, x, z]);
        graph.union(a, b);
        let query = TypedGraphQuery {
            left: a,
            right: b,
            bindings: &[(a, Sort::Real), (b, Sort::Real), (z, Sort::Real)],
            premises: &[predicate],
        };
        let context = Context::default().assuming_from(
            Comparison::new(RealForm::symbol("a"), Relation::Eq, &RealForm::symbol("b")),
            PremiseOrigin::Lexical(12),
        );
        let theory = Theory::default();
        assert!(matches!(
            prove_typed_graph_candidate(&graph, &context, &theory, &query, Limits::default()),
            Ok(TypedGraphResult::Unknown(UnknownReason::Unresolved))
        ));
        let context = context.with_real("z");
        let TypedGraphResult::Proven(proof) =
            prove_typed_graph_candidate(&graph, &context, &theory, &query, Limits::default())
                .unwrap()
        else {
            panic!("a checked beta-equivalent premise must be usable")
        };
        let [source] = proof.premises.as_slice() else {
            panic!("missing guard source")
        };
        assert_eq!(source.node, predicate);
        assert!(source.support.real_inputs.contains("z"));
        assert!(
            source
                .support
                .premises
                .uses()
                .iter()
                .any(|entry| entry.origin() == PremiseOrigin::Lexical(12))
        );
        assert!(context.check(&source.comparison, &source.certificate));
        check(&theory, &proof.goal, &proof.certificate, Limits::default()).unwrap();
    }

    #[test]
    fn point_replay_requires_private_semantics_and_checks_the_unreduced_body() {
        let mut graph = Graph::new();
        let point = point_operator(&mut graph);
        let x = graph.sym("x");
        let f = graph.sym("f");
        let bare = graph.node(point, &[x, x, f]);
        graph.union(bare, f);
        let context = Context::default();
        let theory = Theory::default();
        let query = TypedGraphQuery {
            left: bare,
            right: f,
            bindings: &[(f, Sort::arrow(Sort::Real, Sort::Real))],
            premises: &[],
        };
        assert!(matches!(
            prove_typed_graph_candidate(&graph, &context, &theory, &query, Limits::default()),
            Err(CheckError::Rule)
        ));
        graph.mark_point_substitution(point);
        let invalid = graph.node(core::ADD, &[x, x]);
        let malformed = graph.node(point, &[invalid, x, f]);
        let wrong = TypedGraphQuery {
            left: malformed,
            right: malformed,
            ..query
        };
        assert!(matches!(
            prove_typed_graph_candidate(&graph, &context, &theory, &wrong, Limits::default()),
            Err(CheckError::Type)
        ));
    }
}
