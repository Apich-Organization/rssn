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
use crate::deduction::higher_order::Support;
use crate::deduction::higher_order::Term;
use crate::deduction::higher_order::Theory;
use crate::deduction::higher_order::UnknownReason;
use crate::deduction::higher_order::prove_with_support;

use super::EqualitySupport;
use super::Graph;
use super::LogicalForm;
use super::NodeId;
use super::Payload;
use super::SymbolId;
use super::op::core;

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
/// literals, sums, products, positive integer powers and application of mapped functions. Graph
/// binders and operator-specific computation are outside this model. Only
/// equality and order premises proved in `context` enter the typed goal. The graph
/// supplies a candidate and remains unchanged.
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
    let mut lower = Lowering::new(graph, query.bindings, limits.steps)?;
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
        parameters: query
            .bindings
            .iter()
            .map(|(_, sort)| sort.clone())
            .collect(),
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
    bindings: &'a [(NodeId, Sort)],
    parameters: HashMap<SymbolId, u32>,
    terms: HashMap<NodeId, Term>,
    steps: usize,
}

impl<'a> Lowering<'a> {
    fn new(
        graph: &'a Graph,
        bindings: &'a [(NodeId, Sort)],
        steps: usize,
    ) -> Check<Self> {
        let mut lower = Self {
            graph,
            bindings,
            parameters: HashMap::new(),
            terms: HashMap::new(),
            steps,
        };
        for (index, &(node, _)) in bindings.iter().enumerate() {
            lower.spend(1)?;
            if !graph.contains(node) {
                return Err(CheckError::Unbound);
            }
            let symbol = graph.as_symbol(node).ok_or(CheckError::Type)?;
            let index = u32::try_from(index).map_err(|_| CheckError::Budget)?;
            if lower.parameters.insert(symbol, index).is_some() {
                return Err(CheckError::Duplicate);
            }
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
        if let Some(term) = self.terms.get(&node) {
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
                Term::Parameter(*self.parameters.get(&symbol).ok_or(CheckError::Unbound)?)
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
        self.terms.insert(node, term.clone());
        Ok(term)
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
        let (left, relation, right) = match &predicate {
            | Term::Equal(left, right) => (left, Relation::Eq, right),
            | Term::Less(left, right) => (left, Relation::Lt, right),
            | Term::LessEqual(left, right) => (left, Relation::Le, right),
            | _ => return Ok(None),
        };
        let mut inputs = BTreeSet::new();
        let Some(left) = self.real_form(context, left, &mut inputs, depth)? else {
            return Ok(None);
        };
        let Some(right) = self.real_form(context, right, &mut inputs, depth)? else {
            return Ok(None);
        };
        let comparison = Comparison::new(left, relation, &right);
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
                let Some(&(node, Sort::Real)) = self.bindings.get(*index as usize) else {
                    return Ok(None);
                };
                let symbol = self.graph.as_symbol(node).ok_or(CheckError::Unbound)?;
                let name = self.graph.interner().symbol_name(symbol);
                if !context.declares_real(name) {
                    return Ok(None);
                }
                inputs.insert(Arc::from(name));
                Some(RealForm::symbol(name))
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
