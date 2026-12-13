//! Semantic contracts for an overload, independent of its ABI signature.
//!
//! Callers use the contract as a verification goal. A specialized lowering
//! requires separate evidence for its premises.
#![expect(
    clippy::useless_let_if_seq,
    reason = "bincode-next 3.2.1 derives generate mutable flags for field layout checks"
)]

use std::collections::BTreeMap;
use std::collections::BTreeSet;
use std::sync::Arc;

use num_traits::Zero;
use serde::Deserialize;
use serde::Serialize;

use crate::deduction::AnalyticPredicate;
use crate::deduction::CheckedLemma;
use crate::deduction::Context;
use crate::deduction::Decision;
use crate::deduction::FloatClassTest;
use crate::deduction::FloatClasses;
use crate::deduction::Operand;
use crate::deduction::Predicate;
use crate::deduction::RealForm;
use crate::deduction::Relation;
use crate::deduction::ScalarDomain;
use crate::graph::Graph;
use crate::graph::Installer;
use crate::graph::Number;
use crate::graph::OpId;
use crate::graph::RuleError;

use super::OpError;
use super::Value;
use super::signature::OpKey;
use super::signature::Rational;
use super::signature::Signature;
use super::signature::TypeExpr;

/// Wire version of the semantic contract table. Overload keys retain their
/// existing binary encoding and identify the same callable signatures.
pub const CONTRACT_VERSION: u32 = 2;
const MAX_NODES: usize = 512;
const MAX_DEPTH: usize = 32;

/// The object of a semantic condition. Slots refer to the selected overload.
#[derive(
    Clone, Debug, Eq, PartialEq, Serialize, Deserialize, bincode_next::Encode, bincode_next::Decode,
)]
pub enum ContractTerm {
    /// Zero-based argument index.
    Argument(u16),
    /// The observable return value.
    Result,
    /// An exact dimensionless scalar literal.
    Rational(Rational),
    /// Mathematical application of a callable argument. Instantiation of a
    /// precondition does not execute this callable.
    Apply {
        /// A term of function type.
        function: Box<Self>,
        /// The function's arguments.
        arguments: Vec<Self>,
    },
    /// Exact arithmetic on two dimensionless scalar expressions.
    Scalar {
        /// The exact operation applied to the operands.
        op: ContractScalar,
        /// First operand.
        left: Box<Self>,
        /// Second operand.
        right: Box<Self>,
    },
}

/// Arithmetic used in logical statements about scalars. Finite binary64
/// inputs are interpreted as their exact values for these operations.
#[derive(
    Clone,
    Copy,
    Debug,
    Eq,
    PartialEq,
    Serialize,
    Deserialize,
    bincode_next::Encode,
    bincode_next::Decode,
)]
pub enum ContractScalar {
    /// Sum.
    Add,
    /// Difference.
    Subtract,
    /// Product.
    Multiply,
    /// Quotient, defined when the denominator is nonzero.
    Divide,
}

impl ContractScalar {
    /// Apply the operation in the exact ordered field.
    #[must_use]
    pub fn exact(
        self,
        left: crate::deduction::Rational,
        right: crate::deduction::Rational,
    ) -> Option<crate::deduction::Rational> {
        // Bound intermediate coefficient sizes even for adversarially
        // nested terms containing externally supplied big integers.
        const MAX_SCALAR_BITS: u64 = 65_536;
        if [left.numer(), left.denom(), right.numer(), right.denom()]
            .iter()
            .any(|number| number.bits() > MAX_SCALAR_BITS)
        {
            return None;
        }
        Some(match self {
            | Self::Add => left + right,
            | Self::Subtract => left - right,
            | Self::Multiply => left * right,
            | Self::Divide if !right.is_zero() => left / right,
            | Self::Divide => return None,
        })
    }

    /// Apply the operation in the proof kernel's real-form fragment.
    #[must_use]
    pub fn form(
        self,
        left: RealForm,
        right: RealForm,
    ) -> Option<RealForm> {
        use crate::deduction::Rational as Exact;
        let value = match self {
            | Self::Add => left.add(&right),
            | Self::Subtract => left.add(&right.scale(&Exact::from_integer((-1).into()))),
            | Self::Multiply => left.multiply(right)?,
            | Self::Divide => {
                let denominator = right.constant_value().filter(|value| !value.is_zero())?;
                left.scale(&denominator.recip())
            },
        };
        Some(value)
    }
}

/// Structural contracts about a function, over its declared input domain.
#[derive(
    Clone,
    Copy,
    Debug,
    Eq,
    PartialEq,
    Serialize,
    Deserialize,
    bincode_next::Encode,
    bincode_next::Decode,
)]
pub enum FunctionContract {
    /// The function is jointly continuous.
    Continuous,
    /// The function is jointly continuously differentiable.
    ContinuouslyDifferentiable,
    /// The function is jointly Borel measurable.
    BorelMeasurable,
    /// The function is pointwise nonnegative.
    Nonnegative,
}

impl FunctionContract {
    /// The analytic judgment for a nominal function of two real arguments.
    #[must_use]
    pub const fn for_binary(
        self,
        identity: Arc<str>,
    ) -> Predicate {
        Predicate::Analytic(match self {
            | Self::Continuous => AnalyticPredicate::ContinuousBinary(identity),
            | Self::ContinuouslyDifferentiable => AnalyticPredicate::C1Binary(identity),
            | Self::BorelMeasurable => AnalyticPredicate::MeasurableBinary(identity),
            | Self::Nonnegative => AnalyticPredicate::NonnegativeBinary(identity),
        })
    }
}

/// A formula over argument or result slots.
#[derive(
    Clone, Debug, Eq, PartialEq, Serialize, Deserialize, bincode_next::Encode, bincode_next::Decode,
)]
pub enum ContractPredicate {
    /// A finite scalar domain judgment.
    Domain(ScalarDomain, ContractTerm),
    /// A comparison in the exact scalar theory.
    Compare(ContractTerm, Relation, ContractTerm),
    /// A property of a higher-order parameter or result.
    Function(FunctionContract, ContractTerm),
    /// All of these statements hold.
    All(Vec<Self>),
    /// At least one of these statements holds.
    Any(Vec<Self>),
    /// The inner statement does not hold.
    Not(Box<Self>),
}

/// A conclusion guarded by hypotheses about the call's arguments.
#[derive(
    Clone, Debug, Eq, PartialEq, Serialize, Deserialize, bincode_next::Encode, bincode_next::Decode,
)]
pub struct ContractGuarantee {
    /// Antecedent, with no reference to the result.
    pub when: Vec<ContractPredicate>,
    /// Conclusion about the result or the relationship between slots.
    pub then: ContractPredicate,
}

/// Semantic statements complementing an overload's representation types.
#[derive(
    Clone,
    Debug,
    Default,
    Eq,
    PartialEq,
    Serialize,
    Deserialize,
    bincode_next::Encode,
    bincode_next::Decode,
)]
pub struct OperatorContract {
    /// Preconditions for invoking the operation in its stated domain.
    pub requires: Vec<ContractPredicate>,
    /// Conditional postconditions of a successful invocation.
    pub ensures: Vec<ContractGuarantee>,
}

impl<C: bincode_next::config::Config> bincode_next::Fingerprint<C> for OperatorContract {
    // The recursive source schema is explicitly versioned. A semantic wire
    // change also invalidates cached checked callables that contain it.
    const SCHEMA_HASH: u64 = C::CONFIG_HASH ^ 0x85e2_77bb_aead_4d81 ^ CONTRACT_VERSION as u64;
}

/// A separately versioned semantic view of installed operators.
#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
pub struct ContractCatalog {
    /// Semantic schema version.
    pub version: u32,
    /// Deterministically ordered entries, keyed by ABI overload.
    pub entries: Vec<(OpKey, OperatorContract)>,
}

impl ContractPredicate {
    /// Evaluate only the formula structure. The supplied checker decides
    /// atomic judgments. An unresolved atom remains unknown.
    pub fn decide(
        &self,
        atom: &impl Fn(&Self) -> Option<bool>,
    ) -> Option<bool> {
        let mut fuel = MAX_NODES;
        self.decide_within(atom, &mut fuel, MAX_DEPTH)
    }

    fn decide_within(
        &self,
        atom: &impl Fn(&Self) -> Option<bool>,
        fuel: &mut usize,
        depth: usize,
    ) -> Option<bool> {
        *fuel = fuel.checked_sub(1)?;
        let depth = depth.checked_sub(1)?;
        match self {
            | Self::All(parts) => check_connective(parts, true, atom, fuel, depth),
            | Self::Any(parts) => check_connective(parts, false, atom, fuel, depth),
            | Self::Not(part) => part.decide_within(atom, fuel, depth).map(|result| !result),
            | _ => atom(self),
        }
    }

    /// Check a condition on concrete scalar values. Callable terms and
    /// symbolic handles yield unresolved scalar judgments.
    #[must_use]
    pub fn check_values(
        &self,
        arguments: &[Value],
        result: Option<&Value>,
    ) -> Option<bool> {
        self.decide(&|atom| atom.check_atom(arguments, result))
    }

    /// Check a clause with actual values and a caller's symbolic premises.
    /// The adapter lowers atomic judgments on its symbolic values. A
    /// symbolic verdict is available only after independent proof replay.
    #[must_use]
    pub fn check_in(
        &self,
        arguments: &[Value],
        result: Option<&Value>,
        context: &Context,
        lower_atom: impl Fn(&Self) -> Option<Predicate>,
    ) -> Option<bool> {
        let atom = |test: &Self| {
            test.check_atom(arguments, result)
                .map(Predicate::Truth)
                .or_else(|| lower_atom(test))
        };
        let replay = |goal: &Predicate| {
            match context.decide_predicate(goal) {
                | Decision::Proven(proof) => context.check_predicate(goal, &proof).then_some(true),
                | Decision::Refuted(proof) => {
                    context
                        .check_predicate(&goal.negate(), &proof)
                        .then_some(false)
                },
                | _ => None,
            }
        };
        let mut fuel = MAX_NODES;
        self.check_values(arguments, result)
            .or_else(|| replay(&self.ground(&atom, &mut fuel, MAX_DEPTH)?))
            .or_else(|| self.decide(&|test| replay(&atom(test)?)))
    }

    /// Establish a reusable exact proposition for a successful contract
    /// check. The conclusion is grounded in the actual call slots and
    /// replays under the receiving scope before it can aid another query.
    #[must_use]
    pub fn prove_in(
        &self,
        arguments: &[Value],
        result: Option<&Value>,
        context: &Context,
        lower_atom: impl Fn(&Self) -> Option<Predicate>,
    ) -> Option<CheckedLemma> {
        let atom = |test: &Self| {
            test.check_atom(arguments, result)
                .map(Predicate::Truth)
                .or_else(|| lower_atom(test))
        };
        let mut fuel = MAX_NODES;
        let goal = self.ground(&atom, &mut fuel, MAX_DEPTH)?;
        if matches!(goal, Predicate::Truth(_)) {
            return None;
        }
        let proof = context.prove_predicate(&goal)?;
        context.checked_lemma(goal, proof)
    }

    fn ground(
        &self,
        atom: &impl Fn(&Self) -> Option<Predicate>,
        fuel: &mut usize,
        depth: usize,
    ) -> Option<Predicate> {
        *fuel = fuel.checked_sub(1)?;
        let depth = depth.checked_sub(1)?;
        match self {
            | Self::Not(part) => Some(part.ground(atom, fuel, depth)?.negate()),
            | Self::All(parts) | Self::Any(parts) => {
                let all = matches!(self, Self::All(_));
                parts.iter().try_fold(Predicate::Truth(all), |known, part| {
                    let part = part.ground(atom, fuel, depth)?;
                    Some(if all {
                        known.and(part)
                    } else {
                        known.or(part)
                    })
                })
            },
            | _ => atom(self),
        }
    }

    fn check_atom(
        &self,
        arguments: &[Value],
        result: Option<&Value>,
    ) -> Option<bool> {
        match self {
            | Self::Domain(domain, term) => {
                match numeric(term, arguments, result)? {
                    | Number::Float(value) => Some(domain.contains_binary64(value)),
                    | value => Some(domain.contains_rational(&value.to_rational()?)),
                }
            },
            | Self::Compare(left, relation, right) => {
                let left = concrete_rational(numeric(left, arguments, result)?)?;
                let right = concrete_rational(numeric(right, arguments, result)?)?;
                Some(match relation {
                    | Relation::Eq => left == right,
                    | Relation::Ne => left != right,
                    | Relation::Lt => left < right,
                    | Relation::Le => left <= right,
                    | Relation::Gt => left > right,
                    | Relation::Ge => left >= right,
                })
            },
            | _ => None,
        }
    }
}

fn check_connective(
    parts: &[ContractPredicate],
    identity: bool,
    atom: &impl Fn(&ContractPredicate) -> Option<bool>,
    fuel: &mut usize,
    depth: usize,
) -> Option<bool> {
    let mut unknown = false;
    for part in parts {
        if *fuel == 0 {
            return None;
        }
        match part.decide_within(atom, fuel, depth) {
            | Some(result) if result != identity => return Some(result),
            | Some(_) => {},
            | None => unknown = true,
        }
    }
    (!unknown).then_some(identity)
}

fn numeric(
    term: &ContractTerm,
    arguments: &[Value],
    result: Option<&Value>,
) -> Option<Number> {
    let mut fuel = MAX_NODES;
    exact_numeric(term, arguments, result, &mut fuel, MAX_DEPTH)
}

fn exact_numeric(
    term: &ContractTerm,
    arguments: &[Value],
    result: Option<&Value>,
    fuel: &mut usize,
    depth: usize,
) -> Option<Number> {
    *fuel = fuel.checked_sub(1)?;
    let depth = depth.checked_sub(1)?;
    let value = match term {
        | ContractTerm::Argument(index) => arguments.get(usize::from(*index))?,
        | ContractTerm::Result => result?,
        | ContractTerm::Rational(r) => {
            return (r.denom > 0).then(|| {
                Number::rat(crate::deduction::Rational::new(
                    r.numer.into(),
                    r.denom.into(),
                ))
            });
        },
        | ContractTerm::Apply { .. } => return None,
        | ContractTerm::Scalar { op, left, right } => {
            let left = concrete_rational(exact_numeric(left, arguments, result, fuel, depth)?)?;
            let right = concrete_rational(exact_numeric(right, arguments, result, fuel, depth)?)?;
            return op.exact(left, right).map(Number::rat);
        },
    };
    match value {
        | Value::Int(value) => Some(Number::Int(value.clone())),
        | Value::Real(value) => Some(value.clone()),
        | Value::Float(value) => Some(Number::Float(*value)),
        | _ => None,
    }
}

fn concrete_rational(value: Number) -> Option<crate::deduction::Rational> {
    match value {
        | Number::Float(float) => crate::deduction::Rational::from_float(float),
        | value => value.to_rational(),
    }
}

impl OperatorContract {
    /// Check that the contract's slots and formulas are well typed in the
    /// selected overload. This does not establish the formulas.
    #[must_use]
    pub fn validates(
        &self,
        signature: &Signature,
    ) -> bool {
        let mut checker = Schema {
            signature,
            remaining: MAX_NODES,
        };
        self.requires
            .iter()
            .all(|goal| checker.predicate(goal, false, MAX_DEPTH))
            && self.ensures.iter().all(|clause| {
                clause
                    .when
                    .iter()
                    .all(|goal| checker.predicate(goal, false, MAX_DEPTH))
                    && checker.predicate(&clause.then, true, MAX_DEPTH)
            })
    }

    /// Whether this overload has no semantic requirements or guarantees.
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.requires.is_empty() && self.ensures.is_empty()
    }

    /// Return the index of the first concretely refuted precondition.
    #[must_use]
    pub fn first_false_requirement(
        &self,
        args: &[Value],
    ) -> Option<usize> {
        self.requires
            .iter()
            .position(|clause| clause.check_values(args, None) == Some(false))
    }

    /// Return the index of the first refuted postcondition whose antecedent
    /// is established by the actual arguments.
    #[must_use]
    pub fn first_false_guarantee(
        &self,
        args: &[Value],
        result: &Value,
    ) -> Option<usize> {
        self.ensures.iter().position(|clause| {
            clause
                .when
                .iter()
                .all(|premise| premise.check_values(args, None) == Some(true))
                && clause.then.check_values(args, Some(result)) == Some(false)
        })
    }

    /// A subset of the binary64 classes satisfying every precondition.
    /// A class is admitted only if checking the machine representation
    /// establishes the complete formula for all of its values.
    #[must_use]
    pub fn unary_binary64_domain(&self) -> FloatClasses {
        let mut fuel = MAX_NODES;
        self.requires
            .iter()
            .fold(FloatClasses::ANY, |domain, predicate| {
                domain.intersect(machine_classes(
                    predicate,
                    &ContractTerm::Argument(0),
                    true,
                    &mut fuel,
                    MAX_DEPTH,
                ))
            })
    }

    /// Candidate binary64 return classes from unconditional result clauses.
    /// A native backend must independently establish this bound over normal
    /// returns before using it at a call site.
    #[must_use]
    pub fn binary64_return_candidate(&self) -> Option<FloatClasses> {
        let mut fuel = MAX_NODES;
        let classes = self
            .ensures
            .iter()
            .filter(|clause| clause.when.is_empty())
            .map(|clause| {
                machine_classes(
                    &clause.then,
                    &ContractTerm::Result,
                    true,
                    &mut fuel,
                    MAX_DEPTH,
                )
            })
            .filter(|classes| !classes.is_empty())
            .fold(FloatClasses::ANY, FloatClasses::intersect);
        (!classes.is_empty() && classes != FloatClasses::ANY).then_some(classes)
    }
}

fn machine_classes(
    predicate: &ContractPredicate,
    subject: &ContractTerm,
    truth: bool,
    fuel: &mut usize,
    depth: usize,
) -> FloatClasses {
    let (Some(next), Some(depth)) = (fuel.checked_sub(1), depth.checked_sub(1)) else {
        return FloatClasses::NONE;
    };
    *fuel = next;
    match predicate {
        | ContractPredicate::Domain(domain, term) if term == subject => {
            match domain {
                | ScalarDomain::Real => FloatClassTest::Finite.edge(truth),
                | ScalarDomain::NonZero => {
                    let false_classes = FloatClasses::ZEROS.union(FloatClassTest::Nan.edge(true));
                    if truth {
                        false_classes.complement()
                    } else {
                        false_classes
                    }
                },
                | ScalarDomain::Integer if truth => {
                    FloatClasses::ZEROS
                        .union(FloatClasses::literal(-1.0))
                        .union(FloatClasses::literal(1.0))
                },
                | ScalarDomain::Integer => {
                    FloatClasses::OPEN_UNIT_INTERVAL
                        .intersect(FloatClasses::ZEROS.complement())
                        .union(FloatClassTest::Finite.edge(false))
                },
            }
        },
        | ContractPredicate::Compare(left, relation, right) => {
            let (literal, side) = match (left, right) {
                | (term, ContractTerm::Rational(r)) if term == subject => (r, Operand::Right),
                | (ContractTerm::Rational(r), term) if term == subject => (r, Operand::Left),
                | _ => return FloatClasses::NONE,
            };
            // These cuts are exact singleton or zero classes. Other cuts
            // can be added when represented exactly by the machine theory.
            if literal.denom != 1 {
                return FloatClasses::NONE;
            }
            let value = match literal.numer {
                | -1 => -1.0,
                | 0 => 0.0,
                | 1 => 1.0,
                | _ => return FloatClasses::NONE,
            };
            FloatClasses::comparison_edge(*relation, side, value, !truth)
                .complement()
                .intersect(FloatClasses::FINITE)
        },
        | ContractPredicate::Not(part) => machine_classes(part, subject, !truth, fuel, depth),
        | ContractPredicate::All(parts) | ContractPredicate::Any(parts) => {
            let intersection = truth == matches!(predicate, ContractPredicate::All(_));
            let initial = if intersection {
                FloatClasses::ANY
            } else {
                FloatClasses::NONE
            };
            parts.iter().fold(initial, |known, part| {
                let part = machine_classes(part, subject, truth, fuel, depth);
                if intersection {
                    known.intersect(part)
                } else {
                    known.union(part)
                }
            })
        },
        | _ => FloatClasses::NONE,
    }
}

struct Schema<'a> {
    signature: &'a Signature,
    remaining: usize,
}

impl<'a> Schema<'a> {
    fn spend(
        &mut self,
        depth: usize,
    ) -> Option<usize> {
        self.remaining = self.remaining.checked_sub(1)?;
        depth.checked_sub(1)
    }

    fn term(
        &mut self,
        term: &ContractTerm,
        allow_result: bool,
        depth: usize,
    ) -> Option<&'a TypeExpr> {
        let depth = self.spend(depth)?;
        match term {
            | ContractTerm::Argument(index) => self.signature.params.get(usize::from(*index)),
            | ContractTerm::Result => allow_result.then_some(&self.signature.ret),
            | ContractTerm::Rational(rational) => (rational.denom > 0).then_some(&TypeExpr::Real),
            | ContractTerm::Apply { function, arguments } => {
                let TypeExpr::Function(params, result) =
                    self.term(function, allow_result, depth)?
                else {
                    return None;
                };
                if params.len() != arguments.len() {
                    return None;
                }
                for (argument, expected) in arguments.iter().zip(params) {
                    if !compatible(self.term(argument, allow_result, depth)?, expected) {
                        return None;
                    }
                }
                Some(result)
            },
            | ContractTerm::Scalar { left, right, .. } => {
                let a = self.term(left, allow_result, depth)?;
                let b = self.term(right, allow_result, depth)?;
                (scalar(a, false)
                    && scalar(b, false)
                    && !matches!(a, TypeExpr::Dim(..))
                    && !matches!(b, TypeExpr::Dim(..)))
                .then_some(&TypeExpr::Real)
            },
        }
    }

    fn predicate(
        &mut self,
        predicate: &ContractPredicate,
        allow_result: bool,
        depth: usize,
    ) -> bool {
        let Some(depth) = self.spend(depth) else {
            return false;
        };
        match predicate {
            | ContractPredicate::Domain(domain, term) => {
                self.term(term, allow_result, depth)
                    .is_some_and(|ty| scalar(ty, *domain == ScalarDomain::NonZero))
            },
            | ContractPredicate::Compare(left, relation, right) => {
                let complex = matches!(relation, Relation::Eq | Relation::Ne);
                let Some(a) = self.term(left, allow_result, depth) else {
                    return false;
                };
                let Some(b) = self.term(right, allow_result, depth) else {
                    return false;
                };
                scalar(a, complex)
                    && scalar(b, complex)
                    && (zero(left) || zero(right) || compatible_dimensions(a, b))
            },
            | ContractPredicate::Function(_, term) => {
                matches!(
                    self.term(term, allow_result, depth),
                    Some(TypeExpr::Function(_, _))
                )
            },
            | ContractPredicate::All(parts) | ContractPredicate::Any(parts) => {
                parts
                    .iter()
                    .all(|part| self.predicate(part, allow_result, depth))
            },
            | ContractPredicate::Not(part) => self.predicate(part, allow_result, depth),
        }
    }
}

const fn zero(term: &ContractTerm) -> bool {
    matches!(term, ContractTerm::Rational(value) if value.is_zero())
}

fn compatible_dimensions(
    a: &TypeExpr,
    b: &TypeExpr,
) -> bool {
    match (a, b) {
        | (TypeExpr::Dyn(_) | TypeExpr::Var(_), _) | (_, TypeExpr::Dyn(_) | TypeExpr::Var(_)) => {
            true
        },
        | (TypeExpr::Dim(_, a), TypeExpr::Dim(_, b)) => a == b,
        | (TypeExpr::Dim(_, _), _) | (_, TypeExpr::Dim(_, _)) => false,
        | _ => true,
    }
}

fn compatible(
    actual: &TypeExpr,
    expected: &TypeExpr,
) -> bool {
    actual == expected
        || matches!((actual, expected), (TypeExpr::Int, TypeExpr::Real))
        || matches!(expected, TypeExpr::Dyn(_) | TypeExpr::Var(_))
}

fn scalar(
    ty: &TypeExpr,
    complex: bool,
) -> bool {
    match ty {
        | TypeExpr::Dim(inner, _) => scalar(inner, complex),
        | TypeExpr::Int
        | TypeExpr::Float
        | TypeExpr::Real
        | TypeExpr::Symbol
        | TypeExpr::Dyn(_)
        | TypeExpr::Var(_) => true,
        | TypeExpr::Complex => complex,
        | TypeExpr::Opaque(name) => name == "Term",
        | _ => false,
    }
}

#[derive(Clone, Default)]
struct Contracts {
    entries: BTreeMap<[u8; 16], Arc<OperatorContract>>,
    enforced: BTreeSet<[u8; 16]>,
}

impl Installer<'_> {
    /// Attach semantic metadata to an existing overload. The caller must
    /// obtain proof or check concrete values before consuming a statement.
    ///
    /// # Errors
    /// An unknown overload, invalid schema, or duplicate declaration is rejected.
    pub fn operator_contract(
        &mut self,
        op: OpId,
        overload: usize,
        contract: OperatorContract,
    ) -> Result<(), RuleError> {
        self.install_operator_contract(op, overload, contract, false)
    }

    pub(crate) fn install_operator_contract(
        &mut self,
        op: OpId,
        overload: usize,
        contract: OperatorContract,
        enforce: bool,
    ) -> Result<(), RuleError> {
        let graph = self.graph();
        let signatures = graph.ops().try_get(op).map(super::infer::signature_view);
        let invalid = |reason| {
            RuleError::Invalid {
                rule: "operator contract".into(),
                reason,
            }
        };
        let signature = signatures
            .as_ref()
            .and_then(|(overloads, _)| overloads.get(overload))
            .ok_or_else(|| invalid("unknown overload"))?;
        if contract.is_empty() || !contract.validates(signature) {
            return Err(invalid("empty or ill-typed contract"));
        }
        let digest = signature.hash();
        let mut contracts = graph
            .ops()
            .attr::<Contracts>(op)
            .cloned()
            .unwrap_or_default();
        if contracts.entries.contains_key(&digest) {
            return Err(invalid("overload already has a contract"));
        }
        contracts.entries.insert(digest, Arc::new(contract));
        if enforce {
            contracts.enforced.insert(digest);
        }
        graph.ops_mut().set_attr(op, contracts);
        Ok(())
    }
}

impl Graph {
    pub(crate) fn enforced_operator_contract(
        &self,
        op: OpId,
        signature_hash: Option<[u8; 16]>,
        arguments: &[TypeExpr],
    ) -> Result<Option<Arc<OperatorContract>>, OpError> {
        let Some(contracts) = self.ops().attr::<Contracts>(op) else {
            return Ok(None);
        };
        if contracts.enforced.is_empty() {
            return Ok(None);
        }
        let digest = if let Some(digest) = signature_hash {
            digest
        } else {
            use super::overload::Best;
            let descriptor = self.ops().get(op);
            let (signatures, _) = super::infer::signature_view(descriptor);
            match super::overload::best_types(&signatures, arguments) {
                | Best::Unique(index) => {
                    let Some(&digest) = self.ops().signature_hashes(op).get(index) else {
                        return Ok(None);
                    };
                    digest
                },
                | Best::Ambiguous(indices) => {
                    return Err(OpError::Ambiguous {
                        name: descriptor.name.to_string(),
                        count: indices.len(),
                    });
                },
                | Best::None => return Ok(None),
            }
        };
        Ok(contracts
            .enforced
            .contains(&digest)
            .then(|| contracts.entries.get(&digest).cloned())
            .flatten())
    }

    /// Find a contract by its complete ABI overload identity.
    #[must_use]
    pub fn operator_contract(
        &self,
        key: &OpKey,
    ) -> Option<&OperatorContract> {
        self.ops().lookup_all(&key.name).iter().find_map(|&op| {
            let descriptor = self.ops().get(op);
            if descriptor.rule_set.as_ref() != key.rule_set.as_str()
                || descriptor.name.as_ref() != key.name.as_str()
            {
                return None;
            }
            self.ops()
                .attr::<Contracts>(op)?
                .entries
                .get(&key.signature_hash)
                .map(Arc::as_ref)
        })
    }

    /// The semantic contract catalog of the registered ABI overloads.
    #[must_use]
    pub fn operator_contracts(&self) -> ContractCatalog {
        let mut entries = Vec::new();
        for (op, descriptor) in self.ops().iter() {
            if let Some(contracts) = self.ops().attr::<Contracts>(op) {
                entries.extend(contracts.entries.iter().map(|(hash, contract)| {
                    (
                        OpKey {
                            rule_set: descriptor.rule_set.to_string(),
                            name: descriptor.name.to_string(),
                            signature_hash: *hash,
                        },
                        contract.as_ref().clone(),
                    )
                }));
            }
        }
        entries.sort_by(|(left, _), (right, _)| left.cmp(right));
        ContractCatalog {
            version: CONTRACT_VERSION,
            entries,
        }
    }
}
