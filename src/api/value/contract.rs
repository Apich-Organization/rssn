//! Instantiate ABI contract slots in the exact model of a Session.

use crate::api::Session;
use crate::deduction::Comparison;
use crate::deduction::Context;
use crate::deduction::Predicate;
use crate::deduction::Rational;
use crate::deduction::RealForm;
use crate::deduction::Relation;
use crate::deduction::ScalarDomain;
use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::kernel::OpError;
use crate::kernel::Value;
use crate::kernel::contract::ContractPredicate;
use crate::kernel::contract::ContractTerm;
use crate::kernel::contract::OperatorContract;
use crate::kernel::value::SessionId;

pub(super) fn require(
    session: &Session,
    contract: Option<&OperatorContract>,
    name: &str,
    args: &[Value],
    context: Option<&Context>,
) -> Result<(), OpError> {
    let Some(contract) = contract else {
        return Ok(());
    };
    if let Some(index) = contract
        .requires
        .iter()
        .position(|clause| decide(session, clause, args, None, context) == Some(false))
    {
        return Err(failed(name, "precondition", index));
    }
    Ok(())
}

pub(super) fn guarantee(
    session: &Session,
    contract: Option<&OperatorContract>,
    name: &str,
    args: &[Value],
    value: Value,
    context: Option<&Context>,
) -> Result<Value, OpError> {
    let Some(contract) = contract else {
        return Ok(value);
    };
    if let Some(index) = contract.ensures.iter().position(|clause| {
        clause
            .when
            .iter()
            .all(|premise| decide(session, premise, args, None, context) == Some(true))
            && decide(session, &clause.then, args, Some(&value), context) == Some(false)
    }) {
        return Err(failed(name, "postcondition", index));
    }
    Ok(value)
}

fn failed(
    name: &str,
    phase: &str,
    index: usize,
) -> OpError {
    OpError::Domain(format!(
        "{name}: {phase} {} is false",
        index.saturating_add(1)
    ))
}

fn decide(
    session: &Session,
    clause: &ContractPredicate,
    args: &[Value],
    result: Option<&Value>,
    context: Option<&Context>,
) -> Option<bool> {
    let Some(context) = context else {
        return clause.check_values(args, result);
    };
    let inner = session.inner.borrow();
    let values = Slots {
        graph: &inner.graph,
        session: session.id,
        args,
        result,
    };
    clause.check_in(args, result, context, |atom| values.lower(atom, context))
}

struct Slots<'a> {
    graph: &'a Graph,
    session: SessionId,
    args: &'a [Value],
    result: Option<&'a Value>,
}

impl Slots<'_> {
    fn value(
        &self,
        term: &ContractTerm,
    ) -> Option<&Value> {
        match term {
            | ContractTerm::Argument(index) => self.args.get(usize::from(*index)),
            | ContractTerm::Result => self.result,
            | _ => None,
        }
    }

    fn node(
        &self,
        value: &Value,
    ) -> Option<NodeId> {
        let Value::Term(handle) = value else {
            return None;
        };
        let node = NodeId::from_raw(handle.node);
        (handle.session == self.session && !node.is_none() && self.graph.contains(node))
            .then_some(node)
    }

    fn symbol<'a>(
        &'a self,
        value: &'a Value,
    ) -> Option<&'a str> {
        match value {
            | Value::Symbol(name) => Some(name),
            | _ => {
                let symbol = self.graph.as_symbol(self.node(value)?)?;
                Some(self.graph.interner().symbol_name(symbol))
            },
        }
    }

    fn form(
        &self,
        term: &ContractTerm,
        context: &Context,
    ) -> Option<RealForm> {
        if let ContractTerm::Scalar { op, left, right } = term {
            return op.form(self.form(left, context)?, self.form(right, context)?);
        }
        if let ContractTerm::Rational(value) = term {
            return (value.denom > 0).then(|| {
                RealForm::constant(Rational::new(value.numer.into(), value.denom.into()))
            });
        }
        let value = self.value(term)?;
        let constant = match value {
            | Value::Int(integer) => Rational::from_integer(integer.clone()),
            | Value::Float(float) | Value::Real(Number::Float(float)) => {
                Rational::from_float(*float)?
            },
            | Value::Real(number) => number.to_rational()?,
            | Value::Symbol(name) => {
                return context
                    .declares_real(name)
                    .then(|| RealForm::symbol(name.as_str()));
            },
            | Value::Term(_) => {
                return self
                    .graph
                    .exact_real_form(self.node(value)?, |name| context.declares_real(name));
            },
            | _ => return None,
        };
        Some(RealForm::constant(constant))
    }

    fn lower(
        &self,
        atom: &ContractPredicate,
        context: &Context,
    ) -> Option<Predicate> {
        match atom {
            | ContractPredicate::Compare(left, rel, right) => {
                Some(
                    Comparison::new(self.form(left, context)?, *rel, &self.form(right, context)?)
                        .into(),
                )
            },
            | ContractPredicate::Domain(domain, term) => {
                if let Some(name) = self.value(term).and_then(|value| self.symbol(value)) {
                    return Some(Predicate::Domain(domain.claim(name)));
                }
                let form = self.form(term, context)?;
                if let Some(number) = form.constant_value() {
                    return Some(Predicate::Truth(domain.contains_rational(number)));
                }
                match domain {
                    | ScalarDomain::Real => Some(Predicate::Truth(true)),
                    | ScalarDomain::NonZero => {
                        Some(Comparison::new(form, Relation::Ne, &RealForm::default()).into())
                    },
                    | ScalarDomain::Integer => None,
                }
            },
            | _ => None,
        }
    }
}
