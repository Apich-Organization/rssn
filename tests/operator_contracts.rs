use rssn::api::Session;
use rssn::deduction::Comparison;
use rssn::deduction::Context;
use rssn::deduction::FloatClasses;
use rssn::deduction::RealForm;
use rssn::deduction::Relation;
use rssn::deduction::ScalarDomain;
use rssn::graph::Arity;
use rssn::graph::OpDescriptor;
use rssn::graph::Tier;
use rssn::kernel::Rational;
use rssn::kernel::Signature;
use rssn::kernel::TypeExpr;
use rssn::kernel::Value;
use rssn::kernel::call::CallCtx;
use rssn::kernel::call::OpError;
use rssn::kernel::contract::ContractGuarantee;
use rssn::kernel::contract::ContractPredicate as P;
use rssn::kernel::contract::ContractScalar;
use rssn::kernel::contract::ContractTerm as T;
use rssn::kernel::contract::OperatorContract;
use rssn::kernel::plugin::SimplePlugin;

#[test]
fn selected_overload_has_an_independently_versioned_domain() {
    let session = Session::new();
    let manifest = session.manifest();
    let entry = manifest.op("atanh").expect("ordinary operator");
    let (key, contract) = entry
        .keys
        .iter()
        .find_map(|key| {
            session
                .operator_contract(key)
                .map(|contract| (key, contract))
        })
        .expect("numeric overload with a contract");
    let catalog = session.operator_contracts();
    assert!(catalog.entries.contains(&(key.clone(), contract.clone())));
    assert_eq!(
        contract.unary_binary64_domain(),
        FloatClasses::OPEN_UNIT_INTERVAL
    );
    let check =
        |value| P::All(contract.requires.clone()).check_values(&[Value::Float(value)], None);
    assert_eq!(check(-0.0), Some(true));
    assert_eq!(check(1.0), Some(false));
    assert_eq!(check(f64::NAN), Some(false));
    assert_eq!(check(f64::INFINITY), Some(false));
    assert_eq!(
        P::All(contract.requires).check_values(&[Value::Symbol("x".into())], None),
        None
    );
}

#[test]
fn higher_order_contracts_type_check_application_and_result_scope() {
    let function = TypeExpr::Function(vec![TypeExpr::Real], Box::new(TypeExpr::Real));
    let signature = Signature::new(vec![function, TypeExpr::Real], TypeExpr::Real);
    let call = T::Apply {
        function: Box::new(T::Argument(0)),
        arguments: vec![T::Argument(1)],
    };
    let guarantee = ContractGuarantee {
        when: vec![P::Domain(ScalarDomain::Real, T::Argument(1))],
        then: P::Compare(call, Relation::Eq, T::Result),
    };
    let mut contract = OperatorContract {
        requires: Vec::new(),
        ensures: vec![guarantee],
    };
    assert!(contract.validates(&signature));
    contract.requires.push(P::Compare(
        T::Result,
        Relation::Ge,
        T::Rational(Rational::int(0)),
    ));
    assert!(!contract.validates(&signature));
    contract.requires = vec![P::Domain(ScalarDomain::Integer, T::Argument(0))];
    assert!(!contract.validates(&signature));
}

#[test]
fn arithmetic_slots_decide_exact_binary64_values_without_reusing_rounded_operations() {
    let zero = T::Rational(Rational::int(0));
    let one = T::Rational(Rational::int(1));
    let argument = T::Argument(0);
    let uplift = T::Scalar {
        op: ContractScalar::Add,
        left: Box::new(argument.clone()),
        right: Box::new(one),
    };
    let relation = P::Compare(uplift, Relation::Gt, argument.clone());
    let contract = OperatorContract {
        requires: vec![relation.clone()],
        ensures: Vec::new(),
    };
    assert!(contract.validates(&Signature::scalars(1, TypeExpr::Float)));
    assert_eq!(
        relation.check_values(&[Value::Float(9_007_199_254_740_992.0)], None),
        Some(true)
    );
    assert_eq!(
        relation.check_values(&[Value::Float(f64::INFINITY)], None),
        None
    );
    let reciprocal = T::Scalar {
        op: ContractScalar::Divide,
        left: Box::new(T::Rational(Rational::int(1))),
        right: Box::new(argument),
    };
    let positive = P::Compare(reciprocal, Relation::Gt, zero);
    assert_eq!(positive.check_values(&[Value::Float(-0.0)], None), None);
    assert_eq!(
        positive.check_values(&[Value::Float(-2.0)], None),
        Some(false)
    );
}

#[test]
fn session_contracts_use_replayed_scope_for_dynamic_and_keyed_calls() {
    let mut session = Session::new();
    session
        .register(Box::new(SimplePlugin::new(
            "scope_contract_test",
            "1",
            |reg| {
                let signature = Signature::new(vec![TypeExpr::Symbol], TypeExpr::Real);
                let positive =
                    P::Compare(T::Argument(0), Relation::Gt, T::Rational(Rational::int(0)));
                let guarded = reg.register_op(
                    OpDescriptor::new("scoped_guarded", Arity::Fixed(1))
                        .signature(signature.clone()),
                )?;
                reg.register_operator_contract(
                    guarded,
                    0,
                    OperatorContract {
                        requires: vec![positive.clone()],
                        ensures: Vec::new(),
                    },
                )?;
                let result = reg.register_op(
                    OpDescriptor::new("scoped_result", Arity::Fixed(1)).signature(signature),
                )?;
                reg.register_operator_contract(
                    result,
                    0,
                    OperatorContract {
                        requires: Vec::new(),
                        ensures: vec![ContractGuarantee {
                            when: vec![positive],
                            then: P::Compare(
                                T::Result,
                                Relation::Gt,
                                T::Rational(Rational::int(0)),
                            ),
                        }],
                    },
                )?;
                reg.register_rewrites(
                    Tier::Normalize,
                    &["scoped-result-value: scoped_result(?t) => -1"],
                )?;
                Ok(())
            },
        )))
        .unwrap();
    let manifest = session.manifest();
    let guarded_key = &manifest.op("scoped_guarded").unwrap().keys[0];
    let post_key = &manifest.op("scoped_result").unwrap().keys[0];
    let x = Value::Symbol("x".into());
    let y = Value::Symbol("y".into());
    let value = RealForm::symbol("x");
    let zero = RealForm::default();
    let less = Context::default().assuming(Comparison::new(value.clone(), Relation::Lt, &zero));
    let greater = Context::default().assuming(Comparison::new(value, Relation::Gt, &zero));
    let refuted = CallCtx::new().with_deduction(&less);
    let proven = CallCtx::new().with_deduction(&greater);
    for rejected in [
        session.call_value("scoped_guarded", std::slice::from_ref(&x), &refuted),
        session.call_key(guarded_key, std::slice::from_ref(&x), &refuted),
        session.call_value("scoped_result", std::slice::from_ref(&x), &proven),
        session.call_key(post_key, std::slice::from_ref(&x), &proven),
    ] {
        assert!(
            matches!(&rejected, Err(OpError::Domain(reason)) if reason.contains("condition 1 is false")),
            "{rejected:?}"
        );
    }
    let arguments = [y];
    assert!(session.call_key(guarded_key, &arguments, &refuted).is_ok());
    assert!(session.call_key(post_key, &arguments, &proven).is_ok());
    let replacement = refuted.substitute("y", x);
    let rejected = session.call_key(guarded_key, &arguments, &replacement);
    assert!(matches!(rejected, Err(OpError::Domain(reason)) if reason.contains("precondition")));
}
