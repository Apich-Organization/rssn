//! End-to-end replay of machine-domain claims over emitted LIR.

use rssn::backend::Intrinsic;
use rssn::backend::lir::FloatRequirement;
use rssn::backend::lir::FloatReturn;
use rssn::backend::lir::FuncId;
use rssn::backend::lir::FunctionBuilder;
use rssn::backend::lir::Inst;
use rssn::backend::lir::Module;
use rssn::backend::lir::Ty;
use rssn::backend::tape::Cmp;
use rssn::deduction::FloatClasses;

#[test]
fn return_summaries_only_authorize_specialization_after_replaying_the_callee() {
    let make = |base| {
        let mut caller = FunctionBuilder::new("log_of_call", &[Ty::I64], &[Ty::F64]);
        let result = caller.ins_typed(Inst::Call(FuncId(1), vec![caller.param(0)]), Ty::F64);
        let logarithm = caller.ins(Inst::FUnary(Intrinsic::Ln, result));
        caller.ret(&[logarithm]);
        let mut callee = FunctionBuilder::new("positive_recursive", &[Ty::I64], &[Ty::F64]);
        let n = callee.param(0);
        let stop = callee.new_block();
        let again = callee.new_block();
        let zero = callee.ins(Inst::I(0));
        let finished = callee.ins(Inst::ICmp(Cmp::Le, n, zero));
        callee.branch(finished, stop, &[], again, &[]);
        callee.switch_to(stop);
        let base = callee.ins(Inst::F(base));
        callee.ret(&[base]);
        callee.switch_to(again);
        let one = callee.ins(Inst::I(1));
        let next = callee.ins(Inst::ISub(n, one));
        let recursive = callee.ins_typed(Inst::Call(FuncId(1), vec![next]), Ty::F64);
        callee.ret(&[recursive]);
        (
            Module {
                functions: vec![caller.finish().unwrap(), callee.finish().unwrap()],
            },
            FloatRequirement {
                result: logarithm,
                argument: result,
                allowed: FloatClasses::POSITIVE_FINITE,
            },
        )
    };
    let summary = FloatReturn {
        function: FuncId(1),
        allowed: FloatClasses::POSITIVE_FINITE,
    };
    let (module, demand) = make(1.0);
    assert!(!module.check_float_requirements(FuncId(0), &[demand]));
    assert!(module.check_float_contracts(&[(FuncId(0), &[demand])], &[summary]));
    for bad_base in [-1.0, f64::INFINITY, f64::NAN] {
        let (module, demand) = make(bad_base);
        assert!(!module.check_float_contracts(&[(FuncId(0), &[demand])], &[summary]));
    }
}

#[test]
fn domain_certificate_checks_machine_comparisons_and_parallel_jump_arguments() {
    let mut f = FunctionBuilder::new("log_if_finite_positive", &[Ty::F64], &[Ty::F64]);
    let x = f.param(0);
    let guard = f.new_block();
    let ready = f.new_block();
    let otherwise = f.new_block();
    let proved = f.block_param(ready, Ty::F64);
    let infinity = f.ins(Inst::F(f64::INFINITY));
    let abs = f.ins(Inst::FUnary(Intrinsic::Abs, x));
    let finite = f.ins(Inst::FCmp(Cmp::Lt, abs, infinity));
    f.branch(finite, guard, &[], otherwise, &[]);
    f.switch_to(guard);
    let zero = f.ins(Inst::F(0.0));
    let positive = f.ins(Inst::FCmp(Cmp::Gt, x, zero));
    f.branch(positive, ready, &[x], otherwise, &[]);
    f.switch_to(ready);
    let logarithm = f.ins(Inst::FUnary(Intrinsic::Ln, proved));
    f.ret(&[logarithm]);
    f.switch_to(otherwise);
    f.bail(1);
    let module = Module {
        functions: vec![f.finish().unwrap()],
    };
    let requirement = FloatRequirement {
        result: logarithm,
        argument: proved,
        allowed: FloatClasses::POSITIVE_FINITE,
    };
    assert!(module.check_float_requirements(FuncId(0), &[requirement]));
    assert!(!module.check_float_requirements(
        FuncId(0),
        &[FloatRequirement {
            allowed: FloatClasses::ZEROS,
            ..requirement
        }]
    ));
}

#[test]
fn interval_proof_distinguishes_open_and_closed_intrinsic_domains() {
    let mut f = FunctionBuilder::new("asin_in_unit_interval", &[Ty::F64], &[Ty::F64]);
    let x = f.param(0);
    let inside = f.new_block();
    let outside = f.new_block();
    let one = f.ins(Inst::F(1.0));
    let minus_one = f.ins(Inst::FNeg(one));
    let above = f.ins(Inst::FCmp(Cmp::Le, minus_one, x));
    let below = f.ins(Inst::FCmp(Cmp::Le, x, one));
    let within = f.ins(Inst::And(above, below));
    f.branch(within, inside, &[], outside, &[]);
    f.switch_to(inside);
    let result = f.ins(Inst::FUnary(Intrinsic::Asin, x));
    f.ret(&[result]);
    f.switch_to(outside);
    f.bail(1);
    let module = Module {
        functions: vec![f.finish().unwrap()],
    };
    let requirement = FloatRequirement {
        result,
        argument: x,
        allowed: FloatClasses::UNIT_INTERVAL,
    };
    assert!(module.check_float_requirements(FuncId(0), &[requirement]));
    assert!(!module.check_float_requirements(
        FuncId(0),
        &[FloatRequirement {
            allowed: FloatClasses::OPEN_UNIT_INTERVAL,
            ..requirement
        }]
    ));
}

#[test]
fn stale_boolean_evidence_cannot_authorize_a_reassigned_input() {
    let mut f = FunctionBuilder::new("stale", &[Ty::F64], &[Ty::F64]);
    let x = f.param(0);
    let call = f.new_block();
    let otherwise = f.new_block();
    let zero = f.ins(Inst::F(0.0));
    let positive = f.ins(Inst::FCmp(Cmp::Ge, x, zero));
    f.assign(x, Inst::F(-1.0));
    f.branch(positive, call, &[], otherwise, &[]);
    f.switch_to(call);
    let root = f.ins(Inst::FUnary(Intrinsic::Sqrt, x));
    f.ret(&[root]);
    f.switch_to(otherwise);
    f.bail(1);
    let module = Module {
        functions: vec![f.finish().unwrap()],
    };
    assert!(!module.check_float_requirements(
        FuncId(0),
        &[FloatRequirement {
            result: root,
            argument: x,
            allowed: FloatClasses::NEGATIVE.complement(),
        }]
    ));
}

#[test]
fn a_loop_checks_the_current_iteration_independently_of_entry() {
    let build = |guard_each_iteration| {
        let mut f = FunctionBuilder::new("loop", &[], &[Ty::F64]);
        let head = f.new_block();
        let body = f.new_block();
        let exit = f.new_block();
        let x = f.block_param(head, Ty::F64);
        let one = f.ins(Inst::F(1.0));
        f.jump(head, &[one]);
        f.switch_to(head);
        if guard_each_iteration {
            let zero = f.ins(Inst::F(0.0));
            let nonnegative = f.ins(Inst::FCmp(Cmp::Ge, x, zero));
            f.branch(nonnegative, body, &[], exit, &[]);
        } else {
            f.jump(body, &[]);
        }
        f.switch_to(body);
        let root = f.ins(Inst::FUnary(Intrinsic::Sqrt, x));
        let negative = f.ins(Inst::F(-2.0));
        f.jump(head, &[negative]);
        f.switch_to(exit);
        f.bail(1);
        let module = Module {
            functions: vec![f.finish().unwrap()],
        };
        let requirement = FloatRequirement {
            result: root,
            argument: x,
            allowed: FloatClasses::NEGATIVE.complement(),
        };
        module.check_float_requirements(FuncId(0), &[requirement])
    };
    assert!(build(true));
    assert!(!build(false));
}
