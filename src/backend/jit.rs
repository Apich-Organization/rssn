//! # Cranelift JIT backend
//!
//! Compiles the [Tape IR](super::tape) to machine code with Cranelift
//! (feature `jit`). Every program becomes one function
//! `fn(inputs: *const f64, params: *const f64, out: *mut f64)`; all of its
//! outputs share their common subexpressions.
//!
//! * Arithmetic, `sqrt`, `abs`, `floor`, `ceil`, comparisons and selects
//!   are native instructions; integer powers are square-and-multiply
//!   chains (the same sequence as the tape interpreter, so results agree
//!   bit for bit); other elementary functions call the platform's math
//!   library through `extern "C"` shims; operators known only by their
//!   [`EvalFn`](crate::graph::op::EvalFn) are called through a shim with
//!   their arguments in a stack slot.
//! * A compiled function owns its code through an [`Arc`]: the machine
//!   code is freed when the last handle is dropped.
//!   [`CraneliftBackend`] keeps a cache keyed by the structural
//!   full identity of the optimised tape, with bitwise constants and ordered
//!   operands. Hash collisions cannot alias programs; concurrent requests
//!   for one program share a single compilation, even across graphs.
//! * [`TieredBackend`] starts with the tape interpreter (no compile
//!   latency) and switches to JIT code once a shared background worker
//!   compiles a function that has been called often enough.
//!
//! All `unsafe` code lives in the private `abi` module: the calling
//! convention of the generated code and the shims it calls.

use std::collections::HashMap;
use std::collections::VecDeque;
use std::sync::Arc;
use std::sync::OnceLock;
use std::sync::RwLock;
use std::sync::atomic::AtomicBool;
use std::sync::atomic::AtomicUsize;
use std::sync::atomic::Ordering;

use cranelift_codegen::ir::AbiParam;
use cranelift_codegen::ir::InstBuilder;
use cranelift_codegen::ir::MemFlagsData;
use cranelift_codegen::ir::StackSlotData;
use cranelift_codegen::ir::StackSlotKind;
use cranelift_codegen::ir::Value;
use cranelift_codegen::ir::condcodes::FloatCC;
use cranelift_codegen::ir::condcodes::IntCC;
use cranelift_codegen::ir::types;
use cranelift_codegen::settings;
use cranelift_codegen::settings::Configurable;
use cranelift_frontend::FunctionBuilder;
use cranelift_frontend::FunctionBuilderContext;
use cranelift_jit::JITBuilder;
use cranelift_jit::JITModule;
use cranelift_module::FuncId;
use cranelift_module::Linkage;
use cranelift_module::Module;

use super::Backend;
use super::BackendError;
use super::Compiled;
use super::CompiledMulti;
use super::Intrinsic;
use super::tape::Cmp;
use super::tape::Inst;
use super::tape::ProgramKey;
use super::tape::Tape;
use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::SymbolId;

#[allow(unsafe_code, reason = "FFI/JIT/SIMD boundary requires unsafe")]
pub(super) mod abi {
    //! The calling convention of generated code and the shims it calls.

    use crate::graph::op::EvalFn;

    /// Signature of every generated function.
    pub type Entry = unsafe extern "C" fn(*const f64, *const f64, *mut f64);

    /// Calls an operator's scalar semantics from generated code.
    ///
    /// # Safety
    /// `f` must be the address of an [`EvalFn`] and `args` must point to
    /// `len` readable `f64`s; generated code guarantees both.
    pub unsafe extern "C" fn eval_shim(
        f: usize,
        args: *const f64,
        len: usize,
    ) -> f64 {
        // SAFETY: `f` was produced from an `EvalFn` by the code generator.
        let function: EvalFn = unsafe { std::mem::transmute::<usize, EvalFn>(f) };
        // SAFETY: the caller passes a stack slot holding `len` values.
        let slice = unsafe { std::slice::from_raw_parts(args, len) };
        function(slice)
    }

    /// Calls a one-argument C function given by address.
    ///
    /// # Safety
    /// `f` must be the address of an `extern "C" fn(f64) -> f64`.
    pub unsafe extern "C" fn extern1_shim(
        f: usize,
        x: f64,
    ) -> f64 {
        // SAFETY: the address comes from a `Lowering::Extern1`.
        let function: extern "C" fn(f64) -> f64 =
            unsafe { std::mem::transmute::<usize, extern "C" fn(f64) -> f64>(f) };
        function(x)
    }

    /// Calls a two-argument C function given by address.
    ///
    /// # Safety
    /// `f` must be the address of an `extern "C" fn(f64, f64) -> f64`.
    pub unsafe extern "C" fn extern2_shim(
        f: usize,
        x: f64,
        y: f64,
    ) -> f64 {
        // SAFETY: the address comes from a `Lowering::Extern2`.
        let function: extern "C" fn(f64, f64) -> f64 =
            unsafe { std::mem::transmute::<usize, extern "C" fn(f64, f64) -> f64>(f) };
        function(x, y)
    }

    /// Runs generated code.
    ///
    /// # Safety
    /// `entry` must be a finalized function of the live module that
    /// produced it; `inputs`/`params` must hold at least as many values as
    /// the program reads and `out` room for every output.
    pub unsafe fn call(
        entry: Entry,
        inputs: &[f64],
        params: &[f64],
        out: &mut [f64],
    ) {
        // SAFETY: guaranteed by the caller (lengths are checked there).
        unsafe { entry(inputs.as_ptr(), params.as_ptr(), out.as_mut_ptr()) }
    }

    /// Reinterprets a finalized code pointer as an [`Entry`].
    ///
    /// # Safety
    /// `ptr` must point to a function with the [`Entry`] signature.
    pub unsafe fn entry(ptr: *const u8) -> Entry {
        // SAFETY: guaranteed by the caller.
        unsafe { std::mem::transmute::<*const u8, Entry>(ptr) }
    }

    /// Frees the code of a module.
    ///
    /// # Safety
    /// No function of the module may be called afterwards.
    pub unsafe fn free(module: cranelift_jit::JITModule) {
        // SAFETY: guaranteed by the caller (the last owner drops it).
        unsafe { module.free_memory() }
    }

    /// Entry of a LIR host trampoline (`super::super::lir_jit`): argument
    /// slots, result slots; returns the bail status (`0` = returned).
    pub type LirEntry = unsafe extern "C" fn(*const u64, *mut u64) -> u32;

    /// Reinterprets a finalized trampoline pointer as a [`LirEntry`].
    ///
    /// The pointer must come from `get_finalized_function` of a trampoline
    /// that `lir_jit` defined with the `LirEntry` signature; it is only
    /// called through [`lir_call`].
    pub fn lir_entry(ptr: *const u8) -> LirEntry {
        // SAFETY: `lir_jit` passes only trampolines it compiled with exactly
        // this signature (two pointers in, one `i32` out).
        unsafe { std::mem::transmute::<*const u8, LirEntry>(ptr) }
    }

    /// Calls a LIR trampoline.
    ///
    /// The slot layout was produced by `LirModule::call` from arguments
    /// that `Module::check_args` accepted: one slot per scalar, two
    /// (address, length) per slice, every slice borrowed for the duration of
    /// the call and writable whenever the function writes. Generated code
    /// bounds-checks every access against the passed length.
    pub fn lir_call(
        entry: LirEntry,
        args: &[u64],
        out: &mut [u64],
    ) -> u32 {
        // SAFETY: see above; `out` has a slot per result (at least one).
        unsafe { entry(args.as_ptr(), out.as_mut_ptr()) }
    }

    /// Owner of a module's code; frees it when dropped.
    pub struct Owner(pub Option<cranelift_jit::JITModule>);

    // SAFETY: after finalisation the module is never mutated; its code is
    // read-only and may be executed from any thread. The owner only frees
    // it on drop, when no other handle exists.
    unsafe impl Send for Owner {}
    // SAFETY: see above; shared references never touch the module.
    unsafe impl Sync for Owner {}

    impl Drop for Owner {
        fn drop(&mut self) {
            if let Some(module) = self.0.take() {
                // SAFETY: this is the last owner; no entry point survives it.
                unsafe { free(module) };
            }
        }
    }
}

macro_rules! math_shims {
    ($($name:ident => $f:expr),* $(,)?) => {
        $(
            extern "C" fn $name(x: f64) -> f64 {
                let f: fn(f64) -> f64 = $f;
                f(x)
            }
        )*
    };
}

math_shims! {
    shim_exp => f64::exp,
    shim_ln => f64::ln,
    shim_sin => f64::sin,
    shim_cos => f64::cos,
    shim_tan => f64::tan,
    shim_asin => f64::asin,
    shim_acos => f64::acos,
    shim_atan => f64::atan,
    shim_sinh => f64::sinh,
    shim_cosh => f64::cosh,
    shim_tanh => f64::tanh,
    shim_asinh => f64::asinh,
    shim_acosh => f64::acosh,
    shim_atanh => f64::atanh,
    shim_cbrt => f64::cbrt,
}

extern "C" fn shim_pow(
    x: f64,
    y: f64,
) -> f64 {
    x.powf(y)
}

extern "C" fn shim_atan2(
    y: f64,
    x: f64,
) -> f64 {
    y.atan2(x)
}

pub(super) fn library(f: Intrinsic) -> Option<(&'static str, extern "C" fn(f64) -> f64)> {
    Some(match f {
        | Intrinsic::Exp => ("rssn_exp", shim_exp),
        | Intrinsic::Ln => ("rssn_ln", shim_ln),
        | Intrinsic::Sin => ("rssn_sin", shim_sin),
        | Intrinsic::Cos => ("rssn_cos", shim_cos),
        | Intrinsic::Tan => ("rssn_tan", shim_tan),
        | Intrinsic::Asin => ("rssn_asin", shim_asin),
        | Intrinsic::Acos => ("rssn_acos", shim_acos),
        | Intrinsic::Atan => ("rssn_atan", shim_atan),
        | Intrinsic::Sinh => ("rssn_sinh", shim_sinh),
        | Intrinsic::Cosh => ("rssn_cosh", shim_cosh),
        | Intrinsic::Tanh => ("rssn_tanh", shim_tanh),
        | Intrinsic::Asinh => ("rssn_asinh", shim_asinh),
        | Intrinsic::Acosh => ("rssn_acosh", shim_acosh),
        | Intrinsic::Atanh => ("rssn_atanh", shim_atanh),
        | Intrinsic::Cbrt => ("rssn_cbrt", shim_cbrt),
        | Intrinsic::Sqrt | Intrinsic::Abs | Intrinsic::Floor | Intrinsic::Ceil => return None,
    })
}

const UNARY_SHIMS: [Intrinsic; 15] = [
    Intrinsic::Exp,
    Intrinsic::Ln,
    Intrinsic::Sin,
    Intrinsic::Cos,
    Intrinsic::Tan,
    Intrinsic::Asin,
    Intrinsic::Acos,
    Intrinsic::Atan,
    Intrinsic::Sinh,
    Intrinsic::Cosh,
    Intrinsic::Tanh,
    Intrinsic::Asinh,
    Intrinsic::Acosh,
    Intrinsic::Atanh,
    Intrinsic::Cbrt,
];

/// Makes the math and host shims callable from generated code.
pub(super) fn register_shims(builder: &mut JITBuilder) {
    for f in UNARY_SHIMS {
        if let Some((name, shim)) = library(f) {
            builder.symbol(name, shim as *const u8);
        }
    }
    builder.symbol("rssn_pow", shim_pow as *const u8);
    builder.symbol("rssn_atan2", shim_atan2 as *const u8);
    builder.symbol("rssn_eval", abi::eval_shim as *const u8);
    builder.symbol("rssn_extern1", abi::extern1_shim as *const u8);
    builder.symbol("rssn_extern2", abi::extern2_shim as *const u8);
}

/// Declares the shims of [`register_shims`] in `module`, by name.
pub(super) fn declare_shims(
    module: &mut JITModule
) -> Result<HashMap<&'static str, FuncId>, BackendError> {
    let pointer = module.target_config().pointer_type();
    let mut sig_unary = module.make_signature();
    sig_unary.params.push(AbiParam::new(types::F64));
    sig_unary.returns.push(AbiParam::new(types::F64));
    let mut sig_binary = sig_unary.clone();
    sig_binary.params.push(AbiParam::new(types::F64));
    let mut sig_eval = module.make_signature();
    sig_eval.params.extend([
        AbiParam::new(pointer),
        AbiParam::new(pointer),
        AbiParam::new(pointer),
    ]);
    sig_eval.returns.push(AbiParam::new(types::F64));
    let mut sig_ext1 = module.make_signature();
    sig_ext1
        .params
        .extend([AbiParam::new(pointer), AbiParam::new(types::F64)]);
    sig_ext1.returns.push(AbiParam::new(types::F64));
    let mut sig_ext2 = sig_ext1.clone();
    sig_ext2.params.push(AbiParam::new(types::F64));
    let mut imports: HashMap<&'static str, FuncId> = HashMap::new();
    for f in UNARY_SHIMS {
        if let Some((name, _)) = library(f) {
            imports.insert(
                name,
                module
                    .declare_function(name, Linkage::Import, &sig_unary)
                    .map_err(error)?,
            );
        }
    }
    imports.insert(
        "rssn_pow",
        module
            .declare_function("rssn_pow", Linkage::Import, &sig_binary)
            .map_err(error)?,
    );
    imports.insert(
        "rssn_atan2",
        module
            .declare_function("rssn_atan2", Linkage::Import, &sig_binary)
            .map_err(error)?,
    );
    imports.insert(
        "rssn_eval",
        module
            .declare_function("rssn_eval", Linkage::Import, &sig_eval)
            .map_err(error)?,
    );
    imports.insert(
        "rssn_extern1",
        module
            .declare_function("rssn_extern1", Linkage::Import, &sig_ext1)
            .map_err(error)?,
    );
    imports.insert(
        "rssn_extern2",
        module
            .declare_function("rssn_extern2", Linkage::Import, &sig_ext2)
            .map_err(error)?,
    );

    Ok(imports)
}

fn error(e: impl std::fmt::Display) -> BackendError {
    BackendError::Codegen(e.to_string())
}

// Cranelift memory offsets are signed 32-bit bytes, not element indices.
// Saturating here silently loads the wrong element for large valid tapes.
fn f64_byte_offset(index: u32) -> Result<i32, BackendError> {
    i32::try_from(index)
        .ok()
        .and_then(|value| value.checked_mul(8))
        .ok_or_else(|| BackendError::Codegen("floating-point load offset exceeds i32".to_owned()))
}

/// A program compiled to machine code.
pub struct JitFunction {
    _owner: Arc<abi::Owner>,
    entry: abi::Entry,
    inputs: usize,
    params: usize,
    outputs: usize,
    /// The program, kept for the batch kernel.
    tape: Option<Arc<Tape>>,
    batch: Arc<NativeBatch>,
    parallel_rows: bool,
}

#[derive(Default)]
struct NativeBatch {
    submitted: AtomicBool,
    result: OnceLock<Option<super::lir_jit::LirModule>>,
}

/// Rows from which a batch call requests a native row loop. Smaller batches
/// use the per-row entry.
pub const NATIVE_BATCH_ROWS: usize = 64;

const MIN_PAR_BATCH_ROWS: usize = 32_768;

impl JitFunction {
    /// Compiles `tape` (which should already be optimised).
    ///
    /// # Errors
    /// [`BackendError::Codegen`] when Cranelift rejects the program or the
    /// host is unsupported, or the tape fails structural/arity validation.
    pub fn compile(tape: &Tape) -> Result<Self, BackendError> {
        Self::compile_impl(tape, false)
    }

    fn compile_impl(
        tape: &Tape,
        tail_loop: bool,
    ) -> Result<Self, BackendError> {
        tape.validate()?;
        let mut flags = settings::builder();
        flags
            .set("use_colocated_libcalls", "false")
            .map_err(error)?;
        flags.set("is_pic", "false").map_err(error)?;
        flags.set("opt_level", "speed").map_err(error)?;
        let isa = cranelift_native::builder()
            .map_err(error)?
            .finish(settings::Flags::new(flags))
            .map_err(error)?;
        // `finalize` needs the target's frontend config, and `isa` is moved
        // into the builder below, so take it first.
        let frontend_config = isa.frontend_config();
        let mut builder = JITBuilder::with_isa(isa, cranelift_module::default_libcall_names());
        register_shims(&mut builder);
        let mut module = JITModule::new(builder);
        let pointer = module.target_config().pointer_type();
        let imports = declare_shims(&mut module)?;

        let mut sig = module.make_signature();
        sig.params.extend([
            AbiParam::new(pointer),
            AbiParam::new(pointer),
            AbiParam::new(pointer),
        ]);
        let id = module
            .declare_function("rssn_program", Linkage::Local, &sig)
            .map_err(error)?;
        let mut ctx = module.make_context();
        ctx.func.signature = sig;
        let mut fctx = FunctionBuilderContext::new();
        {
            let mut b = FunctionBuilder::new(&mut ctx.func, &mut fctx);
            let block = b.create_block();
            b.append_block_params_for_function_params(block);
            b.switch_to_block(block);
            b.seal_block(block);
            let params = b.block_params(block).to_vec();
            let &[in_ptr, par_ptr, out_ptr] = params.as_slice() else {
                return Err(BackendError::Codegen("signature".to_owned()));
            };
            // 0.136 separates the flag *data* (what the builder takes) from
            // the interned `MemFlags` handle the encoder uses.
            let flags = MemFlagsData::trusted();
            let mut refs = HashMap::new();
            for (&name, &fid) in &imports {
                refs.insert(name, module.declare_func_in_func(fid, b.func));
            }
            let call1 = |b: &mut FunctionBuilder<'_>,
                         name: &str,
                         args: &[Value]|
             -> Result<Value, BackendError> {
                let f = *refs
                    .get(name)
                    .ok_or_else(|| BackendError::Codegen(name.to_owned()))?;
                let call = b.ins().call(f, args);
                b.inst_results(call)
                    .first()
                    .copied()
                    .ok_or_else(|| BackendError::Codegen(name.to_owned()))
            };
            // Tail loops use `out[2..]` as a mutable parameter frame. The
            // ordinary Tape lowering below runs unchanged inside this block.
            // The extra final output carries the unconsumed u64 fuel bits.
            let loop_blocks = if tail_loop {
                for i in 0..tape.inputs {
                    let input_offset = f64_byte_offset(u32::try_from(i).map_err(error)?)?;
                    let output_offset = f64_byte_offset(u32::try_from(i + 2).map_err(error)?)?;
                    let value = b.ins().load(types::F64, flags, in_ptr, input_offset);
                    b.ins().store(flags, value, out_ptr, output_offset);
                }
                let initial_fuel = b.ins().load(types::I64, flags, par_ptr, 0);
                let header = b.create_block();
                let more = b.create_block();
                let exit = b.create_block();
                b.append_block_param(header, types::I64);
                b.append_block_param(exit, types::I64);
                b.ins().jump(header, &[initial_fuel.into()]);
                b.switch_to_block(header);
                Some((header, more, exit))
            } else {
                None
            };
            let tape_in_ptr = if tail_loop {
                b.ins().iadd_imm_s(out_ptr, 16)
            } else {
                in_ptr
            };
            let mut values: Vec<Value> = Vec::with_capacity(tape.insts.len());
            let get = |values: &[Value], r: u32| {
                values
                    .get(r as usize)
                    .copied()
                    .ok_or_else(|| BackendError::Codegen("register".to_owned()))
            };
            for inst in &tape.insts {
                let v = match *inst {
                    | Inst::Const(c) => b.ins().f64const(c),
                    | Inst::Input(i) => {
                        b.ins()
                            .load(types::F64, flags, tape_in_ptr, f64_byte_offset(i)?)
                    },
                    | Inst::Param(i) => {
                        b.ins()
                            .load(types::F64, flags, par_ptr, f64_byte_offset(i)?)
                    },
                    | Inst::Add(x, y) => {
                        let (x, y) = (get(&values, x)?, get(&values, y)?);
                        b.ins().fadd(x, y)
                    },
                    | Inst::Sub(x, y) => {
                        let (x, y) = (get(&values, x)?, get(&values, y)?);
                        b.ins().fsub(x, y)
                    },
                    | Inst::Mul(x, y) => {
                        let (x, y) = (get(&values, x)?, get(&values, y)?);
                        b.ins().fmul(x, y)
                    },
                    | Inst::Div(x, y) => {
                        let (x, y) = (get(&values, x)?, get(&values, y)?);
                        b.ins().fdiv(x, y)
                    },
                    | Inst::Neg(x) => {
                        let x = get(&values, x)?;
                        b.ins().fneg(x)
                    },
                    | Inst::PowI(x, n) => {
                        let x = get(&values, x)?;
                        emit_powi(&mut b, x, n)
                    },
                    | Inst::PowF(x, y) => {
                        let (x, y) = (get(&values, x)?, get(&values, y)?);
                        call1(&mut b, "rssn_pow", &[x, y])?
                    },
                    | Inst::Atan2(y, x) => {
                        let (y, x) = (get(&values, y)?, get(&values, x)?);
                        call1(&mut b, "rssn_atan2", &[y, x])?
                    },
                    | Inst::Unary(f, x) => {
                        let x = get(&values, x)?;
                        match f {
                            | Intrinsic::Sqrt => b.ins().sqrt(x),
                            | Intrinsic::Abs => b.ins().fabs(x),
                            | Intrinsic::Floor => b.ins().floor(x),
                            | Intrinsic::Ceil => b.ins().ceil(x),
                            | other => {
                                let (name, _) = library(other)
                                    .ok_or_else(|| BackendError::Codegen("intrinsic".to_owned()))?;
                                call1(&mut b, name, &[x])?
                            },
                        }
                    },
                    | Inst::Cmp(c, x, y) => {
                        let (x, y) = (get(&values, x)?, get(&values, y)?);
                        let cc = match c {
                            | Cmp::Lt => FloatCC::LessThan,
                            | Cmp::Le => FloatCC::LessThanOrEqual,
                            | Cmp::Gt => FloatCC::GreaterThan,
                            | Cmp::Ge => FloatCC::GreaterThanOrEqual,
                            | Cmp::Eq => FloatCC::Equal,
                            | Cmp::Ne => FloatCC::NotEqual,
                        };
                        let flag = b.ins().fcmp(cc, x, y);
                        let (one, zero) = (b.ins().f64const(1.0), b.ins().f64const(0.0));
                        b.ins().select(flag, one, zero)
                    },
                    | Inst::Select(c, x, y) => {
                        let (c, x, y) = (get(&values, c)?, get(&values, x)?, get(&values, y)?);
                        let zero = b.ins().f64const(0.0);
                        let flag = b.ins().fcmp(FloatCC::NotEqual, c, zero);
                        b.ins().select(flag, x, y)
                    },
                    | Inst::Gather(base, index) => {
                        let index = get(&values, index)?;
                        let index = b.ins().trunc(index);
                        let start = usize::try_from(base).unwrap_or(usize::MAX);
                        let span = tape.inputs.saturating_sub(start);
                        let nan = b.ins().f64const(f64::NAN);
                        if span == 0 {
                            // The tensor is not in the input buffer at all;
                            // reading anything would be a wild load.
                            nan
                        } else {
                            let zero = b.ins().f64const(0.0);
                            let span_f = b
                                .ins()
                                .f64const(f64::from(u32::try_from(span).map_err(error)?));
                            let last = b
                                .ins()
                                .f64const(f64::from(u32::try_from(span - 1).map_err(error)?));
                            let in_range = {
                                let lo = b.ins().fcmp(FloatCC::GreaterThanOrEqual, index, zero);
                                let hi = b.ins().fcmp(FloatCC::LessThan, index, span_f);
                                b.ins().band(lo, hi)
                            };
                            // Clamping before the conversion is what makes
                            // the load below provably in bounds; the `select`
                            // then replaces the value the clamp produced when
                            // the original index was out of range.
                            let floor = b.ins().fmin(index, last);
                            let clamped = b.ins().fmax(floor, zero);
                            let offset = b.ins().fcvt_to_uint_sat(types::I64, clamped);
                            let bytes = b.ins().imul_imm_s(offset, 8);
                            let address = b.ins().iadd_imm_s(
                                bytes,
                                i64::try_from(start).map_err(error)?.wrapping_mul(8),
                            );
                            let pointer = b.ins().iadd(in_ptr, address);
                            let loaded = b.ins().load(types::F64, flags, pointer, 0);
                            b.ins().select(in_range, loaded, nan)
                        }
                    },
                    | Inst::Call(f, start, len) => {
                        let range = start as usize..(start as usize).saturating_add(len as usize);
                        let regs = tape
                            .args
                            .get(range)
                            .ok_or_else(|| BackendError::Codegen("arguments".to_owned()))?;
                        let size =
                            u32::try_from(regs.len().saturating_mul(8).max(8)).map_err(error)?;
                        let slot = b.create_sized_stack_slot(StackSlotData::new(
                            StackSlotKind::ExplicitSlot,
                            size,
                            3,
                        ));
                        for (k, &r) in regs.iter().enumerate() {
                            let v = get(&values, r)?;
                            b.ins().stack_store(
                                types::I64,
                                v,
                                slot,
                                i32::try_from(k.saturating_mul(8)).map_err(error)?,
                            );
                        }
                        let address = b.ins().stack_addr(pointer, slot, 0);
                        let fptr = b
                            .ins()
                            .iconst(pointer, i64::try_from(f as usize).map_err(error)?);
                        let n = b
                            .ins()
                            .iconst(pointer, i64::try_from(regs.len()).map_err(error)?);
                        call1(&mut b, "rssn_eval", &[fptr, address, n])?
                    },
                    | Inst::Extern1(f, x) => {
                        let x = get(&values, x)?;
                        let fptr = b
                            .ins()
                            .iconst(pointer, i64::try_from(f as usize).map_err(error)?);
                        call1(&mut b, "rssn_extern1", &[fptr, x])?
                    },
                    | Inst::Extern2(f, x, y) => {
                        let (x, y) = (get(&values, x)?, get(&values, y)?);
                        let fptr = b
                            .ins()
                            .iconst(pointer, i64::try_from(f as usize).map_err(error)?);
                        call1(&mut b, "rssn_extern2", &[fptr, x, y])?
                    },
                };
                values.push(v);
            }
            for (k, &r) in tape.outputs.iter().enumerate() {
                let v = get(&values, r)?;
                b.ins().store(
                    flags,
                    v,
                    out_ptr,
                    i32::try_from(k.saturating_mul(8)).map_err(error)?,
                );
            }
            if let Some((header, more, exit)) = loop_blocks {
                let fuel = b.block_params(header)[0];
                let is_tail = {
                    let flag = get(&values, tape.outputs[0])?;
                    let zero = b.ins().f64const(0.0);
                    b.ins().fcmp(FloatCC::NotEqual, flag, zero)
                };
                b.ins().brif(is_tail, more, &[], exit, &[fuel.into()]);
                b.switch_to_block(more);
                b.seal_block(more);
                let has_fuel = b.ins().icmp_imm_s(IntCC::NotEqual, fuel, 0);
                let next_fuel = b.ins().iadd_imm_s(fuel, -1);
                b.ins()
                    .brif(has_fuel, header, &[next_fuel.into()], exit, &[fuel.into()]);
                b.seal_block(header);
                b.switch_to_block(exit);
                b.seal_block(exit);
                let remaining = b.block_params(exit)[0];
                let fuel_offset =
                    f64_byte_offset(u32::try_from(tape.outputs.len()).map_err(error)?)?;
                b.ins().store(flags, remaining, out_ptr, fuel_offset);
            }
            b.ins().return_(&[]);
            b.finalize(frontend_config);
        }
        module.define_function(id, &mut ctx).map_err(error)?;
        module.clear_context(&mut ctx);
        module.finalize_definitions().map_err(error)?;
        let code = module.get_finalized_function(id);
        // SAFETY (in `abi`): `code` is the finalized `rssn_program` with the
        // entry signature, and the module is kept alive by `_owner`.
        #[allow(unsafe_code, reason = "FFI/JIT/SIMD boundary requires unsafe")]
        let entry = unsafe { abi::entry(code) };
        Ok(Self {
            _owner: Arc::new(abi::Owner(Some(module))),
            entry,
            inputs: tape.inputs,
            params: if tail_loop { 1 } else { tape.params },
            outputs: tape.outputs.len() + usize::from(tail_loop),
            tape: (!tail_loop).then(|| Arc::new(tape.clone())),
            batch: Arc::new(NativeBatch::default()),
            parallel_rows: !tape.has_ordered_callbacks(),
        })
    }

    /// Request the native row loop once and keep using the scalar entry
    /// while the background worker prepares it.
    fn batch_kernel(&self) -> Option<&super::lir_jit::LirModule> {
        if let Some(result) = self.batch.result.get() {
            return result.as_ref();
        }
        let tape = self.tape.as_ref()?;
        if self.batch.submitted.load(Ordering::Acquire)
            || self.batch.submitted.swap(true, Ordering::AcqRel)
        {
            return None;
        }
        let pool = background_compilers()?;
        let (tape, batch) = (Arc::downgrade(tape), Arc::downgrade(&self.batch));
        pool.spawn_fifo(move || {
            if let (Some(tape), Some(batch)) = (tape.upgrade(), batch.upgrade()) {
                let result = super::lir::batch_from_tape(&tape).and_then(|function| {
                    super::lir_jit::LirModule::compile(&super::lir::Module {
                        functions: vec![function],
                    })
                    .ok()
                });
                let _ = batch.result.set(result);
            }
        });
        None
    }

    fn run_batch(
        &self,
        kernel: &super::lir_jit::LirModule,
        columns: &[&[f64]],
        params: &[f64],
        out: &mut [&mut [f64]],
        rows: usize,
    ) -> bool {
        use super::lir::Value;
        let Ok(rows) = i64::try_from(rows) else {
            return false;
        };
        let mut args: Vec<Value<'_>> = Vec::with_capacity(self.inputs + self.outputs + 2);
        for i in 0..self.inputs {
            args.push(Value::Read(columns.get(i).copied().unwrap_or(&[])));
        }
        args.push(Value::Read(params));
        for column in out.iter_mut() {
            args.push(Value::Write(column));
        }
        args.push(Value::I(rows));
        matches!(
            kernel.call(super::lir::FuncId(0), &mut args),
            Ok(super::lir::Outcome::Returned(_))
        )
    }

    fn call_rows(
        &self,
        kernel: Option<&super::lir_jit::LirModule>,
        columns: &[&[f64]],
        out: &mut [f64],
    ) {
        let rows = out.len();
        if rows == 0 || crate::cancellation::is_cancelled() {
            return;
        }
        if rows >= NATIVE_BATCH_ROWS
            && let Some(kernel) = kernel
            && self.run_batch(kernel, columns, &[], &mut [out], rows)
        {
            return;
        }
        let mut point = crate::kernels::reuse::f64_scratch(self.inputs.max(1));
        point.resize(self.inputs.max(1), f64::NAN);
        let arg_slice = point.get_mut(..self.inputs).unwrap_or(&mut []);
        let mut value = [f64::NAN];
        for (row, slot) in out.iter_mut().enumerate() {
            if row.is_multiple_of(256) && crate::cancellation::is_cancelled() {
                return;
            }
            for (arg, column) in arg_slice.iter_mut().zip(columns) {
                *arg = column.get(row).copied().unwrap_or(f64::NAN);
            }
            self.run(arg_slice, &[], &mut value);
            *slot = value[0];
        }
    }

    fn run(
        &self,
        inputs: &[f64],
        params: &[f64],
        out: &mut [f64],
    ) {
        // Pad short argument lists with NaN, as the interpreter does.
        let pad = |values: &[f64], n: usize| -> Option<Vec<f64>> {
            (values.len() < n).then(|| {
                let mut v = values.to_vec();
                v.resize(n, f64::NAN);
                v
            })
        };
        let (padded_in, padded_par) = (pad(inputs, self.inputs), pad(params, self.params));
        let inputs = padded_in.as_deref().unwrap_or(inputs);
        let params = padded_par.as_deref().unwrap_or(params);
        // Keep a live ABI address for empty frames without allocating on each row.
        let empty_frame = [f64::NAN];
        let inputs = if inputs.is_empty() {
            &empty_frame
        } else {
            inputs
        };
        let params = if params.is_empty() {
            &empty_frame
        } else {
            params
        };
        let mut scratch = Vec::new();
        let output_buffer: &mut [f64] = if out.len() < self.outputs {
            scratch.resize(self.outputs, f64::NAN);
            &mut scratch
        } else {
            out
        };
        // SAFETY (in `abi`): lengths were checked above and `_owner` keeps
        // the code alive for the duration of the call.
        #[allow(unsafe_code, reason = "FFI/JIT/SIMD boundary requires unsafe")]
        unsafe {
            abi::call(self.entry, inputs, params, output_buffer);
        }
        if !scratch.is_empty() {
            out.copy_from_slice(&scratch[..out.len()]);
        }
    }
}

/// A pure scalar tail-recursive step compiled together with a native loop.
///
/// The tape takes `n` Float inputs and returns `[tail_flag, result, next_0,
/// ..., next_n]`. A nonzero flag requests a tail jump. The generated loop
/// executes at most `fuel` jumps, retaining the final step's outputs when it
/// completes or encounters a jump beyond the budget. Only pure instructions
/// are accepted, so evaluating all Select arms has no externally visible
/// effects. No existing Tape API or interpreter is changed.
pub struct TailLoop(JitFunction);

/// The final step and the remaining number of permitted jumps.
pub struct TailLoopResult {
    /// The final step outputs, including its completion flag.
    pub outputs: Vec<f64>,
    /// Unused tail-jump budget.
    pub remaining: u64,
}

impl TailLoop {
    /// Compile a pure, well-formed multi-output scalar step to native control flow.
    ///
    /// # Errors
    /// Returns a code-generation error for invalid or unsupported tapes or
    /// hosts that cannot generate machine code.
    pub fn compile(tape: &Tape) -> Result<Self, BackendError> {
        let invalid = || BackendError::Codegen("invalid tail-loop tape".to_string());
        let expected = tape.inputs.checked_add(2).ok_or_else(invalid)?;
        if tape.params != 0 || !tape.args.is_empty() || tape.outputs.len() != expected {
            return Err(invalid());
        }
        // Input and result frame offsets must fit Cranelift's signed offset.
        f64_byte_offset(u32::try_from(expected).map_err(error)?)?;
        for (index, inst) in tape.insts.iter().enumerate() {
            let valid = |reg: u32| (reg as usize) < index;
            match *inst {
                | Inst::Const(_) => {},
                | Inst::Input(i) if (i as usize) < tape.inputs => {
                    f64_byte_offset(i)?;
                },
                | Inst::Neg(a) if valid(a) => {},
                | Inst::Add(a, b)
                | Inst::Sub(a, b)
                | Inst::Mul(a, b)
                | Inst::Div(a, b)
                | Inst::Cmp(_, a, b)
                    if valid(a) && valid(b) => {},
                | Inst::Select(a, b, c) if valid(a) && valid(b) && valid(c) => {},
                | _ => return Err(invalid()),
            }
        }
        if tape
            .outputs
            .iter()
            .any(|&output| output as usize >= tape.insts.len())
        {
            return Err(invalid());
        }
        JitFunction::compile_impl(tape, true).map(Self)
    }

    /// Run until a result or until the next jump would exceed `fuel`.
    /// Returns `None` for a mismatched input count.
    #[must_use]
    pub fn run(
        &self,
        inputs: &[f64],
        fuel: u64,
    ) -> Option<TailLoopResult> {
        if inputs.len() != self.0.inputs {
            return None;
        }
        let mut outputs = vec![0.0; self.0.outputs];
        self.0.run(inputs, &[f64::from_bits(fuel)], &mut outputs);
        let remaining = outputs.pop()?.to_bits();
        Some(TailLoopResult { outputs, remaining })
    }
}

impl CompiledMulti for JitFunction {
    fn inputs(&self) -> usize {
        self.inputs
    }

    fn params(&self) -> usize {
        self.params
    }

    fn outputs(&self) -> usize {
        self.outputs
    }

    fn eval(
        &self,
        inputs: &[f64],
        params: &[f64],
        out: &mut [f64],
    ) {
        self.run(inputs, params, out);
    }

    fn eval_batch(
        &self,
        columns: &[&[f64]],
        params: &[f64],
        out: &mut [&mut [f64]],
    ) {
        use rayon::prelude::*;

        let rows = out.iter().map(|o| o.len()).min().unwrap_or(0);
        if rows == 0 || crate::cancellation::is_cancelled() {
            return;
        }
        let kernel = (rows >= NATIVE_BATCH_ROWS && out.len() == self.outputs)
            .then(|| self.batch_kernel())
            .flatten();
        let can_par =
            self.parallel_rows && crate::execution::should_split(rows, MIN_PAR_BATCH_ROWS);
        if !can_par {
            self.eval_batch_rows(kernel, columns, 0, params, out, rows);
            return;
        }
        if out.len() == 1 {
            if let Some(single) = out.first_mut()
                && let Some(slice) = single.get_mut(..rows)
            {
                let block_rows = super::BATCH_PAR_ROWS;
                crate::kernels::par::for_chunks_mut(slice, block_rows, 2, |block_idx, chunk| {
                    let row_offset = block_idx.saturating_mul(block_rows);
                    let chunk_len = chunk.len();
                    self.eval_batch_rows(
                        kernel,
                        columns,
                        row_offset,
                        params,
                        &mut [chunk],
                        chunk_len,
                    );
                });
            }
            return;
        }
        let block_rows = super::BATCH_PAR_ROWS;
        let n_chunks = rows.div_ceil(block_rows);
        let mut chunk_cols: Vec<Vec<&mut [f64]>> = (0..n_chunks)
            .map(|_| Vec::with_capacity(out.len()))
            .collect();
        for col in out.iter_mut() {
            let Some(mut rest) = col.get_mut(..rows) else {
                return;
            };
            for chunk in &mut chunk_cols {
                let take = block_rows.min(rest.len());
                let (head, tail) = rest.split_at_mut(take);
                chunk.push(head);
                rest = tail;
            }
        }
        let cancellation = crate::cancellation::current();
        chunk_cols.par_iter_mut().enumerate().for_each_init(
            || crate::cancellation::install_optional(cancellation.clone()),
            |_, (chunk_idx, cols)| {
                let row_offset = chunk_idx.saturating_mul(block_rows);
                let chunk_rows = cols.first().map_or(0, |c| c.len());
                self.eval_batch_rows(kernel, columns, row_offset, params, cols, chunk_rows);
            },
        );
    }
}

impl JitFunction {
    fn eval_batch_rows(
        &self,
        kernel: Option<&super::lir_jit::LirModule>,
        columns: &[&[f64]],
        row_offset: usize,
        params: &[f64],
        out: &mut [&mut [f64]],
        rows: usize,
    ) {
        if rows == 0 || crate::cancellation::is_cancelled() {
            return;
        }
        if let Some(kernel) = kernel
            && rows >= NATIVE_BATCH_ROWS
            && out.len() == self.outputs
        {
            let ran = if row_offset == 0 {
                self.run_batch(kernel, columns, params, out, rows)
            } else {
                let block_cols = super::batch_columns(columns, row_offset, rows);
                self.run_batch(kernel, &block_cols, params, out, rows)
            };
            if ran {
                return;
            }
        }
        let in_len = self.inputs.max(1);
        let out_len = self.outputs.max(1);
        let mut scratch = crate::kernels::reuse::f64_scratch(in_len.saturating_add(out_len));
        scratch.resize(in_len.saturating_add(out_len), f64::NAN);
        let (point, values) = scratch.split_at_mut(in_len);
        let arg_slice = point.get_mut(..self.inputs).unwrap_or(&mut []);
        let out_slice = values.get_mut(..self.outputs).unwrap_or(&mut []);
        for row in 0..rows {
            if row.is_multiple_of(256) && crate::cancellation::is_cancelled() {
                return;
            }
            let src_row = row_offset.saturating_add(row);
            for (arg, column) in arg_slice.iter_mut().zip(columns) {
                *arg = column.get(src_row).copied().unwrap_or(f64::NAN);
            }
            self.run(arg_slice, params, out_slice);
            for (column, &v) in out.iter_mut().zip(out_slice.iter()) {
                if let Some(slot) = column.get_mut(row) {
                    *slot = v;
                }
            }
        }
    }
}

impl Compiled for JitFunction {
    fn arity(&self) -> usize {
        self.inputs
    }

    fn call(
        &self,
        args: &[f64],
    ) -> f64 {
        let mut out = [f64::NAN];
        self.run(args, &[], &mut out);
        out[0]
    }

    fn call_batch(
        &self,
        columns: &[&[f64]],
        out: &mut [f64],
    ) {
        if out.is_empty() || crate::cancellation::is_cancelled() {
            return;
        }
        let kernel = (out.len() >= NATIVE_BATCH_ROWS && self.outputs == 1 && self.params == 0)
            .then(|| self.batch_kernel())
            .flatten();
        if self.parallel_rows && crate::execution::should_split(out.len(), MIN_PAR_BATCH_ROWS) {
            let rows_per_block = super::BATCH_PAR_ROWS;
            crate::kernels::par::for_chunks_mut(out, rows_per_block, 2, |block, rows| {
                let columns =
                    super::batch_columns(columns, block.saturating_mul(rows_per_block), rows.len());
                self.call_rows(kernel, &columns, rows);
            });
        } else {
            self.call_rows(kernel, columns, out);
        }
    }
}

/// `x^n` by square-and-multiply, the same sequence as
/// [`tape::int_pow`](super::tape::int_pow).
pub(super) fn emit_powi(
    b: &mut FunctionBuilder<'_>,
    x: Value,
    n: i32,
) -> Value {
    let mut e = n.unsigned_abs();
    let mut base = x;
    let mut acc: Option<Value> = None;
    while e > 0 {
        if e & 1 == 1 {
            acc = Some(match acc {
                | Some(a) => b.ins().fmul(a, base),
                | None => base,
            });
        }
        e >>= 1;
        if e > 0 {
            base = b.ins().fmul(base, base);
        }
    }
    let value = acc.unwrap_or_else(|| b.ins().f64const(1.0));
    if n < 0 {
        let one = b.ins().f64const(1.0);
        b.ins().fdiv(one, value)
    } else {
        value
    }
}

/// A shared compiled function as a [`Compiled`] trait object.
struct Handle(Arc<JitFunction>);

impl Compiled for Handle {
    fn arity(&self) -> usize {
        self.0.arity()
    }

    fn call(
        &self,
        args: &[f64],
    ) -> f64 {
        self.0.call(args)
    }

    fn call_batch(
        &self,
        columns: &[&[f64]],
        out: &mut [f64],
    ) {
        self.0.call_batch(columns, out);
    }
}

impl CompiledMulti for Handle {
    fn inputs(&self) -> usize {
        self.0.inputs
    }

    fn params(&self) -> usize {
        self.0.params
    }

    fn outputs(&self) -> usize {
        self.0.outputs
    }

    fn eval(
        &self,
        inputs: &[f64],
        params: &[f64],
        out: &mut [f64],
    ) {
        self.0.run(inputs, params, out);
    }
}

const MAX_CACHED_PROGRAMS: usize = 512;

type CompileCell = Arc<OnceLock<Result<Arc<JitFunction>, BackendError>>>;

#[derive(Default)]
struct CompilationCacheState {
    buckets: crate::graph::id::FastMap<u64, Vec<(u64, ProgramKey, CompileCell)>>,
    order: VecDeque<(u64, u64)>,
    next_id: u64,
}

type CompilationCache = RwLock<CompilationCacheState>;

/// The Cranelift backend, with exact program identity and a context key.
///
/// # Why the key has two halves
///
/// Two graphs that lower to the same tape do not necessarily mean the same
/// thing: an operator's *semantics* come from the rule set that installed it,
/// and the same tape compiled for a different CPU may not be valid. The
/// structural fingerprint summarizes the first half, while in-memory cache
/// equality retains the entire program, including ordered operands and constant
/// bits. [`CraneliftBackend::key_extra`] covers the second half: the manifest
/// hash and target device. A persisted cache must likewise verify full program
/// identity rather than trusting a 64-bit fingerprint alone.
#[derive(Default)]
pub struct CraneliftBackend {
    cache: CompilationCache,
    key_extra: u64,
    uncached: bool,
}

impl CraneliftBackend {
    /// A backend with an empty cache and no context key.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    // The portable ABI accounts for every program in its owning session.
    // Once that handle is released, a process default must not retain it.
    pub(super) fn uncached() -> Self {
        Self {
            uncached: true,
            ..Self::default()
        }
    }

    /// A backend whose cache keys are mixed with `key_extra`.
    ///
    /// Pass [`target_key`] combined with the manifest hash:
    /// `backend = CraneliftBackend::with_key(manifest.hash_u64() ^ target_key())`.
    #[must_use]
    pub fn with_key(key_extra: u64) -> Self {
        Self {
            key_extra,
            ..Self::default()
        }
    }

    /// The context key mixed into every cache key.
    #[must_use]
    pub const fn key_extra(&self) -> u64 {
        self.key_extra
    }

    /// Changes the context key, dropping everything compiled under the old
    /// one.
    pub fn set_key_extra(
        &mut self,
        key_extra: u64,
    ) {
        self.key_extra = key_extra;
        if let Ok(mut cache) = self.cache.write() {
            cache.buckets.clear();
            cache.order.clear();
            cache.next_id = 0;
        }
    }

    /// A cache fingerprint of `tape` under this backend's context.
    /// Internal lookup also checks full program equality, so collisions of
    /// this fingerprint cannot alias native code.
    #[must_use]
    pub fn cache_key(
        &self,
        tape: &Tape,
    ) -> u64 {
        mix(tape.structural_hash(), self.key_extra)
    }

    /// Compile an already-lowered tape through the exact program cache.
    ///
    /// Concurrent callers for the same tape share one compilation and code
    /// owner. Optimize the tape first when desired; this method preserves the
    /// supplied instruction order and validates it before native code emission.
    ///
    /// # Errors
    /// Returns [`BackendError::Codegen`] for an invalid tape, unsupported host,
    /// or a code-generation failure.
    pub fn compile_tape(
        &self,
        tape: &Tape,
    ) -> Result<Arc<JitFunction>, BackendError> {
        self.get_or_compile(tape)
    }

    fn get_or_compile(
        &self,
        tape: &Tape,
    ) -> Result<Arc<JitFunction>, BackendError> {
        if self.uncached {
            return JitFunction::compile(tape).map(Arc::new);
        }
        let bucket_key = self.cache_key(tape);
        let hit = if let Ok(cache) = self.cache.read() {
            let found = cache.buckets.get(&bucket_key).and_then(|entries| {
                entries
                    .iter()
                    .find(|(_, program, _)| program.matches(tape))
                    .map(|(_, _, cell)| Arc::clone(cell))
            });
            drop(cache);
            found
        } else {
            return JitFunction::compile(tape).map(Arc::new);
        };
        let cell = if let Some(cell) = hit {
            cell
        } else if let Ok(mut cache) = self.cache.write() {
            let resolved = if let Some((_, _, existing)) = cache
                .buckets
                .get(&bucket_key)
                .and_then(|entries| entries.iter().find(|(_, program, _)| program.matches(tape)))
            {
                Arc::clone(existing)
            } else {
                while cache.order.len() >= MAX_CACHED_PROGRAMS {
                    let Some((victim_bucket, victim_id)) = cache.order.pop_front() else {
                        break;
                    };
                    if let Some(bucket) = cache.buckets.get_mut(&victim_bucket) {
                        if let Some(pos) = bucket.iter().position(|(id, _, _)| *id == victim_id) {
                            bucket.swap_remove(pos);
                        }
                        if bucket.is_empty() {
                            cache.buckets.remove(&victim_bucket);
                        }
                    }
                }
                cache.next_id = cache.next_id.saturating_add(1);
                let entry_id = cache.next_id;
                let new_cell = Arc::new(OnceLock::new());
                cache.buckets.entry(bucket_key).or_default().push((
                    entry_id,
                    tape.program_key(),
                    Arc::clone(&new_cell),
                ));
                cache.order.push_back((bucket_key, entry_id));
                new_cell
            };
            drop(cache);
            resolved
        } else {
            return JitFunction::compile(tape).map(Arc::new);
        };
        // No cache lock is held while compiling. Concurrent requests for the
        // same exact program share one initialization, including failure.
        cell.get_or_init(|| JitFunction::compile(tape).map(Arc::new))
            .clone()
    }

    /// Number of distinct programs compiled so far.
    #[must_use]
    pub fn cached(&self) -> usize {
        self.cache.read().map_or(0, |cache| {
            cache
                .buckets
                .values()
                .flat_map(|entries| entries.iter())
                .filter(|(_, _, cell)| cell.get().is_some_and(Result::is_ok))
                .count()
        })
    }
}

/// Mixes two hashes so that neither half can cancel the other.
///
/// A plain `^` would make `(h, k)` and `(h ^ k, 0)` collide; the multiply
/// and rotate below are the finaliser of splitmix64, which is cheap and has
/// no fixed points worth exploiting.
const fn mix(
    left: u64,
    right: u64,
) -> u64 {
    let mut z = left
        .wrapping_mul(0x9E37_79B9_7F4A_7C15)
        .wrapping_add(right.rotate_left(32));
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// A stable identifier for the machine this code will run on.
///
/// The value is a hash of the target triple and the CPU feature set the
/// compiler was configured with, so two builds for different micro-
/// architectures do not share cached machine code.
#[must_use]
pub fn target_key() -> u64 {
    use std::hash::Hash;
    use std::hash::Hasher;
    let mut hasher = std::collections::hash_map::DefaultHasher::new();
    std::env::consts::ARCH.hash(&mut hasher);
    std::env::consts::OS.hash(&mut hasher);
    // `cfg!(target_feature = ...)` is the feature set this build was compiled
    // for, which is what the generated code may assume.
    for feature in ["sse2", "sse4.1", "avx", "avx2", "fma", "neon", "sve", "v"] {
        let present = match feature {
            | "sse2" => cfg!(target_feature = "sse2"),
            | "sse4.1" => cfg!(target_feature = "sse4.1"),
            | "avx" => cfg!(target_feature = "avx"),
            | "avx2" => cfg!(target_feature = "avx2"),
            | "fma" => cfg!(target_feature = "fma"),
            | "neon" => cfg!(target_feature = "neon"),
            | "sve" => cfg!(target_feature = "sve"),
            | "v" => cfg!(target_feature = "v"),
            | _ => false,
        };
        feature.hash(&mut hasher);
        present.hash(&mut hasher);
    }
    hasher.finish()
}

impl Backend for CraneliftBackend {
    fn uses_gpu(&self) -> bool {
        false
    }

    fn native_program_budget(&self) -> Option<super::NativeProgramBudget> {
        self.uncached.then_some(super::NATIVE_CODE_BUDGET)
    }

    fn name(&self) -> &'static str {
        "cranelift"
    }

    fn compile(
        &self,
        graph: &Graph,
        root: NodeId,
        inputs: &[SymbolId],
    ) -> Result<Box<dyn Compiled>, BackendError> {
        let tape = super::tape::lower(graph, &[root], inputs, &[])?.optimise();
        Ok(Box::new(Handle(self.get_or_compile(&tape)?)))
    }

    fn compile_multi(
        &self,
        graph: &Graph,
        roots: &[NodeId],
        inputs: &[SymbolId],
        params: &[SymbolId],
    ) -> Result<Box<dyn CompiledMulti>, BackendError> {
        let tape = super::tape::lower(graph, roots, inputs, params)?.optimise();
        Ok(Box::new(Handle(self.get_or_compile(&tape)?)))
    }
}

/// Starts with the interpreter and switches to compiled code.
///
/// Compilation begins after `threshold` calls on a shared pool of up to four background workers.
/// A function stays interpreted if compilation fails.
#[derive(Clone, Copy, Debug)]
pub struct TieredBackend {
    /// Calls (or batch rows) before compilation starts.
    pub threshold: usize,
}

impl Default for TieredBackend {
    fn default() -> Self {
        Self { threshold: 2000 }
    }
}

struct Tiered {
    tape: Arc<Tape>,
    use_columnar_batches: bool,
    calls: AtomicUsize,
    started: AtomicBool,
    threshold: usize,
    jit: Arc<OnceLock<JitFunction>>,
}

fn background_compilers() -> Option<&'static rayon::ThreadPool> {
    static POOL: OnceLock<Option<rayon::ThreadPool>> = OnceLock::new();
    POOL.get_or_init(|| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(crate::execution::default_cpu_threads().min(4))
            .thread_name(|index| format!("rssn-jit-{index}"))
            // A panicking background compilation leaves its function interpreted.
            .panic_handler(drop)
            .build()
            .ok()
    })
    .as_ref()
}

impl Tiered {
    fn new(
        tape: Tape,
        threshold: usize,
    ) -> Self {
        let use_columnar_batches = !tape.has_ordered_callbacks();
        Self {
            tape: Arc::new(tape),
            use_columnar_batches,
            calls: AtomicUsize::new(0),
            started: AtomicBool::new(false),
            threshold,
            jit: Arc::new(OnceLock::new()),
        }
    }

    fn count(
        &self,
        n: usize,
    ) {
        if self.started.load(Ordering::Acquire) {
            return;
        }
        let before = self.calls.fetch_add(n, Ordering::Relaxed);
        if before.saturating_add(n) < self.threshold || self.started.swap(true, Ordering::AcqRel) {
            return;
        }
        let Some(pool) = background_compilers() else {
            return;
        };
        // Pending jobs need not retain tapes for functions already dropped.
        let (tape, slot) = (Arc::downgrade(&self.tape), Arc::downgrade(&self.jit));
        pool.spawn_fifo(move || {
            if let (Some(tape), Some(slot)) = (tape.upgrade(), slot.upgrade())
                && let Ok(function) = JitFunction::compile(&tape)
            {
                let _ = slot.set(function);
            }
        });
    }

    /// Whether the compiled tier is active.
    fn compiled(&self) -> bool {
        self.jit.get().is_some()
    }
}

impl Compiled for Tiered {
    fn arity(&self) -> usize {
        self.tape.inputs
    }

    fn call(
        &self,
        args: &[f64],
    ) -> f64 {
        if let Some(f) = self.jit.get() {
            return f.call(args);
        }
        self.count(1);
        let mut out = [f64::NAN];
        self.tape.eval(args, &[], &mut out);
        out[0]
    }

    fn call_batch(
        &self,
        columns: &[&[f64]],
        out: &mut [f64],
    ) {
        if let Some(f) = self.jit.get() {
            return f.call_batch(columns, out);
        }
        self.count(out.len());
        if self.use_columnar_batches {
            self.tape.eval_columns(columns, &[], &mut [out]);
            return;
        }
        if crate::cancellation::is_cancelled() {
            return;
        }
        let mut point = crate::kernels::reuse::f64_scratch(self.tape.inputs);
        point.resize(self.tape.inputs, f64::NAN);
        let mut values = crate::kernels::reuse::f64_scratch(self.tape.insts.len());
        let mut value = [f64::NAN];
        for (row, slot) in out.iter_mut().enumerate() {
            if row.is_multiple_of(256) && crate::cancellation::is_cancelled() {
                return;
            }
            for (arg, column) in point.iter_mut().zip(columns) {
                *arg = column.get(row).copied().unwrap_or(f64::NAN);
            }
            self.tape.run(&point, &[], &mut values, &mut value);
            *slot = value[0];
        }
    }
}

impl Backend for TieredBackend {
    fn uses_gpu(&self) -> bool {
        false
    }

    fn native_program_budget(&self) -> Option<super::NativeProgramBudget> {
        Some(super::NativeProgramBudget {
            instructions: super::NATIVE_TAPE_BUDGET.instructions,
            extra_bytes: super::NATIVE_CODE_BUDGET.extra_bytes,
        })
    }

    fn compile_native(
        &self,
        graph: &Graph,
        root: NodeId,
        inputs: &[SymbolId],
    ) -> Result<Box<dyn Compiled>, BackendError> {
        let tape = super::tape::lower(graph, &[root], inputs, &[])?.optimise();
        if tape.insts.len() > super::NATIVE_CODE_BUDGET.instructions {
            return Ok(Box::new(super::TapeFunction::from_tape(tape)));
        }
        Ok(Box::new(Tiered::new(tape, self.threshold)))
    }

    fn name(&self) -> &'static str {
        "tiered"
    }

    fn compile(
        &self,
        graph: &Graph,
        root: NodeId,
        inputs: &[SymbolId],
    ) -> Result<Box<dyn Compiled>, BackendError> {
        let tape = super::tape::lower(graph, &[root], inputs, &[])?.optimise();
        Ok(Box::new(Tiered::new(tape, self.threshold)))
    }
}

/// Whether a tiered function returned by [`TieredBackend`] has switched to
/// machine code (for diagnostics and tests).
#[must_use]
pub fn is_compiled(f: &dyn std::any::Any) -> bool {
    f.downcast_ref::<Tiered>().is_some_and(Tiered::compiled)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::backend::Interpreter;
    use crate::graph::Engine;
    use crate::rules;

    fn setup(src: &str) -> (Graph, NodeId, Vec<SymbolId>) {
        let mut g = Graph::new();
        assert!(Engine::install(&mut g, &rules::standard()).is_ok());
        let root = g.parse(src).unwrap_or_else(|e| panic!("{e}"));
        let inputs = vec![g.interner_mut().symbol("x"), g.interner_mut().symbol("y")];
        (g, root, inputs)
    }

    fn ulps(
        a: f64,
        b: f64,
    ) -> u64 {
        if a.partial_cmp(&b) == Some(std::cmp::Ordering::Equal) || (a.is_nan() && b.is_nan()) {
            return 0;
        }
        let (ia, ib) = (a.to_bits().cast_signed(), b.to_bits().cast_signed());
        ia.abs_diff(ib)
    }

    #[test]
    fn large_input_and_parameter_offsets_are_checked() {
        // Constructing this tape does not allocate an input or parameter buffer.
        let limit = (i32::MAX / 8) as u32;
        for (input, index, accepted) in [
            (true, limit, true),
            (true, limit + 1, false),
            (false, limit, true),
            (false, limit + 1, false),
        ] {
            let tape = Tape {
                insts: vec![if input {
                    Inst::Input(index)
                } else {
                    Inst::Param(index)
                }],
                args: Vec::new(),
                inputs: if input {
                    index as usize + 1
                } else {
                    0
                },
                params: if input {
                    0
                } else {
                    index as usize + 1
                },
                outputs: vec![0],
            };
            assert_eq!(
                JitFunction::compile(&tape).is_ok(),
                accepted,
                "input={input}, index={index}"
            );
        }
    }

    #[test]
    fn agrees_with_the_interpreter() {
        let backend = CraneliftBackend::new();
        let points = [
            (0.3, -1.2),
            (1.7, 0.4),
            (-2.5, 3.1),
            (0.0, 0.0),
            (1e-3, 7.0),
        ];
        for src in [
            "x^2 + 3*x*y - y/7",
            "sin(x)^2*exp(-y) + (x - y)/(1 + x^2) + pi",
            "sqrt(x^2 + y^2) + x^(3/2)*y^(-1/2) + (x^2 + 1)^(1/3)",
            "atan(x) + atan2(y, x) + tanh(x*y) + ln(1 + x^2) + abs(x - y)",
            "x^7 - 2*x^5*y^2 + y^(-3)",
            "gamma(x^2 + 1) + erf(y)",
            "lt(x, y) + ge(x, 0) + heaviside(x - y)",
            "-x - y - 2*x*y",
            "1/(x - 1)^2",
        ] {
            let (g, root, inputs) = setup(src);
            let reference = Interpreter
                .compile(&g, root, &inputs)
                .unwrap_or_else(|e| panic!("{e}"));
            let jit = backend
                .compile(&g, root, &inputs)
                .unwrap_or_else(|e| panic!("{src}: {e}"));
            for &(x, y) in &points {
                let (want, got) = (reference.call(&[x, y]), jit.call(&[x, y]));
                let close =
                    ulps(want, got) <= 8 || (want - got).abs() <= 1e-14 * want.abs().max(1.0);
                assert!(close, "{src} at ({x}, {y}): interpreter {want}, jit {got}");
            }
        }
    }

    #[test]
    fn tape_and_jit_agree_bitwise() {
        // The JIT executes exactly the tape's operations.
        let backend = CraneliftBackend::new();
        let (g, root, inputs) = setup("x^9*y - 3*x/(y^2 + 1) + sqrt(x*x + 1) - exp(sin(y))");
        let tape = crate::backend::tape::lower(&g, &[root], &inputs, &[])
            .unwrap_or_else(|e| panic!("{e}"))
            .optimise();
        let jit = backend
            .compile(&g, root, &inputs)
            .unwrap_or_else(|e| panic!("{e}"));
        for (x, y) in [(0.1, 0.2), (-3.7, 1.9), (12.0, -0.003)] {
            let mut out = [0.0];
            tape.eval(&[x, y], &[], &mut out);
            assert_eq!(out[0].to_bits(), jit.call(&[x, y]).to_bits());
        }
    }

    #[test]
    fn multiple_outputs_parameters_and_the_cache() {
        let backend = CraneliftBackend::new();
        let mut g = Graph::new();
        assert!(Engine::install(&mut g, &rules::standard()).is_ok());
        let roots: Vec<NodeId> = ["a*x + y", "x*y*a", "sin(a*x + y)"]
            .iter()
            .map(|s| g.parse(s).unwrap_or_else(|e| panic!("{e}")))
            .collect();
        let (x, y, a) = (
            g.interner_mut().symbol("x"),
            g.interner_mut().symbol("y"),
            g.interner_mut().symbol("a"),
        );
        let f = backend
            .compile_multi(&g, &roots, &[x, y], &[a])
            .unwrap_or_else(|e| panic!("{e}"));
        assert_eq!((f.inputs(), f.params(), f.outputs()), (2, 1, 3));
        let mut out = [0.0; 3];
        f.eval(&[2.0, 3.0], &[0.5], &mut out);
        assert!(
            (out[0] - 4.0).abs() < 1e-15
                && (out[1] - 3.0).abs() < 1e-15
                && (out[2] - 4.0_f64.sin()).abs() < 1e-15
        );
        // Batch evaluation with a hoisted parameter.
        let xs = [1.0, 2.0];
        let ys = [0.0, 1.0];
        let (mut o1, mut o2, mut o3) = ([0.0; 2], [0.0; 2], [0.0; 2]);
        f.eval_batch(&[&xs, &ys], &[2.0], &mut [&mut o1, &mut o2, &mut o3]);
        assert!((o1[1] - 5.0).abs() < 1e-15 && (o2[1] - 4.0).abs() < 1e-15);
        // The same program in a fresh graph hits the cache.
        let before = backend.cached();
        let (g2, root2, inputs2) = setup("x^2 + 3*x*y - y/7");
        let _ = backend.compile(&g2, root2, &inputs2);
        let _ = backend.compile(&g2, root2, &inputs2);
        assert_eq!(backend.cached(), before + 1);
    }

    #[test]
    fn tiered_execution_switches_to_machine_code() {
        let (graph, root, inputs) = setup("x^3 - y");
        let tape = super::super::tape::lower(&graph, &[root], &inputs, &[])
            .unwrap_or_else(|e| panic!("{e}"))
            .optimise();
        let functions: Vec<_> = (0..8).map(|_| Tiered::new(tape.clone(), 4)).collect();
        for f in &functions {
            assert_eq!(f.call(&[2.0, 1.0]).to_bits(), 7.0_f64.to_bits());
            assert!(!f.started.load(Ordering::Acquire));
            let mut out = [0.0; 3];
            f.call_batch(&[&[2.0; 3], &[1.0; 3]], &mut out);
            assert_eq!(out.map(f64::to_bits), [7.0_f64.to_bits(); 3]);
            assert!(f.started.load(Ordering::Acquire));
        }
        let deadline = std::time::Instant::now() + std::time::Duration::from_secs(10);
        while !functions.iter().all(|f| is_compiled(f)) {
            assert!(
                std::time::Instant::now() < deadline,
                "JIT jobs did not finish"
            );
            std::thread::sleep(std::time::Duration::from_millis(5));
        }
        for f in &functions {
            assert_eq!(f.call(&[3.0, 0.0]).to_bits(), 27.0_f64.to_bits());
        }
        let pool = background_compilers().expect("compiler pool");
        assert_eq!(
            pool.current_num_threads(),
            crate::execution::default_cpu_threads().min(4)
        );
    }

    fn wait_for_batch_kernel(f: &JitFunction) {
        let deadline = std::time::Instant::now() + std::time::Duration::from_secs(10);
        while f.batch.result.get().is_none() {
            assert!(
                std::time::Instant::now() < deadline,
                "native batch did not compile"
            );
            std::thread::sleep(std::time::Duration::from_millis(2));
        }
        assert!(f.batch_kernel().is_some());
    }

    #[test]
    fn cold_and_hot_native_batches_match_across_workers() {
        let (graph, root, inputs) = setup("x^3 - sin(y) * (1 + x*x)");
        let tape = super::super::tape::lower(&graph, &[root], &inputs, &[]).unwrap();
        let f = JitFunction::compile(&tape).unwrap();
        let rows = MIN_PAR_BATCH_ROWS + 1;
        let left: Vec<_> = (0..rows).map(|i| f64::from(i as u32) / 5.0).collect();
        let right: Vec<_> = (0..rows).map(|i| f64::from((i % 9) as u32) - 4.0).collect();
        let reference: Vec<_> = left
            .iter()
            .zip(&right)
            .map(|(&x, &y)| f.call(&[x, y]))
            .collect();
        let mut actual = vec![0.0; rows];
        f.call_batch(&[&left, &right], &mut actual);
        assert!(f.batch.submitted.load(Ordering::Acquire));
        assert!(
            reference
                .iter()
                .zip(&actual)
                .all(|(a, b)| a.to_bits() == b.to_bits())
        );
        wait_for_batch_kernel(&f);
        for workers in [1, 2] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(workers)
                .build()
                .unwrap();
            actual.fill(f64::NAN);
            pool.install(|| f.call_batch(&[&left, &right], &mut actual));
            assert!(
                reference
                    .iter()
                    .zip(&actual)
                    .all(|(a, b)| a.to_bits() == b.to_bits())
            );
            pool.install(|| f.call_batch(&[&left, &right[..rows - 2]], &mut actual));
            assert!(
                reference[..rows - 2]
                    .iter()
                    .zip(&actual)
                    .all(|(a, b)| a.to_bits() == b.to_bits())
            );
            assert!(actual[rows - 2..].iter().all(|value| value.is_nan()));
        }
    }

    #[test]
    fn ragged_native_batch_calls_each_callback_once() {
        thread_local! {
            static SEEN: std::cell::RefCell<Vec<f64>> = const { std::cell::RefCell::new(Vec::new()) };
        }
        fn record(args: &[f64]) -> f64 {
            SEEN.with_borrow_mut(|values| values.push(args[0]));
            args[0]
        }
        let tape = Tape {
            insts: vec![Inst::Input(0), Inst::Call(record, 0, 1)],
            args: vec![0],
            outputs: vec![1],
            inputs: 1,
            ..Tape::default()
        };
        let f = JitFunction::compile(&tape).unwrap();
        let input = [2.0; 80];
        let mut output = [0.0; 80];
        f.call_batch(&[&input], &mut output);
        wait_for_batch_kernel(&f);
        for column in [&input[..], &input[..77]] {
            SEEN.with_borrow_mut(Vec::clear);
            f.call_batch(&[column], &mut output);
            let expected = (0..output.len()).map(|i| column.get(i).copied().unwrap_or(f64::NAN));
            SEEN.with_borrow(|events| {
                assert_eq!(events.len(), output.len());
                for ((seen, written), expected) in events.iter().zip(output).zip(expected) {
                    assert_eq!(seen.to_bits(), expected.to_bits());
                    assert_eq!(written.to_bits(), expected.to_bits());
                }
            });
        }
    }

    #[test]
    fn tiered_cold_batches_match_scalar_for_ragged_columns() {
        let tape = Tape {
            insts: vec![
                Inst::Input(0),
                Inst::Input(1),
                Inst::Gather(1, 0),
                Inst::Sub(1, 2),
            ],
            outputs: vec![3],
            inputs: 3,
            ..Tape::default()
        };
        let f = Tiered::new(tape, usize::MAX);
        assert!(f.use_columnar_batches);
        let rows = 32_773;
        let indexes: Vec<_> = [1.0, 0.0, -1.0, f64::NAN]
            .into_iter()
            .cycle()
            .take(rows)
            .collect();
        let left = vec![-0.0_f64; rows - 2];
        let right = vec![0.0; rows - 4];
        let mut out = vec![0.0; rows];
        for workers in [1, 2] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(workers)
                .build()
                .expect("interpreter pool");
            pool.install(|| f.call_batch(&[&indexes, &left, &right], &mut out));
            for (row, &value) in out.iter().enumerate() {
                let args = [
                    indexes[row],
                    left.get(row).copied().unwrap_or(f64::NAN),
                    right.get(row).copied().unwrap_or(f64::NAN),
                ];
                let scalar = f.call(&args);
                if scalar.is_nan() {
                    assert!(value.is_nan(), "row {row}");
                } else {
                    assert_eq!(value.to_bits(), scalar.to_bits(), "row {row}");
                }
            }
        }
        assert!(!f.started.load(Ordering::Acquire));
    }

    #[test]
    fn tiered_cold_callbacks_run_in_row_order() {
        thread_local! {
            static SEEN: std::cell::RefCell<Vec<(u8, f64)>> = const {
                std::cell::RefCell::new(Vec::new())
            };
        }
        fn record(args: &[f64]) -> f64 {
            SEEN.with_borrow_mut(|seen| seen.push((1, args[0])));
            args[0]
        }
        extern "C" fn record_extern(x: f64) -> f64 {
            SEEN.with_borrow_mut(|seen| seen.push((2, x)));
            x
        }
        let tape = Tape {
            insts: vec![
                Inst::Input(0),
                Inst::Call(record, 0, 1),
                Inst::Extern1(record_extern, 1),
            ],
            args: vec![0],
            outputs: vec![2],
            inputs: 1,
            params: 0,
        };
        let f = Tiered::new(tape, usize::MAX);
        assert!(!f.use_columnar_batches);
        let mut out = [0.0; 3];
        f.call_batch(&[&[3.0, 5.0, 8.0]], &mut out);
        assert_eq!(
            out.map(f64::to_bits),
            [3.0_f64.to_bits(), 5.0_f64.to_bits(), 8.0_f64.to_bits()]
        );
        assert_eq!(
            SEEN.take()
                .iter()
                .map(|(phase, x)| (*phase, x.to_bits()))
                .collect::<Vec<_>>(),
            [
                (1, 3.0_f64.to_bits()),
                (2, 3.0_f64.to_bits()),
                (1, 5.0_f64.to_bits()),
                (2, 5.0_f64.to_bits()),
                (1, 8.0_f64.to_bits()),
                (2, 8.0_f64.to_bits())
            ]
        );
    }

    #[test]
    fn kernels_run_on_the_jit() {
        // The numeric quadrature fallback and the rest of the engine work
        // with the JIT as the current backend.
        let rules = [crate::rules::calculus()];
        let (value, error) =
            crate::backend::with_backend(Arc::new(CraneliftBackend::new()), || {
                crate::rules::testing::numeric(
                    &rules,
                    "defint(exp(-x^2)*cos(x^3), x, 0, 2)",
                    &[],
                    1e-12,
                )
            });
        let (reference, _) = crate::rules::testing::numeric(
            &rules,
            "defint(exp(-x^2)*cos(x^3), x, 0, 2)",
            &[],
            1e-12,
        );
        assert!(
            (value - reference).abs() < 1e-12 && error < 1e-10,
            "{value} vs {reference} ± {error}"
        );
    }

    #[test]
    fn cranelift_cache_hits_and_parallel_eval_batch_match_scalar() {
        let tape = Tape {
            insts: vec![
                Inst::Input(0),
                Inst::Param(0),
                Inst::Mul(0, 0),
                Inst::Add(2, 1),
                Inst::Neg(0),
                Inst::Sub(2, 4),
            ],
            args: Vec::new(),
            outputs: vec![3, 5],
            inputs: 1,
            params: 1,
        };
        let backend = CraneliftBackend::with_key(42);
        let first = backend
            .compile_tape(&tape)
            .unwrap_or_else(|e| panic!("compile_tape failed: {e}"));
        let second = backend
            .compile_tape(&tape)
            .unwrap_or_else(|e| panic!("cache hit failed: {e}"));
        assert!(Arc::ptr_eq(&first, &second));
        assert_eq!(backend.cached(), 1);

        let params = [2.5_f64];
        for n in [0_usize, 1, 255, 256, 257, 36_865] {
            let mut x = Vec::with_capacity(n);
            for i in 0..n {
                let val = match i {
                    | 0 => -0.0,
                    | 1 => f64::NAN,
                    | 2 => f64::INFINITY,
                    | _ => (i as f64) * 0.125 - 4.0,
                };
                x.push(val);
            }
            let mut out0 = vec![0.0_f64; n];
            let mut out1 = vec![0.0_f64; n];
            let mut expected0 = Vec::with_capacity(n);
            let mut expected1 = Vec::with_capacity(n);
            for &xi in &x {
                let mut row_out = [0.0_f64; 2];
                first.eval(&[xi], &params, &mut row_out);
                let [r0, r1] = row_out;
                expected0.push(r0.to_bits());
                expected1.push(r1.to_bits());
            }
            if let Ok(pool) = rayon::ThreadPoolBuilder::new().num_threads(4).build() {
                pool.install(|| {
                    first.eval_batch(&[&x], &params, &mut [&mut out0, &mut out1]);
                });
            } else {
                first.eval_batch(&[&x], &params, &mut [&mut out0, &mut out1]);
            }
            let actual0: Vec<u64> = out0.iter().map(|v| v.to_bits()).collect();
            let actual1: Vec<u64> = out1.iter().map(|v| v.to_bits()).collect();
            assert_eq!(actual0, expected0, "row count {n} output 0 mismatch");
            assert_eq!(actual1, expected1, "row count {n} output 1 mismatch");
        }

        let cancelled = Arc::new(AtomicBool::new(true));
        let sentinel = 123.456_f64;
        let x = vec![1.0_f64; 257];
        let mut out0 = vec![sentinel; 257];
        let mut out1 = vec![sentinel; 257];
        let _guard = crate::cancellation::install(cancelled);
        first.eval_batch(&[&x], &params, &mut [&mut out0, &mut out1]);
        assert_eq!(out0.first().map(|v| v.to_bits()), Some(sentinel.to_bits()));
    }
}
