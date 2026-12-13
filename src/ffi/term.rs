//! Sessions and terms.

use std::os::raw::c_char;

use super::RSSN_NO_TERM;
use super::RssnStatus;
use super::compute_error;
use super::fail;
use super::guard;
use super::text;
use super::to_c;
use crate::api::Session;
use crate::api::Term;

/// An rssn session: owns every term and every dynamic value cell made
/// through it. Opaque.
pub struct RssnSession {
    pub(crate) session: Session,
    /// The cells [`rssn_value_call`](super::rssn_value_call) and its siblings
    /// hand out.
    pub(crate) values: std::cell::RefCell<super::value::ValueBank>,
    /// The host callbacks [`rssn_callback_new`](super::rssn_callback_new)
    /// registered. A callback is reachable from the arguments of a value call
    /// for as long as it is live in this bank.
    pub(crate) callbacks: std::cell::RefCell<crate::kernel::CallbackBank>,
}

/// A dense numeric array extracted from a term, row-major.
#[repr(C)]
#[derive(Debug)]
pub struct RssnTensor {
    /// Number of dimensions; 0 for a scalar.
    pub rank: usize,
    /// `rank` extents.
    pub shape: *mut usize,
    /// Number of entries (the product of the extents).
    pub len: usize,
    /// `len` values.
    pub data: *mut f64,
}

/// Creates a session with every standard rule set. Free it with
/// `rssn_session_free`. Returns null if the built-in rules fail to install;
/// the reason is then in `rssn_last_error`.
#[unsafe(no_mangle)]
pub extern "C" fn rssn_session_new() -> *mut RssnSession {
    let mut session = std::ptr::null_mut();
    let _ = guard(|| {
        session = Box::into_raw(Box::new(RssnSession {
            session: Session::new(),
            values: std::cell::RefCell::new(super::value::ValueBank::new()),
            callbacks: std::cell::RefCell::new(crate::kernel::CallbackBank::new()),
        }));
        RssnStatus::Ok
    });
    session
}

/// Releases a session and all its terms. Null is ignored.
///
/// # Safety
/// `session` must be null or come from `rssn_session_new` and not be used
/// afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_session_free(session: *mut RssnSession) {
    if !session.is_null() {
        // SAFETY: allocated by `rssn_session_new`.
        drop(unsafe { Box::from_raw(session) });
    }
}

/// Borrows the session behind a pointer.
///
/// # Errors
/// `NullArgument` when `session` is null.
///
/// # Safety
/// `session` must be null or a live session pointer.
pub unsafe fn borrow_session<'a>(session: *const RssnSession) -> Result<&'a Session, RssnStatus> {
    // SAFETY: caller contract.
    unsafe { session.as_ref() }
        .map(|s| &s.session)
        .ok_or_else(|| fail(RssnStatus::NullArgument, "null session"))
}

/// Resolves a term handle.
///
/// # Errors
/// The status describing why `id` does not name a live term.
pub fn resolve(
    session: &Session,
    id: u32,
) -> Result<Term<'_>, RssnStatus> {
    session.term_by_id(id).ok_or_else(|| {
        fail(
            RssnStatus::NoSuchTerm,
            "term handle does not belong to this session",
        )
    })
}

/// Builds a term, mapping any failure to [`RSSN_NO_TERM`].
fn make(
    raw: *const RssnSession,
    build: impl FnOnce(&Session) -> Result<u32, RssnStatus>,
) -> u32 {
    let mut id = RSSN_NO_TERM;
    let _ = guard(|| {
        // SAFETY: caller contract of every constructor.
        match unsafe { borrow_session(raw) }.and_then(build) {
            | Ok(made) => {
                id = made;
                RssnStatus::Ok
            },
            | Err(status) => status,
        }
    });
    id
}

/// The symbol `name`, or `RSSN_NO_TERM`.
///
/// # Safety
/// `session` must be a live session; `name` a NUL-terminated string.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_term_sym(
    session: *const RssnSession,
    name: *const c_char,
) -> u32 {
    // SAFETY: caller contract.
    make(session, |s| Ok(s.sym(unsafe { text(name) }?).id()))
}

/// An exact integer.
///
/// # Safety
/// `session` must be a live session.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_term_int(
    session: *const RssnSession,
    value: i64,
) -> u32 {
    make(session, |s| Ok(s.int(value).id()))
}

/// The exact fraction `numerator / denominator`, or `RSSN_NO_TERM` for a
/// zero denominator.
///
/// # Safety
/// `session` must be a live session.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_term_rational(
    session: *const RssnSession,
    numerator: i64,
    denominator: i64,
) -> u32 {
    make(session, |s| {
        s.rational(numerator, denominator)
            .map(Term::id)
            .ok_or_else(|| fail(RssnStatus::NoValue, "zero denominator"))
    })
}

/// A floating point number.
///
/// # Safety
/// `session` must be a live session.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_term_float(
    session: *const RssnSession,
    value: f64,
) -> u32 {
    make(session, |s| Ok(s.float(value).id()))
}

/// Parses infix text such as `"diff(sin(x)^2, x)"`.
///
/// # Safety
/// `session` must be a live session; `source` a NUL-terminated string.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_term_parse(
    session: *const RssnSession,
    source: *const c_char,
) -> u32 {
    make(session, |s| {
        // SAFETY: caller contract.
        let source = unsafe { text(source) }?;
        s.parse(source).map(Term::id).map_err(|e| compute_error(&e))
    })
}

/// Copies a binary literal into a session. Embedded zero bytes are data.
///
/// # Safety
/// `session` must be live. For a nonzero length, `data` must point to
/// `len` readable bytes in a single allocation.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_term_bytes(
    session: *const RssnSession,
    data: *const u8,
    len: usize,
) -> u32 {
    make(session, |s| {
        let bytes = if len == 0 {
            &[][..]
        } else if data.is_null() {
            return Err(fail(RssnStatus::NullArgument, "null byte array"));
        } else if len > isize::MAX as usize {
            return Err(fail(
                RssnStatus::InvalidArgument,
                "byte array exceeds addressable size",
            ));
        } else {
            // SAFETY: the caller provides a readable, non-null byte slice.
            unsafe { std::slice::from_raw_parts(data, len) }
        };
        Ok(s.byte_literal(bytes).id())
    })
}

/// Copies a binary literal into a buffer released by `rssn_bytes_free`.
/// Neither output is written on failure.
///
/// # Safety
/// `session` must be live. Both output pointers must be writable and disjoint.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_term_to_bytes(
    session: *const RssnSession,
    term: u32,
    out: *mut *mut u8,
    out_len: *mut usize,
) -> RssnStatus {
    guard(|| {
        if out.is_null() || out_len.is_null() {
            return fail(RssnStatus::NullArgument, "null output pointer");
        }
        // SAFETY: the session is live by the caller's contract.
        let term = match unsafe { borrow_session(session) }.and_then(|s| resolve(s, term)) {
            | Ok(value) => value,
            | Err(status) => return status,
        };
        let Some(bytes) = term.literal_bytes() else {
            return fail(RssnStatus::NoValue, "term is not a binary literal");
        };
        // SAFETY: validated non-null, writable and disjoint by contract.
        unsafe {
            *out_len = bytes.len();
            *out = Box::into_raw(bytes.into_boxed_slice()).cast::<u8>();
        }
        RssnStatus::Ok
    })
}

/// Applies the operator named `op` to `count` argument handles.
///
/// # Safety
/// `session` must be a live session, `op` a NUL-terminated string and
/// `args` point to `count` handles (it may be null when `count` is 0).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_term_apply(
    session: *const RssnSession,
    op: *const c_char,
    args: *const u32,
    count: usize,
) -> u32 {
    make(session, |s| {
        // SAFETY: caller contract.
        let op = unsafe { text(op) }?;
        let ids: &[u32] = match (args.is_null(), count) {
            | (_, 0) => &[],
            | (true, _) => return Err(fail(RssnStatus::NullArgument, "null argument array")),
            // SAFETY: `args` points to `count` handles by contract.
            | (false, n) => unsafe { std::slice::from_raw_parts(args, n) },
        };
        for &id in ids {
            resolve(s, id)?;
        }
        s.call_ids(op, ids).map_err(|e| compute_error(&e))
    })
}

/// Stores the value of a literal number term in `*out`.
///
/// # Safety
/// `session` must be a live session and `out` a valid pointer.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_term_to_f64(
    session: *const RssnSession,
    term: u32,
    out: *mut f64,
) -> RssnStatus {
    guard(|| {
        // Checked first, like every other entry point, so a null output is
        // reported as such even when the handle is also wrong.
        if out.is_null() {
            return fail(RssnStatus::NullArgument, "null output pointer");
        }
        // SAFETY: caller contract.
        let s = match unsafe { borrow_session(session) } {
            | Ok(s) => s,
            | Err(e) => return e,
        };
        let value = match resolve(s, term) {
            | Ok(t) => t.as_f64(),
            | Err(e) => return e,
        };
        match value {
            | None => fail(RssnStatus::NoValue, "term is not a literal number"),
            | Some(v) => {
                // SAFETY: non-null and valid by contract.
                unsafe { *out = v };
                RssnStatus::Ok
            },
        }
    })
}

/// Evaluates a term numerically with `count` symbol bindings
/// `names[i] = values[i]`, without running any rules.
///
/// # Safety
/// `session` must be a live session; `names` and `values` must hold
/// `count` entries (null when `count` is 0); `out` must be valid.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_term_eval(
    session: *const RssnSession,
    term: u32,
    names: *const *const c_char,
    values: *const f64,
    count: usize,
    out: *mut f64,
) -> RssnStatus {
    guard(|| {
        if out.is_null() || (count > 0 && (names.is_null() || values.is_null())) {
            return fail(RssnStatus::NullArgument, "null pointer argument");
        }
        // SAFETY: caller contract.
        let s = match unsafe { borrow_session(session) } {
            | Ok(s) => s,
            | Err(e) => return e,
        };
        let t = match resolve(s, term) {
            | Ok(t) => t,
            | Err(e) => return e,
        };
        let mut bindings = Vec::with_capacity(count);
        for i in 0..count {
            // SAFETY: both arrays hold `count` entries by contract.
            let (name, value) = unsafe { (*names.add(i), *values.add(i)) };
            // SAFETY: each name is a NUL-terminated string by contract.
            match unsafe { text(name) } {
                | Ok(name) => bindings.push((name, value)),
                | Err(e) => return e,
            }
        }
        match t.eval(&bindings) {
            | Some(v) => {
                // SAFETY: non-null and valid by contract.
                unsafe { *out = v };
                RssnStatus::Ok
            },
            | None => fail(RssnStatus::NotNumeric, "term does not evaluate to a number"),
        }
    })
}

/// Evaluates `term` at complex bindings `names[i] = re_values[i] + i * im_values[i]`,
/// without running any rules.
///
/// # Safety
/// `session` must be a live session; `names`, `re_values`, and `im_values` must hold
/// `count` entries (null when `count` is 0); `out_re` and `out_im` must be valid.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_term_eval_complex(
    session: *const RssnSession,
    term: u32,
    names: *const *const c_char,
    re_values: *const f64,
    im_values: *const f64,
    count: usize,
    out_re: *mut f64,
    out_im: *mut f64,
) -> RssnStatus {
    guard(|| {
        if out_re.is_null()
            || out_im.is_null()
            || (count > 0 && (names.is_null() || re_values.is_null() || im_values.is_null()))
        {
            return fail(RssnStatus::NullArgument, "null pointer argument");
        }
        // SAFETY: caller contract.
        let s = match unsafe { borrow_session(session) } {
            | Ok(s) => s,
            | Err(e) => return e,
        };
        let t = match resolve(s, term) {
            | Ok(t) => t,
            | Err(e) => return e,
        };
        let mut bindings = Vec::with_capacity(count);
        for i in 0..count {
            // SAFETY: all arrays hold `count` entries by contract.
            let (name, re, im) = unsafe { (*names.add(i), *re_values.add(i), *im_values.add(i)) };
            // SAFETY: each name is a NUL-terminated string by contract.
            match unsafe { text(name) } {
                | Ok(name) => bindings.push((name, num_complex::Complex64::new(re, im))),
                | Err(e) => return e,
            }
        }
        match t.eval_complex(&bindings) {
            | Some(v) => {
                // SAFETY: non-null and valid by contract.
                unsafe {
                    *out_re = v.re;
                    *out_im = v.im;
                }
                RssnStatus::Ok
            },
            | None => {
                fail(
                    RssnStatus::NotNumeric,
                    "term does not evaluate to a complex number",
                )
            },
        }
    })
}

/// Simultaneously substitutes free keys in `term` without capture.
/// Outer matches take precedence. Returns `RSSN_NO_TERM` on error.
///
/// # Safety
/// `session` must be a live session; `from_terms` and `to_terms` must hold
/// `count` entries (null when `count` is 0).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_term_substitute(
    session: *const RssnSession,
    term: u32,
    from_terms: *const u32,
    to_terms: *const u32,
    count: usize,
) -> u32 {
    make(session, |s| {
        if count > 0 && (from_terms.is_null() || to_terms.is_null()) {
            return Err(fail(RssnStatus::NullArgument, "null pointer argument"));
        }
        let target = resolve(s, term)?;
        let mut pairs = Vec::with_capacity(count);
        for i in 0..count {
            // SAFETY: both arrays hold `count` entries by contract.
            let (from_id, to_id) = unsafe { (*from_terms.add(i), *to_terms.add(i)) };
            pairs.push((resolve(s, from_id)?, resolve(s, to_id)?));
        }
        Ok(target.substitute_many(&pairs).id())
    })
}

/// A compiled numeric evaluator (`f64^n -> f64`) produced by `rssn_term_compile`.
pub struct RssnCompiled {
    inner: Box<dyn crate::backend::Compiled>,
}

/// Compiles `term` as a numeric function of `var_names[0..var_count]`.
/// Free with `rssn_compiled_free`. Returns null on failure.
///
/// # Safety
/// `session` must be a live session; `var_names` must hold `var_count`
/// NUL-terminated strings (null when `var_count` is 0).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_term_compile(
    session: *const RssnSession,
    term: u32,
    var_names: *const *const c_char,
    var_count: usize,
) -> *mut RssnCompiled {
    let mut out = std::ptr::null_mut();
    let _ = guard(|| {
        if var_count > 0 && var_names.is_null() {
            return fail(RssnStatus::NullArgument, "null var_names");
        }
        // SAFETY: caller contract.
        let s = match unsafe { borrow_session(session) } {
            | Ok(s) => s,
            | Err(e) => return e,
        };
        let t = match resolve(s, term) {
            | Ok(t) => t,
            | Err(e) => return e,
        };
        let mut names = Vec::with_capacity(var_count);
        for i in 0..var_count {
            // SAFETY: array holds `var_count` entries by contract.
            let raw = unsafe { *var_names.add(i) };
            match unsafe { text(raw) } {
                | Ok(name) => names.push(name),
                | Err(e) => return e,
            }
        }
        match t.compile(&names) {
            | Ok(compiled) => {
                out = Box::into_raw(Box::new(RssnCompiled { inner: compiled }));
                RssnStatus::Ok
            },
            | Err(err) => fail(RssnStatus::NotNumeric, &err.to_string()),
        }
    });
    out
}

/// Evaluates `prog` on `n_rows` rows where `columns[i]` is a contiguous array
/// of `n_rows` `f64` values for variable `i`, writing `n_rows` results to `out`.
///
/// # Safety
/// `prog` must be non-null; `columns` must hold `n_vars` pointers each valid
/// for `n_rows` `f64` values (null when `n_vars` is 0); `out` must hold `n_rows` `f64`s.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_compiled_eval_batch(
    prog: *const RssnCompiled,
    columns: *const *const f64,
    n_vars: usize,
    n_rows: usize,
    out: *mut f64,
) -> RssnStatus {
    guard(|| {
        if prog.is_null() || (n_rows > 0 && out.is_null()) || (n_vars > 0 && columns.is_null()) {
            return fail(RssnStatus::NullArgument, "null pointer argument");
        }
        // SAFETY: caller contract.
        let compiled = unsafe { &*prog };
        let mut cols: Vec<&[f64]> = Vec::with_capacity(n_vars);
        for i in 0..n_vars {
            // SAFETY: caller contract.
            let ptr = unsafe { *columns.add(i) };
            if n_rows > 0 && ptr.is_null() {
                return fail(RssnStatus::NullArgument, "null column pointer");
            }
            // SAFETY: caller contract.
            cols.push(if n_rows == 0 {
                &[]
            } else {
                unsafe { std::slice::from_raw_parts(ptr, n_rows) }
            });
        }
        // SAFETY: caller contract.
        let out_slice = if n_rows == 0 {
            &mut []
        } else {
            unsafe { std::slice::from_raw_parts_mut(out, n_rows) }
        };
        compiled.inner.call_batch(&cols, out_slice);
        RssnStatus::Ok
    })
}

/// Frees a compiled evaluator from `rssn_term_compile`. Null is ignored.
///
/// # Safety
/// `prog` must be null or a pointer returned by `rssn_term_compile`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_compiled_free(prog: *mut RssnCompiled) {
    if !prog.is_null() {
        // SAFETY: allocated by `rssn_term_compile`.
        drop(unsafe { Box::from_raw(prog) });
    }
}

/// Renders a term with `render`; null on failure.
fn render(
    raw: *const RssnSession,
    term: u32,
    render: fn(Term<'_>) -> String,
) -> *mut c_char {
    let mut out = std::ptr::null_mut();
    let _ = guard(|| {
        // SAFETY: caller contract of every renderer.
        match unsafe { borrow_session(raw) }.and_then(|s| resolve(s, term)) {
            | Ok(t) => {
                out = to_c(render(t));
                RssnStatus::Ok
            },
            | Err(e) => e,
        }
    });
    out
}

/// The term as infix text (parseable by `rssn_term_parse`); free with
/// `rssn_string_free`. Null on failure.
///
/// # Safety
/// `session` must be a live session.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_term_to_string(
    session: *const RssnSession,
    term: u32,
) -> *mut c_char {
    render(session, term, |t| t.to_string())
}

/// The term as LaTeX math; free with `rssn_string_free`.
///
/// # Safety
/// `session` must be a live session.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_term_to_latex(
    session: *const RssnSession,
    term: u32,
) -> *mut c_char {
    #[allow(
        clippy::redundant_closure_for_method_calls,
        reason = "intentional lint suppression"
    )]
    // fn-pointer param needs a higher-ranked closure
    render(session, term, |t| t.to_latex())
}

/// The term as Typst math; free with `rssn_string_free`.
///
/// # Safety
/// `session` must be a live session.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_term_to_typst(
    session: *const RssnSession,
    term: u32,
) -> *mut c_char {
    #[allow(
        clippy::redundant_closure_for_method_calls,
        reason = "intentional lint suppression"
    )]
    // fn-pointer param needs a higher-ranked closure
    render(session, term, |t| t.to_typst())
}

/// The term as a multi-line Unicode drawing; free with `rssn_string_free`.
///
/// # Safety
/// `session` must be a live session.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_term_to_pretty(
    session: *const RssnSession,
    term: u32,
) -> *mut c_char {
    #[allow(
        clippy::redundant_closure_for_method_calls,
        reason = "intentional lint suppression"
    )]
    // fn-pointer param needs a higher-ranked closure
    render(session, term, |t| t.to_pretty())
}

/// Extracts a (possibly nested) list of numbers as a dense array into
/// `*out`; release it with `rssn_tensor_free`.
///
/// # Safety
/// `session` must be a live session and `out` a valid pointer.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_term_tensor_data(
    session: *const RssnSession,
    term: u32,
    out: *mut RssnTensor,
) -> RssnStatus {
    guard(|| {
        if out.is_null() {
            return fail(RssnStatus::NullArgument, "null output pointer");
        }
        // SAFETY: caller contract.
        let tensor = match unsafe { borrow_session(session) }.and_then(|s| resolve(s, term)) {
            | Ok(t) => t.as_tensor(),
            | Err(e) => return e,
        };
        let Some((shape, data)) = tensor else {
            return fail(RssnStatus::NoValue, "term is not a dense array of numbers");
        };
        let (rank, len) = (shape.len(), data.len());
        let shape = Box::into_raw(shape.into_boxed_slice()).cast::<usize>();
        let data = Box::into_raw(data.into_boxed_slice()).cast::<f64>();
        // SAFETY: non-null and valid by contract.
        unsafe {
            *out = RssnTensor {
                rank,
                shape,
                len,
                data,
            }
        };
        RssnStatus::Ok
    })
}

/// Releases the buffers of a tensor filled by `rssn_term_tensor_data` and
/// zeroes it. Null is ignored.
///
/// # Safety
/// `tensor` must be null or filled by `rssn_term_tensor_data` and not yet
/// freed.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_tensor_free(tensor: *mut RssnTensor) {
    // SAFETY: caller contract.
    let Some(t) = (unsafe { tensor.as_mut() }) else {
        return;
    };
    if !t.shape.is_null() {
        // SAFETY: allocated as a boxed slice of `rank` extents.
        drop(unsafe { Box::from_raw(std::ptr::slice_from_raw_parts_mut(t.shape, t.rank)) });
    }
    if !t.data.is_null() {
        // SAFETY: allocated as a boxed slice of `len` values.
        drop(unsafe { Box::from_raw(std::ptr::slice_from_raw_parts_mut(t.data, t.len)) });
    }
    *t = RssnTensor {
        rank: 0,
        shape: std::ptr::null_mut(),
        len: 0,
        data: std::ptr::null_mut(),
    };
}
