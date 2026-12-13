//! RVV 1.0 FP64 primitives. The common dispatch layer checks V support and
//! bounds n by every operand. Segment loads count complex pairs, not doubles.
//! Each chunk sets VL to at most the remaining element count, including tails.

use num_complex::Complex64;

use super::lanes::chunk;

macro_rules! binary {
    ($name:ident, $op:literal) => {
        pub(super) unsafe fn $name(a: *const f64, b: *const f64, out: *mut f64, n: usize) {
            let mut i = 0;
            while i < n {
                // SAFETY: all three buffers hold n elements, and i + VL <= n.
                i += unsafe { chunk!(n - i,
                    "vle64.v v0, ({a})", "vle64.v v1, ({b})", $op, "vse64.v v0, ({out})";
                    a = in(reg) a.add(i), b = in(reg) b.add(i), out = in(reg) out.add(i),
                ) };
            }
        }
    };
}

binary!(add_into_f64, "vfadd.vv v0, v0, v1");
binary!(sub_into_f64, "vfsub.vv v0, v0, v1");
binary!(hadamard_mul_into_f64, "vfmul.vv v0, v0, v1");

pub(super) unsafe fn scale_f64(
    alpha: f64,
    x: *mut f64,
    n: usize,
) {
    let mut i = 0;
    while i < n {
        // SAFETY: x is writable through n, and i + VL <= n.
        i += unsafe {
            chunk!(n - i,
                "vle64.v v0, ({x})", "vfmul.vf v0, v0, {alpha}", "vse64.v v0, ({x})";
                x = in(reg) x.add(i), alpha = in(freg) alpha,
            )
        };
    }
}

pub(super) unsafe fn axpy_f64(
    alpha: f64,
    x: *const f64,
    y: *mut f64,
    n: usize,
) {
    // SAFETY: same bounds and ISA as axpby.
    unsafe { axpby_f64(alpha, x, 1.0, y, n) }
}

pub(super) unsafe fn axpby_f64(
    alpha: f64,
    x: *const f64,
    beta: f64,
    y: *mut f64,
    n: usize,
) {
    let mut i = 0;
    while i < n {
        // SAFETY: x and y span n elements, and i + VL <= n.
        i += unsafe {
            chunk!(n - i,
                "vle64.v v0, ({x})", "vle64.v v1, ({y})", "vfmul.vf v1, v1, {beta}",
                "vfmacc.vf v1, {alpha}, v0", "vse64.v v1, ({y})";
                x = in(reg) x.add(i), y = in(reg) y.add(i), alpha = in(freg) alpha, beta = in(freg) beta,
            )
        };
    }
}

// Ordered sums carry the previous chunk's result through lane zero. Thus
// changing VLEN does not change the order of addition.
macro_rules! sum {
    ($name:ident, $op:literal) => {
        pub(super) unsafe fn $name(x: *const f64, n: usize) -> f64 {
            let mut acc = 0.0_f64;
            let mut i = 0;
            while i < n {
                // SAFETY: x spans n elements, and i + VL <= n.
                i += unsafe { chunk!(n - i,
                    "vle64.v v0, ({x})", $op, "vfmv.s.f v1, {acc}",
                    "vfredosum.vs v1, v0, v1", "vfmv.f.s {acc}, v1";
                    x = in(reg) x.add(i), acc = inout(freg) acc,
                ) };
            }
            acc
        }
    }
}

sum!(sum_f64, "");
sum!(l1_norm_f64, "vfabs.v v0, v0");
sum!(norm2_sq_f64, "vfmul.vv v0, v0, v0");

pub(super) unsafe fn dot_f64(
    a: *const f64,
    b: *const f64,
    n: usize,
) -> f64 {
    let mut acc = 0.0_f64;
    let mut i = 0;
    while i < n {
        // SAFETY: a and b span n elements, and i + VL <= n.
        i += unsafe {
            chunk!(n - i,
                "vle64.v v0, ({a})", "vle64.v v1, ({b})", "vfmul.vv v0, v0, v1",
                "vfmv.s.f v1, {acc}", "vfredosum.vs v1, v0, v1", "vfmv.f.s {acc}, v1";
                a = in(reg) a.add(i), b = in(reg) b.add(i), acc = inout(freg) acc,
            )
        };
    }
    acc
}

pub(super) unsafe fn min_max_f64(
    x: *const f64,
    n: usize,
) -> (f64, f64) {
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut i = 0;
    while i < n {
        let nan: usize;
        // SAFETY: x spans n elements, and i + VL <= n. RVV min/max ignore
        // quiet NaNs, so check the unordered lanes explicitly.
        i += unsafe {
            chunk!(n - i,
                "vle64.v v1, ({x})", "vmfne.vv v0, v1, v1", "vcpop.m {nan}, v0",
                "vfmv.s.f v2, {lo}", "vfmv.s.f v3, {hi}",
                "vfredmin.vs v2, v1, v2", "vfredmax.vs v3, v1, v3",
                "vfmv.f.s {lo}, v2", "vfmv.f.s {hi}, v3";
                x = in(reg) x.add(i), lo = inout(freg) lo, hi = inout(freg) hi, nan = out(reg) nan,
            )
        };
        if nan != 0 {
            return (f64::NAN, f64::NAN);
        }
    }
    (lo, hi)
}

pub(super) unsafe fn linf_norm_f64(
    x: *const f64,
    n: usize,
) -> f64 {
    // SAFETY: same bounds and ISA as min_max.
    let (lo, hi) = unsafe { min_max_f64(x, n) };
    lo.abs().max(hi.abs())
}

pub(super) unsafe fn centered_stats_f64(
    a: *const f64,
    b: *const f64,
    n: usize,
    mean_a: f64,
    mean_b: f64,
) -> (f64, f64, f64) {
    let (mut cov, mut va, mut vb) = (0.0_f64, 0.0_f64, 0.0_f64);
    let mut i = 0;
    while i < n {
        // SAFETY: a and b span n elements, and i + VL <= n.
        i += unsafe {
            chunk!(n - i,
                "vle64.v v0, ({a})", "vle64.v v1, ({b})",
                "vfsub.vf v0, v0, {ma}", "vfsub.vf v1, v1, {mb}",
                "vfmul.vv v2, v0, v1", "vfmul.vv v0, v0, v0", "vfmul.vv v1, v1, v1",
                "vfmv.s.f v3, {cov}", "vfmv.s.f v4, {va}", "vfmv.s.f v5, {vb}",
                "vfredosum.vs v3, v2, v3", "vfredosum.vs v4, v0, v4", "vfredosum.vs v5, v1, v5",
                "vfmv.f.s {cov}, v3", "vfmv.f.s {va}, v4", "vfmv.f.s {vb}, v5";
                a = in(reg) a.add(i), b = in(reg) b.add(i), ma = in(freg) mean_a, mb = in(freg) mean_b,
                cov = inout(freg) cov, va = inout(freg) va, vb = inout(freg) vb,
            )
        };
    }
    (cov, va, vb)
}

macro_rules! complex_product {
    ($name:ident, $conjugate:literal) => {
        pub(super) unsafe fn $name(a: *const f64, b: *const f64, out: *mut f64, n: usize) {
            let mut i = 0;
            while i < n {
                // SAFETY: i + VL <= n complex pairs. Both loads precede the
                // store so the first input may also be the output.
                i += unsafe { chunk!(n - i,
                    "vlseg2e64.v v0, ({a})", "vlseg2e64.v v2, ({b})", $conjugate,
                    "vfmul.vv v4, v0, v2", "vfmul.vv v5, v0, v3",
                    "vfnmsac.vv v4, v1, v3", "vfmacc.vv v5, v1, v2",
                    "vsseg2e64.v v4, ({out})";
                    a = in(reg) a.add(2 * i), b = in(reg) b.add(2 * i), out = in(reg) out.add(2 * i),
                ) };
            }
        }
    };
}

complex_product!(complex_mul_into, "");
complex_product!(complex_mul_conj_into, "vfneg.v v3, v3");

pub(super) unsafe fn complex_mul_in_place(
    a: *mut f64,
    b: *const f64,
    n: usize,
) {
    // SAFETY: complex_mul_into supports exactly coincident input and output.
    unsafe { complex_mul_into(a, b, a, n) }
}

pub(super) unsafe fn complex_dot_conj(
    a: *const f64,
    b: *const f64,
    n: usize,
) -> Complex64 {
    let (mut re, mut im) = (0.0_f64, 0.0_f64);
    let mut i = 0;
    while i < n {
        // SAFETY: both inputs span n complex pairs, and i + VL <= n.
        i += unsafe {
            chunk!(n - i,
                "vlseg2e64.v v0, ({a})", "vlseg2e64.v v2, ({b})",
                "vfmul.vv v4, v0, v2", "vfmul.vv v5, v0, v3",
                "vfmacc.vv v4, v1, v3", "vfnmsac.vv v5, v1, v2",
                "vfmv.s.f v6, {re}", "vfmv.s.f v7, {im}",
                "vfredosum.vs v6, v4, v6", "vfredosum.vs v7, v5, v7",
                "vfmv.f.s {re}, v6", "vfmv.f.s {im}, v7";
                a = in(reg) a.add(2 * i), b = in(reg) b.add(2 * i), re = inout(freg) re, im = inout(freg) im,
            )
        };
    }
    Complex64::new(re, im)
}
