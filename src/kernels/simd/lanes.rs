//! Runtime-selected RVV 1.0 FP64 kernels for integration and simulation.
//!
//! The caller probes V before entering these routines. Each chunk reselects VL,
//! including the tail. Stable Rust has no per-function target feature for V so
//! each block enables the assembler extension locally and declares its clobbers.

// Keep the VL setup and operations together. All pointwise loops use m1, and
// v0..v7 are scratch. Rust advances the slices by the actual VL, in elements.
macro_rules! chunk {
    ($remaining:expr, $($op:literal),+; $($args:tt)*) => {{
        let vl: usize;
        std::arch::asm!(
            ".option push", ".option arch, +v",
            "vsetvli {vl}, {remaining}, e64, m1, ta, ma",
            $($op,)+
            ".option pop",
            vl = out(reg) vl, remaining = in(reg) $remaining,
            $($args)*
            out("v0") _, out("v1") _, out("v2") _, out("v3") _,
            out("v4") _, out("v5") _, out("v6") _, out("v7") _,
            options(nostack),
        );
        vl
    }};
}

pub(super) use chunk;

pub(super) unsafe fn add_scaled(
    out: &mut [f64],
    rate: &[f64],
    step: f64,
) {
    let n = out.len().min(rate.len());
    let mut i = 0;
    while i < n {
        // SAFETY: VL <= n-i bounds each load and store. Keep the product unfused.
        i += unsafe {
            chunk!(n-i,
                "vle64.v v0, ({out})", "vle64.v v1, ({rate})",
                "vfmul.vf v1, v1, {step}", "vfadd.vv v0, v0, v1",
                "vse64.v v0, ({out})";
                out = in(reg) out.as_mut_ptr().add(i), rate = in(reg) rate.as_ptr().add(i),
                step = in(freg) step,
            )
        };
    }
}

pub(super) unsafe fn fused_stage(
    out: &mut [f64],
    state: &[f64],
    rate: &[f64],
    step: f64,
) {
    let n = out.len().min(state.len()).min(rate.len());
    let mut i = 0;
    while i < n {
        // SAFETY: all three slices cover i..i+VL.
        i += unsafe {
            chunk!(n-i,
                "vle64.v v0, ({state})", "vle64.v v1, ({rate})",
                "vfmacc.vf v0, {step}, v1", "vse64.v v0, ({out})";
                out = in(reg) out.as_mut_ptr().add(i), state = in(reg) state.as_ptr().add(i),
                rate = in(reg) rate.as_ptr().add(i), step = in(freg) step,
            )
        };
    }
}

pub(super) unsafe fn rk4_finish(
    out: &mut [f64],
    rates: [&[f64]; 4],
    scale: f64,
) {
    let n = rates.iter().fold(out.len(), |n, k| n.min(k.len()));
    let mut i = 0;
    while i < n {
        // SAFETY: the shortest slice limits VL. Preserve both inner FMAs and
        // separate the final multiplication and addition.
        i += unsafe {
            chunk!(n-i,
                "vle64.v v0, ({k1})", "vle64.v v1, ({k2})",
                "vle64.v v2, ({k3})", "vle64.v v3, ({k4})",
                "vle64.v v4, ({out})", "vfmacc.vf v0, {two}, v1",
                "vfmacc.vf v0, {two}, v2", "vfadd.vv v0, v0, v3",
                "vfmul.vf v0, v0, {scale}", "vfadd.vv v4, v4, v0",
                "vse64.v v4, ({out})";
                out = in(reg) out.as_mut_ptr().add(i), k1 = in(reg) rates[0].as_ptr().add(i),
                k2 = in(reg) rates[1].as_ptr().add(i), k3 = in(reg) rates[2].as_ptr().add(i),
                k4 = in(reg) rates[3].as_ptr().add(i), two = in(freg) 2.0_f64,
                scale = in(freg) scale,
            )
        };
    }
}

pub(super) unsafe fn pic_kick(
    v: &mut [f64],
    [field, charge, mass]: [&[f64]; 3],
    dt: f64,
) {
    let n = v.len();
    let mut i = 0;
    while i < n {
        // SAFETY: pic_kick checked all four lengths, VL <= n-i.
        i += unsafe {
            chunk!(n-i,
                "vle64.v v0, ({v})", "vle64.v v1, ({charge})",
                "vle64.v v2, ({mass})", "vle64.v v3, ({field})",
                "vfdiv.vv v1, v1, v2", "vfmul.vv v1, v1, v3",
                "vfmul.vf v1, v1, {dt}", "vfadd.vv v0, v0, v1",
                "vse64.v v0, ({v})";
                v = in(reg) v.as_mut_ptr().add(i), field = in(reg) field.as_ptr().add(i),
                charge = in(reg) charge.as_ptr().add(i), mass = in(reg) mass.as_ptr().add(i),
                dt = in(freg) dt,
            )
        };
    }
}

pub(super) unsafe fn drift(
    position: &mut [f64],
    unwrapped: &mut [f64],
    velocity: &[f64],
    dt: f64,
) {
    let n = position.len();
    let mut i = 0;
    while i < n {
        // SAFETY: drift checked matching lengths, both writes are disjoint.
        i += unsafe {
            chunk!(n-i,
                "vle64.v v0, ({x})", "vle64.v v1, ({xu})", "vle64.v v2, ({v})",
                "vfmul.vf v2, v2, {dt}", "vfadd.vv v0, v0, v2", "vfadd.vv v1, v1, v2",
                "vse64.v v0, ({x})", "vse64.v v1, ({xu})";
                x = in(reg) position.as_mut_ptr().add(i), xu = in(reg) unwrapped.as_mut_ptr().add(i),
                v = in(reg) velocity.as_ptr().add(i), dt = in(freg) dt,
            )
        };
    }
}

pub(super) unsafe fn wave_row_1d(
    out: &mut [f64],
    past: &[f64],
    current: &[f64],
    [dx2, cdt2]: [f64; 2],
) {
    let n = out
        .len()
        .min(past.len())
        .min(current.len().saturating_sub(2));
    let mut i = 0;
    while i < n {
        // SAFETY: n reserves two extra current elements for the right neighbor.
        i += unsafe {
            chunk!(n-i,
                "vle64.v v0, ({left})", "vle64.v v1, ({here})", "vle64.v v2, ({right})",
                "vle64.v v3, ({past})", "vfnmsac.vf v0, {two}, v1", "vfadd.vv v0, v0, v2",
                "vfdiv.vf v0, v0, {dx2}", "vfmsac.vf v3, {two}, v1",
                "vfmacc.vf v3, {cdt2}, v0", "vse64.v v3, ({out})";
                out = in(reg) out.as_mut_ptr().add(i), past = in(reg) past.as_ptr().add(i),
                left = in(reg) current.as_ptr().add(i), here = in(reg) current.as_ptr().add(i+1),
                right = in(reg) current.as_ptr().add(i+2), two = in(freg) 2.0_f64,
                dx2 = in(freg) dx2, cdt2 = in(freg) cdt2,
            )
        };
    }
}

/// Heat and wave updates share the same second differences.
///
/// Heat starts from `u`, wave starts from `2*u - past`, and only 3D uses z.
///
/// # Safety
/// Requires RVV 1.0 and equal-length rows, including the output.
pub unsafe fn stencil<const WAVE: bool, const VOLUME: bool>(
    rows: [&[f64]; 5],
    out: &mut [f64],
    c: [f64; 3],
) {
    let [center, above, below, back, front] = rows;
    let end = center.len().saturating_sub(1);
    let mut i = 1;
    while i < end {
        // SAFETY: callers supply equal-length rows. i >= 1 and i+VL <= width-1
        // reserve both edges. Only wave reads the previous output.
        i += unsafe {
            chunk!(end-i,
                "vle64.v v0, ({here})", "vle64.v v1, ({right})", "vle64.v v2, ({left})",
                "vle64.v v3, ({below})", "vle64.v v4, ({above})",
                "vfnmsac.vf v1, {two}, v0", "vfadd.vv v1, v1, v2",
                "vfnmsac.vf v3, {two}, v0", "vfadd.vv v3, v3, v4",
                "vfmul.vf v1, v1, {cx}", "vfmul.vf v3, v3, {cy}",
                ".if {wave}", "vle64.v v5, ({out})", "vfmsac.vf v5, {two}, v0",
                ".else", "vmv.v.v v5, v0", ".endif",
                "vfadd.vv v5, v5, v1", "vfadd.vv v5, v5, v3",
                ".if {volume}", "vle64.v v6, ({front})", "vle64.v v7, ({back})",
                "vfnmsac.vf v6, {two}, v0", "vfadd.vv v6, v6, v7",
                "vfmul.vf v6, v6, {cz}", "vfadd.vv v5, v5, v6", ".endif",
                "vse64.v v5, ({out})";
                out = in(reg) out.as_mut_ptr().add(i), here = in(reg) center.as_ptr().add(i),
                left = in(reg) center.as_ptr().add(i-1), right = in(reg) center.as_ptr().add(i+1),
                above = in(reg) above.as_ptr().add(i), below = in(reg) below.as_ptr().add(i),
                front = in(reg) front.as_ptr().add(i), back = in(reg) back.as_ptr().add(i),
                two = in(freg) 2.0_f64, cx = in(freg) c[0], cy = in(freg) c[1], cz = in(freg) c[2],
                wave = const WAVE as u8, volume = const VOLUME as u8,
            )
        };
    }
}

/// Combines stages in tableau order.
///
/// # Safety
/// Requires RVV 1.0 and all inputs must cover the output length.
pub unsafe fn combine<const N: usize>(
    out: &mut [f64],
    base: Option<&[f64]>,
    [scale, zero]: [f64; 2],
    terms: [(&[f64], f64); N],
) {
    #[repr(C)]
    struct Term {
        rate: *const f64,
        weight: f64,
    }
    let table = terms.map(|(rate, weight)| {
        Term {
            rate: rate.as_ptr(),
            weight,
        }
    });
    let mut i = 0;
    while i < out.len() {
        // SAFETY: the caller checked lengths. Each table entry consists of an
        // RV64 pointer and an f64. The loop walks exactly N entries in order.
        i += unsafe {
            chunk!(out.len()-i,
                "vfmv.v.f v0, {zero}", "beqz {n}, 3f",
                "2:", "ld {p}, 0({table})", "fld ft0, 8({table})", "add {p}, {p}, {offset}",
                "vle64.v v1, ({p})", "vfmul.vf v1, v1, ft0", "vfadd.vv v0, v0, v1",
                "addi {table}, {table}, 16", "addi {n}, {n}, -1", "bnez {n}, 2b",
                "3:", "vfmul.vf v0, v0, {scale}", "beqz {base}, 4f",
                "vle64.v v2, ({base})", "vfadd.vv v0, v2, v0",
                "4:", "vse64.v v0, ({out})";
                out = in(reg) out.as_mut_ptr().add(i), table = inout(reg) table.as_ptr()=>_,
                n = inout(reg) N=>_, offset = in(reg) i*8, p = out(reg) _,
                base = in(reg) base.map_or(std::ptr::null(), |y| y.as_ptr().add(i)),
                zero = in(freg) zero, scale = in(freg) scale, out("ft0") _,
            )
        };
    }
}

// V guarantees VLEN >= 128. LMUL=2 therefore accommodates all four targets,
// while the source loop remains strictly sequential. Segment loads transpose
// the four 2D/3D points into axes. v2/4/6 hold targets, v8/10/12 hold sums.
pub(super) unsafe fn direct_four<const D: usize>(
    pos: &[[f64; D]],
    src: &[f64],
    first: usize,
    eps: f64,
) -> Option<[[f64; D]; 4]> {
    if !matches!(D, 2 | 3) {
        return None;
    }
    let targets = pos.get(first..)?.get(..4)?;
    let src = src.get(..pos.len())?;
    let mut result = [[0.0; D]; 4];
    let bad: isize;
    // SAFETY: the checks above bound all segment loads, stores and scalar
    // loads. A non-normal denominator or nonzero-source weight returns None
    // so the caller can use its range-preserving pair kernel.
    unsafe {
        std::arch::asm!(
            ".option push", ".option arch, +v",
            "vsetivli zero, 4, e64, m2, ta, ma",
            ".if {dim} == 3", "vlseg3e64.v v2, ({targets})",
            ".else", "vlseg2e64.v v2, ({targets})", ".endif",
            "vmv.v.i v8, 0", "vmv.v.i v10, 0", "vmv.v.i v12, 0", "vid.v v14",
            "2:",
            "fld ft0, 0({p})", "vfrsub.vf v16, v2, ft0",
            "fld ft0, 8({p})", "vfrsub.vf v18, v4, ft0",
            "vfmul.vv v22, v16, v16", "vfmul.vv v24, v18, v18", "vfadd.vv v22, v22, v24",
            ".if {dim} == 3", "fld ft0, 16({p})", "vfrsub.vf v20, v6, ft0",
            "vfmul.vv v24, v20, v20", "vfadd.vv v22, v22, v24", ".endif",
            "vfadd.vf v22, v22, {soft}",
            // Substitute 1 on the diagonal, including when eps == 0.
            "vmseq.vx v0, v14, {lane}", "vfmerge.vfm v22, v22, {one}, v0",
            ".if {dim} == 3", "vfsqrt.v v24, v22", "vfmul.vv v22, v22, v24", ".endif",
            "fld ft0, 0({src})", "vfrdiv.vf v24, v22, ft0",
            // vfclass bits 1 and 6 are negative and positive normals.
            "vfclass.v v26, v22", "vand.vx v26, v26, {normal}", "vmseq.vi v0, v26, 0",
            "feq.d {bad}, ft0, {zero}", "bnez {bad}, 3f",
            "vfclass.v v26, v24", "vand.vx v26, v26, {normal}", "vmseq.vi v1, v26, 0",
            "vmor.mm v0, v0, v1", "3:", "vfirst.m {bad}, v0", "bgez {bad}, 4f",
            "vfmul.vv v16, v16, v24", "vfadd.vv v8, v8, v16",
            "vfmul.vv v18, v18, v24", "vfadd.vv v10, v10, v18",
            ".if {dim} == 3", "vfmul.vv v20, v20, v24", "vfadd.vv v12, v12, v20", ".endif",
            "addi {p}, {p}, {stride}", "addi {src}, {src}, 8", "addi {lane}, {lane}, 1",
            "addi {n}, {n}, -1", "bnez {n}, 2b",
            ".if {dim} == 3", "vsseg3e64.v v8, ({out})",
            ".else", "vsseg2e64.v v8, ({out})", ".endif",
            "4:", ".option pop",
            dim = const D, stride = const D*8, normal = in(reg) 66usize,
            targets = in(reg) targets.as_ptr(), out = in(reg) result.as_mut_ptr(),
            p = inout(reg) pos.as_ptr()=>_, src = inout(reg) src.as_ptr()=>_,
            n = inout(reg) pos.len()=>_, lane = inout(reg) first.wrapping_neg()=>_,
            soft = in(freg) eps*eps, one = in(freg) 1.0_f64, zero = in(freg) 0.0_f64,
            bad = out(reg) bad, out("ft0") _,
            out("v0") _, out("v1") _, out("v2") _, out("v3") _,
            out("v4") _, out("v5") _, out("v6") _, out("v7") _,
            out("v8") _, out("v9") _, out("v10") _, out("v11") _,
            out("v12") _, out("v13") _, out("v14") _, out("v15") _,
            out("v16") _, out("v17") _, out("v18") _, out("v19") _,
            out("v20") _, out("v21") _, out("v22") _, out("v23") _,
            out("v24") _, out("v25") _, out("v26") _, out("v27") _,
            options(nostack),
        );
    }
    (bad < 0).then_some(result)
}
