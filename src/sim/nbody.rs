//! Barnes-Hut and fast multipole N-body solvers.
//!
//! # Tree and multipole N-body solvers for gravity and Coulomb
//!
//! Long-range interactions with the Gauss-law kernel of the dimension: the
//! field of a source `s_j` at `x_j` on a point `x` is
//! `s_j (x_j - x) / (|x_j - x|^2 + eps^2)^(D/2)`, i.e. `1/r^(D-1)` forces
//! (constant sheets in 1-D, `1/r` in 2-D, `1/r^2` in 3-D).
//!
//! | Solver | Dimensions | Accuracy |
//! |---|---|---|
//! | [`BhTree`] Barnes-Hut (monopole + dipole about the `\|s\|`-weighted centre, so signed Coulomb charges work) | 1, 2, 3 | `O(theta^2)` |
//! | [`direct_field`] | any | exact reference, `O(N^2)` |
//! | [`fmm2d_field`] adaptive fast multipole method (quadtree, dual-tree traversal, M2M/M2L/L2L, order `p`) | 2 | geometric in `p` (about `1e-10` for `p = 24`) |
//! | [`fmm3d_field`] / [`crate::sim::fmm::fmm3d`] adaptive octree FMM (Cartesian Taylor expansions, M2M/M2L/L2L, potential and field) | 3 | geometric in `p` and the acceptance `theta` |
//!
//! Helpers [`gravity_accelerations`] and [`coulomb_forces`] wrap the fields
//! for use with the integrators of [`crate::sim::symplectic`].
//! The FMM algorithms live in [`crate::sim::fmm`]: the far field uses the same Plummer-softened
//! kernel as the near field, and [`crate::sim::fmm::periodic_fmm3d`] provides the periodic 3-D FMM
//! (triclinic cells). Hermite integrators with block time steps, 1PN terms and KS binaries are in
//! [`crate::sim::hermite`]. Limitations: Barnes-Hut and the 2-D FMM are open-boundary only;
//! the periodic FMM softens the far lattice consistently (Plummer form factor).
//!
//! Reuse an output slice across direct solves with [`direct_field_into`]. The direct solver and
//! the Barnes-Hut traversals of [`gravity_accelerations`] and [`coulomb_forces`] evaluate bodies
//! concurrently with results that are independent of thread count.

use crate::kernels::numeric_common::NumericError;
use crate::kernels::numeric_common::scale_product;

const NONE: u32 = u32::MAX;
const MAX_DEPTH: usize = 48;

#[derive(Clone, Debug)]
struct Node<const D: usize> {
    center: [f64; D],
    half: f64,
    s: f64,
    sabs: f64,
    com: [f64; D],
    dip: [f64; D],
    children: [u32; 8],
    bodies: Vec<u32>,
}

/// Barnes-Hut tree (`D <= 3`).
#[derive(Clone, Debug)]
pub struct BhTree<const D: usize> {
    nodes: Vec<Node<D>>,
    pos: Vec<[f64; D]>,
    src: Vec<f64>,
    /// Opening angle.
    pub theta: f64,
    /// Plummer softening.
    pub eps: f64,
}

fn kernel<const D: usize>(
    d: &[f64; D],
    eps: f64,
) -> [f64; D] {
    let r2: f64 = d.iter().map(|x| x * x).sum::<f64>() + eps * eps;
    let inv = r2.powf(-(D as f64) / 2.0);
    let mut o = [0.0; D];
    for a in 0..D {
        o[a] = d[a] * inv;
    }
    o
}

impl<const D: usize> BhTree<D> {
    /// Builds the tree for sources `src` at `pos`.
    ///
    /// # Errors
    /// Fails for `D > 3`, empty input or length mismatch.
    pub fn new(
        pos: &[[f64; D]],
        src: &[f64],
        theta: f64,
        eps: f64,
    ) -> Result<Self, String> {
        if D == 0 || D > 3 {
            return Err("Barnes-Hut supports dimensions 1 to 3".into());
        }
        if pos.is_empty() || pos.len() != src.len() {
            return Err("positions and sources must be non-empty and of equal length".into());
        }
        let mut lo = [f64::INFINITY; D];
        let mut hi = [f64::NEG_INFINITY; D];
        for p in pos {
            for a in 0..D {
                lo[a] = lo[a].min(p[a]);
                hi[a] = hi[a].max(p[a]);
            }
        }
        let mut center = [0.0; D];
        let mut half = 0.0_f64;
        for a in 0..D {
            center[a] = f64::midpoint(lo[a], hi[a]);
            half = half.max(0.5 * (hi[a] - lo[a]));
        }
        half = half * 1.000_001 + 1e-12;
        let root = Node {
            center,
            half,
            s: 0.0,
            sabs: 0.0,
            com: center,
            dip: [0.0; D],
            children: [NONE; 8],
            bodies: Vec::new(),
        };
        let mut t = Self {
            nodes: vec![root],
            pos: pos.to_vec(),
            src: src.to_vec(),
            theta,
            eps,
        };
        for i in 0..pos.len() {
            t.insert(0, i as u32, 0);
        }
        t.moments(0);
        Ok(t)
    }

    fn octant(
        &self,
        node: usize,
        p: &[f64; D],
    ) -> usize {
        let mut o = 0;
        for a in 0..D {
            if p[a] >= self.nodes[node].center[a] {
                o |= 1 << a;
            }
        }
        o
    }

    fn insert(
        &mut self,
        node: usize,
        body: u32,
        depth: usize,
    ) {
        let is_leaf = self.nodes[node].children.iter().all(|&c| c == NONE);
        if is_leaf {
            if self.nodes[node].bodies.is_empty() || depth >= MAX_DEPTH {
                self.nodes[node].bodies.push(body);
                return;
            }
            // split: push the existing bodies down
            let old = std::mem::take(&mut self.nodes[node].bodies);
            for b in old {
                self.insert_child(node, b, depth);
            }
        }
        self.insert_child(node, body, depth);
    }

    fn insert_child(
        &mut self,
        node: usize,
        body: u32,
        depth: usize,
    ) {
        let p = self.pos[body as usize];
        let o = self.octant(node, &p);
        if self.nodes[node].children[o] == NONE {
            let h = self.nodes[node].half * 0.5;
            let mut c = self.nodes[node].center;
            for a in 0..D {
                c[a] += if (o >> a) & 1 == 1 { h } else { -h };
            }
            self.nodes.push(Node {
                center: c,
                half: h,
                s: 0.0,
                sabs: 0.0,
                com: c,
                dip: [0.0; D],
                children: [NONE; 8],
                bodies: Vec::new(),
            });
            let id = (self.nodes.len() - 1) as u32;
            self.nodes[node].children[o] = id;
        }
        let child = self.nodes[node].children[o] as usize;
        self.insert(child, body, depth + 1);
    }

    fn moments(
        &mut self,
        node: usize,
    ) {
        let children = self.nodes[node].children;
        let bodies = self.nodes[node].bodies.clone();
        for &c in &children {
            if c != NONE {
                self.moments(c as usize);
            }
        }
        // gather the contributing point sources: bodies, or child (s, centre) pairs
        let mut s = 0.0;
        let mut sabs = 0.0;
        let mut wc = [0.0; D];
        for &b in &bodies {
            let (sj, p) = (self.src[b as usize], self.pos[b as usize]);
            s += sj;
            sabs += sj.abs();
            for a in 0..D {
                wc[a] += sj.abs() * p[a];
            }
        }
        for &c in &children {
            if c != NONE {
                let ch = &self.nodes[c as usize];
                s += ch.s;
                sabs += ch.sabs;
                for a in 0..D {
                    wc[a] += ch.sabs * ch.com[a];
                }
            }
        }
        let com = if sabs > 0.0 {
            let mut c = [0.0; D];
            for a in 0..D {
                c[a] = wc[a] / sabs;
            }
            c
        } else {
            self.nodes[node].center
        };
        let mut dip = [0.0; D];
        for &b in &bodies {
            let (sj, p) = (self.src[b as usize], self.pos[b as usize]);
            for a in 0..D {
                dip[a] += sj * (p[a] - com[a]);
            }
        }
        for &c in &children {
            if c != NONE {
                let ch = &self.nodes[c as usize];
                for a in 0..D {
                    dip[a] += ch.dip[a] + ch.s * (ch.com[a] - com[a]);
                }
            }
        }
        let n = &mut self.nodes[node];
        n.s = s;
        n.sabs = sabs;
        n.com = com;
        n.dip = dip;
    }

    /// Field `sum_j s_j K(x_j - x)` at `x`, skipping the body `skip` (pass `usize::MAX` for none).
    #[must_use]
    pub fn field(
        &self,
        x: &[f64; D],
        skip: usize,
    ) -> [f64; D] {
        let mut out = [0.0; D];
        let mut stack = crate::kernels::reuse::global_pool().scratch_usize(64);
        stack.push(0);
        while let Some(ni) = stack.pop() {
            let n = &self.nodes[ni];
            let is_leaf = n.children.iter().all(|&c| c == NONE);
            if is_leaf {
                for &b in &n.bodies {
                    if b as usize == skip {
                        continue;
                    }
                    let mut d = [0.0; D];
                    for a in 0..D {
                        d[a] = self.pos[b as usize][a] - x[a];
                    }
                    let k = kernel(&d, self.eps);
                    for a in 0..D {
                        out[a] += self.src[b as usize] * k[a];
                    }
                }
                continue;
            }
            let mut d = [0.0; D];
            for a in 0..D {
                d[a] = n.com[a] - x[a];
            }
            let dist = d.iter().map(|v| v * v).sum::<f64>().sqrt();
            // the target must lie outside the node's bounding box for the expansion to be used
            let mut inside = true;
            for a in 0..D {
                if (x[a] - n.center[a]).abs() > n.half {
                    inside = false;
                }
            }
            if !inside && 2.0 * n.half < self.theta * dist {
                let k = kernel(&d, self.eps);
                let dn = dist.powi(D as i32 + 2);
                let d0 = dist.powi(D as i32);
                for b in 0..D {
                    let mut dp = 0.0;
                    for a in 0..D {
                        let dk = if a == b { 1.0 / d0 } else { 0.0 } - D as f64 * d[a] * d[b] / dn;
                        dp += n.dip[a] * dk;
                    }
                    out[b] += n.s * k[b] + dp;
                }
            } else {
                for &c in &n.children {
                    if c != NONE {
                        stack.push(c as usize);
                    }
                }
            }
        }
        out
    }
}

/// Bodies from which the direct `O(N^2)` field is evaluated in parallel.
const DIRECT_PAR_BODIES: usize = 256;
/// Bodies from which the Barnes-Hut traversals run in parallel.
const TREE_PAR_BODIES: usize = 512;

#[inline]
#[expect(
    clippy::single_call_fn,
    reason = "separate pair arithmetic from the ordered row accumulation"
)]
fn direct_pair<const D: usize>(
    target: &[f64; D],
    point: &[f64; D],
    source: f64,
    eps: f64,
) -> [f64; D] {
    let d = std::array::from_fn(|a| point[a] - target[a]);
    let r2 = d.iter().map(|x| x * x).sum::<f64>() + eps * eps;
    if r2.is_normal() {
        let denominator = match D {
            | 1 => r2.sqrt(),
            | 2 => r2,
            | 3 => r2 * r2.sqrt(),
            | 4 => r2 * r2,
            | _ => r2.powf(D as f64 / 2.0),
        };
        let weight = source / denominator;
        if (D <= 2 || denominator.is_normal()) && (weight.is_normal() || source == 0.0) {
            return d.map(|x| x * weight);
        }
    }
    scaled_direct_pair(target, point, d, source, eps, r2)
}

#[cold]
#[expect(
    clippy::single_call_fn,
    reason = "keep the range fallback out of the direct loop"
)]
fn scaled_direct_pair<const D: usize>(
    target: &[f64; D],
    point: &[f64; D],
    d: [f64; D],
    source: f64,
    eps: f64,
    r2: f64,
) -> [f64; D] {
    if !source.is_finite()
        || !eps.is_finite()
        || target.iter().chain(point).any(|x| !x.is_finite())
        || (eps == 0.0 && d.iter().all(|&x| x == 0.0))
    {
        // Preserve the IEEE result for nonfinite inputs and unsoftened coincidences.
        let inv = r2.powf(-(D as f64) / 2.0);
        return d.map(|x| source * (x * inv));
    }
    if source == 0.0 {
        return [0.0; D];
    }

    // An overflowing displacement can be measured at half scale. Keep the original finite
    // components for the numerator, where tiny offsets can still have a representable effect.
    let wide = d.iter().any(|x| x.is_infinite());
    let offsets: [f64; D] = if wide {
        std::array::from_fn(|a| point[a] * 0.5 - target[a] * 0.5)
    } else {
        d
    };
    let softening = if wide { eps * 0.5 } else { eps };
    let scale = offsets.iter().fold(softening.abs(), |m, x| m.max(x.abs()));
    let norm2 =
        offsets.iter().map(|x| (x / scale).powi(2)).sum::<f64>() + (softening / scale).powi(2);
    let norm = norm2.sqrt() * if wide { 2.0 } else { 1.0 };
    // Two factors per dimension and two numerator factors fit the shared scaler's limit.
    if D <= 127 {
        let radius = [[scale, norm]; D];
        return std::array::from_fn(|a| {
            let (offset, factor) = if d[a].is_finite() {
                (d[a], 1.0)
            } else {
                (offsets[a], 2.0)
            };
            scale_product(offset.abs(), &[source.abs(), factor], radius.as_flattened())
                .unwrap_or(f64::INFINITY)
                .copysign(source.signum() * offset.signum())
        });
    }
    let log_weight = source.abs().ln() - D as f64 * (scale.ln() + norm.ln());
    std::array::from_fn(|a| {
        let (offset, log_factor) = if d[a].is_finite() {
            (d[a], 0.0)
        } else {
            (offsets[a], std::f64::consts::LN_2)
        };
        (log_weight + offset.abs().ln() + log_factor)
            .exp()
            .copysign(source.signum() * offset.signum())
    })
}

fn direct_row<const D: usize>(
    pos: &[[f64; D]],
    src: &[f64],
    eps: f64,
    i: usize,
) -> [f64; D] {
    let mut row = [0.0; D];
    if D == 0 || pos.len() < 2 {
        return row;
    }
    let target = &pos[i];
    for (j, (point, &weight)) in pos.iter().zip(&src[..pos.len()]).enumerate() {
        if i != j {
            let pair = direct_pair(target, point, weight, eps);
            for (total, contribution) in row.iter_mut().zip(pair) {
                *total += contribution;
            }
        }
    }
    row
}

fn write_direct_rows<const D: usize>(
    pos: &[[f64; D]],
    src: &[f64],
    eps: f64,
    out: &mut [[f64; D]],
) {
    if matches!(D, 2 | 3) && pos.len() >= 16 {
        crate::kernels::par::for_chunks_mut(out, 4, DIRECT_PAR_BODIES / 4, |block, rows| {
            let first = 4 * block;
            if rows.len() == 4
                && let Some(values) =
                    crate::kernels::simd::particle::direct_four(pos, src, first, eps)
            {
                rows.copy_from_slice(&values);
            } else {
                for (lane, row) in rows.iter_mut().enumerate() {
                    *row = direct_row(pos, src, eps, first + lane);
                }
            }
        });
    } else {
        crate::kernels::par::for_each_mut(out, DIRECT_PAR_BODIES, |i, row| {
            *row = direct_row(pos, src, eps, i);
        });
    }
}

/// Direct `O(N^2)` field of all sources at every body, excluding its own contribution.
///
/// Use [`direct_field_into`] when the input lengths need to be checked or the output storage
/// is already available. `eps` sets the Plummer softening length by its magnitude. Distinct
/// coincident bodies with zero softening have an undefined pair contribution (`NaN`).
///
/// # Panics
/// Panics in positive dimensions if there are at least two bodies and `src` is shorter than `pos`.
#[must_use]
pub fn direct_field<const D: usize>(
    pos: &[[f64; D]],
    src: &[f64],
    eps: f64,
) -> Vec<[f64; D]> {
    let mut out = vec![[0.0; D]; pos.len()];
    write_direct_rows(pos, src, eps, &mut out);
    out
}

/// Writes the direct `O(N^2)` field to an existing output slice, excluding self interactions.
///
/// `pos`, `src`, and `out` must have the same length. Empty slices succeed. Each output row
/// is overwritten, and source contributions are added in input order inside the row. Softening
/// and coincidence behavior follow [`direct_field`].
///
/// # Errors
/// Returns [`NumericError::ShapeMismatch`] on a length mismatch and leaves `out` unchanged.
///
/// # Examples
/// ```
/// use rssn::sim::nbody::direct_field_into;
///
/// let pos = [[0.0], [2.0]];
/// let mut out = [[0.0]; 2];
/// direct_field_into(&pos, &[1.0, 3.0], 0.0, &mut out)?;
/// assert_eq!(out, [[3.0], [-1.0]]);
/// # Ok::<(), rssn::kernels::numeric_common::NumericError>(())
/// ```
pub fn direct_field_into<const D: usize>(
    pos: &[[f64; D]],
    src: &[f64],
    eps: f64,
    out: &mut [[f64; D]],
) -> Result<(), NumericError> {
    if pos.len() != src.len() || pos.len() != out.len() {
        return Err(NumericError::ShapeMismatch(
            "positions, sources, and output must have equal lengths".into(),
        ));
    }
    write_direct_rows(pos, src, eps, out);
    Ok(())
}

/// Barnes-Hut gravitational accelerations `a_i = G sum_j m_j K(x_j - x_i)`.
///
/// # Errors
/// Propagates tree construction errors.
pub fn gravity_accelerations<const D: usize>(
    pos: &[[f64; D]],
    mass: &[f64],
    g: f64,
    eps: f64,
    theta: f64,
) -> Result<Vec<[f64; D]>, String> {
    let t = BhTree::new(pos, mass, theta, eps)?;
    Ok(crate::kernels::par::map_indexed(
        pos.len(),
        TREE_PAR_BODIES,
        |i| {
            let mut f = t.field(&pos[i], i);
            for c in &mut f {
                *c *= g;
            }
            f
        },
    ))
}

/// Barnes-Hut Coulomb forces `F_i = -k q_i sum_j q_j K(x_j - x_i)` (like charges repel).
///
/// # Errors
/// Propagates tree construction errors.
pub fn coulomb_forces<const D: usize>(
    pos: &[[f64; D]],
    charge: &[f64],
    k: f64,
    eps: f64,
    theta: f64,
) -> Result<Vec<[f64; D]>, String> {
    let t = BhTree::new(pos, charge, theta, eps)?;
    Ok(crate::kernels::par::map_indexed(
        pos.len(),
        TREE_PAR_BODIES,
        |i| {
            let mut f = t.field(&pos[i], i);
            for c in &mut f {
                *c *= -k * charge[i];
            }
            f
        },
    ))
}

// ---------------------------------------------------------------------------
// FMM front ends (the algorithms live in `crate::sim::fmm`)
// ---------------------------------------------------------------------------

/// Field `sum_j s_j (x_j - x_i) / |x_j - x_i|^2` at every point (self excluded) by an
/// adaptive 2-D FMM of order `p` with about `ppb` points per leaf box.
///
/// # Errors
/// Fails for empty input or length mismatch.
pub fn fmm2d_field(
    pos: &[[f64; 2]],
    src: &[f64],
    p: usize,
    ppb: usize,
) -> Result<Vec<[f64; 2]>, String> {
    crate::sim::fmm::fmm2d(
        pos,
        src,
        &crate::sim::fmm::FmmOptions {
            order: p,
            leaf_size: ppb,
            theta: 0.4,
            eps: 0.0,
        },
    )
}

/// Field `sum_j s_j (x_j - x_i) / |x_j - x_i|^3` at every point (self excluded) by the
/// adaptive 3-D FMM of order `p` with about `ppb` points per leaf box.
///
/// # Errors
/// Fails for empty input or length mismatch.
pub fn fmm3d_field(
    pos: &[[f64; 3]],
    src: &[f64],
    p: usize,
    ppb: usize,
) -> Result<Vec<[f64; 3]>, String> {
    let r = crate::sim::fmm::fmm3d(
        pos,
        src,
        &crate::sim::fmm::FmmOptions {
            order: p,
            leaf_size: ppb,
            theta: 0.5,
            eps: 0.0,
        },
    )?;
    Ok(r.field)
}
