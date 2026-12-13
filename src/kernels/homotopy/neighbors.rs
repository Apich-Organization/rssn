//! Conservative one-coordinate projection for endpoint collision queries.
//! The final predicate still uses every coordinate, including low parts.

use super::PATH_GRAIN;
use super::PathEnd;
use crate::kernels::par;

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Query {
    Escalate,
    Retry,
    Suspect,
}

const fn eligible(
    p: &PathEnd,
    query: Query,
) -> bool {
    !p.at_infinity
        && match query {
            | Query::Escalate => !p.extended,
            | Query::Retry | Query::Suspect => p.converged && !p.singular && p.winding == 1,
        }
}

const fn component(
    x: &[(f64, f64)],
    axis: usize,
) -> f64 {
    let z = x[axis / 2];
    if axis.is_multiple_of(2) {
        z.0
    } else {
        z.1
    }
}

/// Use a sorted list instead of materialising all colliding pairs. A dense
/// cluster requires just one witness per point, including in the retry round.
pub(super) fn find(
    ends: &[PathEnd],
    query: Query,
) -> Vec<usize> {
    let mut order: Vec<_> = (0..ends.len())
        .filter(|&i| eligible(&ends[i], query))
        .collect();
    if order.len() < 2 {
        return Vec::new();
    }
    let scales: Vec<_> = ends
        .iter()
        .map(|p| 1.0 + p.x.iter().map(|z| z.0.hypot(z.1)).fold(0.0, f64::max))
        .collect();
    let mut axis = 0;
    let mut span = 0.0;
    let mut finite = true;
    for k in 0..2 * ends[order[0]].x.len() {
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for &i in &order {
            let v = component(&ends[i].x, k);
            finite &= v.is_finite();
            lo = lo.min(v);
            hi = hi.max(v);
        }
        if hi - lo > span {
            axis = k;
            span = hi - lo;
        }
    }
    let project = |i: usize| component(&ends[i].x, axis);
    order.sort_unstable_by(|&i, &j| project(i).total_cmp(&project(j)).then_with(|| i.cmp(&j)));
    let max_scale = order.iter().map(|&i| scales[i]).fold(0.0, f64::max);
    let mut correction = 0.0_f64;
    let mut all_extended = true;
    if query != Query::Escalate {
        for &i in &order {
            let part = component(&ends[i].x_lo, axis);
            finite &= part.is_finite();
            correction = correction.max(part.abs());
            all_extended &= ends[i].extended;
        }
    }
    let largest_tol = match query {
        | Query::Escalate => 1e-3,
        | _ if all_extended => 1e-20,
        | _ => 1e-7,
    };
    // Two rounded differences plus their rounded sum. A factor four
    // dominates all three errors, even with cancellation: all scales >= 1,
    // so the absolute subnormal error is negligible compared with the toll.
    let bound = 4.0 * (largest_tol * max_scale + 2.0 * correction);
    let found = par::map_slice(&order, PATH_GRAIN * 8, |&i| {
        let center = project(i);
        let candidates = if finite && bound.is_finite() {
            let lower = (center - bound).next_down();
            let upper = (center + bound).next_up();
            let left = order.partition_point(|&j| project(j) < lower);
            let right = order.partition_point(|&j| project(j) <= upper);
            &order[left..right]
        } else {
            &order[..]
        };
        candidates.iter().any(|&j| {
            if i == j {
                return false;
            }
            // The original retry loop visited i<j and marked *both* members;
            // the escalation and final suspect tests used the query's scale.
            let first = if query == Query::Retry {
                i.min(j)
            } else {
                i
            };
            let a = &ends[i];
            let b = &ends[j];
            let tol = if query == Query::Escalate {
                1e-3
            } else if a.extended && b.extended {
                1e-20
            } else {
                1e-7
            };
            let threshold = tol * scales[first];
            a.x.iter().zip(&b.x).enumerate().all(|(k, (u, v))| {
                let mut re = u.0 - v.0;
                let mut im = u.1 - v.1;
                if query != Query::Escalate {
                    re += a.x_lo[k].0 - b.x_lo[k].0;
                    im += a.x_lo[k].1 - b.x_lo[k].1;
                }
                re.hypot(im) < threshold
            })
        })
    });
    let mut result: Vec<_> = order
        .into_iter()
        .zip(found)
        .filter_map(|(i, f)| f.then_some(i))
        .collect();
    result.sort_unstable();
    result
}
