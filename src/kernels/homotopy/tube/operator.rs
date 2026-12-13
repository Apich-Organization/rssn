//! Parametric Krawczyk contraction on a moving product of squares.

use super::Cball;
use super::Cx;
use super::Evaluation;
use super::Problem;
use super::TubeStep;
use super::inverse;
use super::model;
use super::model::Jet;
use crate::kernels::ball::CTerm;
use crate::kernels::ball::eval_jacobian_terms;
use crate::kernels::ball::eval_terms;
use crate::kernels::ball::real_terms;

fn offset(r: f64) -> Cball {
    Cball::rectangle((-r, r), (-r, r))
}

const fn width(v: Cball) -> f64 {
    if !v.is_finite() {
        return f64::INFINITY;
    }
    v.re.lo
        .abs()
        .max(v.re.hi.abs())
        .max(v.im.lo.abs())
        .max(v.im.hi.abs())
}

pub(super) fn contains(
    center: &[Cx],
    radii: &[f64],
    enclosed: &[Cball],
) -> bool {
    if center.is_empty() || center.len() != radii.len() || center.len() != enclosed.len() {
        return false;
    }
    center
        .iter()
        .zip(radii)
        .zip(enclosed)
        .all(|((&c, &r), &v)| {
            r.is_finite()
                && v.is_finite()
                && v.re.lo <= v.re.hi
                && v.im.lo <= v.im.hi
                && width(v - Cball::of(c)) < r
        })
}

pub(super) struct System<'a> {
    pub(super) pb: &'a Problem<Cx>,
    terms: Vec<Vec<CTerm>>,
}

impl<'a> System<'a> {
    pub(super) fn new(pb: &'a Problem<Cx>) -> Self {
        Self {
            pb,
            terms: real_terms(&pb.homog),
        }
    }

    fn jacobian(
        &self,
        x: &[Cball],
        t: Cball,
    ) -> Vec<Vec<Cball>> {
        let gamma = Cball::of(self.pb.gamma) * (Cball::one() - t);
        let mut j = eval_jacobian_terms(&self.terms, x);
        for (i, (row, &d)) in j.iter_mut().zip(&self.pb.deg).enumerate() {
            for value in &mut *row {
                *value = *value * t;
            }
            let weight = gamma * Cball::point(f64::from(d), 0.0);
            row[0] = row[0] - weight * x[0].powi(d - 1);
            row[i + 1] = row[i + 1] + weight * x[i + 1].powi(d - 1);
        }
        j.push(self.pb.patch.iter().copied().map(Cball::of).collect());
        j
    }

    fn residual(
        &self,
        x: &[Cball],
        t: Cball,
    ) -> Vec<Cball> {
        let gamma = Cball::of(self.pb.gamma) * (Cball::one() - t);
        let mut h = eval_terms(&self.terms, x);
        for (i, (value, &d)) in h.iter_mut().zip(&self.pb.deg).enumerate() {
            *value = *value * t + gamma * (x[i + 1].powi(d) - x[0].powi(d));
        }
        h.push(
            x.iter()
                .zip(&self.pb.patch)
                .fold(-Cball::one(), |s, (&z, &a)| s + z * Cball::of(a)),
        );
        h
    }
}

/// K = -Y H(P,t) + (I - Y J(X,t)) E, in coordinates relative to P.
fn image(
    y: &[Vec<Cx>],
    defect: &[Cball],
    j: &[Vec<Cball>],
    e: &[Cball],
) -> Vec<Cball> {
    y.iter()
        .enumerate()
        .map(|(i, row)| {
            let mut k = -defect[i];
            for (col, &delta) in e.iter().enumerate() {
                let identity = if i == col {
                    Cball::one()
                } else {
                    Cball::zero()
                };
                let m = row
                    .iter()
                    .zip(j)
                    .fold(identity, |s, (&v, r)| s - Cball::of(v) * r[col]);
                k = k + m * delta;
            }
            k
        })
        .collect()
}

/// Quantities independent of the radius inflation loop.
pub(super) struct Slab {
    y: Vec<Vec<Cx>>,
    defect: Vec<Cball>,
    range: Vec<Cball>,
    time: Cball,
    end_time: Cball,
}

impl Slab {
    pub(super) fn new(
        pb: &Problem<Cx>,
        left: &[Cx],
        step: &TubeStep,
        times: [Cball; 2],
    ) -> Option<Self> {
        if left.len() != pb.n + 1
            || left.len() != step.middle.len()
            || left.len() != step.end.len()
            || !times.iter().all(Cball::is_finite)
        {
            return None;
        }
        let t = Jet::time(times[0], times[1]);
        let x: Vec<_> = left
            .iter()
            .zip(&step.middle)
            .zip(&step.end)
            .map(|((&a, &b), &c)| Jet::interpolate(a, b, c))
            .collect();
        let range: Vec<_> = x.iter().copied().map(Jet::range).collect();
        let time = t.range();
        if !time.is_finite() || !range.iter().all(Cball::is_finite) {
            return None;
        }
        let mut work = Evaluation::new(left.len());
        pb.eval(&step.middle, time.centre(), &mut work);
        let y = inverse(&mut work.hx)?;
        let defect = model::defect(pb, &x, t, &y);
        if !defect.iter().all(Cball::is_finite) {
            return None;
        }
        Some(Self {
            y,
            defect,
            range,
            time,
            end_time: times[1],
        })
    }

    fn required(
        &self,
        system: &System<'_>,
        radii: &[f64],
    ) -> Option<Vec<f64>> {
        if radii.len() != self.range.len() || !radii.iter().all(|&r| r > 0.0 && r.is_finite()) {
            return None;
        }
        let e: Vec<_> = radii.iter().copied().map(offset).collect();
        let x: Vec<_> = self
            .range
            .iter()
            .zip(&e)
            .map(|(&p, &delta)| p + delta)
            .collect();
        if !x.iter().all(Cball::is_finite) {
            return None;
        }
        let j = system.jacobian(&x, self.time);
        image(&self.y, &self.defect, &j, &e)
            .into_iter()
            .map(|v| {
                let r = width(v);
                r.is_finite().then_some(r)
            })
            .collect()
    }

    pub(super) fn verify(
        &self,
        system: &System<'_>,
        step: &TubeStep,
    ) -> Option<Vec<Cball>> {
        let needs = self.required(system, &step.radii)?;
        if !needs.iter().zip(&step.radii).all(|(m, r)| m < r) {
            return None;
        }
        self.exit(system, step)
    }

    /// The proposal is free to choose any positive diagonal weights. Only the
    /// outward-rounded strict inequalities can accept them. When inflation
    /// fails the continuation driver subdivides the parameter interval.
    pub(super) fn inflate(
        &self,
        system: &System<'_>,
        left: &[Cx],
        link: &[Cball],
        step: &mut TubeStep,
    ) -> Option<Vec<Cball>> {
        step.radii = left
            .iter()
            .zip(link)
            .zip(&self.defect)
            .map(|((&c, &v), &z)| {
                let start = width(v - Cball::of(c));
                1.5 * start.max(width(z)).max(f64::EPSILON)
            })
            .collect();
        for _ in 0..16 {
            let needs = self.required(system, &step.radii)?;
            let mut ok = true;
            for (r, needed) in step.radii.iter_mut().zip(needs) {
                if needed >= *r {
                    *r = 1.5 * needed;
                    ok = false;
                }
            }
            if ok && contains(left, &step.radii, link) {
                return self.exit(system, step);
            }
        }
        None
    }

    /// Contract the right slice of the proven tube to simplify the link to
    /// the next slice. Intersections retain its zero by the mean-value form.
    fn exit(
        &self,
        system: &System<'_>,
        step: &TubeStep,
    ) -> Option<Vec<Cball>> {
        let point: Vec<_> = step.end.iter().copied().map(Cball::of).collect();
        let residual = system.residual(&point, self.end_time);
        let defect: Vec<_> = self
            .y
            .iter()
            .map(|row| {
                row.iter()
                    .zip(&residual)
                    .fold(Cball::zero(), |s, (&v, &f)| s + Cball::of(v) * f)
            })
            .collect();
        let mut e: Vec<_> = step.radii.iter().copied().map(offset).collect();
        for _ in 0..12 {
            // After intersection, e need not contain zero. The Jacobian
            // must enclose the entire line from the fixed center to X.
            let x: Vec<_> = point
                .iter()
                .zip(&e)
                .map(|(&p, &delta)| {
                    p + Cball::rectangle(
                        (delta.re.lo.min(0.0), delta.re.hi.max(0.0)),
                        (delta.im.lo.min(0.0), delta.im.hi.max(0.0)),
                    )
                })
                .collect();
            if !x.iter().all(Cball::is_finite) {
                return None;
            }
            let j = system.jacobian(&x, self.end_time);
            let k = image(&self.y, &defect, &j, &e);
            if !k.iter().all(Cball::is_finite) {
                return None;
            }
            let mut changed = false;
            for (old, new) in e.iter_mut().zip(k) {
                let tighter = old.intersect(&new)?;
                changed |= tighter != *old;
                *old = tighter;
            }
            if !changed {
                break;
            }
        }
        point
            .into_iter()
            .zip(e)
            .map(|(p, delta)| {
                let v = p + delta;
                v.is_finite().then_some(v)
            })
            .collect()
    }
}
