//! Forward instruction linearization and reverse accumulation.
//!
//! Errors travel as register values until a selected output requests one.
//! In particular an inactive arm of Select may be undefined or opaque.

mod linearization;
pub use linearization::Linearization;

use super::super::Inst;
use super::super::Reg;
use super::super::bit;
use super::super::compare_f64;
use super::super::gather_slot;
use super::super::with_operands;
use super::Jet;
use super::Tape;
use super::TaylorError;
use super::TaylorFault;
use super::TaylorPlan;
use super::TaylorVjp;
use super::algebra::add_to;
use super::algebra::scaled;

type Checked<T> = Result<T, (usize, TaylorFault)>;

enum Slope {
    Scalar(f64),
    Series(Jet),
}

impl From<Jet> for Slope {
    fn from(values: Jet) -> Self {
        Self::Series(values)
    }
}

impl From<f64> for Slope {
    fn from(value: f64) -> Self {
        Self::Scalar(value)
    }
}

struct Record {
    value: Jet,
    input: Option<usize>,
    varies: bool,
    edges: Vec<(Reg, Slope)>,
}

impl Record {
    const fn new(value: Jet) -> Self {
        Self {
            value,
            input: None,
            varies: false,
            edges: Vec::new(),
        }
    }

    const fn active(&self) -> bool {
        self.input.is_some() || self.varies
    }

    fn finite(&self) -> bool {
        self.value.iter().all(|v| v.is_finite())
            && self.edges.iter().all(|(_, d)| {
                match d {
                    | Slope::Series(jet) => jet.iter().all(|v| v.is_finite()),
                    | Slope::Scalar(x) => x.is_finite(),
                }
            })
    }

    fn edge<S: Into<Slope>>(
        &mut self,
        reverse: bool,
        parent: Reg,
        source: &Self,
        slope: impl FnOnce() -> S,
    ) {
        if source.active() {
            self.varies = true;
            if reverse {
                self.edges.push((parent, slope().into()));
            }
        }
    }
}

struct Forward<'a> {
    reverse: bool,
    plan: &'a TaylorPlan,
    inputs: &'a [f64],
    params: &'a [f64],
    records: Vec<Checked<Record>>,
}

impl Forward<'_> {
    fn get(
        &self,
        reg: Reg,
    ) -> Checked<&Record> {
        self.records[reg as usize].as_ref().map_err(|&e| e)
    }

    fn load(
        &self,
        slot: usize,
    ) -> Record {
        let n = self.plan.width();
        let mut r = Record::new(self.inputs[slot * n..(slot + 1) * n].to_vec());
        r.input = Some(slot);
        r
    }

    fn integer(
        &self,
        reg: Reg,
        power: i32,
    ) -> Checked<Record> {
        let p = self.plan;
        let x = self.get(reg)?;
        let n = i64::from(power);
        let seed = super::super::int_pow(x.value[0], power);
        if !x.active() {
            return Ok(Record::new(p.constant(seed)));
        }
        let mut r = Record::new(p.integer(&x.value, n));
        r.value[0] = seed;
        if n != 0 {
            r.edge(self.reverse, reg, x, || {
                scaled(p.integer(&x.value, n - 1), f64::from(power))
            });
        }
        Ok(r)
    }

    fn binary(
        &self,
        inst: Inst,
        a: Reg,
        b: Reg,
    ) -> Checked<Record> {
        let p = self.plan;
        let left = self.get(a)?;
        let right = self.get(b)?;
        let x = &left.value;
        let y = &right.value;
        let domain = (self.records.len(), TaylorFault::Domain);
        if !left.active() && !right.active() {
            return Ok(Record::new(
                p.constant(super::super::apply(&inst, &[x[0], y[0]])),
            ));
        }
        let mut r = match inst {
            | Inst::Add(..) | Inst::Sub(..) => {
                let sign = if matches!(inst, Inst::Add(..)) {
                    1.0
                } else {
                    -1.0
                };
                let mut z = x.clone();
                add_to(&mut z, y, sign);
                let mut r = Record::new(z);
                r.edge(self.reverse, a, left, || 1.0);
                r.edge(self.reverse, b, right, || sign);
                r
            },
            | Inst::Mul(..) => {
                let z = if !right.active() {
                    scaled(x.clone(), y[0])
                } else if !left.active() {
                    scaled(y.clone(), x[0])
                } else {
                    p.mul(x, y)
                };
                let mut r = Record::new(z);
                r.edge(self.reverse, a, left, || {
                    if right.active() {
                        Slope::Series(y.clone())
                    } else {
                        Slope::Scalar(y[0])
                    }
                });
                r.edge(self.reverse, b, right, || {
                    if left.active() {
                        Slope::Series(x.clone())
                    } else {
                        Slope::Scalar(x[0])
                    }
                });
                r
            },
            | Inst::Div(..) => {
                if y[0] == 0.0 {
                    return Err(domain);
                }
                let z = p.div(x, y);
                let mut r = Record::new(Vec::new());
                r.edge(self.reverse, a, left, || p.reciprocal(y));
                r.edge(self.reverse, b, right, || scaled(p.div(&z, y), -1.0));
                r.value = z;
                r
            },
            | Inst::PowF(..) => {
                if !right.active()
                    && y[0].fract() == 0.0
                    && y[0] >= f64::from(i32::MIN)
                    && y[0] <= f64::from(i32::MAX)
                {
                    let mut r = self.integer(a, y[0] as i32)?;
                    r.value[0] = x[0].powf(y[0]);
                    return Ok(r);
                }
                if x[0] <= 0.0 {
                    if !left.active() && x[0] == 0.0 && y[0] > 0.0 {
                        return Ok(Record::new(p.constant(0.0)));
                    }
                    return Err(domain);
                }
                let log = p.primitive(x[0].ln(), &p.reciprocal(x), x);
                let z = p.exponential(x[0].powf(y[0]), &p.mul(y, &log));
                let mut r = Record::new(Vec::new());
                r.edge(self.reverse, a, left, || p.mul(y, &p.div(&z, x)));
                r.edge(self.reverse, b, right, || p.mul(&z, &log));
                r.value = z;
                r
            },
            | Inst::Atan2(..) => {
                // Here the argument order is atan2(x,y). Rescale first to
                // avoid squaring a very large or very small radius.
                let radius = x[0].abs().max(y[0].abs());
                if radius == 0.0 || (x[0] == 0.0 && y[0] < 0.0 && left.active()) {
                    return Err(domain);
                }
                let u: Jet = x.iter().map(|t| t / radius).collect();
                let v: Jet = y.iter().map(|t| t / radius).collect();
                let mut d = p.mul(&u, &u);
                add_to(&mut d, &p.mul(&v, &v), 1.0);
                let dx: Jet = p.div(&v, &d).into_iter().map(|z| z / radius).collect();
                let dy: Jet = p.div(&u, &d).into_iter().map(|z| -z / radius).collect();
                let mut z = p.primitive(x[0].atan2(y[0]), &dx, x);
                add_to(&mut z, &p.primitive(0.0, &dy, y), 1.0);
                let mut r = Record::new(z);
                r.edge(self.reverse, a, left, || dx);
                r.edge(self.reverse, b, right, || dy);
                r
            },
            | Inst::Cmp(c, ..) => {
                if a != b
                    && (left.active() || right.active())
                    && x[0].partial_cmp(&y[0]) == Some(std::cmp::Ordering::Equal)
                {
                    return Err(domain);
                }
                Record::new(p.constant(bit(compare_f64(x[0], c, y[0]))))
            },
            | _ => unreachable!("only binary instructions enter binary"),
        };
        // A signed zero can affect subsequent atan2 and branch decisions.
        // Match the scalar evaluator even when convolution starts with +0.
        if matches!(inst, Inst::Mul(..) | Inst::Add(..) | Inst::Sub(..)) {
            r.value[0] = super::super::apply(&inst, &[x[0], y[0]]);
        }
        Ok(r)
    }

    fn eval(
        &self,
        inst: Inst,
    ) -> Checked<Record> {
        let p = self.plan;
        let at = self.records.len();
        let domain = (at, TaylorFault::Domain);
        let record = match inst {
            | Inst::Const(c) => Record::new(p.constant(c)),
            | Inst::Input(i) => self.load(i as usize),
            | Inst::Param(i) => Record::new(p.constant(self.params[i as usize])),
            | Inst::Gather(base, reg) => {
                let index = self.get(reg)?;
                let offset = index.value[0];
                if index.active() && offset != 0.0 && offset.fract() == 0.0 {
                    return Err(domain);
                }
                let slot = gather_slot(base, offset, self.inputs.len() / p.width())
                    .ok_or((at, TaylorFault::Gather))?;
                self.load(slot)
            },
            | Inst::Neg(a) => {
                let x = self.get(a)?;
                let mut r = Record::new(scaled(x.value.clone(), -1.0));
                r.edge(self.reverse, a, x, || -1.0);
                r
            },
            | Inst::PowI(a, n) => self.integer(a, n)?,
            | Inst::Unary(f, a) => {
                let x = self.get(a)?;
                if x.active() {
                    let (z, d) = p.unary(f, &x.value).ok_or(domain)?;
                    let mut r = Record::new(z);
                    if !matches!(f, super::Intrinsic::Floor | super::Intrinsic::Ceil) {
                        r.edge(self.reverse, a, x, || d);
                    }
                    r
                } else {
                    Record::new(p.constant(f.apply(x.value[0])))
                }
            },
            | Inst::Select(c, a, b) => {
                let test = self.get(c)?;
                if a != b && test.active() && test.value[0] == 0.0 {
                    return Err(domain);
                }
                let branch = if test.value[0] == 0.0 { b } else { a };
                let x = self.get(branch)?;
                let mut r = Record::new(x.value.clone());
                r.edge(self.reverse, branch, x, || 1.0);
                r
            },
            | Inst::Call(..) | Inst::Extern1(..) | Inst::Extern2(..) => {
                return Err((at, TaylorFault::Opaque));
            },
            | Inst::Add(a, b)
            | Inst::Sub(a, b)
            | Inst::Mul(a, b)
            | Inst::Div(a, b)
            | Inst::PowF(a, b)
            | Inst::Atan2(a, b)
            | Inst::Cmp(_, a, b) => self.binary(inst, a, b)?,
        };
        record
            .finite()
            .then_some(record)
            .ok_or((at, TaylorFault::NonFinite))
    }
}

fn tick(index: usize) -> Result<(), TaylorError> {
    if index.is_multiple_of(256) {
        crate::cancellation::checkpoint().map_err(|_| TaylorError::Cancelled)?;
    }
    Ok(())
}

impl Tape {
    // Compute last uses on the union of output slices. Inputs to a
    // skipped instruction are not live solely on its account. Reverse
    // edges own their factors, so primal blocks die on the last read.
    fn taylor_forward<'a>(
        &self,
        plan: &'a TaylorPlan,
        inputs: &'a [f64],
        params: &'a [f64],
        reverse: bool,
    ) -> Result<Forward<'a>, TaylorError> {
        if self.inputs.checked_mul(plan.width()) != Some(inputs.len())
            || self.params != params.len()
        {
            return Err(TaylorError::Shape);
        }
        self.validate().map_err(TaylorError::InvalidTape)?;
        if !inputs.iter().chain(params).all(|x| x.is_finite()) {
            return Err(TaylorError::NonFinite);
        }
        let mut last = vec![None; self.insts.len()];
        for &reg in &self.outputs {
            last[reg as usize] = Some(self.insts.len());
        }
        for (i, inst) in self.insts.iter().enumerate().rev() {
            if last[i].is_some() {
                with_operands(inst, &self.args, |regs| {
                    for &reg in regs {
                        last[reg as usize].get_or_insert(i);
                    }
                });
            }
        }
        let mut pass = Forward {
            plan,
            inputs,
            params,
            reverse,
            records: Vec::with_capacity(self.insts.len()),
        };
        for (i, &inst) in self.insts.iter().enumerate() {
            tick(i)?;
            if last[i].is_none() {
                pass.records.push(Ok(Record::new(Vec::new())));
                continue;
            }
            let record = pass.eval(inst);
            pass.records.push(record);
            with_operands(&inst, &self.args, |regs| {
                for &reg in regs {
                    let k = reg as usize;
                    if last[k] == Some(i)
                        && let Ok(parent) = &mut pass.records[k]
                    {
                        parent.value = Vec::new();
                    }
                }
            });
        }
        Ok(pass)
    }

    /// Evaluate multivariate Taylor blocks without the reverse sweep.
    /// Uses the same layout and branch rules as [`Tape::taylor_vjp`].
    /// Only live primal blocks are kept, with no saved local Jacobians.
    ///
    /// # Errors
    /// Reports invalid SSA, input shape, seed, selected expression or cancellation.
    pub fn taylor_values(
        &self,
        plan: &TaylorPlan,
        inputs: &[f64],
        params: &[f64],
    ) -> Result<Vec<f64>, TaylorError> {
        let pass = self.taylor_forward(plan, inputs, params, false)?;
        let mut outputs = plan.blocks(self.outputs.len())?;
        for (&reg, out) in self
            .outputs
            .iter()
            .zip(outputs.chunks_exact_mut(plan.width()))
        {
            let r = pass
                .get(reg)
                .map_err(|(i, f)| TaylorError::Register(i, f))?;
            out.copy_from_slice(&r.value);
        }
        Ok(outputs)
    }

    /// Evaluate F(X) and J(X)ᵀ W over a [`TaylorPlan`]. Both `inputs`
    /// and `weights` use contiguous coefficient blocks, including the
    /// constant term. Parameters are ordinary fixed scalars. Repeated
    /// outputs and repeated or gathered inputs accumulate contributions.
    ///
    /// The smooth branch must be locally stable. Ties in input-dependent
    /// comparisons, active integer rounding boundaries and possible
    /// changes of branch are rejected conservatively. Unselected arms
    /// may be invalid. Opaque callbacks are never executed. Every output
    /// is requested, including those with zero cotangent.
    ///
    /// # Errors
    /// Returns [`TaylorError`] for invalid SSA, mismatched dimensions,
    /// nonfinite data, unsupported selected operations or cancellation.
    pub fn taylor_vjp(
        &self,
        plan: &TaylorPlan,
        inputs: &[f64],
        params: &[f64],
        weights: &[f64],
    ) -> Result<TaylorVjp, TaylorError> {
        let n = plan.width();
        if self.outputs.len().checked_mul(n) != Some(weights.len()) {
            return Err(TaylorError::Shape);
        }
        if !weights.iter().all(|x| x.is_finite()) {
            return Err(TaylorError::NonFinite);
        }
        let pass = self.taylor_forward(plan, inputs, params, true)?;
        let mut outputs = plan.blocks(self.outputs.len())?;
        let mut gradient = plan.blocks(self.inputs)?;
        let mut bars: Vec<Option<Jet>> = vec![None; self.insts.len()];
        for ((&reg, out), w) in self
            .outputs
            .iter()
            .zip(outputs.chunks_exact_mut(n))
            .zip(weights.chunks_exact(n))
        {
            let r = pass
                .get(reg)
                .map_err(|(i, f)| TaylorError::Register(i, f))?;
            out.copy_from_slice(&r.value);
            if r.active() {
                add_to(
                    bars[reg as usize].get_or_insert_with(|| plan.constant(0.0)),
                    w,
                    1.0,
                );
            }
        }
        for (i, record) in pass.records.into_iter().enumerate().rev() {
            tick(i)?;
            let Some(bar) = bars[i].take() else { continue };
            let r = record.map_err(|(j, f)| TaylorError::Register(j, f))?;
            if !bar.iter().all(|x| x.is_finite()) {
                return Err(TaylorError::Register(i, TaylorFault::NonFinite));
            }
            if let Some(slot) = r.input {
                add_to(&mut gradient[slot * n..(slot + 1) * n], &bar, 1.0);
            }
            for (reg, slope) in r.edges {
                let target = bars[reg as usize].get_or_insert_with(|| plan.constant(0.0));
                match slope {
                    | Slope::Scalar(scale) => add_to(target, &bar, scale),
                    | Slope::Series(jet) => add_to(target, &plan.mul(&bar, &jet), 1.0),
                }
            }
        }
        if !gradient.iter().all(|x| x.is_finite()) {
            return Err(TaylorError::NonFinite);
        }
        Ok(TaylorVjp { outputs, gradient })
    }
}
