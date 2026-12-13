//! Replay binary64 preconditions against the emitted control flow.
//!
//! The interpreter uses abstract values for defined LIR operations and
//! follows every feasible edge. A cycle cut starts a new proof segment with
//! unrestricted registers. Consequently neither frontend facts nor any
//! facts from a previous loop iteration enter the trusted check.

use std::collections::BTreeMap;
use std::collections::BTreeSet;
use std::sync::Arc;

use crate::backend::Intrinsic;
use crate::backend::tape::Cmp;
use crate::deduction::FloatClassTest;
use crate::deduction::FloatClasses;
use crate::deduction::Operand;
use crate::deduction::Relation;

use super::Block;
use super::BlockId;
use super::FuncId;
use super::Function;
use super::Inst;
use super::Module;
use super::Reg;
use super::Term;
use super::Ty;

/// A precondition required just before the instruction writing `result`.
/// The class set concerns the exact binary64 value of `argument` there.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct FloatRequirement {
    /// Register written by the instruction requiring this invariant.
    pub result: Reg,
    /// Floating-point subject of the invariant.
    pub argument: Reg,
    /// All classes for which the specialized instruction is valid.
    pub allowed: FloatClasses,
}

/// Proposed class bound on every successful return of a single-result
/// binary64 function in the same LIR module.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct FloatReturn {
    /// Function whose ordinary return must satisfy this bound.
    pub function: FuncId,
    /// Possible classes of its result.
    pub allowed: FloatClasses,
}

const MAX_REGISTERS: usize = 4096;
const MAX_BLOCKS: usize = 1024;
const MAX_PENDING_PATHS: usize = 256;
const MAX_WORK: usize = 65_536;

impl Module {
    /// Independently verify the stated invariants over the actual machine
    /// control flow. Unsupported or excessive reasoning leaves the caller
    /// without evidence and it can retain its original runtime checks.
    #[must_use]
    pub fn check_float_requirements(
        &self,
        function: FuncId,
        requirements: &[FloatRequirement],
    ) -> bool {
        self.check_float_contracts(&[(function, requirements)], &[])
    }

    /// Replay use-site invariants and return summaries over one module.
    /// Calls may use a summary only when every normal return of that
    /// function is checked in this same replay. For recursive calls, the
    /// resulting proof is by induction on the depth of a returning trace.
    #[must_use]
    pub fn check_float_contracts(
        &self,
        requirements: &[(FuncId, &[FloatRequirement])],
        returns: &[FloatReturn],
    ) -> bool {
        if returns.is_empty() && requirements.iter().all(|(_, checks)| checks.is_empty()) {
            return true;
        }
        if requirements.len() > MAX_BLOCKS || returns.len() > MAX_BLOCKS || self.verify().is_err() {
            return false;
        }
        let mut allowed = BTreeMap::new();
        for claim in returns {
            let Some(function) = self.functions.get(claim.function.0 as usize) else {
                return false;
            };
            if function.results.as_slice() != [Ty::F64]
                || claim.allowed.is_empty()
                || allowed.insert(claim.function, claim.allowed).is_some()
            {
                return false;
            }
        }
        let mut by_function = BTreeMap::new();
        for &(function, checks) in requirements {
            if by_function.insert(function, checks).is_some() {
                return false;
            }
        }
        for &function in allowed.keys() {
            by_function.entry(function).or_insert(&[]);
        }
        by_function.into_iter().all(|(id, checks)| {
            let Some(function) = self.functions.get(id.0 as usize) else {
                return false;
            };
            function.regs.len() <= MAX_REGISTERS
                && function.blocks.len() <= MAX_BLOCKS
                && Search::new(function, checks, &allowed, allowed.get(&id).copied())
                    .and_then(Search::check)
                    .is_some()
        })
    }
}

/// Float aliases name a value, never a mutable register. A write creates a
/// new subject, so a saved Boolean cannot constrain a later value of a reg.
#[derive(Clone, Copy)]
enum Float {
    Literal(f64),
    Tracked(usize),
    Magnitude(usize),
}

#[derive(Clone)]
enum Value {
    Unknown,
    Float(Float),
    Bool(Arc<Test>, usize),
}

enum Test {
    Constant(bool),
    Classes(usize, [FloatClasses; 2]),
    Not(Value),
    Both(Value, Value, bool),
}

impl Value {
    fn test(test: Test) -> Self {
        let depth = |value: &Self| {
            match value {
                | Self::Bool(_, depth) => *depth,
                | _ => 0,
            }
        };
        let height = match &test {
            | Test::Constant(_) | Test::Classes(..) => 1,
            | Test::Not(value) => 1 + depth(value),
            | Test::Both(a, b, _) => 1 + depth(a).max(depth(b)),
        };
        if height > 96 {
            Self::Unknown
        } else {
            Self::Bool(Arc::new(test), height)
        }
    }
}

#[derive(Clone)]
struct State {
    registers: Vec<Value>,
    classes: Vec<FloatClasses>,
}

impl State {
    fn unrestricted(types: &[Ty]) -> Self {
        let mut state = Self {
            registers: Vec::with_capacity(types.len()),
            classes: Vec::new(),
        };
        for &ty in types {
            let value = state.unknown(ty);
            state.registers.push(value);
        }
        state
    }

    fn get(
        &self,
        register: Reg,
    ) -> Value {
        self.registers[register.0 as usize].clone()
    }

    fn unknown(
        &mut self,
        ty: Ty,
    ) -> Value {
        if ty == Ty::F64 {
            self.float_in(FloatClasses::ANY)
        } else {
            Value::Unknown
        }
    }

    fn float_in(
        &mut self,
        classes: FloatClasses,
    ) -> Value {
        let id = self.classes.len();
        self.classes.push(classes);
        Value::Float(Float::Tracked(id))
    }

    fn possible_float(
        &self,
        register: Reg,
    ) -> FloatClasses {
        match self.registers[register.0 as usize] {
            | Value::Float(Float::Literal(literal)) => FloatClasses::literal(literal),
            | Value::Float(Float::Tracked(id)) => self.classes[id],
            | Value::Float(Float::Magnitude(id)) => {
                let source = self.classes[id];
                let nonnegative_or_nan = FloatClasses::NEGATIVE.complement();
                [
                    FloatClassTest::Finite,
                    FloatClassTest::Infinite,
                    FloatClassTest::Nan,
                ]
                .into_iter()
                .filter(|test| !source.excludes(test.edge(true)))
                .fold(FloatClasses::NONE, |classes, test| {
                    classes.union(test.edge(true))
                })
                .intersect(nonnegative_or_nan)
            },
            | _ => FloatClasses::ANY,
        }
    }

    fn run(
        &mut self,
        dst: Reg,
        inst: &Inst,
        ty: Ty,
        returns: &BTreeMap<FuncId, FloatClasses>,
    ) {
        let literal = |value| Value::Float(Float::Literal(value));
        let result = match *inst {
            | Inst::F(value) => literal(value),
            | Inst::FNeg(source) => {
                match self.get(source) {
                    | Value::Float(Float::Literal(value)) => literal(-value),
                    | _ => self.unknown(ty),
                }
            },
            | Inst::B(value) => Value::test(Test::Constant(value)),
            | Inst::Copy(source) => self.get(source),
            | Inst::Not(source) => Value::test(Test::Not(self.get(source))),
            | Inst::And(a, b) | Inst::Or(a, b) => {
                Value::test(Test::Both(
                    self.get(a),
                    self.get(b),
                    matches!(inst, Inst::And(..)),
                ))
            },
            | Inst::FCmp(comparison, a, b) => {
                comparison_test(comparison, self.get(a), self.get(b))
                    .map_or(Value::Unknown, Value::test)
            },
            | Inst::FUnary(Intrinsic::Abs, source) => {
                match self.get(source) {
                    | Value::Float(Float::Literal(value)) => literal(value.abs()),
                    | Value::Float(Float::Tracked(id) | Float::Magnitude(id)) => {
                        Value::Float(Float::Magnitude(id))
                    },
                    | _ => self.unknown(ty),
                }
            },
            | Inst::Call(function, _) if ty == Ty::F64 => {
                self.float_in(returns.get(&function).copied().unwrap_or(FloatClasses::ANY))
            },
            | _ => self.unknown(ty),
        };
        self.registers[dst.0 as usize] = result;
    }
}

#[expect(
    clippy::float_cmp,
    reason = "Replay must match the LIR IEEE equality and inequality instructions exactly, including NaNs and signed zeros."
)]
fn comparison_test(
    comparison: Cmp,
    a: Value,
    b: Value,
) -> Option<Test> {
    use Cmp::Eq;
    use Cmp::Ge;
    use Cmp::Gt;
    use Cmp::Le;
    use Cmp::Lt;
    use Cmp::Ne;
    let (Value::Float(a), Value::Float(b)) = (a, b) else {
        return None;
    };
    match (a, b) {
        | (Float::Literal(a), Float::Literal(b)) => {
            Some(Test::Constant(match comparison {
                | Eq => a == b,
                | Ne => a != b,
                | Lt => a < b,
                | Le => a <= b,
                | Gt => a > b,
                | Ge => a >= b,
            }))
        },
        | (Float::Tracked(a), Float::Tracked(b)) if a == b => {
            let (test, taken) = match comparison {
                | Eq | Le | Ge => (FloatClassTest::Nan, false),
                | Ne => (FloatClassTest::Nan, true),
                | Lt | Gt => return Some(Test::Constant(false)),
            };
            Some(Test::Classes(a, [test.edge(!taken), test.edge(taken)]))
        },
        | (Float::Magnitude(id), Float::Literal(limit)) if limit == f64::INFINITY => {
            let (test, taken) = match comparison {
                | Lt => (FloatClassTest::Finite, true),
                | Eq => (FloatClassTest::Infinite, true),
                | Ne => (FloatClassTest::Infinite, false),
                | Gt => return Some(Test::Constant(false)),
                | Le | Ge => return None,
            };
            Some(Test::Classes(id, [test.edge(!taken), test.edge(taken)]))
        },
        | (Float::Tracked(id), Float::Literal(literal)) => {
            Some(literal_comparison(comparison, id, Operand::Right, literal))
        },
        | (Float::Literal(literal), Float::Tracked(id)) => {
            Some(literal_comparison(comparison, id, Operand::Left, literal))
        },
        | _ => None,
    }
}

fn literal_comparison(
    cmp: Cmp,
    id: usize,
    side: Operand,
    literal: f64,
) -> Test {
    use Cmp::Eq;
    use Cmp::Ge;
    use Cmp::Gt;
    use Cmp::Le;
    use Cmp::Lt;
    use Cmp::Ne;
    let relation = match cmp {
        | Lt => Relation::Lt,
        | Le => Relation::Le,
        | Gt => Relation::Gt,
        | Ge => Relation::Ge,
        | Eq => Relation::Eq,
        | Ne => Relation::Ne,
    };
    Test::Classes(
        id,
        [
            FloatClasses::comparison_edge(relation, side, literal, false),
            FloatClasses::comparison_edge(relation, side, literal, true),
        ],
    )
}

/// The Boolean meaning is obtained from the executed instructions. An
/// unrecognized node leaves both paths feasible, even with no known inputs.
fn restrict(
    mut state: State,
    condition: Value,
    truth: bool,
    fuel: &mut usize,
    depth: usize,
) -> Option<Vec<State>> {
    *fuel = fuel.checked_sub(1)?;
    let remaining = depth.checked_sub(1)?;
    let Value::Bool(condition, _) = condition else {
        return Some(vec![state]);
    };
    match condition.as_ref() {
        | Test::Constant(value) => {
            Some(if *value == truth {
                vec![state]
            } else {
                Vec::new()
            })
        },
        | Test::Classes(id, edges) => {
            let class = state.classes[*id].intersect(edges[usize::from(truth)]);
            state.classes[*id] = class;
            Some(if class.is_empty() {
                Vec::new()
            } else {
                vec![state]
            })
        },
        | Test::Not(value) => restrict(state, value.clone(), !truth, fuel, remaining),
        | Test::Both(left, right, and) if *and == truth => {
            let mut paths = Vec::new();
            for path in restrict(state, left.clone(), truth, fuel, remaining)? {
                paths.extend(restrict(path, right.clone(), truth, fuel, remaining)?);
                if paths.len() > MAX_PENDING_PATHS {
                    return None;
                }
            }
            Some(paths)
        },
        | Test::Both(left, right, _) => {
            let mut paths = restrict(state.clone(), left.clone(), truth, fuel, remaining)?;
            paths.extend(restrict(state, right.clone(), truth, fuel, remaining)?);
            (paths.len() <= MAX_PENDING_PATHS).then_some(paths)
        },
    }
}

struct Search<'a> {
    function: &'a Function,
    requirements: BTreeMap<Reg, Vec<&'a FloatRequirement>>,
    returns: &'a BTreeMap<FuncId, FloatClasses>,
    expected_return: Option<FloatClasses>,
    cuts: BTreeSet<(BlockId, BlockId)>,
    pending: Vec<(BlockId, State)>,
    fuel: usize,
}

impl<'a> Search<'a> {
    fn new(
        function: &'a Function,
        claims: &'a [FloatRequirement],
        returns: &'a BTreeMap<FuncId, FloatClasses>,
        expected_return: Option<FloatClasses>,
    ) -> Option<Self> {
        let mut requirements = BTreeMap::<_, Vec<_>>::new();
        for claim in claims {
            if function.regs.get(claim.argument.0 as usize) != Some(&Ty::F64) {
                return None;
            }
            requirements.entry(claim.result).or_default().push(claim);
        }
        let mut writing_sites = BTreeSet::new();
        for (destination, _) in function.blocks.iter().flat_map(|block| &block.insts) {
            if requirements.contains_key(destination) && !writing_sites.insert(*destination) {
                return None;
            }
        }
        if writing_sites.len() != requirements.len() {
            return None;
        }
        let cuts = cycle_cuts(function)?;
        let initial = State::unrestricted(&function.regs);
        let entry_points = std::iter::once(BlockId(0))
            .chain(cuts.iter().map(|(_, target)| *target))
            .collect::<BTreeSet<_>>();
        if entry_points.len() > MAX_PENDING_PATHS {
            return None;
        }
        let pending = entry_points
            .into_iter()
            .map(|block| (block, initial.clone()))
            .collect();
        Some(Self {
            function,
            requirements,
            returns,
            expected_return,
            cuts,
            pending,
            fuel: MAX_WORK,
        })
    }

    fn check(mut self) -> Option<()> {
        while let Some((id, mut state)) = self.pending.pop() {
            self.fuel = self.fuel.checked_sub(1)?;
            let block = self.function.blocks.get(id.0 as usize)?;
            for (dst, inst) in &block.insts {
                self.fuel = self.fuel.checked_sub(1)?;
                if let Some(claims) = self.requirements.get(dst) {
                    for claim in claims {
                        if !state
                            .possible_float(claim.argument)
                            .confined_to(claim.allowed)
                        {
                            return None;
                        }
                    }
                }
                state.run(*dst, inst, self.function.regs[dst.0 as usize], self.returns);
            }
            match &block.term {
                | Term::Jump(target, args) => self.jump(id, *target, args, state)?,
                | Term::Branch(condition, yes, no) => {
                    let condition = state.get(*condition);
                    for (edge, truth, state) in [(yes, true, state.clone()), (no, false, state)] {
                        for state in restrict(state, condition.clone(), truth, &mut self.fuel, 96)?
                        {
                            self.jump(id, edge.0, &edge.1, state)?;
                        }
                    }
                },
                | Term::Return(values) => {
                    if let Some(allowed) = self.expected_return {
                        let [result] = values.as_slice() else {
                            return None;
                        };
                        if !state.possible_float(*result).confined_to(allowed) {
                            return None;
                        }
                    }
                },
                | Term::Bail(_) => {},
            }
        }
        Some(())
    }

    fn jump(
        &mut self,
        from: BlockId,
        to: BlockId,
        args: &[Reg],
        mut state: State,
    ) -> Option<()> {
        if self.cuts.contains(&(from, to)) {
            return Some(());
        }
        if self.pending.len() >= MAX_PENDING_PATHS {
            return None;
        }
        let values = args.iter().map(|&arg| state.get(arg)).collect::<Vec<_>>();
        for (&param, value) in self
            .function
            .blocks
            .get(to.0 as usize)?
            .params
            .iter()
            .zip(values)
        {
            state.registers[param.0 as usize] = value;
        }
        self.pending.push((to, state));
        Some(())
    }
}

fn cycle_cuts(function: &Function) -> Option<BTreeSet<(BlockId, BlockId)>> {
    #[derive(Clone, Copy, PartialEq, Eq)]
    enum Color {
        New,
        Active,
        Done,
    }
    enum Visit {
        Enter(Option<BlockId>, BlockId),
        Leave(BlockId),
    }
    let directions = |block: &Block| {
        match &block.term {
            | Term::Jump(target, _) => [Some(*target), None],
            | Term::Branch(_, yes, no) => [Some(yes.0), Some(no.0)],
            | Term::Return(_) | Term::Bail(_) => [None, None],
        }
    };
    let mut color = vec![Color::New; function.blocks.len()];
    let mut pending = vec![Visit::Enter(None, BlockId(0))];
    let mut cuts = BTreeSet::new();
    while let Some(visit) = pending.pop() {
        match visit {
            | Visit::Enter(parent, node) => {
                let current = color.get_mut(node.0 as usize)?;
                match *current {
                    | Color::Done => {},
                    | Color::Active => {
                        cuts.insert((parent?, node));
                    },
                    | Color::New => {
                        *current = Color::Active;
                        pending.push(Visit::Leave(node));
                        for child in directions(function.blocks.get(node.0 as usize)?)
                            .into_iter()
                            .flatten()
                        {
                            pending.push(Visit::Enter(Some(node), child));
                        }
                    },
                }
            },
            | Visit::Leave(node) => color[node.0 as usize] = Color::Done,
        }
    }
    Some(cuts)
}
