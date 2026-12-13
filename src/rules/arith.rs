//! Arithmetic: the numeric tower and the normal form of sums, products and
//! powers.
//!
//! Almost all of the work happens in [`Collect`], a window pass. It rewrites
//! a tree window in place into the usual canonical shape — like terms of a
//! sum merged, equal bases of a product merged, numbers folded — without
//! leaving intermediate terms in the graph. The e-graph side only carries
//! what must hold modulo known equalities: exact folding of all-numeric
//! nodes and the identities of 0 and 1.

use std::collections::HashMap;

use crate::deduction::AnalyticOperator;
use crate::graph::AnalyticPrimitive;
use crate::graph::Arity;
use crate::graph::Cx;
use crate::graph::DimRule;
use crate::graph::Graph;
use crate::graph::Kernel;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::OpDescriptor;
use crate::graph::OpFlags;
use crate::graph::OpId;
use crate::graph::Outcome;
use crate::graph::RuleError;
use crate::graph::RuleSet;
use crate::graph::Tier;
use crate::graph::TreeWindow;
use crate::graph::WindowPass;
use crate::graph::op::EvalFn;
use crate::graph::op::core;
use crate::graph::print::Infix;
use crate::graph::rule::Installer;
use crate::graph::window::CellId;
use crate::kernel::signature::Signature;
use crate::kernel::signature::TypeExpr;

/// The arithmetic rule set. Every other set depends on it.
#[must_use]
pub fn arith() -> RuleSet {
    RuleSet::new("arith", install)
}

fn install(i: &mut Installer<'_>) -> Result<(), RuleError> {
    i.kernel("arith/fold", Tier::Normalize, Fold);
    i.kernel("arith/float", Tier::Normalize, FloatContagion);
    i.kernel("arith/radical", Tier::Normalize, Radical);
    i.kernel("arith/infinity", Tier::Normalize, InfinityArith);
    let sugar = install_sugar(i)?;
    // Reduce skips classes that already contain a non-heavy node. The
    // named forms must be heavy until their canonical arithmetic nodes
    // are available to the first normalization window.
    i.kernel("arith/sugar", Tier::Reduce, sugar);
    let simplify_op = i.op(OpDescriptor::new("simplify", Arity::Fixed(1))
        .flags(OpFlags::HEAVY)
        .cost(100)
        .eval(|a| a.first().copied().unwrap_or(f64::NAN))
        .doc("`simplify(expr)`: simplifies `expr` to normal form.")
        .category("arith")
        .since("0.3.0")
        .signature(Signature::new(
            vec![crate::kernel::infer::term()],
            crate::kernel::infer::term(),
        )))?;
    i.dim(simplify_op, DimRule::Same(0));
    i.pass(Collect);
    i.rewrites(
        Tier::Normalize,
        &[
            "arith/simplify: simplify(?x) => ?x",
            "arith/add-0: ?a + 0 => ?a",
            "arith/mul-1: ?a * 1 => ?a",
            "arith/mul-0: ?a * 0 => 0 if finite(?a)",
            "arith/pow-1: ?a ^ 1 => ?a",
            "arith/pow-0: ?a ^ 0 => 1 if finite(?a)",
            "arith/one-pow: 1 ^ ?a => 1 if finite(?a)",
            "arith/like-terms: ?c * ?a + ?d * ?a => (?c + ?d) * ?a if number(?c), number(?d), finite(?a)",
            "arith/like-terms-1: ?a + ?c * ?a => (1 + ?c) * ?a if number(?c), finite(?a)",
            "arith/double: ?a + ?a => 2 * ?a",
            "arith/square: ?a * ?a => ?a ^ 2",
            // The window pass merges powers it can see; these do the same
            // through equalities (`sec(x)` known to be `cos(x)^(-1)`).
            "arith/pow-merge-1: ?a * ?a ^ ?n => ?a ^ (?n + 1) if finite(?a)",
            "arith/pow-merge: ?a ^ ?m * ?a ^ ?n => ?a ^ (?m + ?n) if finite(?a)",
            "arith/pow-pow: (?a ^ ?m) ^ ?n => ?a ^ (?m * ?n) if integer(?n)",
            "arith/pow-pow-positive: (?a ^ ?m) ^ ?n => ?a ^ (?m * ?n) if positive(?a), real(?m)",
            "arith/pow-positive-factor: (?c * ?a) ^ ?e => ?c ^ ?e * ?a ^ ?e if number(?c), positive(?c)",
            "arith/pow-integer-factor: (?c * ?a) ^ ?n => ?c ^ ?n * ?a ^ ?n if number(?c), integer(?n)",
        ],
    )
}

/// Registers the named forms of subtraction, negation and quotient.
///
/// The engine's normal form has no `sub`, `neg` or arithmetic division node:
/// `a - b` is `add(a, mul(-1, b))` and `a / b` is `mul(a, pow(b, -1))`, which
/// is what the printer re-sugars. Registering the three names as *operators*
/// means a host can ask for them by name — `rssn_term_apply("sub", ...)`, the
/// parser, `Session::call_value` — and the [`Infix`] attribute makes an
/// unevaluated request print the way it was written. One normalization step
/// rewrites them to the canonical form, so no other rule set ever meets them.
///
/// The quotient is `divide`, not `div`: `div` is the divergence of a vector
/// field in the `linalg` rule set, and two operators of one name and arity
/// would make `div(F, vars)` ambiguous.
fn install_sugar(i: &mut Installer<'_>) -> Result<Sugar, RuleError> {
    let term = crate::kernel::infer::term;
    let subtract: EvalFn = |a| {
        match a {
            | [x, y] => x - y,
            | _ => f64::NAN,
        }
    };
    let negate: EvalFn = |a| {
        match a {
            | [x] => -x,
            | _ => f64::NAN,
        }
    };
    let quotient: EvalFn = |a| {
        match a {
            | [x, y] => x / y,
            | _ => f64::NAN,
        }
    };
    let sub = i.op(OpDescriptor::new("sub", Arity::Fixed(2))
        .flags(OpFlags::HEAVY.with(OpFlags::TRANSPARENT))
        .cost(100)
        .eval(subtract)
        .doc(
            "`sub(a, b)`: the difference `a - b`.\n\nThe engine's normal form has no \
                 subtraction node: this request is rewritten to `add(a, mul(-1, b))` and \
                 prints as `a - b`.",
        )
        .category("arith")
        .since("0.3.0")
        .signature(Signature::scalars(2, TypeExpr::Real))
        .signature(Signature::new(vec![term(); 2], term())))?;
    i.dim(sub, DimRule::Sum);
    i.graph().ops_mut().set_attr(sub, Infix::Sub);

    let neg = i.op(OpDescriptor::new("neg", Arity::Fixed(1))
        .flags(OpFlags::HEAVY.with(OpFlags::TRANSPARENT))
        .cost(100)
        .eval(negate)
        .doc("`neg(a)`: the negation `-a`.\n\nRewritten to `mul(-1, a)` and printed as `-a`.")
        .category("arith")
        .since("0.3.0")
        .signature(Signature::scalars(1, TypeExpr::Real))
        .signature(Signature::new(vec![term()], term())))?;
    i.dim(neg, DimRule::Same(0));
    i.graph().ops_mut().set_attr(neg, Infix::Neg);

    let divide = i.op(OpDescriptor::new("divide", Arity::Fixed(2))
        .flags(OpFlags::HEAVY.with(OpFlags::TRANSPARENT))
        .cost(100)
        .eval(quotient)
        .doc(
            "`divide(a, b)`: the quotient `a / b`.\n\nRewritten to `mul(a, pow(b, -1))` \
                 and printed as `a/b`. The name is `divide` because `div` is the divergence \
                 of a vector field.",
        )
        .category("arith")
        .since("0.3.0")
        .signature(Signature::scalars(2, TypeExpr::Real))
        .signature(Signature::new(vec![term(); 2], term())))?;
    i.dim(divide, DimRule::Quotient);
    i.graph().ops_mut().set_attr(divide, Infix::Div);
    for (op, eval, law) in [
        (sub, subtract, AnalyticOperator::Subtract),
        (neg, negate, AnalyticOperator::Negate),
        (divide, quotient, AnalyticOperator::Divide),
    ] {
        if i.graph()
            .ops()
            .get(op)
            .eval
            .is_some_and(|installed| std::ptr::fn_addr_eq(installed, eval))
        {
            i.graph().ops_mut().set_attr(op, AnalyticPrimitive(law));
        }
    }

    Ok(Sugar { sub, neg, divide })
}

/// Rewrites the named infix forms to the canonical `add` / `mul` / `pow`
/// nodes the rest of the engine works on.
struct Sugar {
    sub: OpId,
    neg: OpId,
    divide: OpId,
}

impl Kernel for Sugar {
    fn ops(&self) -> Vec<OpId> {
        vec![self.sub, self.neg, self.divide]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let graph = &mut *cx.graph;
        let op = graph.op(node);
        let children = graph.children(node).to_vec();
        let minus_one = graph.num(Number::from(-1));
        let canonical = match (op, children.as_slice()) {
            | (op, [a, b]) if op == self.sub => {
                let negated = graph.node(core::MUL, &[minus_one, *b]);
                graph.node(core::ADD, &[*a, negated])
            },
            | (op, [a]) if op == self.neg => graph.node(core::MUL, &[minus_one, *a]),
            | (op, [a, b]) if op == self.divide => {
                let reciprocal = graph.node(core::POW, &[*b, minus_one]);
                graph.node(core::MUL, &[*a, reciprocal])
            },
            | _ => return Outcome::Pass,
        };
        // A structural lowering depends only on the request. Running a nested
        // engine here can revisit this same sugar node after the union and
        // repeatedly expand powers before the outer budget is checked.
        Outcome::Equal(canonical)
    }
}

/// Converts a finite complex number to a canonical `Graph` node (`re + im*I`).
fn complex_to_node(
    graph: &mut Graph,
    z: num_complex::Complex64,
) -> Option<NodeId> {
    if !z.re.is_finite() || !z.im.is_finite() {
        return None;
    }
    if z.im == 0.0 {
        return Some(graph.float(z.re));
    }
    let i_op = graph.ops().lookup("I")?;
    let i_node = graph.node(i_op, &[]);
    let im_term = if (z.im - 1.0).abs() == 0.0 {
        i_node
    } else {
        let im_node = graph.float(z.im);
        graph.node(core::MUL, &[im_node, i_node])
    };
    if z.re == 0.0 {
        Some(im_term)
    } else {
        let re_node = graph.float(z.re);
        Some(graph.node(core::ADD, &[re_node, im_term]))
    }
}

/// Evaluates powers of `oo` with concrete nonzero exponents (`oo^n => oo`,
/// `oo^(-n) => 0`), while leaving `oo^0` indeterminate.
struct InfinityArith;

impl Kernel for InfinityArith {
    fn ops(&self) -> Vec<OpId> {
        vec![core::POW]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let Some(oo) = cx.graph.ops().lookup("oo") else {
            return Outcome::Pass;
        };
        let &[base, exp] = cx.graph.children(node) else {
            return Outcome::Pass;
        };
        if cx.graph.op(base) != oo {
            return Outcome::Pass;
        }
        let Some(e) = cx.graph.number_of(exp).cloned() else {
            return Outcome::Pass;
        };
        if e.is_zero() {
            Outcome::Pass
        } else if e.is_negative() {
            Outcome::Equal(cx.graph.int(0))
        } else {
            Outcome::Equal(base)
        }
    }
}

/// Folds sums, products and powers whose operands are all literal numbers,
/// exactly where possible.
struct Fold;

impl Kernel for Fold {
    fn ops(&self) -> Vec<OpId> {
        vec![core::ADD, core::MUL, core::POW]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let values: Option<Vec<Number>> = cx
            .graph
            .children(node)
            .iter()
            .map(|&c| cx.graph.number_of(c).cloned())
            .collect();
        let Some(values) = values else {
            return Outcome::Pass;
        };
        if let (core::POW, [b, e]) = (cx.graph.op(node), values.as_slice()) {
            if let Some(n) = b.pow(e) {
                return Outcome::Equal(cx.graph.num(n));
            }
            if !b.is_exact() || !e.is_exact() {
                let (bf, ef) = (b.to_f64(), e.to_f64());
                if !bf.is_nan() && !ef.is_nan() {
                    let z = if (ef - 0.5).abs() == 0.0 {
                        num_complex::Complex64::new(bf, 0.0).sqrt()
                    } else if (ef + 0.5).abs() == 0.0 {
                        num_complex::Complex64::new(bf, 0.0).sqrt().inv()
                    } else {
                        num_complex::Complex64::new(bf, 0.0).powf(ef)
                    };
                    if let Some(node) = complex_to_node(cx.graph, z) {
                        return Outcome::Pinned(node);
                    }
                }
            }
            return Outcome::Pass;
        }
        let folded = match (cx.graph.op(node), values.as_slice()) {
            | (core::ADD, vs) => Some(vs.iter().fold(Number::from(0), |a, b| a.add(b))),
            | (core::MUL, vs) => Some(vs.iter().fold(Number::from(1), |a, b| a.mul(b))),
            | _ => None,
        };
        folded.map_or(Outcome::Pass, |n| Outcome::Equal(cx.graph.num(n)))
    }

    fn revisit(&self) -> bool {
        true
    }
}

/// Evaluates any operator with scalar semantics once all its operands are
/// numbers and at least one of them is a float.
///
/// `sin(1)` is an exact value and stays symbolic; `sin(1.0)` has already
/// left the exact phase, so it is evaluated.
struct FloatContagion;

impl Kernel for FloatContagion {
    fn ops(&self) -> Vec<OpId> {
        vec![OpId::NONE]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let graph = &mut *cx.graph;
        let desc = graph.ops().get(graph.op(node));
        if desc.flags.has(OpFlags::PREDICATE) {
            return Outcome::Pass;
        }
        let Some(eval) = desc.eval else {
            return Outcome::Pass;
        };
        let children = graph.children(node);
        if children.is_empty() {
            return Outcome::Pass;
        }
        let mut any_float = false;
        let mut args = Vec::with_capacity(children.len());
        for &child in children {
            match graph.number_of(child) {
                | Some(n) => {
                    any_float |= !n.is_exact();
                    args.push(n.to_f64());
                },
                | None => return Outcome::Pass,
            }
        }
        if !any_float {
            return Outcome::Pass;
        }
        let op_name = desc.name.clone();
        let value = eval(&args);
        if !value.is_nan() {
            return Outcome::Equal(graph.float(value));
        }
        if args.iter().all(|x| !x.is_nan()) {
            let z = match (&*op_name, args.as_slice()) {
                | ("sqrt", &[x]) => num_complex::Complex64::new(x, 0.0).sqrt(),
                | ("ln", &[x]) => num_complex::Complex64::new(x, 0.0).ln(),
                | ("asin", &[x]) => num_complex::Complex64::new(x, 0.0).asin(),
                | ("acos", &[x]) => num_complex::Complex64::new(x, 0.0).acos(),
                | ("atanh", &[x]) => num_complex::Complex64::new(x, 0.0).atanh(),
                | ("acosh", &[x]) => num_complex::Complex64::new(x, 0.0).acosh(),
                | ("log", &[b, x]) if b != 0.0 && (b - 1.0).abs() > 0.0 && x != 0.0 => {
                    num_complex::Complex64::new(x, 0.0).ln()
                        / num_complex::Complex64::new(b, 0.0).ln()
                },
                | _ => return Outcome::Pass,
            };
            if let Some(node) = complex_to_node(graph, z) {
                // A finite complex approximation may cost more than the
                // original call. Preserve it just as a real float literal
                // would be preserved by minimum-cost extraction.
                return Outcome::Pinned(node);
            }
        }
        Outcome::Pass
    }

    fn revisit(&self) -> bool {
        true
    }
}

/// Window pass producing the canonical form of sums, products and powers.
///
/// * sum: numeric terms added up, terms with the same non-numeric part
///   merged (`2*x + 3*x` → `5*x`), zero terms dropped;
/// * product: a numeric coefficient distributed over a lone sum
///   (`2*(x + y)` → `2*x + 2*y`), numeric factors multiplied, equal bases merged by adding
///   numeric exponents (`x * x^2` → `x^3`), a zero factor annihilates;
/// * power: numeric powers folded exactly, `b^1`, `b^0`, `1^e`, nested
///   integer powers multiplied out, integer powers distributed over
///   products (`(2*x)^2` → `4*x^2`).
///
/// Like every computer algebra system this treats `x^0` as `1` and `x/x` as
/// `1`, i.e. it simplifies generically and ignores the measure-zero set
/// where the original expression was undefined.
pub struct Collect;

impl WindowPass for Collect {
    fn run(
        &self,
        graph: &mut Graph,
        window: &mut TreeWindow,
    ) -> bool {
        let mut changed = false;
        for cell in window.post_order() {
            if !window.is_live(cell) || window.atom(cell).is_some() {
                continue;
            }
            let rebuilt = match window.op(cell) {
                | core::ADD => Some(sum(graph, window, cell)),
                | core::MUL => Some(product(graph, window, cell)),
                | core::POW => power(graph, window, cell),
                | _ => None,
            };
            let Some(new) = rebuilt else {
                continue;
            };
            if window.fingerprint(graph, new) == window.fingerprint(graph, cell) {
                window.discard(new);
            } else {
                if Self::is_concrete_power_identity(graph, window, cell, new) {
                    window.replace_proven(graph, cell, new);
                } else {
                    window.replace(cell, new);
                }
                changed = true;
            }
        }
        changed
    }
}

impl Collect {
    /// Record power identities that can be replayed using concrete operands,
    /// independently of any e-class fact the collection pass could read.
    fn is_concrete_power_identity(
        graph: &mut Graph,
        window: &TreeWindow,
        cell: CellId,
        new: CellId,
    ) -> bool {
        if !graph.traces_proofs() || window.op(cell) != core::POW {
            return false;
        }
        let before = window.node_of(graph, cell);
        let after = window.node_of(graph, new);
        let &[base, exponent] = graph.children(before) else {
            return false;
        };
        let Some(exponent) = graph
            .as_number(exponent)
            .filter(|exponent| exponent.is_exact())
        else {
            return false;
        };
        if exponent.is_one() && base == after {
            return true;
        }
        graph
            .as_number(base)
            .filter(|base| base.is_exact())
            .and_then(|base| base.pow(exponent))
            .as_ref()
            .is_some_and(|answer| Some(answer) == graph.as_number(after))
    }
}

fn number_atom(
    graph: &mut Graph,
    window: &mut TreeWindow,
    n: Number,
) -> CellId {
    let node = graph.num(n);
    window.new_atom(graph, node)
}

/// Like terms or factors with the same structural key.
struct Group {
    key: Vec<CellId>,
    hash: u64,
    value: Number,
}

struct Groups {
    entries: Vec<Group>,
    wide: bool,
    index: Option<HashMap<u64, usize>>,
}

impl Groups {
    const fn new(arity: usize) -> Self {
        Self {
            entries: Vec::new(),
            wide: arity >= 4096,
            index: None,
        }
    }

    fn add(
        &mut self,
        graph: &Graph,
        window: &TreeWindow,
        key: impl AsRef<[CellId]> + Into<Vec<CellId>>,
        hash: u64,
        value: Number,
    ) {
        const INDEX_THRESHOLD: usize = 128;
        let matches = |group: &Group| {
            let cells = key.as_ref();
            group.hash == hash
                && group.key.len() == cells.len()
                && group
                    .key
                    .iter()
                    .zip(cells)
                    .all(|(&a, &b)| window.same(graph, a, b))
        };
        let index = if let Some(index) = &self.index {
            index.get(&hash).and_then(|&first| {
                if self.entries.get(first).is_some_and(matches) {
                    Some(first)
                } else {
                    // Hash collisions use the same structural equality as
                    // the small-window path.
                    self.entries.iter().position(matches)
                }
            })
        } else {
            self.entries.iter().position(matches)
        };
        if let Some(group) = index.and_then(|i| self.entries.get_mut(i)) {
            group.value = group.value.add(&value);
            return;
        }

        let index = self.entries.len();
        self.entries.push(Group {
            key: key.into(),
            hash,
            value,
        });
        // Index only wide expressions with many distinct groups. Emission
        // and coefficient accumulation retain the first encounter order.
        if let Some(lookup) = &mut self.index {
            lookup.entry(hash).or_insert(index);
        } else if self.wide && self.entries.len() == INDEX_THRESHOLD {
            let mut lookup = HashMap::with_capacity(INDEX_THRESHOLD);
            for (index, group) in self.entries.iter().enumerate() {
                lookup.entry(group.hash).or_insert(index);
            }
            self.index = Some(lookup);
        }
    }
}

/// `cells` sorted by fingerprint (stably), with a hash of the sorted
/// fingerprints.
fn sorted_by_fingerprint(
    graph: &Graph,
    window: &TreeWindow,
    cells: Vec<CellId>,
) -> (Vec<CellId>, u64) {
    let mut keyed: Vec<(u64, CellId)> = cells
        .into_iter()
        .map(|c| (window.fingerprint(graph, c), c))
        .collect();
    keyed.sort_by_key(|&(fingerprint, _)| fingerprint);
    let hash = keyed.iter().fold(0x51_7cc1_b727_220a_u64, |h, &(f, _)| {
        (h.rotate_left(9) ^ f).wrapping_mul(0x9e37_79b9_7f4a_7c15)
    });
    (keyed.into_iter().map(|(_, c)| c).collect(), hash)
}

/// Builds a detached product cell of `coeff` and clones of `factors`.
fn build_product(
    graph: &mut Graph,
    window: &mut TreeWindow,
    coeff: &Number,
    factors: &[CellId],
) -> CellId {
    let mut pieces = Vec::with_capacity(factors.len().saturating_add(1));
    if !coeff.is_one() || factors.is_empty() {
        pieces.push(number_atom(graph, window, coeff.clone()));
    }
    for &f in factors {
        pieces.push(window.clone_subtree(f));
    }
    match pieces.as_slice() {
        | [only] => *only,
        | _ => window.new_node(core::MUL, &pieces),
    }
}

/// Splits a term of a sum into its numeric coefficient and the remaining
/// factors.
fn split_term(
    graph: &Graph,
    window: &TreeWindow,
    term: CellId,
) -> (Number, Vec<CellId>) {
    if let Some(n) = window.number(graph, term) {
        return (n.clone(), Vec::new());
    }
    if window.atom(term).is_some() || window.op(term) != core::MUL {
        return (Number::from(1), vec![term]);
    }
    let mut coeff = Number::from(1);
    let mut factors = Vec::new();
    for child in window.children(term) {
        match window.number(graph, child) {
            | Some(n) => coeff = coeff.mul(n),
            | None => factors.push(child),
        }
    }
    (coeff, factors)
}

fn cell_is_infinite(
    graph: &Graph,
    window: &TreeWindow,
    cell: CellId,
) -> bool {
    if let Some(Number::Float(f)) = window.number(graph, cell) {
        return !f.is_finite();
    }
    if window.atom(cell).is_some() {
        return window
            .atom(cell)
            .is_some_and(|n| !crate::graph::rule::is_finite_class(graph, n));
    }
    let op = window.op(cell);
    if graph.ops().lookup("oo") == Some(op) {
        return true;
    }
    if op == core::ADD || op == core::MUL || op == core::POW {
        return window
            .children(cell)
            .any(|c| cell_is_infinite(graph, window, c));
    }
    false
}

fn sum(
    graph: &mut Graph,
    window: &mut TreeWindow,
    cell: CellId,
) -> CellId {
    let mut constant = Number::from(0);
    let mut groups = Groups::new(window.arity(cell));
    for term in window.children(cell) {
        let (coeff, factors) = split_term(graph, window, term);
        if factors.is_empty() {
            constant = constant.add(&coeff);
            continue;
        }
        let (key, hash) = sorted_by_fingerprint(graph, window, factors);
        groups.add(graph, window, key, hash, coeff);
    }
    let groups = groups.entries;
    let mut pieces = Vec::with_capacity(groups.len().saturating_add(1));
    for group in &groups {
        if !group.value.is_zero()
            || group.key.iter().any(|&k| {
                cell_is_infinite(graph, window, k)
                    || (window.atom(k).is_none() && window.op(k) == core::LIST)
                    || window.atom(k).is_some_and(|n| {
                        graph
                            .enodes(graph.find(n))
                            .any(|m| graph.op(m) == core::LIST)
                    })
            })
        {
            pieces.push(build_product(graph, window, &group.value, &group.key));
        }
    }
    if !constant.is_zero() || pieces.is_empty() {
        pieces.push(number_atom(graph, window, constant));
    }
    match pieces.as_slice() {
        | [only] => *only,
        | _ => window.new_node(core::ADD, &pieces),
    }
}

/// Splits a factor of a product into base and numeric exponent.
fn split_factor(
    graph: &Graph,
    window: &TreeWindow,
    factor: CellId,
) -> (CellId, Number) {
    if window.atom(factor).is_none() && window.op(factor) == core::POW {
        let mut children = window.children(factor);
        if let (Some(base), Some(exp)) = (children.next(), children.next())
            && let Some(n) = window.number(graph, exp)
        {
            return (base, n.clone());
        }
    }
    (factor, Number::from(1))
}

fn product(
    graph: &mut Graph,
    window: &mut TreeWindow,
    cell: CellId,
) -> CellId {
    let mut coeff = Number::from(1);
    let mut groups = Groups::new(window.arity(cell));
    for factor in window.children(cell) {
        if let Some(n) = window.number(graph, factor) {
            coeff = coeff.mul(n);
            continue;
        }
        let (base, exp) = split_factor(graph, window, factor);
        if let Some(folded) = window.number(graph, base).and_then(|b| b.pow(&exp)) {
            coeff = coeff.mul(&folded);
            continue;
        }
        let hash = window.fingerprint(graph, base);
        groups.add(graph, window, [base], hash, exp);
    }
    let groups = groups.entries;
    if coeff.is_zero() {
        let has_zero_div = groups.iter().any(|g| {
            g.value.is_negative()
                && g.key
                    .first()
                    .is_some_and(|&b| window.number(graph, b).is_some_and(Number::is_zero))
        });
        if has_zero_div {
            return number_atom(graph, window, Number::Float(f64::NAN));
        }
        let has_inf_or_list = groups.iter().any(|g| {
            g.key.iter().any(|&b| {
                cell_is_infinite(graph, window, b)
                    || (window.atom(b).is_none() && window.op(b) == core::LIST)
                    || window.atom(b).is_some_and(|n| {
                        graph
                            .enodes(graph.find(n))
                            .any(|m| graph.op(m) == core::LIST)
                    })
            })
        });
        if !has_inf_or_list {
            return number_atom(graph, window, coeff);
        }
    }
    // A numeric coefficient is distributed over a sum so that like terms on
    // both sides of a parenthesis can meet: 2*(x + y) - 2*x.
    if let [
        Group {
            key: base,
            value: exp,
            ..
        },
    ] = groups.as_slice()
        && let Some(&base) = base.first()
        && exp.is_one()
        && !coeff.is_one()
        && window.atom(base).is_none()
        && window.op(base) == core::ADD
    {
        let terms: Vec<CellId> = window.children(base).collect();
        let pieces: Vec<CellId> = terms
            .iter()
            .map(|&t| build_product(graph, window, &coeff, &[t]))
            .collect();
        return window.new_node(core::ADD, &pieces);
    }
    let mut pieces = Vec::with_capacity(groups.len().saturating_add(1));
    for Group {
        key: base,
        value: exp,
        ..
    } in &groups
    {
        let Some(&base) = base.first() else {
            continue;
        };
        if exp.is_zero() && !cell_is_infinite(graph, window, base) {
            continue;
        }
        let base_copy = window.clone_subtree(base);
        if exp.is_one() {
            pieces.push(base_copy);
        } else {
            let exp_atom = number_atom(graph, window, exp.clone());
            pieces.push(window.new_node(core::POW, &[base_copy, exp_atom]));
        }
    }
    if !coeff.is_one() || pieces.is_empty() {
        pieces.insert(0, number_atom(graph, window, coeff));
    }
    match pieces.as_slice() {
        | [only] => *only,
        | _ => window.new_node(core::MUL, &pieces),
    }
}

fn power(
    graph: &mut Graph,
    window: &mut TreeWindow,
    cell: CellId,
) -> Option<CellId> {
    let mut children = window.children(cell);
    let (base, exp) = (children.next()?, children.next()?);
    drop(children);
    let base_num = window.number(graph, base).cloned();
    let exp_num = window.number(graph, exp).cloned();
    if let (Some(b), Some(e)) = (&base_num, &exp_num)
        && let Some(folded) = b.pow(e)
    {
        return Some(number_atom(graph, window, folded));
    }
    if let Some(e) = &exp_num {
        if e.is_one() {
            return Some(window.clone_subtree(base));
        }
        if e.is_zero() && !cell_is_infinite(graph, window, base) {
            return Some(number_atom(graph, window, Number::from(1)));
        }
    }
    if let Some(b) = &base_num {
        if b.is_one() && !cell_is_infinite(graph, window, exp) {
            return Some(number_atom(graph, window, Number::from(1)));
        }
        if b.is_zero()
            && exp_num
                .as_ref()
                .is_some_and(|e| !e.is_negative() && !e.is_zero())
        {
            return Some(number_atom(graph, window, Number::from(0)));
        }
    }
    // The remaining rewrites need an integer exponent and a compound base.
    let n = exp_num.filter(Number::is_integer)?;
    if window.atom(base).is_some() {
        return None;
    }
    match window.op(base) {
        | core::POW => {
            // (b^e)^n = b^(e*n) for integer n.
            let mut inner = window.children(base);
            let (inner_base, inner_exp) = (inner.next()?, inner.next()?);
            drop(inner);
            let base_copy = window.clone_subtree(inner_base);
            let new_exp = match window.number(graph, inner_exp).cloned() {
                | Some(e) => number_atom(graph, window, e.mul(&n)),
                | None => {
                    let exp_copy = window.clone_subtree(inner_exp);
                    let n_atom = number_atom(graph, window, n);
                    window.new_node(core::MUL, &[n_atom, exp_copy])
                },
            };
            Some(window.new_node(core::POW, &[base_copy, new_exp]))
        },
        | core::MUL => {
            // (a*b)^n = a^n * b^n for integer n.
            let factors: Vec<CellId> = window.children(base).collect();
            let mut pieces = Vec::with_capacity(factors.len());
            for factor in factors {
                let copy = window.clone_subtree(factor);
                let n_atom = number_atom(graph, window, n.clone());
                pieces.push(window.new_node(core::POW, &[copy, n_atom]));
            }
            Some(window.new_node(core::MUL, &pieces))
        },
        | _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::Budget;
    use crate::graph::ClosedForm;
    use crate::graph::Engine;
    use crate::graph::Env;
    use crate::graph::Extractor;
    use crate::graph::Saturate;

    fn simplify(src: &str) -> String {
        let mut g = Graph::new();
        let engine = Engine::install(&mut g, &[arith()]).unwrap_or_else(|e| panic!("{e}"));
        let root = g.parse(src).unwrap_or_else(|e| panic!("{e}"));
        engine.run(
            &mut g,
            &[root],
            &Env::symbolic(),
            &Saturate,
            &Budget::default(),
        );
        assert!(g.conflicts().is_empty(), "{:?}", g.conflicts());
        assert_eq!(g.validate(), Ok(()));
        let ex = Extractor::new(&g, &[root], &ClosedForm);
        ex.build(&mut g, root)
            .map_or_else(|| "<none>".to_owned(), |n| g.display(n))
    }

    #[test]
    fn numbers_fold_exactly() {
        assert_eq!(simplify("1 + 2 * 3"), "7");
        assert_eq!(simplify("1/3 + 1/6"), "1/2");
        assert_eq!(simplify("2^10"), "1024");
        assert_eq!(simplify("2^(-2)"), "1/4");
        assert_eq!(simplify("4^(1/2)"), "2");
        assert_eq!(simplify("8^(2/3)"), "4");
        assert_eq!(
            simplify("2^(1/2)"),
            "2^(1/2)",
            "algebraic numbers are not approximated"
        );
    }

    #[test]
    fn floats_are_contagious() {
        assert_eq!(simplify("0.5 + 1/2"), "1");
        assert_eq!(simplify("4.0^(1/2)"), "2");
        assert_eq!(simplify("x + 0.5 + 0.25"), "x + 0.75");
    }

    #[test]
    fn like_terms_are_collected() {
        assert_eq!(simplify("x + x"), "2*x");
        assert_eq!(simplify("2*x + 3*x"), "5*x");
        assert_eq!(simplify("x - x"), "0");
        assert_eq!(simplify("x*y + y*x"), "2*x*y");
        assert_eq!(simplify("3*a*b - a*b*3 + c"), "c");
        assert_eq!(simplify("x + 1 + x + 2"), "2*x + 3");
        assert_eq!(simplify("x/2 + x/2"), "x");
    }

    #[test]
    fn powers_are_merged() {
        assert_eq!(simplify("x * x"), "x^2");
        assert_eq!(simplify("x * x^2 * x^3"), "x^6");
        assert_eq!(simplify("x / x"), "1");
        assert_eq!(simplify("x^2 / x"), "x");
        assert_eq!(simplify("x^a * x^b"), "x^(a + b)");
        assert_eq!(simplify("2^(k + 1) / 2^k"), "2");
        assert_eq!(simplify("(x^2)^3"), "x^6");
        assert_eq!(simplify("(x^a)^2"), "x^(2*a)");
        assert_eq!(simplify("(2*x)^2"), "4*x^2");
        assert_eq!(simplify("(x*y)^2 / x"), "x*y^2");
    }

    #[test]
    fn identities_of_zero_and_one() {
        assert_eq!(simplify("0 * x + 1 * y + 0"), "y");
        assert_eq!(simplify("x^1"), "x");
        assert_eq!(simplify("x^0"), "1");
        assert_eq!(simplify("1^x"), "1");
        assert_eq!(simplify("0^2"), "0");
        assert_eq!(simplify("(x + 0)^(1 + 0)"), "x");
    }

    #[test]
    fn nested_structures_normalise_bottom_up() {
        assert_eq!(simplify("(a + a) * (b + b)"), "4*a*b");
        assert_eq!(simplify("2 * (x + x) + x"), "5*x");
        assert_eq!(simplify("(x + y) - (y + x)"), "0");
        assert_eq!(simplify("(x + y) * 2 - 2 * (y + x)"), "0");
        assert_eq!(simplify("3 * (x + 2*y) - x"), "2*x + 6*y");
        assert_eq!(simplify("-(a - b)"), "b - a");
    }

    #[test]
    fn shared_subterms_are_simplified_once_and_reused() {
        // `x + x` occurs under two different parents, so it is an atom of
        // the outer window and gets a window of its own.
        assert_eq!(simplify("f(x + x) + g(x + x)"), "f(2*x) + g(2*x)");
    }

    #[test]
    fn wide_windows_collect_like_terms_and_powers_after_indexing() {
        for op in [core::ADD, core::MUL] {
            let mut graph = Graph::new();
            let count = 2048;
            let symbols: Vec<_> = (0..count).map(|i| graph.sym(&format!("x{i}"))).collect();
            let expected = graph.node(op, &symbols);
            let twice = graph.int(2);
            let inverse = graph.int(-1);
            let mut input = Vec::with_capacity(2 * count);
            for number in [twice, inverse] {
                for &symbol in &symbols {
                    let term = if op == core::ADD {
                        graph.node(core::MUL, &[number, symbol])
                    } else {
                        graph.node(core::POW, &[symbol, number])
                    };
                    input.push(term);
                }
            }
            let original = graph.node(op, &input);
            let mut window = TreeWindow::carve(&graph, original, 20000);
            assert!(Collect.run(&mut graph, &mut window));
            assert_eq!(window.commit(&mut graph), expected);
        }
    }

    #[test]
    fn indexed_groups_compare_keys_even_when_fingerprints_collide() {
        let mut graph = Graph::new();
        let root = graph.sym("root");
        let mut window = TreeWindow::carve(&graph, root, 32);
        let keys: Vec<_> = (0..140)
            .map(|i| {
                let symbol = graph.sym(&format!("x{i}"));
                window.new_atom(&graph, symbol)
            })
            .collect();
        let mut groups = Groups::new(4096);
        for &cell in &keys {
            groups.add(&graph, &window, [cell], 42, Number::from(1));
        }
        for &cell in keys.iter().rev() {
            groups.add(&graph, &window, [cell], 42, Number::from(2));
        }
        assert!(groups.index.is_some());
        assert_eq!(groups.entries.len(), keys.len());
        for (group, cell) in groups.entries.iter().zip(keys) {
            assert_eq!(group.key, [cell]);
            assert_eq!(group.value, Number::from(3));
        }
    }
}

/// Exact powers of integers and fractions with rational exponents in
/// their normal form `c * m^(r/q)`: the integer part of the exponent split
/// off (`2^(3/2) = 2 * 2^(1/2)`), perfect powers taken out of the base
/// (`12^(1/2) = 2 * 3^(1/2)`) and fractions split (`(2/3)^(1/2) =
/// 2^(1/2) * 3^(-1/2)`).
struct Radical;

/// Largest `c` with `c^q | n` and the cofactor `n / c^q`, by trial
/// division (bases up to 10^12 only).
fn extract_power(
    n: u64,
    q: u32,
) -> Option<(u64, u64)> {
    if n > 1_000_000_000_000 || q < 2 {
        return None;
    }
    let (mut remaining, mut root, mut kept) = (n, 1_u64, 1_u64);
    let mut p = 2_u64;
    while p.checked_mul(p)? <= remaining {
        let mut count = 0_u32;
        while remaining % p == 0 {
            remaining /= p;
            count += 1;
        }
        root = root.checked_mul(p.checked_pow(count / q)?)?;
        kept = kept.checked_mul(p.checked_pow(count % q)?)?;
        p += 1;
    }
    Some((root, kept.checked_mul(remaining)?))
}

/// `n^e` for a positive integer `n` and rational non-integer `e` as
/// `(c, m, r/q)` with `n^e = c * m^(r/q)`, `0 < r < q`, `m` free of
/// `q`-th powers (`m = 1` when the power is exact).
fn radical_form(
    n: &num_bigint::BigInt,
    e: &num_rational::BigRational,
) -> Option<(num_rational::BigRational, u64, num_rational::BigRational)> {
    use num_traits::ToPrimitive;
    let n = n.to_u64()?;
    let q = e.denom().to_u32()?;
    let p = e.numer().clone();
    let k = num_integer::Integer::div_floor(&p, &num_bigint::BigInt::from(q));
    let r = &p - &k * num_bigint::BigInt::from(q);
    let (root, rest) = extract_power(n, q)?;
    let r_u32 = r.to_u32()?;
    let coefficient = num_rational::BigRational::from_integer(num_bigint::BigInt::from(n))
        .pow(k.to_i32()?)
        * num_rational::BigRational::from_integer(num_bigint::BigInt::from(root).pow(r_u32));
    let rest = if r_u32 == 0 { 1 } else { rest };
    Some((
        coefficient,
        rest,
        num_rational::BigRational::new(r, num_bigint::BigInt::from(q)),
    ))
}

impl Radical {
    /// `c * n1^e1 * n2^e2 * ... * rest` with every radical in normal form
    /// and all rational factors in `c`.
    fn product(
        graph: &mut Graph,
        node: NodeId,
    ) -> Outcome {
        use num_traits::One;
        use num_traits::Signed;
        let children = graph.children(node).to_vec();
        let mut coefficient = Number::from(1);
        let mut others = Vec::new();
        let mut radicals = Vec::new();
        let mut changed = false;
        for &c in &children {
            if let Some(n) = graph.as_number(c) {
                coefficient = coefficient.mul(n);
                continue;
            }
            let normal = (graph.op(c) == core::POW)
                .then(|| {
                    let &[b, e] = graph.children(c) else {
                        return None;
                    };
                    let b = graph.as_number(b)?.to_rational()?;
                    let e = graph.as_number(e)?.to_rational()?;
                    if !b.is_integer() || !b.is_positive() || e.is_integer() {
                        return None;
                    }
                    radical_form(&b.to_integer(), &e)
                })
                .flatten();
            match normal {
                | Some((c_part, rest, frac)) => {
                    if !c_part.is_one() {
                        changed = true;
                    }
                    coefficient = coefficient.mul(&Number::rat(c_part));
                    if rest == 1 {
                        changed = true;
                    } else {
                        radicals.push((rest, frac));
                    }
                },
                | None => others.push(c),
            }
        }
        if !changed || matches!(coefficient, Number::Float(_)) {
            return Outcome::Pass;
        }
        let mut factors = Vec::new();
        if !coefficient.is_one() {
            factors.push(graph.num(coefficient));
        }
        for (rest, frac) in radicals {
            let base = graph.int(i64::try_from(rest).unwrap_or(i64::MAX));
            let e = graph.num(Number::rat(frac));
            factors.push(graph.node(core::POW, &[base, e]));
        }
        factors.extend(others);
        Outcome::Equal(match factors.as_slice() {
            | [] => graph.int(1),
            | [only] => *only,
            | _ => graph.node(core::MUL, &factors),
        })
    }
}

impl Kernel for Radical {
    fn ops(&self) -> Vec<OpId> {
        vec![core::POW, core::MUL]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        use num_traits::Signed;
        use num_traits::ToPrimitive;
        use num_traits::Zero;
        let graph = &mut *cx.graph;
        if graph.op(node) == core::MUL {
            return Self::product(graph, node);
        }
        let &[base, exponent] = graph.children(node) else {
            return Outcome::Pass;
        };
        let (Some(b), Some(e)) = (
            graph.number_of(base).cloned(),
            graph.number_of(exponent).cloned(),
        ) else {
            return Outcome::Pass;
        };
        let (Some(b), Some(e)) = (b.to_rational(), e.to_rational()) else {
            return Outcome::Pass;
        };
        if e.is_integer() || !b.is_positive() {
            return Outcome::Pass;
        }
        // A fraction: numerator and denominator separately.
        if !b.is_integer() {
            let numer = graph.num(Number::rat(num_rational::BigRational::from_integer(
                b.numer().clone(),
            )));
            let denom = graph.num(Number::rat(num_rational::BigRational::from_integer(
                b.denom().clone(),
            )));
            let minus = graph.num(Number::rat(-e));
            let top = if b.numer() == &num_bigint::BigInt::from(1) {
                None
            } else {
                Some(graph.node(core::POW, &[numer, exponent]))
            };
            let bottom = graph.node(core::POW, &[denom, minus]);
            return Outcome::Equal(match top {
                | Some(t) => graph.node(core::MUL, &[t, bottom]),
                | None => bottom,
            });
        }
        let (Some(n), Some(q)) = (b.to_integer().to_u64(), e.denom().to_u32()) else {
            return Outcome::Pass;
        };
        let p = e.numer().clone();
        // e = k + r/q with 0 <= r < q
        let k = num_integer::Integer::div_floor(&p, &num_bigint::BigInt::from(q));
        let r = &p - &k * num_bigint::BigInt::from(q);
        let Some((root, rest)) = extract_power(n, q) else {
            return Outcome::Pass;
        };
        if k.is_zero() && root == 1 {
            return Outcome::Pass;
        }
        // n^(p/q) = n^k * root^r * rest^(r/q)
        let Some(r_u32) = r.to_u32() else {
            return Outcome::Pass;
        };
        let coefficient = num_rational::BigRational::from_integer(num_bigint::BigInt::from(n))
            .pow(k.to_i32().unwrap_or(0))
            * num_rational::BigRational::from_integer(num_bigint::BigInt::from(root).pow(r_u32));
        let c = graph.num(Number::rat(coefficient));
        if rest == 1 || r.is_zero() {
            return Outcome::Equal(c);
        }
        let rest_node = graph.int(i64::try_from(rest).unwrap_or(i64::MAX));
        let fraction = graph.num(Number::rat(num_rational::BigRational::new(
            r,
            num_bigint::BigInt::from(q),
        )));
        let radical = graph.node(core::POW, &[rest_node, fraction]);
        Outcome::Equal(graph.node(core::MUL, &[c, radical]))
    }
}

#[cfg(test)]
mod radical_tests {
    use crate::rules::testing::simplify;

    #[test]
    fn radicals_in_normal_form() {
        let run = |s: &str| simplify(&[super::arith()], s);
        assert_eq!(run("-1/2*2^(3/2)"), "-2^(1/2)");
        assert_eq!(run("3*12^(1/2)"), "6*3^(1/2)");
        assert_eq!(run("8^(2/3)"), "4");
        assert_eq!(run("2*2^(-1/2)"), "2^(1/2)");
        assert_eq!(run("x*18^(1/2)/3"), "2^(1/2)*x");
    }

    #[test]
    fn named_arithmetic_participates_in_parent_cancellation() {
        // The printer can render an unreduced call as infix arithmetic.
        // Require cancellations across the call boundary to prove that the
        // parent sees the canonical children before collection.
        let sets = [super::arith()];
        for (src, expected) in [
            ("x + sub(y, x)", "y"),
            ("x + neg(x)", "0"),
            ("divide(x, y)*y", "x"),
            ("divide(x, y)*divide(y, z)*z", "x"),
            ("divide(sub(x, x), sub(y, y))", "NaN"),
        ] {
            assert_eq!(simplify(&sets, src), expected, "{src}");
        }
    }

    #[test]
    fn sugar_nodes_are_eliminated_and_simplify_unwraps() {
        let sets = [super::arith(), crate::rules::elementary::elementary()];
        assert_eq!(simplify(&sets, "sub(x, y)"), "x - y");
        assert_eq!(simplify(&sets, "x + sub(1, y)"), "x - y + 1");
        assert_eq!(simplify(&sets, "neg(x)"), "-x");
        assert_eq!(simplify(&sets, "divide(x^2, x)"), "x");
        assert_eq!(simplify(&sets, "simplify(x + x)"), "2*x");
        assert_eq!(simplify(&sets, "simplify(simplify(x + x))"), "2*x");
        assert_eq!(simplify(&sets, "simplify(2)"), "2");
        assert_eq!(simplify(&sets, "0/0"), "NaN");
        assert_eq!(simplify(&sets, "0/(1 - 1) + 1"), "NaN");
    }
}
