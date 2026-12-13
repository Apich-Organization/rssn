//! Patterns: the declarative half of the rule language.
//!
//! A [`Pat`] is a term with holes. It can be parsed from text
//! (`"sin(?x)^2 + cos(?x)^2"`), matched against an e-node of a [`Graph`]
//! (e-matching, modulo the equalities the graph knows) and instantiated
//! back into the graph under a substitution.
//!
//! # Matching modulo associativity and commutativity
//!
//! Commutative operators are matched under every assignment of pattern
//! children to node children. When the *root* of a pattern is an associative
//! commutative operator and the node has more children than the pattern,
//! the surplus children are collected as the **rest** of the match:
//! `?a + ?a` matches `x + y + x` with `?a = x`, rest `= [y]`. Instantiating
//! the right-hand side re-attaches the rest, which is sound because
//! `f(p…, r…) = f(f(p…), r…)` for associative `f`.
//!
//! Below the root there is nowhere to re-attach a rest, so a *nested*
//! associative-commutative pattern must account for every operand. To make
//! that practical, when the node has more operands than the pattern and the
//! pattern's **last** operand is a bare variable, that variable absorbs all
//! the operands the others did not take: in
//! `integral(?c * ?f, ?x) => ?c * integral(?f, ?x)` the pattern `?c * ?f`
//! matches `2 * x * sin(x)` with `?c = 2`, `?f = x * sin(x)` (and with the
//! other choices of `?c`).

mod injection;

use std::fmt;

use super::id::NodeId;
use super::id::OpId;
use super::number::Number;
use super::op::Arity;
use super::op::OpFlags;
use super::op::core;
use super::store::Graph;

/// A term with holes.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Pat {
    /// A hole, identified by its index in the substitution.
    Var(u32),
    /// Matches any class known to equal this number.
    Num(Number),
    /// Matches the class of this concrete node (symbols, other literals).
    Exact(NodeId),
    /// An operator applied to sub-patterns.
    Node(OpId, Vec<Self>),
}

/// A successful match of a pattern against an e-node.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Match {
    /// The matched e-node.
    pub root: NodeId,
    /// Binding of each pattern variable to a concrete node of the matched
    /// class. Unbound variables (those not occurring in the pattern) are
    /// [`NodeId::NONE`].
    pub subst: Vec<NodeId>,
    /// Children of the root left over by an associative-commutative match.
    pub rest: Vec<NodeId>,
    /// Variables bound to *several* operands of a nested associative
    /// operator: `(variable, operator, operands)`. Their entry in `subst`
    /// is [`NodeId::NONE`] until [`Match::materialize`] builds the node.
    pub multi: Vec<(u32, OpId, Vec<NodeId>)>,
}

impl Match {
    /// The complete substitution, building `operator(operands...)` for
    /// every variable that absorbed several operands.
    pub fn materialize(
        &self,
        graph: &mut Graph,
    ) -> Vec<NodeId> {
        if self.multi.is_empty() {
            return self.subst.clone();
        }
        let mut buf = Vec::new();
        let _ = self.materialize_into(graph, &mut buf);
        buf
    }

    pub(super) fn materialize_into<'a>(
        &'a self,
        graph: &mut Graph,
        buf: &'a mut Vec<NodeId>,
    ) -> &'a [NodeId] {
        if self.multi.is_empty() {
            return &self.subst;
        }
        buf.clear();
        buf.extend_from_slice(&self.subst);
        for (var, op, operands) in &self.multi {
            if let Some(slot) = buf.get_mut(*var as usize) {
                *slot = graph.node(*op, operands);
            }
        }
        buf.as_slice()
    }
}

/// Error produced while parsing pattern or rule text.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ParseError {
    /// What went wrong.
    pub message: String,
    /// Byte offset into the source text.
    pub offset: usize,
}

impl fmt::Display for ParseError {
    fn fmt(
        &self,
        f: &mut fmt::Formatter<'_>,
    ) -> fmt::Result {
        write!(f, "{} at offset {}", self.message, self.offset)
    }
}

impl std::error::Error for ParseError {}

/// Names of the variables of a parsed pattern, in index order.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct VarNames(Vec<String>);

impl VarNames {
    /// Index of `name`, allocating a new variable if needed.
    pub fn index(
        &mut self,
        name: &str,
    ) -> u32 {
        if let Some(i) = self.0.iter().position(|n| n == name) {
            return u32::try_from(i).unwrap_or(u32::MAX);
        }
        self.0.push(name.to_owned());
        u32::try_from(self.0.len().saturating_sub(1)).unwrap_or(u32::MAX)
    }

    /// Index of `name` if it has been seen.
    #[must_use]
    pub fn get(
        &self,
        name: &str,
    ) -> Option<u32> {
        self.0
            .iter()
            .position(|n| n == name)
            .and_then(|i| u32::try_from(i).ok())
    }

    /// Number of variables.
    #[must_use]
    pub const fn len(&self) -> usize {
        self.0.len()
    }

    /// Whether no variable has been seen.
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.0.is_empty()
    }
}

// ----------------------------------------------------------------------
// Parsing
// ----------------------------------------------------------------------

/// Recursive-descent parser for the infix term syntax.
///
/// ```text
/// expr  := sum (('=' | '==') sum)?
/// sum   := term (('+' | '-') term)*
/// term  := unary (('*' | '/') unary)*
/// unary := '-' unary | power
/// power := atom ('^' unary)?
/// atom  := NUMBER | '?' IDENT | IDENT '(' expr,* ')' | IDENT | '(' expr ')'
/// ```
///
/// Subtraction, negation and division are sugar for the canonical
/// `add` / `mul` / `pow` forms, so no rule ever has to mention them.
pub(crate) struct Parser<'a> {
    src: &'a str,
    pos: usize,
    graph: &'a mut Graph,
    vars: &'a mut VarNames,
    /// Treat `f(x)` with an unregistered `f` as `apply(f, x)` instead of an
    /// error. Wanted for user input, not for rule definitions.
    lenient: bool,
}

impl<'a> Parser<'a> {
    pub(crate) const fn new(
        src: &'a str,
        graph: &'a mut Graph,
        vars: &'a mut VarNames,
        lenient: bool,
    ) -> Self {
        Self {
            src,
            pos: 0,
            graph,
            vars,
            lenient,
        }
    }

    pub(crate) const fn offset(&self) -> usize {
        self.pos
    }

    fn err<T>(
        &self,
        message: impl Into<String>,
    ) -> Result<T, ParseError> {
        Err(ParseError {
            message: message.into(),
            offset: self.pos,
        })
    }

    fn rest(&self) -> &'a str {
        self.src.get(self.pos..).unwrap_or("")
    }

    pub(crate) fn skip_ws(&mut self) {
        let trimmed = self.rest().trim_start();
        self.pos = self.src.len().saturating_sub(trimmed.len());
    }

    fn peek(&mut self) -> Option<char> {
        self.skip_ws();
        self.rest().chars().next()
    }

    /// Consumes `token` if it is next.
    pub(crate) fn eat(
        &mut self,
        token: &str,
    ) -> bool {
        self.skip_ws();
        if self.rest().starts_with(token) {
            self.pos = self.pos.saturating_add(token.len());
            true
        } else {
            false
        }
    }

    pub(crate) fn at_end(&mut self) -> bool {
        self.peek().is_none()
    }

    pub(crate) fn ident(&mut self) -> Option<&'a str> {
        self.skip_ws();
        let rest = self.rest();
        let first = rest.chars().next()?;
        if !(first.is_alphabetic() || first == '_') {
            return None;
        }
        let len = rest
            .find(|c: char| !(c.is_alphanumeric() || c == '_'))
            .unwrap_or(rest.len());
        self.pos = self.pos.saturating_add(len);
        rest.get(..len)
    }

    fn number(&mut self) -> Result<Number, ParseError> {
        let rest = self.rest();
        let mut len = rest
            .find(|c: char| !c.is_ascii_digit())
            .unwrap_or(rest.len());
        let mut is_float = false;
        let after = rest.get(len..).unwrap_or("");
        let mut chars = after.chars();
        if chars.next() == Some('.') && chars.next().is_some_and(|c| c.is_ascii_digit()) {
            is_float = true;
            let frac = after.get(1..).unwrap_or("");
            let frac_len = frac
                .find(|c: char| !c.is_ascii_digit())
                .unwrap_or(frac.len());
            len = len.saturating_add(1).saturating_add(frac_len);
        }
        let after = rest.get(len..).unwrap_or("");
        if after.starts_with(['e', 'E']) {
            let exp = after.get(1..).unwrap_or("");
            let sign = usize::from(exp.starts_with(['+', '-']));
            let digits = exp.get(sign..).unwrap_or("");
            let digit_len = digits
                .find(|c: char| !c.is_ascii_digit())
                .unwrap_or(digits.len());
            if digit_len > 0 {
                is_float = true;
                len = len
                    .saturating_add(1)
                    .saturating_add(sign)
                    .saturating_add(digit_len);
            }
        }
        let text = rest.get(..len).unwrap_or("");
        let parsed = if is_float {
            text.parse::<f64>().ok().map(Number::Float)
        } else {
            text.parse::<num_bigint::BigInt>().ok().map(Number::Int)
        };
        match parsed {
            | Some(n) => {
                self.pos = self.pos.saturating_add(len);
                Ok(n)
            },
            | None => self.err(format!("malformed number `{text}`")),
        }
    }

    fn mk(
        &self,
        op: OpId,
        children: Vec<Pat>,
    ) -> Pat {
        // Fold literal arithmetic so that `1/2` is one rational literal and
        // `-3` one integer literal.
        if let [Pat::Num(a), Pat::Num(b)] = children.as_slice() {
            let folded = match op {
                | core::ADD => Some(a.add(b)),
                | core::MUL => Some(a.mul(b)),
                | core::POW if a.is_exact() => a.pow(b),
                | _ => None,
            };
            if let Some(n) = folded {
                return Pat::Num(n);
            }
        }
        if !self.graph.ops().get(op).flags.has(OpFlags::ASSOCIATIVE) {
            return Pat::Node(op, children);
        }
        let mut flat = Vec::with_capacity(children.len());
        for child in children {
            match child {
                | Pat::Node(inner, grand) if inner == op => flat.extend(grand),
                | other => flat.push(other),
            }
        }
        if self.lenient && (op == core::ADD || op == core::MUL) {
            // A concrete term: merge its literals and drop the identity
            // element, so that `a - 2*b` and `a + (-2)*b` are one term.
            // Rule patterns are left exactly as written.
            let identity = Number::from(i64::from(op == core::MUL));
            let mut literal = identity.clone();
            flat.retain(|child| {
                match child {
                    | Pat::Num(n) => {
                        literal = if op == core::ADD {
                            literal.add(n)
                        } else {
                            literal.mul(n)
                        };
                        false
                    },
                    | _ => true,
                }
            });
            if literal != identity || flat.is_empty() {
                flat.insert(0, Pat::Num(literal));
            }
            if flat.len() == 1 {
                return flat.swap_remove(0);
            }
        }
        Pat::Node(op, flat)
    }

    /// A sum, optionally followed by `= sum` to form an equation.
    pub(crate) fn expr(&mut self) -> Result<Pat, ParseError> {
        let lhs = self.sum()?;
        self.skip_ws();
        // `=>` and `<=>` belong to the rule syntax, not to the term.
        if self.rest().starts_with('=') && !self.rest().starts_with("=>") {
            // `==` is the source-language spelling of the same equation.
            if !self.eat("==") {
                self.eat("=");
            }
            let rhs = self.sum()?;
            return Ok(Pat::Node(core::EQ, vec![lhs, rhs]));
        }
        Ok(lhs)
    }

    fn sum(&mut self) -> Result<Pat, ParseError> {
        let mut lhs = self.term()?;
        loop {
            if self.eat("+") {
                let rhs = self.term()?;
                lhs = self.mk(core::ADD, vec![lhs, rhs]);
            } else if self.peek() == Some('-') {
                self.eat("-");
                let rhs = self.term()?;
                let neg = self.mk(core::MUL, vec![Pat::Num(Number::from(-1)), rhs]);
                lhs = self.mk(core::ADD, vec![lhs, neg]);
            } else {
                return Ok(lhs);
            }
        }
    }

    fn term(&mut self) -> Result<Pat, ParseError> {
        let mut lhs = self.unary()?;
        loop {
            if self.eat("*") {
                let rhs = self.unary()?;
                lhs = self.mk(core::MUL, vec![lhs, rhs]);
            } else if self.eat("/") {
                let inv = match self.unary()? {
                    // 1/b^e is b^(-e) for a literal exponent.
                    | Pat::Node(core::POW, mut parts)
                        if matches!(parts.as_slice(), [_, Pat::Num(_)]) =>
                    {
                        if let Some(Pat::Num(e)) = parts.last_mut() {
                            *e = e.neg();
                        }
                        Pat::Node(core::POW, parts)
                    },
                    | rhs => self.mk(core::POW, vec![rhs, Pat::Num(Number::from(-1))]),
                };
                lhs = self.mk(core::MUL, vec![lhs, inv]);
            } else {
                return Ok(lhs);
            }
        }
    }

    fn unary(&mut self) -> Result<Pat, ParseError> {
        if self.peek() == Some('-') {
            self.eat("-");
            let inner = self.unary()?;
            return Ok(self.mk(core::MUL, vec![Pat::Num(Number::from(-1)), inner]));
        }
        let base = self.atom()?;
        if self.eat("^") {
            let exp = self.unary()?;
            return Ok(self.mk(core::POW, vec![base, exp]));
        }
        Ok(base)
    }

    fn atom(&mut self) -> Result<Pat, ParseError> {
        match self.peek() {
            | Some(c) if c.is_ascii_digit() => self.number().map(Pat::Num),
            | Some('(') => {
                self.eat("(");
                let inner = self.expr()?;
                if self.eat(")") {
                    Ok(inner)
                } else {
                    self.err("expected `)`")
                }
            },
            | Some('?') => {
                self.eat("?");
                match self.ident() {
                    | Some(name) => Ok(Pat::Var(self.vars.index(name))),
                    | None => self.err("expected a variable name after `?`"),
                }
            },
            | Some('∞') => {
                self.eat("∞");
                match self.graph.ops().lookup("oo") {
                    | Some(op) if self.graph.ops().get(op).arity == Arity::Fixed(0) => {
                        Ok(Pat::Node(op, Vec::new()))
                    },
                    | _ => Ok(Pat::Exact(self.graph.sym("∞"))),
                }
            },
            | Some(_) => {
                let start = self.pos;
                let Some(mut name) = self.ident() else {
                    return self.err("expected a term");
                };
                // A plugin operator keeps its namespace in its name
                // (`mydomain/softplus`). The longer name is taken only when it
                // is a registered operator, so `a/b` stays a division.
                name = self.namespaced(name);
                if self.eat("(") {
                    let mut args = Vec::new();
                    if !self.eat(")") {
                        loop {
                            args.push(self.expr()?);
                            if self.eat(")") {
                                break;
                            }
                            if !self.eat(",") {
                                return self.err("expected `,` or `)`");
                            }
                        }
                    }
                    self.call(name, args, start)
                } else {
                    let op = self.graph.ops().lookup(name).or_else(|| {
                        let alias = match name {
                            | "π" => "pi",
                            | "inf" | "infinity" | "∞" => "oo",
                            | _ => return None,
                        };
                        self.graph.ops().lookup(alias)
                    });
                    match op {
                        | Some(op) if self.graph.ops().get(op).arity == Arity::Fixed(0) => {
                            Ok(Pat::Node(op, Vec::new()))
                        },
                        | _ => Ok(Pat::Exact(self.graph.sym(name))),
                    }
                }
            },
            | None => self.err("unexpected end of input"),
        }
    }

    /// Extends `name` over `/segment`s while the longer name is a registered
    /// operator; the text is contiguous, so the result is a slice of it.
    fn namespaced(
        &mut self,
        name: &'a str,
    ) -> &'a str {
        let src: &'a str = self.src;
        let Some(begin) = self.pos.checked_sub(name.len()) else {
            return name;
        };
        let mut best = name;
        let mut end = self.pos;
        loop {
            let rest = src.get(end..).unwrap_or("");
            let Some(after) = rest.strip_prefix('/') else {
                break;
            };
            let Some(first) = after.chars().next() else {
                break;
            };
            if !(first.is_alphabetic() || first == '_') {
                break;
            }
            let len = after
                .find(|c: char| !(c.is_alphanumeric() || c == '_'))
                .unwrap_or(after.len());
            end = end.saturating_add(1).saturating_add(len);
            let Some(candidate) = src.get(begin..end) else {
                break;
            };
            if self.graph.ops().lookup(candidate).is_some() {
                best = candidate;
                self.pos = end;
            }
        }
        best
    }

    fn call(
        &mut self,
        name: &str,
        args: Vec<Pat>,
        start: usize,
    ) -> Result<Pat, ParseError> {
        match self.graph.ops().lookup(name) {
            | Some(op) => {
                let desc = self.graph.ops().get(op);
                // Leaf constructors are identities on matching payloads.
                // Building a normal operator node here would lose that payload.
                if self.lenient
                    && let [arg] = args.as_slice()
                {
                    match (op, arg) {
                        | (core::LIT, Pat::Num(_)) => return Ok(arg.clone()),
                        | (core::SYM | core::LIT, Pat::Exact(n)) if self.graph.op(*n) == op => {
                            return Ok(arg.clone());
                        },
                        | _ => {},
                    }
                }
                if !desc.arity.accepts(args.len()) || desc.flags.has(OpFlags::LEAF) {
                    return Err(ParseError {
                        message: format!("operator `{name}` cannot take {} arguments", args.len()),
                        offset: start,
                    });
                }
                Ok(self.mk(op, args))
            },
            | None if self.lenient => {
                let mut children = vec![Pat::Exact(self.graph.sym(name))];
                children.extend(args);
                Ok(Pat::Node(core::APPLY, children))
            },
            | None => {
                Err(ParseError {
                    message: format!("unknown operator `{name}`"),
                    offset: start,
                })
            },
        }
    }
}

impl Pat {
    /// Parses a pattern. Unknown function names are errors.
    ///
    /// # Errors
    /// Returns a [`ParseError`] describing the first problem in `src`.
    pub fn parse(
        src: &str,
        graph: &mut Graph,
        vars: &mut VarNames,
    ) -> Result<Self, ParseError> {
        let mut parser = Parser::new(src, graph, vars, false);
        let pat = parser.expr()?;
        if parser.at_end() {
            Ok(pat)
        } else {
            parser.err("unexpected trailing input")
        }
    }

    /// Operator at the root, if the pattern is an application.
    #[must_use]
    pub const fn root_op(&self) -> Option<OpId> {
        match self {
            | Self::Node(op, _) => Some(*op),
            | _ => None,
        }
    }

    /// Collects the variables occurring in the pattern into `out`.
    pub fn vars(
        &self,
        out: &mut Vec<u32>,
    ) {
        match self {
            | Self::Var(v) => {
                if !out.contains(v) {
                    out.push(*v);
                }
            },
            | Self::Node(_, children) => children.iter().for_each(|c| c.vars(out)),
            | Self::Num(_) | Self::Exact(_) => {},
        }
    }

    /// Builds the term obtained by replacing every variable with its
    /// binding. Returns `None` if a variable is unbound.
    pub fn instantiate(
        &self,
        graph: &mut Graph,
        subst: &[NodeId],
    ) -> Option<NodeId> {
        match self {
            | Self::Var(v) => subst.get(*v as usize).copied().filter(|n| !n.is_none()),
            | Self::Num(n) => Some(graph.num(n.clone())),
            | Self::Exact(node) => Some(*node),
            | Self::Node(op, children) => {
                let mut stack = [NodeId::NONE; 4];
                let mut heap = Vec::new();
                let built: &mut [NodeId] = if children.len() <= stack.len() {
                    stack.get_mut(..children.len()).unwrap_or(&mut [])
                } else {
                    heap.resize(children.len(), NodeId::NONE);
                    &mut heap
                };
                for (slot, child) in built.iter_mut().zip(children) {
                    *slot = child.instantiate(graph, subst)?;
                }
                graph.try_node(*op, built)
            },
        }
    }

    /// Finds every way this pattern matches the e-node `root`, up to
    /// `limit` matches.
    #[must_use]
    pub fn matches(
        &self,
        graph: &Graph,
        root: NodeId,
        nvars: usize,
        limit: usize,
    ) -> Vec<Match> {
        let mut fuel = usize::MAX;
        self.matches_bounded(graph, root, nvars, limit, &mut fuel)
    }

    /// Like [`Pat::matches`], but gives up once `fuel` search steps have
    /// been spent; `fuel` is decremented by the steps taken.
    ///
    /// Matching modulo associativity and commutativity against classes
    /// with many members can take exponentially long without finding
    /// anything. A scheduler passes a budget and treats a rule that runs
    /// out of it like one that matched too often.
    #[must_use]
    pub fn matches_bounded(
        &self,
        graph: &Graph,
        root: NodeId,
        nvars: usize,
        limit: usize,
        fuel: &mut usize,
    ) -> Vec<Match> {
        let mut out = Vec::new();
        let mut scratch = MatchScratch::default();
        self.matches_into(graph, root, nvars, limit, fuel, &mut scratch, &mut out);
        out
    }

    /// Appends the matches of this pattern at `root` to `out`, stopping
    /// once `out` holds `limit` entries or `fuel` runs out.
    ///
    /// The goal stack and injection workspaces in `scratch` are reused
    /// across roots. Wide AC matches also pay fuel for domain words and
    /// for the operand lists copied into their output.
    #[allow(
        clippy::too_many_arguments,
        reason = "scheduler and matcher helpers thread explicit graph state"
    )]
    pub fn matches_into<'p>(
        &'p self,
        graph: &Graph,
        root: NodeId,
        nvars: usize,
        limit: usize,
        fuel: &mut usize,
        scratch: &mut MatchScratch<'p>,
        out: &mut Vec<Match>,
    ) {
        let Self::Node(op, pats) = self else {
            return;
        };
        if graph.op(root) != *op || out.len() >= limit {
            return;
        }
        scratch.goals.clear();
        scratch.trail.clear();
        scratch.used.clear();
        scratch.subst.clear();
        scratch.subst.resize(nvars, NodeId::NONE);
        scratch.multi.clear();
        scratch.want.clear();
        scratch.have.clear();
        let MatchScratch {
            goals,
            trail,
            used,
            subst,
            plans,
            multi,
            want,
            have,
        } = scratch;
        let mut matcher = Matcher {
            graph,
            limit,
            out,
            root,
            multi,
            fuel: *fuel,
            trail,
            used,
            plans,
            want,
            have,
            root_children: &[],
            root_window: None,
        };
        let flags = graph.ops().get(*op).flags;
        let children = graph.children(root);
        if flags.has(OpFlags::COMMUTATIVE) {
            let allow_rest = flags.has(OpFlags::ASSOCIATIVE);
            if pats.len() == children.len() || (allow_rest && pats.len() < children.len()) {
                matcher.root_children = children;
                matcher.assign(pats, children, goals, subst, Mode::Root, &[]);
            }
        } else if pats.len() == children.len() {
            goals.extend(pats.iter().zip(children.iter().copied()).rev());
            matcher.solve(goals, subst, &[]);
            goals.clear();
        }
        *fuel = matcher.fuel;
    }

    /// The depth of the pattern: `0` for a variable or literal, one more
    /// than the deepest argument for an application.
    ///
    /// A match rooted at a node only inspects classes at most this many
    /// child steps below it, which is what lets the scheduler skip nodes
    /// whose neighbourhood has not changed since a rule last searched them.
    #[must_use]
    pub fn depth(&self) -> usize {
        match self {
            | Self::Node(_, children) => {
                children
                    .iter()
                    .map(Self::depth)
                    .max()
                    .unwrap_or(0)
                    .saturating_add(1)
            },
            | Self::Var(_) | Self::Num(_) | Self::Exact(_) => 0,
        }
    }
}

/// Reusable working memory of the matcher (see [`Pat::matches_into`]).
#[derive(Debug, Default)]
pub struct MatchScratch<'p> {
    goals: Vec<(&'p Pat, NodeId)>,
    trail: Vec<Undo<'p>>,
    used: Vec<bool>,
    subst: Vec<NodeId>,
    plans: Vec<injection::Plan>,
    multi: Vec<(u32, OpId, Vec<NodeId>)>,
    want: Vec<u32>,
    have: Vec<u32>,
}

/// Which kind of commutative assignment [`Matcher::assign`] performs.
#[derive(Clone, Copy)]
enum Mode {
    /// At the root: unassigned children become the match's `rest`.
    Root,
    /// Below the root: every child must be consumed by a pattern.
    Exact,
    /// Below the root, the variable absorbs the children left over, as an
    /// application of the operator.
    Absorb(u32, OpId),
}

/// One deterministic goal, its old stack height after popping, and
/// whether it introduced a binding to undo at the next choice point.
#[derive(Debug)]
struct Undo<'p> {
    pat: &'p Pat,
    node: NodeId,
    height: usize,
    introduced: bool,
}

struct Matcher<'g, 'o, 'u, 'p> {
    trail: &'u mut Vec<Undo<'p>>,
    graph: &'g Graph,
    limit: usize,
    out: &'o mut Vec<Match>,
    root: NodeId,
    /// Variables currently bound to several operands of a nested node.
    multi: &'u mut Vec<(u32, OpId, Vec<NodeId>)>,
    /// Search steps left.
    fuel: usize,
    /// Arena of "child already assigned" flags; each commutative
    /// assignment owns a window `[base, base + children)` of it.
    used: &'u mut Vec<bool>,
    /// Free workspaces. Each active assignment owns one plan until backtracking.
    plans: &'u mut Vec<injection::Plan>,
    want: &'u mut Vec<u32>,
    have: &'u mut Vec<u32>,
    /// The root's children and, during a commutative root assignment, the
    /// base of its window: the match's `rest` is computed from them only
    /// when a match is emitted, not for every tentative placement.
    root_children: &'g [NodeId],
    root_window: Option<usize>,
}

impl<'p> Matcher<'_, '_, '_, 'p> {
    const fn exhausted(&self) -> bool {
        self.out.len() >= self.limit || self.fuel == 0
    }

    fn is_used(
        &self,
        slot: usize,
    ) -> bool {
        self.used.get(slot).copied().unwrap_or(true)
    }

    #[allow(
        clippy::indexing_slicing,
        clippy::arithmetic_side_effects,
        reason = "plan choices index the current operand window and depth is guarded before popping"
    )]
    /// Tries every injection of `pats` into `children` (commutative
    /// matching), pushing one goal per assigned child onto `goals` and
    /// solving them once every pattern is placed. `goals` is restored on
    /// return; `rest` is the outer remainder threaded through below the
    /// root.
    fn assign(
        &mut self,
        pats: &'p [Pat],
        children: &[NodeId],
        goals: &mut Vec<(&'p Pat, NodeId)>,
        subst: &mut Vec<NodeId>,
        mode: Mode,
        rest: &[NodeId],
    ) {
        if self.exhausted() {
            return;
        }
        let mut plan = self.plans.pop().unwrap_or_default();
        if !plan.prepare(
            self.graph,
            pats,
            children,
            &injection::Bindings {
                subst,
                multi: self.multi,
                absorbing: match mode {
                    | Mode::Absorb(var, _) => Some(var),
                    | _ => None,
                },
            },
            &mut self.fuel,
        ) {
            self.plans.push(plan);
            return;
        }
        let base = self.used.len();
        let height = goals.len();
        self.used.resize(base.saturating_add(children.len()), false);
        let mut depth = 0_usize;
        while !self.exhausted() {
            self.fuel -= 1;
            if let Some(pat) = pats.get(depth) {
                if let Some(i) = plan.choose(depth, &self.used[base..]) {
                    self.used[base + i] = true;
                    goals.push((pat, children[i]));
                    depth += 1;
                    continue;
                }
                plan.reset(depth);
            } else {
                match mode {
                    | Mode::Root => {
                        self.root_window = Some(base);
                        self.solve(goals, subst, &[]);
                        self.root_window = None;
                    },
                    | Mode::Exact => self.solve(goals, subst, rest),
                    | Mode::Absorb(var, op) => {
                        if !injection::spend(&mut self.fuel, children.len().div_ceil(64)) {
                            break;
                        }
                        let left = self.unused(children, base);
                        if self.accepts_absorption(var, op, &left, subst) {
                            let bound = subst.get(var as usize).is_some_and(|id| !id.is_none())
                                || self.multi.iter().any(|(slot, _, _)| *slot == var);
                            if !bound {
                                self.multi.push((var, op, left));
                            }
                            self.solve(goals, subst, rest);
                            if !bound {
                                self.multi.pop();
                            }
                        }
                    },
                }
            }
            if depth == 0 {
                break;
            }
            depth -= 1;
            goals.pop();
            self.used[base + plan.release(depth)] = false;
        }
        goals.truncate(height);
        self.used.truncate(base);
        self.plans.push(plan);
    }

    /// The children of the current assignment window not assigned yet.
    fn unused(
        &self,
        children: &[NodeId],
        base: usize,
    ) -> Vec<NodeId> {
        children
            .iter()
            .enumerate()
            .filter(|&(i, _)| !self.is_used(base.saturating_add(i)))
            .map(|(_, &c)| c)
            .collect()
    }

    /// Repeated absorptions use the same AC multiset as the first one.
    /// A concrete binding can come before or after a nested occurrence.
    fn accepts_absorption(
        &mut self,
        var: u32,
        op: OpId,
        operands: &[NodeId],
        subst: &[NodeId],
    ) -> bool {
        let Some(&bound) = subst.get(var as usize) else {
            return false;
        };
        if !bound.is_none() {
            return contains_product(
                self.graph,
                self.graph.find(bound),
                op,
                operands,
                self.want,
                self.have,
            );
        }
        let Some((_, previous, old)) = self.multi.iter().find(|(slot, _, _)| *slot == var) else {
            return true;
        };
        operand_key(self.graph, old, self.want);
        operand_key(self.graph, operands, self.have);
        if *previous == op && self.want == self.have {
            return true;
        }
        // Two different products may have been proved equal before
        // either occurrence binds the hole to a concrete node.
        self.graph
            .ac_class(*previous, self.want)
            .is_some_and(|class| self.graph.ac_class(op, self.have) == Some(class))
    }

    /// Collapse deterministic paths iteratively. In particular a flat
    /// n-ary match of n leaves takes no additional Rust call frames.
    /// Only actual choices and nested assignments recurse.
    fn solve(
        &mut self,
        goals: &mut Vec<(&'p Pat, NodeId)>,
        subst: &mut Vec<NodeId>,
        rest: &[NodeId],
    ) {
        let checkpoint = self.trail.len();
        let graph = self.graph;
        while !self.exhausted() {
            self.fuel -= 1;
            let Some((pat, node)) = goals.pop() else {
                self.emit(subst, rest);
                break;
            };
            self.trail.push(Undo {
                pat,
                node,
                height: goals.len(),
                introduced: false,
            });
            let class = graph.find(node);
            match pat {
                | Pat::Var(v) => {
                    let Some(slot) = subst.get_mut(*v as usize) else {
                        break;
                    };
                    if let Some((_, op, operands)) = self.multi.iter().find(|(var, _, _)| var == v)
                    {
                        if !contains_product(graph, class, *op, operands, self.want, self.have) {
                            break;
                        }
                    } else if slot.is_none() {
                        *slot = node;
                        if let Some(entry) = self.trail.last_mut() {
                            entry.introduced = true;
                        }
                    } else if graph.find(*slot) != class {
                        break;
                    }
                },
                | Pat::Num(value) => {
                    if graph.class_number(class) != Some(value) {
                        break;
                    }
                },
                | Pat::Exact(target) => {
                    if graph.find(*target) != class {
                        break;
                    }
                },
                | Pat::Node(op, pats) => {
                    if !graph.ops().get(*op).flags.has(OpFlags::COMMUTATIVE) {
                        let mut candidates = graph.enodes(class).filter(|&id| {
                            graph.op(id) == *op && graph.children(id).len() == pats.len()
                        });
                        let Some(only) = candidates.next() else { break };
                        if candidates.next().is_none() {
                            goals.extend(
                                pats.iter().zip(graph.children(only).iter().copied()).rev(),
                            );
                            continue;
                        }
                    }
                    self.alternatives(node, *op, pats, goals, subst, rest);
                    break;
                },
            }
        }
        while self.trail.len() > checkpoint {
            let Some(undo) = self.trail.pop() else { break };
            if undo.introduced
                && let Pat::Var(v) = undo.pat
                && let Some(slot) = subst.get_mut(*v as usize)
            {
                *slot = NodeId::NONE;
            }
            goals.truncate(undo.height);
            goals.push((undo.pat, undo.node));
        }
    }

    fn emit(
        &mut self,
        subst: &[NodeId],
        rest: &[NodeId],
    ) {
        // Bound output memory too. Otherwise a single flat root
        // could copy its entire remainder up to match_limit times.
        let copied = self.multi.iter().fold(
            self.root_children.len().saturating_add(subst.len()),
            |size, (_, _, values)| size.saturating_add(values.len()),
        );
        if copied > 64 && !injection::spend(&mut self.fuel, copied) {
            return;
        }
        let rest = match self.root_window {
            | Some(base) => self.unused(self.root_children, base),
            | None => rest.to_vec(),
        };
        self.out.push(Match {
            root: self.root,
            subst: subst.to_vec(),
            rest,
            multi: self.multi.clone(),
        });
    }

    fn alternatives(
        &mut self,
        node: NodeId,
        op: OpId,
        pats: &'p [Pat],
        goals: &mut Vec<(&'p Pat, NodeId)>,
        subst: &mut Vec<NodeId>,
        rest: &[NodeId],
    ) {
        let graph = self.graph;
        let class = graph.find(node);
        let flags = graph.ops().get(op).flags;
        let commutative = flags.has(OpFlags::COMMUTATIVE);
        for enode in graph.enodes(class) {
            if self.exhausted() {
                break;
            }
            if graph.op(enode) != op {
                continue;
            }
            let children = graph.children(enode);
            if commutative && children.len() > pats.len() {
                // A final variable can bind the remaining operands
                // or check them against an earlier binding.
                if let Some((Pat::Var(v), front)) = pats.split_last()
                    && !front.is_empty()
                    && flags.has(OpFlags::ASSOCIATIVE)
                    && graph
                        .ops()
                        .get(op)
                        .arity
                        .accepts(children.len().saturating_sub(front.len()))
                {
                    self.assign(front, children, goals, subst, Mode::Absorb(*v, op), rest);
                }
                continue;
            }
            if children.len() != pats.len() {
                continue;
            }
            if commutative {
                self.assign(pats, children, goals, subst, Mode::Exact, rest);
            } else {
                let height = goals.len();
                goals.extend(pats.iter().zip(children.iter().copied()).rev());
                self.solve(goals, subst, rest);
                goals.truncate(height);
            }
        }
    }
}

fn operand_key(
    graph: &Graph,
    operands: &[NodeId],
    key: &mut Vec<u32>,
) {
    key.clear();
    key.extend(operands.iter().map(|&id| graph.find(id).raw()));
    key.sort_unstable();
}

fn contains_product(
    graph: &Graph,
    class: super::id::ClassId,
    op: OpId,
    operands: &[NodeId],
    want: &mut Vec<u32>,
    have: &mut Vec<u32>,
) -> bool {
    want.clear();
    // A concrete binding can have a product spelling hidden by a
    // preferred leaf. Checking it does not schedule any new rewrites.
    graph.members(class).any(|enode| {
        if graph.op(enode) != op || graph.children(enode).len() != operands.len() {
            return false;
        }
        if want.is_empty() {
            operand_key(graph, operands, want);
        }
        operand_key(graph, graph.children(enode), have);
        *have == *want
    })
}

impl Graph {
    /// Parses a concrete term (no pattern variables) and interns it.
    ///
    /// Unknown function names become applications of an undetermined
    /// function: `f(x)` parses as `apply(f, x)`.
    ///
    /// # Errors
    /// Returns a [`ParseError`] for malformed input or if the text contains
    /// pattern variables.
    pub fn parse(
        &mut self,
        src: &str,
    ) -> Result<NodeId, ParseError> {
        let mut vars = VarNames::default();
        let pat = {
            let mut parser = Parser::new(src, self, &mut vars, true);
            let pat = parser.expr()?;
            if !parser.at_end() {
                return parser.err("unexpected trailing input");
            }
            pat
        };
        if !vars.is_empty() {
            return Err(ParseError {
                message: "pattern variables are not allowed in a term".to_owned(),
                offset: 0,
            });
        }
        pat.instantiate(self, &[]).ok_or_else(|| {
            ParseError {
                message: "term could not be built".to_owned(),
                offset: 0,
            }
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::op::OpDescriptor;

    fn setup() -> Graph {
        let mut g = Graph::new();
        for name in ["sin", "cos"] {
            assert!(
                g.ops_mut()
                    .register(OpDescriptor::new(name, Arity::Fixed(1)))
                    .is_ok()
            );
        }
        g
    }

    fn pat(
        g: &mut Graph,
        vars: &mut VarNames,
        src: &str,
    ) -> Pat {
        Pat::parse(src, g, vars).unwrap_or(Pat::Var(u32::MAX))
    }

    #[test]
    fn sugar_desugars_to_canonical_forms() {
        let mut g = setup();
        let a = g.parse("x - y").ok();
        let b = g.parse("x + (-1)*y").ok();
        assert!(a.is_some());
        assert_eq!(a, b);
        let c = g.parse("x / y").ok();
        let d = g.parse("x * y^(-1)").ok();
        assert_eq!(c, d);
        let half = g.parse("1/2").ok();
        let expect = Number::fraction(1, 2).map(|n| g.num(n));
        assert_eq!(half, expect);
        assert_eq!(g.parse("-3").ok(), Some(g.int(-3)));
        assert_eq!(g.parse("2.5e1").ok(), Some(g.float(25.0)));
    }

    #[test]
    fn precedence() {
        let mut g = setup();
        assert_eq!(
            g.parse("a + b * c ^ d").ok(),
            g.parse("a + (b * (c ^ d))").ok()
        );
        assert_eq!(g.parse("-x^2").ok(), g.parse("-(x^2)").ok());
        assert_eq!(
            g.parse("2^-1").ok(),
            Number::fraction(1, 2).map(|n| g.num(n))
        );
        assert_eq!(g.parse("a^b^c").ok(), g.parse("a^(b^c)").ok());
    }

    #[test]
    fn errors_are_reported() {
        let mut g = setup();
        let mut vars = VarNames::default();
        assert!(Pat::parse("foo(?x)", &mut g, &mut vars).is_err());
        assert!(Pat::parse("sin(?x, ?y)", &mut g, &mut vars).is_err());
        assert!(Pat::parse("sin(?x", &mut g, &mut vars).is_err());
        assert!(g.parse("?x + 1").is_err());
        assert!(g.parse("1 +").is_err());
        assert!(g.parse("f(x)").is_ok(), "lenient mode builds apply(f, x)");
    }

    #[test]
    fn nonlinear_match() {
        let mut g = setup();
        let mut vars = VarNames::default();
        let p = pat(&mut g, &mut vars, "sin(?x)^2 + cos(?x)^2");
        let good = g.parse("sin(a)^2 + cos(a)^2").unwrap_or(NodeId::NONE);
        let bad = g.parse("sin(a)^2 + cos(b)^2").unwrap_or(NodeId::NONE);
        let a = g.sym("a");
        let m = p.matches(&g, good, vars.len(), 16);
        assert_eq!(m.len(), 1);
        assert_eq!(m.first().map(|m| m.subst.clone()), Some(vec![a]));
        assert_eq!(p.matches(&g, bad, vars.len(), 16), []);
    }

    #[test]
    fn match_modulo_equalities() {
        let mut g = setup();
        let mut vars = VarNames::default();
        let p = pat(&mut g, &mut vars, "sin(?x)^2 + cos(?x)^2");
        let node = g.parse("sin(a)^2 + cos(b)^2").unwrap_or(NodeId::NONE);
        assert_eq!(p.matches(&g, node, vars.len(), 16), []);
        let (a, b) = (g.sym("a"), g.sym("b"));
        g.union(a, b);
        g.rebuild();
        assert_eq!(p.matches(&g, node, vars.len(), 16).len(), 1);
    }

    #[test]
    fn ac_match_collects_rest() {
        let mut g = setup();
        let mut vars = VarNames::default();
        let p = pat(&mut g, &mut vars, "sin(?x)^2 + cos(?x)^2");
        let node = g
            .parse("u + sin(a)^2 + v + cos(a)^2")
            .unwrap_or(NodeId::NONE);
        let m = p.matches(&g, node, vars.len(), 16);
        assert_eq!(m.len(), 1);
        let mut rest = m.first().map_or_default(|m| m.rest.clone());
        rest.sort_unstable();
        let mut expect = vec![g.sym("u"), g.sym("v")];
        expect.sort_unstable();
        assert_eq!(rest, expect);
    }

    #[test]
    fn commutative_match_enumerates_assignments() {
        let mut g = setup();
        let mut vars = VarNames::default();
        let p = pat(&mut g, &mut vars, "?a * ?b");
        let node = g.parse("x * y").unwrap_or(NodeId::NONE);
        assert_eq!(p.matches(&g, node, vars.len(), 16).len(), 2);
        let square = g.parse("x * x").unwrap_or(NodeId::NONE);
        assert_eq!(
            p.matches(&g, square, vars.len(), 16).len(),
            1,
            "equal children are tried once"
        );
    }

    #[test]
    fn commutative_match_uses_each_operand_once() {
        let mut g = setup();
        let mut vars = VarNames::default();
        // Three distinct operands, two (and three) pattern positions: every
        // match is an injection, so 3·2 and 3! assignments respectively.
        let node = g.parse("sin(x) * cos(y) * z").unwrap_or(NodeId::NONE);
        let p = pat(&mut g, &mut vars, "sin(?a) * ?b * ?c");
        let found = p.matches(&g, node, vars.len(), 64);
        assert_eq!(found.len(), 2, "sin(?a) has one place, ?b/?c two orders");
        for m in &found {
            let bound: Vec<_> = m.subst.iter().filter(|n| !n.is_none()).collect();
            let mut classes: Vec<_> = bound.iter().map(|&&n| g.find(n)).collect();
            classes.sort_unstable_by_key(|c| c.raw());
            classes.dedup();
            assert_eq!(classes.len(), bound.len(), "an operand was used twice");
        }
        let mut vars = VarNames::default();
        let same = pat(&mut g, &mut vars, "?a * ?a * ?b");
        assert!(
            same.matches(&g, node, vars.len(), 64).is_empty(),
            "no two distinct operands are equal"
        );
    }

    #[test]
    fn number_patterns_use_class_constants() {
        let mut g = setup();
        let mut vars = VarNames::default();
        let p = pat(&mut g, &mut vars, "?x ^ 2");
        let node = g.parse("y ^ k").unwrap_or(NodeId::NONE);
        assert_eq!(p.matches(&g, node, vars.len(), 4), []);
        let (k, two) = (g.sym("k"), g.int(2));
        g.union(k, two);
        g.rebuild();
        assert_eq!(p.matches(&g, node, vars.len(), 4).len(), 1);
    }

    #[test]
    fn nested_ac_patterns_absorb_into_the_last_variable() {
        let mut g = setup();
        let mut vars = VarNames::default();
        // f(?c * ?r): ?c takes one factor, ?r the others.
        let p = pat(&mut g, &mut vars, "sin(?c * ?r)");
        let node = g.parse("sin(2 * x * y)").unwrap_or(NodeId::NONE);
        let found = p.matches(&g, node, vars.len(), 16);
        assert_eq!(found.len(), 3, "each factor in turn is ?c");
        let mut seen = Vec::new();
        for m in &found {
            let subst = m.materialize(&mut g);
            seen.push(format!("{} | {}", g.display(subst[0]), g.display(subst[1])));
        }
        seen.sort();
        assert_eq!(seen, vec!["2 | x*y", "x | 2*y", "y | 2*x"]);
        // Exact arity still binds single operands.
        let node = g.parse("sin(2 * x)").unwrap_or(NodeId::NONE);
        assert_eq!(p.matches(&g, node, vars.len(), 16).len(), 2);
        // A non-variable last operand cannot absorb.
        let mut vars = VarNames::default();
        let strict = pat(&mut g, &mut vars, "sin(?c * cos(?r))");
        let node = g.parse("sin(2 * x * cos(y))").unwrap_or(NodeId::NONE);
        assert_eq!(strict.matches(&g, node, vars.len(), 16), []);
    }

    #[test]
    fn absorbed_variables_compare_as_products() {
        let mut g = setup();
        let mut vars = VarNames::default();
        // ?r occurs twice: once absorbing, once as a whole node.
        let p = pat(&mut g, &mut vars, "sin(?c * ?r) ^ cos(?r)");
        let good = g
            .parse("sin(2 * x * y) ^ cos(x * y)")
            .unwrap_or(NodeId::NONE);
        let bad = g
            .parse("sin(2 * x * y) ^ cos(x * z)")
            .unwrap_or(NodeId::NONE);
        assert_eq!(p.matches(&g, good, vars.len(), 16).len(), 1);
        assert_eq!(p.matches(&g, bad, vars.len(), 16), []);
    }

    #[test]
    fn absorption_can_follow_a_concrete_binding_or_another_absorption() {
        let mut g = setup();
        for (lhs, rhs) in [
            ("cos(?r) ^ sin(?c * ?r)", "cos(x * y) ^ sin(2 * x * y)"),
            (
                "sin(?b * ?r) ^ sin(?c * ?r)",
                "sin(3 * x * y) ^ sin(2 * x * y)",
            ),
        ] {
            let mut vars = VarNames::default();
            let pattern = pat(&mut g, &mut vars, lhs);
            let root = g.parse(rhs).unwrap_or(NodeId::NONE);
            let matches = pattern.matches(&g, root, vars.len(), 16);
            assert_eq!(matches.len(), 1);
            let subst = matches[0].materialize(&mut g);
            assert_eq!(pattern.instantiate(&mut g, &subst), Some(root));
        }
    }

    #[test]
    fn two_absorptions_can_share_an_already_merged_class() {
        let mut g = setup();
        let mut vars = VarNames::default();
        let pattern = pat(&mut g, &mut vars, "sin(2 * ?r) ^ sin(3 * ?r)");
        let root = g.parse("sin(2*x*y) ^ sin(3*a*b)").unwrap_or(NodeId::NONE);
        assert_eq!(
            pattern.matches(&g, root, vars.len(), 8),
            Vec::<crate::graph::pattern::Match>::new()
        );
        let xy = g.parse("x*y").unwrap_or(NodeId::NONE);
        let ab = g.parse("a*b").unwrap_or(NodeId::NONE);
        let leaf = g.sym("k");
        g.union(xy, ab);
        g.union(xy, leaf);
        g.rebuild();
        assert_eq!(pattern.matches(&g, root, vars.len(), 8).len(), 1);
    }

    #[test]
    fn instantiate_round_trip() {
        let mut g = setup();
        let mut vars = VarNames::default();
        let p = pat(&mut g, &mut vars, "sin(?x) * ?y");
        let (a, b) = (g.sym("a"), g.sym("b"));
        let built = p.instantiate(&mut g, &[a, b]);
        assert_eq!(built, g.parse("sin(a) * b").ok());
        assert_eq!(p.instantiate(&mut g, &[a, NodeId::NONE]), None);
    }

    #[test]
    fn match_limit_is_respected() {
        let mut g = setup();
        let mut vars = VarNames::default();
        let p = pat(&mut g, &mut vars, "?a + ?b");
        let node = g.parse("p + q + r + s + t").unwrap_or(NodeId::NONE);
        assert_eq!(p.matches(&g, node, vars.len(), 5).len(), 5);
    }

    #[test]
    fn namespaced_operator_names_parse_and_division_survives() {
        let mut g = setup();
        assert!(
            g.ops_mut()
                .register(OpDescriptor::new("demo/soft", Arity::Fixed(1)))
                .is_ok()
        );
        let applied = g.parse("demo/soft(x)").unwrap_or(NodeId::NONE);
        assert_eq!(&*g.ops().get(g.op(applied)).name, "demo/soft");
        // `a/b` is not an operator name, so it stays a quotient.
        let quotient = g.parse("a/b").unwrap_or(NodeId::NONE);
        assert_ne!(&*g.ops().get(g.op(quotient)).name, "a/b");
        let mut vars = VarNames::default();
        let p = pat(&mut g, &mut vars, "demo/soft(-?x)");
        assert_eq!(vars.len(), 1);
        let _ = p;
    }

    #[test]
    fn text_leaf_constructors_preserve_payloads_and_reject_wrong_kinds() {
        let mut g = setup();
        for (src, bare) in [("lit(4)", "4"), ("lit(-3/7)", "-3/7"), ("sym(x)", "x")] {
            let expected = g.parse(bare).unwrap();
            assert_eq!(g.parse(src).unwrap(), expected, "{src}");
        }
        for src in ["lit()", "lit(x)", "lit(1,2)", "sym(4)", "sym(x+y)"] {
            assert!(g.parse(src).is_err(), "{src}");
        }
    }

    #[test]
    fn unicode_pi_and_inf_aliases_parse_as_constants() {
        let mut g = setup();
        for name in ["pi", "oo"] {
            assert!(
                g.ops_mut()
                    .register(OpDescriptor::new(name, Arity::Fixed(0)))
                    .is_ok()
            );
        }
        assert_eq!(g.parse("π").ok(), g.parse("pi").ok());
        assert_eq!(g.parse("inf").ok(), g.parse("oo").ok());
        assert_eq!(g.parse("infinity").ok(), g.parse("oo").ok());
        assert_eq!(g.parse("∞").ok(), g.parse("oo").ok());
    }
}
