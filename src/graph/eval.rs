//! Reference numeric evaluation of concrete terms.
//!
//! This is the semantics every rule is tested against and the baseline a
//! compiled backend must agree with: walk the term bottom-up and apply each
//! operator's [`EvalFn`](super::op::EvalFn).

use std::cell::Cell;
use std::collections::HashMap;

use num_complex::Complex64;

use super::Payload;
use super::deduction::LogicalForm;
use super::id::FastMap;
use super::id::NodeId;
use super::id::SymbolId;
use super::number::Number;
use super::op::OpFlags;
use super::op::core;
use super::rule::Env;
use super::store::Ball;
use super::store::Graph;
use crate::backend::tape::Interval;
use crate::deduction::Predicate;
use crate::deduction::Rational;

/// Operator attribute: the operator's value over the complex numbers.
/// Operators without it are evaluated by [`Graph::eval_complex`] with their
/// real evaluator when all arguments are real.
#[derive(Copy, Clone, Debug)]
pub struct ComplexEval(pub fn(&[Complex64]) -> Option<Complex64>);

/// Control flow whose operands must be visited lazily.
#[derive(Clone, Copy)]
pub(crate) enum BranchMode {
    Piecewise,
    ExactPiecewise,
    Refinement,
}

enum BranchDecision {
    Selected(NodeId),
    UnknownExact,
    NumericSelector {
        condition: NodeId,
        yes: NodeId,
        no: NodeId,
    },
}

enum Visit {
    Value(NodeId),
    Operands(NodeId),
    Select {
        node: NodeId,
        condition: NodeId,
        yes: NodeId,
        no: NodeId,
    },
    Copy {
        node: NodeId,
        source: NodeId,
    },
}

impl Graph {
    /// Interpret a concrete predicate in the exact-real model with optional
    /// binary64 inputs. Nonfinite values are outside that model. A missing
    /// input can leave an atom unknown without blocking a decisive sibling.
    pub(crate) fn exact_condition(
        &self,
        condition: NodeId,
        lookup: &impl Fn(&str) -> Option<f64>,
    ) -> Option<bool> {
        fn evaluate(
            graph: &Graph,
            node: NodeId,
            lookup: &impl Fn(&str) -> Option<f64>,
            results: &mut FastMap<NodeId, Option<bool>>,
            fuel: &mut usize,
            depth: usize,
        ) -> Option<bool> {
            if let Some(&known) = results.get(&node) {
                return known;
            }
            *fuel = fuel.checked_sub(1)?;
            let depth = depth.checked_sub(1)?;
            let form = graph.ops().attr::<LogicalForm>(graph.op(node));
            let mut visit = |child| evaluate(graph, child, lookup, results, fuel, depth);
            let value = match (form, graph.children(node)) {
                | (Some(LogicalForm::Not), &[child]) => visit(child).map(|value| !value),
                | (Some(LogicalForm::And | LogicalForm::Or), children) => {
                    let decisive = matches!(form, Some(LogicalForm::Or));
                    let mut truth = Some(!decisive);
                    for &child in children {
                        truth = Predicate::evaluate_junction(decisive, truth, || visit(child));
                        if truth == Some(decisive) {
                            break;
                        }
                    }
                    truth
                },
                | (Some(LogicalForm::Implies | LogicalForm::Iff), &[left, right]) => {
                    let a = visit(left);
                    let b = visit(right);
                    let forward = Predicate::evaluate_junction(true, a.map(|value| !value), || b);
                    if matches!(form, Some(LogicalForm::Iff)) {
                        Predicate::evaluate_junction(false, forward, || {
                            Predicate::evaluate_junction(true, b.map(|value| !value), || a)
                        })
                    } else {
                        forward
                    }
                },
                | (Some(LogicalForm::Domain(domain)), &[subject]) => {
                    if let Some(symbol) = graph.as_symbol(subject) {
                        lookup(graph.interner().symbol_name(symbol))
                            .map(|value| domain.contains_binary64(value))
                    } else if let Some(Number::Float(value)) = graph.as_number(subject) {
                        Some(domain.contains_binary64(*value))
                    } else {
                        let form = graph.exact_real_form(subject, |name| {
                            lookup(name).is_some_and(f64::is_finite)
                        })?;
                        let value = form.evaluate(&|name| Rational::from_float(lookup(name)?))?;
                        Some(domain.contains_rational(&value))
                    }
                },
                | _ => {
                    let available = Cell::new(true);
                    let predicate = graph.lower_real_predicate(node, &|name| {
                        // Keep this atom's original inputs even when its
                        // normalized exact form cancels their occurrences.
                        if !lookup(name).is_some_and(f64::is_finite) {
                            available.set(false);
                        }
                        true
                    });
                    predicate.filter(|_| available.get()).and_then(|predicate| {
                        predicate.evaluate(&|name| Rational::from_float(lookup(name)?))
                    })
                },
            };
            results.insert(node, value);
            value
        }
        evaluate(
            self,
            condition,
            lookup,
            &mut FastMap::default(),
            &mut 192,
            128,
        )
    }

    fn branch_decision(
        &self,
        node: NodeId,
        env: &Env,
    ) -> Option<BranchDecision> {
        let &[condition, yes, no] = self.children(node) else {
            return None;
        };
        let op = self.op(node);
        if !self.ops().get(op).flags.has(OpFlags::DEFER_BRANCHES) {
            return None;
        }
        let mode = self.ops().attr::<BranchMode>(op)?;
        if matches!(mode, BranchMode::Piecewise) {
            return Some(BranchDecision::NumericSelector { condition, yes, no });
        }
        let bound_value = |name: &str| env.value(self.interner().find_symbol(name)?);
        match self.exact_condition(condition, &bound_value) {
            | Some(truth) => Some(BranchDecision::Selected(if truth { yes } else { no })),
            | None if matches!(mode, BranchMode::Refinement) => Some(BranchDecision::Selected(no)),
            | None => Some(BranchDecision::UnknownExact),
        }
    }

    pub(crate) fn numeric_branch(
        &self,
        node: NodeId,
        env: &Env,
    ) -> Option<NodeId> {
        match self.branch_decision(node, env)? {
            | BranchDecision::Selected(arm) => Some(arm),
            | BranchDecision::UnknownExact => None,
            | BranchDecision::NumericSelector { condition, yes, no } => {
                let truth = self
                    .eval(condition, env)
                    .filter(|number| !number.is_nan())?;
                Some(if truth == 0.0 { no } else { yes })
            },
        }
    }

    /// Evaluates the concrete term `node` to a float under the bindings of
    /// `env`.
    ///
    /// Returns `None` when the term contains an unbound symbol, an operator
    /// without scalar semantics, or a non-numeric literal. Shared subterms
    /// are evaluated once.
    #[must_use]
    pub fn eval(
        &self,
        node: NodeId,
        env: &Env,
    ) -> Option<f64> {
        let mut values: FastMap<NodeId, f64> = FastMap::default();
        let mut stack = vec![Visit::Value(node)];
        let mut args: Vec<f64> = Vec::new();
        while let Some(visit) = stack.pop() {
            match visit {
                | Visit::Value(node) if values.contains_key(&node) => {},
                | Visit::Value(node) => {
                    if let Some(decision) = self.branch_decision(node, env) {
                        match decision {
                            | BranchDecision::Selected(source) => {
                                stack.push(Visit::Copy { node, source });
                                stack.push(Visit::Value(source));
                            },
                            | BranchDecision::UnknownExact => return None,
                            | BranchDecision::NumericSelector { condition, yes, no } => {
                                stack.push(Visit::Select {
                                    node,
                                    condition,
                                    yes,
                                    no,
                                });
                                stack.push(Visit::Value(condition));
                            },
                        }
                    } else if self.children(node).is_empty() {
                        let value = match self.payload(node) {
                            | Some(Payload::Num(number)) => number.to_f64(),
                            | Some(Payload::Bool(truth)) => {
                                if *truth {
                                    1.0
                                } else {
                                    0.0
                                }
                            },
                            | Some(Payload::Sym(symbol)) => env.value(*symbol)?,
                            | _ => (self.ops().get(self.op(node)).eval?)(&[]),
                        };
                        values.insert(node, value);
                    } else {
                        stack.push(Visit::Operands(node));
                        stack.extend(self.children(node).iter().copied().map(Visit::Value));
                    }
                },
                | Visit::Operands(node) => {
                    let eval = self.ops().get(self.op(node)).eval?;
                    args.clear();
                    for child in self.children(node) {
                        args.push(*values.get(child)?);
                    }
                    values.insert(node, eval(&args));
                },
                | Visit::Select {
                    node,
                    condition,
                    yes,
                    no,
                } => {
                    let truth = values.get(&condition).copied().filter(|v| !v.is_nan())?;
                    let source = if truth == 0.0 { no } else { yes };
                    stack.push(Visit::Copy { node, source });
                    stack.push(Visit::Value(source));
                },
                | Visit::Copy { node, source } => {
                    let value = *values.get(&source)?;
                    values.insert(node, value);
                },
            }
        }
        values.get(&node).copied()
    }

    /// A rigorous enclosure of `node` over the input boxes `boxes`.
    ///
    /// Every symbol of `node` must appear in `boxes`; anything else makes the
    /// term non-numeric and returns `None`. The enclosure is computed by
    /// lowering the term to the tape IR and interpreting it over
    /// outward-rounded [`Interval`]s, so for every assignment of each symbol
    /// to a point of its box the exact value of the term lies in the returned
    /// ball. It is the interval image of the *float* semantics: an exact
    /// literal is enclosed at its nearest `f64` (widened by the usual
    /// one-ulp outward rounding), not at its rational value.
    ///
    /// Operators without interval rules widen their result to the whole line,
    /// so a ball may be [`Ball::ENTIRE`] and [`Ball::sign`] may return `None`.
    #[must_use]
    pub fn approx_interval(
        &self,
        node: NodeId,
        boxes: &[(SymbolId, Interval)],
    ) -> Option<Ball> {
        let inputs: Vec<SymbolId> = boxes.iter().map(|&(symbol, _)| symbol).collect();
        let values: Vec<Interval> = boxes.iter().map(|&(_, interval)| interval).collect();
        let tape = crate::backend::tape::lower(self, &[node], &inputs, &[]).ok()?;
        let first = enclose_with_splitting(&tape, &values, 3)?;
        Ball::from_interval(first.lo, first.hi)
    }
}

fn enclose_with_splitting(
    tape: &crate::backend::tape::Tape,
    values: &[Interval],
    depth: usize,
) -> Option<Interval> {
    let direct = tape.enclose(values, &[]).first().copied()?;
    if depth == 0 || values.is_empty() {
        return Some(direct);
    }
    // Split on wide boxes when enclosure crosses zero or hits [-inf, inf]
    // (e.g. near poles/branch cuts or cancellation).
    let needs_split = !direct.lo.is_finite()
        || !direct.hi.is_finite()
        || (direct.lo <= 0.0 && direct.hi >= 0.0 && direct.lo < direct.hi);
    if !needs_split {
        return Some(direct);
    }
    let (split_idx, split_box) = values
        .iter()
        .enumerate()
        .filter(|(_, b)| b.lo.is_finite() && b.hi.is_finite() && b.hi > b.lo)
        .max_by(|(_, a), (_, b)| (a.hi - a.lo).total_cmp(&(b.hi - b.lo)))?;
    let mid = if split_box.lo < 0.0 && split_box.hi > 0.0 {
        0.0
    } else {
        f64::midpoint(split_box.lo, split_box.hi)
    };
    if mid <= split_box.lo || mid >= split_box.hi {
        return Some(direct);
    }
    let mut left = values.to_vec();
    left[split_idx] = Interval {
        lo: split_box.lo,
        hi: mid,
    };
    let mut right = values.to_vec();
    right[split_idx] = Interval {
        lo: mid,
        hi: split_box.hi,
    };
    let l = enclose_with_splitting(tape, &left, depth - 1)?;
    let r = enclose_with_splitting(tape, &right, depth - 1)?;
    let hull = Interval {
        lo: l.lo.min(r.lo),
        hi: l.hi.max(r.hi),
    };
    Some(Interval {
        lo: direct.lo.max(hull.lo),
        hi: direct.hi.min(hull.hi),
    })
}

impl Graph {
    /// Evaluates the concrete term `node` over the complex numbers.
    ///
    /// Operators without a [`ComplexEval`] attribute are evaluated with their
    /// real evaluator when all their arguments are real.
    #[must_use]
    pub fn eval_complex(
        &self,
        node: NodeId,
        bindings: &HashMap<SymbolId, Complex64>,
    ) -> Option<Complex64> {
        let mut values: super::id::FastMap<NodeId, Complex64> = super::id::FastMap::default();
        let mut stack = vec![(node, false)];
        while let Some((cur, expanded)) = stack.pop() {
            if values.contains_key(&cur) {
                continue;
            }
            let children = self.children(cur);
            if !expanded && !children.is_empty() {
                stack.push((cur, true));
                stack.extend(children.iter().map(|&c| (c, false)));
                continue;
            }
            let args: Vec<Complex64> = children
                .iter()
                .map(|c| values.get(c).copied())
                .collect::<Option<_>>()?;
            let value = if let Some(n) = self.as_number(cur) {
                Complex64::new(n.to_f64(), 0.0)
            } else if let Some(s) = self.as_symbol(cur) {
                *bindings.get(&s)?
            } else {
                match self.op(cur) {
                    | core::ADD => args.iter().sum(),
                    | core::MUL => args.iter().product(),
                    | core::POW => {
                        let (base, exponent) = (*args.first()?, *args.get(1)?);
                        if exponent.im == 0.0
                            && exponent.re.fract() == 0.0
                            && exponent.re.abs() <= 1024.0
                        {
                            #[allow(
                                clippy::cast_possible_truncation,
                                reason = "precision/range checked by caller invariants"
                            )]
                            base.powi(exponent.re as i32)
                        } else if base.im == 0.0 && base.re > 0.0 && exponent.im == 0.0 {
                            Complex64::new(base.re.powf(exponent.re), 0.0)
                        } else {
                            base.powc(exponent)
                        }
                    },
                    | op => {
                        if let Some(eval) = self.ops().attr::<ComplexEval>(op) {
                            (eval.0)(&args)?
                        } else if args.iter().all(|a| a.im == 0.0) {
                            let eval = self.ops().get(op).eval?;
                            let reals: Vec<f64> = args.iter().map(|a| a.re).collect();
                            Complex64::new(eval(&reals), 0.0)
                        } else {
                            return None;
                        }
                    },
                }
            };
            // A negative zero imaginary part would select the lower side
            // of branch cuts; values on a cut take the principal side.
            let value = if value.im == 0.0 {
                Complex64::new(value.re, 0.0)
            } else {
                value
            };
            values.insert(cur, value);
        }
        values.get(&node).copied()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn evaluates_arithmetic() {
        let mut g = Graph::new();
        let node = g
            .parse("(x + 1)^2 / y - 3")
            .unwrap_or_else(|e| panic!("{e}"));
        let (x, y) = (g.interner_mut().symbol("x"), g.interner_mut().symbol("y"));
        let mut env = Env::numeric(0.0);
        env.bind(x, 2.0);
        assert_eq!(g.eval(node, &env), None, "y is unbound");
        env.bind(y, 3.0);
        assert_eq!(g.eval(node, &env), Some(0.0));
    }

    #[test]
    fn operators_without_semantics_do_not_evaluate() {
        let mut g = Graph::new();
        let node = g.parse("f(1)").unwrap_or_else(|e| panic!("{e}"));
        assert_eq!(g.eval(node, &Env::numeric(0.0)), None);
    }

    #[test]
    fn shared_subterms_are_evaluated_once() {
        let mut g = Graph::new();
        // 2^40 paths through the DAG, 41 nodes.
        let mut node = g.sym("x");
        for _ in 0..40 {
            node = g.node(crate::graph::op::core::MUL, &[node, node]);
        }
        let x = g.interner_mut().symbol("x");
        let mut env = Env::numeric(0.0);
        env.bind(x, 1.0);
        assert_eq!(g.eval(node, &env), Some(1.0));
    }

    /// Deterministic sample of the box `[lo, hi]`.
    fn sample(
        lo: f64,
        hi: f64,
        i: usize,
        n: usize,
    ) -> f64 {
        #[allow(
            clippy::cast_precision_loss,
            reason = "precision/range checked by caller invariants"
        )]
        let t = i as f64 / n.saturating_sub(1).max(1) as f64;
        lo + t * (hi - lo)
    }

    #[test]
    fn interval_enclosure_contains_every_sampled_value() {
        let mut g = Graph::new();
        let node = g.parse("(x - 1)^2 + 1/3").unwrap_or_else(|e| panic!("{e}"));
        let x = g
            .interner()
            .find_symbol("x")
            .unwrap_or(crate::graph::SymbolId::NONE);
        let ball = g
            .approx_interval(node, &[(x, Interval { lo: 0.9, hi: 1.1 })])
            .unwrap_or_else(|| panic!("enclosure"));
        let (lo, hi) = ball.bounds();
        assert!(lo > 0.0, "the square plus 1/3 is positive on the box");
        let mut env = Env::numeric(0.0);
        env.bind(x, 0.0);
        for i in 0..65 {
            env.bind(x, sample(0.9, 1.1, i, 65));
            let value = g.eval(node, &env).unwrap_or(f64::NAN);
            assert!(
                lo <= value && value <= hi,
                "sample {value} outside [{lo}, {hi}]"
            );
        }
    }

    #[test]
    fn enclosure_respects_the_terms_structure() {
        let mut g = Graph::new();
        let factored = g.parse("(x - 1)^2").unwrap_or_else(|e| panic!("{e}"));
        let expanded = g.parse("x^2 - 2*x + 1").unwrap_or_else(|e| panic!("{e}"));
        let x = g
            .interner()
            .find_symbol("x")
            .unwrap_or(crate::graph::SymbolId::NONE);
        let box_x = [(x, Interval { lo: 0.9, hi: 1.1 })];
        // The same polynomial in a factored and an expanded spelling: the
        // factored one encloses the value tightly, the expanded one loses the
        // correlation between `x^2` and `2*x` and is much wider.
        let tight = g
            .approx_interval(factored, &box_x)
            .unwrap_or_else(|| panic!("enclosure"));
        let wide = g
            .approx_interval(expanded, &box_x)
            .unwrap_or_else(|| panic!("enclosure"));
        let (lo, hi) = tight.bounds();
        assert!(lo > -1e-9 && hi < 0.0101, "factored enclosure [{lo}, {hi}]");
        assert!(
            wide.bounds().1 > hi,
            "expanded form must be wider: {:?} vs {:?}",
            wide.bounds(),
            (lo, hi)
        );
        let mut env = Env::numeric(0.0);
        env.bind(x, 0.0);
        let mut values = Vec::new();
        for i in 0..65 {
            env.bind(x, sample(0.9, 1.1, i, 65));
            values.push(g.eval(factored, &env).unwrap_or(f64::NAN));
        }
        for value in values {
            assert!(lo <= value && value <= wide.bounds().1);
        }
    }

    #[test]
    fn an_operator_without_interval_rules_gives_the_whole_line() {
        let mut g = Graph::new();
        assert!(crate::graph::Engine::install(&mut g, &crate::rules::standard()).is_ok());
        let x = g.interner_mut().symbol("x");
        let node = g.parse("gamma(x) - 1/2").unwrap_or_else(|e| panic!("{e}"));
        let ball = g
            .approx_interval(node, &[(x, Interval { lo: 0.1, hi: 0.9 })])
            .unwrap_or_else(|| panic!("enclosure"));
        assert_eq!(
            ball,
            Ball::ENTIRE,
            "no interval rule for gamma on non-point box"
        );
        assert_eq!(ball.sign(), None);
    }

    #[test]
    fn unbound_symbols_are_reported_not_guessed() {
        let mut g = Graph::new();
        let node = g.parse("x + 1").unwrap_or_else(|e| panic!("{e}"));
        assert_eq!(g.approx_interval(node, &[]), None);
    }
}
