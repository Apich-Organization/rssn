//! Sign and reality facts about classes.
//!
//! Many identities hold only under side conditions: `ln(a*b) = ln a + ln b`
//! for positive `a`, `b`; `sqrt(x^2) = x` for non-negative `x`; `x/x = 1`
//! strictly only for non-zero `x`. [`Facts`] is the small lattice those
//! conditions are checked against. Facts come from three sources: literal
//! values, assumptions the user attaches to symbols, and structure
//! (a sum of positives is positive, `exp` of a real is positive).
//!
//! A numeric witness is deliberately *not* a source, even for constant
//! classes: witnesses are estimates (see [`Ball`]), while a fact licenses a
//! rewrite. Constants get a sign only from an outward-rounded interval
//! enclosure of one of their members.

use std::cmp::Ordering;
use std::ops::BitOr;

use super::id::ClassId;
use super::id::FastMap;
use super::id::NodeId;
use super::id::SymbolId;
use super::number::Number;
use super::op::core;
use super::store::Ball;
use super::store::Graph;

/// A set of properties known to hold for a value.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq)]
pub struct Facts(u8);

impl Facts {
    /// The value is an integer.
    pub const INTEGER: Self = Self(1 | 1 << 4);
    /// The value is real and `< 0`.
    pub const NEGATIVE: Self = Self(1 | 1 << 1 | 1 << 3);
    /// Nothing is known.
    pub const NONE: Self = Self(0);
    /// The value is real and `>= 0`.
    pub const NONNEGATIVE: Self = Self(1 | 1 << 2);
    /// The value is real and `<= 0`.
    pub const NONPOSITIVE: Self = Self(1 | 1 << 3);
    /// The value is not zero.
    pub const NONZERO: Self = Self(1 << 1);
    /// The value is real and `> 0`.
    pub const POSITIVE: Self = Self(1 | 1 << 1 | 1 << 2);
    /// The value is a real number.
    pub const REAL: Self = Self(1);

    /// The facts encoded by `bits`, as returned by [`Facts::bits`]:
    /// bit 0 real, 1 nonzero, 2 nonnegative, 3 nonpositive, 4 integer.
    /// Bits beyond these are ignored, and a sign or integer bit implies
    /// reality.
    #[must_use]
    pub const fn from_bits(bits: u8) -> Self {
        let bits = bits & 0x1f;
        if bits & 0b1_1100 != 0 {
            Self(bits | 1)
        } else {
            Self(bits)
        }
    }

    /// The bit encoding of these facts (see [`Facts::from_bits`]).
    #[must_use]
    pub const fn bits(self) -> u8 {
        self.0
    }

    /// Whether every fact in `other` is known.
    #[must_use]
    pub const fn has(
        self,
        other: Self,
    ) -> bool {
        self.0 & other.0 == other.0
    }

    /// Facts common to both.
    #[must_use]
    pub const fn and(
        self,
        other: Self,
    ) -> Self {
        Self(self.0 & other.0)
    }

    fn of_f64(value: f64) -> Self {
        if value.is_nan() {
            return Self::NONE;
        }
        let mut facts = Self::REAL;
        if value > 0.0 {
            facts = facts | Self::POSITIVE;
        } else if value < 0.0 {
            facts = facts | Self::NEGATIVE;
        } else if value.is_sign_negative() {
            // Preserve IEEE-754 negative zero: `abs(-0.0)` must not
            // short-circuit to `-0.0` via `nonnegative(?x)`.
            facts = facts | Self::NONPOSITIVE;
        } else {
            facts = facts | Self::NONNEGATIVE | Self::NONPOSITIVE;
        }
        facts
    }
}

impl BitOr for Facts {
    type Output = Self;

    fn bitor(
        self,
        rhs: Self,
    ) -> Self {
        Self(self.0 | rhs.0)
    }
}

/// Operator attribute: facts that hold for the operator's value whenever
/// all its arguments are real (`exp` is positive, `abs` is non-negative,
/// `sin` is real).
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct OnReals(pub Facts);

/// Operator attribute: facts that hold for the operator's value whatever
/// its arguments (`re`, `im` and `abs` are real for complex arguments too;
/// the imaginary unit is non-zero).
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct Always(pub Facts);

impl Graph {
    /// Declares facts about a symbol. Repeated calls accumulate.
    pub fn assume(
        &mut self,
        symbol: SymbolId,
        facts: Facts,
    ) {
        let old = self.local_assumption(symbol);
        self.set_assumption(symbol, old | facts);
    }

    /// Everything that can be inferred about the value of `node`'s class.
    #[must_use]
    pub fn facts(
        &self,
        node: NodeId,
    ) -> Facts {
        let class = self.find(node);
        let revision = self.revision();
        if let Ok(table) = self.facts_cache.table.read() {
            let cached = (table.0 == revision)
                .then(|| table.1.get(&class.raw()).copied())
                .flatten();
            drop(table);
            if let Some(known) = cached {
                return known;
            }
        }
        let mut memo = FastMap::default();
        let facts = self.class_facts(class, &mut memo);
        if let Ok(mut table) = self.facts_cache.table.write() {
            if table.0 != revision {
                table.0 = revision;
                table.1.clear();
            }
            table.1.insert(class.raw(), facts);
        }
        facts
    }

    /// Facts of a class, computed once per query. A class that is reached
    /// again while it is being computed (a cycle such as `x = x^1`)
    /// contributes nothing, which is sound: facts are only ever added.
    fn class_facts(
        &self,
        class: ClassId,
        memo: &mut FastMap<ClassId, Facts>,
    ) -> Facts {
        if let Some(&known) = memo.get(&class) {
            return known;
        }
        memo.insert(class, Facts::NONE);
        let facts = self.derive_facts(class, memo);
        memo.insert(class, facts);
        facts
    }

    fn derive_facts(
        &self,
        class: ClassId,
        memo: &mut FastMap<ClassId, Facts>,
    ) -> Facts {
        if let Some(n) = self.class_number(class) {
            let mut facts = Facts::of_f64(n.to_f64());
            if n.is_integer() {
                facts = facts | Facts::INTEGER;
            }
            return facts;
        }
        // A witness on a class without free symbols holds for every binding,
        // but it is an *estimate*: numeric kernels report convergence errors,
        // not certificates. Only an outward-rounded interval enclosure
        // through the tape interpreter may turn a constant's value into a
        // sign fact (an operator without interval rules widens to the whole
        // line, leaving the sign unknown).
        let mut facts = Facts::NONE;
        if self.free_symbols(class).is_empty() {
            facts = facts | self.enclosure_sign(class);
        }
        // All members denote the same value: what any of them proves
        // holds. Members hidden from matching by leaf collapse still count.
        for member in self.members(class) {
            if !self.is_redundant(member) {
                facts = facts | self.node_facts(member, memo);
            }
        }
        if !facts.has(Facts::POSITIVE) && !facts.has(Facts::NEGATIVE) {
            for member in self.members(class) {
                if !self.is_redundant(member) {
                    facts = facts | self.infer_polynomial_facts(member);
                    if facts.has(Facts::POSITIVE) || facts.has(Facts::NEGATIVE) {
                        break;
                    }
                }
            }
        }
        facts
    }

    /// The sign of a constant class from an outward-rounded interval
    /// enclosure of one of its members.
    ///
    /// The enclosure runs over the `f64` image of the literals, so it
    /// certifies the sign of the float evaluation; exact-rational cancellation
    /// is still covered by the one-ulp outward widening at every instruction,
    /// but a sign is only reported when zero is strictly outside the box.
    fn enclosure_sign(
        &self,
        class: ClassId,
    ) -> Facts {
        for member in self.members(class) {
            if self.children(member).is_empty() || self.is_redundant(member) {
                continue;
            }
            let Ok(tape) = crate::backend::tape::lower(self, &[member], &[], &[]) else {
                continue;
            };
            if tape.insts.len() > 400 {
                continue;
            }
            let Some(e) = tape.enclose(&[], &[]).first().copied() else {
                continue;
            };
            let Some(ball) = Ball::from_interval(e.lo, e.hi) else {
                continue;
            };
            match ball.sign() {
                | Some(Ordering::Greater) => return Facts::POSITIVE,
                | Some(Ordering::Less) => return Facts::NEGATIVE,
                | _ => {},
            }
        }
        Facts::NONE
    }

    fn node_facts(
        &self,
        node: NodeId,
        memo: &mut FastMap<ClassId, Facts>,
    ) -> Facts {
        if let Some(symbol) = self.as_symbol(node) {
            return self.assumption(symbol);
        }
        let contextual = self.contextual_facts(node);
        let children = self.children(node);
        let mut all_facts = Facts(u8::MAX);
        let mut any_facts = Facts::NONE;
        let mut all_signed = true;
        let mut neg_flips = 0_usize;
        let mut first = Facts::NONE;
        let mut second = Facts::NONE;
        for (idx, &c) in children.iter().enumerate() {
            let cf = self.class_facts(self.find(c), memo);
            if idx == 0 {
                first = cf;
            } else if idx == 1 {
                second = cf;
            }
            all_facts = Facts(all_facts.0 & cf.0);
            any_facts = any_facts | cf;
            if !cf.has(Facts::NONNEGATIVE) && !cf.has(Facts::NONPOSITIVE) {
                all_signed = false;
            } else if !cf.has(Facts::NONNEGATIVE) {
                neg_flips = neg_flips.saturating_add(1);
            }
        }
        let all = |wanted: Facts| all_facts.has(wanted);
        let any = |wanted: Facts| any_facts.has(wanted);
        let mut facts = Facts::NONE;
        match self.op(node) {
            | core::ADD => {
                if all(Facts::REAL) {
                    facts = facts | Facts::REAL;
                }
                if all(Facts::INTEGER) {
                    facts = facts | Facts::INTEGER;
                }
                if all(Facts::NONNEGATIVE) {
                    facts = facts | Facts::NONNEGATIVE;
                    if any(Facts::POSITIVE) {
                        facts = facts | Facts::POSITIVE;
                    }
                }
                if all(Facts::NONPOSITIVE) {
                    facts = facts | Facts::NONPOSITIVE;
                    if any(Facts::NEGATIVE) {
                        facts = facts | Facts::NEGATIVE;
                    }
                }
            },
            | core::MUL => {
                if all(Facts::REAL) {
                    facts = facts | Facts::REAL;
                }
                if all(Facts::INTEGER) {
                    facts = facts | Facts::INTEGER;
                }
                if all(Facts::NONZERO) {
                    facts = facts | Facts::NONZERO;
                }
                if all_signed {
                    facts = facts
                        | if neg_flips.is_multiple_of(2) {
                            Facts::NONNEGATIVE
                        } else {
                            Facts::NONPOSITIVE
                        };
                }
            },
            | core::POW => {
                let (base, exp) = (first, second);
                if base.has(Facts::POSITIVE) && exp.has(Facts::REAL) {
                    facts = facts | Facts::POSITIVE;
                }
                if base.has(Facts::REAL) && exp.has(Facts::INTEGER) {
                    facts = facts | Facts::REAL;
                    let exponent = children
                        .get(1)
                        .and_then(|&e| self.number_of(e))
                        .and_then(Number::to_i64);
                    if exponent.is_some_and(|n| n % 2 == 0) {
                        facts = facts | Facts::NONNEGATIVE;
                    }
                    if base.has(Facts::NONZERO) {
                        facts = facts | Facts::NONZERO;
                    }
                }
                if base.has(Facts::INTEGER)
                    && exp.has(Facts::INTEGER)
                    && exp.has(Facts::NONNEGATIVE)
                {
                    facts = facts | Facts::INTEGER;
                }
            },
            | op => {
                if let Some(on_reals) = self.ops().attr::<OnReals>(op)
                    && all(Facts::REAL)
                {
                    facts = on_reals.0;
                }
                if let Some(always) = self.ops().attr::<Always>(op) {
                    facts = facts | always.0;
                }
                if self.ops().get(op).name.as_ref() == "atan2" && children.len() == 2 {
                    let (y, x) = (first, second);
                    // A nonzero ordinate avoids the cut. On the axis the
                    // positive abscissa fixes the angle without a side choice.
                    let off_cut = y.has(Facts::NONZERO) || x.has(Facts::POSITIVE);
                    if y.has(Facts::REAL) && x.has(Facts::REAL) && off_cut {
                        facts = facts | Facts::REAL;
                        if y.has(Facts::POSITIVE) {
                            facts = facts | Facts::POSITIVE;
                        } else if y.has(Facts::NEGATIVE) {
                            facts = facts | Facts::NEGATIVE;
                        }
                    }
                }
            },
        }
        facts | contextual
    }
}

/// Rigorous interval-enclosure sign checker for graph expressions over input
/// boxes, supporting `tan`, `atan2`, periodic trig range reduction, and
/// singularity splitting.
#[derive(Copy, Clone, Debug, Default)]
pub struct IntervalEncloseChecker;

impl IntervalEncloseChecker {
    /// Computes an outward-rounded interval enclosure of `node` over `boxes`.
    #[must_use]
    pub fn enclose(
        graph: &Graph,
        node: NodeId,
        boxes: &[(SymbolId, crate::backend::tape::Interval)],
    ) -> Option<Ball> {
        graph.approx_interval(node, boxes)
    }

    /// Derives [`Facts`] for `node` over `boxes` from its rigorous enclosure.
    #[must_use]
    pub fn sign(
        graph: &Graph,
        node: NodeId,
        boxes: &[(SymbolId, crate::backend::tape::Interval)],
    ) -> Facts {
        let Some(ball) = Self::enclose(graph, node, boxes) else {
            return Facts::NONE;
        };
        match ball.sign() {
            | Some(Ordering::Greater) => Facts::POSITIVE,
            | Some(Ordering::Less) => Facts::NEGATIVE,
            | _ if ball.bounds().0.is_finite() && ball.bounds().1.is_finite() => Facts::REAL,
            | _ => Facts::NONE,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::op::Arity;
    use crate::graph::op::OpDescriptor;

    fn facts_of(
        g: &mut Graph,
        src: &str,
    ) -> Facts {
        let node = g.parse(src).unwrap_or_else(|e| panic!("{e}"));
        g.facts(node)
    }

    fn setup() -> Graph {
        let mut g = Graph::new();
        let exp = g
            .ops_mut()
            .register(OpDescriptor::new("exp", Arity::Fixed(1)))
            .unwrap_or(crate::graph::OpId::NONE);
        g.ops_mut().set_attr(exp, OnReals(Facts::POSITIVE));
        let (p, r) = (g.interner_mut().symbol("p"), g.interner_mut().symbol("r"));
        g.assume(p, Facts::POSITIVE);
        g.assume(r, Facts::REAL);
        g
    }

    #[test]
    fn interval_enclosures_decide_signs_of_constants() {
        let mut g = Graph::new();
        assert!(crate::graph::Engine::install(&mut g, &crate::rules::standard()).is_ok());
        // sqrt(2) - 1.41 > 0 and pi - 22/7 < 0 without any numeric phase.
        assert!(facts_of(&mut g, "sqrt(2) - 141/100").has(Facts::POSITIVE));
        assert!(facts_of(&mut g, "pi - 22/7").has(Facts::NEGATIVE));
        assert!(facts_of(&mut g, "exp(1) - 2718281828/1000000000").has(Facts::POSITIVE));
    }

    #[test]
    fn numeric_estimates_do_not_become_sign_facts() {
        let mut g = Graph::new();
        assert!(
            crate::graph::Engine::install(&mut g, &crate::rules::standard()).is_ok(),
            "install"
        );
        let op = g
            .ops_mut()
            .register(crate::graph::OpDescriptor::new(
                "unlowered",
                crate::graph::Arity::Fixed(1),
            ))
            .unwrap_or(crate::graph::OpId::NONE);
        let one = g.num(crate::graph::Number::from(1));
        let unlowered = g.node(op, &[one]);
        let minus_half = g.parse("-1/2").unwrap_or_else(|e| panic!("{e}"));
        let node = g.node(core::ADD, &[unlowered, minus_half]);
        // A numeric phase may estimate this class as positive. The operator has no
        // lowering or interval rule, so the tape enclosure cannot certify it and there is
        // no certificate: the sign must stay unknown.
        assert!(g.set_approx(g.find(node), Ball { mid: 1.0, rad: 0.1 }));
        let facts = g.facts(node);
        assert!(!facts.has(Facts::POSITIVE), "{facts:?}");
        assert!(!facts.has(Facts::NEGATIVE), "{facts:?}");
    }

    #[test]
    fn an_enclosure_is_not_overruled_by_a_contradicting_estimate() {
        let mut g = Graph::new();
        assert!(
            crate::graph::Engine::install(&mut g, &crate::rules::standard()).is_ok(),
            "install"
        );
        let node = g
            .parse("sqrt(2) - 141/100")
            .unwrap_or_else(|e| panic!("{e}"));
        assert!(g.facts(node).has(Facts::POSITIVE));
        // A witness claiming the opposite cannot flip a certified sign.
        assert!(g.set_approx(g.find(node), Ball { mid: -1.0, rad: 0.5 }));
        let facts = g.facts(node);
        assert!(facts.has(Facts::POSITIVE), "{facts:?}");
        assert!(!facts.has(Facts::NEGATIVE), "{facts:?}");
    }

    #[test]
    fn literals() {
        let mut g = setup();
        assert!(facts_of(&mut g, "3").has(Facts::POSITIVE | Facts::INTEGER));
        assert!(facts_of(&mut g, "-1/2").has(Facts::NEGATIVE));
        assert!(!facts_of(&mut g, "-1/2").has(Facts::INTEGER));
        let zero = facts_of(&mut g, "0");
        assert!(
            zero.has(Facts::NONNEGATIVE)
                && zero.has(Facts::NONPOSITIVE)
                && !zero.has(Facts::NONZERO)
        );
        let neg_zero = g.float(-0.0);
        let neg_zero_facts = g.facts(neg_zero);
        assert!(
            !neg_zero_facts.has(Facts::NONNEGATIVE) && neg_zero_facts.has(Facts::NONPOSITIVE),
            "-0.0 must not be treated as nonnegative"
        );
    }

    #[test]
    fn assumptions_and_structure() {
        let mut g = setup();
        assert_eq!(facts_of(&mut g, "x"), Facts::NONE);
        assert!(facts_of(&mut g, "p + 1").has(Facts::POSITIVE));
        assert!(facts_of(&mut g, "p * 2 * p").has(Facts::POSITIVE));
        assert!(facts_of(&mut g, "-p").has(Facts::NEGATIVE));
        assert!(facts_of(&mut g, "(-2) * (-p)").has(Facts::POSITIVE));
        assert!(facts_of(&mut g, "r^2").has(Facts::NONNEGATIVE));
        assert!(!facts_of(&mut g, "r^2").has(Facts::NONZERO));
        assert!(facts_of(&mut g, "r^2 + 1").has(Facts::POSITIVE));
        assert!(!facts_of(&mut g, "r^3").has(Facts::NONNEGATIVE));
        assert!(facts_of(&mut g, "p^x").has(Facts::NONE));
        assert!(facts_of(&mut g, "p^r").has(Facts::POSITIVE));
        assert!(facts_of(&mut g, "exp(r)").has(Facts::POSITIVE));
        assert_eq!(
            facts_of(&mut g, "exp(x)"),
            Facts::NONE,
            "exp of a complex number has no sign"
        );
        assert!(!facts_of(&mut g, "p - 1").has(Facts::NONNEGATIVE));
    }

    #[test]
    fn facts_travel_through_equalities() {
        let mut g = setup();
        let x = g.sym("x");
        let known = g.parse("r^2 + 1").unwrap_or_else(|e| panic!("{e}"));
        assert_eq!(g.facts(x), Facts::NONE);
        g.union(x, known);
        g.rebuild();
        assert!(g.facts(x).has(Facts::POSITIVE));
    }

    #[test]
    fn facts_cache_parallel_reads_match_serial() {
        let mut g = setup();
        let nodes = [
            g.parse("p + 1").unwrap_or_else(|e| panic!("{e}")),
            g.parse("p * (-r)^2 + exp(r)")
                .unwrap_or_else(|e| panic!("{e}")),
            g.parse("(-p) * p * (-2)").unwrap_or_else(|e| panic!("{e}")),
            g.parse("p^r").unwrap_or_else(|e| panic!("{e}")),
        ];
        let expected: Vec<Facts> = nodes.iter().map(|&n| g.facts(n)).collect();
        std::thread::scope(|s| {
            for _ in 0..4 {
                s.spawn(|| {
                    for _ in 0..32 {
                        for (&node, &want) in nodes.iter().zip(&expected) {
                            assert_eq!(g.facts(node), want);
                        }
                    }
                });
            }
        });
    }
}
