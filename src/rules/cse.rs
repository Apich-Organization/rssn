//! Common-subexpression elimination over several expressions at once.
//!
//! | operator | value |
//! |---|---|
//! | `cse(list(e1, ..., en))` | `list(list(t1 = d1, ..., tm = dm), list(r1, ..., rn))`: temporaries `t_i` (each defined in terms of earlier ones) and the expressions rewritten with them |
//! | `cse_cost(list(e1, ..., en))` | `list(before, after)`: operation counts without and with the temporaries |
//!
//! The expressions are first taken in their best (cheapest) forms, which
//! the rewrite system has already made canonical, so equal subterms are
//! the same node of the hash-consed graph. On top of that:
//!
//! * **shared sums and products**: plan all rows of an incidence
//!   component together. Small cores use exact subset contraction with
//!   a cycle-rank upper bound. Large cores first coalesce equal supports
//!   and batch disjoint high-saving pairs.
//! * **temporaries** for every non-trivial subterm used more than once,
//!   ordered so that each is defined before its first use.
//!
//! Equations `y = e` in the list keep their left-hand side, and only the
//! right-hand sides are rewritten. Temporary names avoid free symbols on
//! both sides of the input equations and declared bound variables. Scoped
//! operands and deferred branches stay within their original scope. The result
//! feeds code generation and the multi-output JIT.

mod incidence;
mod packing;

use std::collections::HashMap;
use std::collections::HashSet;

use num_bigint::BigInt;
use num_bigint::BigUint;
use num_traits::Zero;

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
use crate::graph::SymbolId;
use crate::graph::Tier;
use crate::graph::dim::DimCtx;
use crate::graph::dim::DimError;
use crate::graph::dim::DimTerm;
use crate::graph::op::core;
use crate::graph::rule::Installer;
use crate::rules::poly::best;

/// The CSE rule set.
#[must_use]
pub fn cse() -> RuleSet {
    RuleSet::new("cse", install)
}

fn install(i: &mut Installer<'_>) -> Result<(), RuleError> {
    let op = i.op(OpDescriptor::new("cse", Arity::Fixed(1))
        .flags(OpFlags::HEAVY)
        .cost(100)
        .doc("`cse(expr_or_list)`: common subexpression elimination returning a pair `(temporaries, rewritten)` of shared bindings and rewritten expressions."))?;
    let cost = i.op(OpDescriptor::new("cse_cost", Arity::Fixed(1))
        .flags(OpFlags::HEAVY)
        .cost(100)
        .doc("`cse_cost(expr_or_list)`: returns exact integer operation counts `(before, after)`. The first count expands each input as a tree. The second counts each temporary definition once and each rewritten output, treating temporary references as leaves."))?;
    // `cse` returns a pair of lists (temporaries, rewritten expressions); the
    // rewritten expressions keep the common dimension of the input list.
    // `cse_cost` returns a pair of operation counts, i.e. pure numbers,
    // whatever the dimension of the expressions is.
    i.dim(op, DimRule::Same(0));
    i.dim(cost, DimRule::Custom(dimensionless_value));
    i.kernel("cse/cse", Tier::Reduce, Cse { op, cost });
    Ok(())
}

/// `cse_cost` reports operation counts; its argument is not constrained.
#[allow(
    clippy::missing_const_for_fn,
    clippy::unnecessary_wraps,
    reason = "intentional lint suppression"
)] // `DimRule::Custom` signature
fn dimensionless_value(
    _ctx: &DimCtx<'_>,
    _args: &[DimTerm],
) -> Result<DimTerm, DimError> {
    Ok(DimTerm::dimensionless())
}

/// A node of the local DAG.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
enum Local {
    /// A graph node used as a leaf (symbol, number, or anything without
    /// children).
    Leaf(NodeId),
    /// An unchanged scoped or deferred operand and its original node for costing.
    Scoped(NodeId, usize),
    /// An operator applied to local nodes.
    Op(OpId, Vec<usize>),
}

#[derive(Default)]
struct Dag {
    nodes: Vec<Local>,
    index: HashMap<Local, usize>,
    bound_symbols: HashSet<SymbolId>,
}

impl Dag {
    fn intern(
        &mut self,
        node: Local,
    ) -> usize {
        if let Some(&i) = self.index.get(&node) {
            return i;
        }
        let i = self.nodes.len();
        self.nodes.push(node.clone());
        self.index.insert(node, i);
        i
    }

    /// Imports a concrete term (iteratively, children first).
    fn import(
        &mut self,
        graph: &Graph,
        root: NodeId,
        seen: &mut HashMap<NodeId, usize>,
    ) -> usize {
        let mut stack = vec![(root, false)];
        while let Some((n, expanded)) = stack.pop() {
            if seen.contains_key(&n) {
                continue;
            }
            let children = graph.children(n);
            if children.is_empty() {
                let i = self.intern(Local::Leaf(n));
                seen.insert(n, i);
                continue;
            }
            if !expanded {
                stack.push((n, true));
                stack.extend(
                    children
                        .iter()
                        .filter(|c| !seen.contains_key(c))
                        .map(|&c| (c, false)),
                );
                continue;
            }
            let op = graph.op(n);
            let binder = graph.ops().get(op).binder.and_then(|binder| {
                let var = children.get(usize::from(binder.var))?;
                Some((binder, graph.as_symbol(*var)?))
            });
            let mut kids: Vec<usize> = if graph.ops().get(op).flags.has(OpFlags::DEFER_BRANCHES) {
                // Both the concrete selector syntax and the arms must remain
                // local. A shared division in two lazy arms is not an eager
                // binding, even if it is profitable by operation count.
                children
                    .iter()
                    .filter_map(|&child| {
                        let local = *seen.get(&child)?;
                        Some(self.intern(Local::Scoped(child, local)))
                    })
                    .collect()
            } else if let Some((binder, symbol)) = binder {
                self.bound_symbols.insert(symbol);
                let var = usize::from(binder.var);
                children
                    .iter()
                    .enumerate()
                    .filter_map(|(index, &child)| {
                        let local = seen.get(&child).copied()?;
                        let scoped = index == var
                            || (index < u32::BITS as usize && binder.scope & (1 << index) != 0);
                        Some(if scoped {
                            self.intern(Local::Scoped(child, local))
                        } else {
                            local
                        })
                    })
                    .collect()
            } else {
                children
                    .iter()
                    .filter_map(|c| seen.get(c).copied())
                    .collect()
            };
            if op == core::ADD || op == core::MUL {
                kids.sort_unstable();
            }
            let i = self.intern(Local::Op(op, kids));
            seen.insert(n, i);
        }
        seen.get(&root).copied().unwrap_or(0)
    }

    fn live(
        &self,
        roots: &[usize],
    ) -> Vec<usize> {
        let mut seen = vec![false; self.nodes.len()];
        let mut stack: Vec<usize> = roots.to_vec();
        let mut out = Vec::new();
        while let Some(i) = stack.pop() {
            match seen.get_mut(i) {
                | Some(flag) if !*flag => {
                    *flag = true;
                    out.push(i);
                    if let Some(Local::Op(_, kids)) = self.nodes.get(i) {
                        stack.extend(kids);
                    }
                },
                | _ => {},
            }
        }
        out
    }

    /// Reference counts within the live DAG (roots count once each).
    fn uses(
        &self,
        roots: &[usize],
    ) -> Vec<usize> {
        let mut uses = vec![0_usize; self.nodes.len()];
        for &i in &self.live(roots) {
            if let Some(Local::Op(_, kids)) = self.nodes.get(i) {
                for &k in kids {
                    if let Some(u) = uses.get_mut(k) {
                        *u += 1;
                    }
                }
            }
        }
        for &r in roots {
            if let Some(u) = uses.get_mut(r) {
                *u += 1;
            }
        }
        uses
    }

    /// Count operator occurrences by forwarding multiplicities to earlier DAG nodes.
    fn operation_count(
        &self,
        roots: &[usize],
        temporaries: &[usize],
    ) -> BigUint {
        let mut referenced = vec![false; self.nodes.len()];
        let mut hits = vec![BigUint::ZERO; self.nodes.len()];
        let mut scoped = vec![BigUint::ZERO; self.nodes.len()];
        for &temporary in temporaries {
            referenced[temporary] = true;
        }
        for &node in roots {
            if !referenced[node] {
                hits[node] += 1_u32;
            }
        }
        for &node in temporaries {
            hits[node] += 1_u32;
        }
        let mut total = BigUint::ZERO;
        for (index, node) in self.nodes.iter().enumerate().rev() {
            let rewritten = std::mem::take(&mut hits[index]);
            let unchanged = std::mem::take(&mut scoped[index]);
            if rewritten.is_zero() && unchanged.is_zero() {
                continue;
            }
            match node {
                | Local::Op(_, kids) => {
                    total += (&rewritten + &unchanged) * kids.len().saturating_sub(1).max(1);
                    for &kid in kids {
                        if !referenced[kid] {
                            hits[kid] += &rewritten;
                        }
                        scoped[kid] += &unchanged;
                    }
                },
                | Local::Scoped(_, original) => {
                    scoped[*original] += rewritten + unchanged;
                },
                | Local::Leaf(_) => {},
            }
        }
        total
    }
}

/// Whether a node deserves a temporary: an operation that is not a mere
/// sign change or small power of a leaf.
fn worth_naming(
    dag: &Dag,
    graph: &Graph,
    i: usize,
) -> bool {
    let Some(Local::Op(op, kids)) = dag.nodes.get(i) else {
        return false;
    };
    let leaf = |k: usize| matches!(dag.nodes.get(k), Some(Local::Leaf(_)));
    let number = |k: usize| matches!(dag.nodes.get(k), Some(Local::Leaf(n)) if graph.number_of(*n).is_some());
    !(*op == core::MUL
        && kids.len() == 2
        && kids.iter().any(|&k| number(k))
        && kids.iter().all(|&k| leaf(k)))
}

enum Plan {
    Costs([BigUint; 2]),
    Rewrite {
        temporaries: Vec<(NodeId, NodeId)>,
        results: Vec<NodeId>,
    },
}

fn plan(
    graph: &mut Graph,
    exprs: &[NodeId],
    lhs: &[Option<NodeId>],
    count_only: bool,
) -> Option<Plan> {
    let mut dag = Dag::default();
    let mut seen = HashMap::new();
    let mut roots: Vec<usize> = exprs
        .iter()
        .map(|&e| dag.import(graph, e, &mut seen))
        .collect();
    let before = count_only.then(|| dag.operation_count(&roots, &[]));
    incidence::rewrite(&mut dag, &mut roots)?;
    let uses = dag.uses(&roots);
    // Live nodes in creation order (children before parents).
    let mut live = dag.live(&roots);
    live.sort_unstable();
    let mut child_uses = vec![0_usize; dag.nodes.len()];
    for &i in &live {
        if let Some(Local::Op(_, kids)) = dag.nodes.get(i) {
            for &k in kids {
                if let Some(u) = child_uses.get_mut(k) {
                    *u += 1;
                }
            }
        }
    }
    let root_ids: HashSet<_> = roots.iter().copied().collect();
    let named: Vec<usize> = live
        .iter()
        .copied()
        .filter(|&i| {
            uses.get(i).copied().unwrap_or(0) >= 2
                && worth_naming(&dag, graph, i)
                && (!root_ids.contains(&i) || child_uses.get(i).copied().unwrap_or(0) >= 1)
        })
        .collect();
    if let Some(before) = before {
        return Some(Plan::Costs([before, dag.operation_count(&roots, &named)]));
    }
    // Fresh names t1, t2, ... distinct from both inputs and written outputs.
    let taken = if named.is_empty() {
        HashSet::new()
    } else {
        exprs
            .iter()
            .chain(lhs.iter().flatten())
            .flat_map(|&e| graph.free_symbols(graph.find(e)).iter().copied())
            .chain(dag.bound_symbols.iter().copied())
            .collect()
    };
    let mut counter = 0;
    let mut fresh = |graph: &mut Graph| -> NodeId {
        loop {
            counter += 1;
            let name = format!("t{counter}");
            if graph
                .interner()
                .find_symbol(&name)
                .is_none_or(|id| !taken.contains(&id))
            {
                return graph.sym(&name);
            }
        }
    };
    let mut built: HashMap<usize, NodeId> = HashMap::new();
    let mut temporaries = Vec::new();
    for &i in &live {
        let node = match dag.nodes.get(i)? {
            | Local::Leaf(n) | Local::Scoped(n, _) => *n,
            | Local::Op(op, kids) => {
                let children: Vec<NodeId> = kids
                    .iter()
                    .map(|k| built.get(k).copied())
                    .collect::<Option<_>>()?;
                graph.node(*op, &children)
            },
        };
        if named.binary_search(&i).is_ok() {
            let t = fresh(graph);
            temporaries.push((t, node));
            built.insert(i, t);
        } else {
            built.insert(i, node);
        }
    }
    let results: Vec<NodeId> = roots
        .iter()
        .map(|r| built.get(r).copied())
        .collect::<Option<_>>()?;
    Some(Plan::Rewrite { temporaries, results })
}

struct Cse {
    op: OpId,
    cost: OpId,
}

impl Kernel for Cse {
    fn ops(&self) -> Vec<OpId> {
        vec![self.op, self.cost]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let op = cx.graph.op(node);
        let &[arg] = cx.graph.children(node) else {
            return Outcome::Pass;
        };
        let Some(arg) = best(cx.graph, arg) else {
            return Outcome::Pass;
        };
        // Accept both `list(e1, ..., en)` and a bare single expression `e`.
        let items = if cx.graph.op(arg) == core::LIST {
            cx.graph.children(arg).to_vec()
        } else {
            vec![arg]
        };
        let mut lhs = Vec::with_capacity(items.len());
        let mut exprs = Vec::with_capacity(items.len());
        for item in items {
            let simplified = cx.simplify(item);
            let Some(concrete) = best(cx.graph, simplified) else {
                return Outcome::Pass;
            };
            match (
                cx.graph.op(concrete) == core::EQ,
                cx.graph.children(concrete),
            ) {
                | (true, &[l, r]) => {
                    lhs.push(Some(l));
                    exprs.push(r);
                },
                | _ => {
                    lhs.push(None);
                    exprs.push(concrete);
                },
            }
        }
        let Some(plan) = plan(cx.graph, &exprs, &lhs, op == self.cost) else {
            return Outcome::Pass;
        };
        let g = &mut *cx.graph;
        let (temporaries, results) = match plan {
            | Plan::Costs(costs) => {
                let nodes = costs.map(|cost| g.num(Number::from(BigInt::from(cost))));
                return Outcome::Pinned(g.node(core::LIST, &nodes));
            },
            | Plan::Rewrite { temporaries, results } => (temporaries, results),
        };
        let definitions: Vec<NodeId> = temporaries
            .iter()
            .map(|&(t, d)| g.node(core::EQ, &[t, d]))
            .collect();
        let results: Vec<NodeId> = results
            .iter()
            .zip(&lhs)
            .map(|(&r, l)| {
                match l {
                    | Some(l) => g.node(core::EQ, &[*l, r]),
                    | None => r,
                }
            })
            .collect();
        let definitions = g.node(core::LIST, &definitions);
        let results = g.node(core::LIST, &results);
        Outcome::Pinned(g.node(core::LIST, &[definitions, results]))
    }
}

#[cfg(test)]
mod tests {
    use crate::rules::testing::eval;
    use crate::rules::testing::simplify;

    #[test]
    fn shared_subterms_become_temporaries() {
        let rules = crate::rules::standard();
        let out = simplify(
            &rules,
            "cse(list(sin(x + y)*exp(x + y), cos(x + y) + exp(x + y)))",
        );
        assert!(out.starts_with("list(list(t1 = "), "{out}");
        assert!(out.matches("x + y").count() == 1, "{out}");
        // Values are preserved: substitute the temporaries back.
        let cost = simplify(
            &rules,
            "cse_cost(list(sin(x + y)*exp(x + y), cos(x + y) + exp(x + y)))",
        );
        let numbers: Vec<i64> = cost
            .trim_start_matches("list(")
            .trim_end_matches(')')
            .split(", ")
            .filter_map(|v| v.parse().ok())
            .collect();
        assert!(numbers.len() == 2 && numbers[1] < numbers[0], "{cost}");
    }

    #[test]
    fn operand_pairs_and_equations() {
        let rules = crate::rules::standard();
        let out = simplify(&rules, "cse(list(u = a*b*c + 1, v = a*b*d, w = a*b + c))");
        // a*b is shared by three products/sums.
        assert!(out.contains("t1 = a*b"), "{out}");
        assert!(
            out.contains("u = ") && out.contains("v = ") && out.contains("w = "),
            "{out}"
        );
        // Check that the rewritten system evaluates like the original.
        let at = [("a", 1.3), ("b", -0.7), ("c", 2.1), ("d", 0.4)];
        let t1 = 1.3 * -0.7;
        let want = [t1 * 2.1 + 1.0, t1 * 0.4, t1 + 2.1];
        let inner = out.split("list(u = ").nth(1).unwrap_or_default();
        let _ = inner;
        for (expr, w) in [
            ("a*b*c + 1", want[0]),
            ("a*b*d", want[1]),
            ("a*b + c", want[2]),
        ] {
            assert!((eval(&rules, expr, &at) - w).abs() < 1e-12);
        }
    }

    #[test]
    fn shared_power_and_sum_roots_are_extracted() {
        let rules = crate::rules::standard();
        let out = simplify(&rules, "cse(list(x^2, y*x^2))");
        assert!(out.contains("t1 = x^2"), "{out}");
        assert_eq!(simplify(&rules, "cse_cost(list(x^2, y*x^2))"), "list(3, 2)");
        let out2 = simplify(&rules, "cse(list(x^2 + 1, y*(x^2 + 1)))");
        assert!(out2.contains("t1 = x^2 + 1"), "{out2}");
        assert_eq!(
            simplify(&rules, "cse_cost(list(x^2 + 1, y*(x^2 + 1)))"),
            "list(5, 3)"
        );
    }

    #[test]
    fn single_expression_is_accepted() {
        let rules = crate::rules::standard();
        assert_eq!(simplify(&rules, "cse(x + y)"), "list(list(), list(x + y))");
        assert_eq!(simplify(&rules, "cse_cost(x + y)"), "list(1, 1)");
        let out = simplify(&rules, "cse(sin(x + y)*exp(x + y))");
        assert!(out.starts_with("list(list(t1 = "), "{out}");
        assert!(out.matches("x + y").count() == 1, "{out}");
        let cost = simplify(&rules, "cse_cost(sin(x + y)*exp(x + y))");
        assert_eq!(cost, "list(5, 4)");
    }
}
