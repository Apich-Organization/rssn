# Scoped resolution and shared arithmetic

[中文](RESOLUTION_AND_CSE.zh.md)

## A proof for many alternatives

Suppose a guard contains 20 independent clauses of the form
$P_i\lor Q_i$, and one more clause $x>1\lor x>2$. To justify the rewrite
under $x>0$, expanding all clauses would create $2^{21}$ combinations.
The [resolution search](../src/deduction/propositional/resolution/search.rs)
can learn that each of $x>1$ and $x>2$ conflicts with $x\le0$. Resolving
with the last disjunction closes the proof. Only that disjunction needs
to survive as a condition, even if the solver made other choices first.

Small covers in `Context` retain the direct case checker. A prediction of
more than 32 combinations sends the query to signed resolution first.
Exhausting the direct Boolean cover or encountering a failed arithmetic
case with disequalities also allows resolution. Both routes require replay
before proof consumers can use the result.

### What the checker trusts

The [encoder](../src/deduction/propositional/resolution/encode.rs) constructs
one demand $d(F,s)$ for a formula at polarity $s$. Top-level hypotheses
and the negated goal supply units. Negation reverses polarity. A positive
conjunction or a negative disjunction requires both children. The other
two cases require at least one child. For parent $p$ and child demands
$a,b$ these are respectively

$$
(\neg p\lor a)\land(\neg p\lor b),\qquad
\neg p\lor a\lor b.
$$

Every model of the original query extends to a selection of witnesses.
A false demand only means the witness is unused. In particular a scalar
comparison on an unselected arm provides no real membership. Incompatible
domain claims, analytic implications and complementary custom atoms add
exclusion clauses. An active disequality requires one of two strict
orderings, allowing its sign to be chosen lazily.

The [arithmetic oracle](../src/deduction/propositional/resolution/theory.rs)
partitions rows by shared linear columns, including square atoms with their
exact arguments. At a Boolean fixed point, changed components share a
deterministic arithmetic budget and can run in parallel. For an inconsistent
subset $I$ it learns $\bigvee_{i\in I}\neg d_i$. Shrinking the set requires
fresh evidence, since deleting a row can renumber implicit square axioms.

The [checker](../src/deduction/propositional/resolution.rs) regenerates the
clauses in the receiving scope. It checks each learned arithmetic clause
using the exact linear checker. Every other step resolves earlier clauses
on opposite occurrences of one pivot. Only a final empty clause proves
the query. A backwards traversal recovers the used declarations and
premises, projecting independent conjuncts while retaining disjunctions
as a whole. Watches, decision levels and backjumps carry no authority.
The search allows 4096 Boolean variables, 256 distinct arithmetic rows
and 256 other atoms. Separate budgets bound formula traversal, search
steps and rational elimination. A failed search is inconclusive.

## Sparse all-different filtering

The [AC matcher](../src/graph/pattern/injection.rs) assigns constrained rows to distinct operand occurrences. After finding a matching, an unmatched edge has support if it can enter an alternating cycle or lead to a spare column. An iterative Tarjan traversal reads candidate bits directly, propagates reachability to spare columns and closes tight components in sink order. The universal domain doubles as the mask of columns outside completed tight components. This eliminates the auxiliary displacement matrix and preserves the order of the surviving candidates. Repeated bindings and nested patterns still require the full matcher.

## Free variables during graph rebuilds

For the symbols $S$ still tracked by a class and the free symbols $F_i$ of each child after scope filtering, the rebuild computes $S\cap\bigcup_i F_i=\bigcup_i(S\cap F_i)$. A bit set tracks coverage and permits early termination when every tracked symbol is present. Batched changes carry symbol identities so an earlier update to the same class cannot shift the meaning of later bits.

## Numeric witness propagation

The [scheduler](../src/graph/schedule/witness.rs) visits reachable classes in reverse discovery order. Each blocked expression watches its first missing operand. When that class receives a value, the search resumes at the following operand. Two priority queues preserve the order of the current and next sweeps, including which equivalent spelling supplies the first finite value. A cycle without a known input or an evaluable alternative stays unresolved.

For $B$ blocked spellings the worklist takes $O(B)$ space. Each argument is checked a bounded number of times, and each blocked spelling enters a priority queue at most once. Already ordered inputs need no watch entries.

## Incremental extraction costs

Initial tree pricing and DAG grounding use contiguous reverse occurrence lists. Repeated children have separate occurrences. In the queue phase of tree pricing, a wide candidate tracks the count of unpriced children and the exact sum of known prices in a 128-bit accumulator. Each improvement updates one entry per affected occurrence. Saturation happens only when reading a candidate price, so later reductions can bring a saturated sum back into range. This avoids scanning all children on each update and preserves the existing queue order.

## Incidence optimization for cse and cse_cost

A row denotes a live addition or multiplication. Each column represents
one occurrence of an operand, so the two copies of $a$ in $a+a+b$ have
different slots. Its support $S$ lists the rows using that slot. Sums
and products are separate. [Independent components](../src/rules/cse/incidence.rs)
can run in parallel. Binding scopes, selectors and deferred branches retain
their concrete operands. In particular a division used in two lazy arms
does not become an unconditional temporary.

For two columns $S,T$ choose any $U\subseteq S\cap T$ of size at least
two. Define the pair once in place of its $|U|$ uses. The new state
replaces those columns by $S\setminus U,T\setminus U,U$. Discard supports
of size below two from the optimization, retaining their remaining uses
for emission. For a multiset $M$ of supports the recurrence is

$$
F(M)=\max\left(0,\max_{S,T,U}\bigl(|U|-1+F(M')\bigr)\right).
$$

For instance, on rows $a+b+c, a+b+d, a+c, b+d$, contracting $a+b$
first saves one operation. Sharing $a+c$ and $b+d$ saves two. Including
binary rows in the optimization allows existing outputs to serve as
temporaries.

[Memoization](../src/rules/cse/packing.rs) keys states by sorted support
masks. The cycle rank $E-V+C$ of the bipartite graph bounds further
savings, where $C$ counts connected components. A contraction of $k$ uses
removes $k$ edges. If both old columns survive, the vertex count grows by
one and the component count grows by at most two. Each disappearing old
column lowers both of those bounds by one. Thus rank drops by at least
$k-1$. Removing degree-one columns preserves rank.

Cores of at most 22 incidences solve the recurrence exactly. Larger ones
first merge equal supports and contract disjoint pairs over full
intersections. A sparse inverted index retains one best partner per
column. Each batch strictly decreases incidence count. Before interning, the planner expands each row back into its original operand multiset and checks multiplicities. Definitions are
interned once in dependency order. The recurrence prices binary operations
for the given occurrence slots. Wider planning is heuristic, and the final
naming policy and hash-consing can change the realized saving. `cse_cost`
counts the actual symbolic plan with arbitrary-precision integers. As with
other symbolic reassociations, floating-point evaluation order may change.
