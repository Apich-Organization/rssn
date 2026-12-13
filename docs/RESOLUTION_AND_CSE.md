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
