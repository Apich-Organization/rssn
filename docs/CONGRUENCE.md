# Incremental congruence, evidence and AC matching

[中文](CONGRUENCE.zh.md)

## Frozen repair waves

For a concrete node $u$, the memo key $K_P(u)$ contains its operator, payload and child representatives in partition $P$. The suffix is sorted for commutative operators. A deferred branch selector retains its concrete identity. Its free inputs are computed on the original DAG, including binder scopes. An equality that removes a name from a condition must not silently remove that input from evaluation.

Suppose union by size redirects $b$ to $a$. A key can change only if a child previously resolved to $b$. Save the inclusive endpoints of the old use list of $b$ before concatenation. A live parent has a cell for each distinct child class at construction. Cell links only change when appending to a tail. Any two saved intervals are disjoint or nested, with the larger one saved later. Traversing the list of intervals backwards allows a covered head to be skipped. A visit stamp deduplicates parents across child classes. Cells for redundant parents remain in the arena and are ignored.

A wave removes the old keys, probes the remaining table on a fixed partition, then commits in discovery order. Parallel misses are rechecked if their hash became occupied during the commit. Every collision requires a full equality check. The graph records congruences before committing any new unions. The next wave consumes any displaced lists. Each successful union decreases the number of classes. At closure every live key has a unique owner. If $U$ is the number of use cells and $N$ the final node count, there are at most $U\lfloor\log_2 N\rfloor$ displaced-cell visits over all unions, since every displacement at least doubles the class size. This bound excludes analysis propagation, key construction and proof replay. No repair allocates a new use cell.

Free-symbol sets shrink by intersection. A union schedules the users of precisely the sides whose sets shrank. Each analysis tile computes parent sets on a read-only snapshot and intersects them during commit. A later shrink queues another interval. Monotonicity and the finite initial sets ensure termination, including on cycles.

## Recovering proof paths

Suppose ordinary search has $a=b=c$ and only $b=c$ is certified. Storing only $f(b)=f(a)$ and $f(c)=f(a)$ would leave no certified path between the two outer terms. A separate union forest scans the trace in historical order, joining certified endpoints and lifting congruences only when their earlier operand pairs are connected. In each repair wave, parents of the same ordinary key are grouped by their projected child keys. Each group receives a supplementary star where the ordinary center cannot serve. Within commutative classes this projection also guides the pairing of child occurrences.

These labels ignore premise restrictions. They select candidate edges only. The existing replay algorithm must still find concrete operand proofs earlier than the edge and satisfy the caller's premise filter. Binding operators and varied coordinates require their own theorem checks. The index covers the current wave and does not retroactively grant new support to old congruences.

## Filtering associative-commutative assignments

For $m$ pattern positions and $n$ operand occurrences let $D_i$ contain compatible positions. Seek an injection $p$ with $p(i)\in D_i$. Equal classes are interchangeable during enumeration but retain their full multiplicity in this relaxation. A repeated bare hole with $k$ occurrences needs at least $k$ copies of its class. Linked positions use the next unused occurrence of that class. Nested absorptions compare sorted multisets or existing product classes.

A breadth-first alternating forest matches constrained rows first. Rows compatible with every occurrence fit afterwards because $m\le n$. For the resulting matching $M$, draw $i\to j$ when $M(j)\in D_i$. Mark rows reaching a spare occurrence. An edge taking $M(j)$ is feasible exactly when $j$ is marked or $j$ can reach $i$. In the second case the edge itself closes a cycle. Two iterative depth-first traversals identify the strongly connected components of the unmarked graph. Universal rows cannot take a column owned by an unmarked row. This filter is exact for the injection relaxation. The full solver still checks nested patterns and shared substitutions.

For example, consider the flat sum pattern `?x + ?x^?y + ?y`. Along an ordered argument path the matching e-nodes may all agree on one child class. Index that projection and skip multivalued paths. Each row selects at most one incoming index from an earlier row, forming a forest. Process the rows backwards. First discard powers whose exponent has no candidate in the last row, then discard bases with no remaining power in the middle row. A parent survives exactly when it can extend along its selected tree edges, ignoring collisions between rows and other unindexed constraints. This follows by induction from the leaves since the child subtrees are disjoint. Bucket lists preserve operand order. The full solver checks the remaining constraints on enumeration.

The packed domains occupy $O((q+1)\lceil n/64\rceil)$ words for $q$ constrained rows, including rows reduced by a semijoin. The tight-component passes take $O(q^2)$ time. Augmentation can take $O(q^2 n)$ in the worst case. Each selected edge uses $2n$ slots. Its construction is linear in $n$ plus the work scanning the projected paths in the graph. Backtracking remains exponential in general. The scheduler charges domain construction, search and wide result copies against the rule's fuel. There is no 128-operand exclusion. A depleted budget does not establish that no match exists.
