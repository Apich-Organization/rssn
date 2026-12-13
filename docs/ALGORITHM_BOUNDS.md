# Search bounds and numerical error models

[中文](ALGORITHM_BOUNDS.zh.md)

## Extracting shared expressions

`graph::Extractor::new_dag_with_budget(graph, roots, model, visits_per_component)` returns an extractor and optional `graph::extract::DagBounds`. The usual `new_dag` entry used in integration analysis allows 65,536 visits per component. The ordinary tree extractor remains separate.

For every reachable class $v$ let $y_v$ indicate demand, and $x_e$ select one of its possible representatives. The objective and constraints are

$$
\min \sum_e c_e x_e,\qquad
y_r=1\ (r\in R),\quad
\sum_{e\in E(v)} x_e=y_v,\quad
x_e\le y_u\ (u\in children(e)).
$$

Variables are binary and selected edges must be acyclic. The own cost $c_e$ counts once across all roots. Pins cost one. A deferred selector retains its concrete syntax and shares only with other frozen selectors. The model's child scale contributes to tree cost. It does not multiply the joint objective.

Bottom-up grounding gives a feasible assignment. Every child common to all alternatives of a required class is itself required. An arc into a required class can be cut when its endpoints belong to different strongly connected components. The demand is guaranteed and such an arc lies on no cycle. The remaining weak components run independently on immutable arrays.

For an optional vertex with $d_v$ incoming occurrences, assign each occurrence a toll $t_v=\lfloor\min_{e\in E(v)} c_e/d_v\rfloor$. Use zero for mandatory vertices and zero indegree. Replace each cost by

$$c'_e=c_e-d_v t_v+\sum_{u\in children(e)} t_u.$$

Each adjusted cost is nonnegative. Every charged child is selected, so total receipts cannot exceed the deductions. Every search prefix uses the larger of the original and adjusted lower bounds, pricing each required undecided vertex at its minimum in that system. For example, two roots priced at 5 each may instead cost 1 each plus a common 6. Either individual exchange raises the price to 12. The joint choice costs 8, matching the adjusted lower bound.

`upper` prices the returned acyclic solution. Equal bounds establish optimality on the reachable snapshot. With a gap the returned solution is feasible and search may improve it. Missing bounds indicate that at least one root has no admissible finite derivation. Worst-case search is exponential. These are optimization bounds, independent of evidence for the equalities in the graph.

## Linear proof search

The exact-real checker still replays a nonnegative rational combination of the initial rows in every branch. Search projects an atom by Fourier–Motzkin while the number of opposing pairs fits both the removed rows and remaining fuel. Otherwise it starts a sparse feasibility dictionary on the projected rows.

A strict row uses $s_i=a_i x+b_i+\varepsilon\le0$ with positive infinitesimal $\varepsilon$. Right-hand sides are lexicographic rational pairs. A violated basic slack can pivot on a free variable or a positive coefficient of a nonbasic slack. Independent row substitutions can run in parallel. With no pivot, the conflicting row gives nonnegative weights on the projected constraints. Composing with their original weights preserves premise indices. A depleted budget supplies no proof.

## Algebra and matrix functions

- **FGLM.** For a zero-dimensional quotient of dimension $D\le400$, the largest immediate divisor of a target monomial triggers insertion once all other immediate divisors are standard. This visits $D$ standard monomials and the minimal generators of the target leading ideal. Multiplication uses a sparse predecessor, caches columns by source monomial, and batches independent normal forms. Rational elimination clears denominators and removes integer content.
- **Wiedemann.** Projected minimal polynomials supply divisors of the matrix minimal polynomial. For a candidate $M$, a nonzero row $r$ of $M(A)$ supplies a missing factor via the sequence $rA^k e_j$ with $r_j\ne0$. Zero rows propagate using $AM(A)=M(A)A$. Certification may require checking every row. The solve updates its residual with each recovered factor and checks the final vector by substitution.
- **Matrix functions.** `kernels::matfun::phi_krylov` computes $\sum_{j=0}^p\varphi_j(tA)b_j$ in an augmented space of dimension $n+p$. Include any external time powers in the input vectors. With a caller-supplied upper bound on $\lambda_{\max}((tA+tA^T)/2)$ the reported estimate bounds the final projection error in exact arithmetic. Without it, the estimate measures integrated defect, which a growing semigroup can amplify. Roundoff and callback errors are excluded. Dense `phi_matrices` shares a Taylor expansion of $k!\varphi_k$ across orders and doubles with independent matrix products, using $O((p+1)n^2)$ storage.
