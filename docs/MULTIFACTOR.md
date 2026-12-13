# Exact multivariate factorisation

[中文](MULTIFACTOR.zh.md)

The Rust entry point `rules::poly::multifactor::factor` computes a product form over the rationals. A residual may stay unsplit when a search reaches its limits. The internal `factor_checked` entry used by the recursive integration field requires a complete decomposition. It returns `None` if no route can justify completeness. Both use the affine lifting engine in `src/rules/poly/multifactor/lifting.rs`. The existing Kronecker engine provides an independent route.

## A full-degree line

Let $D$ be the total degree. Fix one coordinate $X$ and substitute $y_i=Y_i+s_i X+b_i$ for each other coordinate. The first direction follows the support of a sparsest degree-$D$ term. Subsequent attempts translate or shear the line. Require $F(X,0)$ to have degree $D$ and to be square-free. Divide by the constant leading coefficient in $X$.

Every factor retains its total degree on this line. Indeed, specialising cannot increase degree, and both sums of degrees equal $D$. There can be no invisible factor independent of $X$. Since the section factors are distinct, the complete rational factorisation of $F(X,0)$ labels each possible global factor by a unique nonempty subset. A single section factor proves irreducibility. Multiple labels can belong to the same global factor.

For example, $X^2-1-Y$ has two labels $X-1$ and $X+1$ at $Y=0$. Neither label alone gives a polynomial factor. Conversely, for $S=y_1+\cdots+y_{12}$, the product $(X+S+1)(X-S+2)$ has two true linear factors and a quadratic section. The mixed-radix box has $3^{13}$ entries.

## Constraints from modular rays

Choose a word prime at which the monic chart and labels have invertible coefficient denominators. Each label must have a verified Bézout inverse for its complement. Monic global factors are integral at this prime by Gauss's lemma. Specialise the auxiliary coordinates to $Y=t v$ and lift each label and its complement independently as monic formal factors $A_i B_i=F$ over the residue field.

If $u$ indicates a global factor $G$, uniqueness of the coprime lifts and the product rule imply

$$
\sum_i u_i B_i\,\partial_X A_i=(F/G)\,\partial_X G.
$$

The right side has total degree at most $D-1$. Coefficients of $X^j t^k$ with $j+k\ge D$ give homogeneous linear constraints on $u$. The algorithm eliminates these rows as each layer arrives. It checks that the all-ones vector survives. A singular projection can remove useful constraints. It cannot remove a true factor.

With $r$ labels and rank $q$, only $r-q$ binary coordinates need enumeration. The remaining coordinates are fixed by the reduced rows, and any value outside $\{0,1\}$ rejects that choice. A child of a successful split reuses the same system and requires zeros outside its own labels. Every nonempty true child has at least one free coordinate, because the projection onto free coordinates is injective on the kernel. Thus a node with $m$ free coordinates has at most $2^{m-1}-1$ complementary pairs to try. The search tries a balanced pair first when $m\ge4$.

## Exact reconstruction and limits

For proposed monic section products $A_0,B_0$, take homogeneous layers in the total auxiliary degree. At order $k$ solve

$$
R_k=F_k-\sum_{0<i<k} A_i B_{k-i},\qquad
A_k=R_k B_0^{-1}\bmod A_0,\qquad
B_k=(R_k-A_k B_0)/A_0.
$$

The same verified inverse serves every auxiliary monomial. Corrections for distinct monomials run in ordered batches. The unique solution must satisfy $\deg_X A_k\le\deg A_0-k$ and its counterpart for $B_k$. A negative bound requires zero. All equations through order $D$ are checked, including the zero tail. Every accepted split multiplies back exactly. After reversing the chart the product of primitive, positive-leading factors is compared with the primitive input.

* The chart route tries up to eight lines with $D^2\le400000$. The ordinary form path first separates square-free parts. On the checked path a proper derivative GCD can separate repeated factors after a failed lift. Both children are checked again.
* Up to eight candidate primes are considered. If none works, all coordinates stay free. A bivariate chart uses one ray. Higher arity uses up to two. The precision ceiling is $\min(2D,\lfloor400000/(rD)\rfloor)$, requiring $O(rD\,\mathrm{precision}+r^2)$ field elements. Once at most three free bits remain after a layer of order at least two, the exact search takes over.
* The search allows 100,000 subset trials. Sparse products, cached powers and exact correction storage have size checks. Exhausting a resource, cancellation or failed arithmetic leaves the lifting route undecided. The worst-case subset search remains exponential, and the rational coefficient bit sizes can grow.
