# Local expansions and implicit derivatives

[简体中文](LOCAL_EXPANSIONS.zh.md)

The Rust library offers two ways to work near a point. Use the algebraic
curve kernel for exact rational coefficients, including poles and fractional
powers. Use the tape for mixed partials of a smooth map or an implicit
system with many unknowns. These are native Rust APIs.

## Exact curves and local integrals

In [holonomic::algebraic](../src/kernels/holonomic/algebraic.rs),
`Curve::new` takes polynomials in ascending powers of y. Each coefficient
is a vector in ascending powers of x. The reduced equation S is monic and
square-free over Q(x). On Q(x)[y]/S the derivative obeys

$$D y=-S_x/S_y,\qquad D h=h_x+(D y)h_y.$$

The inverse of $S_y$ exists even for a reducible square-free equation.
`Curve::rational` also requires the supplied denominator to be invertible
on every generic component. `Section::annihilator` incrementally eliminates
successive derivatives. `Section::verify` evaluates the proposed operator
in the quotient module. A particular branch may satisfy a lower-order
equation. `Curve::pullback` applies this construction to a scalar linear
differential equation composed with y.

For a simple rational root at zero, `Curve::branch` seeds a recurrence
with exact Newton lifting. At a singular point, start with
`Curve::newton_chart`. Choose an edge from `edges()` and a nonzero rational
root of its characteristic polynomial. `NewtonEdge::rational_roots` uses
a modular image, Hensel lifting, bounded rational reconstruction and exact
multiplicity checks. Failure to find a suitable prime within `RootLimits`
is an error. Repeated `refine` steps change coordinates by

$$x=t^q,\qquad y=t^p(c+z).$$

Here p can be negative. Stop at a simple residual root or explicitly
select an identically zero residual. The [series](../src/kernels/holonomic/algebraic/newton/expansion.rs)
stores consecutive powers of the final parameter t, with $x=t^e$.
`Curve::verify_puiseux` replays the path and substitutes the coefficients
in the final equation. Callers must also check which path and precision
they requested. Rational leading coefficients are required at every step.

For a root or rational section $f=\sum_j c_j(x)y^j$, write $y=t^bY$.
[Local integration](../src/kernels/holonomic/algebraic/primitive_series.rs)
solves $tH'=e t^e f$ through an inclusive exponent M. A safe lower exponent is

$$w=\min\bigl(0,\min_{c_j\ne0}\{e(1+\operatorname{ord}_x c_j)+bj\}\bigr).$$

The term budget includes all $M-w+1$ slots, including leading cancellations.
The coefficient of $t^0$ on the right becomes the residue multiplying
$\log t$. The additive constant is fixed to zero. For $y^2=x$ on $y=t$,
the differential $((1+y)/x^2+1/x)\,dx$ has primitive
$-t^{-2}-2t^{-1}+2\log t$. Use `verify_local_primitive` with the original
path, termination choice and M. It checks the differentiated series after
clearing unit denominators. The result is a formal local identity. It makes
no claim about global periods or a radius of convergence.

## Mixed derivatives on a tape

[`TaylorPlan::new(orders, max_coefficients)`](../src/backend/tape/taylor.rs)
allocates $B=\prod_i(m_i+1)$ coefficients per scalar. The budget limits B,
not total memory. Axis zero varies fastest. With orders [1,1], a block
represents $a+b t+c u+d t u$ in that order. The coefficient at a multi-index
is the corresponding derivative divided by its multi-index factorial.

* `Tape::taylor_values` accepts one block per input and ordinary fixed parameters.
  It frees primal blocks on their final use.
* `Tape::taylor_vjp` also takes one weight block per output. It returns
  $F(X)$ and $J_F(X)^T W$ as series. This pairs vectors at each formal point.
* `TaylorPlan::mixed_gradient` accepts ordinary inputs, constant weights
  and one vector per axis. It restores the factorials on the highest mixed
  gradient coefficient. Orders [1,1] contract a third derivative with two
  directions and leave one index free.

The Taylor interpreter rejects ambiguous active branch boundaries and
selected opaque calls. An invalid unselected arm can be ignored. These
operations use floating point arithmetic. Rescale directions when the
coefficient range risks overflow or underflow.

## Implicit systems and repeated linear solves

For a smooth equation $F(y,x)=0$ supply the y variables first, a known
base solution, then Taylor blocks for x. At each positive total degree d,

$$J_y(0)y_\alpha=-[t^\alpha]F(y_{<d},x),\quad |\alpha|=d.$$

[`implicit_taylor`](../src/kernels/krylov_ext/gcrot/implicit.rs) forms
all right-hand sides of one degree in the same sweep. `implicit_taylor_vjp`
additionally solves $J_y(t)^T\lambda(t)=W(t)$ and returns
$-J_x(t)^T\lambda(t)$. The adjoint requires one further order of smoothness.
For $y^2=4+t$ at $y=2$, unit weight gives $1/4-t/32+O(t^2)$.

[`Tape::linearize_at`](../src/backend/tape/taylor/sweep/linearization.rs)
stores each selected local partial once. The circuit has the form
$dz=B\,dx+L\,dz$ with strictly lower triangular L. Forward and transpose
products traverse the same edges in opposite order. Recreate the circuit
when the point, program or parameters change.

[`fgcrot`](../src/kernels/krylov_ext/gcrot.rs) maintains pairs $AU=C$,
$C^TC=I$. A tiled QR and a small SVD compress the solution directions at
restart. Each call recomputes their images for the current operator.
Primal and transpose solves have independent recycle spaces and
preconditioners. The implicit solver rechecks every coefficient of the
equation and reports work and residuals. The caller must ensure a smooth
branch and a nonsingular base Jacobian. Small residuals can coexist with
large forward errors for ill-conditioned systems.
