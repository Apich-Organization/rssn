# Differential equations for parameter integrals

[中文](PERIODS.zh.md)

The Rust module [`rules::holonomic::periods`](../src/rules/holonomic/periods/mod.rs) derives a scalar Picard–Fuchs operator or a first-order Gauss–Manin system for

$$
I_P(t)=\int_{\gamma(t)}P(x,t)W(x,t)\,dx,\qquad P\in\mathbb Q(t)[x].
$$

The weight has rational logarithmic derivatives. Products of algebraic powers and exponentials of rational functions are examples. A single `Plan` serves any number of polynomial amplitudes. All polynomial arrays store coefficients in ascending order.

## An elliptic integral at a singular expansion point

Choose $W=[x(1-x)(1-tx)]^{-1/2}$ on the positive branch for $0<t<1$. Both endpoints are integrable branch points. The weight at zero has mass $\pi$. The normalized germ $F=I_1/\pi$ satisfies

$$
4t(t-1)F''+(8t-4)F'+F=0,\qquad
F(0)=1,\qquad
4(k+1)^2 f_{k+1}=(2k+1)^2 f_k.
$$

```rust
use num_rational::BigRational as Q;
use rssn::kernels::holonomic::RatFn;
use rssn::rules::holonomic::periods::{Contour, Error, Limits, Plan, Weight};

fn elliptic() -> Result<Vec<Q>, Error> {
    let limits = Limits::default();
    let one = RatFn::constant(Q::from_integer(1.into()));
    let t = RatFn::poly(vec![Q::from_integer(0.into()), Q::from_integer(1.into())]);
    let base = vec![RatFn::zero(), one.clone(), one.add(&t).neg(), t];
    let w = Weight::power(&base, &Q::new((-1).into(), 2.into()), limits)?;
    let plan = Plan::new(&w, limits)?;
    let contour = Contour::Path { from: RatFn::zero(), to: one.clone() };
    let p = vec![one];
    let germ = plan.euler_series(&p, 16)?;
    assert!(plan.verify(&p, &contour, &germ.certificate)?);
    assert!(plan.verify_euler(&p, 16, &germ)?);
    let system = plan.system(&contour)?;
    let row = plan.project(&p, &contour)?;
    assert_eq!(row.coordinates.len(), system.basis.len());
    Ok(germ.coefficients)
}
```

The first coefficients are $1,1/4,9/64,25/256$. For the original integral multiply by $\pi$. More generally `euler_series` fixes the mass of **W alone** at zero to one. Any external constant, including a branch factor, must be restored by the caller.

## Graph and scheduling

`Integrand::from_term(graph, f, x, t, limits)` reads a concrete expression DAG with distinct symbol nodes. It accepts exact rational arithmetic, products, rational powers, builtin square roots and exponentials of rational functions. Keep the weight factored outside sums. Logarithmic derivatives do not determine the constant multipliers of individual summands. Use `input.plan(limits)?.integrate(&input.amplitude, &contour)` for a graph-derived `input`. No graph union follows from a choice of integration path.

```rust
use rssn::graph::Graph;
use rssn::rules::holonomic::periods::{Integrand, Limits};

fn from_graph() -> Result<(), Box<dyn std::error::Error>> {
    let mut graph = Graph::new();
    let x = graph.sym("x");
    let t = graph.sym("t");
    let f = graph.parse("(x*(1-x)*(1-t*x))^(-1/2)")?;
    let limits = Limits::default();
    let input = Integrand::from_term(&graph, f, x, t, limits)?;
    let plan = input.plan(limits)?;
    let germ = plan.euler_series(&input.amplitude, 16)?;
    assert!(plan.verify_euler(&input.amplitude, 16, &germ)?);
    Ok(())
}
```

The existing `holonomic_ode`, `holonomic_recurrence`, `holonomic_series`, `holonomic_zero` and `holonomic_equal` rules use the same [postorder snapshot](../src/rules/holonomic/work.rs). Preparation extracts concrete operands and records the last use of each DAG value. Each scheduler worker expands its own rational subtrees once, evaluates the requested exact computation and returns pure data. Graph writes occur in node order. The execution policy determines when independent requests run concurrently. No new dynamic operator or foreign-function signature is required.

The graph adapter uses the existing `max_terms` budget for the unfolded tree size per root, dense power degrees and uncompressed product iterations. It allows up to that many 64-bit words for the estimated size of a powered leading scalar. Unit leading coefficients and vanishing constant terms permit very large outer powers in truncated series. Exceeding a graph budget leaves the request unreduced.

## Horizontal lift and finite dimension

Write $W_x/W=A/B$ and $W_t/W=T/B$. The constructor checks $B\ne0$, divides out common x factors, and verifies $(A_t-T_x)B=AB_t-TB_x$. A Bézout calculation produces $U$ with $AU=T\bmod B$. Failure of the divisibility test gives `NoLift`. With $H=(T-AU)/B-U_x$,

$$
\partial_t(RW)=(R_t-U R_x+HR)W+\partial_x(URW).
$$

This polynomial transport avoids building successively higher powers of the pole denominator. Remove exact derivatives $\partial_x(BCW)$ by eliminating the image of $C\mapsto BC'+(B'+A)C$ from the highest power down. For $s=\max(\deg B-1,\deg A)\ge0$ the prospective pivot at power $m+s$ equals

$$
[x^s](B'+A)+m[x^{s+1}]B.
$$

Keep the $s$ low powers and the one possible extra power with a vanishing pivot. When $s=-1$ ordinary polynomial integration removes every power. Each regular endpoint adds one coordinate. The resulting dimension bounds the order of the scalar equation in exact arithmetic. Extra symmetries, relations between endpoint values and unused resonant images can make the minimal order smaller.

`system` builds and locally checks independent rows of $Y'=MY$ in parallel. `project` gives a row $c$ with $I_P=cY$. For instance on $[0,1]$ with $W=e^{tx}$ the basis consists of the endpoint values $1,e^t$ and $c=(-1/t,1/t)$ for $P=1$. The pole of this row at zero is removable in the integral. `moments` returns ordered scalar searches with separate diagnostics.

## Replay and analytic scope

For a scalar equation `integrate` stores $R_i,S_i$ and `verify` checks

$$
PW=R_0W+\partial_x(S_0W),\qquad
\partial_t(R_{i-1}W)=R_iW+\partial_x(S_iW).
$$

The checker normalizes all input fractions, multiplies through by $B$, and compares coefficients without reconstructing the lift or rerunning elimination. At a moving regular endpoint $e(t)$ of orientation $\sigma=\pm1$ the coordinate multiplying $W(e,t)$ starts at $\sigma S_0(e)$ and evolves by

$$
z_i=z'_{i-1}+\left[(T+e'A)/B\right]_{x=e}z_{i-1}
+\sigma(S_i(e)+e'R_{i-1}(e)).
$$

A simple pole with constant rational residue $\alpha>-1$ requires $T(e)+e'A(e)=0$. Both the initial primitive and every subsequent moving flux must vanish there. At a cutoff distance $\epsilon$ the boundary contribution is then $O(\epsilon^{1+\alpha})$. Higher poles and unsupported residues are rejected. A cycle must close on the chosen weight sheet. Work on a regular parameter patch with continuously transported branches, no poles crossing the interior and a valid differentiable contour deformation. The caller establishes those analytic hypotheses, including any exclusions from the original expression.

Incremental elimination carries witnesses for the derivative rows. The final replay checks the polynomial linear combination of **both** the remainders and boundary coordinates. `Certificate::operator` is compatible with `kernels::holonomic::recurrence`. To check the series itself, use `verify_euler`. It replays the equation, recomputes the exceptional beta moments and applies each differential monomial directly to the supplied coefficients, independently of the recurrence conversion.

## Exact Euler initial data and limits

On $[0,1]$ remove stationary factors $x^\alpha(1-x)^\beta$ with both exponents greater than $-1$. At $t=0$ the residual weight must be constant in x and its normalized denominator independent of x. The amplitude must be regular there. Write $W=W(x,0)E$ and clear the remaining scalar denominators by one polynomial $D(t)$ with $D(0)=1$. Denote the cleared transport coefficients by $\widehat B,\widehat T$ with $\widehat B_0=1$. Then

$$
n E_n=\sum_{j<n}(\widehat T_{n-1-j}-j\widehat B_{n-j})E_j,\qquad
\frac{\mu_j}{\mu_{j-1}}=\frac{\alpha+j}{\alpha+\beta+j+1},\quad\mu_0=1.
$$

Use the beta moments $\mu_j$ to integrate the coefficients of $(DP)E$, then divide the series by $D$. A ring buffer retains only the history required by the cleared polynomial degrees. Direct terms extend through the last zero of the recurrence pivot in the requested prefix. Every available recurrence equation is checked against those seeds. Further coefficients follow from the scalar recurrence.

`Limits` bounds order, requested length, x and t degrees, scalar bit lengths and the common denominator used for coefficient convolution. The bounds apply to intermediate representations and may reject a small final answer. They do not cap total bytes. Cancellation and exhausted limits produce errors. A failed search does not disprove holonomicity.
