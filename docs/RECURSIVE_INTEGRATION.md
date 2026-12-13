# Recursive integration and the scope of certificates

[中文](RECURSIVE_INTEGRATION.zh.md) · [Public entry points](SYMBOLIC_REASONING.md)

A checked result concerns a derivative on a regular local branch. Write $D=d/dx$. A reduction records

$$
f = Dg + r.
$$

`Solved` gives a primitive $g$ up to a locally constant term. `Partial` returns $g$ and the remaining **integrand** $r$. To continue, integrate $r$ and add that primitive to $g$. Neither result establishes continuity across a cut or convergence at an endpoint.

## Why the coefficient field matters

Consider an exponential generator $t$ with $Dt=at$ over a differential field $K$. For a nonzero integer $m$, finding a primitive $ut^m$ of $bt^m$ reduces to solving

$$
Du + ma u = b, \qquad u \in K.
$$

This equation involves only the lower field. For $K=\mathbb Q(x)$ and $t=\exp(x^2)$, the mode $m=1$ has $a=2x$. When $b=2x$, take $u=1$. When $b=1$, a finite pole of $u$ would give $Du$ a pole of higher order than $2xu$. Hence a rational solution would be polynomial, but the highest term of $2xu$ cannot cancel for any nonzero polynomial $u$. This excludes a rational coefficient. An elementary obstruction also requires the solver to establish that the coefficient equation is necessary in the admitted field.

The [decision types](../src/rules/calculus/integration_result.rs) distinguish rational hyperexponentials, independent towers, algebraic differentials and other scopes. In an algebraic layer, the choice of branch and the relations among generators affect the field. For example, replacing $\sqrt{x+2}$ by $\sqrt{(x+2)^2}$ can destroy a quadratic extension. See [algebraic integration](ALGEBRAIC_INTEGRATION.md) for the residue and divisor checks on Kummer covers.

## Replay a decision

1. Pass the integrand and variable separately to `Session::analyze_elementary_integral`. Use `Session::analyze_integral` when registered special functions are acceptable.
2. For `ProvenObstruction`, keep the reported `scope` and `certificate`. Call `Session::check_integration_obstruction` with the original integrand, variable, configuration and certificate. Accept the negative conclusion only in that scope and only if replay succeeds.
3. For `Unknown`, retain the reason. Cancellation, unsupported field relations or an incomplete search leave the question open.

The [tower regression tests](../tests/risch_tower.rs) replay the certificate for `exp(x^2)` and reject it for `x`. They also check a partial reduction by evaluating $Dg+r$ against the input.
