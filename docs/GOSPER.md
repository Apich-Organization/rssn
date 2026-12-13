# Exact Gosper summation and obstruction witnesses

[中文](GOSPER.zh.md)

The Rust entry point `rules::calculus::gosper_certify_ratio(num, den)`
takes two rational coefficient vectors in ascending order. It decides
whether a nonzero hypergeometric term with ratio
`t(k+1)/t(k) = num(k)/den(k)` has a hypergeometric antidifference over
`Q(k)`, subject to available polynomial workspace.

| Result | Meaning |
| --- | --- |
| `Ok(GosperIdentity { a, b, c, x })` | `T(k) = b(k-1) x(k) t(k) / c(k)` satisfies `T(k+1)-T(k)=t(k)` as a formal identity. |
| `Ok(GosperObstruction { .. })` | The normalized equation has a negative degree bound or an exact separating functional. This excludes the requested hypergeometric form over this field. |
| `Err(message)` | Invalid input, cancellation, a resource limit or a failed internal check left the question undecided. |

A caller replaying a certificate from another source must also bind its
triple to the intended input via `num b c = den a c(k+1)`. The producer
checks this equation. The standalone `verify()` method checks the
mathematical statement encoded by the certificate, whose fields do not
include the original input. For finite sums one must separately check poles,
endpoint values and any specializations of symbolic parameters.

## Integral shifts

For a degree-`d` monic irreducible factor `f`, set
`s = floor([k^(d-1)] f / d)`. The pair `(f(k-s), s)` gives a unique orbit
and integer position, including for negative rational coefficients.
A denominator factor at position `v` can cancel a numerator factor at
`u` in the same orbit precisely when `v <= u`. Scan numerator positions in
ascending order, push newly eligible denominator positions on a stack and
consume the nearest available one. A remaining unmatched numerator cannot
have an eligible denominator. Multiplicities are retained.

A match with shift `h = u-v` and numerator factor `g` contributes
`prod_{i=1}^h g(k-i)` to `c`. Balanced multiplication expands this
product. A short ordered GCD scan precedes orbit matching. If certified
factorization is unavailable, the code interpolates the shift resultant
on its full degree grid using deterministic parallel samples. Exact interval
Horner bounds discard impossible integer intervals up to the Cauchy bound.
Singleton intervals decide even repeated roots. This fallback may be much
more expensive than orbit matching.

## Banded solve and dual replay

Put `r(k)=b(k-1)`, `Lx=a(k)x(k+1)-r(k)x(k)` and
`E_i=k(k-1)...(k-i+1)`. Then

```text
L E_0 = a-r
L E_i = [(k+1)(a-r) + i r] E_{i-1}       (i > 0)
```

With `m=max(deg a,deg r)`, a column occupies at most `m+2` consecutive
slots. If the leading terms cancel, the pivot at degree `m+i-1` is
`i lc(r) + [k^(m-1)](a-r)`, so at most one column is exceptional. In the
constant equal case the zero column represents an additive constant.
The descending solve keeps each coefficient affine in the exceptional
unknown. Final residuals `u + z v` either determine a common `z`, vanish,
or admit a separating functional supported on one or two rows. Replaying
the transposed elimination lifts that functional to the original system.
The proof of impossibility must cover the largest degree, even when a
lower trial already failed.

The rational solver stores `O(d+m+1)` coefficient slots for candidate
degree `d`, excluding polynomial arithmetic scratch and integer bit sizes.
Large basis conversions split at a lattice product, using quotient and
remainder for the forward conversion and multiplication for the reverse.
Dual coordinates `w_i` become monomial moments via the series

```text
sum_i w_i z^i / prod_{j=1}^i (1-jz).
```

Binary splitting computes its rational numerator and denominator. Replay
uses monomial columns independently. For long vectors it correlates the
witness with `a` and `r`, then applies a Pascal transform to the first
correlation using `sum_i u_i z^i/(1-z)^(i+1)`. Both pairings must agree at
every degree and the witness must pair nontrivially with `c`.

## Graph behavior and limits

The `antidifference` operator checks a rational result by exact cross
multiplication after cancelling removable poles. For a formal scale
`gamma` the solver clears one additional power of the common leading
pivot per elimination step over `Q[gamma]`. Nonrational graph terms also
undergo numerical spot checks. The graph may leave a request unresolved.

For `t(k)=1/(k(k+100))`, the ratio requires shift 99. A solution is
`-sum_{j=0}^99 1/(100(k+j))`. In contrast `t(k)=1/k` gives
`a=r=k`, `c=1`, degree bound zero and the separating vector `(1,0)`.

Shifts and exceptional degrees stay arbitrary precision until expansion.
The standard `Limits::default().terms` budget applies to the cofactor,
interpolation grid, solver rows and the estimated rectangular workspace
of the formal-scale branch. This counts coefficient slots, with no bound
on their individual bit sizes. `exact_degree_bound` alone cannot distinguish
a negative bound from one outside `usize`. Use the certificate API for
that distinction.
