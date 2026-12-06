# Finite joint measures

This interface describes a joint law with finitely many exact rational labels and a real observation coordinate in a bounded rational interval. Each label contributes a finite sum of scalar fibers. A fiber may use Lebesgue measure, integer counting measure, or finitely many rational atoms. Constant, finite, nonnegative weights and Boolean combinations of affine real comparisons can be composed around a fiber. Repeated labels add. Bounds in the source constructors are inclusive. Strict restrictions on the fibers can exclude boundary points.

## Aevia

A measure builder is the same `Real -> Real` function accepted by `measure_integral`. Supply a vector of pairs `(label, builder)` and a two-argument integrand whose first argument is the label.

```aevia
let plain = measure_lebesgue()
let first = restrict_measure(plain, fn (y: Real) => y <= 2)
let second = restrict_measure(weight_measure(plain, fn (y: Real) => 2), fn (y: Real) => y >= 1)
fn g(label: Real, y: Real): Real = label*y
let joint = joint_measure_integral(g, [(0, first), (1, second), (0, measure_atomic(1,2)), (1, measure_atomic(1,1))], 0, 3)
let reversed = match joint with
    | Ok(request) -> swap_measure_integrals(request)
    | Err(reason) -> Err(reason)
```

`explain_interchange(request)` reports the checked theorem or the missing condition. The result retains the dimension of the integrand. The source interface constructs and reorders formal exact integrals.

## RSSN source and Session

```text
joint_label_integral(
  joint_observation_given_label(x*y, y), x,
  finite_joint_measure(0, 3,
    measure_fiber(0, t, measure_restrict(measure_lebesgue(), le(t, 2))),
    measure_fiber(1, t, measure_restrict(measure_weighted(measure_lebesgue(), 2), ge(t, 1))),
    measure_fiber(0, t, measure_atomic(measure_atom(1, 2))),
    measure_fiber(1, t, measure_atomic(measure_atom(1, 1)))))
```

Each `measure_fiber(label,t,measure)` binds its own observation variable in its measure descriptor. The two integral binders scope only their bodies. Reversing with `swap_measure_integrals` produces a `joint_observation_integral` with a `joint_label_posterior` inner integral. An inner conditional requires the matching outer marginal and common law.

`Session::explain_disintegrated_integral` returns the typed proof. Its disintegration exposes both marginal measures and both conditional kernels. `Session::check_disintegrated_integral` replays the proof on the requested orientation under the current exact context. The Aevia RSSN bridge exposes the same two operations.

## What the proof checks

The reference partition separates open intervals and atoms, including any measured atom at an endpoint. This distinction matters in the example. At the observation atom 1, the label posterior has weights 2/3 and 1/3. In the nearby open interval between 1 and 2, the weights are 1/3 and 2/3. The certificate checks both laws by recombining their marginals and kernels into the same joint measure. On null conditioning values it returns a distinguished conventional probability kernel.

Fubini requires absolute integrability on every measured joint cell. Tonelli requires nonnegative measurability on those cells. Declared measures lacking a sigma-finite premise are unresolved. Supplying sigma-finiteness alone still leaves the exact regional masses of a named measure unidentified. Arbitrary joint measures, variable densities and unbounded observation domains are outside this finite model.
