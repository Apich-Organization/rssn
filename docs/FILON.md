# A reusable Filon–Legendre transform

[中文](FILON.zh.md)

`rssn::kernels::oscillatory::filon::FilonPlan` approximates the finite Fourier transform
$F(\omega)=\int_a^b f(x)\exp(i\omega x)\,dx$
of a complex, piecewise smooth amplitude. Frequencies are real angular frequencies and may be nonuniform, repeated or negative. A plan stores amplitude coefficients and no callback. Subsequent queries do not resample the amplitude.

## Example

The two segments below have different limits at the origin. Segment indices increase with the coordinate even when integration limits are reversed.

```rust
use num_complex::Complex64;
use rssn::kernels::oscillatory::filon::{FilonOptions, FilonPlan};

fn main() -> Result<(), String> {
    let plan = FilonPlan::piecewise(
        &|segment, x| {
            let scale = if segment == 0 { 1.0 } else { 2.0 };
            Complex64::new(scale * (1.0 - x * x), x)
        },
        [-1.0, 1.0],
        &[0.0],
        FilonOptions { abs_tol: 1e-10, ..FilonOptions::default() },
    )?;
    let spectrum = plan.evaluate_many(&[0.0, 3.2, -8.7, 1e7])?;
    let report = plan.report();
    assert!((spectrum[0].re - 2.0).abs() < 1e-10);
    assert!(report.estimated_error <= 1e-10);
    Ok(())
}
```

For continuous amplitudes use `FilonPlan::new(&f, [a,b], options)`. For a high-frequency sweep, setting `min_frequency` to the smallest requested absolute frequency can reduce preparation work. Both `evaluate` and `evaluate_many` reject out-of-band queries. The default band includes zero.

## One refinement decision for an entire band

Map each panel to $x=c+ht$ with $h>0$ and $t\in[-1,1]$. Let $p_m,p_n$ be Legendre–Gauss–Lobatto interpolants of degrees $m$ and $n=2m+1$. The two grids use the same endpoint data. Subtract the endpoint line before projecting onto Legendre modes, using the discrete squared norm $2/n$ for the top mode and $2/(2k+1)$ for lower modes. Recover the first two coefficients from the exact endpoint constraints. The retained approximation is $p_n$.

Write $R=p_n-p_m$, $u=|\omega|h$, and define

$$
D(q)=\left(\sum_k\frac{|q_k|^2}{2k+1}\right)^{1/2},
\qquad
B(q)=\frac{|q(-1)|+|q(1)|}{2},
$$

where $q_k$ are Legendre coefficients. Orthogonality gives $\int_{-1}^1|q|\,dt\le 2D(q)$. Since $R(\pm1)=0$, integrating by parts zero, one and two times gives

$$
\left|h\int_{-1}^1 R(t)e^{i\omega(c+ht)}\,dt\right|
\le 2h\min\left(D(R),\frac{D(R')}{u},
\frac{B(R')+D(R'')}{u^2}\right).
$$

At zero only the first term applies. The right side decreases or stays constant as $|\omega|$ increases, so the bottom of the band controls all queries. With $s$ the largest sampled absolute real or imaginary component, the implementation adds a roundoff estimate $2hs\,8(n+1)\epsilon\min(1,n^2/u)$ with the limiting value at zero. A logarithmic priority orders contributions even below the subnormal range. The largest estimated contribution is bisected first. A fresh leaf sum confirms convergence. The absolute target applies to the sum of panel indicators. Each returned `Oscillatory.error` uses that query's frequency.

**The inequality bounds the difference of the two polynomial transforms in exact arithmetic.** The inference to the unknown amplitude is heuristic. Both grids can miss a localized feature or share an alias. Supply known transitions as breakpoints. The amplitude must have finite one-sided endpoint limits. Neither the indicator nor a successful return certifies relative accuracy near Fourier zeros.

## Moment evaluation and endpoint cancellation

Let $z=\omega h$. For $|z|<n$ the moment of $P_k$ on $[-1,1]$ is $2i^k j_k(z)$ with spherical Bessel function $j_k$. The zero-frequency case is exact at the moment level. For positive argument $v=|z|$, the ratio recurrence

$$
r_k=\frac{j_k(v)}{j_{k-1}(v)}=\frac{v}{2k+1-vr_{k+1}}
$$

runs backward above $\lfloor v\rfloor$. Below that index a downward recurrence is normalized at the larger of $|j_0|,|j_1|$. Multiplying by the stored ratios reconstructs the recessive tail. Sign parity handles negative $z$.

For $|z|\ge n$ integrate by parts once. At adjacent oscillatory panels, combine $f(x^-)-f(x^+)$ **before** multiplying by $e^{i\omega x}/(i\omega)$. This eliminates spurious interior $1/\omega$ terms exactly at continuous joins. Evaluate the remaining derivative integral with scaled moments $M_k=z e^{i\omega c}i^k j_k(z)$ initialized from the physical endpoint phases $E_-,E_+$,

$$
M_0=\frac{E_+-E_-}{2i},\quad
M_1=i\left(\frac{M_0}{z}-\frac{E_++E_-}{2}\right),\quad
M_{k+1}=M_{k-1}+i\frac{2k+1}{z}M_k.
$$

The residual contribution is $2i\sum_k(p_n')_k M_k/(\omega z)$. Endpoint phases use the rounded product and its fused multiply-add residual separately. An overflowing phase product, collapsed grid, nonfinite sample or estimate, exhausted panel budget or cancellation returns an error.

The half-width stays factored when scaling the angular frequency, restoring small-frequency moments and estimating the error. This preserves an odd number of subnormal width units even when $h$ alone would round. Physical sample coordinates still have finite precision. The plan rejects coincident nodes, and cannot resolve variation below the spacing of representable coordinates.

Individual panel contributions can lie outside the binary64 range while their sum fits. Each real and imaginary component and each error total usually uses double-double summation. A subnormal or potentially overflowing contribution switches that component to an integer accumulator with 4,608 fractional bits. The switch imports both parts of the existing sum, applies the original scale factors to the new contribution and postpones conversion back to binary64 until the total is needed. The fixed-point division error is below $2^{-4608}$ per contribution. The original interpolation, moments and phases remain floating-point approximations. A nonzero final component that would round to zero, or a component that overflows, produces an error. Positive uncertainty below the reporting range is reported as the smallest positive binary64 value.

For $P$ retained panels, preparation takes $O(Pn^2+P\log P)$ arithmetic and $O(Pn+n^2)$ memory. Each frequency takes $O(Pn)$ arithmetic and $O(n)$ scratch. The ordered parallel map preserves input order and propagates the active cancellation scope. There is no frequency-by-sample matrix.
