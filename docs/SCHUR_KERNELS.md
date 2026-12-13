# Schur kernels and numerical safeguards

[中文](SCHUR_KERNELS.zh.md)

## Complex QR and trailing-window deflation

The return order of `kernels::eigs_ext::complex_schur` is `(T,Q)`, with
`A = Q T Qᴴ`. The reduction preserves the unitary basis used by Krylov–Schur
and Jacobi–Davidson. An already Hessenberg column requires no reflector.
Reflectors and complex Givens rotations normalize local components before
computing norms. Extreme inputs may also require binary scaling. The solver
rejects initial scaling that would lose information on a round trip.

For the trailing matrix `[[a,b],[c,d]]` put δ = (a−d)/2. The shift nearest
to d is evaluated as

```text
μ = d − bc / (δ ± sqrt(δ² + bc))
```

The sign maximizes the modulus of the denominator. The implementation uses
the phases of b and c and the geometric mean √|b| √|c|, avoiding a direct
product of large entries. Implicit QR introduces the shift in the first
rotation only. Every step applies `H ← G H Gᴴ` and `Q ← Q Gᴴ`. Rotations of
rows above a split and of Q can wait until the bulge chase finishes. These
row updates run independently with a fixed rotation order.

A split must pass a local relative subdiagonal test and a second
Ahues–Tisseur test involving the opposite off-diagonal. For example, the
two eigenvalues of `[[1, 1e200], [1e-200, 1]]` are 0 and 2 in exact
arithmetic. Dropping the lower entry based only on the diagonal scale
would return two copies of 1.

Starting after four unsuccessful sweeps on a block of at least 32 rows,
the algorithm periodically tries an auxiliary Schur reduction of a trailing
16-row window W. For `W = U T Uᴴ` and incoming subdiagonal σ the coupling
becomes `σ Uᴴ e₁`. A candidate j has leakage `|σ| |U[0,j]|`. For diagonal
magnitude s and guard g bounding s, the column above the diagonal within
T, and incoming upper-strip row sums, the acceptance threshold is
`ε s (s/g)` for g > 0. Zero leakage always qualifies. Remaining eigenvalues
are moved forward by adjacent unitary swaps. A reverse Givens chase
compresses the surviving spike and reflectors restore Hessenberg form.
Both external strips and Q receive the window transformation, including
columns previously deflated. A failed auxiliary solve leaves the iterate
untouched and the global QR steps continue. The main solver returns
`None` on invalid input, cancellation, non-finite arithmetic or exhaustion
of its sweep budget.

## Krylov–Schur output

For `A V = V B + β v eₘᵀ`, `B = Q T Qᴴ`, and a normalized triangular
eigenvector y, the projected residual estimate is `|β| |eₘᵀ Q y|`.
Back substitution keeps the known suffix bounded by scaling it whenever
the next quotient exceeds one in modulus. A zero scaled pivot receives
an ε perturbation at the row scale. Defective eigenvalues may still
produce dependent eigenvectors.

Forming `V (Q y)` costs O(m i + n m) for i nonzero candidate coordinates.
Each output strip accumulates in basis order. The solver checks
`||A x − λ x||₂` on the normalized, phase-adjusted vector before returning,
even for a full-dimensional subspace. Each verification attempt costs one
extra complex action per requested vector, included in `matvecs`. A complex
action calls the real operator once or twice. Convergence requires each
reported residual to be at most `tol × max(|λ|, 1e−12 M)`, where M is the
largest observed norm of an Arnoldi operator application. Failure at the
dimension or restart limit returns the measured residuals and
`converged = false`.

## Real Sylvester and Lyapunov solves

`kernels::schur::SylvesterPlan` uses real Schur reductions to obtain
`R Y + Y S = F`. Consecutive diagonal blocks are grouped into tiles of
at most 32 rows or columns, never splitting a real 2×2 block. A tile
depends on solved tiles below it and to its left. With tile rows counted
from the bottom and columns from the left, the rank i+j increases along
every dependency. Thus a p×q grid has p+q−1 waves and up to min(p,q)
independent solves per wave.

Workers read the same matrix and accumulate each tile's right-hand side
with contiguous row updates. The coordinator commits a successful wave
in column order. The transformed right-hand side doubles as solution
storage. Tile outputs require at most `32² min(p,q)` additional scalars
during substitution. A cancelled solve leaves the reusable plan unchanged.

For local blocks of size h and w, column-wise vectorization gives

```text
(I_w ⊗ R_ii + S_jjᵀ ⊗ I_h) vec(Y_ij) = vec(F_updated).
```

The largest system has order four. Complete pivoting tracks both
permutations. One residual correction reuses the factors and is accepted
only if a double-double evaluation of the local residual shows a strict
decrease in its infinity norm. An unrepresentable correction or residual
cannot establish improvement. A zero pivot produces `DenseError::Singular`.
A small residual does not guarantee forward accuracy for nearly overlapping
spectra of A and −B. Binary scaling protects local arithmetic, while
overflow in a basis change or a panel update can still cause
`DenseError::NonFinite`.
