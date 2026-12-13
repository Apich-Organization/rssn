# Continuous path proofs and monodromy

[中文](HOMOTOPY_TUBES.zh.md)

The Rust module `rssn::kernels::homotopy::tube` checks continuous lifts of complex parameter polygons. It shares the input validation, Bézout ordering, seed, projective patch and homotopy of `homotopy_solve`. The usual Cauchy endgame still estimates singular endpoints. Its optional node checks do not establish connections between nodes. The tube interface proves those connections on the supplied polygon.

| Goal | Generate | Check |
| --- | --- | --- |
| Lift one start along a polygon | `certify_path` | `replay_path` |
| Lift selected starts independently | `certify_paths` | `replay_path` per success |
| First return of one branch around a square | `certify_cycle` | `replay_cycle` |
| Monodromy permutation of the whole fiber on a loop | `certify_permutation` | `replay_permutation` |

The first parameter is implicitly zero. Include the last vertex, even when it is zero. `TubeEndpoint::affine()` divides by the interval for the leading coordinate. Failure to separate it from zero leaves the projective enclosure intact. A tube can pass through an affine point at infinity if the chosen patch remains valid and the homogeneous Jacobian stays nonsingular.

## Example

For the target $x^2=0$, the affine branches satisfy $x^2=\gamma(1-t)/(\gamma(1-t)+t)$. A loop around the simple numerator zero at one exchanges the two branches if it excludes the denominator zero and the approach is regular. The following requests a certificate for one counterclockwise square with a real approach and return. Replay establishes the permutation before the example reads its cycles.

```rust
use num_complex::Complex64 as C;
use rssn::kernels::homotopy::tube::{
    MonodromyError, certify_permutation, replay_permutation,
};
use rssn::kernels::rootfind::PolyTerm;

fn square_orbits() -> Result<Vec<Vec<usize>>, MonodromyError> {
    let system = vec![vec![PolyTerm { coef: 1.0, exps: vec![2] }]];
    let r = 0.0625;
    let left = 1.0 - r;
    let right = 1.0 + r;
    let vertices = [
        C::new(left, 0.0), C::new(left, -r), C::new(right, -r),
        C::new(right, r), C::new(left, r), C::new(left, 0.0), C::ZERO,
    ];
    let proof = certify_permutation(&system, 0x9e37, &vertices, 8192)?;
    replay_permutation(&system, 0x9e37, &vertices, &proof)?;
    proof.cycles()
}
```

## Mathematical contract

Let $F_i$ be the homogeneous target equations of degrees $d_i$. All input coefficients, including the generated patch $a$ and $\gamma$, denote exact binary64 numbers. The program encloses their products with the parameter by outward rounding.

$$
H_i(X,t)=\gamma(1-t)(X_{i+1}^{d_i}-X_0^{d_i})+tF_i(X),
\qquad H_n(X,t)=a\cdot X-1.
$$

The digits of the start index in bases $d_i$ choose roots of unity for $X_{i+1}/X_0$. To enclose these roots the checker reduces each angle to the nearest quadrant, evaluates interval Taylor polynomials through degree 21 and adds a remainder of $10^{-21}$, larger than $1/22!$ for the reduced arguments of absolute value below one. It normalizes by the interval patch value.

Each step covers a closed fraction interval of an original polygon edge. The checker interpolates edge parameters with outward rounding. It uses $u\in[-1,1]$ and a quadratic center $P(u)$ interpolating the supplied left, middle and right samples. For each coordinate $j$ the offset square $E_j$ has half-width $r_j>0$. With $E=\prod_j E_j$, a floating-point approximate inverse $Y$ and interval Jacobian $J$, the proof requires

$$
-YH(P(u),t(u)) + (I-YJ(P([-1,1])+E,t([-1,1])))E
\subset \operatorname{int} E.
$$

The residual is evaluated as $a+bu+cu^2+u^3R$, retaining interval coefficients and an interval tail through the multiplication by $Y$. This preserves cancellation of the low-order terms. The matrix part acts on independent centered squares. Strict inclusion bounds the induced norm of $I-YH_X$ below one in the real componentwise maximum norm scaled by $r_j$. Thus $YH_X$ and both square factors are nonsingular. The fixed-point map $X\mapsto X-YH(X,t)$ is a uniform contraction into each moving slice. There is one simple zero per slice, varying continuously with the parameter.

The right endpoint enclosure is contracted by intersecting with Krawczyk images. Each Jacobian covers the convex hull of the fixed center and the current enclosure, even when the latter no longer contains that center. The entire contracted enclosure must lie inside the next uniqueness slice. Adjacent steps therefore lift the same root. After validating the shape and order of all fractions, each worker checks one slab and its outgoing link independently.

## Return tests and limits

A single-branch square starts at the midpoint of the left side with horizontal bounds $\mathrm{fl}(1\pm r)$ and vertical bounds $\pm r$. Every earlier traversal must end in a box disjoint from the initial base enclosure. The final box must fit inside the initial uniqueness slice. This proves first return for this polygon. Other critical values can lie inside the loop, so the period alone cannot identify the multiplicity at one.

A full permutation uses one lift per start in parallel. Phase estimates propose mixed-radix target labels. For each image the checker proves that both roots share one uniqueness slice at zero and checks bijectivity. The links cost $O(Dn)$ for $D$ starts in $n$ variables. Cycle decomposition takes $O(D)$. Keeping all $S$ accepted steps takes $O(Sn)$ space, in addition to the system and dense $O(n^2)$ workspace per active worker. For a large fiber use selected starts to bound memory.

The budget counts all attempted steps per path, including rejected proposals. A patch pole, singularity, rounding limits or exhausted budget can prevent certification. The APIs return explicit errors in those cases. A failed proof gives no evidence that the branch does not exist. Replay regenerates the floating-point patch and gamma from the seed. For reproducible evidence use the same generator and arithmetic environment.

## Several loops and the group they generate

Use `tube::action::LoopFamily::new(&system, seed)` to fix the start labels. For each closed polygon, call `family.insert(&vertices, &proof)`. The verifier replays the paths and the endpoint bijection before storing any generator. Each proof may then be released. After `let action = family.decompose()?`, inspect `action.orbits()`, `action.blocks()` and `action.kernel_order()`. Calling `action.group(limit)?` constructs a stabilizer chain if the number of moved oriented block labels is at most `limit`. Its `order()` is exact and `contains(&images)` expects zero-based `u32` images on the original fiber.

Let $G$ be the group generated by these particular loops. For $p=2,3$, a generator with precisely one cycle of length $p$ and every other cycle length coprime to $p$ has a power acting only on that cycle. Take the least common multiple of the other lengths. No large exponent has to be formed. Take the supports of all such cycles and close their connectivity under conjugation by the generators.

The algorithm propagates only successful union edges. If an edge is redundant, a path already joins its endpoints and the image of that path will join their images. When the queue drains, the partition is forward invariant under every generator, hence also invariant under inverses by finiteness. There are at most $D-1$ successful edges for $D$ starts. With $k$ generators the closure takes $O(kD\,\alpha(D))$ union–find work, without enumerating the orbit of every edge.

On each resulting block the isolated cycles and their conjugates generate a full alternating or symmetric factor. To see this, attach overlapping supports one at a time. Two triples meeting in one point generate alternating permutations on their union by conjugating one triple by the other. When two points overlap, conjugation and taking inverses supply all triples with the new point. A transposition joined to a connected support gives all transpositions there by conjugation. The presence of a transposition propagates to every block in its orbit. Disjoint supports act independently.

Let $K$ be this normal product. For an alternating block, attach two orientations, related by an odd permutation. Transport them according to the sign of the bijection between the increasing source and target orders. A symmetric block requires only one label. A permutation in the kernel of this action fixes each block and is even on every alternating block, so it lies in $K$. Conversely $K$ fixes every label. Thus $|G|=|K|\,|G/K|$, and membership requires both a valid block transport and membership of its projection. For instance, two independent 3-cycles and a simultaneous flip of both triples generate a group of order 18. An isolated flip is forbidden even though it preserves both blocks.

The quotient can retain the original degree, and its Schreier–Sims chain can require cubic storage. A degree-limit error leaves the orbits and normal factors available. The resulting order concerns only the verified loops. It does not establish that the family generates every possible continuation or determines the arithmetic Galois group.
