//! Linear algebra and vector calculus.
//!
//! A vector is `list(a, b, ...)`; a matrix is a list of rows,
//! `list(list(a, b), list(c, d))`. Matrix products are their own operator,
//! `matmul`, because `*` is commutative.
//!
//! Exact matrices (every entry a rational number) are handled with exact
//! rational arithmetic; symbolic matrices with terms, simplifying and
//! zero-testing pivots through the engine. Numeric decompositions that have
//! no exact counterpart (singular values, eigenvectors of symmetric float
//! matrices) use the numeric kernels.
//!
//! | operator | value |
//! |---|---|
//! | `matmul(A, B)`, `madd(A, B)`, `smul(c, A)`, `transpose(A)`, `identity(n)`, `zeros(m, n)` | matrix arithmetic |
//! | `dims(A)` | `list(rows, columns)` |
//! | `det(A)`, `trace(A)`, `rank(A)`, `inverse(A)`, `rref(A)`, `nullspace(A)` | the usual |
//! | `linsolve(A, b)` | the solution of `A x = b` (`list()` if inconsistent; free unknowns become parameters `t1, t2, ...`) |
//! | `charpoly(A, l)`, `eigenvals(A)`, `eigenvects(A)` | characteristic polynomial; eigenvalues (with multiplicity); `list(list(value, multiplicity, list(basis...)), ...)` |
//! | `lu(A)`, `qr(A)`, `svd(A)` | `list(P, L, U)` with `P A = L U`; `list(Q, R)`; `list(U, S, V)` (numeric for float entries, exact otherwise) |
//! | `dot`, `cross`, `norm`, `normalize`, `angle`, `project`, `outer` | vector operations |
//! | `grad(f, vars)`, `div(F, vars)`, `curl(F, vars)`, `laplacian(f, vars)`, `jacobian(F, vars)`, `hessian(f, vars)`, `directional(f, vars, v)` | vector calculus |
//! | `kron`, `diag`, `vandermonde`, `hilbert`, `companion`, `adjugate`, `cofactors`, `colspace`, `rowspace`, `left_nullspace`, `pinv`, `lstsq`, `minpoly`, `matpoly`, `cayley_hamilton`, `jordan`, `jordan_blocks`, `matfun`, `matexp`, `mpow`, `matsqrt`, `spectral`, `ldl`, `cholesky`, `orthogonalize`, `orthonormalize`, `smith`, `invariant_factors`, `hermite_form`, `is_symmetric`, `is_orthogonal`, `is_positive_definite` | exact matrix functions and factorisations, documented in the table below |
//! | `line_integral(f, curve, t, a, b)`, `line_integral_vec(F, curve, t, a, b)`, `surface_integral(f, surface, u, v, ua, ub, va, vb)`, `volume_integral(f, vars, bounds)` | integrals over parametrised curves, surfaces and boxes, reduced to definite integrals |

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

use crate::graph::Arity;
use crate::graph::Cx;
use crate::graph::Graph;
use crate::graph::Kernel;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::OpDescriptor;
use crate::graph::OpFlags;
use crate::graph::OpId;
use crate::graph::Outcome;
use crate::graph::RuleError;
use crate::graph::RuleSet;
use crate::graph::Tier;
use crate::graph::dim::DimCtx;
use crate::graph::dim::DimError;
use crate::graph::dim::DimRule;
use crate::graph::dim::DimTerm;
use crate::graph::op::core;
use crate::graph::rule::Installer;
use crate::kernels::matrix::FaerDecompositionResult;
use crate::kernels::matrix::FaerDecompositionType;
use crate::kernels::matrix::Matrix;
use crate::kernels::par;
use crate::kernels::qlinalg;
use crate::rules::poly::best;
use crate::rules::poly::repr::Gens;
use crate::rules::poly::repr::Limits;
use crate::rules::poly::repr::Poly;
use crate::rules::poly::repr::from_term;
use crate::rules::poly::repr::to_term;

use super::calculus::calculus;
use super::calculus::derivative;
use super::solve::solve;
use super::solve::solve_for;

/// The linear algebra rule set.
#[must_use]
pub fn linalg() -> RuleSet {
    RuleSet::new("linalg", install)
        .needs(calculus())
        .needs(super::complex::complex())
        .needs(solve())
}

/// Which operation a [`LinalgKernel`] performs.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
enum Request {
    Matmul,
    Madd,
    Smul,
    Transpose,
    Identity,
    Zeros,
    Dims,
    Det,
    Trace,
    Rank,
    Inverse,
    Rref,
    Nullspace,
    Linsolve,
    Charpoly,
    Eigenvals,
    Eigenvects,
    Lu,
    Qr,
    Svd,
    Dot,
    Cross,
    Norm,
    Normalize,
    Angle,
    Project,
    Outer,
    Grad,
    Div,
    Curl,
    Laplacian,
    Jacobian,
    Hessian,
    Directional,
    LineIntegral,
    LineIntegralVec,
    SurfaceIntegral,
    VolumeIntegral,
}

/// The dimension signature of a linear-algebra request.
///
/// Matrix and vector arguments have the dimension of their entries (the
/// `List` rule unifies the leaves), so `matmul`/`dot`/`kron` multiply while
/// `madd` adds. `det` is `entry^n`, `inverse` is `1/entry`, `linsolve` is
/// `rhs / matrix`, and the vector-calculus requests differentiate with
/// respect to their variable argument.
fn request_rule(request: Request) -> DimRule {
    match request {
        | Request::Matmul | Request::Smul | Request::Dot | Request::Cross | Request::Outer => {
            DimRule::Product
        },
        | Request::Madd => DimRule::Sum,
        | Request::Transpose | Request::Trace | Request::Norm | Request::Project => {
            DimRule::Same(0)
        },
        // The reduced row echelon form divides each pivot row by its pivot
        // and the null-space basis normalises a free variable to 1: both are
        // ratios of entries, hence dimensionless.
        | Request::Rref | Request::Nullspace => DimRule::Custom(dimensionless_result),
        // Eigenvalues are entries of the matrix, so they keep its entry
        // dimension (a matrix is a homogeneous list).
        | Request::Identity | Request::Zeros | Request::Eigenvals => DimRule::List,
        // Structured decompositions mix dimensionless structural data with
        // dimensionful parts: `lu` is `[P, L, U]` (P, L dimensionless; U
        // entry), `qr` is `[Q, R]` (Q dimensionless; R entry), `svd` is
        // `[U, S, V]` (U, V dimensionless; singular values S entry), and an
        // eigenvector triple is `[eigenvalue, multiplicity, basis]`
        // (eigenvalue entry; multiplicity and the normalised basis
        // dimensionless). A tuple has no single scalar dimension, so it is
        // typed as a container (`Container`, reported `non-metric`) rather
        // than diagnosed as a mixed scalar list; it stays compatible with
        // the dimension of the reduced literal.
        | Request::Eigenvects | Request::Lu | Request::Qr | Request::Svd => DimRule::Container,
        | Request::Dims | Request::Rank | Request::Normalize => {
            DimRule::Custom(dimensionless_result)
        },
        | Request::Det => DimRule::Custom(det_dimension),
        | Request::Inverse => DimRule::Inverse,
        | Request::Linsolve => DimRule::Custom(quotient_dimension),
        | Request::Charpoly => DimRule::NonMetric,
        | Request::Angle => DimRule::Angle,
        | Request::Grad
        | Request::Div
        | Request::Curl
        | Request::Jacobian
        | Request::Directional => DimRule::Diff { f: 0, x: 1 },
        | Request::Laplacian | Request::Hessian => DimRule::DiffN { f: 0, x: 1, n: 2 },
        | Request::LineIntegral | Request::LineIntegralVec => DimRule::Integral { f: 0, x: 2 },
        | Request::SurfaceIntegral => DimRule::Custom(surface_integral_dimension),
        | Request::VolumeIntegral => DimRule::Custom(volume_integral_dimension),
    }
}

/// `dims`, `rank` and `normalize` are pure numbers or directions: the
/// result is dimensionless whatever the entries are.
#[allow(
    clippy::missing_const_for_fn,
    clippy::unnecessary_wraps,
    reason = "intentional lint suppression"
)]
fn dimensionless_result(
    _ctx: &DimCtx<'_>,
    _args: &[DimTerm],
) -> Result<DimTerm, DimError> {
    Ok(DimTerm::dimensionless())
}

/// `det(A)` for an `n x n` matrix is `entry^n`; an unknown shape (a symbolic
/// matrix argument) falls back to `entry`.
#[allow(clippy::unnecessary_wraps, reason = "intentional lint suppression")]
fn det_dimension(
    ctx: &DimCtx<'_>,
    args: &[DimTerm],
) -> Result<DimTerm, DimError> {
    let Some(entry) = args.first() else {
        return Ok(ctx.any());
    };
    let order = matrix_order(ctx).unwrap_or(1);
    Ok(entry.pow(&BigRational::from_integer(BigInt::from(order))))
}

/// `linsolve(A, b)` is `b / A`, not `A / b`: `Quotient` would be backwards.
#[allow(clippy::unnecessary_wraps, reason = "intentional lint suppression")]
fn quotient_dimension(
    _ctx: &DimCtx<'_>,
    args: &[DimTerm],
) -> Result<DimTerm, DimError> {
    Ok(match (args.first(), args.get(1)) {
        | (Some(matrix), Some(rhs)) => rhs.mul(&matrix.inverse()),
        | _ => DimTerm::dimensionless(),
    })
}

#[allow(clippy::unnecessary_wraps, reason = "intentional lint suppression")]
fn surface_integral_dimension(
    _ctx: &DimCtx<'_>,
    args: &[DimTerm],
) -> Result<DimTerm, DimError> {
    let field = args.first().cloned().unwrap_or_else(DimTerm::dimensionless);
    let first = args.get(2).cloned().unwrap_or_else(DimTerm::dimensionless);
    let second = args.get(3).cloned().unwrap_or_else(DimTerm::dimensionless);
    Ok(field.mul(&first).mul(&second))
}

#[allow(clippy::unnecessary_wraps, reason = "intentional lint suppression")]
fn volume_integral_dimension(
    _ctx: &DimCtx<'_>,
    args: &[DimTerm],
) -> Result<DimTerm, DimError> {
    let field = args.first().cloned().unwrap_or_else(DimTerm::dimensionless);
    let volume = args
        .get(1)
        .map_or_else(DimTerm::dimensionless, |variables| {
            variables.pow(&BigRational::from_integer(BigInt::from(3)))
        });
    Ok(field.mul(&volume))
}

/// The order of the literal matrix argument of a `det`, when it is one.
fn matrix_order(ctx: &DimCtx<'_>) -> Option<usize> {
    matrix_order_at(ctx, 0)
}

/// The order of the literal matrix in child `index`, when it is one.
fn matrix_order_at(
    ctx: &DimCtx<'_>,
    index: usize,
) -> Option<usize> {
    let matrix = ctx.graph.children(ctx.node).get(index).copied()?;
    if ctx.graph.op(matrix) != core::LIST {
        return None;
    }
    let rows = ctx.graph.children(matrix);
    let first_row = rows.first().copied()?;
    (ctx.graph.op(first_row) == core::LIST).then_some(rows.len())
}

/// `adj(A)` and `cof(A)` have entries `entry^(n - 1)` for an `n x n` matrix:
/// every cofactor is the determinant of an `(n - 1) x (n - 1)` minor. An
/// unknown shape falls back to `entry`, as [`det_dimension`] does.
#[allow(clippy::unnecessary_wraps, reason = "intentional lint suppression")]
fn adjugate_dimension(
    ctx: &DimCtx<'_>,
    args: &[DimTerm],
) -> Result<DimTerm, DimError> {
    let Some(entry) = args.first() else {
        return Ok(ctx.any());
    };
    let exponent = matrix_order(ctx).map_or(1, |order| order.saturating_sub(1));
    Ok(entry.pow(&BigRational::from_integer(BigInt::from(exponent))))
}

/// `mpow(A, n)` has entries `entry^n`; a symbolic exponent becomes an atom of
/// the exponent field, and an unknown exponent keeps the entry dimension.
#[allow(clippy::unnecessary_wraps, reason = "intentional lint suppression")]
fn matrix_power_dimension(
    ctx: &DimCtx<'_>,
    args: &[DimTerm],
) -> Result<DimTerm, DimError> {
    let Some(entry) = args.first() else {
        return Ok(ctx.any());
    };
    let exponent = ctx
        .graph
        .children(ctx.node)
        .get(1)
        .and_then(|&node| ctx.graph.number_of(node))
        .and_then(Number::to_rational);
    Ok(exponent.map_or_else(|| entry.clone(), |power| entry.pow(&power)))
}

// `matfun(f, x, A)` is `f(A)`. Its dimension is that of `f` evaluated at a
// scalar of the entry dimension, which a rule cannot re-infer. It is only
// well defined for a dimensionless `A` and `f` (the result is then a pure
// number); a homogeneous function of a dimensionful matrix is written with
// `mpow`/`matsqrt`/`cholesky`, which do carry the degree. The rule is
// `Dimensionless`, so a dimensionful matrix is reported instead of guessed.

fn install(i: &mut Installer<'_>) -> Result<(), RuleError> {
    let table: [(&str, Arity, Request, &str); 38] = [
        (
            "matmul",
            Arity::Variadic,
            Request::Matmul,
            "`matmul(A, B, ...)`: matrix product of two or more matrices or vectors.\nAdjacent matrix dimensions must agree on each contracted axis.\nRank-three tensors are left unevaluated. Multiply their matrix slices individually.",
        ),
        (
            "madd",
            Arity::Variadic,
            Request::Madd,
            "`madd(A, B, ...)`: elementwise sum of two or more matrices or vectors.",
        ),
        (
            "smul",
            Arity::Fixed(2),
            Request::Smul,
            "`smul(c, A)`: scalar multiplication `c * A` of scalar `c` and matrix or vector `A`.",
        ),
        (
            "transpose",
            Arity::Fixed(1),
            Request::Transpose,
            "`transpose(A)`: transpose `A^T` of matrix `A`.",
        ),
        (
            "identity",
            Arity::Fixed(1),
            Request::Identity,
            "`identity(n)`: `n x n` identity matrix `I_n` (requires `n * n <= 65536`, i.e. `n <= 256`).",
        ),
        (
            "zeros",
            Arity::Fixed(2),
            Request::Zeros,
            "`zeros(m, n)`: `m x n` zero matrix (requires `m * n <= 65536` and `m, n <= 65536`).",
        ),
        (
            "dims",
            Arity::Fixed(1),
            Request::Dims,
            "`dims(A)`: dimensions `list(rows, cols)` of matrix `A`.",
        ),
        (
            "det",
            Arity::Fixed(1),
            Request::Det,
            "`det(A)`: determinant of square matrix `A`.",
        ),
        (
            "trace",
            Arity::Fixed(1),
            Request::Trace,
            "`trace(A)`: trace `sum_i A_{ii}` of square matrix `A`.",
        ),
        (
            "rank",
            Arity::Fixed(1),
            Request::Rank,
            "`rank(A)`: rank of matrix `A`.",
        ),
        (
            "inverse",
            Arity::Fixed(1),
            Request::Inverse,
            "`inverse(A)`: multiplicative inverse `A^{-1}` of square invertible matrix `A`.",
        ),
        (
            "rref",
            Arity::Fixed(1),
            Request::Rref,
            "`rref(A)`: reduced row echelon form of matrix `A`.",
        ),
        (
            "nullspace",
            Arity::Fixed(1),
            Request::Nullspace,
            "`nullspace(A)`: basis of the kernel `{x : A x = 0}` of matrix `A`.",
        ),
        (
            "linsolve",
            Arity::Fixed(2),
            Request::Linsolve,
            "`linsolve(A, b)`: solution `x` to the linear system `A x = b`.",
        ),
        (
            "charpoly",
            Arity::Fixed(2),
            Request::Charpoly,
            "`charpoly(A, lambda)`: characteristic polynomial `det(lambda*I - A)` in `lambda`.",
        ),
        (
            "eigenvals",
            Arity::Fixed(1),
            Request::Eigenvals,
            "`eigenvals(A)`: eigenvalues of square matrix `A`.",
        ),
        (
            "eigenvects",
            Arity::Fixed(1),
            Request::Eigenvects,
            "`eigenvects(A)`: eigenvalues and eigenvectors of square matrix `A`.",
        ),
        (
            "lu",
            Arity::Fixed(1),
            Request::Lu,
            "`lu(A)`: LU factorization `list(P, L, U)` with `P A = L U`.",
        ),
        (
            "qr",
            Arity::Fixed(1),
            Request::Qr,
            "`qr(A)`: QR factorization `list(Q, R)` with orthogonal `Q` and upper triangular `R`.",
        ),
        (
            "svd",
            Arity::Fixed(1),
            Request::Svd,
            "`svd(A)`: singular value decomposition `list(U, S, V)` of matrix `A`.",
        ),
        (
            "dot",
            Arity::Fixed(2),
            Request::Dot,
            "`dot(u, v)`: Euclidean dot product `sum_i u_i v_i` of vectors `u` and `v`.",
        ),
        (
            "cross",
            Arity::Fixed(2),
            Request::Cross,
            "`cross(u, v)`: 3D vector cross product `u x v`.",
        ),
        (
            "norm",
            Arity::Fixed(1),
            Request::Norm,
            "`norm(v)`: Euclidean (L2) norm `||v||_2` of vector `v`, or Frobenius norm `||A||_F` of matrix `A`.",
        ),
        (
            "normalize",
            Arity::Fixed(1),
            Request::Normalize,
            "`normalize(v)`: unit vector `v / ||v||_2` in the direction of `v`.",
        ),
        (
            "angle",
            Arity::Fixed(2),
            Request::Angle,
            "`angle(u, v)`: angle in radians between non-zero vectors `u` and `v` (undefined if either is zero).",
        ),
        (
            "project",
            Arity::Fixed(2),
            Request::Project,
            "`project(u, v)`: orthogonal projection of vector `u` onto vector `v`.",
        ),
        (
            "outer",
            Arity::Fixed(2),
            Request::Outer,
            "`outer(u, v)`: outer product matrix `u v^T` of vectors `u` and `v`.",
        ),
        (
            "grad",
            Arity::Fixed(2),
            Request::Grad,
            "`grad(f, vars)`: gradient vector `[df/dx_1, ..., df/dx_n]` of scalar expression `f`.",
        ),
        (
            "div",
            Arity::Fixed(2),
            Request::Div,
            "`div(F, vars)`: divergence `sum_i dF_i/dx_i` of vector field `F`.",
        ),
        (
            "curl",
            Arity::Fixed(2),
            Request::Curl,
            "`curl(F, vars)`: 3D curl `nabla x F` of vector field `F`.",
        ),
        (
            "laplacian",
            Arity::Fixed(2),
            Request::Laplacian,
            "`laplacian(f, vars)` sums the second partial derivatives of a scalar expression `f`.\n\nPass the variables as `list(x_1, ..., x_n)`. The operator differentiates twice with respect to each variable.\n\nFor example, `laplacian(x^2 + y^2, list(x, y))` returns `4`.",
        ),
        (
            "jacobian",
            Arity::Fixed(2),
            Request::Jacobian,
            "`jacobian(F, vars)`: Jacobian matrix `J_{ij} = dF_i/dx_j` of vector field `F`.",
        ),
        (
            "hessian",
            Arity::Fixed(2),
            Request::Hessian,
            "`hessian(f, vars)`: Hessian matrix `H_{ij} = d^2f/(dx_i dx_j)` of scalar expression `f`.",
        ),
        (
            "directional",
            Arity::Fixed(3),
            Request::Directional,
            "`directional(f, vars, v)`: directional derivative `(grad f) . v` along vector `v`.",
        ),
        (
            "line_integral",
            Arity::Fixed(5),
            Request::LineIntegral,
            "`line_integral(f, r, t, a, b)`: scalar line integral `int_a^b f(r(t)) ||r'(t)|| dt`.",
        ),
        (
            "line_integral_vec",
            Arity::Fixed(5),
            Request::LineIntegralVec,
            "`line_integral_vec(F, r, t, a, b)`: vector line integral `int_a^b F(r(t)) . r'(t) dt`.",
        ),
        (
            "surface_integral",
            Arity::Fixed(8),
            Request::SurfaceIntegral,
            "`surface_integral(f, r, u, v, u0, u1, v0, v1)`: scalar surface integral `int_{v0}^{v1} int_{u0}^{u1} f(r(u, v)) ||r_u x r_v|| du dv`.",
        ),
        (
            "volume_integral",
            Arity::Fixed(3),
            Request::VolumeIntegral,
            "`volume_integral(f, vars, bounds)`: iterated multiple integral of `f` over `vars` (outer-first: `vars[0]` is outermost, `vars[n-1]` is innermost) with `bounds = list(list(a, b), ...)`.",
        ),
    ];
    for (name, arity, request, doc) in table {
        let op = i.op(OpDescriptor::new(name, arity)
            .flags(OpFlags::HEAVY)
            .cost(100)
            .doc(doc))?;
        let varying: &'static [usize] = match request {
            | Request::Grad
            | Request::Div
            | Request::Curl
            | Request::Laplacian
            | Request::Jacobian
            | Request::Hessian
            | Request::Directional
            | Request::VolumeIntegral => &[1],
            | Request::LineIntegral | Request::LineIntegralVec => &[2],
            | Request::SurfaceIntegral => &[2, 3],
            | _ => &[],
        };
        if !varying.is_empty() {
            i.graph()
                .ops_mut()
                .set_attr(op, crate::graph::VaryingArguments(varying));
        }
        i.dim(op, request_rule(request));
        i.kernel(
            &format!("linalg/{name}"),
            Tier::Reduce,
            LinalgKernel { op, request },
        );
    }
    i.kernel("linalg/broadcast", Tier::Normalize, Broadcast);
    install_ext(i)?;
    Ok(())
}

/// Arithmetic on lists is elementwise: a sum of lists of one length is
/// the list of sums, and a product with exactly one list factor scales
/// every element. Nested lists (matrices, tensors) follow, one level per
/// application.
struct Broadcast;

impl Broadcast {
    fn as_list(
        graph: &Graph,
        node: NodeId,
    ) -> Option<NodeId> {
        graph
            .enodes(graph.find(node))
            .find(|&n| graph.op(n) == core::LIST)
    }

    fn as_sparse(
        graph: &Graph,
        node: NodeId,
    ) -> Option<NodeId> {
        let sp_op = graph.ops().lookup("sparse")?;
        graph
            .enodes(graph.find(node))
            .find(|&n| graph.op(n) == sp_op)
    }
}

impl Kernel for Broadcast {
    fn ops(&self) -> Vec<OpId> {
        vec![core::ADD, core::MUL]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let graph = &mut *cx.graph;
        let children = graph.children(node).to_vec();
        let lists: Vec<Option<NodeId>> =
            children.iter().map(|&c| Self::as_list(graph, c)).collect();
        if graph.op(node) == core::ADD {
            if let Some(lists) = lists.into_iter().collect::<Option<Vec<NodeId>>>() {
                if lists.is_empty() {
                    return Outcome::Pass;
                }
                let len = graph.children(lists[0]).len();
                if lists.iter().any(|&l| graph.children(l).len() != len) {
                    return Outcome::Pass;
                }
                let items: Vec<NodeId> = (0..len)
                    .map(|k| {
                        let terms: Vec<NodeId> =
                            lists.iter().map(|&l| graph.children(l)[k]).collect();
                        add(graph, &terms)
                    })
                    .collect();
                return Outcome::Equal(list(graph, &items));
            }
            if let Some(sparse_terms) = children
                .iter()
                .map(|&c| Self::as_sparse(graph, c))
                .collect::<Option<Vec<NodeId>>>()
                && sparse_terms.len() >= 2
            {
                return super::sparse_symbolic::broadcast(cx, node, &sparse_terms)
                    .map_or(Outcome::Pass, Outcome::Equal);
            }
            return Outcome::Pass;
        }
        let mut found = lists
            .iter()
            .enumerate()
            .filter_map(|(k, l)| l.map(|l| (k, l)));
        let (Some((at, l)), None) = (found.next(), found.next()) else {
            if lists.iter().all(Option::is_none) {
                let sparse: Vec<Option<NodeId>> = children
                    .iter()
                    .map(|&c| Self::as_sparse(graph, c))
                    .collect();
                let mut found_sp = sparse
                    .iter()
                    .enumerate()
                    .filter_map(|(k, s)| s.map(|s| (k, s)));
                if let (Some((at_sp, sp)), None) = (found_sp.next(), found_sp.next()) {
                    let others: Vec<NodeId> = children
                        .iter()
                        .enumerate()
                        .filter(|&(k, _)| k != at_sp)
                        .map(|(_, &c)| c)
                        .collect();
                    let scalar = mul(graph, &others);
                    return super::sparse_symbolic::broadcast(cx, node, &[scalar, sp])
                        .map_or(Outcome::Pass, Outcome::Equal);
                }
            }
            return Outcome::Pass;
        };
        let others: Vec<NodeId> = children
            .iter()
            .enumerate()
            .filter(|&(k, _)| k != at)
            .map(|(_, &c)| c)
            .collect();
        let items: Vec<NodeId> = graph
            .children(l)
            .to_vec()
            .into_iter()
            .map(|item| {
                let mut factors = others.clone();
                factors.push(item);
                mul(graph, &factors)
            })
            .collect();
        Outcome::Equal(list(graph, &items))
    }

    fn revisit(&self) -> bool {
        true
    }
}

// ----------------------------------------------------------------------
// Reading and writing matrices
// ----------------------------------------------------------------------

/// Entries of a vector `list(...)`, after taking the best form of each.
pub(crate) fn vector(
    graph: &mut Graph,
    node: NodeId,
) -> Option<Vec<NodeId>> {
    let best_node = best(graph, node)?;
    if graph.op(best_node) == core::LIST {
        return Some(graph.children(best_node).to_vec());
    }
    let class = graph.find(node);
    let list_node = graph.enodes(class).find(|&n| graph.op(n) == core::LIST)?;
    Some(graph.children(list_node).to_vec())
}

/// Rows of a matrix `list(list(...), ...)`; all rows must have the same
/// length and contain scalar (non-list) entries.
fn matrix(
    graph: &mut Graph,
    node: NodeId,
) -> Option<Vec<Vec<NodeId>>> {
    let rows = vector(graph, node)?;
    let mut out = Vec::with_capacity(rows.len());
    for row in rows {
        let row_entries = vector(graph, row)?;
        for &e in &row_entries {
            let entry = best(graph, e)?;
            if graph.op(entry) == core::LIST {
                return None;
            }
        }
        out.push(row_entries);
    }
    let width = out.first().map_or(0, Vec::len);
    out.iter().all(|r| r.len() == width).then_some(out)
}

/// A matrix or a vector operand.
enum Operand {
    Matrix(Vec<Vec<NodeId>>),
    Vector(Vec<NodeId>),
}

/// Reads a list of lists as a matrix and a list of scalars as a vector.
fn operand(
    graph: &mut Graph,
    node: NodeId,
) -> Option<Operand> {
    if let Some(m) = matrix(graph, node)
        && !m.is_empty()
    {
        return Some(Operand::Matrix(m));
    }
    let items = vector(graph, node)?;
    let mut scalars = Vec::with_capacity(items.len());
    for item in items {
        let item = best(graph, item)?;
        if graph.op(item) == core::LIST {
            return None;
        }
        scalars.push(item);
    }
    Some(Operand::Vector(scalars))
}

pub(crate) fn list(
    graph: &mut Graph,
    items: &[NodeId],
) -> NodeId {
    graph.node(core::LIST, items)
}

pub(crate) fn matrix_term(
    graph: &mut Graph,
    rows: &[Vec<NodeId>],
) -> NodeId {
    let row_nodes: Vec<NodeId> = rows.iter().map(|r| list(graph, r)).collect();
    list(graph, &row_nodes)
}

pub(crate) fn mul(
    graph: &mut Graph,
    factors: &[NodeId],
) -> NodeId {
    match factors {
        | [] => graph.int(1),
        | [only] => *only,
        | _ => graph.node(core::MUL, factors),
    }
}

pub(crate) fn add(
    graph: &mut Graph,
    terms: &[NodeId],
) -> NodeId {
    match terms {
        | [] => graph.int(0),
        | [only] => *only,
        | _ => graph.node(core::ADD, terms),
    }
}

pub(crate) fn neg(
    graph: &mut Graph,
    node: NodeId,
) -> NodeId {
    let minus_one = graph.int(-1);
    mul(graph, &[minus_one, node])
}

pub(crate) fn reciprocal(
    graph: &mut Graph,
    node: NodeId,
) -> NodeId {
    let minus_one = graph.int(-1);
    graph.node(core::POW, &[node, minus_one])
}

fn sqrt(
    graph: &mut Graph,
    node: NodeId,
) -> Option<NodeId> {
    let half = graph.num(Number::fraction(1, 2)?);
    Some(graph.node(core::POW, &[node, half]))
}

/// Whether the best form of `node` divides by something.
fn has_division(
    graph: &mut Graph,
    node: NodeId,
) -> bool {
    let Some(term) = best(graph, node) else {
        return false;
    };
    let mut stack = vec![term];
    let mut seen = std::collections::HashSet::new();
    while let Some(n) = stack.pop() {
        if !seen.insert(n) {
            continue;
        }
        if graph.op(n) == core::POW
            && let Some(e) = graph.children(n).get(1).and_then(|&e| graph.number_of(e))
            && e.to_f64() < 0.0
        {
            return true;
        }
        stack.extend_from_slice(graph.children(n));
    }
    false
}

/// Brings entries that divide over one denominator; other entries are
/// left for the engine.
fn normalise_entries(
    cx: &mut Cx<'_>,
    m: &mut [Vec<NodeId>],
) {
    for row in m {
        for entry in row.iter_mut() {
            if has_division(cx.graph, *entry) {
                *entry = normal(cx, *entry);
            }
        }
    }
}

/// Simplifies `node`, bringing rational functions over one denominator
/// (with common univariate factors cancelled) so that entries of symbolic
/// matrices stay in a normal form and zero tests are reliable.
pub(crate) fn normal(
    cx: &mut Cx<'_>,
    node: NodeId,
) -> NodeId {
    let simplified = cx.simplify(node);
    if !has_division(cx.graph, simplified) {
        return simplified;
    }
    match request(cx.graph, "cancel", &[simplified]) {
        | Some(cancel) => {
            let together = cx.simplify(cancel);
            if cx.graph.op(together) == cx.graph.op(cancel) {
                simplified
            } else {
                together
            }
        },
        | None => simplified,
    }
}

// ----------------------------------------------------------------------
// Fields: exact rationals and simplified terms
// ----------------------------------------------------------------------

/// The arithmetic Gaussian elimination needs.
trait Field {
    type E: Clone;
    fn zero(&mut self) -> Self::E;
    fn one(&mut self) -> Self::E;
    fn sub(
        &mut self,
        a: &Self::E,
        b: &Self::E,
    ) -> Self::E;
    fn mul(
        &mut self,
        a: &Self::E,
        b: &Self::E,
    ) -> Self::E;
    fn div(
        &mut self,
        a: &Self::E,
        b: &Self::E,
    ) -> Option<Self::E>;
    fn is_zero(
        &mut self,
        a: &Self::E,
    ) -> bool;
}

struct Terms<'c, 'a> {
    cx: &'c mut Cx<'a>,
}

impl Field for Terms<'_, '_> {
    type E = NodeId;

    fn zero(&mut self) -> NodeId {
        self.cx.graph.int(0)
    }

    fn one(&mut self) -> NodeId {
        self.cx.graph.int(1)
    }

    fn sub(
        &mut self,
        a: &NodeId,
        b: &NodeId,
    ) -> NodeId {
        let negated = neg(self.cx.graph, *b);
        let sum = add(self.cx.graph, &[*a, negated]);
        normal(self.cx, sum)
    }

    fn mul(
        &mut self,
        a: &NodeId,
        b: &NodeId,
    ) -> NodeId {
        let product = mul(self.cx.graph, &[*a, *b]);
        normal(self.cx, product)
    }

    fn div(
        &mut self,
        a: &NodeId,
        b: &NodeId,
    ) -> Option<NodeId> {
        if self.is_zero(b) {
            return None;
        }
        let inverse = reciprocal(self.cx.graph, *b);
        let quotient = mul(self.cx.graph, &[*a, inverse]);
        Some(normal(self.cx, quotient))
    }

    fn is_zero(
        &mut self,
        a: &NodeId,
    ) -> bool {
        if let Some(n) = self.cx.graph.number_of(*a) {
            return n.is_zero();
        }
        let value = normal(self.cx, *a);
        self.cx.graph.number_of(value).is_some_and(Number::is_zero)
    }
}

/// Reduced row echelon form in place; returns the pivot columns and the
/// determinant factor (product of pivots, with the sign of the row swaps),
/// which is the determinant when the matrix is square and of full rank.
fn rref<F: Field>(
    field: &mut F,
    m: &mut [Vec<F::E>],
) -> Option<(Vec<usize>, F::E)> {
    let rows = m.len();
    let cols = m.first().map_or(0, Vec::len);
    let mut pivots = Vec::new();
    let mut factor = field.one();
    let mut row = 0;
    for col in 0..cols {
        if row >= rows {
            break;
        }
        let Some(pivot_row) = (row..rows).find(|&r| !field.is_zero(&m[r][col])) else {
            continue;
        };
        if pivot_row != row {
            m.swap(pivot_row, row);
            let minus_one = field.zero();
            let one = field.one();
            let negative = field.sub(&minus_one, &one);
            factor = field.mul(&factor, &negative);
        }
        let pivot = m[row][col].clone();
        factor = field.mul(&factor, &pivot);
        #[allow(clippy::needless_range_loop, reason = "intentional lint suppression")]
        // index is used for more than one array / arithmetic; iterator form would not be clearer
        for c in 0..cols {
            m[row][c] = field.div(&m[row][c], &pivot)?;
        }
        for r in 0..rows {
            if r == row || field.is_zero(&m[r][col]) {
                continue;
            }
            let scale = m[r][col].clone();
            #[allow(clippy::needless_range_loop, reason = "intentional lint suppression")]
            // index is used for more than one array / arithmetic; iterator form would not be clearer
            for c in 0..cols {
                let delta = field.mul(&scale, &m[row][c]);
                m[r][c] = field.sub(&m[r][c], &delta);
            }
        }
        pivots.push(col);
        row += 1;
    }
    Some((pivots, factor))
}

/// The entries as exact rationals, if all of them are.
fn rational_matrix(
    graph: &Graph,
    m: &[Vec<NodeId>],
) -> Option<qlinalg::QMat> {
    m.iter()
        .map(|row| {
            row.iter()
                .map(|&e| graph.number_of(e).and_then(Number::to_rational))
                .collect()
        })
        .collect()
}

/// The entries of a vector as exact rationals, if all of them are.
fn rational_vector(
    graph: &Graph,
    v: &[NodeId],
) -> Option<Vec<qlinalg::Q>> {
    v.iter()
        .map(|&e| graph.number_of(e).and_then(Number::to_rational))
        .collect()
}

pub(crate) fn rational_node(
    graph: &mut Graph,
    value: &BigRational,
) -> NodeId {
    graph.num(Number::rat(value.clone()))
}

fn rational_vector_nodes(
    graph: &mut Graph,
    values: Vec<qlinalg::Q>,
) -> Vec<NodeId> {
    values
        .into_iter()
        .map(|v| graph.num(Number::rat(v)))
        .collect()
}

fn rational_matrix_to_nodes(
    graph: &mut Graph,
    m: qlinalg::QMat,
) -> Vec<Vec<NodeId>> {
    m.into_iter()
        .map(|row| rational_vector_nodes(graph, row))
        .collect()
}

fn rational_matrix_term(
    graph: &mut Graph,
    m: qlinalg::QMat,
) -> NodeId {
    let rows = rational_matrix_to_nodes(graph, m);
    matrix_term(graph, &rows)
}

fn univariate_poly_term(
    cx: &mut Cx<'_>,
    coeffs: Vec<qlinalg::Q>,
    indeterminate: NodeId,
) -> Option<NodeId> {
    let num_coeffs: Vec<Number> = coeffs.into_iter().map(Number::rat).collect();
    let mut gens = Gens::default();
    let gen_idx = gens.index(cx.graph, indeterminate);
    let poly = Poly::from_univariate(gen_idx, &num_coeffs);
    let expanded = to_term(cx.graph, &gens, &poly);
    if cx.graph.op(indeterminate) == core::SYM {
        Some(cx.simplify(expanded))
    } else {
        let mut full_gens = Gens::default();
        full_gens.index(cx.graph, indeterminate);
        let reparsed = from_term(cx.graph, &mut full_gens, expanded, Limits::default())?;
        let canonical = to_term(cx.graph, &full_gens, &reparsed);
        Some(cx.simplify(canonical))
    }
}

/// Runs `rref` over the best field for the matrix and returns the reduced
/// matrix as terms, the pivots, and the determinant factor.
fn reduce(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
) -> Option<(Vec<Vec<NodeId>>, Vec<usize>, NodeId)> {
    if let Some(mut exact) = rational_matrix(cx.graph, m) {
        let rows = exact.len();
        let cols = exact.first().map_or(0, Vec::len);
        let pivots = qlinalg::rref(&mut exact, cols);
        exact.resize(rows, qlinalg::zeros(cols));
        let reduced = rational_matrix_to_nodes(cx.graph, exact);
        let factor = cx
            .graph
            .int(i64::from(pivots.len() == rows && rows == cols));
        return Some((reduced, pivots, factor));
    }
    let mut work: Vec<Vec<NodeId>> = m
        .iter()
        .map(|row| row.iter().map(|&e| cx.simplify(e)).collect())
        .collect();
    let mut field = Terms { cx };
    let (pivots, factor) = rref(&mut field, &mut work)?;
    Some((work, pivots, factor))
}

fn determinant(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
) -> Option<NodeId> {
    let n = m.len();
    if m.iter().any(|r| r.len() != n) {
        return None;
    }
    if n == 0 {
        return Some(cx.graph.int(1));
    }
    if let Some(exact) = rational_matrix(cx.graph, m) {
        let factor = crate::kernels::qlinalg::det(&exact);
        return Some(rational_node(cx.graph, &factor));
    }
    if n <= 10 {
        // Symbolic: Laplace expansion over memoised minors is division
        // free, so the result is a polynomial in the entries.
        let value = laplace(cx.graph, m);
        return Some(normal(cx, value));
    }
    let (_, pivots, factor) = reduce(cx, m)?;
    Some(if pivots.len() == n {
        factor
    } else {
        cx.graph.int(0)
    })
}

/// The determinant by expansion along successive rows, memoising the minor
/// of every set of remaining columns: `O(n 2^n)` products.
fn laplace(
    graph: &mut Graph,
    m: &[Vec<NodeId>],
) -> NodeId {
    let n = m.len();
    // minors[mask] = det of rows n-|mask|.. restricted to the columns in mask
    let full: u32 = (1_u32 << n) - 1;
    let mut minors = vec![graph.int(1); full as usize + 1];
    let mut masks: Vec<u32> = (1..=full).collect();
    masks.sort_by_key(|mask| mask.count_ones());
    let mut terms = Vec::with_capacity(n);
    for mask in masks {
        let row = n - mask.count_ones() as usize;
        terms.clear();
        let mut sign_even = true;
        for col in 0..n {
            if mask & (1 << col) == 0 {
                continue;
            }
            let rest = minors[(mask & !(1 << col)) as usize];
            let term = mul(graph, &[m[row][col], rest]);
            terms.push(if sign_even {
                term
            } else {
                neg(graph, term)
            });
            sign_even = !sign_even;
        }
        let value = add(graph, &terms);
        minors[mask as usize] = value;
    }
    minors[full as usize]
}

/// The inverse of a square matrix of terms (exact or symbolic), for other
/// rule sets.
pub(crate) fn invert(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
) -> Option<Vec<Vec<NodeId>>> {
    inverse(cx, m)
}

/// [`normal`] for other rule sets: simplified, over one denominator.
pub(crate) fn normal_form(
    cx: &mut Cx<'_>,
    node: NodeId,
) -> NodeId {
    normal(cx, node)
}

const MAX_DENSE_MATRIX_ENTRIES: usize = 65_536;

/// Check dimensions before narrowing to a machine word, even on an empty
/// opposite axis. Unknown symbolic dimensions can still reduce later.
fn dense_axis(
    graph: &Graph,
    node: NodeId,
    op: &str,
    index: usize,
) -> Option<usize> {
    let literal = graph.number_of(node)?;
    if let Some(size) = literal.to_i64().and_then(|n| usize::try_from(n).ok())
        && size <= MAX_DENSE_MATRIX_ENTRIES
    {
        return Some(size);
    }
    crate::kernel::diag::fail_in(
        op,
        crate::kernel::diag::DiagKind::Domain,
        Some(index),
        format_args!(
            "expected an exact nonnegative dimension within the {MAX_DENSE_MATRIX_ENTRIES}-entry limit"
        ),
    )
}

fn identity_rows(
    graph: &mut Graph,
    n: usize,
) -> Vec<Vec<NodeId>> {
    let (zero, one) = (graph.int(0), graph.int(1));
    (0..n)
        .map(|i| (0..n).map(|j| if i == j { one } else { zero }).collect())
        .collect()
}

fn inverse(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
) -> Option<Vec<Vec<NodeId>>> {
    let n = m.len();
    if m.iter().any(|r| r.len() != n) {
        return None;
    }
    if let Some(exact) = rational_matrix(cx.graph, m) {
        let inv = qlinalg::inverse(&exact)?;
        return Some(rational_matrix_to_nodes(cx.graph, inv));
    }
    if n <= 6 {
        // Symbolic: adj(A) / det(A) keeps entries as quotients of
        // polynomials in the entries.
        let det = determinant(cx, m)?;
        if (Terms { cx }).is_zero(&det) {
            return None;
        }
        let inverse_det = reciprocal(cx.graph, det);
        let mut out = vec![vec![cx.graph.int(0); n]; n];
        for (i, row) in m.iter().enumerate() {
            #[allow(clippy::needless_range_loop, reason = "intentional lint suppression")]
            // index is used for more than one array / arithmetic; iterator form would not be clearer
            for j in 0..row.len() {
                let minor: Vec<Vec<NodeId>> = m
                    .iter()
                    .enumerate()
                    .filter(|&(r, _)| r != i)
                    .map(|(_, r)| {
                        r.iter()
                            .enumerate()
                            .filter(|&(c, _)| c != j)
                            .map(|(_, &e)| e)
                            .collect()
                    })
                    .collect();
                let cofactor = laplace(cx.graph, &minor);
                let cofactor = if (i + j) % 2 == 0 {
                    cofactor
                } else {
                    neg(cx.graph, cofactor)
                };
                let entry = mul(cx.graph, &[cofactor, inverse_det]);
                out[j][i] = normal(cx, entry);
            }
        }
        return Some(out);
    }
    let id = identity_rows(cx.graph, n);
    let augmented: Vec<Vec<NodeId>> = m
        .iter()
        .zip(&id)
        .map(|(r, i)| r.iter().chain(i).copied().collect())
        .collect();
    let (reduced, pivots, _) = reduce(cx, &augmented)?;
    if pivots.len() < n || pivots.iter().take(n).enumerate().any(|(k, &p)| p != k) {
        return None;
    }
    Some(reduced.into_iter().map(|row| row[n..].to_vec()).collect())
}

/// A basis of the null space.
fn nullspace(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
) -> Option<Vec<Vec<NodeId>>> {
    if let Some(exact) = rational_matrix(cx.graph, m) {
        let cols = exact.first().map_or(0, Vec::len);
        let basis = qlinalg::nullspace(&exact, cols);
        return Some(rational_matrix_to_nodes(cx.graph, basis));
    }
    let cols = m.first().map_or(0, Vec::len);
    let (reduced, pivots, _) = reduce(cx, m)?;
    let mut basis = Vec::new();
    for free in (0..cols).filter(|c| !pivots.contains(c)) {
        let mut v = vec![cx.graph.int(0); cols];
        v[free] = cx.graph.int(1);
        for (row, &p) in pivots.iter().enumerate() {
            let entry = reduced[row][free];
            v[p] = neg(cx.graph, entry);
            v[p] = cx.simplify(v[p]);
        }
        basis.push(v);
    }
    Some(basis)
}

fn transpose(m: &[Vec<NodeId>]) -> Vec<Vec<NodeId>> {
    let cols = m.first().map_or(0, Vec::len);
    (0..cols)
        .map(|c| m.iter().map(|row| row[c]).collect())
        .collect()
}

fn matmul(
    graph: &mut Graph,
    a: &[Vec<NodeId>],
    b: &[Vec<NodeId>],
) -> Option<Vec<Vec<NodeId>>> {
    let inner = a.first().map_or(0, Vec::len);
    if inner != b.len() {
        return None;
    }
    if let (Some(qa), Some(qb)) = (rational_matrix(graph, a), rational_matrix(graph, b)) {
        let prod = qlinalg::matmul(&qa, &qb);
        return Some(rational_matrix_to_nodes(graph, prod));
    }
    let cols = b.first().map_or(0, Vec::len);
    let mut out = Vec::with_capacity(a.len());
    for row in a {
        let mut new_row = Vec::with_capacity(cols);
        #[allow(clippy::needless_range_loop, reason = "intentional lint suppression")]
        // index is used for more than one array / arithmetic; iterator form would not be clearer
        for c in 0..cols {
            let terms: Vec<NodeId> = (0..inner).map(|k| mul(graph, &[row[k], b[k][c]])).collect();
            new_row.push(add(graph, &terms));
        }
        out.push(new_row);
    }
    Some(out)
}

/// Characteristic polynomial `det(l I - A)` as an expanded polynomial in
/// `l`, using exact rational kernels when possible and symbolic Faddeev–LeVerrier
/// otherwise.
fn charpoly(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
    l: NodeId,
) -> Option<NodeId> {
    let n = m.len();
    if m.iter().any(|r| r.len() != n) {
        return None;
    }
    if let Some(exact) = rational_matrix(cx.graph, m) {
        let coeffs = qlinalg::charpoly(&exact)?;
        return univariate_poly_term(cx, coeffs, l);
    }
    // c_n = 1, M_0 = 0; M_k = A M_{k-1} + c_{n-k+1} I, c_{n-k} = -tr(A M_k)/k
    let mut coefficients = vec![cx.graph.int(0); n + 1];
    coefficients[n] = cx.graph.int(1);
    let zero_rows: Vec<Vec<NodeId>> = (0..n).map(|_| vec![cx.graph.int(0); n]).collect();
    let mut previous = zero_rows;
    for k in 1..=n {
        let product = matmul(cx.graph, m, &previous)?;
        let c = coefficients[n - k + 1];
        let mut current = product;
        for (i, row) in current.iter_mut().enumerate() {
            row[i] = add(cx.graph, &[row[i], c]);
        }
        for row in &mut current {
            for entry in row.iter_mut() {
                *entry = cx.simplify(*entry);
            }
        }
        let am = matmul(cx.graph, m, &current)?;
        let diagonal: Vec<NodeId> = (0..n).map(|i| am[i][i]).collect();
        let trace = add(cx.graph, &diagonal);
        let scale = cx.graph.num(Number::fraction(-1, i64::try_from(k).ok()?)?);
        let value = mul(cx.graph, &[scale, trace]);
        coefficients[n - k] = cx.simplify(value);
        previous = current;
    }
    let mut terms = Vec::with_capacity(n + 1);
    for (power, &c) in coefficients.iter().enumerate() {
        let term = match power {
            | 0 => c,
            | 1 => mul(cx.graph, &[c, l]),
            | p => {
                let e = cx.graph.int(i64::try_from(p).ok()?);
                let raised = cx.graph.node(core::POW, &[l, e]);
                mul(cx.graph, &[c, raised])
            },
        };
        terms.push(term);
    }
    let sum = add(cx.graph, &terms);
    let mut gens = Gens::default();
    gens.index(cx.graph, l);
    let poly = from_term(cx.graph, &mut gens, sum, Limits::default())?;
    let expanded = to_term(cx.graph, &gens, &poly);
    Some(cx.simplify(expanded))
}

fn eval_complex(
    graph: &Graph,
    node: NodeId,
) -> Option<(f64, f64)> {
    if let Some(n) = graph.number_of(node) {
        return Some((n.to_f64(), 0.0));
    }
    let op = graph.op(node);
    if graph.ops().lookup("I").is_some_and(|i_op| op == i_op) {
        return Some((0.0, 1.0));
    }
    if op == core::ADD {
        let mut re = 0.0;
        let mut im = 0.0;
        for &c in graph.children(node) {
            let (cr, ci) = eval_complex(graph, c)?;
            re += cr;
            im += ci;
        }
        return Some((re, im));
    }
    if op == core::MUL {
        let mut re = 1.0;
        let mut im = 0.0;
        for &c in graph.children(node) {
            let (cr, ci) = eval_complex(graph, c)?;
            let next_re = re * cr - im * ci;
            let next_im = re * ci + im * cr;
            re = next_re;
            im = next_im;
        }
        return Some((re, im));
    }
    if op == core::POW
        && let &[base, exp] = graph.children(node)
    {
        let (br, bi) = eval_complex(graph, base)?;
        let (er, ei) = eval_complex(graph, exp)?;
        if ei.abs() < 1e-14 {
            let r = br.hypot(bi);
            if r == 0.0 {
                return (er > 0.0).then_some((0.0, 0.0));
            }
            let theta = bi.atan2(br);
            let mag = r.powf(er);
            let angle = theta * er;
            return Some((mag * angle.cos(), mag * angle.sin()));
        }
    }
    graph
        .eval(node, &crate::graph::Env::numeric(0.0))
        .map(|r| (r, 0.0))
}

struct EigenTerms<'c, 'a> {
    cx: &'c mut Cx<'a>,
    scale: f64,
}

impl EigenTerms<'_, '_> {
    fn mag(
        &self,
        a: NodeId,
    ) -> Option<f64> {
        eval_complex(self.cx.graph, a).map(|(r, i)| r.hypot(i))
    }
}

impl Field for EigenTerms<'_, '_> {
    type E = NodeId;

    fn zero(&mut self) -> NodeId {
        self.cx.graph.int(0)
    }

    fn one(&mut self) -> NodeId {
        self.cx.graph.int(1)
    }

    fn sub(
        &mut self,
        a: &NodeId,
        b: &NodeId,
    ) -> NodeId {
        let negated = neg(self.cx.graph, *b);
        let sum = add(self.cx.graph, &[*a, negated]);
        normal(self.cx, sum)
    }

    fn mul(
        &mut self,
        a: &NodeId,
        b: &NodeId,
    ) -> NodeId {
        let product = mul(self.cx.graph, &[*a, *b]);
        normal(self.cx, product)
    }

    fn div(
        &mut self,
        a: &NodeId,
        b: &NodeId,
    ) -> Option<NodeId> {
        if self.is_zero(b) {
            return None;
        }
        let inverse = reciprocal(self.cx.graph, *b);
        let quotient = mul(self.cx.graph, &[*a, inverse]);
        Some(normal(self.cx, quotient))
    }

    fn is_zero(
        &mut self,
        a: &NodeId,
    ) -> bool {
        if let Some(n) = self.cx.graph.number_of(*a) {
            return n.is_zero();
        }
        let value = normal(self.cx, *a);
        if self.cx.graph.number_of(value).is_some_and(Number::is_zero) {
            return true;
        }
        self.mag(value)
            .is_some_and(|m| m <= 1e-10 * self.scale.max(1.0))
    }
}

fn eigen_nullspace(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
) -> Option<Vec<Vec<NodeId>>> {
    let basic = nullspace(cx, m)?;
    if !basic.is_empty() {
        return Some(basic);
    }
    let rows = m.len();
    let cols = m.first().map_or(0, Vec::len);
    let mut scale = 1.0_f64;
    for row in m {
        for &e in row {
            if let Some((r, i)) = eval_complex(cx.graph, e) {
                scale = scale.max(r.hypot(i));
            }
        }
    }
    let mut work: Vec<Vec<NodeId>> = m
        .iter()
        .map(|r| r.iter().map(|&e| normal(cx, e)).collect())
        .collect();
    let mut field = EigenTerms { cx, scale };
    let mut pivots = Vec::new();
    let mut row = 0;
    for col in 0..cols {
        if row >= rows {
            break;
        }
        let mut best_row: Option<(usize, f64)> = None;
        for (r, row_vec) in work.iter().enumerate().skip(row) {
            if field.is_zero(&row_vec[col]) {
                continue;
            }
            let mag = field.mag(row_vec[col]).unwrap_or(1.0);
            if best_row.is_none_or(|(_, bm)| mag > bm) {
                best_row = Some((r, mag));
            }
        }
        let Some((pivot_row, _)) = best_row else {
            continue;
        };
        if pivot_row != row {
            work.swap(pivot_row, row);
        }
        let pivot = work[row][col];
        for c in 0..cols {
            work[row][c] = field.div(&work[row][c], &pivot)?;
        }
        for r in 0..rows {
            if r == row || field.is_zero(&work[r][col]) {
                continue;
            }
            let factor = work[r][col];
            for c in 0..cols {
                let delta = field.mul(&factor, &work[row][c]);
                work[r][c] = field.sub(&work[r][c], &delta);
            }
        }
        pivots.push(col);
        row += 1;
    }
    let mut basis = Vec::new();
    for free in (0..cols).filter(|c| !pivots.contains(c)) {
        let mut v = vec![cx.graph.int(0); cols];
        v[free] = cx.graph.int(1);
        for (r_idx, &p) in pivots.iter().enumerate() {
            let entry = work[r_idx][free];
            v[p] = neg(cx.graph, entry);
            v[p] = cx.simplify(v[p]);
        }
        basis.push(v);
    }
    Some(basis)
}

fn imaginary_unit(graph: &mut Graph) -> Option<NodeId> {
    if let Some(op) = graph.ops().lookup("I") {
        Some(graph.node(op, &[]))
    } else {
        let minus_one = graph.int(-1);
        sqrt(graph, minus_one)
    }
}

fn poly_coeffs_in(
    cx: &mut Cx<'_>,
    p: NodeId,
    l: NodeId,
) -> Option<Vec<NodeId>> {
    let mut gens = Gens::default();
    let gl = gens.index(cx.graph, l);
    let poly = from_term(cx.graph, &mut gens, p, Limits::default())?;
    let mut coeffs = Vec::new();
    let mut current = poly;
    let mut factorial = BigInt::one();
    let mut degree = 0_usize;
    let zero = cx.graph.int(0);
    while !current.is_zero() {
        let term = to_term(cx.graph, &gens, &current);
        let at_zero = cx.graph.substitute(term, l, zero);
        let divisor = cx.graph.num(Number::rat(BigRational::new(
            BigInt::one(),
            factorial.clone(),
        )));
        let value = mul(cx.graph, &[divisor, at_zero]);
        coeffs.push(cx.simplify(value));
        degree += 1;
        factorial *= degree;
        current = current.derivative(gl);
    }
    Some(coeffs)
}

fn solve_quadratic_complex(
    cx: &mut Cx<'_>,
    c0: NodeId,
    c1: NodeId,
    c2: NodeId,
) -> Option<Vec<NodeId>> {
    let four = cx.graph.int(4);
    let two = cx.graph.int(2);
    let b2 = mul(cx.graph, &[c1, c1]);
    let ac4 = mul(cx.graph, &[four, c2, c0]);
    let neg_ac4 = neg(cx.graph, ac4);
    let disc_sum = add(cx.graph, &[b2, neg_ac4]);
    let disc = cx.simplify(disc_sum);
    let sqrt_disc = if let Some(n) = cx.graph.number_of(disc)
        && n.to_f64() < 0.0
    {
        let neg_disc = neg(cx.graph, disc);
        let neg_d = cx.simplify(neg_disc);
        let s = sqrt(cx.graph, neg_d)?;
        let i_unit = imaginary_unit(cx.graph)?;
        let prod = mul(cx.graph, &[i_unit, s]);
        cx.simplify(prod)
    } else {
        sqrt(cx.graph, disc)?
    };
    let neg_b = neg(cx.graph, c1);
    let two_c2 = mul(cx.graph, &[two, c2]);
    let denom = cx.simplify(two_c2);
    let inv_denom = reciprocal(cx.graph, denom);
    let neg_s = neg(cx.graph, sqrt_disc);
    let num1 = add(cx.graph, &[neg_b, neg_s]);
    let prod1 = mul(cx.graph, &[num1, inv_denom]);
    let r1 = cx.simplify(prod1);
    let num2 = add(cx.graph, &[neg_b, sqrt_disc]);
    let prod2 = mul(cx.graph, &[num2, inv_denom]);
    let r2 = cx.simplify(prod2);
    Some(vec![r1, r2])
}

fn complete_complex_roots(
    cx: &mut Cx<'_>,
    p: NodeId,
    l: NodeId,
    real_roots: Vec<NodeId>,
) -> Option<Vec<NodeId>> {
    let mut coeffs = poly_coeffs_in(cx, p, l)?;
    if coeffs.len() <= 1 {
        return Some(Vec::new());
    }
    let mut out = Vec::new();
    for r in real_roots {
        // Synthetic division of coeffs (low-to-high) by (l - r).
        let deg = coeffs.len().saturating_sub(1);
        if deg == 0 {
            break;
        }
        let mut q = vec![cx.graph.int(0); deg];
        let mut rem = coeffs[deg];
        q[deg - 1] = rem;
        for k in (0..deg - 1).rev() {
            let prod = mul(cx.graph, &[r, rem]);
            let sum = add(cx.graph, &[coeffs[k + 1], prod]);
            rem = cx.simplify(sum);
            q[k] = rem;
        }
        let prod = mul(cx.graph, &[r, rem]);
        let sum0 = add(cx.graph, &[coeffs[0], prod]);
        let final_rem = cx.simplify(sum0);
        let is_zero = cx.is_zero(final_rem)
            || (cx.graph.free_symbols(cx.graph.find(final_rem)).is_empty()
                && eval_complex(cx.graph, final_rem).is_some_and(|(re, im)| re.hypot(im) < 1e-9));
        if is_zero {
            out.push(r);
            coeffs = q;
        }
    }
    while coeffs.len() > 1 && cx.is_zero(*coeffs.last()?) {
        coeffs.pop();
    }
    match coeffs.len().saturating_sub(1) {
        | 1 => {
            let neg_c0 = neg(cx.graph, coeffs[0]);
            let inv_c1 = reciprocal(cx.graph, coeffs[1]);
            let root = mul(cx.graph, &[neg_c0, inv_c1]);
            out.push(cx.simplify(root));
            Some(out)
        },
        | 2 => {
            let quad = solve_quadratic_complex(cx, coeffs[0], coeffs[1], coeffs[2])?;
            out.extend(quad);
            Some(out)
        },
        | 4 if cx.is_zero(coeffs[1]) && cx.is_zero(coeffs[3]) => {
            let u_roots = solve_quadratic_complex(cx, coeffs[0], coeffs[2], coeffs[4])?;
            for u in u_roots {
                let s = if let Some(n) = cx.graph.number_of(u)
                    && n.to_f64() < 0.0
                {
                    let neg_u_raw = neg(cx.graph, u);
                    let neg_u = cx.simplify(neg_u_raw);
                    let root_u = sqrt(cx.graph, neg_u)?;
                    let i_unit = imaginary_unit(cx.graph)?;
                    let prod = mul(cx.graph, &[i_unit, root_u]);
                    cx.simplify(prod)
                } else {
                    sqrt(cx.graph, u)?
                };
                let neg_s = neg(cx.graph, s);
                out.push(cx.simplify(neg_s));
                out.push(cx.simplify(s));
            }
            Some(out)
        },
        | _ => Some(out),
    }
}

/// Eigenvalues with multiplicities, from the roots of the characteristic
/// polynomial.
fn eigenvalues(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
) -> Option<Vec<(NodeId, usize)>> {
    let fresh = cx.graph.interner_mut().fresh_symbol("lambda");
    let l = cx.graph.symbol_node(fresh);
    let p = charpoly(cx, m, l)?;
    let real_roots = solve_for(cx.graph, p, l, 0).unwrap_or_default();
    let roots = complete_complex_roots(cx, p, l, real_roots)?;
    // Multiplicity: the order of vanishing of p at the root.
    let mut gens = Gens::default();
    let gl = gens.index(cx.graph, l);
    let poly = from_term(cx.graph, &mut gens, p, Limits::default())?;
    let mut out = Vec::with_capacity(roots.len());
    for root in roots {
        if out.iter().any(|&(prev, _)| {
            let neg_prev = neg(cx.graph, prev);
            let diff = add(cx.graph, &[root, neg_prev]);
            cx.is_zero(diff)
        }) {
            continue;
        }
        let mut multiplicity = 0;
        let mut current: Poly = poly.clone();
        loop {
            let value = to_term(cx.graph, &gens, &current);
            let at = cx.graph.substitute(value, l, root);
            if !cx.is_zero(at) || multiplicity >= m.len() {
                break;
            }
            multiplicity += 1;
            current = current.derivative(gl);
        }
        out.push((root, multiplicity.max(1)));
    }
    let total: usize = out.iter().map(|(_, k)| k).sum();
    // Some roots have no closed form: incomplete.
    (total == m.len()).then_some(out)
}

/// Eigenvalues by the shifted QR algorithm, for a matrix of numbers with
/// at least one float entry (or in a numeric run) whose characteristic
/// polynomial has no closed-form roots. Complex pairs become `re + im*I`.
fn numeric_eigenvalues(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
) -> Option<NodeId> {
    let mut floats = cx.env.numeric;
    let mut rows = Vec::with_capacity(m.len());
    for row in m {
        let mut values = Vec::with_capacity(row.len());
        for &e in row {
            let number = cx.graph.number_of(e)?;
            floats |= matches!(number, Number::Float(_));
            values.push(number.to_f64());
        }
        rows.push(values);
    }
    if !floats {
        return None;
    }
    let a = crate::kernels::dense::Mat::from_rows(&rows).ok()?;
    let mut values = crate::kernels::dense::eigenvalues(&a).ok()?;
    values.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.total_cmp(&y.1)));
    let unit = cx.graph.ops().lookup("I");
    let mut terms = Vec::with_capacity(values.len());
    for (re, im) in values {
        let real = cx.graph.float(re);
        if im.abs() < f64::MIN_POSITIVE {
            terms.push(real);
        } else {
            let unit = match unit {
                | Some(op) => cx.graph.node(op, &[]),
                | None => {
                    let minus_one = cx.graph.int(-1);
                    sqrt(cx.graph, minus_one)?
                },
            };
            let imag = cx.graph.float(im);
            let imag = mul(cx.graph, &[imag, unit]);
            terms.push(add(cx.graph, &[real, imag]));
        }
    }
    Some(list(cx.graph, &terms))
}

fn eigenvectors(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
) -> Option<NodeId> {
    let values = eigenvalues(cx, m)?;
    let n = m.len();
    let mut entries = Vec::with_capacity(values.len());
    for (value, multiplicity) in values {
        let shifted: Vec<Vec<NodeId>> = (0..n)
            .map(|i| {
                (0..n)
                    .map(|j| {
                        if i == j {
                            let negated = neg(cx.graph, value);
                            add(cx.graph, &[m[i][j], negated])
                        } else {
                            m[i][j]
                        }
                    })
                    .collect()
            })
            .collect();
        let basis = eigen_nullspace(cx, &shifted)?;
        let vectors: Vec<NodeId> = basis.iter().map(|v| list(cx.graph, v)).collect();
        let basis_node = list(cx.graph, &vectors);
        let k = cx.graph.int(i64::try_from(multiplicity).ok()?);
        entries.push(list(cx.graph, &[value, k, basis_node]));
    }
    Some(list(cx.graph, &entries))
}

/// `P A = L U` with partial pivoting (pivot on the first non-zero entry).
#[allow(
    clippy::tuple_array_conversions,
    reason = "intentional lint suppression"
)] // false positive: the tuple is a destructuring of separate values, not a conversion
fn lu(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
) -> Option<NodeId> {
    let n = m.len();
    if m.iter().any(|r| r.len() != n) {
        return None;
    }
    if let Some(mut u) = rational_matrix(cx.graph, m) {
        let mut l = qlinalg::identity(n);
        let mut perm: Vec<usize> = (0..n).collect();
        for col in 0..n {
            let Some(pivot_row) = (col..n).find(|&r| !u[r][col].is_zero()) else {
                continue;
            };
            if pivot_row != col {
                u.swap(pivot_row, col);
                perm.swap(pivot_row, col);
                let (head, tail) = l.split_at_mut(pivot_row);
                head[col][..col].swap_with_slice(&mut tail[0][..col]);
            }
            let tail_len = n - col - 1;
            if tail_len == 0 {
                continue;
            }
            let inv_pivot = u[col][col].recip();
            let (head_u, tail_u) = u.split_at_mut(col + 1);
            let pivot_tail = &head_u[col][col + 1..n];
            let mut factors: Vec<Option<qlinalg::Q>> = Vec::with_capacity(tail_len);
            for (idx, row) in tail_u.iter_mut().enumerate() {
                if row[col].is_zero() {
                    factors.push(None);
                } else {
                    let factor = std::mem::take(&mut row[col]) * &inv_pivot;
                    l[col + 1 + idx][col] = factor.clone();
                    factors.push(Some(factor));
                }
            }
            let grain =
                if crate::execution::should_split_work(tail_len, (n - col).saturating_mul(64))
                    || crate::execution::should_split(tail_len, 48)
                {
                    crate::execution::choose_chunk_size(tail_len, 8)
                } else {
                    usize::MAX
                };
            let factor_slice = factors.as_slice();
            par::for_each_mut(tail_u, grain, |idx, row| {
                let Some(ref factor) = factor_slice[idx] else {
                    return;
                };
                for (dst, y) in row[col + 1..n].iter_mut().zip(pivot_tail) {
                    if !y.is_zero() {
                        *dst -= factor * y;
                    }
                }
            });
        }
        let (zero, one) = (cx.graph.int(0), cx.graph.int(1));
        let p: Vec<Vec<NodeId>> = perm
            .iter()
            .map(|&k| (0..n).map(|j| if j == k { one } else { zero }).collect())
            .collect();
        let (p, l_node, u_node) = (
            matrix_term(cx.graph, &p),
            rational_matrix_term(cx.graph, l),
            rational_matrix_term(cx.graph, u),
        );
        return Some(list(cx.graph, &[p, l_node, u_node]));
    }
    let mut u: Vec<Vec<NodeId>> = m
        .iter()
        .map(|r| r.iter().map(|&e| cx.simplify(e)).collect())
        .collect();
    let mut l = identity_rows(cx.graph, n);
    let mut perm: Vec<usize> = (0..n).collect();
    let mut field = Terms { cx };
    for col in 0..n {
        let Some(pivot_row) = (col..n).find(|&r| !field.is_zero(&u[r][col])) else {
            continue;
        };
        if pivot_row != col {
            u.swap(pivot_row, col);
            perm.swap(pivot_row, col);
            #[allow(clippy::needless_range_loop, reason = "intentional lint suppression")]
            // index is used for more than one array / arithmetic; iterator form would not be clearer
            for c in 0..col {
                let (a, b) = (l[pivot_row][c], l[col][c]);
                l[pivot_row][c] = b;
                l[col][c] = a;
            }
        }
        for r in col + 1..n {
            let factor = field.div(&u[r][col], &u[col][col])?;
            l[r][col] = factor;
            #[allow(clippy::needless_range_loop, reason = "intentional lint suppression")]
            // index is used for more than one array / arithmetic; iterator form would not be clearer
            for c in col..n {
                let delta = field.mul(&factor, &u[col][c]);
                u[r][c] = field.sub(&u[r][c], &delta);
            }
        }
    }
    let graph = &mut *field.cx.graph;
    let (zero, one) = (graph.int(0), graph.int(1));
    let p: Vec<Vec<NodeId>> = perm
        .iter()
        .map(|&k| (0..n).map(|j| if j == k { one } else { zero }).collect())
        .collect();
    let (p, l, u) = (
        matrix_term(graph, &p),
        matrix_term(graph, &l),
        matrix_term(graph, &u),
    );
    Some(list(graph, &[p, l, u]))
}

/// `A = Q R` by Gram–Schmidt on the columns (full column rank).
#[allow(
    clippy::tuple_array_conversions,
    reason = "intentional lint suppression"
)] // false positive: the tuple is a destructuring of separate values, not a conversion
fn qr(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
) -> Option<NodeId> {
    let rows = m.len();
    let columns = transpose(m);
    let cols = columns.len();
    let k = rows.min(cols);
    let mut q: Vec<Vec<NodeId>> = Vec::with_capacity(k);
    let mut r = vec![vec![cx.graph.int(0); cols]; k];
    for (j, column) in columns.iter().enumerate() {
        let mut v = column.clone();
        for (i, qi) in q.iter().enumerate() {
            let projection = dot(cx.graph, qi, column);
            let projection = cx.simplify(projection);
            r[i][j] = projection;
            if j < k {
                for (vk, &qk) in v.iter_mut().zip(qi) {
                    let delta = mul(cx.graph, &[projection, qk]);
                    let delta = neg(cx.graph, delta);
                    *vk = add(cx.graph, &[*vk, delta]);
                    *vk = cx.simplify(*vk);
                }
            }
        }
        if j < k {
            let squared = dot(cx.graph, &v, &v);
            let squared = cx.simplify(squared);
            if cx.is_zero(squared) {
                // Rank-deficient column: complete Q with an orthogonal standard basis vector.
                let mut found_unit = None;
                for basis_idx in 0..rows {
                    let mut e = vec![cx.graph.int(0); rows];
                    e[basis_idx] = cx.graph.int(1);
                    for qi in &q {
                        let proj = dot(cx.graph, qi, &e);
                        let proj = cx.simplify(proj);
                        for (ek, &qk) in e.iter_mut().zip(qi) {
                            let delta = mul(cx.graph, &[proj, qk]);
                            let delta = neg(cx.graph, delta);
                            let sum = add(cx.graph, &[*ek, delta]);
                            *ek = cx.simplify(sum);
                        }
                    }
                    let sq_e_raw = dot(cx.graph, &e, &e);
                    let sq_e = cx.simplify(sq_e_raw);
                    if !cx.is_zero(sq_e) {
                        let len_e_raw = sqrt(cx.graph, sq_e)?;
                        let len_e = cx.simplify(len_e_raw);
                        let inv_e = reciprocal(cx.graph, len_e);
                        let unit: Vec<NodeId> = e
                            .iter()
                            .map(|&ek| {
                                let scaled = mul(cx.graph, &[ek, inv_e]);
                                cx.simplify(scaled)
                            })
                            .collect();
                        found_unit = Some(unit);
                        break;
                    }
                }
                q.push(found_unit?);
            } else {
                let length = sqrt(cx.graph, squared)?;
                let length = cx.simplify(length);
                r[j][j] = length;
                let inverse = reciprocal(cx.graph, length);
                let normalised: Vec<NodeId> = v
                    .iter()
                    .map(|&vk| {
                        let scaled = mul(cx.graph, &[vk, inverse]);
                        cx.simplify(scaled)
                    })
                    .collect();
                q.push(normalised);
            }
        }
    }
    let q_rows = transpose(&q);
    let (q_node, r_node) = (matrix_term(cx.graph, &q_rows), matrix_term(cx.graph, &r));
    Some(list(cx.graph, &[q_node, r_node]))
}

/// Numeric singular value decomposition.
/// Exact singular value decomposition `list(U, S, V)`: `S` holds the
/// square roots of the eigenvalues of `AᵀA` (largest first when they can
/// be ordered), `V` its normalised eigenvectors and `U` the columns
/// `A v / σ` for the non-zero singular values.
fn symbolic_svd(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
) -> Option<NodeId> {
    let rows = m.len();
    let cols = m.first().map_or(0, Vec::len);
    // AᵀA
    let mut ata = vec![vec![NodeId::NONE; cols]; cols];
    for i in 0..cols {
        for j in 0..cols {
            let terms: Vec<NodeId> = (0..rows)
                .map(|k| cx.graph.node(core::MUL, &[m[k][i], m[k][j]]))
                .collect();
            let sum = cx.graph.node(core::ADD, &terms);
            ata[i][j] = cx.simplify(sum);
        }
    }
    let vectors = eigenvectors(cx, &ata)?;
    let mut triples: Vec<(f64, NodeId, Vec<NodeId>)> = Vec::new();
    for entry in cx.graph.children(vectors).to_vec() {
        let &[value, _, basis] = cx.graph.children(entry) else {
            return None;
        };
        for v in cx.graph.children(basis).to_vec() {
            let comps = cx.graph.children(v).to_vec();
            if comps.len() != cols {
                return None;
            }
            // Normalise.
            let squares: Vec<NodeId> = comps
                .iter()
                .map(|&c| {
                    let two = cx.graph.int(2);
                    cx.graph.node(core::POW, &[c, two])
                })
                .collect();
            let norm2 = cx.graph.node(core::ADD, &squares);
            let half = cx.graph.num(Number::fraction(-1, 2)?);
            let inv_norm = cx.graph.node(core::POW, &[norm2, half]);
            let unit: Vec<NodeId> = comps
                .iter()
                .map(|&c| {
                    let p = cx.graph.node(core::MUL, &[c, inv_norm]);
                    cx.simplify(p)
                })
                .collect();
            let order = cx
                .graph
                .eval(value, &crate::graph::Env::numeric(0.0))
                .unwrap_or(0.0);
            triples.push((order, value, unit));
        }
    }
    triples.sort_by(|a, b| b.0.total_cmp(&a.0));
    let half = cx.graph.num(Number::fraction(1, 2)?);
    let mut sigmas = Vec::new();
    let mut v_columns = Vec::new();
    let mut u_columns = Vec::new();
    for (_, value, unit) in &triples {
        let sigma = cx.graph.node(core::POW, &[*value, half]);
        let sigma = cx.simplify(sigma);
        sigmas.push(sigma);
        v_columns.push(unit.clone());
        if !cx.is_zero(sigma) {
            let minus = cx.graph.int(-1);
            let inv = cx.graph.node(core::POW, &[sigma, minus]);
            let column: Vec<NodeId> = (0..rows)
                .map(|i| {
                    let terms: Vec<NodeId> = (0..cols)
                        .map(|j| cx.graph.node(core::MUL, &[m[i][j], unit[j]]))
                        .collect();
                    let sum = cx.graph.node(core::ADD, &terms);
                    let scaled = cx.graph.node(core::MUL, &[sum, inv]);
                    cx.simplify(scaled)
                })
                .collect();
            u_columns.push(column);
        }
    }
    let transpose = |cols: &[Vec<NodeId>]| -> Vec<Vec<NodeId>> {
        let n = cols.first().map_or(0, Vec::len);
        (0..n)
            .map(|i| cols.iter().map(|c| c[i]).collect())
            .collect()
    };
    let u = matrix_term(cx.graph, &transpose(&u_columns));
    let v = matrix_term(cx.graph, &transpose(&v_columns));
    let s = list(cx.graph, &sigmas);
    Some(list(cx.graph, &[u, s, v]))
}

fn svd(
    graph: &mut Graph,
    m: &[Vec<NodeId>],
) -> Option<NodeId> {
    let rows = m.len();
    let cols = m.first().map_or(0, Vec::len);
    let mut data = Vec::with_capacity(rows * cols);
    for row in m {
        for &e in row {
            data.push(graph.number_of(e)?.to_f64());
        }
    }
    let matrix = Matrix::new(rows, cols, data);
    let FaerDecompositionResult::Svd { u, s, v } = matrix.decompose(FaerDecompositionType::Svd)?
    else {
        return None;
    };
    let to_term = |graph: &mut Graph, mat: &Matrix<f64>| {
        let rows: Vec<Vec<NodeId>> = (0..mat.rows())
            .map(|i| {
                (0..mat.cols())
                    .map(|j| graph.float(*mat.get(i, j)))
                    .collect()
            })
            .collect();
        matrix_term(graph, &rows)
    };
    let (u, v) = (to_term(graph, &u), to_term(graph, &v));
    let values: Vec<NodeId> = s.iter().map(|&x| graph.float(x)).collect();
    let s = list(graph, &values);
    Some(list(graph, &[u, s, v]))
}

fn dot(
    graph: &mut Graph,
    a: &[NodeId],
    b: &[NodeId],
) -> NodeId {
    let terms: Vec<NodeId> = a
        .iter()
        .zip(b)
        .map(|(&x, &y)| mul(graph, &[x, y]))
        .collect();
    add(graph, &terms)
}

/// Builds a request node `name(args...)` for another rule set.
fn request(
    graph: &mut Graph,
    name: &str,
    args: &[NodeId],
) -> Option<NodeId> {
    let op = graph.ops().lookup(name)?;
    graph.try_node(op, args)
}

fn derivative_simplified(
    cx: &mut Cx<'_>,
    f: NodeId,
    x: NodeId,
) -> Option<NodeId> {
    let term = best(cx.graph, f)?;
    let d = derivative(cx.graph, term, x)?;
    Some(cx.simplify(d))
}

/// The symbolic length of the derivative of a parametrised curve.
fn speed(
    cx: &mut Cx<'_>,
    curve: &[NodeId],
    t: NodeId,
) -> Option<(Vec<NodeId>, NodeId)> {
    let mut tangent = Vec::with_capacity(curve.len());
    for &c in curve {
        tangent.push(derivative_simplified(cx, c, t)?);
    }
    let squared = dot(cx.graph, &tangent, &tangent);
    let squared = cx.simplify(squared);
    let length = sqrt(cx.graph, squared)?;
    Some((tangent, cx.simplify(length)))
}

struct LinalgKernel {
    op: OpId,
    request: Request,
}

impl Kernel for LinalgKernel {
    fn ops(&self) -> Vec<OpId> {
        vec![self.op]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let args = cx.graph.children(node).to_vec();
        self.compute(cx, &args)
            .map_or(Outcome::Pass, Outcome::Equal)
    }

    fn revisit(&self) -> bool {
        true
    }
}

impl LinalgKernel {
    #[allow(
        clippy::too_many_lines,
        reason = "cohesive algorithm kept together for clarity"
    )]
    fn compute(
        &self,
        cx: &mut Cx<'_>,
        args: &[NodeId],
    ) -> Option<NodeId> {
        let arg = |i: usize| args.get(i).copied();
        match self.request {
            | Request::Matmul | Request::Madd if args.len() < 2 => None,
            | Request::Matmul => {
                enum AccMat {
                    Rational(qlinalg::QMat),
                    Symbolic(Vec<Vec<NodeId>>),
                }
                if let Some(sparse_args) = args
                    .iter()
                    .map(|&a| Broadcast::as_sparse(cx.graph, a))
                    .collect::<Option<Vec<NodeId>>>()
                    && !sparse_args.is_empty()
                {
                    let mut acc = sparse_args[0];
                    for &next in &sparse_args[1..] {
                        acc = request(cx.graph, "sp_matmul", &[acc, next])?;
                    }
                    return Some(acc);
                }
                // A vector is a row on the left of a product and a column
                // anywhere else; the result of a product with a vector is
                // a vector again.
                let last = args.len().saturating_sub(1);
                let mut flat = false;
                let mut acc: Option<AccMat> = None;
                for (k, &next) in args.iter().enumerate() {
                    let b = match operand(cx.graph, next)? {
                        | Operand::Matrix(m) => m,
                        | Operand::Vector(v) if k == 0 && last > 0 => {
                            flat = true;
                            vec![v]
                        },
                        | Operand::Vector(v) => {
                            flat = true;
                            v.into_iter().map(|e| vec![e]).collect()
                        },
                    };
                    acc = Some(match acc {
                        | None => {
                            match rational_matrix(cx.graph, &b) {
                                | Some(qb) => AccMat::Rational(qb),
                                | None => AccMat::Symbolic(b),
                            }
                        },
                        | Some(AccMat::Rational(qa)) => {
                            let inner = qa.first().map_or(0, Vec::len);
                            if inner != b.len() {
                                return None;
                            }
                            if let Some(qb) = rational_matrix(cx.graph, &b) {
                                AccMat::Rational(qlinalg::matmul(&qa, &qb))
                            } else {
                                let sym_a = rational_matrix_to_nodes(cx.graph, qa);
                                AccMat::Symbolic(matmul(cx.graph, &sym_a, &b)?)
                            }
                        },
                        | Some(AccMat::Symbolic(sym_a)) => {
                            AccMat::Symbolic(matmul(cx.graph, &sym_a, &b)?)
                        },
                    });
                }
                match acc.unwrap_or_else(|| AccMat::Symbolic(Vec::new())) {
                    | AccMat::Rational(qa) => {
                        if flat && (qa.len() == 1 || qa.iter().all(|r| r.len() == 1)) {
                            let items =
                                rational_vector_nodes(cx.graph, qa.into_iter().flatten().collect());
                            return Some(list(cx.graph, &items));
                        }
                        Some(rational_matrix_term(cx.graph, qa))
                    },
                    | AccMat::Symbolic(mut sym_acc) => {
                        normalise_entries(cx, &mut sym_acc);
                        if flat && (sym_acc.len() == 1 || sym_acc.iter().all(|r| r.len() == 1)) {
                            let items: Vec<NodeId> = sym_acc.into_iter().flatten().collect();
                            return Some(list(cx.graph, &items));
                        }
                        Some(matrix_term(cx.graph, &sym_acc))
                    },
                }
            },
            | Request::Madd
                if operand(cx.graph, arg(0)?).is_some_and(|o| matches!(o, Operand::Vector(_))) =>
            {
                let mut vecs = Vec::with_capacity(args.len());
                vecs.push(vector(cx.graph, arg(0)?)?);
                let len = vecs[0].len();
                for &next in args.get(1..)? {
                    let Operand::Vector(b) = operand(cx.graph, next)? else {
                        return None;
                    };
                    if b.len() != len {
                        return None;
                    }
                    vecs.push(b);
                }
                if let Some(q_vecs) = vecs
                    .iter()
                    .map(|v| rational_vector(cx.graph, v))
                    .collect::<Option<Vec<_>>>()
                {
                    let mut acc = vec![qlinalg::Q::zero(); len];
                    for v in q_vecs {
                        for (dst, val) in acc.iter_mut().zip(v) {
                            *dst += val;
                        }
                    }
                    let items = rational_vector_nodes(cx.graph, acc);
                    return Some(list(cx.graph, &items));
                }
                let mut iter = vecs.into_iter();
                let mut acc = iter.next()?;
                for b in iter {
                    for (x, y) in acc.iter_mut().zip(b) {
                        *x = add(cx.graph, &[*x, y]);
                    }
                }
                let mut rows = vec![acc];
                normalise_entries(cx, &mut rows);
                Some(list(cx.graph, &rows[0]))
            },
            | Request::Smul
                if operand(cx.graph, arg(1)?).is_some_and(|o| matches!(o, Operand::Vector(_))) =>
            {
                let c = arg(0)?;
                let v = vector(cx.graph, arg(1)?)?;
                if let (Some(qc), Some(qv)) = (
                    cx.graph.number_of(c).and_then(Number::to_rational),
                    rational_vector(cx.graph, &v),
                ) {
                    let scaled: Vec<qlinalg::Q> = qv.into_iter().map(|x| &qc * x).collect();
                    let items = rational_vector_nodes(cx.graph, scaled);
                    return Some(list(cx.graph, &items));
                }
                let scaled: Vec<NodeId> = v.iter().map(|&e| mul(cx.graph, &[c, e])).collect();
                Some(list(cx.graph, &scaled))
            },
            | Request::Madd => {
                if let Some(sparse_args) = args
                    .iter()
                    .map(|&a| Broadcast::as_sparse(cx.graph, a))
                    .collect::<Option<Vec<NodeId>>>()
                    && !sparse_args.is_empty()
                {
                    let mut acc = sparse_args[0];
                    for &next in &sparse_args[1..] {
                        acc = request(cx.graph, "sp_add", &[acc, next])?;
                    }
                    return Some(acc);
                }
                let mut mats = Vec::with_capacity(args.len());
                mats.push(matrix(cx.graph, arg(0)?)?);
                let rows = mats[0].len();
                let cols = mats[0].first().map_or(0, Vec::len);
                for &next in args.get(1..)? {
                    let b = matrix(cx.graph, next)?;
                    if b.len() != rows || b.first().map_or(0, Vec::len) != cols {
                        return None;
                    }
                    mats.push(b);
                }
                if let Some(mut q_mats) = mats
                    .iter()
                    .map(|m| rational_matrix(cx.graph, m))
                    .collect::<Option<Vec<_>>>()
                {
                    let mut acc = q_mats.remove(0);
                    let grain =
                        if crate::execution::should_split_work(rows, cols.saturating_mul(64))
                            || crate::execution::should_split(rows, 48)
                        {
                            crate::execution::choose_chunk_size(rows, 8)
                        } else {
                            usize::MAX
                        };
                    for other in q_mats {
                        par::for_each_mut(&mut acc, grain, |i, row| {
                            for (dst, src) in row.iter_mut().zip(&other[i]) {
                                if !src.is_zero() {
                                    *dst += src;
                                }
                            }
                        });
                    }
                    return Some(rational_matrix_term(cx.graph, acc));
                }
                let mut iter = mats.into_iter();
                let mut acc = iter.next()?;
                for b in iter {
                    for (row, other) in acc.iter_mut().zip(&b) {
                        for (x, &y) in row.iter_mut().zip(other) {
                            *x = add(cx.graph, &[*x, y]);
                        }
                    }
                }
                normalise_entries(cx, &mut acc);
                Some(matrix_term(cx.graph, &acc))
            },
            | Request::Smul => {
                let c = arg(0)?;
                if let Some(sp) = Broadcast::as_sparse(cx.graph, arg(1)?) {
                    return request(cx.graph, "sp_scale", &[c, sp]);
                }
                let m = matrix(cx.graph, arg(1)?)?;
                if let (Some(qc), Some(mut qm)) = (
                    cx.graph.number_of(c).and_then(Number::to_rational),
                    rational_matrix(cx.graph, &m),
                ) {
                    let rows = qm.len();
                    let cols = qm.first().map_or(0, Vec::len);
                    let grain =
                        if crate::execution::should_split_work(rows, cols.saturating_mul(64))
                            || crate::execution::should_split(rows, 48)
                        {
                            crate::execution::choose_chunk_size(rows, 8)
                        } else {
                            usize::MAX
                        };
                    par::for_each_mut(&mut qm, grain, |_, row| {
                        for val in row {
                            if !val.is_zero() {
                                *val = &*val * &qc;
                            }
                        }
                    });
                    return Some(rational_matrix_term(cx.graph, qm));
                }
                let scaled: Vec<Vec<NodeId>> = m
                    .iter()
                    .map(|row| row.iter().map(|&e| mul(cx.graph, &[c, e])).collect())
                    .collect();
                Some(matrix_term(cx.graph, &scaled))
            },
            | Request::Transpose => {
                if let Some(sp) = Broadcast::as_sparse(cx.graph, arg(0)?) {
                    return request(cx.graph, "sp_transpose", &[sp]);
                }
                let m = matrix(cx.graph, arg(0)?)?;
                Some(matrix_term(cx.graph, &transpose(&m)))
            },
            | Request::Identity => {
                let n = dense_axis(cx.graph, arg(0)?, "identity", 0)?;
                if n.saturating_mul(n) > MAX_DENSE_MATRIX_ENTRIES {
                    return crate::kernel::diag::fail_in(
                        "identity",
                        crate::kernel::diag::DiagKind::Domain,
                        Some(0),
                        format_args!(
                            "identity({n}) exceeds the {MAX_DENSE_MATRIX_ENTRIES}-entry limit"
                        ),
                    );
                }
                let rows = identity_rows(cx.graph, n);
                Some(matrix_term(cx.graph, &rows))
            },
            | Request::Zeros => {
                let r = dense_axis(cx.graph, arg(0)?, "zeros", 0)?;
                let c = dense_axis(cx.graph, arg(1)?, "zeros", 1)?;
                if r.saturating_mul(c) > MAX_DENSE_MATRIX_ENTRIES {
                    return crate::kernel::diag::fail_in(
                        "zeros",
                        crate::kernel::diag::DiagKind::Domain,
                        Some(1),
                        format_args!(
                            "zeros({r}, {c}) exceeds the {MAX_DENSE_MATRIX_ENTRIES}-entry limit"
                        ),
                    );
                }
                let zero = cx.graph.int(0);
                Some(matrix_term(cx.graph, &vec![vec![zero; c]; r]))
            },
            | Request::Dims => {
                if let Some(sp) = Broadcast::as_sparse(cx.graph, arg(0)?) {
                    return request(cx.graph, "sp_dims", &[sp]);
                }
                let m = matrix(cx.graph, arg(0)?)?;
                let rows = cx.graph.int(i64::try_from(m.len()).ok()?);
                let cols = cx
                    .graph
                    .int(i64::try_from(m.first().map_or(0, Vec::len)).ok()?);
                Some(list(cx.graph, &[rows, cols]))
            },
            | Request::Det => {
                if let Some(sp) = Broadcast::as_sparse(cx.graph, arg(0)?) {
                    return request(cx.graph, "sp_det", &[sp]);
                }
                let m = matrix(cx.graph, arg(0)?)?;
                determinant(cx, &m)
            },
            | Request::Trace => {
                let m = matrix(cx.graph, arg(0)?)?;
                if m.iter().any(|r| r.len() != m.len()) {
                    return None;
                }
                let diagonal: Vec<NodeId> = (0..m.len()).map(|i| m[i][i]).collect();
                Some(add(cx.graph, &diagonal))
            },
            | Request::Rank => {
                if let Some(sp) = Broadcast::as_sparse(cx.graph, arg(0)?) {
                    return request(cx.graph, "sp_rank", &[sp]);
                }
                let m = matrix(cx.graph, arg(0)?)?;
                if let Some(exact) = rational_matrix(cx.graph, &m) {
                    let cols = exact.first().map_or(0, Vec::len);
                    let r = qlinalg::rank(&exact, cols);
                    return Some(cx.graph.int(i64::try_from(r).ok()?));
                }
                let (_, pivots, _) = reduce(cx, &m)?;
                Some(cx.graph.int(i64::try_from(pivots.len()).ok()?))
            },
            | Request::Inverse => {
                let m = matrix(cx.graph, arg(0)?)?;
                let inv = inverse(cx, &m)?;
                Some(matrix_term(cx.graph, &inv))
            },
            | Request::Rref => {
                let m = matrix(cx.graph, arg(0)?)?;
                if let Some(mut exact) = rational_matrix(cx.graph, &m) {
                    let rows = exact.len();
                    let cols = exact.first().map_or(0, Vec::len);
                    qlinalg::rref(&mut exact, cols);
                    exact.resize(rows, qlinalg::zeros(cols));
                    return Some(rational_matrix_term(cx.graph, exact));
                }
                let (reduced, _, _) = reduce(cx, &m)?;
                Some(matrix_term(cx.graph, &reduced))
            },
            | Request::Nullspace => {
                if let Some(sp) = Broadcast::as_sparse(cx.graph, arg(0)?) {
                    return request(cx.graph, "sp_nullspace", &[sp]);
                }
                let m = matrix(cx.graph, arg(0)?)?;
                let basis = nullspace(cx, &m)?;
                let vectors: Vec<NodeId> = basis.iter().map(|v| list(cx.graph, v)).collect();
                Some(list(cx.graph, &vectors))
            },
            | Request::Linsolve => {
                if let Some(sp) = Broadcast::as_sparse(cx.graph, arg(0)?) {
                    return request(cx.graph, "sp_solve", &[sp, arg(1)?]);
                }
                let a = matrix(cx.graph, arg(0)?)?;
                let b = vector(cx.graph, arg(1)?)?;
                if b.len() != a.len() {
                    return None;
                }
                let rows = a.len();
                let cols = a.first().map_or(0, Vec::len);
                if let (Some(qa), Some(qb)) =
                    (rational_matrix(cx.graph, &a), rational_vector(cx.graph, &b))
                {
                    if rows == cols
                        && rows >= 6
                        && let Some(sol) = qlinalg::solve_dixon(&qa, &qb)
                    {
                        let items = rational_vector_nodes(cx.graph, sol);
                        return Some(list(cx.graph, &items));
                    }
                    let mut aug: qlinalg::QMat = qa
                        .into_iter()
                        .zip(qb)
                        .map(|(mut row, bi)| {
                            row.push(bi);
                            row
                        })
                        .collect();
                    let pivots = qlinalg::rref(&mut aug, cols + 1);
                    if pivots.contains(&cols) {
                        return Some(list(cx.graph, &[]));
                    }
                    if pivots.len() == cols {
                        let sol: Vec<qlinalg::Q> = aug
                            .into_iter()
                            .take(cols)
                            .map(|mut row| row.pop().unwrap_or_else(qlinalg::Q::zero))
                            .collect();
                        let items = rational_vector_nodes(cx.graph, sol);
                        return Some(list(cx.graph, &items));
                    }
                    let mut is_pivot = vec![false; cols];
                    for &p in &pivots {
                        if p < cols {
                            is_pivot[p] = true;
                        }
                    }
                    let mut solution = vec![cx.graph.int(0); cols];
                    let mut free_params = Vec::new();
                    let mut parameter = 0_usize;
                    for (col, &piv) in is_pivot.iter().enumerate() {
                        if !piv {
                            parameter += 1;
                            let sym = cx.graph.sym(&format!("t{parameter}"));
                            solution[col] = sym;
                            free_params.push((col, sym));
                        }
                    }
                    for (row, &p) in pivots.iter().enumerate() {
                        let mut terms = Vec::new();
                        if !aug[row][cols].is_zero() {
                            terms.push(rational_node(cx.graph, &aug[row][cols]));
                        }
                        for &(free_col, sym) in &free_params {
                            let coeff = &aug[row][free_col];
                            if !coeff.is_zero() {
                                let neg_coeff = -coeff;
                                let coeff_node = rational_node(cx.graph, &neg_coeff);
                                terms.push(mul(cx.graph, &[coeff_node, sym]));
                            }
                        }
                        solution[p] = if terms.is_empty() {
                            cx.graph.int(0)
                        } else {
                            let value = add(cx.graph, &terms);
                            cx.simplify(value)
                        };
                    }
                    return Some(list(cx.graph, &solution));
                }
                let augmented: Vec<Vec<NodeId>> = a
                    .iter()
                    .zip(&b)
                    .map(|(row, &bi)| row.iter().copied().chain([bi]).collect())
                    .collect();
                let (reduced, pivots, _) = reduce(cx, &augmented)?;
                if pivots.contains(&cols) {
                    // A pivot in the right-hand column: inconsistent.
                    return Some(list(cx.graph, &[]));
                }
                // Free columns become parameters `t1, t2, ...`.
                let mut solution = vec![cx.graph.int(0); cols];
                let mut parameter = 0;
                for col in (0..cols).filter(|c| !pivots.contains(c)) {
                    parameter += 1;
                    solution[col] = cx.graph.sym(&format!("t{parameter}"));
                }
                for (row, &p) in pivots.iter().enumerate() {
                    let mut terms = vec![reduced[row][cols]];
                    for col in (0..cols).filter(|c| !pivots.contains(c)) {
                        let product = mul(cx.graph, &[reduced[row][col], solution[col]]);
                        terms.push(neg(cx.graph, product));
                    }
                    let value = add(cx.graph, &terms);
                    solution[p] = cx.simplify(value);
                }
                Some(list(cx.graph, &solution))
            },
            | Request::Charpoly => {
                let m = matrix(cx.graph, arg(0)?)?;
                charpoly(cx, &m, arg(1)?)
            },
            | Request::Eigenvals => {
                let m = matrix(cx.graph, arg(0)?)?;
                let Some(values) = eigenvalues(cx, &m) else {
                    return numeric_eigenvalues(cx, &m);
                };
                let mut flat = Vec::new();
                for (value, multiplicity) in values {
                    flat.extend(std::iter::repeat_n(value, multiplicity));
                }
                let out = list(cx.graph, &flat);
                Some(cx.simplify(out))
            },
            | Request::Eigenvects => {
                let m = matrix(cx.graph, arg(0)?)?;
                eigenvectors(cx, &m)
            },
            | Request::Lu => {
                let m = matrix(cx.graph, arg(0)?)?;
                lu(cx, &m)
            },
            | Request::Qr => {
                let m = matrix(cx.graph, arg(0)?)?;
                qr(cx, &m)
            },
            | Request::Svd => {
                let m = matrix(cx.graph, arg(0)?)?;
                svd(cx.graph, &m).or_else(|| symbolic_svd(cx, &m))
            },
            | Request::Dot => {
                let (a, b) = (vector(cx.graph, arg(0)?)?, vector(cx.graph, arg(1)?)?);
                if a.len() != b.len() {
                    return None;
                }
                if let (Some(qa), Some(qb)) =
                    (rational_vector(cx.graph, &a), rational_vector(cx.graph, &b))
                {
                    let mut sum = qlinalg::Q::zero();
                    for (x, y) in qa.iter().zip(&qb) {
                        if !x.is_zero() && !y.is_zero() {
                            sum += x * y;
                        }
                    }
                    return Some(cx.graph.num(Number::rat(sum)));
                }
                Some(dot(cx.graph, &a, &b))
            },
            | Request::Cross => {
                let (a, b) = (vector(cx.graph, arg(0)?)?, vector(cx.graph, arg(1)?)?);
                let (&[a1, a2, a3], &[b1, b2, b3]) = (a.as_slice(), b.as_slice()) else {
                    return None;
                };
                let component = |g: &mut Graph, p: NodeId, q: NodeId, r: NodeId, s: NodeId| {
                    let first = mul(g, &[p, q]);
                    let second = mul(g, &[r, s]);
                    let second = neg(g, second);
                    add(g, &[first, second])
                };
                let c1 = component(cx.graph, a2, b3, a3, b2);
                let c2 = component(cx.graph, a3, b1, a1, b3);
                let c3 = component(cx.graph, a1, b2, a2, b1);
                Some(list(cx.graph, &[c1, c2, c3]))
            },
            | Request::Norm => {
                match operand(cx.graph, arg(0)?)? {
                    | Operand::Vector(v) => {
                        let squared = dot(cx.graph, &v, &v);
                        sqrt(cx.graph, squared)
                    },
                    | Operand::Matrix(m) => {
                        let flat: Vec<NodeId> = m.into_iter().flatten().collect();
                        let squared = dot(cx.graph, &flat, &flat);
                        sqrt(cx.graph, squared)
                    },
                }
            },
            | Request::Normalize => {
                let v = vector(cx.graph, arg(0)?)?;
                let squared = dot(cx.graph, &v, &v);
                let length = sqrt(cx.graph, squared)?;
                let inverse = reciprocal(cx.graph, length);
                let scaled: Vec<NodeId> = v.iter().map(|&e| mul(cx.graph, &[e, inverse])).collect();
                Some(list(cx.graph, &scaled))
            },
            | Request::Angle => {
                let (a, b) = (vector(cx.graph, arg(0)?)?, vector(cx.graph, arg(1)?)?);
                if a.len() != b.len() {
                    return None;
                }
                let ab = dot(cx.graph, &a, &b);
                let aa = dot(cx.graph, &a, &a);
                let bb = dot(cx.graph, &b, &b);
                if cx.is_zero(aa) || cx.is_zero(bb) {
                    return None;
                }
                let product = mul(cx.graph, &[aa, bb]);
                let length = sqrt(cx.graph, product)?;
                let inverse = reciprocal(cx.graph, length);
                let cosine = mul(cx.graph, &[ab, inverse]);
                request(cx.graph, "acos", &[cosine])
            },
            | Request::Project => {
                // projection of a onto b
                let (a, b) = (vector(cx.graph, arg(0)?)?, vector(cx.graph, arg(1)?)?);
                let ab = dot(cx.graph, &a, &b);
                let bb = dot(cx.graph, &b, &b);
                let inverse = reciprocal(cx.graph, bb);
                let scale = mul(cx.graph, &[ab, inverse]);
                let scaled: Vec<NodeId> = b.iter().map(|&e| mul(cx.graph, &[scale, e])).collect();
                Some(list(cx.graph, &scaled))
            },
            | Request::Outer => {
                let (a, b) = (vector(cx.graph, arg(0)?)?, vector(cx.graph, arg(1)?)?);
                if let (Some(qa), Some(qb)) =
                    (rational_vector(cx.graph, &a), rational_vector(cx.graph, &b))
                {
                    let rows: qlinalg::QMat = qa
                        .iter()
                        .map(|x| qb.iter().map(|y| x * y).collect())
                        .collect();
                    return Some(rational_matrix_term(cx.graph, rows));
                }
                let rows: Vec<Vec<NodeId>> = a
                    .iter()
                    .map(|&x| b.iter().map(|&y| mul(cx.graph, &[x, y])).collect())
                    .collect();
                Some(matrix_term(cx.graph, &rows))
            },
            | Request::Grad => {
                let vars = vector(cx.graph, arg(1)?)?;
                let f = arg(0)?;
                let mut components = Vec::with_capacity(vars.len());
                for &x in &vars {
                    components.push(derivative_simplified(cx, f, x)?);
                }
                Some(list(cx.graph, &components))
            },
            | Request::Div => {
                let (field, vars) = (vector(cx.graph, arg(0)?)?, vector(cx.graph, arg(1)?)?);
                if field.len() != vars.len() {
                    return None;
                }
                let mut terms = Vec::with_capacity(vars.len());
                for (&f, &x) in field.iter().zip(&vars) {
                    terms.push(derivative_simplified(cx, f, x)?);
                }
                Some(add(cx.graph, &terms))
            },
            | Request::Curl => {
                let (field, vars) = (vector(cx.graph, arg(0)?)?, vector(cx.graph, arg(1)?)?);
                let (&[fx, fy, fz], &[x, y, z]) = (field.as_slice(), vars.as_slice()) else {
                    return None;
                };
                let d = |cx: &mut Cx<'_>, f: NodeId, v: NodeId| derivative_simplified(cx, f, v);
                let pairs = [(fz, y, fy, z), (fx, z, fz, x), (fy, x, fx, y)];
                let mut components = Vec::with_capacity(3);
                for (p, u, q, w) in pairs {
                    let first = d(cx, p, u)?;
                    let second = d(cx, q, w)?;
                    let second = neg(cx.graph, second);
                    components.push(add(cx.graph, &[first, second]));
                }
                Some(list(cx.graph, &components))
            },
            | Request::Laplacian => {
                let vars = vector(cx.graph, arg(1)?)?;
                let f = arg(0)?;
                let mut terms = Vec::with_capacity(vars.len());
                for &x in &vars {
                    let first = derivative_simplified(cx, f, x)?;
                    terms.push(derivative_simplified(cx, first, x)?);
                }
                Some(add(cx.graph, &terms))
            },
            | Request::Jacobian => {
                let (field, vars) = (vector(cx.graph, arg(0)?)?, vector(cx.graph, arg(1)?)?);
                let mut rows = Vec::with_capacity(field.len());
                for &f in &field {
                    let mut row = Vec::with_capacity(vars.len());
                    for &x in &vars {
                        row.push(derivative_simplified(cx, f, x)?);
                    }
                    rows.push(row);
                }
                Some(matrix_term(cx.graph, &rows))
            },
            | Request::Hessian => {
                let vars = vector(cx.graph, arg(1)?)?;
                let f = arg(0)?;
                let mut rows = Vec::with_capacity(vars.len());
                for &x in &vars {
                    let first = derivative_simplified(cx, f, x)?;
                    let mut row = Vec::with_capacity(vars.len());
                    for &y in &vars {
                        row.push(derivative_simplified(cx, first, y)?);
                    }
                    rows.push(row);
                }
                Some(matrix_term(cx.graph, &rows))
            },
            | Request::Directional => {
                let vars = vector(cx.graph, arg(1)?)?;
                let direction = vector(cx.graph, arg(2)?)?;
                if direction.len() != vars.len() {
                    return None;
                }
                let f = arg(0)?;
                let mut gradient = Vec::with_capacity(vars.len());
                for &x in &vars {
                    gradient.push(derivative_simplified(cx, f, x)?);
                }
                let squared = dot(cx.graph, &direction, &direction);
                let length = sqrt(cx.graph, squared)?;
                let inverse = reciprocal(cx.graph, length);
                let projection = dot(cx.graph, &gradient, &direction);
                Some(mul(cx.graph, &[projection, inverse]))
            },
            | Request::LineIntegral | Request::LineIntegralVec => {
                // f(r(t)) |r'(t)| dt, or F(r(t)) . r'(t) dt
                let (integrand, curve_node, t, a, b) =
                    (arg(0)?, arg(1)?, arg(2)?, arg(3)?, arg(4)?);
                let curve = vector(cx.graph, curve_node)?;
                let (tangent, length) = speed(cx, &curve, t)?;
                let coordinates = coordinate_symbols(cx.graph, curve.len());
                let substitute = |graph: &mut Graph, mut term: NodeId| {
                    for (&symbol, &value) in coordinates.iter().zip(&curve) {
                        term = graph.substitute(term, symbol, value);
                    }
                    term
                };
                let body = if self.request == Request::LineIntegral {
                    let along = substitute(cx.graph, integrand);
                    mul(cx.graph, &[along, length])
                } else {
                    let field = vector(cx.graph, integrand)?;
                    let along: Vec<NodeId> =
                        field.iter().map(|&f| substitute(cx.graph, f)).collect();
                    dot(cx.graph, &along, &tangent)
                };
                let body = cx.simplify(body);
                request(cx.graph, "defint", &[body, t, a, b])
            },
            | Request::SurfaceIntegral => {
                // f(r(u, v)) |r_u x r_v| du dv
                let surface = vector(cx.graph, arg(1)?)?;
                let (u, v) = (arg(2)?, arg(3)?);
                if surface.len() != 3 {
                    return None;
                }
                let mut ru = Vec::with_capacity(3);
                let mut rv = Vec::with_capacity(3);
                for &c in &surface {
                    ru.push(derivative_simplified(cx, c, u)?);
                    rv.push(derivative_simplified(cx, c, v)?);
                }
                let ru_node = list(cx.graph, &ru);
                let rv_node = list(cx.graph, &rv);
                let normal = Self {
                    op: self.op,
                    request: Request::Cross,
                }
                .compute(cx, &[ru_node, rv_node])?;
                let normal = vector(cx.graph, normal)?;
                let squared = dot(cx.graph, &normal, &normal);
                let squared = cx.simplify(squared);
                let area = sqrt(cx.graph, squared)?;
                let coordinates = coordinate_symbols(cx.graph, 3);
                let mut along = arg(0)?;
                for (&symbol, &value) in coordinates.iter().zip(&surface) {
                    along = cx.graph.substitute(along, symbol, value);
                }
                let body = mul(cx.graph, &[along, area]);
                let body = cx.simplify(body);
                let inner = request(cx.graph, "defint", &[body, u, arg(4)?, arg(5)?])?;
                request(cx.graph, "defint", &[inner, v, arg(6)?, arg(7)?])
            },
            | Request::VolumeIntegral => {
                // volume_integral(f, list(x, y, z), list(list(x0, x1), ...))
                // Outer-first convention: `vars[0]` is outermost, `vars[n - 1]` is innermost,
                // matching standard iterated integral notation `int_{x0}^{x1} ... int_{z0}^{z1} f dz ... dx`.
                let vars = vector(cx.graph, arg(1)?)?;
                let bounds = matrix(cx.graph, arg(2)?)?;
                if bounds.len() != vars.len() || bounds.iter().any(|b| b.len() != 2) {
                    return None;
                }
                for (i, limits) in bounds.iter().enumerate() {
                    for &inner_var in &vars[i..] {
                        if let Some(sym) = cx.graph.as_symbol(inner_var)
                            && (cx.graph.depends_on(cx.graph.find(limits[0]), sym)
                                || cx.graph.depends_on(cx.graph.find(limits[1]), sym))
                        {
                            return None;
                        }
                    }
                }
                let mut body = arg(0)?;
                for (&x, limits) in vars.iter().zip(&bounds).rev() {
                    body = request(cx.graph, "defint", &[body, x, limits[0], limits[1]])?;
                }
                Some(body)
            },
        }
    }
}

/// The coordinate symbols `x, y, z` (or `x1..xn` beyond three) that
/// integrands of curve and surface integrals are written in.
fn coordinate_symbols(
    graph: &mut Graph,
    n: usize,
) -> Vec<NodeId> {
    if n <= 3 {
        ["x", "y", "z"]
            .iter()
            .take(n)
            .map(|name| graph.sym(name))
            .collect()
    } else {
        (1..=n).map(|k| graph.sym(&format!("x{k}"))).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rules::testing::eval;
    use crate::rules::testing::numeric;
    use crate::rules::testing::reduce_with;
    use crate::rules::testing::simplify;

    fn run(src: &str) -> String {
        simplify(&[linalg()], src)
    }

    #[test]
    fn matrix_products_and_sums_require_two_operands() {
        for name in ["matmul", "madd"] {
            for args in ["", "list(1, 2)", "list(list(1, 2))"] {
                let call = format!("{name}({args})");
                assert!(!reduce_with(&[linalg()], &call, &[]).1, "{call}");
            }
        }
    }

    #[test]
    fn arithmetic() {
        assert_eq!(
            run("matmul(list(list(1, 2), list(3, 4)), list(list(0, 1), list(1, 0)))"),
            "list(list(2, 1), list(4, 3))"
        );
        assert_eq!(
            run("madd(list(list(1, 2)), list(list(a, b)))"),
            "list(list(a + 1, b + 2))"
        );
        assert_eq!(run("smul(2, list(list(1, x)))"), "list(list(2, 2*x))");
        assert_eq!(
            run("transpose(list(list(1, 2, 3), list(4, 5, 6)))"),
            "list(list(1, 4), list(2, 5), list(3, 6))"
        );
        assert_eq!(run("identity(2)"), "list(list(1, 0), list(0, 1))");
        assert_eq!(run("trace(list(list(a, b), list(c, d)))"), "a + d");
        let (text, reduced) = reduce_with(
            &[linalg()],
            "matmul(list(list(1, 2)), list(list(1, 2)))",
            &[],
        );
        assert!(!reduced, "shapes do not match: {text}");
    }

    #[test]
    fn determinants_inverses_and_rank() {
        assert_eq!(run("det(list(list(1, 2), list(3, 4)))"), "-2");
        assert_eq!(run("det(list(list(a, b), list(c, d)))"), "a*d - b*c");
        assert_eq!(
            run("det(list(list(2, 0, 1), list(1, 3, 2), list(1, 1, 2)))"),
            "6"
        );
        assert_eq!(run("det(list(list(1, 2), list(2, 4)))"), "0");
        assert_eq!(
            run("inverse(list(list(1, 2), list(3, 4)))"),
            "list(list(-2, 1), list(3/2, -1/2))"
        );
        assert_eq!(
            run("inverse(list(list(a, 0), list(0, b)))"),
            "list(list(1/a, 0), list(0, 1/b))"
        );
        let (text, reduced) =
            reduce_with(&[linalg()], "inverse(list(list(1, 2), list(2, 4)))", &[]);
        assert!(!reduced, "a singular matrix has no inverse: {text}");
        assert_eq!(
            run("rank(list(list(1, 2, 3), list(2, 4, 6), list(1, 0, 1)))"),
            "2"
        );
        assert_eq!(
            run("rref(list(list(1, 2, 3), list(4, 5, 6)))"),
            "list(list(1, 0, -1), list(0, 1, 2))"
        );
        assert_eq!(
            run("nullspace(list(list(1, 2, 3), list(4, 5, 6)))"),
            "list(list(1, -2, 1))"
        );
    }

    #[test]
    fn inverse_times_matrix_is_identity() {
        let a = "list(list(2, 1, 1), list(1, 3, 2), list(1, 0, 0))";
        assert_eq!(
            run(&format!("matmul(inverse({a}), {a})")),
            "list(list(1, 0, 0), list(0, 1, 0), list(0, 0, 1))"
        );
        let s = "list(list(a, 1), list(1, a))";
        assert_eq!(
            run(&format!("matmul({s}, inverse({s}))")),
            "list(list(1, 0), list(0, 1))"
        );
    }

    #[test]
    fn linear_systems() {
        assert_eq!(
            run("linsolve(list(list(2, 1), list(1, 3)), list(3, 5))"),
            "list(4/5, 7/5)"
        );
        assert_eq!(
            run("linsolve(list(list(1, 1), list(1, 1)), list(1, 2))"),
            "list()"
        );
        assert_eq!(
            run("linsolve(list(list(a, 0), list(0, b)), list(1, 1))"),
            "list(1/a, 1/b)"
        );
        assert_eq!(
            run("linsolve(list(list(1, 1, 1)), list(3))"),
            "list(3 - t1 - t2, t1, t2)"
        );
        assert_eq!(
            run("dims(list(list(1, 2, 3), list(4, 5, 6)))"),
            "list(2, 3)"
        );
    }

    #[test]
    fn eigen() {
        assert_eq!(
            run("charpoly(list(list(1, 2), list(3, 4)), l)"),
            "l^2 - 5*l - 2"
        );
        assert_eq!(run("eigenvals(list(list(2, 0), list(0, 3)))"), "list(2, 3)");
        assert_eq!(run("eigenvals(list(list(2, 1), list(1, 2)))"), "list(1, 3)");
        assert_eq!(run("eigenvals(list(list(1, 1), list(0, 1)))"), "list(1, 1)");
        // x^5 - x - 1.5 has no closed-form roots: the companion matrix with
        // a float entry falls back to the QR algorithm.
        let quintic = run(
            "eigenvals(list(list(0, 0, 0, 0, 1.5), list(1, 0, 0, 0, 1), list(0, 1, 0, 0, 0), list(0, 0, 1, 0, 0), list(0, 0, 0, 1, 0)))",
        );
        assert!(
            quintic.starts_with("list(") && quintic.contains("1.22171074511"),
            "{quintic}"
        );
        assert_eq!(quintic.matches('I').count(), 4, "{quintic}");
        assert_eq!(
            run("eigenvects(list(list(2, 1), list(1, 2)))"),
            "list(list(1, 1, list(list(-1, 1))), list(3, 1, list(list(1, 1))))"
        );
        // Symbolic entries.
        assert_eq!(
            run("charpoly(list(list(a, b), list(b, a)), l)"),
            "a^2 - 2*a*l - b^2 + l^2"
        );
    }

    #[test]
    fn decompositions() {
        // P A = L U must hold.
        let a = "list(list(0, 2, 1), list(1, 1, 0), list(2, 1, 3))";
        let lu = run(&format!("lu({a})"));
        let check = run(
            &format!("madd(matmul(item0, {a}), smul(-1, matmul(item1, item2)))")
                .replace("item0", &part(&lu, 0))
                .replace("item1", &part(&lu, 1))
                .replace("item2", &part(&lu, 2)),
        );
        assert_eq!(
            check, "list(list(0, 0, 0), list(0, 0, 0), list(0, 0, 0))",
            "{lu}"
        );
        // A = Q R with orthonormal Q.
        let qr = run("qr(list(list(3, 1), list(4, 2)))");
        let product = run(&format!("matmul({}, {})", part(&qr, 0), part(&qr, 1)));
        assert_eq!(product, "list(list(3, 1), list(4, 2))", "{qr}");
        // Numeric SVD: singular values of diag(3, -2).
        let svd = run("svd(list(list(3.0, 0.0), list(0.0, -2.0)))");
        let values = part(&svd, 1);
        assert!(values.contains('3') && values.contains('2'), "{svd}");
        // Exact input: the symbolic SVD keeps exact singular values.
        let exact = run("svd(list(list(3, 0), list(0, -2)))");
        let values = part(&exact, 1);
        assert!(
            !exact.contains('.') && values.contains('3') && values.contains('2'),
            "{exact}"
        );
        assert_eq!(values, "list(3, 2)", "{exact}");
    }

    /// The `index`-th top-level item of a `list(...)` text.
    fn part(
        text: &str,
        index: usize,
    ) -> String {
        let inner = text
            .strip_prefix("list(")
            .and_then(|s| s.strip_suffix(')'))
            .unwrap_or("");
        let mut depth = 0_i32;
        let mut start = 0;
        let mut items = Vec::new();
        for (i, ch) in inner.char_indices() {
            match ch {
                | '(' => depth += 1,
                | ')' => depth -= 1,
                | ',' if depth == 0 => {
                    items.push(inner[start..i].trim().to_owned());
                    start = i + 1;
                },
                | _ => {},
            }
        }
        items.push(inner[start..].trim().to_owned());
        items.get(index).cloned().unwrap_or_default()
    }

    #[test]
    fn vectors() {
        assert_eq!(run("dot(list(1, 2, 3), list(4, 5, 6))"), "32");
        assert_eq!(run("cross(list(1, 0, 0), list(0, 1, 0))"), "list(0, 0, 1)");
        assert_eq!(run("norm(list(3, 4))"), "5");
        assert_eq!(run("normalize(list(3, 4))"), "list(3/5, 4/5)");
        assert_eq!(run("angle(list(1, 0), list(0, 1))"), "1/2*pi");
        assert_eq!(run("project(list(1, 1), list(2, 0))"), "list(1, 0)");
        assert_eq!(
            run("outer(list(1, 2), list(3, 4))"),
            "list(list(3, 4), list(6, 8))"
        );
    }

    #[test]
    fn vector_calculus() {
        assert_eq!(run("grad(x^2*y + z, list(x, y, z))"), "list(2*x*y, x^2, 1)");
        assert_eq!(run("div(list(x, y^2, z*x), list(x, y, z))"), "x + 2*y + 1");
        assert_eq!(run("curl(list(-y, x, 0), list(x, y, z))"), "list(0, 0, 2)");
        assert_eq!(run("laplacian(x^2 + y^2 + z^2, list(x, y, z))"), "6");
        assert_eq!(
            run("jacobian(list(x*y, x + y), list(x, y))"),
            "list(list(y, x), list(1, 1))"
        );
        assert_eq!(
            run("hessian(x^2*y, list(x, y))"),
            "list(list(2*y, 2*x), list(2*x, 0))"
        );
        assert_eq!(
            run("directional(x^2 + y^2, list(x, y), list(3, 4))"),
            "6/5*x + 8/5*y"
        );
        // div curl = 0 and curl grad = 0 for any field.
        assert_eq!(
            run("div(curl(list(x*y*z, sin(x)*y, exp(z)*x), list(x, y, z)), list(x, y, z))"),
            "0"
        );
        assert_eq!(
            run("curl(grad(x^2*sin(y)*z, list(x, y, z)), list(x, y, z))"),
            "list(0, 0, 0)"
        );
    }

    #[test]
    fn integrals_over_curves_surfaces_and_volumes() {
        // Arc length of the unit circle.
        let (value, _) = numeric(
            &[linalg()],
            "line_integral(1, list(cos(t), sin(t)), t, 0, 2*pi)",
            &[],
            1e-10,
        );
        assert!((value - 2.0 * std::f64::consts::PI).abs() < 1e-9, "{value}");
        // Work of F = (-y, x) around the unit circle: 2 pi.
        assert_eq!(
            run("line_integral_vec(list(-y, x), list(cos(t), sin(t)), t, 0, 2*pi)"),
            "2*pi"
        );
        // Area of the unit sphere.
        let (value, _) = numeric(
            &[linalg()],
            "surface_integral(1, list(sin(u)*cos(v), sin(u)*sin(v), cos(u)), u, v, 0, pi, 0, 2*pi)",
            &[],
            1e-8,
        );
        assert!((value - 4.0 * std::f64::consts::PI).abs() < 1e-6, "{value}");
        assert_eq!(
            run("volume_integral(x*y*z, list(x, y, z), list(list(0, 1), list(0, 2), list(0, 3)))"),
            "9/2"
        );
        // Outer-first triangle: 0 < x < 1, 0 < y < x -> area = 1/2.
        assert_eq!(
            run("volume_integral(1, list(x, y), list(list(0, 1), list(0, x)))"),
            "1/2"
        );
        // Outer bound depending on an inner variable must be rejected (not reduced).
        let (rejected, reduced) = reduce_with(
            &[linalg()],
            "volume_integral(1, list(x, y), list(list(0, y), list(0, 1)))",
            &[],
        );
        assert!(
            !reduced && rejected.starts_with("volume_integral("),
            "{rejected}"
        );
        let _ = eval;
    }
}

// Exact matrix functions and factorisations: Jordan normal form, matrix
// exponentials, powers and arbitrary functions of a matrix, minimal
// polynomial, Cayley–Hamilton, pseudo-inverse and least squares, LDL and
// Cholesky, Smith and Hermite normal forms over the integers, spaces of a
// matrix, Kronecker products and special matrices.
//
// Entries may be exact rationals or symbolic terms; the algorithms use the
// same zero-testing arithmetic as `rref` and `det`, so the results are
// exact for generic symbolic entries.
//
// | operator | value |
// |---|---|
// | `kron(A, B)` | the Kronecker product |
// | `diag(list(d1, ...))`, `vandermonde(list(x1, ...))`, `hilbert(n)`, `companion(p, x)` | special matrices (`companion` of a monic-normalised polynomial) |
// | `adjugate(A)`, `cofactors(A)` | the adjugate (classical adjoint) and the matrix of cofactors |
// | `colspace(A)`, `rowspace(A)`, `left_nullspace(A)` | bases, as lists of vectors |
// | `pinv(A)` | the Moore–Penrose pseudo-inverse, from a full-rank factorisation `A = C R` |
// | `lstsq(A, b)` | the minimum-norm least-squares solution `pinv(A) b` |
// | `minpoly(A, l)` | the minimal polynomial in `l` (from the first linear dependence among the powers of `A`) |
// | `matpoly(p, x, A)` | the polynomial `p(x)` evaluated at the matrix `A` (Horner) |
// | `cayley_hamilton(A)` | the characteristic polynomial evaluated at `A`: the zero matrix |
// | `jordan(A)` | `list(P, J)` with `A = P J P^-1` and `J` in Jordan normal form (eigenvalues that have a closed form) |
// | `jordan_blocks(A)` | `list(list(eigenvalue, size), ...)` |
// | `matfun(f, x, A)` | `f(A)` for an expression `f` in `x`: `P f(J) P^-1` with the derivative entries `f^(k)(λ)/k!` in each Jordan block |
// | `matexp(A, t)` | `exp(A t)` (the matrix exponential), exact via the Jordan form |
// | `mpow(A, n)` | the matrix power: repeated squaring for an integer `n` (negative via the inverse), the Jordan form for a symbolic `n` |
// | `matsqrt(A)` | a square root through `matfun(sqrt(x), x, A)` |
// | `spectral(A)` | `list(list(eigenvalue, projector), ...)` for a diagonalisable matrix: `A = Σ λ P_λ` |
// | `ldl(A)` | `list(L, D)` with `A = L diag(D) Lᵀ` for a symmetric matrix with non-vanishing pivots |
// | `cholesky(A)` | `L` with `A = L Lᵀ` (positive pivots; for symbolic pivots they are assumed positive) |
// | `orthogonalize(vs)`, `orthonormalize(vs)` | Gram–Schmidt on a list of vectors (dependent vectors dropped) |
// | `smith(A)` | `list(U, D, V)` with `U A V = D` the Smith normal form of an integer matrix, `U` and `V` unimodular |
// | `invariant_factors(A)` | the non-zero diagonal of the Smith normal form |
// | `hermite_form(A)` | `list(H, U)` with `U A = H` the row-style Hermite normal form of an integer matrix |
// | `is_symmetric(A)`, `is_orthogonal(A)`, `is_positive_definite(A)` | truth values (the last for exact rational matrices, by Sylvester's criterion) |

type Mat = Vec<Vec<NodeId>>;

/// Largest matrix the Jordan machinery accepts.
const MAX_JORDAN: usize = 12;

fn square(m: &[Vec<NodeId>]) -> bool {
    m.iter().all(|r| r.len() == m.len()) && !m.is_empty()
}

fn zero_matrix(
    graph: &mut Graph,
    rows: usize,
    cols: usize,
) -> Mat {
    let zero = graph.int(0);
    vec![vec![zero; cols]; rows]
}

/// `a b` with simplified entries.
fn product(
    cx: &mut Cx<'_>,
    a: &[Vec<NodeId>],
    b: &[Vec<NodeId>],
) -> Option<Mat> {
    let inner = a.first().map_or(0, Vec::len);
    if inner != b.len() {
        return None;
    }
    if let (Some(qa), Some(qb)) = (rational_matrix(cx.graph, a), rational_matrix(cx.graph, b)) {
        let prod = qlinalg::matmul(&qa, &qb);
        return Some(rational_matrix_to_nodes(cx.graph, prod));
    }
    let mut out = matmul(cx.graph, a, b)?;
    for row in &mut out {
        for entry in row.iter_mut() {
            *entry = normal(cx, *entry);
        }
    }
    Some(out)
}

fn sum(
    cx: &mut Cx<'_>,
    a: &[Vec<NodeId>],
    b: &[Vec<NodeId>],
    sign: i64,
) -> Option<Mat> {
    if a.len() != b.len() {
        return None;
    }
    if let (Some(mut qa), Some(qb)) = (rational_matrix(cx.graph, a), rational_matrix(cx.graph, b)) {
        for (ra, rb) in qa.iter_mut().zip(&qb) {
            if ra.len() != rb.len() {
                return None;
            }
            if sign == 1 {
                for (x, y) in ra.iter_mut().zip(rb) {
                    *x += y;
                }
            } else if sign == -1 {
                for (x, y) in ra.iter_mut().zip(rb) {
                    *x -= y;
                }
            } else {
                let s = qlinalg::q(sign);
                for (x, y) in ra.iter_mut().zip(rb) {
                    *x += &s * y;
                }
            }
        }
        return Some(rational_matrix_to_nodes(cx.graph, qa));
    }
    let factor = cx.graph.int(sign);
    let mut out = Vec::with_capacity(a.len());
    for (ra, rb) in a.iter().zip(b) {
        if ra.len() != rb.len() {
            return None;
        }
        let mut row = Vec::with_capacity(ra.len());
        for (&x, &y) in ra.iter().zip(rb) {
            let scaled = mul(cx.graph, &[factor, y]);
            let total = add(cx.graph, &[x, scaled]);
            row.push(normal(cx, total));
        }
        out.push(row);
    }
    Some(out)
}

fn scale(
    cx: &mut Cx<'_>,
    factor: NodeId,
    a: &[Vec<NodeId>],
) -> Mat {
    if let (Some(qf), Some(mut qa)) = (
        cx.graph.number_of(factor).and_then(Number::to_rational),
        rational_matrix(cx.graph, a),
    ) {
        for row in &mut qa {
            for val in row {
                if !val.is_zero() {
                    *val = &*val * &qf;
                }
            }
        }
        return rational_matrix_to_nodes(cx.graph, qa);
    }
    a.iter()
        .map(|row| {
            row.iter()
                .map(|&e| {
                    let p = mul(cx.graph, &[factor, e]);
                    normal(cx, p)
                })
                .collect()
        })
        .collect()
}

fn shifted(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
    value: NodeId,
) -> Mat {
    let minus = neg(cx.graph, value);
    let mut out = m.to_vec();
    for (i, row) in out.iter_mut().enumerate() {
        if let Some(entry) = row.get_mut(i) {
            let total = add(cx.graph, &[*entry, minus]);
            *entry = normal(cx, total);
        }
    }
    out
}

fn rank_of(
    cx: &mut Cx<'_>,
    rows: &[Vec<NodeId>],
) -> Option<usize> {
    if rows.is_empty() {
        return Some(0);
    }
    if let Some(exact) = rational_matrix(cx.graph, rows) {
        let cols = exact.first().map_or(0, Vec::len);
        return Some(qlinalg::rank(&exact, cols));
    }
    let (_, pivots, _) = reduce(cx, rows)?;
    Some(pivots.len())
}

fn apply(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
    v: &[NodeId],
) -> Vec<NodeId> {
    if let (Some(qm), Some(qv)) = (rational_matrix(cx.graph, m), rational_vector(cx.graph, v))
        && qm.first().is_none_or(|r| r.len() == qv.len())
    {
        return rational_vector_nodes(cx.graph, qlinalg::matvec(&qm, &qv));
    }
    m.iter()
        .map(|row| {
            let terms: Vec<NodeId> = row
                .iter()
                .zip(v)
                .map(|(&a, &b)| mul(cx.graph, &[a, b]))
                .collect();
            let total = add(cx.graph, &terms);
            normal(cx, total)
        })
        .collect()
}

// ----------------------------------------------------------------------
// Jordan normal form
// ----------------------------------------------------------------------

struct Block {
    value: NodeId,
    /// Chain vectors `p_1, ..., p_s` with `(A - λ) p_1 = 0`, `(A - λ) p_k = p_{k-1}`.
    chain: Vec<Vec<NodeId>>,
}

fn jordan_blocks(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
) -> Option<Vec<Block>> {
    let n = m.len();
    if !square(m) || n > MAX_JORDAN {
        return None;
    }
    let values = eigenvalues(cx, m)?;
    let mut blocks = Vec::new();
    for (value, multiplicity) in values {
        let shift = shifted(cx, m, value);
        // Kernels of N^k until the dimension reaches the multiplicity.
        let mut kernels: Vec<Vec<Vec<NodeId>>> = Vec::new();
        let mut power = identity_rows(cx.graph, n);
        let mut dims = vec![0_usize];
        loop {
            power = product(cx, &shift, &power)?;
            let basis = eigen_nullspace(cx, &power)?;
            let dim = basis.len();
            kernels.push(basis);
            dims.push(dim);
            if dim >= multiplicity || kernels.len() > multiplicity {
                break;
            }
        }
        if dims.last().copied() != Some(multiplicity) {
            return None;
        }
        let top_size = kernels.len();
        // at_least[k] = number of blocks of size >= k (1-based; at_least[top+1] = 0).
        let mut at_least = vec![0_usize; top_size + 2];
        for k in 1..=top_size {
            at_least[k] = dims[k] - dims[k - 1];
        }
        let mut tops: Vec<(usize, Vec<NodeId>)> = Vec::new();
        for size in (1..=top_size).rev() {
            let exact = at_least[size] - at_least[size + 1];
            if exact == 0 {
                continue;
            }
            // The span already accounted for inside ker N^size.
            let mut current: Vec<Vec<NodeId>> = if size >= 2 {
                kernels[size - 2].clone()
            } else {
                Vec::new()
            };
            for (bigger, top) in &tops {
                let mut image = top.clone();
                for _ in 0..(bigger - size) {
                    image = apply(cx, &shift, &image);
                }
                current.push(image);
            }
            let mut rank = rank_of(cx, &current)?;
            let mut chosen = 0;
            for candidate in kernels[size - 1].clone() {
                if chosen == exact {
                    break;
                }
                current.push(candidate.clone());
                let new_rank = rank_of(cx, &current)?;
                if new_rank > rank {
                    rank = new_rank;
                    tops.push((size, candidate));
                    chosen += 1;
                } else {
                    current.pop();
                }
            }
            if chosen != exact {
                return None;
            }
        }
        for (size, top) in tops {
            let mut chain = Vec::with_capacity(size);
            let mut v = top;
            for _ in 0..size {
                chain.push(v.clone());
                v = apply(cx, &shift, &v);
            }
            chain.reverse();
            blocks.push(Block { value, chain });
        }
    }
    Some(blocks)
}

/// `(P, blocks)`: the columns of `P` are the chains, block after block.
fn jordan_basis(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
) -> Option<(Mat, Vec<Block>)> {
    let blocks = jordan_blocks(cx, m)?;
    let n = m.len();
    let mut columns: Vec<Vec<NodeId>> = Vec::with_capacity(n);
    for block in &blocks {
        columns.extend(block.chain.iter().cloned());
    }
    if columns.len() != n {
        return None;
    }
    Some((transpose(&columns), blocks))
}

fn jordan_matrix(
    cx: &mut Cx<'_>,
    n: usize,
    blocks: &[Block],
) -> Mat {
    let mut j = zero_matrix(cx.graph, n, n);
    let one = cx.graph.int(1);
    let mut at = 0;
    for block in blocks {
        let size = block.chain.len();
        for k in 0..size {
            j[at + k][at + k] = block.value;
            if k + 1 < size {
                j[at + k][at + k + 1] = one;
            }
        }
        at += size;
    }
    j
}

fn jordan(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
) -> Option<NodeId> {
    let (p, blocks) = jordan_basis(cx, m)?;
    let j = jordan_matrix(cx, m.len(), &blocks);
    let (p, j) = (matrix_term(cx.graph, &p), matrix_term(cx.graph, &j));
    Some(list(cx.graph, &[p, j]))
}

fn jordan_block_list(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
) -> Option<NodeId> {
    let blocks = jordan_blocks(cx, m)?;
    let mut items = Vec::new();
    for block in &blocks {
        let size = cx.graph.int(i64::try_from(block.chain.len()).ok()?);
        items.push(list(cx.graph, &[block.value, size]));
    }
    Some(list(cx.graph, &items))
}

fn has_zero_division(
    graph: &Graph,
    node: NodeId,
) -> bool {
    if graph.op(node) == core::POW
        && let &[base, exp] = graph.children(node)
        && graph.number_of(base).is_some_and(Number::is_zero)
        && graph.number_of(exp).is_some_and(|n| n.to_f64() <= 0.0)
    {
        return true;
    }
    graph
        .children(node)
        .iter()
        .any(|&c| has_zero_division(graph, c))
}

/// `f(A)` where `f` is an expression in the symbol `x`.
fn matrix_function(
    cx: &mut Cx<'_>,
    f: NodeId,
    x: NodeId,
    m: &[Vec<NodeId>],
) -> Option<Mat> {
    let n = m.len();
    let (p, blocks) = jordan_basis(cx, m)?;
    let inverse_p = inverse(cx, &p)?;
    // Derivatives f^(k)(x) / k! as needed.
    let largest = blocks.iter().map(|b| b.chain.len()).max()?;
    let mut derivatives = vec![f];
    for _ in 1..largest {
        let last = *derivatives.last()?;
        let d = derivative(cx.graph, last, x)?;
        derivatives.push(cx.simplify(d));
    }
    let mut middle = zero_matrix(cx.graph, n, n);
    let mut at = 0;
    for block in &blocks {
        let size = block.chain.len();
        let mut factorial = BigInt::one();
        let mut entries = Vec::with_capacity(size);
        for (k, &d) in derivatives.iter().enumerate().take(size) {
            if k > 0 {
                factorial *= k;
            }
            let value = cx.graph.substitute(d, x, block.value);
            if has_zero_division(cx.graph, value) {
                return None;
            }
            let divisor = cx.graph.num(Number::rat(BigRational::new(
                BigInt::one(),
                factorial.clone(),
            )));
            let term = mul(cx.graph, &[divisor, value]);
            let entry = normal(cx, term);
            if has_zero_division(cx.graph, entry) {
                return None;
            }
            entries.push(entry);
        }
        for row in 0..size {
            middle[at + row][at + row..at + size].copy_from_slice(&entries[..size - row]);
        }
        at += size;
    }
    let left = product(cx, &p, &middle)?;
    product(cx, &left, &inverse_p)
}

fn fresh(cx: &mut Cx<'_>) -> NodeId {
    let s = cx.graph.interner_mut().fresh_symbol("x");
    cx.graph.symbol_node(s)
}

fn matrix_exponential(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
    t: NodeId,
) -> Option<Mat> {
    if m.len() == 2 && m[0].len() == 2 && m[1].len() == 2 {
        let tr_sum = add(cx.graph, &[m[0][0], m[1][1]]);
        let tr = cx.simplify(tr_sum);
        let det_a = {
            let ad = mul(cx.graph, &[m[0][0], m[1][1]]);
            let bc = mul(cx.graph, &[m[0][1], m[1][0]]);
            let neg_bc = neg(cx.graph, bc);
            let det_sum = add(cx.graph, &[ad, neg_bc]);
            cx.simplify(det_sum)
        };
        let four = cx.graph.int(4);
        let tr2 = mul(cx.graph, &[tr, tr]);
        let four_det = mul(cx.graph, &[four, det_a]);
        let det4 = neg(cx.graph, four_det);
        let disc_sum = add(cx.graph, &[tr2, det4]);
        let disc = cx.simplify(disc_sum);
        if let Some(n) = cx.graph.number_of(disc)
            && n.to_f64() < 0.0
        {
            let half = cx.graph.num(Number::fraction(1, 2)?);
            let alpha_prod = mul(cx.graph, &[tr, half]);
            let alpha = cx.simplify(alpha_prod);
            let neg_disc_raw = neg(cx.graph, disc);
            let neg_disc = cx.simplify(neg_disc_raw);
            let sqrt_neg_disc = sqrt(cx.graph, neg_disc)?;
            let beta_prod = mul(cx.graph, &[sqrt_neg_disc, half]);
            let beta = cx.simplify(beta_prod);
            let alpha_t_prod = mul(cx.graph, &[alpha, t]);
            let alpha_t = cx.simplify(alpha_t_prod);
            let beta_t_prod = mul(cx.graph, &[beta, t]);
            let beta_t = cx.simplify(beta_t_prod);
            let exp_at = request(cx.graph, "exp", &[alpha_t])?;
            let cos_bt = request(cx.graph, "cos", &[beta_t])?;
            let sin_bt = request(cx.graph, "sin", &[beta_t])?;
            let inv_beta = reciprocal(cx.graph, beta);
            let coeff_prod = mul(cx.graph, &[sin_bt, inv_beta]);
            let coeff = cx.simplify(coeff_prod);
            let shifted_m = shifted(cx, m, alpha);
            let eye2 = identity_rows(cx.graph, 2);
            let term1 = scale(cx, cos_bt, &eye2);
            let term2 = scale(cx, coeff, &shifted_m);
            let inner = sum(cx, &term1, &term2, 1)?;
            return Some(scale(cx, exp_at, &inner));
        }
    }
    let x = fresh(cx);
    let argument = mul(cx.graph, &[x, t]);
    let f = request(cx.graph, "exp", &[argument])?;
    matrix_function(cx, f, x, m)
}

fn integer_power_q(
    m: &[Vec<qlinalg::Q>],
    exponent: u64,
) -> qlinalg::QMat {
    let mut result = qlinalg::identity(m.len());
    let mut base = m.to_vec();
    let mut e = exponent;
    while e > 0 {
        if e & 1 == 1 {
            result = qlinalg::matmul(&result, &base);
        }
        e >>= 1;
        if e > 0 {
            base = qlinalg::matmul(&base, &base);
        }
    }
    result
}

fn integer_power(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
    exponent: u64,
) -> Option<Mat> {
    if let Some(exact) = rational_matrix(cx.graph, m) {
        return Some(rational_matrix_to_nodes(
            cx.graph,
            integer_power_q(&exact, exponent),
        ));
    }
    let mut result = identity_rows(cx.graph, m.len());
    let mut base = m.to_vec();
    let mut e = exponent;
    while e > 0 {
        if e & 1 == 1 {
            result = product(cx, &result, &base)?;
        }
        e >>= 1;
        if e > 0 {
            base = product(cx, &base, &base)?;
        }
    }
    Some(result)
}

fn matrix_power(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
    exponent: NodeId,
) -> Option<Mat> {
    if let Some(e) = cx.graph.number_of(exponent).and_then(Number::to_i64) {
        let magnitude = Some(e.unsigned_abs()).filter(|&v| v <= 100_000)?;
        if let Some(exact) = rational_matrix(cx.graph, m) {
            if !square(m) {
                return None;
            }
            let base = if e >= 0 {
                exact
            } else {
                qlinalg::inverse(&exact)?
            };
            return Some(rational_matrix_to_nodes(
                cx.graph,
                integer_power_q(&base, magnitude),
            ));
        }
        if e >= 0 {
            return integer_power(cx, m, magnitude);
        }
        let inv = inverse(cx, m)?;
        return integer_power(cx, &inv, magnitude);
    }
    let x = fresh(cx);
    let f = cx.graph.node(core::POW, &[x, exponent]);
    matrix_function(cx, f, x, m)
}

fn spectral(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
) -> Option<NodeId> {
    let n = m.len();
    let values = eigenvalues(cx, m)?;
    let mut items = Vec::new();
    for (value, multiplicity) in values {
        let shift = shifted(cx, m, value);
        let basis = eigen_nullspace(cx, &shift)?;
        if basis.len() != multiplicity {
            // Defective: no spectral decomposition into projectors.
            return None;
        }
        let left_basis = eigen_nullspace(cx, &transpose(&shift))?;
        if left_basis.len() != multiplicity {
            return None;
        }
        // P = V (W^T V)^-1 W^T with right eigenvectors V and left eigenvectors W.
        let v = transpose(&basis);
        let gram = product(cx, &left_basis, &v)?;
        let gram_inverse = inverse(cx, &gram)?;
        let left = product(cx, &v, &gram_inverse)?;
        let projector = product(cx, &left, &left_basis)?;
        debug_assert_eq!(projector.len(), n);
        let projector = matrix_term(cx.graph, &projector);
        items.push(list(cx.graph, &[value, projector]));
    }
    Some(list(cx.graph, &items))
}

// ----------------------------------------------------------------------
// Polynomials of matrices
// ----------------------------------------------------------------------

fn flatten(m: &[Vec<NodeId>]) -> Vec<NodeId> {
    m.iter().flatten().copied().collect()
}

#[allow(clippy::single_call_fn, reason = "factored helper for readability")]
fn minpoly_q(m: &[Vec<qlinalg::Q>]) -> Option<Vec<qlinalg::Q>> {
    let n = m.len();
    let mut basis: Vec<(Vec<qlinalg::Q>, usize, Vec<qlinalg::Q>)> = Vec::with_capacity(n);
    let mut power = qlinalg::identity(n);

    for k in 0..=n {
        let mut v: Vec<qlinalg::Q> = power.iter().flatten().cloned().collect();
        let mut combo = vec![qlinalg::Q::zero(); k + 1];
        combo[k] = qlinalg::Q::one();

        for (e_vec, p_col, e_combo) in &basis {
            if v[*p_col].is_zero() {
                continue;
            }
            let f = std::mem::take(&mut v[*p_col]);
            for (dst, src) in v[*p_col + 1..].iter_mut().zip(&e_vec[*p_col + 1..]) {
                if !src.is_zero() {
                    *dst -= &f * src;
                }
            }
            for (dst, src) in combo.iter_mut().zip(e_combo) {
                if !src.is_zero() {
                    *dst -= &f * src;
                }
            }
        }

        let Some(pivot_idx) = v.iter().position(|x| !x.is_zero()) else {
            return Some(combo);
        };
        if k == n {
            return None;
        }
        let inv = v[pivot_idx].recip();
        v[pivot_idx] = qlinalg::Q::one();
        for x in &mut v[pivot_idx + 1..] {
            if !x.is_zero() {
                *x = &*x * &inv;
            }
        }
        for c in &mut combo {
            if !c.is_zero() {
                *c = &*c * &inv;
            }
        }
        basis.push((v, pivot_idx, combo));
        power = qlinalg::matmul(m, &power);
    }
    None
}

fn minimal_polynomial(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
    l: NodeId,
) -> Option<NodeId> {
    let n = m.len();
    if !square(m) {
        return None;
    }
    if let Some(exact) = rational_matrix(cx.graph, m) {
        let coeffs = minpoly_q(&exact)?;
        return univariate_poly_term(cx, coeffs, l);
    }
    let mut powers: Vec<Mat> = vec![identity_rows(cx.graph, n)];
    for k in 1..=n {
        let next = product(cx, m, &powers[k - 1])?;
        powers.push(next);
        // Columns are the flattened powers I, A, ..., A^k.
        let columns: Vec<Vec<NodeId>> = powers.iter().map(|p| flatten(p)).collect();
        let rows = transpose(&columns);
        let basis = nullspace(cx, &rows)?;
        if let Some(dependency) = basis.first() {
            let lead = *dependency.last()?;
            let mut terms = Vec::new();
            for (power, &c) in dependency.iter().enumerate() {
                let inverse_lead = reciprocal(cx.graph, lead);
                let coefficient = mul(cx.graph, &[c, inverse_lead]);
                let coefficient = normal(cx, coefficient);
                let exponent = cx.graph.int(i64::try_from(power).ok()?);
                let raised = cx.graph.node(core::POW, &[l, exponent]);
                terms.push(mul(cx.graph, &[coefficient, raised]));
            }
            let total = add(cx.graph, &terms);
            return Some(cx.simplify(total));
        }
    }
    None
}

fn horner_mat_q(
    m: &[Vec<qlinalg::Q>],
    coeffs: &[qlinalg::Q],
) -> qlinalg::QMat {
    let n = m.len();
    let mut acc = vec![qlinalg::zeros(n); n];
    for c in coeffs.iter().rev() {
        acc = qlinalg::matmul(&acc, m);
        if !c.is_zero() {
            for (i, row) in acc.iter_mut().enumerate() {
                row[i] += c;
            }
        }
    }
    acc
}

/// `p(A)` for a polynomial `p` in `x`, by Horner's rule on the
/// coefficients of `p`.
fn matrix_polynomial(
    cx: &mut Cx<'_>,
    p: NodeId,
    x: NodeId,
    m: &[Vec<NodeId>],
) -> Option<Mat> {
    let n = m.len();
    if !square(m) {
        return None;
    }
    let mut gens = crate::rules::poly::repr::Gens::default();
    let gx = gens.index(cx.graph, x);
    let poly = crate::rules::poly::repr::from_term(
        cx.graph,
        &mut gens,
        p,
        crate::rules::poly::repr::Limits::default(),
    )?;
    // Coefficients by repeated differentiation at zero: c_k = p^(k)(0)/k!.
    let mut coefficients = Vec::new();
    let mut current = poly;
    let zero = cx.graph.int(0);
    let mut factorial = BigInt::one();
    let mut order = 0_u32;
    while !current.is_zero() {
        if order > 0 {
            factorial *= order;
        }
        let term = crate::rules::poly::repr::to_term(cx.graph, &gens, &current);
        let at_zero = cx.graph.substitute(term, x, zero);
        let divisor = cx.graph.num(Number::rat(BigRational::new(
            BigInt::one(),
            factorial.clone(),
        )));
        let value = mul(cx.graph, &[divisor, at_zero]);
        coefficients.push(cx.simplify(value));
        current = current.derivative(gx);
        order += 1;
    }
    if let (Some(exact), Some(q_coeffs)) = (
        rational_matrix(cx.graph, m),
        rational_vector(cx.graph, &coefficients),
    ) {
        return Some(rational_matrix_to_nodes(
            cx.graph,
            horner_mat_q(&exact, &q_coeffs),
        ));
    }
    let identity = identity_rows(cx.graph, n);
    let mut acc = zero_matrix(cx.graph, n, n);
    for &c in coefficients.iter().rev() {
        acc = product(cx, &acc, m)?;
        let c_identity = scale(cx, c, &identity);
        acc = sum(cx, &acc, &c_identity, 1)?;
    }
    Some(acc)
}

// ----------------------------------------------------------------------
// Pseudo-inverse and friends
// ----------------------------------------------------------------------

fn pinv_q(m: &[Vec<qlinalg::Q>]) -> Option<qlinalg::QMat> {
    let rows = m.len();
    let cols = m.first().map_or(0, Vec::len);
    if rows == 0 || cols == 0 {
        return Some(vec![qlinalg::zeros(rows); cols]);
    }
    let mut r = m.to_vec();
    let pivots = qlinalg::rref(&mut r, cols);
    if pivots.is_empty() {
        return Some(vec![qlinalg::zeros(rows); cols]);
    }
    if pivots.len() == rows && rows == cols {
        return qlinalg::inverse(m);
    }
    if pivots.len() == cols {
        let at = qlinalg::transpose(m, cols);
        let ata = qlinalg::matmul(&at, m);
        return qlinalg::solve_mat(&ata, cols, &at);
    }
    if pivots.len() == rows {
        let at = qlinalg::transpose(m, cols);
        let aat = qlinalg::matmul(m, &at);
        let sol = qlinalg::solve_mat(&aat, rows, m)?;
        return Some(qlinalg::transpose(&sol, cols));
    }
    let c: qlinalg::QMat = m
        .iter()
        .map(|row| pivots.iter().map(|&p| row[p].clone()).collect())
        .collect();
    let ct = qlinalg::transpose(&c, pivots.len());
    let rt = qlinalg::transpose(&r, cols);
    let rrt = qlinalg::matmul(&r, &rt);
    let ctc = qlinalg::matmul(&ct, &c);
    let rrt_inv = qlinalg::inverse(&rrt)?;
    let ctc_inv = qlinalg::inverse(&ctc)?;
    let left = qlinalg::matmul(&rt, &rrt_inv);
    let right = qlinalg::matmul(&ctc_inv, &ct);
    Some(qlinalg::matmul(&left, &right))
}

fn pseudo_inverse(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
) -> Option<Mat> {
    if let Some(exact) = rational_matrix(cx.graph, m) {
        return Some(rational_matrix_to_nodes(cx.graph, pinv_q(&exact)?));
    }
    let rows = m.len();
    let cols = m.first().map_or(0, Vec::len);
    let (reduced, pivots, _) = reduce(cx, m)?;
    if pivots.is_empty() {
        return Some(zero_matrix(cx.graph, cols, rows));
    }
    // A = C R with C the pivot columns and R the non-zero rows of rref(A).
    let c: Mat = (0..rows)
        .map(|i| pivots.iter().map(|&p| m[i][p]).collect())
        .collect();
    let r: Mat = reduced.into_iter().take(pivots.len()).collect();
    let (ct, rt) = (transpose(&c), transpose(&r));
    let rrt = product(cx, &r, &rt)?;
    let ctc = product(cx, &ct, &c)?;
    let (rrt_inverse, ctc_inverse) = (inverse(cx, &rrt)?, inverse(cx, &ctc)?);
    let left = product(cx, &rt, &rrt_inverse)?;
    let middle = product(cx, &left, &ctc_inverse)?;
    product(cx, &middle, &ct)
}

fn colspace(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
) -> Option<Vec<Vec<NodeId>>> {
    if let Some(exact) = rational_matrix(cx.graph, m) {
        let cols = exact.first().map_or(0, Vec::len);
        let mut work = exact;
        let pivots = qlinalg::rref(&mut work, cols);
        return Some(
            pivots
                .iter()
                .map(|&p| m.iter().map(|row| row[p]).collect())
                .collect(),
        );
    }
    let (_, pivots, _) = reduce(cx, m)?;
    Some(
        pivots
            .iter()
            .map(|&p| m.iter().map(|row| row[p]).collect())
            .collect(),
    )
}

fn rowspace(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
) -> Option<Vec<Vec<NodeId>>> {
    if let Some(mut exact) = rational_matrix(cx.graph, m) {
        let cols = exact.first().map_or(0, Vec::len);
        qlinalg::rref(&mut exact, cols);
        return Some(rational_matrix_to_nodes(cx.graph, exact));
    }
    let (reduced, pivots, _) = reduce(cx, m)?;
    Some(reduced.into_iter().take(pivots.len()).collect())
}

fn ldl_q(m: &[Vec<qlinalg::Q>]) -> Option<(qlinalg::QMat, Vec<qlinalg::Q>)> {
    let n = m.len();
    let mut l = qlinalg::identity(n);
    let mut d: Vec<qlinalg::Q> = Vec::with_capacity(n);
    for j in 0..n {
        let mut value = m[j][j].clone();
        for (k, dk) in d.iter().enumerate() {
            let ljk = &l[j][k];
            if !ljk.is_zero() {
                value -= ljk * ljk * dk;
            }
        }
        if value.is_zero() {
            return None;
        }
        let inv_d = value.recip();
        d.push(value);
        for i in j + 1..n {
            let mut entry = m[i][j].clone();
            for (k, dk) in d.iter().enumerate().take(j) {
                let lik = &l[i][k];
                let ljk = &l[j][k];
                if !lik.is_zero() && !ljk.is_zero() {
                    entry -= lik * ljk * dk;
                }
            }
            if !entry.is_zero() {
                l[i][j] = entry * &inv_d;
            }
        }
    }
    Some((l, d))
}

fn ldl(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
) -> Option<(Mat, Vec<NodeId>)> {
    let n = m.len();
    if !square(m) {
        return None;
    }
    if let Some(exact) = rational_matrix(cx.graph, m) {
        let (l, d) = ldl_q(&exact)?;
        return Some((
            rational_matrix_to_nodes(cx.graph, l),
            rational_vector_nodes(cx.graph, d),
        ));
    }
    let mut l = identity_rows(cx.graph, n);
    let mut d: Vec<NodeId> = Vec::with_capacity(n);
    for j in 0..n {
        // d_j = a_jj - Σ_k l_jk² d_k
        let mut value = m[j][j];
        for (k, &dk) in d.iter().enumerate() {
            let square = mul(cx.graph, &[l[j][k], l[j][k], dk]);
            let negated = neg(cx.graph, square);
            value = add(cx.graph, &[value, negated]);
        }
        let value = normal(cx, value);
        if (Terms { cx }).is_zero(&value) {
            return None;
        }
        d.push(value);
        for i in j + 1..n {
            let mut entry = m[i][j];
            for (k, &dk) in d.iter().enumerate().take(j) {
                let t = mul(cx.graph, &[l[i][k], l[j][k], dk]);
                let negated = neg(cx.graph, t);
                entry = add(cx.graph, &[entry, negated]);
            }
            let inverse_d = reciprocal(cx.graph, value);
            let scaled = mul(cx.graph, &[entry, inverse_d]);
            l[i][j] = normal(cx, scaled);
        }
    }
    Some((l, d))
}

fn is_symmetric_q(m: &[Vec<qlinalg::Q>]) -> bool {
    let n = m.len();
    if n == 0 || m.iter().any(|r| r.len() != n) {
        return false;
    }
    for (i, row) in m.iter().enumerate() {
        for (j, entry) in row.iter().enumerate().skip(i + 1) {
            if *entry != m[j][i] {
                return false;
            }
        }
    }
    true
}

fn is_symmetric(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
) -> bool {
    if !square(m) {
        return false;
    }
    if let Some(exact) = rational_matrix(cx.graph, m) {
        return is_symmetric_q(&exact);
    }
    for (i, row) in m.iter().enumerate() {
        for (j, &entry) in row.iter().enumerate().skip(i + 1) {
            let negated = neg(cx.graph, m[j][i]);
            let difference = add(cx.graph, &[entry, negated]);
            if !cx.is_zero(difference) {
                return false;
            }
        }
    }
    true
}

fn cholesky(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
) -> Option<Mat> {
    if let Some(exact) = rational_matrix(cx.graph, m) {
        if !is_symmetric_q(&exact) {
            return None;
        }
        let (l_q, d_q) = ldl_q(&exact)?;
        if d_q.iter().any(|dj| !dj.is_positive()) {
            return None;
        }
        let mut l = rational_matrix_to_nodes(cx.graph, l_q);
        let d_nodes = rational_vector_nodes(cx.graph, d_q);
        for (j, &dj) in d_nodes.iter().enumerate() {
            let root = sqrt(cx.graph, dj)?;
            let root = cx.simplify(root);
            for row in &mut l {
                if !cx.is_zero(row[j]) {
                    let scaled = mul(cx.graph, &[row[j], root]);
                    row[j] = normal(cx, scaled);
                }
            }
        }
        return Some(l);
    }
    if !is_symmetric(cx, m) {
        return None;
    }
    let (mut l, d) = ldl(cx, m)?;
    for (j, &dj) in d.iter().enumerate() {
        if let Some(q) = cx.graph.number_of(dj).and_then(Number::to_rational)
            && !q.is_positive()
        {
            return None;
        }
        let root = sqrt(cx.graph, dj)?;
        let root = cx.simplify(root);
        for row in &mut l {
            let scaled = mul(cx.graph, &[row[j], root]);
            row[j] = normal(cx, scaled);
        }
    }
    Some(l)
}

#[allow(clippy::single_call_fn, reason = "factored helper for readability")]
fn gram_schmidt_q(vectors: &[Vec<qlinalg::Q>]) -> Vec<Vec<qlinalg::Q>> {
    let mut basis: Vec<Vec<qlinalg::Q>> = Vec::new();
    let mut squares: Vec<qlinalg::Q> = Vec::new();
    for v in vectors {
        let mut w = v.clone();
        for (b, bb) in basis.iter().zip(&squares) {
            let mut numerator = qlinalg::Q::zero();
            for (vi, bi) in v.iter().zip(b) {
                if !vi.is_zero() && !bi.is_zero() {
                    numerator += vi * bi;
                }
            }
            if !numerator.is_zero() {
                let coeff = numerator / bb;
                for (wi, bi) in w.iter_mut().zip(b) {
                    if !bi.is_zero() {
                        *wi -= &coeff * bi;
                    }
                }
            }
        }
        let mut length_sq = qlinalg::Q::zero();
        for wi in &w {
            if !wi.is_zero() {
                length_sq += wi * wi;
            }
        }
        if !length_sq.is_zero() {
            basis.push(w);
            squares.push(length_sq);
        }
    }
    basis
}

/// Gram–Schmidt on vectors (orthogonal, or orthonormal), dropping the
/// dependent ones.
fn gram_schmidt(
    cx: &mut Cx<'_>,
    vectors: &[Vec<NodeId>],
    normalise: bool,
) -> Option<Vec<Vec<NodeId>>> {
    if !normalise
        && let Some(q_vecs) = vectors
            .iter()
            .map(|v| rational_vector(cx.graph, v))
            .collect::<Option<Vec<_>>>()
    {
        return Some(rational_matrix_to_nodes(cx.graph, gram_schmidt_q(&q_vecs)));
    }
    let mut basis: Vec<Vec<NodeId>> = Vec::new();
    let mut squares: Vec<NodeId> = Vec::new();
    for v in vectors {
        let mut w = v.clone();
        for (b, &bb) in basis.iter().zip(&squares) {
            let numerator = dot_ext(cx, v, b);
            let inverse_bb = reciprocal(cx.graph, bb);
            let coefficient = mul(cx.graph, &[numerator, inverse_bb]);
            let coefficient = normal(cx, coefficient);
            for (wi, &bi) in w.iter_mut().zip(b) {
                let t = mul(cx.graph, &[coefficient, bi]);
                let negated = neg(cx.graph, t);
                let total = add(cx.graph, &[*wi, negated]);
                *wi = normal(cx, total);
            }
        }
        let length_squared = dot_ext(cx, &w, &w);
        if cx.is_zero(length_squared) {
            continue;
        }
        if normalise {
            let root = sqrt(cx.graph, length_squared)?;
            let root = cx.simplify(root);
            let inverse_root = reciprocal(cx.graph, root);
            let unit: Vec<NodeId> = w
                .iter()
                .map(|&wi| {
                    let p = mul(cx.graph, &[wi, inverse_root]);
                    normal(cx, p)
                })
                .collect();
            let one = cx.graph.int(1);
            basis.push(unit);
            squares.push(one);
        } else {
            basis.push(w);
            squares.push(length_squared);
        }
    }
    Some(basis)
}

fn dot_ext(
    cx: &mut Cx<'_>,
    a: &[NodeId],
    b: &[NodeId],
) -> NodeId {
    let terms: Vec<NodeId> = a
        .iter()
        .zip(b)
        .map(|(&x, &y)| mul(cx.graph, &[x, y]))
        .collect();
    let total = add(cx.graph, &terms);
    normal(cx, total)
}

// ----------------------------------------------------------------------
// Integer normal forms
// ----------------------------------------------------------------------

type Ints = Vec<Vec<BigInt>>;

fn integer_matrix(
    graph: &mut Graph,
    node: NodeId,
) -> Option<Ints> {
    let m = matrix(graph, node)?;
    m.iter()
        .map(|row| {
            row.iter()
                .map(|&e| {
                    match graph.number_of(e)? {
                        | Number::Int(v) => Some(v.clone()),
                        | _ => None,
                    }
                })
                .collect()
        })
        .collect()
}

fn integer_identity(n: usize) -> Ints {
    (0..n)
        .map(|i| (0..n).map(|j| BigInt::from(i32::from(i == j))).collect())
        .collect()
}

fn integers_to_term(
    graph: &mut Graph,
    m: &Ints,
) -> NodeId {
    let rows: Mat = m
        .iter()
        .map(|r| {
            r.iter()
                .map(|v| graph.num(Number::Int(v.clone())))
                .collect()
        })
        .collect();
    matrix_term(graph, &rows)
}

fn row_sub(
    m: &mut Ints,
    target: usize,
    source: usize,
    factor: &BigInt,
) {
    let source_row = m[source].clone();
    for (value, s) in m[target].iter_mut().zip(&source_row) {
        *value -= factor * s;
    }
}

fn col_sub(
    m: &mut Ints,
    target: usize,
    source: usize,
    factor: &BigInt,
) {
    for row in m.iter_mut() {
        let s = row[source].clone();
        row[target] -= factor * s;
    }
}

fn floor_div(
    a: &BigInt,
    b: &BigInt,
) -> BigInt {
    num_integer::Integer::div_floor(a, b)
}

/// Smith normal form `U A V = D` with unimodular `U`, `V`.
fn smith(a: &Ints) -> (Ints, Ints, Ints) {
    let rows = a.len();
    let cols = a.first().map_or(0, Vec::len);
    let mut d = a.clone();
    let mut u = integer_identity(rows);
    let mut v = integer_identity(cols);
    let limit = rows.min(cols);
    for t in 0..limit {
        loop {
            // Smallest non-zero entry in the trailing block.
            let mut best: Option<(usize, usize)> = None;
            for i in t..rows {
                for j in t..cols {
                    if !d[i][j].is_zero()
                        && best.is_none_or(|(bi, bj)| d[i][j].abs() < d[bi][bj].abs())
                    {
                        best = Some((i, j));
                    }
                }
            }
            let Some((pi, pj)) = best else { break };
            d.swap(t, pi);
            u.swap(t, pi);
            for row in &mut d {
                row.swap(t, pj);
            }
            for row in &mut v {
                row.swap(t, pj);
            }
            let pivot = d[t][t].clone();
            let mut clean = true;
            for i in t + 1..rows {
                if !d[i][t].is_zero() {
                    let q = floor_div(&d[i][t], &pivot);
                    row_sub(&mut d, i, t, &q);
                    row_sub(&mut u, i, t, &q);
                    if !d[i][t].is_zero() {
                        clean = false;
                    }
                }
            }
            for j in t + 1..cols {
                if !d[t][j].is_zero() {
                    let q = floor_div(&d[t][j], &pivot);
                    col_sub(&mut d, j, t, &q);
                    col_sub(&mut v, j, t, &q);
                    if !d[t][j].is_zero() {
                        clean = false;
                    }
                }
            }
            if !clean {
                continue;
            }
            // Divisibility of the rest by the pivot.
            let mut offender = None;
            'search: for (i, row) in d.iter().enumerate().skip(t + 1) {
                for entry in row.iter().skip(t + 1) {
                    if !(entry % &pivot).is_zero() {
                        offender = Some(i);
                        break 'search;
                    }
                }
            }
            if let Some(i) = offender {
                // Add row i to row t and reduce again.
                row_sub(&mut d, t, i, &-BigInt::one());
                row_sub(&mut u, t, i, &-BigInt::one());
                continue;
            }
            break;
        }
        if d[t][t].is_negative() {
            for value in &mut d[t] {
                *value = -value.clone();
            }
            for value in &mut u[t] {
                *value = -value.clone();
            }
        }
    }
    (u, d, v)
}

/// Row-style Hermite normal form `U A = H`.
fn hermite(a: &Ints) -> (Ints, Ints) {
    let rows = a.len();
    let cols = a.first().map_or(0, Vec::len);
    let mut h = a.clone();
    let mut u = integer_identity(rows);
    let mut lead = 0;
    let mut pivots = Vec::new();
    for c in 0..cols {
        if lead >= rows {
            break;
        }
        // Euclid on the rows from `lead` down in column c.
        loop {
            let mut nonzero: Vec<usize> = (lead..rows).filter(|&r| !h[r][c].is_zero()).collect();
            if nonzero.is_empty() {
                break;
            }
            nonzero.sort_by(|&x, &y| h[x][c].abs().cmp(&h[y][c].abs()));
            let smallest = nonzero[0];
            h.swap(lead, smallest);
            u.swap(lead, smallest);
            let pivot = h[lead][c].clone();
            let mut done = true;
            for r in lead + 1..rows {
                if !h[r][c].is_zero() {
                    let q = floor_div(&h[r][c], &pivot);
                    row_sub(&mut h, r, lead, &q);
                    row_sub(&mut u, r, lead, &q);
                    if !h[r][c].is_zero() {
                        done = false;
                    }
                }
            }
            if done {
                break;
            }
        }
        if h[lead][c].is_zero() {
            continue;
        }
        if h[lead][c].is_negative() {
            for value in &mut h[lead] {
                *value = -value.clone();
            }
            for value in &mut u[lead] {
                *value = -value.clone();
            }
        }
        pivots.push((lead, c));
        lead += 1;
    }
    // Reduce the entries above each pivot.
    for &(r, c) in &pivots {
        let pivot = h[r][c].clone();
        for above in 0..r {
            let q = floor_div(&h[above][c], &pivot);
            if !q.is_zero() {
                row_sub(&mut h, above, r, &q);
                row_sub(&mut u, above, r, &q);
            }
        }
    }
    (h, u)
}

// ----------------------------------------------------------------------
// Miscellaneous
// ----------------------------------------------------------------------

fn kron(
    cx: &mut Cx<'_>,
    a: &[Vec<NodeId>],
    b: &[Vec<NodeId>],
) -> Mat {
    let (ar, ac) = (a.len(), a.first().map_or(0, Vec::len));
    let (br, bc) = (b.len(), b.first().map_or(0, Vec::len));
    let mut out = Vec::with_capacity(ar * br);
    for a_row in a {
        for b_row in b {
            let mut row = Vec::with_capacity(ac * bc);
            for &x in a_row {
                for &y in b_row {
                    let p = mul(cx.graph, &[x, y]);
                    row.push(cx.simplify(p));
                }
            }
            out.push(row);
        }
    }
    out
}

fn minor(
    m: &[Vec<NodeId>],
    row: usize,
    col: usize,
) -> Mat {
    m.iter()
        .enumerate()
        .filter(|&(r, _)| r != row)
        .map(|(_, r)| {
            r.iter()
                .enumerate()
                .filter(|&(c, _)| c != col)
                .map(|(_, &e)| e)
                .collect()
        })
        .collect()
}

fn cofactors(
    cx: &mut Cx<'_>,
    m: &[Vec<NodeId>],
) -> Option<Mat> {
    let n = m.len();
    if !square(m) {
        return None;
    }
    if n == 1 {
        return Some(vec![vec![cx.graph.int(1)]]);
    }
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let mut row = Vec::with_capacity(n);
        for j in 0..n {
            let sub = minor(m, i, j);
            let value = determinant(cx, &sub)?;
            let value = if (i + j) % 2 == 0 {
                value
            } else {
                neg(cx.graph, value)
            };
            row.push(normal(cx, value));
        }
        out.push(row);
    }
    Some(out)
}

fn companion(
    cx: &mut Cx<'_>,
    p: NodeId,
    x: NodeId,
) -> Option<Mat> {
    let mut gens = crate::rules::poly::repr::Gens::default();
    let gx = gens.index(cx.graph, x);
    let poly = crate::rules::poly::repr::from_term(
        cx.graph,
        &mut gens,
        p,
        crate::rules::poly::repr::Limits::default(),
    )?;
    let mut degree = 0_usize;
    let mut current = poly;
    let mut coefficients = Vec::new();
    let zero = cx.graph.int(0);
    let mut factorial = BigInt::one();
    while !current.is_zero() {
        let term = crate::rules::poly::repr::to_term(cx.graph, &gens, &current);
        let at_zero = cx.graph.substitute(term, x, zero);
        let divisor = cx.graph.num(Number::rat(BigRational::new(
            BigInt::one(),
            factorial.clone(),
        )));
        let value = mul(cx.graph, &[divisor, at_zero]);
        coefficients.push(cx.simplify(value));
        degree += 1;
        factorial *= degree;
        current = current.derivative(gx);
    }
    let n = degree.checked_sub(1)?;
    if n == 0 {
        return None;
    }
    let lead = *coefficients.last()?;
    let mut out = zero_matrix(cx.graph, n, n);
    let one = cx.graph.int(1);
    for i in 1..n {
        out[i][i - 1] = one;
    }
    for (i, &c) in coefficients.iter().take(n).enumerate() {
        let inverse_lead = reciprocal(cx.graph, lead);
        let quotient = mul(cx.graph, &[c, inverse_lead]);
        let negated = neg(cx.graph, quotient);
        out[i][n - 1] = normal(cx, negated);
    }
    Some(out)
}

fn positive_definite(
    graph: &Graph,
    m: &[Vec<NodeId>],
) -> Option<bool> {
    if !square(m) {
        return Some(false);
    }
    let q: Vec<Vec<BigRational>> = m
        .iter()
        .map(|r| {
            r.iter()
                .map(|&e| {
                    match graph.number_of(e)? {
                        | Number::Int(a) => Some(BigRational::from_integer(a.clone())),
                        | Number::Rat(a) => Some(a.clone()),
                        | Number::Float(f) => BigRational::from_float(*f),
                    }
                })
                .collect()
        })
        .collect::<Option<_>>()?;
    for (i, row) in q.iter().enumerate() {
        for (j, entry) in row.iter().enumerate().take(i) {
            if *entry != q[j][i] {
                return Some(false);
            }
        }
    }
    // Gaussian elimination without pivoting: all pivots positive.
    let n = q.len();
    let mut work = q;
    for col in 0..n {
        if !work[col][col].is_positive() {
            return Some(false);
        }
        let pivot_row = work[col].clone();
        for row in work.iter_mut().skip(col + 1) {
            let factor = &row[col] / &pivot_row[col];
            for (value, p) in row.iter_mut().zip(&pivot_row).skip(col) {
                *value -= &factor * p;
            }
        }
    }
    Some(true)
}

// ----------------------------------------------------------------------
// Kernel
// ----------------------------------------------------------------------

#[derive(Copy, Clone)]
enum Kind {
    Kron,
    Diag,
    Vandermonde,
    Hilbert,
    Companion,
    Adjugate,
    Cofactors,
    Colspace,
    Rowspace,
    LeftNullspace,
    Pinv,
    Lstsq,
    Minpoly,
    Matpoly,
    CayleyHamilton,
    Jordan,
    JordanBlocks,
    Matfun,
    Matexp,
    Mpow,
    Matsqrt,
    Spectral,
    Ldl,
    Cholesky,
    Orthogonalize,
    Orthonormalize,
    Smith,
    InvariantFactors,
    Hermite,
    IsSymmetric,
    IsOrthogonal,
    IsPositiveDefinite,
}

struct Extension {
    op: OpId,
    kind: Kind,
}

fn vectors_of(
    graph: &mut Graph,
    node: NodeId,
) -> Option<Vec<Vec<NodeId>>> {
    let items = vector(graph, node)?;
    items.into_iter().map(|v| vector(graph, v)).collect()
}

impl Extension {
    #[allow(
        clippy::too_many_lines,
        reason = "cohesive algorithm kept together for clarity"
    )]
    fn compute(
        &self,
        cx: &mut Cx<'_>,
        args: &[NodeId],
    ) -> Option<NodeId> {
        let arg = |i: usize| args.get(i).copied();
        match self.kind {
            | Kind::Kron => {
                let (a, b) = (matrix(cx.graph, arg(0)?)?, matrix(cx.graph, arg(1)?)?);
                let k = kron(cx, &a, &b);
                Some(matrix_term(cx.graph, &k))
            },
            | Kind::Diag => {
                match operand(cx.graph, arg(0)?)? {
                    | Operand::Vector(d) => {
                        let mut m = zero_matrix(cx.graph, d.len(), d.len());
                        for (i, &v) in d.iter().enumerate() {
                            m[i][i] = v;
                        }
                        Some(matrix_term(cx.graph, &m))
                    },
                    | Operand::Matrix(m) => {
                        let n = m.len().min(m[0].len());
                        let diag_elems: Vec<NodeId> = (0..n).map(|i| m[i][i]).collect();
                        Some(list(cx.graph, &diag_elems))
                    },
                }
            },
            | Kind::Vandermonde => {
                let xs = vector(cx.graph, arg(0)?)?;
                let mut rows = Vec::with_capacity(xs.len());
                for &x in &xs {
                    let mut row = Vec::with_capacity(xs.len());
                    for k in 0..xs.len() {
                        let e = cx.graph.int(i64::try_from(k).ok()?);
                        let power = cx.graph.node(core::POW, &[x, e]);
                        row.push(cx.simplify(power));
                    }
                    rows.push(row);
                }
                Some(matrix_term(cx.graph, &rows))
            },
            | Kind::Hilbert => {
                let n = usize::try_from(cx.graph.number_of(arg(0)?)?.to_i64()?)
                    .ok()
                    .filter(|&n| (1..=64).contains(&n))?;
                let mut rows = Vec::with_capacity(n);
                for i in 0..n {
                    let mut row = Vec::with_capacity(n);
                    for j in 0..n {
                        let denominator = i64::try_from(i + j + 1).ok()?;
                        row.push(cx.graph.num(Number::fraction(1, denominator)?));
                    }
                    rows.push(row);
                }
                Some(matrix_term(cx.graph, &rows))
            },
            | Kind::Companion => {
                let p = best(cx.graph, arg(0)?)?;
                let c = companion(cx, p, arg(1)?)?;
                Some(matrix_term(cx.graph, &c))
            },
            | Kind::Cofactors | Kind::Adjugate => {
                let m = matrix(cx.graph, arg(0)?)?;
                let c = cofactors(cx, &m)?;
                let c = if matches!(self.kind, Kind::Adjugate) {
                    transpose(&c)
                } else {
                    c
                };
                Some(matrix_term(cx.graph, &c))
            },
            | Kind::Colspace => {
                let m = matrix(cx.graph, arg(0)?)?;
                let basis = colspace(cx, &m)?;
                let items: Vec<NodeId> = basis.iter().map(|v| list(cx.graph, v)).collect();
                Some(list(cx.graph, &items))
            },
            | Kind::Rowspace => {
                let m = matrix(cx.graph, arg(0)?)?;
                let basis = rowspace(cx, &m)?;
                let items: Vec<NodeId> = basis.iter().map(|v| list(cx.graph, v)).collect();
                Some(list(cx.graph, &items))
            },
            | Kind::LeftNullspace => {
                let m = matrix(cx.graph, arg(0)?)?;
                let basis = nullspace(cx, &transpose(&m))?;
                let items: Vec<NodeId> = basis.iter().map(|v| list(cx.graph, v)).collect();
                Some(list(cx.graph, &items))
            },
            | Kind::Pinv => {
                let m = matrix(cx.graph, arg(0)?)?;
                let p = pseudo_inverse(cx, &m)?;
                Some(matrix_term(cx.graph, &p))
            },
            | Kind::Lstsq => {
                let m = matrix(cx.graph, arg(0)?)?;
                let b = vector(cx.graph, arg(1)?)?;
                if b.len() != m.len() {
                    return None;
                }
                let p = pseudo_inverse(cx, &m)?;
                let x = apply(cx, &p, &b);
                Some(list(cx.graph, &x))
            },
            | Kind::Minpoly => {
                let m = matrix(cx.graph, arg(0)?)?;
                minimal_polynomial(cx, &m, arg(1)?)
            },
            | Kind::Matpoly => {
                let m = matrix(cx.graph, arg(2)?)?;
                let p = best(cx.graph, arg(0)?)?;
                let result = matrix_polynomial(cx, p, arg(1)?, &m)?;
                Some(matrix_term(cx.graph, &result))
            },
            | Kind::CayleyHamilton => {
                let m = matrix(cx.graph, arg(0)?)?;
                let l = fresh(cx);
                let p = charpoly(cx, &m, l)?;
                let result = matrix_polynomial(cx, p, l, &m)?;
                Some(matrix_term(cx.graph, &result))
            },
            | Kind::Jordan => {
                let m = matrix(cx.graph, arg(0)?)?;
                jordan(cx, &m)
            },
            | Kind::JordanBlocks => {
                let m = matrix(cx.graph, arg(0)?)?;
                jordan_block_list(cx, &m)
            },
            | Kind::Matfun => {
                let m = matrix(cx.graph, arg(2)?)?;
                let x = arg(1)?;
                let mut f = best(cx.graph, arg(0)?)?;
                if let Some(sym) = cx.graph.symbol_of(f)
                    && cx.graph.symbol_of(x) != Some(sym)
                {
                    let name = cx.graph.interner().symbol_name(sym).to_string();
                    if cx.graph.ops().lookup(&name).is_some() {
                        f = request(cx.graph, &name, &[x])?;
                    }
                }
                let result = matrix_function(cx, f, x, &m)?;
                Some(matrix_term(cx.graph, &result))
            },
            | Kind::Matexp => {
                let m = matrix(cx.graph, arg(0)?)?;
                let result = matrix_exponential(cx, &m, arg(1)?)?;
                Some(matrix_term(cx.graph, &result))
            },
            | Kind::Mpow => {
                let m = matrix(cx.graph, arg(0)?)?;
                let result = matrix_power(cx, &m, arg(1)?)?;
                Some(matrix_term(cx.graph, &result))
            },
            | Kind::Matsqrt => {
                let m = matrix(cx.graph, arg(0)?)?;
                let x = fresh(cx);
                let f = sqrt(cx.graph, x)?;
                let result = matrix_function(cx, f, x, &m)?;
                Some(matrix_term(cx.graph, &result))
            },
            | Kind::Spectral => {
                let m = matrix(cx.graph, arg(0)?)?;
                spectral(cx, &m)
            },
            | Kind::Ldl => {
                let m = matrix(cx.graph, arg(0)?)?;
                if !is_symmetric(cx, &m) {
                    return None;
                }
                let (l, d) = ldl(cx, &m)?;
                let (l, d) = (matrix_term(cx.graph, &l), list(cx.graph, &d));
                Some(list(cx.graph, &[l, d]))
            },
            | Kind::Cholesky => {
                let m = matrix(cx.graph, arg(0)?)?;
                let l = cholesky(cx, &m)?;
                Some(matrix_term(cx.graph, &l))
            },
            | Kind::Orthogonalize | Kind::Orthonormalize => {
                let vs = vectors_of(cx.graph, arg(0)?)?;
                let basis = gram_schmidt(cx, &vs, matches!(self.kind, Kind::Orthonormalize))?;
                let items: Vec<NodeId> = basis.iter().map(|v| list(cx.graph, v)).collect();
                Some(list(cx.graph, &items))
            },
            | Kind::Smith => {
                let a = integer_matrix(cx.graph, arg(0)?)?;
                let (u, d, v) = smith(&a);
                let (u, d, v) = (
                    integers_to_term(cx.graph, &u),
                    integers_to_term(cx.graph, &d),
                    integers_to_term(cx.graph, &v),
                );
                Some(list(cx.graph, &[u, d, v]))
            },
            | Kind::InvariantFactors => {
                let a = integer_matrix(cx.graph, arg(0)?)?;
                let (_, d, _) = smith(&a);
                let cols = d.first().map_or(0, Vec::len);
                let items: Vec<NodeId> = (0..d.len().min(cols))
                    .filter(|&i| !d[i][i].is_zero())
                    .map(|i| cx.graph.num(Number::Int(d[i][i].clone())))
                    .collect();
                Some(list(cx.graph, &items))
            },
            | Kind::Hermite => {
                let a = integer_matrix(cx.graph, arg(0)?)?;
                let (h, u) = hermite(&a);
                let (h, u) = (
                    integers_to_term(cx.graph, &h),
                    integers_to_term(cx.graph, &u),
                );
                Some(list(cx.graph, &[h, u]))
            },
            | Kind::IsSymmetric => {
                let m = matrix(cx.graph, arg(0)?)?;
                let value = is_symmetric(cx, &m);
                Some(cx.graph.lit(crate::graph::Payload::Bool(value)))
            },
            | Kind::IsOrthogonal => {
                let m = matrix(cx.graph, arg(0)?)?;
                if !square(&m) {
                    return Some(cx.graph.lit(crate::graph::Payload::Bool(false)));
                }
                let gram = product(cx, &transpose(&m), &m)?;
                let identity = identity_rows(cx.graph, m.len());
                let difference = sum(cx, &gram, &identity, -1)?;
                let mut value = true;
                for entry in difference.iter().flatten() {
                    if !cx.is_zero(*entry) {
                        value = false;
                    }
                }
                Some(cx.graph.lit(crate::graph::Payload::Bool(value)))
            },
            | Kind::IsPositiveDefinite => {
                let m = matrix(cx.graph, arg(0)?)?;
                let value = positive_definite(cx.graph, &m)?;
                Some(cx.graph.lit(crate::graph::Payload::Bool(value)))
            },
        }
    }
}

impl Kernel for Extension {
    fn ops(&self) -> Vec<OpId> {
        vec![self.op]
    }

    fn reduce(
        &self,
        cx: &mut Cx<'_>,
        node: NodeId,
    ) -> Outcome {
        let args = cx.graph.children(node).to_vec();
        self.compute(cx, &args)
            .map_or(Outcome::Pass, Outcome::Equal)
    }

    fn revisit(&self) -> bool {
        true
    }
}

/// The dimension signature of a matrix extension.
fn extension_rule(kind: Kind) -> DimRule {
    match kind {
        | Kind::Kron => DimRule::Product,
        // Homogeneous lists keep the entry dimension: `diag` and the
        // column space use the input entries directly, `hilbert` and the
        // integer normal forms are dimensionless by construction, and
        // `orthogonalize` combines entry vectors with dimensionless
        // coefficients.
        | Kind::Diag
        | Kind::Hilbert
        | Kind::Colspace
        | Kind::Orthogonalize
        | Kind::Smith
        | Kind::InvariantFactors
        | Kind::Hermite => DimRule::List,
        // Structured decompositions: `jordan` is `[P, J]` (P dimensionless;
        // J has eigenvalues on the diagonal and structural `1`s on the
        // superdiagonal), `jordan_blocks` is `[[eigenvalue, size]]`,
        // `spectral` is `[[eigenvalue, projector]]` (the projector is
        // dimensionless), and `ldl` is `[L, d]` (L dimensionless; the
        // diagonal d holds the pivots, with the entries' dimension). A
        // tuple is not a scalar, so its dimension is a container
        // (`non-metric`) that stays compatible with the reduced literal.
        | Kind::Jordan | Kind::JordanBlocks | Kind::Spectral | Kind::Ldl => DimRule::Container,
        // Matrices of mixed powers (`vandermonde`), normalised
        // coefficients (`companion`) and polynomial descriptions are
        // reported as non-scalar values.
        | Kind::Vandermonde
        | Kind::Companion
        | Kind::Matpoly
        | Kind::Minpoly
        | Kind::CayleyHamilton
        | Kind::IsSymmetric
        | Kind::IsOrthogonal
        | Kind::IsPositiveDefinite => DimRule::NonMetric,
        | Kind::Pinv => DimRule::Inverse,
        | Kind::Lstsq => DimRule::Custom(quotient_dimension),
        // A cofactor is the determinant of an `(n - 1) x (n - 1)` minor.
        | Kind::Adjugate | Kind::Cofactors => DimRule::Custom(adjugate_dimension),
        // `A^n` has entries `entry^n`; `sqrt(A)` and the Cholesky factor have
        // entries `sqrt(entry)`.
        | Kind::Mpow => DimRule::Custom(matrix_power_dimension),
        | Kind::Matsqrt | Kind::Cholesky => DimRule::Root(2),
        // `exp(A t) = Σ (A t)^k/k!` is a pure number, so only the *product*
        // `t A` must be dimensionless (`A` in `1/s`, `t` in `s` is the
        // evolution operator `exp(A t)`; a dimensionful product is refused).
        | Kind::Matexp => DimRule::Custom(crate::graph::dim::matexp_dimension),
        // A polynomial `f` of a single total degree `k` acts homogeneously:
        // `f(A)` has entries `dim(f) * entry^k` (`x^2` gives `A^2`,
        // `x^3 + x` is not homogeneous). A non-homogeneous `f`, and the
        // `exp`/trig matrix functions, need a dimensionless matrix.
        | Kind::Matfun => {
            DimRule::MatrixFunction {
                function: 0,
                variable: 1,
                matrix: 2,
            }
        },
        // Gram-Schmidt normalisation returns unit vectors, and reduced rows or
        // a normalised null-space basis are entry ratios: pure numbers.
        | Kind::Orthonormalize | Kind::Rowspace | Kind::LeftNullspace => {
            DimRule::Custom(dimensionless_result)
        },
    }
}

fn install_ext(i: &mut Installer<'_>) -> Result<(), RuleError> {
    for (name, arity, kind, doc) in [
        (
            "kron",
            2,
            Kind::Kron,
            "`kron(A, B)`: Kronecker product `A otimes B` of matrices `A` and `B`.",
        ),
        (
            "diag",
            1,
            Kind::Diag,
            "`diag(v_or_A)`: build a diagonal matrix from vector `v`, or extract the main diagonal of matrix `A`.",
        ),
        (
            "vandermonde",
            1,
            Kind::Vandermonde,
            "`vandermonde(nodes)`: square Vandermonde matrix `V_{ij} = nodes[i]^j`.",
        ),
        (
            "hilbert",
            1,
            Kind::Hilbert,
            "`hilbert(n)` constructs the `n × n` Hilbert matrix.\n\n\
             With zero-based row and column indices its entries are `H_{ij} = 1 / (i + j + 1)`.\n\
             The entries are exact rational numbers.",
        ),
        (
            "companion",
            2,
            Kind::Companion,
            "`companion(p, x)`: Frobenius companion matrix of polynomial `p` in variable `x`.",
        ),
        (
            "adjugate",
            1,
            Kind::Adjugate,
            "`adjugate(A)`: classical adjugate (transpose of cofactor matrix) of square matrix `A`.",
        ),
        (
            "cofactors",
            1,
            Kind::Cofactors,
            "`cofactors(A)`: cofactor matrix of square matrix `A`.",
        ),
        (
            "colspace",
            1,
            Kind::Colspace,
            "`colspace(A)`: basis of the column space of matrix `A`.",
        ),
        (
            "rowspace",
            1,
            Kind::Rowspace,
            "`rowspace(A)`: basis of the row space of matrix `A`.",
        ),
        (
            "left_nullspace",
            1,
            Kind::LeftNullspace,
            "`left_nullspace(A)`: basis of the left nullspace `{y : y^T A = 0}` of matrix `A`.",
        ),
        (
            "pinv",
            1,
            Kind::Pinv,
            "`pinv(A)`: Moore-Penrose pseudoinverse `A^+` of matrix `A`.",
        ),
        (
            "lstsq",
            2,
            Kind::Lstsq,
            "`lstsq(A, b)`: least-squares solution minimizing `||A x - b||_2`.",
        ),
        (
            "minpoly",
            2,
            Kind::Minpoly,
            "`minpoly(A, x)`: minimal polynomial of square matrix `A` in variable `x`.",
        ),
        (
            "matpoly",
            3,
            Kind::Matpoly,
            "`matpoly(p, x, A)`: evaluate scalar polynomial `p(x)` at square matrix `A`.",
        ),
        (
            "cayley_hamilton",
            1,
            Kind::CayleyHamilton,
            "`cayley_hamilton(A)`: evaluate the characteristic polynomial of `A` at `A` (verifies `p(A) = 0`).",
        ),
        (
            "jordan",
            1,
            Kind::Jordan,
            "`jordan(A)`: Jordan canonical form `list(P, J)` with `A = P J P^{-1}`.",
        ),
        (
            "jordan_blocks",
            1,
            Kind::JordanBlocks,
            "`jordan_blocks(A)`: list of Jordan block sizes and eigenvalues of `A`.",
        ),
        (
            "matfun",
            3,
            Kind::Matfun,
            "`matfun(f, x, A)`: analytic matrix function `f(A)` computed via spectral/Jordan decomposition.",
        ),
        (
            "matexp",
            2,
            Kind::Matexp,
            "`matexp(A, t)`: matrix exponential `exp(t * A)`.",
        ),
        (
            "mpow",
            2,
            Kind::Mpow,
            "`mpow(A, n)`: matrix power `A^n` for integer or rational exponent `n`.",
        ),
        (
            "matsqrt",
            1,
            Kind::Matsqrt,
            "`matsqrt(A)`: principal matrix square root `S` satisfying `S^2 = A`.",
        ),
        (
            "spectral",
            1,
            Kind::Spectral,
            "`spectral(A)`: spectral decomposition `list(eigenvalues, projectors)` of diagonalizable matrix `A`.",
        ),
        (
            "ldl",
            1,
            Kind::Ldl,
            "`ldl(A)`: LDL^T factorization `list(L, D)` of symmetric matrix `A`.",
        ),
        (
            "cholesky",
            1,
            Kind::Cholesky,
            "`cholesky(A)`: lower-triangular Cholesky factor `L` with `A = L L^T` for positive-definite `A`.",
        ),
        (
            "orthogonalize",
            1,
            Kind::Orthogonalize,
            "`orthogonalize(vecs)`: Gram-Schmidt orthogonal basis from a list of vectors.",
        ),
        (
            "orthonormalize",
            1,
            Kind::Orthonormalize,
            "`orthonormalize(vecs)`: Gram-Schmidt orthonormal basis from a list of vectors.",
        ),
        (
            "smith",
            1,
            Kind::Smith,
            "`smith(A)`: Smith normal form `list(U, S, V)` of integer matrix `A` with `U A V = S`.",
        ),
        (
            "invariant_factors",
            1,
            Kind::InvariantFactors,
            "`invariant_factors(A)`: invariant factors (diagonal of Smith normal form) of integer matrix `A`.",
        ),
        (
            "hermite_form",
            1,
            Kind::Hermite,
            "`hermite_form(A)`: Hermite normal form `list(H, U)` of integer matrix `A` with `U A = H`.",
        ),
        (
            "is_symmetric",
            1,
            Kind::IsSymmetric,
            "`is_symmetric(A)`: returns `true` if `A = A^T` and `false` otherwise.\nThe argument is a matrix represented by a list of rows. Rectangular nonsquare inputs return `false`.\nSymbolic off-diagonal entries are compared by simplifying their differences.",
        ),
        (
            "is_orthogonal",
            1,
            Kind::IsOrthogonal,
            "`is_orthogonal(A)`: returns `true` if `A` is square and `A^T A = I`, and `false` otherwise.\nThe argument is one real matrix represented by a list of rows.\nEvery entry of the Gram matrix minus the identity must simplify to zero.",
        ),
        (
            "is_positive_definite",
            1,
            Kind::IsPositiveDefinite,
            "`is_positive_definite(A)`: returns `true` if numeric matrix `A` is symmetric positive definite and `false` otherwise.\nThe test checks symmetry and positivity of all elimination pivots using rational arithmetic.\nA square matrix with unresolved symbolic entries stays unevaluated.",
        ),
    ] {
        let op = i.op(OpDescriptor::new(name, Arity::Fixed(arity))
            .flags(OpFlags::HEAVY)
            .cost(100)
            .doc(doc))?;
        i.dim(op, extension_rule(kind));
        i.kernel(
            &format!("linalg/{name}"),
            Tier::Reduce,
            Extension { op, kind },
        );
    }
    Ok(())
}

#[cfg(test)]
mod ext_tests {
    use crate::rules::linalg::linalg;
    use crate::rules::testing::simplify;

    fn run(src: &str) -> String {
        simplify(&[linalg()], src)
    }

    const A: &str = "list(list(2, 1), list(0, 2))";
    const B: &str = "list(list(4, 1, 0), list(0, 4, 1), list(0, 0, 4))";

    #[test]
    fn products_and_special_matrices() {
        assert_eq!(
            run("kron(list(list(1, 2), list(3, 4)), list(list(0, 1), list(1, 0)))"),
            "list(list(0, 1, 0, 2), list(1, 0, 2, 0), list(0, 3, 0, 4), list(3, 0, 4, 0))"
        );
        assert_eq!(
            run("diag(list(1, a, 3))"),
            "list(list(1, 0, 0), list(0, a, 0), list(0, 0, 3))"
        );
        assert_eq!(
            run("vandermonde(list(1, 2, 3))"),
            "list(list(1, 1, 1), list(1, 2, 4), list(1, 3, 9))"
        );
        assert_eq!(run("hilbert(2)"), "list(list(1, 1/2), list(1/2, 1/3))");
        assert_eq!(
            run("companion(x^3 - 2*x^2 + 3*x - 4, x)"),
            "list(list(0, 0, 4), list(1, 0, -3), list(0, 1, 2))"
        );
        assert_eq!(run("det(vandermonde(list(a, b)))"), "b - a");
    }

    #[test]
    fn adjugate_and_spaces() {
        assert_eq!(
            run("adjugate(list(list(1, 2), list(3, 4)))"),
            "list(list(4, -2), list(-3, 1))"
        );
        assert_eq!(
            run("cofactors(list(list(1, 2), list(3, 4)))"),
            "list(list(4, -3), list(-2, 1))"
        );
        assert_eq!(
            run("colspace(list(list(1, 2, 3), list(2, 4, 6), list(1, 0, 1)))"),
            "list(list(1, 2, 1), list(2, 4, 0))"
        );
        assert_eq!(
            run("rowspace(list(list(1, 2, 3), list(4, 5, 6)))"),
            "list(list(1, 0, -1), list(0, 1, 2))"
        );
        assert_eq!(
            run("left_nullspace(list(list(1, 2), list(2, 4)))"),
            "list(list(-2, 1))"
        );
    }

    #[test]
    fn pseudo_inverse_and_least_squares() {
        assert_eq!(
            run("pinv(list(list(1, 0), list(0, 2), list(0, 0)))"),
            "list(list(1, 0, 0), list(0, 1/2, 0))"
        );
        // Rank deficient.
        assert_eq!(
            run("pinv(list(list(1, 1), list(1, 1)))"),
            "list(list(1/4, 1/4), list(1/4, 1/4))"
        );
        // The line fit y = a + b x through (0,1), (1,2), (2,2): a = 7/6, b = 1/2.
        assert_eq!(
            run("lstsq(list(list(1, 0), list(1, 1), list(1, 2)), list(1, 2, 2))"),
            "list(7/6, 1/2)"
        );
    }

    #[test]
    fn minimal_and_matrix_polynomials() {
        assert_eq!(run(&format!("minpoly({A}, l)")), "l^2 - 4*l + 4");
        assert_eq!(run("minpoly(list(list(2, 0), list(0, 2)), l)"), "l - 2");
        assert_eq!(
            run(&format!("cayley_hamilton({B})")),
            "list(list(0, 0, 0), list(0, 0, 0), list(0, 0, 0))"
        );
        assert_eq!(
            run("cayley_hamilton(list(list(a, b), list(c, d)))"),
            "list(list(0, 0), list(0, 0))"
        );
        assert_eq!(
            run(&format!("matpoly(x^2 - 4*x + 4, x, {A})")),
            "list(list(0, 0), list(0, 0))"
        );
        assert_eq!(
            run("matpoly(x^2 + 1, x, list(list(0, -1), list(1, 0)))"),
            "list(list(0, 0), list(0, 0))"
        );
    }

    #[test]
    fn jordan_form_and_matrix_functions() {
        assert_eq!(run(&format!("jordan_blocks({B})")), "list(list(4, 3))");
        assert_eq!(
            run("jordan_blocks(list(list(2, 0), list(0, 2)))"),
            "list(list(2, 1), list(2, 1))"
        );
        // A P = P J.
        let pj = run(&format!("jordan({B})"));
        assert!(pj.starts_with("list(list("), "{pj}");
        let p = tests_part(&pj, 0);
        let j = tests_part(&pj, 1);
        assert_eq!(
            run(&format!(
                "madd(matmul({B}, {p}), smul(-1, matmul({p}, {j})))"
            )),
            "list(list(0, 0, 0), list(0, 0, 0), list(0, 0, 0))"
        );
        // exp(A t) for a Jordan block: e^(2t) (I + t N).
        assert_eq!(
            run(&format!("matexp({A}, t)")),
            "list(list(exp(2*t), t*exp(2*t)), list(0, exp(2*t)))"
        );
        assert_eq!(
            run("matexp(list(list(1, 0), list(0, 2)), t)"),
            "list(list(exp(t), 0), list(0, exp(2*t)))"
        );
        assert_eq!(
            run(&format!("mpow({A}, 5)")),
            "list(list(32, 80), list(0, 32))"
        );
        assert_eq!(
            run(&format!("mpow({A}, -1)")),
            "list(list(1/2, -1/4), list(0, 1/2))"
        );
        assert_eq!(
            run(&format!("mpow({A}, n)")),
            "list(list(2^n, n*2^(n - 1)), list(0, 2^n))"
        );
        assert_eq!(
            run("matsqrt(list(list(4, 0), list(0, 9)))"),
            "list(list(2, 0), list(0, 3))"
        );
        assert_eq!(
            run(&format!("matfun(x^2 + 1, x, {A})")),
            "list(list(5, 4), list(0, 5))"
        );
    }

    #[test]
    fn spectral_decomposition() {
        assert_eq!(
            run("spectral(list(list(2, 1), list(1, 2)))"),
            "list(list(1, list(list(1/2, -1/2), list(-1/2, 1/2))), list(3, list(list(1/2, 1/2), list(1/2, 1/2))))"
        );
    }

    #[test]
    fn symmetric_factorisations() {
        assert_eq!(
            run("ldl(list(list(4, 2), list(2, 3)))"),
            "list(list(list(1, 0), list(1/2, 1)), list(4, 2))"
        );
        assert_eq!(
            run("cholesky(list(list(4, 2), list(2, 3)))"),
            "list(list(2, 0), list(1, 2^(1/2)))"
        );
        let (text, reduced) = crate::rules::testing::reduce_with(
            &[linalg()],
            "cholesky(list(list(1, 2), list(2, 1)))",
            &[],
        );
        assert!(!reduced, "not positive definite: {text}");
        assert_eq!(
            run("orthogonalize(list(list(1, 1, 0), list(1, 0, 1), list(0, 1, 1)))"),
            "list(list(1, 1, 0), list(1/2, -1/2, 1), list(-2/3, 2/3, 2/3))"
        );
        assert_eq!(
            run("orthonormalize(list(list(3, 4), list(1, 0)))"),
            "list(list(3/5, 4/5), list(4/5, -3/5))"
        );
        assert_eq!(run("is_symmetric(list(list(1, 2), list(2, 5)))"), "true");
        assert_eq!(run("is_orthogonal(list(list(0, 1), list(-1, 0)))"), "true");
        assert_eq!(
            run("is_positive_definite(list(list(2, 1), list(1, 2)))"),
            "true"
        );
        assert_eq!(
            run("is_positive_definite(list(list(1, 2), list(2, 1)))"),
            "false"
        );
    }

    #[test]
    fn integer_normal_forms() {
        let a = "list(list(2, 4, 4), list(-6, 6, 12), list(10, 4, 16))";
        assert_eq!(run(&format!("invariant_factors({a})")), "list(2, 2, 156)");
        let smith = run(&format!("smith({a})"));
        let (u, d, v) = (
            tests_part(&smith, 0),
            tests_part(&smith, 1),
            tests_part(&smith, 2),
        );
        assert_eq!(run(&format!("matmul({u}, {a}, {v})")), d);
        assert_eq!(run("det(list(list(1, 0), list(0, 1)))"), "1");
        let hermite =
            run("hermite_form(list(list(2, 3, 6, 2), list(5, 6, 1, 6), list(8, 3, 1, 1)))");
        let (h, u) = (tests_part(&hermite, 0), tests_part(&hermite, 1));
        assert_eq!(
            run(&format!(
                "matmul({u}, list(list(2, 3, 6, 2), list(5, 6, 1, 6), list(8, 3, 1, 1)))"
            )),
            h
        );
        assert_eq!(
            h,
            "list(list(1, 0, 50, -11), list(0, 3, 28, -2), list(0, 0, 61, -13))"
        );
        assert_eq!(run("det(list(list(1, 2), list(3, 4)))"), "-2");
    }

    /// The `index`-th top-level item of a `list(...)` text.
    fn tests_part(
        text: &str,
        index: usize,
    ) -> String {
        let inner = text
            .strip_prefix("list(")
            .and_then(|s| s.strip_suffix(')'))
            .unwrap_or("");
        let mut depth = 0_i32;
        let mut start = 0;
        let mut items = Vec::new();
        for (i, ch) in inner.char_indices() {
            match ch {
                | '(' => depth += 1,
                | ')' => depth -= 1,
                | ',' if depth == 0 => {
                    items.push(inner[start..i].trim().to_owned());
                    start = i + 1;
                },
                | _ => {},
            }
        }
        items.push(inner[start..].trim().to_owned());
        items.get(index).cloned().unwrap_or_default()
    }

    #[test]
    fn issue_regressions() {
        use crate::rules::testing::reduce_with;
        // #205: complex eigenvalues
        assert_eq!(
            run("eigenvals(list(list(0, -1), list(1, 0)))"),
            "list(-I, I)"
        );
        let ev_rot = run("eigenvals(list(list(2, -1), list(1, 3)))");
        assert!(
            ev_rot.contains('I'),
            "expected complex eigenvalues: {ev_rot}"
        );
        let ev3 = run("eigenvals(list(list(1, 0, 0), list(0, 0, -1), list(0, 1, 0)))");
        assert!(ev3.contains('1') && ev3.contains('I'), "{ev3}");

        // #258: det on large nested constructors
        assert_eq!(run("det(identity(10))"), "1");
        // Cauchy's determinant formula gives prod(k!, k=0..7)^4 / prod(k!, k=0..15).
        assert_eq!(
            run("det(hilbert(8))"),
            "1/365356847125734485878112256000000"
        );

        // #259: matexp on rotation matrix
        assert_eq!(
            run("matexp(list(list(0, -1), list(1, 0)), t)"),
            "list(list(cos(t), -sin(t)), list(sin(t), cos(t)))"
        );

        // #274: matsqrt on nilpotent matrix with no square root stays unevaluated
        let (_, reduced_sqrt) =
            reduce_with(&[linalg()], "matsqrt(list(list(0, 1), list(0, 0)))", &[]);
        assert!(!reduced_sqrt, "matsqrt([[0,1],[0,0]]) must not reduce");

        // #275 & #323: rank-deficient lu/qr and wide qr
        let qr_def = run("qr(list(list(1, 0), list(0, 0)))");
        assert_eq!(
            run(&format!(
                "matmul({}, {})",
                tests_part(&qr_def, 0),
                tests_part(&qr_def, 1)
            )),
            "list(list(1, 0), list(0, 0))"
        );
        let lu_def = run("lu(list(list(1, 0), list(0, 0)))");
        assert_eq!(
            run(&format!(
                "matmul({}, {})",
                tests_part(&lu_def, 1),
                tests_part(&lu_def, 2)
            )),
            run(&format!(
                "matmul({}, list(list(1, 0), list(0, 0)))",
                tests_part(&lu_def, 0)
            ))
        );
        let (_, reduced_wide) =
            reduce_with(&[linalg()], "qr(list(list(1, 2, 3), list(4, 5, 6)))", &[]);
        assert!(reduced_wide, "wide qr should reduce");

        // #277: matfun with bare function symbol
        assert_eq!(
            run("matfun(exp, x, list(list(1, 0), list(0, 2)))"),
            "list(list(E, 0), list(0, exp(2)))"
        );

        // #296: sparse(...) accepted by dense linalg ops and +
        let sp = "sparse(3, 3, list(list(1, 1, 5), list(2, 2, 7), list(3, 3, 9)))";
        let (_, reduced_dims) = reduce_with(
            &[linalg(), crate::rules::sparse_symbolic::sparse_symbolic()],
            &format!("dims({sp})"),
            &[],
        );
        assert!(reduced_dims);
        let (_, reduced_sum) = reduce_with(
            &[linalg(), crate::rules::sparse_symbolic::sparse_symbolic()],
            &format!("{sp} + {sp}"),
            &[],
        );
        assert!(reduced_sum);

        // #309: diag extracts main diagonal of a matrix
        assert_eq!(
            run("diag(list(list(1, 2, 3), list(4, 5, 6), list(7, 8, 9)))"),
            "list(1, 5, 9)"
        );

        // #312: eigenvects with trigonometric casus irreducibilis roots
        let evecs = run("eigenvects(list(list(4, 1, 2), list(1, 5, 3), list(2, 3, 6)))");
        assert!(
            !evecs.contains(", list())"),
            "eigenvects should not have empty eigenvector lists: {evecs}"
        );

        // #322: spectral projectors for non-symmetric diagonalizable matrix
        let spec = run("spectral(list(list(1, 1), list(0, 2)))");
        assert!(
            spec.contains("list(1, list(list(1, -1), list(0, 0)))"),
            "{spec}"
        );
        assert!(
            spec.contains("list(2, list(list(0, 1), list(0, 1)))"),
            "{spec}"
        );

        // #324: matmul rejects rank-3 tensors
        let t3 = "list(list(list(1, 2), list(3, 4)), list(list(5, 6), list(7, 8)))";
        let (_, reduced_t3) = reduce_with(
            &[linalg()],
            &format!("matmul({t3}, list(list(2, 0), list(0, 3)))"),
            &[],
        );
        assert!(!reduced_t3, "rank-3 matmul should be rejected");

        // #327: angle with zero vector is undefined (unevaluated)
        let (_, reduced_angle) = reduce_with(&[linalg()], "angle(list(0, 0), list(1, 0))", &[]);
        assert!(!reduced_angle, "angle with zero vector should be undefined");

        // #359: norm on matrix computes Frobenius norm
        assert_eq!(run("norm(list(list(3, 4), list(0, 0)))"), "5");

        // #413: is_positive_definite handles float matrices
        assert_eq!(
            run("is_positive_definite(list(list(2.5, 1.5), list(1.5, 2.5)))"),
            "true"
        );
        assert_eq!(
            run("is_positive_definite(list(list(1.0, 2.0), list(2.0, 1.0)))"),
            "false"
        );

        // #451: zeros and identity bound total entries rather than per-axis 256
        assert_eq!(run("dims(zeros(1, 257))"), "list(1, 257)");
        assert_eq!(run("dims(zeros(257, 1))"), "list(257, 1)");
    }

    #[test]
    fn dense_constructor_limits_apply_to_entries_and_empty_axes() {
        use crate::api::Config;
        use crate::api::Session;
        use crate::rules::testing::reduce_with;

        // Check the whole numeric payload without rendering two 65K-entry matrices.
        let session = Session::new();
        for (src, shape) in [
            ("zeros(1, 65536)", [1, 65_536]),
            ("identity(256)", [256, 256]),
        ] {
            let term = session.parse(src).expect("matrix constructor");
            let answer = session
                .compute(term, &Config::new())
                .expect("maximum size matrix");
            let (dims, entries) = answer.term.as_tensor().expect("dense matrix");
            assert_eq!(dims, shape);
            assert_eq!(entries.len(), 65_536);
            for (index, value) in entries.into_iter().enumerate() {
                let on_diagonal = shape[0] == 256 && index % 257 == 0;
                assert_eq!(
                    value,
                    f64::from(u8::from(on_diagonal)),
                    "{src}, index {index}"
                );
            }
        }
        for (src, arg) in [
            ("identity(257)", 0),
            ("zeros(257, 257)", 1),
            ("zeros(1, 65537)", 1),
            ("zeros(65537, 0)", 0),
            ("zeros(0, 65537)", 1),
            ("zeros(0, 18446744073709551616)", 1),
            ("identity(18446744073709551616)", 0),
            ("identity(-1)", 0),
            ("zeros(1/2, 1)", 0),
        ] {
            let ((text, reduced), diagnostics) =
                crate::kernel::diag::capture_all(|| reduce_with(&[linalg()], src, &[]));
            assert!(!reduced, "{src} unexpectedly returned {text}");
            assert!(
                diagnostics.iter().any(|diag| {
                    diag.arg == Some(arg)
                        && diag.op == src.split_once('(').unwrap().0
                        && diag.kind == crate::kernel::diag::DiagKind::Domain
                        && diag.message.contains("65536")
                }),
                "{src}: {diagnostics:?}"
            );
        }
    }
}
