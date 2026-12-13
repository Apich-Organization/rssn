//! The dynamic value type.
//!
//! [`Value`] is what crosses a dynamic call boundary: into
//! [`Session::call_value`](crate::api::Session::call_value), out of a
//! [`Plugin`](super::Plugin), through the C ABI, and over a process boundary
//! as deterministic CBOR.
//!
//! It is a *closed* type: a host can construct every value it will ever see,
//! and rssn can encode every one of them. That is what makes it usable as an
//! ABI. Anything rssn does not model is carried as
//! [`Value::Opaque`] — a kind tag and bytes the kernel never interprets —
//! so extension never needs a new variant.
//!
//! # Relation to terms
//!
//! Terms are the engine's representation; `Value` is the boundary's. The
//! mapping is deliberately partial in one direction and total in the other:
//!
//! * every [`Term`](crate::api::Term) has a `Value`
//!   ([`Term::to_value`](crate::api::Term::to_value)); a term that is not a
//!   number, a quantity or a tensor becomes [`Value::Term`], a handle to the
//!   term itself;
//! * every `Value` that mentions no handle becomes a term
//!   ([`Session::term_of`](crate::api::Session::term_of)). A `Value::Term`
//!   from *another* session is refused, because a node id means nothing
//!   outside the graph that minted it.
#![expect(
    clippy::useless_let_if_seq,
    reason = "bincode-next 3.2.1 derives generate mutable flags for field layout checks"
)]

use std::fmt;

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::ToPrimitive;
use serde::Deserialize;
use serde::Serialize;

use crate::graph::Number;
use crate::kernel::call::OpError;
use crate::kernel::signature::DimExpr;
use crate::kernel::signature::NatExpr;
use crate::kernel::signature::TypeExpr;

/// Identifies one [`Session`](crate::api::Session) for the lifetime of the
/// process.
///
/// Handles minted by one session are refused by another, which turns a
/// use-after-free of a term handle into an error instead of a wrong answer.
#[derive(
    Copy,
    Clone,
    Debug,
    PartialEq,
    Eq,
    PartialOrd,
    Ord,
    Hash,
    Serialize,
    Deserialize,
    bincode_next::Encode,
    bincode_next::Decode,
)]
pub struct SessionId(pub u64);

impl fmt::Display for SessionId {
    fn fmt(
        &self,
        f: &mut fmt::Formatter<'_>,
    ) -> fmt::Result {
        write!(f, "session#{}", self.0)
    }
}

/// An owned handle to a term of a session.
///
/// Unlike [`Term`](crate::api::Term), which borrows the session, a `TermRef`
/// is `Copy + Send + Sync` and owns nothing: it is a `(session, node)` pair.
/// It can be stored in a closure, sent to another thread and turned back
/// into a `Term` with
/// [`Session::term_ref`](crate::api::Session::term_ref) — on the session
/// that minted it.
#[derive(
    Copy,
    Clone,
    Debug,
    PartialEq,
    Eq,
    PartialOrd,
    Ord,
    Hash,
    Serialize,
    Deserialize,
    bincode_next::Encode,
    bincode_next::Decode,
)]
pub struct TermRef {
    /// The session that owns the node.
    pub session: SessionId,
    /// The node, as returned by [`Term::id`](crate::api::Term::id).
    pub node: u32,
}

/// An exact or floating complex number.
#[derive(
    Clone, Debug, PartialEq, Serialize, Deserialize, bincode_next::Encode, bincode_next::Decode,
)]
#[serde(rename_all = "snake_case")]
pub enum ComplexValue {
    /// Both parts exact.
    Exact {
        /// Real part.
        re: Number,
        /// Imaginary part.
        im: Number,
    },
    /// Both parts double precision.
    Float {
        /// Real part.
        re: f64,
        /// Imaginary part.
        im: f64,
    },
}

impl ComplexValue {
    /// The value as a double-precision pair, rounding exact parts.
    #[must_use]
    pub fn to_f64(&self) -> (f64, f64) {
        match self {
            | Self::Exact { re, im } => (re.to_f64(), im.to_f64()),
            | Self::Float { re, im } => (*re, *im),
        }
    }

    /// Whether both parts are exact.
    #[must_use]
    pub const fn is_exact(&self) -> bool {
        matches!(self, Self::Exact { .. })
    }
}

/// A unit definition carried by value: enough to print, convert and check a
/// quantity without a registry lookup.
#[derive(
    Clone,
    Debug,
    PartialEq,
    Eq,
    PartialOrd,
    Ord,
    Hash,
    Serialize,
    Deserialize,
    bincode_next::Encode,
    bincode_next::Decode,
)]
pub struct UnitValue {
    /// Symbolic name, as written in a term (`m`, `km`, `degC`).
    pub name: String,
    /// How it is printed (`m`, `°C`).
    pub display: String,
    /// Its dimension.
    pub dimension: DimExpr,
    /// Scale to coherent SI units, exact: `SI = value * scale + offset`.
    pub scale: ScaleValue,
    /// Additive offset for affine units, exact.
    pub offset: Option<ScaleValue>,
    /// Whether the unit is affine (a point scale such as `degC`).
    pub affine: bool,
    /// Other spellings that resolve to this unit.
    ///
    /// Carried so that a host can generate its unit table from the manifest
    /// alone: without the aliases it would have to consult
    /// [`UnitRegistry`](crate::dim::UnitRegistry) as a second source.
    pub aliases: Vec<String>,
    /// Whether SI prefixes may be attached (`km`, `µs`).
    pub prefixable: bool,
    /// Rough grouping (`length`, `time`, `derived`, ...).
    pub category: String,
    /// Version the unit appeared in.
    pub since: String,
}

/// A physical constant, as the manifest describes it.
///
/// The same shape as a [`UnitValue`] — a name, a dimension and an exact scale —
/// plus whether the value is exact by definition and, when it is not, its
/// standard uncertainty. A host that generates `Units.Constants` reads this and
/// nothing else.
#[derive(
    Clone, Debug, PartialEq, Eq, Serialize, Deserialize, bincode_next::Encode, bincode_next::Decode,
)]
pub struct ConstantValue {
    /// What it is called (`speed of light in vacuum`).
    pub name: String,
    /// The symbol it is written with (`c`).
    pub symbol: String,
    /// Its exact value in coherent SI units.
    pub value: ScaleValue,
    /// What it measures.
    pub dimension: DimExpr,
    /// The coherent SI unit it is expressed in (`m/s`).
    pub unit: String,
    /// Whether the value is exact by definition.
    pub exact: bool,
    /// The standard uncertainty, when the value is measured.
    pub uncertainty: Option<ScaleValue>,
    /// Where the value comes from (`CODATA 2022`, `SI 2019 definition`).
    pub source: String,
}

/// An exact scale factor `rat * pi^pi`.
#[derive(
    Clone,
    Debug,
    PartialEq,
    Eq,
    PartialOrd,
    Ord,
    Hash,
    Serialize,
    Deserialize,
    bincode_next::Encode,
    bincode_next::Decode,
)]
pub struct ScaleValue {
    /// Numerator and denominator of the rational factor.
    #[bincode(with_serde)]
    pub numer: BigInt,
    /// Denominator of the rational factor, always positive.
    #[bincode(with_serde)]
    pub denom: BigInt,
    /// Power of pi in the factor.
    pub pi: i32,
}

impl ScaleValue {
    /// The scale `1`.
    #[must_use]
    pub fn one() -> Self {
        Self {
            numer: BigInt::from(1),
            denom: BigInt::from(1),
            pi: 0,
        }
    }

    /// The exact rational value of the scale, ignoring any factor of pi.
    #[must_use]
    pub fn rational(&self) -> BigRational {
        BigRational::new(self.numer.clone(), self.denom.clone())
    }
}

impl From<BigRational> for ScaleValue {
    fn from(value: BigRational) -> Self {
        let (numer, denom) = value.into();
        Self { numer, denom, pi: 0 }
    }
}

/// A value with a unit: `3 m`, `20 degC`.
#[derive(
    Clone, Debug, PartialEq, Serialize, Deserialize, bincode_next::Encode, bincode_next::Decode,
)]
pub struct QuantityValue {
    /// The numeric part.
    pub value: Box<Value>,
    /// The unit.
    pub unit: UnitValue,
}

/// A dense tensor in row-major order.
#[derive(
    Clone, Debug, PartialEq, Serialize, Deserialize, bincode_next::Encode, bincode_next::Decode,
)]
pub struct TensorValue {
    /// Extents, outermost first. Empty for a scalar.
    pub shape: Vec<usize>,
    /// Elements, row-major. `data.len()` is the product of `shape`.
    pub data: Vec<Value>,
    /// What the elements are.
    ///
    /// Carried rather than derived from `data.first()`, which reported `Real`
    /// for an empty tensor and the type of the first *stored* entry for a
    /// sparse one — both guesses, and both wrong for a tensor that was built
    /// with a declared element type.
    pub elem: TypeExpr,
}

impl TensorValue {
    /// A rank-0 tensor holding `value`.
    #[must_use]
    pub fn scalar(value: Value) -> Self {
        Self {
            shape: Vec::new(),
            elem: value.type_expr(),
            data: vec![value],
        }
    }

    /// A rank-1 tensor.
    #[must_use]
    pub fn vector(data: Vec<Value>) -> Self {
        let len = data.len();
        let elem = data.first().map_or(TypeExpr::Real, Value::type_expr);
        Self {
            shape: vec![len],
            elem,
            data,
        }
    }

    /// A tensor whose element type the caller knows even when the data is
    /// empty — the case `vector` can only guess at.
    #[must_use]
    pub const fn of(
        shape: Vec<usize>,
        data: Vec<Value>,
        elem: TypeExpr,
    ) -> Self {
        Self { shape, data, elem }
    }

    /// The rank.
    #[must_use]
    pub const fn rank(&self) -> usize {
        self.shape.len()
    }

    /// The number of elements the shape implies, saturated to `usize::MAX`.
    #[must_use]
    pub fn extent(&self) -> usize {
        Self::checked_extent(&self.shape).unwrap_or(usize::MAX)
    }

    /// Whether `data` matches `shape`.
    #[must_use]
    pub fn is_consistent(&self) -> bool {
        Self::checked_extent(&self.shape) == Some(self.data.len())
    }

    pub(crate) fn checked_extent(shape: &[usize]) -> Option<usize> {
        if shape.contains(&0) {
            Some(0)
        } else {
            shape
                .iter()
                .try_fold(1usize, |size, &n| size.checked_mul(n))
        }
    }
}

/// How a sparse tensor stores its entries.
#[derive(
    Copy,
    Clone,
    Debug,
    PartialEq,
    Eq,
    Serialize,
    Deserialize,
    bincode_next::Encode,
    bincode_next::Decode,
)]
#[serde(rename_all = "snake_case")]
pub enum SparseFormat {
    /// Compressed sparse row.
    Csr,
    /// Compressed sparse column.
    Csc,
    /// Coordinate list.
    Coo,
}

/// A sparse tensor.
#[derive(
    Clone, Debug, PartialEq, Serialize, Deserialize, bincode_next::Encode, bincode_next::Decode,
)]
pub struct SparseValue {
    /// Extents, outermost first.
    pub shape: Vec<usize>,
    /// Storage format.
    pub format: SparseFormat,
    /// Flat row-major indices of the stored entries, ascending.
    pub indices: Vec<u64>,
    /// The stored entries, in the order of `indices`.
    pub data: Vec<Value>,
}

impl SparseValue {
    /// Number of nonzero entries stored.
    #[must_use]
    pub const fn nnz(&self) -> usize {
        self.indices.len()
    }

    /// Computes the Frobenius (L2) norm of the entries.
    #[must_use]
    pub fn norm(&self) -> f64 {
        let mut sum = 0.0_f64;
        for v in &self.data {
            let x = value_to_f64(v);
            sum += x * x;
        }
        sum.sqrt()
    }

    /// Transposes a 2D sparse matrix, swapping rows and columns.
    /// Preserves shape [cols, rows] even when nnz == 0.
    #[must_use]
    pub fn transpose(&self) -> Self {
        if self.shape.len() != 2 {
            let mut reversed = self.shape.clone();
            reversed.reverse();
            return Self {
                shape: reversed,
                format: self.format,
                indices: Vec::new(),
                data: Vec::new(),
            };
        }
        let rows = self.shape[0];
        let cols = self.shape[1];
        if self.indices.is_empty() {
            return Self {
                shape: vec![cols, rows],
                format: self.format,
                indices: Vec::new(),
                data: Vec::new(),
            };
        }
        let cols_u64 = cols as u64;
        let rows_u64 = rows as u64;
        let mut entries: Vec<(u64, Value)> = self
            .indices
            .iter()
            .zip(&self.data)
            .map(|(&idx, val)| {
                let r = idx / cols_u64;
                let c = idx % cols_u64;
                let new_idx = c * rows_u64 + r;
                (new_idx, val.clone())
            })
            .collect();
        entries.sort_by_key(|(idx, _)| *idx);
        let mut new_indices = Vec::with_capacity(entries.len());
        let mut new_data = Vec::with_capacity(entries.len());
        for (idx, val) in entries {
            new_indices.push(idx);
            new_data.push(val);
        }
        Self {
            shape: vec![cols, rows],
            format: self.format,
            indices: new_indices,
            data: new_data,
        }
    }

    /// Converts to dense `TensorValue`, preserving shape.
    #[must_use]
    pub fn to_tensor(&self) -> TensorValue {
        let total: usize = self.shape.iter().product();
        let mut dense_data = vec![Value::zero(); total];
        for (&idx, val) in self.indices.iter().zip(&self.data) {
            let idx = idx as usize;
            if idx < dense_data.len() {
                dense_data[idx] = val.clone();
            }
        }
        TensorValue {
            shape: self.shape.clone(),
            data: dense_data,
            elem: crate::kernel::signature::TypeExpr::Int,
        }
    }
}

fn value_to_f64(v: &Value) -> f64 {
    match v {
        | Value::Int(n) => num_traits::ToPrimitive::to_f64(n).unwrap_or(0.0),
        | Value::Real(r) => r.to_f64(),
        | Value::Float(f) => *f,
        | Value::Quantity(q) => value_to_f64(&q.value),
        | _ => 0.0,
    }
}

/// A record: named fields in declaration order.
#[derive(
    Clone, Debug, PartialEq, Serialize, Deserialize, bincode_next::Encode, bincode_next::Decode,
)]
pub struct RecordValue {
    /// Field names and values.
    pub fields: Vec<(String, Value)>,
}

impl RecordValue {
    /// The value of a field.
    #[must_use]
    pub fn get(
        &self,
        name: &str,
    ) -> Option<&Value> {
        self.fields
            .iter()
            .find(|(field, _)| field == name)
            .map(|(_, value)| value)
    }
}

/// A tagged union value.
#[derive(
    Clone, Debug, PartialEq, Serialize, Deserialize, bincode_next::Encode, bincode_next::Decode,
)]
pub struct VariantValue {
    /// The tag.
    pub tag: String,
    /// The payload.
    pub payload: Vec<Value>,
}

/// A callback the host supplies for a higher-order call.
///
/// The index refers to the callback table of the
/// [`CallCtx`](super::CallCtx) of the call in progress; it is not a global
/// identifier.
#[derive(
    Copy,
    Clone,
    Debug,
    PartialEq,
    Eq,
    PartialOrd,
    Ord,
    Hash,
    Serialize,
    Deserialize,
    bincode_next::Encode,
    bincode_next::Decode,
)]
pub struct CallbackRef(pub u32);

/// A value whose dimension is only known at run time.
#[derive(
    Clone, Debug, PartialEq, Serialize, Deserialize, bincode_next::Encode, bincode_next::Decode,
)]
pub struct DynValue {
    /// The value.
    pub value: Box<Value>,
    /// Its dimension.
    pub dim: DimExpr,
}

/// A value rssn does not interpret: a host type, or a plugin's own data.
#[derive(
    Clone, Debug, PartialEq, Eq, Serialize, Deserialize, bincode_next::Encode, bincode_next::Decode,
)]
pub struct OpaqueValue {
    /// What the bytes mean, by convention `vendor/type`.
    pub kind: String,
    /// The payload, opaque to the kernel.
    pub bytes: Vec<u8>,
}

/// Which variant a [`Value`] is, without its payload.
///
/// A host that generates bindings needs to know, per variant, whether the
/// value can be passed *into* an operator or only returned by one; see
/// [`ValueKindInfo`].
#[derive(
    Copy,
    Clone,
    Debug,
    PartialEq,
    Eq,
    PartialOrd,
    Ord,
    Hash,
    Serialize,
    Deserialize,
    bincode_next::Encode,
    bincode_next::Decode,
)]
#[serde(rename_all = "snake_case")]
pub enum ValueKind {
    /// An exact integer.
    Int,
    /// An exact rational or a symbolic real.
    Real,
    /// A double-precision float.
    Float,
    /// A complex number.
    Complex,
    /// A truth value.
    Bool,
    /// Text.
    String,
    /// A free symbol.
    Symbol,
    /// A unit.
    Unit,
    /// A value with a unit.
    Quantity,
    /// A dense tensor.
    Tensor,
    /// A sparse tensor.
    Sparse,
    /// A record.
    Record,
    /// A tagged union.
    Variant,
    /// A handle to a term.
    Term,
    /// A host callback.
    Function,
    /// A value with a run-time dimension.
    Dyn,
    /// Host data.
    Opaque,
}

impl fmt::Display for ValueKind {
    fn fmt(
        &self,
        f: &mut fmt::Formatter<'_>,
    ) -> fmt::Result {
        let name = match self {
            | Self::Int => "int",
            | Self::Real => "real",
            | Self::Float => "float",
            | Self::Complex => "complex",
            | Self::Bool => "bool",
            | Self::String => "string",
            | Self::Symbol => "symbol",
            | Self::Unit => "unit",
            | Self::Quantity => "quantity",
            | Self::Tensor => "tensor",
            | Self::Sparse => "sparse",
            | Self::Record => "record",
            | Self::Variant => "variant",
            | Self::Term => "term",
            | Self::Function => "function",
            | Self::Dyn => "dyn",
            | Self::Opaque => "opaque",
        };
        f.write_str(name)
    }
}

/// Whether a [`Value`] variant can cross the boundary, and how.
#[derive(
    Clone, Debug, PartialEq, Eq, Serialize, Deserialize, bincode_next::Encode, bincode_next::Decode,
)]
pub struct ValueKindInfo {
    /// The variant.
    pub kind: ValueKind,
    /// `Session::term_of` can turn it into a node of the expression graph, so
    /// any operator can take it as an argument.
    pub in_term_graph: bool,
    /// What to do instead when it cannot.
    pub note: String,
}

impl ValueKindInfo {
    /// Every variant, in declaration order.
    ///
    /// This is the table a generated binding reads: a variant with
    /// `in_term_graph = false` may only be passed to an operator with a
    /// dynamic evaluator, or returned.
    #[must_use]
    pub fn all() -> Vec<Self> {
        let entry = |kind: ValueKind, in_term_graph: bool, note: &str| {
            Self {
                kind,
                in_term_graph,
                note: note.to_owned(),
            }
        };
        vec![
            entry(ValueKind::Int, true, ""),
            entry(ValueKind::Real, true, ""),
            entry(ValueKind::Float, true, ""),
            entry(
                ValueKind::Complex,
                false,
                "a complex literal enters the graph only when its imaginary part is zero",
            ),
            entry(ValueKind::Bool, true, ""),
            entry(ValueKind::String, true, ""),
            entry(ValueKind::Symbol, true, ""),
            entry(
                ValueKind::Unit,
                false,
                "a unit is a definition, not a number: `term_of` refuses it; pass \
                 `quantity(value, unit)` instead (a unit is accepted directly only \
                 in a declared unit parameter, such as `quantity`'s second argument)",
            ),
            entry(ValueKind::Quantity, true, ""),
            entry(ValueKind::Tensor, true, "nested `list` nodes"),
            entry(
                ValueKind::Sparse,
                false,
                "no sparse literal in the graph; pass it to a dynamic evaluator",
            ),
            entry(
                ValueKind::Record,
                false,
                "records are results and dynamic-evaluator arguments",
            ),
            entry(
                ValueKind::Variant,
                false,
                "variants are results and dynamic-evaluator arguments",
            ),
            entry(ValueKind::Term, true, ""),
            entry(
                ValueKind::Function,
                false,
                "host callbacks reach higher-order operators through `call_ho`",
            ),
            entry(ValueKind::Dyn, true, ""),
            entry(
                ValueKind::Opaque,
                false,
                "host data the kernel does not interpret",
            ),
        ]
    }
}

/// A dynamically typed value.
#[derive(
    Clone, Debug, PartialEq, Serialize, Deserialize, bincode_next::Encode, bincode_next::Decode,
)]
#[serde(rename_all = "snake_case")]
pub enum Value {
    /// An exact integer.
    Int(#[bincode(with_serde)] BigInt),
    /// An exact rational, or a symbolic real when it came from a term.
    Real(Number),
    /// A double-precision float.
    Float(f64),
    /// A complex number.
    Complex(ComplexValue),
    /// A truth value.
    Bool(bool),
    /// Text.
    String(String),
    /// A free symbol of the expression graph.
    ///
    /// Distinct from [`Value::String`] because the two are not interchangeable
    /// at the boundary: a string is data an operator may concatenate, a symbol
    /// is a hole in an expression that an operator may differentiate against.
    Symbol(String),
    /// A unit, not a quantity.
    Unit(UnitValue),
    /// A value with a unit.
    Quantity(QuantityValue),
    /// A dense tensor.
    Tensor(TensorValue),
    /// A sparse tensor.
    Sparse(SparseValue),
    /// A record.
    Record(RecordValue),
    /// A tagged union.
    Variant(VariantValue),
    /// A handle to a term of the calling session.
    Term(TermRef),
    /// A host callback, for higher-order operators.
    Function(CallbackRef),
    /// A value with a run-time dimension.
    Dyn(DynValue),
    /// Host data the kernel does not interpret.
    Opaque(OpaqueValue),
}

impl Value {
    /// Which variant this is, without its payload.
    #[must_use]
    pub const fn kind(&self) -> ValueKind {
        match self {
            | Self::Int(_) => ValueKind::Int,
            | Self::Real(_) => ValueKind::Real,
            | Self::Float(_) => ValueKind::Float,
            | Self::Complex(_) => ValueKind::Complex,
            | Self::Bool(_) => ValueKind::Bool,
            | Self::String(_) => ValueKind::String,
            | Self::Symbol(_) => ValueKind::Symbol,
            | Self::Unit(_) => ValueKind::Unit,
            | Self::Quantity(_) => ValueKind::Quantity,
            | Self::Tensor(_) => ValueKind::Tensor,
            | Self::Sparse(_) => ValueKind::Sparse,
            | Self::Record(_) => ValueKind::Record,
            | Self::Variant(_) => ValueKind::Variant,
            | Self::Term(_) => ValueKind::Term,
            | Self::Function(_) => ValueKind::Function,
            | Self::Dyn(_) => ValueKind::Dyn,
            | Self::Opaque(_) => ValueKind::Opaque,
        }
    }

    /// The value `0`.
    #[must_use]
    pub fn zero() -> Self {
        Self::Int(BigInt::from(0))
    }

    /// An exact integer.
    #[must_use]
    pub fn int(value: impl Into<BigInt>) -> Self {
        Self::Int(value.into())
    }

    /// An exact rational.
    #[must_use]
    pub fn rational(value: BigRational) -> Self {
        if value.is_integer() {
            Self::Int(value.to_integer())
        } else {
            Self::Real(Number::rat(value))
        }
    }

    /// The value as an exact number, when it is one.
    #[must_use]
    pub fn as_number(&self) -> Option<Number> {
        match self {
            | Self::Int(n) => Some(Number::Int(n.clone())),
            | Self::Real(n) => Some(n.clone()),
            | Self::Float(f) => Some(Number::from(*f)),
            | _ => None,
        }
    }

    /// The value as an exact rational, when it is one.
    #[must_use]
    pub fn as_rational(&self) -> Option<BigRational> {
        self.as_number().and_then(|n| n.to_rational())
    }

    /// The value as a float, when it has one.
    #[must_use]
    pub fn as_f64(&self) -> Option<f64> {
        match self {
            | Self::Int(n) => n.to_f64(),
            | Self::Real(n) => Some(n.to_f64()),
            | Self::Float(f) => Some(*f),
            | _ => None,
        }
    }

    /// Whether the value is a scalar number.
    #[must_use]
    pub const fn is_number(&self) -> bool {
        matches!(self, Self::Int(_) | Self::Real(_) | Self::Float(_))
    }

    /// Whether the value is exactly zero.
    #[must_use]
    pub fn is_zero(&self) -> bool {
        match self {
            | Self::Int(n) => n.sign() == num_bigint::Sign::NoSign,
            | Self::Real(n) => n.is_zero(),
            | Self::Float(f) => *f == 0.0,
            | _ => false,
        }
    }

    /// Nonzero count when the value is a sparse or dense tensor.
    #[must_use]
    pub fn nnz(&self) -> Option<usize> {
        match self {
            | Self::Sparse(s) => Some(s.nnz()),
            | Self::Tensor(t) => Some(t.data.iter().filter(|v| !v.is_zero()).count()),
            | _ => None,
        }
    }

    /// Transpose of a 2D sparse value or dense tensor, preserving shape.
    #[must_use]
    pub fn transpose(&self) -> Option<Self> {
        match self {
            | Self::Sparse(s) => Some(Self::Sparse(s.transpose())),
            | Self::Tensor(t) => {
                if t.shape.len() != 2 {
                    return None;
                }
                let rows = t.shape[0];
                let cols = t.shape[1];
                let mut data = vec![Self::zero(); rows * cols];
                for r in 0..rows {
                    for c in 0..cols {
                        data[c * rows + r] = t.data[r * cols + c].clone();
                    }
                }
                Some(Self::Tensor(TensorValue {
                    shape: vec![cols, rows],
                    data,
                    elem: t.elem.clone(),
                }))
            },
            | _ => None,
        }
    }

    /// Frobenius norm of a sparse or dense tensor.
    #[must_use]
    pub fn norm(&self) -> Option<f64> {
        match self {
            | Self::Sparse(s) => Some(s.norm()),
            | Self::Tensor(t) => {
                let mut sum = 0.0_f64;
                for v in &t.data {
                    let x = value_to_f64(v);
                    sum += x * x;
                }
                Some(sum.sqrt())
            },
            | _ => None,
        }
    }

    /// The type of the value, for error reporting.
    #[must_use]
    pub fn type_expr(&self) -> TypeExpr {
        match self {
            | Self::Int(_) => TypeExpr::Int,
            | Self::Real(_) => TypeExpr::Real,
            | Self::Float(_) => TypeExpr::Float,
            | Self::Complex(_) => TypeExpr::Complex,
            | Self::Bool(_) => TypeExpr::Bool,
            | Self::String(_) => TypeExpr::String,
            | Self::Symbol(_) => TypeExpr::Symbol,
            | Self::Unit(u) => TypeExpr::Unit(u.dimension.clone()),
            | Self::Quantity(q) => {
                TypeExpr::Dim(Box::new(q.value.type_expr()), q.unit.dimension.clone())
            },
            | Self::Tensor(t) => {
                TypeExpr::Tensor {
                    rank: NatExpr::Lit(u64::try_from(t.rank()).unwrap_or(u64::MAX)),
                    shape: Some(
                        t.shape
                            .iter()
                            .map(|&n| NatExpr::Lit(u64::try_from(n).unwrap_or(u64::MAX)))
                            .collect(),
                    ),
                    elem: Box::new(t.elem.clone()),
                }
            },
            | Self::Sparse(s) => {
                TypeExpr::Sparse {
                    format: match s.format {
                        | SparseFormat::Csr => "csr".to_owned(),
                        | SparseFormat::Csc => "csc".to_owned(),
                        | SparseFormat::Coo => "coo".to_owned(),
                    },
                    rank: NatExpr::Lit(u64::try_from(s.shape.len()).unwrap_or(u64::MAX)),
                    // Still derived: a sparse value carries no element type of its
                    // own, and nothing in this crate constructs one, so there is
                    // no producer to take the type from. A tensor that is known to
                    // be sparse should carry one, and this arm should read it.
                    elem: Box::new(s.data.first().map_or(TypeExpr::Real, Self::type_expr)),
                }
            },
            | Self::Record(r) => {
                TypeExpr::Record(
                    r.fields
                        .iter()
                        .map(|(name, value)| (name.clone(), value.type_expr()))
                        .collect(),
                )
            },
            | Self::Variant(v) => {
                TypeExpr::Variant(vec![(
                    v.tag.clone(),
                    v.payload.iter().map(Self::type_expr).collect(),
                )])
            },
            | Self::Term(_) => {
                TypeExpr::Dyn(crate::kernel::signature::RepExpr {
                    repr: "term".to_owned(),
                    dim: None,
                })
            },
            | Self::Function(_) => TypeExpr::Opaque("unresolved callback handle".into()),
            | Self::Dyn(d) => {
                TypeExpr::Dyn(crate::kernel::signature::RepExpr {
                    repr: "dyn".to_owned(),
                    dim: Some(d.dim.clone()),
                })
            },
            | Self::Opaque(o) => TypeExpr::Opaque(o.kind.clone()),
        }
    }

    /// The dimension this value is known to carry, when it is a quantity.
    #[must_use]
    pub const fn dimension(&self) -> Option<&DimExpr> {
        match self {
            | Self::Quantity(q) => Some(&q.unit.dimension),
            | Self::Unit(u) => Some(&u.dimension),
            | Self::Dyn(d) => Some(&d.dim),
            | _ => None,
        }
    }

    /// Attaches a concrete physical dimension to a Float or dense Float tensor.
    ///
    /// Magnitudes must already be in coherent units. An attached dimension
    /// preserves tensor shape and the Float representation. A dimensionless
    /// witness keeps a Float unwrapped. A coherent Float already carrying the
    /// same dimension may be attached again.
    ///
    /// # Errors
    /// Fails for nonconcrete dimensions, conflicting witnesses, unsupported
    /// value kinds or inconsistent tensor storage.
    pub fn with_coherent_dimension(
        &self,
        dimension: &DimExpr,
    ) -> Result<Self, OpError> {
        let canonical = |dim: &DimExpr| {
            crate::dim::units::canonical_dimension_expression(dim)
                .map_err(|error| OpError::Domain(error.to_string()))
        };
        let dimension = canonical(dimension)?;
        let check_dimension = |current: &DimExpr| {
            if current == &dimension || canonical(current)? == dimension {
                Ok(())
            } else {
                Err(OpError::Domain(
                    "coherent Float has a conflicting dimension".into(),
                ))
            }
        };
        let measure = |value: &Self, declared: Option<&DimExpr>| {
            let magnitude = match value {
                | Self::Float(magnitude) => *magnitude,
                | Self::Dyn(dynamic) => {
                    if declared.is_none_or(|declared| declared != &dynamic.dim) {
                        check_dimension(&dynamic.dim)?;
                    }
                    let Self::Float(magnitude) = dynamic.value.as_ref() else {
                        return Err(OpError::Domain("expected a coherent Float scalar".into()));
                    };
                    *magnitude
                },
                | _ => return Err(OpError::Domain("expected a coherent Float scalar".into())),
            };
            Ok(if dimension == DimExpr::Dimless {
                Self::Float(magnitude)
            } else {
                Self::Dyn(DynValue {
                    value: Box::new(Self::Float(magnitude)),
                    dim: dimension.clone(),
                })
            })
        };
        let Self::Tensor(tensor) = self else {
            return measure(self, None);
        };
        let declared = match &tensor.elem {
            | TypeExpr::Float => None,
            | TypeExpr::Dim(inner, current) if inner.as_ref() == &TypeExpr::Float => {
                check_dimension(current)?;
                Some(current)
            },
            | _ => return Err(OpError::Domain("expected a dense Float tensor".into())),
        };
        if TensorValue::checked_extent(&tensor.shape) != Some(tensor.data.len()) {
            return Err(OpError::Domain(
                "tensor shape does not match its data".into(),
            ));
        }
        let data = tensor
            .data
            .iter()
            .map(|value| {
                if declared.is_none() && !matches!(value, Self::Float(_)) {
                    return Err(OpError::Domain(
                        "unmeasured Float tensor has a non-Float element".into(),
                    ));
                }
                measure(value, declared)
            })
            .collect::<Result<_, _>>()?;
        let elem = if dimension == DimExpr::Dimless {
            TypeExpr::Float
        } else {
            TypeExpr::Float.with_dim(dimension)
        };
        Ok(Self::Tensor(TensorValue::of(
            tensor.shape.clone(),
            data,
            elem,
        )))
    }

    /// The encoding of this value as deterministic CBOR.
    ///
    /// # Errors
    /// See [`encode_cbor`](super::codec::encode_cbor).
    pub fn to_cbor(&self) -> Result<Vec<u8>, super::codec::CodecError> {
        super::codec::encode_cbor(self)
    }

    /// Reads a value written by [`Value::to_cbor`].
    ///
    /// # Errors
    /// See [`decode_cbor`](super::codec::decode_cbor).
    pub fn from_cbor(bytes: &[u8]) -> Result<Self, super::codec::CodecError> {
        super::codec::decode_cbor(bytes)
    }
}

impl fmt::Display for Value {
    fn fmt(
        &self,
        f: &mut fmt::Formatter<'_>,
    ) -> fmt::Result {
        match self {
            | Self::Int(n) => write!(f, "{n}"),
            | Self::Real(n) => write!(f, "{n}"),
            | Self::Float(x) => write!(f, "{x}"),
            | Self::Complex(c) => {
                let (re, im) = c.to_f64();
                write!(f, "{re}{}{im}i", if im < 0.0 { "-" } else { "+" })
            },
            | Self::Bool(b) => write!(f, "{b}"),
            | Self::String(s) => write!(f, "{s:?}"),
            | Self::Symbol(s) => f.write_str(s),
            | Self::Unit(u) => f.write_str(&u.display),
            | Self::Quantity(q) => write!(f, "{} {}", q.value, q.unit.display),
            | Self::Tensor(t) => write!(f, "<tensor {:?}>", t.shape),
            | Self::Sparse(s) => write!(f, "<sparse {:?} {} entries>", s.shape, s.data.len()),
            | Self::Record(r) => {
                f.write_str("{")?;
                for (i, (name, value)) in r.fields.iter().enumerate() {
                    if i > 0 {
                        f.write_str(", ")?;
                    }
                    write!(f, "{name}: {value}")?;
                }
                f.write_str("}")
            },
            | Self::Variant(v) => write!(f, "{} {:?}", v.tag, v.payload.len()),
            | Self::Term(t) => write!(f, "term#{}", t.node),
            | Self::Function(c) => write!(f, "<callback {}>", c.0),
            | Self::Dyn(d) => write!(f, "{}", d.value),
            | Self::Opaque(o) => write!(f, "<{}: {} bytes>", o.kind, o.bytes.len()),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_round_trip() {
        let values = [
            Value::int(7_i32),
            Value::rational(BigRational::new(BigInt::from(1), BigInt::from(3))),
            Value::Float(2.5),
            Value::Bool(true),
            Value::String("x".to_owned()),
        ];
        for value in values {
            let bytes = value.to_cbor().unwrap_or_else(|e| panic!("{e}"));
            let back = Value::from_cbor(&bytes).unwrap_or_else(|e| panic!("{e}"));
            assert_eq!(back, value);
        }
    }

    #[test]
    fn exact_arithmetic_survives_the_boundary() {
        let third = Value::rational(BigRational::new(BigInt::from(1), BigInt::from(3)));
        assert!(third.as_number().is_some_and(|n| n.is_exact()));
        assert_eq!(Value::int(6_i32).as_f64(), Some(6.0));
        assert!(Value::int(0_i32).is_zero());
    }

    #[test]
    fn an_empty_tensor_reports_the_element_type_it_was_given() {
        // `data.first()` answered `Real` for an empty tensor whatever it held.
        let empty = TensorValue::of(vec![0, 3], Vec::new(), TypeExpr::Int);
        let TypeExpr::Tensor { elem, .. } = Value::Tensor(empty).type_expr() else {
            panic!("expected a tensor type");
        };
        assert_eq!(*elem, TypeExpr::Int);
    }

    #[test]
    fn tensors_report_shape_and_type() {
        let t = TensorValue {
            shape: vec![2, 2],
            elem: TypeExpr::Int,
            data: vec![Value::int(1), Value::int(2), Value::int(3), Value::int(4)],
        };
        assert!(t.is_consistent());
        assert_eq!(t.rank(), 2);
        assert_eq!(t.extent(), 4);
        let TypeExpr::Tensor { rank, shape, .. } = Value::Tensor(t).type_expr() else {
            panic!("expected a tensor type");
        };
        assert_eq!(rank, NatExpr::Lit(2));
        assert_eq!(shape.map(|s| s.len()), Some(2));
    }

    #[test]
    fn opaque_values_carry_their_kind() {
        let value = Value::Opaque(OpaqueValue {
            kind: "acme/poly".to_owned(),
            bytes: vec![1, 2, 3],
        });
        let bytes = value.to_cbor().unwrap_or_else(|e| panic!("{e}"));
        assert_eq!(Value::from_cbor(&bytes), Ok(value));
    }
}
