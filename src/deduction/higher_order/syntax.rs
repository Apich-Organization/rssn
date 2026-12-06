//! Shared syntax for checked sequents and their evidence.

use std::collections::BTreeMap;
use std::sync::Arc;

use crate::deduction::Rational;

/// The simple type of a term. Quantifiers can bind any of these types.
#[derive(Clone, Debug, Eq, Hash, PartialEq)]
pub enum Sort {
    /// A proposition.
    Prop,
    /// A finite exact real, interpreted by the ordered-real checker.
    Real,
    /// A named base type with no implicit axioms.
    Base(Arc<str>),
    /// A unary function. Nested arrows express multiple arguments.
    Arrow(Arc<Self>, Arc<Self>),
}

impl Sort {
    /// Construct a named base type.
    #[must_use]
    pub fn base(name: impl Into<Arc<str>>) -> Self {
        Self::Base(name.into())
    }

    /// Construct a function type from its domain and codomain.
    #[must_use]
    pub fn arrow(
        domain: Self,
        codomain: Self,
    ) -> Self {
        Self::Arrow(Arc::new(domain), Arc::new(codomain))
    }
}

/// A simply typed expression or proposition. Its type is checked on entry.
#[derive(Clone, Debug, Eq, Hash, PartialEq)]
pub enum Term {
    /// A named constant from the signature.
    Constant(Arc<str>),
    /// A zero-based parameter in the sequent's environment.
    Parameter(u32),
    /// A de Bruijn index, counted outwards from the innermost binder.
    Bound(u32),
    /// A rigid variable introduced by a certificate rule.
    Eigen(u32),
    /// Function application.
    Apply(Arc<Self>, Arc<Self>),
    /// Function abstraction. The body has one additional bound variable.
    Lambda(Sort, Arc<Self>),
    /// Equality between two terms of the same type.
    Equal(Arc<Self>, Arc<Self>),
    /// An exact real constant.
    Real(Rational),
    /// Addition of finite exact reals.
    AddReal(Arc<Self>, Arc<Self>),
    /// Multiplication of finite exact reals.
    MultiplyReal(Arc<Self>, Arc<Self>),
    /// Strict order on finite exact reals.
    Less(Arc<Self>, Arc<Self>),
    /// Non-strict order on finite exact reals.
    LessEqual(Arc<Self>, Arc<Self>),
    /// The proposition that always holds.
    Truth,
    /// The proposition that never holds.
    Falsehood,
    /// Implication.
    Implies(Arc<Self>, Arc<Self>),
    /// Conjunction.
    And(Arc<Self>, Arc<Self>),
    /// Disjunction.
    Or(Arc<Self>, Arc<Self>),
    /// Universal quantification; the body is a proposition.
    Forall(Sort, Arc<Self>),
    /// Existential quantification; the body is a proposition.
    Exists(Sort, Arc<Self>),
}

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) enum Binary {
    Apply,
    Equal,
    AddReal,
    MultiplyReal,
    Less,
    LessEqual,
    Implies,
    And,
    Or,
}

impl Binary {
    pub(crate) fn build(
        self,
        a: Term,
        b: Term,
    ) -> Term {
        match self {
            | Self::Apply => a.apply(b),
            | Self::Equal => a.equal(b),
            | Self::AddReal => a.add_real(b),
            | Self::MultiplyReal => a.multiply_real(b),
            | Self::Less => a.less(b),
            | Self::LessEqual => a.less_equal(b),
            | Self::Implies => a.implies(b),
            | Self::And => a.and(b),
            | Self::Or => a.or(b),
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) enum Binder {
    Lambda,
    Forall,
    Exists,
}

impl Binder {
    pub(crate) fn build(
        self,
        sort: Sort,
        body: Term,
    ) -> Term {
        match self {
            | Self::Lambda => Term::lambda(sort, body),
            | Self::Forall => Term::forall(sort, body),
            | Self::Exists => Term::exists(sort, body),
        }
    }
}

pub(crate) enum Structure<'a> {
    Binary(Binary, &'a Term, &'a Term),
    Binder(Binder, &'a Sort, &'a Term),
    Atom,
}

impl Term {
    pub(crate) fn structure(&self) -> Structure<'_> {
        match self {
            | Self::Apply(a, b) => Structure::Binary(Binary::Apply, a, b),
            | Self::Equal(a, b) => Structure::Binary(Binary::Equal, a, b),
            | Self::AddReal(a, b) => Structure::Binary(Binary::AddReal, a, b),
            | Self::MultiplyReal(a, b) => Structure::Binary(Binary::MultiplyReal, a, b),
            | Self::Less(a, b) => Structure::Binary(Binary::Less, a, b),
            | Self::LessEqual(a, b) => Structure::Binary(Binary::LessEqual, a, b),
            | Self::Implies(a, b) => Structure::Binary(Binary::Implies, a, b),
            | Self::And(a, b) => Structure::Binary(Binary::And, a, b),
            | Self::Or(a, b) => Structure::Binary(Binary::Or, a, b),
            | Self::Lambda(sort, body) => Structure::Binder(Binder::Lambda, sort, body),
            | Self::Forall(sort, body) => Structure::Binder(Binder::Forall, sort, body),
            | Self::Exists(sort, body) => Structure::Binder(Binder::Exists, sort, body),
            | _ => Structure::Atom,
        }
    }

    /// Refer to a constant by its signature identity.
    #[must_use]
    pub fn constant(name: impl Into<Arc<str>>) -> Self {
        Self::Constant(name.into())
    }

    /// Apply a function to one argument.
    #[must_use]
    pub fn apply(
        self,
        argument: Self,
    ) -> Self {
        Self::Apply(Arc::new(self), Arc::new(argument))
    }

    /// Compare terms for equality.
    #[must_use]
    pub fn equal(
        self,
        other: Self,
    ) -> Self {
        Self::Equal(Arc::new(self), Arc::new(other))
    }

    /// Add two exact-real expressions.
    #[must_use]
    pub fn add_real(
        self,
        other: Self,
    ) -> Self {
        Self::AddReal(Arc::new(self), Arc::new(other))
    }

    /// Multiply two exact-real expressions.
    #[must_use]
    pub fn multiply_real(
        self,
        other: Self,
    ) -> Self {
        Self::MultiplyReal(Arc::new(self), Arc::new(other))
    }

    /// Compare exact-real expressions with strict order.
    #[must_use]
    pub fn less(
        self,
        other: Self,
    ) -> Self {
        Self::Less(Arc::new(self), Arc::new(other))
    }

    /// Compare exact-real expressions with non-strict order.
    #[must_use]
    pub fn less_equal(
        self,
        other: Self,
    ) -> Self {
        Self::LessEqual(Arc::new(self), Arc::new(other))
    }

    /// Form implication from this proposition to the consequent.
    #[must_use]
    pub fn implies(
        self,
        consequent: Self,
    ) -> Self {
        Self::Implies(Arc::new(self), Arc::new(consequent))
    }

    /// Form conjunction with another proposition.
    #[must_use]
    pub fn and(
        self,
        other: Self,
    ) -> Self {
        Self::And(Arc::new(self), Arc::new(other))
    }

    /// Form disjunction with another proposition.
    #[must_use]
    pub fn or(
        self,
        other: Self,
    ) -> Self {
        Self::Or(Arc::new(self), Arc::new(other))
    }

    /// Abstract the innermost bound variable of the body.
    #[must_use]
    pub fn lambda(
        sort: Sort,
        body: Self,
    ) -> Self {
        Self::Lambda(sort, Arc::new(body))
    }

    /// Universally quantify over the innermost bound variable of the body.
    #[must_use]
    pub fn forall(
        sort: Sort,
        body: Self,
    ) -> Self {
        Self::Forall(sort, Arc::new(body))
    }

    /// Existentially quantify over the innermost bound variable of the body.
    #[must_use]
    pub fn exists(
        sort: Sort,
        body: Self,
    ) -> Self {
        Self::Exists(sort, Arc::new(body))
    }
}

/// A judgment under explicitly declared types and hypotheses.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Goal {
    /// Types of the positional free parameters.
    pub parameters: Vec<Sort>,
    /// The starting assumptions, in certificate order.
    pub premises: Vec<Term>,
    /// The proposition to prove.
    pub conclusion: Term,
}

impl Goal {
    /// A proposition with no free parameters or assumptions.
    #[must_use]
    pub const fn closed(conclusion: Term) -> Self {
        Self {
            parameters: Vec::new(),
            premises: Vec::new(),
            conclusion,
        }
    }
}

/// Bounds for checking or searching a proof.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct Limits {
    /// Maximum total work, including sorting and beta conversion.
    pub steps: usize,
    /// Maximum recursive nesting. Values above 128 are capped.
    pub depth: usize,
}

impl Default for Limits {
    fn default() -> Self {
        Self {
            steps: 65_536,
            depth: 96,
        }
    }
}

/// An independent checker rejection.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum CheckError {
    /// A work or nesting limit was reached.
    Budget,
    /// A term contains an undeclared name, parameter or bound index.
    Unbound,
    /// A variable used outside its eigenvariable scope or an attempted collision.
    Eigenvariable,
    /// Terms have incompatible types or a formula is not a proposition.
    Type,
    /// A certificate step does not support the claimed conclusion.
    Rule,
    /// A name already has a declaration in that namespace.
    Duplicate,
}

pub(super) type Check<T> = Result<T, CheckError>;

/// A typed constant environment and a registry of independently checked facts.
#[derive(Clone, Debug, Default)]
pub struct Theory {
    pub(super) constants: BTreeMap<Arc<str>, Sort>,
    pub(super) theorems: BTreeMap<Arc<str>, Term>,
}

impl Theory {
    /// Type of a declared constant.
    #[must_use]
    pub fn constant_sort(
        &self,
        name: &str,
    ) -> Option<&Sort> {
        self.constants.get(name)
    }

    /// A closed formula checked before registration.
    #[must_use]
    pub fn theorem(
        &self,
        name: &str,
    ) -> Option<&Term> {
        self.theorems.get(name)
    }

    /// Enumerate checked statements in a stable order.
    pub fn theorems(&self) -> impl Iterator<Item = (&str, &Term)> {
        self.theorems
            .iter()
            .map(|(name, statement)| (name.as_ref(), statement))
    }
}
