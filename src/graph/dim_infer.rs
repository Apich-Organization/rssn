//! Dimension inference over the term DAG.
//!
//! [`DimInfer`] is an abstract interpretation: it walks the hash-consed DAG,
//! derives a dimension for every operator from its [`DimRule`] and the
//! dimensions of its children, and unifies the results of all members of an
//! e-class. Conflicts and coverage gaps are collected as [`DimError`]s —
//! never thrown — and the caller decides whether they are diagnostics
//! (Advisory) or a hard error (Strict).
//!
//! `docs/DIMENSIONS.md` describes inference in §6 and structured results in §13.

// The inference engine is a crate-internal implementation detail; the module
// declaration in `graph::mod` allows `clippy::redundant_pub_crate`.

use std::collections::HashMap;
use std::collections::HashSet;
use std::sync::RwLock;

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::One;
use num_traits::ToPrimitive;
use num_traits::Zero;

use crate::graph::ClassId;
use crate::graph::DimVarId;
use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::Payload;
use crate::graph::SymbolId;
use crate::graph::dim::DimArena;
use crate::graph::dim::DimCtx;
use crate::graph::dim::DimError;
use crate::graph::dim::DimRepr;
use crate::graph::dim::DimRule;
use crate::graph::dim::DimTerm;
use crate::graph::dim::Expo;
use crate::graph::dim::UnitResolver;
use crate::graph::dim::exact_exponent;
use crate::graph::op::core;

/// Why two dimensions could not be unified.
#[derive(Clone, Debug)]
pub enum UnifyError {
    /// The dimensions differ.
    Mismatch(DimTerm, DimTerm),
    /// A symbolic exponent would have to satisfy an equation.
    Constraint(DimTerm),
}

/// The substitutions produced while unifying dimension variables.
#[derive(Clone, Debug, Default)]
pub struct Unifier {
    subst: Vec<(DimVarId, DimTerm)>,
}

impl Unifier {
    /// Applies the current substitutions to `term`.
    pub(crate) fn resolve(
        &self,
        term: &DimTerm,
    ) -> DimTerm {
        self.resolve_depth(term, 0)
    }

    fn resolve_depth(
        &self,
        term: &DimTerm,
        depth: usize,
    ) -> DimTerm {
        if depth > 32 {
            return DimTerm::any();
        }
        match &term.repr {
            | DimRepr::Scalar { bases, vars } => {
                let mut out_bases = bases.clone();
                let mut out_vars: Vec<(DimVarId, Expo)> = Vec::new();
                for (id, exponent) in vars {
                    let bound = self
                        .subst
                        .iter()
                        .find(|(variable, _)| variable == id)
                        .map(|(_, value)| value);
                    if let Some(bound) = bound {
                        let value = self.resolve_depth(bound, depth + 1).pow_expo(exponent);
                        merge_term(&mut out_bases, &mut out_vars, &value);
                    } else {
                        out_vars.push((*id, exponent.clone()));
                    }
                }
                DimTerm::scalar(out_bases, out_vars)
            },
            | _ => term.clone(),
        }
    }

    fn bind(
        &mut self,
        id: DimVarId,
        term: &DimTerm,
    ) -> Result<(), UnifyError> {
        let term = self.resolve(term);
        if term_has_var(&term, id, 0) {
            return Err(UnifyError::Constraint(term));
        }
        if let Some(index) = self.subst.iter().position(|(variable, _)| *variable == id) {
            let existing = self.subst.get(index).map(|(_, value)| value.clone());
            if let Some(existing) = existing {
                let merged = self.unify(&existing, &term)?;
                if let Some(slot) = self.subst.get_mut(index) {
                    slot.1 = merged;
                }
                return Ok(());
            }
        }
        self.subst.push((id, term));
        Ok(())
    }

    /// Unifies two dimensions, solving dimension variables when their
    /// exponents are rational constants.
    pub(crate) fn unify(
        &mut self,
        left: &DimTerm,
        right: &DimTerm,
    ) -> Result<DimTerm, UnifyError> {
        let mut left = self.resolve(left);
        let mut right = self.resolve(right);
        for _ in 0..64 {
            match (&left.repr, &right.repr) {
                | (DimRepr::Any, _) => return Ok(right),
                | (_, DimRepr::Any) => return Ok(left),
                // A container is a non-scalar supertype: it agrees with the
                // scalar dimension of its expanded literal (all parts
                // dimensionless) and with `Any` (mixed parts) without
                // turning the request into a conflict.
                | (DimRepr::Container, _) | (_, DimRepr::Container) => {
                    return Ok(DimTerm::container());
                },
                | (DimRepr::NonMetric, DimRepr::NonMetric) => {
                    return Ok(left);
                },
                | (DimRepr::NonMetric, _) | (_, DimRepr::NonMetric) => {
                    return Err(UnifyError::Mismatch(left, right));
                },
                | (DimRepr::Scalar { .. }, DimRepr::Scalar { .. }) => {},
            }
            let quotient = left.mul(&right.inverse());
            let quotient = self.resolve(&quotient);
            match &quotient.repr {
                | DimRepr::Scalar { bases, vars } => {
                    if let Some((id, exponent)) = solvable(vars) {
                        let rest = without_var(bases, vars, id);
                        let inverse = BigRational::one() / exponent;
                        let solution = rest.pow(&-inverse);
                        self.bind(id, &solution)?;
                        left = self.resolve(&left);
                        right = self.resolve(&right);
                        continue;
                    }
                    if !vars.is_empty() {
                        return Err(UnifyError::Constraint(quotient));
                    }
                    if bases.is_empty() {
                        return Ok(self.resolve(&left));
                    }
                    return Err(if bases.iter().any(|(_, e)| e.is_constant().is_none()) {
                        UnifyError::Constraint(quotient)
                    } else {
                        UnifyError::Mismatch(left, right)
                    });
                },
                | _ => return Ok(left),
            }
        }
        Err(UnifyError::Constraint(left))
    }
}

fn solvable(vars: &[(DimVarId, Expo)]) -> Option<(DimVarId, BigRational)> {
    for (id, exponent) in vars {
        if let Some(rational) = exponent.is_constant()
            && !rational.is_zero()
        {
            return Some((*id, rational));
        }
    }
    None
}

fn without_var(
    bases: &[(crate::graph::BaseId, Expo)],
    vars: &[(DimVarId, Expo)],
    id: DimVarId,
) -> DimTerm {
    let vars = vars
        .iter()
        .filter(|(other, _)| *other != id)
        .cloned()
        .collect();
    DimTerm::scalar(bases.to_vec(), vars)
}

fn term_has_var(
    term: &DimTerm,
    id: DimVarId,
    depth: usize,
) -> bool {
    if depth > 32 {
        return true;
    }
    match &term.repr {
        | DimRepr::Scalar { vars, .. } => vars.iter().any(|(other, _)| *other == id),
        | _ => false,
    }
}

fn merge_term(
    bases: &mut Vec<(crate::graph::BaseId, Expo)>,
    vars: &mut Vec<(DimVarId, Expo)>,
    term: &DimTerm,
) {
    if let DimRepr::Scalar {
        bases: other_bases,
        vars: other_vars,
    } = &term.repr
    {
        for (id, exponent) in other_bases {
            merge_base(bases, *id, exponent);
        }
        for (id, exponent) in other_vars {
            merge_var(vars, *id, exponent);
        }
    }
}

fn merge_base(
    factors: &mut Vec<(crate::graph::BaseId, Expo)>,
    id: crate::graph::BaseId,
    exponent: &Expo,
) {
    if let Some(index) = factors.iter().position(|(other, _)| *other == id)
        && let Some(slot) = factors.get_mut(index)
    {
        slot.1 = slot.1.add(exponent);
    } else {
        factors.push((id, exponent.clone()));
    }
}

fn merge_var(
    factors: &mut Vec<(DimVarId, Expo)>,
    id: DimVarId,
    exponent: &Expo,
) {
    if let Some(index) = factors.iter().position(|(other, _)| *other == id)
        && let Some(slot) = factors.get_mut(index)
    {
        slot.1 = slot.1.add(exponent);
    } else {
        factors.push((id, exponent.clone()));
    }
}

/// The inference engine. It borrows the graph's arena through a lock so the
/// graph itself stays `Sync`.
pub struct DimInfer<'a> {
    graph: &'a Graph,
    arena: &'a RwLock<DimArena>,
    assumptions: &'a HashMap<SymbolId, DimTerm>,
    unifier: Unifier,
    memo: crate::graph::id::FastMap<ClassId, DimTerm>,
    visiting: crate::graph::id::FastSet<ClassId>,
    errors: Vec<DimError>,
    unannotated: HashSet<String>,
}

impl<'a> DimInfer<'a> {
    pub(crate) fn new(graph: &'a Graph) -> Self {
        Self {
            graph,
            arena: graph.dims.as_ref(),
            assumptions: &graph.dim_assumptions,
            unifier: Unifier::default(),
            memo: crate::graph::id::FastMap::default(),
            visiting: crate::graph::id::FastSet::default(),
            errors: Vec::new(),
            unannotated: HashSet::new(),
        }
    }

    pub(crate) fn run(
        &mut self,
        node: NodeId,
    ) -> DimTerm {
        let class = self.graph.find(node);
        let term = self.class_dim(class);
        self.unifier.resolve(&term)
    }

    pub(crate) fn into_errors(self) -> Vec<DimError> {
        self.errors
    }

    fn class_dim(
        &mut self,
        class: ClassId,
    ) -> DimTerm {
        if let Some(cached) = self.memo.get(&class) {
            return cached.clone();
        }
        if !self.visiting.insert(class) {
            return DimTerm::any();
        }
        let members: Vec<NodeId> = self.graph.members(class).collect();
        // A class that contains the literal zero *is* the polymorphic scalar.
        // Other members may be zero-valued expressions that still carry a
        // syntactic dimension (`x - x` is a length syntactically); their
        // dimensions must not constrain the class. They are still derived so
        // that conflicts inside them are reported. This is what keeps
        // kernels that simplify expressions to zero (`matrix_function`, row
        // reduction) from reporting spurious conflicts.
        let zero_class = members
            .iter()
            .any(|&member| self.graph.as_number(member).is_some_and(Number::is_zero));
        // A partial scalar operation constrains its inputs even when there
        // is no result. Only the successful branch has a scalar dimension.
        // Keep None non-metric, including when nested in a numeric expression.
        let absent = members
            .iter()
            .any(|&node| self.graph.op(node) == core::ABSENT);
        let mut result: Option<DimTerm> = zero_class.then(DimTerm::any);
        for member in members {
            let derived = self.derive(member);
            let dimension = if absent
                && self
                    .graph
                    .ops()
                    .attr::<crate::graph::dim::OptionalScalar>(self.graph.op(member))
                    .is_some()
            {
                DimTerm::non_metric()
            } else {
                derived
            };
            if zero_class {
                continue;
            }
            match result.take() {
                | None => result = Some(dimension),
                | Some(current) => {
                    let left = self.unifier.resolve(&current);
                    match self.unifier.unify(&left, &dimension) {
                        | Ok(unified) => result = Some(unified),
                        | Err(error) => {
                            self.record_unify(error, member);
                            result = Some(current);
                        },
                    }
                },
            }
        }
        self.visiting.remove(&class);
        let dimension = result.unwrap_or_else(DimTerm::any);
        let resolved = self.unifier.resolve(&dimension);
        self.memo.insert(class, resolved.clone());
        resolved
    }

    fn derive(
        &mut self,
        node: NodeId,
    ) -> DimTerm {
        if let Some(number) = self.graph.as_number(node) {
            return if number.is_zero() {
                DimTerm::any()
            } else {
                DimTerm::dimensionless()
            };
        }
        if let Some(symbol) = self.graph.as_symbol(node) {
            return self.symbol_dimension(symbol);
        }
        // A leaf payload that is not a number is not a scalar: a truth value,
        // a name (a unit symbol, an option) or opaque data. Treating it as an
        // operator would report a coverage gap for `lit` and make every
        // predicate answer an unknown dimension.
        if matches!(
            self.graph.payload(node),
            Some(Payload::Bool(_) | Payload::Str(_) | Payload::Unit(_) | Payload::Blob(_))
        ) {
            return DimTerm::non_metric();
        }
        let op = self.graph.op(node);
        let children: Vec<NodeId> = self.graph.children(node).to_vec();
        let args: Vec<DimTerm> = children
            .iter()
            .map(|&child| {
                let class = self.graph.find(child);
                self.class_dim(class)
            })
            .collect();
        let name = self.graph.ops().get(op).name.to_string();
        let rule = self
            .graph
            .ops()
            .attr::<DimRule>(op)
            .copied()
            .or_else(|| crate::graph::dim::default_rule(&name))
            .unwrap_or(DimRule::Unspecified);
        self.apply_rule(rule, &name, node, &children, &args)
    }

    fn symbol_dimension(
        &self,
        symbol: SymbolId,
    ) -> DimTerm {
        if let Some(known) = self.assumptions.get(&symbol) {
            return self.unifier.resolve(known);
        }
        let label = self.graph.interner().symbol_name(symbol).to_string();
        let id = self.intern_var(&label);
        DimTerm::var(id)
    }

    #[allow(
        clippy::too_many_lines,
        reason = "cohesive pass logic kept together for clarity"
    )]
    fn apply_rule(
        &mut self,
        rule: DimRule,
        name: &str,
        node: NodeId,
        children: &[NodeId],
        args: &[DimTerm],
    ) -> DimTerm {
        match rule {
            | DimRule::Unspecified => {
                if self.unannotated.insert(name.to_string()) {
                    self.errors
                        .push(DimError::Unannotated { op: name.to_string() });
                }
                let id = self.intern_var(&format!("{name}(...)"));
                DimTerm::var(id)
            },
            | DimRule::NonMetric => DimTerm::non_metric(),
            | DimRule::Container => DimTerm::container(),
            | DimRule::Any => DimTerm::any(),
            | DimRule::Same(index) => args.get(index).cloned().unwrap_or_else(DimTerm::any),
            | DimRule::Sum => self.sum(name, node, children, args),
            | DimRule::Product => self.product(name, node, children, args),
            | DimRule::Quotient => self.quotient(name, node, children, args),
            | DimRule::Power => self.power(node, children, args),
            | DimRule::Root(degree) => {
                let exponent = BigRational::new(BigInt::one(), BigInt::from(degree));
                args.first()
                    .map_or_else(DimTerm::any, |base| base.pow(&exponent))
            },
            | DimRule::RootOf { degree, index } => {
                // The operand is explicit; `Root(n)` is the argument-0
                // shorthand. A zero degree would divide by zero, so it is
                // treated as the first root rather than panicking.
                let exponent = BigRational::new(BigInt::one(), BigInt::from(degree.max(1)));
                args.get(index)
                    .map_or_else(DimTerm::any, |base| base.pow(&exponent))
            },
            | DimRule::Dimensionless => {
                for (index, arg) in args.iter().enumerate() {
                    if let Err(error) = self.unifier.unify(arg, &DimTerm::dimensionless()) {
                        self.record_unify(error, node);
                        self.errors.push(DimError::NonDimensionless {
                            op: name.to_string(),
                            argument: children
                                .get(index)
                                .map_or_else(String::new, |&child| self.graph.display(child)),
                            found: self.text(arg),
                        });
                    }
                }
                DimTerm::dimensionless()
            },
            | DimRule::CompatibleDimensionless => {
                let result = {
                    let arena = self.read_arena();
                    args.first()
                        .zip(args.get(1))
                        .map_or(Ok(()), |(left, right)| {
                            DimCtx {
                                graph: self.graph,
                                arena: &arena,
                                node,
                            }
                            .require_compatible(left, right)
                        })
                };
                if let Err(error) = result {
                    self.errors.push(error);
                    DimTerm::any()
                } else {
                    DimTerm::dimensionless()
                }
            },
            | DimRule::Inverse => args.first().map_or_else(DimTerm::any, DimTerm::inverse),
            | DimRule::Square => {
                args.first().map_or_else(DimTerm::any, |base| {
                    base.pow(&BigRational::from_integer(BigInt::from(2)))
                })
            },
            | DimRule::List => self.list(args, node),
            | DimRule::Compare => {
                self.compare(args, node);
                DimTerm::non_metric()
            },
            | DimRule::Angle => {
                self.compare(args, node);
                DimTerm::dimensionless()
            },
            | DimRule::Diff { f, x } => {
                let function = args.get(f).cloned().unwrap_or_else(DimTerm::any);
                let variable = args.get(x).cloned().unwrap_or_else(DimTerm::any);
                self.check_not_non_metric(&function, node, name);
                function.mul(&variable.inverse())
            },
            | DimRule::DiffN { f, x, n } => {
                let function = args.get(f).cloned().unwrap_or_else(DimTerm::any);
                let variable = args.get(x).cloned().unwrap_or_else(DimTerm::any);
                let degree = children
                    .get(n)
                    .and_then(|&child| self.expo_of(child))
                    .unwrap_or_else(Expo::one);
                self.check_not_non_metric(&function, node, name);
                function.mul(&variable.pow_expo(&degree).inverse())
            },
            | DimRule::Integral { f, x } => self.integral(name, node, children, args, f, x),
            | DimRule::SumOver { f, index } => {
                self.bind_bounds(name, node, children, args, index);
                args.get(f).cloned().unwrap_or_else(DimTerm::any)
            },
            | DimRule::ProductOver { f, index } => {
                self.bind_bounds(name, node, children, args, index);
                let factor = args.get(f).cloned().unwrap_or_else(DimTerm::any);
                let count = self.count_exponent(children, index);
                factor.pow_expo(&count)
            },
            | DimRule::Family {
                result,
                same,
                dimensionless,
            } => self.family(name, node, children, args, result, same, dimensionless),
            | DimRule::MatrixFunction {
                function,
                variable,
                matrix,
            } => self.matrix_function(name, node, children, args, function, variable, matrix),
            | DimRule::Quantity => self.quantity(node),
            | DimRule::Custom(custom) => {
                let result = {
                    let arena = self.read_arena();
                    custom(
                        &DimCtx {
                            graph: self.graph,
                            arena: &arena,
                            node,
                        },
                        args,
                    )
                };
                match result {
                    | Ok(dimension) => dimension,
                    | Err(error) => {
                        self.errors.push(error);
                        DimTerm::any()
                    },
                }
            },
            | DimRule::UnknownFunction => {
                // A declared function value (`Config::dimension_of("f", "m/s^2")`)
                // fixes the dimension of `f(args...)`; otherwise the value is
                // a fresh variable keyed by the application.
                if let Some(&head) = children.first()
                    && let Some(symbol) = self.graph.symbol_of(head)
                    && let Some(known) = self.assumptions.get(&symbol)
                {
                    return self.unifier.resolve(known);
                }
                let id = self.intern_var(&self.graph.display(node));
                DimTerm::var(id)
            },
        }
    }

    fn sum(
        &mut self,
        name: &str,
        node: NodeId,
        children: &[NodeId],
        args: &[DimTerm],
    ) -> DimTerm {
        // Two temperature *points* cannot be added; a point and a
        // difference (written in `K`) can. `min`/`max` compare points and
        // are left alone.
        if matches!(name, "add" | "sub")
            && children
                .iter()
                .filter(|&&child| self.is_affine_point(child))
                .count()
                >= 2
        {
            self.errors.push(DimError::Affine {
                operation: self.graph.display(node),
            });
        }
        let mut result: Option<DimTerm> = None;
        for arg in args {
            match result.take() {
                | None => result = Some(arg.clone()),
                | Some(current) => {
                    let left = self.unifier.resolve(&current);
                    match self.unifier.unify(&left, arg) {
                        | Ok(unified) => result = Some(unified),
                        | Err(error) => {
                            self.record_unify(error, node);
                            result = Some(current);
                        },
                    }
                },
            }
        }
        result.unwrap_or_else(DimTerm::any)
    }

    /// A product: `mul`, `dot`, `cross`, `matmul`, `kron`, ...
    ///
    /// An affine point (an absolute temperature such as `degC`) has no
    /// multiplicative structure: it may not appear as a factor of a product.
    fn product(
        &mut self,
        _name: &str,
        node: NodeId,
        children: &[NodeId],
        args: &[DimTerm],
    ) -> DimTerm {
        if args.len() > 1 && children.iter().any(|&child| self.is_affine_point(child)) {
            self.errors.push(DimError::Affine {
                operation: self.graph.display(node),
            });
        }
        args.iter()
            .fold(DimTerm::dimensionless(), |acc, arg| acc.mul(arg))
    }

    fn quotient(
        &mut self,
        _name: &str,
        node: NodeId,
        children: &[NodeId],
        args: &[DimTerm],
    ) -> DimTerm {
        if children.iter().any(|&child| self.is_affine_point(child)) {
            self.errors.push(DimError::Affine {
                operation: self.graph.display(node),
            });
        }
        match (args.first(), args.get(1)) {
            | (Some(left), Some(right)) => left.mul(&right.inverse()),
            | _ => DimTerm::any(),
        }
    }

    /// A parameterised family: the value's dimension comes from a location
    /// or scale (or is the inverse of a rate); shape parameters are pure
    /// numbers and tied parameters share the value's dimension.
    #[allow(
        clippy::too_many_arguments,
        reason = "scheduler and matcher helpers thread explicit graph state"
    )]
    fn family(
        &mut self,
        name: &str,
        node: NodeId,
        children: &[NodeId],
        args: &[DimTerm],
        result: crate::graph::dim::FamilySource,
        same: &[usize],
        dimensionless: &[usize],
    ) -> DimTerm {
        use crate::graph::dim::FamilySource;
        let value = match result {
            | FamilySource::Argument(index) => {
                args.get(index).cloned().unwrap_or_else(DimTerm::any)
            },
            | FamilySource::Inverse(index) => {
                args.get(index).map_or_else(DimTerm::any, DimTerm::inverse)
            },
        };
        for &index in same {
            if let Some(argument) = args.get(index) {
                let expected = self.unifier.resolve(&value);
                if let Err(error) = self.unifier.unify(&expected, argument) {
                    self.record_unify(error, node);
                }
            }
        }
        for &index in dimensionless {
            if let Some(argument) = args.get(index)
                && let Err(error) = self.unifier.unify(argument, &DimTerm::dimensionless())
            {
                self.record_unify(error, node);
                self.errors.push(DimError::NonDimensionless {
                    op: name.to_string(),
                    argument: children
                        .get(index)
                        .map_or_else(String::new, |&child| self.graph.display(child)),
                    found: self.text(argument),
                });
            }
        }
        value
    }

    /// `matfun(f, x, A)`: homogeneous polynomial `f` acts on the entries of
    /// `A` with its degree; a non-homogeneous `f` needs a dimensionless
    /// matrix.
    #[allow(
        clippy::too_many_arguments,
        reason = "scheduler and matcher helpers thread explicit graph state"
    )]
    fn matrix_function(
        &mut self,
        name: &str,
        node: NodeId,
        children: &[NodeId],
        args: &[DimTerm],
        function: usize,
        variable: usize,
        matrix: usize,
    ) -> DimTerm {
        let pure = DimTerm::dimensionless();
        if let Some(argument) = args.get(variable)
            && let Err(error) = self.unifier.unify(argument, &pure)
        {
            self.record_unify(error, node);
        }
        let degree = children
            .get(function)
            .zip(children.get(variable))
            .and_then(|(&f, &x)| self.homogeneous_degree(f, x));
        let function_dim = args
            .get(function)
            .map_or_else(DimTerm::any, |arg| self.unifier.resolve(arg));
        match degree {
            | Some(degree) => {
                let matrix_dim = args.get(matrix).cloned().unwrap_or_else(DimTerm::any);
                let exponent = BigRational::from_integer(BigInt::from(degree));
                function_dim.mul(&matrix_dim.pow(&exponent))
            },
            | None => {
                if let Some(argument) = args.get(matrix)
                    && let Err(error) = self.unifier.unify(argument, &pure)
                {
                    self.record_unify(error, node);
                    self.errors.push(DimError::NonDimensionless {
                        op: name.to_string(),
                        argument: children
                            .get(matrix)
                            .map_or_else(String::new, |&child| self.graph.display(child)),
                        found: self.text(argument),
                    });
                }
                function_dim
            },
        }
    }

    /// The common total degree of `f` as a polynomial in `x`, when every
    /// term has the same degree and the coefficients do not mention `x`.
    fn homogeneous_degree(
        &self,
        function: NodeId,
        variable: NodeId,
    ) -> Option<i64> {
        let target = self.graph.find(variable);
        self.monomial_degree(function, target, 0)
    }

    fn monomial_degree(
        &self,
        node: NodeId,
        variable: ClassId,
        depth: usize,
    ) -> Option<i64> {
        if depth > 64 {
            return None;
        }
        let class = self.graph.find(node);
        if class == variable {
            return Some(1);
        }
        if self.graph.as_number(node).is_some() {
            return Some(0);
        }
        if !self.mentions(class, variable) {
            return Some(0);
        }
        let op = self.graph.op(node);
        if op == core::ADD {
            let mut common: Option<i64> = None;
            for &child in self.graph.children(node) {
                let degree = self.monomial_degree(child, variable, depth + 1)?;
                match common {
                    | None => common = Some(degree),
                    | Some(previous) if previous == degree => {},
                    | Some(_) => return None,
                }
            }
            return common;
        }
        if op == core::MUL {
            let mut total: i64 = 0;
            for &child in self.graph.children(node) {
                total = total.checked_add(self.monomial_degree(child, variable, depth + 1)?)?;
            }
            return Some(total);
        }
        if op == core::POW {
            let children = self.graph.children(node);
            let &[base, exponent] = children else {
                return None;
            };
            // `x^n` with `n` independent of `x`: an integer power only.
            if self.mentions(self.graph.find(exponent), variable) {
                return None;
            }
            let exponent = self.graph.number_of(exponent).and_then(exact_exponent)?;
            if !exponent.is_integer() {
                return None;
            }
            let degree = self.monomial_degree(base, variable, depth + 1)?;
            degree.checked_mul(exponent.to_integer().to_i64()?)
        } else {
            None
        }
    }

    /// Whether the subtree rooted at `root` contains `target`.
    fn mentions(
        &self,
        root: ClassId,
        target: ClassId,
    ) -> bool {
        let mut seen = HashSet::new();
        let mut stack = vec![root];
        while let Some(class) = stack.pop() {
            if class == target {
                return true;
            }
            if !seen.insert(class) {
                continue;
            }
            for node in self.graph.enodes(class) {
                for &child in self.graph.children(node) {
                    stack.push(self.graph.find(child));
                }
            }
        }
        false
    }

    fn compare(
        &mut self,
        args: &[DimTerm],
        node: NodeId,
    ) {
        let mut result: Option<DimTerm> = None;
        for arg in args {
            match result.take() {
                | None => result = Some(arg.clone()),
                | Some(current) => {
                    let left = self.unifier.resolve(&current);
                    match self.unifier.unify(&left, arg) {
                        | Ok(unified) => result = Some(unified),
                        | Err(error) => {
                            self.record_unify(error, node);
                            result = Some(current);
                        },
                    }
                },
            }
        }
    }

    fn list(
        &mut self,
        args: &[DimTerm],
        node: NodeId,
    ) -> DimTerm {
        if args.is_empty() {
            // The empty list has no scalar leaves: its element dimension is
            // unconstrained, exactly like a literal zero. `NonMetric` would
            // conflict with a rule such as `nullspace` whose computed value
            // happens to be the empty list.
            return DimTerm::any();
        }
        if args.iter().all(DimTerm::is_non_metric) {
            return DimTerm::non_metric();
        }
        let mut result: Option<DimTerm> = None;
        for arg in args {
            if arg.is_non_metric() {
                continue;
            }
            match result.take() {
                | None => result = Some(arg.clone()),
                | Some(current) => {
                    let left = self.unifier.resolve(&current);
                    match self.unifier.unify(&left, arg) {
                        | Ok(unified) => result = Some(unified),
                        | Err(_) => {
                            self.errors.push(DimError::MixedList {
                                context: self.graph.display(node),
                            });
                            return DimTerm::any();
                        },
                    }
                },
            }
        }
        result.unwrap_or_else(DimTerm::any)
    }

    fn power(
        &mut self,
        node: NodeId,
        children: &[NodeId],
        args: &[DimTerm],
    ) -> DimTerm {
        if children
            .first()
            .is_some_and(|&base| self.is_affine_point(base))
        {
            self.errors.push(DimError::Affine {
                operation: self.graph.display(node),
            });
        }
        let Some(base) = args.first().cloned() else {
            return DimTerm::any();
        };
        if base.is_non_metric() {
            self.errors.push(DimError::NonDimensionless {
                op: String::from("pow"),
                argument: self.graph.display(node),
                found: self.text(&base),
            });
            return DimTerm::any();
        }
        if let Some(exponent) = args.get(1)
            && let Err(error) = self.unifier.unify(exponent, &DimTerm::dimensionless())
        {
            self.record_unify(error, node);
            self.errors.push(DimError::NonDimensionless {
                op: String::from("pow"),
                argument: self.graph.display(node),
                found: self.text(exponent),
            });
        }
        let exponent = children
            .get(1)
            .and_then(|&child| self.expo_of(child))
            .unwrap_or_else(Expo::one);
        base.pow_expo(&exponent)
    }

    fn integral(
        &mut self,
        name: &str,
        node: NodeId,
        children: &[NodeId],
        args: &[DimTerm],
        f: usize,
        x: usize,
    ) -> DimTerm {
        let function = args.get(f).cloned().unwrap_or_else(DimTerm::any);
        let variable = args.get(x).cloned().unwrap_or_else(DimTerm::any);
        if name == "defint" {
            for limit in [2_usize, 3] {
                if let Some(limit_dim) = args.get(limit)
                    && let Err(error) = self.unifier.unify(limit_dim, &variable)
                {
                    self.record_unify(error, node);
                }
            }
        }
        let _ = children;
        function.mul(&variable)
    }

    fn bind_bounds(
        &mut self,
        _name: &str,
        node: NodeId,
        _children: &[NodeId],
        args: &[DimTerm],
        index: usize,
    ) {
        let Some(index_dim) = args.get(index).cloned() else {
            return;
        };
        for bound in [2_usize, 3] {
            if let Some(bound_dim) = args.get(bound)
                && let Err(error) = self.unifier.unify(bound_dim, &index_dim)
            {
                self.record_unify(error, node);
            }
        }
    }

    fn count_exponent(
        &mut self,
        children: &[NodeId],
        _index: usize,
    ) -> Expo {
        let upper = children.get(3).and_then(|&child| self.expo_of(child));
        let lower = children.get(2).and_then(|&child| self.expo_of(child));
        let (Some(upper), Some(lower)) = (upper, lower) else {
            return Expo::one();
        };
        upper.sub(&lower).add(&Expo::one())
    }

    fn quantity(
        &mut self,
        node: NodeId,
    ) -> DimTerm {
        let Some(op) = self.graph.ops().lookup("quantity") else {
            return DimTerm::any();
        };
        let Some(resolver) = self.graph.ops().attr::<UnitResolver>(op) else {
            return DimTerm::any();
        };
        let resolved = {
            let arena = self.read_arena();
            (resolver.0)(self.graph, node, &arena)
        };
        match resolved {
            | Some(info) => info.dimension,
            | None => {
                // A term-level unit that does not resolve (an unknown name,
                // or an affine unit inside a product/power) is an unknown,
                // not a conflict: the value is `any` and the finding is
                // advisory in Strict as well. A text declaration with the
                // same problem is a hard parse error elsewhere.
                let context = self.graph.display(node);
                let unit = self
                    .graph
                    .children(node)
                    .get(1)
                    .map_or_else(|| context.clone(), |&unit| self.graph.display(unit));
                let duplicate = self.errors.iter().any(|error| {
                    matches!(error, DimError::UnknownUnit { context: Some(seen), .. } if *seen == context)
                });
                if !duplicate {
                    self.errors.push(DimError::UnknownUnit {
                        unit,
                        context: Some(context),
                    });
                }
                DimTerm::any()
            },
        }
    }

    /// Whether `node` is a lone affine unit (`quantity(20, degC)`), an
    /// absolute temperature point rather than a difference.
    fn is_affine_point(
        &self,
        node: NodeId,
    ) -> bool {
        let Some(quantity) = self.graph.ops().lookup("quantity") else {
            return false;
        };
        let Some(resolver) = self.graph.ops().attr::<UnitResolver>(quantity) else {
            return false;
        };
        let arena = self.read_arena();
        self.graph.enodes(self.graph.find(node)).any(|candidate| {
            self.graph.op(candidate) == quantity
                && (resolver.0)(self.graph, candidate, &arena).is_some_and(|info| info.affine)
        })
    }

    fn check_not_non_metric(
        &mut self,
        dimension: &DimTerm,
        node: NodeId,
        name: &str,
    ) {
        if dimension.is_non_metric() {
            self.errors.push(DimError::NonDimensionless {
                op: name.to_string(),
                argument: self.graph.display(node),
                found: self.text(dimension),
            });
        }
    }

    fn expo_of(
        &mut self,
        node: NodeId,
    ) -> Option<Expo> {
        if let Some(number) = self.graph.as_number(node) {
            return match exact_exponent(number) {
                | Some(value) => Some(Expo::from_rat(value)),
                | None => Some(self.atom_of(node)),
            };
        }
        if let Some(symbol) = self.graph.as_symbol(node) {
            let label = self.graph.interner().symbol_name(symbol).to_string();
            let atom = self.intern_atom(&label);
            return Some(Expo::atom(atom));
        }
        let op = self.graph.op(node);
        if op == core::ADD {
            let children: Vec<NodeId> = self.graph.children(node).to_vec();
            let mut total = Expo::zero();
            for child in children {
                total = total.add(&self.expo_of(child)?);
            }
            return Some(total);
        }
        if op == core::MUL {
            let children: Vec<NodeId> = self.graph.children(node).to_vec();
            let mut product = Expo::one();
            for child in children {
                product = product.mul(&self.expo_of(child)?);
            }
            return Some(product);
        }
        if op == core::POW {
            let children: Vec<NodeId> = self.graph.children(node).to_vec();
            let base = children.first().and_then(|&child| self.expo_of(child))?;
            let exponent = children.get(1).and_then(|&child| self.expo_of(child))?;
            if let Some(integer) = exponent.as_integer()
                && let Some(k) = integer.to_i32()
                && let Some(value) = base.pow_i32(k)
            {
                return Some(value);
            }
            return Some(self.atom_of(node));
        }
        Some(self.atom_of(node))
    }

    fn atom_of(
        &self,
        node: NodeId,
    ) -> Expo {
        let label = self.graph.display(node);
        let atom = self.intern_atom(&label);
        Expo::atom(atom)
    }

    fn intern_atom(
        &self,
        label: &str,
    ) -> crate::graph::dim::AtomId {
        let mut arena = match self.arena.write() {
            | Ok(guard) => guard,
            | Err(poisoned) => poisoned.into_inner(),
        };
        arena.intern_atom(label)
    }

    fn intern_var(
        &self,
        label: &str,
    ) -> DimVarId {
        let mut arena = match self.arena.write() {
            | Ok(guard) => guard,
            | Err(poisoned) => poisoned.into_inner(),
        };
        arena.intern_var(label)
    }

    fn read_arena(&self) -> std::sync::RwLockReadGuard<'_, DimArena> {
        match self.arena.read() {
            | Ok(guard) => guard,
            | Err(poisoned) => poisoned.into_inner(),
        }
    }

    fn text(
        &self,
        dimension: &DimTerm,
    ) -> String {
        let arena = self.read_arena();
        dimension.describe(&arena)
    }

    fn record_unify(
        &mut self,
        error: UnifyError,
        node: NodeId,
    ) {
        if self.errors.len() >= 64 {
            return;
        }
        let context = self.graph.display(node);
        match error {
            | UnifyError::Mismatch(left, right) => {
                let left = self.text(&left);
                let right = self.text(&right);
                self.errors
                    .push(DimError::Mismatch { left, right, context });
            },
            | UnifyError::Constraint(quotient) => {
                let constraint = format!("{} = 1", self.text(&quotient));
                self.errors
                    .push(DimError::SymbolicConstraint { constraint, context });
            },
        }
    }
}
