//! Compositional regularity on boxes. Coordinates are scoped slots and exact
//! endpoint expressions belong to the outer context. A certificate carries
//! evidence for partial operations in the concrete expression, before any
//! arithmetic normalization can erase their definedness requirements.

use std::collections::BTreeSet;
use std::sync::Arc;

use num_traits::One;

use super::AnalyticPredicate;
use super::Certificate;
use super::Comparison;
use super::Context;
use super::Predicate;
use super::PremiseOrigin;
use super::ProofSupport;
use super::Rational;
use super::RealForm;
use super::Relation;
use super::support::Replay;

const MAX_EXPRESSION_NODES: usize = 512;
const MAX_EXPRESSION_DEPTH: usize = 96;
const MAX_COORDINATES: usize = 16;

/// A checked regularity property of a real scalar expression on a box.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Regularity {
    /// An ordinary finite real value exists at every point of the box.
    Defined,
    /// Jointly Borel measurable, with finite real values on the box.
    Measurable,
    /// Defined and nonnegative throughout the box.
    Nonnegative,
    /// Continuous relative to the box, with one-sided limits at its boundary.
    Continuous,
    /// Has a continuously differentiable extension in a neighborhood of each
    /// point of the box. Requiring joint C1 also covers any one partial.
    C1,
    /// There is one finite upper bound on the magnitude of the expression
    /// over all varied coordinates. It may depend on fixed outer parameters.
    UniformlyBounded,
}

/// A primitive whose real semantics is checked by the kernel.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum AnalyticOperator {
    /// Sum of finitely many expressions.
    Add,
    /// Product of finitely many expressions.
    Multiply,
    /// Difference of two expressions.
    Subtract,
    /// Sign reversal.
    Negate,
    /// Quotient of two expressions with a nonzero denominator.
    Divide,
    /// An integer power. A negative exponent requires a nonzero base.
    IntegerPower(i32),
    /// The real square root.
    Sqrt,
    /// The real cube root, which is not differentiable at zero.
    Cbrt,
    /// The real natural logarithm.
    Log,
    /// The real exponential.
    Exp,
    /// The real sine.
    Sin,
    /// The real cosine.
    Cos,
    /// The real inverse tangent.
    Atan,
    /// Absolute value.
    Abs,
    /// The Borel step function taking values zero, one half, and one.
    Heaviside,
}

/// Function syntax independent of a particular graph or choice of names
/// for its varied coordinates.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum AnalyticExpr {
    /// An exact real constant.
    Rational(Rational),
    /// A finite real parameter from the outer context.
    Free(Arc<str>),
    /// A coordinate of the box, selected by lexical slot.
    Coordinate(usize),
    /// A recognized real primitive.
    Primitive(AnalyticOperator, Vec<Arc<Self>>),
    /// A declared binary real function applied to two arguments.
    BinaryFunction(Arc<str>, [Arc<Self>; 2]),
}

/// An exact endpoint evaluated in the outer context.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum BoxEndpoint {
    /// The endpoint is included.
    Closed(RealForm),
    /// The endpoint is excluded.
    Open(RealForm),
}

/// An axis of a regularity claim. An absent endpoint is unbounded.
#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct BoxAxis {
    /// Lower endpoint.
    pub lower: Option<BoxEndpoint>,
    /// Upper endpoint.
    pub upper: Option<BoxEndpoint>,
}

/// An outstanding prerequisite for a regularity claim.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum RegularityRequirement {
    /// The box endpoint or expression refers to an undeclared finite real.
    RealScalar(Arc<str>),
    /// An opaque function requires a regularity declaration.
    BinaryFunction(Arc<str>, Regularity),
    /// A partial operation requires this relation throughout the box.
    SideCondition(Comparison),
    /// The side condition is outside the arithmetic proof language.
    UnsupportedSideCondition(AnalyticOperator),
    /// No finite interval was supplied for this box coordinate.
    UnboundedCoordinate(usize),
    /// The original expression still needs a nonnegativity proof.
    Nonnegative,
    /// A step can be discontinuous and no continuous branch was established.
    DiscontinuousStep,
    /// The arity, coordinate slot or search size exceeds the supported model.
    UnsupportedExpression,
}

/// Result of checking a proposed regularity statement.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum RegularityDecision {
    /// An independently replayable derivation.
    Proven(RegularityCertificate),
    /// A prerequisite encountered while deriving the statement.
    Missing(RegularityRequirement),
}

pub(super) type CoordinateComparison = (Arc<AnalyticExpr>, Relation, Arc<AnalyticExpr>);

/// Evidence attached to the original statement and to each partial node.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct RegularityCertificate {
    expression: Arc<AnalyticExpr>,
    axes: Vec<BoxAxis>,
    property: Regularity,
    constraints: Vec<CoordinateComparison>,
    checks: Vec<Certificate>,
}

impl RegularityCertificate {
    pub(super) fn replay_in(
        &self,
        context: &Context,
    ) -> bool {
        context.check_region_regularity(
            &self.expression,
            &self.axes,
            &self.constraints,
            self.property,
            self,
        )
    }
}

impl Context {
    /// Derive regularity from declared function properties and exact real
    /// arithmetic on the whole box.
    #[must_use]
    pub fn decide_regularity(
        &self,
        expression: Arc<AnalyticExpr>,
        axes: &[BoxAxis],
        property: Regularity,
    ) -> RegularityDecision {
        self.decide_regularity_in_region(expression, axes, &[], property)
    }

    pub(super) fn decide_regularity_in_region(
        &self,
        expression: Arc<AnalyticExpr>,
        axes: &[BoxAxis],
        constraints: &[CoordinateComparison],
        property: Regularity,
    ) -> RegularityDecision {
        let result = check_statement(self, &expression, axes, constraints, property, None);
        let (context, goals) = match result {
            | Ok(statement) => statement,
            | Err(missing) => return RegularityDecision::Missing(missing),
        };
        let mut checks = Vec::with_capacity(goals.len());
        for (goal, requirement) in goals {
            let Some(proof) = context.prove_predicate(&goal) else {
                return RegularityDecision::Missing(requirement);
            };
            checks.push(proof);
        }
        RegularityDecision::Proven(RegularityCertificate {
            expression,
            axes: axes.to_vec(),
            property,
            constraints: constraints.to_vec(),
            checks,
        })
    }

    /// Reconstruct and verify the obligations in a regularity proof.
    #[must_use]
    pub fn check_regularity(
        &self,
        expression: &AnalyticExpr,
        axes: &[BoxAxis],
        property: Regularity,
        proof: &RegularityCertificate,
    ) -> bool {
        self.check_region_regularity(expression, axes, &[], property, proof)
    }

    pub(super) fn check_region_regularity(
        &self,
        expression: &AnalyticExpr,
        axes: &[BoxAxis],
        constraints: &[CoordinateComparison],
        property: Regularity,
        proof: &RegularityCertificate,
    ) -> bool {
        let Some((context, goals)) =
            self.regularity_checks(expression, axes, constraints, property, proof, None)
        else {
            return false;
        };
        goals
            .iter()
            .zip(&proof.checks)
            .all(|((goal, _), evidence)| context.check_predicate(goal, evidence))
    }

    /// Replay regularity and return its external support. Coordinate bounds
    /// introduced for the box are discharged by this proof.
    #[must_use]
    pub fn check_regularity_with_support(
        &self,
        expression: &AnalyticExpr,
        axes: &[BoxAxis],
        property: Regularity,
        proof: &RegularityCertificate,
    ) -> Option<ProofSupport> {
        self.check_region_regularity_with_support(expression, axes, &[], property, proof)
    }

    pub(super) fn check_region_regularity_with_support(
        &self,
        expression: &AnalyticExpr,
        axes: &[BoxAxis],
        constraints: &[CoordinateComparison],
        property: Regularity,
        proof: &RegularityCertificate,
    ) -> Option<ProofSupport> {
        let mut box_scope = BoxScopeSupport::for_context(self);
        let (context, goals) = self.regularity_checks(
            expression,
            axes,
            constraints,
            property,
            proof,
            Some(&mut box_scope),
        )?;
        let mut support = Replay::collect(|replay| {
            replay.real_inputs(|names| names.append(&mut box_scope.required_reals));
            goals
                .iter()
                .zip(&proof.checks)
                .all(|((goal, _), evidence)| replay.predicate(&context, goal, evidence))
        })?;
        for (origin, premise) in &box_scope.bounds {
            support.discharge(*origin, premise);
        }
        Some(support)
    }

    fn regularity_checks(
        &self,
        expression: &AnalyticExpr,
        axes: &[BoxAxis],
        constraints: &[CoordinateComparison],
        property: Regularity,
        proof: &RegularityCertificate,
        support: Option<&mut BoxScopeSupport>,
    ) -> Option<(Self, Vec<(Predicate, RegularityRequirement)>)> {
        if proof.expression.as_ref() != expression
            || proof.axes != axes
            || proof.property != property
            || proof.constraints != constraints
        {
            return None;
        }
        let checked =
            check_statement(self, expression, axes, constraints, property, support).ok()?;
        (checked.1.len() == proof.checks.len()).then_some(checked)
    }
}

struct BoxScopeSupport {
    occupied: BTreeSet<u64>,
    bounds: Vec<(PremiseOrigin, Predicate)>,
    required_reals: BTreeSet<Arc<str>>,
}

impl BoxScopeSupport {
    fn for_context(context: &Context) -> Self {
        let occupied = context
            .tagged
            .iter()
            .map(|tag| tag.source.origin())
            .chain(context.real_declarations.values().copied())
            .filter_map(|origin| {
                match origin {
                    | PremiseOrigin::Local(id) => Some(id),
                    | _ => None,
                }
            })
            .collect();
        Self {
            occupied,
            bounds: Vec::new(),
            required_reals: BTreeSet::new(),
        }
    }

    fn assume_bound(
        &mut self,
        context: Context,
        bound: Comparison,
    ) -> Option<Context> {
        let end = u64::try_from(self.occupied.len()).ok()?;
        let local = (0..=end).find(|&id| self.occupied.insert(id))?;
        let origin = PremiseOrigin::Local(local);
        self.bounds.push((origin, bound.clone().into()));
        Some(context.assuming_from(bound, origin))
    }
}

fn check_statement(
    outer: &Context,
    expression: &AnalyticExpr,
    axes: &[BoxAxis],
    constraints: &[CoordinateComparison],
    property: Regularity,
    mut support: Option<&mut BoxScopeSupport>,
) -> Result<(Context, Vec<(Predicate, RegularityRequirement)>), RegularityRequirement> {
    if axes.len() > MAX_COORDINATES {
        return Err(RegularityRequirement::UnsupportedExpression);
    }
    let mut scope = outer.clone();
    let mut occupied = outer.reals.clone();
    let mut coordinates = Vec::with_capacity(axes.len());
    for (index, axis) in axes.iter().enumerate() {
        let mut name = format!("\0box{index}");
        while occupied.contains(name.as_str()) {
            name.push('\0');
        }
        let name: Arc<str> = name.into();
        occupied.insert(Arc::clone(&name));
        let coordinate = RealForm::symbol(Arc::clone(&name));
        scope = scope.with_real(name);
        for (lower, endpoint) in [(true, &axis.lower), (false, &axis.upper)] {
            let Some(endpoint) = endpoint else { continue };
            let (value, strict) = match endpoint {
                | BoxEndpoint::Closed(value) => (value, false),
                | BoxEndpoint::Open(value) => (value, true),
            };
            let mut names = BTreeSet::new();
            value.collect_symbols(&mut names);
            if let Some(name) = names.iter().find(|name| !outer.declares_real(name)) {
                return Err(RegularityRequirement::RealScalar(Arc::clone(name)));
            }
            if let Some(support) = &mut support {
                support.required_reals.extend(names);
            }
            let relation = if strict {
                Relation::Lt
            } else {
                Relation::Le
            };
            let bound = if lower {
                Comparison::new(value.clone(), relation, &coordinate)
            } else {
                Comparison::new(coordinate.clone(), relation, value)
            };
            scope = if let Some(support) = &mut support {
                support
                    .assume_bound(scope, bound)
                    .ok_or(RegularityRequirement::UnsupportedExpression)?
            } else {
                scope.assuming(bound)
            };
        }
        coordinates.push(coordinate);
    }

    for (left, relation, right) in constraints {
        let mut compiler = ExpressionObligations {
            outer,
            coordinates: &coordinates,
            axes,
            required_reals: None,
            remaining: MAX_EXPRESSION_NODES,
            goals: Vec::new(),
        };
        let (Ok(Some(lhs)), Ok(Some(rhs))) = (
            compiler.visit(left, Regularity::Defined, MAX_EXPRESSION_DEPTH),
            compiler.visit(right, Regularity::Defined, MAX_EXPRESSION_DEPTH),
        ) else {
            continue;
        };
        if !compiler.goals.is_empty() {
            continue;
        }
        // A compactness-based uniform bound needs the closure of the
        // restricted region. Strict inequalities weaken on the closure
        // and a disequality may cease to hold there altogether.
        let relation = if property == Regularity::UniformlyBounded {
            match relation {
                | Relation::Lt => Relation::Le,
                | Relation::Gt => Relation::Ge,
                | Relation::Ne => continue,
                | other => *other,
            }
        } else {
            *relation
        };
        let premise = Comparison::new(lhs, relation, &rhs);
        scope = if let Some(support) = &mut support {
            support
                .assume_bound(scope, premise)
                .ok_or(RegularityRequirement::UnsupportedExpression)?
        } else {
            scope.assuming(premise)
        };
    }

    let mut checker = ExpressionObligations {
        outer,
        coordinates: &coordinates,
        axes,
        required_reals: support.map(|support| &mut support.required_reals),
        remaining: MAX_EXPRESSION_NODES,
        goals: Vec::new(),
    };
    if property == Regularity::Nonnegative {
        checker.visit(expression, Regularity::Defined, MAX_EXPRESSION_DEPTH)?;
        let sign = checker.sufficient_sign(expression, true, MAX_EXPRESSION_DEPTH);
        checker
            .goals
            .push((sign, RegularityRequirement::Nonnegative));
    } else {
        checker.visit(expression, property, MAX_EXPRESSION_DEPTH)?;
    }
    Ok((scope, checker.goals))
}

struct ExpressionObligations<'a> {
    outer: &'a Context,
    coordinates: &'a [RealForm],
    axes: &'a [BoxAxis],
    required_reals: Option<&'a mut BTreeSet<Arc<str>>>,
    remaining: usize,
    goals: Vec<(Predicate, RegularityRequirement)>,
}

impl ExpressionObligations<'_> {
    /// Continuity gives a uniform bound when every coordinate used by the
    /// expression belongs to a compact interval. Unused axes may be unbounded.
    fn compact_dependence(
        &self,
        expression: &AnalyticExpr,
    ) -> bool {
        let mut pending = vec![expression];
        let mut remaining = MAX_EXPRESSION_NODES;
        while let Some(node) = pending.pop() {
            let Some(next) = remaining.checked_sub(1) else {
                return false;
            };
            remaining = next;
            match node {
                | AnalyticExpr::Coordinate(slot) => {
                    if !self.axes.get(*slot).is_some_and(|axis| {
                        matches!(axis.lower, Some(BoxEndpoint::Closed(_)))
                            && matches!(axis.upper, Some(BoxEndpoint::Closed(_)))
                    }) {
                        return false;
                    }
                },
                | AnalyticExpr::Primitive(AnalyticOperator::Heaviside, _) => return false,
                | AnalyticExpr::Primitive(_, children) => {
                    pending.extend(children.iter().map(AsRef::as_ref));
                },
                | AnalyticExpr::BinaryFunction(_, children) => {
                    pending.extend(children.iter().map(AsRef::as_ref));
                },
                | AnalyticExpr::Rational(_) | AnalyticExpr::Free(_) => {},
            }
        }
        true
    }

    fn visit(
        &mut self,
        expression: &AnalyticExpr,
        property: Regularity,
        depth: usize,
    ) -> Result<Option<RealForm>, RegularityRequirement> {
        let malformed = RegularityRequirement::UnsupportedExpression;
        self.remaining = self
            .remaining
            .checked_sub(1)
            .ok_or_else(|| malformed.clone())?;
        let depth = depth.checked_sub(1).ok_or_else(|| malformed.clone())?;
        let property =
            if property == Regularity::UniformlyBounded && self.compact_dependence(expression) {
                Regularity::Continuous
            } else {
                property
            };
        match expression {
            | AnalyticExpr::Rational(value) => Ok(Some(RealForm::constant(value.clone()))),
            | AnalyticExpr::Free(name) if self.outer.declares_real(name) => {
                if let Some(names) = &mut self.required_reals {
                    names.insert(Arc::clone(name));
                }
                Ok(Some(RealForm::symbol(Arc::clone(name))))
            },
            | AnalyticExpr::Free(name) => Err(RegularityRequirement::RealScalar(Arc::clone(name))),
            | AnalyticExpr::Coordinate(index) => {
                let coordinate = self.coordinates.get(*index).ok_or(malformed)?;
                if property == Regularity::UniformlyBounded
                    && self
                        .axes
                        .get(*index)
                        .is_some_and(|axis| axis.lower.is_none() || axis.upper.is_none())
                {
                    return Err(RegularityRequirement::UnboundedCoordinate(*index));
                }
                Ok(Some(coordinate.clone()))
            },
            | AnalyticExpr::BinaryFunction(name, arguments) => {
                let law = match property {
                    | Regularity::C1 => AnalyticPredicate::C1Binary(Arc::clone(name)),
                    | Regularity::Continuous | Regularity::UniformlyBounded => {
                        AnalyticPredicate::ContinuousBinary(Arc::clone(name))
                    },
                    | _ => AnalyticPredicate::MeasurableBinary(Arc::clone(name)),
                };
                self.goals.push((
                    Predicate::Analytic(law),
                    RegularityRequirement::BinaryFunction(Arc::clone(name), property),
                ));
                for argument in arguments {
                    self.visit(argument, property, depth)?;
                }
                Ok(None)
            },
            | AnalyticExpr::Primitive(operator, arguments) => {
                let child_property = match (*operator, property) {
                    | (
                        AnalyticOperator::Sin
                        | AnalyticOperator::Cos
                        | AnalyticOperator::Atan
                        | AnalyticOperator::Heaviside
                        | AnalyticOperator::IntegerPower(0),
                        Regularity::UniformlyBounded,
                    ) => Regularity::Defined,
                    | _ => property,
                };
                let forms = arguments
                    .iter()
                    .map(|argument| self.visit(argument, child_property, depth))
                    .collect::<Result<Vec<_>, _>>()?;
                self.primitive(*operator, arguments, forms, property)
            },
        }
    }

    fn primitive(
        &mut self,
        operator: AnalyticOperator,
        arguments: &[Arc<AnalyticExpr>],
        forms: Vec<Option<RealForm>>,
        property: Regularity,
    ) -> Result<Option<RealForm>, RegularityRequirement> {
        use AnalyticOperator as Op;

        match operator {
            | Op::Add => {
                return Ok(forms
                    .into_iter()
                    .try_fold(RealForm::default(), |sum, term| Some(sum.add(&term?))));
            },
            | Op::Multiply => {
                return Ok(forms
                    .into_iter()
                    .try_fold(RealForm::constant(Rational::one()), |product, term| {
                        product.multiply(term?)
                    }));
            },
            | Op::Subtract => {
                let [left, right] = forms.as_slice() else {
                    return Err(RegularityRequirement::UnsupportedExpression);
                };
                return Ok(left
                    .clone()
                    .zip(right.clone())
                    .map(|(left, right)| left.add(&right.scale(&(-Rational::one())))));
            },
            | Op::Divide => {
                let [numerator, denominator] = forms.as_slice() else {
                    return Err(RegularityRequirement::UnsupportedExpression);
                };
                let exact = denominator
                    .clone()
                    .ok_or(RegularityRequirement::UnsupportedSideCondition(operator))?;
                let constant = exact.constant_value().cloned();
                if property == Regularity::UniformlyBounded
                    && constant.is_none()
                    && !arguments
                        .get(1)
                        .is_some_and(|argument| self.compact_dependence(argument))
                {
                    return Err(RegularityRequirement::UnsupportedSideCondition(operator));
                }
                self.side_condition(Comparison::new(exact, Relation::Ne, &RealForm::default()));
                return Ok(numerator
                    .clone()
                    .zip(constant)
                    .and_then(|(numerator, denominator)| {
                        use num_traits::Zero;
                        (!denominator.is_zero()).then(|| numerator.scale(&denominator.recip()))
                    }));
            },
            | _ => {},
        }
        let [argument] = forms.as_slice() else {
            return Err(RegularityRequirement::UnsupportedExpression);
        };
        if operator == Op::Heaviside && matches!(property, Regularity::Continuous | Regularity::C1)
        {
            return Err(RegularityRequirement::DiscontinuousStep);
        }
        if property == Regularity::UniformlyBounded {
            match operator {
                | Op::Log => {
                    let exact = argument
                        .clone()
                        .ok_or(RegularityRequirement::UnsupportedSideCondition(operator))?;
                    self.side_condition(Comparison::new(
                        exact,
                        Relation::Ge,
                        &RealForm::constant(Rational::one()),
                    ));
                },
                | Op::IntegerPower(exponent)
                    if exponent < 0
                        && !arguments
                            .first()
                            .is_some_and(|argument| self.compact_dependence(argument)) =>
                {
                    return Err(RegularityRequirement::UnsupportedSideCondition(operator));
                },
                | _ => {},
            }
        }
        let relation = match operator {
            | Op::Sqrt if property != Regularity::C1 => Some(Relation::Ge),
            | Op::Sqrt | Op::Log => Some(Relation::Gt),
            | Op::Cbrt | Op::Abs if property == Regularity::C1 => Some(Relation::Ne),
            | Op::IntegerPower(exponent) if exponent < 0 => Some(Relation::Ne),
            | _ => None,
        };
        if let Some(relation) = relation {
            let exact = argument
                .clone()
                .ok_or(RegularityRequirement::UnsupportedSideCondition(operator))?;
            self.side_condition(Comparison::new(exact, relation, &RealForm::default()));
        }
        Ok(match operator {
            | Op::Negate => {
                argument
                    .clone()
                    .map(|argument| argument.scale(&(-Rational::one())))
            },
            | Op::IntegerPower(0) => Some(RealForm::constant(Rational::one())),
            | Op::IntegerPower(1) => argument.clone(),
            | Op::IntegerPower(2) => argument.clone().map(RealForm::square),
            | _ => None,
        })
    }

    /// A sufficient formula for the indicated weak sign. Definedness is
    /// established separately, even for forms whose sign is syntactic.
    fn sufficient_sign(
        &mut self,
        expr: &AnalyticExpr,
        positive: bool,
        depth: usize,
    ) -> Predicate {
        use AnalyticExpr as Expr;
        use AnalyticOperator as Op;

        let Some(depth) = depth.checked_sub(1) else {
            return Predicate::Truth(false);
        };
        let Some(remaining) = self.remaining.checked_sub(1) else {
            return Predicate::Truth(false);
        };
        self.remaining = remaining;
        match expr {
            | Expr::Primitive(Op::Abs | Op::Exp | Op::Heaviside | Op::Sqrt, _) if positive => {
                return Predicate::Truth(true);
            },
            | Expr::Primitive(Op::IntegerPower(power), _) if positive && power % 2 == 0 => {
                return Predicate::Truth(true);
            },
            | Expr::BinaryFunction(name, _) if positive => {
                return Predicate::Analytic(AnalyticPredicate::NonnegativeBinary(Arc::clone(name)));
            },
            | _ => {},
        }
        if let Ok(Some(form)) = self.visit(expr, Regularity::Defined, depth) {
            let relation = if positive {
                Relation::Ge
            } else {
                Relation::Le
            };
            return Comparison::new(form, relation, &RealForm::default()).into();
        }
        match expr {
            | Expr::Primitive(Op::Add, terms) => {
                terms.iter().fold(Predicate::Truth(true), |goal, term| {
                    goal.and(self.sufficient_sign(term, positive, depth))
                })
            },
            | Expr::Primitive(Op::Subtract, terms) => {
                match terms.as_slice() {
                    | [a, b] => {
                        self.sufficient_sign(a, positive, depth)
                            .and(self.sufficient_sign(b, !positive, depth))
                    },
                    | _ => Predicate::Truth(false),
                }
            },
            | Expr::Primitive(Op::Negate | Op::IntegerPower(1), terms) => {
                match terms.as_slice() {
                    | [a] => {
                        self.sufficient_sign(
                            a,
                            matches!(expr, Expr::Primitive(Op::Negate, _)) ^ positive,
                            depth,
                        )
                    },
                    | _ => Predicate::Truth(false),
                }
            },
            | Expr::Primitive(Op::Multiply | Op::Divide, terms) => {
                let (above, below) = terms.iter().fold(
                    (Predicate::Truth(true), Predicate::Truth(false)),
                    |(above, below), term| {
                        let plus = self.sufficient_sign(term, true, depth);
                        let minus = self.sufficient_sign(term, false, depth);
                        (
                            above
                                .clone()
                                .and(plus.clone())
                                .or(below.clone().and(minus.clone())),
                            below.and(plus).or(above.and(minus)),
                        )
                    },
                );
                if positive { above } else { below }
            },
            | _ => Predicate::Truth(false),
        }
    }

    fn side_condition(
        &mut self,
        goal: Comparison,
    ) {
        self.goals.push((
            goal.clone().into(),
            RegularityRequirement::SideCondition(goal),
        ));
    }
}
