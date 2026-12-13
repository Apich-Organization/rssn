//! Lowers graph branches into one recursive presentation and projects a
//! verified reduction back onto the same branches.

use std::collections::HashMap;
use std::collections::HashSet;

use num_traits::ToPrimitive as _;

use crate::graph::Cx;
use crate::graph::Facts;
use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::op::core;
use crate::rules::calculus::integrate::Functions;
use crate::rules::calculus::poly_eval;
use crate::rules::calculus::risch::elem::Coeff;
use crate::rules::calculus::risch::product;
use crate::rules::calculus::risch::sum;
use crate::rules::calculus::trager;

use super::Field;
use super::Form;
use super::Layer;
use super::Value;
use super::constants::RealRoot;
use super::constants::Seeds;
use super::mapping::DifferentialMap;
use super::normal;
use super::obstruction::MonomialObstruction;
use super::obstruction::NormalObstruction;
use super::obstruction::PrincipalWitness;
use super::obstruction::RelativePrincipalObstruction;
use super::polar_rde;
use super::relative_residue;
use super::relative_residue::divisor::ResultKind;
use super::relative_residue::divisor::multi;
use super::residues;
use super::system;

pub(in crate::rules::calculus) enum TowerAnalysis {
    Reduced { primitive: NodeId, residual: NodeId },
    Normal(Box<NormalObstruction>),
    Relative(Box<RelativePrincipalObstruction>),
    Monomial(Box<MonomialObstruction>),
}

pub(in crate::rules::calculus) fn reduce_expression(
    cx: &mut Cx<'_>,
    functions: Functions,
    input: NodeId,
    x: NodeId,
) -> Option<(NodeId, NodeId)> {
    match analyze_expression(cx, functions, input, x, false)? {
        | TowerAnalysis::Reduced { primitive, residual } => Some((primitive, residual)),
        | _ => None,
    }
}

/// Both integration entry points share one lowering and top-layer local
/// pole reduction. Exact derivatives take precedence over divisor searches.
pub(in crate::rules::calculus) fn analyze_expression(
    cx: &mut Cx<'_>,
    functions: Functions,
    input: NodeId,
    x: NodeId,
    evidence: bool,
) -> Option<TowerAnalysis> {
    let (variable, source, value) = lower_source(cx.graph, functions, input, x)?;
    let local = LocalReduction::prepare(&value);
    let complete = |graph: &Graph, reduction: Option<(NodeId, NodeId)>| {
        reduction.is_some_and(|(_, r)| graph.number_of(r).is_some_and(Number::is_zero))
    };
    let as_reduction = |(primitive, residual)| TowerAnalysis::Reduced { primitive, residual };
    let reduced = try_reduced(cx.graph, functions, &source, &variable, &value, &local);
    if complete(cx.graph, reduced) {
        return reduced.map(as_reduction);
    }
    let split = local
        .normal
        .as_ref()
        .and_then(|normal| try_split(cx.graph, functions, &source, &variable, &value, normal));
    if complete(cx.graph, split) {
        return split.map(as_reduction);
    }
    if evidence
        && let Ok(Some(proof)) =
            NormalObstruction::prove_reduced(&value, local.normal.as_ref(), local.relative.as_ref())
    {
        return Some(TowerAnalysis::Normal(Box::new(proof)));
    }
    if let Some(result) =
        try_relative_divisor(cx.graph, functions, &source, &variable, &value, &local)
    {
        match result {
            | TowerAnalysis::Relative(_) if !evidence => {},
            | _ => return Some(result),
        }
    }
    if evidence && let Ok(Some(proof)) = MonomialObstruction::prove(&value, local.normal.as_ref()) {
        return Some(TowerAnalysis::Monomial(Box::new(proof)));
    }
    split.or(reduced).map(as_reduction)
}

struct LocalReduction {
    normal: Option<normal::NormalReduction>,
    relative: Option<polar_rde::Reduction>,
}

impl LocalReduction {
    fn prepare(value: &Value) -> Self {
        match value.0 {
            | Form::Algebraic { .. } => {
                Self {
                    normal: None,
                    relative: relative_residue::reduce(value).ok().flatten(),
                }
            },
            | _ => {
                Self {
                    normal: normal::reduce(value).ok().flatten(),
                    relative: None,
                }
            },
        }
    }
}

pub(in crate::rules::calculus) fn check_normal_obstruction(
    cx: &mut Cx<'_>,
    functions: Functions,
    input: NodeId,
    x: NodeId,
    proof: &NormalObstruction,
) -> bool {
    lower_source(cx.graph, functions, input, x)
        .is_some_and(|(_, _, value)| proof.check(&value) == Ok(true))
}

pub(in crate::rules::calculus) fn check_monomial_obstruction(
    cx: &mut Cx<'_>,
    functions: Functions,
    input: NodeId,
    x: NodeId,
    proof: &MonomialObstruction,
) -> bool {
    lower_source(cx.graph, functions, input, x)
        .is_some_and(|(_, _, value)| proof.check(&value) == Ok(true))
}

pub(in crate::rules::calculus) fn check_relative_obstruction(
    cx: &mut Cx<'_>,
    functions: Functions,
    input: NodeId,
    x: NodeId,
    proof: &RelativePrincipalObstruction,
) -> bool {
    lower_source(cx.graph, functions, input, x)
        .is_some_and(|(_, _, value)| proof.check(&value) == Ok(true))
}

fn try_relative_divisor(
    graph: &mut Graph,
    functions: Functions,
    source: &SourceDomain,
    variable: &Field,
    value: &Value,
    local: &LocalReduction,
) -> Option<TowerAnalysis> {
    if !matches!(value.0, Form::Algebraic { .. }) {
        return None;
    }
    let (exact, remainder) = local.relative.as_ref().map_or_else(
        || (Value::zero(), value.clone()),
        |normal| (normal.exact.clone(), normal.remainder.clone()),
    );
    if let Some(result) = super::relative_residue::divisor::analyze(&remainder)
        .ok()
        .flatten()
    {
        return match result {
            | ResultKind::Obstruction(proof) => {
                Some(TowerAnalysis::Relative(Box::new(
                    RelativePrincipalObstruction::new(
                        value,
                        exact,
                        remainder,
                        PrincipalWitness::Rational(Box::new(proof)),
                    )
                    .ok()?,
                )))
            },
            | ResultKind::Principal {
                logarithm,
                argument,
                remainder,
            } => {
                let log_derivative = logarithm
                    .product(&argument.differential().ok()?.quotient(&argument).ok()?)
                    .ok()?;
                let reduction = Reduction {
                    exact,
                    remainder,
                    logs: vec![residues::Logarithm {
                        weight: logarithm,
                        argument,
                    }],
                    log_derivative,
                };
                finish_relative(graph, functions, source, variable, value, reduction)
            },
        };
    }
    match multi::analyze(&remainder).ok()?? {
        | multi::Decision::Obstruction(proof) => {
            Some(TowerAnalysis::Relative(Box::new(
                RelativePrincipalObstruction::new(
                    value,
                    exact,
                    remainder,
                    PrincipalWitness::Extended(proof),
                )
                .ok()?,
            )))
        },
        | multi::Decision::Principal {
            constant_field,
            modulus,
            embedding,
            logarithms,
            derivative,
            remainder: tail,
        } => {
            let (domain, variable) = source.lift(
                graph,
                remainder.field()?,
                variable,
                constant_field,
                &modulus,
                &embedding,
            )?;
            let exact = embedding.apply(&exact).ok()?;
            let value = embedding.apply(value).ok()?;
            let logs = logarithms
                .into_iter()
                .map(|term| {
                    residues::Logarithm {
                        weight: term.coefficient,
                        argument: term.argument,
                    }
                })
                .collect();
            let reduction = Reduction {
                exact,
                remainder: *tail,
                logs,
                log_derivative: derivative,
            };
            finish_relative(graph, functions, &domain, &variable, &value, reduction)
        },
    }
}

fn finish_relative(
    graph: &mut Graph,
    functions: Functions,
    source: &SourceDomain,
    variable: &Field,
    value: &Value,
    mut reduction: Reduction,
) -> Option<TowerAnalysis> {
    if !reduction
        .logs
        .iter()
        .all(|term| source.regular(graph, &term.argument))
    {
        return None;
    }
    let local = LocalReduction::prepare(&reduction.remainder);
    if let Ok(inside) = reduce_layers(graph, source, variable, &reduction.remainder, &local) {
        reduction.exact = reduction.exact.sum(&inside.exact).ok()?;
        reduction.log_derivative = reduction.log_derivative.sum(&inside.log_derivative).ok()?;
        reduction.logs.extend(inside.logs);
        reduction.remainder = inside.remainder;
    }
    let (primitive, residual) = reduction.finish(graph, functions, source, variable, value)?;
    Some(TowerAnalysis::Reduced { primitive, residual })
}

fn lower_source(
    graph: &mut Graph,
    functions: Functions,
    input: NodeId,
    x: NodeId,
) -> Option<(Field, SourceDomain, Value)> {
    graph.symbol_of(x)?;
    if !mixed_input(graph, functions, input) {
        return None;
    }
    let Seeds {
        field: constants,
        branch,
        mut values,
        radicals,
    } = Seeds::collect(graph, functions, input)?;
    let x_field = constants.variable().ok()?;
    values.insert(x, x_field.generator().ok()?);
    let mut bindings = Vec::new();
    if constants != Field::rationals() {
        bindings.push((constants, branch.render(graph)?));
    }
    bindings.push((x_field.clone(), x));
    let root_of = graph.ops().lookup("root_of");
    let mut lower = Lower {
        graph,
        functions,
        root_of,
        x,
        field: x_field.clone(),
        values,
        bindings,
        inverses: Vec::new(),
        separants: Vec::new(),
        radicals,
    };
    if lower.graph.op(input) == core::ADD {
        lower.prioritize_finite_places(input)?;
    }
    let value = lower.read(input, 0)?;
    let Lower {
        bindings,
        inverses,
        separants,
        ..
    } = lower;
    Some((
        x_field,
        SourceDomain {
            bindings,
            inverses,
            separants,
            constant_branch: branch,
        },
        value,
    ))
}

struct SourceDomain {
    constant_branch: RealRoot,
    bindings: Vec<(Field, NodeId)>,
    inverses: Vec<(NodeId, Value)>,
    separants: Vec<Value>,
}

struct Reduction {
    exact: Value,
    remainder: Value,
    logs: Vec<residues::Logarithm>,
    log_derivative: Value,
}

impl Reduction {
    fn direct(
        value: &Value,
        normal: Option<&normal::NormalReduction>,
    ) -> Self {
        let (exact, remainder) = normal.map_or_else(
            || (Value::zero(), value.clone()),
            |reduction| (reduction.exact.clone(), reduction.remainder.clone()),
        );
        Self {
            exact,
            remainder,
            logs: Vec::new(),
            log_derivative: Value::zero(),
        }
    }

    fn remove_logs(
        &mut self,
        terms: Vec<residues::Logarithm>,
        derivative: &Value,
    ) -> super::Exact<()> {
        self.remainder = self.remainder.difference(derivative)?;
        self.log_derivative = self.log_derivative.sum(derivative)?;
        self.logs.extend(terms);
        Ok(())
    }

    fn solve_section(
        &mut self,
        graph: &mut Graph,
        source: &SourceDomain,
        variable: &Field,
    ) -> super::Exact<()> {
        if self.remainder.is_zero() {
            return Ok(());
        }
        if let Ok(Some(solution)) = system::integrate(&self.remainder, variable)
            && source.render(graph, self.exact.sum(&solution)?).is_some()
        {
            self.exact = self.exact.sum(&solution)?;
            self.remainder = Value::zero();
        }
        Ok(())
    }

    fn finish(
        mut self,
        graph: &mut Graph,
        functions: Functions,
        source: &SourceDomain,
        variable: &Field,
        value: &Value,
    ) -> Option<(NodeId, NodeId)> {
        self.solve_section(graph, source, variable).ok()?;
        if self.exact.is_zero() && self.logs.is_empty() {
            return None;
        }
        if self
            .exact
            .differential()
            .ok()?
            .sum(&self.log_derivative)
            .ok()?
            .sum(&self.remainder)
            .ok()?
            != *value
        {
            return None;
        }
        if !source
            .separants
            .iter()
            .all(|separant| source.regular(graph, separant))
        {
            return None;
        }
        let mut primitive = vec![source.render(graph, self.exact)?];
        for log in self.logs {
            let mut argument = source.render(graph, log.argument)?;
            let mut weight = log.weight;
            let facts = graph.facts(argument);
            if !facts.has(Facts::POSITIVE) {
                if facts.has(Facts::REAL) {
                    let abs = graph.ops().lookup("abs")?;
                    argument = graph.node(abs, &[argument]);
                } else {
                    // This is a local logarithmic primitive on both
                    // real sides. It does not choose a sign on an
                    // undeclared real branch, or apply abs to complex z.
                    let two = graph.int(2);
                    argument = graph.node(core::POW, &[argument, two]);
                    let half = super::Q::new(1.into(), 2.into());
                    weight = weight.product(&Value::from_q(&half)).ok()?;
                }
            }
            let log_node = graph.node(functions.ln, &[argument]);
            let weight = source.render(graph, weight)?;
            primitive.push(product(graph, &[weight, log_node]));
        }
        let primitive = sum(graph, &primitive);
        let residual = source.render(graph, self.remainder)?;
        Some((primitive, residual))
    }
}

impl SourceDomain {
    fn lift(
        &self,
        graph: &mut Graph,
        field: &Field,
        variable: &Field,
        extension: Field,
        modulus: &[super::Q],
        map: &DifferentialMap,
    ) -> Option<(Self, Field)> {
        let constants = field.constant_field();
        let original = if constants == Field::rationals() {
            Vec::new()
        } else {
            let image = map.apply(&constants.generator().ok()?).ok()?;
            match image.0 {
                | Form::Rational(r) => vec![r],
                | Form::Algebraic { coefficients, .. } => {
                    coefficients
                        .iter()
                        .map(Value::as_q)
                        .collect::<Option<Vec<_>>>()?
                },
                | _ => return None,
            }
        };
        let branch = self.constant_branch.lift(modulus, &original)?;
        let constant = branch.render(graph)?;
        let mut bindings = Vec::new();
        for (binding, node) in &self.bindings {
            if *binding == constants {
                continue;
            }
            // Removed highest layers cannot occur in the canonical input.
            if !field.admits_field(binding) {
                break;
            }
            let image = map.apply(&binding.generator().ok()?).ok()?;
            bindings.push((image.field()?.clone(), *node));
        }
        bindings.push((extension, constant));
        let variable = map
            .apply(&variable.generator().ok()?)
            .ok()?
            .field()?
            .clone();
        let domain = Self {
            constant_branch: branch,
            bindings,
            inverses: self
                .inverses
                .iter()
                .filter_map(|(node, value)| Some((*node, map.apply(value).ok()?)))
                .collect(),
            separants: self
                .separants
                .iter()
                .filter(|value| field.check(value).is_ok())
                .map(|value| map.apply(value))
                .collect::<super::Exact<Vec<_>>>()
                .ok()?,
        };
        Some((domain, variable))
    }

    fn regular(
        &self,
        graph: &mut Graph,
        value: &Value,
    ) -> bool {
        regular_branch(graph, &self.bindings, &self.inverses, value)
    }

    fn render(
        &self,
        graph: &mut Graph,
        value: Value,
    ) -> Option<NodeId> {
        render(graph, &self.bindings, &self.inverses, value)
    }
}

fn try_reduced(
    graph: &mut Graph,
    functions: Functions,
    source: &SourceDomain,
    variable: &Field,
    value: &Value,
    local: &LocalReduction,
) -> Option<(NodeId, NodeId)> {
    let reduction = reduce_layers(graph, source, variable, value, local).ok()?;
    reduction.finish(graph, functions, source, variable, value)
}

fn reduce_layers(
    graph: &mut Graph,
    source: &SourceDomain,
    variable: &Field,
    value: &Value,
    local: &LocalReduction,
) -> super::Exact<Reduction> {
    let normal = local.normal.as_ref();
    let mut reduction = Reduction::direct(value, normal);
    if let Some(relative) = &local.relative {
        reduction.exact = relative.exact.clone();
        reduction.remainder = relative.remainder.clone();
    }

    if let Some(normal) = normal
        && let Some(field) = value.field()
    {
        for pole in &normal.poles {
            if let Ok(Some((terms, derivative))) = residues::logarithms(field, pole)
                && terms
                    .iter()
                    .all(|term| source.regular(graph, &term.argument))
            {
                reduction.remove_logs(terms, &derivative)?;
            }
        }
    }
    if let Some(field) = value.field()
        && let Ok(Some(tangent_special)) =
            polar_rde::reduce_tangent_special(field, &reduction.remainder)
    {
        reduction.exact = reduction.exact.sum(&tangent_special.exact)?;
        reduction.remainder = tangent_special.remainder;
    }
    if let Some(field) = value.field() {
        let coefficient = if reduction
            .remainder
            .field()
            .is_some_and(|lower| lower != field)
        {
            Some(reduction.remainder.clone())
        } else {
            constant_coefficient(&reduction.remainder)?
        };
        if let Some(lower) = coefficient.filter(|value| !value.is_zero()) {
            super::checkpoint()?;
            let local = LocalReduction::prepare(&lower);
            let mut inside = reduce_layers(graph, source, variable, &lower, &local)?;
            inside.solve_section(graph, source, variable)?;
            reduction.exact = reduction.exact.sum(&inside.exact)?;
            reduction.remainder = reduction
                .remainder
                .difference(&inside.exact.differential()?)?;
            reduction.remove_logs(inside.logs, &inside.log_derivative)?;
        }
    }
    Ok(reduction)
}

fn constant_coefficient(value: &Value) -> super::Exact<Option<Value>> {
    match &value.0 {
        | Form::Rational(_) => Ok(None),
        | Form::Fraction {
            numerator,
            denominator,
            ..
        } => {
            let (polynomial, _) =
                super::poly::divrem(numerator, denominator).ok_or(super::FieldError::Arithmetic)?;
            Ok(polynomial.first().cloned())
        },
        | Form::Algebraic { coefficients, .. } => Ok(coefficients.first().cloned()),
        | Form::Unfinished(error) => Err(*error),
    }
}

fn try_split(
    graph: &mut Graph,
    functions: Functions,
    source: &SourceDomain,
    variable: &Field,
    value: &Value,
    normal: &normal::NormalReduction,
) -> Option<(NodeId, NodeId)> {
    let field = value.field()?;
    if normal.poles.is_empty() {
        return None;
    }
    let split = residues::split_logarithms(field, &normal.poles, 24).ok()??;
    let (domain, variable) = source.lift(
        graph,
        field,
        variable,
        split.extension,
        &split.modulus,
        &split.map,
    )?;
    if !split
        .terms
        .iter()
        .all(|term| domain.regular(graph, &term.argument))
    {
        return None;
    }
    let mut reduction = Reduction {
        exact: split.map.apply(&normal.exact).ok()?,
        remainder: split.map.apply(&normal.remainder).ok()?,
        logs: Vec::new(),
        log_derivative: Value::zero(),
    };
    reduction.remove_logs(split.terms, &split.derivative).ok()?;
    reduction.finish(
        graph,
        functions,
        &domain,
        &variable,
        &split.map.apply(value).ok()?,
    )
}

/// The established single-layer and curve engines run first. This common
/// transport is currently used for towers that contain several generators.
fn mixed_input(
    graph: &Graph,
    functions: Functions,
    input: NodeId,
) -> bool {
    let root_of = graph.ops().lookup("root_of");
    let mut pending = vec![input];
    let mut visited = HashSet::new();
    let mut algebraic = 0;
    let mut transcendental = 0;
    while let Some(node) = pending.pop() {
        if !visited.insert(node) {
            continue;
        }
        if visited.len() > 2048 {
            return false;
        }
        let op = graph.op(node);
        if Some(op) == root_of
            || trager::fractional_power(graph, node, Some(functions.sqrt)).is_some()
        {
            algebraic += 1;
        } else if [functions.exp, functions.ln, functions.atan, functions.tan].contains(&op) {
            transcendental += 1;
        }
        pending.extend(graph.children(node));
    }
    transcendental > 0 && algebraic + transcendental > 1
}

struct Lower<'a> {
    graph: &'a mut Graph,
    functions: Functions,
    root_of: Option<crate::graph::OpId>,
    x: NodeId,
    field: Field,
    values: HashMap<NodeId, Value>,
    bindings: Vec<(Field, NodeId)>,
    inverses: Vec<(NodeId, Value)>,
    separants: Vec<Value>,
    radicals: HashMap<(NodeId, usize), Value>,
}

impl Lower<'_> {
    /// Place generators that occur only in numerators below the
    /// denominator generators. This exposes the lower-field summand
    /// without adjoining an unrelated residual above its normal poles.
    fn prioritize_finite_places(
        &mut self,
        input: NodeId,
    ) -> Option<()> {
        let mut visited = HashSet::new();
        let mut at_pole = HashSet::new();
        let mut generators = Vec::new();
        let mut pending = vec![(input, false)];
        while let Some((node, inside)) = pending.pop() {
            if !visited.insert((node, inside)) {
                continue;
            }
            if visited.len() > 4096 {
                return None;
            }
            crate::cancellation::checkpoint().ok()?;
            let op = self.graph.op(node);
            let args = self.graph.children(node);
            let denominator = op == core::POW
                && matches!(args, [_, exponent] if self.graph.number_of(*exponent).and_then(Number::to_rational).is_some_and(|power| power < super::Q::zero()));
            if Some(op) == self.root_of
                || [
                    self.functions.exp,
                    self.functions.ln,
                    self.functions.atan,
                    self.functions.tan,
                ]
                .contains(&op)
                || trager::fractional_power(self.graph, node, Some(self.functions.sqrt)).is_some()
            {
                if inside || denominator {
                    at_pole.insert(node);
                } else {
                    generators.push(node);
                }
            }
            pending.extend(args.iter().map(|&child| (child, inside || denominator)));
        }
        for candidate in generators {
            if !at_pole.contains(&candidate) {
                self.read(candidate, 0)?;
            }
        }
        Some(())
    }

    fn read(
        &mut self,
        node: NodeId,
        depth: usize,
    ) -> Option<Value> {
        if let Some(value) = self.values.get(&node) {
            return Some(value.clone());
        }
        if depth > 128 || self.values.len() >= 2048 {
            return None;
        }
        crate::cancellation::checkpoint().ok()?;
        let value = self.read_node(node, depth.checked_add(1)?)?;
        self.values.insert(node, value.clone());
        Some(value)
    }

    fn read_node(
        &mut self,
        node: NodeId,
        depth: usize,
    ) -> Option<Value> {
        if node == self.x {
            return self.values.get(&node).cloned();
        }
        if let Some(number) = self.graph.number_of(node) {
            return Some(Value::from_q(&number.to_rational()?));
        }
        if let Some((base, power)) =
            trager::fractional_power(self.graph, node, Some(self.functions.sqrt))
        {
            let degree = power.denom().to_usize()?;
            let exponent = power.numer().to_i64()?;
            if degree > 64 || exponent.unsigned_abs() > 128 {
                return None;
            }
            let base_value = self.read(base, depth)?;
            if exponent < 0 {
                self.remember_inverse(base, base_value.clone());
            }
            // A reduced rational power uses one branch per base and
            // denominator. In particular b^(-1/2) and sqrt(b) use the
            // same generator, so their product reduces to one.
            let root = if let Some(root) = self.radicals.get(&(base, degree)) {
                root.clone()
            } else {
                let branch = if exponent == 1 {
                    node
                } else {
                    let power = super::Q::new(1.into(), degree.into());
                    let power = self.graph.num(Number::rat(power));
                    self.graph.node(core::POW, &[base, power])
                };
                let mut relation = vec![Value::zero(); degree.checked_add(1)?];
                *relation.first_mut()? = base_value.neg();
                *relation.last_mut()? = Value::one();
                let root = self.adjoin(branch, self.field.algebraic(relation).ok()?)?;
                self.radicals.insert((base, degree), root.clone());
                root
            };
            return root.power(exponent).ok();
        }
        let op = self.graph.op(node);
        let args = self.graph.children(node).to_vec();
        if Some(op) == self.root_of {
            let [index, raw @ ..] = args.as_slice() else {
                return None;
            };
            let index = usize::try_from(self.graph.number_of(*index)?.to_i64()?).ok()?;
            if index >= raw.len().checked_sub(1)? || raw.len() > 65 {
                return None;
            }
            let relation = raw
                .iter()
                .map(|&coefficient| self.read(coefficient, depth))
                .collect::<Option<_>>()?;
            return self.adjoin(node, self.field.algebraic(relation).ok()?);
        }
        if self.graph.ops().lookup(poly_eval::NAME) == Some(op) {
            let (&argument, coefficients) = args.split_first()?;
            let argument = self.read(argument, depth)?;
            return coefficients
                .iter()
                .rev()
                .try_fold(Value::zero(), |value, &coefficient| {
                    value
                        .product(&argument)
                        .ok()?
                        .sum(&self.read(coefficient, depth)?)
                        .ok()
                });
        }
        match (op, args.as_slice()) {
            | (core::ADD, _) => {
                args.iter().try_fold(Value::zero(), |value, &term| {
                    value.sum(&self.read(term, depth)?).ok()
                })
            },
            | (core::MUL, _) => {
                args.iter().try_fold(Value::one(), |value, &term| {
                    value.product(&self.read(term, depth)?).ok()
                })
            },
            | (core::POW, &[base, exponent]) => {
                let power = self.graph.number_of(exponent)?.to_i64()?;
                if power.unsigned_abs() > 128 {
                    return None;
                }
                let base_value = self.read(base, depth)?;
                let value = base_value.power(power).ok()?;
                if power < 0 {
                    self.remember_inverse(base, base_value);
                }
                Some(value)
            },
            | (op, &[argument])
                if [
                    self.functions.exp,
                    self.functions.ln,
                    self.functions.atan,
                    self.functions.tan,
                ]
                .contains(&op) =>
            {
                if op == self.functions.exp {
                    if let Some(direct) = self.try_exp_shortcut(argument, depth) {
                        return Some(direct);
                    }
                    let derivative = self.exponential_log_derivative(argument, depth)?;
                    if derivative.is_zero() {
                        return Some(Value::one());
                    }
                    if let Ok(Some(dep)) =
                        super::admission::find_hyperexponential_dependency(&self.field, &derivative)
                    {
                        return Some(dep);
                    }
                    return self.adjoin(node, self.field.hyperexponential(derivative).ok()?);
                }
                if op == self.functions.sin || op == self.functions.cos {
                    return self.lower_sin_cos(op, argument, depth);
                }
                let argument_val = self.read(argument, depth)?;
                let derivative = argument_val.differential().ok()?;
                if derivative.is_zero() {
                    return None;
                }
                if op == self.functions.tan {
                    if let Ok(Some(dep)) =
                        super::admission::find_tangent_dependency(&self.field, &derivative)
                    {
                        return Some(dep);
                    }
                    return self.adjoin(node, self.field.tangent(derivative).ok()?);
                }
                let rate = if op == self.functions.ln {
                    derivative.quotient(&argument_val).ok()?
                } else {
                    let denominator = Value::one().sum(&argument_val.power(2).ok()?).ok()?;
                    derivative.quotient(&denominator).ok()?
                };
                if op == self.functions.ln
                    && let Ok(Some((prev, coeff))) =
                        super::admission::find_primitive_dependency(&self.field, &rate)
                    && self.graph.op(argument) == core::POW
                    && let [_, _] = self.graph.children(argument)
                {
                    return prev.product(&Value::from_q(&coeff)).ok();
                }
                let field = self.field.primitive(rate);
                self.adjoin(node, field.ok()?)
            },
            | _ => None,
        }
    }

    fn try_exp_shortcut(
        &mut self,
        argument: NodeId,
        depth: usize,
    ) -> Option<Value> {
        if self.graph.op(argument) == self.functions.ln
            && let [inner] = self.graph.children(argument)
        {
            return self.read(*inner, depth);
        }
        None
    }

    /// Computes D(arg) without adjoining unnecessary Primitive layers for
    /// `atan(g)` or `ln(g)` inside `exp(arg)`.
    fn exponential_log_derivative(
        &mut self,
        argument: NodeId,
        depth: usize,
    ) -> Option<Value> {
        let op = self.graph.op(argument);
        let args = self.graph.children(argument).to_vec();
        if op == self.functions.atan
            && let [g] = args.as_slice()
        {
            let g_val = self.read(*g, depth)?;
            let g_der = g_val.differential().ok()?;
            let den = Value::one().sum(&g_val.power(2).ok()?).ok()?;
            return g_der.quotient(&den).ok();
        }
        if op == self.functions.ln
            && let [g] = args.as_slice()
        {
            let g_val = self.read(*g, depth)?;
            let g_der = g_val.differential().ok()?;
            return g_der.quotient(&g_val).ok();
        }
        if op == core::ADD {
            return args.iter().try_fold(Value::zero(), |acc, &term| {
                let d = self.exponential_log_derivative(term, depth)?;
                acc.sum(&d).ok()
            });
        }
        if op == core::MUL
            && args.len() == 2
            && let Some(q) = self.graph.number_of(args[0]).and_then(Number::to_rational)
        {
            let d = self.exponential_log_derivative(args[1], depth)?;
            return d.product(&Value::from_q(&q)).ok();
        }
        self.read(argument, depth)?.differential().ok()
    }

    fn lower_sin_cos(
        &mut self,
        op: crate::graph::OpId,
        argument: NodeId,
        depth: usize,
    ) -> Option<Value> {
        // Structure Theorem: sin(atan(g)) = g/sqrt(1+g^2), cos(atan(g)) = 1/sqrt(1+g^2).
        if self.graph.op(argument) == self.functions.atan
            && let [g] = self.graph.children(argument).to_vec().as_slice()
        {
            let g_val = self.read(*g, depth)?;
            let one_plus_g2 = Value::one().sum(&g_val.power(2).ok()?).ok()?;
            let half = super::Q::new(1.into(), 2.into());
            let half_node = self.graph.num(Number::rat(half));
            let two_node = self.graph.int(2);
            let g_sq = self.graph.node(core::POW, &[*g, two_node]);
            let one_node = self.graph.int(1);
            let sum_node = self.graph.node(core::ADD, &[one_node, g_sq]);
            let sqrt_node = self.graph.node(core::POW, &[sum_node, half_node]);
            let y = if let Some(existing) = self.radicals.get(&(sum_node, 2)).cloned() {
                existing
            } else {
                let relation = vec![one_plus_g2.neg(), Value::zero(), Value::one()];
                let root = self.adjoin(sqrt_node, self.field.algebraic(relation).ok()?)?;
                self.radicals.insert((sum_node, 2), root.clone());
                root
            };
            return if op == self.functions.sin {
                g_val.quotient(&y).ok()
            } else {
                y.reciprocal().ok()
            };
        }
        // General real tangent representation: t = tan(u/2), sin(u) = 2t/(1+t^2), cos(u) = (1-t^2)/(1+t^2).
        let u_val = self.read(argument, depth)?;
        let u_der = u_val.differential().ok()?;
        if u_der.is_zero() {
            return None;
        }
        let half = super::Q::new(1.into(), 2.into());
        let half_rate = u_der.product(&Value::from_q(&half)).ok()?;
        let t = if let Ok(Some(dep)) =
            super::admission::find_tangent_dependency(&self.field, &half_rate)
        {
            dep
        } else {
            let half_node = self.graph.num(Number::rat(half));
            let half_arg = product(self.graph, &[half_node, argument]);
            let tan_node = self.graph.node(self.functions.tan, &[half_arg]);
            self.adjoin(tan_node, self.field.tangent(half_rate).ok()?)?
        };
        let t2 = t.power(2).ok()?;
        let denom = Value::one().sum(&t2).ok()?;
        if op == self.functions.sin {
            let two = Value::from_q(&super::Q::from_integer(2.into()));
            two.product(&t).ok()?.quotient(&denom).ok()
        } else {
            Value::one().difference(&t2).ok()?.quotient(&denom).ok()
        }
    }

    fn adjoin(
        &mut self,
        node: NodeId,
        field: Field,
    ) -> Option<Value> {
        let generator = field.generator().ok()?;
        if let Layer::Algebraic { defining, .. } = field.0.as_ref() {
            let derivative = crate::rules::calculus::risch::poly::formal_derivative(defining);
            self.separants.push(field.coefficients(derivative).ok()?);
        }
        self.field = field.clone();
        self.bindings.push((field, node));
        Some(generator)
    }

    fn remember_inverse(
        &mut self,
        node: NodeId,
        value: Value,
    ) {
        if self.inverses.iter().all(|(previous, _)| *previous != node) {
            self.inverses.push((node, value));
        }
    }
}

/// The implicit chain rule for a root uses its separant. A formal unit
/// can specialize to a zero divisor when two source generators are
/// dependent. Ground this condition in the source domain before exposing
/// an exact identity established in the abstract presentation.
fn regular_branch(
    graph: &mut Graph,
    bindings: &[(Field, NodeId)],
    inverses: &[(NodeId, Value)],
    separant: &Value,
) -> bool {
    if inverses.iter().any(|(_, original)| {
        original
            .quotient(separant)
            .is_ok_and(|ratio| polynomial(&ratio))
    }) {
        return true;
    }
    render(graph, bindings, inverses, separant.clone())
        .is_some_and(|node| graph.facts(node).has(Facts::NONZERO))
}

fn render(
    graph: &mut Graph,
    bindings: &[(Field, NodeId)],
    inverses: &[(NodeId, Value)],
    input: Value,
) -> Option<NodeId> {
    if polynomial(&input) {
        return render_polynomial(graph, bindings, &input);
    }
    for (node, inverse) in inverses {
        crate::cancellation::checkpoint().ok()?;
        let value = input.product(inverse).ok()?;
        if polynomial(&value) {
            let numerator = render_polynomial(graph, bindings, &value)?;
            let minus_one = graph.int(-1);
            let inverse = graph.node(core::POW, &[*node, minus_one]);
            return Some(product(graph, &[numerator, inverse]));
        }
    }
    if inverses.is_empty() {
        return None;
    }
    let inverse = inverses
        .iter()
        .try_fold(Value::one(), |product, (_, value)| {
            product.product(value).ok()
        })?;
    let mut numerator = input;
    for power in 1..=8 {
        crate::cancellation::checkpoint().ok()?;
        numerator = numerator.product(&inverse).ok()?;
        if polynomial(&numerator) {
            let numerator = render_polynomial(graph, bindings, &numerator)?;
            let factors = inverses.iter().map(|(node, _)| *node).collect::<Vec<_>>();
            let combined = product(graph, &factors);
            let exponent = graph.int(-power);
            let denominator = graph.node(core::POW, &[combined, exponent]);
            return Some(product(graph, &[numerator, denominator]));
        }
    }
    None
}

fn polynomial(value: &Value) -> bool {
    match &value.0 {
        | Form::Rational(_) => true,
        | Form::Fraction {
            numerator,
            denominator,
            ..
        } => {
            matches!(denominator.as_slice(), [coefficient] if coefficient.is_one())
                && numerator.iter().all(polynomial)
        },
        | Form::Algebraic { coefficients, .. } => coefficients.iter().all(polynomial),
        | Form::Unfinished(_) => false,
    }
}

fn render_polynomial(
    graph: &mut Graph,
    bindings: &[(Field, NodeId)],
    value: &Value,
) -> Option<NodeId> {
    let (field, coefficients) = match &value.0 {
        | Form::Rational(value) => return Some(graph.num(Number::rat(value.clone()))),
        | Form::Fraction { field, numerator, .. } => (field, numerator),
        | Form::Algebraic { field, coefficients } => (field, coefficients),
        | Form::Unfinished(_) => return None,
    };
    let (_, generator) = bindings.iter().find(|(candidate, _)| candidate == field)?;
    let coefficients = coefficients
        .iter()
        .map(|value| render_polynomial(graph, bindings, value))
        .collect::<Option<Vec<_>>>()?;
    Some(match coefficients.as_slice() {
        | [] => sum(graph, &[]),
        | [constant] => *constant,
        | _ => poly_eval::node(graph, *generator, &coefficients),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::Engine;
    use crate::graph::Env;

    #[test]
    fn graph_branch_roundtrip_preserves_a_nested_normal_pole() {
        let mut graph = Graph::new();
        let engine = Engine::install(&mut graph, &[crate::rules::calculus::calculus()]).unwrap();
        let integral = graph.ops().lookup("integral").unwrap();
        let functions = *graph.ops().attr::<Functions>(integral).unwrap();
        let x = graph.parse("x").unwrap();
        let source =
            "-((1+exp(ln(x))/x)/(x+exp(ln(x))) + 1/(2*sqrt(x+2)))/(ln(x+exp(ln(x)))+sqrt(x+2))^2";
        let input = graph.parse(source).unwrap();
        let env = Env::symbolic();
        let mut cx = Cx {
            graph: &mut graph,
            engine: &engine,
            env: &env,
        };
        let (primitive, residual) =
            reduce_expression(&mut cx, functions, input, x).expect("recursive exact reduction");
        assert!(cx.graph.number_of(residual).is_some_and(Number::is_zero));
        assert!(!cx.graph.number_of(primitive).is_some_and(Number::is_zero));
    }
    #[test]
    fn graph_constants_choose_the_original_real_embeddings() {
        let mut graph = Graph::new();
        let _engine = Engine::install(&mut graph, &[crate::rules::calculus::calculus()]).unwrap();
        let integral = graph.ops().lookup("integral").unwrap();
        let functions = *graph.ops().attr::<Functions>(integral).unwrap();
        let x = graph.parse("x").unwrap();
        let input = graph.parse("root_of(0,-2,0,1)+sqrt(3)+ln(x)").unwrap();
        let (_, domain, value) =
            lower_source(&mut graph, functions, input, x).expect("admitted input");
        let constants = value.field().unwrap().constant_field();
        let basis = constants.generator().unwrap();
        let generator = domain.render(&mut graph, basis).unwrap();
        let constant = constant_coefficient(&value).unwrap().unwrap();
        let rendered = domain.render(&mut graph, constant).unwrap();
        let env = Env::numeric(0.0);
        assert!(graph.eval(generator, &env).unwrap().is_finite());
        let selected = graph.eval(rendered, &env).unwrap();
        assert!((selected - (3.0_f64.sqrt() - 2.0_f64.sqrt())).abs() < 1e-10);
    }
}
