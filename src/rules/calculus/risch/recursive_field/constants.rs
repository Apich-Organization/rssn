//! Real embeddings for the algebraic constants visible in one graph.
//! Exact root isolation selects a compatible component. Numerical root
//! ordering and approximate equality are not used in field admission.

use std::collections::HashMap;
use std::collections::HashSet;

use num_traits::ToPrimitive as _;

use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::rules::calculus::integrate::Functions;
use crate::rules::calculus::risch::algebraic_extension;
use crate::rules::calculus::risch::elem::Coeff;
use crate::rules::calculus::risch::product;
use crate::rules::calculus::trager;
use crate::rules::poly::algebra;
use crate::rules::poly::univariate;

use super::Field;
use super::Q;
use super::Value;
use super::mapping::DifferentialMap;

pub(super) struct Seeds {
    pub(super) field: Field,
    pub(super) branch: RealRoot,
    pub(super) values: HashMap<NodeId, Value>,
    pub(super) radicals: HashMap<(NodeId, usize), Value>,
}

#[derive(Clone)]
pub(super) struct RealRoot {
    modulus: Vec<Q>,
    index: usize,
    interval: (Q, Q),
}

struct Input {
    node: NodeId,
    root: RealRoot,
    radical: Option<(NodeId, usize, i64)>,
}

impl RealRoot {
    fn rational() -> Self {
        Self {
            modulus: vec![Q::zero(), Q::one()],
            index: 0,
            interval: (Q::zero(), Q::zero()),
        }
    }

    fn new(
        modulus: Vec<Q>,
        index: usize,
    ) -> Option<Self> {
        let interval = algebra::isolate(&modulus).get(index)?.clone();
        Some(Self {
            modulus,
            index,
            interval,
        })
    }

    pub(super) fn render(
        &self,
        graph: &mut Graph,
    ) -> Option<NodeId> {
        let defining = self
            .modulus
            .iter()
            .map(|q| q.is_integer().then(|| q.to_integer()))
            .collect::<Option<Vec<_>>>()?;
        let (root, scales) = algebraic_extension::real_constant_at(graph, &defining, self.index)?;
        let scale = scales.get(1)?;
        if *scale == Q::one() {
            Some(root)
        } else {
            let scale = graph.num(Number::rat(scale.clone()));
            Some(product(graph, &[scale, root]))
        }
    }

    pub(super) fn lift(
        &self,
        modulus: &[Q],
        coordinates: &[Q],
    ) -> Option<Self> {
        select_embedding(modulus, [(self, coordinates)])
    }
}

impl Seeds {
    pub(super) fn collect(
        graph: &Graph,
        functions: Functions,
        input: NodeId,
    ) -> Option<Self> {
        let mut output = Self {
            field: Field::rationals(),
            branch: RealRoot::rational(),
            values: HashMap::new(),
            radicals: HashMap::new(),
        };
        for input in constant_inputs(graph, functions, input)? {
            if let Some((base, degree, exponent)) = input.radical
                && let Some(root) = output.radicals.get(&(base, degree))
            {
                output.values.insert(input.node, root.power(exponent).ok()?);
                continue;
            }
            // If an explicit selection is outside the arithmetic budget,
            // the usual formal presentation remains available to the lowerer.
            let _ = output.adjoin(&input);
        }
        Some(output)
    }

    fn adjoin(
        &mut self,
        input: &Input,
    ) -> Option<()> {
        let components =
            trager::constant_components(&self.branch.modulus, &input.root.modulus, 24)?;
        for component in components {
            crate::cancellation::checkpoint().ok()?;
            let Some(branch) = select_embedding(
                &component.modulus,
                [
                    (&self.branch, &component.previous),
                    (&input.root, &component.root),
                ],
            ) else {
                continue;
            };
            let field = if component.modulus.len() == 2 {
                Field::rationals()
            } else {
                Field::number_field(&component.modulus).ok()?
            };
            let root = field.constant_coordinates(&component.root).ok()?;
            let images = if self.field == Field::rationals() {
                Vec::new()
            } else {
                vec![field.constant_coordinates(&component.previous).ok()?]
            };
            let embedding = DifferentialMap::new(self.field.clone(), field.clone(), images).ok()?;
            if !embedding.embeds_constant_field() {
                return None;
            }
            let eval =
                input
                    .root
                    .modulus
                    .iter()
                    .rev()
                    .try_fold(Value::zero(), |value, coefficient| {
                        value
                            .product(&root)
                            .ok()?
                            .sum(&Value::from_q(coefficient))
                            .ok()
                    })?;
            if !eval.is_zero() {
                return None;
            }
            let values = self
                .values
                .iter()
                .map(|(node, value)| Some((*node, embedding.apply(value).ok()?)))
                .collect::<Option<HashMap<_, _>>>()?;
            let radicals = self
                .radicals
                .iter()
                .map(|(key, value)| Some((*key, embedding.apply(value).ok()?)))
                .collect::<Option<HashMap<_, _>>>()?;
            let value = match input.radical {
                | Some((_, _, exponent)) => root.power(exponent).ok()?,
                | None => root.clone(),
            };
            self.values = values;
            self.radicals = radicals;
            self.branch = branch;
            self.field = field;
            self.values.insert(input.node, value);
            if let Some((base, degree, _)) = input.radical {
                self.radicals.insert((base, degree), root);
            }
            return Some(());
        }
        None
    }
}

impl Field {
    pub(super) fn constant_coordinates(
        &self,
        coefficients: &[Q],
    ) -> super::Exact<Value> {
        if *self == Self::rationals() {
            return match coefficients {
                | [] => Ok(Value::zero()),
                | [rational] => Ok(Value::from_q(rational)),
                | _ => Err(super::FieldError::InvalidRelation),
            };
        }
        self.coefficients(coefficients.iter().map(Value::from_q).collect())
    }
}

fn constant_inputs(
    graph: &Graph,
    functions: Functions,
    input: NodeId,
) -> Option<Vec<Input>> {
    let root_of = graph.ops().lookup("root_of");
    let mut pending = vec![input];
    let mut explored = HashSet::new();
    let mut found = Vec::new();
    while let Some(node) = pending.pop() {
        if !explored.insert(node) {
            continue;
        }
        if explored.len() > 2048 {
            return None;
        }
        crate::cancellation::checkpoint().ok()?;
        let args = graph.children(node);
        if Some(graph.op(node)) == root_of {
            if let [first, coefficients @ ..] = args
                && let Some(index) = graph
                    .number_of(*first)
                    .and_then(Number::to_i64)
                    .and_then(|i| usize::try_from(i).ok())
                && let Some(coefficients) = coefficients
                    .iter()
                    .map(|&coefficient| graph.number_of(coefficient)?.to_rational())
                    .collect::<Option<Vec<_>>>()
                && let Some(polynomial) = squarefree_monic(coefficients)
                && let Some(root) = RealRoot::new(polynomial, index)
            {
                found.push(Input {
                    node,
                    root,
                    radical: None,
                });
                continue;
            }
        } else if let Some((base, exponent)) =
            trager::fractional_power(graph, node, Some(functions.sqrt))
            && let Some(rational) = graph.number_of(base).and_then(Number::to_rational)
            && rational > Q::zero()
            && let (Some(degree @ 2..=24), Some(exponent)) =
                (exponent.denom().to_usize(), exponent.numer().to_i64())
            && exponent.unsigned_abs() <= 128
        {
            let mut polynomial = vec![Q::zero(); degree + 1];
            polynomial[0] = -rational;
            polynomial[degree] = Q::one();
            let index = usize::from(degree.is_multiple_of(2));
            if let Some(root) = RealRoot::new(polynomial, index) {
                found.push(Input {
                    node,
                    root,
                    radical: Some((base, degree, exponent)),
                });
                continue;
            }
        }
        pending.extend(args);
    }
    Some(found)
}

fn squarefree_monic(mut coefficients: Vec<Q>) -> Option<Vec<Q>> {
    while coefficients
        .last()
        .is_some_and(|coefficient| *coefficient == Q::zero())
    {
        coefficients.pop();
    }
    let leading = coefficients.last()?.clone();
    if !(2..=25).contains(&coefficients.len()) {
        return None;
    }
    for coefficient in &mut coefficients {
        *coefficient /= &leading;
    }
    let gcd = univariate::gcd(&coefficients, &univariate::derivative(&coefficients));
    crate::rules::calculus::algebraic_field::div_exact(&coefficients, &gcd)
}

fn select_embedding<'a, const N: usize>(
    modulus: &[Q],
    required: [(&'a RealRoot, &'a [Q]); N],
) -> Option<RealRoot> {
    for (index, initial) in algebra::isolate(modulus).into_iter().enumerate() {
        if required.iter().any(|(target, coordinates)| {
            target.interval.0 == target.interval.1
                && !affine_constant(coordinates, &target.interval.0)
        }) {
            continue;
        }
        let mut interval = initial.clone();
        for bits in [16usize, 32, 64, 128, 256] {
            crate::cancellation::checkpoint().ok()?;
            let width = Q::new(1.into(), num_bigint::BigInt::from(1) << bits);
            interval = algebra::refine_interval(modulus, interval, &width);
            let mut matches = true;
            let mut disjoint = false;
            for (target, coordinates) in &required {
                if target.interval.0 == target.interval.1 {
                    continue;
                }
                let image = evaluate_interval(coordinates, &interval);
                if image.1 <= target.interval.0 || image.0 >= target.interval.1 {
                    disjoint = true;
                    break;
                }
                matches &= image.0 > target.interval.0 && image.1 < target.interval.1;
            }
            if disjoint {
                break;
            }
            if matches {
                return Some(RealRoot {
                    modulus: modulus.to_vec(),
                    index,
                    interval: initial,
                });
            }
        }
    }
    None
}

fn affine_constant(
    coordinates: &[Q],
    target: &Q,
) -> bool {
    match coordinates {
        | [] => *target == Q::zero(),
        | [constant] => constant == target,
        | _ => false,
    }
}

fn evaluate_interval(
    coordinates: &[Q],
    interval: &(Q, Q),
) -> (Q, Q) {
    coordinates
        .iter()
        .rev()
        .fold((Q::zero(), Q::zero()), |(lo, hi), coefficient| {
            let values = [
                &lo * &interval.0,
                &lo * &interval.1,
                &hi * &interval.0,
                &hi * &interval.1,
            ];
            let lower = values
                .iter()
                .min()
                .map_or_else(Q::zero, |v| v + coefficient);
            let upper = values
                .iter()
                .max()
                .map_or_else(Q::zero, |v| v + coefficient);
            (lower, upper)
        })
}
