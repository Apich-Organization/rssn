//! Lowers successive algebraic branches to one integral primitive element.
//! Arithmetic uses an integral primitive element. Rendering projects the
//! answer to the original power basis and retains the original branches.

mod primitive_element;

use std::collections::HashMap;
use std::collections::HashSet;

use num_traits::ToPrimitive as _;

use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::OpId;
use crate::rules::calculus::algebraic_field::Frac;
use crate::rules::calculus::poly_eval;
use crate::rules::calculus::risch::Q;
use crate::rules::calculus::risch::elem::Coeff;
use crate::rules::calculus::risch::elem::Elem;
use crate::rules::calculus::risch::linear_rde;
use crate::rules::calculus::risch::poly;
use crate::rules::calculus::risch::rational_rde::RdeError;
use crate::rules::calculus::risch::term_of;
use crate::rules::calculus::risch::tower::Tower;
use crate::rules::calculus::risch::tower_rde;

use super::DefiningGenerator;
use super::Element;
use super::Extension;
use super::Lower;
use super::MAX_NODES;
use super::MAX_POWER;
use super::elem_of;
use super::fractional_power;
use primitive_element::MAX_RANK;
use primitive_element::SquareClasses;
use primitive_element::eval;
use primitive_element::flatten;
use primitive_element::integral_relation;
use primitive_element::rescale;

pub(super) struct Chart {
    branches: Vec<Branch>,
    powers: Vec<Vec<Elem>>,
    pub(super) aliases: HashMap<NodeId, Element>,
    pub(super) defining: Vec<Elem>,
    pub(super) certified: bool,
}

struct Branch {
    node: NodeId,
    degree: usize,
}

impl Chart {
    /// A primitive element can identify different branches at an isolated
    /// x-value even if both source generators are regular there. Converting
    /// back to the original power basis first cancels poles introduced only
    /// by that chart, so they are not emitted in the graph.
    pub(super) fn expand(
        &self,
        value: &Element,
    ) -> Option<Element> {
        let result = Element(poly::trim(expand(&self.powers, &value.0)?));
        super::is_bounded(&result).then_some(result)
    }

    /// Differential equations can be cheaper in the source tower basis.
    /// A primitive element can introduce apparent poles in every column
    /// even when the connections of the original branches are sparse.
    pub(super) fn connection(
        &self,
        field: &Extension<'_>,
        multiplier: &Element,
        right: &Element,
    ) -> Result<Option<Element>, RdeError> {
        let basis = self.basis(field).ok_or(RdeError::Arithmetic)?;
        let rank = basis.len();
        let coordinates = |value: &Element| -> Result<Vec<Frac>, RdeError> {
            let expanded = self.expand(value).ok_or(RdeError::Arithmetic)?;
            let mut output = vec![Frac::zero(); rank];
            for (out, coefficient) in output.iter_mut().zip(&expanded.0) {
                *out = tower_rde::as_fraction(coefficient).ok_or(RdeError::Arithmetic)?;
            }
            Ok(output)
        };
        let mut matrix = vec![vec![Frac::zero(); rank]; rank];
        for (index, variable) in basis.iter().enumerate() {
            crate::cancellation::checkpoint().map_err(|_| RdeError::Budget)?;
            let derivative = field.derivative(variable).ok_or(RdeError::Arithmetic)?;
            let product = field
                .mul(multiplier, variable)
                .ok_or(RdeError::Arithmetic)?;
            for (row, value) in matrix
                .iter_mut()
                .zip(coordinates(&field.add(&derivative, &product))?)
            {
                row[index] = value.neg();
            }
        }
        let Some(solution) = linear_rde::solve(&matrix, &coordinates(right)?)? else {
            return Ok(None);
        };
        let primitive = solution.into_iter().zip(&basis).try_fold(
            Element::default(),
            |sum, (value, coefficient)| {
                let value = tower_rde::from_fraction(value).ok_or(RdeError::Arithmetic)?;
                Ok::<_, RdeError>(field.add(&sum, &rescale(coefficient, &value)))
            },
        )?;
        let derivative = field.derivative(&primitive).ok_or(RdeError::Arithmetic)?;
        let product = field
            .mul(multiplier, &primitive)
            .ok_or(RdeError::Arithmetic)?;
        if !field
            .sub(&field.add(&derivative, &product), right)
            .is_zero()
        {
            return Err(RdeError::Arithmetic);
        }
        Ok(Some(primitive))
    }

    fn basis(
        &self,
        field: &Extension<'_>,
    ) -> Option<Vec<Element>> {
        let mut basis = vec![field.scalar(Elem::one())];
        for branch in &self.branches {
            let generator = self.aliases.get(&branch.node)?;
            let n = basis.len();
            for _ in 1..branch.degree {
                let offset = basis.len() - n;
                for index in offset..offset + n {
                    basis.push(field.mul(&basis[index], generator)?);
                }
            }
        }
        (basis.len() == self.powers.len()).then_some(basis)
    }

    pub(super) fn render(
        &self,
        graph: &mut Graph,
        x: NodeId,
        value: &Element,
    ) -> Option<NodeId> {
        if value.is_zero() {
            return Some(graph.int(0));
        }
        let mut values = value
            .0
            .iter()
            .map(|coefficient| term_of(graph, coefficient, x, &[]))
            .collect::<Option<Vec<_>>>()?;
        for branch in &self.branches {
            if values.len() <= 1 {
                break;
            }
            values = values
                .chunks(branch.degree)
                .map(|part| poly_eval::node(graph, branch.node, part))
                .collect();
        }
        match values.as_slice() {
            | [result] => Some(*result),
            | _ => None,
        }
    }
}

fn expand(
    powers: &[Vec<Elem>],
    coefficients: &[Elem],
) -> Option<Vec<Elem>> {
    if coefficients.len() > powers.len() {
        return None;
    }
    let mut result = vec![Elem::zero(); powers.len()];
    for (column, coefficient) in powers.iter().zip(coefficients) {
        if coefficient.is_zero() {
            continue;
        }
        for (sum, power) in result.iter_mut().zip(column) {
            if !power.is_zero() {
                *sum = sum.add(&power.mul(coefficient));
            }
        }
    }
    Some(result)
}

/// The graph determines a topological order, so coefficients of a root
/// may use any admitted earlier branch. Polynomial arithmetic below
/// also supports several unrelated roots on the same base field.
pub(super) fn build(
    graph: &Graph,
    sqrt: OpId,
    input: NodeId,
    x: NodeId,
) -> Option<Chart> {
    let root_of = graph.ops().lookup("root_of");
    if crate::rules::calculus::trager::find_root(graph, input, Some(sqrt)).is_some() {
        return None;
    }
    let roots = discover(graph, input, sqrt, root_of)?;
    if roots.len() < 2 {
        return None;
    }
    let tower = Tower::with_variable();
    let index = HashMap::new();
    let first = *roots.first()?;
    let mut memo = HashMap::new();
    let (defining, scale) = relation(graph, first, sqrt, root_of, None, |node| {
        Some(Element(vec![elem_of(
            graph, node, 1, x, &index, &mut memo,
        )?]))
    })?;
    let mut squares = SquareClasses::new();
    let mut certified = squares.extend(&defining).is_some();
    let defining = defining
        .into_iter()
        .map(|coefficient| {
            match coefficient.0.as_slice() {
                | [] => Some(Elem::zero()),
                | [scalar] => Some(scalar.clone()),
                | _ => None,
            }
        })
        .collect::<Option<Vec<_>>>()?;
    let first_degree = defining.len().checked_sub(1)?;
    let mut scale_power = Elem::one();
    let powers = (0..first_degree)
        .map(|i| {
            let mut column = vec![Elem::zero(); first_degree];
            column[i] = scale_power.clone();
            scale_power = scale_power.mul(&scale);
            column
        })
        .collect();
    let mut chart = DefiningGenerator::Compositum(Chart {
        branches: vec![Branch {
            node: first,
            degree: first_degree,
        }],
        powers,
        aliases: HashMap::from([(first, Element(vec![Elem::zero(), scale.inv()?]))]),
        defining,
        certified,
    });
    for &node in roots.iter().skip(1) {
        crate::cancellation::checkpoint().ok()?;
        let old = Extension::new(&tower, chart.modulus()?)?;
        let mut reader = Lower {
            extension: &old,
            graph,
            generator: &chart,
            sqrt: Some(sqrt),
            x,
            index: &index,
            base_memo: HashMap::new(),
            memo: HashMap::new(),
            inverse_bases: Vec::new(),
        };
        let (defining, scale) = relation(graph, node, sqrt, root_of, Some(&old), |term| {
            reader.read(term, 0)
        })?;
        certified = certified && squares.extend(&defining).is_some();
        let flat = flatten(&tower, &old, &defining)?;
        let DefiningGenerator::Compositum(contents) = &mut chart else {
            return None;
        };
        for value in contents.aliases.values_mut() {
            *value = eval(&flat.field, &value.0, &flat.old)?;
        }
        contents
            .aliases
            .insert(node, rescale(&flat.new, &scale.inv()?));
        let n = contents.powers.len();
        contents.powers = flat
            .powers
            .into_iter()
            .map(|column| {
                let mut original = Vec::new();
                let mut scale_power = Elem::one();
                for block in column.chunks(n) {
                    let expanded = expand(&contents.powers, block)?;
                    original.extend(
                        expanded
                            .into_iter()
                            .map(|coefficient| coefficient.mul(&scale_power)),
                    );
                    scale_power = scale_power.mul(&scale);
                }
                Some(original)
            })
            .collect::<Option<_>>()?;
        contents.branches.push(Branch {
            node,
            degree: defining.len() - 1,
        });
        contents.defining = flat.field.modulus;
        contents.certified = certified;
    }
    match chart {
        | DefiningGenerator::Compositum(contents) => Some(contents),
        | _ => None,
    }
}

fn discover(
    graph: &Graph,
    input: NodeId,
    sqrt: OpId,
    root_of: Option<OpId>,
) -> Option<Vec<NodeId>> {
    let mut pending = vec![(input, false)];
    let mut seen = HashSet::new();
    let mut roots = Vec::new();
    while let Some((node, visited)) = pending.pop() {
        if visited {
            if Some(graph.op(node)) == root_of
                || fractional_power(graph, node, Some(sqrt)).is_some()
            {
                roots.push(node);
            }
            continue;
        }
        if !seen.insert(node) {
            continue;
        }
        if seen.len() > MAX_NODES {
            return None;
        }
        pending.push((node, true));
        pending.extend(
            graph
                .children(node)
                .iter()
                .rev()
                .map(|&child| (child, false)),
        );
    }
    Some(roots)
}

fn relation(
    graph: &Graph,
    node: NodeId,
    sqrt: OpId,
    root_of: Option<OpId>,
    old: Option<&Extension<'_>>,
    mut lower: impl FnMut(NodeId) -> Option<Element>,
) -> Option<(Vec<Element>, Elem)> {
    let power = |value: &Element, exponent: i64| {
        if exponent.unsigned_abs() > MAX_POWER {
            return None;
        }
        if let Some(ext) = old {
            ext.power(value, exponent)
        } else {
            match value.0.as_slice() {
                | [scalar] => Some(Element(vec![scalar.pow_i(exponent)?])),
                | _ => None,
            }
        }
    };
    let one = Element(vec![Elem::one()]);
    let monic = if Some(graph.op(node)) == root_of {
        let [selected, coefficients @ ..] = graph.children(node) else {
            return None;
        };
        let selected = usize::try_from(graph.number_of(*selected)?.to_i64()?).ok()?;
        let degree = coefficients.len().checked_sub(1)?;
        if !(2..=MAX_RANK).contains(&degree) || selected >= degree {
            return None;
        }
        let mut parts = coefficients
            .iter()
            .copied()
            .map(&mut lower)
            .collect::<Option<Vec<_>>>()?;
        let lead = parts.pop()?;
        let inverse = power(&lead, -1)?;
        for value in &mut parts {
            *value = if let Some(ext) = old {
                ext.mul(value, &inverse)?
            } else {
                rescale(value, inverse.0.first()?)
            };
        }
        parts.push(one);
        parts
    } else {
        let (base, exponent) = fractional_power(graph, node, Some(sqrt))?;
        let degree = exponent.denom().to_usize()?;
        if !(2..=MAX_RANK).contains(&degree) {
            return None;
        }
        let base = lower(base)?;
        let density = power(&base, exponent.numer().to_i64()?)?;
        let mut monic = vec![Element::default(); degree + 1];
        monic[0] = rescale(&density, &Elem::from_q(&Q::from_integer((-1).into())));
        monic[degree] = one;
        monic
    };
    integral_relation(monic)
}
