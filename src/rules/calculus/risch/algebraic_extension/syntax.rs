//! Builds algebraic coefficient fields over the generators of a symbolic input.

mod compositum;
mod hyperexponential;
mod outer_exponential;
mod primitive;
mod quadratic;

pub(in crate::rules::calculus) use hyperexponential::analyze as analyze_algebraic_exponential;
pub(in crate::rules::calculus) use hyperexponential::integrate_special as integrate_curve_special;
pub(in crate::rules::calculus) use primitive::Obstruction as PrimitiveObstruction;
pub(in crate::rules::calculus) use primitive::analyze as analyze_algebraic_primitive;
pub(in crate::rules::calculus) use quadratic::analyze as analyze_quadratic_curve;

use std::collections::HashMap;
use std::collections::HashSet;

use num_bigint::BigInt;
use num_traits::Signed;
use num_traits::ToPrimitive;

use crate::graph::Cx;
use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::OpId;
use crate::graph::op::core;
use crate::rules::calculus::algebraic_field as rational;
use crate::rules::calculus::algebraic_field::Frac;
use crate::rules::calculus::algebraic_field::kummer_geometrically_irreducible;
use crate::rules::calculus::trager::Root;
use crate::rules::calculus::trager::find_root;
use crate::rules::calculus::trager::fractional_power;
use crate::rules::poly::univariate;

use super::super::Functions;
use super::super::Generator;
use super::super::MAX_LEVELS;
use super::super::Q;
use super::super::build_tower;
use super::super::certified;
use super::super::collect;
use super::super::elem::Coeff;
use super::super::elem::Elem;
use super::super::elem_of;
use super::super::polynomial_of;
use super::super::product;
use super::super::rational_rde;
use super::super::term_of;
use super::super::tower::Kind;
use super::super::tower::Tower;
use super::super::tower_rde;
use super::Element;
use super::Extension;
use super::holomorphic;
use super::logarithms;
use super::rational_curve;

const MAX_NODES: usize = 1024;
const MAX_TOWER_COEFFICIENTS: usize = 8_192;
const MAX_POWER: u64 = 64;
const MAX_EXPLICIT_DEGREE: usize = 16;
const MAX_DENOMINATOR_POWER: i64 = 8;

pub(in crate::rules::calculus::risch) fn integrate(
    cx: &mut Cx<'_>,
    functions: Functions,
    f: NodeId,
    x: NodeId,
) -> Option<NodeId> {
    let domain = Domain::new(cx, functions, f, x, false)?;
    let extension = domain.extension()?;
    let (input, inverse_bases) = domain.lower(cx.graph, &extension, f, x)?;
    let answer = extension.primitive(&input)?;
    domain.render(cx.graph, &extension, answer, &inverse_bases, x)
}

#[derive(Clone)]
pub(in crate::rules::calculus) enum ExplicitAnalysis {
    Solved(NodeId),
    Obstruction(usize),
    PlaneObstruction(Box<crate::rules::calculus::trager::PlaneObstruction>),
    Partial { primitive: NodeId, residual: NodeId },
}

pub(in crate::rules::calculus) fn analyze_explicit(
    cx: &mut Cx<'_>,
    functions: Functions,
    f: NodeId,
    x: NodeId,
    allow_partial: bool,
) -> Option<ExplicitAnalysis> {
    if let Some(domain) = Domain::from_explicit(cx.graph, functions.sqrt, f, x)
        && let Some(result) = analyze_algebraic_form(cx, functions, f, x, allow_partial, &domain)
    {
        return Some(result);
    }
    let domain = Domain::from_compositum(cx.graph, functions.sqrt, f, x)?;
    analyze_algebraic_form(cx, functions, f, x, allow_partial, &domain)
}

fn analyze_algebraic_form(
    cx: &mut Cx<'_>,
    functions: Functions,
    f: NodeId,
    x: NodeId,
    allow_partial: bool,
    domain: &Domain,
) -> Option<ExplicitAnalysis> {
    if allow_partial
        && let Some((defining, aliases)) = domain.explicit_integral_model()
        && let Some(proof) = crate::rules::calculus::trager::explicit_plane_obstruction(
            cx.graph, aliases, f, x, defining,
        )
    {
        return Some(ExplicitAnalysis::PlaneObstruction(proof));
    }
    let extension = domain.extension()?;
    let (input, inverse_bases) = domain.lower(cx.graph, &extension, f, x)?;
    if allow_partial
        && domain.generator.algebraic_independence_can_be_certified()
        && holomorphic::certifies(&extension, &input) == Some(true)
    {
        return Some(ExplicitAnalysis::Obstruction(domain.generator.order()));
    }
    if let Some((branch, projection)) = domain.rational_coordinate()
        && let Some(density) =
            rational_curve::density(&input, projection, &projection.derivative()?)
        && let Some(primitive) = integrate_rational_coordinate(cx, functions, branch, density)
    {
        return Some(ExplicitAnalysis::Solved(primitive));
    }
    let plane = plane_inputs(&extension, &input);
    if allow_partial
        && matches!(domain.generator, DefiningGenerator::Compositum(_))
        && let Some((defining, integrand)) = &plane
        && defining.len() >= 4
        && let Some(general) = crate::rules::calculus::trager::analyze_plane_residues(
            defining.clone(),
            integrand.clone(),
        )
        && let Some(answer) = render_plane_result(
            cx,
            functions,
            x,
            domain,
            &extension,
            &inverse_bases,
            general,
        )
    {
        return Some(answer);
    }
    if let Ok(Some(answer)) = domain.connection(&extension, &Element::default(), &input)
        && let Some(primitive) = domain.render(cx.graph, &extension, answer, &inverse_bases, x)
    {
        return Some(ExplicitAnalysis::Solved(primitive));
    }
    let reduction = logarithms::integrate(&extension, &input);
    if let Some(reduction) = &reduction {
        if allow_partial
            && domain.generator.algebraic_independence_can_be_certified()
            && holomorphic::certifies(&extension, &reduction.residual) == Some(true)
        {
            return Some(ExplicitAnalysis::Obstruction(domain.generator.order()));
        }
        if reduction.residual.is_zero() {
            if let Some(primitive) = domain.render(
                cx.graph,
                &extension,
                reduction.exact.clone(),
                &inverse_bases,
                x,
            ) {
                return Some(ExplicitAnalysis::Solved(primitive));
            }
        }
        if let Some((weight, argument)) = &reduction.logarithm {
            if let Some(argument) =
                domain.render(cx.graph, &extension, argument.clone(), &inverse_bases, x)
            {
                if let Some(exact) = domain.render(
                    cx.graph,
                    &extension,
                    reduction.exact.clone(),
                    &inverse_bases,
                    x,
                ) {
                    let log = cx.graph.node(functions.ln, &[argument]);
                    let scale = cx.graph.num(Number::rat(weight.clone()));
                    let logarithm = product(cx.graph, &[scale, log]);
                    let primitive = super::super::sum(cx.graph, &[exact, logarithm]);
                    return Some(ExplicitAnalysis::Solved(primitive));
                }
            }
        }
    }
    if let Some((defining, integrand)) = plane
        && let Some(general) =
            crate::rules::calculus::trager::analyze_plane(defining, integrand, allow_partial)
        && let Some(answer) = render_plane_result(
            cx,
            functions,
            x,
            domain,
            &extension,
            &inverse_bases,
            general,
        )
    {
        return Some(answer);
    }
    let reduction = reduction?;
    if !allow_partial || reduction.exact.is_zero() {
        return None;
    }
    let primitive = domain.render(cx.graph, &extension, reduction.exact, &inverse_bases, x)?;
    let residual = domain.render(cx.graph, &extension, reduction.residual, &inverse_bases, x)?;
    Some(ExplicitAnalysis::Partial { primitive, residual })
}

fn render_plane_result(
    cx: &mut Cx<'_>,
    functions: Functions,
    x: NodeId,
    domain: &Domain,
    extension: &Extension<'_>,
    inverse_bases: &[(NodeId, Element)],
    general: crate::rules::calculus::trager::PlaneIntegration,
) -> Option<ExplicitAnalysis> {
    use crate::rules::calculus::trager::PlaneIntegration;
    let convert = |coefficients: Vec<Frac>| {
        coefficients
            .into_iter()
            .map(tower_rde::from_fraction)
            .collect::<Option<Vec<_>>>()
            .map(Element)
    };
    match general {
        | PlaneIntegration::Obstruction(proof) => {
            return Some(ExplicitAnalysis::PlaneObstruction(proof));
        },
        | PlaneIntegration::Exact(primitive) => {
            if let Some(primitive) = convert(primitive).and_then(|primitive| {
                domain.render(cx.graph, extension, primitive, inverse_bases, x)
            }) {
                return Some(ExplicitAnalysis::Solved(primitive));
            }
        },
        | PlaneIntegration::Partial { primitive, residual } => {
            let terms = (|| {
                let primitive =
                    domain.render(cx.graph, extension, convert(primitive)?, inverse_bases, x)?;
                let residual =
                    domain.render(cx.graph, extension, convert(residual)?, inverse_bases, x)?;
                Some((primitive, residual))
            })();
            if let Some((primitive, residual)) = terms {
                return Some(ExplicitAnalysis::Partial { primitive, residual });
            }
        },
        | PlaneIntegration::NumberFieldSolved {
            exact,
            field,
            logarithms,
        } => {
            let primitive = (|| {
                let (root, scales) = real_constant_generator(cx.graph, &field)?;
                let exact =
                    domain.render(cx.graph, extension, convert(exact)?, inverse_bases, x)?;
                let mut pieces = vec![exact];
                let half = cx.graph.num(Number::fraction(1, 2)?);
                let two = cx.graph.int(2);
                for logarithm in logarithms {
                    let weights = logarithm
                        .weight
                        .into_iter()
                        .zip(&scales)
                        .map(|(weight, scale)| cx.graph.num(Number::rat(weight * scale)))
                        .collect::<Vec<_>>();
                    let weight = super::super::super::poly_eval::node(cx.graph, root, &weights);
                    let coordinates = logarithm
                        .argument
                        .into_iter()
                        .zip(&scales)
                        .map(|(part, scale)| {
                            let coefficients = part
                                .into_iter()
                                .map(|part| part.scale_poly(std::slice::from_ref(scale)))
                                .collect::<Option<Vec<_>>>()?;
                            domain.render(
                                cx.graph,
                                extension,
                                convert(coefficients)?,
                                inverse_bases,
                                x,
                            )
                        })
                        .collect::<Option<Vec<_>>>()?;
                    let argument =
                        super::super::super::poly_eval::node(cx.graph, root, &coordinates);
                    let square = cx.graph.node(core::POW, &[argument, two]);
                    let log = cx.graph.node(functions.ln, &[square]);
                    pieces.push(product(cx.graph, &[half, weight, log]));
                }
                Some(super::super::sum(cx.graph, &pieces))
            })();
            if let Some(primitive) = primitive {
                return Some(ExplicitAnalysis::Solved(primitive));
            }
        },
        | PlaneIntegration::Solved {
            exact,
            argument,
            weight,
        } => {
            let terms = (|| {
                let exact =
                    domain.render(cx.graph, extension, convert(exact)?, inverse_bases, x)?;
                let argument =
                    domain.render(cx.graph, extension, convert(argument)?, inverse_bases, x)?;
                Some((exact, argument))
            })();
            if let Some((exact, argument)) = terms {
                let two = cx.graph.int(2);
                let squared = cx.graph.node(core::POW, &[argument, two]);
                let log = cx.graph.node(functions.ln, &[squared]);
                let scale = cx
                    .graph
                    .num(Number::rat(weight / Q::from_integer(2.into())));
                let logarithm = product(cx.graph, &[scale, log]);
                return Some(ExplicitAnalysis::Solved(super::super::sum(
                    cx.graph,
                    &[exact, logarithm],
                )));
            }
        },
    }
    None
}

/// The constant field generator can have very large conjugates, even
/// when the residues themselves are small. A positive scale preserves
/// the exact root order while moving the polynomial into a usable
/// numeric range. Its powers transport every ascending coordinate.
fn real_constant_generator(
    graph: &mut Graph,
    defining: &[BigInt],
) -> Option<(NodeId, Vec<Q>)> {
    let rational = defining
        .iter()
        .cloned()
        .map(Q::from_integer)
        .collect::<Vec<_>>();
    let index = crate::rules::poly::algebra::isolate(&rational)
        .len()
        .checked_sub(1)?;
    real_constant_at(graph, defining, index)
}

pub(in crate::rules::calculus::risch) fn real_constant_at(
    graph: &mut Graph,
    defining: &[BigInt],
    index: usize,
) -> Option<(NodeId, Vec<Q>)> {
    let degree = defining.len().checked_sub(1)?;
    let exponent = defining[..degree]
        .iter()
        .enumerate()
        .map(|(index, coefficient)| coefficient.bits().div_ceil((degree - index) as u64))
        .max()
        .unwrap_or(0);
    if exponent <= 4 {
        return Some((
            crate::rules::poly::rootof::make(graph, defining, index)?,
            vec![Q::one(); degree],
        ));
    }
    let unit = BigInt::from(1) << usize::try_from(exponent).ok()?;
    let scale = Q::from_integer(unit);
    let mut powers = Vec::with_capacity(degree + 1);
    let mut current = Q::one();
    for _ in 0..=degree {
        powers.push(current.clone());
        current *= &scale;
    }
    let root_of = graph.ops().lookup("root_of")?;
    let mut arguments = vec![graph.int(i64::try_from(index).ok()?)];
    for (coefficient, scale) in defining.iter().zip(powers.iter().rev()) {
        arguments.push(graph.num(Number::rat(Q::from_integer(coefficient.clone()) / scale)));
    }
    powers.pop()?;
    Some((graph.node(root_of, &arguments), powers))
}

fn plane_inputs(
    extension: &Extension<'_>,
    integrand: &Element,
) -> Option<(Vec<univariate::QPoly>, Vec<Frac>)> {
    if extension.modulus.len() < 3 {
        return None;
    }
    let defining = extension
        .modulus
        .iter()
        .map(|coefficient| {
            let part = tower_rde::as_fraction(coefficient)?;
            (part.den == [Q::one()]).then_some(part.num)
        })
        .collect::<Option<Vec<_>>>()?;
    let integrand = integrand
        .0
        .iter()
        .map(tower_rde::as_fraction)
        .collect::<Option<Vec<_>>>()?;
    Some((defining, integrand))
}

pub(in crate::rules::calculus) fn check_explicit_plane_obstruction(
    graph: &Graph,
    functions: Functions,
    input: NodeId,
    x: NodeId,
    proof: &crate::rules::calculus::trager::PlaneObstruction,
) -> bool {
    let verify = |domain: Domain| {
        if domain.generator.order() != proof.degree() {
            return Some(false);
        }
        if let Some((defining, aliases)) = domain.explicit_integral_model()
            && let Some(checked) = crate::rules::calculus::trager::check_plane_obstruction(
                graph, aliases, input, x, defining, proof,
            )
        {
            return Some(checked);
        }
        let extension = domain.extension()?;
        let (input, _) = domain.lower(graph, &extension, input, x)?;
        let (defining, integrand) = plane_inputs(&extension, &input)?;
        Some(proof.check(&defining, &integrand))
    };
    Domain::from_explicit(graph, functions.sqrt, input, x).and_then(verify) == Some(true)
        || Domain::from_compositum(graph, functions.sqrt, input, x).and_then(verify) == Some(true)
}

#[allow(
    dead_code,
    reason = "explicit holomorphic obstruction certificate helper"
)]
pub(in crate::rules::calculus) fn explicit_holomorphic_obstruction(
    graph: &Graph,
    functions: Functions,
    input: NodeId,
    x: NodeId,
) -> Option<usize> {
    let domain = Domain::from_explicit(graph, functions.sqrt, input, x)?;
    if !domain.generator.algebraic_independence_can_be_certified() {
        return None;
    }
    let extension = domain.extension()?;
    let (input, _) = domain.lower(graph, &extension, input, x)?;
    if holomorphic::certifies(&extension, &input) != Some(true) {
        let (_, residual) = logarithms::reduce_exact(&extension, &input)?;
        if holomorphic::certifies(&extension, &residual) != Some(true) {
            return None;
        }
    }
    Some(domain.generator.order())
}

fn integrate_rational_coordinate(
    cx: &mut Cx<'_>,
    functions: Functions,
    branch: NodeId,
    density: Frac,
) -> Option<NodeId> {
    let tower = Tower::with_variable();
    let density = tower_rde::from_fraction(density)?;
    let primitive = super::super::alg::integrate(&density, &tower)?;
    super::super::render_integral(cx, functions, branch, &[], &primitive)
}

/// Certifies a failure of a nonzero exponential mode over an irreducible
/// Kummer coefficient field. Rationality of the radicand keeps its
/// connection in the same exact base field as the exponential slopes.
pub(in crate::rules::calculus) fn obstruction(
    cx: &mut Cx<'_>,
    functions: Functions,
    f: NodeId,
    x: NodeId,
) -> Option<usize> {
    let domain = Domain::new(cx, functions, f, x, true)?;
    if domain.tower.kind(domain.tower.depth()) != Kind::Exp {
        return None;
    }
    let radical = domain.absolute_radicand()?;
    let connection = radical
        .derivative()?
        .div(&radical)?
        .scale_poly(&[Q::new(1.into(), domain.generator.order().into())])?;
    let extension = domain.extension()?;
    let (input, _) = domain.lower(cx.graph, &extension, f, x)?;
    certified::obstructs_kummer_modes(&connection, &input.0, &domain.tower)?
        .then_some(domain.generator.order())
}

enum DefiningGenerator {
    Kummer {
        root: Root,
        radicand: Elem,
    },
    Compositum(compositum::Chart),
    Explicit {
        node: NodeId,
        aliases: HashSet<NodeId>,
        polynomial: Vec<Elem>,
        constant: bool,
        certified: bool,
        projection: Option<Frac>,
    },
}

impl DefiningGenerator {
    fn order(&self) -> usize {
        match self {
            | Self::Kummer { root, .. } => root.order,
            | Self::Explicit { polynomial, .. } => polynomial.len() - 1,
            | Self::Compositum(chart) => chart.defining.len() - 1,
        }
    }

    fn is_constant(&self) -> bool {
        match self {
            | Self::Kummer { radicand, .. } => radicand.as_q().is_some(),
            | Self::Explicit { constant, .. } => *constant,
            | Self::Compositum(chart) => {
                chart
                    .defining
                    .iter()
                    .all(|coefficient| coefficient.as_q().is_some())
            },
        }
    }

    fn algebraic_independence_can_be_certified(&self) -> bool {
        match self {
            // The rational-base constructor has already checked geometric
            // irreducibility or admitted an irreducible number field.
            | Self::Kummer { .. } => true,
            | Self::Explicit { certified, .. } => *certified,
            // A separable tensor algebra can be reducible. Only the
            // separately checked square classes establish a field over C.
            | Self::Compositum(chart) => chart.certified,
        }
    }

    fn modulus(&self) -> Option<Vec<Elem>> {
        match self {
            | Self::Kummer { root, radicand } => {
                let mut modulus = vec![Elem::zero(); root.order.checked_add(1)?];
                *modulus.first_mut()? = radicand.neg();
                *modulus.last_mut()? = Elem::one();
                Some(modulus)
            },
            | Self::Explicit { polynomial, .. } => Some(polynomial.clone()),
            | Self::Compositum(chart) => Some(chart.defining.clone()),
        }
    }
}

struct Domain {
    generator: DefiningGenerator,
    sqrt: OpId,
    generators: Vec<Generator>,
    tower: Tower,
    index: HashMap<NodeId, usize>,
}

impl Domain {
    fn new(
        cx: &mut Cx<'_>,
        functions: Functions,
        f: NodeId,
        x: NodeId,
        ordered: bool,
    ) -> Option<Self> {
        let symbol = cx.graph.symbol_of(x)?;
        let sqrt = functions.sqrt;
        let root = find_root(cx.graph, f, Some(sqrt))?;
        let mut generators = Vec::new();
        collect(cx.graph, f, symbol, functions, &mut generators);
        if generators.is_empty() || generators.len() > MAX_LEVELS {
            return None;
        }
        if ordered {
            generators.sort_by_key(|generator| generator.kind == Kind::Exp);
        }
        let (tower, index) = build_tower(cx, functions, &generators, x, symbol)?;
        let base = elem_of(
            cx.graph,
            root.base,
            tower.depth(),
            x,
            &index,
            &mut HashMap::new(),
        )?;
        if base.is_zero() || !is_bounded(&Element(vec![base.clone()])) {
            return None;
        }
        Some(Self {
            generator: DefiningGenerator::Kummer { root, radicand: base },
            sqrt,
            generators,
            tower,
            index,
        })
    }

    fn rational_base(
        graph: &Graph,
        sqrt: OpId,
        input: NodeId,
        x: NodeId,
    ) -> Option<Self> {
        let index = HashMap::new();
        let domain = |generator| {
            Self {
                generator,
                sqrt,
                generators: Vec::new(),
                tower: Tower::with_variable(),
                index: HashMap::new(),
            }
        };
        if let Some(root) = find_root(graph, input, Some(sqrt))
            && let Some(radicand) = elem_of(graph, root.base, 1, x, &index, &mut HashMap::new())
        {
            let this = domain(DefiningGenerator::Kummer { root, radicand });
            if this.absolute_radicand().is_some() || this.irreducible_constant_kummer() {
                return Some(this);
            }
        }
        Self::from_explicit(graph, sqrt, input, x)
    }

    fn from_explicit(
        graph: &Graph,
        sqrt: OpId,
        input: NodeId,
        x: NodeId,
    ) -> Option<Self> {
        Some(Self {
            generator: explicit_root(graph, input, x)?,
            sqrt,
            generators: Vec::new(),
            tower: Tower::with_variable(),
            index: HashMap::new(),
        })
    }

    fn from_compositum(
        graph: &Graph,
        sqrt: OpId,
        input: NodeId,
        x: NodeId,
    ) -> Option<Self> {
        Some(Self {
            generator: DefiningGenerator::Compositum(compositum::build(graph, sqrt, input, x)?),
            sqrt,
            generators: Vec::new(),
            tower: Tower::with_variable(),
            index: HashMap::new(),
        })
    }

    fn irreducible_constant_kummer(&self) -> bool {
        let DefiningGenerator::Kummer { radicand, .. } = &self.generator else {
            return false;
        };
        if radicand.as_q().is_none() {
            return false;
        }
        self.generator
            .modulus()
            .and_then(|m| m.iter().map(Coeff::as_q).collect::<Option<Vec<_>>>())
            .is_some_and(|m| irreducible(&m))
    }

    fn absolute_radicand(&self) -> Option<super::super::super::algebraic_field::Frac> {
        let DefiningGenerator::Kummer { root, radicand } = &self.generator else {
            return None;
        };
        let radical = tower_rde::as_fraction(radicand)?;
        if radical.is_zero() || radical.num.len().max(radical.den.len()) > 193 {
            return None;
        }
        let orders = univariate::square_free(&radical.num)
            .into_iter()
            .chain(univariate::square_free(&radical.den))
            .map(|(_, order)| order);
        kummer_geometrically_irreducible(root.order, orders).then_some(radical)
    }

    fn explicit_integral_model(&self) -> Option<(Vec<univariate::QPoly>, &HashSet<NodeId>)> {
        let DefiningGenerator::Explicit {
            aliases, polynomial, ..
        } = &self.generator
        else {
            return None;
        };
        let defining = polynomial
            .iter()
            .map(|coefficient| {
                let fraction = tower_rde::as_fraction(coefficient)?;
                (fraction.den == [Q::one()]).then_some(fraction.num)
            })
            .collect::<Option<_>>()?;
        Some((defining, aliases))
    }

    fn rational_coordinate(&self) -> Option<(NodeId, &Frac)> {
        if let DefiningGenerator::Explicit {
            node,
            projection: Some(projection),
            ..
        } = &self.generator
        {
            Some((*node, projection))
        } else {
            None
        }
    }

    fn connection(
        &self,
        extension: &Extension<'_>,
        multiplier: &Element,
        target: &Element,
    ) -> Result<Option<Element>, rational_rde::RdeError> {
        if let DefiningGenerator::Compositum(chart) = &self.generator {
            return chart
                .connection(extension, multiplier, target)
                .or_else(|_| extension.rational_connection(multiplier, target));
        }
        extension.rational_connection(multiplier, target)
    }

    fn render(
        &self,
        graph: &mut Graph,
        extension: &Extension<'_>,
        answer: Element,
        inverse_bases: &[(NodeId, Element)],
        x: NodeId,
    ) -> Option<NodeId> {
        let coordinates = |value: &Element| {
            let value = match &self.generator {
                | DefiningGenerator::Compositum(chart) => chart.expand(value)?,
                | _ => value.clone(),
            };
            is_polynomial(&value).then_some(value)
        };
        let (numerator, factors, denominator_power) =
            restore_denominator(extension, answer, inverse_bases, coordinates)?;
        let nodes = self.generators.iter().map(|g| g.node).collect::<Vec<_>>();
        let numerator = match &self.generator {
            | DefiningGenerator::Kummer { root, .. } => {
                let exponent = graph.num(Number::fraction(1, i64::try_from(root.order).ok()?)?);
                let branch = graph.node(core::POW, &[root.base, exponent]);
                polynomial_of(graph, &numerator.0, branch, x, &nodes)?
            },
            | DefiningGenerator::Explicit { node, .. } => {
                let coefficients = numerator
                    .0
                    .iter()
                    .map(|coefficient| term_of(graph, coefficient, x, &nodes))
                    .collect::<Option<Vec<_>>>()?;
                super::super::super::poly_eval::node(graph, *node, &coefficients)
            },
            | DefiningGenerator::Compositum(chart) => chart.render(graph, x, &numerator)?,
        };
        if denominator_power == 0 {
            return Some(numerator);
        }
        let denominator = product(graph, &factors);
        let exponent = graph.int(-denominator_power);
        let inverse = graph.node(core::POW, &[denominator, exponent]);
        Some(product(graph, &[numerator, inverse]))
    }

    fn extension(&self) -> Option<Extension<'_>> {
        Extension::new(&self.tower, self.generator.modulus()?)
    }

    fn lower(
        &self,
        graph: &Graph,
        extension: &Extension<'_>,
        f: NodeId,
        x: NodeId,
    ) -> Option<(Element, Vec<(NodeId, Element)>)> {
        let mut lower = self.decoder(graph, extension, x);
        let input = lower.read(f, 0)?;
        Some((input, lower.inverse_bases))
    }

    fn decoder<'a, 'g>(
        &'a self,
        graph: &'g Graph,
        extension: &'a Extension<'a>,
        x: NodeId,
    ) -> Lower<'a, 'g> {
        Lower {
            extension,
            graph,
            generator: &self.generator,
            sqrt: Some(self.sqrt),
            x,
            index: &self.index,
            base_memo: match &self.generator {
                | DefiningGenerator::Kummer { root, radicand } => {
                    HashMap::from([(root.base, radicand.clone())])
                },
                | DefiningGenerator::Explicit { .. } | DefiningGenerator::Compositum(_) => {
                    HashMap::new()
                },
            },
            memo: HashMap::new(),
            inverse_bases: Vec::new(),
        }
    }
}

/// Try the usual single-field chart before admitting a larger algebraic
/// base. The same choice order is used by the exponential and primitive
/// solvers, including when a single chart was found but did not lower
/// the rest of the source expression.
fn over_rational_base<T>(
    cx: &mut Cx<'_>,
    functions: Functions,
    input: NodeId,
    x: NodeId,
    mut analyze: impl FnMut(&mut Cx<'_>, &Domain) -> Option<T>,
) -> Option<T> {
    if let Some(domain) = Domain::rational_base(cx.graph, functions.sqrt, input, x)
        && let Some(result) = analyze(cx, &domain)
    {
        return Some(result);
    }
    let domain = Domain::from_compositum(cx.graph, functions.sqrt, input, x)?;
    analyze(cx, &domain)
}

fn irreducible(poly: &[Q]) -> bool {
    univariate::factor_checked(poly).is_some_and(
        |(_, factors)| matches!(factors.as_slice(), [(factor, 1)] if factor.len() == poly.len()),
    )
}

fn explicit_root(
    graph: &Graph,
    input: NodeId,
    x: NodeId,
) -> Option<DefiningGenerator> {
    let root_of = graph.ops().lookup("root_of")?;
    let mut pending = vec![input];
    let mut seen = HashSet::new();
    let mut aliases = HashSet::new();
    let mut chosen: Option<(NodeId, usize, Vec<Elem>)> = None;
    let index = HashMap::new();
    let mut memo = HashMap::new();
    while let Some(node) = pending.pop() {
        if !seen.insert(node) {
            continue;
        }
        if seen.len() > MAX_NODES {
            return None;
        }
        if graph.op(node) != root_of {
            pending.extend(graph.children(node));
            continue;
        }
        aliases.insert(node);
        let (root_index, polynomial) = explicit_polynomial(graph, node, x, &index, &mut memo)?;
        if let Some((_, selected, previous)) = &chosen {
            if *selected != root_index
                || previous.len() != polynomial.len()
                || previous
                    .iter()
                    .zip(&polynomial)
                    .any(|(a, b)| !a.sub(b).is_zero())
            {
                return None;
            }
        } else {
            chosen = Some((node, root_index, polynomial));
        }
    }
    let (node, _, polynomial) = chosen?;
    let constants = polynomial
        .iter()
        .map(Coeff::as_q)
        .collect::<Option<Vec<_>>>();
    let projection = if constants.is_none() {
        rational_curve::projection(&polynomial)
    } else {
        None
    };
    let (constant, certified) = if let Some(constants) = constants {
        if !irreducible(&constants) {
            return None;
        }
        (true, true)
    } else {
        (
            false,
            projection.is_some() || geometric_eisenstein(&polynomial).unwrap_or(false),
        )
    };
    Some(DefiningGenerator::Explicit {
        node,
        aliases,
        polynomial,
        constant,
        certified,
        projection,
    })
}

fn explicit_polynomial(
    graph: &Graph,
    node: NodeId,
    x: NodeId,
    index: &HashMap<NodeId, usize>,
    memo: &mut HashMap<NodeId, Elem>,
) -> Option<(usize, Vec<Elem>)> {
    let [root, raw @ ..] = graph.children(node) else {
        return None;
    };
    let root = usize::try_from(graph.number_of(*root)?.to_i64()?).ok()?;
    let degree = raw.len().checked_sub(1)?;
    if !(2..=MAX_EXPLICIT_DEGREE).contains(&degree) || root >= degree {
        return None;
    }
    let mut polynomial = raw
        .iter()
        .map(|&coefficient| elem_of(graph, coefficient, 1, x, index, memo))
        .collect::<Option<Vec<_>>>()?;
    let leading = polynomial.last()?.inv()?;
    for coefficient in &mut polynomial {
        *coefficient = coefficient.mul(&leading);
    }
    Some((root, polynomial))
}

/// Eisenstein at a geometric root of a common coefficient factor.
fn geometric_eisenstein(polynomial: &[Elem]) -> Option<bool> {
    let coefficients = polynomial
        .iter()
        .map(tower_rde::as_fraction)
        .collect::<Option<Vec<Frac>>>()?;
    let (constant, _) = coefficients.split_first()?;
    let common = coefficients
        .iter()
        .try_fold(vec![Q::one()], |common, part| {
            let next = rational_rde::lcm(&common, &part.den).ok()?;
            (next.len() <= 193).then_some(next)
        })?;
    let Some((simple, _)) = univariate::square_free(&constant.num)
        .into_iter()
        .find(|(_, m)| *m == 1)
    else {
        return Some(false);
    };
    let shared = coefficients
        .iter()
        .take(coefficients.len() - 1)
        .fold(simple, |p, f| univariate::gcd(&p, &f.num));
    let finite = rational::div_exact(&shared, &univariate::gcd(&shared, &common))?;
    Some(finite.len() > 1)
}

struct Lower<'a, 'g> {
    extension: &'a Extension<'a>,
    graph: &'g Graph,
    generator: &'a DefiningGenerator,
    sqrt: Option<OpId>,
    x: NodeId,
    index: &'a HashMap<NodeId, usize>,
    base_memo: HashMap<NodeId, Elem>,
    memo: HashMap<NodeId, Element>,
    inverse_bases: Vec<(NodeId, Element)>,
}

impl Lower<'_, '_> {
    fn read(
        &mut self,
        node: NodeId,
        depth: usize,
    ) -> Option<Element> {
        if let Some(value) = self.memo.get(&node) {
            return Some(value.clone());
        }
        if depth > 128 || self.memo.len() >= MAX_NODES {
            return None;
        }
        crate::cancellation::checkpoint().ok()?;
        let result = self.read_node(node, depth.checked_add(1)?)?;
        if !is_bounded(&result) {
            return None;
        }
        self.memo.insert(node, result.clone());
        Some(result)
    }

    fn read_node(
        &mut self,
        node: NodeId,
        depth: usize,
    ) -> Option<Element> {
        let extension = self.extension;
        if let DefiningGenerator::Explicit { aliases, .. } = self.generator
            && aliases.contains(&node)
        {
            return Some(extension.generator());
        }
        if let DefiningGenerator::Compositum(chart) = self.generator
            && let Some(value) = chart.aliases.get(&node)
        {
            if let Some((base, power)) = fractional_power(self.graph, node, self.sqrt)
                && power.is_negative()
            {
                let base_value = self.read(base, depth)?;
                self.remember_inverse_base(base, base_value);
            }
            return Some(value.clone());
        }
        if let Some((base, power)) = fractional_power(self.graph, node, self.sqrt) {
            let DefiningGenerator::Kummer { root, .. } = self.generator else {
                return None;
            };
            if !self.graph.same(base, root.base) {
                return None;
            }
            if power.is_negative() {
                // A reciprocal fractional power already requires its base
                // to be nonzero on the branch.
                let base_value = self.read(base, depth)?;
                self.remember_inverse_base(base, base_value);
            }
            let power = power * Q::from_integer(root.order.into());
            if !power.is_integer() {
                return None;
            }
            return bounded_power(
                extension,
                &extension.generator(),
                power.to_integer().to_i64()?,
            );
        }
        let children = self.graph.children(node).to_vec();
        let op = self.graph.op(node);
        if self
            .graph
            .ops()
            .lookup(super::super::super::poly_eval::NAME)
            == Some(op)
        {
            let (&argument, coefficients) = children.split_first()?;
            let at = self.read(argument, depth)?;
            return coefficients
                .iter()
                .rev()
                .try_fold(Element::default(), |sum, &coefficient| {
                    Some(extension.add(&extension.mul(&sum, &at)?, &self.read(coefficient, depth)?))
                });
        }
        match (op, children.as_slice()) {
            | (core::ADD, _) => {
                children.iter().try_fold(Element::default(), |acc, &child| {
                    Some(extension.add(&acc, &self.read(child, depth)?))
                })
            },
            | (core::MUL, _) => {
                children
                    .iter()
                    .try_fold(extension.scalar(Elem::one()), |acc, &child| {
                        extension.mul(&acc, &self.read(child, depth)?)
                    })
            },
            | (core::POW, &[base, exponent]) if !self.index.contains_key(&node) => {
                let exponent = self.graph.number_of(exponent)?.to_i64()?;
                let argument = self.read(base, depth)?;
                let result = bounded_power(extension, &argument, exponent)?;
                if exponent < 0 && self.graph.number_of(base).is_none() {
                    self.remember_inverse_base(base, argument);
                }
                Some(result)
            },
            | _ => {
                let coefficient = elem_of(
                    self.graph,
                    node,
                    extension.tower.depth(),
                    self.x,
                    self.index,
                    &mut self.base_memo,
                )?;
                Some(extension.scalar(coefficient))
            },
        }
    }

    fn remember_inverse_base(
        &mut self,
        node: NodeId,
        element: Element,
    ) {
        if self
            .inverse_bases
            .iter()
            .all(|(existing, _)| *existing != node)
        {
            self.inverse_bases.push((node, element));
        }
    }
}

fn bounded_power(
    extension: &Extension<'_>,
    element: &Element,
    exponent: i64,
) -> Option<Element> {
    if exponent.unsigned_abs() > MAX_POWER {
        return None;
    }
    extension.power(element, exponent)
}

pub(super) fn is_bounded(element: &Element) -> bool {
    let mut budget = MAX_TOWER_COEFFICIENTS;
    let mut remaining = element.0.iter().collect::<Vec<_>>();
    while let Some(coefficient) = remaining.pop() {
        let Some(next) = budget.checked_sub(1) else {
            return false;
        };
        budget = next;
        if let Some((numerator, denominator)) = coefficient.parts() {
            remaining.extend(numerator);
            remaining.extend(denominator);
        }
    }
    true
}

/// A formal inverse can create a norm denominator vanishing on another
/// conjugate branch. Only emit polynomial coefficients, or clear their
/// denominators by retaining inverse bases from the original expression.
fn restore_denominator(
    extension: &Extension<'_>,
    mut numerator: Element,
    original: &[(NodeId, Element)],
    coordinates: impl Fn(&Element) -> Option<Element>,
) -> Option<(Element, Vec<NodeId>, i64)> {
    if let Some(value) = coordinates(&numerator) {
        return Some((value, Vec::new(), 0));
    }
    if original.is_empty() {
        return None;
    }
    if original.len() > 1 {
        for (node, factor) in original {
            crate::cancellation::checkpoint().ok()?;
            if let Some(candidate) = extension.mul(&numerator, factor)
                && is_bounded(&candidate)
                && let Some(value) = coordinates(&candidate)
            {
                return Some((value, vec![*node], 1));
            }
        }
    }
    let denominator = original
        .iter()
        .try_fold(extension.scalar(Elem::one()), |acc, (_, factor)| {
            extension.mul(&acc, factor)
        })?;
    for power in 1..=MAX_DENOMINATOR_POWER {
        crate::cancellation::checkpoint().ok()?;
        numerator = extension.mul(&numerator, &denominator)?;
        if !is_bounded(&numerator) {
            return None;
        }
        if let Some(value) = coordinates(&numerator) {
            let factors = original.iter().map(|(node, _)| *node).collect();
            return Some((value, factors, power));
        }
    }
    None
}

fn is_polynomial(element: &Element) -> bool {
    let mut remaining = element.0.iter().collect::<Vec<_>>();
    while let Some(coefficient) = remaining.pop() {
        if let Some((num, den)) = coefficient.parts() {
            if !matches!(den, [unit] if unit.is_one()) {
                return false;
            }
            remaining.extend(num);
        }
    }
    true
}
