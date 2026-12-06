//! An exact partition for finite mixtures of scalar Borel measures.

use std::collections::BTreeMap;
use std::collections::BTreeSet;

use num_traits::One;
use num_traits::Signed;
use num_traits::ToPrimitive;
use num_traits::Zero;

use super::super::AnalyticExpr;
use super::super::AnalyticPredicate;
use super::super::BoxEndpoint;
use super::super::Decision;
use super::super::MeasureContract;
use super::super::MeasureRegion;
use super::super::Predicate;
use super::super::Regularity;
use super::super::RegularityDecision;
use super::super::Relation;
use super::super::convergence::total_affine;
use super::BoxAxis;
use super::Context;
use super::DisintegrationUnknown as Missing;
use super::FiniteJointMeasure;
use super::MeasureExpr;
use super::ObservationCell;
use super::Rational;
use super::exact;

const MAX_FIBERS: usize = 64;
const MAX_BREAKS: usize = 256;
const MAX_ATOMS: usize = 1024;
const MAX_SYNTAX: usize = 4096;
const MAX_DEPTH: usize = 48;

pub(super) struct Table {
    pub(super) labels: Vec<Rational>,
    pub(super) cells: Vec<ObservationCell>,
    pub(super) coefficients: Vec<Vec<Rational>>,
}

struct Fiber {
    label: Rational,
    base: Base,
    constraints: Vec<Guard>,
    weight: Rational,
}

enum Base {
    Lebesgue,
    Atomic(BTreeMap<Rational, Rational>),
}

enum Guard {
    Constant(bool),
    Comparison {
        slope: Rational,
        offset: Rational,
        relation: Relation,
    },
    And(Vec<Self>),
    Or(Vec<Self>),
    Not(Box<Self>),
}

struct Domain<'a> {
    lower: &'a Rational,
    upper: &'a Rational,
    include_lower: bool,
    include_upper: bool,
}

struct Build<'a> {
    context: &'a Context,
    ambient: &'a BoxAxis,
    domain: Domain<'a>,
    cuts: BTreeSet<Rational>,
    syntax: usize,
    atoms: usize,
}

impl Table {
    pub(super) fn derive(
        context: &Context,
        source: &FiniteJointMeasure,
    ) -> Result<Self, Missing> {
        if source.fibers.is_empty() {
            return Err(Missing::UnsupportedDomain);
        }
        if source.fibers.len() > MAX_FIBERS {
            return Err(Missing::Budget);
        }
        let domain = Domain::new(&source.observation)?;
        let mut build = Build {
            cuts: BTreeSet::from([domain.lower.clone(), domain.upper.clone()]),
            context,
            ambient: &source.observation,
            domain,
            syntax: MAX_SYNTAX,
            atoms: MAX_ATOMS,
        };
        let fibers: Vec<_> = source
            .fibers
            .iter()
            .map(|fiber| build.fiber(&fiber.label, &fiber.measure))
            .collect::<Result<_, _>>()?;
        let labels: Vec<_> = fibers
            .iter()
            .map(|fiber| fiber.label.clone())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        let cells = build.domain.partition(&build.cuts);
        let mut coefficients = vec![vec![Rational::zero(); cells.len()]; labels.len()];
        for fiber in &fibers {
            let index = labels
                .binary_search(&fiber.label)
                .map_err(|_| Missing::IncompatibleFiber)?;
            for (slot, cell) in coefficients[index].iter_mut().zip(&cells) {
                *slot += fiber.coefficient(cell);
            }
        }
        Ok(Self {
            labels,
            cells,
            coefficients,
        })
    }
}

impl Domain<'_> {
    fn new(axis: &BoxAxis) -> Result<Domain<'_>, Missing> {
        fn endpoint(value: Option<&BoxEndpoint>) -> Result<(&Rational, bool), Missing> {
            let (form, closed) = match value {
                | Some(BoxEndpoint::Open(form)) => (form, false),
                | Some(BoxEndpoint::Closed(form)) => (form, true),
                | None => return Err(Missing::UnsupportedDomain),
            };
            let coordinate = form.constant_value().ok_or(Missing::UnsupportedDomain)?;
            if !exact(coordinate) {
                return Err(Missing::InvalidRational);
            }
            Ok((coordinate, closed))
        }
        let (lower, include_lower) = endpoint(axis.lower.as_ref())?;
        let (upper, include_upper) = endpoint(axis.upper.as_ref())?;
        if lower > upper {
            return Err(Missing::UnsupportedDomain);
        }
        Ok(Domain {
            lower,
            upper,
            include_lower,
            include_upper,
        })
    }

    fn includes(
        &self,
        point: &Rational,
    ) -> bool {
        (self.lower < point || self.include_lower && self.lower == point)
            && (point < self.upper || self.include_upper && point == self.upper)
    }

    fn partition(
        &self,
        cuts: &BTreeSet<Rational>,
    ) -> Vec<ObservationCell> {
        let mut cells = Vec::new();
        let mut previous: Option<&Rational> = None;
        for cut in cuts {
            if let Some(lower) = previous {
                cells.push(ObservationCell::Interval {
                    lower: lower.clone(),
                    upper: cut.clone(),
                });
            }
            if self.includes(cut) {
                cells.push(ObservationCell::Point(cut.clone()));
            }
            previous = Some(cut);
        }
        cells
    }
}

impl Build<'_> {
    fn cut(
        &mut self,
        location: Rational,
    ) -> Result<(), Missing> {
        if self.domain.lower <= &location && &location <= self.domain.upper {
            self.cuts.insert(location);
            if self.cuts.len() > MAX_BREAKS {
                return Err(Missing::Budget);
            }
        }
        Ok(())
    }

    fn fiber(
        &mut self,
        label: &Rational,
        mut source: &MeasureExpr,
    ) -> Result<Fiber, Missing> {
        if !exact(label) {
            return Err(Missing::InvalidRational);
        }
        let mut constraints = Vec::new();
        let mut weight = Rational::one();
        let mut depth = MAX_DEPTH;
        let base = loop {
            self.syntax = self.syntax.checked_sub(1).ok_or(Missing::Budget)?;
            depth = depth.checked_sub(1).ok_or(Missing::Budget)?;
            match source {
                | MeasureExpr::Restrict { base, region } => {
                    constraints.push(self.guard(region, depth)?);
                    source = base;
                },
                | MeasureExpr::Weighted { base, density } => {
                    let (constant, slope) = self.affine(density)?;
                    if !slope.is_zero() {
                        return Err(Missing::UnsupportedPartition);
                    }
                    if constant.is_negative() {
                        return Err(Missing::NegativeMass);
                    }
                    weight *= constant;
                    source = base;
                },
                | MeasureExpr::Lebesgue => break Base::Lebesgue,
                | MeasureExpr::CountingIntegers => break Base::Atomic(self.integers()?),
                | MeasureExpr::FiniteAtomic(atoms) => {
                    self.atoms = self.atoms.checked_sub(atoms.len()).ok_or(Missing::Budget)?;
                    let mut weighted = BTreeMap::<Rational, Rational>::new();
                    for atom in atoms {
                        if !exact(&atom.point) || !exact(&atom.weight) {
                            return Err(Missing::InvalidRational);
                        }
                        if atom.weight.is_negative() {
                            return Err(Missing::NegativeMass);
                        }
                        if self.domain.includes(&atom.point) && !atom.weight.is_zero() {
                            self.cut(atom.point.clone())?;
                            *weighted.entry(atom.point.clone()).or_default() += &atom.weight;
                        }
                    }
                    break Base::Atomic(weighted);
                },
                | MeasureExpr::Product(items) => {
                    let [base] = items.as_slice() else {
                        return Err(Missing::IncompatibleFiber);
                    };
                    source = base;
                },
                | MeasureExpr::Declared(identity) => {
                    let premise = Predicate::Analytic(AnalyticPredicate::Measure(
                        MeasureContract::SigmaFiniteBorel(identity.clone()),
                    ));
                    if matches!(self.context.decide_predicate(&premise), Decision::Proven(_)) {
                        return Err(Missing::UnsupportedReference(identity.clone()));
                    }
                    return Err(Missing::SigmaFinite(identity.clone()));
                },
            }
        };
        Ok(Fiber {
            label: label.clone(),
            base,
            constraints,
            weight,
        })
    }

    fn integers(&mut self) -> Result<BTreeMap<Rational, Rational>, Missing> {
        let mut first = self.domain.lower.ceil().to_integer();
        let mut last = self.domain.upper.floor().to_integer();
        if !self.domain.include_lower && self.domain.lower.is_integer() {
            first += 1;
        }
        if !self.domain.include_upper && self.domain.upper.is_integer() {
            last -= 1;
        }
        if first > last {
            return Ok(BTreeMap::new());
        }
        let count = (&last - &first + 1u32).to_usize().ok_or(Missing::Budget)?;
        self.atoms = self.atoms.checked_sub(count).ok_or(Missing::Budget)?;
        let mut atoms = BTreeMap::new();
        for i in 0..count {
            let location = Rational::from_integer(&first + i);
            self.cut(location.clone())?;
            atoms.insert(location, Rational::one());
        }
        Ok(atoms)
    }

    fn affine(
        &mut self,
        source: &AnalyticExpr,
    ) -> Result<(Rational, Rational), Missing> {
        validate_syntax(source, 1, &mut self.syntax)?;
        if let Some((constant, slope)) = total_affine(source, 1)
            && let [slope] = slope.as_slice()
        {
            return Ok((constant, slope.clone()));
        }
        match self.context.decide_regularity(
            std::sync::Arc::new(source.clone()),
            std::slice::from_ref(self.ambient),
            Regularity::Measurable,
        ) {
            | RegularityDecision::Proven(_) => Err(Missing::UnsupportedPartition),
            | RegularityDecision::Missing(_) => Err(Missing::FiberMeasurability),
        }
    }

    fn guard(
        &mut self,
        region: &MeasureRegion,
        depth: usize,
    ) -> Result<Guard, Missing> {
        self.syntax = self.syntax.checked_sub(1).ok_or(Missing::Budget)?;
        let depth = depth.checked_sub(1).ok_or(Missing::Budget)?;
        Ok(match region {
            | MeasureRegion::All => Guard::Constant(true),
            | MeasureRegion::Empty => Guard::Constant(false),
            | MeasureRegion::Not(inner) => Guard::Not(Box::new(self.guard(inner, depth)?)),
            | MeasureRegion::And(items) | MeasureRegion::Or(items) => {
                let items = items
                    .iter()
                    .map(|child| self.guard(child, depth))
                    .collect::<Result<_, _>>()?;
                if matches!(region, MeasureRegion::And(_)) {
                    Guard::And(items)
                } else {
                    Guard::Or(items)
                }
            },
            | MeasureRegion::Comparison {
                left,
                relation,
                right,
            } => {
                let (left_offset, left_slope) = self.affine(left)?;
                let (right_offset, right_slope) = self.affine(right)?;
                let slope = left_slope - right_slope;
                let offset = left_offset - right_offset;
                if !slope.is_zero() {
                    self.cut(-&offset / &slope)?;
                }
                Guard::Comparison {
                    slope,
                    offset,
                    relation: *relation,
                }
            },
        })
    }
}

impl Fiber {
    fn coefficient(
        &self,
        cell: &ObservationCell,
    ) -> Rational {
        let point = cell.representative();
        if !self.constraints.iter().all(|guard| guard.at(&point)) {
            return Rational::zero();
        }
        match (&self.base, cell) {
            | (Base::Lebesgue, ObservationCell::Interval { .. }) => self.weight.clone(),
            | (Base::Atomic(atoms), ObservationCell::Point(point)) => {
                atoms
                    .get(point)
                    .map_or_else(Rational::zero, |weight| &self.weight * weight)
            },
            | _ => Rational::zero(),
        }
    }
}

impl Guard {
    fn at(
        &self,
        point: &Rational,
    ) -> bool {
        match self {
            | Self::Constant(value) => *value,
            | Self::Not(child) => !child.at(point),
            | Self::And(items) => items.iter().all(|item| item.at(point)),
            | Self::Or(items) => items.iter().any(|item| item.at(point)),
            | Self::Comparison {
                slope,
                offset,
                relation,
            } => {
                let difference = slope * point + offset;
                match relation {
                    | Relation::Eq => difference.is_zero(),
                    | Relation::Ne => !difference.is_zero(),
                    | Relation::Lt => difference.is_negative(),
                    | Relation::Le => !difference.is_positive(),
                    | Relation::Gt => difference.is_positive(),
                    | Relation::Ge => !difference.is_negative(),
                }
            },
        }
    }
}

/// Coordinates are lexical slots. Check source syntax before any operation
/// on rationals, including expressions that a zero mass would eliminate.
pub(super) fn validate_syntax(
    expression: &AnalyticExpr,
    coordinates: usize,
    fuel: &mut usize,
) -> Result<(), Missing> {
    use super::super::AnalyticOperator as Op;
    let mut pending = vec![(expression, 0usize)];
    while let Some((term, depth)) = pending.pop() {
        *fuel = fuel.checked_sub(1).ok_or(Missing::Budget)?;
        if depth >= MAX_DEPTH {
            return Err(Missing::Budget);
        }
        match term {
            | AnalyticExpr::Rational(value) if !exact(value) => {
                return Err(Missing::InvalidRational);
            },
            | AnalyticExpr::Coordinate(slot) if *slot >= coordinates => {
                return Err(Missing::IncompatibleFiber);
            },
            | AnalyticExpr::Primitive(operation, arguments) => {
                let arity = match operation {
                    | Op::Add | Op::Multiply => None,
                    | Op::Subtract | Op::Divide => Some(2),
                    | _ => Some(1),
                };
                if arity.is_some_and(|expected| arguments.len() != expected) {
                    return Err(Missing::IncompatibleFiber);
                }
                pending.extend(arguments.iter().map(|child| (child.as_ref(), depth + 1)));
            },
            | AnalyticExpr::BinaryFunction(_, arguments) => {
                pending.extend(arguments.iter().map(|child| (child.as_ref(), depth + 1)));
            },
            | _ => {},
        }
    }
    Ok(())
}
