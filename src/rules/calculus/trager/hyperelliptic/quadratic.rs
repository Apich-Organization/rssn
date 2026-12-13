//! Two independent residue directions in a real quadratic number field.
//!
//! At every closed base fiber require a rational midpoint for the two
//! residues and a rational squared separation. A single square class for
//! the nonrational separations defines C=Q(c), c²=d>0. Separate the residues
//! into their Q and Q*c coordinates. Each corresponding divisor must be
//! torsion, and the witness must satisfy the exact residual differential
//! after both logarithmic contributions have been subtracted.

use super::super::field::Element;
use super::super::logarithms::Logarithm;
use super::super::riemann_roch::Number;
use super::super::riemann_roch::NumberField;
use super::super::riemann_roch::NumberFieldArgument;
use super::super::riemann_roch::NumberFieldPrincipal;
use super::BigInt;
use super::BigUint;
use super::Budget;
use super::Divisor;
use super::DivisorDecision;
use super::Extension;
use super::FiberOrders;
use super::FiniteFiber;
use super::Frac;
use super::HyperellipticModel;
use super::LogSearch;
use super::Nonprincipal;
use super::One;
use super::Q;
use super::QPoly;
use super::RadicalBasis;
use super::Reduced;
use super::TorsionBound;
use super::Zero;
use super::at_finite;
use super::at_infinity;
use super::jacobian;
use super::poly;
use super::rational;
use super::rational_value;
use super::render_logand;
use super::residue_unit;
use super::riemann_roch;
use super::solve_divisor;
use super::support_factors;

#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super) struct Obstruction {
    square: Q,
    bound: TorsionBound,
    zero_space: NumberFieldPrincipal,
}

struct Pair {
    midpoint: Q,
    axis: Option<Axis>,
}

struct Axis {
    /// If residues are a±sqrt(variance), `odd_inverse`*sqrt(variance)
    /// is the corresponding positive branch root in the closed fiber.
    variance: Q,
    odd_inverse: QPoly,
}

impl Pair {
    fn new(
        even: &[Q],
        odd: &[Q],
        h: &[Q],
        p: &[Q],
    ) -> Option<Self> {
        let midpoint = rational_value(even)?;
        if odd.iter().all(Zero::is_zero) {
            return Some(Self::uniform(midpoint));
        }
        let variance = rational_value(&rational::rem(&poly::mul(h, &poly::mul(odd, odd)), p)?)?;
        if variance <= Q::zero() {
            return None;
        }
        let odd_inverse = rational::inverse_mod(odd, p)?;
        Some(Self {
            midpoint,
            axis: Some(Axis {
                variance,
                odd_inverse,
            }),
        })
    }

    const fn uniform(midpoint: Q) -> Self {
        Self { midpoint, axis: None }
    }

    fn directions(
        self,
        square: &Q,
    ) -> Option<(Direction, Direction)> {
        let zero = Direction::Uniform(Q::zero());
        let Some(Axis {
            variance,
            odd_inverse,
        }) = self.axis
        else {
            return Some((Direction::Uniform(self.midpoint), zero));
        };
        if let Some(distance) = rational::rational_sqrt(&variance) {
            let root = rational::scale(&odd_inverse, &distance);
            return Some((
                Direction::Split {
                    root,
                    positive: &self.midpoint + &distance,
                    negative: self.midpoint - distance,
                },
                zero,
            ));
        }
        let distance = rational::rational_sqrt(&(variance / square))?;
        let root = rational::scale(&odd_inverse, &distance);
        Some((
            Direction::Uniform(self.midpoint),
            Direction::Split {
                root,
                positive: distance.clone(),
                negative: -distance,
            },
        ))
    }
}

/// For the irrational direction a stored root polynomial is multiplied
/// by c when the divisor is lifted into its constant field.
enum Direction {
    Uniform(Q),
    Split {
        root: QPoly,
        positive: Q,
        negative: Q,
    },
}

impl Direction {
    fn values(&self) -> impl Iterator<Item = &Q> + Clone {
        match self {
            | Self::Uniform(r) => [Some(r), None],
            | Self::Split {
                positive, negative, ..
            } => [Some(positive), Some(negative)],
        }
        .into_iter()
        .flatten()
    }

    fn into_orders<C>(
        self,
        unit: &Q,
        root: impl FnOnce(QPoly) -> Option<Vec<C>>,
    ) -> Option<FiberOrders<C>> {
        let integer = |residue: Q| {
            let value = residue / unit;
            value.is_integer().then(|| value.to_integer())
        };
        match self {
            | Self::Uniform(r) => Some(FiberOrders::Uniform(integer(r)?)),
            | Self::Split {
                root: p,
                positive,
                negative,
            } => {
                Some(FiberOrders::Split {
                    root: root(p)?,
                    positive: integer(positive)?,
                    negative: integer(negative)?,
                })
            },
        }
    }
}

struct Directions {
    finite: Vec<(QPoly, Direction)>,
    infinity: Direction,
}

impl Directions {
    fn unit(&self) -> Q {
        residue_unit(
            self.finite
                .iter()
                .map(|(_, r)| r)
                .chain(std::iter::once(&self.infinity))
                .flat_map(Direction::values),
        )
    }

    fn into_divisor<C>(
        self,
        unit: &Q,
        polynomial: impl Fn(QPoly) -> Option<Vec<C>>,
        root: impl Fn(QPoly) -> Option<Vec<C>>,
    ) -> Option<Divisor<C>> {
        let finite = self
            .finite
            .into_iter()
            .filter(|(_, r)| r.values().any(|value| !value.is_zero()))
            .map(|(p, r)| {
                Some(FiniteFiber {
                    polynomial: polynomial(p)?,
                    orders: r.into_orders(unit, &root)?,
                })
            })
            .collect::<Option<Vec<_>>>()?;
        let infinity = self.infinity.into_orders(unit, &root)?;
        Some(Divisor { finite, infinity })
    }
}

/// At finite places work in the normalized affine basis 1,Y. At infinity
/// the residue coefficient is read even if the form has higher poles.
fn extract(
    h: &[Q],
    coefficients: &[Frac],
) -> Option<(Q, Directions, Directions)> {
    if coefficients.len() > 2 {
        return None;
    }
    let zero = Frac::zero();
    let even = coefficients.first().unwrap_or(&zero);
    let odd = coefficients.get(1).unwrap_or(&zero);
    let mut finite = Vec::new();
    for p in support_factors(even, odd)? {
        crate::cancellation::checkpoint().ok()?;
        let a = at_finite(even, &p)?;
        let h_mod_p = rational::rem(h, &p)?;
        let pair = if h_mod_p.is_empty() {
            Pair::uniform(rational_value(&a)? * Q::from_integer(2.into()))
        } else {
            Pair::new(&a, &at_finite(odd, &p)?, &h_mod_p, &p)?
        };
        finite.push((p, pair));
    }
    let degree = h.len().checked_sub(1)?;
    let a = -at_infinity(even, 1, None)?;
    let infinity = if degree % 2 == 1 {
        Pair::uniform(a * Q::from_integer(2.into()))
    } else {
        let h_reverse = h.iter().rev().cloned().collect::<QPoly>();
        let b = -at_infinity(odd, degree / 2 + 1, Some(&h_reverse))?;
        Pair::new(&[a], &[b], h_reverse.get(..1)?, &[Q::zero(), Q::one()])?
    };
    let square = finite
        .iter()
        .map(|(_, r)| r)
        .chain(std::iter::once(&infinity))
        .filter_map(|r| r.axis.as_ref())
        .map(|axis| &axis.variance)
        .find(|variance| rational::rational_sqrt(variance).is_none())?
        .clone();
    let mut rational = Vec::new();
    let mut irrational = Vec::new();
    for (p, pair) in finite {
        let (a, b) = pair.directions(&square)?;
        rational.push((p.clone(), a));
        irrational.push((p, b));
    }
    let (a, b) = infinity.directions(&square)?;
    Some((
        square,
        Directions {
            finite: rational,
            infinity: a,
        },
        Directions {
            finite: irrational,
            infinity: b,
        },
    ))
}

pub(in super::super) fn find_logarithm(
    extension: &Extension,
    basis: &RadicalBasis,
    reduced: &Reduced,
    budget: Budget,
) -> Option<LogSearch> {
    let [_, denominator] = basis.divisors() else {
        return None;
    };
    let h = rational::div_exact(basis.radicand(), &poly::mul(denominator, denominator))?;
    if h.len() < 4
        || poly::gcd(&h, &poly::derivative(&h)).len() != 1
        || !basis.geometrically_irreducible()
    {
        return None;
    }
    let (square, rational, irrational) = extract(&h, &reduced.coefficients)?;
    let mut logarithms = Vec::new();
    let unit = rational.unit();
    if !unit.is_zero() {
        let divisor = rational.into_divisor(&unit, Some, Some)?;
        let check = |m: &BigUint| riemann_roch::principal_function(&h, &divisor, m, budget).ok();
        let model = HyperellipticModel::rational(&h).ok()?;
        let proven =
            || TorsionBound::over_rationals(&model, &mut jacobian::Budget::new(65_536)).ok();
        match solve_divisor(check, proven)? {
            | DivisorDecision::Principal(order, logand) => {
                let LogSearch::Found(weight, argument) =
                    render_logand(extension, denominator, unit, order, &logand)?
                else {
                    return None;
                };
                logarithms.push(Logarithm::Rational(weight, argument));
            },
            | DivisorDecision::Obstruction(bound, zero_space) => {
                let budget_ok = bound
                    .check(&model, &mut jacobian::Budget::new(65_536))
                    .ok()?;
                if !budget_ok
                    || !zero_space
                        .check(&h, &divisor, bound.multiplier(), budget)
                        .ok()?
                {
                    return None;
                }
                return Some(LogSearch::NonprincipalHyperelliptic(Box::new(
                    Nonprincipal {
                        bound: *bound,
                        zero_space,
                    },
                )));
            },
        }
    }
    // Monic integral presentation: theta=b*c, theta²=a*b for d=a/b.
    let denominator_of_square = Q::from_integer(square.denom().clone());
    let integer_square = square.numer() * square.denom();
    let field = NumberField::new(vec![-integer_square, BigInt::zero(), BigInt::one()]).ok()?;
    let lift = |p: QPoly| {
        p.iter()
            .map(|coefficient| field.constant(std::slice::from_ref(coefficient)).ok())
            .collect::<Option<Vec<_>>>()
    };
    let lift_root = |p: QPoly| {
        p.into_iter()
            .map(|coefficient| {
                field
                    .constant(&[Q::zero(), coefficient / &denominator_of_square])
                    .ok()
            })
            .collect::<Option<Vec<_>>>()
    };
    let h_number = lift(h)?;
    let unit = irrational.unit();
    if unit.is_zero() {
        return None;
    }
    let divisor = irrational.into_divisor(&unit, lift, lift_root)?;
    let check = |m: &BigUint| {
        riemann_roch::number_field_principal_function(&field, &h_number, &divisor, m, budget).ok()
    };
    let model = number_model(&field, &h_number)?;
    let proven =
        || TorsionBound::over_quadratic_constants(&model, &mut jacobian::Budget::new(65_536)).ok();
    match solve_divisor(check, proven)? {
        | DivisorDecision::Principal(order, logand) => {
            let [even, odd] = convert_argument(
                extension,
                denominator,
                &denominator_of_square,
                logand.argument(),
            )?;
            let weight = unit / Q::from_integer(BigInt::from(order));
            logarithms.push(Logarithm::Quadratic {
                square,
                weight,
                argument: [even, odd],
            });
            Some(LogSearch::NumberFieldFound(logarithms))
        },
        | DivisorDecision::Obstruction(bound, zero_space) => {
            let budget_ok = bound
                .check(&model, &mut jacobian::Budget::new(65_536))
                .ok()?;
            if !budget_ok
                || !zero_space
                    .check(&field, &h_number, &divisor, bound.multiplier(), budget)
                    .ok()?
            {
                return None;
            }
            Some(LogSearch::QuadraticNonprincipal(Box::new(Obstruction {
                square,
                bound: *bound,
                zero_space,
            })))
        },
    }
}

fn number_model(
    field: &NumberField,
    h: &[Number],
) -> Option<HyperellipticModel> {
    let mut work = jacobian::Budget::new(65_536);
    let coefficients = h.iter().map(|value| value.coordinates().to_vec()).collect();
    HyperellipticModel::number_field(field.generator().to_vec(), coefficients, &mut work).ok()
}

fn convert_argument(
    extension: &Extension,
    denominator: &[Q],
    denominator_of_square: &Q,
    argument: &NumberFieldArgument,
) -> Option<[Element; 2]> {
    // All finite base polynomials defining this spectrum descend to Q,
    // so the monic common denominator cannot contain theta.
    let common = argument
        .denominator
        .iter()
        .map(|number| rational_value(number.coordinates()))
        .collect::<Option<QPoly>>()?;
    let convert = |index, scale: &Q| {
        let coefficients = argument
            .numerator
            .iter()
            .enumerate()
            .map(|(power, polynomial)| {
                let numerator = polynomial
                    .iter()
                    .map(|term| {
                        term.coordinates()
                            .get(index)
                            .map_or_else(Q::zero, |value| value * scale)
                    })
                    .collect::<QPoly>();
                let result = Frac::new(&numerator, &common)?;
                if power == 0 {
                    Some(result)
                } else {
                    result.div(&Frac::polynomial(denominator))
                }
            })
            .collect::<Option<Vec<_>>>()?;
        extension.element(coefficients)
    };
    Some([convert(0, &Q::one())?, convert(1, denominator_of_square)?])
}
