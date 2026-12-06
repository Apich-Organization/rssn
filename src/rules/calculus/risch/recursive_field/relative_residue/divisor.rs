//! Relative principal divisors on a tame simple radical over a primitive
//! or exponential parameter. A finite normal divisor determines its
//! compensation at the unique infinity. In the exponential case the
//! additional special point over t=0 differs from infinity by torsion.

use num_bigint::BigInt;
use num_bigint::BigUint;
use num_integer::Integer as _;
use num_traits::ToPrimitive as _;

use super::super::Layer;
use super::super::Monomial;
use super::super::admission::Admission;
use super::super::arithmetic::fraction_coordinates;
use super::super::specialization::Place;
use super::super::specialization::Specialization;
use super::Cover;
use super::Exact;
use super::Field;
use super::FieldError;
use super::Polynomial;
use super::Q;
use super::ResidueAlgebra;
use super::Value;
use super::checkpoint;
use super::finite_unit;
use super::normal;
use super::poly;
use crate::rules::calculus::risch::elem::Coeff;
use crate::rules::calculus::risch::solve;
use crate::rules::calculus::trager;
use crate::rules::poly::univariate;

pub(in super::super) mod multi;
mod rr;

#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super) struct PrincipalObstruction {
    first: GoodPlace,
    second: GoodPlace,
    multiple: BigUint,
    pivot_rows: Vec<usize>,
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct GoodPlace {
    place: Place,
    order: trager::RelativeKummerOrder,
}

pub(in super::super) enum ResultKind {
    Principal {
        logarithm: Value,
        argument: Value,
        remainder: Value,
    },
    Obstruction(PrincipalObstruction),
}

pub(in super::super) fn analyze(source: &Value) -> Exact<Option<ResultKind>> {
    analyze_with_special_places(source, &[])
}

/// Analyzes `source` with additional explicit special-place divisor
/// constraints `D_special = sum n_P * P` (e.g., `t = 0` in hyperexponential
/// bases or `t^2 + 1 = 0` in tangent bases), using relative good-reduction
/// torsion bounds and relative Riemann-Roch `L(mD)`.
pub(in super::super) fn analyze_with_special_places(
    source: &Value,
    special_places: &[(Polynomial, i64)],
) -> Exact<Option<ResultKind>> {
    let Some(mut divisor) = Divisor::new(source)? else {
        return Ok(None);
    };
    if !special_places.is_empty() {
        divisor.add_special_places(special_places)?;
    }
    for multiplier in [1u64, 2, 3] {
        checkpoint()?;
        let proposed = BigUint::from(multiplier);
        if let Ok(Some(RiemannRoch::Principal(argument))) = rr::solve(&divisor, &proposed) {
            return Ok(Some(divisor.logarithm(source, argument, &proposed)?));
        }
    }
    let Some((first, second, multiple)) = divisor.bound()? else {
        return Ok(None);
    };
    match rr::solve(&divisor, &multiple)? {
        | Some(RiemannRoch::Principal(argument)) => {
            Ok(Some(divisor.logarithm(source, argument, &multiple)?))
        },
        | Some(RiemannRoch::Empty(pivot_rows)) => {
            Ok(Some(ResultKind::Obstruction(PrincipalObstruction {
                first,
                second,
                multiple,
                pivot_rows,
            })))
        },
        | None => Ok(None),
    }
}

impl PrincipalObstruction {
    pub(in super::super) fn check(
        &self,
        source: &Value,
    ) -> Exact<bool> {
        let Some(divisor) = Divisor::new(source)? else {
            return Ok(false);
        };
        if self.first.place.characteristic == self.second.place.characteristic
            || trager::relative_kummer_multiple(&self.first.order, &self.second.order)
                != self.multiple
            || !divisor.check_order(&self.first)?
            || !divisor.check_order(&self.second)?
        {
            return Ok(false);
        }
        rr::check_empty(&divisor, &self.multiple, &self.pivot_rows)
    }
}

struct Divisor<'a> {
    field: &'a Field,
    base: &'a Field,
    constant_coefficients: &'a Field,
    radicand: Polynomial,
    fibers: Vec<Fiber>,
    rank: usize,
    denominator: BigInt,
    infinity: i64,
}

struct Fiber {
    factor: Polynomial,
    algebra: ResidueAlgebra,
    orders: Vec<Order>,
}

struct Order {
    multiplicity: i64,
    projector: Vec<Polynomial>,
}

struct ResidueOrder {
    residue: Q,
    degree: i64,
    projector: Vec<Polynomial>,
}

enum RiemannRoch {
    Principal(Value),
    Empty(Vec<usize>),
}

impl<'a> Divisor<'a> {
    fn new(source: &'a Value) -> Exact<Option<Self>> {
        let Some(model) = Geometry::new(source)? else {
            return Ok(None);
        };
        let Geometry {
            field,
            base,
            constant_coefficients,
            radicand,
            rank,
            fibers: geometry,
        } = model;
        let mut fibers = Vec::new();
        let mut denominator = BigInt::from(1);
        for (factor, algebra) in geometry {
            let Some(orders) = rational_orders(&algebra)? else {
                return Ok(None);
            };
            for order in &orders {
                denominator = denominator.lcm(order.residue.denom());
            }
            fibers.push((factor, algebra, orders));
        }
        let mut infinity = 0i64;
        let mut output = Vec::new();
        for (factor, algebra, orders) in fibers {
            let mut placed = Vec::new();
            for order in orders {
                let m = (order.residue * &denominator)
                    .to_integer()
                    .to_i64()
                    .ok_or(FieldError::Arithmetic)?;
                infinity = infinity
                    .checked_sub(m.checked_mul(order.degree).ok_or(FieldError::Arithmetic)?)
                    .ok_or(FieldError::Arithmetic)?;
                placed.push(Order {
                    multiplicity: m,
                    projector: order.projector,
                });
            }
            output.push(Fiber {
                factor,
                algebra,
                orders: placed,
            });
        }
        if output.is_empty() {
            return Ok(None);
        }
        Ok(Some(Self {
            field,
            base,
            constant_coefficients,
            radicand,
            fibers: output,
            rank,
            denominator,
            infinity,
        }))
    }

    fn add_special_places(
        &mut self,
        special_places: &[(Polynomial, i64)],
    ) -> Exact<()> {
        for (factor, multiplicity) in special_places {
            if factor.len() < 2 || *multiplicity == 0 {
                continue;
            }
            if self.fibers.iter().any(|f| f.factor == *factor) {
                continue;
            }
            let degree = i64::try_from(factor.len() - 1).map_err(|_| FieldError::Arithmetic)?;
            let scaled_mult = multiplicity
                .checked_mul(self.denominator.to_i64().ok_or(FieldError::Arithmetic)?)
                .ok_or(FieldError::Arithmetic)?;
            self.infinity = self
                .infinity
                .checked_sub(
                    scaled_mult
                        .checked_mul(degree)
                        .ok_or(FieldError::Arithmetic)?,
                )
                .ok_or(FieldError::Arithmetic)?;
            // Build a single uniform-order fiber for this special place.
            let algebra = ResidueAlgebra::from_factor(self.field, factor)?;
            self.fibers.push(Fiber {
                factor: factor.clone(),
                algebra,
                orders: vec![Order {
                    multiplicity: scaled_mult,
                    projector: Vec::new(),
                }],
            });
        }
        Ok(())
    }

    fn logarithm(
        &self,
        source: &Value,
        argument: Value,
        multiple: &BigUint,
    ) -> Exact<ResultKind> {
        let denominator = &self.denominator * BigInt::from(multiple.clone());
        let logarithm = Value::from_q(&Q::new(1.into(), denominator));
        let removed = logarithm.product(&argument.differential()?.quotient(&argument)?)?;
        let remainder = source.difference(&removed)?;
        if removed.sum(&remainder)? != *source {
            return Err(FieldError::Arithmetic);
        }
        Ok(ResultKind::Principal {
            logarithm,
            argument,
            remainder,
        })
    }

    fn bound(&self) -> Exact<Option<(GoodPlace, GoodPlace, BigUint)>> {
        let mut first: Option<GoodPlace> = None;
        let mut assignments = 256usize;
        for characteristic in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31] {
            checkpoint()?;
            let mut field_work = 130_000u64;
            let proposed = Place::find(
                self.constant_coefficients,
                characteristic,
                &mut assignments,
                |place, mapping| {
                    let Some(order) = self.order(place, mapping, &mut field_work)? else {
                        return Ok(None);
                    };
                    Ok(Some(GoodPlace {
                        place: place.clone(),
                        order,
                    }))
                },
            )?;
            let Some(place) = proposed else {
                continue;
            };
            if let Some(first) = first {
                let multiple = trager::relative_kummer_multiple(&first.order, &place.order);
                return Ok(Some((first, place, multiple)));
            }
            first = Some(place);
        }
        Ok(None)
    }

    fn check_order(
        &self,
        proof: &GoodPlace,
    ) -> Exact<bool> {
        let Some(mapping) = proof.place.specialization(self.constant_coefficients)? else {
            return Ok(false);
        };
        Ok(self.order(&proof.place, &mapping, &mut 130_000)? == Some(proof.order.clone()))
    }

    fn order(
        &self,
        place: &Place,
        mapping: &Specialization,
        budget: &mut u64,
    ) -> Exact<Option<trager::RelativeKummerOrder>> {
        let reduce = |coefficients: &[Value]| {
            coefficients
                .iter()
                .map(|value| mapping.apply(value))
                .collect::<Exact<Option<Vec<_>>>>()
        };
        let Some(radicand) = reduce(&self.radicand)? else {
            return Ok(None);
        };
        let Some(fibers) = self
            .fibers
            .iter()
            .map(|fiber| reduce(&fiber.factor))
            .collect::<Exact<Option<Vec<_>>>>()?
        else {
            return Ok(None);
        };
        // The divisor strata extend over this place when their idempotent
        // coordinates are defined, the p blocks retain their degrees, and
        // the branch locus stays disjoint. The finite checker verifies
        // the last two conditions before counting the Jacobian.
        for coordinate in self
            .fibers
            .iter()
            .flat_map(|fiber| &fiber.orders)
            .flat_map(|order| &order.projector)
            .flatten()
        {
            if mapping.apply(coordinate)?.is_none() {
                return Ok(None);
            }
        }
        Ok(trager::relative_kummer_order(
            self.rank,
            place.characteristic,
            &radicand,
            &fibers,
            budget,
        ))
    }
}

struct Geometry<'a> {
    field: &'a Field,
    base: &'a Field,
    constant_coefficients: &'a Field,
    radicand: Polynomial,
    fibers: Vec<(Polynomial, ResidueAlgebra)>,
    rank: usize,
}

impl<'a> Geometry<'a> {
    fn new(source: &'a Value) -> Exact<Option<Self>> {
        let Some(cover) = Cover::new(source) else {
            return Ok(None);
        };
        let Some(radicand) = &cover.radicand else {
            return Ok(None);
        };
        let field = source.field().ok_or(FieldError::PresentationMismatch)?;
        let base = cover.base;
        let rank = cover.defining.len() - 1;
        let Layer::RationalFunction {
            base: constant_coefficients,
            kind,
            ..
        } = base.0.as_ref()
        else {
            return Ok(None);
        };
        if !matches!(
            kind,
            Monomial::Primitive | Monomial::Hyperexponential | Monomial::Tangent
        ) || Admission::prove(field)?.is_none()
        {
            return Ok(None);
        }
        let (radicand, den) = fraction_coordinates(radicand, base);
        if den != [Value::one()]
            || radicand.len() < 3
            || !(2..=16).contains(&rank)
            || rank.gcd(&(radicand.len() - 1)) != 1
            || normal::gcd(&radicand, &poly::formal_derivative(&radicand))?.len() != 1
            || *kind == Monomial::Hyperexponential && !radicand[0].is_zero()
        {
            return Ok(None);
        }
        // Every possible finite normal pole is covered by the collective
        // coefficient denominators. The ramified fibers are admitted
        // only if the residual is regular there. For an exponential the
        // single point at t=0 may contribute an arbitrary extra order.
        let mut fibers = Vec::new();
        for factor in cover.support()? {
            checkpoint()?;
            let p = base.fraction(factor.clone(), vec![Value::one()])?;
            if normal::gcd(&factor, &radicand)?.len() != 1 {
                // The square-free branch is totally ramified. A mode
                // of y-degree i with base order k is regular as a
                // differential here when n*k+i > -n.
                let n = i64::try_from(rank).map_err(|_| FieldError::Arithmetic)?;
                for (i, coefficient) in cover.coefficients.iter().enumerate() {
                    if coefficient.is_zero() {
                        continue;
                    }
                    let Some((order, _)) = super::local_unit(base, coefficient, &p, &factor)?
                    else {
                        return Ok(None);
                    };
                    let i = i64::try_from(i).map_err(|_| FieldError::Arithmetic)?;
                    if order
                        .checked_mul(n)
                        .and_then(|order| order.checked_add(i))
                        .is_none_or(|value| value <= -n)
                    {
                        return Ok(None);
                    }
                }
                continue;
            }
            for coefficient in &cover.coefficients {
                if finite_unit(base, &coefficient.product(&p)?, &factor)?.is_none() {
                    return Ok(None);
                }
            }
            let Some(algebra) = cover.residue(&factor)? else {
                continue;
            };
            fibers.push((factor, algebra));
        }
        if fibers.is_empty() {
            return Ok(None);
        }
        Ok(Some(Self {
            field,
            base,
            constant_coefficients,
            radicand,
            fibers,
            rank,
        }))
    }
}

fn rational_orders(algebra: &ResidueAlgebra) -> Exact<Option<Vec<ResidueOrder>>> {
    let mut characteristic = vec![Q::one()];
    algebra.characteristic_prefix(algebra.dimension(), |_, coefficient| {
        if let Some(rational) = coefficient.as_q() {
            characteristic.push(rational);
            Ok(true)
        } else {
            Ok(false)
        }
    })?;
    if characteristic.len() != algebra.dimension() + 1 {
        return Ok(None);
    }
    characteristic.reverse();
    let Some((_, factors)) = univariate::factor_checked(&characteristic) else {
        return Ok(None);
    };
    let mut roots = Vec::new();
    for (factor, order) in factors {
        let [constant, lead] = factor.as_slice() else {
            return Ok(None);
        };
        roots.push((Q::new(-constant, lead.clone()), i64::from(order)));
    }
    let mut orders = Vec::new();
    for (root, degree) in &roots {
        let mut projector = vec![Vec::new(); algebra.residue.len()];
        projector[0] = vec![Value::one()];
        for (other, _) in &roots {
            if root == other {
                continue;
            }
            let mut shift = algebra.residue.clone();
            shift[0] = poly::sub(&shift[0], &[Value::from_q(other)]);
            let inverse = Value::from_q(&(root - other).recip());
            for component in &mut shift {
                *component = poly::scale(component, &inverse);
            }
            projector = algebra.product(&projector, &shift)?;
        }
        if algebra.trace(&projector)? != Value::from_q(&Q::from_integer((*degree).into()))
            || algebra.product(&projector, &projector)? != projector
        {
            return Err(FieldError::Arithmetic);
        }
        orders.push(ResidueOrder {
            residue: root.clone(),
            degree: *degree,
            projector,
        });
    }
    Ok(Some(orders))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn integer(value: i64) -> Value {
        Value::from_q(&Q::from_integer(value.into()))
    }

    #[test]
    fn determines_a_relative_principal_function_over_a_varying_coefficient_field() {
        let x_field = Field::rationals().variable().unwrap();
        let x = x_field.generator().unwrap();
        let t_field = x_field.primitive(x.reciprocal().unwrap()).unwrap();
        let t = t_field.generator().unwrap();
        let h = t
            .power(3)
            .unwrap()
            .sum(&x.product(&t).unwrap())
            .unwrap()
            .sum(&integer(1))
            .unwrap();
        let root_field = t_field
            .algebraic(vec![h.neg(), Value::zero(), Value::one()])
            .unwrap();
        let y = root_field.generator().unwrap();
        let argument = y.difference(&Value::one()).unwrap();
        let source = argument
            .differential()
            .unwrap()
            .quotient(&argument)
            .unwrap();
        let result = analyze(&source).unwrap().unwrap();
        let ResultKind::Principal {
            logarithm,
            argument,
            remainder,
        } = result
        else {
            panic!("expected a principal divisor");
        };
        assert_eq!(logarithm, Value::one());
        assert!(remainder.is_zero());
        assert_eq!(
            argument
                .differential()
                .unwrap()
                .quotient(&argument)
                .unwrap(),
            source
        );
    }

    #[test]
    fn relative_divisor_good_reduction_certificates_bind_a_varying_curve() {
        let x_field = Field::rationals().variable().unwrap();
        let x = x_field.generator().unwrap();
        let t_field = x_field.primitive(x.reciprocal().unwrap()).unwrap();
        let t = t_field.generator().unwrap();
        let p = t.difference(&integer(3)).unwrap();
        let h = t
            .power(3)
            .unwrap()
            .sum(&x.product(&p).unwrap())
            .unwrap()
            .difference(&integer(2))
            .unwrap();
        let root_field = t_field
            .algebraic(vec![h.neg(), Value::zero(), Value::one()])
            .unwrap();
        let y = root_field.generator().unwrap();
        let source = integer(5)
            .product(&t.differential().unwrap())
            .unwrap()
            .quotient(&p.product(&y).unwrap())
            .unwrap();
        let divisor = Divisor::new(&source).unwrap().unwrap();
        let (first, second, multiple) = divisor.bound().unwrap().unwrap();
        assert_ne!(first.place.characteristic, second.place.characteristic);
        assert!(divisor.check_order(&first).unwrap());
        assert!(divisor.check_order(&second).unwrap());
        let result = rr::solve(&divisor, &multiple).unwrap().unwrap();
        let RiemannRoch::Empty(pivot_rows) = result else {
            panic!("expected a nonprincipal divisor");
        };
        let proof = PrincipalObstruction {
            first,
            second,
            multiple,
            pivot_rows,
        };
        assert!(proof.check(&source).unwrap());
        let alternate = t.differential().unwrap().quotient(&p).unwrap();
        assert!(!proof.check(&alternate).unwrap());
    }
    #[test]
    fn exponential_special_fibers_are_torsion_related_in_a_cubic_cover() {
        let x_field = Field::rationals().variable().unwrap();
        let x = x_field.generator().unwrap();
        let t_field = x_field
            .hyperexponential(integer(2).product(&x).unwrap())
            .unwrap();
        let t = t_field.generator().unwrap();
        let h = t
            .product(&t.sum(&x).unwrap())
            .unwrap()
            .quotient(&x.sum(&Value::one()).unwrap())
            .unwrap();
        let root_field = t_field
            .algebraic(vec![h.neg(), Value::zero(), Value::zero(), Value::one()])
            .unwrap();
        let y = root_field.generator().unwrap();
        let argument = y.difference(&Value::one()).unwrap();
        let source = argument
            .differential()
            .unwrap()
            .quotient(&argument)
            .unwrap();
        let result = analyze(&source).unwrap().unwrap();
        let ResultKind::Principal {
            logarithm,
            argument,
            remainder,
        } = result
        else {
            panic!("expected a principal divisor");
        };
        assert_eq!(logarithm, Value::one());
        assert!(
            source
                == argument
                    .differential()
                    .unwrap()
                    .quotient(&argument)
                    .unwrap()
                    .sum(&remainder)
                    .unwrap()
        );
        let idempotent_at_one = y
            .power(2)
            .unwrap()
            .sum(&y)
            .unwrap()
            .sum(&Value::one())
            .unwrap()
            .quotient(&integer(3))
            .unwrap();
        let other = t
            .differential()
            .unwrap()
            .product(&idempotent_at_one)
            .unwrap()
            .quotient(&t.difference(&Value::one()).unwrap())
            .unwrap();
        let result = analyze(&other).unwrap().unwrap();
        let ResultKind::Obstruction(proof) = result else {
            panic!("expected a non-torsion cubic divisor");
        };
        assert!(proof.check(&other).unwrap());
    }
}
