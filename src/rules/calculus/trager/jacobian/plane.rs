//! Good reduction of smooth plane models with a simple projection.
//!
//! A square-free discriminant in the affine chart means a fiber is
//! either unramified or has one simple double root. At that double root
//! Hensel factorization produces a quadratic whose discriminant is a
//! uniformizer, so the derivative in the base direction is nonzero.
//! In the reciprocal chart the leading homogeneous polynomial is
//! square-free. The monic equation omits [0:1:0]. Thus the projective
//! plane closure is smooth and geometrically irreducible, with genus
//! (d-1)(d-2)/2. The same conditions after reduction certify smooth
//! proper reduction over the selected rational prime.

use super::super::riemann_roch::NumberField;
use super::Barrett;
use super::BigInt;
use super::BigRational;
use super::Budget;
use super::Error;
use super::Field;
use super::JacobianOrder;
use super::One;
use super::PrimePlace;
use super::QPoly;
use super::RATIONAL_PRIMES;
use super::TorsionBound;
use super::Zero;
use super::checkpoint;
use super::finite;
use super::rational;
use super::rational_mod;
use super::reduction_fields;
use super::small_constant_places;
use super::torsion_multiple;
use super::univariate;

pub(in super::super) struct PlaneModel {
    defining: Vec<QPoly>,
    leading: QPoly,
    discriminant: QPoly,
    genus: usize,
}

impl PlaneModel {
    pub(in super::super) fn new(defining: Vec<QPoly>) -> Result<Self, Error> {
        let degree = defining
            .len()
            .checked_sub(1)
            .ok_or(Error::UnsupportedModel)?;
        if !(3..=8).contains(&degree)
            || defining
                .last()
                .is_none_or(|coefficient| coefficient.as_slice() != [BigRational::one()])
            || defining.iter().enumerate().any(|(i, coefficient)| {
                coefficient.len() > degree - i + 1 || coefficient.last().is_some_and(Zero::is_zero)
            })
        {
            return Err(Error::UnsupportedModel);
        }
        let leading = defining
            .iter()
            .enumerate()
            .map(|(i, coefficient)| {
                coefficient
                    .get(degree - i)
                    .cloned()
                    .unwrap_or_else(BigRational::zero)
            })
            .collect::<QPoly>();
        let discriminant = trace_discriminant(&defining)?;
        let square_free =
            |p: &[BigRational]| univariate::gcd(p, &univariate::derivative(p)).len() == 1;
        if discriminant.is_empty() || !square_free(&discriminant) || !square_free(&leading) {
            return Err(Error::UnsupportedModel);
        }
        let genus = (degree - 1) * (degree - 2) / 2;
        Ok(Self {
            defining,
            leading,
            discriminant,
            genus,
        })
    }

    pub(in super::super) fn torsion_bound(
        &self,
        budget: &mut Budget,
    ) -> Result<TorsionBound, Error> {
        let q = [BigInt::zero(), BigInt::one()];
        self.bound_at_places(
            &q,
            RATIONAL_PRIMES.into_iter().map(PrimePlace::rational),
            budget,
        )
    }

    pub(in super::super) fn torsion_bound_over(
        &self,
        field: &NumberField,
        budget: &mut Budget,
    ) -> Result<TorsionBound, Error> {
        let mut selection = Budget::new(budget.remaining.div_ceil(4));
        let places = small_constant_places(field.generator(), &mut selection)?;
        self.bound_at_places(field.generator(), places, budget)
    }

    fn bound_at_places(
        &self,
        generator: &[BigInt],
        places: impl IntoIterator<Item = PrimePlace>,
        budget: &mut Budget,
    ) -> Result<TorsionBound, Error> {
        let mut first = None;
        for place in places {
            match self.order_at_place(generator, place, budget) {
                | Ok(order) => {
                    if let Some(first) = first {
                        let multiplier = torsion_multiple(&first, &order);
                        return Ok(TorsionBound {
                            first,
                            second: order,
                            multiplier,
                        });
                    }
                    first = Some(order);
                },
                | Err(Error::NotGoodReduction) => {},
                | Err(error) => return Err(error),
            }
        }
        Err(Error::NotGoodReduction)
    }

    pub(in super::super) fn check(
        &self,
        bound: &TorsionBound,
        budget: &mut Budget,
    ) -> Result<bool, Error> {
        self.check_for_generator(&[BigInt::zero(), BigInt::one()], bound, budget)
    }

    pub(in super::super) fn check_over(
        &self,
        field: &NumberField,
        bound: &TorsionBound,
        budget: &mut Budget,
    ) -> Result<bool, Error> {
        self.check_for_generator(field.generator(), bound, budget)
    }

    fn check_for_generator(
        &self,
        generator: &[BigInt],
        bound: &TorsionBound,
        budget: &mut Budget,
    ) -> Result<bool, Error> {
        if bound.first.place.characteristic == bound.second.place.characteristic {
            return Ok(false);
        }
        let first = self.order_at_place(generator, bound.first.place.clone(), budget)?;
        let second = self.order_at_place(generator, bound.second.place.clone(), budget)?;
        Ok(first == bound.first
            && second == bound.second
            && torsion_multiple(&first, &second) == bound.multiplier)
    }

    #[cfg(test)]
    fn order(
        &self,
        prime: u64,
        budget: &mut Budget,
    ) -> Result<JacobianOrder, Error> {
        self.order_at_place(
            &[BigInt::zero(), BigInt::one()],
            PrimePlace::rational(prime),
            budget,
        )
    }

    fn order_at_place(
        &self,
        generator: &[BigInt],
        place: PrimePlace,
        budget: &mut Budget,
    ) -> Result<JacobianOrder, Error> {
        let (base, residue) = reduction_fields(generator, &place, budget)?;
        let arithmetic = Barrett::new(place.characteristic).ok_or(Error::Arithmetic)?;
        let reduce = |poly: &[BigRational]| {
            poly.iter()
                .map(|coefficient| rational_mod(coefficient, arithmetic))
                .collect::<Result<Vec<_>, _>>()
        };
        let discriminant = reduce(&self.discriminant)?;
        let leading = reduce(&self.leading)?;
        for polynomial in [&discriminant, &leading] {
            if polynomial.last() == Some(&0)
                || !finite::coprime(&base, polynomial, &finite::derivative(&base, polynomial))?
            {
                return Err(Error::NotGoodReduction);
            }
        }
        let coefficients = self
            .defining
            .iter()
            .map(|coefficient| reduce(coefficient))
            .collect::<Result<Vec<_>, _>>()?;
        let mut counts = Vec::new();
        let size = residue.size();
        let residue_degree = place.factor.len() - 1;
        if residue_degree == 1 {
            let counts = finite::projective_fiber_counts(
                &base,
                &coefficients,
                &leading,
                self.genus,
                budget,
            )?;
            return JacobianOrder::from_counts(place, size, counts);
        }
        for k in 1..=self.genus {
            let count_bound = size
                .checked_pow(u32::try_from(k).map_err(|_| Error::Budget)?)
                .ok_or(Error::Budget)?;
            budget.spend(
                count_bound
                    .checked_mul(self.defining.len() as u64)
                    .ok_or(Error::Budget)?,
            )?;
            let points = if k == 1 {
                point_count(&residue, &coefficients, &leading)?
            } else {
                // All model coefficients descend to the prime field.
                // Thus this extension needs no chosen embedding of theta.
                let degree = k.checked_mul(residue_degree).ok_or(Error::Budget)?;
                let field = Field::extension(&base, degree, budget)?;
                point_count(&field, &coefficients, &leading)?
            };
            counts.push(points);
        }
        JacobianOrder::from_counts(place, size, counts)
    }
}

fn point_count(
    field: &Field,
    coefficients: &[Vec<u64>],
    leading: &[u64],
) -> Result<u64, Error> {
    let mut total = finite::root_count(field, leading)?;
    let mut fiber = vec![0; coefficients.len()];
    for x in 0..field.size() {
        if x.is_multiple_of(256) {
            checkpoint()?;
        }
        for (slot, coefficient) in fiber.iter_mut().zip(coefficients) {
            *slot = field.evaluate(coefficient, x);
        }
        total = total
            .checked_add(finite::root_count(field, &fiber)?)
            .ok_or(Error::Budget)?;
    }
    Ok(total)
}

/// The discriminant of a monic polynomial is the determinant of its
/// power-basis trace pairing. Newton traces and fraction-free Bareiss
/// elimination keep the computation in Q[x].
pub(in super::super) fn trace_discriminant(defining: &[QPoly]) -> Result<QPoly, Error> {
    let n = defining.len() - 1;
    let mut sums = vec![vec![BigRational::from_integer(n.into())]];
    for k in 1..=2 * n - 2 {
        let mut sum = Vec::new();
        for i in 1..=n.min(k - 1) {
            sum = univariate::add(&sum, &univariate::mul(&defining[n - i], &sums[k - i]));
        }
        if k <= n {
            let tail = rational::scale(&defining[n - k], &BigRational::from_integer(k.into()));
            sum = univariate::add(&sum, &tail);
        }
        sums.push(rational::neg(&sum));
    }
    let mut matrix = (0..n)
        .map(|row| {
            (0..n)
                .map(|column| sums[row + column].clone())
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let mut previous = vec![BigRational::one()];
    let mut odd_permutation = false;
    for k in 0..n - 1 {
        checkpoint()?;
        let Some(pivot_row) = (k..n).find(|&row| !matrix[row][k].is_empty()) else {
            return Ok(Vec::new());
        };
        if pivot_row != k {
            matrix.swap(pivot_row, k);
            odd_permutation = !odd_permutation;
        }
        let pivot = matrix[k][k].clone();
        for i in k + 1..n {
            for j in k + 1..n {
                let term = univariate::sub(
                    &univariate::mul(&pivot, &matrix[i][j]),
                    &univariate::mul(&matrix[i][k], &matrix[k][j]),
                );
                matrix[i][j] = rational::div_exact(&term, &previous).ok_or(Error::Arithmetic)?;
            }
        }
        previous = pivot;
    }
    let determinant = matrix[n - 1][n - 1].clone();
    Ok(if odd_permutation {
        rational::neg(&determinant)
    } else {
        determinant
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_bigint::BigUint;

    #[test]
    fn good_smooth_plane_reductions_include_all_three_infinity_points() {
        let q = |source: &[i64]| {
            source
                .iter()
                .map(|&c| BigRational::from_integer(c.into()))
                .collect()
        };
        let cubic = vec![q(&[0, 3]), q(&[-1, 0, -1]), Vec::new(), q(&[1])];
        let model = PlaneModel::new(cubic).unwrap();
        let mut budget = Budget::new(4_096);
        assert_eq!(model.order(3, &mut budget), Err(Error::NotGoodReduction));
        assert_eq!(model.order(5, &mut budget).unwrap().counts(), &[8]);
        assert_eq!(model.order(7, &mut budget).unwrap().counts(), &[12]);
        let proof = model.torsion_bound(&mut budget).unwrap();
        assert_eq!(*proof.multiplier(), BigUint::from(4_u64));
        assert!(model.check(&proof, &mut budget).unwrap());
    }
    #[test]
    fn smooth_plane_counts_use_the_actual_number_field_residue_degree() {
        let q = |coefficients: &[i64]| {
            coefficients
                .iter()
                .map(|&c| BigRational::from_integer(c.into()))
                .collect()
        };
        let model =
            PlaneModel::new(vec![q(&[0, 3]), q(&[-1, 0, -1]), Vec::new(), q(&[1])]).unwrap();
        let field = NumberField::new(vec![(-2).into(), 0.into(), 1.into()]).unwrap();
        let mut budget = Budget::new(65_536);
        let inert = model
            .order_at_place(
                field.generator(),
                PrimePlace::number_field(5, vec![3, 0, 1]),
                &mut budget,
            )
            .unwrap();
        assert_eq!(inert.counts(), &[32]);
        let proof = model.torsion_bound_over(&field, &mut budget).unwrap();
        assert!(model.check_over(&field, &proof, &mut budget).unwrap());
        let other = NumberField::new(vec![(-3).into(), 0.into(), 1.into()]).unwrap();
        assert!(
            !model
                .check_over(&other, &proof, &mut budget)
                .unwrap_or(false)
        );
    }
    #[test]
    fn genus_six_uses_two_good_reductions_within_the_shared_budget() {
        let q = |source: &[i64]| {
            source
                .iter()
                .map(|&c| BigRational::from_integer(c.into()))
                .collect()
        };
        let model = PlaneModel::new(vec![
            q(&[0, 0, 0, 0, 0, -1]),
            q(&[-1, 0, 1, 0, -2]),
            Vec::new(),
            q(&[0, 1]),
            q(&[0, -2]),
            q(&[1]),
        ])
        .unwrap();
        let proof = model.torsion_bound(&mut Budget::new(65_536)).unwrap();
        assert_eq!(proof.first.counts(), &[5, 11, 41, 83, 280, 863]);
        assert_eq!(proof.second.counts(), &[8, 28, 149, 712, 3198, 15901]);
        assert_eq!(*proof.multiplier(), BigUint::from(4_u64));
        assert!(model.check(&proof, &mut Budget::new(65_536)).unwrap());
    }
}
