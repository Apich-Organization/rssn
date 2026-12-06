//! Verified Jacobian orders under tame good reduction for Kummer curves.
//!
//! A branch block P of multiplicity m is square-free, disjoint from the
//! other blocks and remains so modulo the chosen prime. Let n be the degree
//! of the cover, r=gcd(n,m), and write y^n=P^m*u with u a local unit. The
//! normalization first adjoins a root of z^r=u, then a uniformizer with
//! equation w^(n/r)=P*z^a for a Bezout exponent. These charts are smooth
//! when the characteristic does not divide n. The reciprocal chart uses
//! the same construction at infinity. Its exponent is -deg(h).
//!
//! Hence good reduction certifies prime-to-characteristic torsion
//! injection. The caller still proves that the divisor class is defined
//! over the admitted constant field. See Trager, §§6.2–6.3.

#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    reason = "indices describe validated polynomial degrees and integer computations use BigInt or checked bounds"
)]

pub(in super::super) use relative::RelativeKummerOrder;
pub(in super::super) use relative::relative_kummer_multiple;
pub(in super::super) use relative::relative_kummer_order;

mod finite;
pub(super) mod plane;
mod relative;
#[cfg(test)]
mod tests;

use num_bigint::BigInt;
use num_bigint::BigUint;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::One;
use num_traits::ToPrimitive;
use num_traits::Zero;

use crate::kernels::modular::Barrett;
use crate::kernels::number_theory::is_prime_miller_rabin;
use crate::rules::calculus::algebraic_field as rational;
use crate::rules::poly::univariate::QPoly;
use crate::rules::poly::univariate::{
    self,
};

use finite::Field;

const RATIONAL_PRIMES: [u64; 10] = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31];

/// The producer and checker only return mathematical conclusions on success.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum Error {
    /// A characteristic-zero field or curve presentation could not be admitted.
    UnsupportedModel,
    /// The proposed prime or its smooth model could not be admitted.
    NotGoodReduction,
    /// Both proposed places have the same residual characteristic.
    #[allow(
        dead_code,
        reason = "retained for TorsionBound characteristic mismatch diagnostics"
    )]
    SameCharacteristic,
    /// Work budget or enumerator representation exhausted.
    Budget,
    /// The request was cancelled.
    Cancelled,
    /// Arithmetic or a mathematical identity failed during the calculation.
    Arithmetic,
}

/// Bounds candidate searches and the total size of the enumerated fields.
/// The exponentiated field sizes must also fit in a `u64`.
#[derive(Debug)]
pub(crate) struct Budget {
    remaining: u64,
}

impl Budget {
    /// Creates a budget shared by the complete production or replay operation.
    pub(crate) const fn new(work: u64) -> Self {
        Self { remaining: work }
    }

    fn spend(
        &mut self,
        work: u64,
    ) -> Result<(), Error> {
        checkpoint()?;
        self.remaining = self.remaining.checked_sub(work).ok_or(Error::Budget)?;
        Ok(())
    }
}

fn checkpoint() -> Result<(), Error> {
    crate::cancellation::checkpoint().map_err(|_| Error::Cancelled)
}

/// A tame Kummer model. The number-field constructor admits the quadratic
/// subclass. General multiplicity blocks are currently constructed over Q.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(crate) struct KummerModel {
    generator: Vec<BigInt>,
    h: Vec<Vec<BigRational>>,
    general: Option<GeneralCover>,
}

pub(crate) type HyperellipticModel = KummerModel;

#[derive(Clone, Debug, Eq, PartialEq)]
struct GeneralCover {
    rank: u64,
    genus: usize,
    support: QPoly,
    branches: Vec<Branch<QPoly>>,
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct Branch<P> {
    polynomial: P,
    cofactor: P,
    multiplicity: u64,
}

impl KummerModel {
    /// Supplies ascending coefficients of `h` over `Q`.
    pub(crate) fn rational(h: &[BigRational]) -> Result<Self, Error> {
        let coefficients = h.iter().cloned().map(|value| vec![value]).collect();
        Self::new(vec![BigInt::zero(), BigInt::one()], coefficients)
    }

    /// Reduces the multiplicities of the given rational model modulo the
    /// cover degree. Removing nth powers preserves the curve and its
    /// Jacobian over Q, even if the input affine model was singular.
    pub(super) fn over_rationals(
        raw: &[BigRational],
        rank: u64,
    ) -> Result<Self, Error> {
        if !(3..=16).contains(&rank) || raw.len() < 2 || raw.last().is_none_or(Zero::is_zero) {
            return Err(Error::UnsupportedModel);
        }
        let leading = raw.last().cloned().ok_or(Error::UnsupportedModel)?;
        let factors = univariate::square_free(raw);
        let mut reconstructed = vec![leading.clone()];
        let mut normalized = vec![leading];
        let mut support = vec![BigRational::one()];
        let mut orders = Vec::new();
        let mut gcd = rank;
        let mut ramification = 0_u64;
        for (factor, multiplicity) in factors {
            checkpoint()?;
            reconstructed = univariate::mul(&reconstructed, &rational::pow(&factor, multiplicity));
            let m = u64::from(multiplicity) % rank;
            if m == 0 {
                continue;
            }
            let degree = u64::try_from(factor.len() - 1).map_err(|_| Error::Budget)?;
            let inertia = rank.gcd(&m);
            gcd = gcd.gcd(&m);
            ramification = ramification
                .checked_add(degree.checked_mul(rank - inertia).ok_or(Error::Budget)?)
                .ok_or(Error::Budget)?;
            normalized = univariate::mul(
                &normalized,
                &rational::pow(&factor, u32::try_from(m).map_err(|_| Error::Budget)?),
            );
            support = univariate::mul(&support, &factor);
            orders.push((factor, m));
        }
        if reconstructed != raw || gcd != 1 || support.len() < 2 {
            return Err(Error::UnsupportedModel);
        }
        let degree = u64::try_from(normalized.len() - 1).map_err(|_| Error::Budget)?;
        let at_infinity = rank - rank.gcd(&degree);
        let twice_genus = ramification
            .checked_add(at_infinity + 2)
            .and_then(|total| total.checked_sub(2 * rank))
            .ok_or(Error::UnsupportedModel)?;
        if twice_genus == 0 || !twice_genus.is_multiple_of(2) {
            return Err(Error::UnsupportedModel);
        }
        let genus = usize::try_from(twice_genus / 2).map_err(|_| Error::Budget)?;
        let branches = orders
            .into_iter()
            .map(|(polynomial, multiplicity)| {
                let power = rational::pow(
                    &polynomial,
                    u32::try_from(multiplicity).map_err(|_| Error::Budget)?,
                );
                let cofactor = rational::div_exact(&normalized, &power).ok_or(Error::Arithmetic)?;
                Ok(Branch {
                    polynomial,
                    cofactor,
                    multiplicity,
                })
            })
            .collect::<Result<Vec<_>, Error>>()?;
        Ok(Self {
            generator: vec![BigInt::zero(), BigInt::one()],
            h: normalized
                .into_iter()
                .map(|coefficient| vec![coefficient])
                .collect(),
            general: Some(GeneralCover {
                rank,
                genus,
                support,
                branches,
            }),
        })
    }

    /// Supplies ascending coefficients of monic integral `m` and of `h`.
    /// Each coefficient of `h` is an ascending power-basis vector in `theta`.
    /// Only the proof-producing rational factorization path admits this field.
    pub(crate) fn number_field(
        generator: Vec<BigInt>,
        h: Vec<Vec<BigRational>>,
        budget: &mut Budget,
    ) -> Result<Self, Error> {
        let model = Self::new(generator, h)?;
        budget.spend(model.generator.len() as u64)?;
        let rational: Vec<_> = model
            .generator
            .iter()
            .cloned()
            .map(BigRational::from_integer)
            .collect();
        let factored = univariate::factor_checked(&rational);
        checkpoint()?;
        let (_, factors) = factored.ok_or(Error::UnsupportedModel)?;
        if !matches!(factors.as_slice(), [(factor, 1)] if factor == &model.generator) {
            return Err(Error::UnsupportedModel);
        }
        Ok(model)
    }

    fn new(
        generator: Vec<BigInt>,
        mut h: Vec<Vec<BigRational>>,
    ) -> Result<Self, Error> {
        if generator.len() < 2 || !generator.last().is_some_and(One::is_one) {
            return Err(Error::UnsupportedModel);
        }
        let degree = generator.len() - 1;
        for coefficient in &mut h {
            if coefficient.len() > degree
                || coefficient.iter().any(|q| q.denom() <= &BigInt::zero())
            {
                return Err(Error::UnsupportedModel);
            }
            while coefficient.last().is_some_and(Zero::is_zero) {
                coefficient.pop();
            }
        }
        while h.last().is_some_and(Vec::is_empty) {
            h.pop();
        }
        if h.len() < 4 {
            return Err(Error::UnsupportedModel);
        }
        Ok(Self {
            generator,
            h,
            general: None,
        })
    }

    const fn degree(&self) -> usize {
        self.h.len() - 1
    }

    /// Degree of the Jacobian's Weil polynomial is twice this genus.
    pub(crate) const fn genus(&self) -> usize {
        match &self.general {
            | Some(cover) => cover.genus,
            | None => (self.degree() - 1) / 2,
        }
    }

    const fn rank(&self) -> u64 {
        match &self.general {
            | Some(cover) => cover.rank,
            | None => 2,
        }
    }
}

/// A proposed prime of the constant field. The residue polynomial is a
/// monic irreducible factor of `m` modulo `p`. Only unramified images away
/// from the discriminant of the chosen field presentation are accepted.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(crate) struct PrimePlace {
    characteristic: u64,
    factor: Vec<u64>,
}

impl PrimePlace {
    /// Proposes a prime for a model over `Q` constructed with `rational`.
    pub(crate) fn rational(characteristic: u64) -> Self {
        Self::number_field(characteristic, vec![0, 1])
    }

    /// Proposes a prime above a rational prime. Coefficients of `factor`
    /// are ascending canonical residues, including the leading one.
    pub(crate) const fn number_field(
        characteristic: u64,
        factor: Vec<u64>,
    ) -> Self {
        Self {
            characteristic,
            factor,
        }
    }
}

/// A certificate records exact counts and the reconstructed polynomial.
/// `check` independently replays the reduction, counts, and reconstruction.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(crate) struct JacobianOrder {
    place: PrimePlace,
    counts: Vec<u64>,
    numerator: Vec<BigInt>,
    order: BigUint,
}

impl JacobianOrder {
    /// Counts exactly over the first `g` residue field extensions and then
    /// reconstructs the remaining coefficients by the functional equation.
    pub(crate) fn prove(
        model: &KummerModel,
        place: PrimePlace,
        budget: &mut Budget,
    ) -> Result<Self, Error> {
        let reduction = Reduction::new(model, &place, budget)?;
        let counts = (1..=model.genus())
            .map(|extension| reduction.count(extension, budget))
            .collect::<Result<Vec<_>, _>>()?;
        let size = reduction.residue.size();
        Self::from_counts(place, size, counts)
    }

    fn from_counts(
        place: PrimePlace,
        size: u64,
        counts: Vec<u64>,
    ) -> Result<Self, Error> {
        let numerator = weil_numerator(size, &counts)?;
        let order = numerator
            .iter()
            .sum::<BigInt>()
            .to_biguint()
            .filter(|value| !value.is_zero())
            .ok_or(Error::Arithmetic)?;
        Ok(Self {
            place,
            counts,
            numerator,
            order,
        })
    }

    /// Replays the certificate for the supplied normalized model.
    pub(crate) fn check(
        &self,
        model: &KummerModel,
        budget: &mut Budget,
    ) -> Result<bool, Error> {
        Ok(Self::prove(model, self.place.clone(), budget)? == *self)
    }

    /// The exact reduced Jacobian group order.
    #[allow(dead_code, reason = "certificate inspection getter")]
    pub(crate) const fn order(&self) -> &BigUint {
        &self.order
    }

    /// The counts over the first `g` residue field extensions.
    #[allow(dead_code, reason = "certificate inspection getter")]
    pub(crate) fn counts(&self) -> &[u64] {
        &self.counts
    }

    /// Coefficients of the zeta numerator in increasing degree.
    #[allow(dead_code, reason = "certificate inspection getter")]
    pub(crate) fn numerator(&self) -> &[BigInt] {
        &self.numerator
    }
}

/// Verifies an annihilator of the torsion subgroup of the characteristic-zero
/// Jacobian over the model's number field. This says nothing about whether an
/// individual class is torsion. A subsequent principal-divisor test decides it.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(crate) struct TorsionBound {
    first: JacobianOrder,
    second: JacobianOrder,
    multiplier: BigUint,
}

impl TorsionBound {
    /// Builds both order certificates on the same characteristic-zero model.
    #[allow(
        dead_code,
        reason = "torsion-bound certificate constructor retained for algebraic integration"
    )]
    pub(crate) fn prove(
        model: &KummerModel,
        first: PrimePlace,
        second: PrimePlace,
        budget: &mut Budget,
    ) -> Result<Self, Error> {
        if first.characteristic == second.characteristic {
            return Err(Error::SameCharacteristic);
        }
        let first = JacobianOrder::prove(model, first, budget)?;
        let second = JacobianOrder::prove(model, second, budget)?;
        let multiplier = torsion_multiple(&first, &second);
        Ok(Self {
            first,
            second,
            multiplier,
        })
    }

    /// Finds two usable rational primes for an already admitted Q-model.
    pub(super) fn over_rationals(
        model: &KummerModel,
        budget: &mut Budget,
    ) -> Result<Self, Error> {
        if model.generator != [BigInt::zero(), BigInt::one()] {
            return Err(Error::UnsupportedModel);
        }
        let places = RATIONAL_PRIMES.into_iter().map(PrimePlace::rational);
        Self::at_candidate_places(model, places, budget)
    }

    pub(super) fn over_number_field(
        model: &KummerModel,
        budget: &mut Budget,
    ) -> Result<Self, Error> {
        let mut selection = Budget::new(budget.remaining.div_ceil(4));
        let places = small_constant_places(&model.generator, &mut selection)?;
        Self::at_candidate_places(model, places, budget)
    }

    /// The caller has admitted Q[c] for an integral c²=d. A split
    /// residue prime costs p^g to count, so try smaller residue fields
    /// before the larger inert ones.
    pub(super) fn over_quadratic_constants(
        model: &KummerModel,
        budget: &mut Budget,
    ) -> Result<Self, Error> {
        let [constant, linear, leading] = model.generator.as_slice() else {
            return Err(Error::UnsupportedModel);
        };
        if !linear.is_zero() || !leading.is_one() {
            return Err(Error::UnsupportedModel);
        }
        let mut places = Vec::new();
        for p in RATIONAL_PRIMES {
            let square = (-constant)
                .mod_floor(&BigInt::from(p))
                .to_u64()
                .ok_or(Error::Arithmetic)?;
            if square == 0 {
                continue;
            }
            let root = (1..p).find(|root| root * root % p == square);
            let (size, factor) = if let Some(root) = root {
                (p, vec![p - root, 1])
            } else {
                (p * p, vec![p - square, 0, 1])
            };
            places.push((size, PrimePlace::number_field(p, factor)));
        }
        places.sort_by_key(|(size, _)| *size);
        Self::at_candidate_places(model, places.into_iter().map(|(_, place)| place), budget)
    }

    /// Each order is produced in the same model before it can enter the bound.
    fn at_candidate_places(
        model: &KummerModel,
        places: impl IntoIterator<Item = PrimePlace>,
        budget: &mut Budget,
    ) -> Result<Self, Error> {
        let mut first = None;
        for place in places {
            match JacobianOrder::prove(model, place, budget) {
                | Ok(order) => {
                    if let Some(first) = first {
                        let multiplier = torsion_multiple(&first, &order);
                        return Ok(Self {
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

    /// Checks the model and orders again before recomputing the multiplier.
    pub(crate) fn check(
        &self,
        model: &KummerModel,
        budget: &mut Budget,
    ) -> Result<bool, Error> {
        if self.first.place.characteristic == self.second.place.characteristic {
            return Ok(false);
        }
        Ok(self.first.check(model, budget)?
            && self.second.check(model, budget)?
            && self.multiplier == torsion_multiple(&self.first, &self.second))
    }

    /// A positive integer divisible by every torsion order over this field.
    pub(crate) const fn multiplier(&self) -> &BigUint {
        &self.multiplier
    }
}

struct Reduction<'a> {
    prime: Field,
    residue: Field,
    place: &'a PrimePlace,
    h: Vec<u64>,
    rank: u64,
    branches: Vec<Branch<Vec<u64>>>,
}

impl<'a> Reduction<'a> {
    fn new(
        model: &KummerModel,
        place: &'a PrimePlace,
        budget: &mut Budget,
    ) -> Result<Self, Error> {
        let p = place.characteristic;
        let rank = model.rank();
        if p == 2 || rank.is_multiple_of(p) || !is_prime_miller_rabin(p) {
            return Err(Error::NotGoodReduction);
        }
        let (prime, residue) = reduction_fields(&model.generator, place, budget)?;
        let arith = Barrett::new(p).ok_or(Error::Arithmetic)?;
        budget.spend(model.h.len() as u64)?;
        let theta = residue.basis_generator(&place.factor);
        let h = model
            .h
            .iter()
            .map(|coefficient| {
                let digits = coefficient
                    .iter()
                    .map(|c| rational_mod(c, arith))
                    .collect::<Result<Vec<_>, _>>()?;
                Ok(residue.evaluate(&digits, theta))
            })
            .collect::<Result<Vec<_>, Error>>()?;
        let reduce_rational = |p: &[BigRational]| {
            p.iter()
                .map(|q| rational_mod(q, arith))
                .collect::<Result<Vec<_>, _>>()
        };
        let mut branches = Vec::new();
        // Square-freeness of the entire support also checks disjointness
        // of the separate ramification blocks after specialization.
        let support = if let Some(cover) = &model.general {
            let support = reduce_rational(&cover.support)?;
            for branch in &cover.branches {
                branches.push(Branch {
                    polynomial: reduce_rational(&branch.polynomial)?,
                    cofactor: reduce_rational(&branch.cofactor)?,
                    multiplicity: branch.multiplicity,
                });
            }
            support
        } else {
            h.clone()
        };
        if h.last() == Some(&0)
            || support.last() == Some(&0)
            || !finite::coprime(&residue, &support, &finite::derivative(&residue, &support))?
        {
            return Err(Error::NotGoodReduction);
        }
        Ok(Self {
            prime,
            residue,
            place,
            h,
            rank,
            branches,
        })
    }

    fn count(
        &self,
        extension: usize,
        budget: &mut Budget,
    ) -> Result<u64, Error> {
        let power = u32::try_from(extension).map_err(|_| Error::Budget)?;
        let size = self
            .residue
            .size()
            .checked_pow(power)
            .ok_or(Error::Budget)?;
        budget.spend(size)?;
        if extension == 1 {
            return point_count(&self.residue, &self.h, self.rank, &self.branches);
        }
        let degree = (self.place.factor.len() - 1)
            .checked_mul(extension)
            .ok_or(Error::Budget)?;
        let field = Field::extension(&self.prime, degree, budget)?;
        // Any root embeds the residue field and gives the same count under
        // Frobenius conjugation. Reuse this embedding for all coefficients.
        let theta = field.root(&self.place.factor, budget)?;
        let embed = |poly: &[u64]| {
            poly.iter()
                .map(|&coefficient| field.embed(&self.prime, coefficient, theta))
                .collect::<Vec<_>>()
        };
        let h = embed(&self.h);
        let branches = self
            .branches
            .iter()
            .map(|branch| {
                Branch {
                    polynomial: embed(&branch.polynomial),
                    cofactor: embed(&branch.cofactor),
                    multiplicity: branch.multiplicity,
                }
            })
            .collect::<Vec<_>>();
        point_count(&field, &h, self.rank, &branches)
    }
}

/// The residue polynomial names a prime of the admitted number field.
/// Separability of the integral model modulo p also proves that the
/// index is prime to p. This check is shared by the curve models.
fn reduction_fields(
    generator: &[BigInt],
    place: &PrimePlace,
    budget: &mut Budget,
) -> Result<(Field, Field), Error> {
    let p = place.characteristic;
    if p == 2 || !is_prime_miller_rabin(p) {
        return Err(Error::NotGoodReduction);
    }
    let prime = Field::prime(Barrett::new(p).ok_or(Error::Arithmetic)?);
    let residue = Field::from_irreducible(&prime, &place.factor, budget)?;
    budget.spend(generator.len() as u64)?;
    let generator = generator
        .iter()
        .map(|coefficient| integer_mod(coefficient, p))
        .collect::<Result<Vec<_>, _>>()?;
    if !finite::coprime(&prime, &generator, &finite::derivative(&prime, &generator))?
        || !finite::remainder(&prime, generator, &place.factor)?.is_empty()
    {
        return Err(Error::NotGoodReduction);
    }
    Ok((prime, residue))
}

/// Finds small exact residue fields for a declared monic integral number
/// field. Irreducibility and good reduction are still checked when a
/// place is used. A search limit cannot establish mathematical failure.
fn small_constant_places(
    generator: &[BigInt],
    budget: &mut Budget,
) -> Result<Vec<PrimePlace>, Error> {
    const MAX_CANDIDATES_PER_DEGREE: u64 = 4096;
    let degree = generator
        .len()
        .checked_sub(1)
        .ok_or(Error::UnsupportedModel)?;
    let mut places = Vec::new();
    for p in RATIONAL_PRIMES {
        let prime = Field::prime(Barrett::new(p).ok_or(Error::Arithmetic)?);
        let reduced = generator
            .iter()
            .map(|coefficient| integer_mod(coefficient, p))
            .collect::<Result<Vec<_>, _>>()?;
        if reduced.last() != Some(&1)
            || !finite::coprime(&prime, &reduced, &finite::derivative(&prime, &reduced))?
        {
            continue;
        }
        let mut size = 1_u64;
        'degrees: for d in 1..=degree {
            size = size.checked_mul(p).ok_or(Error::Budget)?;
            if size > MAX_CANDIDATES_PER_DEGREE {
                break;
            }
            if d == degree {
                match Field::from_irreducible(&prime, &reduced, budget) {
                    | Ok(_) => places.push((size, PrimePlace::number_field(p, reduced.clone()))),
                    | Err(Error::NotGoodReduction) => {},
                    | Err(error) => return Err(error),
                }
                break;
            }
            for encoded in 0..size {
                budget.spend(1)?;
                let mut value = encoded;
                let mut factor = Vec::with_capacity(d + 1);
                for _ in 0..d {
                    factor.push(value % p);
                    value /= p;
                }
                factor.push(1);
                if !finite::remainder(&prime, reduced.clone(), &factor)?.is_empty() {
                    continue;
                }
                match Field::from_irreducible(&prime, &factor, budget) {
                    | Ok(_) => {
                        places.push((size, PrimePlace::number_field(p, factor)));
                        break 'degrees;
                    },
                    | Err(Error::NotGoodReduction) => {},
                    | Err(error) => return Err(error),
                }
            }
        }
    }
    places.sort_by_key(|(size, _)| *size);
    Ok(places.into_iter().map(|(_, place)| place).collect())
}

fn integer_mod(
    value: &BigInt,
    p: u64,
) -> Result<u64, Error> {
    value
        .mod_floor(&BigInt::from(p))
        .to_u64()
        .ok_or(Error::Arithmetic)
}

fn rational_mod(
    value: &BigRational,
    arith: Barrett,
) -> Result<u64, Error> {
    let p = arith.modulus();
    let numerator = integer_mod(value.numer(), p)?;
    let denominator = integer_mod(value.denom(), p)?;
    arith
        .div(numerator, denominator)
        .ok_or(Error::NotGoodReduction)
}

fn point_count(
    field: &Field,
    h: &[u64],
    rank: u64,
    branches: &[Branch<Vec<u64>>],
) -> Result<u64, Error> {
    let &leading = h.last().ok_or(Error::Arithmetic)?;
    let degree = u64::try_from(h.len() - 1).map_err(|_| Error::Budget)?;
    let mut total = field.nth_roots(leading, rank.gcd(&degree));
    for x in 0..field.size() {
        if x.is_multiple_of(256) {
            checkpoint()?;
        }
        let value = field.evaluate(h, x);
        let addend = if value == 0 && !branches.is_empty() {
            let branch = branches
                .iter()
                .find(|branch| field.evaluate(&branch.polynomial, x) == 0)
                .ok_or(Error::Arithmetic)?;
            let unit = field.evaluate(&branch.cofactor, x);
            if unit == 0 {
                return Err(Error::Arithmetic);
            }
            field.nth_roots(unit, rank.gcd(&branch.multiplicity))
        } else {
            field.nth_roots(value, rank)
        };
        total = total.checked_add(addend).ok_or(Error::Budget)?;
    }
    Ok(total)
}

fn weil_numerator(
    size: u64,
    counts: &[u64],
) -> Result<Vec<BigInt>, Error> {
    let genus = counts.len();
    let degree = genus.checked_mul(2).ok_or(Error::Budget)?;
    let q = BigInt::from(size);
    let mut q_power = BigInt::one();
    let mut powers = Vec::with_capacity(genus);
    let mut sums = Vec::with_capacity(genus);
    let mut coeffs = Vec::with_capacity(degree + 1);
    coeffs.push(BigInt::one());
    for (index, &count) in counts.iter().enumerate() {
        checkpoint()?;
        let k = index + 1;
        q_power *= &q;
        sums.push(&q_power + 1 - BigInt::from(count));
        powers.push(q_power.clone());
        // The reciprocal roots of the numerator have power sums q^i+1-N_i.
        let negative: BigInt = sums
            .iter()
            .zip(coeffs.iter().rev())
            .map(|(s, a)| s * a)
            .sum();
        let (value, remainder) = (-negative).div_rem(&BigInt::from(k));
        if !remainder.is_zero() {
            return Err(Error::Arithmetic);
        }
        coeffs.push(value);
    }
    // P(T)=(qT²)^g P(1/(qT)), so c_(g+k)=q^k c_(g-k).
    for (index, power) in powers.iter().enumerate() {
        coeffs.push(power * &coeffs[genus - 1 - index]);
    }
    Ok(coeffs)
}

fn torsion_multiple(
    first: &JacobianOrder,
    second: &JacobianOrder,
) -> BigUint {
    let p1 = BigUint::from(first.place.characteristic);
    let p2 = BigUint::from(second.place.characteristic);
    // At primes other than p1 and p2, torsion injects into both reductions.
    // The p1-primary part uses the characteristic p2 order, and vice versa.
    let common = first.order.gcd(&second.order);
    let (common, _) = strip_primary(common, &p1);
    let (common, _) = strip_primary(common, &p2);
    let (_, primary1) = strip_primary(second.order.clone(), &p1);
    let (_, primary2) = strip_primary(first.order.clone(), &p2);
    common * primary1 * primary2
}

fn strip_primary(
    mut order: BigUint,
    prime: &BigUint,
) -> (BigUint, BigUint) {
    let mut primary = BigUint::one();
    while (&order % prime).is_zero() {
        order /= prime;
        primary *= prime;
    }
    (order, primary)
}
