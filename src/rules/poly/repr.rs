//! Sparse multivariate polynomials over arbitrary *generators*.
//!
//! A generator is any term the polynomial machinery does not look inside:
//! a symbol, `sin(x)`, `x^(1/2)`. Converting a term to a [`Poly`] expands
//! products and non-negative integer powers over sums; converting back
//! yields the expanded normal form. Everything polynomial in rssn —
//! expansion, collection, division, greatest common divisors,
//! factorisation, Gröbner bases — works on this representation.

use std::borrow::Cow;
use std::collections::BTreeMap;
use std::collections::HashMap;
use std::collections::btree_map::Entry;

use crate::graph::ClassId;
use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::Number;
use crate::graph::op::core;

/// A power product with unique `(generator, exponent)` pairs sorted by
/// generator and positive exponents. The empty monomial is `1`.
pub type Mono = Vec<(u32, u32)>;

/// The generators of a polynomial: index `i` stands for `nodes[i]`.
#[derive(Clone, Debug, Default)]
pub struct Gens {
    nodes: Vec<NodeId>,
}

impl Gens {
    /// Index of the generator equal to `node`, adding it if new. Nodes the
    /// graph knows to be equal share one generator.
    pub fn index(
        &mut self,
        graph: &Graph,
        node: NodeId,
    ) -> u32 {
        let position = self
            .nodes
            .iter()
            .position(|&n| graph.same(n, node))
            .unwrap_or_else(|| {
                self.nodes.push(node);
                self.nodes.len().saturating_sub(1)
            });
        u32::try_from(position).unwrap_or(u32::MAX)
    }

    /// Index of an existing generator equal to `node`.
    #[must_use]
    pub fn find(
        &self,
        graph: &Graph,
        node: NodeId,
    ) -> Option<u32> {
        self.nodes
            .iter()
            .position(|&n| graph.same(n, node))
            .and_then(|i| u32::try_from(i).ok())
    }

    /// The term generator `index` stands for.
    #[must_use]
    pub fn node(
        &self,
        index: u32,
    ) -> Option<NodeId> {
        self.nodes.get(index as usize).copied()
    }

    /// Number of generators.
    #[must_use]
    pub const fn len(&self) -> usize {
        self.nodes.len()
    }

    /// Whether there are no generators.
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.nodes.is_empty()
    }
}

/// A polynomial: a map from monomials to non-zero coefficients.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Poly {
    terms: BTreeMap<Mono, Number>,
}

fn mono_mul(
    left: &Mono,
    right: &Mono,
) -> Option<Mono> {
    let mut out = Vec::with_capacity(left.len().saturating_add(right.len()));
    mono_mul_into(left, right, &mut out)?;
    Some(out)
}

fn mono_mul_into(
    left: &Mono,
    right: &Mono,
    out: &mut Mono,
) -> Option<()> {
    out.clear();
    let (mut i, mut j) = (0, 0);
    loop {
        match (left.get(i), right.get(j)) {
            | (Some(&(ga, ea)), Some(&(gb, eb))) => {
                match ga.cmp(&gb) {
                    | std::cmp::Ordering::Equal => {
                        out.push((ga, ea.checked_add(eb)?));
                        i += 1;
                        j += 1;
                    },
                    | std::cmp::Ordering::Less => {
                        out.push((ga, ea));
                        i += 1;
                    },
                    | std::cmp::Ordering::Greater => {
                        out.push((gb, eb));
                        j += 1;
                    },
                }
            },
            | (Some(&x), None) => {
                out.push(x);
                i += 1;
            },
            | (None, Some(&y)) => {
                out.push(y);
                j += 1;
            },
            | (None, None) => return Some(()),
        }
    }
}

/// Lexicographic monomial order: the exponent of the generator with the
/// smaller index decides first.
fn lex_cmp(
    a: &Mono,
    b: &Mono,
) -> std::cmp::Ordering {
    let (mut i, mut j) = (0, 0);
    loop {
        match (a.get(i), b.get(j)) {
            | (Some(&(ga, ea)), Some(&(gb, eb))) => {
                match ga.cmp(&gb) {
                    | std::cmp::Ordering::Equal => {
                        if ea != eb {
                            return ea.cmp(&eb);
                        }
                        i += 1;
                        j += 1;
                    },
                    | std::cmp::Ordering::Less => return std::cmp::Ordering::Greater,
                    | std::cmp::Ordering::Greater => return std::cmp::Ordering::Less,
                }
            },
            | (Some(_), None) => return std::cmp::Ordering::Greater,
            | (None, Some(_)) => return std::cmp::Ordering::Less,
            | (None, None) => return std::cmp::Ordering::Equal,
        }
    }
}

/// `a / b` if the monomial `b` divides `a`.
fn mono_div(
    a: &Mono,
    b: &Mono,
) -> Option<Mono> {
    let mut out = a.clone();
    for &(g, e) in b {
        let slot = out.iter_mut().find(|(h, _)| *h == g)?;
        slot.1 = slot.1.checked_sub(e)?;
    }
    out.retain(|&(_, e)| e > 0);
    Some(out)
}

impl Poly {
    /// The zero polynomial.
    #[must_use]
    pub fn zero() -> Self {
        Self::default()
    }

    /// A constant polynomial.
    #[must_use]
    pub fn constant(value: Number) -> Self {
        let mut p = Self::default();
        if !value.is_zero() {
            p.terms.insert(Vec::new(), value);
        }
        p
    }

    /// The polynomial consisting of generator `index` alone.
    #[must_use]
    pub fn generator(index: u32) -> Self {
        Self::monomial(vec![(index, 1)], Number::from(1))
    }

    /// A single term.
    #[must_use]
    pub fn monomial(
        mono: Mono,
        coeff: Number,
    ) -> Self {
        let mut p = Self::default();
        if !coeff.is_zero() {
            p.terms.insert(mono, coeff);
        }
        p
    }

    /// Whether this is the zero polynomial.
    #[must_use]
    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    /// Converts finite exact/small-dyadic float coefficients (such as `2.0` or
    /// `0.5`) to exact rationals, returning `Err(v)` for the first float `v`
    /// that cannot be represented as a small-denominator exact rational.
    pub(crate) fn normalize_exact_floats(&self) -> Result<Self, f64> {
        let mut terms = BTreeMap::new();
        for (mono, coeff) in &self.terms {
            let normalized = match coeff {
                | Number::Int(_) | Number::Rat(_) => coeff.clone(),
                | Number::Float(v) => {
                    if !v.is_finite() {
                        return Err(*v);
                    }
                    let Some(r) = num_rational::BigRational::from_float(*v) else {
                        return Err(*v);
                    };
                    if *r.denom() > num_bigint::BigInt::from(1024) {
                        return Err(*v);
                    }
                    Number::rat(r)
                },
            };
            if !normalized.is_zero() {
                terms.insert(mono.clone(), normalized);
            }
        }
        Ok(Self { terms })
    }

    /// Number of terms.
    #[must_use]
    pub fn len(&self) -> usize {
        self.terms.len()
    }

    /// Whether the polynomial has no terms (is zero).
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.terms.is_empty()
    }

    /// The terms, in an arbitrary but fixed order.
    pub fn terms(&self) -> impl Iterator<Item = (&Mono, &Number)> {
        self.terms.iter()
    }

    /// The value if the polynomial is constant.
    #[must_use]
    pub fn as_constant(&self) -> Option<Number> {
        match self.terms.len() {
            | 0 => Some(Number::from(0)),
            | 1 => self.terms.get(&Vec::new()).cloned(),
            | _ => None,
        }
    }

    /// Whether every coefficient is an exact number.
    #[must_use]
    pub fn is_exact(&self) -> bool {
        self.terms.values().all(Number::is_exact)
    }

    fn add_term(
        &mut self,
        mono: Mono,
        coeff: Cow<'_, Number>,
    ) {
        match self.terms.entry(mono) {
            | Entry::Occupied(mut slot) => {
                let sum = slot.get().add(coeff.as_ref());
                if sum.is_zero() {
                    slot.remove();
                } else {
                    slot.insert(sum);
                }
            },
            | Entry::Vacant(slot) => {
                if !coeff.is_zero() {
                    slot.insert(coeff.into_owned());
                }
            },
        }
    }

    fn sub_term(
        &mut self,
        mono: &Mono,
        coeff: &Number,
    ) {
        if coeff.is_zero() {
            return;
        }
        if let Some(slot) = self.terms.get_mut(mono) {
            let diff = slot.add(&coeff.neg());
            if diff.is_zero() {
                self.terms.remove(mono);
            } else {
                *slot = diff;
            }
        } else {
            self.terms.insert(mono.clone(), coeff.neg());
        }
    }

    /// Sum.
    #[must_use]
    pub fn add(
        &self,
        other: &Self,
    ) -> Self {
        let mut out = self.clone();
        for (mono, coeff) in &other.terms {
            out.add_term(mono.clone(), Cow::Borrowed(coeff));
        }
        out
    }

    /// Additive inverse.
    #[must_use]
    pub fn neg(&self) -> Self {
        self.scale(&Number::from(-1))
    }

    /// Difference.
    #[must_use]
    pub fn sub(
        &self,
        other: &Self,
    ) -> Self {
        self.add(&other.neg())
    }

    /// Product with a number.
    #[must_use]
    pub fn scale(
        &self,
        factor: &Number,
    ) -> Self {
        if factor.is_zero() {
            return Self::zero();
        }
        Self {
            terms: self
                .terms
                .iter()
                .filter_map(|(m, c)| {
                    let product = c.mul(factor);
                    (!product.is_zero()).then(|| (m.clone(), product))
                })
                .collect(),
        }
    }

    /// Product. `None` when the result exceeds `cap` terms or a power
    /// cannot be represented by the monomial's exponent type.
    #[must_use]
    pub fn mul(
        &self,
        other: &Self,
        cap: usize,
    ) -> Option<Self> {
        if self.terms.is_empty() || other.terms.is_empty() {
            return Some(Self::zero());
        }
        if self.terms.len() == 1
            && let Some((ma, ca)) = self.terms.iter().next()
        {
            if other.terms.len() > cap {
                return None;
            }
            let mut terms = BTreeMap::new();
            for (mb, cb) in &other.terms {
                let prod = ca.mul(cb);
                if !prod.is_zero() {
                    terms.insert(mono_mul(ma, mb)?, prod);
                }
            }
            return Some(Self { terms });
        }
        if other.terms.len() == 1 {
            return other.mul(self, cap);
        }
        let mut map: HashMap<Mono, Number> =
            HashMap::with_capacity((self.terms.len() + other.terms.len()).min(cap));
        let mut scratch = Vec::new();
        for (ma, ca) in &self.terms {
            for (mb, cb) in &other.terms {
                mono_mul_into(ma, mb, &mut scratch)?;
                let prod = ca.mul(cb);
                if prod.is_zero() {
                    continue;
                }
                if let Some(slot) = map.get_mut(&scratch) {
                    let sum = slot.add(&prod);
                    if sum.is_zero() {
                        map.remove(&scratch);
                    } else {
                        *slot = sum;
                    }
                } else {
                    map.insert(scratch.clone(), prod);
                    if map.len() > cap {
                        return None;
                    }
                }
            }
        }
        Some(Self {
            terms: map.into_iter().collect(),
        })
    }

    /// Power using direct multinomial expansion for small-term bases or
    /// repeated squaring. `None` when a product exceeds `cap`.
    #[must_use]
    pub fn pow(
        &self,
        mut exponent: u32,
        cap: usize,
    ) -> Option<Self> {
        if exponent == 0 {
            return Some(Self::constant(Number::from(1)));
        }
        if exponent == 1 {
            return Some(self.clone());
        }
        if self.terms.is_empty() {
            return Some(Self::zero());
        }
        if self.terms.len() == 1
            && let Some((m, c)) = self.terms.iter().next()
        {
            let mut mono = Vec::with_capacity(m.len());
            for &(g, e) in m {
                mono.push((g, e.checked_mul(exponent)?));
            }
            let mut coeff = Number::from(1);
            let mut base_c = c.clone();
            let mut exp = exponent;
            while exp > 0 {
                if exp & 1 == 1 {
                    coeff = coeff.mul(&base_c);
                }
                exp >>= 1;
                if exp > 0 {
                    base_c = base_c.mul(&base_c);
                }
            }
            return Some(Self::monomial(mono, coeff));
        }
        if self.terms.len() <= 16
            && exponent >= 3
            && let Some(expanded) = self.pow_multinomial(exponent, cap)
        {
            return Some(expanded);
        }
        let mut result = Self::constant(Number::from(1));
        let mut base = self.clone();
        while exponent > 0 {
            if exponent & 1 == 1 {
                result = result.mul(&base, cap)?;
            }
            exponent >>= 1;
            if exponent > 0 {
                base = base.mul(&base, cap)?;
            }
        }
        Some(result)
    }

    fn pow_multinomial(
        &self,
        exponent: u32,
        cap: usize,
    ) -> Option<Self> {
        #[allow(
            clippy::too_many_arguments,
            reason = "recursive multinomial expansion threads accumulator state without extra allocation"
        )]
        fn expand_rec(
            idx: usize,
            rem: u32,
            items: &[(&Mono, &Number)],
            cur_mono: &Mono,
            cur_coeff: &Number,
            mult_num: &num_bigint::BigInt,
            map: &mut HashMap<Mono, Number>,
            scratch: &mut Mono,
            tmp_mono: &mut Mono,
            cap: usize,
        ) -> Option<()> {
            if idx + 1 == items.len() {
                let (m, c) = items[idx];
                // Raise m^rem and c^rem
                tmp_mono.clear();
                if rem > 0 {
                    for &(g, e) in m {
                        tmp_mono.push((g, e.checked_mul(rem)?));
                    }
                }
                mono_mul_into(cur_mono, tmp_mono, scratch)?;
                let mut cp = Number::from(1);
                if rem > 0 {
                    let mut bc = (*c).clone();
                    let mut e = rem;
                    while e > 0 {
                        if e & 1 == 1 {
                            cp = cp.mul(&bc);
                        }
                        e >>= 1;
                        if e > 0 {
                            bc = bc.mul(&bc);
                        }
                    }
                }
                let multinom =
                    Number::rat(num_rational::BigRational::from_integer(mult_num.clone()));
                let term_c = cur_coeff.mul(&cp).mul(&multinom);
                if term_c.is_zero() {
                    return Some(());
                }
                if let Some(slot) = map.get_mut(scratch) {
                    let sum = slot.add(&term_c);
                    if sum.is_zero() {
                        map.remove(scratch);
                    } else {
                        *slot = sum;
                    }
                } else {
                    map.insert(scratch.clone(), term_c);
                    if map.len() > cap {
                        return None;
                    }
                }
                return Some(());
            }
            let (m, c) = items[idx];
            let mut next_mult = mult_num.clone();
            let mut next_cp = Number::from(1);
            let mut next_mono = cur_mono.clone();
            for e_i in 0..=rem {
                if e_i > 0 {
                    // next_mult = next_mult * (rem - e_i + 1) / e_i
                    next_mult = (next_mult * u64::from(rem - e_i + 1)) / u64::from(e_i);
                    next_cp = next_cp.mul(c);
                    mono_mul_into(&next_mono, m, scratch)?;
                    std::mem::swap(&mut next_mono, scratch);
                }
                let next_coeff = cur_coeff.mul(&next_cp);
                expand_rec(
                    idx + 1,
                    rem - e_i,
                    items,
                    &next_mono,
                    &next_coeff,
                    &next_mult,
                    map,
                    scratch,
                    tmp_mono,
                    cap,
                )?;
            }
            Some(())
        }

        let items: Vec<(&Mono, &Number)> = self.terms.iter().collect();
        let k = items.len();
        // Estimate binomial(exponent + k - 1, k - 1) to avoid fruitless work if > cap * 2.
        let mut est: u128 = 1;
        let n_u128 = u128::from(exponent);
        let k_minus_1 = (k - 1) as u128;
        let limit = (cap as u128).saturating_mul(2);
        for i in 1..=k_minus_1 {
            est = est.saturating_mul(n_u128 + i) / i;
            if est > limit {
                return None;
            }
        }

        let mut map: HashMap<Mono, Number> = HashMap::with_capacity((est as usize).min(cap));
        let mut scratch = Vec::new();
        let mut tmp_mono = Vec::new();

        let one = num_bigint::BigInt::from(1);
        let empty = Vec::new();
        expand_rec(
            0,
            exponent,
            &items,
            &empty,
            &Number::from(1),
            &one,
            &mut map,
            &mut scratch,
            &mut tmp_mono,
            cap,
        )?;
        Some(Self {
            terms: map.into_iter().collect(),
        })
    }

    /// The leading term in the lexicographic order of the generators.
    #[must_use]
    pub fn leading(&self) -> Option<(&Mono, &Number)> {
        self.terms.iter().max_by(|a, b| lex_cmp(a.0, b.0))
    }

    /// The largest monomial dividing every term (the empty monomial for
    /// zero).
    #[must_use]
    pub fn monomial_content(&self) -> Mono {
        let mut iter = self.terms.keys();
        let Some(first) = iter.next() else {
            return Vec::new();
        };
        let mut content = first.clone();
        for m in iter {
            content.retain_mut(|(g, e)| {
                match m.iter().find(|(h, _)| h == g) {
                    | Some(&(_, f)) => {
                        *e = (*e).min(f);
                        true
                    },
                    | None => false,
                }
            });
        }
        content
    }

    /// Every term divided by the monomial `m`, which must divide them all.
    #[must_use]
    pub fn div_monomial(
        &self,
        m: &Mono,
    ) -> Self {
        Self {
            terms: self
                .terms
                .iter()
                .filter_map(|(k, c)| Some((mono_div(k, m)?, c.clone())))
                .collect(),
        }
    }

    /// The exact quotient `self / d`, or `None` if `d` does not divide
    /// `self` (or the division needs more than `cap` steps).
    #[must_use]
    pub fn div_exact(
        &self,
        d: &Self,
        cap: usize,
    ) -> Option<Self> {
        let (lead_mono, lead_coeff) = d.leading()?;
        let (lead_mono, inverse) = (lead_mono.clone(), lead_coeff.recip()?);
        let mut quotient = Self::zero();
        let mut rest = self.clone();
        let mut scratch = Vec::new();
        for _ in 0..cap {
            let Some((mono, coeff)) = rest.leading() else {
                return Some(quotient);
            };
            let factor = mono_div(mono, &lead_mono)?;
            let c = coeff.mul(&inverse);
            for (dm, dc) in &d.terms {
                mono_mul_into(&factor, dm, &mut scratch)?;
                let prod = c.mul(dc);
                rest.sub_term(&scratch, &prod);
            }
            quotient.add_term(factor, Cow::Owned(c));
        }
        rest.is_zero().then_some(quotient)
    }

    /// Degree in generator `gen`; zero for the zero polynomial.
    #[must_use]
    pub fn degree_in(
        &self,
        generator: u32,
    ) -> u32 {
        self.terms
            .keys()
            .filter_map(|m| m.iter().find(|&&(g, _)| g == generator).map(|&(_, e)| e))
            .max()
            .unwrap_or(0)
    }

    /// Total degree, saturated at `u32::MAX`. The zero polynomial has degree zero.
    #[must_use]
    pub fn total_degree(&self) -> u32 {
        self.terms
            .keys()
            .map(|m| {
                m.iter()
                    .fold(0_u32, |degree, &(_, e)| degree.saturating_add(e))
            })
            .max()
            .unwrap_or(0)
    }

    /// The generators that actually occur.
    #[must_use]
    pub fn support(&self) -> Vec<u32> {
        let mut gens: Vec<u32> = self
            .terms
            .keys()
            .flat_map(|m| m.iter().map(|&(g, _)| g))
            .collect();
        gens.sort_unstable();
        gens.dedup();
        gens
    }

    /// Coefficient of a single power after mapping the weighted generators
    /// to powers of the same variable. Unweighted factors stay symbolic.
    pub(super) fn weighted_coefficient(
        &self,
        weights: &[Option<u64>],
        power: u64,
    ) -> Self {
        let mut out = Self::zero();
        'terms: for (mono, coefficient) in &self.terms {
            let mut remaining = power;
            let mut rest = Vec::new();
            for &(generator, exponent) in mono {
                if let Some(&Some(weight)) = weights.get(generator as usize) {
                    // Products beyond u64 exceed every queryable power.
                    let Some(next) = weight
                        .checked_mul(u64::from(exponent))
                        .and_then(|degree| remaining.checked_sub(degree))
                    else {
                        continue 'terms;
                    };
                    remaining = next;
                } else {
                    rest.push((generator, exponent));
                }
            }
            if remaining == 0 {
                out.add_term(rest, Cow::Borrowed(coefficient));
            }
        }
        out
    }

    /// Views the polynomial as univariate in `gen`: entry `k` is the
    /// coefficient of `gen^k`, itself a polynomial in the other generators.
    #[must_use]
    pub fn coefficients_in(
        &self,
        generator: u32,
    ) -> Vec<Self> {
        let mut out = vec![Self::zero(); self.degree_in(generator) as usize + 1];
        for (mono, coeff) in &self.terms {
            let power = mono
                .iter()
                .find(|&&(g, _)| g == generator)
                .map_or(0, |&(_, e)| e);
            let rest: Mono = mono
                .iter()
                .copied()
                .filter(|&(g, _)| g != generator)
                .collect();
            if let Some(slot) = out.get_mut(power as usize) {
                slot.add_term(rest, Cow::Borrowed(coeff));
            }
        }
        out
    }

    /// The coefficients by degree if the polynomial involves no generator
    /// other than `gen`.
    #[must_use]
    pub fn univariate_in(
        &self,
        generator: u32,
    ) -> Option<Vec<Number>> {
        let mut degree = 0;
        for mono in self.terms.keys() {
            match mono.as_slice() {
                | [] => {},
                | &[(g, exponent)] if g == generator => degree = degree.max(exponent),
                | _ => return None,
            }
        }
        let length = (degree as usize).checked_add(1)?;
        let mut coefficients = Vec::new();
        coefficients.try_reserve_exact(length).ok()?;
        coefficients.resize_with(length, || Number::from(0));
        for (mono, coefficient) in &self.terms {
            let exponent = mono.first().map_or(0, |&(_, exponent)| exponent as usize);
            let slot = &mut coefficients[exponent];
            *slot = if slot.is_zero() {
                coefficient.clone()
            } else {
                slot.add(coefficient)
            };
        }
        Some(coefficients)
    }

    /// Builds a univariate polynomial in `gen` from coefficients by degree.
    #[must_use]
    pub fn from_univariate(
        generator: u32,
        coeffs: &[Number],
    ) -> Self {
        let mut out = Self::zero();
        for (power, coeff) in coeffs.iter().enumerate() {
            let power = u32::try_from(power).unwrap_or(u32::MAX);
            let mono = if power == 0 {
                Vec::new()
            } else {
                vec![(generator, power)]
            };
            out.add_term(mono, Cow::Borrowed(coeff));
        }
        out
    }

    /// Partial derivative with respect to generator `gen`, treating the
    /// generators as independent.
    #[must_use]
    pub fn derivative(
        &self,
        generator: u32,
    ) -> Self {
        let mut out = Self::zero();
        for (mono, coeff) in &self.terms {
            let Some(&(_, power)) = mono.iter().find(|&&(g, _)| g == generator) else {
                continue;
            };
            let lowered: Mono = mono
                .iter()
                .filter_map(|&(g, e)| {
                    if g == generator {
                        (e > 1).then_some((g, e - 1))
                    } else {
                        Some((g, e))
                    }
                })
                .collect();
            out.add_term(
                lowered,
                Cow::Owned(coeff.mul(&Number::from(i64::from(power)))),
            );
        }
        out
    }
}

/// Limits for converting terms to polynomials.
#[derive(Copy, Clone, Debug)]
pub struct Limits {
    /// Maximum number of terms of any intermediate polynomial.
    pub terms: usize,
    /// Largest integer exponent that is expanded.
    pub exponent: u32,
}

impl Default for Limits {
    fn default() -> Self {
        Self {
            terms: 50_000,
            exponent: 512,
        }
    }
}

/// Converts the concrete term `node` to a polynomial over `gens`, expanding
/// products and non-negative integer powers.
///
/// Anything else becomes a generator — after its own arguments have been
/// expanded, so expansion is deep: `sin((x + 1)^2)` becomes the generator
/// `sin(x^2 + 2*x + 1)`.
///
/// Shared opaque arguments are expanded once per conversion. Generator
/// indices retain encounter order within each local polynomial.
/// Returns `None` when an expansion limit is exceeded, including a traversal
/// depth of more than 2,000 operands.
pub fn from_term(
    graph: &mut Graph,
    gens: &mut Gens,
    node: NodeId,
    limits: Limits,
) -> Option<Poly> {
    let mut scopes = vec![ConversionScope {
        gens: std::mem::take(gens),
        memo: PolynomialMemo::default(),
    }];
    let result = Expansion {
        graph,
        limits,
        expanded: HashMap::new(),
    }
    .convert(node, &mut scopes);
    // Keep the outer generator encounter order even when an expansion limit is hit.
    *gens = scopes.swap_remove(0).gens;
    result
}

/// Polynomial values and generator indices are local to one generator table.
#[derive(Default)]
struct PolynomialMemo {
    values: HashMap<NodeId, Poly>,
    generators: Option<HashMap<ClassId, u32>>,
}

impl PolynomialMemo {
    fn index(
        &mut self,
        graph: &Graph,
        gens: &mut Gens,
        node: NodeId,
    ) -> u32 {
        const INDEX_THRESHOLD: usize = 16;
        if gens.len() < INDEX_THRESHOLD {
            return gens.index(graph, node);
        }
        // Construction only adds fresh nodes to existing classes. No rule runs or unions
        // of existing classes occur during one conversion.
        let index = self.generators.get_or_insert_with(|| {
            let mut index = HashMap::with_capacity(gens.len());
            for (i, &generator) in gens.nodes.iter().enumerate() {
                index
                    .entry(graph.find(generator))
                    .or_insert_with(|| u32::try_from(i).unwrap_or(u32::MAX));
            }
            index
        });
        *index.entry(graph.find(node)).or_insert_with(|| {
            let i = u32::try_from(gens.len()).unwrap_or(u32::MAX);
            gens.nodes.push(node);
            i
        })
    }
}

#[derive(Default)]
struct ConversionScope {
    gens: Gens,
    memo: PolynomialMemo,
}

impl ConversionScope {
    fn remember(
        &mut self,
        node: NodeId,
        polynomial: Poly,
    ) -> ExpandedValue {
        self.memo.values.insert(node, polynomial.clone());
        ExpandedValue::Polynomial(polynomial)
    }
}

/// A rendered child of an opaque operator belongs to the graph, so it can
/// be shared across the otherwise independent generator tables.
struct Expansion<'a> {
    graph: &'a mut Graph,
    limits: Limits,
    expanded: HashMap<NodeId, NodeId>,
}

enum ExpandedValue {
    Polynomial(Poly),
    Term(NodeId),
}

impl ExpandedValue {
    fn polynomial(self) -> Option<Poly> {
        match self {
            | Self::Polynomial(value) => Some(value),
            | Self::Term(_) => None,
        }
    }
}

/// Pending work and its inputs are owned by the traversal stack. A branch
/// retains just its current result while its next operand is converted.
enum ExpandStep {
    Visit(NodeId, usize),
    Fold(NodeId, usize, usize, Poly),
    Power(NodeId, u32),
    Atom(NodeId, usize, Vec<NodeId>),
    ExpandChild(NodeId, usize),
    SaveChild(NodeId),
}

impl Expansion<'_> {
    fn start(
        &self,
        steps: &mut Vec<ExpandStep>,
        scope: &mut ConversionScope,
        node: NodeId,
        depth: usize,
    ) -> Option<ExpandedValue> {
        if let Some(done) = scope.memo.values.get(&node) {
            return Some(ExpandedValue::Polynomial(done.clone()));
        }
        if let Some(number) = self.graph.number_of(node) {
            return Some(scope.remember(node, Poly::constant(number.clone())));
        }
        let op = self.graph.op(node);
        let children = self.graph.children(node);
        if op == core::ADD || op == core::MUL {
            let start = Poly::constant(Number::from(i64::from(op == core::MUL)));
            if let Some(&first) = children.first() {
                steps.push(ExpandStep::Fold(node, depth, 1, start));
                steps.push(ExpandStep::Visit(first, depth + 1));
                return None;
            }
            return Some(scope.remember(node, start));
        }
        if let [base, exp] = children
            && op == core::POW
            && let Some(exponent) = self
                .graph
                .number_of(*exp)
                .and_then(Number::to_i64)
                .and_then(|e| u32::try_from(e).ok())
                .filter(|&e| e <= self.limits.exponent)
        {
            steps.push(ExpandStep::Power(node, exponent));
            steps.push(ExpandStep::Visit(*base, depth + 1));
            return None;
        }
        if let Some(&first) = children.first() {
            steps.push(ExpandStep::Atom(
                node,
                depth,
                Vec::with_capacity(children.len()),
            ));
            steps.push(ExpandStep::ExpandChild(first, depth + 1));
            return None;
        }
        let index = scope.memo.index(self.graph, &mut scope.gens, node);
        Some(scope.remember(node, Poly::generator(index)))
    }

    fn convert(
        &mut self,
        node: NodeId,
        scopes: &mut Vec<ConversionScope>,
    ) -> Option<Poly> {
        const MAX_DEPTH: usize = 2_000;
        let mut steps = vec![ExpandStep::Visit(node, 0)];
        let mut result = None;
        while let Some(step) = steps.pop() {
            result = match step {
                | ExpandStep::Visit(node, depth) => {
                    if depth > MAX_DEPTH {
                        return None;
                    }
                    self.start(&mut steps, scopes.last_mut()?, node, depth)
                },
                | ExpandStep::Fold(node, depth, next, mut total) => {
                    let child = result?.polynomial()?;
                    if self.graph.op(node) == core::ADD {
                        for (mono, coefficient) in child.terms {
                            total.add_term(mono, Cow::Owned(coefficient));
                        }
                        if total.len() > self.limits.terms {
                            return None;
                        }
                    } else {
                        total = total.mul(&child, self.limits.terms)?;
                    }
                    if let Some(&child) = self.graph.children(node).get(next) {
                        steps.push(ExpandStep::Fold(node, depth, next + 1, total));
                        steps.push(ExpandStep::Visit(child, depth + 1));
                        None
                    } else {
                        Some(scopes.last_mut()?.remember(node, total))
                    }
                },
                | ExpandStep::Power(node, exponent) => {
                    let power = result?.polynomial()?.pow(exponent, self.limits.terms)?;
                    Some(scopes.last_mut()?.remember(node, power))
                },
                | ExpandStep::Atom(node, depth, mut expanded) => {
                    let ExpandedValue::Term(child) = result? else {
                        return None;
                    };
                    expanded.push(child);
                    let original = self.graph.children(node);
                    if let Some(&child) = original.get(expanded.len()) {
                        steps.push(ExpandStep::Atom(node, depth, expanded));
                        steps.push(ExpandStep::ExpandChild(child, depth + 1));
                        None
                    } else {
                        let atom = if expanded == original {
                            node
                        } else {
                            self.graph.try_node(self.graph.op(node), &expanded)?
                        };
                        let scope = scopes.last_mut()?;
                        let index = scope.memo.index(self.graph, &mut scope.gens, atom);
                        Some(scope.remember(node, Poly::generator(index)))
                    }
                },
                | ExpandStep::ExpandChild(node, depth) => {
                    if let Some(&expanded) = self.expanded.get(&node) {
                        Some(ExpandedValue::Term(expanded))
                    } else {
                        scopes.push(ConversionScope::default());
                        steps.push(ExpandStep::SaveChild(node));
                        steps.push(ExpandStep::Visit(node, depth));
                        None
                    }
                },
                | ExpandStep::SaveChild(node) => {
                    let child = result?.polynomial()?;
                    let scope = scopes.pop()?;
                    let expanded = to_term(self.graph, &scope.gens, &child);
                    self.expanded.insert(node, expanded);
                    Some(ExpandedValue::Term(expanded))
                },
            };
        }
        result?.polynomial()
    }
}

/// Builds the term for one monomial times a coefficient.
fn term_of(
    graph: &mut Graph,
    gens: &Gens,
    mono: &Mono,
    coeff: &Number,
) -> NodeId {
    let mut factors = Vec::with_capacity(mono.len().saturating_add(1));
    if !coeff.is_one() || mono.is_empty() {
        factors.push(graph.num(coeff.clone()));
    }
    for &(generator, exponent) in mono {
        let base = gens.node(generator).unwrap_or(NodeId::NONE);
        if exponent == 1 {
            factors.push(base);
        } else {
            let e = graph.int(i64::from(exponent));
            factors.push(graph.node(core::POW, &[base, e]));
        }
    }
    match factors.as_slice() {
        | [only] => *only,
        | _ => graph.node(core::MUL, &factors),
    }
}

/// Converts a polynomial back to a term in expanded form.
pub fn to_term(
    graph: &mut Graph,
    gens: &Gens,
    poly: &Poly,
) -> NodeId {
    let terms: Vec<NodeId> = poly
        .terms()
        .map(|(mono, coeff)| term_of(graph, gens, mono, coeff))
        .collect();
    match terms.as_slice() {
        | [] => graph.int(0),
        | [only] => *only,
        | _ => graph.node(core::ADD, &terms),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn expand(src: &str) -> String {
        let mut g = Graph::new();
        let node = g.parse(src).unwrap_or_else(|e| panic!("{e}"));
        let mut gens = Gens::default();
        let poly = from_term(&mut g, &mut gens, node, Limits::default())
            .unwrap_or_else(|| panic!("limit"));
        let out = to_term(&mut g, &gens, &poly);
        g.display(out)
    }

    #[test]
    fn expansion() {
        assert_eq!(expand("(x + 1)^2"), "x^2 + 2*x + 1");
        assert_eq!(expand("(x + y) * (x - y)"), "x^2 - y^2");
        assert_eq!(expand("(a + b)^3"), "a^3 + 3*a^2*b + 3*a*b^2 + b^3");
        assert_eq!(
            expand("(x + 1) * (x + 2) * (x + 3)"),
            "x^3 + 6*x^2 + 11*x + 6"
        );
        assert_eq!(expand("(x - 1)^2 - (x^2 - 2*x + 1)"), "0");
        assert_eq!(expand("(x/2 + 1/3)^2"), "1/4*x^2 + 1/3*x + 1/9");
    }

    #[test]
    fn non_polynomial_parts_are_generators() {
        assert_eq!(expand("(f(x) + 1)^2"), "f(x)^2 + 2*f(x) + 1");
        assert_eq!(expand("(x^(1/2) + 1)^2"), "(x^(1/2))^2 + 2*x^(1/2) + 1");
        assert_eq!(expand("(x + 1)^n * (x + 1)"), "x*(x + 1)^n + (x + 1)^n");
        assert_eq!(
            expand("f((x + 1)^2)"),
            "f(x^2 + 2*x + 1)",
            "expansion is deep"
        );
    }

    #[test]
    fn limits_are_enforced() {
        let mut g = Graph::new();
        let node = g
            .parse("(a + b + c + d + e)^40")
            .unwrap_or_else(|e| panic!("{e}"));
        let mut gens = Gens::default();
        assert!(
            from_term(
                &mut g,
                &mut gens,
                node,
                Limits {
                    terms: 1_000,
                    exponent: 256
                }
            )
            .is_none()
        );
        let node = g.parse("(a + b)^1000").unwrap_or_else(|e| panic!("{e}"));
        let poly = from_term(&mut g, &mut gens, node, Limits::default());
        assert!(
            poly.is_some_and(|p| p.len() == 1),
            "beyond the exponent limit the power is a generator"
        );
    }

    #[test]
    fn univariate_views() {
        let mut g = Graph::new();
        let node = g
            .parse("3*x^2*y + x*y^2 + 5*x + 7")
            .unwrap_or_else(|e| panic!("{e}"));
        let mut gens = Gens::default();
        let poly = from_term(&mut g, &mut gens, node, Limits::default()).unwrap_or_default();
        let x_node = g.sym("x");
        let x = gens.find(&g, x_node).unwrap_or(u32::MAX);
        assert_eq!(poly.degree_in(x), 2);
        assert_eq!(poly.total_degree(), 3);
        let coeffs = poly.coefficients_in(x);
        let shown: Vec<String> = coeffs
            .iter()
            .map(|c| {
                let t = to_term(&mut g, &gens, c);
                g.display(t)
            })
            .collect();
        assert_eq!(shown, vec!["7", "y^2 + 5", "3*y"]);
        assert!(poly.univariate_in(x).is_none());
        let d = poly.derivative(x);
        let t = to_term(&mut g, &gens, &d);
        assert_eq!(g.display(t), "6*x*y + y^2 + 5");
    }

    #[test]
    fn arithmetic_laws() {
        let x = Poly::generator(0);
        let y = Poly::generator(1);
        let one = Poly::constant(Number::from(1));
        let a = x.add(&one);
        let b = y.sub(&x);
        let cap = 1_000;
        let left = a.mul(&b, cap).and_then(|p| p.mul(&a, cap));
        let right = a.pow(2, cap).and_then(|p| p.mul(&b, cap));
        assert_eq!(left, right);
        assert!(a.sub(&a).is_zero());
        assert_eq!(a.pow(0, cap), Some(one));
        assert_eq!(a.scale(&Number::from(0)), Poly::zero());
        assert_eq!(
            Poly::from_univariate(0, &[Number::from(1), Number::from(1)]),
            a
        );
    }
}
