//! Tower-scoped memoization for polynomial GCD, square-free decomposition,
//! factorization, Laurent jets, and sub-RDE results.
//!
//! All cache keys are validated via `ensure_finished` / `check_polynomial`
//! before lookup or insertion so `Form::Unfinished(FieldError)` never silently
//! passes as zero, a unit, or a cached polynomial.

use std::collections::HashMap;
use std::hash::Hash;
use std::hash::Hasher;
use std::sync::Arc;
use std::sync::Mutex;

use super::Exact;
use super::Field;
use super::Form;
use super::Polynomial;
use super::Value;
use super::check_polynomial;

const MAX_CACHE_ENTRIES: usize = 512;

// Hash collisions are resolved by comparing each complete key in its bucket.
type Buckets<K, V> = HashMap<u64, Vec<(K, V)>>;
type Factors = Vec<(Polynomial, u32)>;
// The outer option denotes a cache miss. An entry can itself contain a
// negative answer without forcing another exact computation.
type Lookup<T> = Exact<Option<T>>;

#[derive(Default, Debug)]
pub(in crate::rules::calculus) struct TowerCache {
    gcd: Buckets<(Polynomial, Polynomial), Polynomial>,
    sqfree: Buckets<Polynomial, Factors>,
    factor: Buckets<(usize, Polynomial), Option<Factors>>,
    laurent_jet: Buckets<(usize, Value, usize), Option<Vec<Value>>>,
    sub_rde: Buckets<(usize, Value, Value), Option<Value>>,
}

pub(super) type SharedCache = Arc<Mutex<TowerCache>>;

pub(super) fn new_shared_cache() -> SharedCache {
    Arc::new(Mutex::new(TowerCache::default()))
}

fn hash_value(
    value: &Value,
    h: &mut impl Hasher,
) {
    match &value.0 {
        | Form::Rational(q) => {
            0u8.hash(h);
            q.numer().hash(h);
            q.denom().hash(h);
        },
        | Form::Fraction {
            field,
            numerator,
            denominator,
        } => {
            1u8.hash(h);
            field.ptr_id().hash(h);
            numerator.len().hash(h);
            for c in numerator {
                hash_value(c, h);
            }
            denominator.len().hash(h);
            for c in denominator {
                hash_value(c, h);
            }
        },
        | Form::Algebraic { field, coefficients } => {
            2u8.hash(h);
            field.ptr_id().hash(h);
            coefficients.len().hash(h);
            for c in coefficients {
                hash_value(c, h);
            }
        },
        | Form::Unfinished(_) => {
            3u8.hash(h);
        },
    }
}

fn hash_poly(poly: &[Value]) -> u64 {
    let mut h = std::collections::hash_map::DefaultHasher::new();
    poly.len().hash(&mut h);
    for v in poly {
        hash_value(v, &mut h);
    }
    h.finish()
}

fn hash_pair_poly(
    a: &[Value],
    b: &[Value],
) -> u64 {
    let mut h = std::collections::hash_map::DefaultHasher::new();
    a.len().hash(&mut h);
    for v in a {
        hash_value(v, &mut h);
    }
    b.len().hash(&mut h);
    for v in b {
        hash_value(v, &mut h);
    }
    h.finish()
}

fn hash_field_poly(
    field_id: usize,
    poly: &[Value],
) -> u64 {
    let mut h = std::collections::hash_map::DefaultHasher::new();
    field_id.hash(&mut h);
    poly.len().hash(&mut h);
    for v in poly {
        hash_value(v, &mut h);
    }
    h.finish()
}

fn hash_field_pair_value(
    field_id: usize,
    a: &Value,
    b: &Value,
) -> u64 {
    let mut h = std::collections::hash_map::DefaultHasher::new();
    field_id.hash(&mut h);
    hash_value(a, &mut h);
    hash_value(b, &mut h);
    h.finish()
}

fn hash_jet_key(
    field_id: usize,
    value: &Value,
    order: usize,
) -> u64 {
    let mut h = std::collections::hash_map::DefaultHasher::new();
    field_id.hash(&mut h);
    hash_value(value, &mut h);
    order.hash(&mut h);
    h.finish()
}

impl TowerCache {
    pub(super) fn get_gcd(
        &self,
        a: &[Value],
        b: &[Value],
    ) -> Exact<Option<Polynomial>> {
        check_polynomial(a)?;
        check_polynomial(b)?;
        let key = hash_pair_poly(a, b);
        Ok(self.gcd.get(&key).and_then(|bucket| {
            bucket
                .iter()
                .find(|((ka, kb), _)| ka.as_slice() == a && kb.as_slice() == b)
                .map(|(_, res)| res.clone())
        }))
    }

    pub(super) fn insert_gcd(
        &mut self,
        a: Polynomial,
        b: Polynomial,
        res: Polynomial,
    ) -> Exact<()> {
        check_polynomial(&a)?;
        check_polynomial(&b)?;
        check_polynomial(&res)?;
        if self.gcd.len() >= MAX_CACHE_ENTRIES {
            self.gcd.clear();
        }
        let key = hash_pair_poly(&a, &b);
        self.gcd.entry(key).or_default().push(((a, b), res));
        Ok(())
    }

    pub(super) fn get_sqfree(
        &self,
        poly: &[Value],
    ) -> Exact<Option<Vec<(Polynomial, u32)>>> {
        check_polynomial(poly)?;
        let key = hash_poly(poly);
        Ok(self.sqfree.get(&key).and_then(|bucket| {
            bucket
                .iter()
                .find(|(k, _)| k.as_slice() == poly)
                .map(|(_, res)| res.clone())
        }))
    }

    pub(super) fn insert_sqfree(
        &mut self,
        poly: Polynomial,
        res: Vec<(Polynomial, u32)>,
    ) -> Exact<()> {
        check_polynomial(&poly)?;
        for (factor, _) in &res {
            check_polynomial(factor)?;
        }
        if self.sqfree.len() >= MAX_CACHE_ENTRIES {
            self.sqfree.clear();
        }
        let key = hash_poly(&poly);
        self.sqfree.entry(key).or_default().push((poly, res));
        Ok(())
    }

    pub(super) fn get_factor(
        &self,
        field: &Field,
        poly: &[Value],
    ) -> Lookup<Option<Factors>> {
        check_polynomial(poly)?;
        let fid = field.ptr_id();
        let key = hash_field_poly(fid, poly);
        Ok(self.factor.get(&key).and_then(|bucket| {
            bucket
                .iter()
                .find(|((id, k), _)| *id == fid && k.as_slice() == poly)
                .map(|(_, res)| res.clone())
        }))
    }

    pub(super) fn insert_factor(
        &mut self,
        field: &Field,
        poly: Polynomial,
        res: Option<Vec<(Polynomial, u32)>>,
    ) -> Exact<()> {
        check_polynomial(&poly)?;
        if let Some(factors) = &res {
            for (factor, _) in factors {
                check_polynomial(factor)?;
            }
        }
        if self.factor.len() >= MAX_CACHE_ENTRIES {
            self.factor.clear();
        }
        let fid = field.ptr_id();
        let key = hash_field_poly(fid, &poly);
        self.factor.entry(key).or_default().push(((fid, poly), res));
        Ok(())
    }

    #[allow(dead_code, reason = "retained for diagnostics, verification, or tests")]
    pub(super) fn get_laurent_jet(
        &self,
        field: &Field,
        value: &Value,
        order: usize,
    ) -> Lookup<Option<Vec<Value>>> {
        value.ensure_finished()?;
        let fid = field.ptr_id();
        let key = hash_jet_key(fid, value, order);
        Ok(self.laurent_jet.get(&key).and_then(|bucket| {
            bucket
                .iter()
                .find(|((id, kv, ko), _)| *id == fid && kv == value && *ko == order)
                .map(|(_, res)| res.clone())
        }))
    }

    #[allow(dead_code, reason = "retained for diagnostics, verification, or tests")]
    pub(super) fn insert_laurent_jet(
        &mut self,
        field: &Field,
        value: Value,
        order: usize,
        res: Option<Vec<Value>>,
    ) -> Exact<()> {
        value.ensure_finished()?;
        if let Some(coeffs) = &res {
            check_polynomial(coeffs)?;
        }
        if self.laurent_jet.len() >= MAX_CACHE_ENTRIES {
            self.laurent_jet.clear();
        }
        let fid = field.ptr_id();
        let key = hash_jet_key(fid, &value, order);
        self.laurent_jet
            .entry(key)
            .or_default()
            .push(((fid, value, order), res));
        Ok(())
    }

    pub(super) fn get_sub_rde(
        &self,
        field: &Field,
        multiplier: &Value,
        rhs: &Value,
    ) -> Lookup<Option<Value>> {
        multiplier.ensure_finished()?;
        rhs.ensure_finished()?;
        let fid = field.ptr_id();
        let key = hash_field_pair_value(fid, multiplier, rhs);
        Ok(self.sub_rde.get(&key).and_then(|bucket| {
            bucket
                .iter()
                .find(|((id, km, kr), _)| *id == fid && km == multiplier && kr == rhs)
                .map(|(_, res)| res.clone())
        }))
    }

    pub(super) fn insert_sub_rde(
        &mut self,
        field: &Field,
        multiplier: Value,
        rhs: Value,
        res: Option<Value>,
    ) -> Exact<()> {
        multiplier.ensure_finished()?;
        rhs.ensure_finished()?;
        if let Some(sol) = &res {
            sol.ensure_finished()?;
        }
        if self.sub_rde.len() >= MAX_CACHE_ENTRIES {
            self.sub_rde.clear();
        }
        let fid = field.ptr_id();
        let key = hash_field_pair_value(fid, &multiplier, &rhs);
        self.sub_rde
            .entry(key)
            .or_default()
            .push(((fid, multiplier, rhs), res));
        Ok(())
    }
}
