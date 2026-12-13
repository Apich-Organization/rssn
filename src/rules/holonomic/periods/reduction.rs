//! Polynomial transport, reduction at infinity, and the first dependence
//! among the successive derivatives, including their boundary coordinates.

use super::Error;
use super::Limits;
use super::Operator;
use super::Plan;
use super::Polynomial;
use super::RatFn;
use super::Ring;
use super::Step;
use super::Weight;
use super::algebra::scalar;
use super::algebra::trim;
use super::checkpoint;

impl Plan {
    /// Compute the horizontal lift once for every amplitude and contour.
    ///
    /// # Errors
    /// Rejects inconsistent logarithmic derivatives, zero denominators,
    /// obstructions to polynomial transport, cancellation or exhausted limits.
    pub fn new(
        weight: &Weight,
        limits: Limits,
    ) -> Result<Self, Error> {
        let ring = Ring(limits);
        let b = ring.input(&weight.denominator)?;
        if b.is_empty() {
            return Err(Error::ZeroDenominator);
        }
        let a = ring.input(&weight.dx)?;
        let t = ring.input(&weight.dt)?;
        // Cancel common factors even if a product of weights introduced a
        // repeated base. Reuse the Bezout coefficient as the modular inverse.
        let (g, inverse) = ring.bezout(&a, &b)?;
        let (dt, rem) = ring.divrem(&t, &g)?;
        if !rem.is_empty() {
            return Err(Error::NoLift);
        }
        let weight = Weight {
            denominator: ring.exact(&b, &g)?,
            dx: ring.exact(&a, &g)?,
            dt,
        };
        let b = &weight.denominator;
        let a = &weight.dx;
        let t = &weight.dt;
        // Flatness: (A_t - T_x) B = A B_t - T B_x.
        let bx = ring.dx(b)?;
        let lhs = ring.mul(&ring.sub(&ring.dt(a)?, &ring.dx(t)?)?, b)?;
        let rhs = ring.sub(&ring.mul(a, &ring.dt(b)?)?, &ring.mul(t, &bx)?)?;
        if lhs != rhs {
            return Err(Error::NotFlat);
        }
        let lift = if b.len() == 1 {
            Vec::new()
        } else {
            let residue = ring.divrem(t, b)?.1;
            ring.divrem(&ring.mul(&inverse, &residue)?, b)?.1
        };
        let quotient = ring.exact(&ring.sub(t, &ring.mul(a, &lift)?)?, b)?;
        let drift = ring.sub(&quotient, &ring.dx(&lift)?)?;
        let mut infinity = bx;
        ring.axpy(&mut infinity, &scalar(1), 0, a)?;
        Ok(Self {
            ring,
            weight,
            lift,
            drift,
            infinity,
        })
    }

    /// Remove images of C ↦ B C' + (B' + A) C. For x^m, the generic
    /// output degree is m+s, where s=max(deg B - 1, deg A). At the single
    /// possible indicial zero retain that coordinate. No division at a
    /// resonance or false assertion about minimality is required.
    pub(super) fn reduce(
        &self,
        mut remainder: Polynomial,
        mut primitive: Polynomial,
    ) -> Result<Step, Error> {
        let ring = self.ring;
        let b = &self.weight.denominator;
        // width = s+1 also covers the untwisted case s=-1.
        let width = b.len().saturating_sub(1).max(self.weight.dx.len());
        let mut correction = Vec::new();
        for n in (0..remainder.len()).rev() {
            checkpoint()?;
            let Some(m) = n
                .checked_add(1)
                .and_then(|length| length.checked_sub(width))
            else {
                break;
            };
            let Some(top) = remainder.get(n).filter(|c| !c.is_zero()) else {
                continue;
            };
            let mut lead = if self.infinity.len() == width && width > 0 {
                self.infinity.last().ok_or(Error::Inconsistent)?.clone()
            } else {
                RatFn::zero()
            };
            if b.len().saturating_sub(1) == width && m != 0 {
                lead = ring.plus(
                    &lead,
                    &ring.times(&scalar(m), b.last().ok_or(Error::Inconsistent)?)?,
                )?;
            }
            if lead.is_zero() {
                continue;
            }
            let scale = ring.quotient(top, &lead)?;
            ring.axpy(&mut correction, &scale, m, &[scalar(1)])?;
            ring.axpy(&mut remainder, &scale.neg(), m, &self.infinity)?;
            if m > 0 {
                ring.axpy(
                    &mut remainder,
                    &ring.times(&scale.neg(), &scalar(m))?,
                    m.saturating_sub(1),
                    b,
                )?;
            }
        }
        ring.axpy(&mut primitive, &scalar(1), 0, &ring.mul(b, &correction)?)?;
        Ok(Step { remainder, primitive })
    }

    pub(super) fn advance(
        &self,
        p: &[RatFn],
    ) -> Result<Step, Error> {
        let ring = self.ring;
        let mut next = ring.sub(&ring.dt(p)?, &ring.mul(&self.lift, &ring.dx(p)?)?)?;
        ring.axpy(&mut next, &scalar(1), 0, &ring.mul(&self.drift, p)?)?;
        self.reduce(next, ring.mul(&self.lift, p)?)
    }
}

/// Each stored row has a unit pivot and zero entries at prior pivots.
/// Its witness expresses it as a linear combination of unreduced jets.
struct Row {
    pivot: usize,
    vector: Polynomial,
    witness: Polynomial,
}

#[derive(Default)]
pub(super) struct Basis(Vec<Row>);

impl Basis {
    pub(super) fn insert(
        &mut self,
        ring: Ring,
        mut vector: Polynomial,
    ) -> Result<Option<Operator>, Error> {
        trim(&mut vector);
        let mut witness = vec![RatFn::zero(); self.0.len()];
        witness.push(scalar(1));
        for row in &self.0 {
            checkpoint()?;
            let Some(c) = vector
                .get(row.pivot)
                .filter(|v| !v.is_zero())
                .map(RatFn::neg)
            else {
                continue;
            };
            // These are coordinates, so their dimension is independent of
            // the x-degree bound used in the polynomial reduction.
            for (dest, src) in [(&mut vector, &row.vector), (&mut witness, &row.witness)] {
                if dest.len() < src.len() {
                    dest.resize_with(src.len(), RatFn::zero);
                }
                for (u, v) in dest.iter_mut().zip(src) {
                    if !v.is_zero() {
                        *u = ring.plus(u, &ring.times(&c, v)?)?;
                    }
                }
            }
        }
        let Some((pivot, scale)) = vector
            .iter()
            .enumerate()
            .filter(|(_, v)| !v.is_zero())
            .min_by_key(|(_, v)| v.num.len().saturating_add(v.den.len()))
        else {
            return ring.operator(&witness).map(Some);
        };
        let scale = scale.clone();
        for x in vector.iter_mut().chain(&mut witness) {
            if !x.is_zero() {
                *x = ring.quotient(x, &scale)?;
            }
        }
        self.0.push(Row {
            pivot,
            vector,
            witness,
        });
        Ok(None)
    }
}
