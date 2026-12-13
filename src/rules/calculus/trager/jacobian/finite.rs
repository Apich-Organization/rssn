//! Finite extensions used by the point counter. Elements are encoded as
//! base-`p` digits in the polynomial basis of a verified irreducible modulus.

#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    reason = "finite-field element sizes and polynomial work buffers are bounded before arithmetic"
)]

use crate::kernels::modular::Barrett;
use num_integer::Integer;

use super::Budget;
use super::Error;

pub(super) struct Field {
    arith: Barrett,
    // The monic leading coefficient is implicit. Empty for the prime field.
    modulus: Vec<u64>,
    size: u64,
}

impl Field {
    // Called after the characteristic has been proved prime.
    pub(super) const fn prime(arith: Barrett) -> Self {
        Self {
            arith,
            modulus: Vec::new(),
            size: arith.modulus(),
        }
    }

    pub(super) fn from_irreducible(
        prime: &Self,
        poly: &[u64],
        budget: &mut Budget,
    ) -> Result<Self, Error> {
        let degree = poly.len().checked_sub(1).ok_or(Error::NotGoodReduction)?;
        let size = extension_size(prime, degree)?;
        if poly.last() != Some(&1)
            || degree == 0
            || poly.iter().any(|&value| value >= prime.size)
            || !irreducible(prime, poly, budget)?
        {
            return Err(Error::NotGoodReduction);
        }
        if degree == 1 {
            return Ok(Self::prime(prime.arith));
        }
        Ok(Self {
            arith: prime.arith,
            modulus: poly[..degree].to_vec(),
            size,
        })
    }

    pub(super) fn extension(
        prime: &Self,
        degree: usize,
        budget: &mut Budget,
    ) -> Result<Self, Error> {
        let size = extension_size(prime, degree)?;
        if degree == 1 {
            return Ok(Self::prime(prime.arith));
        }
        let mut poly = vec![0; degree + 1];
        poly[degree] = 1;
        for candidate in 1..size {
            if candidate.is_multiple_of(prime.size) {
                continue;
            }
            budget.spend(1)?;
            decode(candidate, prime.size, &mut poly[..degree]);
            if irreducible(prime, &poly, budget)? {
                return Ok(Self {
                    arith: prime.arith,
                    modulus: poly[..degree].to_vec(),
                    size,
                });
            }
        }
        // Every finite field has a monic irreducible polynomial of this degree.
        Err(Error::Arithmetic)
    }

    pub(super) const fn size(&self) -> u64 {
        self.size
    }

    pub(super) const fn basis_generator(
        &self,
        polynomial: &[u64],
    ) -> u64 {
        if self.modulus.is_empty() {
            self.arith.neg(polynomial[0])
        } else {
            self.arith.modulus() // the digit vector (0, 1, 0, ...)
        }
    }

    pub(super) fn root(
        &self,
        poly: &[u64],
        budget: &mut Budget,
    ) -> Result<u64, Error> {
        if let [constant, 1] = poly {
            return Ok(self.arith.neg(*constant));
        }
        for candidate in 0..self.size {
            budget.spend(1)?;
            if self.evaluate(poly, candidate) == 0 {
                return Ok(candidate);
            }
        }
        // The target field was constructed in a degree divisible by deg(poly).
        Err(Error::Arithmetic)
    }

    pub(super) fn embed(
        &self,
        prime: &Self,
        mut value: u64,
        root: u64,
    ) -> u64 {
        // Expand the decoded power-basis coordinates at the target root.
        let mut result = 0;
        let mut power = 1;
        while value != 0 {
            result = self.add(result, self.mul(value % prime.size, power));
            value /= prime.size;
            if value != 0 {
                power = self.mul(power, root);
            }
        }
        result
    }

    pub(super) fn evaluate(
        &self,
        poly: &[u64],
        value: u64,
    ) -> u64 {
        poly.iter()
            .rev()
            .fold(0, |acc, &coef| self.add(self.mul(acc, value), coef))
    }

    /// Counts roots of T^rank-value using cyclicity of F*.
    pub(super) fn nth_roots(
        &self,
        value: u64,
        rank: u64,
    ) -> u64 {
        if value == 0 {
            return 1;
        }
        let width = (self.size - 1).gcd(&rank);
        if width == 1 || self.pow(value, (self.size - 1) / width) == 1 {
            width
        } else {
            0
        }
    }

    fn for_each_full_orbit(
        &self,
        budget: &mut Budget,
        mut emit: impl FnMut(u64, &mut Budget) -> Result<(), Error>,
    ) -> Result<u64, Error> {
        let normal = self.normal_basis(budget)?;
        let p = self.arith.modulus();
        let alphabet = usize::try_from(p).map_err(|_| Error::Budget)?;
        let width = normal.len().checked_mul(alphabet).ok_or(Error::Budget)?;
        budget.spend(u64::try_from(width).map_err(|_| Error::Budget)?)?;
        let digits: Vec<_> = normal
            .iter()
            .map(|&basis| {
                let mut next = 0;
                (0..alphabet)
                    .map(|_| {
                        let value = next;
                        next = self.add(next, basis);
                        value
                    })
                    .collect::<Vec<_>>()
            })
            .collect();
        let mut word = vec![0; normal.len() + 1];
        let mut representatives = 0_u64;
        visit_primitive_necklaces(p, &mut word, 1, 1, &mut |word| {
            let point = word.iter().zip(&digits).fold(0, |sum, (&digit, column)| {
                self.add(sum, column[digit as usize])
            });
            emit(point, budget)?;
            representatives = representatives.checked_add(1).ok_or(Error::Budget)?;
            Ok(())
        })?;
        Ok(representatives)
    }

    fn normal_basis(
        &self,
        budget: &mut Budget,
    ) -> Result<Vec<u64>, Error> {
        let degree = self.modulus.len().max(1);
        let mut conjugates = vec![0; degree];
        let mut rows = vec![vec![0; degree]; degree];
        for candidate in 1..self.size {
            let work = u64::try_from(degree).map_err(|_| Error::Budget)?;
            budget.spend(work)?;
            let mut element = candidate;
            for (value, row) in conjugates.iter_mut().zip(&mut rows) {
                *value = element;
                decode(element, self.arith.modulus(), row);
                element = self.pow(element, self.arith.modulus());
            }
            if self.conjugates_span(&mut rows)? {
                return Ok(conjugates);
            }
        }
        Err(Error::Arithmetic)
    }

    fn conjugates_span(
        &self,
        rows: &mut [Vec<u64>],
    ) -> Result<bool, Error> {
        for column in 0..rows.len() {
            let Some(pivot) = (column..rows.len()).find(|&r| rows[r][column] != 0) else {
                return Ok(false);
            };
            rows.swap(column, pivot);
            let (before, below) = rows.split_at_mut(column + 1);
            let row = &before[column];
            for target in below.iter_mut().filter(|target| target[column] != 0) {
                let scale = self
                    .arith
                    .div(target[column], row[column])
                    .ok_or(Error::Arithmetic)?;
                for (value, &coefficient) in target[column..].iter_mut().zip(&row[column..]) {
                    *value = self.arith.sub(*value, self.arith.mul(scale, coefficient));
                }
            }
        }
        Ok(true)
    }

    const fn add(
        &self,
        mut a: u64,
        mut b: u64,
    ) -> u64 {
        let p = self.arith.modulus();
        if self.modulus.is_empty() {
            return self.arith.add(a, b);
        }
        let mut result = 0;
        let mut place = 1;
        while a != 0 || b != 0 {
            result += place * self.arith.add(a % p, b % p);
            a /= p;
            b /= p;
            place *= p;
        }
        result
    }

    const fn sub(
        &self,
        mut a: u64,
        mut b: u64,
    ) -> u64 {
        let p = self.arith.modulus();
        if self.modulus.is_empty() {
            return self.arith.sub(a, b);
        }
        let mut result = 0;
        let mut place = 1;
        while a != 0 || b != 0 {
            result += place * self.arith.sub(a % p, b % p);
            a /= p;
            b /= p;
            place *= p;
        }
        result
    }

    fn mul(
        &self,
        a: u64,
        b: u64,
    ) -> u64 {
        const DIGITS: usize = u64::BITS as usize;
        if self.modulus.is_empty() {
            return self.arith.mul(a, b);
        }
        if a == 0 || b == 0 {
            return 0;
        }
        let degree = self.modulus.len();
        let p = self.arith.modulus();
        // p^degree fits u64, so degree < u64::BITS. Avoid allocating here,
        // since this runs for each character evaluation in the point count.
        let mut a_digits = [0; DIGITS];
        let mut b_digits = [0; DIGITS];
        let mut product = [0; 2 * DIGITS];
        decode(a, p, &mut a_digits[..degree]);
        decode(b, p, &mut b_digits[..degree]);
        for (i, &left) in a_digits[..degree].iter().enumerate() {
            if left == 0 {
                continue;
            }
            for (j, &right) in b_digits[..degree].iter().enumerate() {
                product[i + j] = self.arith.add(product[i + j], self.arith.mul(left, right));
            }
        }
        for i in (degree..2 * degree - 1).rev() {
            let leading = product[i];
            if leading == 0 {
                continue;
            }
            for (j, &coef) in self.modulus.iter().enumerate() {
                let slot = &mut product[i - degree + j];
                *slot = self.arith.sub(*slot, self.arith.mul(leading, coef));
            }
        }
        product[..degree]
            .iter()
            .rev()
            .fold(0, |acc, &digit| acc * p + digit)
    }

    fn pow(
        &self,
        mut value: u64,
        mut exponent: u64,
    ) -> u64 {
        if self.modulus.is_empty() {
            return self.arith.pow(value, exponent);
        }
        let mut result = 1;
        while exponent != 0 {
            if exponent & 1 == 1 {
                result = self.mul(result, value);
            }
            exponent >>= 1;
            if exponent != 0 {
                value = self.mul(value, value);
            }
        }
        result
    }
}

fn decode(
    mut code: u64,
    prime: u64,
    digits: &mut [u64],
) {
    for digit in digits {
        *digit = code % prime;
        code /= prime;
    }
}

fn extension_size(
    prime: &Field,
    degree: usize,
) -> Result<u64, Error> {
    let power = u32::try_from(degree).map_err(|_| Error::Budget)?;
    prime.size.checked_pow(power).ok_or(Error::Budget)
}

pub(super) fn derivative(
    field: &Field,
    poly: &[u64],
) -> Vec<u64> {
    let p = field.arith.modulus();
    trim(
        poly.iter()
            .enumerate()
            .skip(1)
            .map(|(index, &coef)| field.mul((index as u64) % p, coef))
            .collect(),
    )
}

pub(super) fn coprime(
    field: &Field,
    left: &[u64],
    right: &[u64],
) -> Result<bool, Error> {
    let mut left = trim(left.to_vec());
    let mut right = trim(right.to_vec());
    while !right.is_empty() {
        if right.len() == 1 {
            return Ok(true);
        }
        let next = remainder(field, left, &right)?;
        left = right;
        right = next;
    }
    Ok(left.len() == 1)
}

pub(super) fn remainder(
    field: &Field,
    mut dividend: Vec<u64>,
    divisor: &[u64],
) -> Result<Vec<u64>, Error> {
    let &leading = divisor
        .last()
        .filter(|&&value| value != 0)
        .ok_or(Error::Arithmetic)?;
    let inverse = if leading == 1 {
        1
    } else {
        field.pow(leading, field.size - 2)
    };
    while dividend.len() >= divisor.len() {
        let shift = dividend.len() - divisor.len();
        let scale = field.mul(dividend[dividend.len() - 1], inverse);
        for (slot, &coefficient) in dividend[shift..].iter_mut().zip(divisor) {
            *slot = field.sub(*slot, field.mul(scale, coefficient));
        }
        dividend = trim(dividend);
    }
    Ok(dividend)
}

fn trim(mut poly: Vec<u64>) -> Vec<u64> {
    while poly.last() == Some(&0) {
        poly.pop();
    }
    poly
}

fn multiply_mod(
    field: &Field,
    a: &[u64],
    b: &[u64],
    modulus: &[u64],
) -> Result<Vec<u64>, Error> {
    if a.is_empty() || b.is_empty() {
        return Ok(Vec::new());
    }
    let mut result = vec![0; a.len() + b.len() - 1];
    for (i, &left) in a.iter().enumerate() {
        for (slot, &right) in result[i..].iter_mut().zip(b) {
            *slot = field.add(*slot, field.mul(left, right));
        }
    }
    remainder(field, result, modulus)
}

fn frobenius(
    field: &Field,
    input: &[u64],
    modulus: &[u64],
) -> Result<Vec<u64>, Error> {
    let mut exponent = field.size;
    let mut power = input.to_vec();
    let mut out = vec![1];
    while exponent != 0 {
        if exponent & 1 == 1 {
            out = multiply_mod(field, &out, &power, modulus)?;
        }
        exponent >>= 1;
        if exponent != 0 {
            power = multiply_mod(field, &power, &power, modulus)?;
        }
    }
    Ok(out)
}

/// Counts distinct roots in this field, including over a nonsplit
/// residue field of a number-field prime.
pub(super) fn root_count(
    field: &Field,
    polynomial: &[u64],
) -> Result<u64, Error> {
    if polynomial.last() != Some(&1) {
        return Err(Error::Arithmetic);
    }
    let image = frobenius(field, &[0, 1], polynomial)?;
    frobenius_root_count(field, polynomial, &image)
}

/// Count the fibers over closed points of the base once. A degree-e point
/// occurs e times over F_(p^n) exactly when e divides n. In F_(p^e)[Y],
/// gcd(P, Y^(p^n)-Y) counts the points above each of those embeddings.
pub(super) fn projective_fiber_counts(
    prime: &Field,
    coefficients: &[Vec<u64>],
    leading: &[u64],
    genus: usize,
    budget: &mut Budget,
) -> Result<Vec<u64>, Error> {
    if !prime.modulus.is_empty() {
        return Err(Error::Arithmetic);
    }
    let mut counts = vec![0; genus];
    if genus == 0 {
        return Ok(counts);
    }
    add_fiber_counts(prime, leading, 1, &mut counts, budget)?;
    let mut exact_degrees = Vec::<u64>::with_capacity(genus);
    for e in 1..=genus {
        let field = Field::extension(prime, e, budget)?;
        let mut fiber = vec![0; coefficients.len()];
        let representatives = field.for_each_full_orbit(budget, |point, budget| {
            for (slot, polynomial) in fiber.iter_mut().zip(coefficients) {
                *slot = field.evaluate(polynomial, point);
            }
            add_fiber_counts(&field, &fiber, e, &mut counts, budget)
        })?;
        let e_u64 = u64::try_from(e).map_err(|_| Error::Budget)?;
        let represented = representatives.checked_mul(e_u64).ok_or(Error::Budget)?;
        let expected = exact_degrees
            .iter()
            .enumerate()
            .filter(|(index, _)| e.is_multiple_of(index + 1))
            .try_fold(field.size(), |total, (_, subfield)| {
                total.checked_sub(*subfield).ok_or(Error::Arithmetic)
            })?;
        if represented != expected {
            return Err(Error::Arithmetic);
        }
        exact_degrees.push(represented);
    }
    Ok(counts)
}

fn add_fiber_counts(
    field: &Field,
    polynomial: &[u64],
    degree: usize,
    counts: &mut [u64],
    budget: &mut Budget,
) -> Result<(), Error> {
    if polynomial.last().is_none_or(|&leading| leading != 1) {
        return Err(Error::Arithmetic);
    }
    let width = u64::try_from(polynomial.len()).map_err(|_| Error::Budget)?;
    let multiplicity = u64::try_from(degree).map_err(|_| Error::Budget)?;
    let mut image = vec![0, 1];
    for points in counts.iter_mut().skip(degree - 1).step_by(degree) {
        // Count actual fiber/Frobenius jobs, including their budget checkpoint.
        budget.spend(width)?;
        image = frobenius(field, &image, polynomial)?;
        let roots = frobenius_root_count(field, polynomial, &image)?;
        let contribution = multiplicity.checked_mul(roots).ok_or(Error::Budget)?;
        *points = points.checked_add(contribution).ok_or(Error::Budget)?;
    }
    Ok(())
}

fn frobenius_root_count(
    field: &Field,
    polynomial: &[u64],
    image: &[u64],
) -> Result<u64, Error> {
    let mut left = polynomial.to_vec();
    let mut right = image.to_vec();
    right.resize(right.len().max(2), 0);
    right[1] = field.sub(right[1], 1);
    right = trim(right);
    while !right.is_empty() {
        let next = remainder(field, left, &right)?;
        left = right;
        right = next;
    }
    u64::try_from(left.len() - 1).map_err(|_| Error::Budget)
}

/// Visit the lexicographically least word in every primitive cyclic orbit.
/// In a normal basis these are exactly the field elements of degree equal
/// to the word length, one for each Frobenius orbit.
fn visit_primitive_necklaces(
    alphabet: u64,
    word: &mut [u64],
    index: usize,
    period: usize,
    emit: &mut impl FnMut(&[u64]) -> Result<(), Error>,
) -> Result<(), Error> {
    if index == word.len() {
        if period == word.len() - 1 {
            emit(&word[1..])?;
        }
        return Ok(());
    }
    let repeating = word[index - period];
    word[index] = repeating;
    visit_primitive_necklaces(alphabet, word, index + 1, period, emit)?;
    for digit in (repeating + 1)..alphabet {
        word[index] = digit;
        visit_primitive_necklaces(alphabet, word, index + 1, index, emit)?;
    }
    Ok(())
}

/// The factor degrees that can obstruct irreducibility include one at most
/// floor(n/2). Each degree i is tested by gcd with X^(p^i)-X. The final
/// Frobenius identity also rules out repeated factors.
fn irreducible(
    prime: &Field,
    poly: &[u64],
    budget: &mut Budget,
) -> Result<bool, Error> {
    let degree = poly.len() - 1;
    if degree == 1 {
        return Ok(true);
    }
    if poly[0] == 0 {
        return Ok(false);
    }
    let x = vec![0, 1];
    let mut image = x.clone();
    for k in 1..=degree {
        budget.spend(1)?;
        image = frobenius(prime, &image, poly)?;
        if k <= degree / 2 {
            let mut diff = image.clone();
            diff.resize(diff.len().max(2), 0);
            diff[1] = prime.sub(diff[1], 1);
            if !coprime(prime, poly, &diff)? {
                return Ok(false);
            }
        }
    }
    Ok(image == x)
}
