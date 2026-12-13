//! Rational solutions of `y' + a*y = b` over `Q(x)` and `Q(i)(x)`.
//!
//! The finite pole and infinity bounds are the rational differential equation
//! reduction of Bronstein, Symbolic Integration I, §§6.1–6.5. A pole of `y`
//! can only occur at a pole of `a` or `b`. Dominant valuations determine its
//! order except for a simple pole of `a`, where cancellation is possible at
//! exactly one order given by the residue. With the resulting universal
//! denominator, the polynomial system has strictly ordered leading columns
//! apart from at most one resonance. Eliminate those columns without building
//! a dense matrix.

use num_complex::Complex;
use num_traits::Signed;
use num_traits::ToPrimitive;

use super::Q;
use super::elem::Coeff;
use super::poly as field_poly;
use super::solve::solve_field;
use crate::rules::calculus::algebraic_field::Frac;
use crate::rules::calculus::algebraic_field::div_exact;
use crate::rules::calculus::algebraic_field::inverse_mod;
use crate::rules::calculus::algebraic_field::pow;
use crate::rules::calculus::algebraic_field::rem;
use crate::rules::poly::univariate as poly;
use crate::rules::poly::univariate::QPoly;

/// Failure to finish computing the pole bounds or solve within the budget.
/// The inner `None` instead denotes an inconsistent polynomial system with
/// all possible denominators and degrees accounted for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum RdeError {
    Budget,
    Arithmetic,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub(in crate::rules::calculus) struct RationalInconsistency {
    slope: Frac,
    rhs: Frac,
    weights: Vec<Q>,
}

impl RationalInconsistency {
    pub(super) fn prove(
        slope: Frac,
        rhs: Frac,
        max_degree: usize,
    ) -> Option<Self> {
        let (_, equation) = rational_equation(&slope, &rhs, max_degree).ok()?;
        let weights = equation.inconsistency().ok()??;
        Some(Self { slope, rhs, weights })
    }

    pub(super) fn check(
        &self,
        slope: &Frac,
        rhs: &Frac,
        max_degree: usize,
    ) -> bool {
        *slope == self.slope
            && *rhs == self.rhs
            && rational_equation(slope, rhs, max_degree)
                .is_ok_and(|(_, equation)| equation.check_inconsistency(&self.weights))
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub(in crate::rules::calculus) struct FourierInconsistency {
    phase: Frac,
    real: Frac,
    imag: Frac,
    weights: Vec<Complex<Q>>,
}

impl FourierInconsistency {
    pub(super) fn prove(
        phase: Frac,
        real: Frac,
        imag: Frac,
        max_degree: usize,
    ) -> Option<Self> {
        let rhs_degree = degree_at_infinity(&real).max(degree_at_infinity(&imag))?;
        let (_, equation) =
            gaussian_equation(&Frac::zero(), &phase, &real, &imag, rhs_degree, max_degree).ok()?;
        let weights = equation.inconsistency().ok()??;
        Some(Self {
            phase,
            real,
            imag,
            weights,
        })
    }

    pub(super) fn check(
        &self,
        phase: &Frac,
        real: &Frac,
        imag: &Frac,
        max_degree: usize,
    ) -> bool {
        if *phase != self.phase || *real != self.real || *imag != self.imag {
            return false;
        }
        let Some(rhs_degree) = degree_at_infinity(real).max(degree_at_infinity(imag)) else {
            return false;
        };
        gaussian_equation(&Frac::zero(), phase, real, imag, rhs_degree, max_degree)
            .is_ok_and(|(_, equation)| equation.check_inconsistency(&self.weights))
    }
}

/// Solves `y' + a*y = b`. A returned solution is checked against the original
/// rational functions, including after clearing denominators.
pub(super) fn solve(
    a: &Frac,
    b: &Frac,
    max_degree: usize,
) -> Result<Option<Frac>, RdeError> {
    if b.is_zero() {
        return Ok(Some(Frac::zero()));
    }
    let (den, equation) = rational_equation(a, b, max_degree)?;
    let Some(num) = equation.solve()? else {
        return Ok(None);
    };
    let found = Frac::new(&num, &den).ok_or(RdeError::Arithmetic)?;
    let check = found
        .derivative()
        .and_then(|derivative| derivative.add(&a.mul(&found)?))
        .ok_or(RdeError::Arithmetic)?;
    if check == *b {
        Ok(Some(found))
    } else {
        Err(RdeError::Arithmetic)
    }
}

fn rational_equation(
    a: &Frac,
    b: &Frac,
    max_degree: usize,
) -> Result<(QPoly, PolynomialEquation<Q>), RdeError> {
    if [&a.num, &a.den, &b.num, &b.den]
        .iter()
        .any(|poly| poly.len().saturating_sub(1) > max_degree)
    {
        return Err(RdeError::Budget);
    }
    let den = denominator(a, &b.den, max_degree)?;
    let infinity_order = infinity(a, b, max_degree)?;
    let degree = poly::degree(&den)
        .and_then(|d| d.checked_add(infinity_order))
        .ok_or(RdeError::Budget)?;
    if degree > max_degree {
        return Err(RdeError::Budget);
    }

    // Substitute y=P/den: P' + (a - den'/den) P = b*den.
    let logarithmic_derivative =
        Frac::new(&poly::derivative(&den), &den).ok_or(RdeError::Arithmetic)?;
    let slope = a.sub(&logarithmic_derivative).ok_or(RdeError::Arithmetic)?;
    let rhs = b.scale_poly(&den).ok_or(RdeError::Arithmetic)?;
    let gcd = poly::gcd(&slope.den, &rhs.den);
    let left = div_exact(&rhs.den, &gcd).ok_or(RdeError::Arithmetic)?;
    let right = div_exact(&slope.den, &gcd).ok_or(RdeError::Arithmetic)?;
    let p_prime = poly::mul(&slope.den, &left);
    let p = poly::mul(&slope.num, &left);
    let rhs = poly::mul(&rhs.num, &right);

    Ok((
        den,
        PolynomialEquation {
            derivative: p_prime,
            multiplier: p,
            rhs,
            degree,
        },
    ))
}

/// Solve `Dv + a*v + sum(weights[i]*span[i]) = b` over Q(x). A single
/// denominator and degree bound cover all constant combinations, including
/// cancellations among the proposed summands. Project each right-hand side
/// through the same descending polynomial elimination; only the small
/// quotient system involving the constant weights needs a row solve.
pub(super) fn solve_span(
    a: &Frac,
    b: &Frac,
    span: &[Frac],
    max_degree: usize,
) -> Result<Option<(Frac, Vec<Q>)>, RdeError> {
    let rhs = std::iter::once(b).chain(span);
    if rhs
        .clone()
        .chain([a])
        .any(|f| f.num.len().max(f.den.len()) > max_degree + 1)
    {
        return Err(RdeError::Budget);
    }
    let rhs_den = rhs.clone().try_fold(vec![Q::one()], |common, part| {
        let next = lcm(&common, &part.den)?;
        if next.len() > max_degree + 1 {
            return Err(RdeError::Budget);
        }
        Ok(next)
    })?;
    let rhs_degree = rhs
        .clone()
        .filter_map(degree_at_infinity)
        .max()
        .unwrap_or(0);
    let den = denominator(a, &rhs_den, max_degree)?;
    let degree = poly::degree(&den)
        .and_then(|degree| degree.checked_add(infinity_for_degree(a, rhs_degree, max_degree).ok()?))
        .filter(|&degree| degree <= max_degree)
        .ok_or(RdeError::Budget)?;
    // Substitute v=P/den. The common scaling preserves exact quotient
    // relations across all inhomogeneous columns.
    let log_derivative = Frac::new(&poly::derivative(&den), &den).ok_or(RdeError::Arithmetic)?;
    let slope = a.sub(&log_derivative).ok_or(RdeError::Arithmetic)?;
    let common = lcm(&rhs_den, &slope.den)?;
    let scale = div_exact(&common, &slope.den).ok_or(RdeError::Arithmetic)?;
    let column = |f: &Frac| {
        let quotient = div_exact(&common, &f.den).ok_or(RdeError::Arithmetic)?;
        Ok(poly::mul(&f.num, &poly::mul(&den, &quotient)))
    };
    let equation = PolynomialEquation {
        derivative: common.clone(),
        multiplier: poly::mul(&slope.num, &scale),
        rhs: column(b)?,
        degree,
    };
    let elimination = equation.elimination()?;
    let (mut numerator, mut target) = equation.reduce(&equation.rhs, &elimination)?;
    let mut columns = Vec::new();
    let mut contributions = Vec::new();
    for value in span {
        crate::cancellation::checkpoint().map_err(|_| RdeError::Budget)?;
        let (remove, residual) = equation.reduce(&column(value)?, &elimination)?;
        contributions.push(remove.into_iter().map(|value| -value).collect::<QPoly>());
        columns.push(residual);
    }
    if let Some(resonance) = elimination.resonance {
        let (used, residual) = equation.reduced_column(resonance, &elimination)?;
        let mut contribution = used.into_iter().map(|value| -value).collect::<QPoly>();
        contribution.resize(contribution.len().max(resonance + 1), Q::zero());
        contribution[resonance] += Q::one();
        contributions.push(contribution);
        columns.push(residual);
    }
    let rows = columns
        .iter()
        .map(Vec::len)
        .max()
        .unwrap_or(0)
        .max(target.len());
    if rows
        .checked_mul(columns.len())
        .is_none_or(|entries| entries > 131_072)
    {
        return Err(RdeError::Budget);
    }
    target.resize(rows, Q::zero());
    let mut system = (0..rows)
        .map(|row| {
            columns
                .iter()
                .map(|column| column.get(row).cloned().unwrap_or_else(Q::zero))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let Some(mut weights) = solve_field(&mut system, &mut target, columns.len()) else {
        return Ok(None);
    };
    for (weight, contribution) in weights.iter().zip(contributions) {
        if !weight.is_zero() {
            let scaled = contribution
                .into_iter()
                .map(|value| value * weight)
                .collect::<QPoly>();
            numerator = poly::add(&numerator, &scaled);
        }
    }
    weights.truncate(span.len());
    let found = Frac::new(&numerator, &den).ok_or(RdeError::Arithmetic)?;
    let check = found
        .derivative()
        .and_then(|derivative| derivative.add(&a.mul(&found)?))
        .and_then(|exact| {
            span.iter()
                .zip(&weights)
                .try_fold(exact, |sum, (value, weight)| {
                    sum.add(&value.scale_poly(std::slice::from_ref(weight))?)
                })
        })
        .ok_or(RdeError::Arithmetic)?;
    if check == *b {
        Ok(Some((found, weights)))
    } else {
        Err(RdeError::Arithmetic)
    }
}

/// A real tangent's two coupled coefficient equations, written as one
/// equation over Q(i). The finite pole bound accounts for all geometric
/// poles of the rational slope, even when a real irreducible splits after
/// extending the constants by i. Polynomial phases take the cheaper
/// real-denominator bound because they add no finite poles.
pub(super) fn solve_rational_phase(
    real: &Frac,
    phase: &Frac,
    re: &Frac,
    im: &Frac,
    max_degree: usize,
) -> Result<Option<(Frac, Frac)>, RdeError> {
    if phase.is_zero() {
        return Ok(solve(real, re, max_degree)?.zip(solve(real, im, max_degree)?));
    }
    let Some(rhs_degree) = degree_at_infinity(re).max(degree_at_infinity(im)) else {
        return Ok(Some((Frac::zero(), Frac::zero())));
    };
    let (den, equation) = gaussian_equation(real, phase, re, im, rhs_degree, max_degree)?;
    let Some(num) = equation.solve()? else {
        return Ok(None);
    };
    let (a_num, b_num): (QPoly, QPoly) = num.into_iter().map(|z| (z.re, z.im)).unzip();
    let a = Frac::new(&super::poly::trim(a_num), &den).ok_or(RdeError::Arithmetic)?;
    let b = Frac::new(&super::poly::trim(b_num), &den).ok_or(RdeError::Arithmetic)?;
    let lhs_re = a
        .derivative()
        .and_then(|d| d.add(&real.mul(&a)?))
        .and_then(|d| d.sub(&phase.mul(&b)?))
        .ok_or(RdeError::Arithmetic)?;
    let lhs_im = b
        .derivative()
        .and_then(|d| d.add(&real.mul(&b)?))
        .and_then(|d| d.add(&phase.mul(&a)?))
        .ok_or(RdeError::Arithmetic)?;
    if lhs_re == *re && lhs_im == *im {
        Ok(Some((a, b)))
    } else {
        Err(RdeError::Arithmetic)
    }
}

fn gaussian_equation(
    real: &Frac,
    phase: &Frac,
    re: &Frac,
    im: &Frac,
    rhs_degree: i64,
    max_degree: usize,
) -> Result<(QPoly, PolynomialEquation<Complex<Q>>), RdeError> {
    let rhs_den = lcm(&re.den, &im.den)?;
    if [
        &real.num, &real.den, &phase.num, &phase.den, &re.num, &im.num, &rhs_den,
    ]
    .iter()
    .any(|poly| poly.len().saturating_sub(1) > max_degree)
    {
        return Err(RdeError::Budget);
    }
    let pole = phase_infinity(real, phase, rhs_degree, max_degree)?;
    let den = if phase.den.as_slice() == [Q::one()] {
        denominator(real, &rhs_den, max_degree)?
    } else {
        phase_denominator(real, phase, &rhs_den, max_degree)?
    };
    let degree = poly::degree(&den)
        .and_then(|d| d.checked_add(pole))
        .filter(|&degree| degree <= max_degree)
        .ok_or(RdeError::Budget)?;
    let log_derivative = Frac::new(&poly::derivative(&den), &den).ok_or(RdeError::Arithmetic)?;
    let slope = real.sub(&log_derivative).ok_or(RdeError::Arithmetic)?;
    let re_rhs = re.scale_poly(&den).ok_or(RdeError::Arithmetic)?;
    let im_rhs = im.scale_poly(&den).ok_or(RdeError::Arithmetic)?;
    let common = lcm(
        &lcm(&slope.den, &phase.den)?,
        &lcm(&re_rhs.den, &im_rhs.den)?,
    )?;
    let clear = |f: &Frac| -> Result<QPoly, RdeError> {
        let quotient = div_exact(&common, &f.den).ok_or(RdeError::Arithmetic)?;
        Ok(poly::mul(&f.num, &quotient))
    };
    let p_prime = complex_poly(&common, &[]);
    let p = complex_poly(&clear(&slope)?, &clear(phase)?);
    let rhs = complex_poly(&clear(&re_rhs)?, &clear(&im_rhs)?);
    Ok((
        den,
        PolynomialEquation {
            derivative: p_prime,
            multiplier: p,
            rhs,
            degree,
        },
    ))
}

fn phase_infinity(
    real: &Frac,
    phase: &Frac,
    rhs_degree: i64,
    max_degree: usize,
) -> Result<usize, RdeError> {
    let phase_degree = degree_at_infinity(phase).ok_or(RdeError::Arithmetic)?;
    let degree = phase_degree.max(degree_at_infinity(real).unwrap_or(i64::MIN));
    let bound = if degree >= 0 {
        rhs_degree.saturating_sub(degree)
    } else if degree < -1 || phase_degree == -1 {
        // A nonzero imaginary residue cannot cancel an integer from the
        // leading term of the derivative.
        rhs_degree.saturating_add(1)
    } else {
        return infinity_for_degree(real, rhs_degree, max_degree);
    };
    usize::try_from(bound.max(0)).map_err(|_| RdeError::Budget)
}

/// At a pole of a rational solution of order m, y' has pole order m+1.
/// If the slope has a higher pole, the product dominates and forces an
/// order <= ord_pole(rhs)-2. Otherwise the order is bounded by the RHS pole
/// order minus one, unless a simple-pole residue cancels -m. The initial
/// bound therefore comes from the RHS; simple poles can only enlarge it.
fn phase_denominator(
    real: &Frac,
    phase: &Frac,
    rhs_den: &[Q],
    max_degree: usize,
) -> Result<QPoly, RdeError> {
    let mut default = vec![Q::one()];
    for (part, order) in poly::square_free(rhs_den) {
        multiply_power(&mut default, &part, order.saturating_sub(1), max_degree)?;
    }

    let common = lcm(&real.den, &phase.den)?;
    if common.len().saturating_sub(1) > max_degree {
        return Err(RdeError::Budget);
    }
    let clear = |f: &Frac| -> Result<QPoly, RdeError> {
        let quotient = div_exact(&common, &f.den).ok_or(RdeError::Arithmetic)?;
        Ok(poly::mul(&f.num, &quotient))
    };
    let numerator = complex_poly(&clear(real)?, &clear(phase)?);
    let denominator = complex_poly(&common, &[]);
    // Gaussian cancellation may remove only one of a conjugate pair. Find
    // the actual simple-pole part after cancellation in Q(i)[x].
    let common_factor = field_poly::gcd(&numerator, &denominator);
    let numerator =
        field_poly::exact_div(&numerator, &common_factor).ok_or(RdeError::Arithmetic)?;
    let denominator =
        field_poly::exact_div(&denominator, &common_factor).ok_or(RdeError::Arithmetic)?;
    let repeated = field_poly::gcd(&denominator, &field_poly::formal_derivative(&denominator));
    let squarefree = field_poly::exact_div(&denominator, &repeated).ok_or(RdeError::Arithmetic)?;
    let multiple = field_poly::gcd(&squarefree, &repeated);
    let simple = field_poly::exact_div(&squarefree, &multiple).ok_or(RdeError::Arithmetic)?;
    if field_poly::degree(&simple) == Some(0) {
        return Ok(default);
    }

    let mut resonances = vec![Q::one()];
    for (factor, _) in poly::factor_checked(&common).ok_or(RdeError::Arithmetic)?.1 {
        crate::cancellation::checkpoint().map_err(|_| RdeError::Budget)?;
        let factor = poly::monic(&factor.into_iter().map(Q::from_integer).collect::<QPoly>());
        let simple_factor = field_poly::gcd(&simple, &complex_poly(&factor, &[]));
        if field_poly::degree(&simple_factor) == Some(0) {
            continue;
        }
        let order = phase_resonance(&numerator, &denominator, &simple_factor, max_degree)?;
        multiply_power(&mut resonances, &factor, order, max_degree)?;
    }
    lcm(&default, &resonances)
}

/// The eigenvalues of multiplication by the residue element in the finite
/// quotient give the residues at every geometric root of this factor.
/// An integer is a root of a Gaussian polynomial precisely when it is a
/// root of both its real and imaginary parts over Q.
fn phase_resonance(
    numerator: &[Complex<Q>],
    denominator: &[Complex<Q>],
    factor: &[Complex<Q>],
    max_degree: usize,
) -> Result<u32, RdeError> {
    let minimal = phase_residue_polynomial(numerator, denominator, factor, max_degree)?;
    let mut order = 0;
    for root in gaussian_rational_roots(minimal)? {
        order = order.max(positive_integer(&root, max_degree)?);
    }
    Ok(order)
}

fn phase_residue_polynomial(
    numerator: &[Complex<Q>],
    denominator: &[Complex<Q>],
    factor: &[Complex<Q>],
    max_degree: usize,
) -> Result<Vec<Complex<Q>>, RdeError> {
    let cofactor = field_poly::exact_div(denominator, factor).ok_or(RdeError::Arithmetic)?;
    let derivative = field_poly::formal_derivative(factor);
    let divisor = field_poly::mul(&cofactor, &derivative);
    let inverse = field_poly::inverse_mod(&divisor, factor).ok_or(RdeError::Arithmetic)?;
    let residue = field_poly::divrem(&field_poly::mul(numerator, &inverse), factor)
        .ok_or(RdeError::Arithmetic)?
        .1;
    field_poly::residue_minimal_polynomial(&residue, factor, max_degree).ok_or(RdeError::Arithmetic)
}

fn gaussian_rational_roots(minimal: Vec<Complex<Q>>) -> Result<Vec<Q>, RdeError> {
    let (real, imaginary): (QPoly, QPoly) = minimal.into_iter().map(|z| (z.re, z.im)).unzip();
    let common = poly::gcd(&real, field_poly::trim_ref(&imaginary));
    poly::rational_roots_checked(&common).ok_or(RdeError::Arithmetic)
}

/// If z'=i*phase*z and z is algebraic over C(x), the logarithmic
/// derivative of its norm is a nonzero integer multiple of i*phase.
/// Rational logarithmic derivatives have only simple poles with integer
/// residues. A multiple pole or a nonrational residue therefore proves
/// transcendence of z. Factoring by rational p still checks every
/// geometric residue by using its minimal polynomial over Q(i).
pub(super) fn phase_is_transcendental(
    phase: &Frac,
    max_degree: usize,
) -> Result<bool, RdeError> {
    if phase.is_zero() {
        return Ok(false);
    }
    if phase.num.len().max(phase.den.len()).saturating_sub(1) > max_degree {
        return Err(RdeError::Budget);
    }
    let repeated = poly::gcd(&phase.den, &poly::derivative(&phase.den));
    if phase.num.len() >= phase.den.len() || repeated.len() > 1 {
        return Ok(true);
    }
    let numerator = complex_poly(&[], &phase.num);
    let denominator = complex_poly(&phase.den, &[]);
    for (factor, _) in poly::factor_checked(&phase.den)
        .ok_or(RdeError::Arithmetic)?
        .1
    {
        crate::cancellation::checkpoint().map_err(|_| RdeError::Budget)?;
        let factor = factor.into_iter().map(Q::from_integer).collect::<QPoly>();
        let factor = complex_poly(&factor, &[]);
        let minimal = phase_residue_polynomial(&numerator, &denominator, &factor, max_degree)?;
        let degree = field_poly::degree(&minimal).ok_or(RdeError::Arithmetic)?;
        if gaussian_rational_roots(minimal)?.len() < degree {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Bounds the positive integers m for which re+i*(im+m*rate) is a
/// rational logarithmic derivative. Called with a certified
/// transcendental phase, so the possible orders form a finite set.
/// The bound needs only a necessary condition, and stops once a
/// polynomial part, a multiple pole or one residue bounds that set.
pub(super) fn phase_pole_resonance(
    re: &Frac,
    im: &Frac,
    rate: &Frac,
    max_degree: usize,
) -> Result<u32, RdeError> {
    let common = lcm(&lcm(&re.den, &im.den)?, &rate.den)?;
    if [&re.num, &im.num, &rate.num, &common]
        .iter()
        .any(|poly| poly.len().saturating_sub(1) > max_degree)
    {
        return Err(RdeError::Budget);
    }
    let clear = |f: &Frac| -> Result<QPoly, RdeError> {
        Ok(poly::mul(
            &f.num,
            &div_exact(&common, &f.den).ok_or(RdeError::Arithmetic)?,
        ))
    };
    let split = |f: &Frac| poly::divrem(&clear(f)?, &common).ok_or(RdeError::Arithmetic);
    let (a_p, a) = split(re)?;
    let (b_p, b) = split(im)?;
    let (r_p, r) = split(rate)?;
    if !a_p.is_empty() {
        return Ok(0);
    }
    if let Some(bound) = bound_imaginary_part(&b_p, &r_p, max_degree)? {
        return Ok(bound);
    }

    for (p, order) in poly::factor_checked(&common).ok_or(RdeError::Arithmetic)?.1 {
        crate::cancellation::checkpoint().map_err(|_| RdeError::Budget)?;
        let p = poly::monic(&p.into_iter().map(Q::from_integer).collect::<QPoly>());
        let simple_power = pow(&p, order - 1);
        let full_power = poly::mul(&simple_power, &p);
        let cofactor = div_exact(&common, &full_power).ok_or(RdeError::Arithmetic)?;
        let inverse = inverse_mod(&cofactor, &full_power).ok_or(RdeError::Arithmetic)?;
        let derivative = inverse_mod(&poly::derivative(&p), &p).ok_or(RdeError::Arithmetic)?;
        let principal = |num: &[Q]| {
            let at_p = rem(&poly::mul(num, &inverse), &full_power).ok_or(RdeError::Arithmetic)?;
            let (simple, multiple) =
                poly::divrem(&at_p, &simple_power).ok_or(RdeError::Arithmetic)?;
            let residue = rem(&poly::mul(&simple, &derivative), &p).ok_or(RdeError::Arithmetic)?;
            Ok::<_, RdeError>((residue, multiple))
        };
        let (a_simple, a_multiple) = principal(&a)?;
        if !a_multiple.is_empty() || a_simple.len() > 1 {
            return Ok(0);
        }
        let (b_simple, b_multiple) = principal(&b)?;
        let (r_simple, r_multiple) = principal(&r)?;
        if let Some(bound) = bound_imaginary_part(&b_multiple, &r_multiple, max_degree)? {
            return Ok(bound);
        }
        if let Some(bound) = bound_phase_residue(&b_simple, &r_simple, &p, max_degree)? {
            return Ok(bound);
        }
    }
    // A genuinely transcendental rate must have supplied a constraint.
    Err(RdeError::Arithmetic)
}

fn bound_imaginary_part(
    im: &[Q],
    rate: &[Q],
    max_degree: usize,
) -> Result<Option<u32>, RdeError> {
    let mut candidate = None;
    if constrain(im, rate, &mut candidate) {
        candidate
            .as_ref()
            .map(|m| positive_integer(m, max_degree))
            .transpose()
    } else {
        Ok(Some(0))
    }
}

/// If u+i*v takes rational values at every geometric root of an
/// irreducible p, then u is rational in Q[x]/p and v² is the negative
/// square of a rational. Apply the latter test to v=b+m*r. It gives
/// a quadratic constraint over Q unless b², b*r and r² are scalars
/// already. In the scalar case with r != 0, b/r is rational, and a
/// nonrational i*r forces m=-b/r.
fn bound_phase_residue(
    b: &[Q],
    r: &[Q],
    p: &[Q],
    max_degree: usize,
) -> Result<Option<u32>, RdeError> {
    let product = |a: &[Q], b: &[Q]| rem(&poly::mul(a, b), p).ok_or(RdeError::Arithmetic);
    let b2 = product(b, b)?;
    let br = product(b, r)?;
    let r2 = product(r, r)?;
    let width = b2.len().max(br.len()).max(r2.len());
    let zero = Q::zero();
    for index in 1..width {
        let condition = field_poly::trim(vec![
            b2.get(index).unwrap_or(&zero).clone(),
            br.get(index).unwrap_or(&zero) * Q::from_integer(2.into()),
            r2.get(index).unwrap_or(&zero).clone(),
        ]);
        if !condition.is_empty() {
            let mut bound = 0;
            for candidate in poly::rational_roots_checked(&condition).ok_or(RdeError::Arithmetic)? {
                bound = bound.max(positive_integer(&candidate, max_degree)?);
            }
            return Ok(Some(bound));
        }
    }
    if let [r2] = r2.as_slice() {
        let square = -r2;
        let rational_square = !square.is_negative()
            && square.numer().sqrt().pow(2) == *square.numer()
            && square.denom().sqrt().pow(2) == *square.denom();
        if !rational_square {
            let only_candidate = -br.first().unwrap_or(&zero) / r2;
            return Ok(Some(positive_integer(&only_candidate, max_degree)?));
        }
    }
    Ok(None)
}

/// Reduces an affine-exponential integrand with rational poles. The output
/// satisfies `b = (D+slope)g + sum residue/(x-pole)` over Q(x). Each simple
/// pole can be integrated using Ei when the affine slope is nonzero.
pub(super) fn affine_exponential(
    slope: &Q,
    b: &Frac,
    max_degree: usize,
) -> Option<(Frac, Vec<(Q, Q)>)> {
    if slope.is_zero() || b.num.len().max(b.den.len()).saturating_sub(1) > max_degree {
        return None;
    }
    let a = Frac::constant(slope.clone());
    let factors = poly::factor(&b.den).1;
    if factors.iter().any(|(factor, _)| factor.len() != 2) {
        return None;
    }
    let evaluate_at = |f: &Frac, at: &Q| {
        let divisor = poly::eval(&f.den, at);
        (!divisor.is_zero()).then(|| poly::eval(&f.num, at) / divisor)
    };
    let operator = |f: &Frac| f.derivative()?.add(&a.mul(f)?);
    let mut current = b.clone();
    let mut solution = Frac::zero();
    let mut simple = Vec::new();
    for (factor, order) in factors {
        crate::cancellation::checkpoint().ok()?;
        let [c, d] = factor.as_slice() else {
            return None;
        };
        let pole = Q::new(-c, d.clone());
        let linear = [-&pole, Q::one()];
        let mut power = pow(&linear, order);
        for k in (2..=order).rev() {
            let leading = evaluate_at(&current.scale_poly(&power)?, &pole)?;
            power = div_exact(&power, &linear)?;
            if !leading.is_zero() {
                let coefficient = -leading / Q::from_integer((k - 1).into());
                let term = Frac::new(&[coefficient], &power)?;
                current = current.sub(&operator(&term)?)?;
                solution = solution.add(&term)?;
            }
        }
        let residue = evaluate_at(&current.scale_poly(&linear)?, &pole)?;
        if !residue.is_zero() {
            current = current.sub(&Frac::new(std::slice::from_ref(&residue), &linear)?)?;
            simple.push((pole, residue));
        }
    }
    if current.den.as_slice() != [Q::one()] {
        return None;
    }
    solution = solution.add(&solve(&a, &current, max_degree).ok()??)?;
    let mut check = operator(&solution)?;
    for (pole, residue) in &simple {
        check = check.add(&Frac::new(
            std::slice::from_ref(residue),
            &[-pole, Q::one()],
        )?)?;
    }
    (check == *b).then_some((solution, simple))
}

pub(super) fn lcm(
    a: &[Q],
    b: &[Q],
) -> Result<QPoly, RdeError> {
    let gcd = poly::gcd(a, b);
    Ok(poly::mul(
        &div_exact(a, &gcd).ok_or(RdeError::Arithmetic)?,
        b,
    ))
}

fn complex_poly(
    re: &[Q],
    im: &[Q],
) -> Vec<Complex<Q>> {
    (0..re.len().max(im.len()))
        .map(|j| {
            Complex::new(
                re.get(j).cloned().unwrap_or_else(Q::zero),
                im.get(j).cloned().unwrap_or_else(Q::zero),
            )
        })
        .collect()
}

pub(super) fn denominator(
    a: &Frac,
    b_den: &[Q],
    max_degree: usize,
) -> Result<QPoly, RdeError> {
    let mut denominator = vec![Q::from_integer(1.into())];
    let mut b_den = b_den.to_vec();
    for (factor, a_order) in poly::factor_checked(&a.den).ok_or(RdeError::Arithmetic)?.1 {
        let factor = poly::monic(&factor.into_iter().map(Q::from_integer).collect::<QPoly>());
        let mut b_order = 0u32;
        while let Some(quotient) = div_exact(&b_den, &factor) {
            b_den = quotient;
            b_order = b_order.checked_add(1).ok_or(RdeError::Budget)?;
        }
        let mut order = b_order.saturating_sub(a_order);
        if a_order == 1 {
            // a*p/p' in the residue field Q[x]/(p).
            let cofactor = div_exact(&a.den, &factor).ok_or(RdeError::Arithmetic)?;
            let divisor = poly::mul(&cofactor, &poly::derivative(&factor));
            let inverse = inverse_mod(&divisor, &factor).ok_or(RdeError::Arithmetic)?;
            let residue = rem(&poly::mul(&a.num, &inverse), &factor).ok_or(RdeError::Arithmetic)?;
            if let [constant] = residue.as_slice() {
                order = order.max(positive_integer(constant, max_degree)?);
            }
        }
        multiply_power(&mut denominator, &factor, order, max_degree)?;
    }
    // At every remaining pole a is regular, so no factorization of b_den
    // into irreducibles is required.
    for (part, order) in poly::square_free(&b_den) {
        multiply_power(&mut denominator, &part, order.saturating_sub(1), max_degree)?;
    }
    Ok(denominator)
}

fn multiply_power(
    product: &mut QPoly,
    factor: &[Q],
    order: u32,
    max_degree: usize,
) -> Result<(), RdeError> {
    if order == 0 {
        return Ok(());
    }
    let delta = poly::degree(factor)
        .and_then(|degree| degree.checked_mul(order as usize))
        .ok_or(RdeError::Budget)?;
    if product.len().saturating_sub(1).saturating_add(delta) > max_degree {
        return Err(RdeError::Budget);
    }
    *product = poly::mul(product, &pow(factor, order));
    Ok(())
}

/// Maximum order of a pole at infinity. A function without a pole at
/// infinity has degree at most zero, including fractions which decay there.
fn infinity(
    a: &Frac,
    b: &Frac,
    max_degree: usize,
) -> Result<usize, RdeError> {
    let b_degree = degree_at_infinity(b).ok_or(RdeError::Arithmetic)?;
    infinity_for_degree(a, b_degree, max_degree)
}

pub(super) fn infinity_for_degree(
    a: &Frac,
    b_degree: i64,
    max_degree: usize,
) -> Result<usize, RdeError> {
    let bound = match degree_at_infinity(a) {
        | Some(degree) if degree >= 0 => b_degree.saturating_sub(degree),
        | Some(-1) => {
            let leading = -a.num.last().ok_or(RdeError::Arithmetic)?
                / a.den.last().ok_or(RdeError::Arithmetic)?;
            b_degree
                .saturating_add(1)
                .max(i64::from(positive_integer(&leading, max_degree)?))
        },
        | _ => b_degree.saturating_add(1),
    };
    usize::try_from(bound.max(0)).map_err(|_| RdeError::Budget)
}

/// Solves an entire triangular family associated with a primitive t with
/// t'=rate. At a finite place choose the highest coefficient with the
/// largest pole order. Higher coefficients then have smaller poles, so a
/// simple-pole rate doesn't change the scalar bound. The same argument at
/// infinity uses rate = O(1/x). All constant freedoms, including degree
/// `degree_t(b) + 1`, are carried by a single polynomial system.
pub(super) fn primitive_block(
    slope: &Frac,
    rate: &Frac,
    b: &[Frac],
    max_degree: usize,
) -> Result<Option<Vec<Frac>>, RdeError> {
    if degree_at_infinity(rate).is_some_and(|degree| degree >= 0)
        || poly::degree(&poly::gcd(&rate.den, &poly::derivative(&rate.den))) != Some(0)
    {
        return Err(RdeError::Arithmetic);
    }
    let Some(rhs_degree) = b.iter().filter_map(degree_at_infinity).max() else {
        return Ok(Some(Vec::new()));
    };
    let mut rhs_den = vec![Q::one()];
    for coefficient in b {
        rhs_den = lcm(&rhs_den, &coefficient.den)?;
        if rhs_den.len().saturating_sub(1) > max_degree {
            return Err(RdeError::Budget);
        }
    }
    let denominator = denominator(slope, &rhs_den, max_degree)?;
    let infinity_order = infinity_for_degree(slope, rhs_degree, max_degree)?;
    let x_count = denominator
        .len()
        .checked_add(infinity_order)
        .ok_or(RdeError::Budget)?;
    if x_count.saturating_sub(1) > max_degree {
        return Err(RdeError::Budget);
    }
    let t_count = b.len().checked_add(1).ok_or(RdeError::Budget)?;
    let derivative =
        Frac::new(&poly::derivative(&denominator), &denominator).ok_or(RdeError::Arithmetic)?;
    let slope = slope.sub(&derivative).ok_or(RdeError::Arithmetic)?;
    let b = b
        .iter()
        .map(|f| f.scale_poly(&denominator))
        .collect::<Option<Vec<_>>>()
        .ok_or(RdeError::Arithmetic)?;
    let mut common = lcm(&slope.den, &rate.den)?;
    for coefficient in &b {
        common = lcm(&common, &coefficient.den)?;
    }
    let clear = |f: &Frac| -> Result<QPoly, RdeError> {
        let quotient = div_exact(&common, &f.den).ok_or(RdeError::Arithmetic)?;
        Ok(poly::mul(&f.num, &quotient))
    };
    let slope = clear(&slope)?;
    let rate = clear(rate)?;
    let b = b.iter().map(clear).collect::<Result<Vec<_>, _>>()?;
    let rhs_width = b.iter().map(Vec::len).max().unwrap_or(0);
    let row_width = common
        .len()
        .saturating_sub(1)
        .max(slope.len())
        .max(rate.len())
        .checked_add(x_count)
        .ok_or(RdeError::Budget)?
        .max(rhs_width);
    let columns = x_count.checked_mul(t_count).ok_or(RdeError::Budget)?;
    let rows = row_width.checked_mul(t_count).ok_or(RdeError::Budget)?;
    if rows.saturating_mul(columns) > 262_144 {
        return Err(RdeError::Budget);
    }

    let mut matrix = vec![vec![Q::zero(); columns]; rows];
    let mut rhs = vec![Q::zero(); rows];
    for (td, block) in b.into_iter().enumerate() {
        let start = td * row_width;
        rhs[start..start + block.len()].clone_from_slice(&block);
    }
    for td in 0..t_count {
        crate::cancellation::checkpoint().map_err(|_| RdeError::Budget)?;
        let weight = Q::from_integer(td.into());
        let row_start = td * row_width;
        for xd in 0..x_count {
            let column = td * x_count + xd;
            if xd > 0 {
                let scale = Q::from_integer(xd.into());
                for (j, coefficient) in common.iter().enumerate() {
                    matrix[row_start + xd - 1 + j][column] += &scale * coefficient;
                }
            }
            for (j, coefficient) in slope.iter().enumerate() {
                matrix[row_start + xd + j][column] += coefficient;
            }
            if td > 0 {
                for (j, coefficient) in rate.iter().enumerate() {
                    matrix[row_start - row_width + xd + j][column] += &weight * coefficient;
                }
            }
        }
    }
    let Some(solution) = solve_field(&mut matrix, &mut rhs, columns) else {
        return Ok(None);
    };
    let coefficients = solution
        .chunks_exact(x_count)
        .map(|p| Frac::new(super::poly::trim_ref(p), &denominator).ok_or(RdeError::Arithmetic))
        .collect::<Result<Vec<_>, _>>()?;
    Ok(Some(coefficients))
}

/// Finds an integer m for which `a + m*g` is a rational logarithmic
/// derivative. A rational logarithmic derivative is proper, with only
/// simple poles and integer residues. Splitting into principal parts
/// makes all but integrality linear constraints on m. If those don't
/// determine m, g has only rational residues and a transcendental
/// exponential layer with logarithmic derivative g is uncertified.
pub(super) fn logarithmic_resonance(
    a: &Frac,
    g: &Frac,
    max_degree: usize,
) -> Result<Option<i64>, RdeError> {
    let den = lcm(&a.den, &g.den)?;
    if den.len().saturating_sub(1) > max_degree {
        return Err(RdeError::Budget);
    }
    let clear = |f: &Frac| -> Result<QPoly, RdeError> {
        Ok(poly::mul(
            &f.num,
            &div_exact(&den, &f.den).ok_or(RdeError::Arithmetic)?,
        ))
    };
    let (a_p, a_r) = poly::divrem(&clear(a)?, &den).ok_or(RdeError::Arithmetic)?;
    let (g_p, g_r) = poly::divrem(&clear(g)?, &den).ok_or(RdeError::Arithmetic)?;
    let mut m = None;
    if !constrain(&a_p, &g_p, &mut m) {
        return Ok(None);
    }
    let mut residues = Vec::new();
    for (factor, order) in poly::factor_checked(&den).ok_or(RdeError::Arithmetic)?.1 {
        crate::cancellation::checkpoint().map_err(|_| RdeError::Budget)?;
        let factor = poly::monic(&factor.into_iter().map(Q::from_integer).collect::<QPoly>());
        let lo = pow(&factor, order - 1);
        let hi = poly::mul(&lo, &factor);
        let cofactor = div_exact(&den, &hi).ok_or(RdeError::Arithmetic)?;
        let cofactor_inverse = inverse_mod(&cofactor, &hi).ok_or(RdeError::Arithmetic)?;
        let split = |num: &[Q]| -> Result<(QPoly, QPoly), RdeError> {
            let principal =
                rem(&poly::mul(num, &cofactor_inverse), &hi).ok_or(RdeError::Arithmetic)?;
            poly::divrem(&principal, &lo).ok_or(RdeError::Arithmetic)
        };
        let (a_simple, a_multiple) = split(&a_r)?;
        let (g_simple, g_multiple) = split(&g_r)?;
        if !constrain(&a_multiple, &g_multiple, &mut m) {
            return Ok(None);
        }
        let derivative_inverse =
            inverse_mod(&poly::derivative(&factor), &factor).ok_or(RdeError::Arithmetic)?;
        let residue = |simple: &[Q]| {
            rem(&poly::mul(simple, &derivative_inverse), &factor).ok_or(RdeError::Arithmetic)
        };
        let a_residue = residue(&a_simple)?;
        let g_residue = residue(&g_simple)?;
        if !constrain(
            a_residue.get(1..).unwrap_or_default(),
            g_residue.get(1..).unwrap_or_default(),
            &mut m,
        ) {
            return Ok(None);
        }
        residues.push((
            a_residue.first().cloned().unwrap_or_else(Q::zero),
            g_residue.first().cloned().unwrap_or_else(Q::zero),
        ));
    }
    let candidate = m.ok_or(RdeError::Arithmetic)?;
    if !candidate.is_integer()
        || residues
            .iter()
            .any(|(a, g)| !(a + &candidate * g).is_integer())
    {
        return Ok(None);
    }
    Ok(Some(
        candidate.to_integer().to_i64().ok_or(RdeError::Budget)?,
    ))
}

fn constrain(
    a: &[Q],
    g: &[Q],
    m: &mut Option<Q>,
) -> bool {
    let zero = Q::zero();
    for index in 0..a.len().max(g.len()) {
        let a = a.get(index).unwrap_or(&zero);
        let g = g.get(index).unwrap_or(&zero);
        if let Some(value) = m {
            if !(a + &*value * g).is_zero() {
                return false;
            }
        } else if !g.is_zero() {
            *m = Some(-a / g);
        } else if !a.is_zero() {
            return false;
        }
    }
    true
}

/// Linear independence of bounded rational vectors over the constant
/// field. Clearing one denominator preserves dependence, including after
/// extending constants from Q to C. This tests the rates of algebraic
/// phases through their power-basis coordinates as well as scalar rates.
pub(super) fn independent_rational_vectors(
    rows: &[Vec<Frac>],
    max_degree: usize,
) -> Option<bool> {
    let Some(width) = rows.first().map(Vec::len) else {
        return Some(true);
    };
    if rows.iter().any(|row| row.len() != width) {
        return None;
    }
    let common = rows
        .iter()
        .flatten()
        .try_fold(vec![Q::one()], |common, value| {
            let common = lcm(&common, &value.den).ok()?;
            (common.len().saturating_sub(1) <= max_degree).then_some(common)
        })?;
    let stride = max_degree.checked_add(1)?;
    let mut basis: Vec<(usize, QPoly)> = Vec::new();
    for row in rows {
        crate::cancellation::checkpoint().ok()?;
        let mut flattened = vec![Q::zero(); width.checked_mul(stride)?];
        for (index, value) in row.iter().enumerate() {
            let polynomial = poly::mul(&value.num, &div_exact(&common, &value.den)?);
            if polynomial.len() > stride {
                return None;
            }
            let start = index * stride;
            flattened[start..start + polynomial.len()].clone_from_slice(&polynomial);
        }
        for (pivot, other) in &basis {
            if let Some(value) = flattened.get(*pivot) {
                flattened = field_poly::sub(&flattened, &field_poly::scale(other, value));
            }
        }
        let Some(pivot) = flattened.iter().position(|value| !value.is_zero()) else {
            return Some(false);
        };
        let scale = flattened[pivot].inv()?;
        basis.push((pivot, field_poly::scale(&flattened, &scale)));
    }
    Some(true)
}

pub(super) fn degree_at_infinity(f: &Frac) -> Option<i64> {
    let numerator = i64::try_from(poly::degree(&f.num)?).ok()?;
    let denominator = i64::try_from(poly::degree(&f.den)?).ok()?;
    numerator.checked_sub(denominator)
}

fn positive_integer(
    number: &Q,
    max: usize,
) -> Result<u32, RdeError> {
    if !number.is_integer() || !number.is_positive() {
        return Ok(0);
    }
    let value = number.to_integer().to_u32().ok_or(RdeError::Budget)?;
    if value as usize > max {
        return Err(RdeError::Budget);
    }
    Ok(value)
}

/// Solves A*P' + B*P = C through descending coefficient elimination. When
/// n*`A_lc` + `B_lc` vanishes, first project the resonant column and C onto the
/// complement of the other columns. The residue then fixes the free scalar
/// or proves inconsistency.
struct PolynomialEquation<F> {
    derivative: Vec<F>,
    multiplier: Vec<F>,
    rhs: Vec<F>,
    degree: usize,
}

struct Elimination<F> {
    offset: i64,
    derivative_lead: F,
    multiplier_lead: F,
    resonance: Option<usize>,
}

impl<F: Coeff> Elimination<F> {
    fn row(
        &self,
        degree: usize,
    ) -> Result<usize, RdeError> {
        i64::try_from(degree)
            .ok()
            .and_then(|degree| degree.checked_add(self.offset))
            .and_then(|degree| usize::try_from(degree).ok())
            .ok_or(RdeError::Arithmetic)
    }

    fn leading(
        &self,
        degree: usize,
    ) -> F {
        self.derivative_lead
            .mul(&F::from_q(&Q::from_integer(degree.into())))
            .add(&self.multiplier_lead)
    }
}

impl<F: Coeff> PolynomialEquation<F> {
    fn elimination(&self) -> Result<Elimination<F>, RdeError> {
        let a_degree = super::poly::degree(&self.derivative).ok_or(RdeError::Arithmetic)?;
        let a_order = i64::try_from(a_degree).map_err(|_| RdeError::Budget)? - 1;
        let b_order = super::poly::degree(&self.multiplier)
            .and_then(|order| i64::try_from(order).ok())
            .unwrap_or(-1);
        let offset = a_order.max(b_order);
        let derivative_lead = if a_order == offset {
            self.derivative
                .last()
                .cloned()
                .ok_or(RdeError::Arithmetic)?
        } else {
            F::zero()
        };
        let multiplier_lead = if b_order == offset {
            self.multiplier.last().cloned().unwrap_or_else(F::zero)
        } else {
            F::zero()
        };
        let resonance = derivative_lead
            .inv()
            .and_then(|inverse| multiplier_lead.neg().mul(&inverse).as_q())
            .filter(Q::is_integer)
            .and_then(|value| value.to_integer().to_usize())
            .filter(|&degree| degree <= self.degree);
        Ok(Elimination {
            offset,
            derivative_lead,
            multiplier_lead,
            resonance,
        })
    }

    fn reduce(
        &self,
        output: &[F],
        elimination: &Elimination<F>,
    ) -> Result<(Vec<F>, Vec<F>), RdeError> {
        let mut residual = output.to_vec();
        let mut quotient = vec![F::zero(); self.degree.saturating_add(1)];
        for degree in (0..=self.degree).rev() {
            if elimination.resonance == Some(degree) {
                continue;
            }
            let row = elimination.row(degree)?;
            if let Some(target) = residual.get(row).filter(|target| !target.is_zero()) {
                let leading = elimination.leading(degree);
                let scalar = target.mul(&leading.inv().ok_or(RdeError::Arithmetic)?);
                subtract_column(
                    &mut residual,
                    &self.derivative,
                    &self.multiplier,
                    degree,
                    &scalar,
                )?;
                quotient[degree] = scalar;
            }
        }
        trim(&mut residual);
        trim(&mut quotient);
        Ok((quotient, residual))
    }

    fn reduced_column(
        &self,
        degree: usize,
        elimination: &Elimination<F>,
    ) -> Result<(Vec<F>, Vec<F>), RdeError> {
        let mut column = Vec::new();
        subtract_column(
            &mut column,
            &self.derivative,
            &self.multiplier,
            degree,
            &F::one().neg(),
        )?;
        self.reduce(&column, elimination)
    }

    fn solve(&self) -> Result<Option<Vec<F>>, RdeError> {
        let elimination = self.elimination()?;
        let (mut quotient, residual) = self.reduce(&self.rhs, &elimination)?;
        if residual.is_empty() {
            return Ok(Some(quotient));
        }
        let Some(resonance) = elimination.resonance else {
            return Ok(None);
        };
        let (reduced_column, remainder) = self.reduced_column(resonance, &elimination)?;
        if remainder.len() != residual.len() {
            return Ok(None);
        }
        let inverse = remainder
            .last()
            .and_then(Coeff::inv)
            .ok_or(RdeError::Arithmetic)?;
        let scalar = residual.last().ok_or(RdeError::Arithmetic)?.mul(&inverse);
        if !residual
            .iter()
            .zip(&remainder)
            .all(|(want, got)| *want == got.mul(&scalar))
        {
            return Ok(None);
        }
        let n = quotient.len().max(reduced_column.len()).max(resonance + 1);
        quotient.resize(n, F::zero());
        quotient[resonance] = quotient[resonance].add(&scalar);
        for (target, coefficient) in quotient.iter_mut().zip(reduced_column) {
            *target = target.sub(&scalar.mul(&coefficient));
        }
        trim(&mut quotient);
        Ok(Some(quotient))
    }

    fn row_count(&self) -> Option<usize> {
        let width = self
            .derivative
            .len()
            .saturating_sub(1)
            .max(self.multiplier.len());
        self.degree
            .checked_add(width)
            .map(|height| height.max(self.rhs.len()))
    }

    /// Synthesize a functional on the quotient by the image of the
    /// coefficient map, then lift it through the eliminated columns.
    fn inconsistency(&self) -> Result<Option<Vec<F>>, RdeError> {
        let elimination = self.elimination()?;
        let (_, residual) = self.reduce(&self.rhs, &elimination)?;
        let Some(last) = residual.len().checked_sub(1) else {
            return Ok(None);
        };
        let resonant = elimination
            .resonance
            .map(|column| {
                self.reduced_column(column, &elimination)
                    .map(|(_, rest)| rest)
            })
            .transpose()?
            .unwrap_or_default();
        let mut weights = vec![F::zero(); self.row_count().ok_or(RdeError::Budget)?];
        if let Some((anchor, value)) = resonant.len().checked_sub(1).zip(resonant.last()) {
            let at_anchor = residual.get(anchor).cloned().unwrap_or_else(F::zero);
            let mismatch = (0..resonant.len().max(residual.len())).find(|&row| {
                let r = residual.get(row).cloned().unwrap_or_else(F::zero);
                let s = resonant.get(row).cloned().unwrap_or_else(F::zero);
                r.mul(value) != s.mul(&at_anchor)
            });
            let Some(row) = mismatch else {
                return Ok(None);
            };
            weights[row] = value.clone();
            weights[anchor] = resonant.get(row).map_or_else(F::zero, Coeff::neg);
        } else {
            weights[last] = F::one();
        }
        // The pivot rows increase with the column index. A change at the
        // next pivot cannot affect the columns already annihilated.
        for degree in 0..=self.degree {
            if elimination.resonance == Some(degree) {
                continue;
            }
            let product = self.column_dot(degree, &weights);
            if !product.is_zero() {
                let pivot = elimination.row(degree)?;
                let leading = elimination.leading(degree);
                let delta = product.mul(&leading.inv().ok_or(RdeError::Arithmetic)?);
                weights[pivot] = weights[pivot].sub(&delta);
            }
        }
        trim(&mut weights);
        if self.check_inconsistency(&weights) {
            Ok(Some(weights))
        } else {
            Err(RdeError::Arithmetic)
        }
    }

    fn column_dot(
        &self,
        degree: usize,
        weights: &[F],
    ) -> F {
        let constant = dot(weights.get(degree..).unwrap_or_default(), &self.multiplier);
        if degree == 0 {
            constant
        } else {
            let derivative = dot(
                weights.get(degree - 1..).unwrap_or_default(),
                &self.derivative,
            );
            constant.add(&derivative.mul(&F::from_q(&Q::from_integer(degree.into()))))
        }
    }

    /// Replay uses only the given functional on the bounded coefficient
    /// map. It does not perform elimination and works over constant
    /// extensions of the exact field as well.
    fn check_inconsistency(
        &self,
        weights: &[F],
    ) -> bool {
        self.row_count()
            .is_some_and(|height| weights.len() <= height)
            && !dot(weights, &self.rhs).is_zero()
            && (0..=self.degree).all(|degree| {
                (degree % 16 != 0 || crate::cancellation::checkpoint().is_ok())
                    && self.column_dot(degree, weights).is_zero()
            })
    }
}

fn dot<F: Coeff>(
    a: &[F],
    b: &[F],
) -> F {
    a.iter()
        .zip(b)
        .filter(|(left, right)| !left.is_zero() && !right.is_zero())
        .fold(F::zero(), |sum, (left, right)| sum.add(&left.mul(right)))
}

fn subtract_column<F: Coeff>(
    residual: &mut Vec<F>,
    a: &[F],
    b: &[F],
    degree: usize,
    scale: &F,
) -> Result<(), RdeError> {
    let len = a.len().saturating_sub(1).max(b.len());
    let needed = degree.checked_add(len).ok_or(RdeError::Budget)?;
    if residual.len() < needed {
        residual.resize(needed, F::zero());
    }
    if degree > 0 {
        let scalar = scale.mul(&F::from_q(&Q::from_integer(degree.into())));
        for (target, coefficient) in residual.iter_mut().skip(degree - 1).zip(a) {
            *target = target.sub(&scalar.mul(coefficient));
        }
    }
    for (target, coefficient) in residual.iter_mut().skip(degree).zip(b) {
        *target = target.sub(&scale.mul(coefficient));
    }
    Ok(())
}

fn trim<F: Coeff>(poly: &mut Vec<F>) {
    while poly.last().is_some_and(Coeff::is_zero) {
        poly.pop();
    }
}

impl Coeff for Complex<Q> {
    fn zero() -> Self {
        Self::new(Q::zero(), Q::zero())
    }

    fn one() -> Self {
        Self::new(Q::one(), Q::zero())
    }

    fn is_zero(&self) -> bool {
        self.re.is_zero() && self.im.is_zero()
    }

    fn is_one(&self) -> bool {
        self.re.is_one() && self.im.is_zero()
    }

    fn add(
        &self,
        other: &Self,
    ) -> Self {
        self + other
    }

    fn neg(&self) -> Self {
        -self
    }

    fn mul(
        &self,
        other: &Self,
    ) -> Self {
        self * other
    }

    fn inv(&self) -> Option<Self> {
        let norm = self.norm_sqr();
        (!norm.is_zero()).then(|| Self::new(&self.re / &norm, -&self.im / &norm))
    }

    fn pow_i(
        &self,
        e: i64,
    ) -> Option<Self> {
        let base = if e < 0 {
            Coeff::inv(self)?
        } else {
            self.clone()
        };
        Some(num_traits::pow::pow(
            base,
            usize::try_from(e.unsigned_abs()).ok()?,
        ))
    }

    fn from_q(value: &Q) -> Self {
        Self::new(value.clone(), Q::zero())
    }

    fn as_q(&self) -> Option<Q> {
        self.im.is_zero().then(|| self.re.clone())
    }

    fn deriv(
        &self,
        _tower: &super::tower::Tower,
    ) -> Self {
        Self::zero()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn frac(
        num: &[i64],
        den: &[i64],
    ) -> Frac {
        let coefficients = |part: &[i64]| {
            part.iter()
                .map(|&c| Q::from_integer(c.into()))
                .collect::<QPoly>()
        };
        Frac::new(&coefficients(num), &coefficients(den)).unwrap()
    }

    #[test]
    fn parametric_rde_retains_a_resonant_polynomial_column() {
        let q = |n: i64| Q::from_integer(n.into());
        let half = Q::new(1.into(), 2.into());
        let a = Frac::new(&[half, q(-1)], &[q(0), q(-1), q(1)]).unwrap();
        let x = Frac::polynomial(&[q(0), q(1)]);
        let moment = Frac::new(&[q(1)], &[q(-2), q(1)]).unwrap();
        let b = x
            .derivative()
            .unwrap()
            .add(&a.mul(&x).unwrap())
            .unwrap()
            .add(&moment.scale_poly(&[q(3)]).unwrap())
            .unwrap();
        let (found, weights) = solve_span(&a, &b, &[moment], 20).unwrap().unwrap();
        assert_eq!(x, found);
        assert_eq!(weights, vec![q(3)]);
    }

    #[test]
    fn finite_resonance_can_be_required() {
        let slope = frac(&[2, 1], &[0, 1]);
        let rhs = frac(&[1], &[0, 0, 1]);
        let answer = solve(&slope, &rhs, 24).unwrap();
        assert_eq!(answer, Some(rhs));
    }

    #[test]
    fn infinity_resonance_is_not_greedily_discarded() {
        let slope = frac(&[1, -1], &[1, 0, 1]);
        let rhs = frac(&[0, 1], &[1, 0, 1]);
        let answer = solve(&slope, &rhs, 24).unwrap();
        assert_eq!(answer, Some(frac(&[-1, 1], &[2])));
    }

    #[test]
    fn obstructions_and_budget_have_different_results() {
        assert_eq!(solve(&frac(&[0, 2], &[1]), &frac(&[1], &[1]), 24), Ok(None));
        assert_eq!(
            solve(&frac(&[25], &[0, 1]), &frac(&[1], &[1]), 3),
            Err(RdeError::Budget)
        );
    }

    #[test]
    fn a_resonant_system_obstruction_replays_without_elimination() {
        let coefficients = |terms: &[i64]| {
            terms
                .iter()
                .map(|&term| Q::from_integer(term.into()))
                .collect()
        };
        // (1+x+x^2) P' - x P = 1+x^2 with deg P <= 2.
        // The column for x has a lower degree due to resonance. A row
        // testing x² must also subtract twice the coefficient of x³.
        let equation = PolynomialEquation {
            derivative: coefficients(&[1, 1, 1]),
            multiplier: coefficients(&[0, -1]),
            rhs: coefficients(&[1, 0, 1]),
            degree: 2,
        };
        assert_eq!(equation.solve().unwrap(), None);
        let mut witness = equation.inconsistency().unwrap().unwrap();
        assert!(equation.check_inconsistency(&witness));
        witness[3] = Q::zero();
        assert!(!equation.check_inconsistency(&witness));
    }

    #[test]
    fn bounded_solutions_never_produce_a_negative_witness() {
        let slope = frac(&[1, -1], &[1, 0, 1]);
        let rhs = frac(&[0, 1], &[1, 0, 1]);
        assert!(RationalInconsistency::prove(slope, rhs, 24).is_none());
        let phase = frac(&[2], &[1, 0, 1]);
        let rhs = frac(&[-1], &[1, 0, 1]);
        assert!(FourierInconsistency::prove(phase, rhs, Frac::zero(), 24).is_none());
    }

    #[test]
    fn residue_field_constraints_find_a_unique_homogeneous_mode() {
        let g = frac(&[1], &[1, 0, 1]);
        let a = frac(&[2], &[1, 0, 1]).add(&frac(&[1], &[0, 1])).unwrap();
        assert_eq!(logarithmic_resonance(&a, &g, 24), Ok(Some(-2)));
        assert_eq!(
            logarithmic_resonance(&Frac::zero(), &frac(&[1], &[0, 1]), 24),
            Err(RdeError::Arithmetic)
        );
    }

    #[test]
    fn gaussian_resonance_can_be_present_at_only_one_conjugate_pole() {
        // y=1/(x-i) solves y'+2i/(x^2+1)*y=-1/(x^2+1). The residue at
        // i is +1 and at -i is -1. The RHS has only simple poles, so the
        // pole of y requires finding the positive Gaussian resonance.
        let zero = Frac::zero();
        let phase = frac(&[2], &[1, 0, 1]);
        let rhs = frac(&[-1], &[1, 0, 1]);
        assert_eq!(
            phase_denominator(&zero, &phase, &rhs.den, 24),
            Ok(rhs.den.clone())
        );
        assert!(
            solve_rational_phase(&zero, &phase, &rhs, &zero, 24)
                .unwrap()
                .is_some()
        );
    }

    #[test]
    fn gaussian_resonance_uses_only_simple_poles_after_cancellation() {
        // (x+i)/(x^2+1)^2 has one simple pole, at -i, after exact
        // cancellation. Scaling its imaginary and real parts gives an
        // integer residue there, even though both real denominators
        // originally have only repeated factors.
        let real = frac(&[0, -4], &[1, 0, 2, 0, 1]);
        let phase = frac(&[-4], &[1, 0, 2, 0, 1]);
        assert_eq!(
            phase_denominator(&real, &phase, &[Q::one()], 24),
            Ok(frac(&[1], &[1, 0, 1]).den)
        );
    }

    #[test]
    fn tangent_pole_resonance_uses_simple_algebraic_residues() {
        let cases = [
            // i/x has imaginary, hence nonrational, residue at zero.
            frac(&[1], &[0, 1]),
            // At a pole of 1/(x²+2) the imaginary residue becomes a
            // real irrational number: the scalar square is nonrational.
            frac(&[1], &[2, 0, 1]),
            // In the cubic residue field the square need not be scalar.
            frac(&[1], &[-2, 0, 0, 1]),
        ];
        for rate in cases {
            assert_eq!(phase_is_transcendental(&rate, 24), Ok(true));
            let imag = rate.scale_poly(&[Q::from_integer((-3).into())]).unwrap();
            assert_eq!(phase_pole_resonance(&Frac::zero(), &imag, &rate, 24), Ok(3));
        }
    }

    #[test]
    fn phase_transcendence_uses_the_gaussian_residue_field() {
        // exp(i log(x)) has the nonrational residue i at 0.
        assert_eq!(phase_is_transcendental(&frac(&[1], &[0, 1]), 24), Ok(true));
        // exp(i atan(x)) is algebraic: the two residues are +1/2 and -1/2.
        assert_eq!(
            phase_is_transcendental(&frac(&[1], &[1, 0, 1]), 24),
            Ok(false)
        );
        // An irregular pole at infinity suffices without residue work.
        assert_eq!(phase_is_transcendental(&frac(&[0, 1], &[1]), 24), Ok(true));
    }
}
