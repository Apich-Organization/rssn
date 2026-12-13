//! Nonlinear real arithmetic sign checking (`PolySignChecker`).
//!
//! Bridges [`crate::rules::solve::qe_cad`] as an untrusted search oracle that
//! emits CAD sample-cell or sum-of-squares (SOS) sign witnesses, which are
//! independently verified by [`PolySignChecker`] inside `src/deduction/`.

mod gram;

use num_traits::Signed;
use num_traits::Zero;

use crate::kernels::par;
use crate::rules::solve::qe_cad;
pub use crate::rules::solve::qe_cad::CadCertificate;
pub use crate::rules::solve::qe_cad::CadCoordinate;
pub use crate::rules::solve::qe_cad::CadDecision;
use crate::rules::solve::qe_cad::CadLimits;
pub use crate::rules::solve::qe_cad::CadProjectionKind;
pub use crate::rules::solve::qe_cad::CadQuantifier;
pub use crate::rules::solve::qe_cad::CadSamplePoint;
use crate::rules::solve::qe_poly::MPoly;

use super::ProofDiagnostic;
use super::Rational;
use super::Relation;

/// A verified cell sample from a cylindrical algebraic decomposition.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct CadCellWitness {
    /// Signs of the input polynomials at this cell's sample point (`-1`, `0`, `1`).
    pub signs: Vec<i32>,
    /// Exact rational sample coordinates when the cell's sample point lies in `Q^n`.
    pub rational_sample: Option<Vec<Rational>>,
    /// Whether each coordinate is a sector (open interval) vs section (root).
    pub open: Vec<bool>,
}

/// An untrusted-oracle witness for a multivariate polynomial sign judgment.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum PolySignWitness {
    /// Sum-of-squares certificate: `poly == constant + sum_i weight_i * basis_i^2`.
    Sos {
        /// Constant offset.
        constant: Rational,
        /// Nonnegative weights paired with polynomial squares.
        terms: Vec<(Rational, MPoly)>,
    },
    /// CAD decomposition sample-cell witness over `R^vars`.
    CadCells {
        /// Number of variables.
        vars: usize,
        /// Input polynomials (`polys[0]` is the goal polynomial; `polys[1..]` are assumptions).
        polys: Vec<MPoly>,
        /// Assumption relations corresponding to `polys[1..]`.
        assumptions: Vec<Relation>,
        /// Exhaustive sign-invariant cells returned by the CAD oracle.
        cells: Vec<CadCellWitness>,
    },
}

/// Small trusted checker for nonlinear polynomial sign witnesses.
#[derive(Copy, Clone, Debug, Default)]
pub struct PolySignChecker;

impl PolySignChecker {
    /// Independently checks that `witness` establishes `poly <target> 0` under
    /// `assumptions`.
    ///
    /// # Errors
    /// Returns a structured [`ProofDiagnostic`] if the witness is invalid or
    /// contains a counterexample cell.
    pub fn verify(
        witness: &PolySignWitness,
        poly: &MPoly,
        assumptions: &[(MPoly, Relation)],
        target: Relation,
    ) -> Result<(), ProofDiagnostic> {
        let goal = format!("{poly:?} {target:?} 0");
        match witness {
            | PolySignWitness::Sos { constant, terms } => {
                Self::verify_sos(poly, constant, terms, target, &goal)
            },
            | PolySignWitness::CadCells {
                vars,
                polys,
                assumptions: witness_assumptions,
                cells,
            } => {
                if polys.len() != assumptions.len().saturating_add(1)
                    || polys.first() != Some(poly)
                    || polys.iter().skip(1).ne(assumptions.iter().map(|(p, _)| p))
                    || witness_assumptions
                        .iter()
                        .ne(assumptions.iter().map(|(_, r)| r))
                {
                    return Err(ProofDiagnostic::new(goal)
                        .with_attempted("PolySignChecker::verify_cad")
                        .with_counterexample("goal or assumptions differ from the CAD input"));
                }
                // Sign vectors alone do not witness coverage. Rebuild the
                // exact canonical table, including irrational sections.
                let canonical = compact_cells(polys, *vars, &goal)?;
                if cells != &canonical {
                    return Err(ProofDiagnostic::new(goal)
                        .with_attempted("PolySignChecker::verify_cad")
                        .with_counterexample("incomplete or altered CAD table"));
                }
                Self::verify_cad(
                    poly,
                    assumptions,
                    target,
                    polys,
                    witness_assumptions,
                    cells,
                    &goal,
                )
            },
        }
    }

    fn verify_sos(
        poly: &MPoly,
        constant: &Rational,
        terms: &[(Rational, MPoly)],
        target: Relation,
        goal: &str,
    ) -> Result<(), ProofDiagnostic> {
        let mut reconstructed = MPoly::constant(constant.clone());
        let limits = CadLimits::default();
        let exhausted = || {
            ProofDiagnostic::new(goal)
                .with_attempted("PolySignChecker::verify_sos")
                .with_budget_exhausted(true)
        };
        // Keep the sum sparse and cap the number of multiplication pairs
        // live across all workers. One dense square runs alone. For
        // diagonal inputs the accumulator is updated once per monomial.
        let mut pending = terms;
        let mut remaining = limits.steps;
        while !pending.is_empty() {
            if crate::cancellation::is_cancelled() {
                return Err(exhausted());
            }
            let mut work = 0_usize;
            let mut count = 0_usize;
            for (weight, basis) in pending.iter().take(256) {
                let pairs = basis
                    .len()
                    .checked_mul(basis.len())
                    .ok_or_else(exhausted)?
                    .max(1);
                if count != 0 && work.saturating_add(pairs) > 16_384 {
                    break;
                }
                if weight.is_negative() {
                    return Err(ProofDiagnostic::new(goal)
                        .with_attempted("PolySignChecker::verify_sos")
                        .with_counterexample("negative SOS weight"));
                }
                if basis
                    .terms()
                    .any(|(m, _)| m.iter().any(|&(_, e)| e.checked_mul(2).is_none()))
                {
                    return Err(ProofDiagnostic::new(goal)
                        .with_attempted("PolySignChecker::verify_sos")
                        .with_counterexample("SOS basis exponent overflow"));
                }
                remaining = remaining.checked_sub(pairs).ok_or_else(exhausted)?;
                work = work.saturating_add(pairs);
                count = count.saturating_add(1);
            }
            let (batch, rest) = pending.split_at(count);
            let cap = limits.terms;
            let squares = par::map_slice(batch, 16, |(_, basis)| basis.mul(basis, cap));
            for ((weight, _), square) in batch.iter().zip(squares) {
                let square = square.ok_or_else(exhausted)?;
                for (monomial, coefficient) in square.terms() {
                    reconstructed.add_term(monomial.clone(), &(coefficient * weight));
                    if reconstructed.len() > cap {
                        return Err(exhausted());
                    }
                }
            }
            pending = rest;
        }
        if &reconstructed != poly {
            return Err(ProofDiagnostic::new(goal)
                .with_attempted("PolySignChecker::verify_sos")
                .with_counterexample("SOS expansion does not equal target polynomial"));
        }
        let holds = match target {
            | Relation::Ge => !constant.is_negative(),

            | Relation::Gt | Relation::Ne => constant.is_positive(),
            | Relation::Eq => constant.is_zero() && terms.is_empty(),
            | Relation::Le | Relation::Lt => false,
        };
        if holds {
            Ok(())
        } else {
            Err(ProofDiagnostic::new(goal)
                .with_attempted("PolySignChecker::verify_sos")
                .with_counterexample("constant term does not satisfy target relation"))
        }
    }

    fn verify_cad(
        poly: &MPoly,
        assumptions: &[(MPoly, Relation)],
        target: Relation,
        polys: &[MPoly],
        witness_assumptions: &[Relation],
        cells: &[CadCellWitness],
        goal: &str,
    ) -> Result<(), ProofDiagnostic> {
        if polys.first() != Some(poly) || cells.is_empty() {
            return Err(ProofDiagnostic::new(goal)
                .with_attempted("PolySignChecker::verify_cad")
                .with_counterexample("empty or mismatched CAD witness"));
        }
        if assumptions.len() != witness_assumptions.len()
            || assumptions
                .iter()
                .zip(polys.iter().skip(1))
                .any(|((ap, _ar), wp)| ap != wp)
            || assumptions
                .iter()
                .zip(witness_assumptions)
                .any(|((_, ar), wr)| ar != wr)
        {
            return Err(ProofDiagnostic::new(goal)
                .with_attempted("PolySignChecker::verify_cad")
                .with_counterexample("assumption mismatch in CAD witness"));
        }
        let check_cell = |cell: &CadCellWitness| {
            if crate::cancellation::is_cancelled() {
                return Err(ProofDiagnostic::new(goal)
                    .with_attempted("PolySignChecker::verify_cad")
                    .with_budget_exhausted(true));
            }
            if cell.signs.len() != polys.len() {
                return Err(ProofDiagnostic::new(goal)
                    .with_attempted("PolySignChecker::verify_cad")
                    .with_counterexample("malformed cell sign vector"));
            }
            // If the sample point is rational, independently verify all signs
            // by exact rational polynomial evaluation.
            if let Some(coords) = &cell.rational_sample {
                for (p, &claimed_sign) in polys.iter().zip(&cell.signs) {
                    let Some(val) = p.eval_rational(coords) else {
                        return Err(ProofDiagnostic::new(goal)
                            .with_attempted("PolySignChecker::verify_cad")
                            .with_counterexample("rational sample arity mismatch"));
                    };
                    let actual_sign = if val.is_positive() {
                        1
                    } else if val.is_negative() {
                        -1
                    } else {
                        0
                    };
                    if actual_sign != claimed_sign {
                        return Err(ProofDiagnostic::new(goal)
                            .with_attempted("PolySignChecker::verify_cad")
                            .with_counterexample(format!(
                                "rational sample {coords:?} sign mismatch: expected {actual_sign}, got {claimed_sign}"
                            )));
                    }
                }
            }
            let assumptions_hold = witness_assumptions
                .iter()
                .enumerate()
                .all(|(i, rel)| sign_satisfies(cell.signs[i + 1], *rel));
            if assumptions_hold && !sign_satisfies(cell.signs[0], target) {
                let cx = cell.rational_sample.as_ref().map_or_else(
                    || format!("cell signs {:?}", cell.signs),
                    |s| format!("{s:?}"),
                );
                return Err(ProofDiagnostic::new(goal)
                    .with_attempted("PolySignChecker::verify_cad")
                    .with_counterexample(cx));
            }
            Ok(())
        };
        // Bounded batches preserve the first failing cell in canonical
        // order without retaining a diagnostic for every rejected cell.
        for batch in cells.chunks(256) {
            for checked in par::map_slice(batch, 16, check_cell) {
                checked?;
            }
        }
        Ok(())
    }
}

const fn sign_satisfies(
    sign: i32,
    rel: Relation,
) -> bool {
    match rel {
        | Relation::Eq => sign == 0,
        | Relation::Ne => sign != 0,
        | Relation::Lt => sign < 0,
        | Relation::Le => sign <= 0,
        | Relation::Gt => sign > 0,
        | Relation::Ge => sign >= 0,
    }
}

/// Attempts a fast diagonal SOS decomposition for `poly` (pure even-exponent
/// monomials with nonnegative coefficients).
#[must_use]
pub fn try_diagonal_sos(poly: &MPoly) -> Option<PolySignWitness> {
    let mut constant = Rational::zero();
    let mut terms = Vec::new();
    for (mono, coeff) in poly.terms() {
        if mono.is_empty() {
            constant = coeff.clone();
            continue;
        }
        if coeff.is_negative() {
            return None;
        }
        let mut half_powers = Vec::with_capacity(mono.len());
        for &(var, exp) in mono {
            if exp % 2 != 0 {
                return None;
            }
            half_powers.push((var, exp / 2));
        }
        let basis = MPoly::monomial(half_powers, Rational::from_integer(1.into()));
        terms.push((coeff.clone(), basis));
    }
    Some(PolySignWitness::Sos { constant, terms })
}

/// Try a diagonal certificate first, then a sparse rational Gram lift.
/// Even exponents that occur with negative coefficients can still be
/// cross terms, e.g. the middle term of (x² - y²)².
pub fn try_sparse_sos(poly: &MPoly) -> Option<PolySignWitness> {
    if let Some(diagonal) = try_diagonal_sos(poly) {
        return Some(diagonal);
    }
    gram::decompose(poly)
}

/// Uses [`qe_cad::cells`] as an untrusted oracle to search for a verified
/// [`PolySignWitness`] proving `poly <target> 0` under `assumptions`.
///
/// # Errors
/// Returns a structured [`ProofDiagnostic`] if the oracle hits its budget, a
/// counterexample cell is found, or verification fails.
pub fn prove_poly_sign(
    poly: &MPoly,
    vars: usize,
    assumptions: &[(MPoly, Relation)],
    target: Relation,
) -> Result<PolySignWitness, ProofDiagnostic> {
    let goal = format!("{poly:?} {target:?} 0");
    if matches!(
        target,
        Relation::Ge | Relation::Gt | Relation::Ne | Relation::Eq
    ) && let Some(sos) = try_sparse_sos(poly)
        && PolySignChecker::verify(&sos, poly, assumptions, target).is_ok()
    {
        return Ok(sos);
    }
    let mut polys = Vec::with_capacity(1 + assumptions.len());
    polys.push(poly.clone());
    let mut rels = Vec::with_capacity(assumptions.len());
    for (ap, ar) in assumptions {
        polys.push(ap.clone());
        rels.push(*ar);
    }

    let cells = compact_cells(&polys, vars, &goal)?;
    // Freshly constructed table: reuse the exact lift. Public replay
    // reconstructs it before checking any externally supplied cells.
    PolySignChecker::verify_cad(poly, assumptions, target, &polys, &rels, &cells, &goal)?;
    Ok(PolySignWitness::CadCells {
        vars,
        polys,
        assumptions: rels,
        cells,
    })
}

fn compact_cells(
    polys: &[MPoly],
    vars: usize,
    goal: &str,
) -> Result<Vec<CadCellWitness>, ProofDiagnostic> {
    // Recursive lifting costs at least one stack frame per axis. The
    // scalar work limit alone cannot bound the recursion depth.
    const MAX_CAD_AXES: usize = 64;
    let limits = CadLimits::default();
    if vars > MAX_CAD_AXES
        || polys.iter().any(|p| {
            p.terms()
                .any(|(m, _)| m.iter().any(|&(_, degree)| degree > limits.degree))
        })
    {
        return Err(ProofDiagnostic::new(goal)
            .with_attempted("PolySignChecker::lifting_limits")
            .with_budget_exhausted(true));
    }
    if polys.iter().any(|poly| {
        poly.terms()
            .any(|(m, _)| m.iter().any(|&(i, _)| i as usize >= vars))
    }) {
        return Err(ProofDiagnostic::new(goal).with_attempted("PolySignChecker::variable_range"));
    }
    if polys.iter().all(|p| p.as_constant().is_some()) {
        let signs = polys
            .iter()
            .map(|p| {
                let value = p.as_constant().unwrap_or_default();
                if value.is_positive() {
                    1
                } else if value.is_negative() {
                    -1
                } else {
                    0
                }
            })
            .collect();
        return Ok(vec![CadCellWitness {
            signs,
            rational_sample: Some(vec![Rational::zero(); vars]),
            open: vec![true; vars],
        }]);
    }

    let Some((raw_cells, _, _)) =
        qe_cad::cells_with_fallback(polys, vars, CadProjectionKind::McCallum, &limits)
    else {
        return Err(ProofDiagnostic::new(goal)
            .with_attempted_all(["PolySignChecker::sos", "qe_cad::cells_with_fallback"])
            .with_budget_exhausted(true));
    };

    let cells = raw_cells
        .into_iter()
        .map(|cell| {
            let rational_sample = if cell.field.degree() == 1 {
                cell.sample
                    .into_iter()
                    .map(|elem| elem.constant())
                    .collect::<Option<Vec<Rational>>>()
            } else {
                None
            };
            CadCellWitness {
                signs: cell.signs,
                rational_sample,
                open: cell.open,
            }
        })
        .collect();

    Ok(cells)
}

type SparseTerm = (Vec<(u32, u32)>, Rational);

fn read_sparse(
    terms: &[(Vec<(u32, u32)>, Rational)],
    vars: usize,
) -> Result<MPoly, ProofDiagnostic> {
    let mut poly = MPoly::zero();
    for (mono, coeff) in terms {
        if mono.iter().any(|&(i, e)| i as usize >= vars || e == 0)
            || !mono.iter().map(|&(i, _)| i).is_sorted_by(|a, b| a < b)
        {
            return Err(ProofDiagnostic::new("sparse polynomial sign")
                .with_attempted("prove_sparse_poly_sign")
                .with_counterexample(
                    "expected distinct ascending variable indices in range and positive powers",
                ));
        }
        poly.add_term(mono.clone(), coeff);
    }
    Ok(poly)
}

impl PolySignChecker {
    /// Attempt one assumption-free sign certificate before a case split.
    /// This entry never allocates a CAD. Failure is inconclusive.
    #[must_use]
    pub fn prove_sparse_sos(
        terms: &[(Vec<(u32, u32)>, Rational)],
        vars: usize,
        target: Relation,
    ) -> Option<PolySignWitness> {
        let poly = read_sparse(terms, vars).ok()?;
        let witness = try_sparse_sos(&poly)?;
        Self::verify(&witness, &poly, &[], target).ok()?;
        Some(witness)
    }
}

/// Public sparse-term entry point for proving multivariate polynomial sign
/// judgments without exposing internal `MPoly` representation.
///
/// Each term is `(monomial_powers, coefficient)` where `monomial_powers` is a
/// sorted list of `(var_index, exponent)` pairs with `exponent > 0`.
///
/// # Errors
/// Returns a structured [`ProofDiagnostic`] if the sign claim cannot be
/// verified or a counterexample is found.
pub fn prove_sparse_poly_sign(
    terms: &[(Vec<(u32, u32)>, Rational)],
    vars: usize,
    assumptions: &[(Vec<SparseTerm>, Relation)],
    target: Relation,
) -> Result<PolySignWitness, ProofDiagnostic> {
    let poly = read_sparse(terms, vars)?;
    let built_assumptions = assumptions
        .iter()
        .map(|(raw, rel)| read_sparse(raw, vars).map(|p| (p, *rel)))
        .collect::<Result<Vec<_>, _>>()?;
    prove_poly_sign(&poly, vars, &built_assumptions, target)
}

/// Builds and independently verifies a full graph-independent [`CadCertificate`]
/// proving `poly <target> 0` under `assumptions` over `R^vars`.
///
/// # Errors
/// Returns a structured [`ProofDiagnostic`] if the decomposition exceeds budgets,
/// verification fails, or a counterexample cell is found.
pub fn certify_poly_sign(
    poly: &MPoly,
    vars: usize,
    assumptions: &[(MPoly, Relation)],
    target: Relation,
) -> Result<CadCertificate, ProofDiagnostic> {
    let goal = format!("{poly:?} {target:?} 0");
    let mut polys = Vec::with_capacity(1 + assumptions.len());
    polys.push(poly.clone());
    let mut rels = Vec::with_capacity(assumptions.len());
    for (ap, ar) in assumptions {
        polys.push(ap.clone());
        rels.push(*ar);
    }
    let Some(cert) = qe_cad::certify_decide(&polys, vars, CadQuantifier::Forall, &|signs| {
        let assumptions_hold = rels
            .iter()
            .enumerate()
            .all(|(i, rel)| sign_satisfies(signs[i + 1], *rel));
        !assumptions_hold || sign_satisfies(signs[0], target)
    }) else {
        return Err(ProofDiagnostic::new(goal)
            .with_attempted("qe_cad::certify_decide")
            .with_budget_exhausted(true));
    };
    if let Err(err) = cert.verify() {
        return Err(ProofDiagnostic::new(goal)
            .with_attempted("CadCertificate::verify")
            .with_counterexample(err));
    }
    if cert.decision != CadDecision::Forall {
        let cx = cert
            .cells
            .iter()
            .find(|c| !c.satisfies_formula)
            .map_or_else(
                || "counterexample cell".to_string(),
                |c| format!("cell signs {:?}", c.signs),
            );
        return Err(ProofDiagnostic::new(goal)
            .with_attempted("certify_poly_sign")
            .with_counterexample(cx));
    }
    Ok(cert)
}

#[cfg(test)]
mod tests {
    use num_bigint::BigInt;

    use super::*;

    fn int_poly_const(n: i64) -> MPoly {
        MPoly::constant(Rational::from_integer(BigInt::from(n)))
    }

    #[test]
    fn certify_poly_sign_proves_valid_and_rejects_counterexample() {
        let x = MPoly::variable(0);
        let y = MPoly::variable(1);
        // x^2 + y^2 + 1 > 0 everywhere in R^2
        let pos = x
            .pow(2, 100)
            .unwrap_or_default()
            .add(&y.pow(2, 100).unwrap_or_default())
            .add(&int_poly_const(1));
        let cert = certify_poly_sign(&pos, 2, &[], Relation::Gt).expect("valid sign cert");
        assert_eq!(cert.decision, CadDecision::Forall);
        assert!(cert.verify().is_ok());

        // x^2 + y^2 - 1 > 0 fails at (0, 0)
        let circle = x
            .pow(2, 100)
            .unwrap_or_default()
            .add(&y.pow(2, 100).unwrap_or_default())
            .sub(&int_poly_const(1));
        assert!(certify_poly_sign(&circle, 2, &[], Relation::Gt).is_err());
    }

    #[test]
    fn exact_schur_complement_certifies_shifted_singular_forms_and_lifts() {
        let x = MPoly::variable(0);
        let y = MPoly::variable(1);
        let one = int_poly_const(1);
        let square = |p: &MPoly| p.pow(2, 100).unwrap();
        let shifted = square(&x.sub(&y).add(&one));
        let lifted = square(&square(&x).sub(&square(&y)));
        for p in [shifted, lifted] {
            let w = try_sparse_sos(&p).unwrap();
            assert!(PolySignChecker::verify(&w, &p, &[], Relation::Ge).is_ok());
            assert!(PolySignChecker::verify(&w, &p, &[], Relation::Gt).is_err());
            let strict = p.add(&one);
            let proof = prove_poly_sign(&strict, 2, &[], Relation::Gt).unwrap();
            assert!(matches!(proof, PolySignWitness::Sos { .. }));
        }
        let indefinite = square(&x).add(&x.mul(&y, 100).unwrap());
        assert!(try_sparse_sos(&indefinite).is_none());
    }

    #[test]
    fn compact_cad_replay_rejects_missing_cells_and_inconsistent_arity() {
        let x = MPoly::variable(0);
        let assumptions = vec![(x.clone(), Relation::Gt)];
        let mut witness = prove_poly_sign(&x, 1, &assumptions, Relation::Gt).unwrap();
        assert!(PolySignChecker::verify(&witness, &x, &assumptions, Relation::Gt).is_ok());
        let PolySignWitness::CadCells { cells, .. } = &mut witness else {
            panic!("expected a cell table")
        };
        cells.pop();
        assert!(PolySignChecker::verify(&witness, &x, &assumptions, Relation::Gt).is_err());
        for malformed in [vec![(0, 1), (0, 1)], vec![(1, 2)], vec![(0, 0)]] {
            let input = vec![(malformed, Rational::from_integer(1.into()))];
            assert!(prove_sparse_poly_sign(&input, 1, &[], Relation::Ge).is_err());
        }
    }
}
