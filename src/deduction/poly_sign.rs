//! Nonlinear real arithmetic sign checking (`PolySignChecker`).
//!
//! Bridges [`crate::rules::solve::qe_cad`] as an untrusted search oracle that
//! emits CAD sample-cell or sum-of-squares (SOS) sign witnesses, which are
//! independently verified by [`PolySignChecker`] inside `src/deduction/`.

use num_traits::Signed;
use num_traits::Zero;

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
                vars: _,
                polys,
                assumptions: witness_assumptions,
                cells,
            } => {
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
        for (weight, basis) in terms {
            if weight.is_negative() {
                return Err(ProofDiagnostic::new(goal)
                    .with_attempted("PolySignChecker::verify_sos")
                    .with_counterexample("negative SOS weight"));
            }
            let Some(sq_raw) = basis.mul(basis, usize::MAX) else {
                return Err(ProofDiagnostic::new(goal)
                    .with_attempted("PolySignChecker::verify_sos")
                    .with_budget_exhausted(true));
            };
            let sq = sq_raw.scale(weight);
            reconstructed = reconstructed.add(&sq);
        }
        if &reconstructed != poly {
            return Err(ProofDiagnostic::new(goal)
                .with_attempted("PolySignChecker::verify_sos")
                .with_counterexample("SOS expansion does not equal target polynomial"));
        }
        let holds = match target {
            | Relation::Ge => !constant.is_negative(),
            | Relation::Gt => constant.is_positive(),
            | Relation::Ne => constant.is_positive(),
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
        for cell in cells {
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
    if assumptions.is_empty()
        && matches!(
            target,
            Relation::Ge | Relation::Gt | Relation::Ne | Relation::Eq
        )
        && let Some(sos) = try_diagonal_sos(poly)
        && PolySignChecker::verify(&sos, poly, assumptions, target).is_ok()
    {
        return Ok(sos);
    }
    // O(1) fast path for constant polynomials (no variables in any monomial).
    if assumptions.is_empty() && poly.terms().all(|(m, _)| m.is_empty()) {
        let c = poly
            .terms()
            .next()
            .map_or_else(Rational::zero, |(_, coeff)| coeff.clone());
        let sign = if c.is_positive() {
            1
        } else if c.is_negative() {
            -1
        } else {
            0
        };
        let witness = PolySignWitness::CadCells {
            vars,
            polys: vec![poly.clone()],
            assumptions: Vec::new(),
            cells: vec![CadCellWitness {
                signs: vec![sign],
                rational_sample: Some(vec![Rational::zero(); vars]),
                open: vec![true; vars],
            }],
        };
        PolySignChecker::verify(&witness, poly, assumptions, target)?;
        return Ok(witness);
    }

    let mut polys = Vec::with_capacity(1 + assumptions.len());
    polys.push(poly.clone());
    let mut rels = Vec::with_capacity(assumptions.len());
    for (ap, ar) in assumptions {
        polys.push(ap.clone());
        rels.push(*ar);
    }

    let limits = CadLimits::default();
    let Some((raw_cells, _, _)) =
        qe_cad::cells_with_fallback(&polys, vars, CadProjectionKind::McCallum, &limits)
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
                    .iter()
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

    let witness = PolySignWitness::CadCells {
        vars,
        polys,
        assumptions: rels,
        cells,
    };
    PolySignChecker::verify(&witness, poly, assumptions, target)?;
    Ok(witness)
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
    assumptions: &[(Vec<(Vec<(u32, u32)>, Rational)>, Relation)],
    target: Relation,
) -> Result<PolySignWitness, ProofDiagnostic> {
    let build_poly = |raw: &[(Vec<(u32, u32)>, Rational)]| -> MPoly {
        let mut acc = MPoly::zero();
        for (mono, coeff) in raw {
            let term = MPoly::monomial(mono.clone(), coeff.clone());
            acc = acc.add(&term);
        }
        acc
    };
    let poly = build_poly(terms);
    let built_assumptions: Vec<(MPoly, Relation)> = assumptions
        .iter()
        .map(|(raw, rel)| (build_poly(raw), *rel))
        .collect();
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
}
