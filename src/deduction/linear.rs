//! Fourier–Motzkin projection, sparse dual simplex and independent replay
//! of nonnegative rational combinations of premises.

mod tableau;

use std::collections::BTreeMap;
use std::collections::BTreeSet;

use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

use super::Atom;
use super::Certificate;
use super::Comparison;
use super::Proof;
use super::Rational;
use super::RealForm;
use super::Relation;

const MAX_BRANCHES: usize = 32;
const MAX_ROWS: usize = 512;
pub(super) const MAX_COMBINATIONS: usize = 4096;

#[derive(Clone)]
struct Row {
    form: RealForm,
    strict: bool,
    premise: Option<usize>,
}

impl Row {
    fn contradiction(&self) -> bool {
        self.form.coefficients.is_empty()
            && (self.form.constant.is_positive() || (self.strict && self.form.constant.is_zero()))
    }

    fn add_scaled(
        &mut self,
        other: &Self,
        factor: &Rational,
    ) {
        self.form.add_scaled(&other.form, factor);
        self.strict |= other.strict && factor.is_positive();
    }
}

fn branches(
    context: &[Comparison],
    goal: Option<&Comparison>,
) -> Option<Vec<Vec<Row>>> {
    let hypotheses = context.iter().chain(goal);
    if hypotheses.clone().count() > MAX_ROWS {
        return None;
    }
    let mut cases = vec![vec![]];
    let mut squares = BTreeSet::new();
    for (index, hypothesis) in hypotheses.enumerate() {
        for atom in hypothesis.form.coefficients.keys() {
            if let Atom::Square(_) = atom {
                squares.insert(atom.clone());
            }
        }
        let row = Row {
            form: hypothesis.form.clone(),
            strict: matches!(hypothesis.relation, Relation::Ne | Relation::Lt),
            premise: (index < context.len()).then_some(index),
        };
        let reverse = || {
            Row {
                form: row.form.clone().scale(&(-Rational::one())),
                strict: row.strict,
                premise: row.premise,
            }
        };
        match hypothesis.relation {
            | Relation::Eq => {
                let reverse = reverse();
                for case in &mut cases {
                    case.push(row.clone());
                    case.push(reverse.clone());
                }
            },
            | Relation::Ne => {
                if cases.len() >= MAX_BRANCHES {
                    return None;
                }
                let reverse = reverse();
                let mut other_cases = cases.clone();
                for case in &mut cases {
                    case.push(row.clone());
                }
                for case in &mut other_cases {
                    case.push(reverse.clone());
                }
                cases.append(&mut other_cases);
            },
            | Relation::Lt | Relation::Le => {
                for case in &mut cases {
                    case.push(row.clone());
                }
            },
            | Relation::Gt | Relation::Ge => return None,
        }
    }
    let nonnegative = squares.into_iter().map(|square| {
        Row {
            form: RealForm::atom(square).scale(&(-Rational::one())),
            strict: false,
            premise: None,
        }
    });
    let nonnegative = nonnegative.collect::<Vec<_>>();
    for case in &mut cases {
        if case.len().saturating_add(nonnegative.len()) > MAX_ROWS {
            return None;
        }
        case.extend_from_slice(&nonnegative);
    }
    Some(cases)
}

pub(super) fn check(
    context: &[Comparison],
    goal: Option<&Comparison>,
    proof: &Certificate,
) -> bool {
    check_with_usage(context, goal, proof, |_| {})
}

/// A checked row contributes only when its multiplier is nonzero. The
/// abstract squares and the negated goal are not context premises.
pub(super) fn check_with_usage(
    context: &[Comparison],
    goal: Option<&Comparison>,
    proof: &Certificate,
    mut use_premise: impl FnMut(usize),
) -> bool {
    let Proof::LinearContradiction(leaves) = &proof.0 else {
        return false;
    };
    let Some(cases) = branches(context, goal) else {
        return false;
    };
    cases.len() == leaves.len()
        && cases.iter().zip(leaves).all(|(rows, weights)| {
            if weights.len() > rows.len() {
                return false;
            }
            let mut combined = Row {
                form: RealForm::default(),
                strict: false,
                premise: None,
            };
            for (index, factor) in weights {
                let Some(row) = rows.get(*index) else {
                    return false;
                };
                if factor.is_negative() {
                    return false;
                }
                combined.add_scaled(row, factor);
                if factor.is_positive()
                    && let Some(premise) = row.premise
                {
                    use_premise(premise);
                }
            }
            combined.contradiction()
        })
}

pub(super) fn search(
    context: &[Comparison],
    goal: Option<&Comparison>,
) -> Option<Certificate> {
    let mut fuel = MAX_COMBINATIONS;
    search_with_fuel(context, goal, &mut fuel)
}

pub(super) fn search_with_fuel(
    context: &[Comparison],
    goal: Option<&Comparison>,
    fuel: &mut usize,
) -> Option<Certificate> {
    let leaves = branches(context, goal)?
        .into_iter()
        .map(|case| eliminate(case, fuel))
        .collect::<Option<Vec<_>>>()?;
    Some(Certificate(Proof::LinearContradiction(leaves)))
}

struct Derived {
    row: Row,
    weights: BTreeMap<usize, Rational>,
}

fn eliminate(
    case: Vec<Row>,
    fuel: &mut usize,
) -> Option<Vec<(usize, Rational)>> {
    let mut rows = case
        .into_iter()
        .enumerate()
        .map(|(index, row)| {
            Derived {
                row,
                weights: BTreeMap::from([(index, Rational::one())]),
            }
        })
        .collect::<Vec<_>>();
    loop {
        if let Some(conflict) = rows.iter().find(|row| row.row.contradiction()) {
            return Some(conflict.weights.clone().into_iter().collect());
        }
        rows.retain(|row| !row.row.form.coefficients.is_empty());
        let (eliminate, pairs, incident) = cheapest_atom(&rows)?;
        // Project sparse columns cheaply, including one-sided variables at
        // zero combination cost. Switch *before* constructing a Cartesian
        // product that would expand the system or exhaust the row budget.
        // The tableau consumes the already projected proof rows.
        if pairs > incident || pairs > *fuel {
            return tableau::refute(&rows, fuel);
        }
        let mut positive = Vec::new();
        let mut negative = Vec::new();
        let mut keep = Vec::new();
        for row in rows {
            match row.row.form.coefficients.get(&eliminate) {
                | Some(coefficient) if coefficient.is_positive() => positive.push(row),
                | Some(_) => negative.push(row),
                | None => keep.push(row),
            }
        }

        *fuel = fuel.checked_sub(pairs)?;
        if keep.len().saturating_add(pairs) > MAX_ROWS {
            return None;
        }
        for above in &positive {
            let leading = above.row.form.coefficients.get(&eliminate)?;
            for below in &negative {
                let trailing = below.row.form.coefficients.get(&eliminate)?;
                let factor = -leading / trailing;
                let mut row = above.row.clone();
                row.add_scaled(&below.row, &factor);
                let mut weights = above.weights.clone();
                for (index, weight) in &below.weights {
                    *weights.entry(*index).or_default() += weight * &factor;
                }
                if row.contradiction() {
                    return Some(weights.into_iter().collect());
                }
                if !row.form.coefficients.is_empty() {
                    keep.push(Derived { row, weights });
                }
            }
        }
        rows = keep;
    }
}

fn cheapest_atom(rows: &[Derived]) -> Option<(Atom, usize, usize)> {
    let mut counts = BTreeMap::<&Atom, (usize, usize)>::new();
    for row in rows {
        for (atom, coefficient) in &row.row.form.coefficients {
            let (positive, negative) = counts.entry(atom).or_default();
            if coefficient.is_positive() {
                *positive = positive.saturating_add(1);
            } else {
                *negative = negative.saturating_add(1);
            }
        }
    }
    counts
        .into_iter()
        .min_by_key(|(_, (positive, negative))| positive.saturating_mul(*negative))
        .map(|(atom, (positive, negative))| {
            (
                atom.clone(),
                positive.saturating_mul(negative),
                positive.saturating_add(negative),
            )
        })
}
