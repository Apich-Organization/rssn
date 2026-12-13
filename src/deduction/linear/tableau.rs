//! Feasibility simplex on a sparse dictionary with exact infinitesimals.
//!
//! Each projected inequality introduces a variable
//! `s_i = a_i x + b_i + [strict_i] ε ≤ 0`. The atoms x are unrestricted.
//! Nonbasic variables are always zero. The dictionary stores a basic
//! variable as an affine function of nonbasics. Only right-hand sides use
//! ε, so lexicographic pairs of rationals suffice, even after pivoting.
//!
//! An infeasible basic slack can be decreased using any free nonbasic or
//! any nonbasic slack with a positive coefficient. When neither exists,
//! `s_i + Σ (-d_ij) s_j = c + e ε > 0` is a contradiction with nonnegative
//! multipliers. Substituting the projection witnesses gives a certificate
//! in the original row numbering. Replay never sees a tableau or ε.

use std::collections::BTreeMap;

use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;
use rayon::prelude::*;

use super::Derived;
use super::Rational;

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Variable {
    Free(usize),
    Slack(usize),
}

struct Equation {
    basic: Variable,
    constant: Rational,
    epsilon: Rational,
    terms: BTreeMap<Variable, Rational>,
}

impl Equation {
    fn violated(&self) -> bool {
        matches!(self.basic, Variable::Slack(_))
            && (self.constant.is_positive()
                || (self.constant.is_zero() && self.epsilon.is_positive()))
    }

    fn entering(&self) -> Option<Variable> {
        self.terms.iter().find_map(|(&variable, value)| {
            (matches!(variable, Variable::Free(_)) || value.is_positive()).then_some(variable)
        })
    }

    // Solve this row for the entering variable. The old basic becomes
    // nonbasic at its upper bound. All other nonbasics stay at zero.
    fn exchange(
        &mut self,
        entering: Variable,
    ) -> Option<()> {
        let factor = -self.terms.remove(&entering)?.recip();
        self.constant *= &factor;
        self.epsilon *= &factor;
        for value in self.terms.values_mut() {
            *value *= &factor;
        }
        self.terms.insert(self.basic, -factor);
        self.basic = entering;
        Some(())
    }

    fn substitute(
        &mut self,
        pivot: &Self,
    ) {
        let Some(multiplier) = self.terms.remove(&pivot.basic) else {
            return;
        };
        self.constant += &multiplier * &pivot.constant;
        self.epsilon += &multiplier * &pivot.epsilon;
        for (&variable, value) in &pivot.terms {
            let coefficient = self.terms.entry(variable).or_default();
            *coefficient += &multiplier * value;
            if coefficient.is_zero() {
                self.terms.remove(&variable);
            }
        }
    }

    fn witness(
        &self,
        rows: &[Derived],
    ) -> Option<Vec<(usize, Rational)>> {
        let Variable::Slack(index) = self.basic else {
            return None;
        };
        let mut weights = rows.get(index)?.weights.clone();
        for (&variable, coefficient) in &self.terms {
            let Variable::Slack(other) = variable else {
                return None;
            };
            if !coefficient.is_negative() {
                return None;
            }
            for (&source, weight) in &rows.get(other)?.weights {
                *weights.entry(source).or_default() -= coefficient * weight;
            }
        }
        Some(weights.into_iter().collect())
    }
}

pub(super) fn refute(
    rows: &[Derived],
    fuel: &mut usize,
) -> Option<Vec<(usize, Rational)>> {
    let mut atoms = BTreeMap::new();
    let mut dictionary = rows
        .iter()
        .enumerate()
        .map(|(index, derived)| {
            let form = &derived.row.form;
            let terms = form
                .coefficients
                .iter()
                .map(|(atom, value)| {
                    let next = atoms.len();
                    (
                        Variable::Free(*atoms.entry(atom).or_insert(next)),
                        value.clone(),
                    )
                })
                .collect();
            Equation {
                basic: Variable::Slack(index),
                constant: form.constant.clone(),
                epsilon: if derived.row.strict {
                    Rational::one()
                } else {
                    Rational::zero()
                },
                terms,
            }
        })
        .collect::<Vec<_>>();
    loop {
        crate::cancellation::checkpoint().ok()?;
        // Bland ordering on both sides. A free variable that enters
        // can never leave. Once the free basis stabilises this is dual
        // simplex with a zero objective and all reduced costs tied.
        let (index, leaving) = dictionary
            .iter()
            .enumerate()
            .filter(|(_, row)| row.violated())
            .min_by_key(|(_, row)| row.basic)?;
        let Some(entering) = leaving.entering() else {
            return leaving.witness(rows);
        };
        // One charge for each touched equation, including the pivot.
        let affected = dictionary
            .iter()
            .filter(|row| row.terms.contains_key(&entering))
            .count();
        *fuel = fuel.checked_sub(affected)?;
        let mut pivot = dictionary.swap_remove(index);
        pivot.exchange(entering)?;
        // Every update sees exactly the same pivot. The pivot order and
        // certificate are independent of pool size and iteration order.
        if crate::execution::should_split_work(affected, pivot.terms.len().saturating_mul(64)) {
            dictionary
                .par_iter_mut()
                .for_each(|row| row.substitute(&pivot));
        } else {
            for row in &mut dictionary {
                row.substitute(&pivot);
            }
        }
        dictionary.push(pivot);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::deduction::Certificate;
    use crate::deduction::Comparison;
    use crate::deduction::Context;
    use crate::deduction::Proof;
    use crate::deduction::RealForm;
    use crate::deduction::Relation;
    use crate::deduction::linear;

    fn q(n: i64) -> Rational {
        Rational::from_integer(n.into())
    }

    #[test]
    fn dense_strict_conflict_replays_after_projection() {
        let x = RealForm::symbol("x");
        let y = RealForm::symbol("y");
        let z = RealForm::symbol("z");
        let sum = x.clone().add(&y);
        let mut assumptions = vec![
            Comparison::new(sum.clone(), Relation::Le, &z),
            Comparison::new(z, Relation::Lt, &RealForm::default()),
        ];
        // Eliminating z creates x+y < 0. Both remaining columns
        // would generate more than 512 rows by projection.
        for n in 2..28 {
            let lhs = x.clone().add(&y.clone().scale(&q(n)));
            assumptions.push(Comparison::new(
                lhs.clone(),
                Relation::Le,
                &RealForm::constant(q(n)),
            ));
            assumptions.push(Comparison::new(
                lhs,
                Relation::Ge,
                &RealForm::constant(q(-n)),
            ));
        }
        let context = assumptions
            .iter()
            .cloned()
            .fold(Context::default(), Context::assuming);
        let goal = Comparison::new(sum.clone(), Relation::Lt, &RealForm::default());
        let Some(proof) = context.prove(&goal) else {
            panic!("strict conflict requires a dictionary pivot");
        };
        let support = context.check_with_support(&goal, &proof);
        assert_eq!(support.map(|s| s.uses().len()), Some(2));
        let weak = Comparison::new(RealForm::symbol("z"), Relation::Le, &RealForm::default());
        let mut relaxed = assumptions;
        relaxed[1] = weak;
        assert!(!linear::check(&relaxed, Some(&goal.negate()), &proof));
        assert!(linear::search(&relaxed, Some(&goal.negate())).is_none());
        let equality = Comparison::new(sum, Relation::Eq, &RealForm::default());
        assert!(context.prove(&equality).is_none());
    }

    #[test]
    fn dictionary_exchanges_bounded_variables_and_handles_both_disequality_branches() {
        let x = RealForm::symbol("x");
        let zero = RealForm::default();
        for (lower, upper) in [(2, 1), (2, 2), (2, 3)] {
            let rows = [
                Comparison::new(x.clone(), Relation::Ge, &RealForm::constant(q(1))),
                Comparison::new(x.clone(), Relation::Ge, &RealForm::constant(q(lower))),
                Comparison::new(x.clone(), Relation::Le, &RealForm::constant(q(upper))),
                Comparison::new(x.clone(), Relation::Ne, &RealForm::constant(q(2))),
                Comparison::new(x.clone(), Relation::Gt, &zero),
            ];
            let mut fuel = linear::MAX_COMBINATIONS;
            let evidence = linear::branches(&rows, None)
                .into_iter()
                .flatten()
                .map(|case| {
                    let derived = case
                        .into_iter()
                        .enumerate()
                        .map(|(i, row)| {
                            Derived {
                                row,
                                weights: BTreeMap::from([(i, q(1))]),
                            }
                        })
                        .collect::<Vec<_>>();
                    refute(&derived, &mut fuel)
                })
                .collect::<Option<Vec<_>>>();
            assert_eq!(evidence.is_some(), upper <= lower);
            if let Some(leaves) = evidence {
                assert!(linear::check(
                    &rows,
                    None,
                    &Certificate(Proof::LinearContradiction(leaves))
                ));
            }
        }
    }
}
