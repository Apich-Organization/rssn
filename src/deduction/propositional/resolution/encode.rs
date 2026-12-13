//! Iterative, polarity-aware lowering. Compound subgraphs share by identity,
//! atomic judgments by value. Pointers are only memo keys while the borrowed
//! context and goal are alive. Their addresses never order variables.

use std::collections::BTreeMap;
use std::collections::HashMap;
use std::collections::HashSet;

use super::super::AnalyticPredicate;
use super::super::MAX_ATOMS;
use super::super::PremiseOrigin;
use super::super::PremiseUse;
use super::Comparison;
use super::Context;
use super::Formula;
use super::Lit;
use super::MAX_STEPS;
use super::Predicate;
use super::ProofSupport;
use crate::deduction::DomainClaim;
use crate::deduction::RealForm;
use crate::deduction::Relation;

type Key = (*const Predicate, bool);

#[derive(Default)]
struct Encoder<'a> {
    formula: Formula,
    gates: HashMap<Key, Lit>,
    pending: Vec<(&'a Predicate, bool, Lit)>,
    atoms: Vec<(&'a Predicate, bool, Lit)>,
    // A disequality has its own gate and two strict arithmetic children.
    disequalities: BTreeMap<RealForm, Lit>,
}

impl Formula {
    fn fresh(&mut self) -> Option<Lit> {
        if self.variables >= MAX_STEPS {
            return None;
        }
        let lit = Lit::demand(self.variables);
        self.variables = self.variables.checked_add(1)?;
        Some(lit)
    }

    fn unit(
        &mut self,
        lit: Lit,
        source: Option<ProofSupport>,
    ) {
        if let Some(source) = source {
            self.sources.insert(self.clauses.len(), source);
        }
        self.clauses.push(vec![lit]);
    }

    fn clause(
        &mut self,
        mut literals: Vec<Lit>,
    ) {
        literals.sort_unstable();
        literals.dedup();
        if literals
            .windows(2)
            .all(|w| matches!(w, [a,b] if a.var != b.var))
        {
            self.clauses.push(literals);
        }
    }

    fn row(
        &mut self,
        comparison: Comparison,
    ) -> Option<Lit> {
        if let Some((&var, _)) = self.rows.iter().find(|&(_, c)| c == &comparison) {
            return Some(Lit::demand(var));
        }
        if self.rows.len() >= MAX_ATOMS {
            return None;
        }
        let lit = self.fresh()?;
        self.rows.insert(lit.var, comparison);
        Some(lit)
    }
}

fn support(used: PremiseUse) -> ProofSupport {
    let mut support = ProofSupport::default();
    support.insert(used);
    support
}

// An implication P => Q forbids using P and !Q together. Absence of
// either demand has no consequences.
fn excludes(
    positive: &Predicate,
    negative: &Predicate,
) -> bool {
    match (positive, negative) {
        | (Predicate::Domain(a), Predicate::Domain(b)) => a.implies(b),
        | (Predicate::Analytic(a), Predicate::Analytic(b)) => a.implies(b),
        | (Predicate::Custom { .. }, Predicate::Custom { .. }) => positive == negative,
        | _ => false,
    }
}

fn declaration(
    context: &Context,
    predicate: &Predicate,
) -> Option<ProofSupport> {
    match predicate {
        | Predicate::Domain(claim) => {
            let mut result = ProofSupport::default();
            result.insert_domain(context.use_domain_declaration(claim)?);
            Some(result)
        },
        | Predicate::Analytic(property) => {
            let premise = AnalyticPredicate::declaration(property, context)?.predicate();
            Some(support(PremiseUse::new(
                PremiseOrigin::Ambient,
                premise.clone(),
                premise,
            )))
        },
        | _ => None,
    }
}

impl<'a> Encoder<'a> {
    fn comparison(
        &mut self,
        comparison: Comparison,
    ) -> Option<Lit> {
        if comparison.relation != Relation::Ne {
            return self.formula.row(comparison);
        }
        if let Some(&known) = self.disequalities.get(&comparison.form) {
            return Some(known);
        }
        let gate = self.formula.fresh()?;
        let mut strict = |relation| {
            self.formula.row(Comparison::new(
                comparison.form.clone(),
                relation,
                &RealForm::default(),
            ))
        };
        let less = strict(Relation::Lt)?;
        let more = strict(Relation::Gt)?;
        self.formula.clause(vec![gate.flip(), less, more]);
        self.disequalities.insert(comparison.form, gate);
        Some(gate)
    }

    fn demand(
        &mut self,
        predicate: &'a Predicate,
        asserted: bool,
    ) -> Option<Lit> {
        let key = (std::ptr::from_ref(predicate), asserted);
        if let Some(&lit) = self.gates.get(&key) {
            return Some(lit);
        }
        if self.gates.len() >= MAX_STEPS {
            return None;
        }
        let lit = match predicate {
            | Predicate::Comparison(c) => {
                self.comparison(if asserted {
                    c.clone()
                } else {
                    c.negate()
                })?
            },
            | Predicate::Truth(value) => {
                let lit = self.formula.fresh()?;
                if *value != asserted {
                    self.formula.unit(lit.flip(), None);
                }
                lit
            },
            | Predicate::Domain(_) | Predicate::Analytic(_) | Predicate::Custom { .. } => {
                if let Some(&(_, _, known)) = self
                    .atoms
                    .iter()
                    .find(|&&(p, s, _)| asserted == s && p == predicate)
                {
                    known
                } else {
                    if self.atoms.len() >= MAX_ATOMS {
                        return None;
                    }
                    let lit = self.formula.fresh()?;
                    self.atoms.push((predicate, asserted, lit));
                    lit
                }
            },
            | Predicate::Not(_) | Predicate::And(..) | Predicate::Or(..) => {
                let gate = self.formula.fresh()?;
                self.pending.push((predicate, asserted, gate));
                gate
            },
        };
        self.gates.insert(key, lit);
        Some(lit)
    }

    // Project top-level conjuncts independently. Do not project through
    // disjunction: selecting a witness always requires the complete guard.
    fn require(
        &mut self,
        root: &'a Predicate,
        asserted: bool,
        source: Option<&PremiseUse>,
        fuel: &mut usize,
    ) -> Option<()> {
        let mut stack = vec![(root, asserted)];
        let mut seen = HashSet::new();
        while let Some((p, sign)) = stack.pop() {
            if !seen.insert((std::ptr::from_ref(p), sign)) {
                continue;
            }
            *fuel = fuel.checked_sub(1)?;
            match p {
                | Predicate::Not(inner) => stack.push((inner.as_ref(), !sign)),
                | Predicate::And(left, right) | Predicate::Or(left, right)
                    if matches!(p, Predicate::And(..)) == sign =>
                {
                    stack.extend([(right.as_ref(), sign), (left.as_ref(), sign)]);
                },
                | _ => {
                    let lit = self.demand(p, sign)?;
                    let used = source.map(|s| {
                        support(s.projected(if sign {
                            p.clone()
                        } else {
                            p.negate()
                        }))
                    });
                    self.formula.unit(lit, used);
                },
            }
        }
        Some(())
    }

    fn define_gates(&mut self) -> Option<()> {
        while let Some((p, sign, gate)) = self.pending.pop() {
            match p {
                | Predicate::Not(inner) => {
                    let child = self.demand(inner, !sign)?;
                    self.formula.clause(vec![gate.flip(), child]);
                },
                | Predicate::And(a, b) | Predicate::Or(a, b) => {
                    let left = self.demand(a, sign)?;
                    let right = self.demand(b, sign)?;
                    if matches!(p, Predicate::And(..)) == sign {
                        self.formula.clause(vec![gate.flip(), left]);
                        self.formula.clause(vec![gate.flip(), right]);
                    } else {
                        self.formula.clause(vec![gate.flip(), left, right]);
                    }
                },
                | _ => return None,
            }
        }
        Some(())
    }

    fn link_atoms(
        &mut self,
        context: &Context,
    ) {
        for &(negative, sign, denied) in &self.atoms {
            if sign {
                continue;
            }
            if let Some(source) = declaration(context, negative) {
                self.formula.unit(denied.flip(), Some(source));
            }
            for &(positive, asserted, used) in &self.atoms {
                if asserted && excludes(positive, negative) {
                    self.formula.clause(vec![used.flip(), denied.flip()]);
                }
            }
            if let Predicate::Domain(DomainClaim::Real(name)) = negative {
                let real: Vec<_> = self
                    .formula
                    .rows
                    .iter()
                    .filter(|(_, row)| row.form.uses_symbol(name))
                    .map(|(&var, _)| Lit::demand(var))
                    .collect();
                for used in real {
                    self.formula.clause(vec![used.flip(), denied.flip()]);
                }
            }
        }
    }
}

pub(super) fn compile<'a>(
    context: &'a Context,
    goal: Option<&'a Predicate>,
) -> Option<Formula> {
    let mut encoder = Encoder::default();
    let mut fuel = MAX_STEPS;
    if let Some(goal) = goal {
        encoder.require(goal, false, None, &mut fuel)?;
    }
    for row in &context.assumptions {
        fuel = fuel.checked_sub(1)?;
        let lit = encoder.comparison(row.clone())?;
        let used = context.premise_use(&Predicate::Comparison(row.clone()));
        encoder.formula.unit(lit, Some(support(used)));
    }
    for premise in &context.predicates {
        encoder.require(
            premise,
            true,
            Some(&context.premise_use(premise)),
            &mut fuel,
        )?;
    }
    encoder.define_gates()?;
    encoder.link_atoms(context);
    Some(encoder.formula)
}
