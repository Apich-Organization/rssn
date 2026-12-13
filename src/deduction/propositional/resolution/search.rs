//! Two watched literals per non-unit clause. Analyze a conflict backwards
//! along the trail to its first unique implication point. At level zero
//! continue resolving even the last literal to obtain the empty clause.

use super::Clause;
use super::Formula;
use super::Lit;
use super::MAX_STEPS;
use super::Refutation;
use super::Step;
use super::resolve;
use super::theory::Oracle;

enum Propagation {
    Stable,
    Conflict(usize),
}

#[derive(Clone, Copy)]
struct Assignment {
    truth: bool,
    level: usize,
    reason: Option<usize>,
}

#[derive(Default)]
struct Trail {
    values: Vec<Option<Assignment>>,
    entries: Vec<Lit>,
    level: usize,
    head: usize,
}

impl Trail {
    fn assignment(
        &self,
        var: usize,
    ) -> Option<Assignment> {
        self.values.get(var).copied().flatten()
    }

    fn value(
        &self,
        lit: Lit,
    ) -> Option<bool> {
        Some(self.assignment(lit.var)?.truth == lit.positive)
    }

    fn enqueue(
        &mut self,
        lit: Lit,
        reason: Option<usize>,
    ) -> bool {
        let Some(slot) = self.values.get_mut(lit.var) else {
            return false;
        };
        if let Some(old) = slot {
            return old.truth == lit.positive;
        }
        *slot = Some(Assignment {
            truth: lit.positive,
            level: self.level,
            reason,
        });
        self.entries.push(lit);
        true
    }

    fn rewind(
        &mut self,
        level: usize,
    ) -> Option<()> {
        while let Some(&lit) = self.entries.last() {
            if self.assignment(lit.var)?.level <= level {
                break;
            }
            self.entries.pop();
            *self.values.get_mut(lit.var)? = None;
        }
        self.level = level;
        self.head = self.head.min(self.entries.len());
        Some(())
    }
}

struct Watch {
    first: Lit,
    second: Lit,
}

struct Solver {
    clauses: Vec<Clause>,
    steps: Vec<Step>,
    watched: Vec<Option<Watch>>,
    lists: Vec<[Vec<usize>; 2]>,
    trail: Trail,
    fuel: usize,
}

impl Solver {
    fn list(
        &mut self,
        lit: Lit,
    ) -> Option<&mut Vec<usize>> {
        self.lists
            .get_mut(lit.var)?
            .get_mut(usize::from(lit.positive))
    }

    // A clause introduced under a nonempty trail watches the two
    // highest levels. Rewinding then exposes a free pair or a unit.
    fn attach(
        &mut self,
        id: usize,
    ) -> Option<()> {
        let clause = self.clauses.get(id)?;
        let [first, second, rest @ ..] = clause.as_slice() else {
            self.watched.push(None);
            return Some(());
        };
        let level = |lit: Lit| self.trail.assignment(lit.var).map_or(0, |a| a.level);
        let mut a = *first;
        let mut b = *second;
        if level(a) < level(b) {
            std::mem::swap(&mut a, &mut b);
        }
        for &lit in rest {
            if level(lit) > level(b) {
                b = lit;
                if level(a) < level(b) {
                    std::mem::swap(&mut a, &mut b);
                }
            }
        }
        self.watched.push(Some(Watch { first: a, second: b }));
        self.list(a)?.push(id);
        self.list(b)?.push(id);
        Some(())
    }

    fn learn(
        &mut self,
        clause: Clause,
        step: Step,
    ) -> Option<usize> {
        self.fuel = self.fuel.checked_sub(1)?;
        let id = self.clauses.len();
        self.clauses.push(clause);
        self.steps.push(step);
        self.attach(id)?;
        Some(id)
    }

    // Leave the unprocessed suffix in place on conflict. A later
    // backjump can falsify the same watched literal again.
    fn propagate(&mut self) -> Option<Propagation> {
        while let Some(&entry) = self.trail.entries.get(self.trail.head) {
            self.trail.head = self.trail.head.checked_add(1)?;
            let lost = entry.flip();
            let mut cursor = 0;
            while let Some(&id) = self.list(lost)?.get(cursor) {
                let watch = self.watched.get_mut(id)?.as_mut()?;
                if watch.second == lost {
                    std::mem::swap(&mut watch.first, &mut watch.second);
                }
                if watch.first != lost {
                    return None;
                }
                let other = watch.second;
                if self.trail.value(other) != Some(true) {
                    let replacement = self
                        .clauses
                        .get(id)?
                        .iter()
                        .copied()
                        .find(|&lit| lit != other && self.trail.value(lit) != Some(false));
                    if let Some(next) = replacement {
                        watch.first = next;
                        self.list(lost)?.swap_remove(cursor);
                        self.list(next)?.push(id);
                        continue;
                    }
                    if !self.trail.enqueue(other, Some(id)) {
                        return Some(Propagation::Conflict(id));
                    }
                }
                cursor = cursor.checked_add(1)?;
            }
        }
        Some(Propagation::Stable)
    }

    fn analyze(
        &mut self,
        start: usize,
    ) -> Option<bool> {
        let mut clause = self.clauses.get(start)?.clone();
        let mut links = Vec::new();
        let level = clause
            .iter()
            .map(|lit| self.trail.assignment(lit.var).map(|a| a.level))
            .collect::<Option<Vec<_>>>()?
            .into_iter()
            .max()?;
        // A theory explanation may not mention the last decision at all.
        // Count only literals on the highest level of the actual conflict.
        for &entry in self.trail.entries.iter().rev() {
            if clause.is_empty() {
                break;
            }
            let assignment = self.trail.assignment(entry.var)?;
            if assignment.level != level || clause.binary_search(&entry.flip()).is_err() {
                continue;
            }
            if level > 0
                && !clause.iter().any(|lit| {
                    lit.var != entry.var
                        && self
                            .trail
                            .assignment(lit.var)
                            .is_some_and(|a| a.level == level)
                })
            {
                break;
            }
            let reason = assignment.reason?;
            self.fuel = self.fuel.checked_sub(1)?;
            clause = resolve(&clause, self.clauses.get(reason)?, entry.var)?;
            links.push((entry.var, reason));
        }
        if clause.is_empty() {
            self.learn(clause, Step::Chain { start, links })?;
            return Some(true);
        }
        let mut jump = 0;
        let mut asserting = None;
        for &lit in &clause {
            let at = self.trail.assignment(lit.var)?.level;
            if at == level {
                if asserting.replace(lit).is_some() {
                    return None;
                }
            } else {
                jump = jump.max(at);
            }
        }
        if jump >= level {
            return None;
        }
        let id = if links.is_empty() {
            start
        } else {
            self.learn(clause, Step::Chain { start, links })?
        };
        self.trail.rewind(jump)?;
        self.trail.enqueue(asserting?, Some(id)).then_some(false)
    }

    // A decision is necessary only on an enabled definition whose two
    // witnesses are still open. Undemanded gates can all stay false.
    fn choose(&self) -> Option<Lit> {
        for clause in &self.clauses {
            if clause.len() != 3 {
                continue;
            }
            let mut choice = None;
            let enabled = clause.iter().all(|&lit| {
                match (lit.positive, self.trail.value(lit)) {
                    | (_, Some(false)) => true,
                    | (true, None) => {
                        choice.get_or_insert(lit);
                        true
                    },
                    | _ => false,
                }
            });
            if enabled && choice.is_some() {
                return choice;
            }
        }
        None
    }
}

pub(super) fn refute(formula: Formula) -> Option<Refutation> {
    let Formula {
        variables,
        clauses,
        rows,
        ..
    } = formula;
    let mut solver = Solver {
        watched: Vec::with_capacity(clauses.len()),
        lists: vec![[Vec::new(), Vec::new()]; variables],
        clauses,
        steps: Vec::new(),
        trail: Trail {
            values: vec![None; variables],
            ..Trail::default()
        },
        fuel: MAX_STEPS,
    };
    for id in 0..solver.clauses.len() {
        solver.attach(id)?;
    }
    for (id, clause) in solver.clauses.iter().enumerate() {
        if let [lit] = clause.as_slice()
            && !solver.trail.enqueue(*lit, Some(id))
        {
            return solver
                .analyze(id)?
                .then_some(Refutation { steps: solver.steps });
        }
    }
    let mut oracle = Oracle::new(&rows);
    loop {
        if crate::cancellation::is_cancelled() {
            return None;
        }
        let conflict = if let Propagation::Conflict(id) = solver.propagate()? {
            id
        } else if let Some(step) = oracle.conflict(&rows, |var| {
            solver.trail.value(Lit::demand(var)) == Some(true)
        }) {
            let Step::Theory { demands, .. } = &step else {
                return None;
            };
            let clause = demands.iter().map(|&v| Lit::demand(v).flip()).collect();
            solver.learn(clause, step)?
        } else {
            let next = solver.choose()?;
            solver.fuel = solver.fuel.checked_sub(1)?;
            solver.trail.level = solver.trail.level.checked_add(1)?;
            if !solver.trail.enqueue(next, None) {
                return None;
            }
            continue;
        };
        if solver.analyze(conflict)? {
            return Some(Refutation { steps: solver.steps });
        }
    }
}
