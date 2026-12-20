//! Conjunctive witness search over the typed equality graph.
//!
//! Each guard atom is a relation of substitutions obtained by scoped
//! matching against local facts. Index each column by *slotted class*,
//! keeping the original syntactic witness and source proof in every row.
//! A value can participate in a join only if it occurs in every incident
//! relation. Propagate these semijoins to a fixpoint, then split on the
//! smallest surviving domain. Splitting is essential for cyclic queries.
//!
//! A class ID guides search only. For each changed witness we recover
//! the concrete equality path and substitute through a typed motive. The
//! ordinary verifier checks the resulting natural-deduction certificate.

use std::collections::BTreeMap;
use std::collections::HashMap;
use std::sync::Arc;

use super::super::super::pattern::metavariable;
use super::super::super::terms::Work;
use super::Application;
use super::Certificate;
use super::Check;
use super::CheckError;
use super::Fact;
use super::Proof;
use super::Search;
use super::Sort;
use super::Term;
use super::attempt;
use super::convertible;
use super::match_goal;
use super::might_match;
use super::normalize;
use crate::graph::higher_order::Closure;

#[derive(Default)]
struct Pool {
    terms: Vec<Term>,
    sorts: Vec<Sort>,
    ids: HashMap<Term, usize>,
    edges: Vec<(usize, usize, Proof)>,
}

impl Pool {
    fn intern(
        &mut self,
        search: &mut Search<'_>,
        term: &Term,
        depth: usize,
    ) -> Check<usize> {
        let term = normalize(term, &mut search.kernel.work, depth)?;
        if let Some(&known) = self.ids.get(&term) {
            return Ok(known);
        }
        let sort = search
            .kernel
            .types
            .of(&term, &mut search.kernel.work, depth)?;
        let id = self.terms.len();
        self.ids.insert(term.clone(), id);
        self.terms.push(term);
        self.sorts.push(sort);
        Ok(id)
    }

    fn graph(
        &self,
        search: &mut Search<'_>,
        depth: usize,
    ) -> Check<Closure<'_>> {
        let pairs = self
            .edges
            .iter()
            .map(|(a, b, _)| (*a, *b))
            .collect::<Vec<_>>();
        (search.hint)(
            &self.terms,
            &self.sorts,
            &pairs,
            &mut search.kernel.work.steps,
            depth,
        )
    }
}

struct Row {
    bindings: Vec<(usize, usize)>,
    evidence: Proof,
}

struct Column {
    relation: usize,
    // At most one row per local fact. Rows sharing a value remain
    // separate, since the rest of the tuple may differ.
    masks: BTreeMap<u32, u64>,
}

struct Query {
    columns: Vec<Vec<Column>>,
    masks: Vec<u64>,
}

impl Query {
    fn build(
        tables: &[Vec<Row>],
        classes: &[u32],
        fixed: &[Option<usize>],
        work: &mut Work,
        depth: usize,
    ) -> Check<Option<Self>> {
        let mut columns = (0..fixed.len())
            .map(|_| Vec::new())
            .collect::<Vec<Vec<Column>>>();
        let mut masks = Vec::new();
        for (relation, table) in tables.iter().enumerate() {
            let Some(first) = table.first() else {
                return Ok(None);
            };
            let mut active = 0_u64;
            for (index, row) in table.iter().enumerate() {
                let bit = 1_u64
                    .checked_shl(u32::try_from(index).map_err(|_| CheckError::Budget)?)
                    .ok_or(CheckError::Budget)?;
                // The metavariables bound by a Miller pattern are determined
                // by that pattern, independently of the matched fact.
                if !row
                    .bindings
                    .iter()
                    .map(|b| b.0)
                    .eq(first.bindings.iter().map(|b| b.0))
                {
                    return Ok(None);
                }
                if row
                    .bindings
                    .iter()
                    .any(|&(v, t)| fixed[v].is_some_and(|id| classes[id] != classes[t]))
                {
                    continue;
                }
                active |= bit;
                for &(variable, term) in &row.bindings {
                    work.spend(depth)?;
                    let refs = &mut columns[variable];
                    if refs.last().is_none_or(|c| c.relation != relation) {
                        refs.push(Column {
                            relation,
                            masks: BTreeMap::new(),
                        });
                    }
                    let column = refs.last_mut().ok_or(CheckError::Rule)?;
                    *column.masks.entry(classes[term]).or_default() |= bit;
                }
            }
            if active == 0 {
                return Ok(None);
            }
            masks.push(active);
        }
        for (refs, assigned) in columns.iter_mut().zip(fixed) {
            if refs.is_empty() && assigned.is_none() {
                return Ok(None);
            }
            refs.sort_by_key(|column| column.masks.len());
        }
        Ok(Some(Self { columns, masks }))
    }

    fn solve(
        &self,
        mut live: Vec<u64>,
        work: &mut Work,
        depth: usize,
    ) -> Check<Option<Vec<u64>>> {
        let depth = work.spend(depth)?;
        let (variable, values) = loop {
            let mut changed = false;
            let mut pivot: Option<(usize, Vec<u32>)> = None;
            for (variable, columns) in self.columns.iter().enumerate() {
                let Some(first) = columns.first() else {
                    continue;
                };
                let mut domain = Vec::new();
                'values: for &value in first.masks.keys() {
                    for column in columns {
                        work.spend(depth)?;
                        if column
                            .masks
                            .get(&value)
                            .is_none_or(|mask| live[column.relation] & mask == 0)
                        {
                            continue 'values;
                        }
                    }
                    domain.push(value);
                }
                if domain.is_empty() {
                    return Ok(None);
                }
                for column in columns {
                    let mut supported = 0_u64;
                    for value in &domain {
                        work.spend(depth)?;
                        supported |= column.masks[value];
                    }
                    let rows = &mut live[column.relation];
                    changed |= *rows & !supported != 0;
                    *rows &= supported;
                }
                if domain.len() > 1
                    && pivot
                        .as_ref()
                        .is_none_or(|(_, old)| domain.len() < old.len())
                {
                    pivot = Some((variable, domain));
                }
            }
            if !changed {
                let Some(next) = pivot else {
                    return Ok(Some(live));
                };
                break next;
            }
        };
        for value in values {
            let mut restricted = live.clone();
            for column in &self.columns[variable] {
                work.spend(depth)?;
                restricted[column.relation] &= column.masks[&value];
            }
            if let Some(solution) = self.solve(restricted, work, depth)? {
                return Ok(Some(solution));
            }
        }
        Ok(None)
    }
}

struct Solution<'a> {
    pool: &'a Pool,
    graph: &'a Closure<'a>,
    chosen: &'a [usize],
    plan: &'a Application,
    rows: std::slice::Iter<'a, &'a Row>,
}

impl Solution<'_> {
    // Replace one marker by the motive's bound variable. All other witnesses
    // are closed relative to this pattern, although they may refer to active
    // outer eigenvariables. Crossing k local binders puts the hole at index k.
    fn motive(
        &self,
        pattern: &Term,
        bindings: &[(usize, usize)],
        hole: usize,
        scope: u32,
        work: &mut Work,
        depth: usize,
    ) -> Check<Term> {
        let depth = work.spend(depth)?;
        if let Some(i) = metavariable(pattern, &self.plan.sorts) {
            if i == hole {
                return Ok(Term::Bound(scope));
            }
            let (_, id) = bindings
                .iter()
                .find(|(v, _)| *v == i)
                .ok_or(CheckError::Rule)?;
            return Ok(self.pool.terms[*id].clone());
        }
        pattern.map_children(|term, binds| {
            let nested = scope
                .checked_add(u32::from(binds))
                .ok_or(CheckError::Budget)?;
            self.motive(term, bindings, hole, nested, work, depth)
        })
    }

    fn prove_guard(
        &mut self,
        search: &mut Search<'_>,
        pattern: &Term,
        depth: usize,
    ) -> Check<Option<Proof>> {
        let depth = search.kernel.work.spend(depth)?;
        if let Term::And(a, b) = pattern {
            let Some(left) = self.prove_guard(search, a, depth)? else {
                return Ok(None);
            };
            let Some(right) = self.prove_guard(search, b, depth)? else {
                return Ok(None);
            };
            return Ok(Some(Arc::new(Certificate::AndIntro(left, right))));
        }
        let row = self.rows.next().ok_or(CheckError::Rule)?;
        let mut proof = Arc::clone(&row.evidence);
        let mut bindings = row.bindings.clone();
        for index in 0..bindings.len() {
            let (variable, old) = bindings[index];
            let new = self.chosen[variable];
            if old == new {
                continue;
            }
            let Some(equality) = search.explain(self.graph, &self.pool.edges, old, new, depth)?
            else {
                return Ok(None);
            };
            let body = self.motive(
                pattern,
                &bindings,
                variable,
                0,
                &mut search.kernel.work,
                depth,
            )?;
            proof = Arc::new(Certificate::Substitute {
                equality,
                motive: Term::lambda(self.plan.sorts[variable].clone(), body),
                evidence: proof,
            });
            bindings[index].1 = new;
        }
        Ok(Some(proof))
    }
}

impl Search<'_> {
    pub(super) fn joined_instance(
        &mut self,
        plan: &Application,
        assignments: &[Option<Term>],
        facts: &[Fact],
        depth: usize,
    ) -> Check<Option<Fact>> {
        let mut pool = Pool::default();
        let mut fixed = Vec::with_capacity(assignments.len());
        for assignment in assignments {
            fixed.push(
                assignment
                    .as_ref()
                    .map(|term| pool.intern(self, term, depth))
                    .transpose()?,
            );
        }
        let mut tables = Vec::new();
        let mut pending = plan.conditions.iter().rev().collect::<Vec<_>>();
        while let Some(pattern) = pending.pop() {
            self.kernel.work.spend(depth)?;
            if let Term::And(left, right) = pattern {
                pending.extend([right.as_ref(), left.as_ref()]);
                continue;
            }
            let mut rows = Vec::new();
            'facts: for fact in facts {
                if !might_match(
                    pattern,
                    &fact.term,
                    &plan.sorts,
                    &mut self.kernel.work,
                    depth,
                )? {
                    continue;
                }
                let Some(values) = attempt(match_goal(
                    pattern,
                    &fact.term,
                    &plan.sorts,
                    &mut self.kernel.work,
                    depth,
                ))?
                else {
                    continue;
                };
                let mut bindings = Vec::new();
                for (i, value) in values.iter().enumerate() {
                    if let Some(value) = value {
                        let Some(term) = attempt(pool.intern(self, value, depth))? else {
                            continue 'facts;
                        };
                        if pool.sorts[term] != plan.sorts[i] {
                            continue 'facts;
                        }
                        bindings.push((i, term));
                    }
                }
                rows.push(Row {
                    bindings,
                    evidence: Arc::clone(&fact.evidence),
                });
            }
            if rows.is_empty() {
                return Ok(None);
            }
            tables.push(rows);
        }
        for fact in facts {
            if let Term::Equal(a, b) = &fact.term {
                let left = pool.intern(self, a, depth)?;
                let right = pool.intern(self, b, depth)?;
                pool.edges.push((left, right, Arc::clone(&fact.evidence)));
            }
        }
        let graph = pool.graph(self, depth)?;
        let Some(query) = Query::build(
            &tables,
            &graph.classes,
            &fixed,
            &mut self.kernel.work,
            depth,
        )?
        else {
            return Ok(None);
        };
        let Some(live) = query.solve(query.masks.clone(), &mut self.kernel.work, depth)? else {
            return Ok(None);
        };
        let rows = tables
            .iter()
            .zip(live)
            .map(|(table, mask)| {
                table
                    .get(mask.trailing_zeros() as usize)
                    .ok_or(CheckError::Rule)
            })
            .collect::<Check<Vec<_>>>()?;
        for row in &rows {
            for &(var, id) in &row.bindings {
                fixed[var].get_or_insert(id);
            }
        }
        let chosen = fixed
            .into_iter()
            .collect::<Option<Vec<_>>>()
            .ok_or(CheckError::Rule)?;
        let mut solution = Solution {
            pool: &pool,
            graph: &graph,
            chosen: &chosen,
            plan,
            rows: rows.iter(),
        };
        let mut guards = Vec::new();
        for pattern in &plan.conditions {
            let Some(guard) = solution.prove_guard(self, pattern, depth)? else {
                return Ok(None);
            };
            guards.push(guard);
        }
        let arguments = chosen
            .iter()
            .map(|&id| Some(pool.terms[id].clone()))
            .collect::<Vec<_>>();
        let Some(result) = self.replay_application(plan, &arguments, Some(&guards), depth)? else {
            return Ok(None);
        };
        // Validate the instantiated motives and beta conversions before
        // committing to this candidate instead of the general search.
        let Some(inferred) = attempt(self.kernel.infer(&result.evidence, depth))? else {
            return Ok(None);
        };
        Ok(attempt(convertible(
            &inferred,
            &result.term,
            &mut self.kernel.work,
            depth,
        ))?
        .map(|()| result))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::deduction::higher_order::Limits;

    #[test]
    fn cyclic_binary_relations_agree_with_enumeration() {
        // Every triple of relations on a two-element domain, including
        // empty relations and cycles surviving unary consistency checks.
        let proof = Arc::new(Certificate::Truth);
        let relation = |x, y, mask: usize| {
            (0..4)
                .filter(|i| mask & (1 << i) != 0)
                .map(|i| {
                    Row {
                        bindings: vec![(x, i / 2), (y, i % 2)],
                        evidence: Arc::clone(&proof),
                    }
                })
                .collect::<Vec<_>>()
        };
        for bits in 0_usize..4096 {
            let tables = [
                relation(0, 1, bits),
                relation(1, 2, bits >> 4),
                relation(2, 0, bits >> 8),
            ];
            let mut work = Work::new(Limits::default());
            let found = Query::build(&tables, &[0, 1], &[None; 3], &mut work, 32)
                .unwrap()
                .and_then(|query| query.solve(query.masks.clone(), &mut work, 32).unwrap());
            let expected = (0..8).any(|tuple: usize| {
                tables.iter().all(|rows| {
                    rows.iter().any(|row| {
                        row.bindings
                            .iter()
                            .all(|&(i, value)| (tuple >> i) & 1 == value)
                    })
                })
            });
            assert_eq!(found.is_some(), expected, "relation masks {bits:#05x}");
        }
    }
}
