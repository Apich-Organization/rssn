//! Vertical incidence lists for simultaneous associative CSE.
//! Rows are original local operators. A column is one occurrence slot
//! (operand, multiplicity index) and its sorted set of consuming rows.
//! Distinct components have disjoint rows and run without a graph lock.

use std::cmp::Reverse;
use std::collections::BTreeMap;
use std::collections::BTreeSet;

use super::Dag;
use super::Local;
use super::OpId;
use super::core;
use super::packing::Optimizer;
use crate::kernels::par;

// Subset enumeration depends exponentially on incidences. At most 11
// distinct shared columns fit in a 22-incidence core. Wider cores take
// full-intersection contractions until exact search becomes economical.
const EXACT_INCIDENCES: usize = 22;

struct Column {
    operand: usize,
    rows: Vec<usize>,
}

struct Job {
    op: OpId,
    rows: Vec<usize>,
    columns: Vec<Column>,
}

fn partition(
    dag: &Dag,
    live: &[usize],
    op: OpId,
    jobs: &mut Vec<Job>,
) {
    let mut vertical = BTreeMap::<(usize, usize), Vec<usize>>::new();
    for &row in live {
        if let Some(Local::Op(head, children)) = dag.nodes.get(row)
            && *head == op
            && children.len() >= 2
        {
            for run in children.chunk_by(|x, y| x == y) {
                for (occurrence, &child) in run.iter().enumerate() {
                    vertical.entry((child, occurrence)).or_default().push(row);
                }
            }
        }
    }
    let mut horizontal = BTreeMap::<usize, Vec<usize>>::new();
    let mut columns = Vec::with_capacity(vertical.len());
    for ((operand, _), rows) in vertical {
        let id = columns.len();
        for &row in &rows {
            horizontal.entry(row).or_default().push(id);
        }
        columns.push(Some(Column { operand, rows }));
    }
    while let Some((&root, _)) = horizontal.first_key_value() {
        let mut pending = vec![root];
        let mut members = Vec::new();
        let mut rows = Vec::new();
        while let Some(row) = pending.pop() {
            if let Some(neighbors) = horizontal.remove(&row) {
                rows.push(row);
                for id in neighbors {
                    if let Some(column) = columns.get_mut(id).and_then(Option::take) {
                        pending.extend(column.rows.iter().copied());
                        members.push(column);
                    }
                }
            }
        }
        if rows.len() >= 2 {
            rows.sort_unstable();
            members.sort_by_key(|column| column.operand);
            jobs.push(Job {
                op,
                rows,
                columns: members,
            });
        }
    }
}

// Schedule a definition immediately before the first row that can use it.
// Its operands are available then: every constituent occurred in that row.
// For a nested definition with the same first user, creation order breaks ties.
struct Definition {
    first: usize,
    inputs: Vec<usize>,
}

#[derive(Default)]
struct Program {
    definitions: Vec<Definition>,
    outputs: BTreeMap<usize, Vec<usize>>,
}

impl Program {
    fn define(
        &mut self,
        base: usize,
        rows: Vec<usize>,
        inputs: Vec<usize>,
    ) -> Option<Column> {
        let operand = base.checked_add(self.definitions.len())?;
        self.definitions.push(Definition {
            first: *rows.first()?,
            inputs,
        });
        Some(Column { operand, rows })
    }

    // Check an integer recipe against the unmodified rows. Expanding one
    // row visits at most twice its arity because every group has at least
    // two inputs. The work bound also rejects cyclic or oversized recipes.
    fn verify(
        &self,
        dag: &Dag,
        job: &Job,
    ) -> Option<()> {
        let base = dag.nodes.len();
        let mut pending = Vec::new();
        let mut restored = Vec::new();
        for &row in &job.rows {
            let Local::Op(head, children) = dag.nodes.get(row)? else {
                return None;
            };
            let mut work = children.len().checked_mul(2)?;
            pending.extend(self.outputs.get(&row)?.iter().copied());
            restored.clear();
            while let Some(id) = pending.pop() {
                work = work.checked_sub(1)?;
                if let Some(slot) = id.checked_sub(base) {
                    let group = self.definitions.get(slot)?;
                    if group.first > row || group.inputs.len() < 2 {
                        return None;
                    }
                    pending.extend(group.inputs.iter().copied());
                } else {
                    restored.push(id);
                }
            }
            restored.sort_unstable();
            if *head != job.op || &restored != children {
                return None;
            }
        }
        Some(())
    }

    fn emit(
        &mut self,
        column: &Column,
    ) {
        for &row in &column.rows {
            self.outputs.entry(row).or_default().push(column.operand);
        }
    }

    fn combine(
        &mut self,
        base: usize,
        a: &mut Column,
        b: &mut Column,
        rows: Vec<usize>,
    ) -> Option<Column> {
        a.rows.retain(|row| rows.binary_search(row).is_err());
        b.rows.retain(|row| rows.binary_search(row).is_err());
        self.define(base, rows, vec![a.operand, b.operand])
    }
}

fn exact(
    program: &mut Program,
    base: usize,
    columns: &mut Vec<Column>,
) -> Option<()> {
    let rows: BTreeSet<_> = columns
        .iter()
        .flat_map(|column| column.rows.iter().copied())
        .collect();
    let bits = rows
        .into_iter()
        .enumerate()
        .map(|(i, row)| Some((row, 1_u32.checked_shl(u32::try_from(i).ok()?)?)))
        .collect::<Option<BTreeMap<_, _>>>()?;
    let mut optimizer = Optimizer::default();
    loop {
        let masks = columns
            .iter()
            .map(|column| {
                column
                    .rows
                    .iter()
                    .try_fold(0_u32, |mask, id| Some(mask | *bits.get(id)?))
            })
            .collect::<Option<Vec<_>>>()?;
        let state = masks
            .iter()
            .copied()
            .filter(|s| s.count_ones() >= 2)
            .collect();
        let Some(choice) = optimizer.choose(state)?.choice else {
            return Some(());
        };
        let i = masks.iter().position(|&s| s == choice.left)?;
        let j = masks.iter().rposition(|&s| s == choice.right)?;
        let [a, b] = columns.get_disjoint_mut([i, j]).ok()?;
        let rows = bits
            .iter()
            .filter(|&(_, bit)| *bit & choice.used != 0)
            .map(|(&row, _)| row)
            .collect();
        let column = program.combine(base, a, b, rows)?;
        columns.push(column);
    }
}

// Equal supports form a whole common block. Coalesce them in one pass
// instead of materialising all pairs of a wide shared sum.
fn coalesce(
    program: &mut Program,
    base: usize,
    columns: &mut Vec<Column>,
) -> Option<bool> {
    let mut groups = BTreeMap::<Vec<usize>, Vec<usize>>::new();
    let old = columns.len();
    for column in columns.drain(..) {
        groups.entry(column.rows).or_default().push(column.operand);
    }
    for (rows, inputs) in groups {
        if let [operand] = inputs.as_slice() {
            columns.push(Column {
                operand: *operand,
                rows,
            });
        } else {
            columns.push(program.define(base, rows, inputs)?);
        }
    }
    Some(columns.len() < old)
}

// Enumerate wedges through one column at a time. Only one best partner
// per column is stored, even for a dense incidence matrix. Disjoint pairs
// are contracted simultaneously, with the highest saving taking priority.
fn batch(
    program: &mut Program,
    base: usize,
    columns: &mut Vec<Column>,
) -> Option<bool> {
    let mut lists = BTreeMap::<usize, Vec<usize>>::new();
    for (i, column) in columns.iter().enumerate() {
        for &row in &column.rows {
            lists.entry(row).or_default().push(i);
        }
    }
    let mut counts = vec![0_usize; columns.len()];
    let mut touched = Vec::new();
    let mut choices = Vec::new();
    for (i, column) in columns.iter().enumerate() {
        if crate::cancellation::is_cancelled() {
            return None;
        }
        for row in &column.rows {
            let neighbors = lists.get(row)?;
            let start = neighbors.partition_point(|&j| j <= i);
            for &j in neighbors.get(start..)? {
                let hits = counts.get_mut(j)?;
                if *hits == 0 {
                    touched.push(j);
                }
                *hits = hits.checked_add(1)?;
            }
        }
        let mut best = (1, Reverse(usize::MAX));
        for &j in &touched {
            best = best.max((std::mem::take(counts.get_mut(j)?), Reverse(j)));
        }
        touched.clear();
        if best.0 >= 2 {
            choices.push((Reverse(best.0), i, best.1.0));
        }
    }
    if choices.is_empty() {
        return Some(false);
    }
    choices.sort_unstable();
    let mut taken = vec![false; columns.len()];
    for (_, i, j) in choices {
        let [left, right] = taken.get_disjoint_mut([i, j]).ok()?;
        if *left || *right {
            continue;
        }
        *left = true;
        *right = true;
        let [a, b] = columns.get_disjoint_mut([i, j]).ok()?;
        let rows = a
            .rows
            .iter()
            .copied()
            .filter(|r| b.rows.binary_search(r).is_ok())
            .collect();
        let column = program.combine(base, a, b, rows)?;
        columns.push(column);
    }
    Some(true)
}

fn pack(
    job: &Job,
    base: usize,
) -> Option<Program> {
    let mut program = Program::default();
    let mut columns = job
        .columns
        .iter()
        .map(|column| {
            Column {
                operand: column.operand,
                rows: column.rows.clone(),
            }
        })
        .collect::<Vec<_>>();
    loop {
        if crate::cancellation::is_cancelled() {
            return None;
        }
        columns.retain(|column| {
            if column.rows.len() < 2 {
                program.emit(column);
                return false;
            }
            true
        });
        if columns.len() < 2 {
            break;
        }
        let incidences = columns.iter().map(|c| c.rows.len()).sum::<usize>();
        if incidences <= EXACT_INCIDENCES {
            exact(&mut program, base, &mut columns)?;
            break;
        }
        if !coalesce(&mut program, base, &mut columns)? && !batch(&mut program, base, &mut columns)?
        {
            break;
        }
    }
    for column in &columns {
        program.emit(column);
    }
    Some(program)
}

// The planner works only on integers. Intern the chosen forest once,
// in the same order irrespective of which worker finished first.
pub(super) fn rewrite(
    dag: &mut Dag,
    roots: &mut [usize],
) -> Option<()> {
    let mut live = dag.live(roots);
    live.sort_unstable();
    let base = dag.nodes.len();
    let mut jobs = Vec::new();
    for op in [core::ADD, core::MUL] {
        partition(dag, &live, op, &mut jobs);
    }
    let programs = par::map_slice(&jobs, 4, |job| {
        let program = pack(job, base)?;
        if !program.definitions.is_empty() {
            program.verify(dag, job)?;
        }
        Some(program)
    });
    let mut definitions = BTreeMap::<usize, Vec<(usize, Vec<usize>)>>::new();
    let mut outputs = BTreeMap::new();
    let mut mapped = vec![None; base];
    for (job, program) in jobs.into_iter().zip(programs) {
        let program = program?;
        if program.definitions.is_empty() {
            continue;
        }
        let offset = mapped.len().checked_sub(base)?;
        let relocate = |mut inputs: Vec<usize>| {
            for id in &mut inputs {
                if *id >= base {
                    *id = id.checked_add(offset)?;
                }
            }
            Some(inputs)
        };
        for definition in program.definitions {
            let inputs = relocate(definition.inputs)?;
            definitions
                .entry(definition.first)
                .or_default()
                .push((mapped.len(), inputs));
            mapped.push(None);
        }
        for row in job.rows {
            let inputs = relocate(program.outputs.get(&row)?.clone())?;
            outputs.insert(row, (job.op, inputs));
        }
    }
    if outputs.is_empty() {
        return Some(());
    }
    for i in live {
        let id = match dag.nodes.get(i)?.clone() {
            | Local::Scoped(..) | Local::Leaf(_) => i,
            | Local::Op(op, original) => {
                let associative = op == core::ADD || op == core::MUL;
                let mut build = |inputs: &[usize], table: &[Option<usize>]| {
                    let mut children = inputs
                        .iter()
                        .map(|&k| *table.get(k)?)
                        .collect::<Option<Vec<_>>>()?;
                    if associative {
                        if let [only] = children.as_slice() {
                            return Some(*only);
                        }
                        children.sort_unstable();
                    }
                    Some(dag.intern(Local::Op(op, children)))
                };
                if let Some(steps) = definitions.remove(&i) {
                    for (slot, inputs) in steps {
                        let group = build(&inputs, &mapped)?;
                        *mapped.get_mut(slot)? = Some(group);
                    }
                }
                if let Some((head, inputs)) = outputs.remove(&i) {
                    if head != op || inputs.is_empty() {
                        return None;
                    }
                    build(&inputs, &mapped)?
                } else {
                    build(&original, &mapped)?
                }
            },
        };
        *mapped.get_mut(i)? = Some(id);
    }
    for root in roots {
        *root = (*mapped.get(*root)?)?;
    }
    Some(())
}
