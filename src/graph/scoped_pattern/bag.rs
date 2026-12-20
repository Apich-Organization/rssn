//! Reversible occurrence lists for scoped commutative matching.
//!
//! Each slot represents a run of identical concrete nodes. The ordered
//! set holds only witnesses available to a fresh hole. A choice saves
//! just the next slot. Backtracking restores supply and visibility in
//! reverse order before the cursor is used again.
#![allow(
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    reason = "slots and row indices are internal to one bag and undo reverses a successful removal"
)]

use super::Binders;
use super::MatchState;
use super::ScopedCapture;
use super::ScopedPattern;
use crate::graph::NodeId;
use crate::graph::id::FastMap;
use num_integer::Integer;
use std::collections::BTreeMap;
use std::collections::BTreeSet;

struct Slot {
    node: NodeId,
    copies: usize,
    key: Option<usize>,
    same: Option<usize>,
}

#[derive(Default)]
struct Supply {
    first: Option<usize>,
    free: usize,
}

pub(super) struct Bag<'p> {
    rows: Vec<&'p ScopedPattern>,
    available: BTreeSet<usize>,
    slots: Vec<Slot>,
    supplies: FastMap<usize, Supply>,
    demand: Vec<usize>,
}

impl<'p> Bag<'p> {
    pub(super) fn new(
        rows: Vec<&'p ScopedPattern>,
        children: &[NodeId],
        ambient: &Binders,
        state: &mut MatchState<'_, '_, 'p>,
    ) -> Option<Self> {
        let mut slots = Vec::<Slot>::new();
        for &node in children {
            if let Some(last) = slots.last_mut()
                && last.node == node
            {
                last.copies += 1;
                continue;
            }
            slots.push(Slot {
                node,
                copies: 1,
                key: None,
                same: None,
            });
        }
        let mut bag = Self {
            rows,
            available: BTreeSet::new(),
            slots,
            supplies: FastMap::default(),
            demand: Vec::new(),
        };
        // A nontrivial descendant class can offer a different abstraction
        // on every visit. Never constrain it by its current spelling.
        if !state.classes
            || bag
                .slots
                .iter()
                .all(|slot| state.graph.class_size(state.graph.find(slot.node)) == 1)
        {
            bag.index(ambient, state)?;
        }
        bag.available = if bag.supplies.is_empty() {
            (0..bag.slots.len()).collect()
        } else {
            bag.supplies.values().filter_map(|s| s.first).collect()
        };
        Some(bag)
    }

    // If all holes abstract over the same parameters, each occurrence
    // supplies exactly one alpha key. All m occurrences of a hole must
    // draw from one key. Reserve m units when visiting its first row and
    // consume one physical occurrence per row in the original order.
    fn index(
        &mut self,
        ambient: &Binders,
        state: &mut MatchState<'_, '_, 'p>,
    ) -> Option<()> {
        let ScopedPattern::Capture { arguments, .. } = self.rows[0] else {
            return Some(());
        };
        let mut first = FastMap::default();
        let mut demand = vec![0usize; self.rows.len()];
        for (i, &row) in self.rows.iter().enumerate() {
            let ScopedPattern::Capture { id, arguments: args } = row else {
                return Some(());
            };
            if args.len() == arguments.len() {
                state.spend(args.len())?;
            }
            if args != arguments {
                return Some(());
            }
            demand[*first.entry(*id).or_insert(i)] += 1;
        }
        if first.len() == self.rows.len() {
            return Some(());
        }
        let divisor = demand.iter().fold(0usize, |d, m| d.gcd(m));
        let (symbols, _) = state.parameters(ambient, arguments)?;
        for (i, slot) in self.slots.iter_mut().enumerate().rev() {
            let key = state.quote(slot.node, ambient, &symbols)?;
            let supply = self.supplies.entry(key).or_default();
            slot.key = Some(key);
            slot.same = supply.first.replace(i);
            supply.free += slot.copies;
        }
        // Every key's multiplicity must be a sum of whole hole demands.
        if self
            .supplies
            .values()
            .any(|s| !s.free.is_multiple_of(divisor))
        {
            return None;
        }
        self.demand = demand;
        Some(())
    }

    pub(super) fn start(
        &self,
        row: usize,
        captures: &BTreeMap<u32, ScopedCapture>,
    ) -> Option<usize> {
        if !self.supplies.is_empty()
            && let ScopedPattern::Capture { id, .. } = self.rows[row]
            && let Some(bound) = captures.get(id)
        {
            return self.supplies.get(&bound.abstracted)?.first;
        }
        self.available.first().copied()
    }

    pub(super) fn next(
        &self,
        row: usize,
        slot: usize,
        captures: &BTreeMap<u32, ScopedCapture>,
    ) -> Option<usize> {
        if !self.supplies.is_empty()
            && let ScopedPattern::Capture { id, .. } = self.rows[row]
            && captures.contains_key(id)
        {
            return None;
        }
        self.available.range((slot + 1)..).next().copied()
    }

    pub(super) fn take(
        &mut self,
        row: usize,
        i: usize,
    ) -> Option<(&'p ScopedPattern, NodeId, bool)> {
        let slot = &mut self.slots[i];
        if let Some(key) = slot.key {
            let supply = self.supplies.get_mut(&key)?;
            // Exchanging two occurrences with the same abstraction cannot
            // change any later constraint. Keep the first concrete witness.
            if supply.first != Some(i) {
                return None;
            }
            supply.free = supply.free.checked_sub(self.demand[row])?;
            if slot.copies == 1 {
                supply.first = slot.same;
                if supply.free > 0
                    && let Some(next) = slot.same
                {
                    self.available.insert(next);
                }
            }
            if supply.free == 0 || slot.copies == 1 {
                self.available.remove(&i);
            }
        } else if slot.copies == 1 {
            self.available.remove(&i);
        }
        slot.copies -= 1;
        Some((self.rows[row], slot.node, row + 1 < self.rows.len()))
    }

    pub(super) fn restore(
        &mut self,
        row: usize,
        i: usize,
    ) {
        let slot = &mut self.slots[i];
        if let Some(key) = slot.key {
            let supply = self.supplies.entry(key).or_default();
            if slot.copies == 0
                && let Some(next) = slot.same
            {
                self.available.remove(&next);
            }
            supply.first = Some(i);
            supply.free += self.demand[row];
            if supply.free > 0 {
                self.available.insert(i);
            }
        } else {
            self.available.insert(i);
        }
        slot.copies += 1;
    }
}
