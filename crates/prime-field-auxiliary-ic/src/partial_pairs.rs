use crate::field::{mul_mod, sub_mod};
use crate::orbit_index::OrbitColumns;
use crate::pair_index::KeyHasher;
use crate::solve::SplitMix64;
use crate::{CubicAction, MultiRelation, MultiSignedRelation, Point, Result, SignedTerm};
use std::collections::hash_map::Entry;
use std::collections::HashMap;
use std::hash::BuildHasherDefault;

/// Exact counts for bounded, orbit-normalized partial collision collection.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct PartialCollisionStats {
    /// Finite residuals tested against the dictionary.
    pub probes: u64,
    /// Residuals that were the identity and were skipped.
    pub identities: u64,
    /// Distinct partial rows currently retained in the dictionary.
    pub retained: usize,
    /// New keys which could not be retained at the memory cap.
    pub discarded: u64,
    /// Hits with the same signed column after normalization, skipped since
    /// cancellation would give a direct group collision.
    pub direct_collisions: u64,
    /// Hits resulting in a signed pair row, before row deduplication.
    pub assembled_rows: u64,
}

#[derive(Clone, Copy)]
struct Partial {
    a: u64,
    b: u64,
    term: SignedTerm,
}

pub(crate) struct PartialPairs<const B: u32> {
    action: CubicAction<B>,
    rotations: Vec<[usize; 3]>,
    anchors: Vec<(SignedTerm, Point)>,
    rows: HashMap<u64, Partial, BuildHasherDefault<KeyHasher>>,
    limit: usize,
    pub(crate) stats: PartialCollisionStats,
}

impl<const B: u32> PartialPairs<B> {
    pub(crate) fn new(
        action: CubicAction<B>,
        columns: &OrbitColumns,
        base: &[Point],
        lanes: usize,
        seed: u64,
        limit: usize,
    ) -> Self {
        let representatives: Vec<_> = columns.representatives().collect();
        let mut rng = SplitMix64(seed ^ 0x143df8932b6ae221);
        let start = rng.below(representatives.len() as u64) as usize;
        let anchors = (0..lanes)
            .map(|i| {
                let index = representatives[(start + i) % representatives.len()];
                let negative = rng.next() & 1 != 0;
                let point = if negative {
                    // Store the point already negated for subtraction
                    // from the lane's first public group combination.
                    base[index]
                } else {
                    action.curve.neg_inner(base[index])
                };
                (SignedTerm { index, negative }, point)
            })
            .collect();
        Self {
            action,
            rotations: columns.rotations(),
            anchors,
            rows: HashMap::with_capacity_and_hasher(limit.min(64), BuildHasherDefault::default()),
            limit,
            stats: PartialCollisionStats::default(),
        }
    }

    pub(crate) fn negative_anchor(&self, lane: usize) -> Point {
        self.anchors[lane].1
    }

    pub(crate) fn observe(
        &mut self,
        lane: usize,
        residual: Option<Point>,
        a: u64,
        b: u64,
    ) -> Result<Option<MultiRelation>> {
        let Some(residual) = residual else {
            self.stats.identities += 1;
            return Ok(None);
        };
        self.stats.probes += 1;
        let (key, rotation, negative) = self.action.normalize(residual);
        let order = self.action.order;
        let eigenvalue = self.action.eigenvalue_power(rotation);
        let weight = if negative {
            order - eigenvalue
        } else {
            eigenvalue
        };
        let anchor = self.anchors[lane].0;
        let row = Partial {
            a: mul_mod(a, weight, order),
            b: mul_mod(b, weight, order),
            term: SignedTerm {
                index: self.rotations[anchor.index][rotation],
                negative: negative ^ anchor.negative,
            },
        };
        let at_limit = self.rows.len() == self.limit;
        let earlier = match self.rows.entry(key) {
            Entry::Occupied(entry) => *entry.get(),
            Entry::Vacant(entry) => {
                if at_limit {
                    self.stats.discarded += 1;
                } else {
                    entry.insert(row);
                    self.stats.retained += 1;
                }
                return Ok(None);
            }
        };
        if earlier.term == row.term {
            self.stats.direct_collisions += 1;
            return Ok(None);
        }
        let decomposition = MultiSignedRelation::new(&[
            earlier.term,
            SignedTerm {
                index: row.term.index,
                negative: !row.term.negative,
            },
        ])?;
        self.stats.assembled_rows += 1;
        Ok(Some(MultiRelation {
            a: sub_mod(earlier.a, row.a, order),
            b: sub_mod(earlier.b, row.b, order),
            decomposition,
        }))
    }
}
