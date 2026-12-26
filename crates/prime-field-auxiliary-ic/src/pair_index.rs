//! Retained signed pair witnesses for staged three/four-point decomposition.
use crate::field::{CubicOrbit, F};
use crate::{
    BatchScratch, Curve, Error, FactorBase, MultiRelation, MultiSignedRelation, Point, Result,
    SignedTerm,
};
use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};
use std::sync::atomic::{AtomicU64, Ordering};
static NEXT_ID: AtomicU64 = AtomicU64::new(1);

#[derive(Default)]
pub(crate) struct KeyHasher(u64);
impl Hasher for KeyHasher {
    fn write(&mut self, bytes: &[u8]) {
        for &byte in bytes {
            self.0 = self
                .0
                .wrapping_mul(0x100000001b3)
                .wrapping_add(u64::from(byte));
        }
    }
    fn write_u64(&mut self, value: u64) {
        let mut x = value;
        x ^= x >> 30;
        x = x.wrapping_mul(0xbf58476d1ce4e5b9);
        x ^= x >> 27;
        x = x.wrapping_mul(0x94d049bb133111eb);
        self.0 = x ^ (x >> 31);
    }
    fn finish(&self) -> u64 {
        self.0
    }
}
type Lookup = HashMap<u64, usize, BuildHasherDefault<KeyHasher>>;
const DEFAULT_X_BITMAP_BITS: usize = 20;
fn x_bitmap_bit(x: u64, bits: usize) -> usize {
    (x.wrapping_mul(0x9e3779b97f4a7c15) >> (64 - bits)) as usize
}
type Pair = [SignedTerm; 2];
struct Entry {
    point: Option<Point>,
    first: Pair,
    collisions: Vec<Pair>,
}
impl Entry {
    fn witness_count(&self) -> usize {
        1 + self.collisions.len()
    }
    fn witness(&self, index: usize) -> &Pair {
        if index == 0 {
            &self.first
        } else {
            &self.collisions[index - 1]
        }
    }
    fn witnesses(&self) -> impl Iterator<Item = &Pair> {
        std::iter::once(&self.first).chain(self.collisions.iter())
    }
}

/// Exact counters for indexed decomposition, without performance qualification.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct PairIndexStats {
    /// Raw signed pair sums constructed, including exceptional identity pairs.
    pub constructed_pairs: u64,
    /// Distinct finite/identity pair classes retained.
    pub entries: usize,
    /// Additional witnesses retained for repeated pair classes.
    pub collision_witnesses: u64,
    /// Probe candidate points produced, including unused final chunk positions.
    pub generated_candidates: u64,
    /// Candidate points actually looked up in the pair index.
    pub lookups: u64,
    /// Successful signed decompositions, including cached ones.
    pub hits: u64,
    /// Reused signed witnesses for the most recent successful target x.
    pub cache_hits: u64,
    /// Full signed point sums replayed before accepting a fresh result.
    pub group_replays: u64,
}

/// Exact work counters for one fixed-prefix hybrid decomposition branch.
///
/// The caller fixes one or two signed factor-base variables. Their sum is an
/// auxiliary bridge point, and the retained pair index solves the remaining
/// two-variable equation against `target - bridge`. These are deterministic
/// operation counts, not timing or performance evidence.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct PrefixSplitStats {
    /// Number of signed variables fixed by the caller (`1` or `2`).
    pub fixed_terms: usize,
    /// Group additions needed to form the prefix and subtract it from target.
    pub prefix_group_additions: u64,
    /// Residual bridge candidates produced by this branch (always one).
    pub residual_candidates: u64,
    /// Exact pair-index lookups performed by this branch (always one).
    pub index_lookups: u64,
    /// Retained suffix witnesses considered before success or exhaustion.
    pub suffix_witnesses_considered: u64,
    /// Complete signed point sums replayed before accepting a full relation.
    pub full_group_replays: u64,
}

/// One public fixed prefix for batched `1+2` or `2+2` decomposition.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FixedPrefix {
    terms: [SignedTerm; 2],
    len: u8,
}

impl FixedPrefix {
    /// Construct a one-term prefix for a three-summand relation.
    pub fn one(term: SignedTerm) -> Self {
        Self {
            terms: [term, SignedTerm::default()],
            len: 1,
        }
    }

    /// Construct a two-term prefix for a four-summand relation.
    pub fn two(first: SignedTerm, second: SignedTerm) -> Self {
        Self {
            terms: [first, second],
            len: 2,
        }
    }

    /// Signed factor-base terms in this prefix.
    pub fn terms(&self) -> &[SignedTerm] {
        &self.terms[..usize::from(self.len)]
    }
}

/// Exact setup and online counters for a fixed-prefix target panel.
///
/// Prefix bridge points and the pair index are target independent. Prefixes
/// are summed once, while every target/prefix residual is formed in a batched
/// affine-addition chunk and screened by the retained no-false-negative x
/// bitmap before an exact hash lookup. Counts are deterministic diagnostics,
/// not timing or performance evidence.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct PrefixBatchStats {
    /// Public targets supplied to the panel.
    pub targets: usize,
    /// Public fixed prefixes supplied to every target.
    pub prefixes: usize,
    /// Signed pair sums constructed once by the reused pair index.
    pub pair_index_constructed_pairs: u64,
    /// Distinct finite/identity pair classes in the reused pair index.
    pub pair_index_entries: usize,
    /// Group additions used once to construct all prefix bridge points.
    pub prefix_setup_group_additions: u64,
    /// Nonempty affine batches used once to construct two-term prefixes.
    pub prefix_setup_batches: u64,
    /// Nonempty residual batches submitted to the affine batch adder.
    pub residual_batches: u64,
    /// Target-minus-bridge group additions materialized by those batches.
    pub residual_group_additions: u64,
    /// Residual candidates materialized, including candidates after an earlier
    /// hit within the same already-constructed batch.
    pub residual_candidates: u64,
    /// Residuals passing the no-false-negative x bitmap or identity check.
    pub bitmap_positive_candidates: u64,
    /// Exact pair-index hash lookups attempted before each target's first hit.
    pub exact_index_lookups: u64,
    /// Retained pair witnesses considered after exact lookup hits.
    pub suffix_witnesses_considered: u64,
    /// Complete three- or four-term group equations replayed.
    pub full_group_replays: u64,
    /// Targets for which a replayed relation was returned.
    pub hits: u64,
}

/// Arithmetic plan for forming all signed residuals at arity three on toy
/// fields. Both plans retain the usual pair table and group verification.
pub enum ThreeResiduals<'a> {
    /// Share one abscissa denominator between the two signs of each point.
    PairedX,
    /// Share one denominator across each checked horizontal cubic orbit.
    /// The rows must partition the base and preserve tangent multiplicities.
    Cubic(&'a [MultiRelation]),
}

enum ThreeResidualPlan {
    PairedX(Vec<Option<Point>>),
    Cubic(Vec<CubicOrbit>),
}

/// Reusable pair table, independent of the target and its unknown scalar.
///
/// Every negation class retains all pair witnesses, so overlapping pair
/// decompositions can be tried without silently dropping valid alternatives.
/// Table construction and probe chunk memory are explicitly bounded.
pub struct PairIndex<const B: u32> {
    id: u64,
    curve: Curve<B>,
    base: Vec<Point>,
    entries: Vec<Entry>,
    lookup: Lookup,
    x_bitmap: Vec<u64>,
    x_bitmap_bits: usize,
    identity: Option<usize>,
    chunk: usize,
    three_residuals: Option<ThreeResidualPlan>,
    stats: PairIndexStats,
}

/// Caller-owned probe buffers, counters and a one-entry signed target cache.
pub struct PairWorkspace {
    owner: u64,
    left: Vec<Option<Point>>,
    right: Vec<Option<Point>>,
    meta: Vec<(usize, bool)>,
    batch: BatchScratch,
    last: Option<(u8, Point, MultiSignedRelation)>,
    stats: PairIndexStats,
}

fn flip(mut pair: Pair, negative: bool) -> Pair {
    if negative {
        for term in &mut pair {
            term.negative = !term.negative;
        }
    }
    pair
}
fn noncancelling(terms: &[SignedTerm]) -> bool {
    for (i, a) in terms.iter().enumerate() {
        if terms[i + 1..]
            .iter()
            .any(|b| a.index == b.index && a.negative != b.negative)
        {
            return false;
        }
    }
    true
}

impl<const B: u32> PairIndex<B> {
    /// Build at most `max_pairs` signed pair witnesses with batched arithmetic.
    /// Negation-folded construction evaluates exactly `columns^2` raw pairs.
    pub fn new(base: &FactorBase<B>, max_pairs: usize, chunk: usize) -> Result<Self> {
        Self::new_with_bitmap_bits(base, max_pairs, chunk, DEFAULT_X_BITMAP_BITS)
    }
    /// Build with an opt-in 22-bit x bitmap for GPU candidate screening.
    /// The default remains 20 bits; all exact witnesses remain in the index.
    pub fn new_with_bitmap_bits(
        base: &FactorBase<B>,
        max_pairs: usize,
        chunk: usize,
        bitmap_bits: usize,
    ) -> Result<Self> {
        if bitmap_bits != 20 && bitmap_bits != 22 {
            return Err(Error::Invalid("pair bitmap bits must be 20 or 22"));
        }
        let columns = base.representatives().len();
        let size = columns
            .checked_mul(columns)
            .ok_or(Error::ResourceLimit("pair index size overflow"))?;
        if size > max_pairs {
            return Err(Error::ResourceLimit("pair index reservation"));
        }
        if !(1..=16384).contains(&chunk) {
            return Err(Error::Invalid("pair chunk must be 1..=16384"));
        }
        let mut current = NEXT_ID.load(Ordering::Relaxed);
        let id = loop {
            let next = current
                .checked_add(1)
                .ok_or(Error::ResourceLimit("pair index identity"))?;
            match NEXT_ID.compare_exchange_weak(current, next, Ordering::Relaxed, Ordering::Relaxed)
            {
                Ok(_) => break current,
                Err(observed) => current = observed,
            }
        };
        let mut result = Self {
            id,
            curve: base.curve(),
            base: base.representatives().to_vec(),
            entries: Vec::with_capacity(size),
            lookup: Lookup::with_capacity_and_hasher(size, BuildHasherDefault::default()),
            x_bitmap: if B == 31 && columns <= 384 {
                vec![0; 1 << (bitmap_bits - 6)]
            } else {
                Vec::new()
            },
            x_bitmap_bits: bitmap_bits,
            identity: None,
            chunk,
            three_residuals: None,
            stats: PairIndexStats::default(),
        };
        let mut left = Vec::with_capacity(chunk);
        let mut right = Vec::with_capacity(chunk);
        let mut pairs = Vec::with_capacity(chunk);
        let mut batch = BatchScratch::default();
        for i in 0..columns {
            for j in i..columns {
                for negative in [false, true] {
                    if i == j && negative {
                        continue;
                    }
                    left.push(Some(result.base[i]));
                    right.push(Some(if negative {
                        result.curve.neg_inner(result.base[j])
                    } else {
                        result.base[j]
                    }));
                    pairs.push([
                        SignedTerm {
                            index: i,
                            negative: false,
                        },
                        SignedTerm { index: j, negative },
                    ]);
                    if left.len() == chunk {
                        result.flush_build(&mut left, &right, &pairs, &mut batch);
                        left.clear();
                        right.clear();
                        pairs.clear();
                    }
                }
            }
        }
        result.flush_build(&mut left, &right, &pairs, &mut batch);
        result.stats.entries = result.entries.len();
        Ok(result)
    }
    /// Prepare an alternative arity-three residual calculation on a toy field.
    /// The caller must include preparation in cold comparisons. Higher and
    /// lower arities continue to use the standard search.
    pub fn with_three_residuals(mut self, method: ThreeResiduals<'_>) -> Result<Self> {
        if B > 19 || self.base.len() > 2048 {
            return Err(Error::Invalid("three-residual batch exceeds toy limits"));
        }
        self.three_residuals = Some(match method {
            ThreeResiduals::PairedX => ThreeResidualPlan::PairedX(
                self.base
                    .iter()
                    .flat_map(|&p| [Some(self.curve.neg_inner(p)), Some(p)])
                    .collect(),
            ),
            ThreeResiduals::Cubic(rows) => ThreeResidualPlan::Cubic(self.cubic_orbits(rows)?),
        });
        Ok(self)
    }

    fn cubic_orbits(&self, rows: &[MultiRelation]) -> Result<Vec<CubicOrbit>> {
        if self.curve.coefficients().0 != F::<B>::P - 3 || rows.len() > self.base.len() {
            return Err(Error::Invalid("invalid cubic orbit plan"));
        }
        let mut covered = vec![false; self.base.len()];
        let mut orbits = Vec::with_capacity(rows.len());
        for row in rows {
            let terms: [SignedTerm; 3] = row
                .decomposition
                .summands()
                .try_into()
                .map_err(|_| Error::Invalid("cubic orbit needs three roots"))?;
            if row.a != 0
                || row.b != 0
                || terms
                    .iter()
                    .any(|term| term.negative || term.index >= self.base.len())
            {
                return Err(Error::Invalid("cubic orbit needs unsigned base columns"));
            }
            let columns = terms.map(|term| term.index);
            let p = columns.map(|col| self.base[col]);
            let [x0, x1, x2] = p.map(Point::x);
            let xsum = F::<B>::add(x0, F::<B>::add(x1, x2));
            let pair_sum = F::<B>::add(F::<B>::mul(x0, F::<B>::add(x1, x2)), F::<B>::mul(x1, x2));
            if p[1].y() != p[0].y()
                || p[2].y() != p[0].y()
                || xsum != 0
                || pair_sum != F::<B>::P - 3
            {
                return Err(Error::Invalid("cubic orbit roots disagree"));
            }
            for (i, &col) in columns.iter().enumerate() {
                if !columns[..i].contains(&col) && std::mem::replace(&mut covered[col], true) {
                    return Err(Error::Invalid("overlapping cubic orbits"));
                }
            }
            orbits.push(CubicOrbit {
                columns,
                ordinate_squared: F::<B>::sq(p[0].y()),
            });
        }
        if covered.contains(&false) {
            return Err(Error::Invalid("cubic orbits do not cover the base"));
        }
        Ok(orbits)
    }
    fn flush_build(
        &mut self,
        left: &mut [Option<Point>],
        right: &[Option<Point>],
        pairs: &[Pair],
        scratch: &mut BatchScratch,
    ) {
        self.curve.batch_add_inner(left, right, scratch);
        for (point, pair) in left.iter().copied().zip(pairs) {
            self.stats.constructed_pairs += 1;
            let (canonical, negative) = point.map_or((None, false), |p| {
                if p.y() > self.curve.modulus() / 2 {
                    (Some(self.curve.neg_inner(p)), true)
                } else {
                    (Some(p), false)
                }
            });
            let witness = flip(*pair, negative);
            let old = canonical.map_or(self.identity, |p| self.lookup.get(&p.x()).copied());
            if let Some(index) = old {
                self.entries[index].collisions.push(witness);
                self.stats.collision_witnesses += 1;
            } else {
                let index = self.entries.len();
                if let Some(p) = canonical {
                    self.lookup.insert(p.x(), index);
                    if !self.x_bitmap.is_empty() {
                        let bit = x_bitmap_bit(p.x(), self.x_bitmap_bits);
                        self.x_bitmap[bit >> 6] |= 1u64 << (bit & 63);
                    }
                } else {
                    self.identity = Some(index);
                }
                self.entries.push(Entry {
                    point: canonical,
                    first: witness,
                    collisions: Vec::new(),
                });
            }
        }
    }
    /// Construction counts. Online counts are in the caller workspace.
    pub fn stats(&self) -> &PairIndexStats {
        &self.stats
    }
    /// Canonical pair points in the exact outer-probe order. A batch screen
    /// must consume this order, including any identity entry.
    pub fn screen_points(&self) -> Vec<Option<Point>> {
        self.entries.iter().map(|entry| entry.point).collect()
    }
    /// The optional no-false-negative x bitmap used by exact CPU lookups.
    pub fn screen_bitmap(&self) -> &[u64] {
        &self.x_bitmap
    }
    /// Number of multiplicative-hash bits addressed by the x bitmap.
    pub fn screen_bitmap_bits(&self) -> usize {
        self.x_bitmap_bits
    }
    /// Allocate bounded scratch for repeated target queries.
    pub fn workspace(&self) -> PairWorkspace {
        PairWorkspace {
            owner: self.id,
            left: Vec::with_capacity(self.chunk),
            right: Vec::with_capacity(self.chunk),
            meta: Vec::with_capacity(self.chunk),
            batch: BatchScratch::default(),
            last: None,
            stats: PairIndexStats::default(),
        }
    }
    pub(crate) fn matches(&self, base: &FactorBase<B>) -> bool {
        self.curve.coefficients() == base.curve().coefficients()
            && self.base == base.representatives()
    }
    fn find(&self, p: Option<Point>) -> Option<(usize, bool)> {
        let index = match p {
            None => self.identity?,
            Some(p) => {
                if !self.bitmap_may_contain(Some(p)) {
                    return None;
                }
                *self.lookup.get(&p.x())?
            }
        };
        Some((
            index,
            p.is_some_and(|p| Some(p) != self.entries[index].point),
        ))
    }
    fn bitmap_may_contain(&self, point: Option<Point>) -> bool {
        match point {
            None => self.identity.is_some(),
            Some(_) if self.x_bitmap.is_empty() => true,
            Some(point) => {
                let bit = x_bitmap_bit(point.x(), self.x_bitmap_bits);
                self.x_bitmap[bit >> 6] & (1u64 << (bit & 63)) != 0
            }
        }
    }
    fn flush_fixed_prefix_setup(
        &self,
        prefix_sums: &mut [Option<Point>],
        workspace: &mut PairWorkspace,
    ) -> bool {
        if workspace.left.is_empty() {
            return false;
        }
        self.curve
            .batch_add_inner(&mut workspace.left, &workspace.right, &mut workspace.batch);
        for (&sum, &(prefix_index, _)) in workspace.left.iter().zip(&workspace.meta) {
            prefix_sums[prefix_index] = sum;
        }
        workspace.left.clear();
        workspace.right.clear();
        workspace.meta.clear();
        true
    }
    fn accepted(
        &self,
        target: Point,
        terms: &[SignedTerm],
        workspace: &mut PairWorkspace,
    ) -> Result<Option<MultiSignedRelation>> {
        if !noncancelling(terms) {
            return Ok(None);
        }
        let row = MultiSignedRelation::new(terms)?;
        let sum = terms.iter().fold(None, |sum, term| {
            self.curve.add_inner(
                sum,
                Some(if term.negative {
                    self.curve.neg_inner(self.base[term.index])
                } else {
                    self.base[term.index]
                }),
            )
        });
        workspace.stats.group_replays += 1;
        if sum != Some(target) {
            return Err(Error::InvalidCertificate("indexed pair witness replay"));
        }
        workspace.stats.hits += 1;
        workspace.last = Some((terms.len() as u8, target, row));
        Ok(Some(row))
    }
    fn probe(
        &self,
        m: u8,
        target: Point,
        workspace: &mut PairWorkspace,
        paired_x_filter: bool,
    ) -> Result<Option<MultiSignedRelation>> {
        if paired_x_filter {
            debug_assert_eq!(workspace.right.len() % 2, 0);
            debug_assert!(workspace
                .right
                .chunks_exact(2)
                .all(|pair| { pair[0].map(Point::x) == pair[1].map(Point::x) }));
            self.curve.batch_add_paired_x_filtered_assume_valid(
                Some(target),
                &workspace.right,
                &mut workspace.left,
                &mut workspace.batch,
                |x| {
                    if self.x_bitmap.is_empty() {
                        true
                    } else {
                        let bit = x_bitmap_bit(x, self.x_bitmap_bits);
                        self.x_bitmap[bit >> 6] & (1u64 << (bit & 63)) != 0
                    }
                },
            )?;
        } else {
            self.curve
                .batch_add_inner(&mut workspace.left, &workspace.right, &mut workspace.batch);
        }
        workspace.stats.generated_candidates += workspace.left.len() as u64;
        for i in 0..workspace.left.len() {
            workspace.stats.lookups += 1;
            if paired_x_filter && workspace.left[i].is_none() {
                continue;
            }
            if let Some(row) =
                self.match_residual(m, target, workspace.meta[i], workspace.left[i], workspace)?
            {
                return Ok(Some(row));
            }
        }
        Ok(None)
    }

    fn match_residual(
        &self,
        m: u8,
        target: Point,
        (outer, outer_negative): (usize, bool),
        residual: Option<Point>,
        workspace: &mut PairWorkspace,
    ) -> Result<Option<MultiSignedRelation>> {
        let Some((inner, negative)) = self.find(residual) else {
            return Ok(None);
        };
        let outer_count = if m == 3 {
            1
        } else {
            self.entries[outer].witness_count()
        };
        for oi in 0..outer_count {
            for inner_pair in self.entries[inner].witnesses() {
                let mut terms = [SignedTerm::default(); 4];
                if m == 3 {
                    terms[0] = SignedTerm {
                        index: outer,
                        negative: outer_negative,
                    };
                    terms[1..3].copy_from_slice(&flip(*inner_pair, negative));
                } else {
                    terms[..2]
                        .copy_from_slice(&flip(*self.entries[outer].witness(oi), outer_negative));
                    terms[2..].copy_from_slice(&flip(*inner_pair, negative));
                }
                if let Some(row) = self.accepted(target, &terms[..m as usize], workspace)? {
                    return Ok(Some(row));
                }
            }
        }
        Ok(None)
    }

    fn probe_three(
        &self,
        target: Point,
        plan: &ThreeResidualPlan,
        workspace: &mut PairWorkspace,
    ) -> Result<Option<MultiSignedRelation>> {
        workspace.left.resize(self.base.len() * 2, None);
        match plan {
            ThreeResidualPlan::PairedX(steps) => self.curve.batch_add_paired_x_assume_valid(
                Some(target),
                steps,
                &mut workspace.left,
                &mut workspace.batch,
            )?,
            ThreeResidualPlan::Cubic(orbits) => self.curve.batch_sub_cubic_orbits(
                target,
                &self.base,
                orbits,
                &mut workspace.left,
                &mut workspace.batch,
            ),
        }
        workspace.stats.generated_candidates += workspace.left.len() as u64;
        for i in 0..workspace.left.len() {
            workspace.stats.lookups += 1;
            if let Some(row) =
                self.match_residual(3, target, (i / 2, i % 2 != 0), workspace.left[i], workspace)?
            {
                return Ok(Some(row));
            }
        }
        Ok(None)
    }

    /// Recover an exact signed `m=2,3,4` witness, excluding explicit opposite
    /// occurrences of the same base point. Identity pair intermediates and
    /// exceptional additions are handled by the native group arithmetic.
    pub fn decompose(
        &self,
        m: u8,
        target: Point,
        workspace: &mut PairWorkspace,
    ) -> Result<Option<MultiSignedRelation>> {
        self.decompose_inner(m, target, workspace, None)
    }
    /// Solve one explicit fixed-variable branch of a three- or four-summand
    /// decomposition.
    ///
    /// A one-term prefix represents a `1 + 2` split and a two-term prefix a
    /// `2 + 2` split. The prefix is supplied by public factor-base indices and
    /// signs; no target scalar or known-log label is accepted. The method
    /// forms the auxiliary bridge point, performs one exact pair-index lookup,
    /// and replays the complete three- or four-term group equation before
    /// returning a relation.
    pub fn decompose_with_fixed_prefix(
        &self,
        target: Point,
        prefix: &[SignedTerm],
        workspace: &mut PairWorkspace,
    ) -> Result<(Option<MultiSignedRelation>, PrefixSplitStats)> {
        if workspace.owner != self.id {
            return Err(Error::Invalid("pair workspace belongs to another index"));
        }
        if !(1..=2).contains(&prefix.len()) || !self.curve.contains(Some(target)) {
            return Err(Error::Invalid("fixed-prefix decomposition input"));
        }
        if prefix.iter().any(|term| term.index >= self.base.len()) {
            return Err(Error::Invalid("fixed-prefix factor-base index"));
        }
        if !noncancelling(prefix) {
            return Err(Error::Invalid(
                "fixed prefix contains explicit cancellation",
            ));
        }

        let mut prefix_sum = None;
        for term in prefix {
            let point = if term.negative {
                self.curve.neg_inner(self.base[term.index])
            } else {
                self.base[term.index]
            };
            prefix_sum = self.curve.add_inner(prefix_sum, Some(point));
        }
        let residual = self.curve.add_inner(
            Some(target),
            prefix_sum.map(|point| self.curve.neg_inner(point)),
        );
        let mut stats = PrefixSplitStats {
            fixed_terms: prefix.len(),
            // The first prefix point needs no addition; the residual
            // subtraction contributes the missing operation.
            prefix_group_additions: prefix.len() as u64,
            residual_candidates: 1,
            index_lookups: 1,
            ..PrefixSplitStats::default()
        };
        workspace.stats.generated_candidates += 1;
        workspace.stats.lookups += 1;

        let Some((entry, negative)) = self.find(residual) else {
            return Ok((None, stats));
        };
        for pair in self.entries[entry].witnesses() {
            stats.suffix_witnesses_considered += 1;
            let suffix = flip(*pair, negative);
            let mut terms = [SignedTerm::default(); 4];
            terms[..prefix.len()].copy_from_slice(prefix);
            terms[prefix.len()..prefix.len() + 2].copy_from_slice(&suffix);
            let before = workspace.stats.group_replays;
            let relation = self.accepted(target, &terms[..prefix.len() + 2], workspace)?;
            stats.full_group_replays += workspace.stats.group_replays - before;
            if relation.is_some() {
                return Ok((relation, stats));
            }
        }
        Ok((None, stats))
    }
    /// Batch fixed-prefix residuals for a public target panel while reusing
    /// one pair index, prefix setup, affine scratch, and no-false-negative x
    /// bitmap.
    ///
    /// Prefix order is deterministic and the first replayed relation for each
    /// target is returned. A completed residual batch is fully charged even
    /// when an early relation in that batch ends the target search.
    pub fn decompose_targets_with_fixed_prefixes(
        &self,
        targets: &[Point],
        prefixes: &[FixedPrefix],
        workspace: &mut PairWorkspace,
    ) -> Result<(Vec<Option<MultiSignedRelation>>, PrefixBatchStats)> {
        if workspace.owner != self.id {
            return Err(Error::Invalid("pair workspace belongs to another index"));
        }
        if targets.is_empty() || prefixes.is_empty() {
            return Err(Error::Invalid("fixed-prefix target panel is empty"));
        }
        if targets
            .iter()
            .any(|&target| !self.curve.contains(Some(target)))
        {
            return Err(Error::Invalid("fixed-prefix target panel target"));
        }
        for prefix in prefixes {
            let terms = prefix.terms();
            if terms.iter().any(|term| term.index >= self.base.len()) {
                return Err(Error::Invalid("fixed-prefix factor-base index"));
            }
            if !noncancelling(terms) {
                return Err(Error::Invalid(
                    "fixed prefix contains explicit cancellation",
                ));
            }
        }
        let target_count = u64::try_from(targets.len())
            .map_err(|_| Error::ResourceLimit("fixed-prefix target count"))?;
        let prefix_count = u64::try_from(prefixes.len())
            .map_err(|_| Error::ResourceLimit("fixed-prefix branch count"))?;
        target_count
            .checked_mul(prefix_count)
            .ok_or(Error::ResourceLimit("fixed-prefix panel size"))?;

        let mut prefix_sums = Vec::new();
        prefix_sums
            .try_reserve_exact(prefixes.len())
            .map_err(|_| Error::ResourceLimit("fixed-prefix bridge storage"))?;
        prefix_sums.resize(prefixes.len(), None);
        let mut prefix_setup_group_additions = 0u64;
        let mut prefix_setup_batches = 0u64;
        workspace.left.clear();
        workspace.right.clear();
        workspace.meta.clear();
        for (prefix_index, prefix) in prefixes.iter().enumerate() {
            let terms = prefix.terms();
            let first = if terms[0].negative {
                self.curve.neg_inner(self.base[terms[0].index])
            } else {
                self.base[terms[0].index]
            };
            if terms.len() == 1 {
                prefix_sums[prefix_index] = Some(first);
                continue;
            }
            let second = if terms[1].negative {
                self.curve.neg_inner(self.base[terms[1].index])
            } else {
                self.base[terms[1].index]
            };
            workspace.left.push(Some(first));
            workspace.right.push(Some(second));
            workspace.meta.push((prefix_index, false));
            prefix_setup_group_additions += 1;
            if workspace.left.len() == self.chunk
                && self.flush_fixed_prefix_setup(&mut prefix_sums, workspace)
            {
                prefix_setup_batches += 1;
            }
        }
        if self.flush_fixed_prefix_setup(&mut prefix_sums, workspace) {
            prefix_setup_batches += 1;
        }

        let mut results = Vec::new();
        results
            .try_reserve_exact(targets.len())
            .map_err(|_| Error::ResourceLimit("fixed-prefix result storage"))?;
        results.resize(targets.len(), None);
        let mut stats = PrefixBatchStats {
            targets: targets.len(),
            prefixes: prefixes.len(),
            pair_index_constructed_pairs: self.stats.constructed_pairs,
            pair_index_entries: self.stats.entries,
            prefix_setup_group_additions,
            prefix_setup_batches,
            ..PrefixBatchStats::default()
        };

        for (target_index, &target) in targets.iter().enumerate() {
            'prefix_chunks: for start in (0..prefixes.len()).step_by(self.chunk) {
                let end = (start + self.chunk).min(prefixes.len());
                workspace.left.clear();
                workspace.right.clear();
                workspace.left.resize(end - start, Some(target));
                workspace.right.extend(
                    prefix_sums[start..end]
                        .iter()
                        .map(|&sum| sum.map(|point| self.curve.neg_inner(point))),
                );
                self.curve.batch_add_inner(
                    &mut workspace.left,
                    &workspace.right,
                    &mut workspace.batch,
                );
                let candidates = u64::try_from(end - start)
                    .map_err(|_| Error::ResourceLimit("fixed-prefix batch size"))?;
                stats.residual_batches += 1;
                stats.residual_group_additions += candidates;
                stats.residual_candidates += candidates;
                workspace.stats.generated_candidates += candidates;
                stats.bitmap_positive_candidates += workspace
                    .left
                    .iter()
                    .filter(|&&candidate| self.bitmap_may_contain(candidate))
                    .count() as u64;

                for offset in 0..end - start {
                    let residual = workspace.left[offset];
                    if !self.bitmap_may_contain(residual) {
                        continue;
                    }
                    stats.exact_index_lookups += 1;
                    workspace.stats.lookups += 1;
                    let Some((entry, negative)) = self.find(residual) else {
                        continue;
                    };
                    let prefix = prefixes[start + offset];
                    for pair in self.entries[entry].witnesses() {
                        stats.suffix_witnesses_considered += 1;
                        let suffix = flip(*pair, negative);
                        let mut terms = [SignedTerm::default(); 4];
                        let prefix_len = prefix.terms().len();
                        terms[..prefix_len].copy_from_slice(prefix.terms());
                        terms[prefix_len..prefix_len + 2].copy_from_slice(&suffix);
                        let before = workspace.stats.group_replays;
                        let relation =
                            self.accepted(target, &terms[..prefix_len + 2], workspace)?;
                        stats.full_group_replays += workspace.stats.group_replays - before;
                        if let Some(relation) = relation {
                            results[target_index] = Some(relation);
                            stats.hits += 1;
                            break 'prefix_chunks;
                        }
                    }
                }
            }
        }
        Ok((results, stats))
    }
    /// Probe only bitmap-positive candidate slots emitted by a batch screen.
    /// A zero flag can suppress a relation, so callers must validate the
    /// screen's no-false-negative contract before using it in a search.
    /// Exact point lookup and full witness replay remain on the CPU.
    pub fn decompose_masked(
        &self,
        target: Point,
        workspace: &mut PairWorkspace,
        flags: &[u8],
    ) -> Result<Option<MultiSignedRelation>> {
        if flags.len() != self.entries.len() * 2 || flags.iter().any(|&flag| flag > 2) {
            return Err(Error::Invalid("indexed candidate mask"));
        }
        self.decompose_inner(4, target, workspace, Some(flags))
    }
    fn decompose_inner(
        &self,
        m: u8,
        target: Point,
        workspace: &mut PairWorkspace,
        flags: Option<&[u8]>,
    ) -> Result<Option<MultiSignedRelation>> {
        if workspace.owner != self.id {
            return Err(Error::Invalid("pair workspace belongs to another index"));
        }
        if !(2..=4).contains(&m) || !self.curve.contains(Some(target)) {
            return Err(Error::Invalid("indexed decomposition input"));
        }
        if let Some((old_m, old_target, row)) = workspace.last {
            if old_m == m && old_target.x() == target.x() {
                let mut terms = row.summands().to_vec();
                if old_target != target {
                    for term in &mut terms {
                        term.negative = !term.negative;
                    }
                }
                workspace.stats.cache_hits += 1;
                workspace.stats.hits += 1;
                return Ok(Some(MultiSignedRelation::new(&terms)?));
            }
        }
        if m == 2 {
            if let Some((index, negative)) = self.find(Some(target)) {
                for pair in self.entries[index].witnesses() {
                    if let Some(row) = self.accepted(target, &flip(*pair, negative), workspace)? {
                        return Ok(Some(row));
                    }
                }
            }
            return Ok(None);
        }
        if m == 3 {
            if let Some(plan) = &self.three_residuals {
                return self.probe_three(target, plan, workspace);
            }
        }
        workspace.left.clear();
        workspace.right.clear();
        workspace.meta.clear();
        let count = if m == 3 {
            self.base.len()
        } else {
            self.entries.len()
        };
        let paired_x_filter = m == 4
            && flags.is_none()
            && self.identity.is_none()
            // An odd chunk would split an adjacent +/- pair at the flush.
            && self.chunk % 2 == 0
            && option_env!("M31_PAIRED_FILTER").is_some();
        for outer in 0..count {
            for negative in [false, true] {
                if flags.is_some_and(|flags| flags[2 * outer + usize::from(negative)] == 0) {
                    continue;
                }
                let point = if m == 3 {
                    Some(self.base[outer])
                } else {
                    self.entries[outer].point
                };
                if point.is_none() && negative {
                    continue;
                }
                // Candidate = target - signed outer point.
                let step = point.map(|p| if negative { p } else { self.curve.neg_inner(p) });
                workspace.left.push(Some(target));
                workspace.right.push(step);
                workspace.meta.push((outer, negative));
                if workspace.left.len() == self.chunk {
                    if let Some(row) = self.probe(m, target, workspace, paired_x_filter)? {
                        return Ok(Some(row));
                    }
                    workspace.left.clear();
                    workspace.right.clear();
                    workspace.meta.clear();
                }
            }
        }
        if !workspace.left.is_empty() {
            return self.probe(m, target, workspace, paired_x_filter);
        }
        Ok(None)
    }
}
impl PairWorkspace {
    /// Accumulated online counts for this workspace.
    pub fn stats(&self) -> &PairIndexStats {
        &self.stats
    }
}
