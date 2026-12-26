//! A unified prime-field index-calculus path.
//!
//! Two improvements that had lived in separate prime-field experiments are
//! composed here on one relation stream:
//!
//! * an exact single-large-prime (`1LP`) partial-relation table, and
//! * streaming two-core peeling with homogeneous `col_G`-pivot extraction.
//!
//! The point of the composition is not a new asymptotic claim.  It is that a
//! caller can run the baseline `m = 2` full-rank pipeline and the composed
//! pipeline over the same counted group, factor-base rule, target sampler and
//! seed, so the two arms differ only in the improvements being compared.  The
//! relation matrix is over the factor-base columns plus the target column; the
//! large-prime column is eliminated exactly when two partials meet on the same
//! large prime.
//!
//! The implementation is deliberately bounded and single-threaded.  Its
//! counters are producer diagnostics: every group operation is charged through
//! [`GroupOps`], while field-batch, square-root, lookup and elimination counts
//! are kept separately so a later report can price them without pretending
//! they are already in one unit.
//!
//! `[pcc:unverified]`

use std::collections::VecDeque;
use std::time::Instant;

use crate::cryptanalysis::fx_hash::{FxBuild, FxMap};
use crate::cryptanalysis::ic_boundary::CountedGroup;
use crate::cryptanalysis::ic_boundary::{GroupOps, GroupPairScratch, PrimeCurve, PrimePoint};

/// Which stopping rule and relation vocabulary the run uses.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum UnifiedMode {
    /// The control: full-rank `m = 2`, no large-prime pool, stop only after
    /// the factor-base columns have full rank.
    FullRank,
    /// The composed path: exact `1LP` partials plus streaming two-core
    /// `col_G`-pivot extraction.
    #[default]
    TwoCoreLp1,
}

impl UnifiedMode {
    /// Stable name for reports.
    pub fn name(self) -> &'static str {
        match self {
            Self::FullRank => "full-rank-m2",
            Self::TwoCoreLp1 => "two-core-1lp-m2",
        }
    }
}

/// Bounds and public sampling parameters for [`solve_prime_unified`].
#[derive(Clone, Debug)]
pub struct UnifiedConfig {
    /// Baseline or composed pipeline.
    pub mode: UnifiedMode,
    /// Base columns; zero selects `ceil(r^(1/3))`.
    pub base_size: usize,
    /// Large-prime columns per factor-base column in the composed arm;
    /// the control ignores it.
    pub large_prime_multiplier: usize,
    /// Maximum sampled targets, including identity and rejected targets.
    pub max_trials: u64,
    /// SplitMix64 seed for public `(a, b)` target coefficients.
    pub seed: u64,
    /// Advance a public target walk instead of drawing two fresh scalar
    /// multiplications per trial.  The full-rank and composed arms receive
    /// the same stream when their seeds match.
    pub target_walk: bool,
}

impl Default for UnifiedConfig {
    fn default() -> Self {
        Self {
            mode: UnifiedMode::TwoCoreLp1,
            base_size: 0,
            large_prime_multiplier: 4,
            max_trials: 2_000_000,
            seed: 1,
            target_walk: false,
        }
    }
}

/// Public result of one bounded run.
#[derive(Clone, Debug)]
pub struct UnifiedReport {
    /// Which pipeline ran.
    pub mode: &'static str,
    /// Recovered scalar, when one was found and verified.
    pub recovered: Option<u64>,
    /// `recovered * G == target`, checked with the counted group.
    pub verified: bool,
    /// Factor-base columns used.
    pub factor_base_columns: usize,
    /// Large-prime columns offered to the composed arm.
    pub large_prime_columns: usize,
    /// Targets sampled.
    pub trials: u64,
    /// Full relations sent to elimination.
    pub full_relations: u64,
    /// Partial relations seen by the `1LP` table.
    pub lp1_partials: u64,
    /// Partial pairs that cancelled one large prime.
    pub lp1_merged: u64,
    /// Rank of the factor-base-only elimination at the stopping point.
    pub matrix_rank: usize,
    /// Exact group-operation ledger.
    pub group_ops: GroupOps,
    /// Number of batched residual subtraction calls.
    pub batch_subtractions: u64,
    /// Number of square-root candidates tried while building the pools.
    pub sqrt_attempts: u64,
    /// Number of Legendre tests while building the pools.
    pub legendre_tests: u64,
    /// Multiplies and inversions inside sparse elimination.
    pub matrix_muls: u64,
    /// Inversions inside sparse elimination.
    pub matrix_inversions: u64,
    /// Wall time of the whole call, for local diagnostics only.
    pub wall_seconds: f64,
}

impl UnifiedReport {
    /// A stable one-line summary for a CLI or test log.
    pub fn summary(&self) -> String {
        format!(
            "{} recovered={} verified={} trials={} rows={} lp1={}/{} rank={} adds={} doubles={} smul={}",
            self.mode,
            self.recovered.map_or_else(|| "-".into(), |d| d.to_string()),
            self.verified,
            self.trials,
            self.full_relations,
            self.lp1_merged,
            self.lp1_partials,
            self.matrix_rank,
            self.group_ops.adds,
            self.group_ops.doubles,
            self.group_ops.scalar_mults,
        )
    }
}

/// One abscissa of a signed factor-base column.
#[derive(Clone, Copy, Debug)]
struct Column {
    plus: PrimePoint,
    minus: PrimePoint,
}

/// Which pool a matched abscissa belongs to.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum PoolTag {
    Factor(usize),
    Large(usize),
}

/// One signed lookup table for the disjoint factor-base and large-prime
/// pools.  A residual costs one hash probe, not one per pool.
struct Pool {
    factor: Vec<Column>,
    large: Vec<Column>,
    by_x: FxMap<u64, PoolTag>,
}

impl Pool {
    /// Build both pools in one scan.  The large-prime pool starts after the
    /// factor base; scanning it from `x = 1` would make every large prime a
    /// factor-base point as well.
    fn build(
        curve: &PrimeCurve,
        factor_base_columns: usize,
        large_prime_columns: usize,
        counters: &mut PoolCounters,
    ) -> Self {
        let p = curve.p;
        let total = factor_base_columns + large_prime_columns;
        let mut columns = Vec::with_capacity(total);
        let mut x = 1u64;
        while columns.len() < total && x < p {
            let rhs = curve.rhs(x);
            counters.legendre_tests += 1;
            if curve.legendre(rhs) >= 0 {
                counters.sqrt_attempts += 1;
                if let Some(y) = curve.sqrt(rhs) {
                    let y = if y == 0 { 0 } else { y.min(p - y) };
                    let plus = PrimePoint::affine(x, y);
                    let minus = PrimePoint::affine(x, if y == 0 { 0 } else { p - y });
                    columns.push(Column { plus, minus });
                }
            }
            x += 1;
        }
        let large = if large_prime_columns == 0 {
            Vec::new()
        } else {
            columns.split_off(factor_base_columns.min(columns.len()))
        };
        let mut by_x =
            FxMap::with_capacity_and_hasher(columns.len() + large.len(), FxBuild::default());
        for (index, column) in columns.iter().enumerate() {
            by_x.insert(column.plus.x, PoolTag::Factor(index));
        }
        for (index, column) in large.iter().enumerate() {
            by_x.insert(column.plus.x, PoolTag::Large(index));
        }
        Self {
            factor: columns,
            large,
            by_x,
        }
    }

    fn factor_len(&self) -> usize {
        self.factor.len()
    }

    fn large_len(&self) -> usize {
        self.large.len()
    }

    /// Match an exact signed point, with `true` for the canonical ordinate
    /// and `false` for its negation.
    fn match_point(&self, point: PrimePoint) -> Option<(PoolTag, bool)> {
        let &tag = self.by_x.get(&point.x)?;
        let candidate = match tag {
            PoolTag::Factor(index) => self.factor[index],
            PoolTag::Large(index) => self.large[index],
        };
        if point == candidate.plus {
            Some((tag, true))
        } else if point == candidate.minus {
            Some((tag, false))
        } else {
            None
        }
    }
}

#[derive(Default)]
struct PoolCounters {
    legendre_tests: u64,
    sqrt_attempts: u64,
}

/// A relation row: `sum c_i*x_i + a + b*d = 0 (mod r)`.
#[derive(Clone, Debug)]
struct Row {
    coeffs: Vec<(usize, u64)>,
    a: u64,
    b: u64,
}

impl Row {
    fn from_unsorted(mut coeffs: Vec<(usize, u64)>, a: u64, b: u64, r: u64) -> Self {
        coeffs.sort_unstable_by_key(|&(column, _)| column);
        let mut merged: Vec<(usize, u64)> = Vec::with_capacity(coeffs.len());
        for (column, coefficient) in coeffs {
            let coefficient = coefficient % r;
            if coefficient == 0 {
                continue;
            }
            if let Some(last) = merged.last_mut() {
                if last.0 == column {
                    last.1 = add_mod(last.1, coefficient, r);
                    if last.1 == 0 {
                        merged.pop();
                    }
                    continue;
                }
            }
            merged.push((column, coefficient));
        }
        Self {
            coeffs: merged,
            a: a % r,
            b: b % r,
        }
    }
}

#[derive(Clone, Copy, Debug, Default)]
struct MatrixCounters {
    muls: u64,
    inversions: u64,
}

/// `left*s1 + right*s2`, with sparse coefficients.
fn combine(
    left: &Row,
    s1: u64,
    right: &Row,
    s2: u64,
    r: u64,
    counters: &mut MatrixCounters,
) -> Row {
    let mut out = Vec::with_capacity(left.coeffs.len() + right.coeffs.len());
    let mut i = 0usize;
    let mut j = 0usize;
    while i < left.coeffs.len() && j < right.coeffs.len() {
        let (li, lc) = left.coeffs[i];
        let (ri, rc) = right.coeffs[j];
        if li < ri {
            counters.muls += 1;
            let value = mul_mod(lc, s1, r);
            if value != 0 {
                out.push((li, value));
            }
            i += 1;
        } else if ri < li {
            counters.muls += 1;
            let value = mul_mod(rc, s2, r);
            if value != 0 {
                out.push((ri, value));
            }
            j += 1;
        } else {
            counters.muls += 2;
            let value = add_mod(mul_mod(lc, s1, r), mul_mod(rc, s2, r), r);
            if value != 0 {
                out.push((li, value));
            }
            i += 1;
            j += 1;
        }
    }
    while i < left.coeffs.len() {
        let (li, lc) = left.coeffs[i];
        counters.muls += 1;
        let value = mul_mod(lc, s1, r);
        if value != 0 {
            out.push((li, value));
        }
        i += 1;
    }
    while j < right.coeffs.len() {
        let (ri, rc) = right.coeffs[j];
        counters.muls += 1;
        let value = mul_mod(rc, s2, r);
        if value != 0 {
            out.push((ri, value));
        }
        j += 1;
    }
    counters.muls += 4;
    let a = add_mod(mul_mod(left.a, s1, r), mul_mod(right.a, s2, r), r);
    let b = add_mod(mul_mod(left.b, s1, r), mul_mod(right.b, s2, r), r);
    Row { coeffs: out, a, b }
}

/// Sparse incremental elimination over the factor-base columns.
#[derive(Clone, Debug, Default)]
struct Echelon {
    modulus: u64,
    pivots: Vec<Option<Row>>,
    rank: usize,
}

impl Echelon {
    fn new(modulus: u64, columns: usize) -> Self {
        Self {
            modulus,
            pivots: vec![None; columns],
            rank: 0,
        }
    }

    /// Insert a row; return the scalar when the row reduces to `b*d + a = 0`.
    fn insert(&mut self, mut row: Row, counters: &mut MatrixCounters) -> Option<u64> {
        let r = self.modulus;
        loop {
            let Some(&(column, coefficient)) = row.coeffs.first() else {
                if row.b == 0 {
                    return None;
                }
                counters.inversions += 1;
                counters.muls += 1;
                let inverse = inv_mod(row.b, r).expect("prime modulus");
                return Some(mul_mod(neg_mod(row.a, r), inverse, r));
            };
            if let Some(pivot) = self.pivots.get(column).cloned().flatten() {
                let factor = neg_mod(coefficient, r);
                row = combine(&row, 1, &pivot, factor, r, counters);
                continue;
            }
            counters.inversions += 1;
            let inverse = inv_mod(coefficient, r).expect("prime modulus");
            for (_, value) in &mut row.coeffs {
                counters.muls += 1;
                *value = mul_mod(*value, inverse, r);
            }
            counters.muls += 2;
            row.a = mul_mod(row.a, inverse, r);
            row.b = mul_mod(row.b, inverse, r);
            self.pivots[column] = Some(row);
            self.rank += 1;
            return None;
        }
    }

    fn rank(&self) -> usize {
        self.rank
    }

    fn flush(
        &mut self,
        rows: impl IntoIterator<Item = Row>,
        counters: &mut MatrixCounters,
    ) -> Option<u64> {
        for row in rows {
            if let Some(scalar) = self.insert(row, counters) {
                return Some(scalar);
            }
        }
        None
    }
}

/// Streaming two-core filter feeding [`Echelon`].
struct TwoCore {
    echelon: Echelon,
    rows: Vec<Option<Row>>,
    adjacency: Vec<Vec<usize>>,
    degree: Vec<usize>,
    in_core: Vec<bool>,
}

impl TwoCore {
    fn new(modulus: u64, columns: usize) -> Self {
        Self {
            echelon: Echelon::new(modulus, columns),
            rows: Vec::new(),
            adjacency: vec![Vec::new(); columns],
            degree: vec![0; columns],
            in_core: vec![false; columns],
        }
    }

    fn push(&mut self, row: Row, counters: &mut MatrixCounters) -> Option<u64> {
        if row.coeffs.is_empty() {
            return self.echelon.insert(row, counters);
        }
        let id = self.rows.len();
        let mut newly_core = Vec::new();
        let mut all_at_least_two = true;
        for &(column, _) in &row.coeffs {
            self.adjacency[column].push(id);
            self.degree[column] += 1;
            if self.degree[column] == 2 && !self.in_core[column] {
                newly_core.push(column);
            }
            if self.degree[column] < 2 {
                all_at_least_two = false;
            }
        }
        self.rows.push(Some(row.clone()));

        if all_at_least_two {
            // The row is now in the elimination; taking it out of the held
            // set prevents a later core promotion from inserting it twice.
            let row = self.rows[id].take().expect("the row was just pushed");
            if let Some(scalar) = self.echelon.insert(row, counters) {
                return Some(scalar);
            }
        }

        if !newly_core.is_empty() {
            let mut queue: VecDeque<usize> = newly_core.into_iter().collect();
            let mut promoted = Vec::new();
            while let Some(column) = queue.pop_front() {
                if self.in_core[column] || self.degree[column] < 2 {
                    continue;
                }
                self.in_core[column] = true;
                let ids = self.adjacency[column].clone();
                for id in ids {
                    if let Some(row) = &self.rows[id] {
                        if row.coeffs.iter().all(|&(c, _)| self.degree[c] >= 2) {
                            promoted.push(id);
                        }
                    }
                }
            }
            for id in promoted {
                if let Some(row) = self.rows[id].take() {
                    if let Some(scalar) = self.echelon.insert(row, counters) {
                        return Some(scalar);
                    }
                }
            }
        }
        None
    }

    fn rank(&self) -> usize {
        self.echelon.rank()
    }

    fn flush(&mut self, counters: &mut MatrixCounters) -> Option<u64> {
        let rows: Vec<Row> = self.rows.iter_mut().filter_map(Option::take).collect();
        self.echelon.flush(rows, counters)
    }
}

/// Exact partial relation whose one large-prime coefficient is `±1`.
#[derive(Clone, Debug)]
struct Partial {
    row: Row,
    positive: bool,
}

/// A hash table keyed by large-prime index.
struct Lp1Table {
    modulus: u64,
    entries: FxMap<usize, Partial>,
    partials: u64,
    merges: u64,
}

impl Lp1Table {
    fn new(modulus: u64) -> Self {
        Self {
            modulus,
            entries: FxMap::default(),
            partials: 0,
            merges: 0,
        }
    }

    fn insert_or_merge(
        &mut self,
        large_prime: usize,
        partial: Partial,
        counters: &mut MatrixCounters,
    ) -> Option<Row> {
        self.partials += 1;
        let Some(previous) = self.entries.get(&large_prime).cloned() else {
            self.entries.insert(large_prime, partial);
            return None;
        };
        self.merges += 1;
        let sign = if previous.positive == partial.positive {
            neg_mod(1, self.modulus)
        } else {
            1
        };
        let merged = combine(&partial.row, 1, &previous.row, sign, self.modulus, counters);
        if merged.coeffs.is_empty() && merged.b == 0 {
            None
        } else {
            Some(merged)
        }
    }
}

/// A tiny deterministic SplitMix64 stream for public target coefficients.
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn next(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn below(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        self.next() % bound
    }
}

/// A public target walk `R = aG + bQ`, advanced by one counted addition.
///
/// The jump table is fixed per run; a restart redraws only the starting
/// coefficients.  This removes the two scalar multiplications per trial of
/// the independent sampler while keeping both comparison arms on the same
/// public target stream.
struct TargetWalk {
    point: PrimePoint,
    a: u64,
    b: u64,
    jumps: Vec<(PrimePoint, u64, u64)>,
    rng: SplitMix64,
    steps: u64,
    cap: u64,
}

impl TargetWalk {
    fn new(
        curve: &PrimeCurve,
        generator: PrimePoint,
        target: PrimePoint,
        r: u64,
        seed: u64,
        ops: &mut GroupOps,
    ) -> Self {
        let mut rng = SplitMix64::new(seed ^ 0x7461_7267_6574_5f77);
        let mut jumps = Vec::with_capacity(16);
        while jumps.len() < 16 {
            let u = 1 + rng.below(r - 1);
            let v = 1 + rng.below(r - 1);
            let left = curve.mul(ops, generator, u);
            let right = curve.mul(ops, target, v);
            let point = curve.add(ops, left, right);
            if !point.infinity {
                jumps.push((point, u, v));
            }
        }
        let mut walk = Self {
            point: PrimePoint::INFINITY,
            a: 0,
            b: 0,
            jumps,
            rng,
            steps: 0,
            cap: ((r as f64).sqrt() * 4.0) as u64 + 1024,
        };
        walk.restart(curve, generator, target, r, ops);
        walk
    }

    fn restart(
        &mut self,
        curve: &PrimeCurve,
        generator: PrimePoint,
        target: PrimePoint,
        r: u64,
        ops: &mut GroupOps,
    ) {
        self.a = 1 + self.rng.below(r - 1);
        self.b = 1 + self.rng.below(r - 1);
        let left = curve.mul(ops, generator, self.a);
        let right = curve.mul(ops, target, self.b);
        self.point = curve.add(ops, left, right);
        self.steps = 0;
    }

    fn next(
        &mut self,
        curve: &PrimeCurve,
        generator: PrimePoint,
        target: PrimePoint,
        r: u64,
        ops: &mut GroupOps,
    ) -> Option<(PrimePoint, u64, u64)> {
        loop {
            if self.steps >= self.cap || self.point.infinity {
                self.restart(curve, generator, target, r, ops);
            }
            let current = (self.point, self.a, self.b);
            let index = partition_key(curve.key(&self.point)) % self.jumps.len();
            let (jump, u, v) = self.jumps[index];
            self.point = curve.add(ops, self.point, jump);
            self.a = add_mod(self.a, u, r);
            self.b = add_mod(self.b, v, r);
            self.steps += 1;
            if !current.0.infinity {
                return Some(current);
            }
        }
    }
}

fn partition_key(key: u64) -> usize {
    let mut z = key.wrapping_mul(0x9E37_79B9_7F4A_7C15);
    z ^= z >> 30;
    z as usize
}

fn add_mod(a: u64, b: u64, modulus: u64) -> u64 {
    let sum = u128::from(a) + u128::from(b);
    if sum >= u128::from(modulus) {
        (sum - u128::from(modulus)) as u64
    } else {
        sum as u64
    }
}

fn mul_mod(a: u64, b: u64, modulus: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(modulus)) as u64
}

fn neg_mod(a: u64, modulus: u64) -> u64 {
    if a == 0 {
        0
    } else {
        modulus - a
    }
}

fn inv_mod(a: u64, modulus: u64) -> Option<u64> {
    let (mut r0, mut r1) = (i128::from(modulus), i128::from(a % modulus));
    let (mut t0, mut t1) = (0i128, 1i128);
    while r1 != 0 {
        let quotient = r0 / r1;
        (r0, r1) = (r1, r0 - quotient * r1);
        (t0, t1) = (t1, t0 - quotient * t1);
    }
    if r0 != 1 {
        return None;
    }
    Some((((t0 % i128::from(modulus)) + i128::from(modulus)) % i128::from(modulus)) as u64)
}

fn cube_root_ceil(value: u64) -> usize {
    let mut root = (value as f64).cbrt().ceil() as u64;
    while root.saturating_mul(root).saturating_mul(root) < value {
        root += 1;
    }
    while root > 1 && (root - 1).saturating_mul(root - 1).saturating_mul(root - 1) >= value {
        root -= 1;
    }
    root.max(1) as usize
}

/// Run one bounded prime-order `m = 2` index-calculus solve.
///
/// `generator` and `target` are public curve points; `order` is the prime
/// order of the subgroup.  The target is sampled as `[a]G + [b]Q`, never from
/// a supplied secret.  The scalar is returned only after `d*G == target` is
/// checked with the counted group.
///
/// The instance must have cofactor one: every factor-base and large-prime
/// point has to lie in the same prime-order subgroup as `generator`.  The CLI
/// rejects a cofactor above one; a caller with a smaller subgroup must filter
/// the pools accordingly before using this function.
///
/// This function is a development control.  It does not claim a new exponent:
/// the relation search is generic, and both modes are expected to inherit the
/// usual square-root obstruction at cryptographic sizes.
pub fn solve_prime_unified(
    curve: &PrimeCurve,
    generator: PrimePoint,
    target: PrimePoint,
    order: u64,
    config: &UnifiedConfig,
) -> UnifiedReport {
    let started = Instant::now();
    let r = order;
    let base_size = if config.base_size == 0 {
        cube_root_ceil(r)
    } else {
        config.base_size
    };
    let large_prime_columns = if config.mode == UnifiedMode::TwoCoreLp1 {
        base_size.saturating_mul(config.large_prime_multiplier.max(1))
    } else {
        0
    };
    let mut pool_counters = PoolCounters::default();
    let mut ops = GroupOps::default();
    let pool = Pool::build(curve, base_size, large_prime_columns, &mut pool_counters);
    let factor_columns = pool.factor_len();

    let mut random_rng = SplitMix64::new(config.seed ^ 0x5072_696D_6555_6E69);
    let mut target_walk = config
        .target_walk
        .then(|| TargetWalk::new(curve, generator, target, r, config.seed, &mut ops));
    let mut full = Echelon::new(r, factor_columns);
    let mut core = TwoCore::new(r, factor_columns);
    let mut lp1 = Lp1Table::new(r);
    let mut matrix = MatrixCounters::default();
    let mut pending = None;
    let mut recovered = None;
    let mut verified = false;
    let mut trials = 0u64;
    let mut full_relations = 0u64;
    let mut batch_subtractions = 0u64;
    let mut scratch = GroupPairScratch::default();
    let mut targets = Vec::with_capacity(factor_columns);
    let mut residuals = Vec::with_capacity(factor_columns);
    let mut negatives = Vec::with_capacity(factor_columns);

    while trials < config.max_trials {
        trials += 1;
        let (point, a, b) = if let Some(walk) = target_walk.as_mut() {
            match walk.next(curve, generator, target, r, &mut ops) {
                Some(target) => target,
                None => continue,
            }
        } else {
            let a = 1 + random_rng.below(r - 1);
            let b = 1 + random_rng.below(r - 1);
            let left = curve.mul(&mut ops, generator, a);
            let right = curve.mul(&mut ops, target, b);
            (curve.add(&mut ops, left, right), a, b)
        };
        if point.infinity {
            continue;
        }
        let row_a = neg_mod(a, r);
        let row_b = neg_mod(b, r);

        // A target that is itself a base point is a one-column relation.
        if let Some((PoolTag::Factor(column), positive)) = pool.match_point(point) {
            full_relations += 1;
            let coefficient = if positive { 1 } else { neg_mod(1, r) };
            let row = Row::from_unsorted(vec![(column, coefficient)], row_a, row_b, r);
            if let Some(scalar) = push(
                config.mode,
                row,
                &mut full,
                &mut core,
                &mut pending,
                factor_columns,
                &mut matrix,
            ) {
                recovered = Some(scalar);
                break;
            }
            continue;
        }

        targets.clear();
        targets.resize(factor_columns, point);
        negatives.clear();
        negatives.extend(pool.factor.iter().map(|column| curve.neg(column.plus)));
        residuals.clear();
        residuals.resize(factor_columns, PrimePoint::INFINITY);
        curve.add_pairwise(&mut ops, &targets, &negatives, &mut residuals, &mut scratch);
        batch_subtractions += 1;

        for (column, residual) in residuals.iter().copied().enumerate() {
            if residual.infinity {
                continue;
            }

            match pool.match_point(residual) {
                Some((PoolTag::Factor(other), positive)) => {
                    full_relations += 1;
                    let coefficient = if positive { 1 } else { neg_mod(1, r) };
                    let row = Row::from_unsorted(
                        vec![(column, 1), (other, coefficient)],
                        row_a,
                        row_b,
                        r,
                    );
                    if let Some(scalar) = push(
                        config.mode,
                        row,
                        &mut full,
                        &mut core,
                        &mut pending,
                        factor_columns,
                        &mut matrix,
                    ) {
                        recovered = Some(scalar);
                        break;
                    }
                }
                Some((PoolTag::Large(large_prime), positive))
                    if config.mode == UnifiedMode::TwoCoreLp1 =>
                {
                    let partial = Partial {
                        row: Row::from_unsorted(vec![(column, 1)], row_a, row_b, r),
                        positive,
                    };
                    if let Some(row) = lp1.insert_or_merge(large_prime, partial, &mut matrix) {
                        full_relations += 1;
                        if let Some(scalar) = push(
                            config.mode,
                            row,
                            &mut full,
                            &mut core,
                            &mut pending,
                            factor_columns,
                            &mut matrix,
                        ) {
                            recovered = Some(scalar);
                            break;
                        }
                    }
                }
                _ => {}
            }
        }
        if recovered.is_some() {
            break;
        }
    }

    if recovered.is_none() {
        match config.mode {
            UnifiedMode::FullRank => {
                recovered = pending;
            }
            UnifiedMode::TwoCoreLp1 => {
                recovered = core.flush(&mut matrix);
            }
        }
    }

    if let Some(scalar) = recovered {
        verified = curve.mul(&mut ops, generator, scalar) == target;
        if !verified {
            recovered = None;
        }
    }

    let matrix_rank = match config.mode {
        UnifiedMode::FullRank => full.rank(),
        UnifiedMode::TwoCoreLp1 => core.rank(),
    };
    UnifiedReport {
        mode: config.mode.name(),
        recovered,
        verified,
        factor_base_columns: factor_columns,
        large_prime_columns: pool.large_len(),
        trials,
        full_relations,
        lp1_partials: lp1.partials,
        lp1_merged: lp1.merges,
        matrix_rank,
        group_ops: ops,
        batch_subtractions,
        sqrt_attempts: pool_counters.sqrt_attempts,
        legendre_tests: pool_counters.legendre_tests,
        matrix_muls: matrix.muls,
        matrix_inversions: matrix.inversions,
        wall_seconds: started.elapsed().as_secs_f64(),
    }
}

fn push(
    mode: UnifiedMode,
    row: Row,
    full: &mut Echelon,
    core: &mut TwoCore,
    pending: &mut Option<u64>,
    factor_base_columns: usize,
    counters: &mut MatrixCounters,
) -> Option<u64> {
    match mode {
        UnifiedMode::FullRank => {
            if let Some(scalar) = full.insert(row, counters) {
                *pending = Some(scalar);
            }
            (full.rank() >= factor_base_columns)
                .then_some(*pending)
                .flatten()
        }
        UnifiedMode::TwoCoreLp1 => core.push(row, counters),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A frozen 16-bit ordinary prime-order control curve.
    fn toy() -> (PrimeCurve, PrimePoint, PrimePoint, u64) {
        let curve = PrimeCurve::new(65_521, 20_446, 61_489).expect("valid control curve");
        let generator = PrimePoint::affine(6_453, 14_770);
        let target = PrimePoint::affine(64_792, 58_448);
        (curve, generator, target, 65_173)
    }

    fn config(mode: UnifiedMode) -> UnifiedConfig {
        UnifiedConfig {
            mode,
            base_size: 40,
            large_prime_multiplier: 4,
            max_trials: 200_000,
            seed: 7,
            target_walk: false,
        }
    }

    #[test]
    fn the_large_prime_pool_starts_after_the_factor_base() {
        let (curve, _, _, _) = toy();
        let pool = Pool::build(&curve, 40, 160, &mut PoolCounters::default());
        assert_eq!(pool.factor_len(), 40);
        assert_eq!(pool.large_len(), 160);
        assert!(matches!(
            pool.match_point(pool.factor[0].plus),
            Some((PoolTag::Factor(0), true))
        ));
        assert!(matches!(
            pool.match_point(pool.large[0].plus),
            Some((PoolTag::Large(0), true))
        ));
        assert!(pool
            .factor
            .iter()
            .all(|column| !pool.by_x.contains_key(&column.plus.x)
                || matches!(pool.by_x[&column.plus.x], PoolTag::Factor(_))));
        assert!(pool
            .large
            .iter()
            .all(|column| matches!(pool.by_x[&column.plus.x], PoolTag::Large(_))));
    }

    #[test]
    fn both_paths_recover_the_same_control_scalar() {
        let (curve, generator, target, order) = toy();
        let baseline = solve_prime_unified(
            &curve,
            generator,
            target,
            order,
            &config(UnifiedMode::FullRank),
        );
        let composed = solve_prime_unified(
            &curve,
            generator,
            target,
            order,
            &config(UnifiedMode::TwoCoreLp1),
        );
        assert!(baseline.verified, "baseline failed: {}", baseline.summary());
        assert!(composed.verified, "composed failed: {}", composed.summary());
        assert_eq!(baseline.recovered, composed.recovered);
        assert!(
            composed.lp1_partials > 0,
            "composed arm saw no large-prime partials"
        );
    }

    #[test]
    fn the_unified_path_tracks_the_control_at_twenty_bits() {
        let curve = PrimeCurve::new(1_048_573, 301_423, 558_315).expect("valid control curve");
        let generator = PrimePoint::affine(881_332, 713_187);
        let target = PrimePoint::affine(135_457, 15_452);
        let order = 1_049_941;
        let baseline = solve_prime_unified(
            &curve,
            generator,
            target,
            order,
            &UnifiedConfig {
                base_size: 102,
                max_trials: 500_000,
                seed: 11,
                ..config(UnifiedMode::FullRank)
            },
        );
        let composed = solve_prime_unified(
            &curve,
            generator,
            target,
            order,
            &UnifiedConfig {
                base_size: 102,
                max_trials: 500_000,
                seed: 11,
                ..config(UnifiedMode::TwoCoreLp1)
            },
        );
        assert!(
            baseline.verified,
            "20-bit baseline failed: {}",
            baseline.summary()
        );
        assert!(
            composed.verified,
            "20-bit composed failed: {}",
            composed.summary()
        );
        assert_eq!(baseline.recovered, composed.recovered);
    }

    #[test]
    fn target_walk_control_recovers() {
        let (curve, generator, target, order) = toy();
        let report = solve_prime_unified(
            &curve,
            generator,
            target,
            order,
            &UnifiedConfig {
                target_walk: true,
                ..config(UnifiedMode::TwoCoreLp1)
            },
        );
        assert!(report.verified, "{}", report.summary());
    }

    #[test]
    fn a_bounded_run_claims_nothing_without_a_verified_scalar() {
        let (curve, generator, _target, order) = toy();
        let wrong = curve.add(&mut GroupOps::default(), generator, generator);
        let report = solve_prime_unified(
            &curve,
            generator,
            wrong,
            order,
            &UnifiedConfig {
                max_trials: 128,
                ..config(UnifiedMode::TwoCoreLp1)
            },
        );
        if let Some(scalar) = report.recovered {
            assert_eq!(
                curve.mul(&mut GroupOps::default(), generator, scalar),
                wrong
            );
        }
        assert!(report.recovered.is_none());
    }
}
