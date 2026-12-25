//! Search-side optimization for `m = 5` wide prime-field ECDLP index calculus
//! (`|B| = max(4, round(p^{1/5}))`, `(3, 2)` MITM split).
//!
//! Compares three `m = 5` arms using the exact same factor base, Montgomery-batched
//! `3`-sum/`2`-sum table build, blind target streams, clean trial-granularity timers,
//! and sparse echelon linear algebra:
//! 1. `m5_baseline_radix`: PR #3369 best arm (256-bucket 2-pass radix linear-scan
//!    lookup, query chunk size 64, break-on-first-hit, `rank >= fb_b` guard).
//! 2. `m5_fused_oa_batch`: packed single-array `u64` flat open-addressed linear-probing
//!    hash table (`(key_x << 32) | entry_idx`, zero-alloc during search) + larger
//!    Montgomery-batched query addition (`chunk_size = 256`) + full-chunk multi-hit
//!    scanning + early stopping on `SparseEchelon::insert -> Some(x)`.
//! 3. `m5_fused_oa_batch_2core`: same as #2 plus a bounded streaming `1LP`/`2`-core
//!    miss-collision table on missing `dx = (R - u)_x` coordinates (yielding direct
//!    `4`-FB relations `R_1 - u_1 = ±(R_2 - u_2)`).

use std::collections::HashMap;
use std::mem::size_of;
use std::time::Instant;

use crate::ec::{
    batch_inv_fp, fp_mul_c, fp_sqr_c, mod_add, mod_inv, mod_mul, mod_neg, mod_sub, peak_rss_kb,
    Curve, OpCounters, Point, SplitMix64,
};

const RADIX_BUCKETS: usize = 256;
const BUILD_BATCH: usize = 128;
const BASELINE_CHUNK: usize = 64;
const FUSED_CHUNK: usize = 256;
const EMPTY_SLOT: u64 = u64::MAX;
const LP_TABLE_CAP: usize = 16_384; // power of 2, bounded streaming 1LP cache

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Relation {
    pub coeffs: Vec<(usize, u64)>,
    pub a: u64,
    pub b: u64,
}

impl Relation {
    pub fn from_signed_terms(terms: &[(usize, i64)], a: u64, b: u64, r: u64) -> Self {
        let mut coeffs: Vec<(usize, u64)> = Vec::with_capacity(terms.len());
        for &(idx, s) in terms {
            if s == 0 {
                continue;
            }
            let c = if s > 0 {
                (s as u64) % r
            } else {
                mod_neg(((-s) as u64) % r, r)
            };
            if c != 0 {
                coeffs.push((idx, c));
            }
        }
        coeffs.sort_unstable_by_key(|(idx, _)| *idx);
        let mut merged: Vec<(usize, u64)> = Vec::with_capacity(coeffs.len());
        for (idx, c) in coeffs {
            if let Some(last) = merged.last_mut() {
                if last.0 == idx {
                    last.1 = mod_add(last.1, c, r);
                    if last.1 == 0 {
                        merged.pop();
                    }
                    continue;
                }
            }
            merged.push((idx, c));
        }
        Self {
            coeffs: merged,
            a: a % r,
            b: b % r,
        }
    }

    pub fn combine(
        r1: &Relation,
        s1: u64,
        r2: &Relation,
        s2: u64,
        r: u64,
        counters: &mut OpCounters,
    ) -> Relation {
        let mut out = Vec::with_capacity(r1.coeffs.len() + r2.coeffs.len());
        let mut i = 0usize;
        let mut j = 0usize;
        while i < r1.coeffs.len() && j < r2.coeffs.len() {
            let (i1, c1) = r1.coeffs[i];
            let (i2, c2) = r2.coeffs[j];
            if i1 < i2 {
                counters.fr_mul += 1;
                let v = mod_mul(c1, s1, r);
                if v != 0 {
                    out.push((i1, v));
                }
                i += 1;
            } else if i2 < i1 {
                counters.fr_mul += 1;
                let v = mod_mul(c2, s2, r);
                if v != 0 {
                    out.push((i2, v));
                }
                j += 1;
            } else {
                counters.fr_mul += 2;
                let v = mod_add(mod_mul(c1, s1, r), mod_mul(c2, s2, r), r);
                if v != 0 {
                    out.push((i1, v));
                }
                i += 1;
                j += 1;
            }
        }
        while i < r1.coeffs.len() {
            let (i1, c1) = r1.coeffs[i];
            counters.fr_mul += 1;
            let v = mod_mul(c1, s1, r);
            if v != 0 {
                out.push((i1, v));
            }
            i += 1;
        }
        while j < r2.coeffs.len() {
            let (i2, c2) = r2.coeffs[j];
            counters.fr_mul += 1;
            let v = mod_mul(c2, s2, r);
            if v != 0 {
                out.push((i2, v));
            }
            j += 1;
        }
        counters.fr_mul += 4;
        let a = mod_add(mod_mul(r1.a, s1, r), mod_mul(r2.a, s2, r), r);
        let b = mod_add(mod_mul(r1.b, s1, r), mod_mul(r2.b, s2, r), r);
        Relation { coeffs: out, a, b }
    }

    pub fn try_extract_scalar(&self, r: u64, counters: &mut OpCounters) -> Option<u64> {
        if self.coeffs.is_empty() && self.b != 0 {
            counters.fr_inv += 1;
            counters.fr_mul += 1;
            let inv_b = mod_inv(self.b, r);
            Some(mod_mul(mod_neg(self.a, r), inv_b, r))
        } else {
            None
        }
    }
}

#[derive(Clone, Debug)]
struct SparseEchelon {
    r: u64,
    pivots: HashMap<usize, Relation>,
}

impl SparseEchelon {
    fn new(r: u64) -> Self {
        Self {
            r,
            pivots: HashMap::new(),
        }
    }

    fn insert(&mut self, mut row: Relation, counters: &mut OpCounters) -> Option<u64> {
        let r = self.r;
        loop {
            let Some(&(col, coeff)) = row.coeffs.first() else {
                return row.try_extract_scalar(r, counters);
            };
            if let Some(piv) = self.pivots.get(&col) {
                counters.fr_mul += 1;
                let neg_c = mod_neg(coeff, r);
                row = Relation::combine(&row, 1, piv, neg_c, r, counters);
                continue;
            }
            counters.fr_inv += 1;
            let inv_c = mod_inv(coeff, r);
            for (_, v) in &mut row.coeffs {
                counters.fr_mul += 1;
                *v = mod_mul(*v, inv_c, r);
            }
            counters.fr_mul += 2;
            row.a = mod_mul(row.a, inv_c, r);
            row.b = mod_mul(row.b, inv_c, r);
            self.pivots.insert(col, row);
            return None;
        }
    }

    #[inline]
    fn rank(&self) -> usize {
        self.pivots.len()
    }
}

/// Compact representation of a signed sum of up to 3 factor-base points.
#[derive(Clone, Copy, Debug)]
struct SumEntry {
    x: u32,
    y: u32,
    idx: [u16; 3],
    sgn: [i8; 3],
    len: u8,
}

#[derive(Clone, Copy, Debug)]
struct PendingAdd {
    x1: u64,
    y1: u64,
    x2: u64,
    y2: u64,
    idx: [u16; 3],
    sgn: [i8; 3],
    len: u8,
}

fn flush_pending_adds(
    curve: &Curve,
    batch: &mut Vec<PendingAdd>,
    dens: &mut Vec<u64>,
    prefix: &mut Vec<u64>,
    invs: &mut Vec<u64>,
    out: &mut Vec<SumEntry>,
    counters: &mut OpCounters,
) {
    let n = batch.len();
    if n == 0 {
        return;
    }
    let p = curve.p;
    dens.resize(n, 0);
    prefix.resize(n, 0);
    invs.resize(n, 0);
    for (i, item) in batch.iter().enumerate() {
        dens[i] = mod_sub(item.x2, item.x1, p);
    }
    batch_inv_fp(dens, prefix, invs, p, counters);
    for (i, item) in batch.iter().enumerate() {
        if dens[i] == 0 {
            let np = curve.add_counted(
                Point::Affine {
                    x: item.x1,
                    y: item.y1,
                },
                Point::Affine {
                    x: item.x2,
                    y: item.y2,
                },
                counters,
            );
            if let Point::Affine { x, y } = np {
                out.push(SumEntry {
                    x: x as u32,
                    y: y as u32,
                    idx: item.idx,
                    sgn: item.sgn,
                    len: item.len,
                });
            }
        } else {
            let lam = fp_mul_c(mod_sub(item.y2, item.y1, p), invs[i], p, counters);
            let x3 = mod_sub(mod_sub(fp_sqr_c(lam, p, counters), item.x1, p), item.x2, p);
            let y3 = mod_sub(
                fp_mul_c(lam, mod_sub(item.x1, x3, p), p, counters),
                item.y1,
                p,
            );
            out.push(SumEntry {
                x: x3 as u32,
                y: y3 as u32,
                idx: item.idx,
                sgn: item.sgn,
                len: item.len,
            });
        }
    }
    batch.clear();
}

fn build_ksum_list_batched(
    curve: &Curve,
    fb: &[(u64, u64)],
    k: usize,
    counters: &mut OpCounters,
) -> Vec<SumEntry> {
    let b = fb.len();
    let p = curve.p;
    let mut pairs = Vec::with_capacity(b * b);
    let mut batch: Vec<PendingAdd> = Vec::with_capacity(BUILD_BATCH);
    let mut dens = Vec::with_capacity(BUILD_BATCH);
    let mut prefix = Vec::with_capacity(BUILD_BATCH);
    let mut invs = Vec::with_capacity(BUILD_BATCH);

    for (i, &(x_i, y_i)) in fb.iter().enumerate() {
        for (j, &(x_j, y_j)) in fb.iter().enumerate().skip(i) {
            batch.push(PendingAdd {
                x1: x_i,
                y1: y_i,
                x2: x_j,
                y2: y_j,
                idx: [i as u16, j as u16, 0],
                sgn: [1, 1, 0],
                len: 2,
            });
            if batch.len() >= BUILD_BATCH {
                flush_pending_adds(
                    curve,
                    &mut batch,
                    &mut dens,
                    &mut prefix,
                    &mut invs,
                    &mut pairs,
                    counters,
                );
            }
            if j > i {
                batch.push(PendingAdd {
                    x1: x_i,
                    y1: y_i,
                    x2: x_j,
                    y2: mod_neg(y_j, p),
                    idx: [i as u16, j as u16, 0],
                    sgn: [1, -1, 0],
                    len: 2,
                });
                if batch.len() >= BUILD_BATCH {
                    flush_pending_adds(
                        curve,
                        &mut batch,
                        &mut dens,
                        &mut prefix,
                        &mut invs,
                        &mut pairs,
                        counters,
                    );
                }
            }
        }
    }
    flush_pending_adds(
        curve,
        &mut batch,
        &mut dens,
        &mut prefix,
        &mut invs,
        &mut pairs,
        counters,
    );

    if k == 2 {
        return pairs;
    }

    assert!(k == 3, "unsupported k-sum arity: {k}");
    let mut triples = Vec::with_capacity(pairs.len() * (b / 2).max(4));
    for pe in &pairs {
        let j = pe.idx[1] as usize;
        let x1 = pe.x as u64;
        let y1 = pe.y as u64;
        for (kk, &(x_k, y_k)) in fb.iter().enumerate().skip(j) {
            batch.push(PendingAdd {
                x1,
                y1,
                x2: x_k,
                y2: y_k,
                idx: [pe.idx[0], pe.idx[1], kk as u16],
                sgn: [pe.sgn[0], pe.sgn[1], 1],
                len: 3,
            });
            if batch.len() >= BUILD_BATCH {
                flush_pending_adds(
                    curve,
                    &mut batch,
                    &mut dens,
                    &mut prefix,
                    &mut invs,
                    &mut triples,
                    counters,
                );
            }
            if kk > j {
                batch.push(PendingAdd {
                    x1,
                    y1,
                    x2: x_k,
                    y2: mod_neg(y_k, p),
                    idx: [pe.idx[0], pe.idx[1], kk as u16],
                    sgn: [pe.sgn[0], pe.sgn[1], -1],
                    len: 3,
                });
                if batch.len() >= BUILD_BATCH {
                    flush_pending_adds(
                        curve,
                        &mut batch,
                        &mut dens,
                        &mut prefix,
                        &mut invs,
                        &mut triples,
                        counters,
                    );
                }
            }
        }
    }
    flush_pending_adds(
        curve,
        &mut batch,
        &mut dens,
        &mut prefix,
        &mut invs,
        &mut triples,
        counters,
    );
    triples
}

#[inline]
fn fib_mix(x: u64) -> u64 {
    x.wrapping_mul(0x9E37_79B9_7F4A_7C15)
}

#[inline]
fn radix_bucket(x: u64) -> usize {
    (fib_mix(x) >> 56) as usize
}

enum LeftLookup {
    RadixTwoPass {
        offsets: Box<[usize; RADIX_BUCKETS + 1]>,
        items: Vec<(u32, u32)>,
        entries: Vec<SumEntry>,
        unique_len: usize,
    },
    /// Packed single-array power-of-2 flat open-addressed linear-probing hash table.
    /// Each occupied slot stores `(key_x << 32) | entry_idx`, so a single cache-line
    /// fetch yields both key and index.
    PackedOaHash {
        slots: Vec<u64>,
        mask: usize,
        entries: Vec<SumEntry>,
        unique_len: usize,
    },
}

impl LeftLookup {
    fn build_radix_two_pass(raw: Vec<SumEntry>, counters: &mut OpCounters) -> Self {
        let mut counts = [0usize; RADIX_BUCKETS];
        for e in &raw {
            counters.table_ops += 1;
            counts[radix_bucket(e.x as u64)] += 1;
        }
        let mut offsets = [0usize; RADIX_BUCKETS + 1];
        for b in 0..RADIX_BUCKETS {
            offsets[b + 1] = offsets[b] + counts[b];
        }
        let mut write_pos = offsets;
        let mut items = vec![(0u32, 0u32); raw.len()];
        for (i, e) in raw.iter().enumerate() {
            let b = radix_bucket(e.x as u64);
            let pos = write_pos[b];
            items[pos] = (e.x, i as u32);
            write_pos[b] = pos + 1;
        }
        Self::RadixTwoPass {
            offsets: Box::new(offsets),
            items,
            unique_len: raw.len(),
            entries: raw,
        }
    }

    fn build_packed_oa_hash(raw: Vec<SumEntry>, counters: &mut OpCounters) -> Self {
        let cap = (raw.len().saturating_mul(2)).next_power_of_two().max(16);
        let mask = cap - 1;
        let mut slots = vec![EMPTY_SLOT; cap];
        let mut unique_len = 0usize;
        for (i, e) in raw.iter().enumerate() {
            counters.table_ops += 1;
            let key = e.x as u64;
            let mut slot = ((fib_mix(key) >> 32) as usize) & mask;
            loop {
                let s = slots[slot];
                if s == EMPTY_SLOT {
                    slots[slot] = (key << 32) | (i as u64);
                    unique_len += 1;
                    break;
                }
                if (s >> 32) == key {
                    break;
                }
                slot = (slot + 1) & mask;
            }
        }
        Self::PackedOaHash {
            slots,
            mask,
            entries: raw,
            unique_len,
        }
    }

    #[inline]
    fn get(&self, dx: u64, counters: &mut OpCounters) -> Option<&SumEntry> {
        counters.table_ops += 1;
        match self {
            LeftLookup::RadixTwoPass {
                offsets,
                items,
                entries,
                ..
            } => {
                let b = radix_bucket(dx);
                let target = dx as u32;
                let slice = &items[offsets[b]..offsets[b + 1]];
                for &(k, idx) in slice {
                    if k == target {
                        return Some(&entries[idx as usize]);
                    }
                }
                None
            }
            LeftLookup::PackedOaHash {
                slots,
                mask,
                entries,
                ..
            } => {
                let mut slot = ((fib_mix(dx) >> 32) as usize) & *mask;
                loop {
                    let s = slots[slot];
                    if s == EMPTY_SLOT {
                        return None;
                    }
                    if (s >> 32) == dx {
                        let idx = (s & 0xFFFF_FFFF) as usize;
                        return Some(&entries[idx]);
                    }
                    slot = (slot + 1) & *mask;
                }
            }
        }
    }

    fn len(&self) -> usize {
        match self {
            LeftLookup::RadixTwoPass { unique_len, .. } => *unique_len,
            LeftLookup::PackedOaHash { unique_len, .. } => *unique_len,
        }
    }

    fn bytes_est(&self) -> usize {
        match self {
            LeftLookup::RadixTwoPass {
                offsets,
                items,
                entries,
                ..
            } => {
                offsets.len() * size_of::<usize>()
                    + items.capacity() * size_of::<(u32, u32)>()
                    + entries.capacity() * size_of::<SumEntry>()
            }
            LeftLookup::PackedOaHash { slots, entries, .. } => {
                slots.capacity() * size_of::<u64>() + entries.capacity() * size_of::<SumEntry>()
            }
        }
    }
}

/// Bounded flat open-addressed 1-large-prime / 2-core miss-collision cache.
/// Stores `(dx, dy, u_idx, a, b)` for misses; if a subsequent trial hits the same `dx`,
/// `R_1 - u_1 = ±(R_2 - u_2)` yields a direct 4-FB relation without needing a left-table hit.
#[derive(Clone, Copy, Debug)]
struct LpEntry {
    dx: u32,
    dy: u32,
    u_idx: u32,
    a: u64,
    b: u64,
}

struct LpCache {
    entries: Vec<LpEntry>,
    mask: usize,
    used: usize,
}

impl LpCache {
    fn new(cap_pow2: usize) -> Self {
        debug_assert!(cap_pow2.is_power_of_two());
        Self {
            entries: vec![
                LpEntry {
                    dx: u32::MAX,
                    dy: 0,
                    u_idx: 0,
                    a: 0,
                    b: 0,
                };
                cap_pow2
            ],
            mask: cap_pow2 - 1,
            used: 0,
        }
    }

    #[inline]
    fn bytes_est(&self) -> usize {
        self.entries.capacity() * size_of::<LpEntry>()
    }

    #[inline]
    fn probe_or_insert(
        &mut self,
        dx: u32,
        dy: u32,
        u_idx: u32,
        a: u64,
        b: u64,
        counters: &mut OpCounters,
    ) -> Option<LpEntry> {
        counters.table_ops += 1;
        let slot = ((fib_mix(dx as u64) >> 32) as usize) & self.mask;
        let cur = self.entries[slot];
        if cur.dx == dx {
            return Some(cur);
        }
        // Direct-mapped bounded cache (zero linear-probe tail overhead)
        if cur.dx == u32::MAX {
            self.used += 1;
        }
        self.entries[slot] = LpEntry { dx, dy, u_idx, a, b };
        None
    }
}

#[inline]
fn push_entry_terms(entry: &SumEntry, sign: i64, out: &mut Vec<(usize, i64)>) {
    for t in 0..(entry.len as usize) {
        out.push((entry.idx[t] as usize, sign * (entry.sgn[t] as i64)));
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SearchArm {
    BaselineRadix,
    FusedOaBatch,
    FusedOaBatch2Core,
}

impl SearchArm {
    pub const fn name(self) -> &'static str {
        match self {
            SearchArm::BaselineRadix => "m5_baseline_radix",
            SearchArm::FusedOaBatch => "m5_fused_oa_batch",
            SearchArm::FusedOaBatch2Core => "m5_fused_oa_batch_2core",
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct IcOutcome {
    pub recovered_x: Option<u64>,
    pub trials: u64,
    pub full_relations: u64,
    pub lp_collisions: u64,
    pub table_left_entries: usize,
    pub table_right_entries: usize,
    pub table_bytes_est: usize,
    pub peak_rss_kb: u64,
    pub tb_counters: OpCounters,
    pub sr_counters: OpCounters,
    pub la_counters: OpCounters,
    pub tb_wall_ns: u64,
    pub sr_wall_ns: u64,
    pub la_wall_ns: u64,
}

pub fn fb_size_for_m5_wide(p: u64) -> usize {
    let b = (p as f64).powf(0.2).round() as usize;
    b.max(4)
}

pub fn solve_m5_ic(curve: &Curve, q: Point, seed: u64, arm: SearchArm) -> IcOutcome {
    let p = curve.p;
    let r = curve.r;
    let fb_b = fb_size_for_m5_wide(p);
    let mut out = IcOutcome::default();

    let t_tb0 = Instant::now();
    let fb = curve.canonical_points(fb_b);
    let left_raw = build_ksum_list_batched(curve, &fb, 3, &mut out.tb_counters);
    let right_list = build_ksum_list_batched(curve, &fb, 2, &mut out.tb_counters);

    let left_table = match arm {
        SearchArm::BaselineRadix => LeftLookup::build_radix_two_pass(left_raw, &mut out.tb_counters),
        SearchArm::FusedOaBatch | SearchArm::FusedOaBatch2Core => {
            LeftLookup::build_packed_oa_hash(left_raw, &mut out.tb_counters)
        }
    };

    let mut lp_cache = if arm == SearchArm::FusedOaBatch2Core {
        Some(LpCache::new(LP_TABLE_CAP))
    } else {
        None
    };

    out.table_left_entries = left_table.len();
    out.table_right_entries = right_list.len();
    out.table_bytes_est = left_table.bytes_est()
        + right_list.capacity() * size_of::<SumEntry>()
        + lp_cache.as_ref().map_or(0, LpCache::bytes_est);
    out.tb_wall_ns = t_tb0.elapsed().as_nanos() as u64;

    let mut plain_echelon = SparseEchelon::new(r);
    let mut rng = SplitMix64::new(seed);

    let is_baseline = arm == SearchArm::BaselineRadix;
    let chunk_size = if is_baseline {
        BASELINE_CHUNK
    } else {
        FUSED_CHUNK
    };
    let mut dens = vec![0u64; chunk_size];
    let mut prefix = vec![0u64; chunk_size];
    let mut invs = vec![0u64; chunk_size];
    let mut terms_buf: Vec<(usize, i64)> = Vec::with_capacity(8);

    let max_trials = 250_000u64;
    for _ in 0..max_trials {
        let t_sr0 = Instant::now();
        let a = rng.next_range(r - 1) + 1;
        let b_sc = rng.next_range(r - 1) + 1;
        let r_pt = curve.add_counted(
            curve.scalar_mul_counted(a, curve.g, &mut out.sr_counters),
            curve.scalar_mul_counted(b_sc, q, &mut out.sr_counters),
            &mut out.sr_counters,
        );
        out.trials += 1;
        let Point::Affine { x: rx, y: ry } = r_pt else {
            out.sr_wall_ns += t_sr0.elapsed().as_nanos() as u64;
            continue;
        };

        let mut start = 0usize;
        let mut stop_trial = false;
        let mut sr_accum_start = t_sr0;

        while start < right_list.len() && !stop_trial {
            let end = (start + chunk_size).min(right_list.len());
            let len = end - start;
            for idx in 0..len {
                dens[idx] = mod_sub(right_list[start + idx].x as u64, rx, p);
            }
            batch_inv_fp(
                &dens[..len],
                &mut prefix[..len],
                &mut invs[..len],
                p,
                &mut out.sr_counters,
            );

            for idx in 0..len {
                let u_idx = start + idx;
                let u = &right_list[u_idx];
                let ux = u.x as u64;
                let uy = u.y as u64;

                if dens[idx] == 0 {
                    terms_buf.clear();
                    if uy == ry {
                        push_entry_terms(u, -1, &mut terms_buf);
                    } else {
                        push_entry_terms(u, 1, &mut terms_buf);
                    }
                    let rel = Relation::from_signed_terms(&terms_buf, a, b_sc, r);
                    out.full_relations += 1;
                    out.sr_wall_ns += sr_accum_start.elapsed().as_nanos() as u64;

                    let t_la = Instant::now();
                    let solved = plain_echelon.insert(rel, &mut out.la_counters);
                    let done = if is_baseline {
                        if plain_echelon.rank() >= fb_b {
                            solved
                        } else {
                            None
                        }
                    } else {
                        solved
                    };
                    out.la_wall_ns += t_la.elapsed().as_nanos() as u64;
                    if let Some(x) = done {
                        out.recovered_x = Some(x);
                        out.peak_rss_kb = peak_rss_kb();
                        return out;
                    }
                    sr_accum_start = Instant::now();
                    if is_baseline {
                        stop_trial = true;
                        break;
                    }
                    continue;
                }

                let neg_uy = mod_neg(uy, p);
                let lam = fp_mul_c(
                    mod_sub(neg_uy, ry, p),
                    invs[idx],
                    p,
                    &mut out.sr_counters,
                );
                let dx = mod_sub(
                    mod_sub(fp_sqr_c(lam, p, &mut out.sr_counters), rx, p),
                    ux,
                    p,
                );

                if let Some(l_entry) = left_table.get(dx, &mut out.sr_counters) {
                    let dy = mod_sub(
                        fp_mul_c(lam, mod_sub(rx, dx, p), p, &mut out.sr_counters),
                        ry,
                        p,
                    );
                    let l_sign = if dy == (l_entry.y as u64) { -1 } else { 1 };
                    terms_buf.clear();
                    push_entry_terms(u, -1, &mut terms_buf);
                    push_entry_terms(l_entry, l_sign, &mut terms_buf);
                    let rel = Relation::from_signed_terms(&terms_buf, a, b_sc, r);
                    out.full_relations += 1;
                    out.sr_wall_ns += sr_accum_start.elapsed().as_nanos() as u64;

                    let t_la = Instant::now();
                    let solved = plain_echelon.insert(rel, &mut out.la_counters);
                    let done = if is_baseline {
                        if plain_echelon.rank() >= fb_b {
                            solved
                        } else {
                            None
                        }
                    } else {
                        solved
                    };
                    out.la_wall_ns += t_la.elapsed().as_nanos() as u64;
                    if let Some(x) = done {
                        out.recovered_x = Some(x);
                        out.peak_rss_kb = peak_rss_kb();
                        return out;
                    }
                    sr_accum_start = Instant::now();
                    if is_baseline {
                        stop_trial = true;
                        break;
                    }
                } else if let Some(ref mut lp) = lp_cache {
                    let dy = mod_sub(
                        fp_mul_c(lam, mod_sub(rx, dx, p), p, &mut out.sr_counters),
                        ry,
                        p,
                    );
                    if let Some(prev) = lp.probe_or_insert(
                        dx as u32,
                        dy as u32,
                        u_idx as u32,
                        a,
                        b_sc,
                        &mut out.sr_counters,
                    ) {
                        let (rel_a, rel_b, s_prev) = if prev.dy as u64 == dy {
                            // R1 - u1 = R2 - u2 => (a1 - a2)G + (b1 - b2)Q + u2 - u1 = O
                            (mod_sub(a, prev.a, r), mod_sub(b_sc, prev.b, r), 1i64)
                        } else {
                            // R1 - u1 = -(R2 - u2) => (a1 + a2)G + (b1 + b2)Q - u1 - u2 = O
                            (mod_add(a, prev.a, r), mod_add(b_sc, prev.b, r), -1i64)
                        };
                        if rel_a != 0 || rel_b != 0 {
                            terms_buf.clear();
                            push_entry_terms(u, -1, &mut terms_buf);
                            push_entry_terms(&right_list[prev.u_idx as usize], s_prev, &mut terms_buf);
                            let rel = Relation::from_signed_terms(&terms_buf, rel_a, rel_b, r);
                            out.lp_collisions += 1;
                            out.sr_wall_ns += sr_accum_start.elapsed().as_nanos() as u64;

                            let t_la = Instant::now();
                            let solved = plain_echelon.insert(rel, &mut out.la_counters);
                            out.la_wall_ns += t_la.elapsed().as_nanos() as u64;
                            if let Some(x) = solved {
                                out.recovered_x = Some(x);
                                out.peak_rss_kb = peak_rss_kb();
                                return out;
                            }
                            sr_accum_start = Instant::now();
                        }
                    }
                }
            }
            start = end;
        }
        out.sr_wall_ns += sr_accum_start.elapsed().as_nanos() as u64;
    }
    out.peak_rss_kb = peak_rss_kb();
    out
}
