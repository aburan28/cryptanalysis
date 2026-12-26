//! Clean uniform engineered prime-field ECDLP index-calculus stack
//! (PR #3369 / #3371 / #3380 winning stack: Montgomery-batched k-sum build + packed flat
//! open-addressed linear-probing hash table + Montgomery-batched query EC addition,
//! ZERO miss-collision / 1LP / 2-core birthday cache) for asymmetric splits:
//! - `m5_asym_3_2`: `|B| = max(4, round(p^{1/5}))`, `(3, 2)` MITM split (reference).
//! - `m6_asym_4_2`: `|B| = max(4, round(p^{1/6}))`, `(4, 2)` asymmetric MITM split.
//! - `m7_asym_5_2`: `|B| = max(4, round(p^{1/7}))`, `(5, 2)` asymmetric MITM split.

use std::collections::HashMap;
use std::mem::size_of;
use std::time::Instant;

use crate::ec::{
    batch_inv_fp, fp_mul_c, fp_sqr_c, mod_add, mod_inv, mod_mul, mod_neg, mod_sub, peak_rss_kb,
    Curve, OpCounters, Point, SplitMix64,
};

const BUILD_BATCH: usize = 128;
const FUSED_CHUNK: usize = 256;
const EMPTY_SLOT: u64 = u64::MAX;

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
}

/// Compact representation of a signed sum of up to 4 factor-base points.
#[derive(Clone, Copy, Debug)]
struct SumEntry {
    x: u32,
    y: u32,
    idx: [u16; 5],
    sgn: [i8; 5],
    len: u8,
}

#[derive(Clone, Copy, Debug)]
struct PendingAdd {
    x1: u64,
    y1: u64,
    x2: u64,
    y2: u64,
    idx: [u16; 5],
    sgn: [i8; 5],
    len: u8,
}

struct BatchScratch {
    batch: Vec<PendingAdd>,
    dens: Vec<u64>,
    prefix: Vec<u64>,
    invs: Vec<u64>,
}

impl BatchScratch {
    fn new(cap: usize) -> Self {
        Self {
            batch: Vec::with_capacity(cap),
            dens: Vec::with_capacity(cap),
            prefix: Vec::with_capacity(cap),
            invs: Vec::with_capacity(cap),
        }
    }

    fn flush(&mut self, curve: &Curve, out: &mut Vec<SumEntry>, counters: &mut OpCounters) {
        let n = self.batch.len();
        if n == 0 {
            return;
        }
        let p = curve.p;
        self.dens.resize(n, 0);
        self.prefix.resize(n, 0);
        self.invs.resize(n, 0);
        for (i, item) in self.batch.iter().enumerate() {
            self.dens[i] = mod_sub(item.x2, item.x1, p);
        }
        batch_inv_fp(&self.dens, &mut self.prefix, &mut self.invs, p, counters);
        for (i, item) in self.batch.iter().enumerate() {
            if self.dens[i] == 0 {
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
                let lam = fp_mul_c(mod_sub(item.y2, item.y1, p), self.invs[i], p, counters);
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
        self.batch.clear();
    }
}

fn extend_ksum_level(
    curve: &Curve,
    prev: &[SumEntry],
    fb: &[(u64, u64)],
    prev_len: usize,
    scratch: &mut BatchScratch,
    counters: &mut OpCounters,
) -> Vec<SumEntry> {
    let p = curve.p;
    let b = fb.len();
    let mut next = Vec::with_capacity(prev.len().saturating_mul((b / 2).max(4)));
    let next_len = (prev_len + 1) as u8;

    for pe in prev {
        let last_idx = pe.idx[prev_len - 1] as usize;
        let last_sgn = pe.sgn[prev_len - 1];
        let x1 = pe.x as u64;
        let y1 = pe.y as u64;
        for (kk, &(x_k, y_k)) in fb.iter().enumerate().skip(last_idx) {
            let mut idx_arr = pe.idx;
            idx_arr[prev_len] = kk as u16;
            if kk == last_idx {
                let mut sgn_arr = pe.sgn;
                sgn_arr[prev_len] = last_sgn;
                scratch.batch.push(PendingAdd {
                    x1,
                    y1,
                    x2: x_k,
                    y2: if last_sgn > 0 { y_k } else { mod_neg(y_k, p) },
                    idx: idx_arr,
                    sgn: sgn_arr,
                    len: next_len,
                });
                if scratch.batch.len() >= BUILD_BATCH {
                    scratch.flush(curve, &mut next, counters);
                }
            } else {
                let mut sgn_pos = pe.sgn;
                sgn_pos[prev_len] = 1;
                scratch.batch.push(PendingAdd {
                    x1,
                    y1,
                    x2: x_k,
                    y2: y_k,
                    idx: idx_arr,
                    sgn: sgn_pos,
                    len: next_len,
                });
                if scratch.batch.len() >= BUILD_BATCH {
                    scratch.flush(curve, &mut next, counters);
                }

                let mut sgn_neg = pe.sgn;
                sgn_neg[prev_len] = -1;
                scratch.batch.push(PendingAdd {
                    x1,
                    y1,
                    x2: x_k,
                    y2: mod_neg(y_k, p),
                    idx: idx_arr,
                    sgn: sgn_neg,
                    len: next_len,
                });
                if scratch.batch.len() >= BUILD_BATCH {
                    scratch.flush(curve, &mut next, counters);
                }
            }
        }
    }
    scratch.flush(curve, &mut next, counters);
    next
}

fn build_ksum_list_batched(
    curve: &Curve,
    fb: &[(u64, u64)],
    k: usize,
    counters: &mut OpCounters,
) -> Vec<SumEntry> {
    assert!((2..=5).contains(&k), "unsupported k-sum arity: {k}");
    let b = fb.len();
    let p = curve.p;
    let mut pairs = Vec::with_capacity(b * b);
    let mut scratch = BatchScratch::new(BUILD_BATCH);

    for (i, &(x_i, y_i)) in fb.iter().enumerate() {
        for (j, &(x_j, y_j)) in fb.iter().enumerate().skip(i) {
            scratch.batch.push(PendingAdd {
                x1: x_i,
                y1: y_i,
                x2: x_j,
                y2: y_j,
                idx: [i as u16, j as u16, 0, 0, 0],
                sgn: [1, 1, 0, 0, 0],
                len: 2,
            });
            if scratch.batch.len() >= BUILD_BATCH {
                scratch.flush(curve, &mut pairs, counters);
            }
            if j > i {
                scratch.batch.push(PendingAdd {
                    x1: x_i,
                    y1: y_i,
                    x2: x_j,
                    y2: mod_neg(y_j, p),
                    idx: [i as u16, j as u16, 0, 0, 0],
                    sgn: [1, -1, 0, 0, 0],
                    len: 2,
                });
                if scratch.batch.len() >= BUILD_BATCH {
                    scratch.flush(curve, &mut pairs, counters);
                }
            }
        }
    }
    scratch.flush(curve, &mut pairs, counters);

    if k == 2 {
        return pairs;
    }

    let triples = extend_ksum_level(curve, &pairs, fb, 2, &mut scratch, counters);
    if k == 3 {
        return triples;
    }

    let quads = extend_ksum_level(curve, &triples, fb, 3, &mut scratch, counters);
    if k == 4 {
        return quads;
    }

    extend_ksum_level(curve, &quads, fb, 4, &mut scratch, counters)
}

#[inline]
fn fib_mix(x: u64) -> u64 {
    x.wrapping_mul(0x9E37_79B9_7F4A_7C15)
}

/// Packed single-array power-of-2 flat open-addressed linear-probing hash table.
/// Each occupied slot stores `(key_x << 32) | entry_idx`.
struct PackedOaHash {
    slots: Vec<u64>,
    mask: usize,
    entries: Vec<SumEntry>,
    unique_len: usize,
}

impl PackedOaHash {
    fn build(raw: Vec<SumEntry>, counters: &mut OpCounters) -> Self {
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
        Self {
            slots,
            mask,
            entries: raw,
            unique_len,
        }
    }

    #[inline]
    fn get(&self, dx: u64, counters: &mut OpCounters) -> Option<&SumEntry> {
        counters.table_ops += 1;
        let mut slot = ((fib_mix(dx) >> 32) as usize) & self.mask;
        loop {
            let s = self.slots[slot];
            if s == EMPTY_SLOT {
                return None;
            }
            if (s >> 32) == dx {
                let idx = (s & 0xFFFF_FFFF) as usize;
                return Some(&self.entries[idx]);
            }
            slot = (slot + 1) & self.mask;
        }
    }

    #[inline]
    fn len(&self) -> usize {
        self.unique_len
    }

    #[inline]
    fn bytes_est(&self) -> usize {
        self.slots.capacity() * size_of::<u64>() + self.entries.capacity() * size_of::<SumEntry>()
    }
}

#[inline]
fn push_entry_terms(entry: &SumEntry, sign: i64, out: &mut Vec<(usize, i64)>) {
    for t in 0..(entry.len as usize) {
        out.push((entry.idx[t] as usize, sign * (entry.sgn[t] as i64)));
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IcArm {
    M5Asym32,
    M6Asym42,
    M7Asym52,
}

impl IcArm {
    pub const fn name(self) -> &'static str {
        match self {
            IcArm::M5Asym32 => "m5_asym_3_2",
            IcArm::M6Asym42 => "m6_asym_4_2",
            IcArm::M7Asym52 => "m7_asym_5_2",
        }
    }

    pub const fn m(self) -> usize {
        match self {
            IcArm::M5Asym32 => 5,
            IcArm::M6Asym42 => 6,
            IcArm::M7Asym52 => 7,
        }
    }

    pub const fn left_k(self) -> usize {
        match self {
            IcArm::M5Asym32 => 3,
            IcArm::M6Asym42 => 4,
            IcArm::M7Asym52 => 5,
        }
    }

    pub const fn right_k(self) -> usize {
        match self {
            IcArm::M5Asym32 => 2,
            IcArm::M6Asym42 => 2,
            IcArm::M7Asym52 => 2,
        }
    }

    pub fn fb_size(self, p: u64) -> usize {
        let inv_m = 1.0 / (self.m() as f64);
        ((p as f64).powf(inv_m).round() as usize).max(4)
    }
}

#[derive(Clone, Debug, Default)]
pub struct IcOutcome {
    pub recovered_x: Option<u64>,
    pub trials: u64,
    pub full_relations: u64,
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

pub fn solve_m_ic(curve: &Curve, q: Point, seed: u64, arm: IcArm) -> IcOutcome {
    let p = curve.p;
    let r = curve.r;
    let fb_b = arm.fb_size(p);
    let mut out = IcOutcome::default();

    let t_tb0 = Instant::now();
    let fb = curve.canonical_points(fb_b);
    let left_raw = build_ksum_list_batched(curve, &fb, arm.left_k(), &mut out.tb_counters);
    let right_list = build_ksum_list_batched(curve, &fb, arm.right_k(), &mut out.tb_counters);
    let left_table = PackedOaHash::build(left_raw, &mut out.tb_counters);

    out.table_left_entries = left_table.len();
    out.table_right_entries = right_list.len();
    out.table_bytes_est = left_table.bytes_est() + right_list.capacity() * size_of::<SumEntry>();
    out.tb_wall_ns = t_tb0.elapsed().as_nanos() as u64;

    let mut plain_echelon = SparseEchelon::new(r);
    let mut rng = SplitMix64::new(seed);

    let mut dens = vec![0u64; FUSED_CHUNK];
    let mut prefix = vec![0u64; FUSED_CHUNK];
    let mut invs = vec![0u64; FUSED_CHUNK];
    let mut terms_buf: Vec<(usize, i64)> = Vec::with_capacity(10);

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
        let mut sr_accum_start = t_sr0;

        while start < right_list.len() {
            let end = (start + FUSED_CHUNK).min(right_list.len());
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
                let u = &right_list[start + idx];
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
                    out.la_wall_ns += t_la.elapsed().as_nanos() as u64;
                    if let Some(x) = solved {
                        out.recovered_x = Some(x);
                        out.peak_rss_kb = peak_rss_kb();
                        return out;
                    }
                    sr_accum_start = Instant::now();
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
                    out.la_wall_ns += t_la.elapsed().as_nanos() as u64;
                    if let Some(x) = solved {
                        out.recovered_x = Some(x);
                        out.peak_rss_kb = peak_rss_kb();
                        return out;
                    }
                    sr_accum_start = Instant::now();
                }
            }
            start = end;
        }
        out.sr_wall_ns += sr_accum_start.elapsed().as_nanos() as u64;
    }
    out.peak_rss_kb = peak_rss_kb();
    out
}
