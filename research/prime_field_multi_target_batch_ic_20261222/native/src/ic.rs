//! Pure `m = 5` wide Semaev MITM batch index calculus (`m5_pure_batch_ic`).
//!
//! ZERO miss-collision / 1LP / 2-core cache: exact `5`-FB and `dens == 0` table hits only.
//! - One-time setup (`setup = tb + fb_solve`):
//!   1. Build factor base `FB` of size `B = max(4, round(p^{1/5}))`.
//!   2. Build Montgomery-batched `3`-sum (`left_raw`) and `2`-sum (`right_list`) lists
//!      and packed single-array `u64` flat open-addressed hash table `LeftLookup`.
//!   3. Run pure `G`-only blind trials (`a * G`, `b = 0`) until `SparseEchelon` reaches
//!      full rank `B`, then back-substitute to recover `dlog_fb[0..B-1]`.
//! - Online per-target queries (`K` targets):
//!   For each blind target `Q_j`, run random `a * G + b * Q_j` trials probing `R - u`
//!   against `LeftLookup` (Montgomery-batched, `FUSED_CHUNK = 256`). The very first
//!   exact table hit immediately solves `x_j = -(a + fb_sum) * b^{-1} mod r`.

use std::collections::HashMap;
use std::mem::size_of;
use std::time::Instant;

use crate::ec::{
    batch_inv_fp, fp_mul_c, fp_sqr_c, mod_add, mod_inv, mod_mul, mod_neg, mod_sub, Curve,
    OpCounters, Point, SplitMix64,
};

const BUILD_BATCH: usize = 128;
const FUSED_CHUNK: usize = 256;
const EMPTY_SLOT: u64 = u64::MAX;

#[derive(Clone, Debug, PartialEq, Eq)]
struct Relation {
    coeffs: Vec<(usize, u64)>,
    a: u64,
}

impl Relation {
    fn from_signed_terms(terms: &[(usize, i64)], a: u64, r: u64) -> Self {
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
        }
    }

    fn combine(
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
        counters.fr_mul += 2;
        let a = mod_add(mod_mul(r1.a, s1, r), mod_mul(r2.a, s2, r), r);
        Relation { coeffs: out, a }
    }
}

/// Upper-triangular sparse echelon solver for factor-base discrete logs
/// `sum_i coeffs[i] * dlog_fb[i] + a == 0 (mod r)`.
#[derive(Clone, Debug)]
struct FbEchelon {
    r: u64,
    num_vars: usize,
    pivots: HashMap<usize, Relation>,
}

impl FbEchelon {
    fn new(r: u64, num_vars: usize) -> Self {
        Self {
            r,
            num_vars,
            pivots: HashMap::with_capacity(num_vars * 2),
        }
    }

    fn insert(&mut self, mut row: Relation, counters: &mut OpCounters) -> bool {
        let r = self.r;
        loop {
            let Some(&(col, coeff)) = row.coeffs.first() else {
                return false;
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
            counters.fr_mul += 1;
            row.a = mod_mul(row.a, inv_c, r);
            self.pivots.insert(col, row);
            return true;
        }
    }

    fn is_full_rank(&self) -> bool {
        self.pivots.len() == self.num_vars
    }

    fn back_substitute(&self, counters: &mut OpCounters) -> Vec<u64> {
        let r = self.r;
        let mut x = vec![0u64; self.num_vars];
        for col in (0..self.num_vars).rev() {
            let piv = &self.pivots[&col];
            // 1 * x[col] + sum_{j > col} v_j * x[j] + piv.a == 0 (mod r)
            let mut acc = piv.a;
            for &(j, v) in piv.coeffs.iter().skip(1) {
                counters.fr_mul += 1;
                acc = mod_add(acc, mod_mul(v, x[j], r), r);
            }
            x[col] = mod_neg(acc, r);
        }
        x
    }
}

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

/// Packed single-array power-of-2 flat open-addressed linear-probing hash table.
struct LeftLookup {
    slots: Vec<u64>,
    mask: usize,
    entries: Vec<SumEntry>,
    unique_len: usize,
}

impl LeftLookup {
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

    fn len(&self) -> usize {
        self.unique_len
    }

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

#[inline]
fn eval_entry_dlog(entry: &SumEntry, sign: i64, dlog_fb: &[u64], r: u64) -> u64 {
    let mut acc = 0u64;
    for t in 0..(entry.len as usize) {
        let s = sign * (entry.sgn[t] as i64);
        let d = dlog_fb[entry.idx[t] as usize];
        if s > 0 {
            for _ in 0..s {
                acc = mod_add(acc, d, r);
            }
        } else if s < 0 {
            for _ in 0..(-s) {
                acc = mod_sub(acc, d, r);
            }
        }
    }
    acc
}

pub fn fb_size_for_m5_wide(p: u64) -> usize {
    let b = (p as f64).powf(0.2).round() as usize;
    b.max(4)
}

#[derive(Clone, Debug, Default)]
pub struct BatchIcOutcome {
    pub recovered: Vec<Option<u64>>,
    pub fb_size: usize,
    pub table_left_entries: usize,
    pub table_right_entries: usize,
    pub table_bytes_est: usize,
    pub fb_trials: u64,
    pub fb_relations: u64,
    pub query_trials: u64,
    pub tb_counters: OpCounters,
    pub fb_solve_counters: OpCounters,
    pub la_counters: OpCounters,
    pub query_counters: OpCounters,
    pub tb_wall_ns: u64,
    pub fb_solve_wall_ns: u64,
    pub la_wall_ns: u64,
    pub query_wall_ns: u64,
    pub fb_dlogs_verified: bool,
}

/// Solve `K` independent blind targets on the same curve using pure `m = 5` wide
/// batch index calculus (zero miss-collision cache).
pub fn solve_m5_pure_batch_ic(curve: &Curve, targets: &[Point], seed: u64) -> BatchIcOutcome {
    let p = curve.p;
    let r = curve.r;
    let fb_b = fb_size_for_m5_wide(p);
    let mut rng = SplitMix64::new(seed);
    let mut out = BatchIcOutcome {
        recovered: vec![None; targets.len()],
        fb_size: fb_b,
        ..Default::default()
    };

    // 1. One-time factor-base table build.
    let t_tb0 = Instant::now();
    let fb = curve.canonical_points(fb_b);
    let left_raw = build_ksum_list_batched(curve, &fb, 3, &mut out.tb_counters);
    let right_list = build_ksum_list_batched(curve, &fb, 2, &mut out.tb_counters);
    let left_table = LeftLookup::build_packed_oa_hash(left_raw, &mut out.tb_counters);
    out.table_left_entries = left_table.len();
    out.table_right_entries = right_list.len();
    out.table_bytes_est = left_table.bytes_est()
        + right_list.capacity() * size_of::<SumEntry>()
        + fb_b * size_of::<u64>();
    out.tb_wall_ns = t_tb0.elapsed().as_nanos() as u64;

    // 2. One-time FB-solve using pure G-only trials (b = 0), exact table hits only.
    let mut echelon = FbEchelon::new(r, fb_b);
    let chunk_size = FUSED_CHUNK;
    let mut dens = vec![0u64; chunk_size];
    let mut prefix = vec![0u64; chunk_size];
    let mut invs = vec![0u64; chunk_size];
    let mut terms_buf: Vec<(usize, i64)> = Vec::with_capacity(8);

    let max_fb_trials = 250_000u64;
    let mut fb_sr_start = Instant::now();
    'fb_loop: for _ in 0..max_fb_trials {
        let a = rng.next_range(r - 1) + 1;
        let r_pt = curve.scalar_mul_counted(a, curve.g, &mut out.fb_solve_counters);
        out.fb_trials += 1;
        let Point::Affine { x: rx, y: ry } = r_pt else {
            continue;
        };

        let mut start = 0usize;
        while start < right_list.len() {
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
                &mut out.fb_solve_counters,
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
                    let rel = Relation::from_signed_terms(&terms_buf, a, r);
                    out.fb_relations += 1;
                    out.fb_solve_wall_ns += fb_sr_start.elapsed().as_nanos() as u64;
                    let t_la = Instant::now();
                    echelon.insert(rel, &mut out.la_counters);
                    out.la_wall_ns += t_la.elapsed().as_nanos() as u64;
                    if echelon.is_full_rank() {
                        break 'fb_loop;
                    }
                    fb_sr_start = Instant::now();
                    continue;
                }

                let neg_uy = mod_neg(uy, p);
                let lam = fp_mul_c(
                    mod_sub(neg_uy, ry, p),
                    invs[idx],
                    p,
                    &mut out.fb_solve_counters,
                );
                let dx = mod_sub(
                    mod_sub(fp_sqr_c(lam, p, &mut out.fb_solve_counters), rx, p),
                    ux,
                    p,
                );

                if let Some(l_entry) = left_table.get(dx, &mut out.fb_solve_counters) {
                    let dy = mod_sub(
                        fp_mul_c(lam, mod_sub(rx, dx, p), p, &mut out.fb_solve_counters),
                        ry,
                        p,
                    );
                    let l_sign = if dy == (l_entry.y as u64) { -1 } else { 1 };
                    terms_buf.clear();
                    push_entry_terms(u, -1, &mut terms_buf);
                    push_entry_terms(l_entry, l_sign, &mut terms_buf);
                    let rel = Relation::from_signed_terms(&terms_buf, a, r);
                    out.fb_relations += 1;
                    out.fb_solve_wall_ns += fb_sr_start.elapsed().as_nanos() as u64;
                    let t_la = Instant::now();
                    echelon.insert(rel, &mut out.la_counters);
                    out.la_wall_ns += t_la.elapsed().as_nanos() as u64;
                    if echelon.is_full_rank() {
                        break 'fb_loop;
                    }
                    fb_sr_start = Instant::now();
                }
            }
            start = end;
        }
    }

    assert!(
        echelon.is_full_rank(),
        "{}: FB echelon failed to reach full rank ({}/{})",
        curve.id,
        echelon.pivots.len(),
        fb_b
    );

    let t_bs = Instant::now();
    let dlog_fb = echelon.back_substitute(&mut out.la_counters);
    out.la_wall_ns += t_bs.elapsed().as_nanos() as u64;

    out.fb_dlogs_verified = fb
        .iter()
        .enumerate()
        .all(|(i, &(fx, fy))| curve.scalar_mul_raw(dlog_fb[i], curve.g) == Point::Affine { x: fx, y: fy });

    // 3. Online per-target queries (exact table hits only, ZERO miss-collision cache).
    let t_q0 = Instant::now();
    let max_q_trials = 10_000u64;
    for (ti, &q) in targets.iter().enumerate() {
        'target_loop: for _ in 0..max_q_trials {
            let a = rng.next_range(r - 1) + 1;
            let b_sc = rng.next_range(r - 1) + 1;
            let r_pt = curve.add_counted(
                curve.scalar_mul_counted(a, curve.g, &mut out.query_counters),
                curve.scalar_mul_counted(b_sc, q, &mut out.query_counters),
                &mut out.query_counters,
            );
            out.query_trials += 1;
            let Point::Affine { x: rx, y: ry } = r_pt else {
                continue;
            };

            let mut start = 0usize;
            while start < right_list.len() {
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
                    &mut out.query_counters,
                );

                for idx in 0..len {
                    let u = &right_list[start + idx];
                    let ux = u.x as u64;
                    let uy = u.y as u64;

                    if dens[idx] == 0 {
                        let s = if uy == ry { -1i64 } else { 1i64 };
                        let fb_sum = eval_entry_dlog(u, s, &dlog_fb, r);
                        let lhs = mod_add(a, fb_sum, r);
                        out.query_counters.fr_inv += 1;
                        out.query_counters.fr_mul += 1;
                        let x_j = mod_mul(mod_neg(lhs, r), mod_inv(b_sc, r), r);
                        out.recovered[ti] = Some(x_j);
                        break 'target_loop;
                    }

                    let neg_uy = mod_neg(uy, p);
                    let lam = fp_mul_c(
                        mod_sub(neg_uy, ry, p),
                        invs[idx],
                        p,
                        &mut out.query_counters,
                    );
                    let dx = mod_sub(
                        mod_sub(fp_sqr_c(lam, p, &mut out.query_counters), rx, p),
                        ux,
                        p,
                    );

                    if let Some(l_entry) = left_table.get(dx, &mut out.query_counters) {
                        let dy = mod_sub(
                            fp_mul_c(lam, mod_sub(rx, dx, p), p, &mut out.query_counters),
                            ry,
                            p,
                        );
                        let l_sign = if dy == (l_entry.y as u64) { -1i64 } else { 1i64 };
                        let u_sum = eval_entry_dlog(u, -1, &dlog_fb, r);
                        let l_sum = eval_entry_dlog(l_entry, l_sign, &dlog_fb, r);
                        let lhs = mod_add(a, mod_add(u_sum, l_sum, r), r);
                        out.query_counters.fr_inv += 1;
                        out.query_counters.fr_mul += 1;
                        let x_j = mod_mul(mod_neg(lhs, r), mod_inv(b_sc, r), r);
                        out.recovered[ti] = Some(x_j);
                        break 'target_loop;
                    }
                }
                start = end;
            }
        }
    }
    out.query_wall_ns = t_q0.elapsed().as_nanos() as u64;
    out
}
