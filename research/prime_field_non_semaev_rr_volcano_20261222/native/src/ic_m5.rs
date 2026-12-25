//! Engineered `m = 5` (`3 + 2` asymmetric MITM split) prime-field Semaev/MITM index-calculus
//! reference baseline (zero miss-collision cache) and shared `Relation` / `SparseEchelon`
//! linear-algebra solver over `F_r`.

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
    pub fn from_mod_terms(mut coeffs: Vec<(usize, u64)>, a: u64, b: u64, r: u64) -> Self {
        coeffs.retain(|&(_, c)| !c.is_multiple_of(r));
        for (_, c) in &mut coeffs {
            *c %= r;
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

    pub fn from_signed_terms(terms: &[(usize, i64)], a: u64, b: u64, r: u64) -> Self {
        let mut coeffs = Vec::with_capacity(terms.len());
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
        Self::from_mod_terms(coeffs, a, b, r)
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
pub struct SparseEchelon {
    r: u64,
    pivots: HashMap<usize, Relation>,
}

impl SparseEchelon {
    pub fn new(r: u64) -> Self {
        Self {
            r,
            pivots: HashMap::new(),
        }
    }

    pub fn pivot_count(&self) -> usize {
        self.pivots.len()
    }

    pub fn insert(&mut self, mut row: Relation, counters: &mut OpCounters) -> Option<u64> {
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
                if scratch.batch.len() == BUILD_BATCH {
                    scratch.flush(curve, &mut next, counters);
                }
            } else {
                for &s in &[1i8, -1i8] {
                    let mut sgn_arr = pe.sgn;
                    sgn_arr[prev_len] = s;
                    scratch.batch.push(PendingAdd {
                        x1,
                        y1,
                        x2: x_k,
                        y2: if s > 0 { y_k } else { mod_neg(y_k, p) },
                        idx: idx_arr,
                        sgn: sgn_arr,
                        len: next_len,
                    });
                    if scratch.batch.len() == BUILD_BATCH {
                        scratch.flush(curve, &mut next, counters);
                    }
                }
            }
        }
    }
    scratch.flush(curve, &mut next, counters);
    next
}

fn build_ksum_list(
    curve: &Curve,
    fb: &[(u64, u64)],
    k: usize,
    counters: &mut OpCounters,
) -> Vec<SumEntry> {
    let p = curve.p;
    let mut cur = Vec::with_capacity(2 * fb.len());
    for (i, &(x, y)) in fb.iter().enumerate() {
        cur.push(SumEntry {
            x: x as u32,
            y: y as u32,
            idx: [i as u16, 0, 0],
            sgn: [1, 0, 0],
            len: 1,
        });
        cur.push(SumEntry {
            x: x as u32,
            y: mod_neg(y, p) as u32,
            idx: [i as u16, 0, 0],
            sgn: [-1, 0, 0],
            len: 1,
        });
    }
    let mut scratch = BatchScratch::new(BUILD_BATCH);
    for level in 1..k {
        cur = extend_ksum_level(curve, &cur, fb, level, &mut scratch, counters);
    }
    cur
}

struct FlatLeftTable {
    slots: Vec<u64>,
    mask: usize,
}

impl FlatLeftTable {
    fn build(entries: &[SumEntry], counters: &mut OpCounters) -> Self {
        let min_cap = (entries.len() * 2).max(16);
        let cap = min_cap.next_power_of_two();
        let mask = cap - 1;
        let mut slots = vec![EMPTY_SLOT; cap];
        for (idx, e) in entries.iter().enumerate() {
            let mut pos = Self::hash_x(e.x) & mask;
            loop {
                counters.table_ops += 1;
                if slots[pos] == EMPTY_SLOT {
                    slots[pos] = ((e.x as u64) << 32) | (idx as u64);
                    break;
                }
                pos = (pos + 1) & mask;
            }
        }
        Self { slots, mask }
    }

    #[inline]
    fn hash_x(x: u32) -> usize {
        ((x as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 32) as usize
    }

    #[inline]
    fn byte_size(&self, entries_len: usize) -> usize {
        self.slots.len() * size_of::<u64>() + entries_len * size_of::<SumEntry>()
    }
}

#[derive(Clone, Debug, Default)]
pub struct IcSolveResult {
    pub recovered_x: Option<u64>,
    pub fb_b: usize,
    pub echelon_pivots: usize,
    pub table_bytes_est: usize,
    pub peak_rss_kb: u64,
    pub tb_ns: u64,
    pub search_ns: u64,
    pub la_ns: u64,
    pub tb_counters: OpCounters,
    pub sr_counters: OpCounters,
    pub la_counters: OpCounters,
    pub trials: u64,
    pub full_relations: u64,
}

pub fn m5_fb_size(p: u64) -> usize {
    ((p as f64).powf(0.2).round() as usize).max(4)
}

pub fn solve_semaev_m5_asym_3_2(curve: &Curve, q: Point, seed: u64) -> IcSolveResult {
    let mut res = IcSolveResult::default();
    let p = curve.p;
    let r = curve.r;
    let fb_b = m5_fb_size(p);
    res.fb_b = fb_b;

    let t_tb = Instant::now();
    let fb = curve.coordinate_factor_base(fb_b, &mut res.tb_counters);
    let left_entries = build_ksum_list(curve, &fb, 3, &mut res.tb_counters);
    let right_entries = build_ksum_list(curve, &fb, 2, &mut res.tb_counters);
    let left_table = FlatLeftTable::build(&left_entries, &mut res.tb_counters);
    res.tb_ns = t_tb.elapsed().as_nanos() as u64;
    res.table_bytes_est =
        left_table.byte_size(left_entries.len()) + right_entries.len() * size_of::<SumEntry>();

    let mut rng = SplitMix64::new(seed);
    let step_a = rng.next_range(r - 1) + 1;
    let step_b = rng.next_range(r - 1) + 1;
    let step_pt = curve.add_counted(
        curve.scalar_mul_counted(step_a, curve.g, &mut res.sr_counters),
        curve.scalar_mul_counted(step_b, q, &mut res.sr_counters),
        &mut res.sr_counters,
    );
    let mut cur_a = rng.next_range(r - 1) + 1;
    let mut cur_b = rng.next_range(r - 1) + 1;
    let mut cur_pt = curve.add_counted(
        curve.scalar_mul_counted(cur_a, curve.g, &mut res.sr_counters),
        curve.scalar_mul_counted(cur_b, q, &mut res.sr_counters),
        &mut res.sr_counters,
    );

    let mut echelon = SparseEchelon::new(r);
    let mut dens = vec![0u64; FUSED_CHUNK];
    let mut prefix = vec![0u64; FUSED_CHUNK];
    let mut invs = vec![0u64; FUSED_CHUNK];
    let mut qx_buf = vec![0u64; FUSED_CHUNK];
    let mut qy_buf = vec![0u64; FUSED_CHUNK];

    let max_trials = 2_000_000u64;
    for _ in 0..max_trials {
        cur_pt = curve.add_counted(cur_pt, step_pt, &mut res.sr_counters);
        cur_a = mod_add(cur_a, step_a, r);
        cur_b = mod_add(cur_b, step_b, r);
        let Point::Affine { x: rx, y: ry } = cur_pt else {
            cur_a = rng.next_range(r - 1) + 1;
            cur_b = rng.next_range(r - 1) + 1;
            cur_pt = curve.add_counted(
                curve.scalar_mul_counted(cur_a, curve.g, &mut res.sr_counters),
                curve.scalar_mul_counted(cur_b, q, &mut res.sr_counters),
                &mut res.sr_counters,
            );
            continue;
        };

        let t_sr = Instant::now();
        res.trials += 1;
        let mut hits: Vec<(usize, usize, i8)> = Vec::new();

        for chunk_start in (0..right_entries.len()).step_by(FUSED_CHUNK) {
            let chunk = &right_entries[chunk_start..(chunk_start + FUSED_CHUNK).min(right_entries.len())];
            let clen = chunk.len();
            for (i, re) in chunk.iter().enumerate() {
                dens[i] = mod_sub(re.x as u64, rx, p);
            }
            batch_inv_fp(
                &dens[..clen],
                &mut prefix[..clen],
                &mut invs[..clen],
                p,
                &mut res.sr_counters,
            );
            for (i, re) in chunk.iter().enumerate() {
                let rex = re.x as u64;
                let rey = re.y as u64;
                if dens[i] == 0 {
                    let np = curve.add_counted(
                        Point::Affine { x: rx, y: ry },
                        Point::Affine { x: rex, y: rey },
                        &mut res.sr_counters,
                    );
                    if let Point::Affine { x, y } = np {
                        qx_buf[i] = x;
                        qy_buf[i] = y;
                    } else {
                        qx_buf[i] = u64::MAX;
                    }
                } else {
                    let lam = fp_mul_c(mod_sub(rey, ry, p), invs[i], p, &mut res.sr_counters);
                    let x3 = mod_sub(mod_sub(fp_sqr_c(lam, p, &mut res.sr_counters), rx, p), rex, p);
                    let y3 = mod_sub(
                        fp_mul_c(lam, mod_sub(rx, x3, p), p, &mut res.sr_counters),
                        ry,
                        p,
                    );
                    qx_buf[i] = x3;
                    qy_buf[i] = y3;
                }
            }
            for i in 0..clen {
                let qx = qx_buf[i];
                if qx == u64::MAX {
                    continue;
                }
                let qy = qy_buf[i];
                let qx32 = qx as u32;
                let mut pos = FlatLeftTable::hash_x(qx32) & left_table.mask;
                loop {
                    res.sr_counters.table_ops += 1;
                    let slot = left_table.slots[pos];
                    if slot == EMPTY_SLOT {
                        break;
                    }
                    if ((slot >> 32) as u32) == qx32 {
                        let l_idx = (slot & 0xFFFF_FFFF) as usize;
                        let ly = left_entries[l_idx].y as u64;
                        let left_mult = if mod_add(qy, ly, p) == 0 { 1i8 } else { -1i8 };
                        hits.push((l_idx, chunk_start + i, left_mult));
                    }
                    pos = (pos + 1) & left_table.mask;
                }
            }
        }
        res.search_ns += t_sr.elapsed().as_nanos() as u64;

        if !hits.is_empty() {
            let t_la = Instant::now();
            for (l_idx, r_idx, left_mult) in hits {
                let le = &left_entries[l_idx];
                let re = &right_entries[r_idx];
                let mut terms: [(usize, i64); 5] = [(0, 0); 5];
                let mut tlen = 0usize;
                for j in 0..(le.len as usize) {
                    terms[tlen] = (le.idx[j] as usize, (le.sgn[j] * left_mult) as i64);
                    tlen += 1;
                }
                for j in 0..(re.len as usize) {
                    terms[tlen] = (re.idx[j] as usize, re.sgn[j] as i64);
                    tlen += 1;
                }
                let rel = Relation::from_signed_terms(&terms[..tlen], cur_a, cur_b, r);
                res.full_relations += 1;
                if let Some(x) = echelon.insert(rel, &mut res.la_counters) {
                    res.la_ns += t_la.elapsed().as_nanos() as u64;
                    res.recovered_x = Some(x);
                    res.echelon_pivots = echelon.pivot_count();
                    res.peak_rss_kb = peak_rss_kb();
                    return res;
                }
            }
            res.la_ns += t_la.elapsed().as_nanos() as u64;
        }
    }
    res.echelon_pivots = echelon.pivot_count();
    res.peak_rss_kb = peak_rss_kb();
    res
}
