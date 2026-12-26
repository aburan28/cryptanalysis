#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

use crate::arith::{add_mod, inv_mod, mul_mod, sqrt_mod, sub_mod};
use crate::ec::{Curve, Point};
use crate::prng::SplitMix64;

#[derive(Clone, Debug)]
#[allow(dead_code)]
pub struct EcSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub fb_size: usize,
    pub table_ops: u64,
    pub rel_ops: u64,
    pub la_ops: u64,
    pub descent_ops: u64,
    pub total_group_ops: u64,
    pub ops30: u64,
    pub wall_us: u64,
    pub solved_fb: usize,
}

/// Cold W=16 distinguished-point Pollard rho on prime-order E(F_p)
/// using Montgomery batch inversion across W=16 lanes.
pub fn ec_rho_w16(curve: &Curve, q_pt: Point, rng: &mut SplitMix64) -> EcSolveResult {
    let t0 = Instant::now();
    const W: usize = 16;
    const R: usize = 32;
    let n = curve.order;
    let n_bits = 64 - n.leading_zeros();

    let mut step_pts = [Point::INF; R];
    let mut step_a = [0u64; R];
    let mut step_b = [0u64; R];
    for j in 0..R {
        let a = rng.gen_range(n);
        let b = rng.gen_range(n);
        step_a[j] = a;
        step_b[j] = b;
        step_pts[j] = curve.add(curve.mul(a, curve.g), curve.mul(b, q_pt));
    }

    let dp_bits = (n_bits / 2).saturating_sub(5).clamp(1, 12);
    let dp_mask = (1u64 << dp_bits) - 1;

    let mut cur = [Point::INF; W];
    let mut a = [0u64; W];
    let mut b = [0u64; W];
    let mut group_ops = 0u64;
    let mut fmuls = 0u64;
    let mut finvs = 0u64;

    let a0_init = rng.gen_range(n);
    let b0_init = rng.gen_range(n);
    let p0_init = curve.add(curve.mul(a0_init, curve.g), curve.mul(b0_init, q_pt));
    group_ops += n_bits as u64;
    fmuls += 4 * (n_bits as u64);
    finvs += n_bits as u64;
    let init_base = [p0_init; W];
    let mut init_step = [Point::INF; W];
    for i in 0..W {
        let j = i % R;
        a[i] = add_mod(a0_init, step_a[j], n);
        b[i] = add_mod(b0_init, step_b[j], n);
        init_step[i] = step_pts[j];
    }
    let (fm0, fi0) = curve.batch_add(&init_base, &init_step, &mut cur);
    fmuls += fm0;
    finvs += fi0;
    group_ops += W as u64;

    let mut dp_table: HashMap<u64, (u64, u64, u64)> = HashMap::new(); // x -> (y, a, b)
    let mut addends = [Point::INF; W];
    let mut next_pts = [Point::INF; W];
    let mut steps_since_reseed = [0u64; W];
    let max_walk_steps = 8 * (1u64 << dp_bits).max(16);

    let k_rec;
    let solved;

    'outer: loop {
        let mut idxs = [0usize; W];
        for i in 0..W {
            let idx = (cur[i].x as usize) & (R - 1);
            idxs[i] = idx;
            addends[i] = step_pts[idx];
        }
        let (fm, fi) = curve.batch_add(&cur, &addends, &mut next_pts);
        fmuls += fm;
        finvs += fi;
        group_ops += W as u64;

        for i in 0..W {
            cur[i] = next_pts[i];
            let idx = idxs[i];
            a[i] = add_mod(a[i], step_a[idx], n);
            b[i] = add_mod(b[i], step_b[idx], n);
            steps_since_reseed[i] += 1;

            if cur[i].inf {
                let ai = rng.gen_range(n);
                let bi = rng.gen_range(n);
                a[i] = ai;
                b[i] = bi;
                cur[i] = curve.add(curve.mul(ai, curve.g), curve.mul(bi, q_pt));
                steps_since_reseed[i] = 0;
                continue;
            }

            if (cur[i].x & dp_mask) == 0 {
                steps_since_reseed[i] = 0;
                if let Some(&(y0, a0, b0)) = dp_table.get(&cur[i].x) {
                    // Either cur[i] == P0 (same y) or cur[i] == -P0 (opposite y)
                    let (da, db) = if cur[i].y == y0 {
                        (sub_mod(a0, a[i], n), sub_mod(b[i], b0, n))
                    } else {
                        // a*G + b*Q = -(a0*G + b0*Q) => (b + b0)*Q = -(a + a0)*G
                        let sum_a = add_mod(a[i], a0, n);
                        let neg_sum_a = if sum_a == 0 { 0 } else { n - sum_a };
                        (neg_sum_a, add_mod(b[i], b0, n))
                    };
                    if db != 0
                        && let Some(inv_db) = inv_mod(db, n)
                    {
                        finvs += 1;
                        let cand = mul_mod(da, inv_db, n);
                        if curve.mul(cand, curve.g) == q_pt {
                            k_rec = cand;
                            solved = true;
                            break 'outer;
                        }
                    }
                    let ai = rng.gen_range(n);
                    let bi = rng.gen_range(n);
                    a[i] = ai;
                    b[i] = bi;
                    cur[i] = curve.add(curve.mul(ai, curve.g), curve.mul(bi, q_pt));
                } else {
                    dp_table.insert(cur[i].x, (cur[i].y, a[i], b[i]));
                }
            } else if steps_since_reseed[i] > max_walk_steps {
                steps_since_reseed[i] = 0;
                let ai = rng.gen_range(n);
                let bi = rng.gen_range(n);
                a[i] = ai;
                b[i] = bi;
                cur[i] = curve.add(curve.mul(ai, curve.g), curve.mul(bi, q_pt));
            }
        }
    }

    let verified = solved && curve.mul(k_rec, curve.g) == q_pt;
    let wall_us = t0.elapsed().as_micros() as u64;
    let ops30 = fmuls + 30 * finvs;
    EcSolveResult {
        k_rec,
        verified,
        fb_size: 0,
        table_ops: 0,
        rel_ops: 0,
        la_ops: 0,
        descent_ops: 0,
        total_group_ops: group_ops,
        ops30,
        wall_us,
        solved_fb: 0,
    }
}

/// Signed weighted Union-Find mod prime N for weight-2 relations:
///   s_u * x_u + s_v * x_v == rhs (mod N), with s_u, s_v in {+1, -1}.
/// Maintains x_u == sign[u] * x_{parent[u]} + off[u] (mod N).
pub struct SignedUfModN {
    n: u64,
    inv2: u64,
    parent: Vec<usize>,
    sign: Vec<i8>,
    off: Vec<u64>,
    root_val: Vec<Option<u64>>,
    comp_size: Vec<usize>,
    pub solved_count: usize,
    pub la_ops: u64,
}

impl SignedUfModN {
    pub fn new(k: usize, n: u64) -> Self {
        let inv2 = inv_mod(2, n).expect("odd prime N has inv(2)");
        Self {
            n,
            inv2,
            parent: (0..k).collect(),
            sign: vec![1i8; k],
            off: vec![0u64; k],
            root_val: vec![None; k],
            comp_size: vec![1usize; k],
            solved_count: 0,
            la_ops: 0,
        }
    }

    fn neg_mod(&self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.n - a
        }
    }

    /// Returns (root, sign_rel, off_rel) such that x_u == sign_rel * x_root + off_rel (mod N).
    pub fn find(&mut self, u: usize) -> (usize, i8, u64) {
        if self.parent[u] == u {
            return (u, 1, 0);
        }
        let p = self.parent[u];
        let (r, sp, op) = self.find(p);
        // x_u = sign[u] * (sp * x_r + op) + off[u]
        let new_s = self.sign[u] * sp;
        let scaled_op = if self.sign[u] == 1 {
            op
        } else {
            self.neg_mod(op)
        };
        let new_o = add_mod(scaled_op, self.off[u], self.n);
        self.parent[u] = r;
        self.sign[u] = new_s;
        self.off[u] = new_o;
        (r, new_s, new_o)
    }

    pub fn get_value(&mut self, u: usize) -> Option<u64> {
        let (r, s, o) = self.find(u);
        let rv = self.root_val[r]?;
        let sr = if s == 1 { rv } else { self.neg_mod(rv) };
        Some(add_mod(sr, o, self.n))
    }

    /// Add relation: a * x_u + b * x_v == rhs (mod N), with a, b in {+1, -1}.
    pub fn add_relation(&mut self, u: usize, a: i8, v: usize, b: i8, rhs: u64) {
        let (ru, su, ou) = self.find(u);
        let (rv, sv, ov) = self.find(v);
        self.la_ops += 2;
        // a * (su * x_ru + ou) + b * (sv * x_rv + ov) == rhs
        // => ca * x_ru + cb * x_rv == rhs2
        let ca = a * su;
        let cb = b * sv;
        let a_ou = if a == 1 { ou } else { self.neg_mod(ou) };
        let b_ov = if b == 1 { ov } else { self.neg_mod(ov) };
        let rhs2 = sub_mod(sub_mod(rhs % self.n, a_ou, self.n), b_ov, self.n);

        if ru == rv {
            let coeff = ca + cb; // in {-2, 0, +2}
            if coeff != 0 && self.root_val[ru].is_none() {
                let half = mul_mod(rhs2, self.inv2, self.n);
                self.la_ops += 1;
                let val = if coeff == 2 {
                    half
                } else {
                    self.neg_mod(half)
                };
                self.root_val[ru] = Some(val);
                self.solved_count += self.comp_size[ru];
            }
            return;
        }

        // Attach ru under rv:
        // x_ru = -(ca * cb) * x_rv + (ca * rhs2)
        let rel_sign = -(ca * cb);
        let rel_off = if ca == 1 { rhs2 } else { self.neg_mod(rhs2) };

        let u_val = self.root_val[ru];
        let v_val = self.root_val[rv];

        self.parent[ru] = rv;
        self.sign[ru] = rel_sign;
        self.off[ru] = rel_off;

        match (u_val, v_val) {
            (Some(uv), None) => {
                // uv = rel_sign * x_rv + rel_off => x_rv = rel_sign * (uv - rel_off)
                let diff = sub_mod(uv, rel_off, self.n);
                let vv = if rel_sign == 1 {
                    diff
                } else {
                    self.neg_mod(diff)
                };
                self.root_val[rv] = Some(vv);
                self.solved_count += self.comp_size[rv];
            }
            (None, Some(_)) => {
                self.solved_count += self.comp_size[ru];
            }
            _ => {}
        }
        self.comp_size[rv] += self.comp_size[ru];
    }
}

/// Compact open-addressed hash table mapping x-coordinate -> packed (u, v, is_sub, y_is_odd).
struct PairTable {
    keys: Vec<u64>,
    vals: Vec<u64>,
    mask: usize,
}

impl PairTable {
    fn with_capacity(expected: usize) -> Self {
        let mut cap = 16usize;
        while cap < expected * 2 {
            cap <<= 1;
        }
        Self {
            keys: vec![u64::MAX; cap],
            vals: vec![0u64; cap],
            mask: cap - 1,
        }
    }

    #[inline]
    fn hash_x(x: u64) -> usize {
        let z = x.wrapping_mul(0x9e37_79b9_7f4a_7c15);
        (z ^ (z >> 32)) as usize
    }

    #[inline]
    fn insert(&mut self, x: u64, val: u64) {
        let mut slot = Self::hash_x(x) & self.mask;
        loop {
            let k = self.keys[slot];
            if k == u64::MAX {
                self.keys[slot] = x;
                self.vals[slot] = val;
                return;
            }
            if k == x {
                return; // keep first representation
            }
            slot = (slot + 1) & self.mask;
        }
    }

    #[inline]
    fn get(&self, x: u64) -> Option<u64> {
        let mut slot = Self::hash_x(x) & self.mask;
        loop {
            let k = self.keys[slot];
            if k == u64::MAX {
                return None;
            }
            if k == x {
                return Some(self.vals[slot]);
            }
            slot = (slot + 1) & self.mask;
        }
    }
}

#[inline]
fn pack_entry(u: usize, v: usize, is_sub: bool, y: u64) -> u64 {
    ((u as u64) << 40) | ((v as u64) << 16) | ((is_sub as u64) << 1) | (y & 1)
}

#[inline]
fn unpack_entry(val: u64) -> (usize, usize, bool, u64) {
    let u = (val >> 40) as usize;
    let v = ((val >> 16) & 0xff_ffff) as usize;
    let is_sub = ((val >> 1) & 1) == 1;
    let y_parity = val & 1;
    (u, v, is_sub, y_parity)
}

/// Build canonical factor base of the first K curve points with smallest x >= 1 (y <= p/2).
pub fn build_ec_factor_base_by_count(curve: &Curve, k: usize) -> Vec<Point> {
    let mut fb = Vec::with_capacity(k);
    let p = curve.p;
    let half_p = p / 2;
    let mut x = 1u64;
    while fb.len() < k && x < p {
        let x2 = mul_mod(x, x, p);
        let rhs = add_mod(
            add_mod(mul_mod(x2, x, p), mul_mod(curve.a, x, p), p),
            curve.b,
            p,
        );
        if let Some(mut y) = sqrt_mod(rhs, p)
            && y != 0
        {
            if y > half_p {
                y = p - y;
            }
            fb.push(Point::new(x, y));
        }
        x += 1;
    }
    fb
}

/// Live end-to-end E(F_p) m=2 table Index-Calculus solver:
///   1. Factor base FB = {P_0, ..., P_{K-1}} with K = round(0.80 * N^{1/3}).
///   2. Build FB +/- FB lookup table (Theta(K^2) = Theta(N^{2/3}) EC ops).
///   3. Stream R_t = [a_t]G in W=16 batches, harvest weight-2 relations into signed Union-Find mod N.
///   4. Individual-log descent: stream Q + [s]G until hitting solved (P_u +/- P_v) -> verified [k_rec]G == Q.
pub fn ec_ic_m2(curve: &Curve, q_pt: Point, rng: &mut SplitMix64) -> EcSolveResult {
    let t0 = Instant::now();
    let n = curve.order;
    let k = ((0.80 * (n as f64).cbrt()).round() as usize).max(8);
    let fb = build_ec_factor_base_by_count(curve, k);
    let k = fb.len();

    let n_pairs = k * (k - 1);
    let mut table = PairTable::with_capacity(n_pairs + 16);

    let mut table_ops = 0u64;
    let mut fmuls = 0u64;
    let mut finvs = 0u64;

    const BATCH: usize = 64;
    let mut a_buf = Vec::with_capacity(BATCH);
    let mut b_buf = Vec::with_capacity(BATCH);
    let mut meta_buf: Vec<(usize, usize, bool)> = Vec::with_capacity(BATCH);
    let mut out_buf = vec![Point::INF; BATCH];

    let flush_batch = |a_buf: &mut Vec<Point>,
                       b_buf: &mut Vec<Point>,
                       meta_buf: &mut Vec<(usize, usize, bool)>,
                       out_buf: &mut Vec<Point>,
                       table: &mut PairTable,
                       table_ops: &mut u64,
                       fmuls: &mut u64,
                       finvs: &mut u64| {
        let len = a_buf.len();
        if len == 0 {
            return;
        }
        let (fm, fi) = curve.batch_add(a_buf, b_buf, &mut out_buf[..len]);
        *fmuls += fm;
        *finvs += fi;
        *table_ops += len as u64;
        for idx in 0..len {
            let pt = out_buf[idx];
            if !pt.inf {
                let (u, v, is_sub) = meta_buf[idx];
                table.insert(pt.x, pack_entry(u, v, is_sub, pt.y));
            }
        }
        a_buf.clear();
        b_buf.clear();
        meta_buf.clear();
    };

    for (u, &pu) in fb.iter().enumerate() {
        for (v, &pv) in fb.iter().enumerate().skip(u + 1) {
            a_buf.push(pu);
            b_buf.push(pv);
            meta_buf.push((u, v, false));
            if a_buf.len() == BATCH {
                flush_batch(
                    &mut a_buf,
                    &mut b_buf,
                    &mut meta_buf,
                    &mut out_buf,
                    &mut table,
                    &mut table_ops,
                    &mut fmuls,
                    &mut finvs,
                );
            }
            a_buf.push(pu);
            b_buf.push(curve.neg(pv));
            meta_buf.push((u, v, true));
            if a_buf.len() == BATCH {
                flush_batch(
                    &mut a_buf,
                    &mut b_buf,
                    &mut meta_buf,
                    &mut out_buf,
                    &mut table,
                    &mut table_ops,
                    &mut fmuls,
                    &mut finvs,
                );
            }
        }
    }
    flush_batch(
        &mut a_buf,
        &mut b_buf,
        &mut meta_buf,
        &mut out_buf,
        &mut table,
        &mut table_ops,
        &mut fmuls,
        &mut finvs,
    );

    // Phase 2: Stream R_t = [a_t]G across W=16 lanes and solve FB logs via signed Union-Find mod N
    const W: usize = 16;
    let mut uf = SignedUfModN::new(k, n);
    let target_solved = ((k * 3) / 4).max(4).min(k);

    let mut cur_pts = [Point::INF; W];
    let mut cur_a = [0u64; W];
    let g_batch = [curve.g; W];
    let mut next_pts = [Point::INF; W];
    let mut rel_ops = 0u64;

    for i in 0..W {
        let ai = rng.gen_range_inclusive(1, n - 1);
        cur_a[i] = ai;
        cur_pts[i] = curve.mul(ai, curve.g);
        rel_ops += 64 - n.leading_zeros() as u64;
    }

    while uf.solved_count < target_solved {
        let (fm, fi) = curve.batch_add(&cur_pts, &g_batch, &mut next_pts);
        fmuls += fm;
        finvs += fi;
        rel_ops += W as u64;

        for i in 0..W {
            cur_pts[i] = next_pts[i];
            cur_a[i] = add_mod(cur_a[i], 1, n);
            let pt = cur_pts[i];
            if pt.inf {
                continue;
            }
            if let Some(packed) = table.get(pt.x) {
                let (u, v, is_sub, stored_y_parity) = unpack_entry(packed);
                // Recompute exact sign (since p is odd, y and p-y have opposite parity!)
                let same_y = (pt.y & 1) == stored_y_parity;
                // Stored point S = P_u + s_v * P_v (s_v = +1 if !is_sub else -1).
                // If same_y: S == cur_a[i]*G => x_u + s_v * x_v == cur_a[i] (mod N)
                // Else: S == -cur_a[i]*G => x_u + s_v * x_v == -cur_a[i] (mod N)
                let sv = if is_sub { -1i8 } else { 1i8 };
                let rhs = if same_y {
                    cur_a[i]
                } else if cur_a[i] == 0 {
                    0
                } else {
                    n - cur_a[i]
                };
                uf.add_relation(u, 1, v, sv, rhs);
            }
        }
    }

    // Phase 3: Individual-log descent: stream Q + [s]G until hitting solved pair (u, v)
    let mut descent_ops = 0u64;
    let mut d_pts = [Point::INF; W];
    let mut d_s = [0u64; W];
    for i in 0..W {
        let si = rng.gen_range_inclusive(1, n - 1);
        d_s[i] = si;
        d_pts[i] = curve.add(q_pt, curve.mul(si, curve.g));
        descent_ops += 64 - n.leading_zeros() as u64;
    }

    let k_rec;
    let solved;
    'descent: loop {
        let (fm, fi) = curve.batch_add(&d_pts, &g_batch, &mut next_pts);
        fmuls += fm;
        finvs += fi;
        descent_ops += W as u64;

        for i in 0..W {
            d_pts[i] = next_pts[i];
            d_s[i] = add_mod(d_s[i], 1, n);
            let pt = d_pts[i];
            if pt.inf {
                continue;
            }
            if let Some(packed) = table.get(pt.x) {
                let (u, v, is_sub, stored_y_parity) = unpack_entry(packed);
                if let (Some(lu), Some(lv)) = (uf.get_value(u), uf.get_value(v)) {
                    let s_log = if is_sub {
                        sub_mod(lu, lv, n)
                    } else {
                        add_mod(lu, lv, n)
                    };
                    let same_y = (pt.y & 1) == stored_y_parity;
                    let pt_log = if same_y {
                        s_log
                    } else if s_log == 0 {
                        0
                    } else {
                        n - s_log
                    };
                    let cand = sub_mod(pt_log, d_s[i], n);
                    if curve.mul(cand, curve.g) == q_pt {
                        k_rec = cand;
                        solved = true;
                        break 'descent;
                    }
                }
            }
        }
    }

    let verified = solved && curve.mul(k_rec, curve.g) == q_pt;
    let total_group_ops = table_ops + rel_ops + descent_ops;
    let ops30 = fmuls + 30 * finvs + uf.la_ops;
    let wall_us = t0.elapsed().as_micros() as u64;
    EcSolveResult {
        k_rec,
        verified,
        fb_size: k,
        table_ops,
        rel_ops,
        la_ops: uf.la_ops,
        descent_ops,
        total_group_ops,
        ops30,
        wall_us,
        solved_fb: uf.solved_count,
    }
}
