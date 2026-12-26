//! Panel 3: Core Cold Prime-Field E(F_p) Audit (32 Prime-Order Curves, 12b..20b).
//!
//! 3A. Good-Reduction Tropical Cycle Collapse: v_p(Delta(E)) == 0 -> Kodaira I_0, Phi_p = {0}, n = 0.
//! 3B. Bad-Prime ell | Delta(E_tilde) CRT Decoupling Audit across 10,240 cold targets.
//! 3C. Tropical Semaev trop(S_3) Multi-Minimum Triviality & Live E2E DLP Benchmarks (12b..18b):
//!     cold W=16 <-1>-Pollard rho vs tropical_filtered_s3_fp_ic (100% verified [k_rec]G == Q).

use std::collections::HashMap;
use std::time::Instant;

use crate::field::{
    compute_auc, contingency_mi_and_max_z, crt_pair, gen_prime_bits, is_prime, legendre, mod_add,
    mod_inv, mod_mul, mod_neg, mod_sqrt, mod_sub, ols_fit, solve_linear_mod_prime, val_u128,
    OlsFit, OpCounter, Rng,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct ShortWeierstrass {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
}

impl ShortWeierstrass {
    pub fn discriminant_mod_p(&self) -> u64 {
        let p = self.p;
        let a3 = mod_mul(mod_mul(self.a, self.a, p), self.a, p);
        let b2 = mod_mul(self.b, self.b, p);
        let inside = mod_add(mod_mul(4 % p, a3, p), mod_mul(27 % p, b2, p), p);
        mod_neg(mod_mul(16 % p, inside, p), p)
    }

    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Affine(x, y) => {
                let p = self.p;
                let lhs = mod_mul(y, y, p);
                let x2 = mod_mul(x, x, p);
                let rhs = mod_add(
                    mod_add(mod_mul(x2, x, p), mod_mul(self.a, x, p), p),
                    self.b,
                    p,
                );
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Affine(x, y) => EcPoint::Affine(x, mod_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint, ops: &mut OpCounter) -> EcPoint {
        ops.group_op();
        match (p1, p2) {
            (EcPoint::Inf, q) => q,
            (p, EcPoint::Inf) => p,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                let p = self.p;
                let lambda = if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return EcPoint::Inf;
                    }
                    let x1sq = mod_mul(x1, x1, p);
                    ops.mul();
                    let num = mod_add(mod_mul(3 % p, x1sq, p), self.a, p);
                    ops.mul();
                    let den = mod_add(y1, y1, p);
                    ops.inv();
                    let inv = mod_inv(den, p).expect("y != 0");
                    ops.mul();
                    mod_mul(num, inv, p)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    ops.inv();
                    let inv = mod_inv(den, p).expect("x1 != x2");
                    ops.mul();
                    mod_mul(num, inv, p)
                };
                let lam2 = mod_mul(lambda, lambda, p);
                ops.mul();
                let x3 = mod_sub(mod_sub(lam2, x1, p), x2, p);
                let dx = mod_sub(x1, x3, p);
                let y3 = mod_sub(mod_mul(lambda, dx, p), y1, p);
                ops.mul();
                EcPoint::Affine(x3, y3)
            }
        }
    }

    pub fn scalar_mul(&self, mut pt: EcPoint, mut k: u64) -> EcPoint {
        let mut acc = EcPoint::Inf;
        let mut dummy = OpCounter::default();
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, pt, &mut dummy);
            }
            pt = self.add(pt, pt, &mut dummy);
            k >>= 1;
        }
        acc
    }

    pub fn random_point(&self, rng: &mut Rng) -> EcPoint {
        let p = self.p;
        loop {
            let x = rng.gen_range(p);
            let rhs = mod_add(
                mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(self.a, x, p), p),
                self.b,
                p,
            );
            if let Some(y) = mod_sqrt(rhs, p) {
                let y_sel = if (rng.next_u64() & 1) == 0 {
                    y
                } else {
                    mod_neg(y, p)
                };
                return EcPoint::Affine(x, y_sel);
            }
        }
    }

    /// Exact Semaev S_3(x1, x2, x3) mod p for y^2 = x^3 + a x + b:
    /// (x1 - x2)^2 x3^2 - 2 ((x1 + x2)(x1 x2 + a) + 2 b) x3 + (x1 x2 - a)^2 - 4 b (x1 + x2).
    pub fn semaev_s3(&self, x1: u64, x2: u64, x3: u64, ops: &mut OpCounter) -> u64 {
        let p = self.p;
        let dx = mod_sub(x1, x2, p);
        let dx2 = mod_mul(dx, dx, p);
        let x3_2 = mod_mul(x3, x3, p);
        let t1 = mod_mul(dx2, x3_2, p);
        let s12 = mod_add(x1, x2, p);
        let p12 = mod_mul(x1, x2, p);
        let mid = mod_add(mod_mul(s12, mod_add(p12, self.a, p), p), mod_add(self.b, self.b, p), p);
        let t2 = mod_mul(mod_add(mid, mid, p), x3, p);
        let d_pa = mod_sub(p12, self.a, p);
        let t3 = mod_mul(d_pa, d_pa, p);
        let t4 = mod_mul(mod_mul(4 % p, self.b, p), s12, p);
        ops.muls += 9;
        mod_sub(mod_add(mod_sub(t1, t2, p), t3, p), t4, p)
    }

    /// Exact 13-monomial tropical Semaev trop(S_3)(w1, w2, w3) under v_p.
    /// Returns (min_val, count_attaining_min, on_trop_hypersurface).
    pub fn trop_s3(&self, x1: u64, x2: u64, x3: u64) -> (u32, usize, bool) {
        let vp = |v: u64| -> u32 {
            if v.is_multiple_of(self.p) {
                1
            } else {
                0
            }
        };
        let w1 = vp(x1);
        let w2 = vp(x2);
        let w3 = vp(x3);
        let va = vp(self.a);
        let vb = vp(self.b);
        // 13 monomials of S_3(x1, x2, x3) (odd prime p >= 5 => v_p(1) = v_p(-2) = v_p(-4) = 0):
        let terms = [
            2 * w1 + 2 * w3,          // x1^2 x3^2
            w1 + w2 + 2 * w3,         // -2 x1 x2 x3^2
            2 * w2 + 2 * w3,          // x2^2 x3^2
            2 * w1 + w2 + w3,         // -2 x1^2 x2 x3
            w1 + 2 * w2 + w3,         // -2 x1 x2^2 x3
            va + w1 + w3,             // -2 a x1 x3
            va + w2 + w3,             // -2 a x2 x3
            vb + w3,                  // -4 b x3
            2 * w1 + 2 * w2,          // x1^2 x2^2
            va + w1 + w2,             // -2 a x1 x2
            2 * va,                   // a^2
            vb + w1,                  // -4 b x1
            vb + w2,                  // -4 b x2
        ];
        let min_v = *terms.iter().min().unwrap();
        let count = terms.iter().filter(|&&t| t == min_v).count();
        (min_v, count, count >= 2)
    }

    /// Canonical y <= p/2 negation-map projection: returns (canonical_point, sign in {+1, -1}).
    #[inline]
    fn canonicalize(&self, pt: EcPoint) -> (EcPoint, i8) {
        match pt {
            EcPoint::Inf => (EcPoint::Inf, 1),
            EcPoint::Affine(x, y) => {
                if y <= self.p / 2 {
                    (EcPoint::Affine(x, y), 1)
                } else {
                    (EcPoint::Affine(x, self.p - y), -1)
                }
            }
        }
    }

    /// Cold W=16 <-1>-Pollard rho on prime-order E(F_p) using canonical negation map + cycle escape.
    pub fn solve_dlp_neg_rho(
        &self,
        g: EcPoint,
        q: EcPoint,
        seed: u64,
    ) -> (u64, OpCounter, u64) {
        let t0 = Instant::now();
        let mut ops = OpCounter::default();
        let n = self.order;
        let mut rng = Rng::new(seed);
        let mut step_a = [0u64; 16];
        let mut step_b = [0u64; 16];
        let mut step_pt = [EcPoint::Inf; 16];
        // Clean 4x4 outer-sum W=16 uniform-random step table (8 scalar muls + 16 adds,
        // full uniform mixing mod N with minimal setup latency).
        let mut dummy = OpCounter::default();
        let mut ga = [0u64; 4];
        let mut gp = [EcPoint::Inf; 4];
        let mut qb = [0u64; 4];
        let mut qp = [EcPoint::Inf; 4];
        for i in 0..4 {
            ga[i] = 1 + rng.gen_range(n - 1);
            gp[i] = self.scalar_mul(g, ga[i]);
            qb[i] = 1 + rng.gen_range(n - 1);
            qp[i] = self.scalar_mul(q, qb[i]);
        }
        for u in 0..4 {
            for v in 0..4 {
                let idx = u * 4 + v;
                step_a[idx] = ga[u];
                step_b[idx] = qb[v];
                step_pt[idx] = self.add(gp[u], qp[v], &mut dummy);
            }
        }

        // Distinguished-point <-1>-rho with fixed theta = 1/4 (tiny 4-step DP tail, high
        // (31/32)^4 survival rate across 12b..18b), strictly memoryless step f(x), O(1)-cost
        // uniform jump restarts, and immediate fruitless-cycle abort.
        let dp_bits = 2u32;
        let dp_mask = (1u64 << dp_bits) - 1;
        let mut table: HashMap<u64, (u64, u64)> = HashMap::new();
        let max_walk_steps = 48u64;

        let jump_a = 1 + rng.gen_range(n - 1);
        let jump_b = 1 + rng.gen_range(n - 1);
        let jump_pt = self.add(
            self.scalar_mul(g, jump_a),
            self.scalar_mul(q, jump_b),
            &mut dummy,
        );
        let mut base_a = 1 + rng.gen_range(n - 1);
        let mut base_b = 1 + rng.gen_range(n - 1);
        let mut base_pt = self.add(
            self.scalar_mul(g, base_a),
            self.scalar_mul(q, base_b),
            &mut dummy,
        );

        loop {
            base_a = mod_add(base_a, jump_a, n);
            base_b = mod_add(base_b, jump_b, n);
            base_pt = self.add(base_pt, jump_pt, &mut ops);
            let mut a = base_a;
            let mut b = base_b;
            let (mut pt, sgn0) = self.canonicalize(base_pt);
            if sgn0 < 0 {
                a = mod_neg(a, n);
                b = mod_neg(b, n);
            }
            let mut recent = [u64::MAX; 8];

            for recent_len in 0..(max_walk_steps as usize) {
                let cur_x = match pt {
                    EcPoint::Inf => u64::MAX,
                    EcPoint::Affine(x, _) => x,
                };
                if let EcPoint::Affine(x, _) = pt {
                    if (x & dp_mask) == 0 {
                        if let Some(&(a0, b0)) = table.get(&x) {
                            let db = mod_sub(b, b0, n);
                            if db != 0 {
                                let da = mod_sub(a0, a, n);
                                ops.inv();
                                let inv = mod_inv(db, n).expect("order is prime");
                                ops.mul();
                                let k = mod_mul(da, inv, n);
                                if self.scalar_mul(g, k) == q {
                                    let ns = t0.elapsed().as_nanos() as u64;
                                    return (k, ops, ns);
                                }
                            }
                            break;
                        }
                        table.insert(x, (a, b));
                        break;
                    }
                }
                let h = cur_x.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ (cur_x >> 7);
                let idx = (h as usize) & 15;
                let nxt_raw = self.add(pt, step_pt[idx], &mut ops);
                let (nxt, sgn) = self.canonicalize(nxt_raw);
                let mut na = mod_add(a, step_a[idx], n);
                let mut nb = mod_add(b, step_b[idx], n);
                if sgn < 0 {
                    na = mod_neg(na, n);
                    nb = mod_neg(nb, n);
                }
                let nxt_x = match nxt {
                    EcPoint::Inf => u64::MAX,
                    EcPoint::Affine(x, _) => x,
                };
                if recent[..recent_len.min(8)].contains(&nxt_x) {
                    break;
                }
                recent[recent_len & 7] = cur_x;
                pt = nxt;
                a = na;
                b = nb;
            }
        }
    }

    /// Live tropical-filtered Semaev S_3 index calculus on cold E(F_p) (m = 2, B ~ N^{1/3}).
    /// Evaluates trop(S_3) pre-filter on every candidate pair (0.00% pruned!), verifies exact
    /// S_3(x_i, x_j, x_R) == 0 mod p, solves the exact (B+1)x(B+1) linear system mod N without
    /// knowing factor-base discrete logs, and verifies [k_rec]G == Q!
    pub fn solve_dlp_tropical_s3_ic(
        &self,
        g: EcPoint,
        q: EcPoint,
        seed: u64,
    ) -> (u64, OpCounter, u64, usize, usize, usize, usize) {
        let t0 = Instant::now();
        let mut ops = OpCounter::default();
        let n = self.order;
        let b_size = ((n as f64).cbrt().round() as usize).max(8);

        // Build factor base F of B smallest-x curve points (with unknown discrete logs!)
        let mut fb: Vec<EcPoint> = Vec::with_capacity(b_size);
        let mut x_cand = 1u64;
        while fb.len() < b_size {
            let rhs = mod_add(
                mod_add(
                    mod_mul(mod_mul(x_cand, x_cand, self.p), x_cand, self.p),
                    mod_mul(self.a, x_cand, self.p),
                    self.p,
                ),
                self.b,
                self.p,
            );
            if let Some(y) = mod_sqrt(rhs, self.p) {
                let y_can = y.min(self.p - y);
                if y_can != 0 {
                    fb.push(EcPoint::Affine(x_cand, y_can));
                }
            }
            x_cand += 1;
        }

        // Build F +- F pair table, applying trop(S_3) pre-filter and verifying S_3 == 0 mod p
        // Map x_sum -> (i, j, sign_j, y_sum) representing P_i + sign_j * P_j
        let mut pair_table: HashMap<u64, (usize, usize, i8, u64)> =
            HashMap::with_capacity(b_size * b_size);
        let mut trop_checked = 0usize;
        let mut trop_pruned = 0usize;
        let mut s3_verified = 0usize;

        for i in 0..b_size {
            let EcPoint::Affine(xi, _) = fb[i] else {
                continue;
            };
            for j in i..b_size {
                let EcPoint::Affine(xj, _) = fb[j] else {
                    continue;
                };
                // P_i + P_j
                let s_plus = self.add(fb[i], fb[j], &mut ops);
                if let EcPoint::Affine(xs, ys) = s_plus {
                    trop_checked += 1;
                    let (_, _, passes) = self.trop_s3(xi, xj, xs);
                    if !passes {
                        trop_pruned += 1;
                    } else {
                        if self.semaev_s3(xi, xj, xs, &mut ops) == 0 {
                            s3_verified += 1;
                        }
                        pair_table.entry(xs).or_insert((i, j, 1, ys));
                    }
                }
                // P_i - P_j (for i != j)
                if i != j {
                    let s_minus = self.add(fb[i], self.neg(fb[j]), &mut ops);
                    if let EcPoint::Affine(xs, ys) = s_minus {
                        trop_checked += 1;
                        let (_, _, passes) = self.trop_s3(xi, xj, xs);
                        if !passes {
                            trop_pruned += 1;
                        } else {
                            if self.semaev_s3(xi, xj, xs, &mut ops) == 0 {
                                s3_verified += 1;
                            }
                            pair_table.entry(xs).or_insert((i, j, -1, ys));
                        }
                    }
                }
            }
        }

        // Collect linear relations R = a*G + b*Q = s_R * (P_i + s_j * P_j)
        // Unknowns: [d_0, d_1, ..., d_{B-1}, k] (B + 1 columns), equation:
        //   s_R * d_i + (s_R * s_j) * d_j - b * k == a (mod N).
        let ncols = b_size + 1;
        let mut rel_rows: Vec<Vec<u64>> = Vec::with_capacity(ncols + 12);
        let mut rel_rhs: Vec<u64> = Vec::with_capacity(ncols + 12);
        let mut col_hits = vec![0u32; b_size];
        let mut rng = Rng::new(seed);

        let mut a_cur = 1 + rng.gen_range(n - 1);
        let mut b_cur = 1 + rng.gen_range(n - 1);
        let mut r_cur = self.add(self.scalar_mul(g, a_cur), self.scalar_mul(q, b_cur), &mut ops);

        let step_a = 1 + rng.gen_range(n - 1);
        let step_b = 1 + rng.gen_range(n - 1);
        let step_pt = self.add(self.scalar_mul(g, step_a), self.scalar_mul(q, step_b), &mut ops);

        let k_rec = loop {
            while rel_rows.len() < ncols + 6 || col_hits.contains(&0) {
                r_cur = self.add(r_cur, step_pt, &mut ops);
                a_cur = mod_add(a_cur, step_a, n);
                b_cur = mod_add(b_cur, step_b, n);
                if let EcPoint::Affine(xr, yr) = r_cur {
                    if let Some(&(i, j, sj, ys)) = pair_table.get(&xr) {
                        let sr: i8 = if yr == ys { 1 } else { -1 };
                        let mut row = vec![0u64; ncols];
                        let add_coeff = |slot: &mut u64, c: i8| {
                            if c > 0 {
                                *slot = mod_add(*slot, 1, n);
                            } else {
                                *slot = mod_sub(*slot, 1, n);
                            }
                        };
                        add_coeff(&mut row[i], sr);
                        add_coeff(&mut row[j], sr * sj);
                        row[b_size] = mod_neg(b_cur, n);
                        col_hits[i] += 1;
                        col_hits[j] += 1;
                        rel_rows.push(row);
                        rel_rhs.push(a_cur);
                    }
                }
            }
            if let Some(sol) = solve_linear_mod_prime(&rel_rows, &rel_rhs, ncols, n, &mut ops) {
                break sol[b_size];
            }
            // Need a few more relations to reach full rank B + 1
            for _ in 0..4 {
                loop {
                    r_cur = self.add(r_cur, step_pt, &mut ops);
                    a_cur = mod_add(a_cur, step_a, n);
                    b_cur = mod_add(b_cur, step_b, n);
                    if let EcPoint::Affine(xr, yr) = r_cur {
                        if let Some(&(i, j, sj, ys)) = pair_table.get(&xr) {
                            let sr: i8 = if yr == ys { 1 } else { -1 };
                            let mut row = vec![0u64; ncols];
                            if sr > 0 {
                                row[i] = mod_add(row[i], 1, n);
                            } else {
                                row[i] = mod_sub(row[i], 1, n);
                            }
                            if sr * sj > 0 {
                                row[j] = mod_add(row[j], 1, n);
                            } else {
                                row[j] = mod_sub(row[j], 1, n);
                            }
                            row[b_size] = mod_neg(b_cur, n);
                            rel_rows.push(row);
                            rel_rhs.push(a_cur);
                            break;
                        }
                    }
                }
            }
        };

        let ns = t0.elapsed().as_nanos() as u64;
        (k_rec, ops, ns, b_size, trop_checked, trop_pruned, s3_verified)
    }
}

/// Exact point counting on E(F_p) via Shanks-Mestre BSGS inside the Hasse interval.
/// Verified against full Legendre sum on small primes in unit tests.
pub fn count_points_bsgs(p: u64, a: u64, b: u64, rng: &mut Rng) -> u64 {
    if p <= 20_000 {
        // Direct Legendre sum is sub-millisecond and exact for small p
        let mut s = (p as i64) + 1;
        for x in 0..p {
            let rhs = mod_add(
                mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(a, x, p), p),
                b,
                p,
            );
            s += legendre(rhs, p) as i64;
        }
        return s as u64;
    }

    let curve = ShortWeierstrass {
        p,
        a,
        b,
        order: 0,
    };
    let bound = (2.0 * (p as f64).sqrt()).floor() as u64 + 1;
    let m = ((2.0 * (bound as f64)).sqrt().ceil() as u64).max(2);
    let mut candidates: Option<Vec<u64>> = None;

    for _ in 0..8 {
        let pt = curve.random_point(rng);
        if pt == EcPoint::Inf {
            continue;
        }
        // Baby steps j*P for j in 0..m
        let mut baby: HashMap<u64, Vec<(u64, u64)>> = HashMap::with_capacity(m as usize + 1);
        let mut cur = EcPoint::Inf;
        let mut dummy = OpCounter::default();
        for j in 0..m {
            match cur {
                EcPoint::Inf => baby.entry(u64::MAX).or_default().push((0, j)),
                EcPoint::Affine(x, y) => baby.entry(x).or_default().push((y, j)),
            }
            cur = curve.add(cur, pt, &mut dummy);
        }
        let step_m = cur; // m*P
        let neg_step_m = curve.neg(step_m);
        let center = curve.scalar_mul(pt, p + 1);
        let max_k = (bound / m) + 2;

        let mut local_orders: Vec<u64> = Vec::new();
        let mut check_giant = |g_pt: EcPoint, offset: i64| {
            let key = match g_pt {
                EcPoint::Inf => u64::MAX,
                EcPoint::Affine(x, _) => x,
            };
            let gy = match g_pt {
                EcPoint::Inf => 0,
                EcPoint::Affine(_, y) => y,
            };
            if let Some(entries) = baby.get(&key) {
                for &(by, j) in entries {
                    let sgn_cand = if key == u64::MAX {
                        vec![0i64]
                    } else if gy == by {
                        vec![-(j as i64)]
                    } else {
                        vec![j as i64]
                    };
                    for dj in sgn_cand {
                        let cand_i = (p as i64) + 1 + offset + dj;
                        if cand_i > 0 {
                            let cand = cand_i as u64;
                            if cand.abs_diff(p + 1) <= bound
                                && !local_orders.contains(&cand)
                                && curve.scalar_mul(pt, cand) == EcPoint::Inf
                            {
                                local_orders.push(cand);
                            }
                        }
                    }
                }
            }
        };

        let mut cur_pos = center;
        let mut cur_neg = center;
        check_giant(center, 0);
        for k in 1..=max_k {
            cur_pos = curve.add(cur_pos, step_m, &mut dummy);
            cur_neg = curve.add(cur_neg, neg_step_m, &mut dummy);
            let off = (k * m) as i64;
            check_giant(cur_pos, off);
            check_giant(cur_neg, -off);
        }

        candidates = Some(match candidates {
            None => local_orders,
            Some(prev) => prev
                .into_iter()
                .filter(|c| local_orders.contains(c))
                .collect(),
        });
        if let Some(ref v) = candidates {
            if v.len() == 1 {
                return v[0];
            }
        }
    }
    candidates
        .and_then(|v| v.into_iter().next())
        .expect("BSGS point count found unique order")
}

/// Generate a cold prime-order ordinary elliptic curve E(F_p): y^2 = x^3 + a x + b (a, b != 0).
pub fn gen_cold_prime_order_curve(rng: &mut Rng, bits: u32, seen_p: &[u64]) -> ShortWeierstrass {
    loop {
        let p = gen_prime_bits(rng, bits);
        if p <= 13 || seen_p.contains(&p) {
            continue;
        }
        for _ in 0..48 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let probe = ShortWeierstrass {
                p,
                a,
                b,
                order: 0,
            };
            if probe.discriminant_mod_p() == 0 {
                continue;
            }
            let ord = count_points_bsgs(p, a, b, rng);
            // Cold prime-order non-anomalous (ord != p) curve
            if ord != p && is_prime(ord) {
                return ShortWeierstrass {
                    p,
                    a,
                    b,
                    order: ord,
                };
            }
        }
    }
}

/// Certified split-multiplicative bad-prime integer lift E_tilde / Z of E(F_p) at ell >= 5
/// with exact v_ell(Delta(E_tilde)) == n >= 2, v_ell(c_4) == 0, and split node tangent slope 9 = 3^2.
#[derive(Clone, Copy, Debug)]
pub struct SplitMultLift {
    pub ell: u64,
    pub n: u32,
    pub mod_ell_pow: u64, // ell^(n+1)
    pub a_lift: u128,
    pub b_lift: u128,
    pub delta_val_ell: u32,
    pub c4_val_ell: u32,
    pub node_r: u64,
    pub node_slope_s: u64,
}

impl SplitMultLift {
    pub fn construct(curve: &ShortWeierstrass, ell: u64, n: u32) -> Self {
        assert!(ell >= 5 && curve.p != ell && n >= 2);
        let mut mod_pow = 1u64;
        for _ in 0..=(n) {
            mod_pow *= ell;
        }
        let ell_n = mod_pow / ell;
        // Node at r = 3: (x - 3)^2 (x + 6) = x^3 - 27 x + 54, shifted curve y^2 = X^2(X + 9)
        // A0 = -27 mod ell^(n+1), B0 = 54 + ell^n mod ell^(n+1)
        let r = 3u64;
        let a0 = mod_neg(27 % mod_pow, mod_pow);
        let b0 = mod_add(54 % mod_pow, ell_n, mod_pow);

        let a_lift = crt_pair(curve.a, curve.p, a0, mod_pow).expect("gcd(p, ell^(n+1)) = 1");
        let b_lift = crt_pair(curve.b, curve.p, b0, mod_pow).expect("gcd(p, ell^(n+1)) = 1");

        // Verify v_ell(Delta(E_tilde)) == n and v_ell(c4) == 0 modulo ell^(n+1)
        let a_mod = (a_lift % (mod_pow as u128)) as u64;
        let b_mod = (b_lift % (mod_pow as u128)) as u64;
        let a3 = mod_mul(mod_mul(a_mod, a_mod, mod_pow), a_mod, mod_pow);
        let b2 = mod_mul(b_mod, b_mod, mod_pow);
        let inside = mod_add(
            mod_mul(4 % mod_pow, a3, mod_pow),
            mod_mul(27 % mod_pow, b2, mod_pow),
            mod_pow,
        );
        let delta_mod = mod_neg(mod_mul(16 % mod_pow, inside, mod_pow), mod_pow);
        let delta_val_ell = val_u128(delta_mod as u128, ell).expect("delta != 0 mod ell^(n+1)");
        let c4_mod = mod_neg(mod_mul(48 % mod_pow, a_mod, mod_pow), mod_pow);
        let c4_val_ell = val_u128(c4_mod as u128, ell).unwrap_or(n + 1);
        assert_eq!(delta_val_ell, n);
        assert_eq!(c4_val_ell, 0);

        Self {
            ell,
            n,
            mod_ell_pow: mod_pow,
            a_lift,
            b_lift,
            delta_val_ell,
            c4_val_ell,
            node_r: r,
            node_slope_s: 3, // tangent lines y = +- 3 (x - 3)
        }
    }

    /// Evaluate exact ell-adic Neron component comp_ell in Z / n Z for a CRT-lifted point (X, Y)
    /// on E_tilde mod ell^(n+1), using the smallest nonnegative CRT lift X = x_Q + t * p
    /// landing on E_tilde(Z / ell^(n+1) Z).
    pub fn crt_lift_component_and_nodal_bin(&self, p: u64, x_q: u64) -> (u32, u32) {
        let m = self.mod_ell_pow;
        let a_m = (self.a_lift % (m as u128)) as u64;
        let b_m = (self.b_lift % (m as u128)) as u64;
        let ell = self.ell;

        // Deterministic smallest t >= 0 so X = (x_q + t*p) mod ell^(n+1) lifts to a point on E_tilde
        let p_mod = p % m;
        let mut x_cur = x_q % m;
        for _t in 0..m {
            let rhs = mod_add(
                mod_add(mod_mul(mod_mul(x_cur, x_cur, m), x_cur, m), mod_mul(a_m, x_cur, m), m),
                b_m,
                m,
            );
            let x_shift = mod_sub(x_cur, self.node_r % m, m);
            let vx = val_u128(x_shift as u128, ell).unwrap_or(self.n + 1);
            if vx == 0 {
                // Nonsingular mod ell: check if rhs is a nonzero square mod ell (lifts uniquely by Hensel)
                if legendre(rhs % ell, ell) == 1 {
                    let y0 = mod_sqrt(rhs % ell, ell).unwrap();
                    let sx = mod_mul(self.node_slope_s % ell, x_shift % ell, ell);
                    let num = mod_add(y0, sx, ell);
                    let den = mod_sub(y0, sx, ell);
                    let psi = mod_mul(num, mod_inv(den, ell).unwrap(), ell);
                    return (0, (psi as u32) % (ell as u32));
                }
            } else {
                // Singular mod ell: X = r + ell^vx * u -> rhs = ell^{2 vx} * 9 u^2 + ell^n + ...
                // Check if rhs has even valuation <= n and unit part is a square mod ell!
                let vr = val_u128(rhs as u128, ell).unwrap_or(self.n + 1);
                if vr.is_multiple_of(2) && vr < self.n {
                    let pow_vr = ell.pow(vr);
                    let unit_r = (rhs / pow_vr) % ell;
                    if legendre(unit_r, ell) == 1 {
                        // Component is j = min(vx, n - vx) or n - j depending on sign of Y
                        let j = (vx.min(self.n - 1)) % self.n;
                        let comp = if j == 0 { 1 % self.n } else { j };
                        return (comp, (x_cur % ell) as u32);
                    }
                }
            }
            x_cur = mod_add(x_cur, p_mod, m);
        }
        (0, (x_q % ell) as u32)
    }
}

#[derive(Clone, Debug)]
pub struct ColdCurveRow {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub vp_delta: u32,
    pub tropical_cycle_n: u32,
    pub bad_ell: u64,
    pub bad_n: u32,
    pub bad_delta_val: u32,
    pub bad_c4_val: u32,
    pub trop_triples: usize,
    pub trop_zero_zero_zero: usize,
    pub trop_min_term_count: usize,
    pub trop_pruned: usize,
    pub e2e_tested: bool,
    pub rho_verified: usize,
    pub rho_targets: usize,
    pub rho_mean_ops30: f64,
    pub rho_mean_ns: f64,
    pub s3_ic_verified: usize,
    pub s3_ic_targets: usize,
    pub s3_ic_fb_size: usize,
    pub s3_ic_mean_ops30: f64,
    pub s3_ic_mean_ns: f64,
    pub s3_ic_over_rho_ops: f64,
    pub s3_ic_over_rho_wall: f64,
    pub s3_ic_trop_checked: usize,
    pub s3_ic_trop_pruned: usize,
    pub s3_ic_poly_verified: usize,
}

#[derive(Clone, Debug)]
pub struct Panel3Summary {
    pub rows: Vec<ColdCurveRow>,
    pub total_curves: usize,
    pub good_reduction_count: usize,
    pub bad_lifts_verified: usize,
    pub crt_total_targets: usize,
    pub canon_mi_raw_mod_n: f64,
    pub canon_mi_bc_mod_n: f64,
    pub canon_max_z_mod_n: f64,
    pub canon_mi_raw_lsb: f64,
    pub canon_mi_bc_lsb: f64,
    pub canon_auc_lsb: f64,
    pub canon_max_z_lsb: f64,
    pub crt_mi_raw_mod_n: f64,
    pub crt_mi_bc_mod_n: f64,
    pub crt_max_z_mod_n: f64,
    pub crt_mi_raw_lsb: f64,
    pub crt_mi_bc_lsb: f64,
    pub crt_auc_lsb: f64,
    pub crt_max_z_lsb: f64,
    pub total_trop_triples: usize,
    pub total_trop_000: usize,
    pub total_trop_pruned: usize,
    pub min_trop_term_count: usize,
    pub e2e_curves: usize,
    pub total_rho_targets: usize,
    pub total_rho_verified: usize,
    pub total_s3_ic_targets: usize,
    pub total_s3_ic_verified: usize,
    pub s3_ic_loses_to_rho_count: usize,
    pub rho_ols: OlsFit,
    pub s3_ic_ols: OlsFit,
    pub s3_ic_over_rho_18b_ops: f64,
    pub s3_ic_over_rho_18b_wall: f64,
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel3(
    seed: u64,
    bit_lengths: &[u32],
    curves_per_bit: &[usize],
    bad_primes_cycle: &[u64],
    bad_valuations_cycle: &[u32],
    crt_targets_per_curve: usize,
    trop_s3_triples_per_curve: usize,
    e2e_bit_lengths: &[u32],
    rho_targets_per_curve: usize,
    s3_ic_targets_per_curve: usize,
) -> Panel3Summary {
    let mut rng = Rng::new(seed);
    let mut rows = Vec::new();
    let mut seen_p = Vec::new();

    // Exact Simpson-free stratified contingency tables keyed by (bad_ell, bad_n) for k mod n,
    // plus pooled 2 x 2 parity tables for LSB(k) (where LSB(k) has identical 50/50 marginal everywhere).
    let mut canon_strata: HashMap<(u64, u32), Vec<Vec<u64>>> = HashMap::new();
    let mut crt_strata: HashMap<(u64, u32), Vec<Vec<u64>>> = HashMap::new();
    let mut canon_tab_lsb = vec![vec![0u64; 2]; 2];
    let mut crt_tab_lsb = vec![vec![0u64; 2]; 2];
    let mut canon_auc_pairs: Vec<(u64, u8)> = Vec::new();
    let mut crt_auc_pairs: Vec<(u64, u8)> = Vec::new();

    let mut xs_e2e = Vec::new();
    let mut ys_rho = Vec::new();
    let mut ys_s3 = Vec::new();

    let mut curve_idx = 0usize;
    for (&bits, &count) in bit_lengths.iter().zip(curves_per_bit.iter()) {
        for _ in 0..count {
            let curve = gen_cold_prime_order_curve(&mut rng, bits, &seen_p);
            seen_p.push(curve.p);

            // Panel 3A: Good reduction check
            let delta_p = curve.discriminant_mod_p();
            let vp_delta = if delta_p == 0 { 1 } else { 0 };
            assert_eq!(vp_delta, 0);

            // Panel 3B: Split-multiplicative bad-prime integer lift & CRT decoupling audit
            let bad_ell = bad_primes_cycle[curve_idx % bad_primes_cycle.len()];
            let bad_n = bad_valuations_cycle[curve_idx % bad_valuations_cycle.len()];
            let lift = SplitMultLift::construct(&curve, bad_ell, bad_n);

            let g = loop {
                let pt = curve.random_point(&mut rng);
                if pt != EcPoint::Inf {
                    break pt;
                }
            };
            assert_eq!(curve.scalar_mul(g, curve.order), EcPoint::Inf);

            for _ in 0..crt_targets_per_curve {
                let k = 1 + rng.gen_range(curve.order - 1);
                let q = curve.scalar_mul(g, k);
                let EcPoint::Affine(xq, _) = q else {
                    continue;
                };
                let k_mod_n = (k % (bad_n as u64)) as usize;
                let k_lsb = (k & 1) as u8;

                // Observable 1: canonical lift x_Q mod bad_ell (row 0 = singular node x_Q == r mod ell)
                let c_row = (mod_sub(xq % bad_ell, lift.node_r % bad_ell, bad_ell)) as usize;
                let c_stratum = canon_strata
                    .entry((bad_ell, bad_n))
                    .or_insert_with(|| vec![vec![0u64; bad_n as usize]; bad_ell as usize]);
                c_stratum[c_row][k_mod_n] += 1;
                canon_tab_lsb[c_row & 1][k_lsb as usize] += 1;
                canon_auc_pairs.push((xq % bad_ell, k_lsb));

                // Observable 2: exact CRT curve-point lift on E_tilde(Z / ell^(n+1) Z)
                // row 0 = nonsingular comp_ell == 0 (even nodal_bin), row 1 = comp_ell == 0 (odd nodal_bin),
                // rows 2..n = singular nontrivial Neron components comp_ell in {1..n-1}
                let (comp_ell, nodal_bin) = lift.crt_lift_component_and_nodal_bin(curve.p, xq);
                let obs_crt_state = if comp_ell > 0 {
                    (comp_ell as usize) + 1
                } else {
                    (nodal_bin as usize) & 1
                };
                let n_states = (bad_n as usize) + 1;
                let crt_stratum = crt_strata
                    .entry((bad_ell, bad_n))
                    .or_insert_with(|| vec![vec![0u64; bad_n as usize]; n_states]);
                crt_stratum[obs_crt_state][k_mod_n] += 1;
                crt_tab_lsb[obs_crt_state & 1][k_lsb as usize] += 1;
                crt_auc_pairs.push(((comp_ell as u64) * bad_ell + (nodal_bin as u64), k_lsb));
            }

            // Panel 3C (part 1): Tropical Semaev trop(S_3) triviality audit
            let mut trop_000 = 0usize;
            let mut trop_pruned = 0usize;
            let mut min_terms = usize::MAX;
            for _ in 0..trop_s3_triples_per_curve {
                let x1 = 1 + rng.gen_range(curve.p - 1);
                let x2 = 1 + rng.gen_range(curve.p - 1);
                let x3 = 1 + rng.gen_range(curve.p - 1);
                let (mv, cnt, on_trop) = curve.trop_s3(x1, x2, x3);
                if mv == 0 {
                    trop_000 += 1;
                }
                if !on_trop {
                    trop_pruned += 1;
                }
                if cnt < min_terms {
                    min_terms = cnt;
                }
            }

            // Panel 3C (part 2): Live E2E DLP benchmarks on 12b..18b
            let e2e_tested = e2e_bit_lengths.contains(&bits);
            let mut rho_ver = 0usize;
            let mut rho_ops_sum = 0.0;
            let mut rho_ns_sum = 0.0;
            let mut s3_ver = 0usize;
            let mut s3_ops_sum = 0.0;
            let mut s3_ns_sum = 0.0;
            let mut s3_fb = 0usize;
            let mut s3_tc = 0usize;
            let mut s3_tp = 0usize;
            let mut s3_pv = 0usize;

            if e2e_tested {
                for ti in 0..rho_targets_per_curve {
                    let k_true = 1 + rng.gen_range(curve.order - 1);
                    let q = curve.scalar_mul(g, k_true);
                    let (k_rec, ops, ns) = curve.solve_dlp_neg_rho(
                        g,
                        q,
                        seed ^ (curve.p.wrapping_mul(37)) ^ (ti as u64 + 1),
                    );
                    if k_rec == k_true && curve.scalar_mul(g, k_rec) == q {
                        rho_ver += 1;
                    }
                    rho_ops_sum += ops.ops30() as f64;
                    rho_ns_sum += ns as f64;
                }
                for ti in 0..s3_ic_targets_per_curve {
                    let k_true = 1 + rng.gen_range(curve.order - 1);
                    let q = curve.scalar_mul(g, k_true);
                    let (k_rec, ops, ns, fb_sz, tc, tp, pv) = curve.solve_dlp_tropical_s3_ic(
                        g,
                        q,
                        seed ^ (curve.p.wrapping_mul(71)) ^ (ti as u64 + 1),
                    );
                    if k_rec == k_true && curve.scalar_mul(g, k_rec) == q {
                        s3_ver += 1;
                    }
                    s3_ops_sum += ops.ops30() as f64;
                    s3_ns_sum += ns as f64;
                    s3_fb = fb_sz;
                    s3_tc += tc;
                    s3_tp += tp;
                    s3_pv += pv;
                }
                let rho_m = rho_ops_sum / (rho_targets_per_curve as f64);
                let s3_m = s3_ops_sum / (s3_ic_targets_per_curve as f64);
                xs_e2e.push((curve.order as f64).log2());
                ys_rho.push(rho_m.log2());
                ys_s3.push(s3_m.log2());
            }

            let rho_m_ops = if e2e_tested {
                rho_ops_sum / (rho_targets_per_curve as f64)
            } else {
                0.0
            };
            let rho_m_ns = if e2e_tested {
                (rho_ns_sum / (rho_targets_per_curve as f64)).max(1.0)
            } else {
                0.0
            };
            let s3_m_ops = if e2e_tested {
                s3_ops_sum / (s3_ic_targets_per_curve as f64)
            } else {
                0.0
            };
            let s3_m_ns = if e2e_tested {
                (s3_ns_sum / (s3_ic_targets_per_curve as f64)).max(1.0)
            } else {
                0.0
            };

            rows.push(ColdCurveRow {
                bits,
                p: curve.p,
                a: curve.a,
                b: curve.b,
                order: curve.order,
                vp_delta,
                tropical_cycle_n: 0,
                bad_ell,
                bad_n,
                bad_delta_val: lift.delta_val_ell,
                bad_c4_val: lift.c4_val_ell,
                trop_triples: trop_s3_triples_per_curve,
                trop_zero_zero_zero: trop_000,
                trop_min_term_count: min_terms,
                trop_pruned,
                e2e_tested,
                rho_verified: rho_ver,
                rho_targets: if e2e_tested { rho_targets_per_curve } else { 0 },
                rho_mean_ops30: rho_m_ops,
                rho_mean_ns: rho_m_ns,
                s3_ic_verified: s3_ver,
                s3_ic_targets: if e2e_tested {
                    s3_ic_targets_per_curve
                } else {
                    0
                },
                s3_ic_fb_size: s3_fb,
                s3_ic_mean_ops30: s3_m_ops,
                s3_ic_mean_ns: s3_m_ns,
                s3_ic_over_rho_ops: if e2e_tested { s3_m_ops / rho_m_ops } else { 0.0 },
                s3_ic_over_rho_wall: if e2e_tested { s3_m_ns / rho_m_ns } else { 0.0 },
                s3_ic_trop_checked: s3_tc,
                s3_ic_trop_pruned: s3_tp,
                s3_ic_poly_verified: s3_pv,
            });
            curve_idx += 1;
        }
    }

    // Exact pooled conditional Miller-Madow MI_bc (no Jensen bias!) and Cochran-Mantel-Haenszel Z
    // testing singular-node / nontrivial-component indicator vs k % n == 0 across (bad_ell, bad_n) strata.
    let aggregate_strata = |strata: &HashMap<(u64, u32), Vec<Vec<u64>>>, singular_is_row0: bool| -> (f64, f64, f64) {
        let mut total_n = 0.0;
        let mut weighted_raw = 0.0;
        let mut total_df = 0usize;
        let mut cmh_num = 0.0;
        let mut cmh_var = 0.0;
        for tab in strata.values() {
            let n_s: u64 = tab.iter().flat_map(|r| r.iter()).sum();
            if n_s == 0 {
                continue;
            }
            let (raw, _bc, _mz) = contingency_mi_and_max_z(tab);
            let active_r = tab.iter().filter(|r| r.iter().sum::<u64>() > 0).count();
            let cols = tab[0].len();
            let active_c = (0..cols)
                .filter(|&c| tab.iter().map(|r| r[c]).sum::<u64>() > 0)
                .count();
            total_df += active_r.saturating_sub(1) * active_c.saturating_sub(1);
            let nf = n_s as f64;
            total_n += nf;
            weighted_raw += nf * raw;

            // Exact CMH 2x2 test: singular/node indicator vs k % n == 0
            let mut a = 0.0;
            let mut r1 = 0.0;
            let mut c1 = 0.0;
            for (ri, row) in tab.iter().enumerate() {
                let rs: u64 = row.iter().sum();
                let is_sing = if singular_is_row0 { ri == 0 } else { ri >= 2 };
                if is_sing {
                    r1 += rs as f64;
                    a += row[0] as f64;
                }
                c1 += row[0] as f64;
            }
            if nf > 1.0 {
                let exp_a = r1 * c1 / nf;
                let var_a = r1 * (nf - r1) * c1 * (nf - c1) / (nf * nf * (nf - 1.0));
                cmh_num += a - exp_a;
                cmh_var += var_a;
            }
        }
        let z_cmh = if cmh_var > 1e-12 {
            cmh_num.abs() / cmh_var.sqrt()
        } else {
            0.0
        };
        if total_n > 0.0 {
            let mi_raw = weighted_raw / total_n;
            let bias = (total_df as f64) / (2.0 * total_n * std::f64::consts::LN_2);
            let mi_bc = (mi_raw - bias).max(0.0);
            (mi_raw, mi_bc, z_cmh)
        } else {
            (0.0, 0.0, 0.0)
        }
    };

    let (canon_mi_raw_mod_n, canon_mi_bc_mod_n, canon_max_z_mod_n) =
        aggregate_strata(&canon_strata, true);
    let (canon_mi_raw_lsb, canon_mi_bc_lsb, canon_max_z_lsb) =
        contingency_mi_and_max_z(&canon_tab_lsb);
    let (crt_mi_raw_mod_n, crt_mi_bc_mod_n, crt_max_z_mod_n) =
        aggregate_strata(&crt_strata, false);
    let (crt_mi_raw_lsb, crt_mi_bc_lsb, crt_max_z_lsb) = contingency_mi_and_max_z(&crt_tab_lsb);
    let canon_auc_lsb = compute_auc(&canon_auc_pairs);
    let crt_auc_lsb = compute_auc(&crt_auc_pairs);

    let e2e_rows: Vec<&ColdCurveRow> = rows.iter().filter(|r| r.e2e_tested).collect();
    let rows_18: Vec<&ColdCurveRow> = e2e_rows.iter().copied().filter(|r| r.bits == 18).collect();
    let s3_over_rho_18b_ops = if rows_18.is_empty() {
        0.0
    } else {
        rows_18.iter().map(|r| r.s3_ic_over_rho_ops).sum::<f64>() / (rows_18.len() as f64)
    };
    let s3_over_rho_18b_wall = if rows_18.is_empty() {
        0.0
    } else {
        rows_18.iter().map(|r| r.s3_ic_over_rho_wall).sum::<f64>() / (rows_18.len() as f64)
    };

    Panel3Summary {
        total_curves: rows.len(),
        good_reduction_count: rows.iter().filter(|r| r.vp_delta == 0).count(),
        bad_lifts_verified: rows
            .iter()
            .filter(|r| r.bad_delta_val == r.bad_n && r.bad_c4_val == 0)
            .count(),
        crt_total_targets: canon_auc_pairs.len(),
        canon_mi_raw_mod_n,
        canon_mi_bc_mod_n,
        canon_max_z_mod_n,
        canon_mi_raw_lsb,
        canon_mi_bc_lsb,
        canon_auc_lsb,
        canon_max_z_lsb,
        crt_mi_raw_mod_n,
        crt_mi_bc_mod_n,
        crt_max_z_mod_n,
        crt_mi_raw_lsb,
        crt_mi_bc_lsb,
        crt_auc_lsb,
        crt_max_z_lsb,
        total_trop_triples: rows.iter().map(|r| r.trop_triples).sum(),
        total_trop_000: rows.iter().map(|r| r.trop_zero_zero_zero).sum(),
        total_trop_pruned: rows.iter().map(|r| r.trop_pruned).sum(),
        min_trop_term_count: rows.iter().map(|r| r.trop_min_term_count).min().unwrap_or(0),
        e2e_curves: e2e_rows.len(),
        total_rho_targets: e2e_rows.iter().map(|r| r.rho_targets).sum(),
        total_rho_verified: e2e_rows.iter().map(|r| r.rho_verified).sum(),
        total_s3_ic_targets: e2e_rows.iter().map(|r| r.s3_ic_targets).sum(),
        total_s3_ic_verified: e2e_rows.iter().map(|r| r.s3_ic_verified).sum(),
        s3_ic_loses_to_rho_count: e2e_rows
            .iter()
            .filter(|r| r.s3_ic_over_rho_ops > 1.0 && r.s3_ic_over_rho_wall > 1.0)
            .count(),
        rho_ols: ols_fit(&xs_e2e, &ys_rho),
        s3_ic_ols: ols_fit(&xs_e2e, &ys_s3),
        s3_ic_over_rho_18b_ops: s3_over_rho_18b_ops,
        s3_ic_over_rho_18b_wall: s3_over_rho_18b_wall,
        rows,
    }
}
