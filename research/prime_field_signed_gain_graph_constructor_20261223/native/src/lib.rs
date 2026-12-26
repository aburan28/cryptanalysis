#![forbid(unsafe_code)]

pub mod panel1_known_label;
pub mod panel2_zaslavsky;
pub mod panel3_2lp_percolation;
pub mod poly_index;
pub mod signed_graph;

/// Deterministic domain-keyed SplitMix64 PRNG.
#[derive(Clone, Copy, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn from_domain(master: u64, domain: u64, tag1: u64, tag2: u64) -> Self {
        let mut s = Self::new(master ^ domain);
        let _ = s.next_u64();
        s.state = s.state.wrapping_add(tag1.wrapping_mul(0x9E37_79B9_7F4A_7C15));
        let _ = s.next_u64();
        s.state = s.state.wrapping_add(tag2.wrapping_mul(0xBF58_476D_1CE4_E5B9));
        let _ = s.next_u64();
        s
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn next_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0, "SplitMix64 bound must be positive");
        self.next_u64() % bound
    }
}

/// Complete charged operation counter across F_p, F_r, and table/graph structures.
#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fp_mul: u64,
    pub fp_sqr: u64,
    pub fp_inv: u64,
    pub fp_add: u64,
    pub fr_mul: u64,
    pub fr_inv: u64,
    pub fr_add: u64,
    pub table_ops: u64,
    pub ec_adds: u64,
}

impl OpCounter {
    pub fn ops30(&self) -> u64 {
        self.fp_mul
            .saturating_add(self.fp_sqr)
            .saturating_add(self.fp_inv.saturating_mul(30))
            .saturating_add(self.fr_mul)
            .saturating_add(self.fr_inv.saturating_mul(30))
            .saturating_add(self.table_ops)
    }

    pub fn merge(&mut self, other: &Self) {
        self.fp_mul += other.fp_mul;
        self.fp_sqr += other.fp_sqr;
        self.fp_inv += other.fp_inv;
        self.fp_add += other.fp_add;
        self.fr_mul += other.fr_mul;
        self.fr_inv += other.fr_inv;
        self.fr_add += other.fr_add;
        self.table_ops += other.table_ops;
        self.ec_adds += other.ec_adds;
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = a + b;
    if s >= m { s - m } else { s }
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b { a - b } else { a + m - b }
}

#[inline]
pub fn mod_neg(a: u64, m: u64) -> u64 {
    if a == 0 { 0 } else { m - (a % m) }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64, ops: &mut OpCounter, is_fr: bool) -> u64 {
    base %= m;
    let mut acc = 1u64 % m;
    const MAX_BITS: usize = 64;
    for _ in 0..MAX_BITS {
        if exp == 0 {
            break;
        }
        if (exp & 1) != 0 {
            acc = mod_mul(acc, base, m);
            if is_fr {
                ops.fr_mul += 1;
            } else {
                ops.fp_mul += 1;
            }
        }
        exp >>= 1;
        if exp != 0 {
            base = mod_mul(base, base, m);
            if is_fr {
                ops.fr_mul += 1;
            } else {
                ops.fp_sqr += 1;
            }
        }
    }
    acc
}

/// Extended Euclidean modular inverse (panics if not invertible).
pub fn mod_inv(a: u64, m: u64, ops: &mut OpCounter, is_fr: bool) -> u64 {
    if is_fr {
        ops.fr_inv += 1;
    } else {
        ops.fp_inv += 1;
    }
    let a_rem = (a % m) as i128;
    assert!(a_rem != 0, "mod_inv of zero modulo {m}");
    let m_i = m as i128;
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m_i, a_rem);
    const MAX_EUCLID_STEPS: usize = 128;
    for _ in 0..MAX_EUCLID_STEPS {
        if new_r == 0 {
            break;
        }
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert_eq!(r, 1, "mod_inv non-coprime {a} mod {m}");
    if t < 0 {
        t += m_i;
    }
    t as u64
}

/// Montgomery batch inversion over F_p for non-zero slice elements (zeros map to 0).
pub fn batch_inv_fp(vals: &[u64], p: u64, ops: &mut OpCounter) -> Vec<u64> {
    let n = vals.len();
    let mut out = vec![0u64; n];
    let mut prefix = Vec::with_capacity(n);
    let mut acc = 1u64;
    let mut nz_indices = Vec::with_capacity(n);
    for (idx, &v) in vals.iter().enumerate() {
        let vr = v % p;
        if vr != 0 {
            prefix.push(acc);
            nz_indices.push(idx);
            if nz_indices.len() > 1 {
                ops.fp_mul += 1;
            }
            acc = mod_mul(acc, vr, p);
        }
    }
    if nz_indices.is_empty() {
        return out;
    }
    let mut inv_acc = mod_inv(acc, p, ops, false);
    for k in (0..nz_indices.len()).rev() {
        let idx = nz_indices[k];
        let vr = vals[idx] % p;
        if k > 0 {
            ops.fp_mul += 2;
            out[idx] = mod_mul(inv_acc, prefix[k], p);
            inv_acc = mod_mul(inv_acc, vr, p);
        } else {
            out[idx] = inv_acc;
        }
    }
    out
}

/// Canonical Tonelli-Shanks square root mod odd prime `p`, returning `Some(min(y, p - y))`.
pub fn tonelli_shanks(n: u64, p: u64, ops: &mut OpCounter) -> Option<u64> {
    let nr = n % p;
    if nr == 0 {
        return Some(0);
    }
    let euler = mod_pow(nr, (p - 1) / 2, p, ops, false);
    if euler != 1 {
        return None;
    }
    if p % 4 == 3 {
        let y = mod_pow(nr, (p + 1) / 4, p, ops, false);
        return Some(y.min(p - y));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    const MAX_TWOS: usize = 64;
    for _ in 0..MAX_TWOS {
        if (q & 1) == 0 {
            q >>= 1;
            s += 1;
        } else {
            break;
        }
    }
    let mut z = 2u64;
    const MAX_Z_SEARCH: usize = 256;
    for _ in 0..MAX_Z_SEARCH {
        if mod_pow(z, (p - 1) / 2, p, ops, false) == p - 1 {
            break;
        }
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p, ops, false);
    let mut t = mod_pow(nr, q, p, ops, false);
    let mut r = mod_pow(nr, q.div_ceil(2), p, ops, false);
    const MAX_TS_LOOPS: usize = 64;
    for _ in 0..MAX_TS_LOOPS {
        if t == 1 {
            return Some(r.min(p - r));
        }
        let mut i = 1u32;
        let mut tmp = mod_mul(t, t, p);
        ops.fp_sqr += 1;
        for _ in 1..MAX_TS_LOOPS {
            if tmp == 1 {
                break;
            }
            tmp = mod_mul(tmp, tmp, p);
            ops.fp_sqr += 1;
            i += 1;
        }
        let shift = m.saturating_sub(i + 1);
        let b = mod_pow(c, 1u64 << shift, p, ops, false);
        m = i;
        c = mod_mul(b, b, p);
        ops.fp_sqr += 1;
        t = mod_mul(t, c, p);
        ops.fp_mul += 1;
        r = mod_mul(r, b, p);
        ops.fp_mul += 1;
    }
    None
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum AffinePoint {
    Infinity,
    Finite(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub generator: AffinePoint,
}

impl CurveFp {
    pub fn new(p: u64, a: u64, b: u64, r: u64, gx: u64, gy: u64) -> Self {
        let c = Self {
            p,
            a: a % p,
            b: b % p,
            r,
            generator: AffinePoint::Finite(gx % p, gy % p),
        };
        assert!(c.is_on_curve(c.generator), "generator off curve p={p}");
        c
    }

    pub fn is_on_curve(&self, pt: AffinePoint) -> bool {
        match pt {
            AffinePoint::Infinity => true,
            AffinePoint::Finite(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let ax = mod_mul(self.a, x, self.p);
                let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: AffinePoint) -> AffinePoint {
        match pt {
            AffinePoint::Infinity => AffinePoint::Infinity,
            AffinePoint::Finite(x, y) => AffinePoint::Finite(x, mod_neg(y, self.p)),
        }
    }

    pub fn lift_x(&self, x: u64, ops: &mut OpCounter) -> Option<AffinePoint> {
        let xr = x % self.p;
        let x2 = mod_mul(xr, xr, self.p);
        let x3 = mod_mul(x2, xr, self.p);
        let ax = mod_mul(self.a, xr, self.p);
        ops.fp_sqr += 1;
        ops.fp_mul += 2;
        ops.fp_add += 2;
        let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
        tonelli_shanks(rhs, self.p, ops).map(|y| AffinePoint::Finite(xr, y))
    }

    pub fn add(&self, p1: AffinePoint, p2: AffinePoint, ops: &mut OpCounter) -> AffinePoint {
        match (p1, p2) {
            (AffinePoint::Infinity, q) => q,
            (p, AffinePoint::Infinity) => p,
            (AffinePoint::Finite(x1, y1), AffinePoint::Finite(x2, y2)) => {
                ops.ec_adds += 1;
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return AffinePoint::Infinity;
                    }
                    let x1_sq = mod_mul(x1, x1, self.p);
                    let num = mod_add(mod_mul(3 % self.p, x1_sq, self.p), self.a, self.p);
                    let den = mod_inv(mod_add(y1, y1, self.p), self.p, ops, false);
                    let lam = mod_mul(num, den, self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    ops.fp_sqr += 2;
                    ops.fp_mul += 3;
                    ops.fp_add += 6;
                    AffinePoint::Finite(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_inv(mod_sub(x2, x1, self.p), self.p, ops, false);
                    let lam = mod_mul(num, den, self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    ops.fp_sqr += 1;
                    ops.fp_mul += 2;
                    ops.fp_add += 5;
                    AffinePoint::Finite(x3, y3)
                }
            }
        }
    }

    /// Montgomery-batched affine addition of `lhs[k] + rhs[k]`.
    pub fn batch_add(
        &self,
        lhs: &[AffinePoint],
        rhs: &[AffinePoint],
        ops: &mut OpCounter,
    ) -> Vec<AffinePoint> {
        assert_eq!(lhs.len(), rhs.len());
        let n = lhs.len();
        let mut dx = vec![0u64; n];
        for k in 0..n {
            if let (AffinePoint::Finite(x1, _), AffinePoint::Finite(x2, _)) = (lhs[k], rhs[k])
                && x1 != x2
            {
                dx[k] = mod_sub(x2, x1, self.p);
                ops.fp_add += 1;
            }
        }
        let inv_dx = batch_inv_fp(&dx, self.p, ops);
        let mut out = Vec::with_capacity(n);
        for k in 0..n {
            if inv_dx[k] != 0
                && let (AffinePoint::Finite(x1, y1), AffinePoint::Finite(x2, y2)) = (lhs[k], rhs[k])
            {
                ops.ec_adds += 1;
                let dy = mod_sub(y2, y1, self.p);
                let lam = mod_mul(dy, inv_dx[k], self.p);
                let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                ops.fp_sqr += 1;
                ops.fp_mul += 2;
                ops.fp_add += 4;
                out.push(AffinePoint::Finite(x3, y3));
            } else {
                out.push(self.add(lhs[k], rhs[k], ops));
            }
        }
        out
    }

    pub fn scalar_mul(&self, mut k: u64, mut pt: AffinePoint, ops: &mut OpCounter) -> AffinePoint {
        k %= self.r;
        let mut acc = AffinePoint::Infinity;
        const MAX_SCALAR_BITS: usize = 64;
        for _ in 0..MAX_SCALAR_BITS {
            if k == 0 {
                break;
            }
            if (k & 1) != 0 {
                acc = self.add(acc, pt, ops);
            }
            k >>= 1;
            if k != 0 {
                pt = self.add(pt, pt, ops);
            }
        }
        acc
    }

    pub fn lin_comb(&self, a: u64, b: u64, q: AffinePoint, ops: &mut OpCounter) -> AffinePoint {
        let ap = self.scalar_mul(a, self.generator, ops);
        let bq = self.scalar_mul(b, q, ops);
        self.add(ap, bq, ops)
    }
}

/// Cold W = 16 Montgomery-batched cycle-free Pollard rho baseline (`O(1)` memory: 256-slot DP ring).
#[derive(Clone, Copy, Debug)]
pub struct RhoResult {
    pub x_recovered: u64,
    pub steps: u64,
    pub ops: OpCounter,
}

pub fn cyclefree_pollard_rho(curve: &CurveFp, target_q: AffinePoint, seed: u64) -> RhoResult {
    const W: usize = 16;
    const R_PARTITIONS: usize = 16;
    const DP_RING_SLOTS: usize = 256;
    const MAX_ATTEMPTS: usize = 8;

    let mut ops = OpCounter::default();
    if target_q == AffinePoint::Infinity {
        return RhoResult {
            x_recovered: 0,
            steps: 0,
            ops,
        };
    }
    if target_q == curve.generator {
        return RhoResult {
            x_recovered: 1,
            steps: 0,
            ops,
        };
    }

    let r = curve.r;
    let dp_bits = ((64 - r.leading_zeros()) / 2).saturating_sub(5).clamp(1, 6);
    let dp_mask = (1u64 << dp_bits) - 1;
    let max_batches_per_attempt = ((r as f64).sqrt() as usize).saturating_mul(16).max(256);

    for attempt in 0..MAX_ATTEMPTS {
        let mut rng = SplitMix64::new(seed ^ ((attempt as u64).wrapping_mul(0xD1B5_4A32_D192_ED03)));

        // Build small multiples [1..=32]G and [1..=32]Q iteratively using Montgomery batching
        // instead of 32 unbatched double-and-add scalar multiplications!
        let mut g_mults = Vec::with_capacity(32);
        let mut q_mults = Vec::with_capacity(32);
        let mut cg = curve.generator;
        let mut cq = target_q;
        for k in 0..4 {
            g_mults.push(cg);
            q_mults.push(cq);
            if k < 3 {
                cg = curve.add(cg, curve.generator, &mut ops);
                cq = curve.add(cq, target_q, &mut ops);
            }
        }
        let g4 = g_mults[3];
        let q4 = q_mults[3];
        for _ in 0..7 {
            let start = g_mults.len() - 4;
            let next_g = curve.batch_add(&g_mults[start..start + 4], &[g4; 4], &mut ops);
            let next_q = curve.batch_add(&q_mults[start..start + 4], &[q4; 4], &mut ops);
            g_mults.extend(next_g);
            q_mults.extend(next_q);
        }

        // Batched construction of 16 r-adding partition steps + 16 initial walkers in ONE batch_add!
        let mut init_lhs = Vec::with_capacity(R_PARTITIONS + W);
        let mut init_rhs = Vec::with_capacity(R_PARTITIONS + W);
        let mut step_a = [0u64; R_PARTITIONS];
        let mut step_b = [0u64; R_PARTITIONS];
        for s in 0..R_PARTITIONS {
            let gi = rng.next_range(32) as usize;
            let qi = rng.next_range(32) as usize;
            step_a[s] = (gi + 1) as u64;
            step_b[s] = (qi + 1) as u64;
            init_lhs.push(g_mults[gi]);
            init_rhs.push(q_mults[qi]);
        }
        let mut wa = [0u64; W];
        let mut wb = [0u64; W];
        let mut prev_x = [u64::MAX; W];
        for w in 0..W {
            let gi = rng.next_range(32) as usize;
            let qi = rng.next_range(32) as usize;
            let neg_q = (rng.next_u64() & 1) != 0;
            wa[w] = (gi + 1) as u64;
            wb[w] = if neg_q {
                mod_neg((qi + 1) as u64, r)
            } else {
                (qi + 1) as u64
            };
            init_lhs.push(g_mults[gi]);
            init_rhs.push(if neg_q {
                curve.neg(q_mults[qi])
            } else {
                q_mults[qi]
            });
        }
        let init_pts = curve.batch_add(&init_lhs, &init_rhs, &mut ops);
        let step_pts = init_pts[..R_PARTITIONS].to_vec();
        let mut walkers = init_pts[R_PARTITIONS..].to_vec();

        // Fixed O(1) 256-slot 4-probe distinguished-point cache
        let mut dp_x = [u64::MAX; DP_RING_SLOTS];
        let mut dp_y = [0u64; DP_RING_SLOTS];
        let mut dp_a = [0u64; DP_RING_SLOTS];
        let mut dp_b = [0u64; DP_RING_SLOTS];

        let mut steps = 0u64;
        for _ in 0..max_batches_per_attempt {
            let mut add_rhs = Vec::with_capacity(W);
            for w in 0..W {
                match walkers[w] {
                    AffinePoint::Infinity => {
                        if wb[w] != 0 {
                            let inv_b = mod_inv(wb[w], r, &mut ops, true);
                            let x_cand = mod_mul(mod_neg(wa[w], r), inv_b, r);
                            ops.fr_mul += 1;
                            if curve.scalar_mul(x_cand, curve.generator, &mut ops) == target_q {
                                return RhoResult {
                                    x_recovered: x_cand,
                                    steps,
                                    ops,
                                };
                            }
                        }
                        let gi = rng.next_range(32) as usize;
                        let qi = rng.next_range(32) as usize;
                        walkers[w] = curve.add(g_mults[gi], q_mults[qi], &mut ops);
                        wa[w] = (gi + 1) as u64;
                        wb[w] = (qi + 1) as u64;
                        add_rhs.push(step_pts[0]);
                    }
                    AffinePoint::Finite(x, _) => {
                        let mut idx = (x.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 58) as usize
                            & (R_PARTITIONS - 1);
                        if let AffinePoint::Finite(sx, _) = step_pts[idx]
                            && (sx == x || sx == prev_x[w])
                        {
                            idx = (idx + 1) & (R_PARTITIONS - 1);
                        }
                        prev_x[w] = x;
                        wa[w] = mod_add(wa[w], step_a[idx], r);
                        wb[w] = mod_add(wb[w], step_b[idx], r);
                        ops.fr_add += 2;
                        add_rhs.push(step_pts[idx]);
                    }
                }
            }

            walkers = curve.batch_add(&walkers, &add_rhs, &mut ops);
            steps += W as u64;

            for w in 0..W {
                if let AffinePoint::Finite(x, y) = walkers[w]
                    && (x & dp_mask) == 0
                {
                    let base_slot = (x.wrapping_mul(0xBF58_476D_1CE4_E5B9) >> 56) as usize
                        & (DP_RING_SLOTS - 1);
                    let mut inserted = false;
                    for probe in 0..4 {
                        let slot = (base_slot + probe) & (DP_RING_SLOTS - 1);
                        ops.table_ops += 1;
                        if dp_x[slot] == u64::MAX {
                            dp_x[slot] = x;
                            dp_y[slot] = y;
                            dp_a[slot] = wa[w];
                            dp_b[slot] = wb[w];
                            inserted = true;
                            break;
                        }
                        if dp_x[slot] == x {
                            let same_y = dp_y[slot] == y;
                            let da = if same_y {
                                mod_sub(wa[w], dp_a[slot], r)
                            } else {
                                mod_add(wa[w], dp_a[slot], r)
                            };
                            let db = if same_y {
                                mod_sub(dp_b[slot], wb[w], r)
                            } else {
                                mod_neg(mod_add(wb[w], dp_b[slot], r), r)
                            };
                            ops.fr_add += 2;
                            if db != 0 {
                                let inv_db = mod_inv(db, r, &mut ops, true);
                                let x_cand = mod_mul(da, inv_db, r);
                                ops.fr_mul += 1;
                                if curve.scalar_mul(x_cand, curve.generator, &mut ops) == target_q {
                                    return RhoResult {
                                        x_recovered: x_cand,
                                        steps,
                                        ops,
                                    };
                                }
                            }
                            inserted = true;
                            break;
                        }
                    }
                    if !inserted {
                        dp_x[base_slot] = x;
                        dp_y[base_slot] = y;
                        dp_a[base_slot] = wa[w];
                        dp_b[base_slot] = wb[w];
                    }
                }
            }
        }
    }
    panic!("cyclefree_pollard_rho exceeded MAX_ATTEMPTS without collision");
}

/// Dense Gaussian elimination over F_r solving `sum_{j < ncols} row[j] * z_j = rhs_a + rhs_b * x_secret (mod r)`
/// OR eliminating the `ncols` factor-base unknowns to produce a pure `(alpha, beta)` zero-relation
/// `alpha * P + beta * Q = O` with `beta != 0 mod r`, returning `Some(x_secret)`.
pub struct HomogeneousEliminator {
    pub r: u64,
    pub ncols: usize,
    pivots: Vec<Option<(Vec<u64>, u64, u64)>>,
}

impl HomogeneousEliminator {
    pub fn new(ncols: usize, r: u64) -> Self {
        Self {
            r,
            ncols,
            pivots: vec![None; ncols],
        }
    }

    pub fn rank(&self) -> usize {
        self.pivots.iter().filter(|p| p.is_some()).count()
    }

    /// Insert relation `sum_{j=0..ncols-1} coeffs[j] * FB_j = [a]P + [b]Q`.
    /// When all `FB_j` coefficients reduce to 0, residual `0 = [a']P + [b']Q` yields `x = -a' / b' mod r` if `b' != 0`.
    pub fn insert_and_try_solve(
        &mut self,
        mut coeffs: Vec<u64>,
        mut a: u64,
        mut b: u64,
        ops: &mut OpCounter,
    ) -> Option<u64> {
        let r = self.r;
        assert_eq!(coeffs.len(), self.ncols);
        a %= r;
        b %= r;
        for col in 0..self.ncols {
            let c = coeffs[col] % r;
            coeffs[col] = c;
            if c == 0 {
                continue;
            }
            if let Some((ref piv_row, piv_a, piv_b)) = self.pivots[col] {
                for j in col..self.ncols {
                    let pv = piv_row[j];
                    if pv != 0 {
                        let sub = mod_mul(c, pv, r);
                        coeffs[j] = mod_sub(coeffs[j], sub, r);
                        ops.fr_mul += 1;
                        ops.fr_add += 1;
                    }
                }
                a = mod_sub(a, mod_mul(c, piv_a, r), r);
                b = mod_sub(b, mod_mul(c, piv_b, r), r);
                ops.fr_mul += 2;
                ops.fr_add += 2;
            } else {
                let inv_c = mod_inv(c, r, ops, true);
                for val in coeffs.iter_mut().skip(col) {
                    if *val != 0 {
                        *val = mod_mul(*val, inv_c, r);
                        ops.fr_mul += 1;
                    }
                }
                a = mod_mul(a, inv_c, r);
                b = mod_mul(b, inv_c, r);
                ops.fr_mul += 2;
                self.pivots[col] = Some((coeffs, a, b));
                return None;
            }
        }
        // Zero row on FB columns: 0 = [a]P + [b]Q
        if b != 0 {
            let inv_b = mod_inv(b, r, ops, true);
            let x_cand = mod_mul(mod_neg(a, r), inv_b, r);
            ops.fr_mul += 1;
            Some(x_cand)
        } else {
            None
        }
    }
}
