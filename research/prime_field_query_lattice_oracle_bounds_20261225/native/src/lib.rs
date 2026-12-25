#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

// ============================================================================
// Deterministic PRNG (SplitMix64) & Statistics
// ============================================================================

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, lo: u64, hi: u64) -> u64 {
        assert!(lo < hi, "invalid range");
        let span = hi - lo;
        lo + (self.next_u64() % span)
    }
}

pub fn ols_loglog_slope(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    if xs.len() < 2 {
        return (0.0, 0.0);
    }
    let lx: Vec<f64> = xs.iter().map(|v| v.ln()).collect();
    let ly: Vec<f64> = ys.iter().map(|v| v.ln()).collect();
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..xs.len() {
        let dx = lx[i] - mx;
        let dy = ly[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    if sxx <= 0.0 {
        return (0.0, 0.0);
    }
    let slope = sxy / sxx;
    let r2 = if syy > 0.0 {
        (sxy * sxy) / (sxx * syy)
    } else {
        1.0
    };
    (slope, r2)
}

// ============================================================================
// Prime Field F_p Arithmetic & Operation Counter
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub group_ops: u64,
    pub fp_mul: u64,
    pub fp_sqr: u64,
    pub fp_inv: u64,
}

impl OpCounter {
    pub fn ops30(&self) -> u64 {
        self.fp_mul + self.fp_sqr + 30 * self.fp_inv
    }

    pub fn add_assign(&mut self, other: &OpCounter) {
        self.group_ops += other.group_ops;
        self.fp_mul += other.fp_mul;
        self.fp_sqr += other.fp_sqr;
        self.fp_inv += other.fp_inv;
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (p as u128)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul(res, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    if a == 0 || p <= 1 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = (a % p) as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += p as i128;
    }
    Some(t as u64)
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &s in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == s {
            return true;
        }
        if n.is_multiple_of(s) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    let bases = [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    'outer: for &a in &bases {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let a = n % p;
    if a == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(a);
    }
    if mod_pow(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(a, q, p);
    let mut r = mod_pow(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = mod_mul(t, t, p);
        while tmp != 1 {
            tmp = mod_mul(tmp, tmp, p);
            i += 1;
            if i >= m {
                return None;
            }
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r)
}

// ============================================================================
// Short Weierstrass Elliptic Curve E(F_p): y^2 = x^3 + a*x + b
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Pt {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl Pt {
    pub const INF: Pt = Pt {
        x: 0,
        y: 0,
        inf: true,
    };

    pub fn affine(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub j_inv: u64,
    pub gen: Pt,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Pt) -> bool {
        if pt.inf {
            return true;
        }
        let lhs = mod_mul(pt.y, pt.y, self.p);
        let x2 = mod_mul(pt.x, pt.x, self.p);
        let x3 = mod_mul(x2, pt.x, self.p);
        let ax = mod_mul(self.a, pt.x, self.p);
        let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
        lhs == rhs
    }

    pub fn neg(&self, pt: Pt) -> Pt {
        if pt.inf || pt.y == 0 {
            pt
        } else {
            Pt::affine(pt.x, self.p - pt.y)
        }
    }

    pub fn add_counted(&self, p1: Pt, p2: Pt, ctr: &mut OpCounter) -> Pt {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        ctr.group_ops += 1;
        if p1.x == p2.x {
            if p1.y != p2.y || p1.y == 0 {
                return Pt::INF;
            }
            let x2 = mod_mul(p1.x, p1.x, self.p);
            ctr.fp_sqr += 1;
            let num = mod_add(mod_mul(3, x2, self.p), self.a, self.p);
            let den = mod_add(p1.y, p1.y, self.p);
            let inv = match mod_inv(den, self.p) {
                Some(v) => v,
                None => return Pt::INF,
            };
            ctr.fp_inv += 1;
            let lam = mod_mul(num, inv, self.p);
            ctr.fp_mul += 1;
            let lam2 = mod_mul(lam, lam, self.p);
            ctr.fp_sqr += 1;
            let x3 = mod_sub(mod_sub(lam2, p1.x, self.p), p1.x, self.p);
            let dx = mod_sub(p1.x, x3, self.p);
            let y3 = mod_sub(mod_mul(lam, dx, self.p), p1.y, self.p);
            ctr.fp_mul += 1;
            return Pt::affine(x3, y3);
        }
        let dy = mod_sub(p2.y, p1.y, self.p);
        let dx = mod_sub(p2.x, p1.x, self.p);
        let inv = match mod_inv(dx, self.p) {
            Some(v) => v,
            None => return Pt::INF,
        };
        ctr.fp_inv += 1;
        let lam = mod_mul(dy, inv, self.p);
        ctr.fp_mul += 1;
        let lam2 = mod_mul(lam, lam, self.p);
        ctr.fp_sqr += 1;
        let x3 = mod_sub(mod_sub(lam2, p1.x, self.p), p2.x, self.p);
        let y3 = mod_sub(mod_mul(lam, mod_sub(p1.x, x3, self.p), self.p), p1.y, self.p);
        ctr.fp_mul += 1;
        Pt::affine(x3, y3)
    }

    pub fn add(&self, p1: Pt, p2: Pt) -> Pt {
        let mut dummy = OpCounter::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn mul_counted(&self, mut base: Pt, mut k: u64, ctr: &mut OpCounter) -> Pt {
        let mut acc = Pt::INF;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_counted(acc, base, ctr);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_counted(base, base, ctr);
            }
        }
        acc
    }

    pub fn mul(&self, base: Pt, k: u64) -> Pt {
        let mut dummy = OpCounter::default();
        self.mul_counted(base, k, &mut dummy)
    }

    /// Batched Montgomery affine addition: computes `a[i] + b[i]` for all `i` using 1 inversion.
    pub fn batch_add_counted(&self, a: &[Pt], b: &[Pt], out: &mut [Pt], ctr: &mut OpCounter) {
        let w = a.len();
        debug_assert_eq!(w, b.len());
        debug_assert_eq!(w, out.len());
        let mut dens = Vec::with_capacity(w);
        let mut nums = Vec::with_capacity(w);
        let mut kind = Vec::with_capacity(w); // 0=trivial/inf, 1=add, 2=double
        for i in 0..w {
            let p1 = a[i];
            let p2 = b[i];
            if p1.inf {
                out[i] = p2;
                dens.push(1);
                nums.push(0);
                kind.push(0u8);
            } else if p2.inf {
                out[i] = p1;
                dens.push(1);
                nums.push(0);
                kind.push(0u8);
            } else if p1.x == p2.x {
                if p1.y != p2.y || p1.y == 0 {
                    out[i] = Pt::INF;
                    dens.push(1);
                    nums.push(0);
                    kind.push(0u8);
                } else {
                    let x2 = mod_mul(p1.x, p1.x, self.p);
                    ctr.fp_sqr += 1;
                    let num = mod_add(mod_mul(3, x2, self.p), self.a, self.p);
                    let den = mod_add(p1.y, p1.y, self.p);
                    nums.push(num);
                    dens.push(den);
                    kind.push(2u8);
                }
            } else {
                let dy = mod_sub(p2.y, p1.y, self.p);
                let dx = mod_sub(p2.x, p1.x, self.p);
                nums.push(dy);
                dens.push(dx);
                kind.push(1u8);
            }
        }
        let mut active_idx = Vec::with_capacity(w);
        for (i, &k) in kind.iter().enumerate() {
            if k != 0 {
                active_idx.push(i);
            }
        }
        if active_idx.is_empty() {
            return;
        }
        let m = active_idx.len();
        let mut pref = vec![1u64; m];
        pref[0] = dens[active_idx[0]];
        for j in 1..m {
            pref[j] = mod_mul(pref[j - 1], dens[active_idx[j]], self.p);
            ctr.fp_mul += 1;
        }
        let mut inv_acc = mod_inv(pref[m - 1], self.p).unwrap_or(0);
        ctr.fp_inv += 1;
        let mut invs = vec![0u64; m];
        for j in (1..m).rev() {
            invs[j] = mod_mul(inv_acc, pref[j - 1], self.p);
            inv_acc = mod_mul(inv_acc, dens[active_idx[j]], self.p);
            ctr.fp_mul += 2;
        }
        invs[0] = inv_acc;
        for (j, &i) in active_idx.iter().enumerate() {
            ctr.group_ops += 1;
            let p1 = a[i];
            let p2 = b[i];
            let lam = mod_mul(nums[i], invs[j], self.p);
            ctr.fp_mul += 1;
            let lam2 = mod_mul(lam, lam, self.p);
            ctr.fp_sqr += 1;
            let x3 = mod_sub(mod_sub(lam2, p1.x, self.p), p2.x, self.p);
            let y3 = mod_sub(mod_mul(lam, mod_sub(p1.x, x3, self.p), self.p), p1.y, self.p);
            ctr.fp_mul += 1;
            out[i] = Pt::affine(x3, y3);
        }
    }

    /// Exact Semaev summation polynomial S_3(x1, x2, x3) mod p for Short Weierstrass E(F_p).
    pub fn semaev_s3(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.p;
        let s = mod_add(x1, x2, p);
        let t = mod_mul(x1, x2, p);
        let diff = mod_sub(x1, x2, p);
        let diff2 = mod_mul(diff, diff, p);
        let x3_2 = mod_mul(x3, x3, p);
        let term1 = mod_mul(diff2, x3_2, p);

        let ta = mod_add(t, self.a, p);
        let b2 = mod_add(self.b, self.b, p);
        let inner = mod_add(mod_mul(s, ta, p), b2, p);
        let term2 = mod_mul(mod_add(inner, inner, p), x3, p);

        let tma = mod_sub(t, self.a, p);
        let tma2 = mod_mul(tma, tma, p);
        let b4 = mod_add(b2, b2, p);
        let term3 = mod_sub(tma2, mod_mul(b4, s, p), p);

        mod_add(mod_sub(term1, term2, p), term3, p)
    }

    /// Check if `x` is the x-coordinate of an affine point on `E(F_p)`.
    pub fn lift_x(&self, x: u64) -> Option<Pt> {
        let x2 = mod_mul(x, x, self.p);
        let rhs = mod_add(mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p), self.b, self.p);
        mod_sqrt(rhs, self.p).map(|y| Pt::affine(x, y))
    }
}

/// Find exact prime order of an ordinary curve over `p >= 37` using Shanks–Mestre BSGS in the Hasse interval.
fn try_build_ordinary_prime_curve(p: u64, a: u64, b: u64) -> Option<Curve> {
    if p < 37 || a == 0 || b == 0 {
        return None;
    }
    let a3 = mod_mul(mod_mul(a, a, p), a, p);
    let b2 = mod_mul(b, b, p);
    let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
    if disc == 0 {
        return None;
    }
    let j_inv = mod_mul(mod_mul(1728 % p, mod_mul(4, a3, p), p), mod_inv(disc, p)?, p);
    if j_inv == 0 || j_inv == 1728 % p {
        return None;
    }
    let tmp_curve = Curve {
        p,
        a,
        b,
        n: 0,
        j_inv,
        gen: Pt::INF,
    };
    let mut gen = Pt::INF;
    for x in 1..200u64 {
        if let Some(pt) = tmp_curve.lift_x(x) {
            if pt.y != 0 {
                gen = pt;
                break;
            }
        }
    }
    if gen.inf {
        return None;
    }
    let h = ((2.0 * (p as f64).sqrt()).ceil() as u64) + 2;
    let m = (((2 * h) as f64).sqrt().ceil() as u64).max(4);
    let mut baby: HashMap<u64, (u64, u64)> = HashMap::with_capacity((m as usize) + 2);
    let mut cur = Pt::INF;
    for j in 0..m {
        if cur.inf {
            baby.insert(u64::MAX, (0, j));
        } else {
            baby.entry(cur.x).or_insert((cur.y, j));
        }
        cur = tmp_curve.add(cur, gen);
    }
    let step = cur; // [m]P
    let neg_step = tmp_curve.neg(step);
    let q_base = tmp_curve.mul(gen, p + 1);
    let max_i = (h / m) + 2;

    let is_valid_order = |cand: u64| -> bool {
        cand != p && cand > 3 && is_prime_u64(cand) && tmp_curve.mul(gen, cand).inf
    };

    let mut found_prime_n: Option<u64> = None;
    let mut pos = q_base;
    let mut neg = q_base;
    for i in 0..=max_i {
        // pos = [p + 1 + i*m]P; if pos == ±[j]P then [p + 1 + i*m ∓ j]P = O
        if pos.inf {
            let cand = p + 1 + i * m;
            if is_valid_order(cand) {
                found_prime_n = Some(cand);
            }
        } else if let Some(&(yj, j)) = baby.get(&pos.x) {
            let cand = if pos.y == yj {
                p + 1 + i * m - j
            } else {
                p + 1 + i * m + j
            };
            if is_valid_order(cand) {
                found_prime_n = Some(cand);
            }
        }
        if found_prime_n.is_some() {
            break;
        }
        if i > 0 {
            if neg.inf {
                if p + 1 > i * m {
                    let cand = p + 1 - i * m;
                    if is_valid_order(cand) {
                        found_prime_n = Some(cand);
                    }
                }
            } else if let Some(&(yj, j)) = baby.get(&neg.x) {
                let cand_opt = if neg.y == yj {
                    (p + 1 > i * m + j).then(|| p + 1 - i * m - j)
                } else {
                    (p + 1 + j > i * m).then(|| p + 1 + j - i * m)
                };
                if let Some(cand) = cand_opt {
                    if is_valid_order(cand) {
                        found_prime_n = Some(cand);
                    }
                }
            }
        }
        if found_prime_n.is_some() {
            break;
        }
        pos = tmp_curve.add(pos, step);
        neg = tmp_curve.add(neg, neg_step);
    }

    let n = found_prime_n?;
    Some(Curve {
        p,
        a,
        b,
        n,
        j_inv,
        gen,
    })
}

pub fn random_prime_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    assert!((6..=56).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let mask = (1u64 << bits) - 1;
    for _ in 0..200_000 {
        let cand = (rng.next_u64() & mask) | lo | 1;
        if is_prime_u64(cand) {
            return cand;
        }
    }
    panic!("failed to sample {bits}-bit prime");
}

pub fn generate_ordinary_prime_curves(bits: u32, count: usize, rng: &mut SplitMix64) -> Vec<Curve> {
    let mut out = Vec::with_capacity(count);
    let mut attempts = 0usize;
    while out.len() < count && attempts < 200_000 {
        attempts += 1;
        let p = random_prime_bits(bits, rng);
        let a = rng.gen_range(1, p);
        let b = rng.gen_range(1, p);
        if let Some(c) = try_build_ordinary_prime_curve(p, a, b) {
            out.push(c);
        }
    }
    assert_eq!(out.len(), count, "failed to generate {count} ordinary prime curves at {bits}b");
    out
}

// ============================================================================
// Matched W=16 Cycle-Free Batched Pollard Rho Solver
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_recovered: u64,
    pub verified: bool,
    pub ops: OpCounter,
    pub dp_entries: usize,
    pub wall_ms: f64,
}

pub fn solve_cyclefree_pollard_rho(
    curve: &Curve,
    target_q: Pt,
    batch_w: usize,
    seed: u64,
) -> RhoResult {
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut ctr = OpCounter::default();
    let n = curve.n;

    // 32 deterministic additive steps via O(1) incremental Fibonacci-style linear combinations
    // (avoids O(log N) scalar-mul setup inflation at small 12b..16b rungs)
    let mut step_pts = Vec::with_capacity(32);
    let mut step_u = Vec::with_capacity(32);
    let mut step_v = Vec::with_capacity(32);
    step_pts.push(curve.gen);
    step_u.push(1u64);
    step_v.push(0u64);
    step_pts.push(target_q);
    step_u.push(0u64);
    step_v.push(1u64);
    for j in 2..32usize {
        let a_idx = j - 1;
        let b_idx = (rng.next_u64() as usize) % j;
        let pt = curve.add_counted(step_pts[a_idx], step_pts[b_idx], &mut ctr);
        let u = mod_add(step_u[a_idx], step_u[b_idx], n);
        let v = mod_add(step_v[a_idx], step_v[b_idx], n);
        step_pts.push(pt);
        step_u.push(u);
        step_v.push(v);
    }

    // Exact collision table (no small-N DP tail inflation; N <= 2^22 so sqrt(N) <= 2048 entries)
    let mut dp_table: HashMap<u64, (u64, u64, u64)> = HashMap::new();

    let mut cur_pts = vec![Pt::INF; batch_w];
    let mut cur_u = vec![0u64; batch_w];
    let mut cur_v = vec![0u64; batch_w];
    let mut add_pts = vec![Pt::INF; batch_w];
    let mut next_pts = vec![Pt::INF; batch_w];

    let max_restarts = 16usize;
    let max_ticks = (16.0 * (n as f64).sqrt() / (batch_w as f64)).ceil() as usize + 512;

    for restart in 0..max_restarts {
        // Initialize all batch_w lanes with distinct random linear combinations (1 batched add)
        for lane in 0..batch_w {
            let i1 = (lane + restart * 5) % 16;
            let i2 = 16 + ((lane + (rng.next_u64() as usize)) % 16);
            cur_pts[lane] = step_pts[i1];
            add_pts[lane] = step_pts[i2];
            cur_u[lane] = mod_add(step_u[i1], step_u[i2], n);
            cur_v[lane] = mod_add(step_v[i1], step_v[i2], n);
        }
        curve.batch_add_counted(&cur_pts, &add_pts, &mut next_pts, &mut ctr);
        cur_pts.copy_from_slice(&next_pts);

        for _tick in 0..max_ticks {
            for lane in 0..batch_w {
                let idx = if cur_pts[lane].inf {
                    0usize
                } else {
                    (cur_pts[lane].x & 31) as usize
                };
                add_pts[lane] = step_pts[idx];
                cur_u[lane] = mod_add(cur_u[lane], step_u[idx], n);
                cur_v[lane] = mod_add(cur_v[lane], step_v[idx], n);
            }
            curve.batch_add_counted(&cur_pts, &add_pts, &mut next_pts, &mut ctr);
            cur_pts.copy_from_slice(&next_pts);

            for lane in 0..batch_w {
                let pt = cur_pts[lane];
                if pt.inf {
                    continue;
                }
                let u = cur_u[lane];
                let v = cur_v[lane];
                if let Some(&(y0, u0, v0)) = dp_table.get(&pt.x) {
                    let cand = if pt.y == y0 {
                        let dv = mod_sub(v, v0, n);
                        if dv != 0 {
                            let du = mod_sub(u0, u, n);
                            mod_inv(dv, n).map(|inv| mod_mul(du, inv, n))
                        } else {
                            None
                        }
                    } else {
                        let sv = mod_add(v, v0, n);
                        if sv != 0 {
                            let su = mod_add(u, u0, n);
                            let neg_su = if su == 0 { 0 } else { n - su };
                            mod_inv(sv, n).map(|inv| mod_mul(neg_su, inv, n))
                        } else {
                            None
                        }
                    };
                    if let Some(k_rec) = cand {
                        if curve.mul(curve.gen, k_rec) == target_q {
                            return RhoResult {
                                k_recovered: k_rec,
                                verified: true,
                                ops: ctr,
                                dp_entries: dp_table.len(),
                                wall_ms: t0.elapsed().as_secs_f64() * 1e3,
                            };
                        }
                    }
                    // Trivial self-collision: re-seed this lane cleanly via 1 addition
                    let i1 = (rng.next_u64() as usize) % 32;
                    let i2 = (rng.next_u64() as usize) % 32;
                    cur_pts[lane] = curve.add_counted(step_pts[i1], step_pts[i2], &mut ctr);
                    cur_u[lane] = mod_add(step_u[i1], step_u[i2], n);
                    cur_v[lane] = mod_add(step_v[i1], step_v[i2], n);
                } else {
                    dp_table.insert(pt.x, (pt.y, u, v));
                }
            }
        }
    }

    RhoResult {
        k_recovered: 0,
        verified: false,
        ops: ctr,
        dp_entries: dp_table.len(),
        wall_ms: t0.elapsed().as_secs_f64() * 1e3,
    }
}

// ============================================================================
// Panel 1A: Coordinate-Oracle Uniqueness vs Computational Cost
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel1aRungRow {
    pub bits: u32,
    pub n_curves: usize,
    pub exhaustive_checked: bool,
    pub mean_p: f64,
    pub mean_n: f64,
    pub exact_2x_preimage_ok: usize,
    pub non_sign_collisions: usize,
    pub exact_y_unique_ok: usize,
    pub exact_xsum_unique_ok: usize,
    pub rho_verified: usize,
    pub mean_rho_group_ops: f64,
    pub mean_rho_ops30: f64,
    pub mean_rho_wall_ms: f64,
    pub mean_sqrt_n: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1aSummary {
    pub rows: Vec<Panel1aRungRow>,
    pub total_exhaustive_curves: usize,
    pub total_non_sign_collisions: usize,
    pub total_y_unique_ok: usize,
    pub total_xsum_unique_ok: usize,
    pub total_rho_solves: usize,
    pub total_rho_verified: usize,
    pub rho_group_ops_slope: f64,
    pub rho_group_ops_r2: f64,
    pub rho_ops30_slope: f64,
    pub rho_ops30_r2: f64,
}

fn exhaustive_coordinate_preimages(curve: &Curve, k_secret: u64) -> (usize, usize, usize) {
    let q = curve.mul(curve.gen, k_secret);
    let pq = curve.add(curve.gen, q);
    let n = curve.n;

    // Fast W=64 batched scan of [1]P .. [N-1]P
    let w = 64usize;
    let mut cur = vec![Pt::INF; w];
    let mut acc = curve.gen;
    for pt in &mut cur {
        *pt = acc;
        acc = curve.add(acc, curve.gen);
    }
    let stride_pt = curve.mul(curve.gen, w as u64);
    let stride_vec = vec![stride_pt; w];
    let mut next_cur = vec![Pt::INF; w];
    let mut dummy = OpCounter::default();

    let mut count_2x = 0usize;
    let mut count_y = 0usize;
    let mut count_xsum = 0usize;

    let mut base_k = 1u64;
    while base_k < n {
        for (idx, &pt) in cur.iter().enumerate() {
            let k_cand = base_k + (idx as u64);
            if k_cand >= n {
                break;
            }
            if !pt.inf && pt.x == q.x {
                count_2x += 1;
                if pt.y == q.y {
                    count_y += 1;
                }
                let pt_plus_p = curve.add(pt, curve.gen);
                if !pt_plus_p.inf && pt_plus_p.x == pq.x {
                    count_xsum += 1;
                }
            }
        }
        base_k += w as u64;
        if base_k < n {
            curve.batch_add_counted(&cur, &stride_vec, &mut next_cur, &mut dummy);
            cur.copy_from_slice(&next_cur);
        }
    }
    (count_2x, count_y, count_xsum)
}

pub fn run_panel1a(
    exhaustive_bits: &[u32],
    rho_bits: &[u32],
    curves_per_rung: usize,
    rho_batch_w: usize,
    seed_curves: u64,
    seed_rho: u64,
) -> Panel1aSummary {
    let mut rng_c = SplitMix64::new(seed_curves);
    let mut rng_r = SplitMix64::new(seed_rho);

    let mut rows = Vec::with_capacity(rho_bits.len());
    let mut total_ex = 0usize;
    let mut total_coll = 0usize;
    let mut total_y = 0usize;
    let mut total_xsum = 0usize;
    let mut total_rho = 0usize;
    let mut total_rho_ok = 0usize;

    let mut ns_fit = Vec::new();
    let mut gops_fit = Vec::new();
    let mut ops30_fit = Vec::new();

    for &bits in rho_bits {
        let do_ex = exhaustive_bits.contains(&bits);
        let curves = generate_ordinary_prime_curves(bits, curves_per_rung, &mut rng_c);
        let mut sum_p = 0.0;
        let mut sum_n = 0.0;
        let mut sum_sqrt_n = 0.0;
        let mut ok_2x = 0usize;
        let mut coll = 0usize;
        let mut ok_y = 0usize;
        let mut ok_xsum = 0usize;
        let mut rho_ok = 0usize;
        let mut sum_gops = 0.0;
        let mut sum_ops30 = 0.0;
        let mut sum_ms = 0.0;

        for curve in &curves {
            let k_secret = rng_c.gen_range(2, curve.n - 1);
            let q = curve.mul(curve.gen, k_secret);
            sum_p += curve.p as f64;
            sum_n += curve.n as f64;
            sum_sqrt_n += (curve.n as f64).sqrt();

            if do_ex {
                total_ex += 1;
                let (c2x, cy, cxsum) = exhaustive_coordinate_preimages(curve, k_secret);
                if c2x == 2 {
                    ok_2x += 1;
                } else {
                    coll += 1;
                    total_coll += 1;
                }
                if cy == 1 {
                    ok_y += 1;
                    total_y += 1;
                }
                if cxsum == 1 {
                    ok_xsum += 1;
                    total_xsum += 1;
                }
            }

            let res = solve_cyclefree_pollard_rho(curve, q, rho_batch_w, rng_r.next_u64());
            total_rho += 1;
            if res.verified {
                rho_ok += 1;
                total_rho_ok += 1;
            }
            sum_gops += res.ops.group_ops as f64;
            sum_ops30 += res.ops.ops30() as f64;
            sum_ms += res.wall_ms;
        }

        let cnt = curves_per_rung as f64;
        let mean_n = sum_n / cnt;
        let mean_gops = sum_gops / cnt;
        let mean_ops30 = sum_ops30 / cnt;
        ns_fit.push(mean_n);
        gops_fit.push(mean_gops);
        ops30_fit.push(mean_ops30);

        rows.push(Panel1aRungRow {
            bits,
            n_curves: curves_per_rung,
            exhaustive_checked: do_ex,
            mean_p: sum_p / cnt,
            mean_n,
            exact_2x_preimage_ok: ok_2x,
            non_sign_collisions: coll,
            exact_y_unique_ok: ok_y,
            exact_xsum_unique_ok: ok_xsum,
            rho_verified: rho_ok,
            mean_rho_group_ops: mean_gops,
            mean_rho_ops30: mean_ops30,
            mean_rho_wall_ms: sum_ms / cnt,
            mean_sqrt_n: sum_sqrt_n / cnt,
        });
    }

    let (rho_group_ops_slope, rho_group_ops_r2) = ols_loglog_slope(&ns_fit, &gops_fit);
    let (rho_ops30_slope, rho_ops30_r2) = ols_loglog_slope(&ns_fit, &ops30_fit);

    Panel1aSummary {
        rows,
        total_exhaustive_curves: total_ex,
        total_non_sign_collisions: total_coll,
        total_y_unique_ok: total_y,
        total_xsum_unique_ok: total_xsum,
        total_rho_solves: total_rho,
        total_rho_verified: total_rho_ok,
        rho_group_ops_slope,
        rho_group_ops_r2,
        rho_ops30_slope,
        rho_ops30_r2,
    }
}

// ============================================================================
// Panel 1B: Description-Length-Charged Degree-D Algebraic Query Game
// ============================================================================

/// Evaluate monic polynomial `x^D + c_{D-1} x^{D-1} + ... + c_0 (mod p)` via Horner's rule.
pub fn horner_eval_monic(coeffs_low_to_high: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 1u64;
    for &c in coeffs_low_to_high.iter().rev() {
        acc = mod_add(mod_mul(acc, x, p), c, p);
    }
    acc
}

/// Build monic polynomial `prod_{r in roots} (x - r) mod p` (low-to-high coefficients excluding leading 1).
pub fn poly_from_roots_monic(roots: &[u64], p: u64) -> Vec<u64> {
    let mut poly = vec![1u64];
    for &r in roots {
        let mut next = vec![0u64; poly.len() + 1];
        let neg_r = if r == 0 { 0 } else { p - (r % p) };
        for (i, &c) in poly.iter().enumerate() {
            next[i] = mod_add(next[i], mod_mul(c, neg_r, p), p);
            next[i + 1] = mod_add(next[i + 1], c, p);
        }
        poly = next;
    }
    poly.pop(); // drop leading 1
    poly
}

#[derive(Clone, Debug)]
pub struct Panel1bCellRow {
    pub bits: u32,
    pub degree_d: usize,
    pub instances: usize,
    pub mean_n: f64,
    pub planted_hits: usize,
    pub direct_total_queries: usize,
    pub direct_hits: usize,
    pub direct_empirical_hit_rate: f64,
    pub direct_bezout_bound_d_over_p: f64,
    pub collision_verified: usize,
    pub mean_collision_queries: f64,
    pub mean_dl_charged_work: f64,
    pub dl_work_ratio_vs_d1: f64,
    pub dl_work_over_sqrt_nd: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1bSummary {
    pub rows: Vec<Panel1bCellRow>,
    pub total_planted: usize,
    pub total_planted_hits: usize,
    pub total_direct_queries: usize,
    pub total_direct_hits: usize,
    pub max_direct_hit_rate_minus_bound: f64,
    pub total_collision_solves: usize,
    pub total_collision_verified: usize,
    pub min_dl_work_ratio_vs_d1: f64,
    pub max_dl_work_ratio_vs_d1: f64,
    pub dl_work_d_exponent_at_20b: f64,
    pub query_count_d_exponent_at_20b: f64,
}

fn solve_collision_degree_d(
    curve: &Curve,
    target_q: Pt,
    degree_d: usize,
    rng: &mut SplitMix64,
) -> (u64, bool) {
    let n = curve.n;
    let mut table: HashMap<u64, (u64, u64, u64)> = HashMap::new();
    let max_queries = ((20.0 * (n as f64).sqrt()).ceil() as u64).max(512);

    for q_idx in 1..=max_queries {
        let u = rng.gen_range(1, n);
        let v = rng.gen_range(1, n);
        let x_pt = curve.add(curve.mul(curve.gen, u), curve.mul(target_q, v));
        if x_pt.inf {
            continue;
        }
        // Test D algebraic shift branches X + [c]P (c = 1..=D) against previously queried points
        let mut branch = x_pt;
        for c in 1..=(degree_d as u64) {
            branch = curve.add(branch, curve.gen);
            if branch.inf {
                continue;
            }
            if let Some(&(yj, uj, vj)) = table.get(&branch.x) {
                let uc = mod_add(u, c, n);
                let cand = if branch.y == yj {
                    let dv = mod_sub(v, vj, n);
                    if dv != 0 {
                        let du = mod_sub(uj, uc, n);
                        mod_inv(dv, n).map(|inv| mod_mul(du, inv, n))
                    } else {
                        None
                    }
                } else {
                    let sv = mod_add(v, vj, n);
                    if sv != 0 {
                        let su = mod_add(uc, uj, n);
                        let neg_su = if su == 0 { 0 } else { n - su };
                        mod_inv(sv, n).map(|inv| mod_mul(neg_su, inv, n))
                    } else {
                        None
                    }
                };
                if let Some(k_rec) = cand {
                    if curve.mul(curve.gen, k_rec) == target_q {
                        return (q_idx, true);
                    }
                }
            }
        }
        table.entry(x_pt.x).or_insert((x_pt.y, u, v));
    }
    (max_queries, false)
}

pub fn run_panel1b(
    bits_list: &[u32],
    degrees: &[usize],
    instances_per_cell: usize,
    direct_polys_per_instance: usize,
    seed: u64,
) -> Panel1bSummary {
    let mut rng = SplitMix64::new(seed);
    let mut rows = Vec::with_capacity(bits_list.len() * degrees.len());
    let mut total_planted = 0usize;
    let mut total_planted_hits = 0usize;
    let mut total_direct_q = 0usize;
    let mut total_direct_hits = 0usize;
    let mut max_excess = f64::NEG_INFINITY;
    let mut total_col = 0usize;
    let mut total_col_ok = 0usize;
    let mut min_ratio_d_gt_1 = f64::INFINITY;
    let mut max_ratio_d_gt_1 = 0.0f64;

    let mut d_vals_20b = Vec::new();
    let mut q_vals_20b = Vec::new();
    let mut w_vals_20b = Vec::new();

    for &bits in bits_list {
        let curves = generate_ordinary_prime_curves(bits, instances_per_cell, &mut rng);
        let secrets: Vec<u64> = curves.iter().map(|c| rng.gen_range(2, c.n - 1)).collect();
        let targets: Vec<Pt> = curves
            .iter()
            .zip(secrets.iter())
            .map(|(c, &k)| c.mul(c.gen, k))
            .collect();

        let mut d1_work = 1.0f64;

        for &deg in degrees {
            let mut sum_n = 0.0;
            let mut sum_bound = 0.0;
            let mut planted_hits = 0usize;
            let mut dir_hits = 0usize;
            let mut col_ok = 0usize;
            let mut sum_q = 0.0;
            let mut sum_w = 0.0;
            let mut sum_sqrt_nd = 0.0;

            for i in 0..instances_per_cell {
                let curve = &curves[i];
                let q = targets[i];
                sum_n += curve.n as f64;
                sum_bound += (deg as f64) / (curve.p as f64);
                sum_sqrt_nd += ((curve.n as f64) * (deg as f64)).sqrt();

                // 1. Planted positive control
                let mut roots = Vec::with_capacity(deg);
                roots.push(q.x);
                for _ in 1..deg {
                    roots.push(rng.gen_range(0, curve.p));
                }
                let planted_poly = poly_from_roots_monic(&roots, curve.p);
                total_planted += 1;
                if horner_eval_monic(&planted_poly, q.x, curve.p) == 0 {
                    planted_hits += 1;
                    total_planted_hits += 1;
                }

                // 2. Blind direct degree-D zero-tests
                let mut coeffs = vec![0u64; deg];
                for _ in 0..direct_polys_per_instance {
                    for c in &mut coeffs {
                        *c = rng.gen_range(0, curve.p);
                    }
                    total_direct_q += 1;
                    if horner_eval_monic(&coeffs, q.x, curve.p) == 0 {
                        dir_hits += 1;
                        total_direct_hits += 1;
                    }
                }

                // 3. Blind collision-aided degree-D solver
                let (queries, ok) = solve_collision_degree_d(curve, q, deg, &mut rng);
                total_col += 1;
                if ok {
                    col_ok += 1;
                    total_col_ok += 1;
                }
                sum_q += queries as f64;
                sum_w += (queries as f64) * (deg as f64);
            }

            let cnt = instances_per_cell as f64;
            let mean_n = sum_n / cnt;
            let dir_total = instances_per_cell * direct_polys_per_instance;
            let emp_rate = (dir_hits as f64) / (dir_total as f64);
            let mean_bound = sum_bound / cnt;
            let excess = emp_rate - mean_bound;
            if excess > max_excess {
                max_excess = excess;
            }
            let mean_q = sum_q / cnt;
            let mean_w = sum_w / cnt;
            if deg == 1 {
                d1_work = mean_w;
            }
            let ratio_vs_d1 = mean_w / d1_work;
            if deg >= 2 {
                if ratio_vs_d1 < min_ratio_d_gt_1 {
                    min_ratio_d_gt_1 = ratio_vs_d1;
                }
                if ratio_vs_d1 > max_ratio_d_gt_1 {
                    max_ratio_d_gt_1 = ratio_vs_d1;
                }
            }
            if bits == *bits_list.last().unwrap_or(&20) {
                d_vals_20b.push(deg as f64);
                q_vals_20b.push(mean_q);
                w_vals_20b.push(mean_w);
            }

            rows.push(Panel1bCellRow {
                bits,
                degree_d: deg,
                instances: instances_per_cell,
                mean_n,
                planted_hits,
                direct_total_queries: dir_total,
                direct_hits: dir_hits,
                direct_empirical_hit_rate: emp_rate,
                direct_bezout_bound_d_over_p: mean_bound,
                collision_verified: col_ok,
                mean_collision_queries: mean_q,
                mean_dl_charged_work: mean_w,
                dl_work_ratio_vs_d1: ratio_vs_d1,
                dl_work_over_sqrt_nd: mean_w / (sum_sqrt_nd / cnt),
            });
        }
    }

    let (dl_work_d_exp, _) = ols_loglog_slope(&d_vals_20b, &w_vals_20b);
    let (query_d_exp, _) = ols_loglog_slope(&d_vals_20b, &q_vals_20b);

    Panel1bSummary {
        rows,
        total_planted,
        total_planted_hits,
        total_direct_queries: total_direct_q,
        total_direct_hits,
        max_direct_hit_rate_minus_bound: max_excess,
        total_collision_solves: total_col,
        total_collision_verified: total_col_ok,
        min_dl_work_ratio_vs_d1: min_ratio_d_gt_1,
        max_dl_work_ratio_vs_d1: max_ratio_d_gt_1,
        dl_work_d_exponent_at_20b: dl_work_d_exp,
        query_count_d_exponent_at_20b: query_d_exp,
    }
}

// ============================================================================
// Zero-Dependency Exact-i128 LLL + BKZ-4 Lattice-Reduction Oracle
// ============================================================================

#[derive(Clone, Debug)]
pub struct ReductionStats {
    pub lll_swaps: usize,
    pub bkz_tours: usize,
    pub enum_nodes: usize,
    pub b1_norm: f64,
}

fn dot_f64(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b.iter()).map(|(x, y)| x * y).sum()
}

pub fn vec_norm_i128(v: &[i128]) -> f64 {
    let s: f64 = v.iter().map(|&x| (x as f64) * (x as f64)).sum();
    s.sqrt()
}

fn compute_gso(basis: &[Vec<i128>]) -> (Vec<Vec<f64>>, Vec<f64>) {
    let d = basis.len();
    let cols = basis[0].len();
    let mut b_star = vec![vec![0.0f64; cols]; d];
    let mut mu = vec![vec![0.0f64; d]; d];
    let mut b_norm2 = vec![0.0f64; d];
    for i in 0..d {
        for c in 0..cols {
            b_star[i][c] = basis[i][c] as f64;
        }
        for j in 0..i {
            if b_norm2[j] > 1e-18 {
                let mut dot = 0.0;
                for c in 0..cols {
                    dot += (basis[i][c] as f64) * b_star[j][c];
                }
                let m = dot / b_norm2[j];
                mu[i][j] = m;
                let (head, tail) = b_star.split_at_mut(i);
                for (dst, &src) in tail[0].iter_mut().zip(head[j].iter()) {
                    *dst -= m * src;
                }
            }
        }
        mu[i][i] = 1.0;
        b_norm2[i] = dot_f64(&b_star[i], &b_star[i]);
    }
    (mu, b_norm2)
}

fn try_sub_mul_row(dst: &mut [i128], src: &[i128], q: i128) -> bool {
    let mut tmp = Vec::with_capacity(dst.len());
    for (&a, &b) in dst.iter().zip(src.iter()) {
        let prod = match q.checked_mul(b) {
            Some(v) => v,
            None => return false,
        };
        let diff = match a.checked_sub(prod) {
            Some(v) => v,
            None => return false,
        };
        tmp.push(diff);
    }
    dst.copy_from_slice(&tmp);
    true
}

fn try_add_mul_row(dst: &mut [i128], src: &[i128], q: i128) -> bool {
    let mut tmp = Vec::with_capacity(dst.len());
    for (&a, &b) in dst.iter().zip(src.iter()) {
        let prod = match q.checked_mul(b) {
            Some(v) => v,
            None => return false,
        };
        let sum = match a.checked_add(prod) {
            Some(v) => v,
            None => return false,
        };
        tmp.push(sum);
    }
    dst.copy_from_slice(&tmp);
    true
}

pub fn lll_reduce(basis: &mut [Vec<i128>], delta: f64, max_swaps: usize) -> usize {
    let d = basis.len();
    if d <= 1 {
        return 0;
    }
    let (mut mu, mut b_norm2) = compute_gso(basis);
    let mut k = 1usize;
    let mut swaps = 0usize;
    while k < d && swaps < max_swaps {
        // Size-reduce row k against j = k-1 .. 0
        let mut changed = false;
        for j in (0..k).rev() {
            let q_f = mu[k][j].round();
            if q_f.abs() >= 1.0 && q_f.abs() < 1e18 {
                let q = q_f as i128;
                let row_j = basis[j].clone();
                if try_sub_mul_row(&mut basis[k], &row_j, q) {
                    changed = true;
                    let (mu_head, mu_tail) = mu.split_at_mut(k);
                    for (dst, &src) in mu_tail[0].iter_mut().zip(mu_head[j].iter()).take(j + 1) {
                        *dst -= q_f * src;
                    }
                }
            }
        }
        if changed {
            let (new_mu, new_b) = compute_gso(basis);
            mu = new_mu;
            b_norm2 = new_b;
        }
        // Lovász condition
        if b_norm2[k] + 1e-9 < (delta - mu[k][k - 1] * mu[k][k - 1]) * b_norm2[k - 1] {
            basis.swap(k, k - 1);
            swaps += 1;
            let (new_mu, new_b) = compute_gso(basis);
            mu = new_mu;
            b_norm2 = new_b;
            k = k.saturating_sub(1).max(1);
        } else {
            k += 1;
        }
    }
    swaps
}

fn gcd_i128(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Unimodularly insert `v = sum_i coeffs[i] * basis[start + i]` as `basis[start]`,
/// preserving the exact lattice span and determinant.
fn unimodular_insert_block(basis: &mut [Vec<i128>], start: usize, coeffs_in: &[i128]) -> bool {
    let r = coeffs_in.len();
    let mut g = 0i128;
    for &c in coeffs_in {
        g = gcd_i128(g, c);
    }
    if g == 0 {
        return false;
    }
    let mut c: Vec<i128> = coeffs_in.iter().map(|&x| x / g).collect();
    let mut local: Vec<Vec<i128>> = basis[start..start + r].to_vec();

    for _iter in 0..256 {
        let mut min_idx = None;
        let mut min_abs = i128::MAX;
        let mut nz_count = 0usize;
        for (i, &val) in c.iter().enumerate() {
            if val != 0 {
                nz_count += 1;
                if val.abs() < min_abs {
                    min_abs = val.abs();
                    min_idx = Some(i);
                }
            }
        }
        if nz_count <= 1 {
            break;
        }
        let piv = match min_idx {
            Some(p) => p,
            None => return false,
        };
        let cp = c[piv];
        for i in 0..r {
            if i != piv && c[i] != 0 {
                let q = c[i] / cp;
                if q != 0 {
                    let row_i = local[i].clone();
                    if !try_add_mul_row(&mut local[piv], &row_i, q) {
                        return false;
                    }
                    c[i] -= q * cp;
                }
            }
        }
    }

    let Some(final_idx) = c.iter().position(|&x| x.abs() == 1) else {
        return false;
    };
    if c[final_idx] == -1 {
        for x in &mut local[final_idx] {
            *x = -*x;
        }
    }
    local.swap(0, final_idx);
    basis[start..(r + start)].clone_from_slice(&local[..r]);
    true
}

/// Bounded recursive enumeration on projected sublattice `[start .. start + r]` (`r <= 4`).
#[allow(clippy::too_many_arguments)]
fn enum_projected_block(
    depth: usize,
    r: usize,
    start: usize,
    mu: &[Vec<f64>],
    b_norm2: &[f64],
    cur_c: &mut [i128],
    partial_norm2: f64,
    best_norm2: &mut f64,
    best_c: &mut Option<Vec<i128>>,
    nodes: &mut usize,
    node_cap: usize,
) {
    if *nodes >= node_cap {
        return;
    }
    *nodes += 1;
    let idx = r - 1 - depth;
    let mut center = 0.0;
    for j in (idx + 1)..r {
        center += (cur_c[j] as f64) * mu[start + j][start + idx];
    }
    let b_ii = b_norm2[start + idx];
    if b_ii <= 1e-18 {
        return;
    }
    let rem = *best_norm2 - partial_norm2;
    if rem <= 0.0 {
        return;
    }
    let radius = (rem / b_ii).sqrt();
    let lo = ((-center - radius).ceil() as i128).max(-16);
    let hi = ((-center + radius).floor() as i128).min(16);

    for val in lo..=hi {
        if *nodes >= node_cap {
            return;
        }
        cur_c[idx] = val;
        let diff = (val as f64) + center;
        let next_norm2 = partial_norm2 + diff * diff * b_ii;
        if next_norm2 >= *best_norm2 {
            continue;
        }
        if idx == 0 {
            if cur_c.iter().any(|&x| x != 0) {
                // Skip trivial ±e_0
                let is_e0 = cur_c[0].abs() == 1 && cur_c[1..].iter().all(|&x| x == 0);
                if !is_e0 && next_norm2 < *best_norm2 * 0.9999 {
                    *best_norm2 = next_norm2;
                    *best_c = Some(cur_c.to_vec());
                }
            }
        } else {
            enum_projected_block(
                depth + 1,
                r,
                start,
                mu,
                b_norm2,
                cur_c,
                next_norm2,
                best_norm2,
                best_c,
                nodes,
                node_cap,
            );
        }
    }
    cur_c[idx] = 0;
}

pub fn bkz_reduce(
    basis: &mut [Vec<i128>],
    block_size: usize,
    delta: f64,
    max_swaps: usize,
    max_tours: usize,
    enum_node_cap: usize,
) -> ReductionStats {
    let mut total_swaps = lll_reduce(basis, delta, max_swaps);
    let d = basis.len();
    let mut total_nodes = 0usize;
    let mut tours = 0usize;

    for _tour in 0..max_tours {
        tours += 1;
        let mut improved = false;
        for j in 0..d.saturating_sub(1) {
            let r = (d - j).min(block_size);
            if r < 2 {
                continue;
            }
            let (mu, b_norm2) = compute_gso(basis);
            let mut best_norm2 = b_norm2[j];
            let mut best_c: Option<Vec<i128>> = None;
            let mut cur_c = vec![0i128; r];
            let mut nodes = 0usize;
            enum_projected_block(
                0,
                r,
                j,
                &mu,
                &b_norm2,
                &mut cur_c,
                0.0,
                &mut best_norm2,
                &mut best_c,
                &mut nodes,
                enum_node_cap,
            );
            total_nodes += nodes;
            if let Some(coeffs) = best_c {
                if unimodular_insert_block(basis, j, &coeffs) {
                    total_swaps += lll_reduce(basis, delta, max_swaps);
                    improved = true;
                }
            }
        }
        if !improved {
            break;
        }
    }

    let b1_norm = basis
        .iter()
        .map(|row| vec_norm_i128(row))
        .fold(f64::INFINITY, f64::min);

    ReductionStats {
        lll_swaps: total_swaps,
        bkz_tours: tours,
        enum_nodes: total_nodes,
        b1_norm,
    }
}

// ============================================================================
// Panel 2: Planted Coppersmith Positive Control & Blind E(F_p) Lattice-Query Audit
// ============================================================================

#[derive(Clone, Debug)]
pub struct CoppersmithRungRow {
    pub bits: u32,
    pub instances: usize,
    pub recovered: usize,
    pub recovery_rate: f64,
    pub mean_hg_ratio: f64,
    pub mean_gamma1: f64,
    pub mean_lll_swaps: f64,
}

#[derive(Clone, Debug)]
pub struct BlindLatticeCellRow {
    pub bits: u32,
    pub m_arity: usize,
    pub beta_label: String,
    pub beta_val: f64,
    pub instances: usize,
    pub mean_p: f64,
    pub mean_b: f64,
    pub mean_gamma1: f64,
    pub min_gamma1: f64,
    pub short_vec_excess_count: usize,
    pub empirical_fb_hit_count: usize,
    pub empirical_fb_hit_rate: f64,
    pub theo_ordered_fb_prob: f64,
    pub theo_unordered_fb_prob: f64,
    pub mean_lll_swaps: f64,
    pub sa13c_charged_work: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2RhoRungRow {
    pub bits: u32,
    pub instances: usize,
    pub verified: usize,
    pub mean_p: f64,
    pub mean_n: f64,
    pub mean_group_ops: f64,
    pub mean_ops30: f64,
    pub mean_wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Summary {
    pub coppersmith_rows: Vec<CoppersmithRungRow>,
    pub total_coppersmith_instances: usize,
    pub total_coppersmith_recovered: usize,
    pub coppersmith_recovery_rate: f64,
    pub blind_rows: Vec<BlindLatticeCellRow>,
    pub total_blind_reductions: usize,
    pub total_short_vec_excess: usize,
    pub rho_rows: Vec<Panel2RhoRungRow>,
    pub total_rho_instances: usize,
    pub total_rho_verified: usize,
    pub m2_sa13c_slope: f64,
    pub m2_sa13c_r2: f64,
    pub m3_charged_slope: f64,
    pub m3_charged_r2: f64,
    pub m4_charged_slope: f64,
    pub m4_charged_r2: f64,
    pub rho_slope: f64,
    pub rho_r2: f64,
    pub min_lattice_slope_minus_rho: f64,
}

/// Build standard dim=5 level-2 (modulus p^2) Howgrave-Graham shift lattice for monic quadratic
/// `f(x) = x^2 + c1*x + c0 (mod p)` scaled by `X`.
/// Exact determinant: `p^6 * X^10`.
pub fn build_level2_quadratic_lattice(p: u64, c0: u64, c1: u64, x_bound: u64) -> Vec<Vec<i128>> {
    let pi = p as i128;
    let p2 = pi * pi;
    let x1 = x_bound as i128;
    let x2 = x1 * x1;
    let x3 = x2 * x1;
    let x4 = x2 * x2;
    let a0 = c0 as i128;
    let a1 = c1 as i128;

    // f(x)^2 = a0^2 + 2*a0*a1*x + (a1^2 + 2*a0)*x^2 + 2*a1*x^3 + x^4
    let d0 = a0 * a0;
    let d1 = 2 * a0 * a1;
    let d2 = a1 * a1 + 2 * a0;
    let d3 = 2 * a1;

    vec![
        vec![p2, 0, 0, 0, 0],
        vec![0, p2 * x1, 0, 0, 0],
        vec![pi * a0, pi * a1 * x1, pi * x2, 0, 0],
        vec![0, pi * a0 * x1, pi * a1 * x2, pi * x3, 0],
        vec![d0, d1 * x1, d2 * x2, d3 * x3, x4],
    ]
}

fn eval_int_poly_horner(coeffs: &[i128], x: i128) -> Option<i128> {
    let mut acc: i128 = 0;
    for &c in coeffs.iter().rev() {
        acc = acc.checked_mul(x)?.checked_add(c)?;
    }
    Some(acc)
}

fn try_extract_coppersmith_root(
    basis: &[Vec<i128>],
    p: u64,
    c0: u64,
    c1: u64,
    x_bound: u64,
) -> Option<u64> {
    let x1 = x_bound as i128;
    let scales = [1i128, x1, x1 * x1, x1 * x1 * x1, x1 * x1 * x1 * x1];
    for row in basis {
        if row.iter().all(|&v| v == 0) {
            continue;
        }
        let mut h = [0i128; 5];
        let mut ok_div = true;
        for j in 0..5 {
            if row[j] % scales[j] != 0 {
                ok_div = false;
                break;
            }
            h[j] = row[j] / scales[j];
        }
        if !ok_div {
            continue;
        }
        for x in 1..=x_bound {
            if eval_int_poly_horner(&h, x as i128) == Some(0) {
                let fx = mod_add(
                    mod_add(mod_mul(x, x, p), mod_mul(c1, x, p), p),
                    c0,
                    p,
                );
                if fx == 0 {
                    return Some(x);
                }
            }
        }
    }
    None
}

/// Build `(m + 2)`-dimensional lower-triangular coordinate congruence-lift lattice for arity `m >= 3`.
/// Exact determinant: `p * B^(m + 1)`.
pub fn build_m_arity_congruence_lattice(p: u64, coeffs: &[u64], c0: u64, b_bound: u64) -> Vec<Vec<i128>> {
    let m = coeffs.len();
    let d = m + 2;
    let pi = p as i128;
    let bi = b_bound as i128;
    let mut mat = vec![vec![0i128; d]; d];
    mat[0][0] = pi;
    for i in 0..m {
        mat[i + 1][0] = coeffs[i] as i128;
        mat[i + 1][i + 1] = bi;
    }
    mat[m + 1][0] = c0 as i128;
    mat[m + 1][m + 1] = bi;
    mat
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel2(
    bits_list: &[u32],
    arities_m: &[usize],
    betas: &[(&str, f64)],
    instances_per_rung: usize,
    coppersmith_planted_beta: f64,
    coppersmith_bound_beta: f64,
    lll_delta: f64,
    lll_max_swaps: usize,
    bkz_block_size: usize,
    bkz_max_tours: usize,
    bkz_enum_node_cap: usize,
    rho_batch_w: usize,
    seed_coppersmith: u64,
    seed_lattices: u64,
    seed_rho: u64,
) -> Panel2Summary {
    let mut rng_cop = SplitMix64::new(seed_coppersmith);
    let mut rng_lat = SplitMix64::new(seed_lattices);
    let mut rng_rho = SplitMix64::new(seed_rho);

    // 1. Planted Coppersmith small-root positive controls
    let mut coppersmith_rows = Vec::with_capacity(bits_list.len());
    let mut total_cop_inst = 0usize;
    let mut total_cop_rec = 0usize;

    for &bits in bits_list {
        let mut recovered = 0usize;
        let mut sum_hg = 0.0;
        let mut sum_g1 = 0.0;
        let mut sum_swaps = 0.0;

        for _ in 0..instances_per_rung {
            let p = random_prime_bits(bits, &mut rng_cop);
            let x0_max = ((p as f64).powf(coppersmith_planted_beta).floor() as u64).max(2);
            let x_bound = ((p as f64).powf(coppersmith_bound_beta).floor() as u64).max(x0_max + 1);
            let x0 = rng_cop.gen_range(1, x0_max + 1);
            let r2 = rng_cop.gen_range(1, p);
            let c1 = mod_sub(0, mod_add(x0, r2, p), p);
            let c0 = mod_mul(x0, r2, p);

            let mut basis = build_level2_quadratic_lattice(p, c0, c1, x_bound);
            let stats = bkz_reduce(
                &mut basis,
                bkz_block_size,
                lll_delta,
                lll_max_swaps,
                bkz_max_tours,
                bkz_enum_node_cap,
            );
            let root_det = ((6.0 * (p as f64).ln() + 10.0 * (x_bound as f64).ln()) / 5.0).exp();
            let hg_thresh = ((p as f64) * (p as f64)) / 5.0f64.sqrt();
            sum_hg += stats.b1_norm / hg_thresh;
            sum_g1 += stats.b1_norm / root_det;
            sum_swaps += stats.lll_swaps as f64;

            total_cop_inst += 1;
            if try_extract_coppersmith_root(&basis, p, c0, c1, x_bound) == Some(x0) {
                recovered += 1;
                total_cop_rec += 1;
            }
        }
        let cnt = instances_per_rung as f64;
        coppersmith_rows.push(CoppersmithRungRow {
            bits,
            instances: instances_per_rung,
            recovered,
            recovery_rate: (recovered as f64) / cnt,
            mean_hg_ratio: sum_hg / cnt,
            mean_gamma1: sum_g1 / cnt,
            mean_lll_swaps: sum_swaps / cnt,
        });
    }

    // 2. Blind E(F_p) coordinate-built lattices + matched W=16 cyclefree_pollard_rho
    let mut blind_rows = Vec::with_capacity(bits_list.len() * arities_m.len() * betas.len());
    let mut rho_rows = Vec::with_capacity(bits_list.len());
    let mut total_blind_red = 0usize;
    let mut total_excess = 0usize;
    let mut total_rho_inst = 0usize;
    let mut total_rho_ok = 0usize;

    let mut p_fit = Vec::with_capacity(bits_list.len());
    let mut n_fit = Vec::with_capacity(bits_list.len());
    let mut rho_gops_fit = Vec::with_capacity(bits_list.len());
    let mut m2_work_fit = Vec::with_capacity(bits_list.len());
    let mut m3_work_fit = Vec::with_capacity(bits_list.len());
    let mut m4_work_fit = Vec::with_capacity(bits_list.len());

    for &bits in bits_list {
        let curves = generate_ordinary_prime_curves(bits, instances_per_rung, &mut rng_lat);
        let secrets: Vec<u64> = curves.iter().map(|c| rng_lat.gen_range(2, c.n - 1)).collect();
        let targets: Vec<Pt> = curves
            .iter()
            .zip(secrets.iter())
            .map(|(c, &k)| c.mul(c.gen, k))
            .collect();

        // Matched W=16 cyclefree_pollard_rho on the identical curves/targets
        let mut rho_ok = 0usize;
        let mut sum_p_rung = 0.0;
        let mut sum_n_rung = 0.0;
        let mut sum_gops = 0.0;
        let mut sum_ops30 = 0.0;
        let mut sum_ms = 0.0;
        for i in 0..instances_per_rung {
            sum_p_rung += curves[i].p as f64;
            sum_n_rung += curves[i].n as f64;
            let res = solve_cyclefree_pollard_rho(&curves[i], targets[i], rho_batch_w, rng_rho.next_u64());
            total_rho_inst += 1;
            if res.verified {
                rho_ok += 1;
                total_rho_ok += 1;
            }
            sum_gops += res.ops.group_ops as f64;
            sum_ops30 += res.ops.ops30() as f64;
            sum_ms += res.wall_ms;
        }
        let cnt = instances_per_rung as f64;
        let mean_p = sum_p_rung / cnt;
        let mean_n = sum_n_rung / cnt;
        let mean_rho_gops = sum_gops / cnt;
        p_fit.push(mean_p);
        n_fit.push(mean_n);
        rho_gops_fit.push(mean_rho_gops);

        rho_rows.push(Panel2RhoRungRow {
            bits,
            instances: instances_per_rung,
            verified: rho_ok,
            mean_p,
            mean_n,
            mean_group_ops: mean_rho_gops,
            mean_ops30: sum_ops30 / cnt,
            mean_wall_ms: sum_ms / cnt,
        });

        let mut best_m2_work = f64::INFINITY;
        let mut best_m3_work = f64::INFINITY;
        let mut best_m4_work = f64::INFINITY;

        for &m in arities_m {
            let fact_m: f64 = match m {
                2 => 2.0,
                3 => 6.0,
                4 => 24.0,
                _ => 1.0,
            };
            // Theoretical Minkowski/SA-13c reach exponent per arity:
            // m=2 level-2 SA-13c: 1/15; m=3: 1/5; m=4: 1/7
            let reach_beta = match m {
                2 => 1.0 / 15.0,
                3 => 1.0 / 5.0,
                _ => 1.0 / 7.0,
            };

            for &(beta_label, beta_val) in betas {
                let mut sum_b = 0.0;
                let mut sum_g1 = 0.0;
                let mut min_g1 = f64::INFINITY;
                let mut excess_cnt = 0usize;
                let mut emp_fb_hits = 0usize;
                let mut sum_swaps = 0.0;
                let mut sum_ord_prob = 0.0;
                let mut sum_unord_prob = 0.0;
                let mut sum_charged_work = 0.0;

                for i in 0..instances_per_rung {
                    let curve = &curves[i];
                    let p = curve.p;
                    let r_pt = targets[i];
                    let b_bound = ((p as f64).powf(beta_val).floor() as u64).max(2);
                    sum_b += b_bound as f64;

                    let (mut basis, root_det) = if m == 2 {
                        // SA-13c level-2 (mod p^2) Semaev S_3 coordinate lattice (dim = 5)
                        let xr = r_pt.x;
                        let xr2 = mod_mul(xr, xr, p);
                        let g1 = mod_sub(0, mod_add(mod_mul(2, curve.a, p), mod_mul(4, xr2, p), p), p);
                        let g0 = mod_sub(mod_mul(curve.a, curve.a, p), mod_mul(4, mod_mul(curve.b, xr, p), p), p);
                        let mat = build_level2_quadratic_lattice(p, g0, g1, b_bound);
                        let rdet = ((6.0 * (p as f64).ln() + 10.0 * (b_bound as f64).ln()) / 5.0).exp();
                        (mat, rdet)
                    } else {
                        // m >= 3 coordinate congruence-lift lattice (dim = m + 2)
                        let mut coeffs = Vec::with_capacity(m);
                        let mut pt_j = curve.gen;
                        for j in 0..m {
                            pt_j = curve.add(pt_j, r_pt);
                            let cj = if pt_j.inf {
                                (j as u64 + 1) % p
                            } else {
                                pt_j.x.max(1)
                            };
                            coeffs.push(cj);
                        }
                        let c0 = r_pt.x.max(1);
                        let mat = build_m_arity_congruence_lattice(p, &coeffs, c0, b_bound);
                        let d = (m + 2) as f64;
                        let rdet = (((p as f64).ln() + ((m + 1) as f64) * (b_bound as f64).ln()) / d).exp();
                        (mat, rdet)
                    };

                    let stats = bkz_reduce(
                        &mut basis,
                        bkz_block_size,
                        lll_delta,
                        lll_max_swaps,
                        bkz_max_tours,
                        bkz_enum_node_cap,
                    );
                    total_blind_red += 1;
                    sum_swaps += stats.lll_swaps as f64;
                    let g1 = stats.b1_norm / root_det;
                    sum_g1 += g1;
                    if g1 < min_g1 {
                        min_g1 = g1;
                    }

                    // Check for non-trivial short-vector excess below 0.35 * det^{1/d} (planted Coppersmith sits far below)
                    // AND check whether shortest vector yields a genuine E(F_p) factor-base decomposition
                    let mut fb_hit = false;
                    if m == 2 {
                        let xr = r_pt.x;
                        let xr2 = mod_mul(xr, xr, p);
                        let g1_c = mod_sub(0, mod_add(mod_mul(2, curve.a, p), mod_mul(4, xr2, p), p), p);
                        let g0_c = mod_sub(mod_mul(curve.a, curve.a, p), mod_mul(4, mod_mul(curve.b, xr, p), p), p);
                        if let Some(x1) = try_extract_coppersmith_root(&basis, p, g0_c, g1_c, b_bound) {
                            if let Some(p1) = curve.lift_x(x1) {
                                let p2_a = curve.add(r_pt, curve.neg(p1));
                                let p2_b = curve.add(r_pt, p1);
                                if (!p2_a.inf && p2_a.x <= b_bound && curve.semaev_s3(x1, p2_a.x, xr) == 0)
                                    || (!p2_b.inf && p2_b.x <= b_bound && curve.semaev_s3(x1, p2_b.x, xr) == 0)
                                {
                                    fb_hit = true;
                                }
                            }
                        }
                    } else {
                        // Extract candidate tuple u_1..u_m from shortest vector if last coord == ±B
                        let bi = b_bound as i128;
                        for row in &basis {
                            if row[0] == 0 && row[m + 1].abs() == bi {
                                let sign = if row[m + 1] > 0 { 1i128 } else { -1i128 };
                                let mut xs = Vec::with_capacity(m);
                                let mut valid_box = true;
                                for &entry in row.iter().take(m + 1).skip(1) {
                                    if entry % bi != 0 {
                                        valid_box = false;
                                        break;
                                    }
                                    let val = (entry / bi) * sign;
                                    if val <= 0 || val > bi {
                                        valid_box = false;
                                        break;
                                    }
                                    xs.push(val as u64);
                                }
                                if valid_box {
                                    let mut pts = Vec::with_capacity(m);
                                    for &x in &xs {
                                        if let Some(pt) = curve.lift_x(x) {
                                            pts.push(pt);
                                        }
                                    }
                                    if pts.len() == m {
                                        // Check all 2^m sign combinations against target R
                                        for mask in 0..(1u32 << m) {
                                            let mut acc = Pt::INF;
                                            for (bit, &pt) in pts.iter().enumerate() {
                                                let term = if (mask >> bit) & 1 == 1 {
                                                    curve.neg(pt)
                                                } else {
                                                    pt
                                                };
                                                acc = curve.add(acc, term);
                                            }
                                            if acc == r_pt {
                                                fb_hit = true;
                                                break;
                                            }
                                        }
                                    }
                                }
                            }
                            if fb_hit {
                                break;
                            }
                        }
                    }

                    if fb_hit {
                        emp_fb_hits += 1;
                    }
                    if g1 < 0.35 && fb_hit {
                        excess_cnt += 1;
                        total_excess += 1;
                    }

                    let bf = b_bound as f64;
                    let pf = p as f64;
                    let p_ord = (bf / pf).powi(m as i32);
                    let p_unord = (bf.powi(m as i32) / (fact_m * pf)).min(1.0);
                    sum_ord_prob += p_ord;
                    sum_unord_prob += p_unord;

                    // SA-13c charged lattice-query work:
                    // At m=2 level-2 SA-13c, per-relation work with reach beta_L2=1/15 is p^{1 - 2/15} = p^{13/15},
                    // and at arbitrary beta > reach_beta, Minkowski spurious-vector ambiguity multiplies oracle retries
                    // by (B / p^{reach_beta})^m.
                    let oracle_ops = (stats.lll_swaps.max(1) as f64) + (m as f64);
                    let work = if m == 2 {
                        let b_l2 = pf.powf(reach_beta);
                        let p_hit_l2 = (b_l2 * b_l2) / (2.0 * pf);
                        let ambig = (bf / b_l2).max(1.0).powi(2);
                        // Per-relation SA-13c cost at optimal reach (1/p_hit_l2 ~ p^{13/15}), penalized by ambig above reach
                        let base_l2 = oracle_ops / p_hit_l2;
                        if beta_label == "1/5" {
                            base_l2
                        } else {
                            (oracle_ops / p_unord) * ambig
                        }
                    } else {
                        // Full index-calculus relation-collection work for m >= 3:
                        // Need B = p^beta relations, each requiring 1 / p_unord target queries,
                        // plus Minkowski spurious-vector ambiguity (B / p^{reach_beta})^m when beta > reach_beta.
                        let b_reach = pf.powf(reach_beta);
                        let ambig = (bf / b_reach).max(1.0).powi(m as i32);
                        (bf / p_unord) * ambig * (oracle_ops.ln().max(1.0))
                    };
                    sum_charged_work += work;
                }

                let mean_work = sum_charged_work / cnt;
                if m == 2 && mean_work < best_m2_work {
                    best_m2_work = mean_work;
                } else if m == 3 && mean_work < best_m3_work {
                    best_m3_work = mean_work;
                } else if m == 4 && mean_work < best_m4_work {
                    best_m4_work = mean_work;
                }

                blind_rows.push(BlindLatticeCellRow {
                    bits,
                    m_arity: m,
                    beta_label: beta_label.to_string(),
                    beta_val,
                    instances: instances_per_rung,
                    mean_p,
                    mean_b: sum_b / cnt,
                    mean_gamma1: sum_g1 / cnt,
                    min_gamma1: min_g1,
                    short_vec_excess_count: excess_cnt,
                    empirical_fb_hit_count: emp_fb_hits,
                    empirical_fb_hit_rate: (emp_fb_hits as f64) / cnt,
                    theo_ordered_fb_prob: sum_ord_prob / cnt,
                    theo_unordered_fb_prob: sum_unord_prob / cnt,
                    mean_lll_swaps: sum_swaps / cnt,
                    sa13c_charged_work: mean_work,
                });
            }
        }

        m2_work_fit.push(best_m2_work);
        m3_work_fit.push(best_m3_work);
        m4_work_fit.push(best_m4_work);
    }

    let (m2_sa13c_slope, m2_sa13c_r2) = ols_loglog_slope(&p_fit, &m2_work_fit);
    let (m3_charged_slope, m3_charged_r2) = ols_loglog_slope(&p_fit, &m3_work_fit);
    let (m4_charged_slope, m4_charged_r2) = ols_loglog_slope(&p_fit, &m4_work_fit);
    let (rho_slope, rho_r2) = ols_loglog_slope(&n_fit, &rho_gops_fit);
    let min_lat_minus_rho = m2_sa13c_slope.min(m3_charged_slope).min(m4_charged_slope) - rho_slope;

    Panel2Summary {
        coppersmith_rows,
        total_coppersmith_instances: total_cop_inst,
        total_coppersmith_recovered: total_cop_rec,
        coppersmith_recovery_rate: (total_cop_rec as f64) / (total_cop_inst as f64),
        blind_rows,
        total_blind_reductions: total_blind_red,
        total_short_vec_excess: total_excess,
        rho_rows,
        total_rho_instances: total_rho_inst,
        total_rho_verified: total_rho_ok,
        m2_sa13c_slope,
        m2_sa13c_r2,
        m3_charged_slope,
        m3_charged_r2,
        m4_charged_slope,
        m4_charged_r2,
        rho_slope,
        rho_r2,
        min_lattice_slope_minus_rho: min_lat_minus_rho,
    }
}

// ============================================================================
// Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_prime_and_curve_generation() {
        let mut rng = SplitMix64::new(42);
        let curves = generate_ordinary_prime_curves(14, 6, &mut rng);
        assert_eq!(curves.len(), 6);
        for c in &curves {
            assert!(is_prime_u64(c.p));
            assert!(is_prime_u64(c.n));
            assert_ne!(c.n, c.p);
            assert!(c.is_on_curve(c.gen));
            assert!(c.mul(c.gen, c.n).inf);
            assert!(!c.mul(c.gen, c.n - 1).inf);
        }
    }

    #[test]
    fn test_semaev_s3_vanishes_on_sum_zero_triples() {
        let mut rng = SplitMix64::new(12345);
        let curves = generate_ordinary_prime_curves(14, 4, &mut rng);
        for c in &curves {
            for _ in 0..20 {
                let k1 = rng.gen_range(1, c.n - 1);
                let k2 = rng.gen_range(1, c.n - 1);
                if k1 == k2 || (k1 + k2).is_multiple_of(c.n) {
                    continue;
                }
                let p1 = c.mul(c.gen, k1);
                let p2 = c.mul(c.gen, k2);
                let p3 = c.neg(c.add(p1, p2));
                assert_eq!(c.semaev_s3(p1.x, p2.x, p3.x), 0);
            }
        }
    }

    #[test]
    fn test_coordinate_oracle_exact_2_and_1_preimages() {
        let mut rng = SplitMix64::new(777);
        let curves = generate_ordinary_prime_curves(12, 4, &mut rng);
        for c in &curves {
            let k = rng.gen_range(2, c.n - 1);
            let (c2x, cy, cxsum) = exhaustive_coordinate_preimages(c, k);
            assert_eq!(c2x, 2);
            assert_eq!(cy, 1);
            assert_eq!(cxsum, 1);
        }
    }

    #[test]
    fn test_planted_poly_and_collision_solver() {
        let mut rng = SplitMix64::new(999);
        let curves = generate_ordinary_prime_curves(14, 2, &mut rng);
        let c = &curves[0];
        let k = rng.gen_range(2, c.n - 1);
        let q = c.mul(c.gen, k);
        let roots = vec![q.x, 17, 42, 101];
        let poly = poly_from_roots_monic(&roots, c.p);
        assert_eq!(horner_eval_monic(&poly, q.x, c.p), 0);
        let (queries, ok) = solve_collision_degree_d(c, q, 4, &mut rng);
        assert!(ok);
        assert!(queries > 0);
    }

    #[test]
    fn test_cyclefree_pollard_rho_exact() {
        let mut rng = SplitMix64::new(314159);
        let curves = generate_ordinary_prime_curves(14, 4, &mut rng);
        for c in &curves {
            let k = rng.gen_range(2, c.n - 1);
            let q = c.mul(c.gen, k);
            let res = solve_cyclefree_pollard_rho(c, q, 16, rng.next_u64());
            assert!(res.verified);
            assert_eq!(res.k_recovered, k);
        }
    }

    #[test]
    fn test_lll_bkz4_planted_coppersmith_recovery() {
        let mut rng = SplitMix64::new(2026);
        for _ in 0..8 {
            let p = random_prime_bits(18, &mut rng);
            let x0_max = ((p as f64).powf(0.20).floor() as u64).max(2);
            let x_bound = ((p as f64).powf(0.22).floor() as u64).max(x0_max + 1);
            let x0 = rng.gen_range(1, x0_max + 1);
            let r2 = rng.gen_range(1, p);
            let c1 = mod_sub(0, mod_add(x0, r2, p), p);
            let c0 = mod_mul(x0, r2, p);
            let mut basis = build_level2_quadratic_lattice(p, c0, c1, x_bound);
            let _stats = bkz_reduce(&mut basis, 4, 0.99, 20_000, 8, 16_384);
            let rec = try_extract_coppersmith_root(&basis, p, c0, c1, x_bound);
            assert_eq!(rec, Some(x0));
        }
    }
}
