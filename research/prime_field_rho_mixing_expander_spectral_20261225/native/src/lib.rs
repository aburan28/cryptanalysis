#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::f64::consts::TAU;

// ---------------------------------------------------------------------------
// Deterministic SplitMix64 PRNG & Hashing
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        mix64(self.state)
    }

    pub fn next_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        self.next_u64() % bound
    }
}

#[inline]
pub fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

// ---------------------------------------------------------------------------
// Exact Prime-Field & Elliptic Curve Arithmetic (u64/u128, zero deps)
// ---------------------------------------------------------------------------

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % (m as u128)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u64 % m;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mod_mul(res, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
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
        t += m as i128;
    }
    Some(t as u64)
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    for a in [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 0..(s - 1) {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                witness = false;
                break;
            }
        }
        if witness {
            return false;
        }
    }
    true
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub id: String,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub bits: u32,
    pub gx: u64,
    pub gy: u64,
    pub j: u64,
}

impl Curve {
    pub fn generator(&self) -> Point {
        Point::Affine(self.gx, self.gy)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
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
    pub fn ec_add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let inv = match mod_inv(den, p) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = mod_mul(num, inv, p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let inv = match mod_inv(den, p) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = mod_mul(num, inv, p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    #[inline]
    pub fn ec_double(&self, pt: Point) -> Point {
        self.ec_add(pt, pt)
    }

    #[inline]
    pub fn ec_neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => {
                if y == 0 {
                    Point::Affine(x, 0)
                } else {
                    Point::Affine(x, self.p - y)
                }
            }
        }
    }

    #[inline]
    pub fn canon_point(&self, pt: Point) -> (Point, bool) {
        match pt {
            Point::Inf => (Point::Inf, false),
            Point::Affine(x, y) => {
                if y > (self.p - 1) / 2 {
                    (Point::Affine(x, self.p - y), true)
                } else {
                    (Point::Affine(x, y), false)
                }
            }
        }
    }

    pub fn ec_mul_counted(&self, mut k: u64, base: Point) -> (Point, u64) {
        let mut res = Point::Inf;
        let mut cur = base;
        let mut ops = 0u64;
        while k > 0 {
            if (k & 1) == 1 {
                res = self.ec_add(res, cur);
                ops += 1;
            }
            k >>= 1;
            if k > 0 {
                cur = self.ec_double(cur);
                ops += 1;
            }
        }
        (res, ops)
    }

    pub fn ec_mul(&self, k: u64, base: Point) -> Point {
        self.ec_mul_counted(k, base).0
    }

    pub fn verify_curve(&self) -> Result<(), String> {
        if !is_prime_u64(self.p) {
            return Err(format!("{}: p={} not prime", self.id, self.p));
        }
        if !is_prime_u64(self.n) {
            return Err(format!("{}: n={} not prime", self.id, self.n));
        }
        if self.p == self.n {
            return Err(format!("{}: anomalous p == n", self.id));
        }
        let diff = (self.p as i128 + 1 - self.n as i128).unsigned_abs();
        let hasse = (2.0 * (self.p as f64).sqrt()).ceil() as u128 + 1;
        if diff > hasse {
            return Err(format!("{}: Hasse bound failed", self.id));
        }
        let a3 = mod_mul(self.a, mod_mul(self.a, self.a, self.p), self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let disc = mod_add(mod_mul(4, a3, self.p), mod_mul(27, b2, self.p), self.p);
        if disc == 0 {
            return Err(format!("{}: singular curve", self.id));
        }
        let j_calc = mod_mul(
            mod_mul(1728 % self.p, mod_mul(4, a3, self.p), self.p),
            mod_inv(disc, self.p).ok_or_else(|| format!("{}: disc inv failed", self.id))?,
            self.p,
        );
        if j_calc == 0 || j_calc == (1728 % self.p) || j_calc != self.j {
            return Err(format!("{}: invalid or special j={}", self.id, j_calc));
        }
        let g = self.generator();
        if !self.is_on_curve(g) || g == Point::Inf {
            return Err(format!("{}: G not on curve", self.id));
        }
        if self.ec_mul(self.n, g) != Point::Inf {
            return Err(format!("{}: [N]G != O", self.id));
        }
        Ok(())
    }
}

#[inline]
pub fn hash_point_xy(pt: Point, salt: u64) -> u64 {
    match pt {
        Point::Inf => mix64(salt ^ 0xDEAD_BEEF_CAFE_BABE),
        Point::Affine(x, y) => mix64(x.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ y ^ salt),
    }
}

#[inline]
pub fn hash_point_x(pt: Point, salt: u64) -> u64 {
    match pt {
        Point::Inf => mix64(salt ^ 0xDEAD_BEEF_CAFE_BABE),
        Point::Affine(x, _) => mix64(x.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ salt),
    }
}

// ---------------------------------------------------------------------------
// Panel 1: Exact Cayley-Graph Spectrum, Parseval, Welch/Alon-Boppana & TV Mix
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct SpectralCell {
    pub curve_id: String,
    pub n: u64,
    pub bits: u32,
    pub r: usize,
    pub is_degraded: bool,
    pub parseval_sum: f64,
    pub parseval_target: f64,
    pub parseval_err: f64,
    pub lam2: f64,
    pub welch_lb: f64,
    pub welch_margin: f64,
    pub spectral_gap: f64,
    pub t_mix_l2: usize,
    pub t_mix_tv: usize,
    pub tv_censored: bool,
    pub tv_ratio_to_sqrt_n: f64,
}

pub fn trig_tables(n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut cos_t = Vec::with_capacity(n);
    let mut sin_t = Vec::with_capacity(n);
    let inv_n = TAU / (n as f64);
    for k in 0..n {
        let ang = (k as f64) * inv_n;
        cos_t.push(ang.cos());
        sin_t.push(ang.sin());
    }
    (cos_t, sin_t)
}

pub fn exact_cayley_lam2(n: usize, steps: &[usize], cos_t: &[f64], sin_t: &[f64]) -> (f64, f64) {
    let r = steps.len();
    let inv_r = 1.0 / (r as f64);
    let mut parseval = 0.0f64;
    let mut max_mag2 = 0.0f64;
    for m in 0..n {
        let mut re = 0.0f64;
        let mut im = 0.0f64;
        for &a in steps {
            let idx = (m * a) % n;
            re += cos_t[idx];
            im += sin_t[idx];
        }
        re *= inv_r;
        im *= inv_r;
        let mag2 = re * re + im * im;
        parseval += mag2;
        if m >= 1 && mag2 > max_mag2 {
            max_mag2 = mag2;
        }
    }
    (max_mag2.sqrt(), parseval)
}

pub fn analyze_cayley_cell(
    curve: &Curve,
    r: usize,
    steps: &[usize],
    is_degraded: bool,
    cos_t: &[f64],
    sin_t: &[f64],
) -> SpectralCell {
    let n = curve.n as usize;
    let inv_r = 1.0 / (r as f64);
    let mut mag2_nontriv = Vec::with_capacity(n - 1);
    let mut parseval_sum = 0.0f64;
    let mut max_mag2 = 0.0f64;
    for m in 0..n {
        let mut re = 0.0f64;
        let mut im = 0.0f64;
        for &a in steps {
            let idx = (m * a) % n;
            re += cos_t[idx];
            im += sin_t[idx];
        }
        re *= inv_r;
        im *= inv_r;
        let mag2 = re * re + im * im;
        parseval_sum += mag2;
        if m >= 1 {
            mag2_nontriv.push(mag2);
            if mag2 > max_mag2 {
                max_mag2 = mag2;
            }
        }
    }

    let parseval_target = (n as f64) / (r as f64);
    let parseval_err = (parseval_sum - parseval_target).abs();
    let lam2 = max_mag2.sqrt();
    let welch_lb = (((n - r) as f64) / ((r * (n - 1)) as f64)).sqrt();
    let welch_margin = lam2 - welch_lb;
    let spectral_gap = 1.0 - lam2;

    // Exact L2 mixing time: min t >= 1 with sqrt(sum_{m>=1} |lam_m|^{2t}) <= 0.5
    let mut pows = vec![1.0f64; n - 1];
    let mut t_mix_l2 = 10_000usize;
    for t in 1..=10_000usize {
        let mut s2 = 0.0f64;
        for i in 0..(n - 1) {
            pows[i] *= mag2_nontriv[i];
            s2 += pows[i];
        }
        if s2 <= 0.25 {
            t_mix_l2 = t;
            break;
        }
    }

    // Exact Total-Variation (L1) mixing time: min t >= 1 with 0.5 * ||P^t delta_0 - u||_1 <= 0.25
    let mut cur = vec![0.0f64; n];
    let mut nxt = vec![0.0f64; n];
    cur[0] = 1.0;
    let u = 1.0 / (n as f64);
    let mut t_mix_tv = 10_000usize;
    let mut tv_censored = true;
    for t in 1..=10_000usize {
        nxt.fill(0.0);
        for (x, &prob) in cur.iter().enumerate() {
            if prob == 0.0 {
                continue;
            }
            let contrib = prob * inv_r;
            for &a in steps {
                let mut y = x + a;
                if y >= n {
                    y -= n;
                }
                nxt[y] += contrib;
            }
        }
        std::mem::swap(&mut cur, &mut nxt);
        let mut l1 = 0.0f64;
        for &p in &cur {
            l1 += (p - u).abs();
        }
        if 0.5 * l1 <= 0.25 {
            t_mix_tv = t;
            tv_censored = false;
            break;
        }
    }

    let tv_ratio_to_sqrt_n = (t_mix_tv as f64) / (curve.n as f64).sqrt();

    SpectralCell {
        curve_id: curve.id.clone(),
        n: curve.n,
        bits: curve.bits,
        r,
        is_degraded,
        parseval_sum,
        parseval_target,
        parseval_err,
        lam2,
        welch_lb,
        welch_margin,
        spectral_gap,
        t_mix_l2,
        t_mix_tv,
        tv_censored,
        tv_ratio_to_sqrt_n,
    }
}

pub fn sample_distinct_steps(n: usize, r: usize, seed: u64) -> Vec<usize> {
    let mut rng = SplitMix64::new(seed);
    let mut used = HashSet::with_capacity(r * 2);
    let mut out = Vec::with_capacity(r);
    while out.len() < r {
        let a = 1 + (rng.next_range((n - 1) as u64) as usize);
        if used.insert(a) {
            out.push(a);
        }
    }
    out
}

// ---------------------------------------------------------------------------
// Walk Step Tables & Ramanujan Cold Spectral Optimizer
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct StepTable {
    pub points: Vec<Point>,
    pub u: Vec<u64>,
    pub v: Vec<u64>,
    pub setup_ops: u64,
    pub symmetric_pairs: bool,
}

impl StepTable {
    pub fn random_r_adding(curve: &Curve, q: Point, r: usize, seed: u64) -> Self {
        let g = curve.generator();
        let mut rng = SplitMix64::new(seed);
        let mut points = Vec::with_capacity(r);
        let mut u = Vec::with_capacity(r);
        let mut v = Vec::with_capacity(r);
        let mut setup_ops = 0u64;
        for _ in 0..r {
            let uj = 1 + rng.next_range(curve.n - 1);
            let vj = 1 + rng.next_range(curve.n - 1);
            let (pg, o1) = curve.ec_mul_counted(uj, g);
            let (pq, o2) = curve.ec_mul_counted(vj, q);
            let pt = curve.ec_add(pg, pq);
            setup_ops += o1 + o2 + 1;
            points.push(pt);
            u.push(uj);
            v.push(vj);
        }
        Self {
            points,
            u,
            v,
            setup_ops,
            symmetric_pairs: false,
        }
    }

    pub fn symmetric_r_adding(curve: &Curve, q: Point, r: usize, seed: u64) -> Self {
        assert!(r.is_multiple_of(2));
        let half = r / 2;
        let g = curve.generator();
        let mut rng = SplitMix64::new(seed);
        let mut points = Vec::with_capacity(r);
        let mut u = Vec::with_capacity(r);
        let mut v = Vec::with_capacity(r);
        let mut setup_ops = 0u64;
        for _ in 0..half {
            let uj = 1 + rng.next_range(curve.n - 1);
            let vj = 1 + rng.next_range(curve.n - 1);
            let (pg, o1) = curve.ec_mul_counted(uj, g);
            let (pq, o2) = curve.ec_mul_counted(vj, q);
            let pt = curve.ec_add(pg, pq);
            setup_ops += o1 + o2 + 1;
            points.push(pt);
            u.push(uj);
            v.push(vj);
            points.push(curve.ec_neg(pt));
            u.push(curve.n - uj);
            v.push(curve.n - vj);
        }
        Self {
            points,
            u,
            v,
            setup_ops,
            symmetric_pairs: true,
        }
    }

    pub fn from_multipliers(curve: &Curve, q: Point, us: &[u64], vs: &[u64]) -> Self {
        let g = curve.generator();
        let r = us.len();
        let mut points = Vec::with_capacity(r);
        let mut setup_ops = 0u64;
        for j in 0..r {
            let (pg, o1) = curve.ec_mul_counted(us[j], g);
            let (pq, o2) = curve.ec_mul_counted(vs[j], q);
            let pt = curve.ec_add(pg, pq);
            setup_ops += o1 + o2 + 1;
            points.push(pt);
        }
        Self {
            points,
            u: us.to_vec(),
            v: vs.to_vec(),
            setup_ops,
            symmetric_pairs: false,
        }
    }
}

#[derive(Clone, Debug)]
pub struct RamanujanOptResult {
    pub us: Vec<u64>,
    pub vs: Vec<u64>,
    pub opt_u_lam2: f64,
    pub opt_v_lam2: f64,
    pub median_rand_lam2: f64,
    pub welch_lb: f64,
    pub candidates_tested: usize,
}

/// Cold spectral-gap optimizer on Z/NZ (uses zero knowledge of target scalar k).
pub fn optimize_ramanujan_multipliers(
    n: u64,
    r: usize,
    seed: u64,
    candidates: usize,
) -> RamanujanOptResult {
    let n_us = n as usize;
    let (cos_t, sin_t) = trig_tables(n_us);
    let welch_lb = (((n_us - r) as f64) / ((r * (n_us - 1)) as f64)).sqrt();

    let mut best_u = Vec::new();
    let mut best_u_lam2 = 2.0f64;
    let mut rand_lam2s = Vec::with_capacity(candidates);
    for c in 0..candidates {
        let steps = sample_distinct_steps(n_us, r, seed ^ ((c as u64 + 1).wrapping_mul(0x517C_C1B7_2722_0A95)));
        let (lam2, _) = exact_cayley_lam2(n_us, &steps, &cos_t, &sin_t);
        rand_lam2s.push(lam2);
        if lam2 < best_u_lam2 {
            best_u_lam2 = lam2;
            best_u = steps.into_iter().map(|x| x as u64).collect();
        }
    }

    let mut best_v = Vec::new();
    let mut best_v_lam2 = 2.0f64;
    for c in 0..candidates {
        let steps = sample_distinct_steps(n_us, r, seed ^ 0xA5A5_5A5A_1234_5678 ^ ((c as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15)));
        let (lam2, _) = exact_cayley_lam2(n_us, &steps, &cos_t, &sin_t);
        if lam2 < best_v_lam2 {
            best_v_lam2 = lam2;
            best_v = steps.into_iter().map(|x| x as u64).collect();
        }
    }

    rand_lam2s.sort_by(|a, b| a.total_cmp(b));
    let median_rand_lam2 = rand_lam2s[rand_lam2s.len() / 2];

    RamanujanOptResult {
        us: best_u,
        vs: best_v,
        opt_u_lam2: best_u_lam2,
        opt_v_lam2: best_v_lam2,
        median_rand_lam2,
        welch_lb,
        candidates_tested: candidates,
    }
}

// ---------------------------------------------------------------------------
// Pollard-Rho Solvers (Classic 3-Branch, Teske r-Adding, Floyd/Brent/Nivasch/DP/Neg/NB)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct SolveOutcome {
    pub k_rec: u64,
    pub verified: bool,
    pub walk_coll_steps: u64,
    pub total_ops: u64,
    pub setup_ops: u64,
    pub peak_ram_bytes: usize,
    pub attempts: u32,
    pub escapes: u64,
    pub censored: bool,
}

#[inline]
fn resolve_dlog(n: u64, a1: u64, b1: u64, a2: u64, b2: u64) -> Option<u64> {
    let db = mod_sub(b1, b2, n);
    if db == 0 {
        return None;
    }
    let da = mod_sub(a2, a1, n);
    let inv = mod_inv(db, n)?;
    Some(mod_mul(da, inv, n))
}

#[inline]
fn step_classic_3branch(curve: &Curve, g: Point, q: Point, pt: Point, a: u64, b: u64) -> (Point, u64, u64) {
    let branch = match pt {
        Point::Inf => 0,
        Point::Affine(x, _) => x % 3,
    };
    match branch {
        0 => (curve.ec_add(pt, g), mod_add(a, 1, curve.n), b),
        1 => (
            curve.ec_double(pt),
            mod_add(a, a, curve.n),
            mod_add(b, b, curve.n),
        ),
        _ => (curve.ec_add(pt, q), a, mod_add(b, 1, curve.n)),
    }
}

#[inline]
fn step_teske_plain(
    curve: &Curve,
    tab: &StepTable,
    salt: u64,
    pt: Point,
    a: u64,
    b: u64,
) -> (Point, u64, u64) {
    let idx = (hash_point_xy(pt, salt) as usize) % tab.points.len();
    let nxt = curve.ec_add(pt, tab.points[idx]);
    let na = mod_add(a, tab.u[idx], curve.n);
    let nb = mod_add(b, tab.v[idx], curve.n);
    (nxt, na, nb)
}

/// Deterministic state-only negation-quotient step with 2-cycle lookahead escape
/// and optional 2-step non-backtracking lookahead (forbidding P -> P1 -> P).
/// Returns (next_canon_point, new_a, new_b, ec_ops_used, escape_retries).
#[inline]
fn step_teske_neg(
    curve: &Curve,
    tab: &StepTable,
    salt: u64,
    nonbacktrack: bool,
    pt: Point,
    a: u64,
    b: u64,
) -> (Point, u64, u64, u64, u64) {
    let r = tab.points.len();
    let idx0 = (hash_point_x(pt, salt) as usize) % r;
    let mut ops = 0u64;
    let mut retries = 0u64;
    for off in 0..r {
        let idx = (idx0 + off) % r;
        let raw = curve.ec_add(pt, tab.points[idx]);
        ops += 1;
        let (can, flipped) = curve.canon_point(raw);
        let next_idx = (hash_point_x(can, salt) as usize) % r;
        let is_2cycle = can == pt || (flipped && next_idx == idx);
        let is_2step_back = if nonbacktrack && !is_2cycle {
            let raw2 = curve.ec_add(can, tab.points[next_idx]);
            ops += 1;
            let (can2, _) = curve.canon_point(raw2);
            can2 == pt
        } else {
            false
        };
        if (is_2cycle || is_2step_back) && off + 1 < r {
            retries += 1;
            continue;
        }
        let mut na = mod_add(a, tab.u[idx], curve.n);
        let mut nb = mod_add(b, tab.v[idx], curve.n);
        if flipped {
            na = mod_sub(0, na, curve.n);
            nb = mod_sub(0, nb, curve.n);
        }
        return (can, na, nb, ops, retries);
    }
    unreachable!()
}

pub fn solve_classic_3branch_floyd(curve: &Curve, q: Point, seed: u64) -> SolveOutcome {
    let g = curve.generator();
    let mut rng = SplitMix64::new(seed);
    let cap = (100.0 * (curve.n as f64).sqrt()) as u64 + 20_000;
    let mut total_ops = 0u64;
    let mut walk_coll_steps = 0u64;
    let mut coll_recorded = false;

    for attempt in 1..=32u32 {
        let a0 = 1 + rng.next_range(curve.n - 1);
        let b0 = 1 + rng.next_range(curve.n - 1);
        let x0 = curve.ec_add(curve.ec_mul(a0, g), curve.ec_mul(b0, q));

        let mut seen = if !coll_recorded {
            let mut s = HashSet::new();
            s.insert(x0);
            Some(s)
        } else {
            None
        };

        let (mut tp, mut ta, mut tb) = (x0, a0, b0);
        let (mut hp, mut ha, mut hb) = (x0, a0, b0);
        let mut steps = 0u64;

        while steps < cap {
            let (ntp, nta, ntb) = step_classic_3branch(curve, g, q, tp, ta, tb);
            tp = ntp;
            ta = nta;
            tb = ntb;
            steps += 1;
            if let Some(ref mut s) = seen {
                if !s.insert(tp) {
                    walk_coll_steps = steps;
                    coll_recorded = true;
                    seen = None;
                }
            }
            let (nhp1, nha1, nhb1) = step_classic_3branch(curve, g, q, hp, ha, hb);
            let (nhp2, nha2, nhb2) = step_classic_3branch(curve, g, q, nhp1, nha1, nhb1);
            hp = nhp2;
            ha = nha2;
            hb = nhb2;
            total_ops += 3;

            if tp == hp {
                if !coll_recorded {
                    // Tortoise hasn't reached mu+lam yet; walk passively to exact mu+lam
                    let mut op = tp;
                    let mut oa = ta;
                    let mut ob = tb;
                    let mut ostep = steps;
                    if let Some(ref mut s) = seen {
                        while ostep < cap {
                            let (np, na, nb) = step_classic_3branch(curve, g, q, op, oa, ob);
                            op = np;
                            oa = na;
                            ob = nb;
                            ostep += 1;
                            if !s.insert(op) {
                                walk_coll_steps = ostep;
                                coll_recorded = true;
                                break;
                            }
                        }
                    }
                }
                if let Some(k) = resolve_dlog(curve.n, ta, tb, ha, hb) {
                    let ok = curve.ec_mul(k, g) == q;
                    if ok {
                        return SolveOutcome {
                            k_rec: k,
                            verified: true,
                            walk_coll_steps,
                            total_ops,
                            setup_ops: 0,
                            peak_ram_bytes: 128,
                            attempts: attempt,
                            escapes: 0,
                            censored: false,
                        };
                    }
                }
                break;
            }
        }
    }
    SolveOutcome {
        k_rec: 0,
        verified: false,
        walk_coll_steps,
        total_ops,
        setup_ops: 0,
        peak_ram_bytes: 128,
        attempts: 32,
        escapes: 0,
        censored: true,
    }
}

pub fn solve_teske_floyd(curve: &Curve, q: Point, tab: &StepTable, seed: u64) -> SolveOutcome {
    let g = curve.generator();
    let mut rng = SplitMix64::new(seed);
    let salt = rng.next_u64();
    let cap = (100.0 * (curve.n as f64).sqrt()) as u64 + 20_000;
    let mut total_ops = 0u64;
    let mut walk_coll_steps = 0u64;
    let mut coll_recorded = false;
    let ram = 128 + tab.points.len() * 32;

    for attempt in 1..=32u32 {
        let a0 = 1 + rng.next_range(curve.n - 1);
        let b0 = 1 + rng.next_range(curve.n - 1);
        let x0 = curve.ec_add(curve.ec_mul(a0, g), curve.ec_mul(b0, q));

        let mut seen = if !coll_recorded {
            let mut s = HashSet::new();
            s.insert(x0);
            Some(s)
        } else {
            None
        };

        let (mut tp, mut ta, mut tb) = (x0, a0, b0);
        let (mut hp, mut ha, mut hb) = (x0, a0, b0);
        let mut steps = 0u64;

        while steps < cap {
            let (ntp, nta, ntb) = step_teske_plain(curve, tab, salt, tp, ta, tb);
            tp = ntp;
            ta = nta;
            tb = ntb;
            steps += 1;
            if let Some(ref mut s) = seen {
                if !s.insert(tp) {
                    walk_coll_steps = steps;
                    coll_recorded = true;
                    seen = None;
                }
            }
            let (nhp1, nha1, nhb1) = step_teske_plain(curve, tab, salt, hp, ha, hb);
            let (nhp2, nha2, nhb2) = step_teske_plain(curve, tab, salt, nhp1, nha1, nhb1);
            hp = nhp2;
            ha = nha2;
            hb = nhb2;
            total_ops += 3;

            if tp == hp {
                if !coll_recorded {
                    let mut op = tp;
                    let mut oa = ta;
                    let mut ob = tb;
                    let mut ostep = steps;
                    if let Some(ref mut s) = seen {
                        while ostep < cap {
                            let (np, na, nb) = step_teske_plain(curve, tab, salt, op, oa, ob);
                            op = np;
                            oa = na;
                            ob = nb;
                            ostep += 1;
                            if !s.insert(op) {
                                walk_coll_steps = ostep;
                                coll_recorded = true;
                                break;
                            }
                        }
                    }
                }
                if let Some(k) = resolve_dlog(curve.n, ta, tb, ha, hb) {
                    if curve.ec_mul(k, g) == q {
                        return SolveOutcome {
                            k_rec: k,
                            verified: true,
                            walk_coll_steps,
                            total_ops,
                            setup_ops: tab.setup_ops,
                            peak_ram_bytes: ram,
                            attempts: attempt,
                            escapes: 0,
                            censored: false,
                        };
                    }
                }
                break;
            }
        }
    }
    SolveOutcome {
        k_rec: 0,
        verified: false,
        walk_coll_steps,
        total_ops,
        setup_ops: tab.setup_ops,
        peak_ram_bytes: ram,
        attempts: 32,
        escapes: 0,
        censored: true,
    }
}

pub fn solve_teske_brent(curve: &Curve, q: Point, tab: &StepTable, seed: u64) -> SolveOutcome {
    let g = curve.generator();
    let mut rng = SplitMix64::new(seed);
    let salt = rng.next_u64();
    let cap = (100.0 * (curve.n as f64).sqrt()) as u64 + 20_000;
    let mut total_ops = 0u64;
    let mut walk_coll_steps = 0u64;
    let mut coll_recorded = false;
    let ram = 128 + tab.points.len() * 32;

    for attempt in 1..=32u32 {
        let a0 = 1 + rng.next_range(curve.n - 1);
        let b0 = 1 + rng.next_range(curve.n - 1);
        let x0 = curve.ec_add(curve.ec_mul(a0, g), curve.ec_mul(b0, q));

        let mut seen = if !coll_recorded {
            let mut s = HashSet::new();
            s.insert(x0);
            Some(s)
        } else {
            None
        };

        let (mut tp, mut ta, mut tb) = (x0, a0, b0);
        let (mut hp, mut ha, mut hb) = step_teske_plain(curve, tab, salt, x0, a0, b0);
        total_ops += 1;
        let mut steps = 1u64;
        if let Some(ref mut s) = seen {
            if !s.insert(hp) {
                walk_coll_steps = 1;
                coll_recorded = true;
                seen = None;
            }
        }
        let mut power = 1u64;
        let mut lam = 1u64;

        while steps < cap {
            if tp == hp {
                if let Some(k) = resolve_dlog(curve.n, ta, tb, ha, hb) {
                    if curve.ec_mul(k, g) == q {
                        return SolveOutcome {
                            k_rec: k,
                            verified: true,
                            walk_coll_steps,
                            total_ops,
                            setup_ops: tab.setup_ops,
                            peak_ram_bytes: ram,
                            attempts: attempt,
                            escapes: 0,
                            censored: false,
                        };
                    }
                }
                break;
            }
            if power == lam {
                tp = hp;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let (nhp, nha, nhb) = step_teske_plain(curve, tab, salt, hp, ha, hb);
            hp = nhp;
            ha = nha;
            hb = nhb;
            total_ops += 1;
            steps += 1;
            lam += 1;
            if let Some(ref mut s) = seen {
                if !s.insert(hp) {
                    walk_coll_steps = steps;
                    coll_recorded = true;
                    seen = None;
                }
            }
        }
    }
    SolveOutcome {
        k_rec: 0,
        verified: false,
        walk_coll_steps,
        total_ops,
        setup_ops: tab.setup_ops,
        peak_ram_bytes: ram,
        attempts: 32,
        escapes: 0,
        censored: true,
    }
}

pub fn solve_teske_nivasch(curve: &Curve, q: Point, tab: &StepTable, seed: u64) -> SolveOutcome {
    let g = curve.generator();
    let mut rng = SplitMix64::new(seed);
    let salt = rng.next_u64();
    let stack_salt = rng.next_u64();
    let cap = (100.0 * (curve.n as f64).sqrt()) as u64 + 20_000;
    let mut total_ops = 0u64;
    let mut walk_coll_steps = 0u64;
    let mut coll_recorded = false;
    let mut max_stack = 1usize;

    for attempt in 1..=32u32 {
        let a0 = 1 + rng.next_range(curve.n - 1);
        let b0 = 1 + rng.next_range(curve.n - 1);
        let x0 = curve.ec_add(curve.ec_mul(a0, g), curve.ec_mul(b0, q));

        let mut seen = if !coll_recorded {
            let mut s = HashSet::new();
            s.insert(x0);
            Some(s)
        } else {
            None
        };

        let mut stack: Vec<(u64, Point, u64, u64)> =
            vec![(hash_point_xy(x0, stack_salt), x0, a0, b0)];
        let (mut pt, mut a, mut b) = (x0, a0, b0);
        let mut steps = 0u64;

        while steps < cap {
            let (npt, na, nb) = step_teske_plain(curve, tab, salt, pt, a, b);
            pt = npt;
            a = na;
            b = nb;
            total_ops += 1;
            steps += 1;
            if let Some(ref mut s) = seen {
                if !s.insert(pt) {
                    walk_coll_steps = steps;
                    coll_recorded = true;
                    seen = None;
                }
            }
            let key = hash_point_xy(pt, stack_salt);
            while let Some(&(top_k, _, _, _)) = stack.last() {
                if top_k > key {
                    stack.pop();
                } else {
                    break;
                }
            }
            if let Some(&(_, top_pt, ta, tb)) = stack.last() {
                if top_pt == pt {
                    if let Some(k) = resolve_dlog(curve.n, ta, tb, a, b) {
                        if curve.ec_mul(k, g) == q {
                            let ram = 128 + tab.points.len() * 32 + max_stack * 40;
                            return SolveOutcome {
                                k_rec: k,
                                verified: true,
                                walk_coll_steps,
                                total_ops,
                                setup_ops: tab.setup_ops,
                                peak_ram_bytes: ram,
                                attempts: attempt,
                                escapes: 0,
                                censored: false,
                            };
                        }
                    }
                    break;
                }
            }
            stack.push((key, pt, a, b));
            if stack.len() > max_stack {
                max_stack = stack.len();
            }
        }
    }
    SolveOutcome {
        k_rec: 0,
        verified: false,
        walk_coll_steps,
        total_ops,
        setup_ops: tab.setup_ops,
        peak_ram_bytes: 128 + tab.points.len() * 32 + max_stack * 40,
        attempts: 32,
        escapes: 0,
        censored: true,
    }
}

/// Continuing-walk Distinguished Points Pollard-rho solver (supports plain, <-1> negation,
/// and state-deterministic 2-step non-backtracking walks).
/// Records DPs continuously without restart overhead, and guarantees zero infinite loops
/// via deterministic 2-cycle lookahead, 8-step short-cycle ring guard with canonical
/// P_min -> canon(2*P_min) escape jump, and fruitless-cycle cap L_max = 12 * 2^dp_bits.
pub fn solve_teske_dp(
    curve: &Curve,
    q: Point,
    tab: &StepTable,
    seed: u64,
    use_negation: bool,
    nonbacktrack: bool,
) -> SolveOutcome {
    let g = curve.generator();
    let mut rng = SplitMix64::new(seed);
    let salt = rng.next_u64();
    let dp_salt = rng.next_u64();
    let sqrt_n = (curve.n as f64).sqrt();
    let dp_bits = ((0.03 * sqrt_n).log2().round() as i32).clamp(1, 10) as u32;
    let dp_mask = (1u64 << dp_bits) - 1;
    let max_since_dp = 12u64 << dp_bits;
    let total_cap = (80.0 * sqrt_n) as u64 + 40_000;

    let s_u = 1 + rng.next_range(curve.n - 1);
    let s_v = 1 + rng.next_range(curve.n - 1);
    let s_start = curve.ec_add(curve.ec_mul(s_u, g), curve.ec_mul(s_v, q));

    let mut cur_start_a = 1 + rng.next_range(curve.n - 1);
    let mut cur_start_b = 1 + rng.next_range(curve.n - 1);
    let mut cur_start_pt = curve.ec_add(curve.ec_mul(cur_start_a, g), curve.ec_mul(cur_start_b, q));

    let mut dp_table: HashMap<Point, (u64, u64)> = HashMap::new();
    // Passive observer storing b-coefficient so only true solvable (b_prev != b)
    // collisions are counted in walk_coll_steps (ignoring fruitless b_prev == b cycles).
    let mut seen_all: HashMap<Point, u64> = HashMap::new();
    let mut total_ops = 0u64;
    let mut walk_steps = 0u64;
    let mut walk_coll_steps = 0u64;
    let mut coll_recorded = false;
    let mut escapes = 0u64;
    let mut trails = 0u32;

    while total_ops < total_cap {
        trails += 1;
        if trails > 1 {
            cur_start_pt = curve.ec_add(cur_start_pt, s_start);
            cur_start_a = mod_add(cur_start_a, s_u, curve.n);
            cur_start_b = mod_add(cur_start_b, s_v, curve.n);
            total_ops += 1;
        }
        let (mut pt, mut a, mut b) = if use_negation {
            let (can, flipped) = curve.canon_point(cur_start_pt);
            if flipped {
                (can, mod_sub(0, cur_start_a, curve.n), mod_sub(0, cur_start_b, curve.n))
            } else {
                (can, cur_start_a, cur_start_b)
            }
        } else {
            (cur_start_pt, cur_start_a, cur_start_b)
        };

        if !coll_recorded {
            if let Some(&prev_b) = seen_all.get(&pt) {
                if prev_b != b {
                    walk_coll_steps = walk_steps.max(1);
                    coll_recorded = true;
                }
            } else {
                seen_all.insert(pt, b);
            }
        }

        let mut ring: [(Point, u64, u64); 8] = [(Point::Inf, 0, 0); 8];
        let mut ring_len = 0usize;
        let mut since_dp = 0u64;

        while total_ops < total_cap {
            let (npt, na, nb, step_ops, step_esc) = if use_negation {
                step_teske_neg(curve, tab, salt, nonbacktrack, pt, a, b)
            } else {
                let (p2, a2, b2) = step_teske_plain(curve, tab, salt, pt, a, b);
                (p2, a2, b2, 1, 0)
            };
            pt = npt;
            a = na;
            b = nb;
            total_ops += step_ops;
            escapes += step_esc;
            walk_steps += 1;
            since_dp += 1;

            if !coll_recorded {
                if let Some(&prev_b) = seen_all.get(&pt) {
                    if prev_b != b {
                        walk_coll_steps = walk_steps;
                        coll_recorded = true;
                    }
                } else {
                    seen_all.insert(pt, b);
                }
            }

            let h_dp = if use_negation {
                hash_point_x(pt, dp_salt)
            } else {
                hash_point_xy(pt, dp_salt)
            };
            if (h_dp & dp_mask) == 0 {
                since_dp = 0;
                if let Some(&(a1, b1)) = dp_table.get(&pt) {
                    if let Some(k) = resolve_dlog(curve.n, a1, b1, a, b) {
                        if curve.ec_mul(k, g) == q {
                            let ram = 128 + tab.points.len() * 32 + dp_table.len() * 48;
                            return SolveOutcome {
                                k_rec: k,
                                verified: true,
                                walk_coll_steps,
                                total_ops,
                                setup_ops: tab.setup_ops,
                                peak_ram_bytes: ram,
                                attempts: trails,
                                escapes,
                                censored: false,
                            };
                        }
                    }
                    // Degenerate collision: jump to fresh trail
                    escapes += 1;
                    break;
                } else {
                    dp_table.insert(pt, (a, b));
                }
            }

            // Short-cycle ring guard: if a fruitless short cycle (b_prev == b) occurs,
            // perform a canonical state-only doubling jump from hash-min cycle element P_min.
            let mut hit_idx: Option<usize> = None;
            for (idx, item) in ring.iter().take(ring_len).enumerate() {
                if item.0 == pt {
                    hit_idx = Some(idx);
                    break;
                }
            }
            if let Some(hidx) = hit_idx {
                if ring[hidx].2 == b {
                    // Fruitless cycle: deterministic escape_full jump canon(2 * P_min)
                    let mut best = (pt, a, b);
                    let mut best_h = hash_point_x(pt, dp_salt ^ 0x5555_AAAA);
                    for item in ring.iter().take(ring_len) {
                        let ih = hash_point_x(item.0, dp_salt ^ 0x5555_AAAA);
                        if ih < best_h {
                            best_h = ih;
                            best = *item;
                        }
                    }
                    let dbl = curve.ec_double(best.0);
                    total_ops += 1;
                    escapes += 1;
                    let mut da = mod_add(best.1, best.1, curve.n);
                    let mut db = mod_add(best.2, best.2, curve.n);
                    if use_negation {
                        let (can, flipped) = curve.canon_point(dbl);
                        pt = can;
                        if flipped {
                            da = mod_sub(0, da, curve.n);
                            db = mod_sub(0, db, curve.n);
                        }
                    } else {
                        pt = dbl;
                    }
                    a = da;
                    b = db;
                    ring_len = 0;
                    continue;
                }
            }
            if since_dp >= max_since_dp {
                escapes += 1;
                break;
            }
            ring[ring_len % 8] = (pt, a, b);
            if ring_len < 8 {
                ring_len += 1;
            }
        }
    }

    SolveOutcome {
        k_rec: 0,
        verified: false,
        walk_coll_steps,
        total_ops,
        setup_ops: tab.setup_ops,
        peak_ram_bytes: 128 + tab.points.len() * 32 + dp_table.len() * 48,
        attempts: trails,
        escapes,
        censored: true,
    }
}

// ---------------------------------------------------------------------------
// Statistical Helpers (Mean, Std, Bootstrap 95% CI, Welch Z, OLS Log-Log Slope)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct SummaryStats {
    pub n: usize,
    pub mean: f64,
    pub std: f64,
    pub median: f64,
    pub ci_low: f64,
    pub ci_high: f64,
}

pub fn summarize(vals: &[f64], boot_seed: u64) -> SummaryStats {
    let n = vals.len();
    assert!(n > 0);
    let mean = vals.iter().sum::<f64>() / (n as f64);
    let var = if n > 1 {
        vals.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / ((n - 1) as f64)
    } else {
        0.0
    };
    let std = var.sqrt();
    let mut sorted = vals.to_vec();
    sorted.sort_by(|a, b| a.total_cmp(b));
    let median = if n.is_multiple_of(2) {
        0.5 * (sorted[n / 2 - 1] + sorted[n / 2])
    } else {
        sorted[n / 2]
    };

    let b_reps = 2000usize;
    let mut rng = SplitMix64::new(boot_seed);
    let mut boot_means = Vec::with_capacity(b_reps);
    for _ in 0..b_reps {
        let mut s = 0.0f64;
        for _ in 0..n {
            let idx = rng.next_range(n as u64) as usize;
            s += vals[idx];
        }
        boot_means.push(s / (n as f64));
    }
    boot_means.sort_by(|a, b| a.total_cmp(b));
    let ci_low = boot_means[(0.025 * (b_reps as f64)) as usize];
    let ci_high = boot_means[((0.975 * (b_reps as f64)) as usize).min(b_reps - 1)];

    SummaryStats {
        n,
        mean,
        std,
        median,
        ci_low,
        ci_high,
    }
}

pub fn welch_z(a: &[f64], b: &[f64]) -> f64 {
    let ma = a.iter().sum::<f64>() / (a.len() as f64);
    let mb = b.iter().sum::<f64>() / (b.len() as f64);
    let va = a.iter().map(|x| (x - ma) * (x - ma)).sum::<f64>() / ((a.len() - 1) as f64);
    let vb = b.iter().map(|x| (x - mb) * (x - mb)).sum::<f64>() / ((b.len() - 1) as f64);
    let se = (va / (a.len() as f64) + vb / (b.len() as f64)).sqrt();
    if se == 0.0 {
        0.0
    } else {
        (ma - mb) / se
    }
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci_low: f64,
    pub ci_high: f64,
}

fn ols_slope_raw(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let r2 = if syy > 0.0 {
        (sxy * sxy) / (sxx * syy)
    } else {
        1.0
    };
    (slope, intercept, r2)
}

/// OLS log2(Y) = slope * log2(N) + intercept with 2000-resample deterministic bootstrap 95% CI.
pub fn ols_log_log(ns: &[f64], ys: &[f64], boot_seed: u64) -> OlsFit {
    let xs: Vec<f64> = ns.iter().map(|v| v.log2()).collect();
    let lys: Vec<f64> = ys.iter().map(|v| v.log2()).collect();
    let (slope, intercept, r2) = ols_slope_raw(&xs, &lys);

    let b_reps = 2000usize;
    let mut rng = SplitMix64::new(boot_seed);
    let n = xs.len();
    let mut slopes = Vec::with_capacity(b_reps);
    let mut bx = vec![0.0; n];
    let mut by = vec![0.0; n];
    for _ in 0..b_reps {
        for i in 0..n {
            let idx = rng.next_range(n as u64) as usize;
            bx[i] = xs[idx];
            by[i] = lys[idx];
        }
        let (sl, _, _) = ols_slope_raw(&bx, &by);
        if sl.is_finite() {
            slopes.push(sl);
        }
    }
    slopes.sort_by(|a, b| a.total_cmp(b));
    let ci_low = slopes[(0.025 * (slopes.len() as f64)) as usize];
    let ci_high = slopes[((0.975 * (slopes.len() as f64)) as usize).min(slopes.len() - 1)];

    OlsFit {
        slope,
        intercept,
        r2,
        ci_low,
        ci_high,
    }
}

// ---------------------------------------------------------------------------
// Unit Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    fn sample_curve() -> Curve {
        // Verified ordinary prime-order curve: p = 1009, y^2 = x^3 + x + 1 -> let's find exact on the fly
        let p = 1009u64;
        for a in 1..10u64 {
            for b in 1..10u64 {
                let mut pts = Vec::new();
                for x in 0..p {
                    let rhs = (x * x * x + a * x + b) % p;
                    for y in 0..p {
                        if (y * y) % p == rhs {
                            pts.push((x, y));
                        }
                    }
                }
                let n = (pts.len() + 1) as u64;
                if is_prime_u64(n) && n != p {
                    let disc = mod_add(
                        mod_mul(4, mod_mul(a, mod_mul(a, a, p), p), p),
                        mod_mul(27, mod_mul(b, b, p), p),
                        p,
                    );
                    if disc != 0 {
                        let j = mod_mul(
                            mod_mul(1728 % p, mod_mul(4, mod_mul(a, mod_mul(a, a, p), p), p), p),
                            mod_inv(disc, p).unwrap(),
                            p,
                        );
                        if j != 0 && j != 1728 % p {
                            return Curve {
                                id: "TEST-01".to_string(),
                                p,
                                a,
                                b,
                                n,
                                bits: 64 - n.leading_zeros(),
                                gx: pts[0].0,
                                gy: pts[0].1,
                                j,
                            };
                        }
                    }
                }
            }
        }
        panic!("no test curve found");
    }

    #[test]
    fn test_curve_and_arithmetic() {
        let c = sample_curve();
        assert!(c.verify_curve().is_ok());
        let g = c.generator();
        let p7 = c.ec_mul(7, g);
        let p11 = c.ec_mul(11, g);
        let p18 = c.ec_mul(18, g);
        assert_eq!(c.ec_add(p7, p11), p18);
        assert_eq!(c.ec_add(p7, c.ec_neg(p7)), Point::Inf);
        let (can1, _) = c.canon_point(p7);
        let (can2, _) = c.canon_point(c.ec_neg(p7));
        assert_eq!(can1, can2);
    }

    #[test]
    fn test_panel1_parseval_and_welch() {
        let c = sample_curve();
        let (cos_t, sin_t) = trig_tables(c.n as usize);
        for &r in &[3usize, 8, 20, 64] {
            let steps = sample_distinct_steps(c.n as usize, r, 0x1234 + r as u64);
            let cell = analyze_cayley_cell(&c, r, &steps, false, &cos_t, &sin_t);
            assert!(cell.parseval_err < 1e-9, "parseval err {}", cell.parseval_err);
            assert!(cell.welch_margin >= -1e-12, "welch violation {}", cell.welch_margin);
            assert!(cell.spectral_gap > 0.0);
        }
    }

    #[test]
    fn test_all_solvers_recover_exact_dlog() {
        let c = sample_curve();
        let g = c.generator();
        let k_true = 317u64 % (c.n - 2) + 2;
        let q = c.ec_mul(k_true, g);

        let r1 = solve_classic_3branch_floyd(&c, q, 101);
        assert!(r1.verified && r1.k_rec == k_true);

        let tab20 = StepTable::random_r_adding(&c, q, 20, 202);
        let r2 = solve_teske_floyd(&c, q, &tab20, 303);
        assert!(r2.verified && r2.k_rec == k_true);

        let r3 = solve_teske_brent(&c, q, &tab20, 404);
        assert!(r3.verified && r3.k_rec == k_true);

        let r4 = solve_teske_nivasch(&c, q, &tab20, 505);
        assert!(r4.verified && r4.k_rec == k_true);

        let r5 = solve_teske_dp(&c, q, &tab20, 606, false, false);
        assert!(r5.verified && r5.k_rec == k_true);

        let r6 = solve_teske_dp(&c, q, &tab20, 707, true, false);
        assert!(r6.verified && r6.k_rec == k_true);

        let sym20 = StepTable::symmetric_r_adding(&c, q, 20, 808);
        let r7 = solve_teske_dp(&c, q, &sym20, 909, true, true);
        assert!(r7.verified && r7.k_rec == k_true);
    }

    #[test]
    fn test_ramanujan_optimizer() {
        let c = sample_curve();
        let opt = optimize_ramanujan_multipliers(c.n, 16, 0xCAFE, 16);
        assert_eq!(opt.us.len(), 16);
        assert!(opt.opt_u_lam2 >= opt.welch_lb - 1e-12);
        assert!(opt.opt_u_lam2 <= opt.median_rand_lam2 + 1e-12);
    }
}
