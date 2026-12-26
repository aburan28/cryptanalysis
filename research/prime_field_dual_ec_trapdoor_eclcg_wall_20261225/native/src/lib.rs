#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::f64::consts::LN_2;

/// Deterministic SplitMix64 PRNG (`splitmix64-v1`).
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
        let zone = u64::MAX - (u64::MAX % span);
        loop {
            let v = self.next_u64();
            if v < zone {
                return lo + (v % span);
            }
        }
    }
}

#[inline]
pub fn mix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

/// Minimal deterministic extractor for numeric stream seeds from `SEEDS.json`.
#[derive(Clone, Debug)]
pub struct SeedConfig {
    pub panel1_curve_gen: u64,
    pub panel1_dual_ec_keys: u64,
    pub panel1_cold_rho_rng: u64,
    pub cold_corpus_curve_gen: u64,
    pub panel2_eclcg_seeds: u64,
    pub panel3a_dual_ec_pairs: u64,
    pub panel3a_cold_probe: u64,
    pub panel3b_eclcg_prefixes: u64,
    pub panel4_target_seeds: u64,
    pub panel4_cold_rho_rng: u64,
    pub panel4_seeded_rho_rng: u64,
}

impl SeedConfig {
    pub fn from_json_str(text: &str) -> Result<Self, String> {
        let get = |key: &str| -> Result<u64, String> {
            let needle = format!("\"{key}\"");
            let idx = text
                .find(&needle)
                .ok_or_else(|| format!("missing seed key {key}"))?;
            let rest = &text[idx + needle.len()..];
            let colon = rest
                .find(':')
                .ok_or_else(|| format!("missing colon for {key}"))?;
            let after = rest[colon + 1..].trim_start();
            let digits: String = after
                .chars()
                .take_while(|c| c.is_ascii_digit())
                .collect();
            digits
                .parse::<u64>()
                .map_err(|e| format!("bad u64 for {key}: {e}"))
        };
        Ok(Self {
            panel1_curve_gen: get("panel1_curve_gen")?,
            panel1_dual_ec_keys: get("panel1_dual_ec_keys")?,
            panel1_cold_rho_rng: get("panel1_cold_rho_rng")?,
            cold_corpus_curve_gen: get("cold_corpus_curve_gen")?,
            panel2_eclcg_seeds: get("panel2_eclcg_seeds")?,
            panel3a_dual_ec_pairs: get("panel3a_dual_ec_pairs")?,
            panel3a_cold_probe: get("panel3a_cold_probe")?,
            panel3b_eclcg_prefixes: get("panel3b_eclcg_prefixes")?,
            panel4_target_seeds: get("panel4_target_seeds")?,
            panel4_cold_rho_rng: get("panel4_cold_rho_rng")?,
            panel4_seeded_rho_rng: get("panel4_seeded_rho_rng")?,
        })
    }
}

// ---------------------------------------------------------------------------
// Exact F_p Arithmetic (u64 with u128 intermediates)
// ---------------------------------------------------------------------------

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) + u128::from(b)) % u128::from(p)) as u64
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
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    if p == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mod_mul(res, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(m);
    let mut new_r: i128 = i128::from(a);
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
        t += i128::from(m);
    }
    Some(t as u64)
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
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
        d >>= 1;
        s += 1;
    }
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                comp = false;
                break;
            }
        }
        if comp {
            return false;
        }
    }
    true
}

pub fn legendre_sym(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow(a, (p - 1) >> 1, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Exact Tonelli-Shanks square root modulo an odd prime `p`.
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_sym(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = mod_pow(n, (p + 1) >> 2, p);
        debug_assert_eq!(mod_mul(r, r, p), n);
        return Some(r.min(p - r));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_sym(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, (q + 1) >> 1, p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mod_mul(t, t, p);
        while t2 != 1 {
            t2 = mod_mul(t2, t2, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    debug_assert_eq!(mod_mul(r, r, p), n);
    Some(r.min(p - r))
}

// ---------------------------------------------------------------------------
// Short Weierstrass Elliptic Curve E(F_p): y^2 = x^3 + a*x + b mod p
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Aff { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
}

impl Curve {
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mod_mul(x, x, self.p);
        let x3 = mod_mul(x2, x, self.p);
        let ax = mod_mul(self.a, x, self.p);
        mod_add(mod_add(x3, ax, self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff { x, y } => {
                x < self.p && y < self.p && mod_mul(y, y, self.p) == self.rhs(x)
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff { x, y } => {
                if y == 0 {
                    Point::Aff { x, y: 0 }
                } else {
                    Point::Aff { x, y: self.p - y }
                }
            }
        }
    }

    pub fn normalize_neg(&self, pt: Point) -> (Point, bool) {
        match pt {
            Point::Inf => (Point::Inf, false),
            Point::Aff { x, y } => {
                if y > self.p / 2 {
                    (Point::Aff { x, y: self.p - y }, true)
                } else {
                    (Point::Aff { x, y }, false)
                }
            }
        }
    }

    pub fn double_counted(&self, pt: Point, ops: &mut u64) -> Point {
        *ops += 1;
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff { x, y } => {
                if y == 0 {
                    return Point::Inf;
                }
                let x2 = mod_mul(x, x, self.p);
                let num = mod_add(mod_mul(3, x2, self.p), self.a, self.p);
                let den = mod_add(y, y, self.p);
                let inv = mod_inv(den, self.p).expect("prime p");
                let lam = mod_mul(num, inv, self.p);
                let xr = mod_sub(mod_mul(lam, lam, self.p), mod_add(x, x, self.p), self.p);
                let yr = mod_sub(mod_mul(lam, mod_sub(x, xr, self.p), self.p), y, self.p);
                Point::Aff { x: xr, y: yr }
            }
        }
    }

    pub fn add_counted(&self, p1: Point, p2: Point, ops: &mut u64) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => {
                *ops += 1;
                q
            }
            (q, Point::Inf) => {
                *ops += 1;
                q
            }
            (Point::Aff { x: x1, y: y1 }, Point::Aff { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double_counted(p1, ops);
                    }
                    *ops += 1;
                    return Point::Inf;
                }
                *ops += 1;
                let num = mod_sub(y2, y1, self.p);
                let den = mod_sub(x2, x1, self.p);
                let inv = mod_inv(den, self.p).expect("prime p");
                let lam = mod_mul(num, inv, self.p);
                let xr = mod_sub(
                    mod_sub(mod_mul(lam, lam, self.p), x1, self.p),
                    x2,
                    self.p,
                );
                let yr = mod_sub(mod_mul(lam, mod_sub(x1, xr, self.p), self.p), y1, self.p);
                Point::Aff { x: xr, y: yr }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut dummy = 0u64;
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn scalar_mul_counted(&self, mut k: u64, mut base: Point, ops: &mut u64) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_counted(acc, base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.double_counted(base, ops);
            }
        }
        acc
    }

    pub fn scalar_mul(&self, k: u64, base: Point) -> Point {
        let mut dummy = 0u64;
        self.scalar_mul_counted(k, base, &mut dummy)
    }

    /// Exact Semaev 3rd summation polynomial S_3(x1, x2, x3) mod p.
    pub fn eval_s3(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.p;
        let diff = mod_sub(x1, x2, p);
        let diff2 = mod_mul(diff, diff, p);
        let x3_2 = mod_mul(x3, x3, p);
        let c2 = mod_mul(diff2, x3_2, p);

        let s = mod_add(x1, x2, p);
        let prod = mod_mul(x1, x2, p);
        let inner = mod_add(
            mod_mul(s, mod_add(prod, self.a, p), p),
            mod_mul(2, self.b, p),
            p,
        );
        let c1 = mod_mul(mod_mul(2, inner, p), x3, p);

        let pa = mod_sub(prod, self.a, p);
        let c0 = mod_sub(
            mod_mul(pa, pa, p),
            mod_mul(mod_mul(4, self.b, p), s, p),
            p,
        );
        mod_add(mod_sub(c2, c1, p), c0, p)
    }

    /// Brute-force Legendre point count (used in tests to cross-check BSGS).
    pub fn brute_order(&self) -> u64 {
        let mut total: i64 = (self.p as i64) + 1;
        for x in 0..self.p {
            total += i64::from(legendre_sym(self.rhs(x), self.p));
        }
        total as u64
    }
}

/// Find a strictly prime-order curve E(F_p) with p in (2^(bits-1), 2^bits) and generator G.
/// Uses exact BSGS inside the Hasse interval [p+1 - 2*sqrt(p), p+1 + 2*sqrt(p)].
pub fn find_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> (Curve, Point) {
    assert!((10..=28).contains(&bits));
    let lo = (1u64 << (bits - 1)) + 1;
    let hi = (1u64 << bits) - 1;
    loop {
        let mut p = rng.gen_range(lo, hi) | 1;
        while p < hi && !is_prime_u64(p) {
            p += 2;
        }
        if p >= hi || !is_prime_u64(p) {
            continue;
        }
        let two_sqrt = (2.0 * (p as f64).sqrt()).floor() as u64 + 2;
        let hasse_lo = (p + 1).saturating_sub(two_sqrt);
        let hasse_hi = p + 1 + two_sqrt;
        let span = hasse_hi - hasse_lo + 1;
        let m = ((span as f64).sqrt().ceil() as u64).max(2);

        for _ in 0..24 {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            let disc = mod_add(
                mod_mul(4, mod_mul(a, mod_mul(a, a, p), p), p),
                mod_mul(27, mod_mul(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            let tmp_curve = Curve {
                bits,
                p,
                a,
                b,
                order: 0,
            };
            // Find a non-identity affine point G with y != 0
            let mut g_opt = None;
            let start_x = rng.gen_range(1, p);
            for offset in 0..64 {
                let x = (start_x + offset) % p;
                if let Some(y) = mod_sqrt(tmp_curve.rhs(x), p) {
                    if y != 0 {
                        g_opt = Some(Point::Aff { x, y });
                        break;
                    }
                }
            }
            let Some(g) = g_opt else {
                continue;
            };

            // BSGS for multiples killing G inside [hasse_lo, hasse_hi]:
            // Store [-j]G -> j, and step gamma = [hasse_lo + i*m]G so gamma == [-j]G
            // implies [hasse_lo + i*m + j]G = Inf.
            let mut baby: HashMap<Point, u64> = HashMap::with_capacity((m as usize) + 1);
            let mut cur = Point::Inf;
            let mut hit_small = false;
            for j in 0..m {
                if j > 0 && cur == Point::Inf {
                    hit_small = true;
                    break;
                }
                baby.entry(tmp_curve.neg(cur)).or_insert(j);
                cur = tmp_curve.add(cur, g);
            }
            if hit_small {
                continue;
            }
            let giant_step = tmp_curve.scalar_mul(m, g);
            let mut gamma = tmp_curve.scalar_mul(hasse_lo, g);
            let steps = span / m + 2;
            let mut order_cand = None;
            for i in 0..=steps {
                if let Some(&j) = baby.get(&gamma) {
                    let cand = hasse_lo + i * m + j;
                    if cand >= hasse_lo && cand <= hasse_hi && is_prime_u64(cand) {
                        order_cand = Some(cand);
                        break;
                    }
                }
                gamma = tmp_curve.add(gamma, giant_step);
            }
            if let Some(ord) = order_cand {
                // Mathematical uniqueness for p >= 2^10: prime `ord` in Hasse interval
                // with [ord]G = Inf and G != Inf uniquely proves #E(F_p) = ord.
                let curve = Curve {
                    bits,
                    p,
                    a,
                    b,
                    order: ord,
                };
                if curve.scalar_mul(ord, g) == Point::Inf {
                    return (curve, g);
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// O(1)-RAM W = 16 <-1>-Pollard Rho (Stateless 2-Cycle-Free Negation Walk)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k: u64,
    pub verified: bool,
    pub ops: u64,
    pub restarts: u64,
}

#[derive(Clone, Copy)]
struct StepEntry {
    pt: Point,
    a: u64,
    b: u64,
}

#[derive(Clone, Copy)]
struct WalkState {
    pt: Point,
    a: u64,
    b: u64,
}

fn step_w16_neg(
    curve: &Curve,
    table: &[StepEntry; 16],
    salt: u64,
    st: WalkState,
    ops: &mut u64,
) -> WalkState {
    let n = curve.order;
    let x_key = match st.pt {
        Point::Inf => 0u64,
        Point::Aff { x, .. } => x,
    };
    let base_idx = (mix64(x_key ^ salt) & 15) as usize;
    for off in 0..16usize {
        let idx = (base_idx + off) & 15;
        let e = table[idx];
        let pt1 = curve.add_counted(st.pt, e.pt, ops);
        let mut a1 = mod_add(st.a, e.a, n);
        let mut b1 = mod_add(st.b, e.b, n);
        let (pt_n, flipped) = curve.normalize_neg(pt1);
        if flipped {
            a1 = if a1 == 0 { 0 } else { n - a1 };
            b1 = if b1 == 0 { 0 } else { n - b1 };
        }
        let next_x = match pt_n {
            Point::Inf => 0u64,
            Point::Aff { x, .. } => x,
        };
        let next_idx = (mix64(next_x ^ salt) & 15) as usize;
        // Stateless 1-cycle & 2-cycle negation-bounce rejection:
        // avoid fixed points (pt_n == st.pt) and direct 2-cycles (flipped && next_idx == idx).
        if pt_n != st.pt && !(flipped && next_idx == idx) {
            return WalkState {
                pt: pt_n,
                a: a1,
                b: b1,
            };
        }
    }
    // Fallback (unreachable on prime-order curves with distinct table entries)
    let e = table[base_idx];
    let pt1 = curve.add_counted(st.pt, e.pt, ops);
    let mut a1 = mod_add(st.a, e.a, n);
    let mut b1 = mod_add(st.b, e.b, n);
    let (pt_n, flipped) = curve.normalize_neg(pt1);
    if flipped {
        a1 = if a1 == 0 { 0 } else { n - a1 };
        b1 = if b1 == 0 { 0 } else { n - b1 };
    }
    WalkState {
        pt: pt_n,
        a: a1,
        b: b1,
    }
}

fn brent_w16_neg_core(
    curve: &Curve,
    g: Point,
    target: Point,
    table: &[StepEntry; 16],
    init_states: &[WalkState],
    rng: &mut SplitMix64,
) -> RhoResult {
    let n = curve.order;
    let mut ops = 0u64;
    let mut restarts = 0u64;

    loop {
        let salt = rng.next_u64();
        let mut hare = if (restarts as usize) < init_states.len() {
            init_states[restarts as usize]
        } else {
            let a0 = rng.gen_range(1, n);
            let b0 = rng.gen_range(1, n);
            let p_init = curve.add_counted(
                curve.scalar_mul_counted(a0, g, &mut ops),
                curve.scalar_mul_counted(b0, target, &mut ops),
                &mut ops,
            );
            let (pn, fl) = curve.normalize_neg(p_init);
            WalkState {
                pt: pn,
                a: if fl && a0 != 0 { n - a0 } else { a0 },
                b: if fl && b0 != 0 { n - b0 } else { b0 },
            }
        };

        let mut tort = hare;
        let mut power = 1u64;
        let mut lam = 0u64;
        let max_steps = 8 * ((n as f64).sqrt() as u64 + 64);

        let mut solved_k: Option<u64> = None;
        for _ in 0..max_steps {
            if lam == power {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_w16_neg(curve, table, salt, hare, &mut ops);
            lam += 1;

            if hare.pt == tort.pt {
                // Same normalized affine point -> [a_h - a_t]G = [b_t - b_h]Target
                let a_diff = mod_sub(hare.a, tort.a, n);
                let b_diff = mod_sub(tort.b, hare.b, n);
                if b_diff != 0 {
                    if let Some(inv_b) = mod_inv(b_diff, n) {
                        let k_cand = mod_mul(a_diff, inv_b, n);
                        if curve.scalar_mul(k_cand, g) == target {
                            solved_k = Some(k_cand);
                        } else {
                            let neg_k = if k_cand == 0 { 0 } else { n - k_cand };
                            if curve.scalar_mul(neg_k, g) == target {
                                solved_k = Some(neg_k);
                            }
                        }
                    }
                }
                break;
            }
        }

        if let Some(k) = solved_k {
            return RhoResult {
                k,
                verified: curve.scalar_mul(k, g) == target,
                ops,
                restarts,
            };
        }
        restarts += 1;
    }
}

/// Cold `W = 16` `<-1>`-Pollard rho solving `[k]G = target` with `O(1)` RAM.
pub fn pollard_rho_w16_neg(
    curve: &Curve,
    g: Point,
    target: Point,
    rng: &mut SplitMix64,
) -> RhoResult {
    let n = curve.order;
    let mut table = [StepEntry {
        pt: Point::Inf,
        a: 0,
        b: 0,
    }; 16];
    for entry in &mut table {
        let a = rng.gen_range(1, n);
        let b = rng.gen_range(1, n);
        let pt = curve.add(curve.scalar_mul(a, g), curve.scalar_mul(b, target));
        *entry = StepEntry { pt, a, b };
    }
    let a0 = rng.gen_range(1, n);
    let b0 = rng.gen_range(1, n);
    let p0 = curve.add(curve.scalar_mul(a0, g), curve.scalar_mul(b0, target));
    let (pn, fl) = curve.normalize_neg(p0);
    let init = [WalkState {
        pt: pn,
        a: if fl && a0 != 0 { n - a0 } else { a0 },
        b: if fl && b0 != 0 { n - b0 } else { b0 },
    }];
    brent_w16_neg_core(curve, g, target, &table, &init, rng)
}

/// `EC-LCG` 16-state prefix-seeded `W = 16` `<-1>`-Pollard rho:
/// builds the 16 step entries directly from `prefix[j] = P_0 + [j]G` (`j = 0..15`)
/// and seeds the start state from `prefix[start_idx]`.
pub fn eclcg_16prefix_seeded_rho(
    curve: &Curve,
    g: Point,
    prefix: &[Point; 16],
    rng: &mut SplitMix64,
) -> RhoResult {
    let n = curve.order;
    let mut table = [StepEntry {
        pt: Point::Inf,
        a: 0,
        b: 0,
    }; 16];
    for (j, entry) in table.iter_mut().enumerate() {
        let alpha = rng.gen_range(1, n);
        let beta = rng.gen_range(1, n);
        let pt = curve.add(curve.scalar_mul(alpha, g), curve.scalar_mul(beta, prefix[j]));
        // Because prefix[j] = P_0 + [j]G, [alpha]G + [beta]prefix[j] = [alpha + j*beta]G + [beta]P_0.
        let eff_a = mod_add(alpha, mod_mul(j as u64, beta, n), n);
        *entry = StepEntry {
            pt,
            a: eff_a,
            b: beta,
        };
    }
    let start_j = (rng.next_u64() & 15) as usize;
    let alpha0 = rng.gen_range(1, n);
    let p0 = curve.add(curve.scalar_mul(alpha0, g), prefix[start_j]);
    let (pn, fl) = curve.normalize_neg(p0);
    let eff_a0 = mod_add(alpha0, start_j as u64, n);
    let init = [WalkState {
        pt: pn,
        a: if fl && eff_a0 != 0 { n - eff_a0 } else { eff_a0 },
        b: if fl { n - 1 } else { 1 },
    }];
    brent_w16_neg_core(curve, g, prefix[0], &table, &init, rng)
}

// ---------------------------------------------------------------------------
// Dual_EC_DRBG Exact Engine
// ---------------------------------------------------------------------------

#[inline]
pub fn dual_ec_phi(x: u64, order: u64) -> u64 {
    let v = x % order;
    if v == 0 {
        1
    } else {
        v
    }
}

#[inline]
pub fn dual_ec_trunc_mask(bits: u32, trunc_top_bits: u32) -> u64 {
    (1u64 << (bits - trunc_top_bits)) - 1
}

/// Generate `count` Dual_EC outputs `(r_1..r_count)` and states `(s_1..s_count)`
/// where `r_i = x([s_i]Q) & mask` and `s_{i+1} = phi(x([s_i]P))`.
pub fn dual_ec_generate(
    curve: &Curve,
    p_pt: Point,
    q_pt: Point,
    s1: u64,
    trunc_top_bits: u32,
    count: usize,
) -> (Vec<u64>, Vec<u64>) {
    let mask = dual_ec_trunc_mask(curve.bits, trunc_top_bits);
    let mut states = Vec::with_capacity(count);
    let mut outputs = Vec::with_capacity(count);
    let mut s = s1;
    for _ in 0..count {
        states.push(s);
        let q_out = curve.scalar_mul(s, q_pt);
        let rx = match q_out {
            Point::Aff { x, .. } => x & mask,
            Point::Inf => 0,
        };
        outputs.push(rx);
        let p_next = curve.scalar_mul(s, p_pt);
        let sx = match p_next {
            Point::Aff { x, .. } => dual_ec_phi(x, curve.order),
            Point::Inf => 1,
        };
        s = sx;
    }
    (states, outputs)
}

#[derive(Clone, Debug)]
pub struct DualEcAttackResult {
    pub recovered_s2: Option<u64>,
    pub state_exact: bool,
    pub future_matches: usize,
    pub future_total: usize,
    pub prefix_trials: u64,
    pub valid_lifts: u64,
    pub ec_group_ops: u64,
    pub r2_candidates: usize,
}

/// Exact Dual_EC trapdoor backdoor attack given `d = dlog_Q(P)` (`P = [d]Q`),
/// truncated `r_1`, check output `r_2` (and `r_3` only if multiple prefixes collide on `r_2`),
/// predicting `r_3..r_{2+future_len}`.
#[allow(clippy::too_many_arguments)]
pub fn dual_ec_trapdoor_attack(
    curve: &Curve,
    p_pt: Point,
    q_pt: Point,
    trapdoor_d: u64,
    trunc_top_bits: u32,
    r1: u64,
    r2: u64,
    true_s2: u64,
    true_future: &[u64],
) -> DualEcAttackResult {
    let shift = curve.bits - trunc_top_bits;
    let mask = (1u64 << shift) - 1;
    let total_hi = 1u64 << trunc_top_bits;

    let mut prefix_trials = 0u64;
    let mut valid_lifts = 0u64;
    let mut ec_group_ops = 0u64;
    let mut r2_candidates = 0usize;
    let mut chosen_s2: Option<u64> = None;

    for hi in 0..total_hi {
        prefix_trials += 1;
        let x_cand = (hi << shift) | r1;
        if x_cand >= curve.p {
            continue;
        }
        let Some(y_cand) = mod_sqrt(curve.rhs(x_cand), curve.p) else {
            continue;
        };
        valid_lifts += 1;
        let r1_pt = Point::Aff {
            x: x_cand,
            y: y_cand,
        };
        // Core trapdoor identity: [d]R_1 = [d]([s_1]Q) = [s_1]([d]Q) = [s_1]P.
        // Because x(-T) = x(T), the y-sign of R_1 is irrelevant.
        let t_pt = curve.scalar_mul_counted(trapdoor_d, r1_pt, &mut ec_group_ops);
        let s2_cand = match t_pt {
            Point::Aff { x, .. } => dual_ec_phi(x, curve.order),
            Point::Inf => 1,
        };
        let q2 = curve.scalar_mul_counted(s2_cand, q_pt, &mut ec_group_ops);
        let r2_cand = match q2 {
            Point::Aff { x, .. } => x & mask,
            Point::Inf => 0,
        };
        if r2_cand == r2 {
            r2_candidates += 1;
            // Confirm immediately if b >= 16 or check r_3 on small 12..14b curves
            if curve.bits >= 16 || true_future.is_empty() {
                chosen_s2 = Some(s2_cand);
                break;
            }
            let p2 = curve.scalar_mul_counted(s2_cand, p_pt, &mut ec_group_ops);
            let s3c = match p2 {
                Point::Aff { x, .. } => dual_ec_phi(x, curve.order),
                Point::Inf => 1,
            };
            let q3 = curve.scalar_mul_counted(s3c, q_pt, &mut ec_group_ops);
            let r3c = match q3 {
                Point::Aff { x, .. } => x & mask,
                Point::Inf => 0,
            };
            if r3c == true_future[0] {
                chosen_s2 = Some(s2_cand);
                break;
            }
        }
    }

    let mut future_matches = 0usize;
    let state_exact = chosen_s2 == Some(true_s2);
    if let Some(s2_rec) = chosen_s2 {
        let (_, pred_all) =
            dual_ec_generate(curve, p_pt, q_pt, s2_rec, trunc_top_bits, 1 + true_future.len());
        for (pred, &truth) in pred_all.iter().skip(1).zip(true_future.iter()) {
            if *pred == truth {
                future_matches += 1;
            }
        }
    }

    DualEcAttackResult {
        recovered_s2: chosen_s2,
        state_exact,
        future_matches,
        future_total: true_future.len(),
        prefix_trials,
        valid_lifts,
        ec_group_ops,
        r2_candidates,
    }
}

// ---------------------------------------------------------------------------
// EC-LCG Exact S_3 Truncated-LSB Recovery Engine
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct EclcgAttackResult {
    pub state_exact: bool,
    pub future_matches: usize,
    pub future_total: usize,
    pub s3_evals: u64,
    pub ec_group_ops: u64,
    pub surviving_pairs: usize,
}

/// Recover exact `(P_0, P_1, P_2)` from `t`-bit LSB-truncated outputs `(tx_0, tx_1, tx_2)`
/// using Semaev's `S_3(x_i, x_G, x_{i+1}) == 0 mod p` and predict `P_3..P_{2+future_len}`.
pub fn eclcg_s3_truncated_attack(
    curve: &Curve,
    g: Point,
    trunc_lsb_bits: u32,
    tx0: u64,
    tx1: u64,
    tx2: u64,
    true_states: &[Point],
) -> EclcgAttackResult {
    let gx = match g {
        Point::Aff { x, .. } => x,
        Point::Inf => panic!("G must be affine"),
    };
    let n_cand = 1u64 << trunc_lsb_bits;
    let mut s3_evals = 0u64;
    let mut ec_group_ops = 0u64;
    let mut pairs = Vec::new();

    for l0 in 0..n_cand {
        let x0 = (tx0 << trunc_lsb_bits) | l0;
        if x0 >= curve.p {
            continue;
        }
        for l1 in 0..n_cand {
            let x1 = (tx1 << trunc_lsb_bits) | l1;
            if x1 >= curve.p {
                continue;
            }
            s3_evals += 1;
            if curve.eval_s3(x0, gx, x1) == 0 {
                pairs.push((x0, x1));
            }
        }
    }

    let surviving_pairs = pairs.len();
    let mut recovered_p0: Option<Point> = None;

    'outer: for &(x0, x1) in &pairs {
        for l2 in 0..n_cand {
            let x2 = (tx2 << trunc_lsb_bits) | l2;
            if x2 >= curve.p || x2 == x0 {
                continue;
            }
            s3_evals += 1;
            if curve.eval_s3(x1, gx, x2) == 0 {
                if let Some(y0) = mod_sqrt(curve.rhs(x0), curve.p) {
                    let lifts = [
                        Point::Aff { x: x0, y: y0 },
                        Point::Aff {
                            x: x0,
                            y: if y0 == 0 { 0 } else { curve.p - y0 },
                        },
                    ];
                    for cand_p0 in lifts {
                        let cand_p1 = curve.add_counted(cand_p0, g, &mut ec_group_ops);
                        if let Point::Aff { x: px1, .. } = cand_p1 {
                            if px1 == x1 {
                                let cand_p2 = curve.add_counted(cand_p1, g, &mut ec_group_ops);
                                if let Point::Aff { x: px2, .. } = cand_p2 {
                                    if px2 == x2 {
                                        recovered_p0 = Some(cand_p0);
                                        break 'outer;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    let future_total = true_states.len().saturating_sub(3);
    let mut future_matches = 0usize;
    let mut state_exact = false;

    if let Some(p0_rec) = recovered_p0 {
        let p1_rec = curve.add_counted(p0_rec, g, &mut ec_group_ops);
        let p2_rec = curve.add_counted(p1_rec, g, &mut ec_group_ops);
        state_exact =
            p0_rec == true_states[0] && p1_rec == true_states[1] && p2_rec == true_states[2];
        let mut cur = p2_rec;
        for &truth in true_states.iter().skip(3) {
            cur = curve.add_counted(cur, g, &mut ec_group_ops);
            if cur == truth {
                future_matches += 1;
            }
        }
    }

    EclcgAttackResult {
        state_exact,
        future_matches,
        future_total,
        s3_evals,
        ec_group_ops,
        surviving_pairs,
    }
}

// ---------------------------------------------------------------------------
// Statistics: OLS, ROC-AUC, Miller-Madow MI_bc, Welch Z, Ridge Regression
// ---------------------------------------------------------------------------

pub fn ols_slope(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    assert!(xs.len() == ys.len() && xs.len() >= 2);
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        sxx += dx * dx;
        sxy += dx * (y - my);
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    (slope, intercept)
}

/// Exact Mann-Whitney U ROC-AUC with average-rank tie handling and null Z-score.
pub fn roc_auc(scores: &[f64], labels: &[bool]) -> (f64, f64) {
    assert_eq!(scores.len(), labels.len());
    let mut order: Vec<usize> = (0..scores.len()).collect();
    order.sort_by(|&i, &j| scores[i].total_cmp(&scores[j]));

    let mut n_pos = 0usize;
    let mut n_neg = 0usize;
    for &l in labels {
        if l {
            n_pos += 1;
        } else {
            n_neg += 1;
        }
    }
    if n_pos == 0 || n_neg == 0 {
        return (0.5, 0.0);
    }

    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < order.len() {
        let mut j = i + 1;
        while j < order.len() && scores[order[j]] == scores[order[i]] {
            j += 1;
        }
        // Average 1-based rank for indices [i, j)
        let avg_rank = 0.5 * ((i + 1) as f64 + (j as f64));
        for &idx in &order[i..j] {
            if labels[idx] {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    let np = n_pos as f64;
    let nn = n_neg as f64;
    let u = rank_sum_pos - 0.5 * np * (np + 1.0);
    let auc = u / (np * nn);
    let se = ((np + nn + 1.0) / (12.0 * np * nn)).sqrt();
    let z = (auc - 0.5) / se;
    (auc, z)
}

/// Miller-Madow bias-corrected mutual information (in bits) between a continuous
/// score (discretized into `k_bins` equal-frequency quantile bins) and a binary label.
pub fn mi_miller_madow(scores: &[f64], labels: &[bool], k_bins: usize) -> f64 {
    let n = scores.len();
    assert_eq!(n, labels.len());
    if n == 0 || k_bins < 2 {
        return 0.0;
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| scores[i].total_cmp(&scores[j]));

    let mut counts = vec![[0usize; 2]; k_bins];
    let mut tot_y = [0usize; 2];
    for (rank, &idx) in order.iter().enumerate() {
        let bin = (rank * k_bins) / n;
        let y = usize::from(labels[idx]);
        counts[bin][y] += 1;
        tot_y[y] += 1;
    }

    let nf = n as f64;
    let mut i_hat = 0.0f64;
    let mut non_empty_bins = 0usize;
    for c in &counts {
        let bx = c[0] + c[1];
        if bx == 0 {
            continue;
        }
        non_empty_bins += 1;
        for (y, &cxy) in c.iter().enumerate() {
            if cxy > 0 && tot_y[y] > 0 {
                let pxy = (cxy as f64) / nf;
                let px = (bx as f64) / nf;
                let py = (tot_y[y] as f64) / nf;
                i_hat += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let df = (non_empty_bins.saturating_sub(1)) as f64;
    let bias = df / (2.0 * nf * LN_2);
    (i_hat - bias).max(0.0)
}

/// Two-sample Welch Z-statistic comparing means of `a` and `b` (`(mean_a - mean_b) / se`).
pub fn welch_z(a: &[f64], b: &[f64]) -> f64 {
    let na = a.len() as f64;
    let nb = b.len() as f64;
    let ma = a.iter().sum::<f64>() / na;
    let mb = b.iter().sum::<f64>() / nb;
    let va = a.iter().map(|x| (x - ma) * (x - ma)).sum::<f64>() / (na - 1.0);
    let vb = b.iter().map(|x| (x - mb) * (x - mb)).sum::<f64>() / (nb - 1.0);
    let se = (va / na + vb / nb).sqrt();
    if se == 0.0 {
        0.0
    } else {
        (ma - mb) / se
    }
}

/// Solve small `d x d` linear system `A w = rhs` by Gaussian elimination with partial pivoting.
fn solve_linear(mut a: Vec<Vec<f64>>, mut rhs: Vec<f64>) -> Vec<f64> {
    let d = rhs.len();
    for col in 0..d {
        let mut piv = col;
        let mut best = a[col][col].abs();
        for (r, row) in a.iter().enumerate().skip(col + 1) {
            if row[col].abs() > best {
                best = row[col].abs();
                piv = r;
            }
        }
        a.swap(col, piv);
        rhs.swap(col, piv);
        let diag = a[col][col];
        if diag.abs() < 1e-12 {
            continue;
        }
        let piv_row = a[col].clone();
        for r in (col + 1)..d {
            let factor = a[r][col] / diag;
            for (dst, &src) in a[r][col..d].iter_mut().zip(piv_row[col..d].iter()) {
                *dst -= factor * src;
            }
            rhs[r] -= factor * rhs[col];
        }
    }
    let mut w = vec![0.0; d];
    for r in (0..d).rev() {
        let mut s = rhs[r];
        for c in (r + 1)..d {
            s -= a[r][c] * w[c];
        }
        let diag = a[r][r];
        w[r] = if diag.abs() < 1e-12 { 0.0 } else { s / diag };
    }
    w
}

/// 2-fold strictly out-of-sample ridge regression predictions for `features` -> `labels`.
pub fn ridge_cv_predict(features: &[Vec<f64>], labels: &[bool], lambda: f64) -> Vec<f64> {
    let n = features.len();
    let d = features[0].len();
    let mid = n / 2;
    let mut preds = vec![0.0; n];

    let fit_predict = |tr_range: std::ops::Range<usize>,
                       te_range: std::ops::Range<usize>,
                       out: &mut [f64]| {
        let mut xtx = vec![vec![0.0; d]; d];
        let mut xty = vec![0.0; d];
        for i in tr_range {
            let y = if labels[i] { 1.0 } else { 0.0 };
            let f = &features[i];
            for r in 0..d {
                xty[r] += f[r] * y;
                for c in 0..d {
                    xtx[r][c] += f[r] * f[c];
                }
            }
        }
        for (i, row) in xtx.iter_mut().enumerate() {
            row[i] += lambda;
        }
        let w = solve_linear(xtx, xty);
        for i in te_range {
            let mut s = 0.0;
            for (wj, &fj) in w.iter().zip(features[i].iter()) {
                s += wj * fj;
            }
            out[i] = s;
        }
    };

    fit_predict(0..mid, mid..n, &mut preds);
    fit_predict(mid..n, 0..mid, &mut preds);
    preds
}

// ---------------------------------------------------------------------------
// Full Experiment Structures & Panels 1-4 Execution
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct Panel1Row {
    pub curve_id: usize,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub trapdoor_verified: bool,
    pub state_exact: bool,
    pub future_matches: usize,
    pub future_total: usize,
    pub prefix_trials: u64,
    pub valid_lifts: u64,
    pub backdoor_ec_ops: u64,
    pub r2_candidates: usize,
    pub cold_rho_verified: bool,
    pub cold_rho_ops: u64,
    pub cold_rho_restarts: u64,
}

#[derive(Clone, Debug)]
pub struct Panel2Row {
    pub curve_id: usize,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub s3_ground_checks_passed: usize,
    pub s3_ground_checks_total: usize,
    pub state_exact: bool,
    pub future_matches: usize,
    pub future_total: usize,
    pub s3_evals: u64,
    pub ec_group_ops: u64,
    pub surviving_pairs: usize,
}

#[derive(Clone, Debug)]
pub struct LeakageMetric {
    pub observable: String,
    pub target: String,
    pub n_samples: usize,
    pub auc: f64,
    pub auc_z: f64,
    pub mi_bc_bits: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Results {
    pub total_dual_ec_pairs: usize,
    pub total_eclcg_seeds: usize,
    pub cold_dual_ec_recoveries: usize,
    pub trapdoor_dual_ec_recoveries: usize,
    pub trapdoor_dual_ec_auc: f64,
    pub trapdoor_dual_ec_mi_bits: f64,
    pub cold_eclcg_seed_recoveries: usize,
    pub dual_ec_metrics: Vec<LeakageMetric>,
    pub eclcg_metrics: Vec<LeakageMetric>,
}

#[derive(Clone, Debug)]
pub struct Panel4CurveRow {
    pub curve_id: usize,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub cold_rho_verified: usize,
    pub cold_rho_mean_ops: f64,
    pub cold_rho_mean_s: f64,
    pub cold_rho_restarts: u64,
    pub seeded_rho_verified: usize,
    pub seeded_rho_mean_ops: f64,
    pub seeded_rho_mean_s: f64,
    pub seeded_rho_restarts: u64,
}

#[derive(Clone, Debug)]
pub struct FullResults {
    pub wall_s: f64,
    pub panel1_rows: Vec<Panel1Row>,
    pub panel2_rows: Vec<Panel2Row>,
    pub panel3: Panel3Results,
    pub panel4_rows: Vec<Panel4CurveRow>,
    pub cold_rho_all_s: Vec<f64>,
    pub seeded_rho_all_s: Vec<f64>,
    pub cold_rho_all_log_ops: Vec<f64>,
    pub seeded_rho_all_log_ops: Vec<f64>,
}

pub fn run_all_panels(seeds: &SeedConfig) -> FullResults {
    let t0 = std::time::Instant::now();

    // -----------------------------------------------------------------------
    // PANEL 1: 24 Prime-Order Curves (12b..22b), Dual_EC_DRBG Backdoor vs Cold Rho
    // -----------------------------------------------------------------------
    let mut rng_p1_curve = SplitMix64::new(seeds.panel1_curve_gen);
    let mut rng_p1_key = SplitMix64::new(seeds.panel1_dual_ec_keys);
    let mut rng_p1_rho = SplitMix64::new(seeds.panel1_cold_rho_rng);

    let p1_bits_sched = [12u32, 14, 16, 18, 20, 22];
    let mut panel1_rows = Vec::with_capacity(24);
    let mut p1_id = 0usize;

    for &bits in &p1_bits_sched {
        for _ in 0..4 {
            let (curve, p_pt) = find_prime_order_curve(bits, &mut rng_p1_curve);
            let e = rng_p1_key.gen_range(2, curve.order - 2);
            let q_pt = curve.scalar_mul(e, p_pt);
            let d = mod_inv(e, curve.order).expect("prime order");
            let trapdoor_verified = curve.scalar_mul(d, q_pt) == p_pt;
            assert!(trapdoor_verified, "Dual_EC trapdoor [d]Q == P failed");

            let s1 = rng_p1_key.gen_range(2, curve.order - 1);
            let (states, outputs) = dual_ec_generate(&curve, p_pt, q_pt, s1, 4, 12);
            let atk = dual_ec_trapdoor_attack(
                &curve,
                p_pt,
                q_pt,
                d,
                4,
                outputs[0],
                outputs[1],
                states[1],
                &outputs[2..12],
            );
            assert!(atk.state_exact, "Panel 1 Dual_EC backdoor failed state recovery");
            assert_eq!(atk.future_matches, 10, "Panel 1 Dual_EC missed future output");

            // Cold W=16 <-1>-Pollard rho solving d = dlog_Q(P)
            let rho = pollard_rho_w16_neg(&curve, q_pt, p_pt, &mut rng_p1_rho);
            assert!(rho.verified && rho.k == d, "Panel 1 cold rho failed");

            panel1_rows.push(Panel1Row {
                curve_id: p1_id,
                bits,
                p: curve.p,
                a: curve.a,
                b: curve.b,
                order: curve.order,
                trapdoor_verified,
                state_exact: atk.state_exact,
                future_matches: atk.future_matches,
                future_total: atk.future_total,
                prefix_trials: atk.prefix_trials,
                valid_lifts: atk.valid_lifts,
                backdoor_ec_ops: atk.ec_group_ops,
                r2_candidates: atk.r2_candidates,
                cold_rho_verified: rho.verified,
                cold_rho_ops: rho.ops,
                cold_rho_restarts: rho.restarts,
            });
            p1_id += 1;
        }
    }

    // -----------------------------------------------------------------------
    // SHARED COLD CORPUS: 28 Prime-Order Curves (12b..18b, 4 per bit-size)
    // -----------------------------------------------------------------------
    let mut rng_cold_curve = SplitMix64::new(seeds.cold_corpus_curve_gen);
    let cold_bits_sched = [12u32, 13, 14, 15, 16, 17, 18];
    let mut cold_corpus: Vec<(Curve, Point)> = Vec::with_capacity(28);
    for &bits in &cold_bits_sched {
        for _ in 0..4 {
            cold_corpus.push(find_prime_order_curve(bits, &mut rng_cold_curve));
        }
    }

    // -----------------------------------------------------------------------
    // PANEL 2: EC-LCG S_3 Truncated-LSB (t=3) Recovery across 28 Curves
    // -----------------------------------------------------------------------
    let mut rng_p2 = SplitMix64::new(seeds.panel2_eclcg_seeds);
    let mut panel2_rows = Vec::with_capacity(28);
    for (cid, &(curve, g)) in cold_corpus.iter().enumerate() {
        let k0 = rng_p2.gen_range(2, curve.order - 20);
        let mut states = Vec::with_capacity(13);
        let mut cur = curve.scalar_mul(k0, g);
        states.push(cur);
        for _ in 0..12 {
            cur = curve.add(cur, g);
            states.push(cur);
        }
        let gx = match g {
            Point::Aff { x, .. } => x,
            Point::Inf => panic!("affine G"),
        };
        let mut s3_ok = 0usize;
        for i in 0..12 {
            if let (Point::Aff { x: xi, .. }, Point::Aff { x: xip1, .. }) =
                (states[i], states[i + 1])
            {
                if curve.eval_s3(xi, gx, xip1) == 0 {
                    s3_ok += 1;
                }
            }
        }
        assert_eq!(s3_ok, 12, "S_3 ground-truth identity failed");

        let x0 = match states[0] {
            Point::Aff { x, .. } => x,
            Point::Inf => panic!("affine"),
        };
        let x1 = match states[1] {
            Point::Aff { x, .. } => x,
            Point::Inf => panic!("affine"),
        };
        let x2 = match states[2] {
            Point::Aff { x, .. } => x,
            Point::Inf => panic!("affine"),
        };
        let atk = eclcg_s3_truncated_attack(&curve, g, 3, x0 >> 3, x1 >> 3, x2 >> 3, &states);
        assert!(atk.state_exact, "Panel 2 EC-LCG S_3 recovery failed");
        assert_eq!(atk.future_matches, 10, "Panel 2 EC-LCG prediction failed");

        panel2_rows.push(Panel2Row {
            curve_id: cid,
            bits: curve.bits,
            p: curve.p,
            order: curve.order,
            s3_ground_checks_passed: s3_ok,
            s3_ground_checks_total: 12,
            state_exact: atk.state_exact,
            future_matches: atk.future_matches,
            future_total: atk.future_total,
            s3_evals: atk.s3_evals,
            ec_group_ops: atk.ec_group_ops,
            surviving_pairs: atk.surviving_pairs,
        });
    }

    // -----------------------------------------------------------------------
    // PANEL 3A: Cold Backdoor-Free Dual_EC Zero-Leakage Audit (28,000 pairs)
    // -----------------------------------------------------------------------
    let mut rng_p3a = SplitMix64::new(seeds.panel3a_dual_ec_pairs);
    let mut rng_p3a_probe = SplitMix64::new(seeds.panel3a_cold_probe);

    let pairs_per_curve = 1000usize;
    let total_pairs = cold_corpus.len() * pairs_per_curve;

    let mut d_r1_norm = Vec::with_capacity(total_pairs);
    let mut d_leg_r1 = Vec::with_capacity(total_pairs);
    let mut d_s3_obs = Vec::with_capacity(total_pairs);
    let mut d_reg_msb = Vec::with_capacity(total_pairs);
    let mut d_reg_lsb = Vec::with_capacity(total_pairs);
    let mut d_trap_score = Vec::with_capacity(total_pairs);

    let mut y_s2_msb = Vec::with_capacity(total_pairs);
    let mut y_s2_lsb = Vec::with_capacity(total_pairs);
    let mut y_r2_msb = Vec::with_capacity(total_pairs);

    let mut cold_dual_ec_recoveries = 0usize;
    let mut trapdoor_dual_ec_recoveries = 0usize;

    for &(curve, p_pt) in &cold_corpus {
        let e = rng_p3a.gen_range(2, curve.order - 2);
        let q_pt = curve.scalar_mul(e, p_pt);
        let d_trap = mod_inv(e, curve.order).expect("prime order");
        assert_eq!(curve.scalar_mul(d_trap, q_pt), p_pt);

        let px = match p_pt {
            Point::Aff { x, .. } => x,
            Point::Inf => panic!("affine P"),
        };
        let mask = dual_ec_trunc_mask(curve.bits, 4);
        let max_r = (mask + 1) as f64;
        let half_r = 1u64 << (curve.bits - 5);
        let half_n = curve.order / 2;

        let mut feats_curve = Vec::with_capacity(pairs_per_curve);
        let mut msb_curve = Vec::with_capacity(pairs_per_curve);
        let mut lsb_curve = Vec::with_capacity(pairs_per_curve);

        for sample_i in 0..pairs_per_curve {
            let s1 = rng_p3a.gen_range(1, curve.order);
            let (st, out) = dual_ec_generate(&curve, p_pt, q_pt, s1, 4, 3);
            let r1 = out[0];
            let s2 = st[1];
            let r2 = out[1];

            let r1n = (r1 as f64) / max_r;
            let leg_x = f64::from(legendre_sym(r1, curve.p));
            let leg_rhs = f64::from(legendre_sym(curve.rhs(r1), curve.p));
            let s3_val = (curve.eval_s3(r1 % curve.p, px, r2 % curve.p) as f64) / (curve.p as f64);
            let par = (r1 & 1) as f64;

            d_r1_norm.push(r1n);
            d_leg_r1.push(0.5 * leg_x + 0.25 * leg_rhs + 0.1 * r1n);
            d_s3_obs.push(s3_val);
            d_trap_score.push((s2 as f64) / (curve.order as f64));

            let msb = s2 >= half_n;
            let lsb = (s2 & 1) == 1;
            let r2m = r2 >= half_r;
            y_s2_msb.push(msb);
            y_s2_lsb.push(lsb);
            y_r2_msb.push(r2m);

            feats_curve.push(vec![1.0, r1n, r1n * r1n, leg_x, leg_rhs, par]);
            msb_curve.push(msb);
            lsb_curve.push(lsb);

            // On sample 0 of each curve, run both trapdoor control and cold no-trapdoor probe
            if sample_i == 0 {
                let atk_t = dual_ec_trapdoor_attack(
                    &curve,
                    p_pt,
                    q_pt,
                    d_trap,
                    4,
                    r1,
                    r2,
                    s2,
                    &out[2..3],
                );
                if atk_t.state_exact {
                    trapdoor_dual_ec_recoveries += 1;
                }
                // Cold no-trapdoor probe: without knowing d, test 16 candidate lifts
                // with a cold guess d_cold (not equal to d_trap) derived from public (P, Q, r_1)
                let shift = curve.bits - 4;
                let mut cold_hit = false;
                let d_cold = rng_p3a_probe.gen_range(2, curve.order - 2);
                for hi in 0..16u64 {
                    let xc = (hi << shift) | r1;
                    if xc >= curve.p {
                        continue;
                    }
                    if let Some(yc) = mod_sqrt(curve.rhs(xc), curve.p) {
                        let t_cold = curve.scalar_mul(d_cold, Point::Aff { x: xc, y: yc });
                        if let Point::Aff { x: tx, .. } = t_cold {
                            let s2_guess = dual_ec_phi(tx, curve.order);
                            if s2_guess == s2 {
                                cold_hit = true;
                                break;
                            }
                        }
                    }
                }
                if cold_hit {
                    cold_dual_ec_recoveries += 1;
                }
            }
        }
        d_reg_msb.extend(ridge_cv_predict(&feats_curve, &msb_curve, 1e-2));
        d_reg_lsb.extend(ridge_cv_predict(&feats_curve, &lsb_curve, 1e-2));
    }

    let (trapdoor_dual_ec_auc, _) = roc_auc(&d_trap_score, &y_s2_msb);
    let trapdoor_dual_ec_mi_bits = mi_miller_madow(&d_trap_score, &y_s2_msb, 8);

    let mut dual_ec_metrics = Vec::new();
    let dual_ec_obs: [(&str, &[f64], &str, &[bool]); 6] = [
        ("r1_norm", &d_r1_norm, "MSB(s_2)", &y_s2_msb),
        ("r1_norm", &d_r1_norm, "LSB(s_2)", &y_s2_lsb),
        ("legendre_r1", &d_leg_r1, "MSB(s_2)", &y_s2_msb),
        ("s3_r1_xp_r2", &d_s3_obs, "MSB(r_2)", &y_r2_msb),
        ("quad_reg_cv", &d_reg_msb, "MSB(s_2)", &y_s2_msb),
        ("quad_reg_cv", &d_reg_lsb, "LSB(s_2)", &y_s2_lsb),
    ];
    for (oname, scores, tname, labels) in dual_ec_obs {
        let (auc, z) = roc_auc(scores, labels);
        let mi = mi_miller_madow(scores, labels, 8);
        dual_ec_metrics.push(LeakageMetric {
            observable: oname.to_string(),
            target: tname.to_string(),
            n_samples: scores.len(),
            auc,
            auc_z: z,
            mi_bc_bits: mi,
        });
    }

    // -----------------------------------------------------------------------
    // PANEL 3B: EC-LCG 16-State Prefix Zero Seed-k_0 Leakage (28,000 seeds)
    // -----------------------------------------------------------------------
    let mut rng_p3b = SplitMix64::new(seeds.panel3b_eclcg_prefixes);
    let seeds_per_curve = 1000usize;
    let total_seeds = cold_corpus.len() * seeds_per_curve;

    let mut e_sum_x = Vec::with_capacity(total_seeds);
    let mut e_leg_pat = Vec::with_capacity(total_seeds);
    let mut e_trans = Vec::with_capacity(total_seeds);
    let mut e_poly_msb = Vec::with_capacity(total_seeds);
    let mut e_poly_lsb = Vec::with_capacity(total_seeds);
    let mut e_poly_mod3 = Vec::with_capacity(total_seeds);

    let mut y_k0_msb = Vec::with_capacity(total_seeds);
    let mut y_k0_lsb = Vec::with_capacity(total_seeds);
    let mut y_k0_mod3 = Vec::with_capacity(total_seeds);

    let mut cold_eclcg_seed_recoveries = 0usize;

    for &(curve, g) in &cold_corpus {
        let pf = curve.p as f64;
        let half_n = curve.order / 2;

        let mut feats_curve = Vec::with_capacity(seeds_per_curve);
        let mut msb_curve = Vec::with_capacity(seeds_per_curve);
        let mut lsb_curve = Vec::with_capacity(seeds_per_curve);
        let mut mod3_curve = Vec::with_capacity(seeds_per_curve);

        for sample_i in 0..seeds_per_curve {
            let k0 = rng_p3b.gen_range(2, curve.order - 20);
            let mut cur = curve.scalar_mul(k0, g);
            let mut xs = [0u64; 16];
            let mut sum_mod = 0u64;
            let mut sum_raw = 0.0f64;
            let mut leg_bits = 0u32;
            let mut leg_pop = 0u32;
            for (j, slot) in xs.iter_mut().enumerate() {
                let xj = match cur {
                    Point::Aff { x, .. } => x,
                    Point::Inf => 0,
                };
                *slot = xj;
                sum_mod = mod_add(sum_mod, xj, curve.p);
                sum_raw += (xj as f64) / pf;
                if legendre_sym(xj, curve.p) == 1 {
                    leg_bits |= 1u32 << j;
                    leg_pop += 1;
                }
                if j + 1 < 16 {
                    cur = curve.add(cur, g);
                }
            }
            let mut asc_bits = 0u32;
            let mut asc_pop = 0u32;
            for j in 0..15 {
                if xs[j + 1] > xs[j] {
                    asc_bits |= 1u32 << j;
                    asc_pop += 1;
                }
            }

            let sum_x_norm = (sum_mod as f64) / pf;
            let leg_norm = f64::from(leg_bits) / 65536.0;
            let trans_norm = f64::from(asc_bits) / 32768.0;
            let x0n = (xs[0] as f64) / pf;
            let x15n = (xs[15] as f64) / pf;
            let mean_xn = sum_raw / 16.0;

            e_sum_x.push(sum_x_norm);
            e_leg_pat.push(leg_norm);
            e_trans.push(trans_norm);

            let msb = k0 >= half_n;
            let lsb = (k0 & 1) == 1;
            let m3 = k0.is_multiple_of(3);
            y_k0_msb.push(msb);
            y_k0_lsb.push(lsb);
            y_k0_mod3.push(m3);

            feats_curve.push(vec![
                1.0,
                x0n,
                x15n,
                mean_xn,
                sum_x_norm,
                f64::from(leg_pop) / 16.0,
                f64::from(asc_pop) / 15.0,
                x0n * x15n,
            ]);
            msb_curve.push(msb);
            lsb_curve.push(lsb);
            mod3_curve.push(m3);

            if sample_i == 0 {
                // Cold O(1) heuristic seed probe from prefix coordinates (16 guesses)
                let mut found = false;
                for &xj in &xs {
                    let cand = xj % curve.order;
                    if cand == k0 {
                        found = true;
                        break;
                    }
                }
                if found {
                    cold_eclcg_seed_recoveries += 1;
                }
            }
        }
        e_poly_msb.extend(ridge_cv_predict(&feats_curve, &msb_curve, 1e-2));
        e_poly_lsb.extend(ridge_cv_predict(&feats_curve, &lsb_curve, 1e-2));
        e_poly_mod3.extend(ridge_cv_predict(&feats_curve, &mod3_curve, 1e-2));
    }

    let mut eclcg_metrics = Vec::new();
    let eclcg_obs: [(&str, &[f64], &str, &[bool]); 9] = [
        ("sum_x_mod_p", &e_sum_x, "MSB(k_0)", &y_k0_msb),
        ("sum_x_mod_p", &e_sum_x, "LSB(k_0)", &y_k0_lsb),
        ("sum_x_mod_p", &e_sum_x, "k_0 mod 3", &y_k0_mod3),
        ("legendre_pattern", &e_leg_pat, "MSB(k_0)", &y_k0_msb),
        ("legendre_pattern", &e_leg_pat, "LSB(k_0)", &y_k0_lsb),
        ("x_transition_signs", &e_trans, "MSB(k_0)", &y_k0_msb),
        ("poly_features_cv", &e_poly_msb, "MSB(k_0)", &y_k0_msb),
        ("poly_features_cv", &e_poly_lsb, "LSB(k_0)", &y_k0_lsb),
        ("poly_features_cv", &e_poly_mod3, "k_0 mod 3", &y_k0_mod3),
    ];
    for (oname, scores, tname, labels) in eclcg_obs {
        let (auc, z) = roc_auc(scores, labels);
        let mi = mi_miller_madow(scores, labels, 8);
        eclcg_metrics.push(LeakageMetric {
            observable: oname.to_string(),
            target: tname.to_string(),
            n_samples: scores.len(),
            auc,
            auc_z: z,
            mi_bc_bits: mi,
        });
    }

    // -----------------------------------------------------------------------
    // PANEL 4: Head-to-Head Cold W=16 <-1>-Rho vs 16-Prefix-Seeded Rho (112 targets)
    // -----------------------------------------------------------------------
    let mut rng_p4_targets = SplitMix64::new(seeds.panel4_target_seeds);
    let mut rng_p4_cold = SplitMix64::new(seeds.panel4_cold_rho_rng);
    let mut rng_p4_seeded = SplitMix64::new(seeds.panel4_seeded_rho_rng);

    let mut panel4_rows = Vec::with_capacity(28);
    let mut cold_rho_all_s = Vec::with_capacity(112);
    let mut seeded_rho_all_s = Vec::with_capacity(112);
    let mut cold_rho_all_log_ops = Vec::with_capacity(112);
    let mut seeded_rho_all_log_ops = Vec::with_capacity(112);

    for (cid, &(curve, g)) in cold_corpus.iter().enumerate() {
        let sqrt_n = (curve.order as f64).sqrt();
        let mut c_ver = 0usize;
        let mut c_ops_sum = 0.0f64;
        let mut c_restarts = 0u64;
        let mut s_ver = 0usize;
        let mut s_ops_sum = 0.0f64;
        let mut s_restarts = 0u64;

        for _ in 0..4 {
            let k0 = rng_p4_targets.gen_range(2, curve.order - 20);
            let mut prefix = [Point::Inf; 16];
            let mut cur = curve.scalar_mul(k0, g);
            for slot in &mut prefix {
                *slot = cur;
                cur = curve.add(cur, g);
            }

            let res_cold = pollard_rho_w16_neg(&curve, g, prefix[0], &mut rng_p4_cold);
            assert!(res_cold.verified && res_cold.k == k0, "cold rho failed");
            c_ver += 1;
            c_ops_sum += res_cold.ops as f64;
            c_restarts += res_cold.restarts;
            cold_rho_all_s.push((res_cold.ops as f64) / sqrt_n);
            cold_rho_all_log_ops.push((res_cold.ops as f64).log2());

            let res_seeded = eclcg_16prefix_seeded_rho(&curve, g, &prefix, &mut rng_p4_seeded);
            assert!(res_seeded.verified && res_seeded.k == k0, "seeded rho failed");
            s_ver += 1;
            s_ops_sum += res_seeded.ops as f64;
            s_restarts += res_seeded.restarts;
            seeded_rho_all_s.push((res_seeded.ops as f64) / sqrt_n);
            seeded_rho_all_log_ops.push((res_seeded.ops as f64).log2());
        }

        let c_mean = c_ops_sum / 4.0;
        let s_mean = s_ops_sum / 4.0;
        panel4_rows.push(Panel4CurveRow {
            curve_id: cid,
            bits: curve.bits,
            p: curve.p,
            order: curve.order,
            cold_rho_verified: c_ver,
            cold_rho_mean_ops: c_mean,
            cold_rho_mean_s: c_mean / sqrt_n,
            cold_rho_restarts: c_restarts,
            seeded_rho_verified: s_ver,
            seeded_rho_mean_ops: s_mean,
            seeded_rho_mean_s: s_mean / sqrt_n,
            seeded_rho_restarts: s_restarts,
        });
    }

    let wall_s = t0.elapsed().as_secs_f64();

    FullResults {
        wall_s,
        panel1_rows,
        panel2_rows,
        panel3: Panel3Results {
            total_dual_ec_pairs: total_pairs,
            total_eclcg_seeds: total_seeds,
            cold_dual_ec_recoveries,
            trapdoor_dual_ec_recoveries,
            trapdoor_dual_ec_auc,
            trapdoor_dual_ec_mi_bits,
            cold_eclcg_seed_recoveries,
            dual_ec_metrics,
            eclcg_metrics,
        },
        panel4_rows,
        cold_rho_all_s,
        seeded_rho_all_s,
        cold_rho_all_log_ops,
        seeded_rho_all_log_ops,
    }
}

/// Format complete experiment results as canonical JSON (zero external crates).
pub fn to_json(res: &FullResults) -> String {
    // Panel 1 aggregates & OLS
    let p1_n = res.panel1_rows.len();
    let p1_states_ok = res.panel1_rows.iter().filter(|r| r.state_exact).count();
    let p1_fut_ok: usize = res.panel1_rows.iter().map(|r| r.future_matches).sum();
    let p1_fut_tot: usize = res.panel1_rows.iter().map(|r| r.future_total).sum();
    let p1_rho_ok = res.panel1_rows.iter().filter(|r| r.cold_rho_verified).count();

    let p1_xs: Vec<f64> = res.panel1_rows.iter().map(|r| (r.order as f64).log2()).collect();
    let p1_lifts_y: Vec<f64> = res
        .panel1_rows
        .iter()
        .map(|r| (r.valid_lifts as f64).log2())
        .collect();
    let p1_ecops_y: Vec<f64> = res
        .panel1_rows
        .iter()
        .map(|r| (r.backdoor_ec_ops as f64).log2())
        .collect();
    let p1_rho_y: Vec<f64> = res
        .panel1_rows
        .iter()
        .map(|r| (r.cold_rho_ops as f64).log2())
        .collect();
    let (p1_ols_lifts, _) = ols_slope(&p1_xs, &p1_lifts_y);
    let (p1_ols_ecops, _) = ols_slope(&p1_xs, &p1_ecops_y);
    let (p1_ols_cold_rho, _) = ols_slope(&p1_xs, &p1_rho_y);

    // Panel 1 per-bits summary
    let p1_bits = [12u32, 14, 16, 18, 20, 22];
    let mut p1_by_bits_json = Vec::new();
    let mut speedup_18_lifts = 0.0;
    let mut speedup_22_lifts = 0.0;
    let mut speedup_18_ecops = 0.0;
    let mut speedup_22_ecops = 0.0;
    for &b in &p1_bits {
        let rows: Vec<&Panel1Row> = res.panel1_rows.iter().filter(|r| r.bits == b).collect();
        let cnt = rows.len() as f64;
        let mean_n = rows.iter().map(|r| r.order as f64).sum::<f64>() / cnt;
        let mean_lifts = rows.iter().map(|r| r.valid_lifts as f64).sum::<f64>() / cnt;
        let mean_ecops = rows.iter().map(|r| r.backdoor_ec_ops as f64).sum::<f64>() / cnt;
        let mean_rho = rows.iter().map(|r| r.cold_rho_ops as f64).sum::<f64>() / cnt;
        let sp_lifts = mean_rho / mean_lifts;
        let sp_ecops = mean_rho / mean_ecops;
        if b == 18 {
            speedup_18_lifts = sp_lifts;
            speedup_18_ecops = sp_ecops;
        }
        if b == 22 {
            speedup_22_lifts = sp_lifts;
            speedup_22_ecops = sp_ecops;
        }
        p1_by_bits_json.push(format!(
            "    {{\"bits\": {}, \"curves\": {}, \"mean_n\": {:.2}, \"states_recovered\": {}, \"future_matches\": {}, \"mean_valid_lifts\": {:.3}, \"mean_backdoor_ec_ops\": {:.2}, \"mean_cold_rho_ops\": {:.2}, \"speedup_vs_rho_lifts\": {:.2}, \"speedup_vs_rho_ecops\": {:.2}}}",
            b,
            rows.len(),
            mean_n,
            rows.iter().filter(|r| r.state_exact).count(),
            rows.iter().map(|r| r.future_matches).sum::<usize>(),
            mean_lifts,
            mean_ecops,
            mean_rho,
            sp_lifts,
            sp_ecops
        ));
    }

    // Panel 2 aggregates & OLS
    let p2_n = res.panel2_rows.len();
    let p2_states_ok = res.panel2_rows.iter().filter(|r| r.state_exact).count();
    let p2_fut_ok: usize = res.panel2_rows.iter().map(|r| r.future_matches).sum();
    let p2_fut_tot: usize = res.panel2_rows.iter().map(|r| r.future_total).sum();
    let p2_s3_ok: usize = res
        .panel2_rows
        .iter()
        .map(|r| r.s3_ground_checks_passed)
        .sum();
    let p2_s3_tot: usize = res
        .panel2_rows
        .iter()
        .map(|r| r.s3_ground_checks_total)
        .sum();

    let p2_xs: Vec<f64> = res.panel2_rows.iter().map(|r| (r.order as f64).log2()).collect();
    let p2_s3_y: Vec<f64> = res
        .panel2_rows
        .iter()
        .map(|r| (r.s3_evals as f64).log2())
        .collect();
    let p2_ec_y: Vec<f64> = res
        .panel2_rows
        .iter()
        .map(|r| (r.ec_group_ops as f64).log2())
        .collect();
    let (p2_ols_s3, _) = ols_slope(&p2_xs, &p2_s3_y);
    let (p2_ols_ec, _) = ols_slope(&p2_xs, &p2_ec_y);

    let cold_bits = [12u32, 13, 14, 15, 16, 17, 18];
    let mut p2_by_bits_json = Vec::new();
    for &b in &cold_bits {
        let rows: Vec<&Panel2Row> = res.panel2_rows.iter().filter(|r| r.bits == b).collect();
        let cnt = rows.len() as f64;
        let mean_n = rows.iter().map(|r| r.order as f64).sum::<f64>() / cnt;
        let mean_s3 = rows.iter().map(|r| r.s3_evals as f64).sum::<f64>() / cnt;
        let mean_ec = rows.iter().map(|r| r.ec_group_ops as f64).sum::<f64>() / cnt;
        p2_by_bits_json.push(format!(
            "    {{\"bits\": {}, \"curves\": {}, \"mean_n\": {:.2}, \"states_recovered\": {}, \"future_matches\": {}, \"mean_s3_evals\": {:.2}, \"mean_ec_ops\": {:.2}}}",
            b,
            rows.len(),
            mean_n,
            rows.iter().filter(|r| r.state_exact).count(),
            rows.iter().map(|r| r.future_matches).sum::<usize>(),
            mean_s3,
            mean_ec
        ));
    }

    // Panel 3 aggregates
    let p3a_min_auc = res
        .panel3
        .dual_ec_metrics
        .iter()
        .map(|m| m.auc)
        .fold(f64::INFINITY, f64::min);
    let p3a_max_auc = res
        .panel3
        .dual_ec_metrics
        .iter()
        .map(|m| m.auc)
        .fold(f64::NEG_INFINITY, f64::max);
    let p3a_max_mi = res
        .panel3
        .dual_ec_metrics
        .iter()
        .map(|m| m.mi_bc_bits)
        .fold(0.0f64, f64::max);

    let p3b_min_auc = res
        .panel3
        .eclcg_metrics
        .iter()
        .map(|m| m.auc)
        .fold(f64::INFINITY, f64::min);
    let p3b_max_auc = res
        .panel3
        .eclcg_metrics
        .iter()
        .map(|m| m.auc)
        .fold(f64::NEG_INFINITY, f64::max);
    let p3b_max_mi = res
        .panel3
        .eclcg_metrics
        .iter()
        .map(|m| m.mi_bc_bits)
        .fold(0.0f64, f64::max);

    let fmt_metrics = |ms: &[LeakageMetric]| -> String {
        ms.iter()
            .map(|m| {
                format!(
                    "      {{\"observable\": \"{}\", \"target\": \"{}\", \"n_samples\": {}, \"auc\": {:.6}, \"auc_z\": {:.4}, \"mi_bc_bits\": {:.6}}}",
                    m.observable, m.target, m.n_samples, m.auc, m.auc_z, m.mi_bc_bits
                )
            })
            .collect::<Vec<_>>()
            .join(",\n")
    };

    // Panel 4 aggregates & OLS
    let p4_cold_ok: usize = res.panel4_rows.iter().map(|r| r.cold_rho_verified).sum();
    let p4_seeded_ok: usize = res.panel4_rows.iter().map(|r| r.seeded_rho_verified).sum();
    let p4_cold_restarts: u64 = res.panel4_rows.iter().map(|r| r.cold_rho_restarts).sum();
    let p4_seeded_restarts: u64 = res.panel4_rows.iter().map(|r| r.seeded_rho_restarts).sum();

    let p4_xs: Vec<f64> = res.panel4_rows.iter().map(|r| (r.order as f64).log2()).collect();
    let p4_cold_y: Vec<f64> = res
        .panel4_rows
        .iter()
        .map(|r| r.cold_rho_mean_ops.log2())
        .collect();
    let p4_seeded_y: Vec<f64> = res
        .panel4_rows
        .iter()
        .map(|r| r.seeded_rho_mean_ops.log2())
        .collect();
    let (p4_ols_cold, _) = ols_slope(&p4_xs, &p4_cold_y);
    let (p4_ols_seeded, _) = ols_slope(&p4_xs, &p4_seeded_y);

    let mean_cold_s =
        res.cold_rho_all_s.iter().sum::<f64>() / (res.cold_rho_all_s.len() as f64);
    let mean_seeded_s =
        res.seeded_rho_all_s.iter().sum::<f64>() / (res.seeded_rho_all_s.len() as f64);
    let ratio_seeded_over_cold = mean_seeded_s / mean_cold_s;
    let welch_z_s = welch_z(&res.seeded_rho_all_s, &res.cold_rho_all_s);
    let welch_z_log = welch_z(&res.seeded_rho_all_log_ops, &res.cold_rho_all_log_ops);

    let mut p4_by_bits_json = Vec::new();
    for &b in &cold_bits {
        let rows: Vec<&Panel4CurveRow> = res.panel4_rows.iter().filter(|r| r.bits == b).collect();
        let cnt = rows.len() as f64;
        let mean_n = rows.iter().map(|r| r.order as f64).sum::<f64>() / cnt;
        let cold_ops = rows.iter().map(|r| r.cold_rho_mean_ops).sum::<f64>() / cnt;
        let cold_s = rows.iter().map(|r| r.cold_rho_mean_s).sum::<f64>() / cnt;
        let seed_ops = rows.iter().map(|r| r.seeded_rho_mean_ops).sum::<f64>() / cnt;
        let seed_s = rows.iter().map(|r| r.seeded_rho_mean_s).sum::<f64>() / cnt;
        p4_by_bits_json.push(format!(
            "    {{\"bits\": {}, \"curves\": {}, \"targets\": {}, \"mean_n\": {:.2}, \"cold_rho_mean_ops\": {:.2}, \"cold_rho_mean_s\": {:.4}, \"seeded_rho_mean_ops\": {:.2}, \"seeded_rho_mean_s\": {:.4}, \"seeded_over_cold_ratio\": {:.4}}}",
            b,
            rows.len(),
            rows.len() * 4,
            mean_n,
            cold_ops,
            cold_s,
            seed_ops,
            seed_s,
            seed_ops / cold_ops
        ));
    }

    format!(
        "{{\n\
  \"study_id\": \"PRIME-DUAL-EC-DRBG-TRAPDOOR-ECLCG-VS-COLD-ECDLP-20261225\",\n\
  \"expspec_id\": \"EXP-PDEC-001\",\n\
  \"wall_s\": {:.4},\n\
  \"panel1_summary\": {{\n\
    \"total_curves\": {},\n\
    \"states_recovered\": {},\n\
    \"future_matches\": {},\n\
    \"future_total\": {},\n\
    \"cold_rho_verified\": {},\n\
    \"ols_slope_valid_lifts\": {:.6},\n\
    \"ols_slope_backdoor_ec_ops\": {:.6},\n\
    \"ols_slope_cold_rho_ops\": {:.6},\n\
    \"speedup_18b_lifts\": {:.3},\n\
    \"speedup_22b_lifts\": {:.3},\n\
    \"speedup_18b_ecops\": {:.3},\n\
    \"speedup_22b_ecops\": {:.3}\n\
  }},\n\
  \"panel1_by_bits\": [\n{}\n  ],\n\
  \"panel2_summary\": {{\n\
    \"total_curves\": {},\n\
    \"s3_ground_checks_passed\": {},\n\
    \"s3_ground_checks_total\": {},\n\
    \"states_recovered\": {},\n\
    \"future_matches\": {},\n\
    \"future_total\": {},\n\
    \"ols_slope_s3_evals\": {:.6},\n\
    \"ols_slope_ec_ops\": {:.6}\n\
  }},\n\
  \"panel2_by_bits\": [\n{}\n  ],\n\
  \"panel3_summary\": {{\n\
    \"total_dual_ec_pairs\": {},\n\
    \"total_eclcg_seeds\": {},\n\
    \"cold_dual_ec_recoveries\": {},\n\
    \"trapdoor_dual_ec_recoveries\": {},\n\
    \"trapdoor_dual_ec_auc\": {:.6},\n\
    \"trapdoor_dual_ec_mi_bits\": {:.6},\n\
    \"cold_dual_ec_min_auc\": {:.6},\n\
    \"cold_dual_ec_max_auc\": {:.6},\n\
    \"cold_dual_ec_max_mi_bc_bits\": {:.6},\n\
    \"cold_eclcg_seed_recoveries\": {},\n\
    \"cold_eclcg_min_auc\": {:.6},\n\
    \"cold_eclcg_max_auc\": {:.6},\n\
    \"cold_eclcg_max_mi_bc_bits\": {:.6}\n\
  }},\n\
  \"panel3a_dual_ec_metrics\": [\n{}\n  ],\n\
  \"panel3b_eclcg_metrics\": [\n{}\n  ],\n\
  \"panel4_summary\": {{\n\
    \"cold_curves\": 28,\n\
    \"total_targets\": 112,\n\
    \"cold_rho_verified\": {},\n\
    \"seeded_rho_verified\": {},\n\
    \"cold_rho_restarts\": {},\n\
    \"seeded_rho_restarts\": {},\n\
    \"cold_rho_ols_slope\": {:.6},\n\
    \"seeded_rho_ols_slope\": {:.6},\n\
    \"cold_rho_mean_s\": {:.6},\n\
    \"seeded_rho_mean_s\": {:.6},\n\
    \"seeded_over_cold_ratio\": {:.6},\n\
    \"welch_z_s\": {:.6},\n\
    \"welch_z_log_ops\": {:.6},\n\
    \"cold_dual_ec_no_trapdoor_recoveries\": {}\n\
  }},\n\
  \"panel4_by_bits\": [\n{}\n  ]\n\
}}\n",
        res.wall_s,
        p1_n,
        p1_states_ok,
        p1_fut_ok,
        p1_fut_tot,
        p1_rho_ok,
        p1_ols_lifts,
        p1_ols_ecops,
        p1_ols_cold_rho,
        speedup_18_lifts,
        speedup_22_lifts,
        speedup_18_ecops,
        speedup_22_ecops,
        p1_by_bits_json.join(",\n"),
        p2_n,
        p2_s3_ok,
        p2_s3_tot,
        p2_states_ok,
        p2_fut_ok,
        p2_fut_tot,
        p2_ols_s3,
        p2_ols_ec,
        p2_by_bits_json.join(",\n"),
        res.panel3.total_dual_ec_pairs,
        res.panel3.total_eclcg_seeds,
        res.panel3.cold_dual_ec_recoveries,
        res.panel3.trapdoor_dual_ec_recoveries,
        res.panel3.trapdoor_dual_ec_auc,
        res.panel3.trapdoor_dual_ec_mi_bits,
        p3a_min_auc,
        p3a_max_auc,
        p3a_max_mi,
        res.panel3.cold_eclcg_seed_recoveries,
        p3b_min_auc,
        p3b_max_auc,
        p3b_max_mi,
        fmt_metrics(&res.panel3.dual_ec_metrics),
        fmt_metrics(&res.panel3.eclcg_metrics),
        p4_cold_ok,
        p4_seeded_ok,
        p4_cold_restarts,
        p4_seeded_restarts,
        p4_ols_cold,
        p4_ols_seeded,
        mean_cold_s,
        mean_seeded_s,
        ratio_seeded_over_cold,
        welch_z_s,
        welch_z_log,
        res.panel3.cold_dual_ec_recoveries,
        p4_by_bits_json.join(",\n"),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_bsgs_order_matches_brute_force() {
        let mut rng = SplitMix64::new(1234567);
        for bits in [12u32, 13, 14] {
            let (curve, g) = find_prime_order_curve(bits, &mut rng);
            assert!(is_prime_u64(curve.p));
            assert!(is_prime_u64(curve.order));
            assert!(curve.is_on_curve(g));
            assert_eq!(curve.order, curve.brute_order());
            assert_eq!(curve.scalar_mul(curve.order, g), Point::Inf);
        }
    }

    #[test]
    fn test_dual_ec_trapdoor_exact_recovery_and_neg_invariance() {
        let mut rng = SplitMix64::new(424242);
        let (curve, p_pt) = find_prime_order_curve(14, &mut rng);
        let e = rng.gen_range(2, curve.order - 2);
        let q_pt = curve.scalar_mul(e, p_pt);
        let d = mod_inv(e, curve.order).unwrap();
        assert_eq!(curve.scalar_mul(d, q_pt), p_pt);

        let s1 = rng.gen_range(2, curve.order - 2);
        let r_pt = curve.scalar_mul(s1, q_pt);
        let t_pos = curve.scalar_mul(d, r_pt);
        let t_neg = curve.scalar_mul(d, curve.neg(r_pt));
        assert_eq!(t_pos, curve.scalar_mul(s1, p_pt));
        match (t_pos, t_neg) {
            (Point::Aff { x: x1, .. }, Point::Aff { x: x2, .. }) => assert_eq!(x1, x2),
            _ => panic!("expected affine"),
        }

        let (states, outputs) = dual_ec_generate(&curve, p_pt, q_pt, s1, 4, 12);
        let atk = dual_ec_trapdoor_attack(
            &curve,
            p_pt,
            q_pt,
            d,
            4,
            outputs[0],
            outputs[1],
            states[1],
            &outputs[2..12],
        );
        assert!(atk.state_exact);
        assert_eq!(atk.future_matches, 10);
    }

    #[test]
    fn test_eclcg_s3_truncated_recovery() {
        let mut rng = SplitMix64::new(987654);
        let (curve, g) = find_prime_order_curve(14, &mut rng);
        let k0 = rng.gen_range(2, curve.order - 20);
        let mut states = Vec::new();
        let mut cur = curve.scalar_mul(k0, g);
        for _ in 0..13 {
            states.push(cur);
            cur = curve.add(cur, g);
        }
        let x0 = match states[0] {
            Point::Aff { x, .. } => x,
            Point::Inf => panic!(),
        };
        let x1 = match states[1] {
            Point::Aff { x, .. } => x,
            Point::Inf => panic!(),
        };
        let x2 = match states[2] {
            Point::Aff { x, .. } => x,
            Point::Inf => panic!(),
        };
        let atk = eclcg_s3_truncated_attack(&curve, g, 3, x0 >> 3, x1 >> 3, x2 >> 3, &states);
        assert!(atk.state_exact);
        assert_eq!(atk.future_matches, 10);
    }

    #[test]
    fn test_cold_and_seeded_rho_verify_100pct() {
        let mut rng = SplitMix64::new(314159);
        let (curve, g) = find_prime_order_curve(14, &mut rng);
        let k0 = rng.gen_range(2, curve.order - 20);
        let mut prefix = [Point::Inf; 16];
        let mut cur = curve.scalar_mul(k0, g);
        for slot in &mut prefix {
            *slot = cur;
            cur = curve.add(cur, g);
        }
        let r1 = pollard_rho_w16_neg(&curve, g, prefix[0], &mut rng);
        assert!(r1.verified && r1.k == k0);
        let r2 = eclcg_16prefix_seeded_rho(&curve, g, &prefix, &mut rng);
        assert!(r2.verified && r2.k == k0);
    }

    #[test]
    fn test_roc_auc_and_mi_sanity() {
        let scores = [0.1, 0.2, 0.8, 0.9];
        let labels = [false, false, true, true];
        let (auc, _) = roc_auc(&scores, &labels);
        assert!((auc - 1.0).abs() < 1e-12);
        let mi = mi_miller_madow(&scores, &labels, 2);
        assert!(mi > 0.5);
    }
}
