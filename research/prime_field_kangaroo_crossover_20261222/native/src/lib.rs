#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

/// Deterministic SplitMix64 PRNG.
#[derive(Clone, Debug)]
pub struct Rng {
    state: u64,
}

impl Rng {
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

    pub fn gen_range(&mut self, upper: u64) -> u64 {
        debug_assert!(upper > 0);
        let r = self.next_u64();
        // Rejection-free u128 scaling for toy sizes (bias < 2^-39 at 24 bits).
        (((r as u128) * (upper as u128)) >> 64) as u64
    }
}

/// Exact field-operation counter (`ops30 = muls + sqrs + 30 * invs`).
#[derive(Clone, Copy, Debug, Default)]
pub struct OpsCounter {
    pub muls: u64,
    pub sqrs: u64,
    pub invs: u64,
}

impl OpsCounter {
    pub fn ops30(&self) -> u64 {
        self.muls + self.sqrs + 30 * self.invs
    }
}

/// Modular arithmetic helpers over `F_p` for `p < 2^62`.
#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

#[inline]
pub fn mod_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

#[inline]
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

/// Extended Euclidean modular inverse; returns `None` iff `gcd(a, m) != 1`.
pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    if a == 0 || m <= 1 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m as i128, (a % m) as i128);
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

/// Deterministic Miller-Rabin primality test for all `u64`.
pub fn is_prime(n: u64) -> bool {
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
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    const BASES: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &a in &BASES {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

/// Jacobi symbol `(a / n)` for odd `n > 0` (returns -1, 0, or 1).
#[inline]
pub fn jacobi(mut a: u64, mut n: u64) -> i64 {
    a %= n;
    let mut t = 1i64;
    while a != 0 {
        while a & 1 == 0 {
            a >>= 1;
            let r = n & 7;
            if r == 3 || r == 5 {
                t = -t;
            }
        }
        std::mem::swap(&mut a, &mut n);
        if (a & 3) == 3 && (n & 3) == 3 {
            t = -t;
        }
        a %= n;
    }
    if n == 1 { t } else { 0 }
}

/// Integer square root `floor(sqrt(n))`.
pub fn isqrt(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128 + 1) * (x as u128 + 1) <= n as u128 {
        x += 1;
    }
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    x
}

/// Affine point on `y^2 = x^3 + a*x + b (mod p)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine { x: u64, y: u64 },
}

/// Ordinary short Weierstrass elliptic curve over `F_p` of prime order `n`.
#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: Point,
    pub bits: u32,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine { x, y } => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let rhs = mod_add(
                    mod_mul(mod_add(x2, self.a, self.p), x, self.p),
                    self.b,
                    self.p,
                );
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn add_counted(&self, p1: Point, p2: Point, ops: &mut OpsCounter) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
                let p = self.p;
                let lam = if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    let x1_sq = mod_mul(x1, x1, p);
                    ops.sqrs += 1;
                    let num = mod_add(mod_add(x1_sq, x1_sq, p), mod_add(x1_sq, self.a, p), p);
                    let den = mod_add(y1, y1, p);
                    let inv = match mod_inv(den, p) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    ops.invs += 1;
                    ops.muls += 1;
                    mod_mul(num, inv, p)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let inv = match mod_inv(den, p) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    ops.invs += 1;
                    ops.muls += 1;
                    mod_mul(num, inv, p)
                };
                let lam_sq = mod_mul(lam, lam, p);
                ops.sqrs += 1;
                let x3 = mod_sub(mod_sub(lam_sq, x1, p), x2, p);
                let dx = mod_sub(x1, x3, p);
                let y3 = mod_sub(mod_mul(lam, dx, p), y1, p);
                ops.muls += 1;
                Point::Affine { x: x3, y: y3 }
            }
        }
    }

    #[inline]
    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut dummy = OpsCounter::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn scalar_mul_counted(&self, mut k: u64, mut base: Point, ops: &mut OpsCounter) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_counted(acc, base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_counted(base, base, ops);
            }
        }
        acc
    }

    pub fn scalar_mul(&self, k: u64, base: Point) -> Point {
        let mut dummy = OpsCounter::default();
        self.scalar_mul_counted(k, base, &mut dummy)
    }

    /// Exact point count `#E(F_p)` using Jacobi symbols (fast for `p <= 2^25`).
    pub fn count_points(p: u64, a: u64, b: u64) -> u64 {
        let mut total = 1i64 + p as i64;
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let rhs = mod_add(mod_mul(mod_add(x2, a, p), x, p), b, p);
            total += jacobi(rhs, p);
        }
        total as u64
    }

    /// Tonelli-Shanks square root mod prime `p` (for `p > 2`).
    fn sqrt_mod_p(n: u64, p: u64) -> Option<u64> {
        if n == 0 {
            return Some(0);
        }
        if jacobi(n, p) != 1 {
            return None;
        }
        if p % 4 == 3 {
            return Some(mod_pow(n, (p + 1) / 4, p));
        }
        let mut q = p - 1;
        let mut s = 0u32;
        while q & 1 == 0 {
            q >>= 1;
            s += 1;
        }
        let mut z = 2u64;
        while jacobi(z, p) != -1 {
            z += 1;
        }
        let mut m = s;
        let mut c = mod_pow(z, q, p);
        let mut t = mod_pow(n, q, p);
        let mut r = mod_pow(n, q.div_ceil(2), p);
        while t != 1 {
            let mut i = 1u32;
            let mut tt = mod_mul(t, t, p);
            while tt != 1 {
                tt = mod_mul(tt, tt, p);
                i += 1;
            }
            let b = mod_pow(c, 1u64 << (m - i - 1), p);
            m = i;
            c = mod_mul(b, b, p);
            t = mod_mul(t, c, p);
            r = mod_mul(r, b, p);
        }
        Some(r)
    }

    /// Deterministically select an ordinary `j != 0, 1728` prime-order curve of bit length `bits`.
    pub fn find_ordinary_prime_order(bits: u32, seed: u64) -> Self {
        let mut rng = Rng::new(seed);
        let base = 1u64 << (bits - 1);
        let span = 1u64 << (bits - 2);
        let mut p = base + span + 1 + (rng.gen_range(span / 2) * 2);
        while !is_prime(p) {
            p += 2;
        }
        let a_start = 1 + rng.gen_range(p.clamp(2, 1000) - 1);
        for da in 0..1000u64 {
            let a = mod_add(a_start, da, p);
            if a == 0 {
                continue;
            }
            for db in 1..200u64 {
                let b = db % p;
                if b == 0 {
                    continue;
                }
                let a3 = mod_mul(mod_mul(a, a, p), a, p);
                let b2 = mod_mul(b, b, p);
                let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
                if disc == 0 {
                    continue;
                }
                let n = Self::count_points(p, a, b);
                if n.leading_zeros() != (64 - bits) {
                    continue;
                }
                if !is_prime(n) {
                    continue;
                }
                // Find first affine point G.
                let mut g = Point::Inf;
                for x in 1..p {
                    let x2 = mod_mul(x, x, p);
                    let rhs = mod_add(mod_mul(mod_add(x2, a, p), x, p), b, p);
                    if let Some(y) = Self::sqrt_mod_p(rhs, p) {
                        if y != 0 {
                            g = Point::Affine { x, y };
                            break;
                        }
                    }
                }
                if g == Point::Inf {
                    continue;
                }
                let curve = Self { p, a, b, n, g, bits };
                assert!(curve.is_on_curve(g));
                assert_eq!(curve.scalar_mul(n, g), Point::Inf);
                return curve;
            }
        }
        panic!("failed to find ordinary prime-order curve for bits={bits} seed={seed}");
    }
}

/// Statistics for a single ECDLP solve.
#[derive(Clone, Copy, Debug)]
pub struct SolveStats {
    pub x_hat: u64,
    pub steps: u64,
    pub ops30_total: u64,
    pub ops30_setup: u64,
    pub muls: u64,
    pub sqrs: u64,
    pub invs: u64,
    pub restarts: u64,
    pub dp_entries: u64,
    pub wall_ns: u64,
    pub verified: bool,
}

/// Plain negation-free cycle-free Pollard's rho (`W = 16` parallel DP walkers, `R = 16` r-adding walk).
pub fn cyclefree_pollard_rho(curve: &Curve, q: Point, seed: u64) -> SolveStats {
    let t0 = Instant::now();
    let mut rng = Rng::new(seed);
    let mut ops_setup = OpsCounter::default();
    let mut ops_walk = OpsCounter::default();

    let n = curve.n;
    let dp_bits = (curve.bits / 2).saturating_sub(6).max(1);
    let dp_mask = (1u64 << dp_bits) - 1;
    let mut steps = 0u64;
    let mut restarts = 0u64;

    const R: usize = 16;
    const W: usize = 16;

    loop {
        let mut s_pts = [Point::Inf; R];
        let mut s_a = [0u64; R];
        let mut s_b = [0u64; R];
        for i in 0..R {
            let a = rng.gen_range(n - 1) + 1;
            let b = rng.gen_range(n - 1) + 1;
            s_a[i] = a;
            s_b[i] = b;
            let ag = curve.scalar_mul_counted(a, curve.g, &mut ops_setup);
            let bq = curve.scalar_mul_counted(b, q, &mut ops_setup);
            s_pts[i] = curve.add_counted(ag, bq, &mut ops_setup);
        }

        let mut w_pts = [Point::Inf; W];
        let mut w_a = [0u64; W];
        let mut w_b = [0u64; W];
        for w in 0..W {
            let a = rng.gen_range(n);
            let b = rng.gen_range(n);
            w_a[w] = a;
            w_b[w] = b;
            let ag = curve.scalar_mul_counted(a, curve.g, &mut ops_setup);
            let bq = curve.scalar_mul_counted(b, q, &mut ops_setup);
            w_pts[w] = curve.add_counted(ag, bq, &mut ops_setup);
        }

        let mut table: HashMap<(u64, u64), (u64, u64)> = HashMap::with_capacity(256);
        let salt = rng.next_u64();
        let max_attempt_steps = 12 * isqrt(n).max(16) * (dp_mask + 1).min(64) + 1024;
        let mut attempt_steps = 0u64;

        'walk: while attempt_steps < max_attempt_steps {
            for w in 0..W {
                let (idx, pt) = match w_pts[w] {
                    Point::Inf => {
                        let a = rng.gen_range(n);
                        let b = rng.gen_range(n);
                        w_a[w] = a;
                        w_b[w] = b;
                        let ag = curve.scalar_mul_counted(a, curve.g, &mut ops_walk);
                        let bq = curve.scalar_mul_counted(b, q, &mut ops_walk);
                        w_pts[w] = curve.add_counted(ag, bq, &mut ops_walk);
                        continue;
                    }
                    Point::Affine { x, y } => {
                        if (x & dp_mask) == 0 {
                            if let Some(&(a0, b0)) = table.get(&(x, y)) {
                                if b0 != w_b[w] {
                                    let num = mod_sub(a0, w_a[w], n);
                                    let den = mod_sub(w_b[w], b0, n);
                                    if let Some(inv) = mod_inv(den, n) {
                                        let x_hat = mod_mul(num, inv, n);
                                        if curve.scalar_mul(x_hat, curve.g) == q {
                                            let wall_ns = t0.elapsed().as_nanos() as u64;
                                            let muls = ops_setup.muls + ops_walk.muls;
                                            let sqrs = ops_setup.sqrs + ops_walk.sqrs;
                                            let invs = ops_setup.invs + ops_walk.invs;
                                            return SolveStats {
                                                x_hat,
                                                steps,
                                                ops30_total: ops_setup.ops30() + ops_walk.ops30(),
                                                ops30_setup: ops_setup.ops30(),
                                                muls,
                                                sqrs,
                                                invs,
                                                restarts,
                                                dp_entries: table.len() as u64,
                                                wall_ns,
                                                verified: true,
                                            };
                                        }
                                    }
                                }
                                // Degenerate self-collision: re-seed this walker.
                                let a = rng.gen_range(n);
                                let b = rng.gen_range(n);
                                w_a[w] = a;
                                w_b[w] = b;
                                let ag = curve.scalar_mul_counted(a, curve.g, &mut ops_walk);
                                let bq = curve.scalar_mul_counted(b, q, &mut ops_walk);
                                w_pts[w] = curve.add_counted(ag, bq, &mut ops_walk);
                                continue;
                            } else {
                                table.insert((x, y), (w_a[w], w_b[w]));
                            }
                        }
                        (((x ^ salt) as usize) & (R - 1), w_pts[w])
                    }
                };
                w_pts[w] = curve.add_counted(pt, s_pts[idx], &mut ops_walk);
                w_a[w] = mod_add(w_a[w], s_a[idx], n);
                w_b[w] = mod_add(w_b[w], s_b[idx], n);
                steps += 1;
                attempt_steps += 1;
                if attempt_steps >= max_attempt_steps {
                    break 'walk;
                }
            }
        }
        restarts += 1;
    }
}

/// Build `R = 16` jump sizes with mean close to `beta >= 1`.
fn build_jump_sizes(beta: u64, rng: &mut Rng) -> [u64; 16] {
    let mut s = [1u64; 16];
    if beta <= 1 {
        return s;
    }
    let hi = (2 * beta).max(2);
    for slot in &mut s {
        *slot = 1 + rng.gen_range(hi - 1);
    }
    // Rescale proportionally so the average jump size is ~beta while staying >= 1.
    let sum: u128 = s.iter().map(|&v| v as u128).sum();
    let target_sum = (16 * beta) as u128;
    for slot in &mut s {
        let num = (*slot as u128) * target_sum + sum / 2;
        if let Some(scaled) = num.checked_div(sum) {
            *slot = scaled.max(1) as u64;
        }
    }
    s[0] = 1; // Guarantee gcd = 1 across jumps.
    s
}

/// Classic tame/wild Pollard's Kangaroo (`R = 16` jump table, interleaved DP walkers).
/// Tame starts at `[w_int / 2]G`, wild starts at `Q = [x]G` with `x in [0, w_int]`.
pub fn kangaroo_tw(curve: &Curve, q: Point, w_int: u64, seed: u64) -> SolveStats {
    let t0 = Instant::now();
    let mut rng = Rng::new(seed);
    let mut ops_setup = OpsCounter::default();
    let mut ops_walk = OpsCounter::default();

    let n = curve.n;
    let w_eff = w_int.max(1);
    let sqrt_w = isqrt(w_eff).max(1);
    let beta = (sqrt_w / 2).max(1);

    // Choose DP rate so expected DP overhead is ~sqrt_w / 16 (bounded even at alpha = 0.50).
    let dp_rate = (sqrt_w / 16).max(1);
    let dp_bits = 63u32.saturating_sub(dp_rate.leading_zeros());
    let dp_mask = (1u64 << dp_bits) - 1;

    let mut steps = 0u64;
    let mut restarts = 0u64;

    loop {
        let salt = rng.next_u64();
        let jump_sizes = build_jump_sizes(beta, &mut rng);
        let mut jump_pts = [Point::Inf; 16];
        for i in 0..16 {
            jump_pts[i] = curve.scalar_mul_counted(jump_sizes[i], curve.g, &mut ops_setup);
        }

        // Tame starts at midpoint W_int / 2 (classic optimal 2*sqrt(W_int) placement),
        // shifted deterministically on restart so misses never repeat.
        let tame_base = (w_eff / 2 + restarts.wrapping_mul(beta.max(1))) % n;
        let mut tame_pt = curve.scalar_mul_counted(tame_base, curve.g, &mut ops_setup);
        let mut tame_d = 0u64;

        let mut wild_pt = q;
        let mut wild_d = 0u64;

        let mut table: HashMap<(u64, u64), (bool, u64)> = HashMap::with_capacity(64);
        let max_attempt_steps = 12 * sqrt_w + 64 * (dp_mask + 1) + 256;
        let mut attempt_steps = 0u64;

        // Check trivial immediate collision (x == tame_base).
        if tame_pt == wild_pt {
            let wall_ns = t0.elapsed().as_nanos() as u64;
            let verified = curve.scalar_mul(tame_base, curve.g) == q;
            if verified {
                return SolveStats {
                    x_hat: tame_base,
                    steps,
                    ops30_total: ops_setup.ops30() + ops_walk.ops30(),
                    ops30_setup: ops_setup.ops30(),
                    muls: ops_setup.muls + ops_walk.muls,
                    sqrs: ops_setup.sqrs + ops_walk.sqrs,
                    invs: ops_setup.invs + ops_walk.invs,
                    restarts,
                    dp_entries: 0,
                    wall_ns,
                    verified: true,
                };
            }
        }

        while attempt_steps < max_attempt_steps {
            // 1. Tame step + DP check.
            if let Point::Affine { x, y } = tame_pt {
                if (x & dp_mask) == 0 {
                    if let Some(&(is_tame, other_d)) = table.get(&(x, y)) {
                        if !is_tame {
                            let lhs = mod_add(tame_base, tame_d % n, n);
                            let x_hat = mod_sub(lhs, other_d % n, n);
                            if curve.scalar_mul(x_hat, curve.g) == q {
                                let wall_ns = t0.elapsed().as_nanos() as u64;
                                return SolveStats {
                                    x_hat,
                                    steps,
                                    ops30_total: ops_setup.ops30() + ops_walk.ops30(),
                                    ops30_setup: ops_setup.ops30(),
                                    muls: ops_setup.muls + ops_walk.muls,
                                    sqrs: ops_setup.sqrs + ops_walk.sqrs,
                                    invs: ops_setup.invs + ops_walk.invs,
                                    restarts,
                                    dp_entries: table.len() as u64,
                                    wall_ns,
                                    verified: true,
                                };
                            }
                        }
                    } else {
                        table.insert((x, y), (true, tame_d));
                    }
                }
                let idx = ((x ^ salt) as usize) & 15;
                tame_pt = curve.add_counted(tame_pt, jump_pts[idx], &mut ops_walk);
                tame_d = tame_d.wrapping_add(jump_sizes[idx]);
            } else {
                tame_pt = curve.add_counted(tame_pt, jump_pts[0], &mut ops_walk);
                tame_d = tame_d.wrapping_add(jump_sizes[0]);
            }
            steps += 1;
            attempt_steps += 1;

            // 2. Wild step + DP check.
            if let Point::Affine { x, y } = wild_pt {
                if (x & dp_mask) == 0 {
                    if let Some(&(is_tame, other_d)) = table.get(&(x, y)) {
                        if is_tame {
                            let lhs = mod_add(tame_base, other_d % n, n);
                            let x_hat = mod_sub(lhs, wild_d % n, n);
                            if curve.scalar_mul(x_hat, curve.g) == q {
                                let wall_ns = t0.elapsed().as_nanos() as u64;
                                return SolveStats {
                                    x_hat,
                                    steps,
                                    ops30_total: ops_setup.ops30() + ops_walk.ops30(),
                                    ops30_setup: ops_setup.ops30(),
                                    muls: ops_setup.muls + ops_walk.muls,
                                    sqrs: ops_setup.sqrs + ops_walk.sqrs,
                                    invs: ops_setup.invs + ops_walk.invs,
                                    restarts,
                                    dp_entries: table.len() as u64,
                                    wall_ns,
                                    verified: true,
                                };
                            }
                        }
                    } else {
                        table.insert((x, y), (false, wild_d));
                    }
                }
                let idx = ((x ^ salt) as usize) & 15;
                wild_pt = curve.add_counted(wild_pt, jump_pts[idx], &mut ops_walk);
                wild_d = wild_d.wrapping_add(jump_sizes[idx]);
            } else {
                wild_pt = curve.add_counted(wild_pt, jump_pts[0], &mut ops_walk);
                wild_d = wild_d.wrapping_add(jump_sizes[0]);
            }
            steps += 1;
            attempt_steps += 1;
        }
        restarts += 1;
    }
}

/// Compute `W_int = floor(n^alpha)` (with `n - 1` at `alpha == 1.0`).
pub fn interval_width(n: u64, alpha: f64) -> u64 {
    if (alpha - 1.0).abs() < 1e-12 {
        return n - 1;
    }
    let w = (n as f64).powf(alpha).floor() as u64;
    w.clamp(16, n - 1)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_ordinary_curve_generation_and_ops() {
        let curve = Curve::find_ordinary_prime_order(16, 42);
        assert_ne!(curve.a, 0);
        assert_ne!(curve.b, 0);
        assert!(is_prime(curve.n));
        assert_eq!(curve.scalar_mul(curve.n, curve.g), Point::Inf);
        let q = curve.scalar_mul(12345, curve.g);
        assert!(curve.is_on_curve(q));
    }

    #[test]
    fn test_cyclefree_rho_recovers_exact_dlog() {
        let curve = Curve::find_ordinary_prime_order(16, 101);
        let mut rng = Rng::new(202);
        for _ in 0..10 {
            let x = rng.gen_range(curve.n);
            let q = curve.scalar_mul(x, curve.g);
            let st = cyclefree_pollard_rho(&curve, q, rng.next_u64());
            assert!(st.verified);
            assert_eq!(st.x_hat, x);
            assert_eq!(curve.scalar_mul(st.x_hat, curve.g), q);
        }
    }

    #[test]
    fn test_kangaroo_tw_recovers_exact_dlog_across_alphas() {
        let curve = Curve::find_ordinary_prime_order(16, 303);
        let mut rng = Rng::new(404);
        for &alpha in &[0.50f64, 0.70, 0.85, 0.95, 1.00] {
            let w_int = interval_width(curve.n, alpha);
            for _ in 0..10 {
                let x = rng.gen_range(w_int + 1);
                let q = curve.scalar_mul(x, curve.g);
                let st = kangaroo_tw(&curve, q, w_int, rng.next_u64());
                assert!(st.verified);
                assert_eq!(st.x_hat, x);
                assert_eq!(curve.scalar_mul(st.x_hat, curve.g), q);
            }
        }
    }
}
