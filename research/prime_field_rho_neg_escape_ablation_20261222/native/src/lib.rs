#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

/// Deterministic SplitMix64 PRNG (zero external dependencies).
#[derive(Clone, Debug)]
pub struct Rng(u64);

impl Rng {
    pub fn new(seed: u64) -> Self {
        Self(seed)
    }

    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, upper: u64) -> u64 {
        debug_assert!(upper > 0);
        let threshold = upper.wrapping_neg() % upper;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % upper;
            }
        }
    }
}

/// Stateless 64-bit mixer for x-coordinate-derived branch tags.
#[inline]
pub fn mix64(mut x: u64) -> u64 {
    x ^= x >> 30;
    x = x.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

const TAG2: u64 = 0xd1b5_4a32_d192_ed03;

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

#[inline]
pub fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul(acc, base, p);
        }
        base = fp_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

/// Extended Euclidean modular inverse over F_p (returns 0 if a == 0).
pub fn fp_inv(a: u64, p: u64) -> u64 {
    if a == 0 {
        return 0;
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
    debug_assert_eq!(r, 1);
    if t < 0 { t += p as i128; }
    t as u64
}

/// Montgomery batch inversion: replaces `inputs[i]` with `inputs[i]^{-1} mod p`
/// (leaving zeros as zero). Uses 1 inversion and 3*(k-1) multiplications.
pub fn batch_inv(inputs: &[u64], prefix: &mut [u64], out: &mut [u64], p: u64) {
    let n = inputs.len();
    let mut acc = 1u64;
    for i in 0..n {
        prefix[i] = acc;
        if inputs[i] != 0 {
            acc = fp_mul(acc, inputs[i], p);
        }
    }
    let mut inv_acc = fp_inv(acc, p);
    for i in (0..n).rev() {
        if inputs[i] != 0 {
            out[i] = fp_mul(inv_acc, prefix[i], p);
            inv_acc = fp_mul(inv_acc, inputs[i], p);
        } else {
            out[i] = 0;
        }
    }
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &q in &SMALL {
        if n == q {
            return true;
        }
        if n.is_multiple_of(q) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    // Deterministic bases for all u64.
    const BASES: [u64; 7] = [2, 325, 9375, 28178, 450775, 9780504, 1795265022];
    for &a in &BASES {
        if a % n == 0 {
            continue;
        }
        let mut x = fp_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = fp_mul(x, x, n);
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

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: Point,
}

impl Curve {
    pub fn discriminant(&self) -> u64 {
        let a3 = fp_mul(fp_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = fp_mul(self.b, self.b, self.p);
        fp_add(fp_mul(4, a3, self.p), fp_mul(27, b2, self.p), self.p)
    }

    pub fn j_invariant(&self) -> u64 {
        let a3 = fp_mul(fp_mul(self.a, self.a, self.p), self.a, self.p);
        let num = fp_mul(1728 % self.p, fp_mul(4, a3, self.p), self.p);
        let den = self.discriminant();
        fp_mul(num, fp_inv(den, self.p), self.p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = fp_mul(y, y, self.p);
                let x2 = fp_mul(x, x, self.p);
                let x3 = fp_mul(x2, x, self.p);
                let rhs = fp_add(fp_add(x3, fp_mul(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) | (q, Point::Infinity) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if fp_add(y1, y2, self.p) == 0 {
                        return Point::Infinity;
                    }
                    let num = fp_add(fp_mul(3, fp_mul(x1, x1, self.p), self.p), self.a, self.p);
                    let den = fp_add(y1, y1, self.p);
                    let lam = fp_mul(num, fp_inv(den, self.p), self.p);
                    let x3 = fp_sub(fp_mul(lam, lam, self.p), fp_add(x1, x1, self.p), self.p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = fp_sub(y2, y1, self.p);
                    let den = fp_sub(x2, x1, self.p);
                    let lam = fp_mul(num, fp_inv(den, self.p), self.p);
                    let x3 = fp_sub(fp_sub(fp_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Exact point count via Legendre symbols (fast for p <= 2^24).
    pub fn count_points_exact(&self) -> u64 {
        let p = self.p;
        let exp = (p - 1) / 2;
        let mut count = 1u64; // Infinity
        for x in 0..p {
            let x2 = fp_mul(x, x, p);
            let rhs = fp_add(fp_add(fp_mul(x2, x, p), fp_mul(self.a, x, p), p), self.b, p);
            if rhs == 0 {
                count += 1;
            } else if fp_pow(rhs, exp, p) == 1 {
                count += 2;
            }
        }
        count
    }

    pub fn validate(&self) -> bool {
        if !is_prime(self.p) || !is_prime(self.n) || self.n == self.p {
            return false;
        }
        if self.discriminant() == 0 {
            return false;
        }
        let j = self.j_invariant();
        if j == 0 || j == 1728 % self.p {
            return false;
        }
        if !self.is_on_curve(self.g) || self.g == Point::Infinity {
            return false;
        }
        if self.scalar_mul(self.n, self.g) != Point::Infinity {
            return false;
        }
        true
    }
}

/// Deterministically find a generic ordinary prime-order curve with j != 0, 1728
/// for the requested bit size (20, 22, or 24).
pub fn find_generic_curve(bits: u32, seed: u64) -> Curve {
    let mut rng = Rng::new(seed ^ ((bits as u64) << 32));
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);

    // Find a prime p in [lo + span/4, 2^bits - 1]
    let mut p = lo + span / 4 + (rng.gen_range(span / 2) | 1);
    while !is_prime(p) {
        p += 2;
        if p >= (1u64 << bits) {
            p = lo + 1;
        }
    }

    let exp = (p - 1) / 2;
    loop {
        let a = 1 + rng.gen_range(p - 1);
        let b = 1 + rng.gen_range(p - 1);
        let c = Curve { bits, p, a, b, n: 0, g: Point::Infinity };
        if c.discriminant() == 0 {
            continue;
        }
        let j = c.j_invariant();
        if j == 0 || j == 1728 % p {
            continue;
        }
        let n = c.count_points_exact();
        if n == p || !is_prime(n) {
            continue;
        }
        // Find a generator point G
        loop {
            let x = rng.gen_range(p);
            let x2 = fp_mul(x, x, p);
            let rhs = fp_add(fp_add(fp_mul(x2, x, p), fp_mul(a, x, p), p), b, p);
            if rhs != 0 && fp_pow(rhs, exp, p) == 1 {
                let y = mod_sqrt(rhs, p);
                let g = Point::Affine(x, y);
                let curve = Curve { bits, p, a, b, n, g };
                if curve.validate() {
                    return curve;
                }
            }
        }
    }
}

/// Tonelli-Shanks square root modulo odd prime p.
pub fn mod_sqrt(n: u64, p: u64) -> u64 {
    if n == 0 {
        return 0;
    }
    if p % 4 == 3 {
        return fp_pow(n, (p + 1) / 4, p);
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while fp_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow(z, q, p);
    let mut t = fp_pow(n, q, p);
    let mut r = fp_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = fp_mul(t, t, p);
        while tt != 1 {
            tt = fp_mul(tt, tt, p);
            i += 1;
        }
        let b = fp_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = fp_mul(b, b, p);
        t = fp_mul(t, c, p);
        r = fp_mul(r, b, p);
    }
    r
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Arm {
    PlainNoNeg,
    NegDoublingEscape,
    NegTagPerturb,
    NegR32Doubling,
}

impl Arm {
    pub const ALL: [Arm; 4] = [
        Arm::PlainNoNeg,
        Arm::NegDoublingEscape,
        Arm::NegTagPerturb,
        Arm::NegR32Doubling,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Arm::PlainNoNeg => "rho_plain_no_neg",
            Arm::NegDoublingEscape => "rho_neg_doubling_escape",
            Arm::NegTagPerturb => "rho_neg_tag_perturb",
            Arm::NegR32Doubling => "rho_neg_r32_doubling",
        }
    }

    pub fn uses_neg(self) -> bool {
        !matches!(self, Arm::PlainNoNeg)
    }

    pub fn table_size(self) -> usize {
        match self {
            Arm::NegR32Doubling => 32,
            _ => 16,
        }
    }
}

#[derive(Clone, Debug)]
pub struct SolveResult {
    pub recovered: u64,
    pub steps: u64,
    pub restarts: u64,
    pub escapes: u64,
    pub elapsed_ns: u64,
    pub verified: bool,
}

#[derive(Clone, Copy, Debug)]
struct StepEntry {
    x: u64,
    y: u64,
    a: u64,
    b: u64,
}

#[derive(Clone, Copy, Debug)]
struct Walker {
    x: u64,
    y: u64,
    a: u64,
    b: u64,
    prev_x: u64,
    steps_since_dp: u64,
    force_double: bool,
}

#[inline]
fn canonicalize(x: u64, y: u64, a: u64, b: u64, p: u64, n: u64, use_neg: bool) -> (u64, u64, u64, u64) {
    if use_neg && y > p / 2 {
        (x, fp_neg(y, p), fp_neg(a, n), fp_neg(b, n))
    } else {
        (x, y, a, b)
    }
}

fn spawn_walker(curve: &Curve, q: Point, rng: &mut Rng, use_neg: bool) -> Walker {
    let n = curve.n;
    let p = curve.p;
    loop {
        let a = rng.gen_range(n);
        let b = rng.gen_range(n);
        let pt = curve.add(curve.scalar_mul(a, curve.g), curve.scalar_mul(b, q));
        if let Point::Affine(x, y) = pt {
            let (cx, cy, ca, cb) = canonicalize(x, y, a, b, p, n, use_neg);
            return Walker {
                x: cx,
                y: cy,
                a: ca,
                b: cb,
                prev_x: u64::MAX,
                steps_since_dp: 0,
                force_double: false,
            };
        }
    }
}

fn build_step_table(curve: &Curve, q: Point, seed: u64, r: usize) -> Vec<StepEntry> {
    let mut rng = Rng::new(seed);
    let mut table = Vec::with_capacity(r);
    while table.len() < r {
        let a = 1 + rng.gen_range(curve.n - 1);
        let b = 1 + rng.gen_range(curve.n - 1);
        let pt = curve.add(curve.scalar_mul(a, curve.g), curve.scalar_mul(b, q));
        if let Point::Affine(x, y) = pt {
            table.push(StepEntry { x, y, a, b });
        }
    }
    table
}

/// Blind parallel Pollard rho solver (`W = 16` walkers, Montgomery batch inversion,
/// distinguished points). Never receives the secret scalar.
pub fn solve_rho(
    curve: &Curve,
    q: Point,
    dp_bits: u32,
    w_count: usize,
    arm: Arm,
    step_seed: u64,
    walk_seed: u64,
) -> Option<SolveResult> {
    let start = Instant::now();
    let p = curve.p;
    let n = curve.n;
    let use_neg = arm.uses_neg();
    let r = arm.table_size();
    let dp_mask = (1u64 << dp_bits) - 1;
    let fruitless_cap = 20u64 << dp_bits;
    let sqrt_n = (n as f64).sqrt().ceil() as u64;
    let hard_cap = 100u64 * sqrt_n;

    let table = build_step_table(curve, q, step_seed, r);
    let mut rng = Rng::new(walk_seed);
    let mut walkers: Vec<Walker> = (0..w_count)
        .map(|_| spawn_walker(curve, q, &mut rng, use_neg))
        .collect();

    // DP tables: for negation arms key by x (since y <= p/2 is unique); for plain key by (x, y).
    let mut dp_neg: HashMap<u64, (u64, u64)> = HashMap::with_capacity(256);
    let mut dp_plain: HashMap<(u64, u64), (u64, u64)> = HashMap::with_capacity(256);

    let mut total_steps = 0u64;
    let mut restarts = 0u64;
    let mut escapes = 0u64;

    // Scratch buffers for batch inversion
    let mut dens = vec![0u64; w_count];
    let mut prefix = vec![0u64; w_count];
    let mut invs = vec![0u64; w_count];
    // Per-walker action: None => doubling, Some(j) => add table[j]
    let mut actions: Vec<Option<usize>> = vec![None; w_count];

    while total_steps < hard_cap {
        // Phase 1: choose action and denominator for each walker
        for i in 0..w_count {
            let w = &walkers[i];
            if w.force_double {
                actions[i] = None;
                dens[i] = fp_add(w.y, w.y, p);
                continue;
            }
            let j0 = match arm {
                Arm::PlainNoNeg | Arm::NegDoublingEscape => (w.x & 15) as usize,
                Arm::NegTagPerturb => (mix64(w.x) & 15) as usize,
                Arm::NegR32Doubling => (w.x & 31) as usize,
            };
            let t0 = table[j0];
            if w.x != t0.x {
                actions[i] = Some(j0);
                dens[i] = fp_sub(t0.x, w.x, p);
            } else {
                // Degenerate x collision with step table entry (doubling or O)
                match arm {
                    Arm::PlainNoNeg => {
                        if w.y == t0.y && w.y != 0 {
                            actions[i] = None;
                            dens[i] = fp_add(w.y, w.y, p);
                        } else {
                            // Hits Infinity: restart immediately below
                            actions[i] = Some(usize::MAX);
                            dens[i] = 0;
                        }
                    }
                    Arm::NegDoublingEscape | Arm::NegR32Doubling => {
                        escapes += 1;
                        actions[i] = None;
                        dens[i] = fp_add(w.y, w.y, p);
                    }
                    Arm::NegTagPerturb => {
                        escapes += 1;
                        let j2 = (j0 + 1 + (mix64(w.x ^ TAG2) % 15) as usize) & 15;
                        let t2 = table[j2];
                        if w.x != t2.x {
                            actions[i] = Some(j2);
                            dens[i] = fp_sub(t2.x, w.x, p);
                        } else {
                            actions[i] = None;
                            dens[i] = fp_add(w.y, w.y, p);
                        }
                    }
                }
            }
        }

        // Phase 2: single Montgomery batch inversion across all W walkers
        batch_inv(&dens, &mut prefix, &mut invs, p);

        // Phase 3: apply updates, 2-cycle detection, DP lookup, fruitless-cycle guard
        for i in 0..w_count {
            total_steps += 1;
            let action = actions[i];
            if action == Some(usize::MAX) || dens[i] == 0 {
                walkers[i] = spawn_walker(curve, q, &mut rng, use_neg);
                restarts += 1;
                continue;
            }

            let w = walkers[i];
            let inv_d = invs[i];
            let (nx, ny, na, nb) = match action {
                None => {
                    // Doubling step: 2 * R_w
                    let num = fp_add(fp_mul(3, fp_mul(w.x, w.x, p), p), curve.a, p);
                    let lam = fp_mul(num, inv_d, p);
                    let x3 = fp_sub(fp_mul(lam, lam, p), fp_add(w.x, w.x, p), p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(w.x, x3, p), p), w.y, p);
                    let a3 = fp_add(w.a, w.a, n);
                    let b3 = fp_add(w.b, w.b, n);
                    canonicalize(x3, y3, a3, b3, p, n, use_neg)
                }
                Some(j) => {
                    let t = table[j];
                    let num = fp_sub(t.y, w.y, p);
                    let lam = fp_mul(num, inv_d, p);
                    let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), w.x, p), t.x, p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(w.x, x3, p), p), w.y, p);
                    let a3 = fp_add(w.a, t.a, n);
                    let b3 = fp_add(w.b, t.b, n);
                    canonicalize(x3, y3, a3, b3, p, n, use_neg)
                }
            };

            let mut force_double = false;
            if use_neg && nx == w.prev_x {
                // Detected negation-map 2-cycle: escape on next transition
                escapes += 1;
                if arm == Arm::NegTagPerturb {
                    let j0 = (mix64(nx) & 15) as usize;
                    let j2 = (j0 + 1 + (mix64(nx ^ TAG2) % 15) as usize) & 15;
                    let t2 = table[j2];
                    if let Point::Affine(px, py) =
                        curve.add(Point::Affine(nx, ny), Point::Affine(t2.x, t2.y))
                    {
                        let pa = fp_add(na, t2.a, n);
                        let pb = fp_add(nb, t2.b, n);
                        let (cx, cy, ca, cb) = canonicalize(px, py, pa, pb, p, n, true);
                        walkers[i] = Walker {
                            x: cx,
                            y: cy,
                            a: ca,
                            b: cb,
                            prev_x: nx,
                            steps_since_dp: w.steps_since_dp + 1,
                            force_double: cx == w.x,
                        };
                        total_steps += 1;
                        continue;
                    }
                    force_double = true;
                } else {
                    force_double = true;
                }
            }

            let next_since_dp = w.steps_since_dp + 1;

            // Check distinguished point
            if (nx & dp_mask) == 0 {
                let prev = if use_neg {
                    dp_neg.insert(nx, (na, nb))
                } else {
                    dp_plain.insert((nx, ny), (na, nb))
                };
                if let Some((a2, b2)) = prev {
                    let db = fp_sub(b2, nb, n);
                    if db != 0 {
                        let da = fp_sub(na, a2, n);
                        let k = fp_mul(da, fp_inv(db, n), n);
                        let verified = curve.scalar_mul(k, curve.g) == q;
                        let elapsed_ns = start.elapsed().as_nanos() as u64;
                        return Some(SolveResult {
                            recovered: k,
                            steps: total_steps,
                            restarts,
                            escapes,
                            elapsed_ns,
                            verified,
                        });
                    }
                    // Trivial collision (b1 == b2 mod n): restart walker
                    walkers[i] = spawn_walker(curve, q, &mut rng, use_neg);
                    restarts += 1;
                    continue;
                }
                walkers[i] = Walker {
                    x: nx,
                    y: ny,
                    a: na,
                    b: nb,
                    prev_x: w.x,
                    steps_since_dp: 0,
                    force_double,
                };
            } else if next_since_dp >= fruitless_cap {
                walkers[i] = spawn_walker(curve, q, &mut rng, use_neg);
                restarts += 1;
            } else {
                walkers[i] = Walker {
                    x: nx,
                    y: ny,
                    a: na,
                    b: nb,
                    prev_x: w.x,
                    steps_since_dp: next_since_dp,
                    force_double,
                };
            }
        }
    }
    None
}

/// Nonparametric paired bootstrap 95% CI for ratio `sum(num) / sum(den)`.
pub fn bootstrap_ratio_ci(num: &[f64], den: &[f64], resamples: usize, seed: u64) -> (f64, f64, f64) {
    assert_eq!(num.len(), den.len());
    let n = num.len();
    let point = num.iter().sum::<f64>() / den.iter().sum::<f64>();
    let mut rng = Rng::new(seed);
    let mut samples = Vec::with_capacity(resamples);
    for _ in 0..resamples {
        let mut s_num = 0.0;
        let mut s_den = 0.0;
        for _ in 0..n {
            let idx = rng.gen_range(n as u64) as usize;
            s_num += num[idx];
            s_den += den[idx];
        }
        samples.push(s_num / s_den);
    }
    samples.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let lo = samples[(resamples * 25) / 1000];
    let hi = samples[((resamples * 975) / 1000).min(resamples - 1)];
    (point, lo, hi)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_batch_inv_matches_scalar() {
        let p = 1048573u64;
        let xs = [3u64, 0, 17, 99991, 1048572, 1, 42];
        let mut prefix = vec![0u64; xs.len()];
        let mut out = vec![0u64; xs.len()];
        batch_inv(&xs, &mut prefix, &mut out, p);
        for (&x, &inv) in xs.iter().zip(out.iter()) {
            assert_eq!(inv, fp_inv(x, p));
            if x != 0 {
                assert_eq!(fp_mul(x, inv, p), 1);
            }
        }
    }

    #[test]
    fn test_find_and_validate_curve_20() {
        let c = find_generic_curve(20, 2026122201);
        assert!(c.validate());
        assert_eq!(c.count_points_exact(), c.n);
        let j = c.j_invariant();
        assert_ne!(j, 0);
        assert_ne!(j, 1728 % c.p);
        assert_ne!(c.n, c.p);
    }

    #[test]
    fn test_all_four_arms_solve_exact() {
        let c = find_generic_curve(20, 2026122201);
        let secret = 123457u64 % (c.n - 1) + 1;
        let q = c.scalar_mul(secret, c.g);
        for arm in Arm::ALL {
            let res = solve_rho(&c, q, 4, 16, arm, 2026122237, 2026122211)
                .unwrap_or_else(|| panic!("{} hung", arm.name()));
            assert!(res.verified, "{} failed [x]G == Q", arm.name());
            assert_eq!(res.recovered, secret, "{} recovered wrong scalar", arm.name());
        }
    }
}
