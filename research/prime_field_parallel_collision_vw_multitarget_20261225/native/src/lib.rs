#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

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
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, upper: u64) -> u64 {
        debug_assert!(upper > 0);
        if upper == 1 {
            return 0;
        }
        let zone = u64::MAX - (u64::MAX % upper);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % upper;
            }
        }
    }

    pub fn gen_nonzero(&mut self, modulus: u64) -> u64 {
        1 + self.gen_range(modulus - 1)
    }
}

/// Fast deterministic hash for walk step index selection (depends solely on `x`).
#[inline]
pub fn walk_hash(x: u64, salt: u64) -> u64 {
    let mut z = x.wrapping_add(salt).wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

// ---------------------------------------------------------------------------
// Modular arithmetic (u64 modulus < 2^62 via u128 intermediates)
// ---------------------------------------------------------------------------

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    (s % u128::from(m)) as u64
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
pub fn mod_neg(a: u64, m: u64) -> u64 {
    if a == 0 {
        0
    } else {
        m - a
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    acc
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
    for &p in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 325, 9375, 28178, 450_775, 9_780_504, 1_795_265_022] {
        let a = a % n;
        if a == 0 {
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

/// Fast Jacobi symbol (a / n) for odd positive n.
#[inline]
pub fn jacobi_symbol(mut a: u64, mut n: u64) -> i32 {
    a %= n;
    let mut result = 1i32;
    while a != 0 {
        let tz = a.trailing_zeros();
        a >>= tz;
        if (tz & 1) == 1 {
            let r = n & 7;
            if r == 3 || r == 5 {
                result = -result;
            }
        }
        std::mem::swap(&mut a, &mut n);
        if (a & 3) == 3 && (n & 3) == 3 {
            result = -result;
        }
        a %= n;
    }
    if n == 1 {
        result
    } else {
        0
    }
}

/// Tonelli-Shanks modular square root mod odd prime p.
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if jacobi_symbol(n, p) != 1 {
        return None;
    }
    if (p & 3) == 3 {
        return Some(mod_pow(n, (p + 1) >> 2, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while jacobi_symbol(z, p) != -1 {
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
    Some(r)
}

// ---------------------------------------------------------------------------
// Short Weierstrass Prime-Field Elliptic Curve E(F_p)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub index: usize,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: Point,
}

impl Curve {
    #[inline]
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => {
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
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => Point::Affine(x, mod_neg(y, self.p)),
        }
    }

    /// Canonical representative under <-1>-negation: y <= (p - 1) / 2.
    /// Returns (canonical_point, was_negated).
    #[inline]
    pub fn canon(&self, pt: Point) -> (Point, bool) {
        match pt {
            Point::Infinity => (Point::Infinity, false),
            Point::Affine(x, y) => {
                if y > (self.p - 1) / 2 {
                    (Point::Affine(x, self.p - y), true)
                } else {
                    (Point::Affine(x, y), false)
                }
            }
        }
    }

    #[inline]
    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (p, Point::Infinity) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Infinity;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mod_add(y1, y1, self.p);
                    let Some(inv) = mod_inv(den, self.p) else {
                        return Point::Infinity;
                    };
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(x1, x2, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let Some(inv) = mod_inv(den, self.p) else {
                        return Point::Infinity;
                    };
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(x1, x2, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn verify_dlog(&self, k: u64, q: Point) -> bool {
        k < self.n && self.scalar_mul(k, self.g) == q
    }
}

pub fn exact_curve_order(p: u64, a: u64, b: u64) -> u64 {
    let mut sum: i64 = 1 + i64::try_from(p).unwrap_or(0);
    for x in 0..p {
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
        sum += i64::from(jacobi_symbol(rhs, p));
    }
    u64::try_from(sum).unwrap_or(0)
}

pub fn generate_corpus(bits_list: &[u32], seed: u64) -> Vec<Curve> {
    let mut rng = SplitMix64::new(seed);
    let mut curves = Vec::with_capacity(bits_list.len());
    let mut used_primes: Vec<u64> = Vec::new();

    for (idx, &bits) in bits_list.iter().enumerate() {
        let lo = 1u64 << (bits - 1);
        let span = 1u64 << (bits - 1);
        let curve = loop {
            let cand = (lo + rng.gen_range(span)) | 1;
            if cand <= 5 || used_primes.contains(&cand) || !is_prime_u64(cand) {
                continue;
            }
            let p = cand;
            let mut found = None;
            for _ in 0..48 {
                let a = rng.gen_nonzero(p);
                let b = rng.gen_nonzero(p);
                // Exclude j = 0 (a = 0) and j = 1728 (b = 0); check non-singular 4a^3 + 27b^2 != 0.
                let a3 = mod_mul(mod_mul(a, a, p), a, p);
                let b2 = mod_mul(b, b, p);
                let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
                if disc == 0 {
                    continue;
                }
                let n = exact_curve_order(p, a, b);
                if n != p && is_prime_u64(n) {
                    // Find a deterministic generator G.
                    let mut g_opt = None;
                    for step in 0..p {
                        let x = (step + rng.next_u64()) % p;
                        let rhs = mod_add(
                            mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(a, x, p), p),
                            b,
                            p,
                        );
                        if let Some(y) = mod_sqrt(rhs, p) {
                            if y != 0 {
                                g_opt = Some(Point::Affine(x, y));
                                break;
                            }
                        }
                    }
                    if let Some(g) = g_opt {
                        let c = Curve {
                            index: idx,
                            bits,
                            p,
                            a,
                            b,
                            n,
                            g,
                        };
                        if c.is_on_curve(g) && c.scalar_mul(n, g) == Point::Infinity {
                            found = Some(c);
                            break;
                        }
                    }
                }
            }
            if let Some(c) = found {
                used_primes.push(c.p);
                break c;
            }
        };
        curves.push(curve);
    }
    curves
}

// ---------------------------------------------------------------------------
// Panel 1 & Panel 3A: Single-Target VW P-Processor DP Collision Search
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct VwSingleResult {
    pub k_rec: u64,
    pub verified: bool,
    pub total_steps: u64,
    pub wall_depth: u64,
    pub dp_stored: usize,
    pub fruitless_escapes: u64,
    pub peak_bytes: usize,
}

#[derive(Clone, Copy)]
struct SingleWalker {
    pt: Point,
    a: u64,
    b: u64,
    steps: u64,
    trail_len: u64,
    need_spawn: bool,
    recent_x: [u64; 16],
    recent_len: usize,
}

fn reset_single_walker(walker: &mut SingleWalker, curve: &Curve, q: Point, rng: &mut SplitMix64) {
    loop {
        let a = rng.gen_nonzero(curve.n);
        let b = rng.gen_nonzero(curve.n);
        let pt = curve.add(curve.scalar_mul(a, curve.g), curve.scalar_mul(b, q));
        if let Point::Affine(x, _) = pt {
            let (cpt, neg) = curve.canon(pt);
            let (ca, cb) = if neg {
                (mod_neg(a, curve.n), mod_neg(b, curve.n))
            } else {
                (a, b)
            };
            walker.pt = cpt;
            walker.a = ca;
            walker.b = cb;
            walker.trail_len = 1;
            walker.need_spawn = false;
            walker.recent_x[0] = x;
            walker.recent_len = 1;
            return;
        }
    }
}

/// Exact van Oorschot-Wiener P-processor Distinguished-Point collision search
/// (`<-1>`-negation `W = 16` walk, 1-step memoryless 2-cycle symmetry-breaking,
/// short-cycle ring-buffer detection + bounded `20 / theta` fruitless-cycle escape).
pub fn solve_vw_single_target(
    curve: &Curve,
    q: Point,
    p_procs: usize,
    dp_bits: u32,
    seed: u64,
) -> VwSingleResult {
    let mut rng = SplitMix64::new(seed);
    let mut salt = rng.next_u64();
    let w = 16usize;
    let mut off_pt = Vec::with_capacity(w);
    let mut off_a = Vec::with_capacity(w);
    let mut off_b = Vec::with_capacity(w);
    for _ in 0..w {
        loop {
            let alpha = rng.gen_nonzero(curve.n);
            let beta = rng.gen_nonzero(curve.n);
            let pt = curve.add(curve.scalar_mul(alpha, curve.g), curve.scalar_mul(beta, q));
            if pt != Point::Infinity {
                off_pt.push(pt);
                off_a.push(alpha);
                off_b.push(beta);
                break;
            }
        }
    }

    let dp_mask = (1u64 << dp_bits) - 1;
    let max_trail = 20u64 << dp_bits;
    let sqrt_n = (curve.n as f64).sqrt().ceil() as u64;
    let safety_cap = 200 * sqrt_n + 600 * (p_procs as u64) * (1u64 << dp_bits) + 40_000;

    let mut walkers: Vec<SingleWalker> = (0..p_procs)
        .map(|_| SingleWalker {
            pt: Point::Infinity,
            a: 0,
            b: 0,
            steps: 0,
            trail_len: 0,
            need_spawn: true,
            recent_x: [0; 16],
            recent_len: 0,
        })
        .collect();

    // DP table: canonical x -> (a, b) representing canonical point (x, y_canon) = [a]G + [b]Q.
    let mut dp_table: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut total_steps = 0u64;
    let mut fruitless_escapes = 0u64;
    let mut consec_max_escapes = 0u64;
    let mut solved_k: Option<u64> = None;

    while total_steps < safety_cap && solved_k.is_none() {
        // Synchronous lockstep round: all P processors execute 1 counted step.
        for walker in &mut walkers {
            walker.steps += 1;
            total_steps += 1;

            if walker.need_spawn {
                reset_single_walker(walker, curve, q, &mut rng);
            } else {
                let Point::Affine(x_cur, _) = walker.pt else {
                    reset_single_walker(walker, curve, q, &mut rng);
                    continue;
                };
                let mut r = (walk_hash(x_cur, salt) & 15) as usize;
                let mut next_raw = curve.add(walker.pt, off_pt[r]);
                if let Point::Affine(nx, ny) = next_raw {
                    if ny > (curve.p - 1) / 2
                        && (walk_hash(nx, salt) & 15) as usize == r
                        && x_cur < nx
                    {
                        r = (r + 1) & 15;
                        next_raw = curve.add(walker.pt, off_pt[r]);
                    }
                }
                if next_raw == Point::Infinity {
                    fruitless_escapes += 1;
                    walker.need_spawn = true;
                    continue;
                }
                let mut na = mod_add(walker.a, off_a[r], curve.n);
                let mut nb = mod_add(walker.b, off_b[r], curve.n);
                let (cpt, neg) = curve.canon(next_raw);
                if neg {
                    na = mod_neg(na, curve.n);
                    nb = mod_neg(nb, curve.n);
                }
                walker.pt = cpt;
                walker.a = na;
                walker.b = nb;
                walker.trail_len += 1;
            }

            let Point::Affine(nx, _) = walker.pt else {
                walker.need_spawn = true;
                continue;
            };

            if (nx & dp_mask) == 0 {
                consec_max_escapes = 0;
                if let Some(&(oa, ob)) = dp_table.get(&nx) {
                    if solved_k.is_none() {
                        let db = mod_sub(ob, walker.b, curve.n);
                        let da = mod_sub(walker.a, oa, curve.n);
                        if db != 0 {
                            if let Some(inv_db) = mod_inv(db, curve.n) {
                                let k_cand = mod_mul(da, inv_db, curve.n);
                                if curve.verify_dlog(k_cand, q) {
                                    solved_k = Some(k_cand);
                                }
                            }
                        }
                    }
                    if solved_k.is_none() {
                        let db2 = mod_add(ob, walker.b, curve.n);
                        let da2 = mod_neg(mod_add(oa, walker.a, curve.n), curve.n);
                        if db2 != 0 {
                            if let Some(inv_db2) = mod_inv(db2, curve.n) {
                                let k_cand = mod_mul(da2, inv_db2, curve.n);
                                if curve.verify_dlog(k_cand, q) {
                                    solved_k = Some(k_cand);
                                }
                            }
                        }
                    }
                    if solved_k.is_none() {
                        fruitless_escapes += 1;
                    }
                    walker.need_spawn = true;
                } else {
                    dp_table.insert(nx, (walker.a, walker.b));
                    walker.need_spawn = true;
                }
            } else {
                // Short-cycle ring-buffer check (catches 2..16-step negation cycles immediately).
                let check_len = walker.recent_len.min(16);
                let is_short_cycle = walker.trail_len > 1
                    && walker.recent_x[..check_len].contains(&nx);
                if is_short_cycle {
                    fruitless_escapes += 1;
                    walker.need_spawn = true;
                } else if walker.trail_len >= max_trail {
                    fruitless_escapes += 1;
                    consec_max_escapes += 1;
                    walker.need_spawn = true;
                    // Handle DP-free giant-component cycle on tiny curves when theta < 1/sqrt(N).
                    if consec_max_escapes >= 8 {
                        salt = rng.next_u64();
                        dp_table.clear();
                        consec_max_escapes = 0;
                    }
                } else {
                    let slot = walker.recent_len & 15;
                    walker.recent_x[slot] = nx;
                    walker.recent_len += 1;
                }
            }
        }
    }

    let wall_depth = walkers.iter().map(|w| w.steps).max().unwrap_or(0);
    let peak_bytes = dp_table.len() * 24 + p_procs * 192 + w * 40;
    if let Some(k_rec) = solved_k {
        VwSingleResult {
            k_rec,
            verified: true,
            total_steps,
            wall_depth,
            dp_stored: dp_table.len(),
            fruitless_escapes,
            peak_bytes,
        }
    } else {
        VwSingleResult {
            k_rec: 0,
            verified: false,
            total_steps,
            wall_depth,
            dp_stored: dp_table.len(),
            fruitless_escapes,
            peak_bytes,
        }
    }
}

// ---------------------------------------------------------------------------
// Weighted Union-Find Component Graph for Multi-Target VW (Kuhn-Struik)
// ---------------------------------------------------------------------------

struct TargetGraph<'a> {
    curve: &'a Curve,
    targets: &'a [Point],
    parent: Vec<usize>,
    /// k_u = rel_sign[u] * k_{parent[u]} + rel_off[u] (mod n), rel_sign in {+1, -1}.
    rel_sign: Vec<i8>,
    rel_off: Vec<u64>,
    solved: Vec<Option<u64>>,
    solved_count: usize,
}

impl<'a> TargetGraph<'a> {
    fn new(curve: &'a Curve, targets: &'a [Point]) -> Self {
        let m = targets.len();
        Self {
            curve,
            targets,
            parent: (0..m).collect(),
            rel_sign: vec![1; m],
            rel_off: vec![0; m],
            solved: vec![None; m],
            solved_count: 0,
        }
    }

    #[inline]
    fn signed_val(&self, s: i8, v: u64) -> u64 {
        if s >= 0 {
            v % self.curve.n
        } else {
            mod_neg(v % self.curve.n, self.curve.n)
        }
    }

    /// Returns (root, sign, off) such that k_u = sign * k_root + off (mod n).
    fn find(&mut self, u: usize) -> (usize, i8, u64) {
        if self.parent[u] == u {
            return (u, 1, 0);
        }
        let p = self.parent[u];
        let (r, ps, po) = self.find(p);
        let new_s = self.rel_sign[u] * ps;
        let new_o = mod_add(self.signed_val(self.rel_sign[u], po), self.rel_off[u], self.curve.n);
        self.parent[u] = r;
        self.rel_sign[u] = new_s;
        self.rel_off[u] = new_o;
        (r, new_s, new_o)
    }

    fn solve_component(&mut self, root: usize, k_root: u64) -> usize {
        let m = self.targets.len();
        let mut newly = 0usize;
        for j in 0..m {
            if self.solved[j].is_some() {
                continue;
            }
            let (r, s, o) = self.find(j);
            if r == root {
                let kj = mod_add(self.signed_val(s, k_root), o, self.curve.n);
                if self.curve.verify_dlog(kj, self.targets[j]) {
                    self.solved[j] = Some(kj);
                    self.solved_count += 1;
                    newly += 1;
                }
            }
        }
        newly
    }

    /// Incorporate equation: su * k_u == rhs (mod n), su in {+1, -1}.
    fn add_known_eq(&mut self, u: usize, su: i8, rhs: u64) -> usize {
        if self.solved[u].is_some() {
            return 0;
        }
        let (ru, sru, oru) = self.find(u);
        // su * (sru * k_ru + oru) == rhs => (su*sru) * k_ru == rhs - su*oru
        let lhs_s = su * sru;
        let diff = mod_sub(rhs % self.curve.n, self.signed_val(su, oru), self.curve.n);
        let k_ru = self.signed_val(lhs_s, diff);
        self.solve_component(ru, k_ru)
    }

    /// Incorporate equation: su * k_u - sv * k_v == rhs (mod n), su, sv in {+1, -1}.
    /// Returns (newly_solved_count, merged_components).
    fn add_pair_eq(&mut self, u: usize, su: i8, v: usize, sv: i8, rhs: u64) -> (usize, bool) {
        let n = self.curve.n;
        match (self.solved[u], self.solved[v]) {
            (Some(_), Some(_)) => (0, false),
            (Some(ku), None) => {
                // -sv * k_v == rhs - su * ku => sv * k_v == su * ku - rhs
                let target_rhs = mod_sub(self.signed_val(su, ku), rhs % n, n);
                (self.add_known_eq(v, sv, target_rhs), false)
            }
            (None, Some(kv)) => {
                // su * k_u == rhs + sv * kv
                let target_rhs = mod_add(rhs % n, self.signed_val(sv, kv), n);
                (self.add_known_eq(u, su, target_rhs), false)
            }
            (None, None) => {
                let (ru, sru, oru) = self.find(u);
                let (rv, srv, orv) = self.find(v);
                let cu = su * sru;
                let cv = sv * srv;
                // cu * k_ru - cv * k_rv == d, where d = rhs - su*oru + sv*orv
                let d = mod_add(
                    mod_sub(rhs % n, self.signed_val(su, oru), n),
                    self.signed_val(sv, orv),
                    n,
                );
                if ru == rv {
                    if cu == cv {
                        // Exact k-cancellation (coeff = 0): zero information.
                        return (0, false);
                    }
                    // (cu - cv) * k_ru == d, where cu - cv is +2 (cu=1) or -2 (cu=-1).
                    let inv2 = n.div_ceil(2);
                    let k_ru = if cu > 0 {
                        mod_mul(d, inv2, n)
                    } else {
                        mod_mul(mod_neg(d, n), inv2, n)
                    };
                    (self.solve_component(ru, k_ru), false)
                } else {
                    // cv * k_rv == cu * k_ru - d => k_rv == (cu*cv) * k_ru + (-cv * d)
                    let new_sign = cu * cv;
                    let new_off = self.signed_val(-cv, d);
                    self.parent[rv] = ru;
                    self.rel_sign[rv] = new_sign;
                    self.rel_off[rv] = new_off;
                    (0, true)
                }
            }
        }
    }
}

#[derive(Clone, Copy)]
struct PureGStepTable {
    pt: [Point; 16],
    alpha: [u64; 16],
    salt: u64,
}

fn build_pure_g_steps(curve: &Curve, rng: &mut SplitMix64) -> PureGStepTable {
    let salt = rng.next_u64();
    let mut pt = [Point::Infinity; 16];
    let mut alpha = [0u64; 16];
    for i in 0..16 {
        loop {
            let a = rng.gen_nonzero(curve.n);
            let p = curve.scalar_mul(a, curve.g);
            if p != Point::Infinity {
                pt[i] = p;
                alpha[i] = a;
                break;
            }
        }
    }
    PureGStepTable { pt, alpha, salt }
}

/// Pure-G `<-1>`-negation step with 1-step memoryless 2-cycle symmetry-breaking.
#[inline]
fn pure_g_neg_step(
    curve: &Curve,
    steps: &PureGStepTable,
    cur_pt: Point,
    cur_a: u64,
    cur_s: i8,
) -> Option<(Point, u64, i8)> {
    let Point::Affine(x_cur, _) = cur_pt else {
        return None;
    };
    let mut r = (walk_hash(x_cur, steps.salt) & 15) as usize;
    let mut next_raw = curve.add(cur_pt, steps.pt[r]);
    if let Point::Affine(nx, ny) = next_raw {
        if ny > (curve.p - 1) / 2 && (walk_hash(nx, steps.salt) & 15) as usize == r && x_cur < nx {
            r = (r + 1) & 15;
            next_raw = curve.add(cur_pt, steps.pt[r]);
        }
    }
    if next_raw == Point::Infinity {
        return None;
    }
    let mut na = mod_add(cur_a, steps.alpha[r], curve.n);
    let mut ns = cur_s;
    let (cpt, neg) = curve.canon(next_raw);
    if neg {
        na = mod_neg(na, curve.n);
        ns = -ns;
    }
    Some((cpt, na, ns))
}

#[derive(Clone, Copy)]
struct MultiDpEntry {
    /// None => G-trail (s = 0); Some(j) => target Q_j trail with sign s in {+1, -1}.
    target: Option<usize>,
    a: u64,
    s: i8,
}

fn spawn_multi_trail(
    curve: &Curve,
    targets: &[Point],
    target: Option<usize>,
    rng: &mut SplitMix64,
) -> (Point, u64, i8) {
    loop {
        let a = rng.gen_nonzero(curve.n);
        let base = curve.scalar_mul(a, curve.g);
        let raw = match target {
            None => base,
            Some(j) => curve.add(base, targets[j]),
        };
        if raw != Point::Infinity {
            let (cpt, neg) = curve.canon(raw);
            let s0: i8 = if target.is_some() { 1 } else { 0 };
            let (ca, cs) = if neg {
                (mod_neg(a, curve.n), -s0)
            } else {
                (a, s0)
            };
            return (cpt, ca, cs);
        }
    }
}

#[derive(Clone, Debug)]
pub struct MultiMofMResult {
    pub total_steps: u64,
    pub solved_count: usize,
    pub total_targets: usize,
    pub all_verified: bool,
    pub dp_stored: usize,
    pub fruitless_escapes: u64,
    pub peak_bytes: usize,
}

/// Panel 2 & Panel 4: M-of-M All-Keys Batch Recovery (zero precomp, Kuhn-Struik shared DP).
pub fn solve_vw_mofm(
    curve: &Curve,
    targets: &[Point],
    dp_bits: u32,
    seed: u64,
) -> MultiMofMResult {
    let m = targets.len();
    let mut rng = SplitMix64::new(seed);
    let steps_tbl = build_pure_g_steps(curve, &mut rng);
    let dp_mask = (1u64 << dp_bits) - 1;
    let max_trail = 20u64 << dp_bits;
    let sqrt_mn = ((m as f64) * (curve.n as f64)).sqrt().ceil() as u64;
    let safety_cap = 60 * sqrt_mn + 1000 * (m as u64) + 20_000;

    let mut graph = TargetGraph::new(curve, targets);
    let mut dp_table: HashMap<u64, MultiDpEntry> = HashMap::new();
    let mut total_steps = 0u64;
    let mut fruitless_escapes = 0u64;
    let mut trail_counter = 0u64;

    while graph.solved_count < m && total_steps < safety_cap {
        let unsolved: Vec<usize> = (0..m).filter(|&j| graph.solved[j].is_none()).collect();
        if unsolved.is_empty() {
            break;
        }
        // Before any target is solved, mix G-trails so M=1 and small M resolve rapidly;
        // once >=1 target is solved, its DPs already act as known G-points!
        let chosen_target = if graph.solved_count == 0 {
            let g_period = if m == 1 { 2 } else { (m.min(8) + 1) as u64 };
            if trail_counter.is_multiple_of(g_period) {
                None
            } else {
                Some(unsolved[(trail_counter as usize) % unsolved.len()])
            }
        } else {
            Some(unsolved[(trail_counter as usize) % unsolved.len()])
        };
        trail_counter += 1;

        let (mut pt, mut a, mut s) = spawn_multi_trail(curve, targets, chosen_target, &mut rng);
        let mut tlen = 0u64;

        while tlen < max_trail && total_steps < safety_cap {
            total_steps += 1;
            tlen += 1;
            let Some((npt, na, ns)) = pure_g_neg_step(curve, &steps_tbl, pt, a, s) else {
                fruitless_escapes += 1;
                break;
            };
            pt = npt;
            a = na;
            s = ns;

            let Point::Affine(nx, _) = pt else {
                unreachable!()
            };
            if (nx & dp_mask) == 0 {
                let cur_entry = MultiDpEntry {
                    target: chosen_target,
                    a,
                    s,
                };
                if let Some(&old) = dp_table.get(&nx) {
                    // Canonical equality: old.a*G + old.s*Q_old == cur.a*G + cur.s*Q_cur.
                    let rhs = mod_sub(cur_entry.a, old.a, curve.n);
                    match (old.target, cur_entry.target) {
                        (None, None) => {}
                        (Some(u), None) => {
                            graph.add_known_eq(u, old.s, rhs);
                        }
                        (None, Some(v)) => {
                            graph.add_known_eq(v, cur_entry.s, mod_neg(rhs, curve.n));
                        }
                        (Some(u), Some(v)) => {
                            graph.add_pair_eq(u, old.s, v, cur_entry.s, rhs);
                        }
                    }
                    // Also check opposite sign (only needed if y == 0).
                    let Point::Affine(_, ny) = pt else {
                        unreachable!()
                    };
                    if ny == 0 {
                        let rhs_neg = mod_neg(mod_add(old.a, cur_entry.a, curve.n), curve.n);
                        match (old.target, cur_entry.target) {
                            (None, None) => {}
                            (Some(u), None) => {
                                graph.add_known_eq(u, old.s, rhs_neg);
                            }
                            (None, Some(v)) => {
                                graph.add_known_eq(v, cur_entry.s, rhs_neg);
                            }
                            (Some(u), Some(v)) => {
                                graph.add_pair_eq(u, old.s, v, -cur_entry.s, rhs_neg);
                            }
                        }
                    }
                } else {
                    dp_table.insert(nx, cur_entry);
                }
                break;
            }
        }
        if tlen >= max_trail {
            fruitless_escapes += 1;
        }
    }

    let all_verified = graph.solved_count == m
        && (0..m).all(|j| matches!(graph.solved[j], Some(kj) if curve.verify_dlog(kj, targets[j])));
    let peak_bytes = dp_table.len() * 32 + m * 32 + 16 * 32;
    MultiMofMResult {
        total_steps,
        solved_count: graph.solved_count,
        total_targets: m,
        all_verified,
        dp_stored: dp_table.len(),
        fruitless_escapes,
        peak_bytes,
    }
}

#[derive(Clone, Debug)]
pub struct Multi1ofMResult {
    pub precomp_steps: u64,
    pub online_steps: u64,
    pub total_steps: u64,
    pub solved_target: usize,
    pub k_rec: u64,
    pub verified: bool,
    pub dp_stored: usize,
    pub fruitless_escapes: u64,
    pub peak_bytes: usize,
}

/// Panel 2 & Panel 4: Precomputed-table 1-of-M (W_pre = ceil(sqrt(M * N)) pure-G DP table).
pub fn solve_vw_precomp_1ofm(
    curve: &Curve,
    targets: &[Point],
    dp_bits: u32,
    seed: u64,
) -> Multi1ofMResult {
    let m = targets.len();
    let mut rng = SplitMix64::new(seed);
    let steps_tbl = build_pure_g_steps(curve, &mut rng);
    let dp_mask = (1u64 << dp_bits) - 1;
    let max_trail = 20u64 << dp_bits;

    let w_pre_target = ((m as f64) * (curve.n as f64)).sqrt().ceil() as u64;
    let mut dp_table: HashMap<u64, MultiDpEntry> = HashMap::new();
    let mut precomp_steps = 0u64;
    let mut fruitless_escapes = 0u64;

    // Phase 1: Precompute shared curve G-table of W_pre steps.
    while precomp_steps < w_pre_target {
        let (mut pt, mut a, mut s) = spawn_multi_trail(curve, targets, None, &mut rng);
        let mut tlen = 0u64;
        while tlen < max_trail && precomp_steps < w_pre_target {
            precomp_steps += 1;
            tlen += 1;
            let Some((npt, na, ns)) = pure_g_neg_step(curve, &steps_tbl, pt, a, s) else {
                fruitless_escapes += 1;
                break;
            };
            pt = npt;
            a = na;
            s = ns;
            let Point::Affine(nx, _) = pt else {
                unreachable!()
            };
            if (nx & dp_mask) == 0 {
                dp_table.entry(nx).or_insert(MultiDpEntry {
                    target: None,
                    a,
                    s: 0,
                });
                break;
            }
        }
        if tlen >= max_trail {
            fruitless_escapes += 1;
        }
    }

    // Phase 2: Online 1-of-M search across Q_0..Q_{M-1} until first key verified.
    let mut graph = TargetGraph::new(curve, targets);
    let mut online_steps = 0u64;
    let sqrt_n = (curve.n as f64).sqrt().ceil() as u64;
    let safety_cap = 60 * sqrt_n + 20_000;
    let mut trail_counter = 0usize;

    while graph.solved_count == 0 && online_steps < safety_cap {
        let j = trail_counter % m;
        trail_counter += 1;
        let (mut pt, mut a, mut s) = spawn_multi_trail(curve, targets, Some(j), &mut rng);
        let mut tlen = 0u64;
        while tlen < max_trail && online_steps < safety_cap {
            online_steps += 1;
            tlen += 1;
            let Some((npt, na, ns)) = pure_g_neg_step(curve, &steps_tbl, pt, a, s) else {
                fruitless_escapes += 1;
                break;
            };
            pt = npt;
            a = na;
            s = ns;
            let Point::Affine(nx, _) = pt else {
                unreachable!()
            };
            if (nx & dp_mask) == 0 {
                let cur_entry = MultiDpEntry {
                    target: Some(j),
                    a,
                    s,
                };
                if let Some(&old) = dp_table.get(&nx) {
                    let rhs = mod_sub(cur_entry.a, old.a, curve.n);
                    match old.target {
                        None => {
                            graph.add_known_eq(j, cur_entry.s, mod_neg(rhs, curve.n));
                        }
                        Some(u) => {
                            graph.add_pair_eq(u, old.s, j, cur_entry.s, rhs);
                        }
                    }
                    if graph.solved_count > 0 {
                        break;
                    }
                } else {
                    dp_table.insert(nx, cur_entry);
                }
                break;
            }
        }
        if tlen >= max_trail {
            fruitless_escapes += 1;
        }
    }

    let (solved_target, k_rec, verified) = graph
        .solved
        .iter()
        .enumerate()
        .find_map(|(idx, opt)| opt.map(|k| (idx, k, curve.verify_dlog(k, targets[idx]))))
        .unwrap_or((0, 0, false));
    let peak_bytes = dp_table.len() * 32 + m * 32 + 16 * 32;
    Multi1ofMResult {
        precomp_steps,
        online_steps,
        total_steps: precomp_steps + online_steps,
        solved_target,
        k_rec,
        verified,
        dp_stored: dp_table.len(),
        fruitless_escapes,
        peak_bytes,
    }
}

/// Panel 2 & Panel 4: Cold Online 1-of-M (W_pre = 0, zero precomputation).
pub fn solve_vw_cold_1ofm(
    curve: &Curve,
    targets: &[Point],
    dp_bits: u32,
    seed: u64,
) -> Multi1ofMResult {
    let m = targets.len();
    let mut rng = SplitMix64::new(seed);
    let steps_tbl = build_pure_g_steps(curve, &mut rng);
    let dp_mask = (1u64 << dp_bits) - 1;
    let max_trail = 20u64 << dp_bits;
    let sqrt_n = (curve.n as f64).sqrt().ceil() as u64;
    let safety_cap = 80 * sqrt_n + 20_000;

    let mut graph = TargetGraph::new(curve, targets);
    let mut dp_table: HashMap<u64, MultiDpEntry> = HashMap::new();
    let mut total_steps = 0u64;
    let mut fruitless_escapes = 0u64;
    let mut trail_counter = 0usize;

    while graph.solved_count == 0 && total_steps < safety_cap {
        // Optimal 50/50 split between G-trails and round-robin Q_j trails.
        let chosen_target = if (trail_counter & 1) == 0 {
            None
        } else {
            Some((trail_counter >> 1) % m)
        };
        trail_counter += 1;

        let (mut pt, mut a, mut s) = spawn_multi_trail(curve, targets, chosen_target, &mut rng);
        let mut tlen = 0u64;
        while tlen < max_trail && total_steps < safety_cap {
            total_steps += 1;
            tlen += 1;
            let Some((npt, na, ns)) = pure_g_neg_step(curve, &steps_tbl, pt, a, s) else {
                fruitless_escapes += 1;
                break;
            };
            pt = npt;
            a = na;
            s = ns;
            let Point::Affine(nx, _) = pt else {
                unreachable!()
            };
            if (nx & dp_mask) == 0 {
                let cur_entry = MultiDpEntry {
                    target: chosen_target,
                    a,
                    s,
                };
                if let Some(&old) = dp_table.get(&nx) {
                    let rhs = mod_sub(cur_entry.a, old.a, curve.n);
                    match (old.target, cur_entry.target) {
                        (None, None) => {}
                        (Some(u), None) => {
                            graph.add_known_eq(u, old.s, rhs);
                        }
                        (None, Some(v)) => {
                            graph.add_known_eq(v, cur_entry.s, mod_neg(rhs, curve.n));
                        }
                        (Some(u), Some(v)) => {
                            graph.add_pair_eq(u, old.s, v, cur_entry.s, rhs);
                        }
                    }
                    if graph.solved_count > 0 {
                        break;
                    }
                } else {
                    dp_table.insert(nx, cur_entry);
                }
                break;
            }
        }
        if tlen >= max_trail {
            fruitless_escapes += 1;
        }
    }

    let (solved_target, k_rec, verified) = graph
        .solved
        .iter()
        .enumerate()
        .find_map(|(idx, opt)| opt.map(|k| (idx, k, curve.verify_dlog(k, targets[idx]))))
        .unwrap_or((0, 0, false));
    let peak_bytes = dp_table.len() * 32 + m * 32 + 16 * 32;
    Multi1ofMResult {
        precomp_steps: 0,
        online_steps: total_steps,
        total_steps,
        solved_target,
        k_rec,
        verified,
        dp_stored: dp_table.len(),
        fruitless_escapes,
        peak_bytes,
    }
}

// ---------------------------------------------------------------------------
// Panel 3B & Panel 4: Fake Re-Randomized Multi-Target Q_j = Q + [r_j]G
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct FakeMultiResult {
    pub k_rec: u64,
    pub verified: bool,
    pub total_steps: u64,
    pub total_collisions: u64,
    pub cross_target_collisions: u64,
    pub cross_target_k_cancelled: u64,
    pub same_target_collisions: u64,
    pub gg_collisions: u64,
    pub useful_collisions: u64,
    pub dp_stored: usize,
    pub fruitless_escapes: u64,
    pub peak_bytes: usize,
}

/// Non-negated pure-G additive multi-target VW DP search on fake shifted targets
/// `Q_j = Q + [r_j]G` (`M` copies). If `uniform_seeding == true`, each trail selects
/// uniformly from `{G, Q_0, ..., Q_{M-1}}`; otherwise balanced 50/50 `G` vs `Q_j`.
pub fn solve_vw_fake_rerandomized(
    curve: &Curve,
    q: Point,
    shifts: &[u64],
    dp_bits: u32,
    uniform_seeding: bool,
    seed: u64,
) -> FakeMultiResult {
    let m = shifts.len();
    let targets: Vec<Point> = shifts
        .iter()
        .map(|&rj| curve.add(q, curve.scalar_mul(rj, curve.g)))
        .collect();

    let mut rng = SplitMix64::new(seed);
    let steps_tbl = build_pure_g_steps(curve, &mut rng);
    let dp_mask = (1u64 << dp_bits) - 1;
    let max_trail = 20u64 << dp_bits;
    let sqrt_mn = ((m as f64) * (curve.n as f64)).sqrt().ceil() as u64;
    let safety_cap = 120 * sqrt_mn + 40_000;

    // Key by full affine point (x, y) since walk is non-negated pure-G additive.
    let mut dp_table: HashMap<(u64, u64), (Option<usize>, u64)> = HashMap::new();
    let mut total_steps = 0u64;
    let mut total_collisions = 0u64;
    let mut cross_target_collisions = 0u64;
    let mut cross_target_k_cancelled = 0u64;
    let mut same_target_collisions = 0u64;
    let mut gg_collisions = 0u64;
    let mut useful_collisions = 0u64;
    let mut fruitless_escapes = 0u64;
    let mut trail_counter = 0usize;

    while total_steps < safety_cap {
        let chosen_target = if uniform_seeding {
            let pick = rng.gen_range((m + 1) as u64) as usize;
            if pick == 0 {
                None
            } else {
                Some(pick - 1)
            }
        } else if (trail_counter & 1) == 0 {
            None
        } else {
            Some((trail_counter >> 1) % m)
        };
        trail_counter += 1;

        let mut a = rng.gen_nonzero(curve.n);
        let mut pt = match chosen_target {
            None => curve.scalar_mul(a, curve.g),
            Some(j) => curve.add(curve.scalar_mul(a, curve.g), targets[j]),
        };
        if pt == Point::Infinity {
            continue;
        }

        let mut tlen = 0u64;
        while tlen < max_trail && total_steps < safety_cap {
            let Point::Affine(x_cur, _) = pt else {
                break;
            };
            let r = (walk_hash(x_cur, steps_tbl.salt) & 15) as usize;
            pt = curve.add(pt, steps_tbl.pt[r]);
            a = mod_add(a, steps_tbl.alpha[r], curve.n);
            total_steps += 1;
            tlen += 1;

            let Point::Affine(nx, ny) = pt else {
                fruitless_escapes += 1;
                break;
            };

            if (nx & dp_mask) == 0 {
                if let Some(&(old_tgt, old_a)) = dp_table.get(&(nx, ny)) {
                    total_collisions += 1;
                    match (old_tgt, chosen_target) {
                        (None, None) => {
                            gg_collisions += 1;
                        }
                        (Some(i), Some(j)) => {
                            // Verify exact algebraic k-cancellation:
                            // (old_a + r_i) - (a + r_j) == 0 (mod n) -> 0 * k == 0!
                            let lhs = mod_add(old_a, shifts[i], curve.n);
                            let rhs = mod_add(a, shifts[j], curve.n);
                            let cancels = lhs == rhs;
                            if i != j {
                                cross_target_collisions += 1;
                                if cancels {
                                    cross_target_k_cancelled += 1;
                                }
                            } else {
                                same_target_collisions += 1;
                            }
                        }
                        (Some(j), None) => {
                            // old_a*G + Q_j == a*G => k + r_j == a - old_a (mod n)
                            let kj = mod_sub(a, old_a, curve.n);
                            let k_rec = mod_sub(kj, shifts[j], curve.n);
                            if curve.verify_dlog(k_rec, q) {
                                useful_collisions += 1;
                                let peak_bytes = dp_table.len() * 32 + m * 32 + 16 * 32;
                                return FakeMultiResult {
                                    k_rec,
                                    verified: true,
                                    total_steps,
                                    total_collisions,
                                    cross_target_collisions,
                                    cross_target_k_cancelled,
                                    same_target_collisions,
                                    gg_collisions,
                                    useful_collisions,
                                    dp_stored: dp_table.len(),
                                    fruitless_escapes,
                                    peak_bytes,
                                };
                            }
                        }
                        (None, Some(j)) => {
                            // old_a*G == a*G + Q_j => k + r_j == old_a - a (mod n)
                            let kj = mod_sub(old_a, a, curve.n);
                            let k_rec = mod_sub(kj, shifts[j], curve.n);
                            if curve.verify_dlog(k_rec, q) {
                                useful_collisions += 1;
                                let peak_bytes = dp_table.len() * 32 + m * 32 + 16 * 32;
                                return FakeMultiResult {
                                    k_rec,
                                    verified: true,
                                    total_steps,
                                    total_collisions,
                                    cross_target_collisions,
                                    cross_target_k_cancelled,
                                    same_target_collisions,
                                    gg_collisions,
                                    useful_collisions,
                                    dp_stored: dp_table.len(),
                                    fruitless_escapes,
                                    peak_bytes,
                                };
                            }
                        }
                    }
                } else {
                    dp_table.insert((nx, ny), (chosen_target, a));
                }
                break;
            }
        }
        if tlen >= max_trail {
            fruitless_escapes += 1;
        }
    }

    let peak_bytes = dp_table.len() * 32 + m * 32 + 16 * 32;
    FakeMultiResult {
        k_rec: 0,
        verified: false,
        total_steps,
        total_collisions,
        cross_target_collisions,
        cross_target_k_cancelled,
        same_target_collisions,
        gg_collisions,
        useful_collisions,
        dp_stored: dp_table.len(),
        fruitless_escapes,
        peak_bytes,
    }
}

// ---------------------------------------------------------------------------
// Statistical utilities: OLS & Deterministic Bootstrap 95% CIs
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r_squared: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
}

pub fn ols_raw(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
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
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let r2 = if syy > 0.0 && sxx > 0.0 {
        (sxy * sxy) / (sxx * syy)
    } else {
        1.0
    };
    (slope, intercept, r2)
}

pub fn ols_with_bootstrap(xs: &[f64], ys: &[f64], resamples: usize, seed: u64) -> OlsFit {
    let (slope, intercept, r_squared) = ols_raw(xs, ys);
    let m = xs.len();
    let mut rng = SplitMix64::new(seed);
    let mut slopes = Vec::with_capacity(resamples);
    let mut bx = vec![0.0; m];
    let mut by = vec![0.0; m];
    for _ in 0..resamples {
        for i in 0..m {
            let idx = rng.gen_range(m as u64) as usize;
            bx[i] = xs[idx];
            by[i] = ys[idx];
        }
        let (s, _, _) = ols_raw(&bx, &by);
        slopes.push(s);
    }
    slopes.sort_by(|a, b| a.total_cmp(b));
    let lo_idx = ((resamples as f64) * 0.025).floor() as usize;
    let hi_idx = (((resamples as f64) * 0.975).ceil() as usize).min(resamples - 1);
    OlsFit {
        slope,
        intercept,
        r_squared,
        ci95_lo: slopes[lo_idx],
        ci95_hi: slopes[hi_idx],
    }
}

/// Coefficient of determination R^2 between observed `obs` and predicted `pred` (no free slope).
pub fn r_squared_direct(obs: &[f64], pred: &[f64]) -> f64 {
    let mean_obs = obs.iter().sum::<f64>() / (obs.len() as f64);
    let ss_res: f64 = obs
        .iter()
        .zip(pred.iter())
        .map(|(&o, &p)| (o - p) * (o - p))
        .sum();
    let ss_tot: f64 = obs.iter().map(|&o| (o - mean_obs) * (o - mean_obs)).sum();
    if ss_tot > 0.0 {
        1.0 - ss_res / ss_tot
    } else {
        1.0
    }
}

/// Linear Pearson R^2 between observed `obs` and theory `pred` (allowing constant walk factor c).
pub fn r_squared_affine(obs: &[f64], pred: &[f64]) -> (f64, f64, f64) {
    ols_raw(pred, obs)
}

// ---------------------------------------------------------------------------
// Minimal zero-dep SEEDS.json parser
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct SeedConfig {
    pub corpus_curve_gen: u64,
    pub panel1_targets: u64,
    pub panel1_walks: u64,
    pub panel2_targets: u64,
    pub panel2_walks: u64,
    pub panel3a_targets: u64,
    pub panel3a_walks: u64,
    pub panel3b_shifts: u64,
    pub panel3b_walks: u64,
    pub panel4_targets: u64,
    pub panel4_walks: u64,
    pub bootstrap_ci: u64,
    pub corpus_bits_28: Vec<u32>,
    pub panel1_indices: Vec<usize>,
    pub panel2_indices: Vec<usize>,
}

fn extract_u64_key(text: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let pos = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + pat.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let digits: String = after.chars().take_while(|c| c.is_ascii_digit()).collect();
    digits.parse::<u64>().expect("invalid u64")
}

fn extract_u64_array(text: &str, key: &str) -> Vec<u64> {
    let pat = format!("\"{key}\"");
    let pos = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing array key {key} in SEEDS.json"));
    let rest = &text[pos + pat.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb + 1..].find(']').expect("missing ]");
    rest[lb + 1..lb + 1 + rb]
        .split(',')
        .filter_map(|tok| {
            let s = tok.trim();
            if s.is_empty() {
                None
            } else {
                Some(s.parse::<u64>().expect("invalid array element"))
            }
        })
        .collect()
}

pub fn parse_seeds_json(text: &str) -> SeedConfig {
    SeedConfig {
        corpus_curve_gen: extract_u64_key(text, "corpus_curve_gen"),
        panel1_targets: extract_u64_key(text, "panel1_targets"),
        panel1_walks: extract_u64_key(text, "panel1_walks"),
        panel2_targets: extract_u64_key(text, "panel2_targets"),
        panel2_walks: extract_u64_key(text, "panel2_walks"),
        panel3a_targets: extract_u64_key(text, "panel3a_targets"),
        panel3a_walks: extract_u64_key(text, "panel3a_walks"),
        panel3b_shifts: extract_u64_key(text, "panel3b_shifts"),
        panel3b_walks: extract_u64_key(text, "panel3b_walks"),
        panel4_targets: extract_u64_key(text, "panel4_targets"),
        panel4_walks: extract_u64_key(text, "panel4_walks"),
        bootstrap_ci: extract_u64_key(text, "bootstrap_ci"),
        corpus_bits_28: extract_u64_array(text, "corpus_bits_28")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        panel1_indices: extract_u64_array(text, "panel1_curve_indices")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        panel2_indices: extract_u64_array(text, "panel2_curve_indices")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
    }
}

// ---------------------------------------------------------------------------
// Full Experiment Runner (Panels 1-4 -> exact JSON string)
// ---------------------------------------------------------------------------

pub fn run_all_panels(cfg: &SeedConfig) -> String {
    let t_start = Instant::now();
    let curves = generate_corpus(&cfg.corpus_bits_28, cfg.corpus_curve_gen);
    assert_eq!(curves.len(), 28);

    // =======================================================================
    // PANEL 1: Positive Control A — P-Processor Linear Speedup & VW Tail Law
    // =======================================================================
    let p_vals = [1usize, 2, 4, 8, 16, 32];
    let p1_curves: Vec<&Curve> = cfg.panel1_indices.iter().map(|&i| &curves[i]).collect();
    assert_eq!(p1_curves.len(), 20);

    let mut p1_t_rng = SplitMix64::new(cfg.panel1_targets);
    let mut p1_w_rng = SplitMix64::new(cfg.panel1_walks);

    // Primary d=1 (12 seeds/cell) + Tail-check d=3 (8 seeds/cell)
    let mut p1_d1_total = 0usize;
    let mut p1_d1_verified = 0usize;
    let mut p1_d3_total = 0usize;
    let mut p1_d3_verified = 0usize;

    let mut p1_d1_wall_by_p = vec![0.0f64; p_vals.len()];
    let mut p1_d1_work_by_p = vec![0.0f64; p_vals.len()];
    let mut p1_d1_dp_by_p = vec![0.0f64; p_vals.len()];
    let mut p1_d1_obs_cells = Vec::new();
    let mut p1_d1_vw_cells = Vec::new();
    let mut p1_d1_rows_json = Vec::new();

    let mut p1_d3_wall_by_p = vec![0.0f64; p_vals.len()];
    let mut p1_d3_work_by_p = vec![0.0f64; p_vals.len()];
    let mut p1_d3_obs_cells = Vec::new();
    let mut p1_d3_vw_cells = Vec::new();

    for c in &p1_curves {
        let vw_base = (std::f64::consts::PI * (c.n as f64) / 4.0).sqrt();
        for (pi, &p_cnt) in p_vals.iter().enumerate() {
            // d = 1 (theta = 1/2, 1/theta = 2)
            let mut sum_w = 0.0;
            let mut sum_wall = 0.0;
            let mut sum_dp = 0.0;
            let mut sum_esc = 0u64;
            let seeds_d1 = 12usize;
            for _ in 0..seeds_d1 {
                let k = p1_t_rng.gen_nonzero(c.n);
                let q = c.scalar_mul(k, c.g);
                let res = solve_vw_single_target(c, q, p_cnt, 1, p1_w_rng.next_u64());
                p1_d1_total += 1;
                if res.verified && res.k_rec == k {
                    p1_d1_verified += 1;
                }
                sum_w += res.total_steps as f64;
                sum_wall += res.wall_depth as f64;
                sum_dp += res.dp_stored as f64;
                sum_esc += res.fruitless_escapes;
            }
            let mw = sum_w / (seeds_d1 as f64);
            let mwall = sum_wall / (seeds_d1 as f64);
            let mdp = sum_dp / (seeds_d1 as f64);
            let vw_pred_d1 = vw_base + (p_cnt as f64) * 2.0;
            p1_d1_wall_by_p[pi] += mwall / (p1_curves.len() as f64);
            p1_d1_work_by_p[pi] += mw / (p1_curves.len() as f64);
            p1_d1_dp_by_p[pi] += mdp / (p1_curves.len() as f64);
            p1_d1_obs_cells.push(mw);
            p1_d1_vw_cells.push(vw_pred_d1);
            p1_d1_rows_json.push(format!(
                "{{\"curve\":{},\"bits\":{},\"n\":{},\"p\":{},\"mean_total_steps\":{:.3},\"mean_wall_depth\":{:.3},\"vw_theory_steps\":{:.3},\"mean_dp_stored\":{:.3},\"fruitless_escapes\":{}}}",
                c.index, c.bits, c.n, p_cnt, mw, mwall, vw_pred_d1, mdp, sum_esc
            ));

            // d = 3 (theta = 1/8, 1/theta = 8)
            let mut sum_w3 = 0.0;
            let mut sum_wall3 = 0.0;
            let seeds_d3 = 8usize;
            for _ in 0..seeds_d3 {
                let k = p1_t_rng.gen_nonzero(c.n);
                let q = c.scalar_mul(k, c.g);
                let res = solve_vw_single_target(c, q, p_cnt, 3, p1_w_rng.next_u64());
                p1_d3_total += 1;
                if res.verified && res.k_rec == k {
                    p1_d3_verified += 1;
                }
                sum_w3 += res.total_steps as f64;
                sum_wall3 += res.wall_depth as f64;
            }
            let mw3 = sum_w3 / (seeds_d3 as f64);
            let mwall3 = sum_wall3 / (seeds_d3 as f64);
            let vw_pred_d3 = vw_base + (p_cnt as f64) * 8.0;
            p1_d3_wall_by_p[pi] += mwall3 / (p1_curves.len() as f64);
            p1_d3_work_by_p[pi] += mw3 / (p1_curves.len() as f64);
            p1_d3_obs_cells.push(mw3);
            p1_d3_vw_cells.push(vw_pred_d3);
        }
    }

    let log_p: Vec<f64> = p_vals.iter().map(|&p| (p as f64).log2()).collect();
    let log_wall_d1: Vec<f64> = p1_d1_wall_by_p.iter().map(|&v| v.log2()).collect();
    let p1_wall_ols = ols_with_bootstrap(&log_p, &log_wall_d1, 1000, cfg.bootstrap_ci ^ 1);
    let p1_speedup_p32 = p1_d1_wall_by_p[0] / p1_d1_wall_by_p[5];
    let p1_work_ratio_p32 = p1_d1_work_by_p[5] / p1_d1_work_by_p[0];
    let (_, _, p1_d1_r2_affine) = r_squared_affine(&p1_d1_obs_cells, &p1_d1_vw_cells);
    let p1_d1_r2_direct = r_squared_direct(&p1_d1_obs_cells, &p1_d1_vw_cells);
    let (_, _, p1_d3_r2_affine) = r_squared_affine(&p1_d3_obs_cells, &p1_d3_vw_cells);
    let p1_d3_r2_direct = r_squared_direct(&p1_d3_obs_cells, &p1_d3_vw_cells);
    // Also fit aggregated mean-across-curves vs VW formula (6 P values):
    let mean_vw_base: f64 = p1_curves
        .iter()
        .map(|c| (std::f64::consts::PI * (c.n as f64) / 4.0).sqrt())
        .sum::<f64>()
        / (p1_curves.len() as f64);
    let p1_d1_theory_by_p: Vec<f64> = p_vals
        .iter()
        .map(|&p| mean_vw_base + (p as f64) * 2.0)
        .collect();
    let (_, _, p1_d1_mean_r2) = r_squared_affine(&p1_d1_work_by_p, &p1_d1_theory_by_p);
    let p1_d3_theory_by_p: Vec<f64> = p_vals
        .iter()
        .map(|&p| mean_vw_base + (p as f64) * 8.0)
        .collect();
    let (_, _, p1_d3_mean_r2) = r_squared_affine(&p1_d3_work_by_p, &p1_d3_theory_by_p);
    // 30-cell (bit_length x P) averaged fit (4 curves x 12 seeds = 48 runs per cell):
    let mut bp_obs_d1 = Vec::with_capacity(30);
    let mut bp_vw_d1 = Vec::with_capacity(30);
    let mut bp_obs_d3 = Vec::with_capacity(30);
    let mut bp_vw_d3 = Vec::with_capacity(30);
    for b_idx in 0..5usize {
        for pi in 0..p_vals.len() {
            let mut so1 = 0.0;
            let mut sv1 = 0.0;
            let mut so3 = 0.0;
            let mut sv3 = 0.0;
            for k in 0..4usize {
                let flat = (b_idx * 4 + k) * p_vals.len() + pi;
                so1 += p1_d1_obs_cells[flat];
                sv1 += p1_d1_vw_cells[flat];
                so3 += p1_d3_obs_cells[flat];
                sv3 += p1_d3_vw_cells[flat];
            }
            bp_obs_d1.push(so1 / 4.0);
            bp_vw_d1.push(sv1 / 4.0);
            bp_obs_d3.push(so3 / 4.0);
            bp_vw_d3.push(sv3 / 4.0);
        }
    }
    let (_, _, p1_d1_bp_r2) = r_squared_affine(&bp_obs_d1, &bp_vw_d1);
    let p1_d1_bp_r2_direct = r_squared_direct(&bp_obs_d1, &bp_vw_d1);
    let (_, _, p1_d3_bp_r2) = r_squared_affine(&bp_obs_d3, &bp_vw_d3);

    // =======================================================================
    // PANEL 2: Positive Control B — Multi-Target M-of-M & 1-of-M (M in {1,4,16,64})
    // =======================================================================
    let m_vals = [1usize, 4, 16, 64];
    let p2_curves: Vec<&Curve> = cfg.panel2_indices.iter().map(|&i| &curves[i]).collect();
    let mut p2_t_rng = SplitMix64::new(cfg.panel2_targets);
    let mut p2_w_rng = SplitMix64::new(cfg.panel2_walks);

    let mut p2_mofm_total_keys = 0usize;
    let mut p2_mofm_verified_keys = 0usize;
    let mut p2_pre_total = 0usize;
    let mut p2_pre_verified = 0usize;
    let mut p2_cold_total = 0usize;
    let mut p2_cold_verified = 0usize;

    let mut mofm_total_by_m = vec![0.0f64; m_vals.len()];
    let mut mofm_per_target_by_m = vec![0.0f64; m_vals.len()];
    let mut pre1_online_by_m = vec![0.0f64; m_vals.len()];
    let mut pre1_total_by_m = vec![0.0f64; m_vals.len()];
    let mut cold1_total_by_m = vec![0.0f64; m_vals.len()];

    let mut mofm_norm_xs = Vec::new();
    let mut mofm_norm_tot_ys = Vec::new();
    let mut mofm_norm_per_ys = Vec::new();
    let mut pre1_norm_on_ys = Vec::new();
    let mut pre1_norm_tot_ys = Vec::new();
    let mut cold1_norm_ys = Vec::new();

    for c in &p2_curves {
        let sqrt_n = (c.n as f64).sqrt();
        for (mi, &m_cnt) in m_vals.iter().enumerate() {
            let seeds_p2 = 4usize;
            let mut sum_mofm = 0.0;
            let mut sum_pre_on = 0.0;
            let mut sum_pre_tot = 0.0;
            let mut sum_cold = 0.0;
            for _ in 0..seeds_p2 {
                let mut targets = Vec::with_capacity(m_cnt);
                for _ in 0..m_cnt {
                    let kj = p2_t_rng.gen_nonzero(c.n);
                    targets.push(c.scalar_mul(kj, c.g));
                }
                let r_mofm = solve_vw_mofm(c, &targets, 2, p2_w_rng.next_u64());
                p2_mofm_total_keys += m_cnt;
                if r_mofm.all_verified {
                    p2_mofm_verified_keys += r_mofm.solved_count;
                }
                sum_mofm += r_mofm.total_steps as f64;

                let r_pre = solve_vw_precomp_1ofm(c, &targets, 2, p2_w_rng.next_u64());
                p2_pre_total += 1;
                if r_pre.verified {
                    p2_pre_verified += 1;
                }
                sum_pre_on += r_pre.online_steps as f64;
                sum_pre_tot += r_pre.total_steps as f64;

                let r_cold = solve_vw_cold_1ofm(c, &targets, 2, p2_w_rng.next_u64());
                p2_cold_total += 1;
                if r_cold.verified {
                    p2_cold_verified += 1;
                }
                sum_cold += r_cold.total_steps as f64;
            }
            let mean_mofm = sum_mofm / (seeds_p2 as f64);
            let mean_per = mean_mofm / (m_cnt as f64);
            let mean_pre_on = sum_pre_on / (seeds_p2 as f64);
            let mean_pre_tot = sum_pre_tot / (seeds_p2 as f64);
            let mean_cold = sum_cold / (seeds_p2 as f64);

            mofm_total_by_m[mi] += (mean_mofm / sqrt_n) / (p2_curves.len() as f64);
            mofm_per_target_by_m[mi] += (mean_per / sqrt_n) / (p2_curves.len() as f64);
            pre1_online_by_m[mi] += (mean_pre_on / sqrt_n) / (p2_curves.len() as f64);
            pre1_total_by_m[mi] += (mean_pre_tot / sqrt_n) / (p2_curves.len() as f64);
            cold1_total_by_m[mi] += (mean_cold / sqrt_n) / (p2_curves.len() as f64);

            let lm = (m_cnt as f64).log2();
            mofm_norm_xs.push(lm);
            mofm_norm_tot_ys.push((mean_mofm / sqrt_n).log2());
            mofm_norm_per_ys.push((mean_per / sqrt_n).log2());
            pre1_norm_on_ys.push((mean_pre_on / sqrt_n).log2());
            pre1_norm_tot_ys.push((mean_pre_tot / sqrt_n).log2());
            cold1_norm_ys.push((mean_cold / sqrt_n).log2());
        }
    }

    let p2_mofm_tot_ols =
        ols_with_bootstrap(&mofm_norm_xs, &mofm_norm_tot_ys, 1000, cfg.bootstrap_ci ^ 2);
    let p2_mofm_per_ols =
        ols_with_bootstrap(&mofm_norm_xs, &mofm_norm_per_ys, 1000, cfg.bootstrap_ci ^ 3);
    let p2_pre1_on_ols =
        ols_with_bootstrap(&mofm_norm_xs, &pre1_norm_on_ys, 1000, cfg.bootstrap_ci ^ 4);
    let p2_pre1_tot_ols =
        ols_with_bootstrap(&mofm_norm_xs, &pre1_norm_tot_ys, 1000, cfg.bootstrap_ci ^ 5);
    let p2_cold1_ols =
        ols_with_bootstrap(&mofm_norm_xs, &cold1_norm_ys, 1000, cfg.bootstrap_ci ^ 6);

    let p2_mofm_64_speedup = mofm_per_target_by_m[0] / mofm_per_target_by_m[3];
    let p2_pre1_64_online_speedup = pre1_online_by_m[0] / pre1_online_by_m[3];
    let p2_cold1_64_ratio = cold1_total_by_m[3] / cold1_total_by_m[0];

    // =======================================================================
    // PANEL 3A: (P, theta) Sweep across 28 cold prime-order curves (12..18b)
    // =======================================================================
    let p3a_ps = [1usize, 4, 16];
    let p3a_ds = [2u32, 4, 6];
    let mut p3a_t_rng = SplitMix64::new(cfg.panel3a_targets);
    let mut p3a_w_rng = SplitMix64::new(cfg.panel3a_walks);

    let mut p3a_total_runs = 0usize;
    let mut p3a_verified_runs = 0usize;
    let mut p3a_sub_sqrt_violations = 0usize;
    let mut p3a_cells_json = Vec::new();
    let mut p3a_serial_baseline = vec![0.0f64; 28];

    // First compute P=1, d=2 baseline per curve cleanly inside the sweep loop.
    for &p_cnt in &p3a_ps {
        for &d_bits in &p3a_ds {
            let mut xs = Vec::with_capacity(28);
            let mut ys_work = Vec::with_capacity(28);
            let mut ys_wall = Vec::with_capacity(28);
            let mut sum_dp = 0.0;
            let mut sum_work = 0.0;
            let mut sum_wall = 0.0;
            let mut sum_ratio_vs_serial = 0.0;
            let mut sum_ratio_vs_vw_base = 0.0;
            let mut sum_pareto_prod_ratio = 0.0;
            let mut sum_esc = 0u64;

            for (ci, c) in curves.iter().enumerate() {
                let mut cw = 0.0;
                let mut cwall = 0.0;
                let mut cdp = 0.0;
                for _ in 0..4 {
                    let k = p3a_t_rng.gen_nonzero(c.n);
                    let q = c.scalar_mul(k, c.g);
                    let res = solve_vw_single_target(c, q, p_cnt, d_bits, p3a_w_rng.next_u64());
                    p3a_total_runs += 1;
                    if res.verified && res.k_rec == k {
                        p3a_verified_runs += 1;
                    }
                    cw += res.total_steps as f64;
                    cwall += res.wall_depth as f64;
                    cdp += res.dp_stored as f64;
                    sum_esc += res.fruitless_escapes;
                }
                cw /= 4.0;
                cwall /= 4.0;
                cdp /= 4.0;
                if p_cnt == 1 && d_bits == 2 {
                    p3a_serial_baseline[ci] = cw;
                }
                let vw_base = (std::f64::consts::PI * (c.n as f64) / 4.0).sqrt();
                xs.push((c.n as f64).log2());
                ys_work.push(cw.log2());
                ys_wall.push(cwall.log2());
                sum_work += cw;
                sum_wall += cwall;
                sum_dp += cdp;
                sum_ratio_vs_serial += cw / p3a_serial_baseline[ci].max(1.0);
                sum_ratio_vs_vw_base += cw / vw_base;
                let tail_theory = (p_cnt as f64) * ((1u64 << d_bits) as f64);
                sum_pareto_prod_ratio += (tail_theory * cdp) / ((p_cnt as f64) * cw);
            }
            let fit_w = ols_with_bootstrap(
                &xs,
                &ys_work,
                1000,
                cfg.bootstrap_ci ^ ((p_cnt as u64) * 31 + u64::from(d_bits)),
            );
            let fit_wall = ols_with_bootstrap(
                &xs,
                &ys_wall,
                1000,
                cfg.bootstrap_ci ^ ((p_cnt as u64) * 97 + u64::from(d_bits)),
            );
            let mean_ratio_vw = sum_ratio_vs_vw_base / 28.0;
            let mean_ratio_ser = sum_ratio_vs_serial / 28.0;
            // Sub-sqrt(N) total-work violation: mean total work < 0.80 * sqrt(pi*N/4)
            if mean_ratio_vw < 0.80 {
                p3a_sub_sqrt_violations += 1;
            }
            p3a_cells_json.push(format!(
                "{{\"p\":{},\"dp_bits\":{},\"inv_theta\":{},\"mean_total_steps\":{:.2},\"mean_wall_depth\":{:.2},\"mean_dp_stored\":{:.2},\"ratio_vs_serial\":{:.4},\"ratio_vs_vw_base\":{:.4},\"pareto_prod_over_pt\":{:.4},\"work_slope\":{:.4},\"work_ci95_lo\":{:.4},\"work_ci95_hi\":{:.4},\"wall_slope\":{:.4},\"fruitless_escapes\":{}}}",
                p_cnt,
                d_bits,
                1u64 << d_bits,
                sum_work / 28.0,
                sum_wall / 28.0,
                sum_dp / 28.0,
                mean_ratio_ser,
                mean_ratio_vw,
                sum_pareto_prod_ratio / 28.0,
                fit_w.slope,
                fit_w.ci95_lo,
                fit_w.ci95_hi,
                fit_wall.slope,
                sum_esc
            ));
        }
    }

    // =======================================================================
    // PANEL 3B: Fake Multi-Target Re-Randomization Q_j = Q + [r_j]G (M = 64)
    // =======================================================================
    let mut p3b_s_rng = SplitMix64::new(cfg.panel3b_shifts);
    let mut p3b_w_rng = SplitMix64::new(cfg.panel3b_walks);

    let mut p3b_unif_runs = 0usize;
    let mut p3b_unif_verified = 0usize;
    let mut p3b_unif_tot_colls = 0u64;
    let mut p3b_unif_cross_colls = 0u64;
    let mut p3b_unif_cross_cancelled = 0u64;
    let mut p3b_unif_same_colls = 0u64;
    let mut p3b_unif_gg_colls = 0u64;
    let mut p3b_unif_useful_colls = 0u64;
    let mut p3b_unif_ratio_sum = 0.0;

    let mut p3b_bal_runs = 0usize;
    let mut p3b_bal_verified = 0usize;
    let mut p3b_bal_tot_colls = 0u64;
    let mut p3b_bal_cross_colls = 0u64;
    let mut p3b_bal_cross_cancelled = 0u64;
    let mut p3b_bal_useful_colls = 0u64;
    let mut p3b_bal_ratio_sum = 0.0;
    let mut p3b_bal_ge_1x_curves = 0usize;
    let mut p3b_unif_ge_1x_curves = 0usize;

    for (ci, c) in curves.iter().enumerate() {
        let mut sum_u = 0.0;
        let mut sum_b = 0.0;
        for _ in 0..4 {
            let k = p3b_s_rng.gen_nonzero(c.n);
            let q = c.scalar_mul(k, c.g);
            let shifts: Vec<u64> = (0..64).map(|_| p3b_s_rng.gen_nonzero(c.n)).collect();

            let ru = solve_vw_fake_rerandomized(c, q, &shifts, 2, true, p3b_w_rng.next_u64());
            p3b_unif_runs += 1;
            if ru.verified && ru.k_rec == k {
                p3b_unif_verified += 1;
            }
            p3b_unif_tot_colls += ru.total_collisions;
            p3b_unif_cross_colls += ru.cross_target_collisions;
            p3b_unif_cross_cancelled += ru.cross_target_k_cancelled;
            p3b_unif_same_colls += ru.same_target_collisions;
            p3b_unif_gg_colls += ru.gg_collisions;
            p3b_unif_useful_colls += ru.useful_collisions;
            sum_u += ru.total_steps as f64;

            let rb = solve_vw_fake_rerandomized(c, q, &shifts, 2, false, p3b_w_rng.next_u64());
            p3b_bal_runs += 1;
            if rb.verified && rb.k_rec == k {
                p3b_bal_verified += 1;
            }
            p3b_bal_tot_colls += rb.total_collisions;
            p3b_bal_cross_colls += rb.cross_target_collisions;
            p3b_bal_cross_cancelled += rb.cross_target_k_cancelled;
            p3b_bal_useful_colls += rb.useful_collisions;
            sum_b += rb.total_steps as f64;
        }
        let mu = sum_u / 4.0;
        let mb = sum_b / 4.0;
        let base = p3a_serial_baseline[ci].max(1.0);
        if mu >= base {
            p3b_unif_ge_1x_curves += 1;
        }
        if mb >= base {
            p3b_bal_ge_1x_curves += 1;
        }
        p3b_unif_ratio_sum += mu / base;
        p3b_bal_ratio_sum += mb / base;
    }

    let p3b_unif_waste_frac =
        (p3b_unif_tot_colls - p3b_unif_useful_colls) as f64 / (p3b_unif_tot_colls.max(1) as f64);
    let p3b_unif_cross_cancel_frac =
        (p3b_unif_cross_cancelled as f64) / (p3b_unif_cross_colls.max(1) as f64);
    let p3b_bal_cross_cancel_frac =
        (p3b_bal_cross_cancelled as f64) / (p3b_bal_cross_colls.max(1) as f64);

    // =======================================================================
    // PANEL 4: End-to-End Head-to-Head Benchmarks (28 curves 12..18b)
    // =======================================================================
    let mut p4_t_rng = SplitMix64::new(cfg.panel4_targets);
    let mut p4_w_rng = SplitMix64::new(cfg.panel4_walks);

    let mut p4_xs = Vec::with_capacity(28);
    let mut p4_mofm64_per_ys = Vec::with_capacity(28);
    let mut p4_pre1of64_on_ys = Vec::with_capacity(28);
    let mut p4_pre1of64_tot_ys = Vec::with_capacity(28);
    let mut p4_cold1of64_ys = Vec::with_capacity(28);
    let mut p4_p1_ys = Vec::with_capacity(28);
    let mut p4_p16_work_ys = Vec::with_capacity(28);
    let mut p4_p16_wall_ys = Vec::with_capacity(28);
    let mut p4_fake64_ys = Vec::with_capacity(28);

    let mut p4_mofm64_verified_keys = 0usize;
    let mut p4_pre1of64_verified = 0usize;
    let mut p4_cold1of64_verified = 0usize;
    let mut p4_p1_verified = 0usize;
    let mut p4_p16_verified = 0usize;
    let mut p4_fake64_verified = 0usize;

    let mut p4_p16_wall_speedups = Vec::with_capacity(28);
    let mut p4_p16_work_ratios = Vec::with_capacity(28);
    let mut p4_fake64_work_ratios = Vec::with_capacity(28);
    let mut p4_mofm64_per_speedups = Vec::with_capacity(28);
    let mut p4_pre1of64_on_speedups = Vec::with_capacity(28);
    let mut p4_cold1of64_work_ratios = Vec::with_capacity(28);

    let mut p4_mem_mofm64 = 0.0;
    let mut p4_mem_pre1of64 = 0.0;
    let mut p4_mem_cold1of64 = 0.0;
    let mut p4_mem_p1 = 0.0;
    let mut p4_mem_p16 = 0.0;
    let mut p4_mem_fake64 = 0.0;

    let mut p4_mofm64_wins = 0usize;
    let mut p4_pre1of64_on_wins = 0usize;
    let mut p4_p16_work_wins = 0usize;
    let mut p4_p16_wall_wins = 0usize;
    let mut p4_fake64_wins = 0usize;

    let mut p4_curve_rows_json = Vec::with_capacity(28);

    for c in &curves {
        let mut sum_p1 = 0.0;
        let mut sum_p16_w = 0.0;
        let mut sum_p16_wall = 0.0;
        let mut sum_fake = 0.0;
        let mut sum_pre_on = 0.0;
        let mut sum_pre_tot = 0.0;
        let mut sum_cold = 0.0;

        let mut mem_p1_c = 0.0;
        let mut mem_p16_c = 0.0;
        let mut mem_fake_c = 0.0;
        let mut mem_pre_c = 0.0;
        let mut mem_cold_c = 0.0;

        // 1) Genuine 64-of-64 independent targets (1 full batch of 64 keys per curve = 1,792 keys)
        let indep_targets: Vec<Point> = (0..64)
            .map(|_| {
                let kj = p4_t_rng.gen_nonzero(c.n);
                c.scalar_mul(kj, c.g)
            })
            .collect();
        let r_mofm = solve_vw_mofm(c, &indep_targets, 2, p4_w_rng.next_u64());
        if r_mofm.all_verified {
            p4_mofm64_verified_keys += r_mofm.solved_count;
        }
        let mofm_per = (r_mofm.total_steps as f64) / 64.0;
        p4_mem_mofm64 += (r_mofm.peak_bytes as f64) / 28.0;

        // 2..6) 4 seeds/curve (= 112 runs/arm) on identical targets
        for _ in 0..4 {
            let k = p4_t_rng.gen_nonzero(c.n);
            let q = c.scalar_mul(k, c.g);
            let shifts: Vec<u64> = (0..64).map(|_| p4_t_rng.gen_nonzero(c.n)).collect();

            let r_p1 = solve_vw_single_target(c, q, 1, 1, p4_w_rng.next_u64());
            if r_p1.verified && r_p1.k_rec == k {
                p4_p1_verified += 1;
            }
            sum_p1 += r_p1.total_steps as f64;
            mem_p1_c += r_p1.peak_bytes as f64;

            let r_p16 = solve_vw_single_target(c, q, 16, 1, p4_w_rng.next_u64());
            if r_p16.verified && r_p16.k_rec == k {
                p4_p16_verified += 1;
            }
            sum_p16_w += r_p16.total_steps as f64;
            sum_p16_wall += r_p16.wall_depth as f64;
            mem_p16_c += r_p16.peak_bytes as f64;

            let r_fake = solve_vw_fake_rerandomized(c, q, &shifts, 2, false, p4_w_rng.next_u64());
            if r_fake.verified && r_fake.k_rec == k {
                p4_fake64_verified += 1;
            }
            sum_fake += r_fake.total_steps as f64;
            mem_fake_c += r_fake.peak_bytes as f64;

            let r_pre = solve_vw_precomp_1ofm(c, &indep_targets, 2, p4_w_rng.next_u64());
            if r_pre.verified {
                p4_pre1of64_verified += 1;
            }
            sum_pre_on += r_pre.online_steps as f64;
            sum_pre_tot += r_pre.total_steps as f64;
            mem_pre_c += r_pre.peak_bytes as f64;

            let r_cold = solve_vw_cold_1ofm(c, &indep_targets, 2, p4_w_rng.next_u64());
            if r_cold.verified {
                p4_cold1of64_verified += 1;
            }
            sum_cold += r_cold.total_steps as f64;
            mem_cold_c += r_cold.peak_bytes as f64;
        }

        let mp1 = sum_p1 / 4.0;
        let mp16_w = sum_p16_w / 4.0;
        let mp16_wall = sum_p16_wall / 4.0;
        let mfake = sum_fake / 4.0;
        let mpre_on = sum_pre_on / 4.0;
        let mpre_tot = sum_pre_tot / 4.0;
        let mcold = sum_cold / 4.0;

        p4_mem_p1 += (mem_p1_c / 4.0) / 28.0;
        p4_mem_p16 += (mem_p16_c / 4.0) / 28.0;
        p4_mem_fake64 += (mem_fake_c / 4.0) / 28.0;
        p4_mem_pre1of64 += (mem_pre_c / 4.0) / 28.0;
        p4_mem_cold1of64 += (mem_cold_c / 4.0) / 28.0;

        p4_xs.push((c.n as f64).log2());
        p4_mofm64_per_ys.push(mofm_per.log2());
        p4_pre1of64_on_ys.push(mpre_on.log2());
        p4_pre1of64_tot_ys.push(mpre_tot.log2());
        p4_cold1of64_ys.push(mcold.log2());
        p4_p1_ys.push(mp1.log2());
        p4_p16_work_ys.push(mp16_w.log2());
        p4_p16_wall_ys.push(mp16_wall.log2());
        p4_fake64_ys.push(mfake.log2());

        p4_p16_wall_speedups.push(mp1 / mp16_wall);
        p4_p16_work_ratios.push(mp16_w / mp1);
        p4_fake64_work_ratios.push(mfake / mp1);
        p4_mofm64_per_speedups.push(mp1 / mofm_per);
        p4_pre1of64_on_speedups.push(mp1 / mpre_on);
        p4_cold1of64_work_ratios.push(mcold / mp1);

        if mofm_per < mp1 {
            p4_mofm64_wins += 1;
        }
        if mpre_on < mp1 {
            p4_pre1of64_on_wins += 1;
        }
        if mp16_w < mp1 {
            p4_p16_work_wins += 1;
        }
        if mp16_wall < mp1 {
            p4_p16_wall_wins += 1;
        }
        if mfake < mp1 {
            p4_fake64_wins += 1;
        }

        p4_curve_rows_json.push(format!(
            "{{\"curve\":{},\"bits\":{},\"p\":{},\"n\":{},\"mofm64_per_target\":{:.2},\"pre1of64_online\":{:.2},\"pre1of64_total\":{:.2},\"cold1of64_total\":{:.2},\"p1_steps\":{:.2},\"p16_total_steps\":{:.2},\"p16_wall_depth\":{:.2},\"fake64_steps\":{:.2}}}",
            c.index, c.bits, c.p, c.n, mofm_per, mpre_on, mpre_tot, mcold, mp1, mp16_w, mp16_wall, mfake
        ));
    }

    let ols_mofm64 = ols_with_bootstrap(&p4_xs, &p4_mofm64_per_ys, 1000, cfg.bootstrap_ci ^ 11);
    let ols_pre1_on = ols_with_bootstrap(&p4_xs, &p4_pre1of64_on_ys, 1000, cfg.bootstrap_ci ^ 12);
    let ols_pre1_tot = ols_with_bootstrap(&p4_xs, &p4_pre1of64_tot_ys, 1000, cfg.bootstrap_ci ^ 13);
    let ols_cold1 = ols_with_bootstrap(&p4_xs, &p4_cold1of64_ys, 1000, cfg.bootstrap_ci ^ 14);
    let ols_p1 = ols_with_bootstrap(&p4_xs, &p4_p1_ys, 1000, cfg.bootstrap_ci ^ 15);
    let ols_p16_w = ols_with_bootstrap(&p4_xs, &p4_p16_work_ys, 1000, cfg.bootstrap_ci ^ 16);
    let ols_p16_wall = ols_with_bootstrap(&p4_xs, &p4_p16_wall_ys, 1000, cfg.bootstrap_ci ^ 17);
    let ols_fake64 = ols_with_bootstrap(&p4_xs, &p4_fake64_ys, 1000, cfg.bootstrap_ci ^ 18);

    let mean = |v: &[f64]| v.iter().sum::<f64>() / (v.len() as f64);
    let elapsed_s = t_start.elapsed().as_secs_f64();

    let fmt_ols = |f: &OlsFit| {
        format!(
            "{{\"slope\":{:.4},\"intercept\":{:.4},\"r2\":{:.4},\"ci95_lo\":{:.4},\"ci95_hi\":{:.4}}}",
            f.slope, f.intercept, f.r_squared, f.ci95_lo, f.ci95_hi
        )
    };
    let fmt_f64_vec = |v: &[f64]| {
        format!(
            "[{}]",
            v.iter()
                .map(|x| format!("{x:.4}"))
                .collect::<Vec<_>>()
                .join(",")
        )
    };

    format!(
        "{{\n\
  \"study_id\": \"PRIME-PARALLEL-COLLISION-VW-MULTI-TARGET-DP-20261225\",\n\
  \"expspec_id\": \"EXP-PPVW-001\",\n\
  \"wall_s\": {:.4},\n\
  \"corpus_count\": {},\n\
  \"panel1\": {{\n\
    \"curves\": 20,\n\
    \"processors\": [1,2,4,8,16,32],\n\
    \"d1_total_solves\": {},\n\
    \"d1_verified_solves\": {},\n\
    \"d3_total_solves\": {},\n\
    \"d3_verified_solves\": {},\n\
    \"d1_mean_wall_by_p\": {},\n\
    \"d1_mean_work_by_p\": {},\n\
    \"d1_mean_dp_by_p\": {},\n\
    \"d3_mean_wall_by_p\": {},\n\
    \"d3_mean_work_by_p\": {},\n\
    \"d1_p32_wall_speedup\": {:.4},\n\
    \"d1_p32_work_ratio\": {:.4},\n\
    \"d1_wall_ols_in_p\": {},\n\
    \"d1_vw_formula_r2_affine\": {:.4},\n\
    \"d1_vw_formula_r2_direct\": {:.4},\n\
    \"d1_mean_vw_formula_r2\": {:.4},\n\
    \"d1_bits_p_vw_formula_r2\": {:.4},\n\
    \"d1_bits_p_vw_formula_r2_direct\": {:.4},\n\
    \"d3_vw_formula_r2_affine\": {:.4},\n\
    \"d3_vw_formula_r2_direct\": {:.4},\n\
    \"d3_mean_vw_formula_r2\": {:.4},\n\
    \"d3_bits_p_vw_formula_r2\": {:.4},\n\
    \"d1_cells\": [{}]\n\
  }},\n\
  \"panel2\": {{\n\
    \"curves\": 20,\n\
    \"target_counts\": [1,4,16,64],\n\
    \"mofm_total_keys\": {},\n\
    \"mofm_verified_keys\": {},\n\
    \"precomp_1ofm_total\": {},\n\
    \"precomp_1ofm_verified\": {},\n\
    \"cold_1ofm_total\": {},\n\
    \"cold_1ofm_verified\": {},\n\
    \"mofm_norm_total_by_m\": {},\n\
    \"mofm_norm_per_target_by_m\": {},\n\
    \"precomp_1ofm_norm_online_by_m\": {},\n\
    \"precomp_1ofm_norm_total_by_m\": {},\n\
    \"cold_1ofm_norm_total_by_m\": {},\n\
    \"mofm_total_ols_in_m\": {},\n\
    \"mofm_per_target_ols_in_m\": {},\n\
    \"precomp_1ofm_online_ols_in_m\": {},\n\
    \"precomp_1ofm_total_ols_in_m\": {},\n\
    \"cold_1ofm_total_ols_in_m\": {},\n\
    \"mofm_m64_per_target_speedup\": {:.4},\n\
    \"precomp_1ofm_m64_online_speedup\": {:.4},\n\
    \"cold_1ofm_m64_work_ratio\": {:.4}\n\
  }},\n\
  \"panel3a\": {{\n\
    \"curves\": 28,\n\
    \"total_runs\": {},\n\
    \"verified_runs\": {},\n\
    \"sub_sqrt_violations\": {},\n\
    \"cells\": [{}]\n\
  }},\n\
  \"panel3b\": {{\n\
    \"curves\": 28,\n\
    \"fake_m\": 64,\n\
    \"uniform_runs\": {},\n\
    \"uniform_verified\": {},\n\
    \"uniform_total_collisions\": {},\n\
    \"uniform_cross_target_collisions\": {},\n\
    \"uniform_cross_target_k_cancelled\": {},\n\
    \"uniform_same_target_collisions\": {},\n\
    \"uniform_gg_collisions\": {},\n\
    \"uniform_useful_collisions\": {},\n\
    \"uniform_waste_fraction\": {:.6},\n\
    \"uniform_cross_cancel_fraction\": {:.6},\n\
    \"uniform_mean_work_ratio_vs_m1\": {:.4},\n\
    \"uniform_ge_1x_curves\": {},\n\
    \"balanced_runs\": {},\n\
    \"balanced_verified\": {},\n\
    \"balanced_total_collisions\": {},\n\
    \"balanced_cross_target_collisions\": {},\n\
    \"balanced_cross_target_k_cancelled\": {},\n\
    \"balanced_useful_collisions\": {},\n\
    \"balanced_cross_cancel_fraction\": {:.6},\n\
    \"balanced_mean_work_ratio_vs_m1\": {:.4},\n\
    \"balanced_ge_1x_curves\": {}\n\
  }},\n\
  \"panel4\": {{\n\
    \"curves\": 28,\n\
    \"mofm64_verified_keys\": {},\n\
    \"mofm64_total_keys\": 1792,\n\
    \"pre1of64_verified\": {},\n\
    \"cold1of64_verified\": {},\n\
    \"p1_verified\": {},\n\
    \"p16_verified\": {},\n\
    \"fake64_verified\": {},\n\
    \"ols_mofm64_per_target\": {},\n\
    \"ols_pre1of64_online\": {},\n\
    \"ols_pre1of64_total\": {},\n\
    \"ols_cold1of64_total\": {},\n\
    \"ols_p1_total\": {},\n\
    \"ols_p16_total\": {},\n\
    \"ols_p16_wall\": {},\n\
    \"ols_fake64_total\": {},\n\
    \"mean_p16_wall_speedup\": {:.4},\n\
    \"mean_p16_work_ratio\": {:.4},\n\
    \"mean_fake64_work_ratio\": {:.4},\n\
    \"mean_mofm64_per_target_speedup\": {:.4},\n\
    \"mean_pre1of64_online_speedup\": {:.4},\n\
    \"mean_cold1of64_work_ratio\": {:.4},\n\
    \"mean_mem_bytes\": {{\n\
      \"mofm64\": {:.1},\n\
      \"pre1of64\": {:.1},\n\
      \"cold1of64\": {:.1},\n\
      \"p1\": {:.1},\n\
      \"p16\": {:.1},\n\
      \"fake64\": {:.1}\n\
    }},\n\
    \"win_counts_vs_p1_out_of_28\": {{\n\
      \"mofm64_per_target\": {},\n\
      \"pre1of64_online\": {},\n\
      \"p16_wall_depth\": {},\n\
      \"p16_total_work\": {},\n\
      \"fake64_total_work\": {}\n\
    }},\n\
    \"curve_rows\": [{}]\n\
  }}\n\
}}\n",
        elapsed_s,
        curves.len(),
        p1_d1_total,
        p1_d1_verified,
        p1_d3_total,
        p1_d3_verified,
        fmt_f64_vec(&p1_d1_wall_by_p),
        fmt_f64_vec(&p1_d1_work_by_p),
        fmt_f64_vec(&p1_d1_dp_by_p),
        fmt_f64_vec(&p1_d3_wall_by_p),
        fmt_f64_vec(&p1_d3_work_by_p),
        p1_speedup_p32,
        p1_work_ratio_p32,
        fmt_ols(&p1_wall_ols),
        p1_d1_r2_affine,
        p1_d1_r2_direct,
        p1_d1_mean_r2,
        p1_d1_bp_r2,
        p1_d1_bp_r2_direct,
        p1_d3_r2_affine,
        p1_d3_r2_direct,
        p1_d3_mean_r2,
        p1_d3_bp_r2,
        p1_d1_rows_json.join(","),
        p2_mofm_total_keys,
        p2_mofm_verified_keys,
        p2_pre_total,
        p2_pre_verified,
        p2_cold_total,
        p2_cold_verified,
        fmt_f64_vec(&mofm_total_by_m),
        fmt_f64_vec(&mofm_per_target_by_m),
        fmt_f64_vec(&pre1_online_by_m),
        fmt_f64_vec(&pre1_total_by_m),
        fmt_f64_vec(&cold1_total_by_m),
        fmt_ols(&p2_mofm_tot_ols),
        fmt_ols(&p2_mofm_per_ols),
        fmt_ols(&p2_pre1_on_ols),
        fmt_ols(&p2_pre1_tot_ols),
        fmt_ols(&p2_cold1_ols),
        p2_mofm_64_speedup,
        p2_pre1_64_online_speedup,
        p2_cold1_64_ratio,
        p3a_total_runs,
        p3a_verified_runs,
        p3a_sub_sqrt_violations,
        p3a_cells_json.join(","),
        p3b_unif_runs,
        p3b_unif_verified,
        p3b_unif_tot_colls,
        p3b_unif_cross_colls,
        p3b_unif_cross_cancelled,
        p3b_unif_same_colls,
        p3b_unif_gg_colls,
        p3b_unif_useful_colls,
        p3b_unif_waste_frac,
        p3b_unif_cross_cancel_frac,
        p3b_unif_ratio_sum / 28.0,
        p3b_unif_ge_1x_curves,
        p3b_bal_runs,
        p3b_bal_verified,
        p3b_bal_tot_colls,
        p3b_bal_cross_colls,
        p3b_bal_cross_cancelled,
        p3b_bal_useful_colls,
        p3b_bal_cross_cancel_frac,
        p3b_bal_ratio_sum / 28.0,
        p3b_bal_ge_1x_curves,
        p4_mofm64_verified_keys,
        p4_pre1of64_verified,
        p4_cold1of64_verified,
        p4_p1_verified,
        p4_p16_verified,
        p4_fake64_verified,
        fmt_ols(&ols_mofm64),
        fmt_ols(&ols_pre1_on),
        fmt_ols(&ols_pre1_tot),
        fmt_ols(&ols_cold1),
        fmt_ols(&ols_p1),
        fmt_ols(&ols_p16_w),
        fmt_ols(&ols_p16_wall),
        fmt_ols(&ols_fake64),
        mean(&p4_p16_wall_speedups),
        mean(&p4_p16_work_ratios),
        mean(&p4_fake64_work_ratios),
        mean(&p4_mofm64_per_speedups),
        mean(&p4_pre1of64_on_speedups),
        mean(&p4_cold1of64_work_ratios),
        p4_mem_mofm64,
        p4_mem_pre1of64,
        p4_mem_cold1of64,
        p4_mem_p1,
        p4_mem_p16,
        p4_mem_fake64,
        p4_mofm64_wins,
        p4_pre1of64_on_wins,
        p4_p16_wall_wins,
        p4_p16_work_wins,
        p4_fake64_wins,
        p4_curve_rows_json.join(",")
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_corpus_and_group_law() {
        let curves = generate_corpus(&[12, 13, 14], 42);
        assert_eq!(curves.len(), 3);
        for c in &curves {
            assert!(is_prime_u64(c.p));
            assert!(is_prime_u64(c.n));
            assert_ne!(c.n, c.p);
            assert!(c.is_on_curve(c.g));
            assert_eq!(c.scalar_mul(c.n, c.g), Point::Infinity);
            let p1 = c.scalar_mul(17, c.g);
            let p2 = c.scalar_mul(29, c.g);
            assert_eq!(c.add(p1, p2), c.scalar_mul(46, c.g));
            assert_eq!(c.add(p1, c.neg(p1)), Point::Infinity);
        }
    }

    #[test]
    fn test_vw_single_target_parallel_parity() {
        let curves = generate_corpus(&[14], 101);
        let c = &curves[0];
        let k = 1234 % (c.n - 1) + 1;
        let q = c.scalar_mul(k, c.g);
        for &p_cnt in &[1usize, 4, 16] {
            let res = solve_vw_single_target(c, q, p_cnt, 2, 777 + p_cnt as u64);
            assert!(res.verified, "failed for P={p_cnt}");
            assert_eq!(res.k_rec, k);
            assert!(res.total_steps <= (p_cnt as u64) * res.wall_depth);
        }
    }

    #[test]
    fn test_vw_mofm_and_1ofm() {
        let curves = generate_corpus(&[13], 202);
        let c = &curves[0];
        let mut rng = SplitMix64::new(303);
        let targets: Vec<Point> = (0..16)
            .map(|_| c.scalar_mul(rng.gen_nonzero(c.n), c.g))
            .collect();
        let rm = solve_vw_mofm(c, &targets, 2, 404);
        assert!(rm.all_verified);
        assert_eq!(rm.solved_count, 16);

        let rp = solve_vw_precomp_1ofm(c, &targets, 2, 505);
        assert!(rp.verified);

        let rc = solve_vw_cold_1ofm(c, &targets, 2, 606);
        assert!(rc.verified);
    }

    #[test]
    fn test_fake_rerandomized_k_cancellation() {
        let curves = generate_corpus(&[13], 808);
        let c = &curves[0];
        let mut rng = SplitMix64::new(909);
        let k = rng.gen_nonzero(c.n);
        let q = c.scalar_mul(k, c.g);
        let shifts: Vec<u64> = (0..32).map(|_| rng.gen_nonzero(c.n)).collect();
        let rf = solve_vw_fake_rerandomized(c, q, &shifts, 2, true, 1010);
        assert!(rf.verified);
        assert_eq!(rf.k_rec, k);
        assert_eq!(rf.cross_target_k_cancelled, rf.cross_target_collisions);
    }

    #[test]
    fn test_ols_and_bootstrap() {
        let xs = [1.0, 2.0, 3.0, 4.0, 5.0];
        let ys = [2.5, 4.5, 6.5, 8.5, 10.5];
        let fit = ols_with_bootstrap(&xs, &ys, 200, 99);
        assert!((fit.slope - 2.0).abs() < 1e-9);
        assert!((fit.intercept - 0.5).abs() < 1e-9);
        assert!((fit.r_squared - 1.0).abs() < 1e-9);
    }
}
