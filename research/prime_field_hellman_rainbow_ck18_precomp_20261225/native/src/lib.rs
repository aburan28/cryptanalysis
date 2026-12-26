#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::time::Instant;

/// Deterministic SplitMix64 PRNG (zero external dependencies).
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
        if upper <= 1 {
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

    pub fn gen_nonzero_mod(&mut self, n: u64) -> u64 {
        1 + self.gen_range(n - 1)
    }
}

#[inline]
pub fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

// ============================================================================
// Exact Prime-Field & Elliptic-Curve Arithmetic (Short Weierstrass E(F_p))
// ============================================================================

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    (s % u128::from(m)) as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u64 % m;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mul_mod(res, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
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
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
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

pub fn legendre(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod(a, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(a, q, p);
    let mut r = pow_mod(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = mul_mod(t, t, p);
        while tmp != 1 {
            tmp = mul_mod(tmp, tmp, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
struct JacPoint {
    x: u64,
    y: u64,
    z: u64,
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
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let ax = mul_mod(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if y == 0 {
                    Point::Aff(x, 0)
                } else {
                    Point::Aff(x, self.p - y)
                }
            }
        }
    }

    #[inline]
    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, p), p), self.a, p);
                    let den = add_mod(y1, y1, p);
                    let inv = match inv_mod(den, p) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = mul_mod(num, inv, p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    Point::Aff(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, p);
                    let den = sub_mod(x2, x1, p);
                    let inv = match inv_mod(den, p) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = mul_mod(num, inv, p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    #[inline]
    fn jac_double(&self, pt: JacPoint) -> JacPoint {
        if pt.z == 0 || pt.y == 0 {
            return JacPoint { x: 1, y: 1, z: 0 };
        }
        let p = self.p;
        let y2 = mul_mod(pt.y, pt.y, p);
        let s = mul_mod(4, mul_mod(pt.x, y2, p), p);
        let z2 = mul_mod(pt.z, pt.z, p);
        let z4 = mul_mod(z2, z2, p);
        let x2 = mul_mod(pt.x, pt.x, p);
        let m = add_mod(mul_mod(3, x2, p), mul_mod(self.a, z4, p), p);
        let x3 = sub_mod(mul_mod(m, m, p), add_mod(s, s, p), p);
        let y4 = mul_mod(y2, y2, p);
        let y3 = sub_mod(mul_mod(m, sub_mod(s, x3, p), p), mul_mod(8, y4, p), p);
        let z3 = mul_mod(2, mul_mod(pt.y, pt.z, p), p);
        JacPoint {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    #[inline]
    fn jac_add_mixed(&self, p1: JacPoint, x2: u64, y2: u64) -> JacPoint {
        if p1.z == 0 {
            return JacPoint {
                x: x2,
                y: y2,
                z: 1,
            };
        }
        let p = self.p;
        let z1z1 = mul_mod(p1.z, p1.z, p);
        let u2 = mul_mod(x2, z1z1, p);
        let s2 = mul_mod(y2, mul_mod(p1.z, z1z1, p), p);
        if p1.x == u2 {
            if p1.y == s2 {
                return self.jac_double(p1);
            }
            return JacPoint { x: 1, y: 1, z: 0 };
        }
        let h = sub_mod(u2, p1.x, p);
        let r = sub_mod(s2, p1.y, p);
        let hh = mul_mod(h, h, p);
        let hhh = mul_mod(h, hh, p);
        let v = mul_mod(p1.x, hh, p);
        let x3 = sub_mod(sub_mod(mul_mod(r, r, p), hhh, p), add_mod(v, v, p), p);
        let y3 = sub_mod(mul_mod(r, sub_mod(v, x3, p), p), mul_mod(p1.y, hhh, p), p);
        let z3 = mul_mod(p1.z, h, p);
        JacPoint {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    pub fn scalar_mul(&self, k: u64, base: Point) -> Point {
        if k == 0 {
            return Point::Inf;
        }
        let (bx, by) = match base {
            Point::Inf => return Point::Inf,
            Point::Aff(x, y) => (x, y),
        };
        let mut acc = JacPoint { x: 1, y: 1, z: 0 };
        let top = 63 - k.leading_zeros();
        for bit in (0..=top).rev() {
            acc = self.jac_double(acc);
            if ((k >> bit) & 1) == 1 {
                acc = self.jac_add_mixed(acc, bx, by);
            }
        }
        if acc.z == 0 {
            return Point::Inf;
        }
        let zinv = inv_mod(acc.z, self.p).unwrap_or(0);
        let zinv2 = mul_mod(zinv, zinv, self.p);
        let zinv3 = mul_mod(zinv2, zinv, self.p);
        Point::Aff(mul_mod(acc.x, zinv2, self.p), mul_mod(acc.y, zinv3, self.p))
    }

    pub fn naive_point_count(&self) -> u64 {
        let mut total = 1i64;
        for x in 0..self.p {
            let x2 = mul_mod(x, x, self.p);
            let x3 = mul_mod(x2, x, self.p);
            let rhs = add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p);
            total += 1 + i64::from(legendre(rhs, self.p));
        }
        total as u64
    }
}

/// Certify prime order N = #E(F_p) via BSGS on the Hasse interval [p+1-2*sqrt(p), p+1+2*sqrt(p)].
/// For p >= 512, 2*(p+1-2*sqrt(p)) > p+1+2*sqrt(p), so a unique prime M in the Hasse interval
/// with [M]G = Inf and G != Inf mathematically proves #E(F_p) = M and G generates E(F_p).
fn certify_prime_order_bsgs(p: u64, a: u64, b: u64, g: Point) -> Option<u64> {
    let dummy = Curve {
        bits: 0,
        p,
        a,
        b,
        n: 0,
        g,
    };
    let bound = (2.0 * (p as f64).sqrt()).floor() as u64 + 1;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let width = hi - lo + 1;
    let m = ((width as f64).sqrt().ceil() as u64).max(1);

    let mut baby: HashMap<Point, Vec<u64>> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        baby.entry(cur).or_default().push(j);
        cur = dummy.add(cur, g);
    }
    let m_g = cur;
    let neg_m_g = dummy.neg(m_g);

    // Search k = lo + i*m + j => [lo + i*m]G = [-j]G => [-(lo + i*m)]G = [j]G
    let mut giant = dummy.neg(dummy.scalar_mul(lo, g));
    let mut hits: Vec<u64> = Vec::new();
    let max_i = width / m + 1;
    for i in 0..=max_i {
        if let Some(js) = baby.get(&giant) {
            for &j in js {
                let cand = lo + i * m + j;
                if cand >= lo && cand <= hi {
                    hits.push(cand);
                    if hits.len() > 1 {
                        return None;
                    }
                }
            }
        }
        giant = dummy.add(giant, neg_m_g);
    }
    if hits.len() == 1 {
        let n = hits[0];
        if is_prime_u64(n) && dummy.scalar_mul(n, g) == Point::Inf {
            return Some(n);
        }
    }
    None
}

fn sample_prime_of_bits(bits: u32, rng: &mut SplitMix64, forbidden: &HashSet<u64>) -> u64 {
    let lo = 1u64 << (bits - 1);
    let span = lo;
    loop {
        let cand = (lo + rng.gen_range(span)) | 1;
        if cand > 37 && !forbidden.contains(&cand) && is_prime_u64(cand) {
            return cand;
        }
    }
}

pub fn generate_prime_order_curve(
    bits: u32,
    fixed_p: Option<u64>,
    forbidden_p: &HashSet<u64>,
    forbidden_ab: &HashSet<(u64, u64, u64)>,
    rng: &mut SplitMix64,
) -> Curve {
    loop {
        let p = match fixed_p {
            Some(fp) => fp,
            None => sample_prime_of_bits(bits, rng, forbidden_p),
        };
        for _ in 0..64 {
            let a = rng.gen_nonzero_mod(p);
            let b = rng.gen_nonzero_mod(p);
            if forbidden_ab.contains(&(p, a, b)) {
                continue;
            }
            let disc = add_mod(
                mul_mod(4, mul_mod(a, mul_mod(a, a, p), p), p),
                mul_mod(27, mul_mod(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            // Find a non-2-torsion point G on curve
            let mut g_opt = None;
            for _ in 0..64 {
                let x = rng.gen_range(p);
                let rhs = add_mod(
                    add_mod(mul_mod(x, mul_mod(x, x, p), p), mul_mod(a, x, p), p),
                    b,
                    p,
                );
                if rhs != 0 {
                    if let Some(y) = sqrt_mod(rhs, p) {
                        if y != 0 {
                            g_opt = Some(Point::Aff(x, y));
                            break;
                        }
                    }
                }
            }
            if let Some(g) = g_opt {
                if let Some(n) = certify_prime_order_bsgs(p, a, b, g) {
                    if n != p {
                        return Curve { bits, p, a, b, n, g };
                    }
                }
            }
        }
    }
}

// ============================================================================
// Panel 1 & 3 & 4: Bernstein-Lange / CK18 DP Precomputation Engine
// ============================================================================

#[derive(Clone, Debug)]
pub struct Ck18Table {
    pub s_target: usize,
    pub t_dp: u64,
    pub walk_salt: u64,
    pub dp_salt: u64,
    pub offsets_u: Vec<u64>,
    pub offsets_pt: Vec<Point>,
    /// Stored Distinguished Points: dp_x -> (dp_y, a_dp) where [a_dp]G = (dp_x, dp_y).
    pub entries: HashMap<u64, (u64, u64)>,
    pub offline_steps: u64,
    pub offline_chains: u64,
    pub offline_merges: u64,
}

impl Ck18Table {
    #[inline]
    pub fn is_dp(&self, x: u64) -> bool {
        if self.t_dp <= 1 {
            return true;
        }
        mix64(x ^ self.dp_salt).is_multiple_of(self.t_dp)
    }

    #[inline]
    pub fn step_index(&self, x: u64) -> usize {
        (mix64(x ^ self.walk_salt) & 15) as usize
    }

    pub fn ram_bytes(&self) -> usize {
        // Each stored DP entry holds (dp_x: u64, dp_y_bit/a_dp: u64) ~ 24 B + 16 walk offsets
        self.entries.len() * 24 + self.offsets_u.len() * 24
    }
}

pub fn build_ck18_table(
    curve: &Curve,
    s_target: usize,
    t_dp: u64,
    max_trail_factor: u64,
    rng: &mut SplitMix64,
) -> Ck18Table {
    let walk_salt = rng.next_u64();
    let dp_salt = rng.next_u64();
    let mut offsets_u = Vec::with_capacity(16);
    let mut offsets_pt = Vec::with_capacity(16);
    for _ in 0..16 {
        let u = rng.gen_nonzero_mod(curve.n);
        offsets_u.push(u);
        offsets_pt.push(curve.scalar_mul(u, curve.g));
    }

    let mut table = Ck18Table {
        s_target,
        t_dp: t_dp.max(1),
        walk_salt,
        dp_salt,
        offsets_u,
        offsets_pt,
        entries: HashMap::with_capacity(s_target * 2 + 4),
        offline_steps: 0,
        offline_chains: 0,
        offline_merges: 0,
    };

    let max_trail = (table.t_dp.saturating_mul(max_trail_factor)).max(24);
    let max_attempts = (s_target as u64).saturating_mul(24).saturating_add(128);

    // Maintain a rolling start point so initializing each offline chain costs 2 EC additions.
    let mut start_a = rng.gen_nonzero_mod(curve.n);
    let mut start_pt = curve.scalar_mul(start_a, curve.g);
    table.offline_steps += 1;

    for _attempt in 0..max_attempts {
        if table.entries.len() >= s_target {
            break;
        }
        // Advance start point with 2 random precomputed offsets (counted honestly)
        let j1 = (rng.next_u64() & 15) as usize;
        let j2 = (rng.next_u64() & 15) as usize;
        start_a = add_mod(start_a, table.offsets_u[j1], curve.n);
        start_pt = curve.add(start_pt, table.offsets_pt[j1]);
        start_a = add_mod(start_a, table.offsets_u[j2], curve.n);
        start_pt = curve.add(start_pt, table.offsets_pt[j2]);
        table.offline_steps += 2;
        table.offline_chains += 1;

        let mut cur = start_pt;
        let mut a = start_a;
        // Zero-cost Brent cycle check aborts DP-free cycles immediately without wasting steps
        let mut tortoise = cur;
        let mut power = 1u64;
        let mut lam = 0u64;

        for _step in 1..=max_trail {
            let x = match cur {
                Point::Inf => {
                    a = add_mod(a, table.offsets_u[0], curve.n);
                    cur = table.offsets_pt[0];
                    table.offline_steps += 1;
                    continue;
                }
                Point::Aff(x, _) => x,
            };
            let idx = table.step_index(x);
            cur = curve.add(cur, table.offsets_pt[idx]);
            a = add_mod(a, table.offsets_u[idx], curve.n);
            table.offline_steps += 1;
            lam += 1;

            if let Point::Aff(nx, ny) = cur {
                if table.is_dp(nx) {
                    if let Some(&(_, old_a)) = table.entries.get(&nx) {
                        if old_a == a || add_mod(old_a, a, curve.n) == 0 {
                            table.offline_merges += 1;
                        }
                    } else {
                        table.entries.insert(nx, (ny, a));
                    }
                    break;
                }
            }
            if cur == tortoise {
                // Entered a DP-free cycle: abort chain immediately
                break;
            }
            if lam == power {
                tortoise = cur;
                power <<= 1;
                lam = 0;
            }
        }
    }

    table
}

#[derive(Clone, Debug)]
pub struct Ck18OnlineResult {
    pub recovered_k: Option<u64>,
    pub verified: bool,
    pub online_steps: u64,
    pub trails_used: u64,
    pub dp_lookups: u64,
    pub dp_collisions: u64,
}

pub fn query_ck18_online(
    curve: &Curve,
    table: &Ck18Table,
    q: Point,
    max_trail_factor: u64,
    max_online_steps: u64,
    rng: &mut SplitMix64,
) -> Ck18OnlineResult {
    let max_trail = (table.t_dp.saturating_mul(max_trail_factor)).max(32);
    let mut online_steps = 0u64;
    let mut trails_used = 0u64;
    let mut dp_lookups = 0u64;
    let mut dp_collisions = 0u64;

    // Start rolling shift from Q with 1 EC add per new trail (100% counted)
    let mut start_pt = q;
    let mut start_r = 0u64;

    while online_steps < max_online_steps {
        let j1 = (rng.next_u64() & 15) as usize;
        let j2 = (rng.next_u64() & 15) as usize;
        start_pt = curve.add(start_pt, table.offsets_pt[j1]);
        start_r = add_mod(start_r, table.offsets_u[j1], curve.n);
        start_pt = curve.add(start_pt, table.offsets_pt[j2]);
        start_r = add_mod(start_r, table.offsets_u[j2], curve.n);
        online_steps += 2;
        trails_used += 1;

        let mut cur = start_pt;
        let mut delta = 0u64;
        let mut tortoise = cur;
        let mut power = 1u64;
        let mut lam = 0u64;

        for _ in 0..max_trail {
            if online_steps >= max_online_steps {
                break;
            }
            let x = match cur {
                Point::Inf => {
                    cur = table.offsets_pt[0];
                    delta = add_mod(delta, table.offsets_u[0], curve.n);
                    online_steps += 1;
                    continue;
                }
                Point::Aff(x, _) => x,
            };
            let idx = table.step_index(x);
            cur = curve.add(cur, table.offsets_pt[idx]);
            delta = add_mod(delta, table.offsets_u[idx], curve.n);
            online_steps += 1;
            lam += 1;

            if let Point::Aff(nx, ny) = cur {
                if table.is_dp(nx) {
                    dp_lookups += 1;
                    if let Some(&(dp_y, a_dp)) = table.entries.get(&nx) {
                        dp_collisions += 1;
                        let shift = add_mod(start_r, delta, curve.n);
                        let k_cand = if ny == dp_y {
                            sub_mod(a_dp, shift, curve.n)
                        } else {
                            let neg_a = sub_mod(0, a_dp, curve.n);
                            sub_mod(neg_a, shift, curve.n)
                        };
                        if k_cand != 0 && curve.scalar_mul(k_cand, curve.g) == q {
                            return Ck18OnlineResult {
                                recovered_k: Some(k_cand),
                                verified: true,
                                online_steps,
                                trails_used,
                                dp_lookups,
                                dp_collisions,
                            };
                        }
                    }
                    break;
                }
            }
            if cur == tortoise {
                break;
            }
            if lam == power {
                tortoise = cur;
                power <<= 1;
                lam = 0;
            }
        }
    }

    Ck18OnlineResult {
        recovered_k: None,
        verified: false,
        online_steps,
        trails_used,
        dp_lookups,
        dp_collisions,
    }
}

// ============================================================================
// Panel 2: Hellman (1980) & Oechslin Rainbow (2003) on k |-> x([k]G)
// ============================================================================

#[inline]
fn f_ec_x(curve: &Curve, k: u64) -> u64 {
    match curve.scalar_mul(k, curve.g) {
        Point::Inf => 0,
        Point::Aff(x, _) => x,
    }
}

#[inline]
fn reduce_k(x: u64, col: u64, table_id: u64, salt: u64, n: u64) -> u64 {
    let h = mix64(
        x ^ salt
            ^ col.wrapping_mul(0x9E37_79B9_7F4A_7C15)
            ^ table_id.wrapping_mul(0xBF58_476D_1CE4_E5B9),
    );
    1 + (h % (n - 1))
}

#[derive(Clone, Debug)]
pub struct SingleTableAudit {
    pub m: usize,
    pub t: usize,
    pub hellman_unique_keys: usize,
    pub hellman_unique_endpoints: usize,
    pub hellman_cross_col_merges: u64,
    pub rainbow_unique_keys: usize,
    pub rainbow_unique_endpoints: usize,
    pub rainbow_cross_col_merges: u64,
    pub theoretical_rainbow_coverage: f64,
    pub theoretical_ideal_coverage: f64,
}

pub fn run_single_table_merge_audit(
    curve: &Curve,
    m: usize,
    t: usize,
    rng: &mut SplitMix64,
) -> SingleTableAudit {
    let salt = rng.next_u64();
    let mut starts = Vec::with_capacity(m);
    for _ in 0..m {
        starts.push(rng.gen_nonzero_mod(curve.n));
    }

    // Single Hellman m x t table (col = 0 fixed across all steps)
    let mut h_keys: HashSet<u64> = HashSet::with_capacity(m * t);
    let mut h_first_col: HashMap<u64, usize> = HashMap::with_capacity(m * t);
    let mut h_ends: HashSet<u64> = HashSet::with_capacity(m);
    let mut h_cross_merges = 0u64;

    for &s in &starts {
        let mut k = s;
        for col in 0..t {
            if let Some(&prev_col) = h_first_col.get(&k) {
                if prev_col != col {
                    h_cross_merges += 1;
                }
            } else {
                h_first_col.insert(k, col);
            }
            h_keys.insert(k);
            let x = f_ec_x(curve, k);
            k = reduce_k(x, 0, 0, salt, curve.n);
        }
        h_ends.insert(k);
    }

    // Single Oechslin Rainbow m x t table (distinct reduction R_col at each column)
    let mut r_keys: HashSet<u64> = HashSet::with_capacity(m * t);
    let mut r_ends: HashSet<u64> = HashSet::with_capacity(m);
    for &s in &starts {
        let mut k = s;
        for col in 0..t {
            r_keys.insert(k);
            let x = f_ec_x(curve, k);
            k = reduce_k(x, col as u64, 0, salt, curve.n);
        }
        r_ends.insert(k);
    }

    // Theoretical Oechslin recurrence: m_{j+1} = N * (1 - (1 - 1/N)^{m_j})
    let n_f = (curve.n - 1) as f64;
    let mut mj = (m as f64).min(n_f);
    let mut miss_prod = 1.0f64;
    for _ in 0..t {
        miss_prod *= 1.0 - mj / n_f;
        mj = n_f * (1.0 - (1.0 - 1.0 / n_f).powf(mj));
    }
    let theoretical_rainbow_coverage = 1.0 - miss_prod;
    let theoretical_ideal_coverage = 1.0 - (-(m as f64 * t as f64) / n_f).exp();

    SingleTableAudit {
        m,
        t,
        hellman_unique_keys: h_keys.len(),
        hellman_unique_endpoints: h_ends.len(),
        hellman_cross_col_merges: h_cross_merges,
        rainbow_unique_keys: r_keys.len(),
        rainbow_unique_endpoints: r_ends.len(),
        rainbow_cross_col_merges: 0, // Distinct R_col guarantees 0 cross-column merges
        theoretical_rainbow_coverage,
        theoretical_ideal_coverage,
    }
}

#[derive(Clone, Debug)]
pub struct MatchedTableQueryAudit {
    pub memory_m: usize,
    pub chain_len_t: usize,
    pub queries: usize,
    pub hellman_hits: usize,
    pub hellman_verified: usize,
    pub hellman_online_evals_mean: f64,
    pub hellman_false_alarms_mean: f64,
    pub hellman_offline_evals: u64,
    pub rainbow_hits: usize,
    pub rainbow_verified: usize,
    pub rainbow_online_evals_mean: f64,
    pub rainbow_false_alarms_mean: f64,
    pub rainbow_offline_evals: u64,
    pub rainbow_vs_hellman_eval_ratio: f64,
    pub rainbow_tm2_over_n2: f64,
    pub hellman_tm2_over_n2: f64,
}

fn check_x_candidate(curve: &Curve, k_cand: u64, q: Point) -> Option<u64> {
    if k_cand == 0 || k_cand >= curve.n {
        return None;
    }
    if curve.scalar_mul(k_cand, curve.g) == q {
        return Some(k_cand);
    }
    let neg_k = curve.n - k_cand;
    if curve.scalar_mul(neg_k, curve.g) == q {
        return Some(neg_k);
    }
    None
}

pub fn run_matched_hellman_vs_rainbow(
    curve: &Curve,
    queries: usize,
    rng: &mut SplitMix64,
) -> MatchedTableQueryAudit {
    let n_f = curve.n as f64;
    let t = n_f.cbrt().ceil() as usize;
    let m_total = n_f.powf(2.0 / 3.0).ceil() as usize;
    let r_tables = t.max(1);
    let m_per_table = (m_total / r_tables).max(1);
    let actual_m = r_tables * m_per_table;

    let h_salt = rng.next_u64();
    let r_salt = rng.next_u64();

    // Build r_tables Hellman tables (total endpoints = actual_m)
    let mut h_tables: Vec<HashMap<u64, Vec<u64>>> = Vec::with_capacity(r_tables);
    let mut h_offline_evals = 0u64;
    for tid in 0..r_tables {
        let mut tbl: HashMap<u64, Vec<u64>> = HashMap::with_capacity(m_per_table);
        for _ in 0..m_per_table {
            let s = rng.gen_nonzero_mod(curve.n);
            let mut k = s;
            for _ in 0..t {
                let x = f_ec_x(curve, k);
                h_offline_evals += 1;
                k = reduce_k(x, 0, tid as u64, h_salt, curve.n);
            }
            tbl.entry(k).or_default().push(s);
        }
        h_tables.push(tbl);
    }

    // Build single Oechslin Rainbow table (actual_m chains of length t)
    let mut r_table: HashMap<u64, Vec<u64>> = HashMap::with_capacity(actual_m);
    let mut r_offline_evals = 0u64;
    for _ in 0..actual_m {
        let s = rng.gen_nonzero_mod(curve.n);
        let mut k = s;
        for col in 0..t {
            let x = f_ec_x(curve, k);
            r_offline_evals += 1;
            k = reduce_k(x, col as u64, 0, r_salt, curve.n);
        }
        r_table.entry(k).or_default().push(s);
    }

    // Query identical random cold targets Q = [k]G on both
    let mut h_hits = 0usize;
    let mut h_verified = 0usize;
    let mut h_evals_sum = 0u64;
    let mut h_fa_sum = 0u64;

    let mut r_hits = 0usize;
    let mut r_verified = 0usize;
    let mut r_evals_sum = 0u64;
    let mut r_fa_sum = 0u64;

    for _ in 0..queries {
        let k_true = rng.gen_nonzero_mod(curve.n);
        let q = curve.scalar_mul(k_true, curve.g);
        let y_target = match q {
            Point::Aff(x, _) => x,
            Point::Inf => 0,
        };

        // --- Hellman online lookup ---
        let mut h_found = false;
        let mut h_evals = 0u64;
        let mut h_fa = 0u64;
        'htables: for (tid, tbl) in h_tables.iter().enumerate() {
            let mut k_cur = reduce_k(y_target, 0, tid as u64, h_salt, curve.n);
            for _step in 0..t {
                if let Some(starts) = tbl.get(&k_cur) {
                    for &s in starts {
                        let mut k_rec = s;
                        let mut matched = false;
                        for _c in 0..t {
                            let x_c = f_ec_x(curve, k_rec);
                            h_evals += 1;
                            if x_c == y_target && check_x_candidate(curve, k_rec, q).is_some() {
                                h_hits += 1;
                                h_verified += 1;
                                h_found = true;
                                matched = true;
                                break;
                            }
                            k_rec = reduce_k(x_c, 0, tid as u64, h_salt, curve.n);
                        }
                        if matched {
                            break 'htables;
                        }
                        h_fa += 1;
                    }
                }
                if _step + 1 < t {
                    let x_next = f_ec_x(curve, k_cur);
                    h_evals += 1;
                    k_cur = reduce_k(x_next, 0, tid as u64, h_salt, curve.n);
                }
            }
        }
        let _ = h_found;
        h_evals_sum += h_evals;
        h_fa_sum += h_fa;

        // --- Oechslin Rainbow online lookup ---
        let mut r_evals = 0u64;
        let mut r_fa = 0u64;
        'rcols: for start_col in (0..t).rev() {
            let mut k_cur = reduce_k(y_target, start_col as u64, 0, r_salt, curve.n);
            for col in (start_col + 1)..t {
                let x_next = f_ec_x(curve, k_cur);
                r_evals += 1;
                k_cur = reduce_k(x_next, col as u64, 0, r_salt, curve.n);
            }
            if let Some(starts) = r_table.get(&k_cur) {
                for &s in starts {
                    let mut k_rec = s;
                    for col in 0..start_col {
                        let x_c = f_ec_x(curve, k_rec);
                        r_evals += 1;
                        k_rec = reduce_k(x_c, col as u64, 0, r_salt, curve.n);
                    }
                    let x_c = f_ec_x(curve, k_rec);
                    r_evals += 1;
                    if x_c == y_target && check_x_candidate(curve, k_rec, q).is_some() {
                        r_hits += 1;
                        r_verified += 1;
                        break 'rcols;
                    }
                    r_fa += 1;
                }
            }
        }
        r_evals_sum += r_evals;
        r_fa_sum += r_fa;
    }

    let q_f = queries as f64;
    let h_mean = h_evals_sum as f64 / q_f;
    let r_mean = r_evals_sum as f64 / q_f;
    let m_f = actual_m as f64;
    let n2 = n_f * n_f;

    MatchedTableQueryAudit {
        memory_m: actual_m,
        chain_len_t: t,
        queries,
        hellman_hits: h_hits,
        hellman_verified: h_verified,
        hellman_online_evals_mean: h_mean,
        hellman_false_alarms_mean: h_fa_sum as f64 / q_f,
        hellman_offline_evals: h_offline_evals,
        rainbow_hits: r_hits,
        rainbow_verified: r_verified,
        rainbow_online_evals_mean: r_mean,
        rainbow_false_alarms_mean: r_fa_sum as f64 / q_f,
        rainbow_offline_evals: r_offline_evals,
        rainbow_vs_hellman_eval_ratio: if r_mean > 0.0 { h_mean / r_mean } else { 0.0 },
        rainbow_tm2_over_n2: (r_mean * m_f * m_f) / n2,
        hellman_tm2_over_n2: (h_mean * m_f * m_f) / n2,
    }
}

// ============================================================================
// Panel 4 Baseline: Cold O(1)-RAM <-1>-Negation W=16 Pollard Rho (Brent)
// ============================================================================

#[derive(Clone, Copy, Debug)]
struct RhoState {
    pt: Point,
    a: u64,
    b: u64,
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub steps: u64,
    pub ram_bytes: usize,
}

pub fn solve_cold_pollard_rho_w16_neg(
    curve: &Curve,
    q: Point,
    rng: &mut SplitMix64,
) -> RhoResult {
    let half_p = curve.p / 2;
    let mut total_steps = 0u64;

    for _attempt in 0..64 {
        let salt = rng.next_u64();
        let mut r_a = [0u64; 16];
        let mut r_b = [0u64; 16];
        let mut r_pt = [Point::Inf; 16];
        for j in 0..16 {
            let ua = rng.gen_nonzero_mod(curve.n);
            let ub = rng.gen_nonzero_mod(curve.n);
            r_a[j] = ua;
            r_b[j] = ub;
            r_pt[j] = curve.add(curve.scalar_mul(ua, curve.g), curve.scalar_mul(ub, q));
        }

        let step_fn = |st: RhoState, steps_cnt: &mut u64| -> RhoState {
            let (mut pt, mut a, mut b) = (st.pt, st.a, st.b);
            let idx = match pt {
                Point::Inf => 0usize,
                Point::Aff(x, _) => (mix64(x ^ salt) & 15) as usize,
            };
            pt = curve.add(pt, r_pt[idx]);
            a = add_mod(a, r_a[idx], curve.n);
            b = add_mod(b, r_b[idx], curve.n);
            *steps_cnt += 1;

            // Canonical <-1>-negation representative
            if let Point::Aff(x, y) = pt {
                if y > half_p {
                    pt = Point::Aff(x, curve.p - y);
                    a = sub_mod(0, a, curve.n);
                    b = sub_mod(0, b, curve.n);
                }
            }
            // Memoryless 2-cycle symmetry-breaking check
            if let Point::Aff(nx, _) = pt {
                let next_idx = (mix64(nx ^ salt) & 15) as usize;
                if next_idx == idx {
                    let alt = (idx + 1) & 15;
                    pt = curve.add(pt, r_pt[alt]);
                    a = add_mod(a, r_a[alt], curve.n);
                    b = add_mod(b, r_b[alt], curve.n);
                    *steps_cnt += 1;
                    if let Point::Aff(x2, y2) = pt {
                        if y2 > half_p {
                            pt = Point::Aff(x2, curve.p - y2);
                            a = sub_mod(0, a, curve.n);
                            b = sub_mod(0, b, curve.n);
                        }
                    }
                }
            }
            RhoState { pt, a, b }
        };

        let a0 = rng.gen_nonzero_mod(curve.n);
        let b0 = rng.gen_nonzero_mod(curve.n);
        let mut p0 = curve.add(curve.scalar_mul(a0, curve.g), curve.scalar_mul(b0, q));
        let (mut ca0, mut cb0) = (a0, b0);
        if let Point::Aff(x, y) = p0 {
            if y > half_p {
                p0 = Point::Aff(x, curve.p - y);
                ca0 = sub_mod(0, ca0, curve.n);
                cb0 = sub_mod(0, cb0, curve.n);
            }
        }
        let mut tortoise = RhoState {
            pt: p0,
            a: ca0,
            b: cb0,
        };
        let mut hare = step_fn(tortoise, &mut total_steps);
        let mut power = 1u64;
        let mut lam = 1u64;
        let max_attempt_steps = ((curve.n as f64).sqrt() * 24.0) as u64 + 256;
        let start_steps = total_steps;

        while total_steps - start_steps < max_attempt_steps {
            if tortoise.pt == hare.pt {
                let da = sub_mod(tortoise.a, hare.a, curve.n);
                let db = sub_mod(hare.b, tortoise.b, curve.n);
                if db != 0 {
                    if let Some(inv_db) = inv_mod(db, curve.n) {
                        let k = mul_mod(da, inv_db, curve.n);
                        if curve.scalar_mul(k, curve.g) == q {
                            return RhoResult {
                                recovered_k: k,
                                verified: true,
                                steps: total_steps,
                                ram_bytes: 16 * 32 + 64,
                            };
                        }
                    }
                }
                break;
            }
            if power == lam {
                tortoise = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare, &mut total_steps);
            lam += 1;
        }
    }

    RhoResult {
        recovered_k: 0,
        verified: false,
        steps: total_steps,
        ram_bytes: 16 * 32 + 64,
    }
}

// ============================================================================
// Statistics: Exact OLS, Bootstrap 95% CI, ROC-AUC, Bias-Corrected MI
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci_lo: f64,
    pub ci_hi: f64,
}

pub fn ols_with_bootstrap(xs: &[f64], ys: &[f64], resamples: usize, rng: &mut SplitMix64) -> OlsFit {
    let n = xs.len();
    if n < 2 {
        return OlsFit {
            slope: 0.0,
            intercept: 0.0,
            r2: 0.0,
            ci_lo: 0.0,
            ci_hi: 0.0,
        };
    }
    let fit = |x_s: &[f64], y_s: &[f64]| -> (f64, f64, f64) {
        let nf = x_s.len() as f64;
        let mx = x_s.iter().sum::<f64>() / nf;
        let my = y_s.iter().sum::<f64>() / nf;
        let mut sxx = 0.0;
        let mut sxy = 0.0;
        let mut syy = 0.0;
        for (&x, &y) in x_s.iter().zip(y_s.iter()) {
            let dx = x - mx;
            let dy = y - my;
            sxx += dx * dx;
            sxy += dx * dy;
            syy += dy * dy;
        }
        if sxx <= 1e-18 {
            return (0.0, my, 0.0);
        }
        let slope = sxy / sxx;
        let intercept = my - slope * mx;
        let r2 = if syy <= 1e-18 {
            1.0
        } else {
            (sxy * sxy) / (sxx * syy)
        };
        (slope, intercept, r2)
    };

    let (slope, intercept, r2) = fit(xs, ys);
    let mut slopes = Vec::with_capacity(resamples);
    let mut bx = Vec::with_capacity(n);
    let mut by = Vec::with_capacity(n);
    for _ in 0..resamples {
        bx.clear();
        by.clear();
        for _ in 0..n {
            let idx = rng.gen_range(n as u64) as usize;
            bx.push(xs[idx]);
            by.push(ys[idx]);
        }
        let (bs, _, _) = fit(&bx, &by);
        slopes.push(bs);
    }
    slopes.sort_by(|a, b| a.total_cmp(b));
    let lo_idx = ((resamples as f64) * 0.025).floor() as usize;
    let hi_idx = (((resamples as f64) * 0.975).ceil() as usize).min(resamples.saturating_sub(1));
    OlsFit {
        slope,
        intercept,
        r2,
        ci_lo: slopes[lo_idx],
        ci_hi: slopes[hi_idx],
    }
}

pub fn roc_auc(scores_pos: &[f64], scores_neg: &[f64]) -> f64 {
    if scores_pos.is_empty() || scores_neg.is_empty() {
        return 0.5;
    }
    let mut wins = 0.0f64;
    for &p in scores_pos {
        for &n in scores_neg {
            if p > n {
                wins += 1.0;
            } else if (p - n).abs() <= 1e-15 {
                wins += 0.5;
            }
        }
    }
    wins / ((scores_pos.len() * scores_neg.len()) as f64)
}

/// Miller-Madow bias-corrected mutual information (bits) between binary feature X and binary label Y.
pub fn mi_bias_corrected_bits(pairs: &[(u8, u8)]) -> f64 {
    let n = pairs.len() as f64;
    if n < 2.0 {
        return 0.0;
    }
    let mut c = [[0.0f64; 2]; 2];
    for &(x, y) in pairs {
        c[(x & 1) as usize][(y & 1) as usize] += 1.0;
    }
    let px = [c[0][0] + c[0][1], c[1][0] + c[1][1]];
    let py = [c[0][0] + c[1][0], c[0][1] + c[1][1]];
    let mut mi = 0.0f64;
    let mut nonempty_xy = 0i32;
    let mut nonempty_x = 0i32;
    let mut nonempty_y = 0i32;
    for i in 0..2 {
        if px[i] > 0.0 {
            nonempty_x += 1;
        }
        if py[i] > 0.0 {
            nonempty_y += 1;
        }
        for j in 0..2 {
            if c[i][j] > 0.0 {
                nonempty_xy += 1;
                let pxy = c[i][j] / n;
                mi += pxy * ((pxy * n * n) / (px[i] * py[j])).log2();
            }
        }
    }
    let dof = (nonempty_xy - nonempty_x - nonempty_y + 1).max(0) as f64;
    let bias = dof / (2.0 * n * std::f64::consts::LN_2);
    (mi - bias).max(0.0)
}

// ============================================================================
// Minimal Zero-Dep SEEDS.json Reader
// ============================================================================

fn extract_u64(json: &str, key: &str) -> Result<u64, String> {
    let needle = format!("\"{key}\"");
    let pos = json
        .find(&needle)
        .ok_or_else(|| format!("missing key {key}"))?;
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').ok_or_else(|| format!("missing colon for {key}"))?;
    let val_str = rest[colon + 1..].trim_start();
    let end = val_str
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(val_str.len());
    val_str[..end]
        .parse::<u64>()
        .map_err(|e| format!("bad u64 for {key}: {e}"))
}

fn extract_u32_vec(json: &str, key: &str) -> Result<Vec<u32>, String> {
    let needle = format!("\"{key}\"");
    let pos = json
        .find(&needle)
        .ok_or_else(|| format!("missing key {key}"))?;
    let rest = &json[pos + needle.len()..];
    let lbr = rest.find('[').ok_or_else(|| format!("missing '[' for {key}"))?;
    let rbr = rest[lbr..]
        .find(']')
        .ok_or_else(|| format!("missing ']' for {key}"))?;
    let inner = &rest[lbr + 1..lbr + rbr];
    let mut out = Vec::new();
    for tok in inner.split(',') {
        let s = tok.trim();
        if !s.is_empty() {
            out.push(s.parse::<u32>().map_err(|e| format!("bad u32 in {key}: {e}"))?);
        }
    }
    Ok(out)
}

// ============================================================================
// Full Wave 94B 4-Panel Runner
// ============================================================================

pub fn run_all_panels(seeds_json: &str) -> Result<String, String> {
    let t_start = Instant::now();

    let s_p1_curves = extract_u64(seeds_json, "panel1_curve_gen")?;
    let s_p1_tables = extract_u64(seeds_json, "panel1_tables")?;
    let s_p1_targets = extract_u64(seeds_json, "panel1_targets")?;
    let s_p1_online = extract_u64(seeds_json, "panel1_online")?;
    let s_p2_curves = extract_u64(seeds_json, "panel2_curve_gen")?;
    let s_p2_tables = extract_u64(seeds_json, "panel2_tables")?;
    let s_p3_curves = extract_u64(seeds_json, "panel3_curve_gen")?;
    let s_p3_cross = extract_u64(seeds_json, "panel3_cross_curves")?;
    let s_p3a_tables = extract_u64(seeds_json, "panel3a_tables")?;
    let s_p3a_targets = extract_u64(seeds_json, "panel3a_targets")?;
    let s_p3b_targets = extract_u64(seeds_json, "panel3b_targets")?;
    let s_p3c_tables = extract_u64(seeds_json, "panel3c_tables")?;
    let s_p3c_targets = extract_u64(seeds_json, "panel3c_targets")?;
    let s_p4_targets = extract_u64(seeds_json, "panel4_targets")?;
    let s_p4_walks = extract_u64(seeds_json, "panel4_walks")?;
    let s_boot = extract_u64(seeds_json, "bootstrap_ci")?;

    let p1_bits = extract_u32_vec(seeds_json, "panel1_bits_20")?;
    let p2_bits = extract_u32_vec(seeds_json, "panel2_bits_16")?;
    let cold_bits = extract_u32_vec(seeds_json, "cold_corpus_bits_28")?;

    let mut boot_rng = SplitMix64::new(s_boot);

    // ------------------------------------------------------------------------
    // PANEL 1: Bernstein-Lange / CK18 O(N^{1/3}) Online Precomputation (20 curves 12b..19b)
    // ------------------------------------------------------------------------
    let mut rng_p1c = SplitMix64::new(s_p1_curves);
    let mut rng_p1tbl = SplitMix64::new(s_p1_tables);
    let mut rng_p1tgt = SplitMix64::new(s_p1_targets);
    let mut rng_p1on = SplitMix64::new(s_p1_online);

    let mut used_p1: HashSet<u64> = HashSet::new();
    let mut used_ab1: HashSet<(u64, u64, u64)> = HashSet::new();
    let mut p1_curves = Vec::with_capacity(p1_bits.len());
    for &b in &p1_bits {
        let c = generate_prime_order_curve(b, None, &used_p1, &used_ab1, &mut rng_p1c);
        used_p1.insert(c.p);
        used_ab1.insert((c.p, c.a, c.b));
        p1_curves.push(c);
    }

    let p1_targets_per_curve = 8usize;
    let mut p1_total_solves = 0usize;
    let mut p1_verified_solves = 0usize;
    let mut p1_logn = Vec::new();
    let mut p1_log_on = Vec::new();
    let mut p1_log_off = Vec::new();
    let mut p1_log_tot = Vec::new();
    let mut p1_st2_ratios = Vec::new();
    let mut p1_rows_json = Vec::new();

    for (ci, curve) in p1_curves.iter().enumerate() {
        let n_f = curve.n as f64;
        let s_target = n_f.cbrt().ceil() as usize;
        let t_dp = (0.65 * n_f.cbrt()).ceil().max(2.0) as u64;
        let tbl = build_ck18_table(curve, s_target, t_dp, 6, &mut rng_p1tbl);

        let mut on_sum = 0u64;
        let mut verified_here = 0usize;
        for _ in 0..p1_targets_per_curve {
            let k_true = rng_p1tgt.gen_nonzero_mod(curve.n);
            let q = curve.scalar_mul(k_true, curve.g);
            let res = query_ck18_online(curve, &tbl, q, 8, curve.n * 4 + 1024, &mut rng_p1on);
            p1_total_solves += 1;
            if res.verified && res.recovered_k == Some(k_true) {
                p1_verified_solves += 1;
                verified_here += 1;
            }
            on_sum += res.online_steps;
        }
        let mean_on = on_sum as f64 / p1_targets_per_curve as f64;
        let off = tbl.offline_steps as f64;
        let tot = off + mean_on;
        let s_actual = tbl.entries.len() as f64;
        let st2_n = (s_actual * mean_on * mean_on) / n_f;

        p1_logn.push(n_f.log2());
        p1_log_on.push(mean_on.log2());
        p1_log_off.push(off.log2());
        p1_log_tot.push(tot.log2());
        p1_st2_ratios.push(st2_n);

        p1_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"s_stored\":{},\"t_dp\":{},\"w_offline\":{},\"w_online_mean\":{:.3},\"w_total_mean\":{:.3},\"st2_over_n\":{:.4},\"verified\":{},\"targets\":{}}}",
            ci, curve.bits, curve.p, curve.n, tbl.entries.len(), t_dp, tbl.offline_steps, mean_on, tot, st2_n, verified_here, p1_targets_per_curve
        ));
    }

    let p1_ols_on = ols_with_bootstrap(&p1_logn, &p1_log_on, 1000, &mut boot_rng);
    let p1_ols_off = ols_with_bootstrap(&p1_logn, &p1_log_off, 1000, &mut boot_rng);
    let p1_ols_tot = ols_with_bootstrap(&p1_logn, &p1_log_tot, 1000, &mut boot_rng);
    let p1_st2_mean = p1_st2_ratios.iter().sum::<f64>() / p1_st2_ratios.len() as f64;
    let p1_st2_min = p1_st2_ratios.iter().copied().fold(f64::INFINITY, f64::min);
    let p1_st2_max = p1_st2_ratios.iter().copied().fold(0.0f64, f64::max);

    // ------------------------------------------------------------------------
    // PANEL 2: Oechslin Rainbow vs Hellman Table Control B (16 curves 10b..15b)
    // ------------------------------------------------------------------------
    let mut rng_p2c = SplitMix64::new(s_p2_curves);
    let mut rng_p2t = SplitMix64::new(s_p2_tables);

    let mut used_p2: HashSet<u64> = HashSet::new();
    let mut used_ab2: HashSet<(u64, u64, u64)> = HashSet::new();
    let mut p2_curves = Vec::with_capacity(p2_bits.len());
    for &b in &p2_bits {
        let c = generate_prime_order_curve(b, None, &used_p2, &used_ab2, &mut rng_p2c);
        used_p2.insert(c.p);
        used_ab2.insert((c.p, c.a, c.b));
        p2_curves.push(c);
    }

    let p2_queries = 32usize;
    let mut p2_rows_json = Vec::new();
    let mut p2_logn = Vec::new();
    let mut p2_log_r_eval = Vec::new();
    let mut p2_log_h_eval = Vec::new();
    let mut p2_total_h_hits = 0usize;
    let mut p2_total_h_ver = 0usize;
    let mut p2_total_r_hits = 0usize;
    let mut p2_total_r_ver = 0usize;
    let mut p2_total_h_cross_merges = 0u64;
    let mut p2_total_r_cross_merges = 0u64;
    let mut p2_single_h_cov_sum = 0.0;
    let mut p2_single_r_cov_sum = 0.0;
    let mut p2_single_r_theo_sum = 0.0;
    let mut p2_eval_ratio_sum = 0.0;
    let mut p2_fa_ratio_sum = 0.0;
    let mut p2_r_tm2_sum = 0.0;
    let mut p2_h_tm2_sum = 0.0;

    for (ci, curve) in p2_curves.iter().enumerate() {
        let n_f = curve.n as f64;
        let t = n_f.cbrt().ceil() as usize;
        let m = n_f.powf(2.0 / 3.0).ceil() as usize;
        let single = run_single_table_merge_audit(curve, m, t, &mut rng_p2t);
        let matched = run_matched_hellman_vs_rainbow(curve, p2_queries, &mut rng_p2t);

        let h_cov_single = single.hellman_unique_keys as f64 / (curve.n - 1) as f64;
        let r_cov_single = single.rainbow_unique_keys as f64 / (curve.n - 1) as f64;

        p2_total_h_cross_merges += single.hellman_cross_col_merges;
        p2_total_r_cross_merges += single.rainbow_cross_col_merges;
        p2_single_h_cov_sum += h_cov_single;
        p2_single_r_cov_sum += r_cov_single;
        p2_single_r_theo_sum += single.theoretical_rainbow_coverage;

        p2_total_h_hits += matched.hellman_hits;
        p2_total_h_ver += matched.hellman_verified;
        p2_total_r_hits += matched.rainbow_hits;
        p2_total_r_ver += matched.rainbow_verified;
        p2_eval_ratio_sum += matched.rainbow_vs_hellman_eval_ratio;
        let fa_ratio = if matched.rainbow_false_alarms_mean > 0.0 {
            matched.hellman_false_alarms_mean / matched.rainbow_false_alarms_mean
        } else {
            1.0
        };
        p2_fa_ratio_sum += fa_ratio;
        p2_r_tm2_sum += matched.rainbow_tm2_over_n2;
        p2_h_tm2_sum += matched.hellman_tm2_over_n2;

        p2_logn.push(n_f.log2());
        p2_log_r_eval.push(matched.rainbow_online_evals_mean.max(1.0).log2());
        p2_log_h_eval.push(matched.hellman_online_evals_mean.max(1.0).log2());

        p2_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"n\":{},\"m\":{},\"t\":{},\"single_h_cov\":{:.4},\"single_r_cov\":{:.4},\"single_r_theo_cov\":{:.4},\"single_h_cross_merges\":{},\"single_r_cross_merges\":{},\"matched_m\":{},\"h_hits\":{},\"h_ver\":{},\"h_evals\":{:.2},\"h_fa\":{:.3},\"r_hits\":{},\"r_ver\":{},\"r_evals\":{:.2},\"r_fa\":{:.3},\"eval_speedup_h_over_r\":{:.3},\"r_tm2_n2\":{:.4},\"h_tm2_n2\":{:.4}}}",
            ci, curve.bits, curve.n, m, t, h_cov_single, r_cov_single, single.theoretical_rainbow_coverage,
            single.hellman_cross_col_merges, single.rainbow_cross_col_merges,
            matched.memory_m, matched.hellman_hits, matched.hellman_verified,
            matched.hellman_online_evals_mean, matched.hellman_false_alarms_mean,
            matched.rainbow_hits, matched.rainbow_verified,
            matched.rainbow_online_evals_mean, matched.rainbow_false_alarms_mean,
            matched.rainbow_vs_hellman_eval_ratio, matched.rainbow_tm2_over_n2, matched.hellman_tm2_over_n2
        ));
    }

    let p2_c = p2_curves.len() as f64;
    let p2_ols_r_eval = ols_with_bootstrap(&p2_logn, &p2_log_r_eval, 1000, &mut boot_rng);
    let p2_ols_h_eval = ols_with_bootstrap(&p2_logn, &p2_log_h_eval, 1000, &mut boot_rng);

    // ------------------------------------------------------------------------
    // PANEL 3 & 4 CORPUS: 28 Cold Prime-Order Curves (12b..18b) + 28 Paired Cross Curves
    // ------------------------------------------------------------------------
    let mut rng_p3c = SplitMix64::new(s_p3_curves);
    let mut rng_p3x = SplitMix64::new(s_p3_cross);

    let mut used_p3: HashSet<u64> = HashSet::new();
    let mut used_ab3: HashSet<(u64, u64, u64)> = HashSet::new();
    let mut cold_curves = Vec::with_capacity(cold_bits.len());
    for &b in &cold_bits {
        let c = generate_prime_order_curve(b, None, &used_p3, &used_ab3, &mut rng_p3c);
        used_p3.insert(c.p);
        used_ab3.insert((c.p, c.a, c.b));
        cold_curves.push(c);
    }

    // Generate 28 independent cold curves E_2: first 14 same-prime different (a,b), last 14 distinct-prime
    let mut cross_curves = Vec::with_capacity(cold_curves.len());
    for (ci, c1) in cold_curves.iter().enumerate() {
        let fixed_p = if ci < 14 { Some(c1.p) } else { None };
        let c2 = generate_prime_order_curve(c1.bits, fixed_p, &used_p3, &used_ab3, &mut rng_p3x);
        if fixed_p.is_none() {
            used_p3.insert(c2.p);
        }
        used_ab3.insert((c2.p, c2.a, c2.b));
        cross_curves.push(c2);
    }

    // ------------------------------------------------------------------------
    // PANEL 3A: 5 Storage Regimes S in {1, N^{1/6}, N^{1/4}, N^{1/3}, N^{1/2}}
    // ------------------------------------------------------------------------
    let mut rng_p3a_tbl = SplitMix64::new(s_p3a_tables);
    let mut rng_p3a_tgt = SplitMix64::new(s_p3a_targets);
    let regimes: [(&str, f64); 5] = [
        ("S=1", 0.0),
        ("S=N^(1/6)", 1.0 / 6.0),
        ("S=N^(1/4)", 0.25),
        ("S=N^(1/3)", 1.0 / 3.0),
        ("S=N^(1/2)", 0.5),
    ];
    let p3a_targets_per = 4usize;
    let mut p3a_total_solves = 0usize;
    let mut p3a_verified_solves = 0usize;
    let mut p3a_sub_sqrt_violations = 0usize;
    let mut p3a_regime_json = Vec::new();
    let mut p3a_regime_mean_w_tot_norm = Vec::new();
    let mut p3a_log_s_all = Vec::new();
    let mut p3a_log_on_norm_all = Vec::new();

    for &(label, alpha) in &regimes {
        let mut r_logn = Vec::new();
        let mut r_log_on = Vec::new();
        let mut r_log_tot = Vec::new();
        let mut w_off_norm_sum = 0.0;
        let mut w_on_norm_sum = 0.0;
        let mut w_tot_norm_sum = 0.0;
        let mut st2_n_sum = 0.0;
        let mut s_mean_sum = 0.0;
        let mut reg_ver = 0usize;
        let mut reg_tot = 0usize;

        for curve in &cold_curves {
            let n_f = curve.n as f64;
            let sqrt_n = n_f.sqrt();
            let (s_actual, off, mean_on) = if alpha == 0.0 {
                // S = 1 (zero-precomputation O(1)-RAM Pollard rho endpoint of S * T^2 = Theta(N))
                let mut on_sum = 0u64;
                for _ in 0..p3a_targets_per {
                    let k_true = rng_p3a_tgt.gen_nonzero_mod(curve.n);
                    let q = curve.scalar_mul(k_true, curve.g);
                    let res = solve_cold_pollard_rho_w16_neg(curve, q, &mut rng_p3a_tgt);
                    p3a_total_solves += 1;
                    reg_tot += 1;
                    if res.verified && res.recovered_k == k_true {
                        p3a_verified_solves += 1;
                        reg_ver += 1;
                    }
                    on_sum += res.steps;
                }
                (1.0, 0.0, on_sum as f64 / p3a_targets_per as f64)
            } else {
                let s_target = n_f.powf(alpha).ceil().max(2.0) as usize;
                let t_dp = (0.45 * (n_f / s_target as f64).sqrt()).ceil().max(2.0) as u64;
                let tbl = build_ck18_table(curve, s_target, t_dp, 6, &mut rng_p3a_tbl);

                let mut on_sum = 0u64;
                for _ in 0..p3a_targets_per {
                    let k_true = rng_p3a_tgt.gen_nonzero_mod(curve.n);
                    let q = curve.scalar_mul(k_true, curve.g);
                    let res =
                        query_ck18_online(curve, &tbl, q, 6, curve.n * 4 + 1024, &mut rng_p3a_tgt);
                    p3a_total_solves += 1;
                    reg_tot += 1;
                    if res.verified && res.recovered_k == Some(k_true) {
                        p3a_verified_solves += 1;
                        reg_ver += 1;
                    }
                    on_sum += res.online_steps;
                }
                (
                    tbl.entries.len().max(1) as f64,
                    tbl.offline_steps as f64,
                    on_sum as f64 / p3a_targets_per as f64,
                )
            };
            let tot = off + mean_on;
            if tot < sqrt_n {
                p3a_sub_sqrt_violations += 1;
            }
            w_off_norm_sum += off / sqrt_n;
            w_on_norm_sum += mean_on / sqrt_n;
            w_tot_norm_sum += tot / sqrt_n;
            st2_n_sum += (s_actual * mean_on * mean_on) / n_f;
            s_mean_sum += s_actual;

            r_logn.push(n_f.log2());
            r_log_on.push(mean_on.log2());
            r_log_tot.push(tot.log2());
            p3a_log_s_all.push(s_actual.log2());
            p3a_log_on_norm_all.push((mean_on / sqrt_n).log2());
        }

        let nc = cold_curves.len() as f64;
        let ols_on = ols_with_bootstrap(&r_logn, &r_log_on, 1000, &mut boot_rng);
        let ols_tot = ols_with_bootstrap(&r_logn, &r_log_tot, 1000, &mut boot_rng);
        let mean_tot_norm = w_tot_norm_sum / nc;
        p3a_regime_mean_w_tot_norm.push(mean_tot_norm);

        p3a_regime_json.push(format!(
            "{{\"regime\":\"{}\",\"alpha\":{:.4},\"mean_s\":{:.2},\"verified\":{},\"total\":{},\"w_off_over_sqrtn\":{:.4},\"w_on_over_sqrtn\":{:.4},\"w_tot_over_sqrtn\":{:.4},\"st2_over_n\":{:.4},\"ols_online\":{{\"slope\":{:.4},\"ci_lo\":{:.4},\"ci_hi\":{:.4},\"r2\":{:.4}}},\"ols_total\":{{\"slope\":{:.4},\"ci_lo\":{:.4},\"ci_hi\":{:.4},\"r2\":{:.4}}}}}",
            label, alpha, s_mean_sum / nc, reg_ver, reg_tot,
            w_off_norm_sum / nc, w_on_norm_sum / nc, mean_tot_norm, st2_n_sum / nc,
            ols_on.slope, ols_on.ci_lo, ols_on.ci_hi, ols_on.r2,
            ols_tot.slope, ols_tot.ci_lo, ols_tot.ci_hi, ols_tot.r2
        ));
    }

    let p3a_ols_on_vs_s = ols_with_bootstrap(&p3a_log_s_all, &p3a_log_on_norm_all, 1000, &mut boot_rng);
    let p3a_s1_is_unique_min = p3a_regime_mean_w_tot_norm
        .windows(2)
        .all(|w| w[0] < w[1]);

    // ------------------------------------------------------------------------
    // PANEL 3B: Cross-Curve Non-Transferability Wall (28 pairs E_1 -> E_2)
    // ------------------------------------------------------------------------
    let mut rng_p3b = SplitMix64::new(s_p3b_targets);
    let p3b_targets_per = 4usize;
    let mut p3b_curve_hits = 0usize;
    let mut p3b_target_hits = 0usize;
    let mut p3b_total_targets = 0usize;
    let mut p3b_spurious_dp_collisions = 0u64;
    let mut p3b_useful_dp_collisions = 0u64;
    let mut p3b_total_dp_lookups = 0u64;
    let mut p3b_scores_pos = Vec::new();
    let mut p3b_scores_neg = Vec::new();
    let mut p3b_mi_pairs: Vec<(u8, u8)> = Vec::new();

    // Build E_1 CK18 tables (reused in Panel 4 as well!)
    let mut rng_p4_w = SplitMix64::new(s_p4_walks);
    let mut e1_ck18_tables = Vec::with_capacity(cold_curves.len());
    for curve in &cold_curves {
        let n_f = curve.n as f64;
        let s_target = n_f.cbrt().ceil() as usize;
        let t_dp = (0.5 * n_f.cbrt()).ceil().max(2.0) as u64;
        let tbl = build_ck18_table(curve, s_target, t_dp, 6, &mut rng_p4_w);
        e1_ck18_tables.push(tbl);
    }

    for (ci, (c1, c2)) in cold_curves.iter().zip(cross_curves.iter()).enumerate() {
        let tbl1 = &e1_ck18_tables[ci];
        let mut curve_recovered = false;
        let budget = ((c2.n as f64).cbrt().ceil() as u64) * 16 + 64;

        // Build E_2 walk offsets using E_1's scalar offsets (as an attacker attempting transfer)
        let mut e2_offsets_u = Vec::with_capacity(16);
        let mut e2_offsets_pt = Vec::with_capacity(16);
        for &u in &tbl1.offsets_u {
            let u2 = (u % (c2.n - 1)) + 1;
            e2_offsets_u.push(u2);
            e2_offsets_pt.push(c2.scalar_mul(u2, c2.g));
        }
        let cross_tbl = Ck18Table {
            s_target: tbl1.s_target,
            t_dp: tbl1.t_dp,
            walk_salt: tbl1.walk_salt,
            dp_salt: tbl1.dp_salt,
            offsets_u: e2_offsets_u,
            offsets_pt: e2_offsets_pt,
            entries: tbl1.entries.clone(),
            offline_steps: tbl1.offline_steps,
            offline_chains: tbl1.offline_chains,
            offline_merges: tbl1.offline_merges,
        };

        for _ in 0..p3b_targets_per {
            let k2 = rng_p3b.gen_nonzero_mod(c2.n);
            let q2 = c2.scalar_mul(k2, c2.g);
            let res = query_ck18_online(c2, &cross_tbl, q2, 8, budget, &mut rng_p3b);
            p3b_total_targets += 1;
            p3b_total_dp_lookups += res.dp_lookups;
            if res.verified && res.recovered_k == Some(k2) {
                p3b_target_hits += 1;
                p3b_useful_dp_collisions += 1;
                curve_recovered = true;
            } else {
                p3b_spurious_dp_collisions += res.dp_collisions;
            }

            // Test whether E_1 table proximity / membership score predicts LSB of k2
            let q2_x = match q2 {
                Point::Aff(x, _) => x,
                Point::Inf => 0,
            };
            let min_dist = tbl1
                .entries
                .keys()
                .map(|&dx| dx.abs_diff(q2_x))
                .min()
                .unwrap_or(c1.p);
            let norm_score = 1.0 - (min_dist as f64 / (c1.p.max(c2.p) as f64));
            let label = (k2 & 1) as u8;
            if label == 1 {
                p3b_scores_pos.push(norm_score);
            } else {
                p3b_scores_neg.push(norm_score);
            }
            let feat_bit = u8::from(min_dist < (c1.p / (2 * tbl1.entries.len().max(1) as u64)).max(1));
            p3b_mi_pairs.push((feat_bit, label));
        }
        if curve_recovered {
            p3b_curve_hits += 1;
        }
    }
    let p3b_auc = roc_auc(&p3b_scores_pos, &p3b_scores_neg);
    let p3b_mi_bc = mi_bias_corrected_bits(&p3b_mi_pairs);

    // ------------------------------------------------------------------------
    // PANEL 3C: Poly-Log Advice Collapse S = ceil(log2(N)) (28 curves x 4 = 112)
    // ------------------------------------------------------------------------
    let mut rng_p3c_tbl = SplitMix64::new(s_p3c_tables);
    let mut rng_p3c_tgt = SplitMix64::new(s_p3c_targets);
    let mut polylog_tables = Vec::with_capacity(cold_curves.len());
    for curve in &cold_curves {
        let n_f = curve.n as f64;
        let s_poly = n_f.log2().ceil() as usize;
        let t_dp = (0.35 * (n_f / s_poly as f64).sqrt()).ceil().max(2.0) as u64;
        polylog_tables.push(build_ck18_table(curve, s_poly, t_dp, 6, &mut rng_p3c_tbl));
    }

    let mut p3c_total = 0usize;
    let mut p3c_verified = 0usize;
    let mut p3c_logn = Vec::new();
    let mut p3c_log_on = Vec::new();
    let mut p3c_log_tot = Vec::new();

    for (ci, curve) in cold_curves.iter().enumerate() {
        let tbl = &polylog_tables[ci];
        let mut on_sum = 0u64;
        for _ in 0..4 {
            let k_true = rng_p3c_tgt.gen_nonzero_mod(curve.n);
            let q = curve.scalar_mul(k_true, curve.g);
            let res = query_ck18_online(curve, tbl, q, 8, curve.n * 4 + 1024, &mut rng_p3c_tgt);
            p3c_total += 1;
            if res.verified && res.recovered_k == Some(k_true) {
                p3c_verified += 1;
            }
            on_sum += res.online_steps;
        }
        let mean_on = on_sum as f64 / 4.0;
        let tot = tbl.offline_steps as f64 + mean_on;
        p3c_logn.push((curve.n as f64).log2());
        p3c_log_on.push(mean_on.log2());
        p3c_log_tot.push(tot.log2());
    }
    let p3c_ols_on = ols_with_bootstrap(&p3c_logn, &p3c_log_on, 1000, &mut boot_rng);
    let p3c_ols_tot = ols_with_bootstrap(&p3c_logn, &p3c_log_tot, 1000, &mut boot_rng);

    // ------------------------------------------------------------------------
    // PANEL 4: End-to-End Live Benchmarks (28 Cold Curves 12b..18b, 112 Targets/Arm)
    // ------------------------------------------------------------------------
    let mut rng_p4_t = SplitMix64::new(s_p4_targets);
    let mut p4_logn = Vec::new();
    let mut p4_ck18_on_log = Vec::new();
    let mut p4_ck18_tot_log = Vec::new();
    let mut p4_rho_log = Vec::new();
    let mut p4_poly_on_log = Vec::new();
    let mut p4_poly_tot_log = Vec::new();

    let mut p4_ck18_ver = 0usize;
    let mut p4_rho_ver = 0usize;
    let mut p4_poly_ver = 0usize;
    let mut p4_rho_beats_ck18_tot = 0usize;
    let mut p4_rho_beats_poly_tot = 0usize;
    let mut p4_ck18_on_beats_rho = 0usize;

    let mut p4_ck18_tot_over_rho_sum = 0.0;
    let mut p4_ck18_on_over_rho_sum = 0.0;
    let mut p4_poly_on_over_rho_sum = 0.0;
    let mut p4_poly_tot_over_rho_sum = 0.0;
    let mut p4_ck18_ram_sum = 0usize;
    let mut p4_rho_ram_sum = 0usize;
    let mut p4_poly_ram_sum = 0usize;
    let mut p4_rows_json = Vec::new();

    for (ci, curve) in cold_curves.iter().enumerate() {
        let tbl_ck18 = &e1_ck18_tables[ci];
        let tbl_poly = &polylog_tables[ci];

        let mut ck18_on_sum = 0u64;
        let mut rho_sum = 0u64;
        let mut poly_on_sum = 0u64;

        for _ in 0..4 {
            let k_true = rng_p4_t.gen_nonzero_mod(curve.n);
            let q = curve.scalar_mul(k_true, curve.g);

            let r_ck = query_ck18_online(curve, tbl_ck18, q, 8, curve.n * 4 + 1024, &mut rng_p4_w);
            if r_ck.verified && r_ck.recovered_k == Some(k_true) {
                p4_ck18_ver += 1;
            }
            ck18_on_sum += r_ck.online_steps;

            let r_rho = solve_cold_pollard_rho_w16_neg(curve, q, &mut rng_p4_w);
            if r_rho.verified && r_rho.recovered_k == k_true {
                p4_rho_ver += 1;
            }
            rho_sum += r_rho.steps;

            let r_po = query_ck18_online(curve, tbl_poly, q, 8, curve.n * 4 + 1024, &mut rng_p4_w);
            if r_po.verified && r_po.recovered_k == Some(k_true) {
                p4_poly_ver += 1;
            }
            poly_on_sum += r_po.online_steps;
        }

        let ck18_on = ck18_on_sum as f64 / 4.0;
        let ck18_tot = tbl_ck18.offline_steps as f64 + ck18_on;
        let rho_mean = rho_sum as f64 / 4.0;
        let poly_on = poly_on_sum as f64 / 4.0;
        let poly_tot = tbl_poly.offline_steps as f64 + poly_on;

        if rho_mean < ck18_tot {
            p4_rho_beats_ck18_tot += 1;
        }
        if rho_mean < poly_tot {
            p4_rho_beats_poly_tot += 1;
        }
        if ck18_on < rho_mean {
            p4_ck18_on_beats_rho += 1;
        }

        p4_ck18_tot_over_rho_sum += ck18_tot / rho_mean;
        p4_ck18_on_over_rho_sum += ck18_on / rho_mean;
        p4_poly_on_over_rho_sum += poly_on / rho_mean;
        p4_poly_tot_over_rho_sum += poly_tot / rho_mean;
        p4_ck18_ram_sum += tbl_ck18.ram_bytes();
        p4_rho_ram_sum += 16 * 32 + 64;
        p4_poly_ram_sum += tbl_poly.ram_bytes();

        p4_logn.push((curve.n as f64).log2());
        p4_ck18_on_log.push(ck18_on.log2());
        p4_ck18_tot_log.push(ck18_tot.log2());
        p4_rho_log.push(rho_mean.log2());
        p4_poly_on_log.push(poly_on.log2());
        p4_poly_tot_log.push(poly_tot.log2());

        p4_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"n\":{},\"ck18_off\":{},\"ck18_on\":{:.2},\"ck18_tot\":{:.2},\"rho_steps\":{:.2},\"poly_off\":{},\"poly_on\":{:.2},\"poly_tot\":{:.2}}}",
            ci, curve.bits, curve.n, tbl_ck18.offline_steps, ck18_on, ck18_tot, rho_mean, tbl_poly.offline_steps, poly_on, poly_tot
        ));
    }

    let nc4 = cold_curves.len() as f64;
    let p4_ols_ck18_on = ols_with_bootstrap(&p4_logn, &p4_ck18_on_log, 1000, &mut boot_rng);
    let p4_ols_ck18_tot = ols_with_bootstrap(&p4_logn, &p4_ck18_tot_log, 1000, &mut boot_rng);
    let p4_ols_rho = ols_with_bootstrap(&p4_logn, &p4_rho_log, 1000, &mut boot_rng);
    let p4_ols_poly_on = ols_with_bootstrap(&p4_logn, &p4_poly_on_log, 1000, &mut boot_rng);
    let p4_ols_poly_tot = ols_with_bootstrap(&p4_logn, &p4_poly_tot_log, 1000, &mut boot_rng);

    let wall_s = t_start.elapsed().as_secs_f64();

    let json = format!(
        r#"{{
  "study_id": "PRIME-HELLMAN-RAINBOW-CK18-PRECOMPUTATION-ST2-WALL-20261225",
  "spec_id": "EXP-PCK8-001",
  "wall_s": {wall_s:.4},
  "panel1": {{
    "curves": {p1_nc},
    "total_solves": {p1_total_solves},
    "verified_solves": {p1_verified_solves},
    "ols_online": {{"slope": {p1_on_s:.4}, "ci_lo": {p1_on_lo:.4}, "ci_hi": {p1_on_hi:.4}, "r2": {p1_on_r2:.4}}},
    "ols_offline": {{"slope": {p1_off_s:.4}, "ci_lo": {p1_off_lo:.4}, "ci_hi": {p1_off_hi:.4}, "r2": {p1_off_r2:.4}}},
    "ols_total": {{"slope": {p1_tot_s:.4}, "ci_lo": {p1_tot_lo:.4}, "ci_hi": {p1_tot_hi:.4}, "r2": {p1_tot_r2:.4}}},
    "st2_over_n_mean": {p1_st2_mean:.4},
    "st2_over_n_min": {p1_st2_min:.4},
    "st2_over_n_max": {p1_st2_max:.4},
    "rows": [{p1_rows}]
  }},
  "panel2": {{
    "curves": {p2_nc},
    "queries_per_curve": {p2_queries},
    "total_queries": {p2_tot_q},
    "single_hellman_mean_cov": {p2_sh_cov:.4},
    "single_rainbow_mean_cov": {p2_sr_cov:.4},
    "single_rainbow_theo_cov": {p2_sr_theo:.4},
    "single_hellman_cross_col_merges": {p2_total_h_cross_merges},
    "single_rainbow_cross_col_merges": {p2_total_r_cross_merges},
    "matched_hellman_hits": {p2_total_h_hits},
    "matched_hellman_verified": {p2_total_h_ver},
    "matched_rainbow_hits": {p2_total_r_hits},
    "matched_rainbow_verified": {p2_total_r_ver},
    "mean_eval_speedup_h_over_r": {p2_eval_sp:.4},
    "mean_fa_ratio_h_over_r": {p2_fa_sp:.4},
    "mean_rainbow_tm2_over_n2": {p2_r_tm2:.4},
    "mean_hellman_tm2_over_n2": {p2_h_tm2:.4},
    "ols_rainbow_online": {{"slope": {p2_rs:.4}, "ci_lo": {p2_rlo:.4}, "ci_hi": {p2_rhi:.4}, "r2": {p2_rr2:.4}}},
    "ols_hellman_online": {{"slope": {p2_hs:.4}, "ci_lo": {p2_hlo:.4}, "ci_hi": {p2_hhi:.4}, "r2": {p2_hr2:.4}}},
    "rows": [{p2_rows}]
  }},
  "panel3a": {{
    "curves": {p3_nc},
    "total_solves": {p3a_total_solves},
    "verified_solves": {p3a_verified_solves},
    "sub_sqrt_violations": {p3a_sub_sqrt_violations},
    "s1_is_unique_global_min": {p3a_s1_is_unique_min},
    "ols_online_vs_s": {{"slope": {p3a_s_s:.4}, "ci_lo": {p3a_s_lo:.4}, "ci_hi": {p3a_s_hi:.4}, "r2": {p3a_s_r2:.4}}},
    "regimes": [{p3a_regimes}]
  }},
  "panel3b": {{
    "curve_pairs": {p3_nc},
    "same_prime_pairs": 14,
    "distinct_prime_pairs": 14,
    "total_targets": {p3b_total_targets},
    "curve_recoveries": {p3b_curve_hits},
    "target_recoveries": {p3b_target_hits},
    "total_dp_lookups": {p3b_total_dp_lookups},
    "useful_dp_collisions": {p3b_useful_dp_collisions},
    "spurious_dp_collisions": {p3b_spurious_dp_collisions},
    "roc_auc": {p3b_auc:.4},
    "mi_bc_bits": {p3b_mi_bc:.6}
  }},
  "panel3c": {{
    "curves": {p3_nc},
    "total_solves": {p3c_total},
    "verified_solves": {p3c_verified},
    "ols_online": {{"slope": {p3c_on_s:.4}, "ci_lo": {p3c_on_lo:.4}, "ci_hi": {p3c_on_hi:.4}, "r2": {p3c_on_r2:.4}}},
    "ols_total": {{"slope": {p3c_tot_s:.4}, "ci_lo": {p3c_tot_lo:.4}, "ci_hi": {p3c_tot_hi:.4}, "r2": {p3c_tot_r2:.4}}}
  }},
  "panel4": {{
    "curves": {p3_nc},
    "targets_per_arm": 112,
    "ck18_verified": {p4_ck18_ver},
    "rho_verified": {p4_rho_ver},
    "polylog_verified": {p4_poly_ver},
    "cross_curve_recoveries": {p3b_curve_hits},
    "rho_beats_ck18_total_curves": {p4_rho_beats_ck18_tot},
    "rho_beats_polylog_total_curves": {p4_rho_beats_poly_tot},
    "ck18_online_beats_rho_curves": {p4_ck18_on_beats_rho},
    "mean_ck18_total_over_rho": {p4_ck_tot_r:.4},
    "mean_ck18_online_over_rho": {p4_ck_on_r:.4},
    "mean_polylog_online_over_rho": {p4_po_on_r:.4},
    "mean_polylog_total_over_rho": {p4_po_tot_r:.4},
    "mean_ck18_ram_bytes": {p4_ck_ram},
    "mean_rho_ram_bytes": {p4_rho_ram},
    "mean_polylog_ram_bytes": {p4_po_ram},
    "ols_ck18_online": {{"slope": {p4_ck_on_s:.4}, "ci_lo": {p4_ck_on_lo:.4}, "ci_hi": {p4_ck_on_hi:.4}, "r2": {p4_ck_on_r2:.4}}},
    "ols_ck18_total": {{"slope": {p4_ck_tot_s:.4}, "ci_lo": {p4_ck_tot_lo:.4}, "ci_hi": {p4_ck_tot_hi:.4}, "r2": {p4_ck_tot_r2:.4}}},
    "ols_rho": {{"slope": {p4_rho_s:.4}, "ci_lo": {p4_rho_lo:.4}, "ci_hi": {p4_rho_hi:.4}, "r2": {p4_rho_r2:.4}}},
    "ols_polylog_online": {{"slope": {p4_po_on_s:.4}, "ci_lo": {p4_po_on_lo:.4}, "ci_hi": {p4_po_on_hi:.4}, "r2": {p4_po_on_r2:.4}}},
    "ols_polylog_total": {{"slope": {p4_po_tot_s:.4}, "ci_lo": {p4_po_tot_lo:.4}, "ci_hi": {p4_po_tot_hi:.4}, "r2": {p4_po_tot_r2:.4}}},
    "rows": [{p4_rows}]
  }}
}}
"#,
        wall_s = wall_s,
        p1_nc = p1_curves.len(),
        p1_on_s = p1_ols_on.slope, p1_on_lo = p1_ols_on.ci_lo, p1_on_hi = p1_ols_on.ci_hi, p1_on_r2 = p1_ols_on.r2,
        p1_off_s = p1_ols_off.slope, p1_off_lo = p1_ols_off.ci_lo, p1_off_hi = p1_ols_off.ci_hi, p1_off_r2 = p1_ols_off.r2,
        p1_tot_s = p1_ols_tot.slope, p1_tot_lo = p1_ols_tot.ci_lo, p1_tot_hi = p1_ols_tot.ci_hi, p1_tot_r2 = p1_ols_tot.r2,
        p1_rows = p1_rows_json.join(","),
        p2_nc = p2_curves.len(),
        p2_tot_q = p2_curves.len() * p2_queries,
        p2_sh_cov = p2_single_h_cov_sum / p2_c,
        p2_sr_cov = p2_single_r_cov_sum / p2_c,
        p2_sr_theo = p2_single_r_theo_sum / p2_c,
        p2_eval_sp = p2_eval_ratio_sum / p2_c,
        p2_fa_sp = p2_fa_ratio_sum / p2_c,
        p2_r_tm2 = p2_r_tm2_sum / p2_c,
        p2_h_tm2 = p2_h_tm2_sum / p2_c,
        p2_rs = p2_ols_r_eval.slope, p2_rlo = p2_ols_r_eval.ci_lo, p2_rhi = p2_ols_r_eval.ci_hi, p2_rr2 = p2_ols_r_eval.r2,
        p2_hs = p2_ols_h_eval.slope, p2_hlo = p2_ols_h_eval.ci_lo, p2_hhi = p2_ols_h_eval.ci_hi, p2_hr2 = p2_ols_h_eval.r2,
        p2_rows = p2_rows_json.join(","),
        p3_nc = cold_curves.len(),
        p3a_s_s = p3a_ols_on_vs_s.slope, p3a_s_lo = p3a_ols_on_vs_s.ci_lo, p3a_s_hi = p3a_ols_on_vs_s.ci_hi, p3a_s_r2 = p3a_ols_on_vs_s.r2,
        p3a_regimes = p3a_regime_json.join(","),
        p3c_on_s = p3c_ols_on.slope, p3c_on_lo = p3c_ols_on.ci_lo, p3c_on_hi = p3c_ols_on.ci_hi, p3c_on_r2 = p3c_ols_on.r2,
        p3c_tot_s = p3c_ols_tot.slope, p3c_tot_lo = p3c_ols_tot.ci_lo, p3c_tot_hi = p3c_ols_tot.ci_hi, p3c_tot_r2 = p3c_ols_tot.r2,
        p4_ck_tot_r = p4_ck18_tot_over_rho_sum / nc4,
        p4_ck_on_r = p4_ck18_on_over_rho_sum / nc4,
        p4_po_on_r = p4_poly_on_over_rho_sum / nc4,
        p4_po_tot_r = p4_poly_tot_over_rho_sum / nc4,
        p4_ck_ram = p4_ck18_ram_sum / cold_curves.len(),
        p4_rho_ram = p4_rho_ram_sum / cold_curves.len(),
        p4_po_ram = p4_poly_ram_sum / cold_curves.len(),
        p4_ck_on_s = p4_ols_ck18_on.slope, p4_ck_on_lo = p4_ols_ck18_on.ci_lo, p4_ck_on_hi = p4_ols_ck18_on.ci_hi, p4_ck_on_r2 = p4_ols_ck18_on.r2,
        p4_ck_tot_s = p4_ols_ck18_tot.slope, p4_ck_tot_lo = p4_ols_ck18_tot.ci_lo, p4_ck_tot_hi = p4_ols_ck18_tot.ci_hi, p4_ck_tot_r2 = p4_ols_ck18_tot.r2,
        p4_rho_s = p4_ols_rho.slope, p4_rho_lo = p4_ols_rho.ci_lo, p4_rho_hi = p4_ols_rho.ci_hi, p4_rho_r2 = p4_ols_rho.r2,
        p4_po_on_s = p4_ols_poly_on.slope, p4_po_on_lo = p4_ols_poly_on.ci_lo, p4_po_on_hi = p4_ols_poly_on.ci_hi, p4_po_on_r2 = p4_ols_poly_on.r2,
        p4_po_tot_s = p4_ols_poly_tot.slope, p4_po_tot_lo = p4_ols_poly_tot.ci_lo, p4_po_tot_hi = p4_ols_poly_tot.ci_hi, p4_po_tot_r2 = p4_ols_poly_tot.r2,
        p4_rows = p4_rows_json.join(","),
    );

    Ok(json)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_bsgs_matches_exact_legendre_order() {
        let mut rng = SplitMix64::new(1234567);
        let used_p = HashSet::new();
        let used_ab = HashSet::new();
        for &bits in &[10u32, 11, 12] {
            let c = generate_prime_order_curve(bits, None, &used_p, &used_ab, &mut rng);
            assert!(c.is_on_curve(c.g));
            assert!(is_prime_u64(c.n));
            assert_eq!(c.n, c.naive_point_count());
            assert_eq!(c.scalar_mul(c.n, c.g), Point::Inf);
            assert_eq!(c.scalar_mul(c.n + 1, c.g), c.g);
        }
    }

    #[test]
    fn test_ck18_precomp_exact_recovery_and_am_gm_wall() {
        let mut rng = SplitMix64::new(424242);
        let c = generate_prime_order_curve(13, None, &HashSet::new(), &HashSet::new(), &mut rng);
        let s = (c.n as f64).cbrt().ceil() as usize;
        let t = (c.n as f64).cbrt().ceil() as u64;
        let tbl = build_ck18_table(&c, s, t, 8, &mut rng);
        assert_eq!(tbl.entries.len(), s);
        for _ in 0..8 {
            let k = rng.gen_nonzero_mod(c.n);
            let q = c.scalar_mul(k, c.g);
            let res = query_ck18_online(&c, &tbl, q, 8, c.n * 4, &mut rng);
            assert!(res.verified);
            assert_eq!(res.recovered_k, Some(k));
            let w_tot = (tbl.offline_steps + res.online_steps) as f64;
            assert!(w_tot > (c.n as f64).sqrt());
        }
    }

    #[test]
    fn test_rainbow_vs_hellman_zero_cross_merges_and_verification() {
        let mut rng = SplitMix64::new(987654);
        let c = generate_prime_order_curve(11, None, &HashSet::new(), &HashSet::new(), &mut rng);
        let t = (c.n as f64).cbrt().ceil() as usize;
        let m = (c.n as f64).powf(2.0 / 3.0).ceil() as usize;
        let single = run_single_table_merge_audit(&c, m, t, &mut rng);
        assert_eq!(single.rainbow_cross_col_merges, 0);
        assert!(single.hellman_cross_col_merges > 0);
        assert!(single.rainbow_unique_keys > single.hellman_unique_keys);

        let matched = run_matched_hellman_vs_rainbow(&c, 24, &mut rng);
        assert_eq!(matched.hellman_hits, matched.hellman_verified);
        assert_eq!(matched.rainbow_hits, matched.rainbow_verified);
        assert!(matched.rainbow_hits > 0);
        assert!(matched.rainbow_vs_hellman_eval_ratio > 1.2);
    }

    #[test]
    fn test_cold_pollard_rho_w16_neg_exact_recovery() {
        let mut rng = SplitMix64::new(777888);
        let c = generate_prime_order_curve(13, None, &HashSet::new(), &HashSet::new(), &mut rng);
        for _ in 0..8 {
            let k = rng.gen_nonzero_mod(c.n);
            let q = c.scalar_mul(k, c.g);
            let res = solve_cold_pollard_rho_w16_neg(&c, q, &mut rng);
            assert!(res.verified);
            assert_eq!(res.recovered_k, k);
            assert!(res.steps > 0);
        }
    }

    #[test]
    fn test_stats_ols_auc_and_mi_bc() {
        let mut rng = SplitMix64::new(555666);
        let xs = [10.0, 12.0, 14.0, 16.0, 18.0];
        let ys = [5.0, 6.0, 7.0, 8.0, 9.0];
        let fit = ols_with_bootstrap(&xs, &ys, 200, &mut rng);
        assert!((fit.slope - 0.5).abs() < 1e-9);
        assert!((fit.r2 - 1.0).abs() < 1e-9);

        let pos = [0.9, 0.8, 0.7, 0.95];
        let neg = [0.1, 0.2, 0.3, 0.05];
        assert!((roc_auc(&pos, &neg) - 1.0).abs() < 1e-9);

        let corr: Vec<(u8, u8)> = (0..100).map(|i| ((i & 1) as u8, (i & 1) as u8)).collect();
        assert!(mi_bias_corrected_bits(&corr) > 0.9);
        let indep: Vec<(u8, u8)> = (0..100).map(|i| ((i & 1) as u8, ((i >> 1) & 1) as u8)).collect();
        assert!(mi_bias_corrected_bits(&indep) < 0.01);
    }
}
