#![forbid(unsafe_code)]

use std::cmp::Reverse;
use std::collections::hash_map::Entry;
use std::collections::{BinaryHeap, HashMap};
use std::time::Instant;

/// Deterministic SplitMix64 PRNG (splitmix64-v1).
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn range_u64(&mut self, lo: u64, hi_excl: u64) -> u64 {
        debug_assert!(lo < hi_excl);
        lo + (self.next_u64() % (hi_excl - lo))
    }
}

#[inline]
pub fn mix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub group_ops: u64,
    pub fmul: u64,
    pub finv: u64,
}

impl OpCounter {
    #[inline]
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }

    #[inline]
    pub fn add_assign(&mut self, other: &OpCounter) {
        self.group_ops += other.group_ops;
        self.fmul += other.fmul;
        self.finv += other.finv;
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = a + b;
    if s >= m { s - m } else { s }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b { a - b } else { a + m - b }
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
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (i128::from(m), i128::from(a % m));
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

pub fn is_prime(n: u64) -> bool {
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
        let mut comp = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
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

pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if pow_mod(a, (p - 1) / 2, p) != 1 {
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
    while pow_mod(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(a, q, p);
    let mut r = pow_mod(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mul_mod(t, t, p);
        while t2 != 1 {
            t2 = mul_mod(t2, t2, p);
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
pub struct Point {
    pub inf: bool,
    pub x: u64,
    pub y: u64,
}

impl Point {
    pub const INF: Point = Point {
        inf: true,
        x: 0,
        y: 0,
    };

    #[inline]
    pub fn pack(&self) -> u64 {
        if self.inf {
            u64::MAX
        } else {
            (self.x << 1) | (self.y & 1)
        }
    }
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub id: usize,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: Point,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        if pt.inf {
            return true;
        }
        let lhs = mul_mod(pt.y, pt.y, self.p);
        let x2 = mul_mod(pt.x, pt.x, self.p);
        let x3 = mul_mod(x2, pt.x, self.p);
        let ax = mul_mod(self.a, pt.x, self.p);
        let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
        lhs == rhs
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        if pt.inf || pt.y == 0 {
            pt
        } else {
            Point {
                inf: false,
                x: pt.x,
                y: self.p - pt.y,
            }
        }
    }

    #[inline]
    pub fn canon(&self, pt: Point) -> (Point, bool) {
        if pt.inf || pt.y <= self.p / 2 {
            (pt, false)
        } else {
            (self.neg(pt), true)
        }
    }

    #[inline]
    pub fn dbl(&self, pt: Point, cnt: &mut OpCounter) -> Point {
        if pt.inf || pt.y == 0 {
            return Point::INF;
        }
        cnt.group_ops += 1;
        cnt.fmul += 4;
        cnt.finv += 1;
        let x2 = mul_mod(pt.x, pt.x, self.p);
        let num = add_mod(add_mod(add_mod(x2, x2, self.p), x2, self.p), self.a, self.p);
        let den = add_mod(pt.y, pt.y, self.p);
        let inv = inv_mod(den, self.p).expect("prime p");
        let lam = mul_mod(num, inv, self.p);
        let lam2 = mul_mod(lam, lam, self.p);
        let xr = sub_mod(sub_mod(lam2, pt.x, self.p), pt.x, self.p);
        let yr = sub_mod(mul_mod(lam, sub_mod(pt.x, xr, self.p), self.p), pt.y, self.p);
        Point {
            inf: false,
            x: xr,
            y: yr,
        }
    }

    #[inline]
    pub fn add(&self, p1: Point, p2: Point, cnt: &mut OpCounter) -> Point {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        if p1.x == p2.x {
            if p1.y == p2.y {
                return self.dbl(p1, cnt);
            }
            cnt.group_ops += 1;
            return Point::INF;
        }
        cnt.group_ops += 1;
        cnt.fmul += 3;
        cnt.finv += 1;
        let num = sub_mod(p2.y, p1.y, self.p);
        let den = sub_mod(p2.x, p1.x, self.p);
        let inv = inv_mod(den, self.p).expect("prime p");
        let lam = mul_mod(num, inv, self.p);
        let lam2 = mul_mod(lam, lam, self.p);
        let xr = sub_mod(sub_mod(lam2, p1.x, self.p), p2.x, self.p);
        let yr = sub_mod(mul_mod(lam, sub_mod(p1.x, xr, self.p), self.p), p1.y, self.p);
        Point {
            inf: false,
            x: xr,
            y: yr,
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point, cnt: &mut OpCounter) -> Point {
        let mut acc = Point::INF;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base, cnt);
            }
            k >>= 1;
            if k > 0 {
                base = self.dbl(base, cnt);
            }
        }
        acc
    }

    pub fn scalar_mul_nocount(&self, k: u64, base: Point) -> Point {
        let mut dummy = OpCounter::default();
        self.scalar_mul(k, base, &mut dummy)
    }

    pub fn verify_dlog(&self, k: u64, q: Point) -> bool {
        self.scalar_mul_nocount(k % self.n, self.g) == q
    }
}

/// Fast Shanks-Mestre BSGS check for whether a curve over F_p has prime order N != p.
fn find_prime_order_bsgs(p: u64, a: u64, b: u64, g: Point) -> Option<u64> {
    let tmp = Curve {
        id: 0,
        bits: 0,
        p,
        a,
        b,
        n: 0,
        g,
    };
    let mut cnt = OpCounter::default();
    let bound = (2.0 * (p as f64).sqrt()).ceil() as u64 + 2;
    let m = ((2 * bound) as f64).sqrt().ceil() as u64 + 1;

    let mut baby: HashMap<u64, Vec<u64>> = HashMap::with_capacity((m + 1) as usize);
    let mut cur = Point::INF;
    for j in 0..=m {
        let key = if cur.inf { u64::MAX } else { cur.x };
        baby.entry(key).or_default().push(j);
        cur = tmp.add(cur, g, &mut cnt);
    }

    let step = tmp.scalar_mul_nocount(m, g);
    let base_exp = (p + 1).saturating_sub(bound);
    let mut giant = tmp.scalar_mul_nocount(base_exp, g);
    let max_i = (2 * bound) / m + 2;

    let mut candidates = Vec::new();
    for i in 0..=max_i {
        let key = if giant.inf { u64::MAX } else { giant.x };
        if let Some(js) = baby.get(&key) {
            let center = base_exp + i * m;
            for &j in js {
                for cand in [center.wrapping_add(j), center.wrapping_sub(j)] {
                    if cand >= (p + 1).saturating_sub(bound)
                        && cand <= p + 1 + bound
                        && tmp.scalar_mul_nocount(cand, g).inf
                    {
                        candidates.push(cand);
                    }
                }
            }
        }
        giant = tmp.add(giant, step, &mut cnt);
    }
    candidates.sort_unstable();
    candidates.dedup();
    for cand in candidates {
        if cand != p && is_prime(cand) {
            // Prime cand in Hasse interval with [cand]G = O and G != O implies #E(F_p) == cand
            // whenever 2 * cand > p + 1 + 2 sqrt(p), which holds for all p >= 64.
            if 2 * cand > p + 1 + bound {
                return Some(cand);
            }
        }
    }
    None
}

pub fn generate_prime_order_curves(bits_list: &[u32], seed: u64) -> Vec<Curve> {
    let mut rng = SplitMix64::new(seed);
    let mut used_primes = std::collections::HashSet::new();
    let mut curves = Vec::with_capacity(bits_list.len());

    for (idx, &bits) in bits_list.iter().enumerate() {
        let lo = 1u64 << (bits - 1);
        let hi = 1u64 << bits;
        let curve = loop {
            let mut p = rng.range_u64(lo, hi) | 1;
            while !is_prime(p) || used_primes.contains(&p) {
                p += 2;
                if p >= hi {
                    p = lo | 1;
                }
            }
            let a = rng.range_u64(1, p);
            let b = rng.range_u64(1, p);
            let a3 = mul_mod(mul_mod(a, a, p), a, p);
            let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, mul_mod(b, b, p), p), p);
            if disc == 0 {
                continue;
            }
            // Find a non-trivial point G
            let mut g_opt = None;
            let x0 = rng.range_u64(1, p);
            for off in 0..64u64 {
                let x = (x0 + off) % p;
                let rhs = add_mod(
                    add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p),
                    b,
                    p,
                );
                if let Some(y) = sqrt_mod(rhs, p) {
                    if y != 0 {
                        g_opt = Some(Point { inf: false, x, y });
                        break;
                    }
                }
            }
            let Some(g) = g_opt else { continue };
            if let Some(n) = find_prime_order_bsgs(p, a, b, g) {
                used_primes.insert(p);
                let c = Curve {
                    id: idx,
                    bits,
                    p,
                    a,
                    b,
                    n,
                    g,
                };
                assert!(c.is_on_curve(g));
                assert!(c.scalar_mul_nocount(n, g).inf);
                break c;
            }
        };
        curves.push(curve);
    }
    curves
}

#[derive(Clone, Debug)]
struct WalkSpec {
    step_s: [u64; 32],
    step_pt: [Point; 32],
    walk_salt: u64,
    dp_salt: u64,
    dp_mod: u64,
}

impl WalkSpec {
    fn new(curve: &Curve, rng: &mut SplitMix64, dp_mod: u64) -> Self {
        let mut step_s = [0u64; 32];
        let mut step_pt = [Point::INF; 32];
        for i in 0..32 {
            let s = rng.range_u64(1, curve.n);
            step_s[i] = s;
            step_pt[i] = curve.scalar_mul_nocount(s, curve.g);
        }
        let walk_salt = rng.next_u64();
        let dp_salt = rng.next_u64();
        Self {
            step_s,
            step_pt,
            walk_salt,
            dp_salt,
            dp_mod: dp_mod.max(2),
        }
    }

    #[inline]
    fn is_dp(&self, pt: Point) -> bool {
        !pt.inf && mix64(pt.x ^ self.dp_salt).is_multiple_of(self.dp_mod)
    }

    #[inline]
    fn step(&self, curve: &Curve, pt: Point, cnt: &mut OpCounter) -> (Point, u64) {
        let idx = if pt.inf {
            0usize
        } else {
            (mix64(pt.pack() ^ self.walk_salt) & 31) as usize
        };
        let next = curve.add(pt, self.step_pt[idx], cnt);
        (next, self.step_s[idx])
    }

    /// Walk until DP or max_steps. Returns Some((dp_point, delta_mod_n)) if DP reached.
    fn walk_to_dp(
        &self,
        curve: &Curve,
        start: Point,
        max_steps: u64,
        cnt: &mut OpCounter,
    ) -> Option<(Point, u64)> {
        let mut cur = start;
        let mut delta = 0u64;
        if self.is_dp(cur) {
            return Some((cur, 0));
        }
        for _ in 0..max_steps {
            let (nxt, s) = self.step(curve, cur, cnt);
            cur = nxt;
            delta = add_mod(delta, s, curve.n);
            if self.is_dp(cur) {
                return Some((cur, delta));
            }
        }
        None
    }
}

#[derive(Clone, Debug)]
pub struct SolveStats {
    pub k_rec: u64,
    pub verified: bool,
    pub direct_hit: bool,
    pub passes: u64,
    pub ops: OpCounter,
    pub wall_ns: u64,
}

/// Strategy 1: Additive-Walk Distinguished-Point Hellman Table (r independent DP tables).
#[derive(Clone, Debug)]
pub struct HellmanDpTable {
    walks: Vec<WalkSpec>,
    tables: Vec<HashMap<u64, u64>>,
    pub storage_s: usize,
    pub offline_ops: OpCounter,
    pub offline_merges: u64,
    pub dp_mod: u64,
}

impl HellmanDpTable {
    pub fn build(
        curve: &Curve,
        target_s: usize,
        num_tables: usize,
        scale: f64,
        seed: u64,
    ) -> Self {
        let mut rng = SplitMix64::new(seed);
        let r = num_tables.max(1);
        let eff_s = target_s.max(r);
        let dp_mod =
            ((0.80 * scale * ((curve.n as f64) / (eff_s as f64)).sqrt()).floor() as u64).max(2);
        let max_steps = dp_mod * 6 + 6;

        let mut walks = Vec::with_capacity(r);
        let mut tables = Vec::with_capacity(r);
        let mut offline_ops = OpCounter::default();
        let mut offline_merges = 0u64;

        // Running start point updated by O(1) add per chain (no scalar_mul per chain!).
        let mut start_k = rng.range_u64(1, curve.n);
        let mut start_pt = curve.scalar_mul_nocount(start_k, curve.g);
        let jump_s = rng.range_u64(1, curve.n);
        let jump_pt = curve.scalar_mul_nocount(jump_s, curve.g);

        for j in 0..r {
            let m_j = (eff_s / r) + usize::from(j < (eff_s % r));
            let walk = WalkSpec::new(curve, &mut rng, dp_mod);
            // Bernstein-Lange heavy-basin selection: sample 3*m_j chains and retain the m_j
            // distinct DPs with highest hit count (largest basins of attraction).
            let mut pool: HashMap<u64, (u64, u64)> = HashMap::with_capacity(m_j * 4);
            let sample_chains = (m_j as u64) * 4;
            for _ in 0..sample_chains {
                start_pt = curve.add(start_pt, jump_pt, &mut offline_ops);
                start_k = add_mod(start_k, jump_s, curve.n);
                if let Some((dp_pt, delta)) =
                    walk.walk_to_dp(curve, start_pt, max_steps, &mut offline_ops)
                {
                    let k_end = add_mod(start_k, delta, curve.n);
                    let key = dp_pt.pack();
                    match pool.entry(key) {
                        Entry::Vacant(e) => {
                            e.insert((k_end, 1));
                        }
                        Entry::Occupied(mut e) => {
                            e.get_mut().1 += 1;
                            offline_merges += 1;
                        }
                    }
                }
            }
            let mut entries: Vec<(u64, u64, u64)> = pool
                .into_iter()
                .map(|(k, (k_end, cnt))| (cnt, k, k_end))
                .collect();
            entries.sort_unstable_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
            entries.truncate(m_j);
            let mut tbl: HashMap<u64, u64> = HashMap::with_capacity(m_j * 2);
            for (_, key, k_end) in entries {
                tbl.insert(key, k_end);
            }
            walks.push(walk);
            tables.push(tbl);
        }

        let storage_s: usize = tables.iter().map(HashMap::len).sum();
        Self {
            walks,
            tables,
            storage_s,
            offline_ops,
            offline_merges,
            dp_mod,
        }
    }

    pub fn solve(&self, curve: &Curve, q: Point, seed: u64) -> SolveStats {
        let t0 = Instant::now();
        let mut rng = SplitMix64::new(seed);
        let mut ops = OpCounter::default();
        let max_steps = self.dp_mod * 6 + 6;

        let mut cur_q = q;
        let mut rerand_off = 0u64;
        let mut passes = 0u64;

        let step_r = rng.range_u64(1, curve.n);
        let step_r_pt = curve.scalar_mul_nocount(step_r, curve.g);

        loop {
            passes += 1;
            for (walk, tbl) in self.walks.iter().zip(self.tables.iter()) {
                if let Some((dp_pt, delta)) = walk.walk_to_dp(curve, cur_q, max_steps, &mut ops) {
                    if let Some(&k_end) = tbl.get(&dp_pt.pack()) {
                        let total_off = add_mod(rerand_off, delta, curve.n);
                        let k_rec = sub_mod(k_end, total_off, curve.n);
                        let verified = curve.verify_dlog(k_rec, q);
                        return SolveStats {
                            k_rec,
                            verified,
                            direct_hit: passes == 1,
                            passes,
                            ops,
                            wall_ns: t0.elapsed().as_nanos() as u64,
                        };
                    }
                }
            }
            cur_q = curve.add(cur_q, step_r_pt, &mut ops);
            rerand_off = add_mod(rerand_off, step_r, curve.n);
        }
    }
}

/// Strategy 2: Additive-Walk Oechslin K=2 Colored DP-Rainbow Table.
#[derive(Clone, Debug)]
pub struct RainbowDpTable {
    walk0: WalkSpec,
    walk1: WalkSpec,
    table: HashMap<u64, u64>,
    pub storage_s: usize,
    pub offline_ops: OpCounter,
    pub offline_merges: u64,
    pub dp_mod: u64,
}

impl RainbowDpTable {
    pub fn build(curve: &Curve, target_s: usize, scale: f64, seed: u64) -> Self {
        let mut rng = SplitMix64::new(seed);
        let eff_s = target_s.max(2);
        // K=2 colors share all S chains -> segment length scales as sqrt(N / (2 S)).
        let dp_mod =
            ((0.80 * scale * ((curve.n as f64) / (2.0 * (eff_s as f64))).sqrt()).floor() as u64)
                .max(2);
        let max_steps = dp_mod * 6 + 6;

        let walk0 = WalkSpec::new(curve, &mut rng, dp_mod);
        let walk1 = WalkSpec::new(curve, &mut rng, dp_mod);
        let mut offline_ops = OpCounter::default();
        let mut offline_merges = 0u64;

        let mut start_k = rng.range_u64(1, curve.n);
        let mut start_pt = curve.scalar_mul_nocount(start_k, curve.g);
        let jump_s = rng.range_u64(1, curve.n);
        let jump_pt = curve.scalar_mul_nocount(jump_s, curve.g);

        // Bernstein-Lange heavy-basin selection for K=2 DP-Rainbow: sample 3*eff_s chains
        // and retain the eff_s final endpoints with highest hit count.
        let mut pool: HashMap<u64, (u64, u64)> = HashMap::with_capacity(eff_s * 4);
        let sample_chains = (eff_s as u64) * 4;
        for _ in 0..sample_chains {
            start_pt = curve.add(start_pt, jump_pt, &mut offline_ops);
            start_k = add_mod(start_k, jump_s, curve.n);
            if let Some((mid_pt, d0)) = walk0.walk_to_dp(curve, start_pt, max_steps, &mut offline_ops)
            {
                if let Some((end_pt, d1)) =
                    walk1.walk_to_dp(curve, mid_pt, max_steps, &mut offline_ops)
                {
                    let k_end = add_mod(add_mod(start_k, d0, curve.n), d1, curve.n);
                    let key = end_pt.pack();
                    match pool.entry(key) {
                        Entry::Vacant(e) => {
                            e.insert((k_end, 1));
                        }
                        Entry::Occupied(mut e) => {
                            e.get_mut().1 += 1;
                            offline_merges += 1;
                        }
                    }
                }
            }
        }
        let mut entries: Vec<(u64, u64, u64)> = pool
            .into_iter()
            .map(|(k, (k_end, cnt))| (cnt, k, k_end))
            .collect();
        entries.sort_unstable_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
        entries.truncate(eff_s);
        let mut table: HashMap<u64, u64> = HashMap::with_capacity(eff_s * 2);
        for (_, key, k_end) in entries {
            table.insert(key, k_end);
        }

        let storage_s = table.len();
        Self {
            walk0,
            walk1,
            table,
            storage_s,
            offline_ops,
            offline_merges,
            dp_mod,
        }
    }

    pub fn solve(&self, curve: &Curve, q: Point, seed: u64) -> SolveStats {
        let t0 = Instant::now();
        let mut rng = SplitMix64::new(seed);
        let mut ops = OpCounter::default();
        let max_steps = self.dp_mod * 6 + 6;

        let mut cur_q = q;
        let mut rerand_off = 0u64;
        let mut passes = 0u64;

        let step_r = rng.range_u64(1, curve.n);
        let step_r_pt = curve.scalar_mul_nocount(step_r, curve.g);

        loop {
            passes += 1;
            // Color 1 lookup (1 DP segment)
            if let Some((end_pt, d1)) = self.walk1.walk_to_dp(curve, cur_q, max_steps, &mut ops) {
                if let Some(&k_end) = self.table.get(&end_pt.pack()) {
                    let total_off = add_mod(rerand_off, d1, curve.n);
                    let k_rec = sub_mod(k_end, total_off, curve.n);
                    let verified = curve.verify_dlog(k_rec, q);
                    return SolveStats {
                        k_rec,
                        verified,
                        direct_hit: passes == 1,
                        passes,
                        ops,
                        wall_ns: t0.elapsed().as_nanos() as u64,
                    };
                }
            }
            // Color 0 lookup (Color 0 -> DP0 -> Color 1 -> DP1)
            if let Some((mid_pt, d0)) = self.walk0.walk_to_dp(curve, cur_q, max_steps, &mut ops) {
                if let Some((end_pt, d1)) =
                    self.walk1.walk_to_dp(curve, mid_pt, max_steps, &mut ops)
                {
                    if let Some(&k_end) = self.table.get(&end_pt.pack()) {
                        let total_off =
                            add_mod(add_mod(rerand_off, d0, curve.n), d1, curve.n);
                        let k_rec = sub_mod(k_end, total_off, curve.n);
                        let verified = curve.verify_dlog(k_rec, q);
                        return SolveStats {
                            k_rec,
                            verified,
                            direct_hit: passes == 1,
                            passes,
                            ops,
                            wall_ns: t0.elapsed().as_nanos() as u64,
                        };
                    }
                }
            }
            cur_q = curve.add(cur_q, step_r_pt, &mut ops);
            rerand_off = add_mod(rerand_off, step_r, curve.n);
        }
    }
}

/// Strategy 3: Precomputed BSGS Baby-Step Table of size S.
#[derive(Clone, Debug)]
pub struct BsgsPrecompTable {
    baby: HashMap<u64, u64>,
    neg_sg: Point,
    pub storage_s: usize,
    pub offline_ops: OpCounter,
}

impl BsgsPrecompTable {
    pub fn build(curve: &Curve, target_s: usize) -> Self {
        let s = target_s.max(1).min((curve.n - 1) as usize);
        let mut baby = HashMap::with_capacity(s * 2);
        let mut offline_ops = OpCounter::default();
        let mut cur = Point::INF;
        for i in 0..(s as u64) {
            baby.insert(cur.pack(), i);
            cur = curve.add(cur, curve.g, &mut offline_ops);
        }
        let neg_sg = curve.neg(cur);
        Self {
            baby,
            neg_sg,
            storage_s: s,
            offline_ops,
        }
    }

    pub fn solve(&self, curve: &Curve, q: Point) -> SolveStats {
        let t0 = Instant::now();
        let mut ops = OpCounter::default();
        let mut cur = q;
        let s = self.storage_s as u64;
        let max_j = curve.n / s + 2;
        for j in 0..=max_j {
            if let Some(&i) = self.baby.get(&cur.pack()) {
                let k_rec = (j * s + i) % curve.n;
                let verified = curve.verify_dlog(k_rec, q);
                return SolveStats {
                    k_rec,
                    verified,
                    direct_hit: true,
                    passes: 1,
                    ops,
                    wall_ns: t0.elapsed().as_nanos() as u64,
                };
            }
            cur = curve.add(cur, self.neg_sg, &mut ops);
        }
        panic!("BSGS failed to find discrete log");
    }
}

/// Strategy 4: Coordinate-Biased Globally Smallest-x Index Table of size S.
/// Precomputes the exact S points on E(F_p) with globally smallest affine x-coordinate!
#[derive(Clone, Debug)]
pub struct SmallXIndexTable {
    table: HashMap<u64, u64>,
    pub b_max: u64,
    pub storage_s: usize,
    pub offline_ops: OpCounter,
}

impl SmallXIndexTable {
    pub fn build_all_curves_points(curve: &Curve) -> (Vec<(u64, u64, u64)>, OpCounter) {
        let mut offline_ops = OpCounter::default();
        let mut pts = Vec::with_capacity((curve.n - 1) as usize);
        let mut cur = curve.g;
        for k in 1..curve.n {
            pts.push((cur.x, cur.pack(), k));
            if k + 1 < curve.n {
                cur = curve.add(cur, curve.g, &mut offline_ops);
            }
        }
        (pts, offline_ops)
    }

    pub fn from_precomputed_scan(
        pts: &[(u64, u64, u64)],
        scan_ops: OpCounter,
        target_s: usize,
    ) -> Self {
        let s = target_s.max(1).min(pts.len());
        // Max-heap of size s on x-coordinate to extract exact s globally smallest-x points.
        let mut heap: BinaryHeap<(u64, u64, u64)> = BinaryHeap::with_capacity(s + 1);
        for &(x, packed, k) in pts {
            if heap.len() < s {
                heap.push((x, packed, k));
            } else if let Some(&(top_x, _, _)) = heap.peek() {
                if x < top_x {
                    heap.pop();
                    heap.push((x, packed, k));
                }
            }
        }
        let mut b_max = 0u64;
        let mut table = HashMap::with_capacity(s * 2);
        for (x, packed, k) in heap {
            if x > b_max {
                b_max = x;
            }
            table.insert(packed, k);
        }
        let storage_s = table.len();
        Self {
            table,
            b_max,
            storage_s,
            offline_ops: scan_ops,
        }
    }

    pub fn solve(&self, curve: &Curve, q: Point, seed: u64) -> SolveStats {
        let t0 = Instant::now();
        let mut rng = SplitMix64::new(seed);
        let mut ops = OpCounter::default();
        // Random stride walk Q + j * [step]G (guarantees visiting all N points).
        let stride = rng.range_u64(1, curve.n);
        let stride_pt = curve.scalar_mul_nocount(stride, curve.g);
        let mut cur = q;
        let mut delta = 0u64;
        for _ in 0..curve.n {
            if !cur.inf && cur.x <= self.b_max {
                if let Some(&k_hit) = self.table.get(&cur.pack()) {
                    let k_rec = sub_mod(k_hit, delta, curve.n);
                    let verified = curve.verify_dlog(k_rec, q);
                    return SolveStats {
                        k_rec,
                        verified,
                        direct_hit: true,
                        passes: 1,
                        ops,
                        wall_ns: t0.elapsed().as_nanos() as u64,
                    };
                }
            }
            cur = curve.add(cur, stride_pt, &mut ops);
            delta = add_mod(delta, stride, curve.n);
        }
        panic!("SmallXIndexTable failed to find discrete log");
    }
}

/// Cold Single-Target Baseline: Live W=16 Cycle-Free <-1>-Negation Pollard Rho with DPs.
pub fn cold_neg_rho_w16(curve: &Curve, q: Point, walk_width: usize, seed: u64) -> SolveStats {
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut ops = OpCounter::default();
    let w = walk_width.max(1);

    let mut step_a = [0u64; 32];
    let mut step_b = [0u64; 32];
    let mut step_pt = [Point::INF; 32];
    for i in 0..32 {
        let sa = rng.range_u64(1, curve.n);
        let sb = rng.range_u64(1, curve.n);
        step_a[i] = sa;
        step_b[i] = sb;
        let p1 = curve.scalar_mul_nocount(sa, curve.g);
        let p2 = curve.scalar_mul_nocount(sb, q);
        let mut dummy = OpCounter::default();
        step_pt[i] = curve.add(p1, p2, &mut dummy);
    }

    let dp_mod = (((curve.n as f64).sqrt() / (8.0 * (w as f64))).floor() as u64).max(2);
    let dp_salt = rng.next_u64();
    let walk_salt = rng.next_u64();
    let max_trail = dp_mod * 16 + 32;

    let mut dp_table: HashMap<u64, (u64, u64)> = HashMap::new();

    #[derive(Clone, Copy)]
    struct Walker {
        pt: Point,
        prev_x: u64,
        a: u64,
        b: u64,
        len: u64,
    }

    let spawn = |rng: &mut SplitMix64| -> Walker {
        let a = rng.range_u64(1, curve.n);
        let b = rng.range_u64(1, curve.n);
        let p1 = curve.scalar_mul_nocount(a, curve.g);
        let p2 = curve.scalar_mul_nocount(b, q);
        let mut dummy = OpCounter::default();
        let raw = curve.add(p1, p2, &mut dummy);
        let (pt, neg) = curve.canon(raw);
        let (a, b) = if neg {
            (sub_mod(0, a, curve.n), sub_mod(0, b, curve.n))
        } else {
            (a, b)
        };
        Walker {
            pt,
            prev_x: u64::MAX,
            a,
            b,
            len: 0,
        }
    };

    let mut walkers: Vec<Walker> = (0..w).map(|_| spawn(&mut rng)).collect();

    loop {
        for wk in &mut walkers {
            let mut idx = if wk.pt.inf {
                0usize
            } else {
                (mix64(wk.pt.x ^ walk_salt) & 31) as usize
            };
            let mut raw = curve.add(wk.pt, step_pt[idx], &mut ops);
            let (mut nxt, mut neg) = curve.canon(raw);
            // 1-step short-cycle escape for <-1> walks
            if !nxt.inf && nxt.x == wk.prev_x {
                idx = (idx + 1) & 31;
                raw = curve.add(wk.pt, step_pt[idx], &mut ops);
                let res = curve.canon(raw);
                nxt = res.0;
                neg = res.1;
            }
            let mut na = add_mod(wk.a, step_a[idx], curve.n);
            let mut nb = add_mod(wk.b, step_b[idx], curve.n);
            if neg {
                na = sub_mod(0, na, curve.n);
                nb = sub_mod(0, nb, curve.n);
            }
            wk.prev_x = wk.pt.x;
            wk.pt = nxt;
            wk.a = na;
            wk.b = nb;
            wk.len += 1;

            if !wk.pt.inf && mix64(wk.pt.x ^ dp_salt).is_multiple_of(dp_mod) {
                if let Some(&(a0, b0)) = dp_table.get(&wk.pt.x) {
                    if b0 != wk.b {
                        let num = sub_mod(wk.a, a0, curve.n);
                        let den = sub_mod(b0, wk.b, curve.n);
                        if let Some(inv) = inv_mod(den, curve.n) {
                            let k_rec = mul_mod(num, inv, curve.n);
                            if curve.verify_dlog(k_rec, q) {
                                return SolveStats {
                                    k_rec,
                                    verified: true,
                                    direct_hit: true,
                                    passes: 1,
                                    ops,
                                    wall_ns: t0.elapsed().as_nanos() as u64,
                                };
                            }
                        }
                    }
                    *wk = spawn(&mut rng);
                } else {
                    dp_table.insert(wk.pt.x, (wk.a, wk.b));
                    wk.len = 0;
                }
            } else if wk.len >= max_trail {
                *wk = spawn(&mut rng);
            }
        }
    }
}

/// Signed Union-Find for Live L-Target Kuhn-Struik <-1>-Pollard Rho.
/// Maintains k_i = rel_sign[i] * k_{parent[i]} + rel_off[i] (mod N).
struct SignedUnionFind {
    n_mod: u64,
    parent: Vec<usize>,
    rel_sign: Vec<i8>,
    rel_off: Vec<u64>,
    members: Vec<Vec<usize>>,
    known_k: Vec<Option<u64>>,
    solved_count: usize,
}

impl SignedUnionFind {
    fn new(l: usize, n_mod: u64) -> Self {
        Self {
            n_mod,
            parent: (0..l).collect(),
            rel_sign: vec![1i8; l],
            rel_off: vec![0u64; l],
            members: (0..l).map(|i| vec![i]).collect(),
            known_k: vec![None; l],
            solved_count: 0,
        }
    }

    fn find(&mut self, i: usize) -> (usize, i8, u64) {
        if self.parent[i] == i {
            return (i, 1, 0);
        }
        let p = self.parent[i];
        let (r, ps, po) = self.find(p);
        let s = self.rel_sign[i] * ps;
        let off = if self.rel_sign[i] == 1 {
            add_mod(po, self.rel_off[i], self.n_mod)
        } else {
            sub_mod(self.rel_off[i], po, self.n_mod)
        };
        self.parent[i] = r;
        self.rel_sign[i] = s;
        self.rel_off[i] = off;
        (r, s, off)
    }

    fn solve_root(&mut self, root: usize, k_root: u64) {
        if self.known_k[root].is_some() {
            return;
        }
        let mems = self.members[root].clone();
        for u in mems {
            let (_, s, off) = self.find(u);
            if self.known_k[u].is_none() {
                let ku = if s == 1 {
                    add_mod(k_root, off, self.n_mod)
                } else {
                    sub_mod(off, k_root, self.n_mod)
                };
                self.known_k[u] = Some(ku);
                self.solved_count += 1;
            }
        }
    }

    /// Process collision: [a1]G + s1 * Q_{t1} == [a2]G + s2 * Q_{t2}, with s1, s2 in {-1, +1}.
    fn add_relation(&mut self, t1: usize, s1: i8, a1: u64, t2: usize, s2: i8, a2: u64) {
        let (r1, fs1, fd1) = self.find(t1);
        let (r2, fs2, fd2) = self.find(t2);
        // Equation: s1 * k_{t1} - s2 * k_{t2} = a2 - a1 (mod N)
        // Substitute k_{t1} = fs1*k_{r1} + fd1, k_{t2} = fs2*k_{r2} + fd2:
        // (s1*fs1)*k_{r1} - (s2*fs2)*k_{r2} = (a2 - a1) - s1*fd1 + s2*fd2 (mod N).
        let c1 = s1 * fs1;
        let c2 = s2 * fs2;
        let mut rhs = sub_mod(a2, a1, self.n_mod);
        if s1 == 1 {
            rhs = sub_mod(rhs, fd1, self.n_mod);
        } else {
            rhs = add_mod(rhs, fd1, self.n_mod);
        }
        if s2 == 1 {
            rhs = add_mod(rhs, fd2, self.n_mod);
        } else {
            rhs = sub_mod(rhs, fd2, self.n_mod);
        }

        if r1 == r2 {
            if self.known_k[r1].is_some() || c1 == c2 {
                return;
            }
            // (c1 - c2) * k_{r1} = rhs; c1 - c2 is +2 or -2.
            let coeff = if c1 > c2 { 2 } else { self.n_mod - 2 };
            let inv = inv_mod(coeff, self.n_mod).expect("odd prime order N");
            let k_r1 = mul_mod(rhs, inv, self.n_mod);
            self.solve_root(r1, k_r1);
            return;
        }

        match (self.known_k[r1], self.known_k[r2]) {
            (Some(_), Some(_)) => {}
            (Some(kr1), None) => {
                // c1 * kr1 - c2 * kr2 = rhs => c2 * kr2 = c1 * kr1 - rhs
                let term = if c1 == 1 { kr1 } else { sub_mod(0, kr1, self.n_mod) };
                let val = sub_mod(term, rhs, self.n_mod);
                let kr2 = if c2 == 1 { val } else { sub_mod(0, val, self.n_mod) };
                self.solve_root(r2, kr2);
            }
            (None, Some(kr2)) => {
                // c1 * kr1 = c2 * kr2 + rhs
                let term = if c2 == 1 { kr2 } else { sub_mod(0, kr2, self.n_mod) };
                let val = add_mod(term, rhs, self.n_mod);
                let kr1 = if c1 == 1 { val } else { sub_mod(0, val, self.n_mod) };
                self.solve_root(r1, kr1);
            }
            (None, None) => {
                // Merge smaller component into larger:
                if self.members[r1].len() <= self.members[r2].len() {
                    // k_{r1} = (c1*c2)*k_{r2} + (c1*rhs)
                    let sign = c1 * c2;
                    let off = if c1 == 1 {
                        rhs
                    } else {
                        sub_mod(0, rhs, self.n_mod)
                    };
                    self.parent[r1] = r2;
                    self.rel_sign[r1] = sign;
                    self.rel_off[r1] = off;
                    let moved = std::mem::take(&mut self.members[r1]);
                    self.members[r2].extend(moved);
                } else {
                    // c2 * k_{r2} = c1 * k_{r1} - rhs => k_{r2} = (c1*c2)*k_{r1} - c2*rhs
                    let sign = c1 * c2;
                    let off = if c2 == 1 {
                        sub_mod(0, rhs, self.n_mod)
                    } else {
                        rhs
                    };
                    self.parent[r2] = r1;
                    self.rel_sign[r2] = sign;
                    self.rel_off[r2] = off;
                    let moved = std::mem::take(&mut self.members[r2]);
                    self.members[r1].extend(moved);
                }
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct MultiTargetStats {
    pub l_targets: usize,
    pub verified_count: usize,
    pub total_ops: OpCounter,
    pub peak_dp_entries: usize,
    pub wall_ns: u64,
}

/// Live L-Target Kuhn-Struik <-1>-Pollard Rho using pure G-step walks + Signed Union-Find.
pub fn kuhn_struik_neg_rho(
    curve: &Curve,
    targets: &[Point],
    walk_width: usize,
    seed: u64,
) -> MultiTargetStats {
    let t0 = Instant::now();
    let l = targets.len();
    assert!(l >= 1);
    if l == 1 {
        let st = cold_neg_rho_w16(curve, targets[0], walk_width, seed);
        return MultiTargetStats {
            l_targets: 1,
            verified_count: usize::from(st.verified),
            total_ops: st.ops,
            peak_dp_entries: 1,
            wall_ns: st.wall_ns,
        };
    }

    let mut rng = SplitMix64::new(seed);
    let mut ops = OpCounter::default();
    let w = walk_width.max(1);

    let mut step_s = [0u64; 32];
    let mut step_pt = [Point::INF; 32];
    for i in 0..32 {
        let s = rng.range_u64(1, curve.n);
        step_s[i] = s;
        step_pt[i] = curve.scalar_mul_nocount(s, curve.g);
    }

    let dp_mod = ((((curve.n as f64) / (l as f64)).sqrt() / 6.0).floor() as u64).max(2);
    let dp_salt = rng.next_u64();
    let walk_salt = rng.next_u64();
    let max_trail = dp_mod * 16 + 32;

    let mut uf = SignedUnionFind::new(l, curve.n);
    let mut dp_table: HashMap<u64, (u64, i8, usize)> = HashMap::new();

    #[derive(Clone, Copy)]
    struct KsWalker {
        pt: Point,
        prev_x: u64,
        a: u64,
        sign: i8,
        tid: usize,
        len: u64,
    }

    let mut rr_cursor = 0usize;
    let next_unsolved = |uf: &SignedUnionFind, cursor: &mut usize| -> usize {
        for _ in 0..l {
            let idx = *cursor % l;
            *cursor += 1;
            if uf.known_k[idx].is_none() {
                return idx;
            }
        }
        0
    };

    let spawn = |rng: &mut SplitMix64, uf: &SignedUnionFind, cursor: &mut usize| -> KsWalker {
        let tid = next_unsolved(uf, cursor);
        let a = rng.range_u64(1, curve.n);
        let ag = curve.scalar_mul_nocount(a, curve.g);
        let mut dummy = OpCounter::default();
        let raw = curve.add(ag, targets[tid], &mut dummy);
        let (pt, neg) = curve.canon(raw);
        let (a, sign) = if neg {
            (sub_mod(0, a, curve.n), -1i8)
        } else {
            (a, 1i8)
        };
        KsWalker {
            pt,
            prev_x: u64::MAX,
            a,
            sign,
            tid,
            len: 0,
        }
    };

    let mut walkers: Vec<KsWalker> = (0..w)
        .map(|_| spawn(&mut rng, &uf, &mut rr_cursor))
        .collect();

    while uf.solved_count < l {
        for wk in &mut walkers {
            if uf.solved_count >= l {
                break;
            }
            if uf.known_k[wk.tid].is_some() {
                *wk = spawn(&mut rng, &uf, &mut rr_cursor);
                continue;
            }
            let mut idx = if wk.pt.inf {
                0usize
            } else {
                (mix64(wk.pt.x ^ walk_salt) & 31) as usize
            };
            let mut raw = curve.add(wk.pt, step_pt[idx], &mut ops);
            let (mut nxt, mut neg) = curve.canon(raw);
            if !nxt.inf && nxt.x == wk.prev_x {
                idx = (idx + 1) & 31;
                raw = curve.add(wk.pt, step_pt[idx], &mut ops);
                let res = curve.canon(raw);
                nxt = res.0;
                neg = res.1;
            }
            let mut na = add_mod(wk.a, step_s[idx], curve.n);
            let mut ns = wk.sign;
            if neg {
                na = sub_mod(0, na, curve.n);
                ns = -ns;
            }
            wk.prev_x = wk.pt.x;
            wk.pt = nxt;
            wk.a = na;
            wk.sign = ns;
            wk.len += 1;

            if !wk.pt.inf && mix64(wk.pt.x ^ dp_salt).is_multiple_of(dp_mod) {
                if let Some(&(a0, s0, t0)) = dp_table.get(&wk.pt.x) {
                    uf.add_relation(wk.tid, wk.sign, wk.a, t0, s0, a0);
                    *wk = spawn(&mut rng, &uf, &mut rr_cursor);
                } else {
                    dp_table.insert(wk.pt.x, (wk.a, wk.sign, wk.tid));
                    // Restart on next unsolved target so all L targets seed the DP table evenly.
                    *wk = spawn(&mut rng, &uf, &mut rr_cursor);
                }
            } else if wk.len >= max_trail {
                *wk = spawn(&mut rng, &uf, &mut rr_cursor);
            }
        }
    }

    let mut verified_count = 0usize;
    for (i, &q) in targets.iter().enumerate() {
        if let Some(k) = uf.known_k[i] {
            if curve.verify_dlog(k, q) {
                verified_count += 1;
            }
        }
    }
    assert_eq!(verified_count, l, "Kuhn-Struik verification mismatch");

    MultiTargetStats {
        l_targets: l,
        verified_count,
        total_ops: ops,
        peak_dp_entries: dp_table.len(),
        wall_ns: t0.elapsed().as_nanos() as u64,
    }
}

/// Ordinary Least Squares slope with 95% confidence interval (normal/t approximation).
#[derive(Clone, Debug)]
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    assert!(n >= 3);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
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
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let err = y - (intercept + slope * x);
        sse += err * err;
    }
    let r2 = if syy > 0.0 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let df = (n - 2) as f64;
    let se_slope = if sxx > 0.0 && df > 0.0 {
        (sse / (df * sxx)).sqrt()
    } else {
        0.0
    };
    let t_crit = if n <= 5 {
        3.182
    } else if n <= 10 {
        2.306
    } else if n <= 20 {
        2.101
    } else {
        2.042
    };
    OlsFit {
        n,
        slope,
        intercept,
        r2,
        ci95_low: slope - t_crit * se_slope,
        ci95_high: slope + t_crit * se_slope,
    }
}

/// Keep a small helper to prevent unused Reverse import warning while verifying ordering.
pub fn top_k_smallest(vals: &[u64], k: usize) -> Vec<u64> {
    let mut h: BinaryHeap<Reverse<u64>> = vals.iter().copied().map(Reverse).collect();
    let mut out = Vec::with_capacity(k.min(vals.len()));
    while out.len() < k {
        if let Some(Reverse(v)) = h.pop() {
            out.push(v);
        } else {
            break;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_curve_generation_and_group_law() {
        let curves = generate_prime_order_curves(&[12, 13, 14, 15], 202612257799);
        assert_eq!(curves.len(), 4);
        for c in &curves {
            assert!(is_prime(c.p));
            assert!(is_prime(c.n));
            assert_ne!(c.p, c.n);
            assert!(c.is_on_curve(c.g));
            assert!(c.scalar_mul_nocount(c.n, c.g).inf);
            let p5 = c.scalar_mul_nocount(5, c.g);
            let p7 = c.scalar_mul_nocount(7, c.g);
            let p12 = c.scalar_mul_nocount(12, c.g);
            let mut cnt = OpCounter::default();
            assert_eq!(c.add(p5, p7, &mut cnt), p12);
        }
    }

    #[test]
    fn test_all_four_precomp_strategies_and_rho_exact() {
        let curves = generate_prime_order_curves(&[13, 14], 202612257788);
        let mut rng = SplitMix64::new(999_111);
        for c in &curves {
            let s = ((c.n as f64).cbrt().ceil() as usize).max(4);
            let hellman = HellmanDpTable::build(c, s, 4, 1.35, rng.next_u64());
            let rainbow = RainbowDpTable::build(c, s, 1.35, rng.next_u64());
            let bsgs = BsgsPrecompTable::build(c, s);
            let (scan_pts, scan_ops) = SmallXIndexTable::build_all_curves_points(c);
            let small_x = SmallXIndexTable::from_precomputed_scan(&scan_pts, scan_ops, s);

            for _ in 0..4 {
                let k = rng.range_u64(1, c.n);
                let q = c.scalar_mul_nocount(k, c.g);
                let r_h = hellman.solve(c, q, rng.next_u64());
                let r_r = rainbow.solve(c, q, rng.next_u64());
                let r_b = bsgs.solve(c, q);
                let r_x = small_x.solve(c, q, rng.next_u64());
                let r_rho = cold_neg_rho_w16(c, q, 16, rng.next_u64());
                assert!(r_h.verified && r_h.k_rec == k);
                assert!(r_r.verified && r_r.k_rec == k);
                assert!(r_b.verified && r_b.k_rec == k);
                assert!(r_x.verified && r_x.k_rec == k);
                assert!(r_rho.verified && r_rho.k_rec == k);
            }
        }
    }

    #[test]
    fn test_kuhn_struik_multitarget_exact() {
        let curves = generate_prime_order_curves(&[14], 202612257777);
        let c = &curves[0];
        let mut rng = SplitMix64::new(777_333);
        for &l in &[1usize, 4, 16, 64] {
            let targets: Vec<Point> = (0..l)
                .map(|_| {
                    let k = rng.range_u64(1, c.n);
                    c.scalar_mul_nocount(k, c.g)
                })
                .collect();
            let ks = kuhn_struik_neg_rho(c, &targets, 16, rng.next_u64());
            assert_eq!(ks.verified_count, l);
            assert!(ks.total_ops.group_ops > 0);
        }
    }

    #[test]
    fn test_ols_fit_exact_line() {
        let xs = [1.0, 2.0, 3.0, 4.0, 5.0];
        let ys = [2.5, 3.0, 3.5, 4.0, 4.5];
        let f = ols_fit(&xs, &ys);
        assert!((f.slope - 0.5).abs() < 1e-12);
        assert!((f.intercept - 2.0).abs() < 1e-12);
        assert!((f.r2 - 1.0).abs() < 1e-12);
    }

    #[test]
    fn test_top_k_smallest_helper() {
        assert_eq!(top_k_smallest(&[9, 2, 7, 1, 5], 3), vec![1, 2, 5]);
    }
}
