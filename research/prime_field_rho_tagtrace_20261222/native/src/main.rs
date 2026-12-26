#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::env;
use std::time::Instant;

const R_STEPS: usize = 32;
const R_MASK: usize = R_STEPS - 1;
const SYNC_INTERVAL: usize = 8;
const TAG_TABLE_SIZE: usize = 4096;
const TAG_TABLE_MASK: usize = TAG_TABLE_SIZE - 1;

#[derive(Clone, Copy, Debug)]
struct Curve {
    name: &'static str,
    p: u64,
    bits: u32,
    a: u64,
    #[cfg_attr(not(test), allow(dead_code))]
    b: u64,
    n: u64,
    gx: u64,
    gy: u64,
    dp_bits: u32,
}

const CURVES: [Curve; 3] = [
    Curve {
        name: "p65537",
        p: 65537,
        bits: 17,
        a: 2,
        b: 25,
        n: 65371,
        gx: 2,
        gy: 13243,
        dp_bits: 4,
    },
    Curve {
        name: "p262147",
        p: 262147,
        bits: 19,
        a: 1,
        b: 6,
        n: 262111,
        gx: 2,
        gy: 4,
        dp_bits: 5,
    },
    Curve {
        name: "p1048583",
        p: 1048583,
        bits: 21,
        a: 2,
        b: 22,
        n: 1048799,
        gx: 1,
        gy: 1048578,
        dp_bits: 6,
    },
];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Method {
    PlainDpRho,
    TagTraceRAdding,
    BestOf2SharedPm,
}

impl Method {
    fn as_str(self) -> &'static str {
        match self {
            Method::PlainDpRho => "plain_dp_rho",
            Method::TagTraceRAdding => "tag_trace_r_adding",
            Method::BestOf2SharedPm => "best_of_2_shared_pm",
        }
    }

    fn parse(s: &str) -> Option<Self> {
        match s {
            "plain_dp_rho" => Some(Method::PlainDpRho),
            "tag_trace_r_adding" => Some(Method::TagTraceRAdding),
            "best_of_2_shared_pm" => Some(Method::BestOf2SharedPm),
            _ => None,
        }
    }
}

#[derive(Clone, Copy, Debug, Default)]
struct OpStats {
    steps: u64,
    f_mul: u64,
    f_sqr: u64,
    f_inv: u64,
    tag_lookups: u64,
    tag_hits: u64,
    tag_misses: u64,
    tag_recomputes: u64,
    recoveries: u64,
    reseeds: u64,
    doubling_escapes: u64,
}

impl OpStats {
    fn charged_ops(&self, inv_w: u64) -> u64 {
        self.f_mul
            + self.f_sqr
            + inv_w * self.f_inv
            + self.tag_lookups
            + self.tag_recomputes
    }

    fn add_assign(&mut self, other: &OpStats) {
        self.steps += other.steps;
        self.f_mul += other.f_mul;
        self.f_sqr += other.f_sqr;
        self.f_inv += other.f_inv;
        self.tag_lookups += other.tag_lookups;
        self.tag_hits += other.tag_hits;
        self.tag_misses += other.tag_misses;
        self.tag_recomputes += other.tag_recomputes;
        self.recoveries += other.recoveries;
        self.reseeds += other.reseeds;
        self.doubling_escapes += other.doubling_escapes;
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Point {
    Inf,
    Aff(u64, u64),
}

// Fast deterministic PRNG (splitmix64)
struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed)
    }
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }
    fn next_range(&mut self, m: u64) -> u64 {
        self.next_u64() % m
    }
}

#[inline]
fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

#[inline]
fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
fn fp_mul_raw(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

#[inline]
fn fp_mul(a: u64, b: u64, p: u64, stats: &mut OpStats) -> u64 {
    stats.f_mul += 1;
    fp_mul_raw(a, b, p)
}

#[inline]
fn fp_sqr(a: u64, p: u64, stats: &mut OpStats) -> u64 {
    stats.f_sqr += 1;
    fp_mul_raw(a, a, p)
}

#[cfg(test)]
fn fp_pow_raw(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul_raw(acc, base, p);
        }
        base = fp_mul_raw(base, base, p);
        exp >>= 1;
    }
    acc
}

fn fp_inv_raw(a: u64, p: u64) -> u64 {
    debug_assert!(a != 0 && a < p);
    // Extended Euclidean algorithm
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = a as i128;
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

#[inline]
fn fp_inv(a: u64, p: u64, stats: &mut OpStats) -> u64 {
    stats.f_inv += 1;
    fp_inv_raw(a, p)
}

/// Montgomery batch inversion over `vals[..k]`, writing inverses into `out[..k]`.
/// Entries equal to 0 are skipped (left as 0 in `out`).
/// Charges exact `f_mul` and `f_inv` to `stats`.
fn batch_inv(vals: &[u64], prefix: &mut [u64], out: &mut [u64], p: u64, stats: &mut OpStats) {
    let n = vals.len();
    if n == 0 {
        return;
    }
    let mut acc = 1u64;
    let mut active = 0usize;
    for i in 0..n {
        prefix[i] = acc;
        if vals[i] != 0 {
            if active == 0 {
                acc = vals[i];
            } else {
                acc = fp_mul(acc, vals[i], p, stats);
            }
            active += 1;
        }
    }
    if active == 0 {
        for v in out.iter_mut() {
            *v = 0;
        }
        return;
    }
    let mut inv_acc = fp_inv(acc, p, stats);
    let mut remaining = active;
    for i in (0..n).rev() {
        if vals[i] != 0 {
            if remaining == 1 {
                out[i] = inv_acc;
            } else {
                out[i] = fp_mul(inv_acc, prefix[i], p, stats);
                inv_acc = fp_mul(inv_acc, vals[i], p, stats);
            }
            remaining -= 1;
        } else {
            out[i] = 0;
        }
    }
}

fn mod_add(a: u64, b: u64, n: u64) -> u64 {
    let s = a + b;
    if s >= n { s - n } else { s }
}

fn mod_sub(a: u64, b: u64, n: u64) -> u64 {
    if a >= b { a - b } else { a + n - b }
}

fn mod_mul(a: u64, b: u64, n: u64) -> u64 {
    ((a as u128 * b as u128) % n as u128) as u64
}

#[cfg(test)]
fn ec_on_curve(c: &Curve, pt: Point) -> bool {
    match pt {
        Point::Inf => true,
        Point::Aff(x, y) => {
            if x >= c.p || y >= c.p {
                return false;
            }
            let lhs = fp_mul_raw(y, y, c.p);
            let x2 = fp_mul_raw(x, x, c.p);
            let x3 = fp_mul_raw(x2, x, c.p);
            let ax = fp_mul_raw(c.a, x, c.p);
            let rhs = fp_add(fp_add(x3, ax, c.p), c.b, c.p);
            lhs == rhs
        }
    }
}

fn ec_add_raw(c: &Curve, p1: Point, p2: Point) -> Point {
    let p = c.p;
    match (p1, p2) {
        (Point::Inf, q) => q,
        (q, Point::Inf) => q,
        (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
            if x1 == x2 {
                if y1 != y2 || y1 == 0 {
                    return Point::Inf;
                }
                let x1_2 = fp_mul_raw(x1, x1, p);
                let num = fp_add(fp_add(fp_add(x1_2, x1_2, p), x1_2, p), c.a, p);
                let den = fp_add(y1, y1, p);
                let lam = fp_mul_raw(num, fp_inv_raw(den, p), p);
                let x3 = fp_sub(fp_sub(fp_mul_raw(lam, lam, p), x1, p), x1, p);
                let y3 = fp_sub(fp_mul_raw(lam, fp_sub(x1, x3, p), p), y1, p);
                Point::Aff(x3, y3)
            } else {
                let num = fp_sub(y2, y1, p);
                let den = fp_sub(x2, x1, p);
                let lam = fp_mul_raw(num, fp_inv_raw(den, p), p);
                let x3 = fp_sub(fp_sub(fp_mul_raw(lam, lam, p), x1, p), x2, p);
                let y3 = fp_sub(fp_mul_raw(lam, fp_sub(x1, x3, p), p), y1, p);
                Point::Aff(x3, y3)
            }
        }
    }
}

fn ec_add_counted(c: &Curve, p1: Point, p2: Point, stats: &mut OpStats) -> Point {
    let p = c.p;
    match (p1, p2) {
        (Point::Inf, q) => q,
        (q, Point::Inf) => q,
        (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
            if x1 == x2 {
                if y1 != y2 || y1 == 0 {
                    return Point::Inf;
                }
                let x1_2 = fp_sqr(x1, p, stats);
                let num = fp_add(fp_add(fp_add(x1_2, x1_2, p), x1_2, p), c.a, p);
                let den = fp_add(y1, y1, p);
                let lam = fp_mul(num, fp_inv(den, p, stats), p, stats);
                let x3 = fp_sub(fp_sub(fp_sqr(lam, p, stats), x1, p), x1, p);
                let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p, stats), y1, p);
                Point::Aff(x3, y3)
            } else {
                let num = fp_sub(y2, y1, p);
                let den = fp_sub(x2, x1, p);
                let lam = fp_mul(num, fp_inv(den, p, stats), p, stats);
                let x3 = fp_sub(fp_sub(fp_sqr(lam, p, stats), x1, p), x2, p);
                let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p, stats), y1, p);
                Point::Aff(x3, y3)
            }
        }
    }
}

fn ec_mul_raw(c: &Curve, pt: Point, mut k: u64) -> Point {
    let mut acc = Point::Inf;
    let mut addend = pt;
    while k > 0 {
        if k & 1 == 1 {
            acc = ec_add_raw(c, acc, addend);
        }
        addend = ec_add_raw(c, addend, addend);
        k >>= 1;
    }
    acc
}

/// Mixed Jacobian addition: (x1, y1, z1) + (x2, y2, 1) -> (x3, y3, z3).
/// Returns (0, 0, 0) for point at infinity.
fn jac_add_mixed(
    c: &Curve,
    x1: u64,
    y1: u64,
    z1: u64,
    x2: u64,
    y2: u64,
    stats: &mut OpStats,
) -> (u64, u64, u64) {
    let p = c.p;
    if z1 == 0 {
        return (x2, y2, 1);
    }
    let z1z1 = fp_sqr(z1, p, stats);
    let u2 = fp_mul(x2, z1z1, p, stats);
    let z1z1z1 = fp_mul(z1, z1z1, p, stats);
    let s2 = fp_mul(y2, z1z1z1, p, stats);
    if u2 == x1 {
        if s2 == y1 && y1 != 0 {
            return jac_double(c, x1, y1, z1, stats);
        }
        return (0, 0, 0);
    }
    let h = fp_sub(u2, x1, p);
    let hh = fp_sqr(h, p, stats);
    let i = fp_add(fp_add(hh, hh, p), fp_add(hh, hh, p), p);
    let j = fp_mul(h, i, p, stats);
    let r_tmp = fp_sub(s2, y1, p);
    let r = fp_add(r_tmp, r_tmp, p);
    let v = fp_mul(x1, i, p, stats);
    let r2 = fp_sqr(r, p, stats);
    let two_v = fp_add(v, v, p);
    let x3 = fp_sub(fp_sub(r2, j, p), two_v, p);
    let y1j = fp_mul(y1, j, p, stats);
    let y3 = fp_sub(fp_mul(r, fp_sub(v, x3, p), p, stats), fp_add(y1j, y1j, p), p);
    let z3 = fp_mul(fp_add(z1, z1, p), h, p, stats);
    (x3, y3, z3)
}

fn jac_double(c: &Curve, x1: u64, y1: u64, z1: u64, stats: &mut OpStats) -> (u64, u64, u64) {
    let p = c.p;
    if z1 == 0 || y1 == 0 {
        return (0, 0, 0);
    }
    let xx = fp_sqr(x1, p, stats);
    let yy = fp_sqr(y1, p, stats);
    let yyyy = fp_sqr(yy, p, stats);
    let zz = fp_sqr(z1, p, stats);
    let zzzz = fp_sqr(zz, p, stats);
    let x1_plus_yy = fp_add(x1, yy, p);
    let s_tmp = fp_sub(fp_sub(fp_sqr(x1_plus_yy, p, stats), xx, p), yyyy, p);
    let s = fp_add(s_tmp, s_tmp, p);
    let m = fp_add(
        fp_add(fp_add(xx, xx, p), xx, p),
        fp_mul(c.a, zzzz, p, stats),
        p,
    );
    let x3 = fp_sub(fp_sqr(m, p, stats), fp_add(s, s, p), p);
    let eight_yyyy = fp_add(
        fp_add(fp_add(yyyy, yyyy, p), fp_add(yyyy, yyyy, p), p),
        fp_add(fp_add(yyyy, yyyy, p), fp_add(yyyy, yyyy, p), p),
        p,
    );
    let y3 = fp_sub(fp_mul(m, fp_sub(s, x3, p), p, stats), eight_yyyy, p);
    let z3 = fp_mul(fp_add(y1, y1, p), z1, p, stats);
    (x3, y3, z3)
}

#[derive(Clone, Copy)]
struct StepEntry {
    x: u64,
    y: u64,
    u: u64,
    v: u64,
}

fn build_step_table(c: &Curve, q: Point, rng: &mut Rng) -> [StepEntry; R_STEPS] {
    let g = Point::Aff(c.gx, c.gy);
    let mut table = [StepEntry { x: 0, y: 0, u: 0, v: 0 }; R_STEPS];
    for entry in table.iter_mut() {
        loop {
            let u = 1 + rng.next_range(c.n - 1);
            let v = 1 + rng.next_range(c.n - 1);
            let pt = ec_add_raw(c, ec_mul_raw(c, g, u), ec_mul_raw(c, q, v));
            if let Point::Aff(x, y) = pt {
                *entry = StepEntry { x, y, u, v };
                break;
            }
        }
    }
    table
}

#[inline]
fn branch_hash(x: u64) -> usize {
    ((x.wrapping_mul(0x9e3779b97f4a7c15) >> 32) as usize) & R_MASK
}

#[inline]
fn is_dp(x: u64, dp_mask: u64) -> bool {
    (x & dp_mask) == 0
}

/// Result of inserting a DP into the collision table.
enum DpInsert {
    Inserted,
    Recovered(u64),
    FruitlessCycle,
}

/// Record a DP `(x, y, a, b)` and attempt blind recovery of `k`.
/// Never touches the true secret `k`.
fn record_dp(
    table: &mut HashMap<u64, (u64, u64, u64)>,
    c: &Curve,
    x: u64,
    y: u64,
    a: u64,
    b: u64,
) -> DpInsert {
    if let Some(&(y0, a0, b0)) = table.get(&x) {
        let (a_eff, b_eff) = if y == y0 {
            (a, b)
        } else {
            (mod_sub(0, a, c.n), mod_sub(0, b, c.n))
        };
        let db = mod_sub(b_eff, b0, c.n);
        if db != 0 {
            let da = mod_sub(a0, a_eff, c.n);
            let k = mod_mul(da, fp_inv_raw(db, c.n), c.n);
            return DpInsert::Recovered(k);
        }
        DpInsert::FruitlessCycle
    } else {
        table.insert(x, (y, a, b));
        DpInsert::Inserted
    }
}

fn spawn_affine_walker(c: &Curve, q: Point, rng: &mut Rng) -> (u64, u64, u64, u64) {
    let g = Point::Aff(c.gx, c.gy);
    loop {
        let a = 1 + rng.next_range(c.n - 1);
        let b = 1 + rng.next_range(c.n - 1);
        if let Point::Aff(x, y) = ec_add_raw(c, ec_mul_raw(c, g, a), ec_mul_raw(c, q, b)) {
            return (x, y, a, b);
        }
    }
}

fn solve_plain_dp_rho(c: &Curve, q: Point, w: usize, seed: u64) -> (Option<u64>, OpStats) {
    let mut rng = Rng::new(seed);
    let steps = build_step_table(c, q, &mut rng);
    let dp_mask = (1u64 << c.dp_bits) - 1;
    let max_trail = 20u64 * (1u64 << c.dp_bits);
    let p = c.p;

    let mut xs = vec![0u64; w];
    let mut ys = vec![0u64; w];
    let mut a_s = vec![0u64; w];
    let mut b_s = vec![0u64; w];
    let mut trails = vec![0u64; w];
    for j in 0..w {
        let (x, y, a, b) = spawn_affine_walker(c, q, &mut rng);
        xs[j] = x;
        ys[j] = y;
        a_s[j] = a;
        b_s[j] = b;
    }

    let mut chosen = vec![0usize; w];
    let mut dens = vec![0u64; w];
    let mut prefix = vec![0u64; w];
    let mut invs = vec![0u64; w];
    let mut dp_table: HashMap<u64, (u64, u64, u64)> = HashMap::new();
    let mut stats = OpStats::default();

    let max_rounds = 500_000u64;
    for _ in 0..max_rounds {
        for j in 0..w {
            let idx = branch_hash(xs[j]);
            chosen[j] = idx;
            let d = fp_sub(steps[idx].x, xs[j], p);
            dens[j] = d;
        }
        batch_inv(&dens, &mut prefix, &mut invs, p, &mut stats);

        for j in 0..w {
            stats.steps += 1;
            let idx = chosen[j];
            let st = steps[idx];
            if dens[j] == 0 {
                stats.doubling_escapes += 1;
                let np = ec_add_counted(c, Point::Aff(xs[j], ys[j]), Point::Aff(st.x, st.y), &mut stats);
                if let Point::Aff(nx, ny) = np {
                    xs[j] = nx;
                    ys[j] = ny;
                    a_s[j] = mod_add(a_s[j], st.u, c.n);
                    b_s[j] = mod_add(b_s[j], st.v, c.n);
                } else {
                    let (nx, ny, na, nb) = spawn_affine_walker(c, q, &mut rng);
                    xs[j] = nx;
                    ys[j] = ny;
                    a_s[j] = na;
                    b_s[j] = nb;
                    trails[j] = 0;
                    stats.reseeds += 1;
                    continue;
                }
            } else {
                let num = fp_sub(st.y, ys[j], p);
                let lam = fp_mul(num, invs[j], p, &mut stats);
                let lam2 = fp_sqr(lam, p, &mut stats);
                let x3 = fp_sub(fp_sub(lam2, xs[j], p), st.x, p);
                let y3 = fp_sub(fp_mul(lam, fp_sub(xs[j], x3, p), p, &mut stats), ys[j], p);
                xs[j] = x3;
                ys[j] = y3;
                a_s[j] = mod_add(a_s[j], st.u, c.n);
                b_s[j] = mod_add(b_s[j], st.v, c.n);
            }

            trails[j] += 1;
            if is_dp(xs[j], dp_mask) {
                match record_dp(&mut dp_table, c, xs[j], ys[j], a_s[j], b_s[j]) {
                    DpInsert::Recovered(k) => return (Some(k), stats),
                    DpInsert::FruitlessCycle => {
                        let (nx, ny, na, nb) = spawn_affine_walker(c, q, &mut rng);
                        xs[j] = nx;
                        ys[j] = ny;
                        a_s[j] = na;
                        b_s[j] = nb;
                        trails[j] = 0;
                        stats.reseeds += 1;
                    }
                    DpInsert::Inserted => {
                        trails[j] = 0;
                    }
                }
            } else if trails[j] >= max_trail {
                let (nx, ny, na, nb) = spawn_affine_walker(c, q, &mut rng);
                xs[j] = nx;
                ys[j] = ny;
                a_s[j] = na;
                b_s[j] = nb;
                trails[j] = 0;
                stats.reseeds += 1;
            }
        }
    }
    (None, stats)
}

#[derive(Clone, Copy, Default)]
struct TagEntry {
    key: u64,
    branch: u8,
    valid: bool,
}

fn solve_tag_trace_r_adding(c: &Curve, q: Point, w: usize, seed: u64) -> (Option<u64>, OpStats) {
    let mut rng = Rng::new(seed);
    let steps = build_step_table(c, q, &mut rng);
    let dp_mask = (1u64 << c.dp_bits) - 1;
    let max_trail = 20u64 * (1u64 << c.dp_bits);
    let p = c.p;

    let mut xs = vec![0u64; w];
    let mut ys = vec![0u64; w];
    let mut zs = vec![1u64; w];
    let mut a_s = vec![0u64; w];
    let mut b_s = vec![0u64; w];
    let mut prev_br = vec![0usize; w];
    let mut trails = vec![0u64; w];
    for j in 0..w {
        let (x, y, a, b) = spawn_affine_walker(c, q, &mut rng);
        xs[j] = x;
        ys[j] = y;
        zs[j] = 1;
        a_s[j] = a;
        b_s[j] = b;
        prev_br[j] = branch_hash(x);
    }

    let mut tag_table = vec![TagEntry::default(); TAG_TABLE_SIZE];
    let mut prefix = vec![0u64; w];
    let mut invs = vec![0u64; w];
    let mut dp_table: HashMap<u64, (u64, u64, u64)> = HashMap::new();
    let mut stats = OpStats::default();

    let max_rounds = 500_000u64;
    for round in 0..max_rounds {
        for j in 0..w {
            stats.steps += 1;
            stats.tag_lookups += 1;
            let key = ((prev_br[j] as u64) << 16) ^ (xs[j] ^ zs[j]);
            let slot = (key.wrapping_mul(0x9e3779b97f4a7c15) >> 32) as usize & TAG_TABLE_MASK;
            let entry = tag_table[slot];
            let idx = if entry.valid && entry.key == key {
                stats.tag_hits += 1;
                entry.branch as usize
            } else {
                stats.tag_misses += 1;
                stats.tag_recomputes += 1;
                let fresh = branch_hash(xs[j] ^ zs[j].wrapping_mul(0x517cc1b727220a95));
                tag_table[slot] = TagEntry {
                    key,
                    branch: fresh as u8,
                    valid: true,
                };
                fresh
            };
            prev_br[j] = idx;
            let st = steps[idx];
            let (nx, ny, nz) = jac_add_mixed(c, xs[j], ys[j], zs[j], st.x, st.y, &mut stats);
            if nz == 0 {
                let (rx, ry, ra, rb) = spawn_affine_walker(c, q, &mut rng);
                xs[j] = rx;
                ys[j] = ry;
                zs[j] = 1;
                a_s[j] = ra;
                b_s[j] = rb;
                prev_br[j] = branch_hash(rx);
                trails[j] = 0;
                stats.reseeds += 1;
            } else {
                xs[j] = nx;
                ys[j] = ny;
                zs[j] = nz;
                a_s[j] = mod_add(a_s[j], st.u, c.n);
                b_s[j] = mod_add(b_s[j], st.v, c.n);
                trails[j] += 1;
            }
        }

        // Lazy-affine sync boundary: Montgomery batch recover affine (x, y) for DP checks
        if (round + 1) % SYNC_INTERVAL as u64 == 0 {
            batch_inv(&zs, &mut prefix, &mut invs, p, &mut stats);
            for j in 0..w {
                if zs[j] != 0 && zs[j] != 1 {
                    let zi = invs[j];
                    let zi2 = fp_sqr(zi, p, &mut stats);
                    let zi3 = fp_mul(zi2, zi, p, &mut stats);
                    xs[j] = fp_mul(xs[j], zi2, p, &mut stats);
                    ys[j] = fp_mul(ys[j], zi3, p, &mut stats);
                    zs[j] = 1;
                    stats.recoveries += 1;
                }
                if is_dp(xs[j], dp_mask) {
                    match record_dp(&mut dp_table, c, xs[j], ys[j], a_s[j], b_s[j]) {
                        DpInsert::Recovered(k) => return (Some(k), stats),
                        DpInsert::FruitlessCycle => {
                            let (rx, ry, ra, rb) = spawn_affine_walker(c, q, &mut rng);
                            xs[j] = rx;
                            ys[j] = ry;
                            zs[j] = 1;
                            a_s[j] = ra;
                            b_s[j] = rb;
                            prev_br[j] = branch_hash(rx);
                            trails[j] = 0;
                            stats.reseeds += 1;
                        }
                        DpInsert::Inserted => {
                            trails[j] = 0;
                        }
                    }
                } else if trails[j] >= max_trail {
                    let (rx, ry, ra, rb) = spawn_affine_walker(c, q, &mut rng);
                    xs[j] = rx;
                    ys[j] = ry;
                    zs[j] = 1;
                    a_s[j] = ra;
                    b_s[j] = rb;
                    prev_br[j] = branch_hash(rx);
                    trails[j] = 0;
                    stats.reseeds += 1;
                }
            }
        }
    }
    (None, stats)
}

fn solve_best_of_2_shared_pm(c: &Curve, q: Point, w: usize, seed: u64) -> (Option<u64>, OpStats) {
    let mut rng = Rng::new(seed);
    let steps = build_step_table(c, q, &mut rng);
    let dp_mask = (1u64 << c.dp_bits) - 1;
    let max_trail = 20u64 * (1u64 << c.dp_bits);
    let p = c.p;

    let mut xs = vec![0u64; w];
    let mut ys = vec![0u64; w];
    let mut prev_xs = vec![u64::MAX; w];
    let mut a_s = vec![0u64; w];
    let mut b_s = vec![0u64; w];
    let mut trails = vec![0u64; w];
    for j in 0..w {
        let (x, y, a, b) = spawn_affine_walker(c, q, &mut rng);
        xs[j] = x;
        ys[j] = y;
        a_s[j] = a;
        b_s[j] = b;
    }

    let mut chosen = vec![0usize; w];
    let mut dens = vec![0u64; w];
    let mut prefix = vec![0u64; w];
    let mut invs = vec![0u64; w];
    let mut dp_table: HashMap<u64, (u64, u64, u64)> = HashMap::new();
    let mut stats = OpStats::default();

    let max_rounds = 500_000u64;
    for _ in 0..max_rounds {
        for j in 0..w {
            let idx = branch_hash(xs[j]);
            chosen[j] = idx;
            dens[j] = fp_sub(steps[idx].x, xs[j], p);
        }
        batch_inv(&dens, &mut prefix, &mut invs, p, &mut stats);

        for j in 0..w {
            stats.steps += 1;
            let idx = chosen[j];
            let st = steps[idx];
            if dens[j] == 0 {
                // Doubling escape when db == 0
                stats.doubling_escapes += 1;
                let np = ec_add_counted(c, Point::Aff(xs[j], ys[j]), Point::Aff(st.x, st.y), &mut stats);
                if let Point::Aff(nx, ny) = np {
                    prev_xs[j] = xs[j];
                    xs[j] = nx;
                    ys[j] = ny;
                    a_s[j] = mod_add(a_s[j], st.u, c.n);
                    b_s[j] = mod_add(b_s[j], st.v, c.n);
                } else {
                    let (nx, ny, na, nb) = spawn_affine_walker(c, q, &mut rng);
                    xs[j] = nx;
                    ys[j] = ny;
                    prev_xs[j] = u64::MAX;
                    a_s[j] = na;
                    b_s[j] = nb;
                    trails[j] = 0;
                    stats.reseeds += 1;
                    continue;
                }
            } else {
                let inv_d = invs[j];
                let lam_p = fp_mul(fp_sub(st.y, ys[j], p), inv_d, p, &mut stats);
                let x_p = fp_sub(fp_sub(fp_sqr(lam_p, p, &mut stats), xs[j], p), st.x, p);
                let neg_ry = fp_neg(st.y, p);
                let lam_m = fp_mul(fp_sub(neg_ry, ys[j], p), inv_d, p, &mut stats);
                let x_m = fp_sub(fp_sub(fp_sqr(lam_m, p, &mut stats), xs[j], p), st.x, p);

                // Non-backtracking via prev_x + best-of-2 selection (prefer DP, else smaller x)
                let choose_plus = if x_p == prev_xs[j] {
                    false
                } else if x_m == prev_xs[j] {
                    true
                } else {
                    let dp_p = is_dp(x_p, dp_mask);
                    let dp_m = is_dp(x_m, dp_mask);
                    if dp_p && !dp_m {
                        true
                    } else if dp_m && !dp_p {
                        false
                    } else {
                        x_p <= x_m
                    }
                };

                let (lam_c, x_c) = if choose_plus {
                    (lam_p, x_p)
                } else {
                    (lam_m, x_m)
                };
                let y_c = fp_sub(fp_mul(lam_c, fp_sub(xs[j], x_c, p), p, &mut stats), ys[j], p);
                prev_xs[j] = xs[j];
                xs[j] = x_c;
                ys[j] = y_c;
                if choose_plus {
                    a_s[j] = mod_add(a_s[j], st.u, c.n);
                    b_s[j] = mod_add(b_s[j], st.v, c.n);
                } else {
                    a_s[j] = mod_sub(a_s[j], st.u, c.n);
                    b_s[j] = mod_sub(b_s[j], st.v, c.n);
                }
            }

            trails[j] += 1;
            if is_dp(xs[j], dp_mask) {
                match record_dp(&mut dp_table, c, xs[j], ys[j], a_s[j], b_s[j]) {
                    DpInsert::Recovered(k) => return (Some(k), stats),
                    DpInsert::FruitlessCycle => {
                        let (nx, ny, na, nb) = spawn_affine_walker(c, q, &mut rng);
                        xs[j] = nx;
                        ys[j] = ny;
                        prev_xs[j] = u64::MAX;
                        a_s[j] = na;
                        b_s[j] = nb;
                        trails[j] = 0;
                        stats.reseeds += 1;
                    }
                    DpInsert::Inserted => {
                        trails[j] = 0;
                    }
                }
            } else if trails[j] >= max_trail {
                let (nx, ny, na, nb) = spawn_affine_walker(c, q, &mut rng);
                xs[j] = nx;
                ys[j] = ny;
                prev_xs[j] = u64::MAX;
                a_s[j] = na;
                b_s[j] = nb;
                trails[j] = 0;
                stats.reseeds += 1;
            }
        }
    }
    (None, stats)
}

fn solve_dispatch(method: Method, c: &Curve, q: Point, w: usize, seed: u64) -> (Option<u64>, OpStats) {
    match method {
        Method::PlainDpRho => solve_plain_dp_rho(c, q, w, seed),
        Method::TagTraceRAdding => solve_tag_trace_r_adding(c, q, w, seed),
        Method::BestOf2SharedPm => solve_best_of_2_shared_pm(c, q, w, seed),
    }
}

fn instance_secret(c: &Curve, master: u64, idx: u64) -> (u64, u64) {
    let mut rng = Rng::new(master ^ c.p.wrapping_mul(0x9e3779b97f4a7c15) ^ idx.wrapping_mul(0xbf58476d1ce4e5b9));
    let k = 1 + rng.next_range(c.n - 1);
    let walk_seed = rng.next_u64();
    (k, walk_seed)
}

fn run_cell(c: &Curve, method: Method, w: usize, n_solves: u64, master: u64) -> String {
    let g = Point::Aff(c.gx, c.gy);
    let mut totals = OpStats::default();
    let mut recovered = 0u64;
    let start = Instant::now();
    for idx in 0..n_solves {
        let (k, walk_seed) = instance_secret(c, master, idx);
        let q = ec_mul_raw(c, g, k);
        let (ans, st) = solve_dispatch(method, c, q, w, walk_seed);
        if let Some(k_hat) = ans {
            if ec_mul_raw(c, g, k_hat) == q {
                recovered += 1;
            }
        }
        totals.add_assign(&st);
    }
    let ns_total = start.elapsed().as_nanos() as u64;
    let ns_per_step = if totals.steps > 0 { ns_total as f64 / totals.steps as f64 } else { 0.0 };
    let ns_per_solve = ns_total as f64 / n_solves as f64;
    let ops10_per_solve = totals.charged_ops(10) as f64 / n_solves as f64;
    let ops30_per_solve = totals.charged_ops(30) as f64 / n_solves as f64;
    let steps_per_solve = totals.steps as f64 / n_solves as f64;
    let inv_per_solve = totals.f_inv as f64 / n_solves as f64;
    let hit_rate = if totals.tag_lookups > 0 {
        totals.tag_hits as f64 / totals.tag_lookups as f64
    } else {
        0.0
    };
    format!(
        "{{\"curve\":\"{}\",\"p\":{},\"bits\":{},\"n_order\":{},\"method\":\"{}\",\"w\":{},\"n_solves\":{},\"recovered\":{},\"steps\":{},\"steps_per_solve\":{:.3},\"f_mul\":{},\"f_sqr\":{},\"f_inv\":{},\"inv_per_solve\":{:.3},\"tag_lookups\":{},\"tag_hits\":{},\"tag_misses\":{},\"tag_recomputes\":{},\"recoveries\":{},\"reseeds\":{},\"doubling_escapes\":{},\"tag_hit_rate\":{:.5},\"ops10_total\":{},\"ops30_total\":{},\"ops10_per_solve\":{:.3},\"ops30_per_solve\":{:.3},\"ns_total\":{},\"ns_per_step\":{:.3},\"ns_per_solve\":{:.3}}}",
        c.name, c.p, c.bits, c.n, method.as_str(), w, n_solves, recovered,
        totals.steps, steps_per_solve, totals.f_mul, totals.f_sqr, totals.f_inv, inv_per_solve,
        totals.tag_lookups, totals.tag_hits, totals.tag_misses, totals.tag_recomputes,
        totals.recoveries, totals.reseeds, totals.doubling_escapes, hit_rate,
        totals.charged_ops(10), totals.charged_ops(30), ops10_per_solve, ops30_per_solve,
        ns_total, ns_per_step, ns_per_solve
    )
}

fn find_curve(name: &str) -> Option<Curve> {
    CURVES.iter().copied().find(|c| c.name == name)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let master_seed: u64 = 0x2026122252484f54;
    let batch_widths = [1usize, 8, 16, 32, 64, 256];
    let methods = [
        Method::PlainDpRho,
        Method::TagTraceRAdding,
        Method::BestOf2SharedPm,
    ];

    if args.len() >= 2 && args[1] == "--panel" {
        let n_solves: u64 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(200);
        for c in &CURVES {
            for &w in &batch_widths {
                for &m in &methods {
                    println!("{}", run_cell(c, m, w, n_solves, master_seed));
                }
            }
        }
        return;
    }

    if args.len() >= 2 && args[1] == "--aa" {
        let n_solves: u64 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(200);
        let c = find_curve("p262147").expect("curve");
        println!("{}", run_cell(&c, Method::PlainDpRho, 16, n_solves, master_seed));
        println!("{}", run_cell(&c, Method::PlainDpRho, 16, n_solves, master_seed));
        return;
    }

    if args.len() >= 4 && args[1] == "--single" {
        let c = find_curve(&args[2]).expect("unknown curve");
        let m = Method::parse(&args[3]).expect("unknown method");
        let w: usize = args.get(4).and_then(|s| s.parse().ok()).unwrap_or(16);
        let n_solves: u64 = args.get(5).and_then(|s| s.parse().ok()).unwrap_or(50);
        let seed_str = env::var("OTTO_SEED").unwrap_or_else(|_| "0".to_string());
        let seed_num: u64 = seed_str.parse().unwrap_or(0);
        println!("{}", run_cell(&c, m, w, n_solves, master_seed ^ seed_num));
        return;
    }

    eprintln!("Usage:");
    eprintln!("  rho-tagtrace-bench --panel [n_solves]");
    eprintln!("  rho-tagtrace-bench --aa [n_solves]");
    eprintln!("  rho-tagtrace-bench --single <curve> <method> <w> <n_solves>");
    std::process::exit(2);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn is_prime(n: u64) -> bool {
        if n < 2 { return false; }
        if n.is_multiple_of(2) { return n == 2; }
        let mut d = n - 1;
        let mut s = 0u32;
        while d.is_multiple_of(2) { d /= 2; s += 1; }
        for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
            if a >= n { continue; }
            let mut x = fp_pow_raw(a, d, n);
            if x == 1 || x == n - 1 { continue; }
            let mut cont = false;
            for _ in 0..(s - 1) {
                x = fp_mul_raw(x, x, n);
                if x == n - 1 { cont = true; break; }
            }
            if !cont { return false; }
        }
        true
    }

    #[test]
    fn test_curves_valid_prime_order() {
        for c in &CURVES {
            assert!(is_prime(c.p), "p must be prime for {}", c.name);
            assert!(is_prime(c.n), "n must be prime for {}", c.name);
            assert_ne!(c.p, c.n, "non-anomalous {}", c.name);
            let a3 = fp_mul_raw(fp_mul_raw(c.a, c.a, c.p), c.a, c.p);
            let b2 = fp_mul_raw(c.b, c.b, c.p);
            let disc = fp_add(fp_mul_raw(4, a3, c.p), fp_mul_raw(27, b2, c.p), c.p);
            assert_ne!(disc, 0, "curve must be nonsingular");
            let g = Point::Aff(c.gx, c.gy);
            assert!(ec_on_curve(c, g), "G on curve {}", c.name);
            assert_eq!(ec_mul_raw(c, g, c.n), Point::Inf, "nG == O for {}", c.name);
        }
    }

    #[test]
    fn test_batch_inv_matches_individual() {
        let p = 1048583u64;
        let vals = [0u64, 7, 12345, 0, 999999, 1, 42];
        let mut prefix = [0u64; 7];
        let mut out = [0u64; 7];
        let mut stats = OpStats::default();
        batch_inv(&vals, &mut prefix, &mut out, p, &mut stats);
        assert_eq!(stats.f_inv, 1);
        for i in 0..vals.len() {
            if vals[i] == 0 {
                assert_eq!(out[i], 0);
            } else {
                assert_eq!(fp_mul_raw(vals[i], out[i], p), 1);
            }
        }
    }

    #[test]
    fn test_all_methods_exact_blind_recovery() {
        let master = 0x2026122252484f54u64;
        for c in &CURVES {
            let g = Point::Aff(c.gx, c.gy);
            for &m in &[
                Method::PlainDpRho,
                Method::TagTraceRAdding,
                Method::BestOf2SharedPm,
            ] {
                for &w in &[1usize, 8, 16] {
                    for idx in 0..5u64 {
                        let (k, ws) = instance_secret(c, master, idx);
                        let q = ec_mul_raw(c, g, k);
                        let (ans, _st) = solve_dispatch(m, c, q, w, ws);
                        let k_hat = ans.unwrap_or_else(|| {
                            panic!("failed recovery {} {} w={} idx={}", c.name, m.as_str(), w, idx)
                        });
                        assert_eq!(ec_mul_raw(c, g, k_hat), q);
                    }
                }
            }
        }
    }

    #[test]
    fn test_deterministic_op_counts() {
        let c = CURVES[0];
        let g = Point::Aff(c.gx, c.gy);
        let (k, ws) = instance_secret(&c, 42, 0);
        let q = ec_mul_raw(&c, g, k);
        let (a1, s1) = solve_dispatch(Method::PlainDpRho, &c, q, 8, ws);
        let (a2, s2) = solve_dispatch(Method::PlainDpRho, &c, q, 8, ws);
        assert_eq!(a1, a2);
        assert_eq!(s1.steps, s2.steps);
        assert_eq!(s1.f_mul, s2.f_mul);
        assert_eq!(s1.f_sqr, s2.f_sqr);
        assert_eq!(s1.f_inv, s2.f_inv);
    }
}
