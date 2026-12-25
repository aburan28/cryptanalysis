#![forbid(unsafe_code)]

use std::env;
use std::f64::consts::TAU;
use std::fs;
use std::path::Path;
use std::time::Instant;

const ROOT_SEED: u64 = 2026122004;
const PRIMES: [u64; 3] = [1009, 4099, 16411];
const CURVES_PER_PRIME: usize = 2;
const TUPLES_PER_ARM: usize = 16;
const FREQ_COUNT: usize = 64;
const BOX_GRID_M: usize = 8;

#[derive(Clone, Copy)]
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn gen_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }

    fn gen_nonzero(&mut self, modulus: u64) -> u64 {
        1 + self.gen_range(modulus - 1)
    }
}

fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}

fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}

fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod(acc, base, p);
        }
        base = mul_mod(base, base, p);
        exp >>= 1;
    }
    acc
}

fn inv_mod(a: u64, p: u64) -> u64 {
    debug_assert!(!a.is_multiple_of(p));
    pow_mod(a, p - 2, p)
}

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 {
        return true;
    }
    if n.is_multiple_of(2) || n.is_multiple_of(3) {
        return false;
    }
    let mut d = 5u64;
    while d * d <= n {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

fn legendre(a: u64, p: u64) -> i64 {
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

fn sqrt_mod(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = pow_mod(n, (p + 1) / 4, p);
        return Some(r.min(p - r));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, q.div_ceil(2), p);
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
    Some(r.min(p - r))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Point {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    gen: (u64, u64),
    xs: Vec<u64>, // xs[0] = u64::MAX (Infinity), xs[m] = x(m * G)
}

impl Curve {
    fn add(&self, p1: Point, p2: Point) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Infinity, q) | (q, Point::Infinity) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return Point::Infinity;
                    }
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, p), p), self.a, p);
                    let den = mul_mod(2, y1, p);
                    let lam = mul_mod(num, inv_mod(den, p), p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, p);
                    let den = sub_mod(x2, x1, p);
                    let lam = mul_mod(num, inv_mod(den, p), p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    #[cfg(test)]
    fn mul_scalar(&self, mut k: u64, mut base: Point) -> Point {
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

    #[cfg(test)]
    fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let rhs = add_mod(
                    add_mod(mul_mod(x2, x, self.p), mul_mod(self.a, x, self.p), self.p),
                    self.b,
                    self.p,
                );
                lhs == rhs
            }
        }
    }
}

fn count_curve_order(p: u64, a: u64, b: u64) -> u64 {
    let mut order = 1i64;
    for x in 0..p {
        let x2 = mul_mod(x, x, p);
        let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(a, x, p), p), b, p);
        order += 1 + legendre(rhs, p);
    }
    order as u64
}

fn select_curves(p: u64, count: usize) -> Vec<Curve> {
    let a = 3u64;
    let mut out = Vec::with_capacity(count);
    for b in 1..p {
        let disc = add_mod(
            mul_mod(4, pow_mod(a, 3, p), p),
            mul_mod(27, mul_mod(b, b, p), p),
            p,
        );
        if disc == 0 {
            continue;
        }
        let r = count_curve_order(p, a, b);
        if r == p || !is_prime(r) {
            continue;
        }
        let mut gen = None;
        for x in 0..p {
            let x2 = mul_mod(x, x, p);
            let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(a, x, p), p), b, p);
            if let Some(y) = sqrt_mod(rhs, p) {
                gen = Some((x, y));
                break;
            }
        }
        let (gx, gy) = gen.expect("prime-order curve must have an affine generator");
        let mut curve = Curve {
            p,
            a,
            b,
            r,
            gen: (gx, gy),
            xs: vec![u64::MAX; r as usize],
        };
        let g_pt = Point::Affine(gx, gy);
        let mut cur = Point::Infinity;
        for m in 1..r {
            cur = curve.add(cur, g_pt);
            match cur {
                Point::Affine(x, _) => curve.xs[m as usize] = x,
                Point::Infinity => panic!("unexpected point at infinity at m={m} < r={r}"),
            }
        }
        assert_eq!(curve.add(cur, g_pt), Point::Infinity);
        out.push(curve);
        if out.len() == count {
            break;
        }
    }
    assert_eq!(out.len(), count, "failed to find {count} curves for p={p}");
    out
}

struct TrigTable {
    cos: Vec<f64>,
    sin: Vec<f64>,
}

impl TrigTable {
    fn new(p: u64) -> Self {
        let mut cos = Vec::with_capacity(p as usize);
        let mut sin = Vec::with_capacity(p as usize);
        let inv_p = TAU / (p as f64);
        for m in 0..p {
            let angle = (m as f64) * inv_p;
            cos.push(angle.cos());
            sin.push(angle.sin());
        }
        Self { cos, sin }
    }
}

fn build_frequencies_t2(p: u64) -> Vec<[u64; 2]> {
    let mut freqs = vec![
        [1, 1],
        [1, p - 1],
        [1, 2],
        [2, 1],
        [1, p - 2],
        [2, p - 1],
        [3, p - 3],
        [1, 3],
    ];
    let mut rng = SplitMix64::new(ROOT_SEED ^ (p.wrapping_mul(0x517c_c1b7_2722_0a95)) ^ 0x2222);
    while freqs.len() < FREQ_COUNT {
        let cand = [rng.gen_nonzero(p), rng.gen_nonzero(p)];
        if !freqs.contains(&cand) {
            freqs.push(cand);
        }
    }
    freqs
}

fn build_frequencies_t3(p: u64) -> Vec<[u64; 3]> {
    let mut freqs = vec![
        [1, 1, 1],
        [1, 1, p - 2],
        [1, p - 1, 1],
        [1, 2, p - 3],
        [2, 1, p - 3],
        [1, 2, 3],
        [1, p - 2, 1],
        [2, 2, p - 4],
    ];
    let mut rng = SplitMix64::new(ROOT_SEED ^ (p.wrapping_mul(0x94d0_49bb_1331_11eb)) ^ 0x3333);
    while freqs.len() < FREQ_COUNT {
        let cand = [rng.gen_nonzero(p), rng.gen_nonzero(p), rng.gen_nonzero(p)];
        if !freqs.contains(&cand) {
            freqs.push(cand);
        }
    }
    freqs
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Arm {
    RandomT2,
    AdaptiveDoublingT2,
    AdaptiveShiftedT2,
    DegenerateT2,
    RandomT3,
    AdaptiveT3,
    DegenerateT3,
}

impl Arm {
    const ALL: [Arm; 7] = [
        Arm::RandomT2,
        Arm::AdaptiveDoublingT2,
        Arm::AdaptiveShiftedT2,
        Arm::DegenerateT2,
        Arm::RandomT3,
        Arm::AdaptiveT3,
        Arm::DegenerateT3,
    ];

    fn name(self) -> &'static str {
        match self {
            Arm::RandomT2 => "random_t2",
            Arm::AdaptiveDoublingT2 => "adaptive_doubling_t2",
            Arm::AdaptiveShiftedT2 => "adaptive_shifted_t2",
            Arm::DegenerateT2 => "degenerate_t2",
            Arm::RandomT3 => "random_t3",
            Arm::AdaptiveT3 => "adaptive_t3",
            Arm::DegenerateT3 => "degenerate_t3",
        }
    }

    fn from_name(s: &str) -> Option<Self> {
        Arm::ALL.into_iter().find(|a| a.name() == s)
    }

    fn id(self) -> u64 {
        match self {
            Arm::RandomT2 => 1,
            Arm::AdaptiveDoublingT2 => 2,
            Arm::AdaptiveShiftedT2 => 3,
            Arm::DegenerateT2 => 4,
            Arm::RandomT3 => 5,
            Arm::AdaptiveT3 => 6,
            Arm::DegenerateT3 => 7,
        }
    }

    fn t(self) -> usize {
        match self {
            Arm::RandomT2
            | Arm::AdaptiveDoublingT2
            | Arm::AdaptiveShiftedT2
            | Arm::DegenerateT2 => 2,
            Arm::RandomT3 | Arm::AdaptiveT3 | Arm::DegenerateT3 => 3,
        }
    }

    fn is_control(self) -> bool {
        matches!(self, Arm::DegenerateT2 | Arm::DegenerateT3)
    }
}

fn pairs_nondegenerate(a1: u64, b1: u64, a2: u64, b2: u64, r: u64) -> bool {
    let neg_a1 = (r - a1) % r;
    let neg_b1 = (r - b1) % r;
    if (a2 == a1 && b2 == b1) || (a2 == neg_a1 && b2 == neg_b1) {
        return false;
    }
    let ratio1 = mul_mod(a1, inv_mod(b1, r), r);
    let ratio2 = mul_mod(a2, inv_mod(b2, r), r);
    ratio1 != ratio2
}

fn generate_tuple(arm: Arm, r: u64, seed: u64, tuple_idx: usize) -> Vec<(u64, u64)> {
    let mut rng = SplitMix64::new(seed);
    match arm {
        Arm::RandomT2 => {
            let a1 = rng.gen_range(r);
            let b1 = rng.gen_nonzero(r);
            loop {
                let a2 = rng.gen_range(r);
                let b2 = rng.gen_nonzero(r);
                if pairs_nondegenerate(a1, b1, a2, b2, r) {
                    return vec![(a1, b1), (a2, b2)];
                }
            }
        }
        Arm::AdaptiveDoublingT2 => {
            let a1 = rng.gen_range(r);
            let b1 = rng.gen_nonzero(r);
            let b2 = (2 * b1) % r;
            let c = if tuple_idx < 4 { 0 } else { rng.gen_nonzero(r) };
            let a2 = (a1 + c) % r;
            vec![(a1, b1), (a2, b2)]
        }
        Arm::AdaptiveShiftedT2 => {
            let a1 = rng.gen_range(r);
            let b1 = rng.gen_nonzero(r);
            let c = rng.gen_nonzero(r);
            let a2 = (a1 + c) % r;
            vec![(a1, b1), (a2, b1)]
        }
        Arm::DegenerateT2 => {
            let a1 = rng.gen_range(r);
            let b1 = rng.gen_nonzero(r);
            let a2 = (r - a1) % r;
            let b2 = (r - b1) % r;
            vec![(a1, b1), (a2, b2)]
        }
        Arm::RandomT3 => {
            let a1 = rng.gen_range(r);
            let b1 = rng.gen_nonzero(r);
            let (a2, b2) = loop {
                let a2 = rng.gen_range(r);
                let b2 = rng.gen_nonzero(r);
                if pairs_nondegenerate(a1, b1, a2, b2, r) {
                    break (a2, b2);
                }
            };
            let (a3, b3) = loop {
                let a3 = rng.gen_range(r);
                let b3 = rng.gen_nonzero(r);
                if pairs_nondegenerate(a1, b1, a3, b3, r) && pairs_nondegenerate(a2, b2, a3, b3, r)
                {
                    break (a3, b3);
                }
            };
            vec![(a1, b1), (a2, b2), (a3, b3)]
        }
        Arm::AdaptiveT3 => {
            let a1 = rng.gen_range(r);
            let b1 = rng.gen_nonzero(r);
            let c1 = rng.gen_nonzero(r);
            let c2 = rng.gen_nonzero(r);
            if tuple_idx < 8 {
                let b2 = (2 * b1) % r;
                let b3 = (3 * b1) % r;
                vec![(a1, b1), ((a1 + c1) % r, b2), ((a1 + c2) % r, b3)]
            } else {
                let b2 = b1;
                let b3 = (2 * b1) % r;
                vec![(a1, b1), ((a1 + c1) % r, b2), ((a1 + c2) % r, b3)]
            }
        }
        Arm::DegenerateT3 => {
            let a1 = rng.gen_range(r);
            let b1 = rng.gen_nonzero(r);
            let a2 = (r - a1) % r;
            let b2 = (r - b1) % r;
            vec![(a1, b1), (a2, b2), (a1, b1)]
        }
    }
}

fn eval_char_sum_t2(
    curve: &Curve,
    trig: &TrigTable,
    tuple: &[(u64, u64)],
    freqs: &[[u64; 2]],
) -> (f64, u64) {
    let r = curve.r;
    let p = curve.p;
    let (a1, b1) = tuple[0];
    let (a2, b2) = tuple[1];

    let mut pairs = Vec::with_capacity(r as usize);
    let mut i1 = add_mod(a1, b1, r);
    let mut i2 = add_mod(a2, b2, r);
    for _k in 1..r {
        if i1 != 0 && i2 != 0 {
            pairs.push((curve.xs[i1 as usize], curve.xs[i2 as usize]));
        }
        i1 = add_mod(i1, b1, r);
        i2 = add_mod(i2, b2, r);
    }

    let n_valid = pairs.len() as u64;
    let inv_n = 1.0 / (n_valid as f64);
    let mut max_abs = 0.0f64;
    for &[h1, h2] in freqs {
        let mut re = 0.0f64;
        let mut im = 0.0f64;
        for &(x1, x2) in &pairs {
            let phase = ((h1 * x1 + h2 * x2) % p) as usize;
            re += trig.cos[phase];
            im += trig.sin[phase];
        }
        let mag = (re * re + im * im).sqrt() * inv_n;
        if mag > max_abs {
            max_abs = mag;
        }
    }
    (max_abs, n_valid)
}

fn eval_char_sum_t3(
    curve: &Curve,
    trig: &TrigTable,
    tuple: &[(u64, u64)],
    freqs: &[[u64; 3]],
) -> (f64, u64) {
    let r = curve.r;
    let p = curve.p;
    let (a1, b1) = tuple[0];
    let (a2, b2) = tuple[1];
    let (a3, b3) = tuple[2];

    let mut triples = Vec::with_capacity(r as usize);
    let mut i1 = add_mod(a1, b1, r);
    let mut i2 = add_mod(a2, b2, r);
    let mut i3 = add_mod(a3, b3, r);
    for _k in 1..r {
        if i1 != 0 && i2 != 0 && i3 != 0 {
            triples.push((
                curve.xs[i1 as usize],
                curve.xs[i2 as usize],
                curve.xs[i3 as usize],
            ));
        }
        i1 = add_mod(i1, b1, r);
        i2 = add_mod(i2, b2, r);
        i3 = add_mod(i3, b3, r);
    }

    let n_valid = triples.len() as u64;
    let inv_n = 1.0 / (n_valid as f64);
    let mut max_abs = 0.0f64;
    for &[h1, h2, h3] in freqs {
        let mut re = 0.0f64;
        let mut im = 0.0f64;
        for &(x1, x2, x3) in &triples {
            let phase = ((h1 * x1 + h2 * x2 + h3 * x3) % p) as usize;
            re += trig.cos[phase];
            im += trig.sin[phase];
        }
        let mag = (re * re + im * im).sqrt() * inv_n;
        if mag > max_abs {
            max_abs = mag;
        }
    }
    (max_abs, n_valid)
}

fn eval_box_discrepancy_t2(curve: &Curve, tuple: &[(u64, u64)]) -> (f64, f64) {
    let r = curve.r;
    let p = curve.p;
    let (a1, b1) = tuple[0];
    let (a2, b2) = tuple[1];

    let mut counts = [[0u64; BOX_GRID_M]; BOX_GRID_M];
    let mut n_valid = 0u64;
    let mut i1 = add_mod(a1, b1, r);
    let mut i2 = add_mod(a2, b2, r);
    for _k in 1..r {
        if i1 != 0 && i2 != 0 {
            let x1 = curve.xs[i1 as usize];
            let x2 = curve.xs[i2 as usize];
            let u = ((x1 * (BOX_GRID_M as u64)) / p) as usize;
            let v = ((x2 * (BOX_GRID_M as u64)) / p) as usize;
            counts[u][v] += 1;
            n_valid += 1;
        }
        i1 = add_mod(i1, b1, r);
        i2 = add_mod(i2, b2, r);
    }

    let mut edges = [0u64; BOX_GRID_M + 1];
    for (u, edge) in edges.iter_mut().enumerate() {
        *edge = ((u as u64) * p).div_ceil(BOX_GRID_M as u64);
    }
    // Exact box size = number of x in 0..p with floor(x * M / p) == u
    let mut bin_sizes = [0u64; BOX_GRID_M];
    for x in 0..p {
        let u = ((x * (BOX_GRID_M as u64)) / p) as usize;
        bin_sizes[u] += 1;
    }

    let p2 = (p as f64) * (p as f64);
    let inv_n = 1.0 / (n_valid as f64);
    let mut max_disc = 0.0f64;
    let mut diag_count = 0u64;
    for u in 0..BOX_GRID_M {
        diag_count += counts[u][u];
        for v in 0..BOX_GRID_M {
            let emp = (counts[u][v] as f64) * inv_n;
            let expected = ((bin_sizes[u] as f64) * (bin_sizes[v] as f64)) / p2;
            let diff = (emp - expected).abs();
            if diff > max_disc {
                max_disc = diff;
            }
        }
    }
    (max_disc, (diag_count as f64) * inv_n)
}

fn ols_decay_slope(rs: &[u64], vals: &[f64]) -> f64 {
    assert_eq!(rs.len(), vals.len());
    let n = rs.len() as f64;
    let xs: Vec<f64> = rs.iter().map(|&r| (r as f64).ln()).collect();
    let ys: Vec<f64> = vals.iter().map(|&v| -v.max(1e-18).ln()).collect();
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0f64;
    let mut den = 0.0f64;
    for i in 0..rs.len() {
        let dx = xs[i] - mx;
        num += dx * (ys[i] - my);
        den += dx * dx;
    }
    num / den
}

struct CellMetrics {
    p: u64,
    curve_idx: usize,
    b: u64,
    r: u64,
    arm: Arm,
    max_abs_s: f64,
    mean_tuple_max_s: f64,
    norm_max_s: f64,
    norm_mean_max_s: f64,
    max_box_disc: f64,
    mean_box_disc: f64,
    norm_max_box_disc: f64,
    mean_diag_frac: f64,
}

fn run_otto_arm(arm: Arm) {
    let seed: u64 = env::var("OTTO_SEED")
        .expect("OTTO_SEED must be set")
        .parse()
        .expect("OTTO_SEED must be an integer");
    let metrics_path = env::var("OTTO_METRICS").expect("OTTO_METRICS must be set");

    let mut max_s_by_p = [0.0f64; 3];
    let mut norm_max_s = 0.0f64;
    let mut box_disc_p16411 = 0.0f64;
    let mut diag_frac_p16411 = 0.0f64;

    for (pi, &p) in PRIMES.iter().enumerate() {
        let curves = select_curves(p, 1);
        let curve = &curves[0];
        let trig = TrigTable::new(p);
        let tuple_seed = ROOT_SEED
            ^ (p.wrapping_mul(0x9e37_79b9_7f4a_7c15))
            ^ (arm.id().wrapping_mul(0xbf58_476d_1ce4_e5b9))
            ^ (seed.wrapping_mul(0x94d0_49bb_1331_11eb));
        let tuple_idx = ((seed.saturating_sub(1)) as usize) % TUPLES_PER_ARM;
        let tuple = generate_tuple(arm, curve.r, tuple_seed, tuple_idx);
        let max_s = if arm.t() == 2 {
            let freqs = build_frequencies_t2(p);
            let (ms, _) = eval_char_sum_t2(curve, &trig, &tuple, &freqs);
            if p == 16411 {
                let (bd, df) = eval_box_discrepancy_t2(curve, &tuple);
                box_disc_p16411 = bd;
                diag_frac_p16411 = df;
            }
            ms
        } else {
            let freqs = build_frequencies_t3(p);
            let (ms, _) = eval_char_sum_t3(curve, &trig, &tuple, &freqs);
            ms
        };
        max_s_by_p[pi] = max_s;
        let ns = (curve.r as f64).sqrt() * max_s;
        if ns > norm_max_s {
            norm_max_s = ns;
        }
    }

    let to_ppm = |v: f64| -> i64 { (v * 1_000_000.0).round() as i64 };
    let json = format!(
        "{{\"max_s_p1009_ppm\":{},\"max_s_p4099_ppm\":{},\"max_s_p16411_ppm\":{},\"norm_max_s_ppm\":{},\"box_disc_p16411_ppm\":{},\"diag_frac_p16411_ppm\":{}}}\n",
        to_ppm(max_s_by_p[0]),
        to_ppm(max_s_by_p[1]),
        to_ppm(max_s_by_p[2]),
        to_ppm(norm_max_s),
        to_ppm(box_disc_p16411),
        to_ppm(diag_frac_p16411),
    );
    fs::write(&metrics_path, &json).expect("failed to write OTTO_METRICS");
    println!(
        "arm={} seed={} max_s_p16411_ppm={} norm_max_s_ppm={}",
        arm.name(),
        seed,
        to_ppm(max_s_by_p[2]),
        to_ppm(norm_max_s)
    );
}

struct CurveRecord {
    p: u64,
    curve_idx: usize,
    b: u64,
    r: u64,
    gen: (u64, u64),
}

fn run_full_experiment(out_path: &Path) {
    let t0 = Instant::now();
    let mut cells: Vec<CellMetrics> = Vec::new();
    let mut curve_records: Vec<CurveRecord> = Vec::new();

    for &p in &PRIMES {
        let curves = select_curves(p, CURVES_PER_PRIME);
        let trig = TrigTable::new(p);
        let freqs_t2 = build_frequencies_t2(p);
        let freqs_t3 = build_frequencies_t3(p);

        for (curve_idx, curve) in curves.iter().enumerate() {
            curve_records.push(CurveRecord {
                p,
                curve_idx,
                b: curve.b,
                r: curve.r,
                gen: curve.gen,
            });
            let sqrt_r = (curve.r as f64).sqrt();

            for &arm in &Arm::ALL {
                let mut max_abs_s = 0.0f64;
                let mut sum_tuple_max_s = 0.0f64;
                let mut max_box_disc = 0.0f64;
                let mut sum_box_disc = 0.0f64;
                let mut sum_diag_frac = 0.0f64;

                for tuple_idx in 0..TUPLES_PER_ARM {
                    let seed = ROOT_SEED
                        ^ (p.wrapping_mul(0x9e37_79b9_7f4a_7c15))
                        ^ ((curve_idx as u64).wrapping_mul(0x517c_c1b7_2722_0a95))
                        ^ (arm.id().wrapping_mul(0xbf58_476d_1ce4_e5b9))
                        ^ ((tuple_idx as u64).wrapping_mul(0x94d0_49bb_1331_11eb));
                    let tuple = generate_tuple(arm, curve.r, seed, tuple_idx);

                    let ms = if arm.t() == 2 {
                        let (s, _) = eval_char_sum_t2(curve, &trig, &tuple, &freqs_t2);
                        let (bd, df) = eval_box_discrepancy_t2(curve, &tuple);
                        if bd > max_box_disc {
                            max_box_disc = bd;
                        }
                        sum_box_disc += bd;
                        sum_diag_frac += df;
                        s
                    } else {
                        let (s, _) = eval_char_sum_t3(curve, &trig, &tuple, &freqs_t3);
                        s
                    };
                    if ms > max_abs_s {
                        max_abs_s = ms;
                    }
                    sum_tuple_max_s += ms;
                }

                let mean_tuple_max_s = sum_tuple_max_s / (TUPLES_PER_ARM as f64);
                let mean_box_disc = if arm.t() == 2 {
                    sum_box_disc / (TUPLES_PER_ARM as f64)
                } else {
                    0.0
                };
                let mean_diag_frac = if arm.t() == 2 {
                    sum_diag_frac / (TUPLES_PER_ARM as f64)
                } else {
                    0.0
                };

                cells.push(CellMetrics {
                    p,
                    curve_idx,
                    b: curve.b,
                    r: curve.r,
                    arm,
                    max_abs_s,
                    mean_tuple_max_s,
                    norm_max_s: sqrt_r * max_abs_s,
                    norm_mean_max_s: sqrt_r * mean_tuple_max_s,
                    max_box_disc,
                    mean_box_disc,
                    norm_max_box_disc: sqrt_r * max_box_disc,
                    mean_diag_frac,
                });
            }
        }
    }

    let elapsed_secs = t0.elapsed().as_secs_f64();

    // Summarize per arm
    let mut p1_pass = true;
    let mut p2_pass = true;
    let mut falsifier_fired = false;

    let mut arm_summaries_json = Vec::new();
    for &arm in &Arm::ALL {
        let mut slopes_mean = Vec::new();
        let mut slopes_max = Vec::new();
        let mut overall_max_norm_s = 0.0f64;
        let mut overall_max_abs_s = 0.0f64;
        let mut overall_max_norm_box = 0.0f64;
        let mut min_diag_frac = 1.0f64;
        let mut max_diag_frac = 0.0f64;

        for curve_idx in 0..CURVES_PER_PRIME {
            let sub: Vec<&CellMetrics> = cells
                .iter()
                .filter(|c| c.arm == arm && c.curve_idx == curve_idx)
                .collect();
            let rs: Vec<u64> = sub.iter().map(|c| c.r).collect();
            let means: Vec<f64> = sub.iter().map(|c| c.mean_tuple_max_s).collect();
            let maxes: Vec<f64> = sub.iter().map(|c| c.max_abs_s).collect();
            slopes_mean.push(ols_decay_slope(&rs, &means));
            slopes_max.push(ols_decay_slope(&rs, &maxes));

            for c in &sub {
                overall_max_norm_s = overall_max_norm_s.max(c.norm_max_s);
                overall_max_abs_s = overall_max_abs_s.max(c.max_abs_s);
                overall_max_norm_box = overall_max_norm_box.max(c.norm_max_box_disc);
                if arm.t() == 2 {
                    min_diag_frac = min_diag_frac.min(c.mean_diag_frac);
                    max_diag_frac = max_diag_frac.max(c.mean_diag_frac);
                }
            }
        }

        let mean_slope_mean = (slopes_mean[0] + slopes_mean[1]) * 0.5;
        let mean_slope_max = (slopes_max[0] + slopes_max[1]) * 0.5;
        let aa_slope_gap = (slopes_mean[0] - slopes_mean[1]).abs();

        if !arm.is_control() {
            if overall_max_norm_s > 6.0 || !(0.42..=0.58).contains(&mean_slope_mean) {
                p1_pass = false;
            }
            if arm.t() == 2
                && (overall_max_norm_box > 2.0 || min_diag_frac < 0.10 || max_diag_frac > 0.15)
            {
                p1_pass = false;
            }
            if overall_max_abs_s >= 0.10 || mean_slope_mean < 0.30 {
                falsifier_fired = true;
            }
        } else {
            let all_unity = cells
                .iter()
                .filter(|c| c.arm == arm)
                .all(|c| (c.max_abs_s - 1.0).abs() < 1e-9);
            if !all_unity {
                p2_pass = false;
            }
            if arm == Arm::DegenerateT2
                && !cells
                    .iter()
                    .filter(|c| c.arm == arm)
                    .all(|c| (c.mean_diag_frac - 1.0).abs() < 1e-9 && c.max_box_disc >= 0.10)
            {
                p2_pass = false;
            }
        }

        arm_summaries_json.push(format!(
            "    {{\"arm\": \"{}\", \"t\": {}, \"is_control\": {}, \"max_abs_s\": {:.6}, \"max_norm_s\": {:.6}, \"slope_mean_c0\": {:.6}, \"slope_mean_c1\": {:.6}, \"slope_mean_avg\": {:.6}, \"slope_max_avg\": {:.6}, \"aa_slope_gap\": {:.6}, \"max_norm_box_disc\": {:.6}, \"diag_frac_min\": {:.6}, \"diag_frac_max\": {:.6}}}",
            arm.name(),
            arm.t(),
            arm.is_control(),
            overall_max_abs_s,
            overall_max_norm_s,
            slopes_mean[0],
            slopes_mean[1],
            mean_slope_mean,
            mean_slope_max,
            aa_slope_gap,
            overall_max_norm_box,
            if arm.t() == 2 { min_diag_frac } else { 0.0 },
            if arm.t() == 2 { max_diag_frac } else { 0.0 }
        ));
    }

    let curves_json: Vec<String> = curve_records
        .iter()
        .map(|rec| {
            format!(
                "    {{\"p\": {}, \"curve_idx\": {}, \"a\": 3, \"b\": {}, \"r\": {}, \"gen\": [{}, {}]}}",
                rec.p, rec.curve_idx, rec.b, rec.r, rec.gen.0, rec.gen.1
            )
        })
        .collect();

    let cells_json: Vec<String> = cells
        .iter()
        .map(|c| {
            format!(
                "    {{\"p\": {}, \"curve_idx\": {}, \"b\": {}, \"r\": {}, \"arm\": \"{}\", \"t\": {}, \"max_abs_s\": {:.6}, \"mean_tuple_max_s\": {:.6}, \"norm_max_s\": {:.6}, \"norm_mean_max_s\": {:.6}, \"max_box_disc\": {:.6}, \"mean_box_disc\": {:.6}, \"norm_max_box_disc\": {:.6}, \"mean_diag_frac\": {:.6}}}",
                c.p,
                c.curve_idx,
                c.b,
                c.r,
                c.arm.name(),
                c.arm.t(),
                c.max_abs_s,
                c.mean_tuple_max_s,
                c.norm_max_s,
                c.norm_mean_max_s,
                c.max_box_disc,
                c.mean_box_disc,
                c.norm_max_box_disc,
                c.mean_diag_frac
            )
        })
        .collect();

    let full_json = format!(
        "{{\n  \"study_id\": \"B4-GAP-20261220\",\n  \"runtime_secs\": {:.6},\n  \"p1_pass\": {},\n  \"p2_pass\": {},\n  \"falsifier_fired\": {},\n  \"curves\": [\n{}\n  ],\n  \"arm_summaries\": [\n{}\n  ],\n  \"cells\": [\n{}\n  ]\n}}\n",
        elapsed_secs,
        p1_pass,
        p2_pass,
        falsifier_fired,
        curves_json.join(",\n"),
        arm_summaries_json.join(",\n"),
        cells_json.join(",\n"),
    );

    fs::write(out_path, &full_json).expect("failed to write results summary JSON");

    println!("B4-GAP-20261220 completed in {:.3} s", elapsed_secs);
    println!(
        "Verdicts: P1={} P2={} falsifier_fired={}",
        p1_pass, p2_pass, falsifier_fired
    );
    for line in &arm_summaries_json {
        println!("{}", line.trim());
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() >= 3 && args[1] == "--otto-arm" {
        let arm = Arm::from_name(&args[2]).unwrap_or_else(|| {
            panic!("unknown arm: {}", args[2]);
        });
        run_otto_arm(arm);
        return;
    }

    let out_path = if args.len() >= 3 && args[1] == "--out" {
        Path::new(&args[2]).to_path_buf()
    } else {
        Path::new("results-summary.json").to_path_buf()
    };
    run_full_experiment(&out_path);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn curve_selection_and_group_law() {
        for &p in &PRIMES {
            let curves = select_curves(p, CURVES_PER_PRIME);
            assert_eq!(curves.len(), 2);
            for c in &curves {
                assert!(is_prime(c.r));
                assert_ne!(c.r, p);
                let g = Point::Affine(c.gen.0, c.gen.1);
                assert!(c.is_on_curve(g));
                assert_eq!(c.mul_scalar(c.r, g), Point::Infinity);
                // Check x(-m G) == x(m G)
                for m in 1..10.min(c.r) {
                    assert_eq!(c.xs[m as usize], c.xs[(c.r - m) as usize]);
                }
            }
        }
    }

    #[test]
    fn lookup_table_matches_naive_trig() {
        let p = 1009u64;
        let curve = &select_curves(p, 1)[0];
        let trig = TrigTable::new(p);
        let freqs = build_frequencies_t2(p);
        let tuple = generate_tuple(Arm::AdaptiveDoublingT2, curve.r, ROOT_SEED ^ 12345, 5);
        let (fast_max, fast_n) = eval_char_sum_t2(curve, &trig, &tuple, &freqs);

        // Naive evaluation using scalar multiplication and direct cos/sin
        let g = Point::Affine(curve.gen.0, curve.gen.1);
        let (a1, b1) = tuple[0];
        let (a2, b2) = tuple[1];
        let mut naive_max = 0.0f64;
        let mut naive_n = 0u64;
        for (fi, &[h1, h2]) in freqs.iter().enumerate() {
            let mut re = 0.0f64;
            let mut im = 0.0f64;
            let mut cnt = 0u64;
            for k in 1..curve.r {
                let s1 = (a1 + b1 * k) % curve.r;
                let s2 = (a2 + b2 * k) % curve.r;
                if s1 == 0 || s2 == 0 {
                    continue;
                }
                let p1 = curve.mul_scalar(s1, g);
                let p2 = curve.mul_scalar(s2, g);
                let (x1, x2) = match (p1, p2) {
                    (Point::Affine(x1, _), Point::Affine(x2, _)) => (x1, x2),
                    _ => unreachable!(),
                };
                let phase = ((h1 * x1 + h2 * x2) % p) as f64 * TAU / (p as f64);
                re += phase.cos();
                im += phase.sin();
                cnt += 1;
            }
            if fi == 0 {
                naive_n = cnt;
            }
            let mag = (re * re + im * im).sqrt() / (cnt as f64);
            if mag > naive_max {
                naive_max = mag;
            }
        }
        assert_eq!(fast_n, naive_n);
        assert!(
            (fast_max - naive_max).abs() < 1e-12,
            "fast={fast_max} naive={naive_max}"
        );
    }

    #[test]
    fn degenerate_controls_hit_unity() {
        let p = 1009u64;
        let curve = &select_curves(p, 1)[0];
        let trig = TrigTable::new(p);

        let tuple2 = generate_tuple(Arm::DegenerateT2, curve.r, ROOT_SEED ^ 77, 0);
        let freqs2 = build_frequencies_t2(p);
        let (s2, _) = eval_char_sum_t2(curve, &trig, &tuple2, &freqs2);
        let (bd2, df2) = eval_box_discrepancy_t2(curve, &tuple2);
        assert!((s2 - 1.0).abs() < 1e-12, "s2={s2}");
        assert!((df2 - 1.0).abs() < 1e-12, "df2={df2}");
        assert!(bd2 >= 0.10, "bd2={bd2}");

        let tuple3 = generate_tuple(Arm::DegenerateT3, curve.r, ROOT_SEED ^ 88, 0);
        let freqs3 = build_frequencies_t3(p);
        let (s3, _) = eval_char_sum_t3(curve, &trig, &tuple3, &freqs3);
        assert!((s3 - 1.0).abs() < 1e-12, "s3={s3}");
    }

    #[test]
    fn ols_slope_synthetic_check() {
        let rs = [1009u64, 4099, 16411];
        let vals: Vec<f64> = rs.iter().map(|&r| 2.5 * (r as f64).powf(-0.5)).collect();
        let slope = ols_decay_slope(&rs, &vals);
        assert!((slope - 0.5).abs() < 1e-12, "slope={slope}");
    }
}
