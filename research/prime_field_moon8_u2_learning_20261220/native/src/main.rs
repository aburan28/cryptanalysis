#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::time::Instant;

const ROOT_SEED: u64 = 2026122008;
const PRIMES: [u64; 2] = [65537, 262147];
const BETAS: [f64; 2] = [0.3, 0.5];
const NUM_NULLS: usize = 40;
const POWER_ITER_STEPS: usize = 200;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }

    fn mix_once(seed: u64) -> u64 {
        let mut rng = Self::new(seed);
        rng.next_u64()
    }
}

#[derive(Default, Clone, Copy, Debug)]
struct OpCounters {
    group_ops: u64,
    field_muls: u64,
    field_invs: u64,
}

fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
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
    debug_assert!(a != 0 && a < p);
    // Extended Euclidean algorithm over i64 for speed
    let mut t: i64 = 0;
    let mut new_t: i64 = 1;
    let mut r: i64 = p as i64;
    let mut new_r: i64 = a as i64;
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
    if t < 0 {
        (t + p as i64) as u64
    } else {
        t as u64
    }
}

fn is_prime_u64(n: u64) -> bool {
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

fn build_legendre_table(p: u64) -> Vec<i8> {
    let mut leg = vec![-1i8; p as usize];
    leg[0] = 0;
    for s in 1..=(p - 1) / 2 {
        let sq = mul_mod(s, s, p);
        leg[sq as usize] = 1;
    }
    leg
}

fn sqrt_mod(n: u64, p: u64, leg: &[i8]) -> Option<u64> {
    if n == 0 {
        return Some(0);
    }
    if leg[n as usize] != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, (p + 1) / 4, p));
    }
    // Tonelli-Shanks
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while leg[z as usize] != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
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

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    j_inv: u64,
    leg: Vec<i8>,
    /// Canonical negation pairs (x, y) with 0 < y < p/2, sorted by ascending x.
    pairs: Vec<(u64, u64)>,
}

impl Curve {
    fn select_ordinary_prime_order(p: u64) -> Self {
        let a = 3u64;
        let leg = build_legendre_table(p);
        let a3_4 = mul_mod(4, mul_mod(a, mul_mod(a, a, p), p), p);
        let mut b = 1u64;
        while b < p {
            let b2_27 = mul_mod(27, mul_mod(b, b, p), p);
            let disc = add_mod(a3_4, b2_27, p);
            if disc != 0 {
                let j_inv = mul_mod(mul_mod(1728 % p, a3_4, p), inv_mod(disc, p), p);
                if j_inv != 0 && j_inv != 1728 % p {
                    let mut order = 1i64;
                    for x in 0..p {
                        let x2 = mul_mod(x, x, p);
                        let x3 = mul_mod(x2, x, p);
                        let ax = mul_mod(a, x, p);
                        let rhs = add_mod(add_mod(x3, ax, p), b, p);
                        order += 1 + leg[rhs as usize] as i64;
                    }
                    let r = order as u64;
                    if r != p && is_prime_u64(r) {
                        let mut pairs = Vec::with_capacity(((r - 1) / 2) as usize);
                        for x in 0..p {
                            let x2 = mul_mod(x, x, p);
                            let x3 = mul_mod(x2, x, p);
                            let ax = mul_mod(a, x, p);
                            let rhs = add_mod(add_mod(x3, ax, p), b, p);
                            if let Some(y_raw) = sqrt_mod(rhs, p, &leg) {
                                if y_raw != 0 {
                                    let y = y_raw.min(p - y_raw);
                                    pairs.push((x, y));
                                }
                            }
                        }
                        assert_eq!(pairs.len() * 2 + 1, r as usize);
                        return Self {
                            p,
                            a,
                            b,
                            r,
                            j_inv,
                            leg,
                            pairs,
                        };
                    }
                }
            }
            b += 1;
        }
        panic!("No ordinary prime-order curve found for p={p}");
    }

    #[cfg(test)]
    fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let ax = mul_mod(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    fn neg(&self, pt: Point) -> Point {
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

    fn add(&self, p1: Point, p2: Point, ops: &mut OpCounters) -> Point {
        ops.group_ops += 1;
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    // Double
                    let x1_sq = mul_mod(x1, x1, p);
                    let num = add_mod(mul_mod(3, x1_sq, p), self.a, p);
                    let den = add_mod(y1, y1, p);
                    let inv = inv_mod(den, p);
                    let lam = mul_mod(num, inv, p);
                    let lam2 = mul_mod(lam, lam, p);
                    let x3 = sub_mod(sub_mod(lam2, x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    ops.field_muls += 5;
                    ops.field_invs += 1;
                    Point::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, p);
                    let den = sub_mod(x2, x1, p);
                    let inv = inv_mod(den, p);
                    let lam = mul_mod(num, inv, p);
                    let lam2 = mul_mod(lam, lam, p);
                    let x3 = sub_mod(sub_mod(lam2, x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    ops.field_muls += 3;
                    ops.field_invs += 1;
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    #[cfg(test)]
    fn scalar_mul(&self, mut k: u64, mut base: Point, ops: &mut OpCounters) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base, ops);
            }
            base = self.add(base, base, ops);
            k >>= 1;
        }
        acc
    }

    fn point_index(&self, x: u64, y: u64) -> usize {
        (x as usize) * 2 + usize::from(y > self.p / 2)
    }
}

#[derive(Clone, Debug)]
struct FeatureStats {
    bits_dim: usize,
    total_dim: usize,
    means: Vec<f64>,
    inv_stds: Vec<f64>,
}

impl FeatureStats {
    fn compute(curve: &Curve) -> Self {
        let bits_dim = (63 - curve.p.leading_zeros()) as usize; // floor(log2(p))
        let total_dim = bits_dim + 16 + 16;
        let mut sum = vec![0.0f64; total_dim];
        let mut sum_sq = vec![0.0f64; total_dim];
        let n = (curve.r - 1) as f64;
        let mut raw = vec![0.0f64; total_dim];

        for &(x, y) in &curve.pairs {
            for &yy in &[y, curve.p - y] {
                eval_raw_features(curve, bits_dim, x, yy, &mut raw);
                for j in 0..total_dim {
                    sum[j] += raw[j];
                    sum_sq[j] += raw[j] * raw[j];
                }
            }
        }

        let mut means = vec![0.0f64; total_dim];
        let mut inv_stds = vec![0.0f64; total_dim];
        for j in 0..total_dim {
            let mu = sum[j] / n;
            let var = (sum_sq[j] / n - mu * mu).max(0.0);
            let std = var.sqrt();
            assert!(std > 1e-9, "degenerate feature coordinate {j}");
            means[j] = mu;
            inv_stds[j] = 1.0 / std;
        }

        Self {
            bits_dim,
            total_dim,
            means,
            inv_stds,
        }
    }

    fn eval_standardized(&self, curve: &Curve, x: u64, y: u64, out: &mut [f64]) {
        eval_raw_features(curve, self.bits_dim, x, y, out);
        for (j, slot) in out.iter_mut().enumerate().take(self.total_dim) {
            *slot = (*slot - self.means[j]) * self.inv_stds[j];
        }
    }
}

fn eval_raw_features(curve: &Curve, bits_dim: usize, x: u64, y: u64, out: &mut [f64]) {
    for (k, slot) in out.iter_mut().enumerate().take(bits_dim) {
        *slot = ((x >> k) & 1) as f64;
    }
    let grid_offset = bits_dim;
    for slot in out.iter_mut().skip(grid_offset).take(16) {
        *slot = 0.0;
    }
    let ix = ((4 * x) / curve.p).min(3) as usize;
    let iy = ((4 * y) / curve.p).min(3) as usize;
    out[grid_offset + ix * 4 + iy] = 1.0;

    let leg_offset = bits_dim + 16;
    for c in 0..16u64 {
        let xc = add_mod(x, c, curve.p);
        out[leg_offset + c as usize] = curve.leg[xc as usize] as f64;
    }
}

#[derive(Clone, Copy, Debug)]
struct SpanSpectral {
    lambda_m: f64,
    resid_m: f64,
    lambda_e2: f64,
    resid_e2: f64,
}

#[derive(Clone, Debug)]
struct SubsetEval {
    distinct_sums: usize,
    add_energy: u64,
    spans: [SpanSpectral; 4], // bits, grid, legendre, combined
}

fn power_iteration_top_eigen(mat: &[f64], dim: usize, steps: usize) -> (f64, f64) {
    let mut v = vec![0.0f64; dim];
    let mut norm_sq = 0.0f64;
    for (k, slot) in v.iter_mut().enumerate() {
        let val = 1.0 + 0.1 * ((k + 1) as f64 / dim as f64);
        *slot = val;
        norm_sq += val * val;
    }
    let inv_n = 1.0 / norm_sq.sqrt();
    for slot in &mut v {
        *slot *= inv_n;
    }

    let mut w = vec![0.0f64; dim];
    for _ in 0..steps {
        for i in 0..dim {
            let row = &mat[i * dim..(i + 1) * dim];
            let mut acc = 0.0f64;
            for j in 0..dim {
                acc += row[j] * v[j];
            }
            w[i] = acc;
        }
        let w_norm = w.iter().map(|x| x * x).sum::<f64>().sqrt();
        if w_norm == 0.0 {
            return (0.0, 0.0);
        }
        let inv_w = 1.0 / w_norm;
        for i in 0..dim {
            v[i] = w[i] * inv_w;
        }
    }

    // Final Rayleigh quotient and residual
    for i in 0..dim {
        let row = &mat[i * dim..(i + 1) * dim];
        let mut acc = 0.0f64;
        for j in 0..dim {
            acc += row[j] * v[j];
        }
        w[i] = acc;
    }
    let lambda: f64 = v.iter().zip(w.iter()).map(|(a, b)| a * b).sum();
    let resid = w
        .iter()
        .zip(v.iter())
        .map(|(wi, vi)| {
            let d = wi - lambda * vi;
            d * d
        })
        .sum::<f64>()
        .sqrt();
    (lambda, resid)
}

fn extract_block(mat: &[f64], full_dim: usize, start: usize, len: usize) -> Vec<f64> {
    let mut block = vec![0.0f64; len * len];
    for i in 0..len {
        let src_row = &mat[(start + i) * full_dim + start..(start + i) * full_dim + start + len];
        block[i * len..(i + 1) * len].copy_from_slice(src_row);
    }
    block
}

fn evaluate_subset(
    curve: &Curve,
    stats: &FeatureStats,
    subset: &[Point],
    counts: &mut [u32],
    touched: &mut Vec<(usize, u64, u64)>,
    ops: &mut OpCounters,
) -> SubsetEval {
    let m = subset.len();
    let n_aff = (m * (m - 1)) as f64;
    touched.clear();

    for i in 0..m {
        let s_diag = curve.add(subset[i], subset[i], ops);
        if let Point::Affine(x, y) = s_diag {
            let idx = curve.point_index(x, y);
            if counts[idx] == 0 {
                touched.push((idx, x, y));
            }
            counts[idx] += 1;
        }
        for j in (i + 1)..m {
            let s = curve.add(subset[i], subset[j], ops);
            if let Point::Affine(x, y) = s {
                let idx = curve.point_index(x, y);
                if counts[idx] == 0 {
                    touched.push((idx, x, y));
                }
                counts[idx] += 2;
            }
        }
    }

    let d = stats.total_dim;
    let mut mat_m = vec![0.0f64; d * d];
    let mut mat_e2 = vec![0.0f64; d * d];
    let mut phi = vec![0.0f64; d];
    let mut add_energy = 0u64;
    let mut sum_c = 0u64;
    let distinct_sums = touched.len();

    for &(idx, x, y) in touched.iter() {
        let c = counts[idx] as u64;
        counts[idx] = 0; // reset immediately
        sum_c += c;
        add_energy += c * c;
        let w_m = (c as f64) / n_aff;
        let w_e2 = ((c * c) as f64) / n_aff;

        stats.eval_standardized(curve, x, y, &mut phi);
        for i in 0..d {
            let pi_m = w_m * phi[i];
            let pi_e2 = w_e2 * phi[i];
            let row_m = &mut mat_m[i * d..(i + 1) * d];
            let row_e2 = &mut mat_e2[i * d..(i + 1) * d];
            for j in i..d {
                let pj = phi[j];
                row_m[j] += pi_m * pj;
                row_e2[j] += pi_e2 * pj;
            }
        }
    }
    assert_eq!(sum_c, (m * (m - 1)) as u64);

    // Symmetrize lower triangles
    for i in 0..d {
        for j in 0..i {
            mat_m[i * d + j] = mat_m[j * d + i];
            mat_e2[i * d + j] = mat_e2[j * d + i];
        }
    }

    let b_dim = stats.bits_dim;
    let ranges = [(0, b_dim), (b_dim, 16), (b_dim + 16, 16), (0, d)];
    let mut spans = [SpanSpectral {
        lambda_m: 0.0,
        resid_m: 0.0,
        lambda_e2: 0.0,
        resid_e2: 0.0,
    }; 4];

    for (s_idx, &(start, len)) in ranges.iter().enumerate() {
        let (lm, rm, le, re) = if len == d {
            let (lm, rm) = power_iteration_top_eigen(&mat_m, d, POWER_ITER_STEPS);
            let (le, re) = power_iteration_top_eigen(&mat_e2, d, POWER_ITER_STEPS);
            (lm, rm, le, re)
        } else {
            let bm = extract_block(&mat_m, d, start, len);
            let be = extract_block(&mat_e2, d, start, len);
            let (lm, rm) = power_iteration_top_eigen(&bm, len, POWER_ITER_STEPS);
            let (le, re) = power_iteration_top_eigen(&be, len, POWER_ITER_STEPS);
            (lm, rm, le, re)
        };
        spans[s_idx] = SpanSpectral {
            lambda_m: lm,
            resid_m: rm,
            lambda_e2: le,
            resid_e2: re,
        };
    }

    SubsetEval {
        distinct_sums,
        add_energy,
        spans,
    }
}

fn subset_size_for_beta(r: u64, beta: f64) -> usize {
    let raw = (r as f64).powf(beta);
    let half = (raw / 2.0).round().max(2.0) as usize;
    half * 2
}

fn build_x_interval_subset(curve: &Curve, m: usize) -> Vec<Point> {
    let half = m / 2;
    let mut pts = Vec::with_capacity(m);
    for &(x, y) in curve.pairs.iter().take(half) {
        pts.push(Point::Affine(x, y));
        pts.push(Point::Affine(x, curve.p - y));
    }
    pts
}

fn build_planted_ap_subset(curve: &Curve, m: usize, ops: &mut OpCounters) -> Vec<Point> {
    let half = m / 2;
    let (gx, gy) = curve.pairs[0];
    let g = Point::Affine(gx, gy);
    let mut pts = Vec::with_capacity(m);
    let mut cur = Point::Inf;
    for _ in 1..=half {
        cur = curve.add(cur, g, ops);
        pts.push(cur);
        pts.push(curve.neg(cur));
    }
    pts
}

fn build_random_neg_closed_subset(curve: &Curve, m: usize, seed: u64) -> Vec<Point> {
    let half = m / 2;
    let n_pairs = curve.pairs.len();
    let mut indices: Vec<usize> = (0..n_pairs).collect();
    let mut rng = SplitMix64::new(seed);
    // Partial Fisher-Yates for exact uniform sampling without replacement
    for i in 0..half {
        let j = i + (rng.next_u64() as usize % (n_pairs - i));
        indices.swap(i, j);
    }
    let mut pts = Vec::with_capacity(m);
    for &idx in indices.iter().take(half) {
        let (x, y) = curve.pairs[idx];
        pts.push(Point::Affine(x, y));
        pts.push(Point::Affine(x, curve.p - y));
    }
    pts
}

fn mean_std(vals: &[f64]) -> (f64, f64) {
    let n = vals.len() as f64;
    let mu = vals.iter().sum::<f64>() / n;
    let var = vals.iter().map(|v| (v - mu) * (v - mu)).sum::<f64>() / (n - 1.0);
    (mu, var.sqrt())
}

fn z_and_p(val: f64, nulls: &[f64]) -> (f64, f64, f64, f64) {
    let (mu, sd) = mean_std(nulls);
    let z = if sd > 0.0 { (val - mu) / sd } else { 0.0 };
    let dist = (val - mu).abs();
    let ge = nulls.iter().filter(|&&v| (v - mu).abs() >= dist).count();
    let p_emp = (1 + ge) as f64 / (nulls.len() + 1) as f64;
    (z, p_emp, mu, sd)
}

fn run_otto_single(arm: &str, seed: u64, prime: u64, beta_idx: usize, span_name: &str) {
    let span_idx = match span_name {
        "bits" => 0,
        "grid" => 1,
        "legendre" => 2,
        "combined" => 3,
        _ => panic!("unknown span: {span_name}"),
    };
    let beta = BETAS[beta_idx];
    let curve = Curve::select_ordinary_prime_order(prime);
    let stats = FeatureStats::compute(&curve);
    let m = subset_size_for_beta(curve.r, beta);
    let mut ops = OpCounters::default();
    let mut counts = vec![0u32; (curve.p as usize) * 2];
    let mut touched = Vec::new();

    let subset = match arm {
        "x_interval" => build_x_interval_subset(&curve, m),
        "planted" => build_planted_ap_subset(&curve, m, &mut ops),
        "null" => {
            let s = SplitMix64::mix_once(ROOT_SEED ^ (prime << 20) ^ ((beta_idx as u64) << 12) ^ seed);
            build_random_neg_closed_subset(&curve, m, s)
        }
        "aa" => {
            let s = SplitMix64::mix_once(
                ROOT_SEED ^ (prime << 20) ^ ((beta_idx as u64) << 12) ^ (0xAA0000 + seed),
            );
            build_random_neg_closed_subset(&curve, m, s)
        }
        _ => panic!("unknown arm: {arm}"),
    };

    let eval = evaluate_subset(&curve, &stats, &subset, &mut counts, &mut touched, &mut ops);
    let sp = eval.spans[span_idx];
    let lambda_e2_ppm = (sp.lambda_e2 * 1_000_000.0).round() as i64;
    let lambda_m_ppm = (sp.lambda_m * 1_000_000.0).round() as i64;
    println!(
        "{{\"lambda_e2_ppm\":{},\"lambda_m_ppm\":{},\"add_energy\":{},\"distinct_sums\":{},\"group_ops\":{}}}",
        lambda_e2_ppm, lambda_m_ppm, eval.add_energy, eval.distinct_sums, ops.group_ops
    );
}

fn run_full(out_path: Option<&str>) {
    let t0 = Instant::now();
    let span_names = ["bits", "grid", "legendre", "combined"];
    let mut total_ops = OpCounters::default();
    let mut json = String::new();
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"MOON-8-20261220\",\n");
    json.push_str("  \"standing\": \"pcc:unverified\",\n");
    json.push_str(&format!("  \"num_nulls\": {},\n", NUM_NULLS));
    json.push_str(&format!("  \"power_iter_steps\": {},\n", POWER_ITER_STEPS));

    let mut curves_json = Vec::new();
    let mut cells_json = Vec::new();
    let mut max_abs_z_e2 = 0.0f64;
    let mut max_abs_z_m = 0.0f64;
    let mut min_planted_z_e2 = f64::INFINITY;
    let mut aa_abs_ge3 = 0usize;
    let mut falsifier_counts = [[0usize; 2]; 4]; // [span][beta_idx] -> count of primes with |z|>=3

    for &p in &PRIMES {
        let curve = Curve::select_ordinary_prime_order(p);
        let stats = FeatureStats::compute(&curve);
        curves_json.push(format!(
            "    {{\"p\": {}, \"a\": {}, \"b\": {}, \"r\": {}, \"j_inv\": {}, \"bits_dim\": {}, \"combined_dim\": {}}}",
            curve.p, curve.a, curve.b, curve.r, curve.j_inv, stats.bits_dim, stats.total_dim
        ));

        let mut counts = vec![0u32; (curve.p as usize) * 2];
        let mut touched = Vec::new();

        for (beta_idx, &beta) in BETAS.iter().enumerate() {
            let m = subset_size_for_beta(curve.r, beta);
            let mut cell_ops = OpCounters::default();

            let v_sub = build_x_interval_subset(&curve, m);
            let v_eval = evaluate_subset(&curve, &stats, &v_sub, &mut counts, &mut touched, &mut cell_ops);

            let p_sub = build_planted_ap_subset(&curve, m, &mut cell_ops);
            let p_eval = evaluate_subset(&curve, &stats, &p_sub, &mut counts, &mut touched, &mut cell_ops);

            let aa_seed = SplitMix64::mix_once(
                ROOT_SEED ^ (p << 20) ^ ((beta_idx as u64) << 12) ^ 0xAA0001,
            );
            let aa_sub = build_random_neg_closed_subset(&curve, m, aa_seed);
            let aa_eval = evaluate_subset(&curve, &stats, &aa_sub, &mut counts, &mut touched, &mut cell_ops);

            let mut null_evals = Vec::with_capacity(NUM_NULLS);
            for k in 0..NUM_NULLS {
                let seed = SplitMix64::mix_once(
                    ROOT_SEED ^ (p << 20) ^ ((beta_idx as u64) << 12) ^ ((k + 1) as u64),
                );
                let r_sub = build_random_neg_closed_subset(&curve, m, seed);
                let r_eval = evaluate_subset(&curve, &stats, &r_sub, &mut counts, &mut touched, &mut cell_ops);
                null_evals.push(r_eval);
            }

            total_ops.group_ops += cell_ops.group_ops;
            total_ops.field_muls += cell_ops.field_muls;
            total_ops.field_invs += cell_ops.field_invs;

            let null_energies: Vec<f64> = null_evals.iter().map(|e| e.add_energy as f64).collect();
            let (z_energy_v, _, mu_energy, sd_energy) = z_and_p(v_eval.add_energy as f64, &null_energies);
            let (z_energy_planted, _, _, _) = z_and_p(p_eval.add_energy as f64, &null_energies);

            for (s_idx, &span_name) in span_names.iter().enumerate() {
                let null_e2: Vec<f64> = null_evals.iter().map(|e| e.spans[s_idx].lambda_e2).collect();
                let null_m: Vec<f64> = null_evals.iter().map(|e| e.spans[s_idx].lambda_m).collect();

                let (z_e2, p_e2, mu_e2, sd_e2) = z_and_p(v_eval.spans[s_idx].lambda_e2, &null_e2);
                let (z_m, p_m, mu_m, sd_m) = z_and_p(v_eval.spans[s_idx].lambda_m, &null_m);
                let (z_e2_planted, _, _, _) = z_and_p(p_eval.spans[s_idx].lambda_e2, &null_e2);
                let (z_m_planted, _, _, _) = z_and_p(p_eval.spans[s_idx].lambda_m, &null_m);
                let (z_e2_aa, p_e2_aa, _, _) = z_and_p(aa_eval.spans[s_idx].lambda_e2, &null_e2);
                let (z_m_aa, _, _, _) = z_and_p(aa_eval.spans[s_idx].lambda_m, &null_m);

                max_abs_z_e2 = max_abs_z_e2.max(z_e2.abs());
                max_abs_z_m = max_abs_z_m.max(z_m.abs());
                min_planted_z_e2 = min_planted_z_e2.min(z_e2_planted);
                if z_e2_aa.abs() >= 3.0 {
                    aa_abs_ge3 += 1;
                }
                if z_e2.abs() >= 3.0 || z_m.abs() >= 3.0 {
                    falsifier_counts[s_idx][beta_idx] += 1;
                }

                cells_json.push(format!(
                    "    {{\n      \"p\": {}, \"beta\": {:.1}, \"m\": {}, \"span\": \"{}\",\n      \"lambda_e2_v\": {:.8}, \"null_e2_mean\": {:.8}, \"null_e2_std\": {:.8}, \"z_e2\": {:.4}, \"p_emp_e2\": {:.4}, \"resid_e2\": {:.3e},\n      \"lambda_m_v\": {:.8}, \"null_m_mean\": {:.8}, \"null_m_std\": {:.8}, \"z_m\": {:.4}, \"p_emp_m\": {:.4}, \"resid_m\": {:.3e},\n      \"planted_lambda_e2\": {:.8}, \"planted_z_e2\": {:.4}, \"planted_z_m\": {:.4},\n      \"aa_z_e2\": {:.4}, \"aa_p_emp_e2\": {:.4}, \"aa_z_m\": {:.4},\n      \"add_energy_v\": {}, \"add_energy_null_mean\": {:.2}, \"add_energy_null_std\": {:.2}, \"add_energy_z_v\": {:.4}, \"add_energy_planted\": {}, \"add_energy_z_planted\": {:.4},\n      \"distinct_sums_v\": {}, \"distinct_sums_planted\": {}\n    }}",
                    p, beta, m, span_name,
                    v_eval.spans[s_idx].lambda_e2, mu_e2, sd_e2, z_e2, p_e2, v_eval.spans[s_idx].resid_e2,
                    v_eval.spans[s_idx].lambda_m, mu_m, sd_m, z_m, p_m, v_eval.spans[s_idx].resid_m,
                    p_eval.spans[s_idx].lambda_e2, z_e2_planted, z_m_planted,
                    z_e2_aa, p_e2_aa, z_m_aa,
                    v_eval.add_energy, mu_energy, sd_energy, z_energy_v, p_eval.add_energy, z_energy_planted,
                    v_eval.distinct_sums, p_eval.distinct_sums
                ));
            }
        }
    }

    let mut falsifier_fired = false;
    for row in &falsifier_counts {
        for &cnt in row {
            if cnt >= 2 {
                falsifier_fired = true;
            }
        }
    }
    let elapsed_s = t0.elapsed().as_secs_f64();

    json.push_str("  \"curves\": [\n");
    json.push_str(&curves_json.join(",\n"));
    json.push_str("\n  ],\n");
    json.push_str("  \"summary\": {\n");
    json.push_str(&format!("    \"max_abs_z_e2\": {:.4},\n", max_abs_z_e2));
    json.push_str(&format!("    \"max_abs_z_m\": {:.4},\n", max_abs_z_m));
    json.push_str(&format!("    \"min_planted_z_e2\": {:.4},\n", min_planted_z_e2));
    json.push_str(&format!("    \"aa_cells_abs_z_e2_ge_3\": {},\n", aa_abs_ge3));
    json.push_str(&format!("    \"p1_holds\": {},\n", max_abs_z_e2 < 3.0 && max_abs_z_m < 3.0));
    json.push_str(&format!("    \"p2_holds\": {},\n", min_planted_z_e2 >= 5.0));
    json.push_str(&format!("    \"p3_holds\": {},\n", aa_abs_ge3 <= 1));
    json.push_str(&format!("    \"falsifier_fired\": {},\n", falsifier_fired));
    json.push_str(&format!("    \"total_group_ops\": {},\n", total_ops.group_ops));
    json.push_str(&format!("    \"total_field_muls\": {},\n", total_ops.field_muls));
    json.push_str(&format!("    \"total_field_invs\": {},\n", total_ops.field_invs));
    json.push_str(&format!("    \"wall_seconds\": {:.4}\n", elapsed_s));
    json.push_str("  },\n");
    json.push_str("  \"cells\": [\n");
    json.push_str(&cells_json.join(",\n"));
    json.push_str("\n  ]\n}\n");

    if let Some(path) = out_path {
        fs::write(path, &json).expect("failed to write output json");
    } else {
        print!("{json}");
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() > 1 && args[1] == "--otto-arm" {
        let mut arm = "";
        let mut seed = 1u64;
        let mut prime = 65537u64;
        let mut beta_idx = 0usize;
        let mut span = "combined";
        let mut i = 1;
        while i < args.len() {
            match args[i].as_str() {
                "--otto-arm" => {
                    arm = &args[i + 1];
                    i += 2;
                }
                "--seed" => {
                    seed = args[i + 1].parse().expect("bad seed");
                    i += 2;
                }
                "--prime" => {
                    prime = args[i + 1].parse().expect("bad prime");
                    i += 2;
                }
                "--beta-idx" => {
                    beta_idx = args[i + 1].parse().expect("bad beta-idx");
                    i += 2;
                }
                "--span" => {
                    span = &args[i + 1];
                    i += 2;
                }
                other => panic!("unknown arg: {other}"),
            }
        }
        run_otto_single(arm, seed, prime, beta_idx, span);
        return;
    }

    let mut out_path: Option<&str> = None;
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" {
            out_path = Some(&args[i + 1]);
            i += 2;
        } else {
            panic!("unknown arg: {}", args[i]);
        }
    }
    run_full(out_path);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn field_and_sqrt_work_for_both_primes() {
        for &p in &PRIMES {
            let leg = build_legendre_table(p);
            for a in 1..200u64 {
                let inv = inv_mod(a, p);
                assert_eq!(mul_mod(a, inv, p), 1);
                let sq = mul_mod(a, a, p);
                assert_eq!(leg[sq as usize], 1);
                let root = sqrt_mod(sq, p, &leg).expect("square must have root");
                assert_eq!(mul_mod(root, root, p), sq);
            }
        }
    }

    #[test]
    fn curve_selection_and_group_law() {
        let curve = Curve::select_ordinary_prime_order(65537);
        assert!(is_prime_u64(curve.r));
        assert_ne!(curve.r, curve.p);
        assert_ne!(curve.j_inv, 0);
        assert_ne!(curve.j_inv, 1728 % curve.p);

        let mut ops = OpCounters::default();
        let (gx, gy) = curve.pairs[0];
        let g = Point::Affine(gx, gy);
        assert!(curve.is_on_curve(g));
        assert_eq!(curve.add(g, curve.neg(g), &mut ops), Point::Inf);
        assert_eq!(curve.scalar_mul(curve.r, g, &mut ops), Point::Inf);
        assert_ne!(curve.scalar_mul(curve.r - 1, g, &mut ops), Point::Inf);
    }

    #[test]
    fn feature_standardization_exact_zero_mean_unit_var() {
        let curve = Curve::select_ordinary_prime_order(65537);
        let stats = FeatureStats::compute(&curve);
        let mut phi = vec![0.0f64; stats.total_dim];
        let mut sum = vec![0.0f64; stats.total_dim];
        let mut sum_sq = vec![0.0f64; stats.total_dim];
        let n = (curve.r - 1) as f64;
        for &(x, y) in &curve.pairs {
            for &yy in &[y, curve.p - y] {
                stats.eval_standardized(&curve, x, yy, &mut phi);
                for j in 0..stats.total_dim {
                    sum[j] += phi[j];
                    sum_sq[j] += phi[j] * phi[j];
                }
            }
        }
        for j in 0..stats.total_dim {
            assert!((sum[j] / n).abs() < 1e-10);
            assert!((sum_sq[j] / n - 1.0).abs() < 1e-10);
        }
    }

    #[test]
    fn power_iteration_matches_gram_rayleigh_identity() {
        // 3x3 PSD matrix A^T A with known top eigenvalue
        let a = [
            [2.0f64, 1.0, 0.0],
            [0.0, 3.0, 1.0],
            [1.0, 0.0, 2.0],
        ];
        let mut gram = vec![0.0f64; 9];
        for j in 0..3 {
            for k in 0..3 {
                let mut s = 0.0;
                for row in &a {
                    s += row[j] * row[k];
                }
                gram[j * 3 + k] = s;
            }
        }
        let (lam, resid) = power_iteration_top_eigen(&gram, 3, 200);
        assert!(resid < 1e-10);
        assert!(lam > 10.0 && lam < 12.5);

        // Verify v^T (A^T A) v == ||A v||^2 for arbitrary v
        let v = [1.5f64, -2.0, 0.75];
        let mut av_norm_sq = 0.0;
        for row in &a {
            let dot = row[0] * v[0] + row[1] * v[1] + row[2] * v[2];
            av_norm_sq += dot * dot;
        }
        let mut quad = 0.0;
        for j in 0..3 {
            for k in 0..3 {
                quad += v[j] * gram[j * 3 + k] * v[k];
            }
        }
        assert!((quad - av_norm_sq).abs() < 1e-12);
    }

    #[test]
    fn planted_ap_has_much_higher_additive_energy_than_x_interval() {
        let curve = Curve::select_ordinary_prime_order(65537);
        let stats = FeatureStats::compute(&curve);
        let m = subset_size_for_beta(curve.r, 0.3);
        let mut ops = OpCounters::default();
        let mut counts = vec![0u32; (curve.p as usize) * 2];
        let mut touched = Vec::new();
        let v_sub = build_x_interval_subset(&curve, m);
        let p_sub = build_planted_ap_subset(&curve, m, &mut ops);
        let v_eval = evaluate_subset(&curve, &stats, &v_sub, &mut counts, &mut touched, &mut ops);
        let p_eval = evaluate_subset(&curve, &stats, &p_sub, &mut counts, &mut touched, &mut ops);
        assert!(p_eval.add_energy > v_eval.add_energy * 3);
        assert!(p_eval.spans[3].lambda_e2 > v_eval.spans[3].lambda_e2 * 2.0);
    }
}
