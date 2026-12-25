#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::env;
use std::fs;
use std::time::Instant;

// --- Deterministic PRNG (SplitMix64) ---
#[derive(Clone, Debug)]
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn next_range(&mut self, upper: u64) -> u64 {
        assert!(upper > 0);
        let threshold = upper.wrapping_neg() % upper;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % upper;
            }
        }
    }
}

// --- Charged F_p operation counter ---
#[derive(Clone, Copy, Debug, Default)]
struct OpCounter {
    mul: u64,
    sqr: u64,
    inv: u64,
    add_sub: u64,
}

impl OpCounter {
    fn total(&self) -> u64 {
        self.mul + self.sqr + self.inv + self.add_sub
    }
}

// --- Field arithmetic mod prime p (< 2^31) ---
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
fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = fp_mul(res, base, p);
        }
        base = fp_mul(base, base, p);
        exp >>= 1;
    }
    res
}

fn fp_inv(a: u64, p: u64) -> u64 {
    assert!(!a.is_multiple_of(p), "division by zero mod {}", p);
    // Extended Euclidean algorithm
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
    assert_eq!(r, 1);
    if t < 0 { t += p as i128; }
    t as u64
}

fn legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = fp_pow(a, (p - 1) / 2, p);
    if r == 1 { 1 } else { -1 }
}

fn is_prime(n: u64) -> bool {
    if n < 2 { return false; }
    if n == 2 || n == 3 { return true; }
    if n.is_multiple_of(2) || n.is_multiple_of(3) { return false; }
    let mut d = 5u64;
    while d * d <= n {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

// --- Short Weierstrass curve E(F_p): y^2 = x^3 + a*x + b ---
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    g: Point,
}

impl Curve {
    fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                if x >= self.p || y >= self.p { return false; }
                let lhs = fp_mul(y, y, self.p);
                let x2 = fp_mul(x, x, self.p);
                let x3 = fp_mul(x2, x, self.p);
                let ax = fp_mul(self.a, x, self.p);
                let rhs = fp_add(fp_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    fn add(&self, p1: Point, p2: Point) -> Point {
        let mut dummy = OpCounter::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    fn add_counted(&self, p1: Point, p2: Point, ops: &mut OpCounter) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if fp_add(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    // Doubling
                    ops.sqr += 1;
                    let x1_sq = fp_mul(x1, x1, p);
                    ops.add_sub += 3;
                    let three_x1_sq = fp_add(fp_add(x1_sq, x1_sq, p), x1_sq, p);
                    let num = fp_add(three_x1_sq, self.a, p);
                    let den = fp_add(y1, y1, p);
                    ops.inv += 1;
                    let inv_den = fp_inv(den, p);
                    ops.mul += 1;
                    let lam = fp_mul(num, inv_den, p);
                    ops.sqr += 1;
                    let lam_sq = fp_mul(lam, lam, p);
                    ops.add_sub += 2;
                    let x3 = fp_sub(fp_sub(lam_sq, x1, p), x1, p);
                    ops.add_sub += 2;
                    ops.mul += 1;
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                } else {
                    ops.add_sub += 2;
                    let num = fp_sub(y2, y1, p);
                    let den = fp_sub(x2, x1, p);
                    ops.inv += 1;
                    let inv_den = fp_inv(den, p);
                    ops.mul += 1;
                    let lam = fp_mul(num, inv_den, p);
                    ops.sqr += 1;
                    let lam_sq = fp_mul(lam, lam, p);
                    ops.add_sub += 2;
                    let x3 = fp_sub(fp_sub(lam_sq, x1, p), x2, p);
                    ops.add_sub += 2;
                    ops.mul += 1;
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut dummy = OpCounter::default();
        self.scalar_mul_counted(&mut k, &mut base, &mut dummy)
    }

    fn scalar_mul_counted(&self, k: &mut u64, base: &mut Point, ops: &mut OpCounter) -> Point {
        let mut res = Point::Inf;
        let mut acc = *base;
        let mut n = *k;
        while n > 0 {
            if n & 1 == 1 {
                res = self.add_counted(res, acc, ops);
            }
            n >>= 1;
            if n > 0 {
                acc = self.add_counted(acc, acc, ops);
            }
        }
        res
    }
}

fn find_prime_order_curve(p: u64) -> Curve {
    let a = 1u64;
    for b in 1..p {
        // Non-singular: 4a^3 + 27b^2 != 0 mod p
        let four_a3 = fp_mul(4, fp_mul(a, fp_mul(a, a, p), p), p);
        let twentyseven_b2 = fp_mul(27, fp_mul(b, b, p), p);
        let disc = fp_add(four_a3, twentyseven_b2, p);
        if disc == 0 {
            continue;
        }
        // Exclude j = 0 (a == 0) and j = 1728 (b == 0)
        if a == 0 || b == 0 {
            continue;
        }
        // Exact order via Legendre symbol sum
        let mut trace_sum: i64 = 0;
        for x in 0..p {
            let x2 = fp_mul(x, x, p);
            let rhs = fp_add(fp_add(fp_mul(x2, x, p), fp_mul(a, x, p), p), b, p);
            trace_sum += legendre(rhs, p) as i64;
        }
        let order_signed = (p as i64) + 1 + trace_sum;
        if order_signed <= 2 {
            continue;
        }
        let r = order_signed as u64;
        // Require prime order, non-anomalous (r != p), non-supersingular (r != p + 1)
        if is_prime(r) && r != p && r != p + 1 {
            // Pick smallest x >= 1 with a point on E(F_p)
            for x in 1..p {
                let x2 = fp_mul(x, x, p);
                let rhs = fp_add(fp_add(fp_mul(x2, x, p), fp_mul(a, x, p), p), b, p);
                if legendre(rhs, p) == 1 {
                    // Since p == 3 (mod 4) or general Tonelli-Shanks:
                    let y = fp_sqrt(rhs, p);
                    let y_min = y.min(p - y);
                    let g = Point::Affine(x, y_min);
                    let c = Curve { p, a, b, r, g };
                    assert!(c.is_on_curve(g));
                    assert_eq!(c.scalar_mul(r, g), Point::Inf);
                    return c;
                }
            }
        }
    }
    panic!("no prime-order curve found for p = {}", p);
}

fn fp_sqrt(n: u64, p: u64) -> u64 {
    if n == 0 { return 0; }
    if p % 4 == 3 {
        let r = fp_pow(n, (p + 1) / 4, p);
        assert_eq!(fp_mul(r, r, p), n % p);
        return r;
    }
    // Tonelli-Shanks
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
    let mut c = fp_pow(z, q, p);
    let mut t = fp_pow(n, q, p);
    let mut r = fp_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut temp = fp_mul(t, t, p);
        while temp != 1 {
            temp = fp_mul(temp, temp, p);
            i += 1;
        }
        let b = fp_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = fp_mul(b, b, p);
        t = fp_mul(t, c, p);
        r = fp_mul(r, b, p);
    }
    assert_eq!(fp_mul(r, r, p), n % p);
    r
}

// --- Flat discrete-log table & point table for O(1) uniform sampling and planted control ---
struct CurveTable {
    curve: Curve,
    // points[k] = [k]G for k = 0..r-1
    points: Vec<Point>,
    // dlog_flat[2 * x + (y & 1)] = k for affine (x, y)
    dlog_flat: Vec<u64>,
}

impl CurveTable {
    fn build(curve: Curve) -> Self {
        let r = curve.r as usize;
        let p = curve.p as usize;
        let mut points = Vec::with_capacity(r);
        let mut dlog_flat = vec![u64::MAX; 2 * p];
        let mut cur = Point::Inf;
        for k in 0..r {
            points.push(cur);
            if let Point::Affine(x, y) = cur {
                let idx = 2 * (x as usize) + ((y & 1) as usize);
                dlog_flat[idx] = k as u64;
            }
            cur = curve.add(cur, curve.g);
        }
        assert_eq!(cur, Point::Inf, "group order check failed for p={}", curve.p);
        Self { curve, points, dlog_flat }
    }

    #[inline]
    fn dlog(&self, pt: Point) -> u64 {
        match pt {
            Point::Inf => 0,
            Point::Affine(x, y) => {
                let v = self.dlog_flat[2 * (x as usize) + ((y & 1) as usize)];
                debug_assert_ne!(v, u64::MAX);
                v
            }
        }
    }
}

// --- Filters ---
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum FilterKind {
    XModM,
    YParityXBucket,
    LegendreXChain,
    SlopeChordHash,
    XHighBits,
    PlantedLogModM,
    UniformRandomNull,
}

impl FilterKind {
    fn name(&self) -> &'static str {
        match self {
            FilterKind::XModM => "x_mod_M",
            FilterKind::YParityXBucket => "y_parity_x_bucket",
            FilterKind::LegendreXChain => "legendre_x_chain",
            FilterKind::SlopeChordHash => "slope_chord_hash",
            FilterKind::XHighBits => "x_high_bits",
            FilterKind::PlantedLogModM => "planted_log_mod_M_control",
            FilterKind::UniformRandomNull => "uniform_random_null",
        }
    }

    fn is_public(&self) -> bool {
        !matches!(self, FilterKind::PlantedLogModM | FilterKind::UniformRandomNull)
    }

    fn effective_m(&self, m: usize) -> usize {
        match self {
            FilterKind::LegendreXChain => m.min(8),
            _ => m,
        }
    }

    fn all() -> [FilterKind; 7] {
        [
            FilterKind::XModM,
            FilterKind::YParityXBucket,
            FilterKind::LegendreXChain,
            FilterKind::SlopeChordHash,
            FilterKind::XHighBits,
            FilterKind::PlantedLogModM,
            FilterKind::UniformRandomNull,
        ]
    }
}

fn eval_filter(
    kind: FilterKind,
    pt: Point,
    k_opt: Option<u64>,
    p: u64,
    m: usize,
    rng: &mut SplitMix64,
) -> usize {
    let (x, y) = match pt {
        Point::Inf => return 0,
        Point::Affine(x, y) => (x, y),
    };
    match kind {
        FilterKind::XModM => (x as usize) % m,
        FilterKind::YParityXBucket => {
            let half = m / 2;
            let bit = (y & 1) as usize;
            let x_b = ((x as u128 * half as u128) / p as u128) as usize;
            bit * half + x_b.min(half - 1)
        }
        FilterKind::LegendreXChain => {
            let b0 = if legendre(x, p) == 1 { 1usize } else { 0usize };
            let xm1 = fp_sub(x, 1, p);
            let xp1 = fp_add(x, 1, p);
            let b1 = if legendre(xm1, p) == 1 { 1usize } else { 0usize };
            let b2 = if legendre(xp1, p) == 1 { 1usize } else { 0usize };
            (b0 | (b1 << 1) | (b2 << 2)) % m
        }
        FilterKind::SlopeChordHash => {
            if x == 0 {
                0
            } else {
                let s = fp_mul(y, fp_inv(x, p), p);
                (s as usize) % m
            }
        }
        FilterKind::XHighBits => (((x as u128) * (m as u128)) / (p as u128)) as usize,
        FilterKind::PlantedLogModM => {
            let k = k_opt.expect("dlog required for planted control");
            (k as usize) % m
        }
        FilterKind::UniformRandomNull => rng.next_range(m as u64) as usize,
    }
}

// --- Variance & Mutual Information Metrics ---
#[derive(Clone, Debug)]
struct FilterResult {
    p: u64,
    r: u64,
    m: usize,
    m_eff: usize,
    filter: &'static str,
    is_public: bool,
    n_pairs: u64,
    w_marg_raw: f64,
    w_marg_unb: f64,
    w_cond_raw: f64,
    w_cond_unb: f64,
    w_cond_raw_eff: f64,
    w_cond_unb_eff: f64,
    i_cond_raw_bits: f64,
    i_cond_mm_bits: f64,
    w_nonwrap_unb: Option<f64>,
    i_nonwrap_mm_bits: Option<f64>,
}

fn compute_variance_stats(
    counts: &[u64],
    pair_totals: &[u64],
    out_totals: &[u64],
    in_totals: &[u64],
    total: u64,
    m: usize,
    m_eff: usize,
) -> (f64, f64, f64, f64, f64, f64, f64, f64) {
    let total_f = total as f64;
    let m_f = m as f64;
    let me_f = m_eff as f64;

    // Marginal W of h(P)
    let mut sum_sq_marg = 0.0f64;
    let mut sum_col_marg = 0.0f64;
    for &c in in_totals {
        let cf = c as f64;
        sum_sq_marg += (cf / total_f) * (cf / total_f);
        sum_col_marg += cf * (cf - 1.0);
    }
    let w_marg_raw = m_f * sum_sq_marg - 1.0;
    let w_marg_unb = if total >= 2 {
        m_f * (sum_col_marg / (total_f * (total_f - 1.0))) - 1.0
    } else {
        0.0
    };

    // Marginal entropy H(b3)
    let mut h_b3_raw = 0.0f64;
    let mut k_b3 = 0usize;
    for &c in out_totals {
        if c > 0 {
            k_b3 += 1;
            let pr = c as f64 / total_f;
            h_b3_raw -= pr * pr.log2();
        }
    }

    // Conditional W & H(b3 | b1, b2)
    let mut w_cond_raw = 0.0f64;
    let mut w_cond_unb = 0.0f64;
    let mut w_cond_raw_eff = 0.0f64;
    let mut w_cond_unb_eff = 0.0f64;
    let mut weight_unb = 0.0f64;
    let mut h_cond_raw = 0.0f64;
    let mut df_cond = 0usize;
    let mut active_pairs = 0usize;

    for b1 in 0..m {
        for b2 in 0..m {
            let p_idx = b1 * m + b2;
            let n = pair_totals[p_idx];
            if n == 0 {
                continue;
            }
            active_pairs += 1;
            let nf = n as f64;
            let w_pair = nf / total_f;
            let base = p_idx * m;
            let mut sum_p2 = 0.0f64;
            let mut sum_cc1 = 0.0f64;
            let mut h_cell = 0.0f64;
            let mut k_cell = 0usize;
            for b3 in 0..m {
                let c = counts[base + b3];
                if c > 0 {
                    k_cell += 1;
                    let cf = c as f64;
                    let pr = cf / nf;
                    sum_p2 += pr * pr;
                    sum_cc1 += cf * (cf - 1.0);
                    h_cell -= pr * pr.log2();
                }
            }
            df_cond += k_cell - 1;
            w_cond_raw += w_pair * (m_f * sum_p2 - 1.0);
            w_cond_raw_eff += w_pair * (me_f * sum_p2 - 1.0);
            h_cond_raw += w_pair * h_cell;
            if n >= 2 {
                let col = sum_cc1 / (nf * (nf - 1.0));
                w_cond_unb += nf * (m_f * col - 1.0);
                w_cond_unb_eff += nf * (me_f * col - 1.0);
                weight_unb += nf;
            }
        }
    }

    if weight_unb > 0.0 {
        w_cond_unb /= weight_unb;
        w_cond_unb_eff /= weight_unb;
    }

    let i_cond_raw = (h_b3_raw - h_cond_raw).max(0.0);
    // Miller-Madow bias correction for MI: subtract (df_cond - (k_b3 - 1)) / (2 N ln 2)
    let _ = active_pairs;
    let df_diff = df_cond.saturating_sub(k_b3.saturating_sub(1)) as f64;
    let bias = df_diff / (2.0 * total_f * std::f64::consts::LN_2);
    let i_cond_mm = (i_cond_raw - bias).max(0.0);

    (
        w_marg_raw,
        w_marg_unb,
        w_cond_raw,
        w_cond_unb,
        w_cond_raw_eff,
        w_cond_unb_eff,
        i_cond_raw,
        i_cond_mm,
    )
}

fn measure_filter(
    table: &CurveTable,
    kind: FilterKind,
    m: usize,
    n_pairs: u64,
    seed: u64,
) -> FilterResult {
    let mut rng = SplitMix64::new(seed);
    let r = table.curve.r;
    let p = table.curve.p;
    let m_eff = kind.effective_m(m);

    let mut counts = vec![0u64; m * m * m];
    let mut pair_totals = vec![0u64; m * m];
    let mut out_totals = vec![0u64; m];
    let mut in_totals = vec![0u64; m];

    let track_nonwrap = kind == FilterKind::PlantedLogModM;
    let mut nw_counts = if track_nonwrap { vec![0u64; m * m * m] } else { Vec::new() };
    let mut nw_pair_totals = if track_nonwrap { vec![0u64; m * m] } else { Vec::new() };
    let mut nw_out_totals = if track_nonwrap { vec![0u64; m] } else { Vec::new() };
    let mut nw_in_totals = if track_nonwrap { vec![0u64; m] } else { Vec::new() };
    let mut nw_total = 0u64;

    for _ in 0..n_pairs {
        let k1 = 1 + rng.next_range(r - 1);
        let mut k2 = 1 + rng.next_range(r - 1);
        if k1 + k2 == r {
            k2 = if k2 + 1 < r { k2 + 1 } else { 1 };
        }
        let mut k3 = k1 + k2;
        let nonwrap = k3 < r;
        if k3 >= r {
            k3 -= r;
        }
        let pt1 = table.points[k1 as usize];
        let pt2 = table.points[k2 as usize];
        let pt3 = table.points[k3 as usize];

        let b1 = eval_filter(kind, pt1, Some(k1), p, m, &mut rng);
        let b2 = eval_filter(kind, pt2, Some(k2), p, m, &mut rng);
        let b3 = eval_filter(kind, pt3, Some(k3), p, m, &mut rng);

        let p_idx = b1 * m + b2;
        counts[p_idx * m + b3] += 1;
        pair_totals[p_idx] += 1;
        out_totals[b3] += 1;
        in_totals[b1] += 1;

        if track_nonwrap && nonwrap {
            nw_counts[p_idx * m + b3] += 1;
            nw_pair_totals[p_idx] += 1;
            nw_out_totals[b3] += 1;
            nw_in_totals[b1] += 1;
            nw_total += 1;
        }
    }

    let (
        w_marg_raw,
        w_marg_unb,
        w_cond_raw,
        w_cond_unb,
        w_cond_raw_eff,
        w_cond_unb_eff,
        i_cond_raw_bits,
        i_cond_mm_bits,
    ) = compute_variance_stats(&counts, &pair_totals, &out_totals, &in_totals, n_pairs, m, m_eff);

    let (w_nonwrap_unb, i_nonwrap_mm_bits) = if track_nonwrap && nw_total > 0 {
        let (_, _, _, wn_u, _, _, _, in_mm) = compute_variance_stats(
            &nw_counts,
            &nw_pair_totals,
            &nw_out_totals,
            &nw_in_totals,
            nw_total,
            m,
            m,
        );
        (Some(wn_u), Some(in_mm))
    } else {
        (None, None)
    };

    FilterResult {
        p,
        r,
        m,
        m_eff,
        filter: kind.name(),
        is_public: kind.is_public(),
        n_pairs,
        w_marg_raw,
        w_marg_unb,
        w_cond_raw,
        w_cond_unb,
        w_cond_raw_eff,
        w_cond_unb_eff,
        i_cond_raw_bits,
        i_cond_mm_bits,
        w_nonwrap_unb,
        i_nonwrap_mm_bits,
    }
}

// --- OLS log-log slope ---
fn ols_loglog_slope(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().map(|x| x.ln()).sum::<f64>() / n;
    let my = ys.iter().map(|y| y.max(1e-9).ln()).sum::<f64>() / n;
    let mut num = 0.0f64;
    let mut den = 0.0f64;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x.ln() - mx;
        let dy = y.max(1e-9).ln() - my;
        num += dx * dy;
        den += dx * dx;
    }
    let slope = if den > 0.0 { num / den } else { 0.0 };
    let intercept = my - slope * mx;
    (slope, intercept)
}

// --- Charged 4-list Wagner join vs cycle-free Pollard rho ---
#[derive(Clone, Debug)]
struct JoinResult {
    p: u64,
    r: u64,
    trial: usize,
    method: &'static str,
    solved: bool,
    ops_total: u64,
    ops_mul: u64,
    ops_sqr: u64,
    ops_inv: u64,
    ops_add_sub: u64,
    peak_mem_bytes: u64,
    bucket_target_hits: u64,
    bucket_pairs_tried: u64,
    wall_us: u64,
}

fn solve_wagner_4list(
    table: &CurveTable,
    q: Point,
    secret_k: u64,
    use_planted: bool,
    m: usize,
    seed: u64,
    trial: usize,
) -> JoinResult {
    let t0 = Instant::now();
    let curve = table.curve;
    let r = curve.r;
    let p = curve.p;
    let l_base = (r as f64).cbrt().ceil() as usize;
    let mut rng = SplitMix64::new(seed);
    let mut ops = OpCounter::default();
    let neg_q = curve.neg(q);

    let bucket_of = |pt: Point| -> usize {
        if use_planted {
            let k = table.dlog(pt);
            (k as usize) % m
        } else {
            match pt {
                Point::Inf => 0,
                Point::Affine(x, _) => (((x as u128) * (m as u128)) / (p as u128)) as usize,
            }
        }
    };

    // Expandable balanced 4-list join: start at L = ceil(r^{1/3}), increase if no collision in round
    let mut l1_b: Vec<Vec<(u64, Point)>> = vec![Vec::new(); m];
    let mut l2_b: Vec<Vec<(u64, Point)>> = vec![Vec::new(); m];
    let mut l3_b: Vec<Vec<(u64, Point)>> = vec![Vec::new(); m];
    let mut l4_b: Vec<Vec<(u64, Point)>> = vec![Vec::new(); m];

    let mut table_12: HashMap<Point, (u64, u64)> = HashMap::new();
    let mut bucket_target_hits = 0u64;
    let mut bucket_pairs_tried = 0u64;
    let mut solved = false;
    let mut list_len = 0usize;
    let r_mod_m = (r as usize) % m;

    let mut round = 0usize;
    while !solved && round < 16 {
        let add_n = if round == 0 { l_base } else { l_base / 2 + 1 };
        for _ in 0..add_n {
            let mut a1 = 1 + rng.next_range(r - 1);
            let mut g = curve.g;
            let p1 = curve.scalar_mul_counted(&mut a1, &mut g, &mut ops);
            l1_b[bucket_of(p1)].push((a1, p1));

            let mut a2 = 1 + rng.next_range(r - 1);
            let p2 = curve.scalar_mul_counted(&mut a2, &mut g, &mut ops);
            l2_b[bucket_of(p2)].push((a2, p2));

            let mut a3 = 1 + rng.next_range(r - 1);
            let p3 = curve.scalar_mul_counted(&mut a3, &mut g, &mut ops);
            l3_b[bucket_of(p3)].push((a3, p3));

            let mut a4 = 1 + rng.next_range(r - 1);
            let p4_raw = curve.scalar_mul_counted(&mut a4, &mut g, &mut ops);
            let p4 = curve.add_counted(p4_raw, neg_q, &mut ops);
            l4_b[bucket_of(p4)].push((a4, p4));
        }
        list_len += add_n;

        // Target bucket b_star: iterate through buckets 0..m
        for b_star in 0..m {
            table_12.clear();
            // Pair (b1, b2) that match b_star (with wraparound carry when planted)
            for (b1, l1_bucket) in l1_b.iter().enumerate().take(m) {
                let b2_nowrap = (b_star + m - b1) % m;
                let b2_wrap = (b_star + r_mod_m + m - b1) % m;
                let b2_list: &[usize] = if use_planted && b2_wrap != b2_nowrap {
                    &[b2_nowrap, b2_wrap]
                } else {
                    &[b2_nowrap]
                };
                for &b2 in b2_list {
                    for &(a1, p1) in l1_bucket {
                        for &(a2, p2) in &l2_b[b2] {
                            bucket_pairs_tried += 1;
                            let s = curve.add_counted(p1, p2, &mut ops);
                            if bucket_of(s) == b_star {
                                bucket_target_hits += 1;
                            }
                            table_12.entry(s).or_insert((a1, a2));
                        }
                    }
                }
            }

            // Now match -(P3 + P4) against table_12
            let neg_b_star = if use_planted {
                (r_mod_m + m - b_star) % m
            } else {
                // For x_high_bits, -P has the exact same x coordinate, hence same bucket!
                b_star
            };
            for (b3, l3_bucket) in l3_b.iter().enumerate().take(m) {
                let b4_nowrap = (neg_b_star + m - b3) % m;
                let b4_wrap = (neg_b_star + r_mod_m + m - b3) % m;
                let b4_list: &[usize] = if use_planted && b4_wrap != b4_nowrap {
                    &[b4_nowrap, b4_wrap]
                } else {
                    &[b4_nowrap]
                };
                for &b4 in b4_list {
                    for &(a3, p3) in l3_bucket {
                        for &(a4, p4) in &l4_b[b4] {
                            bucket_pairs_tried += 1;
                            let s34 = curve.add_counted(p3, p4, &mut ops);
                            let key = curve.neg(s34);
                            if bucket_of(key) == b_star {
                                bucket_target_hits += 1;
                            }
                            if let Some(&(a1, a2)) = table_12.get(&key) {
                                let cand = (a1 + a2 + a3 + a4) % r;
                                if cand == secret_k && curve.scalar_mul(cand, curve.g) == q {
                                    solved = true;
                                    break;
                                }
                            }
                        }
                        if solved { break; }
                    }
                    if solved { break; }
                }
                if solved { break; }
            }
            if solved { break; }
        }
        round += 1;
    }

    // Peak memory: 4 lists of (u64, Point[2*u64]) + HashMap entries (Point + (u64,u64) ~ 48 bytes/entry)
    let peak_mem_bytes = (4 * list_len as u64 * 24) + (table_12.len() as u64 * 48);

    JoinResult {
        p,
        r,
        trial,
        method: if use_planted { "wagner_planted_log_mod_M_control" } else { "wagner_x_high_bits" },
        solved,
        ops_total: ops.total(),
        ops_mul: ops.mul,
        ops_sqr: ops.sqr,
        ops_inv: ops.inv,
        ops_add_sub: ops.add_sub,
        peak_mem_bytes,
        bucket_target_hits,
        bucket_pairs_tried,
        wall_us: t0.elapsed().as_micros() as u64,
    }
}

fn solve_cyclefree_pollard_rho(
    curve: Curve,
    q: Point,
    secret_k: u64,
    seed: u64,
    trial: usize,
) -> JoinResult {
    let t0 = Instant::now();
    let r = curve.r;
    let p = curve.p;
    let mut rng = SplitMix64::new(seed);
    let mut ops = OpCounter::default();

    const BRANCHES: usize = 32;
    let mut step_u = [0u64; BRANCHES];
    let mut step_v = [0u64; BRANCHES];
    let mut step_pt = [Point::Inf; BRANCHES];
    let mut g = curve.g;
    let mut q_mut = q;
    for i in 0..BRANCHES {
        let u = rng.next_range(r);
        let v = rng.next_range(r);
        step_u[i] = u;
        step_v[i] = v;
        let mut uc = u;
        let mut vc = v;
        let pu = curve.scalar_mul_counted(&mut uc, &mut g, &mut ops);
        let pv = curve.scalar_mul_counted(&mut vc, &mut q_mut, &mut ops);
        step_pt[i] = curve.add_counted(pu, pv, &mut ops);
    }

    // Cycle-free distinguished-point Pollard rho
    let dp_mask: u64 = 0x7; // 1 in 8 points distinguished -> tiny table & fast collision detection
    let mut dp_table: HashMap<Point, (u64, u64)> = HashMap::new();
    let mut peak_entries = 0usize;
    let mut solved = false;
    let mut steps = 0u64;
    let max_steps = 40 * ((r as f64).sqrt() as u64 + 16);

    while !solved && steps < max_steps {
        let mut a = 1 + rng.next_range(r - 1);
        let mut b = rng.next_range(r);
        let mut ac = a;
        let mut bc = b;
        let pa = curve.scalar_mul_counted(&mut ac, &mut g, &mut ops);
        let pb = curve.scalar_mul_counted(&mut bc, &mut q_mut, &mut ops);
        let mut pt = curve.add_counted(pa, pb, &mut ops);
        let mut walk_len = 0u64;
        let max_walk = 128u64;

        while walk_len < max_walk && steps < max_steps {
            steps += 1;
            walk_len += 1;
            let idx = match pt {
                Point::Inf => 0,
                Point::Affine(x, _) => (x as usize) % BRANCHES,
            };
            pt = curve.add_counted(pt, step_pt[idx], &mut ops);
            a = (a + step_u[idx]) % r;
            b = (b + step_v[idx]) % r;

            let is_dp = match pt {
                Point::Inf => false,
                Point::Affine(x, _) => (x & dp_mask) == 0,
            };
            if is_dp {
                if let Some(&(a2, b2)) = dp_table.get(&pt) {
                    if b != b2 {
                        let num = if a2 >= a { a2 - a } else { a2 + r - a };
                        let den = if b >= b2 { b - b2 } else { b + r - b2 };
                        let k = fp_mul(num, fp_inv(den, r), r);
                        if k == secret_k && curve.scalar_mul(k, curve.g) == q {
                            solved = true;
                        }
                    }
                    break;
                } else {
                    dp_table.insert(pt, (a, b));
                    if dp_table.len() > peak_entries {
                        peak_entries = dp_table.len();
                    }
                }
            }
        }
    }

    let peak_mem_bytes = (BRANCHES as u64 * 32) + (peak_entries as u64 * 48);

    JoinResult {
        p,
        r,
        trial,
        method: "cyclefree_pollard_rho",
        solved,
        ops_total: ops.total(),
        ops_mul: ops.mul,
        ops_sqr: ops.sqr,
        ops_inv: ops.inv,
        ops_add_sub: ops.add_sub,
        peak_mem_bytes,
        bucket_target_hits: 0,
        bucket_pairs_tried: steps,
        wall_us: t0.elapsed().as_micros() as u64,
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<String> = None;
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = Some(args[i + 1].clone());
            i += 2;
        } else {
            i += 1;
        }
    }

    let primes: [u64; 4] = [4099, 16411, 65537, 262147];
    let ms: [usize; 4] = [4, 8, 16, 32];
    let join_primes: [u64; 3] = [4099, 16411, 65537];
    let join_trials: usize = 8;
    let join_m: usize = 16;
    let variance_seed_base: u64 = 0x1029_3847_56AF_BECD;
    let wagner_seed_base: u64 = 0xDEAD_BEEF_CAFE_2026;
    let rho_seed_base: u64 = 0x0F1E_2D3C_4B5A_6978;

    let mut curve_info: Vec<(u64, u64, u64, u64, u64, u64)> = Vec::new();
    let mut filter_results: Vec<FilterResult> = Vec::new();
    let mut join_results: Vec<JoinResult> = Vec::new();

    for (pi, &p) in primes.iter().enumerate() {
        let curve = find_prime_order_curve(p);
        let table = CurveTable::build(curve);
        let (gx, gy) = match curve.g {
            Point::Affine(x, y) => (x, y),
            Point::Inf => unreachable!(),
        };
        curve_info.push((curve.p, curve.a, curve.b, curve.r, gx, gy));

        let n_pairs: u64 = if p <= 65537 { 65536 } else { 131072 };
        for (mi, &m) in ms.iter().enumerate() {
            for (fi, &kind) in FilterKind::all().iter().enumerate() {
                let seed = variance_seed_base
                    ^ ((pi as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15))
                    ^ ((mi as u64 + 1).wrapping_mul(0xBF58_476D_1CE4_E5B9))
                    ^ ((fi as u64 + 1).wrapping_mul(0x94D0_49BB_1331_11EB));
                filter_results.push(measure_filter(&table, kind, m, n_pairs, seed));
            }
        }

        if join_primes.contains(&p) {
            let mut key_rng = SplitMix64::new(wagner_seed_base ^ p);
            for t in 0..join_trials {
                let secret_k = 1 + key_rng.next_range(curve.r - 1);
                let q = table.points[secret_k as usize];
                let w_seed = wagner_seed_base ^ p ^ ((t as u64 + 1) * 0x1111_2222_3333_4444);
                let r_seed = rho_seed_base ^ p ^ ((t as u64 + 1) * 0x5555_6666_7777_8888);
                join_results.push(solve_wagner_4list(&table, q, secret_k, false, join_m, w_seed, t));
                join_results.push(solve_wagner_4list(&table, q, secret_k, true, join_m, w_seed, t));
                join_results.push(solve_cyclefree_pollard_rho(curve, q, secret_k, r_seed, t));
            }
        }
    }

    // Compute OLS log-log decay slopes for each (filter, M) using W_cond_unb_eff
    let mut slopes: Vec<(&'static str, usize, bool, f64, f64, f64, f64)> = Vec::new();
    let mut falsifier_triggered = false;
    let mut falsifier_reasons: Vec<String> = Vec::new();

    for &kind in &FilterKind::all() {
        for &m in &ms {
            let mut xs = Vec::new();
            let mut ys = Vec::new();
            let mut w_at_max_p = 0.0f64;
            let mut i_at_max_p = 0.0f64;
            for fr in &filter_results {
                if fr.filter == kind.name() && fr.m == m {
                    xs.push(fr.p as f64);
                    ys.push(fr.w_cond_unb_eff.max(1e-9));
                    if fr.p == 262147 {
                        w_at_max_p = fr.w_cond_unb_eff;
                        i_at_max_p = fr.i_cond_mm_bits;
                    }
                }
            }
            let (slope, intercept) = ols_loglog_slope(&xs, &ys);
            slopes.push((kind.name(), m, kind.is_public(), slope, intercept, w_at_max_p, i_at_max_p));

            if kind.is_public() {
                if slope > -0.35 && w_at_max_p > 0.05 {
                    falsifier_triggered = true;
                    falsifier_reasons.push(format!(
                        "{}(M={}): slope={:.4} > -0.35 and W_eff(262147)={:.5} > 0.05",
                        kind.name(), m, slope, w_at_max_p
                    ));
                }
                if i_at_max_p >= 0.05 {
                    falsifier_triggered = true;
                    falsifier_reasons.push(format!(
                        "{}(M={}): I_mm(262147)={:.5} >= 0.05",
                        kind.name(), m, i_at_max_p
                    ));
                }
            }
        }
    }

    // Aggregate charged join results per prime & method
    struct JoinSummaryRow {
        p: u64,
        r: u64,
        method: &'static str,
        solved: usize,
        mean_ops: f64,
        mean_mem: f64,
        hit_rate: f64,
        mean_tried: f64,
    }
    let mut join_summary: Vec<JoinSummaryRow> = Vec::new();
    for &p in &join_primes {
        let mut mean_ops_wagner = 0.0f64;
        let mut mean_ops_rho = 0.0f64;
        for &method in &["wagner_x_high_bits", "wagner_planted_log_mod_M_control", "cyclefree_pollard_rho"] {
            let subset: Vec<&JoinResult> = join_results.iter().filter(|j| j.p == p && j.method == method).collect();
            let solved_cnt = subset.iter().filter(|j| j.solved).count();
            let r_val = subset[0].r;
            let mean_ops = subset.iter().map(|j| j.ops_total as f64).sum::<f64>() / subset.len() as f64;
            let mean_mem = subset.iter().map(|j| j.peak_mem_bytes as f64).sum::<f64>() / subset.len() as f64;
            let mean_hits: f64 = subset.iter().map(|j| j.bucket_target_hits as f64).sum::<f64>() / subset.len() as f64;
            let mean_tried: f64 = subset.iter().map(|j| j.bucket_pairs_tried as f64).sum::<f64>() / subset.len() as f64;
            let hit_rate = if mean_tried > 0.0 { mean_hits / mean_tried } else { 0.0 };
            if method == "wagner_x_high_bits" {
                mean_ops_wagner = mean_ops;
            }
            if method == "cyclefree_pollard_rho" {
                mean_ops_rho = mean_ops;
            }
            join_summary.push(JoinSummaryRow {
                p,
                r: r_val,
                method,
                solved: solved_cnt,
                mean_ops,
                mean_mem,
                hit_rate,
                mean_tried,
            });
        }
        if mean_ops_wagner < mean_ops_rho {
            falsifier_triggered = true;
            falsifier_reasons.push(format!(
                "wagner_x_high_bits beat cyclefree_pollard_rho at p={}: {:.1} < {:.1}",
                p, mean_ops_wagner, mean_ops_rho
            ));
        }
    }

    let verdict = if falsifier_triggered { "LARGE-W" } else { "SMALL-W" };

    // Serialize JSON cleanly without external deps
    let mut s = String::with_capacity(64 * 1024);
    s.push_str("{\n");
    s.push_str("  \"experiment_id\": \"WAGNER-KTREE-O2-VARIANCE-20261221\",\n");
    s.push_str(&format!("  \"verdict\": \"{}\",\n", verdict));
    s.push_str(&format!("  \"falsifier_triggered\": {},\n", falsifier_triggered));
    s.push_str("  \"falsifier_reasons\": [");
    for (idx, rsn) in falsifier_reasons.iter().enumerate() {
        if idx > 0 { s.push_str(", "); }
        s.push_str(&format!("\"{}\"", rsn));
    }
    s.push_str("],\n");

    s.push_str("  \"curves\": [\n");
    for (idx, (p, a, b, r, gx, gy)) in curve_info.iter().enumerate() {
        let comma = if idx + 1 < curve_info.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"p\": {}, \"a\": {}, \"b\": {}, \"r\": {}, \"gx\": {}, \"gy\": {}}}{}\n",
            p, a, b, r, gx, gy, comma
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"variance_results\": [\n");
    for (idx, fr) in filter_results.iter().enumerate() {
        let comma = if idx + 1 < filter_results.len() { "," } else { "" };
        let wn = match fr.w_nonwrap_unb {
            Some(v) => format!("{:.6}", v),
            None => "null".to_string(),
        };
        let inn = match fr.i_nonwrap_mm_bits {
            Some(v) => format!("{:.6}", v),
            None => "null".to_string(),
        };
        s.push_str(&format!(
            "    {{\"p\": {}, \"r\": {}, \"m\": {}, \"m_eff\": {}, \"filter\": \"{}\", \"is_public\": {}, \"n_pairs\": {}, \"w_marg_raw\": {:.6}, \"w_marg_unb\": {:.6}, \"w_cond_raw\": {:.6}, \"w_cond_unb\": {:.6}, \"w_cond_raw_eff\": {:.6}, \"w_cond_unb_eff\": {:.6}, \"i_cond_raw_bits\": {:.6}, \"i_cond_mm_bits\": {:.6}, \"w_nonwrap_unb\": {}, \"i_nonwrap_mm_bits\": {}}}{}\n",
            fr.p, fr.r, fr.m, fr.m_eff, fr.filter, fr.is_public, fr.n_pairs,
            fr.w_marg_raw, fr.w_marg_unb, fr.w_cond_raw, fr.w_cond_unb,
            fr.w_cond_raw_eff, fr.w_cond_unb_eff, fr.i_cond_raw_bits, fr.i_cond_mm_bits,
            wn, inn, comma
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"decay_slopes\": [\n");
    for (idx, (filt, m, is_pub, slope, intercept, w262, i262)) in slopes.iter().enumerate() {
        let comma = if idx + 1 < slopes.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"filter\": \"{}\", \"m\": {}, \"is_public\": {}, \"loglog_slope\": {:.6}, \"loglog_intercept\": {:.6}, \"w_eff_at_262147\": {:.6}, \"i_mm_at_262147\": {:.6}}}{}\n",
            filt, m, is_pub, slope, intercept, w262, i262, comma
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"join_summary\": [\n");
    for (idx, row) in join_summary.iter().enumerate() {
        let comma = if idx + 1 < join_summary.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"p\": {}, \"r\": {}, \"method\": \"{}\", \"solved\": {}, \"trials\": {}, \"mean_ops_total\": {:.2}, \"mean_peak_mem_bytes\": {:.1}, \"bucket_hit_rate\": {:.6}, \"mean_pairs_or_steps\": {:.2}}}{}\n",
            row.p, row.r, row.method, row.solved, join_trials, row.mean_ops, row.mean_mem, row.hit_rate, row.mean_tried, comma
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"join_trials\": [\n");
    for (idx, jr) in join_results.iter().enumerate() {
        let comma = if idx + 1 < join_results.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"p\": {}, \"r\": {}, \"trial\": {}, \"method\": \"{}\", \"solved\": {}, \"ops_total\": {}, \"ops_mul\": {}, \"ops_sqr\": {}, \"ops_inv\": {}, \"ops_add_sub\": {}, \"peak_mem_bytes\": {}, \"bucket_target_hits\": {}, \"bucket_pairs_tried\": {}, \"wall_us\": {}}}{}\n",
            jr.p, jr.r, jr.trial, jr.method, jr.solved, jr.ops_total, jr.ops_mul, jr.ops_sqr,
            jr.ops_inv, jr.ops_add_sub, jr.peak_mem_bytes, jr.bucket_target_hits,
            jr.bucket_pairs_tried, jr.wall_us, comma
        ));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");

    if let Some(path) = out_path {
        fs::write(&path, s.as_bytes()).expect("failed to write output JSON");
        eprintln!("Wrote {} ({} bytes), verdict={}", path, s.len(), verdict);
    } else {
        print!("{}", s);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn curve_group_order_and_dlog_table() {
        let curve = find_prime_order_curve(4099);
        assert!(is_prime(curve.r));
        assert_ne!(curve.r, curve.p);
        assert_ne!(curve.r, curve.p + 1);
        let table = CurveTable::build(curve);
        for k in [1u64, 7, 123, curve.r - 1] {
            let pt = table.points[k as usize];
            assert!(curve.is_on_curve(pt));
            assert_eq!(table.dlog(pt), k);
        }
    }

    #[test]
    fn planted_control_detects_sum_compatibility() {
        let curve = find_prime_order_curve(4099);
        let table = CurveTable::build(curve);
        let res = measure_filter(&table, FilterKind::PlantedLogModM, 8, 16384, 42);
        // Non-wrapping pairs must have W = M - 1 = 7.0 and I = log2(8) = 3.0 bits
        let wn = res.w_nonwrap_unb.unwrap();
        let inn = res.i_nonwrap_mm_bits.unwrap();
        assert!((wn - 7.0).abs() < 1e-6, "expected W_nonwrap=7.0, got {}", wn);
        assert!(inn > 2.8, "expected I_nonwrap near 3.0, got {}", inn);
        // Full pairs (with mod r wraparound) have ~ M/2 - 1 = 3.0
        assert!(res.w_cond_unb > 2.5, "expected W_cond > 2.5, got {}", res.w_cond_unb);
    }

    #[test]
    fn uniform_null_has_near_zero_variance() {
        let curve = find_prime_order_curve(4099);
        let table = CurveTable::build(curve);
        let res = measure_filter(&table, FilterKind::UniformRandomNull, 8, 32768, 99);
        assert!(res.w_cond_unb.abs() < 0.05, "expected near-0 W, got {}", res.w_cond_unb);
        assert!(res.i_cond_mm_bits < 0.02, "expected near-0 I, got {}", res.i_cond_mm_bits);
    }

    #[test]
    fn pollard_rho_and_wagner_solve_toy() {
        let curve = find_prime_order_curve(4099);
        let table = CurveTable::build(curve);
        let k = 1337u64 % curve.r;
        let q = table.points[k as usize];
        let jr = solve_cyclefree_pollard_rho(curve, q, k, 12345, 0);
        assert!(jr.solved);
        let jw = solve_wagner_4list(&table, q, k, true, 16, 12345, 0);
        assert!(jw.solved);
    }
}
