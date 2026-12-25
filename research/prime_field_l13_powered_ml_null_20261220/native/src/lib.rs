#![forbid(unsafe_code)]

//! L13 Powered ML Null on Prime-Field Elliptic-Curve Coordinates.
//!
//! Standalone, zero-dependency Rust implementation of:
//! - Exact prime-field elliptic curve enumeration and group law (`y^2 = x^3 + a*x + b`)
//! - Exact meet-in-the-middle (MITM) enumeration of arity-3 factor-base sums `S_3`
//! - Coordinate feature extractors (`norm_xy`, `bits`, `grid4x4`, `mod_357`, `legendre`, `combined`)
//! - Pure-Rust L2-regularized logistic regression and 50-round histogram GBDT decision stumps
//! - Exact midrank ROC-AUC, 200-draw nonparametric bootstrap 95% CI, and Hanley-McNeil power

// ---------------------------------------------------------------------------
// Deterministic PRNG (SplitMix64)
// ---------------------------------------------------------------------------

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

    pub fn next_usize(&mut self, bound: usize) -> usize {
        debug_assert!(bound > 0);
        (self.next_u64() % (bound as u64)) as usize
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = self.next_usize(i + 1);
            slice.swap(i, j);
        }
    }
}

// ---------------------------------------------------------------------------
// Prime-field arithmetic & Elliptic Curves
// ---------------------------------------------------------------------------

pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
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

pub fn mod_inv(a: u64, p: u64) -> u64 {
    debug_assert!(!a.is_multiple_of(p));
    mod_pow(a, p - 2, p)
}

pub fn legendre_symbol(a: u64, p: u64) -> i8 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let e = mod_pow(r, (p - 1) / 2, p);
    if e == 1 { 1 } else { -1 }
}

pub fn tonelli_shanks(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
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

pub fn is_prime(n: u64) -> bool {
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

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Point {
    pub x: u64,
    pub y: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub trace: i64,
    pub j_inv: u64,
}

impl Curve {
    pub fn discriminant(p: u64, a: u64, b: u64) -> u64 {
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p)
    }

    pub fn j_invariant(p: u64, a: u64, b: u64) -> u64 {
        let disc = Self::discriminant(p, a, b);
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let num = mod_mul(1728 % p, mod_mul(4, a3, p), p);
        mod_mul(num, mod_inv(disc, p), p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        let lhs = mod_mul(pt.y, pt.y, self.p);
        let x2 = mod_mul(pt.x, pt.x, self.p);
        let x3 = mod_mul(x2, pt.x, self.p);
        let rhs = mod_add(mod_add(x3, mod_mul(self.a, pt.x, self.p), self.p), self.b, self.p);
        lhs == rhs
    }

    pub fn add(&self, p1: Option<Point>, p2: Option<Point>) -> Option<Point> {
        let (a, b) = match (p1, p2) {
            (None, q) => return q,
            (q, None) => return q,
            (Some(a), Some(b)) => (a, b),
        };
        let p = self.p;
        if a.x == b.x {
            if mod_add(a.y, b.y, p) == 0 {
                return None;
            }
            // Point doubling
            let num = mod_add(mod_mul(3, mod_mul(a.x, a.x, p), p), self.a, p);
            let den = mod_add(a.y, a.y, p);
            let lam = mod_mul(num, mod_inv(den, p), p);
            let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), a.x, p), a.x, p);
            let y3 = mod_sub(mod_mul(lam, mod_sub(a.x, x3, p), p), a.y, p);
            Some(Point { x: x3, y: y3 })
        } else {
            let num = mod_sub(b.y, a.y, p);
            let den = mod_sub(b.x, a.x, p);
            let lam = mod_mul(num, mod_inv(den, p), p);
            let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), a.x, p), b.x, p);
            let y3 = mod_sub(mod_mul(lam, mod_sub(a.x, x3, p), p), a.y, p);
            Some(Point { x: x3, y: y3 })
        }
    }
}

/// Enumerate all affine points on `y^2 = x^3 + a*x + b (mod p)` ordered by `(x, y)`.
/// Also returns an `x -> first_index` lookup table of length `p`.
pub fn enumerate_affine_points(p: u64, a: u64, b: u64) -> (Vec<Point>, Vec<u32>) {
    let mut pts = Vec::with_capacity((p as usize) + 1024);
    let mut x_to_idx = vec![u32::MAX; p as usize];
    for x in 0..p {
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
        if let Some(r) = tonelli_shanks(rhs, p) {
            x_to_idx[x as usize] = pts.len() as u32;
            if r == 0 {
                pts.push(Point { x, y: 0 });
            } else {
                let y_lo = r.min(p - r);
                let y_hi = p - y_lo;
                pts.push(Point { x, y: y_lo });
                pts.push(Point { x, y: y_hi });
            }
        }
    }
    (pts, x_to_idx)
}

/// Count `#E(F_p)` quickly using Legendre symbols (no square roots needed).
pub fn count_curve_order(p: u64, a: u64, b: u64) -> u64 {
    let mut count = 1i64; // point at infinity
    for x in 0..p {
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
        let leg = i64::from(legendre_symbol(rhs, p));
        count += 1 + leg;
    }
    count as u64
}

/// Deterministic curve selector matching `PROTOCOL.md` and `SEEDS.json`.
pub fn find_ordinary_prime_curve(p: u64, a: u64, min_order: u64) -> Curve {
    for b in 1..p {
        if Curve::discriminant(p, a, b) == 0 {
            continue;
        }
        let j_inv = Curve::j_invariant(p, a, b);
        if j_inv == 0 || j_inv == (1728 % p) {
            continue;
        }
        let order = count_curve_order(p, a, b);
        if order < min_order || !is_prime(order) {
            continue;
        }
        let trace = (p as i64) + 1 - (order as i64);
        if trace == 0 {
            continue;
        }
        return Curve { p, a, b, order, trace, j_inv };
    }
    panic!("No ordinary prime-order curve found for p={p}, a={a}");
}

pub struct CurveDataset {
    pub curve: Curve,
    pub points: Vec<Point>,
    pub factor_base_size: usize,
    pub x_bound: u64,
    pub s3_labels: Vec<u8>,
    pub s3_count: usize,
}

/// Build factor base `F_B = {P in E(F_p)\{O} : x < X_B}` with `|F_B| >= round((6 ln 2)^(1/3) * r^(1/3))`,
/// then perform exact MITM enumeration of `S_3 = F_B + F_B + F_B \ {O}`.
pub fn build_curve_dataset(p: u64, a: u64, min_order: u64) -> CurveDataset {
    let curve = find_ordinary_prime_curve(p, a, min_order);
    let (points, x_to_idx) = enumerate_affine_points(curve.p, curve.a, curve.b);
    assert_eq!(points.len() as u64 + 1, curve.order);

    let c_const = (6.0_f64 * std::f64::consts::LN_2).cbrt();
    let target_b = (c_const * (curve.order as f64).cbrt()).round() as usize;

    let mut fb = Vec::new();
    let mut x_bound = 0u64;
    for &pt in &points {
        if fb.len() >= target_b && pt.x >= x_bound {
            break;
        }
        fb.push(pt);
        x_bound = pt.x + 1;
    }

    // Exact MITM enumeration of S_3:
    // Step 1: S_2 = { fb[i] + fb[j] : 0 <= i <= j < |fb| } with minimal j recorded.
    let m = fb.len();
    let mut s2: Vec<(Option<Point>, usize)> = Vec::with_capacity(m * (m + 1) / 2);
    for i in 0..m {
        for j in i..m {
            let sum2 = curve.add(Some(fb[i]), Some(fb[j]));
            s2.push((sum2, j));
        }
    }

    // Step 2: For each (sum2, j) in S_2 and k in j..m, compute sum2 + fb[k] and mark label.
    let mut s3_labels = vec![0u8; points.len()];
    for &(sum2, j_start) in &s2 {
        for &pk in &fb[j_start..m] {
            if let Some(pt) = curve.add(sum2, Some(pk)) {
                let idx0 = x_to_idx[pt.x as usize] as usize;
                debug_assert!(idx0 < points.len());
                if points[idx0].y == pt.y {
                    s3_labels[idx0] = 1;
                } else {
                    debug_assert_eq!(points[idx0 + 1].y, pt.y);
                    s3_labels[idx0 + 1] = 1;
                }
            }
        }
    }

    // Verify negation symmetry of S_3 labels (since F_B is defined by x < X_B).
    for (idx, pt) in points.iter().enumerate() {
        if pt.y != 0 {
            let idx0 = x_to_idx[pt.x as usize] as usize;
            if idx == idx0 {
                assert_eq!(s3_labels[idx0], s3_labels[idx0 + 1], "S_3 negation symmetry violated");
            }
        }
    }

    let s3_count = s3_labels.iter().map(|&v| v as usize).sum();
    CurveDataset {
        curve,
        points,
        factor_base_size: m,
        x_bound,
        s3_labels,
        s3_count,
    }
}

// ---------------------------------------------------------------------------
// Coordinate Feature Extraction (Column-Major for Cache Efficiency)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FeatureSet {
    NormXy,
    Bits,
    Grid4x4,
    Mod357,
    Legendre,
    Combined,
}

impl FeatureSet {
    pub const ALL: [FeatureSet; 6] = [
        FeatureSet::NormXy,
        FeatureSet::Bits,
        FeatureSet::Grid4x4,
        FeatureSet::Mod357,
        FeatureSet::Legendre,
        FeatureSet::Combined,
    ];

    pub fn name(self) -> &'static str {
        match self {
            FeatureSet::NormXy => "norm_xy",
            FeatureSet::Bits => "bits",
            FeatureSet::Grid4x4 => "grid4x4",
            FeatureSet::Mod357 => "mod_357",
            FeatureSet::Legendre => "legendre",
            FeatureSet::Combined => "combined",
        }
    }

    pub fn dim(self) -> usize {
        match self {
            FeatureSet::NormXy => 2,
            FeatureSet::Bits => 36,
            FeatureSet::Grid4x4 => 16,
            FeatureSet::Mod357 => 30,
            FeatureSet::Legendre => 8,
            FeatureSet::Combined => 92,
        }
    }
}

/// Column-major feature matrix (`cols[feat_idx][sample_idx]`).
pub struct FeatureMatrix {
    pub n_samples: usize,
    pub cols: Vec<Vec<f32>>,
}

impl FeatureMatrix {
    pub fn n_features(&self) -> usize {
        self.cols.len()
    }

    /// Extract a subset of rows given indices.
    pub fn select_rows(&self, indices: &[usize]) -> Self {
        let n = indices.len();
        let cols = self
            .cols
            .iter()
            .map(|col| {
                let mut out = Vec::with_capacity(n);
                for &idx in indices {
                    out.push(col[idx]);
                }
                out
            })
            .collect();
        Self { n_samples: n, cols }
    }

    /// Concatenate two feature matrices with the same number of features.
    pub fn vstack(parts: &[&FeatureMatrix]) -> Self {
        let d = parts[0].n_features();
        let total_n: usize = parts.iter().map(|m| m.n_samples).sum();
        let mut cols = Vec::with_capacity(d);
        for j in 0..d {
            let mut col = Vec::with_capacity(total_n);
            for part in parts {
                col.extend_from_slice(&part.cols[j]);
            }
            cols.push(col);
        }
        Self { n_samples: total_n, cols }
    }

    /// Slice a sub-feature-set out of a `Combined` feature matrix (avoids recomputing Legendre symbols).
    pub fn slice_from_combined(&self, fset: FeatureSet) -> Self {
        debug_assert_eq!(self.n_features(), 92);
        let range = match fset {
            FeatureSet::NormXy => 0..2,
            FeatureSet::Bits => 2..38,
            FeatureSet::Grid4x4 => 38..54,
            FeatureSet::Mod357 => 54..84,
            FeatureSet::Legendre => 84..92,
            FeatureSet::Combined => 0..92,
        };
        Self {
            n_samples: self.n_samples,
            cols: self.cols[range].to_vec(),
        }
    }
}

pub fn extract_combined_features(points: &[Point], p: u64) -> FeatureMatrix {
    let n = points.len();
    let d = FeatureSet::Combined.dim();
    let mut cols: Vec<Vec<f32>> = (0..d).map(|_| vec![0.0f32; n]).collect();
    let pf = p as f32;

    // Precompute Legendre symbols for 0..p once so chi(x + c) is O(1) lookup!
    let mut leg_table = vec![0i8; p as usize];
    for v in 1..p {
        leg_table[v as usize] = legendre_symbol(v, p);
    }

    for (i, pt) in points.iter().enumerate() {
        let x = pt.x;
        let y = pt.y;
        // 0..2: norm_xy
        cols[0][i] = (x as f32) / pf;
        cols[1][i] = (y as f32) / pf;

        // 2..38: bits (18 bits of x, 18 bits of y)
        for b in 0..18usize {
            cols[2 + b][i] = ((x >> b) & 1) as f32;
            cols[20 + b][i] = ((y >> b) & 1) as f32;
        }

        // 38..54: grid4x4
        let gx = ((x * 4) / p).min(3) as usize;
        let gy = ((y * 4) / p).min(3) as usize;
        cols[38 + gx * 4 + gy][i] = 1.0;

        // 54..84: mod_357 (x mod 3,5,7 then y mod 3,5,7)
        cols[54 + (x % 3) as usize][i] = 1.0;
        cols[57 + (x % 5) as usize][i] = 1.0;
        cols[62 + (x % 7) as usize][i] = 1.0;
        cols[69 + (y % 3) as usize][i] = 1.0;
        cols[72 + (y % 5) as usize][i] = 1.0;
        cols[77 + (y % 7) as usize][i] = 1.0;

        // 84..92: legendre chi(x + c) for c = 0..7
        for c in 0..8u64 {
            let xc = mod_add(x, c, p) as usize;
            cols[84 + c as usize][i] = f32::from(leg_table[xc]);
        }
    }

    FeatureMatrix { n_samples: n, cols }
}

// ---------------------------------------------------------------------------
// Model 1: Pure-Rust L2-Regularized Logistic Regression
// ---------------------------------------------------------------------------

pub struct LogisticRegression {
    pub means: Vec<f64>,
    pub inv_stds: Vec<f64>,
    pub weights: Vec<f64>,
    pub bias: f64,
}

fn sigmoid(z: f64) -> f64 {
    if z >= 0.0 {
        1.0 / (1.0 + (-z).exp())
    } else {
        let e = z.exp();
        e / (1.0 + e)
    }
}

impl LogisticRegression {
    pub fn fit(x: &FeatureMatrix, y: &[u8], l2: f64, epochs: usize) -> Self {
        let n = x.n_samples;
        let d = x.n_features();
        assert_eq!(n, y.len());
        let nf = n as f64;

        // Compute standardization parameters strictly on training data.
        let mut means = vec![0.0f64; d];
        let mut inv_stds = vec![1.0f64; d];
        for j in 0..d {
            let col = &x.cols[j];
            let sum: f64 = col.iter().map(|&v| f64::from(v)).sum();
            let mean = sum / nf;
            let var: f64 = col.iter().map(|&v| (f64::from(v) - mean).powi(2)).sum::<f64>() / nf;
            let std = var.sqrt();
            means[j] = mean;
            inv_stds[j] = if std > 1e-8 { 1.0 / std } else { 0.0 };
        }

        let mut weights = vec![0.0f64; d];
        let mut bias = 0.0f64;
        // Nesterov accelerated gradient descent on L2-regularized logistic loss.
        let mut vel_w = vec![0.0f64; d];
        let mut vel_b = 0.0f64;
        let lr = 0.25f64;
        let mu = 0.85f64;

        let mut logits = vec![0.0f64; n];
        let mut errs = vec![0.0f64; n];

        for _ in 0..epochs {
            // Lookahead parameters
            let look_b = bias + mu * vel_b;
            logits.fill(look_b);
            for j in 0..d {
                let look_wj = weights[j] + mu * vel_w[j];
                if look_wj == 0.0 || inv_stds[j] == 0.0 {
                    continue;
                }
                let scale = look_wj * inv_stds[j];
                let shift = -look_wj * means[j] * inv_stds[j];
                let col = &x.cols[j];
                for i in 0..n {
                    logits[i] += scale * f64::from(col[i]) + shift;
                }
            }

            let mut grad_b = 0.0f64;
            for i in 0..n {
                let p = sigmoid(logits[i]);
                let e = p - f64::from(y[i]);
                errs[i] = e;
                grad_b += e;
            }
            grad_b /= nf;

            vel_b = mu * vel_b - lr * grad_b;
            bias += vel_b;

            for j in 0..d {
                if inv_stds[j] == 0.0 {
                    continue;
                }
                let col = &x.cols[j];
                let mean = means[j];
                let inv_s = inv_stds[j];
                let mut dot = 0.0f64;
                for i in 0..n {
                    dot += errs[i] * (f64::from(col[i]) - mean);
                }
                let look_wj = weights[j] + mu * vel_w[j];
                let grad_j = (dot * inv_s) / nf + l2 * look_wj;
                vel_w[j] = mu * vel_w[j] - lr * grad_j;
                weights[j] += vel_w[j];
            }
        }

        Self { means, inv_stds, weights, bias }
    }

    pub fn predict_proba(&self, x: &FeatureMatrix) -> Vec<f64> {
        let n = x.n_samples;
        let d = x.n_features();
        let mut logits = vec![self.bias; n];
        for j in 0..d {
            if self.inv_stds[j] == 0.0 {
                continue;
            }
            let scale = self.weights[j] * self.inv_stds[j];
            let shift = -self.weights[j] * self.means[j] * self.inv_stds[j];
            let col = &x.cols[j];
            for i in 0..n {
                logits[i] += scale * f64::from(col[i]) + shift;
            }
        }
        logits.into_iter().map(sigmoid).collect()
    }
}

// ---------------------------------------------------------------------------
// Model 2: Pure-Rust 50-Round Gradient-Boosted Decision Stumps (Histogram GBDT)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
pub struct DecisionStump {
    pub feature: usize,
    pub threshold: f32,
    pub left_val: f64,
    pub right_val: f64,
}

pub struct BoostedStumps {
    pub init_logit: f64,
    pub lr: f64,
    pub stumps: Vec<DecisionStump>,
}

impl BoostedStumps {
    pub fn fit(x: &FeatureMatrix, y: &[u8], rounds: usize, lr: f64, n_bins: usize) -> Self {
        let n = x.n_samples;
        let d = x.n_features();
        assert_eq!(n, y.len());
        let l2 = 1.0f64;

        let pos: usize = y.iter().map(|&v| v as usize).sum();
        let p0 = ((pos as f64) / (n as f64)).clamp(1e-6, 1.0 - 1e-6);
        let init_logit = (p0 / (1.0 - p0)).ln();

        // Precompute per-feature uniform bin edges and binned column arrays once.
        let mut col_mins = vec![0.0f32; d];
        let mut col_steps = vec![1.0f32; d];
        let mut binned: Vec<Vec<u8>> = Vec::with_capacity(d);

        for j in 0..d {
            let col = &x.cols[j];
            let mut mn = f32::INFINITY;
            let mut mx = f32::NEG_INFINITY;
            for &v in col {
                if v < mn {
                    mn = v;
                }
                if v > mx {
                    mx = v;
                }
            }
            col_mins[j] = mn;
            let span = mx - mn;
            let mut bcol = vec![0u8; n];
            if span > 1e-12 {
                let step = span / (n_bins as f32);
                col_steps[j] = step;
                let inv_step = (n_bins as f32) / span;
                let max_bin = (n_bins - 1) as u8;
                for i in 0..n {
                    let b = ((col[i] - mn) * inv_step) as usize;
                    bcol[i] = (b.min(max_bin as usize)) as u8;
                }
            } else {
                col_steps[j] = 0.0;
            }
            binned.push(bcol);
        }

        let mut preds = vec![init_logit; n];
        let mut grads = vec![0.0f64; n];
        let mut hess = vec![0.0f64; n];
        let mut stumps = Vec::with_capacity(rounds);

        let mut bin_g = vec![0.0f64; n_bins];
        let mut bin_h = vec![0.0f64; n_bins];

        for _ in 0..rounds {
            let mut total_g = 0.0f64;
            let mut total_h = 0.0f64;
            for i in 0..n {
                let p = sigmoid(preds[i]);
                let g = p - f64::from(y[i]);
                let h = (p * (1.0 - p)).max(1e-6);
                grads[i] = g;
                hess[i] = h;
                total_g += g;
                total_h += h;
            }

            let base_score = (total_g * total_g) / (total_h + l2);
            let mut best_gain = 0.0f64;
            let mut best_feat = 0usize;
            let mut best_bin = 0usize;
            let mut best_left = 0.0f64;
            let mut best_right = 0.0f64;

            for j in 0..d {
                if col_steps[j] == 0.0 {
                    continue;
                }
                bin_g.fill(0.0);
                bin_h.fill(0.0);
                let bcol = &binned[j];
                for i in 0..n {
                    let b = bcol[i] as usize;
                    bin_g[b] += grads[i];
                    bin_h[b] += hess[i];
                }

                let mut lg = 0.0f64;
                let mut lh = 0.0f64;
                for b in 0..(n_bins - 1) {
                    lg += bin_g[b];
                    lh += bin_h[b];
                    let rg = total_g - lg;
                    let rh = total_h - lh;
                    if lh < 1.0 || rh < 1.0 {
                        continue;
                    }
                    let gain = (lg * lg) / (lh + l2) + (rg * rg) / (rh + l2) - base_score;
                    if gain > best_gain {
                        best_gain = gain;
                        best_feat = j;
                        best_bin = b;
                        best_left = -lg / (lh + l2);
                        best_right = -rg / (rh + l2);
                    }
                }
            }

            let threshold = col_mins[best_feat] + ((best_bin + 1) as f32) * col_steps[best_feat];
            let stump = DecisionStump {
                feature: best_feat,
                threshold,
                left_val: best_left,
                right_val: best_right,
            };
            stumps.push(stump);

            let col = &x.cols[best_feat];
            for i in 0..n {
                let delta = if col[i] < threshold { best_left } else { best_right };
                preds[i] += lr * delta;
            }
        }

        Self { init_logit, lr, stumps }
    }

    pub fn predict_proba(&self, x: &FeatureMatrix) -> Vec<f64> {
        let n = x.n_samples;
        let mut logits = vec![self.init_logit; n];
        for stump in &self.stumps {
            let col = &x.cols[stump.feature];
            for i in 0..n {
                let delta = if col[i] < stump.threshold {
                    stump.left_val
                } else {
                    stump.right_val
                };
                logits[i] += self.lr * delta;
            }
        }
        logits.into_iter().map(sigmoid).collect()
    }
}

// ---------------------------------------------------------------------------
// Exact ROC-AUC, 200-draw Bootstrap 95% CI, and Hanley-McNeil Power
// ---------------------------------------------------------------------------

/// Compute exact midrank ROC-AUC on pre-sorted `(score, label)` pairs with integer weights.
fn weighted_auc_sorted(sorted: &[(f64, u8)], weights: &[u32]) -> f64 {
    let n = sorted.len();
    let mut n_pos = 0u64;
    let mut n_neg = 0u64;
    let mut rank_sum_pos = 0.0f64;
    let mut cum_w = 0u64;

    let mut i = 0;
    while i < n {
        let s = sorted[i].0;
        let mut tie_w = 0u64;
        let mut tie_pos = 0u64;
        let mut j = i;
        while j < n && sorted[j].0 == s {
            let w = u64::from(weights[j]);
            tie_w += w;
            if sorted[j].1 == 1 {
                tie_pos += w;
            }
            j += 1;
        }
        if tie_w > 0 {
            let avg_rank = (cum_w as f64) + 0.5 * ((tie_w + 1) as f64);
            rank_sum_pos += (tie_pos as f64) * avg_rank;
            n_pos += tie_pos;
            n_neg += tie_w - tie_pos;
            cum_w += tie_w;
        }
        i = j;
    }

    if n_pos == 0 || n_neg == 0 {
        return 0.5;
    }
    let u = rank_sum_pos - (n_pos as f64) * ((n_pos + 1) as f64) * 0.5;
    u / ((n_pos as f64) * (n_neg as f64))
}

#[derive(Clone, Copy, Debug)]
pub struct AucResult {
    pub auc: f64,
    pub ci_low: f64,
    pub ci_high: f64,
    pub n_test: usize,
    pub n_pos: usize,
    pub n_neg: usize,
    pub se_null: f64,
    pub mda_95: f64,
}

pub fn hanley_mcneil_power(n_pos: usize, n_neg: usize) -> (f64, f64) {
    let np = n_pos as f64;
    let nn = n_neg as f64;
    if np < 1.0 || nn < 1.0 {
        return (0.5, 1.0);
    }
    let var = (0.25 + (np + nn - 2.0) / 12.0) / (np * nn);
    let se = var.sqrt();
    // Two-sided alpha=0.05 (z=1.959964) + 95% power (z=1.644854)
    let mda = 0.5 + 3.604_818 * se;
    (se, mda)
}

pub fn evaluate_auc_with_bootstrap(
    scores: &[f64],
    labels: &[u8],
    draws: usize,
    seed: u64,
) -> AucResult {
    let n = scores.len();
    assert_eq!(n, labels.len());
    let mut sorted: Vec<(f64, u8)> = scores.iter().copied().zip(labels.iter().copied()).collect();
    sorted.sort_by(|a, b| a.0.total_cmp(&b.0));

    let unit_weights = vec![1u32; n];
    let auc = weighted_auc_sorted(&sorted, &unit_weights);
    let n_pos = labels.iter().filter(|&&v| v == 1).count();
    let n_neg = n - n_pos;
    let (se_null, mda_95) = hanley_mcneil_power(n_pos, n_neg);

    let mut rng = Rng::new(seed);
    let mut weights = vec![0u32; n];
    let mut boot_aucs = Vec::with_capacity(draws);
    for _ in 0..draws {
        weights.fill(0);
        for _ in 0..n {
            let idx = rng.next_usize(n);
            weights[idx] += 1;
        }
        boot_aucs.push(weighted_auc_sorted(&sorted, &weights));
    }
    boot_aucs.sort_by(|a, b| a.total_cmp(b));
    let lo_idx = ((draws as f64) * 0.025).floor() as usize;
    let hi_idx = (((draws as f64) * 0.975).ceil() as usize).saturating_sub(1).min(draws - 1);

    AucResult {
        auc,
        ci_low: boot_aucs[lo_idx],
        ci_high: boot_aucs[hi_idx],
        n_test: n,
        n_pos,
        n_neg,
        se_null,
        mda_95,
    }
}

/// Deterministic train/test split indices.
pub fn split_indices(n: usize, train_frac: f64, seed: u64) -> (Vec<usize>, Vec<usize>) {
    let mut idx: Vec<usize> = (0..n).collect();
    let mut rng = Rng::new(seed);
    rng.shuffle(&mut idx);
    let split = ((n as f64) * train_frac).round() as usize;
    let test = idx.split_off(split);
    (idx, test)
}

pub fn select_labels(labels: &[u8], indices: &[usize]) -> Vec<u8> {
    indices.iter().map(|&i| labels[i]).collect()
}

pub fn planted_x_parity_labels(points: &[Point]) -> Vec<u8> {
    points.iter().map(|pt| u8::from(pt.x % 2 == 0)).collect()
}

pub fn planted_chi_x1_labels(points: &[Point], p: u64) -> Vec<u8> {
    points
        .iter()
        .map(|pt| u8::from(legendre_symbol(mod_add(pt.x, 1, p), p) == 1))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_curve_group_law_and_mitm_s3_exact_small() {
        // Small prime p = 101: brute-force S_3 vs MITM S_3 must match bit-for-bit.
        let ds = build_curve_dataset(101, 3, 50);
        assert!(is_prime(ds.curve.order));
        assert_ne!(ds.curve.trace, 0);
        assert_ne!(ds.curve.j_inv, 0);
        assert_ne!(ds.curve.j_inv, 1728 % 101);
        for &pt in &ds.points {
            assert!(ds.curve.is_on_curve(pt));
        }

        // Naive brute-force O(|F_B|^3) check
        let fb: Vec<Point> = ds.points.iter().copied().filter(|pt| pt.x < ds.x_bound).collect();
        assert_eq!(fb.len(), ds.factor_base_size);
        let mut expected = vec![0u8; ds.points.len()];
        for &p1 in &fb {
            for &p2 in &fb {
                let s12 = ds.curve.add(Some(p1), Some(p2));
                for &p3 in &fb {
                    if let Some(s123) = ds.curve.add(s12, Some(p3)) {
                        let pos = ds.points.iter().position(|&q| q == s123).unwrap();
                        expected[pos] = 1;
                    }
                }
            }
        }
        assert_eq!(ds.s3_labels, expected, "MITM S_3 must match brute-force S_3 exactly");
    }

    #[test]
    fn test_planted_controls_achieve_high_auc() {
        let ds = build_curve_dataset(1009, 3, 900);
        let feats_all = extract_combined_features(&ds.points, ds.curve.p);
        let (tr_idx, te_idx) = split_indices(ds.points.len(), 0.8, 42);

        // Planted x parity on bits
        let y_par = planted_x_parity_labels(&ds.points);
        let f_bits = feats_all.slice_from_combined(FeatureSet::Bits);
        let x_tr = f_bits.select_rows(&tr_idx);
        let x_te = f_bits.select_rows(&te_idx);
        let y_tr = select_labels(&y_par, &tr_idx);
        let y_te = select_labels(&y_par, &te_idx);

        let lr = LogisticRegression::fit(&x_tr, &y_tr, 1e-3, 120);
        let res_lr = evaluate_auc_with_bootstrap(&lr.predict_proba(&x_te), &y_te, 50, 1);
        assert!(res_lr.auc >= 0.99, "logreg planted_x_parity AUC={}", res_lr.auc);

        let gb = BoostedStumps::fit(&x_tr, &y_tr, 50, 0.1, 32);
        let res_gb = evaluate_auc_with_bootstrap(&gb.predict_proba(&x_te), &y_te, 50, 2);
        assert!(res_gb.auc >= 0.99, "gbdt planted_x_parity AUC={}", res_gb.auc);

        // Planted chi(x+1) on legendre
        let y_chi = planted_chi_x1_labels(&ds.points, ds.curve.p);
        let f_leg = feats_all.slice_from_combined(FeatureSet::Legendre);
        let x_tr = f_leg.select_rows(&tr_idx);
        let x_te = f_leg.select_rows(&te_idx);
        let y_tr = select_labels(&y_chi, &tr_idx);
        let y_te = select_labels(&y_chi, &te_idx);

        let lr2 = LogisticRegression::fit(&x_tr, &y_tr, 1e-3, 120);
        let res_lr2 = evaluate_auc_with_bootstrap(&lr2.predict_proba(&x_te), &y_te, 50, 3);
        assert!(res_lr2.auc >= 0.99, "logreg planted_chi_x1 AUC={}", res_lr2.auc);

        let gb2 = BoostedStumps::fit(&x_tr, &y_tr, 50, 0.1, 32);
        let res_gb2 = evaluate_auc_with_bootstrap(&gb2.predict_proba(&x_te), &y_te, 50, 4);
        assert!(res_gb2.auc >= 0.99, "gbdt planted_chi_x1 AUC={}", res_gb2.auc);
    }

    #[test]
    fn test_auc_exact_known_values() {
        let scores = vec![0.1, 0.2, 0.3, 0.4];
        let labels = vec![0, 0, 1, 1];
        let res = evaluate_auc_with_bootstrap(&scores, &labels, 50, 7);
        assert!((res.auc - 1.0).abs() < 1e-12);

        let labels_rev = vec![1, 1, 0, 0];
        let res_rev = evaluate_auc_with_bootstrap(&scores, &labels_rev, 50, 7);
        assert!(res_rev.auc.abs() < 1e-12);

        let scores_tie = vec![0.5, 0.5, 0.5, 0.5];
        let res_tie = evaluate_auc_with_bootstrap(&scores_tie, &labels, 50, 7);
        assert!((res_tie.auc - 0.5).abs() < 1e-12);
    }

    #[test]
    fn test_hanley_mcneil_power_formula() {
        let (se, mda) = hanley_mcneil_power(10_000, 10_000);
        assert!((se - 0.004_082_4).abs() < 1e-5, "se={se}");
        assert!(mda < 0.515, "mda={mda}");
    }
}
