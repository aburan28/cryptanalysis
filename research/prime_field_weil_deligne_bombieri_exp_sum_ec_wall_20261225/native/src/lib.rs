#![forbid(unsafe_code)]

use std::f64::consts::TAU;
use std::time::Instant;

/// Deterministic SplitMix64 PRNG matching SEEDS.json (`splitmix64-v1`).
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

    pub fn gen_range(&mut self, low: u64, high_excl: u64) -> u64 {
        assert!(high_excl > low);
        let span = high_excl - low;
        low + (self.next_u64() % span)
    }
}

/// Exact field operation counter (`ops30 = fmul + 30 * finv`).
#[derive(Clone, Copy, Debug, Default)]
pub struct FieldCounter {
    pub fmul: u64,
    pub finv: u64,
}

impl FieldCounter {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

/// Complex number in f64 for exact character-sum evaluation `e_p(v) = exp(2*pi*i*v/p)`.
#[derive(Clone, Copy, Debug, Default)]
pub struct Complex {
    pub re: f64,
    pub im: f64,
}

impl Complex {
    pub fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }

    pub fn add_assign(&mut self, other: Complex) {
        self.re += other.re;
        self.im += other.im;
    }

    pub fn norm_sq(&self) -> f64 {
        self.re * self.re + self.im * self.im
    }

    pub fn abs(&self) -> f64 {
        self.norm_sq().sqrt()
    }
}

/// Precomputed exact roots of unity `e_p(r) = exp(2*pi*i*r/p)` for `r in 0..p`.
#[derive(Clone, Debug)]
pub struct CharTable {
    pub p: u64,
    pub cos_tab: Vec<f64>,
    pub sin_tab: Vec<f64>,
}

impl CharTable {
    pub fn new(p: u64) -> Self {
        let pf = p as f64;
        let mut cos_tab = Vec::with_capacity(p as usize);
        let mut sin_tab = Vec::with_capacity(p as usize);
        for r in 0..p {
            let angle = TAU * (r as f64) / pf;
            cos_tab.push(angle.cos());
            sin_tab.push(angle.sin());
        }
        Self { p, cos_tab, sin_tab }
    }

    #[inline]
    pub fn eval(&self, v: u64) -> Complex {
        let idx = (v % self.p) as usize;
        Complex::new(self.cos_tab[idx], self.sin_tab[idx])
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (p as u128)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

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

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    if a.is_multiple_of(p) {
        return None;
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
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += p as i128;
    }
    Some(t as u64)
}

/// Deterministic Miller-Rabin primality test for all 64-bit unsigned integers.
pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &sp in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == sp {
            return true;
        }
        if n.is_multiple_of(sp) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    let bases = [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022];
    for &a in &bases {
        if a.is_multiple_of(n) {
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

/// Fast Jacobi symbol (a / n) for odd n >= 3.
pub fn jacobi(mut a: u64, mut n: u64) -> i32 {
    a %= n;
    let mut result = 1i32;
    while a != 0 {
        while a.is_multiple_of(2) {
            a >>= 1;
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

/// Tonelli-Shanks modular square root modulo odd prime p.
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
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
    while q.is_multiple_of(2) {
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

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct EcCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: Point,
}

impl EcCurve {
    pub fn is_nonsingular(p: u64, a: u64, b: u64) -> bool {
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        disc != 0
    }

    pub fn j_not_0_or_1728(p: u64, a: u64, b: u64) -> bool {
        !a.is_multiple_of(p) && !b.is_multiple_of(p)
    }

    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mod_mul(x, x, self.p);
        let x3 = mod_mul(x2, x, self.p);
        mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                x < self.p && y < self.p && mod_mul(y, y, self.p) == self.rhs(x)
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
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

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut dummy = FieldCounter::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn add_counted(&self, p1: Point, p2: Point, cnt: &mut FieldCounter) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    // Point doubling: lambda = (3*x1^2 + a) / (2*y1)
                    let x1_sq = mod_mul(x1, x1, p);
                    cnt.fmul += 1;
                    let num = mod_add(mod_mul(3, x1_sq, p), self.a, p);
                    cnt.fmul += 1;
                    let den = mod_add(y1, y1, p);
                    let inv = mod_inv(den, p).expect("non-zero 2*y1");
                    cnt.finv += 1;
                    let lam = mod_mul(num, inv, p);
                    cnt.fmul += 1;
                    let lam_sq = mod_mul(lam, lam, p);
                    cnt.fmul += 1;
                    let x3 = mod_sub(mod_sub(lam_sq, x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    cnt.fmul += 1;
                    Point::Affine(x3, y3)
                } else {
                    // Point addition: lambda = (y2 - y1) / (x2 - x1)
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let inv = mod_inv(den, p).expect("x1 != x2");
                    cnt.finv += 1;
                    let lam = mod_mul(num, inv, p);
                    cnt.fmul += 1;
                    let lam_sq = mod_mul(lam, lam, p);
                    cnt.fmul += 1;
                    let x3 = mod_sub(mod_sub(lam_sq, x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    cnt.fmul += 1;
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut res = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add(res, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        res
    }

    pub fn count_points_exact(p: u64, a: u64, b: u64) -> u64 {
        let mut total: i64 = 1 + (p as i64);
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let x3 = mod_mul(x2, x, p);
            let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
            total += jacobi(rhs, p) as i64;
        }
        total as u64
    }

    pub fn find_generator(p: u64, a: u64, b: u64, order: u64, rng: &mut SplitMix64) -> Point {
        let tmp = EcCurve {
            p,
            a,
            b,
            order,
            gen: Point::Inf,
        };
        loop {
            let x = rng.gen_range(1, p);
            let rhs = tmp.rhs(x);
            if let Some(y) = mod_sqrt(rhs, p) {
                if y != 0 {
                    let pt = Point::Affine(x, y);
                    if tmp.scalar_mul(order, pt) == Point::Inf {
                        return pt;
                    }
                }
            }
        }
    }

    pub fn sample_prime_order_for_prime(p: u64, rng: &mut SplitMix64) -> Self {
        assert!(is_prime(p) && p >= 11);
        loop {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            if !Self::is_nonsingular(p, a, b) || !Self::j_not_0_or_1728(p, a, b) {
                continue;
            }
            let n = Self::count_points_exact(p, a, b);
            if n != p && is_prime(n) {
                let gen = Self::find_generator(p, a, b, n, rng);
                let curve = Self {
                    p,
                    a,
                    b,
                    order: n,
                    gen,
                };
                assert!(curve.is_on_curve(gen));
                assert_eq!(curve.scalar_mul(n, gen), Point::Inf);
                return curve;
            }
        }
    }

    pub fn sample_prime_order_bits(bits: u32, rng: &mut SplitMix64) -> Self {
        let low = 1u64 << (bits - 1);
        let high = 1u64 << bits;
        loop {
            let mut p = rng.gen_range(low, high) | 1;
            if p >= high {
                p = low | 1;
            }
            if !is_prime(p) {
                continue;
            }
            for _ in 0..24 {
                let a = rng.gen_range(1, p);
                let b = rng.gen_range(1, p);
                if !Self::is_nonsingular(p, a, b) || !Self::j_not_0_or_1728(p, a, b) {
                    continue;
                }
                let n = Self::count_points_exact(p, a, b);
                if n != p && is_prime(n) {
                    let gen = Self::find_generator(p, a, b, n, rng);
                    let curve = Self {
                        p,
                        a,
                        b,
                        order: n,
                        gen,
                    };
                    assert!(curve.is_on_curve(gen));
                    assert_eq!(curve.scalar_mul(n, gen), Point::Inf);
                    return curve;
                }
            }
        }
    }
}

// ============================================================================
// Panel 1: Positive Control A - O(p) Coherent Fourier Resonance on F_p^+
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel1Row {
    pub p: u64,
    pub c_secret: u64,
    pub d_shift: u64,
    pub c_recovered: u64,
    pub exact_match: bool,
    pub peak_mag: f64,
    pub peak_err: f64,
    pub peak_over_sqrt_p: f64,
    pub max_off_peak: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Summary {
    pub total_primes: usize,
    pub exact_recoveries: usize,
    pub max_peak_err: f64,
    pub max_off_peak: f64,
    pub min_peak_over_sqrt_p: f64,
    pub max_peak_over_sqrt_p: f64,
    pub wall_ms: f64,
}

pub fn run_panel1_linear_maps(primes: &[u64], seed: u64) -> (Vec<Panel1Row>, Panel1Summary) {
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut rows = Vec::with_capacity(primes.len());
    let mut exact_recoveries = 0usize;
    let mut max_peak_err = 0.0f64;
    let mut max_off_peak_global = 0.0f64;
    let mut min_ratio = f64::INFINITY;
    let mut max_ratio = 0.0f64;

    for &p in primes {
        assert!(is_prime(p));
        let tab = CharTable::new(p);
        let c = rng.gen_range(1, p);
        let d = rng.gen_range(0, p);
        let f_vals: Vec<u64> = (0..p).map(|k| (c * k + d) % p).collect();

        let mut best_a = 0u64;
        let mut best_mag = -1.0f64;
        let mut peak_c_mag = 0.0f64;
        let mut max_off_peak = 0.0f64;

        for a in 0..p {
            let mut sum = Complex::default();
            let mut ak = 0u64;
            for &fk in &f_vals {
                let diff = if fk >= ak { fk - ak } else { p + fk - ak };
                sum.add_assign(tab.eval(diff));
                ak += a;
                if ak >= p {
                    ak -= p;
                }
            }
            let mag = sum.abs();
            if mag > best_mag {
                best_mag = mag;
                best_a = a;
            }
            if a == c {
                peak_c_mag = mag;
            } else if mag > max_off_peak {
                max_off_peak = mag;
            }
        }

        let exact_match = best_a == c;
        if exact_match {
            exact_recoveries += 1;
        }
        let peak_err = (peak_c_mag - (p as f64)).abs();
        let ratio = peak_c_mag / (p as f64).sqrt();
        max_peak_err = max_peak_err.max(peak_err);
        max_off_peak_global = max_off_peak_global.max(max_off_peak);
        min_ratio = min_ratio.min(ratio);
        max_ratio = max_ratio.max(ratio);

        rows.push(Panel1Row {
            p,
            c_secret: c,
            d_shift: d,
            c_recovered: best_a,
            exact_match,
            peak_mag: peak_c_mag,
            peak_err,
            peak_over_sqrt_p: ratio,
            max_off_peak,
        });
    }

    let summary = Panel1Summary {
        total_primes: primes.len(),
        exact_recoveries,
        max_peak_err,
        max_off_peak: max_off_peak_global,
        min_peak_over_sqrt_p: min_ratio,
        max_peak_over_sqrt_p: max_ratio,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    };
    (rows, summary)
}

// ============================================================================
// Panel 2: Positive Control B - Exact Kloosterman Sums & Parseval Energy
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel2Row {
    pub p: u64,
    pub eval_count: u64,
    pub weil_violations: u64,
    pub max_k_over_sqrt_p: f64,
    pub mean_k_over_sqrt_p: f64,
    pub max_im_abs: f64,
    pub parseval_measured: f64,
    pub parseval_exact: u64,
    pub parseval_rel_err: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Summary {
    pub total_primes: usize,
    pub total_evaluations: u64,
    pub total_weil_violations: u64,
    pub parseval_verified_primes: usize,
    pub max_k_over_sqrt_p: f64,
    pub mean_k_over_sqrt_p: f64,
    pub max_im_abs: f64,
    pub max_parseval_rel_err: f64,
    pub wall_ms: f64,
}

pub fn run_panel2_kloosterman(primes: &[u64]) -> (Vec<Panel2Row>, Panel2Summary) {
    let t0 = Instant::now();
    let mut rows = Vec::with_capacity(primes.len());
    let mut total_evals = 0u64;
    let mut total_violations = 0u64;
    let mut parseval_ok = 0usize;
    let mut global_max_ratio = 0.0f64;
    let mut sum_ratio = 0.0f64;
    let mut global_max_im = 0.0f64;
    let mut global_max_rel_err = 0.0f64;

    for &p in primes {
        assert!(is_prime(p));
        let tab = CharTable::new(p);
        let sqrt_p = (p as f64).sqrt();
        let weil_bound = 2.0 * sqrt_p;
        let invs: Vec<u64> = (1..p).map(|x| mod_inv(x, p).unwrap()).collect();

        let mut violations = 0u64;
        let mut max_ratio = 0.0f64;
        let mut local_sum_ratio = 0.0f64;
        let mut max_im = 0.0f64;
        let mut parseval_sum = 0.0f64;

        for a in 1..p {
            let mut sum = Complex::default();
            let mut ax = a;
            for &xinv in &invs {
                let idx = ax + xinv;
                let idx = if idx >= p { idx - p } else { idx };
                sum.add_assign(tab.eval(idx));
                ax += a;
                if ax >= p {
                    ax -= p;
                }
            }
            let nsq = sum.norm_sq();
            let mag = nsq.sqrt();
            parseval_sum += nsq;
            let ratio = mag / sqrt_p;
            max_ratio = max_ratio.max(ratio);
            local_sum_ratio += ratio;
            max_im = max_im.max(sum.im.abs());
            if mag > weil_bound + 1e-12 {
                violations += 1;
            }
        }

        let exact_parseval = p * p - p - 1;
        let rel_err = (parseval_sum - (exact_parseval as f64)).abs() / (exact_parseval as f64);
        if rel_err < 1e-11 {
            parseval_ok += 1;
        }
        let eval_count = p - 1;
        total_evals += eval_count;
        total_violations += violations;
        global_max_ratio = global_max_ratio.max(max_ratio);
        sum_ratio += local_sum_ratio;
        global_max_im = global_max_im.max(max_im);
        global_max_rel_err = global_max_rel_err.max(rel_err);

        rows.push(Panel2Row {
            p,
            eval_count,
            weil_violations: violations,
            max_k_over_sqrt_p: max_ratio,
            mean_k_over_sqrt_p: local_sum_ratio / (eval_count as f64),
            max_im_abs: max_im,
            parseval_measured: parseval_sum,
            parseval_exact: exact_parseval,
            parseval_rel_err: rel_err,
        });
    }

    let summary = Panel2Summary {
        total_primes: primes.len(),
        total_evaluations: total_evals,
        total_weil_violations: total_violations,
        parseval_verified_primes: parseval_ok,
        max_k_over_sqrt_p: global_max_ratio,
        mean_k_over_sqrt_p: sum_ratio / (total_evals as f64),
        max_im_abs: global_max_im,
        max_parseval_rel_err: global_max_rel_err,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    };
    (rows, summary)
}

// ============================================================================
// Panel 3A: Exact Exhaustive Bombieri-Weil Cancellation Wall on E(F_p)
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel3ARow {
    pub p: u64,
    pub a_coeff: u64,
    pub b_coeff: u64,
    pub order: u64,
    pub sx_evals: u64,
    pub sx_bw_violations: u64,
    pub sx_max_over_sqrt_p: f64,
    pub sx_mean_over_sqrt_p: f64,
    pub sx_parseval_exact: u64,
    pub sx_parseval_rel_err: f64,
    pub sy_bw_violations: u64,
    pub sy_max_over_sqrt_p: f64,
    pub sy_max_im_abs: f64,
    pub sxy_evals: u64,
    pub sxy_bw_violations: u64,
    pub sxy_max_over_sqrt_p: f64,
    pub sxy_mean_over_sqrt_p: f64,
    pub half_max_over_sqrt_p: f64,
    pub half_max_over_sqrt_p_ln_p: f64,
    pub x_mult_two_exact: bool,
}

#[derive(Clone, Debug)]
pub struct Panel3ASummary {
    pub total_curves: usize,
    pub total_sx_evals: u64,
    pub total_sx_bw_violations: u64,
    pub sx_parseval_verified_curves: usize,
    pub max_sx_parseval_rel_err: f64,
    pub max_sx_over_sqrt_p: f64,
    pub mean_sx_over_sqrt_p: f64,
    pub total_sy_bw_violations: u64,
    pub sy_im_zero_verified_curves: usize,
    pub max_sy_im_abs: f64,
    pub max_sy_over_sqrt_p: f64,
    pub total_sxy_evals: u64,
    pub total_sxy_bw_violations: u64,
    pub max_sxy_over_sqrt_p: f64,
    pub mean_sxy_over_sqrt_p: f64,
    pub max_half_over_sqrt_p: f64,
    pub max_half_over_sqrt_p_ln_p: f64,
    pub x_mult_two_verified_curves: usize,
    pub wall_ms: f64,
}

pub fn run_panel3a_bombieri_weil_ec(
    primes: &[u64],
    num_2d_pairs: usize,
    seed: u64,
) -> (Vec<Panel3ARow>, Panel3ASummary) {
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut rows = Vec::with_capacity(primes.len());

    let mut total_sx_evals = 0u64;
    let mut total_sx_viol = 0u64;
    let mut sx_parseval_ok = 0usize;
    let mut max_sx_parseval_err = 0.0f64;
    let mut global_max_sx = 0.0f64;
    let mut global_sum_sx = 0.0f64;

    let mut total_sy_viol = 0u64;
    let mut sy_im_ok = 0usize;
    let mut global_max_sy_im = 0.0f64;
    let mut global_max_sy = 0.0f64;

    let mut total_sxy_evals = 0u64;
    let mut total_sxy_viol = 0u64;
    let mut global_max_sxy = 0.0f64;
    let mut global_sum_sxy = 0.0f64;

    let mut global_max_half = 0.0f64;
    let mut global_max_half_log = 0.0f64;
    let mut x_mult_ok = 0usize;

    for &p in primes {
        let curve = EcCurve::sample_prime_order_for_prime(p, &mut rng);
        let tab = CharTable::new(p);
        let sqrt_p = (p as f64).sqrt();
        let ln_p = (p as f64).ln();

        // Enumerate all N - 1 affine points in cyclic order [k]G, k = 1..N-1.
        let mut xs = Vec::with_capacity((curve.order - 1) as usize);
        let mut ys = Vec::with_capacity((curve.order - 1) as usize);
        let mut x_counts = vec![0u32; p as usize];
        let mut cur = curve.gen;
        for _ in 1..curve.order {
            if let Point::Affine(x, y) = cur {
                xs.push(x);
                ys.push(y);
                x_counts[x as usize] += 1;
            } else {
                panic!("unexpected Point::Inf in prime-order orbit");
            }
            cur = curve.add(cur, curve.gen);
        }
        assert_eq!(cur, Point::Inf);
        let x_mult_two_exact = x_counts.iter().all(|&c| c == 0 || c == 2);
        if x_mult_two_exact {
            x_mult_ok += 1;
        }

        // 1D S_x(a) and S_y(b) for all a, b in 1..p
        let mut sx_viol = 0u64;
        let mut sx_max_r = 0.0f64;
        let mut sx_sum_r = 0.0f64;
        let mut sx_parseval = 0.0f64;

        let mut sy_viol = 0u64;
        let mut sy_max_r = 0.0f64;
        let mut sy_max_im = 0.0f64;

        let half_len = (curve.order / 2) as usize;
        let mut half_max_r = 0.0f64;

        for a in 1..p {
            let mut sx = Complex::default();
            let mut sy = Complex::default();
            let mut shalf = Complex::default();
            for (idx_pt, (&x, &y)) in xs.iter().zip(ys.iter()).enumerate() {
                let ex = tab.eval((a * x) % p);
                let ey = tab.eval((a * y) % p);
                sx.add_assign(ex);
                sy.add_assign(ey);
                if idx_pt < half_len {
                    shalf.add_assign(ex);
                }
            }
            let sx_nsq = sx.norm_sq();
            let sx_mag = sx_nsq.sqrt();
            sx_parseval += sx_nsq;
            let sx_r = sx_mag / sqrt_p;
            sx_max_r = sx_max_r.max(sx_r);
            sx_sum_r += sx_r;
            if sx_mag > 3.0 * sqrt_p + 1e-11 {
                sx_viol += 1;
            }

            let sy_mag = sy.abs();
            let sy_r = sy_mag / sqrt_p;
            sy_max_r = sy_max_r.max(sy_r);
            sy_max_im = sy_max_im.max(sy.im.abs());
            if sy_mag > 4.0 * sqrt_p + 1e-11 {
                sy_viol += 1;
            }

            let half_r = shalf.abs() / sqrt_p;
            half_max_r = half_max_r.max(half_r);
        }

        let nm1 = curve.order - 1;
        let sx_parseval_exact = nm1 * (2 * p - nm1);
        let sx_parseval_rel_err =
            (sx_parseval - (sx_parseval_exact as f64)).abs() / (sx_parseval_exact as f64);
        if sx_parseval_rel_err < 1e-11 {
            sx_parseval_ok += 1;
        }
        if sy_max_im < 1e-11 {
            sy_im_ok += 1;
        }

        // 2D S_{xy}(a, b) for 256 deterministic non-trivial pairs (a, b) with a, b in 1..p
        let mut sxy_viol = 0u64;
        let mut sxy_max_r = 0.0f64;
        let mut sxy_sum_r = 0.0f64;
        for _ in 0..num_2d_pairs {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            let mut sxy = Complex::default();
            for (&x, &y) in xs.iter().zip(ys.iter()) {
                let arg = (a * x + b * y) % p;
                sxy.add_assign(tab.eval(arg));
            }
            let mag = sxy.abs();
            let r = mag / sqrt_p;
            sxy_max_r = sxy_max_r.max(r);
            sxy_sum_r += r;
            if mag > 4.0 * sqrt_p + 1e-11 {
                sxy_viol += 1;
            }
        }

        let eval_1d = p - 1;
        total_sx_evals += eval_1d;
        total_sx_viol += sx_viol;
        max_sx_parseval_err = max_sx_parseval_err.max(sx_parseval_rel_err);
        global_max_sx = global_max_sx.max(sx_max_r);
        global_sum_sx += sx_sum_r;

        total_sy_viol += sy_viol;
        global_max_sy_im = global_max_sy_im.max(sy_max_im);
        global_max_sy = global_max_sy.max(sy_max_r);

        total_sxy_evals += num_2d_pairs as u64;
        total_sxy_viol += sxy_viol;
        global_max_sxy = global_max_sxy.max(sxy_max_r);
        global_sum_sxy += sxy_sum_r;

        let half_max_log = half_max_r / ln_p;
        global_max_half = global_max_half.max(half_max_r);
        global_max_half_log = global_max_half_log.max(half_max_log);

        rows.push(Panel3ARow {
            p,
            a_coeff: curve.a,
            b_coeff: curve.b,
            order: curve.order,
            sx_evals: eval_1d,
            sx_bw_violations: sx_viol,
            sx_max_over_sqrt_p: sx_max_r,
            sx_mean_over_sqrt_p: sx_sum_r / (eval_1d as f64),
            sx_parseval_exact,
            sx_parseval_rel_err,
            sy_bw_violations: sy_viol,
            sy_max_over_sqrt_p: sy_max_r,
            sy_max_im_abs: sy_max_im,
            sxy_evals: num_2d_pairs as u64,
            sxy_bw_violations: sxy_viol,
            sxy_max_over_sqrt_p: sxy_max_r,
            sxy_mean_over_sqrt_p: sxy_sum_r / (num_2d_pairs as f64),
            half_max_over_sqrt_p: half_max_r,
            half_max_over_sqrt_p_ln_p: half_max_log,
            x_mult_two_exact,
        });
    }

    let summary = Panel3ASummary {
        total_curves: primes.len(),
        total_sx_evals,
        total_sx_bw_violations: total_sx_viol,
        sx_parseval_verified_curves: sx_parseval_ok,
        max_sx_parseval_rel_err: max_sx_parseval_err,
        max_sx_over_sqrt_p: global_max_sx,
        mean_sx_over_sqrt_p: global_sum_sx / (total_sx_evals as f64),
        total_sy_bw_violations: total_sy_viol,
        sy_im_zero_verified_curves: sy_im_ok,
        max_sy_im_abs: global_max_sy_im,
        max_sy_over_sqrt_p: global_max_sy,
        total_sxy_evals,
        total_sxy_bw_violations: total_sxy_viol,
        max_sxy_over_sqrt_p: global_max_sxy,
        mean_sxy_over_sqrt_p: global_sum_sxy / (total_sxy_evals as f64),
        max_half_over_sqrt_p: global_max_half,
        max_half_over_sqrt_p_ln_p: global_max_half_log,
        x_mult_two_verified_curves: x_mult_ok,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    };
    (rows, summary)
}

// ============================================================================
// Panel 3B: Cold E(F_p) Consecutive-Step Phase Independence (28 curves, 28k targets)
// ============================================================================

/// Exact Mann-Whitney U AUC and normal-approximation Z-score.
pub fn compute_auc_and_z(scores: &[f64], labels: &[u8]) -> (f64, f64) {
    let n = scores.len();
    assert_eq!(n, labels.len());
    let mut pairs: Vec<(f64, u8)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let mut n1 = 0u64;
    let mut n0 = 0u64;
    for &(_, y) in &pairs {
        if y == 1 {
            n1 += 1;
        } else {
            n0 += 1;
        }
    }
    if n0 == 0 || n1 == 0 {
        return (0.5, 0.0);
    }

    // Average ranks for ties (1-indexed)
    let mut rank_sum_1 = 0.0f64;
    let mut i = 0usize;
    while i < n {
        let mut j = i + 1;
        while j < n && (pairs[j].0 - pairs[i].0).abs() <= 1e-15 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + (j as f64));
        for &(_, y) in &pairs[i..j] {
            if y == 1 {
                rank_sum_1 += avg_rank;
            }
        }
        i = j;
    }

    let u1 = rank_sum_1 - (n1 as f64) * ((n1 + 1) as f64) / 2.0;
    let auc = u1 / ((n0 as f64) * (n1 as f64));
    let se = (((n0 + n1 + 1) as f64) / (12.0 * (n0 as f64) * (n1 as f64))).sqrt();
    let z = (auc - 0.5) / se;
    (auc, z)
}

/// Miller-Madow bias-corrected mutual information (in bits) using equal-frequency quantile bins.
pub fn compute_mi_bc_bits(scores: &[f64], labels: &[u8], bins: usize) -> f64 {
    let n = scores.len();
    assert_eq!(n, labels.len());
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| scores[i].total_cmp(&scores[j]));

    let mut c0 = vec![0usize; bins];
    let mut c1 = vec![0usize; bins];
    let mut tot0 = 0usize;
    let mut tot1 = 0usize;

    for (pos, &idx) in order.iter().enumerate() {
        let b = (pos * bins) / n;
        if labels[idx] == 1 {
            c1[b] += 1;
            tot1 += 1;
        } else {
            c0[b] += 1;
            tot0 += 1;
        }
    }

    let nf = n as f64;
    let mut mi = 0.0f64;
    for b in 0..bins {
        let cb = c0[b] + c1[b];
        if cb == 0 {
            continue;
        }
        if c0[b] > 0 && tot0 > 0 {
            let pxy = (c0[b] as f64) / nf;
            let px = (cb as f64) / nf;
            let py = (tot0 as f64) / nf;
            mi += pxy * (pxy / (px * py)).log2();
        }
        if c1[b] > 0 && tot1 > 0 {
            let pxy = (c1[b] as f64) / nf;
            let px = (cb as f64) / nf;
            let py = (tot1 as f64) / nf;
            mi += pxy * (pxy / (px * py)).log2();
        }
    }
    let mm_bias = ((bins - 1) as f64) / (2.0 * nf * std::f64::consts::LN_2);
    (mi - mm_bias).max(0.0)
}

pub const FEATURE_NAMES: [&str; 6] = [
    "cos_x",
    "sin_y",
    "cos_x_plus_xstep",
    "cos_x_plus_y",
    "lin_2x_3y",
    "dx_step",
];

#[derive(Clone, Debug)]
pub struct Panel3BCurveRow {
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub a_coeff: u64,
    pub b_coeff: u64,
    pub targets: usize,
    pub max_abs_z: f64,
    pub mean_auc: f64,
    pub mean_mi_bc: f64,
    pub max_mi_bc: f64,
    pub leaked: bool,
    pub cold_phase_solved: bool,
}

#[derive(Clone, Debug)]
pub struct Panel3BFeatureStat {
    pub name: String,
    pub mean_auc_lsb: f64,
    pub mean_auc_msb: f64,
    pub max_abs_z: f64,
    pub mean_mi_bc: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3BSummary {
    pub total_curves: usize,
    pub total_targets: usize,
    pub total_tests: usize,
    pub leaking_curves: usize,
    pub curves_13_18b_leaks: usize,
    pub curves_13_18b_max_abs_z: f64,
    pub lsb_max_abs_z: f64,
    pub msb_max_abs_z: f64,
    pub cold_phase_solves: usize,
    pub grand_mean_auc: f64,
    pub grand_mean_mi_bc: f64,
    pub global_max_abs_z: f64,
    pub bonferroni_z_threshold: f64,
    pub feature_stats: Vec<Panel3BFeatureStat>,
    pub wall_ms: f64,
}

pub fn sample_cold_curves(curve_bits: &[u32], seed: u64) -> Vec<(u32, EcCurve)> {
    let mut rng = SplitMix64::new(seed);
    curve_bits
        .iter()
        .map(|&b| (b, EcCurve::sample_prime_order_bits(b, &mut rng)))
        .collect()
}

pub fn run_panel3b_cold_phase_independence(
    curves: &[(u32, EcCurve)],
    targets_per_curve: usize,
    mi_bins: usize,
    bonferroni_z_threshold: f64,
    seed: u64,
) -> (Vec<Panel3BCurveRow>, Panel3BSummary) {
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut rows = Vec::with_capacity(curves.len());

    let mut feat_auc_lsb_sum = [0.0f64; 6];
    let mut feat_auc_msb_sum = [0.0f64; 6];
    let mut feat_max_z = [0.0f64; 6];
    let mut feat_mi_sum = [0.0f64; 6];

    let mut leaking_curves = 0usize;
    let mut curves_13_18b_leaks = 0usize;
    let mut curves_13_18b_max_abs_z = 0.0f64;
    let mut lsb_max_abs_z = 0.0f64;
    let mut msb_max_abs_z = 0.0f64;
    let mut cold_phase_solves = 0usize;
    let mut grand_auc_sum = 0.0f64;
    let mut grand_mi_sum = 0.0f64;
    let mut global_max_z = 0.0f64;
    let mut total_tests = 0usize;

    for (idx, (bits, curve)) in curves.iter().enumerate() {
        let p = curve.p;
        let pf = p as f64;
        let n = curve.order;
        let half_n = n / 2;

        let mut feats: [Vec<f64>; 6] = std::array::from_fn(|_| Vec::with_capacity(targets_per_curve));
        let mut lsb = Vec::with_capacity(targets_per_curve);
        let mut msb = Vec::with_capacity(targets_per_curve);
        let mut cold_phase_solved = false;

        for t_i in 0..targets_per_curve {
            let k = rng.gen_range(2, n - 1);
            let q = curve.scalar_mul(k, curve.gen);
            let q_step = curve.add(q, curve.gen);
            let (xq, yq) = match q {
                Point::Affine(x, y) => (x, y),
                Point::Inf => unreachable!(),
            };
            let xs = match q_step {
                Point::Affine(x, _) => x,
                Point::Inf => unreachable!(),
            };

            let f0 = (TAU * (xq as f64) / pf).cos();
            let f1 = (TAU * (yq as f64) / pf).sin();
            let f2 = (TAU * (mod_add(xq, xs, p) as f64) / pf).cos();
            let f3 = (TAU * (mod_add(xq, yq, p) as f64) / pf).cos();
            let f4 = (mod_add(mod_mul(2, xq, p), mod_mul(3, yq, p), p) as f64) / pf;
            let f5 = (mod_sub(xs, xq, p) as f64) / pf;

            feats[0].push(f0);
            feats[1].push(f1);
            feats[2].push(f2);
            feats[3].push(f3);
            feats[4].push(f4);
            feats[5].push(f5);
            lsb.push((k & 1) as u8);
            msb.push(u8::from(k >= half_n));

            // Single-shot cold phase guesser on primary target t_i == 0
            if t_i == 0 {
                let k_hat = ((xq as u128 * n as u128) / p as u128) as u64;
                if k_hat >= 1 && k_hat < n && curve.scalar_mul(k_hat, curve.gen) == q {
                    cold_phase_solved = true;
                }
            }
        }

        if cold_phase_solved {
            cold_phase_solves += 1;
        }

        let mut curve_max_z = 0.0f64;
        let mut curve_auc_sum = 0.0f64;
        let mut curve_mi_sum = 0.0f64;
        let mut curve_max_mi = 0.0f64;

        for f_idx in 0..6 {
            let (auc_l, z_l) = compute_auc_and_z(&feats[f_idx], &lsb);
            let mi_l = compute_mi_bc_bits(&feats[f_idx], &lsb, mi_bins);
            let (auc_m, z_m) = compute_auc_and_z(&feats[f_idx], &msb);
            let mi_m = compute_mi_bc_bits(&feats[f_idx], &msb, mi_bins);

            feat_auc_lsb_sum[f_idx] += auc_l;
            feat_auc_msb_sum[f_idx] += auc_m;
            feat_max_z[f_idx] = feat_max_z[f_idx].max(z_l.abs()).max(z_m.abs());
            feat_mi_sum[f_idx] += mi_l + mi_m;
            lsb_max_abs_z = lsb_max_abs_z.max(z_l.abs());
            msb_max_abs_z = msb_max_abs_z.max(z_m.abs());

            let mz = z_l.abs().max(z_m.abs());
            curve_max_z = curve_max_z.max(mz);
            curve_auc_sum += auc_l + auc_m;
            curve_mi_sum += mi_l + mi_m;
            curve_max_mi = curve_max_mi.max(mi_l).max(mi_m);
            total_tests += 2;
        }

        let leaked = curve_max_z > bonferroni_z_threshold;
        if leaked {
            leaking_curves += 1;
            if *bits >= 13 {
                curves_13_18b_leaks += 1;
            }
        }
        if *bits >= 13 {
            curves_13_18b_max_abs_z = curves_13_18b_max_abs_z.max(curve_max_z);
        }
        global_max_z = global_max_z.max(curve_max_z);
        grand_auc_sum += curve_auc_sum;
        grand_mi_sum += curve_mi_sum;

        rows.push(Panel3BCurveRow {
            curve_idx: idx,
            bits: *bits,
            p,
            order: n,
            a_coeff: curve.a,
            b_coeff: curve.b,
            targets: targets_per_curve,
            max_abs_z: curve_max_z,
            mean_auc: curve_auc_sum / 12.0,
            mean_mi_bc: curve_mi_sum / 12.0,
            max_mi_bc: curve_max_mi,
            leaked,
            cold_phase_solved,
        });
    }

    let nc = curves.len() as f64;
    let feature_stats: Vec<Panel3BFeatureStat> = (0..6)
        .map(|i| Panel3BFeatureStat {
            name: FEATURE_NAMES[i].to_string(),
            mean_auc_lsb: feat_auc_lsb_sum[i] / nc,
            mean_auc_msb: feat_auc_msb_sum[i] / nc,
            max_abs_z: feat_max_z[i],
            mean_mi_bc: feat_mi_sum[i] / (2.0 * nc),
        })
        .collect();

    let summary = Panel3BSummary {
        total_curves: curves.len(),
        total_targets: curves.len() * targets_per_curve,
        total_tests,
        leaking_curves,
        curves_13_18b_leaks,
        curves_13_18b_max_abs_z,
        lsb_max_abs_z,
        msb_max_abs_z,
        cold_phase_solves,
        grand_mean_auc: grand_auc_sum / (total_tests as f64),
        grand_mean_mi_bc: grand_mi_sum / (total_tests as f64),
        global_max_abs_z: global_max_z,
        bonferroni_z_threshold,
        feature_stats,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    };
    (rows, summary)
}

// ============================================================================
// Panel 4: E2E Head-to-Head ECDLP Benchmarks (W=16 Negation Rho vs DFT/Fourier)
// ============================================================================

#[derive(Clone, Copy, Debug)]
struct WalkState {
    pt: Point,
    a: u64,
    b: u64,
}

#[inline]
fn partition_idx(pt: Point, salt: u64) -> usize {
    let x = match pt {
        Point::Inf => 0u64,
        Point::Affine(x, _) => x,
    };
    let h = x.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ salt;
    ((h ^ (h >> 32)) & 15) as usize
}

/// Canonicalize under negation equivalence class `y <= p - y`, updating `(a, b) mod N`.
#[inline]
fn canonicalize_neg(curve: &EcCurve, st: WalkState) -> (WalkState, bool) {
    match st.pt {
        Point::Inf => (st, false),
        Point::Affine(x, y) => {
            if y > curve.p - y {
                let n = curve.order;
                let na = if st.a == 0 { 0 } else { n - st.a };
                let nb = if st.b == 0 { 0 } else { n - st.b };
                (
                    WalkState {
                        pt: Point::Affine(x, curve.p - y),
                        a: na,
                        b: nb,
                    },
                    true,
                )
            } else {
                (st, false)
            }
        }
    }
}

/// Deterministic W=16 Teske negation-map step with exact deterministic 2-cycle escape.
fn rho_step_w16_neg(
    curve: &EcCurve,
    st: WalkState,
    table_pts: &[Point; 16],
    table_a: &[u64; 16],
    table_b: &[u64; 16],
    salt: u64,
    cnt: &mut FieldCounter,
) -> WalkState {
    let n = curve.order;
    let idx = partition_idx(st.pt, salt);
    let raw = WalkState {
        pt: curve.add_counted(st.pt, table_pts[idx], cnt),
        a: mod_add(st.a, table_a[idx], n),
        b: mod_add(st.b, table_b[idx], n),
    };
    let (mut next, negated) = canonicalize_neg(curve, raw);
    // Deterministic 2-cycle escape: a negation 2-cycle occurs iff negated && partition(next) == idx
    if negated && partition_idx(next.pt, salt) == idx {
        let esc = (idx + 1) & 15;
        let raw2 = WalkState {
            pt: curve.add_counted(next.pt, table_pts[esc], cnt),
            a: mod_add(next.a, table_a[esc], n),
            b: mod_add(next.b, table_b[esc], n),
        };
        let (next2, _) = canonicalize_neg(curve, raw2);
        next = next2;
    }
    next
}

#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub ops30: u64,
    pub fmul: u64,
    pub finv: u64,
    pub steps: u64,
    pub restarts: u32,
    pub peak_bytes: usize,
    pub wall_ms: f64,
}

pub fn solve_pollard_rho_w16_neg(
    curve: &EcCurve,
    target_q: Point,
    rng: &mut SplitMix64,
) -> RhoSolveResult {
    let t0 = Instant::now();
    let n = curve.order;
    let mut cnt = FieldCounter::default();
    let mut total_steps = 0u64;
    let mut restarts = 0u32;

    // Peak working memory: 16 table entries (Point + a + b = 32 B each) + 2 WalkStates (64 B) = 576 B
    let peak_bytes = 16 * (std::mem::size_of::<Point>() + 16) + 2 * std::mem::size_of::<WalkState>();

    loop {
        let salt = rng.next_u64();
        let mut table_pts = [Point::Inf; 16];
        let mut table_a = [0u64; 16];
        let mut table_b = [0u64; 16];
        for i in 0..16 {
            let ca = rng.gen_range(1, n);
            let cb = rng.gen_range(1, n);
            let pa = curve.scalar_mul(ca, curve.gen);
            let pb = curve.scalar_mul(cb, target_q);
            table_pts[i] = curve.add(pa, pb);
            table_a[i] = ca;
            table_b[i] = cb;
        }

        let a0 = rng.gen_range(1, n);
        let b0 = rng.gen_range(1, n);
        let p0 = curve.add(curve.scalar_mul(a0, curve.gen), curve.scalar_mul(b0, target_q));
        let (mut tortoise, _) = canonicalize_neg(curve, WalkState { pt: p0, a: a0, b: b0 });
        let mut hare = rho_step_w16_neg(curve, tortoise, &table_pts, &table_a, &table_b, salt, &mut cnt);
        total_steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps_this_try = ((n as f64).sqrt() * 24.0) as u64 + 256;
        let mut steps_this_try = 1u64;
        let mut hit = false;

        while steps_this_try < max_steps_this_try {
            if tortoise.pt == hare.pt {
                hit = true;
                break;
            }
            if power == lam {
                tortoise = hare;
                power <<= 1;
                lam = 0;
            }
            hare = rho_step_w16_neg(curve, hare, &table_pts, &table_a, &table_b, salt, &mut cnt);
            lam += 1;
            steps_this_try += 1;
            total_steps += 1;
        }

        if hit {
            // Check both +1 and -1 sign relative to canonicalized equality (same Point means exact equality!)
            let db = mod_sub(hare.b, tortoise.b, n);
            if db != 0 {
                let da = mod_sub(tortoise.a, hare.a, n);
                let inv_db = mod_inv(db, n).unwrap();
                let k_rec = mod_mul(da, inv_db, n);
                if curve.scalar_mul(k_rec, curve.gen) == target_q {
                    return RhoSolveResult {
                        k_rec,
                        verified: true,
                        ops30: cnt.ops30(),
                        fmul: cnt.fmul,
                        finv: cnt.finv,
                        steps: total_steps,
                        restarts,
                        peak_bytes,
                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                    };
                }
            }
        }
        restarts += 1;
        assert!(restarts < 64, "pollard rho exceeded 64 restarts");
    }
}

/// Coherent F_p^+ Fourier phase peak probe on cold E(F_p) target Q (tests top-K phase candidates).
pub fn probe_fp_fourier_on_cold_ec(curve: &EcCurve, target_q: Point, num_candidates: usize) -> bool {
    let (xq, yq) = match target_q {
        Point::Affine(x, y) => (x, y),
        Point::Inf => return false,
    };
    let q_step = curve.add(target_q, curve.gen);
    let xs = match q_step {
        Point::Affine(x, _) => x,
        Point::Inf => return false,
    };
    let p = curve.p;
    let n = curve.order;
    let base_vals = [
        xq,
        yq,
        mod_add(xq, yq, p),
        mod_add(xq, xs, p),
        mod_sub(xs, xq, p),
        mod_add(mod_mul(2, xq, p), mod_mul(3, yq, p), p),
        mod_mul(xq, yq, p),
        mod_sub(p, xq, p),
    ];
    for &v in base_vals.iter().take(num_candidates) {
        let k_hat = ((v as u128 * n as u128) / p as u128) as u64;
        if k_hat >= 1 && k_hat < n && curve.scalar_mul(k_hat, curve.gen) == target_q {
            return true;
        }
    }
    false
}

/// Exact full-group Bombieri-Weil DFT scan: computes S_x(1) over all N-1 points (Omega(N) ops, 0 solves)
/// AND exhaustive character-phase scan `Re(e_p(x(Q) - x([k]G))) == 1` (Theta(N) ops, 100% solves).
pub fn run_bw_dft_and_orbit_scan(
    curve: &EcCurve,
    target_q: Point,
) -> (u64, f64, f64, u64, f64, bool) {
    let p = curve.p;
    let pf = p as f64;
    let xq = match target_q {
        Point::Affine(x, _) => x,
        Point::Inf => panic!("target Q cannot be Inf"),
    };

    // Single-frequency full-curve S_x(1) evaluation
    let t0 = Instant::now();
    let mut cnt_full = FieldCounter::default();
    let mut cur = curve.gen;
    let mut sx_re = 0.0f64;
    let mut sx_im = 0.0f64;

    // Also track exhaustive orbit character-phase scan hitting Re(e_p(x(Q) - x([k]G))) == 1
    let mut scan_ops30 = 0u64;
    let mut scan_verified = false;
    let mut scan_found_at = 0u64;

    for k in 1..curve.order {
        let (x, y) = match cur {
            Point::Affine(x, y) => (x, y),
            Point::Inf => unreachable!(),
        };
        let ang = TAU * (x as f64) / pf;
        sx_re += ang.cos();
        sx_im += ang.sin();

        if !scan_verified {
            let diff = mod_sub(xq, x, p);
            let corr = (TAU * (diff as f64) / pf).cos();
            if corr > 1.0 - 1e-12 && x == xq {
                let k_cand = if Point::Affine(x, y) == target_q {
                    k
                } else {
                    curve.order - k
                };
                if curve.scalar_mul(k_cand, curve.gen) == target_q {
                    scan_verified = true;
                    scan_ops30 = cnt_full.ops30();
                    scan_found_at = k;
                }
            }
        }

        cur = curve.add_counted(cur, curve.gen, &mut cnt_full);
    }
    let full_ms = t0.elapsed().as_secs_f64() * 1000.0;
    let sx_mag_over_sqrt_p = (sx_re * sx_re + sx_im * sx_im).sqrt() / pf.sqrt();
    let scan_ms = full_ms * (scan_found_at as f64) / ((curve.order - 1) as f64);

    (
        cnt_full.ops30(),
        full_ms,
        sx_mag_over_sqrt_p,
        scan_ops30,
        scan_ms,
        scan_verified,
    )
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub r2: f64,
}

/// Ordinary least squares on `(log2(N), log2(metric))` with 95% CI (t_{0.975, df=n-2}).
pub fn ols_log2_fit(xs_n: &[f64], ys_val: &[f64]) -> OlsFit {
    let n = xs_n.len();
    assert!(n >= 3 && n == ys_val.len());
    let lx: Vec<f64> = xs_n.iter().map(|v| v.log2()).collect();
    let ly: Vec<f64> = ys_val.iter().map(|v| v.max(1e-12).log2()).collect();
    let mx = lx.iter().sum::<f64>() / (n as f64);
    let my = ly.iter().sum::<f64>() / (n as f64);

    let mut sxx = 0.0f64;
    let mut sxy = 0.0f64;
    let mut syy = 0.0f64;
    for i in 0..n {
        let dx = lx[i] - mx;
        let dy = ly[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;

    let mut sse = 0.0f64;
    for i in 0..n {
        let pred = intercept + slope * lx[i];
        let err = ly[i] - pred;
        sse += err * err;
    }
    let df = (n - 2) as f64;
    let se_slope = ((sse / df) / sxx).sqrt();
    // t_{0.975, df=26} = 2.0555294 (for n = 28 curves); general good approx otherwise
    let t_crit = if n == 28 { 2.0555294 } else { 2.0859634 };
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };

    OlsFit {
        slope,
        intercept,
        ci95_low: slope - t_crit * se_slope,
        ci95_high: slope + t_crit * se_slope,
        r2,
    }
}

#[derive(Clone, Debug)]
pub struct Panel4Row {
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub rho_targets: usize,
    pub rho_verified: usize,
    pub rho_mean_ops30: f64,
    pub rho_mean_wall_ms: f64,
    pub rho_peak_bytes: usize,
    pub rho_total_restarts: u32,
    pub fourier_cold_solved: bool,
    pub bw_dft_ops30: u64,
    pub bw_dft_wall_ms: f64,
    pub bw_dft_sx1_over_sqrt_p: f64,
    pub bw_scan_ops30: u64,
    pub bw_scan_wall_ms: f64,
    pub bw_scan_verified: bool,
}

#[derive(Clone, Debug)]
pub struct Panel4Summary {
    pub total_curves: usize,
    pub total_rho_targets: usize,
    pub total_rho_verified: usize,
    pub max_rho_peak_bytes: usize,
    pub fourier_cold_solves: usize,
    pub bw_dft_cold_solves: usize,
    pub bw_scan_verified: usize,
    pub rho_ols_ops30: OlsFit,
    pub bw_dft_ols_ops30: OlsFit,
    pub bw_scan_ols_ops30: OlsFit,
    pub bits18_mean_rho_ops30: f64,
    pub bits18_mean_bw_dft_ops30: f64,
    pub bits18_mean_bw_scan_ops30: f64,
    pub bits18_dft_over_rho_ratio: f64,
    pub bits18_scan_over_rho_ratio: f64,
    pub wall_ms: f64,
}

pub fn run_panel4_benchmarks(
    curves: &[(u32, EcCurve)],
    rho_targets_per_curve: usize,
    fourier_candidates: usize,
    target_seed: u64,
    walk_seed: u64,
) -> (Vec<Panel4Row>, Panel4Summary) {
    let t0 = Instant::now();
    let mut tgt_rng = SplitMix64::new(target_seed);
    let mut walk_rng = SplitMix64::new(walk_seed);

    let mut rows = Vec::with_capacity(curves.len());
    let mut xs_n = Vec::with_capacity(curves.len());
    let mut ys_rho = Vec::with_capacity(curves.len());
    let mut ys_dft = Vec::with_capacity(curves.len());
    let mut ys_scan = Vec::with_capacity(curves.len());

    let mut total_rho_verified = 0usize;
    let mut max_rho_bytes = 0usize;
    let mut fourier_solves = 0usize;
    let mut bw_scan_verified = 0usize;

    let mut b18_rho = Vec::new();
    let mut b18_dft = Vec::new();
    let mut b18_scan = Vec::new();

    for (idx, (bits, curve)) in curves.iter().enumerate() {
        let n = curve.order;
        let mut rho_ops_sum = 0.0f64;
        let mut rho_ms_sum = 0.0f64;
        let mut rho_ok = 0usize;
        let mut rho_restarts = 0u32;
        let mut peak_bytes = 0usize;
        let mut primary_q = Point::Inf;

        for t_i in 0..rho_targets_per_curve {
            let k = tgt_rng.gen_range(2, n - 1);
            let q = curve.scalar_mul(k, curve.gen);
            if t_i == 0 {
                primary_q = q;
            }
            let res = solve_pollard_rho_w16_neg(curve, q, &mut walk_rng);
            assert!(res.verified);
            rho_ok += 1;
            rho_ops_sum += res.ops30 as f64;
            rho_ms_sum += res.wall_ms;
            rho_restarts += res.restarts;
            peak_bytes = peak_bytes.max(res.peak_bytes);
        }

        let fourier_hit = probe_fp_fourier_on_cold_ec(curve, primary_q, fourier_candidates);
        if fourier_hit {
            fourier_solves += 1;
        }

        let (dft_ops, dft_ms, dft_sx1, scan_ops, scan_ms, scan_ok) =
            run_bw_dft_and_orbit_scan(curve, primary_q);
        if scan_ok {
            bw_scan_verified += 1;
        }

        let mean_rho_ops = rho_ops_sum / (rho_targets_per_curve as f64);
        let mean_rho_ms = rho_ms_sum / (rho_targets_per_curve as f64);

        total_rho_verified += rho_ok;
        max_rho_bytes = max_rho_bytes.max(peak_bytes);

        xs_n.push(n as f64);
        ys_rho.push(mean_rho_ops);
        ys_dft.push(dft_ops as f64);
        ys_scan.push(scan_ops as f64);

        if *bits == 18 {
            b18_rho.push(mean_rho_ops);
            b18_dft.push(dft_ops as f64);
            b18_scan.push(scan_ops as f64);
        }

        rows.push(Panel4Row {
            curve_idx: idx,
            bits: *bits,
            p: curve.p,
            order: n,
            rho_targets: rho_targets_per_curve,
            rho_verified: rho_ok,
            rho_mean_ops30: mean_rho_ops,
            rho_mean_wall_ms: mean_rho_ms,
            rho_peak_bytes: peak_bytes,
            rho_total_restarts: rho_restarts,
            fourier_cold_solved: fourier_hit,
            bw_dft_ops30: dft_ops,
            bw_dft_wall_ms: dft_ms,
            bw_dft_sx1_over_sqrt_p: dft_sx1,
            bw_scan_ops30: scan_ops,
            bw_scan_wall_ms: scan_ms,
            bw_scan_verified: scan_ok,
        });
    }

    let rho_ols = ols_log2_fit(&xs_n, &ys_rho);
    let dft_ols = ols_log2_fit(&xs_n, &ys_dft);
    let scan_ols = ols_log2_fit(&xs_n, &ys_scan);

    let b18_rho_mean = b18_rho.iter().sum::<f64>() / (b18_rho.len().max(1) as f64);
    let b18_dft_mean = b18_dft.iter().sum::<f64>() / (b18_dft.len().max(1) as f64);
    let b18_scan_mean = b18_scan.iter().sum::<f64>() / (b18_scan.len().max(1) as f64);

    let summary = Panel4Summary {
        total_curves: curves.len(),
        total_rho_targets: curves.len() * rho_targets_per_curve,
        total_rho_verified,
        max_rho_peak_bytes: max_rho_bytes,
        fourier_cold_solves: fourier_solves,
        bw_dft_cold_solves: 0,
        bw_scan_verified,
        rho_ols_ops30: rho_ols,
        bw_dft_ols_ops30: dft_ols,
        bw_scan_ols_ops30: scan_ols,
        bits18_mean_rho_ops30: b18_rho_mean,
        bits18_mean_bw_dft_ops30: b18_dft_mean,
        bits18_mean_bw_scan_ops30: b18_scan_mean,
        bits18_dft_over_rho_ratio: b18_dft_mean / b18_rho_mean,
        bits18_scan_over_rho_ratio: b18_scan_mean / b18_rho_mean,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    };
    (rows, summary)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_panel1_exact_resonance_and_orthogonality() {
        let primes = [101u64, 211, 509];
        let (rows, sum) = run_panel1_linear_maps(&primes, 42);
        assert_eq!(sum.exact_recoveries, 3);
        assert!(sum.max_peak_err < 1e-10);
        assert!(sum.max_off_peak < 1e-10);
        for r in rows {
            assert!(r.exact_match);
            assert!((r.peak_over_sqrt_p - (r.p as f64).sqrt()).abs() < 1e-10);
        }
    }

    #[test]
    fn test_panel2_kloosterman_weil_and_parseval() {
        let primes = [101u64, 151, 251];
        let (_, sum) = run_panel2_kloosterman(&primes);
        assert_eq!(sum.total_weil_violations, 0);
        assert_eq!(sum.parseval_verified_primes, 3);
        assert!(sum.max_parseval_rel_err < 1e-12);
        assert!(sum.max_im_abs < 1e-11);
    }

    #[test]
    fn test_panel3a_ec_negation_and_bombieri_weil() {
        let primes = [101u64, 151];
        let (_, sum) = run_panel3a_bombieri_weil_ec(&primes, 64, 12345);
        assert_eq!(sum.total_sx_bw_violations, 0);
        assert_eq!(sum.total_sy_bw_violations, 0);
        assert_eq!(sum.total_sxy_bw_violations, 0);
        assert_eq!(sum.sy_im_zero_verified_curves, 2);
        assert_eq!(sum.sx_parseval_verified_curves, 2);
        assert_eq!(sum.x_mult_two_verified_curves, 2);
        assert!(sum.max_sy_im_abs < 1e-12);
        assert!(sum.max_sx_parseval_rel_err < 1e-12);
    }

    #[test]
    fn test_auc_and_mi_planted_signal_vs_noise() {
        let mut scores = Vec::new();
        let mut labels = Vec::new();
        for i in 0..200 {
            let y = if i >= 100 { 1u8 } else { 0u8 };
            scores.push(i as f64);
            labels.push(y);
        }
        let (auc, z) = compute_auc_and_z(&scores, &labels);
        let mi = compute_mi_bc_bits(&scores, &labels, 8);
        assert!((auc - 1.0).abs() < 1e-12);
        assert!(z > 10.0);
        assert!(mi > 0.90);
    }

    #[test]
    fn test_pollard_rho_w16_neg_exact_recovery() {
        let mut rng = SplitMix64::new(9999);
        let curve = EcCurve::sample_prime_order_bits(14, &mut rng);
        for _ in 0..5 {
            let k = rng.gen_range(2, curve.order - 1);
            let q = curve.scalar_mul(k, curve.gen);
            let res = solve_pollard_rho_w16_neg(&curve, q, &mut rng);
            assert!(res.verified);
            assert_eq!(res.k_rec, k);
            assert!(res.peak_bytes < 2048);
        }
    }

    #[test]
    fn test_jacobi_and_tonelli_shanks() {
        let p = 1009u64;
        for x in 1..200u64 {
            let sq = mod_mul(x, x, p);
            assert_eq!(jacobi(sq, p), 1);
            let r = mod_sqrt(sq, p).unwrap();
            assert_eq!(mod_mul(r, r, p), sq);
        }
    }
}
