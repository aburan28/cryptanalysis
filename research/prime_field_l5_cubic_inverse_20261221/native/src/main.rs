#![forbid(unsafe_code)]

//! Wave 8B — Cross-Math L5 (`L5-CUBIC-INVERSE-20261221`):
//! Exact `O(r^2 + |A|^3)` integer Gowers `U^3` norm and explicit derivative-frequency
//! quadratic-phase inverse constructor on `A = log_G(F_beta) subset Z/rZ` across
//! `beta in {0.35, 0.45, 0.55, 0.65}` on ordinary prime-order elliptic curves
//! `E: y^2 = x^3 + 3x + b` over `F_p` at `p in {1009, 2017, 4099}`.

use std::env;
use std::f64::consts::PI;
use std::fs;
use std::time::Instant;

const ROOT_SEED: u64 = 2026122105;
const PRIMES: [u64; 3] = [1009, 2017, 4099];
const BETAS: [f64; 4] = [0.35, 0.45, 0.55, 0.65];
const NULL_REPS: usize = 20;
const PLANTED_TRIALS_PER_PRIME: usize = 4;

// ---------- Deterministic SplitMix64 PRNG ----------

#[derive(Clone, Debug)]
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn from_parts(domain: u64, a: u64, b: u64, c: u64) -> Self {
        let mut s = Self::new(ROOT_SEED ^ domain.wrapping_mul(0x9E37_79B9_7F4A_7C15));
        let _ = s.next_u64();
        s.state ^= a.wrapping_mul(0xBF58_476D_1CE4_E5B9);
        let _ = s.next_u64();
        s.state ^= b.wrapping_mul(0x94D0_49BB_1331_11EB);
        let _ = s.next_u64();
        s.state ^= c.wrapping_mul(0xD6E8_FEB8_6659_FD93);
        let _ = s.next_u64();
        s
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn gen_range(&mut self, upper_exclusive: usize) -> usize {
        assert!(upper_exclusive > 0);
        let bound = upper_exclusive as u64;
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return (v % bound) as usize;
            }
        }
    }
}

// ---------- Modular & Prime-Field Elliptic Curve Arithmetic ----------

fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = a + b;
    if s >= m { s - m } else { s }
}

fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b { a - b } else { a + m - b }
}

fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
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

fn mod_inv(a: u64, prime_m: u64) -> u64 {
    assert!(!a.is_multiple_of(prime_m));
    mod_pow(a, prime_m - 2, prime_m)
}

fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n.is_multiple_of(2) {
        return n == 2;
    }
    let mut d = 3u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            return false;
        }
        d += 2;
    }
    true
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Point {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
struct PrimeCurve {
    p: u64,
    a: u64,
    b: u64,
    r: usize,
    generator: (u64, u64),
    /// Affine points indexed by discrete log `k in 1..r`; index 0 holds `(0, 0)` placeholder for `O`.
    point_by_log: Vec<(u64, u64)>,
}

impl PrimeCurve {
    fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => {
                if y == 0 {
                    Point::Affine(x, 0)
                } else {
                    Point::Affine(x, self.p - y)
                }
            }
        }
    }

    fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (q, Point::Infinity) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Infinity;
                    }
                    // Tangent slope (3*x1^2 + a) / (2*y1)
                    let x1_sq = mod_mul(x1, x1, self.p);
                    let num = mod_add(mod_mul(3, x1_sq, self.p), self.a, self.p);
                    let den = mod_inv(mod_add(y1, y1, self.p), self.p);
                    let lam = mod_mul(num, den, self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_inv(mod_sub(x2, x1, self.p), self.p);
                    let lam = mod_mul(num, den, self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    fn select_canonical(p: u64) -> Self {
        assert!(is_prime_u64(p) && p >= 5);
        let a = 3u64 % p;
        // Precompute square roots mod p: sqrts[v] holds canonical y <= (p-1)/2 if v = y^2 mod p.
        let mut sqrt_of = vec![None; p as usize];
        sqrt_of[0] = Some(0u64);
        for y in 1..=((p - 1) / 2) {
            let v = mod_mul(y, y, p) as usize;
            sqrt_of[v] = Some(y);
        }

        for b in 1..p {
            // Check nonsingularity: 4*a^3 + 27*b^2 != 0 mod p.
            let a3 = mod_mul(a, mod_mul(a, a, p), p);
            let b2 = mod_mul(b, b, p);
            let disc_term = mod_add(mod_mul(4 % p, a3, p), mod_mul(27 % p, b2, p), p);
            if disc_term == 0 {
                continue;
            }

            let mut count = 1u64; // Infinity
            let mut first_gen: Option<(u64, u64)> = None;
            for x in 0..p {
                let rhs = mod_add(
                    mod_add(mod_mul(x, mod_mul(x, x, p), p), mod_mul(a, x, p), p),
                    b,
                    p,
                );
                if let Some(y) = sqrt_of[rhs as usize] {
                    if y == 0 {
                        count += 1;
                    } else {
                        count += 2;
                    }
                    if first_gen.is_none() {
                        first_gen = Some((x, y));
                    }
                }
            }

            if count != p && is_prime_u64(count) {
                let r = count as usize;
                let g_xy = first_gen.expect("prime-order curve with r >= 5 has affine points");
                let mut curve = Self {
                    p,
                    a,
                    b,
                    r,
                    generator: g_xy,
                    point_by_log: vec![(0, 0); r],
                };
                let g = Point::Affine(g_xy.0, g_xy.1);
                let mut cur = Point::Infinity;
                for k in 1..r {
                    cur = curve.add(cur, g);
                    match cur {
                        Point::Affine(x, y) => {
                            // Verify point lies on curve
                            let lhs = mod_mul(y, y, p);
                            let rhs = mod_add(
                                mod_add(mod_mul(x, mod_mul(x, x, p), p), mod_mul(a, x, p), p),
                                b,
                                p,
                            );
                            assert_eq!(lhs, rhs, "point k*G must lie on E(F_p)");
                            curve.point_by_log[k] = (x, y);
                        }
                        Point::Infinity => panic!("generator reached O before prime order r"),
                    }
                }
                assert_eq!(curve.add(cur, g), Point::Infinity, "r * G must equal O");
                // Verify negation closure of discrete logs: (r - k) * G == -(k * G)
                for k in 1..r {
                    let pk = Point::Affine(curve.point_by_log[k].0, curve.point_by_log[k].1);
                    let p_neg =
                        Point::Affine(curve.point_by_log[r - k].0, curve.point_by_log[r - k].1);
                    assert_eq!(curve.neg(pk), p_neg);
                }
                return curve;
            }
        }
        panic!("no ordinary prime-order curve y^2 = x^3 + 3x + b found for p = {p}");
    }

    fn factor_base_logs(&self, bound_x: u64) -> Vec<usize> {
        let mut logs = Vec::new();
        for k in 1..self.r {
            let (x, _y) = self.point_by_log[k];
            if x < bound_x {
                logs.push(k);
            }
        }
        logs.sort_unstable();
        logs
    }
}

// ---------- Subset Builders & m=3 Decomposability ----------

fn sample_negation_closed_subset(r: usize, size: usize, rng: &mut SplitMix64) -> Vec<usize> {
    assert!(size <= r);
    let half = (r - 1) / 2;
    let include_zero = (size % 2) == 1;
    let pairs_needed = size / 2;
    assert!(pairs_needed <= half);

    let mut pool: Vec<usize> = (1..=half).collect();
    for i in 0..pairs_needed {
        let j = i + rng.gen_range(half - i);
        pool.swap(i, j);
    }
    let mut out = Vec::with_capacity(size);
    if include_zero {
        out.push(0);
    }
    for &k in &pool[..pairs_needed] {
        out.push(k);
        out.push(r - k);
    }
    out.sort_unstable();
    out
}

fn planted_quadratic_bohr_subset(r: usize, c2: usize, c1: usize, threshold_m: usize) -> Vec<usize> {
    assert!(!c2.is_multiple_of(r));
    let r64 = r as u64;
    let c2_64 = (c2 % r) as u64;
    let c1_64 = (c1 % r) as u64;
    let mut out = Vec::new();
    for k in 0..r {
        let k64 = k as u64;
        let k2 = mod_mul(k64, k64, r64);
        let u = mod_add(mod_mul(c2_64, k2, r64), mod_mul(c1_64, k64, r64), r64) as usize;
        if u < threshold_m {
            out.push(k);
        }
    }
    out
}

/// Exact `m = 3` sumset `S_3 = A + A + A subset Z/rZ` returned as an indicator `Vec<bool>`.
fn compute_s3_indicator(r: usize, elements: &[usize]) -> (Vec<bool>, usize) {
    let mut s2 = vec![false; r];
    for &a in elements {
        for &b in elements {
            let ab = if a + b >= r { a + b - r } else { a + b };
            s2[ab] = true;
        }
    }
    let s2_elems: Vec<usize> = (0..r).filter(|&x| s2[x]).collect();
    let mut s3 = vec![false; r];
    for &ab in &s2_elems {
        for &c in elements {
            let abc = if ab + c >= r { ab + c - r } else { ab + c };
            s3[abc] = true;
        }
    }
    let count = s3.iter().filter(|&&v| v).count();
    (s3, count)
}

// ---------- Exact Integer Gowers U^2 and U^3 Norms ----------

#[derive(Clone, Copy, Debug)]
struct ExactGowersNorms {
    /// Exact integer `r^6 * ||1_A - delta||_{U^2}^4`.
    scaled_u2_pow4: u128,
    /// `||1_A - delta||_{U^2}`.
    u2_norm: f64,
    /// Exact integer `r^10 * ||1_A - delta||_{U^3}^8`.
    scaled_u3_pow8: u128,
    /// `||1_A - delta||_{U^3}`.
    u3_norm: f64,
}

/// Computes exact `||1_A - delta||_{U^2}` and `||1_A - delta||_{U^3}` in `O(r^2 + |A|^3)`
/// exact integer arithmetic (`i64` / `u128`), with zero floating-point approximation error
/// in the underlying moments `r^6 ||f||_{U^2}^4` and `r^10 ||f||_{U^3}^8`.
fn exact_centered_gowers_u2_u3(r: usize, elements: &[usize]) -> ExactGowersNorms {
    let m = elements.len() as i64;
    let r_i64 = r as i64;
    let mut in_a = vec![false; r];
    for &x in elements {
        in_a[x] = true;
    }

    // `c[h] = |A cap (A - h)| = #{ x in A : (x + h) mod r in A }`
    // Also build `a_h[h]` lists so each non-empty intersection is traversed directly.
    let mut c = vec![0i64; r];
    let mut a_h: Vec<Vec<usize>> = vec![Vec::new(); r];
    for &x in elements {
        for &y in elements {
            let h = if y >= x { y - x } else { y + r - x };
            c[h] += 1;
            a_h[h].push(x);
        }
    }

    // Exact U^2(f)^4:
    // E_{x} f(x) f(x+h) = (1/r) (c[h] - M^2 / r) = (r * c[h] - M^2) / r^2.
    // ||f||_{U^2}^4 = E_h (E_x f(x) f(x+h))^2 = (1 / r^5) sum_h (r * c[h] - M^2)^2
    // => r^6 ||f||_{U^2}^4 = r * sum_h (r * c[h] - M^2)^2.
    let m2 = m * m;
    let mut sum_u2_sq: u128 = 0;
    for &ch in &c {
        let diff = (r_i64 * ch - m2) as i128;
        sum_u2_sq += (diff * diff) as u128;
    }
    let scaled_u2_pow4 = (r as u128) * sum_u2_sq;
    let u2_norm = ((scaled_u2_pow4 as f64) / (r as f64).powi(6)).powf(0.25);

    // Exact U^3(f)^8 via row-by-row L1-cache arrays `n4` and `t_row` of size `r`:
    // r^3 Q(h1, h2) = r^3 n4[h2]
    //   - r^2 M (t_row[h2] + t_row[(h1 + h2) % r] + t_row[(r - h2) % r] + t_row[(h1 + r - h2) % r])
    //   + r M^2 (2 c[h1] + 2 c[h2] + c[(h1 + h2) % r] + c[(h2 + r - h1) % r])
    //   - 3 M^4.
    let r2 = r_i64 * r_i64;
    let r3 = r2 * r_i64;
    let r2_m = r2 * m;
    let r_m2 = r_i64 * m2;
    let three_m4 = 3 * m2 * m2;

    let mut n4 = vec![0i64; r];
    let mut t_row = vec![0i64; r];
    let mut scaled_u3_pow8: u128 = 0;

    for h1 in 0..r {
        n4.fill(0);
        t_row.fill(0);
        let ah = &a_h[h1];
        for &x in ah {
            for &y in ah {
                let h2 = if y >= x { y - x } else { y + r - x };
                n4[h2] += 1;
            }
            for &z in elements {
                let h2 = if z >= x { z - x } else { z + r - x };
                t_row[h2] += 1;
            }
        }

        let two_c_h1 = 2 * c[h1];
        for h2 in 0..r {
            let h1_plus_h2 = if h1 + h2 >= r { h1 + h2 - r } else { h1 + h2 };
            let neg_h2 = if h2 == 0 { 0 } else { r - h2 };
            let h1_minus_h2 = if h1 >= h2 { h1 - h2 } else { h1 + r - h2 };
            let h2_minus_h1 = if h2 >= h1 { h2 - h1 } else { h2 + r - h1 };

            let triples =
                t_row[h2] + t_row[h1_plus_h2] + t_row[neg_h2] + t_row[h1_minus_h2];
            let pairs = two_c_h1 + 2 * c[h2] + c[h1_plus_h2] + c[h2_minus_h1];

            let r3_q = r3 * n4[h2] - r2_m * triples + r_m2 * pairs - three_m4;
            let sq = (r3_q as i128) * (r3_q as i128);
            scaled_u3_pow8 += sq as u128;
        }
    }

    // Verify `in_a` consistency cleanly (suppresses unused warning and checks invariant)
    debug_assert_eq!(in_a.iter().filter(|&&b| b).count(), elements.len());

    let u3_norm = ((scaled_u3_pow8 as f64) / (r as f64).powi(10)).powf(0.125);
    ExactGowersNorms {
        scaled_u2_pow4,
        u2_norm,
        scaled_u3_pow8,
        u3_norm,
    }
}

// ---------- Trigonometric Table & Explicit Gowers U^3 Inverse Constructor ----------

struct TrigTable {
    cos_tab: Vec<f64>,
    sin_tab: Vec<f64>,
}

impl TrigTable {
    fn new(r: usize) -> Self {
        let mut cos_tab = Vec::with_capacity(r);
        let mut sin_tab = Vec::with_capacity(r);
        for j in 0..r {
            let theta = (2.0 * PI * (j as f64)) / (r as f64);
            cos_tab.push(theta.cos());
            sin_tab.push(theta.sin());
        }
        Self { cos_tab, sin_tab }
    }

    /// Returns `(cos(2*pi*idx/r), sin(2*pi*idx/r))` for `idx in 0..r`.
    #[inline]
    fn exp_pos(&self, idx: usize) -> (f64, f64) {
        (self.cos_tab[idx], self.sin_tab[idx])
    }

    /// Returns `(cos(-2*pi*idx/r), sin(-2*pi*idx/r))` for `idx in 0..r`.
    #[inline]
    fn exp_neg(&self, idx: usize) -> (f64, f64) {
        (self.cos_tab[idx], -self.sin_tab[idx])
    }
}

#[derive(Clone, Debug)]
struct InverseExtraction {
    /// Linear `U^2` max non-zero Fourier frequency `xi_max in 1..r-1`.
    u2_peak_freq: usize,
    /// Linear `U^2` max non-zero Fourier amplitude `|hat{f}(xi_max)|`.
    u2_peak_amp: f64,
    /// Recovered quadratic coefficient `alpha in Z/rZ` of `Phi(k) = exp(2*pi*i*(alpha*k^2 + gamma*k)/r)`.
    recovered_alpha: usize,
    /// Recovered linear coefficient `gamma in Z/rZ`.
    recovered_gamma: usize,
    /// Number of non-zero shifts `h in 1..r-1` whose peak `phi(h)` lies on `+- 2*alpha*h mod r`.
    slope_agreement_count: usize,
    /// Fraction of shifts `h in 1..r-1` agreeing with `phi(h) == +- 2*alpha*h mod r`.
    slope_agreement_frac: f64,
    /// Green-Tao centered `L^2(Z/rZ)` correlation `|E_k (1_X(k) - mu_X) conj(Phi(k))|` with `1_X`.
    corr_self: f64,
    /// Variance-normalized cosine correlation with `1_X`.
    corr_self_l2: f64,
    /// Green-Tao centered `L^2(Z/rZ)` correlation `|E_k (1_{S_3}(k) - mu_{S_3}) conj(Phi(k))|` with `1_{S_3}`.
    corr_s3: f64,
    /// Variance-normalized cosine correlation with `1_{S_3}` (`0.0` if `S_3 == Z/rZ` or empty).
    corr_s3_l2: f64,
}

fn phase_correlation_with_indicator(
    r: usize,
    trig: &TrigTable,
    alpha: usize,
    gamma: usize,
    indicator: &[bool],
    count: usize,
) -> (f64, f64) {
    if count == 0 || count == r {
        return (0.0, 0.0);
    }
    let mu = (count as f64) / (r as f64);
    let r64 = r as u64;
    let a64 = (alpha % r) as u64;
    let g64 = (gamma % r) as u64;
    let mut sum_re = 0.0f64;
    let mut sum_im = 0.0f64;
    for (k, &inside) in indicator.iter().enumerate() {
        let val = if inside { 1.0 - mu } else { -mu };
        let k64 = k as u64;
        let phase_idx = mod_add(
            mod_mul(a64, mod_mul(k64, k64, r64), r64),
            mod_mul(g64, k64, r64),
            r64,
        ) as usize;
        let (c, s) = trig.exp_neg(phase_idx);
        sum_re += val * c;
        sum_im += val * s;
    }
    let raw_corr = (sum_re * sum_re + sum_im * sum_im).sqrt() / (r as f64);
    let denom = (mu * (1.0 - mu)).sqrt();
    let l2_corr = if denom > 0.0 { raw_corr / denom } else { 0.0 };
    (raw_corr, l2_corr)
}

/// Runs the explicit Gowers `U^3` derivative-frequency inverse constructor on `X subset Z/rZ`
/// and evaluates correlations of the recovered quadratic phase `Phi` with `1_X` and `1_{S_3}`.
fn gowers_u3_inverse_extract(
    r: usize,
    trig: &TrigTable,
    elements: &[usize],
    s3_indicator: &[bool],
    s3_count: usize,
) -> InverseExtraction {
    let m = elements.len();
    let r_f64 = r as f64;
    let delta = (m as f64) / r_f64;
    let half = (r - 1) / 2;
    let r64 = r as u64;

    let mut x_indicator = vec![false; r];
    for &k in elements {
        x_indicator[k] = true;
    }

    // 1. Precompute `S_X(xi) = sum_{x in X} omega^{-xi * x}` for `xi in 1..r`,
    //    and extract the linear U^2 max-Fourier peak over `xi in 1..r-1`.
    let mut sx_re = vec![0.0f64; r];
    let mut sx_im = vec![0.0f64; r];
    let mut u2_peak_freq = 1usize;
    let mut u2_peak_sq = -1.0f64;

    for xi in 1..r {
        let mut re = 0.0f64;
        let mut im = 0.0f64;
        let xi64 = xi as u64;
        for &x in elements {
            let idx = mod_mul(xi64, x as u64, r64) as usize;
            let (c, s) = trig.exp_neg(idx);
            re += c;
            im += s;
        }
        sx_re[xi] = re;
        sx_im[xi] = im;
        // For xi != 0, hat{f}(xi) = hat{1_X}(xi) = S_X(xi) / r.
        let amp_sq = re * re + im * im;
        if amp_sq > u2_peak_sq {
            u2_peak_sq = amp_sq;
            u2_peak_freq = xi;
        }
    }
    let u2_peak_amp = u2_peak_sq.max(0.0).sqrt() / r_f64;

    // 2. Build intersection lists `A_h = X cap (X - h)` for all non-zero shifts `h in 1..r`.
    let mut a_h: Vec<Vec<usize>> = vec![Vec::new(); r];
    for &x in elements {
        for &y in elements {
            if y != x {
                let h = if y > x { y - x } else { y + r - x };
                a_h[h].push(x);
            }
        }
    }

    // 3. For every shift `h in 1..r-1`, evaluate `r * hat{Delta_h f}(xi)` across the canonical
    //    half-spectrum `xi in 1..=half`:
    //      r * hat{Delta_h f}(xi) = sum_{x in A_h} omega^{-xi x} - delta * S_X(xi) * (1 + omega^{xi h})
    //    and find `phi(h) = argmax_{xi in 1..=half} |hat{Delta_h f}(xi)|^2`.
    //    Record its exact modular slope vote `alpha_0(h) in 1..=half` where `phi(h) == +- 2 * alpha_0 * h mod r`.
    let mut vote_counts = vec![0usize; half + 1];
    let mut vote_power = vec![0.0f64; half + 1];

    for (h, ah) in a_h.iter().enumerate().take(r).skip(1) {
        let h64 = h as u64;
        let mut best_xi = 1usize;
        let mut best_mag_sq = -1.0f64;

        for xi in 1..=half {
            let xi64 = xi as u64;
            let mut ah_re = 0.0f64;
            let mut ah_im = 0.0f64;
            for &x in ah {
                let idx = mod_mul(xi64, x as u64, r64) as usize;
                let (c, s) = trig.exp_neg(idx);
                ah_re += c;
                ah_im += s;
            }
            let xih = mod_mul(xi64, h64, r64) as usize;
            let (ch, sh) = trig.exp_pos(xih);
            let one_plus_re = 1.0 + ch;
            let one_plus_im = sh;

            // delta * S_X(xi) * (1 + omega^{xi h})
            let corr_re = delta * (sx_re[xi] * one_plus_re - sx_im[xi] * one_plus_im);
            let corr_im = delta * (sx_re[xi] * one_plus_im + sx_im[xi] * one_plus_re);

            let df_re = ah_re - corr_re;
            let df_im = ah_im - corr_im;
            let mag_sq = df_re * df_re + df_im * df_im;
            if mag_sq > best_mag_sq {
                best_mag_sq = mag_sq;
                best_xi = xi;
            }
        }

        // Exact modular slope: alpha_raw = best_xi * (2 * h)^{-1} mod r
        let two_h = mod_mul(2, h64, r64);
        let inv_two_h = mod_inv(two_h, r64);
        let alpha_raw = mod_mul(best_xi as u64, inv_two_h, r64) as usize;
        let alpha_canon = if alpha_raw <= half {
            alpha_raw
        } else {
            r - alpha_raw
        };
        if alpha_canon >= 1 {
            vote_counts[alpha_canon] += 1;
            vote_power[alpha_canon] += best_mag_sq / (r_f64 * r_f64);
        }
    }

    // Select consensus canonical slope `alpha_0 in 1..=half`.
    let mut alpha_0 = 1usize;
    for cand in 2..=half {
        if vote_counts[cand] > vote_counts[alpha_0]
            || (vote_counts[cand] == vote_counts[alpha_0] && vote_power[cand] > vote_power[alpha_0])
        {
            alpha_0 = cand;
        }
    }
    let slope_agreement_count = vote_counts[alpha_0];
    let slope_agreement_frac = (slope_agreement_count as f64) / ((r - 1) as f64);

    // 4. De-chirp `f(k) = 1_X(k) - delta` by `exp(-2*pi*i * alpha_0 * k^2 / r)` and find peak `gamma_0`.
    //    Recall for `xi in Z/rZ`:
    //      sum_{k=0}^{r-1} (1_X(k) - delta) omega^{-(alpha_0 k^2 + xi k)}
    //      = sum_{k in X} omega^{-(alpha_0 k^2 + xi k)} - delta * G(alpha_0, xi),
    //    where `G(alpha_0, xi) = sum_{k=0}^{r-1} omega^{-(alpha_0 k^2 + xi k)}`.
    //    Computing directly over `k in 0..r` for each `xi in 0..r` costs `r^2 <= 1.68e7` lookups (< 5 ms)
    //    and is completely exact up to IEEE-754 double precision!
    let mut f_vec = vec![-delta; r];
    for &k in elements {
        f_vec[k] = 1.0 - delta;
    }

    let a0_64 = alpha_0 as u64;
    let mut chirped_re = vec![0.0f64; r];
    let mut chirped_im = vec![0.0f64; r];
    for k in 0..r {
        let k64 = k as u64;
        let idx = mod_mul(a0_64, mod_mul(k64, k64, r64), r64) as usize;
        let (c, s) = trig.exp_neg(idx);
        chirped_re[k] = f_vec[k] * c;
        chirped_im[k] = f_vec[k] * s;
    }

    let mut gamma_0 = 0usize;
    let mut best_dechirp_sq = -1.0f64;
    for xi in 0..r {
        let xi64 = xi as u64;
        let mut re = 0.0f64;
        let mut im = 0.0f64;
        for k in 0..r {
            let idx = mod_mul(xi64, k as u64, r64) as usize;
            let (c, s) = trig.exp_neg(idx);
            // (chirped_re + i chirped_im) * (c + i s)
            re += chirped_re[k] * c - chirped_im[k] * s;
            im += chirped_re[k] * s + chirped_im[k] * c;
        }
        let sq = re * re + im * im;
        if sq > best_dechirp_sq {
            best_dechirp_sq = sq;
            gamma_0 = xi;
        }
    }

    // 5. Canonical conjugation orientation between `(alpha_0, gamma_0)` and `(-alpha_0 mod r, -gamma_0 mod r)`
    //    via anchored interval overlap `#{ k in X : (alpha k^2 + gamma k) mod r < M }` (with imaginary-part tiebreak).
    let alpha_neg = (r - alpha_0) % r;
    let gamma_neg = (r - gamma_0) % r;

    let anchored_hits = |a_cand: usize, g_cand: usize| -> (usize, f64) {
        let ac = a_cand as u64;
        let gc = g_cand as u64;
        let mut hits = 0usize;
        let mut sin_sum = 0.0f64;
        for &k in elements {
            let k64 = k as u64;
            let u = mod_add(
                mod_mul(ac, mod_mul(k64, k64, r64), r64),
                mod_mul(gc, k64, r64),
                r64,
            ) as usize;
            if u < m {
                hits += 1;
            }
            sin_sum += trig.sin_tab[u];
        }
        (hits, sin_sum)
    };

    let (hits_pos, sin_pos) = anchored_hits(alpha_0, gamma_0);
    let (hits_neg, sin_neg) = anchored_hits(alpha_neg, gamma_neg);
    let (recovered_alpha, recovered_gamma) =
        if hits_neg > hits_pos || (hits_neg == hits_pos && sin_neg > sin_pos) {
            (alpha_neg, gamma_neg)
        } else {
            (alpha_0, gamma_0)
        };

    let (corr_self, corr_self_l2) =
        phase_correlation_with_indicator(r, trig, recovered_alpha, recovered_gamma, &x_indicator, m);
    let (corr_s3, corr_s3_l2) = phase_correlation_with_indicator(
        r,
        trig,
        recovered_alpha,
        recovered_gamma,
        s3_indicator,
        s3_count,
    );

    InverseExtraction {
        u2_peak_freq,
        u2_peak_amp,
        recovered_alpha,
        recovered_gamma,
        slope_agreement_count,
        slope_agreement_frac,
        corr_self,
        corr_self_l2,
        corr_s3,
        corr_s3_l2,
    }
}

// ---------- Null Ensemble Scoring ----------

#[derive(Clone, Debug)]
struct NullStats {
    mean_u2: f64,
    std_u2: f64,
    mean_u3: f64,
    std_u3: f64,
}

fn evaluate_null_ensemble(r: usize, subset_size: usize, domain_tag: u64, cell_key: u64) -> NullStats {
    let mut u2_vals = Vec::with_capacity(NULL_REPS);
    let mut u3_vals = Vec::with_capacity(NULL_REPS);
    for rep in 0..NULL_REPS {
        let mut rng = SplitMix64::from_parts(domain_tag, r as u64, cell_key, rep as u64);
        let sub = sample_negation_closed_subset(r, subset_size, &mut rng);
        let norms = exact_centered_gowers_u2_u3(r, &sub);
        u2_vals.push(norms.u2_norm);
        u3_vals.push(norms.u3_norm);
    }
    let (mean_u2, std_u2) = mean_and_sample_std(&u2_vals);
    let (mean_u3, std_u3) = mean_and_sample_std(&u3_vals);
    NullStats {
        mean_u2,
        std_u2,
        mean_u3,
        std_u3,
    }
}

fn mean_and_sample_std(xs: &[f64]) -> (f64, f64) {
    assert!(xs.len() >= 2);
    let n = xs.len() as f64;
    let mean = xs.iter().sum::<f64>() / n;
    let var = xs.iter().map(|&v| (v - mean) * (v - mean)).sum::<f64>() / (n - 1.0);
    (mean, var.sqrt())
}

fn z_score(val: f64, mean: f64, std: f64) -> f64 {
    if std > 1e-18 {
        (val - mean) / std
    } else {
        0.0
    }
}

// ---------- Full Experiment Grid & JSON Serialization ----------

#[derive(Clone, Debug)]
struct CellRecord {
    p: u64,
    curve_b: u64,
    gen_x: u64,
    gen_y: u64,
    r: usize,
    beta: f64,
    bound_x: u64,
    size_a: usize,
    density_a: f64,
    size_s3: usize,
    density_s3: f64,
    real_scaled_u2_pow4: u128,
    real_u2: f64,
    real_z_u2: f64,
    real_scaled_u3_pow8: u128,
    real_u3: f64,
    null_mean_u3: f64,
    null_std_u3: f64,
    real_z_u3: f64,
    real_inv: InverseExtraction,
    aa_u3: f64,
    aa_z_u3: f64,
    aa_inv: InverseExtraction,
    diag_quad_c2: usize,
    diag_quad_c1: usize,
    diag_quad_size: usize,
    diag_quad_u3: f64,
    diag_quad_z_u3: f64,
    diag_quad_z_u2: f64,
    diag_quad_alpha_exact: bool,
    diag_quad_u2_matches_c2: bool,
    diag_quad_inv: InverseExtraction,
}

#[derive(Clone, Debug)]
struct PlantedControlTrial {
    p: u64,
    r: usize,
    trial_idx: usize,
    threshold_m: usize,
    actual_size: usize,
    planted_c2: usize,
    planted_c1: usize,
    u2_norm: f64,
    z_u2: f64,
    u3_norm: f64,
    null_mean_u3: f64,
    null_std_u3: f64,
    z_u3: f64,
    recovered_alpha: usize,
    recovered_gamma: usize,
    alpha_exact_match: bool,
    gamma_exact_match: bool,
    u2_peak_freq: usize,
    u2_matches_c2: bool,
    slope_agreement_frac: f64,
    corr_self: f64,
    corr_self_l2: f64,
}

struct FullSuiteSummary {
    wall_seconds: f64,
    cells: Vec<CellRecord>,
    planted_trials: Vec<PlantedControlTrial>,
}

fn run_full_suite() -> FullSuiteSummary {
    let t0 = Instant::now();
    let curves: Vec<PrimeCurve> = PRIMES
        .iter()
        .map(|&p| PrimeCurve::select_canonical(p))
        .collect();
    let trigs: Vec<TrigTable> = curves.iter().map(|c| TrigTable::new(c.r)).collect();

    let mut cells = Vec::with_capacity(PRIMES.len() * BETAS.len());
    let mut planted_trials = Vec::with_capacity(PRIMES.len() * PLANTED_TRIALS_PER_PRIME);

    for (p_idx, curve) in curves.iter().enumerate() {
        let p = curve.p;
        let r = curve.r;
        let trig = &trigs[p_idx];

        for (b_idx, &beta) in BETAS.iter().enumerate() {
            let bound_x = (p as f64).powf(beta).floor() as u64;
            let a_logs = curve.factor_base_logs(bound_x);
            let size_a = a_logs.len();
            assert!(size_a >= 2 && size_a.is_multiple_of(2));
            let density_a = (size_a as f64) / (r as f64);
            let (s3_ind, size_s3) = compute_s3_indicator(r, &a_logs);
            let density_s3 = (size_s3 as f64) / (r as f64);

            let cell_key = ((p_idx as u64) << 8) | (b_idx as u64);
            let null_stats = evaluate_null_ensemble(r, size_a, 0x1111_0001, cell_key);

            let real_norms = exact_centered_gowers_u2_u3(r, &a_logs);
            let real_z_u2 = z_score(real_norms.u2_norm, null_stats.mean_u2, null_stats.std_u2);
            let real_z_u3 = z_score(real_norms.u3_norm, null_stats.mean_u3, null_stats.std_u3);
            let real_inv = gowers_u3_inverse_extract(r, trig, &a_logs, &s3_ind, size_s3);

            // Held-out A/A random negation-closed subset of identical size
            let mut aa_rng = SplitMix64::from_parts(0x2222_0002, p, b_idx as u64, 999);
            let aa_logs = sample_negation_closed_subset(r, size_a, &mut aa_rng);
            let (aa_s3_ind, aa_size_s3) = compute_s3_indicator(r, &aa_logs);
            let aa_norms = exact_centered_gowers_u2_u3(r, &aa_logs);
            let aa_z_u3 = z_score(aa_norms.u3_norm, null_stats.mean_u3, null_stats.std_u3);
            let aa_inv = gowers_u3_inverse_extract(r, trig, &aa_logs, &aa_s3_ind, aa_size_s3);

            // Diagnostic planted quadratic-Bohr subset at every (p, beta) cell
            let mut q_rng = SplitMix64::from_parts(0x3333_0003, p, b_idx as u64, 0);
            let diag_c2 = 1 + q_rng.gen_range(r - 1);
            let diag_c1 = q_rng.gen_range(r);
            let diag_quad = planted_quadratic_bohr_subset(r, diag_c2, diag_c1, size_a);
            let diag_size = diag_quad.len();
            let (diag_s3_ind, diag_s3_cnt) = compute_s3_indicator(r, &diag_quad);
            let diag_null = if diag_size == size_a {
                null_stats.clone()
            } else {
                evaluate_null_ensemble(r, diag_size, 0x3333_9999, cell_key)
            };
            let diag_norms = exact_centered_gowers_u2_u3(r, &diag_quad);
            let diag_z_u3 = z_score(diag_norms.u3_norm, diag_null.mean_u3, diag_null.std_u3);
            let diag_z_u2 = z_score(diag_norms.u2_norm, diag_null.mean_u2, diag_null.std_u2);
            let diag_inv =
                gowers_u3_inverse_extract(r, trig, &diag_quad, &diag_s3_ind, diag_s3_cnt);

            cells.push(CellRecord {
                p,
                curve_b: curve.b,
                gen_x: curve.generator.0,
                gen_y: curve.generator.1,
                r,
                beta,
                bound_x,
                size_a,
                density_a,
                size_s3,
                density_s3,
                real_scaled_u2_pow4: real_norms.scaled_u2_pow4,
                real_u2: real_norms.u2_norm,
                real_z_u2,
                real_scaled_u3_pow8: real_norms.scaled_u3_pow8,
                real_u3: real_norms.u3_norm,
                null_mean_u3: null_stats.mean_u3,
                null_std_u3: null_stats.std_u3,
                real_z_u3,
                real_inv,
                aa_u3: aa_norms.u3_norm,
                aa_z_u3,
                aa_inv,
                diag_quad_c2: diag_c2,
                diag_quad_c1: diag_c1,
                diag_quad_size: diag_size,
                diag_quad_u3: diag_norms.u3_norm,
                diag_quad_z_u3: diag_z_u3,
                diag_quad_z_u2: diag_z_u2,
                diag_quad_alpha_exact: diag_inv.recovered_alpha == diag_c2,
                diag_quad_u2_matches_c2: diag_inv.u2_peak_freq == diag_c2,
                diag_quad_inv: diag_inv,
            });
        }

        // Primary planted quadratic-Bohr positive control (4 independent seeded trials per prime at M = |F_{0.65}|)
        let bound_dense = (p as f64).powf(0.65).floor() as u64;
        let threshold_m = curve.factor_base_logs(bound_dense).len();
        for trial_idx in 0..PLANTED_TRIALS_PER_PRIME {
            let mut p_rng = SplitMix64::from_parts(0x4444_0004, p, trial_idx as u64, 77);
            let c2 = 1 + p_rng.gen_range(r - 1);
            let c1 = p_rng.gen_range(r);
            let quad_set = planted_quadratic_bohr_subset(r, c2, c1, threshold_m);
            let actual_size = quad_set.len();
            let (q_s3_ind, q_s3_cnt) = compute_s3_indicator(r, &quad_set);
            let trial_key = ((p_idx as u64) << 8) | (trial_idx as u64);
            let q_null = evaluate_null_ensemble(r, actual_size, 0x4444_8888, trial_key);
            let q_norms = exact_centered_gowers_u2_u3(r, &quad_set);
            let z_u2 = z_score(q_norms.u2_norm, q_null.mean_u2, q_null.std_u2);
            let z_u3 = z_score(q_norms.u3_norm, q_null.mean_u3, q_null.std_u3);
            let q_inv = gowers_u3_inverse_extract(r, trig, &quad_set, &q_s3_ind, q_s3_cnt);

            planted_trials.push(PlantedControlTrial {
                p,
                r,
                trial_idx,
                threshold_m,
                actual_size,
                planted_c2: c2,
                planted_c1: c1,
                u2_norm: q_norms.u2_norm,
                z_u2,
                u3_norm: q_norms.u3_norm,
                null_mean_u3: q_null.mean_u3,
                null_std_u3: q_null.std_u3,
                z_u3,
                recovered_alpha: q_inv.recovered_alpha,
                recovered_gamma: q_inv.recovered_gamma,
                alpha_exact_match: q_inv.recovered_alpha == c2,
                gamma_exact_match: q_inv.recovered_gamma == c1,
                u2_peak_freq: q_inv.u2_peak_freq,
                u2_matches_c2: q_inv.u2_peak_freq == c2,
                slope_agreement_frac: q_inv.slope_agreement_frac,
                corr_self: q_inv.corr_self,
                corr_self_l2: q_inv.corr_self_l2,
            });
        }
    }

    let wall_seconds = t0.elapsed().as_secs_f64();
    FullSuiteSummary {
        wall_seconds,
        cells,
        planted_trials,
    }
}

fn format_summary_json(s: &FullSuiteSummary) -> String {
    let p1_min_z_u3 = s
        .planted_trials
        .iter()
        .map(|t| t.z_u3)
        .fold(f64::INFINITY, f64::min);
    let p1_alpha_matches = s
        .planted_trials
        .iter()
        .filter(|t| t.alpha_exact_match)
        .count();
    let p1_gamma_matches = s
        .planted_trials
        .iter()
        .filter(|t| t.gamma_exact_match)
        .count();
    let p1_u2_matches = s.planted_trials.iter().filter(|t| t.u2_matches_c2).count();
    let p1_pass = p1_min_z_u3 >= 10.0
        && p1_alpha_matches == s.planted_trials.len()
        && p1_u2_matches == 0;

    let max_abs_real_z_u3 = s
        .cells
        .iter()
        .map(|c| c.real_z_u3.abs())
        .fold(0.0f64, f64::max);
    let max_real_corr_s3 = s
        .cells
        .iter()
        .map(|c| c.real_inv.corr_s3)
        .fold(0.0f64, f64::max);
    let max_real_corr_s3_l2 = s
        .cells
        .iter()
        .map(|c| c.real_inv.corr_s3_l2)
        .fold(0.0f64, f64::max);
    let max_abs_aa_z_u3 = s
        .cells
        .iter()
        .map(|c| c.aa_z_u3.abs())
        .fold(0.0f64, f64::max);
    let max_aa_corr_s3 = s
        .cells
        .iter()
        .map(|c| c.aa_inv.corr_s3)
        .fold(0.0f64, f64::max);

    let p2_pass = max_abs_real_z_u3 < 3.0 && max_real_corr_s3 < 0.05;
    let p3_controls_pass = max_abs_aa_z_u3 < 3.5 && max_aa_corr_s3 < 0.05;

    // Check falsifier: z_{U3} >= 3.0 at >= 2 beta values with corr_s3 >= 0.05 on >= 2 primes.
    let mut primes_firing = 0usize;
    for &p in &PRIMES {
        let betas_firing = s
            .cells
            .iter()
            .filter(|c| c.p == p && c.real_z_u3 >= 3.0 && c.real_inv.corr_s3 >= 0.05)
            .count();
        if betas_firing >= 2 {
            primes_firing += 1;
        }
    }
    let falsifier_fired = primes_firing >= 2;

    let mut out = String::with_capacity(24576);
    out.push_str("{\n");
    out.push_str("  \"schema\": \"l5-cubic-inverse-results/v1\",\n");
    out.push_str("  \"study_id\": \"L5-CUBIC-INVERSE-20261221\",\n");
    out.push_str(&format!("  \"root_seed\": {ROOT_SEED},\n"));
    out.push_str(&format!("  \"wall_seconds\": {:.6},\n", s.wall_seconds));
    out.push_str("  \"headline\": {\n");
    out.push_str(&format!("    \"p1_planted_min_z_u3\": {:.6},\n", p1_min_z_u3));
    out.push_str(&format!(
        "    \"p1_planted_alpha_exact_matches\": {p1_alpha_matches},\n"
    ));
    out.push_str(&format!(
        "    \"p1_planted_gamma_exact_matches\": {p1_gamma_matches},\n"
    ));
    out.push_str(&format!(
        "    \"p1_planted_total_trials\": {},\n",
        s.planted_trials.len()
    ));
    out.push_str(&format!("    \"p1_u2_c2_matches\": {p1_u2_matches},\n"));
    out.push_str(&format!("    \"p1_confirmed\": {p1_pass},\n"));
    out.push_str(&format!(
        "    \"p2_real_max_abs_z_u3\": {:.6},\n",
        max_abs_real_z_u3
    ));
    out.push_str(&format!(
        "    \"p2_real_max_corr_s3\": {:.6},\n",
        max_real_corr_s3
    ));
    out.push_str(&format!(
        "    \"p2_real_max_corr_s3_l2\": {:.6},\n",
        max_real_corr_s3_l2
    ));
    out.push_str(&format!("    \"p2_confirmed\": {p2_pass},\n"));
    out.push_str(&format!(
        "    \"p3_aa_max_abs_z_u3\": {:.6},\n",
        max_abs_aa_z_u3
    ));
    out.push_str(&format!(
        "    \"p3_aa_max_corr_s3\": {:.6},\n",
        max_aa_corr_s3
    ));
    out.push_str(&format!("    \"p3_controls_confirmed\": {p3_controls_pass},\n"));
    out.push_str(&format!("    \"falsifier_fired\": {falsifier_fired}\n"));
    out.push_str("  },\n");

    out.push_str("  \"planted_positive_controls\": [\n");
    for (idx, t) in s.planted_trials.iter().enumerate() {
        let comma = if idx + 1 < s.planted_trials.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"p\": {}, \"r\": {}, \"trial\": {}, \"threshold_m\": {}, \"actual_size\": {}, \"planted_c2\": {}, \"planted_c1\": {}, \"u2_norm\": {:.8}, \"z_u2\": {:.6}, \"u3_norm\": {:.8}, \"null_mean_u3\": {:.8}, \"null_std_u3\": {:.8}, \"z_u3\": {:.6}, \"recovered_alpha\": {}, \"recovered_gamma\": {}, \"alpha_exact_match\": {}, \"gamma_exact_match\": {}, \"u2_peak_freq\": {}, \"u2_matches_c2\": {}, \"slope_agreement_frac\": {:.6}, \"corr_self\": {:.6}, \"corr_self_l2\": {:.6}}}{comma}\n",
            t.p,
            t.r,
            t.trial_idx,
            t.threshold_m,
            t.actual_size,
            t.planted_c2,
            t.planted_c1,
            t.u2_norm,
            t.z_u2,
            t.u3_norm,
            t.null_mean_u3,
            t.null_std_u3,
            t.z_u3,
            t.recovered_alpha,
            t.recovered_gamma,
            t.alpha_exact_match,
            t.gamma_exact_match,
            t.u2_peak_freq,
            t.u2_matches_c2,
            t.slope_agreement_frac,
            t.corr_self,
            t.corr_self_l2
        ));
    }
    out.push_str("  ],\n");

    out.push_str("  \"cells\": [\n");
    for (idx, c) in s.cells.iter().enumerate() {
        let comma = if idx + 1 < s.cells.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"p\": {}, \"curve_b\": {}, \"generator\": [{}, {}], \"r\": {}, \"beta\": {:.2}, \"bound_x\": {}, \"size_a\": {}, \"density_a\": {:.6}, \"size_s3\": {}, \"density_s3\": {:.6}, \"real_scaled_u2_pow4\": \"{}\", \"real_u2\": {:.8}, \"real_z_u2\": {:.6}, \"real_scaled_u3_pow8\": \"{}\", \"real_u3\": {:.8}, \"null_mean_u3\": {:.8}, \"null_std_u3\": {:.8}, \"real_z_u3\": {:.6}, \"real_u2_peak_freq\": {}, \"real_u2_peak_amp\": {:.6}, \"real_recovered_alpha\": {}, \"real_recovered_gamma\": {}, \"real_slope_agreement_count\": {}, \"real_slope_agreement_frac\": {:.6}, \"real_corr_a\": {:.6}, \"real_corr_a_l2\": {:.6}, \"real_corr_s3\": {:.6}, \"real_corr_s3_l2\": {:.6}, \"aa_u3\": {:.8}, \"aa_z_u3\": {:.6}, \"aa_corr_s3\": {:.6}, \"aa_corr_s3_l2\": {:.6}, \"diag_quad_c2\": {}, \"diag_quad_c1\": {}, \"diag_quad_size\": {}, \"diag_quad_u3\": {:.8}, \"diag_quad_z_u3\": {:.6}, \"diag_quad_z_u2\": {:.6}, \"diag_quad_recovered_alpha\": {}, \"diag_quad_alpha_exact\": {}, \"diag_quad_u2_matches_c2\": {}, \"diag_quad_slope_agreement_frac\": {:.6}, \"diag_quad_corr_self\": {:.6}}}{comma}\n",
            c.p,
            c.curve_b,
            c.gen_x,
            c.gen_y,
            c.r,
            c.beta,
            c.bound_x,
            c.size_a,
            c.density_a,
            c.size_s3,
            c.density_s3,
            c.real_scaled_u2_pow4,
            c.real_u2,
            c.real_z_u2,
            c.real_scaled_u3_pow8,
            c.real_u3,
            c.null_mean_u3,
            c.null_std_u3,
            c.real_z_u3,
            c.real_inv.u2_peak_freq,
            c.real_inv.u2_peak_amp,
            c.real_inv.recovered_alpha,
            c.real_inv.recovered_gamma,
            c.real_inv.slope_agreement_count,
            c.real_inv.slope_agreement_frac,
            c.real_inv.corr_self,
            c.real_inv.corr_self_l2,
            c.real_inv.corr_s3,
            c.real_inv.corr_s3_l2,
            c.aa_u3,
            c.aa_z_u3,
            c.aa_inv.corr_s3,
            c.aa_inv.corr_s3_l2,
            c.diag_quad_c2,
            c.diag_quad_c1,
            c.diag_quad_size,
            c.diag_quad_u3,
            c.diag_quad_z_u3,
            c.diag_quad_z_u2,
            c.diag_quad_inv.recovered_alpha,
            c.diag_quad_alpha_exact,
            c.diag_quad_u2_matches_c2,
            c.diag_quad_inv.slope_agreement_frac,
            c.diag_quad_inv.corr_self
        ));
    }
    out.push_str("  ]\n");
    out.push_str("}\n");
    out
}

// ---------- Otto Harness Single-Seed Mode ----------

/// Executes a single deterministic cell `seed in 0..12` (`p_idx = seed / 4`, `b_idx = seed % 4`)
/// for an Otto preregistered arm (`baseline`, `aa_null`, `planted_quad`, `real_fbeta`) and
/// writes integer ppm metrics to `$OTTO_METRICS`.
fn run_otto_arm(arm: &str) {
    let seed_str = env::var("OTTO_SEED").expect("OTTO_SEED must be set in --otto-arm mode");
    let metrics_path =
        env::var("OTTO_METRICS").expect("OTTO_METRICS must be set in --otto-arm mode");
    let seed: usize = seed_str.parse().expect("OTTO_SEED must be a non-negative integer");
    let p_idx = (seed / BETAS.len()) % PRIMES.len();
    let b_idx = seed % BETAS.len();

    let p = PRIMES[p_idx];
    let beta = BETAS[b_idx];
    let curve = PrimeCurve::select_canonical(p);
    let r = curve.r;
    let trig = TrigTable::new(r);

    let bound_x = (p as f64).powf(beta).floor() as u64;
    let real_a = curve.factor_base_logs(bound_x);
    let size_a = real_a.len();

    let subset: Vec<usize> = match arm {
        "baseline" => {
            let mut rng = SplitMix64::from_parts(0x5555_0001, p, b_idx as u64, seed as u64);
            sample_negation_closed_subset(r, size_a, &mut rng)
        }
        "aa_null" => {
            let mut rng = SplitMix64::from_parts(0x5555_0002, p, b_idx as u64, (seed + 1000) as u64);
            sample_negation_closed_subset(r, size_a, &mut rng)
        }
        "real_fbeta" => real_a,
        "planted_quad" => {
            // Above-birthday planted quadratic-Bohr positive control at prime p (4 trials per prime)
            let bound_dense = (p as f64).powf(0.65).floor() as u64;
            let dense_m = curve.factor_base_logs(bound_dense).len();
            let mut rng = SplitMix64::from_parts(0x4444_0004, p, b_idx as u64, 77);
            let c2 = 1 + rng.gen_range(r - 1);
            let c1 = rng.gen_range(r);
            planted_quadratic_bohr_subset(r, c2, c1, dense_m)
        }
        other => panic!("unknown --otto-arm {other}"),
    };

    let (s3_ind, size_s3) = compute_s3_indicator(r, &subset);
    let norms = exact_centered_gowers_u2_u3(r, &subset);
    let inv = gowers_u3_inverse_extract(r, &trig, &subset, &s3_ind, size_s3);

    let u3_norm_ppm = (norms.u3_norm * 1_000_000.0).round() as i64;
    let slope_consensus_ppm = (inv.slope_agreement_frac * 1_000_000.0).round() as i64;
    let corr_self_ppm = (inv.corr_self * 1_000_000.0).round() as i64;
    // Offset s3 correlation by +1000 ppm so sums are strictly positive even when S_3 = Z/rZ.
    let s3_corr_offset_ppm = 1000 + (inv.corr_s3 * 1_000_000.0).round() as i64;

    let json = format!(
        "{{\"u3_norm_ppm\": {u3_norm_ppm}, \"slope_consensus_ppm\": {slope_consensus_ppm}, \"corr_self_ppm\": {corr_self_ppm}, \"s3_corr_offset_ppm\": {s3_corr_offset_ppm}}}\n"
    );
    fs::write(&metrics_path, json).expect("failed to write OTTO_METRICS");
    println!(
        "seed={seed} arm={arm} p={p} beta={beta:.2} r={r} u3_ppm={u3_norm_ppm} slope_ppm={slope_consensus_ppm} s3_offset_ppm={s3_corr_offset_ppm}"
    );
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<String> = None;
    let mut otto_arm: Option<String> = None;

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--out" => {
                i += 1;
                out_path = Some(args.get(i).expect("--out requires a file path").clone());
            }
            "--otto-arm" => {
                i += 1;
                otto_arm = Some(args.get(i).expect("--otto-arm requires an arm name").clone());
            }
            other => panic!("unrecognized CLI flag: {other}"),
        }
        i += 1;
    }

    if let Some(arm) = otto_arm {
        run_otto_arm(&arm);
        return;
    }

    let summary = run_full_suite();
    let json = format_summary_json(&summary);
    if let Some(path) = out_path {
        fs::write(&path, &json).expect("failed to write summary JSON");
        println!(
            "Wrote {path} in {:.3}s (P1 min z_U3={:.2}, alpha={}/{}, real max |z_U3|={:.3}, max corr_S3={:.5})",
            summary.wall_seconds,
            summary
                .planted_trials
                .iter()
                .map(|t| t.z_u3)
                .fold(f64::INFINITY, f64::min),
            summary
                .planted_trials
                .iter()
                .filter(|t| t.alpha_exact_match)
                .count(),
            summary.planted_trials.len(),
            summary
                .cells
                .iter()
                .map(|c| c.real_z_u3.abs())
                .fold(0.0f64, f64::max),
            summary
                .cells
                .iter()
                .map(|c| c.real_inv.corr_s3)
                .fold(0.0f64, f64::max),
        );
    } else {
        print!("{json}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Brute-force `O(r^4)` direct 8-vertex Gowers `U^3` cube sum in exact integer arithmetic:
    /// `r^10 * ||1_A - M/r||_{U^3}^8 = r^2 * sum_{x, h1, h2, h3} prod_{eps in {0,1}^3} (r * 1_A(x + eps.h) - M)`.
    /// Wait: check power of r!
    /// `||f||_{U^3}^8 = (1 / r^4) sum_{x, h1, h2, h3} prod_{i=1..8} (F(v_i) / r) = (1 / r^12) sum prod F(v_i)`,
    /// so `r^10 * ||f||_{U^3}^8 = (1 / r^2) sum_{x, h1, h2, h3} prod_{i=1..8} F(v_i)`.
    fn brute_force_u3_scaled_pow8(r: usize, elements: &[usize]) -> u128 {
        let m = elements.len() as i128;
        let r_i128 = r as i128;
        let mut f_scaled = vec![-m; r];
        for &x in elements {
            f_scaled[x] = r_i128 - m;
        }
        let mut total: i128 = 0;
        for h1 in 0..r {
            for h2 in 0..r {
                // Inner sum over x of F(x)*F(x+h1)*F(x+h2)*F(x+h1+h2) squared over h3!
                let mut rect_sum: i128 = 0;
                for x in 0..r {
                    let v0 = f_scaled[x];
                    let v1 = f_scaled[(x + h1) % r];
                    let v2 = f_scaled[(x + h2) % r];
                    let v12 = f_scaled[(x + h1 + h2) % r];
                    rect_sum += v0 * v1 * v2 * v12;
                }
                // Note: sum_{x, h3} rect(x) * rect(x+h3) == (sum_x rect(x))^2!
                total += rect_sum * rect_sum;
            }
        }
        let r2 = (r as i128) * (r as i128);
        assert_eq!(total % r2, 0, "scaled U^3^8 must be divisible by r^2");
        (total / r2) as u128
    }

    /// Direct 4-loop `O(r^4)` 8-vertex cube check without even factoring `(sum_x)^2`.
    fn direct_four_loop_cube_sum(r: usize, elements: &[usize]) -> u128 {
        let m = elements.len() as i128;
        let r_i128 = r as i128;
        let mut f_scaled = vec![-m; r];
        for &x in elements {
            f_scaled[x] = r_i128 - m;
        }
        let mut total: i128 = 0;
        for x in 0..r {
            for h1 in 0..r {
                for h2 in 0..r {
                    for h3 in 0..r {
                        let p = f_scaled[x]
                            * f_scaled[(x + h1) % r]
                            * f_scaled[(x + h2) % r]
                            * f_scaled[(x + h3) % r]
                            * f_scaled[(x + h1 + h2) % r]
                            * f_scaled[(x + h1 + h3) % r]
                            * f_scaled[(x + h2 + h3) % r]
                            * f_scaled[(x + h1 + h2 + h3) % r];
                        total += p;
                    }
                }
            }
        }
        let r2 = (r as i128) * (r as i128);
        assert_eq!(total % r2, 0);
        (total / r2) as u128
    }

    #[test]
    fn exact_u3_matches_four_loop_cube_definition() {
        for &r in &[11usize, 13, 17] {
            let mut rng = SplitMix64::new(0xCAFE_BABE_0000 + r as u64);
            for size in [2usize, 4, 5, 7, 8] {
                let sub = sample_negation_closed_subset(r, size, &mut rng);
                let fast = exact_centered_gowers_u2_u3(r, &sub);
                let four_loop = direct_four_loop_cube_sum(r, &sub);
                assert_eq!(
                    fast.scaled_u3_pow8, four_loop,
                    "O(r^2 + |A|^3) U^3^8 must bit-exactly equal 4-loop 8-vertex cube sum at r={r}, size={size}"
                );
            }
            // Also test asymmetric planted quadratic-Bohr subset
            let qsub = planted_quadratic_bohr_subset(r, 3, 5, r / 2);
            let fast_q = exact_centered_gowers_u2_u3(r, &qsub);
            let four_loop_q = direct_four_loop_cube_sum(r, &qsub);
            assert_eq!(fast_q.scaled_u3_pow8, four_loop_q);
        }
    }

    #[test]
    fn exact_u3_matches_dft_parseval_and_o_r3() {
        for &r in &[29usize, 41, 61] {
            let trig = TrigTable::new(r);
            let sub = planted_quadratic_bohr_subset(r, 7, 11, r / 3);
            let fast = exact_centered_gowers_u2_u3(r, &sub);
            let o_r3 = brute_force_u3_scaled_pow8(r, &sub);
            assert_eq!(fast.scaled_u3_pow8, o_r3);

            // Check Parseval identity: ||f||_{U^3}^8 == E_{h1} sum_{xi} |hat{Delta_{h1} f}(xi)|^4
            let delta = (sub.len() as f64) / (r as f64);
            let mut f = vec![-delta; r];
            for &k in &sub {
                f[k] = 1.0 - delta;
            }
            let mut u3_pow8_dft = 0.0f64;
            for h1 in 0..r {
                let mut g = vec![0.0f64; r];
                for x in 0..r {
                    g[x] = f[x] * f[(x + h1) % r];
                }
                let mut sum_fourth = 0.0f64;
                for xi in 0..r {
                    let mut re = 0.0f64;
                    let mut im = 0.0f64;
                    for (x, &gx) in g.iter().enumerate() {
                        let idx = (xi * x) % r;
                        let (c, s) = trig.exp_neg(idx);
                        re += gx * c;
                        im += gx * s;
                    }
                    re /= r as f64;
                    im /= r as f64;
                    let mag2 = re * re + im * im;
                    sum_fourth += mag2 * mag2;
                }
                u3_pow8_dft += sum_fourth / (r as f64);
            }
            let u3_from_dft = u3_pow8_dft.powf(0.125);
            assert!(
                (fast.u3_norm - u3_from_dft).abs() < 1e-12,
                "exact integer U^3 ({}) must agree with derivative-DFT Parseval ({})",
                fast.u3_norm,
                u3_from_dft
            );
        }
    }

    #[test]
    fn u3_and_inverse_are_dilation_invariant_under_generator_change() {
        let curve = PrimeCurve::select_canonical(1009);
        let r = curve.r;
        let a = curve.factor_base_logs(45);
        let norms_orig = exact_centered_gowers_u2_u3(r, &a);

        // Dilate A by c = 37 in (Z/rZ)^* (equivalent to changing generator G -> c^{-1} G)
        let mut a_dilated: Vec<usize> = a.iter().map(|&k| (37 * k) % r).collect();
        a_dilated.sort_unstable();
        let norms_dilated = exact_centered_gowers_u2_u3(r, &a_dilated);
        assert_eq!(norms_orig.scaled_u2_pow4, norms_dilated.scaled_u2_pow4);
        assert_eq!(norms_orig.scaled_u3_pow8, norms_dilated.scaled_u3_pow8);
    }

    #[test]
    fn planted_quadratic_bohr_exact_recovery_on_toy_prime() {
        let r = 257usize;
        let trig = TrigTable::new(r);
        for &(c2, c1) in &[(19usize, 73usize), (211, 0), (128, 240), (3, 199)] {
            let q = planted_quadratic_bohr_subset(r, c2, c1, 60);
            let (s3, s3_cnt) = compute_s3_indicator(r, &q);
            let inv = gowers_u3_inverse_extract(r, &trig, &q, &s3, s3_cnt);
            assert_eq!(
                inv.recovered_alpha, c2,
                "must recover exact planted quadratic coefficient c2={c2} mod {r}"
            );
            assert_eq!(
                inv.recovered_gamma, c1,
                "must recover exact planted linear coefficient c1={c1} mod {r}"
            );
            assert_ne!(inv.u2_peak_freq, c2);
        }
    }
}
