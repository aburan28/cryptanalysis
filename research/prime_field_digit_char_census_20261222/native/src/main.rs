#![forbid(unsafe_code)]

use std::env;
use std::f64::consts::PI;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::time::Instant;

const PRIMES: [u64; 4] = [4099, 16411, 65537, 262147];
const BASES: [u64; 6] = [2, 3, 5, 7, 10, 16];
const MODS: [u64; 3] = [2, 3, 5];
const N_PERM: usize = 50;
const N_MOBIUS: usize = 16;
const SAMPLE_CAP_LARGE: usize = 16384;

const PRIMARY_SEED: u64 = 0xD161_7C4A_2026_1222;
const AA_SEED: u64 = 0xAA5E_ED20_2612_2299;
const MOBIUS_SEED: u64 = 0x90B1_0520_2612_2201;
const PERM_SEED: u64 = 0x9E24_5EED_2026_1222;
const CONTROL_SEED: u64 = 0xC047_2015_2026_1222;

const PRIMARY_B_START: u64 = 1;
const AA_B_START: u64 = 17;
const PRIMARY_Q_MULT: u64 = 137;
const AA_Q_MULT: u64 = 251;
const LARGE_STRIDE_PRIMARY: u64 = 73;
const LARGE_STRIDE_AA: u64 = 131;

/// Deterministic SplitMix64 PRNG (zero dependencies, reproducible across platforms).
#[derive(Clone)]
struct Rng {
    state: u64,
}

impl Rng {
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

    fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        // Rejection sampling eliminates modulo bias.
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    fn gen_f64(&mut self) -> f64 {
        // Uniform in [0, 1)
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    fn shuffle<T>(&mut self, slice: &mut [T]) {
        let n = slice.len();
        if n <= 1 {
            return;
        }
        for i in (1..n).rev() {
            let j = self.gen_range((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

#[inline]
fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}

#[inline]
fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}

#[inline]
fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_mod(res, base, p);
        }
        base = mul_mod(base, base, p);
        exp >>= 1;
    }
    res
}

fn inv_mod(a: u64, p: u64) -> u64 {
    assert!(a != 0);
    pow_mod(a, p - 2, p)
}

/// O(p) modular inverse table: table[x] = x^{-1} mod p for 1 <= x < p, table[0] = 0.
fn build_inv_table(p: u64) -> Vec<u32> {
    let pm = p as usize;
    let mut inv = vec![0u32; pm];
    if pm > 1 {
        inv[1] = 1;
        for i in 2..pm {
            let q = p / (i as u64);
            let r = (p % (i as u64)) as usize;
            let val = (p - mul_mod(q, inv[r] as u64, p)) % p;
            inv[i] = val as u32;
        }
    }
    inv
}

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &sp in &SMALL {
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
        d /= 2;
        s += 1;
    }
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 0..s - 1 {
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

fn legendre(a: u64, p: u64) -> i64 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let e = pow_mod(r, (p - 1) / 2, p);
    if e == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks square root mod odd prime p.
fn sqrt_mod(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, (p + 1) / 4, p));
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
            if i == m {
                return None;
            }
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
    order: u64,
    j_inv: u64,
    generator: (u64, u64),
}

impl Curve {
    fn disc_mod(&self) -> u64 {
        let a3 = mul_mod(mul_mod(self.a, self.a, self.p), self.a, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        add_mod(mul_mod(4, a3, self.p), mul_mod(27, b2, self.p), self.p)
    }

    fn is_on_curve(&self, x: u64, y: u64) -> bool {
        let lhs = mul_mod(y, y, self.p);
        let x2 = mul_mod(x, x, self.p);
        let rhs = add_mod(
            add_mod(mul_mod(x2, x, self.p), mul_mod(self.a, x, self.p), self.p),
            self.b,
            self.p,
        );
        lhs == rhs
    }

    fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    let num = add_mod(
                        mul_mod(3, mul_mod(x1, x1, self.p), self.p),
                        self.a,
                        self.p,
                    );
                    let den = mul_mod(2, y1, self.p);
                    let slope = mul_mod(num, inv_mod(den, self.p), self.p);
                    let x3 = sub_mod(
                        mul_mod(slope, slope, self.p),
                        add_mod(x1, x2, self.p),
                        self.p,
                    );
                    let y3 = sub_mod(mul_mod(slope, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let slope = mul_mod(num, inv_mod(den, self.p), self.p);
                    let x3 = sub_mod(
                        mul_mod(slope, slope, self.p),
                        add_mod(x1, x2, self.p),
                        self.p,
                    );
                    let y3 = sub_mod(mul_mod(slope, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    fn add_fast(&self, p1: Point, p2: Point, inv_table: &[u32]) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    let num = add_mod(
                        mul_mod(3, mul_mod(x1, x1, self.p), self.p),
                        self.a,
                        self.p,
                    );
                    let den = mul_mod(2, y1, self.p);
                    let slope = mul_mod(num, inv_table[den as usize] as u64, self.p);
                    let x3 = sub_mod(
                        mul_mod(slope, slope, self.p),
                        add_mod(x1, x2, self.p),
                        self.p,
                    );
                    let y3 = sub_mod(mul_mod(slope, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let slope = mul_mod(num, inv_table[den as usize] as u64, self.p);
                    let x3 = sub_mod(
                        mul_mod(slope, slope, self.p),
                        add_mod(x1, x2, self.p),
                        self.p,
                    );
                    let y3 = sub_mod(mul_mod(slope, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    fn mul(&self, mut pt: Point, mut k: u64) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        acc
    }
}

fn curve_order_exact(p: u64, a: u64, b: u64) -> u64 {
    let mut sum = 0i64;
    for x in 0..p {
        let x2 = mul_mod(x, x, p);
        let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(a, x, p), p), b, p);
        sum += legendre(rhs, p);
    }
    ((p as i64) + 1 + sum) as u64
}

fn find_prime_order_curve(p: u64, b_start: u64, forbid_j: Option<u64>) -> Curve {
    assert!(is_prime(p));
    let mut a = 1u64;
    while a < p {
        for offset in 0..500u64 {
            let b = (b_start + offset) % p;
            if b == 0 {
                continue;
            }
            let a3 = mul_mod(mul_mod(a, a, p), a, p);
            let b2 = mul_mod(b, b, p);
            let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let j_inv = mul_mod(
                mul_mod(1728 % p, mul_mod(4, a3, p), p),
                inv_mod(disc, p),
                p,
            );
            if let Some(fj) = forbid_j {
                if j_inv == fj {
                    continue;
                }
            }
            let order = curve_order_exact(p, a, b);
            if is_prime(order) {
                // Find deterministic generator G (smallest x >= 1 with affine point).
                for x in 1..p {
                    let x2 = mul_mod(x, x, p);
                    let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(a, x, p), p), b, p);
                    if let Some(y) = sqrt_mod(rhs, p) {
                        if y != 0 {
                            let c = Curve {
                                p,
                                a,
                                b,
                                order,
                                j_inv,
                                generator: (x, y),
                            };
                            assert!(c.is_on_curve(x, y));
                            assert_eq!(c.mul(Point::Affine(x, y), order), Point::Inf);
                            assert_ne!(c.disc_mod(), 0);
                            return c;
                        }
                    }
                }
            }
        }
        a += 1;
    }
    panic!("No prime-order curve found for p={}", p);
}

/// Base-b digit sum s_b(x).
fn digit_sum(mut x: u64, base: u64) -> u64 {
    let mut s = 0u64;
    while x > 0 {
        s += x % base;
        x /= base;
    }
    s
}

/// Leading base-b digit for x > 0; 0 for x == 0.
fn top_digit(mut x: u64, base: u64) -> u64 {
    if x == 0 {
        return 0;
    }
    while x >= base {
        x /= base;
    }
    x
}

/// Alternating base-b digit sum mod (b + 1).
fn alt_digit_sum_mod(mut x: u64, base: u64) -> u64 {
    let m = (base + 1) as i64;
    let mut acc = 0i64;
    let mut sign = 1i64;
    while x > 0 {
        let d = (x % base) as i64;
        acc += sign * d;
        sign = -sign;
        x /= base;
    }
    acc.rem_euclid(m) as u64
}

#[derive(Clone, Debug)]
struct CharSpec {
    family: &'static str,
    base: u64,
    param: u64,
    label: String,
}

fn build_char_specs() -> Vec<CharSpec> {
    let mut specs = Vec::with_capacity(37);
    for &b in &BASES {
        for &m in &MODS {
            specs.push(CharSpec {
                family: "digit_sum_mod_m",
                base: b,
                param: m,
                label: format!("digit_sum_b{}_mod{}", b, m),
            });
        }
    }
    specs.push(CharSpec {
        family: "popcount_parity",
        base: 2,
        param: 2,
        label: "popcount_parity".to_string(),
    });
    for &b in &BASES {
        specs.push(CharSpec {
            family: "top_digit_char",
            base: b,
            param: 0,
            label: format!("top_digit_b{}", b),
        });
    }
    for &b in &BASES {
        specs.push(CharSpec {
            family: "low_digit_char",
            base: b,
            param: 0,
            label: format!("low_digit_b{}", b),
        });
    }
    for &b in &BASES {
        specs.push(CharSpec {
            family: "weighted_alt_sum",
            base: b,
            param: b + 1,
            label: format!("weighted_alt_b{}_mod{}", b, b + 1),
        });
    }
    specs
}

fn precompute_char_table(spec: &CharSpec, p: u64) -> Vec<f64> {
    let pm = p as usize;
    let mut tbl = vec![0.0f64; pm];
    match spec.family {
        "digit_sum_mod_m" => {
            let m = spec.param;
            for (x, slot) in tbl.iter_mut().enumerate() {
                let s = digit_sum(x as u64, spec.base) % m;
                *slot = if m == 2 {
                    if s == 0 {
                        1.0
                    } else {
                        -1.0
                    }
                } else {
                    (2.0 * PI * (s as f64) / (m as f64)).cos()
                };
            }
        }
        "popcount_parity" => {
            for (x, slot) in tbl.iter_mut().enumerate() {
                *slot = if (x as u64).count_ones().is_multiple_of(2) {
                    1.0
                } else {
                    -1.0
                };
            }
        }
        "top_digit_char" => {
            for (x, slot) in tbl.iter_mut().enumerate() {
                *slot = top_digit(x as u64, spec.base) as f64;
            }
        }
        "low_digit_char" => {
            for (x, slot) in tbl.iter_mut().enumerate() {
                *slot = ((x as u64) % spec.base) as f64;
            }
        }
        "weighted_alt_sum" => {
            let m = spec.param;
            for (x, slot) in tbl.iter_mut().enumerate() {
                let a = alt_digit_sum_mod(x as u64, spec.base);
                *slot = (2.0 * PI * (a as f64) / (m as f64)).cos();
            }
        }
        _ => panic!("unknown family {}", spec.family),
    }
    tbl
}

#[derive(Clone, Copy, Debug)]
struct Mobius {
    a: u64,
    b: u64,
    c: u64,
    d: u64,
}

impl Mobius {
    fn apply(&self, x: u64, p: u64, inv_table: &[u32]) -> Option<u64> {
        let den = add_mod(mul_mod(self.c, x, p), self.d, p);
        if den == 0 {
            return None;
        }
        let num = add_mod(mul_mod(self.a, x, p), self.b, p);
        Some(mul_mod(num, inv_table[den as usize] as u64, p))
    }
}

fn generate_mobius_transforms(p: u64, count: usize, seed: u64) -> Vec<Mobius> {
    let mut rng = Rng::new(seed ^ p.wrapping_mul(0x9E37_79B9_7F4A_7C15));
    let mut out = Vec::with_capacity(count);
    while out.len() < count {
        let a = rng.gen_range(p);
        let b = rng.gen_range(p);
        let c = 1 + rng.gen_range(p - 1); // Non-affine PGL_2 elements (gamma != 0)
        let d = rng.gen_range(p);
        let det = sub_mod(mul_mod(a, d, p), mul_mod(b, c, p), p);
        if det != 0 {
            out.push(Mobius { a, b, c, d });
        }
    }
    out
}

/// Complementary error function erfc(|x|) accurate across moderate and large |x|.
fn erfc_abs(x: f64) -> f64 {
    let ax = x.abs();
    if ax == 0.0 {
        return 1.0;
    }
    // Abramowitz & Stegun 7.1.26 for moderate x
    if ax <= 5.5 {
        let t = 1.0 / (1.0 + 0.3275911 * ax);
        let poly = t
            * (0.254829592
                + t * (-0.284496736 + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429))));
        (poly * (-ax * ax).exp()).clamp(0.0, 1.0)
    } else {
        // Asymptotic expansion: erfc(x) ~ exp(-x^2)/(x*sqrt(pi)) * (1 - 1/(2x^2) + 3/(4x^4) - ...)
        let inv2x2 = 0.5 / (ax * ax);
        let series = 1.0 - inv2x2 + 3.0 * inv2x2 * inv2x2 - 15.0 * inv2x2 * inv2x2 * inv2x2;
        ((-ax * ax).exp() / (ax * PI.sqrt()) * series.max(0.5)).clamp(0.0, 1.0)
    }
}

fn pearson_centered(xs: &[f64], ys: &[f64]) -> (f64, Vec<f64>, Vec<f64>, f64) {
    let n = xs.len();
    assert_eq!(n, ys.len());
    if n < 3 {
        return (0.0, Vec::new(), Vec::new(), 0.0);
    }
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut cx = Vec::with_capacity(n);
    let mut cy = Vec::with_capacity(n);
    let mut sxx = 0.0;
    let mut syy = 0.0;
    let mut sxy = 0.0;
    for i in 0..n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        cx.push(dx);
        cy.push(dy);
        sxx += dx * dx;
        syy += dy * dy;
        sxy += dx * dy;
    }
    let denom = (sxx * syy).sqrt();
    let r = if denom > 1e-15 {
        (sxy / denom).clamp(-1.0, 1.0)
    } else {
        0.0
    };
    (r, cx, cy, denom)
}

fn pearson_fast(u: &[u32], v: &[u32], table: &[f64]) -> f64 {
    let n = u.len();
    if n < 3 {
        return 0.0;
    }
    let nf = n as f64;
    let mut sx = 0.0;
    let mut sy = 0.0;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    let mut sxy = 0.0;
    for i in 0..n {
        let x = table[u[i] as usize];
        let y = table[v[i] as usize];
        sx += x;
        sy += y;
        sxx += x * x;
        syy += y * y;
        sxy += x * y;
    }
    let mx = sx / nf;
    let my = sy / nf;
    let vx = (sxx - nf * mx * mx).max(0.0);
    let vy = (syy - nf * my * my).max(0.0);
    let denom = (vx * vy).sqrt();
    if denom > 1e-15 {
        ((sxy - nf * mx * my) / denom).clamp(-1.0, 1.0)
    } else {
        0.0
    }
}

#[derive(Clone, Debug)]
struct CellResult {
    panel: &'static str,
    prime: u64,
    transition: &'static str,
    family: &'static str,
    base: u64,
    param: u64,
    label: String,
    n_pairs: usize,
    r_signed: f64,
    lambda_0: f64,
    null_abs_mean: f64,
    null_abs_std: f64,
    z_folded: f64,
    z_signed: f64,
    p_perm: f64,
    p_gauss: f64,
    p_gauss_bonf: f64,
    pgl2_mean_lambda: f64,
    pgl2_stability: f64,
    pgl2_frac_ge_half: f64,
}

#[allow(clippy::too_many_arguments)]
fn evaluate_cell(
    panel: &'static str,
    p: u64,
    transition: &'static str,
    spec: &CharSpec,
    table: &[f64],
    pairs: &[(u32, u32)],
    mobius_list: &[Mobius],
    inv_table: &[u32],
    perm_seed: u64,
    m_tests_bonf: usize,
) -> CellResult {
    let n = pairs.len();
    let mut xs = Vec::with_capacity(n);
    let mut ys = Vec::with_capacity(n);
    for &(u, v) in pairs {
        xs.push(table[u as usize]);
        ys.push(table[v as usize]);
    }
    let (r_signed, cx, mut cy, denom) = pearson_centered(&xs, &ys);
    let lambda_0 = r_signed.abs();

    // Orbit-matched permutation null (50 shuffles).
    let mut rng = Rng::new(perm_seed);
    let mut abs_null = Vec::with_capacity(N_PERM);
    let mut signed_null = Vec::with_capacity(N_PERM);
    let mut exceed = 0usize;
    for _ in 0..N_PERM {
        rng.shuffle(&mut cy);
        let mut sxy = 0.0;
        for i in 0..n {
            sxy += cx[i] * cy[i];
        }
        let rp = if denom > 1e-15 {
            (sxy / denom).clamp(-1.0, 1.0)
        } else {
            0.0
        };
        let arp = rp.abs();
        if arp >= lambda_0 {
            exceed += 1;
        }
        abs_null.push(arp);
        signed_null.push(rp);
    }

    let nf = N_PERM as f64;
    let null_abs_mean = abs_null.iter().sum::<f64>() / nf;
    let var_abs = abs_null
        .iter()
        .map(|v| {
            let d = v - null_abs_mean;
            d * d
        })
        .sum::<f64>()
        / (nf - 1.0).max(1.0);
    let null_abs_std = var_abs.sqrt().max(1e-12);
    let z_folded = (lambda_0 - null_abs_mean) / null_abs_std;

    let null_s_mean = signed_null.iter().sum::<f64>() / nf;
    let var_s = signed_null
        .iter()
        .map(|v| {
            let d = v - null_s_mean;
            d * d
        })
        .sum::<f64>()
        / (nf - 1.0).max(1.0);
    let null_s_std = var_s.sqrt().max(1e-12);
    let z_signed = (r_signed - null_s_mean) / null_s_std;

    let p_perm = (1 + exceed) as f64 / (1 + N_PERM) as f64;
    // Two-sided normal-tail p-value from signed z (unfolded, symmetric around 0).
    let p_gauss = erfc_abs(z_signed / 2.0f64.sqrt());
    let p_gauss_bonf = (p_gauss * (m_tests_bonf as f64)).min(1.0);

    // PGL_2(F_p) stability across 16 random Mobius transforms.
    let mut sum_m_lambda = 0.0;
    let mut frac_ge_half_count = 0usize;
    let mut u_buf = Vec::with_capacity(n);
    let mut v_buf = Vec::with_capacity(n);
    for m in mobius_list {
        u_buf.clear();
        v_buf.clear();
        for &(u, v) in pairs {
            if let (Some(mu), Some(mv)) = (
                m.apply(u as u64, p, inv_table),
                m.apply(v as u64, p, inv_table),
            ) {
                u_buf.push(mu as u32);
                v_buf.push(mv as u32);
            }
        }
        let lm = pearson_fast(&u_buf, &v_buf, table).abs();
        sum_m_lambda += lm;
        if lambda_0 > 1e-12 && lm >= 0.5 * lambda_0 {
            frac_ge_half_count += 1;
        }
    }
    let pgl2_mean_lambda = sum_m_lambda / (mobius_list.len() as f64);
    let pgl2_stability = if lambda_0 > 1e-12 {
        pgl2_mean_lambda / lambda_0
    } else {
        0.0
    };
    let pgl2_frac_ge_half = (frac_ge_half_count as f64) / (mobius_list.len() as f64);

    CellResult {
        panel,
        prime: p,
        transition,
        family: spec.family,
        base: spec.base,
        param: spec.param,
        label: spec.label.clone(),
        n_pairs: n,
        r_signed,
        lambda_0,
        null_abs_mean,
        null_abs_std,
        z_folded,
        z_signed,
        p_perm,
        p_gauss,
        p_gauss_bonf,
        pgl2_mean_lambda,
        pgl2_stability,
        pgl2_frac_ge_half,
    }
}

fn collect_transition_pairs(
    curve: &Curve,
    inv_table: &[u32],
    q_mult: u64,
    stride: u64,
    sample_cap: usize,
) -> Vec<(&'static str, Vec<(u32, u32)>)> {
    let g = Point::Affine(curve.generator.0, curve.generator.1);
    let q = curve.mul(g, q_mult % curve.order);
    let q2 = curve.add(q, q);
    let q3 = curve.add(q2, q);
    let q5 = curve.add(q3, q2);

    let step_pt = curve.mul(g, stride % curve.order);
    let sample_n = if curve.p <= 16411 {
        (curve.order - 1) as usize
    } else {
        sample_cap
    };

    let mut add_q_x = Vec::with_capacity(sample_n);
    let mut dbl_x = Vec::with_capacity(sample_n);
    let mut add_q_y = Vec::with_capacity(sample_n);
    let mut step2_x = Vec::with_capacity(sample_n);
    let mut step3_x = Vec::with_capacity(sample_n);
    let mut step5_x = Vec::with_capacity(sample_n);

    let mut cur = curve.mul(g, 1);
    for _ in 0..sample_n {
        if let Point::Affine(xp, yp) = cur {
            if let Point::Affine(xq, yq) = curve.add_fast(cur, q, inv_table) {
                add_q_x.push((xp as u32, xq as u32));
                add_q_y.push((yp as u32, yq as u32));
            }
            if let Point::Affine(x2, _) = curve.add_fast(cur, cur, inv_table) {
                dbl_x.push((xp as u32, x2 as u32));
            }
            if let Point::Affine(xs2, _) = curve.add_fast(cur, q2, inv_table) {
                step2_x.push((xp as u32, xs2 as u32));
            }
            if let Point::Affine(xs3, _) = curve.add_fast(cur, q3, inv_table) {
                step3_x.push((xp as u32, xs3 as u32));
            }
            if let Point::Affine(xs5, _) = curve.add_fast(cur, q5, inv_table) {
                step5_x.push((xp as u32, xs5 as u32));
            }
        }
        cur = curve.add_fast(cur, step_pt, inv_table);
    }

    vec![
        ("add_q_x", add_q_x),
        ("dbl_x", dbl_x),
        ("add_q_y", add_q_y),
        ("step2_x", step2_x),
        ("step3_x", step3_x),
        ("step5_x", step5_x),
    ]
}

fn hash_cell_seed(base_seed: u64, p: u64, trans_idx: usize, char_idx: usize) -> u64 {
    let mut z = base_seed
        ^ p.wrapping_mul(0x9E37_79B9_7F4A_7C15)
        ^ ((trans_idx as u64 + 1).wrapping_mul(0xBF58_476D_1CE4_E5B9))
        ^ ((char_idx as u64 + 1).wrapping_mul(0x94D0_49BB_1331_11EB));
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z ^ (z >> 31)
}

fn json_cell(c: &CellResult) -> String {
    format!(
        concat!(
            "{{\"panel\":\"{}\",\"prime\":{},\"transition\":\"{}\",\"family\":\"{}\",",
            "\"base\":{},\"param\":{},\"label\":\"{}\",\"n_pairs\":{},",
            "\"r_signed\":{:.8},\"lambda_0\":{:.8},\"null_abs_mean\":{:.8},\"null_abs_std\":{:.8},",
            "\"z_folded\":{:.6},\"z_signed\":{:.6},\"p_perm\":{:.6},\"p_gauss\":{:.8e},\"p_gauss_bonf\":{:.8e},",
            "\"pgl2_mean_lambda\":{:.8},\"pgl2_stability\":{:.6},\"pgl2_frac_ge_half\":{:.4}}}"
        ),
        c.panel,
        c.prime,
        c.transition,
        c.family,
        c.base,
        c.param,
        c.label,
        c.n_pairs,
        c.r_signed,
        c.lambda_0,
        c.null_abs_mean,
        c.null_abs_std,
        c.z_folded,
        c.z_signed,
        c.p_perm,
        c.p_gauss,
        c.p_gauss_bonf,
        c.pgl2_mean_lambda,
        c.pgl2_stability,
        c.pgl2_frac_ge_half
    )
}

fn count_falsifier_hits(cells: &[CellResult]) -> (usize, Vec<String>) {
    use std::collections::BTreeMap;
    let mut hits_by_stat: BTreeMap<String, Vec<u64>> = BTreeMap::new();
    for c in cells {
        if c.prime >= 16411
            && c.z_signed.abs() >= 4.0
            && c.p_gauss_bonf < 0.05
            && c.pgl2_stability >= 0.50
        {
            let key = format!("{}:{}", c.label, c.transition);
            hits_by_stat.entry(key).or_default().push(c.prime);
        }
    }
    let mut replicated = Vec::new();
    for (k, mut ps) in hits_by_stat {
        ps.sort_unstable();
        ps.dedup();
        if ps.len() >= 2 {
            replicated.push(format!("{}@{:?}", k, ps));
        }
    }
    (replicated.len(), replicated)
}

fn median(vals: &mut [f64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    vals.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mid = vals.len() / 2;
    if vals.len() % 2 == 1 {
        vals[mid]
    } else {
        0.5 * (vals[mid - 1] + vals[mid])
    }
}

fn run_experiment(output_dir: PathBuf) {
    let t0 = Instant::now();
    fs::create_dir_all(&output_dir).expect("create output dir");

    let char_specs = build_char_specs();
    let m_tests = PRIMES.len() * char_specs.len() * 6;
    assert_eq!(m_tests, 888);

    let mut curve_records = Vec::new();
    let mut all_cells = Vec::new();
    let mut primary_cells = Vec::new();
    let mut aa_cells = Vec::new();
    let mut ctrl_inv_cells = Vec::new();
    let mut ctrl_frag_cells = Vec::new();

    for &p in &PRIMES {
        let inv_table = build_inv_table(p);
        let mobius_list = generate_mobius_transforms(p, N_MOBIUS, MOBIUS_SEED);

        // Precompute all 37 character tables for prime p.
        let char_tables: Vec<Vec<f64>> = char_specs
            .iter()
            .map(|spec| precompute_char_table(spec, p))
            .collect();

        let primary_curve = find_prime_order_curve(p, PRIMARY_B_START, None);
        let aa_curve = find_prime_order_curve(p, AA_B_START, Some(primary_curve.j_inv));
        assert_ne!(primary_curve.j_inv, aa_curve.j_inv);

        curve_records.push(format!(
            concat!(
                "{{\"prime\":{},",
                "\"primary\":{{\"a\":{},\"b\":{},\"order\":{},\"j_inv\":{},\"gx\":{},\"gy\":{}}},",
                "\"aa\":{{\"a\":{},\"b\":{},\"order\":{},\"j_inv\":{},\"gx\":{},\"gy\":{}}}}}"
            ),
            p,
            primary_curve.a,
            primary_curve.b,
            primary_curve.order,
            primary_curve.j_inv,
            primary_curve.generator.0,
            primary_curve.generator.1,
            aa_curve.a,
            aa_curve.b,
            aa_curve.order,
            aa_curve.j_inv,
            aa_curve.generator.0,
            aa_curve.generator.1,
        ));

        let primary_stride = if p <= 16411 { 1 } else { LARGE_STRIDE_PRIMARY };
        let aa_stride = if p <= 16411 { 1 } else { LARGE_STRIDE_AA };

        let primary_trans = collect_transition_pairs(
            &primary_curve,
            &inv_table,
            PRIMARY_Q_MULT,
            primary_stride,
            SAMPLE_CAP_LARGE,
        );
        let aa_trans = collect_transition_pairs(
            &aa_curve,
            &inv_table,
            AA_Q_MULT,
            aa_stride,
            SAMPLE_CAP_LARGE,
        );

        for (t_idx, (t_name, pairs)) in primary_trans.iter().enumerate() {
            for (c_idx, spec) in char_specs.iter().enumerate() {
                let res = evaluate_cell(
                    "primary",
                    p,
                    t_name,
                    spec,
                    &char_tables[c_idx],
                    pairs,
                    &mobius_list,
                    &inv_table,
                    hash_cell_seed(PERM_SEED ^ PRIMARY_SEED, p, t_idx, c_idx),
                    m_tests,
                );
                primary_cells.push(res.clone());
                all_cells.push(res);
            }
        }

        for (t_idx, (t_name, pairs)) in aa_trans.iter().enumerate() {
            for (c_idx, spec) in char_specs.iter().enumerate() {
                let res = evaluate_cell(
                    "aa",
                    p,
                    t_name,
                    spec,
                    &char_tables[c_idx],
                    pairs,
                    &mobius_list,
                    &inv_table,
                    hash_cell_seed(PERM_SEED ^ AA_SEED, p, t_idx, c_idx),
                    m_tests,
                );
                aa_cells.push(res.clone());
                all_cells.push(res);
            }
        }

        // Planted controls (size matches primary curve sample).
        let ctrl_n = if p <= 16411 {
            (p - 1) as usize
        } else {
            SAMPLE_CAP_LARGE
        };
        let mut crng = Rng::new(CONTROL_SEED ^ p.wrapping_mul(0xD6E8_FEB8_6659_FD93));
        let mut inv_pairs = Vec::with_capacity(ctrl_n);
        let mut frag_pairs = Vec::with_capacity(ctrl_n);
        for _ in 0..ctrl_n {
            let u = crng.gen_range(p);
            let v_inv = if crng.gen_f64() < 0.75 {
                u
            } else {
                crng.gen_range(p)
            };
            inv_pairs.push((u as u32, v_inv as u32));

            let x2 = u ^ 2;
            let v_frag = if x2 < p { x2 } else { u };
            frag_pairs.push((u as u32, v_frag as u32));
        }

        // Evaluate key characters on both planted controls.
        for (c_idx, spec) in char_specs.iter().enumerate() {
            let keep_inv = matches!(
                spec.label.as_str(),
                "popcount_parity"
                    | "digit_sum_b2_mod2"
                    | "digit_sum_b10_mod2"
                    | "low_digit_b2"
                    | "top_digit_b10"
            );
            if keep_inv {
                let res = evaluate_cell(
                    "planted_pgl2_inv",
                    p,
                    "synthetic_eq75",
                    spec,
                    &char_tables[c_idx],
                    &inv_pairs,
                    &mobius_list,
                    &inv_table,
                    hash_cell_seed(CONTROL_SEED, p, 100, c_idx),
                    m_tests,
                );
                ctrl_inv_cells.push(res.clone());
                all_cells.push(res);
            }
            let keep_frag = matches!(
                spec.label.as_str(),
                "popcount_parity" | "low_digit_b2" | "digit_sum_b2_mod2"
            );
            if keep_frag {
                let res = evaluate_cell(
                    "planted_fragile",
                    p,
                    "synthetic_xor2",
                    spec,
                    &char_tables[c_idx],
                    &frag_pairs,
                    &mobius_list,
                    &inv_table,
                    hash_cell_seed(CONTROL_SEED, p, 200, c_idx),
                    m_tests,
                );
                ctrl_frag_cells.push(res.clone());
                all_cells.push(res);
            }
        }
    }

    let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;

    let (primary_replicated_count, primary_replicated_list) = count_falsifier_hits(&primary_cells);
    let (aa_replicated_count, aa_replicated_list) = count_falsifier_hits(&aa_cells);

    let mut primary_abs_z: Vec<f64> = primary_cells.iter().map(|c| c.z_signed.abs()).collect();
    let mut aa_abs_z: Vec<f64> = aa_cells.iter().map(|c| c.z_signed.abs()).collect();
    let primary_median_abs_z = median(&mut primary_abs_z);
    let aa_median_abs_z = median(&mut aa_abs_z);

    let primary_max_z_cell = primary_cells
        .iter()
        .max_by(|a, b| a.z_signed.abs().partial_cmp(&b.z_signed.abs()).unwrap())
        .unwrap();
    let primary_max_lambda_cell = primary_cells
        .iter()
        .max_by(|a, b| a.lambda_0.partial_cmp(&b.lambda_0).unwrap())
        .unwrap();

    let ctrl_inv_min_lambda = ctrl_inv_cells
        .iter()
        .map(|c| c.lambda_0)
        .fold(f64::INFINITY, f64::min);
    let ctrl_inv_min_z = ctrl_inv_cells
        .iter()
        .map(|c| c.z_signed.abs())
        .fold(f64::INFINITY, f64::min);
    let ctrl_inv_min_stab = ctrl_inv_cells
        .iter()
        .map(|c| c.pgl2_stability)
        .fold(f64::INFINITY, f64::min);

    let ctrl_frag_low2: Vec<&CellResult> = ctrl_frag_cells
        .iter()
        .filter(|c| c.label == "low_digit_b2")
        .collect();
    let ctrl_frag_min_lambda = ctrl_frag_low2
        .iter()
        .map(|c| c.lambda_0)
        .fold(f64::INFINITY, f64::min);
    let ctrl_frag_max_stab = ctrl_frag_low2
        .iter()
        .map(|c| c.pgl2_stability)
        .fold(0.0f64, f64::max);

    let falsifier_triggered = primary_replicated_count > 0;
    let verdict = if falsifier_triggered {
        "FALSIFIED_SIGNAL_DETECTED"
    } else {
        "NULL_HELD"
    };

    // Write full results.json
    let results_path = output_dir.join("results.json");
    let mut rw = BufWriter::new(File::create(&results_path).expect("create results.json"));
    writeln!(rw, "{{").unwrap();
    writeln!(rw, "  \"experiment_id\": \"DIGIT-CHAR-CENSUS-20261222\",").unwrap();
    writeln!(rw, "  \"elapsed_ms\": {:.3},", elapsed_ms).unwrap();
    writeln!(rw, "  \"m_tests_primary\": {},", m_tests).unwrap();
    writeln!(rw, "  \"n_perm\": {},", N_PERM).unwrap();
    writeln!(rw, "  \"n_mobius\": {},", N_MOBIUS).unwrap();
    writeln!(rw, "  \"verdict\": \"{}\",", verdict).unwrap();
    writeln!(rw, "  \"curves\": [").unwrap();
    for (i, cr) in curve_records.iter().enumerate() {
        let comma = if i + 1 == curve_records.len() { "" } else { "," };
        writeln!(rw, "    {}{}", cr, comma).unwrap();
    }
    writeln!(rw, "  ],").unwrap();
    writeln!(rw, "  \"cells\": [").unwrap();
    for (i, cell) in all_cells.iter().enumerate() {
        let comma = if i + 1 == all_cells.len() { "" } else { "," };
        writeln!(rw, "    {}{}", json_cell(cell), comma).unwrap();
    }
    writeln!(rw, "  ]").unwrap();
    writeln!(rw, "}}").unwrap();
    rw.flush().unwrap();

    // Per-prime and per-family summaries
    let mut per_prime_json = Vec::new();
    for &p in &PRIMES {
        let sub: Vec<&CellResult> = primary_cells.iter().filter(|c| c.prime == p).collect();
        let mean_lam = sub.iter().map(|c| c.lambda_0).sum::<f64>() / (sub.len() as f64);
        let max_lam = sub.iter().map(|c| c.lambda_0).fold(0.0f64, f64::max);
        let max_abs_z = sub.iter().map(|c| c.z_signed.abs()).fold(0.0f64, f64::max);
        let mean_stab = sub.iter().map(|c| c.pgl2_stability).sum::<f64>() / (sub.len() as f64);
        let n_z4 = sub.iter().filter(|c| c.z_signed.abs() >= 4.0).count();
        let n_bonf = sub.iter().filter(|c| c.p_gauss_bonf < 0.05).count();
        per_prime_json.push(format!(
            concat!(
                "{{\"prime\":{},\"n_cells\":{},\"n_pairs\":{},\"mean_lambda\":{:.6},",
                "\"max_lambda\":{:.6},\"max_abs_z\":{:.4},\"mean_pgl2_stability\":{:.4},",
                "\"count_abs_z_ge_4\":{},\"count_bonf_lt_005\":{}}}"
            ),
            p,
            sub.len(),
            sub[0].n_pairs,
            mean_lam,
            max_lam,
            max_abs_z,
            mean_stab,
            n_z4,
            n_bonf
        ));
    }

    let families = [
        "digit_sum_mod_m",
        "popcount_parity",
        "top_digit_char",
        "low_digit_char",
        "weighted_alt_sum",
    ];
    let mut per_family_json = Vec::new();
    for &fam in &families {
        let sub: Vec<&CellResult> = primary_cells.iter().filter(|c| c.family == fam).collect();
        let mean_lam = sub.iter().map(|c| c.lambda_0).sum::<f64>() / (sub.len() as f64);
        let max_lam = sub.iter().map(|c| c.lambda_0).fold(0.0f64, f64::max);
        let max_abs_z = sub.iter().map(|c| c.z_signed.abs()).fold(0.0f64, f64::max);
        let mean_stab = sub.iter().map(|c| c.pgl2_stability).sum::<f64>() / (sub.len() as f64);
        per_family_json.push(format!(
            concat!(
                "{{\"family\":\"{}\",\"n_cells\":{},\"mean_lambda\":{:.6},",
                "\"max_lambda\":{:.6},\"max_abs_z\":{:.4},\"mean_pgl2_stability\":{:.4}}}"
            ),
            fam,
            sub.len(),
            mean_lam,
            max_lam,
            max_abs_z,
            mean_stab
        ));
    }

    // Write summary.json
    let summary_path = output_dir.join("summary.json");
    let mut sw = BufWriter::new(File::create(&summary_path).expect("create summary.json"));
    writeln!(sw, "{{").unwrap();
    writeln!(sw, "  \"experiment_id\": \"DIGIT-CHAR-CENSUS-20261222\",").unwrap();
    writeln!(sw, "  \"elapsed_ms\": {:.3},", elapsed_ms).unwrap();
    writeln!(sw, "  \"verdict\": \"{}\",", verdict).unwrap();
    writeln!(sw, "  \"m_tests_primary\": {},", m_tests).unwrap();
    writeln!(
        sw,
        "  \"primary_replicated_hits\": {},",
        primary_replicated_count
    )
    .unwrap();
    writeln!(
        sw,
        "  \"primary_replicated_list\": {:?},",
        primary_replicated_list
    )
    .unwrap();
    writeln!(sw, "  \"aa_replicated_hits\": {},", aa_replicated_count).unwrap();
    writeln!(sw, "  \"aa_replicated_list\": {:?},", aa_replicated_list).unwrap();
    writeln!(
        sw,
        "  \"primary_median_abs_z\": {:.4},",
        primary_median_abs_z
    )
    .unwrap();
    writeln!(sw, "  \"aa_median_abs_z\": {:.4},", aa_median_abs_z).unwrap();
    writeln!(
        sw,
        "  \"primary_max_z_cell\": {},",
        json_cell(primary_max_z_cell)
    )
    .unwrap();
    writeln!(
        sw,
        "  \"primary_max_lambda_cell\": {},",
        json_cell(primary_max_lambda_cell)
    )
    .unwrap();
    writeln!(
        sw,
        "  \"ctrl_pgl2_inv_min_lambda\": {:.6},",
        ctrl_inv_min_lambda
    )
    .unwrap();
    writeln!(sw, "  \"ctrl_pgl2_inv_min_abs_z\": {:.4},", ctrl_inv_min_z).unwrap();
    writeln!(
        sw,
        "  \"ctrl_pgl2_inv_min_stability\": {:.4},",
        ctrl_inv_min_stab
    )
    .unwrap();
    writeln!(
        sw,
        "  \"ctrl_fragile_low2_min_lambda\": {:.6},",
        ctrl_frag_min_lambda
    )
    .unwrap();
    writeln!(
        sw,
        "  \"ctrl_fragile_low2_max_stability\": {:.4},",
        ctrl_frag_max_stab
    )
    .unwrap();
    writeln!(sw, "  \"per_prime\": [{}],", per_prime_json.join(", ")).unwrap();
    writeln!(sw, "  \"per_family\": [{}]", per_family_json.join(", ")).unwrap();
    writeln!(sw, "}}").unwrap();
    sw.flush().unwrap();

    println!(
        "DIGIT-CHAR-CENSUS-20261222 verdict={} elapsed_ms={:.1} primary_hits={} aa_hits={} ctrl_inv_min_lambda={:.4} ctrl_inv_min_z={:.2} ctrl_inv_min_stab={:.4} ctrl_frag_min_lambda={:.4} ctrl_frag_max_stab={:.4}",
        verdict,
        elapsed_ms,
        primary_replicated_count,
        aa_replicated_count,
        ctrl_inv_min_lambda,
        ctrl_inv_min_z,
        ctrl_inv_min_stab,
        ctrl_frag_min_lambda,
        ctrl_frag_max_stab
    );
}

fn main() {
    let mut output_dir = PathBuf::from("../data");
    let args: Vec<String> = env::args().collect();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--output-dir" => {
                if i + 1 < args.len() {
                    output_dir = PathBuf::from(&args[i + 1]);
                    i += 1;
                }
            }
            "--help" | "-h" => {
                println!("Usage: digit_char_census [--output-dir DIR]");
                return;
            }
            other => {
                panic!("Unknown arg: {}", other);
            }
        }
        i += 1;
    }
    run_experiment(output_dir);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_primes_and_tonelli_shanks() {
        for &p in &PRIMES {
            assert!(is_prime(p));
            let s = sqrt_mod(4, p).unwrap();
            assert_eq!(mul_mod(s, s, p), 4);
            let s2 = sqrt_mod(2, p);
            if legendre(2, p) == 1 {
                let r = s2.unwrap();
                assert_eq!(mul_mod(r, r, p), 2);
            } else {
                assert!(s2.is_none());
            }
        }
    }

    #[test]
    fn test_inv_table_exact() {
        for &p in &[4099u64, 16411u64] {
            let tbl = build_inv_table(p);
            for x in 1..p {
                assert_eq!(mul_mod(x, tbl[x as usize] as u64, p), 1);
            }
        }
    }

    #[test]
    fn test_curve_selection_disjoint_prime_order() {
        for &p in &[4099u64, 16411u64] {
            let c1 = find_prime_order_curve(p, PRIMARY_B_START, None);
            let c2 = find_prime_order_curve(p, AA_B_START, Some(c1.j_inv));
            assert!(is_prime(c1.order));
            assert!(is_prime(c2.order));
            assert_ne!(c1.j_inv, c2.j_inv);
            let g1 = Point::Affine(c1.generator.0, c1.generator.1);
            assert_eq!(c1.mul(g1, c1.order), Point::Inf);
        }
    }

    #[test]
    fn test_digit_helpers() {
        assert_eq!(digit_sum(0, 10), 0);
        assert_eq!(digit_sum(1234, 10), 10);
        assert_eq!(digit_sum(0b10110, 2), 3);
        assert_eq!(top_digit(0, 10), 0);
        assert_eq!(top_digit(987, 10), 9);
        assert_eq!(top_digit(0xAB3, 16), 0xA);
        // Alternating base-10 digit sum mod 11 matches x mod 11.
        for x in 0..500u64 {
            assert_eq!(alt_digit_sum_mod(x, 10), x % 11);
            assert_eq!(alt_digit_sum_mod(x, 2), x % 3);
        }
    }

    #[test]
    fn test_erfc_known_values() {
        assert!((erfc_abs(0.0) - 1.0).abs() < 1e-6);
        assert!((erfc_abs(1.959964 / 2.0f64.sqrt()) - 0.05).abs() < 1e-4);
        assert!(erfc_abs(4.0 / 2.0f64.sqrt()) < 1e-4);
        assert!(erfc_abs(10.0) < 1e-20);
    }

    #[test]
    fn test_char_spec_count() {
        let specs = build_char_specs();
        assert_eq!(specs.len(), 37);
    }
}
