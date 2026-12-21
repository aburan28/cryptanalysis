#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::env;
use std::fmt::Write as FmtWrite;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::thread;
use std::time::{Duration, Instant};

const ROOT_SEED: u64 = 2026122002;
const MSOLVE_BIN: &str = "/home/adamburan/.local/bin/msolve";
const MSOLVE_TIMEOUT_SECS: u64 = 30;
const PRIMES_GB: [u64; 3] = [12289, 786433, 5767169];
const PRIMES_RANK: [u64; 2] = [12289, 786433];
const GB_SIZES: [usize; 3] = [8, 16, 32];
const GB_TARGETS_PER_CELL: usize = 2;
const RANK_TOTAL_SIZES: [usize; 2] = [64, 128];
const RANK_SEEDS_PER_CELL: usize = 10;

// -------------------- Deterministic PRNG --------------------

#[derive(Clone, Debug)]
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

    fn next_range(&mut self, bound: u64) -> u64 {
        if bound <= 1 {
            return 0;
        }
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }
}

// -------------------- Prime Field Arithmetic --------------------

#[derive(Clone, Copy, Default, Debug)]
struct OpCounter {
    muls: u64,
    invs: u64,
    group_ops: u64,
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
fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

#[inline]
fn fp_mul_c(a: u64, b: u64, p: u64, c: &mut OpCounter) -> u64 {
    c.muls += 1;
    fp_mul(a, b, p)
}

fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = fp_mul(res, base, p);
        }
        base = fp_mul(base, base, p);
        exp >>= 1;
    }
    res
}

fn fp_inv(a: u64, p: u64) -> Option<u64> {
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut newt: i128 = 1;
    let mut r: i128 = p as i128;
    let mut newr: i128 = (a % p) as i128;
    while newr != 0 {
        let q = r / newr;
        let tmp_t = t - q * newt;
        t = newt;
        newt = tmp_t;
        let tmp_r = r - q * newr;
        r = newr;
        newr = tmp_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += p as i128;
    }
    Some(t as u64)
}

fn fp_inv_c(a: u64, p: u64, c: &mut OpCounter) -> Option<u64> {
    c.invs += 1;
    // Charge standard log2(p) squarings + half multiplications equivalent or track separately.
    // Here we keep invs separate and also add 0 to muls so muls & invs are never conflated.
    fp_inv(a, p)
}

fn legendre(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = fp_pow(a, (p - 1) / 2, p);
    if r == 1 { 1 } else { -1 }
}

fn fp_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fp_pow(n, (p + 1) / 4, p));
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
    let mut c = fp_pow(z, q, p);
    let mut t = fp_pow(n, q, p);
    let mut r = fp_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = fp_mul(t, t, p);
        while t2 != 1 {
            t2 = fp_mul(t2, t2, p);
            i += 1;
        }
        let b = fp_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = fp_mul(b, b, p);
        t = fp_mul(t, c, p);
        r = fp_mul(r, b, p);
    }
    Some(r)
}

fn is_prime_u64(n: u64) -> bool {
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
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = fp_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = fp_mul(x, x, n);
            if x == n - 1 {
                witness = false;
                break;
            }
        }
        if witness {
            return false;
        }
    }
    true
}

// -------------------- Elliptic Curve E: y^2 = x^3 + a*x + b --------------------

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
    order: u64,
}

impl Curve {
    fn rhs(&self, x: u64) -> u64 {
        let x2 = fp_mul(x, x, self.p);
        let x3 = fp_mul(x2, x, self.p);
        let ax = fp_mul(self.a, x, self.p);
        fp_add(fp_add(x3, ax, self.p), self.b, self.p)
    }

    fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => fp_mul(y, y, self.p) == self.rhs(x),
        }
    }

    fn lift_x_canonical(&self, x: u64) -> Option<Point> {
        let r = self.rhs(x);
        let y = fp_sqrt(r, self.p)?;
        let yc = y.min(fp_neg(y, self.p));
        Some(Point::Affine(x, yc))
    }

    fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(x, fp_neg(y, self.p)),
        }
    }

    fn add(&self, p1: Point, p2: Point) -> Point {
        let mut dummy = OpCounter::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    fn add_counted(&self, p1: Point, p2: Point, c: &mut OpCounter) -> Point {
        c.group_ops += 1;
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if fp_add(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    let x1_2 = fp_mul_c(x1, x1, p, c);
                    let num = fp_add(fp_mul_c(3, x1_2, p, c), self.a, p);
                    let den = fp_add(y1, y1, p);
                    let inv_den = match fp_inv_c(den, p, c) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = fp_mul_c(num, inv_den, p, c);
                    let lam2 = fp_mul_c(lam, lam, p, c);
                    let x3 = fp_sub(fp_sub(lam2, x1, p), x2, p);
                    let y3 = fp_sub(fp_mul_c(lam, fp_sub(x1, x3, p), p, c), y1, p);
                    Point::Affine(x3, y3)
                } else {
                    let num = fp_sub(y2, y1, p);
                    let den = fp_sub(x2, x1, p);
                    let inv_den = fp_inv_c(den, p, c).expect("x1 != x2");
                    let lam = fp_mul_c(num, inv_den, p, c);
                    let lam2 = fp_mul_c(lam, lam, p, c);
                    let x3 = fp_sub(fp_sub(lam2, x1, p), x2, p);
                    let y3 = fp_sub(fp_mul_c(lam, fp_sub(x1, x3, p), p, c), y1, p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    fn scalar_mul(&self, mut pt: Point, mut k: u64) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        acc
    }

    fn count_points(p: u64, a: u64, b: u64) -> u64 {
        let mut total: i64 = (p as i64) + 1;
        let tmp = Curve { p, a, b, order: 0 };
        for x in 0..p {
            total += legendre(tmp.rhs(x), p) as i64;
        }
        total as u64
    }

    fn select_ordinary(p: u64, require_prime_order: bool) -> Curve {
        let a = 3u64;
        let a3 = fp_mul(fp_mul(a, a, p), a, p);
        let four_a3 = fp_mul(4, a3, p);
        for b in 1..p {
            let b2 = fp_mul(b, b, p);
            let disc = fp_add(four_a3, fp_mul(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            if require_prime_order {
                let ord = Curve::count_points(p, a, b);
                if ord != p && is_prime_u64(ord) {
                    return Curve { p, a, b, order: ord };
                }
            } else {
                // For p = 5767169 (Part 1 only), pick smallest nonsingular B >= 1 with j != 0, 1728.
                return Curve { p, a, b, order: 0 };
            }
        }
        panic!("no ordinary curve found for p={p}");
    }

    fn find_generator(&self) -> Point {
        assert!(self.order > 0 && is_prime_u64(self.order));
        for x in 1..self.p {
            if let Some(pt) = self.lift_x_canonical(x) {
                if pt != Point::Inf && self.scalar_mul(pt, self.order) == Point::Inf {
                    return pt;
                }
            }
        }
        panic!("no generator found");
    }

    /// Exact Semaev S_3(x1, x2, x3) mod p.
    fn eval_s3(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.p;
        let dx = fp_sub(x1, x2, p);
        let dx2 = fp_mul(dx, dx, p);
        let x3_2 = fp_mul(x3, x3, p);
        let term2 = fp_mul(dx2, x3_2, p);

        let sum = fp_add(x1, x2, p);
        let prod = fp_mul(x1, x2, p);
        let inner = fp_add(fp_mul(sum, fp_add(prod, self.a, p), p), fp_mul(2, self.b, p), p);
        let term1 = fp_mul(fp_mul(2, inner, p), x3, p);

        let pm = fp_sub(prod, self.a, p);
        let term0 = fp_sub(fp_mul(pm, pm, p), fp_mul(fp_mul(4, self.b, p), sum, p), p);

        fp_add(fp_sub(term2, term1, p), term0, p)
    }

    /// Format S_3(x1, x2, xt) as an expanded polynomial in x1, x2 over F_p for msolve.
    fn s3_poly_string(&self, xt: u64) -> String {
        let p = self.p;
        // S_3(x1, x2, xt) =
        //   (x1^2 - 2 x1 x2 + x2^2) * xt^2
        //   - 2*xt * (x1^2 x2 + x1 x2^2 + A x1 + A x2 + 2 B)
        //   + (x1^2 x2^2 - 2 A x1 x2 + A^2 - 4 B x1 - 4 B x2)
        let xt2 = fp_mul(xt, xt, p);
        let two_xt = fp_mul(2, xt, p);
        let c_x1x2_sq = 1u64; // x1^2*x2^2
        let c_x1sq_x2 = fp_neg(two_xt, p);
        let c_x1_x2sq = fp_neg(two_xt, p);
        let c_x1sq = xt2;
        let c_x2sq = xt2;
        let c_x1x2 = fp_sub(fp_neg(fp_mul(2, xt2, p), p), fp_mul(2, self.a, p), p);
        let lin = fp_neg(
            fp_add(fp_mul(two_xt, self.a, p), fp_mul(4, self.b, p), p),
            p,
        );
        let c_x1 = lin;
        let c_x2 = lin;
        let c_const = fp_sub(
            fp_mul(self.a, self.a, p),
            fp_mul(fp_mul(4, self.b, p), xt, p),
            p,
        );

        let terms = [
            (c_x1x2_sq, "x1^2*x2^2"),
            (c_x1sq_x2, "x1^2*x2"),
            (c_x1_x2sq, "x1*x2^2"),
            (c_x1sq, "x1^2"),
            (c_x2sq, "x2^2"),
            (c_x1x2, "x1*x2"),
            (c_x1, "x1"),
            (c_x2, "x2"),
            (c_const, ""),
        ];
        format_terms(&terms)
    }
}

fn format_terms(terms: &[(u64, &str)]) -> String {
    let mut parts = Vec::new();
    for &(coeff, mon) in terms {
        if coeff == 0 {
            continue;
        }
        if mon.is_empty() {
            parts.push(format!("{coeff}"));
        } else if coeff == 1 {
            parts.push(mon.to_string());
        } else {
            parts.push(format!("{coeff}*{mon}"));
        }
    }
    if parts.is_empty() {
        "0".to_string()
    } else {
        parts.join(" + ")
    }
}

// -------------------- Roots of Unity & Mobius Maps --------------------

fn primitive_root_of_unity(p: u64, n: usize) -> u64 {
    assert!((p - 1).is_multiple_of(n as u64));
    let exp = (p - 1) / (n as u64);
    for g in 2..p {
        let z = fp_pow(g, exp, p);
        if fp_pow(z, (n / 2) as u64, p) == p - 1 {
            return z;
        }
    }
    panic!("no primitive {n}-th root of unity mod {p}");
}

fn mu_elements(p: u64, n: usize) -> Vec<u64> {
    let z = primitive_root_of_unity(p, n);
    let mut out = Vec::with_capacity(n);
    let mut cur = 1u64;
    for _ in 0..n {
        out.push(cur);
        cur = fp_mul(cur, z, p);
    }
    out
}

#[derive(Clone, Copy, Debug)]
struct Mobius {
    a: u64,
    b: u64,
    c: u64,
    d: u64,
}

impl Mobius {
    fn det(&self, p: u64) -> u64 {
        fp_sub(fp_mul(self.a, self.d, p), fp_mul(self.b, self.c, p), p)
    }

    fn eval(&self, u: u64, p: u64) -> Option<u64> {
        let den = fp_add(fp_mul(self.c, u, p), self.d, p);
        let inv = fp_inv(den, p)?;
        let num = fp_add(fp_mul(self.a, u, p), self.b, p);
        Some(fp_mul(num, inv, p))
    }

    #[cfg(test)]
    fn inv_eval(&self, x: u64, p: u64) -> Option<u64> {
        let den = fp_add(fp_mul(fp_neg(self.c, p), x, p), self.a, p);
        let inv = fp_inv(den, p)?;
        let num = fp_sub(fp_mul(self.d, x, p), self.b, p);
        Some(fp_mul(num, inv, p))
    }

    fn image_of_mu(&self, mu: &[u64], p: u64) -> Option<Vec<u64>> {
        let mut out = Vec::with_capacity(mu.len());
        for &u in mu {
            out.push(self.eval(u, p)?);
        }
        Some(out)
    }
}

fn count_curve_x(curve: &Curve, xs: &[u64]) -> usize {
    xs.iter().filter(|&&x| curve.lift_x_canonical(x).is_some()).count()
}

fn select_kummer_coset(curve: &Curve, n: usize) -> (u64, Vec<u64>) {
    let mu = mu_elements(curve.p, n);
    for c0 in 1..curve.p {
        let v: Vec<u64> = mu.iter().map(|&u| fp_mul(c0, u, curve.p)).collect();
        if count_curve_x(curve, &v) >= 3 {
            return (c0, v);
        }
    }
    panic!("no valid Kummer coset");
}

fn sample_mobius_conjugates(
    curve: &Curve,
    n: usize,
    count: usize,
    rng: &mut SplitMix64,
    require_disjoint: bool,
) -> Vec<(Mobius, Vec<u64>)> {
    let mu = mu_elements(curve.p, n);
    let mut used: HashSet<u64> = HashSet::new();
    let mut res = Vec::with_capacity(count);
    while res.len() < count {
        let a = 1 + rng.next_range(curve.p - 1);
        let b = 1 + rng.next_range(curve.p - 1);
        let c = 1 + rng.next_range(curve.p - 1);
        let d = 1 + rng.next_range(curve.p - 1);
        let m = Mobius { a, b, c, d };
        if m.det(curve.p) == 0 {
            continue;
        }
        let img = match m.image_of_mu(&mu, curve.p) {
            Some(v) => v,
            None => continue,
        };
        if count_curve_x(curve, &img) < 3 {
            continue;
        }
        if require_disjoint && img.iter().any(|x| used.contains(x)) {
            continue;
        }
        if require_disjoint {
            for &x in &img {
                used.insert(x);
            }
        }
        res.push((m, img));
    }
    res
}

fn sample_random_set(curve: &Curve, n: usize, rng: &mut SplitMix64) -> Vec<u64> {
    loop {
        let mut set = HashSet::with_capacity(n);
        let mut v = Vec::with_capacity(n);
        while v.len() < n {
            let x = rng.next_range(curve.p);
            if set.insert(x) {
                v.push(x);
            }
        }
        if count_curve_x(curve, &v) >= 3 {
            return v;
        }
    }
}

fn vanishing_poly_coeffs(xs: &[u64], p: u64) -> Vec<u64> {
    // Returns coefficients c[0..=n] for sum c[k] x^k = prod_{v in xs} (x - v).
    let mut coeffs = vec![1u64];
    for &v in xs {
        let neg_v = fp_neg(v, p);
        let mut next = vec![0u64; coeffs.len() + 1];
        for (i, &ci) in coeffs.iter().enumerate() {
            next[i] = fp_add(next[i], fp_mul(ci, neg_v, p), p);
            next[i + 1] = fp_add(next[i + 1], ci, p);
        }
        coeffs = next;
    }
    coeffs
}

fn format_univariate_poly(coeffs: &[u64], var: &str) -> String {
    let mut parts = Vec::new();
    for (deg, &c) in coeffs.iter().enumerate().rev() {
        if c == 0 {
            continue;
        }
        let term = match deg {
            0 => format!("{c}"),
            1 => {
                if c == 1 {
                    var.to_string()
                } else {
                    format!("{c}*{var}")
                }
            }
            d => {
                if c == 1 {
                    format!("{var}^{d}")
                } else {
                    format!("{c}*{var}^{d}")
                }
            }
        };
        parts.push(term);
    }
    if parts.is_empty() {
        "0".to_string()
    } else {
        parts.join(" + ")
    }
}

// -------------------- Part 1: msolve Systems & Parser --------------------

fn build_kummer_msolve(curve: &Curve, n: usize, c0: u64, xt: u64) -> String {
    let t = n.trailing_zeros() as usize;
    assert_eq!(1usize << t, n);
    let mut vars = Vec::new();
    let mut eqs = Vec::new();
    let c0_pow = fp_pow(c0, n as u64, curve.p);
    let neg_c0_pow = fp_neg(c0_pow, curve.p);

    for idx in 1..=2 {
        vars.push(format!("x{idx}"));
        for k in 1..t {
            vars.push(format!("s{idx}_{k}"));
        }
        let mut prev = format!("x{idx}");
        for k in 1..t {
            let cur = format!("s{idx}_{k}");
            eqs.push(format!("{cur} - {prev}^2"));
            prev = cur;
        }
        eqs.push(format!("{prev}^2 + {neg_c0_pow}"));
    }
    eqs.push(curve.s3_poly_string(xt));

    format!("{}\n{}\n{}\n", vars.join(", "), curve.p, eqs.join(",\n"))
}

fn build_mobius_msolve(curve: &Curve, n: usize, m: Mobius, xt: u64) -> String {
    let t = n.trailing_zeros() as usize;
    assert_eq!(1usize << t, n);
    let p = curve.p;
    let mut vars = Vec::new();
    let mut eqs = Vec::new();
    let neg_a = fp_neg(m.a, p);
    let neg_b = fp_neg(m.b, p);
    let neg_one = fp_neg(1, p);

    for idx in 1..=2 {
        vars.push(format!("x{idx}"));
        vars.push(format!("u{idx}"));
        for k in 1..t {
            vars.push(format!("w{idx}_{k}"));
        }
        // (c u + d) x - (a u + b) = c*u*x + d*x + (-a)*u + (-b) = 0
        let ux = format!("u{idx}*x{idx}");
        let xvar = format!("x{idx}");
        let uvar = format!("u{idx}");
        let lin_terms = [
            (m.c, ux.as_str()),
            (m.d, xvar.as_str()),
            (neg_a, uvar.as_str()),
            (neg_b, ""),
        ];
        eqs.push(format_terms(&lin_terms));

        let mut prev = format!("u{idx}");
        for k in 1..t {
            let cur = format!("w{idx}_{k}");
            eqs.push(format!("{cur} - {prev}^2"));
            prev = cur;
        }
        eqs.push(format!("{prev}^2 + {neg_one}"));
    }
    eqs.push(curve.s3_poly_string(xt));

    format!("{}\n{}\n{}\n", vars.join(", "), p, eqs.join(",\n"))
}

fn build_random_msolve(curve: &Curve, xs: &[u64], xt: u64) -> String {
    let coeffs = vanishing_poly_coeffs(xs, curve.p);
    let p1 = format_univariate_poly(&coeffs, "x1");
    let p2 = format_univariate_poly(&coeffs, "x2");
    let s3 = curve.s3_poly_string(xt);
    format!("x1, x2\n{}\n{},\n{},\n{}\n", curve.p, p1, p2, s3)
}

#[derive(Clone, Debug, Default)]
struct FirstGbStats {
    max_cols: usize,
    max_rows: usize,
    solving_deg: usize,
    rounds: usize,
}

fn parse_first_gb_stderr(stderr: &str) -> Option<FirstGbStats> {
    let mut in_table = false;
    let mut seen_sep_after_header = false;
    let mut stats = FirstGbStats::default();

    for line in stderr.lines() {
        let trimmed = line.trim();
        if !in_table {
            if trimmed.starts_with("deg") && trimmed.contains("pairs") && trimmed.contains("mat") {
                in_table = true;
                seen_sep_after_header = false;
            }
            continue;
        }
        if trimmed.starts_with("----") {
            if !seen_sep_after_header {
                seen_sep_after_header = true;
                continue;
            } else {
                // End of first Gröbner basis computation!
                break;
            }
        }
        if !seen_sep_after_header || trimmed.is_empty() {
            continue;
        }
        // Parse line like:
        // "  2       1       1       5 x 6          43.33%        1 new       0 zero         0.00 | 0.00"
        let tokens: Vec<&str> = trimmed.split_whitespace().collect();
        if tokens.len() < 6 {
            continue;
        }
        if let Ok(deg) = tokens[0].parse::<usize>() {
            // Find "x" token separating rows and cols
            if let Some(xpos) = tokens.iter().position(|&tok| tok == "x") {
                if xpos >= 1 && xpos + 1 < tokens.len() {
                    if let (Ok(rows), Ok(cols)) = (
                        tokens[xpos - 1].parse::<usize>(),
                        tokens[xpos + 1].parse::<usize>(),
                    ) {
                        stats.rounds += 1;
                        if deg > stats.solving_deg {
                            stats.solving_deg = deg;
                        }
                        if rows > stats.max_rows {
                            stats.max_rows = rows;
                        }
                        if cols > stats.max_cols {
                            stats.max_cols = cols;
                        }
                    }
                }
            }
        }
    }

    if stats.rounds > 0 { Some(stats) } else { None }
}

fn parse_msolve_sol_count(out_text: &str) -> Option<usize> {
    // msolve output format over F_p:
    //   [-1]:  -> 0 solutions
    //   [0, [p, nvars, deg, ...]]: -> dim 0, `deg` solutions in F_p_bar
    let compact: String = out_text.chars().filter(|c| !c.is_whitespace()).collect();
    if compact.starts_with("[-1]") {
        return Some(0);
    }
    if let Some(rest) = compact.strip_prefix("[0,[") {
        let parts: Vec<&str> = rest.split(',').collect();
        if parts.len() >= 3 {
            return parts[2].parse::<usize>().ok();
        }
    }
    None
}

#[derive(Clone, Debug)]
struct GbCellResult {
    p: u64,
    n: usize,
    arm: String,
    target_idx: usize,
    xt: u64,
    gt_count: usize,
    msolve_sol_count: Option<usize>,
    bijection_ok: bool,
    censored: bool,
    first_gb_max_cols: usize,
    first_gb_max_rows: usize,
    first_gb_solving_deg: usize,
    first_gb_rounds: usize,
    wall_ms: u64,
}

fn run_msolve_case(
    sys_text: &str,
    tmp_dir: &Path,
    tag: &str,
    timeout_secs: u64,
) -> (bool, Option<FirstGbStats>, Option<usize>, u64) {
    let in_path = tmp_dir.join(format!("{tag}.ms"));
    let out_path = tmp_dir.join(format!("{tag}.out"));
    fs::write(&in_path, sys_text).expect("write msolve input");
    let _ = fs::remove_file(&out_path);

    let start = Instant::now();
    let mut child = Command::new(MSOLVE_BIN)
        .args(["-v", "2", "-t", "1", "-f"])
        .arg(&in_path)
        .arg("-o")
        .arg(&out_path)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn msolve");

    let timeout = Duration::from_secs(timeout_secs);
    let mut censored = false;
    loop {
        match child.try_wait().expect("try_wait msolve") {
            Some(_) => break,
            None => {
                if start.elapsed() >= timeout {
                    let _ = child.kill();
                    censored = true;
                    break;
                }
                thread::sleep(Duration::from_millis(10));
            }
        }
    }
    let output = child.wait_with_output().expect("collect msolve output");
    let wall_ms = start.elapsed().as_millis() as u64;
    let stderr = String::from_utf8_lossy(&output.stderr);
    let gb = parse_first_gb_stderr(&stderr);
    let sol_count = if !censored && out_path.exists() {
        fs::read_to_string(&out_path)
            .ok()
            .and_then(|s| parse_msolve_sol_count(&s))
    } else {
        None
    };
    let _ = fs::remove_file(&in_path);
    let _ = fs::remove_file(&out_path);
    (censored, gb, sol_count, wall_ms)
}

fn exhaustive_s3_count(curve: &Curve, v: &[u64], xt: u64) -> usize {
    let mut cnt = 0usize;
    for &x1 in v {
        for &x2 in v {
            if curve.eval_s3(x1, x2, xt) == 0 {
                cnt += 1;
            }
        }
    }
    cnt
}

fn pick_planted_targets(curve: &Curve, v: &[u64], count: usize, rng: &mut SplitMix64) -> Vec<u64> {
    let pts: Vec<Point> = v
        .iter()
        .filter_map(|&x| curve.lift_x_canonical(x))
        .collect();
    assert!(pts.len() >= 2, "factor base must have >= 2 curve points");
    let mut targets = Vec::with_capacity(count);
    let mut seen = HashSet::new();
    let mut attempts = 0usize;
    while targets.len() < count && attempts < 10_000 {
        attempts += 1;
        let i = rng.next_range(pts.len() as u64) as usize;
        let j = rng.next_range(pts.len() as u64) as usize;
        if i == j {
            continue;
        }
        let use_neg = (rng.next_u64() & 1) == 1;
        let p2 = if use_neg { curve.neg(pts[j]) } else { pts[j] };
        let sum = curve.add(pts[i], p2);
        if let Point::Affine(xt, _) = sum {
            if seen.insert(xt) {
                targets.push(xt);
            }
        }
    }
    assert_eq!(targets.len(), count, "could not plant enough distinct targets");
    targets
}

// -------------------- Part 2: MITM Pair-Table & Exact Rank mod n --------------------

struct ModElim {
    modulus: u64,
    pivots: HashMap<usize, Vec<u64>>,
}

impl ModElim {
    fn new(modulus: u64) -> Self {
        Self {
            modulus,
            pivots: HashMap::new(),
        }
    }

    fn insert_row(&mut self, mut row: Vec<u64>) -> bool {
        let n = self.modulus;
        for col in 0..row.len() {
            let val = row[col] % n;
            row[col] = val;
            if val == 0 {
                continue;
            }
            if let Some(piv) = self.pivots.get(&col) {
                // piv[col] == 1
                let factor = val;
                for (r_j, &p_j) in row.iter_mut().zip(piv.iter()).skip(col) {
                    if p_j != 0 {
                        *r_j = fp_sub(*r_j, fp_mul(factor, p_j, n), n);
                    }
                }
            } else {
                let inv = fp_inv(val, n).expect("prime modulus");
                for r_j in row.iter_mut().skip(col) {
                    if *r_j != 0 {
                        *r_j = fp_mul(*r_j, inv, n);
                    }
                }
                self.pivots.insert(col, row);
                return true;
            }
        }
        false
    }

    fn rank(&self) -> usize {
        self.pivots.len()
    }
}

#[derive(Clone, Debug)]
struct RankSeedResult {
    p: u64,
    total_size: usize,
    arm: String,
    fb_size: usize,
    relations_total: usize,
    independent_rank: usize,
    invalid_relations: usize,
    charged_muls: u64,
    charged_invs: u64,
    charged_gops: u64,
    rank_per_1e6_muls: f64,
    rank_per_1e6_gops: f64,
}

struct RankTrialCtx<'a> {
    curve: &'a Curve,
    gen: Point,
    total_size: usize,
    trials: usize,
    target_k: u64,
    walk_seed: u64,
}

fn run_mitm_rank_trial(ctx: &RankTrialCtx<'_>, arm: &str, v_xs: &[u64]) -> RankSeedResult {
    let curve = ctx.curve;
    let gen = ctx.gen;
    let total_size = ctx.total_size;
    let trials = ctx.trials;
    let target_k = ctx.target_k;
    let walk_seed = ctx.walk_seed;
    let n = curve.order;
    let q_pt = curve.scalar_mul(gen, target_k);
    let mut counter = OpCounter::default();

    // Canonical factor base F = { P in E(F_p)/{+-1} : x(P) in v_xs }.
    let mut fb_seen = HashSet::new();
    let mut fb: Vec<Point> = Vec::new();
    for &x in v_xs {
        if fb_seen.insert(x) {
            if let Some(pt) = curve.lift_x_canonical(x) {
                fb.push(pt);
            }
        }
    }
    let fb_size = fb.len();

    // Build MITM pair table: x -> list of (i, j, sign_j, y_sum)
    // where P_i + sign_j * P_j = (x, y_sum).
    let mut table: HashMap<u64, Vec<(usize, usize, i8, u64)>> =
        HashMap::with_capacity(fb_size * fb_size);
    for i in 0..fb_size {
        for j in i..fb_size {
            let sum = curve.add_counted(fb[i], fb[j], &mut counter);
            if let Point::Affine(sx, sy) = sum {
                table.entry(sx).or_default().push((i, j, 1, sy));
            }
            if i < j {
                let diff = curve.add_counted(fb[i], curve.neg(fb[j]), &mut counter);
                if let Point::Affine(dx, dy) = diff {
                    table.entry(dx).or_default().push((i, j, -1, dy));
                }
            }
        }
    }

    // Build 32-entry r-adding walk table (identical walk seed across arms for matched comparison).
    let mut wrng = SplitMix64::new(walk_seed);
    let mut step_pts = Vec::with_capacity(32);
    let mut step_a = Vec::with_capacity(32);
    let mut step_b = Vec::with_capacity(32);
    for _ in 0..32 {
        let a_s = 1 + wrng.next_range(n - 1);
        let b_s = 1 + wrng.next_range(n - 1);
        let pt = curve.add_counted(
            curve.scalar_mul(gen, a_s),
            curve.scalar_mul(q_pt, b_s),
            &mut counter,
        );
        step_pts.push(pt);
        step_a.push(a_s);
        step_b.push(b_s);
    }

    let mut cur_a = 1 + wrng.next_range(n - 1);
    let mut cur_b = 1 + wrng.next_range(n - 1);
    let mut cur_pt = curve.add_counted(
        curve.scalar_mul(gen, cur_a),
        curve.scalar_mul(q_pt, cur_b),
        &mut counter,
    );

    let mut elim = ModElim::new(n);
    let mut relations_total = 0usize;
    let mut invalid_relations = 0usize;

    for _ in 0..trials {
        let idx = match cur_pt {
            Point::Inf => 0usize,
            Point::Affine(x, _) => (x % 32) as usize,
        };
        cur_pt = curve.add_counted(cur_pt, step_pts[idx], &mut counter);
        cur_a = fp_add(cur_a, step_a[idx], n);
        cur_b = fp_add(cur_b, step_b[idx], n);

        if let Point::Affine(rx, ry) = cur_pt {
            if let Some(entries) = table.get(&rx) {
                for &(i, j, sign_j, sy) in entries {
                    let eps: i8 = if ry == sy {
                        1
                    } else if ry == fp_neg(sy, curve.p) {
                        -1
                    } else {
                        continue;
                    };
                    relations_total += 1;

                    // Relation: eps * (P_i + sign_j * P_j) = cur_a * G + cur_b * Q
                    // Exactness check (uncounted):
                    let rhs = {
                        let base = if sign_j == 1 {
                            curve.add(fb[i], fb[j])
                        } else {
                            curve.add(fb[i], curve.neg(fb[j]))
                        };
                        if eps == 1 { base } else { curve.neg(base) }
                    };
                    let lhs = curve.add(curve.scalar_mul(gen, cur_a), curve.scalar_mul(q_pt, cur_b));
                    if lhs != rhs {
                        invalid_relations += 1;
                    }

                    // Row over Z/nZ for unknowns (P_0..P_{fb_size-1}, Q):
                    let mut row = vec![0u64; fb_size + 1];
                    let add_coeff = |slot: &mut u64, delta: i8| {
                        let d = if delta >= 0 {
                            delta as u64
                        } else {
                            n - ((-delta) as u64)
                        };
                        *slot = fp_add(*slot, d, n);
                    };
                    add_coeff(&mut row[i], eps);
                    add_coeff(&mut row[j], eps * sign_j);
                    row[fb_size] = fp_neg(cur_b, n);
                    elim.insert_row(row);
                    break;
                }
            }
        }
    }

    let independent_rank = elim.rank();
    let rank_per_1e6_muls = if counter.muls > 0 {
        (independent_rank as f64) * 1e6 / (counter.muls as f64)
    } else {
        0.0
    };
    let rank_per_1e6_gops = if counter.group_ops > 0 {
        (independent_rank as f64) * 1e6 / (counter.group_ops as f64)
    } else {
        0.0
    };

    RankSeedResult {
        p: curve.p,
        total_size,
        arm: arm.to_string(),
        fb_size,
        relations_total,
        independent_rank,
        invalid_relations,
        charged_muls: counter.muls,
        charged_invs: counter.invs,
        charged_gops: counter.group_ops,
        rank_per_1e6_muls,
        rank_per_1e6_gops,
    }
}

// -------------------- Full Study Driver --------------------

fn mean_f64(xs: &[f64]) -> f64 {
    if xs.is_empty() {
        0.0
    } else {
        xs.iter().sum::<f64>() / (xs.len() as f64)
    }
}

fn run_part1_gb(tmp_dir: &Path) -> (Vec<GbCellResult>, bool) {
    let mut results = Vec::new();
    let mut aa_ok = true;

    for &p in &PRIMES_GB {
        let curve = Curve::select_ordinary(p, p != 5767169);
        for &n in &GB_SIZES {
            let mut rng = SplitMix64::new(ROOT_SEED ^ p.wrapping_mul(0x9e37) ^ (n as u64));
            let (c0, v_kummer) = select_kummer_coset(&curve, n);
            let mobius_list = sample_mobius_conjugates(&curve, n, 4, &mut rng, false);
            let v_random = sample_random_set(&curve, n, &mut rng);

            // 1. kummer-qrs
            let k_targets = pick_planted_targets(&curve, &v_kummer, GB_TARGETS_PER_CELL, &mut rng);
            for (tidx, &xt) in k_targets.iter().enumerate() {
                let gt = exhaustive_s3_count(&curve, &v_kummer, xt);
                let sys = build_kummer_msolve(&curve, n, c0, xt);
                let tag = format!("p{p}_n{n}_kummer_t{tidx}");
                let (censored, gb, sol, wall_ms) =
                    run_msolve_case(&sys, tmp_dir, &tag, MSOLVE_TIMEOUT_SECS);
                let st = gb.unwrap_or_default();
                let bij_ok = censored || sol == Some(gt);
                results.push(GbCellResult {
                    p,
                    n,
                    arm: "kummer-qrs".to_string(),
                    target_idx: tidx,
                    xt,
                    gt_count: gt,
                    msolve_sol_count: sol,
                    bijection_ok: bij_ok,
                    censored,
                    first_gb_max_cols: st.max_cols,
                    first_gb_max_rows: st.max_rows,
                    first_gb_solving_deg: st.solving_deg,
                    first_gb_rounds: st.rounds,
                    wall_ms,
                });

                // A/A replay check on p = 12289, tidx = 0
                if p == 12289 && tidx == 0 {
                    let (c2, gb2, sol2, _) =
                        run_msolve_case(&sys, tmp_dir, &format!("{tag}_aa"), MSOLVE_TIMEOUT_SECS);
                    let st2 = gb2.unwrap_or_default();
                    if c2 != censored
                        || st2.max_cols != st.max_cols
                        || st2.solving_deg != st.solving_deg
                        || sol2 != sol
                    {
                        aa_ok = false;
                    }
                }
            }

            // 2. mobius-0..3
            for (mj, &(m, ref v_m)) in mobius_list.iter().enumerate() {
                let m_targets = pick_planted_targets(&curve, v_m, GB_TARGETS_PER_CELL, &mut rng);
                for (tidx, &xt) in m_targets.iter().enumerate() {
                    let gt = exhaustive_s3_count(&curve, v_m, xt);
                    let sys = build_mobius_msolve(&curve, n, m, xt);
                    let tag = format!("p{p}_n{n}_mobius{mj}_t{tidx}");
                    let (censored, gb, sol, wall_ms) =
                        run_msolve_case(&sys, tmp_dir, &tag, MSOLVE_TIMEOUT_SECS);
                    let st = gb.unwrap_or_default();
                    let bij_ok = censored || sol == Some(gt);
                    results.push(GbCellResult {
                        p,
                        n,
                        arm: format!("mobius-{mj}"),
                        target_idx: tidx,
                        xt,
                        gt_count: gt,
                        msolve_sol_count: sol,
                        bijection_ok: bij_ok,
                        censored,
                        first_gb_max_cols: st.max_cols,
                        first_gb_max_rows: st.max_rows,
                        first_gb_solving_deg: st.solving_deg,
                        first_gb_rounds: st.rounds,
                        wall_ms,
                    });
                }
            }

            // 3. random-qrs
            let r_targets = pick_planted_targets(&curve, &v_random, GB_TARGETS_PER_CELL, &mut rng);
            for (tidx, &xt) in r_targets.iter().enumerate() {
                let gt = exhaustive_s3_count(&curve, &v_random, xt);
                let sys = build_random_msolve(&curve, &v_random, xt);
                let tag = format!("p{p}_n{n}_random_t{tidx}");
                let (censored, gb, sol, wall_ms) =
                    run_msolve_case(&sys, tmp_dir, &tag, MSOLVE_TIMEOUT_SECS);
                let st = gb.unwrap_or_default();
                let bij_ok = censored || sol == Some(gt);
                results.push(GbCellResult {
                    p,
                    n,
                    arm: "random-qrs".to_string(),
                    target_idx: tidx,
                    xt,
                    gt_count: gt,
                    msolve_sol_count: sol,
                    bijection_ok: bij_ok,
                    censored,
                    first_gb_max_cols: st.max_cols,
                    first_gb_max_rows: st.max_rows,
                    first_gb_solving_deg: st.solving_deg,
                    first_gb_rounds: st.rounds,
                    wall_ms,
                });
            }
        }
    }

    (results, aa_ok)
}

fn run_part2_rank() -> Vec<RankSeedResult> {
    let mut results = Vec::new();
    for &p in &PRIMES_RANK {
        let curve = Curve::select_ordinary(p, true);
        let gen = curve.find_generator();
        let trials = if p == 12289 { 2000 } else { 10000 };

        for &total_size in &RANK_TOTAL_SIZES {
            let sub_n = total_size / 4;
            for seed_idx in 0..RANK_SEEDS_PER_CELL {
                let base_seed = ROOT_SEED
                    ^ p.wrapping_mul(0x517cc1b7)
                    ^ (total_size as u64).wrapping_mul(0x10003)
                    ^ (seed_idx as u64).wrapping_mul(0x9e3779b9);
                let mut rng = SplitMix64::new(base_seed);
                let target_k = 2 + rng.next_range(curve.order - 3);
                let walk_seed = rng.next_u64();

                let ctx = RankTrialCtx {
                    curve: &curve,
                    gen,
                    total_size,
                    trials,
                    target_k,
                    walk_seed,
                };

                // Arm 1: single-coset (size 4N)
                let (_, v_single) = select_kummer_coset(&curve, total_size);
                results.push(run_mitm_rank_trial(&ctx, "single-coset", &v_single));

                // Arm 2: four-conjugates (4 disjoint Mobius conjugates of mu_N)
                let conj = sample_mobius_conjugates(&curve, sub_n, 4, &mut rng, true);
                let v_four: Vec<u64> = conj.iter().flat_map(|(_, v)| v.iter().copied()).collect();
                assert_eq!(v_four.len(), total_size);
                results.push(run_mitm_rank_trial(&ctx, "four-conjugates", &v_four));

                // Arm 3: four-conjugates-aa (independent 4 disjoint conjugates)
                let conj_aa = sample_mobius_conjugates(&curve, sub_n, 4, &mut rng, true);
                let v_four_aa: Vec<u64> =
                    conj_aa.iter().flat_map(|(_, v)| v.iter().copied()).collect();
                assert_eq!(v_four_aa.len(), total_size);
                results.push(run_mitm_rank_trial(&ctx, "four-conjugates-aa", &v_four_aa));

                // Arm 4: random-matched (size 4N)
                let v_rand = sample_random_set(&curve, total_size, &mut rng);
                results.push(run_mitm_rank_trial(&ctx, "random-matched", &v_rand));
            }
        }
    }
    results
}

fn generate_svg(gb: &[GbCellResult], rank: &[RankSeedResult]) -> String {
    // Two-panel SVG:
    // Left panel: Mean first_gb_max_cols vs |V| in {8, 16, 32} (averaged over primes & targets)
    // Right panel: Mean rank_per_1e6_muls across (p, 4N) for the 4 Part 2 arms
    let mut svg = String::new();
    let _ = writeln!(
        svg,
        r##"<svg xmlns="http://www.w3.org/2000/svg" width="960" height="400" viewBox="0 0 960 400">"##
    );
    let _ = writeln!(
        svg,
        r##"  <rect x="0" y="0" width="960" height="400" fill="#ffffff"/>"##
    );
    let _ = writeln!(
        svg,
        r##"  <text x="480" y="26" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="15" font-weight="bold" fill="#0f172a">KUMMOB-20261220: First-GB Width (Part 1) and MITM Independent Rank per 10^6 Muls (Part 2)</text>"##
    );

    // ---- Left Panel (x: 60..445, y: 60..320) ----
    let lx0 = 65.0;
    let ly0 = 60.0;
    let lw = 380.0;
    let lh = 250.0;
    let _ = writeln!(
        svg,
        r##"  <rect x="{lx0}" y="{ly0}" width="{lw}" height="{lh}" fill="#f8fafc" stroke="#cbd5e1"/>"##
    );
    let _ = writeln!(
        svg,
        r##"  <text x="{}" y="52" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="11" font-weight="bold" fill="#1e293b">Part 1: First-GB Max Columns (m = 2, mean over p)</text>"##,
        lx0 + lw / 2.0
    );

    let arm_groups = [
        ("kummer-qrs", "#0284c7", "kummer-qrs"),
        ("mobius", "#ea580c", "mobius-0..3 (mean)"),
        ("random-qrs", "#64748b", "random-qrs"),
    ];

    let mut gb_vals: Vec<(usize, &str, f64)> = Vec::new();
    let mut max_cols_val = 10.0f64;
    for &n in &GB_SIZES {
        for &(key, _, _) in &arm_groups {
            let vals: Vec<f64> = gb
                .iter()
                .filter(|r| {
                    r.n == n
                        && !r.censored
                        && if key == "mobius" {
                            r.arm.starts_with("mobius-")
                        } else {
                            r.arm == key
                        }
                })
                .map(|r| r.first_gb_max_cols as f64)
                .collect();
            let m = mean_f64(&vals);
            if m > max_cols_val {
                max_cols_val = m;
            }
            gb_vals.push((n, key, m));
        }
    }
    let y_max_l = (max_cols_val * 1.15).ceil();

    for step in 0..=4 {
        let frac = step as f64 / 4.0;
        let y = ly0 + lh - frac * lh;
        let val = (frac * y_max_l).round() as usize;
        let _ = writeln!(
            svg,
            r##"  <line x1="{lx0}" y1="{y:.1}" x2="{:.1}" y2="{y:.1}" stroke="#e2e8f0"/>"##,
            lx0 + lw
        );
        let _ = writeln!(
            svg,
            r##"  <text x="{:.1}" y="{:.1}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="9" fill="#475569">{val}</text>"##,
            lx0 - 6.0,
            y + 3.0
        );
    }

    let group_w = lw / 3.0;
    let bar_w = 28.0;
    for (gi, &n) in GB_SIZES.iter().enumerate() {
        let gx = lx0 + (gi as f64 + 0.5) * group_w;
        let _ = writeln!(
            svg,
            r##"  <text x="{gx:.1}" y="{:.1}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="10" fill="#334155">|V| = {n}</text>"##,
            ly0 + lh + 16.0
        );
        for (ai, &(key, color, _)) in arm_groups.iter().enumerate() {
            let val = gb_vals
                .iter()
                .find(|x| x.0 == n && x.1 == key)
                .map(|x| x.2)
                .unwrap_or(0.0);
            let bh = (val / y_max_l) * lh;
            let bx = gx - 1.5 * bar_w + (ai as f64) * bar_w;
            let by = ly0 + lh - bh;
            let _ = writeln!(
                svg,
                r##"  <rect x="{bx:.1}" y="{by:.1}" width="{:.1}" height="{bh:.1}" fill="{color}" rx="2"/>"##,
                bar_w - 3.0
            );
            let _ = writeln!(
                svg,
                r##"  <text x="{:.1}" y="{:.1}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8" fill="#0f172a">{:.0}</text>"##,
                bx + (bar_w - 3.0) / 2.0,
                (by - 3.0).max(ly0 + 10.0),
                val
            );
        }
    }

    // Left legend
    for (ai, &(_, color, label)) in arm_groups.iter().enumerate() {
        let lx = lx0 + 10.0 + (ai as f64) * 124.0;
        let ly = 350.0;
        let _ = writeln!(
            svg,
            r##"  <rect x="{lx:.1}" y="{:.1}" width="10" height="10" fill="{color}" rx="1"/>"##,
            ly - 8.0
        );
        let _ = writeln!(
            svg,
            r##"  <text x="{:.1}" y="{ly:.1}" font-family="DejaVu Sans, sans-serif" font-size="9.5" fill="#334155">{label}</text>"##,
            lx + 14.0
        );
    }

    // ---- Right Panel (x: 525..925, y: 60..320) ----
    let rx0 = 525.0;
    let ry0 = 60.0;
    let rw = 400.0;
    let rh = 250.0;
    let _ = writeln!(
        svg,
        r##"  <rect x="{rx0}" y="{ry0}" width="{rw}" height="{rh}" fill="#f8fafc" stroke="#cbd5e1"/>"##
    );
    let _ = writeln!(
        svg,
        r##"  <text x="{}" y="52" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="11" font-weight="bold" fill="#1e293b">Part 2: Independent Rank per 10^6 Field Muls</text>"##,
        rx0 + rw / 2.0
    );

    let cells = [
        (12289u64, 64usize, "p=12289, 64"),
        (12289u64, 128usize, "p=12289, 128"),
        (786433u64, 64usize, "p=786433, 64"),
        (786433u64, 128usize, "p=786433, 128"),
    ];
    let r_arms = [
        ("single-coset", "#0284c7", "1 coset"),
        ("four-conjugates", "#ea580c", "4 conj"),
        ("four-conjugates-aa", "#16a34a", "4 conj A/A"),
        ("random-matched", "#64748b", "random"),
    ];

    let mut r_vals = Vec::new();
    let mut max_r_val = 1.0f64;
    for &(p, sz, _) in &cells {
        for &(arm, _, _) in &r_arms {
            let xs: Vec<f64> = rank
                .iter()
                .filter(|r| r.p == p && r.total_size == sz && r.arm == arm)
                .map(|r| r.rank_per_1e6_muls)
                .collect();
            let m = mean_f64(&xs);
            if m > max_r_val {
                max_r_val = m;
            }
            r_vals.push((p, sz, arm, m));
        }
    }
    let y_max_r = (max_r_val * 1.18).max(1.0);

    for step in 0..=4 {
        let frac = step as f64 / 4.0;
        let y = ry0 + rh - frac * rh;
        let val = frac * y_max_r;
        let _ = writeln!(
            svg,
            r##"  <line x1="{rx0}" y1="{y:.1}" x2="{:.1}" y2="{y:.1}" stroke="#e2e8f0"/>"##,
            rx0 + rw
        );
        let _ = writeln!(
            svg,
            r##"  <text x="{:.1}" y="{:.1}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="9" fill="#475569">{val:.0}</text>"##,
            rx0 - 6.0,
            y + 3.0
        );
    }

    let r_group_w = rw / 4.0;
    let r_bar_w = 18.0;
    for (ci, &(p, sz, label)) in cells.iter().enumerate() {
        let gx = rx0 + (ci as f64 + 0.5) * r_group_w;
        let _ = writeln!(
            svg,
            r##"  <text x="{gx:.1}" y="{:.1}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9" fill="#334155">{label}</text>"##,
            ry0 + rh + 16.0
        );
        for (ai, &(arm, color, _)) in r_arms.iter().enumerate() {
            let val = r_vals
                .iter()
                .find(|x| x.0 == p && x.1 == sz && x.2 == arm)
                .map(|x| x.3)
                .unwrap_or(0.0);
            let bh = (val / y_max_r) * rh;
            let bx = gx - 2.0 * r_bar_w + (ai as f64) * r_bar_w;
            let by = ry0 + rh - bh;
            let _ = writeln!(
                svg,
                r##"  <rect x="{bx:.1}" y="{by:.1}" width="{:.1}" height="{bh:.1}" fill="{color}" rx="1.5"/>"##,
                r_bar_w - 2.0
            );
        }
    }

    for (ai, &(_, color, label)) in r_arms.iter().enumerate() {
        let lx = rx0 + 8.0 + (ai as f64) * 98.0;
        let ly = 350.0;
        let _ = writeln!(
            svg,
            r##"  <rect x="{lx:.1}" y="{:.1}" width="10" height="10" fill="{color}" rx="1"/>"##,
            ly - 8.0
        );
        let _ = writeln!(
            svg,
            r##"  <text x="{:.1}" y="{ly:.1}" font-family="DejaVu Sans, sans-serif" font-size="9.5" fill="#334155">{label}</text>"##,
            lx + 14.0
        );
    }

    let _ = writeln!(
        svg,
        r##"  <text x="480" y="384" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9" fill="#64748b">All values empirical [pcc:unverified]; msolve 0.11.0 (-v 2 -t 1, 30s cap) and standalone Rust MITM harvest.</text>"##
    );
    let _ = writeln!(svg, "</svg>");
    svg
}

fn write_results_json(
    out_path: &Path,
    gb: &[GbCellResult],
    gb_aa_ok: bool,
    rank: &[RankSeedResult],
) {
    let total_gb = gb.len();
    let censored_gb = gb.iter().filter(|r| r.censored).count();
    let bij_mismatches = gb.iter().filter(|r| !r.bijection_ok).count();
    let invalid_rels: usize = rank.iter().map(|r| r.invalid_relations).sum();

    // Check Falsifier 1: any mobius-j has >= 25% fewer first_gb_max_cols than kummer-qrs at all 3 sizes on any prime
    let mut falsifier_gb_fired = false;
    for &p in &PRIMES_GB {
        for mj in 0..4 {
            let arm = format!("mobius-{mj}");
            let mut all_three = true;
            for &n in &GB_SIZES {
                let k_vals: Vec<f64> = gb
                    .iter()
                    .filter(|r| r.p == p && r.n == n && r.arm == "kummer-qrs" && !r.censored)
                    .map(|r| r.first_gb_max_cols as f64)
                    .collect();
                let m_vals: Vec<f64> = gb
                    .iter()
                    .filter(|r| r.p == p && r.n == n && r.arm == arm && !r.censored)
                    .map(|r| r.first_gb_max_cols as f64)
                    .collect();
                if k_vals.is_empty() || m_vals.is_empty() {
                    all_three = false;
                } else {
                    let ratio = mean_f64(&m_vals) / mean_f64(&k_vals);
                    if ratio > 0.75 {
                        all_three = false;
                    }
                }
            }
            if all_three {
                falsifier_gb_fired = true;
            }
        }
    }

    // Check Falsifier 2: four-conjugates >= 2x single-coset rank_per_1e6_muls on any (p, 4N) cell
    let mut falsifier_rank_fired = false;
    let mut rank_cell_summaries = Vec::new();
    for &p in &PRIMES_RANK {
        for &sz in &RANK_TOTAL_SIZES {
            let arm_mean = |arm: &str| {
                let xs: Vec<f64> = rank
                    .iter()
                    .filter(|r| r.p == p && r.total_size == sz && r.arm == arm)
                    .map(|r| r.rank_per_1e6_muls)
                    .collect();
                mean_f64(&xs)
            };
            let arm_gops = |arm: &str| {
                let xs: Vec<f64> = rank
                    .iter()
                    .filter(|r| r.p == p && r.total_size == sz && r.arm == arm)
                    .map(|r| r.rank_per_1e6_gops)
                    .collect();
                mean_f64(&xs)
            };
            let arm_rank = |arm: &str| {
                let xs: Vec<f64> = rank
                    .iter()
                    .filter(|r| r.p == p && r.total_size == sz && r.arm == arm)
                    .map(|r| r.independent_rank as f64)
                    .collect();
                mean_f64(&xs)
            };
            let arm_fb = |arm: &str| {
                let xs: Vec<f64> = rank
                    .iter()
                    .filter(|r| r.p == p && r.total_size == sz && r.arm == arm)
                    .map(|r| r.fb_size as f64)
                    .collect();
                mean_f64(&xs)
            };
            let s_m = arm_mean("single-coset");
            let f_m = arm_mean("four-conjugates");
            let aa_m = arm_mean("four-conjugates-aa");
            let r_m = arm_mean("random-matched");
            let ratio_4_vs_1 = if s_m > 0.0 { f_m / s_m } else { 0.0 };
            let ratio_aa = if f_m > 0.0 { aa_m / f_m } else { 0.0 };
            if ratio_4_vs_1 >= 2.0 {
                falsifier_rank_fired = true;
            }
            rank_cell_summaries.push((
                p,
                sz,
                s_m,
                f_m,
                aa_m,
                r_m,
                ratio_4_vs_1,
                ratio_aa,
                arm_gops("single-coset"),
                arm_gops("four-conjugates"),
                arm_rank("single-coset"),
                arm_rank("four-conjugates"),
                arm_fb("single-coset"),
                arm_fb("four-conjugates"),
            ));
        }
    }

    let mut json = String::new();
    let _ = writeln!(json, "{{");
    let _ = writeln!(json, "  \"study_id\": \"KUMMOB-20261220\",");
    let _ = writeln!(json, "  \"pcc_tag\": \"[pcc:unverified]\",");
    let _ = writeln!(json, "  \"controls\": {{");
    let _ = writeln!(json, "    \"gb_total_cells\": {total_gb},");
    let _ = writeln!(json, "    \"gb_censored_cells\": {censored_gb},");
    let _ = writeln!(json, "    \"gb_bijection_mismatches\": {bij_mismatches},");
    let _ = writeln!(json, "    \"gb_aa_exact_replay\": {gb_aa_ok},");
    let _ = writeln!(json, "    \"rank_total_runs\": {},", rank.len());
    let _ = writeln!(json, "    \"rank_invalid_relations\": {invalid_rels}");
    let _ = writeln!(json, "  }},");
    let _ = writeln!(json, "  \"falsifiers\": {{");
    let _ = writeln!(json, "    \"gb_25pct_at_3_sizes\": {falsifier_gb_fired},");
    let _ = writeln!(json, "    \"rank_2x_per_charged_op\": {falsifier_rank_fired},");
    let _ = writeln!(
        json,
        "    \"any_fired\": {}",
        falsifier_gb_fired || falsifier_rank_fired
    );
    let _ = writeln!(json, "  }},");

    // Part 1 summary by (p, n, group)
    let _ = writeln!(json, "  \"part1_gb_summary\": [");
    let mut gb_rows_json = Vec::new();
    for &p in &PRIMES_GB {
        for &n in &GB_SIZES {
            let group_stats = |pred: &dyn Fn(&GbCellResult) -> bool| -> (f64, f64, f64, usize) {
                let matched: Vec<&GbCellResult> =
                    gb.iter().filter(|r| r.p == p && r.n == n && pred(r)).collect();
                let uncens: Vec<&GbCellResult> =
                    matched.iter().copied().filter(|r| !r.censored).collect();
                let cols = mean_f64(
                    &uncens
                        .iter()
                        .map(|r| r.first_gb_max_cols as f64)
                        .collect::<Vec<_>>(),
                );
                let deg = mean_f64(
                    &uncens
                        .iter()
                        .map(|r| r.first_gb_solving_deg as f64)
                        .collect::<Vec<_>>(),
                );
                let ms = mean_f64(&matched.iter().map(|r| r.wall_ms as f64).collect::<Vec<_>>());
                let cens = matched.len() - uncens.len();
                (cols, deg, ms, cens)
            };
            let (kc, kd, km, kcens) = group_stats(&|r| r.arm == "kummer-qrs");
            let (mc, md, mm, mcens) = group_stats(&|r| r.arm.starts_with("mobius-"));
            let (rc, rd, rm, rcens) = group_stats(&|r| r.arm == "random-qrs");
            let ratio_m_k = if kc > 0.0 { mc / kc } else { 0.0 };
            let ratio_m_r = if rc > 0.0 { mc / rc } else { 0.0 };
            gb_rows_json.push(format!(
                "    {{\"p\": {p}, \"n\": {n}, \"kummer_cols\": {kc:.2}, \"kummer_deg\": {kd:.2}, \"kummer_ms\": {km:.1}, \"kummer_censored\": {kcens}, \"mobius_cols\": {mc:.2}, \"mobius_deg\": {md:.2}, \"mobius_ms\": {mm:.1}, \"mobius_censored\": {mcens}, \"random_cols\": {rc:.2}, \"random_deg\": {rd:.2}, \"random_ms\": {rm:.1}, \"random_censored\": {rcens}, \"ratio_mobius_to_kummer\": {ratio_m_k:.4}, \"ratio_mobius_to_random\": {ratio_m_r:.4}}}"
            ));
        }
    }
    let _ = writeln!(json, "{}", gb_rows_json.join(",\n"));
    let _ = writeln!(json, "  ],");

    // Part 2 summary
    let _ = writeln!(json, "  \"part2_rank_summary\": [");
    let r_json: Vec<String> = rank_cell_summaries
        .iter()
        .map(
            |&(p, sz, s_m, f_m, aa_m, r_m, r41, raa, sg, fg, sr, fr, sfb, ffb)| {
                format!(
                    "    {{\"p\": {p}, \"total_size\": {sz}, \"single_coset_rank_per_1e6_muls\": {s_m:.3}, \"four_conj_rank_per_1e6_muls\": {f_m:.3}, \"four_conj_aa_rank_per_1e6_muls\": {aa_m:.3}, \"random_rank_per_1e6_muls\": {r_m:.3}, \"ratio_four_to_single\": {r41:.4}, \"ratio_aa_to_four\": {raa:.4}, \"single_coset_rank_per_1e6_gops\": {sg:.3}, \"four_conj_rank_per_1e6_gops\": {fg:.3}, \"single_mean_rank\": {sr:.2}, \"four_mean_rank\": {fr:.2}, \"single_mean_fb\": {sfb:.2}, \"four_mean_fb\": {ffb:.2}}}"
                )
            },
        )
        .collect();
    let _ = writeln!(json, "{}", r_json.join(",\n"));
    let _ = writeln!(json, "  ],");

    // Raw Part 1 rows
    let _ = writeln!(json, "  \"part1_gb_cells\": [");
    let raw_gb: Vec<String> = gb
        .iter()
        .map(|r| {
            let sol_str = match r.msolve_sol_count {
                Some(v) => v.to_string(),
                None => "null".to_string(),
            };
            format!(
                "    {{\"p\": {}, \"n\": {}, \"arm\": \"{}\", \"target_idx\": {}, \"xt\": {}, \"gt_count\": {}, \"msolve_sol_count\": {}, \"bijection_ok\": {}, \"censored\": {}, \"first_gb_max_cols\": {}, \"first_gb_max_rows\": {}, \"first_gb_solving_deg\": {}, \"first_gb_rounds\": {}, \"wall_ms\": {}}}",
                r.p, r.n, r.arm, r.target_idx, r.xt, r.gt_count, sol_str, r.bijection_ok, r.censored,
                r.first_gb_max_cols, r.first_gb_max_rows, r.first_gb_solving_deg, r.first_gb_rounds, r.wall_ms
            )
        })
        .collect();
    let _ = writeln!(json, "{}", raw_gb.join(",\n"));
    let _ = writeln!(json, "  ]");
    let _ = writeln!(json, "}}");

    fs::write(out_path, json).expect("write results-summary.json");
}

fn run_otto_eval(arm: &str, seed: u64) {
    let p = 12289u64;
    let total_size = 64usize;
    let sub_n = total_size / 4;
    let curve = Curve::select_ordinary(p, true);
    let gen = curve.find_generator();

    let base_seed = ROOT_SEED ^ p.wrapping_mul(0x517cc1b7) ^ seed.wrapping_mul(0x9e3779b9);
    let mut rng = SplitMix64::new(base_seed);
    let target_k = 2 + rng.next_range(curve.order - 3);
    let walk_seed = rng.next_u64();

    let v_xs = match arm {
        "single-coset" => select_kummer_coset(&curve, total_size).1,
        "four-conjugates" => {
            let conj = sample_mobius_conjugates(&curve, sub_n, 4, &mut rng, true);
            conj.iter().flat_map(|(_, v)| v.iter().copied()).collect()
        }
        "four-conjugates-aa" => {
            let _ = sample_mobius_conjugates(&curve, sub_n, 4, &mut rng, true);
            let conj = sample_mobius_conjugates(&curve, sub_n, 4, &mut rng, true);
            conj.iter().flat_map(|(_, v)| v.iter().copied()).collect()
        }
        "random-matched" => {
            let _ = sample_mobius_conjugates(&curve, sub_n, 4, &mut rng, true);
            let _ = sample_mobius_conjugates(&curve, sub_n, 4, &mut rng, true);
            sample_random_set(&curve, total_size, &mut rng)
        }
        other => panic!("unknown otto arm: {other}"),
    };

    let ctx = RankTrialCtx {
        curve: &curve,
        gen,
        total_size,
        trials: 2000,
        target_k,
        walk_seed,
    };
    let res = run_mitm_rank_trial(&ctx, arm, &v_xs);
    let metric_x100 = (res.rank_per_1e6_muls * 100.0).round() as u64;
    println!(
        "{{\"charged_gops\":{},\"charged_invs\":{},\"charged_muls\":{},\"fb_size\":{},\"independent_rank\":{},\"invalid_relations\":{},\"rank_per_1e6_muls_x100\":{},\"relations_total\":{}}}",
        res.charged_gops,
        res.charged_invs,
        res.charged_muls,
        res.fb_size,
        res.independent_rank,
        res.invalid_relations,
        metric_x100,
        res.relations_total
    );
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        eprintln!("usage: kummob <run --out PATH --svg PATH | otto-eval --arm ARM --seed SEED | selftest>");
        std::process::exit(2);
    }

    match args[1].as_str() {
        "run" => {
            let mut out_path = PathBuf::from("results-summary.json");
            let mut svg_path = PathBuf::from("REPORT.svg");
            let mut i = 2;
            while i < args.len() {
                match args[i].as_str() {
                    "--out" => {
                        i += 1;
                        out_path = PathBuf::from(&args[i]);
                    }
                    "--svg" => {
                        i += 1;
                        svg_path = PathBuf::from(&args[i]);
                    }
                    other => panic!("unknown flag: {other}"),
                }
                i += 1;
            }
            let tmp_dir = env::temp_dir().join(format!("kummob_msolve_{}", std::process::id()));
            fs::create_dir_all(&tmp_dir).expect("create tmp dir");
            let (gb, gb_aa_ok) = run_part1_gb(&tmp_dir);
            let _ = fs::remove_dir_all(&tmp_dir);
            let rank = run_part2_rank();

            write_results_json(&out_path, &gb, gb_aa_ok, &rank);
            let svg = generate_svg(&gb, &rank);
            fs::write(&svg_path, svg).expect("write REPORT.svg");
            println!(
                "KUMMOB complete: {} GB cells ({} censored, {} bijection mismatches, AA={}), {} rank runs ({} invalid relations).",
                gb.len(),
                gb.iter().filter(|r| r.censored).count(),
                gb.iter().filter(|r| !r.bijection_ok).count(),
                gb_aa_ok,
                rank.len(),
                rank.iter().map(|r| r.invalid_relations).sum::<usize>()
            );
        }
        "otto-eval" => {
            let mut arm = String::new();
            let mut seed = 1u64;
            let mut i = 2;
            while i < args.len() {
                match args[i].as_str() {
                    "--arm" => {
                        i += 1;
                        arm = args[i].clone();
                    }
                    "--seed" => {
                        i += 1;
                        seed = args[i].parse().expect("seed u64");
                    }
                    other => panic!("unknown flag: {other}"),
                }
                i += 1;
            }
            run_otto_eval(&arm, seed);
        }
        "selftest" => {
            let c1 = Curve::select_ordinary(12289, true);
            let g1 = c1.find_generator();
            assert!(c1.is_on_curve(g1));
            assert_eq!(c1.scalar_mul(g1, c1.order), Point::Inf);
            let p2 = c1.add(g1, g1);
            let p3 = c1.add(p2, g1);
            if let (Point::Affine(x1, _), Point::Affine(x2, _), Point::Affine(x3, _)) = (g1, p2, p3) {
                assert_eq!(c1.eval_s3(x1, x2, x3), 0);
            }
            println!("SELFTEST PASS (p=12289, B={}, order={})", c1.b, c1.order);
        }
        other => {
            eprintln!("unknown subcommand: {other}");
            std::process::exit(2);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_s3_matches_curve_addition() {
        let curve = Curve::select_ordinary(12289, true);
        let g = curve.find_generator();
        let p1 = curve.scalar_mul(g, 7);
        let p2 = curve.scalar_mul(g, 19);
        let p_sum = curve.add(p1, p2);
        let p_diff = curve.add(p1, curve.neg(p2));
        if let (
            Point::Affine(x1, _),
            Point::Affine(x2, _),
            Point::Affine(xs, _),
            Point::Affine(xd, _),
        ) = (p1, p2, p_sum, p_diff)
        {
            assert_eq!(curve.eval_s3(x1, x2, xs), 0);
            assert_eq!(curve.eval_s3(x1, x2, xd), 0);
            assert_ne!(curve.eval_s3(x1, x2, (xs + 1) % curve.p), 0);
        } else {
            panic!("expected affine points");
        }
    }

    #[test]
    fn test_mobius_bijection_and_conjugated_chain() {
        let p = 12289u64;
        let curve = Curve::select_ordinary(p, true);
        let mut rng = SplitMix64::new(42);
        let conj = sample_mobius_conjugates(&curve, 16, 4, &mut rng, true);
        let mu = mu_elements(p, 16);
        for (m, img) in &conj {
            assert_eq!(img.len(), 16);
            let uniq: HashSet<u64> = img.iter().copied().collect();
            assert_eq!(uniq.len(), 16);
            for (&u, &x) in mu.iter().zip(img.iter()) {
                assert_eq!(m.eval(u, p), Some(x));
                assert_eq!(m.inv_eval(x, p), Some(u));
                // Check (c u + d) x == a u + b
                let lhs = fp_mul(fp_add(fp_mul(m.c, u, p), m.d, p), x, p);
                let rhs = fp_add(fp_mul(m.a, u, p), m.b, p);
                assert_eq!(lhs, rhs);
                assert_eq!(fp_pow(u, 16, p), 1);
            }
        }
    }

    #[test]
    fn test_mod_elim_rank() {
        let mut elim = ModElim::new(101);
        assert!(elim.insert_row(vec![1, 2, 3]));
        assert!(elim.insert_row(vec![0, 1, 5]));
        // Dependent row: 2*(1,2,3) + 3*(0,1,5) = (2, 7, 21)
        assert!(!elim.insert_row(vec![2, 7, 21]));
        assert_eq!(elim.rank(), 2);
        assert!(elim.insert_row(vec![0, 0, 1]));
        assert_eq!(elim.rank(), 3);
    }

    #[test]
    fn test_parse_msolve_stderr_and_sol_count() {
        let sample = r#"
deg     sel   pairs        mat          density            new data         time(rd) in sec (real|cpu)
------------------------------------------------------------------------------------------------------
  2       1       1       5 x 6          43.33%        1 new       0 zero         0.00 | 0.00
  3       2       4      12 x 19         21.00%        2 new       1 zero         0.01 | 0.01
------------------------------------------------------------------------------------------------------
reduce final basis        4 x 5          50.00%        4 new       0 zero         0.00 | 0.00
deg     sel   pairs        mat          density            new data         time(rd) in sec (real|cpu)
------------------------------------------------------------------------------------------------------
  9       1       1     99 x 999         50.00%        1 new       0 zero         0.00 | 0.00
------------------------------------------------------------------------------------------------------
"#;
        let st = parse_first_gb_stderr(sample).expect("parse first gb");
        assert_eq!(st.max_cols, 19);
        assert_eq!(st.max_rows, 12);
        assert_eq!(st.solving_deg, 3);
        assert_eq!(st.rounds, 2);

        assert_eq!(parse_msolve_sol_count("[-1]:"), Some(0));
        assert_eq!(
            parse_msolve_sol_count("[0, [12289, 4, 6, ['x1', 'x2']]]:"),
            Some(6)
        );
    }

    #[test]
    fn test_msolve_end_to_end_bijection_p12289_n8() {
        if !Path::new(MSOLVE_BIN).exists() {
            return;
        }
        let curve = Curve::select_ordinary(12289, true);
        let mut rng = SplitMix64::new(12345);
        let (c0, v_k) = select_kummer_coset(&curve, 8);
        let mob = sample_mobius_conjugates(&curve, 8, 1, &mut rng, false);
        let (m, ref v_m) = mob[0];

        let tmp = env::temp_dir().join(format!("kummob_test_{}", std::process::id()));
        fs::create_dir_all(&tmp).expect("mkdir");

        // Kummer
        let kt = pick_planted_targets(&curve, &v_k, 1, &mut rng)[0];
        let k_gt = exhaustive_s3_count(&curve, &v_k, kt);
        let (kc, kgb, ksol, _) =
            run_msolve_case(&build_kummer_msolve(&curve, 8, c0, kt), &tmp, "tk", 15);
        assert!(!kc);
        assert!(kgb.is_some());
        assert_eq!(ksol, Some(k_gt));

        // Mobius
        let mt = pick_planted_targets(&curve, v_m, 1, &mut rng)[0];
        let m_gt = exhaustive_s3_count(&curve, v_m, mt);
        let (mc, mgb, msol, _) =
            run_msolve_case(&build_mobius_msolve(&curve, 8, m, mt), &tmp, "tm", 15);
        assert!(!mc);
        assert!(mgb.is_some());
        assert_eq!(msol, Some(m_gt));

        let _ = fs::remove_dir_all(&tmp);
    }
}
