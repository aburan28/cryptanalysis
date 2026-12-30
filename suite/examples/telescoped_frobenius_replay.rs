//! Exact replay for the m=2 telescoped-Frobenius exponential-sum family.
//!
//! All finite-field and cyclotomic arithmetic is implemented locally. The
//! program prints JSONL records and uses no target logarithms or hidden scalars.

use std::collections::BTreeMap;
use std::fmt;

const SCHEMA: &str = "telescoped-frobenius-replay/v1";

fn gcd_i128(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    if a == 0 { 1 } else { a }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Rat {
    n: i128,
    d: i128,
}

impl Rat {
    fn new(n: i128, d: i128) -> Self {
        assert!(d != 0);
        let mut n = n;
        let mut d = d;
        if d < 0 {
            n = -n;
            d = -d;
        }
        let g = gcd_i128(n, d);
        Self { n: n / g, d: d / g }
    }
    fn int(n: i128) -> Self { Self::new(n, 1) }
    fn zero() -> Self { Self::int(0) }
    fn add(self, other: Self) -> Self {
        Self::new(self.n * other.d + other.n * self.d, self.d * other.d)
    }
    fn neg(self) -> Self { Self::new(-self.n, self.d) }
    fn sub(self, other: Self) -> Self { self.add(other.neg()) }
    fn mul(self, other: Self) -> Self {
        let g1 = gcd_i128(self.n, other.d);
        let g2 = gcd_i128(other.n, self.d);
        Self::new((self.n / g1) * (other.n / g2), (self.d / g2) * (other.d / g1))
    }
    fn div_int(self, k: i128) -> Self { Self::new(self.n, self.d * k) }
    fn is_zero(self) -> bool { self.n == 0 }
}

impl fmt::Display for Rat {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.d == 1 { write!(f, "{}", self.n) } else { write!(f, "{}/{}", self.n, self.d) }
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct Cyclo {
    p: usize,
    v: Vec<Rat>,
}

impl Cyclo {
    fn zero(p: usize) -> Self { Self { p, v: vec![Rat::zero(); p - 1] } }
    fn one(p: usize) -> Self {
        let mut z = Self::zero(p);
        z.v[0] = Rat::int(1);
        z
    }
    fn from_counts(counts: &[i128]) -> Self {
        let p = counts.len();
        let mut v = counts[..p - 1].iter().map(|&x| Rat::int(x)).collect::<Vec<_>>();
        for x in &mut v { *x = x.sub(Rat::int(counts[p - 1])); }
        Self { p, v }
    }
    fn add(&self, other: &Self) -> Self {
        assert_eq!(self.p, other.p);
        Self { p: self.p, v: self.v.iter().zip(&other.v).map(|(&a, &b)| a.add(b)).collect() }
    }
    fn neg(&self) -> Self { Self { p: self.p, v: self.v.iter().map(|&x| x.neg()).collect() } }
    fn scale(&self, k: i128) -> Self { Self { p: self.p, v: self.v.iter().map(|&x| x.div_int(k)).collect() } }
    fn mul(&self, other: &Self) -> Self {
        let p = self.p;
        let d = p - 1;
        let mut w = vec![Rat::zero(); 2 * d - 1];
        for i in 0..d {
            for j in 0..d {
                w[i + j] = w[i + j].add(self.v[i].mul(other.v[j]));
            }
        }
        for k in (d..w.len()).rev() {
            let c = w[k];
            if !c.is_zero() {
                w[k] = Rat::zero();
                for j in 0..d {
                    w[k - d + j] = w[k - d + j].sub(c);
                }
            }
        }
        Self { p, v: w[..d].to_vec() }
    }
    fn is_zero(&self) -> bool { self.v.iter().all(|&x| x.is_zero()) }
    fn signature(&self) -> String {
        format!("[{}]", self.v.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(","))
    }
}

fn trim(mut a: Vec<i64>) -> Vec<i64> {
    while a.len() > 1 && a.last() == Some(&0) { a.pop(); }
    a
}

fn inv_mod(a: i64, p: i64) -> i64 {
    let (mut t, mut new_t, mut r, mut new_r) = (0i128, 1i128, p as i128, a as i128);
    while new_r != 0 {
        let q = r / new_r;
        (t, new_t) = (new_t, t - q * new_t);
        (r, new_r) = (new_r, r - q * new_r);
    }
    assert_eq!(r, 1);
    (t.rem_euclid(p as i128)) as i64
}

fn poly_mul(a: &[i64], b: &[i64], p: i64) -> Vec<i64> {
    let mut c = vec![0; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            c[i + j] = (c[i + j] + x * y).rem_euclid(p);
        }
    }
    trim(c)
}

fn poly_mod(mut a: Vec<i64>, b: &[i64], p: i64) -> Vec<i64> {
    let d = b.len() - 1;
    if d == 0 { return vec![0]; }
    let inv = inv_mod(b[b.len() - 1], p);
    while a.len() > d {
        let k = a.len() - 1;
        let c = a[k] * inv % p;
        for j in 0..=d {
            a[k - d + j] = (a[k - d + j] - c * b[j]).rem_euclid(p);
        }
        a = trim(a);
    }
    a
}

fn poly_gcd(mut a: Vec<i64>, mut b: Vec<i64>, p: i64) -> Vec<i64> {
    while !(b.len() == 1 && b[0] == 0) {
        a = poly_mod(a, &b, p);
        std::mem::swap(&mut a, &mut b);
    }
    a
}

fn poly_pow(mut a: Vec<i64>, mut n: i64, modulus: &[i64], p: i64) -> Vec<i64> {
    let mut r = vec![1];
    while n > 0 {
        if n & 1 == 1 { r = poly_mod(poly_mul(&r, &a, p), modulus, p); }
        a = poly_mod(poly_mul(&a, &a, p), modulus, p);
        n >>= 1;
    }
    r
}

fn irreducible(g: &[i64], e: usize, p: i64) -> bool {
    if e == 1 { return true; }
    let x = vec![0, 1];
    let mut xp = x.clone();
    for _ in 1..=e / 2 {
        xp = poly_pow(xp, p, g, p);
        let mut z = xp.clone();
        if z.len() < 2 { z.resize(2, 0); }
        z[1] = (z[1] - 1).rem_euclid(p);
        if poly_gcd(g.to_vec(), trim(z), p).len() > 1 { return false; }
    }
    true
}

#[derive(Clone, Debug)]
struct FftField {
    p: i64,
    e: usize,
    q: usize,
    log: Vec<i64>,
    exp: Vec<usize>,
    neg: Vec<usize>,
    zech: Vec<i64>,
    frob: Vec<usize>,
    trace: Vec<i64>,
    sqrt1: Vec<i64>,
    sqrt2: Vec<i64>,
}

impl FftField {
    fn new(p: i64, e: usize) -> Self {
        let mut q = 1usize;
        for _ in 0..e { q *= p as usize; }
        let modulus = Self::choose_modulus(p, e);
        let mut f = Self { p, e, q, log: vec![-1; q], exp: vec![0; q - 1], neg: vec![0; q],
            zech: vec![-1; q - 1], frob: vec![0; q], trace: vec![0; q],
            sqrt1: vec![-1; q], sqrt2: vec![-1; q] };
        f.build(&modulus);
        f
    }

    fn choose_modulus(p: i64, e: usize) -> Vec<i64> {
        if e == 1 { return vec![0, 1]; }
        let mut state = 0x9e3779b97f4a7c15u64;
        loop {
            let mut g = vec![0; e + 1];
            g[e] = 1;
            for j in 0..e {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                g[j] = (state % p as u64) as i64;
            }
            if g[0] != 0 && irreducible(&g, e, p) { return g; }
        }
    }

    fn add_plain(&self, mut a: usize, mut b: usize) -> usize {
        let (mut r, mut m) = (0, 1);
        for _ in 0..self.e {
            r += ((a % self.p as usize + b % self.p as usize) % self.p as usize) * m;
            a /= self.p as usize;
            b /= self.p as usize;
            m *= self.p as usize;
        }
        r
    }

    fn neg_plain(&self, mut a: usize) -> usize {
        let p = self.p as usize;
        let (mut r, mut m) = (0, 1);
        for _ in 0..self.e {
            r += (p - a % p) % p * m;
            a /= p;
            m *= p;
        }
        r
    }

    fn mul_plain(&self, mut a: usize, mut b: usize, modulus: &[i64]) -> usize {
        let p = self.p;
        let mut av = vec![0; self.e];
        let mut bv = vec![0; self.e];
        for j in 0..self.e {
            av[j] = (a % p as usize) as i64;
            bv[j] = (b % p as usize) as i64;
            a /= p as usize;
            b /= p as usize;
        }
        let mut c = poly_mod(poly_mul(&av, &bv, p), modulus, p);
        c.resize(self.e, 0);
        c.iter().enumerate().fold(0usize, |r, (j, &x)| r + x as usize * p.pow(j as u32) as usize)
    }

    fn pow_plain(&self, mut a: usize, mut n: usize, modulus: &[i64]) -> usize {
        let mut r = 1;
        while n > 0 {
            if n & 1 == 1 { r = self.mul_plain(r, a, modulus); }
            a = self.mul_plain(a, a, modulus);
            n >>= 1;
        }
        r
    }

    fn build(&mut self, modulus: &[i64]) {
        let mut n = self.q - 1;
        let mut primes = Vec::new();
        let mut d = 2;
        while d * d <= n {
            if n % d == 0 {
                primes.push(d);
                while n % d == 0 { n /= d; }
            }
            d += 1;
        }
        if n > 1 { primes.push(n); }
        let mut generator = 0;
        'candidates: for candidate in 2..self.q {
            for &ell in &primes {
                if self.pow_plain(candidate, (self.q - 1) / ell, modulus) == 1 { continue 'candidates; }
            }
            generator = candidate;
            break;
        }
        assert!(generator != 0);
        let mut z = 1;
        for i in 0..self.q - 1 {
            self.exp[i] = z;
            self.log[z] = i as i64;
            z = self.mul_plain(z, generator, modulus);
        }
        assert_eq!(z, 1);
        for a in 0..self.q { self.neg[a] = self.neg_plain(a); }
        for k in 0..self.q - 1 {
            let a = self.add_plain(1, self.exp[k]);
            if a != 0 { self.zech[k] = self.log[a]; }
        }
        self.frob[0] = 0;
        for a in 1..self.q {
            self.frob[a] = self.exp[(self.log[a] * self.p) as usize % (self.q - 1)];
        }
        for a in 0..self.q {
            let (mut s, mut z) = (0, a);
            for _ in 0..self.e {
                s = self.add(s, z);
                z = self.frob[z];
            }
            assert!(s < self.p as usize);
            self.trace[a] = s as i64;
        }
        for y in 0..self.q {
            let s = self.mul(y, y);
            if self.sqrt1[s] < 0 {
                self.sqrt1[s] = y as i64;
                self.sqrt2[s] = self.neg[y] as i64;
            }
        }
    }

    fn add(&self, a: usize, b: usize) -> usize {
        if a == 0 { return b; }
        if b == 0 { return a; }
        let la = self.log[a];
        let d = (self.log[b] - la).rem_euclid((self.q - 1) as i64) as usize;
        let z = self.zech[d];
        if z < 0 { return 0; }
        self.exp[(la + z) as usize % (self.q - 1)]
    }
    fn sub(&self, a: usize, b: usize) -> usize { self.add(a, self.neg[b]) }
    fn mul(&self, a: usize, b: usize) -> usize {
        if a == 0 || b == 0 { return 0; }
        self.exp[(self.log[a] + self.log[b]) as usize % (self.q - 1)]
    }
    fn inv(&self, a: usize) -> usize {
        assert!(a != 0);
        self.exp[(self.q - 1 - self.log[a] as usize) % (self.q - 1)]
    }
}

#[derive(Clone)]
struct TraceRow {
    e: usize,
    curve_order: i128,
    counts: Vec<i128>,
}

fn trace_sums(p: i64, e: usize, r: (usize, usize), s: i64, t: i64) -> TraceRow {
    let f = FftField::new(p, e);
    let a = 1usize;
    let b = 1usize;
    let (rx, ry) = r;
    let two_r = {
        let lambda = f.mul(f.add(f.mul(3, f.mul(rx, rx)), a), f.inv(f.mul(2, ry)));
        let x3 = f.sub(f.sub(f.mul(lambda, lambda), rx), rx);
        let _y3 = f.sub(f.mul(lambda, f.sub(rx, x3)), ry);
        x3
    };
    let mut counts = vec![0i128; p as usize];
    let mut affine = 0i128;
    for x in 0..f.q {
        let rhs = f.add(f.add(f.mul(f.mul(x, x), x), f.mul(a, x)), b);
        let y0 = f.sqrt1[rhs];
        if y0 < 0 { continue; }
        for branch in 0..2 {
            let y = if branch == 0 { y0 } else { f.sqrt2[rhs] };
            if branch == 1 && y == y0 { continue; }
            affine += 1;
            if x == rx && y as usize == ry { continue; }
            let x3 = if x == rx {
                two_r
            } else {
                let lambda = f.mul(f.add(ry, y as usize), f.inv(f.sub(rx, x)));
                f.sub(f.sub(f.mul(lambda, lambda), rx), x)
            };
            let v = (s * f.trace[x] + t * f.trace[x3]).rem_euclid(p) as usize;
            counts[v] += 1;
        }
    }
    TraceRow { e, curve_order: affine + 1, counts }
}

fn recover_l(rows: &[TraceRow], p: usize, degree: usize) -> Vec<Cyclo> {
    let s = rows.iter().map(|r| Cyclo::from_counts(&r.counts)).collect::<Vec<_>>();
    let mut c = vec![Cyclo::one(p)];
    for k in 1..=degree {
        let mut z = Cyclo::zero(p);
        for i in 1..=k { z = z.add(&s[i - 1].mul(&c[k - i])); }
        c.push(z.scale(k as i128));
    }
    c
}

fn trace_check(rows: &[TraceRow], c: &[Cyclo], degree: usize, e: usize) -> bool {
    let p = c[0].p;
    let s = rows.iter().map(|r| Cyclo::from_counts(&r.counts)).collect::<Vec<_>>();
    let mut pred = Cyclo::zero(p);
    for i in 1..=degree { pred = pred.add(&c[i].mul(&s[e - i - 1])); }
    pred = pred.neg();
    pred == s[e - 1]
}

fn expected_curve_orders(p: i64, max_e: usize) -> Vec<i128> {
    let n1 = trace_sums(p, 1, (0, 1), 0, 0).curve_order;
    let t = (p + 1) as i128 - n1;
    let mut out = Vec::new();
    let mut power_sums = vec![2i128, t];
    for e in 2..=max_e {
        let next = t * power_sums[e - 1] - p as i128 * power_sums[e - 2];
        power_sums.push(next);
    }
    for e in 1..=max_e {
        out.push((p as i128).pow(e as u32) + 1 - power_sums[e]);
    }
    out
}

fn print_case(name: &str, p: i64, max_e: usize, r: (usize, usize), s: i64, t: i64, degree: usize, boundary: bool) {
    let mut rows = (1..=max_e).map(|e| trace_sums(p, e, r, s, t)).collect::<Vec<_>>();
    let expected = expected_curve_orders(p, max_e);
    for row in &rows { assert_eq!(row.curve_order, expected[row.e - 1]); }
    if boundary {
        for row in &mut rows { row.counts[0] += 1; }
    }
    let c = recover_l(&rows, p as usize, degree);
    assert!(!c[degree].is_zero());
    assert!(c.iter().all(|z| z.v.iter().all(|x| x.d == 1)));
    let checks = (degree + 1..=max_e).map(|e| trace_check(&rows, &c, degree, e)).collect::<Vec<_>>();
    assert!(checks.iter().all(|&x| x));
    let s1 = format!("[{}]", rows[0].counts.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(","));
    println!("{{\"schema\":\"{SCHEMA}\",\"kind\":\"l_family\",\"case\":\"{name}\",\"p\":{p},\"degree\":{degree},\"leading\":{},\"s1_counts\":{s1},\"trace_checks\":{},\"curve_order_control\":\"pass\",\"integral_coefficients\":true}}",
        c[degree].signature(), checks.len());
}

fn target_family(p: i64) {
    let base = trace_sums(p, 1, (0, 1), 0, 0);
    let order = base.curve_order;
    let mut signatures = BTreeMap::new();
    let mut r_count = 0;
    let base_points = {
        let f = FftField::new(p, 1);
        let mut out = Vec::new();
        for x in 0..f.q {
            let rhs = f.add(f.add(f.mul(f.mul(x, x), x), x), 1);
            for y in 0..f.q {
                if f.mul(y, y) == rhs && y != 0 { out.push((x, y)); }
            }
        }
        out
    };
    for r in base_points {
        let rows = (1..=6).map(|e| trace_sums(p, e, r, 1, 1)).collect::<Vec<_>>();
        let c = recover_l(&rows, p as usize, 6);
        assert!(!c[6].is_zero());
        let sig = c[1..].iter().map(|z| z.signature()).collect::<Vec<_>>().join(";");
        signatures.entry(sig).or_insert_with(Vec::new).push(r);
        r_count += 1;
    }
    for pair in signatures.values() {
        for &r in pair {
            let neg = (r.0, (p as usize - r.1) % p as usize);
            assert!(pair.contains(&r) && pair.contains(&neg));
        }
    }
    println!("{{\"schema\":\"{SCHEMA}\",\"kind\":\"target_family\",\"p\":{p},\"targets\":{r_count},\"distinct_l_polynomials\":{},\"sign_pairing\":\"pass\",\"curve_order\":{order}}}", signatures.len());
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cyclotomic_reduction_and_newton_identities() {
        let p = 5;
        let rows = (1..=8).map(|e| trace_sums(p, e, (0, 1), 1, 1)).collect::<Vec<_>>();
        let c = recover_l(&rows, p as usize, 6);
        assert_eq!(c[6].v[0], Rat::int(125));
        assert!(trace_check(&rows, &c, 6, 7));
        assert!(trace_check(&rows, &c, 6, 8));
    }

    #[test]
    fn field_controls_and_axis_degree() {
        for e in 1..=3 {
            let row = trace_sums(5, e, (0, 1), 0, 1);
            assert_eq!(row.curve_order, expected_curve_orders(5, 3)[e - 1]);
        }
        let mut rows = (1..=5).map(|e| trace_sums(5, e, (0, 1), 0, 1)).collect::<Vec<_>>();
        for row in &mut rows { row.counts[0] += 1; }
        let c = recover_l(&rows, 5, 3);
        assert!(!c[3].is_zero());
        assert!(trace_check(&rows, &c, 3, 4));
        assert!(trace_check(&rows, &c, 3, 5));
    }
}

fn main() {
    println!("{{\"schema\":\"{SCHEMA}\",\"kind\":\"start\",\"mathematics\":\"m=2 additive-character traces; no group-character oracle\"}}");
    print_case("p5_generic", 5, 8, (0, 1), 1, 1, 6, false);
    print_case("p5_second_target", 5, 8, (2, 1), 2, 3, 6, false);
    print_case("p5_axis_s0", 5, 5, (0, 1), 0, 1, 3, true);
    print_case("p5_axis_t0", 5, 5, (0, 1), 1, 0, 3, true);
    print_case("p7_generic", 7, 6, (0, 1), 1, 1, 6, false);
    print_case("p11_generic", 11, 6, (0, 1), 2, 3, 6, false);
    target_family(5);
    target_family(7);
    println!("{{\"schema\":\"{SCHEMA}\",\"kind\":\"complete\",\"status\":\"pass\"}}");
}
