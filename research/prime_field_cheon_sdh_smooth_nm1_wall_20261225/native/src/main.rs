#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::env;
use std::fs;
use std::time::Instant;

// ---------------------------------------------------------------------------
// Deterministic SplitMix64 PRNG & minimal SEEDS.json parser
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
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

    fn range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        assert!(lo < hi_excl);
        let span = hi_excl - lo;
        lo + (self.next_u64() % span)
    }
}

fn parse_seed_u64(json_text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json_text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &json_text[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon in SEEDS.json");
    let after = rest[colon + 1..].trim_start();
    let digits: String = after.chars().take_while(|c| c.is_ascii_digit()).collect();
    digits
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("invalid integer for {key}"))
}

// ---------------------------------------------------------------------------
// Exact u64 / u128 modular arithmetic & primality / factorization
// ---------------------------------------------------------------------------

fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    (s % u128::from(m)) as u64
}

fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_mod(res, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    res
}

fn inv_mod(a: u64, m: u64) -> Option<u64> {
    if a == 0 || m <= 1 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(m);
    let mut new_r: i128 = i128::from(a % m);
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
        t += i128::from(m);
    }
    Some(t as u64)
}

fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while u128::from(x + 1) * u128::from(x + 1) <= u128::from(n) {
        x += 1;
    }
    while u128::from(x) * u128::from(x) > u128::from(n) {
        x -= 1;
    }
    x
}

fn ceil_sqrt_u64(n: u64) -> u64 {
    if n == 0 {
        return 0;
    }
    let r = isqrt_u64(n);
    if r * r == n {
        r
    } else {
        r + 1
    }
}

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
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
        d >>= 1;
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
        let mut composite = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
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

fn factorize(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    if n <= 1 {
        return out;
    }
    let mut c = 0u32;
    while n.is_multiple_of(2) {
        n >>= 1;
        c += 1;
    }
    if c > 0 {
        out.push((2, c));
    }
    let mut f = 3u64;
    while u128::from(f) * u128::from(f) <= u128::from(n) {
        if n.is_multiple_of(f) {
            let mut cnt = 0u32;
            while n.is_multiple_of(f) {
                n /= f;
                cnt += 1;
            }
            out.push((f, cnt));
        }
        f += 2;
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

fn largest_prime_factor(n: u64) -> u64 {
    factorize(n).last().map_or(1, |&(p, _)| p)
}

fn all_divisors(n: u64) -> Vec<u64> {
    let facs = factorize(n);
    let mut divs = vec![1u64];
    for (p, e) in facs {
        let cur_len = divs.len();
        let mut pk = 1u64;
        for _ in 0..e {
            pk *= p;
            for i in 0..cur_len {
                divs.push(divs[i] * pk);
            }
        }
    }
    divs.sort_unstable();
    divs
}

fn primitive_root(n: u64) -> u64 {
    assert!(is_prime(n) && n > 2);
    let phi = n - 1;
    let facs = factorize(phi);
    for g in 2..n {
        let mut ok = true;
        for &(q, _) in &facs {
            if pow_mod(g, phi / q, n) == 1 {
                ok = false;
                break;
            }
        }
        if ok {
            return g;
        }
    }
    unreachable!("every prime field has a primitive root")
}

fn legendre(a: u64, p: u64) -> i8 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let v = pow_mod(r, (p - 1) / 2, p);
    if v == 1 {
        1
    } else {
        -1
    }
}

fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let n = a % p;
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
        q >>= 1;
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
        let mut tmp = mul_mod(t, t, p);
        while tmp != 1 {
            tmp = mul_mod(tmp, tmp, p);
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

// ---------------------------------------------------------------------------
// Quadratic extension F_{N^2} = F_N[t] / (t^2 - eta) for Cheon d | (N + 1)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Fq2 {
    a: u64,
    b: u64,
}

impl Fq2 {
    const ONE: Self = Self { a: 1, b: 0 };

    fn mul(self, o: Self, eta: u64, n: u64) -> Self {
        let aa = mul_mod(self.a, o.a, n);
        let bb = mul_mod(self.b, o.b, n);
        let a_out = add_mod(aa, mul_mod(eta, bb, n), n);
        let ab = mul_mod(self.a, o.b, n);
        let ba = mul_mod(self.b, o.a, n);
        Self {
            a: a_out,
            b: add_mod(ab, ba, n),
        }
    }

    fn conj(self, n: u64) -> Self {
        Self {
            a: self.a,
            b: if self.b == 0 { 0 } else { n - self.b },
        }
    }

    fn pow(mut self, mut exp: u64, eta: u64, n: u64) -> Self {
        let mut res = Self::ONE;
        while exp > 0 {
            if exp & 1 == 1 {
                res = res.mul(self, eta, n);
            }
            self = self.mul(self, eta, n);
            exp >>= 1;
        }
        res
    }
}

fn find_non_residue(n: u64) -> u64 {
    for c in 2..n {
        if legendre(c, n) == -1 {
            return c;
        }
    }
    unreachable!("every odd prime has a non-residue")
}

fn cayley_torus_point(k: u64, eta: u64, n: u64) -> Fq2 {
    let k2 = mul_mod(k, k, n);
    let den = sub_mod(k2, eta, n);
    let inv_den = inv_mod(den, n).expect("k^2 - eta != 0 mod N");
    let a = mul_mod(add_mod(k2, eta, n), inv_den, n);
    let b = mul_mod(add_mod(k, k, n), inv_den, n);
    Fq2 { a, b }
}

fn torus_generator(eta: u64, n: u64) -> Fq2 {
    let order = n + 1;
    let facs = factorize(order);
    for c in 1..n {
        let z = cayley_torus_point(c, eta, n);
        let mut ok = true;
        for &(q, _) in &facs {
            if z.pow(order / q, eta, n) == Fq2::ONE {
                ok = false;
                break;
            }
        }
        if ok {
            return z;
        }
    }
    unreachable!("T_2(F_N) is cyclic of order N+1")
}

// ---------------------------------------------------------------------------
// Elliptic curve E(F_p): y^2 = x^3 + a x + b
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Debug)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
    n: u64,
    g: Point,
    bits: u32,
}

impl Curve {
    fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let rhs = add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if y == 0 {
                    Point::Aff(x, 0)
                } else {
                    Point::Aff(x, self.p - y)
                }
            }
        }
    }

    fn double(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if y == 0 {
                    return Point::Inf;
                }
                let x2 = mul_mod(x, x, self.p);
                let num = add_mod(mul_mod(3, x2, self.p), self.a, self.p);
                let den = add_mod(y, y, self.p);
                let lam = mul_mod(num, inv_mod(den, self.p).unwrap(), self.p);
                let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x, self.p), x, self.p);
                let y3 = sub_mod(mul_mod(lam, sub_mod(x, x3, self.p), self.p), y, self.p);
                Point::Aff(x3, y3)
            }
        }
    }

    fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 {
                        self.double(p1)
                    } else {
                        Point::Inf
                    }
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let lam = mul_mod(num, inv_mod(den, self.p).unwrap(), self.p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    fn add_counted(&self, p1: Point, p2: Point, ops: &mut u64) -> Point {
        *ops += 1;
        self.add(p1, p2)
    }

    fn scalar_mul(&self, mut k: u64, pt: Point) -> Point {
        let mut acc = Point::Inf;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.double(base);
            k >>= 1;
        }
        acc
    }

    fn scalar_mul_counted(&self, mut k: u64, pt: Point, ops: &mut u64) -> Point {
        let mut acc = Point::Inf;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_counted(acc, base, ops);
            }
            if k > 1 {
                *ops += 1;
                base = self.double(base);
            }
            k >>= 1;
        }
        acc
    }

    fn eval_point_raw(&self, x: u64) -> u64 {
        let x2 = mul_mod(x, x, self.p);
        let x3 = mul_mod(x2, x, self.p);
        add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p)
    }

    fn sample_nonzero_point(&self, rng: &mut SplitMix64) -> Point {
        for _ in 0..4096 {
            let x = rng.range(0, self.p);
            let rhs = self.eval_point_raw(x);
            if let Some(y) = sqrt_mod(rhs, self.p) {
                if y != 0 {
                    return Point::Aff(x, y);
                }
            }
        }
        panic!("failed to sample point on curve")
    }
}

// Fixed-base w-bit windowed table with 100% honest EC op accounting
struct FixedBaseTable {
    w: u32,
    mask: u64,
    digits: Vec<Vec<Point>>,
}

impl FixedBaseTable {
    fn new(curve: &Curve, base: Point, bits: u32, ops: &mut u64) -> Self {
        let w = if bits <= 15 {
            2
        } else if bits <= 19 {
            3
        } else {
            4
        };
        let table_size = 1usize << w;
        let num_digits = bits.div_ceil(w) as usize;
        let mut digits = Vec::with_capacity(num_digits);
        let mut cur_base = base;
        for d in 0..num_digits {
            let mut row = vec![Point::Inf; table_size];
            row[1] = cur_base;
            for j in 2..table_size {
                row[j] = curve.add_counted(row[j - 1], cur_base, ops);
            }
            if d + 1 < num_digits {
                let mut next_base = cur_base;
                for _ in 0..w {
                    *ops += 1;
                    next_base = curve.double(next_base);
                }
                cur_base = next_base;
            }
            digits.push(row);
        }
        Self {
            w,
            mask: (1u64 << w) - 1,
            digits,
        }
    }

    fn mul(&self, curve: &Curve, mut k: u64, ops: &mut u64) -> Point {
        let mut acc = Point::Inf;
        for row in &self.digits {
            let dig = (k & self.mask) as usize;
            if dig != 0 {
                acc = if matches!(acc, Point::Inf) {
                    row[dig]
                } else {
                    curve.add_counted(acc, row[dig], ops)
                };
            }
            k >>= self.w;
            if k == 0 {
                break;
            }
        }
        acc
    }
}

// Certified Hasse-interval BSGS prime-order finder
fn find_prime_order_bsgs(curve: &Curve, pt: Point) -> Option<u64> {
    let p = curve.p;
    let s = isqrt_u64(p);
    let lo = p + 1 - 2 * s;
    let hi = p + 1 + 2 * s;
    let span = hi - lo + 1;
    let m = ceil_sqrt_u64(span);

    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        baby.entry(cur).or_insert(j);
        cur = curve.add(cur, pt);
    }
    let giant = cur; // [m] pt
    let mut walk = curve.scalar_mul(lo, pt);
    for i in 0..=m {
        let neg_walk = curve.neg(walk);
        if let Some(&j) = baby.get(&neg_walk) {
            let cand = lo + i * m + j;
            if cand >= lo && cand <= hi && is_prime(cand) && matches!(curve.scalar_mul(cand, pt), Point::Inf)
            {
                return Some(cand);
            }
        }
        walk = curve.add(walk, giant);
    }
    None
}

fn next_prime_in_bits(start: u64, bits: u32) -> u64 {
    let lo = (1u64 << (bits - 1)) + 1;
    let hi = (1u64 << bits) - 1;
    let mut p = start | 1;
    if p < lo || p > hi {
        p = lo;
    }
    for _ in 0..((hi - lo) / 2 + 2) {
        if is_prime(p) {
            return p;
        }
        p += 2;
        if p > hi {
            p = lo;
        }
    }
    panic!("no prime found for bit length {bits}")
}

fn find_optimal_even_divisor(m_val: u64, target: f64) -> Option<u64> {
    let divs = all_divisors(m_val);
    let mut best: Option<(f64, u64)> = None;
    for d in divs {
        if d >= 2 && d < m_val && d.is_multiple_of(2) && (m_val / d).is_multiple_of(2) {
            let ratio = (d as f64 / target).ln().abs();
            if best.is_none_or(|(br, _)| ratio < br) {
                best = Some((ratio, d));
            }
        }
    }
    best.map(|(_, d)| d)
}

fn generate_curve<F>(
    bits: u32,
    rng: &mut SplitMix64,
    used_pn: &mut HashSet<(u64, u64)>,
    order_filter: F,
) -> Curve
where
    F: Fn(u64) -> bool,
{
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    for _ in 0..200_000 {
        let start = rng.range(lo, hi);
        let p = next_prime_in_bits(start, bits);
        let mut cand_curve = Curve {
            p,
            a: 0,
            b: 0,
            n: 0,
            g: Point::Inf,
            bits,
        };
        for _ in 0..24 {
            let a = rng.range(1, p);
            let b = rng.range(1, p);
            let a3 = mul_mod(mul_mod(a, a, p), a, p);
            let b2 = mul_mod(b, b, p);
            let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            cand_curve.a = a;
            cand_curve.b = b;
            let pt = cand_curve.sample_nonzero_point(rng);
            if let Some(n) = find_prime_order_bsgs(&cand_curve, pt) {
                let n_bits = 64 - n.leading_zeros();
                if n_bits == bits && order_filter(n) && !used_pn.contains(&(p, n)) {
                    used_pn.insert((p, n));
                    cand_curve.n = n;
                    cand_curve.g = pt;
                    assert!(cand_curve.is_on_curve(pt));
                    assert!(matches!(cand_curve.scalar_mul(n, pt), Point::Inf));
                    return cand_curve;
                }
            }
        }
    }
    panic!("failed to generate curve for bits={bits}")
}

// ---------------------------------------------------------------------------
// Exact Cheon d | (N - 1) Algorithm (with <-1> halving when m or d is even)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct CheonResult {
    k_rec: u64,
    verified: bool,
    stage1_steps: u64,
    stage2_steps: u64,
    total_steps: u64,
    ec_ops: u64,
}

fn cheon_nm1_solve(curve: &Curve, q_pt: Point, qd_pt: Point, d: u64, zeta: u64) -> CheonResult {
    let n = curve.n;
    assert!((n - 1).is_multiple_of(d));
    let m = (n - 1) / d;
    let mut ec_ops = 0u64;

    let g_tbl = FixedBaseTable::new(curve, curve.g, curve.bits, &mut ec_ops);
    let qd_tbl = FixedBaseTable::new(curve, qd_pt, curve.bits, &mut ec_ops);
    let q_tbl = FixedBaseTable::new(curve, q_pt, curve.bits, &mut ec_ops);

    // Stage 1: find u0 in [0, m) with [g1^{u0}] G == Q_d, where g1 = zeta^d mod N
    let g1 = pow_mod(zeta, d, n);
    let g1_inv = inv_mod(g1, n).unwrap();
    let mut stage1_steps = 0u64;
    let u0: u64;

    if m == 1 {
        stage1_steps = 1;
        u0 = 0;
    } else if m.is_multiple_of(2) {
        let half_m = m / 2;
        let s1 = ceil_sqrt_u64(half_m);
        let mut table: HashMap<u64, (u64, u64)> = HashMap::with_capacity(s1 as usize + 1);
        let mut exp_neg_j = 1u64;
        for j in 0..s1.min(half_m) {
            let bj = qd_tbl.mul(curve, exp_neg_j, &mut ec_ops);
            stage1_steps += 1;
            if let Point::Aff(x, y) = bj {
                table.insert(x, (j, y));
            }
            exp_neg_j = mul_mod(exp_neg_j, g1_inv, n);
        }
        let g1_s1 = pow_mod(g1, s1, n);
        let mut exp_is1 = 1u64;
        let mut found_u0 = None;
        for i in 0..=s1 {
            if i * s1 >= half_m {
                break;
            }
            let ai = g_tbl.mul(curve, exp_is1, &mut ec_ops);
            stage1_steps += 1;
            if let Point::Aff(x, y) = ai {
                if let Some(&(j, by)) = table.get(&x) {
                    let cand = i * s1 + j;
                    if cand < half_m {
                        found_u0 = Some(if y == by { cand } else { cand + half_m });
                        break;
                    }
                }
            }
            exp_is1 = mul_mod(exp_is1, g1_s1, n);
        }
        u0 = found_u0.expect("Cheon Stage 1 (even m) must find u0");
    } else {
        let s1 = ceil_sqrt_u64(m);
        let mut table: HashMap<Point, u64> = HashMap::with_capacity(s1 as usize + 1);
        let mut exp_neg_j = 1u64;
        for j in 0..s1.min(m) {
            let bj = qd_tbl.mul(curve, exp_neg_j, &mut ec_ops);
            stage1_steps += 1;
            table.insert(bj, j);
            exp_neg_j = mul_mod(exp_neg_j, g1_inv, n);
        }
        let g1_s1 = pow_mod(g1, s1, n);
        let mut exp_is1 = 1u64;
        let mut found_u0 = None;
        for i in 0..=s1 {
            if i * s1 >= m {
                break;
            }
            let ai = g_tbl.mul(curve, exp_is1, &mut ec_ops);
            stage1_steps += 1;
            if let Some(&j) = table.get(&ai) {
                let cand = i * s1 + j;
                if cand < m {
                    found_u0 = Some(cand);
                    break;
                }
            }
            exp_is1 = mul_mod(exp_is1, g1_s1, n);
        }
        u0 = found_u0.expect("Cheon Stage 1 (odd m) must find u0");
    }

    // Stage 2: find v in [0, d) with [zeta^{u0} * g2^v] G == Q, where g2 = zeta^m mod N
    let g2 = pow_mod(zeta, m, n);
    let g2_inv = inv_mod(g2, n).unwrap();
    let zeta_u0 = pow_mod(zeta, u0, n);
    let mut stage2_steps = 0u64;
    let v: u64;

    if d == 1 {
        stage2_steps = 1;
        v = 0;
    } else if d.is_multiple_of(2) {
        let half_d = d / 2;
        let s2 = ceil_sqrt_u64(half_d);
        let mut table: HashMap<u64, (u64, u64)> = HashMap::with_capacity(s2 as usize + 1);
        let mut exp_neg_j = 1u64;
        for j in 0..s2.min(half_d) {
            let bj = q_tbl.mul(curve, exp_neg_j, &mut ec_ops);
            stage2_steps += 1;
            if let Point::Aff(x, y) = bj {
                table.insert(x, (j, y));
            }
            exp_neg_j = mul_mod(exp_neg_j, g2_inv, n);
        }
        let g2_s2 = pow_mod(g2, s2, n);
        let mut exp_is2 = zeta_u0;
        let mut found_v = None;
        for i in 0..=s2 {
            if i * s2 >= half_d {
                break;
            }
            let ai = g_tbl.mul(curve, exp_is2, &mut ec_ops);
            stage2_steps += 1;
            if let Point::Aff(x, y) = ai {
                if let Some(&(j, by)) = table.get(&x) {
                    let cand = i * s2 + j;
                    if cand < half_d {
                        found_v = Some(if y == by { cand } else { cand + half_d });
                        break;
                    }
                }
            }
            exp_is2 = mul_mod(exp_is2, g2_s2, n);
        }
        v = found_v.expect("Cheon Stage 2 (even d) must find v");
    } else {
        let s2 = ceil_sqrt_u64(d);
        let mut table: HashMap<Point, u64> = HashMap::with_capacity(s2 as usize + 1);
        let mut exp_neg_j = 1u64;
        for j in 0..s2.min(d) {
            let bj = q_tbl.mul(curve, exp_neg_j, &mut ec_ops);
            stage2_steps += 1;
            table.insert(bj, j);
            exp_neg_j = mul_mod(exp_neg_j, g2_inv, n);
        }
        let g2_s2 = pow_mod(g2, s2, n);
        let mut exp_is2 = zeta_u0;
        let mut found_v = None;
        for i in 0..=s2 {
            if i * s2 >= d {
                break;
            }
            let ai = g_tbl.mul(curve, exp_is2, &mut ec_ops);
            stage2_steps += 1;
            if let Some(&j) = table.get(&ai) {
                let cand = i * s2 + j;
                if cand < d {
                    found_v = Some(cand);
                    break;
                }
            }
            exp_is2 = mul_mod(exp_is2, g2_s2, n);
        }
        v = found_v.expect("Cheon Stage 2 (odd d) must find v");
    }

    let u_full = u0 + m * v;
    let k_rec = pow_mod(zeta, u_full, n);
    let verified = curve.scalar_mul(k_rec, curve.g) == q_pt;
    CheonResult {
        k_rec,
        verified,
        stage1_steps,
        stage2_steps,
        total_steps: stage1_steps + stage2_steps,
        ec_ops,
    }
}

// ---------------------------------------------------------------------------
// Exact Cheon d | (N + 1) Norm-1 Torus T_2(F_N) Solver from (G, [k]G, ..., [k^d]G)
// ---------------------------------------------------------------------------

fn poly_mul_mod(a: &[u64], b: &[u64], n: u64) -> Vec<u64> {
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj == 0 {
                continue;
            }
            out[i + j] = add_mod(out[i + j], mul_mod(ai, bj, n), n);
        }
    }
    out
}

fn build_torus_polys(d_half: usize, eta: u64, n: u64) -> (Vec<u64>, Vec<u64>, Vec<u64>) {
    // Expand (X + t)^{d_half} = f0(X) + f1(X)*t in F_N[X][t]/(t^2 - eta)
    let mut f0 = vec![1u64];
    let mut f1 = vec![0u64];
    for _ in 0..d_half {
        // (f0 + f1 t)*(X + t) = (X*f0 + eta*f1) + (f0 + X*f1)*t
        let mut nf0 = vec![0u64; f0.len() + 1];
        let mut nf1 = vec![0u64; f0.len() + 1];
        for i in 0..f0.len() {
            nf0[i + 1] = add_mod(nf0[i + 1], f0[i], n);
            nf1[i] = add_mod(nf1[i], f0[i], n);
        }
        for i in 0..f1.len() {
            nf0[i] = add_mod(nf0[i], mul_mod(eta, f1[i], n), n);
            nf1[i + 1] = add_mod(nf1[i + 1], f1[i], n);
        }
        f0 = nf0;
        f1 = nf1;
    }
    let f0_sq = poly_mul_mod(&f0, &f0, n);
    let f1_sq = poly_mul_mod(&f1, &f1, n);
    let f0_f1 = poly_mul_mod(&f0, &f1, n);
    let deg = 2 * d_half + 1;
    let mut p_r0 = vec![0u64; deg];
    let mut p_r1 = vec![0u64; deg];
    let mut p_rden = vec![0u64; deg];
    for i in 0..deg {
        let a = *f0_sq.get(i).unwrap_or(&0);
        let b = *f1_sq.get(i).unwrap_or(&0);
        let ab = *f0_f1.get(i).unwrap_or(&0);
        let eta_b = mul_mod(eta, b, n);
        p_r0[i] = add_mod(a, eta_b, n);
        p_r1[i] = add_mod(ab, ab, n);
        p_rden[i] = sub_mod(a, eta_b, n); // (k^2 - eta)^{d_half} == f0^2 - eta*f1^2
    }
    (p_r0, p_r1, p_rden)
}

fn linear_comb_powers(curve: &Curve, coeffs: &[u64], powers: &[Point]) -> Point {
    let mut acc = Point::Inf;
    for (&c, &pt) in coeffs.iter().zip(powers.iter()) {
        if c != 0 {
            acc = curve.add(acc, curve.scalar_mul(c, pt));
        }
    }
    acc
}

#[derive(Clone, Debug)]
struct CheonNp1Result {
    k_rec: u64,
    verified: bool,
    stage1_steps: u64,
    stage2_steps: u64,
    bsgs_steps: u64,
    d_used: u64,
    d_half: u64,
}

fn cheon_np1_solve(curve: &Curve, powers: &[Point], d: u64) -> CheonNp1Result {
    let n = curve.n;
    assert!((n + 1).is_multiple_of(d) && d.is_multiple_of(2) && powers.len() > d as usize);
    let d_half = d / 2;
    let m_half = (n + 1) / d_half;
    let eta = find_non_residue(n);
    let zeta2 = torus_generator(eta, n);

    let (p_r0, p_r1, p_rden) = build_torus_polys(d_half as usize, eta, n);
    let r0 = linear_comb_powers(curve, &p_r0, powers);
    let r1 = linear_comb_powers(curve, &p_r1, powers);
    let rden = linear_comb_powers(curve, &p_rden, powers);

    // Stage 1: BSGS in T_2(F_N) subgroup <g1> of order m_half = (N+1)/d_half
    let g1 = zeta2.pow(d_half, eta, n);
    let g1_inv = g1.conj(n);
    let s1 = ceil_sqrt_u64(m_half);
    let mut stage1_steps = 0u64;
    let mut table1: HashMap<Point, Vec<u64>> = HashMap::with_capacity(s1 as usize + 1);
    let mut cur_neg_j = Fq2::ONE;
    for j in 0..s1.min(m_half) {
        let re_pt = curve.add(
            curve.scalar_mul(cur_neg_j.a, r0),
            curve.scalar_mul(mul_mod(eta, cur_neg_j.b, n), r1),
        );
        stage1_steps += 1;
        table1.entry(re_pt).or_default().push(j);
        cur_neg_j = cur_neg_j.mul(g1_inv, eta, n);
    }
    let g1_s1 = g1.pow(s1, eta, n);
    let mut cur_is1 = Fq2::ONE;
    let mut found_u0 = None;
    'outer1: for i in 0..=s1 {
        if i * s1 >= m_half {
            break;
        }
        let ai_pt = curve.scalar_mul(cur_is1.a, rden);
        stage1_steps += 1;
        if let Some(js) = table1.get(&ai_pt) {
            let rhs_im = curve.scalar_mul(cur_is1.b, rden);
            for &j in js {
                let cand = i * s1 + j;
                if cand < m_half {
                    let gj = g1_inv.pow(j, eta, n);
                    let lhs_im = curve.add(
                        curve.scalar_mul(gj.b, r0),
                        curve.scalar_mul(gj.a, r1),
                    );
                    if lhs_im == rhs_im {
                        found_u0 = Some(cand);
                        break 'outer1;
                    }
                }
            }
        }
        cur_is1 = cur_is1.mul(g1_s1, eta, n);
    }
    let u0 = found_u0.expect("Cheon d|(N+1) Stage 1 must find u0");

    // Stage 2: BSGS in <g2> of order d_half using ONLY G, [k]G, [k^2]G
    let eta_g = curve.scalar_mul(eta, powers[0]);
    let s0_pt = curve.add(powers[2], eta_g);
    let s1_pt = curve.double(powers[1]);
    let sden_pt = curve.add(powers[2], curve.neg(eta_g));

    let g2 = zeta2.pow(m_half, eta, n);
    let g2_inv = g2.conj(n);
    let base = zeta2.pow(u0, eta, n);
    let s2 = ceil_sqrt_u64(d_half);
    let mut stage2_steps = 0u64;
    let mut table2: HashMap<Point, Vec<u64>> = HashMap::with_capacity(s2 as usize + 1);
    let mut cur_neg_j = Fq2::ONE;
    for j in 0..s2.min(d_half) {
        let re_pt = curve.add(
            curve.scalar_mul(cur_neg_j.a, s0_pt),
            curve.scalar_mul(mul_mod(eta, cur_neg_j.b, n), s1_pt),
        );
        stage2_steps += 1;
        table2.entry(re_pt).or_default().push(j);
        cur_neg_j = cur_neg_j.mul(g2_inv, eta, n);
    }
    let g2_s2 = g2.pow(s2, eta, n);
    let mut cur_is2 = base;
    let mut found_v = None;
    'outer2: for i in 0..=s2 {
        if i * s2 >= d_half {
            break;
        }
        let ai_pt = curve.scalar_mul(cur_is2.a, sden_pt);
        stage2_steps += 1;
        if let Some(js) = table2.get(&ai_pt) {
            let rhs_im = curve.scalar_mul(cur_is2.b, sden_pt);
            for &j in js {
                let cand = i * s2 + j;
                if cand < d_half {
                    let gj = g2_inv.pow(j, eta, n);
                    let lhs_im = curve.add(
                        curve.scalar_mul(gj.b, s0_pt),
                        curve.scalar_mul(gj.a, s1_pt),
                    );
                    if lhs_im == rhs_im {
                        found_v = Some(cand);
                        break 'outer2;
                    }
                }
            }
        }
        cur_is2 = cur_is2.mul(g2_s2, eta, n);
    }
    let v = found_v.expect("Cheon d|(N+1) Stage 2 must find v");

    let alpha = zeta2.pow(u0 + m_half * v, eta, n);
    let k_rec = mul_mod(add_mod(alpha.a, 1, n), inv_mod(alpha.b, n).unwrap(), n);
    let verified = curve.scalar_mul(k_rec, curve.g) == powers[1];
    CheonNp1Result {
        k_rec,
        verified,
        stage1_steps,
        stage2_steps,
        bsgs_steps: stage1_steps + stage2_steps,
        d_used: d,
        d_half,
    }
}

// ---------------------------------------------------------------------------
// Matched W = 16 <-1>-Pollard Rho (O(1) memory Floyd with bounded restarts)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct RhoResult {
    k_rec: u64,
    verified: bool,
    ec_ops: u64,
    restarts: u64,
}

fn pollard_rho_w16_neg(curve: &Curve, q_pt: Point, rng: &mut SplitMix64) -> RhoResult {
    let n = curve.n;
    let p = curve.p;
    let half_p = p / 2;
    let mut ec_ops = 0u64;
    let mut restarts = 0u64;

    const W: usize = 16;
    let mut step_pts = [Point::Inf; W];
    let mut step_a = [0u64; W];
    let mut step_b = [0u64; W];
    for w in 0..W {
        let ca = rng.range(1, n);
        let cb = rng.range(1, n);
        step_a[w] = ca;
        step_b[w] = cb;
        let pa = curve.scalar_mul(ca, curve.g);
        let pb = curve.scalar_mul(cb, q_pt);
        step_pts[w] = curve.add(pa, pb);
        ec_ops += 1;
    }

    let max_iters = 20 * isqrt_u64(n) + 512;
    for attempt in 0..64u64 {
        if attempt > 0 {
            restarts += 1;
        }
        let salt = attempt.wrapping_mul(0x517c_c1b7_2722_0a95).wrapping_add(0x9e37_79b9_7f4a_7c15);
        let hash_bucket = |pt: Point| -> usize {
            let x = match pt {
                Point::Inf => 0u64,
                Point::Aff(xv, _) => xv,
            };
            (((x ^ salt).wrapping_mul(0xbf58_476d_1ce4_e5b9)) >> 60) as usize
        };
        let step_fn = |pt: Point, a: u64, b: u64, ops: &mut u64| -> (Point, u64, u64) {
            let idx = hash_bucket(pt);
            let np = curve.add_counted(pt, step_pts[idx], ops);
            let mut na = add_mod(a, step_a[idx], n);
            let mut nb = add_mod(b, step_b[idx], n);
            let mut negated = false;
            let cand = if let Point::Aff(nx, ny) = np {
                if ny > half_p {
                    negated = true;
                    na = if na == 0 { 0 } else { n - na };
                    nb = if nb == 0 { 0 } else { n - nb };
                    Point::Aff(nx, p - ny)
                } else {
                    np
                }
            } else {
                np
            };
            // Deterministic 2-cycle escape (pure function of pt): break P <-> -(P + R_idx)
            if negated && hash_bucket(cand) == idx {
                *ops += 1;
                let dp = curve.double(pt);
                let mut da = add_mod(a, a, n);
                let mut db = add_mod(b, b, n);
                if let Point::Aff(dx, dy) = dp {
                    if dy > half_p {
                        da = if da == 0 { 0 } else { n - da };
                        db = if db == 0 { 0 } else { n - db };
                        return (Point::Aff(dx, p - dy), da, db);
                    }
                }
                return (dp, da, db);
            }
            (cand, na, nb)
        };

        let a0 = rng.range(1, n);
        let b0 = rng.range(1, n);
        let mut pt_t = curve.add(curve.scalar_mul(a0, curve.g), curve.scalar_mul(b0, q_pt));
        let mut at = a0;
        let mut bt = b0;
        if let Point::Aff(nx, ny) = pt_t {
            if ny > half_p {
                pt_t = Point::Aff(nx, p - ny);
                at = if at == 0 { 0 } else { n - at };
                bt = if bt == 0 { 0 } else { n - bt };
            }
        }
        let mut pt_h = pt_t;
        let mut ah = at;
        let mut bh = bt;

        for _ in 0..max_iters {
            let (nt, nat, nbt) = step_fn(pt_t, at, bt, &mut ec_ops);
            pt_t = nt;
            at = nat;
            bt = nbt;

            let (nh1, nah1, nbh1) = step_fn(pt_h, ah, bh, &mut ec_ops);
            let (nh2, nah2, nbh2) = step_fn(nh1, nah1, nbh1, &mut ec_ops);
            pt_h = nh2;
            ah = nah2;
            bh = nbh2;

            if pt_t == pt_h {
                let da = sub_mod(at, ah, n);
                let db = sub_mod(bh, bt, n);
                if let Some(inv_db) = inv_mod(db, n) {
                    let k_cand = mul_mod(da, inv_db, n);
                    if curve.scalar_mul(k_cand, curve.g) == q_pt {
                        return RhoResult {
                            k_rec: k_cand,
                            verified: true,
                            ec_ops,
                            restarts,
                        };
                    }
                }
                break;
            }
        }
    }
    panic!("Pollard rho failed to converge within bounded restarts")
}

// ---------------------------------------------------------------------------
// Statistical helpers: OLS, ROC AUC (with tie mid-ranks), Miller-Madow MI_bc, Welch Z
// ---------------------------------------------------------------------------

fn ols_slope(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        sxx += (x - mx) * (x - mx);
        sxy += (x - mx) * (y - my);
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut rss = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let e = y - (intercept + slope * x);
        rss += e * e;
    }
    let se = if xs.len() > 2 {
        (rss / (n - 2.0) / sxx).sqrt()
    } else {
        0.0
    };
    (slope, se, intercept)
}

fn roc_auc(scores: &[f64], labels: &[u8]) -> f64 {
    let mut pairs: Vec<(f64, u8)> = scores.iter().copied().zip(labels.iter().copied()).collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut n_pos = 0.0;
    let mut n_neg = 0.0;
    let mut rank_sum_pos = 0.0;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && (pairs[j].0 - pairs[i].0).abs() <= 1e-15 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for &(_, lbl) in &pairs[i..j] {
            if lbl == 1 {
                n_pos += 1.0;
                rank_sum_pos += avg_rank;
            } else {
                n_neg += 1.0;
            }
        }
        i = j;
    }
    (rank_sum_pos - n_pos * (n_pos + 1.0) / 2.0) / (n_pos * n_neg)
}

fn miller_madow_mi_bits(bx: &[usize], by: &[usize], nx: usize, ny: usize) -> f64 {
    let n = bx.len() as f64;
    let mut joint = vec![0usize; nx * ny];
    let mut px = vec![0usize; nx];
    let mut py = vec![0usize; ny];
    for (&x, &y) in bx.iter().zip(by.iter()) {
        joint[x * ny + y] += 1;
        px[x] += 1;
        py[y] += 1;
    }
    let mut mi = 0.0;
    for x in 0..nx {
        if px[x] == 0 {
            continue;
        }
        for y in 0..ny {
            let c = joint[x * ny + y];
            if c == 0 || py[y] == 0 {
                continue;
            }
            let pxy = c as f64 / n;
            let p_x = px[x] as f64 / n;
            let p_y = py[y] as f64 / n;
            mi += pxy * (pxy / (p_x * p_y)).log2();
        }
    }
    let active_x = px.iter().filter(|&&c| c > 0).count();
    let active_y = py.iter().filter(|&&c| c > 0).count();
    let df = active_x.saturating_sub(1) * active_y.saturating_sub(1);
    let bias = (df as f64) / (2.0 * n * std::f64::consts::LN_2);
    (mi - bias).max(0.0)
}

fn welch_z(xs: &[f64], ys: &[f64]) -> f64 {
    let nx = xs.len() as f64;
    let ny = ys.len() as f64;
    let mx = xs.iter().sum::<f64>() / nx;
    let my = ys.iter().sum::<f64>() / ny;
    let vx = xs.iter().map(|&v| (v - mx) * (v - mx)).sum::<f64>() / (nx - 1.0);
    let vy = ys.iter().map(|&v| (v - my) * (v - my)).sum::<f64>() / (ny - 1.0);
    (mx - my) / (vx / nx + vy / ny).sqrt()
}

// ---------------------------------------------------------------------------
// Exact F_p linear solver for Panel 3B degree <= 3 coordinate interpolation
// Reduced basis on E(F_p): {1, x, x^2, x^3, y, x*y, x^2*y} (7 monomials)
// ---------------------------------------------------------------------------

fn basis_deg3(x: u64, y: u64, p: u64) -> [u64; 7] {
    let x2 = mul_mod(x, x, p);
    let x3 = mul_mod(x2, x, p);
    let xy = mul_mod(x, y, p);
    let x2y = mul_mod(x2, y, p);
    [1, x, x2, x3, y, xy, x2y]
}

fn solve_fp_system<const K: usize>(mut mat: [[u64; K]; K], mut rhs: [u64; K], p: u64) -> Option<[u64; K]> {
    for col in 0..K {
        let mut piv = None;
        for (row, rvec) in mat.iter().enumerate().skip(col) {
            if rvec[col] != 0 {
                piv = Some(row);
                break;
            }
        }
        let piv = piv?;
        mat.swap(col, piv);
        rhs.swap(col, piv);
        let inv_p = inv_mod(mat[col][col], p)?;
        for item in mat[col].iter_mut().skip(col) {
            *item = mul_mod(*item, inv_p, p);
        }
        rhs[col] = mul_mod(rhs[col], inv_p, p);
        let pivot_row = mat[col];
        for row in 0..K {
            if row == col || mat[row][col] == 0 {
                continue;
            }
            let factor = mat[row][col];
            for (dst, &src) in mat[row].iter_mut().zip(pivot_row.iter()).skip(col) {
                let prod = mul_mod(factor, src, p);
                *dst = sub_mod(*dst, prod, p);
            }
            let prod_r = mul_mod(factor, rhs[col], p);
            rhs[row] = sub_mod(rhs[row], prod_r, p);
        }
    }
    Some(rhs)
}

fn eval_basis_deg3(coeffs: &[u64; 7], x: u64, y: u64, p: u64) -> u64 {
    let b = basis_deg3(x, y, p);
    let mut acc = 0u64;
    for i in 0..7 {
        acc = add_mod(acc, mul_mod(coeffs[i], b[i], p), p);
    }
    acc
}

// ---------------------------------------------------------------------------
// Main 4-Panel Runner (Panels 1..4; Panel 5 is Lean 4)
// ---------------------------------------------------------------------------

fn main() {
    let t0 = Instant::now();
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            other => panic!("unknown arg: {other}"),
        }
    }
    assert!(!seeds_path.is_empty() && !out_path.is_empty(), "usage: --seeds <path> --out <path>");

    let seeds_txt = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let mut rng_p1_curves = SplitMix64::new(parse_seed_u64(&seeds_txt, "panel1_curves"));
    let mut rng_p1_targets = SplitMix64::new(parse_seed_u64(&seeds_txt, "panel1_targets"));
    let mut rng_p1_rho = SplitMix64::new(parse_seed_u64(&seeds_txt, "panel1_rho"));
    let mut rng_p2a_curves = SplitMix64::new(parse_seed_u64(&seeds_txt, "panel2a_curves"));
    let mut rng_p2a_targets = SplitMix64::new(parse_seed_u64(&seeds_txt, "panel2a_targets"));
    let mut rng_p2b_curves = SplitMix64::new(parse_seed_u64(&seeds_txt, "panel2b_curves"));
    let mut rng_p2b_targets = SplitMix64::new(parse_seed_u64(&seeds_txt, "panel2b_targets"));
    let mut rng_p3_u = SplitMix64::new(parse_seed_u64(&seeds_txt, "panel3_cohort_u"));
    let mut rng_p3_s = SplitMix64::new(parse_seed_u64(&seeds_txt, "panel3_cohort_s"));
    let mut rng_p3a_targets = SplitMix64::new(parse_seed_u64(&seeds_txt, "panel3a_targets"));
    let mut rng_p3b_targets = SplitMix64::new(parse_seed_u64(&seeds_txt, "panel3b_targets"));
    let mut rng_p4_targets = SplitMix64::new(parse_seed_u64(&seeds_txt, "panel4_targets"));
    let mut rng_p4_rho = SplitMix64::new(parse_seed_u64(&seeds_txt, "panel4_rho"));

    // =========================================================================
    // PANEL 1: Positive Control A — Exact Live Cheon d|(N-1) on 24 Curves (14..24b)
    // =========================================================================
    let p1_bits = [14u32, 16, 18, 20, 22, 24];
    let mut used_p1 = HashSet::new();
    let mut p1_rows_json = Vec::new();
    let mut p1_logn = Vec::new();
    let mut p1_log_csteps = Vec::new();
    let mut p1_log_ceops = Vec::new();
    let mut p1_log_rho = Vec::new();
    let mut p1_verified = 0usize;
    let mut p1_rho_verified = 0usize;
    let mut p1_cheon_beats_rho_steps = 0usize;
    let mut p1_ratios_20_24 = Vec::new();
    let mut p1_ecops_ratios_20_24 = Vec::new();

    for &b in &p1_bits {
        for idx in 0..4 {
            let curve = generate_curve(b, &mut rng_p1_curves, &mut used_p1, |n| {
                if largest_prime_factor(n - 1) > 47 {
                    return false;
                }
                let target = (n as f64).sqrt();
                find_optimal_even_divisor(n - 1, target).is_some_and(|d| {
                    let r = d as f64 / target;
                    (0.55..=1.80).contains(&r)
                })
            });
            let d = find_optimal_even_divisor(curve.n - 1, (curve.n as f64).sqrt()).unwrap();
            let m = (curve.n - 1) / d;
            let zeta = primitive_root(curve.n);
            let k_true = rng_p1_targets.range(2, curve.n - 1);
            let q_pt = curve.scalar_mul(k_true, curve.g);
            let kd = pow_mod(k_true, d, curve.n);
            let qd_pt = curve.scalar_mul(kd, curve.g);

            let ch = cheon_nm1_solve(&curve, q_pt, qd_pt, d, zeta);
            assert!(ch.verified && ch.k_rec == k_true);
            p1_verified += 1;

            let rho = pollard_rho_w16_neg(&curve, q_pt, &mut rng_p1_rho);
            assert!(rho.verified && rho.k_rec == k_true);
            p1_rho_verified += 1;

            if ch.total_steps < rho.ec_ops {
                p1_cheon_beats_rho_steps += 1;
            }
            let speedup_steps = rho.ec_ops as f64 / ch.total_steps as f64;
            let speedup_ecops = rho.ec_ops as f64 / ch.ec_ops as f64;
            if b >= 20 {
                p1_ratios_20_24.push(speedup_steps);
                p1_ecops_ratios_20_24.push(speedup_ecops);
            }
            p1_logn.push((curve.n as f64).log2());
            p1_log_csteps.push((ch.total_steps as f64).log2());
            p1_log_ceops.push((ch.ec_ops as f64).log2());
            p1_log_rho.push((rho.ec_ops as f64).log2());

            p1_rows_json.push(format!(
                "{{\"bits\":{b},\"idx\":{idx},\"p\":{},\"n\":{},\"d\":{d},\"m\":{m},\"lpf_nm1\":{},\"cheon_stage1\":{},\"cheon_stage2\":{},\"cheon_steps\":{},\"cheon_ec_ops\":{},\"rho_ec_ops\":{},\"rho_restarts\":{},\"speedup_steps\":{:.4},\"speedup_ecops\":{:.4},\"verified\":true}}",
                curve.p,
                curve.n,
                largest_prime_factor(curve.n - 1),
                ch.stage1_steps,
                ch.stage2_steps,
                ch.total_steps,
                ch.ec_ops,
                rho.ec_ops,
                rho.restarts,
                speedup_steps,
                speedup_ecops
            ));
        }
    }
    let (p1_cheon_steps_slope, p1_cheon_steps_se, _) = ols_slope(&p1_logn, &p1_log_csteps);
    let (p1_cheon_ecops_slope, p1_cheon_ecops_se, _) = ols_slope(&p1_logn, &p1_log_ceops);
    let (p1_rho_slope, p1_rho_se, _) = ols_slope(&p1_logn, &p1_log_rho);
    let p1_min_ratio_20_24 = p1_ratios_20_24.iter().copied().fold(f64::INFINITY, f64::min);
    let p1_max_ratio_20_24 = p1_ratios_20_24.iter().copied().fold(0.0_f64, f64::max);
    let p1_mean_ratio_24 = p1_ratios_20_24[8..12].iter().sum::<f64>() / 4.0;
    let p1_mean_ecops_ratio_24 = p1_ecops_ratios_20_24[8..12].iter().sum::<f64>() / 4.0;

    // =========================================================================
    // PANEL 2A: Exact d-Sweep Tradeoff on 12 Smooth-(N-1) Curves (16..20b)
    // =========================================================================
    let p2a_bits = [16u32, 18, 20];
    let target_exps = [0.0f64, 1.0 / 6.0, 1.0 / 3.0, 0.5, 2.0 / 3.0, 1.0];
    let mut used_p2a = HashSet::new();
    let mut p2a_rows_json = Vec::new();
    let mut p2a_verified = 0usize;
    let mut p2a_min_at_half = 0usize;

    for &b in &p2a_bits {
        for idx in 0..4 {
            let curve = generate_curve(b, &mut rng_p2a_curves, &mut used_p2a, |n| {
                if largest_prime_factor(n - 1) > 29 {
                    return false;
                }
                let divs = all_divisors(n - 1);
                let mut ok_all = true;
                for &ex in &[1.0 / 6.0, 1.0 / 3.0, 0.5, 2.0 / 3.0] {
                    let tgt = (n as f64).powf(ex);
                    let best = divs
                        .iter()
                        .copied()
                        .min_by(|&a, &c| ((a as f64 / tgt).ln().abs()).total_cmp(&((c as f64 / tgt).ln().abs())))
                        .unwrap();
                    let rel = (best as f64 / tgt).ln().abs();
                    if rel > 0.40 {
                        ok_all = false;
                        break;
                    }
                }
                ok_all
            });
            let divs = all_divisors(curve.n - 1);
            let zeta = primitive_root(curve.n);
            let k_targets: Vec<u64> = (0..8)
                .map(|_| rng_p2a_targets.range(2, curve.n - 1))
                .collect();
            let mut sweep_steps = Vec::new();

            for (e_idx, &ex) in target_exps.iter().enumerate() {
                let d = if e_idx == 0 {
                    1
                } else if e_idx == target_exps.len() - 1 {
                    curve.n - 1
                } else {
                    let tgt = (curve.n as f64).powf(ex);
                    divs.iter()
                        .copied()
                        .min_by(|&a, &c| ((a as f64 / tgt).ln().abs()).total_cmp(&((c as f64 / tgt).ln().abs())))
                        .unwrap()
                };
                let mut steps_sum = 0u64;
                let mut ecops_sum = 0u64;
                for &k_true in &k_targets {
                    let q_pt = curve.scalar_mul(k_true, curve.g);
                    let qd_pt = curve.scalar_mul(pow_mod(k_true, d, curve.n), curve.g);
                    let ch = cheon_nm1_solve(&curve, q_pt, qd_pt, d, zeta);
                    assert!(ch.verified && ch.k_rec == k_true);
                    steps_sum += ch.total_steps;
                    ecops_sum += ch.ec_ops;
                }
                p2a_verified += 1;
                let mean_steps = steps_sum as f64 / k_targets.len() as f64;
                let mean_ecops = ecops_sum as f64 / k_targets.len() as f64;
                sweep_steps.push(mean_steps);
                let theory = ((curve.n as f64) / (d as f64)).sqrt() + (d as f64).sqrt();
                let actual_exp = (d as f64).log2() / (curve.n as f64).log2();
                p2a_rows_json.push(format!(
                    "{{\"bits\":{b},\"idx\":{idx},\"n\":{},\"target_exp\":{:.4},\"actual_exp\":{:.4},\"d\":{d},\"cheon_steps\":{:.2},\"cheon_ec_ops\":{:.2},\"targets_verified\":8,\"theory_sum\":{:.4},\"ratio_to_theory\":{:.4},\"verified\":true}}",
                    curve.n,
                    ex,
                    actual_exp,
                    mean_steps,
                    mean_ecops,
                    theory,
                    mean_steps / theory
                ));
            }
            let min_val = sweep_steps.iter().copied().fold(f64::INFINITY, f64::min);
            if (sweep_steps[3] - min_val).abs() < 1e-9 {
                p2a_min_at_half += 1;
            }
        }
    }

    // =========================================================================
    // PANEL 2B: Cheon d | (N + 1) Torus Extension on 12 Safe-Order Curves (14..18b)
    // =========================================================================
    let p2b_bits = [14u32, 16, 18];
    let mut used_p2b = HashSet::new();
    let mut p2b_rows_json = Vec::new();
    let mut p2b_verified = 0usize;

    for &b in &p2b_bits {
        for idx in 0..4 {
            let curve = generate_curve(b, &mut rng_p2b_curves, &mut used_p2b, |n| {
                // Safe-order N = 2q + 1 (q prime), YET N+1 smooth with even d ~ sqrt(N)
                if !is_prime((n - 1) / 2) {
                    return false;
                }
                if largest_prime_factor(n + 1) > 47 {
                    return false;
                }
                let tgt = (n as f64).sqrt();
                find_optimal_even_divisor(n + 1, tgt).is_some_and(|d| {
                    let r = d as f64 / tgt;
                    (0.50..=2.00).contains(&r)
                })
            });
            let d = find_optimal_even_divisor(curve.n + 1, (curve.n as f64).sqrt()).unwrap();
            let k_true = rng_p2b_targets.range(2, curve.n - 1);
            let mut powers = Vec::with_capacity(d as usize + 1);
            let mut cur_k_pow = 1u64;
            for _ in 0..=d {
                powers.push(curve.scalar_mul(cur_k_pow, curve.g));
                cur_k_pow = mul_mod(cur_k_pow, k_true, curve.n);
            }
            let res = cheon_np1_solve(&curve, &powers, d);
            assert!(res.verified && res.k_rec == k_true);
            p2b_verified += 1;
            let theory_bsgs =
                ((curve.n + 1) as f64 / res.d_half as f64).sqrt() + (res.d_half as f64).sqrt();
            p2b_rows_json.push(format!(
                "{{\"bits\":{b},\"idx\":{idx},\"p\":{},\"n\":{},\"q_safe\":{},\"d\":{},\"d_half\":{},\"lpf_np1\":{},\"stage1_steps\":{},\"stage2_steps\":{},\"bsgs_steps\":{},\"theory_bsgs\":{:.4},\"verified\":true}}",
                curve.p,
                curve.n,
                (curve.n - 1) / 2,
                res.d_used,
                res.d_half,
                largest_prime_factor(curve.n + 1),
                res.stage1_steps,
                res.stage2_steps,
                res.bsgs_steps,
                theory_bsgs
            ));
        }
    }

    // =========================================================================
    // PANEL 3: Core Cold Cohorts (28 Cohort U vs 28 Cohort S, 12..18b)
    // =========================================================================
    let p3_bits = [12u32, 13, 14, 15, 16, 17, 18];
    let mut used_u = HashSet::new();
    let mut used_s = HashSet::new();
    let mut cohort_u: Vec<(Curve, u64, u64)> = Vec::with_capacity(28); // (curve, d, zeta)
    let mut cohort_s: Vec<(Curve, u64)> = Vec::with_capacity(28); // (curve, zeta)

    for &b in &p3_bits {
        for _ in 0..4 {
            let cu = generate_curve(b, &mut rng_p3_u, &mut used_u, |n| {
                if largest_prime_factor(n - 1) > 37 {
                    return false;
                }
                let tgt = (n as f64).sqrt();
                find_optimal_even_divisor(n - 1, tgt).is_some_and(|d| {
                    let r = d as f64 / tgt;
                    (0.55..=1.80).contains(&r)
                })
            });
            let d = find_optimal_even_divisor(cu.n - 1, (cu.n as f64).sqrt()).unwrap();
            let zeta = primitive_root(cu.n);
            cohort_u.push((cu, d, zeta));

            let cs = generate_curve(b, &mut rng_p3_s, &mut used_s, |n| is_prime((n - 1) / 2));
            let zeta_s = primitive_root(cs.n);
            cohort_s.push((cs, zeta_s));
        }
    }

    // Panel 3A: 28,000 cold targets on Cohort U -> 4 observables x 3 Cheon labels
    let total_p3a = 28 * 1000usize;
    let mut obs_scores: [Vec<f64>; 4] = [
        Vec::with_capacity(total_p3a),
        Vec::with_capacity(total_p3a),
        Vec::with_capacity(total_p3a),
        Vec::with_capacity(total_p3a),
    ];
    let mut obs_bins: [Vec<usize>; 4] = [
        Vec::with_capacity(total_p3a),
        Vec::with_capacity(total_p3a),
        Vec::with_capacity(total_p3a),
        Vec::with_capacity(total_p3a),
    ];
    let mut lbl_bin: [Vec<u8>; 3] = [
        Vec::with_capacity(total_p3a),
        Vec::with_capacity(total_p3a),
        Vec::with_capacity(total_p3a),
    ];
    let mut lbl_cat: [Vec<usize>; 3] = [
        Vec::with_capacity(total_p3a),
        Vec::with_capacity(total_p3a),
        Vec::with_capacity(total_p3a),
    ];

    for (cu, d, zeta) in &cohort_u {
        let m = (cu.n - 1) / *d;
        let pf = cu.p as f64;
        let df = *d as f64;
        let mf = m as f64;
        let nf = cu.n as f64;
        for _ in 0..1000 {
            let u = rng_p3a_targets.range(0, cu.n - 1);
            let k = pow_mod(*zeta, u, cu.n);
            let q = cu.scalar_mul(k, cu.g);
            let q2 = cu.double(q);
            let (xq, yq) = match q {
                Point::Aff(x, y) => (x, y),
                Point::Inf => unreachable!(),
            };
            let x2q = match q2 {
                Point::Aff(x, _) => x,
                Point::Inf => 0,
            };
            let leg = legendre(xq, cu.p);
            let sx = xq as f64 / pf;
            let sy = yq as f64 / pf;
            let sleg = f64::from(leg);
            let sx2 = x2q as f64 / pf;

            obs_scores[0].push(sx);
            obs_scores[1].push(sy);
            obs_scores[2].push(sleg);
            obs_scores[3].push(sx2);

            obs_bins[0].push(((sx * 4.0) as usize).min(3));
            obs_bins[1].push(((sy * 4.0) as usize).min(3));
            obs_bins[2].push(if leg > 0 { 1 } else { 0 });
            obs_bins[3].push(((sx2 * 4.0) as usize).min(3));

            let ud = u % *d;
            let um = u % m;
            let coset = pow_mod(k, m, cu.n);
            lbl_bin[0].push((ud & 1) as u8);
            lbl_bin[1].push((um & 1) as u8);
            lbl_bin[2].push(u8::from(coset > cu.n / 2));

            lbl_cat[0].push((((ud as f64 / df) * 4.0) as usize).min(3));
            lbl_cat[1].push((((um as f64 / mf) * 4.0) as usize).min(3));
            lbl_cat[2].push((((coset as f64 / nf) * 4.0) as usize).min(3));
        }
    }

    let obs_names = ["x_Q", "y_Q", "legendre_x_Q", "x_2Q"];
    let obs_nbins = [4usize, 4, 2, 4];
    let lbl_names = ["u_mod_d", "u_mod_m", "coset_k_pow_m"];
    let mut p3a_pairs_json = Vec::new();
    let mut p3a_min_auc = 1.0f64;
    let mut p3a_max_auc = 0.0f64;
    let mut p3a_max_mi = 0.0f64;

    for o in 0..4 {
        for l in 0..3 {
            let auc = roc_auc(&obs_scores[o], &lbl_bin[l]);
            let mi = miller_madow_mi_bits(&obs_bins[o], &lbl_cat[l], obs_nbins[o], 4);
            p3a_min_auc = p3a_min_auc.min(auc);
            p3a_max_auc = p3a_max_auc.max(auc);
            p3a_max_mi = p3a_max_mi.max(mi);
            p3a_pairs_json.push(format!(
                "{{\"observable\":\"{}\",\"label\":\"{}\",\"auc\":{:.6},\"mi_bc_bits\":{:.7}}}",
                obs_names[o], lbl_names[l], auc, mi
            ));
        }
    }

    // Panel 3B: Zero Coordinate-Only [k^2]G / [k^d]G Squaring-Oracle Approximation (5,600 targets)
    let mut p3b_k2_hits = 0usize;
    let mut p3b_kd_hits = 0usize;
    let mut p3b_dbl_ctrl_hits = 0usize;
    let p3b_total = 28 * 200usize;
    let mut p3b_expected_random_hits = 0.0f64;

    for (cu, d, _) in &cohort_u {
        p3b_expected_random_hits += 200.0 / cu.p as f64;
        let mut coeffs_k2 = None;
        let mut coeffs_kd = None;
        for _ in 0..32 {
            let mut mat = [[0u64; 7]; 7];
            let mut rhs_k2 = [0u64; 7];
            let mut rhs_kd = [0u64; 7];
            for r in 0..7 {
                let k = rng_p3b_targets.range(2, cu.n - 1);
                let q = cu.scalar_mul(k, cu.g);
                let qk2 = cu.scalar_mul(mul_mod(k, k, cu.n), cu.g);
                let qkd = cu.scalar_mul(pow_mod(k, *d, cu.n), cu.g);
                if let (Point::Aff(xq, yq), Point::Aff(xk2, _), Point::Aff(xkd, _)) = (q, qk2, qkd)
                {
                    mat[r] = basis_deg3(xq, yq, cu.p);
                    rhs_k2[r] = xk2;
                    rhs_kd[r] = xkd;
                }
            }
            if let (Some(c2), Some(cd)) = (
                solve_fp_system(mat, rhs_k2, cu.p),
                solve_fp_system(mat, rhs_kd, cu.p),
            ) {
                coeffs_k2 = Some(c2);
                coeffs_kd = Some(cd);
                break;
            }
        }
        let c2 = coeffs_k2.expect("non-singular 7x7 training draw");
        let cd = coeffs_kd.expect("non-singular 7x7 training draw");

        for _ in 0..200 {
            let k = rng_p3b_targets.range(2, cu.n - 1);
            let q = cu.scalar_mul(k, cu.g);
            let qk2 = cu.scalar_mul(mul_mod(k, k, cu.n), cu.g);
            let qkd = cu.scalar_mul(pow_mod(k, *d, cu.n), cu.g);
            let q2 = cu.double(q);
            if let (
                Point::Aff(xq, yq),
                Point::Aff(xk2, _),
                Point::Aff(xkd, _),
                Point::Aff(x2q, _),
            ) = (q, qk2, qkd, q2)
            {
                if eval_basis_deg3(&c2, xq, yq, cu.p) == xk2 {
                    p3b_k2_hits += 1;
                }
                if eval_basis_deg3(&cd, xq, yq, cu.p) == xkd {
                    p3b_kd_hits += 1;
                }
                // Algebraic positive control: rational doubling formula x([2]Q)
                let lam = mul_mod(
                    add_mod(mul_mod(3, mul_mod(xq, xq, cu.p), cu.p), cu.a, cu.p),
                    inv_mod(add_mod(yq, yq, cu.p), cu.p).unwrap(),
                    cu.p,
                );
                let pred_2q = sub_mod(sub_mod(mul_mod(lam, lam, cu.p), xq, cu.p), xq, cu.p);
                if pred_2q == x2q {
                    p3b_dbl_ctrl_hits += 1;
                }
            }
        }
    }

    // =========================================================================
    // PANEL 4: End-to-End Live Benchmarks (5 Arms on 28 Cohort U + 28 Cohort S)
    // =========================================================================
    let mut p4_logn_u = Vec::new();
    let mut p4_logn_s = Vec::new();
    let mut p4_log_ch_u = Vec::new();
    let mut p4_log_ch_s = Vec::new();
    let mut p4_logn_rho_u = Vec::new();
    let mut p4_logn_rho_s = Vec::new();
    let mut p4_log_rho_u = Vec::new();
    let mut p4_log_rho_s = Vec::new();
    let mut p4_s_rho_u = Vec::new();
    let mut p4_s_rho_s = Vec::new();
    let mut p4_ch_u_beats_rho = 0usize;
    let mut p4_emul_slower = 0usize;
    let mut p4_emul_ratios = Vec::new();
    let mut p4_ch_u_verified = 0usize;
    let mut p4_ch_s_verified = 0usize;
    let mut p4_rho_u_verified = 0usize;
    let mut p4_rho_s_verified = 0usize;
    let mut p4_emul_verified = 0usize;
    let mut p4_rows_json = Vec::new();

    for idx in 0..28 {
        let (ref cu, d_u, zeta_u) = cohort_u[idx];
        let (ref cs, zeta_s) = cohort_s[idx];

        // 4 targets on Cohort U (target 0 also runs Cheon aux & emulated Cheon)
        let mut rho_u_ops_sum = 0u64;
        let mut rho_u_t0_ops = 0u64;
        let mut ch_u_steps = 0u64;
        let mut ch_u_ecops = 0u64;
        let mut emul_ops = 0u64;

        for t in 0..4 {
            let k_u = rng_p4_targets.range(2, cu.n - 1);
            let q_u = cu.scalar_mul(k_u, cu.g);
            let r_u = pollard_rho_w16_neg(cu, q_u, &mut rng_p4_rho);
            assert!(r_u.verified && r_u.k_rec == k_u);
            p4_rho_u_verified += 1;
            rho_u_ops_sum += r_u.ec_ops;
            p4_logn_rho_u.push((cu.n as f64).log2());
            p4_log_rho_u.push((r_u.ec_ops as f64).log2());
            p4_s_rho_u.push(r_u.ec_ops as f64 / (cu.n as f64).sqrt());

            if t == 0 {
                rho_u_t0_ops = r_u.ec_ops;
                let kd_u = pow_mod(k_u, d_u, cu.n);
                let qd_u = cu.scalar_mul(kd_u, cu.g);
                let ch_u = cheon_nm1_solve(cu, q_u, qd_u, d_u, zeta_u);
                assert!(ch_u.verified && ch_u.k_rec == k_u);
                p4_ch_u_verified += 1;
                ch_u_steps = ch_u.total_steps;
                ch_u_ecops = ch_u.ec_ops;
                p4_logn_u.push((cu.n as f64).log2());
                p4_log_ch_u.push((ch_u.total_steps as f64).log2());

                // Emulated Cheon via cold rho: solve Q via rho -> compute [k^d]G -> run Cheon
                let mut synth_ops = 0u64;
                let qd_emul = cu.scalar_mul_counted(pow_mod(r_u.k_rec, d_u, cu.n), cu.g, &mut synth_ops);
                let ch_emul = cheon_nm1_solve(cu, q_u, qd_emul, d_u, zeta_u);
                assert!(ch_emul.verified && ch_emul.k_rec == k_u);
                p4_emul_verified += 1;
                emul_ops = r_u.ec_ops + synth_ops + ch_emul.ec_ops;
                let er = emul_ops as f64 / r_u.ec_ops as f64;
                p4_emul_ratios.push(er);
                if emul_ops > r_u.ec_ops {
                    p4_emul_slower += 1;
                }
            }
        }
        let mean_rho_u = rho_u_ops_sum as f64 / 4.0;
        if (ch_u_steps as f64) < mean_rho_u {
            p4_ch_u_beats_rho += 1;
        }

        // 4 targets on Cohort S (target 0 also runs Cheon aux with d = 2 on N = 2q + 1)
        let mut rho_s_ops_sum = 0u64;
        let mut ch_s_steps = 0u64;
        let mut ch_s_ecops = 0u64;
        for t in 0..4 {
            let k_s = rng_p4_targets.range(2, cs.n - 1);
            let q_s = cs.scalar_mul(k_s, cs.g);
            let r_s = pollard_rho_w16_neg(cs, q_s, &mut rng_p4_rho);
            assert!(r_s.verified && r_s.k_rec == k_s);
            p4_rho_s_verified += 1;
            rho_s_ops_sum += r_s.ec_ops;
            p4_logn_rho_s.push((cs.n as f64).log2());
            p4_log_rho_s.push((r_s.ec_ops as f64).log2());
            p4_s_rho_s.push(r_s.ec_ops as f64 / (cs.n as f64).sqrt());

            if t == 0 {
                let q2_s = cs.scalar_mul(mul_mod(k_s, k_s, cs.n), cs.g);
                let ch_s = cheon_nm1_solve(cs, q_s, q2_s, 2, zeta_s);
                assert!(ch_s.verified && ch_s.k_rec == k_s);
                p4_ch_s_verified += 1;
                ch_s_steps = ch_s.total_steps;
                ch_s_ecops = ch_s.ec_ops;
                p4_logn_s.push((cs.n as f64).log2());
                p4_log_ch_s.push((ch_s.total_steps as f64).log2());
            }
        }
        let mean_rho_s = rho_s_ops_sum as f64 / 4.0;

        p4_rows_json.push(format!(
            "{{\"idx\":{idx},\"bits\":{},\"n_u\":{},\"d_u\":{d_u},\"n_s\":{},\"cheon_u_steps\":{ch_u_steps},\"cheon_u_ecops\":{ch_u_ecops},\"cheon_s_steps\":{ch_s_steps},\"cheon_s_ecops\":{ch_s_ecops},\"rho_u_mean_ops\":{:.2},\"rho_s_mean_ops\":{:.2},\"rho_u_t0_ops\":{rho_u_t0_ops},\"emul_ops\":{emul_ops},\"emul_ratio\":{:.4}}}",
            cu.bits,
            cu.n,
            cs.n,
            mean_rho_u,
            mean_rho_s,
            emul_ops as f64 / rho_u_t0_ops as f64
        ));
    }

    let (p4_ch_u_slope, p4_ch_u_se, _) = ols_slope(&p4_logn_u, &p4_log_ch_u);
    let (p4_ch_s_slope, p4_ch_s_se, _) = ols_slope(&p4_logn_s, &p4_log_ch_s);
    let (p4_rho_u_slope, p4_rho_u_se, _) = ols_slope(&p4_logn_rho_u, &p4_log_rho_u);
    let (p4_rho_s_slope, p4_rho_s_se, _) = ols_slope(&p4_logn_rho_s, &p4_log_rho_s);
    let mean_s_u = p4_s_rho_u.iter().sum::<f64>() / p4_s_rho_u.len() as f64;
    let mean_s_s = p4_s_rho_s.iter().sum::<f64>() / p4_s_rho_s.len() as f64;
    let cohort_rho_ratio = mean_s_u / mean_s_s;
    let cohort_welch_z = welch_z(&p4_s_rho_u, &p4_s_rho_s);
    let min_emul_ratio = p4_emul_ratios.iter().copied().fold(f64::INFINITY, f64::min);
    let mean_emul_ratio = p4_emul_ratios.iter().sum::<f64>() / p4_emul_ratios.len() as f64;

    let wall_s = t0.elapsed().as_secs_f64();

    let json_out = format!(
        "{{\n  \"study_id\": \"PRIME-CHEON-SDH-AUXILIARY-POWER-SMOOTH-NM1-WALL-20261225\",\n  \"experiment_id\": \"EXP-PCHN-001\",\n  \"wall_s\": {:.4},\n  \"panel1_summary\": {{\n    \"total_curves\": 24,\n    \"cheon_verified\": {},\n    \"rho_verified\": {},\n    \"cheon_beats_rho_curves\": {},\n    \"cheon_steps_ols_slope\": {:.6},\n    \"cheon_steps_ols_se\": {:.6},\n    \"cheon_ecops_ols_slope\": {:.6},\n    \"cheon_ecops_ols_se\": {:.6},\n    \"rho_ecops_ols_slope\": {:.6},\n    \"rho_ecops_ols_se\": {:.6},\n    \"min_speedup_steps_20_24b\": {:.4},\n    \"max_speedup_steps_20_24b\": {:.4},\n    \"mean_speedup_steps_24b\": {:.4},\n    \"mean_speedup_ecops_24b\": {:.4}\n  }},\n  \"panel1_rows\": [\n    {}\n  ],\n  \"panel2_summary\": {{\n    \"sweep_curves\": 12,\n    \"sweep_total_runs\": 72,\n    \"sweep_verified\": {},\n    \"sweep_min_at_sqrt_n_curves\": {},\n    \"np1_curves\": 12,\n    \"np1_verified\": {}\n  }},\n  \"panel2a_rows\": [\n    {}\n  ],\n  \"panel2b_rows\": [\n    {}\n  ],\n  \"panel3_summary\": {{\n    \"cohort_u_curves\": 28,\n    \"cohort_s_curves\": 28,\n    \"panel3a_total_targets\": {},\n    \"panel3a_min_auc\": {:.6},\n    \"panel3a_max_auc\": {:.6},\n    \"panel3a_max_mi_bc_bits\": {:.7},\n    \"panel3b_total_targets\": {},\n    \"panel3b_k2_hits\": {},\n    \"panel3b_kd_hits\": {},\n    \"panel3b_k2_hit_rate\": {:.7},\n    \"panel3b_kd_hit_rate\": {:.7},\n    \"panel3b_expected_random_hits\": {:.4},\n    \"panel3b_doubling_control_hits\": {}\n  }},\n  \"panel3a_pairs\": [\n    {}\n  ],\n  \"panel4_summary\": {{\n    \"cheon_u_verified\": {},\n    \"cheon_s_verified\": {},\n    \"rho_u_verified\": {},\n    \"rho_s_verified\": {},\n    \"emul_verified\": {},\n    \"cheon_u_beats_rho_curves\": {},\n    \"emul_strictly_slower_curves\": {},\n    \"cheon_u_ols_slope\": {:.6},\n    \"cheon_u_ols_se\": {:.6},\n    \"cheon_s_ols_slope\": {:.6},\n    \"cheon_s_ols_se\": {:.6},\n    \"rho_u_ols_slope\": {:.6},\n    \"rho_u_ols_se\": {:.6},\n    \"rho_s_ols_slope\": {:.6},\n    \"rho_s_ols_se\": {:.6},\n    \"rho_u_mean_s\": {:.6},\n    \"rho_s_mean_s\": {:.6},\n    \"cohort_rho_s_ratio\": {:.6},\n    \"cohort_welch_z\": {:.6},\n    \"min_emul_ratio\": {:.6},\n    \"mean_emul_ratio\": {:.6}\n  }},\n  \"panel4_rows\": [\n    {}\n  ]\n}}\n",
        wall_s,
        p1_verified,
        p1_rho_verified,
        p1_cheon_beats_rho_steps,
        p1_cheon_steps_slope,
        p1_cheon_steps_se,
        p1_cheon_ecops_slope,
        p1_cheon_ecops_se,
        p1_rho_slope,
        p1_rho_se,
        p1_min_ratio_20_24,
        p1_max_ratio_20_24,
        p1_mean_ratio_24,
        p1_mean_ecops_ratio_24,
        p1_rows_json.join(",\n    "),
        p2a_verified,
        p2a_min_at_half,
        p2b_verified,
        p2a_rows_json.join(",\n    "),
        p2b_rows_json.join(",\n    "),
        total_p3a,
        p3a_min_auc,
        p3a_max_auc,
        p3a_max_mi,
        p3b_total,
        p3b_k2_hits,
        p3b_kd_hits,
        p3b_k2_hits as f64 / p3b_total as f64,
        p3b_kd_hits as f64 / p3b_total as f64,
        p3b_expected_random_hits,
        p3b_dbl_ctrl_hits,
        p3a_pairs_json.join(",\n    "),
        p4_ch_u_verified,
        p4_ch_s_verified,
        p4_rho_u_verified,
        p4_rho_s_verified,
        p4_emul_verified,
        p4_ch_u_beats_rho,
        p4_emul_slower,
        p4_ch_u_slope,
        p4_ch_u_se,
        p4_ch_s_slope,
        p4_ch_s_se,
        p4_rho_u_slope,
        p4_rho_u_se,
        p4_rho_s_slope,
        p4_rho_s_se,
        mean_s_u,
        mean_s_s,
        cohort_rho_ratio,
        cohort_welch_z,
        min_emul_ratio,
        mean_emul_ratio,
        p4_rows_json.join(",\n    ")
    );

    if let Some(parent) = std::path::Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output dir");
    }
    fs::write(&out_path, json_out).expect("failed to write results.json");
    println!(
        "Wave 88A complete in {:.3}s | P1={}/24 slope={:.4} (24b speedup {:.1}x steps, {:.1}x ecops) | P2A={}/72 (min@sqrtN={}/12) P2B={}/12 | P3A AUC=[{:.4},{:.4}] MI<={:.6} P3B k2={}/5600 kd={}/5600 dbl={}/5600 | P4 ChU={:.4} ChS={:.4} RhoU/S={:.4} Z={:+.3} Emul>1={}/28",
        wall_s,
        p1_verified,
        p1_cheon_steps_slope,
        p1_mean_ratio_24,
        p1_mean_ecops_ratio_24,
        p2a_verified,
        p2a_min_at_half,
        p2b_verified,
        p3a_min_auc,
        p3a_max_auc,
        p3a_max_mi,
        p3b_k2_hits,
        p3b_kd_hits,
        p3b_dbl_ctrl_hits,
        p4_ch_u_slope,
        p4_ch_s_slope,
        cohort_rho_ratio,
        cohort_welch_z,
        p4_emul_slower
    );
}

// ---------------------------------------------------------------------------
// Unit tests (cargo test --release < 2 s)
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_cheon_nm1_exact_small() {
        let mut rng = SplitMix64::new(12345);
        let mut used = HashSet::new();
        let c = generate_curve(14, &mut rng, &mut used, |n| {
            largest_prime_factor(n - 1) <= 37
                && find_optimal_even_divisor(n - 1, (n as f64).sqrt()).is_some()
        });
        let zeta = primitive_root(c.n);
        let d = find_optimal_even_divisor(c.n - 1, (c.n as f64).sqrt()).unwrap();
        for &k in &[1u64, 2, 17, c.n / 2, c.n - 1] {
            let q = c.scalar_mul(k, c.g);
            let qd = c.scalar_mul(pow_mod(k, d, c.n), c.g);
            let res = cheon_nm1_solve(&c, q, qd, d, zeta);
            assert!(res.verified && res.k_rec == k);
        }
        // Edge divisors d = 1 and d = N - 1
        let k = 1234 % (c.n - 2) + 1;
        let q = c.scalar_mul(k, c.g);
        let r1 = cheon_nm1_solve(&c, q, q, 1, zeta);
        assert!(r1.verified && r1.k_rec == k);
        let r_all = cheon_nm1_solve(&c, q, c.g, c.n - 1, zeta);
        assert!(r_all.verified && r_all.k_rec == k);
    }

    #[test]
    fn test_cheon_np1_torus_exact() {
        let mut rng = SplitMix64::new(67890);
        let mut used = HashSet::new();
        let c = generate_curve(14, &mut rng, &mut used, |n| {
            is_prime((n - 1) / 2)
                && largest_prime_factor(n + 1) <= 47
                && find_optimal_even_divisor(n + 1, (n as f64).sqrt()).is_some()
        });
        let d = find_optimal_even_divisor(c.n + 1, (c.n as f64).sqrt()).unwrap();
        let k = 4242 % (c.n - 2) + 1;
        let mut powers = Vec::with_capacity(d as usize + 1);
        let mut kp = 1u64;
        for _ in 0..=d {
            powers.push(c.scalar_mul(kp, c.g));
            kp = mul_mod(kp, k, c.n);
        }
        let res = cheon_np1_solve(&c, &powers, d);
        assert!(res.verified && res.k_rec == k);
    }

    #[test]
    fn test_pollard_rho_and_stats() {
        let mut rng = SplitMix64::new(54321);
        let mut used = HashSet::new();
        let c = generate_curve(14, &mut rng, &mut used, |n| is_prime((n - 1) / 2));
        let k = 3333 % (c.n - 2) + 1;
        let q = c.scalar_mul(k, c.g);
        let r = pollard_rho_w16_neg(&c, q, &mut rng);
        assert!(r.verified && r.k_rec == k);

        let auc_perf = roc_auc(&[0.1, 0.2, 0.8, 0.9], &[0, 0, 1, 1]);
        assert!((auc_perf - 1.0).abs() < 1e-12);
        let (sl, _, _) = ols_slope(&[1.0, 2.0, 3.0, 4.0], &[0.25, 0.50, 0.75, 1.0]);
        assert!((sl - 0.25).abs() < 1e-12);
    }

    #[test]
    fn test_torus_cayley_norm_one() {
        let n = 1009u64;
        let eta = find_non_residue(n);
        for k in 1..20u64 {
            let z = cayley_torus_point(k, eta, n);
            let norm = sub_mod(mul_mod(z.a, z.a, n), mul_mod(eta, mul_mod(z.b, z.b, n), n), n);
            assert_eq!(norm, 1);
            let k_back = mul_mod(add_mod(z.a, 1, n), inv_mod(z.b, n).unwrap(), n);
            assert_eq!(k_back, k);
        }
    }
}
