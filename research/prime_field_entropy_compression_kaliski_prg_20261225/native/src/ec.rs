use std::collections::HashMap;

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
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

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    pub fn gen_range_inclusive(&mut self, lo: u64, hi: u64) -> u64 {
        assert!(lo <= hi);
        lo + self.gen_range(hi - lo + 1)
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (m as u128)) as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mul_mod(res, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let mut t = 0i128;
    let mut new_t = 1i128;
    let mut r = m as i128;
    let mut new_r = (a % m) as i128;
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
        t += m as i128;
    }
    Some(t as u64)
}

pub fn is_prime_u64(n: u64) -> bool {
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
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    const BASES: [u64; 7] = [2, 325, 9375, 28178, 450775, 9780504, 1795265022];
    for &a_raw in &BASES {
        let a = a_raw % n;
        if a == 0 {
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

pub fn legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod(a, (p - 1) >> 1, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn sqrt_mod(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if (p & 3) == 3 {
        return Some(pow_mod(n, (p + 1) >> 2, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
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
    let mut r = pow_mod(n, (q + 1) >> 1, p);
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

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Point {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl Point {
    pub const INF: Point = Point {
        x: 0,
        y: 0,
        inf: true,
    };

    pub fn new(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub id: String,
    pub bits: u32,
    pub family: String,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: Point,
}

impl Curve {
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mul_mod(x, x, self.p);
        let x3 = mul_mod(x2, x, self.p);
        let ax = mul_mod(self.a, x, self.p);
        add_mod(add_mod(x3, ax, self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        if pt.inf {
            return true;
        }
        if pt.x >= self.p || pt.y >= self.p {
            return false;
        }
        mul_mod(pt.y, pt.y, self.p) == self.rhs(pt.x)
    }

    pub fn lift_x(&self, x: u64) -> Option<Point> {
        if x >= self.p {
            return None;
        }
        let y = sqrt_mod(self.rhs(x), self.p)?;
        Some(Point::new(x, y))
    }

    pub fn neg(&self, pt: Point) -> Point {
        if pt.inf || pt.y == 0 {
            pt
        } else {
            Point::new(pt.x, self.p - pt.y)
        }
    }

    pub fn double(&self, pt: Point) -> Point {
        if pt.inf || pt.y == 0 {
            return Point::INF;
        }
        let x2 = mul_mod(pt.x, pt.x, self.p);
        let num = add_mod(mul_mod(3, x2, self.p), self.a, self.p);
        let den = mul_mod(2, pt.y, self.p);
        let Some(inv) = inv_mod(den, self.p) else {
            return Point::INF;
        };
        let lam = mul_mod(num, inv, self.p);
        let x3 = sub_mod(
            sub_mod(mul_mod(lam, lam, self.p), pt.x, self.p),
            pt.x,
            self.p,
        );
        let y3 = sub_mod(mul_mod(lam, sub_mod(pt.x, x3, self.p), self.p), pt.y, self.p);
        Point::new(x3, y3)
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        if p1.x == p2.x {
            if add_mod(p1.y, p2.y, self.p) == 0 {
                return Point::INF;
            }
            return self.double(p1);
        }
        let num = sub_mod(p2.y, p1.y, self.p);
        let den = sub_mod(p2.x, p1.x, self.p);
        let Some(inv) = inv_mod(den, self.p) else {
            return Point::INF;
        };
        let lam = mul_mod(num, inv, self.p);
        let x3 = sub_mod(
            sub_mod(mul_mod(lam, lam, self.p), p1.x, self.p),
            p2.x,
            self.p,
        );
        let y3 = sub_mod(
            mul_mod(lam, sub_mod(p1.x, x3, self.p), self.p),
            p1.y,
            self.p,
        );
        Point::new(x3, y3)
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::INF;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.double(base);
            k >>= 1;
        }
        acc
    }

    pub fn scalar_mul_counted(&self, mut k: u64, mut base: Point) -> (Point, u64) {
        let mut acc = Point::INF;
        let mut ops = 0u64;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
                ops += 1;
            }
            if k > 1 {
                base = self.double(base);
                ops += 1;
            }
            k >>= 1;
        }
        (acc, ops)
    }
}

pub fn discriminant_nonzero(p: u64, a: u64, b: u64) -> bool {
    let a3 = mul_mod(mul_mod(a, a, p), a, p);
    let b2 = mul_mod(b, b, p);
    let term1 = mul_mod(4, a3, p);
    let term2 = mul_mod(27, b2, p);
    add_mod(term1, term2, p) != 0
}

pub fn count_points_exact_legendre(p: u64, a: u64, b: u64) -> u64 {
    let mut total = (p as i64) + 1;
    for x in 0..p {
        let x2 = mul_mod(x, x, p);
        let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(a, x, p), p), b, p);
        total += legendre(rhs, p) as i64;
    }
    total as u64
}

fn bsgs_multiples_in_hasse(curve: &Curve, pt: Point) -> Vec<u64> {
    let p = curve.p;
    let bound = (2.0 * (p as f64).sqrt()).floor() as u64 + 2;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let span = hi - lo + 1;
    let m = ((span as f64).sqrt().ceil() as u64).max(1);

    // Baby steps: [j]pt for j in 0..m
    let mut table: HashMap<(u64, bool), Vec<u64>> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::INF;
    for j in 0..m {
        let key = if cur.inf { (0, true) } else { (cur.x, false) };
        table.entry(key).or_default().push(j);
        cur = curve.add(cur, pt);
    }

    let step = curve.scalar_mul(m, pt);
    let mut giant = curve.scalar_mul(lo, pt);
    let mut candidates = Vec::new();
    let max_i = (span / m) + 2;
    for i in 0..=max_i {
        let base_k = lo + i * m;
        if base_k > hi + m {
            break;
        }
        let key = if giant.inf { (0, true) } else { (giant.x, false) };
        if let Some(js) = table.get(&key) {
            for &j in js {
                // giant == +- [j]pt => base_k +- j is a multiple of ord(pt)
                if base_k >= j {
                    let k1 = base_k - j;
                    if k1 >= lo && k1 <= hi && curve.scalar_mul(k1, pt).inf {
                        candidates.push(k1);
                    }
                }
                let k2 = base_k + j;
                if k2 >= lo && k2 <= hi && curve.scalar_mul(k2, pt).inf {
                    candidates.push(k2);
                }
            }
        }
        giant = curve.add(giant, step);
    }
    candidates.sort_unstable();
    candidates.dedup();
    candidates
}

pub fn count_points_fast(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<u64> {
    if p <= 65536 {
        return Some(count_points_exact_legendre(p, a, b));
    }
    let tmp = Curve {
        id: String::new(),
        bits: 64 - p.leading_zeros(),
        family: String::new(),
        p,
        a,
        b,
        n: 0,
        g: Point::INF,
    };
    let mut cands: Option<Vec<u64>> = None;
    for _ in 0..16 {
        let x = rng.gen_range(p);
        let Some(pt) = tmp.lift_x(x) else {
            continue;
        };
        if pt.y == 0 {
            continue;
        }
        let cur = bsgs_multiples_in_hasse(&tmp, pt);
        if cur.is_empty() {
            return None;
        }
        cands = match cands {
            None => Some(cur),
            Some(prev) => {
                let inter: Vec<u64> = prev.into_iter().filter(|v| cur.binary_search(v).is_ok()).collect();
                Some(inter)
            }
        };
        if let Some(ref c) = cands {
            if c.len() == 1 {
                return Some(c[0]);
            }
            if c.is_empty() {
                return None;
            }
        }
    }
    cands.and_then(|c| if c.len() == 1 { Some(c[0]) } else { None })
}

pub fn has_large_ord2_mod_prime(n: u64, min_ord: u64) -> bool {
    let mut cur = 2 % n;
    for step in 1..=min_ord {
        if cur == 1 {
            return step > min_ord;
        }
        cur = mul_mod(cur, 2, n);
    }
    true
}

pub fn random_prime_in_range(lo: u64, hi: u64, rng: &mut SplitMix64) -> u64 {
    loop {
        let mut p = rng.gen_range_inclusive(lo, hi) | 1;
        if p > hi {
            p = lo | 1;
        }
        if is_prime_u64(p) {
            return p;
        }
    }
}

pub fn generate_prime_order_curves(
    bits_list: &[u32],
    curves_per_bit: usize,
    min_ord2: u64,
    rng: &mut SplitMix64,
) -> Vec<Curve> {
    let mut curves = Vec::new();
    for &bits in bits_list {
        // Keep p away from 2^(b-1) edge (in [1.25 * 2^(b-1), 2^b - 1]) so all primes are well-centered b-bit primes
        let lo = (1u64 << (bits - 1)) + (1u64 << (bits - 3));
        let hi = (1u64 << bits) - 1;
        for idx in 0..curves_per_bit {
            let want_j0 = idx == 0;
            let family = if want_j0 { "j0" } else { "generic" };
            let mut found = None;
            for _attempt in 0..20000 {
                let p = random_prime_in_range(lo, hi, rng);
                if want_j0 && (p % 3 != 1) {
                    continue;
                }
                let (a, b) = if want_j0 {
                    (0u64, rng.gen_range_inclusive(1, p - 1))
                } else {
                    (
                        rng.gen_range_inclusive(1, p - 1),
                        rng.gen_range_inclusive(1, p - 1),
                    )
                };
                if !discriminant_nonzero(p, a, b) {
                    continue;
                }
                let Some(n) = count_points_fast(p, a, b, rng) else {
                    continue;
                };
                if n == p || !is_prime_u64(n) {
                    continue;
                }
                if !has_large_ord2_mod_prime(n, min_ord2) {
                    continue;
                }
                let mut c = Curve {
                    id: format!("ec_{}b_{}_{}", bits, family, idx),
                    bits,
                    family: family.to_string(),
                    p,
                    a,
                    b,
                    n,
                    g: Point::INF,
                };
                // Pick deterministic generator G != INF
                let mut gx = 1u64;
                while gx < p {
                    if let Some(pt) = c.lift_x(gx) {
                        if !pt.inf && c.scalar_mul(n, pt).inf {
                            c.g = pt;
                            break;
                        }
                    }
                    gx += 1;
                }
                if !c.g.inf && c.is_on_curve(c.g) && c.scalar_mul(n, c.g).inf {
                    found = Some(c);
                    break;
                }
            }
            curves.push(found.expect("failed to find prime-order curve"));
        }
    }
    curves
}

pub fn generate_small_order_curve(target_order: u64, bits: u32, rng: &mut SplitMix64) -> Curve {
    let lo = (1u64 << (bits - 1)) + (1u64 << (bits - 3));
    let hi = (1u64 << bits) - 1;
    for _ in 0..50000 {
        let p = random_prime_in_range(lo, hi, rng);
        let a = rng.gen_range_inclusive(1, p - 1);
        let b = rng.gen_range_inclusive(1, p - 1);
        if !discriminant_nonzero(p, a, b) {
            continue;
        }
        let Some(order_e) = count_points_fast(p, a, b, rng) else {
            continue;
        };
        if order_e % target_order != 0 {
            continue;
        }
        let cofactor = order_e / target_order;
        let tmp = Curve {
            id: format!("small_ord_{}_{}b", target_order, bits),
            bits,
            family: format!("small_ord_{}", target_order),
            p,
            a,
            b,
            n: target_order,
            g: Point::INF,
        };
        for _ in 0..64 {
            let x = rng.gen_range(p);
            let Some(pt) = tmp.lift_x(x) else {
                continue;
            };
            let g = tmp.scalar_mul(cofactor, pt);
            if g.inf {
                continue;
            }
            if tmp.scalar_mul(target_order, g).inf && !tmp.scalar_mul(target_order / 2, g).inf {
                let mut res = tmp;
                res.g = g;
                return res;
            }
        }
    }
    panic!("failed to generate small-order curve");
}

pub fn generate_biased_top_bit_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    // Prime p in [1.14 * 2^(b-1), 1.24 * 2^(b-1)] so raw top bit (x >> (b-1)) has P(1) ~ 0.14..0.19
    let base = 1u64 << (bits - 1);
    let lo = base + (base * 14) / 100;
    let hi = base + (base * 24) / 100;
    for _ in 0..50000 {
        let p = random_prime_in_range(lo, hi, rng);
        let a = rng.gen_range_inclusive(1, p - 1);
        let b = rng.gen_range_inclusive(1, p - 1);
        if !discriminant_nonzero(p, a, b) {
            continue;
        }
        let Some(n) = count_points_fast(p, a, b, rng) else {
            continue;
        };
        if n == p || !is_prime_u64(n) {
            continue;
        }
        let mut c = Curve {
            id: format!("biased_top_{}b", bits),
            bits,
            family: "biased_top".to_string(),
            p,
            a,
            b,
            n,
            g: Point::INF,
        };
        for x in 1..p {
            if let Some(pt) = c.lift_x(x) {
                if !pt.inf && c.scalar_mul(n, pt).inf {
                    c.g = pt;
                    return c;
                }
            }
        }
    }
    panic!("failed to generate biased-top-bit curve");
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_recovered: u64,
    pub verified: bool,
    pub ops: u64,
    pub restarts: u64,
}

/// Cycle-free W-walk Teske r-adding Pollard rho with distinguished points.
pub fn solve_pollard_rho_w16(
    curve: &Curve,
    q: Point,
    width: usize,
    rng: &mut SplitMix64,
) -> RhoResult {
    let n = curve.n;
    let mut ops = 0u64;
    let mut restarts = 0u64;

    // Build R = 32 Teske r-adding step points incrementally (O(R) EC adds, not O(R log N)!)
    const R: usize = 32;
    let mut step_a = [0u64; R];
    let mut step_b = [0u64; R];
    let mut step_p = [Point::INF; R];
    step_a[0] = 1;
    step_b[0] = 0;
    step_p[0] = curve.g;
    step_a[1] = 0;
    step_b[1] = 1;
    step_p[1] = q;
    for i in 2..R {
        let j = (rng.next_u64() as usize) % i;
        let k = (rng.next_u64() as usize) % i;
        let p_sum = curve.add(step_p[j], step_p[k]);
        ops += 1;
        if p_sum.inf {
            step_a[i] = add_mod(step_a[i - 1], 1, n);
            step_b[i] = step_b[i - 1];
            step_p[i] = curve.add(step_p[i - 1], curve.g);
            ops += 1;
        } else {
            step_a[i] = add_mod(step_a[j], step_a[k], n);
            step_b[i] = add_mod(step_b[j], step_b[k], n);
            step_p[i] = p_sum;
        }
    }

    // Distinguished-point density: ~ 2^{-d} so expected DP tail is small compared to sqrt(N)
    let dp_bits = ((curve.bits / 2).saturating_sub(5)).clamp(1, 7);
    let dp_mask = (1u64 << dp_bits) - 1;
    let max_trail = 32u64 << dp_bits;

    let mut dp_table: HashMap<(u64, u64), (u64, u64)> = HashMap::new();

    #[derive(Clone, Copy)]
    struct Walk {
        pt: Point,
        a: u64,
        b: u64,
        len: u64,
    }

    let spawn = |rng: &mut SplitMix64, ops: &mut u64| -> Walk {
        loop {
            let a = rng.gen_range_inclusive(1, n - 1);
            let b = rng.gen_range_inclusive(1, n - 1);
            let (p1, o1) = curve.scalar_mul_counted(a, curve.g);
            let (p2, o2) = curve.scalar_mul_counted(b, q);
            let pt = curve.add(p1, p2);
            *ops += o1 + o2 + 1;
            if !pt.inf {
                return Walk { pt, a, b, len: 0 };
            }
        }
    };

    // Initialize W walks along an independent random affine progression P0 + i * D
    // (where D is not in step_p[]), giving near-zero setup cost and avoiding immediate self-merges.
    let mut walks = Vec::with_capacity(width);
    let w0 = spawn(rng, &mut ops);
    let d_step = spawn(rng, &mut ops);
    walks.push(w0);
    for wi in 1..width {
        let prev = walks[wi - 1];
        let pt = curve.add(prev.pt, d_step.pt);
        ops += 1;
        if pt.inf {
            walks.push(spawn(rng, &mut ops));
        } else {
            walks.push(Walk {
                pt,
                a: add_mod(prev.a, d_step.a, n),
                b: add_mod(prev.b, d_step.b, n),
                len: 0,
            });
        }
    }

    loop {
        for w in walks.iter_mut() {
            if w.pt.inf || w.len >= max_trail {
                restarts += 1;
                *w = spawn(rng, &mut ops);
                continue;
            }
            let idx = (w.pt.x as usize) % R;
            let next_pt = curve.add(w.pt, step_p[idx]);
            ops += 1;
            let next_a = add_mod(w.a, step_a[idx], n);
            let next_b = add_mod(w.b, step_b[idx], n);

            if next_pt.inf {
                restarts += 1;
                *w = spawn(rng, &mut ops);
                continue;
            }

            w.pt = next_pt;
            w.a = next_a;
            w.b = next_b;
            w.len += 1;

            if (w.pt.x & dp_mask) == 0 {
                let key = (w.pt.x, w.pt.y);
                if let Some(&(oa, ob)) = dp_table.get(&key) {
                    let db = sub_mod(ob, w.b, n);
                    if db != 0 {
                        let da = sub_mod(w.a, oa, n);
                        if let Some(inv_db) = inv_mod(db, n) {
                            let k_rec = mul_mod(da, inv_db, n);
                            let check = curve.scalar_mul(k_rec, curve.g);
                            if check == q {
                                return RhoResult {
                                    k_recovered: k_rec,
                                    verified: true,
                                    ops,
                                    restarts,
                                };
                            }
                        }
                    }
                    restarts += 1;
                    *w = spawn(rng, &mut ops);
                } else {
                    dp_table.insert(key, (w.a, w.b));
                }
            }
        }
    }
}
