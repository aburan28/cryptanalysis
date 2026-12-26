use std::collections::HashMap;

/// Deterministic SplitMix64 PRNG (matching SEEDS.json `splitmix64-v1`).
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

    pub fn gen_range(&mut self, lo: u64, hi: u64) -> u64 {
        debug_assert!(lo < hi);
        let span = hi - lo;
        lo + (self.next_u64() % span)
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    (s % u128::from(m)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    let a = a % m;
    let b = b % m;
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul(res, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (i128::from(m), i128::from(a));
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

pub fn is_prime(n: u64) -> bool {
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
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    // Deterministic bases for all u64.
    const BASES: [u64; 7] = [2, 325, 9375, 28178, 450775, 9780504, 1795265022];
    'outer: for &a in &BASES {
        let a = a % n;
        if a == 0 {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

pub fn legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow(a, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn mod_sqrt(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(a);
    }
    if legendre(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(a, q, p);
    let mut r = mod_pow(a, q.div_ceil(2), p);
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

pub fn isqrt_u64(n: u64) -> u64 {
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

/// Prime factorization of `n > 0` as `(prime, exponent)` pairs.
pub fn factorize(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

pub fn max_prime_factor(n: u64) -> u64 {
    factorize(n).last().map_or(1, |&(q, _)| q)
}

pub fn is_smooth(mut n: u64, bound: u64) -> bool {
    if n == 0 {
        return false;
    }
    let mut d = 2u64;
    while d <= bound && d * d <= n {
        while n.is_multiple_of(d) {
            n /= d;
        }
        d += if d == 2 { 1 } else { 2 };
    }
    n <= bound
}

pub fn find_primitive_root(p: u64) -> u64 {
    let factors = factorize(p - 1);
    for g in 2..p {
        let mut ok = true;
        for &(q, _) in &factors {
            if mod_pow(g, (p - 1) / q, p) == 1 {
                ok = false;
                break;
            }
        }
        if ok {
            return g;
        }
    }
    unreachable!("every prime field has a primitive root");
}

pub fn crt_all(residues: &[(u64, u64)]) -> (u64, u64) {
    let mut r = 0u128;
    let mut m = 1u128;
    for &(ri, mi) in residues {
        let mi128 = u128::from(mi);
        let ri128 = u128::from(ri % mi);
        let diff = (ri128 + mi128 - (r % mi128)) % mi128;
        let inv = mod_inv((m % mi128) as u64, mi).expect("coprime CRT moduli");
        let k = (diff * u128::from(inv)) % mi128;
        r += m * k;
        m *= mi128;
    }
    ((r % m) as u64, m as u64)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl Curve {
    pub fn is_non_singular(&self) -> bool {
        let a3 = mod_mul(mod_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let disc = mod_add(mod_mul(4, a3, self.p), mod_mul(27, b2, self.p), self.p);
        disc != 0
    }

    pub fn neg(&self, pt: Point) -> Point {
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

    pub fn double(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => {
                if y == 0 {
                    return Point::Infinity;
                }
                let x2 = mod_mul(x, x, self.p);
                let num = mod_add(mod_mul(3, x2, self.p), self.a, self.p);
                let den = mod_add(y, y, self.p);
                let inv = mod_inv(den, self.p).expect("prime modulus");
                let lam = mod_mul(num, inv, self.p);
                let lam2 = mod_mul(lam, lam, self.p);
                let x3 = mod_sub(lam2, mod_add(x, x, self.p), self.p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x, x3, self.p), self.p), y, self.p);
                Point::Affine(x3, y3)
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) | (q, Point::Infinity) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Infinity;
                    }
                    return self.double(p1);
                }
                let num = mod_sub(y2, y1, self.p);
                let den = mod_sub(x2, x1, self.p);
                let inv = mod_inv(den, self.p).expect("prime modulus");
                let lam = mod_mul(num, inv, self.p);
                let lam2 = mod_mul(lam, lam, self.p);
                let x3 = mod_sub(mod_sub(lam2, x1, self.p), x2, self.p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                Point::Affine(x3, y3)
            }
        }
    }

    pub fn mul(&self, mut k: u64, mut pt: Point) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.double(pt);
            k >>= 1;
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range(0, self.p);
            let x2 = mod_mul(x, x, self.p);
            let x3 = mod_mul(x2, x, self.p);
            let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
            if let Some(y) = mod_sqrt(rhs, self.p) {
                let y = if rng.next_u64() & 1 == 0 {
                    y
                } else {
                    mod_sub(0, y, self.p)
                };
                return Point::Affine(x, y);
            }
        }
    }

    /// Find an integer `m` in `[lo, hi]` with `[m]pt == Infinity` using BSGS.
    pub fn bsgs_annihilator_in_range(&self, pt: Point, lo: u64, hi: u64) -> Option<u64> {
        let span = hi.saturating_sub(lo) + 1;
        let step = isqrt_u64(span) + 1;
        let mut table: HashMap<Point, u64> = HashMap::with_capacity(step as usize + 1);
        let mut cur = Point::Infinity;
        for j in 0..step {
            table.entry(self.neg(cur)).or_insert(j);
            cur = self.add(cur, pt);
        }
        let giant = cur; // +[step]pt
        let mut gamma = self.mul(lo, pt);
        let max_i = span / step + 2;
        for i in 0..=max_i {
            if let Some(&j) = table.get(&gamma) {
                let cand = lo + i * step + j;
                if cand >= lo && cand <= hi && self.mul(cand, pt) == Point::Infinity {
                    return Some(cand);
                }
            }
            gamma = self.add(gamma, giant);
        }
        None
    }

    /// Compute exact order of `pt` given an annihilator `m > 0` (`[m]pt == Infinity`).
    pub fn exact_order_from_multiple(&self, pt: Point, m: u64) -> u64 {
        let mut d = m;
        for (q, _) in factorize(m) {
            while d.is_multiple_of(q) && self.mul(d / q, pt) == Point::Infinity {
                d /= q;
            }
        }
        d
    }

    /// Compute exact group order `#E(F_p)` by direct Hasse-interval BSGS certification.
    /// Returns `Some((n, g))` iff `#E(F_p) = n` is certified prime with generator `g`.
    pub fn certify_prime_order(&self, rng: &mut SplitMix64) -> Option<(u64, Point)> {
        let two_sqrt = 2 * isqrt_u64(self.p) + 2;
        let lo = (self.p + 1).saturating_sub(two_sqrt);
        let hi = self.p + 1 + two_sqrt;
        let g = self.random_point(rng);
        if g == Point::Infinity {
            return None;
        }
        let m = self.bsgs_annihilator_in_range(g, lo, hi)?;
        if !is_prime(m) {
            return None;
        }
        if 2 * m <= hi {
            return None;
        }
        if self.mul(m, g) != Point::Infinity {
            return None;
        }
        Some((m, g))
    }
}

#[derive(Clone, Debug)]
pub struct PrimeOrderCurve {
    pub bits: u32,
    pub curve: Curve,
    pub order: u64,
    pub generator: Point,
}

#[derive(Clone, Debug)]
pub struct AuxCurve {
    pub curve: Curve,
    pub order: u64,
    pub generator: Point,
    pub max_prime_factor: u64,
    pub factors: Vec<(u64, u32)>,
    pub candidates_tested: u64,
    pub search_ms: f64,
}

pub fn random_prime_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let cand = rng.gen_range(lo, hi) | 1;
        if is_prime(cand) {
            return cand;
        }
    }
}

/// Generate a prime-order non-anomalous `E(F_p)` curve of `bits`-bit prime `p`.
pub fn generate_prime_order_curve(
    bits: u32,
    rng: &mut SplitMix64,
    require_nonsmooth_nm1: bool,
    require_smooth_nm1: bool,
    smooth_bound: u64,
) -> PrimeOrderCurve {
    loop {
        let p = random_prime_bits(bits, rng);
        if require_smooth_nm1 {
            // Pre-check whether Hasse interval even contains a prime N with smooth N - 1.
            let two_sqrt = 2 * isqrt_u64(p) + 2;
            let lo = (p + 1).saturating_sub(two_sqrt);
            let hi = p + 1 + two_sqrt;
            let has_cand = (lo..=hi).any(|n| n != p && is_prime(n) && is_smooth(n - 1, smooth_bound));
            if !has_cand {
                continue;
            }
        }
        let max_tries = if require_smooth_nm1 { 1500 } else { 64 };
        for _ in 0..max_tries {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            let curve = Curve { p, a, b };
            if !curve.is_non_singular() {
                continue;
            }
            if let Some((n, g)) = curve.certify_prime_order(rng) {
                if n == p {
                    continue; // exclude anomalous curves
                }
                if require_nonsmooth_nm1 && is_smooth(n - 1, smooth_bound) {
                    continue;
                }
                if require_smooth_nm1 && !is_smooth(n - 1, smooth_bound) {
                    continue;
                }
                return PrimeOrderCurve {
                    bits,
                    curve,
                    order: n,
                    generator: g,
                };
            }
        }
    }
}

/// Find a certified cyclic `smooth_bound`-smooth auxiliary elliptic curve `E_aux(F_N)`
/// over the prime scalar field `F_N`.
pub fn find_smooth_aux_curve(n_field: u64, smooth_bound: u64, rng: &mut SplitMix64) -> AuxCurve {
    let t0 = std::time::Instant::now();
    let two_sqrt = 2 * isqrt_u64(n_field) + 2;
    let lo = (n_field + 1).saturating_sub(two_sqrt);
    let hi = n_field + 1 + two_sqrt;
    let mut candidates_tested = 0u64;
    loop {
        candidates_tested += 1;
        let a = rng.gen_range(1, n_field);
        let b = rng.gen_range(1, n_field);
        let curve = Curve { p: n_field, a, b };
        if !curve.is_non_singular() {
            continue;
        }
        // Test up to 2 random points to catch cyclic generators quickly.
        for _ in 0..2 {
            let pt = curve.random_point(rng);
            if pt == Point::Infinity {
                continue;
            }
            if let Some(m) = curve.bsgs_annihilator_in_range(pt, lo, hi) {
                if !is_smooth(m, smooth_bound) {
                    break;
                }
                let d = curve.exact_order_from_multiple(pt, m);
                if d >= lo && d <= hi && 2 * d > hi && is_smooth(d, smooth_bound) {
                    let factors = factorize(d);
                    let qmax = factors.last().map_or(1, |&(q, _)| q);
                    return AuxCurve {
                        curve,
                        order: d,
                        generator: pt,
                        max_prime_factor: qmax,
                        factors,
                        candidates_tested,
                        search_ms: t0.elapsed().as_secs_f64() * 1000.0,
                    };
                }
            }
        }
    }
}

/// Exact explicit Pohlig-Hellman discrete logarithm on a cyclic `B`-smooth `E_aux(F_N)`.
pub fn explicit_aux_dlog(aux: &AuxCurve, target: Point) -> u64 {
    let mut residues = Vec::with_capacity(aux.factors.len());
    for &(q, e) in &aux.factors {
        let qe = q.pow(e);
        let m_qe = aux.order / qe;
        let h_base = aux.curve.mul(aux.order / q, aux.generator);
        let mut baby = Vec::with_capacity(q as usize);
        let mut cur = Point::Infinity;
        for _ in 0..q {
            baby.push(cur);
            cur = aux.curve.add(cur, h_base);
        }
        let mut r_pt = aux.curve.mul(m_qe, target);
        let g_qe = aux.curve.mul(m_qe, aux.generator);
        let mut u_qe = 0u64;
        let mut q_pow = 1u64;
        for j in 0..e {
            let mult = q.pow(e - 1 - j);
            let t_pt = aux.curve.mul(mult, r_pt);
            let dj = baby
                .iter()
                .position(|&bp| bp == t_pt)
                .expect("explicit Pohlig-Hellman digit must exist") as u64;
            u_qe += dj * q_pow;
            if dj != 0 {
                let sub_pt = aux.curve.neg(aux.curve.mul(dj * q_pow, g_qe));
                r_pt = aux.curve.add(r_pt, sub_pt);
            }
            q_pow *= q;
        }
        residues.push((u_qe, qe));
    }
    let (u, _) = crt_all(&residues);
    debug_assert_eq!(aux.curve.mul(u, aux.generator), target);
    u
}

/// Lift an explicit scalar `x0 in F_N` to `E_aux(F_N)` by shifting `x0 + c` until QR.
pub fn explicit_lift_to_aux(aux: &AuxCurve, x0: u64) -> (Point, u64) {
    let n = aux.curve.p;
    for c in 0..n {
        let x = mod_add(x0 % n, c, n);
        let x2 = mod_mul(x, x, n);
        let x3 = mod_mul(x2, x, n);
        let rhs = mod_add(
            mod_add(x3, mod_mul(aux.curve.a, x, n), n),
            aux.curve.b,
            n,
        );
        if let Some(y) = mod_sqrt(rhs, n) {
            return (Point::Affine(x, y), c);
        }
    }
    unreachable!("every elliptic curve over F_N has valid affine points");
}
