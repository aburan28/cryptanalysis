//! Deterministic SplitMix64 PRNG, prime-field arithmetic, and short-Weierstrass E(F_p) group law.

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

    pub fn next_f64(&mut self) -> f64 {
        let bits = self.next_u64() >> 11;
        (bits as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }
}

pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % m as u128) as u64
}

pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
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
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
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

pub fn random_prime_of_bits(rng: &mut SplitMix64, bits: u32, exclude: &[u64]) -> u64 {
    assert!((4..=30).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let mut cand = lo + rng.gen_range(span);
        cand |= 1;
        if cand > 3 && is_prime_u64(cand) && !exclude.contains(&cand) {
            return cand;
        }
    }
}

pub fn build_qr_table(p: u64) -> Vec<i8> {
    let mut tbl = vec![-1i8; p as usize];
    tbl[0] = 0;
    let half = (p - 1) / 2;
    for y in 1..=half {
        let sq = ((y as u128 * y as u128) % p as u128) as usize;
        tbl[sq] = 1;
    }
    tbl
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: Point,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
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
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    let num = mod_add(
                        mod_mul(3, mod_mul(x1, x1, self.p), self.p),
                        self.a,
                        self.p,
                    );
                    let den = mod_mul(2, y1, self.p);
                    let inv = mod_inv(den, self.p).expect("prime field inverse");
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_mul(2, x1, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let inv = mod_inv(den, self.p).expect("prime field inverse");
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(
                        mod_sub(mod_mul(lam, lam, self.p), x1, self.p),
                        x2,
                        self.p,
                    );
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn count_points_with_qr(p: u64, a: u64, b: u64, qr: &[i8]) -> u64 {
        let mut sum: i64 = 1 + p as i64;
        for x in 0..p {
            let x2 = (x as u128 * x as u128) % p as u128;
            let rhs = ((x2 * x as u128 + a as u128 * x as u128 + b as u128) % p as u128) as usize;
            sum += qr[rhs] as i64;
        }
        sum as u64
    }

    pub fn is_nonsingular(p: u64, a: u64, b: u64) -> bool {
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        disc != 0
    }

    fn find_first_point(p: u64, a: u64, b: u64) -> Option<Point> {
        for x in 0..p {
            let rhs = mod_add(
                mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(a, x, p), p),
                b,
                p,
            );
            if rhs == 0 {
                return Some(Point::Affine(x, 0));
            }
            if mod_pow(rhs, (p - 1) / 2, p) == 1 {
                // Tonelli-Shanks for sqrt(rhs) mod p
                let y = mod_sqrt(rhs, p).expect("quadratic residue must have sqrt");
                return Some(Point::Affine(x, y));
            }
        }
        None
    }
}

pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if mod_pow(n, (p - 1) / 2, p) != 1 {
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
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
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

pub fn generate_prime_order_curve_for_prime(
    p: u64,
    max_order: Option<u64>,
    rng: &mut SplitMix64,
    exclude_ab: &[(u64, u64, u64)],
) -> Curve {
    let qr = build_qr_table(p);
    loop {
        let a = 1 + rng.gen_range(p - 1);
        let b = 1 + rng.gen_range(p - 1);
        if exclude_ab.contains(&(p, a, b)) {
            continue;
        }
        if !Curve::is_nonsingular(p, a, b) {
            continue;
        }
        let order = Curve::count_points_with_qr(p, a, b, &qr);
        if order <= 3 || !is_prime_u64(order) {
            continue;
        }
        if let Some(cap) = max_order {
            if order > cap {
                continue;
            }
        }
        if let Some(gen) = Curve::find_first_point(p, a, b) {
            let curve = Curve {
                p,
                a,
                b,
                order,
                gen,
            };
            assert!(curve.is_on_curve(gen));
            assert_eq!(curve.scalar_mul(order, gen), Point::Inf);
            return curve;
        }
    }
}

pub fn generate_cold_prime_order_curve(
    bits: u32,
    rng: &mut SplitMix64,
    used_primes: &mut Vec<u64>,
) -> Curve {
    loop {
        let p = random_prime_of_bits(rng, bits, used_primes);
        let qr = build_qr_table(p);
        for _ in 0..64 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            if !Curve::is_nonsingular(p, a, b) {
                continue;
            }
            let order = Curve::count_points_with_qr(p, a, b, &qr);
            // Exclude anomalous #E(F_p) = p and small orders; require prime order != p
            if order == p || order <= 7 || !is_prime_u64(order) {
                continue;
            }
            if let Some(gen) = Curve::find_first_point(p, a, b) {
                let curve = Curve {
                    p,
                    a,
                    b,
                    order,
                    gen,
                };
                if curve.scalar_mul(order, gen) == Point::Inf {
                    used_primes.push(p);
                    return curve;
                }
            }
        }
    }
}

/// Ordinary least squares slope `dy / dx` and 95% normal-approx confidence interval half-width.
pub fn ols_slope(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    if xs.len() < 2 {
        return (0.0, 0.0);
    }
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
    }
    if sxx <= 1e-18 {
        return (0.0, 0.0);
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    if xs.len() <= 2 {
        return (slope, 0.0);
    }
    let rss: f64 = xs
        .iter()
        .zip(ys.iter())
        .map(|(&x, &y)| {
            let r = y - (intercept + slope * x);
            r * r
        })
        .sum();
    let se = ((rss / (n - 2.0)) / sxx).sqrt();
    (slope, 1.96 * se)
}
